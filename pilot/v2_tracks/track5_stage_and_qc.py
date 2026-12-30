#!/usr/bin/env python3
"""Track 5 Stage 1 — Download, Mask, PATC Score, and Sequence-Only QC (ZERO Event Phase Computed).

Governed strictly by docs/PREREGISTRATION_CROSS_PHYLUM_AND_HEALTHY_CFDNA.md
(commit 9ed0811, public tag prereg-v2-crossphylum-healthy-cfdna).

Performs ONLY:
  1. Download & SHA256-hash dm6 / ce11 reference FASTAs, RepeatMasker, SimpleRepeats (TRF),
     withheld Drosophila S2 dyads (S2_nucleosome_map.bed), official Frøkjær-Jensen PATC_2_0
     scorer, GSE267055 (Drosophila CPD-seq), and GSE280347 (C. elegans Damage-seq).
  2. Build exact unique 50-mer mappability (k50 == 1.0) + rmsk + TRF whole-147-bp validity
     masks on dm6 (chr2L, chr2R, chr3L, chr3R, chrX) and ce11 (chrI..chrV, chrX).
  3. Score ce11 with the official Frøkjær-Jensen balanced PATC algorithm (PATC_2_0) to produce
     per-base PATC masks (PATC >= 275 and PATC >= 100).
  4. Sequence-only centering verification (NO rotational phase computed!): tabulate base and
     dipyrimidine (TT/TC/CT/CC) enrichment at offsets -2..+3 on + and - strands of GSE267055
     and GSE280347 so exact 0-based (0, +1) lesion centering is verified before Track 5 analysis.
  5. Sequence-only WW/SS palindrome symmetry audit (NO events touched!) on withheld
     S2_nucleosome_map.bed across shifts {-2, -1, 0, +1, +2} bp to lock the fly-bridge shift.

Writes:
  - /home/oliver/data/weft_phase_ext/ (raw data + cached binary masks/PATC arrays, outside git)
  - results/track5_stage_and_sequence_qc.json (committed manifest + sequence-only QC)
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "pilot"))
sys.path.insert(0, str(REPO_ROOT))

from dsp_core import ALL_FREQS, F0, ON_FREQS, channel_signals, encode_seqs, s1_coeffs

EXT_DIR = Path("/home/oliver/data/weft_phase_ext")
OUT_JSON = REPO_ROOT / "results" / "track5_stage_and_sequence_qc.json"

DM6_CHROMS = ["chr2L", "chr2R", "chr3L", "chr3R", "chrX"]
CE11_CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]
F0_IDX = int(np.argmin(np.abs(ON_FREQS - F0)))

DOWNLOADS = {
    "dm6/dm6.fa.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips/dm6.fa.gz",
    "dm6/rmsk.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/rmsk.txt.gz",
    "dm6/simpleRepeat.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/simpleRepeat.txt.gz",
    "dm6/S2_nucleosome_map.bed": "https://raw.githubusercontent.com/bmorledge-hampton19/Chromatin_Features_Analysis/main/maintained_data/S2_nucleosome_map.bed",
    "dm6/GSE267055_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/GSE267055/suppl/GSE267055_RAW.tar",
    "ce11/ce11.fa.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/ce11/bigZips/ce11.fa.gz",
    "ce11/rmsk.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/ce11/database/rmsk.txt.gz",
    "ce11/simpleRepeat.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/ce11/database/simpleRepeat.txt.gz",
    "ce11/NewPATC052115Balanced": "https://raw.githubusercontent.com/AmhedVargas/PATC_2_0/master/PATC/NewPATC052115Balanced",
    "ce11/GSE280347_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280347/suppl/GSE280347_RAW.tar",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dst: Path) -> dict:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists() or dst.stat().st_size == 0:
        tmp = dst.with_suffix(dst.suffix + ".part")
        print(f"  Downloading {dst.relative_to(EXT_DIR)} ...", flush=True)
        t0 = time.time()
        subprocess.run(["curl", "-fL", "--retry", "3", "-sS", "-o", str(tmp), url], check=True)
        tmp.rename(dst)
        print(f"    -> {dst.stat().st_size / 1e6:.2f} MB in {time.time() - t0:.1f}s", flush=True)
    return {"path": str(dst), "size_bytes": dst.stat().st_size, "sha256": sha256_file(dst)}


def load_fasta(path: Path, keep_chroms: list[str]) -> dict[str, str]:
    keep = set(keep_chroms)
    seqs: dict[str, list[str]] = {}
    cur = None
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                c = line[1:].strip().split()[0]
                cur = c if c in keep else None
                if cur is not None:
                    seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip().upper())
    return {c: "".join(seqs[c]) for c in keep_chroms if c in seqs}


def compute_exact_unique_50mer_mask(seqs: dict[str, str], k: int = 50) -> dict[str, np.ndarray]:
    """Compute exact canonical 50-mer uniqueness across all kept chromosomes (both strands).
    A base position p is uniquely mappable (k50 == 1.0) iff the 50-mer starting at p (or its
    reverse complement) appears strictly ONCE across the entire genome (sum of both strands == 1).
    Uses exact 128-bit (two uint64) rolling hash -> zero collisions (50*2 = 100 bits < 128 bits!).
    """
    t0 = time.time()
    lut_f = np.full(256, 4, dtype=np.uint8)
    lut_r = np.full(256, 4, dtype=np.uint8)
    for ch, vf, vr in [("A", 0, 3), ("C", 1, 2), ("G", 2, 1), ("T", 3, 0)]:
        lut_f[ord(ch)] = vf
        lut_r[ord(ch)] = vr

    # 100-bit encoding split into hi (top 50 bits) and lo (bottom 50 bits), mask50 = (1<<50)-1
    mask50 = np.uint64((1 << 50) - 1)
    # Represent each valid canonical 50-mer as structured (hi, lo) uint64 pair -> exact 100-bit key!
    dt128 = np.dtype([("hi", np.uint64), ("lo", np.uint64)])

    chrom_keys = {}
    chrom_valid_pos = {}
    all_keys = []

    for c, s in seqs.items():
        b = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        n = b.size
        f = lut_f[b]
        r = lut_r[b]
        bad = (f == 4)
        # Valid 50-mer starts: no N in [i, i+50)
        cs_bad = np.concatenate(([0], np.cumsum(bad, dtype=np.int32)))
        valid = (cs_bad[k:] - cs_bad[:-k]) == 0
        m = n - k + 1

        # Compute forward 100-bit k-mer: hi = bases [0..24] (50 bits), lo = bases [25..49] (50 bits)
        # Vectorized via 25-step Horner loop (very fast: 25 array ops on 100M/50M = ~2s!)
        f_clean = np.where(bad, np.uint64(0), f.astype(np.uint64))
        r_clean = np.where(bad, np.uint64(0), r.astype(np.uint64))

        f_hi = np.zeros(m, dtype=np.uint64)
        f_lo = np.zeros(m, dtype=np.uint64)
        r_hi = np.zeros(m, dtype=np.uint64)
        r_lo = np.zeros(m, dtype=np.uint64)
        for j in range(25):
            f_hi = (f_hi << np.uint64(2)) | f_clean[j : j + m]
            f_lo = (f_lo << np.uint64(2)) | f_clean[j + 25 : j + 25 + m]
            # Reverse complement of [i..i+49]: r[i+49] is MSB of r_hi, r[i+25] is LSB of r_hi
            r_hi = (r_hi << np.uint64(2)) | r_clean[49 - j : 49 - j + m]
            r_lo = (r_lo << np.uint64(2)) | r_clean[24 - j : 24 - j + m]

        # Canonical min((f_hi, f_lo), (r_hi, r_lo))
        use_r = (r_hi < f_hi) | ((r_hi == f_hi) & (r_lo < f_lo))
        c_hi = np.where(use_r, r_hi, f_hi)
        c_lo = np.where(use_r, r_lo, f_lo)

        v_idx = np.flatnonzero(valid)
        arr = np.empty(v_idx.size, dtype=dt128)
        arr["hi"] = c_hi[v_idx]
        arr["lo"] = c_lo[v_idx]
        chrom_keys[c] = arr
        chrom_valid_pos[c] = v_idx
        all_keys.append(arr)

    cat = np.concatenate(all_keys)
    # Sort to find all keys appearing >= 2 times
    order = np.argsort(cat, kind="mergesort")
    cat_s = cat[order]
    dup = np.zeros(cat_s.size, dtype=np.bool_)
    same = (cat_s[1:] == cat_s[:-1])
    dup[1:] |= same
    dup[:-1] |= same
    is_uniq_cat = np.empty(cat.size, dtype=np.bool_)
    is_uniq_cat[order] = ~dup

    # Map back to per-chromosome boolean array (base p is k50-unique iff 50-mer starting at p is unique)
    out: dict[str, np.ndarray] = {}
    off = 0
    for c, s in seqs.items():
        v_idx = chrom_valid_pos[c]
        u = is_uniq_cat[off : off + v_idx.size]
        off += v_idx.size
        mask = np.zeros(len(s), dtype=np.bool_)
        mask[v_idx[u]] = True
        out[c] = mask
    tot_bp = sum(len(s) for s in seqs.values())
    tot_u = sum(int(m.sum()) for m in out.values())
    print(f"  Exact 50-mer uniqueness computed in {time.time() - t0:.1f}s: {tot_u:,d}/{tot_bp:,d} ({100*tot_u/tot_bp:.2f}%)", flush=True)
    return out


def build_whole147_mask(seqs: dict[str, str], rmsk_gz: Path, trf_gz: Path, cache_npz: Path) -> tuple[dict[str, np.ndarray], dict]:
    if cache_npz.exists():
        z = np.load(cache_npz)
        masks = {c: z[c] for c in seqs}
        tot = sum(len(s) for s in seqs.values())
        ok = sum(int(m.sum()) for m in masks.values())
        return masks, {"cached": True, "total_bp": tot, "whole147_valid_bp": ok, "valid_frac": round(ok / tot, 4)}

    uniq50 = compute_exact_unique_50mer_mask(seqs, k=50)
    base_ok = {}
    for c, s in seqs.items():
        b = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        acgt = (b == ord("A")) | (b == ord("C")) | (b == ord("G")) | (b == ord("T"))
        base_ok[c] = acgt & uniq50[c]

    # Exclude RepeatMasker (UCSC rmsk.txt.gz: col5=genoName, col6=genoStart, col7=genoEnd)
    n_rmsk = 0
    with gzip.open(rmsk_gz, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.split("\t")
            c = p[5]
            if c in base_ok:
                st, en = max(0, int(p[6])), min(base_ok[c].size, int(p[7]))
                base_ok[c][st:en] = False
                n_rmsk += 1

    # Exclude TRF (UCSC simpleRepeat.txt.gz: col1=chrom, col2=chromStart, col3=chromEnd)
    n_trf = 0
    with gzip.open(trf_gz, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.split("\t")
            c = p[1]
            if c in base_ok:
                st, en = max(0, int(p[2])), min(base_ok[c].size, int(p[3]))
                base_ok[c][st:en] = False
                n_trf += 1

    # Whole-147-bp validity: every base in [p-73, p+73] is base_ok
    win_ok = {}
    for c, ok in base_ok.items():
        n = ok.size
        cs = np.concatenate(([0], np.cumsum(~ok, dtype=np.int32)))
        w = np.zeros(n, dtype=np.bool_)
        w[73 : n - 74] = (cs[147 : n] - cs[0 : n - 147]) == 0
        win_ok[c] = w

    np.savez_compressed(cache_npz, **win_ok)
    tot = sum(len(s) for s in seqs.values())
    ok_base = sum(int(m.sum()) for m in base_ok.values())
    ok_win = sum(int(m.sum()) for m in win_ok.values())
    stats = {
        "cached": False,
        "total_bp": tot,
        "base_valid_bp": ok_base,
        "base_valid_frac": round(ok_base / tot, 4),
        "whole147_valid_bp": ok_win,
        "valid_frac": round(ok_win / tot, 4),
        "n_rmsk_intervals": n_rmsk,
        "n_trf_intervals": n_trf,
    }
    print(f"  Whole-147-bp mask ({cache_npz.name}): base={100*ok_base/tot:.2f}%, whole147={100*ok_win/tot:.2f}%", flush=True)
    return win_ok, stats


def compute_ce11_patc_masks(seqs: dict[str, str], patc_bin: Path, work_dir: Path, cache_npz: Path) -> tuple[dict[str, np.ndarray], dict]:
    """Run official Frøkjær-Jensen balanced PATC binary (NewPATC052115Balanced, mode 'F')
    at published threshold 275 and sensitivity threshold 100 across all ce11 chromosomes.
    Stores uint8 mask per chrom: bit 0 (1) = PATC>=100, bit 1 (2) = PATC>=275.
    """
    if cache_npz.exists():
        z = np.load(cache_npz)
        masks = {c: z[c] for c in seqs}
        tot = sum(a.size for a in masks.values())
        ge275 = sum(int(((a & 2) > 0).sum()) for a in masks.values())
        ge100 = sum(int(((a & 1) > 0).sum()) for a in masks.values())
        return masks, {"cached": True, "frac_ge_275": round(ge275 / tot, 4), "frac_ge_100": round(ge100 / tot, 4)}

    patc_bin.chmod(patc_bin.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    run_dir = work_dir / "patc_run"
    run_dir.mkdir(parents=True, exist_ok=True)
    local_bin = run_dir / "NewPATC052115Balanced"
    shutil.copy2(patc_bin, local_bin)

    masks: dict[str, np.ndarray] = {}
    t0 = time.time()
    chunk_sz = 2_000_000
    pad = 2_000
    for c, s in seqs.items():
        n = len(s)
        m_arr = np.zeros(n, dtype=np.uint8)
        for st in range(0, n, chunk_sz):
            en = min(n, st + chunk_sz)
            lo = max(0, st - pad)
            hi = min(n, en + pad)
            sub = s[lo:hi]
            fa = run_dir / "file.fasta"
            with open(fa, "w", encoding="ascii") as fh:
                fh.write(f">{c}_{lo}_{hi}\n")
                for i in range(0, len(sub), 60):
                    fh.write(sub[i : i + 60] + "\n")
            for thr, bit in ((100, 1), (275, 2)):
                for old in run_dir.glob("file_PATC*"):
                    old.unlink()
                (run_dir / "patc.bat").write_text(
                    f'file.fasta\nfile_PATC\n1000000\n{thr}\n0\n+1\n"Phasing"\n"Date"\n"Time"\n0\n0\nF\nq\n',
                    encoding="ascii",
                )
                res = subprocess.run([str(local_bin)], cwd=str(run_dir), capture_output=True, text=True, timeout=120)
                if res.returncode != 0:
                    raise RuntimeError(f"PATC binary failed on {c}:{lo}-{hi} thr={thr}: {res.stderr}")
                num_lines = [l.strip() for l in (run_dir / "file_PATCpatc.num").read_text(encoding="ascii").splitlines() if l and not l.startswith(">")]
                num_s = "".join(num_lines)
                if len(num_s) != len(sub):
                    raise RuntimeError(f"PATC length mismatch on {c}:{lo}-{hi}: got {len(num_s)} vs {len(sub)}")
                # In mode F, 'n' means non-PATC; any other character (A/T/C/G/a/t/c/g) is inside a PATC >= thr!
                b_num = np.frombuffer(num_s.encode("ascii"), dtype=np.uint8)
                is_patc = (b_num != ord("n")) & (b_num != ord("N"))
                m_arr[st:en] |= np.where(is_patc[st - lo : en - lo], np.uint8(bit), np.uint8(0))
        masks[c] = m_arr
        print(f"    PATC {c}: >=275={100*((m_arr&2)>0).mean():.2f}%, >=100={100*((m_arr&1)>0).mean():.2f}%", flush=True)
    np.savez_compressed(cache_npz, **masks)
    tot = sum(a.size for a in masks.values())
    ge275 = sum(int(((a & 2) > 0).sum()) for a in masks.values())
    ge100 = sum(int(((a & 1) > 0).sum()) for a in masks.values())
    print(f"  ce11 PATC scored in {time.time() - t0:.1f}s: >=275={100*ge275/tot:.2f}%, >=100={100*ge100/tot:.2f}%", flush=True)
    return masks, {"cached": False, "frac_ge_275": round(ge275 / tot, 4), "frac_ge_100": round(ge100 / tot, 4)}


def check_dipyrimidine_centering(
    seqs: dict[str, str],
    coords_by_strand: dict[str, dict[str, np.ndarray]],
    label: str,
    offsets: range = range(-2, 3),
) -> dict:
    """Sequence-only centering check (NO phase computed): check dipyrimidine (TT/TC/CT/CC)
    fraction at offsets d relative to coordinate p (dimer [p+d, p+d+1]).
    For + strand lesions, expect ~100% (TT/TC/CT/CC) at the true lesion offset; for - strand
    lesions, expect ~100% reverse-complement dipyrimidines (AA/GA/AG/GG).
    """
    dip_plus = {"TT", "TC", "CT", "CC"}
    dip_minus = {"AA", "GA", "AG", "GG"}
    out = {}
    for strand, target_set in [("+", dip_plus), ("-", dip_minus)]:
        by_c = coords_by_strand.get(strand, {})
        counts = {d: [0, 0] for d in offsets}
        for c, arr in by_c.items():
            if c not in seqs or arr.size == 0:
                continue
            s = seqs[c]
            n = len(s)
            step = max(1, arr.size // 40000)
            for p in arr[::step]:
                pi = int(p)
                if 10 <= pi < n - 15:
                    for d in offsets:
                        di = s[pi + d : pi + d + 2]
                        counts[d][1] += 1
                        if di in target_set:
                            counts[d][0] += 1
        out[strand] = {
            f"d={d:+d}": round(v[0] / max(v[1], 1), 4) for d, v in counts.items()
        }
        out[strand]["n_checked"] = counts[0][1]
    print(f"  [Centering QC {label}]", flush=True)
    print(f"    + strand: {out['+']}", flush=True)
    print(f"    - strand: {out['-']}", flush=True)
    return out


def audit_s2_dyads_symmetry(seqs: dict[str, str], win_ok: dict[str, np.ndarray], bed_path: Path) -> dict:
    """Sequence-only WW/SS palindrome symmetry audit on withheld Drosophila S2 nucleosome dyads (NO events!)."""
    dyads_by_c: dict[str, list[int]] = {c: [] for c in seqs}
    widths = []
    n_raw = 0
    with open(bed_path, "r", encoding="ascii") as fh:
        for line in fh:
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            p = line.split("\t")
            c = p[0]
            if c not in dyads_by_c:
                continue
            st, en = int(p[1]), int(p[2])
            widths.append(en - st)
            pos = (st + en) // 2
            n_raw += 1
            if 75 <= pos < len(seqs[c]) - 76 and win_ok[c][pos]:
                dyads_by_c[c].append(pos)
    dyads = {c: np.array(sorted(set(v)), dtype=np.int64) for c, v in dyads_by_c.items()}
    n_valid = sum(a.size for a in dyads.values())

    t_ww = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
    shifts = {}
    for sh in (-2, -1, 0, 1, 2):
        ww_sum = np.zeros(146, dtype=np.float64)
        nt = 0
        for c, arr in dyads.items():
            s = seqs[c]
            d = arr + sh
            d = d[(d >= 74) & (d < len(s) - 75)]
            for i in range(0, d.size, 40000):
                sub = d[i : i + 40000]
                ww, _ = channel_signals(encode_seqs([s[int(x) - 73 : int(x) + 74] for x in sub]))["WW-SS"]
                ww_sum += ww.sum(axis=0)
                nt += sub.size
        prof = ww_sum / max(nt, 1)
        pal_r = float(np.corrcoef(prof, prof[::-1])[0, 1])
        z = s1_coeffs(prof[None, :], t_ww, ALL_FREQS, detrend=True)[0]
        phi = float(np.degrees(-np.angle(z[F0_IDX])))
        if phi <= -180.0:
            phi += 360.0
        elif phi > 180.0:
            phi -= 360.0
        shifts[f"shift_{sh:+d}"] = {"phi_ww_deg": round(phi, 2), "palindrome_r": round(pal_r, 5), "n_dyads": int(nt)}
        print(f"  [S2 dyad symmetry shift={sh:+d}] phi={phi:+7.2f}°, pal_r={pal_r:.5f}, n={nt:,d}", flush=True)
    best_sh = min((-2, -1, 0, 1, 2), key=lambda sh: abs(abs(shifts[f"shift_{sh:+d}"]["phi_ww_deg"]) - 180.0))
    return {
        "file": str(bed_path),
        "n_raw_on_kept_chroms": n_raw,
        "median_bed_width": float(np.median(widths)) if widths else 0.0,
        "n_whole147_valid_unique": n_valid,
        "shifts": shifts,
        "recommended_shift_bp": int(best_sh),
    }


def parse_dm6_wig_gz(wig_gz: Path, keep_chroms: set[str]) -> dict[str, np.ndarray]:
    """Parse GSE267055 variableStep wig.gz with 1-based half-integer coords (e.g., 259.5 -> 0-based left base 258)."""
    out: dict[str, list[int]] = {c: [] for c in keep_chroms}
    cur_c = None
    with gzip.open(wig_gz, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith("variableStep"):
                m = re.search(r"chrom=(\S+)", line)
                c = m.group(1) if m else None
                if c and not c.startswith("chr"):
                    c = "chr" + c
                cur_c = c if c in keep_chroms else None
            elif line.startswith(("track", "#", "fixedStep")):
                continue
            elif cur_c is not None:
                parts = line.split()
                if len(parts) >= 2:
                    # 1-based midpoint 259.5 between 1-based bases 259 & 260 -> 0-based bases 258 & 259!
                    pos0 = int(float(parts[0]) - 0.5) - 1
                    out[cur_c].append(pos0)
    return {c: np.array(v, dtype=np.int64) for c, v in out.items()}


def parse_ce11_bed_gz(bed_gz: Path, keep_chroms: set[str]) -> dict[str, dict[str, np.ndarray]]:
    """Parse C. elegans GSE280347 *_dip.bed.gz -> per-strand 0-based start coordinates (normalizing chr prefix)."""
    out = {"+": {c: [] for c in keep_chroms}, "-": {c: [] for c in keep_chroms}}
    widths = []
    with gzip.open(bed_gz, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 6:
                continue
            c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
            if c not in keep_chroms:
                continue
            st, en = int(p[1]), int(p[2])
            if len(widths) < 10000:
                widths.append(en - st)
            strand = p[5].strip()
            if strand in ("+", "-"):
                out[strand][c].append(st)
    print(f"    parsed {bed_gz.name}: width_med={np.median(widths) if widths else 0}, +={sum(len(v) for v in out['+'].values()):,d}, -={sum(len(v) for v in out['-'].values()):,d}", flush=True)
    return {st: {c: np.array(v, dtype=np.int64) for c, v in d.items()} for st, d in out.items()}


def main() -> None:
    t0 = time.time()
    print("=== Track 5 Stage & Sequence-Only QC (Prereg 9ed0811) ===", flush=True)
    manifest = {}
    for rel, url in DOWNLOADS.items():
        manifest[rel] = download_file(url, EXT_DIR / rel)

    # Extract GEO tars
    for sub, tarname in [("dm6/gse267055", "dm6/GSE267055_RAW.tar"), ("ce11/gse280347", "ce11/GSE280347_RAW.tar")]:
        edir = EXT_DIR / sub
        if not edir.exists() or not any(edir.iterdir()):
            edir.mkdir(parents=True, exist_ok=True)
            print(f"  Extracting {tarname} ...", flush=True)
            with tarfile.open(EXT_DIR / tarname) as tf:
                tf.extractall(edir)

    print("\n--- Loading dm6 & building whole-147-bp mask ---", flush=True)
    dm6_seqs = load_fasta(EXT_DIR / "dm6/dm6.fa.gz", DM6_CHROMS)
    dm6_win, dm6_mask_stats = build_whole147_mask(
        dm6_seqs, EXT_DIR / "dm6/rmsk.txt.gz", EXT_DIR / "dm6/simpleRepeat.txt.gz", EXT_DIR / "dm6/dm6_whole147_mask.npz"
    )

    print("\n--- Sequence-only WW/SS symmetry check on withheld Drosophila S2 dyads ---", flush=True)
    s2_qc = audit_s2_dyads_symmetry(dm6_seqs, dm6_win, EXT_DIR / "dm6/S2_nucleosome_map.bed")

    print("\n--- Sequence-only dipyrimidine centering check on GSE267055 (Drosophila) ---", flush=True)
    dm_dir = EXT_DIR / "dm6/gse267055"
    dm_files = sorted(dm_dir.glob("*"))
    print("  dm6 extracted files:", [p.name for p in dm_files], flush=True)
    dm_p = next(p for p in dm_files if "UV0hr_A1_1bp_dipy_inbetween_plusstrand" in p.name)
    dm_m = next(p for p in dm_files if "UV0hr_A1_1bp_dipy_inbetween_minusstrand" in p.name)
    dm_coords = {
        "+": parse_dm6_wig_gz(dm_p, set(DM6_CHROMS)),
        "-": parse_dm6_wig_gz(dm_m, set(DM6_CHROMS)),
    }
    dm_center_qc = check_dipyrimidine_centering(dm6_seqs, dm_coords, "GSE267055_dmWT_UV0hr_A1")

    print("\n--- Loading ce11 & building whole-147-bp mask ---", flush=True)
    ce11_seqs = load_fasta(EXT_DIR / "ce11/ce11.fa.gz", CE11_CHROMS)
    ce11_win, ce11_mask_stats = build_whole147_mask(
        ce11_seqs, EXT_DIR / "ce11/rmsk.txt.gz", EXT_DIR / "ce11/simpleRepeat.txt.gz", EXT_DIR / "ce11/ce11_whole147_mask.npz"
    )

    print("\n--- Probing official Frøkjær-Jensen PATC_2_0 binary on ce11 ---", flush=True)
    _, patc_stats = compute_ce11_patc_masks(
        ce11_seqs, EXT_DIR / "ce11/NewPATC052115Balanced", EXT_DIR / "ce11", EXT_DIR / "ce11/ce11_patc_scores.npz"
    )

    print("\n--- Sequence-only dipyrimidine centering check on GSE280347 (C. elegans) ---", flush=True)
    ce_dir = EXT_DIR / "ce11/gse280347"
    ce_files = sorted(ce_dir.glob("*"))
    print("  ce11 extracted files:", [p.name for p in ce_files[:8]], f"... ({len(ce_files)} total)", flush=True)
    ce_cpd0 = next(p for p in ce_files if "R1WTL1CPD0h_dip.bed.gz" in p.name)
    ce_nak = next(p for p in ce_files if "R1WTL1CPDnak_dip.bed.gz" in p.name)
    ce_coords_0h = parse_ce11_bed_gz(ce_cpd0, set(CE11_CHROMS))
    ce_center_qc_0h = check_dipyrimidine_centering(ce11_seqs, ce_coords_0h, "GSE280347_R1_CPD_0h", offsets=range(0, 10))
    ce_coords_nak = parse_ce11_bed_gz(ce_nak, set(CE11_CHROMS))
    ce_center_qc_nak = check_dipyrimidine_centering(ce11_seqs, ce_coords_nak, "GSE280347_R1_CPD_nak", offsets=range(0, 10))

    res = {
        "prereg_tag": "prereg-v2-crossphylum-healthy-cfdna",
        "prereg_commit": "9ed0811",
        "stage": "sequence_only_staging_and_qc_ZERO_EVENT_PHASE_COMPUTED",
        "runtime_sec": round(time.time() - t0, 1),
        "manifest": manifest,
        "dm6_mask": dm6_mask_stats,
        "dm6_s2_dyad_symmetry_qc": s2_qc,
        "dm6_gse267055_centering_qc": dm_center_qc,
        "ce11_mask": ce11_mask_stats,
        "ce11_patc": patc_stats,
        "ce11_gse280347_centering_qc": {
            "R1_CPD_0h": ce_center_qc_0h,
            "R1_CPD_nak": ce_center_qc_nak,
        },
    }
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    print(f"\nDONE in {time.time() - t0:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
