#!/usr/bin/env python3
"""Unified Split-Locked Asset Stager for Corduroy (`DEV`, `VAL_DEV`, `VAULT_FINAL`).

STRICT SPLIT & VAULT GUARD:
- Very first statement in `main()` calls `enforce_corduroy_split_lock(args.split, caller_path=Path(__file__))`.
- Supports `--split DEV`, `--split VAL_DEV`, and `--split VAULT_FINAL`.
- Every chromosome/GTF/BED/MAF/WIG/bigWig/FASTA parser loop enforces split isolation as its
  VERY FIRST check (`_chrom_allowed(c, target_set, split)`), so `VAULT_FINAL` chromosomes
  are NEVER read when `split != "VAULT_FINAL"`, and `VAL_DEV` is NEVER read on `DEV`.
- All `.npz` reads pass through `guarded_np_load(..., split, caller_path=...)`.
- Frozen `DEV` DLD-1 `>= 2` read cutoffs from Pass 22 (`DLD1_PARENTAL_CUTOFF_GE2`,
  `DLD1_NELFC_CUTOFF_GE2`) and `D_min_bp` from `results/cp0_g03_dyads_acf.json` (`200`) are
  applied identically across splits.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gc
import gzip
import hashlib
import json
import subprocess
import sys
import time
import urllib.request
import zlib
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

from core import DEV_CHROMS, VAL_DEV_CHROMS, is_held_out, is_vault_final
from data_loaders import (
    MMRD_SIGS,
    SINGLE_SIGS,
    TRACK1_ARMS,
    _canon_mut_key,
)
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_np_load
from pilot.cp0_cp1.dsp_core import greedy_thin_sorted
from weft_phase.dsp import BASE_LUT, greedy_thin_positions

VAULT_CHROMS = ("chr2", "chr8", "chr10", "chr16", "chr20")

DATA_DIR = REPO_ROOT / "data"
T2_DIR = DATA_DIR / "tracks" / "track2_integrations"
T4_DIR = DATA_DIR / "tracks" / "track4"
STAGED_DIR = DATA_DIR / "staged"
K_TWINS_CACHE = REPO_ROOT / "investigations" / "k_twins_power" / "cache"
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
RAW_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_raw")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
VAULT_CACHE = Path("/home/oliver/data/weft_phase_ext/corduroy_vault_cache")

# Frozen from DEV chr-wide unit_1read in pass22_proseq_independent_dev.json (1.5 * unit_1read)
DLD1_PARENTAL_CUTOFF_GE2 = 1.4367749691009521
DLD1_NELFC_CUTOFF_GE2 = 0.5258505195379257
VAULT_CHEM_DYADS_SHA256 = "23e5fbb23b60d2199eafbafb5728e205be18d1841aae13518e3b65686d84e22b"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_vault_chem_dyads_sha256(chem_path: Path, expected_sha256: str = VAULT_CHEM_DYADS_SHA256) -> str:
    """Verify legacy vault chemical dyad table SHA256 before reading (Steer 78c)."""
    actual = _sha256_file(chem_path)
    if actual != expected_sha256:
        raise RuntimeError(
            f"REFUSED (Steer 78c): Vault chemical dyad SHA256 mismatch for {chem_path}: "
            f"got {actual}, expected {expected_sha256}"
        )
    return actual


def _download(url: str, dst: Path) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 1000:
        return dst
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as out:
        while True:
            buf = r.read(1 << 20)
            if not buf:
                break
            out.write(buf)
    tmp.replace(dst)
    print(f"  Downloaded {dst.name} ({dst.stat().st_size / 1e6:.1f} MB)", flush=True)
    return dst


def split_chroms_tuple(split: str) -> tuple[str, ...]:
    if split == "DEV":
        return tuple(sorted(DEV_CHROMS["human"]))
    if split == "VAL_DEV":
        return tuple(sorted(VAL_DEV_CHROMS["human"]))
    if split == "VAULT_FINAL":
        return tuple(sorted(VAULT_CHROMS))
    raise PermissionError(f"REFUSED: unsupported split={split!r}")


def chrom_allowed(chrom: str, target_set: set[str], split: str) -> bool:
    if split != "VAULT_FINAL" and is_vault_final("human", chrom):
        return False
    if split == "DEV" and is_held_out("human", chrom, allow_val_dev=False):
        return False
    if split == "VAL_DEV" and is_held_out("human", chrom, allow_val_dev=True):
        return False
    return chrom in target_set


def _cache_dir_for_split(split: str) -> Path:
    return VAULT_CACHE if split == "VAULT_FINAL" else K_TWINS_CACHE


def _proseq_cache_dir_for_split(split: str) -> Path:
    return VAULT_CACHE if split == "VAULT_FINAL" else STAGE2B_CACHE


def _split_tag(split: str) -> str:
    if split == "DEV":
        return "dev"
    if split == "VAL_DEV":
        return "val_dev"
    if split == "VAULT_FINAL":
        return "vault"
    raise ValueError(split)


def _dyad_tag(split: str) -> str:
    if split == "DEV":
        return "dev"
    if split == "VAL_DEV":
        return "valdev"
    if split == "VAULT_FINAL":
        return "vault"
    raise ValueError(split)


def load_hg38_seqs_for_split(split: str, target_chroms: tuple[str, ...]) -> dict[str, str]:
    target_set = set(target_chroms)
    seqs: dict[str, str] = {}
    cur = None
    keep_cur = False
    buf: list[str] = []
    with gzip.open(DATA_DIR / "shared" / "hg38.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
                keep_cur = chrom_allowed(cur, target_set, split)  # VERY FIRST GUARD
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
    return seqs


def load_hg19_seqs_for_split(split: str, target_chroms: tuple[str, ...]) -> dict[str, str]:
    target_set = set(target_chroms)
    seqs: dict[str, str] = {}
    cur = None
    keep_cur = False
    buf: list[str] = []
    with gzip.open(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
                keep_cur = chrom_allowed(cur, target_set, split)  # VERY FIRST GUARD
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
    return seqs


def stage_hg38_masks_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    caller: Path,
    out_dir: Path | None = None,
) -> Path:
    """Build or verify `hg38_<split>_masks.npz` (exact mirror of data_loaders.py:108-162)."""
    target_set = set(target_chroms)
    cdir = _cache_dir_for_split(split) if out_dir is None else out_dir
    cdir.mkdir(parents=True, exist_ok=True)
    tag = _split_tag(split)
    mask_cache = cdir / f"hg38_{tag}_masks.npz"
    if mask_cache.exists() and mask_cache.stat().st_size > 1000:
        z = guarded_np_load(mask_cache, split, caller_path=caller)
        _ = [z[f"win_{c}"] for c in target_chroms]
        print(f"  [Masks {split}] Using existing cache: {mask_cache.name}", flush=True)
        return mask_cache

    lens = {c: len(hg38_seqs[c]) for c in target_chroms}
    base_ok = {c: np.zeros(lens[c], dtype=np.bool_) for c in target_chroms}
    with gzip.open(DATA_DIR / "ref" / "hg38_k50.umap.bed.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            base_ok[c][max(0, int(p[1])) : min(lens[c], int(p[2]))] = True

    for c in target_chroms:
        b = BASE_LUT[np.frombuffer(hg38_seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        base_ok[c] &= (b < 4)

    with gzip.open(DATA_DIR / "shared" / "hg38_rmsk.txt.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8:
                continue
            c = p[5]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            base_ok[c][max(0, int(p[6])) : min(lens[c], int(p[7]))] = False

    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    if trf_gz.exists():
        with gzip.open(trf_gz, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) < 4:
                    continue
                c = p[1]
                if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                    continue
                base_ok[c][max(0, int(p[2])) : min(lens[c], int(p[3]))] = False

    win_ok: dict[str, np.ndarray] = {}
    save_d: dict[str, np.ndarray] = {}
    for c in target_chroms:
        ok = base_ok[c]
        n = ok.size
        cs = np.concatenate(([0], np.cumsum(~ok, dtype=np.int32)))
        w = np.zeros(n, dtype=np.bool_)
        w[73 : n - 74] = (cs[147 : n] - cs[0 : n - 147]) == 0
        win_ok[c] = w
        save_d[f"base_{c}"] = base_ok[c]
        save_d[f"win_{c}"] = win_ok[c]

    np.savez_compressed(mask_cache, **save_d)
    print(f"  [Masks {split}] Staged -> {mask_cache}", flush=True)
    return mask_cache


class FastChainLiftOverAnySplit:
    """Vectorized 1-bp hg19 -> hg38 chain liftover restricted strictly to `target_chroms` & `split`."""

    def __init__(self, chain_gz: Path, target_chroms: tuple[str, ...], split: str):
        keep_chroms = set(target_chroms)
        blocks_by_c: dict[str, list[tuple[int, int, str, int, int, int]]] = defaultdict(list)
        with gzip.open(chain_gz, "rt", encoding="ascii", errors="ignore") as fh:
            cur_score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = 1
            keep_chain = False
            for line in fh:
                if line.startswith("chain "):
                    p = line.split()
                    cur_score = int(p[1])
                    t_name, q_name = p[2], p[7]
                    if (not chrom_allowed(t_name, keep_chroms, split)) or (
                        not chrom_allowed(q_name, keep_chroms, split)
                    ):  # VERY FIRST GUARD
                        keep_chain = False
                        continue
                    t_pos = int(p[5])
                    q_size = int(p[8])
                    q_strand = 1 if p[9] == "+" else -1
                    q_pos = int(p[10])
                    keep_chain = True
                elif keep_chain:
                    s = line.strip()
                    if not s:
                        keep_chain = False
                        continue
                    p = s.split()
                    size = int(p[0])
                    if size > 0:
                        q_start = q_pos if q_strand == 1 else (q_size - q_pos - 1)
                        blocks_by_c[t_name].append((t_pos, t_pos + size, q_name, q_start, q_strand, cur_score))
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        keep_chain = False

        self.chrom_list = sorted(keep_chroms)
        self.c_to_i = {c: i for i, c in enumerate(self.chrom_list)}
        self.starts: dict[str, np.ndarray] = {}
        self.ends: dict[str, np.ndarray] = {}
        self.q_starts: dict[str, np.ndarray] = {}
        self.q_strands: dict[str, np.ndarray] = {}
        self.q_cidx: dict[str, np.ndarray] = {}

        for c in self.chrom_list:
            blks = blocks_by_c.get(c, [])
            blks.sort(key=lambda x: (-x[5], x[0]))
            acc_s, acc_e, acc_m = [], [], []
            for ts, te, qn, qs, qst, _ in blks:
                pos = bisect.bisect_right(acc_s, ts)
                if pos > 0 and acc_e[pos - 1] > ts:
                    continue
                if pos < len(acc_s) and acc_s[pos] < te:
                    continue
                acc_s.insert(pos, ts)
                acc_e.insert(pos, te)
                acc_m.insert(pos, (self.c_to_i[qn], qs, qst))
            self.starts[c] = np.array(acc_s, dtype=np.int64)
            self.ends[c] = np.array(acc_e, dtype=np.int64)
            if acc_m:
                m_arr = np.array(acc_m, dtype=np.int64)
                self.q_cidx[c] = m_arr[:, 0]
                self.q_starts[c] = m_arr[:, 1]
                self.q_strands[c] = m_arr[:, 2]
            else:
                e0 = np.empty(0, dtype=np.int64)
                self.q_cidx[c], self.q_starts[c], self.q_strands[c] = e0, e0, e0

    def lift_batch(self, chrom: str, pos0: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        st = self.starts[chrom]
        en = self.ends[chrom]
        if st.size == 0 or pos0.size == 0:
            z = np.zeros(pos0.size, dtype=np.bool_)
            e = np.zeros(pos0.size, dtype=np.int64)
            return z, e, e
        idx = np.searchsorted(st, pos0, side="right") - 1
        ic = np.maximum(idx, 0)
        in_blk = (idx >= 0) & (pos0 < en[ic])
        off = pos0 - st[ic]
        q_pos = self.q_starts[chrom][ic] + self.q_strands[chrom][ic] * off
        return in_blk & (self.q_strands[chrom][ic] == 1), self.q_cidx[chrom][ic], q_pos


def _build_lut_with_sbs17b_meta():
    """Exact mirror of data_loaders._build_signature_lookups() plus per-(sample, mut, tri) P(SBS17b)."""
    aliquot_to_sp: dict[str, str] = {}
    sp_to_proj: dict[str, str] = {}
    pcawg_all_ids: set[str] = set()
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aliquot_to_sp[row["aliquot_id"]] = row["icgc_specimen_id"]
            sp_to_proj[row["icgc_specimen_id"]] = row.get("dcc_project_code", "?")
            for v in row.values():
                if v:
                    pcawg_all_ids.add(v.strip())

    pcawg_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    pcawg_p17b: dict[tuple[str, str, str], float] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        sigs = header[4:]
        s_idx = {s: i for i, s in enumerate(sigs)}
        i7a, i7b = s_idx["SBS7a"], s_idx["SBS7b"]
        i17b = s_idx["SBS17b"]
        mmrd_idx = [s_idx[s] for s in MMRD_SIGS if s in s_idx]
        for row in r:
            sp = row[0]
            pcawg_all_ids.add(sp)
            vals = np.array([float(x) for x in row[4:]], dtype=np.float64)
            best_i = int(np.argmax(vals))
            best_s = sigs[best_i]
            best_p = float(vals[best_i])
            hits = []
            if best_p >= 0.70:
                if best_s == "SBS4":
                    if sp_to_proj.get(sp, "").startswith("LI") or sp_to_proj.get(sp, "") == "LIRI-JP":
                        hits.append("SBS4_LiverICGC")
                elif best_s in SINGLE_SIGS:
                    hits.append(best_s)
            if float(vals[i7a] + vals[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                hits.append("SBS7a+7b")
            if float(vals[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                hits.append("MMRd_pool")
            if hits:
                k = (sp, row[2], row[3])
                pcawg_lut[k] = tuple(hits)
                if "SBS17b" in hits:
                    pcawg_p17b[k] = float(vals[i17b])

    with open(DATA_DIR / "shared" / "nonpcawg" / "sigProfiler_SBS_signatures_2019_05_22.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        h_sig = next(r)
        mat_sigs = h_sig[2:]
        W_dict = {(row[0], row[1]): np.array([float(x) for x in row[2:]], dtype=np.float64) for row in r}

    nonp_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    nonp_p17b: dict[tuple[str, str, str], float] = {}
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        r = csv.DictReader(fh)
        common_sigs = [s for s in mat_sigs if s in (r.fieldnames or [])]
        mat_idx = [mat_sigs.index(s) for s in common_sigs]
        W_sub = {k: v[mat_idx] for k, v in W_dict.items()}
        cs_idx = {s: i for i, s in enumerate(common_sigs)}
        i7a, i7b = cs_idx["SBS7a"], cs_idx["SBS7b"]
        i17b = cs_idx["SBS17b"]
        mmrd_idx = [cs_idx[s] for s in MMRD_SIGS if s in cs_idx]
        for row in r:
            samp = row["Sample Names"]
            if samp in pcawg_all_ids:
                continue
            ct = row.get("Cancer Types", "")
            e = np.array([float(row[s]) for s in common_sigs], dtype=np.float64)
            if e.sum() <= 0:
                continue
            for ctx_key, w_vec in W_sub.items():
                num = e * w_vec
                tot = float(num.sum())
                if tot <= 0.0:
                    continue
                probs = num / tot
                best_i = int(np.argmax(probs))
                best_s = common_sigs[best_i]
                best_p = float(probs[best_i])
                hits = []
                if best_p >= 0.70:
                    if best_s == "SBS4":
                        if "Lung" in ct:
                            hits.append("SBS4_LungNonPCAWG")
                    elif best_s in SINGLE_SIGS:
                        hits.append(best_s)
                if float(probs[i7a] + probs[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                    hits.append("SBS7a+7b")
                if float(probs[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                    hits.append("MMRd_pool")
                if hits:
                    k = (samp, ctx_key[0], ctx_key[1])
                    nonp_lut[k] = tuple(hits)
                    if "SBS17b" in hits:
                        nonp_p17b[k] = float(probs[i17b])

    return pcawg_lut, nonp_lut, pcawg_p17b, nonp_p17b, aliquot_to_sp


def stage_sbs17b_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    caller: Path,
    fast_lo: FastChainLiftOverAnySplit | None = None,
    hg19_seqs: dict[str, str] | None = None,
    out_dir: Path | None = None,
    legacy_track1_check: bool = True,
) -> Path:
    """Stage `SBS17b` (positions, donor IDs, donor_labels, posteriors, subtypes) matching data_loaders.py."""
    target_set = set(target_chroms)
    cdir = _cache_dir_for_split(split) if out_dir is None else out_dir
    cdir.mkdir(parents=True, exist_ok=True)
    if legacy_track1_check and split in ("DEV", "VAL_DEV") and out_dir is None:
        legacy_p = K_TWINS_CACHE / f"track1_{split.lower()}_win147.npz"
        if legacy_p.exists():
            z = guarded_np_load(legacy_p, split, caller_path=caller)
            _ = [z[f"SBS17b__{c}__p"] for c in target_chroms]
            print(f"  [SBS17b {split}] Using existing Track 1 cache: {legacy_p.name}", flush=True)
            return legacy_p

    out_name = f"track1_sbs17b_{_split_tag(split)}_win147.npz"
    out_npz = cdir / out_name
    if out_npz.exists() and out_npz.stat().st_size > 1000:
        z = guarded_np_load(out_npz, split, caller_path=caller)
        _ = [z[f"SBS17b__{c}__p"] for c in target_chroms]
        print(f"  [SBS17b {split}] Using existing cache: {out_npz.name}", flush=True)
        return out_npz

    if hg19_seqs is None:
        hg19_seqs = load_hg19_seqs_for_split(split, target_chroms)
    if fast_lo is None:
        fast_lo = FastChainLiftOverAnySplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", target_chroms, split)
    pcawg_lut, nonp_lut, pcawg_p17b, nonp_p17b, aliquot_to_sp = _build_lut_with_sbs17b_meta()

    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    raw_p: dict[str, list[int]] = {c: [] for c in target_chroms}
    raw_d: dict[str, list[int]] = {c: [] for c in target_chroms}
    raw_r: dict[str, list[int]] = {c: [] for c in target_chroms}
    raw_p17: dict[str, list[float]] = {c: [] for c in target_chroms}
    raw_sub: dict[str, list[int]] = {c: [] for c in target_chroms}

    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = (
            hdr.index("Reference_Allele"),
            hdr.index("Tumor_Seq_Allele2"),
            hdr.index("Tumor_Sample_Barcode"),
            hdr.index("ref_context"),
        )
        for line in fh:
            p = line.split("\t")
            c = p[ic] if p[ic].startswith("chr") else ("chr" + p[ic])
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[ivt] != "SNP":
                continue
            sp = aliquot_to_sp.get(p[it])
            if sp is None:
                continue
            ctx = p[iref]
            if len(ctx) < 12:
                continue
            key = _canon_mut_key(ctx[9:12], p[ir], p[ia])
            if key is None:
                continue
            arms = pcawg_lut.get((sp, key[0], key[1]))
            if arms is None:
                continue
            pos0 = int(p[ip]) - 1
            did = _did("P:" + sp)
            if "SBS17b" in arms:
                raw_p[c].append(pos0)
                raw_d[c].append(did)
                raw_r[c].append(ord(p[ir].upper()))
                raw_p17[c].append(pcawg_p17b[(sp, key[0], key[1])])
                sub_code = {"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4
                raw_sub[c].append(sub_code)

    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            pos0 = int(p[6]) - 1
            s19 = hg19_seqs[c]
            if pos0 < 1 or pos0 >= len(s19) - 1:
                continue
            key = _canon_mut_key(s19[pos0 - 1 : pos0 + 2], p[8], p[9])
            if key is None:
                continue
            arms = nonp_lut.get((p[1], key[0], key[1]))
            if arms is None:
                continue
            did = _did("N:" + p[1])
            if "SBS17b" in arms:
                raw_p[c].append(pos0)
                raw_d[c].append(did)
                raw_r[c].append(ord(p[8].upper()))
                raw_p17[c].append(nonp_p17b[(p[1], key[0], key[1])])
                sub_code = {"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4
                raw_sub[c].append(sub_code)

    by_c = {tc: ([], [], [], []) for tc in target_chroms}
    for c in target_chroms:
        if not chrom_allowed(c, target_set, split) or not raw_p[c]:  # VERY FIRST GUARD
            continue
        pos19 = np.asarray(raw_p[c], dtype=np.int64)
        dids = np.asarray(raw_d[c], dtype=np.int32)
        rbs = np.asarray(raw_r[c], dtype=np.uint8)
        p17 = np.asarray(raw_p17[c], dtype=np.float64)
        subc = np.asarray(raw_sub[c], dtype=np.int8)
        ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
        if not np.any(ok):
            continue
        q_ci, q_pos, dids, rbs, p17, subc = q_ci[ok], q_pos[ok], dids[ok], rbs[ok], p17[ok], subc[ok]
        for ti, tc in enumerate(fast_lo.chrom_list):
            if not chrom_allowed(tc, target_set, split):  # VERY FIRST GUARD
                continue
            m_t = q_ci == ti
            if not np.any(m_t):
                continue
            tp, td, tr, tp17, ts = q_pos[m_t], dids[m_t], rbs[m_t], p17[m_t], subc[m_t]
            s38 = hg38_seqs[tc]
            w38 = win_ok[tc]
            inb = (tp >= 80) & (tp < len(s38) - 80)
            tp, td, tr, tp17, ts = tp[inb], td[inb], tr[inb], tp17[inb], ts[inb]
            if tp.size == 0:
                continue
            vm = w38[tp]
            tp, td, tr, tp17, ts = tp[vm], td[vm], tr[vm], tp17[vm], ts[vm]
            if tp.size == 0:
                continue
            s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
            ref_ok = s_bytes[tp] == tr
            tp, td, tp17, ts = tp[ref_ok], td[ref_ok], tp17[ref_ok], ts[ref_ok]
            if tp.size:
                by_c[tc][0].append(tp)
                by_c[tc][1].append(td)
                by_c[tc][2].append(tp17)
                by_c[tc][3].append(ts)

    save_d: dict[str, np.ndarray] = {}
    tot_n = 0
    for tc in target_chroms:
        if not by_c[tc][0]:
            rec_p = np.empty(0, dtype=np.int64)
            rec_d = np.empty(0, dtype=np.int32)
            rec_p17 = np.empty(0, dtype=np.float64)
            rec_s = np.empty(0, dtype=np.int8)
        else:
            tp = np.concatenate(by_c[tc][0])
            td = np.concatenate(by_c[tc][1])
            tp17 = np.concatenate(by_c[tc][2])
            ts = np.concatenate(by_c[tc][3])
            order = np.lexsort((tp, td))
            tp, td, tp17, ts = tp[order], td[order], tp17[order], ts[order]
            keep = np.zeros(tp.size, dtype=np.bool_)
            last_d = -1
            last_p = -10**9
            for idx_k in range(tp.size):
                dc = int(td[idx_k])
                pc = int(tp[idx_k])
                if dc != last_d or (pc - last_p) >= 200:
                    keep[idx_k] = True
                    last_d = dc
                    last_p = pc
            tp, td, tp17, ts = tp[keep], td[keep], tp17[keep], ts[keep]
            po = np.argsort(tp)
            rec_p, rec_d, rec_p17, rec_s = tp[po], td[po], tp17[po], ts[po]
        save_d[f"SBS17b__{tc}__p"] = rec_p
        save_d[f"SBS17b__{tc}__d"] = rec_d
        save_d[f"SBS17b__{tc}__p17"] = rec_p17
        save_d[f"SBS17b__{tc}__subc"] = rec_s
        tot_n += int(rec_p.size)

    labels_ordered = [""] * len(donor_id_map)
    for lbl, did_v in donor_id_map.items():
        labels_ordered[did_v] = lbl
    save_d["donor_labels"] = np.asarray(labels_ordered, dtype=str)
    np.savez_compressed(out_npz, **save_d)
    print(f"  [SBS17b {split}] Staged {tot_n:,} thinned muts across {len(labels_ordered)} donors -> {out_npz.name}", flush=True)
    return out_npz


def stage_pfv_for_split(
    arm_name: str,
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    caller: Path,
    out_dir: Path | None = None,
    raw_files_override: list[Path] | None = None,
) -> Path:
    """Exact mirror of data_loaders.load_track2_arm() for PFV_WT & PFV_Naked."""
    target_set = set(target_chroms)
    cdir = _cache_dir_for_split(split) if out_dir is None else out_dir
    cdir.mkdir(parents=True, exist_ok=True)
    if out_dir is None and split in ("DEV", "VAL_DEV"):
        leg_p = K_TWINS_CACHE / f"track2_{arm_name}_{split.lower()}.npz"
        if leg_p.exists():
            z = guarded_np_load(leg_p, split, caller_path=caller)
            _ = [z[c] for c in target_chroms]
            print(f"  [PFV {arm_name} {split}] Using existing cache: {leg_p.name}", flush=True)
            return leg_p

    out_npz = cdir / f"track2_{arm_name}_{_split_tag(split)}.npz"
    if out_npz.exists() and out_npz.stat().st_size > 100:
        z = guarded_np_load(out_npz, split, caller_path=caller)
        _ = [z[c] for c in target_chroms]
        print(f"  [PFV {arm_name} {split}] Using existing cache: {out_npz.name}", flush=True)
        return out_npz

    specs = {
        "PFV_Cellular_WT_hg38": (sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), 4000),
        "PFV_InVitro_NakedDNA_hg38": ([T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], 4006),
    }
    raw_files, seed = specs[arm_name]
    files = raw_files if raw_files_override is None else raw_files_override

    raw_by_c: dict[str, set[int]] = {c: set() for c in target_chroms}
    for fp in files:
        op = gzip.open if fp.suffix == ".gz" else open
        with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                    continue
                raw_by_c[c].add(int(p[1]))

    thinned: dict[str, np.ndarray] = {}
    tot_n = 0
    for c in target_chroms:
        arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
        if arr.size == 0:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        l_c = len(hg38_seqs[c])
        arr = arr[(arr >= 80) & (arr < l_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        thinned[c] = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
        tot_n += int(thinned[c].size)

    np.savez_compressed(out_npz, **thinned)
    print(f"  [PFV {arm_name} {split}] Staged {tot_n:,} thinned sites -> {out_npz.name}", flush=True)
    return out_npz


def stage_uv_for_split(
    arm_name: str,
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    caller: Path,
    fast_lo: FastChainLiftOverAnySplit | None = None,
    out_dir: Path | None = None,
    raw_file_override: Path | None = None,
) -> Path:
    """Exact mirror of data_loaders.load_track4_uv_arm() for UV_CPD_Cell & UV_CPD_Naked."""
    target_set = set(target_chroms)
    cdir = _cache_dir_for_split(split) if out_dir is None else out_dir
    cdir.mkdir(parents=True, exist_ok=True)
    if out_dir is None and split in ("DEV", "VAL_DEV"):
        leg_p = K_TWINS_CACHE / f"track4_{arm_name}_{split.lower()}.npz"
        if leg_p.exists():
            z = guarded_np_load(leg_p, split, caller_path=caller)
            _ = [z[c] for c in target_chroms]
            print(f"  [UV {arm_name} {split}] Using existing cache: {leg_p.name}", flush=True)
            return leg_p

    out_npz = cdir / f"track4_{arm_name}_{_split_tag(split)}.npz"
    if out_npz.exists() and out_npz.stat().st_size > 100:
        z = guarded_np_load(out_npz, split, caller_path=caller)
        _ = [z[c] for c in target_chroms]
        print(f"  [UV {arm_name} {split}] Using existing cache: {out_npz.name}", flush=True)
        return out_npz

    specs = {
        "UV_CPD_Cellular_GSE119249": (T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz", 6001),
        "UV_CPD_NakedDNA_GSE119249": (T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz", 6002),
    }
    fpath_def, seed = specs[arm_name]
    fpath = fpath_def if raw_file_override is None else raw_file_override
    if fast_lo is None:
        fast_lo = FastChainLiftOverAnySplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", target_chroms, split)

    # load_bed_positions_split mirror (GSE119249 files are <250MB -> stride=1, max_lines_per_chrom=400_000)
    by_c_raw: dict[str, list[int]] = {c: [] for c in target_chroms}
    seen_c: dict[str, int] = defaultdict(int)
    sz_mb = fpath.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(fpath, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            seen_c[c] += 1
            if stride > 1 and (seen_c[c] % stride) != 0:
                continue
            if len(by_c_raw[c]) < 400_000:
                by_c_raw[c].append(int(p[1]))

    rng = np.random.default_rng(seed)
    by_c_tgt: dict[str, list[np.ndarray]] = {c: [] for c in target_chroms}
    for c in target_chroms:
        if not chrom_allowed(c, target_set, split) or not by_c_raw[c]:  # VERY FIRST GUARD
            continue
        arr = np.unique(np.asarray(by_c_raw[c], dtype=np.int64))
        if arr.size > 800_000:
            arr = np.sort(rng.choice(arr, size=800_000, replace=False))
        ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
        if not np.any(ok):
            continue
        q_ci, q_pos = q_ci[ok], q_pos[ok]
        for ti, tc in enumerate(fast_lo.chrom_list):
            if not chrom_allowed(tc, target_set, split):  # VERY FIRST GUARD
                continue
            m = q_ci == ti
            if np.any(m):
                by_c_tgt[tc].append(q_pos[m])

    thinned: dict[str, np.ndarray] = {}
    tot_n = 0
    for c in target_chroms:
        if not by_c_tgt[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_tgt[c]))
        l_c = len(hg38_seqs[c])
        arr = arr[(arr >= 80) & (arr < l_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        thinned[c] = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
        tot_n += int(thinned[c].size)

    np.savez_compressed(out_npz, **thinned)
    print(f"  [UV {arm_name} {split}] Staged {tot_n:,} thinned sites -> {out_npz.name}", flush=True)
    return out_npz


def stage_mnase_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win147_ok: dict[str, np.ndarray],
    out_dir: Path | None = None,
) -> Path:
    """Exact mirror of stage_corduroy_split_assets.stage_mnase_for_split (D_min=200 from cp0)."""
    sdir = STAGED_DIR if out_dir is None else out_dir
    out_tsv = sdir / f"human_gse36979_mnase_{_dyad_tag(split)}_dyads.tsv.gz"
    if out_tsv.exists() and out_tsv.stat().st_size > 1000:
        print(f"  [MNase {split}] Using existing staged TSV: {out_tsv.name}", flush=True)
        return out_tsv

    from pyliftover import LiftOver

    target_set = set(target_chroms)
    wig36 = RAW_DIR / "GSE36979_mnase_mids_combined_147.wig.gz"
    _download(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36979/suppl/GSE36979_mnase_mids_combined_147.wig.gz",
        wig36,
    )
    lo18 = LiftOver(str(DATA_DIR / "ref" / "hg18ToHg38.over.chain.gz"))

    mn_bins18: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in target_chroms}
    cur_c = None
    cur_pos = 0
    cur_step = 1
    proc = subprocess.Popen(["gzip", "-dc", str(wig36)], stdout=subprocess.PIPE, text=True, encoding="ascii", errors="ignore")
    if proc.stdout is None:
        raise RuntimeError("Failed to open gzip stream for GSE36979")
    for line in proc.stdout:
        c0 = line[0]
        if c0 == "f" and line.startswith("fixedStep"):
            cur_c = None
            cur_pos = 1
            cur_step = 1
            for tok in line.split():
                if tok.startswith("chrom="):
                    c18 = tok.split("=", 1)[1]
                    cur_c = c18 if chrom_allowed(c18, target_set, split) else None  # VERY FIRST GUARD
                elif tok.startswith("start="):
                    cur_pos = int(tok.split("=", 1)[1])
                elif tok.startswith("step="):
                    cur_step = int(tok.split("=", 1)[1])
            continue
        if c0 in ("t", "b", "#", "v") or cur_c is None:
            continue
        if c0 != "0" or line != "0\n":
            val = float(line)
            if val >= 3.0:
                b = cur_pos // 60
                cur = mn_bins18[cur_c].get(b)
                if cur is None or val > cur[1]:
                    mn_bins18[cur_c][b] = (cur_pos - 1, val)
        cur_pos += cur_step
    proc.stdout.close()
    proc.wait()

    cp0_acf_path = REPO_ROOT / "results" / "archive" / "cp0_legacy" / "cp0_g03_dyads_acf.json"
    d_min = int(json.loads(cp0_acf_path.read_text(encoding="utf-8"))["human_GSE296340"]["spatial_acf"]["D_min_bp"])
    mn_raw38: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in target_chroms}
    for c18, bins in mn_bins18.items():
        if not chrom_allowed(c18, target_set, split) or not bins:  # VERY FIRST GUARD
            continue
        vals = list(bins.values())
        pa = np.array([v[0] for v in vals], dtype=np.int64)
        sa = np.array([v[1] for v in vals], dtype=np.float64)
        acc = greedy_thin_sorted(pa, sa, d_min=d_min)
        for p18, sc in zip(pa[acc], sa[acc]):
            lv = lo18.convert_coordinate(c18, int(p18))
            if not lv or len(lv) != 1:
                continue
            c38, p38, _, _ = lv[0]
            if not chrom_allowed(c38, target_set, split):  # VERY FIRST GUARD
                continue
            l_c = len(hg38_seqs[c38])
            if 73 <= p38 < l_c - 74 and win147_ok[c38][p38]:
                mn_raw38[c38][0].append(int(p38))
                mn_raw38[c38][1].append(float(sc))

    sdir.mkdir(parents=True, exist_ok=True)
    tot_mn = 0
    with gzip.open(out_tsv, "wt", encoding="ascii") as fh:
        fh.write("chrom\tpos0\tscore\n")
        for c in target_chroms:
            pl, sl = mn_raw38[c]
            if not pl:
                continue
            pa = np.array(pl, dtype=np.int64)
            sa = np.array(sl, dtype=np.float64)
            acc = greedy_thin_sorted(pa, sa, d_min=d_min)
            tot_mn += int(acc.size)
            for p_v, s_v in zip(pa[acc], sa[acc]):
                fh.write(f"{c}\t{int(p_v)}\t{float(s_v):.4f}\n")
    print(f"  [MNase {split}] Staged {tot_mn:,} thinned hg38 dyads -> {out_tsv}", flush=True)
    return out_tsv


def _load_gencode_tss_tes_any_split(split: str, target_chroms: tuple[str, ...]) -> tuple[dict, dict, dict, dict]:
    target_set = set(target_chroms)
    txs: dict[str, list[tuple[int, int, int]]] = {c: [] for c in target_chroms}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[2] != "transcript":
                continue
            if 'gene_type "protein_coding"' not in p[8] and 'transcript_type "protein_coding"' not in p[8]:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            txs[c].append((s0, e0, st))
    out_s0, out_e0, out_tss, out_st = {}, {}, {}, {}
    for c in target_chroms:
        arr = sorted(set(txs[c]))
        if not arr:
            out_s0[c] = out_e0[c] = out_tss[c] = np.empty(0, dtype=np.int64)
            out_st[c] = np.empty(0, dtype=np.int8)
            continue
        out_s0[c] = np.asarray([x[0] for x in arr], dtype=np.int64)
        out_e0[c] = np.asarray([x[1] for x in arr], dtype=np.int64)
        out_st[c] = np.asarray([x[2] for x in arr], dtype=np.int8)
        out_tss[c] = np.where(out_st[c] > 0, out_s0[c], out_e0[c])
    return out_s0, out_e0, out_tss, out_st


def _stage_proseq_bigwigs_generic(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win501_hg38: dict[str, np.ndarray],
    cond_specs: list[tuple[str, Path, Path, float]],
    out_npz: Path,
    caller: Path,
    fast_lo: FastChainLiftOverAnySplit | None = None,
    tx_tuple: tuple[dict, dict, dict, dict] | None = None,
    key_fmt: str = "gse89230",
) -> Path:
    """Shared split-safe PRO-seq bigWig staging for GSE89230 and GSE144786."""
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    if out_npz.exists() and out_npz.stat().st_size > 1000:
        z = guarded_np_load(out_npz, split, caller_path=caller)
        _ = z.files
        print(f"  [PRO-seq {split}] Using existing cache: {out_npz.name}", flush=True)
        return out_npz

    target_set = set(target_chroms)
    if fast_lo is None:
        fast_lo = FastChainLiftOverAnySplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", target_chroms, split)
    if tx_tuple is None:
        tx_tuple = _load_gencode_tss_tes_any_split(split, target_chroms)
    tx_s0, tx_e0, tx_tss, tx_st = tx_tuple

    save_d: dict[str, np.ndarray] = {}
    for cond_name, fp_p, fp_m, min_abs_val in cond_specs:
        raw_p = {c: [] for c in target_chroms}
        raw_s = {c: [] for c in target_chroms}
        for fp, s_val in ((fp_p, 1), (fp_m, -1)):
            bw = pyBigWig.open(str(fp))
            ch = bw.chroms()
            for c in target_chroms:
                if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                    continue
                if c not in ch:
                    continue
                ints = bw.intervals(c)
                if not ints:
                    continue
                ps = [
                    s if (e - s == 1) else ((s + e) // 2)
                    for (s, e, val) in ints
                    if (e - s <= 4) and abs(val) >= min_abs_val
                ]
                if ps:
                    raw_p[c].append(np.asarray(ps, dtype=np.int64))
                    raw_s[c].append(np.full(len(ps), s_val, dtype=np.int8))
            bw.close()

        by_p: dict[str, list[np.ndarray]] = {c: [] for c in target_chroms}
        by_s: dict[str, list[np.ndarray]] = {c: [] for c in target_chroms}
        for c in target_chroms:
            if not raw_p[c]:
                continue
            arr = np.concatenate(raw_p[c])
            st_a = np.concatenate(raw_s[c])
            ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos, st_ok = q_ci[ok], q_pos[ok], st_a[ok]
            for ti, tc in enumerate(fast_lo.chrom_list):
                if not chrom_allowed(tc, target_set, split):  # VERY FIRST GUARD
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_p[tc].append(q_pos[m])
                    by_s[tc].append(st_ok[m])

        all_p, all_s = {}, {}
        for c in target_chroms:
            if not by_p[c]:
                all_p[c] = np.empty(0, dtype=np.int64)
                all_s[c] = np.empty(0, dtype=np.int8)
                continue
            pa = np.concatenate(by_p[c])
            sa = np.concatenate(by_s[c])
            l_c = len(hg38_seqs[c])
            valid = (pa >= 252) & (pa < l_c - 252)
            pa, sa = pa[valid], sa[valid]
            wmask = win501_hg38[c][pa]
            pa, sa = pa[wmask], sa[wmask]
            ord_i = np.argsort(pa) if key_fmt == "gse89230" else np.lexsort((sa, pa))
            all_p[c], all_s[c] = pa[ord_i], sa[ord_i]

        paus_p, paus_s, elon_p, elon_s = {}, {}, {}, {}
        for c in target_chroms:
            pa, sa = all_p[c], all_s[c]
            ts0, te0, tss, tst = tx_s0[c], tx_e0[c], tx_tss[c], tx_st[c]
            is_p = np.zeros(pa.size, dtype=bool)
            is_e = np.zeros(pa.size, dtype=bool)
            if pa.size > 0 and tss.size > 0:
                for idx_tx in range(tss.size):
                    s0, e0, st_tx, ts = int(ts0[idx_tx]), int(te0[idx_tx]), int(tst[idx_tx]), int(tss[idx_tx])
                    lo_i = int(np.searchsorted(pa, s0 - 100, side="left"))
                    hi_i = int(np.searchsorted(pa, e0 + 100, side="right"))
                    if hi_i <= lo_i:
                        continue
                    sub_p = pa[lo_i:hi_i]
                    sub_s = sa[lo_i:hi_i]
                    rel = (sub_p - ts) if st_tx > 0 else (ts - sub_p)
                    same = sub_s == st_tx
                    is_p[lo_i:hi_i] |= same & (rel >= 15) & (rel <= 100)
                    is_e[lo_i:hi_i] |= same & (rel >= 1000) & (sub_p >= s0 + 500) & (sub_p <= e0 - 500)
            paus_p[c], paus_s[c] = pa[is_p], sa[is_p]
            elon_p[c], elon_s[c] = pa[is_e & (~is_p)], sa[is_e & (~is_p)]

        if key_fmt == "gse89230":
            sub_specs = [
                (f"PROseq_{cond_name}_All", all_p, all_s),
                (f"PROseq_{cond_name}_Paused", paus_p, paus_s),
                (f"PROseq_{cond_name}_Elongating", elon_p, elon_s),
            ]
        else:
            sub_specs = [
                (f"{cond_name}__ge2__el", elon_p, elon_s),
                (f"{cond_name}__ge2__pa", paus_p, paus_s),
            ]
        for key_prefix, dp, ds in sub_specs:
            tot = sum(x.size for x in dp.values())
            print(f"  [PRO-seq {split}] {key_prefix}: {tot:,} 1-bp hg38 sites", flush=True)
            for c in target_chroms:
                if key_fmt == "gse89230":
                    save_d[f"{key_prefix}__{c}__p"] = dp[c]
                    save_d[f"{key_prefix}__{c}__s"] = ds[c]
                else:
                    save_d[f"{key_prefix}__{c}__p"] = dp[c]
                    save_d[f"{key_prefix}__{c}__s"] = ds[c]

    np.savez_compressed(out_npz, **save_d)
    return out_npz


def stage_proseq_gse89230_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win501: dict[str, np.ndarray],
    caller: Path,
    fast_lo: FastChainLiftOverAnySplit | None = None,
    tx_tuple: tuple[dict, dict, dict, dict] | None = None,
    out_dir: Path | None = None,
) -> Path:
    cdir = _proseq_cache_dir_for_split(split) if out_dir is None else out_dir
    out_npz = cdir / f"proseq_gse89230_{_split_tag(split)}.npz"
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89230/suppl"
    specs = []
    for cond in ("NHS", "HS30"):
        u_p = f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_{cond}_plusStrand.bigWig"
        u_m = f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_{cond}_minusStrand.bigWig"
        fp_p = _download(u_p, RAW_DIR / Path(u_p).name) if not out_npz.exists() else RAW_DIR / Path(u_p).name
        fp_m = _download(u_m, RAW_DIR / Path(u_m).name) if not out_npz.exists() else RAW_DIR / Path(u_m).name
        specs.append((cond, fp_p, fp_m, 2.0))
    return _stage_proseq_bigwigs_generic(
        split, target_chroms, hg38_seqs, win501, specs, out_npz, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, key_fmt="gse89230"
    )


def stage_proseq_gse144786_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win501: dict[str, np.ndarray],
    caller: Path,
    fast_lo: FastChainLiftOverAnySplit | None = None,
    tx_tuple: tuple[dict, dict, dict, dict] | None = None,
    out_dir: Path | None = None,
) -> Path:
    cdir = _proseq_cache_dir_for_split(split) if out_dir is None else out_dir
    out_npz = cdir / f"proseq_gse144786_{_split_tag(split)}.npz"
    libs = [
        (
            "DLD1_Parental_0h",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4296nnn/GSM4296321/suppl/GSM4296321_PRO-seq-08-Parental-0h.plus.bw",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4296nnn/GSM4296321/suppl/GSM4296321_PRO-seq-08-Parental-0h.minus.bw",
            DLD1_PARENTAL_CUTOFF_GE2,
        ),
        (
            "DLD1_NELFC_0h",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4296nnn/GSM4296314/suppl/GSM4296314_PRO-seq-01-NELFC-AID-0h.plus.bw",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4296nnn/GSM4296314/suppl/GSM4296314_PRO-seq-01-NELFC-AID-0h.minus.bw",
            DLD1_NELFC_CUTOFF_GE2,
        ),
    ]
    specs = []
    for cname, u_p, u_m, thr in libs:
        fp_p = _download(u_p, RAW_DIR / Path(u_p).name) if not out_npz.exists() else RAW_DIR / Path(u_p).name
        fp_m = _download(u_m, RAW_DIR / Path(u_m).name) if not out_npz.exists() else RAW_DIR / Path(u_m).name
        specs.append((cname, fp_p, fp_m, thr))
    return _stage_proseq_bigwigs_generic(
        split, target_chroms, hg38_seqs, win501, specs, out_npz, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, key_fmt="gse144786"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Unified Corduroy split asset stager (DEV, VAL_DEV, VAULT_FINAL).")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    parser.add_argument(
        "--dev-scratch-dir",
        default=None,
        help="DEV-only scratch root to run full raw->cache staging without touching committed/cached DEV files (Steer 78b).",
    )
    args = parser.parse_args()

    caller = Path(__file__)
    # VERY FIRST STATEMENT: enforce hard split & vault lock + caller tracking
    lock_info = enforce_corduroy_split_lock(args.split, caller_path=caller)
    if args.dev_scratch_dir is not None and args.split != "DEV":
        raise PermissionError("REFUSED: --dev-scratch-dir is only permitted when --split DEV")

    t0 = time.time()
    chroms = split_chroms_tuple(args.split)
    scratch_root = Path(args.dev_scratch_dir) if args.dev_scratch_dir is not None else None
    out_cache = (scratch_root / "cache") if scratch_root is not None else None
    out_staged = (scratch_root / "staged") if scratch_root is not None else None
    out_proseq = out_cache
    if out_cache is not None:
        out_cache.mkdir(parents=True, exist_ok=True)
    if out_staged is not None:
        out_staged.mkdir(parents=True, exist_ok=True)

    print(f"[stage_corduroy_final_assets] Authorized split={args.split} ({len(chroms)} chroms)", flush=True)
    if scratch_root is not None:
        print(f"  [DEV raw scratch mode] root={scratch_root}", flush=True)
    if "_provenance" in lock_info:
        print(f"  Provenance: {json.dumps(lock_info['_provenance'])}", flush=True)

    import corduroy

    hg38_seqs = load_hg38_seqs_for_split(args.split, chroms)
    mask_npz = stage_hg38_masks_for_split(args.split, chroms, hg38_seqs, caller, out_dir=out_cache)
    zm = guarded_np_load(mask_npz, args.split, caller_path=caller)
    win147_ok = {c: zm[f"win_{c}"] for c in chroms}
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}
    del zm

    chem_tsv = STAGED_DIR / f"human_gse296340_interphase_{_dyad_tag(args.split)}_dyads_shiftm1.tsv.gz"
    if not chem_tsv.exists():
        raise FileNotFoundError(f"Missing required GSE296340 staged file for {args.split}: {chem_tsv}")
    if args.split == "VAULT_FINAL":
        verify_vault_chem_dyads_sha256(chem_tsv)

    # Shared liftover & GENCODE TSS/TES needed for VAULT_FINAL or fresh DEV-from-raw scratch staging
    fast_lo = None
    tx_tuple = None
    if args.split == "VAULT_FINAL" or scratch_root is not None:
        hg19_seqs = load_hg19_seqs_for_split(args.split, chroms)
        fast_lo = FastChainLiftOverAnySplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", chroms, args.split)
        tx_tuple = _load_gencode_tss_tes_any_split(args.split, chroms)
    else:
        hg19_seqs = None

    s17_npz = stage_sbs17b_for_split(
        args.split,
        chroms,
        hg38_seqs,
        win147_ok,
        caller,
        fast_lo=fast_lo,
        hg19_seqs=hg19_seqs,
        out_dir=out_cache,
        legacy_track1_check=(scratch_root is None),
    )
    del hg19_seqs
    gc.collect()

    pfv_wt_npz = stage_pfv_for_split("PFV_Cellular_WT_hg38", args.split, chroms, hg38_seqs, win147_ok, caller, out_dir=out_cache)
    pfv_nak_npz = stage_pfv_for_split("PFV_InVitro_NakedDNA_hg38", args.split, chroms, hg38_seqs, win147_ok, caller, out_dir=out_cache)
    uv_cell_npz = stage_uv_for_split("UV_CPD_Cellular_GSE119249", args.split, chroms, hg38_seqs, win147_ok, caller, fast_lo=fast_lo, out_dir=out_cache)
    uv_nak_npz = stage_uv_for_split("UV_CPD_NakedDNA_GSE119249", args.split, chroms, hg38_seqs, win147_ok, caller, fast_lo=fast_lo, out_dir=out_cache)
    mnase_tsv = stage_mnase_for_split(args.split, chroms, hg38_seqs, win147_ok, out_dir=out_staged)
    pro89_npz = stage_proseq_gse89230_for_split(args.split, chroms, hg38_seqs, win501, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, out_dir=out_proseq)
    pro144_npz = stage_proseq_gse144786_for_split(args.split, chroms, hg38_seqs, win501, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, out_dir=out_proseq)

    manifest = {
        "split": args.split,
        "dev_scratch_dir": str(scratch_root) if scratch_root is not None else None,
        "provenance": lock_info.get("_provenance", {"mode": lock_info.get("mode", "DEV_ONLY")}),
        "assets": {
            "hg38_masks": {"path": str(mask_npz), "sha256": _sha256_file(mask_npz)},
            "sbs17b_npz": {"path": str(s17_npz), "sha256": _sha256_file(s17_npz)},
            "pfv_wt_npz": {"path": str(pfv_wt_npz), "sha256": _sha256_file(pfv_wt_npz)},
            "pfv_naked_npz": {"path": str(pfv_nak_npz), "sha256": _sha256_file(pfv_nak_npz)},
            "uv_cell_npz": {"path": str(uv_cell_npz), "sha256": _sha256_file(uv_cell_npz)},
            "uv_naked_npz": {"path": str(uv_nak_npz), "sha256": _sha256_file(uv_nak_npz)},
            "gse296340_chem_tsv": {"path": str(chem_tsv), "sha256": _sha256_file(chem_tsv)},
            "gse36979_mnase_tsv": {"path": str(mnase_tsv), "sha256": _sha256_file(mnase_tsv)},
            "proseq_gse89230_npz": {"path": str(pro89_npz), "sha256": _sha256_file(pro89_npz)},
            "proseq_gse144786_npz": {"path": str(pro144_npz), "sha256": _sha256_file(pro144_npz)},
        },
        "elapsed_sec": time.time() - t0,
    }
    if scratch_root is not None:
        (scratch_root / "stage_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
