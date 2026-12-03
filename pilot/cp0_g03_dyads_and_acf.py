#!/usr/bin/env python3
"""CP0 Gate G0.3 (Complete Dyads, Spatial ACF, Off-Structure Control Counts, & Splits):
Computes DEV-only CP0 inventory & stages compact DEV-only dyad/control coordinate tables for:
  - Yeast GSE36063 (sacCer2, Brogaard 2012 unique map)
  - Human GSE296340 (hg38, HeLa S3 H4S47C interphase + metaphase + shared) & GSE36979 (hg18->hg38 descriptive)
  - Mouse GSE82127 (mm9, ESC H4S47C chemical + same-cell MNase)

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).
- ZERO G1/CP1 discovery statistics computed here.

Writes:
  - results/cp0_g03_dyads_acf.json
  - splits/{mouse,yeast}_chrom_splits.tsv
  - data/staged/*_dev_{dyads,ctrls}.tsv.gz (compact DEV coordinates for CP1)
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import tarfile
from collections import Counter
from pathlib import Path
import numpy as np

from dsp_core import (
    DEV_SETS,
    F0,
    SPLITS,
    channel_signals,
    encode_seqs,
    greedy_thin_sorted,
    is_vault_final,
    scross_per_seq,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
OUT_JSON = REPO_ROOT / "results" / "cp0_g03_dyads_acf.json"

ACF_LAGS = [40, 80, 120, 160, 200, 300, 500, 760, 1000, 1500, 2000, 3000, 5000]
MM9_NUM_TO_CHR = {str(i): f"chr{i}" for i in range(1, 20)}


def write_chrom_manifest(organism: str, build: str, lens: dict[str, int], out_tsv: Path) -> dict:
    all_chroms = SPLITS[organism]["DEV"] + SPLITS[organism]["VAL_DEV"] + SPLITS[organism]["VAULT_FINAL"]
    tot_bp = sum(lens[c] for c in all_chroms if c in lens)
    split_bp = {}
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["organism", "build", "chrom", "length_bp", "split"])
        for sp in ("DEV", "VAL_DEV", "VAULT_FINAL"):
            bp = 0
            for c in SPLITS[organism][sp]:
                L = lens.get(c, 0)
                bp += L
                w.writerow([organism, build, c, L, sp])
            split_bp[sp] = {"bp": bp, "pct": round(100.0 * bp / max(tot_bp, 1), 2), "n_chroms": len(SPLITS[organism][sp])}
    return {
        "manifest_path": str(out_tsv.relative_to(REPO_ROOT)),
        "sha256": hashlib.sha256(out_tsv.read_bytes()).hexdigest(),
        "split_shares": split_bp,
    }


def load_fasta_with_lens(path: Path, organism: str, keep_chroms: set[str]) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    lens: dict[str, int] = {}

    def _parse(lines):
        cur = None
        keep_cur = False
        for raw in lines:
            if raw.startswith(">"):
                name = raw[1:].split()[0]
                cur = name
                lens[cur] = 0
                if is_vault_final(organism, name):  # VERY FIRST GUARD
                    keep_cur = False
                elif name in keep_chroms:
                    keep_cur = True
                    seqs[cur] = []
                else:
                    keep_cur = False
            elif cur is not None:
                s = raw.strip()
                lens[cur] += len(s)
                if keep_cur:
                    seqs[cur].append(s.upper())

    if path.name.endswith(".tar.gz"):
        with tarfile.open(path, "r:gz") as tf:
            for m in tf.getmembers():
                if m.isfile() and m.name.endswith(".fa"):
                    f = tf.extractfile(m)
                    if f is not None:
                        _parse(line.decode("ascii", errors="ignore") for line in f)
    elif path.name.endswith(".gz"):
        with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
            _parse(fh)
    else:
        with open(path, "r", encoding="ascii", errors="ignore") as fh:
            _parse(fh)
    return {k: "".join(v) for k, v in seqs.items()}, lens


def measure_sequence_spatial_acf(seqs: dict[str, str], sample_chrom: str, step: int = 20, max_windows: int = 40000) -> dict:
    """Measure spatial ACF of per-window 10.3-bp S_cross score on a DEV chromosome across lags 40..5,000 bp."""
    s = seqs[sample_chrom]
    starts, sub_seqs = [], []
    for pos in range(0, len(s) - 147, step):
        sub = s[pos : pos + 147]
        if "N" in sub:
            continue
        starts.append(pos)
        sub_seqs.append(sub)
        if len(sub_seqs) >= max_windows:
            break
    if len(sub_seqs) < 500:
        return {"error": "insufficient_non_N_windows"}
    codes = encode_seqs(sub_seqs)
    ws, t_ws = channel_signals(codes)["W-S"]
    vals = scross_per_seq(ws, t_ws, np.array([F0]))[:, 0].real
    vals = vals - vals.mean()
    pos_arr = np.array(starts, dtype=np.int64)
    pos_to_idx = {int(p): i for i, p in enumerate(pos_arr)}
    var = float(np.mean(vals * vals))
    acf = {}
    l_acf = 200
    found_decorr = False
    for lag in ACF_LAGS:
        xs, ys = [], []
        for i, p in enumerate(pos_arr):
            j = pos_to_idx.get(int(p + lag))
            if j is not None:
                xs.append(vals[i])
                ys.append(vals[j])
        if len(xs) >= 100 and var > 0:
            xa, ya = np.array(xs), np.array(ys)
            r = float(np.mean(xa * ya) / var)
            acf[str(lag)] = round(r, 4)
            if not found_decorr and lag >= 200 and abs(r) < 0.05:
                l_acf = lag
                found_decorr = True
        else:
            acf[str(lag)] = None
    if not found_decorr:
        l_acf = 1000
    return {"chrom": sample_chrom, "n_windows": len(sub_seqs), "acf_by_lag_bp": acf, "L_ACF_bp": int(l_acf), "D_min_bp": int(max(200, l_acf))}


def build_mask_simple(dev_lens: dict[str, int], organism: str, umap_bed_gz: Path | None, rmsk_path: Path | None, trf_gz: Path | None) -> dict[str, np.ndarray]:
    dev_set = DEV_SETS[organism]
    if umap_bed_gz is not None and umap_bed_gz.exists() and umap_bed_gz.stat().st_size > 0:
        masks = {c: np.zeros(dev_lens[c], dtype=np.bool_) for c in dev_set if c in dev_lens}
        with gzip.open(umap_bed_gz, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if is_vault_final(organism, c) or c not in masks:
                    continue
                masks[c][max(0, int(p[1])) : min(dev_lens[c], int(p[2]))] = True
    else:
        masks = {c: np.ones(dev_lens[c], dtype=np.bool_) for c in dev_set if c in dev_lens}

    if rmsk_path is not None and rmsk_path.exists() and rmsk_path.stat().st_size > 0:
        if rmsk_path.name.endswith(".txt.gz"):
            with gzip.open(rmsk_path, "rt", encoding="ascii", errors="ignore") as fh:
                for line in fh:
                    p = line.split("\t")
                    if len(p) < 8:
                        continue
                    c = p[5]
                    if is_vault_final(organism, c) or c not in masks:
                        continue
                    masks[c][max(0, int(p[6])) : min(dev_lens[c], int(p[7]))] = False
        elif rmsk_path.name.endswith(".tar.gz"):
            with tarfile.open(rmsk_path, "r:gz") as tf:
                for m in tf.getmembers():
                    if not m.isfile() or not m.name.endswith(".out"):
                        continue
                    f = tf.extractfile(m)
                    if f is None:
                        continue
                    for raw in f:
                        p = raw.decode("ascii", errors="ignore").split()
                        if len(p) < 7 or not p[0].isdigit():
                            continue
                        c = p[4]
                        if is_vault_final(organism, c) or c not in masks:
                            continue
                        masks[c][max(0, int(p[5]) - 1) : min(dev_lens[c], int(p[6]))] = False

    if trf_gz is not None and trf_gz.exists() and trf_gz.stat().st_size > 0:
        with gzip.open(trf_gz, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) < 4:
                    continue
                c = p[1]
                if is_vault_final(organism, c) or c not in masks:
                    continue
                masks[c][max(0, int(p[2])) : min(dev_lens[c], int(p[3]))] = False
    return masks


def count_and_collect_controls(
    dev_seqs: dict[str, str],
    valid_masks: dict[str, np.ndarray],
    top50_dyads_by_chrom: dict[str, np.ndarray],
    d_min: int,
    excl_radius: int = 300,
) -> tuple[int, dict[str, np.ndarray]]:
    """Collect non-overlapping L=147 control windows >= excl_radius bp from every top-50% dyad, spaced >= d_min."""
    total = 0
    ctrls_by_chrom = {}
    for c, s in dev_seqs.items():
        L = len(s)
        ok = valid_masks[c].copy()
        ok[:74] = False
        ok[L - 74 :] = False
        dyads = top50_dyads_by_chrom.get(c, np.empty(0, dtype=np.int64))
        for p in dyads:
            lo = max(0, int(p) - excl_radius)
            hi = min(L, int(p) + excl_radius + 1)
            ok[lo:hi] = False
        cand = np.flatnonzero(ok)
        kept = []
        last_p = -10**9
        for p in cand:
            pi = int(p)
            if pi - last_p < d_min:
                continue
            if "N" in s[pi - 73 : pi + 74]:
                continue
            kept.append(pi)
            last_p = pi
        arr = np.array(kept, dtype=np.int64)
        ctrls_by_chrom[c] = arr
        total += int(arr.size)
    return total, ctrls_by_chrom


def write_staged_coords(path: Path, by_chrom: dict[str, tuple[np.ndarray, np.ndarray] | np.ndarray]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write("chrom\tpos0\tscore\n")
        for c in sorted(by_chrom.keys()):
            val = by_chrom[c]
            if isinstance(val, tuple):
                pos_a, sc_a = val
                for p, s in zip(pos_a, sc_a):
                    fh.write(f"{c}\t{int(p)}\t{float(s):.4f}\n")
            else:
                for p in val:
                    fh.write(f"{c}\t{int(p)}\t0.0\n")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def process_yeast(out: dict) -> None:
    sac_fa = DATA_DIR / "ref" / "sacCer2_chromFa.tar.gz"
    if not sac_fa.exists() or sac_fa.stat().st_size == 0:
        out["yeast_GSE36063"] = {"status": "FASTA_NOT_STAGED_YET"}
        return
    print("Processing yeast sacCer2 splits, spatial ACF, and Brogaard GSE36063...", flush=True)
    dev_seqs, lens = load_fasta_with_lens(sac_fa, "yeast", set(DEV_SETS["yeast"]))
    man = write_chrom_manifest("yeast", "sacCer2", lens, REPO_ROOT / "splits" / "yeast_chrom_splits.tsv")
    acf = measure_sequence_spatial_acf(dev_seqs, "chrXV", step=20, max_windows=30000)
    d_min = acf["D_min_bp"]

    dyad_file = DATA_DIR / "tracks" / "NIHMS370046-supplement-5.txt"
    if not dyad_file.exists():
        out["yeast_GSE36063"] = {"status": "DYAD_FILE_NOT_STAGED", "manifest": man, "spatial_acf": acf}
        return

    masks = build_mask_simple({c: lens[c] for c in DEV_SETS["yeast"]}, "yeast", None, None, DATA_DIR / "ref" / "sacCer2_simpleRepeat.txt.gz")
    k50_dev: Counter[str] = Counter()
    for c, s in dev_seqs.items():
        for i in range(len(s) - 49):
            k50_dev[s[i : i + 50]] += 1
    for c, s in dev_seqs.items():
        m = masks[c]
        for p in range(25, len(s) - 25):
            if m[p] and k50_dev[s[p - 25 : p + 25]] > 1:
                m[p] = False

    raw_by_c: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in DEV_SETS["yeast"]}
    all_scores: list[float] = []
    n_raw = 0
    with open(dyad_file, "r", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 3:
                continue
            c = parts[0]
            if is_vault_final("yeast", c):  # VERY FIRST GUARD
                continue
            if c not in DEV_SETS["yeast"]:
                continue
            p = int(parts[1]) - 1
            sc = float(parts[2])
            n_raw += 1
            if 73 <= p < lens[c] - 74 and masks[c][p] and "N" not in dev_seqs[c][p - 73 : p + 74]:
                raw_by_c[c][0].append(p)
                raw_by_c[c][1].append(sc)
                all_scores.append(sc)

    med = float(np.median(all_scores))
    top50_by_c, thinned_by_c = {}, {}
    thinned_tot = 0
    macro_blocks = set()
    mb_w = max(10_000, 2 * acf["L_ACF_bp"])
    for c, (pl, sl) in raw_by_c.items():
        pa, sa = np.array(pl, dtype=np.int64), np.array(sl, dtype=np.float64)
        k50 = sa >= med
        p50, s50 = pa[k50], sa[k50]
        top50_by_c[c] = p50
        acc = greedy_thin_sorted(p50, s50, d_min=d_min)
        thinned_by_c[c] = (p50[acc], s50[acc])
        thinned_tot += int(acc.size)
        for p in p50[acc]:
            macro_blocks.add((c, int(p) // mb_w))

    n_ctrl, ctrls_by_c = count_and_collect_controls(dev_seqs, masks, top50_by_c, d_min=d_min, excl_radius=300)
    d_sha = write_staged_coords(STAGED_DIR / "yeast_gse36063_dev_dyads.tsv.gz", thinned_by_c)
    c_sha = write_staged_coords(STAGED_DIR / "yeast_gse36063_dev_ctrls.tsv.gz", ctrls_by_c)
    out["yeast_GSE36063"] = {
        "status": "OK",
        "dyad_file": dyad_file.name,
        "manifest": man,
        "spatial_acf": acf,
        "n_dev_raw_dyads": n_raw,
        "n_dev_masked_dyads": len(all_scores),
        "median_NCP_score": round(med, 4),
        "N_dyads_thinned": thinned_tot,
        "N_ctrl_300bp": n_ctrl,
        "N_macroblocks": len(macro_blocks),
        "passes_N_dyads_5000": bool(thinned_tot >= 5000),
        "passes_N_ctrl_300bp_5000": bool(n_ctrl >= 5000),
        "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(thinned_tot, 1))), 5),
        "staged_dyads_sha256": d_sha,
        "staged_ctrls_sha256": c_sha,
    }


def _load_bw_rep(bw_path: Path, dev_seqs: dict[str, str], masks: dict[str, np.ndarray], lens: dict[str, int]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    import pyBigWig

    bw = pyBigWig.open(str(bw_path))
    bw_chroms = bw.chroms()
    res = {}
    for c in DEV_SETS["human"]:
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        bw_c = c if c in bw_chroms else c.replace("chr", "")
        if bw_c not in bw_chroms:
            res[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.float64))
            continue
        ints = bw.intervals(bw_c) or []
        pl, sl = [], []
        m_arr = masks[c]
        s_str = dev_seqs[c]
        L_c = lens[c]
        for st, en, val in ints:
            p = (st + en) // 2
            if 73 <= p < L_c - 74 and m_arr[p] and "N" not in s_str[p - 73 : p + 74]:
                pl.append(p)
                sl.append(val)
        res[c] = (np.array(pl, dtype=np.int64), np.array(sl, dtype=np.float64))
    bw.close()
    return res


def _merge_two_reps(rep1: dict, rep2: dict, d_min: int) -> tuple[dict[str, tuple[np.ndarray, np.ndarray]], dict[str, np.ndarray], float, int, int]:
    """Pool rep1+rep2 calls, take top 50% by NCP score, and apply greedy spacing thinning at d_min."""
    all_sc = []
    pooled = {}
    for c in rep1:
        p = np.concatenate([rep1[c][0], rep2[c][0]])
        s = np.concatenate([rep1[c][1], rep2[c][1]])
        pooled[c] = (p, s)
        if s.size:
            all_sc.append(s)
    med = float(np.median(np.concatenate(all_sc))) if all_sc else 0.0
    thinned_by_c, top50_by_c = {}, {}
    tot = 0
    macro = set()
    for c, (p, s) in pooled.items():
        k50 = s >= med
        p50, s50 = p[k50], s[k50]
        top50_by_c[c] = p50
        acc = greedy_thin_sorted(p50, s50, d_min=d_min)
        thinned_by_c[c] = (p50[acc], s50[acc])
        tot += int(acc.size)
        for pos in p50[acc]:
            macro.add((c, int(pos) // 10_000))
    return thinned_by_c, top50_by_c, med, tot, len(macro)


def process_human_gse296340(out: dict) -> None:
    bw_ns1 = DATA_DIR / "tracks" / "GSM8968767_Hela-NS-chem-1_umap.bw"
    bw_ns2 = DATA_DIR / "tracks" / "GSM8968768_Hela-NS-chem-2_umap.bw"
    bw_m1 = DATA_DIR / "tracks" / "GSM8968769_Hela-M-chem-1_umap.bw"
    bw_m2 = DATA_DIR / "tracks" / "GSM8968770_Hela-M-chem-2_umap.bw"
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    if not hg38_fa.exists():
        hg38_fa = DATA_DIR / "ref" / "hg38.fa.gz"
    if not bw_ns1.exists() or not hg38_fa.exists():
        out["human_GSE296340"] = {"status": "TRACK_NOT_STAGED_YET"}
        return

    print("Processing human GSE296340 (Interphase + Metaphase + Shared) DEV...", flush=True)
    dev_seqs, lens = load_fasta_with_lens(hg38_fa, "human", set(DEV_SETS["human"]))
    acf = measure_sequence_spatial_acf(dev_seqs, "chr22")
    d_min = acf["D_min_bp"]
    rmsk = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk.exists():
        rmsk = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
    masks = build_mask_simple(
        {c: lens[c] for c in DEV_SETS["human"]},
        "human",
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        rmsk,
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
    )

    ns1 = _load_bw_rep(bw_ns1, dev_seqs, masks, lens)
    ns2 = _load_bw_rep(bw_ns2, dev_seqs, masks, lens) if bw_ns2.exists() else {c: (np.empty(0, np.int64), np.empty(0, np.float64)) for c in ns1}
    th_ns, top50_ns, med_ns, tot_ns, mb_ns = _merge_two_reps(ns1, ns2, d_min=d_min)
    n_ctrl_ns, ctrls_ns = count_and_collect_controls(dev_seqs, masks, top50_ns, d_min=d_min, excl_radius=300)
    sha_ns_d = write_staged_coords(STAGED_DIR / "human_gse296340_interphase_dev_dyads.tsv.gz", th_ns)
    sha_ns_c = write_staged_coords(STAGED_DIR / "human_gse296340_interphase_dev_ctrls.tsv.gz", ctrls_ns)

    res_h: dict = {
        "status": "OK",
        "spatial_acf": acf,
        "interphase_primary": {
            "reps": [bw_ns1.name, bw_ns2.name] if bw_ns2.exists() else [bw_ns1.name],
            "median_NCP_score": round(med_ns, 4),
            "N_dyads_thinned": tot_ns,
            "N_ctrl_300bp": n_ctrl_ns,
            "N_macroblocks": mb_ns,
            "passes_N_dyads_5000": bool(tot_ns >= 5000),
            "passes_N_ctrl_300bp_5000": bool(n_ctrl_ns >= 5000),
            "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(tot_ns, 1))), 5),
            "staged_dyads_sha256": sha_ns_d,
            "staged_ctrls_sha256": sha_ns_c,
        },
    }

    if bw_m1.exists():
        m1 = _load_bw_rep(bw_m1, dev_seqs, masks, lens)
        m2 = _load_bw_rep(bw_m2, dev_seqs, masks, lens) if bw_m2.exists() else {c: (np.empty(0, np.int64), np.empty(0, np.float64)) for c in m1}
        th_m, _, med_m, tot_m, mb_m = _merge_two_reps(m1, m2, d_min=d_min)
        sha_m = write_staged_coords(STAGED_DIR / "human_gse296340_metaphase_dev_dyads.tsv.gz", th_m)
        # Shared interphase ∩ metaphase (within ±2 bp)
        shared_by_c = {}
        tot_sh = 0
        for c in th_ns:
            p_ns, s_ns = th_ns[c]
            p_m = th_m[c][0]
            if p_ns.size == 0 or p_m.size == 0:
                shared_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.float64))
                continue
            idx = np.searchsorted(p_m, p_ns)
            keep = np.zeros(p_ns.size, dtype=np.bool_)
            for k in range(p_ns.size):
                i = idx[k]
                if (i < p_m.size and abs(int(p_m[i]) - int(p_ns[k])) <= 2) or (i > 0 and abs(int(p_m[i - 1]) - int(p_ns[k])) <= 2):
                    keep[k] = True
            shared_by_c[c] = (p_ns[keep], s_ns[keep])
            tot_sh += int(keep.sum())
        sha_sh = write_staged_coords(STAGED_DIR / "human_gse296340_shared_dev_dyads.tsv.gz", shared_by_c)
        res_h["metaphase_sensitivity"] = {"median_NCP_score": round(med_m, 4), "N_dyads_thinned": tot_m, "N_macroblocks": mb_m, "staged_dyads_sha256": sha_m}
        res_h["shared_pm2bp_sensitivity"] = {"N_dyads_thinned": tot_sh, "staged_dyads_sha256": sha_sh}

    # Optional descriptive GSE36979 MNase (fixedStep hg18 -> thin peaks -> hg38)
    wig36 = DATA_DIR / "tracks" / "GSE36979_mnase_mids_combined_147.wig.gz"
    chain18 = DATA_DIR / "ref" / "hg18ToHg38.over.chain.gz"
    if wig36.exists() and chain18.exists():
        print("Processing human GSE36979 descriptive MNase (fixedStep hg18 -> hg38) DEV...", flush=True)
        import subprocess
        from pyliftover import LiftOver
        lo18 = LiftOver(str(chain18))
        mn_bins18: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in DEV_SETS["human"]}
        cur_c = None
        cur_pos = 0
        cur_step = 1
        proc = subprocess.Popen(["gzip", "-dc", str(wig36)], stdout=subprocess.PIPE, text=True, encoding="ascii", errors="ignore")
        assert proc.stdout is not None
        for line in proc.stdout:
            c0 = line[0]
            if c0 == "f" and line.startswith("fixedStep"):
                cur_c = None
                cur_pos = 1
                cur_step = 1
                for tok in line.split():
                    if tok.startswith("chrom="):
                        c18 = tok.split("=", 1)[1]
                        if is_vault_final("human", c18):  # VERY FIRST GUARD
                            cur_c = None
                        elif c18 in DEV_SETS["human"]:
                            cur_c = c18
                    elif tok.startswith("start="):
                        cur_pos = int(tok.split("=", 1)[1])
                    elif tok.startswith("step="):
                        cur_step = int(tok.split("=", 1)[1])
                continue
            if c0 == "t" or c0 == "b" or c0 == "#" or c0 == "v":
                continue
            if cur_c is None:
                continue
            if c0 != "0" or line != "0\n":
                val = float(line)
                if val >= 3.0:
                    b = cur_pos // 60
                    cur = mn_bins18[cur_c].get(b)
                    if cur is None or val > cur[1]:
                        mn_bins18[cur_c][b] = (cur_pos - 1, val)
            cur_pos += cur_step
        proc.wait()
        mn_raw38: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in DEV_SETS["human"]}
        for c18, bins in mn_bins18.items():
            if not bins:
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
                if is_vault_final("human", c38) or c38 not in DEV_SETS["human"]:
                    continue
                if 73 <= p38 < lens[c38] - 74 and masks[c38][p38] and "N" not in dev_seqs[c38][p38 - 73 : p38 + 74]:
                    mn_raw38[c38][0].append(int(p38))
                    mn_raw38[c38][1].append(float(sc))
        mn_th = {}
        tot_mn = 0
        for c, (pl, sl) in mn_raw38.items():
            pa, sa = np.array(pl, dtype=np.int64), np.array(sl, dtype=np.float64)
            acc = greedy_thin_sorted(pa, sa, d_min=d_min)
            mn_th[c] = (pa[acc], sa[acc])
            tot_mn += int(acc.size)
        sha_mn = write_staged_coords(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", mn_th)
        res_h["human_GSE36979_descriptive_mnase"] = {"N_dyads_thinned": tot_mn, "staged_dyads_sha256": sha_mn}

    out["human_GSE296340"] = res_h


def process_mouse_gse82127(out: dict) -> None:
    mm9_fa = DATA_DIR / "ref" / "mm9.fa.gz"
    if not mm9_fa.exists() or mm9_fa.stat().st_size == 0:
        out["mouse_GSE82127"] = {"status": "NOT_STAGED_YET"}
        return

    print("Processing mouse mm9 splits, spatial ACF, and GSE82127 (Chemical + Same-Cell MNase)...", flush=True)
    dev_seqs, lens = load_fasta_with_lens(mm9_fa, "mouse", set(DEV_SETS["mouse"]))
    man = write_chrom_manifest("mouse", "mm9", lens, REPO_ROOT / "splits" / "mouse_chrom_splits.tsv")
    acf = measure_sequence_spatial_acf(dev_seqs, "chr19", step=20, max_windows=40000)
    d_min = acf["D_min_bp"]
    masks = build_mask_simple(
        {c: lens[c] for c in DEV_SETS["mouse"]},
        "mouse",
        DATA_DIR / "ref" / "mm9_k50.umap.bed.gz",
        DATA_DIR / "ref" / "mm9_chromOut.tar.gz",
        DATA_DIR / "ref" / "mm9_simpleRepeat.txt.gz",
    )

    res_m: dict = {"status": "OK", "manifest": man, "spatial_acf": acf}
    uniq_p = DATA_DIR / "tracks" / "GSM2183909_unique.map_95pc.txt.gz"
    ncp_p = DATA_DIR / "tracks" / "GSM2183909_Chemical_NCPscore.txt.gz"
    mn_p = DATA_DIR / "tracks" / "GSM2183910_MNase-H4_centerScore.txt.gz"

    # --- 1. Mouse Chemical (unique.map_95pc scored by streaming Chemical_NCPscore) ---
    if uniq_p.exists():
        print("  Loading GSE82127 unique.map_95pc (DEV only)...", flush=True)
        uniq_sets: dict[str, set[int]] = {c: set() for c in DEV_SETS["mouse"]}
        with gzip.open(uniq_p, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split()
                if len(p) < 2:
                    continue
                c = MM9_NUM_TO_CHR.get(p[0], p[0] if p[0].startswith("chr") else f"chr{p[0]}")
                if is_vault_final("mouse", c):  # VERY FIRST GUARD
                    continue
                if c not in DEV_SETS["mouse"]:
                    continue
                pos0 = int(p[1]) - 1
                if 73 <= pos0 < lens[c] - 74 and masks[c][pos0] and "N" not in dev_seqs[c][pos0 - 73 : pos0 + 74]:
                    uniq_sets[c].add(pos0)

        chem_scores: dict[str, dict[int, float]] = {c: {} for c in DEV_SETS["mouse"]}
        if ncp_p.exists():
            import subprocess
            print("  Streaming Chemical_NCPscore.txt.gz to attach NCP scores...", flush=True)
            proc = subprocess.Popen(["gzip", "-dc", str(ncp_p)], stdout=subprocess.PIPE, text=True, encoding="ascii", errors="ignore")
            assert proc.stdout is not None
            for line in proc.stdout:
                p = line.split()
                if len(p) < 3:
                    continue
                c = p[0] if p[0].startswith("chr") else MM9_NUM_TO_CHR.get(p[0], "")
                if not c or is_vault_final("mouse", c):  # VERY FIRST GUARD
                    continue
                if c not in uniq_sets:
                    continue
                pos0 = int(p[1]) - 1
                if pos0 in uniq_sets[c]:
                    chem_scores[c][pos0] = float(p[2])
            proc.wait()
        else:
            for c, sset in uniq_sets.items():
                for pos0 in sset:
                    chem_scores[c][pos0] = 1.0

        all_sc = [sc for d in chem_scores.values() for sc in d.values()]
        med_c = float(np.median(all_sc)) if all_sc else 0.0
        top50_c, th_c = {}, {}
        tot_c = 0
        mb_c = set()
        for c in DEV_SETS["mouse"]:
            items = sorted(chem_scores[c].items())
            pa = np.array([x[0] for x in items], dtype=np.int64)
            sa = np.array([x[1] for x in items], dtype=np.float64)
            k50 = sa >= med_c
            p50, s50 = pa[k50], sa[k50]
            top50_c[c] = p50
            acc = greedy_thin_sorted(p50, s50, d_min=d_min)
            th_c[c] = (p50[acc], s50[acc])
            tot_c += int(acc.size)
            for pos in p50[acc]:
                mb_c.add((c, int(pos) // 10_000))
        n_ctrl_c, ctrls_c = count_and_collect_controls(dev_seqs, masks, top50_c, d_min=d_min, excl_radius=300)
        sha_cd = write_staged_coords(STAGED_DIR / "mouse_gse82127_chem_dev_dyads.tsv.gz", th_c)
        sha_cc = write_staged_coords(STAGED_DIR / "mouse_gse82127_chem_dev_ctrls.tsv.gz", ctrls_c)
        res_m["chemical"] = {
            "n_dev_masked_unique": len(all_sc),
            "median_NCP_score": round(med_c, 4),
            "N_dyads_thinned": tot_c,
            "N_ctrl_300bp": n_ctrl_c,
            "N_macroblocks": len(mb_c),
            "passes_N_dyads_5000": bool(tot_c >= 5000),
            "passes_N_ctrl_300bp_5000": bool(n_ctrl_c >= 5000),
            "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(tot_c, 1))), 5),
            "staged_dyads_sha256": sha_cd,
            "staged_ctrls_sha256": sha_cc,
        }

    # --- 2. Mouse Same-Cell MNase (streaming MNase-H4_centerScore.txt.gz) ---
    if mn_p.exists():
        import subprocess
        print("  Streaming MNase-H4_centerScore.txt.gz (DEV only) for local maxima...", flush=True)
        mn_bins: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in DEV_SETS["mouse"]}
        proc = subprocess.Popen(["gzip", "-dc", str(mn_p)], stdout=subprocess.PIPE, text=True, encoding="ascii", errors="ignore")
        assert proc.stdout is not None
        for line in proc.stdout:
            p = line.split()
            if len(p) < 3:
                continue
            c = p[0] if p[0].startswith("chr") else MM9_NUM_TO_CHR.get(p[0], "")
            if not c or is_vault_final("mouse", c):  # VERY FIRST GUARD
                continue
            if c not in mn_bins:
                continue
            sc = float(p[2])
            if sc <= 0.0:
                continue
            pos0 = int(p[1]) - 1
            if 73 <= pos0 < lens[c] - 74 and masks[c][pos0]:
                b = pos0 // 60
                cur = mn_bins[c].get(b)
                if cur is None or sc > cur[1]:
                    mn_bins[c][b] = (pos0, sc)
        proc.wait()

        # Step A: initial 120-bp non-redundant peak calling (matching NuCMap/chemical unique-map convention)
        called_mn: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        all_mn_sc = []
        for c in DEV_SETS["mouse"]:
            s_str = dev_seqs[c]
            vals = [(pos, sc) for pos, sc in mn_bins[c].values() if "N" not in s_str[pos - 73 : pos + 74]]
            pa = np.array([v[0] for v in vals], dtype=np.int64)
            sa = np.array([v[1] for v in vals], dtype=np.float64)
            acc120 = greedy_thin_sorted(pa, sa, d_min=120)
            called_mn[c] = (pa[acc120], sa[acc120])
            all_mn_sc.append(sa[acc120])
        med_mn = float(np.median(np.concatenate(all_mn_sc))) if all_mn_sc else 0.0
        top50_mn, th_mn = {}, {}
        tot_mn = 0
        mb_mn = set()
        for c, (pa, sa) in called_mn.items():
            k50 = sa >= med_mn
            p50, s50 = pa[k50], sa[k50]
            top50_mn[c] = p50
            acc = greedy_thin_sorted(p50, s50, d_min=d_min)
            th_mn[c] = (p50[acc], s50[acc])
            tot_mn += int(acc.size)
            for pos in p50[acc]:
                mb_mn.add((c, int(pos) // 10_000))
        n_ctrl_mn, ctrls_mn = count_and_collect_controls(dev_seqs, masks, top50_mn, d_min=d_min, excl_radius=300)
        sha_md = write_staged_coords(STAGED_DIR / "mouse_gse82127_mnase_dev_dyads.tsv.gz", th_mn)
        sha_mc = write_staged_coords(STAGED_DIR / "mouse_gse82127_mnase_dev_ctrls.tsv.gz", ctrls_mn)
        res_m["mnase_same_cell"] = {
            "n_dev_called_120bp": int(sum(x[0].size for x in called_mn.values())),
            "median_center_score": round(med_mn, 4),
            "N_dyads_thinned": tot_mn,
            "N_ctrl_300bp": n_ctrl_mn,
            "N_macroblocks": len(mb_mn),
            "passes_N_dyads_5000": bool(tot_mn >= 5000),
            "passes_N_ctrl_300bp_5000": bool(n_ctrl_mn >= 5000),
            "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(tot_mn, 1))), 5),
            "staged_dyads_sha256": sha_md,
            "staged_ctrls_sha256": sha_mc,
        }

    out["mouse_GSE82127"] = res_m


def main() -> None:
    out: dict = {}
    process_yeast(out)
    process_human_gse296340(out)
    process_mouse_gse82127(out)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
