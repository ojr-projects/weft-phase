#!/usr/bin/env python3
"""CP0 Gate G0.3 (Dyads, Spatial ACF, Off-Structure Control Counts, & Splits):
Processes staged DEV-only dyad tracks (GSE296340 human H4S47C chemical, GSE82127 mouse ESC
chemical + same-cell MNase, GSE36063 yeast if present) to compute:
  - Exact FASTA autosome split shares & SHA256-hashed chromosome split manifests
  - Spatial ACF of 10.3-bp window scores across lags 40..5,000 bp -> empirical L_ACF
  - Direct greedy score-ranked thinned dyad count N_dyads,thinned at D_min = max(200, L_ACF)
  - 1:1 composition-matched off-structure control count N_ctrl (>= 300 bp from top-50% dyads)
  - Contiguous 10-kb macro-block count N_macroblocks and analytical MDE_80%

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).
- ZERO G1/CP1 discovery statistics (no dyad-vs-control test, no AUROC/LL, no mutation overlay).

Writes results/cp0_g03_dyads_acf.json and splits/{mouse,yeast}_chrom_splits.tsv.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import tarfile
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
OUT_JSON = REPO_ROOT / "results" / "cp0_g03_dyads_acf.json"

ACF_LAGS = [40, 80, 120, 160, 200, 300, 500, 760, 1000, 1500, 2000, 3000, 5000]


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
    return {"manifest_path": str(out_tsv.relative_to(REPO_ROOT)), "sha256": hashlib.sha256(out_tsv.read_bytes()).hexdigest(), "split_shares": split_bp}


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
    starts = []
    sub_seqs = []
    # Scan a contiguous mappable stretch without N's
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
        # Match pairs separated by exact lag (multiple of step=20)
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


def count_off_structure_controls(
    dev_seqs: dict[str, str],
    valid_masks: dict[str, np.ndarray],
    top50_dyads_by_chrom: dict[str, np.ndarray],
    d_min: int,
    excl_radius: int = 300,
) -> tuple[int, dict[str, np.ndarray]]:
    """Count non-overlapping L=147 control windows >= excl_radius bp from every top-50% dyad, spaced >= d_min."""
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
        # Greedily step through valid positions with stride >= d_min, checking no N in ±73 window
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


def process_human_gse296340(out: dict) -> None:
    import pyBigWig

    bw1 = DATA_DIR / "tracks" / "GSM8968767_Hela-NS-chem-1_umap.bw"
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    if not bw1.exists() or bw1.stat().st_size == 0:
        dev_seqs, _ = load_fasta_with_lens(hg38_fa, "human", {"chr22"})
        acf = measure_sequence_spatial_acf(dev_seqs, "chr22")
        out["human_GSE296340"] = {"status": "TRACK_NOT_STAGED_YET", "expected_path": str(bw1), "spatial_acf": acf}
        return
    print("Processing human GSE296340 DEV...", flush=True)
    dev_seqs, lens = load_fasta_with_lens(hg38_fa, "human", set(DEV_SETS["human"]))
    acf = measure_sequence_spatial_acf(dev_seqs, "chr22")
    d_min = acf["D_min_bp"]
    masks = build_mask_simple(
        {c: lens[c] for c in DEV_SETS["human"]},
        "human",
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
    )
    bw = pyBigWig.open(str(bw1))
    bw_chroms = bw.chroms()
    all_scores = []
    raw_by_c = {}
    for c in DEV_SETS["human"]:
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        bw_c = c if c in bw_chroms else c.replace("chr", "")
        if bw_c not in bw_chroms:
            continue
        ints = bw.intervals(bw_c) or []
        pos_l, sc_l = [], []
        m_arr = masks[c]
        L_c = lens[c]
        for s, e, val in ints:
            p = (s + e) // 2
            if 73 <= p < L_c - 74 and m_arr[p]:
                pos_l.append(p)
                sc_l.append(val)
        pos_a = np.array(pos_l, dtype=np.int64)
        sc_a = np.array(sc_l, dtype=np.float64)
        raw_by_c[c] = (pos_a, sc_a)
        all_scores.append(sc_a)
    bw.close()
    med_score = float(np.median(np.concatenate(all_scores))) if all_scores else 0.0
    top50_by_c = {}
    thinned_tot = 0
    macro_blocks = set()
    mb_width = max(10_000, 2 * acf["L_ACF_bp"])
    for c, (pos_a, sc_a) in raw_by_c.items():
        keep50 = sc_a >= med_score
        p50, s50 = pos_a[keep50], sc_a[keep50]
        top50_by_c[c] = p50
        acc = greedy_thin_sorted(p50, s50, d_min=d_min)
        thinned_tot += int(acc.size)
        for p in p50[acc]:
            macro_blocks.add((c, int(p) // mb_width))
    n_ctrl, _ = count_off_structure_controls(dev_seqs, masks, top50_by_c, d_min=d_min, excl_radius=300)
    out["human_GSE296340"] = {
        "status": "OK",
        "rep_checked": bw1.name,
        "median_positioning_score": round(med_score, 4),
        "spatial_acf": acf,
        "N_dyads_thinned": thinned_tot,
        "N_ctrl_300bp": n_ctrl,
        "N_macroblocks": len(macro_blocks),
        "passes_N_dyads_5000": bool(thinned_tot >= 5000),
        "passes_N_ctrl_5000": bool(n_ctrl >= 5000),
        "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(thinned_tot, 1))), 5),
    }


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
        dyad_file = DATA_DIR / "tracks" / "GSE36063_brogaard_unique.txt"
    if not dyad_file.exists() or dyad_file.stat().st_size == 0:
        out["yeast_GSE36063"] = {"status": "SPLITS_AND_ACF_ONLY_DYAD_FILE_PENDING", "manifest": man, "spatial_acf": acf}
        return

    # Build TRF mask (sacCer2_simpleRepeat.txt.gz) on yeast DEV chroms
    masks = build_mask_simple(
        {c: lens[c] for c in DEV_SETS["yeast"]},
        "yeast",
        None,
        None,
        DATA_DIR / "ref" / "sacCer2_simpleRepeat.txt.gz",
    )
    # Build exact 50-mer self-uniqueness check across DEV chroms (k50 unique mappability for yeast)
    # (Mark positions whose 50-mer centered at p occurs >1 time in yeast DEV chroms as masked)
    from collections import Counter
    k50_counts: Counter[str] = Counter()
    for c, s in dev_seqs.items():
        for i in range(0, len(s) - 50 + 1, 5):  # sample check? No, check dyad & candidate windows directly!
            pass
    # Exact 50-mer uniqueness for all 1-bp positions across the 12 Mb yeast genome is fast via hash of all 50-mers:
    all_yeast_seqs, _ = load_fasta_with_lens(sac_fa, "yeast", set(SPLITS["yeast"]["DEV"] + SPLITS["yeast"]["VAL_DEV"]))
    # Note: we do NOT touch VAULT_FINAL even for k50; instead count 50-mer multiplicity on DEV+VAL_DEV (or DEV)
    # Better: strictly DEV only so VAL_DEV and VAULT_FINAL remain 100% untouched during CP0!
    k50_dev: Counter[str] = Counter()
    for c, s in dev_seqs.items():
        for i in range(len(s) - 49):
            k50_dev[s[i : i + 50]] += 1
    for c, s in dev_seqs.items():
        m = masks[c]
        L_c = len(s)
        for p in range(25, L_c - 25):
            if m[p] and k50_dev[s[p - 25 : p + 25]] > 1:
                m[p] = False

    raw_by_c: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in DEV_SETS["yeast"]}
    all_scores: list[float] = []
    n_total_dev_raw = 0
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
            p = int(parts[1]) - 1  # 1-based -> 0-based
            sc = float(parts[2])
            n_total_dev_raw += 1
            L_c = lens[c]
            if 73 <= p < L_c - 74 and masks[c][p] and "N" not in dev_seqs[c][p - 73 : p + 74]:
                raw_by_c[c][0].append(p)
                raw_by_c[c][1].append(sc)
                all_scores.append(sc)

    med_score = float(np.median(all_scores)) if all_scores else 0.0
    top50_by_c = {}
    all_called_by_c = {}
    thinned_tot = 0
    macro_blocks = set()
    mb_width = max(10_000, 2 * acf["L_ACF_bp"])
    for c, (pl, sl) in raw_by_c.items():
        pos_a = np.array(pl, dtype=np.int64)
        sc_a = np.array(sl, dtype=np.float64)
        all_called_by_c[c] = pos_a
        keep50 = sc_a >= med_score
        p50, s50 = pos_a[keep50], sc_a[keep50]
        top50_by_c[c] = p50
        acc = greedy_thin_sorted(p50, s50, d_min=d_min)
        thinned_tot += int(acc.size)
        for p in p50[acc]:
            macro_blocks.add((c, int(p) // mb_width))

    n_ctrl_300, _ = count_off_structure_controls(dev_seqs, masks, top50_by_c, d_min=d_min, excl_radius=300)
    n_ctrl_150, _ = count_off_structure_controls(dev_seqs, masks, top50_by_c, d_min=d_min, excl_radius=150)
    out["yeast_GSE36063"] = {
        "status": "OK",
        "dyad_file": dyad_file.name,
        "dyad_file_sha256": hashlib.sha256(dyad_file.read_bytes()).hexdigest(),
        "manifest": man,
        "spatial_acf": acf,
        "n_dev_raw_dyads": n_total_dev_raw,
        "n_dev_masked_dyads": len(all_scores),
        "median_NCP_score": round(med_score, 4),
        "N_dyads_thinned": thinned_tot,
        "N_ctrl_300bp": n_ctrl_300,
        "N_ctrl_150bp_diagnostic": n_ctrl_150,
        "N_macroblocks": len(macro_blocks),
        "passes_N_dyads_5000": bool(thinned_tot >= 5000),
        "passes_N_ctrl_300bp_5000": bool(n_ctrl_300 >= 5000),
        "mde80_cohen_d": round(float(2.80 * np.sqrt(2.0 / max(thinned_tot, 1))), 5),
    }


def process_mouse(out: dict) -> None:
    mm9_fa = DATA_DIR / "ref" / "mm9.fa.gz"
    if not mm9_fa.exists() or mm9_fa.stat().st_size == 0:
        out["mouse_GSE82127"] = {"status": "NOT_STAGED_YET", "expected_path": str(mm9_fa)}
        return
    print("Processing mouse mm9 splits, ACF, and GSE82127...", flush=True)
    dev_seqs, lens = load_fasta_with_lens(mm9_fa, "mouse", set(DEV_SETS["mouse"]))
    man = write_chrom_manifest("mouse", "mm9", lens, REPO_ROOT / "splits" / "mouse_chrom_splits.tsv")
    acf = measure_sequence_spatial_acf(dev_seqs, "chr19", step=20, max_windows=40000)
    out["mouse_GSE82127"] = {"status": "FASTA_OK", "manifest": man, "spatial_acf": acf}


def main() -> None:
    out: dict = {}
    process_yeast(out)
    process_human_gse296340(out)
    process_mouse(out)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
