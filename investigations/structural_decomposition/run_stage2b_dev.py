#!/usr/bin/env python3
"""Stage 2B DEV-Only Comprehensive Structural Decomposition & Datasets 1-3 Suite.

STRICT SPLIT GUARD:
- Uses ONLY pre-registered hg38 DEV autosomes (`chr1,3,5,7,9,11,13,15,17,19,22`).
- Every parser loop checks `if c not in HG38_DEV_SET: continue` as its VERY FIRST statement.
- NEVER touches VAL_DEV or VAULT_FINAL.
"""
from __future__ import annotations

import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)

DATA_DIR = REPO_ROOT / "data"
STAGE2_TMPL = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")

OUT_RESULTS = Path(__file__).resolve().parent / "results" / "stage2b_dev_results.json"
OUT_DEMO = Path(__file__).resolve().parent / "results" / "stage2b_demo_plot_data.json"


def _strip_macro_blocks(dec: dict) -> dict:
    """Keep compact decomposition summaries without bloated raw per-block dump."""
    return {k: v for k, v in dec.items() if k != "macro_blocks"}


def _compact_scan(sc: dict) -> dict:
    return {
        "n_input": sc["n_input"],
        "n_valid_whole501bp": sc["n_valid_whole501bp"],
        "n_thinned": sc["n_thinned"],
        "n_matched_pairs": sc["n_matched_pairs"],
        "n_clusters": sc["n_clusters"],
        "k_eff_mean": sc["k_eff_mean"],
        "q1": sc["q1"],
        "q2": sc["q2"],
        "q3": sc["q3"],
        "q4": sc["q4"],
        "x_stft": sc["x_stft"],
        "p_coh": sc["p_coh"],
        "delta_p_incoh": sc["delta_p_incoh"],
        "delta_gc_smooth15_81": sc["delta_gc_smooth15"][::5],
        "warning": sc["warning"],
    }


def _load_tsv_hg38_dev(path: Path, col: int = 1, skip: int = 1) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for _ in range(skip):
            fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[col]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_encode_summits_dev(path: Path) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]) + int(p[9]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_gencode_tss_3ss_dev() -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    tss: dict[str, dict[int, int]] = {c: {} for c in HG38_DEV_CHROMS}
    exons_by_tx: dict[tuple[str, str, int], list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            if feat == "transcript":
                pos = s0 if st > 0 else e0
                tss[c].setdefault(pos, st)
            else:
                ki = attrs.find('transcript_id "')
                if ki >= 0:
                    kj = attrs.find('"', ki + 15)
                    exons_by_tx[(c, attrs[ki + 15 : kj], st)].append((s0, e0))

    ss3: dict[str, dict[int, int]] = {c: {} for c in HG38_DEV_CHROMS}
    exon_bins: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    tss_bins: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    for c in HG38_DEV_CHROMS:
        for p0 in tss[c]:
            blk = p0 // 10_000
            tss_bins[c].add(blk)
            tss_bins[c].add(max(0, blk - 1))
            tss_bins[c].add(blk + 1)
    for (c, _tx, st), exs in exons_by_tx.items():
        for s0, e0 in exs:
            for b in range(s0 // 10_000, e0 // 10_000 + 1):
                exon_bins[c].add(b)
        if len(exs) < 2:
            continue
        exs.sort(key=(lambda x: x[0]) if st > 0 else (lambda x: -x[0]))
        for i in range(1, len(exs)):
            acc = exs[i][0] if st > 0 else exs[i][1]
            ss3[c].setdefault(acc, st)

    out = {}
    for nm, raw in [("GENCODE_TSS", tss), ("GENCODE_3SS", ss3)]:
        pd, sd = {}, {}
        for c in HG38_DEV_CHROMS:
            ks = sorted(raw[c].keys())
            pd[c] = np.asarray(ks, dtype=np.int64)
            sd[c] = np.asarray([raw[c][k] for k in ks], dtype=np.int8)
        out[nm] = (pd, sd)
    out["_meta_bins"] = (tss_bins, exon_bins)
    return out


def _build_block_annotations(
    hg38_seqs: dict[str, str],
    tss_bins: dict[str, set[int]],
    exon_bins: dict[str, set[int]],
    ctcf_peaks: dict[str, np.ndarray],
) -> tuple[dict[tuple[str, int], float], dict[str, set[int]], dict[str, set[int]], dict[str, set[int]]]:
    gc_by_blk: dict[tuple[str, int], float] = {}
    ctcf_bins: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    for c in HG38_DEV_CHROMS:
        for p in ctcf_peaks[c]:
            ctcf_bins[c].add(int(p) // 10_000)
        seq = hg38_seqs[c]
        arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
        is_gc = ((arr == ord("G")) | (arr == ord("C"))).astype(np.float32)
        n_b = len(seq) // 10_000
        for bi in range(n_b):
            s = bi * 10_000
            gc_by_blk[(c, bi * 10_000)] = float(is_gc[s : s + 10_000].mean())
    return gc_by_blk, tss_bins, exon_bins, ctcf_bins


def _compartment_attribution(
    macro_blocks: list[dict],
    gc_by_blk: dict[tuple[str, int], float],
    tss_bins: dict[str, set[int]],
    exon_bins: dict[str, set[int]],
    ctcf_bins: dict[str, set[int]],
) -> dict:
    if len(macro_blocks) < 20:
        return {}
    c_rot = np.array([b["c_rot"] for b in macro_blocks], dtype=np.float64)
    c_inc = np.array([b["c_incoh"] for b in macro_blocks], dtype=np.float64)
    c_gc = np.array([b["c_gc"] for b in macro_blocks], dtype=np.float64)
    c_pcoh = np.array([b["c_pcoh_cmf"] for b in macro_blocks], dtype=np.float64)
    dens = np.array([b["mean_raw_density_1kb"] for b in macro_blocks], dtype=np.float64)
    gc_arr = np.array([gc_by_blk.get((b["chrom"], b["block_start_bp"]), 0.41) for b in macro_blocks], dtype=np.float64)
    is_tss = np.array([1.0 if (b["block_start_bp"] // 10_000) in tss_bins[b["chrom"]] else 0.0 for b in macro_blocks])
    is_exon = np.array([1.0 if (b["block_start_bp"] // 10_000) in exon_bins[b["chrom"]] else 0.0 for b in macro_blocks])
    is_ctcf = np.array([1.0 if (b["block_start_bp"] // 10_000) in ctcf_bins[b["chrom"]] else 0.0 for b in macro_blocks])

    res = {}
    for ch_name, y in [("c_rot", c_rot), ("c_incoh", c_inc), ("c_gc", c_gc), ("c_pcoh_cmf", c_pcoh)]:
        ch_d = {}
        for f_name, x in [("raw_density_1kb", dens), ("block_gc", gc_arr), ("near_tss", is_tss), ("exonic", is_exon), ("ctcf_bound", is_ctcf)]:
            if np.std(x) < 1e-12 or np.std(y) < 1e-12:
                ch_d[f_name] = {"rho": 0.0, "p": 1.0}
            else:
                rho, pv = spearmanr(x, y)
                ch_d[f_name] = {"rho": float(rho), "p": float(pv)}
        res[ch_name] = ch_d
    # Also compute mean contribution inside TSS/CTCF vs background blocks
    res["stratum_means"] = {
        "n_blocks_tss": int(is_tss.sum()),
        "c_rot_tss_vs_bg": [float(c_rot[is_tss > 0.5].mean()) if is_tss.sum() >= 5 else None, float(c_rot[is_tss < 0.5].mean()) if (is_tss < 0.5).sum() >= 5 else None],
        "c_incoh_tss_vs_bg": [float(c_inc[is_tss > 0.5].mean()) if is_tss.sum() >= 5 else None, float(c_inc[is_tss < 0.5].mean()) if (is_tss < 0.5).sum() >= 5 else None],
        "c_rot_ctcf_vs_bg": [float(c_rot[is_ctcf > 0.5].mean()) if is_ctcf.sum() >= 5 else None, float(c_rot[is_ctcf < 0.5].mean()) if (is_ctcf < 0.5).sum() >= 5 else None],
        "c_incoh_ctcf_vs_bg": [float(c_inc[is_ctcf > 0.5].mean()) if is_ctcf.sum() >= 5 else None, float(c_inc[is_ctcf < 0.5].mean()) if (is_ctcf < 0.5).sum() >= 5 else None],
    }
    return res


def _load_staged_npz(path: Path) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    z = np.load(path)
    arms = sorted({k.split("__")[0] for k in z.keys()})
    out = {}
    for arm in arms:
        pd, sd = {}, {}
        for c in HG38_DEV_CHROMS:
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            pd[c] = z[f"{arm}__{c}__p"]
            sd[c] = z[f"{arm}__{c}__s"]
        out[arm] = (pd, sd)
    return out


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    tmpl = json.loads(STAGE2_TMPL.read_text(encoding="utf-8"))["template"]

    print("[Stage 2B] Loading hg38 DEV sequences & masks...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    win501_hg38 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    t_idx = time.time()
    hg38_idx = corduroy.TranslationalIndex(hg38_seqs, win501_hg38)
    print(f"  Built reusable hg38 DEV TranslationalIndex in {time.time() - t_idx:.1f}s", flush=True)

    valid_sites = {c: np.flatnonzero(win501_hg38[c]).astype(np.int64) for c in HG38_DEV_CHROMS}
    chrom_counts = np.array([valid_sites[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    chrom_probs = chrom_counts / chrom_counts.sum()

    results: dict = {
        "meta": {"split": "DEV_ONLY", "timestamp": time.strftime("%Y-%m-%d %H:%M:%S")},
        "A_null_and_oracles": {},
        "B_core_arms_decomp": {},
        "C_new_datasets_scan_and_decomp": {},
        "D_compartment_attributions": {},
        "E_novel_biology_candidates": [],
    }

    # --- SECTION A: 50-Rep Pure Null + Planted Semi-Synthetic DEV Oracles ---
    print("\n[A] Running 50-rep DEV pure null & planted GSE296340 decomposition oracles...", flush=True)
    rng = np.random.default_rng(202614)
    def _sample_bg(n_pts: int) -> dict[str, np.ndarray]:
        draws = rng.multinomial(n_pts, chrom_probs)
        return {
            c: (np.sort(rng.choice(valid_sites[c], size=min(int(draws[i]), valid_sites[c].size), replace=False)) if draws[i] > 0 else np.empty(0, dtype=np.int64))
            for i, c in enumerate(HG38_DEV_CHROMS)
        }

    t_n = time.time()
    f_het_rot, f_lor_rot, f_sp_rot, f_2phi, f_qrot = [], [], [], [], []
    f_het_inc, f_lor_inc, f_sp_inc = [], [], []
    for rep in range(50):
        ev_n = _sample_bg(20_000)
        d = hg38_idx.decompose(ev_n, mask_radius=1, thin_bp=200, k_twins=8, n_perm=150, n_perm_spatial=150, seed=30_000 + rep)
        ra, qi, rc = d["rot_a1"], d["q1_incoh"], d["rot_cancellation"]
        f_het_rot.append(ra["p_block_het"] <= 0.05)
        f_lor_rot.append(ra["p_lorenz_top10"] <= 0.05)
        f_sp_rot.append(ra["p_spatial_fwer"] <= 0.05)
        f_2phi.append(rc["axial_2phi_p"] <= 0.05)
        f_qrot.append(rc["incoh_q_p"] <= 0.05)
        f_het_inc.append(qi["p_block_het"] <= 0.05)
        f_lor_inc.append(qi["p_lorenz_top10"] <= 0.05)
        f_sp_inc.append(qi["p_spatial_fwer"] <= 0.05)
        if (rep + 1) % 25 == 0:
            print(f"  null rep {rep+1}/50 ({time.time() - t_n:.1f}s)", flush=True)
    null_res = {
        "n_reps": 50,
        "n_events": 20_000,
        "fpr_rot_block_het": float(np.mean(f_het_rot)),
        "fpr_rot_lorenz_top10": float(np.mean(f_lor_rot)),
        "fpr_rot_spatial_fwer": float(np.mean(f_sp_rot)),
        "fpr_axial_2phi": float(np.mean(f_2phi)),
        "fpr_incoh_q": float(np.mean(f_qrot)),
        "fpr_incoh_block_het": float(np.mean(f_het_inc)),
        "fpr_incoh_lorenz_top10": float(np.mean(f_lor_inc)),
        "fpr_incoh_spatial_fwer": float(np.mean(f_sp_inc)),
        "runtime_sec": round(time.time() - t_n, 2),
    }
    results["A_null_and_oracles"]["pure_dev_null_50rep"] = null_res
    print(f"  => DEV Null FPR@0.05: rot_het={null_res['fpr_rot_block_het']:.3f}, lor={null_res['fpr_rot_lorenz_top10']:.3f}, sp={null_res['fpr_rot_spatial_fwer']:.3f}, 2phi={null_res['fpr_axial_2phi']:.3f}, q={null_res['fpr_incoh_q']:.3f}", flush=True)

    gse29_all = _load_tsv_hg38_dev(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    # Subsample cleanly to ~45,000 valid thinned dyads for uniform oracles; sample from full valid dyads for dense hotspot
    gse29_sub = {}
    gse29_valid = {}
    for c in HG38_DEV_CHROMS:
        arr = gse29_all[c]
        arr = arr[(arr >= 252) & (arr < len(hg38_seqs[c]) - 252)]
        arr = arr[win501_hg38[c][arr]]
        gse29_valid[c] = arr
        gse29_sub[c] = arr[::10] if arr.size > 5000 else arr

    # Build 4 oracles on hg38 DEV
    bg_36k = _sample_bg(36_000)
    or_unif100 = {c: gse29_sub[c] for c in HG38_DEV_CHROMS}
    or_unif10 = {}
    or_hot10 = {}
    or_opp50 = {}
    for ci, c in enumerate(HG38_DEV_CHROMS):
        arr = gse29_sub[c]
        arr_full = gse29_valid[c]
        k10 = max(1, arr.size // 10)
        pick_u = np.sort(rng.choice(arr, size=min(k10, arr.size), replace=False))
        or_unif10[c] = np.unique(np.concatenate([pick_u, bg_36k[c]]))
        # Concentrated ~10% hotspot: take dense dyads from full gse29_valid strictly inside 6 x 250kb pockets per chrom
        centers = rng.choice(arr_full, size=min(6, arr_full.size), replace=False) if arr_full.size > 0 else np.empty(0, dtype=np.int64)
        mask_h = np.zeros(arr_full.size, dtype=bool)
        for ctr in centers:
            mask_h |= np.abs(arr_full - ctr) <= 125_000
        hot_dy = arr_full[mask_h]
        or_hot10[c] = np.unique(np.concatenate([hot_dy, bg_36k[c]]))
        # Opposite-phase 50/50 mixture (+0 vs +5 bp -> 180 deg shift at 10.5bp)
        shifts = np.where((np.arange(arr.size) % 2) == 0, 0, 5).astype(np.int64)
        or_opp50[c] = np.unique(arr + shifts)

    for o_name, ev_o in [
        ("Oracle_Uniform_100pct", or_unif100),
        ("Oracle_Uniform_10pct", or_unif10),
        ("Oracle_Hotspot_10pct", or_hot10),
        ("Oracle_Opposite_50_50", or_opp50),
    ]:
        dec = hg38_idx.decompose(ev_o, mask_radius=1, thin_bp=200, max_events=80_000, k_twins=8, n_perm=300, n_perm_spatial=300, seed=42)
        results["A_null_and_oracles"][o_name] = _strip_macro_blocks(dec)
        ra, rc = dec["rot_a1"], dec["rot_cancellation"]
        print(
            f"  [Oracle] {o_name:22s} n={dec['n_matched_pairs']:6d} | "
            f"rotZ={ra['pooled_z']:+6.1f} I2={ra['i2_pct']:4.1f}% pHet={ra['p_block_het']:.3f} "
            f"t10={ra['top10_share']:+.2f}(pLor={ra['p_lorenz_top10']:.3f}) ret10={ra['trimmed_10pct_retained']:+.2f} "
            f"pSp={ra['p_spatial_fwer']:.3f} | coh/inc={rc['coh_to_incoh_ratio']:.3f} qP={rc['incoh_q_p']:.3f} 2phiP={rc['axial_2phi_p']:.3f}",
            flush=True,
        )

    # --- Preload compartment references on DEV ---
    print("\n[Prefetch] Building DEV genomic compartment references (GENCODE, CTCF, block GC)...", flush=True)
    gc_ref = _load_gencode_tss_3ss_dev()
    tss_bins, exon_bins = gc_ref["_meta_bins"]
    ctcf_peaks = _load_encode_summits_dev(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz")
    gc_by_blk, tss_bins, exon_bins, ctcf_bins = _build_block_annotations(hg38_seqs, tss_bins, exon_bins, ctcf_peaks)

    # --- SECTION B: Existing Core DEV Arms Decomposition ---
    print("\n[B] Running structural decomposition across core DEV arms...", flush=True)
    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    mlv_k562, _, _ = load_track2_arm("MLV_K562_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)
    gse36979 = _load_tsv_hg38_dev(DATA_DIR / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz")
    nrf1_peaks = _load_encode_summits_dev(CHIP_DIR / "NRF1_ENCFF259YUE.bed.gz")

    core_specs = [
        ("GSE296340_Chem_Dyad", gse29_all, None, None, 1),
        ("GSE36979_MNase_Dyad", gse36979, None, None, 1),
        ("SBS17b", t1_all["SBS17b"][0], None, t1_all["SBS17b"][1], 1),
        ("SBS7a", t1_all["SBS7a"][0], None, t1_all["SBS7a"][1], 1),
        ("SBS5", t1_all["SBS5"][0], None, t1_all["SBS5"][1], 1),
        ("PFV_WT", pfv_wt, None, None, 6),
        ("PFV_Naked", pfv_nak, None, None, 6),
        ("HIV1_293T", hiv_293t, None, None, 6),
        ("MLV_K562", mlv_k562, None, None, 6),
        ("UV_CPD_Cell", uv_cell, None, None, 1),
        ("UV_CPD_Naked", uv_nak, None, None, 1),
        ("cfDNA_IH02_Short_5p", cf_short, None, None, 6),
        ("cfDNA_IH02_Mono_Mid", cf_mono, None, None, 1),
        ("CTCF_ENCODE", ctcf_peaks, None, None, 12),
        ("NRF1_ENCODE", nrf1_peaks, None, None, 12),
        ("GENCODE_TSS", gc_ref["GENCODE_TSS"][0], gc_ref["GENCODE_TSS"][1], None, 12),
        ("GENCODE_3SS", gc_ref["GENCODE_3SS"][0], gc_ref["GENCODE_3SS"][1], None, 12),
    ]
    for name, ev_d, st_d, grp_d, mr in core_specs:
        dec = hg38_idx.decompose(
            ev_d, strands_by_c=st_d, groups_by_c=grp_d, mask_radius=mr, thin_bp=200,
            max_events=150_000, k_twins=8, n_perm=250, n_perm_spatial=250, seed=42,
        )
        results["B_core_arms_decomp"][name] = _strip_macro_blocks(dec)
        results["D_compartment_attributions"][name] = _compartment_attribution(
            dec["macro_blocks"], gc_by_blk, tss_bins, exon_bins, ctcf_bins
        )
        ra, qi, rc = dec["rot_a1"], dec["q1_incoh"], dec["rot_cancellation"]
        dn_str = f" | donorI2={dec['donor_summary']['i2_pct']:.1f}% pD={dec['donor_summary']['p_donor_het']:.3f}" if dec["donor_summary"] else ""
        print(
            f"  [B] {name:20s} n={dec['n_matched_pairs']:6d} | rotZ={ra['pooled_z']:+6.1f} I2={ra['i2_pct']:4.1f}%(p={ra['p_block_het']:.3f}) "
            f"pLor={ra['p_lorenz_top10']:.3f} pSp={ra['p_spatial_fwer']:.3f} | "
            f"incZ={qi['pooled_z']:+5.1f} I2_i={qi['i2_pct']:4.1f}%(p={qi['p_block_het']:.3f}) | "
            f"qZ={rc['incoh_q_z']:+5.1f} 2phiP={rc['axial_2phi_p']:.3f} rhoD={ra['spearman_density_1kb']:+.3f}{dn_str}",
            flush=True,
        )
    del t1_all

    # --- SECTION C: Datasets 1 + 2 + 3 Full Scan (A1 + Q1-Q4) + Structural Decomposition ---
    print("\n[C] Running Corduroy full translational scan + decomposition on Datasets 1-3 (XR-seq, eG4/PQS, PRO-seq)...", flush=True)
    extra_batches = [
        (_load_staged_npz(STAGE2B_CACHE / "xrseq_gse67941_dev.npz"), 12),
        (_load_staged_npz(STAGE2B_CACHE / "eg4_pqs_gse133379_dev.npz"), 12),
        (_load_staged_npz(STAGE2B_CACHE / "proseq_gse89230_dev.npz"), 1),
    ]
    for arm_map, mr in extra_batches:
        for arm, (pd, sd) in arm_map.items():
            # For constitutive G4 or sparse sets preserve all; cap large arms at 150k inside Rust
            sc = hg38_idx.scan(
                pd, strands_by_c=sd, template=tmpl, mask_radius=mr, thin_bp=200,
                max_events=150_000, k_twins=8, n_perm=1000, n_boot=300, seed=42,
            )
            dec = hg38_idx.decompose(
                pd, strands_by_c=sd, mask_radius=mr, thin_bp=200,
                max_events=150_000, k_twins=8, n_perm=250, n_perm_spatial=250, seed=42,
            )
            results["C_new_datasets_scan_and_decomp"][arm] = {
                "mask_radius": mr,
                "scan": _compact_scan(sc),
                "decomp": _strip_macro_blocks(dec),
            }
            results["D_compartment_attributions"][arm] = _compartment_attribution(
                dec["macro_blocks"], gc_by_blk, tss_bins, exon_bins, ctcf_bins
            )
            q1, q2, q4 = sc["q1"], sc["q2"], sc["q4"]
            ra, qi, rc = dec["rot_a1"], dec["q1_incoh"], dec["rot_cancellation"]
            print(
                f"  [C] {arm:24s} mr={mr:2d} n={sc['n_matched_pairs']:6d} | Q1={q1['call']:28s} "
                f"pCoh={q1['p_coh_core_minus_flank']['estimate']:+.4f} dInc={q1['delta_incoh_core_minus_flank']['estimate']:+.2f} "
                f"dGC={q1['delta_gc_core_minus_flank']['estimate']:+.4f} | Q2 d_inc={q2['d_hat_incoh_bp']} d_coh={q2['d_hat_coh_bp']} | "
                f"Q4 s_coh={q4['s_hat_coh_bp']}(r2={q4['r2_coh_best']}) | "
                f"Decomp: rotZ={ra['pooled_z']:+5.1f} I2={ra['i2_pct']:4.1f}% pSp={ra['p_spatial_fwer']:.3f} qZ={rc['incoh_q_z']:+5.1f} 2phiP={rc['axial_2phi_p']:.3f}",
                flush=True,
            )

    # --- SECTION E: Automated Novel-Biology Candidate Screening ---
    candidates = []
    all_decomp_map = dict(results["B_core_arms_decomp"])
    for arm, rec in results["C_new_datasets_scan_and_decomp"].items():
        all_decomp_map[arm] = rec["decomp"]

    for arm, d_rec in all_decomp_map.items():
        ra, qi, rc = d_rec["rot_a1"], d_rec["q1_incoh"], d_rec["rot_cancellation"]
        flags = []
        if rc["incoh_q_p"] <= 0.01 and rc["incoh_q_z"] >= 3.0 and rc["coh_to_incoh_ratio"] < 0.25:
            flags.append(f"HIDDEN_PHASE_CANCELLATION(qZ={rc['incoh_q_z']:+.1f}, ratio={rc['coh_to_incoh_ratio']:.3f}, 2phiP={rc['axial_2phi_p']:.3f})")
        elif rc["axial_2phi_p"] <= 0.01 and rc["axial_2phi_z"] >= 3.0:
            flags.append(f"AXIAL_BIMODAL_2PHI(2phiZ={rc['axial_2phi_z']:.1f}, deg={rc['axial_2phi_deg']:+.1f})")
        if ra["p_block_het"] <= 0.01 and ra["i2_pct"] >= 35.0:
            flags.append(f"ROT_HETEROGENEOUS_HOTSPOTS(I2={ra['i2_pct']:.1f}%, pHet={ra['p_block_het']:.3f}, pSp={ra['p_spatial_fwer']:.3f})")
        if qi["p_block_het"] <= 0.01 and qi["i2_pct"] >= 35.0:
            flags.append(f"TRANSL_INCOH_HETEROGENEITY(I2={qi['i2_pct']:.1f}%, pHet={qi['p_block_het']:.3f}, pSp={qi['p_spatial_fwer']:.3f})")
        if abs(ra["spearman_density_1kb"]) >= 0.03 and ra["p_spearman_density_1kb"] <= 1e-4:
            flags.append(f"DENSITY_COUPLED_ROT(rho={ra['spearman_density_1kb']:+.3f}, p={ra['p_spearman_density_1kb']:.2e})")
        if flags:
            candidates.append({"arm": arm, "n": d_rec["n_matched_pairs"], "flags": flags})
    results["E_novel_biology_candidates"] = candidates

    OUT_RESULTS.parent.mkdir(parents=True, exist_ok=True)
    OUT_RESULTS.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Build compact, rich demo-plot payload for Claude Opus 5.5
    demo_payload = {
        "description": "Verified DEV-only Corduroy Stage 2B structural decomposition & isometric ridgeline data for Claude Opus 5.5 demo plots.",
        "oracles_and_null": results["A_null_and_oracles"],
        "isometric_ridgeline_arms": {
            arm: {
                "rot_block_z_centers": rec["rot_a1"]["block_z_hist_centers"],
                "rot_block_z_density": rec["rot_a1"]["block_z_hist_density"],
                "incoh_block_z_density": rec["q1_incoh"]["block_z_hist_density"],
                "rot_i2_pct": rec["rot_a1"]["i2_pct"],
                "rot_p_het": rec["rot_a1"]["p_block_het"],
                "rot_p_spatial": rec["rot_a1"]["p_spatial_fwer"],
                "rot_pooled_z": rec["rot_a1"]["pooled_z"],
                "lorenz_curve": rec["rot_a1"]["lorenz_curve"],
                "spatial_acf": rec["rot_a1"]["spatial_acf"],
                "density_tiers": rec["density_tiers"],
                "rot_cancellation": rec["rot_cancellation"],
            }
            for arm, rec in all_decomp_map.items()
        },
        "new_datasets_scan": {
            arm: rec["scan"] for arm, rec in results["C_new_datasets_scan_and_decomp"].items()
        },
        "compartment_attributions": results["D_compartment_attributions"],
        "novel_biology_candidates": candidates,
    }
    OUT_DEMO.write_text(json.dumps(demo_payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nDone! Wrote {OUT_RESULTS} & {OUT_DEMO} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
