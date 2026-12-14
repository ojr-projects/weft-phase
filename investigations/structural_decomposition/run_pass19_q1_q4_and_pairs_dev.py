#!/usr/bin/env python3
"""Pass 19 Script A: DEV-Only Q1 ROC & Motif Oracles, Q4 Unmasked Null/Jitter/Mixture/PFV,
and 200-Rep Unequal-Density Pair Nulls (Steers 60b-d, 61a-d, 63b, 66d).

STRICT SPLIT GUARD:
- Enforces `splits/CORDUROY_DEV_LOCK.json` via `enforce_corduroy_split_lock("DEV")`.
- Uses ONLY `HG38_DEV_SET` chromosomes (`chr1,3,5,7,9,11,13,15,17,19,22`), checked FIRST in every parser loop.
- NEVER touches `VAL_DEV` or `VAULT_FINAL`.
"""
from __future__ import annotations

import gc
import gzip
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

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
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
DYAD_PATH = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
MNASE_PATH = REPO_ROOT / "data" / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz"
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass19_q1_q4_and_pairs_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def save_ckpt(data: dict) -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")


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


def _load_encode_narrowpeak_summits_dev(path: Path) -> dict[str, np.ndarray]:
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


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    counts = rng.multinomial(n_total, probs)
    ev_out = {}
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            continue
        w = win501[c]
        lo, hi = 252, len(w) - 252
        p_ok = max(valid_fracs[c], 0.05)
        acc = []
        while True:
            cur_n = acc[0].size if acc else 0
            need = k_i - cur_n
            draw_n = min(int(need * 1.4 / p_ok) + 4096, 2_000_000)
            cand = rng.integers(lo, hi, size=draw_n, dtype=np.int64)
            cand = cand[w[cand] != 0]
            cand = np.unique(cand) if not acc else np.unique(np.concatenate([acc[0], cand]))
            acc = [cand]
            if cand.size >= k_i:
                ev_out[c] = np.sort(rng.choice(cand, size=k_i, replace=False)).astype(np.int64)
                break
    return ev_out


def summarize_scalar(vals: list[dict]) -> dict:
    zs = np.asarray([v["z_score"] for v in vals], dtype=np.float64)
    ps = np.asarray([v["p_two_sided"] for v in vals], dtype=np.float64)
    es = np.asarray([v["estimate"] for v in vals], dtype=np.float64)
    return {
        "n": int(zs.size),
        "mean_est": float(np.mean(es)),
        "mean_z": float(np.mean(zs)),
        "sd_z": float(np.std(zs, ddof=1)) if zs.size > 1 else 0.0,
        "fpr_p05": float(np.mean(ps <= 0.05)),
        "fpr_p01": float(np.mean(ps <= 0.01)),
        "fpr_z196": float(np.mean(np.abs(zs) > 1.96)),
    }


def q_summary(vals: list[float]) -> dict:
    if not vals:
        return {"n": 0}
    arr = np.asarray(vals, dtype=np.float64)
    return {
        "n": int(arr.size),
        "mean": float(np.mean(arr)),
        "p50": float(np.percentile(arr, 50)),
        "p90": float(np.percentile(arr, 90)),
        "p95": float(np.percentile(arr, 95)),
        "p99": float(np.percentile(arr, 99)),
        "max": float(np.max(arr)),
    }


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[Pass19-A] Loading hg38 DEV split, real arms, and motif oracle pools...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    t1_pos = {a: t1_all[a][0] for a in ("SBS17b", "SBS7a", "SBS2", "SBS13", "SBS5")}
    del t1_all

    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    mlv_k562, _, _ = load_track2_arm("MLV_K562_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)

    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    # Pre-collect motif pools BEFORE deleting hg38_seqs (Steer 60c)
    def collect_motif_pool(pattern: str, mid_offset: int) -> tuple[dict[str, np.ndarray], int]:
        rx = re.compile(pattern)
        pool: dict[str, np.ndarray] = {}
        tot = 0
        for c in HG38_DEV_CHROMS:
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            seq = hg38_seqs[c]
            w = win501[c]
            hi = len(seq) - 252
            pts = [m.start() + mid_offset for m in rx.finditer(seq) if 252 <= m.start() + mid_offset < hi and w[m.start() + mid_offset]]
            arr = np.asarray(pts, dtype=np.int64)
            pool[c] = arr
            tot += int(arr.size)
        return pool, tot

    periodic_pool, periodic_tot = collect_motif_pool(r"[AT]{3}[GC]{2}[AT]{3}[GC]{2}", 5)
    g10_pool, g10_tot = collect_motif_pool(r"G{10}", 5)
    # Test progressively shorter CTCF-like aperiodic cores to ensure adequate sample size on DEV
    ctcf_regex_used = r"CCACTAGGGGGCG"
    ctcf_pool, ctcf_tot = collect_motif_pool(ctcf_regex_used, 6)
    if ctcf_tot < 2000:
        for pat_cand, off in [(r"CCACTAGGGGGC", 6), (r"CCACTAGGGGG", 5), (r"CCACCAGGGGG", 5), (r"C[AC]ACTAGGGG", 5)]:
            p_cand, n_cand = collect_motif_pool(pat_cand, off)
            if n_cand >= 2000 or n_cand > ctcf_tot:
                ctcf_pool, ctcf_tot, ctcf_regex_used = p_cand, n_cand, pat_cand
            if n_cand >= 5000:
                break
    print(
        f"  Motif pools: periodic_10bp={periodic_tot:,}, aperiodic_G10={g10_tot:,}, "
        f"aperiodic_CTCF_core({ctcf_regex_used})={ctcf_tot:,}",
        flush=True,
    )

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    gse29 = _load_tsv_hg38_dev(DYAD_PATH)
    gse36 = _load_tsv_hg38_dev(MNASE_PATH)
    ctcf_peaks = _load_encode_narrowpeak_summits_dev(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz")

    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}

    dy_counts = np.array([gse29[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    dy_probs = dy_counts / dy_counts.sum()

    out: dict = {
        "meta": {
            "split": "DEV",
            "n_perm": 999,
            "n_boot": 200,
            "mask_radius_policy": {
                "base_exact_assays": 1,
                "somatic_retroviral_cfdna_motif_null": 6,
                "tf_summits": 12,
            },
            "motif_pools_total_valid_dev": {
                "periodic_10bp": periodic_tot,
                "aperiodic_G10": g10_tot,
                "aperiodic_CTCF_core": {"regex": ctcf_regex_used, "count": ctcf_tot},
            },
        }
    }
    print(f"  Ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)
    rng = np.random.default_rng(20261901)

    # =========================================================================
    # 1. Steer 60(c): Two Motif Oracles x 4 Masks x 50 Reps
    # =========================================================================
    print("\n=== [1] Motif Oracles (Steer 60c: periodic vs aperiodic, mr=1,6,12,20, 50 reps) ===", flush=True)
    motif_res = {}
    oracle_defs = [
        ("periodic_10bp_motif", periodic_pool, "10-bp periodic motif [AT]{3}[GC]{2}[AT]{3}[GC]{2}"),
        ("aperiodic_G10_motif", g10_pool, "aperiodic homopolymer G{10}"),
    ]
    if ctcf_tot >= 1500:
        oracle_defs.append(("aperiodic_CTCF_core", ctcf_pool, f"aperiodic central motif {ctcf_regex_used}"))

    for o_name, pool_d, desc in oracle_defs:
        p_counts = np.array([pool_d[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
        p_tot = int(p_counts.sum())
        p_probs = p_counts / max(p_tot, 1)
        by_mr = {}
        n_draw = min(20_000, p_tot)
        n_reps_m = 50 if p_tot > 20_000 else 1
        for mr in [1, 6, 12, 20]:
            calls = Counter()
            pcohs, pcoh_ps, onsb_ests, onsb_ps, ratios, onsb_pass, rot_core = [], [], [], [], [], [], []
            for r in range(n_reps_m):
                if p_tot <= 20_000:
                    ev_m = pool_d
                else:
                    cnts = rng.multinomial(n_draw, p_probs)
                    ev_m = {c: np.sort(rng.choice(pool_d[c], size=min(int(k), pool_d[c].size), replace=False)) for c, k in zip(HG38_DEV_CHROMS, cnts)}
                sc = idx.scan(ev_m, template=tmpl, mask_radius=mr, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=10_000 + mr * 100 + r)
                q1 = sc["q1"]
                calls[q1["call"]] += 1
                pcohs.append(float(q1["p_coh_core_minus_flank"]["estimate"]))
                pcoh_ps.append(float(q1["p_coh_core_minus_flank"]["p_two_sided"]))
                onsb_ests.append(float(q1["coh_on_minus_sb_core"]["estimate"]))
                onsb_ps.append(float(q1["coh_on_minus_sb_core"]["p_two_sided"]))
                ratios.append(float(q1["coh_vs_sb_ratio"]))
                onsb_pass.append(bool(q1["coh_on_minus_sb_core"]["p_two_sided"] <= 0.05 and q1["coh_on_minus_sb_core"]["estimate"] > 0.0))
                rot_core.append(bool(q1["call"] == "CORE_ENRICHED_ROTATIONAL"))
            by_mr[f"mr{mr}"] = {
                "n_reps": n_reps_m,
                "n_target_raw": n_draw,
                "call_counts": dict(calls),
                "is_rot_core_rate": float(np.mean(rot_core)),
                "on_minus_sb_pass_rate": float(np.mean(onsb_pass)),
                "pcoh_est_mean": float(np.mean(pcohs)),
                "pcoh_p05_rate": float(np.mean(np.asarray(pcoh_ps) <= 0.05)),
                "onsb_est_mean": float(np.mean(onsb_ests)),
                "onsb_p05_rate": float(np.mean(np.asarray(onsb_ps) <= 0.05)),
                "coh_vs_sb_ratio_mean": float(np.mean(ratios)),
            }
            print(
                f"  [{o_name:20s} mr={mr:2d} reps={n_reps_m:2d}] rot_core={np.mean(rot_core):.2f} "
                f"on_sb_pass={np.mean(onsb_pass):.2f} pCoh={np.mean(pcohs):+.5f} ratio={np.mean(ratios):.2f} calls={dict(calls)}",
                flush=True,
            )
        motif_res[o_name] = {"description": desc, "total_valid_dev": p_tot, "by_mask": by_mr}
    out["steer60c_motif_oracles"] = motif_res
    save_ckpt(out)

    # =========================================================================
    # 2. Steer 61(a) Unmasked Q4 Null & Q1 Floor Uniform Null (200 reps, N=70k, mr=6)
    # =========================================================================
    print("\n=== [2] 200-rep Uniform Null (N=70k, mr=6) for Q1 & Unmasked Q4 (Steer 61a) ===", flush=True)
    raw_null_q1_q4 = []
    q4_verdicts = Counter()
    q1_verdicts = Counter()
    r2_gc_list, r2_inc_list, s_gc_list, s_inc_list, w_gc_list, w_inc_list = [], [], [], [], [], []
    raw_fit_pass_cnt = 0
    for r in range(200):
        ev = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng)
        sc = idx.scan(ev, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=20_000 + r)
        q1, q4 = sc["q1"], sc["q4"]
        q1_verdicts[q1["call"]] += 1
        q4_verdicts[q4["q4_verdict"]] += 1
        onsb_ok = bool(q1["coh_on_minus_sb_core"]["p_two_sided"] <= 0.05 and q1["coh_on_minus_sb_core"]["estimate"] > 0.0)
        raw_null_q1_q4.append({
            "pcoh_est": float(q1["p_coh_core_minus_flank"]["estimate"]),
            "pcoh_p": float(q1["p_coh_core_minus_flank"]["p_two_sided"]),
            "onsb_ok": onsb_ok,
        })
        if q4["q4_raw_fit_pass"]:
            raw_fit_pass_cnt += 1
        if q4["r2_gc_best"] is not None:
            r2_gc_list.append(float(q4["r2_gc_best"]))
        if q4["r2_incoh_best"] is not None:
            r2_inc_list.append(float(q4["r2_incoh_best"]))
        if q4["s_hat_gc_bp"] is not None:
            s_gc_list.append(float(q4["s_hat_gc_bp"]))
        if q4["s_hat_incoh_bp"] is not None:
            s_inc_list.append(float(q4["s_hat_incoh_bp"]))
        if q4["s_hat_gc_ci95_bp"] is not None:
            w_gc_list.append(float(q4["s_hat_gc_ci95_bp"][1] - q4["s_hat_gc_ci95_bp"][0]))
        if q4["s_hat_incoh_ci95_bp"] is not None:
            w_inc_list.append(float(q4["s_hat_incoh_ci95_bp"][1] - q4["s_hat_incoh_ci95_bp"][0]))
        if (r + 1) % 50 == 0:
            print(f"  Uniform null rep {r+1}/200 | raw_q4_pass={raw_fit_pass_cnt}/{r+1} (VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)

    out["uniform_null_N70k_mr6_200rep"] = {
        "n_reps": 200,
        "q1_call_counts": dict(q1_verdicts),
        "q4_verdict_counts": dict(q4_verdicts),
        "q4_raw_fit_pass_rate": float(raw_fit_pass_cnt / 200.0),
        "q4_unmasked_distributions": {
            "r2_gc_best": q_summary(r2_gc_list),
            "r2_incoh_best": q_summary(r2_inc_list),
            "s_hat_gc_bp": q_summary(s_gc_list),
            "s_hat_incoh_bp": q_summary(s_inc_list),
            "ci_width_gc_bp": q_summary(w_gc_list),
            "ci_width_incoh_bp": q_summary(w_inc_list),
        },
    }
    print(f"  -> Q4 unmasked raw_fit_pass={raw_fit_pass_cnt}/200 | r2_gc_p95={np.percentile(r2_gc_list,95):.3f} | r2_inc_p95={np.percentile(r2_inc_list,95):.3f}", flush=True)
    save_ckpt(out)

    # =========================================================================
    # 3. Steer 60(b,d) & 61(a) Full Real-Arm Q1 ROC + Raw Q4 on All Positives/Negatives/TF
    # =========================================================================
    print("\n=== [3] Full Q1 ROC & Raw Unmasked Q4 Across Positives, Negatives, TF & Oracles ===", flush=True)
    def sample_once(pool_d: dict[str, np.ndarray], n_draw: int = 20_000) -> dict[str, np.ndarray]:
        pc = np.array([pool_d[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
        if pc.sum() <= n_draw:
            return pool_d
        cnts = rng.multinomial(n_draw, pc / pc.sum())
        return {c: np.sort(rng.choice(pool_d[c], size=min(int(k), pool_d[c].size), replace=False)) for c, k in zip(HG38_DEV_CHROMS, cnts)}

    arm_catalog = [
        # (name, pos_dict, mr, truth_class)
        ("GSE296340_Chem_Dyad", gse29, 1, "positive"),
        ("GSE36979_MNase_Dyad", gse36, 1, "positive"),
        ("PFV_WT", pfv_wt, 6, "positive"),
        ("UV_CPD_Cell", uv_cell, 1, "positive"),
        ("SBS17b", t1_pos["SBS17b"], 6, "positive"),
        ("SBS7a", t1_pos["SBS7a"], 6, "positive"),
        ("HIV1_293T", hiv_293t, 6, "positive"),
        ("MLV_K562", mlv_k562, 6, "positive"),
        ("cfDNA_IH02_Short_5p", cf_short, 6, "positive"),
        ("cfDNA_IH02_Mono_Mid", cf_mono, 1, "positive"),
        ("PFV_Naked", pfv_nak, 6, "negative_control"),
        ("UV_CPD_Naked", uv_nak, 1, "negative_control"),
        ("SBS2", t1_pos["SBS2"], 6, "negative_control"),
        ("SBS13", t1_pos["SBS13"], 6, "negative_control"),
        ("SBS5", t1_pos["SBS5"], 6, "negative_control"),
        ("ENCODE_CTCF_TF", ctcf_peaks, 12, "tf_control"),
        ("Motif_Periodic_10bp", sample_once(periodic_pool, 20_000), 6, "motif_oracle"),
        ("Motif_Aperiodic_G10", sample_once(g10_pool, 20_000), 6, "motif_oracle"),
    ]
    if ctcf_tot >= 1500:
        arm_catalog.append(("Motif_Aperiodic_CTCF_core", sample_once(ctcf_pool, 20_000), 6, "motif_oracle"))

    arm_q1_q4 = {}
    pfv_curves = {}
    for arm_n, ev_d, mr, cls_lbl in arm_catalog:
        sc = idx.scan(ev_d, template=tmpl, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        q1, q4 = sc["q1"], sc["q4"]
        onsb_ok = bool(q1["coh_on_minus_sb_core"]["p_two_sided"] <= 0.05 and q1["coh_on_minus_sb_core"]["estimate"] > 0.0)
        arm_q1_q4[arm_n] = {
            "class": cls_lbl,
            "mask_radius": mr,
            "n_matched": int(sc["n_matched_pairs"]),
            "q1_call": q1["call"],
            "pcoh_cmf_est": float(q1["p_coh_core_minus_flank"]["estimate"]),
            "pcoh_cmf_ci95": q1["p_coh_core_minus_flank"]["ci95"],
            "pcoh_cmf_p": float(q1["p_coh_core_minus_flank"]["p_two_sided"]),
            "onsb_est": float(q1["coh_on_minus_sb_core"]["estimate"]),
            "onsb_ci95": q1["coh_on_minus_sb_core"]["ci95"],
            "onsb_p": float(q1["coh_on_minus_sb_core"]["p_two_sided"]),
            "onsb_ok": onsb_ok,
            "coh_vs_sb_ratio": float(q1["coh_vs_sb_ratio"]),
            "q4_raw_fit_pass": bool(q4["q4_raw_fit_pass"]),
            "q4_verdict": q4["q4_verdict"],
            "r2_gc_best": q4["r2_gc_best"],
            "r2_incoh_best": q4["r2_incoh_best"],
            "s_hat_gc_bp": q4["s_hat_gc_bp"],
            "s_hat_gc_ci95_bp": q4["s_hat_gc_ci95_bp"],
            "s_hat_incoh_bp": q4["s_hat_incoh_bp"],
            "s_hat_incoh_ci95_bp": q4["s_hat_incoh_ci95_bp"],
        }
        if arm_n in ("PFV_WT", "PFV_Naked"):
            pfv_curves[arm_n] = {
                "x_comp": sc["x_comp"],
                "delta_gc_smooth15": sc["delta_gc_smooth15"],
                "delta_p_incoh": sc["delta_p_incoh"],
                "p_coh": sc["p_coh"],
                "q1": q1,
                "q4": q4,
            }
        print(
            f"  [ROC] {arm_n:24s} ({cls_lbl:16s} mr={mr:2d}) pCoh={arm_q1_q4[arm_n]['pcoh_cmf_est']:+.5f}(p={arm_q1_q4[arm_n]['pcoh_cmf_p']:.4f}) "
            f"onsb={onsb_ok} Q1={q1['call']:26s} q4_raw={q4['q4_raw_fit_pass']} s_gc={q4['s_hat_gc_bp']} r2_gc={q4['r2_gc_best']}",
            flush=True,
        )

    floors_eval = {}
    for fl in [0.0, 0.003, 0.005, 0.008, 0.01, 0.02]:
        null_fp = float(np.mean([(x["pcoh_p"] <= 0.05 and x["pcoh_est"] > fl and x["onsb_ok"]) for x in raw_null_q1_q4]))
        calls_fl = {}
        fn_pos, fp_neg = [], []
        for nm, rec in arm_q1_q4.items():
            hit = bool(rec["pcoh_cmf_p"] <= 0.05 and rec["pcoh_cmf_est"] > fl and rec["onsb_ok"])
            calls_fl[nm] = hit
            if rec["class"] == "positive" and not hit:
                fn_pos.append(nm)
            if rec["class"] != "positive" and hit:
                fp_neg.append(nm)
        floors_eval[str(fl)] = {
            "null_fpr_N70k_mr6": null_fp,
            "n_pos_detected": sum(1 for nm, rec in arm_q1_q4.items() if rec["class"] == "positive" and calls_fl[nm]),
            "n_pos_total": sum(1 for rec in arm_q1_q4.values() if rec["class"] == "positive"),
            "false_negative_positives": fn_pos,
            "false_positive_nonpositives": fp_neg,
            "calls_by_arm": calls_fl,
        }
    # Matched-control compare_pair checks on PFV & UV_CPD
    cmp_pfv_real = idx.compare_pair(pfv_wt, pfv_nak, template=tmpl, mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    cmp_uv_real = idx.compare_pair(uv_cell, uv_nak, template=tmpl, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)

    out["q1_roc_and_raw_q4"] = {
        "arms": arm_q1_q4,
        "floor_sensitivity": floors_eval,
        "matched_control_pairs": {"PFV_WT_vs_Naked": cmp_pfv_real, "UV_CPD_Cell_vs_Naked": cmp_uv_real},
    }
    out["steer61d_pfv_s_hat_diagnosis"] = {
        "curves": pfv_curves,
        "compare_pair": cmp_pfv_real,
    }
    save_ckpt(out)

    # =========================================================================
    # 4. Steer 61(b,c): 50-Rep Fine Jitter Ladder & 20% SHL0 + 80% Jitter Mixture Oracle
    # =========================================================================
    print("\n=== [4] Q4 Fine Jitter Ladder & Mixture Oracle (50 reps/cell, N=40k, mr=1) ===", flush=True)
    def run_q4_oracle(sigma_bp: float, mix_coh_frac: float, n_reps: int, base_seed: int) -> dict:
        v_cnts = Counter()
        q4_raw_ok, rot_core_ok = 0, 0
        s_gc, s_inc, r2_gc, r2_inc = [], [], [], []
        for r in range(n_reps):
            cnts = rng.multinomial(40_000, dy_probs)
            ev_s = {}
            for c, k in zip(HG38_DEV_CHROMS, cnts):
                ki = min(int(k), gse29[c].size)
                if ki <= 0:
                    ev_s[c] = np.empty(0, dtype=np.int64)
                    continue
                picks = rng.choice(gse29[c], size=ki, replace=False)
                if sigma_bp > 0.0:
                    if mix_coh_frac <= 0.0:
                        picks = picks + np.round(rng.normal(0.0, sigma_bp, size=ki)).astype(np.int64)
                    else:
                        n_c = int(round(mix_coh_frac * ki))
                        if n_c < ki:
                            jit = np.round(rng.normal(0.0, sigma_bp, size=ki - n_c)).astype(np.int64)
                            picks = np.concatenate([picks[:n_c], picks[n_c:] + jit])
                ev_s[c] = np.unique(picks)
            sc = idx.scan(ev_s, template=tmpl, mask_radius=1, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=base_seed + r)
            q4 = sc["q4"]
            v_cnts[q4["q4_verdict"]] += 1
            if q4["q4_raw_fit_pass"]:
                q4_raw_ok += 1
            if sc["q1"]["call"] == "CORE_ENRICHED_ROTATIONAL":
                rot_core_ok += 1
            if q4["s_hat_gc_bp"] is not None:
                s_gc.append(float(q4["s_hat_gc_bp"]))
            if q4["s_hat_incoh_bp"] is not None:
                s_inc.append(float(q4["s_hat_incoh_bp"]))
            if q4["r2_gc_best"] is not None:
                r2_gc.append(float(q4["r2_gc_best"]))
            if q4["r2_incoh_best"] is not None:
                r2_inc.append(float(q4["r2_incoh_best"]))
        return {
            "n_reps": n_reps,
            "verdicts": dict(v_cnts),
            "identifiable_rate": float(v_cnts.get("IDENTIFIABLE_SHL", 0) / n_reps),
            "q4_raw_fit_pass_rate": float(q4_raw_ok / n_reps),
            "q1_rot_core_rate": float(rot_core_ok / n_reps),
            "s_hat_gc": q_summary(s_gc),
            "s_hat_incoh": q_summary(s_inc),
            "r2_gc_best": q_summary(r2_gc),
            "r2_incoh_best": q_summary(r2_inc),
        }

    jit_ladder = {}
    for sg in [0.0, 2.0, 5.0, 7.5, 10.0, 20.0, 30.0]:
        res_j = run_q4_oracle(sg, 0.0, 50, 40_000 + int(sg * 100))
        jit_ladder[f"sigma_{sg}"] = res_j
        print(
            f"  [Jitter sg={sg:4.1f}] id={res_j['identifiable_rate']:.2f} q4_raw={res_j['q4_raw_fit_pass_rate']:.2f} "
            f"q1_rot={res_j['q1_rot_core_rate']:.2f} s_gc={res_j['s_hat_gc'].get('mean')} s_inc={res_j['s_hat_incoh'].get('mean')}",
            flush=True,
        )

    mix_oracle = {}
    for sg in [10.0, 20.0, 30.0]:
        res_m = run_q4_oracle(sg, 0.20, 50, 50_000 + int(sg * 100))
        mix_oracle[f"mix20_shl0_plus_80_sigma_{sg}"] = res_m
        print(
            f"  [Mixture 20%+80%(sg={sg:4.1f})] id={res_m['identifiable_rate']:.2f} q4_raw={res_m['q4_raw_fit_pass_rate']:.2f} "
            f"s_gc={res_m['s_hat_gc'].get('mean')} s_inc={res_m['s_hat_incoh'].get('mean')}",
            flush=True,
        )
    out["steer61bc_jitter_and_mixture"] = {"jitter_ladder_50rep": jit_ladder, "mixture_oracle_50rep": mix_oracle}
    save_ckpt(out)

    # =========================================================================
    # 5. Steer 66(d) & 63(b): 200-Rep Unequal-Density Nulls (100k vs 15k)
    # =========================================================================
    print("\n=== [5] 200-Rep Unequal-Density Pair Nulls (100k vs 15k) ===", flush=True)
    cmp_fields = ("delta_gc_cmf_diff", "delta_incoh_cmf_diff", "p_coh_cmf_diff")
    cmp_recs = {k: [] for k in cmp_fields}
    s_gc_diffs = []
    dec_fields = ("rot_complex_diff_mag", "rot_c_diff", "incoh_q_diff", "incoh_q_comp_adj_diff", "c_gc_diff")
    dec_recs = {k: [] for k in dec_fields}
    t_pair = time.time()
    for r in range(200):
        eva = sample_uniform_rejection(win501, probs, valid_fracs, 100_000, rng)
        evb = sample_uniform_rejection(win501, probs, valid_fracs, 15_000, rng)
        cr = idx.compare_pair(eva, evb, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=60_000 + r)
        for k in cmp_fields:
            cmp_recs[k].append(cr[k])
        if cr["s_hat_gc_diff"] is not None:
            s_gc_diffs.append(cr["s_hat_gc_diff"])

        # Macro-block comparison uses block means directly; n_perm=99/99 inside decompose speeds 200x pair runs safely
        da = idx.decompose(eva, mask_radius=6, thin_bp=200, k_twins=8, n_perm=99, n_perm_spatial=99, include_macro_blocks=True, seed=70_000 + r)
        db = idx.decompose(evb, mask_radius=6, thin_bp=200, k_twins=8, n_perm=99, n_perm_spatial=99, include_macro_blocks=True, seed=80_000 + r)
        cd = corduroy.compare_decomposition_pair(da, db, n_perm=999, n_boot=200, seed=90_000 + r)
        for k in dec_fields:
            dec_recs[k].append(cd[k])
        if (r + 1) % 50 == 0:
            print(f"  Pair null rep {r+1}/200 ({time.time() - t_pair:.1f}s, VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)

    out["steer66d_63b_pair_nulls_200rep"] = {
        "n_reps": 200,
        "compare_pair": {
            **{k: summarize_scalar(v) for k, v in cmp_recs.items()},
            "s_hat_gc_diff_non_null_n": len(s_gc_diffs),
            "s_hat_gc_diff": summarize_scalar(s_gc_diffs) if s_gc_diffs else {"n": 0},
        },
        "compare_decomposition_pair": {k: summarize_scalar(v) for k, v in dec_recs.items()},
    }
    print(f"  -> compare_pair FPR@0.05: { {k: v['fpr_p05'] for k, v in out['steer66d_63b_pair_nulls_200rep']['compare_pair'].items() if isinstance(v, dict) and 'fpr_p05' in v} }", flush=True)
    print(f"  -> compare_decomp FPR@0.05: { {k: v['fpr_p05'] for k, v in out['steer66d_63b_pair_nulls_200rep']['compare_decomposition_pair'].items()} }", flush=True)

    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[Pass19-A COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
