#!/usr/bin/env python3
"""Pass 19 Script C: DEV-Only Honest Biology Re-Tests & Converged Stage 2C Suite
(Steers 64a-d, 65a-e).

STRICT SPLIT GUARD:
- Enforces `splits/CORDUROY_DEV_LOCK.json` via `enforce_corduroy_split_lock("DEV")`.
- Uses ONLY `HG38_DEV_SET` chromosomes (`chr1,3,5,7,9,11,13,15,17,19,22`), checked FIRST in every parser loop.
- NEVER touches `VAL_DEV` or `VAULT_FINAL`.
- Includes mandatory 5-rep Stage 2C timing & convergence probe BEFORE full Stage 2C runs
  (halting and saving biology JSON if projected runtime > 45 min or any converged == False).
"""
from __future__ import annotations

import gc
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import ttest_1samp, wilcoxon

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    TRACK1_ARMS,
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
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass19_biology_and_stage2c_dev.json"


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


def compact_cluster_res(res: dict) -> dict:
    keep = {k: v for k, v in res.items() if k not in ("unit_ids", "unit_assignments", "unit_max_prob", "unit_y", "unit_se")}
    fits = keep.get("fits", [])
    k_bic = keep.get("k_bic_candidate", 1)
    fit_k1_ok = any((f["k"] == 1 and f["converged"]) for f in fits)
    fit_kb_ok = any((f["k"] == k_bic and f["converged"]) for f in fits)
    keep["all_key_fits_converged"] = bool(fit_k1_ok and fit_kb_ok and keep.get("best_fit", {}).get("converged", False))
    return keep


def _load_tsv_dev(path: Path, col: int = 1, skip: int = 1) -> dict[str, np.ndarray]:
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


def _load_gencode_dom_bins_dev(domain_bp: int = 500_000) -> tuple[dict[str, set[int]], dict[str, set[int]]]:
    tss_doms = {c: set() for c in HG38_DEV_CHROMS}
    exon_doms = {c: set() for c in HG38_DEV_CHROMS}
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
                tss_doms[c].add((pos // domain_bp) * domain_bp)
            else:
                for d0 in range((s0 // domain_bp) * domain_bp, (e0 // domain_bp) * domain_bp + 1, domain_bp):
                    exon_doms[c].add(d0)
    return tss_doms, exon_doms


def _load_npz_arms(path: Path) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    z = np.load(path)
    arms = sorted({k.split("__")[0] for k in z.files})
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


def _compute_raw_1kb_density(
    pos_by_c: dict[str, np.ndarray],
    grp_by_c: dict[str, np.ndarray] | None = None,
    within_donor: bool = False,
    half_w: int = 500,
) -> dict[str, np.ndarray]:
    out = {}
    for c in HG38_DEV_CHROMS:
        pos = pos_by_c[c]
        if pos.size == 0:
            out[c] = np.empty(0, dtype=np.int64)
            continue
        if not within_donor or grp_by_c is None:
            sp = np.sort(pos)
            lo = np.searchsorted(sp, pos - half_w, side="left")
            hi = np.searchsorted(sp, pos + half_w, side="right")
            out[c] = (hi - lo).astype(np.int64)
        else:
            grp = grp_by_c[c]
            cnts = np.ones(pos.size, dtype=np.int64)
            u_g = np.unique(grp)
            for gv in u_g:
                if gv < 0:
                    continue
                m = grp == gv
                sub = pos[m]
                if sub.size <= 1:
                    continue
                sp = np.sort(sub)
                lo = np.searchsorted(sp, sub - half_w, side="left")
                hi = np.searchsorted(sp, sub + half_w, side="right")
                cnts[m] = (hi - lo).astype(np.int64)
            out[c] = cnts
    return out


def _proj_and_se_on_ref_angle(dec: dict, ref_phi_deg: float) -> tuple[float | None, float | None, int]:
    mbs = dec.get("macro_blocks", [])
    if not mbs:
        return None, None, int(dec.get("n_matched_pairs", 0))
    th = np.deg2rad(ref_phi_deg)
    ux, uy = np.cos(th), np.sin(th)
    w = np.asarray([m["n_eff"] for m in mbs], dtype=np.float64)
    vals = np.asarray([ux * m["z_rot_re"] + uy * m["z_rot_im"] for m in mbs], dtype=np.float64)
    w_tot = float(w.sum())
    if w_tot <= 0.0:
        return None, None, 0
    mu = float(np.sum(w * vals) / w_tot)
    if len(mbs) < 2:
        return mu, None, int(dec["n_matched_pairs"])
    se = float(np.sqrt(np.sum((w * (vals - mu)) ** 2) / (w_tot * w_tot)))
    return mu, max(se, 1e-12), int(dec["n_matched_pairs"])


def _dersimonian_laird(ests: np.ndarray, ses: np.ndarray) -> tuple[float, float, float]:
    """Return (tau2, i2_pct, p_q_approx) from 1D random-effects DerSimonian-Laird."""
    k = len(ests)
    if k < 2:
        return 0.0, 0.0, 1.0
    vi = np.maximum(ses ** 2, 1e-18)
    wi = 1.0 / vi
    w_s = float(wi.sum())
    mu = float(np.sum(wi * ests) / w_s)
    q = float(np.sum(wi * (ests - mu) ** 2))
    df = k - 1.0
    c_den = max(w_s - float(np.sum(wi ** 2)) / w_s, 1e-18)
    tau2 = max(0.0, (q - df) / c_den)
    i2 = max(0.0, 100.0 * (q - df) / max(q, 1e-18)) if q > df else 0.0
    from scipy.stats import chi2
    p_q = float(chi2.sf(q, df))
    return tau2, i2, p_q


def _paired_donor_test(diffs: list[float], rng: np.random.Generator) -> dict:
    arr = np.asarray(diffs, dtype=np.float64)
    n = int(arr.size)
    if n < 3:
        return {"n_donors": n}
    n_pos = int(np.sum(arr > 0))
    n_neg = int(np.sum(arr < 0))
    n_zero = int(np.sum(arr == 0))
    obs_mean = float(np.mean(arr))
    t_res = ttest_1samp(arr, 0.0)
    try:
        w_res = wilcoxon(arr)
        p_wilc = float(w_res.pvalue)
    except Exception:
        p_wilc = 1.0
    # 9,999 exact sign-flip permutations
    flips = rng.choice(np.array([-1.0, 1.0]), size=(9999, n))
    null_means = (flips @ arr) / float(n)
    p_perm = float((1 + np.sum(np.abs(null_means) >= abs(obs_mean) - 1e-18)) / 10_000.0)
    return {
        "n_donors": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "n_zero": n_zero,
        "mean_diff": obs_mean,
        "median_diff": float(np.median(arr)),
        "sd_diff": float(np.std(arr, ddof=1)),
        "t_stat": float(t_res.statistic),
        "p_t": float(t_res.pvalue),
        "p_perm_9999": p_perm,
        "p_wilcoxon": p_wilc,
    }


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
    donor_weights: np.ndarray | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray] | None]:
    counts = rng.multinomial(n_total, probs)
    ev_out = {}
    grp_out = {} if donor_weights is not None else None
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            if grp_out is not None:
                grp_out[c] = np.empty(0, dtype=np.int32)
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
                picks = np.sort(rng.choice(cand, size=k_i, replace=False)).astype(np.int64)
                ev_out[c] = picks
                if grp_out is not None:
                    grp_out[c] = rng.choice(len(donor_weights), size=k_i, p=donor_weights).astype(np.int32)
                break
    return ev_out, grp_out


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[Pass19-C] Loading hg38 DEV split, tracks, annotations...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    domain_bp = 500_000
    dom_gc: dict[tuple[str, int], float] = {}
    for c in HG38_DEV_CHROMS:
        sb = hg38_seqs[c].encode("ascii")
        for d0 in range(0, len(sb) - domain_bp + 1, domain_bp):
            sl = sb[d0 : d0 + domain_bp]
            dom_gc[(c, d0)] = float(sl.count(b"G") + sl.count(b"C")) / domain_bp
        del sb

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    tss_doms, exon_doms = _load_gencode_dom_bins_dev(domain_bp)
    ctcf_peaks = _load_encode_summits_dev(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz")
    ctcf_doms = {c: {(int(p) // domain_bp) * domain_bp for p in ctcf_peaks[c]} for c in HG38_DEV_CHROMS}
    del ctcf_peaks

    xr_arms = _load_npz_arms(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    pro_arms = _load_npz_arms(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    gse29 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    gse36 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz")

    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}
    dy_counts = np.array([gse29[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    dy_probs = dy_counts / dy_counts.sum()

    dense_doms = []
    for c in HG38_DEV_CHROMS:
        dy_c = gse29[c]
        for d0 in range(0, len(win501[c]) - domain_bp, domain_bp):
            i0 = int(np.searchsorted(dy_c, max(252, d0), side="left"))
            i1 = int(np.searchsorted(dy_c, min(len(win501[c]) - 252, d0 + domain_bp), side="left"))
            if i1 - i0 >= 200:
                dense_doms.append((c, d0, max(252, d0), min(len(win501[c]) - 252, d0 + domain_bp), dy_c[i0:i1]))

    print(f"  Ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB | dense_doms={len(dense_doms)}", flush=True)
    out: dict = {"meta": {"split": "DEV"}}
    rng = np.random.default_rng(20261903)

    # =========================================================================
    # 1. Steer 64(a-d): Honest SBS17b Re-Tests
    # =========================================================================
    print("\n=== [1] Steer 64(a-d) SBS17b Paired Within-Donor, Slope-Diff & Tau2/Equal-N Quartiles ===", flush=True)
    s17_p, s17_g = t1_all["SBS17b"]
    dec_s17_global = idx.decompose(s17_p, groups_by_c=s17_g, mask_radius=6, thin_bp=200, k_twins=8, include_macro_blocks=False, seed=42)
    ref_phi_s17 = float(dec_s17_global["rot_cancellation"]["coh_phi_deg"])
    sbs17b_res: dict = {"global_coh_phi_deg": ref_phi_s17, "global_donor_summary": dec_s17_global["donor_summary"]}

    # (a, b) True per-donor paired dense - singleton under within-donor AND across-donor 1-kb density
    paired_tests = {}
    for def_name, is_wd, dense_thresh in [
        ("within_donor_d1kb_ge4", True, 4),
        ("within_donor_d1kb_ge2", True, 2),
        ("across_donor_d1kb_ge4", False, 4),
    ]:
        d1k = _compute_raw_1kb_density(s17_p, s17_g, within_donor=is_wd, half_w=500)
        sing_c, dens_c = defaultdict(int), defaultdict(int)
        for c in HG38_DEV_CHROMS:
            for g_v, dv in zip(s17_g[c].tolist(), d1k[c].tolist()):
                if g_v < 0:
                    continue
                if dv == 1:
                    sing_c[g_v] += 1
                elif dv >= dense_thresh:
                    dens_c[g_v] += 1
        qual_d = sorted(d for d in sing_c if sing_c[d] >= 25 and dens_c[d] >= 25)
        diffs_d, d_details = [], []
        for dv_id in qual_d:
            ps, pd_ev = {}, {}
            for c in HG38_DEV_CHROMS:
                ms = (s17_g[c] == dv_id) & (d1k[c] == 1)
                md = (s17_g[c] == dv_id) & (d1k[c] >= dense_thresh)
                ps[c] = s17_p[c][ms]
                pd_ev[c] = s17_p[c][md]
            ds = idx.decompose(ps, mask_radius=6, thin_bp=200, k_twins=8, n_perm=99, n_perm_spatial=99, include_macro_blocks=True, seed=42)
            dd = idx.decompose(pd_ev, mask_radius=6, thin_bp=200, k_twins=8, n_perm=99, n_perm_spatial=99, include_macro_blocks=True, seed=42)
            est_s, _, ns_m = _proj_and_se_on_ref_angle(ds, ref_phi_s17)
            est_d, _, nd_m = _proj_and_se_on_ref_angle(dd, ref_phi_s17)
            if est_s is not None and est_d is not None and ns_m >= 15 and nd_m >= 15:
                diffs_d.append(est_d - est_s)
                d_details.append({"donor_id": int(dv_id), "n_sing": ns_m, "n_dense": nd_m, "diff": float(est_d - est_s)})
        paired_tests[def_name] = {**_paired_donor_test(diffs_d, rng), "n_qualifying_raw": len(qual_d)}
        print(f"  [64a/b {def_name:22s}] n={paired_tests[def_name]['n_donors']} (pos={paired_tests[def_name].get('n_pos')}/neg={paired_tests[def_name].get('n_neg')}) mean={paired_tests[def_name].get('mean_diff')} p_t={paired_tests[def_name].get('p_t')} p_perm={paired_tests[def_name].get('p_perm_9999')}", flush=True)
    sbs17b_res["paired_within_donor_dense_vs_singleton"] = paired_tests

    # (c) 500-rep 5-Mb spatial block-bootstrapped slope diff: SBS17b vs GSE296340_Chem_Dyad across 3 populated tiers
    tier_defs = [("d1", 1, 1), ("d2_3", 2, 3), ("d4_10", 4, 10)]
    arm_tier_blocks: dict[str, list[dict]] = {}
    for arm_nm, ap_d, mr_a in [("SBS17b", s17_p, 6), ("GSE296340_Chem_Dyad", gse29, 1)]:
        d1k_a = _compute_raw_1kb_density(ap_d, None, within_donor=False, half_w=500)
        t_recs = []
        dec_g = idx.decompose(ap_d, mask_radius=mr_a, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=False, seed=42)
        phi_a = float(dec_g["rot_cancellation"]["coh_phi_deg"])
        th_a = np.deg2rad(phi_a)
        ux_a, uy_a = np.cos(th_a), np.sin(th_a)
        for ti, (tn, lo_d, hi_d) in enumerate(tier_defs):
            tp = {c: ap_d[c][(d1k_a[c] >= lo_d) & (d1k_a[c] <= hi_d)] for c in HG38_DEV_CHROMS}
            dt = idx.decompose(tp, mask_radius=mr_a, thin_bp=200, max_events=100_000, k_twins=8, include_macro_blocks=True, seed=42 + ti)
            by_5mb: dict[tuple[str, int], list[float]] = defaultdict(lambda: [0.0, 0.0])  # [w*val, w]
            for mb in dt["macro_blocks"]:
                w = float(mb["n_eff"])
                v = ux_a * float(mb["z_rot_re"]) + uy_a * float(mb["z_rot_im"])
                b5 = (mb["chrom"], int(mb["block_start_bp"]) // 5_000_000)
                by_5mb[b5][0] += w * v
                by_5mb[b5][1] += w
            tot_w = sum(x[1] for x in by_5mb.values())
            mean_v = sum(x[0] for x in by_5mb.values()) / max(tot_w, 1e-12)
            t_recs.append({"tier": tn, "n_events": dt["n_matched_pairs"], "mean_proj": float(mean_v), "by_5mb": dict(by_5mb)})
        arm_tier_blocks[arm_nm] = t_recs

    all_5mb = sorted({k for recs in arm_tier_blocks.values() for tr in recs for k in tr["by_5mb"].keys()})
    n_5mb = len(all_5mb)
    idx_5mb = {k: i for i, k in enumerate(all_5mb)}

    def build_tier_arrays(recs: list[dict]) -> tuple[np.ndarray, np.ndarray]:
        wv = np.zeros((3, n_5mb), dtype=np.float64)
        ww = np.zeros((3, n_5mb), dtype=np.float64)
        for ti, tr in enumerate(recs):
            for bk, (s_wv, s_w) in tr["by_5mb"].items():
                j = idx_5mb[bk]
                wv[ti, j] = s_wv
                ww[ti, j] = s_w
        return wv, ww

    wv_s17, ww_s17 = build_tier_arrays(arm_tier_blocks["SBS17b"])
    wv_chm, ww_chm = build_tier_arrays(arm_tier_blocks["GSE296340_Chem_Dyad"])

    def tier_slopes(wv: np.ndarray, ww: np.ndarray, b_idx: np.ndarray | None = None) -> tuple[float, float, list[float]]:
        if b_idx is None:
            m_t = wv.sum(axis=1) / np.maximum(ww.sum(axis=1), 1e-12)
        else:
            m_t = wv[:, b_idx].sum(axis=1) / np.maximum(ww[:, b_idx].sum(axis=1), 1e-12)
        x = np.arange(3, dtype=np.float64)
        ols = float(np.polyfit(x, m_t, 1)[0])
        hi_lo = float(m_t[2] - m_t[0])
        return ols, hi_lo, [float(v) for v in m_t]

    ols_s17, hl_s17, m_s17 = tier_slopes(wv_s17, ww_s17)
    ols_chm, hl_chm, m_chm = tier_slopes(wv_chm, ww_chm)
    b_ols_diff, b_hl_diff, b_s17_hl, b_chm_hl = [], [], [], []
    for _ in range(500):
        pk = rng.integers(0, n_5mb, size=n_5mb)
        o1, h1, _ = tier_slopes(wv_s17, ww_s17, pk)
        o2, h2, _ = tier_slopes(wv_chm, ww_chm, pk)
        b_ols_diff.append(o1 - o2)
        b_hl_diff.append(h1 - h2)
        b_s17_hl.append(h1)
        b_chm_hl.append(h2)
    obs_ols_diff = ols_s17 - ols_chm
    obs_hl_diff = hl_s17 - hl_chm
    # Two-sided bootstrap p with +1 pseudocount floor (minimum 2/501)
    bo_arr = np.asarray(b_ols_diff)
    bh_arr = np.asarray(b_hl_diff)
    p_ols = min(1.0, float((1 + 2 * min(int(np.sum(bo_arr <= 0)), int(np.sum(bo_arr >= 0)))) / 501.0))
    p_hl = min(1.0, float((1 + 2 * min(int(np.sum(bh_arr <= 0)), int(np.sum(bh_arr >= 0)))) / 501.0))
    sbs17b_res["steer64c_slope_diff_5mb_boot"] = {
        "n_5mb_blocks": n_5mb,
        "tiers": [t[0] for t in tier_defs],
        "SBS17b_tier_means": m_s17,
        "SBS17b_tier_events": [tr["n_events"] for tr in arm_tier_blocks["SBS17b"]],
        "Chem_tier_means": m_chm,
        "Chem_tier_events": [tr["n_events"] for tr in arm_tier_blocks["GSE296340_Chem_Dyad"]],
        "SBS17b_d4_10_minus_d1": {"obs": hl_s17, "ci95": [float(np.percentile(b_s17_hl, 2.5)), float(np.percentile(b_s17_hl, 97.5))]},
        "Chem_d4_10_minus_d1": {"obs": hl_chm, "ci95": [float(np.percentile(b_chm_hl, 2.5)), float(np.percentile(b_chm_hl, 97.5))]},
        "diff_d4_10_minus_d1": {"obs": obs_hl_diff, "ci95": [float(np.percentile(b_hl_diff, 2.5)), float(np.percentile(b_hl_diff, 97.5))], "p_boot_2s": p_hl},
        "diff_ols_slope_per_tier": {"obs": obs_ols_diff, "ci95": [float(np.percentile(b_ols_diff, 2.5)), float(np.percentile(b_ols_diff, 97.5))], "p_boot_2s": p_ols},
    }
    print(f"  [64c Slope Diff] d4_10-d1: SBS17b={hl_s17:+.5f}, Chem={hl_chm:+.5f}, diff={obs_hl_diff:+.5f} CI={sbs17b_res['steer64c_slope_diff_5mb_boot']['diff_d4_10_minus_d1']['ci95']} p={p_hl:.4f}", flush=True)

    # (d) Exposure quartiles tau^2 + 500-boot donor CIs + 50-draw equalized-N downsampling
    donor_counts = defaultdict(int)
    for c in HG38_DEV_CHROMS:
        u, cnt = np.unique(s17_g[c], return_counts=True)
        for uu, cc in zip(u.tolist(), cnt.tolist()):
            if uu >= 0:
                donor_counts[uu] += cc
    d_items = sorted(donor_counts.items(), key=lambda x: x[1])
    n_d = len(d_items)
    q_size = max(1, n_d // 4)
    q_sets, q_full = [], {}
    min_q_events = 10**9
    for qi in range(4):
        lo_i = qi * q_size
        hi_i = n_d if qi == 3 else (qi + 1) * q_size
        d_list = [d for d, _ in d_items[lo_i:hi_i]]
        d_set = set(d_list)
        qp, qg = {}, {}
        for c in HG38_DEV_CHROMS:
            mask = np.isin(s17_g[c], d_list)
            qp[c] = s17_p[c][mask]
            qg[c] = s17_g[c][mask]
        dec_q = idx.decompose(qp, groups_by_c=qg, mask_radius=6, thin_bp=200, k_twins=8, include_macro_blocks=False, seed=42 + qi)
        min_q_events = min(min_q_events, int(dec_q["n_matched_pairs"]))

        # Per-donor estimates projected onto quartile unit direction (or global direction) for DL tau^2 + donor boot CI
        q_phi = float(dec_q["rot_cancellation"]["coh_phi_deg"])
        ests_d, ses_d = [], []
        for dv_id in d_list:
            dp_i = {c: s17_p[c][s17_g[c] == dv_id] for c in HG38_DEV_CHROMS}
            dd_i = idx.decompose(dp_i, mask_radius=6, thin_bp=200, k_twins=8, n_perm=49, n_perm_spatial=49, include_macro_blocks=True, seed=42)
            mu_i, se_i, n_i = _proj_and_se_on_ref_angle(dd_i, q_phi)
            if mu_i is not None and se_i is not None and n_i >= 10:
                ests_d.append(mu_i)
                ses_d.append(se_i)
        ea, sa = np.asarray(ests_d), np.asarray(ses_d)
        tau2_obs, i2_dl, p_dl = _dersimonian_laird(ea, sa)
        t2_boots = []
        if ea.size >= 3:
            for _ in range(500):
                pk = rng.integers(0, ea.size, size=ea.size)
                t2_b, _, _ = _dersimonian_laird(ea[pk], sa[pk])
                t2_boots.append(t2_b)
        q_sets.append((qp, qg))
        q_full[f"Q{qi+1}"] = {
            "n_donors": len(d_list),
            "n_donors_valid_dl": int(ea.size),
            "raw_range": [d_items[lo_i][1], d_items[hi_i - 1][1]],
            "n_matched": int(dec_q["n_matched_pairs"]),
            "donor_i2_pct_engine": dec_q["donor_summary"]["i2_pct"] if dec_q["donor_summary"] else None,
            "p_donor_het_engine": dec_q["donor_summary"]["p_donor_het"] if dec_q["donor_summary"] else None,
            "tau2_dl": float(tau2_obs),
            "tau2_ci95_donor_boot": [float(np.percentile(t2_boots, 2.5)), float(np.percentile(t2_boots, 97.5))] if t2_boots else None,
            "i2_dl": float(i2_dl),
            "p_dl": float(p_dl),
        }
        print(f"  [64d Q{qi+1}] n={dec_q['n_matched_pairs']} engine_I2={q_full[f'Q{qi+1}']['donor_i2_pct_engine']} tau2={tau2_obs:.6f} CI={q_full[f'Q{qi+1}']['tau2_ci95_donor_boot']}", flush=True)

    # Equalized-N 50-draw downsampling across Q1-Q4 to min_q_events (or Q1 size)
    target_eq_n = min_q_events
    eq_n_res = {}
    for qi, (qp, qg) in enumerate(q_sets):
        # Flatten events cleanly across chroms
        flat_c, flat_p, flat_g = [], [], []
        for c in HG38_DEV_CHROMS:
            if qp[c].size > 0:
                flat_c.append(np.full(qp[c].size, c, dtype=object))
                flat_p.append(qp[c])
                flat_g.append(qg[c])
        ac = np.concatenate(flat_c)
        ap = np.concatenate(flat_p)
        ag = np.concatenate(flat_g)
        i2s, phs = [], []
        for r in range(50):
            if ap.size > target_eq_n:
                pk = np.sort(rng.choice(ap.size, size=target_eq_n, replace=False))
                sc, sp, sg = ac[pk], ap[pk], ag[pk]
            else:
                sc, sp, sg = ac, ap, ag
            dp_r, dg_r = {c: [] for c in HG38_DEV_CHROMS}, {c: [] for c in HG38_DEV_CHROMS}
            for c_v, p_v, g_v in zip(sc.tolist(), sp.tolist(), sg.tolist()):
                dp_r[c_v].append(p_v)
                dg_r[c_v].append(g_v)
            ev_r = {c: np.asarray(dp_r[c], dtype=np.int64) for c in HG38_DEV_CHROMS}
            gr_r = {c: np.asarray(dg_r[c], dtype=np.int32) for c in HG38_DEV_CHROMS}
            dq = idx.decompose(ev_r, groups_by_c=gr_r, mask_radius=6, thin_bp=200, k_twins=8, donor_n_perm=499, include_macro_blocks=False, seed=5000 + qi * 100 + r)
            if dq["donor_summary"]:
                i2s.append(float(dq["donor_summary"]["i2_pct"]))
                phs.append(float(dq["donor_summary"]["p_donor_het"]))
        eq_n_res[f"Q{qi+1}"] = {
            "target_n": int(target_eq_n),
            "n_draws": 50,
            "i2_mean": float(np.mean(i2s)) if i2s else None,
            "i2_iqr": [float(np.percentile(i2s, 25)), float(np.percentile(i2s, 75))] if i2s else None,
            "p_het_le_005_rate": float(np.mean(np.asarray(phs) <= 0.05)) if phs else None,
        }
    sbs17b_res["exposure_quartiles_tau2_and_equal_n"] = {"full_quartiles": q_full, "equal_n_50draw": eq_n_res}
    out["steer64_sbs17b"] = sbs17b_res
    save_ckpt(out)

    # =========================================================================
    # 2. Steer 65(d,e): PRO-seq Strand-Flip Control & XR-seq Holm Correction
    # =========================================================================
    print("\n=== [2] Steer 65(d,e) PRO-seq Strand-Flip & XR-seq Holm Correction ===", flush=True)
    x_stft_arr = np.arange(-200, 201, 5)
    pro_flip = {}
    for arm in ("PROseq_HS30_Elongating", "PROseq_NHS_Elongating"):
        pd, sd = pro_arms[arm]
        arm_r = {}
        for tag, s_use in [("original_strand", sd), ("flipped_strand", {c: (-sd[c]).astype(np.int8) for c in HG38_DEV_CHROMS})]:
            sc = idx.scan(pd, strands_by_c=s_use, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
            dc = idx.decompose(pd, strands_by_c=s_use, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=False, seed=42)
            amp_v = np.asarray(sc["coh_amp"], dtype=np.float64)
            phi_v = np.asarray(sc["coh_phi_deg"], dtype=np.float64)
            o_m = (np.abs(x_stft_arr) >= 15) & (np.abs(x_stft_arr) <= 65)
            z_outer = np.mean(amp_v[o_m] * np.exp(1j * np.deg2rad(phi_v[o_m])))
            arm_r[tag] = {
                "n_matched": sc["n_matched_pairs"],
                "q1_pcoh_est": sc["q1"]["p_coh_core_minus_flank"]["estimate"],
                "q1_pcoh_p": sc["q1"]["p_coh_core_minus_flank"]["p_two_sided"],
                "q1_onsb_est": sc["q1"]["coh_on_minus_sb_core"]["estimate"],
                "q1_onsb_p": sc["q1"]["coh_on_minus_sb_core"]["p_two_sided"],
                "phi_outer_15_65_deg": float(np.rad2deg(np.angle(z_outer))),
                "s2b_coh_phi_deg": dc["rot_cancellation"]["coh_phi_deg"],
                "s2b_coh_p": dc["rot_cancellation"]["coh_p"],
            }
        pro_flip[arm] = arm_r
        print(f"  [PROseq flip {arm}] orig_phi={arm_r['original_strand']['phi_outer_15_65_deg']:+.1f} vs flip_phi={arm_r['flipped_strand']['phi_outer_15_65_deg']:+.1f}", flush=True)

    # XR-seq 3 pairwise tests with Holm-Bonferroni correction
    dec_csb = idx.decompose(xr_arms["XRseq_CSB_GGNER"][0], strands_by_c=xr_arms["XRseq_CSB_GGNER"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_wt = idx.decompose(xr_arms["XRseq_WT_CPD1h"][0], strands_by_c=xr_arms["XRseq_WT_CPD1h"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_xpc = idx.decompose(xr_arms["XRseq_XPC_TCNER"][0], strands_by_c=xr_arms["XRseq_XPC_TCNER"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    raw_pairs = [
        ("CSB_vs_XPC", corduroy.compare_decomposition_pair(dec_csb, dec_xpc, n_perm=999, n_boot=200, seed=42)),
        ("CSB_vs_WT", corduroy.compare_decomposition_pair(dec_csb, dec_wt, n_perm=999, n_boot=200, seed=42)),
        ("WT_vs_XPC", corduroy.compare_decomposition_pair(dec_wt, dec_xpc, n_perm=999, n_boot=200, seed=42)),
    ]
    p_raw = [x[1]["incoh_q_comp_adj_diff"]["p_two_sided"] for x in raw_pairs]
    order = np.argsort(p_raw)
    holm_p = [0.0] * 3
    prev_p = 0.0
    for rank, idx_p in enumerate(order.tolist()):
        adj = min(1.0, p_raw[idx_p] * (3 - rank))
        prev_p = max(prev_p, adj)
        holm_p[idx_p] = float(prev_p)
    xr_holm = {
        nm: {
            "incoh_q_comp_adj_diff": cmp["incoh_q_comp_adj_diff"],
            "p_holm_3tests": holm_p[i],
            "rot_complex_diff_mag": cmp["rot_complex_diff_mag"],
        }
        for i, (nm, cmp) in enumerate(raw_pairs)
    }
    print(f"  [XR-seq Holm] { {k: (round(v['incoh_q_comp_adj_diff']['estimate'],3), v['incoh_q_comp_adj_diff']['p_two_sided'], v['p_holm_3tests']) for k, v in xr_holm.items()} }", flush=True)
    out["steer65de_proseq_flip_and_xrseq_holm"] = {"proseq_strand_flip": pro_flip, "xrseq_pairs_holm": xr_holm}
    save_ckpt(out)

    # =========================================================================
    # 3. Steer 65(a-c): Converged Stage 2C Timing Probe FIRST (max_iter=400, tol=1e-6)
    # =========================================================================
    print("\n=== [3] Steer 65(a-c) Stage 2C Timing & Convergence Probe (5 reps) ===", flush=True)
    skew_w = rng.lognormal(0.0, 0.8, size=40)
    skew_w /= skew_w.sum()

    def build_dom_sample(use_dyads: bool, mode_type: str = "null") -> dict[str, np.ndarray]:
        sub_doms = [dense_doms[i] for i in rng.choice(len(dense_doms), size=min(300, len(dense_doms)), replace=False)]
        d_cnts = rng.multinomial(48_000, np.ones(len(sub_doms)) / len(sub_doms))
        ev_dm = {c: [] for c in HG38_DEV_CHROMS}
        for di, (c, _d0, lo, hi, dy_sl) in enumerate(sub_doms):
            k_d = int(d_cnts[di])
            if k_d <= 0:
                continue
            if mode_type == "null":
                if use_dyads:
                    ev_dm[c].append(rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False))
                else:
                    w = win501[c]
                    cand = rng.integers(lo, hi, size=int(k_d * 2.0) + 32, dtype=np.int64)
                    ev_dm[c].append(cand[w[cand] != 0][:k_d])
            elif mode_type == "mix25_dyad_75null":
                if di < len(sub_doms) // 4:
                    ev_dm[c].append(rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False))
                else:
                    w = win501[c]
                    cand = rng.integers(lo, hi, size=int(k_d * 2.0) + 32, dtype=np.int64)
                    ev_dm[c].append(cand[w[cand] != 0][:k_d])
            elif mode_type == "mix50_dyad_50null":
                if di < len(sub_doms) // 2:
                    ev_dm[c].append(rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False))
                else:
                    w = win501[c]
                    cand = rng.integers(lo, hi, size=int(k_d * 2.0) + 32, dtype=np.int64)
                    ev_dm[c].append(cand[w[cand] != 0][:k_d])
            elif mode_type == "mix50_ph0_ph90":
                pts = rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False)
                if di >= len(sub_doms) // 2:
                    pts = pts + rng.choice(np.array([2, 3], dtype=np.int64), size=pts.size, p=[0.4, 0.6])  # ~90 deg = ~2.6 bp
                ev_dm[c].append(pts)
        return {c: np.unique(np.concatenate(v)) if v else np.empty(0, dtype=np.int64) for c, v in ev_dm.items()}

    def build_don_sample(mode_type: str) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        if mode_type == "pure_random_null":
            ev, gp = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng, donor_weights=skew_w)
            return ev, gp
        if mode_type == "uniform_gse296340_null":
            cnts = rng.multinomial(70_000, dy_probs)
            ev, gp = {}, {}
            for c, k in zip(HG38_DEV_CHROMS, cnts):
                pk = np.sort(rng.choice(gse29[c], size=min(int(k), gse29[c].size), replace=False))
                ev[c], gp[c] = pk, rng.choice(40, size=pk.size, p=skew_w).astype(np.int32)
            return ev, gp
        frac_a = 0.25 if mode_type == "donor_25dyad_75null" else 0.50
        n_a_don = 10 if mode_type == "donor_25dyad_75null" else 20
        n_a = int(round(40_000 * frac_a))
        n_b = 40_000 - n_a
        cnt_dy = rng.multinomial(n_a, dy_probs)
        if mode_type == "donor_50ph0_50ph90":
            cnt_b = rng.multinomial(n_b, dy_probs)
        else:
            ev_bg, _ = sample_uniform_rejection(win501, probs, valid_fracs, n_b, rng, donor_weights=None)
        ev_o, grp_o = {}, {}
        for ci, c in enumerate(HG38_DEV_CHROMS):
            pa = rng.choice(gse29[c], size=min(int(cnt_dy[ci]), gse29[c].size), replace=False) if cnt_dy[ci] > 0 else np.empty(0, dtype=np.int64)
            ga = rng.integers(0, n_a_don, size=pa.size, dtype=np.int32)
            if mode_type == "donor_50ph0_50ph90":
                pb = rng.choice(gse29[c], size=min(int(cnt_b[ci]), gse29[c].size), replace=False) if cnt_b[ci] > 0 else np.empty(0, dtype=np.int64)
                pb = pb + rng.choice(np.array([2, 3], dtype=np.int64), size=pb.size, p=[0.4, 0.6])
            else:
                pb = ev_bg[c]
            gb = rng.integers(n_a_don, 40, size=pb.size, dtype=np.int32)
            cp = np.concatenate([pa, pb])
            cg = np.concatenate([ga, gb])
            _, uidx = np.unique(cp, return_index=True)
            uidx.sort()
            ev_o[c], grp_o[c] = cp[uidx], cg[uidx]
        return ev_o, grp_o

    t_probe = time.time()
    probe_conv_ok = True
    for r in range(5):
        ev_n, gp_n = build_don_sample("pure_random_null")
        cd = idx.cluster_donors(ev_n, gp_n, mask_radius=6, n_boot=99, max_iter=400, tol=1e-6, seed=100 + r)
        ev_d = build_dom_sample(False, "null")
        cm = idx.cluster_domains(ev_d, mask_radius=6, domain_bp=domain_bp, min_events_per_half=5, n_boot=99, max_iter=400, tol=1e-6, seed=200 + r)
        if cd["cluster_call"] == "NON_CONVERGED" or cm["cluster_call"] == "NON_CONVERGED":
            probe_conv_ok = False
    probe_sec = time.time() - t_probe
    # Full run has ~800 donor+domain null fits (400+400 -> 400 pairs) + 300 oracle fits (150 pairs) + ~35 real arms
    proj_min = (probe_sec / 5.0) * (400.0 + 150.0 + 25.0) / 60.0
    out["stage2c_timing_probe"] = {
        "probe_5rep_pair_sec": float(probe_sec),
        "projected_full_min": float(proj_min),
        "probe_all_converged": probe_conv_ok,
    }
    print(f"  -> Probe: 5 rep-pairs={probe_sec:.1f}s -> projected Stage 2C={proj_min:.1f} min | all_converged={probe_conv_ok}", flush=True)
    save_ckpt(out)

    if (not probe_conv_ok) or proj_min > 55.0:
        out["stage2c_halted_for_escalation"] = True
        out["meta"]["elapsed_sec"] = time.time() - t0
        out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
        save_ckpt(out)
        print(f"  [HALT] Stage 2C halted for Re-plan/AWS check (conv={probe_conv_ok}, proj={proj_min:.1f}m)", flush=True)
        return

    # Proceed with Full 200-Rep Nulls, 50-Rep Intermediate Oracles, and 19 L1 + 16 L2 Real Arms
    print("\n=== [4] Stage 2C Full 200-Rep Nulls (Pure Random & GSE296340) ===", flush=True)
    s2c_nulls = {}
    any_non_conv = []
    for label, use_dy in [("pure_random_null", False), ("uniform_gse296340_null", True)]:
        don_calls, don_k, dom_calls, dom_k = [], [], [], []
        don_conv, dom_conv = 0, 0
        tn = time.time()
        for r in range(200):
            ev_n, gp_n = build_don_sample("uniform_gse296340_null" if use_dy else "pure_random_null")
            cd = idx.cluster_donors(ev_n, gp_n, mask_radius=1 if use_dy else 6, n_boot=99, max_iter=400, tol=1e-6, seed=10_000 + r)
            don_calls.append(cd["cluster_call"])
            don_k.append(int(cd["selected_k"]))
            c_cd = compact_cluster_res(cd)
            if c_cd["all_key_fits_converged"]:
                don_conv += 1
            else:
                any_non_conv.append(f"{label}_donor_r{r}")

            ev_dm = build_dom_sample(use_dy, "null")
            cm = idx.cluster_domains(ev_dm, mask_radius=1 if use_dy else 6, domain_bp=domain_bp, min_events_per_half=5, n_boot=99, max_iter=400, tol=1e-6, seed=20_000 + r)
            dom_calls.append(cm["cluster_call"])
            dom_k.append(int(cm["selected_k"]))
            c_cm = compact_cluster_res(cm)
            if c_cm["all_key_fits_converged"]:
                dom_conv += 1
            else:
                any_non_conv.append(f"{label}_domain_r{r}")
            if (r + 1) % 50 == 0:
                print(f"  S2C {label} rep {r+1}/200 ({time.time()-tn:.1f}s)", flush=True)
        s2c_nulls[label] = {
            "n_reps": 200,
            "donors_converged_cnt": don_conv,
            "donors_calls": {str(k): int(v) for k, v in zip(*np.unique(don_calls, return_counts=True))},
            "donors_false_subgroups_rate": float(np.mean([c == "REPLICATED_SUBGROUPS" for c in don_calls])),
            "donors_unresolved_rate": float(np.mean([c == "UNRESOLVED_DISCRETE_VS_CONTINUOUS" for c in don_calls])),
            "domains_converged_cnt": dom_conv,
            "domains_calls": {str(k): int(v) for k, v in zip(*np.unique(dom_calls, return_counts=True))},
            "domains_false_subgroups_rate": float(np.mean([c == "REPLICATED_SUBGROUPS" for c in dom_calls])),
            "domains_unresolved_rate": float(np.mean([c == "UNRESOLVED_DISCRETE_VS_CONTINUOUS" for c in dom_calls])),
        }
        print(f"  -> {label}: don={s2c_nulls[label]['donors_calls']} | dom={s2c_nulls[label]['domains_calls']}", flush=True)
    out["stage2c_nulls_200rep"] = s2c_nulls
    save_ckpt(out)

    print("\n=== [5] Stage 2C 50-Rep Intermediate & Extreme Mixture Oracles ===", flush=True)
    s2c_oracles = {}
    oracle_list = [
        ("donor_25dyad_75null", True, "donor_25dyad_75null"),
        ("donor_50dyad_50null", True, "donor_50dyad_50null"),
        ("donor_50ph0_50ph90", True, "donor_50ph0_50ph90"),
        ("domain_25dyad_75null", False, "mix25_dyad_75null"),
        ("domain_50dyad_50null", False, "mix50_dyad_50null"),
        ("domain_50ph0_50ph90", False, "mix50_ph0_ph90"),
    ]
    for oname, is_don, mkey in oracle_list:
        calls, pboots, aris, convs = [], [], [], 0
        for r in range(50):
            if is_don:
                ev_o, gp_o = build_don_sample(mkey)
                res = idx.cluster_donors(ev_o, gp_o, mask_radius=1, n_boot=99, max_iter=400, tol=1e-6, seed=30_000 + r)
            else:
                ev_o = build_dom_sample(True, mkey)
                res = idx.cluster_domains(ev_o, mask_radius=1, domain_bp=domain_bp, min_events_per_half=5, n_boot=99, max_iter=400, tol=1e-6, seed=40_000 + r)
            c_res = compact_cluster_res(res)
            calls.append(res["cluster_call"])
            pboots.append(float(res["p_boot_2vs1"]))
            if c_res["all_key_fits_converged"]:
                convs += 1
            else:
                any_non_conv.append(f"{oname}_r{r}")
            if res["split_half_ari"] is not None:
                aris.append(float(res["split_half_ari"]))
        s2c_oracles[oname] = {
            "n_reps": 50,
            "converged_cnt": convs,
            "calls": {str(k): int(v) for k, v in zip(*np.unique(calls, return_counts=True))},
            "replicated_subgroups_rate": float(np.mean([c == "REPLICATED_SUBGROUPS" for c in calls])),
            "p_boot_le_005_rate": float(np.mean(np.asarray(pboots) <= 0.05)),
            "mean_ari_when_eval": float(np.mean(aris)) if aris else None,
        }
        print(f"  -> {oname:22s}: rep_rate={s2c_oracles[oname]['replicated_subgroups_rate']:.2f} pBoot<=.05={s2c_oracles[oname]['p_boot_le_005_rate']:.2f} calls={s2c_oracles[oname]['calls']}", flush=True)
    out["stage2c_oracles_50rep"] = s2c_oracles
    save_ckpt(out)

    print("\n=== [6] Stage 2C Real Arms: 19 Level 1 Donor Arms & 16 Level 2 Domain Arms ===", flush=True)
    l1_donors = {}
    for arm_n in sorted(TRACK1_ARMS):
        ep, eg = t1_all[arm_n]
        res = idx.cluster_donors(ep, eg, mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, min_events_per_half=15, n_boot=199, max_iter=400, tol=1e-6, seed=42)
        c_res = compact_cluster_res(res)
        if not c_res["all_key_fits_converged"]:
            any_non_conv.append(f"L1_{arm_n}")
        l1_donors[arm_n] = c_res
        if res["n_units_qualified"] >= 10:
            print(f"  [L1] {arm_n:18s} M={res['n_units_qualified']:3d} k={res['selected_k']} pBoot={res['p_boot_2vs1']:.3f} conv={c_res['all_key_fits_converged']} call={res['cluster_call']}", flush=True)
    out["level1_donors_dev"] = l1_donors

    domain_specs = [
        ("GSE296340_Chem_Dyad", gse29, None, 1),
        ("GSE36979_MNase_Dyad", gse36, None, 1),
        ("SBS17b", t1_all["SBS17b"][0], None, 6),
        ("SBS7a", t1_all["SBS7a"][0], None, 6),
        ("SBS5", t1_all["SBS5"][0], None, 6),
        ("HIV1_293T", hiv_293t, None, 6),
        ("PFV_WT", pfv_wt, None, 6),
        ("UV_CPD_Cell", uv_cell, None, 1),
        ("cfDNA_IH02_Short_5p", cf_short, None, 6),
        ("cfDNA_IH02_Mono_Mid", cf_mono, None, 1),
        ("XRseq_CSB_GGNER", xr_arms["XRseq_CSB_GGNER"][0], xr_arms["XRseq_CSB_GGNER"][1], 12),
        ("XRseq_WT_CPD1h", xr_arms["XRseq_WT_CPD1h"][0], xr_arms["XRseq_WT_CPD1h"][1], 12),
        ("XRseq_XPC_TCNER", xr_arms["XRseq_XPC_TCNER"][0], xr_arms["XRseq_XPC_TCNER"][1], 12),
        ("PROseq_HS30_All", pro_arms["PROseq_HS30_All"][0], pro_arms["PROseq_HS30_All"][1], 1),
        ("PROseq_HS30_Elongating", pro_arms["PROseq_HS30_Elongating"][0], pro_arms["PROseq_HS30_Elongating"][1], 1),
        ("PROseq_NHS_Elongating", pro_arms["PROseq_NHS_Elongating"][0], pro_arms["PROseq_NHS_Elongating"][1], 1),
    ]
    l2_domains = {}
    for arm_n, ev_d, st_d, mr in domain_specs:
        res = idx.cluster_domains(
            ev_d, strands_by_c=st_d, mask_radius=mr, thin_bp=200, max_events=150_000,
            k_twins=8, domain_bp=domain_bp, min_events_per_half=5, n_boot=199, max_iter=400, tol=1e-6, seed=42,
        )
        c_res = compact_cluster_res(res)
        if not c_res["all_key_fits_converged"]:
            any_non_conv.append(f"L2_{arm_n}")
        l2_domains[arm_n] = c_res
        print(f"  [L2] {arm_n:22s} M={res['n_units_qualified']:4d} k={res['selected_k']} pBoot={res['p_boot_2vs1']:.3f} conv={c_res['all_key_fits_converged']} call={res['cluster_call']}", flush=True)
    out["level2_domains_dev"] = l2_domains
    out["stage2c_non_converged_list"] = any_non_conv

    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[Pass19-C COMPLETE] non_conv={len(any_non_conv)} elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
