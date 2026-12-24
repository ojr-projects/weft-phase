"""Astra Gate G2 — Primary DEV Melanoma Intra-CC Rotational Choice Analysis & Stipulation-S1 Plot.

Strictly human DEV autosomes only (`chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`).
Reads ONLY staged DEV caches from Gate G1 (`investigations/cc_rotational_choice/cache_dev/`),
local hg38 FASTA/masks, local -1 bp HeLa interphase H4S47C DEV dyads, and local hg19
GSE119249 A375 cellular/naked CPD reference (DEV chroms only, first-line vault guard).

Outputs:
  - `results/cc_choice_dev_primary.json`
  - `results/fig_s1_cc_choice_geometry.png` (Stipulation-S1 plot for O.J.R. inspection)
"""
from __future__ import annotations

import gc
import gzip
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from dsp_cc import (
    DEV_CHROMS,
    DEV_CHROMS_SET,
    MOTIF_ACCA,
    MOTIF_GCCA,
    VAL_DEV_CHROMS_SET,
    VAULT_FINAL_CHROMS_SET,
    assert_dev_only,
    build_chrom_motif_index,
    build_covariate_design,
    build_win148_masks,
    load_fasta_encoded,
    mh_twoway_hotelling,
    project_events_with_twins,
    residualize_matrix,
    spectrum_63freq_contrast,
    total_event_phasing_63freq,
)
from weft_phase.dsp import (
    ALL_FREQS,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    wrap_deg,
)

CACHE_DIR = Path(__file__).resolve().parent / "cache_dev"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
UMAP_BED = REPO_ROOT / "data/ref/hg38_k50.umap.bed.gz"
RMSK_TXT = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
TRF_TXT = REPO_ROOT / "data/ref/hg38_simpleRepeat.txt.gz"
HELA_DYADS_DEV = REPO_ROOT / "data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
GSE119249_CELL = REPO_ROOT / "data/tracks/track4/GSE119249_CPDs_UV_cellular.bed.gz"
GSE119249_NAKED = REPO_ROOT / "data/tracks/track4/GSE119249_CPDs_UV_naked.bed.gz"

OUT_JSON = REPO_ROOT / "results/cc_choice_dev_primary.json"
OUT_FIG = REPO_ROOT / "results/fig_s1_cc_choice_geometry.png"

CHROM_TO_I = {c: i for i, c in enumerate(DEV_CHROMS)}


def _is_dev_chrom_fast(raw: str) -> str | None:
    c = raw.strip()
    if not c.startswith("chr"):
        c = "chr" + c
    if c in VAULT_FINAL_CHROMS_SET or c in VAL_DEV_CHROMS_SET or c not in DEV_CHROMS_SET:
        return None
    return c


def _compact_summary(res: dict) -> dict:
    if not res.get("ok"):
        return {"ok": False}
    keys = (
        "n_events_informative", "n_donors", "n_blocks", "kish_donors_count",
        "kish_donors_weight", "max_donor_weight_frac", "sum_w", "sigma_U",
        "delta_hat", "amp", "phi_deg", "t2_obs", "p_asymp_chi2_2df",
        "p_perm", "perm_t2_ge", "n_perm", "perm_mode", "cgm_pd_fixed_obs",
    )
    return {k: res[k] for k in keys if k in res}


def _grouped_cv_logit(
    x2_r12: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    sixmer_id: np.ndarray,
    tx_strand: np.ndarray,
    cohort: np.ndarray,
    comp12: np.ndarray,
    simple2: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 5,
    seed: int = 42,
) -> dict:
    """5-fold grouped CV comparing M1 = M0 + [Re d(f0), Im d(f0)] vs M0.

    Fits direction vector u_hat strictly inside each training fold (zero leakage).
    Reports mean out-of-fold Delta_LL per event, donor-clustered 95% bootstrap CI,
    and out-of-fold observed high-vs-low score split `dp_half_obs` (and 6.78x de-attenuated `delta_bio`).
    """
    n = y.size
    # Standardize continuous features globally? Better: standardize strictly inside each fold!
    X_cat = build_covariate_design(sixmer_id, tx_strand, np.empty((n, 0)), cohort_id=cohort)[:, 1:]
    gkf = GroupKFold(n_splits=n_splits)

    p0_oof = np.empty(n, dtype=np.float64)
    p1_oof = np.empty(n, dtype=np.float64)
    score_oof = np.empty(n, dtype=np.float64)
    u_folds: list[np.ndarray] = []

    for tr, va in gkf.split(x2_r12, y, groups=groups):
        # Donor indicators fitted strictly on training donors (unseen validation donors get 0 offset)
        d_tr, d_va = donor_id[tr], donor_id[va]
        c_mu = comp12[tr].mean(axis=0, keepdims=True)
        c_sd = np.where(comp12[tr].std(axis=0, keepdims=True) > 1e-12, comp12[tr].std(axis=0, keepdims=True), 1.0)
        s_mu = simple2[tr].mean(axis=0, keepdims=True)
        s_sd = np.where(simple2[tr].std(axis=0, keepdims=True) > 1e-12, simple2[tr].std(axis=0, keepdims=True), 1.0)
        x_mu = x2_r12[tr].mean(axis=0, keepdims=True)
        x_sd = np.where(x2_r12[tr].std(axis=0, keepdims=True) > 1e-12, x2_r12[tr].std(axis=0, keepdims=True), 1.0)

        X0_tr = np.hstack([X_cat[tr], (comp12[tr] - c_mu) / c_sd, (simple2[tr] - s_mu) / s_sd])
        X0_va = np.hstack([X_cat[va], (comp12[va] - c_mu) / c_sd, (simple2[va] - s_mu) / s_sd])
        Xr_tr = (x2_r12[tr] - x_mu) / x_sd
        Xr_va = (x2_r12[va] - x_mu) / x_sd
        xr_start = X0_tr.shape[1]
        X1_tr = np.hstack([X0_tr, Xr_tr])
        X1_va = np.hstack([X0_va, Xr_va])

        # Donor fixed effect offset (only when groups != donor_id, e.g. chrom-block CV)
        if not np.array_equal(groups, donor_id):
            u_d = np.unique(d_tr)
            d_map = {int(dv): j for j, dv in enumerate(u_d)}
            d_oh_tr = np.zeros((tr.size, u_d.size), dtype=np.float64)
            d_oh_tr[np.arange(tr.size), [d_map[int(v)] for v in d_tr]] = 1.0
            d_oh_va = np.zeros((va.size, u_d.size), dtype=np.float64)
            for idx_j, v in enumerate(d_va):
                jj = d_map.get(int(v))
                if jj is not None:
                    d_oh_va[idx_j, jj] = 1.0
            X0_tr = np.hstack([X0_tr, d_oh_tr])
            X0_va = np.hstack([X0_va, d_oh_va])
            X1_tr = np.hstack([X1_tr, d_oh_tr])
            X1_va = np.hstack([X1_va, d_oh_va])

        m0 = LogisticRegression(C=1.0, max_iter=500, solver="lbfgs")
        m1 = LogisticRegression(C=1.0, max_iter=500, solver="lbfgs")
        m0.fit(X0_tr, y[tr])
        m1.fit(X1_tr, y[tr])

        p0_oof[va] = np.clip(m0.predict_proba(X0_va)[:, 1], 1e-9, 1.0 - 1e-9)
        p1_oof[va] = np.clip(m1.predict_proba(X1_va)[:, 1], 1e-9, 1.0 - 1e-9)
        beta_x = m1.coef_[0, xr_start : xr_start + 2]
        bn = np.linalg.norm(beta_x)
        u_fold = beta_x / bn if bn > 1e-12 else np.array([1.0, 0.0])
        u_folds.append(u_fold)
        score_oof[va] = Xr_va @ u_fold

    ll0 = y * np.log(p0_oof) + (1.0 - y) * np.log(1.0 - p0_oof)
    ll1 = y * np.log(p1_oof) + (1.0 - y) * np.log(1.0 - p1_oof)
    dll = ll1 - ll0
    mean_dll = float(np.mean(dll))

    # Donor-clustered bootstrap 95% CI on mean_dll
    u_d, d_inv = np.unique(donor_id, return_inverse=True)
    n_d = u_d.size
    sum_dll_d = np.bincount(d_inv, weights=dll, minlength=n_d)
    cnt_d = np.bincount(d_inv, minlength=n_d).astype(np.float64)
    rng = np.random.default_rng(seed)
    boot_dll = np.empty(1000, dtype=np.float64)
    for b in range(1000):
        wm = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
        boot_dll[b] = float((wm @ sum_dll_d) / max(float(wm @ cnt_d), 1.0))

    hi = score_oof > 0.0
    dp_half_obs = float(np.mean(y[hi]) - np.mean(y[~hi]))
    # Bootstrap CI on dp_half_obs
    n1_hi = np.bincount(d_inv, weights=hi.astype(np.float64), minlength=n_d)
    n1_lo = cnt_d - n1_hi
    y_hi = np.bincount(d_inv, weights=(y * hi).astype(np.float64), minlength=n_d)
    y_lo = np.bincount(d_inv, weights=(y * (~hi)).astype(np.float64), minlength=n_d)
    boot_dp = np.empty(1000, dtype=np.float64)
    for b in range(1000):
        wm = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
        boot_dp[b] = float((wm @ y_hi) / max(float(wm @ n1_hi), 1.0) - (wm @ y_lo) / max(float(wm @ n1_lo), 1.0))

    return {
        "n_events": int(n),
        "n_splits": int(n_splits),
        "mean_ll0": round(float(np.mean(ll0)), 6),
        "mean_ll1": round(float(np.mean(ll1)), 6),
        "mean_delta_ll_per_event": float(mean_dll),
        "delta_ll_ci95_donor_boot": [float(np.percentile(boot_dll, 2.5)), float(np.percentile(boot_dll, 97.5))],
        "total_delta_ll": round(float(np.sum(dll)), 3),
        "dp_half_obs_pp": round(100.0 * dp_half_obs, 3),
        "dp_half_obs_ci95_pp": [round(100.0 * float(np.percentile(boot_dp, 2.5)), 3),
                                round(100.0 * float(np.percentile(boot_dp, 97.5)), 3)],
        "implied_delta_bio_6p78x_pp": round(100.0 * 6.78 * dp_half_obs, 2),
        "implied_delta_bio_ci95_pp": [round(100.0 * 6.78 * float(np.percentile(boot_dp, 2.5)), 2),
                                      round(100.0 * 6.78 * float(np.percentile(boot_dp, 97.5)), 2)],
        "fold_u_hat": [[round(float(v[0]), 3), round(float(v[1]), 3)] for v in u_folds],
    }


def _physical_a2_hela_overlay(
    chrom_i: np.ndarray,
    p0: np.ndarray,
    strand: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    motif_id: np.ndarray,
    n_perm: int = 1000,
) -> dict:
    """Physical A2 overlay on -1 bp HeLa interphase H4S47C DEV dyads across d in [-73, +73]."""
    dyads_by_c: dict[str, np.ndarray] = {}
    with gzip.open(HELA_DYADS_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline()
        by_c: dict[str, list[int]] = {c: [] for c in DEV_CHROMS}
        for line in fh:
            parts = line.split("\t")
            chrom = _is_dev_chrom_fast(parts[0])
            if chrom is None:
                continue
            by_c[chrom].append(int(parts[1]))
    for c in DEV_CHROMS:
        dyads_by_c[c] = np.sort(np.asarray(by_c[c], dtype=np.int64))

    # Match each event midpoint (p0 + 0.5) to all dyads within ±73.5 bp
    ev_hits_d_pyr: list[np.ndarray] = []
    ev_hits_d_gen: list[np.ndarray] = []
    ev_hits_y: list[np.ndarray] = []
    ev_hits_d_idx: list[np.ndarray] = []
    ev_hits_s_idx: list[np.ndarray] = []

    # Stratum key for permutation
    s_key = donor_id.astype(np.int64) * 10 + motif_id.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)

    d_grid = np.arange(-73, 74, dtype=np.int64)  # integer bins rounding d in [-73.5, +73.5)
    cnt1 = np.zeros(147, dtype=np.float64)
    cnt2 = np.zeros(147, dtype=np.float64)
    cnt1_g = np.zeros(147, dtype=np.float64)
    cnt2_g = np.zeros(147, dtype=np.float64)

    # Also build exact exposure expectation by taking uniform random offsets? Even simpler:
    # count events hitting each integer bin (relative to dyad center)!
    hit_event_flags = np.zeros(p0.size, dtype=bool)
    ev_pair_idx = []
    ev_pair_bin = []
    for ci, cname in enumerate(DEV_CHROMS):
        dy = dyads_by_c[cname]
        if dy.size == 0:
            continue
        sel = np.nonzero(chrom_i == ci)[0]
        if sel.size == 0:
            continue
        pm = p0[sel]
        sm = strand[sel]
        ym = y[sel]
        # p0 is left C/G; midpoint is p0 + 0.5. Integer floor relative to dyad:
        #   genome frame: d_gen = (p0 + 0.5) - dy  -> round to nearest half or bin p0 - dy in [-74, +73]
        #   Wait: p0 - dy in [-73, +73] matches exact 147 bins (0.5 bp offset constant!)
        lo = np.searchsorted(dy, pm - 73, side="left")
        hi = np.searchsorted(dy, pm + 74, side="right")
        for loc_i in range(sel.size):
            l_i, h_i = int(lo[loc_i]), int(hi[loc_i])
            if h_i <= l_i:
                continue
            ds_g = pm[loc_i] - dy[l_i:h_i]  # in [-73, +73]
            # Pyrimidine-strand oriented distance (on '-', flip sign around midpoint p0+0.5 => dy - (p0+1))
            ds_p = ds_g if sm[loc_i] == 0 else (dy[l_i:h_i] - (pm[loc_i] + 1))
            ok_p = (ds_p >= -73) & (ds_p <= 73)
            ok_g = (ds_g >= -73) & (ds_g <= 73)
            bp = ds_p[ok_p] + 73
            bg = ds_g[ok_g] + 73
            if ym[loc_i] == 1:
                np.add.at(cnt2, bp, 1.0)
                np.add.at(cnt2_g, bg, 1.0)
            else:
                np.add.at(cnt1, bp, 1.0)
                np.add.at(cnt1_g, bg, 1.0)
            # Store compact pair list for exact 1,000-perm 10.3 bp harmonic test
            if bp.size:
                hit_event_flags[sel[loc_i]] = True
                ev_pair_idx.append(np.full(bp.size, sel[loc_i], dtype=np.int32))
                ev_pair_bin.append(bp.astype(np.int16))

    tot_p = cnt1 + cnt2
    tot_g = cnt1_g + cnt2_g
    p2_pyr = np.where(tot_p > 0, cnt2 / np.maximum(tot_p, 1.0), np.nan)
    # 10.3 bp Fourier projection of total RCCA density (normalized to mean 1.0) and of p2_pyr (centered)
    # Bin coordinate d_coord for p0 - dy is offset by +0.5 bp to hit exact midpoint (p0+0.5) - dy!
    d_coord = d_grid.astype(np.float64) + 0.5
    basis = np.exp(-2j * np.pi * F0 * d_coord)
    # Total RCCA phasing around HeLa dyads (genome-symmetric and pyr-oriented)
    r_tot_g = tot_g / max(float(np.mean(tot_g)), 1.0)
    r_1_p = cnt1 / max(float(np.mean(cnt1)), 1.0)
    r_2_p = cnt2 / max(float(np.mean(cnt2)), 1.0)
    r_tot_p = tot_p / max(float(np.mean(tot_p)), 1.0)

    def _f0_amp_phi(curve: np.ndarray) -> tuple[float, float]:
        c = curve - np.mean(curve)
        z = (2.0 / curve.size) * np.dot(c, basis)  # cosine amplitude!
        return float(abs(z)), wrap_deg(float(np.degrees(np.arctan2(z.imag, z.real))))

    tot_amp_p, tot_phi_p = _f0_amp_phi(r_tot_p)
    tot_amp_g, tot_phi_g = _f0_amp_phi(r_tot_g)
    r1_amp, r1_phi = _f0_amp_phi(r_1_p)
    r2_amp, r2_phi = _f0_amp_phi(r_2_p)

    # Direct event-level score test of 10.3 bp cosine/sine of d_pyr against Y within (donor, motif)!
    all_ei = np.concatenate(ev_pair_idx)
    all_bi = np.concatenate(ev_pair_bin)
    # Mean harmonic weight at each bin for exact event-level aggregation
    d_cos = np.cos(2.0 * np.pi * F0 * d_coord[all_bi])
    d_sin = np.sin(2.0 * np.pi * F0 * d_coord[all_bi])
    hit_idx = np.nonzero(hit_event_flags)[0]
    ev_cos = np.bincount(all_ei, weights=d_cos, minlength=p0.size)[hit_idx]
    ev_sin = np.bincount(all_ei, weights=d_sin, minlength=p0.size)[hit_idx]
    ev_cnt = np.bincount(all_ei, minlength=p0.size)[hit_idx].astype(np.float64)
    x_a2 = np.column_stack([ev_cos / ev_cnt, -ev_sin / ev_cnt])  # matches exp(-i*2pi*f0*d) = cos - i*sin!
    b_hit = np.zeros(hit_idx.size, dtype=np.int64)
    b_hit[:] = chrom_i[hit_idx].astype(np.int64) * 1_000_000 + (p0[hit_idx] // 10_000)

    a2_test = mh_twoway_hotelling(
        x_a2, y[hit_idx], donor_id[hit_idx], motif_id[hit_idx], b_hit,
        n_perm=n_perm, perm_mode="within_stratum", seed=99,
    )
    # Direct physical peak-to-trough swing delta_bio_A2 = 2 * amplitude of p2(d) cosine fit!
    p2_centered = np.where(np.isfinite(p2_pyr), p2_pyr - float(np.nanmean(p2_pyr)), 0.0)
    p2_cos_amp, p2_cos_phi = _f0_amp_phi(p2_centered)
    # Peak-to-trough in percentage points = 2 * p2_cos_amp * 100
    # Also compute exact 63-freq R_nb on p2_centered and on r_tot_p!
    pwr_p2 = np.array([abs(np.dot(p2_centered, np.exp(-2j * np.pi * f * d_coord))) ** 2 for f in ALL_FREQS])
    rnb_p2, dnb_p2 = narrowband_metrics(pwr_p2[:N_ON], pwr_p2[N_ON:])
    pwr_tot = np.array([abs(np.dot(r_tot_p - 1.0, np.exp(-2j * np.pi * f * d_coord))) ** 2 for f in ALL_FREQS])
    rnb_tot, dnb_tot = narrowband_metrics(pwr_tot[:N_ON], pwr_tot[N_ON:])

    return {
        "n_dyads_dev": int(sum(v.size for v in dyads_by_c.values())),
        "n_events_hitting_dyad_pm73": int(hit_idx.size),
        "n_event_dyad_pairs": int(all_ei.size),
        "r_total_pyr_amp": round(tot_amp_p, 4),
        "r_total_pyr_phi_deg": round(tot_phi_p, 2),
        "r_total_pyr_rnb": round(float(rnb_tot), 3),
        "r_total_genome_amp": round(tot_amp_g, 4),
        "r_total_genome_phi_deg": round(tot_phi_g, 2),
        "r_1stC_pyr_amp": round(r1_amp, 4),
        "r_1stC_pyr_phi_deg": round(r1_phi, 2),
        "r_2ndC_pyr_amp": round(r2_amp, 4),
        "r_2ndC_pyr_phi_deg": round(r2_phi, 2),
        "p2_cosine_amp_pp": round(100.0 * p2_cos_amp, 3),
        "p2_peak_to_trough_delta_bio_pp": round(200.0 * p2_cos_amp, 3),
        "p2_cosine_phi_deg": round(p2_cos_phi, 2),
        "p2_rnb": round(float(rnb_p2), 3),
        "a2_mh_twoway_test": _compact_summary(a2_test),
        # Compact profile arrays for Stipulation-S1 figure
        "d_coords": [float(x) for x in d_coord],
        "r_1stC_pyr": [round(float(x), 4) for x in r_1_p],
        "r_2ndC_pyr": [round(float(x), 4) for x in r_2_p],
        "r_tot_pyr": [round(float(x), 4) for x in r_tot_p],
        "p2_pyr": [round(float(x), 5) if np.isfinite(x) else None for x in p2_pyr],
        "tot_cnt_pyr": [int(x) for x in tot_p],
    }


def _gse119249_rcca_reference(max_per_arm: int = 30000) -> dict:
    """Fast map-free A1 reference phasing of GSE119249 cellular & naked RCCA CPDs on hg19 DEV chroms.

    Strictly DEV odd autosomes only; uses raw-masked 148-bp valid A/C/G/T windows with ±[200,1500] 4-mer twins.
    """
    hg19 = load_fasta_encoded(HG19_FA, DEV_CHROMS_SET)
    # Valid A/C/G/T 148-bp windows on hg19 DEV
    w_ok = {}
    for c, arr in hg19.items():
        bm = (arr < 4)
        cs = np.concatenate([[0], np.cumsum(bm, dtype=np.int32)])
        w = np.zeros(arr.size, dtype=bool)
        if arr.size > 160:
            pi = np.arange(80, arr.size - 80, dtype=np.int64)
            w[pi] = (cs[pi + 75] - cs[pi - 73]) == 148
        w_ok[c] = w
    motif_idx = {c: build_chrom_motif_index(hg19[c], w_ok[c]) for c in DEV_CHROMS}
    del w_ok
    gc.collect()

    out = {}
    rng = np.random.default_rng(77)
    for label, path in (("cellular", GSE119249_CELL), ("naked", GSE119249_NAKED)):
        # Per-chromosome balanced reservoir sampling across ALL 11 DEV autosomes (no chr1 bias!)
        per_chrom_cap = max(500, max_per_arm // len(DEV_CHROMS))
        c_list, p_list, s_list, m_list = [], [], [], []
        n_seen_by_c: dict[str, int] = {c: 0 for c in DEV_CHROMS}
        res_by_c: dict[str, list[tuple[int, int, int]]] = {c: [] for c in DEV_CHROMS}
        with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 6:
                    continue
                chrom = _is_dev_chrom_fast(parts[0])
                if chrom is None:
                    continue
                st = int(parts[1])
                en = int(parts[2])
                if en - st != 2 or st < 80 or st >= hg19[chrom].size - 80:
                    continue
                sb = hg19[chrom]
                strd = parts[5].strip()
                c4 = sb[st - 1 : st + 3]
                if strd == "+" and c4[1] == 1 and c4[2] == 1 and c4[3] == 0 and c4[0] in (0, 2):
                    m_id = MOTIF_ACCA if c4[0] == 0 else MOTIF_GCCA
                    si = 0
                elif strd == "-" and c4[1] == 2 and c4[2] == 2 and c4[0] == 3 and c4[3] in (3, 1):
                    m_id = MOTIF_ACCA if c4[3] == 3 else MOTIF_GCCA
                    si = 1
                else:
                    continue
                n_seen_by_c[chrom] += 1
                k_seen = n_seen_by_c[chrom]
                bucket = res_by_c[chrom]
                if len(bucket) < per_chrom_cap:
                    bucket.append((st, si, m_id))
                else:
                    j = int(rng.integers(0, k_seen))
                    if j < per_chrom_cap:
                        bucket[j] = (st, si, m_id)
        n_seen = sum(n_seen_by_c.values())
        for cname in DEV_CHROMS:
            ci = CHROM_TO_I[cname]
            for st, si, m_id in res_by_c[cname]:
                c_list.append(ci)
                p_list.append(st)
                s_list.append(si)
                m_list.append(m_id)
        ca = np.array(c_list, dtype=np.int32)
        pa = np.array(p_list, dtype=np.int64)
        sa = np.array(s_list, dtype=np.uint8)
        ma = np.array(m_list, dtype=np.uint8)
        pr = project_events_with_twins(
            hg19, motif_idx, ca, list(DEV_CHROMS), pa, sa, ma,
            mask_radius=6, k_twins=8, d_min=200, d_max=1500, seed=55,
        )
        kp = pr["kept"]
        # Use 10kb macro-blocks as donor proxy for Rademacher check
        mb = ca[kp].astype(np.int64) * 1_000_000 + (pa[kp] // 10_000)
        tot = total_event_phasing_63freq(pr["d_r12"][kp], mb)
        out[label] = {
            "n_rcca_seen_cap": int(n_seen),
            "n_projected": int(np.sum(kp)),
            "amp_f0": tot["amp_f0"],
            "phi_f0_deg": tot["phi_f0_deg"],
            "r_nb": tot["r_nb"],
            "p_rademacher_f0": tot["p_rademacher_f0"],
            "mean_f0_re": round(float(tot["mean_real_63"][F0_IDX]), 5),
            "mean_f0_im": round(float(tot["mean_imag_63"][F0_IDX]), 5),
        }
    del hg19, motif_idx
    gc.collect()
    return out


def _make_stipulation_s1_plot(res: dict) -> None:
    """Committed-script Stipulation-S1 figure (`results/fig_s1_cc_choice_geometry.png`)."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6), constrained_layout=True)

    # Panel (a): 63-frequency spectrum — 2nd-C vs 1st-C contrast alongside total RCCA UV phasing
    ax = axes[0, 0]
    spec = res["spectrum_63freq_raw"]
    tot_spec = res["positive_control_total_rcca"]
    periods = 1.0 / np.array(spec["freqs_inv_bp"])
    order = np.argsort(periods)
    per_s = periods[order]
    p_choice = np.array(spec["power_63"])[order]
    p_tot = np.array(tot_spec["power_63"])[order]
    p_choice_n = p_choice / max(float(np.mean(p_choice)), 1e-12)
    p_tot_n = p_tot / max(float(np.mean(p_tot)), 1e-12)

    ax.axvspan(10.0, 10.6, color="#d9e8f5", alpha=0.8, label="ON band [10.0–10.6 bp]")
    ax.plot(per_s, p_choice_n, "o-", color="#b2182b", lw=1.8, ms=3.5,
            label=f"2nd-C − 1st-C choice ($R_{{nb}}$={spec['r_nb']:.2f}, 95% CI {spec['r_nb_ci95'][0]:.2f}–{spec['r_nb_ci95'][1]:.2f})")
    ax.plot(per_s, p_tot_n, "s--", color="#2166ac", lw=1.3, ms=2.6, alpha=0.85,
            label=f"Total RCCA UV pos-ctrl ($R_{{nb}}$={tot_spec['r_nb']:.1f})")
    ax.axvline(10.3, color="#444444", ls=":", lw=1.0)
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Normalised power (|·|² / mean)")
    ax.set_title("a. 63-frequency narrowband spectrum (DEV RCCA, M=6 bp)")
    ax.legend(frameon=False, fontsize=8, loc="upper right")

    # Panel (b): Complex-plane vector diagram at f0 = 1/10.3 bp^-1
    ax = axes[0, 1]
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    ax.axvline(0, color="#bbbbbb", lw=0.8)
    prim = res["primary_2df_raw"]
    res_cov = res["primary_2df_resid"]
    dx, dy = prim["delta_hat"]
    sum_w = prim["sum_w"]
    cov_d = np.array(prim["sigma_U"]) / (sum_w ** 2)
    vals, vecs = np.linalg.eigh(cov_d)
    ang = np.degrees(np.arctan2(vecs[1, 1], vecs[0, 1]))
    # 95% 2-df ellipse: chi2(2, 0.95) = 5.991
    w_ell = 2.0 * np.sqrt(5.991 * max(vals[1], 0.0))
    h_ell = 2.0 * np.sqrt(5.991 * max(vals[0], 0.0))
    ell = Ellipse((dx, dy), w_ell, h_ell, angle=ang, facecolor="#b2182b", alpha=0.14, edgecolor="#b2182b", lw=1.4)
    ax.add_patch(ell)
    ax.plot([0, dx], [0, dy], color="#b2182b", lw=2.2)
    ax.scatter([dx], [dy], color="#b2182b", s=55, zorder=5,
               label=f"Primary raw (p={prim['p_perm']:.4f}, φ={prim['phi_deg']:.1f}°)")

    # Overlay key strata + GSE119249 direction (scaled for visual reference)
    markers = [
        ("Resid", res_cov, "#d6604d", "^"),
        ("ACCA", res["sensitivity"]["ACCA_solo"], "#1b7837", "o"),
        ("GCCA", res["sensitivity"]["GCCA_solo"], "#762a83", "s"),
        ("PCAWG", res["sensitivity"]["PCAWG_only"], "#053061", "D"),
        ("non-PCAWG", res["sensitivity"]["nonPCAWG_only"], "#4393c3", "v"),
        ("Tandem CC→TT", res["pcawg_tandem_diagnostic"]["test_2df"], "#e08214", "P"),
    ]
    pts_x, pts_y = [0.0, dx], [0.0, dy]
    for lbl, d_obj, col, mk in markers:
        if not d_obj or not d_obj.get("delta_hat"):
            continue
        mx, my = d_obj["delta_hat"]
        pts_x.append(mx)
        pts_y.append(my)
        ax.scatter([mx], [my], color=col, marker=mk, s=42, zorder=4, label=f"{lbl} (p={d_obj['p_perm']:.3g})")
    # Equal aspect with comfortable margin enclosing both points and 95% CGM ellipse
    ell_rad = np.sqrt(5.991 * max(float(np.max(vals)), 0.0))
    lim = max(0.06, 1.25 * max(max(abs(v) for v in pts_x), max(abs(v) for v in pts_y), max(abs(dx), abs(dy)) + ell_rad))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Re Δ̂(f₀)   [0° OUT / ±180° IN]")
    ax.set_ylabel("Im Δ̂(f₀)   [±90° quarter-turn slope]")
    ax.set_title("b. Complex-plane contrast at f₀ = 1/10.3 bp⁻¹ (95% CGM ellipse)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0.0, 1.0))

    # Panel (c): Physical A2 HeLa interphase H4S47C dyad overlay (d in [-73, +73] bp)
    ax = axes[1, 0]
    a2 = res["physical_a2_hela_overlay"]
    dc = np.array(a2["d_coords"])
    p2 = np.array([np.nan if v is None else v for v in a2["p2_pyr"]], dtype=np.float64)
    tot_n = np.array(a2["tot_cnt_pyr"], dtype=np.float64)
    se_p2 = np.sqrt(np.clip(p2 * (1.0 - p2), 0.0, 0.25) / np.maximum(tot_n, 1.0))
    ax.fill_between(dc, 100.0 * (p2 - 1.96 * se_p2), 100.0 * (p2 + 1.96 * se_p2),
                    color="#b2182b", alpha=0.14, label="95% binomial band")
    ax.plot(dc, 100.0 * p2, color="#b2182b", lw=1.0, alpha=0.75, label="Observed 2nd-C share")
    # Overlaid 10.3 bp cosine fit
    p2_mean = float(np.nanmean(p2))
    fit = 100.0 * (p2_mean + (a2["p2_cosine_amp_pp"] / 100.0) * np.cos(2.0 * np.pi * F0 * dc + np.radians(a2["p2_cosine_phi_deg"])))
    ax.plot(dc, fit, color="#67001f", lw=2.0,
            label=f"10.3 bp fit (δ_bio={a2['p2_peak_to_trough_delta_bio_pp']:.1f} pp, R_nb={a2['p2_rnb']:.2f})")
    ax.axhline(100.0 * p2_mean, color="#666666", ls=":", lw=0.9)
    # Inset/twin axis showing total RCCA phasing relative to HeLa dyad!
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(dc, a2["r_tot_pyr"], color="#2166ac", lw=1.0, alpha=0.55, label=f"Total RCCA norm. (R_nb={a2['r_total_pyr_rnb']:.1f})")
    ax2.set_ylabel("Total RCCA rel. density", color="#2166ac", fontsize=8)
    ax2.tick_params(axis="y", labelcolor="#2166ac", labelsize=8)
    ax.set_xlabel("Pyrimidine-strand offset from HeLa H4S47C dyad (bp)")
    ax.set_ylabel("2nd-C share (%)", color="#b2182b")
    ax.set_title(f"c. Physical A2 HeLa dyad overlay (A2 p_perm={a2['a2_mh_twoway_test']['p_perm']:.4f})")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.2, loc="upper right")

    # Panel (d): Sensitivity forest of |Δ̂(f₀)| amplitude & reference phases
    ax = axes[1, 1]
    sens = res["sensitivity"]
    rows = [
        ("Primary (raw, M=6)", res["primary_2df_raw"]),
        ("Covariate-resid (M=6)", res["primary_2df_resid"]),
        ("WW-SS channel (M=6)", res["ww_ss_2df_raw"]),
        ("M = 10 bp", sens["M_10bp"]),
        ("M = 15 bp", sens["M_15bp"]),
        ("ACCA solo", sens["ACCA_solo"]),
        ("GCCA solo", sens["GCCA_solo"]),
        ("+ strand", sens["plus_strand"]),
        ("− strand", sens["minus_strand"]),
        ("Same-strand twins", sens["same_strand_twins"]),
        ("Donor cap 5%", sens["donor_cap_5pct"]),
        ("PCAWG only", sens["PCAWG_only"]),
        ("non-PCAWG only", sens["nonPCAWG_only"]),
        ("non-CDS only", sens["non_CDS"]),
        ("CDS only", sens["CDS_only"]),
        ("TS (TC-NER)", sens["tx_TS"]),
        ("NTS", sens["tx_NTS"]),
        ("Intergenic", sens["tx_intergenic"]),
        ("PCAWG CC→TT DNP", res["pcawg_tandem_diagnostic"]["test_2df"]),
    ]
    labels, amps, se_r, cols = [], [], [], []
    for lbl, obj in rows:
        if not obj or not obj.get("ok", True) or "amp" not in obj:
            continue
        labels.append(f"{lbl} (p={obj['p_perm']:.3g}, φ={obj['phi_deg']:.0f}°)")
        amps.append(obj["amp"])
        # Use T^2 relation: SE_rad ≈ amp / sqrt(t2)
        t2 = max(obj["t2_obs"], 1e-6)
        se_r.append(obj["amp"] / np.sqrt(t2))
        cols.append("#b2182b" if (obj["p_perm"] is not None and obj["p_perm"] <= 0.05) else "#777777")

    y_pos = np.arange(len(labels))[::-1]
    ax.barh(y_pos, amps, color=cols, alpha=0.82, height=0.68)
    ax.errorbar(amps, y_pos, xerr=[1.96 * s for s in se_r], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.2)
    ax.set_xlabel("Contrast amplitude |Δ̂(f₀)| (±1.96 radial SE)")
    gref = res["gse119249_hg19_reference"]
    ax.set_title(
        f"d. Sensitivity battery (GSE119249 RCCA: cell φ={gref['cellular']['phi_f0_deg']:.0f}°, "
        f"naked φ={gref['naked']['phi_f0_deg']:.0f}°)"
    )

    fig.suptitle(
        f"Stipulation-S1 — Astra Gate G2 DEV Intra-CC Rotational Choice "
        f"(N={res['cohort']['n_matched']:,}, {res['cohort']['n_donors']} donors | "
        f"A1 p={prim['p_perm']:.4f}, R_nb={spec['r_nb']:.2f}, "
        f"δ_bio={res['cv_grouped_by_donor']['implied_delta_bio_6p78x_pp']:.1f} pp [6.78×] / "
        f"{a2['p2_peak_to_trough_delta_bio_pp']:.1f} pp [A2])",
        fontsize=9.2, fontweight="bold",
    )
    fig.savefig(OUT_FIG, dpi=180, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    print("[G2] Loading staged DEV caches...", flush=True)
    r = np.load(CACHE_DIR / "rcca_dev.npz", allow_pickle=True)
    pt = np.load(CACHE_DIR / "pcawg_tandem_dev.npz", allow_pickle=True)

    kept = r["kept_m6"]
    chrom_i = r["chrom_i"][kept]
    p0 = r["p0"][kept]
    strand = r["strand"][kept]
    motif = r["motif"][kept]
    y = r["y"][kept]
    donor_id = r["donor_id"][kept]
    cohort = r["cohort"][kept]
    is_cds = r["is_cds"][kept]
    tx_strand = r["tx_strand"][kept]
    sixmer_id = r["sixmer_id"][kept]
    block_id = r["block_id"][kept]
    comp12 = r["comp12"][kept]
    simple2 = r["simple2"][kept]
    d_r12_m6 = r["d_r12_m6"][kept]
    d_ww_m6 = r["d_ww_m6"][kept]

    x2_raw = np.column_stack([d_r12_m6[:, F0_IDX].real, d_r12_m6[:, F0_IDX].imag])
    x2_ww = np.column_stack([d_ww_m6[:, F0_IDX].real, d_ww_m6[:, F0_IDX].imag])

    # Outcome-blind covariate residualization (oriented 6-mer, tx_strand, cohort, 12-feature cubic comp)
    X_cov = build_covariate_design(sixmer_id, tx_strand, comp12, cohort_id=cohort)
    x2_res = residualize_matrix(x2_raw, X_cov)
    d_r12_res_r = residualize_matrix(d_r12_m6.real, X_cov)
    d_r12_res_i = residualize_matrix(d_r12_m6.imag, X_cov)
    d_r12_res = d_r12_res_r + 1j * d_r12_res_i

    print("[G2] 1. Positive-control total RCCA phasing (M=6 bp)...", flush=True)
    pos_ctrl = total_event_phasing_63freq(d_r12_m6, donor_id)
    pos_ctrl_acca = total_event_phasing_63freq(d_r12_m6[motif == MOTIF_ACCA], donor_id[motif == MOTIF_ACCA])
    pos_ctrl_gcca = total_event_phasing_63freq(d_r12_m6[motif == MOTIF_GCCA], donor_id[motif == MOTIF_GCCA])
    pos_ctrl_ww = total_event_phasing_63freq(d_ww_m6, donor_id)
    print(f"     Total RCCA: amp={pos_ctrl['amp_f0']}, phi={pos_ctrl['phi_f0_deg']} deg, R_nb={pos_ctrl['r_nb']}", flush=True)

    print("[G2] 2. Primary 2-df two-way clustered tests (1,000 perms)...", flush=True)
    prim_raw = mh_twoway_hotelling(x2_raw, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=42)
    prim_blk = mh_twoway_hotelling(x2_raw, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_donor_motif_block", seed=43)
    prim_res = mh_twoway_hotelling(x2_res, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=44)
    prim_ww = mh_twoway_hotelling(x2_ww, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=45)
    print(f"     Primary raw:   amp={prim_raw['amp']}, phi={prim_raw['phi_deg']} deg, t2={prim_raw['t2_obs']}, p_perm={prim_raw['p_perm']}", flush=True)
    print(f"     Primary resid: amp={prim_res['amp']}, phi={prim_res['phi_deg']} deg, t2={prim_res['t2_obs']}, p_perm={prim_res['p_perm']}", flush=True)
    print(f"     Block-flip:    p_perm={prim_blk['p_perm']} | WW-SS: amp={prim_ww['amp']}, phi={prim_ww['phi_deg']} deg, p_perm={prim_ww['p_perm']}", flush=True)

    print("[G2] 3. 63-freq narrowband selectivity spectra (500 donor bootstraps)...", flush=True)
    spec_raw = spectrum_63freq_contrast(d_r12_m6, y, donor_id, motif, n_boot=500, seed=42)
    spec_res = spectrum_63freq_contrast(d_r12_res, y, donor_id, motif, n_boot=500, seed=43)
    print(f"     R_nb (raw): {spec_raw['r_nb']} CI95={spec_raw['r_nb_ci95']} | R_nb (resid): {spec_res['r_nb']} CI95={spec_res['r_nb_ci95']}", flush=True)

    print("[G2] 4. Sensitivity battery (incl. M=10, M=15, same-strand twins)...", flush=True)
    hg38_seqs = load_fasta_encoded(HG38_FA, DEV_CHROMS_SET)
    win148_ok = build_win148_masks(hg38_seqs, UMAP_BED, RMSK_TXT, TRF_TXT)
    motif_idx = {c: build_chrom_motif_index(hg38_seqs[c], win148_ok[c]) for c in DEV_CHROMS}
    del win148_ok
    gc.collect()

    pr_m10 = project_events_with_twins(hg38_seqs, motif_idx, chrom_i, list(DEV_CHROMS), p0, strand, motif, mask_radius=10, seed=42)
    pr_m15 = project_events_with_twins(hg38_seqs, motif_idx, chrom_i, list(DEV_CHROMS), p0, strand, motif, mask_radius=15, seed=42)
    pr_ss = project_events_with_twins(hg38_seqs, motif_idx, chrom_i, list(DEV_CHROMS), p0, strand, motif, mask_radius=6, same_strand_only=True, seed=42)

    # PCAWG tandem CC->TT diagnostic
    pt_pr = project_events_with_twins(
        hg38_seqs, motif_idx, pt["chrom_i"], list(DEV_CHROMS),
        pt["p0"], pt["strand"], pt["motif"], mask_radius=6, seed=42,
    )
    del hg38_seqs, motif_idx
    gc.collect()

    def _run_sub(name: str, mask: np.ndarray, x_mat=x2_raw, cap=None) -> dict:
        if int(np.sum(mask)) < 50:
            return {"ok": False, "n": int(np.sum(mask))}
        res = mh_twoway_hotelling(
            x_mat[mask], y[mask], donor_id[mask], motif[mask], block_id[mask],
            donor_weight_cap=cap, n_perm=1000, perm_mode="within_stratum", seed=101,
        )
        return _compact_summary(res)

    k10, k15, kss = pr_m10["kept"], pr_m15["kept"], pr_ss["kept"]
    x2_m10 = np.column_stack([pr_m10["d_r12"][:, F0_IDX].real, pr_m10["d_r12"][:, F0_IDX].imag])
    x2_m15 = np.column_stack([pr_m15["d_r12"][:, F0_IDX].real, pr_m15["d_r12"][:, F0_IDX].imag])
    x2_ss = np.column_stack([pr_ss["d_r12"][:, F0_IDX].real, pr_ss["d_r12"][:, F0_IDX].imag])

    sens = {
        "M_10bp": _run_sub("M_10bp", k10, x_mat=x2_m10),
        "M_15bp": _run_sub("M_15bp", k15, x_mat=x2_m15),
        "same_strand_twins": _run_sub("same_strand_twins", kss, x_mat=x2_ss),
        "ACCA_solo": _run_sub("ACCA_solo", motif == MOTIF_ACCA),
        "GCCA_solo": _run_sub("GCCA_solo", motif == MOTIF_GCCA),
        "plus_strand": _run_sub("plus_strand", strand == 0),
        "minus_strand": _run_sub("minus_strand", strand == 1),
        "donor_cap_5pct": _run_sub("donor_cap_5pct", np.ones(y.size, dtype=bool), cap=0.05),
        "PCAWG_only": _run_sub("PCAWG_only", cohort == 0),
        "nonPCAWG_only": _run_sub("nonPCAWG_only", cohort == 1),
        "non_CDS": _run_sub("non_CDS", is_cds == 0),
        "CDS_only": _run_sub("CDS_only", is_cds == 1),
        "tx_TS": _run_sub("tx_TS", tx_strand == 2),
        "tx_NTS": _run_sub("tx_NTS", tx_strand == 1),
        "tx_intergenic": _run_sub("tx_intergenic", tx_strand == 0),
    }

    # Leave-one-donor-out summary (fast analytic t2 across all 168 donors)
    lodo_amps, lodo_t2s = [], []
    for d_drop in np.unique(donor_id):
        mk = donor_id != d_drop
        rr = mh_twoway_hotelling(x2_raw[mk], y[mk], donor_id[mk], motif[mk], block_id[mk], n_perm=0)
        lodo_amps.append(rr["amp"])
        lodo_t2s.append(rr["t2_obs"])
    lodo = {
        "n_donors": int(len(lodo_amps)),
        "amp_min": round(float(min(lodo_amps)), 5),
        "amp_max": round(float(max(lodo_amps)), 5),
        "t2_min": round(float(min(lodo_t2s)), 3),
        "t2_max": round(float(max(lodo_t2s)), 3),
    }

    # PCAWG tandem CC->TT diagnostic
    pkp = pt_pr["kept"]
    px2 = np.column_stack([pt_pr["d_r12"][pkp, F0_IDX].real, pt_pr["d_r12"][pkp, F0_IDX].imag])
    pt_test = mh_twoway_hotelling(px2, pt["is_tandem"][pkp], pt["donor_id"][pkp], pt["motif"][pkp], pt["block_id"][pkp], n_perm=1000, seed=202)
    pt_spec = spectrum_63freq_contrast(pt_pr["d_r12"][pkp], pt["is_tandem"][pkp], pt["donor_id"][pkp], pt["motif"][pkp], n_boot=300, seed=202)
    tandem_diag = {
        "n_total": int(np.sum(pkp)),
        "n_dnp_cctt": int(np.sum(pt["is_tandem"][pkp])),
        "tandem_share": round(float(np.mean(pt["is_tandem"][pkp])), 4),
        "test_2df": _compact_summary(pt_test),
        "r_nb": pt_spec["r_nb"],
        "r_nb_ci95": pt_spec["r_nb_ci95"],
    }

    print("[G2] 5. Grouped 5-fold CV conditional logistic (M1 vs M0)...", flush=True)
    cv_donor = _grouped_cv_logit(x2_raw, y, donor_id, sixmer_id, tx_strand, cohort, comp12, simple2, groups=donor_id, n_splits=5, seed=42)
    cv_chrom = _grouped_cv_logit(x2_raw, y, donor_id, sixmer_id, tx_strand, cohort, comp12, simple2, groups=chrom_i, n_splits=5, seed=43)
    print(f"     Donor-CV Delta_LL={cv_donor['mean_delta_ll_per_event']:.6f} CI95={cv_donor['delta_ll_ci95_donor_boot']} | "
          f"dp_obs={cv_donor['dp_half_obs_pp']} pp | δ_bio(6.78x)={cv_donor['implied_delta_bio_6p78x_pp']} pp", flush=True)

    print("[G2] 6. Physical A2 HeLa interphase H4S47C dyad overlay (DEV)...", flush=True)
    a2_hela = _physical_a2_hela_overlay(chrom_i, p0, strand, y, donor_id, motif, n_perm=1000)
    print(f"     HeLa A2: total R_nb={a2_hela['r_total_pyr_rnb']}, p2 δ_bio={a2_hela['p2_peak_to_trough_delta_bio_pp']} pp, "
          f"p2 R_nb={a2_hela['p2_rnb']}, p_perm={a2_hela['a2_mh_twoway_test']['p_perm']}", flush=True)

    print("[G2] 7. Local GSE119249 hg19 DEV RCCA cellular/naked CPD reference...", flush=True)
    gse_ref = _gse119249_rcca_reference(max_per_arm=30000)
    print(f"     GSE119249 cell: phi={gse_ref['cellular']['phi_f0_deg']} deg, R_nb={gse_ref['cellular']['r_nb']} | "
          f"naked: phi={gse_ref['naked']['phi_f0_deg']} deg, R_nb={gse_ref['naked']['r_nb']}", flush=True)

    # Gate G2 Verdict per CORDUROY_DISCOVERY_PLAN_ASTRA.md Section 5
    stat_pass = (
        prim_raw["p_perm"] <= 0.05
        and spec_raw["r_nb"] >= 2.0
        and spec_raw["delta_nb_ci95"][0] > 0.0
        and cv_donor["delta_ll_ci95_donor_boot"][0] > 0.0
        and sens["ACCA_solo"]["p_perm"] <= 0.05
        and sens["PCAWG_only"]["p_perm"] <= 0.05
    )
    delta_bio_est = max(abs(cv_donor["implied_delta_bio_6p78x_pp"]), a2_hela["p2_peak_to_trough_delta_bio_pp"])
    tandem_flagship = (pt_test["p_perm"] <= 0.01 and pt_spec["r_nb"] >= 2.0)
    if (prim_raw["p_perm"] > 0.05) or (spec_raw["r_nb"] < 2.0):
        verdict = "HARD_KILL"
    elif stat_pass and (delta_bio_est >= 10.0 or tandem_flagship):
        verdict = "FLAGSHIP_GO_TO_G3"
    elif stat_pass:
        verdict = "STAT_SIG_SUB_FLAGSHIP_HOLD"
    else:
        verdict = "BORDERLINE_REVIEW_NEEDED"

    out = {
        "gate": "G2_DEV_PRIMARY",
        "split_scope": "human_DEV_11_odd_autosomes_ONLY",
        "cohort": {
            "n_matched": int(y.size),
            "n_acca": int(np.sum(motif == MOTIF_ACCA)),
            "n_gcca": int(np.sum(motif == MOTIF_GCCA)),
            "p_2ndC": round(float(np.mean(y)), 4),
            "n_donors": int(np.unique(donor_id).size),
        },
        "positive_control_total_rcca": pos_ctrl,
        "positive_control_total_acca": {k: pos_ctrl_acca[k] for k in ("n_events", "amp_f0", "phi_f0_deg", "r_nb", "p_rademacher_f0")},
        "positive_control_total_gcca": {k: pos_ctrl_gcca[k] for k in ("n_events", "amp_f0", "phi_f0_deg", "r_nb", "p_rademacher_f0")},
        "positive_control_total_ww_ss": {k: pos_ctrl_ww[k] for k in ("n_events", "amp_f0", "phi_f0_deg", "r_nb", "p_rademacher_f0")},
        "primary_2df_raw": _compact_summary(prim_raw),
        "primary_2df_block_rademacher": _compact_summary(prim_blk),
        "primary_2df_resid": _compact_summary(prim_res),
        "ww_ss_2df_raw": _compact_summary(prim_ww),
        "spectrum_63freq_raw": spec_raw,
        "spectrum_63freq_resid": {k: spec_res[k] for k in ("r_nb", "r_nb_ci95", "delta_nb", "delta_nb_ci95", "amp_f0", "phi_f0_deg", "phi_f0_ci95", "peak_on_period_bp")},
        "sensitivity": sens,
        "leave_one_donor_out": lodo,
        "pcawg_tandem_diagnostic": tandem_diag,
        "cv_grouped_by_donor": cv_donor,
        "cv_grouped_by_chrom": cv_chrom,
        "physical_a2_hela_overlay": a2_hela,
        "gse119249_hg19_reference": gse_ref,
        "gate_g2_stat_pass": bool(stat_pass),
        "gate_g2_tandem_flagship": bool(tandem_flagship),
        "gate_g2_verdict": verdict,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("[G2] Generating Stipulation-S1 figure...", flush=True)
    _make_stipulation_s1_plot(out)

    print(f"\n=== GATE G2 VERDICT: {verdict} ({out['elapsed_sec']}s) ===", flush=True)
    print(f"Saved: {OUT_JSON}", flush=True)
    print(f"Saved: {OUT_FIG}", flush=True)


if __name__ == "__main__":
    main()
