"""Astra Gate G2 v2 — Pass 26 Steers 85, 86, 88, 89, 90, & 93 Resolution (Human DEV Only).

Strictly human DEV autosomes (11 DEV autosomes including chr22).
Hard-binds to `astra_guard.load_validated_astra_cache(..., require_g1_pass=True)`.
Does NOT extrapolate a 6.78x latent swing (`Steer 90`); reports observed donor-CV split
and physical HeLa harmonic swing strictly in their own units with full uncertainty.

Outputs:
  - `results/cc_choice_dev_primary.json`
  - `results/fig_s1_cc_choice_geometry.png` (Stipulation-S1 primary plot, Steer 93 compliant)
  - `results/fig_s1b_cc_choice_diagnostics.png` (Stipulation-S1 diagnostics: LODO, leakage, UV purity, 13.03 bp)
"""
from __future__ import annotations

import argparse
import array
import gc
import gzip
import json
import resource
import subprocess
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

import astra_guard as ag
from dsp_cc import (
    DENSE_FREQS,
    DENSE_PERIODS,
    DEV_CHROMS,
    MOTIF_ACCA,
    MOTIF_GCCA,
    assert_dev_only,
    build_chrom_motif_index,
    build_covariate_design,
    build_win148_mask_single_chrom,
    extract_oriented_148,
    mh_twoway_hotelling,
    norm_chrom,
    project_events_dense_single_chrom,
    project_events_with_twins,
    residualize_within_strata,
    total_event_phasing_63freq,
)
from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    wrap_deg,
)

CACHE_DIR = Path(__file__).resolve().parent / "cache_dev"
MANIFEST_PATH = CACHE_DIR / "astra_dev_cache_manifest.json"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
UMAP_BED = REPO_ROOT / "data/ref/hg38_k50.umap.bed.gz"
RMSK_TXT = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
TRF_TXT = REPO_ROOT / "data/ref/hg38_simpleRepeat.txt.gz"
HELA_DYADS_DEV = REPO_ROOT / "data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
GSE119249_CELL = REPO_ROOT / "data/tracks/track4/GSE119249_CPDs_UV_cellular.bed.gz"
GSE119249_NAKED = REPO_ROOT / "data/tracks/track4/GSE119249_CPDs_UV_naked.bed.gz"

OUT_JSON = REPO_ROOT / "results/cc_choice_dev_primary.json"
OUT_FIG = REPO_ROOT / "results/fig_s1_cc_choice_geometry.png"
OUT_FIG_B = REPO_ROOT / "results/fig_s1b_cc_choice_diagnostics.png"
CHROM_TO_I = {c: i for i, c in enumerate(DEV_CHROMS)}


def _rss_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)


def _load_single_chrom_fasta(fasta_path: Path, target_chrom: str) -> np.ndarray:
    assert_dev_only(target_chrom)
    t_norm = norm_chrom(target_chrom)
    buf: list[str] = []
    found = False
    with gzip.open(fasta_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if found:
                    break
                if norm_chrom(line[1:].strip().split()[0]) == t_norm:
                    found = True
                continue
            if found:
                buf.append(line.strip())
    if not found:
        raise ValueError(f"Chrom {t_norm} not found in {fasta_path}")
    return BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()


def _compact(res: dict) -> dict:
    if not res.get("ok"):
        return {"ok": False}
    keys = (
        "n_events_informative", "n_donors", "n_blocks", "kish_donors_count",
        "kish_donors_weight", "max_donor_weight_frac", "sum_w", "sigma_U",
        "delta_hat", "amp", "phi_deg", "t2_obs", "p_asymp_chi2_2df",
        "p_perm", "perm_t2_ge", "n_perm", "perm_mode", "cgm_pd_fixed_obs",
    )
    return {k: res[k] for k in keys if k in res}


def _make_comp12_from_raw(c4_tr: np.ndarray, c4_va: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Standardize and cube raw `comp4` strictly using training-fold mean/SD (`Steer 90`)."""
    mu = c4_tr.mean(axis=0, keepdims=True)
    sd = np.where(c4_tr.std(axis=0, keepdims=True) > 1e-12, c4_tr.std(axis=0, keepdims=True), 1.0)
    z_tr = (c4_tr - mu) / sd
    z_va = (c4_va - mu) / sd
    return np.hstack([z_tr, z_tr ** 2, z_tr ** 3]), np.hstack([z_va, z_va ** 2, z_va ** 3])


def _paired_spectrum_audit(
    donor: np.ndarray,
    motif: np.ndarray,
    y: np.ndarray,
    raw_spec: np.ndarray,
    X_cov_no_int: np.ndarray,
    blocks: np.ndarray,
    draws: int = 20000,
    refit_draws: int = 1000,
    seed: int = 2601,
) -> dict:
    """Paired 20,000-draw donor bootstrap + in-bootstrap FWL refit + two-way check (`Steer 88`)."""
    # Exact FWL within-stratum demeaning
    s_key = donor.astype(np.int64) * 10 + motif.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = u_s.size
    cnt_s = np.bincount(s_inv, minlength=n_s).astype(np.float64)[:, None]
    y_f = y.astype(np.float64)
    ybar_s = np.bincount(s_inv, weights=y_f, minlength=n_s) / cnt_s[:, 0]
    y_res = y_f - ybar_s[s_inv]

    def _demean_s(mat: np.ndarray) -> np.ndarray:
        sums = np.zeros((n_s, mat.shape[1]), dtype=np.float64)
        np.add.at(sums, s_inv, mat)
        return mat - (sums / cnt_s)[s_inv]

    Xc = _demean_s(X_cov_no_int)
    adj_r = residualize_within_strata(raw_spec.real, X_cov_no_int, donor, motif)
    adj_i = residualize_within_strata(raw_spec.imag, X_cov_no_int, donor, motif)
    adj_spec = adj_r + 1j * adj_i

    u_d, d_inv = np.unique(donor, return_inverse=True)
    n_d = u_d.size
    F = raw_spec.shape[1]
    both = np.hstack([raw_spec, adj_spec])
    u_dr = np.zeros((n_d, 2 * F), dtype=np.float64)
    u_di = np.zeros((n_d, 2 * F), dtype=np.float64)
    np.add.at(u_dr, d_inv, y_res[:, None] * both.real)
    np.add.at(u_di, d_inv, y_res[:, None] * both.imag)
    u_d_all = u_dr + 1j * u_di
    w_d = np.bincount(d_inv, weights=y_res ** 2, minlength=n_d)

    pt = (u_d_all.sum(axis=0) / w_d.sum()).reshape(2, F)
    rng = np.random.default_rng(seed)
    mult = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d), size=draws).astype(np.float64)
    boot = ((mult @ u_d_all) / (mult @ w_d)[:, None]).reshape(draws, 2, F)
    pw_b = np.abs(boot) ** 2
    on_max = pw_b[:, :, :N_ON].max(axis=2)
    sb_max = pw_b[:, :, N_ON:].max(axis=2)
    delta_b = on_max - sb_max
    rnb_b = on_max / np.maximum(sb_max, 1e-18)

    out = {"draws_paired": draws, "seed": seed}
    for j, nm in enumerate(("raw", "resid_fwl")):
        pw = np.abs(pt[j]) ** 2
        r_nb, d_nb = narrowband_metrics(pw[:N_ON], pw[N_ON:])
        side_idx = N_ON + int(np.argmax(pw[N_ON:]))
        on_idx = int(np.argmax(pw[:N_ON]))
        phi_f0 = wrap_deg(float(np.degrees(np.arctan2(pt[j, F0_IDX].imag, pt[j, F0_IDX].real))))
        phi_b = np.degrees(np.arctan2(boot[:, j, F0_IDX].imag, boot[:, j, F0_IDX].real))
        phi_ci, phi_se, phi_w = circular_phase_ci_deg(phi_f0, phi_b)
        out[nm] = {
            "r_nb": round(float(r_nb), 4),
            "r_nb_ci95": [round(float(np.quantile(rnb_b[:, j], 0.025)), 4), round(float(np.quantile(rnb_b[:, j], 0.975)), 4)],
            "delta_nb": float(d_nb),
            "delta_nb_ci95": [float(np.quantile(delta_b[:, j], 0.025)), float(np.quantile(delta_b[:, j], 0.975))],
            "fixed_f0_over_max_sb": round(float(pw[F0_IDX] / max(pw[side_idx], 1e-18)), 4),
            "peak_on_period_bp": round(float(1.0 / ALL_FREQS[on_idx]), 3),
            "peak_sb_period_bp": round(float(1.0 / ALL_FREQS[side_idx]), 3),
            "amp_f0": round(float(abs(pt[j, F0_IDX])), 6),
            "phi_f0_deg": round(phi_f0, 2),
            "phi_f0_ci95": phi_ci,
            "power_63": [float(v) for v in pw],
            "delta_real_63": [float(v) for v in pt[j].real],
            "delta_imag_63": [float(v) for v in pt[j].imag],
            "freqs_inv_bp": [float(v) for v in ALL_FREQS],
        }
    out["paired_delta_nb_adj_minus_raw_ci95"] = [
        float(np.quantile(delta_b[:, 1] - delta_b[:, 0], 0.025)),
        float(np.quantile(delta_b[:, 1] - delta_b[:, 0], 0.975)),
    ]

    # Exact in-bootstrap FWL nuisance refitting check via donor-aggregated sufficient stats!
    # For each donor g: G_xx[g] = Xc_g^T Xc_g, G_xr[g] = Xc_g^T raw_g, G_xy[g] = Xc_g^T y_res_g, u_raw[g] = raw_g^T y_res_g
    p_cov = Xc.shape[1]
    G_xx = np.zeros((n_d, p_cov, p_cov), dtype=np.float64)
    G_xrr = np.zeros((n_d, p_cov, F), dtype=np.float64)
    G_xri = np.zeros((n_d, p_cov, F), dtype=np.float64)
    G_xy = np.zeros((n_d, p_cov), dtype=np.float64)
    for g in range(n_d):
        idx = np.nonzero(d_inv == g)[0]
        Xg = Xc[idx]
        G_xx[g] = Xg.T @ Xg
        G_xrr[g] = Xg.T @ raw_spec[idx].real
        G_xri[g] = Xg.T @ raw_spec[idx].imag
        G_xy[g] = Xg.T @ y_res[idx]
    u_raw = u_d_all[:, :F]
    rng_ref = np.random.default_rng(seed + 11)
    ref_delta = np.empty(refit_draws, dtype=np.float64)
    for b in range(refit_draws):
        wm = rng_ref.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
        XX = np.tensordot(wm, G_xx, axes=(0, 0))
        # Regularize tiny singular cols if any donor resample drops a rare 6-mer
        XX_pinv = np.linalg.pinv(XX)
        Xrr = np.tensordot(wm, G_xrr, axes=(0, 0))
        Xri = np.tensordot(wm, G_xri, axes=(0, 0))
        Xy = wm @ G_xy
        br = XX_pinv @ Xrr
        bi = XX_pinv @ Xri
        num = (wm @ u_raw) - (Xy @ (br + 1j * bi))
        dfb = num / (wm @ w_d)
        pwb = np.abs(dfb) ** 2
        ref_delta[b] = float(pwb[:N_ON].max() - pwb[N_ON:].max())
    out["resid_fwl_in_bootstrap_refit"] = {
        "n_draws": refit_draws,
        "delta_nb_ci95": [float(np.quantile(ref_delta, 0.025)), float(np.quantile(ref_delta, 0.975))],
    }

    # Two-way block+donor Bayesian/Rademacher bootstrap check (1,000 draws) on raw delta_nb
    u_b, b_inv = np.unique(blocks, return_inverse=True)
    n_b = u_b.size
    rng_tw = np.random.default_rng(seed + 29)
    # Approximate two-way percentile via independent Exponential(1) donor * block weights (Rubin 1981)
    tw_delta = np.empty(500, dtype=np.float64)
    for b in range(500):
        wd = rng_tw.exponential(1.0, size=n_d)
        wb = rng_tw.exponential(1.0, size=n_b)
        we = wd[d_inv] * wb[b_inv]
        num = np.sum((we * y_res)[:, None] * raw_spec, axis=0)
        den = float(np.sum(we * (y_res ** 2)))
        pw_t = np.abs(num / max(den, 1e-12)) ** 2
        tw_delta[b] = float(pw_t[:N_ON].max() - pw_t[N_ON:].max())
    out["raw_two_way_bayesian_boot_500"] = {
        "delta_nb_ci95": [float(np.quantile(tw_delta, 0.025)), float(np.quantile(tw_delta, 0.975))],
    }
    return out


def _real_site_leakage_sim(
    d_dense_k: np.ndarray,
    z_f0_k: np.ndarray,
    donor_k: np.ndarray,
    motif_k: np.ndarray,
    n_mc: int = 20,
) -> dict:
    """Analytic M=6 impulse response + 20-draw real-site 10.3 bp injection projected on DENSE_FREQS (`Steer 88`)."""
    P_d = build_masked_gls_matrix(T_STEP_147_HALF, DENSE_FREQS, mask_radius=6.0, taper="dpss")
    c_wave = np.cos(2.0 * np.pi * F0 * T_STEP_147_HALF)
    s_wave = np.sin(2.0 * np.pi * F0 * T_STEP_147_HALF)
    resp_c = np.abs(c_wave @ P_d) ** 2
    resp_s = np.abs(s_wave @ P_d) ** 2
    mix_wave = np.cos(2.0 * np.pi * F0 * T_STEP_147_HALF - np.radians(-34.0))
    resp_mix = np.abs(mix_wave @ P_d) ** 2
    resp_mix /= max(float(np.max(resp_mix)), 1e-12)

    i_10p0 = int(np.argmin(np.abs(DENSE_PERIODS - 10.0)))
    i_10p3 = int(np.argmin(np.abs(DENSE_PERIODS - 10.3)))
    i_13p03 = int(np.argmin(np.abs(DENSE_PERIODS - 13.028)))

    # 20-draw real-site Monte Carlo injection of isolated 10.3 bp modulation onto real DEV RCCA sites
    rng = np.random.default_rng(88)
    s_key = donor_k.astype(np.int64) * 10 + motif_k.astype(np.int64)
    us, si = np.unique(s_key, return_inverse=True)
    cnt_s = np.bincount(si, minlength=us.size).astype(np.float64)
    p_inj = np.clip(0.54 + 0.08 * np.cos(np.angle(z_f0_k) - np.radians(-34.0)), 0.05, 0.95)
    mc_10p0 = np.empty(n_mc, dtype=np.float64)
    mc_13p03 = np.empty(n_mc, dtype=np.float64)
    mc_specs = np.zeros(DENSE_FREQS.size, dtype=np.float64)
    for r_i in range(n_mc):
        y_inj = (rng.random(z_f0_k.size) < p_inj).astype(np.float64)
        ybar = np.bincount(si, weights=y_inj, minlength=us.size) / cnt_s
        ry = y_inj - ybar[si]
        den = float(np.sum(ry ** 2))
        df = (ry @ d_dense_k) / max(den, 1e-12)
        pw = np.abs(df) ** 2
        mc_specs += pw
        p103 = max(float(pw[i_10p3]), 1e-18)
        mc_10p0[r_i] = float(pw[i_10p0]) / p103
        mc_13p03[r_i] = float(pw[i_13p03]) / p103
    mc_specs /= float(n_mc)
    mc_specs /= max(float(np.max(mc_specs)), 1e-18)

    return {
        "periods": [round(float(x), 3) for x in DENSE_PERIODS],
        "mask_impulse_power_norm_mix": [round(float(x), 5) for x in resp_mix],
        "real_site_inj_mean_power_norm": [round(float(x), 5) for x in mc_specs],
        "leakage_at_10p0_over_10p3": round(float(resp_mix[i_10p0] / max(resp_mix[i_10p3], 1e-12)), 4),
        "leakage_at_13p028_over_10p3": round(float(resp_mix[i_13p03] / max(resp_mix[i_10p3], 1e-12)), 4),
        "cos_at_13p028_over_10p3": round(float(resp_c[i_13p03] / max(resp_c[i_10p3], 1e-12)), 4),
        "sin_at_13p028_over_10p3": round(float(resp_s[i_13p03] / max(resp_s[i_10p3], 1e-12)), 4),
        "n_mc_real_site_draws": int(n_mc),
        "n_real_sites_used": int(z_f0_k.size),
        "real_site_inj_10p0_over_10p3": round(float(np.mean(mc_10p0)), 4),
        "real_site_inj_13p028_over_10p3": round(float(np.mean(mc_13p03)), 4),
        "real_site_inj_13p028_ci95": [round(float(np.quantile(mc_13p03, 0.025)), 4), round(float(np.quantile(mc_13p03, 0.975)), 4)],
    }


def _grouped_cv_leak_free(
    x2: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    chrom_i: np.ndarray,
    sixmer_id: np.ndarray,
    tx_strand: np.ndarray,
    cohort: np.ndarray,
    comp4: np.ndarray,
    simple2: np.ndarray,
    mode: str = "donor",
    n_splits: int = 5,
    seed: int = 42,
) -> dict:
    """Strictly leak-free CV with inside-fold `comp4->comp12` cubing (`Steer 90`).

    `mode`: "donor", "chrom", or "dual_donor_and_chrom" (excludes shared donors AND shared chroms!).
    """
    n = y.size
    X_cat = build_covariate_design(sixmer_id, tx_strand, np.empty((n, 0)), cohort_id=cohort)[:, 1:]

    def _fit_fold(tr: np.ndarray, va: np.ndarray, use_donor_oh: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        c12_tr, c12_va = _make_comp12_from_raw(comp4[tr], comp4[va])
        s_mu = simple2[tr].mean(axis=0, keepdims=True)
        s_sd = np.where(simple2[tr].std(axis=0, keepdims=True) > 1e-12, simple2[tr].std(axis=0, keepdims=True), 1.0)
        x_mu = x2[tr].mean(axis=0, keepdims=True)
        x_sd = np.where(x2[tr].std(axis=0, keepdims=True) > 1e-12, x2[tr].std(axis=0, keepdims=True), 1.0)
        X0_tr = np.hstack([X_cat[tr], c12_tr, (simple2[tr] - s_mu) / s_sd])
        X0_va = np.hstack([X_cat[va], c12_va, (simple2[va] - s_mu) / s_sd])
        Xr_tr = (x2[tr] - x_mu) / x_sd
        Xr_va = (x2[va] - x_mu) / x_sd
        if use_donor_oh:
            u_d = np.unique(donor_id[tr])
            dm = {int(dv): j for j, dv in enumerate(u_d)}
            doh_tr = np.zeros((tr.size, u_d.size), dtype=np.float64)
            doh_tr[np.arange(tr.size), [dm[int(v)] for v in donor_id[tr]]] = 1.0
            doh_va = np.zeros((va.size, u_d.size), dtype=np.float64)
            for j, v in enumerate(donor_id[va]):
                jj = dm.get(int(v))
                if jj is not None:
                    doh_va[j, jj] = 1.0
            X0_tr = np.hstack([X0_tr, doh_tr])
            X0_va = np.hstack([X0_va, doh_va])
        xr_start = X0_tr.shape[1]
        X1_tr = np.hstack([X0_tr, Xr_tr])
        X1_va = np.hstack([X0_va, Xr_va])
        m0 = LogisticRegression(C=1.0, max_iter=500, solver="lbfgs").fit(X0_tr, y[tr])
        m1 = LogisticRegression(C=1.0, max_iter=500, solver="lbfgs").fit(X1_tr, y[tr])
        p0 = np.clip(m0.predict_proba(X0_va)[:, 1], 1e-9, 1.0 - 1e-9)
        p1 = np.clip(m1.predict_proba(X1_va)[:, 1], 1e-9, 1.0 - 1e-9)
        bx = m1.coef_[0, xr_start : xr_start + 2]
        uf = bx / max(float(np.linalg.norm(bx)), 1e-12)
        return p0, p1, Xr_va @ uf, uf

    p0_oof = np.full(n, np.nan)
    p1_oof = np.full(n, np.nan)
    sc_oof = np.full(n, np.nan)
    u_folds = []

    if mode == "donor":
        for tr, va in GroupKFold(n_splits=n_splits).split(x2, y, groups=donor_id):
            p0_oof[va], p1_oof[va], sc_oof[va], uf = _fit_fold(tr, va, use_donor_oh=False)
            u_folds.append([round(float(uf[0]), 3), round(float(uf[1]), 3)])
    elif mode == "chrom":
        for tr, va in GroupKFold(n_splits=n_splits).split(x2, y, groups=chrom_i):
            p0_oof[va], p1_oof[va], sc_oof[va], uf = _fit_fold(tr, va, use_donor_oh=True)
            u_folds.append([round(float(uf[0]), 3), round(float(uf[1]), 3)])
    elif mode == "dual_donor_and_chrom":
        d_folds = list(GroupKFold(n_splits=n_splits).split(x2, y, groups=donor_id))
        c_folds = list(GroupKFold(n_splits=n_splits).split(x2, y, groups=chrom_i))
        d_val_id = np.empty(n, dtype=np.int32)
        c_val_id = np.empty(n, dtype=np.int32)
        for fi, (_, va) in enumerate(d_folds):
            d_val_id[va] = fi
        for fi, (_, va) in enumerate(c_folds):
            c_val_id[va] = fi
        for df in range(n_splits):
            for cf in range(n_splits):
                va = np.nonzero((d_val_id == df) & (c_val_id == cf))[0]
                tr = np.nonzero((d_val_id != df) & (c_val_id != cf))[0]
                if va.size == 0:
                    continue
                p0_oof[va], p1_oof[va], sc_oof[va], uf = _fit_fold(tr, va, use_donor_oh=False)
                if cf == df:
                    u_folds.append([round(float(uf[0]), 3), round(float(uf[1]), 3)])
    else:
        raise ValueError(f"Unknown CV mode={mode}")

    ll0 = y * np.log(p0_oof) + (1.0 - y) * np.log(1.0 - p0_oof)
    ll1 = y * np.log(p1_oof) + (1.0 - y) * np.log(1.0 - p1_oof)
    dll = ll1 - ll0
    hi = sc_oof > 0.0
    dp_obs = float(np.mean(y[hi]) - np.mean(y[~hi]))

    u_d, d_inv = np.unique(donor_id, return_inverse=True)
    n_d = u_d.size
    sum_dll_d = np.bincount(d_inv, weights=dll, minlength=n_d)
    cnt_d = np.bincount(d_inv, minlength=n_d).astype(np.float64)
    rng = np.random.default_rng(seed)
    boot_dll = np.empty(1000, dtype=np.float64)
    for b in range(1000):
        wm = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
        boot_dll[b] = float((wm @ sum_dll_d) / max(float(wm @ cnt_d), 1.0))

    res = {
        "mode": mode,
        "prediction_target": "P(2nd-C | single C->T in non-CDS non-recurrent RCCA)",
        "n_events": int(n),
        "n_splits": int(n_splits),
        "mean_delta_ll_per_event": float(np.mean(dll)),
        "delta_ll_ci95_fixed_oof_donor_boot": [float(np.quantile(boot_dll, 0.025)), float(np.quantile(boot_dll, 0.975))],
        "total_delta_ll": round(float(np.sum(dll)), 3),
        "dp_half_obs_pp": round(100.0 * dp_obs, 3),
        "fold_u_hat": u_folds,
    }

    # Include out-of-bag refit-resampling check on donor mode (`Steer 90`)
    if mode == "donor":
        rng_r = np.random.default_rng(seed + 77)
        d_rows = [np.nonzero(donor_id == dv)[0] for dv in u_d]
        oob_dll = []
        for _ in range(100):
            draw = rng_r.integers(0, n_d, size=n_d)
            in_bag = set(draw.tolist())
            oob_d = [j for j in range(n_d) if j not in in_bag]
            if not oob_d:
                continue
            tr_idx = np.concatenate([d_rows[j] for j in draw])
            va_idx = np.concatenate([d_rows[j] for j in oob_d])
            p0_v, p1_v, _, _ = _fit_fold(tr_idx, va_idx, use_donor_oh=False)
            yv = y[va_idx]
            d_v = (yv * np.log(p1_v) + (1.0 - yv) * np.log(1.0 - p1_v)) - (yv * np.log(p0_v) + (1.0 - yv) * np.log(1.0 - p0_v))
            oob_dll.append(float(np.mean(d_v)))
        res["refit_oob_bootstrap_100"] = {
            "n_reps": len(oob_dll),
            "mean_delta_ll": float(np.mean(oob_dll)),
            "ci95": [float(np.quantile(oob_dll, 0.025)), float(np.quantile(oob_dll, 0.975))],
            "frac_gt_0": round(float(np.mean(np.array(oob_dll) > 0.0)), 3),
        }
    return res


def _physical_a2_and_like_for_like(
    chrom_i: np.ndarray,
    p0: np.ndarray,
    strand: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    motif_id: np.ndarray,
    block_id: np.ndarray,
    a1_f0: np.ndarray,
    X_cov_no_int: np.ndarray,
    n_perm: int = 1000,
) -> dict:
    """Physical A2 HeLa overlay with BOTH outcome-perm & macro-block dyad-shift nulls (`Steer 89`)."""
    by_c: dict[str, list[int]] = {c: [] for c in DEV_CHROMS}
    with gzip.open(HELA_DYADS_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            ch = ag.extract_dev_chrom_from_line(line, 0)
            if ch is None:
                continue
            by_c[ch].append(int(line.split("\t", 2)[1]))
    dyads = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in by_c.items()}

    # Compute exact single-offset per event (disjoint dyads check)
    offset = np.full(p0.size, np.nan, dtype=np.float64)
    for ci, ch in enumerate(DEV_CHROMS):
        dy = dyads[ch]
        sel = np.nonzero(chrom_i == ci)[0]
        cp = p0[sel].astype(np.float64) + 0.5
        sgn = 1.0 - 2.0 * strand[sel].astype(np.float64)
        a = np.searchsorted(dy, cp - 73.5, side="left")
        b = np.searchsorted(dy, cp + 73.5, side="right")
        hit_l = b > a
        if np.any(hit_l):
            offset[sel[hit_l]] = sgn[hit_l] * (cp[hit_l] - dy[a[hit_l]])

    # Primary bin span [-72.5, +73.5] (147 bins) + symmetric [-72.5, +72.5] sensitivity
    out = {"n_dyads_dev": int(sum(v.size for v in dyads.values()))}
    for span_nm, upper in (("span_m72p5_p73p5", 73.5), ("span_sym_m72p5_p72p5", 72.5)):
        hit = np.isfinite(offset) & (offset >= -72.5) & (offset <= upper)
        dh = donor_id[hit]
        mh = motif_id[hit]
        yh = y[hit]
        bh = block_id[hit]
        off_h = offset[hit]
        zh_pos = np.exp(+2j * np.pi * F0 * off_h)  # exact A1 cos + i*sin frame!
        a1_h = a1_f0[hit]
        cov_h = X_cov_no_int[hit]

        # Like-for-like raw & FWL-adjusted MH vectors + paired 20,000-draw circular gap CI
        def _gap_block(z_a1_vec: np.ndarray, z_a2_vec: np.ndarray, tag: str) -> dict:
            s_key = dh.astype(np.int64) * 10 + mh.astype(np.int64)
            u_s, s_inv = np.unique(s_key, return_inverse=True)
            cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
            ybar_s = np.bincount(s_inv, weights=yh.astype(np.float64), minlength=u_s.size) / cnt_s
            res_y = yh.astype(np.float64) - ybar_s[s_inv]
            u_d, d_inv = np.unique(dh, return_inverse=True)
            n_d = u_d.size
            x2c = np.column_stack([z_a2_vec, z_a1_vec])
            udr = np.zeros((n_d, 2), dtype=np.float64)
            udi = np.zeros((n_d, 2), dtype=np.float64)
            np.add.at(udr, d_inv, res_y[:, None] * x2c.real)
            np.add.at(udi, d_inv, res_y[:, None] * x2c.imag)
            ud = udr + 1j * udi
            wd = np.bincount(d_inv, weights=res_y ** 2, minlength=n_d)
            th = ud.sum(axis=0) / wd.sum()
            ang_a2 = float(np.angle(th[0], deg=True))
            ang_a1 = float(np.angle(th[1], deg=True))
            gap = float(np.angle(th[1] * np.conj(th[0]), deg=True))
            rng = np.random.default_rng(2602)
            mult = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d), size=20000).astype(np.float64)
            samp = (mult @ ud) / (mult @ wd)[:, None]
            # Locked low-amplitude guard
            ok_g = (np.abs(samp[:, 0]) >= 0.005) & (np.abs(samp[:, 1]) >= 0.005)
            gaps_b = np.angle(samp[ok_g, 1] * np.conj(samp[ok_g, 0]), deg=True)
            deltas = ((gaps_b - gap + 180.0) % 360.0) - 180.0
            ci_g = [round(float(np.quantile(gap + deltas, 0.025)), 2), round(float(np.quantile(gap + deltas, 0.975)), 2)]
            return {
                "tag": tag,
                "n_hits": int(dh.size),
                "a2_pos_phi_deg": round(ang_a2, 2),
                "a2_pos_amp": round(float(abs(th[0])), 5),
                "a1_phi_deg": round(ang_a1, 2),
                "a1_amp": round(float(abs(th[1])), 5),
                "signed_gap_a1_minus_a2pos_deg": round(gap, 2),
                "gap_ci95_donor_boot_20k": ci_g,
                "frac_boot_dropped_low_amp": round(float(1.0 - np.mean(ok_g)), 4),
            }

        a1_h_fwl_r = residualize_within_strata(a1_h.real[:, None], cov_h, dh, mh)[:, 0]
        a1_h_fwl_i = residualize_within_strata(a1_h.imag[:, None], cov_h, dh, mh)[:, 0]
        a2_h_fwl_r = residualize_within_strata(zh_pos.real[:, None], cov_h, dh, mh)[:, 0]
        a2_h_fwl_i = residualize_within_strata(zh_pos.imag[:, None], cov_h, dh, mh)[:, 0]
        blk_out = {
            "like_for_like_unadjusted": _gap_block(a1_h, zh_pos, "unadjusted"),
            "like_for_like_fwl_adjusted": _gap_block(a1_h_fwl_r + 1j * a1_h_fwl_i, a2_h_fwl_r + 1j * a2_h_fwl_i, "fwl_adjusted"),
        }

        # Standard outcome-perm 2-df MH test on A2_pos
        a2_test = mh_twoway_hotelling(np.column_stack([zh_pos.real, zh_pos.imag]), yh, dh, mh, bh, n_perm=n_perm, seed=99)
        blk_out["a2_pos_mh_twoway_outcome_perm"] = _compact(a2_test)

        # Registered MACRO-BLOCK DYAD-SHIFT NULL (shift each 10 kb block coherently by U{-5..+5} bp, 1,000 draws!)
        if span_nm == "span_m72p5_p73p5":
            u_b, b_inv = np.unique(bh, return_inverse=True)
            rng_ds = np.random.default_rng(2605)
            # Precompute exact shift multiplier exp(+2j*pi*F0*k) for k in -5..+5
            k_vals = np.arange(-5, 6, dtype=np.float64)
            k_rot = np.exp(+2j * np.pi * F0 * k_vals)
            s_key = dh.astype(np.int64) * 10 + mh.astype(np.int64)
            u_s, s_inv = np.unique(s_key, return_inverse=True)
            cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
            ybar_s = np.bincount(s_inv, weights=yh.astype(np.float64), minlength=u_s.size) / cnt_s
            ry = yh.astype(np.float64) - ybar_s[s_inv]
            # Per-block complex score contribution sum_{i in b} ry_i * zh_pos_i
            br = np.bincount(b_inv, weights=ry * zh_pos.real, minlength=u_b.size)
            bi = np.bincount(b_inv, weights=ry * zh_pos.imag, minlength=u_b.size)
            bc = br + 1j * bi
            obs_amp_b = abs(float(bc.sum().real) + 1j * float(bc.sum().imag))
            ge_ds = 0
            for _ in range(n_perm):
                ks = rng_ds.integers(0, 11, size=u_b.size)
                if abs(np.sum(bc * k_rot[ks])) >= obs_amp_b - 1e-12:
                    ge_ds += 1
            blk_out["a2_macroblock_dyad_shift_null"] = {
                "n_blocks": int(u_b.size),
                "shift_range_bp": [-5, 5],
                "n_perm": int(n_perm),
                "p_shift_perm": float((ge_ds + 1) / (n_perm + 1)),
                "perm_ge": int(ge_ds),
            }

            # Unstratified 147-bin harmonic fit + donor-bootstrap 95% CI on δ_bio_A2
            d_grid = np.arange(-72.5, 74.0, 1.0, dtype=np.float64)
            b_idx = np.rint(off_h + 72.5).astype(np.int64)
            cnt_tot = np.bincount(b_idx, minlength=147).astype(np.float64)
            cnt_2 = np.bincount(b_idx, weights=yh.astype(np.float64), minlength=147)
            p2 = np.where(cnt_tot > 0, cnt_2 / np.maximum(cnt_tot, 1.0), np.nan)
            p2_c = np.where(np.isfinite(p2), p2 - float(np.nanmean(p2)), 0.0)
            basis_pos = np.exp(-2j * np.pi * F0 * d_grid)
            z_fit = (2.0 / 147.0) * np.dot(p2_c, basis_pos)
            # Donor-bootstrap CI on peak-to-trough δ_bio_A2 = 200 * |z_fit|
            u_d, d_inv = np.unique(dh, return_inverse=True)
            n_d = u_d.size
            # Bin totals per donor
            d_tot = np.zeros((n_d, 147), dtype=np.float64)
            d_y2 = np.zeros((n_d, 147), dtype=np.float64)
            np.add.at(d_tot, (d_inv, b_idx), 1.0)
            np.add.at(d_y2, (d_inv, b_idx), yh.astype(np.float64))
            rng_b = np.random.default_rng(2606)
            boot_dbio = np.empty(500, dtype=np.float64)
            for b in range(500):
                wm = rng_b.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
                tt = wm @ d_tot
                yy = wm @ d_y2
                pb = np.where(tt > 0, yy / np.maximum(tt, 1.0), np.nan)
                pbc = np.where(np.isfinite(pb), pb - float(np.nanmean(pb)), 0.0)
                boot_dbio[b] = 200.0 * abs((2.0 / 147.0) * np.dot(pbc, basis_pos))
            # Joint CGM LPM regression [A2_cos, A2_sin, A1_re, A1_im] absorbing donor x motif + cov
            s_k = dh.astype(np.int64) * 10 + mh.astype(np.int64)
            us, si = np.unique(s_k, return_inverse=True)
            cs = np.bincount(si, minlength=us.size).astype(np.float64)[:, None]
            cols = np.column_stack([zh_pos.real, zh_pos.imag, a1_h.real, a1_h.imag])
            raw_des = np.hstack([cols / cols.std(0), cov_h])
            ds = np.zeros((us.size, raw_des.shape[1]), dtype=np.float64)
            np.add.at(ds, si, raw_des)
            des = raw_des - (ds / cs)[si]
            tgt = yh.astype(np.float64) - (np.bincount(si, weights=yh.astype(np.float64), minlength=us.size) / cs[:, 0])[si]
            pinv = np.linalg.pinv(des)
            fit = pinv @ tgt
            inf = (pinv[:4] * (tgt - des @ fit)).T
            def _meat(k_arr):
                uk, ki = np.unique(k_arr, return_inverse=True)
                sm = np.zeros((uk.size, 4), dtype=np.float64)
                np.add.at(sm, ki, inf)
                return sm.T @ sm
            V = _meat(dh) + _meat(bh) - _meat(dh.astype(np.int64) * (int(bh.max()) + 1) + bh)
            z_cgm = fit[:4] / np.sqrt(np.maximum(np.diag(V), 1e-18))
            blk_out["adjusted_joint_cgm_lpm"] = {
                "terms": ["A2_cos", "A2_sin", "A1_re", "A1_im"],
                "beta_per_sd": [round(float(v), 5) for v in fit[:4]],
                "z_cgm": [round(float(v), 2) for v in z_cgm],
            }
            blk_out["unstratified_harmonic_fit"] = {
                "d_coords": [float(x) for x in d_grid],
                "p2_pyr": [round(float(x), 5) if np.isfinite(x) else None for x in p2],
                "tot_cnt_pyr": [int(x) for x in cnt_tot],
                "r_tot_pyr": [round(float(x / max(float(cnt_tot.mean()), 1.0)), 4) for x in cnt_tot],
                "p2_peak_to_trough_delta_bio_pp": round(200.0 * float(abs(z_fit)), 3),
                "p2_delta_bio_ci95_donor_boot": [round(float(np.quantile(boot_dbio, 0.025)), 3), round(float(np.quantile(boot_dbio, 0.975)), 3)],
                "p2_cosine_phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(z_fit.imag, z_fit.real))))), 2),
                "p2_cosine_amp_pp": round(100.0 * float(abs(z_fit)), 3),
            }

            # Residual A1 | (A2, X_cov) on HeLa hits vs off-structure & block-matched outside-dyad controls (`Steer 89`)
            x_a1_h = np.column_stack([a1_h.real, a1_h.imag])
            cov_a2_h = np.column_stack([zh_pos.real, zh_pos.imag, cov_h])
            x_a1_h_res = residualize_within_strata(x_a1_h, cov_a2_h, dh, mh)
            t_hit_res = mh_twoway_hotelling(x_a1_h_res, yh, dh, mh, bh, n_perm=n_perm, seed=2611)

            m_out = ~hit
            x_out_fwl = residualize_within_strata(
                np.column_stack([a1_f0[m_out].real, a1_f0[m_out].imag]),
                X_cov_no_int[m_out], donor_id[m_out], motif_id[m_out],
            )
            t_out_res = mh_twoway_hotelling(
                x_out_fwl, y[m_out], donor_id[m_out], motif_id[m_out], block_id[m_out],
                n_perm=n_perm, seed=2612,
            )

            hit_blocks = np.unique(bh)
            m_bm = m_out & np.isin(block_id, hit_blocks)
            x_bm_fwl = residualize_within_strata(
                np.column_stack([a1_f0[m_bm].real, a1_f0[m_bm].imag]),
                X_cov_no_int[m_bm], donor_id[m_bm], motif_id[m_bm],
            )
            t_bm_res = mh_twoway_hotelling(
                x_bm_fwl, y[m_bm], donor_id[m_bm], motif_id[m_bm], block_id[m_bm],
                n_perm=n_perm, seed=2613,
            )

            # Direct paired 10 kb macro-block difference: (hit A1|A2,cov) - (outside A1|cov)
            def _block_est(x_m: np.ndarray, y_m: np.ndarray, d_m: np.ndarray, m_m: np.ndarray, b_m: np.ndarray) -> dict[int, tuple[float, float, float]]:
                sk = d_m.astype(np.int64) * 10 + m_m.astype(np.int64)
                us_e, si_e = np.unique(sk, return_inverse=True)
                yb = np.bincount(si_e, weights=y_m.astype(np.float64), minlength=us_e.size) / np.bincount(si_e, minlength=us_e.size)
                ry_e = y_m.astype(np.float64) - yb[si_e]
                ub_e, bi_e = np.unique(b_m, return_inverse=True)
                wr = np.bincount(bi_e, weights=ry_e * x_m[:, 0], minlength=ub_e.size)
                wi = np.bincount(bi_e, weights=ry_e * x_m[:, 1], minlength=ub_e.size)
                ww = np.bincount(bi_e, weights=ry_e ** 2, minlength=ub_e.size)
                return {int(kb): (float(r_), float(i_), float(w_)) for kb, r_, i_, w_ in zip(ub_e.tolist(), wr.tolist(), wi.tolist(), ww.tolist()) if w_ > 1e-12}

            bh_map = _block_est(x_a1_h_res, yh, dh, mh, bh)
            bo_map = _block_est(x_bm_fwl, y[m_bm], donor_id[m_bm], motif_id[m_bm], block_id[m_bm])
            shared_b = sorted(set(bh_map) & set(bo_map))
            if shared_b:
                dv = np.array(
                    [((bh_map[k][0] / bh_map[k][2]) - (bo_map[k][0] / bo_map[k][2]))
                     + 1j * ((bh_map[k][1] / bh_map[k][2]) - (bo_map[k][1] / bo_map[k][2]))
                     for k in shared_b],
                    dtype=np.complex128,
                )
                wp = np.array(
                    [(bh_map[k][2] * bo_map[k][2]) / (bh_map[k][2] + bo_map[k][2]) for k in shared_b],
                    dtype=np.float64,
                )
                wp_sum = float(wp.sum())
                obs_pd = complex(np.sum(wp * dv) / max(wp_sum, 1e-12))
                rng_pd = np.random.default_rng(2614)
                ge_pd = 0
                for _ in range(2000):
                    sg = rng_pd.choice([-1.0, 1.0], size=dv.size)
                    if abs(np.sum(sg * wp * dv) / max(wp_sum, 1e-12)) >= abs(obs_pd) - 1e-12:
                        ge_pd += 1
                paired_blk_diff = {
                    "n_shared_blocks": len(shared_b),
                    "diff_re": round(float(obs_pd.real), 5),
                    "diff_im": round(float(obs_pd.imag), 5),
                    "diff_amp": round(float(abs(obs_pd)), 5),
                    "diff_phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(obs_pd.imag, obs_pd.real))))), 2),
                    "p_block_rademacher_2000": float((ge_pd + 1) / 2001.0),
                }
            else:
                paired_blk_diff = {"n_shared_blocks": 0}

            blk_out["residual_a1_given_a2_vs_off_structure"] = {
                "hit_a1_resid_given_a2_and_cov": _compact(t_hit_res),
                "outside_dyad_a1_fwl_cov": _compact(t_out_res),
                "block_matched_outside_dyad_a1_fwl_cov": _compact(t_bm_res),
                "paired_block_hit_resid_minus_outside_fwl": paired_blk_diff,
            }
        out[span_nm] = blk_out
    return out


def _gse119249_harmonized_swap(max_per_chrom: int = 2500) -> dict:
    """Harmonized hg19 DEV GSE119249 with `hg19_rmsk` + paired 10 kb block cellular-minus-naked test (`Steer 89`).

    Single-pass streaming via `gzip -dc` over `hg19.fa.gz`, `hg19_rmsk.txt.gz`, and both
    `GSE119249` BED files (avoiding 11× full-file decompression; first-line DEV guard on every row).
    """
    dev_set = set(DEV_CHROMS)

    def _gz_pipe(path: Path):
        return subprocess.Popen(
            ["gzip", "-dc", str(path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            text=True, encoding="ascii", errors="ignore", bufsize=1 << 20,
        )

    # Pass 1: Load all 11 hg19 DEV autosomes once (~1.5 GB uint8 total)
    seqs: dict[str, np.ndarray] = {}
    cur_c: str | None = None
    buf: list[str] = []
    proc = _gz_pipe(HG19_FA)
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            if not line:
                continue
            if line[0] == ">":
                if cur_c is not None:
                    seqs[cur_c] = BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()
                    buf = []
                ch_raw = norm_chrom(line[1:].strip().split()[0])
                cur_c = ch_raw if ch_raw in dev_set else None
                continue
            if cur_c is not None:
                buf.append(line.strip())
        if cur_c is not None:
            seqs[cur_c] = BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()
            buf = []
    finally:
        proc.stdout.close()
        proc.wait()

    # Programmatic chr22 build verification (hg19 vs hg38)
    hg19_22 = seqs["chr22"]
    hg38_22 = _load_single_chrom_fasta(HG38_FA, "chr22")
    dipyr = {(3, 3), (3, 1), (1, 3), (1, 1)}
    m19 = m38 = nb = 0
    proc = _gz_pipe(GSE119249_CELL)
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            if ag.extract_dev_chrom_from_line(line, 0) != "chr22":
                continue
            ps = line.split("\t", 6)
            st, en, strd = int(ps[1]), int(ps[2]), ps[5].strip()
            if st < 20_000_000 or en - st != 2:
                continue
            d19 = (int(hg19_22[st]), int(hg19_22[st + 1]))
            d38 = (int(hg38_22[st]), int(hg38_22[st + 1]))
            if strd == "-":
                d19 = (3 - d19[1], 3 - d19[0])
                d38 = (3 - d38[1], 3 - d38[0])
            if d19 in dipyr:
                m19 += 1
            if d38 in dipyr:
                m38 += 1
            nb += 1
            if nb >= 500:
                break
    finally:
        proc.stdout.close()
        proc.terminate()
        proc.wait()
    del hg19_22, hg38_22
    gc.collect()

    # Pass 2: Store compact hg19_rmsk intervals per DEV chrom (~40 MB vs ~1.5 GB simultaneous bool masks)
    rmsk_s: dict[str, array.array] = {c: array.array("i") for c in DEV_CHROMS}
    rmsk_e: dict[str, array.array] = {c: array.array("i") for c in DEV_CHROMS}
    proc = _gz_pipe(HG19_RMSK)
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            ch = ag.extract_dev_chrom_from_line(line, 5)
            if ch is None:
                continue
            parts = line.split("\t", 8)
            if len(parts) < 8:
                continue
            rmsk_s[ch].append(int(parts[6]))
            rmsk_e[ch].append(int(parts[7]))
    finally:
        proc.stdout.close()
        proc.wait()

    # Pass 3 & 4: Stream each GSE119249 BED file ONCE with per-chrom reservoir sampling
    rng = np.random.default_rng(77)
    reservoirs: dict[str, dict[str, list[tuple[int, int, int]]]] = {}
    for label, path in (("cellular", GSE119249_CELL), ("naked", GSE119249_NAKED)):
        buckets: dict[str, list[tuple[int, int, int]]] = {c: [] for c in DEV_CHROMS}
        seen: dict[str, int] = {c: 0 for c in DEV_CHROMS}
        proc = _gz_pipe(path)
        assert proc.stdout is not None
        try:
            for line in proc.stdout:
                ch = ag.extract_dev_chrom_from_line(line, 0)
                if ch is None:
                    continue
                ps = line.split("\t", 6)
                st, en = int(ps[1]), int(ps[2])
                sb = seqs[ch]
                if en - st != 2 or st < 80 or st >= sb.size - 80:
                    continue
                strd = ps[5].strip()
                b0, b1, b2, b3 = int(sb[st - 1]), int(sb[st]), int(sb[st + 1]), int(sb[st + 2])
                if strd == "+" and b1 == 1 and b2 == 1 and b3 == 0 and (b0 == 0 or b0 == 2):
                    m_id, si = (MOTIF_ACCA if b0 == 0 else MOTIF_GCCA), 0
                elif strd == "-" and b1 == 2 and b2 == 2 and b0 == 3 and (b3 == 3 or b3 == 1):
                    m_id, si = (MOTIF_ACCA if b3 == 3 else MOTIF_GCCA), 1
                else:
                    continue
                s_n = seen[ch] + 1
                seen[ch] = s_n
                bkt = buckets[ch]
                if len(bkt) < max_per_chrom:
                    bkt.append((st, si, m_id))
                else:
                    j = int(rng.integers(0, s_n))
                    if j < max_per_chrom:
                        bkt[j] = (st, si, m_id)
        finally:
            proc.stdout.close()
            proc.wait()
        reservoirs[label] = buckets

    # Project chromosome-by-chromosome, building and freeing each chrom's mask immediately
    arm_z: dict[str, list[np.ndarray]] = {"cellular": [], "naked": []}
    arm_b: dict[str, list[np.ndarray]] = {"cellular": [], "naked": []}
    for ci, ch in enumerate(DEV_CHROMS):
        sb = seqs.pop(ch)
        bm = sb < 4
        rs_a = rmsk_s.pop(ch)
        re_a = rmsk_e.pop(ch)
        lim = bm.size
        for s_i, e_i in zip(rs_a, re_a):
            bm[max(0, s_i) : min(lim, e_i)] = False
        del rs_a, re_a
        cs = np.concatenate([[0], np.cumsum(bm, dtype=np.int32)])
        del bm
        w_ok = np.zeros(sb.size, dtype=bool)
        pi = np.arange(80, sb.size - 80, dtype=np.int64)
        w_ok[pi] = (cs[pi + 75] - cs[pi - 73]) == 148
        del cs
        midx = build_chrom_motif_index(sb, w_ok)
        del w_ok
        for label in ("cellular", "naked"):
            bucket = reservoirs[label].pop(ch)
            if not bucket:
                continue
            pa = np.array([x[0] for x in bucket], dtype=np.int64)
            sa = np.array([x[1] for x in bucket], dtype=np.uint8)
            ma = np.array([x[2] for x in bucket], dtype=np.uint8)
            pr = project_events_with_twins(
                {ch: sb}, {ch: midx}, np.zeros(pa.size, dtype=np.int32), [ch], pa, sa, ma,
                mask_radius=6, k_twins=8, d_min=200, d_max=1500, seed=55 + ci,
            )
            kp = pr["kept"]
            arm_z[label].append(pr["d_r12"][kp])
            arm_b[label].append(ci * 1_000_000 + (pa[kp] // 10_000))
        del sb, midx
        gc.collect()

    out = {"build_check_chr22": {"hg19_dipyr_match": f"{m19}/{nb}", "hg38_dipyr_match": f"{m38}/{nb}"}}
    for label in ("cellular", "naked"):
        za = np.concatenate(arm_z[label])
        ba = np.concatenate(arm_b[label])
        tot = total_event_phasing_63freq(za, ba)
        out[label] = {
            "n_projected": int(za.shape[0]),
            "amp_f0": tot["amp_f0"], "phi_f0_deg": tot["phi_f0_deg"],
            "r_nb": tot["r_nb"], "p_rademacher_f0": tot["p_rademacher_f0"],
        }

    # Direct paired 10 kb macro-block cellular-minus-naked contrast at F0!
    zc, bc = np.concatenate(arm_z["cellular"])[:, F0_IDX], np.concatenate(arm_b["cellular"])
    zn, bn = np.concatenate(arm_z["naked"])[:, F0_IDX], np.concatenate(arm_b["naked"])
    mc, mn = {}, {}
    for z_a, b_a, dest in ((zc, bc, mc), (zn, bn, mn)):
        ub, inv = np.unique(b_a, return_inverse=True)
        cnt = np.bincount(inv, minlength=ub.size)
        sr = np.bincount(inv, weights=z_a.real, minlength=ub.size)
        si = np.bincount(inv, weights=z_a.imag, minlength=ub.size)
        for k_b, c_b, r_b, i_b in zip(ub.tolist(), cnt.tolist(), sr.tolist(), si.tolist()):
            dest[k_b] = (r_b / c_b) + 1j * (i_b / c_b)
    shared = sorted(set(mc) & set(mn))
    diff_v = np.array([mc[k] - mn[k] for k in shared], dtype=np.complex128)
    obs_diff = complex(diff_v.mean())
    rng_sw = np.random.default_rng(2609)
    ge = 0
    for _ in range(2000):
        sg = rng_sw.choice([-1.0, 1.0], size=diff_v.size)
        if abs((sg * diff_v).mean()) >= abs(obs_diff) - 1e-12:
            ge += 1
    out["paired_10kb_cell_minus_naked"] = {
        "n_shared_blocks": len(shared),
        "diff_re": round(float(obs_diff.real), 5),
        "diff_im": round(float(obs_diff.imag), 5),
        "diff_amp": round(float(abs(obs_diff)), 5),
        "diff_phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(obs_diff.imag, obs_diff.real))))), 2),
        "p_swap_perm_2000": float((ge + 1) / 2001.0),
    }
    return out


def _make_plots(res: dict) -> None:
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.8, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})

    # ---- Figure S1: Primary Stipulation-S1 Geometry Plot (Steer 93 compliant!) ----
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.8), constrained_layout=True)

    # Panel a: Broken lines across unsampled bands + faint continuous dense curve (Steer 88 & 93!)
    ax = axes[0, 0]
    sp = res["paired_spectrum_20k"]["raw"]
    sp_res = res["paired_spectrum_20k"]["resid_fwl"]
    tot_sp = res["positive_control_total_rcca"]
    dense = res["dense_continuous_spectrum"]

    d_per = np.array(dense["periods"])
    d_pwr_n = np.array(dense["power_raw_norm"])
    ax.axvspan(10.0, 10.6, color="#d9e8f5", alpha=0.85, label="ON band [10.0–10.6 bp]")
    ax.plot(d_per, d_pwr_n, color="#999999", lw=1.0, ls="-", alpha=0.65, label="Continuous 7–16 bp scan (dense)")

    per63 = 1.0 / np.array(sp["freqs_inv_bp"])
    pw_raw = np.array(sp["power_63"])
    pw_raw_n = pw_raw / max(float(pw_raw.mean()), 1e-12)
    pw_tot = np.array(tot_sp["power_63"])
    pw_tot_n = pw_tot / max(float(pw_tot.mean()), 1e-12)
    # Draw strictly 3 disjoint segments (NO line across unsampled gaps!)
    for idx_seg, seg in enumerate((np.arange(0, 13), np.arange(13, 38), np.arange(38, 63))):
        ord_s = seg[np.argsort(per63[seg])]
        ax.plot(per63[ord_s], pw_raw_n[ord_s], "o-", color="#b2182b", lw=1.7, ms=3.0,
                label=(f"2nd-C−1st-C raw (R_nb={sp['r_nb']:.2f}, Δ_nb CI covers 0)" if idx_seg == 0 else None))
        ax.plot(per63[ord_s], pw_tot_n[ord_s], "s--", color="#2166ac", lw=1.1, ms=2.2, alpha=0.8,
                label=(f"Total RCCA pos-ctrl (R_nb={tot_sp['r_nb']:.1f})" if idx_seg == 0 else None))
    ax.axvline(10.3, color="#333333", ls=":", lw=1.0)
    ax.axvline(13.028, color="#d95f02", ls="--", lw=1.0, alpha=0.85, label="13.028 bp competitor")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Normalised power (|·|² / mean)")
    ax.set_title("a. Narrowband spectrum with unsampled gaps broken")
    ax.legend(frameon=False, fontsize=7.2, loc="upper right")

    # Panel b: Complex vector diagram at f0 = 1/10.3 bp^-1
    ax = axes[0, 1]
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    ax.axvline(0, color="#bbbbbb", lw=0.8)
    prim = res["primary_2df_raw"]
    dx, dy = prim["delta_hat"]
    sw = prim["sum_w"]
    cov_d = np.array(prim["sigma_U"]) / (sw ** 2)
    vals, vecs = np.linalg.eigh(cov_d)
    ang = np.degrees(np.arctan2(vecs[1, 1], vecs[0, 1]))
    ell = Ellipse((dx, dy), 2 * np.sqrt(5.991 * max(vals[1], 0.0)), 2 * np.sqrt(5.991 * max(vals[0], 0.0)),
                  angle=ang, facecolor="#b2182b", alpha=0.14, edgecolor="#b2182b", lw=1.3)
    ax.add_patch(ell)
    ax.plot([0, dx], [0, dy], color="#b2182b", lw=2.0)
    ax.scatter([dx], [dy], color="#b2182b", s=52, zorder=5, label=f"Primary raw (φ={prim['phi_deg']:.1f}°, p={prim['p_perm']:.3g})")
    pts = [
        ("FWL resid", res["primary_2df_fwl_resid"]["delta_hat"], "#d6604d", "^"),
        ("ACCA", res["sensitivity"]["ACCA_solo"]["delta_hat"], "#1b7837", "o"),
        ("GCCA", res["sensitivity"]["GCCA_solo"]["delta_hat"], "#762a83", "s"),
        ("PCAWG MELA-AU", res["sensitivity"]["PCAWG_only"]["delta_hat"], "#053061", "D"),
        ("non-PCAWG", res["sensitivity"]["nonPCAWG_only"]["delta_hat"], "#4393c3", "v"),
        ("Tandem CC→TT", res["pcawg_tandem_diagnostic"]["test_2df"]["delta_hat"], "#e08214", "P"),
    ]
    a2m = res["physical_a2_hela_overlay"]["span_m72p5_p73p5"]["like_for_like_unadjusted"]
    a2_pt = [a2m["a2_pos_amp"] * np.cos(np.radians(a2m["a2_pos_phi_deg"])),
             a2m["a2_pos_amp"] * np.sin(np.radians(a2m["a2_pos_phi_deg"]))]
    pts.append((f"HeLa A2+ (φ={a2m['a2_pos_phi_deg']:.0f}°)", a2_pt, "#111111", "*"))
    all_x = [0.0, dx] + [p[1][0] for p in pts]
    all_y = [0.0, dy] + [p[1][1] for p in pts]
    for lbl, (px, py), col, mk in pts:
        ax.scatter([px], [py], color=col, marker=mk, s=(75 if mk == "*" else 42), zorder=4, label=lbl)
    lim = max(0.08, 1.25 * max(max(abs(v) for v in all_x), max(abs(v) for v in all_y), max(abs(dx), abs(dy)) + np.sqrt(5.991 * max(vals))))
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Re Δ̂(f₀)   [0° OUT / ±180° IN]")
    ax.set_ylabel("Im Δ̂(f₀)   [±90° quarter-turn slope]")
    ax.set_title("b. Complex contrast at f₀ (A1–A2+ gap = "
                 f"{a2m['signed_gap_a1_minus_a2pos_deg']:.1f}°, CI {a2m['gap_ci95_donor_boot_20k'][0]:.0f}°..{a2m['gap_ci95_donor_boot_20k'][1]:.0f}°)")
    ax.legend(frameon=False, fontsize=7.0, loc="upper left")

    # Panel c: Physical A2 HeLa overlay (descriptive pointwise band, honest A2 harmonic swing + CI)
    ax = axes[1, 0]
    hf = res["physical_a2_hela_overlay"]["span_m72p5_p73p5"]["unstratified_harmonic_fit"]
    dc = np.array(hf["d_coords"])
    p2 = np.array([np.nan if v is None else v for v in hf["p2_pyr"]], dtype=np.float64)
    tot_n = np.array(hf["tot_cnt_pyr"], dtype=np.float64)
    se_p2 = np.sqrt(np.clip(p2 * (1.0 - p2), 0.0, 0.25) / np.maximum(tot_n, 1.0))
    ax.fill_between(dc, 100.0 * (p2 - 1.96 * se_p2), 100.0 * (p2 + 1.96 * se_p2),
                    color="#b2182b", alpha=0.14, label="Descriptive pointwise 95% binomial band")
    ax.plot(dc, 100.0 * p2, color="#b2182b", lw=0.95, alpha=0.75, label="Observed 2nd-C share")
    p2_m = float(np.nanmean(p2))
    fit_c = 100.0 * (p2_m + (hf["p2_cosine_amp_pp"] / 100.0) * np.cos(2.0 * np.pi * F0 * dc + np.radians(hf["p2_cosine_phi_deg"])))
    ax.plot(dc, fit_c, color="#67001f", lw=2.0,
            label=f"Harmonic fit ({hf['p2_peak_to_trough_delta_bio_pp']:.2f} pp, CI {hf['p2_delta_bio_ci95_donor_boot'][0]:.2f}–{hf['p2_delta_bio_ci95_donor_boot'][1]:.2f})")
    ax2 = ax.twinx(); ax2.spines["top"].set_visible(False)
    ax2.plot(dc, hf["r_tot_pyr"], color="#2166ac", lw=0.9, alpha=0.5, label="Total RCCA rel. density")
    ax2.set_ylabel("Total RCCA rel. density", color="#2166ac", fontsize=8)
    ax.set_xlabel("Pyrimidine-strand offset from HeLa H4S47C dyad (bp)")
    ax.set_ylabel("2nd-C share (%)", color="#b2182b")
    sh_p = res["physical_a2_hela_overlay"]["span_m72p5_p73p5"]["a2_macroblock_dyad_shift_null"]["p_shift_perm"]
    op_p = res["physical_a2_hela_overlay"]["span_m72p5_p73p5"]["a2_pos_mh_twoway_outcome_perm"]["p_perm"]
    ax.set_title(f"c. HeLa H4S47C overlay (outcome p={op_p:.3g}; dyad-shift p={sh_p:.3g})")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=6.9, loc="upper right")

    # Panel d: Analysis sensitivity forest (correlated analyses, NOT replications; explicit denominator!)
    ax = axes[1, 1]
    sens = res["sensitivity"]
    rows = [
        ("Primary non-CDS non-rec (M=6)", res["primary_2df_raw"]),
        ("FWL within-stratum resid", res["primary_2df_fwl_resid"]),
        ("WW-SS channel (M=6)", res["ww_ss_2df_raw"]),
        ("All sites (incl. CDS+rec)", sens["all_sites_incl_cds_rec"]),
        ("M = 10 bp", sens["M_10bp"]),
        ("M = 15 bp", sens["M_15bp"]),
        ("8-mer FWL resid", res["primary_2df_8mer_fwl"]),
        ("ACCA solo", sens["ACCA_solo"]),
        ("GCCA solo", sens["GCCA_solo"]),
        ("+ strand", sens["plus_strand"]),
        ("− strand", sens["minus_strand"]),
        ("Same-strand twins", sens["same_strand_twins"]),
        ("Donor cap 5%", sens["donor_cap_5pct"]),
        ("PCAWG MELA-AU only", sens["PCAWG_only"]),
        ("non-PCAWG only", sens["nonPCAWG_only"]),
        ("TS (TC-NER)", sens["tx_TS"]),
        ("NTS", sens["tx_NTS"]),
        ("Intergenic (unambig)", sens["tx_intergenic"]),
        ("CDS only", sens["CDS_only"]),
        ("PCAWG CC→TT DNP", res["pcawg_tandem_diagnostic"]["test_2df"]),
    ]
    labels, amps, ser, cols = [], [], [], []
    n_sig = 0
    for lbl, obj in rows:
        if not obj or not obj.get("ok", True) or "amp" not in obj:
            continue
        is_s = obj["p_perm"] is not None and obj["p_perm"] <= 0.05
        if is_s:
            n_sig += 1
        labels.append(f"{lbl} (n={obj['n_events_informative']:,}, p={obj['p_perm']:.3g}, φ={obj['phi_deg']:.0f}°)")
        amps.append(obj["amp"])
        ser.append(obj["amp"] / np.sqrt(max(obj["t2_obs"], 1e-6)))
        cols.append("#b2182b" if is_s else "#777777")
    yp = np.arange(len(labels))[::-1]
    ax.barh(yp, amps, color=cols, alpha=0.82, height=0.68)
    ax.errorbar(amps, yp, xerr=[1.96 * s for s in ser], fmt="none", ecolor="#222222", elinewidth=0.85, capsize=1.8)
    ax.set_yticks(yp); ax.set_yticklabels(labels, fontsize=6.6)
    ax.set_xlabel("Contrast amplitude |Δ̂(f₀)| (±1.96 radial SE)")
    ax.set_title(f"d. Analysis sensitivity forest ({n_sig}/{len(labels)} p≤0.05; correlated specs, not replications)")

    fig.suptitle(
        f"Stipulation-S1 — Astra DEV v2 (11 DEV autosomes incl. chr22; N_prim={res['cohort']['n_primary']:,}, "
        f"A1 p={prim['p_perm']:.3g}, raw R_nb={sp['r_nb']:.2f}, obs CV split={res['cv_donor_leak_free']['dp_half_obs_pp']:.2f} pp)",
        fontsize=9.3, fontweight="bold",
    )
    fig.savefig(OUT_FIG, dpi=180, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)

    # ---- Figure S1b: Pass 26 Steers 88–90 Diagnostic Plot ----
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.8), constrained_layout=True)

    # a. Donor influence / LODO histogram
    ax = axes[0, 0]
    ld = res["leave_one_donor_out"]
    ax.hist(ld["t2_all"], bins=22, color="#4393c3", alpha=0.85, edgecolor="white")
    ax.axvline(res["primary_2df_raw"]["t2_obs"], color="#b2182b", lw=2.0, label=f"Full T²={res['primary_2df_raw']['t2_obs']:.2f}")
    ax.set_xlabel("Leave-one-donor-out T² (2-df CGM)")
    ax.set_ylabel("Donors")
    ax.set_title(f"a. Donor influence (LODO T² range [{ld['t2_min']:.2f}, {ld['t2_max']:.2f}])")
    ax.legend(frameon=False, fontsize=8)

    # b. Dense continuous 7–16 bp response vs M=6 masked window leakage curve
    ax = axes[0, 1]
    leak = res["leakage_simulation_10p3"]
    ax.axvspan(10.0, 10.6, color="#d9e8f5", alpha=0.8)
    dp_raw = np.array(dense["power_raw_norm"])
    ax.plot(dense["periods"], dp_raw / max(float(dp_raw.max()), 1e-12), color="#b2182b", lw=1.7, label="Observed DEV choice (norm. to max)")
    ax.plot(leak["periods"], leak["mask_impulse_power_norm_mix"], color="#222222", lw=1.3, ls="--",
            label=f"Analytic 10.3 bp (13.03/10.3={leak['leakage_at_13p028_over_10p3']:.3f})")
    ax.plot(leak["periods"], leak["real_site_inj_mean_power_norm"], color="#2166ac", lw=1.2, ls="-.",
            label=f"Real-site 10.3 inj. (13.03/10.3={leak['real_site_inj_13p028_over_10p3']:.3f})")
    ax.axvline(13.028, color="#d95f02", ls=":", lw=1.1, label="13.028 bp")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Relative power")
    ax.set_title(f"b. Continuous response vs M=6 leakage (peak={dense['peak_period_raw_bp']:.2f} bp)")
    ax.legend(frameon=False, fontsize=7.6)

    # c. Non-CC UV-purity quartile test (A1_re, A1_im, A2_sin)
    ax = axes[1, 0]
    uvq = res["uv_purity_quartiles"]
    qs = ["Q1_lowest", "Q2", "Q3", "Q4_purest"]
    x_q = np.arange(4)
    ax.plot(x_q, [uvq[q]["a1_re"] for q in qs], "o-", color="#b2182b", lw=1.8, label="A1 Re (Δ̂)")
    ax.plot(x_q, [uvq[q]["a1_im"] for q in qs], "s-", color="#2166ac", lw=1.8, label="A1 Im (Δ̂)")
    ax.plot(x_q, [uvq[q]["a2_sin"] for q in qs], "^--", color="#1b7837", lw=1.8, label="HeLa A2 sin (Δ̂)")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xticks(x_q)
    ax.set_xticklabels([f"{q}\n({uvq[q]['tc_range'][0]:.2f}–{uvq[q]['tc_range'][1]:.2f})" for q in qs], fontsize=7.5)
    ax.set_ylabel("Contrast component Δ̂")
    ax.set_title("c. Non-CC UV-purity quartiles (testing A1_re non-UV dilution)")
    ax.legend(frameon=False, fontsize=8)

    # d. Frozen 13.028 bp competitor consistency across strata & disjoint chrom halves
    ax = axes[1, 1]
    c13 = res["competitor_13p028bp"]
    keys13 = list(c13.keys())
    vals13 = [c13[k]["amp"] for k in keys13]
    cols13 = ["#d95f02" if c13[k]["p_asymp"] <= 0.05 else "#888888" for k in keys13]
    yy = np.arange(len(keys13))[::-1]
    ax.barh(yy, vals13, color=cols13, alpha=0.85, height=0.62)
    ax.set_yticks(yy)
    ax.set_yticklabels([f"{k} (p={c13[k]['p_asymp']:.3g}, φ={c13[k]['phi_deg']:.0f}°)" for k in keys13], fontsize=7.5)
    ax.set_xlabel("Amplitude |Δ̂(13.028 bp)|")
    ax.set_title("d. Frozen 13.028 bp competitor stability across subsets")

    fig.suptitle("Stipulation-S1b — Astra DEV v2 Diagnostics (Pass 26 Steers 88–90)", fontsize=10, fontweight="bold")
    fig.savefig(OUT_FIG_B, dpi=180, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-amended-g1", action="store_true", help="Allow running under dated G1 v2 amendment.")
    ap.add_argument(
        "--exploratory-g1-override",
        action="store_true",
        help="Explicitly run exploratory DEV diagnostics while preserving upstream G1 fail status in output JSON.",
    )
    args = ap.parse_args()
    t0 = time.time()

    req_g1 = not args.exploratory_g1_override
    print(f"[G2v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Validating lock, manifest & G1 status (require_g1_pass={req_g1})...", flush=True)
    rcca, manifest = ag.load_validated_astra_cache(
        CACHE_DIR / "rcca_dev.npz", MANIFEST_PATH, "rcca",
        expected_split="DEV", require_g1_pass=req_g1, allow_amended_g1=args.allow_amended_g1, expected_max_motif=1,
    )
    tand, _ = ag.load_validated_astra_cache(
        CACHE_DIR / "pcawg_tandem_dev.npz", MANIFEST_PATH, "pcawg_tandem",
        expected_split="DEV", require_g1_pass=req_g1, allow_amended_g1=args.allow_amended_g1, expected_max_motif=1,
    )

    kept_all = rcca["kept_m6"]
    prim = kept_all & (rcca["is_cds"] == 0) & (rcca["locus_recurrence"] == 1)
    chrom_i = rcca["chrom_i"][prim]
    p0 = rcca["p0"][prim]
    strand = rcca["strand"][prim]
    motif = rcca["motif"][prim]
    y = rcca["y"][prim]
    donor_id = rcca["donor_id"][prim]
    cohort = rcca["cohort"][prim]
    tx_strand = rcca["tx_strand"][prim]
    sixmer_id = rcca["sixmer_id"][prim]
    eightmer_id = rcca["eightmer_id"][prim]
    block_id = rcca["block_id"][prim]
    comp4 = rcca["comp4"][prim]
    simple2 = rcca["simple2"][prim]
    d_r12_m6 = rcca["d_r12_m6"][prim]
    d_ww_m6 = rcca["d_ww_m6"][prim]
    mut_nbr = rcca["mut_centered_nbr"][prim]
    donor_tc_all = rcca["donor_tc_over_all"]

    # Build global standardized comp12 strictly for descriptive FWL adjustment (CV refits inside folds!)
    c12_glob, _ = _make_comp12_from_raw(comp4, comp4)
    X_cov = build_covariate_design(sixmer_id, tx_strand, c12_glob, cohort_id=cohort)[:, 1:]
    X_cov_8mer = build_covariate_design(eightmer_id, tx_strand, c12_glob, cohort_id=cohort)[:, 1:]

    x2_raw = np.column_stack([d_r12_m6[:, F0_IDX].real, d_r12_m6[:, F0_IDX].imag])
    x2_ww = np.column_stack([d_ww_m6[:, F0_IDX].real, d_ww_m6[:, F0_IDX].imag])
    x2_fwl = residualize_within_strata(x2_raw, X_cov, donor_id, motif)
    x2_8mer = residualize_within_strata(x2_raw, X_cov_8mer, donor_id, motif)

    print(f"[G2v2 {time.time()-t0:5.1f}s] Primary non-CDS non-recurrent N={y.size:,}, donors={np.unique(donor_id).size}", flush=True)

    # 1. Positive control total RCCA
    pos_ctrl = total_event_phasing_63freq(d_r12_m6, donor_id)

    # 2. Primary 2-df CGM tests
    prim_raw = mh_twoway_hotelling(x2_raw, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=42)
    prim_blk = mh_twoway_hotelling(x2_raw, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_donor_motif_block", seed=43)
    prim_fwl = mh_twoway_hotelling(x2_fwl, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=44)
    prim_8m = mh_twoway_hotelling(x2_8mer, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=46)
    prim_ww = mh_twoway_hotelling(x2_ww, y, donor_id, motif, block_id, n_perm=1000, perm_mode="within_stratum", seed=45)
    print(f"    Primary raw: amp={prim_raw['amp']}, phi={prim_raw['phi_deg']}°, T²={prim_raw['t2_obs']}, p={prim_raw['p_perm']:.4f}", flush=True)
    print(f"    FWL resid:   amp={prim_fwl['amp']}, phi={prim_fwl['phi_deg']}°, T²={prim_fwl['t2_obs']}, p={prim_fwl['p_perm']:.4f}", flush=True)

    # 3. Paired 20,000-draw spectrum audit + in-bootstrap FWL refit + two-way check (Steer 88)
    print(f"[G2v2 {time.time()-t0:5.1f}s] Running paired 20,000-draw spectrum audit + in-boot refit...", flush=True)
    paired_spec = _paired_spectrum_audit(donor_id, motif, y, d_r12_m6, X_cov, block_id, draws=20000, refit_draws=1000, seed=2601)
    print(f"    Raw R_nb={paired_spec['raw']['r_nb']} Δ_nb CI={paired_spec['raw']['delta_nb_ci95']}", flush=True)
    print(f"    FWL R_nb={paired_spec['resid_fwl']['r_nb']} Δ_nb CI={paired_spec['resid_fwl']['delta_nb_ci95']}", flush=True)

    # 4. Single-chrom streaming for M=10, M=15, same-strand twins, PCAWG tandem, AND dense 7–16 bp spectrum!
    print(f"[G2v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Single-chrom streaming M=10/15, same-strand, tandem, dense 7–16 bp...", flush=True)
    tmpl_d = load_mouse_templates()[6]
    P_dense = build_masked_gls_matrix(T_STEP_147_HALF, DENSE_FREQS, mask_radius=6.0, taper="dpss")
    w_conj_d = tmpl_d["w12"].conj()
    d_m10 = np.full((y.size, 2), np.nan)
    k_m10 = np.zeros(y.size, dtype=bool)
    d_m15 = np.full((y.size, 2), np.nan)
    k_m15 = np.zeros(y.size, dtype=bool)
    d_ss = np.full((y.size, 2), np.nan)
    k_ss = np.zeros(y.size, dtype=bool)
    d_dense = np.full((y.size, DENSE_FREQS.size), np.nan, dtype=np.complex128)
    k_dense = np.zeros(y.size, dtype=bool)
    t_d_f0 = np.full((tand["p0"].size, 2), np.nan)
    t_k = np.zeros(tand["p0"].size, dtype=bool)

    for ci, ch in enumerate(DEV_CHROMS):
        sb38 = _load_single_chrom_fasta(HG38_FA, ch)
        w148 = build_win148_mask_single_chrom(ch, sb38, UMAP_BED, RMSK_TXT, TRF_TXT)
        midx = build_chrom_motif_index(sb38, w148)
        del w148
        sel = chrom_i == ci
        if np.any(sel):
            idx_l = np.nonzero(sel)[0]
            z0 = np.zeros(idx_l.size, dtype=np.int32)
            p10 = project_events_with_twins({ch: sb38}, {ch: midx}, z0, [ch], p0[idx_l], strand[idx_l], motif[idx_l], mask_radius=10, seed=42 + ci)
            d_m10[idx_l] = np.column_stack([p10["d_r12"][:, F0_IDX].real, p10["d_r12"][:, F0_IDX].imag]); k_m10[idx_l] = p10["kept"]
            p15 = project_events_with_twins({ch: sb38}, {ch: midx}, z0, [ch], p0[idx_l], strand[idx_l], motif[idx_l], mask_radius=15, seed=42 + ci)
            d_m15[idx_l] = np.column_stack([p15["d_r12"][:, F0_IDX].real, p15["d_r12"][:, F0_IDX].imag]); k_m15[idx_l] = p15["kept"]
            pss = project_events_with_twins({ch: sb38}, {ch: midx}, z0, [ch], p0[idx_l], strand[idx_l], motif[idx_l], mask_radius=6, same_strand_only=True, seed=42 + ci)
            d_ss[idx_l] = np.column_stack([pss["d_r12"][:, F0_IDX].real, pss["d_r12"][:, F0_IDX].imag]); k_ss[idx_l] = pss["kept"]
            z_den, ke_den = project_events_dense_single_chrom(sb38, midx, p0[idx_l], strand[idx_l], motif[idx_l], P_dense, w_conj_d, seed=42 + ci)
            d_dense[idx_l] = z_den; k_dense[idx_l] = ke_den >= 1
        ts = tand["chrom_i"] == ci
        if np.any(ts):
            t_idx = np.nonzero(ts)[0]
            pt_c = project_events_with_twins(
                {ch: sb38}, {ch: midx}, np.zeros(t_idx.size, dtype=np.int32), [ch],
                tand["p0"][t_idx], tand["strand"][t_idx], tand["motif"][t_idx], mask_radius=6, seed=42 + ci,
            )
            t_d_f0[t_idx] = np.column_stack([pt_c["d_r12"][:, F0_IDX].real, pt_c["d_r12"][:, F0_IDX].imag])
            t_k[t_idx] = pt_c["kept"]
        del sb38, midx
        gc.collect()

    # Dense continuous spectrum & leakage simulation (`Steer 88`)
    s_key = donor_id.astype(np.int64) * 10 + motif.astype(np.int64)
    us, si = np.unique(s_key, return_inverse=True)
    ybar = np.bincount(si, weights=y.astype(np.float64), minlength=us.size) / np.bincount(si, minlength=us.size)
    ry = y.astype(np.float64) - ybar[si]
    den_w = float(np.sum(ry[k_dense] ** 2))
    df_dense = (ry[k_dense, None] * d_dense[k_dense]).sum(axis=0) / max(den_w, 1e-12)
    pw_dense = np.abs(df_dense) ** 2
    pw_dense_n = pw_dense / max(float(pw_dense.mean()), 1e-12)
    pk_den_i = int(np.argmax(pw_dense))
    dense_out = {
        "periods": [round(float(x), 3) for x in DENSE_PERIODS],
        "power_raw_norm": [round(float(x), 5) for x in pw_dense_n],
        "peak_period_raw_bp": round(float(DENSE_PERIODS[pk_den_i]), 3),
    }
    leak_sim = _real_site_leakage_sim(
        d_dense[k_dense], d_r12_m6[k_dense, F0_IDX], donor_id[k_dense], motif[k_dense], n_mc=20,
    )

    # Frozen 13.028 bp diagnostic competitor across subsets & disjoint DEV chrom halves (`Steer 88`)
    i_13 = int(np.argmin(np.abs(ALL_FREQS - (1.0 / 13.028))))
    x13 = np.column_stack([d_r12_m6[:, i_13].real, d_r12_m6[:, i_13].imag])
    comp13 = {}
    for lbl, msk in (
        ("Pooled", np.ones(y.size, dtype=bool)),
        ("PCAWG", cohort == 0), ("nonPCAWG", cohort == 1),
        ("plus_strand", strand == 0), ("minus_strand", strand == 1),
        ("ACCA", motif == MOTIF_ACCA), ("GCCA", motif == MOTIF_GCCA),
        ("chrom_half_even_idx", (chrom_i % 2) == 0),
        ("chrom_half_odd_idx", (chrom_i % 2) == 1),
    ):
        rr = mh_twoway_hotelling(x13[msk], y[msk], donor_id[msk], motif[msk], block_id[msk], n_perm=0)
        comp13[lbl] = {"amp": rr["amp"], "phi_deg": rr["phi_deg"], "t2": rr["t2_obs"], "p_asymp": rr["p_asymp_chi2_2df"]}

    # Sensitivities (mut_centered_nbr removed: identically 0 after pair-centered [p0-2, p0+4) filter!)
    n_mut_nbr_nonzero = int(np.sum(mut_nbr != 0))
    def _sub(msk, x_mat=x2_raw, cap=None, src_d=donor_id, src_m=motif, src_y=y, src_b=block_id):
        if int(np.sum(msk)) < 50:
            return {"ok": False, "n": int(np.sum(msk))}
        return _compact(mh_twoway_hotelling(x_mat[msk], src_y[msk], src_d[msk], src_m[msk], src_b[msk], donor_weight_cap=cap, n_perm=1000, seed=101))

    all_x2 = np.column_stack([rcca["d_r12_m6"][kept_all, F0_IDX].real, rcca["d_r12_m6"][kept_all, F0_IDX].imag])
    cds_m = kept_all & (rcca["is_cds"] == 1)
    rec_m = kept_all & (rcca["locus_recurrence"] > 1)
    sens = {
        "all_sites_incl_cds_rec": _sub(np.ones(int(np.sum(kept_all)), dtype=bool), x_mat=all_x2,
                                       src_d=rcca["donor_id"][kept_all], src_m=rcca["motif"][kept_all],
                                       src_y=rcca["y"][kept_all], src_b=rcca["block_id"][kept_all]),
        "M_10bp": _sub(k_m10, x_mat=d_m10),
        "M_15bp": _sub(k_m15, x_mat=d_m15),
        "same_strand_twins": _sub(k_ss, x_mat=d_ss),
        "ACCA_solo": _sub(motif == MOTIF_ACCA),
        "GCCA_solo": _sub(motif == MOTIF_GCCA),
        "plus_strand": _sub(strand == 0),
        "minus_strand": _sub(strand == 1),
        "donor_cap_5pct": _sub(np.ones(y.size, dtype=bool), cap=0.05),
        "PCAWG_only": _sub(cohort == 0),
        "nonPCAWG_only": _sub(cohort == 1),
        "tx_TS": _sub(tx_strand == 2),
        "tx_NTS": _sub(tx_strand == 1),
        "tx_intergenic": _sub(tx_strand == 0),
        "CDS_only": _sub(np.ones(int(np.sum(cds_m)), dtype=bool),
                         x_mat=np.column_stack([rcca["d_r12_m6"][cds_m, F0_IDX].real, rcca["d_r12_m6"][cds_m, F0_IDX].imag]),
                         src_d=rcca["donor_id"][cds_m], src_m=rcca["motif"][cds_m],
                         src_y=rcca["y"][cds_m], src_b=rcca["block_id"][cds_m]),
        "recurrent_gt1": _sub(np.ones(int(np.sum(rec_m)), dtype=bool),
                              x_mat=np.column_stack([rcca["d_r12_m6"][rec_m, F0_IDX].real, rcca["d_r12_m6"][rec_m, F0_IDX].imag]),
                              src_d=rcca["donor_id"][rec_m], src_m=rcca["motif"][rec_m],
                              src_y=rcca["y"][rec_m], src_b=rcca["block_id"][rec_m]),
    }

    # Cohort x A1 interaction test (PCAWG vs non-PCAWG difference in Δ̂)
    p_d = np.array(sens["PCAWG_only"]["delta_hat"])
    n_d_v = np.array(sens["nonPCAWG_only"]["delta_hat"])
    p_cov = np.array(sens["PCAWG_only"]["sigma_U"]) / (sens["PCAWG_only"]["sum_w"] ** 2)
    n_cov = np.array(sens["nonPCAWG_only"]["sigma_U"]) / (sens["nonPCAWG_only"]["sum_w"] ** 2)
    diff_coh = n_d_v - p_d
    t2_coh = float(diff_coh @ np.linalg.solve(p_cov + n_cov, diff_coh))
    cohort_inter = {"diff_nonpcawg_minus_pcawg": [round(float(diff_coh[0]), 5), round(float(diff_coh[1]), 5)],
                    "t2_2df": round(t2_coh, 4), "p_chi2_2df": round(float(stats.chi2.sf(t2_coh, df=2)), 4)}

    # LODO across all donors
    lodo_t2, lodo_amp = [], []
    for dd in np.unique(donor_id):
        mk = donor_id != dd
        rr = mh_twoway_hotelling(x2_raw[mk], y[mk], donor_id[mk], motif[mk], block_id[mk], n_perm=0)
        lodo_t2.append(round(rr["t2_obs"], 3)); lodo_amp.append(round(rr["amp"], 5))
    lodo = {"n_donors": len(lodo_t2), "t2_min": min(lodo_t2), "t2_max": max(lodo_t2),
            "amp_min": min(lodo_amp), "amp_max": max(lodo_amp), "t2_all": lodo_t2}

    # PCAWG Tandem CC->TT diagnostic with explicit 95% CI & 80%-power MDE (`Steer 90`)
    pt_res = mh_twoway_hotelling(
        t_d_f0[t_k], tand["is_tandem"][t_k], tand["donor_id"][t_k], tand["motif"][t_k], tand["block_id"][t_k],
        n_perm=1000, seed=202,
    )
    sw_t = pt_res["sum_w"]
    se_t = np.sqrt(np.trace(np.array(pt_res["sigma_U"])) / (2.0 * max(sw_t ** 2, 1e-12)))
    mde_amp_t = float(np.sqrt(9.635) * se_t)  # 80% power 2-df chi2
    tandem_diag = {
        "n_total": int(np.sum(t_k)), "n_dnp_cctt": int(np.sum(tand["is_tandem"][t_k])),
        "tandem_share": round(float(np.mean(tand["is_tandem"][t_k])), 4),
        "test_2df": _compact(pt_res),
        "amp_se_approx": round(float(se_t), 4),
        "amp_ci95_approx": [round(max(0.0, pt_res["amp"] - 1.96 * se_t), 4), round(pt_res["amp"] + 1.96 * se_t, 4)],
        "mde_80pct_amp_2df": round(mde_amp_t, 4),
        "note": "Underpowered vs observed single-C->T amp (~0.09); null result does NOT exclude double-deamination effects smaller than MDE.",
    }

    # 5. Leak-free 3-way CV (`Steer 90` — no 6.78x extrapolation!)
    print(f"[G2v2 {time.time()-t0:5.1f}s] Running leak-free 3-way CV (donor, chrom, dual) + 100 OOB refits...", flush=True)
    cv_donor = _grouped_cv_leak_free(x2_raw, y, donor_id, chrom_i, sixmer_id, tx_strand, cohort, comp4, simple2, mode="donor", seed=42)
    cv_chrom = _grouped_cv_leak_free(x2_raw, y, donor_id, chrom_i, sixmer_id, tx_strand, cohort, comp4, simple2, mode="chrom", seed=43)
    cv_dual = _grouped_cv_leak_free(x2_raw, y, donor_id, chrom_i, sixmer_id, tx_strand, cohort, comp4, simple2, mode="dual_donor_and_chrom", seed=44)

    # 6. Physical A2 HeLa overlay + dyad-shift null + UV-purity quartiles (`Steer 89`)
    print(f"[G2v2 {time.time()-t0:5.1f}s] Running HeLa A2 overlay (outcome-perm + dyad-shift null)...", flush=True)
    a2_out = _physical_a2_and_like_for_like(chrom_i, p0, strand, y, donor_id, motif, block_id, d_r12_m6[:, F0_IDX], X_cov, n_perm=1000)

    # Non-CC UV-purity quartiles (`Steer 89`)
    ev_tc = donor_tc_all[donor_id]
    qs_edges = np.quantile(ev_tc, [0.0, 0.25, 0.50, 0.75, 1.0])
    # Compute A2 sin on HeLa hits aligned to `y`
    dyads_q = {c: [] for c in DEV_CHROMS}
    with gzip.open(HELA_DYADS_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            ch = ag.extract_dev_chrom_from_line(line, 0)
            if ch is not None:
                dyads_q[ch].append(int(line.split("\t", 2)[1]))
    dyads_q = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in dyads_q.items()}
    off_all = np.full(y.size, np.nan)
    for ci, ch in enumerate(DEV_CHROMS):
        sel = np.nonzero(chrom_i == ci)[0]
        cp = p0[sel].astype(np.float64) + 0.5
        sgn = 1.0 - 2.0 * strand[sel].astype(np.float64)
        a = np.searchsorted(dyads_q[ch], cp - 73.5, side="left")
        b = np.searchsorted(dyads_q[ch], cp + 73.5, side="right")
        hl = b > a
        if np.any(hl):
            off_all[sel[hl]] = sgn[hl] * (cp[hl] - dyads_q[ch][a[hl]])
    del dyads_q
    uv_q = {}
    for qi, qnm in enumerate(("Q1_lowest", "Q2", "Q3", "Q4_purest")):
        lo_v, hi_v = qs_edges[qi], qs_edges[qi + 1]
        msk = (ev_tc >= lo_v) & (ev_tc <= hi_v if qi == 3 else ev_tc < hi_v)
        r_a1 = mh_twoway_hotelling(x2_raw[msk], y[msk], donor_id[msk], motif[msk], block_id[msk], n_perm=0)
        hm = msk & np.isfinite(off_all) & (off_all >= -72.5) & (off_all <= 73.5)
        zp_q = np.exp(+2j * np.pi * F0 * off_all[hm])
        r_a2 = mh_twoway_hotelling(np.column_stack([zp_q.real, zp_q.imag]), y[hm], donor_id[hm], motif[hm], block_id[hm], n_perm=0)
        uv_q[qnm] = {
            "tc_range": [round(float(lo_v), 3), round(float(hi_v), 3)],
            "n_events": int(np.sum(msk)), "n_donors": int(np.unique(donor_id[msk]).size),
            "a1_re": r_a1["delta_hat"][0], "a1_im": r_a1["delta_hat"][1], "a1_p": r_a1["p_asymp_chi2_2df"],
            "a2_sin": r_a2["delta_hat"][1], "a2_p": r_a2["p_asymp_chi2_2df"],
        }

    # Free large arrays before single-pass GSE119249 streaming
    del d_dense, X_cov_8mer, c12_glob, X_cov, d_m10, d_m15, d_ss, rcca, tand
    gc.collect()

    # 7. Harmonized GSE119249 hg19 DEV swap (`Steer 89`)
    print(f"[G2v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Running harmonized hg19 GSE119249 cell-minus-naked swap...", flush=True)
    gse_ref = _gse119249_harmonized_swap(max_per_chrom=2500)

    # Honest Gate G2 Verdict (NO 6.78x extrapolation; NO overriding raw CI with resid!)
    raw_ci_pos = paired_spec["raw"]["delta_nb_ci95"][0] > 0.0
    adj_ci_pos = paired_spec["resid_fwl"]["delta_nb_ci95"][0] > 0.0
    stat_pass_full = (
        prim_raw["p_perm"] <= 0.05
        and paired_spec["raw"]["r_nb"] >= 2.0
        and raw_ci_pos
        and cv_donor["delta_ll_ci95_fixed_oof_donor_boot"][0] > 0.0
        and sens["ACCA_solo"]["p_perm"] <= 0.05
        and sens["PCAWG_only"]["p_perm"] <= 0.05
    )
    if (prim_raw["p_perm"] > 0.05) or (paired_spec["raw"]["r_nb"] < 2.0):
        verdict = "HARD_KILL"
    elif stat_pass_full:
        verdict = "STAT_SIG_DEV_EXPLORATORY_OR_MIDTIER"
    else:
        verdict = "HOLD_NB_CI_OR_ALIGNMENT_OPEN"

    out = {
        "gate": "G2_V2_DEV_PRIMARY",
        "split_scope": "11 DEV autosomes including chr22",
        "manifest_g1_strict_original_pass": bool(manifest["gate_g1_strict_original_pass"]),
        "manifest_g1_v2_amended_pass": bool(manifest["gate_g1_v2_amended_pass"]),
        "exploratory_g1_override_used": bool(args.exploratory_g1_override),
        "cohort": {
            "n_primary": int(y.size),
            "n_acca": int(np.sum(motif == MOTIF_ACCA)),
            "n_gcca": int(np.sum(motif == MOTIF_GCCA)),
            "p_2ndC": round(float(np.mean(y)), 4),
            "n_donors": int(np.unique(donor_id).size),
        },
        "positive_control_total_rcca": pos_ctrl,
        "primary_2df_raw": _compact(prim_raw),
        "primary_2df_block_rademacher": _compact(prim_blk),
        "primary_2df_fwl_resid": _compact(prim_fwl),
        "primary_2df_8mer_fwl": _compact(prim_8m),
        "ww_ss_2df_raw": _compact(prim_ww),
        "paired_spectrum_20k": paired_spec,
        "dense_continuous_spectrum": dense_out,
        "leakage_simulation_10p3": leak_sim,
        "competitor_13p028bp": comp13,
        "neighbor_exclusion_note": (
            f"Pair-centered [p0-2, p0+4) exclusion in session1 is a strict superset of legacy "
            f"mutation-centered [pos-2, pos+3) exclusion (mut_centered_nbr!=0 count on primary = {n_mut_nbr_nonzero}); "
            f"redundant no-op row removed from sensitivity forest (20 distinct rows)."
        ),
        "sensitivity": sens,
        "cohort_interaction_test": cohort_inter,
        "leave_one_donor_out": lodo,
        "pcawg_tandem_diagnostic": tandem_diag,
        "cv_donor_leak_free": cv_donor,
        "cv_chrom_leak_free": cv_chrom,
        "cv_dual_donor_chrom_leak_free": cv_dual,
        "physical_a2_hela_overlay": a2_out,
        "uv_purity_quartiles": uv_q,
        "gse119249_harmonized_hg19_dev": gse_ref,
        "gate_g2_raw_nb_ci_gt_0": bool(raw_ci_pos),
        "gate_g2_adj_nb_ci_gt_0": bool(adj_ci_pos),
        "gate_g2_stat_pass_full": bool(stat_pass_full),
        "gate_g2_verdict": verdict,
        "peak_rss_gb": round(_rss_gb(), 2),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    _make_plots(out)
    print(f"\n=== GATE G2 v2 VERDICT: {verdict} (RSS={out['peak_rss_gb']}G, {out['elapsed_sec']}s) ===", flush=True)
    print(f"Saved {OUT_JSON}, {OUT_FIG}, {OUT_FIG_B}", flush=True)


if __name__ == "__main__":
    main()
