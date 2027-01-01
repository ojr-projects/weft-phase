"""PSF-blurred within-promoter softmax forecaster, B0-B3 baselines, and Frame-H swap contrasts.

Implements:
- Theorem 2.1 PSF forward-blurring (``build_psf_matrix``, ``p1 === p0`` when ``beta == 0``).
- Hole-masked ``B0-B3`` nested sequence baselines (link-additive + composition-cubic, Mondo
  ``±25/±75 bp`` CAPs + ``poly(dA:dT)``, harmonic-free bendability + explicit periodic comparator).
- Exact analytical-gradient L-BFGS-B multinomial cross-entropy fitters (``fit_baseline_p0``,
  ``fit_rotational_beta``).
- Exact coarse-turn + fine-register telescoping decomposition (``g = g_turn + g_reg``).
- Patched Objective 4 ``Frame-H`` swapped-sequence contrasts: Estimator (a) ``Delta g^evo``
  and Co-Primary Estimator (b') ``Delta mu_hat^swap-rot`` (``Placebo-1 == 0.000e+00`` exact!).
- Rank-2 orthogonal Helmert triad helper, Zero-Core-SNP ``Frame-F1`` ``O_allelic(u)``,
  Tier-3 matched-group aggregate diff-in-diff, and isolated broken oracle comparators.

Zero AST ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

from collections.abc import Sequence
import math
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm, t as t_dist

from investigations.tree_of_life.pos_lab.masking_gls import (
    base_coordinates, encode_sequences, holes_to_base_mask,
)
from investigations.tree_of_life.t_tss.pos_lab_bridge import (
    DEFAULT_CANDIDATE_OFFSETS_BP, build_promoter_holes_half_open,
)

# Isotropic dinucleotide bendability/flexibility proxy (AA=0..TT=15, 16=masked; harmonic-free)
_DINUC_BENDABILITY_LUT: np.ndarray = np.array(
    [-0.45, -0.05, 0.10, -0.15, 0.55, 0.25, 0.45, 0.10, -0.10, 0.35, 0.25, -0.05, 0.75, -0.10, 0.55, -0.45, 0.00],
    dtype=np.float64,
)
_WW_LUT: np.ndarray = np.array([1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0], dtype=np.float64)
_SS_LUT: np.ndarray = np.array([0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0], dtype=np.float64)
_YR_LUT: np.ndarray = np.array([0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0], dtype=np.float64)


def _norm_rows(arr: np.ndarray, eps: float = 1e-30) -> np.ndarray:
    return arr / np.maximum(np.sum(arr, axis=-1, keepdims=True), eps)


def _masked_softmax(logits: np.ndarray, valid_mask: np.ndarray | None = None) -> np.ndarray:
    x = np.asarray(logits, dtype=np.float64)
    if valid_mask is not None:
        vm = np.asarray(valid_mask, dtype=bool)
        if vm.shape != x.shape:
            raise ValueError(f"valid_mask shape {vm.shape} != logits shape {x.shape}")
        row_max = np.max(np.where(vm, x, -1e300), axis=-1, keepdims=True)
        ex = np.where(vm, np.exp(np.clip(np.where(vm, x, -np.inf) - row_max, -700.0, 0.0)), 0.0)
        s = np.sum(ex, axis=-1, keepdims=True)
        return np.where(s > 0.0, ex / np.maximum(s, 1e-300), _norm_rows(np.where(vm, 1.0, 0.0)))
    return _norm_rows(np.exp(np.clip(x - np.max(x, axis=-1, keepdims=True), -700.0, 0.0)))


def build_psf_matrix(offsets_bp: np.ndarray, sigma_d_bp: float) -> np.ndarray:
    """Build row-normalized Gaussian PSF blur matrix ``K_s(u, v)`` on ``offsets_bp``."""
    offs = np.asarray(offsets_bp, dtype=np.float64)
    if offs.ndim != 1 or offs.size == 0 or not np.all(np.isfinite(offs)):
        raise ValueError("offsets_bp must be a non-empty finite 1-D array")
    sig = float(sigma_d_bp)
    if not math.isfinite(sig) or sig < 0.0:
        raise ValueError(f"sigma_d_bp must be finite >= 0, got {sigma_d_bp!r}")
    if sig == 0.0:
        return np.eye(offs.size, dtype=np.float64)
    diff = offs[:, None] - offs[None, :]
    return _norm_rows(np.exp(-0.5 * (diff * diff) / (sig * sig)))


def build_turn_smoothing_matrix(
    offsets_bp: np.ndarray, turn_period_bp: float = 10.3, *, kind: str = "triangular",
) -> np.ndarray:
    """Build row-normalized 10.3 bp turn-averaging kernel for coarse/fine decomposition."""
    offs, tp = np.asarray(offsets_bp, dtype=np.float64), float(turn_period_bp)
    if offs.ndim != 1 or offs.size == 0 or not math.isfinite(tp) or tp <= 0.0:
        raise ValueError("Invalid offsets_bp or turn_period_bp")
    dist = np.abs(offs[:, None] - offs[None, :])
    k_str = str(kind).lower()
    if k_str == "triangular":
        w = np.maximum(0.0, 1.0 - dist / tp)
    elif k_str == "boxcar":
        w = (dist <= 0.5 * tp + 1e-9).astype(np.float64)
    else:
        raise ValueError(f"Unknown turn kernel kind {kind!r}; expected 'triangular' or 'boxcar'")
    return _norm_rows(w)


def _window_mean_prefix(arr: np.ndarray, valid: np.ndarray, lo_i: np.ndarray, hi_i: np.ndarray, fill: float = 0.0) -> np.ndarray:
    z0 = np.zeros((arr.shape[0], 1), dtype=np.float64)
    cs_v = np.concatenate([z0, np.cumsum(np.where(valid, arr, 0.0), axis=1)], axis=1)
    cs_n = np.concatenate([z0, np.cumsum(valid.astype(np.float64), axis=1)], axis=1)
    den = cs_n[:, hi_i] - cs_n[:, lo_i]
    return np.where(den > 0.0, (cs_v[:, hi_i] - cs_v[:, lo_i]) / np.maximum(den, 1.0), float(fill))


def _poly_tract_mask(enc: np.ndarray, valid_base: np.ndarray, run_k: int = 5) -> np.ndarray:
    n_ev, n_b = enc.shape
    out = np.zeros((n_ev, n_b), dtype=bool)
    if run_k > n_b:
        return out
    z0 = np.zeros((n_ev, 1), dtype=np.int32)
    cs_a = np.concatenate([z0, np.cumsum((enc == 0) & valid_base, axis=1)], axis=1)
    cs_t = np.concatenate([z0, np.cumsum((enc == 3) & valid_base, axis=1)], axis=1)
    run = ((cs_a[:, run_k:] - cs_a[:, :-run_k]) == run_k) | ((cs_t[:, run_k:] - cs_t[:, :-run_k]) == run_k)
    for sh in range(run_k):
        out[:, sh : n_b - run_k + 1 + sh] |= run
    return out & valid_base


def _std_cov(values: Sequence[float] | np.ndarray, n_ev: int, name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64)
    if arr.shape != (n_ev,):
        raise ValueError(f"{name} shape {arr.shape} != ({n_ev},)")
    x = np.log1p(np.maximum(np.where(np.isfinite(arr), arr, 0.0), 0.0))
    sd = float(np.std(x))
    return (x - float(np.mean(x))) / (sd if sd > 1e-12 else 1.0)


def build_baseline_design_tensors(
    seqs: Sequence[str], *,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    candidate_offsets_bp: np.ndarray | None = None, half_win: int = 550,
    tss_offsets_bp: Sequence[float] | np.ndarray | None = None,
    tss_breadth_bp: Sequence[float] | np.ndarray | None = None,
    utr5_len_bp: Sequence[float] | np.ndarray | None = None,
    include_periodic_dnacycp2_comparator: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
) -> dict[str, Any]:
    """Build hole-masked nested sequence baselines ``B0-B3`` with ``0.0`` masked-base drift."""
    enc = encode_sequences(seqs)
    if enc.ndim != 2 or enc.shape[0] == 0:
        raise ValueError("seqs must contain at least one equal-length DNA sequence")
    bc = base_coordinates(int(half_win), is_half=False)
    n_ev, n_b = enc.shape
    if n_b != bc.size:
        raise ValueError(f"Sequence length {n_b} != expected 2*half_win+1={bc.size}")
    offs = DEFAULT_CANDIDATE_OFFSETS_BP.copy() if candidate_offsets_bp is None else np.asarray(candidate_offsets_bp, dtype=np.float64)
    n_g = int(offs.size)

    vb = (~holes_to_base_mask(bc, holes)[None, :]) & (enc < 4)
    if per_event_holes is not None:
        if len(per_event_holes) != n_ev:
            raise ValueError(f"per_event_holes length {len(per_event_holes)} != n_events {n_ev}")
        for i, ev_h in enumerate(per_event_holes):
            if ev_h:
                vb[i] &= ~holes_to_base_mask(bc, ev_h)

    def _bnds(coords: np.ndarray, lo_o: float, hi_o: float) -> tuple[np.ndarray, np.ndarray]:
        return np.searchsorted(coords, offs + lo_o - 1e-9, "left"), np.searchsorted(coords, offs + hi_o + 1e-9, "right")

    sc, tc = 0.5 * (bc[:-1] + bc[1:]), bc[1:-1]
    b147_lo, b147_hi = _bnds(bc, -73.0, 73.0)
    b25_lo, b25_hi = _bnds(bc, -25.0, 25.0)
    b75_lo, b75_hi = _bnds(bc, -75.0, 75.0)
    bup_lo, bup_hi = _bnds(bc, -100.0, -50.0)
    s147_lo, s147_hi = _bnds(sc, -72.5, 72.5)
    s50_lo, s50_hi = _bnds(sc, -25.0, 25.0)
    t147_lo, t147_hi = _bnds(tc, -72.0, 72.0)

    # B0: TSS-distance basis + optional breadth & 5'-UTR interactions
    if tss_offsets_bp is None:
        d1 = np.broadcast_to(((offs - 90.0) / 50.0)[None, :], (n_ev, n_g))
    else:
        t_off = np.broadcast_to(np.asarray(tss_offsets_bp, dtype=np.float64), (n_ev,))
        d1 = ((offs[None, :] - t_off[:, None]) - 90.0) / 50.0
    b0_cols, b0_names = [d1, d1 * d1, d1 * d1 * d1], ["dist_z", "dist_z2", "dist_z3"]
    if tss_breadth_bp is not None:
        bs = _std_cov(tss_breadth_bp, n_ev, "tss_breadth_bp")[:, None]
        b0_cols.extend([d1 * bs, (d1 * d1) * bs])
        b0_names.extend(["dist_x_breadth", "dist2_x_breadth"])
    if utr5_len_bp is not None:
        us = _std_cov(utr5_len_bp, n_ev, "utr5_len_bp")[:, None]
        b0_cols.extend([d1 * us, (d1 * d1) * us])
        b0_names.extend(["dist_x_utr5", "dist2_x_utr5"])
    b0 = np.stack(b0_cols, axis=-1)

    # B1: AGENTS.md Rule 8 link-additive step composition + composition-cubic + distinct 3-mer
    gc = _window_mean_prefix(((enc == 1) | (enc == 2)).astype(np.float64), vb, b147_lo, b147_hi, 0.5)
    g_frac = _window_mean_prefix((enc == 2).astype(np.float64), vb, b147_lo, b147_hi, 0.25)
    a_frac = _window_mean_prefix((enc == 0).astype(np.float64), vb, b147_lo, b147_hi, 0.25)
    t_frac = _window_mean_prefix((enc == 3).astype(np.float64), vb, b147_lo, b147_hi, 0.25)
    at_skew = (a_frac - t_frac) / np.maximum(a_frac + t_frac, 1e-6)
    v_step = vb[:, :-1] & vb[:, 1:]
    dinuc = np.where(v_step, enc[:, :-1].astype(np.int16) * 4 + enc[:, 1:].astype(np.int16), 16)
    ww_frac = _window_mean_prefix(_WW_LUT[dinuc], v_step, s147_lo, s147_hi, 0.25)
    ss_frac = _window_mean_prefix(_SS_LUT[dinuc], v_step, s147_lo, s147_hi, 0.25)
    yr_frac = _window_mean_prefix(_YR_LUT[dinuc], v_step, s147_lo, s147_hi, 0.25)
    v_tri = vb[:, :-2] & vb[:, 1:-1] & vb[:, 2:]
    tri_code = np.where(v_tri, enc[:, :-2].astype(np.int16) * 16 + enc[:, 1:-1].astype(np.int16) * 4 + enc[:, 2:].astype(np.int16), -1)
    distinct_cnt, z0_i = np.zeros((n_ev, n_g), dtype=np.float64), np.zeros((n_ev, 1), dtype=np.int32)
    for k3 in range(64):
        cs3 = np.concatenate([z0_i, np.cumsum(tri_code == k3, axis=1, dtype=np.int32)], axis=1)
        distinct_cnt += ((cs3[:, t147_hi] - cs3[:, t147_lo]) > 0).astype(np.float64)
    b1 = np.stack([gc, gc * gc, gc * gc * gc, g_frac, at_skew, distinct_cnt / 64.0, ww_frac, ss_frac, yr_frac], axis=-1)
    b1_names = ["gc", "gc2", "gc3", "g_frac", "at_skew", "distinct_3mer_frac", "ww_frac", "ss_frac", "yr_frac"]

    # B2: Mondo et al. (2025) smooth +-25 / +-75 bp CAPs + poly(dA:dT) (>=5 bp) barrier repulsion
    is_at = ((enc == 0) | (enc == 3)).astype(np.float64)
    at_25, at_75 = _window_mean_prefix(is_at, vb, b25_lo, b25_hi, 0.5), _window_mean_prefix(is_at, vb, b75_lo, b75_hi, 0.5)
    poly5 = _poly_tract_mask(enc, vb, run_k=5).astype(np.float64)
    b2 = np.stack([at_25, at_75, at_25 - at_75, _window_mean_prefix(poly5, vb, b147_lo, b147_hi, 0.0), _window_mean_prefix(poly5, vb, bup_lo, bup_hi, 0.0)], axis=-1)
    b2_names = ["caps_at_25", "caps_at_75", "caps_diff_25_75", "poly_at5_core", "poly_at5_upstream"]

    # B3: Harmonic-free isotropic bendability/cyclizability proxies (147 bp & smooth 50 bp)
    bend_step = _DINUC_BENDABILITY_LUT[dinuc]
    b3 = np.stack([_window_mean_prefix(bend_step, v_step, s147_lo, s147_hi, 0.0), _window_mean_prefix(bend_step, v_step, s50_lo, s50_hi, 0.0)], axis=-1)
    b3_names = ["iso_bend_147", "iso_bend_50"]

    out: dict[str, Any] = {
        "offsets_bp": offs.copy(), "B0": b0, "B1": b1, "B2": b2, "B3": b3, "B0_only": b0,
        "B0_B1": np.concatenate([b0, b1], axis=-1), "B0_B1_B2": np.concatenate([b0, b1, b2], axis=-1),
        "B0_B1_B2_B3": np.concatenate([b0, b1, b2, b3], axis=-1),
        "feature_names": {"B0": b0_names, "B1": b1_names, "B2": b2_names, "B3": b3_names},
    }
    if include_periodic_dnacycp2_comparator:
        rel_step = sc[None, :] - offs[:, None]
        in_w = (np.abs(rel_step) <= 25.0).astype(np.float64)
        k_win = in_w * np.cos(2.0 * np.pi * rel_step / 10.3)
        denom = np.maximum(v_step.astype(np.float64) @ in_w.T, 1.0)
        out["B3_periodic_comparator"] = ((np.where(v_step, bend_step, 0.0) @ k_win.T) / denom)[:, :, None]
    return out


def _apply_psf_obs(p_lat: np.ndarray, psf_kernel: np.ndarray | None) -> np.ndarray:
    if psf_kernel is None:
        return p_lat.copy()
    K = np.asarray(psf_kernel, dtype=np.float64)
    if K.ndim != 2 or K.shape != (p_lat.shape[1], p_lat.shape[1]):
        raise ValueError(f"psf_kernel shape {K.shape} incompatible with G={p_lat.shape[1]}")
    return _norm_rows(p_lat @ K.T)


def _solve_lbfgs_softmax(
    x_feat: np.ndarray, log_offset: np.ndarray, physical_counts: np.ndarray, *,
    psf_kernel: np.ndarray | None, valid_mask: np.ndarray | None, l2_reg: float,
    maxiter: int, bounds: list[tuple[float | None, float | None]] | None = None,
) -> tuple[np.ndarray, bool, int, np.ndarray]:
    x, y = np.asarray(x_feat, dtype=np.float64), np.asarray(physical_counts, dtype=np.float64)
    if x.ndim != 3 or y.ndim != 2 or x.shape[:2] != y.shape:
        raise ValueError(f"Incompatible shapes: x={x.shape}, counts={y.shape}")
    y_sum = np.sum(y, axis=1)
    ok = y_sum > 0.0
    if not bool(np.any(ok)):
        raise ValueError("physical_counts has zero positive-count rows")
    x_ok, off_ok = np.where(np.isfinite(x[ok]), x[ok], 0.0), log_offset[ok]
    vm_ok = None if valid_mask is None else np.asarray(valid_mask, dtype=bool)[ok]
    if vm_ok is not None:
        x_ok = np.where(vm_ok[:, :, None], x_ok, 0.0)
    y_norm, n_ok = y[ok] / y_sum[ok, None], float(np.sum(ok))
    K = None if psf_kernel is None else np.asarray(psf_kernel, dtype=np.float64)
    lam = float(l2_reg)

    def _loss_and_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        q = _masked_softmax(off_ok + np.einsum("ngp,p->ng", x_ok, theta), vm_ok)
        if K is None:
            y_eff = y_norm if vm_ok is None else np.where(vm_ok, y_norm, 0.0)
            s_y = np.sum(y_eff, axis=1, keepdims=True)
            nll = -float(np.sum(np.where(y_eff > 0.0, y_eff * np.log(np.maximum(q, 1e-300)), 0.0))) / n_ok
            d_logits = (s_y * q - y_eff) / n_ok
        else:
            r = np.maximum(q @ K.T, 1e-300)
            z_r = np.sum(r, axis=1, keepdims=True)
            p = r / z_r
            nll = -float(np.sum(np.where(y_norm > 0.0, y_norm * np.log(np.maximum(p, 1e-300)), 0.0))) / n_ok
            g_q = ((1.0 - np.where(y_norm > 0.0, y_norm / np.maximum(p, 1e-300), 0.0)) / np.maximum(z_r, 1e-300)) @ K
            d_logits = (q * (g_q - np.sum(q * g_q, axis=1, keepdims=True))) / n_ok
        return nll + 0.5 * lam * float(np.dot(theta, theta)), np.einsum("ng,ngp->p", d_logits, x_ok) + lam * theta

    res = minimize(
        _loss_and_grad, x0=np.zeros(x.shape[2], dtype=np.float64), method="L-BFGS-B",
        jac=True, bounds=bounds, options={"maxiter": int(maxiter), "ftol": 1e-11, "gtol": 1e-7},
    )
    return np.asarray(res.x, dtype=np.float64), bool(res.success), int(res.nit), ok


def predict_baseline_p0(
    design_x: np.ndarray, theta: np.ndarray, *,
    psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Predict latent and PSF-blurred baseline distributions ``(p0_lat, p0_obs)``."""
    x = np.where(np.isfinite(design_x), np.asarray(design_x, dtype=np.float64), 0.0)
    p0_lat = _masked_softmax(np.einsum("ngp,p->ng", x, np.asarray(theta, dtype=np.float64)), valid_mask)
    return p0_lat, _apply_psf_obs(p0_lat, psf_kernel)


def fit_baseline_p0(
    design_x: np.ndarray, physical_counts: np.ndarray, *,
    psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
    l2_reg: float = 1e-2, maxiter: int = 200,
) -> dict[str, Any]:
    """Fit L2-regularized multinomial cross-entropy baseline ``p0`` via L-BFGS-B."""
    x = np.asarray(design_x, dtype=np.float64)
    theta, conv, nit, ok = _solve_lbfgs_softmax(
        x, np.zeros(x.shape[:2], dtype=np.float64), physical_counts,
        psf_kernel=psf_kernel, valid_mask=valid_mask, l2_reg=l2_reg, maxiter=maxiter,
    )
    p0_lat, p0_obs = predict_baseline_p0(x, theta, psf_kernel=psf_kernel, valid_mask=valid_mask)
    y = np.asarray(physical_counts, dtype=np.float64)
    y_sum = np.sum(y, axis=1, keepdims=True)
    y_norm = np.where(y_sum > 0.0, y / np.maximum(y_sum, 1e-30), 0.0)
    ce = -np.sum(np.where(y_norm > 0.0, y_norm * np.log(np.maximum(p0_obs, 1e-300)), 0.0), axis=1)
    return {
        "theta": theta, "p0_lat": p0_lat, "p0_obs": p0_obs,
        "mean_cross_entropy_nats": float(np.mean(ce[ok])),
        "per_promoter_cross_entropy_nats": np.where(ok, ce, np.nan),
        "converged": conv, "nit": nit,
    }


def predict_rotational_p1(
    p0_lat: np.ndarray, rot_features: np.ndarray, beta: np.ndarray, *,
    psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Predict ``p1_lat`` and PSF-blurred ``p1_obs`` (exact ``p1 === p0`` when ``beta == 0``)."""
    p0, b = np.maximum(np.asarray(p0_lat, dtype=np.float64), 0.0), np.asarray(beta, dtype=np.float64)
    r = np.where(np.isfinite(rot_features), np.asarray(rot_features, dtype=np.float64), 0.0)
    if valid_mask is not None:
        vm = np.asarray(valid_mask, dtype=bool)
        p0, r = np.where(vm, p0, 0.0), np.where(vm[:, :, None], r, 0.0)
    p0_norm = _norm_rows(p0)
    if np.all(b == 0.0):
        return p0_norm.copy(), _apply_psf_obs(p0_norm, psf_kernel)
    tlog = np.einsum("ngr,r->ng", r, b)
    rmax = np.max(np.where(vm, tlog, -1e300), axis=1, keepdims=True) if valid_mask is not None else np.max(tlog, axis=1, keepdims=True)
    p1_lat = _norm_rows(p0_norm * np.exp(np.clip(tlog - rmax, -700.0, 0.0)))
    return p1_lat, _apply_psf_obs(p1_lat, psf_kernel)


def fit_rotational_beta(
    p0_lat: np.ndarray, rot_features: np.ndarray, physical_counts: np.ndarray, *,
    psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
    l2_reg: float = 1e-3, maxiter: int = 200, nonneg_env: bool = False,
) -> dict[str, Any]:
    """Fit rotational tilt ``beta`` holding baseline ``p0_lat`` & PSF fixed via L-BFGS-B."""
    p0_raw = np.maximum(np.asarray(p0_lat, dtype=np.float64), 0.0)
    vm_eff = (p0_raw > 0.0) if valid_mask is None else (np.asarray(valid_mask, dtype=bool) & (p0_raw > 0.0))
    if np.all(vm_eff):
        vm_eff = None
    p0_norm = _norm_rows(np.where(vm_eff, p0_raw, 0.0)) if vm_eff is not None else _norm_rows(p0_raw)
    r = np.asarray(rot_features, dtype=np.float64)
    bounds = ([(0.0, None)] + [(None, None)] * (r.shape[2] - 1)) if (nonneg_env and r.shape[2] >= 1) else None
    beta, conv, nit, ok = _solve_lbfgs_softmax(
        r, np.log(np.maximum(p0_norm, 1e-300)), physical_counts,
        psf_kernel=psf_kernel, valid_mask=vm_eff, l2_reg=l2_reg, maxiter=maxiter, bounds=bounds,
    )
    p0_obs = _apply_psf_obs(p0_norm, psf_kernel)
    p1_lat, p1_obs = predict_rotational_p1(p0_norm, r, beta, psf_kernel=psf_kernel, valid_mask=vm_eff)
    y = np.asarray(physical_counts, dtype=np.float64)
    y_sum = np.sum(y, axis=1, keepdims=True)
    y_norm = np.where(y_sum > 0.0, y / np.maximum(y_sum, 1e-30), 0.0)
    g_ev = np.sum(y_norm * (np.log(np.maximum(p1_obs, 1e-300)) - np.log(np.maximum(p0_obs, 1e-300))), axis=1)
    return {
        "beta": beta, "p0_obs": p0_obs, "p1_lat": p1_lat, "p1_obs": p1_obs,
        "mean_g_nats": float(np.mean(g_ev[ok])), "per_promoter_g_nats": np.where(ok, g_ev, np.nan),
        "converged": conv, "nit": nit,
    }


def _turn_smoothed_p1(
    p0_lat: np.ndarray, rot_features: np.ndarray, beta: np.ndarray, *,
    psf_kernel: np.ndarray | None, valid_mask: np.ndarray | None, turn_kernel: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    p0 = np.maximum(np.asarray(p0_lat, dtype=np.float64), 0.0)
    r = np.where(np.isfinite(rot_features), np.asarray(rot_features, dtype=np.float64), 0.0)
    if valid_mask is not None:
        vm = np.asarray(valid_mask, dtype=bool)
        p0, r = np.where(vm, p0, 0.0), np.where(vm[:, :, None], r, 0.0)
    p0_norm, b = _norm_rows(p0), np.asarray(beta, dtype=np.float64)
    p0_obs = _apply_psf_obs(p0_norm, psf_kernel)
    if np.all(b == 0.0):
        return p0_obs, p0_obs.copy(), p0_obs.copy()
    tlog = np.einsum("ngr,r->ng", r, b)
    rmax = np.max(np.where(vm, tlog, -1e300), axis=1, keepdims=True) if valid_mask is not None else np.max(tlog, axis=1, keepdims=True)
    tilt = np.exp(np.clip(tlog - rmax, -700.0, 0.0))
    if valid_mask is not None:
        tilt_v = np.where(vm, tilt, 0.0)
        turn_avg = (tilt_v @ turn_kernel.T) / np.maximum(vm.astype(np.float64) @ turn_kernel.T, 1e-300)
    else:
        turn_avg = tilt @ turn_kernel.T
    p1_lat = _norm_rows(p0_norm * tilt)
    p1_turn_lat = _norm_rows(p0_norm * np.maximum(turn_avg, 1e-300))
    return p0_obs, _apply_psf_obs(p1_turn_lat, psf_kernel), _apply_psf_obs(p1_lat, psf_kernel)


def decompose_log_score_turn_and_register(
    physical_counts: np.ndarray, p0_lat: np.ndarray, rot_features: np.ndarray, beta: np.ndarray, *,
    psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
    turn_period_bp: float = 10.3, offsets_bp: np.ndarray | None = None, kernel_kind: str = "triangular",
) -> dict[str, Any]:
    """Exact algebraic decomposition ``g_i = g_turn_i + g_reg_i`` (error <= 1e-12)."""
    y = np.asarray(physical_counts, dtype=np.float64)
    if y.ndim != 2:
        raise ValueError(f"physical_counts must be 2-D (N, G), got shape {y.shape}")
    offs = np.arange(y.shape[1], dtype=np.float64) if offsets_bp is None else np.asarray(offsets_bp, dtype=np.float64)
    t_ker = build_turn_smoothing_matrix(offs, turn_period_bp=turn_period_bp, kind=kernel_kind)
    p0_obs, pt_obs, p1_obs = _turn_smoothed_p1(
        p0_lat, rot_features, beta, psf_kernel=psf_kernel, valid_mask=valid_mask, turn_kernel=t_ker
    )
    y_sum = np.sum(y, axis=1)
    ok = y_sum > 0.0
    y_norm = np.where(ok[:, None], y / np.maximum(y_sum[:, None], 1e-30), 0.0)
    lp0, lpt, lp1 = np.log(np.maximum(p0_obs, 1e-300)), np.log(np.maximum(pt_obs, 1e-300)), np.log(np.maximum(p1_obs, 1e-300))
    g_tot = np.where(ok, np.sum(y_norm * (lp1 - lp0), axis=1), np.nan)
    g_turn = np.where(ok, np.sum(y_norm * (lpt - lp0), axis=1), np.nan)
    g_reg = np.where(ok, np.sum(y_norm * (lp1 - lpt), axis=1), np.nan)
    w_tot = max(float(np.sum(y_sum[ok])), 1e-30)
    return {
        "g_total": g_tot, "g_turn": g_turn, "g_reg": g_reg,
        "mean_g": float(np.nanmean(g_tot)), "mean_g_turn": float(np.nanmean(g_turn)), "mean_g_reg": float(np.nanmean(g_reg)),
        "count_weighted_g": float(np.sum(y_sum[ok] * g_tot[ok]) / w_tot),
        "count_weighted_g_turn": float(np.sum(y_sum[ok] * g_turn[ok]) / w_tot),
        "count_weighted_g_reg": float(np.sum(y_sum[ok] * g_reg[ok]) / w_tot),
        "max_telescoping_error": float(np.max(np.abs(g_tot[ok] - (g_turn[ok] + g_reg[ok])))) if bool(np.any(ok)) else 0.0,
        "p0_obs": p0_obs, "p1_turn_obs": pt_obs, "p1_obs": p1_obs,
    }


def build_frame_h_window_and_mask(
    c_tss_a: float, c_tss_b: float, *, mode: str = "H1_midpoint",
    core_mask_inclusive: tuple[int, int] = (-35, 10),
    cds_intervals_a: Sequence[tuple[float, float]] = (), cds_intervals_b: Sequence[tuple[float, float]] = (),
    min_window_width_bp: int = 80, cds_in_homologous_coords: bool = False,
) -> dict[str, Any]:
    """Construct Frame-H homologous window (integer ``c_anchor``) & symmetric union hole mask."""
    ca, cb = float(c_tss_a), float(c_tss_b)
    c_mid, c_anchor, m_low = 0.5 * (ca + cb), int(math.floor(0.5 * (ca + cb))), str(mode).lower()
    if m_low in ("h1", "h1_midpoint", "midpoint"):
        win_lo, win_hi = c_mid + 20.0, c_mid + 160.0
    elif m_low in ("h2", "h2_intersected", "intersected"):
        win_lo, win_hi = max(ca, cb) + 20.0, min(ca, cb) + 160.0
    else:
        raise ValueError(f"Unknown Frame-H mode {mode!r}; expected 'H1_midpoint' or 'H2_intersected'")
    width = int(math.floor(win_hi) - math.ceil(win_lo)) + 1
    eligible = width >= int(min_window_width_bp)
    offs_hom = np.arange(math.ceil(win_lo), math.floor(win_hi) + 1.0, 1.0, dtype=np.float64) if eligible else np.empty(0)
    raw_cds = list(cds_intervals_a) + list(cds_intervals_b)
    cds_mid = [(float(s) - c_mid, float(e) - c_mid) for s, e in raw_cds] if cds_in_homologous_coords else raw_cds
    shift_ma = c_mid - float(c_anchor)
    cds_anc = [(float(s) - float(c_anchor), float(e) - float(c_anchor)) for s, e in raw_cds] if cds_in_homologous_coords else [(float(s) + shift_ma, float(e) + shift_ma) for s, e in raw_cds]
    holes_mid = build_promoter_holes_half_open(tss_rel_offsets_bp=(ca - c_mid, cb - c_mid), core_mask_inclusive=core_mask_inclusive, cds_intervals_rel_bp=cds_mid)
    holes_anc = build_promoter_holes_half_open(tss_rel_offsets_bp=(ca - float(c_anchor), cb - float(c_anchor)), core_mask_inclusive=core_mask_inclusive, cds_intervals_rel_bp=cds_anc)
    return {
        "mode": mode, "c_mid": c_mid, "c_anchor": c_anchor, "delta_tss_bp": cb - ca,
        "window_hom_bp": (win_lo, win_hi), "window_width_bp": max(width, 0), "eligible": eligible,
        "offsets_hom_bp": offs_hom, "offsets_rel_mid_bp": offs_hom - c_mid, "offsets_rel_anchor_bp": offs_hom - float(c_anchor),
        "tss_offset_a_rel_anchor": ca - float(c_anchor), "tss_offset_b_rel_anchor": cb - float(c_anchor),
        "union_holes_rel_mid": holes_mid, "union_holes_rel_anchor": holes_anc,
    }


def _pearson_ols_t(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    fin = np.isfinite(x) & np.isfinite(y)
    n = int(np.sum(fin))
    if n < 3:
        return 0.0, 0.0, 0.0
    xc, yc = x[fin] - float(np.mean(x[fin])), y[fin] - float(np.mean(y[fin]))
    vx, vy = float(np.dot(xc, xc)), float(np.dot(yc, yc))
    if vx <= 1e-24 or vy <= 1e-24:
        return 0.0, 0.0, 0.0
    cov = float(np.dot(xc, yc))
    r = float(np.clip(cov / math.sqrt(vx * vy), -1.0, 1.0))
    t_st = (math.copysign(float("inf"), r) if abs(r) >= 1.0 - 1e-15 else r * math.sqrt((n - 2.0) / max(1.0 - r * r, 1e-30)))
    return r, cov / vx, t_st


def score_frame_h_evolutionary_swap(
    *, offsets_bp: np.ndarray, y_counts_a: np.ndarray, y_counts_b: np.ndarray,
    p0_lat_a: np.ndarray, p0_lat_b: np.ndarray, rot_features_a: np.ndarray, rot_features_b: np.ndarray,
    beta: np.ndarray, psf_kernel_a: np.ndarray | None = None, psf_kernel_b: np.ndarray | None = None,
    valid_mask: np.ndarray | None = None, turn_period_bp: float = 10.3, kernel_kind: str = "triangular",
) -> dict[str, Any]:
    """Compute Objective 4 Frame-H Estimators (a) & (b') with exact 0.000e+00 on Placebo-1."""
    offs = np.asarray(offsets_bp, dtype=np.float64)
    ya, yb = np.asarray(y_counts_a, dtype=np.float64), np.asarray(y_counts_b, dtype=np.float64)
    if offs.ndim != 1 or ya.ndim != 2 or yb.shape != ya.shape or ya.shape[1] != offs.size:
        raise ValueError(f"Expected 2-D (N, G) counts matching offsets_bp ({offs.size},), got ya={ya.shape}, yb={yb.shape}")
    t_ker = build_turn_smoothing_matrix(offs, turn_period_bp=turn_period_bp, kind=kernel_kind)
    _, pt_a, p1_a = _turn_smoothed_p1(p0_lat_a, rot_features_a, beta, psf_kernel=psf_kernel_a, valid_mask=valid_mask, turn_kernel=t_ker)
    _, pt_ab, p1_ab = _turn_smoothed_p1(p0_lat_a, rot_features_b, beta, psf_kernel=psf_kernel_a, valid_mask=valid_mask, turn_kernel=t_ker)
    _, pt_b, p1_b = _turn_smoothed_p1(p0_lat_b, rot_features_b, beta, psf_kernel=psf_kernel_b, valid_mask=valid_mask, turn_kernel=t_ker)
    _, pt_ba, p1_ba = _turn_smoothed_p1(p0_lat_b, rot_features_a, beta, psf_kernel=psf_kernel_b, valid_mask=valid_mask, turn_kernel=t_ker)

    sa, sb = np.sum(ya, axis=1), np.sum(yb, axis=1)
    ok = (sa > 0.0) & (sb > 0.0)
    yna = np.where(ok[:, None], ya / np.maximum(sa[:, None], 1e-30), 0.0)
    ynb = np.where(ok[:, None], yb / np.maximum(sb[:, None], 1e-30), 0.0)

    la, lab = np.log(np.maximum(p1_a, 1e-300)), np.log(np.maximum(p1_ab, 1e-300))
    lb, lba = np.log(np.maximum(p1_b, 1e-300)), np.log(np.maximum(p1_ba, 1e-300))
    lta, ltab = np.log(np.maximum(pt_a, 1e-300)), np.log(np.maximum(pt_ab, 1e-300))
    ltb, ltba = np.log(np.maximum(pt_b, 1e-300)), np.log(np.maximum(pt_ba, 1e-300))
    dg_evo = np.where(ok, 0.5 * (np.sum(yna * (la - lab), axis=1) + np.sum(ynb * (lb - lba), axis=1)), np.nan)
    dg_turn = np.where(ok, 0.5 * (np.sum(yna * (lta - ltab), axis=1) + np.sum(ynb * (ltb - ltba), axis=1)), np.nan)
    dg_reg = np.where(ok, 0.5 * (np.sum(yna * ((la - lta) - (lab - ltab)), axis=1) + np.sum(ynb * ((lb - ltb) - (lba - ltba)), axis=1)), np.nan)

    mu1_a, mu1_ab, mu1_b, mu1_ba = p1_a @ offs, p1_ab @ offs, p1_b @ offs, p1_ba @ offs
    d_ab, d_ba = mu1_a - mu1_ab, mu1_b - mu1_ba
    dmu_swap = 0.5 * (d_ab - d_ba)
    ym_a, ym_b = np.where(ok, yna @ offs, np.nan), np.where(ok, ynb @ offs, np.nan)
    dy_obs = ym_a - ym_b
    swap_cov = np.where(ok, 0.5 * (d_ab * (ym_a - mu1_ab) + d_ba * (ym_b - mu1_ba)), np.nan)
    mae_red = np.where(ok, 0.5 * ((np.abs(ym_a - mu1_ab) - np.abs(ym_a - mu1_a)) + (np.abs(ym_b - mu1_ba) - np.abs(ym_b - mu1_b))), np.nan)
    r_bp, sl_bp, t_bp = _pearson_ols_t(dmu_swap[ok], dy_obs[ok])
    has_ok = bool(np.any(ok))
    return {
        "delta_g_evo": dg_evo, "delta_g_turn_evo": dg_turn, "delta_g_reg_evo": dg_reg,
        "mean_delta_g_evo": float(np.nanmean(dg_evo)) if has_ok else float("nan"),
        "mean_delta_g_turn_evo": float(np.nanmean(dg_turn)) if has_ok else float("nan"),
        "mean_delta_g_reg_evo": float(np.nanmean(dg_reg)) if has_ok else float("nan"),
        "delta_a_from_b_swap": d_ab, "delta_b_from_a_swap": d_ba, "delta_mu_swap_rot": dmu_swap, "delta_y_obs": dy_obs,
        "swap_residual_cov": swap_cov, "mean_swap_residual_cov": float(np.nanmean(swap_cov)) if has_ok else float("nan"),
        "mae_reduction_bp": mae_red, "mean_mae_reduction_bp": float(np.nanmean(mae_red)) if has_ok else float("nan"),
        "pearson_r_bprime": r_bp, "slope_bprime": sl_bp, "t_stat_bprime": t_bp, "n_valid_pairs": int(np.sum(ok)),
        "p1_a": p1_a, "p1_a_from_b": p1_ab, "p1_b": p1_b, "p1_b_from_a": p1_ba,
    }


def project_triad_helmert_rank2(vals_a: np.ndarray, vals_b: np.ndarray, vals_d: np.ndarray) -> dict[str, Any]:
    """Exact rank-2 orthogonal Helmert projection for hexaploid wheat A:B:D triads."""
    a, b, d = np.asarray(vals_a, dtype=np.float64), np.asarray(vals_b, dtype=np.float64), np.asarray(vals_d, dtype=np.float64)
    if a.shape != b.shape or a.shape != d.shape:
        raise ValueError(f"Triad arrays must share identical shape, got {a.shape}, {b.shape}, {d.shape}")
    s2, s6 = math.sqrt(2.0), math.sqrt(6.0)
    c_mat = np.array([[1.0 / s2, 0.0, -1.0 / s2], [1.0 / s6, -2.0 / s6, 1.0 / s6]], dtype=np.float64)
    return {"u1": (a - d) / s2, "u2": (a + d - 2.0 * b) / s6, "helmert_matrix": c_mat, "rank": 2}


def compute_allelic_observability_profile(
    offsets_bp: np.ndarray, snp_rel_offsets_bp: Sequence[float], *,
    frag_len_bp: int | Sequence[int] = 147, frag_len_weights: Sequence[float] | None = None,
    core_window_inclusive: tuple[int, int] = (-50, 15), target_window_inclusive: tuple[int, int] = (20, 160),
    unique_mask: np.ndarray | None = None,
) -> dict[str, Any]:
    """Zero-Core-SNP Frame-F1 filter and deterministic allelic observability ``O_allelic(u)``."""
    offs, snps = np.asarray(offsets_bp, dtype=np.float64), np.asarray(snp_rel_offsets_bp, dtype=np.float64)
    n_core = int(np.sum((snps >= float(core_window_inclusive[0])) & (snps <= float(core_window_inclusive[1]))))
    n_targ = int(np.sum((snps >= float(target_window_inclusive[0])) & (snps <= float(target_window_inclusive[1]))))
    lengths = np.array([int(frag_len_bp)], dtype=np.float64) if isinstance(frag_len_bp, (int, np.integer)) else np.asarray(frag_len_bp, dtype=np.float64)
    lw = np.full(lengths.size, 1.0 / float(lengths.size)) if frag_len_weights is None else _norm_rows(np.asarray(frag_len_weights, dtype=np.float64))
    if lw.shape != lengths.shape:
        raise ValueError(f"frag_len_weights shape {lw.shape} != frag_len_bp shape {lengths.shape}")
    o_al = np.zeros(offs.size, dtype=np.float64)
    if snps.size > 0:
        for fl, wt in zip(lengths.tolist(), lw.tolist()):
            o_al += float(wt) * np.any(np.abs(offs[:, None] - snps[None, :]) <= 0.5 * float(fl) + 1e-9, axis=1)
    if unique_mask is not None:
        um = np.asarray(unique_mask, dtype=bool)
        if um.shape != offs.shape:
            raise ValueError(f"unique_mask shape {um.shape} != offsets_bp shape {offs.shape}")
        o_al = np.where(um, o_al, 0.0)
    return {
        "offsets_bp": offs.copy(), "o_allelic": o_al, "observable_mask_80": o_al >= 0.80,
        "log_o_allelic": np.where(o_al > 0.0, np.log(np.maximum(o_al, 1e-300)), -np.inf),
        "n_core_snps": n_core, "n_target_snps": n_targ, "passes_zero_core_snp_filter": bool(n_core == 0 and n_targ >= 1),
    }


def evaluate_tier3_matched_group_aggregate(
    pred_delta_mu_swap: np.ndarray, y_mean_a: np.ndarray, y_mean_b: np.ndarray, *,
    group_size: int = 250, block_ids: Sequence[Any] | np.ndarray | None = None,
    match_covariates: np.ndarray | None = None,
) -> dict[str, Any]:
    """Tier-3 prospective matched-group aggregate diff-in-diff (top-G vs bottom-G predicted tilt)."""
    pred, ya, yb = np.asarray(pred_delta_mu_swap, dtype=np.float64), np.asarray(y_mean_a, dtype=np.float64), np.asarray(y_mean_b, dtype=np.float64)
    idx_ok = np.flatnonzero(np.isfinite(pred) & np.isfinite(ya) & np.isfinite(yb))
    g = min(int(group_size), int(idx_ok.size) // 2)
    if g < 2:
        raise ValueError(f"Insufficient finite loci ({idx_ok.size}) for Tier-3 matched-group diff-in-diff")
    order = idx_ok[np.argsort(pred[idx_ok], kind="mergesort")]
    g_neg, g_pos, dy = order[:g], order[-g:], ya - yb
    m_pos, m_neg = float(np.mean(dy[g_pos])), float(np.mean(dy[g_neg]))
    did = m_pos - m_neg
    se = math.sqrt(max(float(np.var(dy[g_pos], ddof=1) / g + np.var(dy[g_neg], ddof=1) / g), 1e-24))
    df = float(2 * g - 2)
    if block_ids is not None:
        sel = np.concatenate([g_pos, g_neg])
        sgn = np.concatenate([np.ones(g), -np.ones(g)])
        uniq_b, inv_b = np.unique(np.asarray(block_ids)[sel], return_inverse=True)
        n_b = int(uniq_b.size)
        if n_b >= 2:
            resid_i = np.where(sgn > 0.0, (dy[sel] - m_pos) / float(g), -(dy[sel] - m_neg) / float(g))
            bsum = np.bincount(inv_b, weights=resid_i, minlength=n_b)
            se, df = math.sqrt(max(float((n_b / (n_b - 1.0)) * np.dot(bsum, bsum)), 1e-24)), float(n_b - 1)
    t_st = did / max(se, 1e-24)
    max_smd = float("nan")
    if match_covariates is not None:
        c2 = np.asarray(match_covariates, dtype=np.float64)
        c2 = c2[:, None] if c2.ndim == 1 else c2
        max_smd = float(np.max(np.abs(np.mean(c2[g_pos], axis=0) - np.mean(c2[g_neg], axis=0)) / np.maximum(np.std(c2[idx_ok], axis=0), 1e-12)))
    return {
        "group_size": g, "diff_in_diff_bp": did, "mean_shift_top_group_bp": m_pos,
        "mean_shift_bottom_group_bp": m_neg, "se_bp": se, "df": df, "t_stat": t_st,
        "p_one_sided": float(t_dist.sf(t_st, df)), "p_two_sided": float(2.0 * t_dist.sf(abs(t_st), df)),
        "mde_80_bp": (float(norm.ppf(0.975)) + float(norm.ppf(0.80))) * se, "max_abs_covariate_smd": max_smd,
    }


def oracle_fail_broken_estimator_b(
    *, offsets_bp: np.ndarray, y_counts_a: np.ndarray, y_counts_b: np.ndarray,
    p0_obs_a: np.ndarray, p0_obs_b: np.ndarray, p1_obs_a: np.ndarray, p1_obs_b: np.ndarray,
) -> dict[str, Any]:
    """ORACLE_BROKEN: Wave-1 retired Estimator (b) that leaks shared baseline diff on Placebo-1."""
    offs = np.asarray(offsets_bp, dtype=np.float64)
    ya, yb = _norm_rows(np.asarray(y_counts_a, dtype=np.float64)), _norm_rows(np.asarray(y_counts_b, dtype=np.float64))
    mu0_a, mu0_b = _norm_rows(p0_obs_a) @ offs, _norm_rows(p0_obs_b) @ offs
    mu1_a, mu1_b = _norm_rows(p1_obs_a) @ offs, _norm_rows(p1_obs_b) @ offs
    d_rot, d_res = (mu1_a - mu0_a) - (mu1_b - mu0_b), (ya @ offs - yb @ offs) - (mu0_a - mu0_b)
    r, sl, t_st = _pearson_ols_t(d_rot, d_res)
    return {
        "oracle_broken": True, "oracle_tag": "ORACLE_FAIL_BROKEN_ESTIMATOR_B",
        "delta_mu_rot_broken": d_rot, "delta_e_obs_broken": d_res, "pearson_r": r, "slope": sl, "t_stat": t_st,
    }


def oracle_fail_naive_tss_relative(
    *, offsets_bp: np.ndarray, y_counts_a: np.ndarray, y_counts_b: np.ndarray,
    p0_obs_a: np.ndarray, p0_obs_b: np.ndarray, p1_obs_a: np.ndarray, p1_obs_b: np.ndarray,
    delta_tss_bp: np.ndarray,
) -> dict[str, Any]:
    """ORACLE_BROKEN: Theorem 1.1 naive TSS-relative subtraction without Frame-H alignment."""
    offs, dt = np.asarray(offsets_bp, dtype=np.float64), np.asarray(delta_tss_bp, dtype=np.float64)
    ya, yb = _norm_rows(np.asarray(y_counts_a, dtype=np.float64)), _norm_rows(np.asarray(y_counts_b, dtype=np.float64))
    mu0_a, mu0_b = _norm_rows(p0_obs_a) @ offs, _norm_rows(p0_obs_b) @ offs
    mu1_a, mu1_b = _norm_rows(p1_obs_a) @ offs, _norm_rows(p1_obs_b) @ offs
    d_obs_tss = (yb @ offs - dt) - (ya @ offs)
    d_pred_tss = ((mu1_b - dt) - (mu0_b - dt)) - (mu1_a - mu0_a)
    r, sl, t_st = _pearson_ols_t(d_pred_tss, d_obs_tss)
    g_a = np.sum(ya * (np.log(np.maximum(p1_obs_a, 1e-300)) - np.log(np.maximum(p0_obs_a, 1e-300))), axis=1)
    g_b = np.sum(yb * (np.log(np.maximum(p1_obs_b, 1e-300)) - np.log(np.maximum(p0_obs_b, 1e-300))), axis=1)
    return {
        "oracle_broken": True, "oracle_tag": "ORACLE_FAIL_NAIVE_TSS_RELATIVE",
        "delta_d_tss_obs": d_obs_tss, "delta_pred_tss": d_pred_tss, "pearson_r": r, "slope": sl,
        "t_stat": t_st, "mean_spurious_mrot_vs_mtrack_nats": float(np.mean(g_b - g_a)),
    }


__all__ = [
    "build_baseline_design_tensors", "build_frame_h_window_and_mask", "build_psf_matrix",
    "build_turn_smoothing_matrix", "compute_allelic_observability_profile",
    "decompose_log_score_turn_and_register", "evaluate_tier3_matched_group_aggregate",
    "fit_baseline_p0", "fit_rotational_beta", "oracle_fail_broken_estimator_b",
    "oracle_fail_naive_tss_relative", "predict_baseline_p0", "predict_rotational_p1",
    "project_triad_helmert_rank2", "score_frame_h_evolutionary_swap",
]
