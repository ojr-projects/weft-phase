"""Transfer-Kernel-Matched Multi-Sideband (KM-Whittle) Incoherent Rotational Power.

Implements the unbiased incoherent 10.3 bp rotational power estimators and coding
sentinels for ``investigations/tree_of_life/pos_lab/`` following:
- ``docs/mega_investigation/core_04_translational_positioning_and_deconvolution.md`` (§1.2–§1.4)
- ``docs/mega_investigation/core_08_verification_and_feasibility_audit.md`` (Synergy S2, Conflict C6)
- ``core_method_synthesis.md`` (§3 positioning cautions: linear vs nonnegative contrast,
  expected-power vs expected-log Jensen bias diagnostic, strict positivity floor guard).

Zero bare ``assert`` statements so ``python3 -O`` runs cleanly.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import nnls

from investigations.tree_of_life.pos_lab.masking_gls import (
    F0_TARGET,
    PrefixSumMultiHoleGLS,
    StftProfileResult,
    _clip_holes_to_window,
    _default_stft_offsets,
    _local_stft_tau,
    base_coordinates,
    holes_to_step_mask,
    mask_to_hole_runs,
    step_coordinates,
    stft_profile_multi_hole,
)

# Balanced multi-sideband frequency grids (bp^-1) cleanly outside 10.3 bp mainlobe & 3 bp harmonic
KM6_SIDEBANDS: tuple[float, ...] = (0.045, 0.058, 0.073, 0.122, 0.143, 0.170)
KM8_SIDEBANDS: tuple[float, ...] = (0.040, 0.051, 0.062, 0.074, 0.122, 0.140, 0.162, 0.185)

# 2 / 3 / 6 / 9 bp harmonic coding & dinucleotide-repeat sentinels
CODING_SENTINEL_PERIODS_BP: tuple[float, ...] = (2.0, 3.0, 6.0, 9.0)
CODING_SENTINEL_FREQS: tuple[float, ...] = tuple(1.0 / p for p in CODING_SENTINEL_PERIODS_BP)

# Legacy clipped-Hann sidebands (translational.rs:370) — broken calibration reference ONLY
LEGACY_SIDEBANDS: tuple[float, ...] = (1.0 / 7.5, 1.0 / 15.0)
ORACLE_BROKEN_LEGACY_TAG: str = "ORACLE_BROKEN_LEGACY"


@dataclass(frozen=True)
class KMWeightsResult:
    """Transfer-kernel-matched sideband weights for one window or a G-point STFT grid."""

    freqs_sb: np.ndarray              # (M,) float64
    alpha_km: np.ndarray              # (M,) or (G, M) curvature-cancelling weights
    alpha_nonneg: np.ndarray          # (M,) or (G, M) strictly nonnegative weights (sum=1)
    kernel_mismatch_km: np.ndarray    # scalar float64 or (G,) residual basis mismatch
    kernel_mismatch_nonneg: np.ndarray
    alpha_km_l2_sq: np.ndarray        # scalar float64 or (G,) ||alpha_km||_2^2
    alpha_nonneg_l2_sq: np.ndarray    # scalar float64 or (G,) ||alpha_nonneg||_2^2
    basis_names: tuple[str, ...]
    valid_mask: np.ndarray            # bool scalar or (G,)
    signal_gain_km: np.ndarray | None = None      # exact f0 transfer gain g0 - alpha_km.g_sb
    signal_gain_nonneg: np.ndarray | None = None  # exact f0 transfer gain g0 - alpha_nn.g_sb


@dataclass(frozen=True)
class IncohContrastResult:
    """Comparison bundle: floor-guarded KM log-ratio, unbiased KM linear, and nonnegative."""

    km_log_ratio: np.ndarray           # log(P0_norm / max(S_bg_km, floor))
    km_linear: np.ndarray              # (V0 / V0_ref) * (P0_norm - S_bg_km)
    km_linear_norm: np.ndarray         # P0_norm - S_bg_km (unit-L2 scale)
    nonnegative_linear: np.ndarray     # (V0 / V0_ref) * (P0_norm - S_bg_nonneg)
    nonnegative_log_ratio: np.ndarray  # log(P0_norm / S_bg_nonneg_safe)
    s_bg_km_raw: np.ndarray            # raw signed alpha_km . P_sb_norm
    s_bg_km_safe: np.ndarray           # floor-guarded background denominator
    s_bg_nonneg: np.ndarray            # nonnegative alpha_nonneg . P_sb_norm
    bg_floor_triggered: np.ndarray     # bool array flagging Conflict C6 safety floor
    jensen_log_bias_est: np.ndarray    # estimated E[log(P0/S_bg)] - log(E[P0]/E[S_bg])
    kernel_mismatch_km: np.ndarray
    kernel_mismatch_nonneg: np.ndarray
    p0_invalid_triggered: np.ndarray   # bool array flagging NaN / +-inf / <=0 p0_norm


@dataclass(frozen=True)
class CodingSentinelResult:
    """2 / 3 / 6 / 9 bp harmonic sentinel against exon/coding & microsatellite leakage."""

    sentinel_freqs: np.ndarray
    sentinel_periods_bp: np.ndarray
    p_f0: np.ndarray
    p_sentinels: np.ndarray            # (..., 4)
    ratios: np.ndarray                 # (..., 4) p_sentinel / max(p_f0, eps)
    coding_sentinel_ratio: np.ndarray  # max over {2, 3, 6, 9} bp
    coding_3bp_ratio: np.ndarray       # p_3bp / max(p_f0, eps)
    flagged_coding_or_repeat: np.ndarray


@dataclass(frozen=True)
class LegacyIncohResult:
    """ORACLE_BROKEN_LEGACY clipped-Hann estimator (translational.rs:370, 660-661)."""

    oracle_tag: str
    delta_p_incoh: np.ndarray


def get_sideband_freqs(mode: str = "km8") -> np.ndarray:
    """Return registered multi-sideband frequencies for ``'km6'`` or ``'km8'``."""
    key = str(mode).lower()
    if key == "km6":
        return np.asarray(KM6_SIDEBANDS, dtype=np.float64)
    if key == "km8":
        return np.asarray(KM8_SIDEBANDS, dtype=np.float64)
    raise ValueError(f"Unknown KM mode {mode!r}; expected 'km6' or 'km8'")


def compute_transfer_kernel(
    projectors: np.ndarray,
    t_coords: np.ndarray,
    *,
    n_grid: int = 1024,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact L2-normalized frequency transfer kernels ``K_k(f) = |H_k(f)|^2``.

    ``H_k(f) = sum_s p_k_norm(s) * exp(+2j * pi * f * t_s)`` evaluated on the midpoint
    grid ``f in (-0.5, 0.5)``, matching ``E[|z_k|^2 / V_k] = integral K_k(f) S(f) df``.
    """
    P = np.asarray(projectors, dtype=np.complex128)
    t = np.asarray(t_coords, dtype=np.float64)
    if P.ndim != 2 or P.shape[1] != t.size:
        raise ValueError(f"projectors shape {P.shape} incompatible with t_coords len {t.size}")
    ng = int(n_grid)
    if ng < 128:
        raise ValueError(f"n_grid must be >= 128, got {ng}")

    norms = np.sqrt(np.sum(P.real ** 2 + P.imag ** 2, axis=1))
    P_norm = np.zeros_like(P)
    pos = norms > 0.0
    P_norm[pos] = P[pos] / norms[pos, None]

    f_grid = -0.5 + (np.arange(ng, dtype=np.float64) + 0.5) / ng
    # E[q, s] = exp(+2j * pi * f_q * t_s) -> H = P_norm @ E^T
    E = np.exp(2j * np.pi * t[:, None] * f_grid[None, :])  # (W, ng)
    H = P_norm @ E  # (K, ng)
    K_mat = H.real ** 2 + H.imag ** 2
    return f_grid, K_mat


def _psd_basis_matrix(f_grid: np.ndarray, *, include_odd_ma1: bool = True) -> tuple[np.ndarray, tuple[str, ...]]:
    """Build smooth background PSD basis spanning white, complex MA(1), 1/f, and 1/f^2."""
    abs_f = np.maximum(np.abs(f_grid), 1e-12)
    rows = [
        np.ones_like(f_grid),
        np.cos(2.0 * np.pi * f_grid),
    ]
    names = ["white", "cos_ma1"]
    if include_odd_ma1:
        rows.append(np.sin(2.0 * np.pi * f_grid))
        names.append("sin_ma1")
    rows.append(1.0 / abs_f)
    rows.append(1.0 / (abs_f * abs_f))
    names.extend(["inv_f1", "inv_f2"])
    return np.vstack(rows), tuple(names)


def solve_km_sideband_weights(
    projectors_f0_and_sb: np.ndarray,
    t_coords: np.ndarray,
    freqs_sb: Sequence[float] | np.ndarray,
    *,
    f0: float = F0_TARGET,
    ridge: float = 1e-8,
    include_odd_ma1: bool = True,
    n_grid: int = 1024,
) -> KMWeightsResult:
    """Solve exact curvature-cancelling ``alpha_km`` and nonnegative ``alpha_nonneg``.

    ``projectors_f0_and_sb`` has shape ``(1 + M, W)`` with row 0 at ``f0`` and rows
    ``1..M`` at ``freqs_sb``. Row-normalizes the background basis matrix so white,
    MA(1), 1/f, and 1/f^2 constraints are equally scaled, then solves:
    - ``alpha_km`` via mild-ridge minimum-norm ``B_sb^T (B_sb B_sb^T + ridge*I)^{-1} b0``
    - ``alpha_nonneg`` via ``nnls`` with sum-to-1 white-noise normalization.
    """
    f_sb = np.asarray(freqs_sb, dtype=np.float64)
    M = int(f_sb.size)
    P = np.asarray(projectors_f0_and_sb, dtype=np.complex128)
    if P.shape[0] != 1 + M:
        raise ValueError(f"Expected 1 + M = {1 + M} projector rows, got {P.shape[0]}")
    if ridge < 0.0 or not math.isfinite(ridge):
        raise ValueError(f"ridge must be finite >= 0, got {ridge}")

    f_grid, K_mat = compute_transfer_kernel(P, t_coords, n_grid=n_grid)
    phi, basis_names = _psd_basis_matrix(f_grid, include_odd_ma1=include_odd_ma1)
    # B[r, k] = (1 / N_grid) sum_q phi_r(f_q) K_k(f_q)
    B = (phi @ K_mat.T) / float(f_grid.size)  # (R, 1 + M)
    b0 = B[:, 0]
    B_sb = B[:, 1:]

    # Row-normalize by ||[b0, B_sb]||_2 per basis function so all R regimes have unit weight
    row_scale = np.maximum(np.linalg.norm(B, axis=1), 1e-12)
    b0_n = b0 / row_scale
    B_sb_n = B_sb / row_scale[:, None]

    # Exact minimum-norm / mild-ridge curvature-cancelling weights (R x R linear system)
    R = B_sb_n.shape[0]
    gram_r = B_sb_n @ B_sb_n.T + float(ridge) * np.eye(R, dtype=np.float64)
    try:
        alpha_km = B_sb_n.T @ np.linalg.solve(gram_r, b0_n)
    except np.linalg.LinAlgError:
        alpha_km = np.linalg.lstsq(B_sb_n, b0_n, rcond=None)[0]

    # Nonnegative contrast (core_method_synthesis.md §3): upweight white row for sum~1
    A_nn = np.vstack([B_sb_n, np.full((1, M), 5.0, dtype=np.float64)])
    y_nn = np.concatenate([b0_n, np.array([5.0], dtype=np.float64)])
    if ridge > 0.0:
        A_nn = np.vstack([A_nn, math.sqrt(float(ridge)) * np.eye(M, dtype=np.float64)])
        y_nn = np.concatenate([y_nn, np.zeros(M, dtype=np.float64)])
    alpha_nn, _ = nnls(A_nn, y_nn)
    nn_sum = float(np.sum(alpha_nn))
    if nn_sum > 1e-12:
        alpha_nn = alpha_nn / nn_sum
    else:
        alpha_nn = np.full(M, 1.0 / M, dtype=np.float64)

    mis_km = float(np.linalg.norm(B_sb_n @ alpha_km - b0_n))
    mis_nn = float(np.linalg.norm(B_sb_n @ alpha_nn - b0_n))
    # Exact unit-amplitude f0 signal transfer gain g_k(f0) = 0.25 * (|H_k(+f0)|^2 + |H_k(-f0)|^2)
    norms = np.sqrt(np.sum(P.real ** 2 + P.imag ** 2, axis=1))
    P_unit = np.zeros_like(P)
    pos = norms > 0.0
    P_unit[pos] = P[pos] / norms[pos, None]
    t = np.asarray(t_coords, dtype=np.float64)
    hp = P_unit @ np.exp(2j * np.pi * float(f0) * t)
    hm = P_unit @ np.exp(-2j * np.pi * float(f0) * t)
    g_f0 = 0.25 * (hp.real ** 2 + hp.imag ** 2 + hm.real ** 2 + hm.imag ** 2)
    sg_km = float(g_f0[0] - np.dot(alpha_km, g_f0[1:]))
    sg_nn = float(g_f0[0] - np.dot(alpha_nn, g_f0[1:]))
    return KMWeightsResult(
        freqs_sb=f_sb,
        alpha_km=alpha_km,
        alpha_nonneg=alpha_nn,
        kernel_mismatch_km=np.asarray(mis_km, dtype=np.float64),
        kernel_mismatch_nonneg=np.asarray(mis_nn, dtype=np.float64),
        alpha_km_l2_sq=np.asarray(float(np.sum(alpha_km ** 2)), dtype=np.float64),
        alpha_nonneg_l2_sq=np.asarray(float(np.sum(alpha_nn ** 2)), dtype=np.float64),
        basis_names=basis_names,
        valid_mask=np.asarray(True, dtype=bool),
        signal_gain_km=np.asarray(sg_km, dtype=np.float64),
        signal_gain_nonneg=np.asarray(sg_nn, dtype=np.float64),
    )


def solve_km_weights_for_stft(
    *,
    half_win: int = 250,
    is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    offsets: np.ndarray | None = None,
    stft_half_w: float = 40.0,
    taper: str = "hann",
    nw: float = 1.0,
    mode: str = "km8",
    f0: float = F0_TARGET,
    ridge: float = 1e-8,
    include_odd_ma1: bool = True,
    n_grid: int = 1024,
    min_steps: int = 15,
    min_valid_frac: float = 0.35,
    max_cond_g2: float = 10.0,
) -> KMWeightsResult:
    """Precompute geometry-matched KM & nonnegative weights across an STFT offset grid.

    Caches identical local hole patterns across offsets (all unmasked interior offsets
    share ONE kernel solve, making 201-offset ``±500 bp`` grids instantaneous!).
    """
    f_sb = get_sideband_freqs(mode)
    f_all = np.concatenate(([float(f0)], f_sb))
    M = int(f_sb.size)
    t_all = step_coordinates(half_win=half_win, is_half=is_half)
    b_all = base_coordinates(half_win=half_win, is_half=is_half)
    l_step = t_all.size
    offs = _default_stft_offsets(half_win, stft_half_w) if offsets is None else np.asarray(offsets, dtype=np.float64)
    G = offs.size

    tau = _local_stft_tau(is_half=is_half, stft_half_w=stft_half_w)
    win_len = tau.size
    gls = PrefixSumMultiHoleGLS(tau, f_all, taper=taper, nw=nw)
    global_holes = mask_to_hole_runs(holes_to_step_mask(b_all, holes))
    t0_global = float(t_all[0])

    alpha_km = np.full((G, M), np.nan, dtype=np.float64)
    alpha_nn = np.full((G, M), np.nan, dtype=np.float64)
    mis_km = np.full(G, np.nan, dtype=np.float64)
    mis_nn = np.full(G, np.nan, dtype=np.float64)
    l2_km = np.full(G, np.nan, dtype=np.float64)
    l2_nn = np.full(G, np.nan, dtype=np.float64)
    sg_km = np.full(G, np.nan, dtype=np.float64)
    sg_nn = np.full(G, np.nan, dtype=np.float64)
    valid = np.zeros(G, dtype=bool)
    basis_names: tuple[str, ...] = ()

    cache: dict[tuple[tuple[int, int], ...], KMWeightsResult | None] = {}
    for gi, xg in enumerate(offs):
        start_idx = int(round(xg + float(tau[0]) - t0_global))
        loc_holes = tuple(_clip_holes_to_window(global_holes, start_idx, win_len, l_step))
        if loc_holes not in cache:
            P, _, v_ok, _ = gls.build_projectors(
                loc_holes,
                min_steps=min_steps,
                min_valid_frac=min_valid_frac,
                max_cond_g2=max_cond_g2,
            )
            if bool(np.all(v_ok)):
                cache[loc_holes] = solve_km_sideband_weights(
                    P,
                    tau,
                    f_sb,
                    f0=f0,
                    ridge=ridge,
                    include_odd_ma1=include_odd_ma1,
                    n_grid=n_grid,
                )
            else:
                cache[loc_holes] = None
        cached = cache[loc_holes]
        if cached is not None:
            alpha_km[gi] = cached.alpha_km
            alpha_nn[gi] = cached.alpha_nonneg
            mis_km[gi] = float(cached.kernel_mismatch_km)
            mis_nn[gi] = float(cached.kernel_mismatch_nonneg)
            l2_km[gi] = float(cached.alpha_km_l2_sq)
            l2_nn[gi] = float(cached.alpha_nonneg_l2_sq)
            sg_km[gi] = float(cached.signal_gain_km) if cached.signal_gain_km is not None else np.nan
            sg_nn[gi] = float(cached.signal_gain_nonneg) if cached.signal_gain_nonneg is not None else np.nan
            valid[gi] = True
            basis_names = cached.basis_names

    if not basis_names:
        _, basis_names = _psd_basis_matrix(np.array([0.1]), include_odd_ma1=include_odd_ma1)

    return KMWeightsResult(
        freqs_sb=f_sb,
        alpha_km=alpha_km,
        alpha_nonneg=alpha_nn,
        kernel_mismatch_km=mis_km,
        kernel_mismatch_nonneg=mis_nn,
        alpha_km_l2_sq=l2_km,
        alpha_nonneg_l2_sq=l2_nn,
        basis_names=basis_names,
        valid_mask=valid,
        signal_gain_km=sg_km,
        signal_gain_nonneg=sg_nn,
    )


def compute_km_incoh_contrast(
    p0_norm: float | np.ndarray,
    p_sb_norm: np.ndarray,
    weights: KMWeightsResult,
    *,
    v_gain_f0: float | np.ndarray | None = None,
    v_ref_f0: float | None = None,
    floor_frac: float = 0.05,
    n_eff: float | np.ndarray | None = None,
    p0_var: float | np.ndarray | None = None,
    s_bg_var: float | np.ndarray | None = None,
    eps: float = 1e-30,
) -> IncohContrastResult:
    """Evaluate floor-guarded KM log-ratio, unbiased KM linear, and nonnegative contrasts.

    Enforces the Conflict C6 safety guard ``max(S_bg_km, floor_frac * mean_sb, eps)``
    for valid positive ``p0_norm`` and returns ``NaN`` with ``p0_invalid_triggered=True``
    whenever ``p0_norm`` is ``NaN``, ``+-inf``, or ``<= 0.0``.
    """
    p0 = np.asarray(p0_norm, dtype=np.float64)
    psb = np.asarray(p_sb_norm, dtype=np.float64)
    akm = np.asarray(weights.alpha_km, dtype=np.float64)
    ann = np.asarray(weights.alpha_nonneg, dtype=np.float64)
    if psb.shape[-1] != akm.shape[-1]:
        raise ValueError(f"Sideband count {psb.shape[-1]} != weights count {akm.shape[-1]}")

    psb_fin = np.all(np.isfinite(psb), axis=-1)
    psb_safe = np.where(np.isfinite(psb), psb, 0.0)
    s_bg_km_raw = np.where(psb_fin, np.sum(akm * psb_safe, axis=-1), np.nan)
    s_bg_nn_raw = np.where(psb_fin, np.sum(ann * psb_safe, axis=-1), np.nan)
    mean_sb = np.mean(np.where(np.isfinite(psb) & (psb > 0.0), psb, 0.0), axis=-1)

    floor_val = np.maximum(float(floor_frac) * mean_sb, float(eps))
    # Trigger guard whenever signed S_bg <= floor or non-finite (also when mean_sb == 0)
    triggered = (~np.isfinite(s_bg_km_raw)) | (s_bg_km_raw <= floor_val) | (mean_sb <= float(eps))
    s_bg_km_safe = np.maximum(np.where(triggered, floor_val, s_bg_km_raw), float(eps))
    s_bg_nn_safe = np.maximum(np.where(np.isfinite(s_bg_nn_raw), s_bg_nn_raw, floor_val), floor_val)

    geom_valid = np.asarray(weights.valid_mask, dtype=bool)
    p0_invalid = (~np.isfinite(p0)) | (p0 <= 0.0)
    p0_invalid_flag = np.where(geom_valid, p0_invalid, False)
    ok_p0 = geom_valid & (~p0_invalid)
    p0_safe = np.where(ok_p0, p0, 1.0)

    km_log = np.where(ok_p0, np.log(p0_safe / s_bg_km_safe), np.nan)
    nn_log = np.where(ok_p0, np.log(p0_safe / s_bg_nn_safe), np.nan)
    km_lin_norm = np.where(ok_p0, p0_safe - s_bg_km_raw, np.nan)
    nn_lin_norm = np.where(ok_p0, p0_safe - s_bg_nn_raw, np.nan)

    if v_gain_f0 is not None and v_ref_f0 is not None and float(v_ref_f0) > 0.0:
        v_scale = np.asarray(v_gain_f0, dtype=np.float64) / float(v_ref_f0)
        if weights.signal_gain_km is not None:
            sg_k = np.asarray(weights.signal_gain_km, dtype=np.float64)
            scale_km = np.where(np.isfinite(sg_k) & (sg_k > 1e-6), 1.0 / (sg_k * float(v_ref_f0)), v_scale)
        else:
            scale_km = v_scale
        if weights.signal_gain_nonneg is not None:
            sg_n = np.asarray(weights.signal_gain_nonneg, dtype=np.float64)
            scale_nn = np.where(np.isfinite(sg_n) & (sg_n > 1e-6), 1.0 / (sg_n * float(v_ref_f0)), v_scale)
        else:
            scale_nn = v_scale
    else:
        scale_km = np.ones_like(p0, dtype=np.float64)
        scale_nn = scale_km
    km_lin = np.where(ok_p0, scale_km * km_lin_norm, np.nan)
    nn_lin = np.where(ok_p0, scale_nn * nn_lin_norm, np.nan)

    # 2nd-order Jensen bias estimate: E[log(P0/S_bg)] - log(E[P0]/E[S_bg])
    if p0_var is not None and s_bg_var is not None:
        v0 = np.asarray(p0_var, dtype=np.float64)
        vb = np.asarray(s_bg_var, dtype=np.float64)
        jensen = 0.5 * (vb / (s_bg_km_safe ** 2) - v0 / (p0_safe ** 2))
    elif n_eff is not None:
        ne = np.asarray(n_eff, dtype=np.float64)
        ne_ok = np.isfinite(ne) & (ne > 0.0)
        jensen = np.where(
            ne_ok,
            0.5 * (np.asarray(weights.alpha_km_l2_sq, dtype=np.float64) - 1.0) / np.where(ne_ok, ne, 1.0),
            np.nan,
        )
    else:
        jensen = np.full_like(km_log, np.nan, dtype=np.float64)
    jensen = np.where(ok_p0, jensen, np.nan)

    return IncohContrastResult(
        km_log_ratio=km_log,
        km_linear=km_lin,
        km_linear_norm=km_lin_norm,
        nonnegative_linear=nn_lin,
        nonnegative_log_ratio=nn_log,
        s_bg_km_raw=s_bg_km_raw,
        s_bg_km_safe=s_bg_km_safe,
        s_bg_nonneg=s_bg_nn_raw,
        bg_floor_triggered=np.where(geom_valid, triggered, False),
        jensen_log_bias_est=jensen,
        kernel_mismatch_km=weights.kernel_mismatch_km,
        kernel_mismatch_nonneg=weights.kernel_mismatch_nonneg,
        p0_invalid_triggered=p0_invalid_flag,
    )


def compute_paired_km_log_ratio(
    p0_ev: float | np.ndarray,
    p_sb_ev: np.ndarray,
    p0_tw: float | np.ndarray,
    p_sb_tw: np.ndarray,
    weights: KMWeightsResult,
    *,
    floor_frac: float = 0.05,
    n_eff: float | np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Scale-invariant paired event-minus-twin KM-Whittle contrast (core_04 §1.3)."""
    ev = compute_km_incoh_contrast(p0_ev, p_sb_ev, weights, floor_frac=floor_frac, n_eff=n_eff)
    tw = compute_km_incoh_contrast(p0_tw, p_sb_tw, weights, floor_frac=floor_frac, n_eff=n_eff)
    return {
        "q_km_log": ev.km_log_ratio - tw.km_log_ratio,
        "q_nonneg_log": ev.nonnegative_log_ratio - tw.nonnegative_log_ratio,
        "delta_km_linear_norm": ev.km_linear_norm - tw.km_linear_norm,
        "delta_km_linear": ev.km_linear - tw.km_linear,
        "bg_floor_triggered": ev.bg_floor_triggered | tw.bg_floor_triggered,
        "p0_invalid_triggered": ev.p0_invalid_triggered | tw.p0_invalid_triggered,
    }


def compute_coding_sentinel(
    p_f0_norm: float | np.ndarray,
    p_sentinels_norm: np.ndarray,
    *,
    flag_threshold: float = 1.5,
    eps: float = 1e-30,
) -> CodingSentinelResult:
    """Evaluate 2 / 3 / 6 / 9 bp harmonic coding & repeat sentinel ratio vs 10.3 bp."""
    p0 = np.asarray(p_f0_norm, dtype=np.float64)
    ps = np.asarray(p_sentinels_norm, dtype=np.float64)
    if ps.shape[-1] != 4:
        raise ValueError(f"Expected 4 sentinel frequencies (2, 3, 6, 9 bp), got shape {ps.shape}")
    denom = np.maximum(np.where(np.isfinite(p0), p0, float(eps)), float(eps))
    ratios = ps / denom[..., None]
    any_fin = np.any(np.isfinite(ratios), axis=-1)
    safe_r = np.where(np.isfinite(ratios), ratios, -np.inf)
    max_ratio = np.where(any_fin, np.max(safe_r, axis=-1), np.nan)
    r_3bp = ratios[..., 1]
    flagged = np.where(np.isfinite(max_ratio), max_ratio >= float(flag_threshold), False)
    return CodingSentinelResult(
        sentinel_freqs=np.asarray(CODING_SENTINEL_FREQS, dtype=np.float64),
        sentinel_periods_bp=np.asarray(CODING_SENTINEL_PERIODS_BP, dtype=np.float64),
        p_f0=p0,
        p_sentinels=ps,
        ratios=ratios,
        coding_sentinel_ratio=max_ratio,
        coding_3bp_ratio=r_3bp,
        flagged_coding_or_repeat=flagged,
    )


def legacy_delta_p_incoh(
    p0_norm: float | np.ndarray,
    p_7p5_norm: float | np.ndarray,
    p_15p0_norm: float | np.ndarray,
) -> LegacyIncohResult:
    """ORACLE_BROKEN_LEGACY clipped-Hann estimator (translational.rs:370, 660-661).

    Retained strictly as an oracle-fail comparator to verify that the legacy equal-weight
    ``(1/7.5, 1/15.0)`` clipped-Hann formula suffers severe core attenuation and colored /
    poly-T / masked-centroid bias while ``KM-8`` stays calibrated.
    """
    p0 = np.asarray(p0_norm, dtype=np.float64)
    p1 = np.asarray(p_7p5_norm, dtype=np.float64)
    p2 = np.asarray(p_15p0_norm, dtype=np.float64)
    return LegacyIncohResult(
        oracle_tag=ORACLE_BROKEN_LEGACY_TAG,
        delta_p_incoh=p0 - 0.5 * (p1 + p2),
    )


def stft_km_incoh_profile(
    seqs_or_signals: Sequence[str] | np.ndarray,
    *,
    half_win: int = 250,
    is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    channel: str = "WW-SS",
    w12: Sequence[complex] | np.ndarray | None = None,
    conjugate_weights: bool = True,
    offsets: np.ndarray | None = None,
    stft_half_w: float = 40.0,
    taper: str = "hann",
    nw: float = 1.0,
    mode: str = "km8",
    f0: float = F0_TARGET,
    ridge: float = 1e-8,
    include_odd_ma1: bool = True,
    include_coding_sentinel: bool = True,
    include_legacy_oracle: bool = False,
    floor_frac: float = 0.05,
    coding_flag_threshold: float = 1.5,
    min_steps: int = 15,
    min_valid_frac: float = 0.35,
    max_cond_g2: float = 10.0,
    return_per_event: bool = False,
    compute_composition: bool = False,
) -> dict[str, object]:
    """One-stop multi-hole STFT + KM-Whittle + coding sentinel profile pipeline."""
    f_sb = get_sideband_freqs(mode)
    M = int(f_sb.size)
    freq_parts = [np.array([float(f0)], dtype=np.float64), f_sb]
    sent_slice: slice | None = None
    leg_slice: slice | None = None
    cursor = 1 + M
    if include_coding_sentinel:
        freq_parts.append(np.asarray(CODING_SENTINEL_FREQS, dtype=np.float64))
        sent_slice = slice(cursor, cursor + 4)
        cursor += 4
    if include_legacy_oracle:
        freq_parts.append(np.asarray(LEGACY_SIDEBANDS, dtype=np.float64))
        leg_slice = slice(cursor, cursor + 2)
        cursor += 2
    freqs_all = np.concatenate(freq_parts)

    stft = stft_profile_multi_hole(
        seqs_or_signals,
        half_win=half_win,
        is_half=is_half,
        holes=holes,
        per_event_holes=per_event_holes,
        channel=channel,
        w12=w12,
        conjugate_weights=conjugate_weights,
        freqs=freqs_all,
        offsets=offsets,
        stft_half_w=stft_half_w,
        taper=taper,
        nw=nw,
        min_steps=min_steps,
        min_valid_frac=min_valid_frac,
        max_cond_g2=max_cond_g2,
        return_per_event=return_per_event,
        compute_composition=compute_composition,
    )
    weights = solve_km_weights_for_stft(
        half_win=half_win,
        is_half=is_half,
        holes=holes,
        offsets=stft.offsets,
        stft_half_w=stft_half_w,
        taper=taper,
        nw=nw,
        mode=mode,
        f0=f0,
        ridge=ridge,
        include_odd_ma1=include_odd_ma1,
        min_steps=min_steps,
        min_valid_frac=min_valid_frac,
        max_cond_g2=max_cond_g2,
    )

    p0_var = None
    s_bg_var = None
    if return_per_event and stft.p_per_event_norm is not None and stft.n_events >= 2:
        p0_ev = stft.p_per_event_norm[:, :, 0]
        psb_ev = stft.p_per_event_norm[:, :, 1 : 1 + M]
        s_bg_ev = np.sum(psb_ev * weights.alpha_km[None, :, :], axis=-1)
        n_g = p0_ev.shape[1]
        p0_var, s_bg_var = np.full(n_g, np.nan), np.full(n_g, np.nan)
        for gi in range(n_g):
            ok0 = np.isfinite(p0_ev[:, gi])
            if int(np.sum(ok0)) >= 2:
                p0_var[gi] = float(np.var(p0_ev[ok0, gi], ddof=1)) / float(np.sum(ok0))
            okb = np.isfinite(s_bg_ev[:, gi])
            if int(np.sum(okb)) >= 2:
                s_bg_var[gi] = float(np.var(s_bg_ev[okb, gi], ddof=1)) / float(np.sum(okb))

    n_eff_use: float | np.ndarray = stft.valid_event_counts.astype(np.float64) if stft.valid_event_counts is not None else float(stft.n_events)
    incoh = compute_km_incoh_contrast(
        stft.p_incoh_norm[:, 0], stft.p_incoh_norm[:, 1 : 1 + M], weights,
        v_gain_f0=stft.v_gain[:, 0], v_ref_f0=float(stft.v_ref[0]), floor_frac=floor_frac,
        n_eff=n_eff_use, p0_var=p0_var, s_bg_var=s_bg_var,
    )
    out: dict[str, object] = {"stft": stft, "weights": weights, "incoh": incoh, "coding_sentinel": None, "legacy_broken": None}
    if sent_slice is not None:
        out["coding_sentinel"] = compute_coding_sentinel(stft.p_incoh_norm[:, 0], stft.p_incoh_norm[:, sent_slice], flag_threshold=coding_flag_threshold)
    if leg_slice is not None:
        out["legacy_broken"] = legacy_delta_p_incoh(stft.p_incoh_norm[:, 0], stft.p_incoh_norm[:, leg_slice.start], stft.p_incoh_norm[:, leg_slice.start + 1])
    return out
