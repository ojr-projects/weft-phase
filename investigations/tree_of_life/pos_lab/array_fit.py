"""A1 Clade-Agnostic Variable-NRL (±500 bp) Translational & Dyad Positioning Engine (Q1–Q4 v3).

Re-exports profile/Q1/geometry helpers from ``pos_lab.profiles`` so all legacy imports
from ``pos_lab.array_fit`` remain intact. Zero AST ``assert`` statements (``python3 -O``).
Fixes Pass 44 Steers 221–225, 227, Pass 45 Steer 237, & Pass 46 Steer 241 (per-side rival + NFR>=0).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize

from investigations.tree_of_life.pos_lab.profiles import (
    DEFAULT_MIN_DELTA_R2_SMOOTH, DEFAULT_SIGMA0_BP, GAMMA_BOUNDS, NRL_BOUNDARY_TOL_BP,
    NRL_MAX_BP, NRL_MIN_BP, NUCLEOSOME_CORE_BP, Q4_JITTER_GRID_BP, SIGMA_STEP_BOUNDS,
    SMOOTH_RIVAL_SIGMAS_BP, TSS_D_MINUS1_BOUNDS, TSS_D_PLUS1_BOUNDS, AdaptiveBands,
    PositioningProfiles, Q1ChannelStats, Q1Result, _nanmean_axis0, _nanmean_axis1, _req,
    build_valid_mask, compute_adaptive_bands, cross_gyre_coherence, evaluate_q1_adaptive,
    fit_smooth_dome_rival_r2, kornberg_stryer_comb, loo_p_coh_from_blocks,
    oracle_broken_mouse_legacy, profiles_from_stft_km, tss_dual_barrier_bases,
)

__all__ = [
    "NRL_MIN_BP", "NRL_MAX_BP", "NRL_BOUNDARY_TOL_BP", "DEFAULT_SIGMA0_BP",
    "NUCLEOSOME_CORE_BP", "GAMMA_BOUNDS", "SIGMA_STEP_BOUNDS", "TSS_D_PLUS1_BOUNDS",
    "TSS_D_MINUS1_BOUNDS", "Q4_JITTER_GRID_BP", "SMOOTH_RIVAL_SIGMAS_BP",
    "DEFAULT_MIN_DELTA_R2_SMOOTH", "PositioningProfiles", "AdaptiveBands",
    "Q1ChannelStats", "Q1Result", "ArrayFitResult", "TssDualBarrierResult",
    "Q4DeconvolutionResult", "build_valid_mask", "compute_adaptive_bands",
    "kornberg_stryer_comb", "tss_dual_barrier_bases", "fit_smooth_dome_rival_r2",
    "loo_p_coh_from_blocks", "cross_gyre_coherence", "profiles_from_stft_km",
    "evaluate_q1_adaptive", "evaluate_q2_q3_array", "fit_tss_dual_barrier",
    "evaluate_q4_shl_deconvolution", "oracle_broken_mouse_legacy",
]


@dataclass(frozen=True)
class ArrayFitResult:
    status_q2: str
    status_q3: str
    d_hat_bp: float
    d_ci95_bp: tuple[float, float]
    nrl_hat_bp: float
    nrl_ci95_bp: tuple[float, float]
    gamma_hat: float
    sigma_step_hat_bp: float
    sigma0_bp: float
    r2_joint: float
    r2_single_peak: float
    p_array_perm: float
    profile_snr: float
    gc_beta: float | None
    gc_core_sign: str
    channel_fits: dict[str, dict[str, float]]
    cross_gyre: dict[str, float] | None = None
    n_valid_points: int = 0
    r2_smooth_rival: float = float("nan")
    delta_r2_vs_smooth_rival: float = float("nan")


@dataclass(frozen=True)
class TssDualBarrierResult:
    status: str
    status_plus1: str
    status_minus1: str
    status_nfr_width: str
    status_nrl: str
    d_plus1_bp: float
    d_plus1_ci95_bp: tuple[float, float]
    d_minus1_bp: float
    d_minus1_ci95_bp: tuple[float, float]
    nrl_bp: float
    nrl_ci95_bp: tuple[float, float]
    nfr_width_bp: float
    nfr_width_ci95_bp: tuple[float, float]
    dyad_to_dyad_nfr_bp: float
    gamma_plus: float
    gamma_minus: float
    sigma_step_bp: float
    sigma0_bp: float
    r2_joint: float
    r2_single_peak: float
    p_perm: float
    p_plus1: float
    p_minus1: float
    snr: float
    snr_plus1: float
    snr_minus1: float
    gc_beta_plus: float | None
    gc_beta_minus: float | None
    channel_fits: dict[str, dict[str, float]] = field(default_factory=dict)
    n_valid_points: int = 0
    r2_smooth_rival: float = float("nan")
    delta_r2_vs_smooth_rival: float = float("nan")
    r2_smooth_rival_plus1: float = float("nan")
    delta_r2_vs_smooth_plus1: float = float("nan")
    r2_smooth_rival_minus1: float = float("nan")
    delta_r2_vs_smooth_minus1: float = float("nan")


@dataclass(frozen=True)
class Q4DeconvolutionResult:
    status: str
    s_hat_bp: float
    s_ci95_bp: tuple[float, float]
    delta_ll: float
    p_coh_present: float
    coh_snr: float
    env_r2: float
    phased_weight_frac: float
    sigma_jitter_hat_bp: float
    c_eff: float
    n_sym_points: int


def _is_near_bounds(val: float, ci: tuple[float, float], bounds: tuple[float, float], tol: float) -> bool:
    lo, hi, t = float(bounds[0]), float(bounds[1]), max(float(tol), 0.0)
    if not (math.isfinite(val) and math.isfinite(ci[0]) and math.isfinite(ci[1])):
        return True
    return (val <= lo + t) or (val >= hi - t) or (ci[0] <= lo + t) or (ci[1] >= hi - t)


def _fit_1basis(e: np.ndarray, y: np.ndarray, *, nonneg: bool) -> tuple[float, float, float, float]:
    em, ym = float(np.mean(e)), float(np.mean(y))
    ec, yc = e - em, y - ym
    ss_e, tss = float(np.dot(ec, ec)), float(np.dot(yc, yc))
    if ss_e <= 1e-18 or tss <= 1e-30:
        return ym, 0.0, tss, 0.0
    b = max(0.0, float(np.dot(ec, yc)) / ss_e) if nonneg else float(np.dot(ec, yc)) / ss_e
    rss = max(0.0, tss - b * b * ss_e)
    return ym - b * em, b, rss, max(0.0, 1.0 - rss / tss)


def _fit_2basis(e1: np.ndarray, e2: np.ndarray, y: np.ndarray, *, nonneg: bool) -> tuple[float, float, float, float, float]:
    e1m, e2m, ym = float(np.mean(e1)), float(np.mean(e2)), float(np.mean(y))
    u1, u2, yc = e1 - e1m, e2 - e2m, y - ym
    g11, g22, g12, c1, c2, tss = float(np.dot(u1, u1)), float(np.dot(u2, u2)), float(np.dot(u1, u2)), float(np.dot(u1, yc)), float(np.dot(u2, yc)), float(np.dot(yc, yc))
    if tss <= 1e-30:
        return ym, 0.0, 0.0, 0.0, 0.0
    det, best = g11 * g22 - g12 * g12, (tss, 0.0, 0.0)
    if det > 1e-14 * max(g11 * g22, 1e-30):
        b1, b2 = (g22 * c1 - g12 * c2) / det, (g11 * c2 - g12 * c1) / det
        if (not nonneg) or (b1 >= 0.0 and b2 >= 0.0):
            best = min(best, (max(0.0, tss - (b1 * c1 + b2 * c2)), b1, b2))
    if nonneg or det <= 1e-14 * max(g11 * g22, 1e-30):
        if g11 > 1e-18 and ((not nonneg) or c1 > 0.0):
            best = min(best, (max(0.0, tss - (c1 * c1) / g11), c1 / g11, 0.0))
        if g22 > 1e-18 and ((not nonneg) or c2 > 0.0):
            best = min(best, (max(0.0, tss - (c2 * c2) / g22), 0.0, c2 / g22))
    rss, b1, b2 = best
    return ym - b1 * e1m - b2 * e2m, b1, b2, rss, max(0.0, 1.0 - rss / tss)


def _collect_fit_channels(profiles: PositioningProfiles, base_mask: np.ndarray) -> tuple[list[dict[str, Any]], int]:
    """Collect fitting channels; when block arrays exist, restrict strictly to block-backed channels."""
    specs = (("p_coh", True, 1.0), ("q_incoh", True, 1.0), ("delta_gc", False, 0.5), ("delta_poly_at", False, 0.5))
    has_any_blocks = any(getattr(profiles, f"{name}_blocks") is not None for name, _, _ in specs)
    items, has_rot, b_counts = [], False, []
    for name, is_rot, weight in specs:
        raw_blk = getattr(profiles, f"{name}_blocks")
        if has_any_blocks and raw_blk is None:
            continue
        blk = None if raw_blk is None else np.asarray(raw_blk, dtype=np.float64)
        if blk is not None:
            _req(blk.ndim == 2, f"{name}_blocks must be 2-D (n_blocks, n_grid).")
            b_counts.append(int(blk.shape[0]))
        direct = getattr(profiles, name)
        arr = direct if direct is not None else (None if blk is None else _nanmean_axis0(blk, weights=profiles.block_weights))
        if arr is None:
            continue
        y = np.asarray(arr, dtype=np.float64)
        mask = base_mask & np.isfinite(y) & (True if blk is None else (np.sum(np.isfinite(blk), axis=0) >= 1))
        if int(np.sum(mask)) < 8:
            continue
        yv = y[mask]
        yc = yv - float(np.mean(yv))
        tss = float(np.dot(yc, yc))
        if tss > 1e-30:
            has_rot = has_rot or is_rot
            items.append({"name": name, "is_rot": is_rot, "weight": weight, "y": y, "mask": mask, "yv": yv, "yc": yc, "tss": tss, "blocks": blk})
    _req(bool(items), "No valid positioning channels with finite variation found.")
    if b_counts:
        _req(len(set(b_counts)) == 1, "All block-backed channels must share identical n_blocks.")
    if not has_rot:
        for it in items:
            it["weight"] = 1.0
    return items, (int(b_counts[0]) if (b_counts and all(it["blocks"] is not None for it in items)) else 0)


def _resample_channels(block_chs: list[dict[str, Any]], idx: np.ndarray) -> list[dict[str, Any]]:
    out = []
    for c in block_chs:
        yb = _nanmean_axis0(c["blocks"][idx])
        m = c["mask"] & np.isfinite(yb)
        if int(np.sum(m)) >= 6:
            yvb = yb[m]
            ycb = yvb - float(np.mean(yvb))
            out.append({"name": c["name"], "is_rot": c["is_rot"], "weight": c["weight"], "y": yb, "mask": m, "yv": yvb, "yc": ycb, "tss": max(float(np.dot(ycb, ycb)), 1e-30), "blocks": None})
    return out if out else block_chs


def _grid_loss_1basis(e_mat: np.ndarray, channels: list[dict[str, Any]], side_mask: np.ndarray | None = None) -> np.ndarray:
    loss, w_tot = np.zeros(e_mat.shape[0], dtype=np.float64), 0.0
    for ch in channels:
        m = ch["mask"] if side_mask is None else (ch["mask"] & side_mask)
        if int(np.sum(m)) >= 6:
            yc = ch["y"][m] - float(np.mean(ch["y"][m]))
            ec = e_mat[:, m] - np.mean(e_mat[:, m], axis=1, keepdims=True)
            ss_e = np.sum(ec * ec, axis=1)
            b = np.where(ss_e > 1e-18, (ec @ yc) / np.maximum(ss_e, 1e-18), 0.0)
            b = np.maximum(b, 0.0) if ch["is_rot"] else b
            loss += ch["weight"] * np.clip(1.0 - (b * b * ss_e) / max(float(np.dot(yc, yc)), 1e-30), 0.0, 1.0)
            w_tot += ch["weight"]
    return loss / max(w_tot, 1e-12)


def _orthonormal_nuis(k_len: int, nuis_vec: np.ndarray | None) -> np.ndarray:
    q0 = np.full((k_len, 1), 1.0 / math.sqrt(float(k_len)), dtype=np.float64)
    if nuis_vec is None:
        return q0
    v = nuis_vec - float(np.mean(nuis_vec))
    nv = float(np.linalg.norm(v))
    return q0 if nv <= 1e-6 else np.column_stack([q0[:, 0], v / nv])


def _perm_proj_stats(
    block_chs: list[dict[str, Any]], e_mat: np.ndarray, signs: np.ndarray, *,
    side_mask: np.ndarray | None = None, nuis_basis: np.ndarray | None = None,
) -> tuple[float, np.ndarray]:
    """Amplitude-dependent, sign-flip-invariant projection statistic across blocks & channels."""
    n_perm, obs, perm, w_tot = int(signs.shape[0]), 0.0, np.zeros(int(signs.shape[0]), dtype=np.float64), 0.0
    for ch in block_chs:
        m = ch["mask"] if side_mask is None else (ch["mask"] & side_mask)
        blk0 = ch["blocks"][:, m]
        fin0 = np.isfinite(blk0)
        cnt0 = np.sum(fin0, axis=0)
        ok_col = cnt0 >= 2
        if int(np.sum(ok_col)) < 5:
            continue
        blk, fin, cnt = blk0[:, ok_col], fin0[:, ok_col], cnt0[ok_col].astype(np.float64)
        e_sub = e_mat[:, m][:, ok_col]
        q_mat = _orthonormal_nuis(blk.shape[1], None if nuis_basis is None else nuis_basis[m][ok_col])
        ec = e_sub - (e_sub @ q_mat) @ q_mat.T
        en = np.linalg.norm(ec, axis=1)
        if not bool(np.any(en > 1e-10)):
            continue
        u = ec[en > 1e-10] / en[en > 1e-10, None]
        if bool(np.all(fin)):
            blk_p = blk - (blk @ q_mat) @ q_mat.T
            scale = math.sqrt(float(np.mean(np.sum(blk_p * blk_p, axis=1))))
            if scale <= 1e-30:
                continue
            y_obs_p, yp_p = np.mean(blk_p, axis=0), (signs @ blk_p) / float(blk.shape[0])
        else:
            row_m = _nanmean_axis1(blk)
            row_c = np.where(fin, blk - np.where(np.isfinite(row_m), row_m, 0.0)[:, None], 0.0)
            scale = math.sqrt(float(np.mean(np.sum(row_c * row_c, axis=1))))
            if scale <= 1e-30:
                continue
            blk_safe = np.where(fin, blk, 0.0)
            y_obs = np.sum(blk_safe, axis=0) / cnt
            y_obs_p = y_obs - q_mat @ (q_mat.T @ y_obs)
            yp = (signs @ blk_safe) / cnt[None, :]
            yp_p = yp - (yp @ q_mat) @ q_mat.T
        po, pp = u @ y_obs_p, yp_p @ u.T
        t_o = float(np.max(np.maximum(po, 0.0) if ch["is_rot"] else np.abs(po))) / scale
        t_p = np.max(np.maximum(pp, 0.0) if ch["is_rot"] else np.abs(pp), axis=1) / scale
        obs, perm, w_tot = obs + ch["weight"] * t_o, perm + ch["weight"] * t_p, w_tot + ch["weight"]
    return (0.0, np.ones(n_perm, dtype=np.float64)) if w_tot <= 0.0 else (obs / w_tot, perm / w_tot)


def _perm_p_value(obs: float, perm: np.ndarray) -> float:
    return float((1 + int(np.sum(perm >= obs))) / (int(perm.size) + 1))


def _estimate_noise_var_1d(y_valid: np.ndarray) -> float:
    if y_valid.size < 5:
        return max(float(np.var(y_valid)), 1e-12)
    d2 = y_valid[2:] - 2.0 * y_valid[1:-1] + y_valid[:-2]
    sigma = (float(np.median(np.abs(d2 - float(np.median(d2))))) / 0.67448975) / math.sqrt(6.0)
    return max(sigma * sigma, max(float(np.var(y_valid)) * 1e-4, 1e-18))


def _channel_snr(ch: dict[str, Any], pred_valid: np.ndarray, mask: np.ndarray | None = None) -> float:
    m = ch["mask"] if mask is None else mask
    if int(np.sum(m)) < 3:
        return 0.0
    if ch["blocks"] is None:
        se_rms = math.sqrt(_estimate_noise_var_1d(ch["y"][m]))
    else:
        sub = ch["blocks"][:, m]
        fin = np.isfinite(sub)
        cnt = np.sum(fin, axis=0)
        ok = cnt >= 2
        if not bool(np.any(ok)):
            return 0.0
        sub_ok, fin_ok, cnt_ok = sub[:, ok], fin[:, ok], cnt[ok].astype(np.float64)
        mu = np.sum(np.where(fin_ok, sub_ok, 0.0), axis=0) / cnt_ok
        ss = np.sum(np.where(fin_ok, (sub_ok - mu[None, :]) ** 2, 0.0), axis=0)
        se_rms = math.sqrt(max(float(np.mean((ss / (cnt_ok - 1.0)) / cnt_ok)), 1e-30))
    return float(np.std(pred_valid)) / max(se_rms, 1e-18)


def _estimate_c_eff_from_blocks(blocks: np.ndarray, mask: np.ndarray) -> float:
    sub = blocks[:, mask]
    resid = np.where(np.isfinite(sub), sub - _nanmean_axis0(sub)[None, :], 0.0)
    if resid.shape[1] < 4:
        return 1.0 / 6.0
    r0, r1 = resid[:, :-1].ravel(), resid[:, 1:].ravel()
    denom = float(np.sqrt(np.dot(np.abs(r0), np.abs(r0)) * np.dot(np.abs(r1), np.abs(r1))))
    rho1 = 0.0 if denom <= 1e-18 else float(np.clip(np.real(np.vdot(r0, r1)) / denom, 0.0, 0.90))
    return float(np.clip((1.0 - rho1) / (1.0 + rho1), 0.10, 1.0))


def _wrap_shift(d_bp: float, nrl_bp: float) -> float:
    return ((float(d_bp) + 0.5 * nrl_bp) % nrl_bp) - 0.5 * nrl_bp


def _score_comb(x_bp: np.ndarray, channels: list[dict[str, Any]], d_bp: float, nrl_bp: float, gamma: float, ss_bp: float, s0: float) -> tuple[float, dict[str, dict[str, float]]]:
    e_full, loss, w_tot, fits = kornberg_stryer_comb(x_bp, d_bp, nrl_bp, gamma, ss_bp, s0), 0.0, 0.0, {}
    for ch in channels:
        a, b, rss, r2 = _fit_1basis(e_full[ch["mask"]], ch["yv"], nonneg=ch["is_rot"])
        loss, w_tot, fits[ch["name"]] = loss + ch["weight"] * (rss / ch["tss"]), w_tot + ch["weight"], {"intercept": a, "beta": b, "r2": r2, "is_rotational": float(ch["is_rot"])}
    return loss / max(w_tot, 1e-12), fits


def _build_comb_grid(x_bp: np.ndarray, sigma0_bp: float, nrl_bounds: tuple[float, float]) -> tuple[list[tuple[float, float, float, float]], np.ndarray]:
    params = [(float(df * n0), float(n0), g, 8.0) for n0 in np.linspace(*nrl_bounds, 18) for df in np.linspace(-0.5, 0.5, 16, endpoint=False) for g in (0.35, 0.70, 0.92)] + [(float(ds), 0.5 * (nrl_bounds[0] + nrl_bounds[1]), 0.0, 0.0) for ds in np.linspace(-95.0, 95.0, 20)]
    return params, np.asarray([kornberg_stryer_comb(x_bp, *p, sigma0_bp) for p in params], dtype=np.float64)


def _fit_damped_array_point(
    x_bp: np.ndarray, channels: list[dict[str, Any]], *, sigma0_bp: float = DEFAULT_SIGMA0_BP,
    nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), warm_start: tuple[float, float, float, float] | None = None,
    n_starts: int = 4, precomputed_grid: tuple[list[tuple[float, float, float, float]], np.ndarray] | None = None,
) -> tuple[tuple[float, float, float, float], float, dict[str, dict[str, float]]]:
    params, e_mat = _build_comb_grid(x_bp, sigma0_bp, nrl_bounds) if precomputed_grid is None else precomputed_grid
    starts: list[tuple[float, float, float, float]] = [] if warm_start is None else [warm_start]
    for idx in np.argsort(_grid_loss_1basis(e_mat, channels)):
        c = params[int(idx)]
        if all(abs(c[1] - p[1]) >= 12.0 or abs(_wrap_shift(c[0] - p[0], c[1])) >= 14.0 for p in starts):
            starts.append(c)
        if len(starts) >= n_starts:
            break
    best_loss, best_p = float("inf"), starts[0]
    for st in starts:
        st_l = _score_comb(x_bp, channels, *st, sigma0_bp)[0]
        if st_l < best_loss:
            best_loss, best_p = st_l, (_wrap_shift(st[0], st[1]), st[1], float(np.clip(st[2], 0.0, 1.0)), float(np.clip(st[3], 0.0, 35.0)))
        loc_b = [(st[0] - 0.30 * st[1], st[0] + 0.30 * st[1]), (max(nrl_bounds[0], st[1] - 18.0), min(nrl_bounds[1], st[1] + 18.0)), GAMMA_BOUNDS, SIGMA_STEP_BOUNDS]
        res = minimize(lambda th: _score_comb(x_bp, channels, float(th[0]), float(th[1]), float(th[2]), float(th[3]), sigma0_bp)[0], x0=np.asarray(st, dtype=np.float64), method="Powell", bounds=loc_b, options={"xtol": 1e-3, "ftol": 1e-5, "maxiter": 300})
        if float(res.fun) < best_loss:
            best_loss, best_p = float(res.fun), (_wrap_shift(float(res.x[0]), float(res.x[1])), float(res.x[1]), float(np.clip(res.x[2], 0.0, 1.0)), float(np.clip(res.x[3], 0.0, 35.0)))
    final_loss, fits = _score_comb(x_bp, channels, *best_p, sigma0_bp)
    return best_p, final_loss, fits


def evaluate_q2_q3_array(
    profiles: PositioningProfiles, *, sigma0_bp: float = DEFAULT_SIGMA0_BP,
    nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), boundary_tol_bp: float = NRL_BOUNDARY_TOL_BP,
    n_perm: int = 200, n_boot: int = 100, alpha: float = 0.05, r2_min: float = 0.20,
    snr_min: float = 3.0, gamma_min: float = 0.15, max_d_ci_width_bp: float = 40.0,
    max_nrl_ci_width_bp: float = 30.0, min_delta_r2_smooth: float = DEFAULT_MIN_DELTA_R2_SMOOTH, seed: int = 42,
) -> ArrayFitResult:
    """Fit Kornberg-Stryer damped array (Q2/Q3) with block CIs, boundary, smooth-rival & no-block gates."""
    _req(nrl_bounds[0] > 60.0 and nrl_bounds[1] > nrl_bounds[0] + 5.0, "Invalid nrl_bounds.")
    x, vm = profiles.resolved_x(), profiles.resolved_valid_mask()
    channels, n_b = _collect_fit_channels(profiles, vm)
    coarse_grid = _build_comb_grid(x, sigma0_bp, nrl_bounds)
    (d_hat, nrl_hat, g_hat, ss_hat), best_loss, fits = _fit_damped_array_point(x, channels, sigma0_bp=sigma0_bp, nrl_bounds=nrl_bounds, precomputed_grid=coarse_grid)
    r2_joint = max(0.0, 1.0 - best_loss)
    r2_single = max(0.0, 1.0 - min(_score_comb(x, channels, float(ds), nrl_hat, 0.0, 0.0, sigma0_bp)[0] for ds in np.linspace(-0.5 * nrl_hat, 0.5 * nrl_hat, 25)))
    r2_smooth = fit_smooth_dome_rival_r2(x, channels)
    delta_r2_smooth = float(r2_joint - r2_smooth)
    e_fit = kornberg_stryer_comb(x, d_hat, nrl_hat, g_hat, ss_hat, sigma0_bp)
    profile_snr = max(_channel_snr(ch, fits[ch["name"]]["beta"] * e_fit[ch["mask"]]) for ch in channels)
    gc_b = None if "delta_gc" not in fits else float(fits["delta_gc"]["beta"])
    cg = None if (profiles.z_coh_blocks is None or np.asarray(profiles.z_coh_blocks).shape[0] < 2) else cross_gyre_coherence(profiles.z_coh_blocks, x, valid_mask=vm, nrl_min_bp=nrl_bounds[0], nrl_max_bp=nrl_bounds[1])
    if n_b < 2:
        nan_ci = (float("nan"), float("nan"))
        return ArrayFitResult("UNRESOLVED_NO_BLOCKS", "UNRESOLVED_NO_BLOCKS", float(d_hat), nan_ci, float(nrl_hat), nan_ci, float(g_hat), float(ss_hat), float(sigma0_bp), float(r2_joint), float(r2_single), float("nan"), float(profile_snr), gc_b, "UNAVAILABLE" if gc_b is None else "FLAT", fits, cg, int(np.sum(vm)), float(r2_smooth), delta_r2_smooth)
    rng = np.random.default_rng(int(seed))
    e_pmat = np.asarray([kornberg_stryer_comb(x, float(df * n0), float(n0), 0.70, 8.0, sigma0_bp) for n0 in np.linspace(*nrl_bounds, 12) for df in np.linspace(-0.5, 0.5, 12, endpoint=False)], dtype=np.float64)
    p_perm = _perm_p_value(*_perm_proj_stats(channels, e_pmat, rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b))))
    boots = [_fit_damped_array_point(x, _resample_channels(channels, rng.integers(0, n_b, size=n_b)), sigma0_bp=sigma0_bp, nrl_bounds=nrl_bounds, warm_start=(d_hat, nrl_hat, g_hat, ss_hat), n_starts=2, precomputed_grid=coarse_grid)[0] for _ in range(int(n_boot))]
    d_b, nrl_b = np.array([_wrap_shift(pb[0] - d_hat, nrl_hat) + d_hat for pb in boots]), np.array([pb[1] for pb in boots])
    d_ci, nrl_ci = (float(np.percentile(d_b, 2.5)), float(np.percentile(d_b, 97.5))), (float(np.percentile(nrl_b, 2.5)), float(np.percentile(nrl_b, 97.5)))
    rot_chs = [c["name"] for c in channels if c["is_rot"]]
    rot_ok = (not rot_chs) or any(fits[k]["beta"] > 0.0 and fits[k]["r2"] >= 0.5 * r2_min for k in rot_chs)
    q2_ok = p_perm <= alpha and rot_ok and r2_joint >= r2_min and profile_snr >= snr_min and (d_ci[1] - d_ci[0]) <= max_d_ci_width_bp
    nrl_at_bound = _is_near_bounds(nrl_hat, nrl_ci, nrl_bounds, boundary_tol_bp)
    nrl_sig_present = p_perm <= alpha and rot_ok and r2_joint >= r2_min and g_hat >= gamma_min
    q3_core_ok = q2_ok and g_hat >= gamma_min and (r2_joint - r2_single) >= 0.04 and (nrl_ci[1] - nrl_ci[0]) <= max_nrl_ci_width_bp
    status_q3 = "UNRESOLVED_BOUNDARY" if (nrl_sig_present and nrl_at_bound) else ("RESOLVED" if q3_core_ok else "UNRESOLVED")
    status_q2 = "UNRESOLVED_NRL_BOUNDARY" if status_q3 == "UNRESOLVED_BOUNDARY" else ("UNRESOLVED_SMOOTH_RIVAL" if (q2_ok and status_q3 != "RESOLVED" and delta_r2_smooth < float(min_delta_r2_smooth)) else ("RESOLVED" if q2_ok else "UNRESOLVED"))
    gc_sign = "UNAVAILABLE" if gc_b is None else ("FLAT" if (status_q2 != "RESOLVED" or fits["delta_gc"]["r2"] < 0.05) else ("GC_RICH_CORE" if gc_b > 0.0 else "AT_RICH_CORE"))
    return ArrayFitResult(status_q2, status_q3, float(d_hat), d_ci, float(nrl_hat), nrl_ci, float(g_hat), float(ss_hat), float(sigma0_bp), float(r2_joint), float(r2_single), float(p_perm), float(profile_snr), gc_b, gc_sign, fits, cg, int(np.sum(vm)), float(r2_smooth), delta_r2_smooth)


def _score_tss(x_bp: np.ndarray, channels: list[dict[str, Any]], dp: float, dm: float, nrl: float, gp: float, gm: float, ss: float, s0: float) -> tuple[float, dict[str, dict[str, float]]]:
    (ep, em), loss, w_tot, fits = tss_dual_barrier_bases(x_bp, dp, dm, nrl, gp, gm, ss, s0), 0.0, 0.0, {}
    for ch in channels:
        a, bp, bm, rss, r2 = _fit_2basis(ep[ch["mask"]], em[ch["mask"]], ch["yv"], nonneg=ch["is_rot"])
        loss, w_tot, fits[ch["name"]] = loss + ch["weight"] * (rss / ch["tss"]), w_tot + ch["weight"], {"intercept": a, "beta_plus": bp, "beta_minus": bm, "r2": r2}
    return loss / max(w_tot, 1e-12), fits


def _build_tss_caches(x_bp: np.ndarray, d_plus1_bounds: tuple[float, float], d_minus1_bounds: tuple[float, float], nrl_bounds: tuple[float, float], sigma0_bp: float) -> tuple[tuple[list[tuple[float, float, float]], np.ndarray], tuple[list[tuple[float, float, float]], np.ndarray]]:
    n_grid = np.linspace(*nrl_bounds, 16)
    dn_p = [(float(dp), float(n0), gp) for dp in np.linspace(*d_plus1_bounds, 15) for n0 in n_grid for gp in (0.45, 0.78)]
    up_p = [(float(dm), float(n0), gm) for dm in np.linspace(*d_minus1_bounds, 15) for n0 in n_grid for gm in (0.0, 0.50, 0.80)]
    dn_m = np.asarray([tss_dual_barrier_bases(x_bp, dp, -150.0, n0, gp, 0.0, 8.0, sigma0_bp)[0] for dp, n0, gp in dn_p], dtype=np.float64)
    up_m = np.asarray([tss_dual_barrier_bases(x_bp, 60.0, dm, n0, 0.0, gm, 8.0, sigma0_bp)[1] for dm, n0, gm in up_p], dtype=np.float64)
    return (dn_p, dn_m), (up_p, up_m)


def _fit_tss_point(
    x_bp: np.ndarray, channels: list[dict[str, Any]], *, sigma0_bp: float = DEFAULT_SIGMA0_BP,
    d_plus1_bounds: tuple[float, float] = TSS_D_PLUS1_BOUNDS, d_minus1_bounds: tuple[float, float] = TSS_D_MINUS1_BOUNDS,
    nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), warm_start: tuple[float, float, float, float, float, float] | None = None,
    n_starts: int = 3, dn_cache: tuple[list[tuple[float, float, float]], np.ndarray] | None = None,
    up_cache: tuple[list[tuple[float, float, float]], np.ndarray] | None = None,
) -> tuple[tuple[float, float, float, float, float, float], float, dict[str, dict[str, float]]]:
    if dn_cache is None or up_cache is None:
        dn_cache, up_cache = _build_tss_caches(x_bp, d_plus1_bounds, d_minus1_bounds, nrl_bounds, sigma0_bp)
    dn_p, dn_m = dn_cache
    up_p, up_m = up_cache
    dn_losses = _grid_loss_1basis(dn_m, channels, side_mask=(x_bp >= 0.0))
    up_losses = _grid_loss_1basis(up_m, channels, side_mask=(x_bp <= 0.0))
    starts: list[tuple[float, float, float, float, float, float]] = [] if warm_start is None else [warm_start]
    top_dn: list[tuple[float, float, float]] = []
    for idx in np.argsort(dn_losses):
        c = dn_p[int(idx)]
        if all(abs(c[0] - p[0]) >= 12.0 or abs(c[1] - p[1]) >= 12.0 for p in top_dn):
            top_dn.append(c)
        if len(top_dn) >= max(n_starts - len(starts), 1):
            break
    for dp, n0, gp in top_dn:
        up_idx = [i for i, p in enumerate(up_p) if abs(p[1] - n0) < 1e-6]
        bi = up_idx[int(np.argmin(up_losses[up_idx]))]
        starts.append((dp, up_p[bi][0], n0, gp, up_p[bi][2], 8.0))
    if warm_start is None:
        bi_u = int(np.argmin(up_losses))
        dm_u, n0_u, gm_u = up_p[bi_u]
        dn_idx = [i for i, p in enumerate(dn_p) if abs(p[1] - n0_u) < 1e-6]
        bj = dn_idx[int(np.argmin(dn_losses[dn_idx]))]
        starts.append((dn_p[bj][0], dm_u, n0_u, dn_p[bj][2], gm_u, 8.0))
    best_loss, best_p = float("inf"), starts[0]
    for st in starts[: max(n_starts, 1) + (1 if warm_start is None else 0)]:
        st_l = _score_tss(x_bp, channels, *st, sigma0_bp)[0]
        if st_l < best_loss:
            best_loss, best_p = st_l, st
        loc_b = [
            (max(d_plus1_bounds[0], st[0] - 25.0), min(d_plus1_bounds[1], st[0] + 25.0)),
            (max(d_minus1_bounds[0], st[1] - 25.0), min(d_minus1_bounds[1], st[1] + 25.0)),
            (max(nrl_bounds[0], st[2] - 18.0), min(nrl_bounds[1], st[2] + 18.0)),
            GAMMA_BOUNDS, GAMMA_BOUNDS, SIGMA_STEP_BOUNDS,
        ]
        res = minimize(lambda th: _score_tss(x_bp, channels, float(th[0]), float(th[1]), float(th[2]), float(th[3]), float(th[4]), float(th[5]), sigma0_bp)[0], x0=np.asarray(st, dtype=np.float64), method="Powell", bounds=loc_b, options={"xtol": 1e-3, "ftol": 1e-5, "maxiter": 350})
        if float(res.fun) < best_loss:
            best_loss, best_p = float(res.fun), tuple(float(v) for v in res.x)  # type: ignore[assignment]
    final_loss, fits = _score_tss(x_bp, channels, *best_p, sigma0_bp)
    return best_p, final_loss, fits


def _side_metrics(channels: list[dict[str, Any]], fits: dict[str, dict[str, float]], e_main: np.ndarray, e_other: np.ndarray, side_mask: np.ndarray, beta_key: str, other_key: str) -> tuple[float, float, dict[str, float]]:
    r2_num, w_tot, max_snr, r2_map = 0.0, 0.0, 0.0, {}
    for ch in channels:
        m = ch["mask"] & side_mask
        if int(np.sum(m)) < 5:
            r2_map[ch["name"]] = 0.0
            continue
        f = fits[ch["name"]]
        y_res, pred = ch["y"][m] - f[other_key] * e_other[m], f[beta_key] * e_main[m]
        yc, pc = y_res - float(np.mean(y_res)), pred - float(np.mean(pred))
        tss = float(np.dot(yc, yc))
        r2_c = 0.0 if tss <= 1e-30 else max(0.0, 1.0 - float(np.sum((yc - pc) ** 2)) / tss)
        r2_map[ch["name"]], r2_num, w_tot = r2_c, r2_num + ch["weight"] * r2_c, w_tot + ch["weight"]
        max_snr = max(max_snr, _channel_snr(ch, pred, mask=m))
    return r2_num / max(w_tot, 1e-12), max_snr, r2_map


def fit_tss_dual_barrier(
    profiles: PositioningProfiles, *, promoter_hole: tuple[float, float] | None = (-35.0, 10.0),
    sigma0_bp: float = DEFAULT_SIGMA0_BP, d_plus1_bounds: tuple[float, float] = TSS_D_PLUS1_BOUNDS,
    d_minus1_bounds: tuple[float, float] = TSS_D_MINUS1_BOUNDS, nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP),
    boundary_tol_bp: float = NRL_BOUNDARY_TOL_BP, n_perm: int = 200, n_boot: int = 80, alpha: float = 0.05,
    r2_min: float = 0.20, snr_min: float = 3.0, gamma_min: float = 0.15,
    max_ci_width_bp: float = 35.0, max_nfr_ci_width_bp: float = 45.0, max_nrl_ci_width_bp: float = 30.0,
    min_delta_r2_smooth: float = DEFAULT_MIN_DELTA_R2_SMOOTH,
    min_delta_r2_smooth_side: float = DEFAULT_MIN_DELTA_R2_SMOOTH, seed: int = 42,
) -> TssDualBarrierResult:
    """Fit Exp T-TSS +1/-1 dual-barrier model with per-side smooth rival, NFR>=0 & boundary gates."""
    x = profiles.resolved_x()
    vm = build_valid_mask(x, holes=list(profiles.holes) + ([] if promoter_hole is None else [promoter_hole]), valid_mask=profiles.valid_mask)
    channels, n_b = _collect_fit_channels(profiles, vm)
    dn_cache, up_cache = _build_tss_caches(x, d_plus1_bounds, d_minus1_bounds, nrl_bounds, sigma0_bp)
    p_hat, best_loss, fits = _fit_tss_point(x, channels, sigma0_bp=sigma0_bp, d_plus1_bounds=d_plus1_bounds, d_minus1_bounds=d_minus1_bounds, nrl_bounds=nrl_bounds, dn_cache=dn_cache, up_cache=up_cache)
    dp, dm, nrl, gp, gm, ss = p_hat
    r2_joint, r2_single = max(0.0, 1.0 - best_loss), max(0.0, 1.0 - _score_tss(x, channels, dp, dm, nrl, 0.0, 0.0, 0.0, sigma0_bp)[0])
    r2_smooth = fit_smooth_dome_rival_r2(x, channels)
    delta_r2_smooth = float(r2_joint - r2_smooth)
    ep, em = tss_dual_barrier_bases(x, dp, dm, nrl, gp, gm, ss, sigma0_bp)
    r2_smooth_p1 = fit_smooth_dome_rival_r2(x, channels, keep_basis=em)
    delta_r2_smooth_p1 = float(r2_joint - r2_smooth_p1)
    r2_smooth_m1 = fit_smooth_dome_rival_r2(x, channels, keep_basis=ep)
    delta_r2_smooth_m1 = float(r2_joint - r2_smooth_m1)
    snr = max(_channel_snr(ch, fits[ch["name"]]["beta_plus"] * ep[ch["mask"]] + fits[ch["name"]]["beta_minus"] * em[ch["mask"]]) for ch in channels)
    r2_p, snr_p, r2_p_map = _side_metrics(channels, fits, ep, em, x >= 0.0, "beta_plus", "beta_minus")
    r2_m, snr_m, r2_m_map = _side_metrics(channels, fits, em, ep, x <= 0.0, "beta_minus", "beta_plus")
    gc_fit, gap, nfr_est = fits.get("delta_gc"), float(dp - dm), float((dp - dm) - NUCLEOSOME_CORE_BP)
    if n_b < 2:
        nan_ci = (float("nan"), float("nan"))
        return TssDualBarrierResult("UNRESOLVED_NO_BLOCKS", "UNRESOLVED_NO_BLOCKS", "UNRESOLVED_NO_BLOCKS", "UNRESOLVED_NO_BLOCKS", "UNRESOLVED_NO_BLOCKS", float(dp), nan_ci, float(dm), nan_ci, float(nrl), nan_ci, nfr_est, nan_ci, gap, float(gp), float(gm), float(ss), float(sigma0_bp), float(r2_joint), float(r2_single), float("nan"), float("nan"), float("nan"), float(snr), float(snr_p), float(snr_m), None if gc_fit is None else float(gc_fit["beta_plus"]), None if gc_fit is None else float(gc_fit["beta_minus"]), fits, int(np.sum(vm)), float(r2_smooth), delta_r2_smooth, float(r2_smooth_p1), delta_r2_smooth_p1, float(r2_smooth_m1), delta_r2_smooth_m1)
    rng = np.random.default_rng(int(seed))
    signs = rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b))
    grid_p = np.asarray([tss_dual_barrier_bases(x, float(dp0), -150.0, float(n0), 0.70, 0.0, 8.0, sigma0_bp)[0] for dp0 in np.linspace(*d_plus1_bounds, 8) for n0 in np.linspace(*nrl_bounds, 6)], dtype=np.float64)
    grid_m = np.asarray([tss_dual_barrier_bases(x, 60.0, float(dm0), float(n0), 0.0, 0.60, 8.0, sigma0_bp)[1] for dm0 in np.linspace(*d_minus1_bounds, 8) for n0 in np.linspace(*nrl_bounds, 6)], dtype=np.float64)
    obs_p1, perm_p1 = _perm_proj_stats(channels, grid_p, signs, side_mask=(x >= 0.0), nuis_basis=em)
    obs_m1, perm_m1 = _perm_proj_stats(channels, grid_m, signs, side_mask=(x <= 0.0), nuis_basis=ep)
    obs_pr, perm_pr = _perm_proj_stats(channels, grid_p, signs)
    obs_mr, perm_mr = _perm_proj_stats(channels, grid_m, signs)
    p_plus1, p_minus1, p_perm = _perm_p_value(obs_p1, perm_p1), _perm_p_value(obs_m1, perm_m1), _perm_p_value(math.hypot(obs_pr, obs_mr), np.hypot(perm_pr, perm_mr))
    boots = [_fit_tss_point(x, _resample_channels(channels, rng.integers(0, n_b, size=n_b)), sigma0_bp=sigma0_bp, d_plus1_bounds=d_plus1_bounds, d_minus1_bounds=d_minus1_bounds, nrl_bounds=nrl_bounds, warm_start=p_hat, n_starts=2, dn_cache=dn_cache, up_cache=up_cache)[0] for _ in range(int(n_boot))]
    dp_b, dm_b, nrl_b = np.array([b[0] for b in boots]), np.array([b[1] for b in boots]), np.array([b[2] for b in boots])
    nfr_b = (dp_b - dm_b) - NUCLEOSOME_CORE_BP
    dp_ci, dm_ci = (float(np.percentile(dp_b, 2.5)), float(np.percentile(dp_b, 97.5))), (float(np.percentile(dm_b, 2.5)), float(np.percentile(dm_b, 97.5)))
    nrl_ci, nfr_ci = (float(np.percentile(nrl_b, 2.5)), float(np.percentile(nrl_b, 97.5))), (float(np.percentile(nfr_b, 2.5)), float(np.percentile(nfr_b, 97.5)))
    rot_chs = [c["name"] for c in channels if c["is_rot"]]
    rot_p_ok = (not rot_chs) or any(fits[k]["beta_plus"] > 0.0 and r2_p_map[k] >= 0.5 * r2_min for k in rot_chs)
    rot_m_ok = (not rot_chs) or any(fits[k]["beta_minus"] > 0.0 and r2_m_map[k] >= 0.5 * r2_min for k in rot_chs)
    p1_sig = p_plus1 <= alpha and rot_p_ok and r2_p >= 0.5 * r2_min and snr_p >= snr_min and (dp_ci[1] - dp_ci[0]) <= max_ci_width_bp
    m1_sig = p_minus1 <= alpha and rot_m_ok and r2_m >= 0.5 * r2_min and snr_m >= snr_min and (dm_ci[1] - dm_ci[0]) <= max_ci_width_bp
    status_p1 = "UNRESOLVED_BOUNDARY" if (p1_sig and _is_near_bounds(dp, dp_ci, d_plus1_bounds, boundary_tol_bp)) else ("RESOLVED" if p1_sig else "UNRESOLVED")
    status_m1 = "UNRESOLVED_BOUNDARY" if (m1_sig and _is_near_bounds(dm, dm_ci, d_minus1_bounds, boundary_tol_bp)) else ("RESOLVED" if m1_sig else "UNRESOLVED")
    any_side = (status_p1 == "RESOLVED") or (status_m1 == "RESOLVED")
    gamma_eff = max(gp if status_p1 == "RESOLVED" else 0.0, gm if status_m1 == "RESOLVED" else 0.0)
    nrl_sig_present = any_side and p_perm <= alpha and gamma_eff >= gamma_min
    nrl_sig = nrl_sig_present and (r2_joint - r2_single) >= 0.04 and (nrl_ci[1] - nrl_ci[0]) <= max_nrl_ci_width_bp
    status_nrl = "UNRESOLVED_BOUNDARY" if (nrl_sig_present and _is_near_bounds(nrl, nrl_ci, nrl_bounds, boundary_tol_bp)) else ("RESOLVED" if nrl_sig else "UNRESOLVED")
    if status_nrl == "UNRESOLVED_BOUNDARY":
        status = status_p1 = status_m1 = status_nfr = "UNRESOLVED_NRL_BOUNDARY"
    elif any_side and delta_r2_smooth < float(min_delta_r2_smooth):
        status_p1 = "UNRESOLVED_SMOOTH_RIVAL" if status_p1 == "RESOLVED" else status_p1
        status_m1 = "UNRESOLVED_SMOOTH_RIVAL" if status_m1 == "RESOLVED" else status_m1
        status_nrl = "UNRESOLVED_SMOOTH_RIVAL" if status_nrl == "RESOLVED" else status_nrl
        status = status_nfr = "UNRESOLVED_SMOOTH_RIVAL"
    else:
        if status_p1 == "RESOLVED" and delta_r2_smooth_p1 < float(min_delta_r2_smooth_side):
            status_p1 = "UNRESOLVED_SMOOTH_RIVAL"
        if status_m1 == "RESOLVED" and delta_r2_smooth_m1 < float(min_delta_r2_smooth_side):
            status_m1 = "UNRESOLVED_SMOOTH_RIVAL"
        if status_nrl == "RESOLVED" and ((status_p1 != "RESOLVED" and status_m1 != "RESOLVED") or max(gp if status_p1 == "RESOLVED" else 0.0, gm if status_m1 == "RESOLVED" else 0.0) < gamma_min):
            status_nrl = "UNRESOLVED_SMOOTH_RIVAL"
        if status_p1 == "RESOLVED" and status_m1 == "RESOLVED":
            status_nfr = "UNRESOLVED_NEGATIVE_NFR" if nfr_est < 0.0 else ("RESOLVED" if (nfr_ci[1] - nfr_ci[0]) <= max_nfr_ci_width_bp else "UNRESOLVED")
            status = "RESOLVED_BOTH"
        elif status_p1 == "RESOLVED":
            status_nfr = "UNRESOLVED_SMOOTH_RIVAL" if status_m1 == "UNRESOLVED_SMOOTH_RIVAL" else "UNRESOLVED"
            status = "RESOLVED_PLUS1_ONLY"
        elif status_m1 == "RESOLVED":
            status_nfr = "UNRESOLVED_SMOOTH_RIVAL" if status_p1 == "UNRESOLVED_SMOOTH_RIVAL" else "UNRESOLVED"
            status = "RESOLVED_MINUS1_ONLY"
        else:
            status = status_nfr = "UNRESOLVED_SMOOTH_RIVAL" if (status_p1 == "UNRESOLVED_SMOOTH_RIVAL" or status_m1 == "UNRESOLVED_SMOOTH_RIVAL") else "UNRESOLVED"
    return TssDualBarrierResult(status, status_p1, status_m1, status_nfr, status_nrl, float(dp), dp_ci, float(dm), dm_ci, float(nrl), nrl_ci, nfr_est, nfr_ci, gap, float(gp), float(gm), float(ss), float(sigma0_bp), float(r2_joint), float(r2_single), float(p_perm), float(p_plus1), float(p_minus1), float(snr), float(snr_p), float(snr_m), None if gc_fit is None else float(gc_fit["beta_plus"]), None if gc_fit is None else float(gc_fit["beta_minus"]), fits, int(np.sum(vm)), float(r2_smooth), delta_r2_smooth, float(r2_smooth_p1), delta_r2_smooth_p1, float(r2_smooth_m1), delta_r2_smooth_m1)


def _c2_energy_curve(x_sym: np.ndarray, z_sym: np.ndarray, s_grid: np.ndarray, sigma_core_bp: float) -> tuple[np.ndarray, np.ndarray]:
    z_norm_sq, inv_2s2 = float(np.real(np.vdot(z_sym, z_sym))), 0.5 / (float(sigma_core_bp) ** 2)
    e_max = np.empty(s_grid.size, dtype=np.float64)
    for i, sv in enumerate(s_grid):
        s = float(sv)
        ap, am = np.exp(-((x_sym + s) ** 2) * inv_2s2), np.exp(-((x_sym - s) ** 2) * inv_2s2)
        be, bo = 0.5 * (ap + am), 0.5 * (ap - am)
        ne, no = float(np.linalg.norm(be)), float(np.linalg.norm(bo))
        ae = complex(np.dot(be, z_sym)) / ne if ne > 1e-12 else 0.0j
        ao = complex(-1.0j * np.dot(bo, z_sym)) / no if (s > 1e-9 and no > 1e-12) else 0.0j
        e_max[i] = 0.5 * (abs(ae) ** 2 + abs(ao) ** 2 + abs(ae * ae + ao * ao))
    return e_max, np.maximum(0.0, z_norm_sq - e_max)


def _q4_env_profile(yv: np.ndarray, t_tmpls: list[np.ndarray], j_tmpls: list[tuple[float, np.ndarray]], nonneg_only: bool) -> tuple[np.ndarray, float, list[tuple[float, float]]]:
    tss_y, rss_s, info, best_r2 = max(float(np.sum((yv - float(np.mean(yv))) ** 2)), 1e-30), np.empty(len(t_tmpls), dtype=np.float64), [], 0.0
    for si, t_s in enumerate(t_tmpls):
        brss, bb1, bb2, bsj = float("inf"), 0.0, 0.0, 0.0
        for sgn in ((1.0,) if nonneg_only else (1.0, -1.0)):
            yt = sgn * yv
            for sj, j_t in j_tmpls:
                _, b1, b2, rss, _ = _fit_2basis(t_s, j_t, yt, nonneg=True)
                if rss < brss:
                    brss, bb1, bb2, bsj = rss, b1, b2, sj
        rss_s[si], best_r2 = brss, max(best_r2, max(0.0, 1.0 - brss / tss_y))
        info.append(((bb1 / (bb1 + bb2)) if (bb1 + bb2) > 1e-12 else 0.0, bsj))
    return rss_s, best_r2, info


def evaluate_q4_shl_deconvolution(
    profiles: PositioningProfiles, *, s_grid_bp: np.ndarray | None = None, sigma_core_bp: float = DEFAULT_SIGMA0_BP,
    jitter_grid_bp: Sequence[float] = Q4_JITTER_GRID_BP, max_abs_x_bp: float = 200.0, c_eff: float | None = None,
    delta_ll_thresh: float = 6.0, min_shl_bp: float = 10.0, coh_snr_min: float = 3.5, env_r2_jitter_min: float = 0.30,
    n_perm: int = 400, n_boot: int = 80, alpha: float = 0.05, seed: int = 42, allow_unvalidated_experimental: bool = False,
) -> Q4DeconvolutionResult:
    """Q4 SHL deconvolution (WITHDRAWN on real DNA per Pass-44 Steer 227 until dyad-baseline calibrated)."""
    if not allow_unvalidated_experimental:
        return Q4DeconvolutionResult("WITHDRAWN_REQUIRES_DYAD_BASELINE", float("nan"), (float("nan"), float("nan")), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), 0)
    x, z_mean = profiles.resolved_x(), profiles.mean_channel("z_coh")
    _req(z_mean is not None, "evaluate_q4_shl_deconvolution requires z_coh or z_coh_blocks.")
    z_arr = np.asarray(z_mean, dtype=np.complex128)
    vm = profiles.resolved_valid_mask() & (np.abs(x) <= float(max_abs_x_bp)) & np.isfinite(z_arr)
    x_map = {round(float(v), 6): idx for idx, v in enumerate(x)}
    sym_idx = [i for i, v in enumerate(x) if vm[i] and round(float(-v), 6) in x_map and vm[x_map[round(float(-v), 6)]]]
    _req(len(sym_idx) >= 9, "Insufficient symmetric valid grid points for Q4 C2 deconvolution.")
    sym_arr = np.asarray(sym_idx, dtype=np.int64)
    x_sym, z_sym = x[sym_arr], z_arr[sym_arr]
    s_grid = np.arange(0.0, 75.5, 1.0, dtype=np.float64) if s_grid_bp is None else np.asarray(s_grid_bp, dtype=np.float64)
    s_grid = s_grid if float(s_grid[0]) == 0.0 else np.concatenate([np.array([0.0]), s_grid])
    zb = None if profiles.z_coh_blocks is None else np.asarray(profiles.z_coh_blocks, dtype=np.complex128)
    if zb is None or zb.shape[0] < 2:
        return Q4DeconvolutionResult("UNRESOLVED_NO_BLOCKS", float("nan"), (float("nan"), float("nan")), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), int(x_sym.size))
    z_sub, n_b = zb[:, sym_arr], int(zb.shape[0])
    z_fin = np.isfinite(z_sub)
    z_cnt = np.sum(z_fin, axis=0).astype(np.float64)
    var_z = max(float(np.mean(np.sum(np.where(z_fin, np.abs(z_sub - z_sym[None, :]) ** 2, 0.0), axis=0) / np.maximum(z_cnt * (z_cnt - 1.0), 1.0))), 1e-18)
    c_use = _estimate_c_eff_from_blocks(zb, np.isin(np.arange(x.size), sym_arr)) if c_eff is None else float(c_eff)
    e_max_c, rss_z_c = _c2_energy_curve(x_sym, z_sym, s_grid, sigma_core_bp)
    coh_snr, rng = math.sqrt(max(float(np.max(e_max_c)), 0.0) / max(var_z, 1e-18)), np.random.default_rng(int(seed))
    z_perm = (rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b)) @ np.where(z_fin, z_sub, 0.0j)) / np.maximum(z_cnt[None, :], 1.0)
    obs_em, sc = float(np.max(e_max_c)), s_grid[::3]
    p_coh = float((1 + sum(float(np.max(_c2_energy_curve(x_sym, z_perm[pi], sc, sigma_core_bp)[0])) >= obs_em for pi in range(int(n_perm)))) / (int(n_perm) + 1))
    env_specs: list[tuple[str, np.ndarray, float, bool, np.ndarray | None]] = []
    for name, nn in (("q_incoh", True), ("delta_gc", False)):
        arr, blk = profiles.mean_channel(name), getattr(profiles, f"{name}_blocks")
        if arr is not None and blk is not None and np.all(np.isfinite(np.asarray(arr, dtype=np.float64)[sym_arr])):
            yv, bs = np.asarray(arr, dtype=np.float64)[sym_arr], np.asarray(blk, dtype=np.float64)[:, sym_arr]
            bf, bc = np.isfinite(bs), np.sum(np.isfinite(bs), axis=0).astype(np.float64)
            vy = max(float(np.mean(np.sum(np.where(bf, (bs - yv[None, :]) ** 2, 0.0), axis=0) / np.maximum(bc * (bc - 1.0), 1.0))), 1e-18)
            env_specs.append((name, yv, vy, nn, bs))
    inv_2s2 = 0.5 / (float(sigma_core_bp) ** 2)
    j_tmpls = [(float(sj), (sigma_core_bp / math.sqrt(sigma_core_bp**2 + float(sj) ** 2)) * np.exp(-0.5 * (x_sym**2) / (sigma_core_bp**2 + float(sj) ** 2))) for sj in jitter_grid_bp]
    t_tmpls = [0.5 * (np.exp(-((x_sym + float(s)) ** 2) * inv_2s2) + np.exp(-((x_sym - float(s)) ** 2) * inv_2s2)) for s in s_grid]
    ll_tot, best_r2_env, env_info = (2.0 * rss_z_c) / var_z, 0.0, [(0.0, 0.0)] * s_grid.size
    for idx_e, (_, yv, vy, nn, _) in enumerate(env_specs):
        rss_e, r2_e, info_e = _q4_env_profile(yv, t_tmpls, j_tmpls, nn)
        ll_tot, best_r2_env = ll_tot + rss_e / vy, max(best_r2_env, r2_e)
        if idx_e == 0:
            env_info = info_e
    bi_min = int(np.argmin(ll_tot))
    s_hat, delta_ll, (pfrac, sj_hat) = float(s_grid[bi_min]), 0.5 * c_use * float(ll_tot[0] - ll_tot[bi_min]), env_info[bi_min]
    if p_coh > alpha or coh_snr < coh_snr_min:
        env_sig = best_r2_env >= env_r2_jitter_min or any((float(np.var(yv)) / max(vy, 1e-18)) >= 6.0 and best_r2_env >= 0.20 for _, yv, vy, _, _ in env_specs)
        return Q4DeconvolutionResult("UNRESOLVED_JITTER" if env_sig else "UNRESOLVED", s_hat, (float(s_grid[0]), float(s_grid[-1])), float(delta_ll), float(p_coh), float(coh_snr), float(best_r2_env), 0.0, float(sj_hat), float(c_use), int(x_sym.size))
    s_b = np.empty(int(n_boot), dtype=np.float64)
    for bi in range(int(n_boot)):
        idx = rng.integers(0, n_b, size=n_b)
        zb_m = _nanmean_axis0(z_sub[idx])
        ll_b = (2.0 * _c2_energy_curve(x_sym, np.where(np.isfinite(zb_m), zb_m, 0.0j), s_grid, sigma_core_bp)[1]) / var_z
        for _, _, vy, nn, bs in env_specs:
            if bs is not None and bs.shape[0] == n_b:
                bm = _nanmean_axis0(bs[idx])
                if np.all(np.isfinite(bm)):
                    ll_b = ll_b + _q4_env_profile(bm, t_tmpls, j_tmpls, nn)[0] / vy
        s_b[bi] = float(s_grid[int(np.argmin(ll_b))])
    s_ci = (float(np.percentile(s_b, 2.5)), float(np.percentile(s_b, 97.5)))
    status = "IDENTIFIABLE_SHL" if (delta_ll > float(delta_ll_thresh) and s_hat >= float(min_shl_bp) and (s_ci[1] - s_ci[0]) <= 30.0) else "DYAD_CENTERED"
    return Q4DeconvolutionResult(status, s_hat, s_ci, float(delta_ll), float(p_coh), float(coh_snr), float(best_r2_env), float(pfrac), float(sj_hat), float(c_use), int(x_sym.size))
