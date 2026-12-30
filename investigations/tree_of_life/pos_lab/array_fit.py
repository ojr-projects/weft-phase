"""A1 Clade-Agnostic Variable-NRL (±500 bp) Translational & Dyad Positioning Engine (Q1-Q4 v2).

Template-free positioning suite built on core_04 (§2-§3), core_method_synthesis (§3),
and `pos_lab.masking_gls` / `pos_lab.incoh_power`. Zero AST `assert` statements (`python3 -O`).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Sequence

import numpy as np
from scipy.optimize import minimize

from investigations.tree_of_life.pos_lab.incoh_power import compute_km_incoh_contrast, compute_paired_km_log_ratio, stft_km_incoh_profile
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET

NRL_MIN_BP, NRL_MAX_BP, DEFAULT_SIGMA0_BP, NUCLEOSOME_CORE_BP = 145.0, 220.0, 42.0, 147.0
GAMMA_BOUNDS, SIGMA_STEP_BOUNDS = (0.0, 1.0), (0.0, 35.0)
TSS_D_PLUS1_BOUNDS, TSS_D_MINUS1_BOUNDS = (20.0, 160.0), (-250.0, -60.0)
Q4_JITTER_GRID_BP: tuple[float, ...] = (0.0, 10.0, 20.0, 30.0, 45.0, 65.0)


def _req(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


@dataclass(frozen=True)
class PositioningProfiles:
    """Multi-channel translational profiles over an offset grid `x_bp` (e.g. [-500, +500])."""
    x_bp: np.ndarray
    valid_mask: np.ndarray | None = None
    holes: tuple[tuple[float, float], ...] = ()
    p_coh: np.ndarray | None = None
    q_incoh: np.ndarray | None = None
    z_coh: np.ndarray | None = None
    delta_gc: np.ndarray | None = None
    delta_poly_at: np.ndarray | None = None
    p_coh_blocks: np.ndarray | None = None
    q_incoh_blocks: np.ndarray | None = None
    z_coh_blocks: np.ndarray | None = None
    delta_gc_blocks: np.ndarray | None = None
    delta_poly_at_blocks: np.ndarray | None = None
    block_weights: np.ndarray | None = None

    def resolved_x(self) -> np.ndarray:
        x = np.asarray(self.x_bp, dtype=np.float64)
        _req(x.ndim == 1 and x.size >= 5, "x_bp must be a 1-D array with >= 5 grid points.")
        return x

    def resolved_valid_mask(self) -> np.ndarray:
        return build_valid_mask(self.resolved_x(), holes=self.holes, valid_mask=self.valid_mask)

    def mean_channel(self, name: str) -> np.ndarray | None:
        direct = getattr(self, name)
        if direct is not None:
            return np.asarray(direct)
        blocks = getattr(self, f"{name}_blocks")
        if blocks is None:
            return loo_p_coh_from_blocks(self.z_coh_blocks, self.block_weights) if (name == "p_coh" and self.z_coh_blocks is not None) else None
        arr = np.asarray(blocks)
        _req(arr.ndim == 2, f"{name}_blocks must be 2-D (n_blocks, n_grid).")
        if self.block_weights is None:
            return np.mean(arr, axis=0)
        w = np.asarray(self.block_weights, dtype=np.float64)
        _req(float(np.sum(w)) > 0.0, "block_weights must have positive sum.")
        return np.sum(arr * (w[:, None] / float(np.sum(w))), axis=0)


@dataclass(frozen=True)
class AdaptiveBands:
    nrl_bp: float
    core: tuple[float, float]
    trough_linker: tuple[float, float]
    neighbor_core: tuple[float, float]


@dataclass(frozen=True)
class Q1ChannelStats:
    channel: str
    is_rotational: bool
    cmf_estimate: float
    cmf_ci95: tuple[float, float]
    neighbor_core_contrast: float
    t_stat: float
    p_raw: float
    p_fwer: float


@dataclass(frozen=True)
class Q1Result:
    status: str
    bands: AdaptiveBands
    p_omnibus_fwer: float
    rotational_p_fwer: float
    gc_core_sign: str
    channels: dict[str, Q1ChannelStats]
    n_blocks: int
    n_perm: int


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


@dataclass(frozen=True)
class TssDualBarrierResult:
    status: str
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
    p_perm: float
    snr: float
    gc_beta_plus: float | None
    gc_beta_minus: float | None
    channel_fits: dict[str, dict[str, float]] = field(default_factory=dict)
    n_valid_points: int = 0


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


def build_valid_mask(x_bp: np.ndarray, *, holes: Sequence[tuple[float, float]] = (), valid_mask: np.ndarray | None = None, closed: bool = True) -> np.ndarray:
    """Boolean mask excluding arbitrary masked intervals on `x_bp`."""
    x = np.asarray(x_bp, dtype=np.float64)
    mask = np.isfinite(x) if valid_mask is None else (np.isfinite(x) & np.asarray(valid_mask, dtype=bool))
    _req(mask.shape == x.shape, "valid_mask shape must match x_bp.")
    for lo, hi in holes:
        a, b = (float(lo), float(hi)) if lo <= hi else (float(hi), float(lo))
        mask = mask & (~((x >= a) & (x <= b) if closed else (x >= a) & (x < b)))
    return mask


def compute_adaptive_bands(nrl_bp: float, core_half_bp: float = 40.0) -> AdaptiveBands:
    """Compute clade-adaptive core, trough_linker, and neighbor_core bands from NRL."""
    nrl = float(nrl_bp)
    _req(nrl > 60.0, "nrl_bp must exceed 60 bp.")
    return AdaptiveBands(nrl, (-float(core_half_bp), float(core_half_bp)), (0.5 * nrl - 15.0, 0.5 * nrl + 15.0), (nrl - 25.0, nrl + 25.0))


def kornberg_stryer_comb(x_bp: np.ndarray, d_bp: float, nrl_bp: float, gamma: float, sigma_step_bp: float, sigma0_bp: float = DEFAULT_SIGMA0_BP, max_k: int | None = None) -> np.ndarray:
    """Evaluate template-free Kornberg-Stryer damped nucleosome-array comb profile."""
    x, nrl, g = np.asarray(x_bp, dtype=np.float64), max(float(nrl_bp), 1.0), float(np.clip(gamma, 0.0, 1.0))
    k_lim = int(math.ceil(((float(np.max(np.abs(x))) if x.size else 500.0) + abs(d_bp)) / nrl)) + 1 if max_k is None else int(max_k)
    ks = np.arange(-k_lim, k_lim + 1, dtype=np.float64)
    ak, diff = np.abs(ks), x[None, :] - (float(d_bp) + ks * nrl)[:, None]
    return np.sum(np.where(ak == 0.0, 1.0, g**ak)[:, None] * np.exp(-0.5 * (diff * diff) / (float(sigma0_bp) ** 2 + ak * float(max(sigma_step_bp, 0.0)) ** 2)[:, None]), axis=0)


def tss_dual_barrier_bases(x_bp: np.ndarray, d_plus1_bp: float, d_minus1_bp: float, nrl_bp: float, gamma_plus: float, gamma_minus: float, sigma_step_bp: float, sigma0_bp: float = DEFAULT_SIGMA0_BP) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate downstream (+1, +2, ...) and upstream (-1, -2, ...) TSS barrier bases."""
    x, nrl = np.asarray(x_bp, dtype=np.float64), max(float(nrl_bp), 1.0)
    gp, gm = float(np.clip(gamma_plus, 0.0, 1.0)), float(np.clip(gamma_minus, 0.0, 1.0))
    ks = np.arange(0, int(math.ceil(((float(np.max(np.abs(x))) if x.size else 500.0) + 250.0) / nrl)) + 2, dtype=np.float64)
    var_k = (float(sigma0_bp) ** 2 + ks * float(max(sigma_step_bp, 0.0)) ** 2)[:, None]
    dp, dm = x[None, :] - (float(d_plus1_bp) + ks * nrl)[:, None], x[None, :] - (float(d_minus1_bp) - ks * nrl)[:, None]
    return np.sum(np.where(ks == 0.0, 1.0, gp**ks)[:, None] * np.exp(-0.5 * dp * dp / var_k), axis=0), np.sum(np.where(ks == 0.0, 1.0, gm**ks)[:, None] * np.exp(-0.5 * dm * dm / var_k), axis=0)


def loo_p_coh_from_blocks(z_blocks: np.ndarray, block_weights: np.ndarray | None = None) -> np.ndarray:
    """Exact leave-one-block-out degenerate U-statistic coherent power P_coh(x)."""
    z = np.asarray(z_blocks, dtype=np.complex128)
    _req(z.ndim == 2 and z.shape[0] >= 2, "z_blocks must be 2-D with >= 2 macro-blocks.")
    w = np.ones(z.shape[0], dtype=np.float64) if block_weights is None else np.asarray(block_weights, dtype=np.float64)
    _req(w.shape == (z.shape[0],), "block_weights length must match z_blocks.shape[0].")
    wz, denom = w[:, None] * z, float(np.sum(w) ** 2 - np.sum(w * w))
    _req(denom > 0.0, "Degenerate block_weights produce zero U-statistic denominator.")
    return np.real(np.abs(np.sum(wz, axis=0)) ** 2 - np.sum(np.abs(wz) ** 2, axis=0)) / denom


def cross_gyre_coherence(z_blocks: np.ndarray, x_bp: np.ndarray, *, valid_mask: np.ndarray | None = None, nrl_min_bp: float = NRL_MIN_BP, nrl_max_bp: float = NRL_MAX_BP) -> dict[str, float]:
    """Leave-one-block-out spatial cross-gyre rotational coherence C_gyre(Delta)."""
    z, x = np.asarray(z_blocks, dtype=np.complex128), np.asarray(x_bp, dtype=np.float64)
    _req(z.ndim == 2 and z.shape[0] >= 2 and z.shape[1] == x.size, "z_blocks shape must be (B>=2, G).")
    diffs, empty = np.diff(x), {"peak_abs_c_gyre": 0.0, "peak_delta_bp": float("nan"), "phase_jump_deg": float("nan")}
    dx = float(np.median(diffs))
    if dx <= 0.0 or not np.allclose(diffs, dx, atol=1e-6):
        return empty
    vm = (np.ones(x.size, dtype=bool) if valid_mask is None else np.asarray(valid_mask, dtype=bool)) & np.all(np.isfinite(z), axis=0)
    best, z_abs, sum_z, sum_abs = (-1.0, float("nan"), float("nan")), np.abs(z), np.sum(z, axis=0), np.sum(np.abs(z), axis=0)
    for lag in range(max(1, int(math.ceil(nrl_min_bp / dx))), min(x.size - 2, int(math.floor(nrl_max_bp / dx))) + 1):
        ok = vm[:-lag] & vm[lag:]
        if int(np.sum(ok)) >= 5:
            den = float(np.sum((sum_abs[:-lag] * sum_abs[lag:] - np.sum(z_abs[:, :-lag] * z_abs[:, lag:], axis=0))[ok]))
            if den > 1e-18:
                cv = complex(np.sum((sum_z[:-lag] * np.conj(sum_z[lag:]) - np.sum(z[:, :-lag] * np.conj(z[:, lag:]), axis=0))[ok])) / den
                if abs(cv) > best[0]:
                    best = (abs(cv), lag * dx, math.degrees(math.atan2(cv.imag, cv.real)))
    return empty if best[0] < 0.0 else {"peak_abs_c_gyre": float(best[0]), "peak_delta_bp": float(best[1]), "phase_jump_deg": float(best[2])}


def _debiased_p_coh_rows(z_rows: np.ndarray) -> np.ndarray:
    n, s = int(z_rows.shape[0]), np.sum(z_rows, axis=0)
    p_sum = np.real(s.real * s.real + s.imag * s.imag)
    return p_sum if n < 2 else (p_sum - np.sum(z_rows.real * z_rows.real + z_rows.imag * z_rows.imag, axis=0)) / float(n * (n - 1))


def profiles_from_stft_km(
    seqs_or_signals: Sequence[str] | np.ndarray, *, twin_seqs_or_signals: Sequence[str] | np.ndarray | None = None, block_ids: Sequence[int] | np.ndarray | None = None, twin_block_ids: Sequence[int] | np.ndarray | None = None, half_win: int = 550, is_half: bool = False, holes: Sequence[tuple[float, float]] | None = None, channel: str = "WW-SS", w12: Sequence[complex] | np.ndarray | None = None, offsets: np.ndarray | None = None, stft_half_w: float = 40.0, mode: str = "km8", f0: float = F0_TARGET, incoh_metric: str = "km_log_ratio", compute_composition: bool = True
) -> tuple[PositioningProfiles, dict[str, Any]]:
    """Build PositioningProfiles directly from `pos_lab.masking_gls` + `pos_lab.incoh_power`."""
    need_ev = block_ids is not None
    ev_out = stft_km_incoh_profile(seqs_or_signals, half_win=half_win, is_half=is_half, holes=holes, channel=channel, w12=w12, offsets=offsets, stft_half_w=stft_half_w, mode=mode, f0=f0, return_per_event=need_ev, compute_composition=compute_composition)
    stft_ev, weights, inc_ev = ev_out["stft"], ev_out["weights"], ev_out["incoh"]
    n_sb, vm = int(weights.freqs_sb.size), np.asarray(stft_ev.valid_mask, dtype=bool)
    z_coh, p_coh, q_incoh = stft_ev.z_mean[:, 0], stft_ev.p_coh_debiased[:, 0], getattr(inc_ev, incoh_metric)
    d_gc = None if stft_ev.gc_profile is None else (stft_ev.gc_profile - float(np.nanmean(stft_ev.gc_profile)))
    d_pat = None if stft_ev.poly_at_profile is None else (stft_ev.poly_at_profile - float(np.nanmean(stft_ev.poly_at_profile)))
    meta: dict[str, Any] = {"stft_ev": stft_ev, "weights": weights, "incoh_ev": inc_ev, "coding_sentinel": ev_out["coding_sentinel"]}
    stft_tw = None
    paired_key = "q_km_log" if incoh_metric == "km_log_ratio" else ("q_nonneg_log" if incoh_metric == "nonnegative_log_ratio" else "delta_km_linear_norm")
    if twin_seqs_or_signals is not None:
        stft_tw = stft_km_incoh_profile(twin_seqs_or_signals, half_win=half_win, is_half=is_half, holes=holes, channel=channel, w12=w12, offsets=stft_ev.offsets, stft_half_w=stft_half_w, mode=mode, f0=f0, return_per_event=need_ev, compute_composition=compute_composition)["stft"]
        vm, z_coh, p_coh = vm & np.asarray(stft_tw.valid_mask, dtype=bool), stft_ev.z_mean[:, 0] - stft_tw.z_mean[:, 0], stft_ev.p_coh_debiased[:, 0] - stft_tw.p_coh_debiased[:, 0]
        paired = compute_paired_km_log_ratio(stft_ev.p_incoh_norm[:, 0], stft_ev.p_incoh_norm[:, 1 : 1 + n_sb], stft_tw.p_incoh_norm[:, 0], stft_tw.p_incoh_norm[:, 1 : 1 + n_sb], weights)
        q_incoh = paired[paired_key]
        if stft_ev.gc_profile is not None and stft_tw.gc_profile is not None:
            d_gc, d_pat = stft_ev.gc_profile - stft_tw.gc_profile, stft_ev.poly_at_profile - stft_tw.poly_at_profile
        meta["stft_tw"], meta["paired_incoh"] = stft_tw, paired
    z_blk, p_blk, q_blk = None, None, None
    if block_ids is not None and stft_ev.z_per_event is not None and stft_ev.p_per_event_norm is not None:
        bids = np.asarray(block_ids)
        _req(bids.shape == (stft_ev.n_events,), "block_ids length must match number of events.")
        if stft_tw is not None and stft_tw.z_per_event is not None and stft_tw.p_per_event_norm is not None:
            tw_bids = bids if twin_block_ids is None else np.asarray(twin_block_ids)
            _req(tw_bids.shape == (stft_tw.n_events,), "twin_block_ids length must match number of twin events.")
            uniq = np.intersect1d(np.unique(bids), np.unique(tw_bids))
            _req(uniq.size >= 2, "Need >= 2 shared macro-blocks between events and twins.")
            z_blk = np.asarray([np.mean(stft_ev.z_per_event[bids == bv, :, 0], axis=0) - np.mean(stft_tw.z_per_event[tw_bids == bv, :, 0], axis=0) for bv in uniq], dtype=np.complex128)
            p_blk = np.asarray([_debiased_p_coh_rows(stft_ev.z_per_event[bids == bv, :, 0]) - _debiased_p_coh_rows(stft_tw.z_per_event[tw_bids == bv, :, 0]) for bv in uniq], dtype=np.float64)
            q_blk = np.asarray([compute_paired_km_log_ratio(pe[:, 0], pe[:, 1 : 1 + n_sb], pt[:, 0], pt[:, 1 : 1 + n_sb], weights)[paired_key] for bv in uniq for pe in (np.mean(stft_ev.p_per_event_norm[bids == bv, :, : 1 + n_sb], axis=0),) for pt in (np.mean(stft_tw.p_per_event_norm[tw_bids == bv, :, : 1 + n_sb], axis=0),)], dtype=np.float64)
        else:
            uniq = np.unique(bids)
            z_blk = np.asarray([np.mean(stft_ev.z_per_event[bids == bv, :, 0], axis=0) for bv in uniq], dtype=np.complex128)
            q_blk = np.asarray([getattr(compute_km_incoh_contrast(pb[:, 0], pb[:, 1 : 1 + n_sb], weights, v_gain_f0=stft_ev.v_gain[:, 0], v_ref_f0=float(stft_ev.v_ref[0])), incoh_metric) for bv in uniq for pb in (np.mean(stft_ev.p_per_event_norm[bids == bv, :, : 1 + n_sb], axis=0),)], dtype=np.float64)
    return PositioningProfiles(x_bp=stft_ev.offsets, valid_mask=vm, holes=() if holes is None else tuple((float(a), float(b)) for a, b in holes), p_coh=p_coh, q_incoh=q_incoh, z_coh=z_coh, delta_gc=d_gc, delta_poly_at=d_pat, p_coh_blocks=p_blk, z_coh_blocks=z_blk, q_incoh_blocks=q_blk), meta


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


def _collect_fit_channels(profiles: PositioningProfiles, base_mask: np.ndarray) -> list[dict[str, Any]]:
    items, has_rot = [], False
    for name, is_rot, weight in (("p_coh", True, 1.0), ("q_incoh", True, 1.0), ("delta_gc", False, 0.5), ("delta_poly_at", False, 0.5)):
        arr = profiles.mean_channel(name)
        if arr is None:
            continue
        y = np.asarray(arr, dtype=np.float64)
        mask = base_mask & np.isfinite(y)
        if int(np.sum(mask)) < 8:
            continue
        yv = y[mask]
        yc = yv - float(np.mean(yv))
        tss = float(np.dot(yc, yc))
        if tss > 1e-30:
            has_rot = has_rot or is_rot
            blk = getattr(profiles, f"{name}_blocks")
            items.append({"name": name, "is_rot": is_rot, "weight": weight, "y": y, "mask": mask, "yv": yv, "yc": yc, "tss": tss, "blocks": None if blk is None else np.asarray(blk, dtype=np.float64)})
    _req(bool(items), "No valid positioning channels with finite variation found.")
    if not has_rot:
        for it in items:
            it["weight"] = 1.0
    return items


def _resample_channels(block_chs: list[dict[str, Any]], idx: np.ndarray) -> list[dict[str, Any]]:
    return [{"name": c["name"], "is_rot": c["is_rot"], "weight": c["weight"], "y": yb, "mask": c["mask"], "yv": yvb, "yc": ycb, "tss": max(float(np.dot(ycb, ycb)), 1e-30), "blocks": None} for c in block_chs for yb in (np.mean(c["blocks"][idx], axis=0),) for yvb in (yb[c["mask"]],) for ycb in (yvb - float(np.mean(yvb)),)]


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
            loss, w_tot = loss + ch["weight"] * np.clip(1.0 - (b * b * ss_e) / max(float(np.dot(yc, yc)), 1e-30), 0.0, 1.0), w_tot + ch["weight"]
    return loss / max(w_tot, 1e-12)


def _perm_max_r2(block_chs: list[dict[str, Any]], e_mat: np.ndarray, signs: np.ndarray) -> float:
    n_perm, n_blocks = signs.shape
    obs, perm, w_tot = 0.0, np.zeros(n_perm, dtype=np.float64), sum(c["weight"] for c in block_chs)
    for ch in block_chs:
        ec = e_mat[:, ch["mask"]] - np.mean(e_mat[:, ch["mask"]], axis=1, keepdims=True)
        ss_e = np.maximum(np.sum(ec * ec, axis=1), 1e-18)
        bo = np.maximum((ec @ ch["yc"]) / ss_e, 0.0) if ch["is_rot"] else (ec @ ch["yc"]) / ss_e
        obs += (ch["weight"] / w_tot) * float(np.max((bo * bo * ss_e) / ch["tss"]))
        yp = (signs @ ch["blocks"][:, ch["mask"]]) / float(n_blocks)
        ycp = yp - np.mean(yp, axis=1, keepdims=True)
        bp = np.maximum((ycp @ ec.T) / ss_e[None, :], 0.0) if ch["is_rot"] else (ycp @ ec.T) / ss_e[None, :]
        perm += (ch["weight"] / w_tot) * np.max((bp * bp * ss_e[None, :]) / np.maximum(np.sum(ycp * ycp, axis=1), 1e-30)[:, None], axis=1)
    return float((1 + int(np.sum(perm >= obs))) / (n_perm + 1))


def _estimate_noise_var_1d(y_valid: np.ndarray) -> float:
    if y_valid.size < 5:
        return max(float(np.var(y_valid)), 1e-12)
    d2 = y_valid[2:] - 2.0 * y_valid[1:-1] + y_valid[:-2]
    sigma = (float(np.median(np.abs(d2 - float(np.median(d2))))) / 0.67448975) / math.sqrt(6.0)
    return max(sigma * sigma, max(float(np.var(y_valid)) * 1e-4, 1e-18))


def _channel_snr(ch: dict[str, Any], pred_valid: np.ndarray) -> float:
    se_rms = math.sqrt(_estimate_noise_var_1d(ch["yv"])) if ch["blocks"] is None else math.sqrt(max(float(np.mean(np.var(ch["blocks"][:, ch["mask"]], axis=0, ddof=1) / ch["blocks"].shape[0])), 1e-30))
    return float(np.std(pred_valid)) / max(se_rms, 1e-18)


def _estimate_c_eff_from_blocks(blocks: np.ndarray, mask: np.ndarray) -> float:
    resid = blocks[:, mask] - np.mean(blocks[:, mask], axis=0, keepdims=True)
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
    params = [(float(df * n0), float(n0), g, 8.0) for n0 in np.linspace(*nrl_bounds, 16) for df in np.linspace(-0.5, 0.5, 16, endpoint=False) for g in (0.35, 0.70, 0.92)] + [(float(ds), 180.0, 0.0, 0.0) for ds in np.linspace(-95.0, 95.0, 20)]
    return params, np.asarray([kornberg_stryer_comb(x_bp, *p, sigma0_bp) for p in params], dtype=np.float64)


def _fit_damped_array_point(x_bp: np.ndarray, channels: list[dict[str, Any]], *, sigma0_bp: float = DEFAULT_SIGMA0_BP, nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), warm_start: tuple[float, float, float, float] | None = None, n_starts: int = 4, precomputed_grid: tuple[list[tuple[float, float, float, float]], np.ndarray] | None = None) -> tuple[tuple[float, float, float, float], float, dict[str, dict[str, float]]]:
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


def evaluate_q1_adaptive(profiles: PositioningProfiles, *, nrl_bp: float = 186.0, core_half_bp: float = 40.0, center_offset_bp: float = 0.0, n_perm: int = 1000, n_boot: int = 200, alpha: float = 0.05, seed: int = 42) -> Q1Result:
    """Adaptive Q1 core-vs-linker contrast with shared-sign-flip FWER p-values & 95% CIs."""
    x, vm, bands = profiles.resolved_x(), profiles.resolved_valid_mask(), compute_adaptive_bands(nrl_bp, core_half_bp=core_half_bp)
    rel = np.abs(x - float(center_offset_bp))
    core_m, link_m, neigh_m = vm & (rel <= core_half_bp), vm & (rel >= bands.trough_linker[0]) & (rel <= bands.trough_linker[1]), vm & (rel >= bands.neighbor_core[0]) & (rel <= bands.neighbor_core[1])
    _req(int(np.sum(core_m)) > 0 and int(np.sum(link_m)) > 0, "Adaptive Q1 core or trough_linker band has zero valid points.")
    lin_specs = [("p_coh", True, profiles.p_coh_blocks), ("q_incoh", True, profiles.q_incoh_blocks), ("delta_gc", False, profiles.delta_gc_blocks), ("delta_poly_at", False, profiles.delta_poly_at_blocks)]
    use_z = profiles.p_coh_blocks is None and profiles.z_coh_blocks is not None
    b_lens = [np.asarray(b).shape[0] for _, _, b in lin_specs if b is not None] + ([np.asarray(profiles.z_coh_blocks).shape[0]] if use_z else [])
    _req(bool(b_lens) and len(set(b_lens)) == 1 and b_lens[0] >= 4, "evaluate_q1_adaptive requires block arrays sharing n_blocks >= 4.")
    n_b, rng = b_lens[0], np.random.default_rng(int(seed))
    signs, boot_idx = rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b)), rng.integers(0, n_b, size=(int(n_boot), n_b))
    obs_t, perm_t, est_cmf, ci_cmf, est_nc, is_rot_m = {}, {}, {}, {}, {}, {}
    if use_z:
        zb = np.asarray(profiles.z_coh_blocks, dtype=np.complex128)
        cm, lm, nm = core_m & np.all(np.isfinite(zb), axis=0), link_m & np.all(np.isfinite(zb), axis=0), neigh_m & np.all(np.isfinite(zb), axis=0)
        p_obs, zc, zl, denom = loo_p_coh_from_blocks(zb), zb[:, cm], zb[:, lm], float(n_b * (n_b - 1))
        obs_v = float(np.mean(p_obs[cm]) - np.mean(p_obs[lm]))
        pv = np.mean((np.abs(signs @ zc) ** 2 - np.sum(np.abs(zc) ** 2, axis=0)[None, :]) / denom, axis=1) - np.mean((np.abs(signs @ zl) ** 2 - np.sum(np.abs(zl) ** 2, axis=0)[None, :]) / denom, axis=1)
        sd_p = max(float(np.std(pv, ddof=1)), 1e-18)
        obs_t["p_coh"], perm_t["p_coh"], est_cmf["p_coh"], is_rot_m["p_coh"] = obs_v / sd_p, pv / sd_p, obs_v, True
        est_nc["p_coh"] = float(np.mean(p_obs[nm]) - np.mean(p_obs[lm])) if int(np.sum(nm)) > 0 else float("nan")
        bv = np.array([float(np.mean(pb[cm]) - np.mean(pb[lm])) for bi in range(int(n_boot)) for pb in (loo_p_coh_from_blocks(zb, block_weights=np.bincount(boot_idx[bi], minlength=n_b).astype(np.float64)),)], dtype=np.float64)
        ci_cmf["p_coh"] = (float(np.percentile(bv, 2.5)), float(np.percentile(bv, 97.5)))
    for name, is_rot, blk in lin_specs:
        if blk is None:
            continue
        arr = np.asarray(blk, dtype=np.float64)
        cm, lm, nm = core_m & np.all(np.isfinite(arr), axis=0), link_m & np.all(np.isfinite(arr), axis=0), neigh_m & np.all(np.isfinite(arr), axis=0)
        if int(np.sum(cm)) > 0 and int(np.sum(lm)) > 0:
            cb = np.mean(arr[:, cm], axis=1) - np.mean(arr[:, lm], axis=1)
            norm = math.sqrt(max(float(np.dot(cb, cb)), 1e-30))
            obs_t[name], perm_t[name], est_cmf[name], is_rot_m[name] = float(np.sum(cb)) / norm, (signs @ cb) / norm, float(np.mean(cb)), is_rot
            est_nc[name] = float(np.mean(np.mean(arr[:, nm], axis=1) - np.mean(arr[:, lm], axis=1))) if int(np.sum(nm)) > 0 else float("nan")
            ci_cmf[name] = (float(np.percentile(np.mean(cb[boot_idx], axis=1), 2.5)), float(np.percentile(np.mean(cb[boot_idx], axis=1), 97.5)))
    _req(bool(obs_t), "No channels survived valid-mask band filtering in evaluate_q1_adaptive.")
    max_perm, rot_names = np.max(np.column_stack([np.abs(v) for v in perm_t.values()]), axis=1), [k for k, v in is_rot_m.items() if v]
    max_rot_perm = np.max(np.column_stack([np.abs(perm_t[k]) for k in rot_names]), axis=1) if rot_names else None
    ch_res = {k: Q1ChannelStats(k, is_rot_m[k], est_cmf[k], ci_cmf[k], est_nc[k], obs_t[k], float((1 + int(np.sum(np.abs(perm_t[k]) >= abs(obs_t[k])))) / (int(n_perm) + 1)), float((1 + int(np.sum(max_perm >= abs(obs_t[k])))) / (int(n_perm) + 1))) for k in obs_t}
    p_omni = float((1 + int(np.sum(max_perm >= max(abs(v) for v in obs_t.values())))) / (int(n_perm) + 1))
    p_rot = 1.0 if max_rot_perm is None else float((1 + int(np.sum(max_rot_perm >= max(abs(obs_t[k]) for k in rot_names)))) / (int(n_perm) + 1))
    gc_sign = "UNAVAILABLE" if "delta_gc" not in ch_res else ("FLAT" if ch_res["delta_gc"].p_fwer > alpha else ("GC_RICH_CORE" if ch_res["delta_gc"].cmf_estimate > 0.0 else "AT_RICH_CORE"))
    status = "NULL_FLAT" if p_omni > alpha else ("ROTATIONAL_CORE_ENRICHED" if any(ch_res[k].p_fwer <= alpha and ch_res[k].cmf_estimate > 0.0 for k in rot_names) else ("LINKER_NFR_ENRICHED" if any(ch_res[k].p_fwer <= alpha and ch_res[k].cmf_estimate < 0.0 for k in rot_names) else "COMPOSITIONAL_ONLY"))
    return Q1Result(status, bands, p_omni, p_rot, gc_sign, ch_res, n_b, int(n_perm))


def evaluate_q2_q3_array(profiles: PositioningProfiles, *, sigma0_bp: float = DEFAULT_SIGMA0_BP, nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), n_perm: int = 200, n_boot: int = 100, alpha: float = 0.05, r2_min: float = 0.20, snr_min: float = 3.0, gamma_min: float = 0.15, max_d_ci_width_bp: float = 40.0, max_nrl_ci_width_bp: float = 30.0, seed: int = 42) -> ArrayFitResult:
    """Fit Kornberg-Stryer damped array (Q2/Q3) with block-clustered CIs & UNRESOLVED gate."""
    x, vm = profiles.resolved_x(), profiles.resolved_valid_mask()
    channels, coarse_grid = _collect_fit_channels(profiles, vm), _build_comb_grid(x, sigma0_bp, nrl_bounds)
    (d_hat, nrl_hat, g_hat, ss_hat), best_loss, fits = _fit_damped_array_point(x, channels, sigma0_bp=sigma0_bp, nrl_bounds=nrl_bounds, precomputed_grid=coarse_grid)
    r2_joint = max(0.0, 1.0 - best_loss)
    r2_single = max(0.0, 1.0 - min(_score_comb(x, channels, float(ds), nrl_hat, 0.0, 0.0, sigma0_bp)[0] for ds in np.linspace(-0.5 * nrl_hat, 0.5 * nrl_hat, 25)))
    e_fit = kornberg_stryer_comb(x, d_hat, nrl_hat, g_hat, ss_hat, sigma0_bp)
    profile_snr = max(_channel_snr(ch, fits[ch["name"]]["beta"] * e_fit[ch["mask"]]) for ch in channels)
    block_chs, rng = [c for c in channels if c["blocks"] is not None], np.random.default_rng(int(seed))
    if block_chs:
        n_b = block_chs[0]["blocks"].shape[0]
        e_pmat = np.asarray([kornberg_stryer_comb(x, float(df * n0), float(n0), 0.70, 8.0, sigma0_bp) for n0 in np.linspace(*nrl_bounds, 12) for df in np.linspace(-0.5, 0.5, 12, endpoint=False)], dtype=np.float64)
        p_perm = _perm_max_r2(block_chs, e_pmat, rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b)))
        boots = [_fit_damped_array_point(x, _resample_channels(block_chs, rng.integers(0, n_b, size=n_b)), sigma0_bp=sigma0_bp, nrl_bounds=nrl_bounds, warm_start=(d_hat, nrl_hat, g_hat, ss_hat), n_starts=2, precomputed_grid=coarse_grid)[0] for _ in range(int(n_boot))]
        d_b, nrl_b = np.array([_wrap_shift(pb[0] - d_hat, nrl_hat) + d_hat for pb in boots]), np.array([pb[1] for pb in boots])
        d_ci, nrl_ci = (float(np.percentile(d_b, 2.5)), float(np.percentile(d_b, 97.5))), (float(np.percentile(nrl_b, 2.5)), float(np.percentile(nrl_b, 97.5)))
    else:
        p_perm, hd, hn = (0.0 if (r2_joint >= r2_min and profile_snr >= snr_min) else 1.0), 1.96 * max(1.5, 25.0 / max(profile_snr, 0.25)), 1.96 * max(1.5, 30.0 / max(profile_snr * max(g_hat, 0.05), 0.1))
        d_ci, nrl_ci = (d_hat - hd, d_hat + hd), (max(nrl_bounds[0], nrl_hat - hn), min(nrl_bounds[1], nrl_hat + hn))
    rot_chs = [c["name"] for c in channels if c["is_rot"]]
    rot_ok = (not rot_chs) or any(fits[k]["beta"] > 0.0 and fits[k]["r2"] >= 0.5 * r2_min for k in rot_chs)
    q2_ok = p_perm <= alpha and rot_ok and r2_joint >= r2_min and profile_snr >= snr_min and (d_ci[1] - d_ci[0]) <= max_d_ci_width_bp
    q3_ok = q2_ok and g_hat >= gamma_min and (r2_joint - r2_single) >= 0.04 and (nrl_ci[1] - nrl_ci[0]) <= max_nrl_ci_width_bp
    gc_b = None if "delta_gc" not in fits else float(fits["delta_gc"]["beta"])
    gc_sign = "UNAVAILABLE" if gc_b is None else ("FLAT" if (not q2_ok or fits["delta_gc"]["r2"] < 0.05) else ("GC_RICH_CORE" if gc_b > 0.0 else "AT_RICH_CORE"))
    cg = None if profiles.z_coh_blocks is None else cross_gyre_coherence(profiles.z_coh_blocks, x, valid_mask=vm, nrl_min_bp=nrl_bounds[0], nrl_max_bp=nrl_bounds[1])
    return ArrayFitResult("RESOLVED" if q2_ok else "UNRESOLVED", "RESOLVED" if q3_ok else "UNRESOLVED", float(d_hat), d_ci, float(nrl_hat), nrl_ci, float(g_hat), float(ss_hat), float(sigma0_bp), float(r2_joint), float(r2_single), float(p_perm), float(profile_snr), gc_b, gc_sign, fits, cg, int(np.sum(vm)))


def _score_tss(x_bp: np.ndarray, channels: list[dict[str, Any]], dp: float, dm: float, nrl: float, gp: float, gm: float, ss: float, s0: float) -> tuple[float, dict[str, dict[str, float]]]:
    (ep, em), loss, w_tot, fits = tss_dual_barrier_bases(x_bp, dp, dm, nrl, gp, gm, ss, s0), 0.0, 0.0, {}
    for ch in channels:
        a, bp, bm, rss, r2 = _fit_2basis(ep[ch["mask"]], em[ch["mask"]], ch["yv"], nonneg=ch["is_rot"])
        loss, w_tot, fits[ch["name"]] = loss + ch["weight"] * (rss / ch["tss"]), w_tot + ch["weight"], {"intercept": a, "beta_plus": bp, "beta_minus": bm, "r2": r2}
    return loss / max(w_tot, 1e-12), fits


def _fit_tss_point(x_bp: np.ndarray, channels: list[dict[str, Any]], *, sigma0_bp: float = DEFAULT_SIGMA0_BP, d_plus1_bounds: tuple[float, float] = TSS_D_PLUS1_BOUNDS, d_minus1_bounds: tuple[float, float] = TSS_D_MINUS1_BOUNDS, nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), warm_start: tuple[float, float, float, float, float, float] | None = None, n_starts: int = 3, dn_cache: tuple[list[tuple[float, float, float]], np.ndarray] | None = None) -> tuple[tuple[float, float, float, float, float, float], float, dict[str, dict[str, float]]]:
    starts: list[tuple[float, float, float, float, float, float]] = [] if warm_start is None else [warm_start]
    dn_p, dn_m = dn_cache if dn_cache is not None else ([(float(dp), float(n0), gp) for dp in np.linspace(*d_plus1_bounds, 15) for n0 in np.linspace(*nrl_bounds, 16) for gp in (0.45, 0.78)], np.empty(0))
    if dn_cache is None:
        dn_m = np.asarray([tss_dual_barrier_bases(x_bp, dp, -150.0, n0, gp, 0.0, 8.0, sigma0_bp)[0] for dp, n0, gp in dn_p], dtype=np.float64)
    top_dn: list[tuple[float, float, float]] = []
    for idx in np.argsort(_grid_loss_1basis(dn_m, channels, side_mask=(x_bp >= 0.0))):
        c = dn_p[int(idx)]
        if all(abs(c[0] - p[0]) >= 12.0 or abs(c[1] - p[1]) >= 12.0 for p in top_dn):
            top_dn.append(c)
        if len(top_dn) >= max(n_starts, 2):
            break
    for dp, n0, gp in top_dn:
        up_p = [(float(dm), gm) for dm in np.linspace(*d_minus1_bounds, 19) for gm in (0.0, 0.50, 0.80)]
        dm_b, gm_b = up_p[int(np.argmin(_grid_loss_1basis(np.asarray([tss_dual_barrier_bases(x_bp, dp, dm, n0, gp, gm, 8.0, sigma0_bp)[1] for dm, gm in up_p], dtype=np.float64), channels, side_mask=(x_bp <= 0.0))))]
        starts.append((dp, dm_b, n0, gp, gm_b, 8.0))
    best_loss, best_p = float("inf"), starts[0]
    for st in starts[: max(n_starts, 1)]:
        st_l = _score_tss(x_bp, channels, *st, sigma0_bp)[0]
        if st_l < best_loss:
            best_loss, best_p = st_l, st
        loc_b = [(max(d_plus1_bounds[0], st[0] - 25.0), min(d_plus1_bounds[1], st[0] + 25.0)), (max(d_minus1_bounds[0], st[1] - 25.0), min(d_minus1_bounds[1], st[1] + 25.0)), (max(nrl_bounds[0], st[2] - 18.0), min(nrl_bounds[1], st[2] + 18.0)), GAMMA_BOUNDS, GAMMA_BOUNDS, SIGMA_STEP_BOUNDS]
        res = minimize(lambda th: _score_tss(x_bp, channels, float(th[0]), float(th[1]), float(th[2]), float(th[3]), float(th[4]), float(th[5]), sigma0_bp)[0], x0=np.asarray(st, dtype=np.float64), method="Powell", bounds=loc_b, options={"xtol": 1e-3, "ftol": 1e-5, "maxiter": 350})
        if float(res.fun) < best_loss:
            best_loss, best_p = float(res.fun), tuple(float(v) for v in res.x)  # type: ignore[assignment]
    final_loss, fits = _score_tss(x_bp, channels, *best_p, sigma0_bp)
    return best_p, final_loss, fits


def fit_tss_dual_barrier(profiles: PositioningProfiles, *, promoter_hole: tuple[float, float] | None = (-35.0, 10.0), sigma0_bp: float = DEFAULT_SIGMA0_BP, d_plus1_bounds: tuple[float, float] = TSS_D_PLUS1_BOUNDS, d_minus1_bounds: tuple[float, float] = TSS_D_MINUS1_BOUNDS, nrl_bounds: tuple[float, float] = (NRL_MIN_BP, NRL_MAX_BP), n_perm: int = 200, n_boot: int = 80, alpha: float = 0.05, r2_min: float = 0.20, snr_min: float = 3.0, seed: int = 42) -> TssDualBarrierResult:
    """Fit Exp T-TSS +1/-1 dual-barrier model with core-promoter masking & block CIs."""
    x = profiles.resolved_x()
    vm = build_valid_mask(x, holes=list(profiles.holes) + ([] if promoter_hole is None else [promoter_hole]), valid_mask=profiles.valid_mask)
    channels = _collect_fit_channels(profiles, vm)
    dn_p = [(float(dp0), float(n0), gp0) for dp0 in np.linspace(*d_plus1_bounds, 15) for n0 in np.linspace(*nrl_bounds, 16) for gp0 in (0.45, 0.78)]
    dn_cache = (dn_p, np.asarray([tss_dual_barrier_bases(x, dp0, -150.0, n0, gp0, 0.0, 8.0, sigma0_bp)[0] for dp0, n0, gp0 in dn_p], dtype=np.float64))
    p_hat, best_loss, fits = _fit_tss_point(x, channels, sigma0_bp=sigma0_bp, d_plus1_bounds=d_plus1_bounds, d_minus1_bounds=d_minus1_bounds, nrl_bounds=nrl_bounds, dn_cache=dn_cache)
    dp, dm, nrl, gp, gm, ss = p_hat
    r2_joint, (ep, em) = max(0.0, 1.0 - best_loss), tss_dual_barrier_bases(x, dp, dm, nrl, gp, gm, ss, sigma0_bp)
    snr = max(_channel_snr(ch, fits[ch["name"]]["beta_plus"] * ep[ch["mask"]] + fits[ch["name"]]["beta_minus"] * em[ch["mask"]]) for ch in channels)
    block_chs, rng = [c for c in channels if c["blocks"] is not None], np.random.default_rng(int(seed))
    if block_chs:
        n_b = block_chs[0]["blocks"].shape[0]
        b_grid = np.asarray([tss_dual_barrier_bases(x, float(dp0), -150.0, float(n0), 0.70, 0.50, 8.0, sigma0_bp)[0] for dp0 in np.linspace(*d_plus1_bounds, 6) for n0 in np.linspace(*nrl_bounds, 6)], dtype=np.float64)
        p_perm = _perm_max_r2(block_chs, b_grid, rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b)))
        boots = [_fit_tss_point(x, _resample_channels(block_chs, rng.integers(0, n_b, size=n_b)), sigma0_bp=sigma0_bp, d_plus1_bounds=d_plus1_bounds, d_minus1_bounds=d_minus1_bounds, nrl_bounds=nrl_bounds, warm_start=p_hat, n_starts=2, dn_cache=dn_cache)[0] for _ in range(int(n_boot))]
        dp_b, dm_b, nrl_b = np.array([b[0] for b in boots]), np.array([b[1] for b in boots]), np.array([b[2] for b in boots])
        nfr_b = (dp_b - dm_b) - NUCLEOSOME_CORE_BP
        dp_ci, dm_ci, nrl_ci, nfr_ci = (float(np.percentile(dp_b, 2.5)), float(np.percentile(dp_b, 97.5))), (float(np.percentile(dm_b, 2.5)), float(np.percentile(dm_b, 97.5))), (float(np.percentile(nrl_b, 2.5)), float(np.percentile(nrl_b, 97.5))), (float(np.percentile(nfr_b, 2.5)), float(np.percentile(nfr_b, 97.5)))
    else:
        p_perm, hw, nfr0 = (0.0 if (r2_joint >= r2_min and snr >= snr_min) else 1.0), 1.96 * max(1.5, 25.0 / max(snr, 0.25)), (dp - dm) - NUCLEOSOME_CORE_BP
        dp_ci, dm_ci, nrl_ci, nfr_ci = (dp - hw, dp + hw), (dm - hw, dm + hw), (max(nrl_bounds[0], nrl - hw), min(nrl_bounds[1], nrl + hw)), (nfr0 - 1.414 * hw, nfr0 + 1.414 * hw)
    rot_chs = [c["name"] for c in channels if c["is_rot"]]
    rot_ok = (not rot_chs) or any(fits[k]["beta_plus"] > 0.0 and fits[k]["r2"] >= 0.5 * r2_min for k in rot_chs)
    resolved = p_perm <= alpha and rot_ok and r2_joint >= r2_min and snr >= snr_min and (dp_ci[1] - dp_ci[0]) <= 35.0 and (nrl_ci[1] - nrl_ci[0]) <= 30.0
    gc_fit, gap = fits.get("delta_gc"), float(dp - dm)
    return TssDualBarrierResult("RESOLVED" if resolved else "UNRESOLVED", float(dp), dp_ci, float(dm), dm_ci, float(nrl), nrl_ci, float(gap - NUCLEOSOME_CORE_BP), nfr_ci, gap, float(gp), float(gm), float(ss), float(sigma0_bp), float(r2_joint), float(p_perm), float(snr), None if gc_fit is None else float(gc_fit["beta_plus"]), None if gc_fit is None else float(gc_fit["beta_minus"]), fits, int(np.sum(vm)))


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


def evaluate_q4_shl_deconvolution(profiles: PositioningProfiles, *, s_grid_bp: np.ndarray | None = None, sigma_core_bp: float = DEFAULT_SIGMA0_BP, jitter_grid_bp: Sequence[float] = Q4_JITTER_GRID_BP, max_abs_x_bp: float = 200.0, c_eff: float | None = None, delta_ll_thresh: float = 6.0, min_shl_bp: float = 10.0, coh_snr_min: float = 3.5, env_r2_jitter_min: float = 0.30, n_perm: int = 400, n_boot: int = 80, alpha: float = 0.05, seed: int = 42) -> Q4DeconvolutionResult:
    """Q4 unoriented symmetric SHL offset via C2 coherent + 2-component NNLS deconvolution."""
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
    if zb is not None:
        z_sub, n_b = zb[:, sym_arr], zb.shape[0]
        var_z = max(float(np.mean(np.sum(np.abs(z_sub - z_sym[None, :]) ** 2, axis=0) / (n_b * (n_b - 1)))), 1e-18)
        c_use = _estimate_c_eff_from_blocks(zb, np.isin(np.arange(x.size), sym_arr)) if c_eff is None else float(c_eff)
    else:
        var_z, c_use = max(_estimate_noise_var_1d(np.real(z_sym)) + _estimate_noise_var_1d(np.imag(z_sym)), 1e-18), ((1.0 / 6.0) if c_eff is None else float(c_eff))
    e_max_c, rss_z_c = _c2_energy_curve(x_sym, z_sym, s_grid, sigma_core_bp)
    coh_snr, rng = math.sqrt(max(float(np.max(e_max_c)), 0.0) / max(var_z, 1e-18)), np.random.default_rng(int(seed))
    if zb is not None:
        z_sub = zb[:, sym_arr]
        z_perm = (rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), z_sub.shape[0])) @ z_sub) / float(z_sub.shape[0])
        obs_em, sc = float(np.max(e_max_c)), s_grid[::3]
        p_coh = float((1 + sum(float(np.max(_c2_energy_curve(x_sym, z_perm[pi], sc, sigma_core_bp)[0])) >= obs_em for pi in range(int(n_perm)))) / (int(n_perm) + 1))
    else:
        p_coh = 0.0 if coh_snr >= coh_snr_min else 1.0
    env_specs: list[tuple[str, np.ndarray, float, bool, np.ndarray | None]] = []
    for name, nn in (("q_incoh", True), ("delta_gc", False)):
        arr = profiles.mean_channel(name)
        if arr is not None and np.all(np.isfinite(np.asarray(arr, dtype=np.float64)[sym_arr])):
            yv, blk = np.asarray(arr, dtype=np.float64)[sym_arr], getattr(profiles, f"{name}_blocks")
            bs = None if blk is None else np.asarray(blk, dtype=np.float64)[:, sym_arr]
            vy = _estimate_noise_var_1d(yv) if bs is None else max(float(np.mean(np.var(bs, axis=0, ddof=1) / bs.shape[0])), 1e-18)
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
    if zb is not None:
        z_sub, n_b, s_b = zb[:, sym_arr], zb.shape[0], np.empty(int(n_boot), dtype=np.float64)
        for bi in range(int(n_boot)):
            idx = rng.integers(0, n_b, size=n_b)
            ll_b = (2.0 * _c2_energy_curve(x_sym, np.mean(z_sub[idx], axis=0), s_grid, sigma_core_bp)[1]) / var_z
            for _, _, vy, nn, bs in env_specs:
                if bs is not None and bs.shape[0] == n_b:
                    ll_b = ll_b + _q4_env_profile(np.mean(bs[idx], axis=0), t_tmpls, j_tmpls, nn)[0] / vy
            s_b[bi] = float(s_grid[int(np.argmin(ll_b))])
        s_ci = (float(np.percentile(s_b, 2.5)), float(np.percentile(s_b, 97.5)))
    else:
        hw = 1.96 * max(1.5, 15.0 / max(coh_snr, 0.5))
        s_ci = (max(0.0, s_hat - hw), min(float(s_grid[-1]), s_hat + hw))
    status = "IDENTIFIABLE_SHL" if (delta_ll > float(delta_ll_thresh) and s_hat >= float(min_shl_bp) and (s_ci[1] - s_ci[0]) <= 30.0) else "DYAD_CENTERED"
    return Q4DeconvolutionResult(status, s_hat, s_ci, float(delta_ll), float(p_coh), float(coh_snr), float(best_r2_env), float(pfrac), float(sj_hat), float(c_use), int(x_sym.size))


def oracle_broken_mouse_legacy(x_bp: np.ndarray, delta_gc: np.ndarray, *, p_coh: np.ndarray | None = None, valid_mask: np.ndarray | None = None) -> dict[str, Any]:
    """ORACLE_BROKEN_LEGACY: reproduces hardcoded mm9 [105, 195] flank & +GC=core bugs."""
    x, gc = np.asarray(x_bp, dtype=np.float64), np.asarray(delta_gc, dtype=np.float64)
    vm = build_valid_mask(x, valid_mask=valid_mask) & np.isfinite(gc)
    cm, fm = vm & (np.abs(x) <= 40.0), vm & (np.abs(x) >= 105.0) & (np.abs(x) <= 195.0)
    gc_cmf = float(np.mean(gc[cm]) - np.mean(gc[fm]))
    yc = gc[vm] - float(np.mean(gc[vm]))
    yn = max(float(np.linalg.norm(yc)), 1e-18)
    best_r, best_d = max(((float(np.dot(tc, yc)) / (max(float(np.linalg.norm(tc)), 1e-18) * yn), float(d)) for d in np.arange(-93.0, 93.5, 1.0) for t in (kornberg_stryer_comb(x[vm], float(d), 186.0, 0.70, 10.0, DEFAULT_SIGMA0_BP),) for tc in (t - float(np.mean(t)),)), key=lambda kv: kv[0])
    return {"oracle_broken": True, "legacy_mouse_flank_bp": (105.0, 195.0), "legacy_gc_cmf": gc_cmf, "legacy_p_coh_cmf": float("nan") if p_coh is None else float(np.mean(p_coh[cm]) - np.mean(p_coh[fm])), "legacy_q1_call": "CORE_ENRICHED" if gc_cmf > 0.0 else "LINKER_NFR_ENRICHED", "legacy_q2_d_hat_bp": best_d, "legacy_q2_signed_r": best_r}
