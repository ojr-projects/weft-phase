"""Profile container, unified STFT/KM builder, Q1 adaptive contrast & core geometry helpers.

Split cleanly from ``array_fit.py`` to keep every ``pos_lab`` module well under 680 LOC
with zero AST ``assert`` statements (``python3 -O`` safe). Fixes Pass 44 Steers & Pass 45:
- Steer 222: missing blocks (<2) always return ``UNRESOLVED_NO_BLOCKS`` + ``p = NaN``.
- Steer 223: explicit ``NRL_MIN_BP = 135.0``, ``NRL_MAX_BP = 235.0`` bounds + tolerance.
- Steer 224: single unified ``profiles_from_stft_km`` building matching block arrays for
  EVERY fitted channel (``p_coh`` when ``include_p_coh=True``, ``q_incoh``, ``delta_gc``,
  ``delta_poly_at``, plus ``z_coh``) both with and without twins.
- Steer 225: full ``NaN`` preservation and finite-only aggregation across assembly gaps.
- Steer 237/241: signed smooth Gaussian dome rival ``fit_smooth_dome_rival_r2`` (full & per-side ``keep_basis``).
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Sequence

import numpy as np

from investigations.tree_of_life.pos_lab.incoh_power import (
    compute_km_incoh_contrast, compute_paired_km_log_ratio, stft_km_incoh_profile,
)
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET

NRL_MIN_BP, NRL_MAX_BP, NRL_BOUNDARY_TOL_BP = 135.0, 235.0, 1.0
DEFAULT_SIGMA0_BP, NUCLEOSOME_CORE_BP = 42.0, 147.0
GAMMA_BOUNDS, SIGMA_STEP_BOUNDS = (0.0, 1.0), (0.0, 35.0)
TSS_D_PLUS1_BOUNDS, TSS_D_MINUS1_BOUNDS = (20.0, 160.0), (-250.0, -60.0)
Q4_JITTER_GRID_BP: tuple[float, ...] = (0.0, 10.0, 20.0, 30.0, 45.0, 65.0)
SMOOTH_RIVAL_SIGMAS_BP: tuple[float, ...] = (60.0, 78.0, 100.0, 130.0, 170.0, 215.0, 250.0)
DEFAULT_MIN_DELTA_R2_SMOOTH: float = 0.03


def _req(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _nanmean_axis0(arr: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Finite-only mean along axis 0 for real or complex arrays; all-missing stays NaN."""
    a = np.asarray(arr)
    fin = np.isfinite(a)
    is_cx = np.iscomplexobj(a)
    nan_v: Any = (np.nan + 1j * np.nan) if is_cx else np.nan
    zero_v: Any = (0.0 + 0.0j) if is_cx else 0.0
    if weights is None:
        cnt = np.sum(fin, axis=0)
        tot = np.sum(np.where(fin, a, zero_v), axis=0)
        return np.where(cnt > 0, tot / np.maximum(cnt, 1), nan_v)
    w = np.asarray(weights, dtype=np.float64)
    _req(w.ndim == 1 and w.shape[0] == a.shape[0], "weights length must match axis 0.")
    _req(float(np.sum(w)) > 0.0, "block_weights must have positive sum.")
    w_bc = w.reshape((-1,) + (1,) * (a.ndim - 1))
    w_sum = np.sum(np.where(fin, w_bc, 0.0), axis=0)
    tot = np.sum(np.where(fin, a * w_bc, zero_v), axis=0)
    return np.where(w_sum > 0.0, tot / np.where(w_sum > 0.0, w_sum, 1.0), nan_v)


def _nanmean_axis1(arr: np.ndarray) -> np.ndarray:
    """Finite-only mean along axis 1 for 2-D float arrays; all-missing stays NaN."""
    a = np.asarray(arr, dtype=np.float64)
    fin = np.isfinite(a)
    cnt = np.sum(fin, axis=1)
    return np.where(cnt > 0, np.sum(np.where(fin, a, 0.0), axis=1) / np.maximum(cnt, 1), np.nan)


def _debiased_p_coh_rows(z_rows: np.ndarray, valid_rows: np.ndarray | None = None) -> np.ndarray:
    """Exact NaN-aware debiased U-statistic coherent power across event rows (N, G)."""
    z = np.asarray(z_rows, dtype=np.complex128)
    fin = np.isfinite(z) if valid_rows is None else (np.isfinite(z) & np.asarray(valid_rows, dtype=bool))
    cnt = np.sum(fin, axis=0)
    zs = np.where(fin, z, 0.0 + 0.0j)
    s = np.sum(zs, axis=0)
    num = (s.real * s.real + s.imag * s.imag) - np.sum(zs.real * zs.real + zs.imag * zs.imag, axis=0)
    denom = (cnt * (cnt - 1)).astype(np.float64)
    return np.where(cnt >= 2, num / np.where(cnt >= 2, denom, 1.0), np.nan)


def _center_finite_1d(arr: np.ndarray) -> np.ndarray:
    a = np.asarray(arr, dtype=np.float64)
    fin = np.isfinite(a)
    return a.copy() if not bool(np.any(fin)) else (a - float(np.mean(a[fin])))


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
            if name == "p_coh" and self.z_coh_blocks is not None:
                return loo_p_coh_from_blocks(self.z_coh_blocks, self.block_weights)
            return None
        arr = np.asarray(blocks)
        _req(arr.ndim == 2, f"{name}_blocks must be 2-D (n_blocks, n_grid).")
        return _nanmean_axis0(arr, weights=self.block_weights)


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


def build_valid_mask(
    x_bp: np.ndarray, *, holes: Sequence[tuple[float, float]] = (),
    valid_mask: np.ndarray | None = None, closed: bool = True,
) -> np.ndarray:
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


def kornberg_stryer_comb(
    x_bp: np.ndarray, d_bp: float, nrl_bp: float, gamma: float, sigma_step_bp: float,
    sigma0_bp: float = DEFAULT_SIGMA0_BP, max_k: int | None = None,
) -> np.ndarray:
    """Evaluate template-free Kornberg-Stryer damped nucleosome-array comb profile."""
    x, nrl, g = np.asarray(x_bp, dtype=np.float64), max(float(nrl_bp), 1.0), float(np.clip(gamma, 0.0, 1.0))
    k_lim = int(math.ceil(((float(np.max(np.abs(x))) if x.size else 500.0) + abs(d_bp)) / nrl)) + 1 if max_k is None else int(max_k)
    ks = np.arange(-k_lim, k_lim + 1, dtype=np.float64)
    ak, diff = np.abs(ks), x[None, :] - (float(d_bp) + ks * nrl)[:, None]
    var_k = (float(sigma0_bp) ** 2 + ak * float(max(sigma_step_bp, 0.0)) ** 2)[:, None]
    return np.sum(np.where(ak == 0.0, 1.0, g**ak)[:, None] * np.exp(-0.5 * (diff * diff) / var_k), axis=0)


def tss_dual_barrier_bases(
    x_bp: np.ndarray, d_plus1_bp: float, d_minus1_bp: float, nrl_bp: float,
    gamma_plus: float, gamma_minus: float, sigma_step_bp: float, sigma0_bp: float = DEFAULT_SIGMA0_BP,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate downstream (+1, +2, ...) and upstream (-1, -2, ...) TSS barrier bases."""
    x, nrl = np.asarray(x_bp, dtype=np.float64), max(float(nrl_bp), 1.0)
    gp, gm = float(np.clip(gamma_plus, 0.0, 1.0)), float(np.clip(gamma_minus, 0.0, 1.0))
    ks = np.arange(0, int(math.ceil(((float(np.max(np.abs(x))) if x.size else 500.0) + 250.0) / nrl)) + 2, dtype=np.float64)
    var_k = (float(sigma0_bp) ** 2 + ks * float(max(sigma_step_bp, 0.0)) ** 2)[:, None]
    dp, dm = x[None, :] - (float(d_plus1_bp) + ks * nrl)[:, None], x[None, :] - (float(d_minus1_bp) - ks * nrl)[:, None]
    ep = np.sum(np.where(ks == 0.0, 1.0, gp**ks)[:, None] * np.exp(-0.5 * dp * dp / var_k), axis=0)
    em = np.sum(np.where(ks == 0.0, 1.0, gm**ks)[:, None] * np.exp(-0.5 * dm * dm / var_k), axis=0)
    return ep, em


def fit_smooth_dome_rival_r2(
    x_bp: np.ndarray, channels: Sequence[dict[str, Any]], *,
    keep_basis: np.ndarray | None = None,
    sigmas_bp: Sequence[float] = SMOOTH_RIVAL_SIGMAS_BP, n_centers: int = 41,
) -> float:
    """Fit signed smooth one-hump/one-dip Gaussian dome rival (optionally keeping opposite array)."""
    x = np.asarray(x_bp, dtype=np.float64)
    if x.size < 5 or not channels:
        return 0.0
    lo, hi = float(np.min(x)), float(np.max(x))
    centers = np.linspace(0.75 * lo, 0.75 * hi, max(int(n_centers), 5), dtype=np.float64)
    sig_arr = np.asarray([float(s) for s in sigmas_bp if float(s) > 0.0], dtype=np.float64)
    if sig_arr.size == 0:
        return 0.0
    e_mat = np.asarray(
        [np.exp(-0.5 * ((x - c) / s) ** 2) for s in sig_arr for c in centers], dtype=np.float64,
    )
    kb = None if keep_basis is None else np.asarray(keep_basis, dtype=np.float64)
    if kb is not None:
        _req(kb.shape == x.shape, "keep_basis shape must match x_bp.")
    loss, w_tot = np.zeros(e_mat.shape[0], dtype=np.float64), 0.0
    for ch in channels:
        m = ch["mask"]
        if int(np.sum(m)) < 6:
            continue
        yc = ch["y"][m] - float(np.mean(ch["y"][m]))
        tss = max(float(np.dot(yc, yc)), 1e-30)
        ec = e_mat[:, m] - np.mean(e_mat[:, m], axis=1, keepdims=True)
        if kb is not None:
            kc = kb[m] - float(np.mean(kb[m]))
            ss_k = float(np.dot(kc, kc))
            if ss_k > 1e-18:
                uk = kc / math.sqrt(ss_k)
                y_par = float(np.dot(uk, yc))
                ec = ec - (ec @ uk)[:, None] * uk[None, :]
                ss_e = np.sum(ec * ec, axis=1)
                proj = (y_par * y_par) + np.where(ss_e > 1e-18, ((ec @ yc) ** 2) / np.maximum(ss_e, 1e-18), 0.0)
                loss += ch["weight"] * np.clip(1.0 - proj / tss, 0.0, 1.0)
                w_tot += ch["weight"]
                continue
        ss_e = np.sum(ec * ec, axis=1)
        b = np.where(ss_e > 1e-18, (ec @ yc) / np.maximum(ss_e, 1e-18), 0.0)
        loss += ch["weight"] * np.clip(1.0 - (b * b * ss_e) / tss, 0.0, 1.0)
        w_tot += ch["weight"]
    return 0.0 if w_tot <= 0.0 else max(0.0, 1.0 - float(np.min(loss / w_tot)))


def loo_p_coh_from_blocks(z_blocks: np.ndarray, block_weights: np.ndarray | None = None) -> np.ndarray:
    """Exact NaN-aware leave-one-block-out degenerate U-statistic coherent power P_coh(x)."""
    z = np.asarray(z_blocks, dtype=np.complex128)
    _req(z.ndim == 2 and z.shape[0] >= 2, "z_blocks must be 2-D with >= 2 macro-blocks.")
    w = np.ones(z.shape[0], dtype=np.float64) if block_weights is None else np.asarray(block_weights, dtype=np.float64)
    _req(w.shape == (z.shape[0],), "block_weights length must match z_blocks.shape[0].")
    _req(float(np.sum(w) ** 2 - np.sum(w * w)) > 0.0, "Degenerate block_weights produce zero U-statistic denominator.")
    fin = np.isfinite(z)
    w_eff, zs = np.where(fin, w[:, None], 0.0), np.where(fin, z, 0.0 + 0.0j)
    wz = w_eff * zs
    denom = np.sum(w_eff, axis=0) ** 2 - np.sum(w_eff * w_eff, axis=0)
    ok = (np.sum(fin, axis=0) >= 2) & (denom > 0.0)
    num = np.real(np.abs(np.sum(wz, axis=0)) ** 2 - np.sum(np.abs(wz) ** 2, axis=0))
    return np.where(ok, num / np.where(ok, denom, 1.0), np.nan)


def cross_gyre_coherence(
    z_blocks: np.ndarray, x_bp: np.ndarray, *, valid_mask: np.ndarray | None = None,
    nrl_min_bp: float = NRL_MIN_BP, nrl_max_bp: float = NRL_MAX_BP,
) -> dict[str, float]:
    """NaN-aware leave-one-block-out spatial cross-gyre rotational coherence C_gyre(Delta)."""
    z, x = np.asarray(z_blocks, dtype=np.complex128), np.asarray(x_bp, dtype=np.float64)
    _req(z.ndim == 2 and z.shape[0] >= 2 and z.shape[1] == x.size, "z_blocks shape must be (B>=2, G).")
    diffs, empty = np.diff(x), {"peak_abs_c_gyre": 0.0, "peak_delta_bp": float("nan"), "phase_jump_deg": float("nan")}
    dx = float(np.median(diffs))
    if dx <= 0.0 or not np.allclose(diffs, dx, atol=1e-6):
        return empty
    base_vm, fin = (np.ones(x.size, dtype=bool) if valid_mask is None else np.asarray(valid_mask, dtype=bool)), np.isfinite(z)
    best = (-1.0, float("nan"), float("nan"))
    for lag in range(max(1, int(math.ceil(nrl_min_bp / dx))), min(x.size - 2, int(math.floor(nrl_max_bp / dx))) + 1):
        both = fin[:, :-lag] & fin[:, lag:]
        ok = base_vm[:-lag] & base_vm[lag:] & (np.sum(both, axis=0) >= 2)
        if int(np.sum(ok)) < 5:
            continue
        za, zb = np.where(both, z[:, :-lag], 0.0j), np.where(both, z[:, lag:], 0.0j)
        aa, ab = np.abs(za), np.abs(zb)
        den = float(np.sum((np.sum(aa, axis=0) * np.sum(ab, axis=0) - np.sum(aa * ab, axis=0))[ok]))
        if den > 1e-18:
            cv = complex(np.sum((np.sum(za, axis=0) * np.conj(np.sum(zb, axis=0)) - np.sum(za * np.conj(zb), axis=0))[ok])) / den
            if abs(cv) > best[0]:
                best = (abs(cv), lag * dx, math.degrees(math.atan2(cv.imag, cv.real)))
    return empty if best[0] < 0.0 else {"peak_abs_c_gyre": float(best[0]), "peak_delta_bp": float(best[1]), "phase_jump_deg": float(best[2])}


def _extract_per_event_masked(stft: Any, n_sb: int) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    v_ev = getattr(stft, "valid_per_event", None)
    z_raw = np.asarray(stft.z_per_event[:, :, 0], dtype=np.complex128)
    p_raw = np.asarray(stft.p_per_event_norm[:, :, : 1 + n_sb], dtype=np.float64)
    vm = None if v_ev is None else np.asarray(v_ev, dtype=bool)
    if vm is not None:
        z_raw, p_raw = np.where(vm, z_raw, np.nan + 1j * np.nan), np.where(vm[:, :, None], p_raw, np.nan)
    gc_raw, pat_raw = getattr(stft, "gc_per_event", None), getattr(stft, "poly_at_per_event", None)
    return (
        z_raw, p_raw, vm,
        None if gc_raw is None else np.asarray(gc_raw, dtype=np.float64),
        None if pat_raw is None else np.asarray(pat_raw, dtype=np.float64),
    )


def profiles_from_stft_km(
    seqs_or_signals: Sequence[str] | np.ndarray, *,
    twin_seqs_or_signals: Sequence[str] | np.ndarray | None = None,
    block_ids: Sequence[int] | np.ndarray | None = None,
    twin_block_ids: Sequence[int] | np.ndarray | None = None,
    half_win: int = 550, is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    twin_per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    channel: str = "WW-SS", w12: Sequence[complex] | np.ndarray | None = None,
    offsets: np.ndarray | None = None, stft_half_w: float = 40.0,
    mode: str = "km8", f0: float = F0_TARGET, incoh_metric: str = "km_log_ratio",
    compute_composition: bool = True, include_p_coh: bool = False, include_q_incoh: bool = True,
) -> tuple[PositioningProfiles, dict[str, Any]]:
    """Unified public builder producing matching point & block arrays for EVERY fitted channel."""
    need_ev = block_ids is not None
    ev_out = stft_km_incoh_profile(
        seqs_or_signals, half_win=half_win, is_half=is_half, holes=holes, per_event_holes=per_event_holes,
        channel=channel, w12=w12, offsets=offsets, stft_half_w=stft_half_w, mode=mode, f0=f0,
        return_per_event=need_ev, compute_composition=compute_composition,
    )
    stft_ev, weights, inc_ev = ev_out["stft"], ev_out["weights"], ev_out["incoh"]
    n_sb, vm = int(weights.freqs_sb.size), np.asarray(stft_ev.valid_mask, dtype=bool)
    z_coh = np.asarray(stft_ev.z_mean[:, 0], dtype=np.complex128)
    p_coh = np.asarray(stft_ev.p_coh_debiased[:, 0], dtype=np.float64) if include_p_coh else None
    q_incoh = np.asarray(getattr(inc_ev, incoh_metric), dtype=np.float64) if include_q_incoh else None
    d_gc = None if stft_ev.gc_profile is None else _center_finite_1d(stft_ev.gc_profile)
    d_pat = None if stft_ev.poly_at_profile is None else _center_finite_1d(stft_ev.poly_at_profile)
    meta: dict[str, Any] = {"stft_ev": stft_ev, "weights": weights, "incoh_ev": inc_ev, "coding_sentinel": ev_out["coding_sentinel"]}
    stft_tw = None
    paired_key = "q_km_log" if incoh_metric == "km_log_ratio" else ("q_nonneg_log" if incoh_metric == "nonnegative_log_ratio" else "delta_km_linear_norm")
    if twin_seqs_or_signals is not None:
        stft_tw = stft_km_incoh_profile(
            twin_seqs_or_signals, half_win=half_win, is_half=is_half, holes=holes, per_event_holes=twin_per_event_holes,
            channel=channel, w12=w12, offsets=stft_ev.offsets, stft_half_w=stft_half_w, mode=mode, f0=f0,
            return_per_event=need_ev, compute_composition=compute_composition,
        )["stft"]
        vm = vm & np.asarray(stft_tw.valid_mask, dtype=bool)
        z_coh = stft_ev.z_mean[:, 0] - stft_tw.z_mean[:, 0]
        p_coh = (stft_ev.p_coh_debiased[:, 0] - stft_tw.p_coh_debiased[:, 0]) if include_p_coh else None
        paired = compute_paired_km_log_ratio(
            stft_ev.p_incoh_norm[:, 0], stft_ev.p_incoh_norm[:, 1 : 1 + n_sb],
            stft_tw.p_incoh_norm[:, 0], stft_tw.p_incoh_norm[:, 1 : 1 + n_sb], weights,
        )
        q_incoh = np.asarray(paired[paired_key], dtype=np.float64) if include_q_incoh else None
        if stft_ev.gc_profile is not None and stft_tw.gc_profile is not None:
            d_gc = np.asarray(stft_ev.gc_profile, dtype=np.float64) - np.asarray(stft_tw.gc_profile, dtype=np.float64)
            d_pat = np.asarray(stft_ev.poly_at_profile, dtype=np.float64) - np.asarray(stft_tw.poly_at_profile, dtype=np.float64)
        else:
            d_gc, d_pat = None, None
        meta["stft_tw"], meta["paired_incoh"] = stft_tw, paired
    z_blk = p_blk = q_blk = gc_blk = pat_blk = None
    if block_ids is not None and stft_ev.z_per_event is not None and stft_ev.p_per_event_norm is not None:
        bids = np.asarray(block_ids)
        _req(bids.shape == (stft_ev.n_events,), "block_ids length must match number of events.")
        z_ev, p_ev, v_ev, gc_ev, pat_ev = _extract_per_event_masked(stft_ev, n_sb)
        if stft_tw is not None and stft_tw.z_per_event is not None and stft_tw.p_per_event_norm is not None:
            tw_bids = bids if twin_block_ids is None else np.asarray(twin_block_ids)
            _req(tw_bids.shape == (stft_tw.n_events,), "twin_block_ids length must match number of twin events.")
            uniq = np.intersect1d(np.unique(bids), np.unique(tw_bids))
            _req(uniq.size >= 2, "Need >= 2 shared macro-blocks between events and twins.")
            z_tw, p_tw, v_tw, gc_tw, pat_tw = _extract_per_event_masked(stft_tw, n_sb)
            ev_sels, tw_sels = [bids == bv for bv in uniq], [tw_bids == bv for bv in uniq]
            z_blk = np.asarray([_nanmean_axis0(z_ev[es]) - _nanmean_axis0(z_tw[ts]) for es, ts in zip(ev_sels, tw_sels)], dtype=np.complex128)
            if include_p_coh:
                p_blk = np.asarray([_debiased_p_coh_rows(z_ev[es], None if v_ev is None else v_ev[es]) - _debiased_p_coh_rows(z_tw[ts], None if v_tw is None else v_tw[ts]) for es, ts in zip(ev_sels, tw_sels)], dtype=np.float64)
            if include_q_incoh:
                q_blk = np.asarray([compute_paired_km_log_ratio(pe[:, 0], pe[:, 1 : 1 + n_sb], pt[:, 0], pt[:, 1 : 1 + n_sb], weights)[paired_key] for es, ts in zip(ev_sels, tw_sels) for pe in (_nanmean_axis0(p_ev[es]),) for pt in (_nanmean_axis0(p_tw[ts]),)], dtype=np.float64)
            if d_gc is not None and gc_ev is not None and gc_tw is not None and pat_ev is not None and pat_tw is not None:
                gc_blk = np.asarray([_nanmean_axis0(gc_ev[es]) - _nanmean_axis0(gc_tw[ts]) for es, ts in zip(ev_sels, tw_sels)], dtype=np.float64)
                pat_blk = np.asarray([_nanmean_axis0(pat_ev[es]) - _nanmean_axis0(pat_tw[ts]) for es, ts in zip(ev_sels, tw_sels)], dtype=np.float64)
        else:
            uniq = np.unique(bids)
            ev_sels = [bids == bv for bv in uniq]
            z_blk = np.asarray([_nanmean_axis0(z_ev[es]) for es in ev_sels], dtype=np.complex128)
            if include_p_coh:
                p_blk = np.asarray([_debiased_p_coh_rows(z_ev[es], None if v_ev is None else v_ev[es]) for es in ev_sels], dtype=np.float64)
            if include_q_incoh:
                q_blk = np.asarray([getattr(compute_km_incoh_contrast(pb[:, 0], pb[:, 1 : 1 + n_sb], weights, v_gain_f0=stft_ev.v_gain[:, 0], v_ref_f0=float(stft_ev.v_ref[0])), incoh_metric) for es in ev_sels for pb in (_nanmean_axis0(p_ev[es]),)], dtype=np.float64)
            if d_gc is not None and gc_ev is not None and pat_ev is not None:
                gc_blk = np.asarray([_center_finite_1d(_nanmean_axis0(gc_ev[es])) for es in ev_sels], dtype=np.float64)
                pat_blk = np.asarray([_center_finite_1d(_nanmean_axis0(pat_ev[es])) for es in ev_sels], dtype=np.float64)
        if d_gc is not None and gc_blk is None:
            d_gc, d_pat = None, None
        meta["block_ids_unique"] = uniq
    meta["fitted_channels"] = tuple(k for k, v in (("p_coh", p_coh), ("q_incoh", q_incoh), ("delta_gc", d_gc), ("delta_poly_at", d_pat)) if v is not None)
    return PositioningProfiles(
        x_bp=stft_ev.offsets, valid_mask=vm, holes=() if holes is None else tuple((float(a), float(b)) for a, b in holes),
        p_coh=p_coh, q_incoh=q_incoh, z_coh=z_coh, delta_gc=d_gc, delta_poly_at=d_pat,
        p_coh_blocks=p_blk, q_incoh_blocks=q_blk, z_coh_blocks=z_blk, delta_gc_blocks=gc_blk, delta_poly_at_blocks=pat_blk,
    ), meta


def evaluate_q1_adaptive(
    profiles: PositioningProfiles, *, nrl_bp: float = 186.0, core_half_bp: float = 40.0,
    center_offset_bp: float = 0.0, n_perm: int = 1000, n_boot: int = 200, alpha: float = 0.05, seed: int = 42,
) -> Q1Result:
    """Adaptive Q1 core-vs-linker contrast with NaN-aware block sign-flip FWER & 95% CIs."""
    x, vm, bands = profiles.resolved_x(), profiles.resolved_valid_mask(), compute_adaptive_bands(nrl_bp, core_half_bp=core_half_bp)
    rel = np.abs(x - float(center_offset_bp))
    core_m, link_m, neigh_m = vm & (rel <= core_half_bp), vm & (rel >= bands.trough_linker[0]) & (rel <= bands.trough_linker[1]), vm & (rel >= bands.neighbor_core[0]) & (rel <= bands.neighbor_core[1])
    _req(int(np.sum(core_m)) > 0 and int(np.sum(link_m)) > 0, "Adaptive Q1 core or trough_linker band has zero valid points.")
    lin_specs = [("p_coh", True, profiles.p_coh_blocks), ("q_incoh", True, profiles.q_incoh_blocks), ("delta_gc", False, profiles.delta_gc_blocks), ("delta_poly_at", False, profiles.delta_poly_at_blocks)]
    use_z = profiles.p_coh_blocks is None and profiles.z_coh_blocks is not None
    b_lens = [np.asarray(b).shape[0] for _, _, b in lin_specs if b is not None] + ([np.asarray(profiles.z_coh_blocks).shape[0]] if use_z else [])
    if not b_lens:
        return Q1Result("UNRESOLVED_NO_BLOCKS", bands, float("nan"), float("nan"), "UNAVAILABLE", {}, 0, 0)
    _req(len(set(b_lens)) == 1, "All block arrays in evaluate_q1_adaptive must share identical n_blocks.")
    n_b = int(b_lens[0])
    if n_b < 2:
        return Q1Result("UNRESOLVED_NO_BLOCKS", bands, float("nan"), float("nan"), "UNAVAILABLE", {}, n_b, 0)
    rng = np.random.default_rng(int(seed))
    signs, boot_idx = rng.choice(np.array([-1.0, 1.0]), size=(int(n_perm), n_b)), rng.integers(0, n_b, size=(int(n_boot), n_b))
    obs_t, perm_t, est_cmf, ci_cmf, est_nc, is_rot_m = {}, {}, {}, {}, {}, {}
    if use_z:
        zb = np.asarray(profiles.z_coh_blocks, dtype=np.complex128)
        fin = np.isfinite(zb)
        cnt = np.sum(fin, axis=0)
        cm, lm, nm = core_m & (cnt >= 2), link_m & (cnt >= 2), neigh_m & (cnt >= 2)
        if int(np.sum(cm)) > 0 and int(np.sum(lm)) > 0:
            p_obs = loo_p_coh_from_blocks(zb)
            obs_v = float(np.nanmean(p_obs[cm]) - np.nanmean(p_obs[lm]))
            zc, zl = np.where(fin[:, cm], zb[:, cm], 0.0j), np.where(fin[:, lm], zb[:, lm], 0.0j)
            dc, dl = (cnt[cm] * (cnt[cm] - 1)).astype(np.float64), (cnt[lm] * (cnt[lm] - 1)).astype(np.float64)
            pv = np.mean((np.abs(signs @ zc) ** 2 - np.sum(np.abs(zc) ** 2, axis=0)[None, :]) / dc[None, :], axis=1) - np.mean((np.abs(signs @ zl) ** 2 - np.sum(np.abs(zl) ** 2, axis=0)[None, :]) / dl[None, :], axis=1)
            sd_p = max(float(np.std(pv, ddof=1)), 1e-18)
            obs_t["p_coh"], perm_t["p_coh"], est_cmf["p_coh"], is_rot_m["p_coh"] = obs_v / sd_p, pv / sd_p, obs_v, True
            est_nc["p_coh"] = float(np.nanmean(p_obs[nm]) - np.nanmean(p_obs[lm])) if int(np.sum(nm)) > 0 else float("nan")
            bv = [float(np.nanmean(pb[cm]) - np.nanmean(pb[lm])) for bi in range(int(n_boot)) for bw in (np.bincount(boot_idx[bi], minlength=n_b).astype(np.float64),) if float(np.sum(bw) ** 2 - np.sum(bw * bw)) > 0.0 for pb in (loo_p_coh_from_blocks(zb, block_weights=bw),) if np.any(np.isfinite(pb[cm])) and np.any(np.isfinite(pb[lm]))]
            ci_cmf["p_coh"] = (float(np.percentile(bv, 2.5)), float(np.percentile(bv, 97.5))) if bv else (float("nan"), float("nan"))
    for name, is_rot, blk in lin_specs:
        if blk is None:
            continue
        arr = np.asarray(blk, dtype=np.float64)
        c_b, l_b = _nanmean_axis1(arr[:, core_m]), _nanmean_axis1(arr[:, link_m])
        cb = c_b - l_b
        ok_b = np.isfinite(cb)
        if int(np.sum(ok_b)) < 2:
            continue
        cb_safe = np.where(ok_b, cb, 0.0)
        norm = math.sqrt(max(float(np.dot(cb_safe, cb_safe)), 1e-30))
        obs_t[name], perm_t[name], est_cmf[name], is_rot_m[name] = float(np.sum(cb_safe)) / norm, (signs @ cb_safe) / norm, float(np.mean(cb[ok_b])), is_rot
        nc_b = (_nanmean_axis1(arr[:, neigh_m]) - l_b) if int(np.sum(neigh_m)) > 0 else np.array([np.nan])
        est_nc[name] = float(np.mean(nc_b[np.isfinite(nc_b)])) if np.any(np.isfinite(nc_b)) else float("nan")
        bm = _nanmean_axis1(cb[boot_idx])
        bf = bm[np.isfinite(bm)]
        ci_cmf[name] = (float(np.percentile(bf, 2.5)), float(np.percentile(bf, 97.5))) if bf.size > 0 else (float("nan"), float("nan"))
    _req(bool(obs_t), "No channels survived valid-mask band filtering in evaluate_q1_adaptive.")
    max_perm, rot_names = np.max(np.column_stack([np.abs(v) for v in perm_t.values()]), axis=1), [k for k, v in is_rot_m.items() if v]
    max_rot_perm = np.max(np.column_stack([np.abs(perm_t[k]) for k in rot_names]), axis=1) if rot_names else None
    ch_res = {k: Q1ChannelStats(k, is_rot_m[k], est_cmf[k], ci_cmf[k], est_nc[k], obs_t[k], float((1 + int(np.sum(np.abs(perm_t[k]) >= abs(obs_t[k])))) / (int(n_perm) + 1)), float((1 + int(np.sum(max_perm >= abs(obs_t[k])))) / (int(n_perm) + 1))) for k in obs_t}
    p_omni = float((1 + int(np.sum(max_perm >= max(abs(v) for v in obs_t.values())))) / (int(n_perm) + 1))
    p_rot = 1.0 if max_rot_perm is None else float((1 + int(np.sum(max_rot_perm >= max(abs(obs_t[k]) for k in rot_names)))) / (int(n_perm) + 1))
    gc_sign = "UNAVAILABLE" if "delta_gc" not in ch_res else ("FLAT" if ch_res["delta_gc"].p_fwer > alpha else ("GC_RICH_CORE" if ch_res["delta_gc"].cmf_estimate > 0.0 else "AT_RICH_CORE"))
    status = "NULL_FLAT" if p_omni > alpha else ("ROTATIONAL_CORE_ENRICHED" if any(ch_res[k].p_fwer <= alpha and ch_res[k].cmf_estimate > 0.0 for k in rot_names) else ("LINKER_NFR_ENRICHED" if any(ch_res[k].p_fwer <= alpha and ch_res[k].cmf_estimate < 0.0 for k in rot_names) else "COMPOSITIONAL_ONLY"))
    return Q1Result(status, bands, p_omni, p_rot, gc_sign, ch_res, n_b, int(n_perm))


def oracle_broken_mouse_legacy(
    x_bp: np.ndarray, delta_gc: np.ndarray, *, p_coh: np.ndarray | None = None, valid_mask: np.ndarray | None = None,
) -> dict[str, Any]:
    """ORACLE_BROKEN_LEGACY: reproduces hardcoded mm9 [105, 195] flank & +GC=core bugs."""
    x, gc = np.asarray(x_bp, dtype=np.float64), np.asarray(delta_gc, dtype=np.float64)
    vm = build_valid_mask(x, valid_mask=valid_mask) & np.isfinite(gc)
    cm, fm = vm & (np.abs(x) <= 40.0), vm & (np.abs(x) >= 105.0) & (np.abs(x) <= 195.0)
    gc_cmf = float(np.mean(gc[cm]) - np.mean(gc[fm]))
    yc = gc[vm] - float(np.mean(gc[vm]))
    yn = max(float(np.linalg.norm(yc)), 1e-18)
    best_r, best_d = max(((float(np.dot(tc, yc)) / (max(float(np.linalg.norm(tc)), 1e-18) * yn), float(d)) for d in np.arange(-93.0, 93.5, 1.0) for t in (kornberg_stryer_comb(x[vm], float(d), 186.0, 0.70, 10.0, DEFAULT_SIGMA0_BP),) for tc in (t - float(np.mean(t)),)), key=lambda kv: kv[0])
    p_cmf = float("nan")
    if p_coh is not None:
        pa = np.asarray(p_coh, dtype=np.float64)
        if np.any(cm & np.isfinite(pa)) and np.any(fm & np.isfinite(pa)):
            p_cmf = float(np.mean(pa[cm & np.isfinite(pa)]) - np.mean(pa[fm & np.isfinite(pa)]))
    return {"oracle_broken": True, "legacy_mouse_flank_bp": (105.0, 195.0), "legacy_gc_cmf": gc_cmf, "legacy_p_coh_cmf": p_cmf, "legacy_q1_call": "CORE_ENRICHED" if gc_cmf > 0.0 else "LINKER_NFR_ENRICHED", "legacy_q2_d_hat_bp": best_d, "legacy_q2_signed_r": best_r}
