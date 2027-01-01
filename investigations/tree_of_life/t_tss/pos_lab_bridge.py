"""Read-only bridge between Exp T-TSS Stage 1 and frozen ``pos_lab``.

Provides:
- ``verify_pos_lab_readonly``: hashes every ``pos_lab/*.py`` file and checks 0 AST ``assert``s.
- ``build_promoter_holes_half_open``: exact inclusive ``[-35, +10]`` -> half-open ``(-35, 11)``
  union hole merger for single-species and ``Frame-H`` dual-TSS + CDS intervals.
- ``extract_promoter_rotational_fields``: per-promoter masked ``Re/Im z_10.3`` (TSS-origin
  ``re_z/im_z`` plus dyad-local ``re_z_loc/im_z_loc = z_abs * exp(+2j*pi*f0*x)``), unbiased
  ``KM-Whittle`` ``q_incoh`` envelope, local composition, and 2/3/6/9 bp coding sentinels
  with exact ``0.0`` bitwise drift under masked-base randomization.
- ``scan_rival_periods``: gap-free 77- or 91-frequency rival period specificity scan with
  coding harmonic flags (``2, 3, 6, 9 bp``, Steer 206).
- ``summarize_tss_dual_barrier_steer243``: wraps ``pos_lab.array_fit.fit_tss_dual_barrier``
  with binding Pass-47 Steer 243 Option (b) metadata (``>= 15 bp`` systematic floor).

Zero AST ``assert`` statements (``python3 -O`` safe). Never mutates ``pos_lab/``.
"""
from __future__ import annotations

import ast
from collections.abc import Mapping, Sequence
from dataclasses import asdict
import hashlib
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import chi2

from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.pos_lab.array_fit import fit_tss_dual_barrier
from investigations.tree_of_life.pos_lab.incoh_power import (
    CODING_SENTINEL_PERIODS_BP, KMWeightsResult, compute_km_incoh_contrast,
    get_sideband_freqs, solve_km_sideband_weights, stft_km_incoh_profile,
)
from investigations.tree_of_life.pos_lab.masking_gls import (
    F0_TARGET, PrefixSumMultiHoleGLS, _clip_holes_to_window, _local_stft_tau,
    base_coordinates, encode_sequences, holes_to_step_mask, mask_to_hole_runs,
    step_coordinates, stft_profile_multi_hole,
)
from investigations.tree_of_life.pos_lab.profiles import PositioningProfiles

REPO_ROOT: Path = Path(__file__).resolve().parents[3]
POS_LAB_DIR: Path = REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab"
STEER243_CI_INTERPRETATION: str = "STATISTICAL_ONLY_STEER243_OPTION_B"
STEER243_SYSTEMATIC_MIN_BP: float = 15.0
DEFAULT_CANDIDATE_OFFSETS_BP: np.ndarray = np.arange(20.0, 161.0, 1.0, dtype=np.float64)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_pos_lab_readonly(pos_lab_dir: str | Path | None = None, *, strict: bool = False) -> dict[str, Any]:
    """Hash all ``.py`` files in frozen ``pos_lab/`` and verify 0 AST ``assert``s."""
    target_dir = POS_LAB_DIR if pos_lab_dir is None else Path(pos_lab_dir)
    if not target_dir.is_dir():
        raise FileNotFoundError(f"pos_lab directory not found: {target_dir}")
    py_files = sorted(target_dir.glob("*.py"))
    if not py_files:
        raise FileNotFoundError(f"No .py files found in {target_dir}")
    records: dict[str, dict[str, Any]] = {}
    comb_hash = hashlib.sha256()
    total_loc, total_asserts = 0, 0
    for py_path in py_files:
        src = py_path.read_text(encoding="utf-8")
        n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(ast.parse(src, filename=str(py_path))))
        loc, digest = len(src.splitlines()), _sha256_file(py_path)
        records[py_path.name] = {"sha256": digest, "loc": loc, "ast_assert_count": n_assert, "size_bytes": py_path.stat().st_size}
        comb_hash.update(f"{py_path.name}:{digest}\n".encode("ascii"))
        total_loc += loc
        total_asserts += n_assert
    if strict and total_asserts > 0:
        raise RuntimeError(f"Frozen pos_lab contains {total_asserts} AST assert statements")
    return {
        "pos_lab_dir": str(target_dir), "n_files": len(py_files), "total_loc": total_loc,
        "total_asserts": total_asserts, "all_zero_asserts": total_asserts == 0,
        "combined_sha256": comb_hash.hexdigest(), "files": records,
    }


def _merge_half_open(intervals: Sequence[tuple[float, float]]) -> tuple[tuple[float, float], ...]:
    valid: list[tuple[float, float]] = []
    for iv in intervals:
        if len(iv) != 2:
            raise ValueError(f"Expected 2-tuple interval, got {iv!r}")
        lo, hi = float(iv[0]), float(iv[1])
        if not (math.isfinite(lo) and math.isfinite(hi)):
            raise ValueError(f"Non-finite interval endpoint: {iv!r}")
        if hi > lo:
            valid.append((lo, hi))
    if not valid:
        return ()
    valid.sort()
    merged: list[tuple[float, float]] = [valid[0]]
    for lo, hi in valid[1:]:
        if lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return tuple(merged)


def build_promoter_holes_half_open(
    *, tss_rel_offsets_bp: Sequence[float] = (0.0,),
    core_mask_inclusive: tuple[int, int] = (-35, 10),
    cds_intervals_rel_bp: Sequence[tuple[float, float]] = (),
) -> tuple[tuple[float, float], ...]:
    """Convert inclusive core masks around all TSS offsets + CDS intervals to merged half-open holes."""
    if len(core_mask_inclusive) != 2:
        raise ValueError(f"core_mask_inclusive must be a 2-tuple, got {core_mask_inclusive!r}")
    lo_inc, hi_inc = int(core_mask_inclusive[0]), int(core_mask_inclusive[1])
    if hi_inc < lo_inc:
        raise ValueError(f"core_mask_inclusive requires lo <= hi, got {core_mask_inclusive!r}")
    raw: list[tuple[float, float]] = []
    for tss in tss_rel_offsets_bp:
        t_val = float(tss)
        if not math.isfinite(t_val):
            raise ValueError(f"Non-finite TSS offset: {tss!r}")
        raw.append((t_val + float(lo_inc), t_val + float(hi_inc) + 1.0))
    raw.extend((float(iv[0]), float(iv[1])) for iv in cds_intervals_rel_bp)
    return _merge_half_open(raw)


def _compute_pattern_km_weights(
    unique_step_holes: list[tuple[tuple[int, int], ...]], *,
    half_win: int, is_half: bool, offsets: np.ndarray, stft_half_w: float,
    taper: str, nw: float, mode: str, f0: float,
    min_steps: int, min_valid_frac: float, max_cond_g2: float,
) -> dict[tuple[tuple[int, int], ...], tuple[KMWeightsResult, np.ndarray]]:
    f_sb = get_sideband_freqs(mode)
    f_all = np.concatenate(([float(f0)], f_sb))
    n_sb, n_grid = int(f_sb.size), int(offsets.size)
    t_all = step_coordinates(half_win=half_win, is_half=is_half)
    l_step, t0_global = int(t_all.size), float(t_all[0])
    tau = _local_stft_tau(is_half=is_half, stft_half_w=stft_half_w)
    win_len = int(tau.size)
    gls = PrefixSumMultiHoleGLS(tau, f_all, taper=taper, nw=nw)
    loc_cache: dict[tuple[tuple[int, int], ...], tuple[KMWeightsResult | None, float]] = {}
    out: dict[tuple[tuple[int, int], ...], tuple[KMWeightsResult, np.ndarray]] = {}
    for g_holes in unique_step_holes:
        akm, ann = np.full((n_grid, n_sb), np.nan), np.full((n_grid, n_sb), np.nan)
        mkm, mnn, l2k, l2n, sgk, sgn, vg0 = (np.full(n_grid, np.nan) for _ in range(7))
        vm, bnames = np.zeros(n_grid, dtype=bool), ("white", "cos_ma1", "sin_ma1", "inv_f1", "inv_f2")
        for gi, xg in enumerate(offsets):
            start_idx = int(round(float(xg) + float(tau[0]) - t0_global))
            loc_h = tuple(_clip_holes_to_window(g_holes, start_idx, win_len, l_step))
            if loc_h not in loc_cache:
                P, v_g, v_ok, _ = gls.build_projectors(loc_h, min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2)
                w_loc = solve_km_sideband_weights(P, tau, f_sb, f0=f0) if bool(np.all(v_ok)) else None
                loc_cache[loc_h] = (w_loc, float(v_g[0]) if bool(np.all(v_ok)) else float("nan"))
            c, vg_val = loc_cache[loc_h]
            if c is not None:
                akm[gi], ann[gi] = c.alpha_km, c.alpha_nonneg
                mkm[gi], mnn[gi] = float(c.kernel_mismatch_km), float(c.kernel_mismatch_nonneg)
                l2k[gi], l2n[gi] = float(c.alpha_km_l2_sq), float(c.alpha_nonneg_l2_sq)
                sgk[gi] = float(c.signal_gain_km) if c.signal_gain_km is not None else np.nan
                sgn[gi] = float(c.signal_gain_nonneg) if c.signal_gain_nonneg is not None else np.nan
                vg0[gi], vm[gi], bnames = vg_val, True, c.basis_names
        out[g_holes] = (KMWeightsResult(f_sb, akm, ann, mkm, mnn, l2k, l2n, bnames, vm, sgk, sgn), vg0)
    return out


def extract_promoter_rotational_fields(
    seqs: Sequence[str] | np.ndarray, *,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    candidate_offsets_bp: np.ndarray | None = None,
    half_win: int = 550, stft_half_w: float = 40.0, channel: str = "WW-SS",
    mode: str = "km8", f0: float = F0_TARGET, holes: Sequence[tuple[float, float]] | None = None,
    w12: Sequence[complex] | np.ndarray | None = None, taper: str = "hann", nw: float = 1.0,
    floor_frac: float = 0.05, is_half: bool = False,
    min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
) -> dict[str, Any]:
    """Emit per-promoter masked ``Re/Im z_10.3``, ``KM-8`` ``q_incoh``, and composition fields."""
    offs = DEFAULT_CANDIDATE_OFFSETS_BP.copy() if candidate_offsets_bp is None else np.asarray(candidate_offsets_bp, dtype=np.float64)
    if offs.ndim != 1 or offs.size == 0:
        raise ValueError("candidate_offsets_bp must be a non-empty 1-D array")
    n_events = int(seqs.shape[0]) if isinstance(seqs, np.ndarray) and seqs.ndim == 2 else (1 if isinstance(seqs, np.ndarray) and seqs.ndim == 1 else len(seqs))
    if n_events == 0:
        raise ValueError("seqs must contain at least one promoter sequence or signal")
    global_h = _merge_half_open(holes or ())
    norm_per_ev: list[tuple[tuple[float, float], ...]] | None = None
    shared_h = global_h
    if per_event_holes is not None:
        if len(per_event_holes) != n_events:
            raise ValueError(f"per_event_holes length {len(per_event_holes)} != n_events {n_events}")
        norm_per_ev = [_merge_half_open(list(global_h) + list(eh)) for eh in per_event_holes]
        if len(set(norm_per_ev)) == 1:
            shared_h = norm_per_ev[0]

    km_out = stft_km_incoh_profile(
        seqs, half_win=int(half_win), is_half=bool(is_half), holes=shared_h if shared_h else None,
        per_event_holes=norm_per_ev, channel=channel, w12=w12, offsets=offs, stft_half_w=float(stft_half_w),
        taper=taper, nw=float(nw), mode=mode, f0=float(f0), floor_frac=float(floor_frac),
        min_steps=int(min_steps), min_valid_frac=float(min_valid_frac), max_cond_g2=float(max_cond_g2),
        return_per_event=True, compute_composition=True,
    )
    stft: Any = km_out["stft"]
    base_weights: KMWeightsResult = km_out["weights"]  # type: ignore[assignment]
    n_sb, n_grid = int(base_weights.freqs_sb.size), int(offs.size)
    z_ev = np.asarray(stft.z_per_event[:, :, 0], dtype=np.complex128)
    p_ev = np.asarray(stft.p_per_event_norm[:, :, : 1 + n_sb], dtype=np.float64)
    valid_ev = np.asarray(stft.valid_per_event, dtype=bool) if stft.valid_per_event is not None else np.isfinite(z_ev)
    q_lin, q_lin_norm, q_log = np.full((n_events, n_grid), np.nan), np.full((n_events, n_grid), np.nan), np.full((n_events, n_grid), np.nan)
    v_ref_f0 = float(stft.v_ref[0])

    b_all = base_coordinates(half_win=int(half_win), is_half=bool(is_half))
    is_numeric = isinstance(seqs, np.ndarray) and np.issubdtype(seqs.dtype, np.number) and seqs.dtype != np.uint8
    if is_numeric:
        sig2d = seqs[None, :] if seqs.ndim == 1 else seqs
        vm_steps = np.broadcast_to(holes_to_step_mask(b_all, shared_h)[None, :], sig2d.shape).copy() & np.isfinite(sig2d)
    else:
        vm_steps = holes_to_step_mask(b_all, shared_h, enc=encode_sequences(seqs))
    if norm_per_ev is not None:
        for i, pat in enumerate(norm_per_ev):
            if pat:
                vm_steps[i] &= holes_to_step_mask(b_all, pat)
    step_groups: dict[tuple[tuple[int, int], ...], list[int]] = {}
    for idx in range(n_events):
        step_groups.setdefault(tuple(mask_to_hole_runs(vm_steps[idx])), []).append(idx)
    base_step_sig = tuple(mask_to_hole_runs(holes_to_step_mask(b_all, shared_h)))

    if len(step_groups) == 1 and next(iter(step_groups)) == base_step_sig:
        res = compute_km_incoh_contrast(p_ev[:, :, 0], p_ev[:, :, 1 : 1 + n_sb], base_weights, v_gain_f0=stft.v_gain[None, :, 0], v_ref_f0=v_ref_f0, floor_frac=float(floor_frac))
        valid_ev = valid_ev & base_weights.valid_mask[None, :]
        q_lin = np.where(valid_ev, res.km_linear, np.nan)
        q_lin_norm = np.where(valid_ev, res.km_linear_norm, np.nan)
        q_log = np.where(valid_ev, res.km_log_ratio, np.nan)
    else:
        pat_weights = _compute_pattern_km_weights(
            list(step_groups.keys()), half_win=int(half_win), is_half=bool(is_half), offsets=offs,
            stft_half_w=float(stft_half_w), taper=taper, nw=float(nw), mode=mode, f0=float(f0),
            min_steps=int(min_steps), min_valid_frac=float(min_valid_frac), max_cond_g2=float(max_cond_g2),
        )
        for step_sig, idxs in step_groups.items():
            ia = np.asarray(idxs, dtype=np.intp)
            w_pat, vg_pat = pat_weights[step_sig]
            res = compute_km_incoh_contrast(p_ev[ia, :, 0], p_ev[ia, :, 1 : 1 + n_sb], w_pat, v_gain_f0=vg_pat[None, :], v_ref_f0=v_ref_f0, floor_frac=float(floor_frac))
            vm_sub = valid_ev[ia] & w_pat.valid_mask[None, :]
            valid_ev[ia] = vm_sub
            q_lin[ia] = np.where(vm_sub, res.km_linear, np.nan)
            q_lin_norm[ia] = np.where(vm_sub, res.km_linear_norm, np.nan)
            q_log[ia] = np.where(vm_sub, res.km_log_ratio, np.nan)

    gc_ev = np.asarray(stft.gc_per_event, dtype=np.float64) if stft.gc_per_event is not None else np.full((n_events, n_grid), np.nan)
    pat_ev = np.asarray(stft.poly_at_per_event, dtype=np.float64) if stft.poly_at_per_event is not None else np.full((n_events, n_grid), np.nan)
    z_loc = z_ev * np.exp(+2j * np.pi * float(f0) * offs[None, :])
    return {
        "offsets_bp": offs.copy(), "re_z": np.where(valid_ev, z_ev.real, np.nan), "im_z": np.where(valid_ev, z_ev.imag, np.nan),
        "re_z_loc": np.where(valid_ev, z_loc.real, np.nan), "im_z_loc": np.where(valid_ev, z_loc.imag, np.nan),
        "q_incoh": q_lin, "q_incoh_linear": q_lin, "q_incoh_linear_norm": q_lin_norm, "q_incoh_log_ratio": q_log,
        "gc_local": gc_ev, "poly_at_local": pat_ev, "valid_mask": valid_ev,
        "coding_sentinel": km_out["coding_sentinel"], "weights": base_weights, "stft": stft,
    }


def build_rival_period_grid(
    *, n_rivals: int = 77, f0: float = F0_TARGET, period_min_bp: float = 5.5,
    period_max_bp: float = 25.0, exclude_mainlobe_bp: tuple[float, float] = (9.6, 11.1),
    use_choice_lab_91: bool = False,
) -> dict[str, Any]:
    """Build gap-free 77- or 91-frequency rival period grid flagging 2/3/6/9 bp coding harmonics."""
    if use_choice_lab_91:
        cg = build_competitor_grid()
        cmask = np.any(np.abs(cg.periods_bp[:, None] - np.asarray(CODING_SENTINEL_PERIODS_BP)[None, :]) <= 1e-6, axis=1)
        return {
            "freqs": cg.freqs.copy(), "periods_bp": cg.periods_bp.copy(), "f0_index": int(cg.f0_index),
            "target_mask": cg.target_band_mask.copy(), "rival_mask": cg.offband_rival_mask.copy(),
            "coding_harmonic_mask": cmask, "coding_harmonic_periods_bp": np.asarray(CODING_SENTINEL_PERIODS_BP, dtype=np.float64),
        }
    nr = int(n_rivals)
    if nr < 8:
        raise ValueError(f"n_rivals must be >= 8, got {nr}")
    lo_ml, hi_ml = float(exclude_mainlobe_bp[0]), float(exclude_mainlobe_bp[1])
    if not (period_min_bp < lo_ml < 1.0 / f0 < hi_ml < period_max_bp):
        raise ValueError("Invalid period bounds relative to f0 and mainlobe exclusion")
    coding_freqs = [1.0 / p for p in CODING_SENTINEL_PERIODS_BP]
    f_low_lo, f_low_hi = 1.0 / float(period_max_bp), 1.0 / hi_ml
    f_hi_lo, f_hi_hi = 1.0 / lo_ml, 1.0 / float(period_min_bp)
    need_cont = nr - len(coding_freqs)
    n_low = max(2, int(round(need_cont * (f_low_hi - f_low_lo) / ((f_low_hi - f_low_lo) + (f_hi_hi - f_hi_lo)))))
    n_hi, bump = max(2, need_cont - n_low), 0
    while True:
        cand = np.concatenate([np.linspace(f_low_lo, f_low_hi, n_low + bump), np.linspace(f_hi_lo, f_hi_hi, n_hi + bump)])
        merged = list(coding_freqs)
        for v in cand.tolist():
            if all(abs(v - u) > 1e-7 for u in merged):
                merged.append(float(v))
        if len(merged) >= nr:
            extra = [x for x in merged if all(abs(x - c) > 1e-7 for c in coding_freqs)]
            pick = np.round(np.linspace(0, len(extra) - 1, need_cont)).astype(np.int64)
            chosen_rivals = sorted(coding_freqs + [extra[int(i)] for i in pick])
            break
        bump += 2
    freqs = np.asarray(sorted(chosen_rivals + [float(f0)]), dtype=np.float64)
    periods = 1.0 / freqs
    f0_idx = int(np.argmin(np.abs(freqs - float(f0))))
    tmask = np.zeros(freqs.size, dtype=bool)
    tmask[f0_idx] = True
    cmask = np.any(np.abs(periods[:, None] - np.asarray(CODING_SENTINEL_PERIODS_BP)[None, :]) <= 1e-6, axis=1)
    return {
        "freqs": freqs, "periods_bp": periods, "f0_index": f0_idx, "target_mask": tmask,
        "rival_mask": ~tmask, "coding_harmonic_mask": cmask,
        "coding_harmonic_periods_bp": np.asarray(CODING_SENTINEL_PERIODS_BP, dtype=np.float64),
    }


def scan_rival_periods(
    seqs: Sequence[str] | np.ndarray, *,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    candidate_offsets_bp: np.ndarray | None = None,
    physical_counts: np.ndarray, p0_probs: np.ndarray, psf_kernel: np.ndarray | None = None,
    n_rivals: int = 77, half_win: int = 550, stft_half_w: float = 40.0,
    channel: str = "WW-SS", f0: float = F0_TARGET, holes: Sequence[tuple[float, float]] | None = None,
    block_ids: Sequence[Any] | np.ndarray | None = None, use_choice_lab_91: bool = False, is_half: bool = False,
) -> dict[str, Any]:
    """Scan ``f0 = 1/10.3`` against gap-free 77- or 91-freq rival grid with 2/3/6/9 bp flags."""
    offs = DEFAULT_CANDIDATE_OFFSETS_BP.copy() if candidate_offsets_bp is None else np.asarray(candidate_offsets_bp, dtype=np.float64)
    y_cnt, p0 = np.asarray(physical_counts, dtype=np.float64), np.asarray(p0_probs, dtype=np.float64)
    if y_cnt.ndim != 2 or p0.shape != y_cnt.shape or y_cnt.shape[1] != offs.size:
        raise ValueError(f"Shape mismatch: physical_counts={y_cnt.shape}, p0_probs={p0.shape}, G={offs.size}")
    n_g = int(offs.size)
    y_sum = np.sum(y_cnt, axis=1, keepdims=True)
    ok_ev = (y_sum[:, 0] > 0.0) & np.all(np.isfinite(p0), axis=1) & (np.sum(p0, axis=1) > 0.0)
    if int(np.sum(ok_ev)) < 3:
        raise ValueError("Need at least 3 promoters with positive physical_counts for rival period scan")
    resid = np.where(y_sum > 0.0, y_cnt / np.maximum(y_sum, 1e-30), 0.0) - p0 / np.maximum(np.sum(p0, axis=1, keepdims=True), 1e-30)

    grid = build_rival_period_grid(n_rivals=n_rivals, f0=f0, use_choice_lab_91=use_choice_lab_91)
    freqs = grid["freqs"]
    stft = stft_profile_multi_hole(
        seqs, half_win=int(half_win), is_half=bool(is_half), holes=holes, per_event_holes=per_event_holes,
        channel=channel, freqs=freqs, offsets=offs, stft_half_w=float(stft_half_w),
        return_per_event=True, compute_composition=False,
    )
    z_all = np.asarray(stft.z_per_event, dtype=np.complex128)
    re_x, im_x = np.where(np.isfinite(z_all.real), z_all.real, 0.0), np.where(np.isfinite(z_all.imag), z_all.imag, 0.0)
    if psf_kernel is not None:
        K = np.asarray(psf_kernel, dtype=np.float64)
        if K.shape != (n_g, n_g):
            raise ValueError(f"psf_kernel shape {K.shape} != ({n_g}, {n_g})")
        re_x, im_x = np.einsum("uv,nvf->nuf", K, re_x), np.einsum("uv,nvf->nuf", K, im_x)
    u_mat = np.stack([np.einsum("ng,ngf->nf", resid, re_x)[ok_ev], np.einsum("ng,ngf->nf", resid, im_x)[ok_ev]], axis=-1)
    if block_ids is not None:
        uniq_b, inv_b = np.unique(np.asarray(block_ids)[ok_ev], return_inverse=True)
        n_cl = int(uniq_b.size)
        if n_cl < 3:
            raise ValueError(f"Need at least 3 distinct blocks for clustered rival scan, got {n_cl}")
        u_cl = np.zeros((n_cl, freqs.size, 2), dtype=np.float64)
        np.add.at(u_cl, inv_b, u_mat)
    else:
        n_cl, u_cl = int(u_mat.shape[0]), u_mat

    u_bar = np.mean(u_cl, axis=0)
    u_bar_prom = np.sum(u_cl, axis=0) / float(np.sum(ok_ev))
    centered = u_cl - u_bar[None, :, :]
    cov_mean = np.einsum("nfi,nfj->fij", centered, centered) / float(n_cl * (n_cl - 1))
    n_f = int(freqs.size)
    score_stat, p_vals, dg_approx = np.zeros(n_f), np.ones(n_f), np.zeros(n_f)
    is_nyq = np.abs(freqs - 0.5) < 1e-9
    for fi in range(n_f):
        c_mat = 0.5 * (cov_mean[fi] + cov_mean[fi].T)
        eigs, vecs = np.linalg.eigh(c_mat)
        if float(eigs[-1]) <= 1e-24:
            continue
        if is_nyq[fi]:
            im = int(np.argmax(np.diag(c_mat)))
            score_stat[fi] = float(u_bar[fi, im] ** 2) / max(float(c_mat[im, im]), 1e-24)
            p_vals[fi] = float(chi2.sf(score_stat[fi], 1))
        else:
            keep = eigs > 1e-10 * float(eigs[-1])
            proj = vecs[:, keep].T @ u_bar[fi]
            score_stat[fi] = float(np.sum((proj * proj) / eigs[keep]))
            p_vals[fi] = float(chi2.sf(score_stat[fi], int(np.sum(keep))))
        dg_approx[fi] = 0.5 * float(np.dot(u_bar_prom[fi], u_bar_prom[fi]))

    f0_idx, r_idx, c_idx = int(grid["f0_index"]), np.flatnonzero(grid["rival_mask"]), np.flatnonzero(grid["coding_harmonic_mask"])
    br_idx = int(r_idx[int(np.argmax(score_stat[r_idx]))])
    bc_idx = int(c_idx[int(np.argmax(score_stat[c_idx]))]) if c_idx.size > 0 else -1
    f0_st, br_st = float(score_stat[f0_idx]), float(score_stat[br_idx])
    bc_st = float(score_stat[bc_idx]) if bc_idx >= 0 else float("nan")
    return {
        "freqs": freqs, "periods_bp": grid["periods_bp"], "f0_index": f0_idx,
        "target_mask": grid["target_mask"], "rival_mask": grid["rival_mask"],
        "coding_harmonic_mask": grid["coding_harmonic_mask"], "coding_harmonic_periods_bp": grid["coding_harmonic_periods_bp"],
        "n_rivals": int(r_idx.size), "n_promoters_used": int(np.sum(ok_ev)), "n_clusters": n_cl,
        "score_stat": score_stat, "p_values": p_vals, "delta_g_approx": dg_approx,
        "f0_score_stat": f0_st, "f0_p_value": float(p_vals[f0_idx]),
        "best_rival_index": br_idx, "best_rival_period_bp": float(grid["periods_bp"][br_idx]),
        "best_rival_score_stat": br_st, "rival_margin_f0": float(f0_st - br_st),
        "f0_beats_all_rivals": bool(f0_st > br_st),
        "best_coding_harmonic_period_bp": float(grid["periods_bp"][bc_idx]) if bc_idx >= 0 else float("nan"),
        "best_coding_harmonic_score_stat": bc_st,
        "coding_harmonic_flag": bool(bc_idx >= 0 and bc_st >= max(f0_st, 1e-12)),
    }


def summarize_tss_dual_barrier_steer243(profiles: PositioningProfiles, **kwargs: Any) -> dict[str, Any]:
    """Run ``pos_lab.array_fit.fit_tss_dual_barrier`` with Pass-47 Steer 243 Option (b) guard."""
    out = asdict(fit_tss_dual_barrier(profiles, **kwargs))
    out["ci_interpretation"] = STEER243_CI_INTERPRETATION
    out["systematic_model_uncertainty_min_bp"] = STEER243_SYSTEMATIC_MIN_BP
    out["refuse_sub_15bp_difference_claims"] = True
    return out


def compare_tss_dual_barrier_steer243(
    summary_a: Mapping[str, Any], summary_b: Mapping[str, Any], *, field: str = "d_plus1_bp",
) -> dict[str, Any]:
    """Refuse any <= 15 bp positional difference claim from ``fit_tss_dual_barrier`` (Steer 243)."""
    val_a, val_b = float(summary_a[field]), float(summary_b[field])
    diff_bp = val_a - val_b
    min_sys = max(
        float(summary_a.get("systematic_model_uncertainty_min_bp", STEER243_SYSTEMATIC_MIN_BP)),
        float(summary_b.get("systematic_model_uncertainty_min_bp", STEER243_SYSTEMATIC_MIN_BP)),
        STEER243_SYSTEMATIC_MIN_BP,
    )
    admissible = bool(math.isfinite(diff_bp) and abs(diff_bp) > min_sys)
    return {
        "field": field, "value_a_bp": val_a, "value_b_bp": val_b, "diff_bp": diff_bp,
        "abs_diff_bp": abs(diff_bp), "systematic_model_uncertainty_min_bp": min_sys,
        "ci_interpretation": STEER243_CI_INTERPRETATION, "claim_admissible": admissible,
        "verdict": "ADMISSIBLE_ABOVE_15BP_FLOOR" if admissible else "REFUSED_STEER243_SUB_15BP_SYSTEMATIC_UNCERTAINTY",
    }


__all__ = [
    "DEFAULT_CANDIDATE_OFFSETS_BP", "POS_LAB_DIR", "STEER243_CI_INTERPRETATION",
    "STEER243_SYSTEMATIC_MIN_BP", "build_promoter_holes_half_open", "build_rival_period_grid",
    "compare_tss_dual_barrier_steer243", "extract_promoter_rotational_fields",
    "scan_rival_periods", "summarize_tss_dual_barrier_steer243", "verify_pos_lab_readonly",
]
