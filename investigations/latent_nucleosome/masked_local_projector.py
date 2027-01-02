"""Masked local physical-prediction projectors, short-tract evaluator, & visible-only features.

Implements ``08_REVIEW_AND_MASKED_LOCAL_PHYSICAL_BENCHMARK.md`` §§4.2–4.3:
- Production ``>= 96``-bond arms: ``Full, H5, H10, H12, H15, H20, H25, Real_holes``.
- Short-tract diagnostic evaluator (never lowering ``field_projector.py``'s 96-bond floor):
  ``L12, R12, Joint12``, mirrored 48-base ``Remote_{L,R}_{60,73,90}`` at exact ``±60.5/±73.5/±90.5 bp``,
  and 93-base ``Exon_replay`` with dense WLS parity, Schur conditioning, leverage, & overlap helpers.
- Strictly hidden-base-blind ``B_local`` & ``flex_pos_ws`` feature extractors + design-rank audit.

Zero bare ``assert`` statements so ``python3 -O`` enforces every runtime contract.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
import math
from typing import Any

import numpy as np

from investigations.latent_nucleosome.coordinates import (
    CORE_BONDS, CORE_FOOTPRINT_BP, CORE_HALF_SPAN_BP, OMEGA_10P3,
    encode_dna_sequence, footprint_bond_offsets,
)
from investigations.latent_nucleosome.field_projector import centered_dpss_taper
from investigations.tree_of_life.pos_lab.masking_gls import WW_SS_LUT

PRODUCTION_MIN_BONDS: int = 96
SHORT_TRACT_MIN_STEPS: int = 15
SHORT_TRACT_MIN_FRAC: float = 0.80
DEFAULT_MAX_COND_G2: float = 10.0

HOLE_RADII_ARMS: dict[str, int] = {"Full": 0, "H5": 5, "H10": 10, "H12": 12, "H15": 15, "H20": 20, "H25": 25}
REMOTE_DISPLACEMENTS_BP: dict[str, float] = {
    "Remote_L_60": -60.5, "Remote_R_60": 60.5, "Remote_L_73": -73.5,
    "Remote_R_73": 73.5, "Remote_L_90": -90.5, "Remote_R_90": 90.5,
}
PRODUCTION_ARMS: tuple[str, ...] = ("Full", "H5", "H10", "H12", "H15", "H20", "H25", "Real_holes")
SHORT_TRACT_DIAGNOSTIC_ARMS: tuple[str, ...] = (
    "L12", "R12", "Joint12", "Remote_L_60", "Remote_R_60", "Remote_L_73",
    "Remote_R_73", "Remote_L_90", "Remote_R_90", "Exon_replay",
)
ALL_GEOMETRY_ARMS: tuple[str, ...] = PRODUCTION_ARMS + SHORT_TRACT_DIAGNOSTIC_ARMS
B_LOCAL_FEATURE_NAMES: tuple[str, ...] = (
    "u1", "u2", "u1_fvis", "u1_gc", "u1_gc2", "u1_gc3", "u1_cpg", "u1_d3", "u1_pat", "u1_gcgrad",
    "u2_fvis", "u2_gc", "u2_cpg", "u2_d3", "u2_pat", "u2_gcgrad",
)


@dataclass(frozen=True)
class MaskedGeometrySpec:
    """Exact base/step visibility geometry for one locus center and arm."""

    arm: str; center: int; crop_start: int; crop_end: int
    visible_base_mask: np.ndarray; visible_step_mask: np.ndarray
    step_u_rel_c: np.ndarray; step_u_local: np.ndarray; tract_delta_bp: float
    taper_weights: np.ndarray; nominal_steps: int; hidden_steps: int
    evaluator_tier: str; min_required_steps: int; hidden_intervals: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class MaskedProjectionReceipt:
    """Single-locus masked projection output with separate geometry vs natural-gap receipts."""

    arm: str; center: int; z: complex; re_z: float; im_z: float; is_valid: bool; evaluator_tier: str
    nominal_steps: int; hidden_steps: int; natural_gap_steps: int; n_retained_steps: int
    valid_frac: float; retained_taper_mass: float; noise_gain: float; cond_g2: float
    max_leverage: float; tract_delta_bp: float; fail_reason: str = ""
    z_left: complex | None = None; z_right: complex | None = None
    receipt_left: MaskedProjectionReceipt | None = None; receipt_right: MaskedProjectionReceipt | None = None


@dataclass(frozen=True)
class BatchProjectionResult:
    """Vectorized masked projection outputs and receipts across query centers."""

    arm: str; centers: np.ndarray; re_z: np.ndarray; im_z: np.ndarray; is_valid: np.ndarray
    evaluator_tier: str; nominal_steps: np.ndarray; hidden_steps: np.ndarray
    natural_gap_steps: np.ndarray; n_retained_steps: np.ndarray; retained_taper_mass: np.ndarray
    noise_gain: np.ndarray; cond_g2: np.ndarray; max_leverage: np.ndarray; tract_delta_bp: np.ndarray
    re_z_left: np.ndarray | None = None; im_z_left: np.ndarray | None = None
    re_z_right: np.ndarray | None = None; im_z_right: np.ndarray | None = None

    @property
    def z(self) -> np.ndarray: return self.re_z + 1j * self.im_z


def central_hole_interval(center: int, m: int) -> tuple[int, int]:
    """Return 0-based half-open hidden base interval ``[c - m + 1, c + m)`` for ``|b - c| < m``."""
    c_int, m_int = int(center), int(m)
    if m_int < 0 or m_int > CORE_HALF_SPAN_BP:
        raise ValueError(f"Hole radius m must lie in [0, {CORE_HALF_SPAN_BP}], got {m!r}")
    return (c_int, c_int) if m_int == 0 else (c_int - m_int + 1, c_int + m_int)


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    cleaned = sorted((int(a), int(b)) for a, b in intervals if int(b) > int(a))
    if not cleaned: return ()
    merged: list[tuple[int, int]] = [cleaned[0]]
    for lo, hi in cleaned[1:]:
        if lo <= merged[-1][1]: merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else: merged.append((lo, hi))
    return tuple(merged)


@lru_cache(maxsize=32)
def _cached_dpss(n_steps: int, nw: float = 1.0) -> np.ndarray:
    arr = centered_dpss_taper(n_steps, nw=nw); arr.setflags(write=False); return arr


def _validate_arm(arm: str) -> str:
    if arm not in ALL_GEOMETRY_ARMS:
        raise ValueError(f"Unknown geometry arm {arm!r}; expected one of {ALL_GEOMETRY_ARMS}")
    return arm


def build_geometry_spec(
    arm: str, center: int, *, protected_intervals: Sequence[tuple[int, int]] | None = None,
    exon_h: int = 0, exon_strand: int = 1, exon_crop_start: int | None = None,
    taper_mode: str = "default", allow_short_tract_real_holes: bool = False,
) -> MaskedGeometrySpec:
    """Build exact base/step masks, coordinates, taper, and support tier for ``(arm, center)``."""
    _validate_arm(arm)
    c_int = int(center)
    if taper_mode not in ("default", "centered", "tract"):
        raise ValueError(f"taper_mode must be 'default', 'centered', or 'tract', got {taper_mode!r}")
    if arm in HOLE_RADII_ARMS or arm in ("L12", "R12", "Joint12", "Real_holes"):
        crop_start, crop_end = c_int - CORE_HALF_SPAN_BP, c_int + CORE_HALF_SPAN_BP + 1
        vis_b = np.ones(CORE_FOOTPRINT_BP, dtype=bool)
        if arm in HOLE_RADII_ARMS:
            h_lo, h_hi = central_hole_interval(c_int, HOLE_RADII_ARMS[arm])
            hidden_ivs = ((h_lo, h_hi),) if h_hi > h_lo else ()
            if h_hi > h_lo: vis_b[h_lo - crop_start : h_hi - crop_start] = False
            tier, min_req = "production", PRODUCTION_MIN_BONDS
        elif arm == "L12":
            h_lo, h_hi = c_int - 11, crop_end; vis_b[h_lo - crop_start :] = False
            hidden_ivs, tier = ((h_lo, h_hi),), "short_tract_diagnostic"
            min_req = max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * 61)))
        elif arm == "R12":
            h_lo, h_hi = crop_start, c_int + 12; vis_b[: h_hi - crop_start] = False
            hidden_ivs, tier = ((h_lo, h_hi),), "short_tract_diagnostic"
            min_req = max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * 61)))
        elif arm == "Joint12":
            h_lo, h_hi = central_hole_interval(c_int, 12); vis_b[h_lo - crop_start : h_hi - crop_start] = False
            hidden_ivs, tier = ((h_lo, h_hi),), "short_tract_diagnostic"
            min_req = 2 * max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * 61)))
        else:
            hidden_ivs = _merge_intervals(protected_intervals or ())
            for lo, hi in hidden_ivs:
                cl, ch = max(crop_start, lo), min(crop_end, hi)
                if ch > cl: vis_b[cl - crop_start : ch - crop_start] = False
            nom_tmp = int(np.sum(vis_b[:-1] & vis_b[1:]))
            if allow_short_tract_real_holes and nom_tmp < PRODUCTION_MIN_BONDS:
                tier, min_req = "short_tract_diagnostic", max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * max(nom_tmp, 1))))
            else:
                tier, min_req = "production", PRODUCTION_MIN_BONDS
        vis_s = vis_b[:-1] & vis_b[1:]
        nom_steps, u_rel = int(np.sum(vis_s)), footprint_bond_offsets(CORE_HALF_SPAN_BP)
        if arm in ("L12", "R12") and taper_mode == "tract":
            w = np.zeros(CORE_BONDS, dtype=np.float64); w[vis_s] = _cached_dpss(nom_steps, 1.0)
        else:
            w = _cached_dpss(CORE_BONDS, 1.0).copy()
        return MaskedGeometrySpec(arm, c_int, crop_start, crop_end, vis_b, vis_s, u_rel, u_rel.copy(), 0.0, w, nom_steps, CORE_BONDS - nom_steps, tier, min_req, hidden_ivs)

    if arm in REMOTE_DISPLACEMENTS_BP:
        delta, n_bases, n_steps = REMOTE_DISPLACEMENTS_BP[arm], 48, 47
        crop_start = int(round(c_int + delta - 0.5 * (n_bases - 1))); crop_end = crop_start + n_bases
        u_loc = np.arange(-0.5 * (n_steps - 1), 0.5 * (n_steps - 1) + 1.0, 1.0, dtype=np.float64)
        hid = _merge_intervals(((min(c_int - CORE_HALF_SPAN_BP, crop_start), crop_start), (crop_end, max(c_int + CORE_HALF_SPAN_BP + 1, crop_end))))
        min_req = max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * n_steps)))
        return MaskedGeometrySpec(arm, c_int, crop_start, crop_end, np.ones(n_bases, dtype=bool), np.ones(n_steps, dtype=bool), u_loc + delta, u_loc, delta, _cached_dpss(n_steps, 1.0).copy(), n_steps, CORE_BONDS - n_steps, "short_tract_diagnostic", min_req, hid)

    h_int, s_sign, n_bases, n_steps = int(exon_h), int(exon_strand), 93, 92
    if h_int not in (0, 1, 2) or s_sign not in (1, -1): raise ValueError(f"Invalid exon_h={exon_h!r} or exon_strand={exon_strand!r}")
    crop_start = int(exon_crop_start) if exon_crop_start is not None else ((c_int - 15) + 42 + h_int if s_sign == 1 else (c_int - 26 - h_int) - n_bases)
    crop_end = crop_start + n_bases
    delta = (crop_start + 0.5 * (n_bases - 1)) - float(c_int)
    u_loc = np.arange(-0.5 * (n_steps - 1), 0.5 * (n_steps - 1) + 1.0, 1.0, dtype=np.float64)
    hid = _merge_intervals(((min(c_int - CORE_HALF_SPAN_BP, crop_start), crop_start), (crop_end, max(c_int + CORE_HALF_SPAN_BP + 1, crop_end))))
    min_req = max(SHORT_TRACT_MIN_STEPS, int(math.ceil(SHORT_TRACT_MIN_FRAC * n_steps)))
    return MaskedGeometrySpec("Exon_replay", c_int, crop_start, crop_end, np.ones(n_bases, dtype=bool), np.ones(n_steps, dtype=bool), u_loc + delta, u_loc, delta, _cached_dpss(n_steps, 1.0).copy(), n_steps, max(0, CORE_BONDS - n_steps), "short_tract_diagnostic", min_req, hid)


def mask_sequence_to_visible(
    seq: str | bytes | np.ndarray, spec: MaskedGeometrySpec, hard_mask: np.ndarray | Sequence[bool] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract sanitized crop bases with EVERY hidden or hard-masked base overwritten with 4 (N)."""
    enc = encode_dna_sequence(seq); n_seq = int(enc.size)
    if spec.crop_start < 0 or spec.crop_end > n_seq:
        raise IndexError(f"Crop [{spec.crop_start}, {spec.crop_end}) out of bounds for seq length {n_seq}")
    crop, vis = enc[spec.crop_start : spec.crop_end].copy(), spec.visible_base_mask.copy()
    if hard_mask is not None:
        hm = np.asarray(hard_mask, dtype=bool)
        if hm.ndim != 1 or hm.size != n_seq: raise ValueError(f"hard_mask shape {hm.shape} != seq length ({n_seq},)")
        vis &= ~hm[spec.crop_start : spec.crop_end]
    valid_base = vis & (crop < 4); crop[~valid_base] = np.uint8(4)
    return crop, valid_base


def compute_octamer_overlap(
    spec: MaskedGeometrySpec, d_offsets: Sequence[int] | np.ndarray = tuple(range(-20, 21)),
) -> dict[str, np.ndarray]:
    """Exact visible base & step overlap with a 147-bp octamer centered at ``c + d_offset``."""
    offs = np.asarray(d_offsets, dtype=np.int64).ravel()
    vis_b, vis_s = spec.crop_start + np.flatnonzero(spec.visible_base_mask), spec.crop_start + np.flatnonzero(spec.visible_step_mask)
    ov_b = np.array([int(np.sum((vis_b >= spec.center + d - CORE_HALF_SPAN_BP) & (vis_b <= spec.center + d + CORE_HALF_SPAN_BP))) for d in offs.tolist()], dtype=np.int64)
    ov_s = np.array([int(np.sum((vis_s >= spec.center + d - CORE_HALF_SPAN_BP) & (vis_s < spec.center + d + CORE_HALF_SPAN_BP))) for d in offs.tolist()], dtype=np.int64)
    return {"d_offsets": offs, "overlap_bases": ov_b, "overlap_steps": ov_s, "frac_tract_bases": ov_b / float(max(vis_b.size, 1)), "frac_octamer_bases": ov_b / float(CORE_FOOTPRINT_BP)}


def _build_harmonic_design(u_m: np.ndarray, u_ref: np.ndarray, omega: float, detrend_degree: int) -> tuple[np.ndarray, int]:
    c_m, s_m = np.cos(omega * u_m), np.sin(omega * u_m)
    if detrend_degree == 0: return np.column_stack((np.ones_like(u_m), c_m, s_m)), 1
    if detrend_degree == 2:
        mu = float(np.mean(u_ref))
        u_sc = (u_m - mu) / max(float(np.max(np.abs(u_ref - mu))), 1.0)
        return np.column_stack((np.ones_like(u_m), u_sc, u_sc * u_sc, c_m, s_m)), 3
    raise ValueError(f"detrend_degree must be 0 or 2, got {detrend_degree!r}")


def _solve_wls_core(
    u_m: np.ndarray, u_ref: np.ndarray, w_m: np.ndarray, omega: float, detrend_degree: int, max_cond_g2: float,
) -> tuple[np.ndarray | None, float, float, float, bool, str]:
    """Build masked WLS linear projector ``p_sub`` plus ``(v_gain, cond_g2, max_lev, ok, reason)``."""
    if w_m.size == 0 or not bool(np.all(w_m > 0.0)): return None, float("nan"), float("inf"), float("nan"), False, "zero_taper_weight"
    X, p_t = _build_harmonic_design(u_m, u_ref, omega, detrend_degree)
    if X.shape[0] <= X.shape[1]: return None, float("nan"), float("inf"), float("nan"), False, "underdetermined"
    Xw = X * w_m[:, None]; G = Xw.T @ X
    try: schur = G[p_t:, p_t:] - G[:p_t, p_t:].T @ np.linalg.solve(G[:p_t, :p_t], G[:p_t, p_t:])
    except np.linalg.LinAlgError: return None, float("nan"), float("inf"), float("nan"), False, "singular_trend"
    tr, disc = float(schur[0, 0] + schur[1, 1]), float(math.hypot(float(schur[0, 0] - schur[1, 1]), 2.0 * float(schur[0, 1])))
    lmin, lmax, det_s = 0.5 * (tr - disc), 0.5 * (tr + disc), float(schur[0, 0] * schur[1, 1] - schur[0, 1] * schur[1, 0])
    if lmin <= 1e-12 or det_s <= 1e-15: return None, float("nan"), float("inf"), float("nan"), False, "ill_conditioned_schur"
    cond = lmax / lmin
    if cond > float(max_cond_g2): return None, float("nan"), cond, float("nan"), False, f"cond_g2_gt_{max_cond_g2:g}"
    try: G_inv = np.linalg.inv(G)
    except np.linalg.LinAlgError: return None, float("nan"), cond, float("nan"), False, "singular_gram"
    M = (X * (w_m * w_m)[:, None]).T @ X
    v_gain = float(G_inv[p_t] @ M @ G_inv[p_t] + G_inv[p_t + 1] @ M @ G_inv[p_t + 1])
    if not math.isfinite(v_gain) or v_gain <= 0.0: return None, float("nan"), cond, float("nan"), False, "invalid_v_gain"
    return (Xw @ G_inv[p_t]) - 1j * (Xw @ G_inv[p_t + 1]), v_gain, cond, float(np.max(w_m * np.einsum("ij,jk,ik->i", X, G_inv, X))), True, ""


def direct_dense_wls_masked_reference(
    seq: str | bytes | np.ndarray, spec: MaskedGeometrySpec, *, hard_mask: np.ndarray | Sequence[bool] | None = None,
    omega: float = OMEGA_10P3, detrend_degree: int = 0, reference_origin: str = "center",
) -> complex:
    """Brute-force dense WLS reference translated directly to ``c`` or local tract center."""
    if reference_origin not in ("center", "local"): raise ValueError(f"Invalid reference_origin={reference_origin!r}")
    vis_enc, vis_valid = mask_sequence_to_visible(seq, spec, hard_mask=hard_mask)
    vs = spec.visible_step_mask & vis_valid[:-1] & vis_valid[1:]
    sig = WW_SS_LUT[np.where(vs, vis_enc[:-1].astype(np.int16) * 4 + vis_enc[1:].astype(np.int16), 16)]
    u_use = spec.step_u_rel_c if reference_origin == "center" else spec.step_u_local
    X, p_t = _build_harmonic_design(u_use[vs], u_use[vs], float(omega), int(detrend_degree))
    sqw = np.sqrt(spec.taper_weights[vs])
    beta = np.linalg.lstsq(X * sqw[:, None], sig[vs] * sqw, rcond=None)[0]
    return complex(float(beta[p_t]), -float(beta[p_t + 1]))


def project_masked_local(
    seq: str | bytes | np.ndarray, center: int, arm: str = "H12", *,
    hard_mask: np.ndarray | Sequence[bool] | None = None, omega: float = OMEGA_10P3, detrend_degree: int = 0,
    protected_intervals: Sequence[tuple[int, int]] | None = None, exon_h: int = 0, exon_strand: int = 1,
    exon_crop_start: int | None = None, taper_mode: str = "default", max_cond_g2: float = DEFAULT_MAX_COND_G2,
    allow_short_tract_real_holes: bool = False,
) -> MaskedProjectionReceipt:
    """Project one query center under ``arm`` with strict hidden-base isolation and receipt."""
    _validate_arm(arm); c_int = int(center)
    if arm == "Joint12":
        rl = project_masked_local(seq, c_int, "L12", hard_mask=hard_mask, omega=omega, detrend_degree=detrend_degree, taper_mode=taper_mode, max_cond_g2=max_cond_g2)
        rr = project_masked_local(seq, c_int, "R12", hard_mask=hard_mask, omega=omega, detrend_degree=detrend_degree, taper_mode=taper_mode, max_cond_g2=max_cond_g2)
        ok, za = bool(rl.is_valid and rr.is_valid), (0.5 * (rl.z + rr.z) if (rl.is_valid and rr.is_valid) else 0.0j)
        n_nom, n_ret, n_gap = rl.nominal_steps + rr.nominal_steps, rl.n_retained_steps + rr.n_retained_steps, rl.natural_gap_steps + rr.natural_gap_steps
        return MaskedProjectionReceipt("Joint12", c_int, za, float(za.real), float(za.imag), ok, "short_tract_diagnostic", n_nom, CORE_BONDS - n_nom, n_gap, n_ret, float(n_ret) / float(max(n_nom, 1)), rl.retained_taper_mass + rr.retained_taper_mass, 0.25 * (rl.noise_gain + rr.noise_gain) if ok else float("nan"), max(rl.cond_g2, rr.cond_g2), max(rl.max_leverage, rr.max_leverage), 0.0, "" if ok else f"L12:{rl.fail_reason or 'ok'}|R12:{rr.fail_reason or 'ok'}", rl.z, rr.z, rl, rr)

    spec = build_geometry_spec(arm, c_int, protected_intervals=protected_intervals, exon_h=exon_h, exon_strand=exon_strand, exon_crop_start=exon_crop_start, taper_mode=taper_mode, allow_short_tract_real_holes=allow_short_tract_real_holes)
    enc = encode_dna_sequence(seq)
    if spec.crop_start < 0 or spec.crop_end > int(enc.size):
        return MaskedProjectionReceipt(arm, c_int, 0.0j, 0.0, 0.0, False, spec.evaluator_tier, spec.nominal_steps, spec.hidden_steps, spec.nominal_steps, 0, 0.0, 0.0, float("nan"), float("inf"), float("nan"), spec.tract_delta_bp, "out_of_bounds")
    vis_enc, vis_valid = mask_sequence_to_visible(enc, spec, hard_mask=hard_mask)
    fs = spec.visible_step_mask & vis_valid[:-1] & vis_valid[1:]
    n_ret, n_gap = int(np.sum(fs)), spec.nominal_steps - int(np.sum(fs))
    ret_mass, v_frac = float(np.sum(spec.taper_weights[fs]) / max(float(np.sum(spec.taper_weights)), 1e-30)), float(n_ret) / float(max(spec.nominal_steps, 1))
    if n_ret < spec.min_required_steps:
        return MaskedProjectionReceipt(arm, c_int, 0.0j, 0.0, 0.0, False, spec.evaluator_tier, spec.nominal_steps, spec.hidden_steps, n_gap, n_ret, v_frac, ret_mass, float("nan"), float("inf"), float("nan"), spec.tract_delta_bp, f"min_steps_lt_{spec.min_required_steps}")
    sig = WW_SS_LUT[np.where(fs, vis_enc[:-1].astype(np.int16) * 4 + vis_enc[1:].astype(np.int16), 16)]
    p_sub, vg, cond, mlev, ok, reason = _solve_wls_core(spec.step_u_local[fs], spec.step_u_local, spec.taper_weights[fs], float(omega), int(detrend_degree), float(max_cond_g2))
    if not ok or p_sub is None:
        return MaskedProjectionReceipt(arm, c_int, 0.0j, 0.0, 0.0, False, spec.evaluator_tier, spec.nominal_steps, spec.hidden_steps, n_gap, n_ret, v_frac, ret_mass, vg, cond, mlev, spec.tract_delta_bp, reason)
    z_loc = complex(float(sig[fs] @ p_sub.real), float(sig[fs] @ p_sub.imag))
    z_c = z_loc * complex(math.cos(-float(omega) * spec.tract_delta_bp), math.sin(-float(omega) * spec.tract_delta_bp)) if spec.tract_delta_bp != 0.0 else z_loc
    return MaskedProjectionReceipt(arm, c_int, z_c, float(z_c.real), float(z_c.imag), True, spec.evaluator_tier, spec.nominal_steps, spec.hidden_steps, n_gap, n_ret, v_frac, ret_mass, vg, cond, mlev, spec.tract_delta_bp, "")


def project_masked_local_batch(
    seq: str | bytes | np.ndarray, centers: Sequence[int] | np.ndarray, arm: str = "H12", *,
    hard_mask: np.ndarray | Sequence[bool] | None = None, omega: float = OMEGA_10P3, detrend_degree: int = 0,
    protected_intervals_per_center: Sequence[Sequence[tuple[int, int]]] | None = None,
    exon_h_per_center: Sequence[int] | np.ndarray | None = None, exon_strand_per_center: Sequence[int] | np.ndarray | None = None,
    exon_crop_starts: Sequence[int] | np.ndarray | None = None, taper_mode: str = "default",
    max_cond_g2: float = DEFAULT_MAX_COND_G2, allow_short_tract_real_holes: bool = False,
) -> BatchProjectionResult:
    """Vectorized masked local projection across query centers with exact receipt parity."""
    _validate_arm(arm)
    c_arr = np.asarray(centers, dtype=np.int64).ravel(); n_c = int(c_arr.size)
    if arm == "Joint12":
        bl = project_masked_local_batch(seq, c_arr, "L12", hard_mask=hard_mask, omega=omega, detrend_degree=detrend_degree, taper_mode=taper_mode, max_cond_g2=max_cond_g2)
        br = project_masked_local_batch(seq, c_arr, "R12", hard_mask=hard_mask, omega=omega, detrend_degree=detrend_degree, taper_mode=taper_mode, max_cond_g2=max_cond_g2)
        ok = bl.is_valid & br.is_valid
        return BatchProjectionResult("Joint12", c_arr, np.where(ok, 0.5 * (bl.re_z + br.re_z), 0.0), np.where(ok, 0.5 * (bl.im_z + br.im_z), 0.0), ok, "short_tract_diagnostic", bl.nominal_steps + br.nominal_steps, CORE_BONDS - (bl.nominal_steps + br.nominal_steps), bl.natural_gap_steps + br.natural_gap_steps, bl.n_retained_steps + br.n_retained_steps, bl.retained_taper_mass + br.retained_taper_mass, np.where(ok, 0.25 * (bl.noise_gain + br.noise_gain), np.nan), np.maximum(bl.cond_g2, br.cond_g2), np.maximum(bl.max_leverage, br.max_leverage), np.zeros(n_c), bl.re_z, bl.im_z, br.re_z, br.im_z)

    enc = encode_dna_sequence(seq); n_seq = int(enc.size)
    hm_arr = None if hard_mask is None else np.asarray(hard_mask, dtype=bool)
    if hm_arr is not None and (hm_arr.ndim != 1 or hm_arr.size != n_seq): raise ValueError(f"hard_mask shape {hm_arr.shape} != ({n_seq},)")
    re_z, im_z, is_val = np.zeros(n_c), np.zeros(n_c), np.zeros(n_c, dtype=bool)
    nom_s, hid_s, gap_s, ret_s = (np.zeros(n_c, dtype=np.int32) for _ in range(4))
    ret_m, v_g, cg2, m_lev, t_del = np.zeros(n_c), np.full(n_c, np.nan), np.full(n_c, np.inf), np.full(n_c, np.nan), np.zeros(n_c)
    tier_out = "production" if arm in PRODUCTION_ARMS else "short_tract_diagnostic"
    if n_c == 0:
        return BatchProjectionResult(arm, c_arr, re_z, im_z, is_val, tier_out, nom_s, hid_s, gap_s, ret_s, ret_m, v_g, cg2, m_lev, t_del)

    if arm in HOLE_RADII_ARMS or arm in ("L12", "R12") or arm in REMOTE_DISPLACEMENTS_BP:
        spec0 = build_geometry_spec(arm, 0, taper_mode=taper_mode)
        tier_out, off_lo, off_hi = spec0.evaluator_tier, spec0.crop_start, spec0.crop_end
        p_sub, vg_n, cg_n, ml_n, ok_n, _ = _solve_wls_core(spec0.step_u_local[spec0.visible_step_mask], spec0.step_u_local, spec0.taper_weights[spec0.visible_step_mask], float(omega), int(detrend_degree), float(max_cond_g2))
        p_nom = np.zeros(spec0.visible_step_mask.size, dtype=np.complex128)
        if ok_n and p_sub is not None:
            p_nom[spec0.visible_step_mask] = p_sub * complex(math.cos(-float(omega) * spec0.tract_delta_bp), math.sin(-float(omega) * spec0.tract_delta_bp)) if spec0.tract_delta_bp != 0.0 else p_sub
        nom_mass = float(np.sum(spec0.taper_weights[spec0.visible_step_mask]) / max(float(np.sum(spec0.taper_weights)), 1e-30))
        base_ok = (enc < 4) & (~hm_arr) if hm_arr is not None else (enc < 4)
        nom_s.fill(spec0.nominal_steps); hid_s.fill(spec0.hidden_steps); t_del.fill(spec0.tract_delta_bp)
        in_b = (c_arr + off_lo >= 0) & (c_arr + off_hi <= n_seq); ib_idx = np.flatnonzero(in_b); gap_s[~in_b] = spec0.nominal_steps
        if ib_idx.size > 0:
            idx_b = c_arr[ib_idx][:, None] + np.arange(off_lo, off_hi, dtype=np.int64)[None, :]
            vb = base_ok[idx_b] & spec0.visible_base_mask[None, :]
            crop_enc = np.where(vb, enc[idx_b], np.uint8(4))
            nr = np.sum(spec0.visible_step_mask[None, :] & vb[:, :-1] & vb[:, 1:], axis=1, dtype=np.int32)
            ret_s[ib_idx], gap_s[ib_idx] = nr, spec0.nominal_steps - nr
            clean = (nr == spec0.nominal_steps) & ok_n
            if bool(np.any(clean)):
                ci, ce = ib_idx[clean], crop_enc[clean]
                sig_cl = WW_SS_LUT[np.where(spec0.visible_step_mask[None, :], ce[:, :-1].astype(np.int16) * 4 + ce[:, 1:].astype(np.int16), 16)]
                re_z[ci], im_z[ci], is_val[ci] = sig_cl @ p_nom.real, sig_cl @ p_nom.imag, True
                ret_m[ci], v_g[ci], cg2[ci], m_lev[ci] = nom_mass, vg_n, cg_n, ml_n
            for rel_i in np.flatnonzero((~clean) & (nr >= spec0.min_required_steps)).tolist():
                gi = int(ib_idx[rel_i])
                rec = project_masked_local(enc, int(c_arr[gi]), arm, hard_mask=hm_arr, omega=omega, detrend_degree=detrend_degree, taper_mode=taper_mode, max_cond_g2=max_cond_g2)
                re_z[gi], im_z[gi], is_val[gi], ret_m[gi], v_g[gi], cg2[gi], m_lev[gi] = rec.re_z, rec.im_z, rec.is_valid, rec.retained_taper_mass, rec.noise_gain, rec.cond_g2, rec.max_leverage
        return BatchProjectionResult(arm, c_arr, re_z, im_z, is_val, tier_out, nom_s, hid_s, gap_s, ret_s, ret_m, v_g, cg2, m_lev, t_del)

    for i in range(n_c):
        rec = project_masked_local(
            enc, int(c_arr[i]), arm, hard_mask=hm_arr, omega=omega, detrend_degree=detrend_degree,
            protected_intervals=None if protected_intervals_per_center is None else protected_intervals_per_center[i],
            exon_h=0 if exon_h_per_center is None else int(exon_h_per_center[i]),
            exon_strand=1 if exon_strand_per_center is None else int(exon_strand_per_center[i]),
            exon_crop_start=None if exon_crop_starts is None else int(exon_crop_starts[i]),
            taper_mode=taper_mode, max_cond_g2=max_cond_g2, allow_short_tract_real_holes=allow_short_tract_real_holes,
        )
        tier_out = rec.evaluator_tier
        re_z[i], im_z[i], is_val[i] = rec.re_z, rec.im_z, rec.is_valid
        nom_s[i], hid_s[i], gap_s[i], ret_s[i] = rec.nominal_steps, rec.hidden_steps, rec.natural_gap_steps, rec.n_retained_steps
        ret_m[i], v_g[i], cg2[i], m_lev[i], t_del[i] = rec.retained_taper_mass, rec.noise_gain, rec.cond_g2, rec.max_leverage, rec.tract_delta_bp
    return BatchProjectionResult(arm, c_arr, re_z, im_z, is_val, tier_out, nom_s, hid_s, gap_s, ret_s, ret_m, v_g, cg2, m_lev, t_del)


def evaluate_register_score(
    re_z: np.ndarray | float, im_z: np.ndarray | float, d_offsets: Sequence[float] | np.ndarray, *,
    omega: float = OMEGA_10P3, phase_unit: tuple[float, float] | None = None,
) -> np.ndarray:
    """Evaluate canonical register ``r(d) = -Re(z * exp(+i * omega * (d - c)))`` on ``d_offsets``."""
    rz, iz, offs = np.asarray(re_z, dtype=np.float64), np.asarray(im_z, dtype=np.float64), np.asarray(d_offsets, dtype=np.float64)
    c_a, s_a = np.cos(float(omega) * offs), np.sin(float(omega) * offs)
    re_rot = (float(rz) * c_a - float(iz) * s_a) if (rz.ndim == 0 and iz.ndim == 0) else (rz[..., None] * c_a - iz[..., None] * s_a)
    im_rot = (float(rz) * s_a + float(iz) * c_a) if (rz.ndim == 0 and iz.ndim == 0) else (rz[..., None] * s_a + iz[..., None] * c_a)
    return -re_rot if phase_unit is None else (float(phase_unit[0]) * (-re_rot) + float(phase_unit[1]) * im_rot)


def _max_run(mask_1d: np.ndarray) -> int:
    if mask_1d.size == 0 or not bool(np.any(mask_1d)): return 0
    d = np.diff(np.concatenate(([False], mask_1d, [False])).astype(np.int8))
    return int(np.max(np.flatnonzero(d == -1) - np.flatnonzero(d == 1)))


def extract_visible_local_baseline_features(
    seq: str | bytes | np.ndarray, spec: MaskedGeometrySpec, d_offsets: np.ndarray | Sequence[float], *,
    hard_mask: np.ndarray | Sequence[bool] | None = None,
) -> tuple[np.ndarray, dict[str, float]]:
    """Extract strictly hidden-base-blind ``(n_ext, 16)`` local baseline features for ``spec``."""
    vis_enc, vis_valid = mask_sequence_to_visible(seq, spec, hard_mask=hard_mask)
    u1 = np.asarray(d_offsets, dtype=np.float64).ravel() / 20.0; u2 = u1 * u1
    n_val_b = int(np.sum(vis_valid))
    f_vis = float(n_val_b) / float(max(int(np.sum(spec.visible_base_mask)), 1))
    is_gc = vis_valid & ((vis_enc == 1) | (vis_enc == 2))
    gc_vis = float(np.sum(is_gc)) / float(max(n_val_b, 1))
    vs = spec.visible_step_mask & vis_valid[:-1] & vis_valid[1:]
    cpg_vis = float(np.sum(vs & (vis_enc[:-1] == 1) & (vis_enc[1:] == 2))) / float(max(int(np.sum(vs)), 1))
    d3_vis = 0.0
    if vis_enc.size >= 3:
        v3 = vis_valid[:-2] & vis_valid[1:-1] & vis_valid[2:]
        if bool(np.any(v3)):
            d3_vis = float(np.unique(vis_enc[:-2][v3].astype(np.int16) * 16 + vis_enc[1:-1][v3].astype(np.int16) * 4 + vis_enc[2:][v3].astype(np.int16)).size) / 64.0
    pat_vis = float(max(_max_run(vis_valid & (vis_enc == 0)), _max_run(vis_valid & (vis_enc == 3)))) / 147.0
    bc = spec.crop_start + np.arange(vis_enc.size, dtype=np.int64)
    split_pt = float(spec.center) if (bool(np.any(spec.visible_base_mask & (bc < spec.center))) and bool(np.any(spec.visible_base_mask & (bc > spec.center)))) else float(spec.crop_start + 0.5 * (vis_enc.size - 1))
    lv, rv = vis_valid & (bc < split_pt), vis_valid & (bc > split_pt)
    gc_l = float(np.sum(is_gc & lv)) / float(max(int(np.sum(lv)), 1)) if bool(np.any(lv)) else gc_vis
    gc_r = float(np.sum(is_gc & rv)) / float(max(int(np.sum(rv)), 1)) if bool(np.any(rv)) else gc_vis
    gc_grad = gc_r - gc_l; gc_c = gc_vis - 0.5
    x_mat = np.column_stack((u1, u2, u1 * f_vis, u1 * gc_c, u1 * gc_c * gc_c, u1 * (gc_c ** 3), u1 * cpg_vis, u1 * d3_vis, u1 * pat_vis, u1 * gc_grad, u2 * f_vis, u2 * gc_c, u2 * cpg_vis, u2 * d3_vis, u2 * pat_vis, u2 * gc_grad))
    return x_mat, {"f_vis": f_vis, "gc_vis": gc_vis, "at_vis": (1.0 - gc_vis if n_val_b > 0 else 0.0), "cpg_vis": cpg_vis, "d3_vis": d3_vis, "poly_at_vis": pat_vis, "gc_grad_vis": gc_grad}


def extract_visible_flex_pos_ws_features(
    seq: str | bytes | np.ndarray, spec: MaskedGeometrySpec, d_offsets: np.ndarray | Sequence[int], *,
    hard_mask: np.ndarray | Sequence[bool] | None = None, max_half_span: int = CORE_HALF_SPAN_BP,
) -> np.ndarray:
    """Strictly hidden-base-blind RC-even additive W/S positional rival at true ``k = |b - d|``."""
    vis_enc, vis_valid = mask_sequence_to_visible(seq, spec, hard_mask=hard_mask)
    x_ws = np.where(vis_valid, np.where((vis_enc == 0) | (vis_enc == 3), 1.0, -1.0), 0.0)
    n_c, rel_c = int(x_ws.size), (spec.center + np.asarray(d_offsets, dtype=np.int64).ravel()) - spec.crop_start
    kg = np.arange(int(max_half_span) + 1, dtype=np.int64)[None, :]
    ip, im = rel_c[:, None] + kg, rel_c[:, None] - kg
    xp = np.where((ip >= 0) & (ip < n_c), x_ws[np.clip(ip, 0, max(n_c - 1, 0))], 0.0)
    xm = np.where((im >= 0) & (im < n_c), x_ws[np.clip(im, 0, max(n_c - 1, 0))], 0.0)
    out = 0.5 * (xp + xm); out[:, 0] = xp[:, 0]
    return np.ascontiguousarray(out, dtype=np.float64)


def check_design_rank(X_ext: np.ndarray, exposure_ext: np.ndarray, r_ext: np.ndarray | None = None, *, tol: float = 1e-10) -> dict[str, Any]:
    """Compute singular values, numerical rank, and optional harmonic ``R^2`` spanned by ``X_ext``."""
    x_arr, valid = np.asarray(X_ext, dtype=np.float64), np.asarray(exposure_ext, dtype=np.float64) > 0.0
    rows = x_arr[valid] if x_arr.ndim == 3 else x_arr[valid.ravel()]
    if rows.shape[0] == 0:
        return {"n_rows": 0, "n_cols": int(x_arr.shape[-1]), "rank": 0, "effective_rank": 0.0, "cond": float("inf"), "harmonic_r2": None}
    rc = rows - np.mean(rows, axis=0, keepdims=True)
    sv = np.linalg.svd(rc, compute_uv=False); smax = float(sv[0]) if sv.size else 0.0
    rank = int(np.sum(sv > float(tol) * max(smax, 1.0))); s2 = sv * sv
    eff_r = float((np.sum(s2) ** 2) / max(float(np.sum(s2 * s2)), 1e-30)) if smax > 0.0 else 0.0
    hr2: float | None = None
    if r_ext is not None:
        rv = np.asarray(r_ext, dtype=np.float64)[valid].ravel(); rv = rv - float(np.mean(rv)); den = float(np.dot(rv, rv))
        fit = rc @ np.linalg.lstsq(rc, rv, rcond=None)[0] if den > 1e-15 else np.zeros(1)
        hr2 = float(np.dot(fit, fit) / den) if den > 1e-15 else 0.0
    return {"n_rows": int(rows.shape[0]), "n_cols": int(rows.shape[1]), "rank": rank, "effective_rank": eff_r, "cond": float(smax / sv[rank - 1]) if rank >= 1 and sv[rank - 1] > 0.0 else float("inf"), "sval_max": smax, "sval_min": float(sv[-1]) if sv.size else 0.0, "harmonic_r2": hr2}
