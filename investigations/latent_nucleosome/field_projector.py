"""Annotation-blind Increment-1 sequence field projector, composition tracks, and chunk tiler.

Projects canonical-strand DNA onto the dyad-centered 146-bond Slepian ``DPSS(NW=1.0, K=1)``
complex rotational field ``z_d = beta_cos - i * beta_sin`` via ``float64`` ``oaconvolve``
plus exact ``3x3`` real-trig multi-hole GLS (``[1, cos(omega*u), sin(omega*u)]``, or
``detrend_degree=2`` ``pos_lab.masking_gls`` ``5x5`` mode), alongside lossless ``uint8``
``147 bp`` composition tracks, 12-term ``Model B`` baseline features, and ``256 bp``-halo
chunk stitching. Zero bare ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Any

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.signal import oaconvolve
from scipy.signal.windows import dpss

from investigations.latent_nucleosome.coordinates import (
    CORE_BONDS, CORE_FOOTPRINT_BP, CORE_HALF_SPAN_BP, OMEGA_10P3,
    encode_dna_sequence, footprint_bond_offsets, rc_conjugacy_error,
)
from investigations.latent_nucleosome.guard_and_manifest import (
    FieldManifest, assert_annotation_free_inputs, check_path_allowed,
)
from investigations.tree_of_life.pos_lab.incoh_power import (
    CODING_SENTINEL_FREQS, KM8_SIDEBANDS, compute_km_incoh_contrast, solve_km_sideband_weights,
)
from investigations.tree_of_life.pos_lab.masking_gls import (
    PrefixSumMultiHoleGLS, WW_SS_LUT, mask_to_hole_runs,
)

_SLICE_BLOCK_BP: int = 262_144
_DIRTY_BATCH_SIZE: int = 8_192


@dataclass(frozen=True)
class ChromFieldTrack:
    """Per-base Increment-1 rotational field and lossless 147-bp composition cache."""

    re_z: np.ndarray; im_z: np.ndarray; valid_center: np.ndarray; n_valid_bonds: np.ndarray
    gc_count_147: np.ndarray; at_count_147: np.ndarray; cpg_count_146: np.ndarray
    poly_a_max_147: np.ndarray; poly_t_max_147: np.ndarray; distinct_3mer_147: np.ndarray
    km8_power_10p3: np.ndarray | None = None
    p_3bp: np.ndarray | None = None; p_2bp: np.ndarray | None = None
    p_6bp: np.ndarray | None = None; p_9bp: np.ndarray | None = None

    @property
    def length(self) -> int:
        return int(self.re_z.shape[0])


def centered_dpss_taper(n_bonds: int = CORE_BONDS, nw: float = 1.0) -> np.ndarray:
    """Normalized strictly positive symmetric Slepian ``DPSS(NW=1.0, K=1)`` taper."""
    n = int(n_bonds)
    if n < 8 or not math.isfinite(nw) or nw <= 0.0:
        raise ValueError(f"Invalid n_bonds={n_bonds!r} or nw={nw!r}")
    raw = np.asarray(dpss(n, float(nw), Kmax=1)[0], dtype=np.float64)
    raw = -raw if float(np.sum(raw)) < 0.0 else raw
    sym = 0.5 * (raw + raw[::-1])
    if not np.all(sym > 0.0):
        raise ValueError(f"Non-positive DPSS taper encountered for n_bonds={n}, nw={nw}")
    return sym / float(np.sum(sym))


def _unpack_vec6_batch(vecs: np.ndarray) -> np.ndarray:
    mat = np.empty((vecs.shape[0], 3, 3), dtype=np.float64)
    mat[:, 0, 0], mat[:, 1, 1], mat[:, 2, 2] = vecs[:, 0], vecs[:, 3], vecs[:, 5]
    mat[:, 0, 1] = mat[:, 1, 0] = vecs[:, 1]
    mat[:, 0, 2] = mat[:, 2, 0] = vecs[:, 2]
    mat[:, 1, 2] = mat[:, 2, 1] = vecs[:, 4]
    return mat


class PrefixSum3x3TrigGLS:
    """Exact prefix-sum multi-hole real-trig GLS on ``[1, cos(omega*u), sin(omega*u)]``."""

    def __init__(
        self, u_coords: np.ndarray | None = None, omega: float = OMEGA_10P3, *,
        nw: float = 1.0, weights: np.ndarray | None = None,
    ) -> None:
        self.u = footprint_bond_offsets() if u_coords is None else np.asarray(u_coords, dtype=np.float64)
        if self.u.ndim != 1 or self.u.size < 8:
            raise ValueError(f"u_coords must be 1D with size >= 8, got {self.u.shape}")
        self.W, self.omega = int(self.u.size), float(omega)
        if not math.isfinite(self.omega) or self.omega <= 0.0 or self.omega > math.pi + 1e-12:
            raise ValueError(f"omega must lie in (0, pi], got {omega!r}")
        if weights is None:
            self.w = centered_dpss_taper(self.W, nw=nw)
        else:
            w_in = np.asarray(weights, dtype=np.float64)
            if w_in.shape != (self.W,) or not np.all(np.isfinite(w_in)) or np.any(w_in <= 0.0):
                raise ValueError(f"weights must be positive finite of shape ({self.W},)")
            self.w = w_in / float(np.sum(w_in))
        c, s = np.cos(self.omega * self.u), np.sin(self.omega * self.u)
        self.cos_u, self.sin_u = c, s
        self.is_nyquist = abs(self.omega - math.pi) < 1e-9
        self.nyquist_use_sin = bool(self.is_nyquist and float(np.sum(s * s)) >= float(np.sum(c * c)))
        w, w2 = self.w, self.w * self.w
        self.rhs_basis = np.column_stack((w, w * c, w * s))
        self.gram_rows = np.column_stack((w, w * c, w * s, w * c * c, w * c * s, w * s * s))
        self.meat_rows = np.column_stack((w2, w2 * c, w2 * s, w2 * c * c, w2 * c * s, w2 * s * s))
        self.prefix_G = np.vstack((np.zeros((1, 6)), np.cumsum(self.gram_rows, axis=0)))
        self.prefix_M = np.vstack((np.zeros((1, 6)), np.cumsum(self.meat_rows, axis=0)))
        self.G_full, self.M_full = self.prefix_G[self.W].copy(), self.prefix_M[self.W].copy()
        self.p0_unmasked, self.v0_unmasked = self.build_projector(())
        if not self.is_nyquist and rc_conjugacy_error(self.p0_unmasked, omega=self.omega) > 1e-12:
            raise RuntimeError("Unmasked 3x3 GLS projector failed RC conjugacy check")

    def _gram_from_holes(self, holes: Sequence[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray, int]:
        g_vec, m_vec, excl = self.G_full.copy(), self.M_full.copy(), 0
        merged: list[tuple[int, int]] = []
        for lo, hi in sorted((max(0, min(self.W, int(a))), max(0, min(self.W, int(b)))) for a, b in holes):
            if hi > lo:
                if merged and lo <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
                else:
                    merged.append((lo, hi))
        for lo, hi in merged:
            g_vec -= self.prefix_G[hi] - self.prefix_G[lo]
            m_vec -= self.prefix_M[hi] - self.prefix_M[lo]
            excl += hi - lo
        return g_vec, m_vec, self.W - excl

    @staticmethod
    def _invert_vec6_batch(
        g_vecs: np.ndarray, m_vecs: np.ndarray | None, *,
        is_nyquist: bool, nyquist_use_sin: bool, max_cond_g2: float = 10.0,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        n = g_vecs.shape[0]
        inv_out, v_gain, ok = np.zeros((n, 3, 3)), np.full(n, np.nan), np.zeros(n, dtype=bool)
        if is_nyquist:
            idx = 2 if nyquist_use_sin else 1
            g00, g0t, gtt = g_vecs[:, 0], g_vecs[:, idx], g_vecs[:, 5 if nyquist_use_sin else 3]
            det2 = g00 * gtt - g0t * g0t
            valid = (g00 > 1e-12) & (det2 > 1e-12 * g00)
            if bool(np.any(valid)):
                inv_d = 1.0 / det2[valid]
                inv_out[valid, 0, 0], inv_out[valid, idx, idx] = gtt[valid] * inv_d, g00[valid] * inv_d
                inv_out[valid, 0, idx] = inv_out[valid, idx, 0] = -g0t[valid] * inv_d
                ok[valid] = True
                if m_vecs is not None:
                    row = inv_out[valid, idx, :]
                    v_gain[valid] = np.einsum("bi,bij,bj->b", row, _unpack_vec6_batch(m_vecs[valid]), row)
            return inv_out, v_gain, ok
        g00, g01, g02, g11, g12, g22 = (g_vecs[:, k] for k in range(6))
        valid0 = g00 > 1e-12
        inv_g00 = np.where(valid0, 1.0 / np.where(valid0, g00, 1.0), 0.0)
        s11, s12, s22 = g11 - g01 * g01 * inv_g00, g12 - g01 * g02 * inv_g00, g22 - g02 * g02 * inv_g00
        tr, disc = s11 + s22, np.hypot(s11 - s22, 2.0 * s12)
        lmin, lmax, det_s = 0.5 * (tr - disc), 0.5 * (tr + disc), s11 * s22 - s12 * s12
        good = valid0 & (lmin > 1e-12) & (det_s > 1e-15) & (lmax <= float(max_cond_g2) * np.maximum(lmin, 1e-30))
        if bool(np.any(good)):
            inv_g = np.linalg.inv(_unpack_vec6_batch(g_vecs[good]))
            inv_out[good], ok[good] = inv_g, True
            if m_vecs is not None:
                m_mat = _unpack_vec6_batch(m_vecs[good])
                v_tot = np.einsum("bi,bij,bj->b", inv_g[:, 1, :], m_mat, inv_g[:, 1, :]) + np.einsum("bi,bij,bj->b", inv_g[:, 2, :], m_mat, inv_g[:, 2, :])
                v_ok = np.isfinite(v_tot) & (v_tot > 0.0)
                v_gain[good] = np.where(v_ok, v_tot, np.nan)
                ok[good] &= v_ok
        return inv_out, v_gain, ok

    def build_projector(
        self, holes: Sequence[tuple[int, int]] = (), *, min_unmasked_bonds: int = 15, max_cond_g2: float = 10.0,
    ) -> tuple[np.ndarray, float]:
        g_vec, m_vec, n_keep = self._gram_from_holes(holes)
        if n_keep < int(min_unmasked_bonds):
            return np.zeros(self.W, dtype=np.complex128), float("nan")
        inv_b, vg_b, ok_b = self._invert_vec6_batch(
            g_vec[None, :], m_vec[None, :], is_nyquist=self.is_nyquist, nyquist_use_sin=self.nyquist_use_sin, max_cond_g2=max_cond_g2,
        )
        if not bool(ok_b[0]):
            return np.zeros(self.W, dtype=np.complex128), float("nan")
        keep = np.ones(self.W, dtype=bool)
        for a, b in holes:
            lo, hi = max(0, min(self.W, int(a))), max(0, min(self.W, int(b)))
            if hi > lo: keep[lo:hi] = False
        inv3 = inv_b[0]
        return np.where(keep, self.rhs_basis @ inv3[1], 0.0) - 1j * np.where(keep, self.rhs_basis @ inv3[2], 0.0), float(vg_b[0])

    def solve_window(
        self, signal: np.ndarray, valid_step_mask: np.ndarray, *, min_unmasked_bonds: int = 96, max_cond_g2: float = 10.0,
    ) -> tuple[complex, float, bool]:
        sig, vm = np.asarray(signal, dtype=np.float64), np.asarray(valid_step_mask, dtype=bool)
        if sig.shape != (self.W,) or vm.shape != (self.W,):
            raise ValueError(f"Expected window shape ({self.W},), got {sig.shape} and {vm.shape}")
        if int(np.sum(vm)) < int(min_unmasked_bonds):
            return 0.0 + 0.0j, float("nan"), False
        g_vec, m_vec, _ = self._gram_from_holes(mask_to_hole_runs(vm))
        inv_b, vg_b, ok_b = self._invert_vec6_batch(
            g_vec[None, :], m_vec[None, :], is_nyquist=self.is_nyquist, nyquist_use_sin=self.nyquist_use_sin, max_cond_g2=max_cond_g2,
        )
        if not bool(ok_b[0]):
            return 0.0 + 0.0j, float("nan"), False
        beta = inv_b[0] @ (np.where(vm, sig, 0.0) @ self.rhs_basis)
        return complex(float(beta[1]), -float(beta[2])), float(vg_b[0]), True


def direct_wls_3x3_reference(
    signal: np.ndarray, valid_step_mask: np.ndarray, *,
    u_coords: np.ndarray | None = None, weights: np.ndarray | None = None, omega: float = OMEGA_10P3,
) -> complex:
    """Brute-force per-window weighted least-squares reference on ``[1, cos(omega*u), sin(omega*u)]``."""
    u = footprint_bond_offsets() if u_coords is None else np.asarray(u_coords, dtype=np.float64)
    w = centered_dpss_taper(u.size) if weights is None else np.asarray(weights, dtype=np.float64)
    vm = np.asarray(valid_step_mask, dtype=bool)
    u_m, sqw, y_m = u[vm], np.sqrt(w[vm]), np.asarray(signal, dtype=np.float64)[vm]
    if abs(float(omega) - math.pi) < 1e-9:
        beta = np.linalg.lstsq(np.column_stack((np.ones_like(u_m), np.sin(float(omega) * u_m))) * sqw[:, None], y_m * sqw, rcond=None)[0]
        return complex(0.0, -float(beta[1]))
    design = np.column_stack((np.ones_like(u_m), np.cos(float(omega) * u_m), np.sin(float(omega) * u_m)))
    beta = np.linalg.lstsq(design * sqw[:, None], y_m * sqw, rcond=None)[0]
    return complex(float(beta[1]), -float(beta[2]))


def _parse_hard_mask(hard_mask: np.ndarray | Sequence[bool] | None, seq_len: int) -> tuple[np.ndarray, np.ndarray]:
    if seq_len == 0:
        return np.zeros(0, dtype=bool), np.zeros(0, dtype=bool)
    if hard_mask is None:
        return np.zeros(seq_len, dtype=bool), np.zeros(max(seq_len - 1, 0), dtype=bool)
    hm = np.asarray(hard_mask, dtype=bool)
    if hm.ndim != 1:
        raise ValueError(f"hard_mask must be 1D, got shape {hm.shape}")
    if hm.size == seq_len:
        return hm, ((hm[:-1] | hm[1:]) if seq_len >= 2 else np.zeros(0, dtype=bool))
    if seq_len >= 2 and hm.size == seq_len - 1:
        base_m = np.zeros(seq_len, dtype=bool)
        base_m[0], base_m[-1] = hm[0], hm[-1]
        if seq_len > 2: base_m[1:-1] = hm[:-1] & hm[1:]
        return base_m, hm
    raise ValueError(f"hard_mask length {hm.size} incompatible with sequence length {seq_len}")


def _max_homopolymer_147(is_target_base: np.ndarray) -> np.ndarray:
    n = int(is_target_base.size)
    out = np.zeros(n, dtype=np.uint8)
    if n < CORE_FOOTPRINT_BP:
        return out
    n_win, acc = n - CORE_FOOTPRINT_BP + 1, out[CORE_HALF_SPAN_BP : n - CORE_HALF_SPAN_BP]
    for s0 in range(0, n_win, _SLICE_BLOCK_BP):
        w_cnt = min(_SLICE_BLOCK_BP, n_win - s0)
        sub = is_target_base[s0 : s0 + w_cnt + CORE_FOOTPRINT_BP - 1]
        idx = np.arange(sub.size, dtype=np.int32)
        left_len = idx - np.maximum.accumulate(np.where(sub, -1, idx))
        k_max = min(CORE_FOOTPRINT_BP, int(np.max(left_len)))
        if k_max == 0: continue
        cs, loc_acc = np.zeros(sub.size + 1, dtype=np.int32), np.zeros(w_cnt, dtype=np.uint8)
        for k in range(1, k_max + 1):
            np.cumsum(left_len >= k, dtype=np.int32, out=cs[1:])
            has_k = (cs[CORE_FOOTPRINT_BP : CORE_FOOTPRINT_BP + w_cnt] - cs[k - 1 : k - 1 + w_cnt]) > 0
            if not bool(np.any(has_k)): break
            loc_acc += has_k.astype(np.uint8)
        acc[s0 : s0 + w_cnt] = loc_acc
    return out


def _distinct_3mer_147(enc: np.ndarray, base_invalid: np.ndarray) -> np.ndarray:
    n = int(enc.size)
    out = np.zeros(n, dtype=np.uint8)
    if n < CORE_FOOTPRINT_BP:
        return out
    valid3 = ~(base_invalid[:-2] | base_invalid[1:-1] | base_invalid[2:])
    code3 = np.where(valid3, enc[:-2].astype(np.int16) * 16 + enc[1:-1].astype(np.int16) * 4 + enc[2:].astype(np.int16), -1)
    n_win, n_tri, acc = n - CORE_FOOTPRINT_BP + 1, CORE_FOOTPRINT_BP - 2, out[CORE_HALF_SPAN_BP : n - CORE_HALF_SPAN_BP]
    for s0 in range(0, n_win, _SLICE_BLOCK_BP):
        w_cnt = min(_SLICE_BLOCK_BP, n_win - s0)
        sub = code3[s0 : s0 + w_cnt + n_tri - 1]
        cs, loc = np.zeros(sub.size + 1, dtype=np.int32), np.zeros(w_cnt, dtype=np.uint8)
        for k in range(64):
            np.cumsum(sub == k, dtype=np.int32, out=cs[1:])
            loc += ((cs[n_tri : n_tri + w_cnt] - cs[:w_cnt]) > 0).astype(np.uint8)
        acc[s0 : s0 + w_cnt] = loc
    return out


def _solve_single_freq_hybrid(
    sig_zeroed: np.ndarray, bond_valid: np.ndarray, n_valid_win: np.ndarray, omega: float, *,
    min_unmasked_bonds: int, detrend_degree: int, need_v_gain: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_bases = int(sig_zeroed.size) + 1
    re_out, im_out = np.zeros(n_bases, dtype=np.float64), np.zeros(n_bases, dtype=np.float64)
    ok_out, vg_out = np.zeros(n_bases, dtype=bool), np.full(n_bases, np.nan, dtype=np.float64)
    if n_bases < CORE_FOOTPRINT_BP:
        return re_out, im_out, ok_out, vg_out
    hs, full_win = CORE_HALF_SPAN_BP, (n_valid_win == CORE_BONDS)
    dirty_win = (n_valid_win >= int(min_unmasked_bonds)) & (~full_win)
    if detrend_degree == 2:
        gls5 = PrefixSumMultiHoleGLS(footprint_bond_offsets(), (float(omega) / (2.0 * math.pi),), taper="dpss", nw=1.0)
        p0_arr, v_ref_arr, vm0, _ = gls5.build_projectors(())
        p0, v0_full = p0_arr[0], (float(v_ref_arr[0]) if bool(vm0[0]) else float("nan"))
    elif detrend_degree == 0:
        gls3 = PrefixSum3x3TrigGLS(omega=omega, nw=1.0)
        p0, v0_full = gls3.p0_unmasked, gls3.v0_unmasked
    else:
        raise ValueError(f"detrend_degree must be 0 or 2, got {detrend_degree!r}")

    if bool(np.any(full_win)) and math.isfinite(v0_full):
        re_c, im_c = oaconvolve(sig_zeroed, p0.real[::-1], mode="valid"), oaconvolve(sig_zeroed, p0.imag[::-1], mode="valid")
        fc = np.flatnonzero(full_win) + hs
        re_out[fc], im_out[fc], ok_out[fc] = re_c[full_win], im_c[full_win], True
        if need_v_gain: vg_out[fc] = v0_full

    dirty_idx = np.flatnonzero(dirty_win)
    if dirty_idx.size > 0:
        sig_views, vm_views = sliding_window_view(sig_zeroed, CORE_BONDS), sliding_window_view(bond_valid, CORE_BONDS)
        if detrend_degree == 2:
            min_vf = float(min_unmasked_bonds) / float(CORE_BONDS)
            groups: dict[tuple[tuple[int, int], ...], list[int]] = {}
            for wi in dirty_idx.tolist():
                groups.setdefault(tuple(mask_to_hole_runs(vm_views[wi])), []).append(wi)
            for h_pat, w_list in groups.items():
                ia = np.asarray(w_list, dtype=np.intp)
                res = gls5.solve_batch(sig_views[ia], h_pat, min_steps=int(min_unmasked_bonds), min_valid_frac=min_vf)
                if bool(res.valid_mask[0]):
                    c_idx = ia + hs
                    re_out[c_idx], im_out[c_idx], ok_out[c_idx] = res.z[:, 0].real, res.z[:, 0].imag, True
                    if need_v_gain: vg_out[c_idx] = float(res.v_gain[0])
        else:
            for b0 in range(0, dirty_idx.size, _DIRTY_BATCH_SIZE):
                ia = dirty_idx[b0 : b0 + _DIRTY_BATCH_SIZE]
                inv_vm = (~vm_views[ia]).astype(np.float64)
                g_vecs = gls3.G_full[None, :] - (inv_vm @ gls3.gram_rows)
                m_vecs = (gls3.M_full[None, :] - (inv_vm @ gls3.meat_rows)) if need_v_gain else None
                inv_m, vg_b, ok_b = gls3._invert_vec6_batch(g_vecs, m_vecs, is_nyquist=gls3.is_nyquist, nyquist_use_sin=gls3.nyquist_use_sin)
                if bool(np.any(ok_b)):
                    beta = np.einsum("bij,bj->bi", inv_m[ok_b], sig_views[ia][ok_b] @ gls3.rhs_basis)
                    c_idx = ia[ok_b] + hs
                    re_out[c_idx], im_out[c_idx], ok_out[c_idx] = beta[:, 1], -beta[:, 2], True
                    if need_v_gain: vg_out[c_idx] = vg_b[ok_b]
    return re_out, im_out, ok_out, vg_out


def project_sequence_field(
    seq: str | bytes | np.ndarray, hard_mask: np.ndarray | Sequence[bool] | None = None,
    omega: float = OMEGA_10P3, min_unmasked_bonds: int = 96, compute_sentinels: bool = False, *,
    detrend_degree: int = 0, input_meta: Mapping[str, Any] | None = None,
) -> ChromFieldTrack:
    """Project canonical-strand sequence into a ``ChromFieldTrack`` without annotations."""
    assert_annotation_free_inputs(input_meta)
    min_b = int(min_unmasked_bonds)
    if min_b < 15 or min_b > CORE_BONDS:
        raise ValueError(f"min_unmasked_bonds must lie in [15, {CORE_BONDS}], got {min_unmasked_bonds!r}")
    enc = encode_dna_sequence(seq)
    n = int(enc.size)
    hm_base, hm_bond = _parse_hard_mask(hard_mask, n)
    base_invalid = (enc >= 4) | hm_base
    if n < CORE_FOOTPRINT_BP:
        z_f, z_u = np.zeros(n, dtype=np.float64), np.zeros(n, dtype=np.uint8)
        s_opt = (lambda: z_f.copy()) if compute_sentinels else (lambda: None)
        return ChromFieldTrack(z_f, z_f.copy(), np.zeros(n, dtype=bool), z_u, z_u.copy(), z_u.copy(), z_u.copy(), z_u.copy(), z_u.copy(), z_u.copy(), s_opt(), s_opt(), s_opt(), s_opt(), s_opt())

    bond_valid = (~(base_invalid[:-1] | base_invalid[1:])) & (~hm_bond)
    dinuc = np.where(bond_valid, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)
    sig_zeroed, hs = WW_SS_LUT[dinuc], CORE_HALF_SPAN_BP
    cs_vb = np.concatenate(([0], np.cumsum(bond_valid, dtype=np.int32)))
    n_vb_win = cs_vb[CORE_BONDS:] - cs_vb[:-CORE_BONDS]
    n_valid_bonds = np.zeros(n, dtype=np.uint8)
    n_valid_bonds[hs : n - hs] = n_vb_win.astype(np.uint8)

    re_z, im_z, valid_center, vg_f0 = _solve_single_freq_hybrid(
        sig_zeroed, bond_valid, n_vb_win, float(omega), min_unmasked_bonds=min_b, detrend_degree=detrend_degree, need_v_gain=bool(compute_sentinels),
    )
    cs_gc = np.concatenate(([0], np.cumsum(((enc == 1) | (enc == 2)) & (~base_invalid), dtype=np.int32)))
    cs_at = np.concatenate(([0], np.cumsum(((enc == 0) | (enc == 3)) & (~base_invalid), dtype=np.int32)))
    cs_cpg = np.concatenate(([0], np.cumsum(dinuc == 6, dtype=np.int32)))
    gc_count, at_count, cpg_count = np.zeros(n, dtype=np.uint8), np.zeros(n, dtype=np.uint8), np.zeros(n, dtype=np.uint8)
    gc_count[hs : n - hs] = (cs_gc[CORE_FOOTPRINT_BP:] - cs_gc[:-CORE_FOOTPRINT_BP]).astype(np.uint8)
    at_count[hs : n - hs] = (cs_at[CORE_FOOTPRINT_BP:] - cs_at[:-CORE_FOOTPRINT_BP]).astype(np.uint8)
    cpg_count[hs : n - hs] = (cs_cpg[CORE_BONDS:] - cs_cpg[:-CORE_BONDS]).astype(np.uint8)
    poly_a, poly_t = _max_homopolymer_147((enc == 0) & (~base_invalid)), _max_homopolymer_147((enc == 3) & (~base_invalid))
    distinct_3mer = _distinct_3mer_147(enc, base_invalid)

    km8_arr = p3_arr = p2_arr = p6_arr = p9_arr = None
    if compute_sentinels:
        u_bonds = footprint_bond_offsets()
        p_rows = [PrefixSum3x3TrigGLS(u_bonds, float(omega)).p0_unmasked] + [PrefixSum3x3TrigGLS(u_bonds, 2.0 * math.pi * fsb).p0_unmasked for fsb in KM8_SIDEBANDS]
        km_w = solve_km_sideband_weights(np.vstack(p_rows), u_bonds, KM8_SIDEBANDS, f0=float(omega) / (2.0 * math.pi))
        p0_norm = np.where(valid_center & (vg_f0 > 0.0), (re_z * re_z + im_z * im_z) / vg_f0, np.nan)
        psb_norm = np.full((n, len(KM8_SIDEBANDS)), np.nan, dtype=np.float64)
        for si, fsb in enumerate(KM8_SIDEBANDS):
            rs, is_, oks, vgs = _solve_single_freq_hybrid(sig_zeroed, bond_valid, n_vb_win, 2.0 * math.pi * float(fsb), min_unmasked_bonds=min_b, detrend_degree=detrend_degree, need_v_gain=True)
            psb_norm[:, si] = np.where(oks & (vgs > 0.0), (rs * rs + is_ * is_) / vgs, np.nan)
        km_res = compute_km_incoh_contrast(p0_norm, psb_norm, km_w)
        km8_arr = np.where(valid_center & np.isfinite(km_res.km_log_ratio), km_res.km_log_ratio, 0.0)
        sent = []
        for f_sent in CODING_SENTINEL_FREQS:
            rs, is_, oks, vgs = _solve_single_freq_hybrid(sig_zeroed, bond_valid, n_vb_win, 2.0 * math.pi * float(f_sent), min_unmasked_bonds=min_b, detrend_degree=detrend_degree, need_v_gain=True)
            sent.append(np.where(oks & (vgs > 0.0), (rs * rs + is_ * is_) / vgs, 0.0))
        p2_arr, p3_arr, p6_arr, p9_arr = sent[0], sent[1], sent[2], sent[3]

    return ChromFieldTrack(re_z, im_z, valid_center, n_valid_bonds, gc_count, at_count, cpg_count, poly_a, poly_t, distinct_3mer, km8_arr, p3_arr, p2_arr, p6_arr, p9_arr)


def extract_12term_baseline_features(field: ChromFieldTrack, indices: np.ndarray | Sequence[int]) -> np.ndarray:
    """Extract 12 RC-even ``Model B`` baseline features ``(len(indices), 12)`` in ``float64``."""
    idx = np.asarray(indices, dtype=np.int64)
    if idx.ndim != 1:
        raise ValueError(f"indices must be 1D integer array, got shape {idx.shape}")
    n = field.length
    if idx.size == 0:
        return np.empty((0, 12), dtype=np.float64)
    if np.any(idx < 0) or np.any(idx >= n):
        raise IndexError(f"indices out of bounds for ChromFieldTrack of length {n}")
    gc_cnt, at_cnt = field.gc_count_147[idx].astype(np.float64), field.at_count_147[idx].astype(np.float64)
    gc1 = gc_cnt / np.maximum(gc_cnt + at_cnt, 1.0)
    cpg1 = field.cpg_count_146[idx].astype(np.float64) / np.maximum(field.n_valid_bonds[idx].astype(np.float64), 1.0)
    k3_1 = field.distinct_3mer_147[idx].astype(np.float64) / 64.0
    pat1 = np.maximum(field.poly_a_max_147[idx], field.poly_t_max_147[idx]).astype(np.float64) / 147.0
    hs = CORE_HALF_SPAN_BP
    if n >= CORE_FOOTPRINT_BP:
        lo_i, hi_i = np.clip(idx - hs, hs, n - hs - 1), np.clip(idx + hs, hs, n - hs - 1)
        den_lo = np.maximum((field.gc_count_147[lo_i] + field.at_count_147[lo_i]).astype(np.float64), 1.0)
        den_hi = np.maximum((field.gc_count_147[hi_i] + field.at_count_147[hi_i]).astype(np.float64), 1.0)
        gc_lo = np.where(field.valid_center[lo_i], field.gc_count_147[lo_i].astype(np.float64) / den_lo, gc1)
        gc_hi = np.where(field.valid_center[hi_i], field.gc_count_147[hi_i].astype(np.float64) / den_hi, gc1)
        d_gc, dd_gc = np.abs(gc_hi - gc_lo), gc_hi - 2.0 * gc1 + gc_lo
    else:
        d_gc, dd_gc = np.zeros_like(gc1), np.zeros_like(gc1)
    f_valid = field.n_valid_bonds[idx].astype(np.float64) / float(CORE_BONDS)
    mat = np.column_stack((gc1, gc1 * gc1, gc1 ** 3, cpg1, cpg1 * cpg1, k3_1, k3_1 * k3_1, pat1, pat1 * pat1, d_gc, dd_gc, f_valid))
    mat[~field.valid_center[idx]] = 0.0
    return mat


def iter_halo_chunks(seq_len: int, chunk_bp: int = 1_048_576, halo_bp: int = 256) -> Iterator[tuple[int, int, int, int]]:
    """Yield ``(core_start, core_end, ext_start, ext_end)`` with ``halo_bp >= 146``."""
    n, cb, hb = int(seq_len), int(chunk_bp), int(halo_bp)
    if n < 0 or cb < 1 or hb < CORE_BONDS:
        raise ValueError(f"Invalid seq_len={seq_len}, chunk_bp={chunk_bp}, or halo_bp={halo_bp} (<{CORE_BONDS})")
    for c_start in range(0, n, cb):
        c_end = min(n, c_start + cb)
        yield (c_start, c_end, max(0, c_start - hb), min(n, c_end + hb))


def project_sequence_field_chunked(
    seq: str | bytes | np.ndarray, hard_mask: np.ndarray | Sequence[bool] | None = None, *,
    chunk_bp: int = 1_048_576, halo_bp: int = 256, omega: float = OMEGA_10P3,
    min_unmasked_bonds: int = 96, compute_sentinels: bool = False, detrend_degree: int = 0,
    input_meta: Mapping[str, Any] | None = None,
) -> ChromFieldTrack:
    """Project a full chromosome in ``halo_bp``-padded chunks matching monolithic scan to ``< 1e-14``."""
    assert_annotation_free_inputs(input_meta)
    enc = encode_dna_sequence(seq)
    n = int(enc.size)
    hm_base, hm_bond = _parse_hard_mask(hard_mask, n)
    use_bond_mask = (hard_mask is not None) and (np.asarray(hard_mask).size == n - 1) and (n >= 2)
    re_z, im_z, valid_c = np.zeros(n, dtype=np.float64), np.zeros(n, dtype=np.float64), np.zeros(n, dtype=bool)
    n_vb, gc_c, at_c, cpg_c, pa_c, pt_c, d3_c = (np.zeros(n, dtype=np.uint8) for _ in range(7))
    s_bufs = [np.zeros(n, dtype=np.float64) if compute_sentinels else None for _ in range(5)]
    for c0, c1, e0, e1 in iter_halo_chunks(n, chunk_bp=chunk_bp, halo_bp=halo_bp):
        sub_hm = None if hard_mask is None else (hm_bond[e0 : max(e0, e1 - 1)] if use_bond_mask else hm_base[e0:e1])
        sub = project_sequence_field(enc[e0:e1], hard_mask=sub_hm, omega=omega, min_unmasked_bonds=min_unmasked_bonds, compute_sentinels=compute_sentinels, detrend_degree=detrend_degree)
        sl = slice(c0 - e0, c1 - e0)
        re_z[c0:c1], im_z[c0:c1], valid_c[c0:c1] = sub.re_z[sl], sub.im_z[sl], sub.valid_center[sl]
        n_vb[c0:c1], gc_c[c0:c1], at_c[c0:c1] = sub.n_valid_bonds[sl], sub.gc_count_147[sl], sub.at_count_147[sl]
        cpg_c[c0:c1], pa_c[c0:c1], pt_c[c0:c1], d3_c[c0:c1] = sub.cpg_count_146[sl], sub.poly_a_max_147[sl], sub.poly_t_max_147[sl], sub.distinct_3mer_147[sl]
        if compute_sentinels:
            for dst, src in zip(s_bufs, (sub.km8_power_10p3, sub.p_3bp, sub.p_2bp, sub.p_6bp, sub.p_9bp)):
                dst[c0:c1] = src[sl]  # type: ignore[index]
    return ChromFieldTrack(re_z, im_z, valid_c, n_vb, gc_c, at_c, cpg_c, pa_c, pt_c, d3_c, s_bufs[0], s_bufs[1], s_bufs[2], s_bufs[3], s_bufs[4])


def save_field_track_npz(
    path: str | Path, track: ChromFieldTrack, *, manifest: FieldManifest | None = None, float32_quadratures: bool = False,
) -> Path:
    """Save a ``ChromFieldTrack`` (and optional verified ``FieldManifest``) to compressed ``.npz``."""
    out_path = check_path_allowed(path)
    out_path = out_path.with_suffix(".npz") if out_path.suffix != ".npz" else out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    q_dt = np.float32 if float32_quadratures else np.float64
    payload: dict[str, Any] = {
        "re_z": track.re_z.astype(q_dt, copy=False), "im_z": track.im_z.astype(q_dt, copy=False),
        "valid_center": track.valid_center, "n_valid_bonds": track.n_valid_bonds,
        "gc_count_147": track.gc_count_147, "at_count_147": track.at_count_147, "cpg_count_146": track.cpg_count_146,
        "poly_a_max_147": track.poly_a_max_147, "poly_t_max_147": track.poly_t_max_147, "distinct_3mer_147": track.distinct_3mer_147,
    }
    for name in ("km8_power_10p3", "p_3bp", "p_2bp", "p_6bp", "p_9bp"):
        arr = getattr(track, name)
        if arr is not None: payload[name] = arr.astype(q_dt, copy=False)
    if manifest is not None: payload["manifest_json"] = np.array(manifest.to_json(), dtype=np.str_)
    np.savez_compressed(out_path, **payload)
    return out_path


def load_field_track_npz(path: str | Path) -> tuple[ChromFieldTrack, FieldManifest | None]:
    """Load a ``ChromFieldTrack`` (and optional SHA256-verified ``FieldManifest``) from ``.npz``."""
    in_path = check_path_allowed(path)
    with np.load(in_path, allow_pickle=False) as arc:
        keys = set(arc.files)
        mf = FieldManifest.from_json(str(arc["manifest_json"].item())) if "manifest_json" in keys else None
        opt = lambda k: (arc[k].astype(np.float64) if k in keys else None)
        tr = ChromFieldTrack(
            arc["re_z"].astype(np.float64), arc["im_z"].astype(np.float64), arc["valid_center"].astype(bool),
            arc["n_valid_bonds"].astype(np.uint8), arc["gc_count_147"].astype(np.uint8), arc["at_count_147"].astype(np.uint8),
            arc["cpg_count_146"].astype(np.uint8), arc["poly_a_max_147"].astype(np.uint8), arc["poly_t_max_147"].astype(np.uint8),
            arc["distinct_3mer_147"].astype(np.uint8), opt("km8_power_10p3"), opt("p_3bp"), opt("p_2bp"), opt("p_6bp"), opt("p_9bp"),
        )
    return tr, mf
