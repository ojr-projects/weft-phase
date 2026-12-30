"""Exact O(15H) prefix-sum multi-hole / asymmetric masked GLS & STFT projector.

A1 DSP and arbitrary multi-hole masking foundation for ``pos_lab`` (``core_04`` §4.2,
``core_01`` §2.2, ``core_08`` Synergies S2/S6, ``core_method_synthesis.md`` §2A/§2C.3).
Zero bare ``assert`` statements so ``python3 -O`` runs cleanly.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.signal.windows import dpss

F0_TARGET: float = 1.0 / 10.3

BASE_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _c, _v in (
    (ord("A"), 0), (ord("a"), 0), (ord("C"), 1), (ord("c"), 1),
    (ord("G"), 2), (ord("g"), 2), (ord("T"), 3), (ord("t"), 3),
):
    BASE_LUT[_c] = _v

COMPLEMENT_LUT: np.ndarray = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
CODE_TO_CHAR: np.ndarray = np.frombuffer(b"ACGTN", dtype=np.uint8)
RC_DINUC_PERM: np.ndarray = np.array(
    [(3 - (d % 4)) * 4 + (3 - (d // 4)) for d in range(16)], dtype=np.int64
)

WW_SS_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
WW_SS_LUT[[0, 3, 12, 15]], WW_SS_LUT[[5, 6, 9, 10]] = 1.0, -1.0
TA_AT_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
TA_AT_LUT[12], TA_AT_LUT[3] = 1.0, -1.0
YR_RY_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
YR_RY_LUT[[4, 6, 12, 14]], YR_RY_LUT[[1, 3, 9, 11]] = 1.0, -1.0
STEP_CHANNEL_LUTS: dict[str, np.ndarray] = {"WW-SS": WW_SS_LUT, "TA-AT": TA_AT_LUT, "YR-RY": YR_RY_LUT}

_TRI5_R: np.ndarray = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 3, 3, 4], dtype=np.intp)
_TRI5_C: np.ndarray = np.array([0, 1, 2, 3, 4, 1, 2, 3, 4, 2, 3, 4, 3, 4, 4], dtype=np.intp)


@dataclass(frozen=True)
class GLSWindowResult:
    """Result of exact O(15H) multi-hole prefix-sum GLS across one window and F freqs."""

    z: np.ndarray
    v_gain: np.ndarray
    valid_frac: float
    m_keep: int
    cond_g2: np.ndarray
    valid_mask: np.ndarray


@dataclass(frozen=True)
class StftProfileResult:
    """Multi-hole STFT rotational & optional compositional profile across offset grid."""

    offsets: np.ndarray
    freqs: np.ndarray
    z_mean: np.ndarray
    p_coh: np.ndarray
    p_coh_debiased: np.ndarray
    p_incoh_raw: np.ndarray
    p_incoh_norm: np.ndarray
    v_gain: np.ndarray
    v_ref: np.ndarray
    unbiased_scale: np.ndarray
    valid_frac: np.ndarray
    valid_mask: np.ndarray
    m_keep: np.ndarray
    cond_g2: np.ndarray
    n_events: int
    z_per_event: np.ndarray | None = None
    p_per_event_norm: np.ndarray | None = None
    gc_profile: np.ndarray | None = None
    poly_at_profile: np.ndarray | None = None
    valid_per_event: np.ndarray | None = None
    valid_event_counts: np.ndarray | None = None
    gc_per_event: np.ndarray | None = None
    poly_at_per_event: np.ndarray | None = None


def base_coordinates(half_win: int = 250, is_half: bool = False) -> np.ndarray:
    """Signed base coords: ``2*hw+1`` (integer) or ``2*hw+2`` (half-integer)."""
    hw = int(half_win)
    if hw < 4:
        raise ValueError(f"half_win must be >= 4, got {hw}")
    return np.arange(-hw - 0.5, hw + 1.5, 1.0) if is_half else np.arange(-hw, hw + 1, 1.0)


def step_coordinates(half_win: int = 250, is_half: bool = False) -> np.ndarray:
    """Signed dinucleotide step midpoints relative to anchor midpoint."""
    b = base_coordinates(half_win=half_win, is_half=is_half)
    return 0.5 * (b[:-1] + b[1:])


def encode_sequence(seq: str | bytes | np.ndarray) -> np.ndarray:
    """Encode 1D DNA sequence into uint8 ``{0:A, 1:C, 2:G, 3:T, 4:other}``."""
    if isinstance(seq, np.ndarray):
        if seq.ndim != 1 or seq.dtype != np.uint8:
            raise ValueError(f"Expected 1D uint8 array, got shape={seq.shape}, dtype={seq.dtype}")
        return np.minimum(seq, np.uint8(4))
    raw = np.frombuffer(seq.encode("ascii", errors="replace") if isinstance(seq, str) else seq, dtype=np.uint8)
    return BASE_LUT[raw]


def encode_sequences(seqs: Sequence[str] | np.ndarray) -> np.ndarray:
    """Encode equal-length DNA sequences into a 2D uint8 array ``(N, L_base)``."""
    if isinstance(seqs, np.ndarray):
        if seqs.ndim == 1:
            return encode_sequence(seqs)[None, :]
        if seqs.ndim == 2 and seqs.dtype == np.uint8:
            return np.minimum(seqs, np.uint8(4))
        raise ValueError(f"Expected 1D/2D uint8 array, got shape={seqs.shape}, dtype={seqs.dtype}")
    if len(seqs) == 0:
        return np.empty((0, 0), dtype=np.uint8)
    L = len(seqs[0])
    for idx, s in enumerate(seqs):
        if len(s) != L:
            raise ValueError(f"Sequence {idx} length {len(s)} != expected {L}")
    return BASE_LUT[np.frombuffer("".join(seqs).encode("ascii", errors="replace"), dtype=np.uint8).reshape(len(seqs), L)]


def reverse_complement_encoded(enc: np.ndarray) -> np.ndarray:
    """Reverse-complement 1D ``(L,)`` or 2D ``(N, L)`` uint8 encoded sequences."""
    return COMPLEMENT_LUT[np.minimum(np.asarray(enc, dtype=np.uint8)[..., ::-1], np.uint8(4))]


def reverse_complement_sequence(seq: str) -> str:
    """Reverse-complement an ASCII DNA string."""
    return CODE_TO_CHAR[reverse_complement_encoded(encode_sequence(seq))].tobytes().decode("ascii")


def symmetrize_rc_weights(w12: Sequence[complex] | np.ndarray) -> np.ndarray:
    """Project 16-dinucleotide weights onto exact RC-conjugacy ``w = R conj(w)``."""
    w = np.asarray(w12, dtype=np.complex128)
    if w.shape != (16,) or not np.all(np.isfinite(w)):
        raise ValueError(f"w12 must be finite shape (16,), got shape={w.shape}")
    return 0.5 * (w + np.conj(w[RC_DINUC_PERM]))


def holes_to_base_mask(b_coords: np.ndarray, holes: Sequence[tuple[float, float]] | None) -> np.ndarray:
    """Boolean base mask (True = masked) for half-open intervals ``[(s_h, e_h), ...]``."""
    b = np.asarray(b_coords, dtype=np.float64)
    masked = np.zeros(b.size, dtype=bool)
    for hole in holes or ():
        if len(hole) != 2:
            raise ValueError(f"Each hole must be a (start, end) pair, got {hole!r}")
        s, e = float(hole[0]), float(hole[1])
        if e > s:
            masked |= (b >= s) & (b < e)
    return masked


def holes_to_step_mask(
    b_coords: np.ndarray, holes: Sequence[tuple[float, float]] | None, enc: np.ndarray | None = None,
) -> np.ndarray:
    """Boolean valid-step mask (True = kept) dropping any step touching a masked/N base."""
    bm = holes_to_base_mask(b_coords, holes)
    if enc is None:
        return ~(bm[:-1] | bm[1:])
    arr = np.asarray(enc, dtype=np.uint8)
    if arr.ndim == 1:
        if arr.size != bm.size:
            raise ValueError(f"enc length {arr.size} != base coords {bm.size}")
        bm = bm | (arr >= 4)
        return ~(bm[:-1] | bm[1:])
    if arr.ndim == 2 and arr.shape[1] == bm.size:
        bm2 = bm[None, :] | (arr >= 4)
        return ~(bm2[:, :-1] | bm2[:, 1:])
    raise ValueError(f"Incompatible enc shape {arr.shape} for base coords len {bm.size}")


def mask_to_hole_runs(valid_mask: np.ndarray) -> list[tuple[int, int]]:
    """Extract sorted disjoint half-open excluded index runs ``[(a_h, b_h), ...]``."""
    vm = np.asarray(valid_mask, dtype=bool)
    if vm.ndim != 1:
        raise ValueError(f"valid_mask must be 1D, got shape {vm.shape}")
    if vm.size == 0 or bool(np.all(vm)):
        return []
    diff = np.diff(np.concatenate(([0], (~vm).astype(np.int8), [0])))
    return [(int(a), int(b)) for a, b in zip(np.flatnonzero(diff == 1), np.flatnonzero(diff == -1))]


def encode_dinuc_signal(
    seqs: str | Sequence[str] | np.ndarray, *, channel: str = "WW-SS",
    w12: Sequence[complex] | np.ndarray | None = None, conjugate_weights: bool = True,
    is_half: bool = False, holes: Sequence[tuple[float, float]] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Encode DNA sequence(s) to dinucleotide step signal and valid-step mask."""
    single = isinstance(seqs, str) or (isinstance(seqs, np.ndarray) and seqs.ndim == 1)
    enc = encode_sequence(seqs)[None, :] if single else encode_sequences(seqs)
    if enc.shape[0] == 0:
        raise ValueError("Cannot encode empty sequence batch")
    L = enc.shape[1]
    if is_half:
        if L % 2 != 0 or L < 10:
            raise ValueError(f"is_half=True requires even L_base >= 10, got {L}")
        hw = (L - 2) // 2
    else:
        if L % 2 != 1 or L < 9:
            raise ValueError(f"is_half=False requires odd L_base >= 9, got {L}")
        hw = (L - 1) // 2
    vm = holes_to_step_mask(base_coordinates(hw, is_half), holes, enc=enc)
    dinuc = np.where(vm, enc[:, :-1].astype(np.int16) * 4 + enc[:, 1:].astype(np.int16), 16)
    if w12 is not None:
        w = np.asarray(w12, dtype=np.complex128)
        if w.shape != (16,) or not np.all(np.isfinite(w)):
            raise ValueError(f"w12 must be finite shape (16,), got shape={w.shape}")
        lut = np.zeros(17, dtype=np.complex128)
        lut[:16] = np.conj(w) if conjugate_weights else w
        sig = lut[dinuc]
    else:
        if channel not in STEP_CHANNEL_LUTS:
            raise ValueError(f"Unknown channel {channel!r}; expected {tuple(STEP_CHANNEL_LUTS)}")
        sig = STEP_CHANNEL_LUTS[channel][dinuc]
    return (sig[0], vm[0]) if single else (sig, vm)


@lru_cache(maxsize=64)
def _taper_cached(length: int, taper: str, nw: float) -> tuple[float, ...]:
    n = int(length)
    if n < 2:
        raise ValueError(f"Taper length must be >= 2, got {n}")
    if taper == "hann":
        u = (np.arange(n, dtype=np.float64) - 0.5 * (n - 1)) / (0.5 * (n + 1))
        w = 0.5 * (1.0 + np.cos(np.pi * u))
    elif taper == "dpss":
        if nw <= 0.0 or not math.isfinite(nw):
            raise ValueError(f"DPSS nw must be finite > 0, got {nw}")
        w = np.asarray(dpss(n, nw, Kmax=1)[0], dtype=np.float64)
        w = -w if float(np.sum(w)) < 0.0 else w
        w = 0.5 * (w + w[::-1])
    elif taper == "boxcar":
        w = np.ones(n, dtype=np.float64)
    else:
        raise ValueError(f"Unknown taper {taper!r}; expected 'hann', 'dpss', or 'boxcar'")
    if not np.all(w > 0.0):
        raise ValueError(f"Non-positive taper weights for taper={taper!r}, length={n}, nw={nw}")
    return tuple((w / float(np.sum(w))).tolist())


def window_taper(length: int, taper: str = "hann", nw: float = 1.0) -> np.ndarray:
    """Strictly positive symmetric window weights summing to 1.0."""
    return np.asarray(_taper_cached(int(length), str(taper), float(nw)), dtype=np.float64)


def _unpack_sym5(vec15: np.ndarray) -> np.ndarray:
    mat = np.empty((5, 5), dtype=np.float64)
    mat[_TRI5_R, _TRI5_C] = vec15
    mat[_TRI5_C, _TRI5_R] = vec15
    return mat


def _sym2_cond(g00: float, g01: float, g11: float) -> float:
    tr, disc = g00 + g11, math.hypot(g00 - g11, 2.0 * g01)
    lmin, lmax = 0.5 * (tr - disc), 0.5 * (tr + disc)
    return float(lmax / lmin) if (lmin > 1e-15 and math.isfinite(lmax)) else float("inf")


class PrefixSumMultiHoleGLS:
    """Exact O(15H) prefix-sum multi-hole GLS solver for ``[1, u, u^2, cos, sin]``."""

    def __init__(
        self, t_coords: np.ndarray, freqs: Sequence[float] | np.ndarray, *,
        taper: str = "hann", nw: float = 1.0, weights: np.ndarray | None = None,
    ) -> None:
        self.t_coords = np.asarray(t_coords, dtype=np.float64)
        if self.t_coords.ndim != 1 or self.t_coords.size < 8:
            raise ValueError(f"t_coords must be 1D with length >= 8, got {self.t_coords.shape}")
        self.freqs = np.atleast_1d(np.asarray(freqs, dtype=np.float64))
        if (
            self.freqs.ndim != 1 or self.freqs.size == 0 or not np.all(np.isfinite(self.freqs))
            or np.any(self.freqs <= 0.0) or np.any(self.freqs > 0.5 + 1e-12)
        ):
            raise ValueError("freqs must be non-empty 1D finite values in (0, 0.5] bp^-1")
        self.W, self.F = int(self.t_coords.size), int(self.freqs.size)
        self.t_center = 0.5 * float(self.t_coords[0] + self.t_coords[-1])
        self.half_scale = max(float(np.max(np.abs(self.t_coords - self.t_center))), 1.0)
        self.u = (self.t_coords - self.t_center) / self.half_scale
        if weights is None:
            self.w = window_taper(self.W, taper=taper, nw=nw)
        else:
            w_arr = np.asarray(weights, dtype=np.float64)
            if w_arr.shape != (self.W,) or not np.all(np.isfinite(w_arr)) or np.any(w_arr <= 0.0):
                raise ValueError("weights must be finite strictly positive with shape (W,)")
            self.w = w_arr / float(np.sum(w_arr))
        self.w_total = float(np.sum(self.w))
        self.prefix_w = np.concatenate(([0.0], np.cumsum(self.w)))
        self.cos_mat = np.cos(2.0 * np.pi * self.freqs[:, None] * self.t_coords[None, :])
        self.sin_mat = np.sin(2.0 * np.pi * self.freqs[:, None] * self.t_coords[None, :])
        self.is_nyquist = np.abs(self.freqs - 0.5) < 1e-9
        self.nyquist_use_sin = np.array(
            [bool(self.is_nyquist[fi] and np.sum(self.sin_mat[fi] ** 2) > np.sum(self.cos_mat[fi] ** 2))
             for fi in range(self.F)], dtype=bool
        )
        self.w_poly = np.vstack([self.w, self.w * self.u, self.w * (self.u ** 2)])
        self.w_cos, self.w_sin = self.cos_mat * self.w[None, :], self.sin_mat * self.w[None, :]
        self.prefix_A = np.zeros((self.F, self.W + 1, 15), dtype=np.float64)
        self.prefix_M = np.zeros((self.F, self.W + 1, 15), dtype=np.float64)
        ones, u2, w2 = np.ones(self.W), self.u * self.u, self.w * self.w
        for fi in range(self.F):
            phi = np.vstack([ones, self.u, u2, self.cos_mat[fi], self.sin_mat[fi]])
            prod = phi[_TRI5_R, :] * phi[_TRI5_C, :]
            np.cumsum((prod * self.w[None, :]).T, axis=0, out=self.prefix_A[fi, 1:, :])
            np.cumsum((prod * w2[None, :]).T, axis=0, out=self.prefix_M[fi, 1:, :])
        self.A_full, self.M_full = self.prefix_A[:, self.W, :].copy(), self.prefix_M[:, self.W, :].copy()

    def _masked_gram_o15h(self, step_holes: Sequence[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray, float, int]:
        A_u, M_u, w_keep, m_excl = self.A_full.copy(), self.M_full.copy(), self.w_total, 0
        clipped = sorted((max(0, min(self.W, int(a))), max(0, min(self.W, int(b)))) for a, b in step_holes)
        merged: list[tuple[int, int]] = []
        for lo, hi in clipped:
            if hi > lo:
                if merged and lo <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
                else:
                    merged.append((lo, hi))
        for lo, hi in merged:
            A_u -= self.prefix_A[:, hi, :] - self.prefix_A[:, lo, :]
            M_u -= self.prefix_M[:, hi, :] - self.prefix_M[:, lo, :]
            w_keep -= float(self.prefix_w[hi] - self.prefix_w[lo])
            m_excl += hi - lo
        return A_u, M_u, max(w_keep, 0.0), self.W - m_excl

    def _factor_masked_geometry(
        self, step_holes: Sequence[tuple[int, int]], *,
        min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
    ) -> tuple[list[np.ndarray | None], np.ndarray, np.ndarray, np.ndarray, float, int]:
        A_u, M_u, w_keep, m_keep = self._masked_gram_o15h(step_holes)
        vf = w_keep / self.w_total if self.w_total > 0.0 else 0.0
        invs: list[np.ndarray | None] = [None] * self.F
        vg, cg = np.full(self.F, np.nan), np.full(self.F, np.inf)
        vm = np.zeros(self.F, dtype=bool)
        if m_keep < int(min_steps) or vf < float(min_valid_frac):
            return invs, vg, cg, vm, vf, m_keep
        for fi in range(self.F):
            A, M = _unpack_sym5(A_u[fi]), _unpack_sym5(M_u[fi])
            try:
                if self.is_nyquist[fi]:
                    idx = np.array([0, 1, 2, 4 if self.nyquist_use_sin[fi] else 3], dtype=np.intp)
                    A4, M4 = A[np.ix_(idx, idx)], M[np.ix_(idx, idx)]
                    if float(np.linalg.cond(A4[:3, :3])) > 1e10:
                        continue
                    if float(A4[3, 3] - np.dot(A4[:3, 3], np.linalg.solve(A4[:3, :3], A4[:3, 3]))) <= 1e-12:
                        continue
                    inv4 = np.linalg.inv(A4)
                    vv = float(inv4[3, :] @ M4 @ inv4[3, :])
                    cg[fi] = 1.0
                    if np.isfinite(vv) and vv > 0.0:
                        vg[fi], invs[fi], vm[fi] = vv, inv4, True
                else:
                    if float(np.linalg.cond(A[:3, :3])) > 1e10:
                        continue
                    G2 = A[3:, 3:] - A[:3, 3:].T @ np.linalg.solve(A[:3, :3], A[:3, 3:])
                    cg[fi] = _sym2_cond(float(G2[0, 0]), float(G2[0, 1]), float(G2[1, 1]))
                    if cg[fi] > float(max_cond_g2):
                        continue
                    inv5 = np.linalg.inv(A)
                    vv = float(inv5[3, :] @ M @ inv5[3, :] + inv5[4, :] @ M @ inv5[4, :])
                    if np.isfinite(vv) and vv > 0.0:
                        vg[fi], invs[fi], vm[fi] = vv, inv5, True
            except np.linalg.LinAlgError:
                continue
        return invs, vg, cg, vm, vf, m_keep

    def build_projectors(
        self, step_holes: Sequence[tuple[int, int]], *,
        min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Materialize exact ``(F, W)`` complex GLS projectors, V_0, valid_mask, cond_g2."""
        invs, vg, cg, vm, _, _ = self._factor_masked_geometry(
            step_holes, min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2
        )
        keep = np.ones(self.W, dtype=bool)
        for a, b in step_holes:
            lo, hi = max(0, min(self.W, int(a))), max(0, min(self.W, int(b)))
            if hi > lo:
                keep[lo:hi] = False
        P = np.zeros((self.F, self.W), dtype=np.complex128)
        for fi in range(self.F):
            inv_m = invs[fi]
            if not vm[fi] or inv_m is None:
                continue
            if self.is_nyquist[fi]:
                trig = self.w_sin[fi] if self.nyquist_use_sin[fi] else self.w_cos[fi]
                row = np.where(keep, inv_m[3, :] @ np.vstack([self.w_poly, trig[None, :]]), 0.0)
                P[fi] = (-1j * row) if self.nyquist_use_sin[fi] else row.astype(np.complex128)
            else:
                wp = np.vstack([self.w_poly, self.w_cos[fi][None, :], self.w_sin[fi][None, :]])
                P[fi] = np.where(keep, inv_m[3, :] @ wp, 0.0) - 1j * np.where(keep, inv_m[4, :] @ wp, 0.0)
        return P, vg, vm, cg

    def solve_batch(
        self, signals: np.ndarray, step_holes: Sequence[tuple[int, int]], *,
        min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
    ) -> GLSWindowResult:
        """Exact O(15H) multi-hole GLS projection on 1D ``(W,)`` or 2D ``(N, W)`` signals."""
        arr = np.asarray(signals)
        single = arr.ndim == 1
        sig2d = arr[None, :] if single else arr
        if sig2d.ndim != 2 or sig2d.shape[1] != self.W:
            raise ValueError(f"Expected signal width {self.W}, got shape {arr.shape}")
        invs, vg, cg, vm, vf, mk = self._factor_masked_geometry(
            step_holes, min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2
        )
        z_out = np.full((sig2d.shape[0], self.F), np.nan + 1j * np.nan, dtype=np.complex128)
        if bool(np.any(vm)):
            sig_m = sig2d.copy()
            for a, b in step_holes:
                lo, hi = max(0, min(self.W, int(a))), max(0, min(self.W, int(b)))
                if hi > lo:
                    sig_m[:, lo:hi] = 0.0
            b_poly, b_cos, b_sin = sig_m @ self.w_poly.T, sig_m @ self.w_cos.T, sig_m @ self.w_sin.T
            for fi in range(self.F):
                inv_m = invs[fi]
                if not vm[fi] or inv_m is None:
                    continue
                if self.is_nyquist[fi]:
                    bt = b_sin[:, fi] if self.nyquist_use_sin[fi] else b_cos[:, fi]
                    coeff = np.column_stack([b_poly, bt]) @ inv_m[3, :]
                    z_out[:, fi] = (-1j * coeff) if self.nyquist_use_sin[fi] else coeff
                else:
                    b5 = np.column_stack([b_poly, b_cos[:, fi], b_sin[:, fi]])
                    z_out[:, fi] = (b5 @ inv_m[3, :]) - 1j * (b5 @ inv_m[4, :])
        return GLSWindowResult(z=z_out[0] if single else z_out, v_gain=vg, valid_frac=vf, m_keep=mk, cond_g2=cg, valid_mask=vm)

    def solve_window(
        self, signal: np.ndarray, step_holes: Sequence[tuple[int, int]], *,
        min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
    ) -> GLSWindowResult:
        """Convenience wrapper for a single 1D signal window."""
        return self.solve_batch(signal, step_holes, min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2)


def dense_wls_reference(
    signal: np.ndarray, t_coords: np.ndarray, weights: np.ndarray,
    freqs: Sequence[float] | np.ndarray, valid_mask: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Brute-force dense WLS reference on ``[1, t, t^2, cos, sin]`` for parity tests."""
    sig, t, w = np.asarray(signal), np.asarray(t_coords, dtype=np.float64), np.asarray(weights, dtype=np.float64)
    f_arr, vm = np.atleast_1d(np.asarray(freqs, dtype=np.float64)), np.asarray(valid_mask, dtype=bool)
    t_m, sqw, y_m = t[vm], np.sqrt(w[vm]), sig[vm]
    tc = 0.5 * (t[0] + t[-1])
    u_m = (t_m - tc) / max(float(np.max(np.abs(t - tc))), 1.0)
    z_ref, v_ref = np.empty(f_arr.size, dtype=np.complex128), np.empty(f_arr.size, dtype=np.float64)
    for fi, f in enumerate(f_arr):
        c, s = np.cos(2.0 * np.pi * f * t_m), np.sin(2.0 * np.pi * f * t_m)
        if abs(f - 0.5) < 1e-9:
            use_sin = float(np.sum(s * s)) > float(np.sum(c * c))
            p_row = (np.linalg.pinv(np.column_stack([np.ones_like(u_m), u_m, u_m * u_m, s if use_sin else c]) * sqw[:, None]) * sqw[None, :])[3, :]
            coeff = np.dot(p_row, y_m)
            z_ref[fi], v_ref[fi] = ((-1j * coeff) if use_sin else coeff), float(np.sum(p_row * p_row))
        else:
            pinv_w = np.linalg.pinv(np.column_stack([np.ones_like(u_m), u_m, u_m * u_m, c, s]) * sqw[:, None]) * sqw[None, :]
            z_ref[fi] = np.dot(pinv_w[3, :], y_m) - 1j * np.dot(pinv_w[4, :], y_m)
            v_ref[fi] = float(np.sum(pinv_w[3, :] ** 2 + pinv_w[4, :] ** 2))
    return z_ref, v_ref


def _default_stft_offsets(half_win: int, stft_half_w: float, step_bp: int = 5) -> np.ndarray:
    max_off = (max(0, int(half_win - math.ceil(stft_half_w))) // step_bp) * step_bp
    return np.arange(-max_off, max_off + 1, step_bp, dtype=np.float64)


def _local_stft_tau(is_half: bool, stft_half_w: float) -> np.ndarray:
    hw = int(round(stft_half_w))
    return np.arange(-hw, hw + 1, 1.0) if is_half else np.arange(-hw + 0.5, hw, 1.0)


def _clip_holes_to_window(
    step_holes: Sequence[tuple[int, int]], start_idx: int, win_len: int, l_step: int,
) -> list[tuple[int, int]]:
    local: list[tuple[int, int]] = []
    if start_idx < 0:
        local.append((0, min(win_len, -start_idx)))
    if start_idx + win_len > l_step and l_step - start_idx < win_len:
        local.append((max(0, l_step - start_idx), win_len))
    for a, b in step_holes:
        lo, hi = max(0, a - start_idx), min(win_len, b - start_idx)
        if hi > lo:
            local.append((lo, hi))
    if len(local) <= 1:
        return local
    local.sort()
    merged: list[tuple[int, int]] = [local[0]]
    for lo, hi in local[1:]:
        if lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return merged


def _composition_per_event(
    enc: np.ndarray, *, half_win: int = 250, is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    offsets: np.ndarray | None = None, smooth_half_w: int = 5, poly_run_k: int = 4,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Per-event and valid-window-averaged local GC & poly-(A/T) profiles on ``offsets``."""
    arr = np.asarray(enc, dtype=np.uint8)
    arr = arr[None, :] if arr.ndim == 1 else arr
    bc = base_coordinates(half_win, is_half)
    if arr.shape[1] != bc.size:
        raise ValueError(f"enc width {arr.shape[1]} != expected {bc.size}")
    vb = (~holes_to_base_mask(bc, holes)[None, :]) & (arr < 4)
    if per_event_holes is not None:
        if len(per_event_holes) != arr.shape[0]:
            raise ValueError(f"per_event_holes length {len(per_event_holes)} != n_events {arr.shape[0]}")
        for i, ev_h in enumerate(per_event_holes):
            if ev_h:
                vb[i] &= ~holes_to_base_mask(bc, ev_h)
    is_gc, poly_at = ((arr == 1) | (arr == 2)) & vb, np.zeros_like(vb)
    if poly_run_k <= bc.size:
        z0 = np.zeros((arr.shape[0], 1), dtype=np.int32)
        cs_a = np.concatenate([z0, np.cumsum((arr == 0) & vb, axis=1)], axis=1)
        cs_t = np.concatenate([z0, np.cumsum((arr == 3) & vb, axis=1)], axis=1)
        run = ((cs_a[:, poly_run_k:] - cs_a[:, :-poly_run_k]) == poly_run_k) | ((cs_t[:, poly_run_k:] - cs_t[:, :-poly_run_k]) == poly_run_k)
        for sh in range(poly_run_k):
            poly_at[:, sh : bc.size - poly_run_k + 1 + sh] |= run
    poly_at &= vb
    offs = _default_stft_offsets(half_win, 40.0) if offsets is None else np.asarray(offsets, dtype=np.float64)
    n_ev, n_g, hw_f = arr.shape[0], offs.size, float(smooth_half_w) + 1e-9
    gc_ev, pat_ev = np.full((n_ev, n_g), np.nan), np.full((n_ev, n_g), np.nan)
    gc_p, pat_p = np.full(n_g, np.nan), np.full(n_g, np.nan)
    for gi, xg in enumerate(offs):
        lo, hi = int(np.searchsorted(bc, float(xg) - hw_f, side="left")), int(np.searchsorted(bc, float(xg) + hw_f, side="right"))
        if hi <= lo:
            continue
        den_ev = np.sum(vb[:, lo:hi], axis=1)
        has_b = den_ev > 0
        if bool(np.any(has_b)):
            gc_ev[has_b, gi] = np.sum(is_gc[:, lo:hi], axis=1)[has_b] / den_ev[has_b]
            pat_ev[has_b, gi] = np.sum(poly_at[:, lo:hi], axis=1)[has_b] / den_ev[has_b]
            gc_p[gi], pat_p[gi] = float(np.mean(gc_ev[has_b, gi])), float(np.mean(pat_ev[has_b, gi]))
    return gc_p, pat_p, gc_ev, pat_ev


def compute_composition_profiles(
    enc: np.ndarray, *, half_win: int = 250, is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    offsets: np.ndarray | None = None, smooth_half_w: int = 5, poly_run_k: int = 4,
) -> tuple[np.ndarray, np.ndarray]:
    """Hole-masked local GC and poly-(A/T) (run >= k) profiles on ``offsets``."""
    return _composition_per_event(
        enc, half_win=half_win, is_half=is_half, holes=holes, per_event_holes=per_event_holes,
        offsets=offsets, smooth_half_w=smooth_half_w, poly_run_k=poly_run_k,
    )[:2]


def stft_profile_multi_hole(
    seqs_or_signals: Sequence[str] | np.ndarray, *,
    half_win: int = 250, is_half: bool = False,
    holes: Sequence[tuple[float, float]] | None = None,
    per_event_holes: Sequence[Sequence[tuple[float, float]]] | None = None,
    channel: str = "WW-SS", w12: Sequence[complex] | np.ndarray | None = None,
    conjugate_weights: bool = True, freqs: Sequence[float] | np.ndarray = (F0_TARGET,),
    offsets: np.ndarray | None = None, stft_half_w: float = 40.0,
    taper: str = "hann", nw: float = 1.0,
    min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
    return_per_event: bool = False, compute_composition: bool = False,
) -> StftProfileResult:
    """Multi-hole STFT rotational profiler supporting ``±250 bp`` and ``±550 bp``."""
    t_all, b_all = step_coordinates(half_win, is_half), base_coordinates(half_win, is_half)
    l_step, f_arr = t_all.size, np.atleast_1d(np.asarray(freqs, dtype=np.float64))
    n_freq = f_arr.size
    offs = _default_stft_offsets(half_win, stft_half_w) if offsets is None else np.asarray(offsets, dtype=np.float64)
    if np.any(np.abs(offs - np.round(offs)) > 1e-9):
        raise ValueError("STFT offsets must be integer bp coordinates")
    n_grid = offs.size

    enc_comp: np.ndarray | None = None
    if isinstance(seqs_or_signals, np.ndarray) and np.issubdtype(seqs_or_signals.dtype, np.number) and seqs_or_signals.dtype != np.uint8:
        sig2d = seqs_or_signals[None, :] if seqs_or_signals.ndim == 1 else seqs_or_signals
        if sig2d.ndim != 2 or sig2d.shape[1] != l_step:
            raise ValueError(f"Numeric signal shape {sig2d.shape} != expected L_step={l_step}")
        vm2d = np.broadcast_to(holes_to_step_mask(b_all, holes)[None, :], sig2d.shape).copy()
        vm2d &= np.isfinite(sig2d)
        sig2d = np.where(vm2d, sig2d, 0.0)
    else:
        enc_comp = encode_sequences(seqs_or_signals)
        sig2d, vm2d = encode_dinuc_signal(
            enc_comp, channel=channel, w12=w12, conjugate_weights=conjugate_weights, is_half=is_half, holes=holes
        )
        if sig2d.ndim == 1:
            sig2d, vm2d = sig2d[None, :], vm2d[None, :]

    n_ev = int(sig2d.shape[0])
    if per_event_holes is not None:
        if len(per_event_holes) != n_ev:
            raise ValueError(f"per_event_holes length {len(per_event_holes)} != n_events {n_ev}")
        for i, ev_h in enumerate(per_event_holes):
            if ev_h:
                vm2d[i] &= holes_to_step_mask(b_all, ev_h)
                sig2d[i, ~vm2d[i]] = 0.0

    tau = _local_stft_tau(is_half, stft_half_w)
    win_len = tau.size
    gls = PrefixSumMultiHoleGLS(tau, f_arr, taper=taper, nw=nw)
    v_ref = gls._factor_masked_geometry([], min_steps=1, min_valid_frac=0.0, max_cond_g2=1e9)[1]
    sig_groups: dict[tuple[tuple[int, int], ...], list[int]] = {}
    for i in range(n_ev):
        sig_groups.setdefault(tuple(mask_to_hole_runs(vm2d[i])), []).append(i)

    z_mean = np.full((n_grid, n_freq), np.nan + 1j * np.nan, dtype=np.complex128)
    p_coh, p_coh_deb = np.full((n_grid, n_freq), np.nan), np.full((n_grid, n_freq), np.nan)
    p_incoh_raw, p_incoh_norm = np.full((n_grid, n_freq), np.nan), np.full((n_grid, n_freq), np.nan)
    v_gain, cond_g2 = np.full((n_grid, n_freq), np.nan), np.full((n_grid, n_freq), np.inf)
    valid_frac, valid_mask, m_keep = np.zeros(n_grid), np.zeros(n_grid, dtype=bool), np.zeros(n_grid, dtype=np.int64)
    valid_ev, valid_cnt = np.zeros((n_ev, n_grid), dtype=bool), np.zeros(n_grid, dtype=np.int64)
    z_ev_out = np.full((n_ev, n_grid, n_freq), np.nan + 1j * np.nan, dtype=np.complex128) if return_per_event else None
    p_ev_out = np.full((n_ev, n_grid, n_freq), np.nan) if return_per_event else None

    t0_global, phase_rot = float(t_all[0]), np.exp(-2j * np.pi * offs[:, None] * f_arr[None, :])
    for gi, xg in enumerate(offs):
        start_idx = int(round(xg + float(tau[0]) - t0_global))
        src_lo, src_hi = max(0, start_idx), min(l_step, start_idx + win_len)
        dst_lo = src_lo - start_idx
        z_acc, p_raw_acc, p_norm_acc = np.zeros(n_freq, dtype=np.complex128), np.zeros(n_freq), np.zeros(n_freq)
        v_acc, c_max, n_ok = np.zeros(n_freq), np.zeros(n_freq), np.zeros(n_freq, dtype=np.int64)
        vf_acc, mk_acc = 0.0, 0
        for g_holes, idxs in sig_groups.items():
            ia = np.asarray(idxs, dtype=np.intp)
            k = ia.size
            win_sig = np.zeros((k, win_len), dtype=sig2d.dtype)
            if src_hi > src_lo:
                win_sig[:, dst_lo : dst_lo + (src_hi - src_lo)] = sig2d[ia, src_lo:src_hi]
            res = gls.solve_batch(win_sig, _clip_holes_to_window(g_holes, start_idx, win_len, l_step), min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2)
            vf_acc, mk_acc, ok = vf_acc + res.valid_frac * k, mk_acc + res.m_keep * k, res.valid_mask
            if bool(np.all(ok)):
                valid_ev[ia, gi] = True
            if bool(np.any(ok)):
                z_abs = res.z * phase_rot[gi][None, :]
                p_abs = z_abs.real ** 2 + z_abs.imag ** 2
                p_n = p_abs / res.v_gain[None, :]
                z_acc[ok] += np.sum(z_abs[:, ok], axis=0)
                p_raw_acc[ok] += np.sum(p_abs[:, ok], axis=0)
                p_norm_acc[ok] += np.sum(p_n[:, ok], axis=0)
                v_acc[ok], c_max[ok], n_ok[ok] = v_acc[ok] + res.v_gain[ok] * k, np.maximum(c_max[ok], res.cond_g2[ok]), n_ok[ok] + k
                if z_ev_out is not None and p_ev_out is not None:
                    ok_idx = np.flatnonzero(ok)
                    z_ev_out[ia[:, None], gi, ok_idx[None, :]], p_ev_out[ia[:, None], gi, ok_idx[None, :]] = z_abs[:, ok_idx], p_n[:, ok_idx]

        valid_frac[gi], m_keep[gi], valid_cnt[gi] = vf_acc / n_ev, int(round(mk_acc / n_ev)), int(np.sum(valid_ev[:, gi]))
        any_ok = n_ok > 0
        valid_mask[gi] = bool(np.all(any_ok))
        if bool(np.any(any_ok)):
            cnt = n_ok[any_ok].astype(np.float64)
            zm = z_acc[any_ok] / cnt
            z_mean[gi, any_ok], p_coh[gi, any_ok] = zm, zm.real ** 2 + zm.imag ** 2
            p_incoh_raw[gi, any_ok], p_incoh_norm[gi, any_ok] = p_raw_acc[any_ok] / cnt, p_norm_acc[any_ok] / cnt
            v_gain[gi, any_ok], cond_g2[gi, any_ok] = v_acc[any_ok] / cnt, c_max[any_ok]
            for fi in np.flatnonzero(any_ok):
                ni = int(n_ok[fi])
                if ni >= 2:
                    p_coh_deb[gi, fi] = ((z_acc[fi].real ** 2 + z_acc[fi].imag ** 2) - p_raw_acc[fi]) / float(ni * (ni - 1))

    gc_p, pat_p, gc_ev_out, pat_ev_out = (None, None, None, None)
    if compute_composition and enc_comp is not None:
        gc_p, pat_p, gc_all, pat_all = _composition_per_event(enc_comp, half_win=half_win, is_half=is_half, holes=holes, per_event_holes=per_event_holes, offsets=offs)
        if return_per_event:
            gc_ev_out, pat_ev_out = gc_all, pat_all
    return StftProfileResult(
        offsets=offs, freqs=f_arr, z_mean=z_mean, p_coh=p_coh, p_coh_debiased=p_coh_deb,
        p_incoh_raw=p_incoh_raw, p_incoh_norm=p_incoh_norm, v_gain=v_gain, v_ref=v_ref,
        unbiased_scale=v_gain / v_ref[None, :], valid_frac=valid_frac, valid_mask=valid_mask,
        m_keep=m_keep, cond_g2=cond_g2, n_events=n_ev, z_per_event=z_ev_out,
        p_per_event_norm=p_ev_out, gc_profile=gc_p, poly_at_profile=pat_p,
        valid_per_event=valid_ev, valid_event_counts=valid_cnt, gc_per_event=gc_ev_out, poly_at_per_event=pat_ev_out,
    )
