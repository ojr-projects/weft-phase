"""Shared sequence-order and rotational-face metrics for `rotational_origin`.

Implements the exact definitions in `docs/ROTATIONAL_ORIGIN_PLAN.md` §2–§3:
  - Frozen frequency `F0 = 1.0 / 10.3` bp^-1 (`origin_guard.ORIGIN_F0_INV_BP`).
  - Detrended, equal-norm GC/AT lag kernel `k_f(d)` on lags `d in [6, 73]` bp.
  - Sequence-level rotational order `Q_f(X)` and exact single-base change `D_i(b)`.
  - Untwinned complex ancestral harmonic `A_uv` and ancestral-register restoration
    `R_ij = |A_10 - A_00|^2 - |A_11 - A_00|^2` (never using `I_ij > 0` as rescue!).
  - Exact `WW-SS` zero-identity helper for Stage-1 unit checks.
"""
from __future__ import annotations

import numpy as np

from origin_guard import ORIGIN_F0_INV_BP

# Integer base encoding matching weft_phase.dsp.BASE_LUT: A=0, C=1, G=2, T=3, other=4
BASE_X_GC = np.array([-1.0, +1.0, +1.0, -1.0, 0.0], dtype=np.float64)
RC_BASE = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

LAG_MIN_DEFAULT = 6
LAG_MAX_DEFAULT = 73


def build_detrended_lag_kernel(
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
    lag_min: int = LAG_MIN_DEFAULT,
    lag_max: int = LAG_MAX_DEFAULT,
) -> tuple[np.ndarray, np.ndarray]:
    """Return `(lags, k_f)` for `d in [lag_min, lag_max]` with constant + smooth trend removed.

    Uses a Hann-like symmetric taper over `[lag_min, lag_max]`, removes the weighted
    constant and linear+quadratic lag trend (weighted GLS projection), and scales to
    unit L2 norm so every frequency across the 63-point sideband grid has equal norm.
    """
    lags = np.arange(lag_min, lag_max + 1, dtype=np.float64)
    # Smooth cosine-bell edge taper on [lag_min, lag_max]
    u = (lags - lag_min) / max(float(lag_max - lag_min), 1.0)
    taper = np.sin(np.pi * u) ** 2
    taper = np.maximum(taper, 1e-6)
    w_sqrt = np.sqrt(taper)

    raw = np.cos(2.0 * np.pi * freq_inv_bp * lags)
    # Weighted projection out of [1, z, z^2] where z in [-1, 1]
    z = 2.0 * u - 1.0
    B = np.column_stack([np.ones_like(z), z, z ** 2]) * w_sqrt[:, None]
    rw = raw * w_sqrt
    coef, *_ = np.linalg.lstsq(B, rw, rcond=None)
    resid = raw - (B @ coef) / w_sqrt
    k = resid * taper
    norm = float(np.linalg.norm(k))
    if norm > 1e-12:
        k = k / norm
    return lags.astype(np.int64), k


def build_symmetric_window_kernel(
    half_width: int = 73,
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
    lag_min: int = LAG_MIN_DEFAULT,
    lag_max: int = LAG_MAX_DEFAULT,
) -> np.ndarray:
    """Return 1D kernel array indexed by offset `d + half_width` for `d in [-half_width, +half_width]`."""
    lags, k_pos = build_detrended_lag_kernel(freq_inv_bp=freq_inv_bp, lag_min=lag_min, lag_max=lag_max)
    sym = np.zeros(2 * half_width + 1, dtype=np.float64)
    for d, v in zip(lags.tolist(), k_pos.tolist()):
        if d <= half_width:
            sym[half_width + d] = v
            sym[half_width - d] = v
    return sym


def sequence_q_f(
    seq_b: np.ndarray,
    lag_min: int = LAG_MIN_DEFAULT,
    lag_max: int = LAG_MAX_DEFAULT,
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
) -> float:
    """Compute sequence-level rotational order `Q_f(X)` on a callable, gap-free encoded window."""
    x = BASE_X_GC[seq_b]
    ok = (seq_b < 4).astype(np.float64)
    lags, k_pos = build_detrended_lag_kernel(freq_inv_bp=freq_inv_bp, lag_min=lag_min, lag_max=lag_max)
    n = seq_b.size
    num = 0.0
    den = 0.0
    for d, kv in zip(lags.tolist(), k_pos.tolist()):
        if d >= n:
            continue
        pair_ok = ok[:-d] * ok[d:]
        num += kv * float(np.sum(x[:-d] * x[d:] * pair_ok))
        den += float(np.sum(pair_ok))
    # Fixed scale Z proportional to number of admissible pairs in this fixed territory
    z_norm = max(den / float(max(lags.size, 1)), 1.0)
    return float(num / z_norm)


def exact_single_sub_delta_q(
    seq_b: np.ndarray,
    idx: int,
    alt_base: int,
    sym_k: np.ndarray,
    half_width: int = 73,
    z_norm: float | None = None,
) -> float:
    """Exact `D_i(b) = Q_f(X^{i->b}) - Q_f(X)` via symmetric lag kernel (O(lag_max))."""
    ref_b = int(seq_b[idx])
    if ref_b >= 4 or alt_base >= 4 or ref_b == alt_base:
        return 0.0
    dx = float(BASE_X_GC[alt_base] - BASE_X_GC[ref_b])
    if dx == 0.0:
        return 0.0
    lo = max(0, idx - half_width)
    hi = min(seq_b.size, idx + half_width + 1)
    x_win = BASE_X_GC[seq_b[lo:hi]]
    k_lo = (lo - idx) + half_width
    k_hi = (hi - idx) + half_width
    dot = float(np.dot(x_win, sym_k[k_lo:k_hi]))
    zn = 1.0 if z_norm is None else max(z_norm, 1.0)
    return float((dx * dot) / zn)


def masked_ancestral_register(
    seq_b: np.ndarray,
    center: int,
    mask_positions: tuple[int, ...],
    half_width: int = 73,
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
) -> tuple[complex, int]:
    """Compute untwinned complex harmonic `A_00` on `[center-hw, center+hw]` with `mask_positions` zeroed.

    Returns `(A_complex, n_valid_unmasked_bases)`.
    """
    lo = center - half_width
    hi = center + half_width + 1
    if lo < 0 or hi > seq_b.size:
        return 0j, 0
    win = seq_b[lo:hi]
    x = BASE_X_GC[win].copy()
    ok = (win < 4)
    for mp in mask_positions:
        rel = mp - lo
        if 0 <= rel < x.size:
            x[rel] = 0.0
            ok[rel] = False
    n_ok = int(np.sum(ok))
    if n_ok < 80:
        return 0j, n_ok
    offs = np.arange(-half_width, half_width + 1, dtype=np.float64)
    u = (offs + half_width) / max(float(2 * half_width), 1.0)
    w = np.sin(np.pi * u) ** 2
    w[~ok] = 0.0
    w_sum = float(np.sum(w))
    if w_sum <= 1e-12:
        return 0j, n_ok
    # Remove weighted mean so constant GC offset does not leak into finite-window Fourier sum
    xc = x - float(np.sum(w * x) / w_sum)
    basis = np.exp(2j * np.pi * freq_inv_bp * offs)
    a_val = complex(np.sum(w * xc * basis) / w_sum)
    return a_val, n_ok


def harmonic_restoration_r_ij(
    dx_i: float,
    dx_j: float,
    lag_j_minus_i: int,
    w_i: float,
    w_j: float,
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
    a_bg_00: complex = 0j,
) -> dict[str, float]:
    """Compute exact continuous `R_ij = |A_10 - A_00|^2 - |A_11 - A_00|^2` and pair cross-term `I_ij`.

    Here `A_10 - A_00 = w_i * dx_i * exp(+2j*pi*f*0)` (with origin at `i`) and
    `A_11 - A_00 = (A_10 - A_00) + w_j * dx_j * exp(+2j*pi*f*(j - i))`.
    Also returns `delta_abs_a_vs_zero = |A_10|^2 - |A_11|^2` when background `A_00` is supplied,
    demonstrating clearly how `R_ij` (restoration of ancestral target `A_00`) differs from
    `I_ij` (pairwise cross-term).
    """
    d1 = complex(w_i * dx_i)
    d2 = w_j * dx_j * np.exp(2j * np.pi * freq_inv_bp * float(lag_j_minus_i))
    a10_m_a00 = d1
    a11_m_a00 = d1 + d2
    r_ij = float((abs(a10_m_a00) ** 2) - (abs(a11_m_a00) ** 2))
    # Cross-term in Q (note opposite sign to R_ij when dx_i * dx_j < 0!)
    i_cross = float(2.0 * w_i * w_j * dx_i * dx_j * np.cos(2.0 * np.pi * freq_inv_bp * float(lag_j_minus_i)))
    # Alignment with masked background register A_00 (independent of lag-only kernel!)
    align_bg_j = float(2.0 * (d2 * np.conj(a_bg_00)).real)
    return {
        "r_ij_ancestral_target": r_ij,
        "i_ij_pair_crossterm": i_cross,
        "align_with_masked_bg": align_bg_j,
        "lag_bp": float(lag_j_minus_i),
    }


def ww_ss_central_step_delta(
    ref_base: int,
    alt_base: int,
    freq_inv_bp: float = ORIGIN_F0_INV_BP,
) -> complex:
    """Exact WW-SS central step change over `t in {-0.5, +0.5}`: `(x_b - x_a) * cos(pi * f)`."""
    dx = float(BASE_X_GC[alt_base] - BASE_X_GC[ref_base])
    return complex(dx * np.cos(np.pi * freq_inv_bp), 0.0)


def encode_ascii_seq(seq: str) -> np.ndarray:
    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = lut[ord("a")] = 0
    lut[ord("C")] = lut[ord("c")] = 1
    lut[ord("G")] = lut[ord("g")] = 2
    lut[ord("T")] = lut[ord("t")] = 3
    return lut[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]
