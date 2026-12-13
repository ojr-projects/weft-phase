"""Core Spectral, Masked-GLS, Dinucleotide, and Circular-Statistics Engine for WEFT-Phase.

Exact numerical parity with the audited research pipeline (`pilot/dsp_core.py` and
`pilot/sandbox_phase_mc.py`, frozen commit `0cce49b` / `48caec5`).
"""
from __future__ import annotations

import json
from collections.abc import Sequence
from functools import lru_cache
from importlib import resources
from pathlib import Path
import numpy as np
from scipy.signal.windows import dpss

# Registered frequency grids (Steers 3 & 11b): ON [10.0, 10.6] bp, SB [7.5, 9.0] U [11.5, 13.5] bp
ON_FREQS: np.ndarray = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13, dtype=np.float64)
SB_HIGH: np.ndarray = np.linspace(1.0 / 9.0, 1.0 / 7.5, 25, dtype=np.float64)
SB_LOW: np.ndarray = np.linspace(1.0 / 13.5, 1.0 / 11.5, 25, dtype=np.float64)
SB_FREQS: np.ndarray = np.concatenate([SB_HIGH, SB_LOW])
ALL_FREQS: np.ndarray = np.concatenate([ON_FREQS, SB_FREQS])
N_ON: int = len(ON_FREQS)
F0: float = 1.0 / 10.3
F0_IDX: int = int(np.argmin(np.abs(ALL_FREQS[:N_ON] - F0)))

# Coordinate grids for 147-bp core (integer center) and 146-step / 148-bp half-integer center
T_BASE_147: np.ndarray = np.arange(-73.0, 74.0, 1.0, dtype=np.float64)
T_STEP_146: np.ndarray = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
T_STEP_147_HALF: np.ndarray = np.arange(-73.0, 74.0, 1.0, dtype=np.float64)

# ASCII -> {0:A, 1:C, 2:G, 3:T, 4:other}
BASE_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _v in [(ord("A"), 0), (ord("a"), 0), (ord("C"), 1), (ord("c"), 1),
                (ord("G"), 2), (ord("g"), 2), (ord("T"), 3), (ord("t"), 3)]:
    BASE_LUT[_ch] = _v

# Exact unit-amplitude quadratic-detrended cosine norms for DPSS(L, NW=1.0) at F0 (Steer 29e)
# Defined below s1_coeffs() for exact 15-digit parity with pilot/sandbox_phase_mc.py.


def wrap_deg(deg: float) -> float:
    """Wrap angle in degrees to (-180, +180]."""
    return float(((deg + 180.0) % 360.0) - 180.0)


def phase_sign(deg: float) -> str:
    """Classify rotational phase into Minor-Groove-OUT (~0 deg) vs Minor-Groove-IN (~180 deg)."""
    return "OUT" if abs(wrap_deg(deg)) < 90.0 else "IN"


def format_p_bound(p: float, n_perm: int = 1000) -> str:
    """Format permutation p-value cleanly as a bound at the permutation floor (Steer 42b)."""
    floor = 1.0 / (n_perm + 1.0)
    if float(p) <= floor * 1.05:
        return f"<= {1.0 / n_perm:.3g} ({n_perm:,} draws)"
    return f"= {float(p):.4f} ({n_perm:,} draws)"


def circular_phase_ci_deg(center_deg: float, boot_degs: np.ndarray) -> tuple[list[float], float, float]:
    """Circular 95% CI, circular SE, and explicit arc width in degrees (Steers 23a & 30d).

    Returns:
        (ci95_endpoints, se_deg, arc_width_deg)
    """
    arr = np.asarray(boot_degs, dtype=np.float64)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        return [-180.0, 180.0], 180.0, 360.0
    deltas = ((arr - center_deg + 180.0) % 360.0) - 180.0
    lo_d = float(np.percentile(deltas, 2.5))
    hi_d = float(np.percentile(deltas, 97.5))
    width = float(hi_d - lo_d)
    se = float(np.std(deltas, ddof=1)) if arr.size > 1 else 0.0
    return [round(wrap_deg(center_deg + lo_d), 2), round(wrap_deg(center_deg + hi_d), 2)], round(se, 2), round(width, 2)


def encode_seqs(seqs: list[str]) -> np.ndarray:
    """Vectorized ASCII-to-int8 encoding of equal-length DNA sequences."""
    if not seqs:
        return np.empty((0, 0), dtype=np.uint8)
    L = len(seqs[0])
    buf = np.frombuffer("".join(seqs).encode("ascii", errors="replace"), dtype=np.uint8).reshape(len(seqs), L)
    return BASE_LUT[buf]


def detrend_quad(x: np.ndarray) -> np.ndarray:
    """Per-row quadratic detrending removing slow GC/local baseline drift."""
    L = x.shape[-1]
    u = np.linspace(-1.0, 1.0, L, dtype=np.float64)
    X = np.vstack([np.ones(L), u, u * u]).T
    pinv = np.linalg.pinv(X)
    return x - (x @ pinv.T) @ X.T


def s1_coeffs(x: np.ndarray, t_coords: np.ndarray, freqs: np.ndarray = ALL_FREQS, detrend: bool = True) -> np.ndarray:
    """Coherent Slepian DPSS-0 (NW=1.0, K=1) complex Fourier coefficients on x (..., L)."""
    x_arr = np.asarray(x, dtype=np.float64)
    if detrend:
        x_arr = detrend_quad(x_arr)
    w = dpss(x_arr.shape[-1], 1.0, Kmax=1)[0]
    basis = w[None, :] * np.exp(-2j * np.pi * freqs[:, None] * t_coords[None, :])
    return x_arr @ basis.T


def dpss0_cos_norm(t_coords: np.ndarray, freq: float = F0) -> float:
    """Exact DPSS-0 (NW=1.0, K=1) quadratic-detrended amplitude of a unit cosine cos(2*pi*freq*t)."""
    c = np.cos(2.0 * np.pi * freq * t_coords)[None, :]
    return float(np.abs(s1_coeffs(c, t_coords, np.array([freq]), detrend=True)[0, 0]))


DPSS0_COS_NORM_146: float = dpss0_cos_norm(T_STEP_146, F0)
DPSS0_COS_NORM_147: float = dpss0_cos_norm(T_BASE_147, F0)


def narrowband_metrics(s_on: np.ndarray, s_sb: np.ndarray) -> tuple[float, float]:
    """Registered narrowband selectivity ratio R_nb and excess Delta_nb (Steer 11b)."""
    max_on = float(np.max(s_on))
    max_sb = float(np.max(np.abs(s_sb)))
    r_nb = (max_on / max_sb) if (max_sb > 0.0 and max_on > 0.0) else 0.0
    d_nb = max_on - max_sb
    return float(r_nb), float(d_nb)


def build_masked_gls_matrix(
    t_coords: np.ndarray,
    freqs: np.ndarray = ALL_FREQS,
    mask_radius: float = 0.0,
    taper: str = "dpss",
    nw: float = 1.0,
) -> np.ndarray:
    """Exact detrended weighted-GLS complex harmonic projection matrix of shape (L_step, F).

    Exact 15-digit parity with `pilot/sandbox_phase_mc.py`: projects out weighted quadratic
    drift `[1, u, u^2]` and solves the 2x2 cosine/sine normal equations strictly on the
    unmasked support `|t| > mask_radius` with linear DPSS-0 (or boxcar) weights.
    """
    L = t_coords.size
    keep = np.abs(t_coords) > float(mask_radius)
    t_m = t_coords[keep]
    m_len = int(t_m.size)
    if m_len < 16:
        raise ValueError(f"mask_radius={mask_radius} leaves too few points ({m_len})")

    if taper == "boxcar":
        w_full = np.ones(L, dtype=np.float64)
    elif taper == "dpss":
        w_full = dpss(L, nw, Kmax=1)[0]
    else:
        raise ValueError(f"Unknown taper: {taper}")
    w_m = w_full[keep]
    if np.any(w_m <= 0.0):
        raise ValueError(f"Non-positive taper weights encountered for taper={taper}, nw={nw}")
    w_norm = w_m / np.sum(w_m)

    u = t_m / max(float(np.max(np.abs(t_coords))), 1.0)
    X0 = np.vstack([np.ones_like(u), u, u * u]).T
    sqw = np.sqrt(w_norm)
    Xw = X0 * sqw[:, None]
    Q, _ = np.linalg.qr(Xw)

    P = np.zeros((L, freqs.size), dtype=np.complex128)
    for fi, f in enumerate(freqs):
        C = np.vstack([np.cos(2.0 * np.pi * f * t_m), np.sin(2.0 * np.pi * f * t_m)]).T
        Cw = C * sqw[:, None]
        Ctw = Cw - Q @ (Q.T @ Cw)
        G = Ctw.T @ Ctw
        M2 = np.linalg.solve(G, Ctw.T) * sqw[None, :]
        P[keep, fi] = M2[0] - 1j * M2[1]
    return P


def dinuc16_gls_batch(enc: np.ndarray, P_mat: np.ndarray) -> np.ndarray:
    """Compute (N, 16, F) masked-GLS complex Fourier coefficients across all 16 dinucleotides."""
    N = enc.shape[0]
    b0, b1 = enc[:, :-1], enc[:, 1:]
    valid = (b0 < 4) & (b1 < 4)
    dinuc = np.where(valid, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    F = P_mat.shape[1]
    Z16 = np.empty((N, 16, F), dtype=np.complex128)
    Pr = np.ascontiguousarray(P_mat.real)
    Pi = np.ascontiguousarray(P_mat.imag)
    for d in range(16):
        ind = (dinuc == d).astype(np.float64)
        Z16[:, d, :] = (ind @ Pr) + 1j * (ind @ Pi)
    return Z16


def proj_gls_batch(
    enc: np.ndarray,
    P_mat: np.ndarray,
    w_conj_list: Sequence[np.ndarray],
) -> list[np.ndarray]:
    """Compute projected masked-GLS complex Fourier coefficients directly across 1+ channels.

    Algebraically identical to ``dinuc16_gls_batch(enc, P_mat)`` followed by
    ``np.tensordot(Z16, w_conj, axes=([1], [0]))`` (to ``< 1e-13`` floating-point parity),
    replacing the 16 intermediate dinucleotide GEMMs with a single scalar weight lookup.
    """
    if enc.shape[0] == 0:
        n_freqs = P_mat.shape[1]
        return [np.empty((0, n_freqs), dtype=np.complex128) for _ in w_conj_list]
    b0, b1 = enc[:, :-1], enc[:, 1:]
    valid = (b0 < 4) & (b1 < 4)
    dinuc = np.where(valid, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    out: list[np.ndarray] = []
    for w_conj in w_conj_list:
        lut = np.zeros(17, dtype=np.complex128)
        lut[:16] = np.asarray(w_conj, dtype=np.complex128)
        U = lut[dinuc]
        out.append(U @ P_mat)
    return out


def greedy_thin_positions(positions: np.ndarray, min_dist: int = 200, seed: int = 42) -> np.ndarray:
    """Deterministic random-priority greedy spatial thinning enforcing spacing >= min_dist bp."""
    pos = np.unique(np.asarray(positions, dtype=np.int64))
    if pos.size <= 1 or min_dist <= 0:
        return pos
    rng = np.random.default_rng(seed)
    order = rng.permutation(pos.size)
    kept: list[int] = []
    # Fast greedy scan in genomic order after tie-broken random priority when dense;
    # exact parity with sandbox_v03_retroviral_causal.greedy_thin_positions:
    used = np.zeros(pos.size, dtype=bool)
    for idx in order:
        if used[idx]:
            continue
        p = int(pos[idx])
        kept.append(p)
        lo = int(np.searchsorted(pos, p - min_dist + 1, side="left"))
        hi = int(np.searchsorted(pos, p + min_dist, side="left"))
        used[lo:hi] = True
    kept.sort()
    return np.asarray(kept, dtype=np.int64)


def compute_shl35_metric(r_curve: np.ndarray, d_coords: np.ndarray) -> dict[str, float]:
    """Structural SHL +/-3.5 (+/-36.5 bp) docking spike excess over immediate local flanks (Steer 25).

    Exact parity with `pilot/sandbox_v03_retroviral_causal.py:_compute_shl35_metric`:
    mean over |d| in [36.0, 37.0] minus mean over immediate flanks [32.0, 34.5] U [38.5, 41.0].
    """
    pk_l = (d_coords >= -37.0) & (d_coords <= -36.0)
    pk_r = (d_coords >= 36.0) & (d_coords <= 37.0)
    flank = ((np.abs(d_coords) >= 32.0) & (np.abs(d_coords) <= 34.5)) | ((np.abs(d_coords) >= 38.5) & (np.abs(d_coords) <= 41.0))
    ml = float(np.mean(r_curve[pk_l])) if np.any(pk_l) else 1.0
    mr = float(np.mean(r_curve[pk_r])) if np.any(pk_r) else 1.0
    pk_mean = 0.5 * (ml + mr)
    fl_mean = float(np.mean(r_curve[flank])) if np.any(flank) else 1.0
    return {
        "left_peak_minus36p5": round(ml, 4),
        "right_peak_plus36p5": round(mr, 4),
        "peak_mean": round(pk_mean, 4),
        "flank_mean": round(fl_mean, 4),
        "excess_over_local_flank": round(pk_mean - fl_mean, 4),
    }


@lru_cache(maxsize=1)
def load_mouse_templates() -> dict[int, dict]:
    """Load the bundled frozen mouse ESC Kirchhoff rank-12 & WW-SS templates (M = 5, 6, 10, 12, 15 bp).

    Zero external downloads required; exported strictly from frozen mouse ESC chemical dyads
    (GSE82127, mm9 DEV autosomes, commit 0cce49b).
    """
    data_file = resources.files("weft_phase.data").joinpath("mouse_esc_templates_v1.json")
    raw = json.loads(data_file.read_text(encoding="utf-8"))
    out: dict[int, dict] = {}
    for key, entry in raw["templates"].items():
        m_int = int(round(entry["mask_M_bp"]))
        out[m_int] = {
            "mask_M_bp": float(m_int),
            "phi_dyad_ww_deg": float(entry["phi_dyad_ww_deg"]),
            "lambda_ww": float(entry["lambda_ww"]),
            "lambda_12": float(entry["lambda_12"]),
            "fisher_gain_12_vs_ww": float(entry["fisher_gain_12_vs_ww"]),
            "w12": np.asarray(entry["w12_real"], dtype=np.float64) + 1j * np.asarray(entry["w12_imag"], dtype=np.float64),
            "w_ww": np.asarray(entry["w_ww_real"], dtype=np.float64) + 1j * np.asarray(entry["w_ww_imag"], dtype=np.float64),
        }
    return out
