"""Zero-based half-open base/bond geometry, RC-even gauge lock, and half-base interpolation.

Implements the Increment-1 coordinate contract from ``01_METHOD.md`` §2 and
``REVIEW_01_METHOD_AND_TOOL_ARCH.md`` §1.1–§1.3:
- Zero-based half-open intervals ``[a, b)`` have center ``(a + b - 1) / 2``;
  dinucleotide bond ``b`` between bases ``b`` and ``b + 1`` sits at ``b + 0.5``.
- Canonical unoriented dyad gauge ``CANONICAL_PHI0 = pi`` (``r_d = -Re z_d``),
  enforcing ``sin(phi0) == 0`` so canonical-strand scores are strictly RC-even.
- Exact zero-bias 2-point half-base complex propagation
  ``z_{d+1/2}^{interp} = 0.5 * (z_d * exp(+i*omega/2) + z_{d+1} * exp(-i*omega/2))``.

Zero bare ``assert`` statements so ``python3 -O`` enforces every check.
"""
from __future__ import annotations

import math

import numpy as np

PERIOD_10P3_BP: float = 10.3
F0_10P3: float = 1.0 / PERIOD_10P3_BP
OMEGA_10P3: float = 2.0 * math.pi / PERIOD_10P3_BP
CANONICAL_PHI0: float = math.pi

CORE_HALF_SPAN_BP: int = 73
CORE_FOOTPRINT_BP: int = 2 * CORE_HALF_SPAN_BP + 1  # 147 bases
CORE_BONDS: int = CORE_FOOTPRINT_BP - 1             # 146 dinucleotide bonds

_RC_DINUC16_PERM: np.ndarray = np.array(
    [(3 - (d % 4)) * 4 + (3 - (d // 4)) for d in range(16)], dtype=np.int64
)
_DNA_ASCII_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _code in (
    (ord("A"), 0), (ord("a"), 0), (ord("C"), 1), (ord("c"), 1),
    (ord("G"), 2), (ord("g"), 2), (ord("T"), 3), (ord("t"), 3),
):
    _DNA_ASCII_LUT[_ch] = _code


def encode_dna_sequence(seq: str | bytes | bytearray | memoryview | np.ndarray) -> np.ndarray:
    """Encode 1D DNA sequence (str, bytes, ASCII uint8 array, or 0..4 uint8 array) to {0..4} uint8."""
    if isinstance(seq, str):
        return _DNA_ASCII_LUT[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]
    if isinstance(seq, (bytes, bytearray, memoryview)):
        return _DNA_ASCII_LUT[np.frombuffer(seq, dtype=np.uint8)]
    if isinstance(seq, np.ndarray):
        if seq.ndim != 1:
            raise ValueError(f"Expected 1D sequence array, got shape {seq.shape}")
        if seq.dtype == np.uint8:
            if seq.size == 0:
                return np.empty(0, dtype=np.uint8)
            return _DNA_ASCII_LUT[seq] if int(np.max(seq)) > 4 else np.minimum(seq, np.uint8(4))
        if seq.dtype == np.dtype("S1"):
            return _DNA_ASCII_LUT[np.frombuffer(seq.tobytes(), dtype=np.uint8)]
    raise ValueError(f"Unsupported DNA sequence input: {type(seq)!r} (dtype={getattr(seq, 'dtype', None)!r})")


def _validate_omega(omega: float) -> float:
    w = float(omega)
    if not math.isfinite(w) or w <= 0.0 or w > math.pi + 1e-12:
        raise ValueError(f"omega must be finite in (0, pi], got {omega!r}")
    return w


def footprint_bounds(d: int, half_span: int = CORE_HALF_SPAN_BP) -> tuple[int, int]:
    """Return 0-based half-open base interval ``(d - half_span, d + half_span + 1)``.

    For ``half_span = 73``, covers ``147`` bases ``[d - 73, d + 74)`` and ``146``
    dinucleotide bonds at midpoints ``d - 72.5, ..., d + 72.5``.
    """
    hs = int(half_span)
    if hs < 1:
        raise ValueError(f"half_span must be >= 1, got {half_span!r}")
    if isinstance(d, (bool, float)) and not float(d).is_integer():
        raise ValueError(f"Integer dyad coordinate d required for footprint_bounds, got {d!r}")
    d_int = int(d)
    return (d_int - hs, d_int + hs + 1)


def footprint_bond_bounds(d: int, half_span: int = CORE_HALF_SPAN_BP) -> tuple[int, int]:
    """Return 0-based half-open dinucleotide bond index interval ``(d - half_span, d + half_span)``."""
    lo_base, hi_base = footprint_bounds(d, half_span=half_span)
    return (lo_base, hi_base - 1)


def interval_center_bp(start: int | np.ndarray, end: int | np.ndarray) -> float | np.ndarray:
    """Center ``(a + b - 1) / 2`` of 0-based half-open interval ``[a, b)`` in base coordinates."""
    a = np.asarray(start, dtype=np.float64)
    b = np.asarray(end, dtype=np.float64)
    if np.any(~np.isfinite(a)) or np.any(~np.isfinite(b)) or np.any(b <= a):
        raise ValueError("Half-open interval [start, end) requires finite start < end")
    center = 0.5 * (a + b - 1.0)
    return float(center) if (np.ndim(start) == 0 and np.ndim(end) == 0) else center


def bond_midpoint_bp(left_base: int | np.ndarray) -> float | np.ndarray:
    """Genomic coordinate ``b + 0.5`` of the dinucleotide bond between bases ``b`` and ``b + 1``."""
    b = np.asarray(left_base, dtype=np.float64)
    if np.any(~np.isfinite(b)):
        raise ValueError("left_base must be finite")
    mid = b + 0.5
    return float(mid) if np.ndim(left_base) == 0 else mid


def is_half_base_coord(coord: float | np.ndarray, tol: float = 1e-9) -> bool | np.ndarray:
    """Return True where ``coord`` lies on the half-integer bond grid ``Z + 1/2``."""
    arr = np.asarray(coord, dtype=np.float64)
    if np.any(~np.isfinite(arr)):
        raise ValueError("coord must be finite")
    frac = np.abs((arr - np.floor(arr)) - 0.5) <= float(tol)
    return bool(frac) if np.ndim(coord) == 0 else frac


def footprint_base_offsets(half_span: int = CORE_HALF_SPAN_BP, is_half: bool = False) -> np.ndarray:
    """Signed base offsets relative to center: ``2*hs+1`` integer or ``2*hs+2`` half-integer."""
    hs = int(half_span)
    if hs < 1:
        raise ValueError(f"half_span must be >= 1, got {half_span!r}")
    if is_half:
        return np.arange(-hs - 0.5, hs + 1.5, 1.0, dtype=np.float64)
    return np.arange(-hs, hs + 1, 1.0, dtype=np.float64)


def footprint_bond_offsets(half_span: int = CORE_HALF_SPAN_BP, is_half: bool = False) -> np.ndarray:
    """Signed dinucleotide bond offsets ``u = b - d + 0.5`` relative to footprint center."""
    bases = footprint_base_offsets(half_span=half_span, is_half=is_half)
    return 0.5 * (bases[:-1] + bases[1:])


def canonical_register(
    re_z: np.ndarray | float,
    im_z: np.ndarray | float | None = None,
    *,
    phi0: float = CANONICAL_PHI0,
) -> np.ndarray:
    """Return RC-even scalar dyad register ``Re(exp(-i * phi0) * z_d)``.

    Enforces ``|sin(phi0)| <= 1e-12`` (``phi0 in {0, pi} mod 2*pi``); any non-zero
    sine component violates reflection invariance on unoriented canonical-strand DNA.
    At ``CANONICAL_PHI0 = pi`` (``SS`` minor-groove-out at dyad), returns ``-re_z``.
    """
    phi = float(phi0)
    if not math.isfinite(phi):
        raise ValueError(f"phi0 must be finite, got {phi0!r}")
    if abs(math.sin(phi)) > 1e-12:
        raise ValueError(
            f"RC-even canonical register requires phi0 in {{0, pi}} (|sin(phi0)| <= 1e-12), "
            f"got phi0={phi:.6f} (sin={math.sin(phi):.6e})"
        )
    re_arr = np.asarray(re_z, dtype=np.float64)
    if im_z is not None:
        im_arr = np.asarray(im_z, dtype=np.float64)
        if im_arr.shape != re_arr.shape:
            raise ValueError(f"re_z shape {re_arr.shape} != im_z shape {im_arr.shape}")
    sign = -1.0 if math.cos(phi) < 0.0 else 1.0
    return sign * re_arr


def rc_conjugacy_error(weights: np.ndarray, omega: float = OMEGA_10P3) -> float:
    """Compute ``max_u |w_{-u} - conj(w_u)|`` for a spatial kernel over symmetric offsets ``u``.

    Accepts 1D real/complex arrays ``w`` of shape ``(W,)`` or 2D ``(W, 2)`` ``[re, im]``
    arrays; reversing the spatial offset axis sends ``u -> -u``. If ``weights`` is a real
    taper ``t_u`` and ``omega > 0``, ``t_{-u} - t_u`` coincides with the spatial symmetry
    error of ``t_u * exp(i * omega * u)``.
    """
    _validate_omega(omega)
    arr = np.asarray(weights)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError("weights must be non-empty and finite")
    if arr.ndim == 2 and arr.shape[1] == 2 and not np.iscomplexobj(arr):
        w_c = arr[:, 0].astype(np.float64) + 1j * arr[:, 1].astype(np.float64)
    elif arr.ndim == 1:
        w_c = arr.astype(np.complex128 if np.iscomplexobj(arr) else np.float64, copy=False)
    else:
        raise ValueError(f"weights must have shape (W,) or (W, 2), got {arr.shape}")
    return float(np.max(np.abs(w_c[::-1] - np.conj(w_c))))


def dinuc16_rc_conjugacy_error(weights_16: np.ndarray) -> float:
    """Compute ``max_a |w_{RC(a)} - conj(w_a)|`` for a 16-dinucleotide weight vector."""
    w = np.asarray(weights_16, dtype=np.complex128)
    if w.shape != (16,) or not np.all(np.isfinite(w)):
        raise ValueError(f"weights_16 must be finite with shape (16,), got {w.shape}")
    return float(np.max(np.abs(w[_RC_DINUC16_PERM] - np.conj(w))))


def assert_rc_conjugate(
    weights: np.ndarray,
    omega: float = OMEGA_10P3,
    *,
    tol: float = 1e-12,
) -> float:
    """Verify ``rc_conjugacy_error(weights, omega) <= tol``, raising ``ValueError`` otherwise."""
    err = rc_conjugacy_error(weights, omega=omega)
    if err > float(tol):
        raise ValueError(f"Spatial kernel violates RC conjugacy: max |w_{{-u}} - conj(w_u)| = {err:.3e} > {tol:.1e}")
    return err


def interpolate_half_base_complex(
    re_z: np.ndarray,
    im_z: np.ndarray,
    omega: float = OMEGA_10P3,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact zero-bias 2-point half-base complex propagation at ``d + 1/2``.

    Given integer-center coefficients ``z_d = re_z[..., d] + i * im_z[..., d]`` with
    phase convention ``z_{d+Delta} = exp(+i * omega * Delta) * z_d``, computes:
        ``z_{d+1/2}^{interp} = 0.5 * (z_d * exp(+i*omega/2) + z_{d+1} * exp(-i*omega/2))``
    for ``d = 0, ..., N - 2`` along the last axis, achieving ``0.000 deg`` phase bias
    and ``< 1e-15`` RC conjugacy under reflection across bond ``d + 1/2``.
    """
    w = _validate_omega(omega)
    re_arr = np.asarray(re_z, dtype=np.float64)
    im_arr = np.asarray(im_z, dtype=np.float64)
    if re_arr.shape != im_arr.shape or re_arr.ndim < 1 or re_arr.shape[-1] < 2:
        raise ValueError(
            f"re_z and im_z must have identical shape (..., N>=2), got {re_arr.shape} vs {im_arr.shape}"
        )
    half_c = math.cos(0.5 * w)
    half_s = math.sin(0.5 * w)
    re0, re1 = re_arr[..., :-1], re_arr[..., 1:]
    im0, im1 = im_arr[..., :-1], im_arr[..., 1:]
    re_half = 0.5 * ((re0 + re1) * half_c - (im0 - im1) * half_s)
    im_half = 0.5 * ((im0 + im1) * half_c + (re0 - re1) * half_s)
    return re_half, im_half


def propagate_complex_phase(
    re_z: np.ndarray | float,
    im_z: np.ndarray | float,
    delta_bp: np.ndarray | float,
    omega: float = OMEGA_10P3,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate ``z_c`` by ``delta_bp`` bases: ``z_{c + delta} = z_c * exp(+i * omega * delta)``."""
    w = _validate_omega(omega)
    re_arr = np.asarray(re_z, dtype=np.float64)
    im_arr = np.asarray(im_z, dtype=np.float64)
    if re_arr.shape != im_arr.shape:
        raise ValueError(f"re_z shape {re_arr.shape} != im_z shape {im_arr.shape}")
    ang = w * np.asarray(delta_bp, dtype=np.float64)
    c, s = np.cos(ang), np.sin(ang)
    return re_arr * c - im_arr * s, re_arr * s + im_arr * c


def orient_complex_to_strand(
    re_z: np.ndarray,
    im_z: np.ndarray,
    strand: int | str | np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Transform canonical-strand ``(re_z, im_z)`` to biological query strand ``s in {+1, -1}``."""
    re_arr = np.asarray(re_z, dtype=np.float64)
    im_arr = np.asarray(im_z, dtype=np.float64)
    if re_arr.shape != im_arr.shape:
        raise ValueError(f"re_z shape {re_arr.shape} != im_z shape {im_arr.shape}")
    if isinstance(strand, str):
        if strand not in ("+", "-"):
            raise ValueError(f"strand string must be '+' or '-', got {strand!r}")
        s_sign = 1.0 if strand == "+" else -1.0
        return re_arr.copy(), (im_arr * s_sign)
    s_arr = np.asarray(strand)
    if not np.all((s_arr == 1) | (s_arr == -1)):
        raise ValueError("Numeric strand must take values in {+1, -1}")
    return re_arr.copy(), im_arr * s_arr.astype(np.float64)
