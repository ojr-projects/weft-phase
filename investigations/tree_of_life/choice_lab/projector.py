"""Exact step-axis masked GLS harmonic projector for conditional site-choice analysis.

Implements the coordinate, masking, DPSS-weighted least squares, Nyquist-singularity,
strand-conjugacy, ambiguous-anchor offset propagation, and competitor-grid contracts
specified in `core_method_synthesis.md` (§1.2, §2A, §2C.3, §3) and
`docs/mega_investigation/RECOMMENDATIONS.md` (§2B).

Key design invariants (enforced without bare ``assert`` so ``python3 -O`` is safe):
1. True step-axis coordinates with ZERO base-averaging ``[1, 2, 1] / 4`` smoothing:
   - Integer-base centers (``is_half=False``, odd-length TSDs e.g. 9-bp Mu):
     ``L_base = 147`` bases at ``b in {-73, ..., +73}``, giving ``146`` dinucleotide
     steps at ``t in {-72.5, ..., +72.5}``.
   - Half-base centers (``is_half=True``, even-length TSDs e.g. 8-bp Hermes / 4-bp TTAA):
     ``L_base = 148`` bases at ``b in {-73.5, ..., +73.5}``, giving ``147`` dinucleotide
     steps at ``t in {-73, ..., +73}`` matching ``corduroy`` conventions.
2. Strict step-touching motif & missing-base exclusion: every dinucleotide step that
   touches ANY protected base OR ANY non-ACGT / out-of-contig base is discarded from
   the weighted least-squares support.
3. Full-window positive DPSS-0 taper (``NW=1.0, K=1``) cropped strictly to valid
   unmasked coordinates (never recomputed on gapped or truncated supports).
4. Exact Nyquist ``P = 2.0 bp`` (``f = 0.5 bp^-1``) handling using the single
   identifiable alternating column ``(-1)^step_idx`` beside ``[1, u, u^2]``.
5. Complex sign convention ``z = beta_cos - 1j * beta_sin`` matching frozen
   ``corduroy`` (``a - i*b``) bindings.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.signal.windows import dpss

# === Prespecified target frequency & corduroy scan-bin offset ===
F0_TARGET: float = 1.0 / 10.3
CORDUROY_NEAREST_F0: float = 0.5 * (1.0 / 10.6 + 1.0 / 10.0)
F0_VS_CORDUROY_DELTA: float = F0_TARGET - CORDUROY_NEAREST_F0

DEFAULT_WIN_BASES_INT: int = 147
DEFAULT_WIN_BASES_HALF: int = 148

# Prespecified Mu protected base spans around the 9-bp TSD center (base offset 0)
MU_MOTIF_SPAN_15BP: tuple[float, float] = (-7.0, 7.0)
MU_MOTIF_SPAN_17BP: tuple[float, float] = (-8.0, 8.0)
MU_MOTIF_SPAN_21BP: tuple[float, float] = (-10.0, 10.0)

STEP_CHANNELS: tuple[str, ...] = ("WW-SS", "TA-AT", "YR-RY")
BASE_CHANNELS: tuple[str, ...] = ("W-S",)
CHANNELS: tuple[str, ...] = ("WW-SS", "W-S", "TA-AT", "YR-RY")

# ASCII -> {0:A, 1:C, 2:G, 3:T, 4:other/missing}
BASE_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _val in (
    (ord("A"), 0),
    (ord("a"), 0),
    (ord("C"), 1),
    (ord("c"), 1),
    (ord("G"), 2),
    (ord("g"), 2),
    (ord("T"), 3),
    (ord("t"), 3),
):
    BASE_LUT[_ch] = _val

# Base complement LUT: A(0)<->T(3), C(1)<->G(2), missing(4)->4
COMPLEMENT_LUT: np.ndarray = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

# Mononucleotide W-S LUT (index 4 is missing -> 0.0, masked out separately)
WS_BASE_LUT: np.ndarray = np.array([1.0, -1.0, -1.0, 1.0, 0.0], dtype=np.float64)

# Dinucleotide index d = b0*4 + b1 (0..15; 16 = invalid/missing):
# AA=0, AC=1, AG=2, AT=3, CA=4, CC=5, CG=6, CT=7,
# GA=8, GC=9, GG=10, GT=11, TA=12, TC=13, TG=14, TT=15
WW_SS_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
for _idx in (0, 3, 12, 15):  # AA, AT, TA, TT
    WW_SS_LUT[_idx] = 1.0
for _idx in (5, 6, 9, 10):  # CC, CG, GC, GG
    WW_SS_LUT[_idx] = -1.0

TA_AT_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
TA_AT_LUT[12] = 1.0  # TA
TA_AT_LUT[3] = -1.0  # AT

YR_RY_LUT: np.ndarray = np.zeros(17, dtype=np.float64)
for _idx in (4, 6, 12, 14):  # CA, CG, TA, TG (YR)
    YR_RY_LUT[_idx] = 1.0
for _idx in (1, 3, 9, 11):  # AC, AT, GC, GT (RY)
    YR_RY_LUT[_idx] = -1.0

CHANNEL_LUTS: dict[str, np.ndarray] = {
    "WW-SS": WW_SS_LUT,
    "TA-AT": TA_AT_LUT,
    "YR-RY": YR_RY_LUT,
    "W-S": WS_BASE_LUT,
}


def _resolve_win_bases(is_half: bool, win_bases: int | None) -> int:
    if win_bases is None:
        return DEFAULT_WIN_BASES_HALF if is_half else DEFAULT_WIN_BASES_INT
    wb = int(win_bases)
    if wb < 8:
        raise ValueError(f"win_bases must be >= 8, got {wb}")
    if is_half and (wb % 2 != 0):
        raise ValueError(f"is_half=True requires an even win_bases (default 148), got {wb}")
    if (not is_half) and (wb % 2 == 0):
        raise ValueError(f"is_half=False requires an odd win_bases (default 147), got {wb}")
    return wb


def _validate_channel(channel: str) -> str:
    if channel not in CHANNEL_LUTS:
        raise ValueError(f"Unknown channel {channel!r}; expected one of {CHANNELS}")
    return channel


def _validate_strand(strand: str) -> str:
    if strand not in ("+", "-"):
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    return strand


def _coerce_freqs(freqs: np.ndarray | Sequence[float] | float) -> np.ndarray:
    arr = np.atleast_1d(np.asarray(freqs, dtype=np.float64))
    if arr.ndim != 1 or arr.size == 0:
        raise ValueError("freqs must be a non-empty 1D array or scalar")
    if not np.all(np.isfinite(arr)):
        raise ValueError("freqs must contain only finite values")
    if np.any(arr <= 0.0) or np.any(arr > 0.5 + 1e-12):
        raise ValueError(f"freqs must lie in (0, 0.5] bp^-1, got range [{arr.min()}, {arr.max()}]")
    return arr


@lru_cache(maxsize=64)
def _dpss0_cached(length: int, nw: float) -> tuple[float, ...]:
    if length < 2:
        raise ValueError(f"DPSS taper requires length >= 2, got {length}")
    if nw <= 0.0 or not math.isfinite(nw):
        raise ValueError(f"DPSS nw must be finite and > 0, got {nw}")
    w = np.asarray(dpss(length, nw, Kmax=1)[0], dtype=np.float64)
    if float(np.sum(w)) < 0.0:
        w = -w
    # Enforce exact theoretical even symmetry (J v_0 = v_0) removed by one-sided tridiagonal rounding
    w = 0.5 * (w + w[::-1])
    w = w / float(np.linalg.norm(w))
    if not np.all(w > 0.0):
        raise ValueError(f"Non-positive DPSS-0 weights encountered for length={length}, nw={nw}")
    return tuple(w.tolist())


def dpss0_taper(length: int, nw: float = 1.0) -> np.ndarray:
    """Return full-window strictly positive DPSS-0 (Slepian, K=1) taper of given length."""
    return np.asarray(_dpss0_cached(int(length), float(nw)), dtype=np.float64)


def base_coordinates(is_half: bool = False, win_bases: int | None = None) -> np.ndarray:
    """Signed base coordinates relative to the anchor midpoint (in bp).

    - ``is_half=False`` (default ``win_bases=147``): ``[-73, -72, ..., 0, ..., +73]``.
    - ``is_half=True`` (default ``win_bases=148``): ``[-73.5, -72.5, ..., -0.5, +0.5, ..., +73.5]``.
    """
    wb = _resolve_win_bases(is_half, win_bases)
    center_offset = 0.5 * (wb - 1)
    return np.arange(wb, dtype=np.float64) - center_offset


def step_coordinates(is_half: bool = False, win_bases: int | None = None) -> np.ndarray:
    """Signed dinucleotide step midpoint coordinates relative to the anchor midpoint (in bp).

    - ``is_half=False`` (``146`` steps): ``[-72.5, -71.5, ..., -0.5, +0.5, ..., +72.5]``.
    - ``is_half=True`` (``147`` steps): ``[-73.0, -72.0, ..., 0.0, ..., +73.0]``.
    """
    b = base_coordinates(is_half=is_half, win_bases=win_bases)
    return 0.5 * (b[:-1] + b[1:])


def axis_coordinates(
    channel: str = "WW-SS",
    is_half: bool = False,
    win_bases: int | None = None,
) -> np.ndarray:
    """Return native coordinate axis (step axis for dinucleotide channels; base axis for W-S)."""
    ch = _validate_channel(channel)
    if ch in BASE_CHANNELS:
        return base_coordinates(is_half=is_half, win_bases=win_bases)
    return step_coordinates(is_half=is_half, win_bases=win_bases)


def encode_sequence(seq: str | bytes | np.ndarray) -> np.ndarray:
    """Encode a 1D DNA sequence into uint8 codes ``{0:A, 1:C, 2:G, 3:T, 4:other}``."""
    if isinstance(seq, np.ndarray):
        if seq.ndim != 1:
            raise ValueError(f"Expected 1D encoded array, got shape {seq.shape}")
        if seq.dtype == np.uint8:
            return np.minimum(seq, np.uint8(4))
        raise ValueError(f"Expected uint8 encoded array, got dtype {seq.dtype}")
    if isinstance(seq, str):
        raw = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)
        return BASE_LUT[raw]
    if isinstance(seq, (bytes, bytearray)):
        raw = np.frombuffer(seq, dtype=np.uint8)
        return BASE_LUT[raw]
    raise TypeError(f"Unsupported sequence type: {type(seq)!r}")


def encode_sequences(seqs: Sequence[str] | np.ndarray) -> np.ndarray:
    """Encode equal-length DNA sequences into a 2D ``(N, L)`` uint8 array."""
    if isinstance(seqs, np.ndarray):
        if seqs.ndim != 2 or seqs.dtype != np.uint8:
            raise ValueError(f"Expected 2D uint8 array, got shape={seqs.shape}, dtype={seqs.dtype}")
        return np.minimum(seqs, np.uint8(4))
    n = len(seqs)
    if n == 0:
        return np.empty((0, 0), dtype=np.uint8)
    length = len(seqs[0])
    if any(len(s) != length for s in seqs):
        raise ValueError("All sequences in a batch must have identical length")
    raw = np.frombuffer("".join(seqs).encode("ascii", errors="replace"), dtype=np.uint8).reshape(n, length)
    return BASE_LUT[raw]


def reverse_complement_encoded(enc: np.ndarray) -> np.ndarray:
    """Reverse-complement a 1D ``(L,)`` or 2D ``(N, L)`` uint8-encoded sequence array."""
    arr = np.asarray(enc, dtype=np.uint8)
    if arr.ndim not in (1, 2):
        raise ValueError(f"Expected 1D or 2D encoded array, got shape {arr.shape}")
    clipped = np.minimum(arr, np.uint8(4))
    return COMPLEMENT_LUT[clipped[..., ::-1]]


def reverse_complement_sequence(seq: str) -> str:
    """Reverse-complement an ASCII DNA string (non-ACGT characters map to 'N')."""
    trans = str.maketrans("ACGTacgt", "TGCAtgca")
    out = []
    for ch in reversed(seq):
        if ch in "ACGTacgt":
            out.append(ch.translate(trans))
        else:
            out.append("N")
    return "".join(out)


def extract_window_around_center(
    contig: str | bytes | np.ndarray,
    center: int,
    *,
    is_half: bool = False,
    win_bases: int | None = None,
    strand: str = "+",
) -> np.ndarray:
    """Extract an encoded window around ``center`` with clean out-of-contig edge padding (code 4).

    Coordinate contract:
    - ``is_half=False`` (default ``win_bases=147``): 0-based anchor base is ``center``;
      extracts genomic slice ``[center - half, center + half + 1)`` where ``half = (win_bases - 1) // 2``.
    - ``is_half=True`` (default ``win_bases=148``): anchor midpoint lies at ``center + 0.5``
      between 0-based bases ``center`` and ``center + 1``; extracts genomic slice
      ``[center - (win_bases // 2 - 1), center + (win_bases // 2) + 1)``, which for
      ``win_bases=148`` is ``[center - 73, center + 75)`` matching ``corduroy``.
    - Out-of-contig positions (``< 0`` or ``>= len(contig)``) are encoded as ``4`` (missing),
      so edge-cropped steps are automatically dropped from the WLS support.
    - If ``strand == '-'``, returns the reverse-complement of the extracted window.
    """
    _validate_strand(strand)
    wb = _resolve_win_bases(is_half, win_bases)
    contig_enc = encode_sequence(contig)
    n_contig = contig_enc.size

    if is_half:
        start = int(center) - (wb // 2 - 1)
    else:
        start = int(center) - (wb // 2)
    stop = start + wb

    out = np.full(wb, 4, dtype=np.uint8)
    src_lo = max(0, start)
    src_hi = min(n_contig, stop)
    if src_lo < src_hi:
        dst_lo = src_lo - start
        dst_hi = dst_lo + (src_hi - src_lo)
        out[dst_lo:dst_hi] = contig_enc[src_lo:src_hi]

    if strand == "-":
        return reverse_complement_encoded(out)
    return out


def build_protected_base_mask(
    *,
    is_half: bool = False,
    win_bases: int | None = None,
    protected_base_span: tuple[float, float] | None = None,
    protected_base_offsets: Sequence[float] | None = None,
    protected_base_mask: np.ndarray | None = None,
    tol: float = 1e-9,
) -> np.ndarray:
    """Construct boolean protected-base mask (length ``win_bases``, ``True`` = protected/excluded).

    Combines (by logical OR) any supplied ``protected_base_span`` ``(lo, hi)`` inclusive in
    signed base coordinates, explicit ``protected_base_offsets``, and/or a boolean array
    ``protected_base_mask``. If all three are ``None``, returns an all-``False`` mask.
    """
    wb = _resolve_win_bases(is_half, win_bases)
    b_coords = base_coordinates(is_half=is_half, win_bases=wb)
    mask = np.zeros(wb, dtype=bool)

    if protected_base_span is not None:
        if len(protected_base_span) != 2:
            raise ValueError("protected_base_span must be a 2-tuple (lo, hi)")
        lo, hi = float(protected_base_span[0]), float(protected_base_span[1])
        if not (math.isfinite(lo) and math.isfinite(hi)) or lo > hi:
            raise ValueError(f"Invalid protected_base_span ({lo}, {hi}); require finite lo <= hi")
        mask |= (b_coords >= lo - tol) & (b_coords <= hi + tol)

    if protected_base_offsets is not None:
        for off in protected_base_offsets:
            off_f = float(off)
            if not math.isfinite(off_f):
                raise ValueError(f"Non-finite protected base offset: {off!r}")
            hits = np.abs(b_coords - off_f) <= tol
            if not np.any(hits):
                raise ValueError(
                    f"Protected base offset {off_f} does not match any base coordinate on "
                    f"is_half={is_half}, win_bases={wb} (range [{b_coords[0]}, {b_coords[-1]}])"
                )
            mask |= hits

    if protected_base_mask is not None:
        pm = np.asarray(protected_base_mask, dtype=bool)
        if pm.ndim != 1 or pm.size != wb:
            raise ValueError(
                f"protected_base_mask must be 1D of length {wb}, got shape {pm.shape}"
            )
        mask |= pm

    return mask


def reverse_protected_base_mask(protected_base_mask: np.ndarray) -> np.ndarray:
    """Return the strand-reversed protected base mask corresponding to ``b -> -b``."""
    pm = np.asarray(protected_base_mask, dtype=bool)
    if pm.ndim != 1:
        raise ValueError(f"protected_base_mask must be 1D, got shape {pm.shape}")
    return pm[::-1].copy()


def build_step_valid_mask(
    enc: np.ndarray,
    protected_base_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Boolean mask of valid dinucleotide steps: True iff neither touching base is protected or non-ACGT."""
    arr = np.asarray(enc, dtype=np.uint8)
    if arr.ndim not in (1, 2):
        raise ValueError(f"enc must be 1D or 2D, got shape {arr.shape}")
    wb = arr.shape[-1]
    if wb < 2:
        raise ValueError(f"Window must have >= 2 bases to form steps, got {wb}")
    base_ok = arr < 4
    if protected_base_mask is not None:
        pm = np.asarray(protected_base_mask, dtype=bool)
        if pm.ndim != 1 or pm.size != wb:
            raise ValueError(f"protected_base_mask length {pm.shape} != window length {wb}")
        base_ok = base_ok & (~pm)
    return base_ok[..., :-1] & base_ok[..., 1:]


def build_channel_signal_and_mask(
    enc: np.ndarray,
    channel: str = "WW-SS",
    protected_base_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact numeric channel signal and valid-coordinate mask (1D or 2D batch).

    - For dinucleotide channels (``WW-SS``, ``TA-AT``, ``YR-RY``): operates strictly on the
      step axis (length ``L_base - 1``). A step is valid iff BOTH of its bases are ``ACGT``
      and NEITHER base is protected.
    - For ``W-S``: operates on the native base axis (length ``L_base``). A base is valid iff
      it is ``ACGT`` and not protected.
    Invalid positions are zero-filled in ``signal`` and marked ``False`` in ``valid_mask``.
    """
    ch = _validate_channel(channel)
    arr = np.asarray(enc, dtype=np.uint8)
    if arr.ndim not in (1, 2):
        raise ValueError(f"enc must be 1D or 2D, got shape {arr.shape}")
    wb = arr.shape[-1]
    if protected_base_mask is not None:
        pm = np.asarray(protected_base_mask, dtype=bool)
        if pm.ndim != 1 or pm.size != wb:
            raise ValueError(f"protected_base_mask length {pm.shape} != window length {wb}")
    else:
        pm = None

    if ch in BASE_CHANNELS:
        valid = arr < 4
        if pm is not None:
            valid = valid & (~pm)
        clipped = np.where(valid, arr, np.uint8(4))
        sig = WS_BASE_LUT[clipped]
        return sig, valid

    valid = build_step_valid_mask(arr, protected_base_mask=pm)
    b0 = arr[..., :-1]
    b1 = arr[..., 1:]
    dinuc = np.where(valid, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    sig = CHANNEL_LUTS[ch][dinuc]
    return sig, valid


@dataclass(frozen=True)
class CompetitorGrid:
    """Prespecified target + off-band competitor frequency grid (zero omitted gaps)."""

    freqs: np.ndarray
    periods_bp: np.ndarray
    f0_index: int
    target_band_mask: np.ndarray
    offband_rival_mask: np.ndarray
    sideband_original_mask: np.ndarray
    gap_9_10_mask: np.ndarray
    gap_10p6_11p5_mask: np.ndarray
    coding_harmonic_mask: np.ndarray
    comb_harmonic_mask: np.ndarray
    categories: tuple[tuple[str, ...], ...]

    @property
    def n_freqs(self) -> int:
        return int(self.freqs.size)

    @property
    def offband_freqs(self) -> np.ndarray:
        return self.freqs[self.offband_rival_mask]

    @property
    def offband_indices(self) -> np.ndarray:
        return np.flatnonzero(self.offband_rival_mask)


def build_competitor_grid(
    *,
    n_on: int = 13,
    n_sb_high: int = 25,
    n_sb_low: int = 25,
    n_gap_9_10: int = 13,
    n_gap_10p6_11p5: int = 13,
    dedup_tol: float = 1e-12,
) -> CompetitorGrid:
    """Build the frozen prespecified target & rival frequency grid (`core_method_synthesis.md` §2C).

    Spans:
    - Target band ``[10.0, 10.6]`` bp (including exact ``F0_TARGET = 1 / 10.3`` bp^-1)
    - Original sidebands ``[7.5, 9.0]`` bp and ``[11.5, 13.5]`` bp
    - Previously omitted gaps ``[9.0, 10.0]`` bp and ``[10.6, 11.5]`` bp
    - Coding harmonics ``{2.0, 3.0, 6.0, 9.0}`` bp (``2.0 bp`` = exact Nyquist ``f = 0.5``;
      note that on half-integer step grids ``is_half=False`` such as odd-length 9-bp Maize
      *Mu* TSDs, ``cos(pi * t) === 0`` so ``2.0 bp`` is identically zero in the reflection-even
      1-df ``even_1df`` feature, yielding **76 live 1-df off-band rivals**; challenging
      ``2.0 bp`` there requires the oriented 2-df feature ``beta_sin``)
    - Comb harmonics ``{10.0, 15.0, 30.0}`` bp
    """
    for name, val in (
        ("n_on", n_on),
        ("n_sb_high", n_sb_high),
        ("n_sb_low", n_sb_low),
        ("n_gap_9_10", n_gap_9_10),
        ("n_gap_10p6_11p5", n_gap_10p6_11p5),
    ):
        if int(val) < 2:
            raise ValueError(f"{name} must be >= 2, got {val}")

    labeled_sets: list[tuple[str, np.ndarray]] = [
        ("target_f0", np.array([F0_TARGET], dtype=np.float64)),
        ("target_band", np.linspace(1.0 / 10.6, 1.0 / 10.0, int(n_on), dtype=np.float64)),
        ("sideband_high_7p5_9", np.linspace(1.0 / 9.0, 1.0 / 7.5, int(n_sb_high), dtype=np.float64)),
        ("sideband_low_11p5_13p5", np.linspace(1.0 / 13.5, 1.0 / 11.5, int(n_sb_low), dtype=np.float64)),
        ("gap_9_10", np.linspace(1.0 / 10.0, 1.0 / 9.0, int(n_gap_9_10), dtype=np.float64)),
        ("gap_10p6_11p5", np.linspace(1.0 / 11.5, 1.0 / 10.6, int(n_gap_10p6_11p5), dtype=np.float64)),
        (
            "coding_harmonic",
            np.array([1.0 / 9.0, 1.0 / 6.0, 1.0 / 3.0, 1.0 / 2.0], dtype=np.float64),
        ),
        (
            "comb_harmonic",
            np.array([1.0 / 30.0, 1.0 / 15.0, 1.0 / 10.0], dtype=np.float64),
        ),
    ]

    # Merge and deduplicate while preserving exact canonical frequencies and all category tags
    raw_entries: list[tuple[float, str]] = []
    for label, arr in labeled_sets:
        for f in arr.tolist():
            raw_entries.append((float(f), label))
    raw_entries.sort(key=lambda item: item[0])

    merged_freqs: list[float] = []
    merged_tags: list[set[str]] = []
    for f, label in raw_entries:
        if merged_freqs and abs(f - merged_freqs[-1]) <= dedup_tol:
            merged_tags[-1].add(label)
            if label == "target_f0":
                merged_freqs[-1] = F0_TARGET
        else:
            merged_freqs.append(f)
            merged_tags.append({label})

    freqs = np.asarray(merged_freqs, dtype=np.float64)
    periods_bp = 1.0 / freqs
    f_lo_target = 1.0 / 10.6 - 1e-12
    f_hi_target = 1.0 / 10.0 + 1e-12
    target_band_mask = (freqs >= f_lo_target) & (freqs <= f_hi_target)
    offband_rival_mask = ~target_band_mask

    sideband_original_mask = np.array(
        [("sideband_high_7p5_9" in t) or ("sideband_low_11p5_13p5" in t) for t in merged_tags],
        dtype=bool,
    )
    gap_9_10_mask = np.array(["gap_9_10" in t for t in merged_tags], dtype=bool)
    gap_10p6_11p5_mask = np.array(["gap_10p6_11p5" in t for t in merged_tags], dtype=bool)
    coding_harmonic_mask = np.array(["coding_harmonic" in t for t in merged_tags], dtype=bool)
    comb_harmonic_mask = np.array(["comb_harmonic" in t for t in merged_tags], dtype=bool)

    f0_hits = np.flatnonzero(np.abs(freqs - F0_TARGET) <= dedup_tol)
    if f0_hits.size != 1:
        raise RuntimeError(f"Expected exactly one F0_TARGET entry in competitor grid, found {f0_hits.size}")

    return CompetitorGrid(
        freqs=freqs,
        periods_bp=periods_bp,
        f0_index=int(f0_hits[0]),
        target_band_mask=target_band_mask,
        offband_rival_mask=offband_rival_mask,
        sideband_original_mask=sideband_original_mask,
        gap_9_10_mask=gap_9_10_mask,
        gap_10p6_11p5_mask=gap_10p6_11p5_mask,
        coding_harmonic_mask=coding_harmonic_mask,
        comb_harmonic_mask=comb_harmonic_mask,
        categories=tuple(tuple(sorted(t)) for t in merged_tags),
    )


@dataclass(frozen=True)
class ProjectionOperator:
    """Precomputed cropped-DPSS masked GLS linear operator for a fixed valid support mask."""

    t_coords: np.ndarray
    freqs: np.ndarray
    valid_mask: np.ndarray
    keep_idx: np.ndarray
    n_valid_steps: int
    is_half: bool
    channel: str
    taper: str
    nw: float
    is_nyquist: np.ndarray
    nyquist_parity: tuple[str, ...]
    expected_rank: np.ndarray
    rank: np.ndarray
    cond: np.ndarray
    valid: np.ndarray
    weights_cos: np.ndarray
    weights_sin: np.ndarray
    weights_complex: np.ndarray

    @property
    def n_freqs(self) -> int:
        return int(self.freqs.size)

    @property
    def l_axis(self) -> int:
        return int(self.t_coords.size)


@dataclass(frozen=True)
class ProjectionResult:
    """Structured output contract for a single-window (or offset-averaged) masked GLS projection."""

    valid: np.ndarray
    rank: np.ndarray
    cond: np.ndarray
    n_valid_steps: int
    beta_cos: np.ndarray
    beta_sin: np.ndarray
    z: np.ndarray
    freqs: np.ndarray
    is_nyquist: np.ndarray
    channel: str
    is_half: bool

    @property
    def all_valid(self) -> bool:
        return bool(np.all(self.valid))

    def even_1df(self) -> np.ndarray:
        """Reflection-even 1-df feature ``beta_cos`` (required when biological polarity is unknown).

        Note: at Nyquist ``P = 2.0 bp`` (``f = 0.5``) on half-integer step coordinates
        (``is_half=False``), ``cos(pi * t) === 0`` so ``beta_cos`` is structurally zero;
        use ``oriented_2df()`` (``beta_sin``) to challenge ``2.0 bp`` on half-integer grids.
        """
        return self.beta_cos.copy()

    def oriented_2df(self) -> np.ndarray:
        """Oriented 2-df feature ``[beta_cos, beta_sin]`` of shape ``(F, 2)``."""
        return np.stack([self.beta_cos, self.beta_sin], axis=-1)

    def amplitude(self) -> np.ndarray:
        """Harmonic amplitude ``|z| = sqrt(beta_cos^2 + beta_sin^2)``."""
        return np.abs(self.z)

    def phase_rad(self) -> np.ndarray:
        """Complex phase ``angle(z)`` in radians (``-phi`` for ``cos(2*pi*f*t - phi)``)."""
        return np.angle(self.z)


@dataclass(frozen=True)
class BatchProjectionResult:
    """Structured output contract for vectorized multi-window masked GLS projection."""

    valid: np.ndarray
    rank: np.ndarray
    cond: np.ndarray
    n_valid_steps: np.ndarray
    beta_cos: np.ndarray
    beta_sin: np.ndarray
    z: np.ndarray
    freqs: np.ndarray
    is_nyquist: np.ndarray
    channel: str
    is_half: bool
    n_fast_path: int
    n_fallback_masks: int

    def even_1df(self) -> np.ndarray:
        """Reflection-even 1-df matrix ``beta_cos`` of shape ``(N, F)``."""
        return self.beta_cos.copy()

    def oriented_2df(self) -> np.ndarray:
        """Oriented 2-df tensor ``[beta_cos, beta_sin]`` of shape ``(N, F, 2)``."""
        return np.stack([self.beta_cos, self.beta_sin], axis=-1)

    def amplitude(self) -> np.ndarray:
        return np.abs(self.z)

    def phase_rad(self) -> np.ndarray:
        return np.angle(self.z)


def extract_even_1df(result: ProjectionResult | BatchProjectionResult) -> np.ndarray:
    """Extract reflection-even 1-df score ``beta_cos`` (unoriented sites)."""
    return result.even_1df()


def extract_oriented_2df(result: ProjectionResult | BatchProjectionResult) -> np.ndarray:
    """Extract oriented 2-df score ``[beta_cos, beta_sin]`` (independently polarized sites)."""
    return result.oriented_2df()


def build_projection_operator(
    t_coords: np.ndarray,
    freqs: np.ndarray | Sequence[float] | float,
    valid_mask: np.ndarray | None = None,
    *,
    is_half: bool = False,
    channel: str = "WW-SS",
    taper: str = "dpss",
    nw: float = 1.0,
    min_valid_steps: int = 16,
    max_cond: float = 1e8,
    nyquist_tol: float = 1e-12,
    rcond: float | None = None,
) -> ProjectionOperator:
    """Precompute the cropped-DPSS masked GLS linear operator for a fixed support mask.

    Solves weighted least squares on valid unmasked coordinates ``t_m = t_coords[valid_mask]``:
    - Non-Nyquist ``f`` (``|f - 0.5| >= nyquist_tol``):
      weighted design ``A = diag(sqrt(w_norm)) @ [1, u, u^2, cos(2*pi*f*t_m), sin(2*pi*f*t_m)]``
      (``expected_rank = 5``).
    - Nyquist ``P = 2.0 bp`` (``|f - 0.5| < nyquist_tol``):
      weighted design ``A = diag(sqrt(w_norm)) @ [1, u, u^2, (-1)^step_idx]``
      (``expected_rank = 4``), mapping the single identifiable alternating coefficient onto
      ``beta_cos`` on integer grids (``sin(pi*t) = 0``) and ``beta_sin`` on half-integer
      grids (``cos(pi*t) = 0``; consequently, ``beta_cos`` / ``even_1df`` is identically zero
      at ``2.0 bp`` on ``is_half=False`` step grids, and oriented 2-df is required to
      challenge ``2.0 bp`` there).

    Rank and condition number are evaluated by thin SVD of ``A``. Any frequency failing
    ``n_valid_steps >= max(expected_rank, min_valid_steps)``, full rank, or
    ``cond <= max_cond`` is marked ``valid[fi] = False`` with zeroed operator weights.
    """
    tc = np.asarray(t_coords, dtype=np.float64)
    if tc.ndim != 1 or tc.size < 2:
        raise ValueError(f"t_coords must be 1D with length >= 2, got shape {tc.shape}")
    fr = _coerce_freqs(freqs)
    if int(min_valid_steps) < 5:
        raise ValueError(f"min_valid_steps must be >= 5, got {min_valid_steps}")
    if max_cond <= 1.0 or not math.isfinite(max_cond):
        raise ValueError(f"max_cond must be finite and > 1.0, got {max_cond}")

    l_axis = tc.size
    if valid_mask is None:
        vm = np.ones(l_axis, dtype=bool)
    else:
        vm = np.asarray(valid_mask, dtype=bool)
        if vm.ndim != 1 or vm.size != l_axis:
            raise ValueError(f"valid_mask shape {vm.shape} does not match t_coords length {l_axis}")

    keep_idx = np.flatnonzero(vm)
    m = int(keep_idx.size)
    nf = fr.size

    if taper == "dpss":
        w_full = dpss0_taper(l_axis, nw=nw)
    elif taper == "boxcar":
        w_full = np.ones(l_axis, dtype=np.float64)
    else:
        raise ValueError(f"Unknown taper {taper!r}; expected 'dpss' or 'boxcar'")

    is_nyquist = np.abs(fr - 0.5) < nyquist_tol
    expected_rank = np.where(is_nyquist, 4, 5).astype(np.int32)
    rank_arr = np.zeros(nf, dtype=np.int32)
    cond_arr = np.full(nf, np.inf, dtype=np.float64)
    valid_arr = np.zeros(nf, dtype=bool)
    weights_cos = np.zeros((l_axis, nf), dtype=np.float64)
    weights_sin = np.zeros((l_axis, nf), dtype=np.float64)
    nyquist_parity_list: list[str] = ["none"] * nf

    if m == 0:
        return ProjectionOperator(
            t_coords=tc,
            freqs=fr,
            valid_mask=vm.copy(),
            keep_idx=keep_idx,
            n_valid_steps=0,
            is_half=bool(is_half),
            channel=str(channel),
            taper=str(taper),
            nw=float(nw),
            is_nyquist=is_nyquist,
            nyquist_parity=tuple(nyquist_parity_list),
            expected_rank=expected_rank,
            rank=rank_arr,
            cond=cond_arr,
            valid=valid_arr,
            weights_cos=weights_cos,
            weights_sin=weights_sin,
            weights_complex=weights_cos - 1j * weights_sin,
        )

    w_m = w_full[keep_idx]
    if np.any(w_m <= 0.0):
        raise ValueError("Cropped taper weights must be strictly positive")
    w_norm = w_m / float(np.sum(w_m))
    sqw = np.sqrt(w_norm)

    t_scale = max(float(np.max(np.abs(tc))), 1.0)
    t_m = tc[keep_idx]
    u_m = t_m / t_scale
    poly_w = np.column_stack([np.ones(m, dtype=np.float64), u_m, u_m * u_m]) * sqw[:, None]

    # Orthonormal basis for weighted quadratic drift [1, u, u^2] (Frisch-Waugh-Lovell)
    q_poly: np.ndarray | None = None
    if m >= 3:
        q_cand, r_cand = np.linalg.qr(poly_w, mode="reduced")
        r_diag = np.abs(np.diag(r_cand))
        if r_diag.size == 3 and float(np.min(r_diag)) > 0.0:
            q_poly = q_cand

    # Alternating column (-1)^step_idx for Nyquist f = 0.5
    alt_m = np.where((keep_idx & 1) == 0, 1.0, -1.0)
    unit_spaced = bool(np.allclose(np.diff(tc), 1.0, atol=1e-12))
    t0 = float(tc[0])
    t0_frac = abs(t0 - round(t0))

    eps = float(np.finfo(np.float64).eps)

    for fi in range(nf):
        f = float(fr[fi])
        nyq = bool(is_nyquist[fi])
        p_cols = int(expected_rank[fi])

        if nyq:
            if not unit_spaced:
                raise ValueError("Nyquist f=0.5 alternating column requires unit-spaced t_coords")
            trig_w = (alt_m * sqw)[:, None]
            design_w = np.column_stack([poly_w, trig_w])
            if t0_frac < 1e-9:
                nyquist_parity_list[fi] = "even"
                nyq_cos_scale = 1.0 if (int(round(t0)) % 2 == 0) else -1.0
                nyq_sin_scale = 0.0
            elif abs(t0_frac - 0.5) < 1e-9:
                nyquist_parity_list[fi] = "odd"
                nyq_cos_scale = 0.0
                nyq_sin_scale = float(np.sign(np.sin(np.pi * t0)))
            else:
                nyquist_parity_list[fi] = "mixed"
                nyq_cos_scale = float(math.cos(math.pi * t0))
                nyq_sin_scale = float(math.sin(math.pi * t0))
        else:
            ang = 2.0 * np.pi * f * t_m
            trig_w = np.column_stack([np.cos(ang) * sqw, np.sin(ang) * sqw])
            design_w = np.column_stack([poly_w, trig_w])
            nyq_cos_scale = 0.0
            nyq_sin_scale = 0.0

        # Full-design SVD for exact rank & condition number diagnostics
        s_vals = np.linalg.svd(design_w, full_matrices=False, compute_uv=False)
        s0 = float(s_vals[0]) if s_vals.size > 0 else 0.0
        tol_sv = (rcond * s0) if (rcond is not None) else (max(m, p_cols) * eps * s0)
        rk = int(np.sum(s_vals > tol_sv)) if s0 > 0.0 else 0
        rank_arr[fi] = rk

        if s_vals.size == p_cols and s_vals[-1] > 0.0:
            cond = float(s0 / float(s_vals[-1]))
        else:
            cond = float("inf")
        cond_arr[fi] = cond

        if (
            (q_poly is None)
            or (m < max(p_cols, int(min_valid_steps)))
            or (rk < p_cols)
            or (not math.isfinite(cond))
            or (cond > max_cond)
        ):
            valid_arr[fi] = False
            continue

        # Frisch-Waugh-Lovell projection with two-pass re-orthogonalization against [1, u, u^2]
        c_perp = trig_w - q_poly @ (q_poly.T @ trig_w)
        c_perp = c_perp - q_poly @ (q_poly.T @ c_perp)
        u_c, s_c, vt_c = np.linalg.svd(c_perp, full_matrices=False)
        if s_c.size != trig_w.shape[1] or float(s_c[-1]) <= tol_sv:
            valid_arr[fi] = False
            continue

        valid_arr[fi] = True
        # Rows of (c_perp^+ * sqw): shape (k_trig, m)
        w_trig = ((vt_c.T / s_c[None, :]) @ u_c.T) * sqw[None, :]
        if nyq:
            w_alt = w_trig[0]
            weights_cos[keep_idx, fi] = nyq_cos_scale * w_alt
            weights_sin[keep_idx, fi] = nyq_sin_scale * w_alt
        else:
            weights_cos[keep_idx, fi] = w_trig[0]
            weights_sin[keep_idx, fi] = w_trig[1]

    weights_complex = weights_cos - 1j * weights_sin
    return ProjectionOperator(
        t_coords=tc,
        freqs=fr,
        valid_mask=vm.copy(),
        keep_idx=keep_idx,
        n_valid_steps=m,
        is_half=bool(is_half),
        channel=str(channel),
        taper=str(taper),
        nw=float(nw),
        is_nyquist=is_nyquist,
        nyquist_parity=tuple(nyquist_parity_list),
        expected_rank=expected_rank,
        rank=rank_arr,
        cond=cond_arr,
        valid=valid_arr,
        weights_cos=weights_cos,
        weights_sin=weights_sin,
        weights_complex=weights_complex,
    )


def project_signal(
    signal: np.ndarray,
    t_coords: np.ndarray,
    freqs: np.ndarray | Sequence[float] | float = (F0_TARGET,),
    valid_mask: np.ndarray | None = None,
    *,
    is_half: bool = False,
    channel: str = "custom",
    taper: str = "dpss",
    nw: float = 1.0,
    min_valid_steps: int = 16,
    max_cond: float = 1e8,
    operator: ProjectionOperator | None = None,
) -> ProjectionResult:
    """Project an arbitrary 1D numeric signal on ``t_coords`` using cropped-DPSS masked GLS."""
    y = np.asarray(signal, dtype=np.float64)
    tc = np.asarray(t_coords, dtype=np.float64)
    if y.ndim != 1 or y.size != tc.size:
        raise ValueError(f"signal shape {y.shape} must match 1D t_coords length {tc.size}")

    finite_mask = np.isfinite(y)
    if valid_mask is None:
        eff_mask = finite_mask
    else:
        vm = np.asarray(valid_mask, dtype=bool)
        if vm.ndim != 1 or vm.size != tc.size:
            raise ValueError(f"valid_mask shape {vm.shape} must match t_coords length {tc.size}")
        eff_mask = vm & finite_mask

    if operator is None:
        op = build_projection_operator(
            tc,
            freqs,
            valid_mask=eff_mask,
            is_half=is_half,
            channel=channel,
            taper=taper,
            nw=nw,
            min_valid_steps=min_valid_steps,
            max_cond=max_cond,
        )
    else:
        if operator.l_axis != tc.size or not np.array_equal(operator.valid_mask, eff_mask):
            raise ValueError("Supplied operator does not match signal length or effective valid_mask")
        op = operator

    y_clean = np.where(eff_mask, y, 0.0)
    if op.keep_idx.size > 0:
        y_k = y_clean[op.keep_idx]
        b_cos = y_k @ op.weights_cos[op.keep_idx, :]
        b_sin = y_k @ op.weights_sin[op.keep_idx, :]
    else:
        b_cos = np.zeros(op.n_freqs, dtype=np.float64)
        b_sin = np.zeros(op.n_freqs, dtype=np.float64)

    b_cos = np.where(op.valid, b_cos, np.nan)
    b_sin = np.where(op.valid, b_sin, np.nan)
    z = np.where(op.valid, b_cos - 1j * b_sin, complex(np.nan, np.nan))

    return ProjectionResult(
        valid=op.valid.copy(),
        rank=op.rank.copy(),
        cond=op.cond.copy(),
        n_valid_steps=op.n_valid_steps,
        beta_cos=b_cos,
        beta_sin=b_sin,
        z=z,
        freqs=op.freqs.copy(),
        is_nyquist=op.is_nyquist.copy(),
        channel=op.channel,
        is_half=op.is_half,
    )


def project_window(
    seq: str | bytes | np.ndarray,
    freqs: np.ndarray | Sequence[float] | float = (F0_TARGET,),
    *,
    channel: str = "WW-SS",
    is_half: bool = False,
    strand: str = "+",
    protected_base_span: tuple[float, float] | None = MU_MOTIF_SPAN_15BP,
    protected_base_offsets: Sequence[float] | None = None,
    protected_base_mask: np.ndarray | None = None,
    taper: str = "dpss",
    nw: float = 1.0,
    min_valid_steps: int = 16,
    max_cond: float = 1e8,
) -> ProjectionResult:
    """Project a single oriented sequence window (``147`` bases for ``is_half=False``, ``148`` for ``is_half=True``).

    When ``strand == '-'``, ``seq`` is reverse-complemented BEFORE applying the protected
    base mask (so ``protected_base_span`` / ``protected_base_mask`` are always expressed in
    the oriented biological frame of the site).
    """
    ch = _validate_channel(channel)
    _validate_strand(strand)
    enc = encode_sequence(seq)
    wb = _resolve_win_bases(is_half, int(enc.size))
    if strand == "-":
        enc = reverse_complement_encoded(enc)

    prot_mask = build_protected_base_mask(
        is_half=is_half,
        win_bases=wb,
        protected_base_span=protected_base_span,
        protected_base_offsets=protected_base_offsets,
        protected_base_mask=protected_base_mask,
    )
    sig, valid_mask = build_channel_signal_and_mask(enc, channel=ch, protected_base_mask=prot_mask)
    t_coords = axis_coordinates(channel=ch, is_half=is_half, win_bases=wb)
    return project_signal(
        sig,
        t_coords,
        freqs,
        valid_mask=valid_mask,
        is_half=is_half,
        channel=ch,
        taper=taper,
        nw=nw,
        min_valid_steps=min_valid_steps,
        max_cond=max_cond,
    )


def project_ambiguous_offsets(
    contig: str | bytes | np.ndarray,
    center: int,
    offset_probs: Sequence[tuple[float, float]],
    freqs: np.ndarray | Sequence[float] | float = (F0_TARGET,),
    *,
    channel: str = "WW-SS",
    is_half: bool = False,
    strand: str = "+",
    protected_base_span: tuple[float, float] | None = MU_MOTIF_SPAN_15BP,
    protected_base_offsets: Sequence[float] | None = None,
    protected_base_mask: np.ndarray | None = None,
    win_bases: int | None = None,
    taper: str = "dpss",
    nw: float = 1.0,
    min_valid_steps: int = 16,
    max_cond: float = 1e8,
    normalize: bool = False,
) -> ProjectionResult:
    """Propagate an anchor offset distribution ``{(d_k, p_k)}`` linearly through the projection.

    Each offset ``d_k`` (in bp, integer or half-integer) shifts the anchor in the site's
    oriented coordinate frame (``+d_k`` on ``'+'`` strand, ``-d_k`` in genomic coordinates on
    ``'-'`` strand). To prevent any base protected under one active offset from leaking into
    the unmasked flank of another offset, this function computes the **genomic union of
    protected bases across all active offsets (``p_k > 0``)** and masks that entire union
    inside EVERY offset window before averaging ``sum_k p_k * z_k`` (equivalently
    ``sum_k p_k * beta_cos_k`` and ``sum_k p_k * beta_sin_k``).
    """
    ch = _validate_channel(channel)
    _validate_strand(strand)
    fr = _coerce_freqs(freqs)

    if len(offset_probs) == 0:
        raise ValueError("offset_probs must be non-empty")

    offsets: list[float] = []
    probs: list[float] = []
    for item in offset_probs:
        if len(item) != 2:
            raise ValueError("Each element of offset_probs must be a (offset_bp, prob) 2-tuple")
        d_k, p_k = float(item[0]), float(item[1])
        if not (math.isfinite(d_k) and math.isfinite(p_k)):
            raise ValueError(f"Non-finite (offset, prob): ({d_k}, {p_k})")
        if p_k < 0.0:
            raise ValueError(f"Negative probability in offset_probs: {p_k}")
        # Require integer or half-integer offset
        if abs(2.0 * d_k - round(2.0 * d_k)) > 1e-9:
            raise ValueError(f"Offset d_k={d_k} must be an integer or half-integer number of bp")
        offsets.append(d_k)
        probs.append(p_k)

    p_sum = float(sum(probs))
    if p_sum <= 0.0:
        raise ValueError("Sum of probabilities in offset_probs must be > 0")
    if normalize:
        probs = [p / p_sum for p in probs]
    elif abs(p_sum - 1.0) > 1e-6:
        raise ValueError(f"offset_probs probabilities sum to {p_sum}, expected 1.0 (or pass normalize=True)")

    contig_enc = encode_sequence(contig)
    nominal_coord = float(center) + (0.5 if is_half else 0.0)
    dir_sign = 1.0 if strand == "+" else -1.0

    # Pass 1: resolve every active offset (p_k > 0) and collect the genomic union of
    # all bases protected under ANY active offset so no protected motif base leaks.
    active_specs: list[tuple[float, float, int, bool, int, np.ndarray]] = []
    union_protected_genomic: set[int] = set()
    for d_k, p_k in zip(offsets, probs):
        if p_k == 0.0:
            continue
        eff_coord = nominal_coord + dir_sign * d_k
        twice = int(round(2.0 * eff_coord))
        is_half_k = (twice % 2) != 0
        center_k = (twice - 1) // 2 if is_half_k else (twice // 2)

        wb_k = win_bases
        if wb_k is not None:
            # If mixing integer/half offsets with an explicit win_bases, enforce parity cleanly
            if is_half_k and (wb_k % 2 != 0):
                wb_k = wb_k + 1
            elif (not is_half_k) and (wb_k % 2 == 0):
                wb_k = wb_k - 1
        wb_resolved = _resolve_win_bases(is_half_k, wb_k)

        prot_mask_k = build_protected_base_mask(
            is_half=is_half_k,
            win_bases=wb_resolved,
            protected_base_span=protected_base_span,
            protected_base_offsets=protected_base_offsets,
            protected_base_mask=protected_base_mask,
        )
        start_k = center_k - (wb_resolved // 2 - 1) if is_half_k else center_k - (wb_resolved // 2)
        if strand == "+":
            genomic_coords_k = start_k + np.arange(wb_resolved, dtype=np.int64)
        else:
            genomic_coords_k = (start_k + wb_resolved - 1) - np.arange(wb_resolved, dtype=np.int64)

        union_protected_genomic.update(genomic_coords_k[prot_mask_k].tolist())
        active_specs.append((d_k, p_k, center_k, is_half_k, wb_resolved, genomic_coords_k))

    sorted_union = np.array(sorted(union_protected_genomic), dtype=np.int64)

    nf = fr.size
    acc_cos = np.zeros(nf, dtype=np.float64)
    acc_sin = np.zeros(nf, dtype=np.float64)
    comb_valid = np.ones(nf, dtype=bool)
    comb_rank = np.full(nf, 10**9, dtype=np.int32)
    comb_cond = np.zeros(nf, dtype=np.float64)
    min_steps = 10**9
    is_nyq = np.abs(fr - 0.5) < 1e-12

    # Pass 2: project each active offset window using the shared genomic union mask.
    for _, p_k, center_k, is_half_k, wb_resolved, genomic_coords_k in active_specs:
        win_k = extract_window_around_center(
            contig_enc,
            center_k,
            is_half=is_half_k,
            win_bases=wb_resolved,
            strand=strand,
        )
        union_mask_k = (
            np.isin(genomic_coords_k, sorted_union)
            if sorted_union.size > 0
            else np.zeros(wb_resolved, dtype=bool)
        )
        res_k = project_window(
            win_k,
            fr,
            channel=ch,
            is_half=is_half_k,
            strand="+",  # already oriented by extract_window_around_center
            protected_base_span=None,
            protected_base_offsets=None,
            protected_base_mask=union_mask_k,
            taper=taper,
            nw=nw,
            min_valid_steps=min_valid_steps,
            max_cond=max_cond,
        )
        comb_valid &= res_k.valid
        comb_rank = np.minimum(comb_rank, res_k.rank)
        comb_cond = np.maximum(comb_cond, res_k.cond)
        min_steps = min(min_steps, res_k.n_valid_steps)
        acc_cos += p_k * np.where(res_k.valid, res_k.beta_cos, 0.0)
        acc_sin += p_k * np.where(res_k.valid, res_k.beta_sin, 0.0)

    b_cos = np.where(comb_valid, acc_cos, np.nan)
    b_sin = np.where(comb_valid, acc_sin, np.nan)
    z = np.where(comb_valid, b_cos - 1j * b_sin, complex(np.nan, np.nan))
    if min_steps == 10**9:
        min_steps = 0
        comb_rank[:] = 0

    return ProjectionResult(
        valid=comb_valid,
        rank=comb_rank,
        cond=comb_cond,
        n_valid_steps=int(min_steps),
        beta_cos=b_cos,
        beta_sin=b_sin,
        z=z,
        freqs=fr.copy(),
        is_nyquist=is_nyq,
        channel=ch,
        is_half=bool(is_half),
    )


class BatchProjector:
    """Vectorized masked GLS projector caching weighted pseudo-inverses by exact support mask.

    Designed for fast single-threaded ``DEV`` tile scanning across thousands of candidate
    windows sharing a common protected base mask. Windows with zero missing bases outside the
    protected span use a single precomputed BLAS GEMM; any window with missing/out-of-contig
    bases in the unmasked flank is grouped by its exact support mask and solved with an exact
    cached cropped-DPSS operator.
    """

    def __init__(
        self,
        freqs: np.ndarray | Sequence[float] | float = (F0_TARGET,),
        *,
        channel: str = "WW-SS",
        is_half: bool = False,
        win_bases: int | None = None,
        protected_base_span: tuple[float, float] | None = MU_MOTIF_SPAN_15BP,
        protected_base_offsets: Sequence[float] | None = None,
        protected_base_mask: np.ndarray | None = None,
        taper: str = "dpss",
        nw: float = 1.0,
        min_valid_steps: int = 16,
        max_cond: float = 1e8,
        max_cached_fallback_masks: int = 256,
    ) -> None:
        self.channel: str = _validate_channel(channel)
        self.is_half: bool = bool(is_half)
        self.win_bases: int = _resolve_win_bases(self.is_half, win_bases)
        self.freqs: np.ndarray = _coerce_freqs(freqs)
        self.taper: str = str(taper)
        self.nw: float = float(nw)
        self.min_valid_steps: int = int(min_valid_steps)
        self.max_cond: float = float(max_cond)
        self.max_cached_fallback_masks: int = int(max_cached_fallback_masks)

        self.protected_base_mask: np.ndarray = build_protected_base_mask(
            is_half=self.is_half,
            win_bases=self.win_bases,
            protected_base_span=protected_base_span,
            protected_base_offsets=protected_base_offsets,
            protected_base_mask=protected_base_mask,
        )
        self.t_coords: np.ndarray = axis_coordinates(
            channel=self.channel, is_half=self.is_half, win_bases=self.win_bases
        )
        # Canonical valid mask assumes all bases outside protected_base_mask are valid ACGT
        all_acgt = np.zeros(self.win_bases, dtype=np.uint8)
        _, canonical_valid = build_channel_signal_and_mask(
            all_acgt, channel=self.channel, protected_base_mask=self.protected_base_mask
        )
        self.canonical_valid_mask: np.ndarray = canonical_valid
        self.canonical_operator: ProjectionOperator = build_projection_operator(
            self.t_coords,
            self.freqs,
            valid_mask=self.canonical_valid_mask,
            is_half=self.is_half,
            channel=self.channel,
            taper=self.taper,
            nw=self.nw,
            min_valid_steps=self.min_valid_steps,
            max_cond=self.max_cond,
        )
        self._fallback_cache: dict[bytes, ProjectionOperator] = {}

    def _get_fallback_operator(self, valid_mask: np.ndarray) -> ProjectionOperator:
        key = valid_mask.tobytes()
        op = self._fallback_cache.get(key)
        if op is None:
            op = build_projection_operator(
                self.t_coords,
                self.freqs,
                valid_mask=valid_mask,
                is_half=self.is_half,
                channel=self.channel,
                taper=self.taper,
                nw=self.nw,
                min_valid_steps=self.min_valid_steps,
                max_cond=self.max_cond,
            )
            if len(self._fallback_cache) < self.max_cached_fallback_masks:
                self._fallback_cache[key] = op
        return op

    def project_windows(
        self,
        windows: Sequence[str] | np.ndarray,
        *,
        strands: Sequence[str] | None = None,
    ) -> BatchProjectionResult:
        """Project a batch of equal-length windows (strings or 2D ``(N, win_bases)`` uint8 array)."""
        enc = encode_sequences(windows)
        n = int(enc.shape[0])
        nf = int(self.freqs.size)
        if n == 0:
            return BatchProjectionResult(
                valid=np.empty((0, nf), dtype=bool),
                rank=np.empty((0, nf), dtype=np.int32),
                cond=np.empty((0, nf), dtype=np.float64),
                n_valid_steps=np.empty((0,), dtype=np.int32),
                beta_cos=np.empty((0, nf), dtype=np.float64),
                beta_sin=np.empty((0, nf), dtype=np.float64),
                z=np.empty((0, nf), dtype=np.complex128),
                freqs=self.freqs.copy(),
                is_nyquist=self.canonical_operator.is_nyquist.copy(),
                channel=self.channel,
                is_half=self.is_half,
                n_fast_path=0,
                n_fallback_masks=0,
            )

        if int(enc.shape[1]) != self.win_bases:
            raise ValueError(
                f"Window width {enc.shape[1]} does not match projector win_bases={self.win_bases}"
            )

        if strands is not None:
            if len(strands) != n:
                raise ValueError(f"strands length {len(strands)} != batch size {n}")
            enc = enc.copy()
            minus_idx = [i for i, s in enumerate(strands) if _validate_strand(s) == "-"]
            if minus_idx:
                enc[minus_idx] = reverse_complement_encoded(enc[minus_idx])

        sig, valid_masks = build_channel_signal_and_mask(
            enc, channel=self.channel, protected_base_mask=self.protected_base_mask
        )

        out_valid = np.zeros((n, nf), dtype=bool)
        out_rank = np.zeros((n, nf), dtype=np.int32)
        out_cond = np.full((n, nf), np.inf, dtype=np.float64)
        out_nsteps = np.zeros(n, dtype=np.int32)
        out_cos = np.full((n, nf), np.nan, dtype=np.float64)
        out_sin = np.full((n, nf), np.nan, dtype=np.float64)
        out_z = np.full((n, nf), complex(np.nan, np.nan), dtype=np.complex128)

        can_op = self.canonical_operator
        can_keep = can_op.keep_idx
        # Fast path: every canonical unmasked position is valid in the window
        is_fast = np.all(valid_masks[:, can_keep], axis=1) if can_keep.size > 0 else np.ones(n, dtype=bool)
        fast_idx = np.flatnonzero(is_fast)
        slow_idx = np.flatnonzero(~is_fast)

        if fast_idx.size > 0:
            if can_keep.size > 0:
                y_fast = sig[fast_idx][:, can_keep]
                bc = y_fast @ can_op.weights_cos[can_keep, :]
                bs = y_fast @ can_op.weights_sin[can_keep, :]
            else:
                bc = np.zeros((fast_idx.size, nf), dtype=np.float64)
                bs = np.zeros((fast_idx.size, nf), dtype=np.float64)
            v_row = can_op.valid[None, :]
            out_valid[fast_idx] = can_op.valid
            out_rank[fast_idx] = can_op.rank
            out_cond[fast_idx] = can_op.cond
            out_nsteps[fast_idx] = can_op.n_valid_steps
            out_cos[fast_idx] = np.where(v_row, bc, np.nan)
            out_sin[fast_idx] = np.where(v_row, bs, np.nan)
            out_z[fast_idx] = np.where(v_row, bc - 1j * bs, complex(np.nan, np.nan))

        # Group fallback rows by identical support mask to amortize SVD builds
        fallback_groups: dict[bytes, list[int]] = {}
        for ri in slow_idx.tolist():
            k = valid_masks[ri].tobytes()
            fallback_groups.setdefault(k, []).append(ri)

        for rows in fallback_groups.values():
            r_arr = np.asarray(rows, dtype=np.intp)
            op = self._get_fallback_operator(valid_masks[rows[0]])
            keep = op.keep_idx
            if keep.size > 0:
                y_sub = sig[r_arr][:, keep]
                bc = y_sub @ op.weights_cos[keep, :]
                bs = y_sub @ op.weights_sin[keep, :]
            else:
                bc = np.zeros((r_arr.size, nf), dtype=np.float64)
                bs = np.zeros((r_arr.size, nf), dtype=np.float64)
            v_row = op.valid[None, :]
            out_valid[r_arr] = op.valid
            out_rank[r_arr] = op.rank
            out_cond[r_arr] = op.cond
            out_nsteps[r_arr] = op.n_valid_steps
            out_cos[r_arr] = np.where(v_row, bc, np.nan)
            out_sin[r_arr] = np.where(v_row, bs, np.nan)
            out_z[r_arr] = np.where(v_row, bc - 1j * bs, complex(np.nan, np.nan))

        return BatchProjectionResult(
            valid=out_valid,
            rank=out_rank,
            cond=out_cond,
            n_valid_steps=out_nsteps,
            beta_cos=out_cos,
            beta_sin=out_sin,
            z=out_z,
            freqs=self.freqs.copy(),
            is_nyquist=can_op.is_nyquist.copy(),
            channel=self.channel,
            is_half=self.is_half,
            n_fast_path=int(fast_idx.size),
            n_fallback_masks=len(fallback_groups),
        )

    def project_contig_centers(
        self,
        contig: str | bytes | np.ndarray,
        centers: Sequence[int] | np.ndarray,
        *,
        strands: Sequence[str] | None = None,
    ) -> BatchProjectionResult:
        """Extract windows around ``centers`` on ``contig`` (with edge cropping) and batch-project."""
        c_arr = np.asarray(centers, dtype=np.int64)
        if c_arr.ndim != 1:
            raise ValueError(f"centers must be 1D, got shape {c_arr.shape}")
        n = int(c_arr.size)
        if n == 0:
            return self.project_windows(np.empty((0, self.win_bases), dtype=np.uint8))
        if strands is not None and len(strands) != n:
            raise ValueError(f"strands length {len(strands)} != centers length {n}")

        contig_enc = encode_sequence(contig)
        n_contig = int(contig_enc.size)
        wb = self.win_bases
        left_shift = (wb // 2 - 1) if self.is_half else (wb // 2)
        starts = c_arr - left_shift
        in_bounds = (starts >= 0) & (starts + wb <= n_contig)

        enc_batch = np.full((n, wb), 4, dtype=np.uint8)
        ib_idx = np.flatnonzero(in_bounds)
        if ib_idx.size > 0:
            # Vectorized gather for all strictly in-bounds windows
            offsets = np.arange(wb, dtype=np.int64)[None, :]
            enc_batch[ib_idx] = contig_enc[starts[ib_idx, None] + offsets]

        oob_idx = np.flatnonzero(~in_bounds)
        for idx in oob_idx.tolist():
            enc_batch[idx] = extract_window_around_center(
                contig_enc,
                int(c_arr[idx]),
                is_half=self.is_half,
                win_bases=wb,
                strand="+",
            )

        return self.project_windows(enc_batch, strands=strands)


def project_batch(
    windows: Sequence[str] | np.ndarray,
    freqs: np.ndarray | Sequence[float] | float = (F0_TARGET,),
    *,
    channel: str = "WW-SS",
    is_half: bool = False,
    strands: Sequence[str] | None = None,
    protected_base_span: tuple[float, float] | None = MU_MOTIF_SPAN_15BP,
    protected_base_offsets: Sequence[float] | None = None,
    protected_base_mask: np.ndarray | None = None,
    taper: str = "dpss",
    nw: float = 1.0,
    min_valid_steps: int = 16,
    max_cond: float = 1e8,
) -> BatchProjectionResult:
    """Convenience wrapper projecting a batch of equal-length windows via ``BatchProjector``."""
    enc = encode_sequences(windows)
    wb = int(enc.shape[1]) if enc.shape[0] > 0 else _resolve_win_bases(is_half, None)
    proj = BatchProjector(
        freqs,
        channel=channel,
        is_half=is_half,
        win_bases=wb,
        protected_base_span=protected_base_span,
        protected_base_offsets=protected_base_offsets,
        protected_base_mask=protected_base_mask,
        taper=taper,
        nw=nw,
        min_valid_steps=min_valid_steps,
        max_cond=max_cond,
    )
    return proj.project_windows(enc, strands=strands)
