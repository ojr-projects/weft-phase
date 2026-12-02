"""WEFT-Phase Stage-1 DSP core (Python/NumPy/SciPy prototype; ZERO Rust forks).

Implements ROADMAP.md §2-§3 and splits/SPLIT_PROTOCOL.md §1-§2 verbatim:
- VAULT_FINAL exclusion guard (call as first statement in every parser loop)
- 4 a priori biophysical channels (W-S, WW-SS, TA-AT, YR-RY) + per-window quadratic detrending
- S1(f) (L=147/146, NW=1.0, K=1) & S_cross(f) (W=67, g=12, NW=1.0, K=1)
- Exact narrowband R_nb & delta_nb on registered ON / SB frequency grids
- Split-window cross-fit (Rayleigh-bias control) & synonymous-codon permutation
- Baseline M0 (12-feature composition cubic + distinct 3-mers), M_per, M_acf, M_scross
- Greedy score-ranked direct spacing thinning (D_min = max(200, L_ACF))
"""
from __future__ import annotations

import numpy as np
from scipy.signal.windows import dpss

# === Locked Single-Axis Disjoint Splits (splits/SPLIT_PROTOCOL.md §1) ===
SPLITS = {
    "human": {
        "DEV": ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22"),
        "VAL_DEV": ("chr4", "chr6", "chr12", "chr14", "chr18", "chr21"),
        "VAULT_FINAL": ("chr2", "chr8", "chr10", "chr16", "chr20"),
    },
    "mouse": {
        "DEV": ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19"),
        "VAL_DEV": ("chr4", "chr6", "chr12", "chr14", "chr18"),
        "VAULT_FINAL": ("chr2", "chr8", "chr10", "chr16"),
    },
    "yeast": {
        "DEV": ("chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV"),
        "VAL_DEV": ("chrIV", "chrVIII", "chrXII", "chrXVI"),
        "VAULT_FINAL": ("chrII", "chrVI", "chrX", "chrXIV"),
    },
}

VAULT_FINAL_SETS = {org: frozenset(d["VAULT_FINAL"]) for org, d in SPLITS.items()}
DEV_SETS = {org: frozenset(d["DEV"]) for org, d in SPLITS.items()}
VAL_DEV_SETS = {org: frozenset(d["VAL_DEV"]) for org, d in SPLITS.items()}


def is_vault_final(organism: str, chrom: str) -> bool:
    """First-line parser guard: returns True iff chrom is in sealed VAULT_FINAL."""
    return chrom in VAULT_FINAL_SETS[organism]


# === Registered Frequency Grids (ROADMAP.md §2) ===
F0 = 1.0 / 10.3
ON_FREQS = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
SB_FREQS = np.concatenate([np.linspace(1.0 / 9.0, 1.0 / 7.5, 25), np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)])
ALL_FREQS = np.concatenate([ON_FREQS, SB_FREQS])
N_ON = ON_FREQS.size

# Base encoding: A=0, C=1, G=2, T=3, other=4
_BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _c, _v in [(b"A", 0), (b"a", 0), (b"C", 1), (b"c", 1), (b"G", 2), (b"g", 2), (b"T", 3), (b"t", 3)]:
    _BASE_LUT[_c[0]] = _v

# Dinucleotide index d = b0*4 + b1 (0..15):
# AA=0, AC=1, AG=2, AT=3, CA=4, CC=5, CG=6, CT=7, GA=8, GC=9, GG=10, GT=11, TA=12, TC=13, TG=14, TT=15
_WW_SS_LUT = np.zeros(16, dtype=np.float64)
for _i in (0, 3, 12, 15):
    _WW_SS_LUT[_i] = 1.0
for _i in (5, 6, 9, 10):
    _WW_SS_LUT[_i] = -1.0

_TA_AT_LUT = np.zeros(16, dtype=np.float64)
_TA_AT_LUT[12] = 1.0   # TA
_TA_AT_LUT[3] = -1.0   # AT

_YR_RY_LUT = np.zeros(16, dtype=np.float64)
for _i in (4, 6, 12, 14):  # CA, CG, TA, TG
    _YR_RY_LUT[_i] = 1.0
for _i in (1, 3, 9, 11):   # AC, AT, GC, GT
    _YR_RY_LUT[_i] = -1.0

CHANNELS = ("W-S", "WW-SS", "TA-AT", "YR-RY")


def encode_seqs(seqs: list[str] | np.ndarray) -> np.ndarray:
    """Encode list of equal-length ACGT strings into (N, L) uint8 array (A=0,C=1,G=2,T=3,N=4)."""
    if isinstance(seqs, np.ndarray) and seqs.dtype == np.uint8:
        return seqs
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), len(seqs[0]))
    return _BASE_LUT[raw]


def channel_signals(codes: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Return {channel: (signal (N, L_ch), coords (L_ch,))} for L=147 windows centered at 0."""
    n, L = codes.shape
    half = L // 2
    t_base = np.arange(-half, L - half, dtype=np.float64)
    ws = np.where((codes == 0) | (codes == 3), 1.0, np.where((codes == 1) | (codes == 2), -1.0, 0.0))
    d0, d1 = codes[:, :-1], codes[:, 1:]
    valid = (d0 < 4) & (d1 < 4)
    di = np.where(valid, d0 * 4 + d1, 0)
    t_step = t_base[:-1] + 0.5
    return {
        "W-S": (ws, t_base),
        "WW-SS": (np.where(valid, _WW_SS_LUT[di], 0.0), t_step),
        "TA-AT": (np.where(valid, _TA_AT_LUT[di], 0.0), t_step),
        "YR-RY": (np.where(valid, _YR_RY_LUT[di], 0.0), t_step),
    }


def detrend_quad(x: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Per-row orthogonal quadratic detrending (removes degree 0, 1, 2 GC/AT drift)."""
    u = t / max(np.abs(t).max(), 1.0)
    B = np.vstack([np.ones_like(u), u, u * u]).T
    Q, _ = np.linalg.qr(B)
    return x - (x @ Q) @ Q.T


def _basis(t: np.ndarray, freqs: np.ndarray, nw: float = 1.0) -> np.ndarray:
    """Return complex tapered DFT matrix E of shape (len(t), len(freqs)) with K=1 DPSS-0 taper."""
    h = dpss(t.size, nw, 1)[0]
    return (h[:, None]) * np.exp(-2j * np.pi * np.outer(t, freqs))


def s1_coeffs(x: np.ndarray, t: np.ndarray, freqs: np.ndarray = ALL_FREQS, detrend: bool = True) -> np.ndarray:
    """Per-sequence tapered complex coefficients Z_m(f), shape (N, F), L=147/146, NW=1.0, K=1."""
    xd = detrend_quad(x, t) if detrend else x
    return xd @ _basis(t, freqs, nw=1.0)


def scross_per_seq(x: np.ndarray, t: np.ndarray, freqs: np.ndarray = ALL_FREQS, w: int = 67, detrend: bool = True) -> np.ndarray:
    """Per-sequence complex cross-window coherence C_m(f) = Z_{m,L}(f) * conj(Z_{m,R}(f)), shape (N, F).

    Uses symmetric left/right sub-windows of length W=67 strictly inside L=147 (g >= 12 bp separation):
    - Base coords [-73..+73]: left [-73..-7] (idx 0:67), right [+7..+73] (idx 80:147)
    - Step coords [-72.5..+72.5]: left [-72.5..-6.5] (idx 0:67), right [+6.5..+72.5] (idx 79:146)
    """
    L = t.size
    xl, tl = x[:, :w], t[:w]
    xr, tr = x[:, L - w:], t[L - w:]
    if detrend:
        xl = detrend_quad(xl, tl)
        xr = detrend_quad(xr, tr)
    zl = xl @ _basis(tl, freqs, nw=1.0)
    zr = xr @ _basis(tr, freqs, nw=1.0)
    return zl * np.conj(zr)


def narrowband_metrics(spec_on: np.ndarray, spec_sb: np.ndarray) -> tuple[float, float]:
    """Registered narrowband ratio R_nb = max_ON T / max_SB |T| and excess delta_nb = max_ON T - max_SB |T|."""
    m_on = float(np.max(spec_on))
    m_sb = float(np.max(np.abs(spec_sb)))
    r_nb = (m_on / m_sb) if (m_on > 0.0 and m_sb > 0.0) else 0.0
    return r_nb, m_on - m_sb


def split_window_crossfit(x: np.ndarray, t: np.ndarray, f0: float = F0, w: int = 67, detrend: bool = True) -> tuple[float, float]:
    """Compare naive in-sample phase alignment (Rayleigh bias ~0.886*sigma) vs 2-fold split-window cross-fit.

    Returns (naive_mean_z_aligned, crossfit_mean_z_aligned) normalized by per-sequence sigma = sqrt(E|Z|^2 / 2).
    """
    L = t.size
    xl, tl = x[:, :w], t[:w]
    xr, tr = x[:, L - w:], t[L - w:]
    if detrend:
        xl, xr = detrend_quad(xl, tl), detrend_quad(xr, tr)
    f_arr = np.array([f0])
    zl = (xl @ _basis(tl, f_arr, nw=1.0))[:, 0]
    zr = (xr @ _basis(tr, f_arr, nw=1.0))[:, 0]
    # Normalize each half so Re(Z) and Im(Z) have unit variance under noise (sigma = 1)
    sig_l = np.sqrt(np.mean(np.abs(zl) ** 2) / 2.0)
    sig_r = np.sqrt(np.mean(np.abs(zr) ** 2) / 2.0)
    zl_n, zr_n = zl / sig_l, zr / sig_r
    naive = float(np.mean(np.abs(zl_n)))  # E[|Z|] for standard CN(0, 2) = sqrt(pi/2) * 1 = 1.2533; wait: E[|Z|]/sqrt(2) = sqrt(pi)/2 = 0.8862
    # Express in units of total complex RMS (sqrt(E|Z|^2)) so Rayleigh mean = sqrt(pi)/2 = 0.8862
    zl_rms = zl / np.sqrt(np.mean(np.abs(zl) ** 2))
    zr_rms = zr / np.sqrt(np.mean(np.abs(zr) ** 2))
    naive_rms = float(np.mean(np.abs(zl_rms)))
    ph_l = np.angle(zl_rms)
    ph_r = np.angle(zr_rms)
    cf = 0.5 * (np.real(zr_rms * np.exp(-1j * ph_l)) + np.real(zl_rms * np.exp(-1j * ph_r)))
    return naive_rms, float(np.mean(cf))


# Standard genetic code for synonymous-codon permutation (G0.1(5))
_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
_AA_TO_CODONS: dict[str, list[str]] = {}
for _cod, _aa in _CODON_TABLE.items():
    _AA_TO_CODONS.setdefault(_aa, []).append(_cod)


def shuffle_synonymous_codons(codons_2d: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Permute synonymous codons globally across (N, n_codons) array, fixing exact AA sequence & global codon usage."""
    flat = codons_2d.ravel().copy()
    for aa, syn in _AA_TO_CODONS.items():
        if len(syn) <= 1:
            continue
        mask = np.isin(flat, syn)
        idx = np.flatnonzero(mask)
        if idx.size > 1:
            flat[idx] = rng.permutation(flat[idx])
    return flat.reshape(codons_2d.shape)


def m0_composition_features(codes: np.ndarray) -> np.ndarray:
    """Exact 12-feature M0 baseline (META_PLAN §3.7 Rule 7; Carry-Forward #4):
    4 non-collinear window composition features (GC_frac, G_count, A_count, distinct_3mer_count),
    each expanded to degrees 1, 2, 3 (4 x 3 = 12 features).
    """
    n, L = codes.shape
    valid = (codes < 4).sum(axis=1).clip(min=1)
    gc_frac = ((codes == 1) | (codes == 2)).sum(axis=1) / valid
    g_cnt = (codes == 2).sum(axis=1).astype(np.float64)
    a_cnt = (codes == 0).sum(axis=1).astype(np.float64)
    # Distinct 3-mer count per window (0..64)
    c0, c1, c2 = codes[:, :-2], codes[:, 1:-1], codes[:, 2:]
    ok3 = (c0 < 4) & (c1 < 4) & (c2 < 4)
    k3 = np.where(ok3, c0 * 16 + c1 * 4 + c2, 64)
    dist3 = np.empty(n, dtype=np.float64)
    for i in range(n):
        row = k3[i]
        row = row[row < 64]
        dist3[i] = float(np.unique(row).size)
    base = np.column_stack([gc_frac, g_cnt, a_cnt, dist3])
    mu = base.mean(axis=0)
    sd = np.where(base.std(axis=0) > 0, base.std(axis=0), 1.0)
    z = (base - mu) / sd
    return np.hstack([z, z ** 2, z ** 3])


def incumbent_per_and_acf_features(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (F_scross, F_per, F_acf), each shape (N, 4) across the 4 biophysical step channels."""
    sigs = channel_signals(codes)
    n = codes.shape[0]
    f_sc = np.empty((n, 4), dtype=np.float64)
    f_per = np.empty((n, 4), dtype=np.float64)
    f_acf = np.empty((n, 4), dtype=np.float64)
    f0_arr = np.array([F0])
    for j, ch in enumerate(CHANNELS):
        x, t = sigs[ch]
        xd = detrend_quad(x, t)
        f_sc[:, j] = scross_per_seq(x, t, f0_arr, w=67, detrend=True)[:, 0].real
        p_all = np.abs(xd @ _basis(t, ALL_FREQS, nw=1.0)) ** 2
        f_per[:, j] = p_all[:, :N_ON].max(axis=1) - p_all[:, N_ON:].max(axis=1)
        # Lag-domain ACF: mean(lags 10,20,30) - mean(off-phase lags 5,15,25)
        var = np.sum(xd * xd, axis=1).clip(min=1e-12)
        in_p = np.mean([np.sum(xd[:, :-lag] * xd[:, lag:], axis=1) / var for lag in (10, 20, 30)], axis=0)
        out_p = np.mean([np.sum(xd[:, :-lag] * xd[:, lag:], axis=1) / var for lag in (5, 15, 25)], axis=0)
        f_acf[:, j] = in_p - out_p
    return f_sc, f_per, f_acf


def greedy_thin_sorted(positions: np.ndarray, scores: np.ndarray, d_min: int) -> np.ndarray:
    """Direct greedy score-ranked spacing thinning (Steer 11c): returns sorted accepted indices
    guaranteeing |pos[i] - pos[j]| >= d_min for ALL accepted pairs (zero boundary loophole).
    """
    if positions.size == 0:
        return np.empty(0, dtype=np.int64)
    order = np.argsort(-scores, kind="mergesort")
    # Bucket index of width d_min: any conflict must lie in bucket b-1, b, or b+1
    buckets: dict[int, list[int]] = {}
    accepted: list[int] = []
    for idx in order:
        p = int(positions[idx])
        b = p // d_min
        conflict = False
        for nb in (b - 1, b, b + 1):
            lst = buckets.get(nb)
            if lst is not None:
                for q in lst:
                    if abs(p - q) < d_min:
                        conflict = True
                        break
            if conflict:
                break
        if not conflict:
            buckets.setdefault(b, []).append(p)
            accepted.append(int(idx))
    acc = np.array(accepted, dtype=np.int64)
    return acc[np.argsort(positions[acc])]
