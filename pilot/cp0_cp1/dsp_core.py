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

    Uses symmetric left/right sub-windows of length W=67 strictly inside L=147 (Steer 17c):
    - Base coords [-73..+73] (L=147): left [-73..-7] (idx 0:67), right [+7..+73] (idx 80:147) -> 13 excluded central bases [-6..+6]
    - Step coords [-72.5..+72.5] (L=146): left [-72.5..-6.5] (idx 0:67), right [+6.5..+72.5] (idx 79:146) -> 12 excluded central steps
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


def raw_composition_4d(codes: np.ndarray) -> np.ndarray:
    """Return unstandardized 4-column base composition array (N, 4):
    [GC_frac, G_count, A_count, distinct_3mer_count].
    """
    n, L = codes.shape
    valid = (codes < 4).sum(axis=1).clip(min=1)
    gc_frac = ((codes == 1) | (codes == 2)).sum(axis=1) / valid
    g_cnt = (codes == 2).sum(axis=1).astype(np.float64)
    a_cnt = (codes == 0).sum(axis=1).astype(np.float64)
    c0, c1, c2 = codes[:, :-2], codes[:, 1:-1], codes[:, 2:]
    ok3 = (c0 < 4) & (c1 < 4) & (c2 < 4)
    k3 = np.where(ok3, c0 * 16 + c1 * 4 + c2, 64)
    ks = np.sort(k3, axis=1)
    # Count unique values < 64 per row vectorized
    has_valid = ks[:, 0] < 64
    diffs = (ks[:, 1:] != ks[:, :-1]) & (ks[:, 1:] < 64)
    dist3 = has_valid.astype(np.float64) + diffs.sum(axis=1).astype(np.float64)
    return np.column_stack([gc_frac, g_cnt, a_cnt, dist3])


def fit_m0_scaler(train_codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fit M0 standardization (mu, sd) strictly on training-fold sequences (Steer 17f)."""
    base = raw_composition_4d(train_codes)
    mu = base.mean(axis=0)
    sd = np.where(base.std(axis=0) > 0, base.std(axis=0), 1.0)
    return mu, sd


def m0_composition_features(
    codes: np.ndarray,
    mu: np.ndarray | None = None,
    sd: np.ndarray | None = None,
) -> np.ndarray:
    """Exact 12-feature M0 baseline (META_PLAN §3.7 Rule 7; Carry-Forward #4; Steer 17f):
    4 non-collinear window composition features (GC_frac, G_count, A_count, distinct_3mer_count),
    standardized using training-fold (mu, sd) when provided, expanded to degrees 1, 2, 3 (12 features).
    """
    base = raw_composition_4d(codes)
    if mu is None or sd is None:
        mu = base.mean(axis=0)
        sd = np.where(base.std(axis=0) > 0, base.std(axis=0), 1.0)
    z = (base - mu) / sd
    return np.hstack([z, z ** 2, z ** 3])


def whole_window_valid_mask(seq: str, base_mask: np.ndarray, half_w: int = 73) -> np.ndarray:
    """Unified whole-window validity rule (Steer 16a): position p is True iff ALL (2*half_w+1)=147
    bases in [p-half_w, p+half_w] are valid in base_mask AND contain zero 'N' bases.
    """
    L = len(seq)
    win = 2 * half_w + 1
    ok = np.zeros(L, dtype=np.bool_)
    if L < win:
        return ok
    seq_u8 = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    bad = (~base_mask) | (seq_u8 == ord("N")) | (seq_u8 == ord("n"))
    cs = np.concatenate([[0], np.cumsum(bad, dtype=np.int64)])
    ok[half_w : L - half_w] = (cs[win : L + 1] - cs[0 : L - win + 1]) == 0
    return ok


def mask_edge_diagnostics(
    centers: np.ndarray,
    base_mask: np.ndarray,
    half_w: int = 73,
    dyad_centers: np.ndarray | None = None,
) -> dict:
    """Compute Steer 16a mask-edge and dyad-exclusion symmetry diagnostics for a set of centers."""
    c = np.asarray(centers, dtype=np.int64)
    if c.size == 0:
        return {"n": 0}
    csum = np.concatenate([[0], np.cumsum(~base_mask, dtype=np.int64)])
    left = (csum[c] - csum[c - half_w]) / float(half_w)
    right = (csum[c + half_w + 1] - csum[c + 1]) / float(half_w)
    center_bad = ~base_mask[c]
    run_start = ~base_mask[np.maximum(c - 1, 0)]
    run_end = ~base_mask[np.minimum(c + 1, base_mask.size - 1)]
    out = {
        "n": int(c.size),
        "frac_first_valid_of_run": round(float(run_start.mean()), 4),
        "frac_last_valid_of_run": round(float(run_end.mean()), 4),
        "masked_share_left73": round(float(left.mean()), 4),
        "masked_share_right73": round(float(right.mean()), 4),
        "frac_fully_valid_147bp": round(float(np.mean((left == 0) & (right == 0) & (~center_bad))), 4),
    }
    if dyad_centers is not None and dyad_centers.size > 0:
        ds = np.sort(np.asarray(dyad_centers, dtype=np.int64))
        idx = np.searchsorted(ds, c)
        d_left = np.where(idx > 0, c - ds[np.maximum(idx - 1, 0)], 10**9)
        d_right = np.where(idx < ds.size, ds[np.minimum(idx, ds.size - 1)] - c, 10**9)
        out["frac_300_to_305bp_right_of_dyad"] = round(float(np.mean((d_left >= 300) & (d_left <= 305))), 4)
        out["frac_300_to_305bp_left_of_dyad"] = round(float(np.mean((d_right >= 300) & (d_right <= 305))), 4)
    return out


def match_1to1_composition(
    feat_a: np.ndarray,
    feat_b: np.ndarray,
    caliper: float = 0.50,
    k_nbrs: int = 32,
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic 1:1 without-replacement nearest-neighbor matching on standardized 4D
    composition features (GC_frac, G_count, A_count, distinct_3mer_count) within Euclidean
    caliper (in pooled SD units). Closes Steer 16(b) and powers Steer 15(b) & CP1.
    """
    from scipy.spatial import cKDTree

    na, nb = feat_a.shape[0], feat_b.shape[0]
    if na == 0 or nb == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    both = np.vstack([feat_a, feat_b])
    mu = both.mean(axis=0)
    sd = np.where(both.std(axis=0) > 0, both.std(axis=0), 1.0)
    za = (feat_a - mu) / sd
    zb = (feat_b - mu) / sd

    swapped = za.shape[0] > zb.shape[0]
    small, big = (zb, za) if swapped else (za, zb)
    k = min(k_nbrs, big.shape[0])
    tree = cKDTree(big)
    dists, nbrs = tree.query(small, k=k, distance_upper_bound=caliper)
    if k == 1:
        dists, nbrs = dists[:, None], nbrs[:, None]
    order = np.argsort(dists[:, 0], kind="mergesort")
    used = np.zeros(big.shape[0], dtype=np.bool_)
    i_s, i_b = [], []
    for i in order:
        if not np.isfinite(dists[i, 0]):
            break
        for d, j in zip(dists[i], nbrs[i]):
            if not np.isfinite(d):
                break
            ji = int(j)
            if not used[ji]:
                used[ji] = True
                i_s.append(int(i))
                i_b.append(ji)
                break
    arr_s = np.array(i_s, dtype=np.int64)
    arr_b = np.array(i_b, dtype=np.int64)
    return (arr_b, arr_s) if swapped else (arr_s, arr_b)


def macroblock_perm_and_boot(
    z_a: np.ndarray,
    z_b: np.ndarray,
    sc_a: np.ndarray,
    sc_b: np.ndarray,
    mb_a: np.ndarray,
    mb_b: np.ndarray,
    n_perm: int = 500,
    n_boot: int = 0,
    rng: np.random.Generator | None = None,
) -> dict:
    """Shared CP1 10-kb macro-block permutation & bootstrap engine (Steer 15 & CP1).

    Computes T_diff(f) = T_A(f) - T_B(f) on ON_FREQS for S1 (|mean Z|^2) and S_cross (mean Re C).
    - If every macro-block is pure (only A or only B), permutes block labels across macro-blocks
      preserving exact group-block counts (exact macro-block permutation).
    - If any macro-block contains both A and B (mixed blocks, typical in CP1), randomly swaps
      A <-> B within each macro-block with probability 0.5 (Rademacher macro-block flip).
    """
    if rng is None:
        rng = np.random.default_rng([2026, 12, 3, 15])
    F = z_a.shape[1]
    all_mb = np.unique(np.concatenate([mb_a, mb_b]))
    B = all_mb.size
    idx_a = np.searchsorted(all_mb, mb_a)
    idx_b = np.searchsorted(all_mb, mb_b)

    n1 = np.bincount(idx_a, minlength=B).astype(np.float64)
    n0 = np.bincount(idx_b, minlength=B).astype(np.float64)

    zr1 = np.zeros((B, F), dtype=np.float64)
    zi1 = np.zeros((B, F), dtype=np.float64)
    sc1 = np.zeros((B, F), dtype=np.float64)
    zr0 = np.zeros((B, F), dtype=np.float64)
    zi0 = np.zeros((B, F), dtype=np.float64)
    sc0 = np.zeros((B, F), dtype=np.float64)
    np.add.at(zr1, idx_a, z_a.real)
    np.add.at(zi1, idx_a, z_a.imag)
    np.add.at(sc1, idx_a, sc_a)
    np.add.at(zr0, idx_b, z_b.real)
    np.add.at(zi0, idx_b, z_b.imag)
    np.add.at(sc0, idx_b, sc_b)

    def _stats(N1, N0, ZR1, ZI1, SC1, ZR0, ZI0, SC0):
        m_sc = (SC1 / np.maximum(N1, 1.0)) - (SC0 / np.maximum(N0, 1.0))
        s1_1 = (ZR1 / np.maximum(N1, 1.0)) ** 2 + (ZI1 / np.maximum(N1, 1.0)) ** 2
        s1_0 = (ZR0 / np.maximum(N0, 1.0)) ** 2 + (ZI0 / np.maximum(N0, 1.0)) ** 2
        return s1_1 - s1_0, m_sc

    obs_s1_vec, obs_sc_vec = _stats(
        n1.sum(), n0.sum(), zr1.sum(0), zi1.sum(0), sc1.sum(0), zr0.sum(0), zi0.sum(0), sc0.sum(0)
    )
    obs_s1_one = float(np.max(obs_s1_vec))
    obs_sc_one = float(np.max(obs_sc_vec))
    obs_s1_two = float(np.max(np.abs(obs_s1_vec)))
    obs_sc_two = float(np.max(np.abs(obs_sc_vec)))

    pure_blocks = bool(np.all((n1 == 0) | (n0 == 0)))
    ge_s1_one = 0
    ge_sc_one = 0
    ge_s1_two = 0
    ge_sc_two = 0

    if pure_blocks:
        # Collapse each block into its single vector and permute the B1 block labels
        n_blk = n1 + n0
        zr_blk = zr1 + zr0
        zi_blk = zi1 + zi0
        sc_blk = sc1 + sc0
        tot_n = n_blk.sum()
        tot_zr = zr_blk.sum(0)
        tot_zi = zi_blk.sum(0)
        tot_sc = sc_blk.sum(0)
        b1_cnt = int(np.sum(n1 > 0))
        for _ in range(n_perm):
            sel = rng.choice(B, size=b1_cnt, replace=False)
            pn1 = n_blk[sel].sum()
            pn0 = tot_n - pn1
            pzr1 = zr_blk[sel].sum(0)
            pzi1 = zi_blk[sel].sum(0)
            psc1 = sc_blk[sel].sum(0)
            ps1_v, psc_v = _stats(pn1, pn0, pzr1, pzi1, psc1, tot_zr - pzr1, tot_zi - pzi1, tot_sc - psc1)
            if float(np.max(ps1_v)) >= obs_s1_one:
                ge_s1_one += 1
            if float(np.max(psc_v)) >= obs_sc_one:
                ge_sc_one += 1
            if float(np.max(np.abs(ps1_v))) >= obs_s1_two:
                ge_s1_two += 1
            if float(np.max(np.abs(psc_v))) >= obs_sc_two:
                ge_sc_two += 1
    else:
        for _ in range(n_perm):
            fl = rng.random(B) < 0.5
            pn1 = np.where(fl, n0, n1).sum()
            pn0 = np.where(fl, n1, n0).sum()
            pzr1 = np.where(fl[:, None], zr0, zr1).sum(0)
            pzi1 = np.where(fl[:, None], zi0, zi1).sum(0)
            psc1 = np.where(fl[:, None], sc0, sc1).sum(0)
            pzr0 = np.where(fl[:, None], zr1, zr0).sum(0)
            pzi0 = np.where(fl[:, None], zi1, zi0).sum(0)
            psc0 = np.where(fl[:, None], sc1, sc0).sum(0)
            ps1_v, psc_v = _stats(pn1, pn0, pzr1, pzi1, psc1, pzr0, pzi0, psc0)
            if float(np.max(ps1_v)) >= obs_s1_one:
                ge_s1_one += 1
            if float(np.max(psc_v)) >= obs_sc_one:
                ge_sc_one += 1
            if float(np.max(np.abs(ps1_v))) >= obs_s1_two:
                ge_s1_two += 1
            if float(np.max(np.abs(psc_v))) >= obs_sc_two:
                ge_sc_two += 1

    res = {
        "n_blocks": int(B),
        "pure_blocks": pure_blocks,
        "obs_s1_maxON": obs_s1_one,
        "obs_sc_maxON": obs_sc_one,
        "p_s1_one": (ge_s1_one + 1.0) / (n_perm + 1.0),
        "p_sc_one": (ge_sc_one + 1.0) / (n_perm + 1.0),
        "p_s1_two": (ge_s1_two + 1.0) / (n_perm + 1.0),
        "p_sc_two": (ge_sc_two + 1.0) / (n_perm + 1.0),
    }

    if n_boot > 0:
        # Macro-block bootstrap for peak ON-band difference (at f0 = 1/10.3 -> index F//2)
        f0_i = F // 2
        b_s1 = np.empty(n_boot, dtype=np.float64)
        b_sc = np.empty(n_boot, dtype=np.float64)
        idx_1 = np.flatnonzero(n1 > 0)
        idx_0 = np.flatnonzero(n0 > 0)
        for bi in range(n_boot):
            if pure_blocks:
                w1 = rng.integers(0, idx_1.size, size=idx_1.size)
                w0 = rng.integers(0, idx_0.size, size=idx_0.size)
                s1 = idx_1[w1]
                s0 = idx_0[w0]
                bs1, bsc = _stats(
                    n1[s1].sum(), n0[s0].sum(),
                    zr1[s1, f0_i].sum(), zi1[s1, f0_i].sum(), sc1[s1, f0_i].sum(),
                    zr0[s0, f0_i].sum(), zi0[s0, f0_i].sum(), sc0[s0, f0_i].sum(),
                )
            else:
                wb = rng.integers(0, B, size=B)
                bs1, bsc = _stats(
                    n1[wb].sum(), n0[wb].sum(),
                    zr1[wb, f0_i].sum(), zi1[wb, f0_i].sum(), sc1[wb, f0_i].sum(),
                    zr0[wb, f0_i].sum(), zi0[wb, f0_i].sum(), sc0[wb, f0_i].sum(),
                )
            b_s1[bi] = bs1
            b_sc[bi] = bsc
        res["boot_s1_f0_ci95"] = [float(np.percentile(b_s1, 2.5)), float(np.percentile(b_s1, 97.5))]
        res["boot_sc_f0_ci95"] = [float(np.percentile(b_sc, 2.5)), float(np.percentile(b_sc, 97.5))]
    return res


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
