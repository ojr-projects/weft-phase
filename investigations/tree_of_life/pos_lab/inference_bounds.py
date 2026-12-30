"""A3 inference bounds, stratified matching, and overdispersed 91-freq GLM score scan.

Implements four primitives for `investigations/tree_of_life/pos_lab/`:
1. 1-df Schuirmann TOST & 2-df Berger IUT Disk TOST equivalence bounds + `MDE_80%`.
2. Cholesky-whitened Hotelling (2-df exact 1-alpha ellipse) & F-bar Fieller circular phase CIs
   (gating `phase_identifiable` on `T2 > crit_2df_ellipse`, returning `[-180, +180]` otherwise).
3. Vectorized `StratifiedTwinMatcher` with `SymmetricHarmonic` (`w_ij = 2/(d_i + d_j)`),
   `MetropolisHastings`, reciprocal balance verification (`pi_i q_ij m_ij == pi_j q_ji m_ji`),
   `BothStrandsOriented` conjugation, explicit `node_block_ids`/`event_block_ids`, and strata.
4. Fit-Null-Once Quasi-Binomial / Beta-Binomial / Negative-Binomial GLM + Neyman-Rao
   orthogonalized 91-freq score scan (`p_f0_clustered` primary; unclustered LRT diagnostic only).
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Callable, Sequence

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit, gammaln
from scipy.stats import chi2, f as f_dist, ncf, ncx2, norm, t as t_dist

from investigations.tree_of_life.choice_lab.projector import CompetitorGrid, build_competitor_grid

CODING_FRAMES: tuple[str, ...] = ("noncoding", "f0", "f1", "f2")
REGION_CLASSES: tuple[str, ...] = ("5UTR", "CDS", "intron", "intergenic")

def _val_alpha(alpha: float) -> float:
    a = float(alpha)
    if not (0.0 < a < 1.0) or not math.isfinite(a):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha!r}")
    return a

def _val_df(df: float | None, min_df: float = 1.0) -> float | None:
    if df is None or (math.isinf(float(df)) and float(df) > 0.0):
        return None
    d = float(df)
    if not math.isfinite(d) or d <= min_df:
        raise ValueError(f"df must be None/inf or > {min_df}, got {df!r}")
    return d

def _as_theta2(theta: complex | Sequence[float] | np.ndarray) -> np.ndarray:
    arr = np.array([float(np.real(theta)), float(np.imag(theta))], dtype=np.float64) if isinstance(theta, (complex, np.complexfloating)) else np.asarray(theta, dtype=np.float64)
    if arr.shape != (2,) or not np.all(np.isfinite(arr)):
        raise ValueError(f"theta must be finite complex or shape (2,), got {arr.shape}")
    return arr

def _as_cov2(cov: Sequence[Sequence[float]] | np.ndarray, *, require_pd: bool = True) -> np.ndarray:
    mat = np.asarray(cov, dtype=np.float64)
    if mat.shape != (2, 2) or not np.all(np.isfinite(mat)):
        raise ValueError(f"cov must be finite (2, 2), got {mat.shape}")
    sym = 0.5 * (mat + mat.T)
    if float(np.max(np.abs(mat - mat.T))) > 1e-8 * max(1.0, float(np.max(np.abs(sym)))):
        raise ValueError("cov must be symmetric")
    lo, hi = (float(v) for v in np.linalg.eigvalsh(sym))
    if (require_pd and (lo <= 0.0 or lo <= 1e-15 * max(1.0, hi))) or ((not require_pd) and lo < -1e-12 * max(1.0, hi)):
        raise ValueError(f"Invalid covariance eigenvalues=({lo}, {hi})")
    return sym

def _solve_ncp(dfn: int, dfd: float | None, alpha: float, power: float) -> float:
    if not (alpha < power < 1.0):
        raise ValueError(f"power must lie in (alpha={alpha}, 1), got {power}")
    crit = float(chi2.isf(alpha, dfn)) if dfd is None else float(f_dist.isf(alpha, dfn, dfd))
    fn = (lambda nc: float(ncx2.sf(crit, dfn, nc)) - power) if dfd is None else (lambda nc: float(ncf.sf(crit, dfn, dfd, nc)) - power)
    hi = 4.0
    while fn(hi) < 0.0 and hi < 1e8:
        hi *= 2.0
    if fn(hi) < 0.0:
        raise RuntimeError("Failed to bracket non-centrality parameter for MDE")
    return float(brentq(fn, 0.0, hi, xtol=1e-12, rtol=1e-12))

@dataclass(frozen=True)
class TOSTEquivalenceResult:
    df_param: int; delta_eq: float; alpha: float; df: float | None; estimate_norm: float
    p_tost: float; equivalent_below_delta: bool; r_upper_95: float; r_upper_alpha: float
    mde_80: float; debiased_norm: float; worst_angle_deg: float | None = None

def tost_equivalence_1df(
    beta: float, se: float, delta_eq: float, *, df: float | None = None, alpha: float = 0.05, power: float = 0.80
) -> TOSTEquivalenceResult:
    """Exact 1-df Schuirmann TOST for H0: |beta| >= delta_eq vs H1: |beta| < delta_eq."""
    b, s, d_eq = float(beta), float(se), float(delta_eq)
    if not (math.isfinite(b) and math.isfinite(s) and s > 0.0 and math.isfinite(d_eq) and d_eq > 0.0):
        raise ValueError(f"Invalid 1-df TOST inputs: beta={beta!r}, se={se!r}, delta_eq={delta_eq!r}")
    a, nu = _val_alpha(alpha), _val_df(df, min_df=0.0)
    stat = (d_eq - abs(b)) / s
    p_tost, q95, qa = (
        (float(norm.sf(stat)), float(norm.ppf(0.95)), float(norm.ppf(1.0 - a)))
        if nu is None
        else (float(t_dist.sf(stat, nu)), float(t_dist.ppf(0.95, nu)), float(t_dist.ppf(1.0 - a, nu)))
    )
    mde_80 = math.sqrt(_solve_ncp(1, nu, a, float(power))) * s
    return TOSTEquivalenceResult(
        1, d_eq, a, nu, abs(b), p_tost, bool(p_tost < a),
        abs(b) + q95 * s, abs(b) + qa * s, mde_80, math.sqrt(max(0.0, b * b - s * s)), None,
    )

def disk_tost_equivalence(
    theta: complex | Sequence[float] | np.ndarray, cov: Sequence[Sequence[float]] | np.ndarray,
    delta_eq: float, *, df: float | None = None, alpha: float = 0.05, power: float = 0.80, n_grid: int = 360,
) -> TOSTEquivalenceResult:
    """Exact 2-df Berger IUT Disk TOST for H0: ||theta|| >= delta_eq vs H1: ||theta|| < delta_eq."""
    th, sig, d_eq = _as_theta2(theta), _as_cov2(cov, require_pd=False), float(delta_eq)
    if not math.isfinite(d_eq) or d_eq <= 0.0:
        raise ValueError(f"delta_eq must be finite > 0, got {delta_eq!r}")
    a, nu, ng = _val_alpha(alpha), _val_df(df, 1.0), max(72, int(n_grid))
    if nu is None:
        q95, qa, sf_fn, nc_80 = float(norm.ppf(0.95)), float(norm.ppf(1.0 - a)), lambda x: float(norm.sf(x)), _solve_ncp(2, None, a, float(power))
    else:
        q95, qa, sf_fn, nc_80 = float(t_dist.ppf(0.95, nu)), float(t_dist.ppf(1.0 - a, nu)), lambda x: float(t_dist.sf(x, nu)), _solve_ncp(2, nu - 1.0, a, float(power))
    angles, step = np.linspace(0.0, 2.0 * math.pi, ng, endpoint=False), 2.0 * math.pi / ng
    u_g = np.column_stack((np.cos(angles), np.sin(angles)))
    proj, se_u = u_g @ th, np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", u_g, sig, u_g), 0.0))
    def _var_phi(phi: float) -> float:
        c, s = math.cos(phi), math.sin(phi)
        return max(sig[0, 0] * c * c + 2.0 * sig[0, 1] * c * s + sig[1, 1] * s * s, 0.0)
    def _polish_min(seed_idx: np.ndarray, fn: Callable[[float], float]) -> tuple[float, float]:
        best_v, best_a = math.inf, 0.0
        for idx in seed_idx:
            a0 = float(angles[int(idx)])
            res = minimize_scalar(fn, bounds=(a0 - 2.0 * step, a0 + 2.0 * step), method="bounded", options={"xatol": 1e-13})
            if float(res.fun) < best_v:
                best_v, best_a = float(res.fun), float(res.x)
        return best_v, best_a
    def _max_u(qv: float) -> tuple[float, float]:
        neg_v, ang = _polish_min(np.argsort(proj + qv * se_u)[-3:], lambda p: -(math.cos(p) * th[0] + math.sin(p) * th[1] + qv * math.sqrt(_var_phi(p))))
        return -neg_v, ang
    r_u95, _ = _max_u(q95)
    r_ua = r_u95 if abs(a - 0.05) <= 1e-15 else _max_u(qa)[0]
    def _mstat(phi: float) -> float:
        num, v = d_eq - (math.cos(phi) * th[0] + math.sin(phi) * th[1]), _var_phi(phi)
        return (math.inf if num > 0.0 else (-math.inf if num < 0.0 else 0.0)) if v <= 1e-30 else num / math.sqrt(v)
    with np.errstate(divide="ignore", invalid="ignore"):
        gs = np.where(se_u > 1e-15, (d_eq - proj) / np.maximum(se_u, 1e-15), np.where(d_eq > proj, np.inf, np.where(d_eq < proj, -np.inf, 0.0)))
    min_s, wp_a = _polish_min(np.argsort(gs)[:3], _mstat)
    p_tost = 0.0 if (math.isinf(min_s) and min_s > 0.0) else (1.0 if math.isinf(min_s) else sf_fn(min_s))
    mde_80 = math.sqrt(nc_80 * max(0.0, float(np.linalg.eigvalsh(sig)[-1])))
    return TOSTEquivalenceResult(
        2, d_eq, a, nu, float(np.linalg.norm(th)), p_tost, bool(p_tost < a), r_u95, r_ua, mde_80,
        math.sqrt(max(0.0, float(th @ th) - float(np.trace(sig)))), ((math.degrees(wp_a) + 180.0) % 360.0) - 180.0,
    )

def tost_equivalence(
    estimate: float | complex | Sequence[float] | np.ndarray, uncertainty: float | Sequence[Sequence[float]] | np.ndarray,
    delta_eq: float, *, df: float | None = None, alpha: float = 0.05, power: float = 0.80,
) -> TOSTEquivalenceResult:
    """Unified dispatcher for 1-df Schuirmann TOST or 2-df Berger IUT Disk TOST."""
    if isinstance(estimate, (int, float, np.integer, np.floating)) and np.ndim(uncertainty) == 0:
        return tost_equivalence_1df(float(estimate), float(uncertainty), delta_eq, df=df, alpha=alpha, power=power)
    return disk_tost_equivalence(estimate, uncertainty, delta_eq, df=df, alpha=alpha, power=power)  # type: ignore[arg-type]

# --- 2. Cholesky-Whitened Fieller / Hotelling Circular Phase CIs (`core_05` §3.2) ---

@dataclass(frozen=True)
class FiellerPhaseCIResult:
    phase_deg: float; ci_low_deg: float; ci_high_deg: float; width_deg: float; phase_identifiable: bool
    t2_stat: float; crit_sq: float; crit_ident_sq: float; alpha: float; df: float | None; method: str

def _fbar_crit_sq(alpha: float, df: float | None) -> float:
    if df is None:
        lo, hi = float(chi2.isf(alpha, 1)), float(chi2.isf(alpha, 2))
        fn = lambda x: 0.5 * float(chi2.sf(x, 1)) + 0.5 * float(chi2.sf(x, 2)) - alpha
    else:
        s2 = 2.0 * df / (df - 1.0)
        lo, hi = float(f_dist.isf(alpha, 1.0, df)), s2 * float(f_dist.isf(alpha, 2.0, df - 1.0))
        fn = lambda x: 0.5 * float(f_dist.sf(x, 1.0, df)) + 0.5 * float(f_dist.sf(x / s2, 2.0, df - 1.0)) - alpha
    return hi if abs(hi - lo) <= 1e-14 else float(brentq(fn, lo, hi, xtol=1e-13, rtol=1e-13))

def fieller_phase_ci(
    theta: complex | Sequence[float] | np.ndarray, cov: Sequence[Sequence[float]] | np.ndarray,
    *, df: float | None = None, alpha: float = 0.05, method: str = "hotelling",
) -> FiellerPhaseCIResult:
    """Cholesky-whitened Fieller/Hotelling circular phase CI on S^1.

    `phase_identifiable` always gates on the exact 2-df `1 - alpha` Hotelling / chi2_2
    confidence ellipse (`T2 > crit_ident_sq`), guaranteeing exact `alpha` null identifiability.
    """
    th, sig, a, nu, m = _as_theta2(theta), _as_cov2(cov, require_pd=True), _val_alpha(alpha), _val_df(df, 1.0), str(method).lower()
    if m not in ("hotelling", "fbar"):
        raise ValueError(f"method must be 'hotelling' or 'fbar', got {method!r}")
    crit_2df = float(chi2.isf(a, 2)) if nu is None else (2.0 * nu / (nu - 1.0)) * float(f_dist.isf(a, 2.0, nu - 1.0))
    crit_sq = crit_2df if m == "hotelling" else _fbar_crit_sq(a, nu)
    chol = np.linalg.cholesky(sig)
    th_w = np.linalg.solve(chol, th)
    t2, phase_deg = float(th_w @ th_w), float(math.degrees(math.atan2(th[1], th[0])))
    if t2 <= crit_2df:
        return FiellerPhaseCIResult(phase_deg, -180.0, 180.0, 360.0, False, t2, crit_sq, crit_2df, a, nu, m)
    r_n, c_r, diff = math.sqrt(t2), math.sqrt(crit_sq), t2 - crit_sq
    e1 = th_w / r_n
    e2 = np.array([-e1[1], e1[0]], dtype=np.float64)
    p_lo = chol @ ((diff / r_n) * e1 - (c_r * math.sqrt(diff) / r_n) * e2)
    p_hi = chol @ ((diff / r_n) * e1 + (c_r * math.sqrt(diff) / r_n) * e2)
    phi_lo, phi_hi = float(math.degrees(math.atan2(p_lo[1], p_lo[0]))), float(math.degrees(math.atan2(p_hi[1], p_hi[0])))
    return FiellerPhaseCIResult(phase_deg, phi_lo, phi_hi, float((phi_hi - phi_lo) % 360.0), True, t2, crit_sq, crit_2df, a, nu, m)

def angle_in_circular_ci(angle_deg: float, ci: FiellerPhaseCIResult) -> bool:
    """Return True iff `angle_deg` lies inside the directed circular arc `[ci_low, ci_high]`."""
    return True if not ci.phase_identifiable else (((float(angle_deg) - ci.ci_low_deg) % 360.0) <= ci.width_deg + 1e-11)

# --- 3. Coding-Frame & Region Stratified Twin Matcher (`core_03` §1.2, §2.3) ---

@dataclass(frozen=True)
class TwinMatchResult:
    estimate: np.ndarray | complex | float; numerator_sum: np.ndarray | complex | float; total_weight: float
    mean_weight: float; kish_neff: float; n_events: int; n_matched: int; n_unmatchable: int
    edge_weight_mode: str; strand_mode: str; max_reciprocal_balance_err: float
    block_cov: np.ndarray | None = None; n_blocks: int = 0

def _enc_labels(values: Sequence[Any] | np.ndarray | None, n: int, vocab: tuple[str, ...] | None, name: str) -> np.ndarray:
    if values is None:
        return np.zeros(n, dtype=np.int64)
    arr = np.asarray(values)
    if arr.shape != (n,):
        raise ValueError(f"{name} must have shape ({n},), got {arr.shape}")
    if np.issubdtype(arr.dtype, np.integer):
        return arr.astype(np.int64, copy=False)
    mp = {v: i for i, v in enumerate(vocab)} if vocab is not None else {}
    out = np.empty(n, dtype=np.int64)
    for i, item in enumerate(arr.tolist()):
        k = str(item)
        if k not in mp:
            if vocab is not None:
                raise ValueError(f"Unknown {name} value {item!r}; expected one of {vocab}")
            mp[k] = len(mp)
        out[i] = mp[k]
    return out

def _enc_strands(strands: Sequence[Any] | np.ndarray | None, n: int) -> np.ndarray:
    if strands is None:
        return np.ones(n, dtype=np.int8)
    arr = np.asarray(strands)
    if arr.shape != (n,):
        raise ValueError(f"strands must have shape ({n},), got {arr.shape}")
    if np.issubdtype(arr.dtype, np.integer):
        if not np.all((arr == 1) | (arr == -1)):
            raise ValueError("Integer strands must be in {+1, -1}")
        return arr.astype(np.int8, copy=False)
    table = {"+": 1, "-": -1, 1: 1, -1: -1}
    try:
        return np.array([table[s] for s in arr.tolist()], dtype=np.int8)
    except KeyError as exc:
        raise ValueError(f"Invalid strand value {exc.args[0]!r}") from exc

class StratifiedTwinMatcher:
    """Vectorized local-band & explicit-graph twin matcher with exact edge symmetry."""

    def __init__(
        self, *, d_min: int = 200, d_max: int = 500, k_twins: int | None = 8,
        edge_weight_mode: str = "symmetric_harmonic", strand_mode: str = "both_strands_oriented",
        stratify_by_frame: bool = True, stratify_by_region: bool = True, stratify_by_kmer: bool = True, seed: int = 0,
    ) -> None:
        if int(d_min) < 1 or int(d_max) < int(d_min) or (k_twins is not None and int(k_twins) < 1):
            raise ValueError(f"Invalid band [{d_min}, {d_max}] or k_twins={k_twins}")
        ewm, sm = str(edge_weight_mode).lower(), str(strand_mode).lower()
        if ewm not in ("symmetric_harmonic", "metropolis_hastings", "unweighted") or sm not in ("both_strands_oriented", "same_strand", "unoriented"):
            raise ValueError(f"Unsupported mode: edge={edge_weight_mode!r}, strand={strand_mode!r}")
        self.d_min, self.d_max, self.k_twins = int(d_min), int(d_max), (None if k_twins is None else int(k_twins))
        self.edge_weight_mode, self.strand_mode, self.seed = ewm, sm, int(seed)
        self.stratify_by_frame, self.stratify_by_region, self.stratify_by_kmer = bool(stratify_by_frame), bool(stratify_by_region), bool(stratify_by_kmer)

    def _edge_mult(self, d_i: np.ndarray, d_j: np.ndarray, pi_i: np.ndarray, pi_j: np.ndarray) -> np.ndarray:
        if self.edge_weight_mode == "unweighted":
            return np.ones_like(d_j, dtype=np.float64)
        a, b = d_i * pi_j, d_j * pi_i
        return (2.0 * a) / (a + b) if self.edge_weight_mode == "symmetric_harmonic" else np.minimum(1.0, a / b)

    def _orient(self, features: np.ndarray, strands: np.ndarray) -> np.ndarray:
        arr = np.asarray(features)
        if self.strand_mode == "unoriented" or not np.iscomplexobj(arr):
            return arr.astype(np.complex128 if np.iscomplexobj(arr) else np.float64, copy=False)
        out = arr.astype(np.complex128, copy=True)
        out[strands == -1] = np.conj(out[strands == -1])
        return out

    def _pair_step(
        self, d_i: float, d_j: np.ndarray, pi_i: float, pi_j: np.ndarray, scale: float, ev_f: np.ndarray, tw_f: np.ndarray
    ) -> tuple[np.ndarray, float, float]:
        d_ia, pi_ia = np.full(d_j.size, d_i), np.full(d_j.size, pi_i)
        m_ij, m_ji = self._edge_mult(d_ia, d_j, pi_ia, pi_j), self._edge_mult(d_j, d_ia, pi_j, pi_ia)
        bal, w_ij = float(np.max(np.abs((pi_ia / d_ia) * m_ij - (pi_j / d_j) * m_ji))), scale * m_ij / float(d_j.size)
        w_sum = float(np.sum(w_ij))
        return w_sum * ev_f - (w_ij @ tw_f), w_sum, bal

    def match_local_band(
        self, positions: Sequence[int] | np.ndarray, features: Sequence[Any] | np.ndarray,
        event_indices: Sequence[int] | np.ndarray, *, strands: Sequence[Any] | np.ndarray | None = None,
        coding_frame: Sequence[Any] | np.ndarray | None = None, region_class: Sequence[Any] | np.ndarray | None = None,
        kmer_code: Sequence[int] | np.ndarray | None = None, chrom_ids: Sequence[Any] | np.ndarray | None = None,
        exposures: Sequence[float] | np.ndarray | None = None,
        node_block_ids: Sequence[Any] | np.ndarray | None = None,
        event_block_ids: Sequence[Any] | np.ndarray | None = None,
        block_ids: Any = None,
    ) -> TwinMatchResult:
        """Estimate event-minus-twin contrast across discrete genomic strata."""
        if block_ids is not None:
            raise ValueError("Ambiguous legacy 'block_ids' is forbidden; pass 'node_block_ids' or 'event_block_ids'")
        if node_block_ids is not None and event_block_ids is not None:
            raise ValueError("Pass at most one of 'node_block_ids' or 'event_block_ids', not both")
        pos = np.asarray(positions, dtype=np.int64)
        if pos.ndim != 1 or pos.size == 0:
            raise ValueError("positions must be non-empty 1-D integer array")
        n, feat_raw, ev_idx = int(pos.size), np.asarray(features), np.asarray(event_indices, dtype=np.int64)
        if feat_raw.shape[0] != n or feat_raw.ndim not in (1, 2) or ev_idx.ndim != 1 or (ev_idx.size > 0 and (np.any(ev_idx < 0) or np.any(ev_idx >= n))):
            raise ValueError("Invalid features or event_indices shape/bounds")
        resolved_ev_blocks: np.ndarray | None = None
        if node_block_ids is not None:
            nb_arr = np.asarray(node_block_ids)
            if nb_arr.shape != (n,):
                raise ValueError(f"node_block_ids must have shape ({n},), got {nb_arr.shape}")
            resolved_ev_blocks = nb_arr[ev_idx]
        elif event_block_ids is not None:
            eb_arr = np.asarray(event_block_ids)
            if eb_arr.shape != (ev_idx.size,):
                raise ValueError(f"event_block_ids must have shape ({ev_idx.size},), got {eb_arr.shape}")
            resolved_ev_blocks = eb_arr
        st = _enc_strands(strands, n)
        feat = self._orient(feat_raw, st)
        fr = _enc_labels(coding_frame if self.stratify_by_frame else None, n, CODING_FRAMES, "coding_frame")
        rg = _enc_labels(region_class if self.stratify_by_region else None, n, REGION_CLASSES, "region_class")
        km = _enc_labels(kmer_code if self.stratify_by_kmer else None, n, None, "kmer_code")
        ch = _enc_labels(chrom_ids, n, None, "chrom_ids")
        st_k = st.astype(np.int64) if self.strand_mode == "same_strand" else np.zeros(n, dtype=np.int64)
        pi = np.ones(n, dtype=np.float64) if exposures is None else np.asarray(exposures, dtype=np.float64)
        if pi.shape != (n,) or np.any(~np.isfinite(pi)) or np.any(pi <= 0.0):
            raise ValueError("exposures must be finite positive of shape (N,)")
        order = np.lexsort((pos, km, fr, rg, st_k, ch))
        ks = np.column_stack((ch[order], st_k[order], rg[order], fr[order], km[order]))
        starts = np.concatenate(([0], np.flatnonzero(np.any(ks[1:] != ks[:-1], axis=1)) + 1))
        ends = np.concatenate((starts[1:], [n]))
        inv_r = np.empty(n, dtype=np.int64)
        inv_r[order] = np.arange(n, dtype=np.int64)
        ev_r = inv_r[ev_idx]
        ev_b = np.searchsorted(ends, ev_r, side="right")
        rng, is_1d = np.random.default_rng(self.seed), (feat.ndim == 1)
        f2 = feat[:, None] if is_1d else feat
        deltas = np.zeros((ev_idx.size, f2.shape[1]), dtype=np.complex128 if np.iscomplexobj(feat) else np.float64)
        weights, matched, max_bal = np.zeros(ev_idx.size), np.zeros(ev_idx.size, dtype=bool), 0.0
        ev_by_b = np.argsort(ev_b, kind="mergesort")
        b_uniq, b_s = np.unique(ev_b[ev_by_b], return_index=True)
        for bi, bs, be in zip(b_uniq.tolist(), b_s.tolist(), np.concatenate((b_s[1:], [ev_idx.size])).tolist()):
            lo, hi = int(starts[bi]), int(ends[bi])
            b_orig = order[lo:hi]
            bp, bpi = pos[b_orig], pi[b_orig]
            l_lo, l_hi = np.searchsorted(bp, bp - self.d_max, "left"), np.searchsorted(bp, bp - self.d_min, "right")
            r_lo, r_hi = np.searchsorted(bp, bp + self.d_min, "left"), np.searchsorted(bp, bp + self.d_max, "right")
            deg = (l_hi - l_lo) + (r_hi - r_lo)
            for ek in ev_by_b[bs:be].tolist():
                loc = int(ev_r[ek]) - lo
                d_i = int(deg[loc])
                if d_i <= 0:
                    continue
                nbr = np.concatenate((np.arange(int(l_lo[loc]), int(l_hi[loc])), np.arange(int(r_lo[loc]), int(r_hi[loc]))))
                if self.k_twins is not None and d_i > self.k_twins:
                    nbr = nbr[rng.choice(d_i, size=self.k_twins, replace=False)]
                d_vec, w_s, bal = self._pair_step(float(d_i), deg[nbr].astype(np.float64), float(bpi[loc]), bpi[nbr], 1.0, f2[int(b_orig[loc])], f2[b_orig[nbr]])
                deltas[ek], weights[ek], matched[ek], max_bal = d_vec, w_s, True, max(max_bal, bal)
        return self._finalize(deltas, weights, matched, is_1d, max_bal, resolved_ev_blocks, ev_idx)

    def match_graph(
        self, n_nodes: int, edges: Sequence[tuple[int, int]] | np.ndarray, features: Sequence[Any] | np.ndarray,
        *, event_weights: Sequence[float] | np.ndarray | None = None, exposures: Sequence[float] | np.ndarray | None = None,
        strands: Sequence[Any] | np.ndarray | None = None, exhaustive: bool = True,
    ) -> TwinMatchResult:
        """Exact or sampled twin contrast on an explicit undirected graph (e.g. star graph)."""
        n = int(n_nodes)
        if n < 2:
            raise ValueError(f"n_nodes must be >= 2, got {n}")
        feat = self._orient(np.asarray(features), _enc_strands(strands, n))
        pi = np.ones(n, dtype=np.float64) if exposures is None else np.asarray(exposures, dtype=np.float64)
        ev_w = pi.copy() if event_weights is None else np.asarray(event_weights, dtype=np.float64)
        if feat.shape[0] != n or feat.ndim not in (1, 2) or pi.shape != (n,) or np.any(pi <= 0.0) or ev_w.shape != (n,) or np.any(ev_w < 0.0):
            raise ValueError("Invalid graph matcher inputs")

        adj: list[list[int]] = [[] for _ in range(n)]
        seen: set[tuple[int, int]] = set()
        for u_r, v_r in np.asarray(edges, dtype=np.int64).reshape(-1, 2).tolist():
            u, v = int(u_r), int(v_r)
            if u == v or not (0 <= u < n and 0 <= v < n):
                raise ValueError(f"Invalid undirected edge ({u}, {v})")
            key = (u, v) if u < v else (v, u)
            if key not in seen:
                seen.add(key); adj[u].append(v); adj[v].append(u)
        deg, is_1d, rng = np.array([len(nb) for nb in adj], dtype=np.float64), (feat.ndim == 1), np.random.default_rng(self.seed)
        f2 = feat[:, None] if is_1d else feat
        deltas = np.zeros((n, f2.shape[1]), dtype=np.complex128 if np.iscomplexobj(feat) else np.float64)
        weights, matched, max_bal = np.zeros(n), np.zeros(n, dtype=bool), 0.0
        for i in range(n):
            if ev_w[i] <= 0.0 or deg[i] <= 0.0:
                continue
            nbr = np.asarray(adj[i], dtype=np.int64)
            if (not exhaustive) and self.k_twins is not None and nbr.size > self.k_twins:
                nbr = nbr[rng.choice(nbr.size, size=self.k_twins, replace=False)]
            d_vec, w_s, bal = self._pair_step(deg[i], deg[nbr], pi[i], pi[nbr], ev_w[i], f2[i], f2[nbr])
            deltas[i], weights[i], matched[i], max_bal = d_vec, w_s, True, max(max_bal, bal)
        return self._finalize(deltas, weights, matched, is_1d, max_bal, None, np.arange(n))

    def _finalize(
        self, deltas: np.ndarray, weights: np.ndarray, matched: np.ndarray, is_1d: bool,
        max_bal: float, resolved_event_blocks: np.ndarray | None, ev_idx: np.ndarray,
    ) -> TwinMatchResult:
        n_ev, n_m, w_tot, w2 = int(ev_idx.size), int(np.sum(matched)), float(np.sum(weights)), float(np.sum(weights * weights))
        num = np.sum(deltas, axis=0)
        est = (num / w_tot) if w_tot > 0.0 else np.full_like(num, np.nan)
        blk_cov, n_blks = None, 0
        if resolved_event_blocks is not None and n_m > 0 and w_tot > 0.0 and is_1d:
            uniq_b, inv_b = np.unique(resolved_event_blocks[matched], return_inverse=True)
            n_blks = int(uniq_b.size)
            if n_blks >= 2:
                w_b = np.bincount(inv_b, weights=weights[matched], minlength=n_blks) / w_tot
                if np.iscomplexobj(deltas):
                    re_b = np.bincount(inv_b, weights=np.real(deltas[matched, 0]), minlength=n_blks) / w_tot
                    im_b = np.bincount(inv_b, weights=np.imag(deltas[matched, 0]), minlength=n_blks) / w_tot
                    em = np.column_stack((re_b - w_b * float(np.real(est[0])), im_b - w_b * float(np.imag(est[0]))))
                    blk_cov = (n_blks / (n_blks - 1.0)) * (em.T @ em)
                else:
                    ev_b = np.bincount(inv_b, weights=deltas[matched, 0], minlength=n_blks) / w_tot - w_b * float(est[0])
                    blk_cov = np.array([[float((n_blks / (n_blks - 1.0)) * (ev_b @ ev_b))]])
        est_o: Any = (complex(est[0]) if np.iscomplexobj(est) else float(est[0])) if is_1d else est
        num_o: Any = (complex(num[0]) if np.iscomplexobj(num) else float(num[0])) if is_1d else num
        return TwinMatchResult(est_o, num_o, w_tot, (w_tot / n_m) if n_m > 0 else 0.0, (w_tot * w_tot / w2) if w2 > 0.0 else 0.0,
                               n_ev, n_m, n_ev - n_m, self.edge_weight_mode, self.strand_mode, max_bal, blk_cov, n_blks)

# --- 4. Overdispersed Binomial / NB Fit-Null-Once 91-Frequency Score Scan ---

@dataclass(frozen=True)
class OverdispersedScanResult:
    """91-freq scan output (`p_f0_clustered` primary; `p_f0_lrt_unclustered_diagnostic` ignores blocks & quasi-phi)."""
    family: str; freqs: np.ndarray; periods_bp: np.ndarray; f0_index: int; d_per_freq: int
    n_obs: int; n_blocks: int; nuisance_rank: int; dispersion_phi: float
    rho_bb: float | None; nb_alpha: float | None; gamma_null: np.ndarray
    score_vectors: np.ndarray; info_res: np.ndarray; beta_onestep: np.ndarray
    score_stat_model: np.ndarray; p_model: np.ndarray; score_stat_sandwich: np.ndarray
    p_sandwich: np.ndarray; p_f0_clustered: float; p_f0_sandwich: float; p_f0_model: float; p_fwer_on: float
    lrt_stat_f0_unclustered_diagnostic: float | None; p_f0_lrt_unclustered_diagnostic: float | None
    beta_f0_mle: np.ndarray | None; rival_best_index: int; rival_best_period_bp: float; rival_margin_f0: float
    rival_margin_lower_95: float; simultaneous_beats_offband: bool; r_nb_ratio: float; max_orthogonality_err: float

def _prep_x(x_nuis: np.ndarray | None, n: int, add_intercept: bool) -> np.ndarray:
    if x_nuis is None:
        return np.ones((n, 1), dtype=np.float64)
    x = np.asarray(x_nuis, dtype=np.float64)
    x = x[:, None] if x.ndim == 1 else x
    if x.ndim != 2 or x.shape[0] != n or not np.all(np.isfinite(x)):
        raise ValueError(f"x_nuisance must be finite 2-D with {n} rows, got {x.shape}")
    if add_intercept and not np.any(np.all(np.isclose(x, x[0:1, :], atol=1e-12), axis=0) & (np.abs(x[0, :]) > 1e-12)):
        x = np.column_stack((np.ones(n, dtype=np.float64), x))
    return x

def _damped_irls(
    x: np.ndarray, g_init: np.ndarray, obj_fn: Callable[[np.ndarray], float],
    gw_fn: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]], ridge: float, max_iter: int = 35,
) -> np.ndarray:
    g, cur, eye_p = g_init.copy(), obj_fn(g_init), ridge * np.eye(x.shape[1], dtype=np.float64)
    for _ in range(max_iter):
        grad_eta, w = gw_fn(g)
        step = np.linalg.lstsq((x.T * w) @ x + eye_p, x.T @ grad_eta - ridge * g, rcond=1e-12)[0]
        if float(np.max(np.abs(step))) < 1e-9:
            break
        a_s = 1.0
        for _ in range(12):
            cand = g + a_s * step
            val = obj_fn(cand)
            if val >= cur - 1e-10:
                g, cur = cand, val
                break
            a_s *= 0.5
        else:
            g, cur = g + a_s * step, obj_fn(g + a_s * step)
    return g

def _binom_ll(k: np.ndarray, nt: np.ndarray, mu: np.ndarray, inv_d: np.ndarray) -> float:
    return float(np.sum(inv_d * (k * np.log(np.maximum(mu, 1e-15)) + (nt - k) * np.log(np.maximum(1.0 - mu, 1e-15)))))

def _nb_ll_mu(y: np.ndarray, mu: np.ndarray, a_nb: float) -> float:
    if a_nb <= 1e-10:
        return float(np.sum(y * np.log(np.maximum(mu, 1e-15)) - mu - gammaln(y + 1.0)))
    th = 1.0 / a_nb
    return float(np.sum(gammaln(y + th) - gammaln(th) - gammaln(y + 1.0) + th * np.log(th / (th + mu)) + y * np.log(np.maximum(mu, 1e-15) / (th + mu))))

def _fit_binom_irls(x: np.ndarray, k: np.ndarray, nt: np.ndarray, off: np.ndarray, inv_d: np.ndarray, ridge: float) -> tuple[np.ndarray, np.ndarray]:
    g0 = np.zeros(x.shape[1], dtype=np.float64)
    cc = np.flatnonzero(np.all(np.isclose(x, 1.0, atol=1e-12), axis=0))
    if cc.size > 0:
        p0 = float(np.clip((np.sum(k) + 0.5) / (np.sum(nt) + 1.0), 1e-4, 1.0 - 1e-4))
        g0[int(cc[0])] = math.log(p0 / (1.0 - p0)) - float(np.mean(off))
    obj = lambda g: _binom_ll(k, nt, expit(np.clip(x @ g + off, -25.0, 25.0)), inv_d) - 0.5 * ridge * float(g @ g)
    def gw(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        mu = expit(np.clip(x @ g + off, -25.0, 25.0))
        return inv_d * (k - nt * mu), np.maximum(inv_d * nt * mu * (1.0 - mu), 1e-12)
    gamma = _damped_irls(x, g0, obj, gw, ridge)
    return gamma, expit(np.clip(x @ gamma + off, -25.0, 25.0))

def _fit_nb2_irls(x: np.ndarray, y: np.ndarray, off: np.ndarray, ridge: float, fixed_alpha: float | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    g0 = np.zeros(x.shape[1], dtype=np.float64)
    cc = np.flatnonzero(np.all(np.isclose(x, 1.0, atol=1e-12), axis=0))
    if cc.size > 0:
        g0[int(cc[0])] = math.log(max(float(np.sum(y)) / max(float(np.sum(np.exp(off))), 1e-12), 1e-6))
    _ll = lambda g, a_nb: _nb_ll_mu(y, np.exp(np.clip(x @ g + off, -20.0, 20.0)), a_nb) - 0.5 * ridge * float(g @ g)
    def _fg(g_in: np.ndarray, a_nb: float) -> np.ndarray:
        def gw(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            mu = np.exp(np.clip(x @ g + off, -20.0, 20.0))
            dn = 1.0 + a_nb * mu
            return (y - mu) / dn, np.maximum(mu / dn, 1e-12)
        return _damped_irls(x, g_in, lambda g: _ll(g, a_nb), gw, ridge, max_iter=30)
    a_nb = 0.0 if fixed_alpha is None else max(0.0, float(fixed_alpha))
    gamma = _fg(g0, a_nb)
    if fixed_alpha is None:
        for _ in range(8):
            res = minimize_scalar(lambda la: -_ll(gamma, math.exp(la)), bounds=(-12.0, 6.0), method="bounded", options={"xatol": 1e-5})
            a_c = 0.0 if _ll(gamma, 0.0) >= _ll(gamma, math.exp(float(res.x))) else math.exp(float(res.x))
            g_n = _fg(gamma, a_c)
            if abs(a_c - a_nb) < 1e-5 and float(np.max(np.abs(g_n - gamma))) < 1e-6:
                gamma, a_nb = g_n, a_c
                break
            gamma, a_nb = g_n, a_c
    return gamma, np.exp(np.clip(x @ gamma + off, -20.0, 20.0)), a_nb

def _qform_p(u: np.ndarray, cov: np.ndarray, df_d: float | None) -> tuple[float, float]:
    if u.size == 1:
        v = float(cov[0, 0])
        if v <= 1e-24:
            return 0.0, 1.0
        st = float(u[0] * u[0]) / v
        return st, (float(chi2.sf(st, 1)) if df_d is None else float(f_dist.sf(st, 1.0, df_d)))
    eigs, vecs = np.linalg.eigh(0.5 * (cov + cov.T))
    if float(eigs[-1]) <= 1e-24:
        return 0.0, 1.0
    keep = eigs > 1e-12 * float(eigs[-1])
    de, pr = int(np.sum(keep)), vecs[:, keep].T @ u
    st = float(np.sum((pr * pr) / eigs[keep]))
    if df_d is None or df_d <= de:
        return st, float(chi2.sf(st, de))
    df2 = max(1.0, df_d - de + 1.0)
    return st, float(f_dist.sf((df2 / (de * df_d)) * st, float(de), df2))

def _studentized_wild_t2(e_on: np.ndarray, w_blk: np.ndarray, dof_s: float, signs: np.ndarray) -> np.ndarray:
    s0, w2 = np.einsum("bfi,bfj->fij", e_on, e_on), float(np.sum(w_blk * w_blk))
    a, c = np.einsum("rb,bfd->rfd", signs, e_on), np.einsum("rb,bfd->rfd", signs * w_blk[None, :], e_on)
    vw = dof_s * (s0[None] - np.einsum("rfi,rfj->rfij", c, a) - np.einsum("rfi,rfj->rfij", a, c) + w2 * np.einsum("rfi,rfj->rfij", a, a))
    if e_on.shape[2] == 1:
        return (a[..., 0] ** 2) / np.maximum(vw[..., 0, 0], 1e-24)
    v00, v01, v11, a0, a1 = vw[..., 0, 0], vw[..., 0, 1], vw[..., 1, 1], a[..., 0], a[..., 1]
    det, tr = v00 * v11 - v01 * v01, np.maximum(v00 + v11, 1e-24)
    ok = det > 1e-18 * tr * tr
    return np.where(ok, (v11 * a0 * a0 - 2.0 * v01 * a0 * a1 + v00 * a1 * a1) / np.where(ok, det, 1.0), (a0 * a0 + a1 * a1) / tr)

def fit_overdispersed_null_and_scan_91freq(
    y: Sequence[float] | np.ndarray, z_candidates: np.ndarray, *, family: str = "quasi_binomial",
    n_trials: Sequence[float] | np.ndarray | None = None, x_nuisance: np.ndarray | None = None,
    offset: Sequence[float] | np.ndarray | None = None, block_ids: Sequence[Any] | np.ndarray | None = None,
    grid: CompetitorGrid | None = None, add_intercept: bool = True, ridge_nuisance: float = 1e-8,
    compute_f0_lrt: bool = True, n_boot: int = 250, seed: int = 0,
) -> OverdispersedScanResult:
    """Fit nuisance-only overdispersed GLM ONCE and scan all 91 competitor frequencies.

    Primary `f0` inference is `p_f0_clustered` (block-clustered overdispersed sandwich/score).
    `p_f0_lrt_unclustered_diagnostic` is diagnostic-only: it ignores block clustering and quasi-dispersion.
    """
    fam = str(family).lower()
    if fam not in ("quasi_binomial", "beta_binomial", "negbin"):
        raise ValueError(f"Unsupported family={family!r}")
    y_arr = np.asarray(y, dtype=np.float64)
    if y_arr.ndim != 1 or y_arr.size < 4 or not np.all(np.isfinite(y_arr)):
        raise ValueError("y must be finite 1-D with length >= 4")
    n, g = int(y_arr.size), (build_competitor_grid() if grid is None else grid)
    nf, z_raw = int(g.freqs.size), np.asarray(z_candidates)
    if np.iscomplexobj(z_raw) and z_raw.shape == (n, nf):
        z_arr, dfq = np.stack((np.real(z_raw), np.imag(z_raw)), axis=-1).astype(np.float64), 2
    elif (not np.iscomplexobj(z_raw)) and z_raw.ndim == 2 and z_raw.shape == (n, nf):
        z_arr, dfq = z_raw.astype(np.float64)[:, :, None], 1
    elif (not np.iscomplexobj(z_raw)) and z_raw.ndim == 3 and z_raw.shape == (n, nf, 2):
        z_arr, dfq = z_raw.astype(np.float64), 2
    else:
        raise ValueError(f"z_candidates shape {z_raw.shape} incompatible with (N={n}, F={nf})")
    if not np.all(np.isfinite(z_arr)):
        raise ValueError("z_candidates must be finite")
    off = np.zeros(n, dtype=np.float64) if offset is None else np.asarray(offset, dtype=np.float64)
    if off.shape != (n,) or not np.all(np.isfinite(off)):
        raise ValueError(f"offset must be finite with shape ({n},)")
    x = _prep_x(x_nuisance, n, add_intercept)

    rho_bb, nb_alpha = None, None
    if fam in ("quasi_binomial", "beta_binomial"):
        if n_trials is None:
            raise ValueError(f"family={fam!r} requires n_trials")
        nt = np.asarray(n_trials, dtype=np.float64)
        if nt.shape != (n,) or np.any(~np.isfinite(nt)) or np.any(nt <= 0.0) or np.any(y_arr < 0.0) or np.any(y_arr > nt + 1e-9):
            raise ValueError("Invalid binomial counts y or n_trials")
        gamma0, mu0 = _fit_binom_irls(x, y_arr, nt, off, np.ones(n), ridge_nuisance)
        vb = np.maximum(nt * mu0 * (1.0 - mu0), 1e-12)
        ut, st, _ = np.linalg.svd(x * np.sqrt(vb)[:, None], full_matrices=False)
        kt = st > 1e-12 * max(float(st[0]), 1e-15)
        r0, h_d, pearson = int(np.sum(kt)), np.sum(ut[:, kt] ** 2, axis=1), float(np.sum(((y_arr - nt * mu0) ** 2) / vb))
        if fam == "quasi_binomial":
            phi = max(1.0, pearson / max(n - r0, 1))
            r_eff, w = (y_arr - nt * mu0) / phi, vb / phi
        else:
            dr = float(np.sum((1.0 - h_d) * (nt - 1.0)))
            rho_bb = 0.0 if dr <= 1e-12 else float(np.clip((pearson - (n - r0)) / dr, 0.0, 0.99))
            inv_d = 1.0 / (1.0 + (nt - 1.0) * rho_bb)
            gamma0, mu0 = _fit_binom_irls(x, y_arr, nt, off, inv_d, ridge_nuisance)
            vb = np.maximum(nt * mu0 * (1.0 - mu0), 1e-12)
            r_eff, w, phi = (y_arr - nt * mu0) * inv_d, vb * inv_d, float(1.0 + (float(np.mean(nt)) - 1.0) * rho_bb)
    else:
        if np.any(y_arr < 0.0):
            raise ValueError("Negative-Binomial counts y must be non-negative")
        gamma0, mu0, nb_alpha = _fit_nb2_irls(x, y_arr, off, ridge_nuisance)
        dn = 1.0 + nb_alpha * mu0
        r_eff, w, phi = (y_arr - mu0) / dn, np.maximum(mu0 / dn, 1e-12), float(1.0 + nb_alpha * float(np.mean(mu0)))

    sw = np.sqrt(w)
    isw = np.where(w > 0.0, 1.0 / np.maximum(sw, 1e-300), 0.0)
    ux, sx, _ = np.linalg.svd(x * sw[:, None], full_matrices=False)
    qx = ux[:, sx > 1e-12 * max(float(sx[0]), 1e-15)]
    n_rank, zm = int(qx.shape[1]), z_arr.reshape(n, nf * dfq)
    zp_m = zm - isw[:, None] * (qx @ (qx.T @ (zm * sw[:, None])))
    orth_err, z_perp = float(np.max(np.abs((zp_m * w[:, None]).T @ x))) / max(float(np.sum(w)), 1.0), zp_m.reshape(n, nf, dfq)
    if block_ids is None:
        nb, u_blk, w_blk = n, r_eff[:, None, None] * z_perp, w / max(float(np.sum(w)), 1e-30)
        dof_s, df_d = n / max(float(n - n_rank), 1.0), max(1.0, float(n - n_rank - dfq))
    else:
        ba = np.asarray(block_ids)
        if ba.shape != (n,):
            raise ValueError(f"block_ids must have shape ({n},)")
        ub, ib = np.unique(ba, return_inverse=True)
        nb = int(ub.size)
        if nb < dfq + 2:
            raise ValueError(f"Need at least {dfq + 2} distinct blocks, got {nb}")
        u_bf = np.zeros((nb, nf * dfq), dtype=np.float64)
        np.add.at(u_bf, ib, (r_eff[:, None, None] * z_perp).reshape(n, nf * dfq))
        u_blk, wr = u_bf.reshape(nb, nf, dfq), np.bincount(ib, weights=w, minlength=nb)
        w_blk, dof_s, df_d = wr / max(float(np.sum(wr)), 1e-30), nb / (nb - 1.0), float(nb - 1)
    u_tot = np.sum(u_blk, axis=0)
    e_blk = u_blk - w_blk[:, None, None] * u_tot[None, :, :]
    info_res, cov_s = np.einsum("nfi,n,nfj->fij", z_perp, w, z_perp), dof_s * np.einsum("bfi,bfj->fij", e_blk, e_blk)
    beta1, sm, pm, ss, ps = np.zeros((nf, dfq)), np.zeros(nf), np.ones(nf), np.zeros(nf), np.ones(nf)
    for fi in range(nf):
        sm[fi], pm[fi] = _qform_p(u_tot[fi], info_res[fi], None)
        ss[fi], ps[fi] = _qform_p(u_tot[fi], cov_s[fi], df_d)
        beta1[fi] = np.linalg.lstsq(info_res[fi], u_tot[fi], rcond=1e-10)[0]
    lrt_s, lrt_p, b_mle, f0 = None, None, None, int(g.f0_index)
    if compute_f0_lrt:
        x_alt = np.column_stack((x, z_arr[:, f0, :]))
        if fam in ("quasi_binomial", "beta_binomial"):
            id0 = np.full(n, 1.0 / phi) if fam == "quasi_binomial" else (1.0 / (1.0 + (nt - 1.0) * float(rho_bb or 0.0)))
            ga, ma = _fit_binom_irls(x_alt, y_arr, nt, off, id0, ridge_nuisance)
            ll0, ll1 = _binom_ll(y_arr, nt, mu0, id0), _binom_ll(y_arr, nt, ma, id0)
        else:
            a0 = float(nb_alpha or 0.0)
            ga, ma, _ = _fit_nb2_irls(x_alt, y_arr, off, ridge_nuisance, fixed_alpha=a0)
            ll0, ll1 = _nb_ll_mu(y_arr, mu0, a0), _nb_ll_mu(y_arr, ma, a0)
        lrt_s = max(0.0, 2.0 * (ll1 - ll0))
        lrt_p, b_mle = float(chi2.sf(lrt_s, dfq)), ga[-dfq:].copy()
    on_i, off_i = np.flatnonzero(g.target_band_mask), np.flatnonzero(g.offband_rival_mask)
    obs_on, r_best = float(np.max(ss[on_i])), int(off_i[int(np.argmax(ss[off_i]))])
    obs_off, rng, nbd = float(ss[r_best]), np.random.default_rng(seed), max(50, int(n_boot))
    signs = rng.choice(np.array([-1.0, 1.0]), size=(nbd, nb))
    p_fwer = float((1 + np.sum(np.max(_studentized_wild_t2(e_blk[:, on_i, :], w_blk, dof_s, signs), axis=1) >= obs_on - 1e-12 * max(obs_on, 1.0))) / (nbd + 1))
    c_inv = np.stack([np.linalg.pinv(cov_s[fi], rcond=1e-10) for fi in range(nf)], axis=0)
    bw = rng.exponential(scale=1.0, size=(nbd, nb))
    bw *= nb / np.sum(bw, axis=1, keepdims=True)
    u_b = np.einsum("rb,bfd->rfd", bw, u_blk)
    t2_b = np.einsum("rfi,fij,rfj->rf", u_b, c_inv, u_b)
    m_lo95 = float(np.quantile(t2_b[:, f0] - np.max(t2_b[:, off_i], axis=1), 0.05))

    return OverdispersedScanResult(
        fam, g.freqs.copy(), g.periods_bp.copy(), f0, dfq, n, nb, n_rank, phi, rho_bb, nb_alpha, gamma0, u_tot,
        info_res, beta1, sm, pm, ss, ps, float(ps[f0]), float(ps[f0]), float(pm[f0]), p_fwer, lrt_s, lrt_p, b_mle, r_best,
        float(g.periods_bp[r_best]), float(ss[f0] - obs_off), m_lo95, bool(m_lo95 > 0.0), obs_on / max(obs_off, 1e-12), orth_err,
    )
