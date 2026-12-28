"""Exact conditional site-choice likelihood and Fit-Null-Once W-metric score scanner.

Implements the reference statistical engine specified in `core_method_synthesis.md` (§2B)
and `docs/mega_investigation/RECOMMENDATIONS.md` (§2B):

1. Exact Conditional Independent Bernoulli Subset Likelihood for risk sets
   (`plant x tissue x 500-bp tile`) of `m` eligible candidates and observed
   distinct used subset `S` (`k = |S|`):
       log P(S | k) = sum_{j in S} eta_j - log([u^k] prod_{j=1}^m (1 + u exp(eta_j)))
   computed via a shift-invariant log-space elementary symmetric polynomial DP
   (`O(m * min(k, m - k))`), with exact marginal inclusion probabilities
   `pi_j = P(j in S | k)` and exact matrix-free covariance-vector products
   `W_s @ Z = nabla^2 A_k(eta) @ Z` via forward-over-reverse differentiation of
   the DP table (zero dense `m x m` allocations).
2. Conditional Multinomial comparator (`k` i.i.d. draws from softmax probabilities)
   for repeated-count / ascertainment checks.
3. Penalized MLE fitting (`fit_conditional_choice`) via damped Newton-Raphson
   (using matrix-free `W_s @ X_s` Fisher products) or L-BFGS-B.
4. Fast Fit-Null-Once `W`-metric orthogonalized score & residual Fisher
   information scanner (`FitNullOnceScanner`) with Astra's mandatory safeguards:
   - Strict fixed-support and fixed-weights verification across frequencies;
   - Explicit refusal of `tissue x phase` / interaction scanning under a single
     frequency-invariant null, paired with `scan_interaction_with_per_freq_main_effect`;
   - Rank-checked SVD/QR orthogonalization on identifiable nuisance columns;
   - Score vs full-refit boundary benchmarking (`benchmark_score_vs_refit`);
   - Effect sizes and predictive gains computed strictly from actual model fits.

Runtime guards never rely on `assert` and remain active under `python3 -O`.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from typing import Any, Callable, Mapping, Optional, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, gammaln, logsumexp
from scipy.stats import chi2


_VALID_FAMILIES = ("bernoulli", "multinomial")


def _as_1d_float(arr: Any, name: str) -> np.ndarray:
    out = np.asarray(arr, dtype=np.float64)
    if out.ndim != 1:
        raise ValueError(f"{name} must be 1-D, got shape {out.shape}")
    if out.size == 0:
        raise ValueError(f"{name} must be non-empty")
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must contain only finite values")
    return out


def _as_2d_float(arr: Any, name: str, expected_rows: Optional[int] = None) -> np.ndarray:
    out = np.asarray(arr, dtype=np.float64)
    if out.ndim == 1:
        out = out[:, None]
    if out.ndim != 2:
        raise ValueError(f"{name} must be 1-D or 2-D, got shape {out.shape}")
    if expected_rows is not None and out.shape[0] != expected_rows:
        raise ValueError(
            f"{name} has {out.shape[0]} rows, expected {expected_rows}"
        )
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must contain only finite values")
    return out


def _validate_binary_y(y: Any, m: int) -> np.ndarray:
    arr = np.asarray(y, dtype=np.float64)
    if arr.ndim != 1 or arr.shape[0] != m:
        raise ValueError(f"y must be 1-D of length {m}, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError("y must contain only finite values")
    if not np.all((arr == 0.0) | (arr == 1.0)):
        raise ValueError(
            "Conditional Bernoulli likelihood requires binary y in {0, 1}"
        )
    return arr.astype(np.int64)


def _validate_count_y(y: Any, m: int) -> np.ndarray:
    arr = np.asarray(y, dtype=np.float64)
    if arr.ndim != 1 or arr.shape[0] != m:
        raise ValueError(f"y must be 1-D of length {m}, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError("y must contain only finite values")
    if np.any(arr < 0.0) or not np.all(arr == np.floor(arr)):
        raise ValueError(
            "Conditional Multinomial likelihood requires non-negative integer counts"
        )
    return arr.astype(np.int64)


def _hash_arrays(*arrays: np.ndarray) -> str:
    h = hashlib.sha256()
    for a in arrays:
        arr = np.ascontiguousarray(a)
        h.update(str(arr.shape).encode("ascii"))
        h.update(str(arr.dtype).encode("ascii"))
        h.update(arr.tobytes())
    return h.hexdigest()


@dataclass(frozen=True)
class ConditionalSetState:
    """Exact conditional likelihood evaluation and matrix-free W operator for one risk set."""

    family: str
    m: int
    k: int
    informative: bool
    loglik: float
    log_normalizer: float
    pi: np.ndarray  # Expected selection indicator/count E[y | k], shape (m,)
    residual: np.ndarray  # y - E[y | k], shape (m,)
    # Internal DP / softmax state for exact O(m * min(k, m - k)) W_s @ Z products:
    _mode: str  # "uninformative", "softmax_bernoulli", "dp_bernoulli", "multinomial"
    _k_eff: int
    _p_table: Optional[np.ndarray] = None  # shape (m, k_eff + 1)
    _q_table: Optional[np.ndarray] = None  # shape (m, k_eff + 1)
    _bar_l_table: Optional[np.ndarray] = None  # shape (m + 1, k_eff + 1)
    _softmax_p: Optional[np.ndarray] = None  # shape (m,)

    def w_matvec(self, z: np.ndarray) -> np.ndarray:
        """Compute exact W_s @ z = Cov(y | k) @ z without forming dense m x m matrices.

        Supports both 1-D input `(m,)` -> `(m,)` and 2-D input `(m, d)` -> `(m, d)`.
        """
        z_arr = np.asarray(z, dtype=np.float64)
        is_1d = z_arr.ndim == 1
        if is_1d:
            if z_arr.shape[0] != self.m:
                raise ValueError(f"z length {z_arr.shape[0]} != set size {self.m}")
            z_2d = z_arr[:, None]
        elif z_arr.ndim == 2:
            if z_arr.shape[0] != self.m:
                raise ValueError(f"z rows {z_arr.shape[0]} != set size {self.m}")
            z_2d = z_arr
        else:
            raise ValueError(f"z must be 1-D or 2-D, got shape {z_arr.shape}")

        if not np.all(np.isfinite(z_2d)):
            raise ValueError("z must contain only finite values")

        d = z_2d.shape[1]
        if not self.informative or d == 0:
            out = np.zeros((self.m, d), dtype=np.float64)
            return out[:, 0] if is_1d else out

        if self._mode == "softmax_bernoulli":
            if self._softmax_p is None:
                raise RuntimeError("Missing softmax state")
            p = self._softmax_p
            mean_z = p @ z_2d  # (d,)
            out = p[:, None] * (z_2d - mean_z[None, :])
            return out[:, 0] if is_1d else out

        if self._mode == "multinomial":
            if self._softmax_p is None:
                raise RuntimeError("Missing multinomial softmax state")
            p = self._softmax_p
            mean_z = p @ z_2d
            out = float(self.k) * (p[:, None] * (z_2d - mean_z[None, :]))
            return out[:, 0] if is_1d else out

        if self._mode == "dp_bernoulli":
            if (
                self._p_table is None
                or self._q_table is None
                or self._bar_l_table is None
            ):
                raise RuntimeError("Missing DP tables")
            out = _dp_bernoulli_w_matvec(
                self._p_table,
                self._q_table,
                self._bar_l_table,
                self._k_eff,
                z_2d,
            )
            return out[:, 0] if is_1d else out

        raise RuntimeError(f"Unknown internal mode: {self._mode}")


def _dp_bernoulli_forward_backward(
    eta_eff: np.ndarray,
    k_eff: int,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Shift-invariant log-space elementary symmetric polynomial DP (O(m * k_eff)).

    Returns:
        log_normalizer_eff: log([u^k_eff] prod_j (1 + u exp(eta_eff[j])))
        pi_eff: exact inclusion probabilities P(j in S_eff | k_eff), shape (m,)
        p_table, q_table: forward transition probabilities, shape (m, k_eff + 1)
        bar_l_table: backward adjoints P(prefix_count = r | k_eff), shape (m + 1, k_eff + 1)
    """
    m = eta_eff.shape[0]
    c = float(np.max(eta_eff))
    u = eta_eff - c  # u <= 0 everywhere; prevents exp overflow

    p_table = np.zeros((m, k_eff + 1), dtype=np.float64)
    q_table = np.zeros((m, k_eff + 1), dtype=np.float64)

    log_e = np.full(k_eff + 1, -np.inf, dtype=np.float64)
    log_e[0] = 0.0

    for j in range(m):
        u_j = float(u[j])
        r_both = min(j, k_eff)
        if r_both >= 1:
            a = log_e[1 : r_both + 1]
            b = log_e[0:r_both] + u_j
            delta = b - a
            p_j = expit(delta)
            q_j = expit(-delta)
            p_table[j, 1 : r_both + 1] = p_j
            q_table[j, 1 : r_both + 1] = q_j
            next_both = np.logaddexp(a, b)
        else:
            next_both = None

        has_diag = (j + 1) <= k_eff
        if has_diag:
            diag_val = log_e[j] + u_j
            p_table[j, j + 1] = 1.0
            q_table[j, j + 1] = 0.0

        if next_both is not None:
            log_e[1 : r_both + 1] = next_both
        if has_diag:
            log_e[j + 1] = diag_val

    log_normalizer_eff = float(log_e[k_eff] + k_eff * c)

    bar_l_table = np.zeros((m + 1, k_eff + 1), dtype=np.float64)
    bar_l_table[m, k_eff] = 1.0
    pi_eff = np.zeros(m, dtype=np.float64)

    for j in range(m - 1, -1, -1):
        r_hi = min(j + 1, k_eff)
        bar_next = bar_l_table[j + 1]
        p_j = p_table[j, 1 : r_hi + 1]
        q_j = q_table[j, 1 : r_hi + 1]
        bar_next_slice = bar_next[1 : r_hi + 1]

        pi_eff[j] = float(np.dot(bar_next_slice, p_j))
        bar_l_table[j, 0] = bar_next[0]
        bar_l_table[j, 1 : r_hi + 1] = bar_next_slice * q_j
        bar_l_table[j, 0:r_hi] += bar_next_slice * p_j

    return log_normalizer_eff, pi_eff, p_table, q_table, bar_l_table


def _dp_bernoulli_w_matvec(
    p_table: np.ndarray,
    q_table: np.ndarray,
    bar_l_table: np.ndarray,
    k_eff: int,
    z_2d: np.ndarray,
) -> np.ndarray:
    """Exact matrix-free W_s @ Z via forward-over-reverse differentiation of the DP.

    Complexity: O(m * k_eff * d) time, O(m * k_eff * d) temporary memory for dp_table,
    zero `m x m` matrix allocations and zero `exp`/`log` calls.
    """
    m, d = z_2d.shape
    d_l = np.zeros((k_eff + 1, d), dtype=np.float64)
    dp_table = np.zeros((m, k_eff + 1, d), dtype=np.float64)

    for j in range(m):
        z_j = z_2d[j]
        r_both = min(j, k_eff)
        if r_both >= 1:
            p_b = p_table[j, 1 : r_both + 1, None]
            q_b = q_table[j, 1 : r_both + 1, None]
            dl_r = d_l[1 : r_both + 1]
            dl_rm1 = d_l[0:r_both]
            d_delta = dl_rm1 + z_j[None, :] - dl_r
            dp_table[j, 1 : r_both + 1] = (p_b * q_b) * d_delta
            next_both = q_b * dl_r + p_b * (dl_rm1 + z_j[None, :])
        else:
            next_both = None

        has_diag = (j + 1) <= k_eff
        if has_diag:
            diag_dl = d_l[j] + z_j

        if next_both is not None:
            d_l[1 : r_both + 1] = next_both
        if has_diag:
            d_l[j + 1] = diag_dl

    dbar = np.zeros((k_eff + 1, d), dtype=np.float64)
    out = np.zeros((m, d), dtype=np.float64)

    for j in range(m - 1, -1, -1):
        r_hi = min(j + 1, k_eff)
        p_j = p_table[j, 1 : r_hi + 1, None]
        q_j = q_table[j, 1 : r_hi + 1, None]
        bar_next = bar_l_table[j + 1, 1 : r_hi + 1, None]
        dp_j = dp_table[j, 1 : r_hi + 1]
        dbar_next = dbar[1 : r_hi + 1]

        term_inc = dbar_next * p_j + bar_next * dp_j
        out[j] = np.sum(term_inc, axis=0)

        dbar_prev = np.zeros((k_eff + 1, d), dtype=np.float64)
        dbar_prev[0] = dbar[0]
        dbar_prev[1 : r_hi + 1] = dbar_next * q_j - bar_next * dp_j
        dbar_prev[0:r_hi] += term_inc
        dbar = dbar_prev

    return out


def conditional_bernoulli_state(
    eta: np.ndarray,
    y: np.ndarray,
    *,
    use_dp_for_k1: bool = False,
) -> ConditionalSetState:
    """Evaluate exact Conditional Independent Bernoulli subset likelihood for one risk set.

    For a risk set of `m` candidates with linear predictors `eta` (`v_j = exp(eta_j)`)
    and binary observed subset `y` (`k = sum(y)`):
    - If `k == 0` or `k == m`, returns `informative=False`, `loglik=0.0`, `residual=0`.
    - If `0 < k < m`, computes:
        log P(S | k) = sum_{j in S} eta_j - log([u^k] prod_j (1 + u v_j)),
      exact inclusion probabilities `pi_j = P(j in S | k)`, and matrix-free `W_s @ Z`.
    """
    eta_arr = _as_1d_float(eta, "eta")
    m = eta_arr.shape[0]
    y_int = _validate_binary_y(y, m)
    k = int(np.sum(y_int))

    if k == 0 or k == m:
        pi = np.full(m, float(k) / float(m), dtype=np.float64)
        log_norm = 0.0 if k == 0 else float(np.sum(eta_arr))
        return ConditionalSetState(
            family="bernoulli",
            m=m,
            k=k,
            informative=False,
            loglik=0.0,
            log_normalizer=log_norm,
            pi=pi,
            residual=np.zeros(m, dtype=np.float64),
            _mode="uninformative",
            _k_eff=0,
        )

    complement = k > (m - k)
    k_eff = (m - k) if complement else k
    eta_eff = (-eta_arr) if complement else eta_arr

    # Fast O(m) exact softmax path when k_eff == 1 (k == 1 or k == m - 1).
    if k_eff == 1 and not use_dp_for_k1:
        log_norm_eff = float(logsumexp(eta_eff))
        p_eff = np.exp(eta_eff - log_norm_eff)
        if complement:
            pi = 1.0 - p_eff
            log_norm = float(np.sum(eta_arr)) + log_norm_eff
            loglik = float(np.sum(eta_eff[y_int == 0])) - log_norm_eff
        else:
            pi = p_eff
            log_norm = log_norm_eff
            loglik = float(np.sum(eta_arr[y_int == 1])) - log_norm_eff
        return ConditionalSetState(
            family="bernoulli",
            m=m,
            k=k,
            informative=True,
            loglik=float(loglik),
            log_normalizer=float(log_norm),
            pi=pi,
            residual=y_int.astype(np.float64) - pi,
            _mode="softmax_bernoulli",
            _k_eff=1,
            _softmax_p=p_eff,
        )

    log_norm_eff, pi_eff, p_table, q_table, bar_l_table = (
        _dp_bernoulli_forward_backward(eta_eff, k_eff)
    )
    if complement:
        pi = 1.0 - pi_eff
        log_norm = float(np.sum(eta_arr)) + log_norm_eff
        # Shift-invariant loglik computed directly on complement odds
        loglik = float(np.sum(eta_eff[y_int == 0])) - log_norm_eff
    else:
        pi = pi_eff
        log_norm = log_norm_eff
        loglik = float(np.sum(eta_arr[y_int == 1])) - log_norm_eff

    return ConditionalSetState(
        family="bernoulli",
        m=m,
        k=k,
        informative=True,
        loglik=float(loglik),
        log_normalizer=float(log_norm),
        pi=pi,
        residual=y_int.astype(np.float64) - pi,
        _mode="dp_bernoulli",
        _k_eff=k_eff,
        _p_table=p_table,
        _q_table=q_table,
        _bar_l_table=bar_l_table,
    )


def conditional_multinomial_state(
    eta: np.ndarray,
    y: np.ndarray,
    *,
    include_multinomial_coef: bool = True,
) -> ConditionalSetState:
    """Evaluate Conditional Multinomial likelihood (`k` i.i.d. softmax draws) for one risk set.

    Used as the repeated-count / ascertainment comparator (`core_method_synthesis.md` §2B).
    At binary `y` with `k = 1`, agrees identically with `conditional_bernoulli_state`.
    """
    eta_arr = _as_1d_float(eta, "eta")
    m = eta_arr.shape[0]
    y_int = _validate_count_y(y, m)
    k = int(np.sum(y_int))

    if k == 0 or m <= 1:
        pi = np.full(m, float(k), dtype=np.float64) if m == 1 else np.zeros(m, dtype=np.float64)
        log_norm = float(k) * float(eta_arr[0]) if m == 1 else 0.0
        return ConditionalSetState(
            family="multinomial",
            m=m,
            k=k,
            informative=False,
            loglik=0.0,
            log_normalizer=log_norm,
            pi=pi,
            residual=np.zeros(m, dtype=np.float64),
            _mode="uninformative",
            _k_eff=0,
        )

    lse = float(logsumexp(eta_arr))
    log_p = eta_arr - lse
    p = np.exp(log_p)
    mu = float(k) * p
    loglik = float(np.dot(y_int.astype(np.float64), log_p))
    if include_multinomial_coef:
        log_coef = float(gammaln(k + 1) - np.sum(gammaln(y_int.astype(np.float64) + 1.0)))
        loglik += log_coef
    log_norm = float(k) * lse

    return ConditionalSetState(
        family="multinomial",
        m=m,
        k=k,
        informative=True,
        loglik=float(loglik),
        log_normalizer=float(log_norm),
        pi=mu,
        residual=y_int.astype(np.float64) - mu,
        _mode="multinomial",
        _k_eff=1,
        _softmax_p=p,
    )


def evaluate_set_state(
    eta: np.ndarray,
    y: np.ndarray,
    *,
    family: str = "bernoulli",
    include_multinomial_coef: bool = True,
) -> ConditionalSetState:
    """Dispatch exact set-level likelihood evaluation for `bernoulli` or `multinomial`."""
    if family == "bernoulli":
        return conditional_bernoulli_state(eta, y)
    if family == "multinomial":
        return conditional_multinomial_state(
            eta, y, include_multinomial_coef=include_multinomial_coef
        )
    raise ValueError(f"Unsupported family {family!r}; expected one of {_VALID_FAMILIES}")


@dataclass(frozen=True)
class ChoiceDataset:
    """Contiguous stacked representation of candidate risk sets (`plant x tissue x tile`).

    Candidates for risk set `s` occupy rows `set_slices[s] = slice(set_offsets[s], set_offsets[s+1])`.
    """

    y: np.ndarray  # shape (N,)
    set_offsets: np.ndarray  # shape (n_sets + 1,), int64, starting at 0 ending at N
    offsets: np.ndarray  # fixed log-odds offsets per candidate, shape (N,)
    support_mask: np.ndarray  # boolean mask of length N (all True on canonical support)
    weights: np.ndarray  # per-set scalar weights (default ones), shape (n_sets,)
    set_ids: Optional[np.ndarray] = None
    plant_ids: Optional[np.ndarray] = None
    block_ids: Optional[np.ndarray] = None

    @property
    def n_candidates(self) -> int:
        return int(self.y.shape[0])

    @property
    def n_sets(self) -> int:
        return int(self.set_offsets.shape[0] - 1)

    def set_slice(self, s: int) -> slice:
        return slice(int(self.set_offsets[s]), int(self.set_offsets[s + 1]))

    def set_sizes(self) -> np.ndarray:
        return np.diff(self.set_offsets)

    def set_k(self) -> np.ndarray:
        return np.array(
            [int(np.sum(self.y[self.set_slice(s)])) for s in range(self.n_sets)],
            dtype=np.int64,
        )

    def support_fingerprint(self) -> str:
        return _hash_arrays(
            self.set_offsets,
            self.y,
            self.offsets,
            self.support_mask.astype(np.uint8),
            self.weights,
        )

    def subset_sets(self, set_indices: Sequence[int] | np.ndarray) -> tuple["ChoiceDataset", np.ndarray]:
        """Extract a sub-dataset for selected risk-set indices, returning `(sub_ds, row_indices)`."""
        idx = np.asarray(set_indices, dtype=np.int64)
        if idx.ndim != 1:
            raise ValueError("set_indices must be 1-D")
        if idx.size == 0:
            raise ValueError("set_indices must be non-empty")
        if np.any(idx < 0) or np.any(idx >= self.n_sets):
            raise ValueError("set_indices out of range")

        row_chunks = [
            np.arange(int(self.set_offsets[s]), int(self.set_offsets[s + 1]), dtype=np.int64)
            for s in idx
        ]
        row_idx = np.concatenate(row_chunks)
        sizes = np.array([c.size for c in row_chunks], dtype=np.int64)
        new_offsets = np.empty(idx.size + 1, dtype=np.int64)
        new_offsets[0] = 0
        np.cumsum(sizes, out=new_offsets[1:])

        sub = ChoiceDataset(
            y=self.y[row_idx].copy(),
            set_offsets=new_offsets,
            offsets=self.offsets[row_idx].copy(),
            support_mask=self.support_mask[row_idx].copy(),
            weights=self.weights[idx].copy(),
            set_ids=None if self.set_ids is None else self.set_ids[idx].copy(),
            plant_ids=None if self.plant_ids is None else self.plant_ids[idx].copy(),
            block_ids=None if self.block_ids is None else self.block_ids[idx].copy(),
        )
        return sub, row_idx


def build_choice_dataset(
    y: np.ndarray,
    set_sizes: Sequence[int] | np.ndarray,
    *,
    offsets: Optional[np.ndarray] = None,
    support_mask: Optional[np.ndarray] = None,
    weights: Optional[np.ndarray] = None,
    set_ids: Optional[Sequence[Any]] = None,
    plant_ids: Optional[Sequence[Any]] = None,
    block_ids: Optional[Sequence[Any]] = None,
) -> ChoiceDataset:
    """Validate and construct a `ChoiceDataset` from stacked candidate responses and set sizes."""
    y_arr = np.asarray(y, dtype=np.float64)
    if y_arr.ndim != 1 or y_arr.size == 0:
        raise ValueError("y must be a non-empty 1-D array")
    if not np.all(np.isfinite(y_arr)) or np.any(y_arr < 0.0) or not np.all(y_arr == np.floor(y_arr)):
        raise ValueError("y must contain finite non-negative integer counts/indicators")
    y_int = y_arr.astype(np.int64)

    sizes = np.asarray(set_sizes, dtype=np.int64)
    if sizes.ndim != 1 or sizes.size == 0:
        raise ValueError("set_sizes must be a non-empty 1-D integer array")
    if np.any(sizes <= 0):
        raise ValueError("All set sizes must be strictly positive")
    if int(np.sum(sizes)) != y_int.shape[0]:
        raise ValueError(
            f"Sum of set_sizes ({int(np.sum(sizes))}) != len(y) ({y_int.shape[0]})"
        )

    n_cand = y_int.shape[0]
    n_sets = sizes.shape[0]
    set_offsets = np.empty(n_sets + 1, dtype=np.int64)
    set_offsets[0] = 0
    np.cumsum(sizes, out=set_offsets[1:])

    if offsets is None:
        off_arr = np.zeros(n_cand, dtype=np.float64)
    else:
        off_arr = _as_1d_float(offsets, "offsets")
        if off_arr.shape[0] != n_cand:
            raise ValueError(f"offsets length {off_arr.shape[0]} != {n_cand}")

    if support_mask is None:
        mask_arr = np.ones(n_cand, dtype=bool)
    else:
        mask_arr = np.asarray(support_mask, dtype=bool)
        if mask_arr.ndim != 1 or mask_arr.shape[0] != n_cand:
            raise ValueError(f"support_mask must be 1-D bool of length {n_cand}")
        if not np.all(mask_arr):
            raise ValueError(
                "support_mask contains False entries; filter candidates to the common "
                "eligible support before building ChoiceDataset"
            )

    if weights is None:
        w_arr = np.ones(n_sets, dtype=np.float64)
    else:
        w_arr = _as_1d_float(weights, "weights")
        if w_arr.shape[0] != n_sets:
            raise ValueError(f"weights length {w_arr.shape[0]} != n_sets {n_sets}")
        if np.any(w_arr <= 0.0):
            raise ValueError("All risk-set weights must be strictly positive")

    def _opt_arr(vals: Optional[Sequence[Any]], name: str) -> Optional[np.ndarray]:
        if vals is None:
            return None
        vals_list = list(vals)
        if len(vals_list) != n_sets:
            raise ValueError(f"{name} must have length n_sets={n_sets}")
        a = np.empty(n_sets, dtype=object)
        a[:] = vals_list
        return a

    return ChoiceDataset(
        y=y_int,
        set_offsets=set_offsets,
        offsets=off_arr,
        support_mask=mask_arr,
        weights=w_arr,
        set_ids=_opt_arr(set_ids, "set_ids"),
        plant_ids=_opt_arr(plant_ids, "plant_ids"),
        block_ids=_opt_arr(block_ids, "block_ids"),
    )


def _resolve_penalty_vector(
    p: int,
    l2_penalty: float | np.ndarray | Sequence[float],
) -> np.ndarray:
    if np.isscalar(l2_penalty):
        val = float(l2_penalty)
        if not np.isfinite(val) or val < 0.0:
            raise ValueError(f"l2_penalty must be finite and >= 0, got {val}")
        return np.full(p, val, dtype=np.float64)
    vec = np.asarray(l2_penalty, dtype=np.float64)
    if vec.ndim != 1 or vec.shape[0] != p:
        raise ValueError(f"l2_penalty vector must have length {p}, got {vec.shape}")
    if not np.all(np.isfinite(vec)) or np.any(vec < 0.0):
        raise ValueError("l2_penalty vector must be finite and >= 0")
    return vec


def _symmetric_rank_and_pinv(
    mat: np.ndarray,
    rcond: float = 1e-10,
) -> tuple[int, float, np.ndarray, np.ndarray]:
    """Compute rank, condition number, eigenvalues, and stable pseudoinverse of symmetric PSD matrix."""
    p = mat.shape[0]
    if p == 0:
        return 0, 1.0, np.zeros(0, dtype=np.float64), np.zeros((0, 0), dtype=np.float64)
    sym = 0.5 * (mat + mat.T)
    eigvals, eigvecs = np.linalg.eigh(sym)
    max_ev = float(np.max(eigvals)) if eigvals.size else 0.0
    if max_ev <= 0.0:
        return 0, float("inf"), eigvals, np.zeros((p, p), dtype=np.float64)
    cutoff = rcond * max_ev
    keep = eigvals > cutoff
    rank = int(np.sum(keep))
    if rank == 0:
        return 0, float("inf"), eigvals, np.zeros((p, p), dtype=np.float64)
    min_pos = float(np.min(eigvals[keep]))
    cond = float(max_ev / min_pos)
    inv_vals = np.where(keep, 1.0 / np.where(keep, eigvals, 1.0), 0.0)
    pinv = (eigvecs * inv_vals[None, :]) @ eigvecs.T
    pinv = 0.5 * (pinv + pinv.T)
    return rank, cond, eigvals, pinv


@dataclass(frozen=True)
class ConditionalChoiceFit:
    """Result of fitting a penalized conditional choice model across risk sets."""

    family: str
    coef: np.ndarray  # shape (p,)
    loglik: float  # unpenalized weighted sum of conditional log-likelihoods
    penalized_loglik: float
    grad_norm: float
    converged: bool
    n_iter: int
    n_sets_total: int
    n_sets_informative: int
    n_events_informative: int
    info_matrix: np.ndarray  # unpenalized Fisher information sum_s w_s X_s^T W_s X_s, (p, p)
    penalized_info: np.ndarray  # info_matrix + diag(penalty_vec), (p, p)
    rank: int
    cond: float
    penalty_vec: np.ndarray
    support_fingerprint: str
    set_states: tuple[ConditionalSetState, ...]
    per_set_loglik: np.ndarray  # shape (n_sets,)
    per_set_informative: np.ndarray  # bool shape (n_sets,)
    eta: np.ndarray  # fitted linear predictor X @ coef + offsets, shape (N,)
    pi: np.ndarray  # fitted E[y | k], shape (N,)
    X_nuisance: np.ndarray  # reference copy of design matrix used in fit, shape (N, p)
    dataset: ChoiceDataset


def evaluate_dataset_likelihood(
    dataset: ChoiceDataset,
    eta: np.ndarray,
    *,
    family: str = "bernoulli",
    include_multinomial_coef: bool = True,
) -> tuple[float, np.ndarray, np.ndarray, tuple[ConditionalSetState, ...]]:
    """Evaluate conditional log-likelihood and exact states across all risk sets."""
    eta_arr = _as_1d_float(eta, "eta")
    if eta_arr.shape[0] != dataset.n_candidates:
        raise ValueError(
            f"eta length {eta_arr.shape[0]} != dataset.n_candidates {dataset.n_candidates}"
        )
    n_sets = dataset.n_sets
    per_set_ll = np.zeros(n_sets, dtype=np.float64)
    per_set_inf = np.zeros(n_sets, dtype=bool)
    states: list[ConditionalSetState] = []
    total_ll = 0.0

    for s in range(n_sets):
        sl = dataset.set_slice(s)
        st = evaluate_set_state(
            eta_arr[sl],
            dataset.y[sl],
            family=family,
            include_multinomial_coef=include_multinomial_coef,
        )
        states.append(st)
        per_set_ll[s] = st.loglik
        per_set_inf[s] = st.informative
        if st.informative:
            total_ll += float(dataset.weights[s]) * st.loglik

    return float(total_ll), per_set_ll, per_set_inf, tuple(states)


def fit_conditional_choice(
    dataset: ChoiceDataset,
    X: np.ndarray,
    *,
    family: str = "bernoulli",
    l2_penalty: float | np.ndarray | Sequence[float] = 0.0,
    method: str = "newton",
    max_iter: int = 80,
    tol: float = 1e-10,
    rcond: float = 1e-10,
    init_coef: Optional[np.ndarray] = None,
    include_multinomial_coef: bool = True,
) -> ConditionalChoiceFit:
    """Fit penalized MLE for Conditional Independent Bernoulli or Conditional Multinomial choice.

    Parameters:
        dataset: `ChoiceDataset` of candidate risk sets.
        X: Design matrix of shape `(N, p)` (may have `p == 0` for offset-only null).
        family: `"bernoulli"` (exact conditional subset) or `"multinomial"`.
        l2_penalty: Non-negative scalar or length-`p` ridge penalty vector
            (`-0.5 * sum_j l2_penalty[j] * beta[j]^2`).
        method: `"newton"` (damped Newton-Raphson using exact matrix-free Fisher products)
            or `"lbfgs"` (L-BFGS-B).
        max_iter: Maximum optimizer iterations.
        tol: Convergence tolerance on infinity-norm of gradient / relative step.
        rcond: Relative eigenvalue threshold for rank-checked SVD Newton solves.
    """
    if family not in _VALID_FAMILIES:
        raise ValueError(f"Unsupported family {family!r}; expected one of {_VALID_FAMILIES}")
    if method not in ("newton", "lbfgs"):
        raise ValueError(f"Unsupported method {method!r}; expected 'newton' or 'lbfgs'")

    X_arr = np.asarray(X, dtype=np.float64)
    if X_arr.ndim == 1:
        X_arr = X_arr[:, None]
    if X_arr.ndim != 2 or X_arr.shape[0] != dataset.n_candidates:
        raise ValueError(
            f"X must have shape ({dataset.n_candidates}, p), got {X_arr.shape}"
        )
    if not np.all(np.isfinite(X_arr)):
        raise ValueError("X must contain only finite values")

    n_cand, p = X_arr.shape
    pen_vec = _resolve_penalty_vector(p, l2_penalty)

    if init_coef is None:
        beta = np.zeros(p, dtype=np.float64)
    else:
        beta = _as_1d_float(init_coef, "init_coef").copy()
        if beta.shape[0] != p:
            raise ValueError(f"init_coef length {beta.shape[0]} != {p}")

    def _eval_obj_grad_hess(
        b: np.ndarray, need_hess: bool
    ) -> tuple[float, float, np.ndarray, Optional[np.ndarray], np.ndarray, np.ndarray, tuple[ConditionalSetState, ...], np.ndarray]:
        eta = dataset.offsets + (X_arr @ b if p > 0 else 0.0)
        ll, per_set_ll, per_set_inf, states = evaluate_dataset_likelihood(
            dataset,
            eta,
            family=family,
            include_multinomial_coef=include_multinomial_coef,
        )
        grad = np.zeros(p, dtype=np.float64)
        info = np.zeros((p, p), dtype=np.float64) if need_hess else None
        pi_all = np.empty(n_cand, dtype=np.float64)

        for s, st in enumerate(states):
            sl = dataset.set_slice(s)
            pi_all[sl] = st.pi
            if not st.informative or p == 0:
                continue
            w_s = float(dataset.weights[s])
            xs = X_arr[sl]
            grad += w_s * (xs.T @ st.residual)
            if need_hess and info is not None:
                wx = st.w_matvec(xs)
                info += w_s * (xs.T @ wx)

        pen_ll = ll - 0.5 * float(np.dot(pen_vec, b * b)) if p > 0 else ll
        if p > 0:
            grad -= pen_vec * b
        if info is not None:
            info = 0.5 * (info + info.T)
        return ll, pen_ll, grad, info, per_set_ll, per_set_inf, states, pi_all

    if p == 0:
        ll, pen_ll, grad, info, per_set_ll, per_set_inf, states, pi_all = _eval_obj_grad_hess(
            beta, need_hess=True
        )
        if info is None:
            raise RuntimeError("Missing Fisher information matrix for p == 0")
        n_inf = int(np.sum(per_set_inf))
        n_ev = int(sum(st.k for st in states if st.informative))
        return ConditionalChoiceFit(
            family=family,
            coef=beta,
            loglik=ll,
            penalized_loglik=pen_ll,
            grad_norm=0.0,
            converged=True,
            n_iter=0,
            n_sets_total=dataset.n_sets,
            n_sets_informative=n_inf,
            n_events_informative=n_ev,
            info_matrix=info,
            penalized_info=info.copy(),
            rank=0,
            cond=1.0,
            penalty_vec=pen_vec,
            support_fingerprint=dataset.support_fingerprint(),
            set_states=states,
            per_set_loglik=per_set_ll,
            per_set_informative=per_set_inf,
            eta=dataset.offsets.copy(),
            pi=pi_all,
            X_nuisance=X_arr.copy(),
            dataset=dataset,
        )

    converged = False
    n_iter = 0

    if method == "lbfgs":
        def _neg_obj_and_grad(b: np.ndarray) -> tuple[float, np.ndarray]:
            _, pen_ll_val, g_val, _, _, _, _, _ = _eval_obj_grad_hess(b, need_hess=False)
            return -pen_ll_val, -g_val

        res = minimize(
            _neg_obj_and_grad,
            beta,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": max_iter, "ftol": 1e-15, "gtol": tol},
        )
        beta = res.x.astype(np.float64)
        converged = bool(res.success)
        n_iter = int(res.nit)
    else:
        damping = 0.0
        for it in range(1, max_iter + 1):
            n_iter = it
            ll, pen_ll, grad, info, _, _, _, _ = _eval_obj_grad_hess(beta, need_hess=True)
            grad_norm = float(np.max(np.abs(grad)))
            if grad_norm <= tol:
                converged = True
                break

            pen_info = info + np.diag(pen_vec)
            if damping > 0.0:
                pen_info_damped = pen_info + damping * np.eye(p, dtype=np.float64)
            else:
                pen_info_damped = pen_info

            rank, _, eigvals, pinv = _symmetric_rank_and_pinv(pen_info_damped, rcond=rcond)
            if rank == 0:
                break

            step = pinv @ grad
            directional = float(np.dot(grad, step))
            if directional <= 0.0:
                # Fallback to damped steepest ascent direction if ill-conditioned
                step = grad / (float(np.max(eigvals)) + 1.0)
                directional = float(np.dot(grad, step))

            # Cap extreme single-step norm to prevent overflow in exp(eta)
            step_max = float(np.max(np.abs(step)))
            alpha = min(1.0, 20.0 / step_max) if step_max > 20.0 else 1.0

            accepted = False
            for _ in range(30):
                b_try = beta + alpha * step
                _, pen_ll_try, _, _, _, _, _, _ = _eval_obj_grad_hess(b_try, need_hess=False)
                if np.isfinite(pen_ll_try) and pen_ll_try >= pen_ll + 1e-4 * alpha * directional - 1e-13 * max(1.0, abs(pen_ll)):
                    beta = b_try
                    accepted = True
                    damping = max(0.0, damping * 0.25) if damping > 1e-12 else 0.0
                    break
                alpha *= 0.5

            if not accepted:
                damping = 1e-6 if damping == 0.0 else damping * 10.0
                if damping > 1e6:
                    break
                continue

            if float(np.max(np.abs(alpha * step))) <= tol * (1.0 + float(np.max(np.abs(beta)))):
                converged = True
                break

    # Final clean evaluation at converged beta
    ll, pen_ll, grad, info, per_set_ll, per_set_inf, states, pi_all = _eval_obj_grad_hess(
        beta, need_hess=True
    )
    if info is None:
        raise RuntimeError("Missing Fisher information matrix at final evaluation")
    pen_info = info + np.diag(pen_vec)
    rank, cond, _, _ = _symmetric_rank_and_pinv(info, rcond=rcond)
    grad_norm = float(np.max(np.abs(grad))) if p > 0 else 0.0
    if grad_norm <= max(tol * 10.0, 1e-8):
        converged = True

    n_inf = int(np.sum(per_set_inf))
    n_ev = int(sum(st.k for st in states if st.informative))
    eta = dataset.offsets + X_arr @ beta

    return ConditionalChoiceFit(
        family=family,
        coef=beta,
        loglik=float(ll),
        penalized_loglik=float(pen_ll),
        grad_norm=grad_norm,
        converged=converged,
        n_iter=n_iter,
        n_sets_total=dataset.n_sets,
        n_sets_informative=n_inf,
        n_events_informative=n_ev,
        info_matrix=info,
        penalized_info=pen_info,
        rank=rank,
        cond=cond,
        penalty_vec=pen_vec,
        support_fingerprint=dataset.support_fingerprint(),
        set_states=states,
        per_set_loglik=per_set_ll,
        per_set_informative=per_set_inf,
        eta=eta,
        pi=pi_all,
        X_nuisance=X_arr.copy(),
        dataset=dataset,
    )


@dataclass(frozen=True)
class FrequencyScoreResult:
    """Orthogonalized W-metric score & Fisher information diagnostics for one frequency.

    By design (`core_method_synthesis.md` §2B), this object does NOT emit pseudo effect
    sizes or predictive gains from score magnitude; use actual model fits for those.
    """

    frequency: float
    term_type: str  # "main" or "interaction"
    q_dim: int
    rank: int
    total_score: np.ndarray  # U_f = sum_s u_{s,f}, shape (q,)
    per_set_scores: np.ndarray  # u_{s,f}, shape (n_sets, q)
    raw_info: np.ndarray  # I_zz(f), shape (q, q)
    residual_info: np.ndarray  # I_res(f) = sum_s (Z_s^perp)^T W_s Z_s^perp, shape (q, q)
    least_retained_info_fraction: float  # lambda_min(I_zz^{-1/2} I_res I_zz^{-1/2})
    score_stat_model: float  # U_f^T I_res^+ U_f (unclustered model-based reference)
    df_model: int
    p_value_model: float
    nuisance_rank: int
    nuisance_cond: float
    max_orthogonality_residual: float  # max |X_0^T W Z_f^perp| on identifiable span


def _least_retained_info_fraction(
    raw_info: np.ndarray,
    res_info: np.ndarray,
    rcond: float = 1e-10,
) -> float:
    """Compute lambda_min(I_0^{-1/2} I_res I_0^{-1/2}) on the identifiable subspace of I_0.

    Directly implements `core_method_synthesis.md` §1.3 (replacing separate-minima ratios
    that can miss a poorly retained direction).
    """
    sym0 = 0.5 * (raw_info + raw_info.T)
    symr = 0.5 * (res_info + res_info.T)
    ev0, vec0 = np.linalg.eigh(sym0)
    max_ev0 = float(np.max(ev0)) if ev0.size else 0.0
    if max_ev0 <= 0.0:
        return 0.0
    keep = ev0 > (rcond * max_ev0)
    if not np.any(keep):
        return 0.0
    inv_sqrt = vec0[:, keep] * (1.0 / np.sqrt(ev0[keep]))[None, :]
    scaled = inv_sqrt.T @ symr @ inv_sqrt
    scaled = 0.5 * (scaled + scaled.T)
    lam_min = float(np.min(np.linalg.eigvalsh(scaled)))
    return float(np.clip(lam_min, 0.0, 1.0))


class FitNullOnceScanner:
    """Fast Fit-Null-Once W-metric score & residual Fisher information scanner.

    Safeguards enforced on every call (never `assert`-only; active under `python3 -O`):
    1. Fixed support, offsets, and weights fingerprint checked across frequencies.
    2. Refuses `term_type="interaction"` under a fixed single null (caller-labeled
       API guard requiring `scan_interaction_with_per_freq_main_effect` to refit
       the phase main effect at each frequency).
    3. Rank-checked SVD orthogonalization on identifiable nuisance columns.
    4. Emits score vectors and Fisher information only — never effect sizes or
       predictive gains inferred from score magnitude alone.
    """

    def __init__(
        self,
        null_fit: ConditionalChoiceFit,
        *,
        rcond: float = 1e-10,
        use_penalized_info: bool = False,
    ) -> None:
        if not isinstance(null_fit, ConditionalChoiceFit):
            raise TypeError("null_fit must be a ConditionalChoiceFit instance")
        if not null_fit.converged:
            raise ValueError(
                "Null model did not converge; refusing to run Fit-Null-Once score scan"
            )
        if np.any(null_fit.penalty_vec > 0.0) and not use_penalized_info:
            raise ValueError(
                "Null model was fitted with positive l2_penalty; for exact unpenalized "
                "Rao score orthogonalization fit the null with l2_penalty=0.0, or pass "
                "use_penalized_info=True explicitly for ridge-penalized nuisance projection"
            )

        self.null_fit = null_fit
        self.dataset = null_fit.dataset
        self.X0 = null_fit.X_nuisance
        self.rcond = float(rcond)
        self.support_fingerprint = null_fit.support_fingerprint
        self.n_candidates = self.dataset.n_candidates
        self.n_sets = self.dataset.n_sets
        self.p_nuisance = int(self.X0.shape[1])

        info_mat = null_fit.penalized_info if use_penalized_info else null_fit.info_matrix
        rank, cond, _, pinv = _symmetric_rank_and_pinv(info_mat, rcond=self.rcond)
        self.nuisance_rank = rank
        self.nuisance_cond = cond
        self.info_xx = info_mat
        self.info_xx_pinv = pinv

        # Precompute W_s @ X0_s once across all risk sets so each frequency scan
        # only needs W_s @ Z_{s,f} (zero redundant nuisance W products).
        self._wx0_by_set: list[Optional[np.ndarray]] = []
        for s, st in enumerate(null_fit.set_states):
            if not st.informative or self.p_nuisance == 0:
                self._wx0_by_set.append(None)
            else:
                sl = self.dataset.set_slice(s)
                self._wx0_by_set.append(st.w_matvec(self.X0[sl]))

    def _verify_fixed_support_and_weights(
        self,
        Z_f: np.ndarray,
        *,
        support_mask: Optional[np.ndarray] = None,
        weights: Optional[np.ndarray] = None,
        offsets: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        z_arr = _as_2d_float(Z_f, "Z_f", expected_rows=self.n_candidates)
        if z_arr.shape[1] == 0:
            raise ValueError("Z_f must have at least 1 column")

        if support_mask is not None:
            m_arr = np.asarray(support_mask, dtype=bool)
            if m_arr.shape != self.dataset.support_mask.shape or not np.array_equal(
                m_arr, self.dataset.support_mask
            ):
                raise ValueError(
                    "Support mask changed across frequencies; Fit-Null-Once is invalid "
                    "when candidate support varies across frequencies"
                )
        if weights is not None:
            w_arr = _as_1d_float(weights, "weights")
            if w_arr.shape != self.dataset.weights.shape or not np.allclose(
                w_arr, self.dataset.weights, rtol=0.0, atol=1e-15
            ):
                raise ValueError(
                    "Risk-set weights changed across frequencies; Fit-Null-Once is "
                    "invalid when weights vary across frequencies"
                )
        if offsets is not None:
            o_arr = _as_1d_float(offsets, "offsets")
            if o_arr.shape != self.dataset.offsets.shape or not np.allclose(
                o_arr, self.dataset.offsets, rtol=0.0, atol=1e-15
            ):
                raise ValueError(
                    "Offsets changed across frequencies; Fit-Null-Once requires fixed offsets"
                )
        if self.dataset.support_fingerprint() != self.support_fingerprint:
            raise ValueError("Underlying dataset support/weights mutated after null fit")
        return z_arr

    def orthogonalize_in_w_metric(
        self,
        Z_f: np.ndarray,
        *,
        support_mask: Optional[np.ndarray] = None,
        weights: Optional[np.ndarray] = None,
        offsets: Optional[np.ndarray] = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        """Project `Z_f` orthogonal to `X_0` in the fitted `W` metric.

        Returns `(Z_perp, I_zz, I_res, max_orth_residual)`.
        """
        z_arr = self._verify_fixed_support_and_weights(
            Z_f, support_mask=support_mask, weights=weights, offsets=offsets
        )
        q = z_arr.shape[1]
        i_zz = np.zeros((q, q), dtype=np.float64)
        i_zx = np.zeros((q, self.p_nuisance), dtype=np.float64)

        wz_by_set: list[Optional[np.ndarray]] = []
        for s, st in enumerate(self.null_fit.set_states):
            if not st.informative:
                wz_by_set.append(None)
                continue
            sl = self.dataset.set_slice(s)
            w_s = float(self.dataset.weights[s])
            zs = z_arr[sl]
            wzs = st.w_matvec(zs)
            wz_by_set.append(wzs)
            i_zz += w_s * (zs.T @ wzs)
            if self.p_nuisance > 0:
                i_zx += w_s * (zs.T @ self._wx0_by_set[s])  # type: ignore[operator]

        i_zz = 0.5 * (i_zz + i_zz.T)

        if self.p_nuisance > 0 and self.nuisance_rank > 0:
            proj_coef = i_zx @ self.info_xx_pinv  # (q, p)
            z_perp = z_arr - self.X0 @ proj_coef.T
        else:
            proj_coef = np.zeros((q, self.p_nuisance), dtype=np.float64)
            z_perp = z_arr.copy()

        # Exact residual Fisher information directly from Z_perp^T W Z_perp
        # and explicit verification of X_0^T W Z_perp == 0 on identifiable span.
        i_res = np.zeros((q, q), dtype=np.float64)
        orth_mat = np.zeros((self.p_nuisance, q), dtype=np.float64)
        for s, st in enumerate(self.null_fit.set_states):
            if not st.informative:
                continue
            sl = self.dataset.set_slice(s)
            w_s = float(self.dataset.weights[s])
            wzs = wz_by_set[s]
            if wzs is None:
                continue
            if self.p_nuisance > 0 and self.nuisance_rank > 0:
                wx0_s = self._wx0_by_set[s]
                wz_perp_s = wzs - wx0_s @ proj_coef.T  # type: ignore[operator]
                orth_mat += w_s * (self.X0[sl].T @ wz_perp_s)
            else:
                wz_perp_s = wzs
            i_res += w_s * (z_perp[sl].T @ wz_perp_s)

        i_res = 0.5 * (i_res + i_res.T)
        if self.p_nuisance > 0 and self.nuisance_rank > 0:
            # Project orthogonality residual onto identifiable subspace of I_xx
            # (constant within-set nuisance columns have identically zero W-norm).
            max_orth = float(np.max(np.abs(orth_mat)))
        else:
            max_orth = 0.0

        return z_perp, i_zz, i_res, max_orth

    def scan_frequency(
        self,
        frequency: float,
        Z_f: np.ndarray,
        *,
        term_type: str = "main",
        support_mask: Optional[np.ndarray] = None,
        weights: Optional[np.ndarray] = None,
        offsets: Optional[np.ndarray] = None,
    ) -> FrequencyScoreResult:
        """Compute per-risk-set orthogonalized scores and residual Fisher info for one frequency.

        Note: `term_type` is a caller-labeled API guard; callers testing a
        condition/tissue x phase interaction must invoke
        `scan_interaction_with_per_freq_main_effect(...)` directly.
        """
        if term_type == "interaction":
            raise ValueError(
                "Testing a tissue/condition x phase interaction via Fit-Null-Once on a "
                "frequency-invariant null is invalid (`core_method_synthesis.md` §2B): "
                "use `scan_interaction_with_per_freq_main_effect(...)` to refit the "
                "phase main effect at each frequency."
            )
        if term_type != "main":
            raise ValueError(f"Unsupported term_type {term_type!r}; expected 'main' or 'interaction'")

        z_perp, i_zz, i_res, max_orth = self.orthogonalize_in_w_metric(
            Z_f,
            support_mask=support_mask,
            weights=weights,
            offsets=offsets,
        )
        q = z_perp.shape[1]
        per_set_scores = np.zeros((self.n_sets, q), dtype=np.float64)
        for s, st in enumerate(self.null_fit.set_states):
            if not st.informative:
                continue
            sl = self.dataset.set_slice(s)
            w_s = float(self.dataset.weights[s])
            per_set_scores[s] = w_s * (z_perp[sl].T @ st.residual)

        total_score = np.sum(per_set_scores, axis=0)
        res_rank, _, _, i_res_pinv = _symmetric_rank_and_pinv(i_res, rcond=self.rcond)
        if res_rank > 0:
            score_stat = float(total_score @ i_res_pinv @ total_score)
            score_stat = max(0.0, score_stat)
            p_val = float(chi2.sf(score_stat, df=res_rank))
        else:
            score_stat = 0.0
            p_val = 1.0

        retained = _least_retained_info_fraction(i_zz, i_res, rcond=self.rcond)

        return FrequencyScoreResult(
            frequency=float(frequency),
            term_type="main",
            q_dim=q,
            rank=res_rank,
            total_score=total_score,
            per_set_scores=per_set_scores,
            raw_info=i_zz,
            residual_info=i_res,
            least_retained_info_fraction=retained,
            score_stat_model=score_stat,
            df_model=res_rank,
            p_value_model=p_val,
            nuisance_rank=self.nuisance_rank,
            nuisance_cond=self.nuisance_cond,
            max_orthogonality_residual=max_orth,
        )

    def scan_grid(
        self,
        frequencies: Sequence[float],
        Z_by_freq: Mapping[float, np.ndarray] | Sequence[np.ndarray],
        *,
        term_type: str = "main",
        support_masks_by_freq: Optional[Sequence[Optional[np.ndarray]]] = None,
        weights_by_freq: Optional[Sequence[Optional[np.ndarray]]] = None,
    ) -> list[FrequencyScoreResult]:
        """Scan a grid of frequencies reusing the single fitted null model."""
        freqs = [float(f) for f in frequencies]
        if isinstance(Z_by_freq, Mapping):
            z_list = [Z_by_freq[f] for f in freqs]
        else:
            z_list = list(Z_by_freq)
            if len(z_list) != len(freqs):
                raise ValueError("Length of Z_by_freq must match frequencies")

        results: list[FrequencyScoreResult] = []
        for idx, (freq, z_f) in enumerate(zip(freqs, z_list)):
            sm = None if support_masks_by_freq is None else support_masks_by_freq[idx]
            wt = None if weights_by_freq is None else weights_by_freq[idx]
            results.append(
                self.scan_frequency(
                    freq,
                    z_f,
                    term_type=term_type,
                    support_mask=sm,
                    weights=wt,
                )
            )
        return results


def scan_interaction_with_per_freq_main_effect(
    dataset: ChoiceDataset,
    X_nuisance: np.ndarray,
    frequency: float,
    Z_main: np.ndarray,
    Z_interaction: np.ndarray,
    *,
    family: str = "bernoulli",
    l2_nuisance: float = 0.0,
    rcond: float = 1e-10,
) -> tuple[FrequencyScoreResult, ConditionalChoiceFit]:
    """Scan a `tissue x phase` (or `condition x phase`) interaction by refitting the phase main effect.

    Enforces `core_method_synthesis.md` §2B: testing an interaction with phase requires
    including `Z_main(f)` in the frequency-specific null `[X_nuisance, Z_main(f)]` before
    orthogonalizing `Z_interaction(f)` in that frequency's `W(f)` metric.
    """
    X0 = _as_2d_float(X_nuisance, "X_nuisance", expected_rows=dataset.n_candidates) if np.asarray(X_nuisance).size > 0 else np.zeros((dataset.n_candidates, 0), dtype=np.float64)
    Zm = _as_2d_float(Z_main, "Z_main", expected_rows=dataset.n_candidates)
    Zi = _as_2d_float(Z_interaction, "Z_interaction", expected_rows=dataset.n_candidates)

    X_null_f = np.hstack([X0, Zm]) if X0.shape[1] > 0 else Zm
    pen = np.zeros(X_null_f.shape[1], dtype=np.float64)
    if l2_nuisance > 0.0 and X0.shape[1] > 0:
        pen[: X0.shape[1]] = float(l2_nuisance)

    null_fit_f = fit_conditional_choice(
        dataset,
        X_null_f,
        family=family,
        l2_penalty=pen,
        rcond=rcond,
    )
    scanner_f = FitNullOnceScanner(
        null_fit_f,
        rcond=rcond,
        use_penalized_info=(l2_nuisance > 0.0),
    )
    z_perp, i_zz, i_res, max_orth = scanner_f.orthogonalize_in_w_metric(Zi)
    q = z_perp.shape[1]
    per_set_scores = np.zeros((dataset.n_sets, q), dtype=np.float64)
    for s, st in enumerate(null_fit_f.set_states):
        if not st.informative:
            continue
        sl = dataset.set_slice(s)
        w_s = float(dataset.weights[s])
        per_set_scores[s] = w_s * (z_perp[sl].T @ st.residual)

    total_score = np.sum(per_set_scores, axis=0)
    res_rank, _, _, i_res_pinv = _symmetric_rank_and_pinv(i_res, rcond=rcond)
    if res_rank > 0:
        score_stat = max(0.0, float(total_score @ i_res_pinv @ total_score))
        p_val = float(chi2.sf(score_stat, df=res_rank))
    else:
        score_stat = 0.0
        p_val = 1.0

    retained = _least_retained_info_fraction(i_zz, i_res, rcond=rcond)
    res = FrequencyScoreResult(
        frequency=float(frequency),
        term_type="interaction",
        q_dim=q,
        rank=res_rank,
        total_score=total_score,
        per_set_scores=per_set_scores,
        raw_info=i_zz,
        residual_info=i_res,
        least_retained_info_fraction=retained,
        score_stat_model=score_stat,
        df_model=res_rank,
        p_value_model=p_val,
        nuisance_rank=scanner_f.nuisance_rank,
        nuisance_cond=scanner_f.nuisance_cond,
        max_orthogonality_residual=max_orth,
    )
    return res, null_fit_f


def within_set_sd(
    dataset: ChoiceDataset,
    values: np.ndarray,
    *,
    family: str = "bernoulli",
) -> float:
    """Compute pooled within-informative-risk-set standard deviation of a 1-D feature.

    For `family="bernoulli"`, sets with `k == 0` or `k == m` are uninformative and skipped.
    For `family="multinomial"`, repeated-count sets with `k == m` (e.g., `y=[2, 1, 0]`)
    are informative and retained; only `m <= 1` or `k == 0` sets are skipped.
    """
    if family not in _VALID_FAMILIES:
        raise ValueError(f"Unsupported family {family!r}; expected one of {_VALID_FAMILIES}")
    v = _as_1d_float(values, "values")
    if v.shape[0] != dataset.n_candidates:
        raise ValueError(f"values length {v.shape[0]} != {dataset.n_candidates}")
    ss = 0.0
    dof = 0
    for s in range(dataset.n_sets):
        sl = dataset.set_slice(s)
        m_s = sl.stop - sl.start
        k_s = int(np.sum(dataset.y[sl]))
        if m_s <= 1 or k_s == 0 or (family == "bernoulli" and k_s == m_s):
            continue
        vs = v[sl]
        diff = vs - float(np.mean(vs))
        ss += float(np.dot(diff, diff))
        dof += m_s - 1
    if dof <= 0:
        return 0.0
    return float(np.sqrt(ss / float(dof)))


@dataclass(frozen=True)
class ActualFitEffectSummary:
    """Effect sizes and in-sample/LRT diagnostics computed strictly from an actual model fit."""

    frequency: float
    beta_target: np.ndarray  # shape (q,)
    conditional_or_per_within_set_sd: float
    within_set_sd_feature: float
    delta_loglik_total: float
    delta_loglik_per_event: float
    lrt_stat: float
    p_lrt: float
    wald_stat: float
    p_wald: float
    df: int
    full_fit: ConditionalChoiceFit


def fit_effect_from_model(
    null_fit: ConditionalChoiceFit,
    frequency: float,
    Z_f: np.ndarray,
    *,
    l2_target: float = 0.0,
    rcond: float = 1e-10,
) -> ActualFitEffectSummary:
    """Fit the full `[X_nuisance, Z_f]` model to obtain exact effects, ORs, and LRT/Wald stats.

    Obeys `core_method_synthesis.md` §2B: effect estimates and likelihood gains must come
    from actual fitted models, never from score magnitude alone.
    """
    dataset = null_fit.dataset
    z_arr = _as_2d_float(Z_f, "Z_f", expected_rows=dataset.n_candidates)
    p0 = null_fit.X_nuisance.shape[1]
    q = z_arr.shape[1]

    X_full = np.hstack([null_fit.X_nuisance, z_arr]) if p0 > 0 else z_arr
    pen_target = _resolve_penalty_vector(q, l2_target)
    pen_full = np.concatenate([null_fit.penalty_vec, pen_target])

    init_b = np.concatenate([null_fit.coef, np.zeros(q, dtype=np.float64)])
    full_fit = fit_conditional_choice(
        dataset,
        X_full,
        family=null_fit.family,
        l2_penalty=pen_full,
        init_coef=init_b,
        rcond=rcond,
    )
    beta_z = full_fit.coef[p0:]

    delta_ll = float(full_fit.loglik - null_fit.loglik)
    n_ev = max(1, full_fit.n_events_informative)
    delta_ll_per_event = delta_ll / float(n_ev)
    lrt_stat = max(0.0, 2.0 * (full_fit.penalized_loglik - null_fit.penalized_loglik))

    # Exact Schur-complement asymptotic covariance of beta_z from full_fit.penalized_info
    _, _, _, full_pinv = _symmetric_rank_and_pinv(full_fit.penalized_info, rcond=rcond)
    cov_z = full_pinv[p0:, p0:]
    rank_z, _, _, prec_z = _symmetric_rank_and_pinv(cov_z, rcond=rcond)
    if rank_z > 0:
        wald_stat = max(0.0, float(beta_z @ prec_z @ beta_z))
        p_wald = float(chi2.sf(wald_stat, df=rank_z))
        p_lrt = float(chi2.sf(lrt_stat, df=rank_z))
    else:
        wald_stat = 0.0
        p_wald = 1.0
        p_lrt = 1.0

    if q == 1:
        sd_w = within_set_sd(dataset, z_arr[:, 0], family=null_fit.family)
        or_sd = float(np.exp(float(beta_z[0]) * sd_w))
    else:
        lin_pred_z = z_arr @ beta_z
        sd_w = within_set_sd(dataset, lin_pred_z, family=null_fit.family)
        or_sd = float(np.exp(sd_w))

    return ActualFitEffectSummary(
        frequency=float(frequency),
        beta_target=beta_z.copy(),
        conditional_or_per_within_set_sd=or_sd,
        within_set_sd_feature=sd_w,
        delta_loglik_total=delta_ll,
        delta_loglik_per_event=delta_ll_per_event,
        lrt_stat=lrt_stat,
        p_lrt=p_lrt,
        wald_stat=wald_stat,
        p_wald=p_wald,
        df=rank_z,
        full_fit=full_fit,
    )


@dataclass(frozen=True)
class ScoreVsRefitBenchmark:
    """Comparison between fast Fit-Null-Once score test and full model refit."""

    frequency: float
    score_stat: float
    lrt_stat: float
    wald_stat: float
    p_score: float
    p_lrt: float
    p_wald: float
    abs_p_diff_score_lrt: float
    rel_stat_diff_score_lrt: float
    decision_boundary: float
    near_boundary: bool
    decision_agrees: bool
    score_result: FrequencyScoreResult
    refit_summary: ActualFitEffectSummary


def benchmark_score_vs_refit(
    scanner: FitNullOnceScanner,
    frequency: float,
    Z_f: np.ndarray,
    *,
    decision_boundary: float = 0.025,
    boundary_window: tuple[float, float] = (0.005, 0.10),
) -> ScoreVsRefitBenchmark:
    """Benchmark fast Fit-Null-Once score test against full conditional-choice MLE refit.

    Explicitly flags boundary proximity (e.g., `p ~ 0.025`) and agreement between fast
    score and exact LRT decisions (`core_method_synthesis.md` §2B).
    """
    score_res = scanner.scan_frequency(frequency, Z_f, term_type="main")
    refit_res = fit_effect_from_model(
        scanner.null_fit,
        frequency,
        Z_f,
        l2_target=0.0,
        rcond=scanner.rcond,
    )
    abs_p_diff = abs(score_res.p_value_model - refit_res.p_lrt)
    denom = max(1e-12, abs(refit_res.lrt_stat))
    rel_stat_diff = abs(score_res.score_stat_model - refit_res.lrt_stat) / denom

    lo, hi = float(boundary_window[0]), float(boundary_window[1])
    p_min = min(score_res.p_value_model, refit_res.p_lrt)
    p_max = max(score_res.p_value_model, refit_res.p_lrt)
    near_boundary = (p_min <= hi) and (p_max >= lo)
    decision_agrees = (score_res.p_value_model <= decision_boundary) == (
        refit_res.p_lrt <= decision_boundary
    )

    return ScoreVsRefitBenchmark(
        frequency=float(frequency),
        score_stat=score_res.score_stat_model,
        lrt_stat=refit_res.lrt_stat,
        wald_stat=refit_res.wald_stat,
        p_score=score_res.p_value_model,
        p_lrt=refit_res.p_lrt,
        p_wald=refit_res.p_wald,
        abs_p_diff_score_lrt=abs_p_diff,
        rel_stat_diff_score_lrt=rel_stat_diff,
        decision_boundary=float(decision_boundary),
        near_boundary=bool(near_boundary),
        decision_agrees=bool(decision_agrees),
        score_result=score_res,
        refit_summary=refit_res,
    )
