"""3-Model Buffered-Region Blocked-CV, Two-Way Clustering & Simultaneous Specificity.

Implements the predictive comparison and uncertainty engine required by
`core_method_synthesis.md` (§2C, §3) and `docs/mega_investigation/RECOMMENDATIONS.md` (§2B–§3):

1. Buffered-Region Blocked-CV & Leave-One-Plant-Out (LOPO) Harness:
   - Holds entire buffered genomic blocks (and any linked paralog/overlap IDs)
     together across ALL plants in fold assignment, with strict spatial embargo
     (`|coord_train - coord_val| > buffer_bp` on every contig).
   - Fits all feature preprocessing and ridge-penalty selection strictly inside
     training folds (zero validation leakage).
   - Compares on identical candidate sets and folds:
       Model 1: Nuisance baseline;
       Model 2: Model 1 + fixed masked 1/10.3 flank score (1-df or 2-df);
       Model 3: Strictly regularized free-position additive sequence model over
                the identical unmasked flank span (explicitly refusing unpenalized
                saturated positional bases fitted jointly with WW-SS harmonics).
   - Reports paired out-of-fold conditional `Delta_LL` per event (sole primary
     proper score and pass rule), conditional OR per within-set SD (from actual
     fitted models), and multi-site "extra correct choices per 1,000 events"
     (expected hit probability and tie-aware top-k hits — descriptive secondary
     translations only, not proper scoring rules or pass gates).
2. Two-Way Clustering (`plant x block`) & Honest Simultaneous Specificity:
   - Filters to informative risk sets BEFORE counting groups, degrees of freedom,
     and small-sample factors (`G/(G-1)`, `B/(B-1)`, `C/(C-1)`).
   - Hard-forbids silent fallback when `< 20` informative groups are supplied
     (raises `ValueError` unless caller explicitly selects `mode="panel_restricted"`).
   - Computes Cameron-Gelbach-Miller two-way sandwich `V_2way = V_plant + V_block - V_cell`
     and reports raw eigenvalues honestly (flagging negative/unstable eigenvalues
     rather than silently clipping). Note: `linkage_ids` merges CV folds only;
     linked paralogs count as separate blocks in variance/bootstrap unless the
     caller merges `block_ids`.
   - Provides independent two-sided block-sign-flip, independent two-sided
     plant-sign-flip, and independent block-bootstrap checks (NEVER product wild
     weights `s_g * s_b`).
   - Computes joint signed confidence regions (`direction=None` whenever `0` lies
     inside the confidence region, using exact Cholesky-whitened ellipse projection
     in 2-D).
   - Computes the honest simultaneous specificity lower bound
     `gain(1/10.3) - max_{f in offband_rivals} gain(f)` re-selecting the strongest
     rival inside EVERY shared resample, requiring BOTH block-cluster and
     plant-cluster / two-way CGM bounds `> 0` in `mode="population"` and labeling
     `mode="panel_restricted"` scope and verdicts explicitly.

Runtime guards never rely on `assert` and remain active under `python3 -O`.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Mapping, Optional, Sequence

import numpy as np
from scipy.stats import chi2, f as f_dist, norm, t as t_dist

from .likelihood import (
    ChoiceDataset,
    ConditionalChoiceFit,
    evaluate_dataset_likelihood,
    fit_conditional_choice,
    within_set_sd,
)


# ---------------------------------------------------------------------------
# 1. Buffered-Region Blocked-CV & Leave-One-Plant-Out Fold Construction
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CVFold:
    """Single cross-validation split of risk-set indices."""

    fold_id: int
    label: str
    train_idx: np.ndarray  # sorted 1-D int64 risk-set indices
    val_idx: np.ndarray  # sorted 1-D int64 risk-set indices
    n_embargoed: int  # sets excluded from training due to spatial buffer


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def assign_buffered_block_folds(
    contigs: Sequence[Any],
    coords: Sequence[int | float] | np.ndarray,
    block_ids: Sequence[Any],
    *,
    n_folds: int = 5,
    buffer_bp: float = 100_000.0,
    linkage_ids: Optional[Sequence[Any]] = None,
    set_weights: Optional[Sequence[float] | np.ndarray] = None,
) -> list[CVFold]:
    """Build buffered genomic-region folds holding blocks and paralogs together across plants.

    Guarantees on every returned fold `f`:
    1. Every risk set appears in `val_idx` of exactly one fold.
    2. All plants/tissues sharing a `block_id` are placed in the exact same fold.
    3. All risk sets sharing a non-None `linkage_id` (paralogs / overlaps / duplicated loci)
       are placed in the exact same fold. Note: `linkage_ids` merges CV folds ONLY;
       downstream two-way variance and block-bootstrap inference treat distinct `block_ids`
       as separate blocks unless the caller merges `block_ids` beforehand.
    4. Every `(i in train_idx, j in val_idx)` on the same contig satisfies
       `|coords[i] - coords[j]| > buffer_bp` (strict spatial embargo zone).
    """
    n_sets = len(contigs)
    if n_sets == 0:
        raise ValueError("contigs must be non-empty")
    if len(block_ids) != n_sets:
        raise ValueError(f"block_ids length {len(block_ids)} != n_sets {n_sets}")
    coord_arr = np.asarray(coords, dtype=np.float64)
    if coord_arr.ndim != 1 or coord_arr.shape[0] != n_sets or not np.all(np.isfinite(coord_arr)):
        raise ValueError("coords must be a finite 1-D array of length n_sets")
    if n_folds < 2:
        raise ValueError(f"n_folds must be >= 2, got {n_folds}")
    if not np.isfinite(buffer_bp) or buffer_bp < 0.0:
        raise ValueError(f"buffer_bp must be finite and >= 0, got {buffer_bp}")

    if linkage_ids is not None and len(linkage_ids) != n_sets:
        raise ValueError(f"linkage_ids length {len(linkage_ids)} != n_sets {n_sets}")

    if set_weights is None:
        w_arr = np.ones(n_sets, dtype=np.float64)
    else:
        w_arr = np.asarray(set_weights, dtype=np.float64)
        if w_arr.ndim != 1 or w_arr.shape[0] != n_sets or np.any(w_arr < 0.0) or not np.all(np.isfinite(w_arr)):
            raise ValueError("set_weights must be finite non-negative of length n_sets")

    # 1. Union sets sharing block_id OR non-None linkage_id (across ALL plants/tissues)
    uf = _UnionFind(n_sets)
    block_first: dict[Any, int] = {}
    for i, bid in enumerate(block_ids):
        if bid in block_first:
            uf.union(block_first[bid], i)
        else:
            block_first[bid] = i

    if linkage_ids is not None:
        link_first: dict[Any, int] = {}
        for i, lid in enumerate(linkage_ids):
            if lid is None:
                continue
            if isinstance(lid, float) and np.isnan(lid):
                continue
            if lid in link_first:
                uf.union(link_first[lid], i)
            else:
                link_first[lid] = i

    comp_members: dict[int, list[int]] = {}
    for i in range(n_sets):
        root = uf.find(i)
        comp_members.setdefault(root, []).append(i)

    n_comp = len(comp_members)
    if n_comp < n_folds:
        raise ValueError(
            f"Only {n_comp} independent block/linkage units available for n_folds={n_folds}"
        )

    # 2. Order components deterministically by (primary_contig, min_coord) so folds form
    # contiguous genomic regions (minimizing buffer embargo edges).
    comp_records: list[tuple[str, float, int, float, list[int]]] = []
    for root, members in comp_members.items():
        min_contig = min(str(contigs[i]) for i in members)
        min_coord = float(min(coord_arr[i] for i in members if str(contigs[i]) == min_contig))
        weight = float(np.sum(w_arr[members]))
        comp_records.append((min_contig, min_coord, root, max(weight, 1e-9), members))
    comp_records.sort(key=lambda r: (r[0], r[1], r[2]))

    # Partition sorted components into n_folds contiguous weight-balanced chunks.
    total_w = sum(r[3] for r in comp_records)
    fold_of_set = np.full(n_sets, -1, dtype=np.int64)
    cum_w = 0.0
    cur_fold = 0
    for idx_c, rec in enumerate(comp_records):
        remaining_comps = n_comp - idx_c
        remaining_folds = n_folds - cur_fold
        # Ensure every remaining fold receives at least one component
        if remaining_comps == remaining_folds and cur_fold < n_folds - 1:
            if idx_c > 0:
                pass
        target_boundary = total_w * float(cur_fold + 1) / float(n_folds)
        if cur_fold < n_folds - 1 and cum_w >= target_boundary and idx_c > 0:
            cur_fold += 1
        elif remaining_comps < remaining_folds:
            cur_fold = n_folds - remaining_comps
        for s_idx in rec[4]:
            fold_of_set[s_idx] = cur_fold
        cum_w += rec[3]

    # Repair if trailing folds were starved (e.g., one huge component)
    used_folds = sorted(set(int(f) for f in fold_of_set))
    if len(used_folds) < n_folds:
        # Fallback to contiguous equal-count component slicing
        fold_of_set[:] = -1
        for idx_c, rec in enumerate(comp_records):
            f_id = min(n_folds - 1, (idx_c * n_folds) // n_comp)
            for s_idx in rec[4]:
                fold_of_set[s_idx] = f_id

    # Pre-index sets by contig string for O(N log N) spatial embargo filtering
    contig_strs = [str(c) for c in contigs]
    by_contig: dict[str, list[int]] = {}
    for i, cstr in enumerate(contig_strs):
        by_contig.setdefault(cstr, []).append(i)

    folds: list[CVFold] = []
    for f_id in range(n_folds):
        val_mask = fold_of_set == f_id
        val_idx = np.flatnonzero(val_mask).astype(np.int64)
        if val_idx.size == 0:
            raise ValueError(f"Fold {f_id} has empty validation set")

        embargo_mask = np.zeros(n_sets, dtype=bool)
        if buffer_bp > 0.0:
            val_coords_by_contig: dict[str, np.ndarray] = {}
            for cstr, members in by_contig.items():
                v_c = [i for i in members if val_mask[i]]
                if v_c:
                    val_coords_by_contig[cstr] = np.sort(coord_arr[v_c])

            for cstr, v_coords in val_coords_by_contig.items():
                cand_train = [i for i in by_contig[cstr] if not val_mask[i]]
                if not cand_train:
                    continue
                c_arr = coord_arr[cand_train]
                pos = np.searchsorted(v_coords, c_arr)
                too_close = np.zeros(c_arr.shape[0], dtype=bool)
                has_right = pos < v_coords.shape[0]
                if np.any(has_right):
                    too_close[has_right] |= (
                        np.abs(v_coords[pos[has_right]] - c_arr[has_right]) <= buffer_bp
                    )
                has_left = pos > 0
                if np.any(has_left):
                    too_close[has_left] |= (
                        np.abs(c_arr[has_left] - v_coords[pos[has_left] - 1]) <= buffer_bp
                    )
                for local_i, flag in enumerate(too_close):
                    if flag:
                        embargo_mask[cand_train[local_i]] = True

        train_mask = (~val_mask) & (~embargo_mask)
        train_idx = np.flatnonzero(train_mask).astype(np.int64)
        if train_idx.size == 0:
            raise ValueError(
                f"Fold {f_id} has empty training set after buffer_bp={buffer_bp} embargo"
            )
        folds.append(
            CVFold(
                fold_id=f_id,
                label=f"buffered_block_fold_{f_id}",
                train_idx=train_idx,
                val_idx=val_idx,
                n_embargoed=int(np.sum(embargo_mask)),
            )
        )

    return folds


def assign_leave_one_plant_out_folds(plant_ids: Sequence[Any]) -> list[CVFold]:
    """Construct Leave-One-Plant-Out (LOPO) cross-validation folds."""
    p_list = list(plant_ids)
    if len(p_list) == 0:
        raise ValueError("plant_ids must be a non-empty 1-D sequence")
    unique_plants = sorted(set(p_list), key=lambda x: str(x))
    if len(unique_plants) < 2:
        raise ValueError(
            f"Leave-one-plant-out requires >= 2 unique plants, got {len(unique_plants)}"
        )

    folds: list[CVFold] = []
    for idx, plant in enumerate(unique_plants):
        val_mask = np.array([x == plant for x in p_list], dtype=bool)
        val_idx = np.flatnonzero(val_mask).astype(np.int64)
        train_idx = np.flatnonzero(~val_mask).astype(np.int64)
        folds.append(
            CVFold(
                fold_id=idx,
                label=f"lopo_{plant}",
                train_idx=train_idx,
                val_idx=val_idx,
                n_embargoed=0,
            )
        )
    return folds


# ---------------------------------------------------------------------------
# 2. Strict In-Fold Preprocessing, Ridge Tuning & 3-Model Comparison
# ---------------------------------------------------------------------------


class InFoldStandardizer:
    """Training-fold-only standardizer using within-set scale (zero validation leakage)."""

    def __init__(self, min_sd: float = 1e-12) -> None:
        self.min_sd = float(min_sd)
        self.mean_: Optional[np.ndarray] = None
        self.scale_: Optional[np.ndarray] = None
        self.keep_mask_: Optional[np.ndarray] = None

    def fit(
        self,
        dataset: ChoiceDataset,
        X: np.ndarray,
        *,
        family: str = "bernoulli",
    ) -> "InFoldStandardizer":
        X_arr = np.asarray(X, dtype=np.float64)
        if X_arr.ndim == 1:
            X_arr = X_arr[:, None]
        if X_arr.ndim != 2 or X_arr.shape[0] != dataset.n_candidates:
            raise ValueError(
                f"X must have shape ({dataset.n_candidates}, p), got {X_arr.shape}"
            )
        if not np.all(np.isfinite(X_arr)):
            raise ValueError("X must contain only finite values")

        p = X_arr.shape[1]
        if p == 0:
            self.mean_ = np.zeros(0, dtype=np.float64)
            self.scale_ = np.ones(0, dtype=np.float64)
            self.keep_mask_ = np.zeros(0, dtype=bool)
            return self

        means = np.mean(X_arr, axis=0)
        scales = np.zeros(p, dtype=np.float64)
        for j in range(p):
            scales[j] = within_set_sd(dataset, X_arr[:, j], family=family)
        keep = scales > self.min_sd
        self.mean_ = means
        self.scale_ = np.where(keep, scales, 1.0)
        self.keep_mask_ = keep
        return self

    def transform(self, X: np.ndarray) -> np.ndarray:
        if self.mean_ is None or self.scale_ is None or self.keep_mask_ is None:
            raise RuntimeError("InFoldStandardizer must be fitted before transform")
        X_arr = np.asarray(X, dtype=np.float64)
        if X_arr.ndim == 1:
            X_arr = X_arr[:, None]
        if X_arr.shape[1] != self.mean_.shape[0]:
            raise ValueError(
                f"Expected {self.mean_.shape[0]} columns, got {X_arr.shape[1]}"
            )
        if X_arr.shape[1] == 0 or not np.any(self.keep_mask_):
            return np.zeros((X_arr.shape[0], 0), dtype=np.float64)
        k = self.keep_mask_
        return (X_arr[:, k] - self.mean_[None, k]) / self.scale_[None, k]


def validate_model3_design(
    X_pos_flank: np.ndarray,
    l2_pos_grid: Sequence[float],
    *,
    Z_target: Optional[np.ndarray] = None,
    include_harmonic_jointly: bool = False,
) -> np.ndarray:
    """Enforce Model 3 regularization & caller-labeled joint-fit guards (`core_method_synthesis.md` §1.2).

    1. Model 3 MUST use strictly positive ridge penalties (`l2 > 0`).
    2. `run_three_model_cv` structurally separates Model 2 (`[X_nuisance, Z_target]`) from
       Model 3 (`[X_nuisance, X_pos_flank]`); for separate Model 3, `Z_target` is legitimately
       in `span(X_pos_flank)` because `WW-SS` is linear in flank bases and is NOT rejected.
    3. `include_harmonic_jointly` is an explicit caller-labeled API guard refusing joint
       fitting of saturated positional bases alongside `WW-SS` harmonics.
    """
    pos_arr = np.asarray(X_pos_flank, dtype=np.float64)
    if pos_arr.ndim == 1:
        pos_arr = pos_arr[:, None]
    if pos_arr.ndim != 2 or pos_arr.shape[1] == 0:
        raise ValueError("X_pos_flank must be a 2-D array with at least 1 positional column")
    if not np.all(np.isfinite(pos_arr)):
        raise ValueError("X_pos_flank must contain only finite values")

    grid = np.asarray(list(l2_pos_grid), dtype=np.float64)
    if grid.ndim != 1 or grid.size == 0:
        raise ValueError("l2_pos_grid must be non-empty")
    if not np.all(np.isfinite(grid)) or np.any(grid <= 0.0):
        raise ValueError(
            "Model 3 free-position additive basis requires strictly positive ridge "
            "regularization (`l2_pos > 0`); unpenalized positional bases are forbidden"
        )

    if include_harmonic_jointly:
        raise ValueError(
            "Model 3 must compare the regularized free-position additive model against "
            "Model 2 separately — NEVER fit saturated positional bases jointly with "
            "WW-SS harmonics (linear dependence makes the harmonic unidentified; "
            "`core_method_synthesis.md` §1.2 & `RECOMMENDATIONS.md` §2B)"
        )

    if Z_target is not None:
        z_arr = np.asarray(Z_target, dtype=np.float64)
        if z_arr.ndim == 1:
            z_arr = z_arr[:, None]
        if z_arr.shape[0] != pos_arr.shape[0]:
            raise ValueError("Z_target and X_pos_flank must have the same number of candidates")

    return grid


def _inner_block_folds_for_subset(
    sub_contigs: Sequence[Any],
    sub_coords: np.ndarray,
    sub_blocks: Sequence[Any],
    sub_linkage: Optional[Sequence[Any]],
    sub_k: np.ndarray,
    inner_n_folds: int,
    buffer_bp: float,
) -> tuple[list[CVFold], bool]:
    """Create inner blocked folds strictly inside a training split.

    Returns `(inner_folds, used_unbuffered_fallback)` where `used_unbuffered_fallback`
    is `True` iff `buffer_bp > 0` could not be satisfied on the training subset and
    inner CV fell back to `buffer_bp=0.0`.
    """
    n_unique_blocks = len(set(sub_blocks))
    k_inner = min(inner_n_folds, n_unique_blocks)
    if k_inner < 2:
        raise ValueError("Training fold has fewer than 2 blocks for inner CV tuning")
    if buffer_bp <= 0.0:
        return (
            assign_buffered_block_folds(
                sub_contigs,
                sub_coords,
                sub_blocks,
                n_folds=k_inner,
                buffer_bp=0.0,
                linkage_ids=sub_linkage,
                set_weights=sub_k,
            ),
            False,
        )
    # Try requested buffer_bp first; if training subset is small (or coords omitted) and
    # buffer leaves an empty inner fold, fall back cleanly to unbuffered inner block splits
    # and record the fallback explicitly on ThreeModelCVResult.
    try:
        return (
            assign_buffered_block_folds(
                sub_contigs,
                sub_coords,
                sub_blocks,
                n_folds=k_inner,
                buffer_bp=buffer_bp,
                linkage_ids=sub_linkage,
                set_weights=sub_k,
            ),
            False,
        )
    except ValueError:
        return (
            assign_buffered_block_folds(
                sub_contigs,
                sub_coords,
                sub_blocks,
                n_folds=k_inner,
                buffer_bp=0.0,
                linkage_ids=sub_linkage,
                set_weights=sub_k,
            ),
            True,
        )


def _select_ridge_in_fold(
    train_ds: ChoiceDataset,
    X_fixed_train: np.ndarray,
    X_pen_train: np.ndarray,
    l2_fixed: float,
    l2_pen_grid: Sequence[float],
    inner_folds: Sequence[CVFold],
    *,
    family: str,
    rcond: float,
) -> float:
    """Select ridge penalty strictly via inner-CV OOF conditional log-likelihood."""
    grid = [float(v) for v in l2_pen_grid]
    if len(grid) == 1:
        return grid[0]

    best_l2 = grid[0]
    best_score = -np.inf

    for cand_l2 in grid:
        total_oof_ll = 0.0
        for infold in inner_folds:
            tr_ds, tr_rows = train_ds.subset_sets(infold.train_idx)
            va_ds, va_rows = train_ds.subset_sets(infold.val_idx)

            std_fix = InFoldStandardizer().fit(tr_ds, X_fixed_train[tr_rows], family=family)
            std_pen = InFoldStandardizer().fit(tr_ds, X_pen_train[tr_rows], family=family)
            Xf_tr = std_fix.transform(X_fixed_train[tr_rows])
            Xp_tr = std_pen.transform(X_pen_train[tr_rows])
            Xf_va = std_fix.transform(X_fixed_train[va_rows])
            Xp_va = std_pen.transform(X_pen_train[va_rows])

            X_tr = np.hstack([Xf_tr, Xp_tr]) if (Xf_tr.shape[1] + Xp_tr.shape[1]) > 0 else np.zeros((tr_ds.n_candidates, 0))
            X_va = np.hstack([Xf_va, Xp_va]) if (Xf_va.shape[1] + Xp_va.shape[1]) > 0 else np.zeros((va_ds.n_candidates, 0))
            pen_vec = np.concatenate(
                [
                    np.full(Xf_tr.shape[1], float(l2_fixed), dtype=np.float64),
                    np.full(Xp_tr.shape[1], cand_l2, dtype=np.float64),
                ]
            )
            fit = fit_conditional_choice(
                tr_ds, X_tr, family=family, l2_penalty=pen_vec, rcond=rcond
            )
            eta_va = va_ds.offsets + (X_va @ fit.coef if X_va.shape[1] > 0 else 0.0)
            ll_va, _, _, _ = evaluate_dataset_likelihood(va_ds, eta_va, family=family)
            total_oof_ll += ll_va

        if total_oof_ll > best_score:
            best_score = total_oof_ll
            best_l2 = cand_l2

    return best_l2


def compute_multisite_hit_counts(
    dataset: ChoiceDataset,
    eta: np.ndarray,
    *,
    family: str = "bernoulli",
) -> tuple[np.ndarray, np.ndarray]:
    """Compute descriptive per-risk-set multi-site hit counts (secondary translation only).

    Conditional log-likelihood (`Delta_LL` per event) is the sole primary proper score and
    pass rule. Both hit-count rules below are descriptive secondary translations (the linear
    expected-hit score rewards overconfident log-odds and is improper if optimized or gated):

    For each informative risk set `s` with observed subset `S_s` (`k_s = sum(y_s)`):
    1. `expected_hits[s] = sum_{j in S_s} pi_{sj}` (for binary `y`, equals exact
       `E_{S_hat ~ P(.|k_s)}[|S_hat cap S_s|]` in `[0, k_s]`; for multinomial counts,
       equals `sum_j y_{sj} * p_{sj}`, the expected number of draws matching observed sites).
    2. `topk_hits[s]` = tie-aware number of observed events falling inside the top `k_s`
       candidates ranked by `eta_s` (splitting ties at the `k_s`-th rank proportionally).

    Uninformative sets receive `0.0`.
    """
    _, _, per_set_inf, states = evaluate_dataset_likelihood(dataset, eta, family=family)
    n_sets = dataset.n_sets
    expected_hits = np.zeros(n_sets, dtype=np.float64)
    topk_hits = np.zeros(n_sets, dtype=np.float64)

    for s, st in enumerate(states):
        if not per_set_inf[s]:
            continue
        sl = dataset.set_slice(s)
        ys = dataset.y[sl].astype(np.float64)
        es = eta[sl]

        if family == "bernoulli":
            expected_hits[s] = float(np.dot(ys, st.pi))
        else:
            p = st.pi / float(st.k)
            expected_hits[s] = float(np.dot(ys, p))

        # Tie-aware top-k_s hit count (cap k_sel at m_s for multinomial counts > m_s)
        k_sel = min(st.k, st.m)
        order = np.argsort(-es, kind="mergesort")
        sorted_e = es[order]
        thresh = sorted_e[k_sel - 1]
        strictly_above = es > thresh + 1e-14
        tied_at_thresh = np.abs(es - thresh) <= 1e-14
        n_above = int(np.sum(strictly_above))
        n_tied = int(np.sum(tied_at_thresh))
        rem = k_sel - n_above
        frac = float(rem) / float(n_tied) if n_tied > 0 else 0.0
        topk_hits[s] = float(np.sum(ys[strictly_above])) + frac * float(np.sum(ys[tied_at_thresh]))

    return expected_hits, topk_hits


@dataclass(frozen=True)
class ThreeModelCVResult:
    """Paired out-of-fold comparison of Models 1, 2, and 3 on identical candidates & folds."""

    family: str
    n_folds: int
    n_sets_total: int
    n_sets_informative: int
    n_events_informative: int
    k_per_set: np.ndarray
    k_informative_per_set: np.ndarray  # zero on uninformative (k==0 or k==m) sets
    informative_mask: np.ndarray
    # Per-set OOF conditional log-likelihoods
    oof_ll_m1: np.ndarray
    oof_ll_m2: np.ndarray
    oof_ll_m3: np.ndarray
    oof_delta_ll_m2_vs_m1: np.ndarray
    oof_delta_ll_m3_vs_m1: np.ndarray
    oof_delta_ll_m2_vs_m3: np.ndarray
    # Headline per-event OOF Delta_LL
    delta_ll_per_event_m2_vs_m1: float
    delta_ll_per_event_m3_vs_m1: float
    delta_ll_per_event_m2_vs_m3: float
    # Per-set multi-site hit counts and extra correct choices per 1,000 events
    expected_hits_m1: np.ndarray
    expected_hits_m2: np.ndarray
    expected_hits_m3: np.ndarray
    topk_hits_m1: np.ndarray
    topk_hits_m2: np.ndarray
    topk_hits_m3: np.ndarray
    extra_expected_hits_per_1000_m2_vs_m1: float
    extra_expected_hits_per_1000_m3_vs_m1: float
    extra_expected_hits_per_1000_m2_vs_m3: float
    extra_topk_hits_per_1000_m2_vs_m1: float
    extra_topk_hits_per_1000_m3_vs_m1: float
    extra_topk_hits_per_1000_m2_vs_m3: float
    # Actual-fit Model 2 effect sizes (never from score magnitude)
    fold_beta_target_m2: np.ndarray  # shape (n_folds, q)
    fold_or_per_within_set_sd_m2: np.ndarray  # shape (n_folds,)
    median_or_per_within_set_sd_m2: float
    full_fit_or_per_within_set_sd_m2: float
    # In-fold tuned penalties
    selected_l2_nuisance_per_fold: tuple[float, ...]
    selected_l2_pos_per_fold: tuple[float, ...]
    n_embargoed_per_fold: tuple[int, ...]
    inner_cv_unbuffered_fallback_per_fold: tuple[bool, ...]
    folds: tuple[CVFold, ...]


def _verify_cv_fold_separation(
    folds: Sequence[CVFold],
    n_sets: int,
    *,
    contigs: Optional[Sequence[Any]] = None,
    coords: Optional[Sequence[int | float] | np.ndarray] = None,
    block_ids: Optional[Sequence[Any]] = None,
    linkage_ids: Optional[Sequence[Any]] = None,
    buffer_bp: float = 0.0,
) -> None:
    """Verify supplied CV folds honor block, linkage, and spatial buffer separation."""
    if block_ids is not None:
        if len(block_ids) != n_sets:
            raise ValueError(f"block_ids length {len(block_ids)} != n_sets {n_sets}")
        block_to_fold: dict[Any, int] = {}
        for fld in folds:
            val_blocks: set[Any] = set()
            for vi in fld.val_idx.tolist():
                bid = block_ids[vi]
                prev = block_to_fold.get(bid)
                if prev is not None and prev != fld.fold_id:
                    raise ValueError(
                        f"Block {bid!r} is split across validation folds {prev} and {fld.fold_id}"
                    )
                block_to_fold[bid] = fld.fold_id
                val_blocks.add(bid)
            for ti in fld.train_idx.tolist():
                if block_ids[ti] in val_blocks:
                    raise ValueError(
                        f"Block {block_ids[ti]!r} appears in both train_idx and val_idx of fold {fld.fold_id}"
                    )

    if linkage_ids is not None:
        if len(linkage_ids) != n_sets:
            raise ValueError(f"linkage_ids length {len(linkage_ids)} != n_sets {n_sets}")
        link_to_fold: dict[Any, int] = {}
        for fld in folds:
            val_links: set[Any] = set()
            for vi in fld.val_idx.tolist():
                lid = linkage_ids[vi]
                if lid is None or (isinstance(lid, float) and np.isnan(lid)):
                    continue
                prev = link_to_fold.get(lid)
                if prev is not None and prev != fld.fold_id:
                    raise ValueError(
                        f"Linkage unit {lid!r} is split across validation folds {prev} and {fld.fold_id}"
                    )
                link_to_fold[lid] = fld.fold_id
                val_links.add(lid)
            for ti in fld.train_idx.tolist():
                lid = linkage_ids[ti]
                if lid is None or (isinstance(lid, float) and np.isnan(lid)):
                    continue
                if lid in val_links:
                    raise ValueError(
                        f"Linkage unit {lid!r} appears in both train_idx and val_idx of fold {fld.fold_id}"
                    )

    if contigs is not None and coords is not None and buffer_bp > 0.0:
        if len(contigs) != n_sets:
            raise ValueError(f"contigs length {len(contigs)} != n_sets {n_sets}")
        coord_arr = np.asarray(coords, dtype=np.float64)
        if coord_arr.ndim != 1 or coord_arr.shape[0] != n_sets or not np.all(np.isfinite(coord_arr)):
            raise ValueError("coords must be a finite 1-D array of length n_sets")
        contig_strs = [str(c) for c in contigs]
        for fld in folds:
            val_by_c: dict[str, list[float]] = {}
            for vi in fld.val_idx.tolist():
                val_by_c.setdefault(contig_strs[vi], []).append(float(coord_arr[vi]))
            val_sorted = {c: np.sort(np.asarray(v, dtype=np.float64)) for c, v in val_by_c.items()}
            train_by_c: dict[str, list[float]] = {}
            for ti in fld.train_idx.tolist():
                c = contig_strs[ti]
                if c in val_sorted:
                    train_by_c.setdefault(c, []).append(float(coord_arr[ti]))
            for c, t_list in train_by_c.items():
                v_c = val_sorted[c]
                t_c = np.asarray(t_list, dtype=np.float64)
                pos = np.searchsorted(v_c, t_c)
                has_right = pos < v_c.shape[0]
                if np.any(has_right):
                    min_r = float(np.min(np.abs(v_c[pos[has_right]] - t_c[has_right])))
                    if min_r <= buffer_bp:
                        raise ValueError(
                            f"Fold {fld.fold_id} violates spatial embargo on contig {c!r}: "
                            f"train-val distance {min_r:.3g} <= buffer_bp={buffer_bp:.3g}"
                        )
                has_left = pos > 0
                if np.any(has_left):
                    min_l = float(np.min(np.abs(t_c[has_left] - v_c[pos[has_left] - 1])))
                    if min_l <= buffer_bp:
                        raise ValueError(
                            f"Fold {fld.fold_id} violates spatial embargo on contig {c!r}: "
                            f"train-val distance {min_l:.3g} <= buffer_bp={buffer_bp:.3g}"
                        )


def run_three_model_cv(
    dataset: ChoiceDataset,
    X_nuisance: np.ndarray,
    Z_target: np.ndarray,
    X_pos_flank: np.ndarray,
    folds: Sequence[CVFold],
    *,
    contigs: Optional[Sequence[Any]] = None,
    coords: Optional[Sequence[int | float] | np.ndarray] = None,
    block_ids: Optional[Sequence[Any]] = None,
    linkage_ids: Optional[Sequence[Any]] = None,
    buffer_bp: float = 100_000.0,
    verify_fold_separation: bool = True,
    family: str = "bernoulli",
    l2_nuisance_grid: Sequence[float] = (0.01, 0.1, 1.0, 10.0),
    l2_target: float = 0.0,
    l2_pos_grid: Sequence[float] = (0.1, 1.0, 10.0, 100.0),
    inner_n_folds: int = 3,
    rcond: float = 1e-10,
) -> ThreeModelCVResult:
    """Run leak-free 3-model comparison on identical candidate sets and buffered folds.

    - Model 1: `X_nuisance` (in-fold standardized + inner-CV ridge tuned).
    - Model 2: `[X_nuisance, Z_target]` (fixed masked 1/10.3 flank score).
    - Model 3: `[X_nuisance, X_pos_flank]` (strictly positive inner-CV ridge on
      free-position additive flank basis over the identical flank span).
    """
    n_cand = dataset.n_candidates
    n_sets = dataset.n_sets

    X0 = np.asarray(X_nuisance, dtype=np.float64)
    if X0.ndim == 1:
        X0 = X0[:, None]
    if X0.ndim != 2 or X0.shape[0] != n_cand:
        raise ValueError(f"X_nuisance must have shape ({n_cand}, p), got {X0.shape}")
    if not np.all(np.isfinite(X0)):
        raise ValueError("X_nuisance must contain only finite values")

    Zt = np.asarray(Z_target, dtype=np.float64)
    if Zt.ndim == 1:
        Zt = Zt[:, None]
    if Zt.ndim != 2 or Zt.shape[0] != n_cand or Zt.shape[1] == 0:
        raise ValueError(f"Z_target must have shape ({n_cand}, q>=1), got {Zt.shape}")
    if not np.all(np.isfinite(Zt)):
        raise ValueError("Z_target must contain only finite values")

    pos_grid = validate_model3_design(X_pos_flank, l2_pos_grid, Z_target=Zt)
    Xpos = np.asarray(X_pos_flank, dtype=np.float64)
    if Xpos.ndim == 1:
        Xpos = Xpos[:, None]

    nuis_grid = [float(v) for v in l2_nuisance_grid]
    if len(nuis_grid) == 0 or any((not np.isfinite(v)) or v < 0.0 for v in nuis_grid):
        raise ValueError("l2_nuisance_grid must contain finite non-negative penalties")
    if not np.isfinite(l2_target) or l2_target < 0.0:
        raise ValueError("l2_target must be finite and >= 0")

    # Verify folds cover every set out-of-fold exactly once and have no train/val overlap
    val_counts = np.zeros(n_sets, dtype=np.int64)
    for fld in folds:
        if np.intersect1d(fld.train_idx, fld.val_idx).size > 0:
            raise ValueError(f"Fold {fld.fold_id} has overlapping train_idx and val_idx")
        val_counts[fld.val_idx] += 1
    if not np.all(val_counts == 1):
        raise ValueError("Folds must cover every risk set in val_idx exactly once")

    if verify_fold_separation:
        _verify_cv_fold_separation(
            folds,
            n_sets,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=buffer_bp,
        )

    # Prepare metadata for inner-CV penalty selection inside training folds
    c_arr = list(contigs) if contigs is not None else ["contig0"] * n_sets
    x_arr = (
        np.asarray(coords, dtype=np.float64)
        if coords is not None
        else np.arange(n_sets, dtype=np.float64)
    )
    b_arr = (
        list(block_ids)
        if block_ids is not None
        else (dataset.block_ids.tolist() if dataset.block_ids is not None else list(range(n_sets)))
    )
    l_arr = list(linkage_ids) if linkage_ids is not None else None
    k_all = dataset.set_k()

    oof_eta_m1 = np.zeros(n_cand, dtype=np.float64)
    oof_eta_m2 = np.zeros(n_cand, dtype=np.float64)
    oof_eta_m3 = np.zeros(n_cand, dtype=np.float64)

    q_target = Zt.shape[1]
    fold_betas = np.zeros((len(folds), q_target), dtype=np.float64)
    fold_ors = np.zeros(len(folds), dtype=np.float64)
    sel_l2_nuis: list[float] = []
    sel_l2_pos: list[float] = []
    inner_fallback_flags: list[bool] = []

    for f_i, fld in enumerate(folds):
        tr_ds, tr_rows = dataset.subset_sets(fld.train_idx)
        va_ds, va_rows = dataset.subset_sets(fld.val_idx)

        need_inner = (len(nuis_grid) > 1) or (len(pos_grid) > 1)
        inner_folds: list[CVFold] = []
        used_unbuffered_fb = False
        if need_inner:
            sub_contigs = [c_arr[i] for i in fld.train_idx]
            sub_coords = x_arr[fld.train_idx]
            sub_blocks = [b_arr[i] for i in fld.train_idx]
            sub_link = None if l_arr is None else [l_arr[i] for i in fld.train_idx]
            sub_k = k_all[fld.train_idx]
            inner_folds, used_unbuffered_fb = _inner_block_folds_for_subset(
                sub_contigs,
                sub_coords,
                sub_blocks,
                sub_link,
                sub_k,
                inner_n_folds=inner_n_folds,
                buffer_bp=buffer_bp,
            )
        inner_fallback_flags.append(used_unbuffered_fb)

        # Tune Model 1 nuisance ridge strictly inside training fold
        if X0.shape[1] > 0 and len(nuis_grid) > 1:
            l2_n = _select_ridge_in_fold(
                tr_ds,
                np.zeros((tr_ds.n_candidates, 0), dtype=np.float64),
                X0[tr_rows],
                l2_fixed=0.0,
                l2_pen_grid=nuis_grid,
                inner_folds=inner_folds,
                family=family,
                rcond=rcond,
            )
        else:
            l2_n = nuis_grid[0]
        sel_l2_nuis.append(l2_n)

        # Tune Model 3 positional ridge strictly inside training fold
        if len(pos_grid) > 1:
            l2_p = _select_ridge_in_fold(
                tr_ds,
                X0[tr_rows],
                Xpos[tr_rows],
                l2_fixed=l2_n,
                l2_pen_grid=pos_grid.tolist(),
                inner_folds=inner_folds,
                family=family,
                rcond=rcond,
            )
        else:
            l2_p = float(pos_grid[0])
        sel_l2_pos.append(l2_p)

        # Fit preprocessing strictly inside training fold
        std_n = InFoldStandardizer().fit(tr_ds, X0[tr_rows], family=family)
        std_z = InFoldStandardizer().fit(tr_ds, Zt[tr_rows], family=family)
        std_p = InFoldStandardizer().fit(tr_ds, Xpos[tr_rows], family=family)

        Xn_tr = std_n.transform(X0[tr_rows])
        Xn_va = std_n.transform(X0[va_rows])
        Zt_tr = std_z.transform(Zt[tr_rows])
        Zt_va = std_z.transform(Zt[va_rows])
        Xp_tr = std_p.transform(Xpos[tr_rows])
        Xp_va = std_p.transform(Xpos[va_rows])

        # --- Model 1 ---
        fit1 = fit_conditional_choice(
            tr_ds,
            Xn_tr,
            family=family,
            l2_penalty=l2_n,
            rcond=rcond,
        )
        oof_eta_m1[va_rows] = va_ds.offsets + (Xn_va @ fit1.coef if Xn_va.shape[1] > 0 else 0.0)

        # --- Model 2 ---
        X2_tr = np.hstack([Xn_tr, Zt_tr]) if Xn_tr.shape[1] > 0 else Zt_tr
        X2_va = np.hstack([Xn_va, Zt_va]) if Xn_va.shape[1] > 0 else Zt_va
        pen2 = np.concatenate(
            [
                np.full(Xn_tr.shape[1], l2_n, dtype=np.float64),
                np.full(Zt_tr.shape[1], float(l2_target), dtype=np.float64),
            ]
        )
        fit2 = fit_conditional_choice(
            tr_ds,
            X2_tr,
            family=family,
            l2_penalty=pen2,
            rcond=rcond,
        )
        oof_eta_m2[va_rows] = va_ds.offsets + (X2_va @ fit2.coef if X2_va.shape[1] > 0 else 0.0)

        # Extract Model 2 effect in raw within-set SD units from this actual fit
        beta_z_std = fit2.coef[Xn_tr.shape[1] :]
        if std_z.keep_mask_ is not None and std_z.scale_ is not None:
            raw_beta = np.zeros(q_target, dtype=np.float64)
            raw_beta[std_z.keep_mask_] = beta_z_std / std_z.scale_[std_z.keep_mask_]
        else:
            raw_beta = np.zeros(q_target, dtype=np.float64)
        fold_betas[f_i] = raw_beta
        if q_target == 1:
            sd_tr = within_set_sd(tr_ds, Zt[tr_rows, 0], family=family)
            fold_ors[f_i] = float(np.exp(float(raw_beta[0]) * sd_tr))
        else:
            lin_tr = Zt[tr_rows] @ raw_beta
            fold_ors[f_i] = float(np.exp(within_set_sd(tr_ds, lin_tr, family=family)))

        # --- Model 3 ---
        X3_tr = np.hstack([Xn_tr, Xp_tr]) if Xn_tr.shape[1] > 0 else Xp_tr
        X3_va = np.hstack([Xn_va, Xp_va]) if Xn_va.shape[1] > 0 else Xp_va
        pen3 = np.concatenate(
            [
                np.full(Xn_tr.shape[1], l2_n, dtype=np.float64),
                np.full(Xp_tr.shape[1], l2_p, dtype=np.float64),
            ]
        )
        fit3 = fit_conditional_choice(
            tr_ds,
            X3_tr,
            family=family,
            l2_penalty=pen3,
            rcond=rcond,
        )
        oof_eta_m3[va_rows] = va_ds.offsets + (X3_va @ fit3.coef if X3_va.shape[1] > 0 else 0.0)

    # Evaluate exact OOF conditional log-likelihoods and multi-site hit metrics
    _, ll1, inf1, _ = evaluate_dataset_likelihood(dataset, oof_eta_m1, family=family)
    _, ll2, _, _ = evaluate_dataset_likelihood(dataset, oof_eta_m2, family=family)
    _, ll3, _, _ = evaluate_dataset_likelihood(dataset, oof_eta_m3, family=family)

    exp1, top1 = compute_multisite_hit_counts(dataset, oof_eta_m1, family=family)
    exp2, top2 = compute_multisite_hit_counts(dataset, oof_eta_m2, family=family)
    exp3, top3 = compute_multisite_hit_counts(dataset, oof_eta_m3, family=family)

    n_inf = int(np.sum(inf1))
    n_ev_inf = int(np.sum(k_all[inf1]))
    denom_ev = float(max(1, n_ev_inf))

    d21 = np.where(inf1, ll2 - ll1, 0.0)
    d31 = np.where(inf1, ll3 - ll1, 0.0)
    d23 = np.where(inf1, ll2 - ll3, 0.0)

    # Full-dataset actual Model 2 fit (using median selected nuisance penalty) for reference OR
    med_l2_n = float(np.median(sel_l2_nuis))
    std_n_full = InFoldStandardizer().fit(dataset, X0, family=family)
    std_z_full = InFoldStandardizer().fit(dataset, Zt, family=family)
    Xn_f = std_n_full.transform(X0)
    Zt_f = std_z_full.transform(Zt)
    X2_f = np.hstack([Xn_f, Zt_f]) if Xn_f.shape[1] > 0 else Zt_f
    pen2_f = np.concatenate(
        [
            np.full(Xn_f.shape[1], med_l2_n, dtype=np.float64),
            np.full(Zt_f.shape[1], float(l2_target), dtype=np.float64),
        ]
    )
    fit2_full = fit_conditional_choice(
        dataset, X2_f, family=family, l2_penalty=pen2_f, rcond=rcond
    )
    beta_z_full_std = fit2_full.coef[Xn_f.shape[1] :]
    raw_beta_full = np.zeros(q_target, dtype=np.float64)
    if std_z_full.keep_mask_ is not None and std_z_full.scale_ is not None:
        raw_beta_full[std_z_full.keep_mask_] = (
            beta_z_full_std / std_z_full.scale_[std_z_full.keep_mask_]
        )
    if q_target == 1:
        full_or = float(
            np.exp(float(raw_beta_full[0]) * within_set_sd(dataset, Zt[:, 0], family=family))
        )
    else:
        full_or = float(np.exp(within_set_sd(dataset, Zt @ raw_beta_full, family=family)))

    k_inf_per_set = np.where(inf1, k_all, 0).astype(np.int64)

    return ThreeModelCVResult(
        family=family,
        n_folds=len(folds),
        n_sets_total=n_sets,
        n_sets_informative=n_inf,
        n_events_informative=n_ev_inf,
        k_per_set=k_all,
        k_informative_per_set=k_inf_per_set,
        informative_mask=inf1,
        oof_ll_m1=ll1,
        oof_ll_m2=ll2,
        oof_ll_m3=ll3,
        oof_delta_ll_m2_vs_m1=d21,
        oof_delta_ll_m3_vs_m1=d31,
        oof_delta_ll_m2_vs_m3=d23,
        delta_ll_per_event_m2_vs_m1=float(np.sum(d21) / denom_ev),
        delta_ll_per_event_m3_vs_m1=float(np.sum(d31) / denom_ev),
        delta_ll_per_event_m2_vs_m3=float(np.sum(d23) / denom_ev),
        expected_hits_m1=exp1,
        expected_hits_m2=exp2,
        expected_hits_m3=exp3,
        topk_hits_m1=top1,
        topk_hits_m2=top2,
        topk_hits_m3=top3,
        extra_expected_hits_per_1000_m2_vs_m1=float(1000.0 * np.sum(exp2 - exp1) / denom_ev),
        extra_expected_hits_per_1000_m3_vs_m1=float(1000.0 * np.sum(exp3 - exp1) / denom_ev),
        extra_expected_hits_per_1000_m2_vs_m3=float(1000.0 * np.sum(exp2 - exp3) / denom_ev),
        extra_topk_hits_per_1000_m2_vs_m1=float(1000.0 * np.sum(top2 - top1) / denom_ev),
        extra_topk_hits_per_1000_m3_vs_m1=float(1000.0 * np.sum(top3 - top1) / denom_ev),
        extra_topk_hits_per_1000_m2_vs_m3=float(1000.0 * np.sum(top2 - top3) / denom_ev),
        fold_beta_target_m2=fold_betas,
        fold_or_per_within_set_sd_m2=fold_ors,
        median_or_per_within_set_sd_m2=float(np.median(fold_ors)),
        full_fit_or_per_within_set_sd_m2=full_or,
        selected_l2_nuisance_per_fold=tuple(sel_l2_nuis),
        selected_l2_pos_per_fold=tuple(sel_l2_pos),
        n_embargoed_per_fold=tuple(fld.n_embargoed for fld in folds),
        inner_cv_unbuffered_fallback_per_fold=tuple(inner_fallback_flags),
        folds=tuple(folds),
    )


@dataclass(frozen=True)
class LeaveOnePlantOutResult:
    """Leave-one-plant-out stability summary for Model 2 vs Model 1."""

    plant_labels: tuple[str, ...]
    per_plant_delta_ll_per_event: np.ndarray
    per_plant_extra_expected_hits_per_1000: np.ndarray
    per_plant_or_per_within_set_sd: np.ndarray
    per_plant_events: np.ndarray
    pooled_delta_ll_per_event: float
    fraction_plants_positive: float
    min_plant_delta_ll_per_event: float
    median_plant_delta_ll_per_event: float
    max_plant_delta_ll_per_event: float
    per_plant_informative: np.ndarray
    n_plants_total: int
    n_plants_informative: int
    n_plants_empty: int
    n_plants_eff: float
    plant_imbalance_warning: Optional[str]

    @property
    def n_plants(self) -> int:
        return self.n_plants_informative


def run_leave_one_plant_out_stability(
    dataset: ChoiceDataset,
    X_nuisance: np.ndarray,
    Z_target: np.ndarray,
    plant_ids: Sequence[Any],
    *,
    family: str = "bernoulli",
    l2_nuisance: float = 0.1,
    l2_target: float = 0.0,
    rcond: float = 1e-10,
) -> LeaveOnePlantOutResult:
    """Check leave-one-plant-out stability of Model 2 vs Model 1 across plants.

    Excludes empty/uninformative plants (`per_plant_events == 0` or zero informative
    risk sets) from `fraction_plants_positive`, `min_plant_delta_ll_per_event`,
    `median_plant_delta_ll_per_event`, and `max_plant_delta_ll_per_event`, while
    reporting `n_plants_total`, `n_plants_informative`, `n_plants_empty`, and the
    Kish effective plant count `n_plants_eff` weighted by informative events per plant.
    """
    folds = assign_leave_one_plant_out_folds(plant_ids)
    n_cand = dataset.n_candidates
    X0 = np.asarray(X_nuisance, dtype=np.float64)
    if X0.ndim == 1:
        X0 = X0[:, None]
    Zt = np.asarray(Z_target, dtype=np.float64)
    if Zt.ndim == 1:
        Zt = Zt[:, None]
    if X0.shape[0] != n_cand or Zt.shape[0] != n_cand:
        raise ValueError("Design matrices must match dataset.n_candidates")

    labels: list[str] = []
    dll_vec = np.zeros(len(folds), dtype=np.float64)
    hits_vec = np.zeros(len(folds), dtype=np.float64)
    or_vec = np.zeros(len(folds), dtype=np.float64)
    ev_vec = np.zeros(len(folds), dtype=np.int64)
    inf_sets_vec = np.zeros(len(folds), dtype=np.int64)
    total_dll = 0.0
    total_ev = 0

    for idx, fld in enumerate(folds):
        labels.append(fld.label)
        tr_ds, tr_rows = dataset.subset_sets(fld.train_idx)
        va_ds, va_rows = dataset.subset_sets(fld.val_idx)

        std_n = InFoldStandardizer().fit(tr_ds, X0[tr_rows], family=family)
        std_z = InFoldStandardizer().fit(tr_ds, Zt[tr_rows], family=family)
        Xn_tr, Xn_va = std_n.transform(X0[tr_rows]), std_n.transform(X0[va_rows])
        Zt_tr, Zt_va = std_z.transform(Zt[tr_rows]), std_z.transform(Zt[va_rows])

        fit1 = fit_conditional_choice(
            tr_ds, Xn_tr, family=family, l2_penalty=l2_nuisance, rcond=rcond
        )
        X2_tr = np.hstack([Xn_tr, Zt_tr]) if Xn_tr.shape[1] > 0 else Zt_tr
        X2_va = np.hstack([Xn_va, Zt_va]) if Xn_va.shape[1] > 0 else Zt_va
        pen2 = np.concatenate(
            [
                np.full(Xn_tr.shape[1], float(l2_nuisance), dtype=np.float64),
                np.full(Zt_tr.shape[1], float(l2_target), dtype=np.float64),
            ]
        )
        fit2 = fit_conditional_choice(
            tr_ds, X2_tr, family=family, l2_penalty=pen2, rcond=rcond
        )

        eta1 = va_ds.offsets + (Xn_va @ fit1.coef if Xn_va.shape[1] > 0 else 0.0)
        eta2 = va_ds.offsets + (X2_va @ fit2.coef if X2_va.shape[1] > 0 else 0.0)
        _, ll1, inf1, _ = evaluate_dataset_likelihood(va_ds, eta1, family=family)
        _, ll2, _, _ = evaluate_dataset_likelihood(va_ds, eta2, family=family)
        exp1, _ = compute_multisite_hit_counts(va_ds, eta1, family=family)
        exp2, _ = compute_multisite_hit_counts(va_ds, eta2, family=family)

        k_va = va_ds.set_k()
        n_inf_s = int(np.sum(inf1))
        n_ev = int(np.sum(k_va[inf1]))
        inf_sets_vec[idx] = n_inf_s
        ev_vec[idx] = n_ev
        d_sum = float(np.sum(np.where(inf1, ll2 - ll1, 0.0)))
        h_sum = float(np.sum(np.where(inf1, exp2 - exp1, 0.0)))
        dll_vec[idx] = d_sum / float(max(1, n_ev))
        hits_vec[idx] = 1000.0 * h_sum / float(max(1, n_ev))
        total_dll += d_sum
        total_ev += n_ev

        beta_z_std = fit2.coef[Xn_tr.shape[1] :]
        raw_beta = np.zeros(Zt.shape[1], dtype=np.float64)
        if std_z.keep_mask_ is not None and std_z.scale_ is not None:
            raw_beta[std_z.keep_mask_] = beta_z_std / std_z.scale_[std_z.keep_mask_]
        if Zt.shape[1] == 1:
            or_vec[idx] = float(
                np.exp(float(raw_beta[0]) * within_set_sd(tr_ds, Zt[tr_rows, 0], family=family))
            )
        else:
            or_vec[idx] = float(np.exp(within_set_sd(tr_ds, Zt[tr_rows] @ raw_beta, family=family)))

    inf_plant_mask = (ev_vec > 0) & (inf_sets_vec > 0)
    n_plants_total = int(len(folds))
    n_plants_inf = int(np.sum(inf_plant_mask))
    n_plants_empty = int(n_plants_total - n_plants_inf)
    n_plants_eff = compute_kish_effective_count(ev_vec[inf_plant_mask].astype(np.float64))
    imbalance_warn = _build_plant_imbalance_warning(n_plants_inf, n_plants_eff)

    if n_plants_inf > 0:
        dll_active = dll_vec[inf_plant_mask]
        frac_pos = float(np.mean(dll_active > 0.0))
        min_dll = float(np.min(dll_active))
        med_dll = float(np.median(dll_active))
        max_dll = float(np.max(dll_active))
    else:
        frac_pos = float("nan")
        min_dll = float("nan")
        med_dll = float("nan")
        max_dll = float("nan")

    return LeaveOnePlantOutResult(
        plant_labels=tuple(labels),
        per_plant_delta_ll_per_event=dll_vec,
        per_plant_extra_expected_hits_per_1000=hits_vec,
        per_plant_or_per_within_set_sd=or_vec,
        per_plant_events=ev_vec,
        pooled_delta_ll_per_event=float(total_dll / float(max(1, total_ev))),
        fraction_plants_positive=frac_pos,
        min_plant_delta_ll_per_event=min_dll,
        median_plant_delta_ll_per_event=med_dll,
        max_plant_delta_ll_per_event=max_dll,
        per_plant_informative=inf_plant_mask,
        n_plants_total=n_plants_total,
        n_plants_informative=n_plants_inf,
        n_plants_empty=n_plants_empty,
        n_plants_eff=n_plants_eff,
        plant_imbalance_warning=imbalance_warn,
    )


# ---------------------------------------------------------------------------
# 3. Two-Way Clustering, Independent Resampling & Joint Confidence Regions
# ---------------------------------------------------------------------------


def compute_kish_effective_count(weights: Sequence[float] | np.ndarray) -> float:
    """Compute Kish effective group count `(sum w_g)^2 / sum(w_g^2)` over positive weights."""
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1:
        raise ValueError("weights must be a 1-D array")
    if not np.all(np.isfinite(w)) or np.any(w < 0.0):
        raise ValueError("weights must be finite and non-negative")
    pos = w[w > 0.0]
    if pos.size == 0:
        return 0.0
    tot = float(np.sum(pos))
    sum_sq = float(np.sum(pos * pos))
    return float((tot * tot) / sum_sq) if sum_sq > 0.0 else 0.0


def _build_plant_imbalance_warning(
    n_plants: int,
    n_plants_eff: float,
    *,
    min_eff_groups: float = 15.0,
    min_eff_ratio: float = 0.5,
) -> Optional[str]:
    """Emit an explicit warning string when Kish effective plant count is dangerously low."""
    if n_plants <= 0:
        return None
    if (n_plants_eff < min_eff_groups) or (n_plants_eff < min_eff_ratio * float(n_plants)):
        ratio = float(n_plants_eff) / float(n_plants)
        return (
            f"Plant-size imbalance warning: Kish effective plant count n_plants_eff="
            f"{n_plants_eff:.2f} out of n_plants={n_plants} informative plants "
            f"(ratio={ratio:.3f}; warning threshold n_plants_eff < {min_eff_groups:.1f} "
            f"or < {min_eff_ratio:.2f} * n_plants)."
        )
    return None


class GroupCountPolicyResult(tuple):
    """2-tuple `(n_plants, warning)` also exposing Kish effective plant count & imbalance details.

    Fully backward-compatible with `n_groups, warning = enforce_group_count_policy(...)`.
    """

    n_plants: int
    n_plants_eff: float
    warning: Optional[str]
    panel_restricted_warning: Optional[str]
    plant_imbalance_warning: Optional[str]

    def __new__(
        cls,
        n_plants: int,
        warning: Optional[str],
        *,
        n_plants_eff: float,
        panel_restricted_warning: Optional[str],
        plant_imbalance_warning: Optional[str],
    ) -> "GroupCountPolicyResult":
        obj = super().__new__(cls, (int(n_plants), warning))
        obj.n_plants = int(n_plants)
        obj.n_plants_eff = float(n_plants_eff)
        obj.warning = warning
        obj.panel_restricted_warning = panel_restricted_warning
        obj.plant_imbalance_warning = plant_imbalance_warning
        return obj


def enforce_group_count_policy(
    plant_ids: Sequence[Any],
    *,
    mode: str = "population",
    min_groups: int = 20,
    informative_mask: Optional[np.ndarray] = None,
    weights: Optional[Sequence[float] | np.ndarray] = None,
) -> GroupCountPolicyResult:
    """Enforce hard `< 20` informative-group guard & report Kish effective plant count.

    When `informative_mask` and/or `weights` (informative events per risk set) are
    supplied, uninformative rows (`informative_mask == False` or `weights == 0`) are
    filtered out BEFORE counting distinct groups and computing
    `n_plants_eff = (sum w_g)^2 / sum(w_g^2)`. Raises `ValueError` if `G < min_groups`
    and `mode != "panel_restricted"`. Emits an explicit imbalance warning whenever
    `n_plants_eff < 15.0` or `n_plants_eff < 0.5 * n_plants`.
    """
    if mode not in ("population", "panel_restricted"):
        raise ValueError(
            f"Unsupported clustering mode {mode!r}; expected 'population' or 'panel_restricted'"
        )
    p_list = list(plant_ids)
    n_total = len(p_list)
    if n_total == 0:
        raise ValueError("plant_ids must be a non-empty 1-D sequence")

    if weights is not None:
        w_arr = np.asarray(weights, dtype=np.float64)
        if w_arr.ndim != 1 or w_arr.shape[0] != n_total or not np.all(np.isfinite(w_arr)) or np.any(w_arr < 0.0):
            raise ValueError("weights must be finite non-negative 1-D matching plant_ids")
    else:
        w_arr = np.ones(n_total, dtype=np.float64)

    if informative_mask is not None:
        inf_m = np.asarray(informative_mask, dtype=bool)
        if inf_m.ndim != 1 or inf_m.shape[0] != n_total:
            raise ValueError("informative_mask must be 1-D bool matching plant_ids")
        keep_mask = inf_m & (w_arr > 0.0)
    else:
        keep_mask = w_arr > 0.0

    keep_idx = np.flatnonzero(keep_mask)
    if keep_idx.size == 0:
        raise ValueError("No informative observations remain after applying informative_mask/weights")

    plant_weights: dict[Any, float] = {}
    for i in keep_idx.tolist():
        g = p_list[i]
        plant_weights[g] = plant_weights.get(g, 0.0) + float(w_arr[i])

    n_groups = len(plant_weights)
    n_plants_eff = compute_kish_effective_count(list(plant_weights.values()))
    if n_groups < 2:
        raise ValueError(
            f"Group-clustered inference requires >= 2 informative groups even in panel_restricted mode; got {n_groups}"
        )

    panel_warn: Optional[str] = None
    if n_groups < min_groups:
        if mode != "panel_restricted":
            raise ValueError(
                f"Insufficient independent informative groups (G={n_groups} < {min_groups}) for "
                f"population-level group-clustered inference. Silent fallback to genomic "
                f"blocks is strictly forbidden (`core_method_synthesis.md` §3). Pass "
                f"mode='panel_restricted' explicitly to restrict inference to the measured panel."
            )
        rad_floor = 2.0 ** (-(n_groups - 1)) if n_groups <= 30 else 0.0
        panel_warn = (
            f"panel_restricted mode active with G={n_groups} (< {min_groups}) informative groups "
            f"(Kish n_plants_eff={n_plants_eff:.2f}); population-level extrapolation is unsupported "
            f"and Rademacher sign-flip p-value floor is 2^(-(G-1)) = {rad_floor:.6g}."
        )

    imbalance_warn = _build_plant_imbalance_warning(n_groups, n_plants_eff)
    if panel_warn is not None and imbalance_warn is not None:
        combined_warn: Optional[str] = f"{panel_warn} {imbalance_warn}"
    else:
        combined_warn = panel_warn if panel_warn is not None else imbalance_warn

    return GroupCountPolicyResult(
        n_groups,
        combined_warn,
        n_plants_eff=n_plants_eff,
        panel_restricted_warning=panel_warn,
        plant_imbalance_warning=imbalance_warn,
    )


@dataclass(frozen=True)
class TwoWaySandwichResult:
    """Cameron-Gelbach-Miller two-way sandwich with explicit raw eigenvalue diagnostics."""

    n_sets: int
    d: int
    n_plants: int
    n_blocks: int
    n_cells: int
    mode: str
    panel_restricted_warning: Optional[str]
    V_plant: np.ndarray  # shape (d, d)
    V_block: np.ndarray  # shape (d, d)
    V_cell: np.ndarray  # shape (d, d)
    V_2way_raw: np.ndarray  # exact V_plant + V_block - V_cell, NEVER silently clipped
    raw_eigenvalues: np.ndarray  # sorted ascending eigenvalues of V_2way_raw
    min_raw_eigenvalue: float
    has_negative_eigenvalues: bool
    has_unstable_eigenvalues: bool
    psd_clipped_diagnostic: bool
    V_2way_psd_diagnostic: np.ndarray  # clearly labeled separate diagnostic only
    V_additive_upper_bound: np.ndarray  # V_plant + V_block (guaranteed PSD)
    n_plants_eff: float
    plant_imbalance_warning: Optional[str]


def two_way_sandwich_covariance(
    per_set_values: np.ndarray,
    plant_ids: Sequence[Any],
    block_ids: Sequence[Any],
    *,
    informative_mask: Optional[np.ndarray] = None,
    mode: str = "population",
    min_groups: int = 20,
    center: bool = True,
    center_weights: Optional[np.ndarray] = None,
    event_weights: Optional[Sequence[float] | np.ndarray] = None,
    instability_rtol: float = 1e-10,
) -> TwoWaySandwichResult:
    """Compute two-way CGM sandwich `V_2way = V_plant + V_block - V_cell` on per-set vectors.

    When `informative_mask` and/or `event_weights` (or non-negative `center_weights`
    when `event_weights` is None) are supplied, uninformative and zero-weight rows
    (`informative_mask == False` or `ew_arr <= 0`) are filtered out consistently
    BEFORE counting `n_plants`, `n_blocks`, and `n_cells`, BEFORE computing the
    finite-sample factors `G/(G-1)`, `B/(B-1)`, `C/(C-1)`, and BEFORE building
    `P_mat`, `B_mat`, and `C_mat`. Reports raw eigenvalues of `V_2way_raw` honestly
    without silent PSD clipping (`core_method_synthesis.md` §3).

    Note: distinct `block_ids` (including paralogs linked only via CV `linkage_ids`) are
    treated as separate blocks unless the caller merges `block_ids` beforehand.
    """
    vals = np.asarray(per_set_values, dtype=np.float64)
    if vals.ndim == 1:
        vals = vals[:, None]
    if vals.ndim != 2 or vals.shape[0] == 0:
        raise ValueError("per_set_values must be non-empty 1-D or 2-D")
    if not np.all(np.isfinite(vals)):
        raise ValueError("per_set_values must contain only finite values")

    n_sets, d = vals.shape
    if len(plant_ids) != n_sets or len(block_ids) != n_sets:
        raise ValueError("plant_ids and block_ids must match len(per_set_values)")

    p_list = list(plant_ids)
    b_list = list(block_ids)
    cw_arr: Optional[np.ndarray] = None
    if center_weights is not None:
        cw_arr = np.asarray(center_weights, dtype=np.float64)
        if cw_arr.ndim != 1 or cw_arr.shape[0] != n_sets or not np.all(np.isfinite(cw_arr)):
            raise ValueError("center_weights must be finite 1-D matching per_set_values")

    ew_arr: Optional[np.ndarray] = None
    if event_weights is not None:
        ew_arr = np.asarray(event_weights, dtype=np.float64)
        if ew_arr.ndim != 1 or ew_arr.shape[0] != n_sets or not np.all(np.isfinite(ew_arr)) or np.any(ew_arr < 0.0):
            raise ValueError("event_weights must be finite non-negative 1-D matching per_set_values")
    elif cw_arr is not None and np.all(cw_arr >= 0.0):
        ew_arr = cw_arr

    keep_mask: Optional[np.ndarray] = None
    if informative_mask is not None:
        inf_m = np.asarray(informative_mask, dtype=bool)
        if inf_m.ndim != 1 or inf_m.shape[0] != n_sets:
            raise ValueError("informative_mask must be 1-D bool matching per_set_values")
        keep_mask = inf_m

    if ew_arr is not None:
        pos_w = ew_arr > 0.0
        keep_mask = pos_w if keep_mask is None else (keep_mask & pos_w)

    if keep_mask is not None:
        active_idx = np.flatnonzero(keep_mask)
        if active_idx.size == 0:
            raise ValueError("No informative observations remain after applying informative_mask/weights")
        if active_idx.size < n_sets:
            vals = vals[active_idx]
            p_list = [p_list[int(i)] for i in active_idx]
            b_list = [b_list[int(i)] for i in active_idx]
            if cw_arr is not None:
                cw_arr = cw_arr[active_idx]
            if ew_arr is not None:
                ew_arr = ew_arr[active_idx]
            n_sets = vals.shape[0]

    policy = enforce_group_count_policy(
        p_list, mode=mode, min_groups=min_groups, weights=ew_arr
    )
    n_plants = policy.n_plants
    warning = policy.panel_restricted_warning

    unique_blocks = set(b_list)
    n_blocks = len(unique_blocks)
    if n_blocks < 2:
        raise ValueError(f"Two-way clustering requires >= 2 informative genomic blocks, got {n_blocks}")

    if center:
        if cw_arr is None:
            cw = np.ones(n_sets, dtype=np.float64)
        else:
            cw = cw_arr
            if np.sum(cw) <= 0.0:
                raise ValueError("center_weights must have positive sum on informative observations")
        total_w = float(np.sum(cw))
        mean_per_w = np.sum(vals, axis=0) / total_w
        e = vals - cw[:, None] * mean_per_w[None, :]
    else:
        e = vals

    plant_sums: dict[Any, np.ndarray] = {}
    block_sums: dict[Any, np.ndarray] = {}
    cell_sums: dict[tuple[Any, Any], np.ndarray] = {}

    for s in range(n_sets):
        g = p_list[s]
        b = b_list[s]
        es = e[s]
        if g in plant_sums:
            plant_sums[g] += es
        else:
            plant_sums[g] = es.copy()
        if b in block_sums:
            block_sums[b] += es
        else:
            block_sums[b] = es.copy()
        key = (g, b)
        if key in cell_sums:
            cell_sums[key] += es
        else:
            cell_sums[key] = es.copy()

    n_cells = len(cell_sums)
    if n_cells < 2:
        raise ValueError(f"Two-way clustering requires >= 2 populated cells, got {n_cells}")

    P_mat = np.vstack(list(plant_sums.values()))  # (G, d)
    B_mat = np.vstack(list(block_sums.values()))  # (B, d)
    C_mat = np.vstack(list(cell_sums.values()))  # (C, d)

    v_plant = (float(n_plants) / float(n_plants - 1)) * (P_mat.T @ P_mat)
    v_block = (float(n_blocks) / float(n_blocks - 1)) * (B_mat.T @ B_mat)
    v_cell = (float(n_cells) / float(n_cells - 1)) * (C_mat.T @ C_mat)

    v_plant = 0.5 * (v_plant + v_plant.T)
    v_block = 0.5 * (v_block + v_block.T)
    v_cell = 0.5 * (v_cell + v_cell.T)

    v_raw = 0.5 * ((v_plant + v_block - v_cell) + (v_plant + v_block - v_cell).T)
    v_add = 0.5 * ((v_plant + v_block) + (v_plant + v_block).T)

    eigvals, eigvecs = np.linalg.eigh(v_raw)
    max_abs = float(np.max(np.abs(eigvals))) if eigvals.size else 0.0
    min_ev = float(eigvals[0]) if eigvals.size else 0.0
    has_neg = bool(np.any(eigvals < 0.0))
    has_unstable = bool(
        has_neg or (max_abs > 0.0 and np.any(eigvals <= instability_rtol * max_abs))
    )

    clipped = np.maximum(eigvals, 0.0)
    psd_clipped = bool(np.any(eigvals < 0.0))
    v_psd_diag = (eigvecs * clipped[None, :]) @ eigvecs.T
    v_psd_diag = 0.5 * (v_psd_diag + v_psd_diag.T)

    return TwoWaySandwichResult(
        n_sets=n_sets,
        d=d,
        n_plants=n_plants,
        n_blocks=n_blocks,
        n_cells=n_cells,
        mode=mode,
        panel_restricted_warning=warning,
        V_plant=v_plant,
        V_block=v_block,
        V_cell=v_cell,
        V_2way_raw=v_raw,
        raw_eigenvalues=eigvals,
        min_raw_eigenvalue=min_ev,
        has_negative_eigenvalues=has_neg,
        has_unstable_eigenvalues=has_unstable,
        psd_clipped_diagnostic=psd_clipped,
        V_2way_psd_diagnostic=v_psd_diag,
        V_additive_upper_bound=v_add,
        n_plants_eff=policy.n_plants_eff,
        plant_imbalance_warning=policy.plant_imbalance_warning,
    )


@dataclass(frozen=True)
class SignFlipTestResult:
    """Independent two-sided one-axis cluster sign-flip test (NEVER product wild weights `s_g * s_b`)."""

    axis_name: str
    n_clusters: int
    d: int
    exact_enumeration: bool
    n_flips: int
    p_value_floor: float
    obs_stat: float
    p_value: float
    studentized: bool
    two_sided: bool
    observed_sum: np.ndarray  # shape (d,) sum of per-set values across clusters
    observed_sign: Optional[int]  # +1, -1, or 0 for d == 1; None for d > 1


def _aggregate_by_cluster(
    values: np.ndarray, cluster_ids: Sequence[Any]
) -> tuple[list[Any], np.ndarray]:
    v = np.asarray(values, dtype=np.float64)
    if v.ndim == 1:
        v = v[:, None]
    sums: dict[Any, np.ndarray] = {}
    for i, cid in enumerate(cluster_ids):
        if cid in sums:
            sums[cid] += v[i]
        else:
            sums[cid] = v[i].copy()
    keys = sorted(sums.keys(), key=lambda x: str(x))
    mat = np.vstack([sums[k] for k in keys])
    return keys, mat


def independent_cluster_sign_flip_test(
    per_set_values: np.ndarray,
    cluster_ids: Sequence[Any],
    *,
    axis_name: str = "block",
    n_flips: int = 2000,
    seed: int = 42,
    exact_max_clusters: int = 12,
    studentized: bool = True,
) -> SignFlipTestResult:
    """Independent two-sided cluster sign-flip test on ONE exchangeability axis (blocks OR plants).

    Because the quadratic test statistic is invariant to a global sign flip, `p_value` is
    always **two-sided** (`two_sided=True`): both large positive and large negative gains
    produce small p-values. Always inspect `observed_sum` / `observed_sign` alongside `p_value`.

    Explicitly avoids product wild weights `s_g * s_b`, which annihilate both marginal
    cluster covariances (`core_method_synthesis.md` §3).
    """
    vals = np.asarray(per_set_values, dtype=np.float64)
    if vals.ndim == 1:
        vals = vals[:, None]
    if vals.ndim != 2 or vals.shape[0] == 0 or not np.all(np.isfinite(vals)):
        raise ValueError("per_set_values must be finite non-empty 1-D or 2-D")
    if len(cluster_ids) != vals.shape[0]:
        raise ValueError("cluster_ids length must match per_set_values")

    _, cl_mat = _aggregate_by_cluster(vals, cluster_ids)  # (C, d)
    n_cl, d = cl_mat.shape
    if n_cl < 2:
        raise ValueError(f"Sign-flip test requires >= 2 clusters, got {n_cl}")

    obs_sum = np.sum(cl_mat, axis=0)
    if d == 1:
        obs_sign: Optional[int] = 1 if obs_sum[0] > 0.0 else (-1 if obs_sum[0] < 0.0 else 0)
    else:
        obs_sign = None

    max_scale = float(np.max(np.abs(cl_mat)))
    if max_scale == 0.0:
        exact_flag = n_cl <= exact_max_clusters
        n_eff = (1 << (n_cl - 1)) if exact_flag else int(n_flips)
        floor_val = (1.0 / float(n_eff)) if exact_flag else (1.0 / float(n_flips + 1))
        return SignFlipTestResult(
            axis_name=axis_name,
            n_clusters=n_cl,
            d=d,
            exact_enumeration=exact_flag,
            n_flips=n_eff,
            p_value_floor=floor_val,
            obs_stat=0.0,
            p_value=1.0,
            studentized=studentized,
            two_sided=True,
            observed_sum=obs_sum,
            observed_sign=obs_sign,
        )

    # Scale-normalize cluster sums so tiny magnitudes (e.g. 1e-12) never trip absolute
    # variance thresholds; Studentized statistics are strictly scale-invariant.
    cl_norm = cl_mat / max_scale

    def _stat_from_signs(signs: np.ndarray) -> float:
        # signs shape (C,) in {-1, +1}
        u = signs[:, None] * cl_norm  # (C, d)
        total = np.sum(u, axis=0)
        if not studentized:
            return float(np.dot(total, total))
        mean_u = total / float(n_cl)
        centered = u - mean_u[None, :]
        cov = (float(n_cl) / float(n_cl - 1)) * (centered.T @ centered)
        if d == 1:
            v0 = float(cov[0, 0])
            if v0 <= 1e-24:
                return 0.0 if abs(float(total[0])) <= 1e-15 else float("inf")
            return float((total[0] * total[0]) / v0)
        eigvals, eigvecs = np.linalg.eigh(0.5 * (cov + cov.T))
        max_ev = float(np.max(eigvals))
        if max_ev <= 1e-24:
            return 0.0 if float(np.linalg.norm(total)) <= 1e-15 else float("inf")
        keep = eigvals > (1e-10 * max_ev)
        inv = np.where(keep, 1.0 / np.where(keep, eigvals, 1.0), 0.0)
        pinv = (eigvecs * inv[None, :]) @ eigvecs.T
        return max(0.0, float(total @ pinv @ total))

    def _is_ge(st: float, obs: float, tol: float) -> bool:
        if math.isinf(obs):
            return math.isinf(st) and (st > 0.0)
        if math.isinf(st):
            return st > 0.0
        return st >= obs - tol

    obs_stat_norm = _stat_from_signs(np.ones(n_cl, dtype=np.float64))
    obs_stat_out = (
        obs_stat_norm
        if (studentized or math.isinf(obs_stat_norm))
        else float(obs_stat_norm * (max_scale * max_scale))
    )
    tol_tie = 0.0 if math.isinf(obs_stat_norm) else (1e-13 * max(1.0, obs_stat_norm))

    if n_cl <= exact_max_clusters:
        # Exact deterministic enumeration of all 2^(C-1) equivalence classes (fix s_0 = +1)
        n_enum = 1 << (n_cl - 1)
        ge_count = 0
        for mask in range(n_enum):
            signs = np.ones(n_cl, dtype=np.float64)
            for bit in range(n_cl - 1):
                if (mask >> bit) & 1:
                    signs[bit + 1] = -1.0
            st = _stat_from_signs(signs)
            if _is_ge(st, obs_stat_norm, tol_tie):
                ge_count += 1
        p_floor = 1.0 / float(n_enum)
        p_val = max(p_floor, float(ge_count) / float(n_enum))
        return SignFlipTestResult(
            axis_name=axis_name,
            n_clusters=n_cl,
            d=d,
            exact_enumeration=True,
            n_flips=n_enum,
            p_value_floor=p_floor,
            obs_stat=obs_stat_out,
            p_value=p_val,
            studentized=studentized,
            two_sided=True,
            observed_sum=obs_sum,
            observed_sign=obs_sign,
        )

    rng = np.random.default_rng(seed)
    ge_count = 0
    for _ in range(n_flips):
        signs = rng.choice(np.array([-1.0, 1.0]), size=n_cl)
        st = _stat_from_signs(signs)
        if _is_ge(st, obs_stat_norm, tol_tie):
            ge_count += 1
    p_floor = 1.0 / float(n_flips + 1)
    p_val = max(p_floor, float(1 + ge_count) / float(n_flips + 1))
    return SignFlipTestResult(
        axis_name=axis_name,
        n_clusters=n_cl,
        d=d,
        exact_enumeration=False,
        n_flips=n_flips,
        p_value_floor=p_floor,
        obs_stat=obs_stat_out,
        p_value=p_val,
        studentized=studentized,
        two_sided=True,
        observed_sum=obs_sum,
        observed_sign=obs_sign,
    )


@dataclass(frozen=True)
class BlockBootstrapResult:
    """Independent genomic block bootstrap summary for a ratio statistic sum(num)/sum(denom)."""

    n_blocks: int
    n_boot: int
    estimate: float
    boot_se: float
    ci_two_sided: tuple[float, float]
    lower_bound_one_sided: float
    alpha: float
    boot_draws: np.ndarray


def independent_block_bootstrap(
    per_set_num: np.ndarray,
    per_set_denom: np.ndarray,
    block_ids: Sequence[Any],
    *,
    alpha: float = 0.05,
    n_boot: int = 2000,
    seed: int = 42,
) -> BlockBootstrapResult:
    """Independent multinomial block bootstrap over genomic blocks."""
    num = np.asarray(per_set_num, dtype=np.float64)
    den = np.asarray(per_set_denom, dtype=np.float64)
    if num.ndim != 1 or den.ndim != 1 or num.shape[0] != den.shape[0]:
        raise ValueError("per_set_num and per_set_denom must be 1-D arrays of equal length")
    if len(block_ids) != num.shape[0]:
        raise ValueError("block_ids length must match per_set_num")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must be in (0, 1)")

    stacked = np.column_stack([num, den])
    _, b_mat = _aggregate_by_cluster(stacked, block_ids)  # (B, 2)
    n_blocks = b_mat.shape[0]
    if n_blocks < 2:
        raise ValueError(f"Block bootstrap requires >= 2 blocks, got {n_blocks}")

    b_num = b_mat[:, 0]
    b_den = b_mat[:, 1]
    tot_den = float(np.sum(b_den))
    if tot_den <= 0.0:
        raise ValueError("Sum of denominators must be strictly positive")
    est = float(np.sum(b_num) / tot_den)

    rng = np.random.default_rng(seed)
    w_boot = rng.multinomial(n_blocks, np.full(n_blocks, 1.0 / float(n_blocks)), size=n_boot).astype(np.float64)
    num_draws = w_boot @ b_num
    den_draws = w_boot @ b_den
    valid = den_draws > 0.0
    if not np.all(valid):
        # Guard against rare zero-denominator resamples
        draws = np.where(valid, num_draws / np.where(valid, den_draws, 1.0), est)
    else:
        draws = num_draws / den_draws

    lo_2 = float(np.quantile(draws, alpha / 2.0))
    hi_2 = float(np.quantile(draws, 1.0 - alpha / 2.0))
    lo_1 = float(np.quantile(draws, alpha))
    se = float(np.std(draws, ddof=1))

    return BlockBootstrapResult(
        n_blocks=n_blocks,
        n_boot=n_boot,
        estimate=est,
        boot_se=se,
        ci_two_sided=(lo_2, hi_2),
        lower_bound_one_sided=lo_1,
        alpha=float(alpha),
        boot_draws=draws,
    )


@dataclass(frozen=True)
class JointSignedConfidenceRegion:
    """Joint signed confidence region returning `direction=None` whenever 0 is inside."""

    d: int
    alpha: float
    valid: bool
    contains_zero: bool
    direction: Optional[Any]  # None if 0 is inside; +1.0/-1.0 for 1-D; unit vector (2,) for 2-D
    direction_deg: Optional[float]  # None if 0 is inside or d != 2
    phase_ci_deg: Optional[tuple[float, float]]  # (-180, 180) if 0 inside for d==2
    arc_width_deg: Optional[float]  # 360.0 if 0 inside for d==2
    ci_1d: Optional[tuple[float, float]]
    t2_stat: float
    crit_sq: float
    warning: Optional[str]
    df: Optional[int] = None


def joint_signed_confidence_region(
    theta_hat: float | Sequence[float] | np.ndarray,
    cov_matrix: float | np.ndarray,
    *,
    alpha: float = 0.05,
    df: Optional[int] = None,
) -> JointSignedConfidenceRegion:
    """Construct exact joint signed confidence region for 1-D or 2-D signed estimates.

    Rules (`core_method_synthesis.md` §3):
    - If `cov_matrix` is non-PD (e.g., negative raw eigenvalue from `V_2way_raw`), refuses
      to fabricate a direction (`valid=False, contains_zero=True, direction=None`).
    - If the origin `0` lies inside the `(1 - alpha)` confidence region, returns
      `contains_zero=True` and `direction=None` (and full circle `(-180, 180)` in 2-D).
    - In 2-D when `0` is excluded, projects the Cholesky-whitened confidence ellipse
      onto `S^1` in exact closed form (`arc_width_deg in (0, 180)`).
    """
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must be in (0, 1)")

    th = np.atleast_1d(np.asarray(theta_hat, dtype=np.float64))
    if th.ndim != 1 or th.size == 0 or not np.all(np.isfinite(th)):
        raise ValueError("theta_hat must be a finite 1-D vector or scalar")
    d = int(th.size)

    cov = np.atleast_2d(np.asarray(cov_matrix, dtype=np.float64))
    if cov.shape != (d, d) or not np.all(np.isfinite(cov)):
        raise ValueError(f"cov_matrix must have shape ({d}, {d}) with finite entries")
    cov = 0.5 * (cov + cov.T)

    eigvals = np.linalg.eigvalsh(cov)
    if np.any(eigvals <= 0.0):
        return JointSignedConfidenceRegion(
            d=d,
            alpha=float(alpha),
            valid=False,
            contains_zero=True,
            direction=None,
            direction_deg=None,
            phase_ci_deg=(-180.0, 180.0) if d == 2 else None,
            arc_width_deg=360.0 if d == 2 else None,
            ci_1d=None,
            t2_stat=0.0,
            crit_sq=float("nan"),
            warning=(
                f"Covariance matrix is non-positive-definite (min eigenvalue = "
                f"{float(eigvals[0]):.4e}); direction cannot be signed."
            ),
            df=df,
        )

    if d == 1:
        se = float(np.sqrt(cov[0, 0]))
        crit = float(t_dist.ppf(1.0 - alpha / 2.0, df=df)) if (df is not None and df > 0) else float(norm.ppf(1.0 - alpha / 2.0))
        lo = float(th[0] - crit * se)
        hi = float(th[0] + crit * se)
        t2 = float((th[0] / se) ** 2)
        crit_sq = crit * crit
        contains_zero = (lo <= 0.0 <= hi) or (t2 <= crit_sq)
        direction = None if contains_zero else (1.0 if th[0] > 0.0 else -1.0)
        return JointSignedConfidenceRegion(
            d=1,
            alpha=float(alpha),
            valid=True,
            contains_zero=bool(contains_zero),
            direction=direction,
            direction_deg=None,
            phase_ci_deg=None,
            arc_width_deg=None,
            ci_1d=(lo, hi),
            t2_stat=t2,
            crit_sq=crit_sq,
            warning=None,
            df=df,
        )

    # Exact Hotelling critical squared radius for d >= 2
    if df is not None and df > d - 1:
        crit_sq = float(
            (float(d) * float(df) / float(df - d + 1))
            * f_dist.ppf(1.0 - alpha, d, df - d + 1)
        )
    else:
        crit_sq = float(chi2.ppf(1.0 - alpha, df=d))

    L = np.linalg.cholesky(cov)
    th_w = np.linalg.solve(L, th)
    t2 = float(np.dot(th_w, th_w))
    contains_zero = t2 <= crit_sq

    if d != 2:
        direction_vec = None if contains_zero else (th / float(np.linalg.norm(th)))
        return JointSignedConfidenceRegion(
            d=d,
            alpha=float(alpha),
            valid=True,
            contains_zero=bool(contains_zero),
            direction=direction_vec,
            direction_deg=None,
            phase_ci_deg=None,
            arc_width_deg=None,
            ci_1d=None,
            t2_stat=t2,
            crit_sq=crit_sq,
            warning=None,
            df=df,
        )

    if contains_zero:
        return JointSignedConfidenceRegion(
            d=2,
            alpha=float(alpha),
            valid=True,
            contains_zero=True,
            direction=None,
            direction_deg=None,
            phase_ci_deg=(-180.0, 180.0),
            arc_width_deg=360.0,
            ci_1d=None,
            t2_stat=t2,
            crit_sq=crit_sq,
            warning=None,
            df=df,
        )

    # Exact closed-form tangent rays from origin to whitened circle of radius sqrt(crit_sq)
    R = float(np.sqrt(t2))
    c_rad = float(np.sqrt(crit_sq))
    e1 = th_w / R
    e2 = np.array([-e1[1], e1[0]], dtype=np.float64)
    rad_diff = float(np.sqrt(max(0.0, t2 - crit_sq)))
    p_minus_w = ((t2 - crit_sq) / R) * e1 - (c_rad * rad_diff / R) * e2
    p_plus_w = ((t2 - crit_sq) / R) * e1 + (c_rad * rad_diff / R) * e2
    p_minus = L @ p_minus_w
    p_plus = L @ p_plus_w

    phi_lo = float(np.degrees(np.arctan2(p_minus[1], p_minus[0])))
    phi_hi = float(np.degrees(np.arctan2(p_plus[1], p_plus[0])))
    arc_width = float((phi_hi - phi_lo) % 360.0)
    dir_deg = float(np.degrees(np.arctan2(th[1], th[0])))
    dir_vec = th / float(np.linalg.norm(th))

    return JointSignedConfidenceRegion(
        d=2,
        alpha=float(alpha),
        valid=True,
        contains_zero=False,
        direction=dir_vec,
        direction_deg=dir_deg,
        phase_ci_deg=(phi_lo, phi_hi),
        arc_width_deg=arc_width,
        ci_1d=None,
        t2_stat=t2,
        crit_sq=crit_sq,
        warning=None,
        df=df,
    )


@dataclass(frozen=True)
class PairedOOFInferenceResult:
    """Two-way clustered & independent resampling inference on paired OOF Delta_LL per event."""

    delta_ll_per_event: float
    total_events: int
    sandwich: TwoWaySandwichResult
    se_2way_raw: Optional[float]  # None if V_2way_raw <= 0
    se_additive_upper: float
    signed_region_2way: JointSignedConfidenceRegion
    block_sign_flip: SignFlipTestResult
    plant_sign_flip: SignFlipTestResult
    block_bootstrap: BlockBootstrapResult
    df_eff: int
    n_plants: int
    n_plants_eff: float
    plant_imbalance_warning: Optional[str]
    direction_blocked_by_plant_flip: bool


def paired_oof_two_way_inference(
    delta_ll_per_set: np.ndarray,
    k_per_set: np.ndarray,
    plant_ids: Sequence[Any],
    block_ids: Sequence[Any],
    *,
    informative_mask: Optional[np.ndarray] = None,
    mode: str = "population",
    min_groups: int = 20,
    alpha: float = 0.05,
    n_resamples: int = 2000,
    seed: int = 42,
) -> PairedOOFInferenceResult:
    """Evaluate paired OOF `Delta_LL` per event with two-way CGM + independent resamples.

    Subsets ALL arrays (`delta_ll_per_set`, `k_per_set`, `plant_ids`, `block_ids`) to
    active informative sets `active = (k_per_set > 0) & informative_mask` upfront so
    group counts (`n_plants`, `n_plants_eff`, `n_blocks`, `n_cells`), `df_eff`,
    small-sample factors, sign-flips, and bootstraps reflect ONLY informative groups.

    In `mode="population"`, a non-None `signed_region_2way.direction` is NEVER assigned
    from the two-way CGM confidence region alone: BOTH the two-way CGM region excluding
    zero AND the independent plant sign-flip test (`plant_sign_flip.p_value <= alpha`
    with matching sign `plant_sign_flip.observed_sign == sign(delta_ll_per_event)`) must
    agree before assigning a signed direction (otherwise `direction=None` and
    `direction_blocked_by_plant_flip=True`), preserving nominal false-positive direction
    control even under severe plant-size imbalance (Steer 182).

    Pass `k_per_set=cv.k_informative_per_set` and/or `informative_mask=cv.informative_mask`
    so uninformative (`k==0` or `k==m`) sets are excluded cleanly. Note: distinct `block_ids`
    (including paralogs linked only via CV `linkage_ids`) count as separate blocks unless
    the caller merges `block_ids` beforehand.
    """
    d_arr = np.asarray(delta_ll_per_set, dtype=np.float64)
    k_arr = np.asarray(k_per_set, dtype=np.float64)
    if d_arr.ndim != 1 or k_arr.ndim != 1 or d_arr.shape[0] != k_arr.shape[0]:
        raise ValueError("delta_ll_per_set and k_per_set must be 1-D arrays of equal length")
    n_sets = d_arr.shape[0]
    if len(plant_ids) != n_sets or len(block_ids) != n_sets:
        raise ValueError("plant_ids and block_ids must match len(delta_ll_per_set)")
    if not np.all(np.isfinite(d_arr)) or not np.all(np.isfinite(k_arr)) or np.any(k_arr < 0.0):
        raise ValueError("delta_ll_per_set must be finite and k_per_set must be finite non-negative")

    if informative_mask is not None:
        inf_m = np.asarray(informative_mask, dtype=bool)
        if inf_m.ndim != 1 or inf_m.shape[0] != n_sets:
            raise ValueError("informative_mask must be 1-D bool matching delta_ll_per_set")
        active = (k_arr > 0.0) & inf_m
    else:
        active = k_arr > 0.0

    active_idx = np.flatnonzero(active)
    if active_idx.size == 0:
        raise ValueError("Total event count must be strictly positive")

    d_arr = d_arr[active_idx]
    k_arr = k_arr[active_idx]
    plant_ids = [plant_ids[int(i)] for i in active_idx]
    block_ids = [block_ids[int(i)] for i in active_idx]

    tot_k = float(np.sum(k_arr))
    if tot_k <= 0.0:
        raise ValueError("Total event count must be strictly positive")

    theta_hat = float(np.sum(d_arr) / tot_k)
    # Exact ratio-estimator linearization residual per active informative risk set (sums to 0)
    infl = (d_arr - theta_hat * k_arr) / tot_k

    sandwich = two_way_sandwich_covariance(
        infl,
        plant_ids,
        block_ids,
        mode=mode,
        min_groups=min_groups,
        center=False,
        event_weights=k_arr,
    )
    raw_var = float(sandwich.V_2way_raw[0, 0])
    se_raw = float(np.sqrt(raw_var)) if raw_var > 0.0 else None
    se_add = float(np.sqrt(max(0.0, float(sandwich.V_additive_upper_bound[0, 0]))))

    df_eff = max(1, min(sandwich.n_plants, sandwich.n_blocks) - 1)
    region = joint_signed_confidence_region(
        theta_hat,
        sandwich.V_2way_raw,
        alpha=alpha,
        df=df_eff,
    )

    blk_flip = independent_cluster_sign_flip_test(
        d_arr,
        block_ids,
        axis_name="block",
        n_flips=n_resamples,
        seed=seed,
        studentized=True,
    )
    plt_flip = independent_cluster_sign_flip_test(
        d_arr,
        plant_ids,
        axis_name="plant",
        n_flips=n_resamples,
        seed=seed + 101,
        studentized=True,
    )
    blk_boot = independent_block_bootstrap(
        d_arr,
        k_arr,
        block_ids,
        alpha=alpha,
        n_boot=n_resamples,
        seed=seed + 202,
    )

    direction_blocked = False
    if mode == "population" and region.valid and (not region.contains_zero) and (region.direction is not None):
        mean_sign = 1 if theta_hat > 0.0 else (-1 if theta_hat < 0.0 else 0)
        plant_flip_agrees = (
            (plt_flip.p_value <= float(alpha))
            and (plt_flip.observed_sign == mean_sign)
            and (mean_sign != 0)
        )
        if not plant_flip_agrees:
            direction_blocked = True
            block_msg = (
                f"Direction withheld in mode='population': two-way CGM region excluded 0, "
                f"but independent plant sign-flip test did not confirm sign={mean_sign} at "
                f"alpha={float(alpha):.4g} (p_plant_flip={plt_flip.p_value:.4g}, "
                f"plant_flip_sign={plt_flip.observed_sign}, n_plants_eff={sandwich.n_plants_eff:.2f})."
            )
            merged_warn = f"{region.warning} {block_msg}" if region.warning else block_msg
            region = JointSignedConfidenceRegion(
                d=region.d,
                alpha=region.alpha,
                valid=region.valid,
                contains_zero=region.contains_zero,
                direction=None,
                direction_deg=None,
                phase_ci_deg=region.phase_ci_deg,
                arc_width_deg=region.arc_width_deg,
                ci_1d=region.ci_1d,
                t2_stat=region.t2_stat,
                crit_sq=region.crit_sq,
                warning=merged_warn,
                df=region.df,
            )

    return PairedOOFInferenceResult(
        delta_ll_per_event=theta_hat,
        total_events=int(round(tot_k)),
        sandwich=sandwich,
        se_2way_raw=se_raw,
        se_additive_upper=se_add,
        signed_region_2way=region,
        block_sign_flip=blk_flip,
        plant_sign_flip=plt_flip,
        block_bootstrap=blk_boot,
        df_eff=df_eff,
        n_plants=sandwich.n_plants,
        n_plants_eff=sandwich.n_plants_eff,
        plant_imbalance_warning=sandwich.plant_imbalance_warning,
        direction_blocked_by_plant_flip=direction_blocked,
    )


# ---------------------------------------------------------------------------
# 4. Honest Simultaneous Specificity Lower Bound
# ---------------------------------------------------------------------------


def _one_axis_simultaneous_bootstrap(
    tgt: np.ndarray,
    rival_mat: np.ndarray,
    k_arr: np.ndarray,
    cluster_ids: Sequence[Any],
    *,
    axis_name: str,
    alpha: float,
    n_boot: int,
    seed: int,
) -> tuple[
    int,
    float,
    np.ndarray,
    np.ndarray,
    int,
    float,
    float,
    tuple[float, float],
    tuple[float, float],
    float,
    np.ndarray,
]:
    """Run shared-resample simultaneous specificity bootstrap along one cluster axis."""
    n_rivals = rival_mat.shape[1]
    stacked = np.column_stack([tgt, rival_mat, k_arr])  # (n_sets, 1 + n_rivals + 1)
    _, c_mat = _aggregate_by_cluster(stacked, cluster_ids)  # (C, 2 + n_rivals)
    n_clusters = c_mat.shape[0]
    if n_clusters < 2:
        raise ValueError(
            f"Simultaneous specificity test requires >= 2 informative {axis_name} clusters, got {n_clusters}"
        )

    c_tgt = c_mat[:, 0]
    c_riv = c_mat[:, 1 : 1 + n_rivals]
    c_k = c_mat[:, -1]
    tot_k = float(np.sum(c_k))
    if tot_k <= 0.0:
        raise ValueError("Total event count must be strictly positive")

    tgt_obs = float(np.sum(c_tgt) / tot_k)
    riv_obs = np.sum(c_riv, axis=0) / tot_k  # (n_rivals,)
    delta_obs = tgt_obs - riv_obs  # (n_rivals,)
    best_riv_idx = int(np.argmax(riv_obs))
    obs_margin = float(tgt_obs - riv_obs[best_riv_idx])

    rng = np.random.default_rng(seed)
    w_boot = rng.multinomial(
        n_clusters, np.full(n_clusters, 1.0 / float(n_clusters)), size=n_boot
    ).astype(np.float64)  # (R, C)

    den_boot = w_boot @ c_k  # (R,)
    safe_den = np.where(den_boot > 0.0, den_boot, 1.0)
    tgt_boot = np.where(den_boot > 0.0, (w_boot @ c_tgt) / safe_den, tgt_obs)  # (R,)
    riv_boot = np.where(
        den_boot[:, None] > 0.0,
        (w_boot @ c_riv) / safe_den[:, None],
        riv_obs[None, :],
    )  # (R, n_rivals)

    # Re-select the strongest rival inside EVERY resample r = 1..R!
    win_idx_boot = np.argmax(riv_boot, axis=1)  # (R,)
    max_riv_boot = riv_boot[np.arange(n_boot), win_idx_boot]  # (R,)
    margin_boot = tgt_boot - max_riv_boot  # (R,)

    lo_pct = float(np.quantile(margin_boot, alpha))
    ci_margin = (
        float(np.quantile(margin_boot, alpha / 2.0)),
        float(np.quantile(margin_boot, 1.0 - alpha / 2.0)),
    )
    ci_tgt = (
        float(np.quantile(tgt_boot, alpha / 2.0)),
        float(np.quantile(tgt_boot, 1.0 - alpha / 2.0)),
    )

    # Studentized simultaneous lower bound across all off-band rivals
    delta_boot = tgt_boot[:, None] - riv_boot  # (R, n_rivals)
    se_delta = np.std(delta_boot, axis=0, ddof=1)  # (n_rivals,)
    positive_se = se_delta > 1e-15
    if np.any(positive_se):
        # Pivotal max standardized deviation: max_f (delta_boot - delta_obs) / se_f
        z_mat = (delta_boot[:, positive_se] - delta_obs[None, positive_se]) / se_delta[None, positive_se]
        t_max_boot = np.max(z_mat, axis=1)
        q_stud = float(np.quantile(t_max_boot, 1.0 - alpha))
        lb_per_rival = np.where(
            positive_se,
            delta_obs - q_stud * se_delta,
            delta_obs,
        )
        lo_stud = float(np.min(lb_per_rival))
    else:
        lo_stud = float(np.min(delta_obs))

    return (
        n_clusters,
        tgt_obs,
        riv_obs,
        delta_obs,
        best_riv_idx,
        obs_margin,
        lo_pct,
        ci_margin,
        ci_tgt,
        lo_stud,
        win_idx_boot,
    )


def _two_way_cgm_specificity_bounds(
    tgt: np.ndarray,
    rival_mat: np.ndarray,
    k_arr: np.ndarray,
    plant_ids: Sequence[Any],
    block_ids: Sequence[Any],
    tgt_obs: float,
    delta_obs: np.ndarray,
    *,
    alpha: float,
) -> tuple[float, tuple[float, float]]:
    """Compute exact two-way CGM t-bounds on target gain (2-sided) and all rival margins (1-sided)."""
    tot_k = float(np.sum(k_arr))
    n_rivals = rival_mat.shape[1]
    infl_tgt = (tgt - tgt_obs * k_arr) / tot_k
    infl_deltas = ((tgt[:, None] - rival_mat) - k_arr[:, None] * delta_obs[None, :]) / tot_k
    e_mat = np.column_stack([infl_tgt, infl_deltas])  # (n_active, 1 + n_rivals)

    _, p_mat = _aggregate_by_cluster(e_mat, plant_ids)
    _, b_mat = _aggregate_by_cluster(e_mat, block_ids)
    cell_keys = list(zip(plant_ids, block_ids))
    _, c_mat = _aggregate_by_cluster(e_mat, cell_keys)

    n_p = p_mat.shape[0]
    n_b = b_mat.shape[0]
    n_c = c_mat.shape[0]
    if n_p < 2 or n_b < 2 or n_c < 2:
        raise ValueError(
            f"Two-way CGM specificity bound requires >= 2 plants/blocks/cells, got ({n_p}, {n_b}, {n_c})"
        )

    v_p = (float(n_p) / float(n_p - 1)) * np.sum(p_mat * p_mat, axis=0)
    v_b = (float(n_b) / float(n_b - 1)) * np.sum(b_mat * b_mat, axis=0)
    v_c = (float(n_c) / float(n_c - 1)) * np.sum(c_mat * c_mat, axis=0)
    v_2way = v_p + v_b - v_c

    df_eff = max(1, min(n_p, n_b) - 1)
    t_crit_1s = float(t_dist.ppf(1.0 - alpha, df=df_eff))
    t_crit_2s = float(t_dist.ppf(1.0 - alpha / 2.0, df=df_eff))

    # Target gain two-sided CGM CI
    v_t = float(v_2way[0])
    if v_t > 0.0:
        se_t = float(np.sqrt(v_t))
        ci_tgt_cgm = (tgt_obs - t_crit_2s * se_t, tgt_obs + t_crit_2s * se_t)
    elif float(v_p[0]) == 0.0 and float(v_b[0]) == 0.0 and float(v_c[0]) == 0.0:
        ci_tgt_cgm = (tgt_obs, tgt_obs)
    else:
        ci_tgt_cgm = (float("-inf"), float("inf"))

    # One-sided CGM lower bound across every off-band rival margin
    lb_rivals = np.empty(n_rivals, dtype=np.float64)
    for j in range(n_rivals):
        v_j = float(v_2way[1 + j])
        if v_j > 0.0:
            lb_rivals[j] = float(delta_obs[j]) - t_crit_1s * float(np.sqrt(v_j))
        elif float(v_p[1 + j]) == 0.0 and float(v_b[1 + j]) == 0.0 and float(v_c[1 + j]) == 0.0:
            lb_rivals[j] = float(delta_obs[j])
        else:
            lb_rivals[j] = float("-inf")

    return float(np.min(lb_rivals)), ci_tgt_cgm


@dataclass(frozen=True)
class SimultaneousSpecificityResult:
    """Simultaneous specificity lower bound re-selecting the strongest rival in EVERY resample."""

    target_gain_obs: float
    target_gain_ci_two_sided: tuple[float, float]
    n_rivals: int
    n_blocks: int
    n_boot: int
    alpha: float
    strongest_rival_obs: Any
    strongest_rival_gain_obs: float
    observed_margin: float  # gain(target) - max_{f in rivals} gain(f)
    lower_bound_percentile: float  # effective LB (min of block & plant in population mode)
    ci_margin_two_sided: tuple[float, float]
    lower_bound_studentized: float  # effective LB (min of block, plant & CGM in population mode)
    per_rival_gain_obs: dict[Any, float]
    per_rival_delta_obs: dict[Any, float]
    rival_win_fractions: dict[Any, float]  # fraction of block resamples each rival was max
    passes_specificity: bool
    verdict: str  # population: specific/period_unresolved/no_target_gain; panel_restricted: panel_*
    panel_restricted_warning: Optional[str]
    inference_scope: str  # "population" or "panel_restricted"
    n_plants: Optional[int]
    lower_bound_percentile_block: float
    lower_bound_studentized_block: float
    lower_bound_percentile_plant: Optional[float]
    lower_bound_studentized_plant: Optional[float]
    lower_bound_cgm_margin: Optional[float]
    lower_bound_cgm_target_two_sided: Optional[float]
    n_plants_eff: Optional[float]
    plant_imbalance_warning: Optional[str]

    @property
    def is_specific(self) -> bool:
        return self.passes_specificity


def simultaneous_specificity_test(
    target_gain_per_set: np.ndarray,
    rival_gains_per_set: Mapping[Any, np.ndarray],
    k_per_set: np.ndarray,
    block_ids: Sequence[Any],
    *,
    informative_mask: Optional[np.ndarray] = None,
    plant_ids: Optional[Sequence[Any]] = None,
    mode: str = "population",
    min_groups: int = 20,
    alpha: float = 0.05,
    n_boot: int = 2000,
    seed: int = 42,
) -> SimultaneousSpecificityResult:
    """Compute honest simultaneous specificity bound:
        M = gain(1/10.3) - max_{f in offband_rivals} gain(f)
    re-selecting the strongest rival inside EVERY shared cluster-bootstrap resample
    (`core_method_synthesis.md` §2C.2).

    Scope & clustering policy:
    - All arrays are filtered to active informative sets `(k_per_set > 0) & informative_mask`
      upfront before counting informative blocks/plants or resampling.
    - `mode="population"` REQUIRES `plant_ids` (raises `ValueError` if missing or if `< min_groups`
      informative plants remain). It computes BOTH the genomic-block simultaneous bootstrap AND
      an independent plant-cluster simultaneous bootstrap (percentile + Studentized on informative
      plants) PLUS two-way CGM t-bounds on target gain and rival margins, requiring ALL bounds `> 0`
      for `passes_specificity=True` (`verdict="specific"`).
    - `mode="panel_restricted"` restricts inference to genomic-block variability within the measured
      panel (`inference_scope="panel_restricted"`, distinct verdicts `"panel_specific"`,
      `"panel_period_unresolved"`, `"panel_no_target_gain"`). Note: distinct `block_ids` count as
      separate blocks unless the caller merges linked paralogs beforehand.
    """
    if mode not in ("population", "panel_restricted"):
        raise ValueError(
            f"Unsupported clustering mode {mode!r}; expected 'population' or 'panel_restricted'"
        )
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must be in (0, 1)")
    if len(rival_gains_per_set) == 0:
        raise ValueError("rival_gains_per_set must contain at least one off-band rival")
    if mode == "population" and plant_ids is None:
        raise ValueError(
            "simultaneous_specificity_test in mode='population' requires plant_ids so "
            "plant-to-plant heterogeneity is modeled; pass plant_ids or explicitly select "
            "mode='panel_restricted' for measured-panel block inference only."
        )

    tgt = np.asarray(target_gain_per_set, dtype=np.float64)
    k_arr = np.asarray(k_per_set, dtype=np.float64)
    if tgt.ndim != 1 or k_arr.ndim != 1 or tgt.shape[0] != k_arr.shape[0]:
        raise ValueError("target_gain_per_set and k_per_set must be 1-D of equal length")
    n_sets = tgt.shape[0]
    if len(block_ids) != n_sets:
        raise ValueError("block_ids length must match target_gain_per_set")
    if plant_ids is not None and len(plant_ids) != n_sets:
        raise ValueError("plant_ids length must match target_gain_per_set")
    if not np.all(np.isfinite(tgt)) or not np.all(np.isfinite(k_arr)) or np.any(k_arr < 0.0):
        raise ValueError("target_gain_per_set must be finite and k_per_set must be finite non-negative")

    if informative_mask is not None:
        inf_m = np.asarray(informative_mask, dtype=bool)
        if inf_m.ndim != 1 or inf_m.shape[0] != n_sets:
            raise ValueError("informative_mask must be 1-D bool matching target_gain_per_set")
        active = (k_arr > 0.0) & inf_m
    else:
        active = k_arr > 0.0

    rival_keys = list(rival_gains_per_set.keys())
    n_rivals = len(rival_keys)
    rival_mat = np.empty((n_sets, n_rivals), dtype=np.float64)
    for j, rkey in enumerate(rival_keys):
        rv = np.asarray(rival_gains_per_set[rkey], dtype=np.float64)
        if rv.ndim != 1 or rv.shape[0] != n_sets or not np.all(np.isfinite(rv)):
            raise ValueError(f"Rival {rkey!r} gain vector must be finite 1-D of length {n_sets}")
        rival_mat[:, j] = rv

    active_idx = np.flatnonzero(active)
    if active_idx.size == 0:
        raise ValueError("Total event count must be strictly positive")

    # Subset ALL arrays to active informative sets upfront (Steer 146)
    tgt = tgt[active_idx]
    k_arr = k_arr[active_idx]
    rival_mat = rival_mat[active_idx]
    active_blocks = [block_ids[int(i)] for i in active_idx]
    active_plants: Optional[list[Any]] = (
        [plant_ids[int(i)] for i in active_idx] if plant_ids is not None else None
    )

    n_plants_val: Optional[int] = None
    n_plants_eff_val: Optional[float] = None
    panel_warning: Optional[str] = None
    plant_imbalance_warn: Optional[str] = None
    if active_plants is not None:
        policy = enforce_group_count_policy(
            active_plants, mode=mode, min_groups=min_groups, weights=k_arr
        )
        n_plants_val = policy.n_plants
        n_plants_eff_val = policy.n_plants_eff
        panel_warning = policy.panel_restricted_warning
        plant_imbalance_warn = policy.plant_imbalance_warning
    else:
        panel_warning = (
            "panel_restricted mode active without plant_ids; specificity inference is "
            "restricted to genomic-block variability within the measured panel only."
        )

    (
        n_blocks,
        tgt_obs,
        riv_obs,
        delta_obs,
        best_riv_idx,
        obs_margin,
        lo_pct_block,
        ci_margin_block,
        ci_tgt_block,
        lo_stud_block,
        win_idx_boot_block,
    ) = _one_axis_simultaneous_bootstrap(
        tgt,
        rival_mat,
        k_arr,
        active_blocks,
        axis_name="block",
        alpha=alpha,
        n_boot=n_boot,
        seed=seed,
    )

    win_counts = np.bincount(win_idx_boot_block, minlength=n_rivals)
    win_fracs = {
        rival_keys[j]: float(win_counts[j]) / float(n_boot)
        for j in range(n_rivals)
    }
    per_rival_gain = {rival_keys[j]: float(riv_obs[j]) for j in range(n_rivals)}
    per_rival_delta = {rival_keys[j]: float(delta_obs[j]) for j in range(n_rivals)}

    lo_pct_plant: Optional[float] = None
    lo_stud_plant: Optional[float] = None
    lo_cgm_margin: Optional[float] = None
    lo_cgm_tgt_2s: Optional[float] = None

    if mode == "population":
        if active_plants is None:
            raise ValueError("population mode requires active plant_ids")
        (
            _,
            _,
            _,
            _,
            _,
            _,
            lo_pct_p,
            ci_margin_p,
            ci_tgt_p,
            lo_stud_p,
            _,
        ) = _one_axis_simultaneous_bootstrap(
            tgt,
            rival_mat,
            k_arr,
            active_plants,
            axis_name="plant",
            alpha=alpha,
            n_boot=n_boot,
            seed=seed + 1009,
        )
        cgm_margin_lb, cgm_tgt_ci = _two_way_cgm_specificity_bounds(
            tgt,
            rival_mat,
            k_arr,
            active_plants,
            active_blocks,
            tgt_obs,
            delta_obs,
            alpha=alpha,
        )
        lo_pct_plant = lo_pct_p
        lo_stud_plant = lo_stud_p
        lo_cgm_margin = cgm_margin_lb
        lo_cgm_tgt_2s = float(cgm_tgt_ci[0])

        lo_pct = min(lo_pct_block, lo_pct_p)
        lo_stud = min(lo_stud_block, lo_stud_p, cgm_margin_lb)
        ci_margin = (
            min(ci_margin_block[0], ci_margin_p[0]),
            max(ci_margin_block[1], ci_margin_p[1]),
        )
        ci_tgt = (
            min(ci_tgt_block[0], ci_tgt_p[0], float(cgm_tgt_ci[0])),
            max(ci_tgt_block[1], ci_tgt_p[1], float(cgm_tgt_ci[1])),
        )
        passes_spec = (
            (lo_pct_block > 0.0)
            and (lo_stud_block > 0.0)
            and (ci_tgt_block[0] > 0.0)
            and (lo_pct_p > 0.0)
            and (lo_stud_p > 0.0)
            and (ci_tgt_p[0] > 0.0)
            and (cgm_margin_lb > 0.0)
            and (float(cgm_tgt_ci[0]) > 0.0)
        )
        if ci_tgt[0] <= 0.0:
            verdict = "no_target_gain"
        elif passes_spec:
            verdict = "specific"
        else:
            verdict = "period_unresolved"
    else:
        lo_pct = lo_pct_block
        lo_stud = lo_stud_block
        ci_margin = ci_margin_block
        ci_tgt = ci_tgt_block
        passes_spec = (lo_pct_block > 0.0) and (lo_stud_block > 0.0) and (ci_tgt_block[0] > 0.0)
        if ci_tgt[0] <= 0.0:
            verdict = "panel_no_target_gain"
        elif passes_spec:
            verdict = "panel_specific"
        else:
            verdict = "panel_period_unresolved"

    return SimultaneousSpecificityResult(
        target_gain_obs=tgt_obs,
        target_gain_ci_two_sided=ci_tgt,
        n_rivals=n_rivals,
        n_blocks=n_blocks,
        n_boot=n_boot,
        alpha=float(alpha),
        strongest_rival_obs=rival_keys[best_riv_idx],
        strongest_rival_gain_obs=float(riv_obs[best_riv_idx]),
        observed_margin=obs_margin,
        lower_bound_percentile=lo_pct,
        ci_margin_two_sided=ci_margin,
        lower_bound_studentized=lo_stud,
        per_rival_gain_obs=per_rival_gain,
        per_rival_delta_obs=per_rival_delta,
        rival_win_fractions=win_fracs,
        passes_specificity=bool(passes_spec),
        verdict=verdict,
        panel_restricted_warning=panel_warning,
        inference_scope=mode,
        n_plants=n_plants_val,
        lower_bound_percentile_block=lo_pct_block,
        lower_bound_studentized_block=lo_stud_block,
        lower_bound_percentile_plant=lo_pct_plant,
        lower_bound_studentized_plant=lo_stud_plant,
        lower_bound_cgm_margin=lo_cgm_margin,
        lower_bound_cgm_target_two_sided=lo_cgm_tgt_2s,
        n_plants_eff=n_plants_eff_val,
        plant_imbalance_warning=plant_imbalance_warn,
    )
