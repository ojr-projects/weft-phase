"""Comprehensive verification & parity tests for `choice_lab.likelihood` and `choice_lab.clustered_cv`.

Designed to execute cleanly under `OMP_NUM_THREADS=1 python3 -O -m unittest tests/test_choice_likelihood.py`
with strictly synthetic data (zero cohort reads, zero writes to frozen engine or splits).
"""

from __future__ import annotations

import inspect
import itertools
import math
import unittest

import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
from scipy.stats import f as f_dist, t as t_dist

from investigations.tree_of_life.choice_lab.clustered_cv import (
    CVFold,
    InFoldStandardizer,
    assign_buffered_block_folds,
    assign_leave_one_plant_out_folds,
    compute_kish_effective_count,
    compute_multisite_hit_counts,
    enforce_group_count_policy,
    independent_block_bootstrap,
    independent_cluster_sign_flip_test,
    joint_signed_confidence_region,
    paired_oof_two_way_inference,
    run_leave_one_plant_out_stability,
    run_three_model_cv,
    simultaneous_specificity_test,
    two_way_sandwich_covariance,
    validate_model3_design,
)
from investigations.tree_of_life.choice_lab.likelihood import (
    FitNullOnceScanner,
    benchmark_score_vs_refit,
    build_choice_dataset,
    conditional_bernoulli_state,
    conditional_multinomial_state,
    evaluate_dataset_likelihood,
    fit_conditional_choice,
    fit_effect_from_model,
    scan_interaction_with_per_freq_main_effect,
    within_set_sd,
)


def _exhaustive_conditional_bernoulli(
    eta: np.ndarray, y: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray]:
    """Brute-force O(comb(m, k)) reference oracle for small sets."""
    m = len(eta)
    k = int(np.sum(y))
    subsets = list(itertools.combinations(range(m), k))
    log_weights = np.array([float(np.sum(eta[list(s)])) for s in subsets], dtype=np.float64)
    log_z = float(logsumexp(log_weights))
    probs = np.exp(log_weights - log_z)

    obs_idx = tuple(int(i) for i in np.flatnonzero(y))
    obs_pos = subsets.index(obs_idx)
    loglik = float(log_weights[obs_pos] - log_z)

    # Indicator matrix of shape (n_subsets, m)
    ind = np.zeros((len(subsets), m), dtype=np.float64)
    for r, s in enumerate(subsets):
        ind[r, list(s)] = 1.0

    pi = probs @ ind
    centered = ind - pi[None, :]
    cov = (centered * probs[:, None]).T @ centered
    return loglik, pi, cov


def _sample_conditional_bernoulli_subset(
    rng: np.random.Generator, eta: np.ndarray, k: int
) -> np.ndarray:
    """Exact sequential sampler from P(S | k, eta) using exact marginal inclusion probabilities."""
    m = eta.shape[0]
    y = np.zeros(m, dtype=np.int64)
    if k == 0:
        return y
    if k == m:
        y[:] = 1
        return y

    remaining_k = k
    for j in range(m):
        rem_m = m - j
        if remaining_k == 0:
            break
        if remaining_k == rem_m:
            y[j:] = 1
            break
        # Compute exact marginal inclusion probability of item j among remaining items
        sub_eta = eta[j:]
        dummy_y = np.zeros(rem_m, dtype=np.int64)
        dummy_y[:remaining_k] = 1
        st = conditional_bernoulli_state(sub_eta, dummy_y)
        p_j = float(np.clip(st.pi[0], 0.0, 1.0))
        if rng.random() < p_j:
            y[j] = 1
            remaining_k -= 1
    return y


class TestConditionalBernoulliExactness(unittest.TestCase):
    """Verify exact DP parity (< 1e-12) against exhaustive comb(m, k) enumeration & softmax."""

    def test_exhaustive_parity_small_and_complement_sets(self) -> None:
        rng = np.random.default_rng(101)
        configs = [
            (4, 1),
            (5, 2),
            (7, 3),
            (10, 4),
            (12, 5),
            (14, 5),
            # Complement folding regimes (k > m / 2):
            (10, 7),
            (10, 8),
            (10, 9),
            (12, 8),
        ]
        for m, k in configs:
            eta = rng.normal(0.0, 1.6, size=m)
            y = np.zeros(m, dtype=np.int64)
            y[rng.choice(m, size=k, replace=False)] = 1
            Z = rng.normal(size=(m, 4))

            ll_ref, pi_ref, cov_ref = _exhaustive_conditional_bernoulli(eta, y)
            st = conditional_bernoulli_state(eta, y)

            self.assertTrue(st.informative)
            self.assertLess(abs(st.loglik - ll_ref), 1e-12, f"loglik mismatch for m={m}, k={k}")
            self.assertLess(float(np.max(np.abs(st.pi - pi_ref))), 1e-12, f"pi mismatch for m={m}, k={k}")

            wz_dp = st.w_matvec(Z)
            wz_ref = cov_ref @ Z
            self.assertLess(
                float(np.max(np.abs(wz_dp - wz_ref))),
                1e-11,
                f"W @ Z mismatch for m={m}, k={k}",
            )

            # Algebraic invariants: sum(pi) == k, W @ 1 == 0, diag(W) == pi(1-pi), symmetry, nonpositive off-diag
            self.assertLess(abs(float(np.sum(st.pi)) - float(k)), 1e-12)
            self.assertLess(float(np.max(np.abs(st.w_matvec(np.ones(m))))), 1e-12)
            W_cols = st.w_matvec(np.eye(m))
            self.assertLess(float(np.max(np.abs(W_cols - W_cols.T))), 1e-12)
            self.assertLess(float(np.max(np.abs(np.diag(W_cols) - st.pi * (1.0 - st.pi)))), 1e-12)
            off_diag = W_cols - np.diag(np.diag(W_cols))
            self.assertLessEqual(float(np.max(off_diag)), 1e-12)

    def test_k1_exact_softmax_and_multinomial_parity(self) -> None:
        rng = np.random.default_rng(202)
        m = 25
        eta = rng.normal(0.0, 2.5, size=m)
        y = np.zeros(m, dtype=np.int64)
        y[7] = 1
        Z = rng.normal(size=(m, 3))

        st_fast = conditional_bernoulli_state(eta, y, use_dp_for_k1=False)
        st_dp = conditional_bernoulli_state(eta, y, use_dp_for_k1=True)
        st_mn = conditional_multinomial_state(eta, y)

        p_ref = np.exp(eta - logsumexp(eta))
        ll_ref = float(eta[7] - logsumexp(eta))
        wz_ref = p_ref[:, None] * (Z - (p_ref @ Z)[None, :])

        for st in (st_fast, st_dp, st_mn):
            self.assertTrue(st.informative)
            self.assertLess(abs(st.loglik - ll_ref), 1e-13)
            self.assertLess(float(np.max(np.abs(st.pi - p_ref))), 1e-13)
            self.assertLess(float(np.max(np.abs(st.w_matvec(Z) - wz_ref))), 1e-13)

    def test_uninformative_sets_k0_and_km(self) -> None:
        eta = np.array([0.5, -1.2, 2.3, 0.1])
        Z = np.ones((4, 2))
        for y in (np.zeros(4, dtype=np.int64), np.ones(4, dtype=np.int64)):
            st = conditional_bernoulli_state(eta, y)
            self.assertFalse(st.informative)
            self.assertEqual(st.loglik, 0.0)
            self.assertEqual(float(np.max(np.abs(st.residual))), 0.0)
            self.assertEqual(float(np.max(np.abs(st.w_matvec(Z)))), 0.0)

    def test_shift_invariance_and_extreme_dynamic_range(self) -> None:
        rng = np.random.default_rng(303)
        eta = rng.normal(0.0, 1.5, size=18)
        y = np.zeros(18, dtype=np.int64)
        y[[1, 4, 9, 15]] = 1
        Z = rng.normal(size=(18, 2))

        st_base = conditional_bernoulli_state(eta, y)
        st_shift = conditional_bernoulli_state(eta + 1234.567, y)
        self.assertLess(abs(st_base.loglik - st_shift.loglik), 1e-11)
        self.assertLess(float(np.max(np.abs(st_base.pi - st_shift.pi))), 1e-12)
        self.assertLess(float(np.max(np.abs(st_base.w_matvec(Z) - st_shift.w_matvec(Z)))), 1e-11)

        # Extreme logits spanning [-300, +300] must remain finite without overflow/underflow
        eta_ext = np.linspace(-300.0, 300.0, 15)
        y_ext = np.zeros(15, dtype=np.int64)
        y_ext[[12, 13, 14]] = 1
        st_ext = conditional_bernoulli_state(eta_ext, y_ext)
        self.assertTrue(np.isfinite(st_ext.loglik))
        self.assertTrue(np.all(np.isfinite(st_ext.pi)))
        self.assertTrue(np.all((st_ext.pi >= -1e-15) & (st_ext.pi <= 1.0 + 1e-15)))
        self.assertTrue(np.all(np.isfinite(st_ext.w_matvec(np.ones(15)))))

    def test_large_set_matrix_free_operator(self) -> None:
        rng = np.random.default_rng(404)
        m, k = 500, 5
        eta = rng.normal(0.0, 0.8, size=m)
        y = np.zeros(m, dtype=np.int64)
        y[[10, 120, 250, 380, 490]] = 1
        Z = rng.normal(size=(m, 3))

        st = conditional_bernoulli_state(eta, y)
        wz = st.w_matvec(Z)
        self.assertEqual(wz.shape, (m, 3))
        self.assertLess(abs(float(np.sum(st.pi)) - float(k)), 1e-11)
        # Finite-difference check on directional derivative of pi along Z[:, 0]
        eps = 1e-6
        st_p = conditional_bernoulli_state(eta + eps * Z[:, 0], y)
        st_m = conditional_bernoulli_state(eta - eps * Z[:, 0], y)
        fd = (st_p.pi - st_m.pi) / (2.0 * eps)
        self.assertLess(float(np.max(np.abs(wz[:, 0] - fd))), 1e-8)

    def test_multinomial_repeated_counts_and_bernoulli_divergence_at_k_gt_1(self) -> None:
        eta = np.array([1.2, 0.4, -0.3, -0.9, 0.0])
        y_counts = np.array([2, 0, 1, 0, 0])
        with self.assertRaises(ValueError):
            conditional_bernoulli_state(eta, y_counts)
        st_mn = conditional_multinomial_state(eta, y_counts)
        self.assertTrue(st_mn.informative)
        self.assertLess(abs(float(np.sum(st_mn.pi)) - 3.0), 1e-13)

        # Binary k=2: without-replacement Bernoulli differs from with-replacement Multinomial
        y_bin = np.array([1, 1, 0, 0, 0])
        st_b = conditional_bernoulli_state(eta, y_bin)
        st_m = conditional_multinomial_state(eta, y_bin)
        self.assertGreater(abs(st_b.loglik - st_m.loglik), 1e-2)
        self.assertGreater(float(np.max(np.abs(st_b.pi - st_m.pi))), 1e-2)


class TestPenalizedMLEAndFitNullOnceScanner(unittest.TestCase):
    """Verify Newton/L-BFGS parity, W-orthogonalization, and Astra's scanner safeguards."""

    def _make_synthetic_dataset(
        self,
        seed: int = 505,
        n_sets: int = 90,
        beta_x: tuple[float, float] = (0.7, -0.5),
        beta_z: float = 0.0,
        z_corr_x: float = 0.45,
        family: str = "bernoulli",
    ):
        rng = np.random.default_rng(seed)
        sizes = rng.integers(8, 16, size=n_sets)
        n_cand = int(np.sum(sizes))
        X = rng.normal(size=(n_cand, 2))
        Z = z_corr_x * X[:, :1] + np.sqrt(1.0 - z_corr_x**2) * rng.normal(size=(n_cand, 1))
        eta_true = X @ np.array(beta_x) + beta_z * Z[:, 0]

        y = np.zeros(n_cand, dtype=np.int64)
        off = 0
        for s_i, m in enumerate(sizes):
            sl = slice(off, off + m)
            k = 1 if (s_i % 3 != 0) else 2
            if family == "bernoulli":
                y[sl] = _sample_conditional_bernoulli_subset(rng, eta_true[sl], k)
            else:
                p = np.exp(eta_true[sl] - logsumexp(eta_true[sl]))
                y[sl] = rng.multinomial(k, p)
            off += m
        ds = build_choice_dataset(y, sizes)
        return ds, X, Z

    def test_newton_vs_lbfgs_and_finite_diff_gradient_hessian(self) -> None:
        for fam in ("bernoulli", "multinomial"):
            ds, X, _ = self._make_synthetic_dataset(seed=601, n_sets=50, family=fam)
            fit_n = fit_conditional_choice(ds, X, family=fam, l2_penalty=0.5, method="newton")
            fit_l = fit_conditional_choice(ds, X, family=fam, l2_penalty=0.5, method="lbfgs")

            self.assertTrue(fit_n.converged)
            self.assertTrue(fit_l.converged)
            self.assertLess(fit_n.grad_norm, 1e-9)
            self.assertLess(float(np.max(np.abs(fit_n.coef - fit_l.coef))), 1e-7)
            self.assertLess(abs(fit_n.penalized_loglik - fit_l.penalized_loglik), 1e-9)

            # Check gradient vs finite difference of loglik AND Hessian vs finite difference of gradient
            b0 = fit_n.coef
            eps_g = 1e-5
            eps_h = 1e-6

            def _exact_grad(b_vec: np.ndarray) -> np.ndarray:
                _, _, _, st_list = evaluate_dataset_likelihood(ds, X @ b_vec, family=fam)
                g = np.zeros_like(b_vec)
                for s_i, st_i in enumerate(st_list):
                    if st_i.informative:
                        g += X[ds.set_slice(s_i)].T @ st_i.residual
                return g

            g_exact = _exact_grad(b0)
            g_fd = np.zeros_like(b0)
            H_fd = np.zeros((2, 2))
            for i in range(2):
                ei_g = np.zeros(2)
                ei_g[i] = eps_g
                ll_p = evaluate_dataset_likelihood(ds, X @ (b0 + ei_g), family=fam)[0]
                ll_m = evaluate_dataset_likelihood(ds, X @ (b0 - ei_g), family=fam)[0]
                g_fd[i] = (ll_p - ll_m) / (2.0 * eps_g)
                ei_h = np.zeros(2)
                ei_h[i] = eps_h
                H_fd[:, i] = -(_exact_grad(b0 + ei_h) - _exact_grad(b0 - ei_h)) / (2.0 * eps_h)

            self.assertLess(float(np.max(np.abs(g_exact - g_fd))), 1e-7)
            self.assertLess(float(np.max(np.abs(fit_n.info_matrix - H_fd))), 1e-8)

    def test_rank_deficient_and_constant_within_set_columns(self) -> None:
        ds, X, _ = self._make_synthetic_dataset(seed=602, n_sets=40)
        # Add a column that is constant within every set AND a duplicate collinear column
        const_col = np.zeros(ds.n_candidates)
        for s in range(ds.n_sets):
            const_col[ds.set_slice(s)] = float(s + 1)
        X_bad = np.column_stack([X, const_col, 2.0 * X[:, 0] - X[:, 1]])
        fit = fit_conditional_choice(ds, X_bad, family="bernoulli", l2_penalty=0.0)
        self.assertTrue(fit.converged)
        self.assertEqual(fit.rank, 2)

        scanner = FitNullOnceScanner(fit)
        self.assertEqual(scanner.nuisance_rank, 2)
        rng = np.random.default_rng(603)
        Z2 = rng.normal(size=(ds.n_candidates, 2))
        res = scanner.scan_frequency(1.0 / 10.3, Z2)
        self.assertLess(res.max_orthogonality_residual, 1e-11)

    def test_w_orthogonalization_retained_info_and_safeguards(self) -> None:
        ds, X, Z1 = self._make_synthetic_dataset(seed=701, n_sets=80, beta_z=0.0, z_corr_x=0.6)
        null_fit = fit_conditional_choice(ds, X, family="bernoulli", l2_penalty=0.0)
        scanner = FitNullOnceScanner(null_fit)

        # 2-df feature where dim 0 is nearly collinear with X[:, 0] (poorly retained!)
        # and dim 1 is orthogonal to X -> least_retained_info_fraction must expose dim 0!
        rng = np.random.default_rng(702)
        z_bad_dir = X[:, 0] + 0.05 * rng.normal(size=ds.n_candidates)
        z_good_dir = rng.normal(size=ds.n_candidates)
        Z2 = np.column_stack([z_bad_dir, z_good_dir])
        res2 = scanner.scan_frequency(1.0 / 10.3, Z2)
        self.assertLess(res2.max_orthogonality_residual, 1e-11)
        self.assertLess(res2.least_retained_info_fraction, 0.05)

        # Safeguard 1: changing support_mask, weights, or offsets must raise ValueError
        bad_mask = ds.support_mask.copy()
        bad_mask[0] = False
        with self.assertRaises(ValueError):
            scanner.scan_frequency(1.0 / 10.3, Z1, support_mask=bad_mask)
        bad_weights = ds.weights.copy()
        bad_weights[0] = 2.0
        with self.assertRaises(ValueError):
            scanner.scan_frequency(1.0 / 10.3, Z1, weights=bad_weights)
        bad_offsets = ds.offsets.copy()
        bad_offsets[0] = 0.5
        with self.assertRaises(ValueError):
            scanner.scan_frequency(1.0 / 10.3, Z1, offsets=bad_offsets)

        # Safeguard 2: interaction scanning via fixed single null must raise ValueError
        with self.assertRaises(ValueError):
            scanner.scan_frequency(1.0 / 10.3, Z1, term_type="interaction")

        # Dedicated per-frequency main-effect refit interaction scanner succeeds cleanly
        tissue_flag = np.zeros(ds.n_candidates)
        for s in range(ds.n_sets):
            if s % 2 == 0:
                tissue_flag[ds.set_slice(s)] = 1.0
        Z_int = Z1 * tissue_flag[:, None]
        int_res, int_null = scan_interaction_with_per_freq_main_effect(
            ds, X, 1.0 / 10.3, Z1, Z_int
        )
        self.assertEqual(int_res.term_type, "interaction")
        self.assertTrue(int_null.converged)
        self.assertLess(int_res.max_orthogonality_residual, 1e-11)

        # Safeguard 4: FrequencyScoreResult must NOT fabricate effect_size or delta_ll
        self.assertFalse(hasattr(res2, "beta_target"))
        self.assertFalse(hasattr(res2, "conditional_or_per_within_set_sd"))
        self.assertFalse(hasattr(res2, "delta_loglik_per_event"))

    def test_score_vs_refit_benchmark_near_decision_boundary(self) -> None:
        # Tune signal near p ~ 0.025 decision boundary and compare fast score vs full LRT refit
        ds, X, Z = self._make_synthetic_dataset(
            seed=808, n_sets=140, beta_z=0.22, z_corr_x=0.35
        )
        null_fit = fit_conditional_choice(ds, X, family="bernoulli", l2_penalty=0.0)
        scanner = FitNullOnceScanner(null_fit)
        bench = benchmark_score_vs_refit(
            scanner, 1.0 / 10.3, Z, decision_boundary=0.025, boundary_window=(0.001, 0.25)
        )
        self.assertLess(bench.abs_p_diff_score_lrt, 0.02)
        self.assertLess(bench.rel_stat_diff_score_lrt, 0.08)
        self.assertGreater(bench.refit_summary.conditional_or_per_within_set_sd, 1.0)
        self.assertGreater(bench.refit_summary.delta_loglik_total, 0.0)


class TestThreeModelBufferedCVAndTwoWayInference(unittest.TestCase):
    """Verify buffered-region folds, 3-model CV, two-way CGM, joint regions, and specificity."""

    def _build_genomic_panel(
        self,
        seed: int = 909,
        n_plants: int = 24,
        n_blocks: int = 30,
        beta_target: float = 0.45,
        shared_hotspot_sd: float = 0.0,
    ):
        """Build synthetic plant x block panel with contiguous blocks, paralogs, and motif confounding."""
        rng = np.random.default_rng(seed)
        contigs: list[str] = []
        coords: list[float] = []
        block_ids: list[tuple[str, int]] = []
        plant_ids: list[str] = []
        linkage_ids: list[str | None] = []
        set_sizes: list[int] = []

        # 2 contigs x (n_blocks // 2) blocks spaced 250 kb apart; multiple plants per block
        blocks_per_chr = n_blocks // 2
        block_seq_latents = rng.normal(size=(n_blocks, 8))  # shared local genomic features

        X_nuis_list = []
        Z_tgt_list = []
        X_pos_list = []
        y_list = []

        # Fixed linear projection weights mapping 8 flank positions -> 10.3-bp harmonic
        w_harm = np.cos(2.0 * np.pi * np.arange(8) / 10.3)
        w_harm = w_harm - np.mean(w_harm)
        w_harm = w_harm / np.linalg.norm(w_harm)

        for b_idx in range(n_blocks):
            c_idx = b_idx // blocks_per_chr
            local_b = b_idx % blocks_per_chr
            contig = f"chr{c_idx + 1}"
            coord = float(local_b * 250_000 + 50_000)
            bid = (contig, local_b)
            # Link block 2 on chr1 and block 2 on chr2 as a paralog pair!
            lid = "paralog_pair_A" if (local_b == 2) else None

            # Assign 4 distinct plants deterministically balanced across all n_plants
            chosen_plants = [(b_idx * 4 + offset) % n_plants for offset in range(4)]
            for p_idx in chosen_plants:
                m = 10
                # Flank additive positional indicators (8 columns)
                pos_mat = rng.normal(size=(m, 8)) + 0.35 * block_seq_latents[b_idx][None, :]
                z_tgt = (pos_mat @ w_harm)[:, None]
                # Nuisance features correlated with flank signal
                x_nuis = np.column_stack(
                    [
                        rng.normal(size=m) + 0.35 * z_tgt[:, 0],
                        rng.normal(size=m),
                    ]
                )
                eta = (
                    0.8 * x_nuis[:, 0]
                    - 0.4 * x_nuis[:, 1]
                    + beta_target * z_tgt[:, 0]
                    + shared_hotspot_sd * rng.normal()
                )
                k = 2 if (b_idx % 2 == 0) else 1
                y_s = _sample_conditional_bernoulli_subset(rng, eta, k)

                contigs.append(contig)
                coords.append(coord)
                block_ids.append(bid)
                plant_ids.append(f"P{p_idx:02d}")
                linkage_ids.append(lid)
                set_sizes.append(m)
                X_nuis_list.append(x_nuis)
                Z_tgt_list.append(z_tgt)
                X_pos_list.append(pos_mat)
                y_list.append(y_s)

        ds = build_choice_dataset(
            np.concatenate(y_list),
            set_sizes,
            plant_ids=plant_ids,
            block_ids=block_ids,
        )
        X_nuis = np.vstack(X_nuis_list)
        Z_tgt = np.vstack(Z_tgt_list)
        X_pos = np.vstack(X_pos_list)
        return ds, X_nuis, Z_tgt, X_pos, contigs, np.array(coords), block_ids, plant_ids, linkage_ids

    def test_buffered_block_fold_invariants_and_zero_leakage(self) -> None:
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=910, n_plants=24, n_blocks=30)
        )
        buffer_bp = 300_000.0
        folds = assign_buffered_block_folds(
            contigs,
            coords,
            block_ids,
            n_folds=5,
            buffer_bp=buffer_bp,
            linkage_ids=linkage_ids,
            set_weights=ds.set_k(),
        )
        self.assertEqual(len(folds), 5)

        # 1. Complete partition of validation sets
        all_val = np.concatenate([f.val_idx for f in folds])
        self.assertEqual(sorted(all_val.tolist()), list(range(ds.n_sets)))

        # 2. Every shared block_id (across ALL plants) & linkage_id lands in ONE single fold
        fold_of_set = {}
        for f in folds:
            for s in f.val_idx:
                fold_of_set[int(s)] = f.fold_id

        by_block: dict[tuple[str, int], set[int]] = {}
        by_link: dict[str, set[int]] = {}
        for s in range(ds.n_sets):
            by_block.setdefault(block_ids[s], set()).add(fold_of_set[s])
            if linkage_ids[s] is not None:
                by_link.setdefault(linkage_ids[s], set()).add(fold_of_set[s])
        for bid, fset in by_block.items():
            self.assertEqual(len(fset), 1, f"Block {bid} split across folds {fset}")
        for lid, fset in by_link.items():
            self.assertEqual(len(fset), 1, f"Paralog linkage {lid} split across folds {fset}")

        # 3. Strict spatial buffer embargo on every contig
        total_embargoed = 0
        for f in folds:
            total_embargoed += f.n_embargoed
            self.assertEqual(np.intersect1d(f.train_idx, f.val_idx).size, 0)
            for ti in f.train_idx:
                for vi in f.val_idx:
                    if contigs[ti] == contigs[vi]:
                        self.assertGreater(abs(coords[ti] - coords[vi]), buffer_bp)
        self.assertGreater(total_embargoed, 0)

        # 4. In-fold preprocessing zero leakage: perturbing validation rows leaves training fit identical
        fld0 = folds[0]
        tr_ds, tr_rows = ds.subset_sets(fld0.train_idx)
        _, va_rows = ds.subset_sets(fld0.val_idx)
        X_pert = X_nuis.copy()
        X_pert[va_rows] *= 1e6
        s1 = InFoldStandardizer().fit(tr_ds, X_nuis[tr_rows])
        s2 = InFoldStandardizer().fit(tr_ds, X_pert[tr_rows])
        self.assertTrue(np.array_equal(s1.mean_, s2.mean_))
        self.assertTrue(np.array_equal(s1.scale_, s2.scale_))

    def test_model3_guards_forbid_unpenalized_or_joint_harmonic_pos_basis(self) -> None:
        X_pos = np.ones((20, 4))
        with self.assertRaises(ValueError):
            validate_model3_design(X_pos, l2_pos_grid=[0.0, 1.0])
        with self.assertRaises(ValueError):
            validate_model3_design(X_pos, l2_pos_grid=[-1.0])
        with self.assertRaises(ValueError):
            validate_model3_design(X_pos, l2_pos_grid=[1.0], include_harmonic_jointly=True)

    def test_three_model_cv_signal_vs_null_and_lopo_stability(self) -> None:
        # Signal regime: Model 2 beats Model 1 on OOF Delta_LL, OR > 1, extra hits/1000 > 0
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=911, n_plants=24, n_blocks=30, beta_target=0.55)
        )
        folds = assign_buffered_block_folds(
            contigs,
            coords,
            block_ids,
            n_folds=5,
            buffer_bp=260_000.0,
            linkage_ids=linkage_ids,
            set_weights=ds.set_k(),
        )
        cv_sig = run_three_model_cv(
            ds,
            X_nuis,
            Z_tgt,
            X_pos,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.05, 0.5),
            l2_pos_grid=(1.0, 10.0, 50.0),
        )
        self.assertGreater(cv_sig.delta_ll_per_event_m2_vs_m1, 0.03)
        self.assertGreater(cv_sig.median_or_per_within_set_sd_m2, 1.2)
        self.assertGreater(cv_sig.full_fit_or_per_within_set_sd_m2, 1.2)
        self.assertGreater(cv_sig.extra_expected_hits_per_1000_m2_vs_m1, 10.0)
        self.assertGreater(cv_sig.extra_topk_hits_per_1000_m2_vs_m1, 0.0)
        # All tuned Model 3 penalties strictly positive
        self.assertTrue(all(v > 0.0 for v in cv_sig.selected_l2_pos_per_fold))

        # Verify LOPO stability
        lopo = run_leave_one_plant_out_stability(ds, X_nuis, Z_tgt, plant_ids)
        self.assertEqual(len(lopo.plant_labels), len(set(plant_ids)))
        self.assertGreater(lopo.pooled_delta_ll_per_event, 0.03)
        self.assertGreater(lopo.fraction_plants_positive, 0.7)

        # Pure motif null (beta_target = 0.0): Model 2 must NOT gain systematically over Model 1
        ds0, X0, Z0, Xp0, c0, x0, b0, p0, l0 = self._build_genomic_panel(
            seed=912, n_plants=24, n_blocks=30, beta_target=0.0
        )
        folds0 = assign_buffered_block_folds(
            c0, x0, b0, n_folds=5, buffer_bp=260_000.0, linkage_ids=l0, set_weights=ds0.set_k()
        )
        cv_null = run_three_model_cv(
            ds0,
            X0,
            Z0,
            Xp0,
            folds0,
            contigs=c0,
            coords=x0,
            block_ids=b0,
            linkage_ids=l0,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.1,),
            l2_pos_grid=(5.0, 20.0),
        )
        self.assertLess(cv_null.delta_ll_per_event_m2_vs_m1, 0.015)

    def test_less_than_20_groups_hard_error_and_panel_restricted_mode(self) -> None:
        rng = np.random.default_rng(1001)
        n_sets = 60
        plants_12 = [f"P{i % 12}" for i in range(n_sets)]
        blocks_20 = [f"B{i % 20}" for i in range(n_sets)]
        vals = rng.normal(size=(n_sets, 2))
        k_arr = np.ones(n_sets)

        # Default population mode MUST raise ValueError (zero silent fallback!)
        with self.assertRaises(ValueError):
            enforce_group_count_policy(plants_12)
        with self.assertRaises(ValueError):
            two_way_sandwich_covariance(vals, plants_12, blocks_20)
        with self.assertRaises(ValueError):
            paired_oof_two_way_inference(vals[:, 0], k_arr, plants_12, blocks_20)

        # Explicit panel_restricted mode succeeds and records explicit warning
        res = two_way_sandwich_covariance(
            vals, plants_12, blocks_20, mode="panel_restricted"
        )
        self.assertEqual(res.n_plants, 12)
        self.assertEqual(res.mode, "panel_restricted")
        self.assertIsNotNone(res.panel_restricted_warning)
        self.assertIn("panel_restricted", res.panel_restricted_warning or "")

    def test_two_way_sandwich_raw_eigenvalues_no_silent_clipping(self) -> None:
        # Construct an exact 2-way table where V_plant + V_block - V_cell has a negative eigenvalue:
        # Take G=20 plants x B=20 blocks where every cell has alternating checkerboard +/-1 values
        # so row sums (plant sums) == 0 and col sums (block sums) == 0, while cell sums != 0!
        # Then V_plant = 0, V_block = 0, V_cell > 0 => V_2way_raw = -V_cell < 0!
        plants = []
        blocks = []
        vals = []
        for g in range(20):
            for b in range(20):
                plants.append(f"P{g:02d}")
                blocks.append(f"B{b:02d}")
                sign = 1.0 if ((g + b) % 2 == 0) else -1.0
                vals.append([sign, -0.5 * sign])
        vals_arr = np.array(vals, dtype=np.float64)

        res = two_way_sandwich_covariance(vals_arr, plants, blocks, center=False)
        self.assertTrue(
            np.allclose(res.V_2way_raw, res.V_plant + res.V_block - res.V_cell, atol=1e-12)
        )
        self.assertTrue(res.has_negative_eigenvalues)
        self.assertTrue(res.has_unstable_eigenvalues)
        self.assertLess(res.min_raw_eigenvalue, -10.0)
        self.assertTrue(res.psd_clipped_diagnostic)
        # V_2way_raw must NOT be silently replaced by the clipped diagnostic matrix
        self.assertFalse(np.allclose(res.V_2way_raw, res.V_2way_psd_diagnostic))

        # Joint signed confidence region must refuse to sign direction when raw covariance is non-PD
        reg = joint_signed_confidence_region(np.array([1.0, 1.0]), res.V_2way_raw)
        self.assertFalse(reg.valid)
        self.assertTrue(reg.contains_zero)
        self.assertIsNone(reg.direction)

    def test_joint_signed_confidence_regions_1d_and_2d(self) -> None:
        # 1-D with 0 inside -> direction is None
        r1_in = joint_signed_confidence_region(0.05, np.array([[0.04]]), alpha=0.05, df=25)
        self.assertTrue(r1_in.valid)
        self.assertTrue(r1_in.contains_zero)
        self.assertIsNone(r1_in.direction)

        # 1-D with 0 outside -> signed direction +1.0 / -1.0
        r1_pos = joint_signed_confidence_region(0.8, np.array([[0.04]]), alpha=0.05, df=25)
        self.assertFalse(r1_pos.contains_zero)
        self.assertEqual(r1_pos.direction, 1.0)
        r1_neg = joint_signed_confidence_region(-0.8, np.array([[0.04]]), alpha=0.05, df=25)
        self.assertFalse(r1_neg.contains_zero)
        self.assertEqual(r1_neg.direction, -1.0)

        # 2-D anisotropic ellipse containing 0 -> direction is None & full circle (-180, 180)
        cov2 = np.array([[0.16, 0.06], [0.06, 0.09]])
        r2_in = joint_signed_confidence_region(np.array([0.2, 0.1]), cov2, alpha=0.05, df=30)
        self.assertTrue(r2_in.valid)
        self.assertTrue(r2_in.contains_zero)
        self.assertIsNone(r2_in.direction)
        self.assertIsNone(r2_in.direction_deg)
        self.assertEqual(r2_in.phase_ci_deg, (-180.0, 180.0))
        self.assertEqual(r2_in.arc_width_deg, 360.0)

        # 2-D anisotropic ellipse excluding 0 -> sharp closed-form tangent arc
        r2_out = joint_signed_confidence_region(np.array([2.0, 2.0]), cov2, alpha=0.05, df=30)
        self.assertTrue(r2_out.valid)
        self.assertFalse(r2_out.contains_zero)
        self.assertIsNotNone(r2_out.direction)
        self.assertAlmostEqual(r2_out.direction_deg or 0.0, 45.0, places=10)
        self.assertGreater(r2_out.arc_width_deg or 0.0, 0.0)
        self.assertLess(r2_out.arc_width_deg or 360.0, 60.0)

    def test_independent_sign_flip_exact_enumeration_and_hotspot_calibration(self) -> None:
        # Exact 2^(C-1) enumeration for C=8 clusters
        vals_8 = np.array([1.2, 0.9, 1.5, 1.1, 0.8, 1.3, 1.0, 1.4])
        cids_8 = [f"B{i}" for i in range(8)]
        sf = independent_cluster_sign_flip_test(vals_8, cids_8, exact_max_clusters=12)
        self.assertTrue(sf.exact_enumeration)
        self.assertEqual(sf.n_flips, 128)
        self.assertAlmostEqual(sf.p_value_floor, 1.0 / 128.0, places=15)
        self.assertAlmostEqual(sf.p_value, 1.0 / 128.0, places=15)

        # Hotspot dependence check: 25 plants x 40 shared genomic blocks where each block
        # has a large shared random effect (null mean 0). Independent block sign-flip must
        # NOT falsely reject, whereas treating cells as independent would!
        rng = np.random.default_rng(1101)
        n_p, n_b = 25, 40
        false_pos_block_flip = 0
        n_reps = 40
        for rep in range(n_reps):
            b_eff = rng.normal(0.0, 1.0, size=n_b)
            # Every block appears across 10 plants with identical shared block effect + tiny noise
            plants = []
            blocks = []
            d_vals = []
            for b in range(n_b):
                for p in range(10):
                    plants.append(f"P{(b + p) % n_p}")
                    blocks.append(f"B{b}")
                    d_vals.append(b_eff[b] + 0.05 * rng.normal())
            res_sf = independent_cluster_sign_flip_test(
                np.array(d_vals), blocks, n_flips=400, seed=1200 + rep
            )
            if res_sf.p_value < 0.05:
                false_pos_block_flip += 1
        # Under nominal alpha=0.05 across 40 reps, expect ~2 FPs (assert <= 6, far below naive ~95%)
        self.assertLessEqual(false_pos_block_flip, 6)

    def test_simultaneous_specificity_reselects_rival_in_every_resample(self) -> None:
        rng = np.random.default_rng(1301)
        n_blocks = 60
        n_sets = n_blocks * 2
        block_ids = [f"B{i % n_blocks:02d}" for i in range(n_sets)]
        plant_ids = [f"P{i % 24:02d}" for i in range(n_sets)]
        k_per_set = np.full(n_sets, 2.0)

        # Case A: Strong genuine 1/10.3 peak clearly dominating 12 off-band rivals
        b_noise_tgt = rng.normal(0.08, 0.04, size=n_blocks)
        tgt_a = np.array([b_noise_tgt[i % n_blocks] + rng.normal(0.0, 0.01) for i in range(n_sets)])
        rivals_a = {}
        for r_i, freq_label in enumerate(["7.8bp", "8.5bp", "9.5bp", "11.0bp", "12.5bp", "3.0bp"]):
            b_r = rng.normal(0.01, 0.04, size=n_blocks)
            rivals_a[freq_label] = np.array([b_r[i % n_blocks] for i in range(n_sets)])

        spec_a = simultaneous_specificity_test(
            tgt_a, rivals_a, k_per_set, block_ids, plant_ids=plant_ids, n_boot=1000, seed=77
        )
        self.assertTrue(spec_a.passes_specificity)
        self.assertEqual(spec_a.verdict, "specific")
        self.assertGreater(spec_a.lower_bound_percentile, 0.0)
        self.assertGreater(spec_a.lower_bound_studentized, 0.0)

        # Case B: Close tie with two equally strong off-band rivals (true margin == 0)
        # Re-selecting the strongest rival inside every resample MUST expose instability
        # and classify as "period_unresolved" even if point-estimate observed_margin > 0!
        shared_sig = rng.normal(0.10, 0.05, size=n_blocks)
        tgt_b = np.array([shared_sig[i % n_blocks] + 0.002 for i in range(n_sets)])
        rivals_b = {}
        for j, flab in enumerate(["9.6bp", "10.9bp", "8.2bp", "12.0bp"]):
            offset = 0.0 if j < 2 else -0.08
            r_blk = shared_sig + offset + rng.normal(0.0, 0.03, size=n_blocks)
            rivals_b[flab] = np.array([r_blk[i % n_blocks] for i in range(n_sets)])

        spec_b = simultaneous_specificity_test(
            tgt_b, rivals_b, k_per_set, block_ids, plant_ids=plant_ids, n_boot=1000, seed=88
        )
        self.assertFalse(spec_b.passes_specificity)
        self.assertEqual(spec_b.verdict, "period_unresolved")
        self.assertLessEqual(spec_b.lower_bound_percentile, 0.0)
        # Strongest rival genuinely switches across resamples (not frozen to observed winner!)
        self.assertLess(max(spec_b.rival_win_fractions.values()), 0.99)

        # Case C: Pure null target -> "no_target_gain"
        tgt_c = rng.normal(0.0, 0.05, size=n_sets)
        spec_c = simultaneous_specificity_test(
            tgt_c, rivals_a, k_per_set, block_ids, plant_ids=plant_ids, n_boot=500, seed=99
        )
        self.assertFalse(spec_c.passes_specificity)
        self.assertEqual(spec_c.verdict, "no_target_gain")

    def test_multisite_hit_counts_tie_handling(self) -> None:
        # 1 set with m=4, k=2, all equal eta -> top-k hits must equal exactly 2 * (2/4) = 1.0
        # and expected hits must equal 2 * (2/4) = 1.0!
        ds = build_choice_dataset(np.array([1, 1, 0, 0]), [4])
        exp_h, top_h = compute_multisite_hit_counts(ds, np.zeros(4))
        self.assertAlmostEqual(float(exp_h[0]), 1.0, places=12)
        self.assertAlmostEqual(float(top_h[0]), 1.0, places=12)

        # Perfect ranking -> top-k hits == 2.0
        exp_p, top_p = compute_multisite_hit_counts(ds, np.array([5.0, 4.0, -4.0, -5.0]))
        self.assertAlmostEqual(float(top_p[0]), 2.0, places=12)
        self.assertGreater(float(exp_p[0]), 1.999)

    def test_paired_oof_two_way_inference_end_to_end(self) -> None:
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=1401, n_plants=24, n_blocks=30, beta_target=0.55)
        )
        folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=260_000.0, linkage_ids=linkage_ids
        )
        cv = run_three_model_cv(
            ds,
            X_nuis,
            Z_tgt,
            X_pos,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.1,),
            l2_pos_grid=(5.0,),
        )
        inf = paired_oof_two_way_inference(
            cv.oof_delta_ll_m2_vs_m1,
            cv.k_informative_per_set,
            plant_ids,
            block_ids,
            informative_mask=cv.informative_mask,
            n_resamples=600,
            seed=42,
        )
        self.assertGreater(inf.delta_ll_per_event, 0.03)
        self.assertLess(inf.block_sign_flip.p_value, 0.05)
        self.assertGreater(inf.block_bootstrap.ci_two_sided[0], 0.0)
        self.assertEqual(inf.sandwich.n_plants, 24)

    def test_scan_grid_and_2df_three_model_cv(self) -> None:
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=1501, n_plants=24, n_blocks=20, beta_target=0.70)
        )
        rng = np.random.default_rng(1502)
        Z_2df = np.column_stack([Z_tgt[:, 0], rng.normal(size=ds.n_candidates)])

        # Fit-Null-Once grid scan across 3 frequencies (1-df and 2-df)
        null_fit = fit_conditional_choice(ds, X_nuis, family="bernoulli", l2_penalty=0.0)
        scanner = FitNullOnceScanner(null_fit)
        freqs = [1.0 / 10.3, 1.0 / 9.5, 1.0 / 11.2]
        z_map = {
            freqs[0]: Z_2df,
            freqs[1]: rng.normal(size=(ds.n_candidates, 2)),
            freqs[2]: rng.normal(size=(ds.n_candidates, 1)),
        }
        grid_res = scanner.scan_grid(freqs, z_map)
        self.assertEqual(len(grid_res), 3)
        self.assertEqual(grid_res[0].q_dim, 2)
        self.assertEqual(grid_res[2].q_dim, 1)
        for r in grid_res:
            self.assertLess(r.max_orthogonality_residual, 1e-11)

        # 2-df Model 2 in 3-model buffered CV with tuple block_ids
        folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=4, buffer_bp=260_000.0, linkage_ids=linkage_ids
        )
        cv2 = run_three_model_cv(
            ds,
            X_nuis,
            Z_2df,
            X_pos,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.1,),
            l2_pos_grid=(5.0,),
        )
        self.assertEqual(cv2.fold_beta_target_m2.shape, (4, 2))
        self.assertGreater(cv2.delta_ll_per_event_m2_vs_m1, 0.02)
        self.assertGreater(cv2.full_fit_or_per_within_set_sd_m2, 1.1)

    def test_multinomial_k_equals_m_within_set_sd_and_standardizer(self) -> None:
        # Regression test: for family="multinomial", sets with k == m (e.g. y=[2, 1, 0])
        # ARE informative and must NOT be dropped by within_set_sd or InFoldStandardizer!
        rng = np.random.default_rng(1601)
        n_sets = 24
        m = 3
        sizes = np.full(n_sets, m, dtype=np.int64)
        n_cand = n_sets * m
        X_nuis = rng.normal(size=(n_cand, 1))
        Z = rng.normal(size=(n_cand, 1))
        X_pos = np.column_stack([Z, rng.normal(size=(n_cand, 2))])

        # Construct y such that EVERY set has sum(y) == m == 3 with repeated counts
        y = np.zeros(n_cand, dtype=np.int64)
        for s in range(n_sets):
            sl = slice(s * m, (s + 1) * m)
            order = np.argsort(0.6 * X_nuis[sl, 0] + 1.2 * Z[sl, 0])
            y_s = np.zeros(m, dtype=np.int64)
            y_s[order[-1]] = 2
            y_s[order[-2]] = 1
            y[sl] = y_s

        ds = build_choice_dataset(y, sizes)
        self.assertEqual(within_set_sd(ds, Z[:, 0], family="bernoulli"), 0.0)
        self.assertGreater(within_set_sd(ds, Z[:, 0], family="multinomial"), 0.3)

        std_mn = InFoldStandardizer().fit(ds, Z, family="multinomial")
        self.assertEqual(std_mn.transform(Z).shape, (n_cand, 1))

        null_fit = fit_conditional_choice(ds, X_nuis, family="multinomial", l2_penalty=0.0)
        eff = fit_effect_from_model(null_fit, 1.0 / 10.3, Z)
        self.assertGreater(eff.within_set_sd_feature, 0.3)
        self.assertGreater(eff.conditional_or_per_within_set_sd, 1.2)

        contigs = ["chr1"] * n_sets
        coords = np.arange(n_sets, dtype=np.float64) * 500_000.0
        blocks = [("chr1", i) for i in range(n_sets)]
        folds = assign_buffered_block_folds(contigs, coords, blocks, n_folds=4, buffer_bp=100_000.0)
        cv_mn = run_three_model_cv(
            ds,
            X_nuis,
            Z,
            X_pos,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=blocks,
            buffer_bp=100_000.0,
            family="multinomial",
            l2_nuisance_grid=(0.1,),
            l2_pos_grid=(2.0,),
        )
        self.assertEqual(cv_mn.n_sets_informative, n_sets)
        self.assertGreater(cv_mn.full_fit_or_per_within_set_sd_m2, 1.2)

    def test_uninformative_km_set_excluded_from_tot_k_in_oof_and_specificity(self) -> None:
        # Regression test: datasets containing uninformative k == m sets (e.g., y=[1,...,1])
        # must NOT inflate tot_k in paired_oof_two_way_inference or simultaneous_specificity_test!
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=1701, n_plants=24, n_blocks=20, beta_target=0.55)
        )
        # Force 4 risk sets to be uninformative k == m (all 1s)
        y_mod = ds.y.copy()
        for s_uninf in (0, 5, 10, 15):
            y_mod[ds.set_slice(s_uninf)] = 1
        ds_mod = build_choice_dataset(
            y_mod, ds.set_sizes(), plant_ids=plant_ids, block_ids=block_ids
        )
        folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=4, buffer_bp=260_000.0, linkage_ids=linkage_ids
        )
        cv = run_three_model_cv(
            ds_mod,
            X_nuis,
            Z_tgt,
            X_pos,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.1,),
            l2_pos_grid=(5.0,),
        )
        self.assertEqual(cv.n_sets_informative, ds_mod.n_sets - 4)
        self.assertLess(int(np.sum(cv.k_informative_per_set)), int(np.sum(cv.k_per_set)))
        self.assertEqual(int(np.sum(cv.k_informative_per_set)), cv.n_events_informative)

        # Both k_informative_per_set AND (k_per_set + informative_mask) must match cv identically
        inf_a = paired_oof_two_way_inference(
            cv.oof_delta_ll_m2_vs_m1,
            cv.k_informative_per_set,
            plant_ids,
            block_ids,
            n_resamples=300,
            seed=42,
        )
        inf_b = paired_oof_two_way_inference(
            cv.oof_delta_ll_m2_vs_m1,
            cv.k_per_set,
            plant_ids,
            block_ids,
            informative_mask=cv.informative_mask,
            n_resamples=300,
            seed=42,
        )
        self.assertEqual(inf_a.total_events, cv.n_events_informative)
        self.assertEqual(inf_b.total_events, cv.n_events_informative)
        self.assertAlmostEqual(inf_a.delta_ll_per_event, cv.delta_ll_per_event_m2_vs_m1, places=14)
        self.assertAlmostEqual(inf_b.delta_ll_per_event, cv.delta_ll_per_event_m2_vs_m1, places=14)

        rivals = {"r1": np.zeros_like(cv.oof_delta_ll_m2_vs_m1)}
        spec_a = simultaneous_specificity_test(
            cv.oof_delta_ll_m2_vs_m1,
            rivals,
            cv.k_informative_per_set,
            block_ids,
            plant_ids=plant_ids,
            n_boot=300,
            seed=42,
        )
        spec_b = simultaneous_specificity_test(
            cv.oof_delta_ll_m2_vs_m1,
            rivals,
            cv.k_per_set,
            block_ids,
            informative_mask=cv.informative_mask,
            plant_ids=plant_ids,
            n_boot=300,
            seed=42,
        )
        self.assertAlmostEqual(spec_a.target_gain_obs, cv.delta_ll_per_event_m2_vs_m1, places=14)
        self.assertAlmostEqual(spec_b.target_gain_obs, cv.delta_ll_per_event_m2_vs_m1, places=14)

    def test_informative_group_counting_policy_and_df(self) -> None:
        # Steer 146: 24 supplied plant labels where only 6 (or 4) plants carry informative sets.
        rng = np.random.default_rng(1801)
        n_blocks = 120
        n_sets = n_blocks * 2
        block_ids = [f"B{i // 2:03d}" for i in range(n_sets)]
        plant_ids = [f"P{i % 24:02d}" for i in range(n_sets)]
        vals = rng.normal(0.05, 0.3, size=n_sets)
        k_ones = np.ones(n_sets, dtype=np.float64)

        mask_6 = np.array([int(p[1:]) < 6 for p in plant_ids], dtype=bool)
        k_zeroed_6 = np.where(mask_6, 1.0, 0.0)
        rivals = {"r1": np.zeros(n_sets, dtype=np.float64)}

        # Population mode MUST reject when < 20 informative plants remain (both mask & k==0 paths)
        with self.assertRaises(ValueError):
            enforce_group_count_policy(plant_ids, mode="population", informative_mask=mask_6)
        with self.assertRaises(ValueError):
            two_way_sandwich_covariance(vals, plant_ids, block_ids, mode="population", informative_mask=mask_6)
        with self.assertRaises(ValueError):
            paired_oof_two_way_inference(vals, k_ones, plant_ids, block_ids, informative_mask=mask_6, mode="population")
        with self.assertRaises(ValueError):
            paired_oof_two_way_inference(vals, k_zeroed_6, plant_ids, block_ids, mode="population")
        with self.assertRaises(ValueError):
            simultaneous_specificity_test(vals, rivals, k_ones, block_ids, plant_ids=plant_ids, informative_mask=mask_6, mode="population")
        with self.assertRaises(ValueError):
            simultaneous_specificity_test(vals, rivals, k_zeroed_6, block_ids, plant_ids=plant_ids, mode="population")

        # panel_restricted reports exact informative counts (n_plants=6, df=5) and matches pre-subsetting
        inf_m = paired_oof_two_way_inference(
            vals, k_ones, plant_ids, block_ids, informative_mask=mask_6, mode="panel_restricted", n_resamples=300, seed=11
        )
        inf_k0 = paired_oof_two_way_inference(
            vals, k_zeroed_6, plant_ids, block_ids, mode="panel_restricted", n_resamples=300, seed=11
        )
        for res_i in (inf_m, inf_k0):
            self.assertEqual(res_i.sandwich.n_plants, 6)
            self.assertEqual(res_i.df_eff, 5)
            self.assertEqual(res_i.signed_region_2way.df, 5)
            expected_crit_5 = float(t_dist.ppf(0.975, df=5)) ** 2
            self.assertAlmostEqual(res_i.signed_region_2way.crit_sq, expected_crit_5, places=12)
            self.assertEqual(res_i.plant_sign_flip.n_clusters, 6)
            self.assertTrue(res_i.plant_sign_flip.exact_enumeration)
            self.assertAlmostEqual(res_i.plant_sign_flip.p_value_floor, 1.0 / 32.0, places=15)

        # Direct sandwich with informative_mask matches pre-filtered call identically (exact G/(G-1), B/(B-1), C/(C-1))
        sw_mask = two_way_sandwich_covariance(vals, plant_ids, block_ids, informative_mask=mask_6, mode="panel_restricted")
        sw_sub = two_way_sandwich_covariance(
            vals[mask_6],
            [p for p, keep in zip(plant_ids, mask_6) if keep],
            [b for b, keep in zip(block_ids, mask_6) if keep],
            mode="panel_restricted",
        )
        self.assertEqual(sw_mask.n_plants, 6)
        self.assertEqual(sw_mask.n_blocks, sw_sub.n_blocks)
        self.assertEqual(sw_mask.n_cells, sw_sub.n_cells)
        self.assertLess(float(np.max(np.abs(sw_mask.V_2way_raw - sw_sub.V_2way_raw))), 1e-15)

        # 4 informative plants among 24 -> df = 3
        mask_4 = np.array([int(p[1:]) < 4 for p in plant_ids], dtype=bool)
        with self.assertRaises(ValueError):
            paired_oof_two_way_inference(vals, k_ones, plant_ids, block_ids, informative_mask=mask_4, mode="population")
        inf_4 = paired_oof_two_way_inference(
            vals, k_ones, plant_ids, block_ids, informative_mask=mask_4, mode="panel_restricted", n_resamples=200, seed=12
        )
        self.assertEqual(inf_4.sandwich.n_plants, 4)
        self.assertEqual(inf_4.df_eff, 3)
        self.assertEqual(inf_4.signed_region_2way.df, 3)
        self.assertAlmostEqual(inf_4.signed_region_2way.crit_sq, float(t_dist.ppf(0.975, df=3)) ** 2, places=12)

    def test_simultaneous_specificity_population_plants_and_scope(self) -> None:
        # Steer 145: mode="population" requires plant_ids, models plant & two-way CGM variance,
        # and mode="panel_restricted" exposes distinct scope and verdict labels.
        rng = np.random.default_rng(1901)
        n_blocks = 200
        n_sets = n_blocks * 5
        block_ids = np.repeat(np.arange(n_blocks), 5).tolist()
        plant_ids = [f"P{i % 24:02d}" for i in range(n_sets)]
        k_arr = np.ones(n_sets, dtype=np.float64)

        # Missing plant_ids in population mode MUST raise ValueError
        with self.assertRaises(ValueError):
            simultaneous_specificity_test(
                rng.normal(0.1, 0.2, size=n_sets),
                {"r0": rng.normal(0.0, 0.2, size=n_sets)},
                k_arr,
                block_ids,
                plant_ids=None,
                mode="population",
            )

        # Strong plant heterogeneity with near-zero population margin:
        # half the plants favor target (+0.25), half favor rival (-0.25), tiny mean edge (+0.025)
        # so block-only bound is strongly positive while plant/two-way bounds correctly say unresolved!
        plant_eff = np.array([0.275 if g < 12 else -0.225 for g in range(24)], dtype=np.float64)
        p_idx = np.array([i % 24 for i in range(n_sets)], dtype=np.int64)
        riv = np.full(n_sets, 0.05) + rng.normal(0.0, 0.02, size=n_sets)
        tgt = riv + plant_eff[p_idx] + rng.normal(0.0, 0.02, size=n_sets)

        res_pop = simultaneous_specificity_test(
            tgt, {"r0": riv}, k_arr, block_ids, plant_ids=plant_ids, mode="population", n_boot=600, seed=42
        )
        self.assertEqual(res_pop.inference_scope, "population")
        self.assertEqual(res_pop.n_plants, 24)
        self.assertGreater(res_pop.lower_bound_studentized_block, 0.0)
        self.assertIsNotNone(res_pop.lower_bound_studentized_plant)
        self.assertIsNotNone(res_pop.lower_bound_cgm_margin)
        self.assertLessEqual(res_pop.lower_bound_studentized_plant or 1.0, 0.0)
        self.assertLessEqual(res_pop.lower_bound_cgm_margin or 1.0, 0.0)
        self.assertFalse(res_pop.passes_specificity)
        self.assertFalse(res_pop.is_specific)
        self.assertIn(res_pop.verdict, ("period_unresolved", "no_target_gain"))

        # Permuting plant labels MUST change plant/CGM bounds in population mode (not plant-blind!)
        perm_plants = rng.permutation(plant_ids).tolist()
        res_perm = simultaneous_specificity_test(
            tgt, {"r0": riv}, k_arr, block_ids, plant_ids=perm_plants, mode="population", n_boot=600, seed=42
        )
        self.assertNotAlmostEqual(
            res_pop.lower_bound_cgm_margin or 0.0,
            res_perm.lower_bound_cgm_margin or 0.0,
            places=4,
        )

        # panel_restricted mode uses block-only inference and distinct panel_* verdicts
        res_panel = simultaneous_specificity_test(
            tgt, {"r0": riv}, k_arr, block_ids, plant_ids=None, mode="panel_restricted", n_boot=600, seed=42
        )
        self.assertEqual(res_panel.inference_scope, "panel_restricted")
        self.assertIsNone(res_panel.n_plants)
        self.assertIsNone(res_panel.lower_bound_studentized_plant)
        self.assertIsNone(res_panel.lower_bound_cgm_margin)
        self.assertIsNotNone(res_panel.panel_restricted_warning)
        self.assertTrue(res_panel.passes_specificity)
        self.assertEqual(res_panel.verdict, "panel_specific")

    def test_sign_flip_two_sided_sign_identical_and_tiny_scale(self) -> None:
        # Steer 152 (i)-(ii): two_sided flag, observed_sum/sign, identical clusters, and scale invariance
        rng = np.random.default_rng(2001)
        cids_10 = [f"C{i}" for i in range(10)]

        # Negative gain produces small two-sided p-value AND reports observed_sign == -1
        neg_vals = rng.normal(-0.5, 0.15, size=10)
        r_neg = independent_cluster_sign_flip_test(neg_vals, cids_10, exact_max_clusters=12)
        self.assertTrue(r_neg.two_sided)
        self.assertEqual(r_neg.observed_sign, -1)
        self.assertLess(float(r_neg.observed_sum[0]), 0.0)
        self.assertLess(r_neg.p_value, 0.05)

        # All-zero clusters -> p = 1.0, obs_stat = 0.0
        r_zero = independent_cluster_sign_flip_test(np.zeros(10), cids_10, exact_max_clusters=12)
        self.assertTrue(r_zero.two_sided)
        self.assertEqual(r_zero.observed_sign, 0)
        self.assertEqual(r_zero.obs_stat, 0.0)
        self.assertEqual(r_zero.p_value, 1.0)

        # Identical clusters (v0 == 0, obs_stat == +inf): p_value MUST equal floor (1/512), NEVER 0.0!
        r_id = independent_cluster_sign_flip_test(np.ones(10), cids_10, exact_max_clusters=12)
        self.assertTrue(math.isinf(r_id.obs_stat))
        self.assertAlmostEqual(r_id.p_value_floor, 1.0 / 512.0, places=15)
        self.assertAlmostEqual(r_id.p_value, r_id.p_value_floor, places=15)
        self.assertEqual(r_id.observed_sign, 1)

        # Identical clusters under Monte Carlo (n_cl > exact_max_clusters): p_value >= p_value_floor
        r_id_mc = independent_cluster_sign_flip_test(
            np.ones(20), [f"C{i}" for i in range(20)], n_flips=200, seed=7
        )
        self.assertGreaterEqual(r_id_mc.p_value, r_id_mc.p_value_floor)

        # Scale invariance across 1, 1e-6, 1e-10, 1e-12, 1e-15, 1e-150 (kills `scale_norm_off`!)
        base_v = rng.normal(0.3, 1.0, size=10)
        r_ref = independent_cluster_sign_flip_test(base_v, cids_10, exact_max_clusters=12)
        for scale in (1e-6, 1e-10, 1e-12, 1e-15, 1e-150):
            r_sc = independent_cluster_sign_flip_test(base_v * scale, cids_10, exact_max_clusters=12)
            self.assertGreaterEqual(r_sc.p_value, r_sc.p_value_floor)
            self.assertAlmostEqual(r_sc.p_value, r_ref.p_value, places=15)
            self.assertAlmostEqual(r_sc.obs_stat, r_ref.obs_stat, places=10)

    def test_cv_fold_separation_guard_and_inner_fallback_flag(self) -> None:
        # Steer 150: unused collinearity_tol removed; run_three_model_cv rejects leaky folds;
        # inner_cv_unbuffered_fallback_per_fold exposes inner fallback transparently.
        sig = inspect.signature(validate_model3_design)
        self.assertNotIn("collinearity_tol", sig.parameters)

        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, plant_ids, linkage_ids = (
            self._build_genomic_panel(seed=2101, n_plants=24, n_blocks=30, beta_target=0.4)
        )
        rng = np.random.default_rng(2102)
        idx = rng.permutation(ds.n_sets)
        rand_folds = [
            CVFold(
                fold_id=i,
                label=f"rand_{i}",
                train_idx=np.sort(np.setdiff1d(idx, idx[i::5])),
                val_idx=np.sort(idx[i::5]),
                n_embargoed=0,
            )
            for i in range(5)
        ]
        # Random folds split blocks -> rejected when block_ids supplied
        with self.assertRaises(ValueError):
            run_three_model_cv(
                ds, X_nuis, Z_tgt, X_pos, rand_folds, block_ids=block_ids, l2_nuisance_grid=(0.1,), l2_pos_grid=(5.0,)
            )
        # Folds separating blocks but violating spatial buffer -> rejected when contigs+coords+buffer_bp supplied
        unbuf_folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=0.0, linkage_ids=linkage_ids
        )
        with self.assertRaises(ValueError):
            run_three_model_cv(
                ds,
                X_nuis,
                Z_tgt,
                X_pos,
                unbuf_folds,
                contigs=contigs,
                coords=coords,
                block_ids=block_ids,
                linkage_ids=linkage_ids,
                buffer_bp=300_000.0,
                l2_nuisance_grid=(0.1,),
                l2_pos_grid=(5.0,),
            )
        # Folds separating blocks without linkage_ids -> rejected when linkage_ids supplied
        nolink_folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=0.0, linkage_ids=None
        )
        with self.assertRaises(ValueError):
            run_three_model_cv(
                ds,
                X_nuis,
                Z_tgt,
                X_pos,
                nolink_folds,
                block_ids=block_ids,
                linkage_ids=linkage_ids,
                buffer_bp=0.0,
                l2_nuisance_grid=(0.1,),
                l2_pos_grid=(5.0,),
            )

        # Valid buffered folds with well-spaced coords -> inner buffered CV succeeds without fallback
        good_folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=200_000.0, linkage_ids=linkage_ids
        )
        cv_buf = run_three_model_cv(
            ds,
            X_nuis,
            Z_tgt,
            X_pos,
            good_folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=200_000.0,
            l2_nuisance_grid=(0.05, 0.5),
            l2_pos_grid=(1.0, 10.0),
        )
        self.assertEqual(len(cv_buf.inner_cv_unbuffered_fallback_per_fold), 5)
        self.assertFalse(any(cv_buf.inner_cv_unbuffered_fallback_per_fold))

        # Omitting coords with default buffer_bp=100_000.0 triggers inner unbuffered fallback and records it
        cv_fb = run_three_model_cv(
            ds,
            X_nuis,
            Z_tgt,
            X_pos,
            good_folds,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            l2_nuisance_grid=(0.05, 0.5),
            l2_pos_grid=(1.0, 10.0),
        )
        self.assertTrue(all(cv_fb.inner_cv_unbuffered_fallback_per_fold))

        # One-sided spatial embargo checks: right-neighbor-only violation (t_c < v_c) and
        # left-neighbor-only violation (t_c > v_c) must BOTH be caught independently!
        mini_m = 6
        mini_y = np.zeros(3 * mini_m, dtype=np.int64)
        for s_i in range(3):
            mini_y[s_i * mini_m] = 1
        mini_ds = build_choice_dataset(mini_y, [mini_m] * 3)
        mini_X = rng.normal(size=(3 * mini_m, 1))
        mini_Z = rng.normal(size=(3 * mini_m, 1))
        mini_Xp = rng.normal(size=(3 * mini_m, 2))
        mini_contigs = ["chr1", "chr1", "chr1"]
        mini_coords = np.array([0.0, 1_000.0, 500_000.0], dtype=np.float64)
        mini_blocks = ["B0", "B1", "B2"]

        # Right-only leak: fold 0 has val={1} (1,000), train={0} (0) -> t_c < v_c ONLY
        right_leak_folds = [
            CVFold(0, "f0", np.array([0], dtype=np.int64), np.array([1], dtype=np.int64), 0),
            CVFold(1, "f1", np.array([2], dtype=np.int64), np.array([0], dtype=np.int64), 1),
            CVFold(2, "f2", np.array([0, 1], dtype=np.int64), np.array([2], dtype=np.int64), 0),
        ]
        with self.assertRaises(ValueError):
            run_three_model_cv(
                mini_ds, mini_X, mini_Z, mini_Xp, right_leak_folds,
                contigs=mini_contigs, coords=mini_coords, block_ids=mini_blocks,
                buffer_bp=100_000.0, l2_nuisance_grid=(0.1,), l2_pos_grid=(5.0,),
            )

        # Left-only leak: fold 0 has val={0} (0), train={1} (1,000) -> t_c > v_c ONLY
        left_leak_folds = [
            CVFold(0, "f0", np.array([1], dtype=np.int64), np.array([0], dtype=np.int64), 0),
            CVFold(1, "f1", np.array([2], dtype=np.int64), np.array([1], dtype=np.int64), 1),
            CVFold(2, "f2", np.array([0, 1], dtype=np.int64), np.array([2], dtype=np.int64), 0),
        ]
        with self.assertRaises(ValueError):
            run_three_model_cv(
                mini_ds, mini_X, mini_Z, mini_Xp, left_leak_folds,
                contigs=mini_contigs, coords=mini_coords, block_ids=mini_blocks,
                buffer_bp=100_000.0, l2_nuisance_grid=(0.1,), l2_pos_grid=(5.0,),
            )

    # -----------------------------------------------------------------------
    # Steer 147: Non-tautological mutation-killing tests (all 9 survivors)
    # -----------------------------------------------------------------------

    def test_mutation_kill_scrambled_heldout_and_embargoed_cv(self) -> None:
        # Kills BOTH `full_leak_train_on_all` AND `standardise_on_all` in mut.py:
        # scrambling y, X_nuis, Z_tgt, X_pos on every non-train set (held-out + embargoed)
        # of fold 0 MUST leave fold 0's fitted beta and both selected penalties bit-identical!
        ds, X_nuis, Z_tgt, X_pos, contigs, coords, block_ids, _, linkage_ids = (
            self._build_genomic_panel(seed=2201, n_plants=24, n_blocks=30, beta_target=0.45)
        )
        buffer_bp = 260_000.0
        folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=buffer_bp, linkage_ids=linkage_ids
        )
        kw = dict(
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=buffer_bp,
            l2_nuisance_grid=(0.05, 0.5, 5.0),
            l2_pos_grid=(1.0, 10.0, 50.0),
        )
        r1 = run_three_model_cv(ds, X_nuis, Z_tgt, X_pos, folds, **kw)

        rng = np.random.default_rng(2202)
        non_train = np.setdiff1d(np.arange(ds.n_sets), folds[0].train_idx)
        self.assertGreater(non_train.size, folds[0].val_idx.size)  # includes embargoed sets too

        y2 = ds.y.copy()
        X2 = X_nuis.copy()
        Z2 = Z_tgt.copy()
        Xp2 = X_pos.copy()
        for s in non_train.tolist():
            sl = ds.set_slice(s)
            y2[sl] = np.roll(y2[sl], 3)
            X2[sl] = X2[sl] * 1e3 + 25.0
            Z2[sl] = Z2[sl] + rng.normal(0.0, 50.0, size=Z2[sl].shape)
            Xp2[sl] = Xp2[sl] * -7.0
        ds2 = build_choice_dataset(y2, ds.set_sizes(), plant_ids=ds.plant_ids, block_ids=ds.block_ids)
        r2 = run_three_model_cv(ds2, X2, Z2, Xp2, folds, **kw)

        self.assertTrue(np.array_equal(r1.fold_beta_target_m2[0], r2.fold_beta_target_m2[0]))
        self.assertEqual(r1.selected_l2_nuisance_per_fold[0], r2.selected_l2_nuisance_per_fold[0])
        self.assertEqual(r1.selected_l2_pos_per_fold[0], r2.selected_l2_pos_per_fold[0])
        # Non-vacuity: other folds (whose training splits were scrambled) MUST change
        self.assertFalse(np.array_equal(r1.fold_beta_target_m2[1:], r2.fold_beta_target_m2[1:]))

        # With positive l2_target > 0, Z_target standardization must ALSO stay strictly in-fold
        # (kills `standardise_target_all` in mut2.py).
        kw_pen = dict(
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=buffer_bp,
            l2_nuisance_grid=(0.5,),
            l2_target=2.0,
            l2_pos_grid=(10.0,),
        )
        rp1 = run_three_model_cv(ds, X_nuis, Z_tgt, X_pos, folds, **kw_pen)
        rp2 = run_three_model_cv(ds2, X2, Z2, Xp2, folds, **kw_pen)
        self.assertTrue(np.array_equal(rp1.fold_beta_target_m2[0], rp2.fold_beta_target_m2[0]))

    def test_mutation_kill_studentized_wrong_tail_and_no_simultaneity(self) -> None:
        # Kills BOTH `studentized_wrong_tail` AND `no_simultaneity` in mut.py.
        rng = np.random.default_rng(2301)
        n_blocks = 80
        block_ids = [f"B{i:03d}" for i in range(n_blocks)]
        k_arr = np.ones(n_blocks, dtype=np.float64)
        alpha = 0.05
        n_boot = 1000
        seed = 314

        # 1. Tied-rival null: exact reference match for q_{1-alpha} (wrong tail gives lo_stud > obs_margin!)
        tgt = rng.normal(0.05, 0.25, size=n_blocks)
        riv0 = rng.normal(0.05, 0.25, size=n_blocks)
        spec_1 = simultaneous_specificity_test(
            tgt, {"r0": riv0}, k_arr, block_ids, mode="panel_restricted", alpha=alpha, n_boot=n_boot, seed=seed
        )
        # Recompute exact reference Studentized bound using q_{1-alpha}
        rng_ref = np.random.default_rng(seed)
        w_ref = rng_ref.multinomial(n_blocks, np.full(n_blocks, 1.0 / n_blocks), size=n_boot).astype(np.float64)
        den_ref = w_ref @ k_arr
        delta_obs_ref = float(np.mean(tgt) - np.mean(riv0))
        delta_boot_ref = (w_ref @ (tgt - riv0)) / den_ref
        se_ref = float(np.std(delta_boot_ref, ddof=1))
        q_ref = float(np.quantile((delta_boot_ref - delta_obs_ref) / se_ref, 1.0 - alpha))
        expected_lo_stud = delta_obs_ref - q_ref * se_ref

        self.assertLess(spec_1.lower_bound_studentized, spec_1.observed_margin)
        self.assertLessEqual(spec_1.lower_bound_studentized, 0.0)
        self.assertAlmostEqual(spec_1.lower_bound_studentized, expected_lo_stud, places=12)

        # 2. 15 noisy rivals: simultaneous max_f z_f strictly tighter than single-rival quantile z[:, 0]
        rivals_15 = {f"r{j:02d}": rng.normal(0.0, 0.25, size=n_blocks) for j in range(15)}
        spec_15 = simultaneous_specificity_test(
            tgt, rivals_15, k_arr, block_ids, mode="panel_restricted", alpha=alpha, n_boot=n_boot, seed=seed
        )
        # Compute non-simultaneous bound using only rival 0's standardized draws
        rng_ref2 = np.random.default_rng(seed)
        w_ref2 = rng_ref2.multinomial(n_blocks, np.full(n_blocks, 1.0 / n_blocks), size=n_boot).astype(np.float64)
        den_ref2 = w_ref2 @ k_arr
        r_mat = np.column_stack([rivals_15[f"r{j:02d}"] for j in range(15)])
        d_obs_15 = float(np.mean(tgt)) - np.mean(r_mat, axis=0)
        d_boot_15 = ((w_ref2 @ tgt)[:, None] - (w_ref2 @ r_mat)) / den_ref2[:, None]
        se_15 = np.std(d_boot_15, axis=0, ddof=1)
        q_single_col0 = float(np.quantile((d_boot_15[:, 0] - d_obs_15[0]) / se_15[0], 1.0 - alpha))
        non_sim_bound = float(np.min(d_obs_15 - q_single_col0 * se_15))
        self.assertLess(spec_15.lower_bound_studentized, non_sim_bound - 1e-2)

    def test_mutation_kill_hotelling_2d_cutoff(self) -> None:
        # Kills `hotelling_to_t` in mut.py: choose 2-D point with chi2(1) < t2 < Hotelling(2, 30)
        df = 30
        alpha = 0.05
        expected_crit = float((2.0 * df / (df - 1.0)) * f_dist.ppf(1.0 - alpha, 2, df - 1))
        # chi2(1).ppf(0.95) ~= 3.8415, expected_crit ~= 6.8856 -> t2 = 4.84 sits strictly between
        theta = np.array([2.2, 0.0], dtype=np.float64)
        reg = joint_signed_confidence_region(theta, np.eye(2), alpha=alpha, df=df)
        self.assertTrue(reg.valid)
        self.assertTrue(reg.contains_zero)
        self.assertIsNone(reg.direction)
        self.assertAlmostEqual(reg.crit_sq, expected_crit, places=12)

    def test_mutation_kill_oof_sign_flip_block_clustering(self) -> None:
        # Kills `oof_flip_unclustered` in mut.py: shared-block null into paired_oof_two_way_inference
        rng = np.random.default_rng(2401)
        n_blocks = 20
        sets_per_block = 10
        n_sets = n_blocks * sets_per_block
        block_ids = [f"B{b:02d}" for b in range(n_blocks) for _ in range(sets_per_block)]
        plant_ids = [f"P{i % 24:02d}" for i in range(n_sets)]
        b_eff = rng.normal(0.0, 1.0, size=n_blocks)
        # Shift blocks slightly so mean is nonzero at set-level (200 sets) but insignificant at 20-block level
        b_eff = b_eff - np.mean(b_eff) + 0.35 * float(np.std(b_eff, ddof=1))
        d_vals = np.array(
            [b_eff[i // sets_per_block] + 0.01 * rng.normal() for i in range(n_sets)],
            dtype=np.float64,
        )
        inf = paired_oof_two_way_inference(
            d_vals, np.ones(n_sets), plant_ids, block_ids, n_resamples=600, seed=42
        )
        self.assertEqual(inf.block_sign_flip.n_clusters, n_blocks)
        self.assertGreater(inf.block_sign_flip.p_value, 0.05)

    def test_mutation_kill_model3_penalty_applied(self) -> None:
        # Kills `model3_penalty_ignored` in mut.py: noisy high-dim X_pos must respond strongly to l2_pos
        rng = np.random.default_rng(2501)
        ds, X_nuis, Z_tgt, _, contigs, coords, block_ids, _, linkage_ids = (
            self._build_genomic_panel(seed=2502, n_plants=24, n_blocks=30, beta_target=0.0)
        )
        X_pos_noisy = rng.normal(size=(ds.n_candidates, 24))
        folds = assign_buffered_block_folds(
            contigs, coords, block_ids, n_folds=5, buffer_bp=260_000.0, linkage_ids=linkage_ids
        )
        kw = dict(
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            linkage_ids=linkage_ids,
            buffer_bp=260_000.0,
            l2_nuisance_grid=(0.1,),
        )
        cv_hi = run_three_model_cv(ds, X_nuis, Z_tgt, X_pos_noisy, folds, l2_pos_grid=(1000.0,), **kw)
        cv_lo = run_three_model_cv(ds, X_nuis, Z_tgt, X_pos_noisy, folds, l2_pos_grid=(0.01,), **kw)
        self.assertGreater(float(np.max(np.abs(cv_hi.oof_ll_m3 - cv_lo.oof_ll_m3))), 1e-2)
        # Heavy ridge suppresses overfitting to 24 pure-noise columns better than tiny ridge
        self.assertGreater(cv_hi.delta_ll_per_event_m3_vs_m1, cv_lo.delta_ll_per_event_m3_vs_m1 + 0.01)

    def test_mutation_kill_interaction_per_freq_main_refit(self) -> None:
        # Kills `interaction_no_main_refit` in mut.py: strong main effect (beta_main=1.2),
        # zero true interaction, tissue-gated Z_int correlated with Z_main!
        rng = np.random.default_rng(2601)
        n_sets = 140
        sizes = np.full(n_sets, 10, dtype=np.int64)
        n_cand = int(np.sum(sizes))
        X = rng.normal(size=(n_cand, 2))
        Z_main = rng.normal(size=(n_cand, 1))
        tissue_flag = np.repeat((np.arange(n_sets) % 2).astype(np.float64), 10)[:, None]
        Z_int = Z_main * tissue_flag
        eta_true = X @ np.array([0.5, -0.4]) + 1.2 * Z_main[:, 0]
        y = np.zeros(n_cand, dtype=np.int64)
        for s in range(n_sets):
            sl = slice(s * 10, (s + 1) * 10)
            y[sl] = _sample_conditional_bernoulli_subset(rng, eta_true[sl], 1)
        ds = build_choice_dataset(y, sizes)

        int_res, int_null = scan_interaction_with_per_freq_main_effect(
            ds, X, 1.0 / 10.3, Z_main, Z_int
        )
        self.assertEqual(int_null.coef.size, X.shape[1] + Z_main.shape[1])
        self.assertLess(int_res.score_stat_model, 10.0)
        self.assertGreater(int_res.p_value_model, 0.01)

    def test_mutation_kill_least_retained_info_vs_separate_minima(self) -> None:
        # Kills `separate_minima_ratio` in mut.py:
        # Z = [10*X0 + 0.5*e1, 0.2*e2] has min(eig(I_res))/min(eig(I_zz)) ~= 1.0,
        # whereas true generalized lambda_min(I_res, I_zz) ~= 0.0025!
        ds, X, _ = self._make_synthetic_dataset_simple(seed=2701, n_sets=80)
        rng = np.random.default_rng(2702)
        e1 = rng.normal(size=ds.n_candidates)
        e2 = rng.normal(size=ds.n_candidates)
        Z2 = np.column_stack([10.0 * X[:, 0] + 0.5 * e1, 0.2 * e2])
        null_fit = fit_conditional_choice(ds, X, family="bernoulli", l2_penalty=0.0)
        res2 = FitNullOnceScanner(null_fit).scan_frequency(1.0 / 10.3, Z2)
        ref_lam = float(eigh(res2.residual_info, res2.raw_info, eigvals_only=True)[0])
        self.assertLess(abs(res2.least_retained_info_fraction - ref_lam), 1e-12)
        self.assertLess(res2.least_retained_info_fraction, 0.02)

    # -----------------------------------------------------------------------
    # Pass 40 Steers 182, 190, 191: Kish effective plants, uneven-plant null,
    # LOPO empty-plant exclusion, and mut2.py mutation-killing tests
    # -----------------------------------------------------------------------

    def test_kish_effective_plants_and_imbalance_warning(self) -> None:
        # Steer 182: verify Kish effective count (sum w_g)^2 / sum(w_g^2) & imbalance warnings
        self.assertAlmostEqual(compute_kish_effective_count([10.0] * 24), 24.0, places=12)
        self.assertAlmostEqual(compute_kish_effective_count([100.0, 0.0, 0.0]), 1.0, places=12)

        # Balanced 24 plants -> no warning; backward-compatible 2-tuple unpacking preserved
        p_bal = [f"P{i % 24:02d}" for i in range(240)]
        pol_bal = enforce_group_count_policy(p_bal, mode="population")
        n_bal, w_bal = pol_bal
        self.assertEqual(n_bal, 24)
        self.assertEqual(pol_bal.n_plants, 24)
        self.assertAlmostEqual(pol_bal.n_plants_eff, 24.0, places=12)
        self.assertIsNone(w_bal)
        self.assertIsNone(pol_bal.plant_imbalance_warning)

        # Opus lopo.py uneven case: 6 plants with 100 events + 14 plants with 1 event each
        p_unb = np.r_[np.repeat(np.arange(6), 100), np.arange(6, 20)]
        expected_kish = (614.0 ** 2) / (6.0 * (100.0 ** 2) + 14.0 * (1.0 ** 2))
        pol_unb = enforce_group_count_policy(p_unb, mode="population")
        self.assertEqual(pol_unb.n_plants, 20)
        self.assertAlmostEqual(pol_unb.n_plants_eff, expected_kish, places=10)
        self.assertIsNotNone(pol_unb.plant_imbalance_warning)
        self.assertIsNotNone(pol_unb.warning)

        # Ratio trigger (< 0.5 * n_plants even when n_plants_eff >= 15.0):
        # 40 plants where 10 plants have 100 events and 30 have 1 event -> n_eff ~= 10.6;
        # use 40 plants where 16 plants have 100 events and 24 have 1 event -> n_eff ~= 16.48 < 20.0
        p_ratio = np.r_[np.repeat(np.arange(16), 100), np.arange(16, 40)]
        pol_ratio = enforce_group_count_policy(p_ratio, mode="population")
        self.assertEqual(pol_ratio.n_plants, 40)
        self.assertGreater(pol_ratio.n_plants_eff, 15.0)
        self.assertLess(pol_ratio.n_plants_eff, 20.0)
        self.assertIsNotNone(pol_ratio.plant_imbalance_warning)

        # Weighted by informative events k_per_set in paired_oof_two_way_inference & specificity
        rng = np.random.default_rng(2801)
        n_sets = p_unb.size
        k_wt = np.where(p_unb < 6, 2.0, 1.0)
        expected_kish_w = ((6.0 * 200.0 + 14.0) ** 2) / (6.0 * (200.0 ** 2) + 14.0)
        vals = rng.normal(0.1, 0.3, size=n_sets)
        blocks = np.arange(n_sets) // 2
        oof = paired_oof_two_way_inference(
            vals, k_wt, p_unb, blocks, mode="population", n_resamples=200, seed=19
        )
        self.assertEqual(oof.n_plants, 20)
        self.assertAlmostEqual(oof.n_plants_eff, expected_kish_w, places=10)
        self.assertAlmostEqual(oof.sandwich.n_plants_eff, expected_kish_w, places=10)
        self.assertIsNotNone(oof.plant_imbalance_warning)

        spec = simultaneous_specificity_test(
            vals, {"r0": np.zeros(n_sets)}, k_wt, blocks, plant_ids=p_unb, mode="population", n_boot=200, seed=19
        )
        self.assertEqual(spec.n_plants, 20)
        self.assertAlmostEqual(spec.n_plants_eff or 0.0, expected_kish_w, places=10)
        self.assertIsNotNone(spec.plant_imbalance_warning)

    def test_paired_oof_uneven_plant_null_direction_calibration(self) -> None:
        # Steer 182: under severe plant-size imbalance (1/rank^2 weights, G=24, true mean 0),
        # two-way CGM alone falsely assigns a positive direction ~21.6% of the time (nominal 2.5%).
        # Requiring independent plant sign-flip agreement in mode="population" must keep the
        # false-positive direction rate calibrated and flag direction_blocked_by_plant_flip!
        rng = np.random.default_rng(2802)
        G, S, B, R = 24, 600, 120, 200
        w = (np.arange(G) + 1.0) ** -2.0
        w /= np.sum(w)
        blocks = np.arange(S) % B
        k_ones = np.ones(S, dtype=np.float64)

        fp_pos_dir = 0
        blocked_count = 0
        for rep in range(R):
            p = rng.choice(G, size=S, p=w)
            p[:G] = np.arange(G)
            x = rng.normal(0.0, 0.5, size=G)[p] + rng.normal(0.0, 1.0, size=S)
            res = paired_oof_two_way_inference(
                x, k_ones, p, blocks, mode="population", alpha=0.05, n_resamples=200, seed=rep
            )
            self.assertLess(res.n_plants_eff, 10.0)
            self.assertIsNotNone(res.plant_imbalance_warning)
            if res.direction_blocked_by_plant_flip:
                blocked_count += 1
                self.assertIsNone(res.signed_region_2way.direction)
            if res.signed_region_2way.direction == 1.0:
                fp_pos_dir += 1
                self.assertLessEqual(res.plant_sign_flip.p_value, 0.05)
                self.assertEqual(res.plant_sign_flip.observed_sign, 1)

        # Unblocked CGM produces ~43/200 (~21.6%) false positive directions; gated rate must stay calibrated!
        self.assertGreater(blocked_count, 10)
        self.assertLessEqual(fp_pos_dir / float(R), 0.06)

        # Positive control: consistent positive effect across all 24 plants MUST still assign direction == +1.0
        p_pos = np.arange(S) % G
        x_pos = 0.6 + rng.normal(0.0, 0.15, size=G)[p_pos] + rng.normal(0.0, 0.2, size=S)
        res_pos = paired_oof_two_way_inference(
            x_pos, k_ones, p_pos, blocks, mode="population", alpha=0.05, n_resamples=400, seed=7
        )
        self.assertFalse(res_pos.direction_blocked_by_plant_flip)
        self.assertEqual(res_pos.signed_region_2way.direction, 1.0)

        # Negative control: consistent negative effect assigns direction == -1.0
        res_neg = paired_oof_two_way_inference(
            -x_pos, k_ones, p_pos, blocks, mode="population", alpha=0.05, n_resamples=400, seed=7
        )
        self.assertFalse(res_neg.direction_blocked_by_plant_flip)
        self.assertEqual(res_neg.signed_region_2way.direction, -1.0)

    def test_lopo_excludes_empty_plants_from_summaries(self) -> None:
        # Steer 191: replicate Opus's lopo.py case (6 informative positive plants out of 24;
        # 18 plants have only uninformative k == m sets). Empty plants MUST be excluded from
        # fraction_plants_positive, min, median, and max summaries!
        rng = np.random.default_rng(3)
        S, m = 360, 8
        z = rng.normal(size=S * m)
        eta = 1.0 * z
        y = np.zeros(S * m, dtype=np.int64)
        p = np.arange(S) % 24
        for s in range(S):
            if p[s] < 6:
                y[s * m + int(np.argmax(eta[s * m : (s + 1) * m] + rng.gumbel(size=m)))] = 1
            else:
                y[s * m : (s + 1) * m] = 1  # k == m: uninformative
        ds = build_choice_dataset(y, [m] * S)
        r = run_leave_one_plant_out_stability(
            ds, rng.normal(size=(S * m, 1)), z[:, None], [f"P{i:02d}" for i in p]
        )
        self.assertEqual(r.n_plants_total, 24)
        self.assertEqual(r.n_plants_informative, 6)
        self.assertEqual(r.n_plants_empty, 18)
        self.assertEqual(r.n_plants, 6)
        self.assertAlmostEqual(r.n_plants_eff, 6.0, places=12)
        self.assertIsNotNone(r.plant_imbalance_warning)
        self.assertEqual(int(np.sum(r.per_plant_informative)), 6)

        active_dll = r.per_plant_delta_ll_per_event[r.per_plant_events > 0]
        self.assertAlmostEqual(r.fraction_plants_positive, 1.0, places=12)
        self.assertGreater(r.min_plant_delta_ll_per_event, 0.0)
        self.assertGreater(r.median_plant_delta_ll_per_event, 0.1)
        self.assertAlmostEqual(r.min_plant_delta_ll_per_event, float(np.min(active_dll)), places=15)
        self.assertAlmostEqual(r.median_plant_delta_ll_per_event, float(np.median(active_dll)), places=15)
        self.assertAlmostEqual(r.max_plant_delta_ll_per_event, float(np.max(active_dll)), places=15)

    def test_mutation_kill_specificity_population_each_gate_independently(self) -> None:
        # Steer 190: kills `drop_plant_bootstrap` alone AND `drop_cgm_bounds` alone in mut2.py.
        # 1) Single dominant plant P0 drives apparent margin (+0.30 across 400 sets) while
        #    plants P01..P23 (2 sets each) have negative margin (-0.05).
        #    Both block bootstrap AND two-way CGM pass, while plant bootstrap FAILS (~37% of
        #    plant resamples omit P0)! Kills `drop_plant_bootstrap`.
        rng = np.random.default_rng(2901)
        p_dom = np.r_[np.zeros(400, dtype=np.int64), np.repeat(np.arange(1, 24, dtype=np.int64), 2)]
        n1 = p_dom.size
        b_dom = np.arange(n1) % 200
        k1 = np.ones(n1, dtype=np.float64)
        riv1 = np.where(p_dom == 0, 0.20, 0.50) + rng.normal(0.0, 0.005, size=n1)
        tgt1 = np.where(p_dom == 0, 0.50, 0.45) + rng.normal(0.0, 0.005, size=n1)
        spec_dom = simultaneous_specificity_test(
            tgt1, {"r0": riv1}, k1, b_dom, plant_ids=p_dom, mode="population", n_boot=600, seed=42
        )
        self.assertGreater(spec_dom.lower_bound_percentile_block, 0.0)
        self.assertGreater(spec_dom.lower_bound_studentized_block, 0.0)
        self.assertGreater(spec_dom.lower_bound_cgm_margin or -1.0, 0.0)
        self.assertGreater(spec_dom.lower_bound_cgm_target_two_sided or -1.0, 0.0)
        self.assertLessEqual(spec_dom.lower_bound_percentile_plant or 1.0, 0.0)
        self.assertFalse(spec_dom.passes_specificity)

        # 2) Balanced 20 x 20 plant-by-block table with additive variance delta_{g,b} = mu + u_g + v_b
        #    where 1-way block bootstrap passes AND 1-way plant bootstrap passes, but two-way CGM
        #    captures BOTH variances simultaneously (V_2way ~= V_p + V_b ~= 2 * V_p) so CGM fails!
        #    Kills `drop_cgm_bounds`.
        G, B = 20, 20
        u = np.array([1.0 if g < G // 2 else -1.0 for g in range(G)], dtype=np.float64)
        v = np.array([1.0 if b < B // 2 else -1.0 for b in range(B)], dtype=np.float64)
        # SE_p = SE_b = 1 / sqrt(19) ~= 0.2294; SE_2way ~= sqrt(2/19) ~= 0.3244.
        # Choose mu = 0.52 -> mu/SE_p ~= 2.27 (passes 1-way bootstraps), mu/SE_2way ~= 1.60 < t_{19,0.95}=1.729!
        mu = 0.52
        p2, b2, delta2 = [], [], []
        for g in range(G):
            for b in range(B):
                p2.append(f"P{g:02d}")
                b2.append(f"B{b:02d}")
                delta2.append(mu + u[g] + v[b])
        delta2_arr = np.array(delta2, dtype=np.float64)
        # Keep target gain itself strongly positive with low variance so only margin CGM fails
        tgt2 = np.full(G * B, 5.0, dtype=np.float64)
        riv2 = tgt2 - delta2_arr
        spec_cgm = simultaneous_specificity_test(
            tgt2, {"r0": riv2}, np.ones(G * B), b2, plant_ids=p2, mode="population", n_boot=1200, seed=17
        )
        self.assertGreater(spec_cgm.lower_bound_percentile_block, 0.0)
        self.assertGreater(spec_cgm.lower_bound_studentized_block, 0.0)
        self.assertGreater(spec_cgm.lower_bound_percentile_plant or -1.0, 0.0)
        self.assertGreater(spec_cgm.lower_bound_studentized_plant or -1.0, 0.0)
        self.assertGreater(spec_cgm.lower_bound_cgm_target_two_sided or -1.0, 0.0)
        self.assertLessEqual(spec_cgm.lower_bound_cgm_margin or 1.0, 0.0)
        self.assertFalse(spec_cgm.passes_specificity)

    def test_mutation_kill_cgm_specificity_rivals_df_and_neg_var(self) -> None:
        # Steer 190: kills `cgm_spec_first_rival_only`, `cgm_spec_df_max`, and `cgm_spec_neg_var_passes`.
        # 1) Two rivals: r0 weak (+0.50 margin), r1 stronger than target (-0.20 margin).
        #    CGM margin lower bound must take min across ALL rivals, not lb_rivals[0]!
        rng = np.random.default_rng(2902)
        G, B = 20, 200
        n_sets = B
        p_ids = [f"P{i % G:02d}" for i in range(n_sets)]
        b_ids = [f"B{i:03d}" for i in range(n_sets)]
        k_ones = np.ones(n_sets, dtype=np.float64)
        tgt = np.full(n_sets, 0.50) + rng.normal(0.0, 0.02, size=n_sets)
        rivals_2 = {
            "r0_weak": np.full(n_sets, 0.00) + rng.normal(0.0, 0.02, size=n_sets),
            "r1_strong": np.full(n_sets, 0.70) + rng.normal(0.0, 0.02, size=n_sets),
        }
        spec_2 = simultaneous_specificity_test(
            tgt, rivals_2, k_ones, b_ids, plant_ids=p_ids, mode="population", n_boot=300, seed=5
        )
        self.assertLess(spec_2.lower_bound_cgm_margin or 0.0, -0.10)
        self.assertFalse(spec_2.passes_specificity)

        # 2) Asymmetric n_p=20 << n_b=200: df_eff MUST be min(20, 200)-1 = 19, NOT max-1 = 199!
        #    Construct exact plant-level margin with CGM t-stat == 1.69, strictly between
        #    t_{199, 0.95} ~= 1.6525 and t_{19, 0.95} ~= 1.7291!
        u_p = np.array([1.0 if g < G // 2 else -1.0 for g in range(G)], dtype=np.float64)
        # 10 blocks per plant; each cell has 1 set -> v_b == v_c -> v_2way == v_p == 1 / 19!
        se_exact = float(np.sqrt(1.0 / float(G - 1)))
        mu_boundary = 1.69 * se_exact
        delta_df = np.array([mu_boundary + u_p[i % G] for i in range(n_sets)], dtype=np.float64)
        tgt_df = np.full(n_sets, 5.0)
        riv_df = tgt_df - delta_df
        spec_df = simultaneous_specificity_test(
            tgt_df, {"r0": riv_df}, k_ones, b_ids, plant_ids=p_ids, mode="population", n_boot=300, seed=6
        )
        expected_lb_19 = mu_boundary - float(t_dist.ppf(0.95, df=19)) * se_exact
        self.assertAlmostEqual(spec_df.lower_bound_cgm_margin or 0.0, expected_lb_19, places=12)
        self.assertLess(spec_df.lower_bound_cgm_margin or 1.0, 0.0)
        self.assertFalse(spec_df.passes_specificity)

        # 3) Negative two-way CGM variance (checkerboard G=20 x B=20 with positive observed margin):
        #    V_plant == 0, V_block == 0, V_cell > 0 => V_2way < 0 => lb_rivals MUST be -inf, NEVER delta_obs!
        p_cb, b_cb, delta_cb = [], [], []
        for g in range(20):
            for b in range(20):
                p_cb.append(f"P{g:02d}")
                b_cb.append(f"B{b:02d}")
                delta_cb.append(0.15 + (1.0 if ((g + b) % 2 == 0) else -1.0))
        tgt_cb = np.full(400, 1.0)
        riv_cb = tgt_cb - np.array(delta_cb, dtype=np.float64)
        spec_cb = simultaneous_specificity_test(
            tgt_cb, {"r0": riv_cb}, np.ones(400), b_cb, plant_ids=p_cb, mode="population", n_boot=300, seed=7
        )
        self.assertTrue(
            spec_cb.lower_bound_cgm_margin is not None
            and math.isinf(spec_cb.lower_bound_cgm_margin)
            and spec_cb.lower_bound_cgm_margin < 0.0
        )
        self.assertFalse(spec_cb.passes_specificity)

    def test_mutation_kill_percentile_bound_reselects_rival_in_panel_mode(self) -> None:
        # Steer 190: kills `block_ids_boot_no_reselect_plant` (frozen rival in percentile bound)
        # explicitly in mode="panel_restricted"!
        rng = np.random.default_rng(2903)
        n_blocks = 60
        block_ids = [f"B{i:03d}" for i in range(n_blocks)]
        k_ones = np.ones(n_blocks, dtype=np.float64)
        tgt = np.full(n_blocks, 0.10, dtype=np.float64)
        # 10 independent rivals each centered at exactly 0.056 (observed margin +0.044 vs every rival)
        rivals = {}
        r_cols = []
        for j in range(10):
            noise = rng.normal(0.0, 0.15, size=n_blocks)
            noise = noise - np.mean(noise)
            col = 0.056 + noise
            rivals[f"r{j:02d}"] = col
            r_cols.append(col)
        r_mat = np.column_stack(r_cols)

        alpha = 0.05
        n_boot = 2000
        seed = 2904
        spec = simultaneous_specificity_test(
            tgt, rivals, k_ones, block_ids, mode="panel_restricted", alpha=alpha, n_boot=n_boot, seed=seed
        )

        # Recompute exact shared bootstrap draws to contrast fixed-rival vs true in-resample max
        rng_ref = np.random.default_rng(seed)
        w_boot = rng_ref.multinomial(n_blocks, np.full(n_blocks, 1.0 / n_blocks), size=n_boot).astype(np.float64)
        den_boot = w_boot @ k_ones
        tgt_boot = (w_boot @ tgt) / den_boot
        riv_boot = (w_boot @ r_mat) / den_boot[:, None]
        best_idx = int(np.argmax(np.mean(r_mat, axis=0)))

        fixed_rival_lo_pct = float(np.quantile(tgt_boot - riv_boot[:, best_idx], alpha))
        true_simult_lo_pct = float(np.quantile(tgt_boot - np.max(riv_boot, axis=1), alpha))

        # Fixed-rival bound would WRONGLY pass (> 0), whereas true in-resample rival re-selection fails (< 0)!
        self.assertGreater(fixed_rival_lo_pct, 0.002)
        self.assertLess(true_simult_lo_pct, -0.002)
        self.assertAlmostEqual(spec.lower_bound_percentile_block, true_simult_lo_pct, places=12)
        self.assertAlmostEqual(spec.lower_bound_percentile, true_simult_lo_pct, places=12)
        self.assertFalse(spec.passes_specificity)
        self.assertEqual(spec.verdict, "panel_period_unresolved")

    def test_mutation_kill_oof_cgm_residual_centering(self) -> None:
        # Steer 190: kills `oof_cgm_center_mean` in mut2.py.
        # Large constant gain (2.0) + tiny noise (0.02): centered linearization residuals
        # (d - theta_hat * k) / tot_k yield tiny SE (< 0.02), whereas uncentered d / tot_k
        # inflates CGM SE by >25x (> 0.50)!
        rng = np.random.default_rng(2905)
        G, B = 24, 24
        p_ids, b_ids = [], []
        for g in range(G):
            for b in range(B):
                p_ids.append(f"P{g:02d}")
                b_ids.append(f"B{b:02d}")
        n_sets = G * B
        d_vals = 2.0 + rng.normal(0.0, 0.02, size=n_sets)
        k_ones = np.ones(n_sets, dtype=np.float64)

        inf = paired_oof_two_way_inference(
            d_vals, k_ones, p_ids, b_ids, mode="population", n_resamples=300, seed=13
        )
        # Exact reference centered CGM variance
        tot_k = float(np.sum(k_ones))
        theta_hat = float(np.sum(d_vals) / tot_k)
        infl_ref = (d_vals - theta_hat * k_ones) / tot_k
        sw_ref = two_way_sandwich_covariance(infl_ref, p_ids, b_ids, center=False)
        se_ref = float(np.sqrt(float(sw_ref.V_2way_raw[0, 0])))

        self.assertIsNotNone(inf.se_2way_raw)
        self.assertAlmostEqual(inf.se_2way_raw or 0.0, se_ref, places=12)
        self.assertLess(inf.se_2way_raw or 1.0, 0.02)
        self.assertEqual(inf.signed_region_2way.direction, 1.0)

    # -----------------------------------------------------------------------
    # Pass 41 Steer 210 (Carbon N5): Zero-weight P_mat consistency & remaining
    # 2 Pass-40 mutation-killing tests
    # -----------------------------------------------------------------------

    def test_two_way_sandwich_drops_zero_weight_plants_consistently(self) -> None:
        # Steer 210: direct two_way_sandwich_covariance call with a zero-weight plant
        # (via event_weights OR non-negative center_weights) without informative_mask
        # MUST drop zero-weight rows from P_mat/B_mat/C_mat as well as n_plants!
        rng = np.random.default_rng(3001)
        n_pos = 120
        p_pos = [f"P{i % 20:02d}" for i in range(n_pos)]
        b_pos = [f"B{i % 30:02d}" for i in range(n_pos)]
        vals_pos = rng.normal(0.0, 0.5, size=(n_pos, 2))
        ew_pos = rng.uniform(1.0, 3.0, size=n_pos)

        # Append 6 rows for a 21st plant P20 with weight == 0.0 and huge adversarial residuals
        p_all = p_pos + ["P20_ZERO"] * 6
        b_all = b_pos + [f"B_ZERO_{j}" for j in range(6)]
        vals_all = np.vstack([vals_pos, np.full((6, 2), 100.0, dtype=np.float64)])
        ew_all = np.concatenate([ew_pos, np.zeros(6, dtype=np.float64)])

        ref = two_way_sandwich_covariance(
            vals_pos, p_pos, b_pos, mode="population", center=True, center_weights=ew_pos, event_weights=ew_pos
        )
        got_ew = two_way_sandwich_covariance(
            vals_all, p_all, b_all, mode="population", center=True, center_weights=ew_all, event_weights=ew_all
        )
        got_cw = two_way_sandwich_covariance(
            vals_all, p_all, b_all, mode="population", center=True, center_weights=ew_all
        )
        for got in (got_ew, got_cw):
            self.assertEqual(got.n_sets, ref.n_sets)
            self.assertEqual(got.n_plants, 20)
            self.assertEqual(got.n_blocks, ref.n_blocks)
            self.assertEqual(got.n_cells, ref.n_cells)
            self.assertAlmostEqual(got.n_plants_eff, ref.n_plants_eff, places=14)
            self.assertTrue(np.array_equal(got.V_plant, ref.V_plant))
            self.assertTrue(np.array_equal(got.V_block, ref.V_block))
            self.assertTrue(np.array_equal(got.V_cell, ref.V_cell))
            self.assertTrue(np.array_equal(got.V_2way_raw, ref.V_2way_raw))

        # 19 positive-weight plants + 1 zero-weight plant MUST be refused in population mode
        p_19 = [f"P{i % 19:02d}" for i in range(95)] + ["P19_ZERO"] * 5
        b_19 = [f"B{i % 25:02d}" for i in range(100)]
        v_19 = rng.normal(0.0, 0.5, size=(100, 1))
        w_19 = np.concatenate([np.ones(95, dtype=np.float64), np.zeros(5, dtype=np.float64)])
        with self.assertRaises(ValueError):
            two_way_sandwich_covariance(v_19, p_19, b_19, mode="population", event_weights=w_19)

    def test_mutation_kill_oof_plant_flip_gate_not_applied_in_panel_mode(self) -> None:
        # Steer 210: kills Carbon mutant `new_oof_gate_applies_to_panel_mode_too`.
        # With G = 4 plants in mode="panel_restricted", the exact plant Rademacher floor is
        # 2^(-(4-1)) = 0.125 > alpha = 0.05, so plant_sign_flip.p_value can NEVER be <= 0.05.
        # In panel_restricted mode, the population-only plant-flip direction gate must NOT
        # withhold a clear positive two-way signed direction!
        rng = np.random.default_rng(3002)
        G, B = 4, 40
        p_ids, b_ids = [], []
        for g in range(G):
            for b in range(B):
                p_ids.append(f"P{g:02d}")
                b_ids.append(f"B{b:02d}")
        n_sets = G * B
        d_vals = 1.0 + rng.normal(0.0, 0.05, size=n_sets)
        k_ones = np.ones(n_sets, dtype=np.float64)

        res = paired_oof_two_way_inference(
            d_vals, k_ones, p_ids, b_ids, mode="panel_restricted", alpha=0.05, n_resamples=300, seed=11
        )
        self.assertEqual(res.n_plants, 4)
        self.assertGreater(res.plant_sign_flip.p_value, 0.05)
        self.assertFalse(res.direction_blocked_by_plant_flip)
        self.assertFalse(res.signed_region_2way.contains_zero)
        self.assertEqual(res.signed_region_2way.direction, 1.0)

    def test_mutation_kill_lopo_max_excludes_empty_plants_when_all_active_negative(self) -> None:
        # Steer 210: kills Carbon mutant `new_lopo_max_includes_empty`.
        # Construct 6 active plants split 3 (+Z) vs 3 (-Z) alongside 18 empty (k == m) plants:
        # leaving out any +Z plant leaves 2 (+Z) vs 3 (-Z) in training (negative slope -> negative
        # OOF delta_ll on the held-out +Z plant), and symmetrically for any -Z plant!
        # Every active plant therefore has strictly negative delta_ll < 0 while all 18 empty
        # plants store 0.0; max_plant_delta_ll_per_event MUST be strictly < 0.0 (not 0.0)!
        rng = np.random.default_rng(3003)
        S, m = 480, 8
        z = rng.normal(size=S * m)
        x_nuis = rng.normal(size=(S * m, 1))
        y = np.zeros(S * m, dtype=np.int64)
        p = np.arange(S) % 24
        for s in range(S):
            sl = slice(s * m, (s + 1) * m)
            if p[s] < 6:
                sgn = 1.0 if p[s] < 3 else -1.0
                eta = sgn * 2.0 * z[sl]
                y[s * m + int(np.argmax(eta + rng.gumbel(size=m)))] = 1
            else:
                y[sl] = 1  # k == m: uninformative empty plant
        ds = build_choice_dataset(y, [m] * S)
        r = run_leave_one_plant_out_stability(
            ds, x_nuis, z[:, None], [f"P{i:02d}" for i in p]
        )
        self.assertEqual(r.n_plants_total, 24)
        self.assertEqual(r.n_plants_informative, 6)
        self.assertEqual(r.n_plants_empty, 18)
        active_dll = r.per_plant_delta_ll_per_event[r.per_plant_informative]
        self.assertTrue(np.all(active_dll < 0.0))
        self.assertAlmostEqual(r.fraction_plants_positive, 0.0, places=12)
        self.assertLess(r.max_plant_delta_ll_per_event, 0.0)
        self.assertAlmostEqual(r.max_plant_delta_ll_per_event, float(np.max(active_dll)), places=15)

    def _make_synthetic_dataset_simple(self, seed: int, n_sets: int):
        rng = np.random.default_rng(seed)
        sizes = rng.integers(8, 14, size=n_sets)
        n_cand = int(np.sum(sizes))
        X = rng.normal(size=(n_cand, 2))
        eta = X @ np.array([0.6, -0.4])
        y = np.zeros(n_cand, dtype=np.int64)
        off = 0
        for m in sizes:
            sl = slice(off, off + m)
            y[sl] = _sample_conditional_bernoulli_subset(rng, eta[sl], 1)
            off += m
        return build_choice_dataset(y, sizes), X, None


def run_verification_summary() -> dict[str, float | int | str]:
    """Run deterministic quantitative parity & timing summary for `docs/tol_choice_likelihood_spec.md`."""
    import json
    import resource
    import time

    rng = np.random.default_rng(101)
    max_ll_err = 0.0
    max_pi_err = 0.0
    max_w_err = 0.0
    configs = [
        (4, 1), (5, 2), (7, 3), (10, 4), (12, 5), (14, 5),
        (10, 7), (10, 8), (10, 9), (12, 8),
    ]
    for m, k in configs:
        eta = rng.normal(0.0, 1.6, size=m)
        y = np.zeros(m, dtype=np.int64)
        y[rng.choice(m, size=k, replace=False)] = 1
        Z = rng.normal(size=(m, 4))
        ll_r, pi_r, cov_r = _exhaustive_conditional_bernoulli(eta, y)
        st = conditional_bernoulli_state(eta, y)
        max_ll_err = max(max_ll_err, abs(st.loglik - ll_r))
        max_pi_err = max(max_pi_err, float(np.max(np.abs(st.pi - pi_r))))
        max_w_err = max(max_w_err, float(np.max(np.abs(st.w_matvec(Z) - cov_r @ Z))))

    t0 = time.perf_counter()
    eta_big = rng.normal(0.0, 0.8, size=500)
    y_big = np.zeros(500, dtype=np.int64)
    y_big[[10, 120, 250, 380, 490]] = 1
    Z_big = rng.normal(size=(500, 10))
    st_big = conditional_bernoulli_state(eta_big, y_big)
    _ = st_big.w_matvec(Z_big)
    dt_big_ms = (time.perf_counter() - t0) * 1000.0

    # Boundary score vs refit benchmark near p ~ 0.025
    rng2 = np.random.default_rng(808)
    sizes = rng2.integers(8, 16, size=140)
    n_cand = int(np.sum(sizes))
    X = rng2.normal(size=(n_cand, 2))
    Z = 0.35 * X[:, :1] + np.sqrt(1.0 - 0.35**2) * rng2.normal(size=(n_cand, 1))
    eta_t = X @ np.array([0.7, -0.5]) + 0.22 * Z[:, 0]
    y = np.zeros(n_cand, dtype=np.int64)
    off = 0
    for s_i, m in enumerate(sizes):
        sl = slice(off, off + m)
        y[sl] = _sample_conditional_bernoulli_subset(rng2, eta_t[sl], 1 if s_i % 3 != 0 else 2)
        off += m
    ds = build_choice_dataset(y, sizes)
    nf = fit_conditional_choice(ds, X, l2_penalty=0.0)
    sc = FitNullOnceScanner(nf)
    b = benchmark_score_vs_refit(sc, 1.0 / 10.3, Z, decision_boundary=0.025)

    # Checkerboard negative-eigenvalue two-way sandwich check
    plants_cb, blocks_cb, vals_cb = [], [], []
    for g in range(20):
        for blk in range(20):
            plants_cb.append(f"P{g:02d}")
            blocks_cb.append(f"B{blk:02d}")
            sgn = 1.0 if ((g + blk) % 2 == 0) else -1.0
            vals_cb.append([sgn, -0.5 * sgn])
    tw_cb = two_way_sandwich_covariance(np.array(vals_cb), plants_cb, blocks_cb, center=False)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    summary = {
        "n_exhaustive_configs": len(configs),
        "max_loglik_err": max_ll_err,
        "max_pi_err": max_pi_err,
        "max_w_matvec_err": max_w_err,
        "m500_k5_d10_ms": round(dt_big_ms, 3),
        "boundary_score_stat": round(b.score_stat, 6),
        "boundary_p_score": round(b.p_score, 6),
        "boundary_lrt_stat": round(b.lrt_stat, 6),
        "boundary_p_lrt": round(b.p_lrt, 6),
        "boundary_wald_stat": round(b.wald_stat, 6),
        "boundary_p_wald": round(b.p_wald, 6),
        "boundary_abs_p_diff": round(b.abs_p_diff_score_lrt, 6),
        "boundary_rel_stat_diff": round(b.rel_stat_diff_score_lrt, 6),
        "boundary_or_within_set_sd": round(b.refit_summary.conditional_or_per_within_set_sd, 6),
        "boundary_max_orth_residual": b.score_result.max_orthogonality_residual,
        "boundary_least_retained_info": round(b.score_result.least_retained_info_fraction, 6),
        "checkerboard_min_raw_eig": round(tw_cb.min_raw_eigenvalue, 6),
        "peak_rss_mb": round(rss_mb, 2),
    }
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    import sys

    if "--summary" in sys.argv:
        run_verification_summary()
    else:
        unittest.main()
