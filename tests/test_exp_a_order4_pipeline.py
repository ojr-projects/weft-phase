"""Unit tests for the frozen unified Experiment A Order-4 pipeline.

Verifies Pass 39 Steers 169–174 & O.J.R. 2026-12-28 pre-outcome rulings under `python3 -O`:
  1. Zero AST `assert` statements in `exp_a_order4_pipeline.py`, `tol_guard` DEV-only barrier,
     and hard `Order4ExecutionLockedError` refusal unless an O.J.R.-signed lock file matches.
  2. Exact 4-mask `choice_lab` projectors (`±10` primary 124 steps; `±7/±8/±15` 130/128/114 steps),
     `76` live 1-df off-band rivals (`2.0 bp` structurally zero), protected-base invariance,
     and exact 18-col (and optional 20-col diagnostic) `build_order4_nuisance` parity.
  3. `< 1e-9` parity of warm-started batched streaming conditional-multinomial Newton MLE
     (`fit_order4_null_batch`) vs cold-start Newton AND
     `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`, plus
     exact block-score parity with `FitNullOnceScanner`.
  4. Exact 5-fold buffered CV zero-leakage invariance: scrambling held-out + embargoed folds
     leaves trained `theta_fold`, `P_fold`, and `beta_fold` bit-for-bit identical!
  5. Border-Recovery Gate (`Steer 173 [BLOCKING]`) passing clean true `OR = 1.05` signals
     while catching BOTH symmetric `arm_S` (`beta_L ~ beta_R ~ 0, beta_conc > 0`) AND
     asymmetric 1-border artifacts (`beta_L > 0, beta_R < 0, beta_conc > 0`).
  6. End-to-end 5-gate `evaluate_order4_gates` (`mode="panel_restricted"`, `76` live 1-df
     rivals, 17-plant LOPO, widened Model-3 ridge grid `[1e0..1e6]`, and Col 5 Border Gate).
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy.special import expit, logsumexp

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life import tol_guard as tg
from investigations.tree_of_life.choice_lab import likelihood as clik


def _make_synthetic_pwm(seed: int = 11) -> np.ndarray:
    rng = np.random.default_rng(seed)
    raw = rng.normal(0.0, 0.35, size=(31, 4))
    # Stronger core [-7..+7], modest shoulder ±8..±10, tiny outer ±11..±15
    raw[:5, :] *= 0.10
    raw[26:, :] *= 0.10
    raw[5:8, :] *= 0.40
    raw[23:26, :] *= 0.40
    # Palindrome-symmetrize
    sym = 0.5 * (raw + raw[::-1, ::-1])
    return sym


def _make_synthetic_packed_tiles(
    n_tiles: int,
    n_blocks: int,
    *,
    cands_per_tile: int = 80,
    seed: int = 2026,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate realistic synthetic W22-like packed 646-bp tiles with softmask & imm31."""
    rng = np.random.default_rng(seed)
    bases = rng.integers(0, 4, size=(n_tiles, pipe.SEG_LEN), dtype=np.uint8)
    soft = (rng.random(size=(n_tiles, pipe.SEG_LEN)) < 0.15).astype(np.uint8)
    tile_seq_packed = bases | (soft << np.uint8(3))

    tile_e4_mask = np.zeros((n_tiles, pipe.TILE_BP), dtype=bool)
    for t in range(n_tiles):
        idx = rng.choice(pipe.TILE_BP, size=cands_per_tile, replace=False)
        tile_e4_mask[t, idx] = True

    tile_imm31_mask = rng.random(size=(n_tiles, pipe.TILE_BP)) < 0.85
    tile_block_idx = np.repeat(np.arange(n_blocks, dtype=np.int64), math.ceil(n_tiles / n_blocks))[:n_tiles]
    uniq_blocks = np.arange(n_blocks, dtype=np.int64) * 2  # spaced 200 kb apart on chr10
    return tile_seq_packed, tile_e4_mask, tile_imm31_mask, tile_block_idx, uniq_blocks


def _simulate_draw_from_source(
    source: pipe.StackedTileSource,
    theta_nuis: np.ndarray,
    *,
    z_col: np.ndarray | None = None,
    beta_z: float = 0.0,
    events_per_tile: int = 12,
    n_plants: int = 17,
    seed: int = 7,
) -> pipe.SparseDrawEvents:
    rng = np.random.default_rng(seed)
    t_list: list[np.ndarray] = []
    c_list: list[np.ndarray] = []
    w_list: list[np.ndarray] = []
    p_list: list[np.ndarray] = []

    for t in range(source.n_tiles):
        r0 = int(source.tile_offsets[t])
        r1 = int(source.tile_offsets[t + 1])
        m_t = r1 - r0
        eta = source.X_all[r0:r1] @ theta_nuis
        if z_col is not None and beta_z != 0.0:
            eta = eta + beta_z * z_col[r0:r1]
        probs = np.exp(eta - float(logsumexp(eta)))
        picks = rng.choice(m_t, size=events_per_tile, replace=True, p=probs)
        plants = rng.integers(0, n_plants, size=events_per_tile, dtype=np.int64)
        t_list.append(np.full(events_per_tile, t, dtype=np.int64))
        c_list.append(picks.astype(np.int64))
        w_list.append(np.ones(events_per_tile, dtype=np.float64))
        p_list.append(plants)

    return pipe.SparseDrawEvents(
        tile_idx=np.concatenate(t_list),
        local_cand_idx=np.concatenate(c_list),
        weight=np.concatenate(w_list),
        plant_idx=np.concatenate(p_list),
    )


class TestOrder4GovernanceAndLocks(unittest.TestCase):
    def test_zero_ast_asserts_in_pipeline(self) -> None:
        src_path = Path(pipe.__file__).resolve()
        tree = ast.parse(src_path.read_text(encoding="utf-8"))
        assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        self.assertEqual(len(assert_nodes), 0, f"Found forbidden AST assert nodes: {assert_nodes}")

    def test_tol_guard_refuses_val_dev_and_vault_final(self) -> None:
        ok = pipe.enforce_dev_only_guards(["chr1", "chr4", "chr7", "chr10"])
        self.assertEqual(ok["checked_dev_chroms"], ["chr1", "chr4", "chr7", "chr10"])

        for sealed in ("chr2", "chr5", "chr8", "chr3", "chr6", "chr9"):
            with self.assertRaises(RuntimeError):
                pipe.enforce_dev_only_guards([sealed])
        with self.assertRaises(RuntimeError):
            pipe.enforce_dev_only_guards(["chrUn_unknown"])

    def test_order4_execution_lock_refuses_without_ojr_authorization(self) -> None:
        # Default lock path must NOT exist during Wave 2 and must raise Order4ExecutionLockedError
        self.assertFalse(pipe.ORDER4_AUTH_LOCK_PATH.exists())
        with self.assertRaises(pipe.Order4ExecutionLockedError):
            pipe.verify_order4_authorization()

        # Calling run_order4_real_dev immediately refuses before touching any data arguments
        with self.assertRaises(pipe.Order4ExecutionLockedError):
            pipe.run_order4_real_dev(
                tile_source=None,  # type: ignore[arg-type]
                real_primary_events=None,  # type: ignore[arg-type]
                left_only_events=None,  # type: ignore[arg-type]
                right_only_events=None,  # type: ignore[arg-type]
                concordant_events=None,  # type: ignore[arg-type]
                cv_info={},
                plant_names=[],
            )

        # Verify forged/incomplete lock files are also refused, while an exact valid lock passes
        actual_sha = tg.sha256_file(Path(pipe.__file__).resolve())
        valid_payload = {
            "authorized_by": "O.J.R.",
            "allow_real_dev_order4": True,
            "track": "exp_a_maize_mu",
            "val_dev_sealed": True,
            "vault_final_sealed": True,
            "pre_registration_pass": "Pass40_TEST_ONLY",
            "frozen_pipeline_sha256": actual_sha,
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            lp = Path(tmpdir) / "lock.json"
            for bad_field, bad_val in (
                ("authorized_by", "Agent"),
                ("allow_real_dev_order4", False),
                ("vault_final_sealed", False),
                ("frozen_pipeline_sha256", "0" * 64),
                ("pre_registration_pass", ""),
            ):
                bad = dict(valid_payload)
                bad[bad_field] = bad_val
                lp.write_text(json.dumps(bad), encoding="utf-8")
                with self.assertRaises(pipe.Order4ExecutionLockedError):
                    pipe.verify_order4_authorization(lock_path=lp)

            lp.write_text(json.dumps(valid_payload), encoding="utf-8")
            auth = pipe.verify_order4_authorization(lock_path=lp)
            self.assertEqual(auth["authorized_by"], "O.J.R.")
            self.assertEqual(auth["frozen_pipeline_sha256"], actual_sha)

    def test_frozen_spec_matches_ojr_rulings(self) -> None:
        spec = pipe.get_order4_frozen_spec()
        self.assertEqual(spec["primary_mask_radius_bp"], 10)
        self.assertEqual(spec["sensitivity_mask_radii_bp"], [7, 8, 15])
        self.assertEqual(spec["expected_valid_steps_by_mask"], {"10": 124, "7": 130, "8": 128, "15": 114})
        self.assertEqual(spec["primary_endpoint"], "bound_B_primary_ts")
        self.assertEqual(spec["inference_mode"], "panel_restricted")
        self.assertEqual(spec["n_active_plants"], 17)
        self.assertAlmostEqual(spec["target_mde_or_pre_detection"], 1.05)
        self.assertAlmostEqual(spec["alpha_two_sided"], 0.025)
        self.assertEqual(spec["n_order4_nuisance_cols"], 18)
        self.assertEqual(spec["n_live_offband_rivals_1df"], 76)
        self.assertEqual(spec["model3_l2_pos_grid"], [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6])


class TestProjectorsAndNuisanceDesign(unittest.TestCase):
    def test_four_mask_projectors_76_live_rivals_and_mutation_invariance(self) -> None:
        grid, proj_info = pipe.build_order4_projectors()
        self.assertEqual(grid.n_freqs, 91)
        rng = np.random.default_rng(101)
        seg = rng.integers(0, 4, size=pipe.SEG_LEN, dtype=np.uint8)
        e4 = np.zeros(pipe.TILE_BP, dtype=bool)
        e4[:20] = True
        idx_c = np.flatnonzero(e4)
        centers = pipe.HALF_L + idx_c
        pwm = _make_synthetic_pwm()

        feats = pipe.build_order4_tile_features(seg, e4, pwm, proj_info, mask_radii=pipe.ALL_MASK_RADII)
        for mr, exp_steps in ((10, 124), (7, 130), (8, 128), (15, 114)):
            pinfo = proj_info[mr]
            self.assertEqual(pinfo["n_valid_steps"], exp_steps)
            self.assertEqual(pinfo["live_offband_1df_indices"].size, 76)
            nyq_i = pinfo["nyq_idx"]
            self.assertEqual(float(np.max(np.abs(feats["Z_by_mask"][mr][:, nyq_i]))), 0.0)

            # Exact parity vs choice_lab.projector.BatchProjector.project_contig_centers
            ref = pinfo["batch_projector"].project_contig_centers(seg, centers)
            err = float(np.max(np.abs(feats["Z_by_mask"][mr] - ref.beta_cos)))
            self.assertLess(err, 1e-13)

            # Exact protected-base mutation invariance on [-mr, +mr]
            win_orig = np.stack([seg[c - pipe.HALF_L : c + pipe.HALF_L + 1] for c in centers], axis=0)
            win_mut = win_orig.copy()
            win_mut[:, pipe.HALF_L - mr : pipe.HALF_L + mr + 1] = rng.integers(
                0, 5, size=(win_orig.shape[0], 2 * mr + 1), dtype=np.uint8
            )
            r_o = pinfo["batch_projector"].project_windows(win_orig)
            r_m = pinfo["batch_projector"].project_windows(win_mut)
            self.assertLess(float(np.max(np.abs(r_o.beta_cos - r_m.beta_cos))), 1e-14)

    def test_nuisance_18col_and_20col_exact_packed_vs_window_parity(self) -> None:
        rng = np.random.default_rng(202)
        bases = rng.integers(0, 4, size=pipe.SEG_LEN, dtype=np.uint8)
        # Sprinkle a few N bases outside candidate windows to also test fast 3-mer with N
        bases[5] = 4
        soft = (rng.random(size=pipe.SEG_LEN) < 0.25).astype(np.uint8)
        packed = bases | (soft << np.uint8(3))
        idx_c = np.sort(rng.choice(pipe.TILE_BP, size=45, replace=False))
        imm31 = (rng.random(size=pipe.TILE_BP) < 0.8).astype(np.float64)
        pwm = _make_synthetic_pwm()

        # Fast 147-bp distinct 3-mers vs brute-force window counting
        win_b = np.stack([bases[j : j + pipe.WIN_L] for j in idx_c], axis=0)
        win_s = np.stack([soft[j : j + pipe.WIN_L] for j in idx_c], axis=0)
        d3_fast = pipe.distinct_3mers_in_147bp_fast(bases)[idx_c].astype(np.float64)
        d3_slow = pipe.distinct_3mers_batch_windows(win_b)
        self.assertEqual(float(np.max(np.abs(d3_fast - d3_slow))), 0.0)

        for flag, exp_cols in ((False, 18), (True, 20)):
            X_pack = pipe.build_order4_nuisance(
                {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm, "imm31": imm31},
                include_outer_pm15_comp=flag,
            )
            X_win = pipe.build_order4_nuisance(
                {"win147_b": win_b, "win147_s": win_s, "pwm_pm15": pwm, "imm31": imm31[idx_c]},
                include_outer_pm15_comp=flag,
            )
            self.assertEqual(X_pack.shape, (45, exp_cols))
            self.assertEqual(X_win.shape, (45, exp_cols))
            self.assertLess(float(np.max(np.abs(X_pack - X_win))), 1e-14)


class TestBatchedNewtonParityAndZeroCVLeakage(unittest.TestCase):
    def test_warm_started_batched_newton_parity_vs_cold_and_choice_lab(self) -> None:
        grid, proj_info = pipe.build_order4_projectors(mask_radii=(10,))
        pwm = _make_synthetic_pwm(seed=33)
        seq_pk, e4, imm31, blk_idx, _ = _make_synthetic_packed_tiles(30, 10, cands_per_tile=50, seed=44)
        packed_src = pipe.PackedTileSource(
            seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31
        )

        # Materialize equivalent StackedTileSource to verify identical results across both sources
        X_list, Z_list, sz_list = [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=10, mask_radius=10):
            X_list.append(ch.X_chunk)
            Z_list.append(ch.Z_chunk)
            sz_list.extend(ch.tile_sizes.tolist())
        stacked_src = pipe.StackedTileSource(
            np.vstack(X_list), sz_list, blk_idx, Z_by_mask={10: np.vstack(Z_list)}
        )

        theta_true = np.zeros(18, dtype=np.float64)
        theta_true[:8] = 0.7
        theta_true[8:11] = 0.4
        theta_true[11] = 0.5
        theta_true[14] = 0.6
        theta_true[15] = -0.8
        theta_true[16] = 0.4
        theta_true[17] = -0.3

        draws = [
            _simulate_draw_from_source(stacked_src, theta_true, events_per_tile=15, seed=500 + r)
            for r in range(8)
        ]
        sstats = pipe.compute_sufficient_stats_batch(packed_src, draws, chunk_tiles=7)

        # Fit warm-started batched on PackedTileSource (chunk_tiles=7, r_batch=4)
        fit_warm = pipe.fit_order4_null_batch(
            packed_src,
            sstats["S_X_full"],
            sstats["K_tile_full"],
            l2_penalty=pipe.NUISANCE_L2_STABILIZER,
            warm_start="pooled",
            r_batch=4,
            chunk_tiles=7,
            grad_tol=1e-10,
        )
        # Fit cold-start on StackedTileSource (chunk_tiles=30, r_batch=8)
        fit_cold = pipe.fit_order4_null_batch(
            stacked_src,
            sstats["S_X_full"],
            sstats["K_tile_full"],
            l2_penalty=pipe.NUISANCE_L2_STABILIZER,
            warm_start=None,
            r_batch=8,
            chunk_tiles=30,
            grad_tol=1e-10,
        )

        self.assertTrue(bool(np.all(fit_warm.converged)))
        self.assertTrue(bool(np.all(fit_cold.converged)))
        self.assertLess(float(np.max(fit_warm.grad_max)), 1e-9)
        self.assertLess(float(np.max(fit_cold.grad_max)), 1e-9)
        # Warm-start should take fewer iterations than cold-start
        self.assertLessEqual(int(np.max(fit_warm.n_iter)), 5)
        self.assertLess(float(np.mean(fit_warm.n_iter)), float(np.mean(fit_cold.n_iter)))

        # < 1e-9 parity between warm-started batched and cold-start Newton
        max_warm_cold_err = float(np.max(np.abs(fit_warm.theta - fit_cold.theta)))
        self.assertLess(max_warm_cold_err, 1e-9)
        self.assertLess(float(np.max(np.abs(fit_warm.fisher_xx - fit_cold.fisher_xx))), 1e-8)

        # Exact < 1e-9 parity vs choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")
        for r in (0, 3, 7):
            y_dense = np.zeros(stacked_src.X_all.shape[0], dtype=np.int64)
            d = draws[r]
            for ti, ci, wi in zip(d.tile_idx.tolist(), d.local_cand_idx.tolist(), d.weight.tolist()):
                y_dense[int(stacked_src.tile_offsets[ti]) + ci] += int(round(wi))
            ds = clik.build_choice_dataset(y_dense, stacked_src.tile_sizes)
            cl_fit = clik.fit_conditional_choice(
                ds,
                stacked_src.X_all,
                family="multinomial",
                l2_penalty=pipe.NUISANCE_L2_STABILIZER,
                tol=1e-11,
            )
            self.assertTrue(cl_fit.converged)
            err_coef = float(np.max(np.abs(fit_warm.theta[r] - cl_fit.coef)))
            err_info = float(np.max(np.abs(fit_warm.fisher_xx[r] - cl_fit.info_matrix)))
            self.assertLess(err_coef, 1e-9)
            self.assertLess(err_info, 1e-8)

            # Verify FitNullOnceScanner per-block score & residual Fisher parity on f0
            scanner = clik.FitNullOnceScanner(cl_fit, use_penalized_info=True)
            z_f0 = stacked_src.Z_by_mask[10][:, grid.f0_index]
            sc_ref = scanner.scan_frequency(float(grid.freqs[grid.f0_index]), z_f0, term_type="main")
            u_blk_ref = np.bincount(blk_idx, weights=sc_ref.per_set_scores[:, 0], minlength=10)
            cv_info = pipe.build_buffered_block_folds(
                np.arange(10, dtype=np.int64) * 3, ["chr10"], np.ones(10), n_folds=5, buffer_bp=100_000.0
            )
            cv_sc = pipe.fit_order4_cv_and_scores_batch(
                stacked_src,
                [d],
                cv_info,
                grid,
                mask_radius=10,
                include_model3=False,
                exact_oof_f0=True,
                grad_tol=1e-10,
            )
            u_blk_got = cv_sc["U_blk_full"][0, :, grid.f0_index]
            v_tot_got = float(np.sum(cv_sc["V_blk_full"][0, :, grid.f0_index]))
            self.assertLess(float(np.max(np.abs(u_blk_got - u_blk_ref))), 1e-8)
            self.assertLess(abs(v_tot_got - float(sc_ref.residual_info[0, 0])), 1e-7)

    def test_five_fold_buffered_cv_zero_leakage_bit_identical(self) -> None:
        """Scrambling held-out validation + embargoed buffer blocks leaves trained theta bit-identical."""
        grid, proj_info = pipe.build_order4_projectors(mask_radii=(10,))
        pwm = _make_synthetic_pwm(seed=77)
        # 25 adjacent 100-kb blocks on chr10 so buffer_bp=100_000 creates real embargoed blocks on every fold!
        n_blocks = 25
        n_tiles = 50
        seq_pk, e4, imm31, blk_idx, _ = _make_synthetic_packed_tiles(n_tiles, n_blocks, cands_per_tile=40, seed=88)
        uniq_blocks = np.arange(n_blocks, dtype=np.int64)  # adjacent 100-kb blocks: 0, 1, ..., 24
        packed_src = pipe.PackedTileSource(seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31)

        X_list, Z_list, sz_list = [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=25, mask_radius=10):
            X_list.append(ch.X_chunk)
            Z_list.append(ch.Z_chunk)
            sz_list.extend(ch.tile_sizes.tolist())
        X_orig = np.vstack(X_list)
        Z_orig = np.vstack(Z_list)
        src_orig = pipe.StackedTileSource(X_orig, sz_list, blk_idx, Z_by_mask={10: Z_orig})

        cv_info = pipe.build_buffered_block_folds(
            uniq_blocks, ["chr10"], np.ones(n_blocks), n_folds=5, buffer_bp=100_000.0
        )
        # Verify embargo blocks actually exist
        self.assertGreater(sum(cv_info["n_embargoed_per_fold"]), 0)

        theta_true = np.linspace(-0.2, 0.3, 18)
        draws_orig = [
            _simulate_draw_from_source(src_orig, theta_true, events_per_tile=10, seed=900 + r)
            for r in range(3)
        ]

        res_orig = pipe.fit_order4_cv_and_scores_batch(
            src_orig,
            draws_orig,
            cv_info,
            grid,
            mask_radius=10,
            warm_start="pooled",
            include_model3=False,
            exact_oof_f0=True,
            grad_tol=1e-10,
        )

        # Scramble ALL validation AND embargoed blocks of fold c = 2!
        target_fold = 2
        non_train_blks = ~cv_info["train_mask_by_fold"][target_fold]
        non_train_tiles = non_train_blks[blk_idx]
        self.assertTrue(bool(np.any(non_train_tiles)))

        rng = np.random.default_rng(12345)
        X_scram = X_orig.copy()
        Z_scram = Z_orig.copy()
        for t in np.flatnonzero(non_train_tiles).tolist():
            r0 = int(src_orig.tile_offsets[t])
            r1 = int(src_orig.tile_offsets[t + 1])
            X_scram[r0:r1] = rng.normal(5.0, 3.0, size=(r1 - r0, 18))
            Z_scram[r0:r1] = rng.normal(-4.0, 2.0, size=(r1 - r0, 91))
        src_scram = pipe.StackedTileSource(X_scram, sz_list, blk_idx, Z_by_mask={10: Z_scram})

        # Also scramble event positions & weights inside validation + embargoed tiles!
        draws_scram: list[pipe.SparseDrawEvents] = []
        for d in draws_orig:
            c_new = d.local_cand_idx.copy()
            w_new = d.weight.copy()
            in_nt = non_train_tiles[d.tile_idx]
            c_new[in_nt] = rng.integers(0, 40, size=int(np.sum(in_nt)))
            w_new[in_nt] = rng.uniform(0.5, 5.0, size=int(np.sum(in_nt)))
            draws_scram.append(
                pipe.SparseDrawEvents(d.tile_idx.copy(), c_new, w_new, None if d.plant_idx is None else d.plant_idx.copy())
            )

        res_scram = pipe.fit_order4_cv_and_scores_batch(
            src_scram,
            draws_scram,
            cv_info,
            grid,
            mask_radius=10,
            warm_start="pooled",
            include_model3=False,
            exact_oof_f0=True,
            grad_tol=1e-10,
        )

        # Fold 2 trained parameters, projection matrix, and training beta_fold MUST BE BIT-IDENTICAL!
        self.assertTrue(np.array_equal(res_orig["theta_fold"][:, target_fold, :], res_scram["theta_fold"][:, target_fold, :]))
        self.assertTrue(np.array_equal(res_orig["P_fold"][:, target_fold, :, :], res_scram["P_fold"][:, target_fold, :, :]))
        self.assertTrue(np.array_equal(res_orig["beta_fold"][:, target_fold, :], res_scram["beta_fold"][:, target_fold, :]))

    def test_exact_logsumexp_vs_cumulant_oof_parity_and_fractional_weights(self) -> None:
        grid, proj_info = pipe.build_order4_projectors(mask_radii=(10,))
        pwm = _make_synthetic_pwm(seed=123)
        seq_pk, e4, imm31, blk_idx, uniq_blks = _make_synthetic_packed_tiles(30, 15, cands_per_tile=50, seed=124)
        packed_src = pipe.PackedTileSource(seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31)
        X_list, Z_list, sz_list = [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=15, mask_radius=10):
            X_list.append(ch.X_chunk)
            Z_list.append(ch.Z_chunk)
            sz_list.extend(ch.tile_sizes.tolist())
        src = pipe.StackedTileSource(np.vstack(X_list), sz_list, blk_idx, Z_by_mask={10: np.vstack(Z_list)})
        cv_info = pipe.build_buffered_block_folds(uniq_blks, ["chr10"], np.ones(15), n_folds=5, buffer_bp=100_000.0)

        theta_true = np.zeros(18, dtype=np.float64)
        theta_true[:8] = 0.4
        z_f0 = src.Z_by_mask[10][:, grid.f0_index]
        ev = _simulate_draw_from_source(src, theta_true, z_col=z_f0, beta_z=0.35, events_per_tile=25, seed=125)

        res_cum = pipe.fit_order4_cv_and_scores_batch(
            src, [ev], cv_info, grid, mask_radius=10, include_model3=False, exact_oof_f0=False, exact_oof_all_freqs=False
        )
        res_ex = pipe.fit_order4_cv_and_scores_batch(
            src, [ev], cv_info, grid, mask_radius=10, include_model3=False, exact_oof_f0=True, exact_oof_all_freqs=True
        )
        # Per-event OOF Delta_LL matches to < 1e-4 across all 91 freqs (4th-order cumulant accuracy)
        n_ev = float(ev.weight.sum())
        dll_cum_ev = np.sum(res_cum["oof_dll_blk"][0], axis=0) / n_ev
        dll_ex_ev = np.sum(res_ex["oof_dll_blk"][0], axis=0) / n_ev
        self.assertLess(float(np.max(np.abs(dll_cum_ev - dll_ex_ev))), 1e-4)

        # Fractional 1/m_coord unique-coordinate weights converge cleanly to < 1e-9 max gradient
        rng = np.random.default_rng(126)
        inv_m = 1.0 / rng.integers(1, 5, size=ev.weight.size).astype(np.float64)
        ev_frac = pipe.SparseDrawEvents(ev.tile_idx, ev.local_cand_idx, inv_m, ev.plant_idx)
        sstats = pipe.compute_sufficient_stats_batch(src, [ev_frac])
        fit_frac = pipe.fit_order4_null_batch(src, sstats["S_X_full"], sstats["K_tile_full"], grad_tol=1e-10)
        self.assertTrue(bool(fit_frac.converged[0]))
        self.assertLess(float(fit_frac.grad_max[0]), 1e-9)

    def test_model3_widened_ridge_grid_interior_selection(self) -> None:
        grid, proj_info = pipe.build_order4_projectors(mask_radii=(10,))
        pwm = _make_synthetic_pwm(seed=222)
        seq_pk, e4, imm31, blk_idx, uniq_blks = _make_synthetic_packed_tiles(40, 20, cands_per_tile=50, seed=223)
        packed_src = pipe.PackedTileSource(seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31)
        X_list, Z_list, Xp_list, sz_list = [], [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=20, mask_radius=10, include_pos_flank=True):
            X_list.append(ch.X_chunk)
            Z_list.append(ch.Z_chunk)
            Xp_list.append(ch.X_pos_chunk)
            sz_list.extend(ch.tile_sizes.tolist())
        src = pipe.StackedTileSource(
            np.vstack(X_list), sz_list, blk_idx, Z_by_mask={10: np.vstack(Z_list)}, X_pos_by_mask={10: np.vstack(Xp_list)}
        )
        cv_info = pipe.build_buffered_block_folds(uniq_blks, ["chr10"], np.ones(20), n_folds=5, buffer_bp=100_000.0)
        # Inject strong non-periodic positional flank effect on 6 flank bases so Model 3 prefers interior ridge
        Xp_all = src.X_pos_by_mask[10]
        pos_signal = 0.25 * (Xp_all[:, 5] - Xp_all[:, 12] + Xp_all[:, 20] - Xp_all[:, 40] + Xp_all[:, 80] - Xp_all[:, 100])
        theta_true = np.zeros(18, dtype=np.float64)
        theta_true[:8] = 0.3
        ev_pos = _simulate_draw_from_source(src, theta_true, z_col=pos_signal, beta_z=1.0, events_per_tile=45, seed=224)
        cv_sc = pipe.fit_order4_cv_and_scores_batch(src, [ev_pos], cv_info, grid, mask_radius=10, include_model3=True)
        g_res = pipe.evaluate_order4_gates(
            cv_sc, cv_info, grid, proj_info, [f"P{i:02d}" for i in range(17)], n_boot_spec=150, seed=225
        )
        m3 = g_res["model2_vs_model3"]
        self.assertIsNotNone(m3)
        self.assertTrue(m3["non_gating"])
        self.assertEqual(m3["l2_pos_grid"], [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6])
        self.assertGreater(m3["oof_delta_ll_m3_vs_m1_per_event_mean"], 0.0)
        self.assertLess(m3["frac_folds_at_grid_max"], 1.0)


class TestBorderRecoveryGateAndFiveGateStack(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.grid, cls.proj_info = pipe.build_order4_projectors(mask_radii=(10,))
        cls.f0_idx = int(cls.grid.f0_index)
        cls.n_blocks = 40
        cls.n_tiles = 120
        cls.plant_names = [f"P{i:02d}" for i in range(17)]
        pwm = _make_synthetic_pwm(seed=555)
        seq_pk, e4, imm31, blk_idx, uniq_blks = _make_synthetic_packed_tiles(
            cls.n_tiles, cls.n_blocks, cands_per_tile=60, seed=666
        )
        cls.blk_idx = blk_idx
        cls.uniq_blocks = uniq_blks
        packed_src = pipe.PackedTileSource(seq_pk, e4, pwm, blk_idx, cls.proj_info, tile_imm31_mask=imm31)

        X_list, Z_list, Xp_list, sz_list = [], [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=40, mask_radius=10, include_pos_flank=True):
            X_list.append(ch.X_chunk)
            Z_list.append(ch.Z_chunk)
            Xp_list.append(ch.X_pos_chunk)
            sz_list.extend(ch.tile_sizes.tolist())
        cls.source = pipe.StackedTileSource(
            np.vstack(X_list),
            sz_list,
            blk_idx,
            Z_by_mask={10: np.vstack(Z_list)},
            X_pos_by_mask={10: np.vstack(Xp_list)},
        )
        cls.z_f0 = cls.source.Z_by_mask[10][:, cls.f0_idx]
        # Compute within-tile SD of z_f0
        ss, dof = 0.0, 0.0
        for t in range(cls.n_tiles):
            r0, r1 = int(cls.source.tile_offsets[t]), int(cls.source.tile_offsets[t + 1])
            zt = cls.z_f0[r0:r1]
            zd = zt - float(np.mean(zt))
            ss += float(np.dot(zd, zd))
            dof += float(r1 - r0 - 1)
        cls.sd_f0 = math.sqrt(ss / dof)

        cls.theta_base = np.zeros(18, dtype=np.float64)
        cls.theta_base[:8] = 0.45
        cls.theta_base[8:11] = 0.25
        cls.theta_base[11] = 0.30
        cls.theta_base[15] = -0.50
        cls.theta_base[16] = 0.35

        cls.cv_info = pipe.build_buffered_block_folds(
            cls.uniq_blocks, ["chr10"], np.ones(cls.n_blocks), n_folds=5, buffer_bp=100_000.0
        )

    def _simulate_border_strata(
        self,
        *,
        or_true: float,
        gamma_L_std: float,
        gamma_R_std: float,
        raw_per_tile: int = 320,
        seed: int = 1001,
    ) -> tuple[pipe.SparseDrawEvents, pipe.SparseDrawEvents, pipe.SparseDrawEvents]:
        rng = np.random.default_rng(seed)
        beta_true = math.log(or_true) / self.sd_f0
        gL = gamma_L_std / self.sd_f0
        gR = gamma_R_std / self.sd_f0

        L_t, L_c, L_p = [], [], []
        R_t, R_c, R_p = [], [], []
        C_t, C_c, C_p = [], [], []

        for t in range(self.n_tiles):
            r0, r1 = int(self.source.tile_offsets[t]), int(self.source.tile_offsets[t + 1])
            m_t = r1 - r0
            Xt = self.source.X_all[r0:r1]
            zt = self.z_f0[r0:r1]
            zt_c = zt - float(np.mean(zt))

            eta = Xt @ self.theta_base + beta_true * zt
            p_ins = np.exp(eta - float(logsumexp(eta)))
            picks = rng.choice(m_t, size=raw_per_tile, replace=True, p=p_ins)
            plants = rng.integers(0, 17, size=raw_per_tile, dtype=np.int64)

            qL = expit(0.0 + gL * zt_c[picks])
            qR = expit(0.0 + gR * zt_c[picks])
            detL = rng.random(raw_per_tile) < qL
            detR = rng.random(raw_per_tile) < qR

            m_lo = detL & (~detR)
            m_ro = (~detL) & detR
            m_co = detL & detR
            if np.any(m_lo):
                L_t.append(np.full(int(np.sum(m_lo)), t, dtype=np.int64))
                L_c.append(picks[m_lo].astype(np.int64))
                L_p.append(plants[m_lo])
            if np.any(m_ro):
                R_t.append(np.full(int(np.sum(m_ro)), t, dtype=np.int64))
                R_c.append(picks[m_ro].astype(np.int64))
                R_p.append(plants[m_ro])
            if np.any(m_co):
                C_t.append(np.full(int(np.sum(m_co)), t, dtype=np.int64))
                C_c.append(picks[m_co].astype(np.int64))
                C_p.append(plants[m_co])

        def _pack(tl: list[np.ndarray], cl: list[np.ndarray], pl: list[np.ndarray]) -> pipe.SparseDrawEvents:
            tc = np.concatenate(tl)
            return pipe.SparseDrawEvents(tc, np.concatenate(cl), np.ones(tc.size, dtype=np.float64), np.concatenate(pl))

        return _pack(L_t, L_c, L_p), _pack(R_t, R_c, R_p), _pack(C_t, C_c, C_p)

    def test_border_gate_passes_clean_true_or_1p05_signal(self) -> None:
        ev_L, ev_R, ev_C = self._simulate_border_strata(
            or_true=1.05, gamma_L_std=0.0, gamma_R_std=0.0, raw_per_tile=420, seed=2001
        )
        res = pipe.evaluate_border_recovery_gate(
            self.source,
            ev_L,
            ev_R,
            ev_C,
            n_blocks=self.n_blocks,
            sd_within_f0=self.sd_f0,
            mask_radius=10,
            f0_idx=self.f0_idx,
        )
        self.assertTrue(res["passes_border_gate"], f"Clean OR=1.05 failed border gate: {res}")
        self.assertFalse(res["fail_a_sign"])
        self.assertFalse(res["fail_a_asym"])
        self.assertFalse(res["fail_b_recovery"])
        self.assertGreater(res["beta_left_only"], 0.0)
        self.assertGreater(res["beta_right_only"], 0.0)
        self.assertGreater(res["beta_concordant"], 0.0)
        self.assertGreater(res["p_left_minus_right"], 0.025)
        self.assertLess(res["explained_frac"], 0.50)

        # Also verify < 1e-9 parity of concordant stratum fit vs choice_lab
        y_c = np.zeros(self.source.X_all.shape[0], dtype=np.int64)
        for ti, ci in zip(ev_C.tile_idx.tolist(), ev_C.local_cand_idx.tolist()):
            y_c[int(self.source.tile_offsets[ti]) + ci] += 1
        ds_c = clik.build_choice_dataset(y_c, self.source.tile_sizes)
        X_aug = np.column_stack([self.source.X_all, self.z_f0])
        cl_c = clik.fit_conditional_choice(
            ds_c, X_aug, family="multinomial", l2_penalty=[pipe.NUISANCE_L2_STABILIZER] * 18 + [0.0], tol=1e-11
        )
        self.assertLess(abs(res["beta_concordant"] - float(cl_c.coef[-1])), 1e-9)

    def test_border_gate_catches_symmetric_arm_s_artifact(self) -> None:
        # Null true insertion (OR=1.00), symmetric border recovery tilted positively on z_f0:
        # beta_L ~ 0, beta_R ~ 0, beta_conc > 0, P(concordant | detected) slope > 0!
        ev_L, ev_R, ev_C = self._simulate_border_strata(
            or_true=1.00, gamma_L_std=0.25, gamma_R_std=0.25, raw_per_tile=350, seed=2002
        )
        res = pipe.evaluate_border_recovery_gate(
            self.source,
            ev_L,
            ev_R,
            ev_C,
            n_blocks=self.n_blocks,
            sd_within_f0=self.sd_f0,
            mask_radius=10,
            f0_idx=self.f0_idx,
        )
        self.assertFalse(res["passes_border_gate"], f"Symmetric arm_S was NOT caught: {res}")
        self.assertTrue(res["fail_b_recovery"])
        self.assertGreater(res["beta_concordant"], 0.0)
        self.assertGreaterEqual(res["explained_frac"], 0.50)
        self.assertGreater(res["delta_conc_given_det"], 0.0)
        self.assertLessEqual(res["p_conc_given_det"], 0.025)

    def test_border_gate_catches_asymmetric_one_border_artifact(self) -> None:
        # Null true insertion (OR=1.00), ONLY left border tilted on z_f0:
        # beta_L > 0, beta_R < 0, beta_conc > 0 -> caught by Rule (a) sign + L-vs-R asymmetry AND Rule (b)!
        ev_L, ev_R, ev_C = self._simulate_border_strata(
            or_true=1.00, gamma_L_std=0.35, gamma_R_std=0.0, raw_per_tile=350, seed=2003
        )
        res = pipe.evaluate_border_recovery_gate(
            self.source,
            ev_L,
            ev_R,
            ev_C,
            n_blocks=self.n_blocks,
            sd_within_f0=self.sd_f0,
            mask_radius=10,
            f0_idx=self.f0_idx,
        )
        self.assertFalse(res["passes_border_gate"], f"Asymmetric 1-border artifact was NOT caught: {res}")
        self.assertTrue(res["fail_a_sign"])
        self.assertTrue(res["fail_a_asym"])
        self.assertGreater(res["beta_left_only"], 0.0)
        self.assertLess(res["beta_right_only"], 0.0)
        self.assertLessEqual(res["p_left_minus_right"], 0.025)

    def test_end_to_end_five_gates_clean_pass_vs_arm_s_and_wrong_period(self) -> None:
        # 1. Clean strong 10.3 bp signal (OR=1.18 on compact 120-tile synthetic panel) -> passes ALL 5 gates!
        ev_L, ev_R, ev_C = self._simulate_border_strata(
            or_true=1.18, gamma_L_std=0.0, gamma_R_std=0.0, raw_per_tile=260, seed=3001
        )
        cv_clean = pipe.fit_order4_cv_and_scores_batch(
            self.source,
            [ev_C],
            self.cv_info,
            self.grid,
            mask_radius=10,
            n_plants=17,
            include_model3=True,
            exact_oof_f0=True,
        )
        bg_clean = pipe.evaluate_border_recovery_gate(
            self.source, ev_L, ev_R, ev_C, n_blocks=self.n_blocks, sd_within_f0=self.sd_f0, mask_radius=10, f0_idx=self.f0_idx
        )
        g_clean = pipe.evaluate_order4_gates(
            cv_clean,
            self.cv_info,
            self.grid,
            self.proj_info,
            self.plant_names,
            border_gate_results=bg_clean,
            n_boot_spec=250,
            expected_sign=+1,
            seed=4001,
        )
        self.assertEqual(g_clean["n_live_offband_rivals_1df"], 76)
        self.assertEqual(g_clean["inference_mode"], "panel_restricted")
        self.assertEqual(g_clean["waterfall"]["col1_fixed_score"]["pass_count"], 1)
        self.assertEqual(g_clean["waterfall"]["col2_pos_oof_gain"]["pass_count"], 1)
        self.assertEqual(g_clean["waterfall"]["col3_beats_rivals_76_live"]["pass_count"], 1)
        self.assertEqual(g_clean["waterfall"]["col4_coding_comb_and_lopo"]["pass_count"], 1)
        self.assertEqual(g_clean["waterfall"]["col5_border_recovery_gate"]["pass_count"], 1)
        self.assertIsNotNone(g_clean["model2_vs_model3"])
        self.assertTrue(g_clean["model2_vs_model3"]["non_gating"])
        self.assertEqual(g_clean["model2_vs_model3"]["l2_pos_grid"], list(pipe.MODEL3_L2_POS_GRID))

        # 2. Symmetric arm_S artifact at 10.3 bp -> passes Col 1..4 but BLOCKED by Col 5!
        ev_Ls, ev_Rs, ev_Cs = self._simulate_border_strata(
            or_true=1.00, gamma_L_std=0.35, gamma_R_std=0.35, raw_per_tile=280, seed=3002
        )
        cv_arms = pipe.fit_order4_cv_and_scores_batch(
            self.source,
            [ev_Cs],
            self.cv_info,
            self.grid,
            mask_radius=10,
            n_plants=17,
            include_model3=False,
            exact_oof_f0=True,
        )
        bg_arms = pipe.evaluate_border_recovery_gate(
            self.source, ev_Ls, ev_Rs, ev_Cs, n_blocks=self.n_blocks, sd_within_f0=self.sd_f0, mask_radius=10, f0_idx=self.f0_idx
        )
        g_arms = pipe.evaluate_order4_gates(
            cv_arms,
            self.cv_info,
            self.grid,
            self.proj_info,
            self.plant_names,
            border_gate_results=bg_arms,
            n_boot_spec=250,
            seed=4002,
        )
        self.assertEqual(g_arms["waterfall"]["col4_coding_comb_and_lopo"]["pass_count"], 1)
        self.assertEqual(g_arms["waterfall"]["col5_border_recovery_gate"]["pass_count"], 0)

        # 3. Wrong-period signal (12.0 bp) -> blocked at Col 3 (beats_rivals_76_live == 0)!
        idx_12 = int(np.argmin(np.abs(self.grid.periods_bp - 12.0)))
        z_12 = self.source.Z_by_mask[10][:, idx_12]
        ev_wrong = _simulate_draw_from_source(
            self.source, self.theta_base, z_col=z_12, beta_z=math.log(1.22) / self.sd_f0, events_per_tile=60, seed=3003
        )
        cv_wrong = pipe.fit_order4_cv_and_scores_batch(
            self.source,
            [ev_wrong],
            self.cv_info,
            self.grid,
            mask_radius=10,
            n_plants=17,
            include_model3=False,
            exact_oof_f0=True,
        )
        g_wrong = pipe.evaluate_order4_gates(
            cv_wrong,
            self.cv_info,
            self.grid,
            self.proj_info,
            self.plant_names,
            border_gate_results=None,
            n_boot_spec=250,
            seed=4003,
        )
        self.assertEqual(g_wrong["waterfall"]["col3_beats_rivals_76_live"]["pass_count"], 0)
        self.assertFalse(g_wrong["border_gate_evaluated"])
        self.assertIsNone(g_wrong["waterfall"]["col5_border_recovery_gate"])


if __name__ == "__main__":
    unittest.main()
