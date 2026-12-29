"""Unit tests for the frozen unified Experiment A Order-4 pipeline.

Verifies Pass 39–40 Steers 169–184 & O.J.R. 2026-12-28 / 2026-12-29 rulings under `python3 -O`:
  1. Zero AST `assert` statements in `exp_a_order4_pipeline.py`, `tol_guard` DEV-only barrier,
     and hard `Order4ExecutionLockedError` refusal unless an O.J.R.-signed lock file matches.
  2. Exact 4-mask `choice_lab` projectors (`±10` primary 124 steps; `±7/±8/±15` 130/128/114 steps),
     `76` live 1-df off-band rivals (`2.0 bp` structurally zero), protected-base invariance,
     frozen **20-column** primary default `build_order4_nuisance` (`+ outer_pm15_gc_c,
     outer_pm15_ww_ss`), and legacy `nuisance_dim=18` diagnostic toggle.
  3. `< 1e-9` parity of warm-started batched streaming conditional-multinomial Newton MLE
     (`fit_order4_null_batch`) vs cold-start Newton AND
     `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`, plus
     exact block-score parity with `FitNullOnceScanner`, `0` convergence failures at `2.4x`
     real stratum sizes, and explicit `NUMERICAL_FAILURE` propagation when a fit fails.
  4. Exact 5-fold buffered CV zero-leakage invariance: scrambling held-out + embargoed folds
     leaves trained `theta_fold`, `P_fold`, and `beta_fold` bit-for-bit identical.
  5. Steer 180/183 Recovery-Rate-Corrected Border-Recovery Gate calibrated against Opus's
     Part D table: pure true `OR=1.05` & `0.952`, pure symmetric/asymmetric artefacts,
     mixtures (`1.01+0.02`, `1.02+0.03`, `1.03+0.05` blocked!), and noisy/sparse single-border
     calls (`25%` noise passes, `60%/75%` noise blocked, sparse noisy single-border -> `AMBIGUOUS_BORDER_NOISE`).
  6. Steer 177 Hard Input Validator `validate_order4_inputs` rejecting all 12+ Part-D faults
     with `ValueError`.
  7. Steer 179 Deterministic Final Verdict Engine `compute_order4_verdict` covering
     `PASS / FAIL / AMBIGUOUS / NUMERICAL_FAILURE`, anti-phase direction, `OR_min = 1.05`,
     mask disagreement (`±10` vs `±15`), and pre-registered `10-kb` thinned Col-1 reading.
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
    def test_zero_ast_asserts_in_pipeline_and_tests(self) -> None:
        sim_path = Path(pipe.__file__).resolve().with_name("exp_a_border_range_sim.py")
        for path in (
            Path(pipe.__file__).resolve(),
            Path(__file__).resolve(),
            sim_path,
        ):
            if not path.is_file():
                continue
            tree = ast.parse(path.read_text(encoding="utf-8"))
            assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(assert_nodes), 0, f"Found forbidden AST assert nodes in {path}: {assert_nodes}")

    def test_tol_guard_refuses_val_dev_and_vault_final(self) -> None:
        ok = pipe.enforce_dev_only_guards(["chr1", "chr4", "chr7", "chr10"])
        self.assertEqual(ok["checked_dev_chroms"], ["chr1", "chr4", "chr7", "chr10"])

        for sealed in ("chr2", "chr5", "chr8", "chr3", "chr6", "chr9"):
            with self.assertRaises(RuntimeError):
                pipe.enforce_dev_only_guards([sealed])
        with self.assertRaises(RuntimeError):
            pipe.enforce_dev_only_guards(["chrUn_unknown"])

    def test_order4_execution_lock_refuses_without_ojr_authorization(self) -> None:
        # Default lock path must point to canonical runner lock (Steer 199) and NOT exist pre-signoff
        self.assertEqual(pipe.ORDER4_AUTH_LOCK_PATH.name, "EXP_A_ORDER4_EXECUTION_LOCK.json")
        self.assertFalse(pipe.ORDER4_AUTH_LOCK_PATH.exists())
        with self.assertRaises(pipe.Order4ExecutionLockedError):
            pipe.verify_order4_authorization()

        # Steer 199: run_order4_real_dev is RETIRED and unconditionally refuses execution
        with self.assertRaisesRegex(RuntimeError, "RETIRED.*exp_a_order4_runner.py"):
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
        self.assertEqual(spec["n_order4_nuisance_cols"], 20)
        self.assertEqual(pipe.N_NUIS_COLS, 20)
        self.assertEqual(spec["order4_nuisance_col_names"][-2:], ["outer_pm15_gc_c", "outer_pm15_ww_ss"])
        self.assertEqual(spec["border_gate_mode"], "recovery_rate_corrected_3way")
        self.assertTrue(spec["border_gate_ruling_a_enabled"])
        self.assertEqual(spec["border_gate_uneven_qc_grid"], [0.37, 0.40, 0.45, 0.50, 0.55])
        self.assertIn("artefact or noisy single-border calls", spec["border_gate_fail_meaning"])
        self.assertTrue(spec["order4_auth_lock_path"].endswith("EXP_A_ORDER4_EXECUTION_LOCK.json"))
        self.assertEqual(spec["thinned_10kb_reading"], "col1_directional_and_effect_size_consistency_check")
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

        # Frozen default (no flags) MUST return 20 columns (Steer 181)!
        X_def_pack = pipe.build_order4_nuisance(
            {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm, "imm31": imm31}
        )
        X_def_win = pipe.build_order4_nuisance(
            {"win147_b": win_b, "win147_s": win_s, "pwm_pm15": pwm, "imm31": imm31[idx_c]}
        )
        self.assertEqual(X_def_pack.shape, (45, 20))
        self.assertEqual(X_def_win.shape, (45, 20))
        self.assertLess(float(np.max(np.abs(X_def_pack - X_def_win))), 1e-14)

        # Explicit legacy 18-col toggle and explicit 20-col toggle
        for dim, flag, exp_cols in ((18, False, 18), (20, True, 20)):
            X_pack = pipe.build_order4_nuisance(
                {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm, "imm31": imm31},
                nuisance_dim=dim,
            )
            X_pack_flag = pipe.build_order4_nuisance(
                {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm, "imm31": imm31},
                include_outer_pm15_comp=flag,
            )
            X_win = pipe.build_order4_nuisance(
                {"win147_b": win_b, "win147_s": win_s, "pwm_pm15": pwm, "imm31": imm31[idx_c]},
                nuisance_dim=dim,
            )
            self.assertEqual(X_pack.shape, (45, exp_cols))
            self.assertEqual(X_win.shape, (45, exp_cols))
            self.assertLess(float(np.max(np.abs(X_pack - X_pack_flag))), 1e-15)
            self.assertLess(float(np.max(np.abs(X_pack - X_win))), 1e-14)

        # Conflicting or invalid nuisance_dim must raise ValueError
        with self.assertRaises(ValueError):
            pipe.build_order4_nuisance(
                {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm},
                include_outer_pm15_comp=True,
                nuisance_dim=18,
            )
        with self.assertRaises(ValueError):
            pipe.build_order4_nuisance(
                {"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm},
                nuisance_dim=19,
            )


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

        theta_true = np.zeros(20, dtype=np.float64)
        theta_true[:8] = 0.7
        theta_true[8:11] = 0.4
        theta_true[11] = 0.5
        theta_true[14] = 0.6
        theta_true[15] = -0.8
        theta_true[16] = 0.4
        theta_true[17] = -0.3
        theta_true[18] = 0.25
        theta_true[19] = -0.20

        draws = [
            _simulate_draw_from_source(stacked_src, theta_true, events_per_tile=50, seed=500 + r)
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

        theta_true = np.linspace(-0.2, 0.3, 20)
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
            X_scram[r0:r1] = rng.normal(5.0, 3.0, size=(r1 - r0, 20))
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

        theta_true = np.zeros(20, dtype=np.float64)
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
        theta_true = np.zeros(20, dtype=np.float64)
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

        cls.theta_base = np.zeros(20, dtype=np.float64)
        cls.theta_base[:8] = 0.45
        cls.theta_base[8:11] = 0.25
        cls.theta_base[11] = 0.30
        cls.theta_base[15] = -0.50
        cls.theta_base[16] = 0.35
        cls.theta_base[18] = 0.15
        cls.theta_base[19] = -0.10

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
            ds_c, X_aug, family="multinomial", l2_penalty=[pipe.NUISANCE_L2_STABILIZER] * 20 + [0.0], tol=1e-11
        )
        self.assertLess(abs(res["beta_concordant"] - float(cl_c.coef[-1])), 1e-9)
        self.assertEqual(res["border_status"], "PASS_BORDER")
        self.assertEqual(res["border_caveat"], pipe.BORDER_GATE_SHARED_BIAS_CAVEAT)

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
            or_true=1.18, gamma_L_std=0.0, gamma_R_std=0.0, raw_per_tile=260, seed=3010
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


class TestConvergenceHardeningAndNumericalFailure(unittest.TestCase):
    """Verify Pass 40 Part D conv2.py 2x-size convergence & dedicated NUMERICAL_FAILURE."""

    @classmethod
    def setUpClass(cls) -> None:
        rng = np.random.default_rng(701)
        cls.n_blocks = 60
        tpb = 2
        cls.n_tiles = cls.n_blocks * tpb
        bases = rng.integers(0, 4, size=(cls.n_tiles, pipe.SEG_LEN), dtype=np.uint8)
        e4 = np.zeros((cls.n_tiles, pipe.TILE_BP), dtype=bool)
        for t in range(cls.n_tiles):
            e4[t, rng.choice(pipe.TILE_BP, size=90, replace=False)] = True
        imm = rng.random((cls.n_tiles, pipe.TILE_BP)) < 0.85
        pwm = _make_synthetic_pwm(seed=702)
        cls.grid, cls.proj_info = pipe.build_order4_projectors((10,))
        cls.f0 = int(cls.grid.f0_index)
        cls.blk = np.repeat(np.arange(cls.n_blocks, dtype=np.int64), tpb)
        ps = pipe.PackedTileSource(bases, e4, pwm, cls.blk, cls.proj_info, tile_imm31_mask=imm)
        Xs, Zs, sz = [], [], []
        for ch in ps.iter_chunks(mask_radius=10):
            Xs.append(ch.X_chunk)
            Zs.append(ch.Z_chunk)
            sz.extend(ch.tile_sizes.tolist())
        cls.X = np.vstack(Xs)
        cls.Z = np.vstack(Zs)
        cls.src = pipe.StackedTileSource(cls.X, sz, cls.blk, Z_by_mask={10: cls.Z})
        sz_a = np.asarray(sz, dtype=np.int64)
        cls.ti = np.repeat(np.arange(sz_a.size, dtype=np.int64), sz_a)
        cls.lc = np.concatenate([np.arange(k, dtype=np.int64) for k in sz_a])
        off = cls.src.tile_offsets[:-1]
        z = cls.Z[:, cls.f0]
        zc = z - (np.add.reduceat(z, off) / sz_a)[cls.ti]
        cls.sd = math.sqrt(float(zc @ zc) / float(np.sum(sz_a - 1)))
        cls.zs = zc / cls.sd
        base = cls.X[:, :11].sum(axis=1)
        mx = np.maximum.reduceat(base, off)[cls.ti]
        ex = np.exp(base - mx)
        cls.p0 = ex / np.add.reduceat(ex, off)[cls.ti] / float(sz_a.size)
        cls.off = off
        cls.sz_a = sz_a
        cls.base = base
        cls.cv_info = pipe.build_buffered_block_folds(
            np.arange(cls.n_blocks, dtype=np.int64) * 2,
            ["chr10"],
            np.ones(cls.n_blocks),
            n_folds=5,
            buffer_bp=100_000.0,
        )

    def _draw_poisson_strata(
        self,
        seed: int,
        *,
        b: float = 0.0,
        gL: float = 0.0,
        gR: float = 0.0,
        q: float = 0.254,
        noise: float = 0.0,
        scale: float = 1.0,
    ) -> tuple[pipe.SparseDrawEvents, pipe.SparseDrawEvents, pipe.SparseDrawEvents]:
        r = np.random.default_rng(seed)
        lo = math.log(q / (1.0 - q))
        qL = expit(lo + gL * self.zs)
        qR = expit(lo + gR * self.zs)
        eta = self.base + b * self.zs
        mx = np.maximum.reduceat(eta, self.off)[self.ti]
        ex = np.exp(eta - mx)
        p = ex / np.add.reduceat(ex, self.off)[self.ti] / float(self.sz_a.size)
        nc_target = (150529.0 / 1.2) * scale
        n_tot = nc_target / float(p @ (qL * qR))
        c_cnt = r.poisson(n_tot * p * qL * qR)
        add = (noise / (1.0 - noise)) * n_tot * float(p @ (qL * (1.0 - qR))) if noise > 0.0 else 0.0
        l_cnt = r.poisson(n_tot * p * qL * (1.0 - qR) + add * self.p0)
        r_cnt = r.poisson(n_tot * p * qR * (1.0 - qL) + add * self.p0)

        def _ev(cnt: np.ndarray) -> pipe.SparseDrawEvents:
            k = cnt > 0
            return pipe.SparseDrawEvents(self.ti[k], self.lc[k], cnt[k].astype(np.float64))

        return _ev(l_cnt), _ev(r_cnt), _ev(c_cnt)

    def test_zero_convergence_failures_at_2x_real_stratum_sizes(self) -> None:
        """Matches Opus Part D conv2.py at 2.4x scale (20 draws x 3 strata = 60 fits): 0 failures."""
        failures = 0
        for s in range(20):
            ev_L, ev_R, ev_C = self._draw_poisson_strata(900 + s, b=math.log(1.05), scale=2.4)
            for ev in (ev_L, ev_R, ev_C):
                fit = pipe._fit_multinomial_with_block_influence(
                    self.src, ev, None, n_blocks=self.n_blocks, f0_idx=self.f0, max_iter=25
                )
                if not fit["converged"]:
                    failures += 1
        self.assertEqual(failures, 0, f"Expected 0 convergence failures at 2.4x size, got {failures}")

    def test_nonconvergence_triggers_numerical_failure_not_scientific_fail(self) -> None:
        ev_L, ev_R, ev_C = self._draw_poisson_strata(950, b=math.log(1.05), scale=0.2)
        # Force non-convergence via max_iter=1 on border gate
        bg_nc = pipe.evaluate_border_recovery_gate(
            self.src,
            ev_L,
            ev_R,
            ev_C,
            n_blocks=self.n_blocks,
            sd_within_f0=self.sd,
            f0_idx=self.f0,
            max_iter=1,
            grad_tol=1e-12,
            step_tol=1e-15,
        )
        self.assertEqual(bg_nc["border_status"], "NUMERICAL_FAILURE")
        self.assertTrue(bg_nc["numerical_failure"])
        self.assertFalse(bg_nc["passes_border_gate"])

        # Force non-convergence via max_iter=1 on CV null fits -> explicit NUMERICAL_FAILURE
        rng = np.random.default_rng(951)
        ev_c_pl = pipe.SparseDrawEvents(
            ev_C.tile_idx,
            ev_C.local_cand_idx,
            ev_C.weight,
            rng.integers(0, 17, size=ev_C.tile_idx.size, dtype=np.int64),
        )
        cv_nc = pipe.fit_order4_cv_and_scores_batch(
            self.src,
            [ev_c_pl],
            self.cv_info,
            self.grid,
            mask_radius=10,
            include_model3=False,
            max_iter=1,
            grad_tol=1e-12,
            step_tol=1e-15,
            raise_on_nonconvergence=False,
        )
        self.assertTrue(cv_nc["numerical_failure"])
        self.assertFalse(bool(cv_nc["all_converged"][0]))

        g_nc = pipe.evaluate_order4_gates(
            cv_nc,
            self.cv_info,
            self.grid,
            self.proj_info,
            [f"P{i:02d}" for i in range(17)],
            border_gate_results=bg_nc,
            n_boot_spec=100,
            seed=952,
        )
        self.assertTrue(g_nc["numerical_failure"])
        self.assertEqual(g_nc["waterfall"]["col1_fixed_score"]["pass_count"], 0)
        verdict = pipe.compute_order4_verdict(g_nc)
        self.assertEqual(verdict.verdict, "NUMERICAL_FAILURE")
        self.assertNotEqual(verdict.verdict, "FAIL")


class TestRecoveryCorrectedBorderGateCalibration(unittest.TestCase):
    """Calibrate Steer 180/183 Recovery-Rate-Corrected Border Gate against Opus Part D table."""

    @classmethod
    def setUpClass(cls) -> None:
        rng = np.random.default_rng(801)
        cls.n_blocks = 75
        tpb = 2
        cls.n_tiles = cls.n_blocks * tpb
        bases = rng.integers(0, 4, size=(cls.n_tiles, pipe.SEG_LEN), dtype=np.uint8)
        e4 = np.zeros((cls.n_tiles, pipe.TILE_BP), dtype=bool)
        for t in range(cls.n_tiles):
            e4[t, rng.choice(pipe.TILE_BP, size=90, replace=False)] = True
        imm = rng.random((cls.n_tiles, pipe.TILE_BP)) < 0.85
        pwm = _make_synthetic_pwm(seed=802)
        grid, proj_info = pipe.build_order4_projectors((10,))
        cls.f0 = int(grid.f0_index)
        blk = np.repeat(np.arange(cls.n_blocks, dtype=np.int64), tpb)
        ps = pipe.PackedTileSource(bases, e4, pwm, blk, proj_info, tile_imm31_mask=imm)
        Xs, Zs, sz = [], [], []
        for ch in ps.iter_chunks(mask_radius=10):
            Xs.append(ch.X_chunk)
            Zs.append(ch.Z_chunk)
            sz.extend(ch.tile_sizes.tolist())
        X = np.vstack(Xs)
        Z = np.vstack(Zs)
        cls.src = pipe.StackedTileSource(X, sz, blk, Z_by_mask={10: Z})
        sz_a = np.asarray(sz, dtype=np.int64)
        cls.ti = np.repeat(np.arange(sz_a.size, dtype=np.int64), sz_a)
        cls.lc = np.concatenate([np.arange(k, dtype=np.int64) for k in sz_a])
        cls.off = cls.src.tile_offsets[:-1]
        cls.sz_a = sz_a
        z = Z[:, cls.f0]
        zc = z - (np.add.reduceat(z, cls.off) / sz_a)[cls.ti]
        cls.sd = math.sqrt(float(zc @ zc) / float(np.sum(sz_a - 1)))
        cls.zs = zc / cls.sd
        cls.base = X[:, :11].sum(axis=1)
        mx = np.maximum.reduceat(cls.base, cls.off)[cls.ti]
        ex = np.exp(cls.base - mx)
        cls.p0 = ex / np.add.reduceat(ex, cls.off)[cls.ti] / float(sz_a.size)

    def _run_scenario(
        self,
        n_draws: int,
        seed_base: int,
        uneven_qc_grid: tuple[float, ...] = pipe.BORDER_GATE_UNEVEN_QC_GRID,
        **kw: float,
    ) -> tuple[dict[str, int], list[dict[str, object]]]:
        counts = {
            "PASS_BORDER": 0,
            "FAIL_BORDER_ARTEFACT": 0,
            "AMBIGUOUS_BORDER_NOISE": 0,
            "AMBIGUOUS_BORDER_UNEVEN_RECOVERY": 0,
            "NUMERICAL_FAILURE": 0,
        }
        outs: list[dict[str, object]] = []
        b = kw.get("b", 0.0)
        gL = kw.get("gL", 0.0)
        gR = kw.get("gR", 0.0)
        q = kw.get("q", 0.254)
        noise = kw.get("noise", 0.0)
        scale = kw.get("scale", 1.0)
        lo = math.log(q / (1.0 - q))
        qL = expit(lo + gL * self.zs)
        qR = expit(lo + gR * self.zs)
        eta = self.base + b * self.zs
        mx = np.maximum.reduceat(eta, self.off)[self.ti]
        ex = np.exp(eta - mx)
        p = ex / np.add.reduceat(ex, self.off)[self.ti] / float(self.sz_a.size)
        n_tot = ((150529.0 / 1.2) * scale) / float(p @ (qL * qR))
        lam_c = n_tot * p * qL * qR
        add = (noise / (1.0 - noise)) * n_tot * float(p @ (qL * (1.0 - qR))) if noise > 0.0 else 0.0
        lam_l = n_tot * p * qL * (1.0 - qR) + add * self.p0
        lam_r = n_tot * p * qR * (1.0 - qL) + add * self.p0

        for k in range(n_draws):
            r = np.random.default_rng(seed_base + k)
            c_cnt = r.poisson(lam_c)
            l_cnt = r.poisson(lam_l)
            r_cnt = r.poisson(lam_r)
            ev_L = pipe.SparseDrawEvents(self.ti[l_cnt > 0], self.lc[l_cnt > 0], l_cnt[l_cnt > 0].astype(np.float64))
            ev_R = pipe.SparseDrawEvents(self.ti[r_cnt > 0], self.lc[r_cnt > 0], r_cnt[r_cnt > 0].astype(np.float64))
            ev_C = pipe.SparseDrawEvents(self.ti[c_cnt > 0], self.lc[c_cnt > 0], c_cnt[c_cnt > 0].astype(np.float64))
            res = pipe.evaluate_border_recovery_gate(
                self.src,
                ev_L,
                ev_R,
                ev_C,
                n_blocks=self.n_blocks,
                sd_within_f0=self.sd,
                f0_idx=self.f0,
                uneven_qc_grid=uneven_qc_grid,
            )
            counts[res["border_status"]] += 1
            outs.append(res)
        return counts, outs

    def test_pure_true_positive_and_antiphase_signals_pass(self) -> None:
        c_pos, o_pos = self._run_scenario(20, 3100, b=math.log(1.05))
        self.assertGreaterEqual(c_pos["PASS_BORDER"], 18, f"True OR=1.05 pass rate too low: {c_pos}")
        self.assertEqual(c_pos["NUMERICAL_FAILURE"], 0)
        # Verify Steer 180/183 required fields
        r0 = o_pos[0]
        for key in (
            "left_only_or",
            "right_only_or",
            "concordant_or",
            "border_corrected_or",
            "q_hat",
            "artefact_share_corr",
            "single_border_noise_flag",
            "border_caveat",
        ):
            self.assertIn(key, r0)
        self.assertEqual(r0["border_caveat"], "Border pass cannot rule out recovery bias shared identically by both borders")
        self.assertAlmostEqual(float(r0["q_hat"]), 0.254, delta=0.02)

        c_neg, _ = self._run_scenario(20, 3200, b=-math.log(1.05))
        # Ruling A (qC up to 0.55) allows rare sampling downgrades to AMBIGUOUS_BORDER_UNEVEN_RECOVERY
        # while maintaining >= 80% PASS (16/20) and >= 90% PASS+AMBIGUOUS_UNEVEN (18/20)
        self.assertGreaterEqual(c_neg["PASS_BORDER"], 16, f"True anti-phase OR=0.952 pass rate too low: {c_neg}")
        self.assertGreaterEqual(
            c_neg["PASS_BORDER"] + c_neg["AMBIGUOUS_BORDER_UNEVEN_RECOVERY"],
            18,
            f"True anti-phase OR=0.952 non-fail rate too low: {c_neg}",
        )

    def test_pure_symmetric_and_asymmetric_artefacts_blocked(self) -> None:
        c_sym, _ = self._run_scenario(20, 3300, gL=0.04, gR=0.04)
        self.assertEqual(c_sym["PASS_BORDER"], 0, f"Pure symmetric artefact leaked: {c_sym}")
        self.assertEqual(c_sym["FAIL_BORDER_ARTEFACT"], 20)

        c_lowq, _ = self._run_scenario(20, 3350, gL=0.04, gR=0.04, q=0.05)
        self.assertEqual(c_lowq["PASS_BORDER"], 0, f"Low-q symmetric artefact leaked: {c_lowq}")

        c_asym, _ = self._run_scenario(20, 3400, gL=0.05, gR=0.0)
        self.assertEqual(c_asym["PASS_BORDER"], 0, f"Asymmetric artefact leaked: {c_asym}")
        self.assertEqual(c_asym["FAIL_BORDER_ARTEFACT"], 20)

    def test_opus_part_d_artefact_mixtures_blocked(self) -> None:
        """Opus Part D mixtures (1.01+0.02, 1.02+0.03, 1.03+0.05) must have <= 5% PASS_BORDER."""
        for idx, (or_v, tilt) in enumerate(((1.01, 0.02), (1.02, 0.03), (1.03, 0.05))):
            cnts, outs = self._run_scenario(20, 3500 + idx * 100, b=math.log(or_v), gL=tilt, gR=tilt)
            self.assertLessEqual(
                cnts["PASS_BORDER"],
                1,
                f"Mixture OR={or_v} + tilt={tilt} passed too often: {cnts}",
            )
            med_art = float(np.median([float(o["artefact_share_corr"]) for o in outs]))
            self.assertGreaterEqual(med_art, 0.65)

    def test_noisy_single_border_calls_and_ambiguous_noise_status(self) -> None:
        # 25% noise under equal-q only -> mostly PASS_BORDER (artefact_share_corr ~ 0.40 < 0.50)
        c_25_eq, _ = self._run_scenario(20, 3800, uneven_qc_grid=(), b=math.log(1.05), noise=0.25)
        self.assertGreaterEqual(c_25_eq["PASS_BORDER"], 15, f"25% noise equal-q should mostly pass: {c_25_eq}")

        # Under Pass 41 Ruling A (uneven qC up to 0.55), 25% noise downgrades PASS -> AMBIGUOUS_BORDER_UNEVEN_RECOVERY!
        c_25_ra, _ = self._run_scenario(20, 3800, b=math.log(1.05), noise=0.25)
        self.assertEqual(c_25_ra["PASS_BORDER"], 0, f"25% noise under Ruling A should not PASS: {c_25_ra}")
        self.assertGreaterEqual(
            c_25_ra["AMBIGUOUS_BORDER_UNEVEN_RECOVERY"],
            12,
            f"25% noise under Ruling A should mostly downgrade to AMBIGUOUS_BORDER_UNEVEN_RECOVERY: {c_25_ra}",
        )

        # 60% & 75% noise -> ZERO false PASS_BORDER!
        c_60, o_60 = self._run_scenario(20, 3900, b=math.log(1.05), noise=0.60)
        self.assertEqual(c_60["PASS_BORDER"], 0, f"60% noise falsely passed: {c_60}")
        self.assertIn("artefact or noisy single-border calls", str(o_60[0]["border_status_meaning"]))
        c_75, _ = self._run_scenario(20, 4000, b=math.log(1.05), noise=0.75)
        self.assertEqual(c_75["PASS_BORDER"], 0, f"75% noise falsely passed: {c_75}")

        # Sparse / high-variance single-border strata (beta_corr CI crosses 0, p_cd > 0.025)
        # MUST trigger AMBIGUOUS_BORDER_NOISE cleanly!
        c_sp, o_sp = self._run_scenario(20, 4100, b=math.log(1.05), q=0.95, scale=0.05)
        self.assertGreater(c_sp["AMBIGUOUS_BORDER_NOISE"], 0, f"Expected AMBIGUOUS_BORDER_NOISE cases: {c_sp}")
        self.assertTrue(any(bool(o["single_border_noise_flag"]) for o in o_sp))

    def test_steer202_border_mutation_killers_and_ruling_a(self) -> None:
        """Kill Pass-41 Part-D border mutants (0.50->0.60 limit, q_hat left-only, L/R asym) & test Ruling A."""
        self.assertAlmostEqual(pipe.BORDER_GATE_EXPLAINED_FRAC_LIMIT, 0.50, places=12)
        n_b = 40
        rng = np.random.default_rng(7701)
        act = np.ones(n_b, dtype=bool)
        # Tight influence vectors so SE(beta_corr) ~ 0.004 and SE(diff_LR) ~ 0.003
        psi_L = rng.normal(0.0, 0.002 / math.sqrt(n_b), size=n_b)
        psi_R = rng.normal(0.0, 0.002 / math.sqrt(n_b), size=n_b)
        psi_C = rng.normal(0.0, 0.002 / math.sqrt(n_b), size=n_b)

        # 1. Mutant killer: BORDER_GATE_EXPLAINED_FRAC_LIMIT 0.50 -> 0.60
        # Choose q_hat = 0.25 (nC=1000, nL=3000, nR=3000 -> 2*(1-q)=1.50).
        # beta_C = 0.050, beta_L = beta_R = 0.032 -> delta_art = 0.018 -> share = 1.5*0.018/0.050 = 0.54!
        # With p_cd = 0.001 <= 0.025, MUST be FAIL_BORDER_ARTEFACT (would PASS if limit mutated to 0.60!).
        res_54 = pipe.classify_border_recovery_from_fits(
            beta_L=0.032, se_L=0.002, p_L=1e-10, n_L=3000.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.032, se_R=0.002, p_R=1e-10, n_R=3000.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.050, se_C=0.002, p_C=1e-10, n_C=1000.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.020, log_se=0.004, log_z=5.0, log_p=0.001, log_conv=True,
            sd_within_f0=1.0,
            uneven_qc_grid=(),
        )
        self.assertAlmostEqual(res_54["artefact_share_corr"], 0.54, places=5)
        self.assertEqual(res_54["border_status"], "FAIL_BORDER_ARTEFACT")
        self.assertTrue(res_54["fail_b_recovery"])
        # Ruling A MUST NOT turn FAIL_BORDER_ARTEFACT into AMBIGUOUS!
        res_54_ra = pipe.classify_border_recovery_from_fits(
            beta_L=0.032, se_L=0.002, p_L=1e-10, n_L=3000.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.032, se_R=0.002, p_R=1e-10, n_R=3000.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.050, se_C=0.002, p_C=1e-10, n_C=1000.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.020, log_se=0.004, log_z=5.0, log_p=0.001, log_conv=True,
            sd_within_f0=1.0,
            uneven_qc_grid=pipe.BORDER_GATE_UNEVEN_QC_GRID,
        )
        self.assertEqual(res_54_ra["border_status"], "FAIL_BORDER_ARTEFACT")

        # 2. Mutant killer: q_hat from left only (unequal n_L=1000 vs n_R=5000, n_C=1000)
        # True q_hat = 2000 / (2000 + 1000 + 5000) = 0.25 (left-only mutant gives 2000/4000 = 0.50!)
        res_q = pipe.classify_border_recovery_from_fits(
            beta_L=0.048, se_L=0.002, p_L=1e-10, n_L=1000.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.048, se_R=0.002, p_R=1e-10, n_R=5000.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.050, se_C=0.002, p_C=1e-10, n_C=1000.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.001, log_se=0.005, log_z=0.2, log_p=0.84, log_conv=True,
            sd_within_f0=1.0,
        )
        self.assertAlmostEqual(res_q["q_hat"], 0.25, places=6)

        # 3. Mutant killer: L/R asymmetry rule off (BOTH beta_L > 0 and beta_R > 0, NO sign oppose,
        # NO fail_b_recovery, NO fail_c_corr_reversed — ONLY p_LR <= 0.025!)
        res_asym = pipe.classify_border_recovery_from_fits(
            beta_L=0.070, se_L=0.002, p_L=1e-12, n_L=3000.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.030, se_R=0.002, p_R=1e-10, n_R=3000.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.050, se_C=0.002, p_C=1e-12, n_C=1000.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.000, log_se=0.005, log_z=0.0, log_p=1.0, log_conv=True,
            sd_within_f0=1.0,
        )
        self.assertFalse(res_asym["fail_a_sign"])
        self.assertFalse(res_asym["fail_a_oppose"])
        self.assertFalse(res_asym["fail_b_recovery"])
        self.assertFalse(res_asym["fail_c_corr_reversed"])
        self.assertTrue(res_asym["fail_a_asym"])
        self.assertEqual(res_asym["border_status"], "FAIL_BORDER_ARTEFACT")
        self.assertIn("rule_a_left_vs_right_asymmetry", res_asym["fail_reasons"])

        # 4. Ruling A (Steer 194): equal-q PASS downgraded to AMBIGUOUS_BORDER_UNEVEN_RECOVERY!
        # At q_hat=0.2538, beta_C=0.055, beta_L=beta_R=0.042 -> delta_art=0.013:
        #   equal-q share = 1.4924 * 0.013 / 0.055 = 0.3527 < 0.50 -> equal-q PASS_BORDER!
        #   Ruling A at qC=0.55: M = 4.367 -> share = 4.367 * 0.013 / 0.055 = 1.032 >= 0.50 -> AMBIGUOUS!
        res_eq_pass = pipe.classify_border_recovery_from_fits(
            beta_L=0.042, se_L=0.002, p_L=1e-12, n_L=442375.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.042, se_R=0.002, p_R=1e-12, n_R=442786.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.055, se_C=0.002, p_C=1e-12, n_C=150529.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.010, log_se=0.004, log_z=2.5, log_p=0.012, log_conv=True,
            sd_within_f0=1.0,
            uneven_qc_grid=(),
        )
        self.assertEqual(res_eq_pass["border_status"], "PASS_BORDER")
        res_ra_amb = pipe.classify_border_recovery_from_fits(
            beta_L=0.042, se_L=0.002, p_L=1e-12, n_L=442375.0, n_blocks_L=n_b, conv_L=True, psi_L=psi_L, active_L=act,
            beta_R=0.042, se_R=0.002, p_R=1e-12, n_R=442786.0, n_blocks_R=n_b, conv_R=True, psi_R=psi_R, active_R=act,
            beta_C=0.055, se_C=0.002, p_C=1e-12, n_C=150529.0, n_blocks_C=n_b, conv_C=True, psi_C=psi_C, active_C=act,
            log_delta=0.010, log_se=0.004, log_z=2.5, log_p=0.012, log_conv=True,
            sd_within_f0=1.0,
            uneven_qc_grid=pipe.BORDER_GATE_UNEVEN_QC_GRID,
        )
        self.assertEqual(res_ra_amb["border_status"], "AMBIGUOUS_BORDER_UNEVEN_RECOVERY")
        self.assertFalse(res_ra_amb["passes_border_gate"])
        self.assertTrue(res_ra_amb["ruling_a_downgraded_to_ambiguous"])
        self.assertGreater(res_ra_amb["max_artefact_share_uneven"], 1.0)
        self.assertEqual(len(res_ra_amb["uneven_recovery_grid"]), 5)
        # Verify exact coupled qL and multiplier at qC = 0.50
        pt50 = [r for r in res_ra_amb["uneven_recovery_grid"] if abs(r["qC"] - 0.50) < 1e-9][0]
        qh_e = res_ra_amb["q_hat"]
        exp_qL50 = qh_e * 0.50 / (1.0 - qh_e)
        exp_M50 = 2.0 * 0.50 / (1.0 - 1.0 + 2.0 * exp_qL50)
        self.assertAlmostEqual(pt50["qL"], exp_qL50, places=6)
        self.assertAlmostEqual(pt50["multiplier"], exp_M50, places=6)
        # Steer 197: corrected OR + 95% CI fields present and finite
        self.assertIn("or_corrected", res_ra_amb)
        self.assertIn("or_corrected_ci95_low", res_ra_amb)
        self.assertIn("or_corrected_ci95_high", res_ra_amb)
        self.assertLess(res_ra_amb["or_corrected_ci95_low"], res_ra_amb["or_corrected"])
        self.assertGreater(res_ra_amb["or_corrected_ci95_high"], res_ra_amb["or_corrected"])


class TestValidateOrder4Inputs(unittest.TestCase):
    """Verify Steer 177 [BLOCKING] hard validator rejects ALL 12+ Opus Part-D malformed faults."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.grid, cls.proj_info = pipe.build_order4_projectors(pipe.ALL_MASK_RADII)
        cls.n_blocks = 25
        cls.n_tiles = 50
        cls.pwm = _make_synthetic_pwm(seed=5001)
        seq_pk, e4, imm31, blk_idx, _ = _make_synthetic_packed_tiles(
            cls.n_tiles, cls.n_blocks, cands_per_tile=50, seed=5002
        )
        cls.seq_pk = seq_pk
        cls.e4 = e4
        cls.imm31 = imm31
        cls.blk_idx = blk_idx
        cls.uniq_blocks = np.arange(cls.n_blocks, dtype=np.int64)  # adjacent 100-kb blocks on chr10
        cls.tile_chroms = ["chr10"] * cls.n_tiles
        cls.packed_src = pipe.PackedTileSource(
            seq_pk, e4, cls.pwm, blk_idx, cls.proj_info, tile_imm31_mask=imm31, tile_chroms=cls.tile_chroms
        )
        Xs, sz = [], []
        for ch in cls.packed_src.iter_chunks(chunk_tiles=25):
            Xs.append(ch.X_chunk)
            sz.extend(ch.tile_sizes.tolist())
        cls.stacked_src = pipe.StackedTileSource(np.vstack(Xs), sz, blk_idx, tile_chroms=cls.tile_chroms)
        cls.cv_info = pipe.build_buffered_block_folds(
            cls.uniq_blocks, ["chr10"], np.ones(cls.n_blocks), n_folds=5, buffer_bp=100_000.0
        )
        cls.plants = [f"P{i:02d}" for i in range(17)]

        theta = np.zeros(20, dtype=np.float64)
        theta[:8] = 0.3
        # >= 1000 events per stratum so require_real_defaults=True passes cleanly
        cls.prim = _simulate_draw_from_source(cls.stacked_src, theta, events_per_tile=25, n_plants=17, seed=5010)
        # Concordant is an exact (shuffled-order) copy of primary!
        perm = np.random.default_rng(5011).permutation(cls.prim.tile_idx.size)
        cls.conc = pipe.SparseDrawEvents(
            cls.prim.tile_idx[perm].copy(),
            cls.prim.local_cand_idx[perm].copy(),
            cls.prim.weight[perm].copy(),
            cls.prim.plant_idx[perm].copy(),  # type: ignore[index]
        )
        cls.left = _simulate_draw_from_source(cls.stacked_src, theta, events_per_tile=30, n_plants=17, seed=5012)
        cls.right = _simulate_draw_from_source(cls.stacked_src, theta, events_per_tile=30, n_plants=17, seed=5013)

    def _valid_kwargs(self) -> dict[str, object]:
        return dict(
            tile_source=self.packed_src,
            primary_events=self.prim,
            left_only_events=self.left,
            right_only_events=self.right,
            concordant_events=self.conc,
            cv_info=self.cv_info,
            plant_names=self.plants,
            mask_radii=pipe.ALL_MASK_RADII,
            n_boot_spec=2000,
            expected_counts={
                "bound_B_primary_ts": int(self.prim.tile_idx.size),
                "left_only": int(self.left.tile_idx.size),
                "right_only": int(self.right.tile_idx.size),
            },
            dropped_unexplained=0,
            require_real_defaults=True,
        )

    def test_valid_baseline_passes(self) -> None:
        info = pipe.validate_order4_inputs(**self._valid_kwargs())  # type: ignore[arg-type]
        self.assertTrue(info["validated"])
        self.assertEqual(info["n_nuis"], 20)
        self.assertEqual(info["n_plants_active"], 17)
        self.assertGreater(info["min_cv_train_val_distance_bp"], 100_000.0)

    def test_all_malformed_faults_refused_with_value_error(self) -> None:
        Ev = pipe.SparseDrawEvents

        # 1. Concordant stratum does not match primary (both full-different AND single-coord mismatch
        # with identical plant_idx & weight to kill the concordant==primary coordinate mutant!)
        kw = self._valid_kwargs()
        kw["concordant_events"] = _simulate_draw_from_source(
            self.stacked_src, np.zeros(20), events_per_tile=25, n_plants=17, seed=5099
        )
        with self.assertRaisesRegex(ValueError, "concordant_events"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        kw = self._valid_kwargs()
        c_shift = self.prim.local_cand_idx.copy()
        c_shift[0] = (int(c_shift[0]) + 1) % int(self.packed_src.tile_sizes[self.prim.tile_idx[0]])
        kw["concordant_events"] = Ev(
            self.prim.tile_idx.copy(), c_shift, self.prim.weight.copy(), self.prim.plant_idx.copy()  # type: ignore[union-attr]
        )
        with self.assertRaisesRegex(ValueError, "concordant_events"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 2. Left and right strata identical (same object AND distinct copied array)
        kw = self._valid_kwargs()
        kw["right_only_events"] = self.left
        with self.assertRaisesRegex(ValueError, "left_only_events and right_only_events"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]
        kw = self._valid_kwargs()
        kw["right_only_events"] = Ev(
            self.left.tile_idx.copy(), self.left.local_cand_idx.copy(), self.left.weight.copy(), self.left.plant_idx.copy()  # type: ignore[union-attr]
        )
        with self.assertRaisesRegex(ValueError, "identical"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 3. Half primary events missing (fails expected_counts!)
        kw = self._valid_kwargs()
        half = np.arange(self.prim.tile_idx.size) % 2 == 0
        sub_p = Ev(self.prim.tile_idx[half], self.prim.local_cand_idx[half], self.prim.weight[half], self.prim.plant_idx[half])  # type: ignore[index]
        kw["primary_events"] = sub_p
        kw["concordant_events"] = sub_p
        with self.assertRaises(ValueError):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 4. Non-zero dropped_unexplained
        kw = self._valid_kwargs()
        kw["dropped_unexplained"] = 3
        with self.assertRaisesRegex(ValueError, "dropped_unexplained"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 5. Negative local_cand_idx (-3)
        kw = self._valid_kwargs()
        bad_c = self.prim.local_cand_idx.copy()
        bad_c[0] = -3
        bad_ev = Ev(self.prim.tile_idx, bad_c, self.prim.weight, self.prim.plant_idx)
        kw["primary_events"] = bad_ev
        kw["concordant_events"] = bad_ev
        with self.assertRaisesRegex(ValueError, "negative local_cand_idx"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 6. local_cand_idx past end of own tile
        kw = self._valid_kwargs()
        oob_c = self.prim.local_cand_idx.copy()
        oob_c[10] = int(self.packed_src.tile_sizes[self.prim.tile_idx[10]])
        oob_ev = Ev(self.prim.tile_idx, oob_c, self.prim.weight, self.prim.plant_idx)
        kw["primary_events"] = oob_ev
        kw["concordant_events"] = oob_ev
        with self.assertRaisesRegex(ValueError, "local_cand_idx="):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 7. NaN weight
        kw = self._valid_kwargs()
        w_nan = self.prim.weight.copy()
        w_nan[5] = np.nan
        ev_nan = Ev(self.prim.tile_idx, self.prim.local_cand_idx, w_nan, self.prim.plant_idx)
        kw["primary_events"] = ev_nan
        kw["concordant_events"] = ev_nan
        with self.assertRaisesRegex(ValueError, "non-finite"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 8. Negative weights on 5%
        kw = self._valid_kwargs()
        w_neg = np.where(np.arange(self.prim.weight.size) % 20 == 0, -1.0, 1.0)
        ev_neg = Ev(self.prim.tile_idx, self.prim.local_cand_idx, w_neg, self.prim.plant_idx)
        kw["primary_events"] = ev_neg
        kw["concordant_events"] = ev_neg
        with self.assertRaisesRegex(ValueError, "non-positive"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 9. plant_idx missing (None)
        kw = self._valid_kwargs()
        ev_nop = Ev(self.prim.tile_idx, self.prim.local_cand_idx, self.prim.weight, None)
        kw["primary_events"] = ev_nop
        kw["concordant_events"] = ev_nop
        with self.assertRaisesRegex(ValueError, "plant_idx is required"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 10. 16 plants with last id -1
        kw = self._valid_kwargs()
        p_neg = np.where(self.prim.plant_idx == 16, -1, self.prim.plant_idx)  # type: ignore[arg-type]
        ev_pneg = Ev(self.prim.tile_idx, self.prim.local_cand_idx, self.prim.weight, p_neg)
        kw["primary_events"] = ev_pneg
        kw["concordant_events"] = ev_pneg
        with self.assertRaisesRegex(ValueError, "plant_idx out of bounds"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 11. Plant 16 has 0 events (only 16 active plants)
        kw = self._valid_kwargs()
        p_miss = np.where(self.prim.plant_idx == 16, 0, self.prim.plant_idx)  # type: ignore[arg-type]
        ev_pmiss = Ev(self.prim.tile_idx, self.prim.local_cand_idx, self.prim.weight, p_miss)
        kw["primary_events"] = ev_pmiss
        kw["concordant_events"] = ev_pmiss
        with self.assertRaisesRegex(ValueError, "empty plants"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 12. 20 plant names instead of 17
        kw = self._valid_kwargs()
        kw["plant_names"] = [f"P{i:02d}" for i in range(20)]
        with self.assertRaisesRegex(ValueError, "Expected exactly 17 plants"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 13. Zero motif matrix
        kw = self._valid_kwargs()
        kw["tile_source"] = pipe.PackedTileSource(
            self.seq_pk, self.e4, np.zeros((31, 4)), self.blk_idx, self.proj_info, tile_imm31_mask=self.imm31
        )
        with self.assertRaisesRegex(ValueError, "Motif PWM"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 14. CV folds with no spatial buffer (buffer_bp=0.0)
        kw = self._valid_kwargs()
        kw["cv_info"] = pipe.build_buffered_block_folds(
            self.uniq_blocks, ["chr10"], np.ones(self.n_blocks), n_folds=5, buffer_bp=0.0
        )
        with self.assertRaisesRegex(ValueError, "Spatial CV buffer violated"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 15. Non-DEV chromosomes in folds AND in tile_chroms
        kw = self._valid_kwargs()
        kw["cv_info"] = pipe.build_buffered_block_folds(
            self.uniq_blocks, ["chr2"], np.ones(self.n_blocks), n_folds=5, buffer_bp=100_000.0
        )
        with self.assertRaisesRegex(ValueError, "Non-DEV chromosomes"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]
        kw = self._valid_kwargs()
        kw["tile_chroms"] = ["chr3"] * self.n_tiles
        with self.assertRaisesRegex(ValueError, "Non-DEV chromosomes"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 16. Missing primary mask ±10, or n_boot_spec < 2000 in real mode
        kw = self._valid_kwargs()
        kw["mask_radii"] = (7,)
        with self.assertRaisesRegex(ValueError, "Primary mask ±10"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]
        kw = self._valid_kwargs()
        kw["n_boot_spec"] = 5
        with self.assertRaisesRegex(ValueError, "n_boot_spec >= 2000"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 17. Empty or tiny left/right strata (300 each) in real mode
        kw = self._valid_kwargs()
        kw["expected_counts"] = None
        kw["left_only_events"] = Ev(self.left.tile_idx[:300], self.left.local_cand_idx[:300], self.left.weight[:300])
        with self.assertRaisesRegex(ValueError, "below minimum required"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]

        # 18. 18-column tile_source refused under real defaults
        kw = self._valid_kwargs()
        kw["tile_source"] = pipe.PackedTileSource(
            self.seq_pk, self.e4, self.pwm, self.blk_idx, self.proj_info, nuisance_dim=18
        )
        with self.assertRaisesRegex(ValueError, "expected_n_nuis=20"):
            pipe.validate_order4_inputs(**kw)  # type: ignore[arg-type]


class TestComputeOrder4VerdictAndRealEntrypoint(unittest.TestCase):
    """Verify Steer 179 [BLOCKING] deterministic verdict engine & locked real entrypoint."""

    @staticmethod
    def _mock_gate_res(
        *,
        or_hat: float = 1.08,
        or_ci95: tuple[float, float] = (1.06, 1.10),
        p_col1: float = 1e-12,
        cols: tuple[bool, bool, bool, bool, bool] = (True, True, True, True, True),
        border_status: str = "PASS_BORDER",
        numerical_failure: bool = False,
        or_corrected: float | None = None,
        or_corrected_ci95: tuple[float, float] | None = None,
    ) -> dict[str, object]:
        def _b(ok: bool) -> dict[str, object]:
            return {"pass_count": 1 if ok else 0, "n_reps": 1, "rate": 1.0 if ok else 0.0, "wilson_ci95_approx": [0.0, 1.0]}

        diag: dict[str, object] = {
            "col1_or_hat": or_hat,
            "col1_mean_or_hat": or_hat,
            "col1_or_ci95": [or_ci95[0], or_ci95[1]],
            "col1_p_block": p_col1,
            "col1_mean_p_block": p_col1,
            "col1_beta_hat": math.log(or_hat) if (math.isfinite(or_hat) and or_hat > 0) else float("nan"),
            "col5_border_status": border_status,
        }
        if or_corrected is not None:
            diag["col5_or_corrected"] = or_corrected
        if or_corrected_ci95 is not None:
            diag["col5_or_corrected_ci95"] = [or_corrected_ci95[0], or_corrected_ci95[1]]
            diag["col5_or_corrected_ci95_low"] = or_corrected_ci95[0]
            diag["col5_or_corrected_ci95_high"] = or_corrected_ci95[1]

        return {
            "border_gate_evaluated": True,
            "numerical_failure": numerical_failure,
            "numerical_failure_reasons": ["forced_test"] if numerical_failure else [],
            "waterfall": {
                "col1_fixed_score": _b(cols[0]),
                "col2_pos_oof_gain": _b(cols[1]),
                "col3_beats_rivals_76_live": _b(cols[2]),
                "col4_coding_comb_and_lopo": _b(cols[3]),
                "col5_border_recovery_gate": _b(cols[4]),
            },
            "step_diagnostics": diag,
        }

    def test_verdict_all_deterministic_branches(self) -> None:
        # 1. Clean positive OR >= 1.05 + consistent ±15 + thinned_10kb Col-1 consistent (even with thinned Col-4 FAIL!)
        pm10 = self._mock_gate_res(or_hat=1.08, or_ci95=(1.06, 1.10))
        pm15 = self._mock_gate_res(or_hat=1.07, or_ci95=(1.05, 1.09))
        thin = self._mock_gate_res(
            or_hat=1.07, or_ci95=(1.02, 1.12), p_col1=0.004, cols=(True, True, False, False, False)
        )
        v1 = pipe.compute_order4_verdict(
            pm10,
            sensitivity_mask_results={"pm15": pm15},
            secondary_endpoint_results={"thinned_10kb": thin},
        )
        self.assertEqual(v1.verdict, "PASS")
        self.assertEqual(v1.sub_label, "PASS_MEETS_OR_MIN")
        self.assertEqual(v1.direction, "positive")
        self.assertTrue(v1.meets_or_min_1p05)
        self.assertTrue(v1.thinned_10kb_col1_consistent)

        # 2. Significant positive below OR_min = 1.05
        v2 = pipe.compute_order4_verdict(self._mock_gate_res(or_hat=1.03, or_ci95=(1.02, 1.04)))
        self.assertEqual(v2.verdict, "PASS")
        self.assertEqual(v2.sub_label, "PASS_SIGNIFICANT_BELOW_OR_MIN")
        self.assertFalse(v2.meets_or_min_1p05)
        self.assertIn("BELOW_OR_MIN_1P05", v2.reason_codes)

        # 3. Clean anti-phase negative OR <= 1/1.05
        v3 = pipe.compute_order4_verdict(
            self._mock_gate_res(or_hat=0.92, or_ci95=(0.90, 0.94)),
            sensitivity_mask_results={"pm15": self._mock_gate_res(or_hat=0.93, or_ci95=(0.91, 0.95))},
        )
        self.assertEqual(v3.verdict, "PASS")
        self.assertEqual(v3.sub_label, "PASS_ANTI_PHASE_MEETS_OR_MIN")
        self.assertEqual(v3.direction, "negative_anti_phase")
        self.assertTrue(v3.meets_or_min_1p05)
        self.assertIn("anti-phase", v3.summary_text)

        # 4. Mask disagreement (±10 positive vs ±15 negative) -> AMBIGUOUS
        v4 = pipe.compute_order4_verdict(
            pm10,
            sensitivity_mask_results={"pm15": self._mock_gate_res(or_hat=0.97, or_ci95=(0.95, 0.99))},
        )
        self.assertEqual(v4.verdict, "AMBIGUOUS")
        self.assertEqual(v4.sub_label, "AMBIGUOUS_MASK_DISAGREEMENT")
        self.assertIn("MASK_PM10_VS_PM15_SIGN_MISMATCH", v4.reason_codes)

        # 5. Border AMBIGUOUS_BORDER_NOISE -> AMBIGUOUS
        v5 = pipe.compute_order4_verdict(
            self._mock_gate_res(cols=(True, True, True, True, False), border_status="AMBIGUOUS_BORDER_NOISE")
        )
        self.assertEqual(v5.verdict, "AMBIGUOUS")
        self.assertEqual(v5.sub_label, "AMBIGUOUS_BORDER_NOISE")

        # 6. Border FAIL_BORDER_ARTEFACT -> FAIL
        v6 = pipe.compute_order4_verdict(
            self._mock_gate_res(cols=(True, True, True, True, False), border_status="FAIL_BORDER_ARTEFACT")
        )
        self.assertEqual(v6.verdict, "FAIL")
        self.assertEqual(v6.sub_label, "FAIL_BORDER_ARTEFACT")

        # 7. Col-1 null -> FAIL_NO_SIGNAL
        v7 = pipe.compute_order4_verdict(
            self._mock_gate_res(or_hat=1.002, or_ci95=(0.99, 1.01), p_col1=0.72, cols=(False, False, False, False, False))
        )
        self.assertEqual(v7.verdict, "FAIL")
        self.assertEqual(v7.sub_label, "FAIL_NO_SIGNAL")
        self.assertEqual(v7.direction, "none")

        # 8. Numerical failure -> NUMERICAL_FAILURE (never FAIL!)
        v8 = pipe.compute_order4_verdict(
            self._mock_gate_res(cols=(False, False, False, False, False), border_status="NUMERICAL_FAILURE", numerical_failure=True)
        )
        self.assertEqual(v8.verdict, "NUMERICAL_FAILURE")
        self.assertIn("NUMERICAL_FAILURE_CONVERGENCE", v8.reason_codes)

        # 9. Thinned 10-kb significant opposite-sign reversal -> AMBIGUOUS
        thin_opp = self._mock_gate_res(
            or_hat=0.92, or_ci95=(0.88, 0.96), p_col1=0.001, cols=(True, False, False, False, False)
        )
        v9 = pipe.compute_order4_verdict(pm10, secondary_endpoint_results={"thinned_10kb": thin_opp})
        self.assertEqual(v9.verdict, "AMBIGUOUS")
        self.assertFalse(v9.thinned_10kb_col1_consistent)

    def test_steer202_verdict_mutation_killers_steers194_196_197_200(self) -> None:
        """Kill Pass-41 Part-D verdict mutants and verify Steers 194, 196, 197, 200."""
        pm10 = self._mock_gate_res(or_hat=1.08, or_ci95=(1.06, 1.10), or_corrected=1.082, or_corrected_ci95=(1.055, 1.110))

        # 1. Mutant killer: pm15 CI-disjoint attenuation branch (same sign >1, col1=False, disjoint CI)
        pm15_disjoint = self._mock_gate_res(
            or_hat=1.01, or_ci95=(0.99, 1.03), p_col1=0.32, cols=(False, False, False, False, False)
        )
        v_pm15_att = pipe.compute_order4_verdict(pm10, sensitivity_mask_results={"pm15": pm15_disjoint})
        self.assertEqual(v_pm15_att.verdict, "AMBIGUOUS")
        self.assertEqual(v_pm15_att.sub_label, "AMBIGUOUS_MASK_DISAGREEMENT")
        self.assertIn("MASK_PM10_VS_PM15_ATTENUATION_DISAGREEMENT", v_pm15_att.reason_codes)

        # 2. Mutant killer: thinned_10kb CI-overlap check (same sign >1, disjoint CI -> AMBIGUOUS)
        thin_disjoint = self._mock_gate_res(
            or_hat=1.02, or_ci95=(1.005, 1.035), p_col1=0.01, cols=(True, False, False, False, False)
        )
        v_thin_ci = pipe.compute_order4_verdict(pm10, secondary_endpoint_results={"thinned_10kb": thin_disjoint})
        self.assertEqual(v_thin_ci.verdict, "AMBIGUOUS")
        self.assertEqual(v_thin_ci.sub_label, "AMBIGUOUS_THINNED_10KB_INCONSISTENT")
        self.assertFalse(v_thin_ci.thinned_10kb_col1_consistent)

        # 2b. Steer 200: ANY thinned opposite-sign reversal (even non-significant!) downgrades to AMBIGUOUS
        thin_nonsig_opp = self._mock_gate_res(
            or_hat=0.99, or_ci95=(0.93, 1.07), p_col1=0.72, cols=(False, False, False, False, False)
        )
        v_thin_opp_ns = pipe.compute_order4_verdict(pm10, secondary_endpoint_results={"thinned_10kb": thin_nonsig_opp})
        self.assertEqual(v_thin_opp_ns.verdict, "AMBIGUOUS")
        self.assertFalse(v_thin_opp_ns.thinned_10kb_col1_consistent)

        # 3. Mutant killer: sensitivity-mask numerical failure MUST return NUMERICAL_FAILURE
        pm7_nf = self._mock_gate_res(
            or_hat=float("nan"), cols=(False, False, False, False, False), border_status="NUMERICAL_FAILURE", numerical_failure=True
        )
        v_sens_nf = pipe.compute_order4_verdict(pm10, sensitivity_mask_results={"pm7": pm7_nf})
        self.assertEqual(v_sens_nf.verdict, "NUMERICAL_FAILURE")
        self.assertIn("NUMERICAL_FAILURE_PM7", v_sens_nf.reason_codes)

        # 4. Steer 194 (Ruling A): AMBIGUOUS_BORDER_UNEVEN_RECOVERY maps to verdict AMBIGUOUS
        v_ra = pipe.compute_order4_verdict(
            self._mock_gate_res(cols=(True, True, True, True, False), border_status="AMBIGUOUS_BORDER_UNEVEN_RECOVERY")
        )
        self.assertEqual(v_ra.verdict, "AMBIGUOUS")
        self.assertEqual(v_ra.sub_label, "AMBIGUOUS_BORDER_UNEVEN_RECOVERY")
        self.assertIn("PRIMARY_COL5_BORDER_UNEVEN_RECOVERY_AMBIGUOUS", v_ra.reason_codes)

        # 5. Steer 196: FAIL_BORDER_ARTEFACT summary names "artefact or noisy single-border calls"
        v_fail_b = pipe.compute_order4_verdict(
            self._mock_gate_res(cols=(True, True, True, True, False), border_status="FAIL_BORDER_ARTEFACT")
        )
        self.assertEqual(v_fail_b.verdict, "FAIL")
        self.assertIn("artefact or noisy single-border calls", v_fail_b.border_status_meaning)
        self.assertIn("artefact or noisy single-border calls", v_fail_b.summary_text)

        # 6. Steer 197: uncorrected OR >= 1.05 (1.059) while corrected OR < 1.05 (1.035) -> flagged!
        pm10_uncorr_only = self._mock_gate_res(
            or_hat=1.059, or_ci95=(1.045, 1.073), or_corrected=1.035, or_corrected_ci95=(1.018, 1.052)
        )
        v_197 = pipe.compute_order4_verdict(pm10_uncorr_only)
        self.assertEqual(v_197.verdict, "PASS")
        self.assertEqual(v_197.sub_label, "PASS_SIGNIFICANT_BELOW_OR_MIN")
        self.assertFalse(v_197.meets_or_min_1p05)
        self.assertTrue(v_197.meets_or_min_1p05_uncorrected)
        self.assertFalse(v_197.meets_or_min_1p05_corrected)
        self.assertTrue(v_197.uncorrected_only_meets_or_min)
        self.assertAlmostEqual(float(v_197.or_corrected or 0.0), 1.035, places=6)
        self.assertAlmostEqual(float(v_197.or_corrected_ci95_low or 0.0), 1.018, places=6)
        self.assertAlmostEqual(float(v_197.or_corrected_ci95_high or 0.0), 1.052, places=6)
        self.assertIn("UNCORRECTED_ONLY_MEETS_OR_MIN_1P05", v_197.reason_codes)
        self.assertIn("pre-detection", v_197.or_min_scale_note)
        self.assertIn("1.046", v_197.or_min_scale_note)
        self.assertIn("ONLY on the uncorrected observed OR", v_197.summary_text)

        # 7. Steer 200: non_gating_conflicts lists ±7, ±8, ±15 border fail, and secondary conflicts/failures even on PASS!
        v_200 = pipe.compute_order4_verdict(
            pm10,
            sensitivity_mask_results={
                "pm7": self._mock_gate_res(or_hat=0.96, or_ci95=(0.94, 0.98), p_col1=1e-4, cols=(True, False, False, False, False)),
                "pm8": self._mock_gate_res(or_hat=1.02, or_ci95=(1.01, 1.03), p_col1=0.002, cols=(True, True, False, False, False)),
                "pm15": self._mock_gate_res(or_hat=1.07, or_ci95=(1.05, 1.09), cols=(True, True, True, True, False), border_status="FAIL_BORDER_ARTEFACT"),
            },
            secondary_endpoint_results={
                "thinned_10kb": self._mock_gate_res(or_hat=1.07, or_ci95=(1.02, 1.12), p_col1=0.004, cols=(True, False, False, False, False)),
                "bound_B_strict": self._mock_gate_res(or_hat=0.95, or_ci95=(0.93, 0.97), p_col1=1e-5, cols=(True, False, False, False, False)),
                "clean_bound_B_ts": self._mock_gate_res(or_hat=float("nan"), cols=(False, False, False, False, False), numerical_failure=True),
            },
        )
        self.assertEqual(v_200.verdict, "PASS")
        conflict_sources = {c["source"] for c in v_200.non_gating_conflicts}
        self.assertEqual(conflict_sources, {"pm7", "pm8", "pm15", "bound_B_strict", "clean_bound_B_ts"})
        self.assertTrue(all(c["gating"] is False for c in v_200.non_gating_conflicts))
        self.assertIn("Non-gating conflicts/numerical failures noted", v_200.summary_text)
        self.assertIn("pm7", v_200.summary_text)
        self.assertIn("clean_bound_B_ts", v_200.summary_text)

    def test_steer199_retired_entrypoint_and_steer192_npz_exact_recomputation(self) -> None:
        """Verify Steer 199 retired run_order4_real_dev AND Steer 192 bit-identical .npz gate recomputation."""
        # Steer 199: run_order4_real_dev refuses EVEN WITH a valid lock file
        with tempfile.TemporaryDirectory() as tmpdir:
            lp = Path(tmpdir) / "valid_lock.json"
            lp.write_text(json.dumps({"authorized_by": "O.J.R.", "allow_real_dev_order4": True}), encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "RETIRED.*exp_a_order4_runner.py"):
                pipe.run_order4_real_dev(lock_path=lp)

        # Steer 192: run full 5-gate pipeline with Model 3 + return_evidence_arrays=True, archive to .npz,
        # and verify recompute_gates_from_evidence_npz reproduces EVERY gate bit-identically!
        grid, proj_info = pipe.build_order4_projectors((10,))
        n_blocks = 40
        n_tiles = 120
        pwm = _make_synthetic_pwm(seed=6001)
        seq_pk, e4, imm31, blk_idx, uniq_blks = _make_synthetic_packed_tiles(
            n_tiles, n_blocks, cands_per_tile=60, seed=6002
        )
        t_chroms = ["chr10"] * n_tiles
        packed_src = pipe.PackedTileSource(
            seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31, tile_chroms=t_chroms
        )
        Xs, Z10s, Xp10s, sz = [], [], [], []
        for ch in packed_src.iter_chunks(chunk_tiles=40, mask_radius=10, include_pos_flank=True):
            Xs.append(ch.X_chunk)
            Z10s.append(ch.Z_chunk)
            Xp10s.append(ch.X_pos_chunk)
            sz.extend(ch.tile_sizes.tolist())
        src = pipe.StackedTileSource(
            np.vstack(Xs),
            sz,
            blk_idx,
            Z_by_mask={10: np.vstack(Z10s)},
            X_pos_by_mask={10: np.vstack(Xp10s)},
            tile_chroms=t_chroms,
        )
        cv_info = pipe.build_buffered_block_folds(uniq_blks, ["chr10"], np.ones(n_blocks), n_folds=5, buffer_bp=100_000.0)
        plants = [f"P{i:02d}" for i in range(17)]
        z_f0 = src.Z_by_mask[10][:, grid.f0_index]
        sd = float(np.std(z_f0))
        theta = np.zeros(20, dtype=np.float64)
        theta[:8] = 0.35
        ev_C = _simulate_draw_from_source(src, theta, z_col=z_f0, beta_z=math.log(1.25) / sd, events_per_tile=40, seed=6010)
        ev_L = _simulate_draw_from_source(src, theta, z_col=z_f0, beta_z=math.log(1.25) / sd, events_per_tile=50, seed=6011)
        ev_R = _simulate_draw_from_source(src, theta, z_col=z_f0, beta_z=math.log(1.25) / sd, events_per_tile=50, seed=6012)

        cv_scores = pipe.fit_order4_cv_and_scores_batch(
            src, [ev_C], cv_info, grid, mask_radius=10, n_plants=17, include_model3=True, exact_oof_f0=True
        )
        border_live = pipe.evaluate_border_recovery_gate(
            src, ev_L, ev_R, ev_C, n_blocks=n_blocks, sd_within_f0=float(cv_scores["sd_within"][grid.f0_index]),
            mask_radius=10, f0_idx=int(grid.f0_index), return_evidence_arrays=True
        )
        gates_live = pipe.evaluate_order4_gates(
            cv_scores, cv_info, grid, proj_info, plants,
            border_gate_results=border_live, n_boot_spec=200, seed=6123
        )
        # Ensure live gate output stays 100% JSON-serializable even when return_evidence_arrays=True!
        json.dumps(gates_live)

        ev_arrays = pipe.extract_order4_evidence_arrays(
            cv_scores, cv_info, grid, proj_info, plants,
            border_gate_result=border_live, border_block_ids=cv_info["blk_ids"],
            n_boot_spec=200, seed=6123
        )
        self.assertEqual(ev_arrays["freqs_bp"].shape, (91,))
        self.assertEqual(ev_arrays["oof_dll_per_freq"].shape, (1, 91))
        self.assertEqual(ev_arrays["per_rival_gains"].shape, (1, 76))
        self.assertEqual(ev_arrays["border_psi_conc"].shape, (n_blocks,))

        with tempfile.TemporaryDirectory() as tmpdir:
            npz_path = Path(tmpdir) / "evidence_pm10.npz"
            np.savez_compressed(npz_path, **ev_arrays)
            gates_recomp = pipe.recompute_gates_from_evidence_npz(npz_path, grid=grid, proj_info=proj_info)
            border_recomp = pipe.recompute_border_gate_from_evidence_npz(npz_path)

        # Bit-identical JSON equality between live gates and .npz-recomputed gates!
        self.assertEqual(json.dumps(gates_live, sort_keys=True), json.dumps(gates_recomp, sort_keys=True))
        border_live_json = {k: v for k, v in border_live.items() if k != "evidence_arrays"}
        self.assertEqual(json.dumps(border_live_json, sort_keys=True), json.dumps(border_recomp, sort_keys=True))


if __name__ == "__main__":
    unittest.main()
