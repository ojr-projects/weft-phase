"""Unit tests for Paramecium Exp B paired retention model & Order-2/3 blinded harness.

Tests FWL QR exact parity vs dense WLS, CR2 + Bell-McCaffrey df + wild-cluster
variance, 91-freq specificity margin & wrong-period rejection, WGD1-grouped OOF
Delta LL, broken i.i.d. binomial oracle inflation, TOST/logit roundtrip, and
fail-closed VAULT_FINAL rejection. Zero AST `assert` statements (`python3 -O`).
"""
from __future__ import annotations

import ast
import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.special import expit

from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import load_paramecium_lock
from investigations.tree_of_life.paramecium_exp_b import exp_b_retention_model as rm


def _make_synthetic_panel(
    seed: int = 1234, *, n_clusters: int = 30, cluster_sizes: np.ndarray | None = None,
    phi_rep: float = 2.04, beta_logit: float = 0.0, target_freq_idx: int = 44,
    cluster_shock_sd: float = 0.45,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    sizes = np.full(n_clusters, 25, dtype=np.int64) if cluster_sizes is None else np.asarray(cluster_sizes, dtype=np.int64)
    n = int(np.sum(sizes))
    comp_ids = np.repeat(np.array([f"comp_{g:03d}" for g in range(sizes.size)]), sizes)
    grid = build_competitor_grid()
    x_91 = rng.standard_normal((n, grid.n_freqs))
    # Add realistic local frequency correlation around target band
    for df in (-1, 1):
        if 0 <= target_freq_idx + df < grid.n_freqs:
            x_91[:, target_freq_idx + df] = 0.7 * x_91[:, target_freq_idx] + math.sqrt(1.0 - 0.49) * x_91[:, target_freq_idx + df]
    x_91 = (x_91 - x_91.mean(axis=0)) / x_91.std(axis=0)
    z_raw = np.column_stack([np.ones(n), rng.standard_normal((n, 6))])
    z_orth = rm.orthonormalize_nuisance(z_raw)
    c_shocks = np.repeat(rng.normal(0.0, cluster_shock_sd, size=sizes.size), sizes)
    eta_base = -1.75 + 0.3 * z_raw[:, 1] - 0.25 * z_raw[:, 2] + c_shocks
    m1 = rng.integers(40, 80, size=n).astype(np.float64)
    m2 = rng.integers(60, 120, size=n).astype(np.float64)

    def _draw_bb(m_v: np.ndarray, shift: float) -> np.ndarray:
        p_v = expit(np.clip(eta_base + shift + beta_logit * x_91[:, target_freq_idx], -10.0, 10.0))
        rho = np.clip((phi_rep - 1.0) / np.maximum(m_v - 1.0, 1.0), 1e-6, 0.95)
        conc = (1.0 - rho) / rho
        p_d = rng.beta(np.maximum(p_v * conc, 1e-4), np.maximum((1.0 - p_v) * conc, 1e-4))
        return rng.binomial(m_v.astype(np.int64), np.clip(p_d, 0.0, 1.0)).astype(np.float64)

    k1 = _draw_bb(m1, -0.18)
    k2 = _draw_bb(m2, +0.18)
    return x_91, k1, m1, k2, m2, z_orth, comp_ids, sizes


import math


class TestParameciumExpBRetentionModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lock = load_paramecium_lock()
        cls.grid = build_competitor_grid()
        cls.dev_scaf = sorted(cls.lock["dev_scaffold_set"])[0]
        cls.vault_scaf = sorted(cls.lock["vault_final_scaffold_set"])[0]
        cls.dev_num = int(cls.dev_scaf.split("_")[1])
        cls.vault_num = int(cls.vault_scaf.split("_")[1])

    def test_zero_ast_asserts_and_loc_ceiling(self) -> None:
        model_path = Path(rm.__file__).resolve()
        stage23_path = model_path.with_name("stage23_retention_cal_power.py")
        test_path = Path(__file__).resolve()
        for p, limit in ((model_path, 600), (stage23_path, 600), (test_path, 650)):
            if not p.is_file():
                continue
            src = p.read_text(encoding="utf-8")
            self.assertLessEqual(len(src.splitlines()), limit, f"{p.name} exceeds {limit} LOC")
            asserts = [n for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Assert)]
            self.assertEqual(len(asserts), 0, f"Found {len(asserts)} AST assert(s) in {p.name}")

    def test_fwl_qr_exact_parity_vs_dense_wls(self) -> None:
        x_91, k1, m1, k2, m2, z_orth, comp_ids, _ = _make_synthetic_panel(seed=101, beta_logit=0.12)
        nc = rm.fit_paired_null_model(k1, m1, k2, m2, z_orth, comp_ids, build_fold_cache=False)
        scan = rm.scan_91freq_fwl_cr2(x_91, nc, self.grid, n_boot=99, seed=11)

        n, p = z_orth.shape
        z_st = np.zeros((2 * n, p + 1), dtype=np.float64)
        z_st[:n, :p], z_st[n:, :p], z_st[n:, p] = z_orth, z_orth, 1.0
        w_st = np.concatenate([nc.w1, nc.w2])
        r_st = np.concatenate([nc.r1, nc.r2])
        y_work = r_st / w_st

        for fi in (0, 19, 44, 70, 89, 90):
            x_f = x_91[:, fi]
            x_s = (x_f - np.mean(x_f)) / np.std(x_f)
            x_st = np.concatenate([x_s, x_s])
            design = np.column_stack([z_st, x_st])
            # Dense WLS solve: (D^T W D) theta = D^T (W y_work) = D^T r_st
            theta = np.linalg.solve((design.T * w_st) @ design, design.T @ r_st)
            beta_dense = float(theta[-1])
            self.assertAlmostEqual(
                float(scan["beta_91"][fi]), beta_dense, places=10,
                msg=f"FWL QR vs dense WLS mismatch at freq idx {fi}",
            )

    def test_cr2_bm_df_and_wild_cluster_variance(self) -> None:
        # Equal-sized clusters: BM df must approach G - 1
        x_91, k1, m1, k2, m2, z_orth, comp_ids, _ = _make_synthetic_panel(
            seed=202, n_clusters=24, cluster_sizes=np.full(24, 20), beta_logit=0.0,
        )
        nc = rm.fit_paired_null_model(k1, m1, k2, m2, z_orth, comp_ids, build_fold_cache=False)
        scan_eq = rm.scan_91freq_fwl_cr2(x_91, nc, self.grid, n_boot=199, seed=21)
        self.assertGreater(scan_eq["df_bm_f0"], 18.0)
        self.assertLessEqual(scan_eq["df_bm_f0"], 23.01)

        # Heavily unbalanced clusters (giant block like Paramecium Kish N_eff): BM df << G - 1
        unbal = np.array([180, 120, 80] + [10] * 21, dtype=np.int64)
        x_u, k1_u, m1_u, k2_u, m2_u, z_u, c_u, _ = _make_synthetic_panel(
            seed=203, n_clusters=24, cluster_sizes=unbal, beta_logit=0.0,
        )
        nc_u = rm.fit_paired_null_model(k1_u, m1_u, k2_u, m2_u, z_u, c_u, build_fold_cache=False)
        scan_u = rm.scan_91freq_fwl_cr2(x_u, nc_u, self.grid, n_boot=199, seed=22)
        self.assertLess(scan_u["df_bm_f0"], 10.0)
        self.assertGreaterEqual(scan_u["df_bm_f0"], 2.0)
        self.assertTrue(0.0 < scan_u["p_wild_f0"] <= 1.0)
        self.assertAlmostEqual(
            scan_u["p_primary_f0"], max(scan_u["p_cr2_t_f0"], scan_u["p_wild_f0"]), places=12,
        )

    def test_91freq_specificity_and_wrong_period_rejection(self) -> None:
        # On-target 10.3 bp injection -> must promote and beat all 77 off-band rivals
        x_on, k1, m1, k2, m2, z_o, comp, _ = _make_synthetic_panel(
            seed=301, n_clusters=32, beta_logit=0.35, target_freq_idx=44, cluster_shock_sd=0.15,
        )
        res_on = rm.evaluate_full_retention_model(
            x_on, k1, m1, k2, m2, z_o, comp, self.grid, n_boot=199, seed=31,
        )
        self.assertTrue(res_on["scan"]["beats_all_77_offband"])
        self.assertGreater(res_on["scan"]["studentized_margin_offband_abs"], 2.0)
        self.assertGreater(res_on["oof"]["oof_delta_ll"], 5.0)
        self.assertTrue(res_on["reps"]["rep_sign_concordant_with_pooled"])
        self.assertTrue(res_on["full_gate_promoted"])

        # Wrong-period injections (8.5 bp idx=70, 12.0 bp idx=19, 3.00 bp idx=89) -> MUST be rejected!
        for wp_idx, wp_seed in ((70, 302), (19, 303), (89, 304)):
            x_wp, k1_w, m1_w, k2_w, m2_w, z_w, c_w, _ = _make_synthetic_panel(
                seed=wp_seed, n_clusters=32, beta_logit=0.35, target_freq_idx=wp_idx, cluster_shock_sd=0.15,
            )
            res_wp = rm.evaluate_full_retention_model(
                x_wp, k1_w, m1_w, k2_w, m2_w, z_w, c_w, self.grid, n_boot=199, seed=wp_seed + 10,
            )
            self.assertFalse(res_wp["scan"]["beats_all_77_offband"], f"Wrong period idx={wp_idx} falsely beat offband")
            self.assertFalse(res_wp["full_gate_promoted"], f"Wrong period idx={wp_idx} falsely promoted")
            self.assertEqual(res_wp["scan"]["best_offband_idx"], wp_idx)

    def test_wgd1_grouped_oof_delta_ll_and_cache_parity(self) -> None:
        x_91, k1, m1, k2, m2, z_o, comp, _ = _make_synthetic_panel(
            seed=401, n_clusters=25, beta_logit=0.30, target_freq_idx=44, cluster_shock_sd=0.15,
        )
        folds = rm.assign_wgd1_folds(comp, n_folds=5)
        # Zero component may appear in more than one fold
        for cid in np.unique(comp):
            self.assertEqual(np.unique(folds[comp == cid]).size, 1)

        nc_cached = rm.fit_paired_null_model(k1, m1, k2, m2, z_o, comp, build_fold_cache=True)
        nc_uncached = rm.fit_paired_null_model(k1, m1, k2, m2, z_o, comp, build_fold_cache=False)
        oof_c = rm.compute_oof_delta_ll_wgd1(x_91[:, 44], k1, m1, k2, m2, nc_cached)
        oof_u = rm.compute_oof_delta_ll_wgd1(x_91[:, 44], k1, m1, k2, m2, nc_uncached)
        self.assertGreater(oof_c["oof_delta_ll"], 3.0)
        self.assertAlmostEqual(oof_c["oof_delta_ll"], oof_u["oof_delta_ll"], places=4)

    def test_oracle_broken_iid_binomial_underestimates_se(self) -> None:
        x_91, k1, m1, k2, m2, z_o, comp, _ = _make_synthetic_panel(
            seed=501, n_clusters=25, phi_rep=4.0, beta_logit=0.0, cluster_shock_sd=0.80,
        )
        nc = rm.fit_paired_null_model(k1, m1, k2, m2, z_o, comp, build_fold_cache=False)
        scan = rm.scan_91freq_fwl_cr2(x_91, nc, self.grid, n_boot=99, seed=51)
        oracle = rm.fit_oracle_broken_iid_binomial(x_91[:, 44], k1, m1, k2, m2, z_o, ridge=nc.ridge)
        self.assertLess(oracle["se_iid"], 0.45 * scan["se_cr2_f0"])

    def test_tost_and_logit_dirs_roundtrip(self) -> None:
        for d in (0.005, 0.010, 0.015, 0.020, 0.030):
            b = rm.delta_irs_to_logit(d, baseline=0.15)
            d_back = rm.logit_to_delta_irs(b, baseline=0.15)
            self.assertAlmostEqual(d, d_back, places=12)
        x_91, k1, m1, k2, m2, z_o, comp, _ = _make_synthetic_panel(seed=601, n_clusters=30, beta_logit=0.0)
        nc = rm.fit_paired_null_model(k1, m1, k2, m2, z_o, comp, build_fold_cache=False)
        scan = rm.scan_91freq_fwl_cr2(x_91, nc, self.grid, n_boot=99, seed=61)
        self.assertGreater(scan["mde_equiv_80_logit"], 0.0)
        self.assertGreater(scan["analytical_mde_80_logit"], 0.0)
        self.assertTrue(0.0 <= scan["tost_p"] <= 1.0)

    def test_vault_final_rejection_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # 1. Poisoned MIRET file containing a VAULT_FINAL scaffold -> PermissionError
            miret_p = td_p / "bad.MIRET.tab.gz"
            with gzip.open(miret_p, "wt", encoding="utf-8") as fh:
                fh.write("ID\tSEQ_ID\tSUPPORT_IES\tSUPPORT_MAC\n")
                fh.write(f"IESPGM.PTET51.1.{self.vault_num}.100\tscaffold51_{self.vault_num}\t5\t50\n")
            with self.assertRaises(PermissionError):
                rm._parse_miret_dev_only(miret_p, self.lock)

            # 2. Poisoned covariates file containing a VAULT_FINAL scaffold -> PermissionError
            cov_p = td_p / "bad_cov.tsv.gz"
            with gzip.open(cov_p, "wt", encoding="utf-8") as fh:
                fh.write("ies_id\tscaffold\twgd1_component_id\ties_len\n")
                fh.write(f"IESPGM.PTET51.1.{self.vault_num}.100\t{self.vault_scaf}\tcomp_v\t50\n")
            with self.assertRaises(PermissionError):
                rm.load_dev_retention_dataset(
                    wgs_dir=td_p, covariates_tsv=cov_p, flank_npz=td_p / "dummy.npz",
                )

            # 3. Forbidden outcome column in covariates -> PermissionError
            with self.assertRaises(PermissionError):
                rm.build_nuisance_matrix(
                    [{"ies_id": "a", "scaffold": self.dev_scaf, "iswi_irs": "0.1"}],
                    ["ies_id", "scaffold", "iswi_irs"],
                    np.array([0.0]), np.array([20.0]), np.array([0.0]), np.array([20.0]),
                )


    def test_blinding_and_wgd1_null_permutation_generator(self) -> None:
        from investigations.tree_of_life.paramecium_exp_b import stage23_retention_cal_power as s23
        self.assertFalse(s23.REAL_10_3BP_OUTCOMES_COMPUTED)
        rng = np.random.default_rng(707)
        x = rng.standard_normal((120, 91))
        comp = np.array(["bigA"] * 60 + ["bigB"] * 50 + ["s1", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9"])
        xp = s23.generate_wgd1_null_features(x, comp, rng)
        self.assertEqual(xp.shape, x.shape)
        self.assertFalse(np.allclose(xp, x))
        # Within bigA, absolute row multiset is preserved up to a single cluster sign flip
        self.assertAlmostEqual(float(np.sum(xp[:60] ** 2)), float(np.sum(x[:60] ** 2)), places=10)


if __name__ == "__main__":
    unittest.main()
