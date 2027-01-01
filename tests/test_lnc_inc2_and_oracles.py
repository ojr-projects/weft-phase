"""Unit tests for Increment 2 assay kernel, conditional fitter, nulls & 6 broken oracles.

Run with:
    /home/oliver/micromamba/envs/chimera/bin/python3 -O -m unittest tests/test_lnc_inc2_and_oracles.py

Zero ``assert`` statements so every check executes identically under ``python3 -O``.
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path
import re
import unittest

import numpy as np

from investigations.latent_nucleosome.assay_kernel import (
    AssayKernel, OMEGA_10P3, build_core_edge_cut_mask, check_dyad_symmetry,
    evaluate_assay_feasibility_gate, fit_cut_end_log_bias,
)
from investigations.latent_nucleosome.conditional_fit import (
    FittedConditionalModel, MODEL_KINDS, TileBatch, _nll_grad_and_fisher,
    build_buffered_block_folds, build_tiles_from_chrom_field,
    evaluate_cross_species_transfer, fit_conditional_model, fit_model_ladder_cv,
    forward_tile_log_probs, log_i0, run_buffered_block_cv,
)
from investigations.latent_nucleosome.coordinates import canonical_register
from investigations.latent_nucleosome.field_projector import project_sequence_field
from investigations.latent_nucleosome.oracles_and_nulls import (
    DEFAULT_91_PERIODS_BP, _sample_blurred_dyads, _synth_rotational_contig,
    evaluate_block_shift_null, run_all_six_broken_oracles,
    run_fast_adversarial_probe, scan_period_specificity_91freq,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
OWNED_FILES_AND_CAPS: tuple[tuple[str, int], ...] = (
    ("investigations/latent_nucleosome/assay_kernel.py", 420),
    ("investigations/latent_nucleosome/conditional_fit.py", 540),
    ("investigations/latent_nucleosome/oracles_and_nulls.py", 460),
    ("tests/test_lnc_inc2_and_oracles.py", 540),
)
_FORBIDDEN_TOKS = ("cri" + "spr", "ca" + "s9", "ca" + "s13", "p" + "am")
_FORBIDDEN_EDITING_RE = re.compile(r"\b(" + "|".join(_FORBIDDEN_TOKS) + r")\b", re.IGNORECASE)


class TestLncIncrement2AndOracles(unittest.TestCase):
    """Deterministic verification of Increment 2 modules, real-genome nulls & 6 broken oracles."""

    def test_01_ast_hygiene_and_loc_caps(self) -> None:
        for rel_path, max_loc in OWNED_FILES_AND_CAPS:
            full = REPO_ROOT / rel_path
            src = full.read_text(encoding="utf-8")
            n_lines = len(src.splitlines())
            if n_lines > max_loc:
                self.fail(f"{rel_path} has {n_lines} LOC > cap {max_loc}")
            tree = ast.parse(src, filename=str(full))
            assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            if assert_nodes:
                self.fail(f"{rel_path} contains {len(assert_nodes)} forbidden AST assert statement(s)")
            hit = _FORBIDDEN_EDITING_RE.search(src)
            if hit is not None:
                self.fail(f"{rel_path} contains forbidden token {hit.group(0)!r}")

    def test_02_assay_kernel_normalization_halfbase_and_halo(self) -> None:
        for gs in (1.0, 0.5):
            for sig in (0.0, 0.75, 1.5, 3.5, 5.0):
                kern = AssayKernel.gaussian(sigma_bp=sig, delta_bp=-0.5 if gs == 0.5 else 0.0, tile_bp=128, grid_step=gs)
                diag = kern.truncation_diagnostics()
                self.assertLess(diag["unbounded_col_sum_error"], 1e-14)
                self.assertLess(diag["max_boundary_omitted_mass"], 1e-6)
                self.assertLess(diag["interior_col_truncation_error"], 1e-11)
                k_mat, k_bar = kern.matrix_for_tile()
                self.assertEqual(k_mat.shape, (int(round(128 / gs)), 128 + 2 * kern.halo_bp))
                self.assertTrue(bool(np.all(k_mat >= 0.0)))
                self.assertTrue(bool(np.all(k_bar <= 1.0 + 1e-14)))
                reloaded = AssayKernel.from_dict(kern.to_dict())
                self.assertLess(float(np.max(np.abs(k_mat - reloaded.matrix))), 1e-15)
                if sig >= 0.75 and gs == 1.0:
                    att = abs(kern.fourier_attenuation(OMEGA_10P3))
                    theo = math.exp(-0.5 * (OMEGA_10P3 ** 2) * (sig ** 2))
                    self.assertLess(abs(att - theo), 1e-3)

        h4_mix = AssayKernel.h4s47c_chemical(delta_bp=-1.0, sigma_bp=0.80, split_half_bp=0.5, tile_bp=256, grid_step=0.5)
        self.assertEqual(h4_mix.n_obs, 512)
        self.assertLess(h4_mix.truncation_diagnostics()["max_boundary_omitted_mass"], 1e-6)

    def test_03_dyad_symmetry_and_cut_mask(self) -> None:
        rng = np.random.default_rng(20270102)
        seq = _synth_rotational_contig(rng, length_bp=18_000, osc_prob=0.30)
        fld = project_sequence_field(seq)
        s_true = 1.7 * canonical_register(fld.re_z, fld.im_z)
        valid_d = np.flatnonzero(fld.valid_center)
        probs = np.exp(s_true[valid_d] - float(np.max(s_true[valid_d])))
        probs /= float(np.sum(probs))
        dyads = rng.choice(valid_d, size=2_500, replace=True, p=probs)

        sym_ok = check_dyad_symmetry(seq, dyads)
        self.assertEqual(sym_ok["best_shift_bp"], 0)
        self.assertTrue(sym_ok["symmetry_pass"])
        self.assertEqual(sym_ok["rc_symmetry_corr"][0], sym_ok["rc_symmetry_corr"]["0"])
        self.assertIsInstance(json.dumps(sym_ok), str)

        sym_p1 = check_dyad_symmetry({"chr1": seq}, {"chr1": (dyads + 1, np.ones_like(dyads, dtype=float))})
        self.assertEqual(sym_p1["best_shift_bp"], -1)
        self.assertFalse(sym_p1["symmetry_pass"])

        mask = build_core_edge_cut_mask(500, [250], cut_offset=73, mask_radius=7)
        self.assertEqual(mask.shape, (500,))
        self.assertTrue(bool(np.all(mask[170:185])))
        self.assertTrue(bool(np.all(mask[316:331])))
        self.assertFalse(bool(np.any(mask[185:316])))
        lb = fit_cut_end_log_bias(seq, dyads[:400])
        self.assertEqual(lb.shape, (16,))
        self.assertTrue(bool(np.all(np.isfinite(lb))))

    def test_04_assay_feasibility_gate_steer246(self) -> None:
        g_yeast = evaluate_assay_feasibility_gate(sigma_bp=0.75, total_dyads=150_000, n_blocks=56, alpha_rot=0.15)
        self.assertEqual(g_yeast["verdict"], "PASS_ROTATIONAL")
        self.assertAlmostEqual(g_yeast["d_kl_rot_nats_per_dyad"], 0.009075, delta=2.5e-4)

        g_human = evaluate_assay_feasibility_gate(sigma_bp=0.75, total_dyads=800_000, n_blocks=800, alpha_rot=0.25)
        self.assertEqual(g_human["verdict"], "PASS_ROTATIONAL")
        self.assertAlmostEqual(g_human["d_kl_rot_nats_per_dyad"], 0.024823, delta=5.0e-4)

        g_mnase35 = evaluate_assay_feasibility_gate(sigma_bp=3.50, total_dyads=50_000, n_blocks=56, alpha_rot=0.15)
        self.assertEqual(g_mnase35["verdict"], "STOP_AT_CEILING")
        self.assertAlmostEqual(g_mnase35["d_kl_rot_nats_per_dyad"], 0.000117, delta=1.5e-5)

        g_low_n = evaluate_assay_feasibility_gate(sigma_bp=1.0, total_dyads=60, n_blocks=8, alpha_rot=0.15)
        self.assertEqual(g_low_n["verdict"], "STOP_AT_CEILING")
        self.assertGreater(g_low_n["mde_80_nats_per_dyad"], g_low_n["d_kl_rot_nats_per_dyad"])

    def test_05_forward_gradients_fisher_psd_and_reload_parity(self) -> None:
        rng = np.random.default_rng(20270103)
        kern = AssayKernel.gaussian(sigma_bp=2.0, tile_bp=64)
        h_bp = kern.halo_bp
        l_ext = 64 + 2 * h_bp
        n_t = 6
        exp_ext = (rng.random((n_t, l_ext)) > 0.25).astype(np.float64)
        exp_ext[:, h_bp + 10 : h_bp + 54] = 1.0
        cy = np.zeros((n_t, 64), dtype=np.float64)
        cy[:, 15], cy[:, 20], cy[:, 42] = 25.0, 25.0, 15.0  # competing half-turn peaks
        batch = TileBatch(
            chroms=["chrI"] * n_t, starts_bp=np.arange(n_t) * 200_000, ends_bp=np.arange(n_t) * 200_000 + 64,
            tile_bp=64, halo_bp=h_bp, counts_y=cy, X_B_ext=rng.normal(0.0, 1.0, size=(n_t, l_ext, 12)),
            re_z_ext=rng.normal(0.0, 0.35, size=(n_t, l_ext)), im_z_ext=rng.normal(0.0, 0.35, size=(n_t, l_ext)),
            exposure_ext=exp_ext, block_ids=[f"chrI:{i * 2}" for i in range(n_t)],
            X_flex_ext=rng.normal(0.0, 1.0, size=(n_t, l_ext, 8)),
        )

        # Unreachable read must raise ValueError
        bad_exp = np.zeros((1, l_ext), dtype=np.float64)
        bad_exp[0, -1] = 1.0
        bad_cy = np.zeros((1, 64), dtype=np.float64)
        bad_cy[0, 0] = 5.0
        bad_tb = TileBatch(
            chroms=["chrI"], starts_bp=[0], ends_bp=[64], tile_bp=64, halo_bp=h_bp, counts_y=bad_cy,
            X_B_ext=batch.X_B_ext[:1], re_z_ext=batch.re_z_ext[:1], im_z_ext=batch.im_z_ext[:1],
            exposure_ext=bad_exp, block_ids=["chrI:0"],
        )
        with self.assertRaises(ValueError):
            forward_tile_log_probs(np.zeros(12), bad_tb, "B", AssayKernel.gaussian(sigma_bp=0.0, tile_bp=64, halo_bp=h_bp))

        mean_b, sd_b = np.zeros(12), np.ones(12)
        mean_f, sd_f = np.zeros(8), np.ones(8)
        for mk in MODEL_KINDS:
            extra = 0 if mk == "B" else (1 if mk in ("B_env", "R_pure", "R_raw") else (2 if mk == "R_2df" else 8))
            theta = rng.normal(0.0, 0.35, size=12 + extra)
            nll, grad, fisher = _nll_grad_and_fisher(theta, batch, mk, kern, mean_b, sd_b, mean_f, sd_f, None, 0.5, True)
            self.assertTrue(math.isfinite(nll))
            if fisher is None:
                self.fail("Expected Fisher matrix")
            eigs = np.linalg.eigvalsh(0.5 * (fisher + fisher.T))
            self.assertGreaterEqual(float(np.min(eigs)), -1e-11)

            eps = 1e-6
            fd = np.zeros_like(theta)
            for j in range(theta.size):
                tp, tm = theta.copy(), theta.copy()
                tp[j] += eps
                tm[j] -= eps
                fp = -forward_tile_log_probs(tp, batch, mk, kern, feature_mean_B=mean_b, feature_sd_B=sd_b, feature_mean_flex=mean_f, feature_sd_flex=sd_f).total_ll_nats
                fm = -forward_tile_log_probs(tm, batch, mk, kern, feature_mean_B=mean_b, feature_sd_B=sd_b, feature_mean_flex=mean_f, feature_sd_flex=sd_f).total_ll_nats
                reg_sl = slice(12, theta.size) if mk == "flex_ridge" else slice(0, theta.size)
                fp += 0.5 * 0.5 * float(np.sum(tp[reg_sl] ** 2))
                fm += 0.5 * 0.5 * float(np.sum(tm[reg_sl] ** 2))
                fd[j] = (fp - fm) / (2.0 * eps)
            rel_err = float(np.max(np.abs(grad - fd))) / max(1.0, float(np.max(np.abs(fd))))
            self.assertLess(rel_err, 1e-6, msg=f"Gradient mismatch for {mk}: {rel_err}")

            fit_m = fit_conditional_model(batch, kern, mk, ridge_l2=0.5, n_fisher_steps=3, max_lbfgs_iter=35)
            sc0 = forward_tile_log_probs(fit_m, batch, mk, kern)
            self.assertLess(float(np.max(np.abs(np.sum(sc0.probs_y, axis=1) - 1.0))), 1e-13)
            reloaded = FittedConditionalModel.from_json(fit_m.to_json())
            sc1 = forward_tile_log_probs(reloaded, batch)
            self.assertLess(float(np.max(np.abs(sc0.log_probs_y - sc1.log_probs_y))), 1e-13)

    def test_06_buffered_cv_null_91freq_and_cross_species_transfer(self) -> None:
        rng = np.random.default_rng(20270104)
        seqs = {
            "chrI": _synth_rotational_contig(rng, length_bp=240_000, osc_prob=0.25),
            "chrIII": _synth_rotational_contig(rng, length_bp=240_000, osc_prob=0.25),
        }
        kern_sharp = AssayKernel.gaussian(sigma_bp=0.80, tile_bp=512)
        kern_blur = AssayKernel.gaussian(sigma_bp=1.60, tile_bp=512)

        src_batches, tgt_batches = [], []
        for ch, seq in seqs.items():
            fld = project_sequence_field(seq)
            r_reg = canonical_register(fld.re_z, fld.im_z)
            az = np.hypot(fld.re_z, fld.im_z)
            s_src = 1.8 * r_reg - log_i0(1.8 * az)
            tb_s, _, _ = _sample_blurred_dyads(rng, s_src, fld.valid_center, kern_sharp, reads_per_tile=35.0, chrom_name=ch, block_bp=100_000, field=fld)
            src_batches.append(tb_s)
            s_tgt = 1.1 * r_reg - log_i0(1.1 * az)
            tb_t, _, _ = _sample_blurred_dyads(rng, s_tgt, fld.valid_center, kern_blur, reads_per_tile=35.0, chrom_name=ch, block_bp=100_000, field=fld)
            tgt_batches.append(tb_t)
        src_tb = TileBatch.concat(src_batches)
        tgt_tb = TileBatch.concat(tgt_batches)

        # Verify 100-kb spatial buffer strictly separates same-chrom train & test tiles
        folds = build_buffered_block_folds(src_tb, n_folds=4, buffer_bp=100_000)
        for tr_idx, te_idx in folds:
            for ch in ("chrI", "chrIII"):
                tr_c = tr_idx[src_tb.chroms[tr_idx] == ch]
                te_c = te_idx[src_tb.chroms[te_idx] == ch]
                if tr_c.size and te_c.size:
                    gaps = np.minimum(
                        np.abs(src_tb.starts_bp[tr_c][:, None] - src_tb.ends_bp[te_c][None, :]),
                        np.abs(src_tb.ends_bp[tr_c][:, None] - src_tb.starts_bp[te_c][None, :]),
                    )
                    self.assertGreaterEqual(int(np.min(gaps)), 100_000)

        ladder = fit_model_ladder_cv(src_tb, kern_sharp, model_kinds=("B", "B_env", "R_pure", "R_2df"), n_folds=4, buffer_bp=100_000)
        rp = ladder["R_pure"]
        self.assertGreater(rp.per_dyad_delta_ll_nats, 0.005)
        self.assertGreater(rp.per_dyad_z, 4.0)
        self.assertGreater(rp.equal_block_delta_ll_nats, 0.005)
        self.assertGreater(rp.per_dyad_delta_ll_nats, ladder["B_env"].per_dyad_delta_ll_nats + 0.003)
        bins = rp.concentration_calibration_bins
        self.assertEqual(len(bins), 5)
        self.assertGreater(bins[-1]["mean_obs_proj_on_pred"], bins[0]["mean_obs_proj_on_pred"])

        null_res = evaluate_block_shift_null(src_tb, kern_sharp, n_realizations=3, n_folds=4, buffer_bp=100_000, seed=20270105)
        self.assertTrue(null_res["null_calibrated_pass"])

        self.assertAlmostEqual(float(DEFAULT_91_PERIODS_BP[36]), 10.3, places=12)
        scan = scan_period_specificity_91freq(seqs, src_tb, kern_sharp, n_folds=4, buffer_bp=100_000)
        self.assertTrue(scan["helical_peak_pass"])
        self.assertLessEqual(scan["rank_10p3_of_91"], 3)

        xfer = evaluate_cross_species_transfer(rp.full_fit, tgt_tb, kern_blur, n_folds=4, buffer_bp=100_000)
        self.assertGreater(xfer["transfer_2_recalibrated_amplitude"]["per_dyad_delta_ll_nats"], 0.002)
        self.assertGreater(xfer["transfer_2_recalibrated_amplitude"]["per_dyad_z"], 3.0)

    def test_07_all_six_broken_oracles_and_fast_adversarial_probe(self) -> None:
        ora = run_all_six_broken_oracles(seed=20270101)
        self.assertTrue(ora["all_six_oracles_caught"], msg=json.dumps(ora, indent=2))
        self.assertEqual(ora["n_oracles_caught"], 6)

        probe = run_fast_adversarial_probe(n_replicates=25, seed=20270101)
        self.assertTrue(probe["probe_pass"], msg=json.dumps(probe, indent=2))
        self.assertLess(probe["elapsed_seconds"], 45.0)


if __name__ == "__main__":
    unittest.main()
