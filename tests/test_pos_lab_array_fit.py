"""Verification suite for `investigations/tree_of_life/pos_lab/array_fit.py`.

Run under optimized Python (`-O` strips bare `assert`; 0 AST `assert`s enforced):
    OMP_NUM_THREADS=1 python3 -O -m unittest -v tests/test_pos_lab_array_fit.py
"""
from __future__ import annotations

import ast
import math
from pathlib import Path
import unittest

import numpy as np

from investigations.tree_of_life.pos_lab.array_fit import (
    DEFAULT_SIGMA0_BP,
    NUCLEOSOME_CORE_BP,
    PositioningProfiles,
    build_valid_mask,
    compute_adaptive_bands,
    cross_gyre_coherence,
    evaluate_q1_adaptive,
    evaluate_q2_q3_array,
    evaluate_q4_shl_deconvolution,
    fit_tss_dual_barrier,
    kornberg_stryer_comb,
    loo_p_coh_from_blocks,
    oracle_broken_mouse_legacy,
    profiles_from_stft_km,
    tss_dual_barrier_bases,
)
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET, step_coordinates

REPO_ROOT = Path(__file__).resolve().parents[1]
ARRAY_FIT_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab" / "array_fit.py"
THIS_TEST_PATH = Path(__file__).resolve()


def _smooth_noise(rng: np.random.Generator, n_blocks: int, n_grid: int, sigma: float, kernel_len: int = 5) -> np.ndarray:
    """Generate spatially correlated Gaussian noise across (n_blocks, n_grid)."""
    raw = rng.normal(0.0, 1.0, size=(n_blocks, n_grid + kernel_len - 1))
    k = np.hanning(kernel_len + 2)[1:-1]
    k /= float(np.linalg.norm(k))
    out = np.empty((n_blocks, n_grid), dtype=np.float64)
    for b in range(n_blocks):
        out[b] = np.convolve(raw[b], k, mode="valid")
    return sigma * out


def _make_array_profiles(
    x_bp: np.ndarray,
    *,
    d_true: float,
    nrl_true: float,
    gamma_true: float,
    sigma_step_true: float,
    gc_beta: float,
    n_blocks: int = 32,
    noise_scale: float = 0.25,
    seed: int = 101,
    holes: tuple[tuple[float, float], ...] = (),
) -> PositioningProfiles:
    rng = np.random.default_rng(seed)
    comb = kornberg_stryer_comb(x_bp, d_true, nrl_true, gamma_true, sigma_step_true, DEFAULT_SIGMA0_BP)
    comb_c = comb - float(np.mean(comb))
    p_coh_b = (1.0 * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, noise_scale)
    q_inc_b = (0.8 * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, noise_scale)
    gc_b = (gc_beta * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.20 * abs(gc_beta) + 0.02)
    pat_b = (-0.7 * gc_beta * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.20 * abs(gc_beta) + 0.02)
    # Complex Z_coh with quantized phase jump across neighboring nucleosomes.
    phase_env = np.sqrt(np.maximum(comb, 0.0)) * np.exp(1j * (0.4 + 2.0 * math.pi * (x_bp - d_true) / nrl_true * 0.0 + 0.35 * np.round((x_bp - d_true) / nrl_true)))
    z_b = phase_env[None, :] + (
        _smooth_noise(rng, n_blocks, x_bp.size, 0.35) + 1j * _smooth_noise(rng, n_blocks, x_bp.size, 0.35)
    )
    return PositioningProfiles(
        x_bp=x_bp,
        holes=holes,
        p_coh_blocks=p_coh_b,
        q_incoh_blocks=q_inc_b,
        delta_gc_blocks=gc_b,
        delta_poly_at_blocks=pat_b,
        z_coh_blocks=z_b,
    )


def _make_q4_mixture_profiles(
    x_bp: np.ndarray,
    *,
    phased_frac: float,
    s_true: float,
    sigma_jitter: float,
    twist_bp: float = 10.3,
    theta0: float = 0.65,
    gc_sign: float = -1.0,
    n_blocks: int = 40,
    z_noise: float = 0.14,
    y_noise: float = 0.08,
    seed: int = 77,
) -> PositioningProfiles:
    """Synthetic unoriented C2 mixture: phased_frac at +-s_true + (1-phased_frac) jittered."""
    rng = np.random.default_rng(seed)
    s0 = DEFAULT_SIGMA0_BP
    ap = np.exp(-0.5 * ((x_bp + s_true) / s0) ** 2)
    am = np.exp(-0.5 * ((x_bp - s_true) / s0) ** 2)
    dphi = 2.0 * math.pi * s_true / twist_bp
    # Debye-Waller kills jittered component in Z_coh; only phased_frac survives.
    z_sig = phased_frac * np.exp(1j * theta0) * 0.5 * (ap * np.exp(1j * dphi) + am * np.exp(-1j * dphi))
    z_b = z_sig[None, :] + (
        _smooth_noise(rng, n_blocks, x_bp.size, z_noise) + 1j * _smooth_noise(rng, n_blocks, x_bp.size, z_noise)
    )
    # Scalar envelopes see full 2-component mixture (phased +-s + jittered dome).
    t_pm = 0.5 * (ap + am)
    sj_var = s0 * s0 + sigma_jitter * sigma_jitter
    j_dome = (s0 / math.sqrt(sj_var)) * np.exp(-0.5 * (x_bp * x_bp) / sj_var)
    env_sig = phased_frac * t_pm + (1.0 - phased_frac) * j_dome
    q_b = env_sig[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, y_noise)
    gc_b = (gc_sign * 0.5 * env_sig)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.5 * y_noise)
    return PositioningProfiles(x_bp=x_bp, z_coh_blocks=z_b, q_incoh_blocks=q_b, delta_gc_blocks=gc_b)


class TestPosLabArrayFit(unittest.TestCase):
    """Comprehensive verification of clade-agnostic Q1-Q4 v2 & Exp T-TSS engine."""

    def test_zero_ast_asserts_and_loc_budget(self) -> None:
        for path in (ARRAY_FIT_PATH, THIS_TEST_PATH):
            src = path.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(path))
            n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            n_loc = len(src.splitlines())
            self.assertEqual(n_assert, 0, f"Found {n_assert} AST assert(s) in {path.name}")
            self.assertLessEqual(n_loc, 680, f"{path.name} exceeds 680 LOC ({n_loc})")

    def test_three_clade_regimes_at_core_and_gc_core(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        regimes = [
            ("paramecium_short", 151.0, 25.0, 0.78, 8.0),
            ("cerevisiae_medium", 165.0, -35.0, 0.75, 10.0),
            ("human_urchin_long", 202.0, 40.0, 0.72, 12.0),
        ]
        for idx, (label, nrl_true, d_true, g_true, ss_true) in enumerate(regimes):
            for gc_beta, expected_sign in ((-0.6, "AT_RICH_CORE"), (+0.6, "GC_RICH_CORE")):
                prof = _make_array_profiles(
                    x,
                    d_true=d_true,
                    nrl_true=nrl_true,
                    gamma_true=g_true,
                    sigma_step_true=ss_true,
                    gc_beta=gc_beta,
                    seed=1000 + 17 * idx + (0 if gc_beta < 0 else 1),
                )
                res = evaluate_q2_q3_array(prof, n_perm=120, n_boot=40, seed=200 + idx)
                self.assertEqual(res.status_q2, "RESOLVED", f"{label} ({expected_sign}) Q2 failed")
                self.assertEqual(res.status_q3, "RESOLVED", f"{label} ({expected_sign}) Q3 failed")
                self.assertLessEqual(abs(res.nrl_hat_bp - nrl_true), 3.0, f"{label} NRL err: {res.nrl_hat_bp} vs {nrl_true}")
                self.assertLessEqual(abs(res.d_hat_bp - d_true), 3.0, f"{label} d err: {res.d_hat_bp} vs {d_true}")
                self.assertEqual(res.gc_core_sign, expected_sign, f"{label} wrong GC sign")
                self.assertIsNotNone(res.gc_beta)
                self.assertGreater(float(res.gc_beta) * gc_beta, 0.0)
                # Adaptive Q1 centered at recovered d_hat recovers rotational core enrichment for both GC signs.
                q1 = evaluate_q1_adaptive(prof, nrl_bp=res.nrl_hat_bp, center_offset_bp=res.d_hat_bp, n_perm=400, n_boot=80, seed=300 + idx)
                self.assertEqual(q1.status, "ROTATIONAL_CORE_ENRICHED", f"{label} Q1 failed")
                self.assertEqual(q1.gc_core_sign, expected_sign)
                self.assertLessEqual(q1.p_omnibus_fwer, 0.01)
                self.assertAlmostEqual(q1.bands.trough_linker[0], 0.5 * res.nrl_hat_bp - 15.0, places=5)
                self.assertAlmostEqual(q1.bands.neighbor_core[1], res.nrl_hat_bp + 25.0, places=5)
                # Cross-gyre coherence should peak near NRL.
                self.assertIsNotNone(res.cross_gyre)
                self.assertGreater(res.cross_gyre["peak_abs_c_gyre"], 0.4)
                self.assertLessEqual(abs(res.cross_gyre["peak_delta_bp"] - nrl_true), 10.0)

    def test_exp_t_tss_dual_barrier_yeast_and_human(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        cases = [
            ("yeast_like", 55.0, -180.0, 165.0, -0.5, ()),
            ("human_like", 115.0, -145.0, 195.0, +0.5, ((260.0, 330.0),)),
        ]
        for idx, (label, dp_true, dm_true, nrl_true, gc_beta, extra_holes) in enumerate(cases):
            rng = np.random.default_rng(500 + idx)
            ep, em = tss_dual_barrier_bases(x, dp_true, dm_true, nrl_true, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
            sig_rot = 1.0 * ep + 0.75 * em
            sig_gc = gc_beta * (1.0 * ep + 0.75 * em)
            n_b = 32
            p_b = sig_rot[None, :] + _smooth_noise(rng, n_b, x.size, 0.18)
            q_b = (0.85 * sig_rot)[None, :] + _smooth_noise(rng, n_b, x.size, 0.18)
            gc_b = sig_gc[None, :] + _smooth_noise(rng, n_b, x.size, 0.12)
            # Inject huge adversarial promoter spike inside [-35, +10] to prove clean masking!
            in_prom = (x >= -35.0) & (x <= 10.0)
            p_b[:, in_prom] += 50.0
            q_b[:, in_prom] -= 40.0
            gc_b[:, in_prom] += 80.0
            for lo, hi in extra_holes:
                in_h = (x >= lo) & (x <= hi)
                p_b[:, in_h] = np.nan
                q_b[:, in_h] += 99.0
            prof = PositioningProfiles(x_bp=x, holes=extra_holes, p_coh_blocks=p_b, q_incoh_blocks=q_b, delta_gc_blocks=gc_b)
            res = fit_tss_dual_barrier(prof, promoter_hole=(-35.0, 10.0), n_perm=120, n_boot=40, seed=600 + idx)
            self.assertEqual(res.status, "RESOLVED", f"{label} TSS dual-barrier failed to resolve")
            self.assertLessEqual(abs(res.d_plus1_bp - dp_true), 3.0, f"{label} d_+1={res.d_plus1_bp} vs {dp_true}")
            self.assertLessEqual(abs(res.d_minus1_bp - dm_true), 3.0, f"{label} d_-1={res.d_minus1_bp} vs {dm_true}")
            self.assertLessEqual(abs(res.nrl_bp - nrl_true), 3.0, f"{label} NRL={res.nrl_bp} vs {nrl_true}")
            true_nfr = (dp_true - dm_true) - NUCLEOSOME_CORE_BP
            self.assertLessEqual(abs(res.nfr_width_bp - true_nfr), 5.0)
            self.assertLessEqual(res.p_perm, 0.02)

    def test_null_calibration_q1_fwer_and_unresolved_states(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        rng = np.random.default_rng(777)
        # 80 null replicates with 4 correlated channels (r(GC, polyAT) = -0.75, r(p_coh, q_incoh) = +0.20).
        n_reps, n_b, fp_count = 80, 24, 0
        for rep in range(n_reps):
            e1 = _smooth_noise(rng, n_b, x.size, 1.0)
            e2 = 0.20 * e1 + math.sqrt(1.0 - 0.04) * _smooth_noise(rng, n_b, x.size, 1.0)
            e3 = _smooth_noise(rng, n_b, x.size, 1.0)
            e4 = -0.75 * e3 + math.sqrt(1.0 - 0.75 * 0.75) * _smooth_noise(rng, n_b, x.size, 1.0)
            prof = PositioningProfiles(x_bp=x, p_coh_blocks=e1, q_incoh_blocks=e2, delta_gc_blocks=e3, delta_poly_at_blocks=e4)
            q1 = evaluate_q1_adaptive(prof, nrl_bp=165.0, n_perm=199, n_boot=30, alpha=0.05, seed=900 + rep)
            if q1.status != "NULL_FLAT":
                fp_count += 1
        fpr = fp_count / n_reps
        self.assertLessEqual(fpr, 0.1125, f"Q1 FWER inflated on correlated 4-channel null: {fpr:.3f}")
        self.assertGreaterEqual(fpr, 0.0)

        # Flat noise must return UNRESOLVED for Q2, Q3, TSS, and Q4.
        flat_prof = PositioningProfiles(
            x_bp=x,
            p_coh_blocks=_smooth_noise(rng, 28, x.size, 0.8),
            q_incoh_blocks=_smooth_noise(rng, 28, x.size, 0.8),
            delta_gc_blocks=_smooth_noise(rng, 28, x.size, 0.8),
            z_coh_blocks=_smooth_noise(rng, 28, x.size, 0.8) + 1j * _smooth_noise(rng, 28, x.size, 0.8),
        )
        res_arr = evaluate_q2_q3_array(flat_prof, n_perm=100, n_boot=30, seed=778)
        self.assertEqual(res_arr.status_q2, "UNRESOLVED")
        self.assertEqual(res_arr.status_q3, "UNRESOLVED")
        res_tss = fit_tss_dual_barrier(flat_prof, n_perm=100, n_boot=25, seed=779)
        self.assertEqual(res_tss.status, "UNRESOLVED")
        res_q4_flat = evaluate_q4_shl_deconvolution(flat_prof, n_perm=150, n_boot=30, seed=780)
        self.assertEqual(res_q4_flat.status, "UNRESOLVED")

        # Isolated single nucleosome (gamma = 0) -> Q2 RESOLVED, Q3 UNRESOLVED.
        single_prof = _make_array_profiles(x, d_true=12.0, nrl_true=180.0, gamma_true=0.0, sigma_step_true=0.0, gc_beta=0.5, noise_scale=0.15, seed=781)
        res_single = evaluate_q2_q3_array(single_prof, n_perm=100, n_boot=30, seed=782)
        self.assertEqual(res_single.status_q2, "RESOLVED")
        self.assertEqual(res_single.status_q3, "UNRESOLVED")

    def test_q4_mixtures_shl_recovery_and_jitter_guard(self) -> None:
        x = np.arange(-200.0, 201.0, 5.0)
        # 1. Pure 100% jittered dome (no coherent signal) -> UNRESOLVED_JITTER.
        p_jit = _make_q4_mixture_profiles(x, phased_frac=0.0, s_true=0.0, sigma_jitter=30.0, seed=801)
        r_jit = evaluate_q4_shl_deconvolution(p_jit, n_perm=200, n_boot=40, seed=801)
        self.assertEqual(r_jit.status, "UNRESOLVED_JITTER")

        # 2. 20% dyad (s=0) + 80% jitter(30) -> MUST NOT hallucinate shifted SHL!
        p_mix0 = _make_q4_mixture_profiles(x, phased_frac=0.20, s_true=0.0, sigma_jitter=30.0, seed=802)
        r_mix0 = evaluate_q4_shl_deconvolution(p_mix0, n_perm=200, n_boot=40, seed=802)
        self.assertEqual(r_mix0.status, "DYAD_CENTERED")
        self.assertLess(r_mix0.s_hat_bp, 10.0)

        # 3. 20% SHL +-36.5 + 80% jitter(30) under standard 10.3 bp AND mismatched 10.5 bp twist!
        for twist, s_seed in ((10.3, 803), (10.5, 804)):
            p_shl36 = _make_q4_mixture_profiles(x, phased_frac=0.20, s_true=36.5, sigma_jitter=30.0, twist_bp=twist, seed=s_seed)
            r_shl36 = evaluate_q4_shl_deconvolution(p_shl36, n_perm=200, n_boot=40, seed=s_seed)
            self.assertEqual(r_shl36.status, "IDENTIFIABLE_SHL", f"Failed at twist={twist}")
            self.assertLessEqual(abs(r_shl36.s_hat_bp - 36.5), 3.5, f"s_hat={r_shl36.s_hat_bp} at twist={twist}")
            self.assertGreater(r_shl36.delta_ll, 6.0)

        # 4. 30% SHL +-20.0 + 70% jitter(35) -> recovers SHL +-20 cleanly!
        # (At s=20 bp ~ 1.94 helical turns, odd-mode fraction is small; N=25k regime has z_noise~0.04.)
        p_shl20 = _make_q4_mixture_profiles(x, phased_frac=0.30, s_true=20.0, sigma_jitter=35.0, z_noise=0.04, y_noise=0.06, seed=805)
        r_shl20 = evaluate_q4_shl_deconvolution(p_shl20, n_perm=200, n_boot=30, seed=805)
        self.assertEqual(r_shl20.status, "IDENTIFIABLE_SHL")
        self.assertLessEqual(abs(r_shl20.s_hat_bp - 20.0), 3.5)

    def test_broken_mouse_oracle_fails_while_array_fit_passes(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        # Failure 1: Paramecium short NRL=151 bp with d=0 -> mouse [105, 195] hits +-151 neighbor cores!
        prof_para = _make_array_profiles(x, d_true=0.0, nrl_true=151.0, gamma_true=0.85, sigma_step_true=6.0, gc_beta=-0.7, noise_scale=0.12, seed=901)
        leg_para = oracle_broken_mouse_legacy(x, prof_para.mean_channel("delta_gc"), p_coh=prof_para.mean_channel("p_coh"))
        q1_para = evaluate_q1_adaptive(prof_para, nrl_bp=151.0, n_perm=300, n_boot=60, seed=901)
        arr_para = evaluate_q2_q3_array(prof_para, n_perm=100, n_boot=30, seed=901)
        self.assertTrue(leg_para["oracle_broken"])
        # Adaptive Q1 core-minus-linker is > 2x stronger than mouse [105, 195] contaminated contrast!
        self.assertGreater(q1_para.channels["p_coh"].cmf_estimate, 2.0 * abs(leg_para["legacy_p_coh_cmf"]))
        self.assertEqual(q1_para.status, "ROTATIONAL_CORE_ENRICHED")
        self.assertEqual(arr_para.status_q3, "RESOLVED")
        self.assertLessEqual(abs(arr_para.nrl_hat_bp - 151.0), 2.5)

        # Failure 2: AT-core (beta_GC < 0) at d=0 -> hardcoded +GC=core anti-aligns by ~75-95 bp!
        prof_at = _make_array_profiles(x, d_true=0.0, nrl_true=186.0, gamma_true=0.75, sigma_step_true=8.0, gc_beta=-0.8, noise_scale=0.12, seed=902)
        leg_at = oracle_broken_mouse_legacy(x, prof_at.mean_channel("delta_gc"), p_coh=prof_at.mean_channel("p_coh"))
        arr_at = evaluate_q2_q3_array(prof_at, n_perm=100, n_boot=30, seed=902)
        self.assertEqual(leg_at["legacy_q1_call"], "LINKER_NFR_ENRICHED")
        self.assertGreaterEqual(abs(leg_at["legacy_q2_d_hat_bp"]), 75.0)
        self.assertEqual(arr_at.status_q2, "RESOLVED")
        self.assertLessEqual(abs(arr_at.d_hat_bp), 2.5)
        self.assertEqual(arr_at.gc_core_sign, "AT_RICH_CORE")

    def test_powell_local_basin_guard_noiseless_spombe_at_core(self) -> None:
        # Exact regression test for #390: noiseless S. pombe (NRL=154, d=0, AT-core, sigma0=32)
        # must NEVER jump to anti-phase +77 bp under Powell line search!
        x = np.arange(-420.0, 421.0, 5.0)
        for d_true in (0.0, -25.0, -50.0, 35.0):
            e = kornberg_stryer_comb(x, d_true, 154.0, 0.85, 8.0, 32.0)
            prof = PositioningProfiles(x_bp=x, q_incoh=0.10 * e, delta_gc=-0.06 * e, delta_poly_at=0.015 * e)
            fit = evaluate_q2_q3_array(prof, sigma0_bp=32.0, n_perm=10, n_boot=5)
            self.assertEqual(fit.status_q2, "RESOLVED", f"Failed at d_true={d_true}: {fit}")
            self.assertEqual(fit.status_q3, "RESOLVED", f"Failed Q3 at d_true={d_true}: {fit}")
            self.assertLessEqual(abs(fit.d_hat_bp - d_true), 0.5, f"d_hat={fit.d_hat_bp} vs {d_true}")
            self.assertLessEqual(abs(fit.nrl_hat_bp - 154.0), 0.5, f"nrl_hat={fit.nrl_hat_bp}")
            self.assertGreater(fit.r2_joint, 0.999)
            self.assertEqual(fit.gc_core_sign, "AT_RICH_CORE")
            self.assertIsNotNone(fit.gc_beta)
            self.assertLess(float(fit.gc_beta), 0.0)

    def test_end_to_end_integration_with_masking_gls_and_incoh_power(self) -> None:
        # Plant a 10.3 bp rotational array across +-550 bp numeric step signals (NRL=165, d=+20)
        # with an asymmetric promoter hole [-35, +10] and pass through masking_gls + incoh_power -> array_fit!
        rng = np.random.default_rng(1234)
        half_win = 550
        t_steps = step_coordinates(half_win, is_half=False)
        n_ev, n_blocks = 80, 16
        d_true, nrl_true = 20.0, 165.0
        env = kornberg_stryer_comb(t_steps, d_true, nrl_true, 0.78, 8.0, DEFAULT_SIGMA0_BP)
        # Coherent + incoherent 10.3 bp signal modulated by the nucleosome-array envelope.
        base_cos = np.cos(2.0 * math.pi * F0_TARGET * (t_steps - d_true))
        rand_phases = rng.uniform(0.0, 2.0 * math.pi, size=(n_ev, 1))
        sigs = (
            0.35 * env[None, :] * base_cos[None, :]
            + 0.45 * env[None, :] * np.cos(2.0 * math.pi * F0_TARGET * t_steps[None, :] + rand_phases)
            + rng.normal(0.0, 0.50, size=(n_ev, t_steps.size))
        )
        block_ids = np.repeat(np.arange(n_blocks), n_ev // n_blocks)
        offs = np.arange(-480.0, 481.0, 10.0)
        prof, meta = profiles_from_stft_km(
            sigs,
            block_ids=block_ids,
            half_win=half_win,
            holes=[(-35.0, 10.0)],
            offsets=offs,
            mode="km8",
            incoh_metric="km_log_ratio",
            compute_composition=False,
        )
        self.assertIn("coding_sentinel", meta)
        self.assertIsNotNone(prof.z_coh_blocks)
        self.assertIsNotNone(prof.q_incoh_blocks)
        # Verify hole [-35, +10] is excluded cleanly.
        self.assertFalse(bool(np.any(prof.resolved_valid_mask()[(offs >= -35.0) & (offs <= 10.0)])))
        arr = evaluate_q2_q3_array(prof, n_perm=100, n_boot=30, seed=1234)
        self.assertEqual(arr.status_q2, "RESOLVED")
        self.assertEqual(arr.status_q3, "RESOLVED")
        self.assertLessEqual(abs(arr.nrl_hat_bp - nrl_true), 5.0)
        self.assertLessEqual(abs(arr.d_hat_bp - d_true), 5.0)
        # Also verify Q1 directly using z_coh_blocks U-statistic path!
        q1 = evaluate_q1_adaptive(prof, nrl_bp=arr.nrl_hat_bp, center_offset_bp=arr.d_hat_bp, n_perm=200, n_boot=40, seed=1234)
        self.assertEqual(q1.status, "ROTATIONAL_CORE_ENRICHED")
        self.assertIn("p_coh", q1.channels)
        self.assertIn("q_incoh", q1.channels)

        # Paired-block regression test (ev == tw identical null must give exact 0.0 blocks & NULL_FLAT!).
        prof_eq, _ = profiles_from_stft_km(
            sigs,
            twin_seqs_or_signals=sigs,
            block_ids=block_ids,
            half_win=half_win,
            holes=[(-35.0, 10.0)],
            offsets=offs,
            mode="km8",
            incoh_metric="km_log_ratio",
            compute_composition=False,
        )
        vm_eq = prof_eq.resolved_valid_mask()
        self.assertIsNotNone(prof_eq.z_coh_blocks)
        self.assertIsNotNone(prof_eq.p_coh_blocks)
        self.assertIsNotNone(prof_eq.q_incoh_blocks)
        self.assertLessEqual(float(np.max(np.abs(prof_eq.z_coh[vm_eq]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(prof_eq.q_incoh[vm_eq]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(prof_eq.z_coh_blocks[:, vm_eq]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(prof_eq.p_coh_blocks[:, vm_eq]))), 1e-12)
        self.assertLessEqual(float(np.max(np.abs(prof_eq.q_incoh_blocks[:, vm_eq]))), 1e-12)
        q1_eq = evaluate_q1_adaptive(prof_eq, nrl_bp=165.0, n_perm=200, n_boot=30, seed=1234)
        self.assertEqual(q1_eq.status, "NULL_FLAT")

        # Paired event vs flat-noise twins with explicit twin_block_ids -> recovers signal cleanly!
        tw_sigs = rng.normal(0.0, 0.50, size=(n_ev, t_steps.size))
        prof_pair, _ = profiles_from_stft_km(
            sigs,
            twin_seqs_or_signals=tw_sigs,
            block_ids=block_ids,
            twin_block_ids=block_ids,
            half_win=half_win,
            holes=[(-35.0, 10.0)],
            offsets=offs,
            mode="km8",
            incoh_metric="km_log_ratio",
            compute_composition=False,
        )
        q1_pair = evaluate_q1_adaptive(prof_pair, nrl_bp=165.0, center_offset_bp=d_true, n_perm=200, n_boot=30, seed=1235)
        self.assertEqual(q1_pair.status, "ROTATIONAL_CORE_ENRICHED")


if __name__ == "__main__":
    unittest.main()
