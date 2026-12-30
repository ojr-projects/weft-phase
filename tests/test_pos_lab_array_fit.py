"""Verification suite for `pos_lab/profiles.py` and `pos_lab/array_fit.py` (Pass 45).

Run under optimized Python (`-O` strips bare `assert`; 0 AST `assert`s enforced):
    OMP_NUM_THREADS=1 python3 -O -m unittest -v tests/test_pos_lab_array_fit.py
"""
from __future__ import annotations

import ast
import math
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from investigations.tree_of_life.pos_lab import array_fit as af
from investigations.tree_of_life.pos_lab.array_fit import (
    DEFAULT_SIGMA0_BP,
    NRL_MAX_BP,
    NRL_MIN_BP,
    NUCLEOSOME_CORE_BP,
    PositioningProfiles,
    evaluate_q1_adaptive,
    evaluate_q2_q3_array,
    evaluate_q4_shl_deconvolution,
    fit_tss_dual_barrier,
    kornberg_stryer_comb,
    oracle_broken_mouse_legacy,
    profiles_from_stft_km,
    tss_dual_barrier_bases,
)
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET, step_coordinates

REPO_ROOT = Path(__file__).resolve().parents[1]
PROFILES_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab" / "profiles.py"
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
    x_bp: np.ndarray, *, d_true: float, nrl_true: float, gamma_true: float, sigma_step_true: float,
    gc_beta: float, n_blocks: int = 32, noise_scale: float = 0.25, seed: int = 101,
    holes: tuple[tuple[float, float], ...] = (),
) -> PositioningProfiles:
    rng = np.random.default_rng(seed)
    comb = kornberg_stryer_comb(x_bp, d_true, nrl_true, gamma_true, sigma_step_true, DEFAULT_SIGMA0_BP)
    comb_c = comb - float(np.mean(comb))
    p_coh_b = (1.0 * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, noise_scale)
    q_inc_b = (0.8 * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, noise_scale)
    gc_b = (gc_beta * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.20 * abs(gc_beta) + 0.02)
    pat_b = (-0.7 * gc_beta * comb_c)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.20 * abs(gc_beta) + 0.02)
    phase_env = np.sqrt(np.maximum(comb, 0.0)) * np.exp(1j * (0.4 + 0.35 * np.round((x_bp - d_true) / nrl_true)))
    z_b = phase_env[None, :] + (_smooth_noise(rng, n_blocks, x_bp.size, 0.35) + 1j * _smooth_noise(rng, n_blocks, x_bp.size, 0.35))
    return PositioningProfiles(
        x_bp=x_bp, holes=holes, p_coh_blocks=p_coh_b, q_incoh_blocks=q_inc_b,
        delta_gc_blocks=gc_b, delta_poly_at_blocks=pat_b, z_coh_blocks=z_b,
    )


def _make_q4_mixture_profiles(
    x_bp: np.ndarray, *, phased_frac: float, s_true: float, sigma_jitter: float,
    twist_bp: float = 10.3, theta0: float = 0.65, gc_sign: float = -1.0,
    n_blocks: int = 40, z_noise: float = 0.14, y_noise: float = 0.08, seed: int = 77,
) -> PositioningProfiles:
    rng = np.random.default_rng(seed)
    s0 = DEFAULT_SIGMA0_BP
    ap, am = np.exp(-0.5 * ((x_bp + s_true) / s0) ** 2), np.exp(-0.5 * ((x_bp - s_true) / s0) ** 2)
    dphi = 2.0 * math.pi * s_true / twist_bp
    z_sig = phased_frac * np.exp(1j * theta0) * 0.5 * (ap * np.exp(1j * dphi) + am * np.exp(-1j * dphi))
    z_b = z_sig[None, :] + (_smooth_noise(rng, n_blocks, x_bp.size, z_noise) + 1j * _smooth_noise(rng, n_blocks, x_bp.size, z_noise))
    sj_var = s0 * s0 + sigma_jitter * sigma_jitter
    env_sig = phased_frac * 0.5 * (ap + am) + (1.0 - phased_frac) * (s0 / math.sqrt(sj_var)) * np.exp(-0.5 * (x_bp * x_bp) / sj_var)
    q_b = env_sig[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, y_noise)
    gc_b = (gc_sign * 0.5 * env_sig)[None, :] + _smooth_noise(rng, n_blocks, x_bp.size, 0.5 * y_noise)
    return PositioningProfiles(x_bp=x_bp, z_coh_blocks=z_b, q_incoh_blocks=q_b, delta_gc_blocks=gc_b)


def _synth_dna_array(n_ev: int, half_win: int, d_true: float, nrl_true: float, seed: int = 4242) -> np.ndarray:
    """Generate synthetic uint8 DNA windows (0..3) with planted 10.3 bp WW/SS array."""
    rng = np.random.default_rng(seed)
    l_base = 2 * half_win + 1
    b_coords = np.arange(-half_win, half_win + 1, dtype=np.float64)
    env = kornberg_stryer_comb(b_coords, d_true, nrl_true, 0.82, 7.0, 38.0)
    env = env / max(float(np.max(env)), 1e-12)
    rand_phi = rng.uniform(0.0, 2.0 * math.pi, size=(n_ev, 1))
    mod = env[None, :] * (0.60 * np.cos(2.0 * math.pi * F0_TARGET * (b_coords - d_true))[None, :] + 0.40 * np.cos(2.0 * math.pi * F0_TARGET * b_coords[None, :] + rand_phi))
    p_at = np.clip(0.50 + 0.40 * mod - 0.14 * (env[None, :] - 0.35), 0.06, 0.94)
    u = rng.random((n_ev, l_base))
    is_at = u < p_at
    coin = rng.integers(0, 2, size=(n_ev, l_base), dtype=np.uint8)
    return np.where(is_at, np.where(coin == 0, np.uint8(0), np.uint8(3)), np.where(coin == 0, np.uint8(1), np.uint8(2)))


class TestPosLabArrayFit(unittest.TestCase):
    """Comprehensive verification of Pass-45 clade-agnostic Q1-Q4 v3 & Exp T-TSS engine."""

    def test_zero_ast_asserts_and_loc_budget(self) -> None:
        for path in (PROFILES_PATH, ARRAY_FIT_PATH, THIS_TEST_PATH):
            src = path.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(path))
            n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            n_loc = len(src.splitlines())
            self.assertEqual(n_assert, 0, f"Found {n_assert} AST assert(s) in {path.name}")
            self.assertLessEqual(n_loc, 680, f"{path.name} exceeds 680 LOC ({n_loc})")

    def test_three_clade_regimes_at_core_and_gc_core(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        regimes = [("paramecium_short", 151.0, 25.0, 0.78, 8.0), ("cerevisiae_medium", 165.0, -35.0, 0.75, 10.0), ("human_urchin_long", 202.0, 40.0, 0.72, 12.0)]
        for idx, (label, nrl_true, d_true, g_true, ss_true) in enumerate(regimes):
            for gc_beta, expected_sign in ((-0.6, "AT_RICH_CORE"), (+0.6, "GC_RICH_CORE")):
                prof = _make_array_profiles(x, d_true=d_true, nrl_true=nrl_true, gamma_true=g_true, sigma_step_true=ss_true, gc_beta=gc_beta, seed=1000 + 17 * idx + (0 if gc_beta < 0 else 1))
                res = evaluate_q2_q3_array(prof, n_perm=120, n_boot=40, seed=200 + idx)
                self.assertEqual(res.status_q2, "RESOLVED", f"{label} ({expected_sign}) Q2 failed")
                self.assertEqual(res.status_q3, "RESOLVED", f"{label} ({expected_sign}) Q3 failed")
                self.assertLessEqual(abs(res.nrl_hat_bp - nrl_true), 3.0)
                self.assertLessEqual(abs(res.d_hat_bp - d_true), 3.0)
                self.assertEqual(res.gc_core_sign, expected_sign)
                self.assertGreater(float(res.gc_beta) * gc_beta, 0.0)
                q1 = evaluate_q1_adaptive(prof, nrl_bp=res.nrl_hat_bp, center_offset_bp=res.d_hat_bp, n_perm=400, n_boot=80, seed=300 + idx)
                self.assertEqual(q1.status, "ROTATIONAL_CORE_ENRICHED")
                self.assertEqual(q1.gc_core_sign, expected_sign)
                self.assertLessEqual(q1.p_omnibus_fwer, 0.01)
                self.assertIsNotNone(res.cross_gyre)
                self.assertGreater(res.cross_gyre["peak_abs_c_gyre"], 0.4)
                self.assertLessEqual(abs(res.cross_gyre["peak_delta_bp"] - nrl_true), 10.0)

    def test_exp_t_tss_dual_barrier_yeast_and_human(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        for idx, (label, dp_true, dm_true, nrl_true, gc_beta, extra_holes) in enumerate([
            ("yeast_like", 55.0, -180.0, 165.0, -0.5, ()),
            ("human_like", 115.0, -145.0, 195.0, +0.5, ((260.0, 330.0),)),
        ]):
            rng = np.random.default_rng(500 + idx)
            ep, em = tss_dual_barrier_bases(x, dp_true, dm_true, nrl_true, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
            sig_rot = 1.0 * ep + 0.75 * em
            p_b = sig_rot[None, :] + _smooth_noise(rng, 32, x.size, 0.18)
            q_b = (0.85 * sig_rot)[None, :] + _smooth_noise(rng, 32, x.size, 0.18)
            gc_b = (gc_beta * sig_rot)[None, :] + _smooth_noise(rng, 32, x.size, 0.12)
            in_prom = (x >= -35.0) & (x <= 10.0)
            p_b[:, in_prom] += 50.0
            q_b[:, in_prom] -= 40.0
            gc_b[:, in_prom] += 80.0
            for lo, hi in extra_holes:
                in_h = (x >= lo) & (x <= hi)
                p_b[:, in_h] = np.nan
                q_b[:, in_h] += 99.0
            prof = PositioningProfiles(x_bp=x, holes=extra_holes, p_coh_blocks=p_b, q_incoh_blocks=q_b, delta_gc_blocks=gc_b)
            res = fit_tss_dual_barrier(prof, promoter_hole=(-35.0, 10.0), n_perm=120, n_boot=30, seed=600 + idx)
            self.assertEqual(res.status, "RESOLVED_BOTH", f"{label} TSS failed: {res.status}")
            self.assertEqual(res.status_plus1, "RESOLVED")
            self.assertEqual(res.status_minus1, "RESOLVED")
            self.assertEqual(res.status_nfr_width, "RESOLVED")
            self.assertEqual(res.status_nrl, "RESOLVED")
            self.assertLessEqual(abs(res.d_plus1_bp - dp_true), 3.0)
            self.assertLessEqual(abs(res.d_minus1_bp - dm_true), 3.0)
            self.assertLessEqual(abs(res.nrl_bp - nrl_true), 3.0)
            self.assertLessEqual(abs(res.nfr_width_bp - ((dp_true - dm_true) - NUCLEOSOME_CORE_BP)), 5.0)

    def test_steer221_tss_both_directions_and_low_noise_power(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        ep, em = tss_dual_barrier_bases(x, 55.0, -180.0, 165.0, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
        # Direction 1: NO -1 planted -> 0/20 false status_minus1 or status_nfr_width RESOLVED!
        fp_m1 = fp_nfr = ok_p1 = 0
        for r in range(20):
            qb = ep[None, :] + _smooth_noise(np.random.default_rng(1400 + r), 32, x.size, 0.22, kernel_len=9)
            res = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=qb), n_perm=99, n_boot=12, seed=r)
            fp_m1 += int(res.status_minus1 == "RESOLVED")
            fp_nfr += int(res.status_nfr_width == "RESOLVED")
            ok_p1 += int(res.status == "RESOLVED_PLUS1_ONLY" and res.status_plus1 == "RESOLVED")
        self.assertEqual(fp_m1, 0, f"False -1 resolved when absent: {fp_m1}/20")
        self.assertEqual(fp_nfr, 0, f"False NFR resolved when -1 absent: {fp_nfr}/20")
        self.assertGreaterEqual(ok_p1, 18)

        # Direction 2: -1 = 1.25x +1 AND equal strength at low noise 0.1 -> >=90% RESOLVED_BOTH!
        for up, sd, base_seed in ((1.25, 0.25, 1500), (1.25, 0.10, 1600), (1.00, 0.10, 1700)):
            ok_both = 0
            for r in range(10):
                qb = (ep + up * em)[None, :] + _smooth_noise(np.random.default_rng(base_seed + r), 32, x.size, sd, kernel_len=15)
                res = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=qb), n_perm=99, n_boot=12, seed=r)
                ok_both += int(res.status == "RESOLVED_BOTH" and res.status_nfr_width == "RESOLVED" and res.status_nrl == "RESOLVED")
            self.assertGreaterEqual(ok_both, 9, f"Low power at up={up}, sd={sd}: {ok_both}/10")

        # -1 only (no +1 planted) -> RESOLVED_MINUS1_ONLY, plus out-of-bounds +1 / -1 -> UNRESOLVED_BOUNDARY.
        qb_m1 = em[None, :] + _smooth_noise(np.random.default_rng(1800), 32, x.size, 0.20, kernel_len=9)
        r_m1 = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=qb_m1), n_perm=99, n_boot=15, seed=1)
        self.assertEqual(r_m1.status, "RESOLVED_MINUS1_ONLY")
        self.assertEqual(r_m1.status_plus1, "UNRESOLVED")
        self.assertEqual(r_m1.status_minus1, "RESOLVED")
        self.assertEqual(r_m1.status_nfr_width, "UNRESOLVED")

        ep_oob, em_ok = tss_dual_barrier_bases(x, 175.0, -180.0, 165.0, 0.80, 0.60, 8.0)
        r_poob = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=(ep_oob + em_ok)[None, :] + _smooth_noise(np.random.default_rng(1801), 32, x.size, 0.20)), n_perm=99, n_boot=15, seed=2)
        self.assertEqual(r_poob.status_plus1, "UNRESOLVED_BOUNDARY")
        self.assertEqual(r_poob.status_nfr_width, "UNRESOLVED")
        ep_ok, em_oob = tss_dual_barrier_bases(x, 55.0, -290.0, 165.0, 0.80, 0.60, 8.0)
        r_moob = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=(ep_ok + em_oob)[None, :] + _smooth_noise(np.random.default_rng(1802), 32, x.size, 0.20)), n_perm=99, n_boot=15, seed=3)
        self.assertEqual(r_moob.status_minus1, "UNRESOLVED_BOUNDARY")
        self.assertEqual(r_moob.status_nfr_width, "UNRESOLVED")

    def test_steer222_missing_blocks_always_unresolved_nan_p(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        fp_q2 = fp_tss = fp_q1 = 0
        for r in range(100):
            rng = np.random.default_rng(2000 + r)
            q = _smooth_noise(rng, 1, x.size, 1.0, kernel_len=15)[0]
            g = _smooth_noise(rng, 1, x.size, 1.0, kernel_len=15)[0]
            prof = PositioningProfiles(x_bp=x, q_incoh=q, delta_gc=g)
            rq = evaluate_q2_q3_array(prof, seed=r)
            rt = fit_tss_dual_barrier(prof, seed=r)
            rq1 = evaluate_q1_adaptive(prof, seed=r)
            self.assertEqual(rq.status_q2, "UNRESOLVED_NO_BLOCKS")
            self.assertEqual(rq.status_q3, "UNRESOLVED_NO_BLOCKS")
            self.assertTrue(math.isnan(rq.p_array_perm))
            self.assertEqual(rt.status, "UNRESOLVED_NO_BLOCKS")
            self.assertTrue(math.isnan(rt.p_perm) and math.isnan(rt.p_plus1) and math.isnan(rt.p_minus1))
            self.assertEqual(rq1.status, "UNRESOLVED_NO_BLOCKS")
            self.assertTrue(math.isnan(rq1.p_omnibus_fwer))
            fp_q2 += int(rq.status_q2 == "RESOLVED" or rq.status_q3 == "RESOLVED")
            fp_tss += int(rt.status.startswith("RESOLVED"))
            fp_q1 += int(rq1.status not in ("UNRESOLVED_NO_BLOCKS", "NULL_FLAT"))
        self.assertEqual(fp_q2 + fp_tss + fp_q1, 0)
        # Single block (n_blocks = 1 < 2) must also return UNRESOLVED_NO_BLOCKS + p = NaN.
        p1 = PositioningProfiles(x_bp=x, q_incoh_blocks=_smooth_noise(np.random.default_rng(2101), 1, x.size, 1.0))
        self.assertEqual(evaluate_q2_q3_array(p1).status_q2, "UNRESOLVED_NO_BLOCKS")
        self.assertTrue(math.isnan(evaluate_q2_q3_array(p1).p_array_perm))
        self.assertEqual(fit_tss_dual_barrier(p1).status, "UNRESOLVED_NO_BLOCKS")
        self.assertEqual(evaluate_q1_adaptive(p1).status, "UNRESOLVED_NO_BLOCKS")

    def test_steer223_boundary_touching_nrl_is_unresolved_boundary(self) -> None:
        self.assertEqual((NRL_MIN_BP, NRL_MAX_BP), (135.0, 235.0))
        x = np.arange(-500.0, 501.0, 5.0)
        for true_nrl, s0 in ((125.0, 32.0), (130.0, 36.0), (245.0, 40.0), (250.0, 40.0)):
            n_bnd = n_false = n_q2_wh = 0
            for r in range(5):
                qb = kornberg_stryer_comb(x, 0.0, true_nrl, 0.85, 8.0, s0)[None, :] + _smooth_noise(np.random.default_rng(3000 + int(true_nrl) + r), 32, x.size, 0.25, kernel_len=15)
                res = evaluate_q2_q3_array(PositioningProfiles(x_bp=x, q_incoh_blocks=qb), sigma0_bp=s0, n_perm=99, n_boot=15, seed=r)
                n_bnd += int(res.status_q3 == "UNRESOLVED_BOUNDARY")
                n_q2_wh += int(res.status_q2 == "UNRESOLVED_NRL_BOUNDARY")
                n_false += int(res.status_q3 == "RESOLVED" or res.status_q2 == "RESOLVED")
            self.assertEqual(n_false, 0, f"False Q2/Q3 RESOLVED at true_nrl={true_nrl}")
            self.assertEqual(n_bnd, 5, f"Expected UNRESOLVED_BOUNDARY at true_nrl={true_nrl}: {n_bnd}/5")
            self.assertEqual(n_q2_wh, 5, f"Expected Q2 withheld UNRESOLVED_NRL_BOUNDARY at true_nrl={true_nrl}: {n_q2_wh}/5")
        # TSS NRL out-of-bounds -> status_nrl == UNRESOLVED_BOUNDARY & positions withheld (Steer 237 Rule A).
        ep_o, em_o = tss_dual_barrier_bases(x, 55.0, -180.0, 250.0, 0.80, 0.60, 8.0)
        rt = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=(ep_o + em_o)[None, :] + _smooth_noise(np.random.default_rng(3100), 32, x.size, 0.20)), n_perm=99, n_boot=15, seed=1)
        self.assertEqual(rt.status_nrl, "UNRESOLVED_BOUNDARY")
        self.assertEqual(rt.status, "UNRESOLVED_NRL_BOUNDARY")
        self.assertEqual(rt.status_plus1, "UNRESOLVED_NRL_BOUNDARY")
        self.assertEqual(rt.status_minus1, "UNRESOLVED_NRL_BOUNDARY")
        self.assertEqual(rt.status_nfr_width, "UNRESOLVED_NRL_BOUNDARY")

    def test_null_calibration_q1_fwer_and_unresolved_states(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        rng = np.random.default_rng(777)
        n_reps, n_b, fp_count = 80, 24, 0
        for rep in range(n_reps):
            e1 = _smooth_noise(rng, n_b, x.size, 1.0)
            e2 = 0.20 * e1 + math.sqrt(1.0 - 0.04) * _smooth_noise(rng, n_b, x.size, 1.0)
            e3 = _smooth_noise(rng, n_b, x.size, 1.0)
            e4 = -0.75 * e3 + math.sqrt(1.0 - 0.75 * 0.75) * _smooth_noise(rng, n_b, x.size, 1.0)
            prof = PositioningProfiles(x_bp=x, p_coh_blocks=e1, q_incoh_blocks=e2, delta_gc_blocks=e3, delta_poly_at_blocks=e4)
            q1 = evaluate_q1_adaptive(prof, nrl_bp=165.0, n_perm=199, n_boot=30, alpha=0.05, seed=900 + rep)
            fp_count += int(q1.status != "NULL_FLAT")
        self.assertLessEqual(fp_count / n_reps, 0.1125)
        flat_prof = PositioningProfiles(
            x_bp=x, p_coh_blocks=_smooth_noise(rng, 28, x.size, 0.8), q_incoh_blocks=_smooth_noise(rng, 28, x.size, 0.8),
            delta_gc_blocks=_smooth_noise(rng, 28, x.size, 0.8),
            z_coh_blocks=_smooth_noise(rng, 28, x.size, 0.8) + 1j * _smooth_noise(rng, 28, x.size, 0.8),
        )
        res_arr = evaluate_q2_q3_array(flat_prof, n_perm=100, n_boot=25, seed=778)
        self.assertEqual(res_arr.status_q2, "UNRESOLVED")
        self.assertEqual(res_arr.status_q3, "UNRESOLVED")
        res_tss = fit_tss_dual_barrier(flat_prof, n_perm=100, n_boot=20, seed=779)
        self.assertEqual(res_tss.status, "UNRESOLVED")
        self.assertEqual(res_tss.status_plus1, "UNRESOLVED")
        self.assertEqual(res_tss.status_minus1, "UNRESOLVED")
        # Isolated single nucleosome (gamma = 0) -> Q2 RESOLVED, Q3 UNRESOLVED.
        single_prof = _make_array_profiles(x, d_true=12.0, nrl_true=180.0, gamma_true=0.0, sigma_step_true=0.0, gc_beta=0.5, noise_scale=0.15, seed=781)
        res_single = evaluate_q2_q3_array(single_prof, n_perm=100, n_boot=25, seed=782)
        self.assertEqual(res_single.status_q2, "RESOLVED")
        self.assertEqual(res_single.status_q3, "UNRESOLVED")

    def test_steer227_q4_withdrawn_default_and_experimental_gates(self) -> None:
        x = np.arange(-200.0, 201.0, 5.0)
        p_shl36 = _make_q4_mixture_profiles(x, phased_frac=0.20, s_true=36.5, sigma_jitter=30.0, seed=803)
        # Default MUST be withdrawn per Pass-44 Steer 227.
        r_def = evaluate_q4_shl_deconvolution(p_shl36)
        self.assertEqual(r_def.status, "WITHDRAWN_REQUIRES_DYAD_BASELINE")
        self.assertTrue(math.isnan(r_def.s_hat_bp) and math.isnan(r_def.p_coh_present))
        # Experimental mode without blocks -> UNRESOLVED_NO_BLOCKS + p=NaN (Steer 222).
        r_nb = evaluate_q4_shl_deconvolution(PositioningProfiles(x_bp=x, z_coh=p_shl36.mean_channel("z_coh")), allow_unvalidated_experimental=True)
        self.assertEqual(r_nb.status, "UNRESOLVED_NO_BLOCKS")
        self.assertTrue(math.isnan(r_nb.p_coh_present))
        # Experimental synthetic modes still work AND respect p_coh > alpha gate (Steer 230 mutant kill).
        p_jit = _make_q4_mixture_profiles(x, phased_frac=0.0, s_true=0.0, sigma_jitter=30.0, seed=801)
        self.assertEqual(evaluate_q4_shl_deconvolution(p_jit, n_perm=150, n_boot=20, seed=801, allow_unvalidated_experimental=True).status, "UNRESOLVED_JITTER")
        r_exp = evaluate_q4_shl_deconvolution(p_shl36, n_perm=150, n_boot=30, seed=803, allow_unvalidated_experimental=True)
        self.assertEqual(r_exp.status, "IDENTIFIABLE_SHL")
        self.assertLessEqual(abs(r_exp.s_hat_bp - 36.5), 3.5)
        # Kill Q4 p-value gate mutant: n_perm=19 -> p_coh >= 0.05 > alpha=0.001 forces UNRESOLVED/UNRESOLVED_JITTER!
        r_pgate = evaluate_q4_shl_deconvolution(p_shl36, n_perm=19, n_boot=10, alpha=0.001, seed=803, allow_unvalidated_experimental=True)
        self.assertIn(r_pgate.status, ("UNRESOLVED", "UNRESOLVED_JITTER"))

    def test_broken_mouse_oracle_fails_while_array_fit_passes(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        prof_para = _make_array_profiles(x, d_true=0.0, nrl_true=151.0, gamma_true=0.85, sigma_step_true=6.0, gc_beta=-0.7, noise_scale=0.12, seed=901)
        leg_para = oracle_broken_mouse_legacy(x, prof_para.mean_channel("delta_gc"), p_coh=prof_para.mean_channel("p_coh"))
        q1_para = evaluate_q1_adaptive(prof_para, nrl_bp=151.0, n_perm=250, n_boot=50, seed=901)
        arr_para = evaluate_q2_q3_array(prof_para, n_perm=100, n_boot=25, seed=901)
        self.assertTrue(leg_para["oracle_broken"])
        self.assertGreater(q1_para.channels["p_coh"].cmf_estimate, 2.0 * abs(leg_para["legacy_p_coh_cmf"]))
        self.assertEqual(q1_para.status, "ROTATIONAL_CORE_ENRICHED")
        self.assertEqual(arr_para.status_q3, "RESOLVED")
        self.assertLessEqual(abs(arr_para.nrl_hat_bp - 151.0), 2.5)
        prof_at = _make_array_profiles(x, d_true=0.0, nrl_true=186.0, gamma_true=0.75, sigma_step_true=8.0, gc_beta=-0.8, noise_scale=0.12, seed=902)
        leg_at = oracle_broken_mouse_legacy(x, prof_at.mean_channel("delta_gc"), p_coh=prof_at.mean_channel("p_coh"))
        arr_at = evaluate_q2_q3_array(prof_at, n_perm=100, n_boot=25, seed=902)
        self.assertEqual(leg_at["legacy_q1_call"], "LINKER_NFR_ENRICHED")
        self.assertGreaterEqual(abs(leg_at["legacy_q2_d_hat_bp"]), 75.0)
        self.assertEqual(arr_at.status_q2, "RESOLVED")
        self.assertLessEqual(abs(arr_at.d_hat_bp), 2.5)

    def test_steer230_gates_and_powell_local_basin_array_and_tss(self) -> None:
        x = np.arange(-420.0, 421.0, 5.0)
        # 1. Noiseless S. pombe AT-core array guard (both mean-only & block-backed): kills F4a & F4b.
        for d_true in (0.0, -25.0, -50.0, 35.0):
            e = kornberg_stryer_comb(x, d_true, 154.0, 0.85, 8.0, 32.0)
            p_nb = PositioningProfiles(x_bp=x, q_incoh=0.10 * e, delta_gc=-0.06 * e, delta_poly_at=0.015 * e)
            fit_nb = evaluate_q2_q3_array(p_nb, sigma0_bp=32.0, n_perm=10, n_boot=5)
            self.assertEqual(fit_nb.status_q2, "UNRESOLVED_NO_BLOCKS")
            self.assertTrue(math.isnan(fit_nb.p_array_perm))
            self.assertLessEqual(abs(fit_nb.d_hat_bp - d_true), 0.5)
            self.assertLessEqual(abs(fit_nb.nrl_hat_bp - 154.0), 0.5)
            self.assertGreater(fit_nb.r2_joint, 0.999)
            p_blk = PositioningProfiles(
                x_bp=x,
                q_incoh_blocks=np.repeat((0.10 * e)[None, :], 16, axis=0),
                delta_gc_blocks=np.repeat((-0.06 * e)[None, :], 16, axis=0),
                delta_poly_at_blocks=np.repeat((0.015 * e)[None, :], 16, axis=0),
            )
            fit_b = evaluate_q2_q3_array(p_blk, sigma0_bp=32.0, n_perm=49, n_boot=10, seed=7)
            self.assertEqual(fit_b.status_q2, "RESOLVED")
            self.assertEqual(fit_b.status_q3, "RESOLVED")
            self.assertEqual(fit_b.gc_core_sign, "AT_RICH_CORE")

        # 2. Noiseless dual-barrier TSS guard (F4c monotonic start-loss & F4d local Powell bounds).
        ep, em = tss_dual_barrier_bases(x, 45.0, -165.0, 154.0, 0.85, 0.70, 8.0, 32.0)
        sig = ep + 0.80 * em
        p_tss = PositioningProfiles(
            x_bp=x,
            q_incoh_blocks=np.repeat((0.10 * sig)[None, :], 16, axis=0),
            delta_gc_blocks=np.repeat((-0.06 * sig)[None, :], 16, axis=0),
        )
        r_tss = fit_tss_dual_barrier(p_tss, sigma0_bp=32.0, n_perm=49, n_boot=8, seed=11)
        self.assertEqual(r_tss.status, "RESOLVED_BOTH")
        self.assertLessEqual(abs(r_tss.d_plus1_bp - 45.0), 0.5)
        self.assertLessEqual(abs(r_tss.d_minus1_bp + 165.0), 0.5)
        self.assertLessEqual(abs(r_tss.nrl_bp - 154.0), 0.5)
        self.assertGreater(r_tss.r2_joint, 0.999)

        # Direct F4a/F4b/F4c/F4d assertions: simulate uphill Powell & verify local bounds width!
        chs_a, _ = af._collect_fit_channels(p_blk, p_blk.resolved_valid_mask())
        chs_t, _ = af._collect_fit_channels(p_tss, af.build_valid_mask(x, holes=[(-35.0, 10.0)]))
        seen_bounds: list[list[tuple[float, float]]] = []

        class _FakeBadRes:
            def __init__(self, x0: np.ndarray) -> None:
                self.x = x0 + 5.0
                self.fun = 0.85

        def _bad_min(fn, x0, method=None, bounds=None, options=None):  # type: ignore[no-untyped-def]
            seen_bounds.append(list(bounds))
            return _FakeBadRes(np.asarray(x0, dtype=np.float64))

        with patch.object(af, "minimize", side_effect=_bad_min):
            pa, la, _ = af._fit_damped_array_point(x, chs_a, sigma0_bp=32.0, warm_start=(35.0, 154.0, 0.85, 8.0), n_starts=1)
            self.assertLess(la, 1e-12, "Array monotonic start-loss guard (F4a) failed!")
            self.assertLessEqual(seen_bounds[0][0][1] - seen_bounds[0][0][0], 0.65 * 154.0, "Array local d-basin (F4b) missing!")
            seen_bounds.clear()
            pt, lt, _ = af._fit_tss_point(x, chs_t, sigma0_bp=32.0, warm_start=(45.0, -165.0, 154.0, 0.85, 0.70, 8.0), n_starts=1)
            self.assertLess(lt, 1e-12, "TSS monotonic start-loss guard (F4c) failed!")
            self.assertLessEqual(seen_bounds[0][0][1] - seen_bounds[0][0][0], 50.5, "TSS local +1 basin (F4d) missing!")
            self.assertLessEqual(seen_bounds[0][1][1] - seen_bounds[0][1][0], 50.5, "TSS local -1 basin missing!")

        # 3. Direct gate mutant killers for Q2 p-value, Q2 CI, Q3 gamma/dR2/CI, TSS p/CI/NFR/NRL!
        prof_ok = _make_array_profiles(np.arange(-500.0, 501.0, 5.0), d_true=20.0, nrl_true=165.0, gamma_true=0.75, sigma_step_true=8.0, gc_beta=0.5, noise_scale=0.22, seed=4401)
        r_q2_p = evaluate_q2_q3_array(prof_ok, n_perm=19, n_boot=15, alpha=0.001, seed=1)
        self.assertEqual(r_q2_p.status_q2, "UNRESOLVED", "Q2 p-value gate failed!")
        r_q2_ci = evaluate_q2_q3_array(prof_ok, n_perm=80, n_boot=20, max_d_ci_width_bp=0.1, seed=1)
        self.assertEqual(r_q2_ci.status_q2, "UNRESOLVED", "Q2 CI-width gate failed!")
        r_q3_g = evaluate_q2_q3_array(prof_ok, n_perm=80, n_boot=20, gamma_min=0.99, seed=1)
        self.assertEqual(r_q3_g.status_q2, "RESOLVED")
        self.assertEqual(r_q3_g.status_q3, "UNRESOLVED", "Q3 gamma gate failed!")
        r_q3_ci = evaluate_q2_q3_array(prof_ok, n_perm=80, n_boot=20, max_nrl_ci_width_bp=0.1, seed=1)
        self.assertEqual(r_q3_ci.status_q3, "UNRESOLVED", "Q3 CI-width gate failed!")

        x2 = np.arange(-500.0, 501.0, 5.0)
        ep2, em2 = tss_dual_barrier_bases(x2, 55.0, -180.0, 165.0, 0.78, 0.55, 9.0)
        p_tss_ok = PositioningProfiles(x_bp=x2, q_incoh_blocks=(ep2 + em2)[None, :] + _smooth_noise(np.random.default_rng(4402), 32, x2.size, 0.22))
        self.assertEqual(fit_tss_dual_barrier(p_tss_ok, n_perm=19, n_boot=12, alpha=0.001, seed=1).status, "UNRESOLVED")
        self.assertEqual(fit_tss_dual_barrier(p_tss_ok, n_perm=80, n_boot=15, max_ci_width_bp=0.1, seed=1).status, "UNRESOLVED")
        r_nfr_g = fit_tss_dual_barrier(p_tss_ok, n_perm=80, n_boot=15, max_nfr_ci_width_bp=0.1, seed=1)
        self.assertEqual(r_nfr_g.status, "RESOLVED_BOTH")
        self.assertEqual(r_nfr_g.status_nfr_width, "UNRESOLVED")
        self.assertEqual(fit_tss_dual_barrier(p_tss_ok, n_perm=80, n_boot=15, max_nrl_ci_width_bp=0.1, seed=1).status_nrl, "UNRESOLVED")

    def test_steer224_and_225_unified_builder_twins_and_assembly_gaps(self) -> None:
        # 1. DNA sequence array: verify matching point & block channels (with/without twins, with/without p_coh).
        half_win, n_ev, n_blocks = 480, 160, 16
        d_true, nrl_true = 20.0, 165.0
        dna = _synth_dna_array(n_ev, half_win, d_true, nrl_true, seed=5001)
        block_ids = np.repeat(np.arange(n_blocks), n_ev // n_blocks)
        offs = np.arange(-400.0, 401.0, 10.0)

        for inc_p in (False, True):
            prof, meta = profiles_from_stft_km(dna, block_ids=block_ids, half_win=half_win, holes=[(-35.0, 10.0)], offsets=offs, include_p_coh=inc_p)
            self.assertEqual(prof.p_coh is not None, inc_p)
            self.assertEqual(prof.p_coh_blocks is not None, inc_p)
            self.assertIsNotNone(prof.q_incoh_blocks)
            self.assertIsNotNone(prof.delta_gc_blocks)
            self.assertIsNotNone(prof.delta_poly_at_blocks)
            self.assertIsNotNone(prof.z_coh_blocks)
            for name in ("p_coh", "q_incoh", "delta_gc", "delta_poly_at"):
                self.assertEqual(getattr(prof, name) is not None, getattr(prof, f"{name}_blocks") is not None)
            self.assertFalse(bool(np.any(prof.resolved_valid_mask()[(offs >= -35.0) & (offs <= 10.0)])))
            arr = evaluate_q2_q3_array(prof, sigma0_bp=38.0, n_perm=99, n_boot=20, seed=5001)
            self.assertEqual(arr.status_q2, "RESOLVED")
            self.assertEqual(arr.status_q3, "RESOLVED")
            self.assertLessEqual(abs(arr.nrl_hat_bp - nrl_true), 6.0)
            self.assertLessEqual(abs(arr.d_hat_bp - d_true), 6.0)
            q1 = evaluate_q1_adaptive(prof, nrl_bp=arr.nrl_hat_bp, center_offset_bp=arr.d_hat_bp, n_perm=199, n_boot=25, seed=5001)
            self.assertEqual(q1.status, "ROTATIONAL_CORE_ENRICHED")
            self.assertIn("p_coh", q1.channels)
            self.assertIn("delta_gc", q1.channels)

        # 2. Paired twins (ev == tw identical null) -> exact 0.0 across ALL block channels!
        prof_eq, _ = profiles_from_stft_km(dna, twin_seqs_or_signals=dna, block_ids=block_ids, half_win=half_win, holes=[(-35.0, 10.0)], offsets=offs, include_p_coh=True)
        vm_eq = prof_eq.resolved_valid_mask()
        for blk_attr in ("z_coh_blocks", "p_coh_blocks", "q_incoh_blocks", "delta_gc_blocks", "delta_poly_at_blocks"):
            blk = getattr(prof_eq, blk_attr)
            self.assertIsNotNone(blk, f"Missing paired {blk_attr}")
            self.assertLessEqual(float(np.max(np.abs(blk[:, vm_eq]))), 1e-12)
        self.assertEqual(evaluate_q1_adaptive(prof_eq, nrl_bp=165.0, n_perm=199, n_boot=20, seed=5002).status, "NULL_FLAT")

        # 3. Steer 225: 160-bp N-run assembly gaps in 2% of windows -> 0 silent zeros & exact recovery!
        rng_g = np.random.default_rng(5003)
        dna_gap = dna.copy()
        for i in rng_g.choice(n_ev, max(3, int(0.02 * n_ev)), replace=False):
            s = int(rng_g.integers(80, dna_gap.shape[1] - 240))
            dna_gap[i, s : s + 160] = 4
        # Also make one full block completely N-gapped over [-200, -100] to test all-missing NaN preservation!
        dna_gap[block_ids == 0, half_win - 200 : half_win - 90] = 4
        prof_g, _ = profiles_from_stft_km(dna_gap, block_ids=block_ids, half_win=half_win, offsets=offs, include_p_coh=True)
        self.assertEqual(int(np.sum(prof_g.q_incoh_blocks == 0.0)), 0, "Silent 0.0 cells found in q_incoh_blocks!")
        gapped_idx = int(np.argmin(np.abs(offs - (-150.0))))
        self.assertTrue(math.isnan(float(prof_g.q_incoh_blocks[0, gapped_idx])), "All-gapped block-offset must stay NaN!")
        self.assertTrue(math.isnan(float(prof_g.p_coh_blocks[0, gapped_idx])), "All-gapped block-offset p_coh must stay NaN!")
        self.assertTrue(np.isfinite(prof_g.z_coh_blocks[1:, gapped_idx]).all(), "Gap in block 0 leaked into other blocks!")
        arr_g = evaluate_q2_q3_array(prof_g, sigma0_bp=38.0, n_perm=99, n_boot=20, seed=5003)
        self.assertEqual(arr_g.status_q2, "RESOLVED")
        self.assertEqual(arr_g.status_q3, "RESOLVED")
        self.assertLessEqual(abs(arr_g.nrl_hat_bp - nrl_true), 6.0)
        self.assertLessEqual(abs(arr_g.d_hat_bp - d_true), 6.0)
        q1_g = evaluate_q1_adaptive(prof_g, nrl_bp=arr_g.nrl_hat_bp, center_offset_bp=arr_g.d_hat_bp, n_perm=199, n_boot=25, seed=5003)
        self.assertEqual(q1_g.status, "ROTATIONAL_CORE_ENRICHED")

    def test_steer237_smooth_rival_and_nrl_boundary_withholding(self) -> None:
        x = np.arange(-500.0, 501.0, 5.0)
        dome = lambda c, w: np.exp(-0.5 * ((x - c) / w) ** 2)
        ep, em = tss_dual_barrier_bases(x, 55.0, -180.0, 165.0, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
        # 1. Pure smooth humps & dips (60..200 bp, both signs, plus low-noise 200 bp hump) -> 0 false RESOLVED!
        smooth_cases = [
            ("hump60_w60", dome(60.0, 60.0), 0.30, 15, True),
            ("hump_w100", dome(0.0, 100.0), 0.30, 15, True),
            ("hump_w150", dome(0.0, 150.0), 0.30, 15, True),
            ("hump_w200_low", dome(0.0, 200.0), 0.10, 5, False),
            ("dip_w60", -dome(-60.0, 60.0), 0.30, 15, True),
            ("dip_w100", -dome(-60.0, 100.0), 0.30, 15, True),
        ]
        for idx, (label, sig, sd, kern, with_gc) in enumerate(smooth_cases):
            for r in range(3):
                rng = np.random.default_rng(6100 + 20 * idx + r)
                kw = {"q_incoh_blocks": sig[None, :] + _smooth_noise(rng, 32, x.size, sd, kernel_len=kern)}
                if with_gc:
                    kw["delta_gc_blocks"] = (0.5 * sig)[None, :] + _smooth_noise(rng, 32, x.size, 0.7 * sd, kernel_len=kern)
                ft = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, **kw), n_perm=119, n_boot=15, seed=r)
                self.assertFalse(ft.status.startswith("RESOLVED"), f"{label} r={r} false TSS RESOLVED: {ft.status}")
                self.assertNotEqual(ft.status_plus1, "RESOLVED", f"{label} r={r} false +1 RESOLVED")
                self.assertNotEqual(ft.status_minus1, "RESOLVED", f"{label} r={r} false -1 RESOLVED")
                self.assertNotEqual(ft.status_nfr_width, "RESOLVED", f"{label} r={r} false NFR RESOLVED")
                self.assertGreater(ft.r2_smooth_rival, 0.85, f"{label} smooth rival R2 unexpectedly low")
                self.assertLess(ft.delta_r2_vs_smooth_rival, 0.03, f"{label} delta_r2_vs_smooth_rival too high")

        # 2. +1 array + broad hump (no -1) -> 0 false -1 / NFR-width RESOLVED!
        sig_ph = ep + dome(0.0, 150.0)
        for r in range(5):
            rng = np.random.default_rng(2000 + r)
            prof_ph = PositioningProfiles(
                x_bp=x,
                q_incoh_blocks=sig_ph[None, :] + _smooth_noise(rng, 32, x.size, 0.30, kernel_len=15),
                delta_gc_blocks=(0.5 * sig_ph)[None, :] + _smooth_noise(rng, 32, x.size, 0.21, kernel_len=15),
            )
            ft = fit_tss_dual_barrier(prof_ph, n_perm=199, n_boot=20, seed=r)
            self.assertNotEqual(ft.status_minus1, "RESOLVED", f"+1+hump r={r} false -1 RESOLVED")
            self.assertNotEqual(ft.status_nfr_width, "RESOLVED", f"+1+hump r={r} false NFR RESOLVED")

        # 3. True TSS array (+1 & -1) + broad dip keeps RESOLVED_BOTH; +150-bp hump trades -1 power (Pass 46).
        ok_dip = 0
        for r in range(4):
            rng = np.random.default_rng(6400 + r)
            sig_dip = ep + em - dome(-60.0, 150.0)
            prof_a = PositioningProfiles(
                x_bp=x,
                q_incoh_blocks=sig_dip[None, :] + _smooth_noise(rng, 32, x.size, 0.30, kernel_len=15),
                delta_gc_blocks=(0.5 * sig_dip)[None, :] + _smooth_noise(rng, 32, x.size, 0.21, kernel_len=15),
            )
            ft = fit_tss_dual_barrier(prof_a, n_perm=119, n_boot=15, seed=r)
            self.assertGreater(ft.delta_r2_vs_smooth_rival, 0.05)
            ok_dip += int(ft.status == "RESOLVED_BOTH" and ft.status_nfr_width == "RESOLVED")
        self.assertGreaterEqual(ok_dip, 3, f"array+dip lost too much power: {ok_dip}/4")
        rng_h = np.random.default_rng(6420)
        sig_ah = ep + em + dome(0.0, 150.0)
        ft_ah = fit_tss_dual_barrier(
            PositioningProfiles(x_bp=x, q_incoh_blocks=sig_ah[None, :] + _smooth_noise(rng_h, 32, x.size, 0.30, kernel_len=15), delta_gc_blocks=(0.5 * sig_ah)[None, :] + _smooth_noise(rng_h, 32, x.size, 0.21, kernel_len=15)),
            n_perm=119, n_boot=15, seed=0,
        )
        self.assertGreater(ft_ah.delta_r2_vs_smooth_rival, 0.05)
        self.assertEqual(ft_ah.status_minus1, "UNRESOLVED_SMOOTH_RIVAL")

        # 4. Q2 on 200-bp & 60-bp smooth humps -> NOT RESOLVED; crisp 42-bp single nucleosome -> Q2 RESOLVED!
        for w, allowed_q2 in ((200.0, {"UNRESOLVED_NRL_BOUNDARY"}), (60.0, {"UNRESOLVED_SMOOTH_RIVAL", "UNRESOLVED_NRL_BOUNDARY"})):
            n_smooth = 0
            for r in range(4):
                qb = dome(0.0, w)[None, :] + _smooth_noise(np.random.default_rng(6500 + int(w) + r), 32, x.size, 0.30, kernel_len=15)
                ra = evaluate_q2_q3_array(PositioningProfiles(x_bp=x, q_incoh_blocks=qb), n_perm=99, n_boot=15, seed=r)
                self.assertNotEqual(ra.status_q2, "RESOLVED", f"Q2 false RESOLVED on {w:.0f}-bp hump")
                self.assertIn(ra.status_q2, allowed_q2)
                self.assertLess(ra.delta_r2_vs_smooth_rival, 0.0)
                n_smooth += int(ra.status_q2 == "UNRESOLVED_SMOOTH_RIVAL")
            if w == 60.0:
                self.assertGreaterEqual(n_smooth, 2, "60-bp hump must trigger UNRESOLVED_SMOOTH_RIVAL directly")
        qb_s42 = dome(0.0, 42.0)[None, :] + _smooth_noise(np.random.default_rng(6601), 32, x.size, 0.25, kernel_len=15)
        ra_s42 = evaluate_q2_q3_array(PositioningProfiles(x_bp=x, q_incoh_blocks=qb_s42), n_perm=99, n_boot=15, seed=1)
        self.assertEqual(ra_s42.status_q2, "RESOLVED")
        self.assertEqual(ra_s42.status_q3, "UNRESOLVED")
        self.assertGreater(ra_s42.delta_r2_vs_smooth_rival, 0.03)
        # Gate-threshold check: raising min_delta_r2_smooth above observed delta triggers UNRESOLVED_SMOOTH_RIVAL.
        ra_strict = evaluate_q2_q3_array(PositioningProfiles(x_bp=x, q_incoh_blocks=qb_s42), n_perm=99, n_boot=15, min_delta_r2_smooth=0.25, seed=1)
        self.assertEqual(ra_strict.status_q2, "UNRESOLVED_SMOOTH_RIVAL")
        # Direct TSS mut46 killers: NRL-boundary withholding & global smooth-rival gate independent of side rival.
        ep_o, em_o = tss_dual_barrier_bases(x, 55.0, -180.0, 250.0, 0.80, 0.60, 8.0)
        ft_oob = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=(ep_o + em_o)[None, :] + _smooth_noise(np.random.default_rng(6602), 32, x.size, 0.20)), n_perm=99, n_boot=15, seed=1)
        self.assertEqual(ft_oob.status, "UNRESOLVED_NRL_BOUNDARY")
        ft_gl = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=(ep + em)[None, :] + _smooth_noise(np.random.default_rng(6603), 32, x.size, 0.25)), n_perm=99, n_boot=15, min_delta_r2_smooth=0.90, min_delta_r2_smooth_side=0.0, seed=1)
        self.assertEqual(ft_gl.status, "UNRESOLVED_SMOOTH_RIVAL")

    def test_steer238_tss_opposite_barrier_projection_p_minus1_calibrated(self) -> None:
        """Steer 238: on +1-only profiles (zero -1), p_minus1 must stay calibrated (kills nuis_basis removal)."""
        x = np.arange(-500.0, 501.0, 5.0)
        for dp_true, nrl_true, sd in ((25.0, 165.0, 0.10), (55.0, 165.0, 0.02)):
            ep, _ = tss_dual_barrier_bases(x, dp_true, -180.0, nrl_true, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
            n_sig_p = n_res_m1 = 0
            for r in range(10):
                qb = ep[None, :] + _smooth_noise(np.random.default_rng(r), 32, x.size, sd, kernel_len=15)
                res = fit_tss_dual_barrier(PositioningProfiles(x_bp=x, q_incoh_blocks=qb), n_perm=199, n_boot=12, seed=r)
                n_sig_p += int(res.p_minus1 <= 0.05)
                n_res_m1 += int(res.status_minus1 == "RESOLVED")
            self.assertEqual(n_res_m1, 0, f"+1-only (d={dp_true}, sd={sd}) false status_minus1 RESOLVED: {n_res_m1}/10")
            self.assertLessEqual(n_sig_p, 3, f"+1-only (d={dp_true}, sd={sd}) uncalibrated p_minus1<=0.05: {n_sig_p}/10")

    def test_steer241_per_side_smooth_rival_and_negative_nfr_guard(self) -> None:
        """Steer 241: per-side smooth dome rival on both sides, two-hump, negative NFR & dual-array power."""
        x = np.arange(-500.0, 501.0, 5.0)
        dome = lambda c, w: np.exp(-0.5 * ((x - c) / w) ** 2)
        ep, em = tss_dual_barrier_bases(x, 55.0, -180.0, 165.0, 0.78, 0.55, 9.0, DEFAULT_SIGMA0_BP)
        mk = lambda s, sd, sd_g: PositioningProfiles(
            x_bp=x,
            q_incoh_blocks=s[None, :] + _smooth_noise(np.random.default_rng(sd_g), 32, x.size, sd, kernel_len=15),
            delta_gc_blocks=(0.5 * s)[None, :] + _smooth_noise(np.random.default_rng(sd_g + 10000), 32, x.size, 0.7 * sd, kernel_len=15),
        )
        # 1. +1 array + -1-side smooth hump (60 & 100 bp) -> 0 false -1/NFR, +1 kept RESOLVED_PLUS1_ONLY.
        for idx, (c, w) in enumerate(((-100.0, 60.0), (-200.0, 100.0), (0.0, 100.0))):
            for r in range(3):
                ft = fit_tss_dual_barrier(mk(ep + dome(c, w), 0.30, 9000 + 20 * idx + r), n_perm=119, n_boot=15, seed=r)
                self.assertEqual(ft.status_plus1, "RESOLVED", f"+1+hump({c},{w}) r={r} lost +1")
                self.assertEqual(ft.status_minus1, "UNRESOLVED_SMOOTH_RIVAL" if c < 0.0 else ft.status_minus1)
                self.assertNotEqual(ft.status_minus1, "RESOLVED", f"+1+hump({c},{w}) r={r} false -1")
                self.assertNotEqual(ft.status_nfr_width, "RESOLVED", f"+1+hump({c},{w}) r={r} false NFR")
                self.assertEqual(ft.status, "RESOLVED_PLUS1_ONLY")
                self.assertLess(ft.delta_r2_vs_smooth_minus1, 0.03)
                self.assertGreaterEqual(ft.delta_r2_vs_smooth_plus1, 0.03)

        # 2. -1 array + +1-side smooth hump (60 & 100 bp) -> 0 false +1/NFR; 60-bp kills +1 rival removal!
        for idx, (c, w) in enumerate(((60.0, 60.0), (100.0, 60.0), (60.0, 100.0))):
            for r in range(3):
                ft = fit_tss_dual_barrier(mk(em + dome(c, w), 0.30, 9100 + 20 * idx + r), n_perm=119, n_boot=15, seed=r)
                self.assertNotEqual(ft.status_plus1, "RESOLVED", f"-1+hump({c},{w}) r={r} false +1")
                self.assertNotEqual(ft.status_nfr_width, "RESOLVED", f"-1+hump({c},{w}) r={r} false NFR")
                self.assertLess(ft.delta_r2_vs_smooth_plus1, 0.03)
                if w == 60.0:
                    self.assertEqual(ft.status_plus1, "UNRESOLVED_SMOOTH_RIVAL")
                    self.assertEqual(ft.status_minus1, "RESOLVED")
                    self.assertEqual(ft.status, "RESOLVED_MINUS1_ONLY")

        # 3. Two smooth humps & no array (60 & 100 bp) -> 0 false RESOLVED on either side or NRL.
        for idx, w in enumerate((60.0, 100.0)):
            for r in range(3):
                ft = fit_tss_dual_barrier(mk(dome(-200.0, w) + 0.7 * dome(200.0, w), 0.30, 9200 + 20 * idx + r), n_perm=119, n_boot=15, seed=r)
                self.assertFalse(ft.status.startswith("RESOLVED"), f"two_hump w={w} r={r} false {ft.status}")
                self.assertNotEqual(ft.status_plus1, "RESOLVED")
                self.assertNotEqual(ft.status_minus1, "RESOLVED")
                self.assertNotEqual(ft.status_nfr_width, "RESOLVED")
                self.assertNotEqual(ft.status_nrl, "RESOLVED")
                self.assertLess(ft.delta_r2_vs_smooth_minus1, 0.03)

        # 4. Negative fitted NFR width (< 0 bp) explicitly refused as UNRESOLVED_NEGATIVE_NFR.
        ep_n, em_n = tss_dual_barrier_bases(x, 45.0, -85.0, 165.0, 0.78, 0.65, 8.0, DEFAULT_SIGMA0_BP)
        ft_neg = fit_tss_dual_barrier(mk(ep_n + em_n, 0.20, 9300), n_perm=119, n_boot=15, seed=1)
        self.assertEqual(ft_neg.status_plus1, "RESOLVED")
        self.assertEqual(ft_neg.status_minus1, "RESOLVED")
        self.assertEqual(ft_neg.status, "RESOLVED_BOTH")
        self.assertLess(ft_neg.nfr_width_bp, 0.0)
        self.assertEqual(ft_neg.status_nfr_width, "UNRESOLVED_NEGATIVE_NFR")

        # 5. True dual-array preservation (>= 9/10) + crisp 42-bp -1 peak + configurable threshold check.
        ok_both = 0
        for r in range(10):
            ft = fit_tss_dual_barrier(mk(ep + em, 0.30, 9400 + r), n_perm=119, n_boot=15, seed=r)
            ok_both += int(ft.status == "RESOLVED_BOTH" and ft.status_nfr_width == "RESOLVED")
        self.assertGreaterEqual(ok_both, 9, f"True dual-array power dropped: {ok_both}/10")
        ft_s42 = fit_tss_dual_barrier(mk(ep + dome(-180.0, 42.0), 0.30, 9500), n_perm=119, n_boot=15, seed=0)
        self.assertEqual(ft_s42.status, "RESOLVED_BOTH")
        self.assertEqual(ft_s42.status_nfr_width, "RESOLVED")
        ft_hi = fit_tss_dual_barrier(mk(ep + em, 0.30, 9400), n_perm=119, n_boot=15, min_delta_r2_smooth_side=0.90, seed=0)
        self.assertEqual(ft_hi.status, "UNRESOLVED_SMOOTH_RIVAL")
        self.assertEqual(ft_hi.status_plus1, "UNRESOLVED_SMOOTH_RIVAL")
        self.assertEqual(ft_hi.status_minus1, "UNRESOLVED_SMOOTH_RIVAL")
        self.assertEqual(ft_hi.status_nfr_width, "UNRESOLVED_SMOOTH_RIVAL")
        self.assertEqual(ft_hi.status_nrl, "UNRESOLVED_SMOOTH_RIVAL")


if __name__ == "__main__":
    unittest.main()
