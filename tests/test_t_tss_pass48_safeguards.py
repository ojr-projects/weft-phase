"""Pass-48 safeguard unit tests (Steers 245, 246, 248, 249) for EXP T-TSS Stage 1.

Kills all 3 previously surviving Pass-48 mutants (`mut_1`, `mut_2`, `mut_4`):
  1. Unified 4A fit-vs-zero-shot path self-consistency (`<= 1e-12`) + catches any
     monkeypatched asymmetric zero-shot logit blur (`mut_1` / Steer 245).
  2. Pair-arm `TIER_4` hard-refusal in `evaluate_frame_h_pair_arm` (`mut_2` / Steer 249).
  3. `0.60` chemical-map `r_half_phasor` floor in `route_from_ceiling` (`mut_4` / Steer 249).
Also verifies Steer 246 programmatic `best_case_gain_if_model_true_nats` fields,
Steer 248 `utr5_len_bp > 234.0` cutoff, Steer 249 plot Panel B/C modes, and LOC/AST hygiene.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import ast
from pathlib import Path
import tempfile
import unittest

import numpy as np

from investigations.tree_of_life.t_tss.forecast_softmax import build_psf_matrix
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.stipulation_s1_plots import (
    plot_stipulation_s1_calibration_overlay,
    plot_stipulation_s1_evolutionary_displacement,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
BASES = np.array(["A", "C", "G", "T"])


def _rand_dna(rng: np.random.Generator, length: int) -> str:
    return "".join(BASES[rng.integers(0, 4, size=length)].tolist())


def _make_synthetic_4a_cohort(seed: int = 4801, n_ev: int = 36) -> dict[str, object]:
    rng = np.random.default_rng(seed)
    offs = np.arange(20.0, 161.0, 1.0)
    seqs = [_rand_dna(rng, 1101) for _ in range(n_ev)]
    holes = [[(-35.0, 11.0)]] * n_ev
    rf = P.build_rotational_features(seqs, holes, model_variant="m2", regime="4A", offsets_bp=offs)
    # Plant genuine 10.3 bp rotational tilt so fitted beta[-2:] is strongly nonzero
    logits = -0.5 * ((offs[None, :] - 85.0) / 28.0) ** 2 + 0.65 * rf["rot_features"][:, :, -2]
    p = np.exp(logits - np.max(logits, axis=1, keepdims=True))
    p /= np.sum(p, axis=1, keepdims=True)
    counts = np.array([rng.multinomial(300, p[i]) for i in range(n_ev)], dtype=np.float64)
    # Put 20 promoters at utr5=200 (161..234, should NOT pass >234) and 16 at utr5=260 (>234)
    utr5 = np.array([200.0 if i < 20 else 260.0 for i in range(n_ev)], dtype=np.float64)
    return {
        "arm_key": "syn_4a_calib", "species_key": "syn", "offsets_w": offs,
        "seqs": seqs, "counts_w": counts, "counts_h1_w": 0.5 * counts, "counts_h2_w": 0.5 * counts,
        "core_holes": holes, "tss_breadth_bp": np.full(n_ev, 2.0), "utr5_len_bp": utr5,
        "block_ids": np.asarray([f"chr1:{i // 3}" for i in range(n_ev)], dtype=str),
        "gene_ids": np.asarray([f"G{i}" for i in range(n_ev)], dtype=str),
        "chroms": np.asarray(["chr1"] * n_ev, dtype=str), "extra": {},
    }


class TestTTssPass48Safeguards(unittest.TestCase):
    """Targeted regression & mutant-killing tests for Pass-48 Steers 245-249."""

    def test_01_mut1_steer245_4a_fit_equals_zeroshot_and_catches_asymmetric_blur(self) -> None:
        """Steer 245 / mut_1: fit_beta=False with own beta reproduces fit_beta=True to <=1e-12."""
        coh = _make_synthetic_4a_cohort(seed=4801, n_ev=36)
        fit_r = P.evaluate_single_species_arm(
            coh, model_variant="m2", regime="4A", sigma_meas_bp=5.5,
            a_dw_emp=0.45, is_chemical_calib=False, fit_beta=True,
            n_perm=15, seed=48, run_rival_scan=False,
        )
        self_r = P.evaluate_single_species_arm(
            coh, model_variant="m2", regime="4A", sigma_meas_bp=5.5,
            a_dw_emp=0.45, is_chemical_calib=False, fit_beta=False,
            beta_frozen=fit_r["beta"], feature_scales=fit_r["feature_scales"],
            n_perm=15, seed=48, run_rival_scan=False,
        )
        self.assertFalse(fit_r["use_logit_psf"])
        self.assertFalse(self_r["use_logit_psf"])
        self.assertGreater(fit_r["mean_g_nats"], 0.002)
        self.assertLessEqual(abs(fit_r["mean_g_nats"] - self_r["mean_g_nats"]), 1e-12)
        self.assertLessEqual(abs(fit_r["mean_g_reg_nats"] - self_r["mean_g_reg_nats"]), 1e-12)

        # Steer 246: frozen-beta call populates model-implied best-case KL fields
        self.assertIn("best_case_gain_if_model_true_nats", self_r)
        self.assertGreater(self_r["best_case_gain_if_model_true_nats"], 0.0)
        self.assertGreater(self_r["floor_over_best_case_ratio"], 0.0)
        self.assertGreater(self_r["best_case_in_se_units"], 0.0)

        # Steer 248: long_utr_sensitivity uses utr5_len_bp > 234.0 (16 promoters, NOT 36!)
        self.assertEqual(fit_r["long_utr_sensitivity"]["utr5_min_bp_exclusive"], 234.0)
        self.assertEqual(fit_r["long_utr_sensitivity"]["n_long_utr"], 16)
        self.assertEqual(fit_r["long_utr_sensitivity"]["status"], "INSUFFICIENT_N")

        # Prove an asymmetric zero-shot blur regression is caught loudly
        orig_fn = P._apply_logit_psf
        try:
            def _broken_blur(offs_w: np.ndarray, rot_f: np.ndarray, *, model_variant: str, regime: str, sigma_meas_bp: float, fit_beta: bool = False) -> tuple[np.ndarray, bool]:
                if (model_variant == "m2") and (regime == "4A") and (not fit_beta) and (sigma_meas_bp > 3.5):
                    k_ph = build_psf_matrix(offs_w, sigma_meas_bp)
                    out = rot_f.copy()
                    out[:, :, -2:] = np.einsum("uv,nvr->nur", k_ph, out[:, :, -2:])
                    return out, True
                return rot_f, False

            P._apply_logit_psf = _broken_blur
            brk_r = P.evaluate_single_species_arm(
                coh, model_variant="m2", regime="4A", sigma_meas_bp=5.5,
                a_dw_emp=0.45, is_chemical_calib=False, fit_beta=False,
                beta_frozen=fit_r["beta"], feature_scales=fit_r["feature_scales"],
                n_perm=15, seed=48, run_rival_scan=False,
            )
            self.assertTrue(brk_r["use_logit_psf"])
            self.assertGreater(abs(fit_r["mean_g_nats"] - brk_r["mean_g_nats"]), 1e-3)
        finally:
            P._apply_logit_psf = orig_fn

    def test_02_mut2_pair_arm_tier4_hard_refusal_and_tier2_best_case_kl(self) -> None:
        """Steer 249 / mut_2 + Steer 246: TIER_4 pair refuses scoring; TIER_2 emits swap KL."""
        rng = np.random.default_rng(4802)
        offs = np.arange(20.0, 161.0, 1.0)
        n_ev = 20
        seqs_a = [_rand_dna(rng, 1101) for _ in range(n_ev)]
        seqs_b = [_rand_dna(rng, 1101) for _ in range(n_ev)]
        holes = [[(-35.0, 11.0)]] * n_ev
        p = np.exp(-0.5 * ((offs - 85.0) / 22.0) ** 2)
        p /= np.sum(p)
        ya = np.array([rng.multinomial(80, p) for _ in range(n_ev)], dtype=np.float64)
        yb = np.array([rng.multinomial(80, p) for _ in range(n_ev)], dtype=np.float64)
        pair_data = {
            "pair_key": "PAIR_SYN_T4", "track": "mono", "stratum": "all", "offsets_w": offs,
            "seq_a": seqs_a, "seq_b": seqs_b, "y_a": ya, "y_b": yb,
            "c_tss_a": np.zeros(n_ev), "c_tss_b": np.zeros(n_ev), "delta_tss_bp": np.zeros(n_ev),
            "union_core_holes": holes,
            "block_ids": np.asarray([f"chr1:{i // 4}" for i in range(n_ev)], dtype=str),
            "orthogroup_ids": np.asarray([f"OG{i}" for i in range(n_ev)], dtype=str),
        }
        rt_t4 = {
            "assigned_tier": "TIER_4_STOP_AT_CEILING",
            "allow_individual_4a": False, "allow_individual_4b": False,
            "allow_tier3_aggregate": False, "hard_refuse_discovery": True,
        }
        res_t4 = P.evaluate_frame_h_pair_arm(
            pair_data, beta_frozen=[0.2, 0.2, 0.1], feature_scales=[1.0, 1.0, 1.0],
            model_variant="m2", regime="4B", sigma_meas_a=6.0, sigma_meas_b=6.0,
            tier_routing=rt_t4, n_perm=10, seed=48,
        )
        self.assertTrue(res_t4.get("discovery_refused_by_stage1a_ceiling"))
        self.assertNotIn("mean_delta_g_evo", res_t4)
        self.assertNotIn("tier3_matched_group", res_t4)
        self.assertNotIn("placebo1_and_oracle", res_t4)

        # TIER_2 arm emits Steer-246 best-case swap KL ceiling
        rt_t2 = {
            "assigned_tier": "TIER_2",
            "allow_individual_4a": False, "allow_individual_4b": True,
            "allow_tier3_aggregate": False, "hard_refuse_discovery": False,
        }
        res_t2 = P.evaluate_frame_h_pair_arm(
            pair_data, beta_frozen=[0.25, 0.15, 0.10], feature_scales=[1.0, 1.0, 1.0],
            model_variant="m2", regime="4B", sigma_meas_a=6.0, sigma_meas_b=6.0,
            tier_routing=rt_t2, n_perm=10, seed=48,
        )
        self.assertIn("best_case_gain_if_model_true_nats", res_t2)
        self.assertGreater(res_t2["best_case_gain_if_model_true_nats"], 0.0)
        self.assertGreater(res_t2["floor_over_best_case_ratio"], 0.0)
        self.assertGreater(res_t2["best_case_in_se_units"], 0.0)

    def test_03_mut4_chemical_map_r_half_phasor_0p60_floor(self) -> None:
        """Steer 249 / mut_4: route_from_ceiling enforces 0.60 r_half_phasor floor for chem 4A."""
        def _ceil(r_ph: float) -> dict[str, object]:
            return {
                "assigned_tier": "TIER_2",
                "regime_4a_status": "UNMEASURABLE",
                "naked_dna_bias_pass": False,
                "mono_metrics": {"sigma_meas_bp": 4.0, "r_half_mean": 0.90, "r_half_phasor": r_ph, "r_delta_tr": 0.60, "a_dw_emp": 0.40},
                "core_metrics": {},
            }

        self.assertFalse(P.route_from_ceiling(_ceil(0.55), is_chemical_calib=True)["allow_individual_4a"])
        self.assertFalse(P.route_from_ceiling(_ceil(0.599), is_chemical_calib=True)["allow_individual_4a"])
        self.assertTrue(P.route_from_ceiling(_ceil(0.60), is_chemical_calib=True)["allow_individual_4a"])
        self.assertTrue(P.route_from_ceiling(_ceil(0.65), is_chemical_calib=True)["allow_individual_4a"])
        # Non-chemical map cannot use the chemical-map 0.60 phasor bypass
        self.assertFalse(P.route_from_ceiling(_ceil(0.85), is_chemical_calib=False)["allow_individual_4a"])

    def test_04_steer249_plots_and_loc_ast_hygiene(self) -> None:
        """Steer 249: Panel B negative |t| + Panel C tier3_did_bp render cleanly; LOC & 0 asserts."""
        rng = np.random.default_rng(4804)
        offs = np.arange(20.0, 161.0, 1.0)
        p = np.exp(-0.5 * ((offs - 80.0) / 20.0) ** 2)
        p /= np.sum(p)
        c1 = np.array([rng.multinomial(80, p) for _ in range(30)], dtype=np.float64)
        c2 = np.array([rng.multinomial(80, p) for _ in range(30)], dtype=np.float64)
        with tempfile.TemporaryDirectory() as td:
            p_t3 = Path(td) / "evo_t3.png"
            r_t3 = plot_stipulation_s1_evolutionary_displacement(
                p_t3, offsets_bp=offs, phys_profiles_a=c1, phys_profiles_b=c2,
                pred_delta_mu_swap=rng.normal(0.0, 1.0, size=30),
                placebo1_diagnostics={"Patched (a) max|dg|": 0.0, "Patched (b') max|dmu|": 0.0, "|Broken (b) oracle t|": -0.97},
                clade_forest_rows=[
                    {"clade": "PAIR_YEA_03_SKUD_SUVA__mono__all", "diff_in_diff_bp": -3.33, "ci95_low": -6.8, "ci95_high": 0.14, "scope": "N=807, G=201"},
                    {"clade": "PAIR_MET_03_MMUL_CFAM_CD4__cut73__all", "diff_in_diff_bp": -1.92, "ci95_low": -10.1, "ci95_high": 6.2, "scope": "N=166, G=41"},
                ],
                panel_c_mode="tier3_did_bp", highlight_clade="PAIR_YEA_03_SKUD_SUVA__mono__all",
                title="Stipulation-S1 Skud-Suva Tier-3 Frame-H (M2)",
            )
            self.assertTrue(p_t3.is_file() and p_t3.stat().st_size > 1000 and len(r_t3["sha256"]) == 64)
            p_cal = Path(td) / "cal_exp.png"
            r_cal = plot_stipulation_s1_calibration_overlay(
                p_cal, offsets_bp=offs, physical_tracks={"spom_sharp": p},
                p0_profile=p, p1_profile=p, q_incoh_profile=p, re_z_profile=np.cos(2.0 * np.pi * offs / 10.3),
                rival_periods_bp=np.linspace(5.5, 25.0, 77), rival_gains_nats=np.ones(77),
                title="Stipulation-S1: S. pombe (exposed calibration data)",
            )
            self.assertTrue(p_cal.is_file() and p_cal.stat().st_size > 1000 and len(r_cal["sha256"]) == 64)

        limits = {
            "investigations/tree_of_life/t_tss/p4_nulls_and_diagnostics.py": 650,
            "investigations/tree_of_life/t_tss/run_p4_dev_calibration_and_discovery.py": 650,
            "investigations/tree_of_life/t_tss/stipulation_s1_plots.py": 650,
            "investigations/tree_of_life/t_tss/run_p4_pass48_diagnostics.py": 450,
            "tests/test_t_tss_pass48_safeguards.py": 350,
        }
        for rel, cap in limits.items():
            src = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertLessEqual(len(src.splitlines()), cap, msg=f"{rel} exceeds {cap} LOC")
            self.assertEqual(sum(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(src))), 0, msg=f"{rel} has AST assert")


if __name__ == "__main__":
    unittest.main()
