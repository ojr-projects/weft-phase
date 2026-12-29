"""Unit Tests for `investigations/tree_of_life/plot_exp_a_order4_stipulation_s1.py`.

Strictly BLIND synthetic JSON fixtures ONLY (written under `/tmp/` and cleaned up).
Verifies:
  1. 0 AST `assert` statements in both plotter and test modules (`python3 -O` safe) and `<= 700 LOC`.
  2. Exact rendering of `PASS`, `FAIL`, `AMBIGUOUS`, and `NUMERICAL_FAILURE` Order-4 runner payloads
     via both Python API and standalone CLI (`--order4-json` / `--out-png`).
  3. Valid non-empty PNG header (`\\x89PNG\\r\\n\\x1a\\n`), pixel dimensions, and byte-level determinism.
  4. Strict schema validation & refusal of malformed JSONs (missing keys, invalid verdict, inverted CI,
     sealed non-DEV chromosome leak, non-JSON input, missing secondary endpoint).
"""
from __future__ import annotations

import ast
import copy
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life import plot_exp_a_order4_stipulation_s1 as s1plot

PLOT_SCRIPT = REPO_ROOT / "investigations" / "tree_of_life" / "plot_exp_a_order4_stipulation_s1.py"
TEST_SCRIPT = Path(__file__).resolve()
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


def _make_border_dict(
    *,
    status: str = "PASS_BORDER",
    or_conc: float = 1.072,
    or_left: float = 1.068,
    or_right: float = 1.070,
    or_corr: float = 1.066,
    ci_corr: tuple[float, float] = (1.038, 1.095),
    q_hat: float = 0.254,
    art_share: float = 0.062,
    sd_f0: float = 0.25,
    n_L: int = 442_375,
    n_R: int = 442_786,
    n_C: int = 150_529,
) -> dict[str, Any]:
    def _to_beta(or_val: float) -> float:
        return math.log(or_val) / sd_f0 if (math.isfinite(or_val) and or_val > 0.0) else float("nan")

    b_c = _to_beta(or_conc)
    b_l = _to_beta(or_left)
    b_r = _to_beta(or_right)
    b_corr = _to_beta(or_corr)
    return {
        "border_status": status,
        "passes_border_gate": status == "PASS_BORDER",
        "numerical_failure": status == "NUMERICAL_FAILURE",
        "fail_reasons": [] if status == "PASS_BORDER" else [status.lower()],
        "q_hat": q_hat,
        "beta_corr": b_corr,
        "se_corr_block": 0.055 if math.isfinite(b_corr) else float("nan"),
        "z_corr": 4.5 if status == "PASS_BORDER" else 0.6,
        "p_corr": 6.8e-6 if status == "PASS_BORDER" else 0.54,
        "ci95_beta_corr": [_to_beta(ci_corr[0]), _to_beta(ci_corr[1])],
        "artefact_share_corr": art_share,
        "explained_frac": art_share / 1.5 if math.isfinite(art_share) else float("nan"),
        "beta_left_only": b_l,
        "beta_right_only": b_r,
        "beta_concordant": b_c,
        "left_only_or": or_left,
        "right_only_or": or_right,
        "concordant_or": or_conc,
        "border_corrected_or": or_corr,
        "ci95_border_corrected_or": [ci_corr[0], ci_corr[1]],
        "se_left_only_block": 0.032,
        "se_right_only_block": 0.033,
        "se_concordant_block": 0.036,
        "p_left_minus_right": 0.61,
        "p_conc_given_det": 0.42 if status == "PASS_BORDER" else 1.2e-5,
        "border_caveat": "Border pass cannot rule out recovery bias shared identically by both borders",
        "n_events_by_stratum": {"left_only": n_L, "right_only": n_R, "concordant": n_C},
    }


def _make_gate_res(
    *,
    mask_radius: int = 10,
    or_hat: float = 1.072,
    ci95: tuple[float, float] = (1.052, 1.092),
    p_block: float = 1.4e-12,
    passes: tuple[bool, bool, bool, bool, bool | None] = (True, True, True, True, True),
    border_dict: dict[str, Any] | None = None,
    dll_f0: float = 0.00052,
    margin: float = 0.00038,
    top_rival_bp: float = 13.4,
    lopo_pos: float = 16.0,
    num_fail: bool = False,
    n_events: float = 150_529.0,
    include_m3: bool = True,
) -> dict[str, Any]:
    sd_f0 = 0.25
    beta_hat = math.log(or_hat) / sd_f0 if (math.isfinite(or_hat) and or_hat > 0.0) else float("nan")
    c1, c2, c3, c4, c5 = passes

    def _blk(flag: bool | None) -> dict[str, Any] | None:
        if flag is None:
            return None
        return {
            "pass_count": 1 if flag else 0,
            "n_reps": 1,
            "rate": 1.0 if flag else 0.0,
            "wilson_ci95_approx": [0.2065, 1.0] if flag else [0.0, 0.7935],
        }

    b_status = "NOT_EVALUATED"
    b_wrap = None
    if border_dict is not None:
        b_status = str(border_dict["border_status"])
        b_wrap = {
            "pass_count_marginal": 1 if b_status == "PASS_BORDER" else 0,
            "status_counts": {b_status: 1},
            "mean_artefact_share_corr": border_dict["artefact_share_corr"],
            "per_draw": [border_dict],
        }

    return {
        "pipeline_version": "order4_unified_v2.0_20col_frozen",
        "mask_radius_bp": mask_radius,
        "n_valid_steps": {10: 124, 7: 130, 8: 128, 15: 114}.get(mask_radius, 124),
        "n_live_offband_rivals_1df": 76,
        "inference_mode": "panel_restricted",
        "inference_scope": "panel_restricted",
        "alpha_two_sided": 0.025,
        "n_reps": 1,
        "n_events_mean": n_events,
        "n_blocks_active_mean": 5120.0,
        "n_plants": 17,
        "border_gate_evaluated": border_dict is not None,
        "numerical_failure": num_fail,
        "numerical_failure_draws": [num_fail],
        "numerical_failure_reasons": ["solver_nonconverged"] if num_fail else [],
        "waterfall": {
            "col1_fixed_score": _blk(c1),
            "col2_pos_oof_gain": _blk(c2),
            "col3_beats_rivals_76_live": _blk(c3),
            "col4_coding_comb_and_lopo": _blk(c4),
            "col5_border_recovery_gate": _blk(c5),
        },
        "step_diagnostics": {
            "col1_z_block": 7.1 if c1 else 0.7,
            "col1_p_block": p_block,
            "col1_mean_p_block": p_block,
            "col1_beta_hat": beta_hat,
            "col1_se_beta_hat": 0.04,
            "col1_sd_within_f0": sd_f0,
            "col1_or_hat": or_hat,
            "col1_mean_or_hat": or_hat,
            "col1_or_ci95": [ci95[0], ci95[1]],
            "col2_oof_delta_ll_per_event_mean": dll_f0,
            "col3_observed_margin_mean": margin,
            "col3_lb_percentile_mean": margin * 0.68,
            "col3_lb_studentized_mean": margin * 0.64,
            "col3_strongest_rival_period_median_bp": top_rival_bp,
            "col4_lopo_mean_positive_plants": lopo_pos,
            "col4_comb_10p0_gain_mean": dll_f0 * 0.72,
            "col4_comb_30p0_gain_mean": 0.00004,
            "col5_border_status": b_status,
            "col5_border_gate": b_wrap,
        },
        "model2_vs_model3": (
            {
                "non_gating": True,
                "oof_delta_ll_m3_vs_m1_per_event_mean": dll_f0 * 0.65,
                "oof_delta_ll_m2_vs_m3_per_event_mean": dll_f0 * 0.35,
            }
            if include_m3
            else None
        ),
    }


def _make_synthetic_order4_payload(verdict_kind: str) -> dict[str, Any]:
    """Construct an exact runner-schema synthetic Order-4 payload for PASS / FAIL / AMBIGUOUS / NUMERICAL_FAILURE."""
    if verdict_kind == "PASS":
        u_bd = _make_border_dict(status="PASS_BORDER", or_conc=1.072, or_left=1.068, or_right=1.070, or_corr=1.066, ci_corr=(1.038, 1.095), art_share=0.062)
        r_bd = _make_border_dict(status="PASS_BORDER", or_conc=1.072, or_left=1.066, or_right=1.069, or_corr=1.064, ci_corr=(1.031, 1.098), art_share=0.088)
        masks = {
            "pm10": _make_gate_res(mask_radius=10, or_hat=1.072, ci95=(1.052, 1.092), p_block=1.4e-12, passes=(True, True, True, True, True), border_dict=u_bd),
            "pm7": _make_gate_res(mask_radius=7, or_hat=1.074, ci95=(1.054, 1.094), p_block=5.1e-13, passes=(True, True, True, True, True), border_dict=u_bd),
            "pm8": _make_gate_res(mask_radius=8, or_hat=1.073, ci95=(1.053, 1.093), p_block=8.2e-13, passes=(True, True, True, True, True), border_dict=u_bd),
            "pm15": _make_gate_res(mask_radius=15, or_hat=1.068, ci95=(1.046, 1.090), p_block=1.1e-9, passes=(True, True, True, True, True), border_dict=u_bd),
        }
        verdict = {
            "verdict": "PASS",
            "sub_label": "PASS_MEETS_OR_MIN",
            "direction": "positive",
            "reason_codes": ["MASK_PM15_DIRECTION_CONSISTENT", "THINNED_10KB_COL1_CONSISTENT", "ALL_FIVE_PRIMARY_GATES_PASSED", "MEETS_OR_MIN_1P05"],
            "primary_mask": "pm10",
            "primary_or_hat": 1.072,
            "primary_or_ci95": [1.052, 1.092],
            "primary_p_col1": 1.4e-12,
            "primary_gates_passed": {"col1": True, "col2": True, "col3": True, "col4": True, "col5": True},
            "border_status": "PASS_BORDER",
            "meets_or_min_1p05": True,
            "thinned_10kb_col1_consistent": True,
            "summary_text": "PASS (PASS_MEETS_OR_MIN): Synthetic positive 10.3 bp rotational signal cleared all 5 gates.",
            "border_caveat": "Border pass cannot rule out recovery bias shared identically by both borders",
        }
    elif verdict_kind == "FAIL":
        u_bd = _make_border_dict(status="FAIL_BORDER_ARTEFACT", or_conc=1.064, or_left=1.022, or_right=1.020, or_corr=1.001, ci_corr=(0.975, 1.027), art_share=0.985)
        r_bd = _make_border_dict(status="FAIL_BORDER_ARTEFACT", or_conc=1.064, or_left=1.024, or_right=1.021, or_corr=1.003, ci_corr=(0.972, 1.034), art_share=0.940)
        masks = {
            "pm10": _make_gate_res(mask_radius=10, or_hat=1.064, ci95=(1.044, 1.084), p_block=2.1e-10, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm7": _make_gate_res(mask_radius=7, or_hat=1.065, ci95=(1.045, 1.085), p_block=1.8e-10, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm8": _make_gate_res(mask_radius=8, or_hat=1.064, ci95=(1.044, 1.084), p_block=2.0e-10, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm15": _make_gate_res(mask_radius=15, or_hat=1.060, ci95=(1.039, 1.081), p_block=1.9e-8, passes=(True, True, True, True, False), border_dict=u_bd),
        }
        verdict = {
            "verdict": "FAIL",
            "sub_label": "FAIL_BORDER_ARTEFACT",
            "direction": "positive",
            "reason_codes": ["PRIMARY_COL5_BORDER_ARTEFACT"],
            "primary_mask": "pm10",
            "primary_or_hat": 1.064,
            "primary_or_ci95": [1.044, 1.084],
            "primary_p_col1": 2.1e-10,
            "primary_gates_passed": {"col1": True, "col2": True, "col3": True, "col4": True, "col5": False},
            "border_status": "FAIL_BORDER_ARTEFACT",
            "meets_or_min_1p05": True,
            "thinned_10kb_col1_consistent": True,
            "summary_text": "FAIL (FAIL_BORDER_ARTEFACT): Synthetic border-artefact cohort blocked at Col 5.",
            "border_caveat": "Border pass cannot rule out recovery bias shared identically by both borders",
        }
    elif verdict_kind == "AMBIGUOUS":
        u_bd = _make_border_dict(status="AMBIGUOUS_BORDER_NOISE", or_conc=1.055, or_left=1.035, or_right=1.038, or_corr=1.028, ci_corr=(0.992, 1.065), art_share=0.49)
        r_bd = _make_border_dict(status="AMBIGUOUS_BORDER_NOISE", or_conc=1.055, or_left=1.033, or_right=1.036, or_corr=1.024, ci_corr=(0.985, 1.064), art_share=0.55)
        masks = {
            "pm10": _make_gate_res(mask_radius=10, or_hat=1.055, ci95=(1.035, 1.075), p_block=4.8e-8, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm7": _make_gate_res(mask_radius=7, or_hat=1.056, ci95=(1.036, 1.076), p_block=3.1e-8, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm8": _make_gate_res(mask_radius=8, or_hat=1.055, ci95=(1.035, 1.075), p_block=4.0e-8, passes=(True, True, True, True, False), border_dict=u_bd),
            "pm15": _make_gate_res(mask_radius=15, or_hat=1.049, ci95=(1.028, 1.070), p_block=5.2e-6, passes=(True, True, True, True, False), border_dict=u_bd),
        }
        verdict = {
            "verdict": "AMBIGUOUS",
            "sub_label": "AMBIGUOUS_BORDER_NOISE",
            "direction": "positive",
            "reason_codes": ["PRIMARY_COL5_BORDER_NOISE_AMBIGUOUS"],
            "primary_mask": "pm10",
            "primary_or_hat": 1.055,
            "primary_or_ci95": [1.035, 1.075],
            "primary_p_col1": 4.8e-8,
            "primary_gates_passed": {"col1": True, "col2": True, "col3": True, "col4": True, "col5": False},
            "border_status": "AMBIGUOUS_BORDER_NOISE",
            "meets_or_min_1p05": True,
            "thinned_10kb_col1_consistent": True,
            "summary_text": "AMBIGUOUS (AMBIGUOUS_BORDER_NOISE): Single-border noise leaves beta_corr 95% CI spanning zero.",
            "border_caveat": "Border pass cannot rule out recovery bias shared identically by both borders",
        }
    else:  # NUMERICAL_FAILURE
        u_bd = _make_border_dict(status="NUMERICAL_FAILURE", or_conc=float("nan"), or_left=1.01, or_right=1.01, or_corr=float("nan"), ci_corr=(float("nan"), float("nan")), art_share=float("nan"))
        r_bd = copy.deepcopy(u_bd)
        masks = {
            "pm10": _make_gate_res(mask_radius=10, or_hat=float("nan"), ci95=(float("nan"), float("nan")), p_block=float("nan"), passes=(False, False, False, False, False), border_dict=u_bd, num_fail=True),
            "pm7": _make_gate_res(mask_radius=7, or_hat=1.012, ci95=(0.992, 1.032), p_block=0.22, passes=(False, False, False, False, False), border_dict=u_bd),
            "pm8": _make_gate_res(mask_radius=8, or_hat=1.010, ci95=(0.990, 1.030), p_block=0.30, passes=(False, False, False, False, False), border_dict=u_bd),
            "pm15": _make_gate_res(mask_radius=15, or_hat=1.008, ci95=(0.988, 1.028), p_block=0.41, passes=(False, False, False, False, False), border_dict=u_bd),
        }
        verdict = {
            "verdict": "NUMERICAL_FAILURE",
            "sub_label": "NUMERICAL_FAILURE",
            "direction": "none",
            "reason_codes": ["NUMERICAL_FAILURE_CONVERGENCE", "NUMERICAL_FAILURE_PM10"],
            "primary_mask": "pm10",
            "primary_or_hat": float("nan"),
            "primary_or_ci95": [float("nan"), float("nan")],
            "primary_p_col1": float("nan"),
            "primary_gates_passed": {"col1": False, "col2": False, "col3": False, "col4": False, "col5": False},
            "border_status": "NUMERICAL_FAILURE",
            "meets_or_min_1p05": False,
            "thinned_10kb_col1_consistent": False,
            "summary_text": "NUMERICAL_FAILURE: Synthetic non-convergence check.",
            "border_caveat": "Border pass cannot rule out recovery bias shared identically by both borders",
        }

    ep_specs = [
        ("thinned_10kb", 13_912, 1.069, (1.032, 1.107), (True, True, True, False, None)),
        ("bound_B_inv_m_coord", 150_529, 1.070, (1.050, 1.090), (True, True, True, True, None)),
        ("singleton_1p1t", 74_209, 1.065, (1.041, 1.089), (True, True, True, True, verdict_kind == "PASS")),
        ("bound_B_strict", 136_074, 1.071, (1.051, 1.092), (True, True, True, True, verdict_kind == "PASS")),
        ("bound_C_ts", 189_901, 1.068, (1.049, 1.087), (True, True, True, True, verdict_kind == "PASS")),
        ("bound_C_all", 217_999, 1.067, (1.049, 1.085), (True, True, True, True, verdict_kind == "PASS")),
        ("clean_bound_B_ts", 129_955, 1.073, (1.052, 1.094), (True, True, True, True, verdict_kind == "PASS")),
    ]
    secondary_endpoints: dict[str, Any] = {}
    for ep_name, n_ev, or_v, ci_v, p_tup in ep_specs:
        bd_ep = None if p_tup[4] is None else u_bd
        secondary_endpoints[ep_name] = {
            "endpoint": ep_name,
            "metadata": {"n_events": n_ev, "sum_weights": float(n_ev), "n_tiles": 40_000, "role": "mandatory_secondary"},
            "gate_results": _make_gate_res(
                mask_radius=10,
                or_hat=or_v,
                ci95=ci_v,
                p_block=1e-7,
                passes=p_tup,
                border_dict=bd_ep,
                n_events=float(n_ev),
                include_m3=False,
            ),
            "sd_within_f0": 0.25,
        }

    border_breakdowns_pm10 = {
        "mask_radius_bp": 10,
        "concordant_tile_restricted_sensitivity": r_bd,
        "by_read_depth": {
            "reads_1": {
                "read_range": [1, 1],
                "mode": "per_stratum_only",
                "n_events_by_stratum": {"left_only": 240_000, "right_only": 241_000, "concordant": 0},
                "left_only": {"n_events": 240_000, "or_hat": 1.062 if verdict_kind == "PASS" else 1.018},
                "right_only": {"n_events": 241_000, "or_hat": 1.064 if verdict_kind == "PASS" else 1.020},
                "concordant": {"n_events": 0, "status": "empty_stratum", "or_hat": None},
            },
            "reads_2_3": {
                "read_range": [2, 3],
                "mode": "full_border_gate",
                "n_events_by_stratum": {"left_only": 120_000, "right_only": 121_000, "concordant": 58_000},
                "border_gate": copy.deepcopy(u_bd),
            },
            "reads_ge4": {
                "read_range": [4, None],
                "mode": "full_border_gate",
                "n_events_by_stratum": {"left_only": 82_375, "right_only": 80_786, "concordant": 92_529},
                "border_gate": copy.deepcopy(u_bd),
            },
        },
        "by_tissue": {
            t_name: {
                "mode": "full_border_gate",
                "n_events_by_stratum": {"left_only": 110_000, "right_only": 110_000, "concordant": 37_500},
                "border_gate": copy.deepcopy(u_bd),
            }
            for t_name in ("Endosperm", "Primary_Leaf", "Pollen", "Root")
        },
        "steer183_interpretation_caveat": "A border-recovery pass cannot rule out recovery bias shared identically by both borders.",
    }

    return {
        "runner_version": "order4_real_runner_v1.0_frozen",
        "mode": "synthetic_test",
        "generated_utc": "2026-12-29T12:00:00+00:00",
        "elapsed_sec": 12.3,
        "loader_diagnostics": {
            "dropped_unexplained": 0,
            "dev_chroms_loaded": ["chr10", "chr7", "chr4", "chr1"],
            "observed_counts": {"bound_B_primary_ts": 150_529},
        },
        "frozen_spec": {
            "target_mde_or_pre_detection": 1.05,
            "alpha_two_sided": 0.025,
            "n_order4_nuisance_cols": 20,
            "n_live_offband_rivals_1df": 76,
        },
        "primary_mask": "pm10",
        "primary_results_by_mask": masks,
        "border_breakdowns_pm10": border_breakdowns_pm10,
        "secondary_endpoints": secondary_endpoints,
        "verdict": verdict,
    }


def _verify_png_file(path: Path) -> tuple[int, int, bytes]:
    raw = path.read_bytes()
    if len(raw) < 10_000:
        raise AssertionError(f"PNG file too small ({len(raw)} bytes): {path}")
    if not raw.startswith(PNG_SIGNATURE):
        raise AssertionError(f"Invalid PNG signature in {path}")
    # IHDR chunk sits at bytes 16..24 (width, height as big-endian uint32)
    width, height = struct.unpack(">II", raw[16:24])
    if width < 800 or height < 600:
        raise AssertionError(f"Unexpectedly small PNG dimensions {width}x{height} in {path}")
    return width, height, raw


class TestOrder4StipulationS1Plot(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = Path(tempfile.mkdtemp(prefix="test_order4_s1plot_", dir="/tmp"))

    def tearDown(self) -> None:
        shutil.rmtree(self.tmp_dir, ignore_errors=True)

    def test_01_zero_ast_asserts_and_loc_budget(self) -> None:
        for script_path in (PLOT_SCRIPT, TEST_SCRIPT):
            src = script_path.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(script_path))
            assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(assert_nodes), 0, f"Found AST assert(s) in {script_path.name}")
        plot_lines = len(PLOT_SCRIPT.read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(plot_lines, 700, f"Plotter exceeds 700 LOC ({plot_lines})")

    def test_02_render_pass_fail_ambiguous_numerical_failure(self) -> None:
        for v_kind in ("PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE"):
            payload = _make_synthetic_order4_payload(v_kind)
            in_json = self.tmp_dir / f"order4_{v_kind.lower()}.json"
            out_png = self.tmp_dir / f"fig_{v_kind.lower()}.png"
            in_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

            summary = s1plot.load_and_render(in_json, out_png, dpi=140)
            self.assertEqual(summary["verdict"], v_kind)
            w, h, _ = _verify_png_file(out_png)
            self.assertGreater(w, h)

    def test_03_cli_invocation_and_byte_determinism(self) -> None:
        payload = _make_synthetic_order4_payload("PASS")
        in_json = self.tmp_dir / "cli_pass.json"
        out_png_1 = self.tmp_dir / "cli_pass_1.png"
        out_png_2 = self.tmp_dir / "cli_pass_2.png"
        in_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

        for out_p in (out_png_1, out_png_2):
            proc = subprocess.run(
                [sys.executable, "-O", str(PLOT_SCRIPT), "--order4-json", str(in_json), "--out-png", str(out_p), "--dpi", "120"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, f"CLI failed: stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertIn("verdict=PASS", proc.stdout)

        _, _, raw1 = _verify_png_file(out_png_1)
        _, _, raw2 = _verify_png_file(out_png_2)
        self.assertEqual(raw1, raw2, "Deterministic PNG output bytes differed across identical runs")

    def test_04_refuses_malformed_json_and_schema_faults(self) -> None:
        base = _make_synthetic_order4_payload("PASS")
        out_png = self.tmp_dir / "bad.png"

        # 1. Non-JSON text
        bad_txt = self.tmp_dir / "not_json.json"
        bad_txt.write_text("{not valid json", encoding="utf-8")
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.load_and_render(bad_txt, out_png)

        # 2. Missing top-level key
        p_missing = copy.deepcopy(base)
        del p_missing["border_breakdowns_pm10"]
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_missing)

        # 3. Unknown verdict string
        p_bad_v = copy.deepcopy(base)
        p_bad_v["verdict"]["verdict"] = "MAYBE_PASS"
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_bad_v)

        # 4. Inverted confidence interval (lo > hi)
        p_inv_ci = copy.deepcopy(base)
        p_inv_ci["primary_results_by_mask"]["pm10"]["step_diagnostics"]["col1_or_ci95"] = [1.10, 1.02]
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_inv_ci)

        # 5. Missing one of the 7 pre-registered secondary endpoints
        p_miss_ep = copy.deepcopy(base)
        del p_miss_ep["secondary_endpoints"]["thinned_10kb"]
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_miss_ep)

        # 6. Sealed non-DEV chromosome present in loader_diagnostics
        p_sealed = copy.deepcopy(base)
        p_sealed["loader_diagnostics"]["dev_chroms_loaded"] = ["chr10", "chr7", "chr4", "chr1", "chr2"]
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_sealed)

        # 7. Steer 205: refuse PASS verdict beside failed primary gates (contradictory payload)
        p_contra = _make_synthetic_order4_payload("FAIL")
        p_contra["verdict"] = copy.deepcopy(base["verdict"])
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_contra)

        # 8. Steer 205: refuse payload missing loader_diagnostics
        p_no_ld = copy.deepcopy(base)
        del p_no_ld["loader_diagnostics"]
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_no_ld)

        # 9. Steer 205: refuse empty dev_chroms_loaded in loader_diagnostics
        p_empty_ld = copy.deepcopy(base)
        p_empty_ld["loader_diagnostics"]["dev_chroms_loaded"] = []
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.validate_order4_payload(p_empty_ld)

        # 10. CLI non-zero exit on missing input file
        proc = subprocess.run(
            [sys.executable, "-O", str(PLOT_SCRIPT), "--order4-json", str(self.tmp_dir / "missing.json"), "--out-png", str(out_png)],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out_png.exists())

    def test_05_real_runner_synthetic_output_with_91freq_npz_and_sha_check(self) -> None:
        """Steer 205: render a real `exp_a_order4_runner.py` synthetic-mode output + 91-freq `.npz` evidence."""
        from investigations.tree_of_life import exp_a_order4_runner as runner
        from tests import test_exp_a_order4_runner as trun

        run_dir = self.tmp_dir / "real_runner_synth"
        genome = trun._build_synthetic_genome_fixture(
            run_dir, n_blocks_per_chr=8, conc_tpb=2, outer_tpb=1, p_e4=0.35, seed=2026421
        )
        sc = trun._write_scenario_events(
            genome,
            run_dir / "scen",
            a_bio=0.12,
            g_left=0.0,
            g_right=0.0,
            per_tile_raw=700,
            seed=4201,
            masks=(10, 15),
            n_boot=60,
        )
        runner.execute_order4_run(
            synthetic_test_mode=True,
            lock_path=sc["lock_path"],
            receipt_path=sc["receipt_path"],
            checkpoint_dir=sc["checkpoint_dir"],
            evidence_dir=sc["evidence_dir"],
            out_json_path=sc["out_json_path"],
            fig_stub_path=sc["fig_stub_path"],
            cache_dir=sc["cache_dir"],
            fasta_path=genome["fasta_path"],
            opp_json_path=genome["opp_json_path"],
            masks=sc["masks"],
            n_boot=sc["n_boot"],
            verbose=False,
        )
        out_png = self.tmp_dir / "real_runner_synth.png"
        summary = s1plot.load_and_render(sc["out_json_path"], out_png, dpi=140)
        self.assertTrue(summary["used_full_91freq_spectrum"], "Plotter must use full 91-freq .npz spectrum!")
        self.assertIn(summary["verdict"], s1plot.VALID_VERDICTS)
        w, h, _ = _verify_png_file(out_png)
        self.assertGreater(w, h)

        # Verify tampering the Steer-192 .npz SHA256 is refused by plotter
        tampered = json.loads(sc["out_json_path"].read_text(encoding="utf-8"))
        tampered["primary_results_by_mask"]["pm10"]["evidence_npz_sha256"] = "0" * 64
        with self.assertRaises(s1plot.Order4PlotSchemaError):
            s1plot.render_order4_stipulation_s1_plot(tampered, self.tmp_dir / "bad_sha.png", dpi=100)


if __name__ == "__main__":
    unittest.main(verbosity=2)
