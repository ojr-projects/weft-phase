#!/usr/bin/env python3
"""Blinded Order-2/3 calibration & power runner for Paramecium Exp B retention.

STRICT ORDER-2/3 BLINDING & VAULT RULES:
- `real_10_3bp_outcomes_computed = False` ALWAYS! NEVER evaluates or prints the
  real 10.3 bp interaction slope, z-score, p-value, or OOF Delta LL on unpermuted
  real DEV retention counts.
- All Order-2/3 evaluations run strictly on WGD1-component-permuted / sign-flipped
  nulls (and known-strength synthetic injections added ON TOP of permuted real
  DEV nulls), preserving real MIRET counts, real phi=2.04 overdispersion, real
  WGD1 clusters, and all real Z_nuis correlations 100% intact.
- Enforces `exp_b_guard.load_paramecium_lock()` and `assert_dev_scaffold_only()`
  (`0` VAULT_FINAL records touched). Zero AST `assert` statements (`python3 -O`).
"""
from __future__ import annotations

import argparse
import ast
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.special import expit

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.paramecium_exp_b import exp_b_retention_model as rm
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import REPO_ROOT as GUARD_ROOT, sha256_file

SCHEMA_VERSION = "PARAMECIUM_EXPB_STAGE23_RETENTION_CAL_POWER_v1"
REAL_10_3BP_OUTCOMES_COMPUTED = False
DEFAULT_OUT_JSON = GUARD_ROOT / "results" / "paramecium_exp_b" / "stage23_retention_calibration_power.json"

REQUIRED_DIRS_GRID: tuple[float, ...] = (0.005, 0.010, 0.015, 0.020, 0.030)
FULL_ARM_DIRS_GRID: tuple[float, ...] = (0.0015, 0.003, 0.005, 0.010, 0.015, 0.020, 0.030)
LONG_ISO_DIRS_GRID: tuple[float, ...] = (0.005, 0.010, 0.015, 0.020, 0.030, 0.045)
WRONG_PERIODS_BP: tuple[tuple[str, float], ...] = (("8.5bp", 8.5), ("12.0bp", 12.0), ("3.00bp", 3.0))


def _count_ast_asserts(py_path: Path) -> int:
    return sum(1 for n in ast.walk(ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))) if isinstance(n, ast.Assert))


def _git_head_short() -> str:
    p = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=str(GUARD_ROOT), capture_output=True, text=True, check=False)
    return p.stdout.strip() if p.returncode == 0 else "UNKNOWN"


def _wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    p, z2 = k / float(n), z * z
    den = 1.0 + z2 / n
    cen = (p + z2 / (2.0 * n)) / den
    rad = (z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)) / den
    return [round(max(0.0, cen - rad), 6), round(min(1.0, cen + rad), 6)]


def _rate_summary(flags: Sequence[bool]) -> dict[str, Any]:
    n, k = len(flags), sum(1 for x in flags if x)
    return {"k": k, "n": n, "rate": round(k / max(1, n), 6), "wilson_95_ci": _wilson_ci(k, n)}


def _median_summary(vals: Sequence[float], digits: int = 6) -> dict[str, float]:
    a = np.asarray(vals, dtype=np.float64)
    return {
        "median": round(float(np.median(a)), digits),
        "mean": round(float(np.mean(a)), digits),
        "p05": round(float(np.quantile(a, 0.05)), digits),
        "p95": round(float(np.quantile(a, 0.95)), digits),
    }


def generate_wgd1_null_features(
    x_91: np.ndarray, comp_ids: np.ndarray, rng: np.random.Generator, *, min_within_size: int = 4,
) -> np.ndarray:
    """Break all real 10.3 bp-to-retention alignment via within/across-WGD1 permutation + cluster sign flip."""
    n = x_91.shape[0]
    perm = np.arange(n, dtype=np.int64)
    signs = np.ones(n, dtype=np.float64)
    uniq, inv = np.unique(comp_ids, return_inverse=True)
    small_pool: list[int] = []
    for ci in range(uniq.size):
        idx = np.flatnonzero(inv == ci)
        s_g = 1.0 if float(rng.random()) < 0.5 else -1.0
        signs[idx] = s_g
        if idx.size >= min_within_size:
            perm[idx] = idx[rng.permutation(idx.size)]
        else:
            small_pool.extend(idx.tolist())
    if len(small_pool) >= 2:
        sp = np.asarray(small_pool, dtype=np.int64)
        perm[sp] = sp[rng.permutation(sp.size)]
    return x_91[perm] * signs[:, None]


def _slice_arm(
    ds: rm.RetentionDataset, feature_key: str, row_mask: np.ndarray, *, build_fold_cache: bool = True,
) -> dict[str, Any]:
    x_raw = ds.primary_re_z_91 if feature_key == "primary_re_z_91" else ds.flank_re_z_91
    ok = row_mask & np.all(np.isfinite(x_raw), axis=1)
    idx = np.flatnonzero(ok)
    comp = ds.wgd1_component_id[idx]
    z_orth = rm.orthonormalize_nuisance(ds.z_nuis_raw[idx])
    k1, m1 = ds.k_iswi1_rep1[idx], ds.m_iswi1_rep1[idx]
    k2, m2 = ds.k_iswi1_rep2[idx], ds.m_iswi1_rep2[idx]
    nc = rm.fit_paired_null_model(k1, m1, k2, m2, z_orth, comp, build_fold_cache=build_fold_cache)
    iid_c = rm.build_iid_oracle_cache(k1, m1, k2, m2, z_orth, ridge=nc.ridge)
    return {
        "n_loci": int(idx.size), "x_91": x_raw[idx], "comp_ids": comp, "z_orth": z_orth,
        "k1": k1, "m1": m1, "k2": k2, "m2": m2, "null_cache": nc, "iid_cache": iid_c,
    }


def _interpolate_mde80(grid_points: Sequence[dict[str, Any]], target_power: float = 0.80) -> dict[str, Any]:
    pts = sorted(grid_points, key=lambda d: float(d["delta_irs"]))
    xs = [float(d["delta_irs"]) for d in pts]
    ys = [float(d["full_gate_power"]["rate"]) for d in pts]
    if ys[0] >= target_power:
        return {"bracketed": False, "bound_type": "upper_bound_below_min_grid", "mde_80_delta_irs": xs[0], "mde_80_beta_logit": round(rm.delta_irs_to_logit(xs[0]), 6)}
    if ys[-1] < target_power:
        return {"bracketed": False, "bound_type": "lower_bound_above_max_grid", "mde_80_delta_irs": xs[-1], "mde_80_beta_logit": round(rm.delta_irs_to_logit(xs[-1]), 6)}
    for i in range(len(pts) - 1):
        if ys[i] <= target_power <= ys[i + 1]:
            span = max(ys[i + 1] - ys[i], 1e-12)
            frac = (target_power - ys[i]) / span
            d_star = xs[i] + frac * (xs[i + 1] - xs[i])
            return {"bracketed": True, "bound_type": "interpolated_exact", "mde_80_delta_irs": round(d_star, 6), "mde_80_beta_logit": round(rm.delta_irs_to_logit(d_star), 6)}
    return {"bracketed": False, "bound_type": "non_monotone_fallback", "mde_80_delta_irs": xs[-1], "mde_80_beta_logit": round(rm.delta_irs_to_logit(xs[-1]), 6)}


def run_step_a_adversarial_probe(
    ds: rm.RetentionDataset, arm_primary: Mapping[str, Any], *, r_probe: int = 30, n_boot: int = 199, seed: int = 202701,
) -> dict[str, Any]:
    """Step A: fast worst-case adversarial unit probe (heavy tails, uneven WGD1+ICC, complete-case parity)."""
    t0, rng, grid = time.monotonic(), np.random.default_rng(seed), ds.grid

    # A1: Heavy-tailed Student-t3 cluster shocks + phi=6.0 beta-binomial on uneven cluster sizes (Kish ~14)
    sizes = np.array([320, 260, 210, 170, 140, 110, 90, 75] + [35] * 32, dtype=np.int64)
    n_a1 = int(np.sum(sizes))
    comp_a1 = np.repeat(np.array([f"adv_c{g:02d}" for g in range(sizes.size)]), sizes)
    z_a1 = rm.orthonormalize_nuisance(np.column_stack([np.ones(n_a1), rng.standard_normal((n_a1, 8))]))
    m1_a1, m2_a1 = rng.integers(30, 80, size=n_a1).astype(np.float64), rng.integers(50, 120, size=n_a1).astype(np.float64)
    t3_shocks = np.repeat(np.clip(rng.standard_t(df=3, size=sizes.size) * 0.45, -2.5, 2.5), sizes)
    eta_a1 = -1.75 + 0.3 * z_a1[:, 1] + t3_shocks
    def _draw_a1(m_v: np.ndarray, sh: float) -> np.ndarray:
        p_v = expit(np.clip(eta_a1 + sh, -10.0, 10.0))
        rho = np.clip(5.0 / np.maximum(m_v - 1.0, 1.0), 1e-5, 0.95)
        conc = (1.0 - rho) / rho
        return rng.binomial(m_v.astype(np.int64), np.clip(rng.beta(np.maximum(p_v * conc, 1e-4), np.maximum((1.0 - p_v) * conc, 1e-4)), 0.0, 1.0)).astype(np.float64)
    k1_a1, k2_a1 = _draw_a1(m1_a1, -0.18), _draw_a1(m2_a1, +0.18)
    nc_a1 = rm.fit_paired_null_model(k1_a1, m1_a1, k2_a1, m2_a1, z_a1, comp_a1, build_fold_cache=False, compute_phi_rep=True)
    iid_a1 = rm.build_iid_oracle_cache(k1_a1, m1_a1, k2_a1, m2_a1, z_a1, ridge=nc_a1.ridge)
    a1_cr2_05, a1_prim_025, a1_iid_05 = [], [], []
    for r in range(r_probe):
        x_a1 = rng.standard_normal((n_a1, grid.n_freqs))
        sc = rm.scan_91freq_fwl_cr2(x_a1, nc_a1, grid, n_boot=n_boot, seed=seed + r)
        orc = rm.fit_oracle_broken_iid_binomial(x_a1[:, grid.f0_index], k1_a1, m1_a1, k2_a1, m2_a1, z_a1, ridge=nc_a1.ridge, cached_iid_null=iid_a1)
        a1_cr2_05.append(sc["p_cr2_t_f0"] < 0.05); a1_prim_025.append(sc["p_primary_f0"] < 0.025); a1_iid_05.append(orc["p_iid"] < 0.05)

    # A2: Real DEV counts + uneven WGD1 blocks (Kish=18.45) + high feature ICC=0.25
    nc_p, iid_p = arm_primary["null_cache"], arm_primary["iid_cache"]
    _, inv_p = np.unique(arm_primary["comp_ids"], return_inverse=True)
    g_p = nc_p.n_components
    a2_cr2_05, a2_prim_025, a2_iid_05 = [], [], []
    for r in range(r_probe):
        x_base = generate_wgd1_null_features(arm_primary["x_91"], arm_primary["comp_ids"], rng)
        # Inject ICC=0.25 cluster-level component into f0 (and correlated band)
        c_eff = rng.standard_normal(g_p)[inv_p]
        x_icc = x_base.copy()
        x_icc[:, grid.f0_index] = math.sqrt(0.75) * rm._std_vec(x_base[:, grid.f0_index]) + math.sqrt(0.25) * c_eff
        sc = rm.scan_91freq_fwl_cr2(x_icc, nc_p, grid, n_boot=n_boot, seed=seed + 1000 + r)
        orc = rm.fit_oracle_broken_iid_binomial(x_icc[:, grid.f0_index], arm_primary["k1"], arm_primary["m1"], arm_primary["k2"], arm_primary["m2"], arm_primary["z_orth"], ridge=nc_p.ridge, cached_iid_null=iid_p)
        a2_cr2_05.append(sc["p_cr2_t_f0"] < 0.05); a2_prim_025.append(sc["p_primary_f0"] < 0.025); a2_iid_05.append(orc["p_iid"] < 0.05)

    # A3: Complete-case (N~13,019) vs missingness-coded (N=33,756) parity on real DEV WGD1-permuted nulls
    arm_cc = _slice_arm(ds, "primary_re_z_91", ds.complete_case_mask, build_fold_cache=False)
    a3_cc_025, a3_cc_05, a3_cc_iid_05 = [], [], []
    for r in range(r_probe):
        x_cc = generate_wgd1_null_features(arm_cc["x_91"], arm_cc["comp_ids"], rng)
        sc = rm.scan_91freq_fwl_cr2(x_cc, arm_cc["null_cache"], grid, n_boot=n_boot, seed=seed + 2000 + r)
        orc = rm.fit_oracle_broken_iid_binomial(x_cc[:, grid.f0_index], arm_cc["k1"], arm_cc["m1"], arm_cc["k2"], arm_cc["m2"], arm_cc["z_orth"], ridge=arm_cc["null_cache"].ridge, cached_iid_null=arm_cc["iid_cache"])
        a3_cc_025.append(sc["p_primary_f0"] < 0.025); a3_cc_05.append(sc["p_cr2_t_f0"] < 0.05); a3_cc_iid_05.append(orc["p_iid"] < 0.05)

    max_fp = max(1, int(math.ceil(0.12 * r_probe)))
    probe_ok = bool(
        (sum(a1_prim_025) <= max_fp) and (sum(a2_prim_025) <= max_fp) and (sum(a3_cc_025) <= max_fp)
        and (sum(a1_iid_05) / r_probe >= 0.35) and (sum(a2_iid_05) / r_probe >= 0.35) and (sum(a3_cc_iid_05) / r_probe >= 0.35)
    )
    return {
        "r_probe": int(r_probe), "elapsed_sec": round(time.monotonic() - t0, 3), "probe_passed": probe_ok,
        "A1_heavy_tail_phi6_t3_shocks": {
            "n_loci": n_a1, "n_clusters": int(sizes.size), "kish_neff": round(nc_a1.kish_neff_components, 4),
            "phi_rep_empirical": round(nc_a1.phi_rep_iswi1, 4), "phi_bb_resid": round(nc_a1.phi_bb_resid, 4),
            "primary_f0_alpha_0025": _rate_summary(a1_prim_025), "cr2_t_f0_alpha_005": _rate_summary(a1_cr2_05),
            "oracle_broken_iid_alpha_005": _rate_summary(a1_iid_05),
        },
        "A2_real_dev_uneven_wgd1_high_feature_icc_025": {
            "n_loci": arm_primary["n_loci"], "n_wgd1_components": nc_p.n_components, "kish_neff": round(nc_p.kish_neff_components, 4),
            "primary_f0_alpha_0025": _rate_summary(a2_prim_025), "cr2_t_f0_alpha_005": _rate_summary(a2_cr2_05),
            "oracle_broken_iid_alpha_005": _rate_summary(a2_iid_05),
        },
        "A3_complete_case_vs_missing_indicator_parity": {
            "complete_case_n_loci": arm_cc["n_loci"], "complete_case_n_components": arm_cc["null_cache"].n_components,
            "complete_case_kish_neff": round(arm_cc["null_cache"].kish_neff_components, 4),
            "complete_case_rho_bb": round(arm_cc["null_cache"].rho_bb, 6), "complete_case_phi_bb_resid": round(arm_cc["null_cache"].phi_bb_resid, 4),
            "missing_coded_n_loci": arm_primary["n_loci"], "missing_coded_rho_bb": round(nc_p.rho_bb, 6),
            "missing_coded_phi_bb_resid": round(nc_p.phi_bb_resid, 4),
            "complete_case_primary_f0_alpha_0025": _rate_summary(a3_cc_025), "complete_case_cr2_t_f0_alpha_005": _rate_summary(a3_cc_05),
            "complete_case_oracle_iid_alpha_005": _rate_summary(a3_cc_iid_05),
        },
    }


_WORKER_ARM: dict[str, Any] = {}


def _init_worker_arm(arm: dict[str, Any], grid: rm.CompetitorGrid) -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _WORKER_ARM["arm"] = arm
    _WORKER_ARM["grid"] = grid


def _worker_null_rep(args: tuple[int, int]) -> tuple[bool, bool, bool, bool, bool, bool, bool, bool, bool, bool, bool, bool, bool, float, float, float, float, float]:
    rep_seed, n_boot = args
    arm, grid = _WORKER_ARM["arm"], _WORKER_ARM["grid"]
    rng = np.random.default_rng(rep_seed)
    x_perm = generate_wgd1_null_features(arm["x_91"], arm["comp_ids"], rng)
    ev = rm.evaluate_full_retention_model(
        x_perm, arm["k1"], arm["m1"], arm["k2"], arm["m2"], arm["z_orth"], arm["comp_ids"], grid,
        null_cache=arm["null_cache"], iid_cache=arm["iid_cache"], n_boot=n_boot, seed=rep_seed + 7, alpha_gate=0.025, include_oracle=True,
    )
    sc, oo, rp, orc = ev["scan"], ev["oof"], ev["reps"], ev["oracle_broken_iid_binomial"]
    return (
        sc["p_cr2_t_f0"] < 0.025, sc["p_cr2_t_f0"] < 0.05, sc["p_wild_f0"] < 0.025, sc["p_wild_f0"] < 0.05,
        sc["p_primary_f0"] < 0.025, sc["p_primary_f0"] < 0.05, ev["full_gate_promoted"], oo["oof_positive"],
        sc["beats_all_77_offband"], rp["rep_sign_concordant_with_pooled"], orc["p_iid"] < 0.025, orc["p_iid"] < 0.05,
        sc["tost_equivalent"], sc["se_cr2_f0"], sc["df_bm_f0"], sc["analytical_mde_80_dirs"], sc["mde_equiv_80_dirs"], sc["mde_equiv_80_logit"],
    )


def _worker_inj_rep(args: tuple[int, int, float, int]) -> tuple[bool, bool, bool, bool, bool, float, float, float, float, float]:
    rep_seed, n_boot, beta_true, inj_idx = args
    arm, grid = _WORKER_ARM["arm"], _WORKER_ARM["grid"]
    nc = arm["null_cache"]
    rng = np.random.default_rng(rep_seed)
    x_perm = generate_wgd1_null_features(arm["x_91"], arm["comp_ids"], rng)
    k1_j, k2_j = rm.inject_beta_binomial_signal(
        arm["k1"], arm["m1"], arm["k2"], arm["m2"], x_perm[:, inj_idx], beta_true,
        phi_rep=nc.phi_rep_iswi1, rep2_shift=nc.rep2_shift, rng=rng,
    )
    nc_j = rm.fit_paired_null_model(
        k1_j, arm["m1"], k2_j, arm["m2"], arm["z_orth"], arm["comp_ids"],
        ridge=nc.ridge, warm_gamma=nc.gamma, fixed_rho=nc.rho_bb,
        build_fold_cache=False, compute_phi_rep=False, phi_rep_override=nc.phi_rep_iswi1, reuse_hz_from=nc,
    )
    ev = rm.evaluate_full_retention_model(
        x_perm, k1_j, arm["m1"], k2_j, arm["m2"], arm["z_orth"], arm["comp_ids"], grid,
        null_cache=nc_j, n_boot=n_boot, seed=rep_seed + 7, alpha_gate=0.025, include_oracle=False,
    )
    sc = ev["scan"]
    return (
        ev["full_gate_promoted"], sc["p_primary_f0"] < 0.025, sc["beats_all_77_offband"],
        ev["oof"]["oof_positive"], ev["reps"]["rep_sign_concordant_with_pooled"],
        sc["beta_f0"], sc["z_cr2_f0"], sc["studentized_margin_offband_abs"],
        ev["oof"]["oof_delta_ll"], float(sc["z_cr2_91"][inj_idx]),
    )


def run_step_b_null_calibration_arm(
    arm: Mapping[str, Any], grid: rm.CompetitorGrid, *, r_null: int = 200, n_boot: int = 499, seed: int = 202702, workers: int = 4,
) -> dict[str, Any]:
    """Step B: Order-2 real-DEV WGD1-permuted/sign-flipped null calibration for one arm."""
    t0 = time.monotonic()
    nc = arm["null_cache"]
    tasks = [(seed + r * 31, n_boot) for r in range(r_null)]
    if workers > 1 and arm["n_loci"] >= 2000 and r_null >= 8:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker_arm, initargs=(dict(arm), grid)) as ex:
            rows = list(ex.map(_worker_null_rep, tasks, chunksize=4))
    else:
        _init_worker_arm(dict(arm), grid)
        rows = [_worker_null_rep(t) for t in tasks]
    cols = list(zip(*rows))
    cr2_025, cr2_05, wild_025, wild_05, prim_025, prim_05, full_025, oof_pos, beats_off, rep_conc, iid_025, iid_05, tost_eq = cols[:13]
    se_vals, df_vals, mde_an_dirs, mde_eq_dirs, mde_eq_logit = cols[13:]
    iid_rate_05, prim_rate_025, full_rate_025 = sum(iid_05) / max(1, r_null), sum(prim_025) / max(1, r_null), sum(full_025) / max(1, r_null)
    return {
        "r_null": int(r_null), "n_boot": int(n_boot), "elapsed_sec": round(time.monotonic() - t0, 3),
        "n_loci": arm["n_loci"], "n_wgd1_components": nc.n_components, "kish_neff_components": round(nc.kish_neff_components, 4),
        "rho_bb": round(nc.rho_bb, 6), "phi_bb_resid": round(nc.phi_bb_resid, 4), "phi_rep_iswi1": round(nc.phi_rep_iswi1, 4),
        "rejection_rates": {
            "cr2_t_f0_alpha_0025": _rate_summary(cr2_025), "cr2_t_f0_alpha_005": _rate_summary(cr2_05),
            "wild_rademacher_f0_alpha_0025": _rate_summary(wild_025), "wild_rademacher_f0_alpha_005": _rate_summary(wild_05),
            "primary_f0_combined_alpha_0025": _rate_summary(prim_025), "primary_f0_combined_alpha_005": _rate_summary(prim_05),
            "full_gate_91freq_promotion_alpha_0025": _rate_summary(full_025),
            "oof_delta_ll_gt_0_fp": _rate_summary(oof_pos), "beats_all_77_offband_fp": _rate_summary(beats_off),
            "rep_sign_concordant_fp": _rate_summary(rep_conc),
            "ORACLE_BROKEN_IID_BINOMIAL_alpha_0025": _rate_summary(iid_025),
            "ORACLE_BROKEN_IID_BINOMIAL_alpha_005": _rate_summary(iid_05),
            "tost_equivalent_delta_0015_rate": _rate_summary(tost_eq),
        },
        "precision_under_null": {
            "se_cr2_f0_logit": _median_summary(se_vals, 6), "df_bm_f0": _median_summary(df_vals, 3),
            "analytical_mde_80_dirs_at_015": _median_summary(mde_an_dirs, 6),
            "mde_equiv_80_dirs_at_015": _median_summary(mde_eq_dirs, 6),
            "mde_equiv_80_logit_per_sd": _median_summary(mde_eq_logit, 6),
        },
        "verdict": {
            "primary_f0_calibrated_at_0025": bool(prim_rate_025 <= 0.055),
            "full_gate_fwer_le_0025": bool(full_rate_025 <= 0.025),
            "oracle_broken_fails_loudly": bool(iid_rate_05 >= 0.35),
        },
    }


def run_step_c_power_arm(
    arm: Mapping[str, Any], grid: rm.CompetitorGrid, dirs_grid: Sequence[float], *,
    r_inj: int = 100, n_boot: int = 499, seed: int = 202703, workers: int = 4,
) -> dict[str, Any]:
    """Step C: Order-3 known-strength beta-binomial injection power curve on permuted real DEV nulls."""
    t0, nc, grid_rows = time.monotonic(), arm["null_cache"], []
    use_pool = workers > 1 and arm["n_loci"] >= 2000 and r_inj >= 8
    ex = ProcessPoolExecutor(max_workers=workers, initializer=_init_worker_arm, initargs=(dict(arm), grid)) if use_pool else None
    try:
        if ex is None:
            _init_worker_arm(dict(arm), grid)
        for gi, d_irs in enumerate(dirs_grid):
            beta_true = rm.delta_irs_to_logit(d_irs, rm.BASELINE_IRS_REF)
            tasks = [(seed + gi * 10000 + r * 31, n_boot, beta_true, int(grid.f0_index)) for r in range(r_inj)]
            rows = list(ex.map(_worker_inj_rep, tasks, chunksize=4)) if ex is not None else [_worker_inj_rep(t) for t in tasks]
            f_pass, p_pass, spec_pass, oof_pass, rep_pass, b_hats, z_vals, m_vals, oof_vals, _ = zip(*rows)
            grid_rows.append({
                "delta_irs": float(d_irs), "beta_true_logit": round(beta_true, 6),
                "full_gate_power": _rate_summary(f_pass), "p_primary_lt_0025_power": _rate_summary(p_pass),
                "specificity_beats_77_offband_rate": _rate_summary(spec_pass), "oof_delta_ll_gt_0_rate": _rate_summary(oof_pass),
                "rep_sign_concordant_rate": _rate_summary(rep_pass),
                "beta_hat_summary": _median_summary(b_hats, 6), "z_cr2_f0_summary": _median_summary(z_vals, 3),
                "margin_offband_summary": _median_summary(m_vals, 3), "oof_delta_ll_summary": _median_summary(oof_vals, 3),
            })
    finally:
        if ex is not None:
            ex.shutdown(wait=True)
    return {
        "r_inj_per_point": int(r_inj), "n_boot": int(n_boot), "elapsed_sec": round(time.monotonic() - t0, 3),
        "n_loci": arm["n_loci"], "n_wgd1_components": nc.n_components, "kish_neff_components": round(nc.kish_neff_components, 4),
        "baseline_irs_ref": rm.BASELINE_IRS_REF, "phi_rep_injected": round(nc.phi_rep_iswi1, 4),
        "grid_results": grid_rows, "empirical_full_gate_mde_80": _interpolate_mde80(grid_rows, 0.80),
    }


def run_step_c_wrong_period_specificity(
    arm: Mapping[str, Any], grid: rm.CompetitorGrid, *, delta_irs: float = 0.020, r_inj: int = 100, n_boot: int = 499, seed: int = 202704, workers: int = 4,
) -> dict[str, Any]:
    """Step C wrong-period specificity: inject 8.5 bp, 12.0 bp, 3.00 bp at Delta IRS=0.020; verify <= 2.5% false 10.3 bp promotions."""
    t0, nc = time.monotonic(), arm["null_cache"]
    beta_true = rm.delta_irs_to_logit(delta_irs, rm.BASELINE_IRS_REF)
    per_period, all_ok = {}, True
    use_pool = workers > 1 and arm["n_loci"] >= 2000 and r_inj >= 8
    ex = ProcessPoolExecutor(max_workers=workers, initializer=_init_worker_arm, initargs=(dict(arm), grid)) if use_pool else None
    try:
        if ex is None:
            _init_worker_arm(dict(arm), grid)
        for pi, (label, target_bp) in enumerate(WRONG_PERIODS_BP):
            wp_idx = int(np.argmin(np.abs(grid.periods_bp - target_bp)))
            tasks = [(seed + pi * 10000 + r * 31, n_boot, beta_true, wp_idx) for r in range(r_inj)]
            rows = list(ex.map(_worker_inj_rep, tasks, chunksize=4)) if ex is not None else [_worker_inj_rep(t) for t in tasks]
            fp_full, _, fp_spec, _, _, _, z_f0_vals, margins, _, z_wp_vals = zip(*rows)
            wp_detected = [abs(zw) > abs(zf) for zw, zf in zip(z_wp_vals, z_f0_vals)]
            ok_p = bool((sum(fp_full) / max(1, r_inj)) <= 0.025)
            all_ok &= ok_p
            per_period[label] = {
                "injected_freq_idx": wp_idx, "injected_period_bp_exact": round(float(grid.periods_bp[wp_idx]), 6),
                "injected_delta_irs": float(delta_irs), "injected_beta_logit": round(beta_true, 6),
                "false_10_3bp_full_gate_promotion": _rate_summary(fp_full),
                "false_10_3bp_beats_offband_rate": _rate_summary(fp_spec),
                "wrong_period_dominates_f0_rate": _rate_summary(wp_detected),
                "z_f0_summary": _median_summary(z_f0_vals, 3), "z_wrong_period_summary": _median_summary(z_wp_vals, 3),
                "margin_offband_summary": _median_summary(margins, 3), "passes_le_2p5pct": ok_p,
            }
    finally:
        if ex is not None:
            ex.shutdown(wait=True)
    return {"elapsed_sec": round(time.monotonic() - t0, 3), "r_inj_per_period": int(r_inj), "delta_irs": float(delta_irs), "per_period": per_period, "all_wrong_periods_pass_le_2p5pct": all_ok}


def run_stage23_pipeline(
    *, out_json: Path = DEFAULT_OUT_JSON, r_probe: int = 30, r_null: int = 200, r_inj: int = 100, n_boot: int = 499, seed: int = 20270102, workers: int = 4,
) -> dict[str, Any]:
    """Execute full blinded Order-2/3 calibration & power pipeline and write JSON atomically."""
    if REAL_10_3BP_OUTCOMES_COMPUTED is not False:
        raise RuntimeError("BLINDING INVARIANT VIOLATION: real_10_3bp_outcomes_computed must be False.")
    t0 = time.monotonic()
    ds = rm.load_dev_retention_dataset()
    all_mask = np.ones(ds.ies_id.size, dtype=bool)
    arm_primary = _slice_arm(ds, "primary_re_z_91", all_mask, build_fold_cache=True)
    arm_flank = _slice_arm(ds, "flank_re_z_91", all_mask, build_fold_cache=True)
    arm_long = _slice_arm(ds, "primary_re_z_91", ds.is_long_isolated_300, build_fold_cache=True)

    step_a = run_step_a_adversarial_probe(ds, arm_primary, r_probe=r_probe, n_boot=min(n_boot, 199), seed=seed)
    if not step_a["probe_passed"]:
        raise RuntimeError(f"Step A adversarial probe failed gate: {json.dumps(step_a, indent=2)}")

    step_b = {
        "score_primary_two_boundary": run_step_b_null_calibration_arm(arm_primary, ds.grid, r_null=r_null, n_boot=n_boot, seed=seed + 10000, workers=workers),
        "score_mac_flank_only": run_step_b_null_calibration_arm(arm_flank, ds.grid, r_null=r_null, n_boot=n_boot, seed=seed + 20000, workers=workers),
        "is_long_isolated_300": run_step_b_null_calibration_arm(arm_long, ds.grid, r_null=r_null, n_boot=n_boot, seed=seed + 30000, workers=1),
    }
    step_c_power = {
        "score_primary_two_boundary": run_step_c_power_arm(arm_primary, ds.grid, FULL_ARM_DIRS_GRID, r_inj=r_inj, n_boot=n_boot, seed=seed + 40000, workers=workers),
        "score_mac_flank_only": run_step_c_power_arm(arm_flank, ds.grid, FULL_ARM_DIRS_GRID, r_inj=r_inj, n_boot=n_boot, seed=seed + 50000, workers=workers),
        "is_long_isolated_300": run_step_c_power_arm(arm_long, ds.grid, LONG_ISO_DIRS_GRID, r_inj=r_inj, n_boot=n_boot, seed=seed + 60000, workers=1),
    }
    step_c_wrong = run_step_c_wrong_period_specificity(arm_primary, ds.grid, delta_irs=0.020, r_inj=r_inj, n_boot=n_boot, seed=seed + 70000, workers=workers)

    this_file, model_file = Path(__file__).resolve(), Path(rm.__file__).resolve()
    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "real_10_3bp_outcomes_computed": False,
        "blinding_and_vault_seal": {
            "mode": "DEV_ONLY_BLINDED_ORDER23", "real_10_3bp_outcomes_computed": False,
            "unpermuted_real_feature_to_retention_evaluated": False, "vault_final_sealed": True,
            "vault_final_records_read": int(ds.vault_final_records_read), "lock_manifest_sha256": ds.lock_manifest_sha256,
        },
        "runtime_execution_audit": {
            "runner_script": str(this_file.relative_to(GUARD_ROOT)), "runner_sha256": sha256_file(this_file),
            "runner_loc": len(this_file.read_text(encoding="utf-8").splitlines()), "runner_ast_asserts": _count_ast_asserts(this_file),
            "model_script": str(model_file.relative_to(GUARD_ROOT)), "model_sha256": sha256_file(model_file),
            "model_loc": len(model_file.read_text(encoding="utf-8").splitlines()), "model_ast_asserts": _count_ast_asserts(model_file),
            "git_head_short_readonly": _git_head_short(), "python_version": sys.version.split()[0],
            "python_optimize_flag": sys.flags.optimize, "omp_num_threads_env": os.environ.get("OMP_NUM_THREADS", ""),
            "elapsed_sec": round(time.monotonic() - t0, 3),
            "peak_rss_mb_measured": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2),
            "input_sha256s": ds.input_sha256s,
        },
        "model_specification": {
            "estimator": "paired_within_ies_overdispersed_beta_binomial_fwl_cr2",
            "n_nuisance_raw_cols": int(ds.z_nuis_raw.shape[1]), "n_nuisance_rank_primary": int(arm_primary["z_orth"].shape[1]),
            "n_nuisance_rank_long_isolated": int(arm_long["z_orth"].shape[1]), "n_competitor_freqs": int(ds.grid.n_freqs),
            "f0_index": int(ds.grid.f0_index), "n_offband_rivals": int(ds.grid.offband_indices.size),
            "alpha_primary_two_sided": 0.025, "tost_delta_eq_irs": rm.DEFAULT_DELTA_EQ_IRS,
            "tost_delta_eq_logit": round(rm.delta_irs_to_logit(rm.DEFAULT_DELTA_EQ_IRS), 6),
            "full_promotion_gate": "p_primary_f0 < 0.025 AND beats_all_77_offband AND oof_delta_ll > 0 AND rep1_rep2_sign_concordant_with_pooled",
        },
        "step_a_adversarial_probe": step_a,
        "step_b_order2_real_dev_null_calibration": step_b,
        "step_c_order3_injection_power": step_c_power,
        "step_c_order3_wrong_period_specificity": step_c_wrong,
        "overall_order23_gate_verdict": {
            "step_a_probe_passed": bool(step_a["probe_passed"]),
            "all_arms_null_full_gate_fwer_le_0025": all(v["verdict"]["full_gate_fwer_le_0025"] for v in step_b.values()),
            "all_arms_oracle_broken_fails_loudly": all(v["verdict"]["oracle_broken_fails_loudly"] for v in step_b.values()),
            "all_wrong_periods_fp_le_0025": bool(step_c_wrong["all_wrong_periods_pass_le_2p5pct"]),
            "ready_for_order4_unblinding_pending_audit": bool(
                step_a["probe_passed"] and all(v["verdict"]["full_gate_fwer_le_0025"] and v["verdict"]["oracle_broken_fails_loudly"] for v in step_b.values())
                and step_c_wrong["all_wrong_periods_pass_le_2p5pct"]
            ),
        },
    }
    out_p = Path(out_json); out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = out_p.with_name(out_p.name + ".tmp")
    tmp_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_p, out_p)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Blinded Order-2/3 Paramecium Exp B retention calibration & power.")
    ap.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    ap.add_argument("--r-probe", type=int, default=30)
    ap.add_argument("--r-null", type=int, default=200)
    ap.add_argument("--r-inj", type=int, default=100)
    ap.add_argument("--n-boot", type=int, default=499)
    ap.add_argument("--seed", type=int, default=20270102)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    res = run_stage23_pipeline(out_json=a.out_json, r_probe=a.r_probe, r_null=a.r_null, r_inj=a.r_inj, n_boot=a.n_boot, seed=a.seed, workers=a.workers)
    b_p = res["step_b_order2_real_dev_null_calibration"]["score_primary_two_boundary"]["rejection_rates"]
    c_p = res["step_c_order3_injection_power"]["score_primary_two_boundary"]["empirical_full_gate_mde_80"]
    c_l = res["step_c_order3_injection_power"]["is_long_isolated_300"]["empirical_full_gate_mde_80"]
    print(
        f"Stage-2/3 Blinded Cal/Power DONE ({res['runtime_execution_audit']['elapsed_sec']}s) | "
        f"real_10_3bp_computed={res['real_10_3bp_outcomes_computed']} | "
        f"primary_null_full={b_p['full_gate_91freq_promotion_alpha_0025']['rate']} "
        f"oracle_iid_005={b_p['ORACLE_BROKEN_IID_BINOMIAL_alpha_005']['rate']} | "
        f"MDE80(primary/long)={c_p['mde_80_delta_irs']}/{c_l['mde_80_delta_irs']} dIRS | "
        f"wrong_period_ok={res['step_c_order3_wrong_period_specificity']['all_wrong_periods_pass_le_2p5pct']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
