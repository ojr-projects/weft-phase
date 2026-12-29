"""Pass 41 Ruling A (Steer 194) — Blind Empirical Recovery Range & Border-Gate Simulation.

STRICT BLINDNESS:
  - Reads ONLY read-count & border-stratum columns (`flags_bitmask`, `elig_bitmask`,
    `border_stratum`, `left_reads`, `right_reads`, `plant_idx`, `bio_idx_or_neg1`) from
    `dev_border_strata.npz`. NEVER opens `center_0based`, `tile_500_id`, or any genomic
    coordinate / 10.3 bp periodicity outcome.
  - All border-gate simulation cohorts are 100% synthetic W22-like packed tiles matching
    empirical DEV event totals (`N_C = 150,529`, `q_hat = 0.2538`), scored by the frozen
    `exp_a_order4_pipeline.evaluate_border_recovery_gate`.

Outputs:
  - `results/tol_exp_a_border_range_sim.json` (empirical read-count bounds + Ruling-A
    PASS / FAIL / AMBIGUOUS simulation table across pure artefacts, mixtures, and true
    OR = 1.05 with 0%, 25%, and 30% false single-border calls).
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import nbinom

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life import tol_guard as tg

DEFAULT_STRATA_NPZ = Path(
    "/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/dev_border_strata.npz"
)
DEFAULT_OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_border_range_sim.json"

COMMITTED_QC_GRID: tuple[float, ...] = pipe.BORDER_GATE_UNEVEN_QC_GRID  # (0.37, 0.40, 0.45, 0.50, 0.55)
UPPER_SENSITIVITY_QC_POINTS: tuple[float, ...] = (0.58, 0.60)
REAL_N_CONCORDANT_TARGET: float = 150_529.0
REAL_Q_HAT_REF: float = 0.253796

_SIM_CTX: dict[str, Any] = {}


def _require(cond: bool, msg: str, exc_type: type[Exception] = RuntimeError) -> None:
    if not cond:
        raise exc_type(msg)


def _git_head_sha() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(REPO_ROOT), stderr=subprocess.DEVNULL
        )
        return out.decode("utf-8").strip()
    except Exception:
        return "unknown"


# ---------------------------------------------------------------------------
# 1. Strictly Blind Empirical Recovery Range from Read Counts & Border Strata
# ---------------------------------------------------------------------------
def _coupled_grid_row(q_c: float, q_hat: float) -> dict[str, Any]:
    q_l = float(q_hat * (1.0 - q_c) / max(1.0 - q_hat, 1e-12))
    denom = float(1.0 - 2.0 * q_c + 2.0 * q_l)
    mult = float((2.0 * (1.0 - q_c)) / denom) if denom > 1e-9 else float("inf")
    eq_rule_pure_art = (
        float(2.0 * (1.0 - q_hat) * denom / (2.0 * (1.0 - q_c)))
        if (1.0 - q_c) > 1e-12
        else float("nan")
    )
    return {
        "qC": round(float(q_c), 5),
        "qL": round(q_l, 5),
        "denom_1_minus_2qC_plus_2qL": round(denom, 5),
        "multiplier": round(mult, 5) if math.isfinite(mult) else None,
        "equal_q_rule_measured_share_on_pure_artefact": round(eq_rule_pure_art, 5),
        "identifiable": bool(denom > 1e-9),
    }


def _fit_overdispersed_nb_mixture(
    obs_sb: np.ndarray, obs_cb: np.ndarray, s_bins: Sequence[tuple[int, int]]
) -> dict[str, Any]:
    """Fit a 3-component Negative Binomial mixture to marginal read-count bins (blind)."""
    obs16 = np.concatenate([obs_sb, obs_cb])

    def _eval(mus: np.ndarray, ws: np.ndarray, r_nb: float) -> tuple[np.ndarray, float, float, float]:
        ws_n = ws / np.sum(ws)
        ps = r_nb / (r_nb + mus)
        p0 = ps ** r_nb
        res_s: list[float] = []
        res_c: list[float] = []
        for lo_b, hi_b in s_bins:
            if hi_b < 100:
                p_ab = sum(nbinom.pmf(k, r_nb, ps) for k in range(lo_b, hi_b + 1))
            else:
                p_ab = nbinom.sf(lo_b - 1, r_nb, ps)
            res_s.append(float(np.sum(ws_n * 2.0 * p0 * p_ab)))
            res_c.append(float(np.sum(ws_n * (1.0 - p0) * p_ab)))
        v = np.asarray(res_s + res_c, dtype=np.float64)
        v = v / max(float(np.sum(v)), 1e-300)
        q = 1.0 - p0
        qh = float(np.sum(ws_n * q * q) / max(float(np.sum(ws_n * q)), 1e-300))
        q_c = float(np.sum(ws_n * (q ** 3)) / max(float(np.sum(ws_n * q * q)), 1e-300))
        q_l = float(
            np.sum(ws_n * q * q * (1.0 - q)) / max(float(np.sum(ws_n * q * (1.0 - q))), 1e-300)
        )
        return v, qh, q_c, q_l

    def _nll(params: np.ndarray) -> float:
        mus = np.exp(np.clip(params[:3], -10.0, 8.0))
        logits = np.array([0.0, params[3], params[4]], dtype=np.float64)
        logits -= np.max(logits)
        ws = np.exp(logits)
        r_nb = math.exp(float(np.clip(params[5], -4.0, 5.0)))
        v, _, _, _ = _eval(mus, ws, r_nb)
        return -float(np.sum(obs16 * np.log(np.maximum(v, 1e-300))))

    starts = (
        np.array([-2.0, 0.0, 2.5, -1.5, -3.5, 0.0]),
        np.array([-3.0, -0.2, 2.2, -2.0, -4.0, -0.5]),
        np.array([-1.5, 0.5, 3.0, -1.0, -3.0, 0.5]),
    )
    best = min(
        (minimize(_nll, s0, method="Nelder-Mead", options={"maxiter": 10000}) for s0 in starts),
        key=lambda r: float(r.fun),
    )
    mus = np.exp(np.clip(best.x[:3], -10.0, 8.0))
    logits = np.array([0.0, best.x[3], best.x[4]], dtype=np.float64)
    logits -= np.max(logits)
    ws = np.exp(logits)
    ws /= np.sum(ws)
    r_nb = math.exp(float(np.clip(best.x[5], -4.0, 5.0)))
    _, qh, q_c, q_l = _eval(mus, ws, r_nb)
    denom = 1.0 - 2.0 * q_c + 2.0 * q_l
    return {
        "model": "3_component_negative_binomial_mixture_16_bins",
        "r_nb_dispersion": round(r_nb, 5),
        "component_means": [round(float(x), 4) for x in mus.tolist()],
        "component_weights": [round(float(x), 5) for x in ws.tolist()],
        "component_q": [round(float(1.0 - (r_nb / (r_nb + m)) ** r_nb), 4) for m in mus.tolist()],
        "fitted_q_hat": round(qh, 5),
        "implied_qC": round(q_c, 5),
        "implied_qL": round(q_l, 5),
        "implied_multiplier": round(float(2.0 * (1.0 - q_c) / denom), 5) if denom > 1e-9 else None,
    }


def compute_empirical_recovery_bounds_blind(strata_npz_path: Path) -> dict[str, Any]:
    """Derive empirical `(qC, qL)` bounds from read counts & border strata ONLY (ZERO positions)."""
    _require(strata_npz_path.is_file(), f"Missing border strata npz: {strata_npz_path}", FileNotFoundError)
    # STRICT BLINDNESS: open ONLY bitmasks, stratum labels, read counts, and plant/bio IDs.
    # NEVER read center_0based, tile_500_id, or any genomic coordinate/periodicity array.
    with np.load(strata_npz_path, allow_pickle=False) as z:
        flags = np.asarray(z["flags_bitmask"])
        elig = np.asarray(z["elig_bitmask"])
        m = ((flags & 32) == 0) & ((flags & 128) != 0) & ((elig & 16) != 0)
        s = np.asarray(z["border_stratum"][m], dtype=np.int64)
        L = np.asarray(z["left_reads"][m], dtype=np.int64)
        R = np.asarray(z["right_reads"][m], dtype=np.int64)
        pl = np.asarray(z["plant_idx"][m], dtype=np.int64)
        bio = np.asarray(z["bio_idx_or_neg1"][m], dtype=np.int64)

    cnt = np.bincount(s, minlength=3)
    n_L, n_R, n_C = int(cnt[0]), int(cnt[1]), int(cnt[2])
    q_hat = float((2.0 * n_C) / (2.0 * n_C + n_L + n_R))

    bins = [1, 2, 3, 4, 6, 10, 20, 50, 10**9]
    bin_labels = ["1", "2", "3", "4-5", "6-9", "10-19", "20-49", ">=50"]
    cond_table: dict[str, list[dict[str, Any]]] = {}
    for nm, arr, single_code in (("P_R_given_left_reads", L, 0), ("P_L_given_right_reads", R, 1)):
        det = (s == single_code) | (s == 2)
        b_idx = np.digitize(arr[det], bins) - 1
        rows: list[dict[str, Any]] = []
        for i, lab in enumerate(bin_labels):
            mk = b_idx == i
            n_i = int(np.sum(mk))
            p_i = float(np.mean(s[det][mk] == 2)) if n_i > 0 else float("nan")
            rows.append({"read_bin": lab, "n_events": n_i, "p_other_border": round(p_i, 5)})
        cond_table[nm] = rows

    # Unbiased Jensen lower bounds for T = E[q^3]/E[q] from conditional concordance rates h(g)
    jensen_bounds: dict[str, dict[str, Any]] = {}
    for nm in ("depth_only_cap60", "depth_x_plant_cap60", "depth_x_bio_cap60", "plant_only"):
        t_num = 0.0
        w_tot = 0.0
        for arr, single_code in ((L, 0), (R, 1)):
            det = (s == single_code) | (s == 2)
            if nm == "depth_only_cap60":
                g = np.minimum(arr[det], 60)
            elif nm == "depth_x_plant_cap60":
                g = pl[det] * 100 + np.minimum(arr[det], 60)
            elif nm == "depth_x_bio_cap60":
                g = (bio[det] + 2) * 100 + np.minimum(arr[det], 60)
            else:
                g = pl[det]
            n_g = np.bincount(g)
            k_g = np.bincount(g, weights=(s[det] == 2).astype(np.float64))
            ok = n_g > 1
            t_num += float(np.sum(k_g[ok] * (k_g[ok] - 1.0) / (n_g[ok] - 1.0)))
            w_tot += float(np.sum(n_g[ok]))
        t_est = t_num / max(w_tot, 1.0)
        q_c = t_est / q_hat
        row = _coupled_grid_row(q_c, q_hat)
        row["T_lower_bound"] = round(t_est, 6)
        jensen_bounds[nm] = row

    s_bins = [(1, 1), (2, 2), (3, 3), (4, 5), (6, 9), (10, 19), (20, 49), (50, 10**9)]
    obs_sb = np.array(
        [float(np.sum((L[s == 0] >= a) & (L[s == 0] <= b)) + np.sum((R[s == 1] >= a) & (R[s == 1] <= b))) for a, b in s_bins]
    )
    obs_cb = np.array(
        [0.5 * float(np.sum((L[s == 2] >= a) & (L[s == 2] <= b)) + np.sum((R[s == 2] >= a) & (R[s == 2] <= b))) for a, b in s_bins]
    )
    nb_fit = _fit_overdispersed_nb_mixture(obs_sb, obs_cb, s_bins)

    q_c_singularity = 0.5 * (1.0 + q_hat)
    tot_reads = L + R
    return {
        "strict_blindness_note": (
            "Derived exclusively from flags_bitmask, elig_bitmask, border_stratum, "
            "left_reads, right_reads, plant_idx, and bio_idx_or_neg1. "
            "center_0based and tile positions were NEVER opened."
        ),
        "strata_npz_sha256": tg.sha256_file(strata_npz_path),
        "counts": {
            "left_only": n_L,
            "right_only": n_R,
            "concordant": n_C,
            "total": n_L + n_R + n_C,
            "ratio_L_over_C": round(float(n_L) / float(n_C), 5),
            "ratio_R_over_C": round(float(n_R) / float(n_C), 5),
            "q_hat": round(q_hat, 6),
            "concordant_frac_ge4_reads": round(float(np.mean(tot_reads[s == 2] >= 4)), 5),
            "concordant_corr_log1p_L_R": round(
                float(np.corrcoef(np.log1p(L[s == 2]), np.log1p(R[s == 2]))[0, 1]), 5
            ),
        },
        "conditional_concordance_by_read_depth": cond_table,
        "jensen_lower_bounds": jensen_bounds,
        "parametric_nb_mixture_fit": nb_fit,
        "identifiability_singularity_qC": round(q_c_singularity, 5),
        "committed_ruling_a_grid": [_coupled_grid_row(qc, q_hat) for qc in COMMITTED_QC_GRID],
        "upper_sensitivity_non_gating_points": [_coupled_grid_row(qc, q_hat) for qc in UPPER_SENSITIVITY_QC_POINTS],
    }


# ---------------------------------------------------------------------------
# 2. Fast Exact Ruling-A Border-Gate Simulation Across Required Scenarios
# ---------------------------------------------------------------------------
def _two_class_mixture_for_qC(q_hat: float, q_c: float, q1: float) -> tuple[np.ndarray, np.ndarray]:
    """Exact 2-class recovery mixture matching empirical `q_hat` and target `qC`."""
    if abs(q_c - q_hat) < 1e-9:
        return np.array([q_hat], dtype=np.float64), np.array([1.0], dtype=np.float64)
    t_val = q_hat * q_c
    q2 = (t_val - q_hat * q1) / (q_hat - q1)
    _require(q_hat < q2 < 1.0, f"Invalid 2-class mixture: q1={q1}, q_hat={q_hat}, qC={q_c} -> q2={q2}", ValueError)
    a = (q_hat - q1) / (q2 - q1)
    w = np.array([(1.0 - a) / q1, a / q2], dtype=np.float64)
    w /= np.sum(w)
    return np.array([q1, q2], dtype=np.float64), w


def _build_synthetic_tile_universe(
    *,
    n_blocks: int = 120,
    tiles_per_block: int = 2,
    cands_per_tile: int = 90,
    seed: int = 20261242,
) -> dict[str, Any]:
    """Build deterministic 100% synthetic W22-like 20-col tile universe for fast exact simulation."""
    rng = np.random.default_rng(seed)
    n_tiles = n_blocks * tiles_per_block
    bases = rng.integers(0, 4, size=(n_tiles, pipe.SEG_LEN), dtype=np.uint8)
    soft = (rng.random(size=(n_tiles, pipe.SEG_LEN)) < 0.15).astype(np.uint8)
    seq_pk = bases | (soft << np.uint8(3))

    e4 = np.zeros((n_tiles, pipe.TILE_BP), dtype=bool)
    for t in range(n_tiles):
        e4[t, rng.choice(pipe.TILE_BP, size=cands_per_tile, replace=False)] = True
    imm31 = rng.random(size=(n_tiles, pipe.TILE_BP)) < 0.85

    raw_pwm = rng.normal(0.0, 0.35, size=(31, 4))
    raw_pwm[:5, :] *= 0.10
    raw_pwm[26:, :] *= 0.10
    raw_pwm[5:8, :] *= 0.40
    raw_pwm[23:26, :] *= 0.40
    pwm = 0.5 * (raw_pwm + raw_pwm[::-1, ::-1])

    grid, proj_info = pipe.build_order4_projectors(mask_radii=(10,))
    f0 = int(grid.f0_index)
    blk_idx = np.repeat(np.arange(n_blocks, dtype=np.int64), tiles_per_block)
    packed_src = pipe.PackedTileSource(
        seq_pk, e4, pwm, blk_idx, proj_info, tile_imm31_mask=imm31, nuisance_dim=20
    )

    x_list: list[np.ndarray] = []
    z_list: list[np.ndarray] = []
    sz_list: list[int] = []
    for ch in packed_src.iter_chunks(chunk_tiles=60, mask_radius=10):
        x_list.append(ch.X_chunk)
        z_list.append(ch.Z_chunk)
        sz_list.extend(ch.tile_sizes.tolist())
    X = np.vstack(x_list)
    Z = np.vstack(z_list)
    src = pipe.StackedTileSource(X, sz_list, blk_idx, Z_by_mask={10: Z})

    sz_a = np.asarray(sz_list, dtype=np.int64)
    ti = np.repeat(np.arange(sz_a.size, dtype=np.int64), sz_a)
    lc = np.concatenate([np.arange(int(k), dtype=np.int64) for k in sz_a])
    off = src.tile_offsets[:-1]

    z_f0 = Z[:, f0]
    zc = z_f0 - (np.add.reduceat(z_f0, off) / sz_a)[ti]
    sd = math.sqrt(float(zc @ zc) / float(np.sum(sz_a - 1)))
    zs = zc / sd

    # Realistic 20-col nuisance baseline
    theta_nuis = np.zeros(20, dtype=np.float64)
    theta_nuis[:8] = 0.65
    theta_nuis[8:11] = 0.30
    theta_nuis[11] = 0.35
    theta_nuis[15] = -0.60
    theta_nuis[16] = 0.35
    theta_nuis[18] = 0.15
    theta_nuis[19] = -0.10
    base = X @ theta_nuis
    mx0 = np.maximum.reduceat(base, off)[ti]
    ex0 = np.exp(base - mx0)
    p0 = ex0 / np.add.reduceat(ex0, off)[ti] / float(sz_a.size)

    return {
        "src": src,
        "n_blocks": n_blocks,
        "f0": f0,
        "sd": sd,
        "zs": zs,
        "base": base,
        "p0": p0,
        "ti": ti,
        "lc": lc,
        "off": off,
        "sz_a": sz_a,
    }


def _build_scenario_specs(q_hat_emp: float) -> list[dict[str, Any]]:
    """Build complete Ruling-A scenario suite covering pure artefacts, mixtures, and true OR=1.05."""
    q_eq, w_eq = _two_class_mixture_for_qC(q_hat_emp, q_hat_emp, q_hat_emp)
    q_37, w_37 = _two_class_mixture_for_qC(q_hat_emp, 0.37, 0.10)
    q_50, w_50 = _two_class_mixture_for_qC(q_hat_emp, 0.50, 0.08)
    q_55, w_55 = _two_class_mixture_for_qC(q_hat_emp, 0.55, 0.06)

    # True q_true so adding f_noise false single-border calls yields observed L/C = 2.94 (q_hat = 0.2538)
    ratio_emp = (1.0 - q_hat_emp) / q_hat_emp
    q_true_25 = 1.0 / (1.0 + ratio_emp * 0.75)  # 0.3120
    q_true_30 = 1.0 / (1.0 + ratio_emp * 0.70)  # 0.3270

    def _sc(
        name: str, group: str, or_true: float, g: float, qs: Sequence[float], ws: Sequence[float],
        q_c: float, f_noise: float = 0.0,
    ) -> dict[str, Any]:
        return {
            "name": name, "group": group, "or_true": or_true, "g_L": g, "g_R": g,
            "qs": [float(x) for x in qs], "ws": [float(x) for x in ws],
            "qC_true": round(float(q_c), 4), "false_sb_frac": float(f_noise),
        }

    return [
        # 1. Pure artefacts (true OR = 1.00, symmetric tilt g producing concordant OR ~ 1.055)
        _sc("pure_artefact_equal_q", "pure_artefact", 1.00, 0.036, q_eq, w_eq, q_hat_emp),
        _sc("pure_artefact_uneven_qC_0p37", "pure_artefact", 1.00, 0.045, q_37, w_37, 0.37),
        _sc("pure_artefact_uneven_qC_0p50", "pure_artefact", 1.00, 0.055, q_50, w_50, 0.50),
        _sc("pure_artefact_uneven_qC_0p55", "pure_artefact", 1.00, 0.060, q_55, w_55, 0.55),
        # 2. Mixtures (all 5 required by Ruling A + uneven-recovery 1.02+0.030 stress)
        _sc("mixture_1p01_plus_0p020", "mixture", 1.01, 0.020, q_eq, w_eq, q_hat_emp),
        _sc("mixture_1p02_plus_0p015", "mixture", 1.02, 0.015, q_eq, w_eq, q_hat_emp),
        _sc("mixture_1p02_plus_0p030", "mixture", 1.02, 0.030, q_eq, w_eq, q_hat_emp),
        _sc("mixture_1p02_plus_0p030_uneven_qC_0p50", "mixture", 1.02, 0.030, q_50, w_50, 0.50),
        _sc("mixture_1p03_plus_0p0135", "mixture", 1.03, 0.0135, q_eq, w_eq, q_hat_emp),
        _sc("mixture_1p04_plus_0p010", "mixture", 1.04, 0.010, q_eq, w_eq, q_hat_emp),
        # 3. True OR = 1.05 with 0%, 25%, and 30% false single-border calls
        _sc("true_1p05_false_0pct_equal_q", "true_1p05", 1.05, 0.0, q_eq, w_eq, q_hat_emp, 0.0),
        _sc("true_1p05_false_0pct_uneven_qC_0p50", "true_1p05", 1.05, 0.0, q_50, w_50, 0.50, 0.0),
        _sc("true_1p05_false_0pct_uneven_qC_0p55", "true_1p05", 1.05, 0.0, q_55, w_55, 0.55, 0.0),
        _sc("true_1p05_false_25pct_matched_obs_ratio", "true_1p05", 1.05, 0.0, [q_true_25], [1.0], q_true_25, 0.25),
        _sc("true_1p05_false_25pct_order3_q0p325", "true_1p05", 1.05, 0.0, [0.325], [1.0], 0.325, 0.25),
        _sc("true_1p05_false_30pct_matched_obs_ratio", "true_1p05", 1.05, 0.0, [q_true_30], [1.0], q_true_30, 0.30),
    ]


def _run_one_scenario(args_tuple: tuple[dict[str, Any], int, int]) -> dict[str, Any]:
    spec, n_reps, seed_base = args_tuple
    ctx = _SIM_CTX
    src = ctx["src"]
    n_blocks = int(ctx["n_blocks"])
    f0 = int(ctx["f0"])
    sd = float(ctx["sd"])
    zs = ctx["zs"]
    base = ctx["base"]
    p0 = ctx["p0"]
    ti = ctx["ti"]
    lc = ctx["lc"]
    off = ctx["off"]
    sz_a = ctx["sz_a"]

    or_true = float(spec["or_true"])
    g_L = float(spec["g_L"])
    g_R = float(spec["g_R"])
    qs = np.asarray(spec["qs"], dtype=np.float64)
    ws = np.asarray(spec["ws"], dtype=np.float64)
    f_noise = float(spec["false_sb_frac"])

    b_val = math.log(or_true)
    eta = base + b_val * zs
    mx = np.maximum.reduceat(eta, off)[ti]
    ex = np.exp(eta - mx)
    p_ins = ex / np.add.reduceat(ex, off)[ti] / float(sz_a.size)

    p_C = np.zeros_like(zs)
    p_L = np.zeros_like(zs)
    p_R = np.zeros_like(zs)
    for qk, wk in zip(qs.tolist(), ws.tolist()):
        lo_k = float(logit(qk))
        qLk = expit(lo_k + g_L * zs)
        qRk = expit(lo_k + g_R * zs)
        p_C += wk * qLk * qRk
        p_L += wk * qLk * (1.0 - qRk)
        p_R += wk * qRk * (1.0 - qLk)

    n_tot = REAL_N_CONCORDANT_TARGET / float(np.dot(p_ins, p_C))
    lam_C = n_tot * p_ins * p_C
    lam_L_true = n_tot * p_ins * p_L
    lam_R_true = n_tot * p_ins * p_R
    if f_noise > 0.0:
        add_L = (f_noise / (1.0 - f_noise)) * float(np.sum(lam_L_true))
        add_R = (f_noise / (1.0 - f_noise)) * float(np.sum(lam_R_true))
        lam_L = lam_L_true + add_L * p0
        lam_R = lam_R_true + add_R * p0
    else:
        lam_L = lam_L_true
        lam_R = lam_R_true

    status_counts: Counter[str] = Counter()
    old_status_counts: Counter[str] = Counter()
    overall_counts: Counter[str] = Counter()
    old_overall_counts: Counter[str] = Counter()

    or_C_vals: list[float] = []
    or_L_vals: list[float] = []
    or_R_vals: list[float] = []
    or_corr_vals: list[float] = []
    q_hat_vals: list[float] = []
    share_eq_vals: list[float] = []
    share_max_un_vals: list[float] = []
    ratio_LC_vals: list[float] = []

    # Also track upper-sensitivity (0.58, 0.60) pass counts (non-gating)
    sens_pass_counts = {str(qc): 0 for qc in UPPER_SENSITIVITY_QC_POINTS}

    t0 = time.monotonic()
    for rep in range(n_reps):
        rng = np.random.default_rng(seed_base + rep)
        c_cnt = rng.poisson(lam_C)
        l_cnt = rng.poisson(lam_L)
        r_cnt = rng.poisson(lam_R)

        ev_L = pipe.SparseDrawEvents(ti[l_cnt > 0], lc[l_cnt > 0], l_cnt[l_cnt > 0].astype(np.float64))
        ev_R = pipe.SparseDrawEvents(ti[r_cnt > 0], lc[r_cnt > 0], r_cnt[r_cnt > 0].astype(np.float64))
        ev_C = pipe.SparseDrawEvents(ti[c_cnt > 0], lc[c_cnt > 0], c_cnt[c_cnt > 0].astype(np.float64))

        res = pipe.evaluate_border_recovery_gate(
            src,
            ev_L,
            ev_R,
            ev_C,
            n_blocks=n_blocks,
            sd_within_f0=sd,
            mask_radius=10,
            f0_idx=f0,
            uneven_qc_grid=COMMITTED_QC_GRID,
            chunk_tiles=120,
        )
        st = str(res["border_status"])
        status_counts[st] += 1

        if st == "PASS_BORDER":
            overall_counts["PASS"] += 1
        elif st == "FAIL_BORDER_ARTEFACT":
            overall_counts["FAIL"] += 1
        elif st in ("AMBIGUOUS_BORDER_NOISE", "AMBIGUOUS_BORDER_UNEVEN_RECOVERY"):
            overall_counts["AMBIGUOUS"] += 1
        else:
            overall_counts["NUMERICAL_FAILURE"] += 1

        # Pre-Ruling-A status (equal recovery only) for direct before/after comparison
        old_st = "PASS_BORDER" if st == "AMBIGUOUS_BORDER_UNEVEN_RECOVERY" else st
        old_status_counts[old_st] += 1
        if old_st == "PASS_BORDER":
            old_overall_counts["PASS"] += 1
        elif old_st == "FAIL_BORDER_ARTEFACT":
            old_overall_counts["FAIL"] += 1
        elif old_st == "AMBIGUOUS_BORDER_NOISE":
            old_overall_counts["AMBIGUOUS"] += 1
        else:
            old_overall_counts["NUMERICAL_FAILURE"] += 1

        if st == "PASS_BORDER":
            for qc_s in UPPER_SENSITIVITY_QC_POINTS:
                s_info = pipe.evaluate_border_uneven_recovery_grid(
                    beta_single_avg=float(res["beta_single_avg"]),
                    beta_C=float(res["beta_concordant"]),
                    q_hat=float(res["q_hat"]),
                    sd_within_f0=sd,
                    qc_grid=(qc_s,),
                )
                if s_info["uneven_recovery_all_below_limit"]:
                    sens_pass_counts[str(qc_s)] += 1

        or_C_vals.append(float(res["or_concordant"]))
        or_L_vals.append(float(res["or_left_only"]))
        or_R_vals.append(float(res["or_right_only"]))
        or_corr_vals.append(float(res["or_corrected"]))
        q_hat_vals.append(float(res["q_hat"]))
        share_eq_vals.append(float(res["artefact_share_corr"]))
        share_max_un_vals.append(float(res["max_artefact_share_uneven"]))
        n_ev = res["n_events_by_stratum"]
        ratio_LC_vals.append(float(n_ev["left_only"]) / max(float(n_ev["concordant"]), 1.0))

    elapsed = round(time.monotonic() - t0, 2)

    def _frac(cnt_map: Counter[str], key: str) -> float:
        return round(float(cnt_map.get(key, 0)) / float(n_reps), 5)

    def _pack_counts(cnt_map: Counter[str]) -> dict[str, int]:
        return {k: int(cnt_map.get(k, 0)) for k in ("PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE")}

    def _pack_fracs(cnt_map: Counter[str]) -> dict[str, float]:
        return {k: _frac(cnt_map, k) for k in ("PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE")}

    return {
        "name": spec["name"],
        "group": spec["group"],
        "or_true": or_true,
        "g_L": g_L,
        "g_R": g_R,
        "qC_true": spec["qC_true"],
        "false_sb_frac": f_noise,
        "n_reps": int(n_reps),
        "elapsed_sec": elapsed,
        "ruling_a_counts": _pack_counts(overall_counts),
        "ruling_a_fractions": _pack_fracs(overall_counts),
        "ruling_a_detailed_statuses": dict(sorted(status_counts.items())),
        "pre_ruling_a_equal_q_fractions": _pack_fracs(old_overall_counts),
        "upper_sensitivity_pass_fractions": {k: round(float(v) / float(n_reps), 5) for k, v in sens_pass_counts.items()},
        "means": {
            "q_hat_obs": round(float(np.mean(q_hat_vals)), 5),
            "ratio_L_over_C_obs": round(float(np.mean(ratio_LC_vals)), 4),
            "or_concordant": round(float(np.mean(or_C_vals)), 5),
            "or_left_only": round(float(np.mean(or_L_vals)), 5),
            "or_right_only": round(float(np.mean(or_R_vals)), 5),
            "or_corrected_equal_q": round(float(np.mean(or_corr_vals)), 5),
            "artefact_share_equal_q": round(float(np.mean(share_eq_vals)), 4),
            "max_artefact_share_uneven_grid": round(float(np.mean(share_max_un_vals)), 4),
        },
    }


def run_simulation(
    *,
    strata_npz_path: Path = DEFAULT_STRATA_NPZ,
    out_json_path: Path = DEFAULT_OUT_JSON,
    n_reps: int = 100,
    n_workers: int = 4,
    seed: int = 20261242,
) -> dict[str, Any]:
    """Run blind empirical recovery range derivation + Ruling-A simulation sweep."""
    t_start = time.monotonic()
    emp = compute_empirical_recovery_bounds_blind(strata_npz_path)
    q_hat_emp = float(emp["counts"]["q_hat"])

    global _SIM_CTX
    _SIM_CTX = _build_synthetic_tile_universe(n_blocks=120, tiles_per_block=2, cands_per_tile=90, seed=seed)
    scenarios = _build_scenario_specs(q_hat_emp)
    jobs = [(spec, int(n_reps), seed + 10_000 * (i + 1)) for i, spec in enumerate(scenarios)]

    eff_workers = max(1, min(int(n_workers), len(jobs)))
    if eff_workers == 1:
        rows = [_run_one_scenario(j) for j in jobs]
    else:
        with mp.get_context("fork").Pool(eff_workers) as pool:
            rows = pool.map(_run_one_scenario, jobs)

    row_by_name = {r["name"]: r for r in rows}
    ordered_rows = [row_by_name[s["name"]] for s in scenarios]
    true_0pct_rows = [r for r in ordered_rows if r["group"] == "true_1p05" and float(r["false_sb_frac"]) == 0.0]
    min_true_0pct_pass = min(float(r["ruling_a_fractions"]["PASS"]) for r in true_0pct_rows)

    payload: dict[str, Any] = {
        "schema_version": "tol_exp_a_border_range_sim_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "git_commit_sha": _git_head_sha(),
        "script_sha256": tg.sha256_file(Path(__file__).resolve()),
        "pipeline_sha256": tg.sha256_file(Path(pipe.__file__).resolve()),
        "real_10_3bp_phase_outcomes_computed": False,
        "strict_blindness_verified": True,
        "committed_qc_grid": list(COMMITTED_QC_GRID),
        "upper_sensitivity_qc_points": list(UPPER_SENSITIVITY_QC_POINTS),
        "simulation_config": {
            "n_reps_per_scenario": int(n_reps),
            "n_blocks": 120,
            "tiles_per_block": 2,
            "cands_per_tile": 90,
            "n_concordant_target": REAL_N_CONCORDANT_TARGET,
            "seed": int(seed),
            "n_workers": eff_workers,
            "elapsed_total_sec": round(time.monotonic() - t_start, 2),
        },
        "empirical_read_count_recovery_bounds": emp,
        "ruling_a_ojr_flag_check": {
            "true_or_1p05_0pct_false_calls_pass_fractions": {r["name"]: r["ruling_a_fractions"]["PASS"] for r in true_0pct_rows},
            "min_true_1p05_0pct_pass_fraction": round(min_true_0pct_pass, 5),
            "below_80pct_requires_ojr_escalation": bool(min_true_0pct_pass < 0.80),
        },
        "scenarios": ordered_rows,
    }

    out_json_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_json_path.with_suffix(".json.tmp")
    tmp_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_path, out_json_path)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Pass 41 Ruling A (Steer 194) blind border-range simulation.")
    parser.add_argument("--strata-npz", type=Path, default=DEFAULT_STRATA_NPZ)
    parser.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    parser.add_argument("--n-reps", type=int, default=100)
    parser.add_argument("--n-workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20261242)
    args = parser.parse_args(list(argv) if argv is not None else None)
    payload = run_simulation(
        strata_npz_path=args.strata_npz, out_json_path=args.out_json,
        n_reps=args.n_reps, n_workers=args.n_workers, seed=args.seed,
    )
    flag = payload["ruling_a_ojr_flag_check"]
    print(f"Wrote {args.out_json} in {payload['simulation_config']['elapsed_total_sec']}s | below_80pct={flag['below_80pct_requires_ojr_escalation']}")
    for row in payload["scenarios"]:
        f_ra, f_old, m = row["ruling_a_fractions"], row["pre_ruling_a_equal_q_fractions"], row["means"]
        print(
            f"  {row['name']:42s} | RulingA P/F/A={f_ra['PASS']:.3f}/{f_ra['FAIL']:.3f}/{f_ra['AMBIGUOUS']:.3f} "
            f"(old P={f_old['PASS']:.3f}) | OR_C={m['or_concordant']:.4f} OR_corr={m['or_corrected_equal_q']:.4f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
