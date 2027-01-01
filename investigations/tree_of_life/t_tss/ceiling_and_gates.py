"""Blinded Stage-1A ceiling evaluator, two-way clustering, real-genome nulls, and gates.

Implements:
- ``evaluate_stage1a_ceiling``: blinded physical-only (zero sequence/pos_lab features!)
  resolution ceiling & deterministic ``TIER_1A / TIER_1B / TIER_2 / TIER_3_AGGREGATE_ONLY /
  TIER_4_STOP_AT_CEILING`` routing per ``MEASUREMENT_AND_POWER_PLAN.md`` §2.
- ``two_way_cluster_se``: Cameron-Gelbach-Miller two-way ``orthogroup x branch`` variance
  with PSD clipping, finite-cluster ``t_{G_min - 1}`` inference, and Kish ``N_eff``.
- ``run_block_signflip_and_swap_nulls``: 100-kb / syntenic-block Rademacher sign flips
  and B4 matched-donor GC/breadth-stratified promoter swaps.
- ``check_dev_pseudosplit_coupling``: B1/W1 nested 75/25 DEV pseudo-split coupling gate
  (``|rho_cross| <= 0.05``).
- ``holm_bonferroni_gate`` & ``check_practical_effect_floors``.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

from collections import defaultdict
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy import stats

PERIOD_ROT_BP = 10.3


def _spearman_brown(r_half: float) -> float:
    if not np.isfinite(r_half) or r_half <= 0.0:
        return 0.0
    return float(min(1.0, (2.0 * r_half) / (1.0 + r_half)))


def _depth_quantiles(depths: np.ndarray) -> dict[str, float]:
    if depths.size == 0:
        return {"q10": 0.0, "q25": 0.0, "q50": 0.0, "q75": 0.0, "q90": 0.0, "mean": 0.0}
    qs = np.quantile(depths, [0.10, 0.25, 0.50, 0.75, 0.90])
    return {
        "q10": float(qs[0]),
        "q25": float(qs[1]),
        "q50": float(qs[2]),
        "q75": float(qs[3]),
        "q90": float(qs[4]),
        "mean": float(np.mean(depths)),
    }


def _half_metrics_on_window(
    offsets_w: np.ndarray,
    h1_w: np.ndarray,
    h2_w: np.ndarray,
    *,
    min_half_reads: float,
    sigma_tss_bp: float,
    tau_coarse_bp: float,
    tau_fine_bp: float,
) -> dict[str, float]:
    m1 = np.sum(h1_w, axis=1)
    m2 = np.sum(h2_w, axis=1)
    valid = (m1 >= min_half_reads) & (m2 >= min_half_reads)
    n_valid = int(np.sum(valid))
    if n_valid < 5:
        return {
            "n_valid": float(n_valid),
            "r_half_mean": 0.0,
            "r_full_mean": 0.0,
            "r_half_phasor": 0.0,
            "r_full_phasor": 0.0,
            "sigma_meas_bp": float("inf"),
            "sigma_diff_bp": float("inf"),
            "a_dw_emp": 0.0,
            "a_dw_diff": 0.0,
            "r_delta_tr": 0.0,
            "r_delta_fine": 0.0,
        }

    p1 = h1_w[valid] / m1[valid, None]
    p2 = h2_w[valid] / m2[valid, None]
    y1 = p1 @ offsets_w
    y2 = p2 @ offsets_w

    sd1 = float(np.std(y1, ddof=1))
    sd2 = float(np.std(y2, ddof=1))
    if sd1 > 0.0 and sd2 > 0.0:
        r_half_mean = float(np.corrcoef(y1, y2)[0, 1])
    else:
        r_half_mean = 0.0
    r_full_mean = _spearman_brown(r_half_mean)

    # Empirical localization error and empirical characteristic function (never Gaussian plug-in!)
    half_delta = 0.5 * (y1 - y2)
    var_full_map = float(np.var(half_delta, ddof=1))
    sigma_meas = float(np.sqrt(max(0.0, var_full_map + sigma_tss_bp * sigma_tss_bp)))
    sigma_diff = float(np.sqrt(2.0) * sigma_meas)
    a_dw_emp = float(np.abs(np.mean(np.exp(2j * np.pi * half_delta / PERIOD_ROT_BP))))
    tss_dw = float(np.exp(-2.0 * (np.pi * sigma_tss_bp / PERIOD_ROT_BP) ** 2))
    a_dw_single = a_dw_emp * tss_dw
    a_dw_diff = float(a_dw_single * a_dw_single)

    # 10.3 bp circular phasor split-half correlation
    basis = np.exp(2j * np.pi * offsets_w / PERIOD_ROT_BP)
    u1 = p1 @ basis
    u2 = p2 @ basis
    u1c = u1 - np.mean(u1)
    u2c = u2 - np.mean(u2)
    denom = float(np.sqrt(np.sum(np.abs(u1c) ** 2) * np.sum(np.abs(u2c) ** 2)))
    r_half_phasor = float(np.real(np.sum(u1c * np.conj(u2c))) / denom) if denom > 0.0 else 0.0
    r_full_phasor = _spearman_brown(r_half_phasor)

    r_delta_tr = float((tau_coarse_bp ** 2) / (tau_coarse_bp ** 2 + sigma_diff ** 2))
    r_delta_fine = float((tau_fine_bp ** 2) / (tau_fine_bp ** 2 + sigma_diff ** 2))

    return {
        "n_valid": float(n_valid),
        "r_half_mean": r_half_mean,
        "r_full_mean": r_full_mean,
        "r_half_phasor": r_half_phasor,
        "r_full_phasor": r_full_phasor,
        "sigma_meas_bp": sigma_meas,
        "sigma_diff_bp": sigma_diff,
        "a_dw_emp": a_dw_emp,
        "a_dw_diff": a_dw_diff,
        "r_delta_tr": r_delta_tr,
        "r_delta_fine": r_delta_fine,
    }


def evaluate_stage1a_ceiling(
    offsets_bp: np.ndarray,
    counts_mono_half1: np.ndarray,
    counts_mono_half2: np.ndarray,
    *,
    counts_core_half1: np.ndarray | None = None,
    counts_core_half2: np.ndarray | None = None,
    tss_rep_shifts_bp: np.ndarray | None = None,
    naked_dna_bias_fraction: float | None = None,
    is_chemical_or_benzonase: bool = False,
    assay_tier_cap: str | None = None,
    sigma_sys_diff_bp: float = 0.0,
    window_bp: tuple[float, float] = (20.0, 160.0),
    min_half_reads: float = 5.0,
    tau_coarse_bp: float = 12.0,
    tau_fine_bp: float = 2.5,
) -> dict[str, Any]:
    """Blinded Stage-1A physical ceiling evaluator (zero sequence or pos_lab inputs!).

    Deterministically assigns ``TIER_1A``, ``TIER_1B``, ``TIER_2``,
    ``TIER_3_AGGREGATE_ONLY``, or ``TIER_4_STOP_AT_CEILING`` using the exact thresholds
    of ``MEASUREMENT_AND_POWER_PLAN.md`` §2.3.
    """
    offs = np.asarray(offsets_bp, dtype=np.float64)
    w_mask = (offs >= window_bp[0]) & (offs <= window_bp[1])
    if not np.any(w_mask):
        raise ValueError(f"No offset coordinates fall inside window_bp={window_bp}.")
    offs_w = offs[w_mask]

    m1 = np.asarray(counts_mono_half1, dtype=np.float64)
    m2 = np.asarray(counts_mono_half2, dtype=np.float64)
    if m1.shape != m2.shape or m1.ndim != 2 or m1.shape[1] != offs.size:
        raise ValueError("counts_mono_half1/half2 must have shape (N, len(offsets_bp)).")

    if tss_rep_shifts_bp is not None and np.asarray(tss_rep_shifts_bp).size >= 2:
        tss_arr = np.asarray(tss_rep_shifts_bp, dtype=np.float64)
        sigma_tss = float(np.std(tss_arr, ddof=1) / np.sqrt(2.0))
    else:
        sigma_tss = 0.0

    m1_w = m1[:, w_mask]
    m2_w = m2[:, w_mask]
    mono_depths = np.sum(m1_w + m2_w, axis=1)
    mono_stats = _half_metrics_on_window(
        offs_w,
        m1_w,
        m2_w,
        min_half_reads=min_half_reads,
        sigma_tss_bp=sigma_tss,
        tau_coarse_bp=tau_coarse_bp,
        tau_fine_bp=tau_fine_bp,
    )
    mono_q = _depth_quantiles(mono_depths)

    core_stats: dict[str, float] | None = None
    core_q: dict[str, float] | None = None
    if counts_core_half1 is not None and counts_core_half2 is not None:
        c1 = np.asarray(counts_core_half1, dtype=np.float64)
        c2 = np.asarray(counts_core_half2, dtype=np.float64)
        if c1.shape != c2.shape or c1.ndim != 2 or c1.shape[1] != offs.size:
            raise ValueError("counts_core_half1/half2 must have shape (N, len(offsets_bp)).")
        c1_w = c1[:, w_mask]
        c2_w = c2[:, w_mask]
        core_depths = np.sum(c1_w + c2_w, axis=1)
        core_q = _depth_quantiles(core_depths)
        core_stats = _half_metrics_on_window(
            offs_w,
            c1_w,
            c2_w,
            min_half_reads=min_half_reads,
            sigma_tss_bp=sigma_tss,
            tau_coarse_bp=tau_coarse_bp,
            tau_fine_bp=tau_fine_bp,
        )

    fine_src = core_stats if core_stats is not None else mono_stats
    fine_pass = (
        fine_src["sigma_diff_bp"] <= 3.5
        and fine_src["a_dw_diff"] >= 0.10
        and fine_src["r_half_mean"] >= 0.60
        and fine_src["r_delta_fine"] >= 0.25
        and sigma_sys_diff_bp <= 4.0
    )
    bias_pass = (naked_dna_bias_fraction is not None) and (naked_dna_bias_fraction < 0.15)
    core_depth_pass = (core_q is not None) and (core_q["q50"] >= 50.0)
    tier2_pass = (
        mono_stats["r_half_mean"] >= 0.33
        and mono_stats["r_full_mean"] >= 0.495
        and mono_stats["r_delta_tr"] >= 0.40
        and mono_q["q50"] >= 25.0
        and sigma_sys_diff_bp <= 4.0
    )
    tier3_pass = (
        mono_stats["r_delta_tr"] >= 0.15
        and mono_stats["r_half_mean"] >= 0.15
        and sigma_sys_diff_bp <= 2.5
    )

    cap_upper = (assay_tier_cap or "").upper()
    if cap_upper == "TIER3_AGGREGATE_ONLY":
        assigned_tier = "TIER_3_AGGREGATE_ONLY" if tier3_pass else "TIER_4_STOP_AT_CEILING"
    elif is_chemical_or_benzonase and fine_pass:
        assigned_tier = "TIER_1A"
    elif (not is_chemical_or_benzonase) and fine_pass and core_depth_pass and bias_pass:
        assigned_tier = "TIER_1B"
    elif tier2_pass:
        assigned_tier = "TIER_2"
    elif tier3_pass:
        assigned_tier = "TIER_3_AGGREGATE_ONLY"
    else:
        assigned_tier = "TIER_4_STOP_AT_CEILING"

    if assigned_tier in ("TIER_1A", "TIER_1B"):
        eligible_regimes = ["REGIME_4A", "REGIME_4B"]
        regime_4a_status = "ADMISSIBLE"
    elif assigned_tier == "TIER_2":
        eligible_regimes = ["REGIME_4B"]
        regime_4a_status = "UNMEASURABLE"
    elif assigned_tier == "TIER_3_AGGREGATE_ONLY":
        eligible_regimes = ["TIER3_MATCHED_GROUP_AGGREGATE"]
        regime_4a_status = "UNMEASURABLE"
    else:
        eligible_regimes = []
        regime_4a_status = "UNMEASURABLE"

    return {
        "blinded_to_sequence": True,
        "assigned_tier": assigned_tier,
        "eligible_regimes": eligible_regimes,
        "regime_4a_status": regime_4a_status,
        "sigma_tss_bp": sigma_tss,
        "sigma_sys_diff_bp": float(sigma_sys_diff_bp),
        "naked_dna_bias_fraction": naked_dna_bias_fraction,
        "naked_dna_bias_pass": bias_pass,
        "mono_depth_quantiles": mono_q,
        "core_depth_quantiles": core_q,
        "mono_metrics": mono_stats,
        "core_metrics": core_stats,
    }


def _one_way_cluster_var(residuals: np.ndarray, labels: Sequence[Any]) -> tuple[float, int, float]:
    n = residuals.size
    sums: dict[Any, float] = defaultdict(float)
    sizes: dict[Any, int] = defaultdict(int)
    for r, lab in zip(residuals, labels):
        sums[lab] += float(r)
        sizes[lab] += 1
    g = len(sums)
    if g <= 1:
        return 0.0, g, float(n)
    ss = sum(v * v for v in sums.values())
    var_mean = (g / (g - 1.0)) * (ss / (n * n))
    kish = float((n * n) / sum(c * c for c in sizes.values()))
    return float(var_mean), g, kish


def two_way_cluster_se(
    values: Sequence[float] | np.ndarray,
    cluster_og: Sequence[Any],
    cluster_branch: Sequence[Any],
) -> dict[str, Any]:
    """Cameron-Gelbach-Miller two-way orthogroup x branch SE with PSD clip & finite-t."""
    x = np.asarray(values, dtype=np.float64)
    n = int(x.size)
    if n < 2:
        raise ValueError("two_way_cluster_se requires at least 2 observations.")
    if not np.all(np.isfinite(x)):
        raise ValueError("two_way_cluster_se requires finite values.")
    if len(cluster_og) != n or len(cluster_branch) != n:
        raise ValueError("cluster_og and cluster_branch must match values length.")

    mean_val = float(np.mean(x))
    resid = x - mean_val
    var_iid = float(np.var(x, ddof=1) / n)

    v_og, g_og, kish_og = _one_way_cluster_var(resid, cluster_og)
    v_br, g_br, kish_br = _one_way_cluster_var(resid, cluster_branch)
    inter_labels = [(og, br) for og, br in zip(cluster_og, cluster_branch)]
    v_int, g_int, _ = _one_way_cluster_var(resid, inter_labels)

    if g_br <= 1:
        var_raw = v_og
        g_min = g_og
    elif g_og <= 1:
        var_raw = v_br
        g_min = g_br
    else:
        var_raw = v_og + v_br - v_int
        g_min = min(g_og, g_br)

    var_floor = max(var_iid, 1e-18)
    psd_clipped = bool(var_raw < var_floor)
    var_2way = float(max(var_raw, var_floor))
    se = float(np.sqrt(var_2way))
    df = max(1, int(g_min) - 1)
    t_stat = float(mean_val / se) if se > 0.0 else 0.0
    p_one_sided = float(stats.t.sf(t_stat, df=df))
    p_two_sided = float(2.0 * stats.t.sf(abs(t_stat), df=df))
    t_crit = float(stats.t.ppf(0.975, df=df))
    sample_var = float(np.var(x, ddof=1))
    n_eff_var = float(sample_var / var_2way) if (var_2way > 0.0 and sample_var > 0.0) else float(n)

    return {
        "n": n,
        "mean": mean_val,
        "se_2way": se,
        "var_2way": var_2way,
        "var_cgm_raw": float(var_raw),
        "var_og": v_og,
        "var_branch": v_br,
        "var_intersection": v_int,
        "var_iid": var_iid,
        "psd_clipped": psd_clipped,
        "g_og": g_og,
        "g_branch": g_br,
        "g_intersection": g_int,
        "g_min": g_min,
        "df": df,
        "t_stat": t_stat,
        "p_one_sided": p_one_sided,
        "p_two_sided": p_two_sided,
        "ci95_low": mean_val - t_crit * se,
        "ci95_high": mean_val + t_crit * se,
        "kish_n_eff_og": kish_og,
        "kish_n_eff_branch": kish_br,
        "n_eff_variance": n_eff_var,
        "scope": "panel_restricted" if g_br < 20 else "generalizable",
    }


def _stratified_donor_permutation(
    rng: np.random.Generator,
    strata: np.ndarray,
) -> np.ndarray:
    n = strata.size
    perm = np.arange(n, dtype=np.int64)
    for st in np.unique(strata):
        idx = np.where(strata == st)[0]
        if idx.size <= 1:
            continue
        shuf = rng.permutation(idx)
        # Eliminate fixed points when stratum size >= 2 (derangement swap)
        for pos in range(idx.size):
            if shuf[pos] == idx[pos]:
                nxt = (pos + 1) % idx.size
                shuf[pos], shuf[nxt] = shuf[nxt], shuf[pos]
        perm[idx] = shuf
    return perm


def run_block_signflip_and_swap_nulls(
    paired_values: Sequence[float] | np.ndarray,
    block_ids: Sequence[Any],
    *,
    n_perm: int = 500,
    seed: int = 0,
    gc_covariate: Sequence[float] | np.ndarray | None = None,
    breadth_covariate: Sequence[float] | np.ndarray | None = None,
    swap_score_fn: Callable[[np.ndarray], float] | None = None,
    observed_swap_stat: float | None = None,
    n_gc_bins: int = 4,
    n_breadth_bins: int = 4,
) -> dict[str, Any]:
    """Run 100-kb/syntenic-block Rademacher sign flips and B4 matched-donor swaps."""
    vals = np.asarray(paired_values, dtype=np.float64)
    n = int(vals.size)
    if n < 2 or len(block_ids) != n:
        raise ValueError("paired_values and block_ids must have equal length >= 2.")
    if int(n_perm) < 1 or not np.all(np.isfinite(vals)):
        raise ValueError("run_block_signflip_and_swap_nulls requires n_perm >= 1 and finite paired_values.")
    rng = np.random.default_rng(seed)

    # 1. Block Rademacher sign-flip null
    block_sums_map: dict[Any, float] = defaultdict(float)
    for v, b in zip(vals, block_ids):
        block_sums_map[b] += float(v)
    b_sums = np.asarray(list(block_sums_map.values()), dtype=np.float64)
    obs_mean = float(np.mean(vals))
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, b_sums.size))
    null_means = (signs @ b_sums) / float(n)
    p_signflip_one_sided = float((1 + np.sum(null_means >= obs_mean)) / (n_perm + 1))
    p_signflip_two_sided = float((1 + np.sum(np.abs(null_means) >= abs(obs_mean))) / (n_perm + 1))

    result: dict[str, Any] = {
        "n_obs": n,
        "n_blocks": int(b_sums.size),
        "n_perm": int(n_perm),
        "observed_mean": obs_mean,
        "signflip_null_mean": float(np.mean(null_means)),
        "signflip_null_sd": float(np.std(null_means, ddof=1)),
        "signflip_p_one_sided": p_signflip_one_sided,
        "signflip_p_two_sided": p_signflip_two_sided,
    }

    # 2. B4 matched-donor GC x breadth stratified promoter swap null
    if swap_score_fn is not None:
        if gc_covariate is None or breadth_covariate is None:
            strata = np.zeros(n, dtype=np.int64)
        else:
            gc_arr = np.asarray(gc_covariate, dtype=np.float64)
            br_arr = np.asarray(breadth_covariate, dtype=np.float64)
            if gc_arr.size != n or br_arr.size != n:
                raise ValueError("Covariate arrays must match paired_values length.")
            gc_edges = np.quantile(gc_arr, np.linspace(0.0, 1.0, n_gc_bins + 1))[1:-1]
            br_edges = np.quantile(br_arr, np.linspace(0.0, 1.0, n_breadth_bins + 1))[1:-1]
            gc_bin = np.digitize(gc_arr, gc_edges)
            br_bin = np.digitize(br_arr, br_edges)
            strata = gc_bin * (n_breadth_bins + 1) + br_bin

        obs_stat = obs_mean if observed_swap_stat is None else float(observed_swap_stat)
        swap_stats = np.empty(n_perm, dtype=np.float64)
        for r in range(n_perm):
            perm_idx = _stratified_donor_permutation(rng, strata)
            swap_stats[r] = float(swap_score_fn(perm_idx))
        swap_mean = float(np.mean(swap_stats))
        p_swap = float((1 + np.sum(swap_stats >= obs_stat)) / (n_perm + 1))
        result.update(
            {
                "b4_swap_observed": obs_stat,
                "b4_swap_null_mean": swap_mean,
                "b4_swap_null_sd": float(np.std(swap_stats, ddof=1)),
                "b4_delta_real_minus_swap": obs_stat - swap_mean,
                "b4_swap_p_one_sided": p_swap,
                "b4_n_strata": int(np.unique(strata).size),
            }
        )

    return result


def check_dev_pseudosplit_coupling(
    block_series_matrix: np.ndarray,
    *,
    dev_fraction: float = 0.75,
    n_splits: int = 40,
    max_rho_cross: float = 0.05,
    seed: int = 0,
) -> dict[str, Any]:
    """B1/W1 nested 75/25 DEV pseudo-split verifying shared-library |rho_cross| <= 0.05.

    ``block_series_matrix`` has shape ``(R_replicates_or_nulls, B_blocks)`` containing
    block-level summary residuals across replicate/null draws sharing the same libraries.
    Each draw is split 75/25 across blocks to measure cross-split residual correlation.
    """
    mat = np.asarray(block_series_matrix, dtype=np.float64)
    if mat.ndim != 2 or mat.shape[0] < 10 or mat.shape[1] < 8:
        raise ValueError("block_series_matrix must have shape (R >= 10, B >= 8).")
    n_draws, n_blocks = mat.shape
    n_dev = max(2, min(n_blocks - 2, int(round(dev_fraction * n_blocks))))
    rng = np.random.default_rng(seed)

    rhos: list[float] = []
    cond_reject_counts = 0
    cond_selected_counts = 0
    for _ in range(n_splits):
        perm = rng.permutation(n_blocks)
        dev_idx = perm[:n_dev]
        val_idx = perm[n_dev:]
        dev_m = np.mean(mat[:, dev_idx], axis=1)
        val_m = np.mean(mat[:, val_idx], axis=1)
        dev_sd = np.std(mat[:, dev_idx], axis=1, ddof=1) / np.sqrt(n_dev)
        val_sd = np.std(mat[:, val_idx], axis=1, ddof=1) / np.sqrt(val_idx.size)
        z_dev = np.divide(dev_m, np.maximum(dev_sd, 1e-12))
        z_val = np.divide(val_m, np.maximum(val_sd, 1e-12))
        if np.std(z_dev) > 0.0 and np.std(z_val) > 0.0:
            rhos.append(float(np.corrcoef(z_dev, z_val)[0, 1]))
        sel = z_dev >= 1.96
        cond_selected_counts += int(np.sum(sel))
        cond_reject_counts += int(np.sum(sel & (z_val >= 1.96)))

    mean_rho = float(np.mean(rhos)) if rhos else 0.0
    max_abs_rho = float(np.max(np.abs(rhos))) if rhos else 0.0
    cond_type1 = (cond_reject_counts / cond_selected_counts) if cond_selected_counts > 0 else 0.0
    passed = abs(mean_rho) <= max_rho_cross
    return {
        "n_draws": n_draws,
        "n_blocks": n_blocks,
        "n_splits": int(n_splits),
        "dev_fraction": float(dev_fraction),
        "rho_cross_mean": mean_rho,
        "rho_cross_max_abs": max_abs_rho,
        "max_rho_cross_gate": float(max_rho_cross),
        "conditional_type1_given_zdev_196": float(cond_type1),
        "passed": passed,
    }


def holm_bonferroni_gate(
    p_values: Mapping[str, float | None] | Sequence[float | None],
    *,
    alpha_one_sided: float = 0.025,
) -> dict[str, Any]:
    """Exact Holm-Bonferroni step-down gate with ZERO alpha-recycling for skipped arms."""
    if isinstance(p_values, Mapping):
        items = list(p_values.items())
    else:
        items = [(f"arm_{i}", v) for i, v in enumerate(p_values)]
    m_fam = len(items)
    if m_fam == 0:
        raise ValueError("holm_bonferroni_gate requires at least one hypothesis.")

    # NaN / None skipped arms are treated as p = 1.0 (zero alpha-recycling!)
    norm_items: list[tuple[str, float, bool]] = []
    for name, pv in items:
        if pv is None or not np.isfinite(float(pv)):
            norm_items.append((name, 1.0, True))
        else:
            p_f = float(pv)
            if p_f < 0.0 or p_f > 1.0:
                raise ValueError(f"p-value for {name!r} out of [0, 1]: {p_f}")
            norm_items.append((name, p_f, False))

    order = sorted(range(m_fam), key=lambda i: norm_items[i][1])
    thresholds: dict[str, float] = {}
    adjusted_p: dict[str, float] = {}
    rejected: dict[str, bool] = {}

    running_max_adj = 0.0
    still_rejecting = True
    for rank, idx in enumerate(order):
        name, p_f, skipped = norm_items[idx]
        denom = m_fam - rank
        thresh = alpha_one_sided / denom
        adj = min(1.0, max(running_max_adj, p_f * denom))
        running_max_adj = adj
        thresholds[name] = float(thresh)
        adjusted_p[name] = float(adj)
        if still_rejecting and (not skipped) and (p_f <= thresh):
            rejected[name] = True
        else:
            still_rejecting = False
            rejected[name] = False

    return {
        "m_fam": m_fam,
        "alpha_one_sided": float(alpha_one_sided),
        "zero_alpha_recycling": True,
        "thresholds": thresholds,
        "adjusted_p_values": adjusted_p,
        "rejected": rejected,
        "n_rejected": int(sum(1 for v in rejected.values() if v)),
    }


def check_practical_effect_floors(
    *,
    objective: str,
    g_bar_nats: float | None = None,
    delta_g_evo_nats: float | None = None,
    r_obs: float | None = None,
    obj2_g_min: float = 0.005,
    obj4_delta_g_min: float = 0.003,
    obj4_r_obs_min: float = 0.08,
) -> dict[str, Any]:
    """Check pre-registered practical effect-size floors (Obj 2 & Obj 4)."""
    obj = objective.lower().strip()
    if obj in ("obj2", "objective2", "transfer"):
        if g_bar_nats is None:
            raise ValueError("g_bar_nats is required for Obj 2 floor check.")
        passed = bool(np.isfinite(g_bar_nats) and g_bar_nats >= obj2_g_min)
        return {
            "objective": "obj2",
            "g_bar_nats": float(g_bar_nats),
            "g_min_floor": float(obj2_g_min),
            "passed": passed,
        }
    if obj in ("obj4", "objective4", "evolutionary"):
        if delta_g_evo_nats is None or r_obs is None:
            raise ValueError("delta_g_evo_nats and r_obs are required for Obj 4 floor check.")
        pass_g = bool(np.isfinite(delta_g_evo_nats) and delta_g_evo_nats >= obj4_delta_g_min)
        pass_r = bool(np.isfinite(r_obs) and r_obs >= obj4_r_obs_min)
        return {
            "objective": "obj4",
            "delta_g_evo_nats": float(delta_g_evo_nats),
            "delta_g_min_floor": float(obj4_delta_g_min),
            "r_obs": float(r_obs),
            "r_obs_min_floor": float(obj4_r_obs_min),
            "passed_delta_g": pass_g,
            "passed_r_obs": pass_r,
            "passed": bool(pass_g and pass_r),
        }
    raise ValueError(f"Unsupported objective {objective!r}; expected 'obj2' or 'obj4'.")
