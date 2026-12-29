"""Read-only Audit Pass 41 Track A — Script 3:
1. Rerun `oofimb.py` (paired_oof_two_way_inference signed direction null) with FRESH seeds and across
   diverse imbalance shapes (Equal, 1/rank, 1/rank^2, 1/rank^3, 1-mega+23-tiny, 2-mega+22-tiny,
   3-mega+21-tiny, 6-large+14-singletons [G=20], plus shared genomic-block correlation sigma_b > 0).
   Check whether signed false gain (`direction == +1` and `direction == -1`) is <= 0.025 (two-sided <= 0.05).
2. Rerun `a7g.py` (end-to-end 5-fold CV fits -> BOTH `simultaneous_specificity_test` AND
   `paired_oof_two_way_inference` in `mode="population"`) with FRESH seeds across imbalance shapes!
3. Quantify the POWER COST of the Steer-182 plant sign-flip agreement gate in `paired_oof_two_way_inference`
   across equal and uneven plant shapes and varying plant-to-plant heterogeneity `tau`.
4. Test `run_leave_one_plant_out_stability` across edge cases:
   - 6 positive informative + 18 k==m empty plants
   - 6 negative informative + 18 k==0 empty plants (checks max_plant_delta_ll_per_event < 0, not 0!)
   - 1 informative plant + 19 empty plants
   - 0 informative plants (all empty -> NaN summaries, n_plants_eff = 0.0)
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
import math
import pathlib
import sys
import numpy as np

REPO = pathlib.Path("/home/oliver/code/weft-phase")
SCRATCH = pathlib.Path("/tmp/claude-1000/s/540458332330/scratchpad/audit41a")
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "rust" / "corduroy-py" / "python"))

from investigations.tree_of_life.choice_lab.clustered_cv import (
    paired_oof_two_way_inference,
    run_leave_one_plant_out_stability,
    simultaneous_specificity_test,
)
from investigations.tree_of_life.choice_lab.likelihood import build_choice_dataset


def _make_weights(shape_name: str, G: int) -> np.ndarray:
    if shape_name == "equal":
        w = np.ones(G, dtype=np.float64)
    elif shape_name == "1_over_rank":
        w = (np.arange(G) + 1.0) ** -1.0
    elif shape_name == "1_over_rank2":
        w = (np.arange(G) + 1.0) ** -2.0
    elif shape_name == "1_over_rank3":
        w = (np.arange(G) + 1.0) ** -3.0
    elif shape_name == "1_mega_rest_tiny":
        w = np.array([954.0] + [2.0] * (G - 1), dtype=np.float64)
    elif shape_name == "2_mega_rest_tiny":
        w = np.array([478.0, 478.0] + [2.0] * (G - 2), dtype=np.float64)
    elif shape_name == "3_mega_rest_tiny":
        w = np.array([319.0, 319.0, 319.0] + [2.0] * (G - 3), dtype=np.float64)
    elif shape_name == "6_large_14_singletons_G20":
        w = np.array([100.0] * 6 + [1.0] * (G - 6), dtype=np.float64)
    else:
        raise ValueError(shape_name)
    return w / np.sum(w)


def run_oof_direction_null_and_power() -> dict:
    # Fresh seed completely disjoint from Pass 40's seed=21 / test seed=2802
    rng = np.random.default_rng(20260411)
    null_rows = []
    shapes = [
        ("equal", 24, 0.0),
        ("1_over_rank", 24, 0.0),
        ("1_over_rank2", 24, 0.0),
        ("1_over_rank3", 24, 0.0),
        ("1_mega_rest_tiny", 24, 0.0),
        ("2_mega_rest_tiny", 24, 0.0),
        ("3_mega_rest_tiny", 24, 0.0),
        ("6_large_14_singletons_G20", 20, 0.0),
        ("1_over_rank2_plus_block_corr", 24, 0.5),
        ("1_mega_plus_block_corr", 24, 0.5),
    ]
    S, B, R = 1000, 200, 1000
    blocks = np.arange(S) % B
    k_ones = np.ones(S, dtype=np.float64)

    for label, G, sigma_blk in shapes:
        if label == "1_mega_plus_block_corr":
            base_shape = "1_mega_rest_tiny"
        else:
            base_shape = label.replace("_plus_block_corr", "")
        w = _make_weights(base_shape, G)
        fp_pos_new = 0
        fp_neg_new = 0
        fp_pos_cgm_old = 0
        fp_neg_cgm_old = 0
        fp_pos_pflip = 0
        blocked_cnt = 0
        kish_sum = 0.0
        warn_cnt = 0
        for r in range(R):
            if label == "6_large_14_singletons_G20":
                p = np.r_[np.repeat(np.arange(6), 100), np.arange(6, 20)]
                b_use = np.arange(p.size) % 150
                k_use = np.ones(p.size, dtype=np.float64)
            else:
                p = rng.choice(G, size=S, p=w)
                p[:G] = np.arange(G)
                b_use = blocks
                k_use = k_ones
            n_cur = p.size
            u_p = rng.normal(0.0, 0.5, size=G)
            u_b = rng.normal(0.0, sigma_blk, size=B) if sigma_blk > 0.0 else np.zeros(B)
            x = u_p[p] + u_b[b_use] + rng.normal(0.0, 1.0, size=n_cur)
            q = paired_oof_two_way_inference(
                x, k_use, p, b_use, mode="population", alpha=0.05, n_resamples=300, seed=900_000 + r
            )
            kish_sum += q.n_plants_eff
            if q.plant_imbalance_warning is not None:
                warn_cnt += 1
            if q.direction_blocked_by_plant_flip:
                blocked_cnt += 1
            if q.signed_region_2way.direction == 1.0:
                fp_pos_new += 1
            elif q.signed_region_2way.direction == -1.0:
                fp_neg_new += 1
            # Reconstruct pre-Steer-182 CGM-only direction from ci_1d / contains_zero
            if q.signed_region_2way.valid and (not q.signed_region_2way.contains_zero):
                if q.delta_ll_per_event > 0.0:
                    fp_pos_cgm_old += 1
                elif q.delta_ll_per_event < 0.0:
                    fp_neg_cgm_old += 1
            if q.delta_ll_per_event > 0.0 and q.plant_sign_flip.p_value <= 0.05:
                fp_pos_pflip += 1

        row = {
            "shape": label,
            "G": G,
            "sigma_block": sigma_blk,
            "R": R,
            "mean_kish_plants": round(kish_sum / R, 2),
            "imbalance_warn_frac": round(warn_cnt / R, 3),
            "false_pos_dir_new_HEAD": round(fp_pos_new / R, 4),
            "false_neg_dir_new_HEAD": round(fp_neg_new / R, 4),
            "false_any_dir_new_HEAD": round((fp_pos_new + fp_neg_new) / R, 4),
            "false_pos_dir_old_CGM_only": round(fp_pos_cgm_old / R, 4),
            "false_any_dir_old_CGM_only": round((fp_pos_cgm_old + fp_neg_cgm_old) / R, 4),
            "false_pos_plant_flip_only": round(fp_pos_pflip / R, 4),
            "blocked_by_plant_flip_frac": round(blocked_cnt / R, 4),
        }
        print("OOF_NULL", row, flush=True)
        null_rows.append(row)

    # Power comparison: HEAD (CGM & plant_flip) vs old (CGM only) across true mean effects & shapes
    power_rows = []
    R_pow = 500
    for shape in ("equal", "1_over_rank", "1_over_rank2", "2_mega_rest_tiny", "1_mega_rest_tiny"):
        w = _make_weights(shape, 24)
        for tau_p in (0.10, 0.30):
            for mu_true in (0.08, 0.15, 0.25):
                pow_new = 0
                pow_old_cgm = 0
                pow_pflip = 0
                kish_s = 0.0
                for r in range(R_pow):
                    p = rng.choice(24, size=S, p=w)
                    p[:24] = np.arange(24)
                    x = mu_true + rng.normal(0.0, tau_p, size=24)[p] + rng.normal(0.0, 1.0, size=S)
                    q = paired_oof_two_way_inference(
                        x, k_ones, p, blocks, mode="population", alpha=0.05, n_resamples=300, seed=1_500_000 + r
                    )
                    kish_s += q.n_plants_eff
                    if q.signed_region_2way.direction == 1.0:
                        pow_new += 1
                    if q.signed_region_2way.valid and (not q.signed_region_2way.contains_zero) and q.delta_ll_per_event > 0.0:
                        pow_old_cgm += 1
                    if q.delta_ll_per_event > 0.0 and q.plant_sign_flip.p_value <= 0.05:
                        pow_pflip += 1
                prow = {
                    "shape": shape,
                    "mean_kish": round(kish_s / R_pow, 2),
                    "tau_plant": tau_p,
                    "mu_true": mu_true,
                    "R": R_pow,
                    "power_pos_HEAD": round(pow_new / R_pow, 3),
                    "power_pos_old_CGM_only": round(pow_old_cgm / R_pow, 3),
                    "power_pos_plant_flip_only": round(pow_pflip / R_pow, 3),
                    "power_diff_HEAD_minus_CGM": round((pow_new - pow_old_cgm) / R_pow, 3),
                }
                print("OOF_POW", prow, flush=True)
                power_rows.append(prow)

    return {"oof_direction_null": null_rows, "oof_direction_power": power_rows}


def _ll_k1(b: float, Z: np.ndarray, o: np.ndarray) -> np.ndarray:
    e = b * Z
    M = e.max(1, keepdims=True)
    return e[np.arange(len(o)), o] - M[:, 0] - np.log(np.exp(e - M).sum(1))


def _fit_k1(Z: np.ndarray, o: np.ndarray) -> float:
    b = 0.0
    idx = np.arange(len(o))
    z_obs = Z[idx, o]
    for _ in range(4):
        e = b * Z
        e -= e.max(1, keepdims=True)
        p = np.exp(e)
        p /= p.sum(1, keepdims=True)
        mu = (p * Z).sum(1)
        var = (p * Z * Z).sum(1) - mu * mu
        b += float((z_obs - mu).sum() / max(1e-12, float(var.sum())))
    return b


def _a7g_worker(args: tuple[str, int, float, float, float, float, int, int]) -> dict:
    shape_name, G, ta, tc, ma, mc, S, R = args
    rng = np.random.default_rng(77_000_000 + abs(hash((shape_name, G, ta, tc, ma, mc))) % 10_000_000)
    w = _make_weights(shape_name, G)
    B = S // 5
    b = np.repeat(np.arange(B), 5)
    fd = (b * 5) // B
    m = 15
    k_ones = np.ones(S, dtype=np.float64)

    n_spec = 0
    n_blk_only = 0
    n_oof_pos_head = 0
    n_oof_neg_head = 0
    n_oof_pos_cgm_old = 0
    n_warn = 0
    kish_acc = 0.0

    for r in range(R):
        p = rng.choice(G, size=S, p=w)
        p[:G] = np.arange(G)
        a = ma + rng.normal(0.0, ta, size=G)
        c = mc + rng.normal(0.0, tc, size=G)
        Z = rng.normal(size=(2, S, m))
        o = np.argmax(a[p][:, None] * Z[0] + c[p][:, None] * Z[1] + rng.gumbel(size=(S, m)), axis=1)
        g = np.zeros((2, S), dtype=np.float64)
        for j in range(2):
            for f in range(5):
                v = fd == f
                g[j, v] = _ll_k1(_fit_k1(Z[j][~v], o[~v]), Z[j][v], o[v]) + math.log(m)

        sp = simultaneous_specificity_test(
            g[0], {1: g[1]}, k_ones, b, plant_ids=p, mode="population", n_boot=400, seed=50_000 + r
        )
        oof = paired_oof_two_way_inference(
            g[0] - g[1] if (ma == mc and ma > 0.0) else g[0],
            k_ones, p, b, mode="population", alpha=0.05, n_resamples=300, seed=60_000 + r,
        )
        kish_acc += float(sp.n_plants_eff or 0.0)
        if sp.plant_imbalance_warning is not None:
            n_warn += 1
        if sp.passes_specificity:
            n_spec += 1
        if sp.lower_bound_studentized_block > 0 and sp.lower_bound_percentile_block > 0 and sp.target_gain_obs > 0:
            n_blk_only += 1
        if oof.signed_region_2way.direction == 1.0:
            n_oof_pos_head += 1
        elif oof.signed_region_2way.direction == -1.0:
            n_oof_neg_head += 1
        if oof.signed_region_2way.valid and (not oof.signed_region_2way.contains_zero) and oof.delta_ll_per_event > 0.0:
            n_oof_pos_cgm_old += 1

    return {
        "shape": shape_name,
        "G": G,
        "ta": ta,
        "tc": tc,
        "ma": ma,
        "mc": mc,
        "S": S,
        "R": R,
        "mean_kish": round(kish_acc / R, 2),
        "imbalance_warn_frac": round(n_warn / R, 3),
        "P_specific_HEAD": round(n_spec / R, 4),
        "P_block_only": round(n_blk_only / R, 4),
        "P_oof_signed_pos_HEAD": round(n_oof_pos_head / R, 4),
        "P_oof_signed_neg_HEAD": round(n_oof_neg_head / R, 4),
        "P_oof_signed_pos_old_CGM": round(n_oof_pos_cgm_old / R, 4),
    }


def run_a7g_fresh_seeds() -> list[dict]:
    # R=300 each across 8 configurations (equal, 1/rank, 1/rank^2, 1/rank^3, 1_mega, 2_mega, plus power)
    tasks = [
        # Equal target & rival (ma=mc=0.12, ta=tc=0.10): tests specificity null & margin=0 OOF direction null!
        ("equal", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        ("1_over_rank", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        ("1_over_rank2", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        ("1_over_rank3", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        ("1_mega_rest_tiny", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        ("2_mega_rest_tiny", 24, 0.10, 0.10, 0.12, 0.12, 6000, 300),
        # Pure zero-signal target & rival (ma=mc=0.0, ta=tc=0.10) under 1/rank^2 & 1_mega: tests OOF gain(target) vs Model 1!
        ("1_over_rank2", 24, 0.10, 0.10, 0.0, 0.0, 6000, 300),
        ("1_mega_rest_tiny", 24, 0.10, 0.10, 0.0, 0.0, 6000, 300),
        # Power under ma=0.15, mc=0.05, ta=tc=0.05: equal vs 1/rank vs 1/rank^2
        ("equal", 24, 0.05, 0.05, 0.15, 0.05, 6000, 200),
        ("1_over_rank", 24, 0.05, 0.05, 0.15, 0.05, 6000, 200),
        ("1_over_rank2", 24, 0.05, 0.05, 0.15, 0.05, 6000, 200),
    ]
    out = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for row in ex.map(_a7g_worker, tasks):
            print("A7G", row, flush=True)
            out.append(row)
    return out


def run_lopo_edge_cases() -> dict:
    rng = np.random.default_rng(20260412)
    S, m = 240, 8
    X = rng.normal(size=(S * m, 1))
    Z = rng.normal(size=(S * m, 1))
    p_labels = [f"P{s % 24:02d}" for s in range(S)]

    # Case 1: 6 negative-gain informative plants + 18 empty (k==0) plants:
    # Train on 5 plants where beta_Z = +1.5, validate on plant where true beta_Z = -1.5 => OOS delta_ll < 0 for EVERY active plant!
    # Wait: if all 6 active plants have true beta = 0 and Z is pure noise or adversarial?
    # Even simpler: 5 plants have +2.0 * Z, 1 plant has -2.0 * Z? No, then 5 plants would be positive!
    # If all 6 plants have 0.0 * Z and l2_target=0, OOS overfitting makes E[ll2 - ll1] < 0 when signal=0 and Z has high variance or multiple cols!
    Z_4d = rng.normal(size=(S * m, 4))
    y_neg = np.zeros(S * m, dtype=np.int64)
    for s in range(S):
        if (s % 24) < 6:
            y_neg[s * m + int(rng.integers(m))] = 1  # pure null with 4 unpenalized target df -> negative OOS dLL on all 6 plants!
    ds_neg = build_choice_dataset(y_neg, [m] * S)
    r_neg = run_leave_one_plant_out_stability(ds_neg, X, Z_4d, p_labels)
    act_neg = r_neg.per_plant_delta_ll_per_event[r_neg.per_plant_informative]

    # Case 2: Only 1 informative plant + 23 empty (k==0 and k==m mixed) plants
    y_one = np.zeros(S * m, dtype=np.int64)
    for s in range(S):
        g = s % 24
        if g == 0:
            y_one[s * m + int(np.argmax(1.2 * Z[s * m : (s + 1) * m, 0] + rng.gumbel(size=m)))] = 1
        elif g < 12:
            y_one[s * m : (s + 1) * m] = 1  # k == m
        # else k == 0
    ds_one = build_choice_dataset(y_one, [m] * S)
    # Note: when holding out the ONLY informative plant P00, training set has 0 informative sets! Let's see how LOPO behaves!
    r_one = run_leave_one_plant_out_stability(ds_one, X, Z, p_labels)

    # Case 3: 0 informative plants (all k==0 or k==m)
    y_zero = np.zeros(S * m, dtype=np.int64)
    ds_zero = build_choice_dataset(y_zero, [m] * S)
    r_zero = run_leave_one_plant_out_stability(ds_zero, X, Z, p_labels)

    return {
        "case1_6_negative_18_empty": {
            "n_plants_total": r_neg.n_plants_total,
            "n_plants_informative": r_neg.n_plants_informative,
            "n_plants_empty": r_neg.n_plants_empty,
            "n_plants_eff": r_neg.n_plants_eff,
            "active_dlls": [round(float(v), 5) for v in act_neg],
            "max_reported": round(float(r_neg.max_plant_delta_ll_per_event), 5),
            "max_matches_active_only": bool(abs(r_neg.max_plant_delta_ll_per_event - float(np.max(act_neg))) < 1e-15),
            "all_active_negative": bool(np.all(act_neg < 0.0)),
            "fraction_positive": r_neg.fraction_plants_positive,
        },
        "case2_1_informative_23_empty": {
            "n_plants_total": r_one.n_plants_total,
            "n_plants_informative": r_one.n_plants_informative,
            "n_plants_empty": r_one.n_plants_empty,
            "n_plants_eff": r_one.n_plants_eff,
            "imbalance_warning": r_one.plant_imbalance_warning,
            "p00_heldout_dll_when_train_empty": float(r_one.per_plant_delta_ll_per_event[0]),
        },
        "case3_0_informative_24_empty": {
            "n_plants_total": r_zero.n_plants_total,
            "n_plants_informative": r_zero.n_plants_informative,
            "n_plants_empty": r_zero.n_plants_empty,
            "n_plants_eff": r_zero.n_plants_eff,
            "frac_pos_is_nan": bool(math.isnan(r_zero.fraction_plants_positive)),
            "min_is_nan": bool(math.isnan(r_zero.min_plant_delta_ll_per_event)),
            "med_is_nan": bool(math.isnan(r_zero.median_plant_delta_ll_per_event)),
            "max_is_nan": bool(math.isnan(r_zero.max_plant_delta_ll_per_event)),
        },
    }


if __name__ == "__main__":
    out = {
        "oof": run_oof_direction_null_and_power(),
        "a7g_fresh": run_a7g_fresh_seeds(),
        "lopo_edge_cases": run_lopo_edge_cases(),
    }
    p = SCRATCH / "part_a_uneven_and_lopo_report.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {p}")
