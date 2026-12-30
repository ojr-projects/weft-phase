#!/usr/bin/env python3
"""Phase 2 Cross-Split Quantitative Summary (`v1.0.0` vs `weft_phase v1.1.0`).

Synthesizes programmatic comparisons strictly from committed JSON outputs across:
  - `VAULT_FINAL`: `results/audit3_vault_*.json` vs `results/v2_vault_final_ktwins.json`
  - `Track 5` Cross-Phylum UV: `results/track5_cross_phylum_uv.json` vs `results/v2_track5_cross_phylum_ktwins.json`
  - `Track 6-Healthy` cfDNA: `results/track6_healthy_cfdna_population.json` + `results/track6_unique_donors_summary.json`
     vs `results/v2_track6_healthy_cfdna_ktwins.json` + `results/v2_track6_unique_donors_summary.json`
  - `DEV` / `VAL_DEV` K-twins exploration reference: `investigations/k_twins_power/results/*.json`

Writes:
  - `results/v2_all_splits_summary.json`
"""
from __future__ import annotations

import json
import math
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
RES = REPO_ROOT / "results"
INV = REPO_ROOT / "investigations" / "k_twins_power" / "results"
OUT_JSON = RES / "v2_all_splits_summary.json"


def _load(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def _ci_width(ci: list[float] | None) -> float | None:
    if not ci or len(ci) != 2:
        return None
    w = (float(ci[1]) - float(ci[0])) % 360.0
    if w == 0.0 and ci[1] != ci[0]:
        w = 360.0
    return round(w, 2)


def _extract_v1_vault() -> dict[str, dict]:
    t1 = _load(RES / "audit3_vault_track1.json")["arms"]
    t2 = _load(RES / "audit3_vault_track2.json")["arms"]
    t4 = _load(RES / "audit3_vault_track4.json")["arms"]
    out: dict[str, dict] = {}

    for arm, d in t1.items():
        a1 = d["A1_all_VAULT_mouseMC"]
        r12 = a1["rank12"]
        out[arm] = {
            "n_a1_pairs": int(a1["n_paired_a1"]),
            "phi_deg": round(float(r12["phi_pred_rate_deg"]), 2),
            "ci95_width_deg": _ci_width(r12.get("phi_pred_ci95_deg")),
            "R_nb": round(float(r12["R_nb"]), 2),
            "snr_z_f0": round(float(r12["snr_z_f0"]), 2),
            "p_FWER": float(r12["p_FWER_donor_flip_1000"]),
            "passes_joint_gate": bool(r12["passes_joint_A1_gate"]),
        }

    t2_map = {
        "PFV_Cellular": ("PFV_Cellular_WT_hg38", "rank12"),
        "PFV_NakedCtrl": ("PFV_InVitro_NakedDNA_hg38", "rank12"),
        "MLV_K562_WT": ("MLV_K562_WT", "rank12"),
    }
    for out_k, (v1_k, ch) in t2_map.items():
        a1 = t2[v1_k]["A1_mapfree_mouseMC"]
        r12 = a1["M12"][ch]
        out[out_k] = {
            "n_a1_pairs": int(a1["n_a1_pairs"]),
            "phi_deg": round(float(r12["phi_pred_rate_deg"]), 2),
            "ci95_width_deg": _ci_width(r12.get("phi_pred_boot95_ci_deg")),
            "R_nb": round(float(r12["R_nb"]), 2),
            "snr_z_f0": round(float(r12["snr_z_f0"]), 2),
            "p_FWER": float(r12["p_FWER_mb_flip_1000"]),
            "passes_joint_gate": bool(r12["passes_joint_A1_gate"]),
        }

    t4_map = {
        "UV_CPD_Cell": "UV_CPD_Cellular_GSE119249",
        "UV_CPD_Naked": "UV_CPD_NakedDNA_GSE119249",
        "UV_CPD_GM12878_GSE98025": "UV_CPD_GM12878_GSE98025",
        "cfDNA_IH02_Short_100_150_5pEnd": "cfDNA_Short_100_150_5pEnd",
        "cfDNA_IH01_Short_100_150_5pEnd": "cfDNA_IH01_Short_100_150_5pEnd",
        "cfDNA_BH01_Short_100_150_5pEnd": "cfDNA_BH01_Short_100_150_5pEnd",
        "1000G_chr20_Rare_AC2_5_nonCpG": "Germline_1000G_Rare_AC2_5_nonCpG",
    }
    for out_k, v1_k in t4_map.items():
        a1 = t4[v1_k]["A1_mapfree_mouseMC"]
        r12 = a1["rank12"]
        out[out_k] = {
            "n_a1_pairs": int(a1["n_a1_pairs"]),
            "phi_deg": round(float(r12["phi_pred_rate_deg"]), 2),
            "ci95_width_deg": _ci_width(r12.get("phi_pred_boot95_ci_deg")),
            "R_nb": round(float(r12["R_nb"]), 2),
            "snr_z_f0": round(float(r12["snr_z_f0"]), 2),
            "p_FWER": float(r12["p_FWER_mb_flip_1000"]),
            "passes_joint_gate": bool(r12["passes_joint_A1_gate"]),
        }
    return out


def _pack_v2_a1(a1: dict) -> dict:
    r12 = a1["rank12"]
    return {
        "n_a1_pairs": int(a1["n_a1_pairs"]),
        "K_eff_mean": round(float(a1["K_eff_mean"]), 3),
        "control_band_bp": a1["control_band_bp"],
        "band_fallback_triggered": bool(a1.get("band_fallback_triggered", False)),
        "phi_deg": round(float(r12["phi_pred_deg"]), 2),
        "ci95_width_deg": round(float(r12["phi_ci95_width_deg"]), 2),
        "R_nb": round(float(r12["R_nb"]), 2),
        "snr_z_f0": round(float(r12["snr_z_f0"]), 2),
        "p_FWER": float(r12["p_FWER"]),
        "passes_joint_gate": bool(r12["passes_joint_A1_gate"]),
    }


def _summarize_vault_final() -> dict:
    v1 = _extract_v1_vault()
    v2_raw = _load(RES / "v2_vault_final_ktwins.json")
    v2_arms = v2_raw["arms"]

    v2_flat: dict[str, dict] = {}
    paired_swaps: dict[str, dict] = {}
    for arm, d in v2_arms.items():
        if arm == "PFV_Cellular_vs_Naked":
            v2_flat["PFV_Cellular"] = _pack_v2_a1(d["A1"])
            v2_flat["PFV_Cellular"]["group"] = d["group"]
            v2_flat["PFV_NakedCtrl"] = _pack_v2_a1(d["naked_A1"])
            v2_flat["PFV_NakedCtrl"]["group"] = "Naked_Control"
            paired_swaps[arm] = d["paired_cell_vs_naked_A1"]
        elif arm == "UV_CPD_Cellular_vs_Naked":
            v2_flat["UV_CPD_Cell"] = _pack_v2_a1(d["A1"])
            v2_flat["UV_CPD_Cell"]["group"] = d["group"]
            v2_flat["UV_CPD_Naked"] = _pack_v2_a1(d["naked_A1"])
            v2_flat["UV_CPD_Naked"]["group"] = "Naked_Control"
            paired_swaps[arm] = d["paired_cell_vs_naked_A1"]
        else:
            v2_flat[arm] = _pack_v2_a1(d["A1"])
            v2_flat[arm]["group"] = d["group"]

    comparison: dict[str, dict] = {}
    for arm, v2m in v2_flat.items():
        entry = {"v2": v2m}
        if arm in v1:
            v1m = v1[arm]
            entry["v1"] = v1m
            if v1m["snr_z_f0"] > 0:
                entry["snr_ratio_v2_over_v1"] = round(v2m["snr_z_f0"] / v1m["snr_z_f0"], 3)
            if v1m["ci95_width_deg"] and v2m["ci95_width_deg"] > 0:
                entry["ci95_narrowing_v1_over_v2"] = round(v1m["ci95_width_deg"] / v2m["ci95_width_deg"], 3)
        comparison[arm] = entry

    a2_summary = {}
    for arm, ov in v2_raw.get("a2_overlays", {}).items():
        a2 = ov.get("A2", {})
        a2_summary[arm] = {
            "n_in_window": int(a2.get("n_in_window", 0)),
            "phi_rate_deg": round(float(a2.get("phi_rate_deg", 0.0)), 2),
            "R_nb": round(float(a2.get("R_nb", 0.0)), 2),
            "p_FWER": float(a2.get("p_FWER", 1.0)),
            "passes_joint_A2": bool(a2.get("R_nb", 0.0) >= 2.0 and a2.get("p_FWER", 1.0) <= 0.05),
        }

    return {
        "runtime_sec": v2_raw["runtime_sec"],
        "arms_v1_vs_v2": comparison,
        "paired_cell_vs_naked_swaps": paired_swaps,
        "a2_physical_dyad_overlays_v2": a2_summary,
    }


def _pack_t5_contrast(c: dict) -> dict:
    return {
        "signed_diff_0deg": c["signed_diff_0deg"],
        "boot95_ci": c["signed_diff_0deg_boot95_ci"],
        "ci_width": round(float(c["signed_diff_0deg_boot95_ci"][1] - c["signed_diff_0deg_boot95_ci"][0]), 5),
        "phi_diff_deg": c["phi_diff_deg"],
        "phi_ci95_width_deg": c["phi_diff_ci95_width_deg"],
        "R_nb_diff": c["R_nb_diff"],
        "p_swap_one_sided_gt0": c["p_swap_one_sided_gt0"],
    }


def _pack_null(n: dict) -> dict:
    return {
        "K_eff_mean": n.get("K_eff_mean"),
        "control_band_bp": n.get("control_band_bp"),
        "n_per_rep": n["n_per_rep"],
        "sd_signed_0deg": n["sd_signed_0deg"],
        "reject_two_sided_p005": n["reject_two_sided_p005"],
        "calibrated": n["calibrated_two_sided_in_2_to_8p5pct"],
        "paired_two_arm_diff_rej2": n["paired_two_arm_diff"]["reject_two_sided_p005"],
        "paired_calibrated": n["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
    }


def _summarize_track5() -> dict:
    v1 = _load(RES / "track5_cross_phylum_uv.json")
    v2 = _load(RES / "v2_track5_cross_phylum_ktwins.json")

    dm1 = v1["drosophila_GSE267055"]
    dm2 = v2["drosophila_GSE267055"]
    dm_comp = {}
    for k_mode in ("6mer", "4mer", "3mer"):
        r1_v1 = _pack_t5_contrast(dm1["A1_mapfree_by_kmer"][k_mode]["paired_contrasts"]["UV0hr_Rep1_minus_Naked"]["rank12"])
        r1_v2 = _pack_t5_contrast(dm2["A1_mapfree_by_kmer"][k_mode]["paired_contrasts"]["UV0hr_Rep1_minus_Naked"]["rank12"])
        r2_v1 = _pack_t5_contrast(dm1["A1_mapfree_by_kmer"][k_mode]["paired_contrasts"]["UV0hr_Rep2_minus_Naked"]["rank12"])
        r2_v2 = _pack_t5_contrast(dm2["A1_mapfree_by_kmer"][k_mode]["paired_contrasts"]["UV0hr_Rep2_minus_Naked"]["rank12"])
        r1_v2["K_eff_mean"] = dm2["A1_mapfree_by_kmer"][k_mode]["arms"]["UV0hr_Rep1"]["K_eff_mean"]
        r1_v2["control_band_bp"] = dm2["A1_mapfree_by_kmer"][k_mode]["arms"]["UV0hr_Rep1"]["control_band_bp"]
        dm_comp[k_mode] = {
            "Rep1_minus_Naked": {"v1": r1_v1, "v2": r1_v2, "ci_width_ratio_v1_over_v2": round(r1_v1["ci_width"] / max(r1_v2["ci_width"], 1e-9), 3)},
            "Rep2_minus_Naked": {"v1": r2_v1, "v2": r2_v2, "ci_width_ratio_v1_over_v2": round(r2_v1["ci_width"] / max(r2_v2["ci_width"], 1e-9), 3)},
        }

    ce1 = v1["celegans_GSE280347"]["primary_0h_CPD_by_PATC_stratum"]
    ce2 = v2["celegans_GSE280347"]["primary_0h_CPD_by_PATC_stratum"]
    ce_comp = {}
    for st in ("outside_PATC_strict_100", "outside_PATC_275", "inside_PATC_100", "inside_PATC_275", "whole_genome"):
        ce_comp[st] = {}
        for k_mode in ce2[st]:
            r1_v1 = _pack_t5_contrast(ce1[st][k_mode]["paired_contrasts"]["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"])
            r1_v2 = _pack_t5_contrast(ce2[st][k_mode]["paired_contrasts"]["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"])
            r2_v1 = _pack_t5_contrast(ce1[st][k_mode]["paired_contrasts"]["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"])
            r2_v2 = _pack_t5_contrast(ce2[st][k_mode]["paired_contrasts"]["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"])
            r1_v2["K_eff_mean"] = ce2[st][k_mode]["arms"]["CPD_0h_Rep1"]["K_eff_mean"]
            r1_v2["control_band_bp"] = ce2[st][k_mode]["arms"]["CPD_0h_Rep1"]["control_band_bp"]
            ce_comp[st][k_mode] = {
                "Rep1_minus_nak": {"v1": r1_v1, "v2": r1_v2, "ci_width_ratio_v1_over_v2": round(r1_v1["ci_width"] / max(r1_v2["ci_width"], 1e-9), 3)},
                "Rep2_minus_nak": {"v1": r2_v1, "v2": r2_v2, "ci_width_ratio_v1_over_v2": round(r2_v1["ci_width"] / max(r2_v2["ci_width"], 1e-9), 3)},
            }

    return {
        "verdicts_v1": v1["verdicts"],
        "verdicts_v2": v2["verdicts"],
        "runtime_sec_v2": v2["runtime_sec"],
        "drosophila_v1_vs_v2": dm_comp,
        "celegans_v1_vs_v2": ce_comp,
        "nulls_v2": {
            "dm6_matched_N": _pack_null(dm2["matched_N_pseudo_event_null"]),
            "ce11_outside_PATC_strict_100": _pack_null(v2["celegans_GSE280347"]["matched_N_pseudo_event_null_outside_PATC_strict_100"]),
            "ce11_outside_PATC_275": _pack_null(v2["celegans_GSE280347"]["matched_N_pseudo_event_null_outside_PATC_275"]),
            "ce11_whole_genome": _pack_null(v2["celegans_GSE280347"]["matched_N_pseudo_event_null_whole_genome"]),
        },
        "nulls_v1_sd": {
            "dm6_matched_N_sd": dm1["matched_N_pseudo_event_null"]["sd_signed_0deg"],
            "ce11_outside_PATC_275_sd": v1["celegans_GSE280347"]["matched_N_pseudo_event_null_outside_PATC_275"]["sd_signed_0deg"],
        },
    }


def _summarize_track6() -> dict:
    v1_pop = _load(RES / "track6_healthy_cfdna_population.json")
    v1_uniq = _load(RES / "track6_unique_donors_summary.json")
    v2_pop = _load(RES / "v2_track6_healthy_cfdna_ktwins.json")
    v2_uniq = _load(RES / "v2_track6_unique_donors_summary.json")

    n1 = v1_pop["matched_nsub_human_null"]
    n2 = v2_pop["matched_nsub_human_null"]
    sd1 = float(n1["sd_signed_0deg"])
    sd2 = float(n2["sd_signed_0deg"])
    keff = float(n2["K_eff_mean"])
    theo_gain = math.sqrt(2.0 / (1.0 + 1.0 / keff))

    u1_comb = v1_uniq["unique_individuals_summary"]["combined_278"]["rank12"]
    u2_comb = v2_uniq["unique_summaries"]["combined_unique_healthy"]["rank12"]

    return {
        "n_libraries_ok_v2": v2_pop["n_donors_ok"],
        "n_libraries_error_v2": v2_pop["n_donors_error"],
        "n_unique_individuals": v2_uniq["n_unique_individuals"],
        "runtime_sec_v2": v2_pop["runtime_sec"],
        "matched_nsub_human_null": {
            "v1_1to1_sd": sd1,
            "v2_1to8_Keff": keff,
            "v2_1to8_mean": n2["mean_signed_0deg"],
            "v2_1to8_sd": sd2,
            "empirical_sd_reduction_v1_over_v2": round(sd1 / max(sd2, 1e-9), 3),
            "theoretical_ceiling_sqrt2_over_1plus1k": round(theo_gain, 3),
        },
        "short_100_150_unique_278": {
            "v1": {
                "signed_0deg_mean": u1_comb["signed_0deg_mean"],
                "signed_0deg_sd": u1_comb["signed_0deg_sd"],
                "R_nb_median": u1_comb["R_nb_median"],
                "frac_R_nb_ge_2": u1_comb["frac_R_nb_ge_2"],
                "circular_mean_deg": u1_comb["phase_distribution"]["circular_mean_deg"],
                "circular_sd_deg": u1_comb["phase_distribution"]["circular_sd_deg"],
                "frac_within_30deg_of_0": u1_comb["phase_distribution"]["frac_within_30deg_of_0"],
                "V_test_p_around_0deg": u1_comb["phase_distribution"]["V_test_p_around_0deg"],
            },
            "v2": {
                "signed_0deg_mean": u2_comb["signed_0deg_mean"],
                "signed_0deg_mean_boot95_ci": u2_comb["signed_0deg_mean_boot95_ci"],
                "signed_0deg_sd": u2_comb["signed_0deg_sd"],
                "R_nb_median": u2_comb["R_nb_median"],
                "R_nb_min": u2_comb["R_nb_min"],
                "n_R_nb_ge_2": u2_comb["n_R_nb_ge_2"],
                "frac_R_nb_ge_2": u2_comb["frac_R_nb_ge_2"],
                "circular_mean_deg": u2_comb["phase_distribution"]["circular_mean_deg"],
                "circular_mean_boot95_ci_deg": u2_comb["phase_distribution"]["circular_mean_boot95_ci_deg"],
                "resultant_R_bar": u2_comb["phase_distribution"]["resultant_R_bar"],
                "circular_sd_deg": u2_comb["phase_distribution"]["circular_sd_deg"],
                "n_within_10deg_of_0": u2_comb["phase_distribution"]["n_within_10deg_of_0"],
                "frac_within_30deg_of_0": u2_comb["phase_distribution"]["frac_within_30deg_of_0"],
                "V_test_p_around_0deg": u2_comb["phase_distribution"]["V_test_p_around_0deg"],
            },
        },
        "mono_160_175_unique_278_v2": v2_uniq["mono_160_175_unique_nsub"],
        "technical_replicate_variance": {
            "v1": {k: v1_uniq["technical_repeat_pairs_16"][k] for k in ("n_pairs", "rank12_per_library_sd_from_repeats", "matched_50k_null_sd_rank12", "cristiano_246_total_sd_rank12", "implied_between_individual_sd_vs_repeats", "rank12_pair_abs_dphi_median_deg")},
            "v2": v2_uniq["technical_replicate_variance"],
        },
        "cristiano_vs_jiang_v2": v2_pop["population_summary"].get("Cristiano_vs_Jiang_rank12"),
    }


def _summarize_dev_valdev_ref() -> dict:
    ad = _load(INV / "arms_dev.json")["arms"]
    vr = _load(INV / "valdev_replication.json")["combined_v2_preset"]
    nc = _load(INV / "null_calibration.json")
    orc = _load(INV / "oracle_fail_check.json")
    return {
        "n_dev_arms": len(ad),
        "n_valdev_combined_arms": len(vr),
        "valdev_preset_passes": {k: {"n": v.get("n"), "K_eff": v.get("K_eff_mean"), "R_nb": v.get("R_nb"), "snr_z_f0": v.get("snr_z_f0"), "p_FWER": v.get("p_FWER"), "phi_deg": v.get("phi_deg")} for k, v in vr.items()},
        "dev_null_calibration_keys": list(nc.keys()),
        "oracle_fail_summary": orc,
    }


def main() -> None:
    out = {
        "summary": "Phase 2 Unified weft_phase v1.1.0 (1:8 K-twins) vs v1.0.0 Cross-Split Comparison",
        "vault_final_v1_vs_v2": _summarize_vault_final(),
        "track5_cross_phylum_v1_vs_v2": _summarize_track5(),
        "track6_healthy_cfdna_v1_vs_v2": _summarize_track6(),
        "dev_and_valdev_ktwins_reference": _summarize_dev_valdev_ref(),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON}", flush=True)
    vf = out["vault_final_v1_vs_v2"]["arms_v1_vs_v2"]
    print(f"VAULT_FINAL v2 arms: {len(vf)} (compared to v1 on {sum('v1' in v for v in vf.values())} overlapping arms)")
    t6 = out["track6_healthy_cfdna_v1_vs_v2"]
    print(f"Track 6 null SD: v1={t6['matched_nsub_human_null']['v1_1to1_sd']:.6f} -> v2={t6['matched_nsub_human_null']['v2_1to8_sd']:.6f} ({t6['matched_nsub_human_null']['empirical_sd_reduction_v1_over_v2']}x vs ceiling {t6['matched_nsub_human_null']['theoretical_ceiling_sqrt2_over_1plus1k']}x)")
    print(f"Track 6 unique 278 Short: v1 R_nb_med={t6['short_100_150_unique_278']['v1']['R_nb_median']} -> v2 R_nb_med={t6['short_100_150_unique_278']['v2']['R_nb_median']} (min={t6['short_100_150_unique_278']['v2']['R_nb_min']}, {t6['short_100_150_unique_278']['v2']['n_R_nb_ge_2']}/278 >= 2.0)")
    print(f"Track 6 unique 278 Mono v2: mean={t6['mono_160_175_unique_278_v2']['rank12']['signed_0deg_mean']:+.6f}, frac>0={t6['mono_160_175_unique_278_v2']['rank12']['frac_signed_0deg_gt_0']}")


if __name__ == "__main__":
    main()
