"""EXP T-TSS Stage 1 (P4): DEV Calibration, Out-of-Clade Transfer & Frame-H Evolutionary Runner.

Supports:
- ``--mode sandbox-smoke``: Fast ``R = 30`` DEV diagnostic & "Stone's Throw" comparison
  (Model M1 vs Model M2) on completed P2 caches (writes ``results/t_tss/p4_sandbox_p2_smoke.json``).
- ``--mode confirmatory-dev``: Full ``R = 500`` P2 + P3 DEV evaluation + mandatory
  Stipulation-S1 phasing overlays (``figures/t_tss/stipulation_s1_*.png``) covering calibration
  anchors, Yeast, Chlamydomonas, Wheat (u50 >= 0.80 + triads), and Mammals (mono or cut73).

Strict Stage-1A Zero-Rescue routing, separate TIER_2 vs TIER_3 Holm families (zero alpha
recycling), panel-restricted branch-stratified OG-SE alongside CGM two-way SE, VAULT_FINAL
100% sealed via first-line ``SplitGuard``, <1.5 GiB peak RAM, zero AST ``assert`` statements.
"""
from __future__ import annotations

import argparse, gc, json, math, sys, time
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np
from scipy.stats import t as student_t

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.ceiling_and_gates import holm_bonferroni_gate, two_way_cluster_se
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics import (
    RESULTS_DIR, STAGED_ROOT, evaluate_frame_h_pair_arm, evaluate_single_species_arm,
    evaluate_wheat_triad_arm, load_frame_h_pair_cohort, load_single_species_cohort,
    load_stage1a_ceilings, load_wheat_triad_cohort, route_from_ceiling,
)
from investigations.tree_of_life.t_tss.pos_lab_bridge import verify_pos_lab_readonly
from investigations.tree_of_life.t_tss.stipulation_s1_plots import (
    plot_stipulation_s1_calibration_overlay, plot_stipulation_s1_evolutionary_displacement,
)

DEFAULT_SMOKE_OUT = RESULTS_DIR / "p4_sandbox_p2_smoke.json"
DEFAULT_CONF_OUT = RESULTS_DIR / "p4_dev_calibration_and_discovery.json"
DEFAULT_FIG_DIR = REPO_ROOT / "figures" / "t_tss"
TIER2_TIERS = frozenset({"TIER_1A", "TIER_1B", "TIER_2"})


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _strip_private(obj: Any) -> Any:
    if isinstance(obj, Mapping):
        return {k: _strip_private(v) for k, v in obj.items() if not str(k).startswith("_")}
    if isinstance(obj, list):
        return [_strip_private(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


def _freeze_raw_beta(anchor_results: Sequence[Mapping[str, Any] | None], *, lock_nonneg_env: bool = True) -> dict[str, Any]:
    """Convert anchor-fitted betas to raw physical units and average strictly out-of-clade."""
    raw_vecs, used_arms, feat_names = [], [], []
    for res in anchor_results:
        if not res:
            continue
        b, sc = np.asarray(res["beta"], dtype=np.float64), np.asarray(res["feature_scales"], dtype=np.float64)
        raw_vecs.append(b / np.maximum(sc, 1e-12))
        used_arms.append(str(res["arm_key"]))
        feat_names = list(res["feature_names"])
    if not raw_vecs:
        raise ValueError("Cannot freeze out-of-clade beta from empty anchor list")
    beta_raw = np.mean(np.vstack(raw_vecs), axis=0)
    if lock_nonneg_env:
        for j, fn in enumerate(feat_names):
            if fn.startswith(("q_", "s_cross")):
                beta_raw[j] = max(0.0, float(beta_raw[j]))
    phase_rad = float(math.atan2(beta_raw[-1], beta_raw[-2])) if len(feat_names) >= 2 and feat_names[-1] == "im_z_loc_10p3" else None
    return {
        "training_anchors": used_arms, "feature_names": feat_names,
        "beta_raw": [float(x) for x in beta_raw], "feature_scales": [1.0] * int(beta_raw.size),
        "ww_ss_env_nonneg_locked": bool(lock_nonneg_env),
        "phase_angle_rad": round(phase_rad, 4) if phase_rad is not None else None,
    }


def _pooled_obj4_inference(vals: np.ndarray, ogs: np.ndarray, brs: np.ndarray) -> dict[str, Any]:
    """Report BOTH panel-restricted branch-stratified OG-SE (df=G_og-1) AND CGM two-way SE."""
    v = np.asarray(vals, dtype=np.float64)
    fin = np.isfinite(v)
    v, og_f, br_f = v[fin], np.asarray(ogs, dtype=str)[fin], np.asarray(brs, dtype=str)[fin]
    n = int(v.size)
    mu = float(np.mean(v)) if n > 0 else float("nan")
    uniq_og, inv_og = np.unique(og_f, return_inverse=True)
    g_og = int(uniq_og.size)
    sums_og = np.zeros(g_og, dtype=np.float64)
    np.add.at(sums_og, inv_og, v - mu)
    if g_og >= 2 and n > 0:
        se_og = math.sqrt((g_og / (g_og - 1.0)) * float(np.sum(sums_og * sums_og)) / float(n * n))
        df_og = g_og - 1
        t_og = mu / se_og if se_og > 1e-30 else (math.copysign(float("inf"), mu) if mu != 0.0 else 0.0)
        p_og = float(student_t.sf(t_og, df=df_og)) if math.isfinite(t_og) else (0.0 if t_og > 0 else 1.0)
        t_crit = float(student_t.ppf(0.975, df=df_og))
        ci_lo, ci_hi = mu - t_crit * se_og, mu + t_crit * se_og
    else:
        se_og, df_og, t_og, p_og, ci_lo, ci_hi = float("nan"), 0, float("nan"), 1.0, float("nan"), float("nan")
    per_br = {str(b): {"n": int(np.sum(br_f == b)), "mean_delta_g_evo": round(float(np.mean(v[br_f == b])), 6)} for b in np.unique(br_f)}
    cgm = two_way_cluster_se(v, og_f, br_f)
    return {
        "panel_restricted_branch_stratified_og_se": {
            "scope": "panel_restricted_fixed_branches", "n_pairs": n, "g_og": g_og,
            "n_branches": int(np.unique(br_f).size), "df": df_og,
            "mean": round(mu, 6), "se_og": round(se_og, 6) if math.isfinite(se_og) else None,
            "t_stat": round(t_og, 4) if math.isfinite(t_og) else None, "p_one_sided": p_og,
            "ci95_low": round(ci_lo, 6) if math.isfinite(ci_lo) else None,
            "ci95_high": round(ci_hi, 6) if math.isfinite(ci_hi) else None,
            "per_branch_summary": per_br,
        },
        "cgm_two_way_generalizable_se": {
            "scope": "generalizable_across_branches",
            **{k: cgm[k] for k in ("mean", "se_2way", "t_stat", "p_one_sided", "ci95_low", "ci95_high", "g_og", "g_branch", "df")},
        },
    }


def _collect_tier4_refusals(ceilings: Mapping[str, Any]) -> dict[str, Any]:
    """Document hard-refused TIER_4_STOP_AT_CEILING arms + blinded metaplot diagnostics."""
    out: dict[str, Any] = {}
    mh_diag = ceilings.get("_mouse_human_diagnostics") or {}
    for key, label, diag_key in (
        ("hg38_k562_benzonase_dev", "K562 Benzonase 120-170bp midpoints", "hg38_k562_benzonase_55_115_ladder"),
        ("mm10_f1_129xcast_diploid_dev", "Mouse 129xCAST F1 MNase-SSP", "mm10_f1_window_summary"),
        ("C02_crei_invitro", "Chlamydomonas in vitro Nuc-seq", None),
        ("cfam_microc_mono_cd4_active", "Dog CD4+ Micro-C mono 120-170bp", None),
        ("mmul_microc_mono_cd4_active", "Macaque CD4+ Micro-C mono 120-170bp", None),
        ("wheat_u50_ge080_dev_promoters", "Hexaploid Wheat u50>=0.80 DEV DNS-seq mono 120-170bp", None),
        ("wheat_triad_u50_ge080_genes", "Hexaploid Wheat A:B:D Triad u50>=0.80 DNS-seq mono 120-170bp", None),
    ):
        if key not in ceilings:
            continue
        rt = route_from_ceiling(ceilings[key])
        if key.startswith(("cfam_", "mmul_", "wheat_")) and not rt["hard_refuse_discovery"]:
            continue
        rec: dict[str, Any] = {
            "label": label, "assigned_tier": rt["assigned_tier"],
            "discovery_refused_by_stage1a_ceiling": bool(rt["hard_refuse_discovery"]),
            "mono_q50": ceilings[key].get("mono_depth_quantiles", {}).get("q50"),
            "r_half_mean": rt["r_half_mean"], "r_delta_tr": rt["r_delta_tr"],
        }
        if diag_key and diag_key in mh_diag:
            rec["blinded_diagnostic"] = mh_diag[diag_key]
        out[key] = rec
    if "C02_crei_invitro" in out and (crei_p := STAGED_ROOT / "chlamy_yeast" / "crei_dev.npz").is_file():
        d = np.load(check_path_allowed(crei_p), allow_pickle=False)
        offs = d["offsets_bp"].astype(np.float64)
        w = (offs >= 20.0) & (offs <= 160.0)
        vv = np.sum(d["invivo_mono_h1"][:, w] + d["invivo_mono_h2"][:, w], axis=0)
        vt = np.sum(d["invitro_mono_h1"][:, w] + d["invitro_mono_h2"][:, w], axis=0)
        out["C02_crei_invitro"]["aggregate_metaplot_invivo_vs_invitro_r"] = round(float(np.corrcoef(vv, vt)[0, 1]), 4) if (np.std(vv) > 0 and np.std(vt) > 0) else 0.0
        out["C02_crei_invitro"]["aggregate_invitro_total_frags_w20_160"] = float(np.sum(vt))
    return out


def _render_stipulation_s1_plots(
    model_variant: str, obj1: Mapping[str, Any], obj2: Mapping[str, Any], obj4: Mapping[str, Any],
    forest_rows: Sequence[Mapping[str, Any]], tier3_forest_rows: Sequence[Mapping[str, Any]], fig_dir: Path,
) -> list[dict[str, Any]]:
    """Render mandatory Stipulation-S1 overlays across anchors, Yeast, Chlamy, Wheat, & Mammals."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    recs: list[dict[str, Any]] = []
    single_targets = (
        ("spom_sharp", "Stipulation-S1: S. pombe H4S48C Sharp-TSS Calibration (TIER_1A; exposed calibration data)"),
        ("scer_sharp", "Stipulation-S1: S. cerevisiae H3Q85C Sharp-TSS Calibration"),
        ("hg38_hela_k562", "Stipulation-S1: Human HeLa H4S47C Calibration Anchor"),
        ("atha_leaf_mono", "Stipulation-S1: A. thaliana Leaf PE-MNase Calibration (exposed calibration data)"),
        ("atha_leaf_core_bias_demo", "Stipulation-S1: A. thaliana Core 142-152bp vs Naked-DNA Bias Demo (exposed calibration data)"),
        ("spar_pe_mono", "Stipulation-S1: S. paradoxus Zero-Shot Transfer (TIER_2)"),
        ("smik_pe_mono", "Stipulation-S1: S. mikatae Zero-Shot Transfer (TIER_2)"),
        ("crei_invivo_mono", "Stipulation-S1: C. reinhardtii 64% GC Zero-Shot Transfer (TIER_3)"),
        ("taes_cs_dev_mono", "Stipulation-S1: Hexaploid Wheat (u50>=0.80) Zero-Shot Transfer"),
        ("mmul_cd4_mono", "Stipulation-S1: Macaque CD4+ Micro-C mono Zero-Shot Transfer"),
        ("mmul_cd4_cut73", "Stipulation-S1: Macaque CD4+ Micro-C cut73 Zero-Shot Transfer (TIER_3)"),
        ("cfam_cd4_mono", "Stipulation-S1: Dog CD4+ Micro-C mono Zero-Shot Transfer"),
        ("cfam_cd4_cut73", "Stipulation-S1: Dog CD4+ Micro-C cut73 Zero-Shot Transfer (TIER_3)"),
    )
    for pk_arm, ttl in single_targets:
        src = obj1.get(pk_arm) or obj2.get(pk_arm)
        if src and "_plot_payload" in src and src["_plot_payload"].get("rival_periods_bp") is not None:
            pp = src["_plot_payload"]
            recs.append(plot_stipulation_s1_calibration_overlay(
                fig_dir / f"stipulation_s1_{model_variant}_{pk_arm}.png", offsets_bp=pp["offsets_bp"],
                physical_tracks={pk_arm: pp["phys_mean"]}, p0_profile=pp["p0_mean"], p1_profile=pp["p1_mean"],
                q_incoh_profile=pp["q_incoh_mean"], re_z_profile=pp["re_z_mean"],
                rival_periods_bp=pp["rival_periods_bp"], rival_gains_nats=pp["rival_gains_nats"],
                title=ttl, metrics_summary={"g_nats": src["mean_g_nats"], "b4_p": src["nulls"]["b4_swap_p_one_sided"]},
            ))
    evo_targets = (
        ("PAIR_YEA_02_PE__mono__constitutive", "frame_h_yeast", f"Stipulation-S1 Yeast Frame-H Evolutionary ({model_variant.upper()})"),
        ("PAIR_YEA_03_SKUD_SUVA__mono__all", "frame_h_yeast_skud_suva", f"Stipulation-S1 Skud-Suva Tier-3 Frame-H ({model_variant.upper()})"),
        ("P_C01_wheat_ABD_triads", "frame_h_wheat_triads", f"Stipulation-S1 Wheat A:B:D Triad Evolutionary ({model_variant.upper()})"),
        ("PAIR_MET_01_MMUL_PANU_CD4__mono__all", "frame_h_mammal_01", f"Stipulation-S1 Macaque-Baboon Frame-H ({model_variant.upper()})"),
        ("PAIR_MET_03_MMUL_CFAM_CD4__mono__all", "frame_h_mammal_03_mono", f"Stipulation-S1 Macaque-Dog mono Frame-H ({model_variant.upper()})"),
        ("PAIR_MET_03_MMUL_CFAM_CD4__cut73__all", "frame_h_mammal_03_cut73", f"Stipulation-S1 Macaque-Dog cut73 Frame-H ({model_variant.upper()})"),
    )
    for evo_k, slug, ttl in evo_targets:
        src = obj4.get(evo_k)
        if src and "_plot_payload" in src and "placebo1_and_oracle" in src and src["_plot_payload"]["ya"].shape[0] >= 10:
            ep, pl_d = src["_plot_payload"], src["placebo1_and_oracle"]
            is_t3 = bool(src.get("per_promoter_suppressed_by_tier3_routing", False))
            recs.append(plot_stipulation_s1_evolutionary_displacement(
                fig_dir / f"stipulation_s1_{model_variant}_{slug}.png", offsets_bp=ep["offsets_bp"],
                phys_profiles_a=ep["ya"], phys_profiles_b=ep["yb"], pred_delta_mu_swap=ep["pred_dmu"],
                placebo1_diagnostics={"Patched (a) max|dg|": pl_d["max_abs_delta_g_evo"], "Patched (b') max|dmu|": pl_d["max_abs_delta_mu_swap_rot"], "|Broken (b) oracle t|": pl_d["oracle_broken_b_t_stat"]},
                clade_forest_rows=tier3_forest_rows if is_t3 else forest_rows,
                panel_c_mode="tier3_did_bp" if is_t3 else "tier2_nats", highlight_clade=evo_k, title=ttl,
            ))
    return recs


def _run_variant_suite(
    model_variant: str, ceilings: Mapping[str, Any], guard: SplitGuard, *,
    n_perm: int, seed: int, make_plots: bool, fig_dir: Path,
) -> dict[str, Any]:
    """Execute Obj 1, Obj 2 (out-of-clade frozen), and Obj 4 (Frame-H) for one model variant."""
    t0 = time.time()
    _log(f"=== Running variant={model_variant} (n_perm={n_perm}) ===")
    obj1, obj2, obj4 = {}, {}, {}

    # 1. Objective 1: Exposed DEV Calibration Anchors (single-cohort streaming -> <1.2 GiB RAM)
    anchor_groups = [
        ("spom_sharp", "spom_sharp", True, True, 10.0, [("spom_sharp", "4A"), ("spom_sharp_4b", "4B")]),
        ("scer_sharp", "scer_sharp", True, True, 10.0, [("scer_sharp", "4A"), ("scer_sharp_4b", "4B")]),
        ("hg38_hela_k562", "hg38_hela_chem_k562_anchors_dev", True, False, 5.0, [("hg38_hela_k562", "4A"), ("hg38_hela_k562_4b", "4B")]),
        ("mm10_e14_mnase", "mm10_e14_mnase_sharp_tss_dev", False, False, 15.0, [("mm10_e14_mnase", "4B")]),
        ("atha_leaf_mono", "atha_leaf", False, False, 15.0, [("atha_leaf_mono", "4B"), ("atha_leaf_mono_4a", "4A")]),
        ("atha_leaf_core", "atha_leaf", False, False, 10.0, [("atha_leaf_core_bias_demo", "4A")]),
    ]
    for load_k, ceil_k, is_chem, sharp_f, min_r, runs in anchor_groups:
        if ceil_k not in ceilings:
            continue
        coh = load_single_species_cohort(load_k, guard, min_window_reads=min_r, sharp_tss_only=sharp_f)
        if coh is None:
            continue
        rt = route_from_ceiling(ceilings[ceil_k], is_chemical_calib=is_chem)
        for idx_r, (out_k, reg) in enumerate(runs):
            sig_m = rt["sigma_meas_core_bp"] if (reg == "4A" and "core" in out_k) else rt["sigma_meas_mono_bp"]
            adw_m = rt["a_dw_emp_core"] if (reg == "4A" and "core" in out_k) else rt["a_dw_emp_mono"]
            res = evaluate_single_species_arm(
                coh, model_variant=model_variant, regime=reg, sigma_meas_bp=sig_m,
                a_dw_emp=adw_m, is_chemical_calib=is_chem,
                n_perm=n_perm, seed=seed, fit_beta=True, nonneg_env=True, run_rival_scan=(idx_r == 0),
            )
            res["stage1a_routing"] = rt
            if out_k in ("atha_leaf_core_bias_demo", "atha_leaf_mono_4a") and "naked_counts_w" in coh["extra"]:
                nk_w = coh["extra"]["naked_counts_w"]
                nk_keep = np.sum(nk_w, axis=1) >= 5.0
                if int(np.sum(nk_keep)) >= 30:
                    ix = np.flatnonzero(nk_keep)
                    nk_sub = {k: ([v[i] for i in ix] if isinstance(v, list) else (v[ix] if isinstance(v, np.ndarray) and v.shape[0] == nk_keep.size else v)) for k, v in dict(coh, arm_key=f"{out_k}_naked_ctrl", counts_w=nk_w).items()}
                    res["naked_dna_control_zero_shot"] = _strip_private(evaluate_single_species_arm(
                        nk_sub, model_variant=model_variant, regime=reg, sigma_meas_bp=sig_m,
                        a_dw_emp=adw_m, is_chemical_calib=is_chem,
                        beta_frozen=res["beta"], feature_scales=res["feature_scales"],
                        n_perm=max(10, n_perm // 3), seed=seed + 7, fit_beta=False, run_rival_scan=False,
                    ))
            if not make_plots:
                res.pop("_plot_payload", None)
            obj1[out_k] = res
            r77 = res["rival_77_scan"]["f0_rank_of_all"] if res["rival_77_scan"] else "-"
            _log(f"  [Obj1 {model_variant}] {out_k:25s} N={res['n_promoters']:5d} g={res['mean_g_nats']:+.5f} cv5={res['block_cv5_oof_g_nats']} b4_p={res['nulls']['b4_swap_p_one_sided']:.4f} r77={r77}")
        del coh; gc.collect()

    # Freeze strictly out-of-clade rotational parameter packs (all 4 canonical pi chemical anchors!)
    frozen_packs = {
        "non_fungi_4b": _freeze_raw_beta([obj1.get("hg38_hela_k562_4b"), obj1.get("mm10_e14_mnase")]),
        "non_fungi_4a": _freeze_raw_beta([obj1.get("hg38_hela_k562")]),
        "opisthokonta_4b": _freeze_raw_beta([obj1.get("spom_sharp_4b"), obj1.get("scer_sharp_4b"), obj1.get("hg38_hela_k562_4b"), obj1.get("mm10_e14_mnase")]),
        "opisthokonta_4a": _freeze_raw_beta([obj1.get("spom_sharp"), obj1.get("scer_sharp"), obj1.get("hg38_hela_k562")]),
        "non_mammal_4b": _freeze_raw_beta([obj1.get("spom_sharp_4b"), obj1.get("scer_sharp_4b"), obj1.get("atha_leaf_mono")]),
        "non_mammal_4a": _freeze_raw_beta([obj1.get("spom_sharp"), obj1.get("scer_sharp")]),
    }
    phase_consistency = {
        k: round(float(math.atan2(obj1[k]["beta"][-1], obj1[k]["beta"][-2])), 4)
        for k in ("spom_sharp", "scer_sharp", "hg38_hela_k562") if k in obj1
    }

    # 2. Objective 2: Zero-Shot Out-of-Clade Transfer (including Mammals cut73 TIER_3 fallback)
    obj2_specs = [
        ("spar_pe_mono", "YEA_SPAR_GSE71929_PE", "non_fungi_4b", "non_fungi_4a", 25.0, False),
        ("smik_pe_mono", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", "non_fungi_4a", 25.0, False),
        ("crei_invivo_mono", "C01_crei_invivo", "opisthokonta_4b", "opisthokonta_4a", 15.0, False),
        ("taes_cs_dev_mono", "wheat_u50_ge080_dev_promoters", "opisthokonta_4b", "opisthokonta_4a", 15.0, False),
        ("mmul_cd4_mono", "mmul_microc_mono_cd4_active", "non_mammal_4b", "non_mammal_4a", 15.0, False),
        ("mmul_cd4_cut73", "mmul_microc_cut73_cd4_active", "non_mammal_4b", "non_mammal_4a", 10.0, True),
        ("cfam_cd4_mono", "cfam_microc_mono_cd4_active", "non_mammal_4b", "non_mammal_4a", 15.0, False),
        ("cfam_cd4_cut73", "cfam_microc_cut73_cd4_active", "non_mammal_4b", "non_mammal_4a", 10.0, True),
        ("panu_cd4_mono", "panu_microc_mono", "non_mammal_4b", "non_mammal_4a", 15.0, False),
        ("panu_cd4_cut73", "panu_microc_cut73", "non_mammal_4b", "non_mammal_4a", 10.0, True),
    ]
    for arm_k, ceil_k, pk_4b, pk_4a, min_r, is_cut73 in obj2_specs:
        c_rec = ceilings.get(ceil_k)
        if c_rec is None:
            continue
        coh = load_single_species_cohort(arm_k, guard, min_window_reads=min_r)
        if coh is None or coh["counts_w"].shape[0] < 30:
            continue
        rt = route_from_ceiling(c_rec)
        if is_cut73 and not rt["hard_refuse_discovery"]:
            rt["assigned_tier"], rt["allow_individual_4b"], rt["allow_tier3_aggregate"] = "TIER_3_AGGREGATE_ONLY", False, True
        if rt["hard_refuse_discovery"]:
            obj2[arm_k] = {"arm_key": arm_k, "discovery_refused_by_stage1a_ceiling": True, "stage1a_routing": rt}
            del coh; continue
        for suf, reg, pk_k, do_r77 in (("", "4B", pk_4b, True), ("__4a_diag", "4A", pk_4a, False)):
            pack = frozen_packs[pk_k]
            res = evaluate_single_species_arm(
                coh, model_variant=model_variant, regime=reg, sigma_meas_bp=rt["sigma_meas_mono_bp"],
                a_dw_emp=rt["a_dw_emp_mono"], is_chemical_calib=False,
                beta_frozen=pack["beta_raw"], feature_scales=pack["feature_scales"],
                n_perm=n_perm, seed=seed + 101, fit_beta=False, run_rival_scan=do_r77,
            )
            res["frozen_pack_used"], res["training_anchors"], res["stage1a_routing"] = pk_k, pack["training_anchors"], rt
            if not make_plots:
                res.pop("_plot_payload", None)
            obj2[f"{arm_k}{suf}"] = res
            r77 = res["rival_77_scan"]["f0_rank_of_all"] if res["rival_77_scan"] else "-"
            _log(f"  [Obj2 {model_variant}] {arm_k + suf:26s} ({rt['assigned_tier'][:6]}) N={res['n_promoters']:5d} g={res['mean_g_nats']:+.5f} t={res['cluster_se']['t_stat']:+.2f} b4_p={res['nulls']['b4_swap_p_one_sided']:.4f} r77={r77}")
        del coh; gc.collect()

    # 3. Objective 4: Frame-H Evolutionary Displacement (TIER_2 + TIER_3 Prospective + S_indel_small)
    pair_specs = [
        ("PAIR_YEA_02_PE", "mono", "constitutive", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", "4B", 25.0, False),
        ("PAIR_YEA_02_PE", "mono", "h1", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", "4B", 25.0, False),
        ("PAIR_YEA_02_PE", "mono", "s_indel_small", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", "4B", 25.0, False),
        ("PAIR_YEA_02_PE", "mono", "all", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", "4B", 25.0, False),
        ("PAIR_YEA_02_PE", "core", "constitutive", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4a", "4A", 15.0, False),
        ("PAIR_YEA_02_PE", "core", "h1", "YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE", "non_fungi_4a", "4A", 15.0, False),
        ("PAIR_YEA_03_SKUD_SUVA", "mono", "all", "YEA_SKUD_GSE23577_SE", "YEA_SUVA_GSE23577_SE", "non_fungi_4b", "4B", 25.0, False),
        ("PAIR_YEA_02_SE", "mono", "all", "YEA_SPAR_GSE22211_SE", "YEA_SMIK_GSE22211_SE", "non_fungi_4b", "4B", 15.0, False),
        ("PAIR_YEA_04_SPAR_SUVA", "mono", "all", "YEA_SPAR_GSE22211_SE", "YEA_SUVA_GSE22211_SE", "non_fungi_4b", "4B", 15.0, False),
        ("PAIR_YEA_01_SCER_SPAR_HYBRID", "mono", "all", "YEA_F1_HYBRID_SCER_CALIB", "YEA_F1_HYBRID_SPAR_CALIB", "non_fungi_4b", "4B", 15.0, True),
        ("PAIR_MET_01_MMUL_PANU_CD4", "mono", "all", "mmul_microc_mono_cd4_active", "panu_microc_mono", "non_mammal_4b", "4B", 15.0, False),
        ("PAIR_MET_01_MMUL_PANU_CD4", "cut73", "all", "mmul_microc_cut73_cd4_active", "panu_microc_cut73", "non_mammal_4b", "4B", 10.0, False),
        ("PAIR_MET_03_MMUL_CFAM_CD4", "mono", "all", "mmul_microc_mono_cd4_active", "cfam_microc_mono_cd4_active", "non_mammal_4b", "4B", 15.0, False),
        ("PAIR_MET_03_MMUL_CFAM_CD4", "cut73", "all", "mmul_microc_cut73_cd4_active", "cfam_microc_cut73_cd4_active", "non_mammal_4b", "4B", 10.0, False),
    ]
    tier_rank = {"TIER_1A": 1, "TIER_1B": 2, "TIER_2": 3, "TIER_3_AGGREGATE_ONLY": 4, "TIER_4_STOP_AT_CEILING": 5}
    pooled_vals, pooled_ogs, pooled_brs, forest_rows, tier3_forest_rows = [], [], [], [], []

    for pk, trk, strat, ca_k, cb_k, pack_k, reg, min_r, is_calib in pair_specs:
        if ca_k not in ceilings or cb_k not in ceilings:
            continue
        pdata = load_frame_h_pair_cohort(pk, guard, track=trk, stratum=strat, min_reads_each=min_r)
        if pdata is None or pdata["y_a"].shape[0] < 20:
            continue
        ra, rb = route_from_ceiling(ceilings[ca_k]), route_from_ceiling(ceilings[cb_k])
        rt_pair = dict(ra if tier_rank.get(ra["assigned_tier"], 5) >= tier_rank.get(rb["assigned_tier"], 5) else rb)
        if trk == "cut73" and not rt_pair["hard_refuse_discovery"]:
            rt_pair["assigned_tier"], rt_pair["allow_individual_4b"], rt_pair["allow_tier3_aggregate"] = "TIER_3_AGGREGATE_ONLY", False, True
        if reg == "4A" and not (ra["allow_individual_4a"] and rb["allow_individual_4a"]):
            rt_pair["regime_4a_gated_diagnostic_only"] = True
        pack = frozen_packs[pack_k]
        sig_a = ra["sigma_meas_core_bp"] if trk == "core" else ra["sigma_meas_mono_bp"]
        sig_b = rb["sigma_meas_core_bp"] if trk == "core" else rb["sigma_meas_mono_bp"]
        out_k = f"{pk}__{trk}__{strat}"
        res = evaluate_frame_h_pair_arm(
            pdata, beta_frozen=pack["beta_raw"], feature_scales=pack["feature_scales"],
            model_variant=model_variant, regime=reg, sigma_meas_a=sig_a, sigma_meas_b=sig_b,
            tier_routing=rt_pair, n_perm=n_perm, seed=seed + 202,
        )
        res["calibration_only"], res["frozen_pack_used"] = bool(is_calib), pack_k
        if not make_plots:
            res.pop("_plot_payload", None)
        obj4[out_k] = res
        if "mean_delta_g_evo" in res:
            _log(f"  [Obj4 {model_variant}] {out_k:38s} N={res['n_pairs']:4d} dg={res['mean_delta_g_evo']:+.5f} r_b'={res['pearson_r_bprime']:+.4f} b4_p={res['nulls']['b4_swap_p_one_sided']:.4f} plac0={res['placebo1_and_oracle']['exact_zero_passed']} brk_t={res['placebo1_and_oracle']['oracle_broken_b_t_stat']:+.1f}")
            if (not is_calib) and rt_pair["allow_individual_4b"] and trk == "mono" and strat in ("constitutive", "all") and (pk != "PAIR_YEA_02_PE" or strat == "constitutive"):
                pooled_vals.append(res["_raw_delta_g"]); pooled_ogs.append(res["_raw_ogs"]); pooled_brs.append(np.full(res["_raw_delta_g"].size, pk, dtype=object))
                se_c = res["cluster_se_delta_g"]
                forest_rows.append({"clade": out_k, "delta_g_evo": se_c["mean"], "ci95_low": se_c["ci95_low"], "ci95_high": se_c["ci95_high"], "best_case_nats": res.get("best_case_gain_if_model_true_nats"), "scope": "panel_restricted"})
        elif "tier3_matched_group" in res:
            t3 = res["tier3_matched_group"]
            if (not is_calib) and res.get("per_promoter_suppressed_by_tier3_routing"):
                t_c = float(student_t.ppf(0.975, df=max(1.0, float(t3["df"]))))
                tier3_forest_rows.append({"clade": out_k, "diff_in_diff_bp": float(t3["diff_in_diff_bp"]), "ci95_low": float(t3["diff_in_diff_bp"] - t_c * float(t3["se_bp"])), "ci95_high": float(t3["diff_in_diff_bp"] + t_c * float(t3["se_bp"])), "scope": f"N={res['n_pairs']}, G={t3['group_size']}"})
            _log(f"  [Obj4-T3 {model_variant}] {out_k:35s} N={res['n_pairs']:4d} G={t3['group_size']:3d} DiD={t3['diff_in_diff_bp']:+.2f}bp t={t3['t_stat']:+.2f} p={t3['p_one_sided']:.4f} plac0={res['placebo1_and_oracle']['exact_zero_passed']}")
        del pdata; gc.collect()

    w_triads = load_wheat_triad_cohort(guard, min_reads_each=15.0)
    if w_triads is not None and w_triads["y_a"].shape[0] >= 20:
        w_ceil = ceilings.get("wheat_triad_u50_ge080_genes") or ceilings.get("wheat_all_dev_promoters_rep1_vs_rep2")
        w_rt = route_from_ceiling(w_ceil) if w_ceil else {"assigned_tier": "TIER_4_STOP_AT_CEILING", "allow_individual_4b": False, "allow_tier3_aggregate": False, "hard_refuse_discovery": True, "sigma_meas_mono_bp": 8.0}
        w_pack = frozen_packs["opisthokonta_4b"]
        w_res = evaluate_wheat_triad_arm(w_triads, beta_frozen=w_pack["beta_raw"], feature_scales=w_pack["feature_scales"], model_variant=model_variant, sigma_meas_bp=w_rt["sigma_meas_mono_bp"], tier_routing=w_rt, n_perm=n_perm, seed=seed + 303)
        w_res["stage1a_routing"] = w_rt
        if not make_plots:
            w_res.pop("_plot_payload", None)
        obj4["P_C01_wheat_ABD_triads"] = w_res
        if w_rt.get("allow_individual_4b", False) and "_raw_delta_g" in w_res:
            pooled_vals.append(w_res["_raw_delta_g"]); pooled_ogs.append(w_res["_raw_ogs"]); pooled_brs.append(np.full(w_res["_raw_delta_g"].size, "P_C01_wheat_ABD_triads", dtype=object))
            se_w = w_res["cluster_se_delta_g"]
            forest_rows.append({"clade": "P_C01_wheat_ABD_triads", "delta_g_evo": se_w["mean"], "ci95_low": se_w["ci95_low"], "ci95_high": se_w["ci95_high"], "scope": "rank2_helmert"})
        del w_triads; gc.collect()

    pooled_obj4 = _pooled_obj4_inference(np.concatenate(pooled_vals), np.concatenate(pooled_ogs), np.concatenate(pooled_brs)) if pooled_vals else None

    # Separate TIER_2 vs TIER_3 Holm-Bonferroni families (ZERO alpha-recycling!)
    holm_t2_p: dict[str, float | None] = {}
    holm_t3_p: dict[str, float | None] = {}
    for arm_k in ("spar_pe_mono", "smik_pe_mono", "crei_invivo_mono", "taes_cs_dev_mono", "mmul_cd4_mono", "mmul_cd4_cut73", "cfam_cd4_mono", "cfam_cd4_cut73", "panu_cd4_mono", "panu_cd4_cut73"):
        rec = obj2.get(arm_k)
        if not rec or "cluster_se" not in rec:
            continue
        tier = str((rec.get("stage1a_routing") or {}).get("assigned_tier", ""))
        if tier in TIER2_TIERS:
            holm_t2_p[f"obj2_{arm_k}"] = float(rec["cluster_se"]["p_one_sided"])
        elif tier == "TIER_3_AGGREGATE_ONLY":
            holm_t3_p[f"obj2_{arm_k}"] = float(rec["cluster_se"]["p_one_sided"])
    holm_t2_p["obj4_pooled_tier2"] = None if pooled_obj4 is None else float(pooled_obj4["panel_restricted_branch_stratified_og_se"]["p_one_sided"])
    for out_k, rec in obj4.items():
        if rec.get("calibration_only"):
            continue
        if rec.get("per_promoter_suppressed_by_tier3_routing") and "tier3_matched_group" in rec:
            holm_t3_p[f"obj4_t3_{out_k}"] = float(rec["tier3_matched_group"]["p_one_sided"])
    holm_t2 = holm_bonferroni_gate(holm_t2_p, alpha_one_sided=0.025)
    holm_t3 = holm_bonferroni_gate(holm_t3_p, alpha_one_sided=0.025)
    plot_records = _render_stipulation_s1_plots(model_variant, obj1, obj2, obj4, forest_rows, tier3_forest_rows, fig_dir) if make_plots else []

    return {
        "model_variant": model_variant, "elapsed_sec": round(time.time() - t0, 2),
        "frozen_out_of_clade_betas": frozen_packs, "chemical_phase_angle_rad_consistency": phase_consistency,
        "objective_1_calibration": _strip_private(obj1), "objective_2_zero_shot_transfer": _strip_private(obj2),
        "objective_4_frame_h_evolutionary": _strip_private(obj4),
        "objective_4_pooled_inference": _strip_private(pooled_obj4),
        "holm_bonferroni_tier2_family": holm_t2, "holm_bonferroni_tier3_family": holm_t3,
        "holm_bonferroni_gate": holm_t2, "stipulation_s1_plots": plot_records,
    }


def _build_stones_throw_comparison(res_m1: Mapping[str, Any], res_m2: Mapping[str, Any]) -> dict[str, Any]:
    """Build direct side-by-side M1 vs M2 comparison table for SANDBOX Stone's Throw decision."""
    rows = []
    for sec, mk in (("objective_1_calibration", "mean_g_nats"), ("objective_2_zero_shot_transfer", "mean_g_nats"), ("objective_4_frame_h_evolutionary", "mean_delta_g_evo")):
        d1, d2 = res_m1.get(sec, {}), res_m2.get(sec, {})
        for k in sorted(set(d1) & set(d2)):
            if mk in d1[k] and mk in d2[k]:
                v1, v2 = float(d1[k][mk]), float(d2[k][mk])
                rows.append({"section": sec, "arm": k, "metric": mk, "m1": round(v1, 6), "m2": round(v2, 6), "delta_m2_minus_m1": round(v2 - v1, 6), "m1_b4_p": d1[k].get("nulls", {}).get("b4_swap_p_one_sided"), "m2_b4_p": d2[k].get("nulls", {}).get("b4_swap_p_one_sided")})
    o1 = [r["delta_m2_minus_m1"] for r in rows if r["section"] == "objective_1_calibration"]
    o2 = [r["delta_m2_minus_m1"] for r in rows if r["section"] == "objective_2_zero_shot_transfer" and not r["arm"].endswith("__4a_diag")]
    o4 = [r["delta_m2_minus_m1"] for r in rows if r["section"] == "objective_4_frame_h_evolutionary"]
    rec = "m2" if (sum(1 for x in o2 if x > 0) >= max(1, len(o2) // 2) and (sum(o1) + sum(o2) + sum(o4)) > 0) else "m1"
    return {
        "rows": rows, "m2_wins_obj1": f"{sum(1 for x in o1 if x > 0)}/{len(o1)}",
        "m2_wins_obj2": f"{sum(1 for x in o2 if x > 0)}/{len(o2)}",
        "m2_wins_obj4": f"{sum(1 for x in o4 if x > 0)}/{len(o4)}",
        "mean_delta_obj1_nats": round(float(np.mean(o1)), 6) if o1 else 0.0,
        "mean_delta_obj2_nats": round(float(np.mean(o2)), 6) if o2 else 0.0,
        "mean_delta_obj4_nats": round(float(np.mean(o4)), 6) if o4 else 0.0,
        "recommended_variant_for_confirmatory_dev": rec,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS Stage-1 P4 DEV Calibration & Discovery Runner")
    parser.add_argument("--mode", choices=("sandbox-smoke", "confirmatory-dev"), default="sandbox-smoke")
    parser.add_argument("--model", choices=("m1", "m2", "both"), default=None)
    parser.add_argument("--n-perm", type=int, default=None)
    parser.add_argument("--seed", type=int, default=20261231)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    args = parser.parse_args(argv)

    t0 = time.time()
    n_perm = int(args.n_perm) if args.n_perm is not None else (30 if args.mode == "sandbox-smoke" else 500)
    model_choice = args.model or ("both" if args.mode == "sandbox-smoke" else "m2")
    out_path = args.out or (DEFAULT_SMOKE_OUT if args.mode == "sandbox-smoke" else DEFAULT_CONF_OUT)
    check_path_allowed(out_path)

    guard, pos_lab_ro, ceilings = SplitGuard(), verify_pos_lab_readonly(strict=True), load_stage1a_ceilings()
    tier4_refusals = _collect_tier4_refusals(ceilings)
    variants = ("m1", "m2") if model_choice == "both" else (model_choice,)
    results_by_variant: dict[str, Any] = {}
    for var in variants:
        results_by_variant[var] = _run_variant_suite(var, ceilings, guard, n_perm=n_perm, seed=args.seed, make_plots=(args.mode == "confirmatory-dev"), fig_dir=args.fig_dir)
        gc.collect()
    stones_throw = _build_stones_throw_comparison(results_by_variant["m1"], results_by_variant["m2"]) if ("m1" in results_by_variant and "m2" in results_by_variant) else None
    payload = {
        "stage": "EXP_T_TSS_STAGE1_P4", "mode": args.mode, "n_perm": n_perm, "seed": int(args.seed),
        "vault_final_sealed": True,
        "pos_lab_readonly_receipt": {"n_files": pos_lab_ro["n_files"], "all_zero_asserts": pos_lab_ro["all_zero_asserts"], "combined_sha256": pos_lab_ro["combined_sha256"]},
        "stage1a_tier4_hard_refusals": tier4_refusals, "variants": results_by_variant,
        "stones_throw_m1_vs_m2": stones_throw,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _log(f"DONE ({args.mode}) in {payload['total_elapsed_sec']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
