#!/usr/bin/env python3
"""Generate clean Pass 18 DEV interim calibration and biology + Stage 2C summary figures."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR = Path(__file__).resolve().parent
S2C_PATH = (
    Path(__file__).resolve().parent.parent
    / "unsupervised_clustering"
    / "results"
    / "stage2c_cluster_dev.json"
)


def main() -> None:
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "figure.titlesize": 12.0,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    q_cal = json.loads((RESULTS_DIR / "pass18_cal_q1_q4_dev.json").read_text(encoding="utf-8"))
    s_cal = json.loads((RESULTS_DIR / "pass18_cal_s2b_dev.json").read_text(encoding="utf-8"))
    bio = json.loads((RESULTS_DIR / "pass18_biology_dev.json").read_text(encoding="utf-8"))
    s2c = json.loads(S2C_PATH.read_text(encoding="utf-8"))

    # =========================================================================
    # Figure 1: Pass 18 Null Calibration, Stage 2B Oracles, Q4 & Stage 2C
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), constrained_layout=True)

    # Panel A: 27-cell Q1 + Stage 2B null FPR@0.05 grid
    ax = axes[0, 0]
    grid_keys = [
        "N15000_mr1", "N15000_mr6", "N15000_mr12",
        "N70000_mr1", "N70000_mr6", "N70000_mr12",
        "N150000_mr1", "N150000_mr6", "N150000_mr12",
    ]
    col_labels = ["15k\nr=1", "15k\nr=6", "15k\nr=12", "70k\nr=1", "70k\nr=6", "70k\nr=12", "150k\nr=1", "150k\nr=6", "150k\nr=12"]
    row_specs = [
        ("Q1 dGC", lambda k: q_cal["q1_null_grid"][k]["delta_gc_core_minus_flank"]["fpr_p05"]),
        ("Q1 dIncoh", lambda k: q_cal["q1_null_grid"][k]["delta_incoh_core_minus_flank"]["fpr_p05"]),
        ("Q1 pCoh", lambda k: q_cal["q1_null_grid"][k]["p_coh_core_minus_flank"]["fpr_p05"]),
        ("Q1 On vs SB", lambda k: q_cal["q1_null_grid"][k]["coh_on_minus_sb_core"]["fpr_p05"]),
        ("S2B Rot CohP", lambda k: s_cal["s2b_null_grid"][k]["rot_coh"]["fpr_p05"]),
        ("S2B Q-Adj", lambda k: s_cal["s2b_null_grid"][k]["incoh_q_comp_adj"]["fpr_p05"]),
        ("S2B Axial 2Phi", lambda k: s_cal["s2b_null_grid"][k]["axial_2phi"]["fpr_p05"]),
        ("S2B Donor Het", lambda k: s_cal["s2b_null_grid"][k]["donor_het"]["fpr_p05"]),
    ]
    mat = np.array([[fn(k) for k in grid_keys] for _, fn in row_specs], dtype=float)
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0.0, vmax=0.14, aspect="auto")
    ax.set_xticks(np.arange(len(col_labels)))
    ax.set_xticklabels(col_labels)
    ax.set_yticks(np.arange(len(row_specs)))
    ax.set_yticklabels([r[0] for r in row_specs])
    for ri in range(mat.shape[0]):
        for ci in range(mat.shape[1]):
            val = mat[ri, ci]
            txt_col = "white" if val > 0.085 else "#111111"
            ax.text(ci, ri, f"{val:.3f}", ha="center", va="center", color=txt_col, fontsize=7.6)
    cbar = fig.colorbar(im, ax=ax, shrink=0.88, pad=0.02)
    cbar.set_label("Null FPR at p <= 0.05 (200 reps)")
    ax.set_title("A. Real-Genome Null FPR across 3 Sample Sizes x 3 Masks")

    # Panel B: Steer 54c Oracles (Dilution, Jitter, 50/50 Opposite Phase)
    ax = axes[0, 1]
    s54_order = [
        ("dilution_0.10", "Dil 0.10"),
        ("dilution_0.25", "Dil 0.25"),
        ("dilution_0.50", "Dil 0.50"),
        ("dilution_1.00", "Dil 1.00"),
        ("jitter_0.00", "Jit 0 bp"),
        ("jitter_2.50", "Jit 2.5 bp"),
        ("jitter_5.25", "Jit 5.25 bp"),
        ("opposite_50_50", "Opp 50/50"),
    ]
    x = np.arange(len(s54_order))
    w = 0.26
    z_coh = [s_cal["steer54c_oracles"][k]["coh_z_mean"] for k, _ in s54_order]
    z_q = [s_cal["steer54c_oracles"][k]["incoh_q_comp_adj_z_mean"] for k, _ in s54_order]
    z_2p = [s_cal["steer54c_oracles"][k]["axial_2phi_z_mean"] for k, _ in s54_order]
    ax.bar(x - w, z_coh, width=w, color="#0072B2", label="Rotational coh Z")
    ax.bar(x, z_q, width=w, color="#009E73", label="Incoherent Q-adj Z")
    ax.bar(x + w, z_2p, width=w, color="#D55E00", label="Axial 2-phi Z")
    ax.axhline(1.96, color="#555555", linestyle="--", linewidth=1.0, label="Z = 1.96 threshold")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in s54_order], rotation=22, ha="right")
    ax.set_ylabel("Mean Z-score across oracle replicates")
    ax.set_title("B. Stage 2B Diagnostic Oracles (Dilution, Jitter & Opposite Phase)")
    ax.legend(loc="upper left", frameon=False)

    # Panel C: Q4 Linker-Shift Identifiability Ladder
    ax = axes[1, 0]
    j_keys_0 = list(q_cal["q4_calibration"]["dyad_jitter_ladder"].keys())
    j_vals = [float(k.split("_")[1]) for k in j_keys_0]
    id_shl0 = [q_cal["q4_calibration"]["dyad_jitter_ladder"][k]["identifiable_rate"] for k in j_keys_0]
    r2_incoh = [q_cal["q4_calibration"]["dyad_jitter_ladder"][k]["r2_incoh_mean"] for k in j_keys_0]
    r2_gc = [q_cal["q4_calibration"]["dyad_jitter_ladder"][k]["r2_gc_mean"] for k in j_keys_0]
    j_keys_36 = list(q_cal["q4_calibration"]["dyad_shl36_5_plus_jitter_ladder"].keys())
    x_36 = [j_vals.index(float(k.split("sigma_")[1])) for k in j_keys_36]
    id_shl36 = [q_cal["q4_calibration"]["dyad_shl36_5_plus_jitter_ladder"][k]["identifiable_rate"] for k in j_keys_36]
    xj = np.arange(len(j_vals))
    ax.plot(xj, id_shl0, "o-", color="#0072B2", linewidth=2.0, label="SHL 0 Identifiable rate")
    ax.plot(x_36, id_shl36, "s--", color="#D55E00", linewidth=2.0, label="SHL +/-36.5 Identifiable rate")
    ax.plot(xj, r2_incoh, "^:", color="#009E73", linewidth=1.7, label="SHL 0 Incoh template R2")
    ax.plot(xj, r2_gc, "d:", color="#CC79A7", linewidth=1.7, label="SHL 0 GC template R2")
    ax.set_xticks(xj)
    ax.set_xticklabels([f"{v:g} bp" for v in j_vals])
    ax.set_xlabel("Positional jitter sigma")
    ax.set_ylabel("Rate or Template R2")
    ax.set_ylim(-0.05, 1.08)
    ax.set_title("C. Q4 Linker-Shift Identifiability vs Positional Jitter")
    ax.legend(loc=(0.30, 0.32), frameon=False)

    # Panel D: Stage 2C Full-Covariance Null Calibration & Positive Oracles (500-kb domains)
    ax = axes[1, 1]
    s2c_items = [
        ("Pure Null\nDonors", s2c["calibration_nulls_20rep"]["pure_random_null"]["donors_false_subgroups_rate"], s2c["calibration_nulls_20rep"]["pure_random_null"]["donors_false_cont_rate"], "Null FP", "Null Non-Unimodal"),
        ("Pure Null\nDomains", s2c["calibration_nulls_20rep"]["pure_random_null"]["domains_false_subgroups_rate"], s2c["calibration_nulls_20rep"]["pure_random_null"]["domains_false_cont_rate"], None, None),
        ("Dyad Null\nDonors", s2c["calibration_nulls_20rep"]["uniform_gse296340_null"]["donors_false_subgroups_rate"], s2c["calibration_nulls_20rep"]["uniform_gse296340_null"]["donors_false_cont_rate"], None, None),
        ("Dyad Null\nDomains", s2c["calibration_nulls_20rep"]["uniform_gse296340_null"]["domains_false_subgroups_rate"], s2c["calibration_nulls_20rep"]["uniform_gse296340_null"]["domains_false_cont_rate"], None, None),
        ("Donor\n50/50 Null", s2c["positive_oracles_10rep"]["donor_50dyad_50null"]["power_k_ge2_replicated"], s2c["positive_oracles_10rep"]["donor_50dyad_50null"]["mean_split_half_ari"], "Oracle Power", "Mean Split-Half ARI"),
        ("Donor\nPh 0/180", s2c["positive_oracles_10rep"]["donor_50ph0_50ph180"]["power_k_ge2_replicated"], s2c["positive_oracles_10rep"]["donor_50ph0_50ph180"]["mean_split_half_ari"], None, None),
        ("Domain\n50/50 Null", s2c["positive_oracles_10rep"]["domain_50dyad_50null"]["power_k_ge2_replicated"], s2c["positive_oracles_10rep"]["domain_50dyad_50null"]["mean_split_half_ari"], None, None),
        ("Domain\nPh 0/180", s2c["positive_oracles_10rep"]["domain_50ph0_50ph180"]["power_k_ge2_replicated"], s2c["positive_oracles_10rep"]["domain_50ph0_50ph180"]["mean_split_half_ari"], None, None),
    ]
    xs = np.arange(len(s2c_items))
    bw = 0.36
    for i, (lbl, v1, v2, _, _) in enumerate(s2c_items):
        is_null = i < 4
        c1 = "#888888" if is_null else "#0072B2"
        c2 = "#E69F00" if is_null else "#009E73"
        l1 = "Null subgroup FP rate" if i == 0 else ("Oracle K>=2 power" if i == 4 else None)
        l2 = "Null continuous-het rate" if i == 0 else ("Mean split-half ARI" if i == 4 else None)
        ax.bar(i - bw / 2, v1, width=bw, color=c1, label=l1)
        ax.bar(i + bw / 2, v2, width=bw, color=c2, label=l2)
        ax.text(i - bw / 2, v1 + 0.02, f"{v1:.2f}", ha="center", va="bottom", fontsize=7.5)
        ax.text(i + bw / 2, v2 + 0.02, f"{v2:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.axvline(3.5, color="#444444", linestyle=":", linewidth=1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels([x[0] for x in s2c_items], fontsize=8.0)
    ax.set_ylim(0.0, 1.18)
    ax.set_ylabel("Rate / Power / ARI")
    ax.set_title("D. Stage 2C Full-Cov GMM Null Calibration & Planted Oracles (500-kb)")
    ax.legend(loc="upper left", ncol=2, frameon=False, fontsize=7.5)

    fig.suptitle("Pass 18 Calibration Summary (hg38 DEV Split Only)")
    p1 = OUT_DIR / "fig_pass18_calibration_grid.png"
    fig.savefig(p1, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 2: Honest DEV Biology & Stage 2C Discoveries
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), constrained_layout=True)

    # Panel A: Honest DEV contrasts (eG4 null vs PRO-seq vs XR-seq)
    ax = axes[0, 0]
    eg4_all_cmp = bio["eg4_vs_pqs"]["all_sites"]["by_mask"]["mr18"]["compare_decomp_pair"]
    eg4_tss_cmp = bio["eg4_vs_pqs"]["tss_gt_2kb"]["by_mask"]["mr18"]["compare_decomp_pair"]
    pro_arms = bio["proseq_analysis"]["arms"]
    xr_dec = bio["xrseq_and_compartments"]["xrseq_decomps"]
    xr_pair = bio["xrseq_and_compartments"]["xrseq_pairs"]

    contrasts = [
        ("eG4 vs PQS All (rotC diff, mr18)", eg4_all_cmp["rot_c_diff"]["z_score"], "#888888"),
        ("eG4 vs PQS >2kb (rotC diff, mr18)", eg4_tss_cmp["rot_c_diff"]["z_score"], "#888888"),
        ("PROseq HS30 Elong (pCoh, mr20)", pro_arms["PROseq_HS30_Elongating"]["mr20"]["q1"]["p_coh_core_minus_flank"]["z_score"], "#0072B2"),
        ("PROseq HS30 Paused (pCoh, mr20)", pro_arms["PROseq_HS30_Paused"]["mr20"]["q1"]["p_coh_core_minus_flank"]["z_score"], "#888888"),
        ("PROseq NHS Elong (pCoh, mr20)", pro_arms["PROseq_NHS_Elongating"]["mr20"]["q1"]["p_coh_core_minus_flank"]["z_score"], "#0072B2"),
        ("PROseq NHS Paused (pCoh, mr20)", pro_arms["PROseq_NHS_Paused"]["mr20"]["q1"]["p_coh_core_minus_flank"]["z_score"], "#888888"),
        ("XRseq CSB GG-NER (Q-adj, mr12)", xr_dec["CSB"]["rot_cancellation"]["incoh_q_comp_adj_z"], "#009E73"),
        ("XRseq WT CPD 1h (Q-adj, mr12)", xr_dec["WT"]["rot_cancellation"]["incoh_q_comp_adj_z"], "#E69F00"),
        ("XRseq XPC TC-NER (Q-adj, mr12)", xr_dec["XPC"]["rot_cancellation"]["incoh_q_comp_adj_z"], "#888888"),
        ("XRseq CSB vs XPC (Q-adj diff)", xr_pair["CSB_vs_XPC"]["compare_decomp_pair"]["incoh_q_comp_adj_diff"]["z_score"], "#D55E00"),
    ]
    yc = np.arange(len(contrasts))[::-1]
    vals_c = [c[1] for c in contrasts]
    cols_c = [c[2] for c in contrasts]
    ax.barh(yc, vals_c, color=cols_c, height=0.68)
    ax.axvline(0.0, color="#222222", linewidth=0.9)
    ax.axvline(1.96, color="#666666", linestyle="--", linewidth=0.9)
    ax.axvline(-1.96, color="#666666", linestyle="--", linewidth=0.9)
    for yv, val in zip(yc, vals_c):
        off = 0.18 if val >= 0 else -0.18
        ha = "left" if val >= 0 else "right"
        ax.text(val + off, yv, f"{val:+.2f}", va="center", ha=ha, fontsize=8.0)
    ax.set_yticks(yc)
    ax.set_yticklabels([c[0] for c in contrasts])
    ax.set_xlim(-7.2, 8.6)
    ax.set_xlabel("Block-permuted / Hajek Z-score")
    ax.set_title("A. Stringent DEV Contrasts: eG4 Null vs PRO-seq & XR-seq")

    # Panel B: SBS17b Exposure Quartiles (Donor I2) & Density Tier Ladder
    ax = axes[0, 1]
    def _tiers3(arm: str) -> list[dict]:
        by_t = {r["tier"]: r for r in bio["sbs17b_analysis"]["tier_bootstraps_and_trend"][arm]["tiers"]}
        return [by_t[t] for t in ("d1", "d2_3", "d4_10")]

    t_s17 = _tiers3("SBS17b")
    t_chm = _tiers3("GSE296340_Chem")
    t_s5 = _tiers3("SBS5")
    xt = np.arange(3)
    tier_lbls = ["Singleton (d=1)", "Mid Density (d=2-3)", "Dense (d=4-10)"]
    for name, tr, col, mk in [
        ("SBS17b", t_s17, "#D55E00", "o-"),
        ("GSE296340 Chem Dyads", t_chm, "#0072B2", "s-"),
        ("SBS5 (flat control)", t_s5, "#666666", "^--"),
    ]:
        ys_m = np.array([r["rot_mean"] for r in tr])
        lo = ys_m - np.array([r["ci95_c_rot"][0] for r in tr])
        hi = np.array([r["ci95_c_rot"][1] for r in tr]) - ys_m
        ax.errorbar(xt, ys_m, yerr=[lo, hi], fmt=mk, color=col, linewidth=2.0, capsize=4, label=name)
    ax.set_xticks(xt)
    ax.set_xticklabels(tier_lbls)
    ax.set_ylabel("Rotational amplitude C-hat (95% block CI)")
    ax.set_title("B. SBS17b vs Chem Dyad Density Gradient & Donor Exposure I2")
    ax.legend(loc="center left", frameon=False)
    # Inset showing SBS17b Q1-Q4 Donor I2%
    ax_in = ax.inset_axes([0.56, 0.28, 0.41, 0.42])
    qs = ["Q1", "Q2", "Q3", "Q4"]
    i2s = [bio["sbs17b_analysis"]["exposure_quartiles"][q]["donor_i2_pct"] for q in qs]
    ax_in.bar(np.arange(4), i2s, color=["#99C5E4", "#569CD6", "#2171B5", "#084594"])
    for qi, v in enumerate(i2s):
        ax_in.text(qi, v + 2.0, f"{v:.0f}%", ha="center", va="bottom", fontsize=7.2)
    ax_in.set_xticks(np.arange(4))
    ax_in.set_xticklabels(qs, fontsize=7.5)
    ax_in.set_ylim(0, 105)
    ax_in.set_ylabel("Donor I2 (%)", fontsize=7.5)
    ax_in.set_title("SBS17b Exposure Quartiles", fontsize=8.0)

    # Panel C: Chem vs MNase Compartments (999 circular shifts >= 5 Mb)
    ax = axes[1, 0]
    cm_d = bio["xrseq_and_compartments"]["chem_vs_mnase_circular_shift_compartments"]
    comp_specs = [
        ("block_gc", "Block GC"),
        ("near_tss", "Near TSS"),
        ("exonic", "Exonic"),
        ("ctcf_bound", "CTCF Bound"),
    ]
    xm = np.arange(len(comp_specs))
    bwm = 0.34
    rho_ch = np.array([cm_d[k]["rho_chem"] for k, _ in comp_specs])
    rho_mn = np.array([cm_d[k]["rho_mnase"] for k, _ in comp_specs])
    ci_ch_lo = rho_ch - np.array([cm_d[k]["ci95_5mb_chem"][0] for k, _ in comp_specs])
    ci_ch_hi = np.array([cm_d[k]["ci95_5mb_chem"][1] for k, _ in comp_specs]) - rho_ch
    ci_mn_lo = rho_mn - np.array([cm_d[k]["ci95_5mb_mnase"][0] for k, _ in comp_specs])
    ci_mn_hi = np.array([cm_d[k]["ci95_5mb_mnase"][1] for k, _ in comp_specs]) - rho_mn
    ax.bar(xm - bwm / 2, rho_ch, yerr=[ci_ch_lo, ci_ch_hi], width=bwm, capsize=3, color="#0072B2", label="GSE296340 Chem Dyads")
    ax.bar(xm + bwm / 2, rho_mn, yerr=[ci_mn_lo, ci_mn_hi], width=bwm, capsize=3, color="#D55E00", label="GSE36979 MNase Dyads")
    ax.axhline(0.0, color="#222222", linewidth=0.9)
    for i, (k, _) in enumerate(comp_specs):
        p_df = cm_d[k]["p_circ_shift_diff"]
        ax.text(i, max(rho_ch[i] + ci_ch_hi[i], 0.0) + 0.008, f"diff p={p_df:.3f}", ha="center", va="bottom", fontsize=7.6)
    ax.set_xticks(xm)
    ax.set_xticklabels([lbl for _, lbl in comp_specs])
    ax.set_ylim(-0.075, 0.098)
    ax.set_ylabel("Spearman rho (95% 5-Mb block CI)")
    ax.set_title("C. Chem vs MNase Compartments (999 Circ Shifts >= 5 Mb)")
    ax.legend(loc="lower right", frameon=False)

    # Panel D: Stage 2C L1/L2 Continuous Heterogeneity Ratios & L3 Spatial CV R2
    ax = axes[1, 1]
    l1_show = [("SBS17b", "L1 SBS17b Donors"), ("SBS17a", "L1 SBS17a Donors"), ("SBS1", "L1 SBS1 Donors"), ("SBS7a", "L1 SBS7a Donors")]
    l2_show = [("GSE296340_Chem_Dyad", "L2 Chem Dyad Domains"), ("GSE36979_MNase_Dyad", "L2 MNase Dyad Domains"), ("SBS17b", "L2 SBS17b Domains"), ("PFV_WT", "L2 PFV WT Domains"), ("UV_CPD_Cell", "L2 UV CPD Domains")]

    rows_d = []
    for k, lbl in l1_show:
        v = s2c["level1_donors_dev"][k]
        col = "#E69F00" if v["cluster_call"] == "CONTINUOUS_HETEROGENEITY" else "#999999"
        rows_d.append((lbl, v["ratio_tau_to_se_k1"], col, "Het (k=1)" if v["cluster_call"] == "CONTINUOUS_HETEROGENEITY" else "Unimodal"))
    for k, lbl in l2_show:
        v = s2c["level2_domains_dev"][k]
        col = "#CC79A7" if v["cluster_call"] == "CONTINUOUS_HETEROGENEITY" else "#999999"
        rows_d.append((lbl, v["ratio_tau_to_se_k1"], col, "Het (k=1)" if v["cluster_call"] == "CONTINUOUS_HETEROGENEITY" else "Unimodal"))
    rows_d.append(("L3 Chem GC NNLS (CV R2)", s2c["level3_nnls_dev"]["GSE296340_Chem_Dyad"]["gc_nnls"]["cv_r2_10fold"], "#0072B2", "CV R2"))
    rows_d.append(("L3 Chem Incoh NNLS (CV R2)", s2c["level3_nnls_dev"]["GSE296340_Chem_Dyad"]["incoh_nnls"]["cv_r2_10fold"], "#0072B2", "CV R2"))
    rows_d.append(("L3 SBS17b Incoh NNLS (CV R2)", s2c["level3_nnls_dev"]["SBS17b"]["incoh_nnls"]["cv_r2_10fold"], "#009E73", "CV R2"))
    rows_d.append(("L3 MNase Incoh NNLS (CV R2)", s2c["level3_nnls_dev"]["GSE36979_MNase_Dyad"]["incoh_nnls"]["cv_r2_10fold"], "#009E73", "CV R2"))

    yd = np.arange(len(rows_d))[::-1]
    vals_d = [r[1] for r in rows_d]
    cols_d = [r[2] for r in rows_d]
    max_vd = max(max(vals_d), 1.0)
    ax.barh(yd, vals_d, color=cols_d, height=0.68)
    ax.axhline(3.5, color="#444444", linestyle=":", linewidth=1.0)
    for yv, (lbl, val, _, tag) in zip(yd, rows_d):
        ax.text(val + 0.02 * max_vd, yv, f"{val:.2f} ({tag})", va="center", ha="left", fontsize=7.5)
    ax.set_yticks(yd)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=8.0)
    ax.set_xlim(0.0, max_vd * 1.32)
    ax.set_xlabel("L1/L2 Variance Ratio tau^2 / mean SE^2  |  L3 10-Fold Spatial CV R2")
    ax.set_title("D. Stage 2C Full-Cov Unsupervised Fits (All k=1) & L3 NNLS CV R2")

    fig.suptitle("Pass 18 DEV Biology Re-Tests & Stage 2C Unsupervised Discovery")
    p2 = OUT_DIR / "fig_pass18_biology_and_stage2c.png"
    fig.savefig(p2, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {p1} and {p2}")


if __name__ == "__main__":
    main()
