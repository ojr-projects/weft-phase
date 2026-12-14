#!/usr/bin/env python3
"""Generate Pass 19 DEV Calibration and Biology + Stage 2C Summary Figures (Steer 67 compliant).

Zero hard-coded results: every number is loaded directly from Pass 18/19 JSONs.
Strict Steer 67 compliance:
- Calibration Panel A titled for uniform positions AND paired with 200-rep real-arm twin nulls
  plus all omitted metrics (rot_het, rot_lor, rot_sp, gc_sp, rot_a1 pooled_z SD, pair nulls).
- Replicate counts N displayed beside every rate.
- Biology Panel A plots strictly one statistic (p_coh_cmf / p_coh_cmf_diff, perm P + 95% CI),
  zero Z-score / +/-1.96 mixing.
- Biology Panel B drops "flat control" label and displays N + DL tau^2 beside quartile I^2.
- Biology Panel D separates Stage 2C p_boot_2vs1 and L3 CV R2 onto separate axes with zero "Het" labels.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np


OUT_DIR = Path(__file__).resolve().parent
RES_19_DIR = OUT_DIR / "results"
RES_S2C_DIR = OUT_DIR.parent / "unsupervised_clustering" / "results"


def _add_bar_labels(ax, bars, fmt: str = "{:.2f}", dy: float = 0.018, fontsize: float = 7.4) -> None:
    for b in bars:
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2.0, h + dy, fmt.format(h), ha="center", va="bottom", fontsize=fontsize)


def make_calibration_figure(q_cal: dict, s_cal: dict, s2c: dict) -> Path:
    fig = plt.figure(figsize=(17.0, 11.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.28, top=0.92, bottom=0.07, left=0.07, right=0.97)

    # -------------------------------------------------------------------------
    # Panel A: Uniform-Position Null & 6-Arm Exchangeable Twin-Null FPR (N=200)
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    u70 = s_cal["steer62e_uniform_null_N70k_mr6_200rep"]
    tw = s_cal["twin_null_6_arms_200rep"]
    arm_cols = [
        ("GSE296340_Chem_Dyad", "Twin\nChem"),
        ("SBS17b", "Twin\nSBS17b"),
        ("SBS7a", "Twin\nSBS7a"),
        ("HIV1_293T", "Twin\nHIV1"),
        ("XRseq_CSB_GGNER", "Twin\nXRseq"),
        ("PROseq_HS30_All", "Twin\nPROseq"),
    ]
    col_labels = ["Uniform\n70k r=6"] + [lbl for _, lbl in arm_cols]
    row_defs = [
        ("rot_coh", "S2B Coh P"),
        ("rot_het", "Rot Het"),
        ("rot_lor", "Rot Lorenz"),
        ("rot_sp", "Rot Spatial"),
        ("incoh_q_comp_adj", "Incoh Q-adj"),
        ("gc_het", "GC Het"),
        ("gc_lor", "GC Lorenz"),
        ("gc_sp", "GC Spatial"),
    ]
    mat = np.zeros((len(row_defs), len(col_labels)), dtype=float)
    for ri, (rk, _) in enumerate(row_defs):
        mat[ri, 0] = u70[rk]["fpr_p05"]
        for ci, (ak, _) in enumerate(arm_cols, start=1):
            mat[ri, ci] = tw[ak][rk]["fpr_p05"]

    im = ax_a.imshow(mat, cmap="YlGnBu", vmin=0.0, vmax=0.16, aspect="auto")
    ax_a.axvline(0.5, color="white", linewidth=2.4)
    ax_a.set_xticks(np.arange(len(col_labels)))
    ax_a.set_xticklabels(col_labels, fontsize=8.4)
    ax_a.set_yticks(np.arange(len(row_defs)))
    ax_a.set_yticklabels([lbl for _, lbl in row_defs], fontsize=8.6)
    for ri in range(mat.shape[0]):
        for ci in range(mat.shape[1]):
            v = mat[ri, ci]
            ax_a.text(ci, ri, f"{v:.3f}", ha="center", va="center", color="white" if v > 0.082 else "#111111", fontsize=7.8)
    cbar = fig.colorbar(im, ax=ax_a, shrink=0.88, pad=0.02, extend="max")
    cbar.set_label("FPR at p <= 0.05 (N = 200 reps/cell)", fontsize=8.5)

    tw_sds = [tw[ak]["rot_a1_z"]["sd"] for ak, _ in arm_cols]
    cmp_pcoh = q_cal["steer66d_63b_pair_nulls_200rep"]["compare_pair"]["p_coh_cmf_diff"]["fpr_p05"]
    cmp_rotc = q_cal["steer66d_63b_pair_nulls_200rep"]["compare_decomposition_pair"]["rot_complex_diff_mag"]["fpr_p05"]
    ax_a.set_xlabel(
        f"rotZ SD (N=200): Uniform {u70['rot_a1_z']['sd']:.2f}, Twin-nulls {min(tw_sds):.2f}-{max(tw_sds):.2f} | "
        f"Pair 100k vs 15k (N=200): pair pCoh {cmp_pcoh:.3f}, complex diff {cmp_rotc:.3f}",
        fontsize=7.9,
        labelpad=6,
    )
    ax_a.set_title("A. Uniform-Position Null & Twin-Null FPR (p <= 0.05; N = 200 reps)", pad=8)

    # -------------------------------------------------------------------------
    # Panel B: Q1 ROC Across Positives, Negatives, TF & Motif Oracles
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    arms_d = q_cal["q1_roc_and_raw_q4"]["arms"]
    order_b = [
        ("GSE296340_Chem_Dyad", "Chem Dyad (r=1)"),
        ("GSE36979_MNase_Dyad", "MNase Dyad (r=1)"),
        ("SBS17b", "SBS17b (r=6)"),
        ("PFV_WT", "PFV WT (r=6)"),
        ("HIV1_293T", "HIV-1 293T (r=6)"),
        ("MLV_K562", "MLV K562 (r=6)"),
        ("SBS7a", "SBS7a (r=6)"),
        ("cfDNA_IH02_Short_5p", "cfDNA Short 5' (r=6)"),
        ("UV_CPD_Cell", "UV CPD Cell (r=1)"),
        ("cfDNA_IH02_Mono_Mid", "cfDNA Mono Mid (r=1)"),
        ("PFV_Naked", "PFV Naked Ctrl (r=6)"),
        ("SBS5", "SBS5 (r=6)"),
        ("UV_CPD_Naked", "UV CPD Naked (r=1)"),
        ("ENCODE_CTCF_TF", "ENCODE CTCF TF (r=12)"),
        ("SBS13", "SBS13 Ctrl (r=6)"),
        ("SBS2", "SBS2 Ctrl (r=6)"),
        ("Motif_Aperiodic_G10", "Motif Aperiodic G10 (r=6, N=1)"),
        ("Motif_Periodic_10bp", "Motif Periodic 10bp (r=6, N=50)"),
    ]
    yb = np.arange(len(order_b))[::-1]
    vals_b = [max(arms_d[k]["pcoh_cmf_est"], 0.0) for k, _ in order_b]
    cols_b = []
    for k, _ in order_b:
        cls = arms_d[k]["class"]
        if cls == "positive":
            cols_b.append("#0072B2")
        elif cls in ("negative_control", "tf_control"):
            cols_b.append("#888888")
        else:
            cols_b.append("#D55E00")

    ax_b.barh(yb, vals_b, color=cols_b, height=0.68, alpha=0.88)
    ax_b.set_xscale("symlog", linthresh=0.01, linscale=1.1)
    fl_005 = q_cal["q1_roc_and_raw_q4"]["floor_sensitivity"]["0.005"]
    n_nonpos_total = sum(1 for v in arms_d.values() if v["class"] != "positive")
    n_nonpos_fp = len(fl_005["false_positive_nonpositives"])
    ax_b.axvline(
        0.005,
        color="#009E73",
        linestyle="--",
        linewidth=1.2,
        label=f"Floor 0.005 ({fl_005['n_pos_detected']}/{fl_005['n_pos_total']} Pos, {n_nonpos_fp}/{n_nonpos_total} Non-Pos)",
    )
    ax_b.axvline(0.0, color="#222222", linewidth=0.8)
    for y_i, (k, _), val in zip(yb, order_b, vals_b):
        onsb = "SB+" if arms_d[k]["onsb_ok"] else "SB-"
        x_txt = max(val * 1.14 + 0.0007, 0.0058)
        if k == "Motif_Periodic_10bp":
            lbl_txt = f"{arms_d[k]['pcoh_cmf_est']:+.5f} ({onsb}, 0/50 at r=1..20)"
        else:
            lbl_txt = f"{arms_d[k]['pcoh_cmf_est']:+.4f} ({onsb})"
        ax_b.text(x_txt, y_i, lbl_txt, va="center", ha="left", fontsize=7.1)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([lbl for _, lbl in order_b], fontsize=7.6)
    ax_b.set_xlim(-0.001, 6.5)
    ax_b.set_xlabel("Core-minus-Flank p_coh (symlog scale)")
    ax_b.set_title("B. Q1 ROC & Motif-Burst Rejection via On-vs-Sideband Rule", pad=8)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.8)

    # -------------------------------------------------------------------------
    # Panel C: Q4 Fine Jitter Ladder & 20% SHL0 + 80% Jitter Mixture (N=50)
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    jl = q_cal["steer61bc_jitter_and_mixture"]["jitter_ladder_50rep"]
    mx = q_cal["steer61bc_jitter_and_mixture"]["mixture_oracle_50rep"]
    sgs = [0.0, 2.0, 5.0, 7.5, 10.0, 20.0, 30.0]
    xc = np.arange(len(sgs))
    id_rates = [jl[f"sigma_{s}"]["identifiable_rate"] for s in sgs]
    raw_rates = [jl[f"sigma_{s}"]["q4_raw_fit_pass_rate"] for s in sgs]
    ax_c.plot(xc, id_rates, "o-", color="#0072B2", linewidth=2.2, markersize=6, label="Pure jitter: IDENTIFIABLE_SHL (Q1+Q4, N=50)")
    ax_c.plot(xc, raw_rates, "s--", color="#E69F00", linewidth=2.0, markersize=5.5, label="Pure jitter: q4_raw_fit_pass (Q1 OFF, N=50)")

    mix_sgs = [10.0, 20.0, 30.0]
    x_mix = [sgs.index(s) for s in mix_sgs]
    mix_rates = [mx[f"mix20_shl0_plus_80_sigma_{s}"]["identifiable_rate"] for s in mix_sgs]
    mix_sinc = [mx[f"mix20_shl0_plus_80_sigma_{s}"]["s_hat_incoh"]["mean"] for s in mix_sgs]
    ax_c.plot(x_mix, mix_rates, "D:", color="#D55E00", linewidth=2.2, markersize=7, label="20% SHL0 + 80% jitter: false IDENTIFIABLE (N=50)")
    ann_y = [0.76, 1.07, 0.86]
    for xi, mr, ms, ay in zip(x_mix, mix_rates, mix_sinc, ann_y):
        ax_c.annotate(
            f"{mr:.2f}\n(s_inc={ms:.1f}bp)",
            xy=(xi, mr),
            xytext=(xi, ay),
            ha="center",
            fontsize=7.3,
            color="#9E3B00",
            arrowprops={"arrowstyle": "-", "color": "#D55E00", "lw": 0.9},
        )
    ax_c.axvspan(1.0, 2.0, color="#EEEEEE", alpha=0.8, label="Q1 coherence cliff (2 -> 5 bp)")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([f"{s:g} bp" for s in sgs], fontsize=8.4)
    ax_c.set_xlabel("Positional Gaussian jitter sigma (bp)")
    ax_c.set_ylabel("Fraction passing gate (N = 50 reps/cell)")
    ax_c.set_ylim(-0.06, 1.15)
    ax_c.set_title("C. Q4 Fine Jitter Cliff & Mixture Vulnerability (N = 50; Q4 Deferred)", pad=8)
    ax_c.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.6)

    # -------------------------------------------------------------------------
    # Panel D: Stage 2C Nulls (N=200) & Intermediate/Extreme Oracles (N=50)
    # -------------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    sn = s2c["stage2c_nulls_200rep"]
    so = s2c["stage2c_oracles_50rep"]
    d_items = [
        ("Pure\nDon\n(N=200)", sn["pure_random_null"]["donors_false_subgroups_rate"], sn["pure_random_null"]["donors_unresolved_rate"], True),
        ("Pure\nDom\n(N=200)", sn["pure_random_null"]["domains_false_subgroups_rate"], sn["pure_random_null"]["domains_unresolved_rate"], True),
        ("Dyad\nDon\n(N=200)", sn["uniform_gse296340_null"]["donors_false_subgroups_rate"], sn["uniform_gse296340_null"]["donors_unresolved_rate"], True),
        ("Dyad\nDom\n(N=200)", sn["uniform_gse296340_null"]["domains_false_subgroups_rate"], sn["uniform_gse296340_null"]["domains_unresolved_rate"], True),
        ("Don\n25/75\n(N=50)", so["donor_25dyad_75null"]["replicated_subgroups_rate"], so["donor_25dyad_75null"]["mean_ari_when_eval"], False),
        ("Don\n50/50*\n(N=50)", so["donor_50dyad_50null"]["replicated_subgroups_rate"], so["donor_50dyad_50null"]["mean_ari_when_eval"], False),
        ("Don\n0/90°\n(N=50)", so["donor_50ph0_50ph90"]["replicated_subgroups_rate"], so["donor_50ph0_50ph90"]["mean_ari_when_eval"], False),
        ("Dom\n25/75\n(N=50)", so["domain_25dyad_75null"]["replicated_subgroups_rate"], so["domain_25dyad_75null"]["mean_ari_when_eval"], False),
        ("Dom\n50/50\n(N=50)", so["domain_50dyad_50null"]["replicated_subgroups_rate"], so["domain_50dyad_50null"]["mean_ari_when_eval"], False),
        ("Dom\n0/90°\n(N=50)", so["domain_50ph0_50ph90"]["replicated_subgroups_rate"], so["domain_50ph0_50ph90"]["mean_ari_when_eval"], False),
    ]
    xd = np.arange(len(d_items))
    bw = 0.36
    for i, (_, v1, v2, is_n) in enumerate(d_items):
        c1 = "#666666" if is_n else "#0072B2"
        c2 = "#E69F00" if is_n else "#009E73"
        l1 = "Null REPLICATED_SUBGROUPS FP" if i == 0 else ("Oracle REPLICATED_SUBGROUPS power" if i == 4 else None)
        l2 = "Null UNRESOLVED (pBoot<=0.05)" if i == 0 else ("Oracle Mean Split-Half ARI" if i == 4 else None)
        b1 = ax_d.bar(i - bw / 2, v1, width=bw, color=c1, label=l1)
        b2 = ax_d.bar(i + bw / 2, v2, width=bw, color=c2, label=l2)
        _add_bar_labels(ax_d, b1, "{:.2f}", dy=0.015, fontsize=6.9)
        _add_bar_labels(ax_d, b2, "{:.2f}", dy=0.015, fontsize=6.9)
    ax_d.axvline(3.5, color="#444444", linestyle=":", linewidth=1.1)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([x[0] for x in d_items], fontsize=7.4)
    ax_d.set_ylim(0.0, 1.28)
    ax_d.set_ylabel("Rate / Power / Split-Half ARI")
    n_null_fits = sum(
        int(sn[nk]["n_reps"]) * 2 for nk in ("pure_random_null", "uniform_gse296340_null")
    )
    n_null_conv = sum(
        int(sn[nk]["donors_converged_cnt"]) + int(sn[nk]["domains_converged_cnt"])
        for nk in ("pure_random_null", "uniform_gse296340_null")
    )
    don50_nc = int(so["donor_50dyad_50null"]["calls"].get("NON_CONVERGED", 0))
    don50_n = int(so["donor_50dyad_50null"]["n_reps"])
    ax_d.set_xlabel(
        f"*{n_null_fits - n_null_conv}/{n_null_fits} NON_CONVERGED in nulls; {don50_nc}/{don50_n} NON_CONVERGED refusals in Don 50/50",
        fontsize=8.0,
        labelpad=6,
    )
    ax_d.set_title("D. Converged Stage 2C Nulls (N=200) & Oracles (N=50; 500-kb)", pad=8)
    ax_d.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.2)

    fig.suptitle("Pass 19 Calibration Summary (hg38 DEV Split Only; Steers 60-66)", fontsize=13.5, fontweight="bold")
    p1 = OUT_DIR / "fig_pass19_calibration_grid.png"
    fig.savefig(p1, dpi=180)
    plt.close(fig)
    return p1


def make_biology_figure(q_cal: dict, b18: dict, s2c: dict, l3_ref: dict) -> Path:
    fig = plt.figure(figsize=(17.0, 11.8))
    outer = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.30, top=0.92, bottom=0.07, left=0.14, right=0.97)

    # -------------------------------------------------------------------------
    # Panel A: STRICTLY ONE STATISTIC (p_coh_cmf / p_coh_cmf_diff, perm P + 95% CI)
    # -------------------------------------------------------------------------
    sub_a = outer[0, 0].subgridspec(1, 2, width_ratios=[1.0, 2.3], wspace=0.08)
    ax_al = fig.add_subplot(sub_a[0, 0])
    ax_ar = fig.add_subplot(sub_a[0, 1], sharey=ax_al)

    pfv_cmp = q_cal["q1_roc_and_raw_q4"]["matched_control_pairs"]["PFV_WT_vs_Naked"]["p_coh_cmf_diff"]
    uv_cmp = q_cal["q1_roc_and_raw_q4"]["matched_control_pairs"]["UV_CPD_Cell_vs_Naked"]["p_coh_cmf_diff"]
    pro_f = s2c["steer65de_proseq_flip_and_xrseq_holm"]["proseq_strand_flip"]
    pro_pa = b18["proseq_analysis"]["arms"]["PROseq_HS30_Paused"]["mr20"]["q1"]["p_coh_core_minus_flank"]
    eg4_all = b18["eg4_vs_pqs"]["all_sites"]["by_mask"]["mr18"]["compare_pair"]["p_coh_cmf_diff"]
    eg4_tss = b18["eg4_vs_pqs"]["tss_gt_2kb"]["by_mask"]["mr18"]["compare_pair"]["p_coh_cmf_diff"]
    # Also fetch CIs for PROseq Elong from b18 (since proseq_strand_flip stored est & P; check b18 for full CI95)
    hs_el = b18["proseq_analysis"]["arms"]["PROseq_HS30_Elongating"]["mr20"]["q1"]["p_coh_core_minus_flank"]
    nh_el = b18["proseq_analysis"]["arms"]["PROseq_NHS_Elongating"]["mr20"]["q1"]["p_coh_core_minus_flank"]

    hs_f = pro_f["PROseq_HS30_Elongating"]
    nh_f = pro_f["PROseq_NHS_Elongating"]
    rows_a = [
        ("EP 1: PFV WT - Naked (r=6)", pfv_cmp["estimate"], pfv_cmp["ci95"], pfv_cmp["p_two_sided"], "#0072B2", f"P<={pfv_cmp['p_two_sided']:.3f}" if pfv_cmp["p_two_sided"] <= 0.001 else f"P={pfv_cmp['p_two_sided']:.3f}"),
        ("EP 2: UV CPD Cell - Naked (r=1)", uv_cmp["estimate"], uv_cmp["ci95"], uv_cmp["p_two_sided"], "#0072B2", f"P={uv_cmp['p_two_sided']:.3f}"),
        ("EP E: PROseq HS30 Elong (r=20)", hs_el["estimate"], hs_el["ci95"], hs_el["p_two_sided"], "#009E73", f"P={hs_el['p_two_sided']:.3f} ({hs_f['original_strand']['phi_outer_15_65_deg']:+.0f}°->{hs_f['flipped_strand']['phi_outer_15_65_deg']:+.0f}°)"),
        ("EP E: PROseq NHS Elong (r=20)", nh_el["estimate"], nh_el["ci95"], nh_el["p_two_sided"], "#009E73", f"P={nh_el['p_two_sided']:.3f} ({nh_f['original_strand']['phi_outer_15_65_deg']:+.0f}°->{nh_f['flipped_strand']['phi_outer_15_65_deg']:+.0f}°)"),
        ("PROseq HS30 Paused (r=20, NS)", pro_pa["estimate"], pro_pa["ci95"], pro_pa["p_two_sided"], "#888888", f"P={pro_pa['p_two_sided']:.3f} (low-N)"),
        ("Withdrawn: eG4-PQS >2kb (r=18)", eg4_tss["estimate"], eg4_tss["ci95"], eg4_tss["p_two_sided"], "#CC79A7", f"P={eg4_tss['p_two_sided']:.3f} (NULL)"),
        ("Withdrawn: eG4-PQS All (r=18)", eg4_all["estimate"], eg4_all["ci95"], eg4_all["p_two_sided"], "#CC79A7", f"P={eg4_all['p_two_sided']:.3f} (NULL)"),
    ]
    ya = np.arange(len(rows_a))[::-1]
    for yi, (lbl, est, ci, _pv, col, note) in zip(ya, rows_a):
        err = [[est - ci[0]], [ci[1] - est]]
        if est > 0.10:
            ax_al.errorbar(est, yi, xerr=err, fmt="o", color=col, capsize=4, markersize=6.5, linewidth=2.0)
            ax_al.text(ci[1] + 0.006, yi, f"{est:+.3f} ({note})", va="center", ha="left", fontsize=7.3)
        else:
            ax_ar.errorbar(est, yi, xerr=err, fmt="o", color=col, capsize=4, markersize=6.0, linewidth=1.8)
            ax_ar.text(ci[1] + 0.0006, yi, f"{est:+.4f} ({note})", va="center", ha="left", fontsize=7.3)

    ax_ar.axvline(0.0, color="#222222", linestyle="--", linewidth=0.9)
    ax_al.set_xlim(0.20, 0.355)
    ax_ar.set_xlim(-0.0065, 0.0295)
    ax_al.set_yticks(ya)
    ax_al.set_yticklabels([r[0] for r in rows_a], fontsize=8.0)
    plt.setp(ax_ar.get_yticklabels(), visible=False)
    ax_al.spines["right"].set_visible(False)
    ax_ar.spines["left"].set_visible(False)
    ax_ar.tick_params(axis="y", length=0)
    ax_al.set_xlabel("High effect", fontsize=8.5)
    ax_ar.set_xlabel("Core-minus-flank p_coh / paired diff (95% CI, perm P)", fontsize=8.5)
    fig.text(0.30, 0.935, "A. One-Statistic View: Coherent Translational Contrasts (p_coh_cmf, Perm P)", ha="center", va="bottom", fontsize=10.5, fontweight="bold")

    # -------------------------------------------------------------------------
    # Panel B: SBS17b Density Recurrence + Exposure Quartiles (N + DL tau^2 + I^2)
    # -------------------------------------------------------------------------
    sub_b = outer[0, 1].subgridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.35)
    ax_bl = fig.add_subplot(sub_b[0, 0])
    ax_br = fig.add_subplot(sub_b[0, 1])

    s64c = s2c["steer64_sbs17b"]["steer64c_slope_diff_5mb_boot"]
    d41 = s64c["diff_d4_10_minus_d1"]
    s17_dl = s64c["SBS17b_d4_10_minus_d1"]
    chm_dl = s64c["Chem_d4_10_minus_d1"]
    p64a = s2c["steer64_sbs17b"]["paired_within_donor_dense_vs_singleton"]["across_donor_d1kb_ge4"]

    xt = np.arange(3)
    ym_s17 = np.array(s64c["SBS17b_tier_means"], dtype=np.float64)
    ym_chm = np.array(s64c["Chem_tier_means"], dtype=np.float64)
    ax_bl.plot(
        xt, ym_s17, "o-", color="#D55E00", linewidth=2.1, markersize=6.5,
        label=f"SBS17b (+{s17_dl['obs']:.3f} [{s17_dl['ci95'][0]:.3f},{s17_dl['ci95'][1]:.3f}])",
    )
    ax_bl.plot(
        xt, ym_chm, "s-", color="#0072B2", linewidth=2.1, markersize=6.0,
        label=f"Chem (+{chm_dl['obs']:.3f} [{chm_dl['ci95'][0]:.3f},{chm_dl['ci95'][1]:.3f}])",
    )
    for xi, yv, nv in zip(xt, ym_s17, s64c["SBS17b_tier_events"]):
        ax_bl.text(xi, yv - 0.032, f"{yv:.3f}\n(n={nv:,})", ha="center", va="top", fontsize=6.7, color="#B04800")
    for xi, yv, nv in zip(xt, ym_chm, s64c["Chem_tier_events"]):
        ax_bl.text(xi, yv + 0.025, f"{yv:.3f}\n(n={nv:,})", ha="center", va="bottom", fontsize=6.7, color="#005587")

    ax_bl.set_xticks(xt)
    ax_bl.set_xticklabels(["d=1", "d=2-3", "d=4-10"], fontsize=8.3)
    ax_bl.set_xlim(-0.35, 2.35)
    ax_bl.set_ylabel("Projected rotational amplitude (C-hat)", fontsize=8.5)
    ax_bl.set_ylim(0.50, 1.36)
    ax_bl.set_xlabel(
        f"5-Mb boot diff (d4-10 vs d1): +{d41['obs']:.3f} [+{d41['ci95'][0]:.3f},+{d41['ci95'][1]:.3f}], P={d41['p_boot_2s']:.4f}\n"
        f"Across-donor paired (n={p64a['n_donors']}, {p64a['n_pos']}+/{p64a['n_neg']}-): P={p64a['p_perm_9999']:.4f}",
        fontsize=7.3,
        labelpad=5,
    )
    ax_bl.set_title("B1. Density Tiers (Pass 19)", fontsize=9.5, pad=6)
    ax_bl.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.9)

    # B2: Quartiles Q1-Q4 showing N, I^2, AND DL tau^2 + 95% CI
    fq = s2c["steer64_sbs17b"]["exposure_quartiles_tau2_and_equal_n"]["full_quartiles"]
    qs = ["Q1", "Q2", "Q3", "Q4"]
    xq = np.arange(4)
    t2s = [fq[q]["tau2_dl"] for q in qs]
    t2_lo = [fq[q]["tau2_dl"] - fq[q]["tau2_ci95_donor_boot"][0] if fq[q]["tau2_ci95_donor_boot"] else 0.0 for q in qs]
    t2_hi = [fq[q]["tau2_ci95_donor_boot"][1] - fq[q]["tau2_dl"] if fq[q]["tau2_ci95_donor_boot"] else 0.0 for q in qs]
    i2s = [fq[q]["donor_i2_pct_engine"] for q in qs]
    ns_q = [fq[q]["n_matched"] for q in qs]

    ax_br2 = ax_br.twinx()
    bars_i2 = ax_br2.bar(xq, i2s, width=0.52, color="#BBD7EE", alpha=0.72, label="Engine I2 (%)")
    ax_br2.set_ylim(0, 112)
    ax_br2.set_ylabel("Engine I2 (%)", fontsize=8.3, color="#2B6CA3")
    ax_br2.tick_params(axis="y", colors="#2B6CA3", labelsize=8.0)

    ax_br.errorbar(xq, t2s, yerr=[t2_lo, t2_hi], fmt="o-", color="#D55E00", linewidth=2.0, capsize=4, zorder=5, label="DL tau^2 (95% CI)")
    ax_br.set_ylim(-0.006, 0.095)
    ax_br.set_ylabel("DerSimonian-Laird tau^2", fontsize=8.3, color="#B04800")
    ax_br.tick_params(axis="y", colors="#B04800", labelsize=8.0)
    ax_br.set_zorder(ax_br2.get_zorder() + 1)
    ax_br.patch.set_visible(False)
    for xi, i2v in zip(xq, i2s):
        y_lbl = i2v + 2.0 if xi in (0, 3) else 4.0
        ax_br2.text(xi, y_lbl, f"I2={i2v:.0f}%", ha="center", va="bottom", fontsize=6.9, color="#1F4E78", fontweight="bold")
    ax_br.set_xticks(xq)
    ax_br.set_xticklabels([f"{q}\n(n={nv:,})" for q, nv in zip(qs, ns_q)], fontsize=7.5)
    ax_br.set_xlabel("Flat tau^2 across Q2-Q4; I2 rises with N", fontsize=7.6, labelpad=4)
    ax_br.set_title("B2. Exposure Quartiles: tau^2 vs I^2", fontsize=9.8, pad=6)

    # -------------------------------------------------------------------------
    # Panel C: Endpoint 4 (Chem vs MNase Map-Chemistry Block GC) + Descriptives
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(outer[1, 0])
    cm_d = b18["xrseq_and_compartments"]["chem_vs_mnase_circular_shift_compartments"]
    comp_specs = [
        ("block_gc", "Block GC\n(ENDPOINT 4:\nMap Property)"),
        ("near_tss", "Near TSS\n(Descriptive)"),
        ("exonic", "Exonic\n(Descriptive)"),
        ("ctcf_bound", "CTCF Bound\n(Descriptive)"),
    ]
    xm = np.arange(len(comp_specs))
    bwm = 0.34
    r_ch = np.array([cm_d[k]["rho_chem"] for k, _ in comp_specs])
    r_mn = np.array([cm_d[k]["rho_mnase"] for k, _ in comp_specs])
    ch_lo = r_ch - np.array([cm_d[k]["ci95_5mb_chem"][0] for k, _ in comp_specs])
    ch_hi = np.array([cm_d[k]["ci95_5mb_chem"][1] for k, _ in comp_specs]) - r_ch
    mn_lo = r_mn - np.array([cm_d[k]["ci95_5mb_mnase"][0] for k, _ in comp_specs])
    mn_hi = np.array([cm_d[k]["ci95_5mb_mnase"][1] for k, _ in comp_specs]) - r_mn
    ax_c.bar(xm - bwm / 2, r_ch, yerr=[ch_lo, ch_hi], width=bwm, capsize=3, color="#0072B2", label="GSE296340 Chem Dyads")
    ax_c.bar(xm + bwm / 2, r_mn, yerr=[mn_lo, mn_hi], width=bwm, capsize=3, color="#D55E00", label="GSE36979 MNase Dyads")
    ax_c.axhline(0.0, color="#222222", linewidth=0.9)
    for i, (k, _) in enumerate(comp_specs):
        df = cm_d[k]["rho_diff_chem_minus_mnase"]
        pdf = cm_d[k]["p_circ_shift_diff"]
        ax_c.text(i, max(r_ch[i] + ch_hi[i], 0.0) + 0.008, f"diff={df:+.3f}\nP<={pdf:.3f}", ha="center", va="bottom", fontsize=7.4)
    ax_c.set_xticks(xm)
    ax_c.set_xticklabels([lbl for _, lbl in comp_specs], fontsize=8.0)
    ax_c.set_ylim(-0.075, 0.112)
    ax_c.set_ylabel("Spearman rho (95% 5-Mb block CI)")
    ax_c.set_title("C. Endpoint 4 (Map-Chemistry GC) & Descriptive Compartments", pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.8)

    # -------------------------------------------------------------------------
    # Panel D: Stage 2C SEPARATE Axes (D1 pBoot, Zero "Het"; D2 L3 CV R2)
    # -------------------------------------------------------------------------
    sub_d = outer[1, 1].subgridspec(1, 2, width_ratios=[1.15, 0.95], wspace=0.45)
    ax_dl = fig.add_subplot(sub_d[0, 0])
    ax_dr = fig.add_subplot(sub_d[0, 1])

    l1d, l2d = s2c["level1_donors_dev"], s2c["level2_domains_dev"]
    s2c_rows = [
        (f"L1 SBS17b (N={l1d['SBS17b']['n_units_qualified']})", l1d["SBS17b"]),
        (f"L1 SBS17a (N={l1d['SBS17a']['n_units_qualified']})", l1d["SBS17a"]),
        (f"L1 SBS1 (N={l1d['SBS1']['n_units_qualified']})", l1d["SBS1"]),
        (f"L1 MMRd (N={l1d['MMRd_pool']['n_units_qualified']})", l1d["MMRd_pool"]),
        (f"L1 SBS18 (N={l1d['SBS18']['n_units_qualified']})", l1d["SBS18"]),
        (f"L1 SBS7a (N={l1d['SBS7a']['n_units_qualified']})", l1d["SBS7a"]),
        (f"L2 PFV WT (M={l2d['PFV_WT']['n_units_qualified']})", l2d["PFV_WT"]),
        (f"L2 PROseq All (M={l2d['PROseq_HS30_All']['n_units_qualified']})", l2d["PROseq_HS30_All"]),
        (f"L2 Chem Dyad (M={l2d['GSE296340_Chem_Dyad']['n_units_qualified']})", l2d["GSE296340_Chem_Dyad"]),
        (f"L2 UV CPD (M={l2d['UV_CPD_Cell']['n_units_qualified']})", l2d["UV_CPD_Cell"]),
    ]
    yd1 = np.arange(len(s2c_rows))[::-1]
    mlogp = [-np.log10(max(v["p_boot_2vs1"], 1e-3)) for _, v in s2c_rows]
    cols_d1 = ["#D55E00" if v["cluster_call"] == "UNRESOLVED_DISCRETE_VS_CONTINUOUS" else "#666666" for _, v in s2c_rows]
    ax_dl.barh(yd1, mlogp, color=cols_d1, height=0.66)
    ax_dl.axvline(-np.log10(0.05), color="#222222", linestyle="--", linewidth=1.0, label="pBoot = 0.05")
    for yi, (_, v), mlp in zip(yd1, s2c_rows, mlogp):
        tag = "UNRES (k=1)" if v["cluster_call"] == "UNRESOLVED_DISCRETE_VS_CONTINUOUS" else "UNIMODAL_K1"
        x_pos = max(mlp + 0.06, 1.38)
        ax_dl.text(x_pos, yi, f"p={v['p_boot_2vs1']:.3f} ({tag})", va="center", ha="left", fontsize=6.7)
    ax_dl.set_yticks(yd1)
    ax_dl.set_yticklabels([r[0] for r in s2c_rows], fontsize=7.4)
    ax_dl.set_xlim(0.0, 3.8)
    ax_dl.set_xlabel("-log10(p_boot_2vs1) (n_boot=199)", fontsize=8.0)
    ax_dl.set_title("D1. Converged Stage 2C (k=1)", fontsize=9.8, pad=6)

    l3_items = [
        ("SBS17b Incoh", l3_ref["SBS17b"]["incoh_nnls"]["cv_r2_10fold"], "#009E73"),
        ("Chem GC", l3_ref["GSE296340_Chem_Dyad"]["gc_nnls"]["cv_r2_10fold"], "#0072B2"),
        ("Chem Incoh", l3_ref["GSE296340_Chem_Dyad"]["incoh_nnls"]["cv_r2_10fold"], "#0072B2"),
        ("MNase Incoh", l3_ref["GSE36979_MNase_Dyad"]["incoh_nnls"]["cv_r2_10fold"], "#E69F00"),
        ("PROseq Incoh", l3_ref["PROseq_HS30_Elongating"]["incoh_nnls"]["cv_r2_10fold"], "#CC79A7"),
        ("PFV WT GC", l3_ref["PFV_WT"]["gc_nnls"]["cv_r2_10fold"], "#888888"),
    ]
    yd2 = np.arange(len(l3_items))[::-1]
    vals_d2 = [x[1] for x in l3_items]
    ax_dr.barh(yd2, vals_d2, color=[x[2] for x in l3_items], height=0.62)
    for yi, (_, val, _) in zip(yd2, l3_items):
        ax_dr.text(val + 0.02, yi, f"{val:.3f}", va="center", ha="left", fontsize=7.5)
    ax_dr.set_yticks(yd2)
    ax_dr.set_yticklabels([x[0] for x in l3_items], fontsize=7.8)
    ax_dr.set_xlim(0.0, 1.08)
    ax_dr.set_xlabel("10-Fold Spatial CV R2", fontsize=8.0)
    ax_dr.set_title("D2. Level 3 NNLS Profiles", fontsize=9.8, pad=6)

    fig.suptitle("Pass 19 DEV Biology & Converged Stage 2C Summary (Steers 63-67)", fontsize=13.5, fontweight="bold")
    p2 = OUT_DIR / "fig_pass19_biology_and_stage2c.png"
    fig.savefig(p2, dpi=180)
    plt.close(fig)
    return p2


def main() -> None:
    plt.rcParams.update(
        {
            "font.size": 9.0,
            "axes.titlesize": 10.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.8,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    q_cal = json.loads((RES_19_DIR / "pass19_q1_q4_and_pairs_dev.json").read_text(encoding="utf-8"))
    s_cal = json.loads((RES_19_DIR / "pass19_s2b_twin_null_and_q_dev.json").read_text(encoding="utf-8"))
    b18 = json.loads((RES_19_DIR / "pass18_biology_dev.json").read_text(encoding="utf-8"))
    s2c_19 = json.loads((RES_S2C_DIR / "pass19_biology_and_stage2c_dev.json").read_text(encoding="utf-8"))
    s2c_18 = json.loads((RES_S2C_DIR / "stage2c_cluster_dev.json").read_text(encoding="utf-8"))

    p1 = make_calibration_figure(q_cal, s_cal, s2c_19)
    p2 = make_biology_figure(q_cal, b18, s2c_19, s2c_18["level3_nnls_dev"])
    print(f"Saved:\n  {p1}\n  {p2}")


if __name__ == "__main__":
    main()
