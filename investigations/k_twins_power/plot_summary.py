#!/usr/bin/env python3
"""Generate publication-grade diagnostic figures from investigation JSONs.

Reads strictly from:
  - investigations/k_twins_power/results/null_calibration.json
  - investigations/k_twins_power/results/oracle_fail_check.json
  - investigations/k_twins_power/results/arms_dev.json
  - investigations/k_twins_power/results/design_power_probes.json
  - investigations/k_twins_power/results/valdev_replication.json

Writes 300-dpi CVD-safe PNGs to:
  - investigations/k_twins_power/figures/fig1_ktwins_gain_and_calibration.png
  - investigations/k_twins_power/figures/fig2_arms_dev_and_valdev.png
  - investigations/k_twins_power/figures/fig3_design_power_waterfall.png
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
RES_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# CVD-safe Okabe-Ito palette
BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
CHARCOAL = "#333333"
GREY = "#888888"
LIGHT_GREY = "#E5E5E5"

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def load_all_results() -> dict[str, dict]:
    return {
        "null": json.loads((RES_DIR / "null_calibration.json").read_text()),
        "oracle": json.loads((RES_DIR / "oracle_fail_check.json").read_text()),
        "dev": json.loads((RES_DIR / "arms_dev.json").read_text()),
        "probes": json.loads((RES_DIR / "design_power_probes.json").read_text()),
        "val": json.loads((RES_DIR / "valdev_replication.json").read_text()),
    }


def make_fig1(data: dict[str, dict]) -> Path:
    nc = data["null"]
    oc = data["oracle"]["checks"]
    dev_arms = data["dev"]["arms"]
    val_arms = data["val"]["arms"]

    passing_nont1 = [
        "PFV_Cellular_WT_hg38",
        "MLV_K562_WT",
        "UV_CPD_Cellular_GSE119249",
        "UV_CPD_GM12878_GSE98025",
        "cfDNA_Short_100_150_5pEnd",
        "1000G_chr22_Rare_AC2_5_nonCpG",
        "1000G_chr22_AC1_nonCpG",
    ]
    k_labels = ["1", "2", "4", "8", "all"]
    x_pos = np.arange(len(k_labels))

    def collect_gains(arms_dict: dict, arm_names: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        snr_m, ci_inv_m, theo_m = [], [], []
        for a in arm_names:
            aa = a
            if a.startswith("1000G_chr22_") and a not in arms_dict:
                aa = a.replace("chr22", "chr18")
            if aa not in arms_dict or "1" not in arms_dict[aa]["by_K"]:
                continue
            row_s, row_c, row_t = [], [], []
            for kl in k_labels:
                bk = arms_dict[aa]["by_K"][kl]
                ch = bk["channels"]["rank12"]
                row_s.append(float(ch["emp_snr_gain_vs_1"]))
                row_c.append(1.0 / max(float(ch["emp_ci_width_ratio_vs_1"]), 1e-6))
                row_t.append(float(bk["theo_snr_gain_vs_1"]))
            snr_m.append(row_s)
            ci_inv_m.append(row_c)
            theo_m.append(row_t)
        return np.asarray(snr_m), np.asarray(ci_inv_m), np.asarray(theo_m)

    dev_s, dev_c, dev_t = collect_gains(dev_arms, passing_nont1)
    val_s, val_c, val_t = collect_gains(val_arms, passing_nont1)

    fig, axes = plt.subplots(1, 3, figsize=(18.5, 5.4))
    fig.subplots_adjust(wspace=0.52, left=0.045, right=0.985, bottom=0.16, top=0.88)

    # Panel A: Empirical Gain vs Theoretical Ceiling
    ax = axes[0]
    ideal_k = np.array([1.0, 2.0, 4.0, 8.0, 1000.0])
    ideal_ceil = np.sqrt(2.0 / (1.0 + 1.0 / ideal_k))
    ax.plot(x_pos, ideal_ceil, linestyle=":", color=GREY, lw=1.4, label=r"Ideal $K_{\mathrm{eff}}=\infty$ ($\sqrt{2}$)")
    ax.plot(
        x_pos, np.median(dev_t, axis=0), "--o", color=CHARCOAL, ms=4.5, lw=1.4,
        label=r"Realized $K_{\mathrm{eff}}$ ceiling $\sqrt{2/(1+\mathbb{E}[1/K_i])}$",
    )

    dev_med = np.median(dev_s, axis=0)
    dev_q25, dev_q75 = np.percentile(dev_s, 25, axis=0), np.percentile(dev_s, 75, axis=0)
    ax.fill_between(x_pos, dev_q25, dev_q75, color=BLUE, alpha=0.16)
    ax.plot(x_pos, dev_med, "-s", color=BLUE, lw=2.0, ms=5.5, label="DEV median SNR gain (IQR)")

    val_med = np.median(val_s, axis=0)
    ax.plot(x_pos, val_med, "-D", color=GREEN, lw=1.8, ms=5.0, label="VAL_DEV median SNR gain")

    ci_med = np.median(dev_c, axis=0)
    ax.plot(x_pos, ci_med, "-.^", color=VERMILION, lw=1.5, ms=5.0, label="DEV inverse phase-CI width (1/ratio)")

    ax.annotate(
        f"1:8 SNR: {dev_med[3]:.2f}x DEV / {val_med[3]:.2f}x VAL\n({(dev_med[3]-1)/(np.median(dev_t,axis=0)[3]-1)*100:.0f}% of ceiling)",
        xy=(3, dev_med[3]), xytext=(1.55, 1.40),
        arrowprops=dict(arrowstyle="->", color=CHARCOAL, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="#F7F9FB", ec=BLUE, lw=0.8),
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["1:1", "1:2", "1:4", "1:8", "1:all"])
    ax.set_xlabel("Matched local 3-mer twins per event ($K$)")
    ax.set_ylabel("Fold gain relative to 1:1 baseline")
    ax.set_ylim(0.95, 1.49)
    ax.grid(axis="y", color=LIGHT_GREY, lw=0.7)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.set_title("A. Empirical SNR & CI Gain vs. Theoretical Ceiling")

    # Panel B: Twin-Overlap Autocorrelation rho(Delta)
    ax = axes[1]
    rho_m5 = np.asarray(nc["twin_overlap_correlation"]["M5"]["rho_complex_1_to_250"], dtype=float)
    rho_m12 = np.asarray(nc["twin_overlap_correlation"]["M12"]["rho_complex_1_to_250"], dtype=float)
    lags = np.arange(1, rho_m5.size + 1)
    ax.axvspan(200, 250, color=GREEN, alpha=0.13, label="Twin pool entry [200, 500] bp")
    ax.axhline(0.0, color=CHARCOAL, lw=0.8)
    ax.axvline(200, color=GREEN, ls="--", lw=1.2)
    ax.plot(lags, rho_m5, color=BLUE, lw=1.2, alpha=0.9, label=f"M=5 bp (mean |rho|[200..500]={nc['twin_overlap_correlation']['M5']['mean_abs_rho_200_to_500']:.3f})")
    ax.plot(lags, rho_m12, color=ORANGE, lw=1.1, alpha=0.85, label=f"M=12 bp (mean |rho|[200..500]={nc['twin_overlap_correlation']['M12']['mean_abs_rho_200_to_500']:.3f})")
    ax.annotate(
        f"10.3 bp ringing inside core\nlag 5 = {rho_m5[4]:+.2f}, lag 10 = {rho_m5[9]:+.2f}",
        xy=(15, -0.80), xytext=(55, -0.82),
        arrowprops=dict(arrowstyle="->", color=CHARCOAL, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GREY, lw=0.8),
    )
    ax.annotate(
        f"Control band mean\nsigned rho = {nc['twin_overlap_correlation']['M5']['mean_rho_200_to_500']:+.5f}",
        xy=(212, 0.04), xytext=(125, 0.36),
        arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.0),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="#F2FBF7", ec=GREEN, lw=0.8),
    )
    ax.set_xlabel("Center separation |Δ| (bp)")
    ax.set_ylabel("Complex residual autocorrelation rho(Δ)")
    ax.set_xlim(0, 255)
    ax.set_ylim(-1.05, 1.30)
    ax.grid(axis="y", color=LIGHT_GREY, lw=0.7)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.6)
    ax.set_title("B. Real-Genome Window Overlap Autocorrelation")

    # Panel C: Real-Genome Null Calibration & Oracle-Fail
    ax = axes[2]
    cal_rows = [
        ("A1: Macroblock M=5 (200r)", nc["designs"]["A1_macroblock_M5_200_500_200reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["A1_macroblock_M5_200_500_200reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("B1: Donor D=120 (200r)", nc["designs"]["B1_donor_D120_M5_200_500_200reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["B1_donor_D120_M5_200_500_200reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("B2: Small Donor D=25 (200r)", nc["designs"]["B2_donor_small_D25_M5_200_500_200reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["B2_donor_small_D25_M5_200_500_200reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("A2: Macroblock M=12 (200r)", nc["designs"]["A2_macroblock_M12_200_500_200reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["A2_macroblock_M12_200_500_200reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("D1: Spaced 150bp (400r)", oc["D1_spaced150_400reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], oc["D1_spaced150_400reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("D2: Band [200,1500] (200r)", nc["designs"]["D2_spaced150_M5_200_1500_200reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["D2_spaced150_M5_200_1500_200reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("C2: CpG [200,1500] (100r)", nc["designs"]["C2_cpg_equal_200_1500_100reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], nc["designs"]["C2_cpg_equal_200_1500_100reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("Oracle: Unmasked 20k/rep", oc["oracle_fail_unmasked_highN_20reps"]["by_K"]["1"]["reject_rate_pFWER_le_005"], oc["oracle_fail_unmasked_highN_20reps"]["by_K"]["8"]["reject_rate_pFWER_le_005"]),
        ("Oracle: Stride-10 Naive", oc["oracle_fail_overlapping_stride10_naive"]["1"]["reject_rate_pFWER_le_005"], oc["oracle_fail_overlapping_stride10_naive"]["8"]["reject_rate_pFWER_le_005"]),
    ]
    y_pos = np.arange(len(cal_rows))[::-1]
    h = 0.35
    r1_vals = [r[1] for r in cal_rows]
    r8_vals = [r[2] for r in cal_rows]
    ax.axvspan(0.02, 0.08, color=GREEN, alpha=0.10, label="95% CI (200r at 0.05)")
    ax.axvline(0.05, color=CHARCOAL, ls="--", lw=1.1, label="Nominal alpha=0.05")
    ax.barh(y_pos + h / 2, r1_vals, height=h, color=GREY, alpha=0.85, label="1:1 baseline")
    bars8 = ax.barh(
        y_pos - h / 2, r8_vals, height=h,
        color=[VERMILION if "Oracle" in r[0] else BLUE for r in cal_rows],
        label="1:8 K-twins (blue=cal, red=oracle-fail)",
    )
    for yi, v1, v8 in zip(y_pos, r1_vals, r8_vals):
        ax.text(max(v1, v8) + 0.015, yi, f"{v1:.3f} / {v8:.3f}", va="center", fontsize=7.6, color=CHARCOAL)
    ax.axhline(1.5, color=VERMILION, ls=":", lw=1.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in cal_rows], fontsize=8.0)
    ax.set_xlabel("Empirical rejection rate (p_FWER <= 0.05)")
    ax.set_xlim(0.0, 0.80)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.6)
    ax.set_title("C. Real-Genome Null Calibration & Oracle-Fail Checks")

    out_p = FIG_DIR / "fig1_ktwins_gain_and_calibration.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_p


def make_fig2(data: dict[str, dict]) -> Path:
    dev = data["dev"]
    val = data["val"]

    # Curated ordering covering passing, retired/failed (Track 1, 2, 4), Track 3 TFs, and negative/naked controls
    arm_rows = [
        # (key_dev, key_val, label, kind)
        ("PFV_Cellular_WT_hg38", "PFV_Cellular_WT_hg38", "PFV Cellular (T2 pass)", "arms"),
        ("MLV_K562_WT", "MLV_K562_WT", "MLV K562 (T2 pass)", "arms"),
        ("UV_CPD_Cellular_GSE119249", "UV_CPD_Cellular_GSE119249", "UV CPD Cell (T4 pass)", "arms"),
        ("cfDNA_Short_100_150_5pEnd", "cfDNA_Short_100_150_5pEnd", "cfDNA Short (T4 pass)", "arms"),
        ("SBS17b", "SBS17b", "SBS17b (T1 pass)", "arms"),
        ("SBS1", "SBS1", "SBS1 (T1 pass)", "arms"),
        ("1000G_chr22_Rare_AC2_5_nonCpG", "1000G_chr18_Rare_AC2_5_nonCpG", "1000G Rare nonCpG (pass)", "arms"),
        ("SBS5", "SBS5", "SBS5 (T1 ret. Tier-2)", "arms"),
        ("SBS40", "SBS40", "SBS40 (T1 ret. Tier-2)", "arms"),
        ("SBS4_LungNonPCAWG", "SBS4_LungNonPCAWG", "SBS4 Lung (T1 ret. Tier-2)", "arms"),
        ("cfDNA_Mono_160_175_Midpoint", "cfDNA_Mono_160_175_Midpoint", "cfDNA Mono (T4 RESCUED)", "arms"),
        ("1000G_chr22_Common_AF5pct_nonCpG", "1000G_chr18_Common_AF5pct_nonCpG", "1000G Common nonCpG (RESCUED)", "arms"),
        ("1000G_chr22_Rare_AC2_5_CpG", "1000G_chr18_Rare_AC2_5_CpG", "1000G Rare CpG (band rescue)", "arms"),
        ("piggyBat_WT_HCT116_hg38", "piggyBat_WT_HCT116_hg38", "piggyBat WT (no VAL rep.)", "arms"),
        ("HIV1_293T_WT", "HIV1_293T_WT", "HIV1 293T (broadband fail)", "arms"),
        ("FOXA1", "FOXA1", "TFBS FOXA1 (T3 pass)", "t3"),
        ("SPI1", "SPI1", "TFBS SPI1 (T3 pass)", "t3"),
        ("GATA3", "GATA3", "TFBS GATA3 (no VAL rep.)", "t3"),
        ("PFV_InVitro_NakedDNA_hg38", "PFV_InVitro_NakedDNA_hg38", "PFV Naked (neg ctrl)", "arms"),
        ("UV_CPD_NakedDNA_GSE119249", "UV_CPD_NakedDNA_GSE119249", "UV CPD Naked (neg ctrl)", "arms"),
        ("SBS2", "SBS2", "SBS2 APOBEC (neg ctrl)", "arms"),
        ("SBS13", "SBS13", "SBS13 APOBEC (neg ctrl)", "arms"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(15.5, 9.2), sharey=True)
    fig.subplots_adjust(wspace=0.10, left=0.22, right=0.98, top=0.91, bottom=0.08)

    y_pos = np.arange(len(arm_rows))[::-1]

    def get_pair(src: dict, key: str, kind: str) -> tuple[float, float, float, float]:
        d = src["arms"][key] if kind == "arms" else src["track3_tfs_pwm_matched"][key]
        r1 = d["by_K"]["1"]["channels"]["rank12"]
        r8 = d["by_K"]["8"]["channels"]["rank12"]
        return float(r1["snr_z_f0"]), float(r8["snr_z_f0"]), float(r1["R_nb"]), float(r8["R_nb"])

    # Panel A: SNR (z_f0)
    ax0, ax1 = axes
    for i, (kd, kv, lbl, kind) in enumerate(arm_rows):
        y = y_pos[i]
        zd1, zd8, rd1, rd8 = get_pair(dev, kd, kind)
        zv1, zv8, rv1, rv8 = get_pair(val, kv, kind)

        # DEV on y + 0.16, VAL_DEV on y - 0.16
        ax0.plot([zd1, zd8], [y + 0.16, y + 0.16], color=BLUE, lw=1.6, alpha=0.8)
        ax0.scatter([zd1], [y + 0.16], facecolors="white", edgecolors=BLUE, s=42, zorder=4, lw=1.4, label="DEV 1:1" if i == 0 else None)
        ax0.scatter([zd8], [y + 0.16], color=BLUE, marker=">", s=48, zorder=5, label="DEV 1:8" if i == 0 else None)

        ax0.plot([zv1, zv8], [y - 0.16, y - 0.16], color=VERMILION, lw=1.6, alpha=0.8)
        ax0.scatter([zv1], [y - 0.16], facecolors="white", edgecolors=VERMILION, s=42, zorder=4, lw=1.4, label="VAL_DEV 1:1" if i == 0 else None)
        ax0.scatter([zv8], [y - 0.16], color=VERMILION, marker=">", s=48, zorder=5, label="VAL_DEV 1:8" if i == 0 else None)

        ax1.plot([rd1, rd8], [y + 0.16, y + 0.16], color=BLUE, lw=1.6, alpha=0.8)
        ax1.scatter([rd1], [y + 0.16], facecolors="white", edgecolors=BLUE, s=42, zorder=4, lw=1.4)
        ax1.scatter([rd8], [y + 0.16], color=BLUE, marker=">", s=48, zorder=5)

        ax1.plot([rv1, rv8], [y - 0.16, y - 0.16], color=VERMILION, lw=1.6, alpha=0.8)
        ax1.scatter([rv1], [y - 0.16], facecolors="white", edgecolors=VERMILION, s=42, zorder=4, lw=1.4)
        ax1.scatter([rv8], [y - 0.16], color=VERMILION, marker=">", s=48, zorder=5)

    # Category dividers: after index 6 (passing->retired/failed), 14 (->TFBS), 17 (->neg ctrl)
    for sep_idx in (6, 14, 17):
        ys = (y_pos[sep_idx] + y_pos[sep_idx + 1]) / 2.0
        for ax in axes:
            ax.axhline(ys, color=GREY, ls="--", lw=0.9, alpha=0.7)

    ax0.axvline(2.0, color=CHARCOAL, ls=":", lw=1.0, alpha=0.6)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels([r[2] for r in arm_rows], fontsize=8.5)
    ax0.set_xlabel("Peak-frequency SNR at 10.3 bp (z_f0)")
    ax0.set_xlim(-0.5, 40.0)
    ax0.grid(axis="x", color=LIGHT_GREY, lw=0.7)
    ax0.legend(loc="lower right", frameon=True, framealpha=0.95)
    ax0.set_title("A. Matched Event Set SNR (1:1 -> 1:8)")

    ax1.axvline(1.5, color=GREEN, ls=":", lw=1.2, label="Narrowband gate R_nb >= 1.5")
    ax1.set_xlabel("Narrowband spectral enrichment R_nb")
    ax1.set_xlim(-0.3, 26.5)
    ax1.grid(axis="x", color=LIGHT_GREY, lw=0.7)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95)
    ax1.set_title("B. Narrowband Enrichment R_nb (1:1 -> 1:8)")

    fig.suptitle("Out-of-Sample DEV & VAL_DEV Arm Benchmark: 1:1 Baseline vs. 1:8 K-Twins (Identical Events)", fontsize=12, fontweight="bold", y=0.965)
    out_p = FIG_DIR / "fig2_arms_dev_and_valdev.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_p


def make_fig3(data: dict[str, dict]) -> Path:
    probes = data["probes"]
    val = data["val"]

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.2))
    fig.subplots_adjust(hspace=0.36, wspace=0.25, left=0.07, right=0.98, top=0.92, bottom=0.08)

    # Panel A: Power Waterfall on DEV (Probe A + Probe E DL-IVW)
    ax = axes[0, 0]
    pa = probes["probe_A_uncapping"]
    pe = probes["probe_E_donor_weighting"]["arms"]
    wf_arms = [
        ("UV CPD Cell", pa["UV_CPD_Cellular_GSE119249"]["cap_1to1"]["snr_z_f0"], pa["UV_CPD_Cellular_GSE119249"]["cap_1to8"]["snr_z_f0"], pa["UV_CPD_Cellular_GSE119249"]["uncap_1to8"]["snr_z_f0"]),
        ("cfDNA Short", pa["cfDNA_Short_100_150_5pEnd"]["cap_1to1"]["snr_z_f0"], pa["cfDNA_Short_100_150_5pEnd"]["cap_1to8"]["snr_z_f0"], pa["cfDNA_Short_100_150_5pEnd"]["uncap_1to8"]["snr_z_f0"]),
        ("SBS5 (Tier-2)", pa["SBS5"]["cap_1to1"]["snr_z_f0"], pa["SBS5"]["cap_1to8"]["snr_z_f0"], pa["SBS5"]["uncap_1to8"]["snr_z_f0"]),
        ("cfDNA Mono", pa["cfDNA_Mono_160_175_Midpoint"]["cap_1to1"]["snr_z_f0"], pa["cfDNA_Mono_160_175_Midpoint"]["cap_1to8"]["snr_z_f0"], pa["cfDNA_Mono_160_175_Midpoint"]["uncap_1to8"]["snr_z_f0"]),
        ("SBS40 (Tier-2)", pa["SBS40"]["cap_1to1"]["snr_z_f0"], pa["SBS40"]["cap_1to8"]["snr_z_f0"], pa["SBS40"]["uncap_1to8"]["snr_z_f0"]),
        ("SBS17b (DL-IVW)", data["dev"]["arms"]["SBS17b"]["by_K"]["1"]["channels"]["rank12"]["snr_z_f0"], pe["SBS17b"]["schemes"]["event_n_d"]["snr_z_f0"], pe["SBS17b"]["schemes"]["dl_ivw"]["snr_z_f0"]),
    ]
    xp = np.arange(len(wf_arms))
    w = 0.25
    b1 = [r[1] for r in wf_arms]
    b2 = [r[2] for r in wf_arms]
    b3 = [r[3] for r in wf_arms]
    ax.bar(xp - w, b1, width=w, color=GREY, label="1:1 capped baseline")
    ax.bar(xp, b2, width=w, color=BLUE, label="1:8 K-twins (capped / event-wt)")
    ax.bar(xp + w, b3, width=w, color=GREEN, label="1:8 uncapped (or +DL-IVW on SBS17b)")
    for i, r in enumerate(wf_arms):
        ax.text(i + w, r[3] + 0.8, f"{r[3]/r[1]:.2f}x", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=CHARCOAL)
    ax.set_xticks(xp)
    ax.set_xticklabels([r[0] for r in wf_arms], rotation=18, ha="right")
    ax.set_ylabel("SNR at 10.3 bp (z_f0)")
    ax.set_ylim(0, 56)
    ax.grid(axis="y", color=LIGHT_GREY, lw=0.7)
    ax.legend(loc="upper right", frameon=True)
    ax.set_title("A. Cumulative Tool Power Waterfall (DEV, 14.4x faster DSP)")

    # Panel B: Out-of-sample VAL_DEV Combined v2 Preset & DL-IVW (Signal vs Negative Ctrls)
    ax = axes[0, 1]
    v2 = val["combined_v2_preset"]
    dl = val["track1_dl_ivw"]
    v2_rows = [
        ("UV CPD Cell (537k)", v2["UV_CPD_Cellular_GSE119249"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("PFV Cellular (20k)", v2["PFV_Cellular_WT_hg38"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("cfDNA Short (239k)", v2["cfDNA_Short_100_150_5pEnd"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("SBS17b +DL (110k)", dl["SBS17b"]["dl_ivw_rank12"]["snr_z_f0"], True),
        ("SBS5 +DL (440k)", dl["SBS5"]["dl_ivw_rank12"]["snr_z_f0"], True),
        ("cfDNA Mono (186k)", v2["cfDNA_Mono_160_175_Midpoint"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("1000G Rare CpG (27k)", v2["1000G_chr18_Rare_AC2_5_CpG"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("1000G Com nonCpG (42k)", v2["1000G_chr18_Common_AF5pct_nonCpG"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], True),
        ("PFV Naked Neg (264k)", v2["PFV_InVitro_NakedDNA_hg38"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], False),
        ("SBS13 Neg (50k)", dl["SBS13"]["dl_ivw_rank12"]["snr_z_f0"], False),
        ("SBS2 Neg (50k)", dl["SBS2"]["dl_ivw_rank12"]["snr_z_f0"], False),
        ("UV CPD Naked Neg (512k)", v2["UV_CPD_NakedDNA_GSE119249"]["by_K"]["8"]["channels"]["rank12"]["snr_z_f0"], False),
    ]
    yp = np.arange(len(v2_rows))[::-1]
    vals = [r[1] for r in v2_rows]
    cols = [BLUE if r[2] else VERMILION for r in v2_rows]
    ax.barh(yp, vals, color=cols, height=0.68)
    ax.axhline(3.5, color=GREY, ls="--", lw=1.0)
    for yi, val_z, is_pos in zip(yp, vals, [r[2] for r in v2_rows]):
        ax.text(val_z + 0.6, yi, f"z={val_z:.2f}", va="center", fontsize=7.8, color=CHARCOAL if is_pos else VERMILION)
    ax.set_yticks(yp)
    ax.set_yticklabels([r[0] for r in v2_rows], fontsize=8.0)
    ax.set_xlabel("SNR at 10.3 bp (z_f0)")
    ax.set_xlim(0, 42)
    ax.grid(axis="x", color=LIGHT_GREY, lw=0.7)
    ax.set_title("B. VAL_DEV v2 Preset (1:8 Uncapped [200,1500] + DL-IVW)")

    # Panel C: HIV1 Biological Broadband Diagnosis (Probe D)
    ax = axes[1, 0]
    pd_hiv = probes["probe_D_hiv1_broadband"]["HIV1_293T_WT"]
    cfg_keys = ["unmatched_1to1_deg2", "3mer_1to8_deg2", "3mer_1to8_deg3", "3mer_1to8_deg4", "3mer_1to8_band250_deg2"]
    cfg_lbls = ["Unmatched\n1:1 deg2", "3-mer\n1:8 deg2", "3-mer\n1:8 deg3", "3-mer\n1:8 deg4", "3-mer 1:8\n[200,250]"]
    xc = np.arange(len(cfg_keys))
    wc = 0.25
    m_on = [pd_hiv[k]["max_ON"] for k in cfg_keys]
    m_hi = [pd_hiv[k]["max_SB_7p5_9p0"] for k in cfg_keys]
    m_lo = [pd_hiv[k]["max_SB_11p5_13p5"] for k in cfg_keys]
    ax.bar(xc - wc, m_on, width=wc, color=BLUE, label="On-band max [9.5, 11.2] bp")
    ax.bar(xc, m_hi, width=wc, color=ORANGE, label="High-freq sideband [7.5, 9.0] bp")
    ax.bar(xc + wc, m_lo, width=wc, color=GREY, label="Low-freq sideband [11.5, 13.5] bp")
    for i, k in enumerate(cfg_keys):
        ax.text(i, m_on[i] + 0.004, f"R={pd_hiv[k]['R_nb']:.2f}", ha="center", fontsize=7.8, fontweight="bold")
    ax.set_xticks(xc)
    ax.set_xticklabels(cfg_lbls)
    ax.set_ylabel("Spectral power S1(f)")
    ax.set_ylim(0, 0.150)
    ax.grid(axis="y", color=LIGHT_GREY, lw=0.7)
    ax.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.8)
    ax.set_title("C. HIV1 293T Broadband Persistence Across Nulls & Detrending")

    # Panel D: Taper Oracle R_nb (Probe C) + D_min Thinning (Probe F)
    ax = axes[1, 1]
    pc = probes["probe_C_tapers_and_envelope"]["synthetic_oracle"]
    t_names = ["dpss_nw1.0", "dpss_nw0.6", "emp_dyad_env", "boxcar", "tukey_0.2"]
    t_lbls = ["DPSS NW=1.0\n(default)", "DPSS\nNW=0.6", "Emp. Dyad\nEnvelope", "Boxcar\n(untapered)", "Tukey\n0.2"]
    xt = np.arange(len(t_names))
    r_vals = [pc[k]["Rnb_10.3bp"] for k in t_names]
    bars = ax.bar(xt, r_vals, width=0.55, color=[BLUE] + [GREY] * 4)
    for xi, rv in zip(xt, r_vals):
        ax.text(xi, rv + 0.8, f"{rv:.1f}", ha="center", fontsize=8.0, fontweight="bold")
    # Small inset box summarizing Probe F (D_min=150) & Probe B (band [200,1500])
    pf_mlv = probes["probe_F_thinning_floor"]["dense_arms"]["MLV_K562_WT"]
    pf_n = probes["probe_F_thinning_floor"]["null_calibration_100reps"]
    pb_cpg = probes["probe_B_band_and_ivw"]["1000G_chr22_Rare_AC2_5_CpG"]
    note_txt = (
        "Design Decisions (Probes B, C, E, F):\n"
        f"- Keep DPSS NW=1.0 (2.0x higher oracle R_nb than NW=0.6)\n"
        f"- D_min=150 bp zero-overlap: MLV z {pf_mlv['D_min_200']['snr_z_f0']:.2f}->{pf_mlv['D_min_150']['snr_z_f0']:.2f}, "
        f"null FWER={pf_n['D_min_150']['reject_rate_pFWER_le_005']:.2f}\n"
        f"- Band [200,1500] eq-wt: 1000G Rare CpG z {pb_cpg['band500_unspaced_eq']['K8']['snr_z_f0']:.2f}->{pb_cpg['band1500_unspaced_eq']['K8']['snr_z_f0']:.2f}\n"
        "- Equal event weights (skip K/(K+1) per-event IVW)"
    )
    ax.text(
        0.97, 0.95, note_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F9FB", ec=BLUE, lw=0.8),
    )
    ax.set_xticks(xt)
    ax.set_xticklabels(t_lbls)
    ax.set_ylabel("Synthetic 10.3 bp oracle selectivity (R_nb)")
    ax.set_ylim(0, 42)
    ax.grid(axis="y", color=LIGHT_GREY, lw=0.7)
    ax.set_title("D. Taper Selectivity (Probe C) & Tool Design Summary")

    out_p = FIG_DIR / "fig3_design_power_waterfall.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_p


def main() -> None:
    data = load_all_results()
    p1 = make_fig1(data)
    p2 = make_fig2(data)
    p3 = make_fig3(data)
    print(f"Generated:\n  {p1}\n  {p2}\n  {p3}")


if __name__ == "__main__":
    main()
