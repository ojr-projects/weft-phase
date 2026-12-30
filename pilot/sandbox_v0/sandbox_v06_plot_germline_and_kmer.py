#!/usr/bin/env python3
"""SANDBOX v0.6b — Dedicated Stipulation-S1 Figure for Track 4d 1000G Germline Chromatin (v0.5c)
& Track 1 Higher-Order 3/5/7-mer + M=5/10/15 bp Mask Robustness Stress Test (v0.6, DEV Only).

Reads strictly from committed JSON outputs (zero hard-coded numbers; zero VAL_DEV/VAULT_FINAL access):
  - results/sandbox_v05c_germline_1kgp.json
  - results/sandbox_v06_kmer_mask_robustness.json

Writes:
  - results/fig_sandbox_v06_germline_and_kmer_robustness.png
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"


def make_figure() -> None:
    d_germ = json.loads((RES_DIR / "sandbox_v05c_germline_1kgp.json").read_text())
    d_kmer = json.loads((RES_DIR / "sandbox_v06_kmer_mask_robustness.json").read_text())

    fig = plt.figure(figsize=(17.6, 11.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.08], hspace=0.38, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # --- Panel A: 1000G Human Germline Chromatin (DEV chr19 + chr22; 16-cell Bonferroni, Steer 27) ---
    g_order = [
        ("Rare_AC2_5_CpG", "Rare AC=2–5\nCpG>TpG"),
        ("Rare_AC2_5_nonCpG", "Rare AC=2–5\nnon-CpG"),
        ("Common_AF5pct_CpG", "Common AF≥5%\nCpG>TpG"),
        ("Common_AF5pct_nonCpG", "Common AF≥5%\nnon-CpG"),
    ]
    xg = np.arange(len(g_order))
    wg = 0.25
    z_ww5 = [d_germ["arms"][k]["A1_M5"]["WW-SS"]["snr_z_f0"] for k, _ in g_order]
    z_mc5 = [d_germ["arms"][k]["A1_M5"]["rank12"]["snr_z_f0"] for k, _ in g_order]
    z_mc10 = [d_germ["arms"][k]["A1_M10"]["rank12"]["snr_z_f0"] for k, _ in g_order]

    n_bonf_sig_m5 = sum(1 for k, _ in g_order if d_germ["arms"][k]["A1_M5"]["rank12"]["p_bonf_16cells"] <= 0.05)
    n_bonf_joint = sum(
        1 for k, _ in g_order
        if d_germ["arms"][k]["A1_M5"]["rank12"]["p_bonf_16cells"] <= 0.05
        and d_germ["arms"][k]["A1_M5"]["rank12"]["passes_joint_A1_gate"]
    )
    ax_a.bar(xg - wg, z_ww5, width=wg, color="#aec7e8", edgecolor="#1f77b4", lw=0.8,
             label="1-ch WW-SS (M=5 bp)")
    ax_a.bar(xg, z_mc5, width=wg, color="#1f77b4", edgecolor="#0d3b66", lw=0.8,
             label=f"WEFT-Phase-MC Rank-12 (M=5 bp; {n_bonf_joint}/{len(g_order)} clear 16-cell Bonf + R_nb≥2)")
    ax_a.bar(xg + wg, z_mc10, width=wg, color="#ff7f0e", edgecolor="#a64d00", lw=0.8,
             label="WEFT-Phase-MC Rank-12 (M=10 bp)")
    ax_a.axhline(1.96, color="#d62728", lw=0.9, ls="--", label="Uncorrected z = 1.96 (Bonf α/16 requires p_FWER ≤ 0.0031)")

    for i, (k, _) in enumerate(g_order):
        m5 = d_germ["arms"][k]["A1_M5"]["rank12"]
        m10 = d_germ["arms"][k]["A1_M10"]["rank12"]
        phi5 = m5["phi_pred_rate_deg"]
        pb5 = m5["p_bonf_16cells"]
        rnb5 = m5["R_nb"]
        col_o = "#1f77b4" if (pb5 <= 0.05 and rnb5 >= 2.0) else "#555555"
        top_y = max(z_ww5[i], z_mc5[i], z_mc10[i]) + 0.16
        lbl = f"φ₅={phi5:+.0f}° | R_nb={rnb5:.1f}\np_Bonf={pb5:.3f}"
        if pb5 > 0.05:
            lbl += "\n(NS after Bonf)"
        ax_a.text(i + 0.05, top_y, lbl, ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=col_o)

    ax_a.set_xticks(xg)
    ax_a.set_xticklabels([lbl for _, lbl in g_order], fontsize=7.9)
    ax_a.set_ylabel("Map-Free A1 Macro-Block SNR z (at 10.3 bp)")
    ax_a.set_ylim(0, max(z_mc5 + z_mc10) + 2.55)
    ax_a.set_title("A. 1000G Human Germline Variants (DEV chr19+22; 16-Cell Bonferroni)\nOnly Rare non-CpG Clears Bonf + R_nb≥2 ('Opposite-Phase' Claim Withdrawn)", fontsize=8.9)
    ax_a.legend(fontsize=7.0, loc="upper right")

    # --- Panel B: Track 1 Physical A2 k = 3 / 5 / 7-mer Amplitude Stability (8 Focal + 2 Flat Controls, Steer 24) ---
    t1_arms = list(d_kmer["arms"].keys())
    short_t1 = [a.replace("SBS4_LungNonPCAWG", "SBS4\n(Lung)").replace("MMRd_pool", "MMRd\n(Flat)") for a in t1_arms]
    xb = np.arange(len(t1_arms))
    wb = 0.26
    a3 = [100.0 * d_kmer["arms"][a]["A2_kmer_conditioning"]["k3mer"]["approx_rel_amp"] for a in t1_arms]
    a5 = [100.0 * d_kmer["arms"][a]["A2_kmer_conditioning"]["k5mer"]["approx_rel_amp"] for a in t1_arms]
    a7 = [100.0 * d_kmer["arms"][a]["A2_kmer_conditioning"]["k7mer"]["approx_rel_amp"] for a in t1_arms]

    ax_b.bar(xb - wb, a3, width=wb, color="#c7e9c0", edgecolor="#2ca02c", lw=0.7, label="3-mer conditioned (64 contexts)")
    ax_b.bar(xb, a5, width=wb, color="#74c476", edgecolor="#1b7837", lw=0.7, label="5-mer conditioned (1,024 contexts)")
    ax_b.bar(xb + wb, a7, width=wb, color="#006d2c", edgecolor="#00441b", lw=0.7, label="7-mer conditioned (16,384 exact contexts)")
    ax_b.axvline(7.5, color="#555555", lw=1.0, ls=":")
    for i, a in enumerate(t1_arms):
        k7 = d_kmer["arms"][a]["A2_kmer_conditioning"]["k7mer"]
        p7 = k7.get("p_FWER_shift_200", 1.0)
        p_tag = "<.005" if p7 <= 0.005 else f"{p7:.2f}"
        top_b = max(a3[i], a5[i], a7[i]) + 0.6
        ax_b.text(i, top_b, f"{a7[i]:.1f}%\n({k7['phi_rate_deg']:+.0f}°)\np={p_tag}",
                  ha="center", va="bottom", fontsize=6.4, fontweight="bold", color="#00441b")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(short_t1, fontsize=7.4)
    ax_b.set_ylabel("Physical HeLa Dyad A2 Relative Cosine Amplitude (%)")
    ax_b.set_ylim(0, max(a3 + a5 + a7) + 9.5)
    ax_b.set_title("B. Track 1 Physical A2 Amplitude & Phase Stability: 3-mer → 5-mer → 7-mer (DEV)\n8 Focal Arms + 2 Flat Controls (SBS3, MMRd) with 200-Shift Null", fontsize=8.9)
    ax_b.legend(fontsize=7.2, loc="upper right")

    # --- Panel C: Track 1 Map-Free A1 Central-Mask Stress Test (M = 5, 10, 15 bp) ---
    xc = np.arange(len(t1_arms))
    wc = 0.25
    zm5 = [d_kmer["arms"][a]["A1_mask_sensitivity"]["M5"]["rank12"]["snr_z_f0"] for a in t1_arms]
    zm10 = [d_kmer["arms"][a]["A1_mask_sensitivity"]["M10"]["rank12"]["snr_z_f0"] for a in t1_arms]
    zm15 = [d_kmer["arms"][a]["A1_mask_sensitivity"]["M15"]["rank12"]["snr_z_f0"] for a in t1_arms]

    focal_arms = [a for a in t1_arms if not d_kmer["arms"][a].get("is_flat_control", False)]
    n_m15_focal_sig = sum(
        1 for a in focal_arms if d_kmer["arms"][a]["A1_mask_sensitivity"]["M15"]["rank12"]["p_FWER_donor_flip_1000"] <= 0.05
    )
    ax_c.bar(xc - wc, zm5, width=wc, color="#9ecae1", edgecolor="#1f77b4", lw=0.7,
             label="A1 Disjoint-Off-Dyad WEFT-Phase-MC (|t| > 5 bp masked, 11-bp central mask)")
    ax_c.bar(xc, zm10, width=wc, color="#3182bd", edgecolor="#08519c", lw=0.7,
             label="A1 Disjoint-Off-Dyad WEFT-Phase-MC (|t| > 10 bp masked, 21-bp central mask)")
    ax_c.bar(xc + wc, zm15, width=wc, color="#08306b", edgecolor="#000000", lw=0.7,
             label="A1 Disjoint-Off-Dyad WEFT-Phase-MC (|t| > 15 bp masked, 31-bp central mask)")
    ax_c.axhline(2.0, color="#d62728", lw=0.9, ls="--", label=f"Reference z = 2.0 ({n_m15_focal_sig}/{len(focal_arms)} focal arms p_FWER ≤ 0.05 at M = 15 bp)")

    for i, a in enumerate(t1_arms):
        m10 = d_kmer["arms"][a]["A1_mask_sensitivity"]["M10"]["rank12"]
        m15 = d_kmer["arms"][a]["A1_mask_sensitivity"]["M15"]["rank12"]
        k7 = d_kmer["arms"][a]["A2_kmer_conditioning"]["k7mer"]
        top_y = max(zm5[i], zm10[i], zm15[i]) + 0.25
        p15_s = "<.001" if m15["p_FWER_donor_flip_1000"] <= 0.001 else f"{m15['p_FWER_donor_flip_1000']:.3f}"
        ax_c.text(i, top_y,
                  f"M15 z={m15['snr_z_f0']:.1f} (p={p15_s})\nφ₁₀={m10['phi_pred_rate_deg']:+.0f}° | 7m={k7['phi_rate_deg']:+.0f}°",
                  ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#111111")

    # Derive group divider & label positions dynamically from JSON arm metadata (Steer 30h)
    idx_out = [i for i, a in enumerate(t1_arms) if not d_kmer["arms"][a].get("is_flat_control", False) and abs(d_kmer["arms"][a]["A2_kmer_conditioning"]["k7mer"]["phi_rate_deg"]) < 90.0]
    idx_in = [i for i, a in enumerate(t1_arms) if not d_kmer["arms"][a].get("is_flat_control", False) and abs(d_kmer["arms"][a]["A2_kmer_conditioning"]["k7mer"]["phi_rate_deg"]) >= 90.0]
    idx_flat = [i for i, a in enumerate(t1_arms) if d_kmer["arms"][a].get("is_flat_control", False)]
    if idx_out and idx_in:
        ax_c.axvline(max(idx_out) + 0.5, color="#555555", lw=1.0, ls=":")
    if idx_flat:
        ax_c.axvline(min(idx_flat) - 0.5, color="#555555", lw=1.0, ls=":")
    max_zc = max(zm5 + zm10 + zm15)
    if idx_out:
        ax_c.text(float(np.mean(idx_out)), max_zc + 2.8, "OUT-PHASE (~0°)", ha="center", va="top", fontsize=7.9, fontweight="bold", color="#d62728")
    if idx_in:
        ax_c.text(float(np.mean(idx_in)), max_zc + 1.5, "IN-PHASE (~180°)", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#1f77b4")
    if idx_flat:
        flat_top = max(max(zm5[i], zm10[i], zm15[i]) for i in idx_flat) + 2.6
        ax_c.text(float(np.mean(idx_flat)), flat_top, "FLAT CTRLS", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#555555")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([f"{short_t1[i]}\n(N={d_kmer['arms'][a]['n_dev_whole147_thinned']:,})" for i, a in enumerate(t1_arms)], fontsize=7.4)
    ax_c.set_ylabel("A1 Donor-Cluster SNR z (Mouse-Trained Template)")
    ax_c.set_ylim(0, max_zc + 3.6)
    ax_c.set_title("C. Track 1 Central-Mask Stress Test (M = 5, 10, 15 bp) Across 8 Focal Signatures + 2 Pre-Declared Flat Controls (SBS3, MMRd_pool)", fontsize=9.2)
    ax_c.legend(fontsize=7.3, loc="upper right", ncol=2)

    g_rcpg = d_germ["arms"]["Rare_AC2_5_CpG"]
    g_rnon = d_germ["arms"]["Rare_AC2_5_nonCpG"]
    g_cnon = d_germ["arms"]["Common_AF5pct_nonCpG"]
    k_sbs1 = d_kmer["arms"]["SBS1"]["A2_kmer_conditioning"]
    k_sbs4 = d_kmer["arms"]["SBS4_LungNonPCAWG"]["A2_kmer_conditioning"]
    k_sbs7 = d_kmer["arms"]["SBS7a"]["A2_kmer_conditioning"]
    k_sbs17 = d_kmer["arms"]["SBS17b"]["A2_kmer_conditioning"]
    k_sbs3 = d_kmer["arms"]["SBS3"]["A2_kmer_conditioning"]
    k_mmrd = d_kmer["arms"]["MMRd_pool"]["A2_kmer_conditioning"]

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.225)
    paras = [
        "Figure Legend (Plain Language — SANDBOX v0.5c + v0.6, DEV Unique Non-Repeat DNA Only; VAL_DEV & VAULT_FINAL Strictly Sealed): Two stress tests evaluating (1) 1000G human germline variants under 16-cell Bonferroni correction and (2) Track 1 amplitude & phase stability across 3/5/7-mer A2 conditioning and M=5/10/15 bp A1 central masking across 8 focal signatures + 2 pre-declared flat negative controls (SBS3, MMRd_pool).",
        (
            f"Panel A (1000G Human Germline, DEV chr19+chr22, 16 A1 cells tested): After Bonferroni correction across all 16 cells (4 arms × 2 masks × 2 methods), ONLY Rare AC=2–5 non-CpG clears both Bonferroni p ≤ 0.05 and R_nb ≥ 2.0 "
            f"(rank-12 M5: z={g_rnon['A1_M5']['rank12']['snr_z_f0']:.1f}, R_nb={g_rnon['A1_M5']['rank12']['R_nb']:.1f}, p_Bonf={g_rnon['A1_M5']['rank12']['p_bonf_16cells']:.3f}, φ={g_rnon['A1_M5']['rank12']['phi_pred_rate_deg']:+.1f}°; "
            f"Common non-CpG p_Bonf={g_cnon['A1_M5']['rank12']['p_bonf_16cells']:.3f} has R_nb={g_cnon['A1_M5']['rank12']['R_nb']:.1f} < 2). Both CpG>TpG arms fail Bonferroni (Rare M5 p_Bonf={g_rcpg['A1_M5']['rank12']['p_bonf_16cells']:.3f}, M10 p_Bonf={g_rcpg['A1_M10']['rank12']['p_bonf_16cells']:.3f}); accordingly, the earlier 'opposite-phase germline' claim is withdrawn."
        ),
        (
            f"Panels B & C (Track 1 3/5/7-mer Amplitude/Phase Stability & M=5/10/15 bp Masking; 8+2 Arms): Panel B shows relative cosine amplitude (%) and exact 200-shift null p_FWER across 3/5/7-mer conditioning on whole-147bp-masked HeLa dyads: "
            f"amplitudes and phases remain stable on focal periodic arms (SBS1 {100*k_sbs1['k3mer']['approx_rel_amp']:.1f}%→{100*k_sbs1['k7mer']['approx_rel_amp']:.1f}%, SBS7a {100*k_sbs7['k3mer']['approx_rel_amp']:.1f}%→{100*k_sbs7['k7mer']['approx_rel_amp']:.1f}%, "
            f"SBS17b {100*k_sbs17['k3mer']['approx_rel_amp']:.1f}%→{100*k_sbs17['k7mer']['approx_rel_amp']:.1f}%; SBS4_Lung {100*k_sbs4['k3mer']['approx_rel_amp']:.1f}%→{100*k_sbs4['k7mer']['approx_rel_amp']:.1f}%, 7m R_nb={k_sbs4['k7mer']['R_nb']:.1f}), "
            f"while both flat controls fail R_nb≥2 at 7-mer (SBS3 R_nb={k_sbs3['k7mer']['R_nb']:.1f}, p={k_sbs3['k7mer']['p_FWER_shift_200']:.2f}; MMRd R_nb={k_mmrd['k7mer']['R_nb']:.1f}, p={k_mmrd['k7mer']['p_FWER_shift_200']:.2f}). Panel C shows mask-matched disjoint-off-dyad A1 survival across M=5/10/15 bp."
        ),
    ]
    cap = "\n".join(textwrap.fill(p, width=224) for p in paras)
    fig.text(
        0.012, 0.010, cap, fontsize=8.2, linespacing=1.28, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_sandbox_v06_germline_and_kmer_robustness.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


if __name__ == "__main__":
    make_figure()
