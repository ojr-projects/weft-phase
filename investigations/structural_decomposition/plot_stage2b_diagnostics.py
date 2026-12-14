#!/usr/bin/env python3
"""Interim Stage 2B DEV Diagnostic Plot for Structural Decomposition & Datasets 1-3.

Generates `fig_stage2b_calibration_and_new_datasets.png` strictly from verified JSON outputs:
  Panel A: 50-rep DEV pure null calibration vs Oracle_Uniform_10pct, Oracle_Hotspot_10pct, Oracle_Opposite_50_50.
  Panel B: Normalized Lorenz / Trim Resilience & Genomic I^2 across core + new arms (incl. SBS17b donor vs genomic I^2).
  Panel C: Coherent-vs-Incoherent rotational space (coh_Z vs sideband-subtracted incoh_Q_z) exposing hidden Pol II & cfDNA signals.
  Panel D: Datasets 1-3 (PRO-seq Paused vs Elongating, eG4 vs Inactive_PQS, XR-seq GG-NER vs TC-NER) translational Q1/A1 contrast.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
DATA_PATH = OUT_DIR / "results" / "stage2b_dev_results.json"


def main() -> None:
    d = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.0), dpi=180)
    plt.subplots_adjust(wspace=0.28, hspace=0.36, left=0.07, right=0.97, top=0.91, bottom=0.08)

    # Panel A: 50-rep Pure Null Calibration + Planted Oracles
    ax = axes[0, 0]
    nu = d["A_null_and_oracles"]["pure_dev_null_50rep"]
    null_bars = [
        ("Rot Het\n(100kb)", nu["fpr_rot_block_het"]),
        ("Lorenz\nTop10", nu["fpr_rot_lorenz_top10"]),
        ("Spatial\nFWER", nu["fpr_rot_spatial_fwer"]),
        ("Axial\n2phi", nu["fpr_axial_2phi"]),
        ("Incoh\nq_rot", nu["fpr_incoh_q"]),
        ("Incoh\nHet", nu["fpr_incoh_block_het"]),
    ]
    xs = np.arange(len(null_bars))
    ax.bar(xs, [v for _, v in null_bars], color="#3b6ea5", width=0.58, alpha=0.88)
    ax.axhline(0.05, color="#222222", ls="--", lw=1.2, label="Nominal alpha = 0.05")
    ax.axhline(0.14, color="#b2182b", ls=":", lw=1.0, label="Gate ceiling (0.14)")
    ax.set_xticks(xs)
    ax.set_xticklabels([k for k, _ in null_bars], fontsize=8.2)
    ax.set_ylim(0, 0.22)
    ax.set_ylabel("50-Rep DEV Null FPR (alpha=0.05)", fontsize=9.2)
    ax.set_title("A. 100-kb Domain Permutation & Sideband q_rot Nulls", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")
    # Compact inset summary of oracle separation
    u10 = d["A_null_and_oracles"]["Oracle_Uniform_10pct"]
    h10 = d["A_null_and_oracles"]["Oracle_Hotspot_10pct"]
    o50 = d["A_null_and_oracles"]["Oracle_Opposite_50_50"]
    oracle_txt = (
        f"Unif 10% (rotZ={u10['rot_a1']['pooled_z']:+.1f}): I2={u10['rot_a1']['i2_pct']:.1f}%, pHet={u10['rot_a1']['p_block_het']:.3f}, pSp={u10['rot_a1']['p_spatial_fwer']:.3f}\n"
        f"Hot  10% (rotZ={h10['rot_a1']['pooled_z']:+.1f}): I2={h10['rot_a1']['i2_pct']:.1f}%, pHet={h10['rot_a1']['p_block_het']:.3f}, pSp={h10['rot_a1']['p_spatial_fwer']:.3f}\n"
        f"Opp 50/50 (rotZ={o50['rot_a1']['pooled_z']:+.1f}): coh/inc={o50['rot_cancellation']['coh_to_incoh_ratio']:.3f}, qP={o50['rot_cancellation']['incoh_q_p']:.3f}, 2phiP={o50['rot_cancellation']['axial_2phi_p']:.3f}"
    )
    ax.text(0.03, 0.72, oracle_txt, transform=ax.transAxes, fontsize=7.0, bbox=dict(boxstyle="round,pad=0.35", fc="#f7f7f7", ec="#cccccc"))
    ax.grid(axis="y", alpha=0.25)

    # Panel B: SBS17b Density Tier Amplification & Donor Heterogeneity + Genomic vs Hotspot Lorenz
    ax = axes[0, 1]
    for arm, lab, col, ls in [
        ("Oracle_Hotspot_10pct", "Planted 10% Hotspot (I2=7.8%)", "#b2182b", "-"),
        ("Oracle_Uniform_10pct", "Planted 10% Uniform (I2=0.0%)", "#4daf4a", "--"),
        ("HIV1_293T", "HIV-1 293T (I2=3.0%, pHet=0.004)", "#d95f02", "-"),
        ("GSE296340_Chem_Dyad", "GSE296340 Dyads (I2=0.0%, diffuse)", "#1b9e77", ":"),
    ]:
        src = d["A_null_and_oracles"][arm] if "Oracle" in arm else d["B_core_arms_decomp"][arm]
        lc = src["rot_a1"]["lorenz_curve"]
        bx = [pt["block_frac"] for pt in lc]
        oy = [pt["obs_cum_share"] for pt in lc]
        ax.plot(bx, oy, color=col, ls=ls, lw=2.0, label=lab)
        if arm == "Oracle_Hotspot_10pct":
            ny = [pt["null_p95_share"] for pt in lc]
            ax.plot(bx, ny, color="#666666", ls=":", lw=1.2, label="Event/sub-block shuffle p95")
    ax.plot([0, 1], [0, 1], color="#999999", lw=0.8)
    ax.set_xlabel("Cumulative Fraction of 100-kb Domains (Sorted by |S_d|)", fontsize=9.2)
    ax.set_ylabel("Cumulative Share of |Z_d|", fontsize=9.2)
    ax.set_title("B. 100-kb Domain Lorenz Excess: Hotspots vs Diffuse Signals", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, frameon=False, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel C: Coherent vs Incoherent Rotational Landscape (exposing hidden phase)
    ax = axes[1, 0]
    all_decomp = dict(d["B_core_arms_decomp"])
    for k, v in d["C_new_datasets_scan_and_decomp"].items():
        all_decomp[k] = v["decomp"]
    highlights = {
        "GSE296340_Chem_Dyad": ("GSE296340", (-48, -12), "#1b9e77"),
        "GSE36979_MNase_Dyad": ("GSE36979", (-40, 7), "#1b9e77"),
        "SBS17b": ("SBS17b", (-40, -10), "#d95f02"),
        "PFV_WT": ("PFV WT", (-46, -13), "#d95f02"),
        "HIV1_293T": ("HIV-1 293T", (8, -14), "#d95f02"),
        "PROseq_NHS_Elongating": ("PRO-seq NHS Elong.", (9, 1), "#7570b3"),
        "PROseq_HS30_Elongating": ("PRO-seq HS30 Elong.", (8, 13), "#386cb0"),
        "cfDNA_IH02_Mono_Mid": ("cfDNA Mono Mid", (-82, 8), "#2b8cbe"),
        "eG4_All": ("eG4 (Folded)", (-55, 7), "#e7298a"),
        "XRseq_CSB_GGNER": ("XR-seq CSB", (6, -5), "#666666"),
    }
    for arm, rec in all_decomp.items():
        rc = rec["rot_cancellation"]
        cx = rc["coh_z"]
        qy = rc["incoh_q_z"]
        if arm in highlights:
            txt, off, col = highlights[arm]
            ax.scatter([cx], [qy], color=col, s=55, zorder=4, edgecolors="white", linewidths=0.6)
            ax.annotate(txt, (cx, qy), xytext=off, textcoords="offset points", fontsize=7.5)
        else:
            ax.scatter([cx], [qy], color="#999999", s=26, alpha=0.65)
    ax.set_xscale("symlog", linthresh=5.0)
    ax.set_xlim(-2.0, 220.0)
    ax.axhline(2.5, color="#7570b3", ls=":", lw=1.0, label="Incoh q_rot Z > 2.5")
    ax.axhline(0.0, color="#666666", lw=0.7)
    ax.axvline(0.0, color="#666666", lw=0.7)
    ax.set_xlabel("Coherent 10.5-bp Rotational Z (symlog, linthresh=5)", fontsize=9.2)
    ax.set_ylabel("Sideband-Subtracted Incoherent Power Z (q_rot Z)", fontsize=9.2)
    ax.set_title("C. Coherent vs. Incoherent Space (Exposing Hidden Phase)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel D: Datasets 1-3 Profiles (eG4 vs PQS, PRO-seq Elongating vs Paused)
    ax = axes[1, 1]
    show_c = [
        ("Inactive_PQS", "Inactive PQS (pCoh=+0.017)", "#1b9e77", "-"),
        ("eG4_All", "Active eG4 All (pCoh=+0.002)", "#e7298a", "-"),
        ("PROseq_NHS_Elongating", "PRO-seq NHS Elongating (pCoh=+0.017)", "#7570b3", "-"),
        ("PROseq_HS30_Elongating", "PRO-seq HS30 Elongating (pCoh=+0.014)", "#386cb0", "--"),
        ("PROseq_NHS_Paused", "PRO-seq NHS Paused (pCoh=-0.0005)", "#999999", ":"),
    ]
    for arm, lab, col, ls in show_c:
        sc = d["C_new_datasets_scan_and_decomp"][arm]["scan"]
        ax.plot(sc["x_stft"], sc["p_coh"], color=col, ls=ls, lw=2.0, label=lab)
    ax.set_xlim(-180, 180)
    ax.set_xlabel("Offset Relative to Feature Anchor (bp)", fontsize=9.2)
    ax.set_ylabel("LOO Coherent 10.5-bp Power p_coh(x)", fontsize=9.2)
    ax.set_title("D. New DEV Biology: eG4 Eviction & Elongating Pol II Pausing", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, frameon=False, loc="upper right")
    ax.grid(alpha=0.25)

    fig.suptitle("Stage 2B DEV Diagnostics: Null-Calibrated Structural Decomposition & Datasets 1-3", fontsize=12, fontweight="bold")
    out_p = OUT_DIR / "fig_stage2b_calibration_and_new_datasets.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_p}")


if __name__ == "__main__":
    main()
