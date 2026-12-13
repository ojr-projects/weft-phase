#!/usr/bin/env python3
"""Plot Stage 2 DEV Diagnostic Figures for Corduroy Translational Positioning (Q1-Q4).

Generates two focused diagnostic multi-panel figures purely from committed JSON artifacts:
  - `fig_stage2_q1_q3_core_linker_shape.png`:
      Panel A: 200-rep DEV real-genome null FPR calibration vs unsubtracted oracle-fail (`use_twins=False`).
      Panel B: Q1 2D separation plane (`delta_gc_cmf` vs `p_coh_cmf`) separating true nucleosomes, retroviral/somatic arms, TFBS (compositional-only domes), and negative controls.
      Panel C: Q3 spatial translational profiles (`p_coh`, `delta_p_incoh`, smooth `delta_gc`) across Dyad-locked (`GSE296340`), MNase outer plateau (`GSE36979`), SHL ±3.5 (`PFV_WT`, `HIV1_293T`), and GC-dome TFBS (`NRF1`).
  - `fig_stage2_q2_q4_oriented_and_shl.png`:
      Panel A: Q2 shifted `GSE296340` oracle (`delta in {0, +40, +73, +120, -73}`) recovery with `95%` bootstrap CIs (`d_coh`, `d_incoh`, `d_gc`).
      Panel B: Real oriented chromatin landmarks (`cfDNA Mono Inward/Outward`, `cfDNA Short Inward/Outward`, `GENCODE 3'SS/5'SS/TSS`).
      Panel C: Q4 identifiability comparison: symmetric `SHL ±s` mixture (`s in {0, 10, 20, 36.5, 50, 70}`) vs pure Gaussian jitter (`sigma in {0, 15, 35, 70}`) on `r2_coh_best` and `delta_r2_incoh`.
      Panel D: Q4 real-arm `s_hat` recovery (`GSE296340` ~ 0 bp, `PFV_WT` / `HIV1` / `MLV` ~ SHL ±3.5, `cfDNA_Short` ~ 55 bp).
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR = Path(__file__).resolve().parent
DATA_JSON = RESULTS_DIR / "stage2_dev_results.json"


def plot_q1_q3(d: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=180)
    plt.subplots_adjust(wspace=0.28, bottom=0.16, top=0.86, left=0.06, right=0.98)

    # Panel A: Null calibration vs Oracle-fail
    ax = axes[0]
    modes = ["null_unstranded_200rep", "null_stranded_200rep", "oracle_unsubtracted_50rep"]
    labels = ["DEV Unstranded\nNull (200 rep)", "DEV Stranded\nNull (200 rep)", "Oracle Fail:\nNo K-twins (50 rep)"]
    metrics = [
        ("fpr_alpha05_gc_cmf", "GC cmf", "#3366aa"),
        ("fpr_alpha05_incoh_cmf", "Incoh cmf", "#e68a00"),
        ("fpr_alpha05_pcoh_cmf", "pCoh cmf", "#1b9e77"),
        ("fpr_alpha05_asym_aatt", "Asym AA-TT", "#7570b3"),
    ]
    x = np.arange(len(modes))
    w = 0.19
    for mi, (mkey, mlab, col) in enumerate(metrics):
        vals = [d["A_nulls"][m][mkey] for m in modes]
        ax.bar(x + (mi - 1.5) * w, vals, width=w, color=col, alpha=0.88, label=mlab)
    ax.axhline(0.05, color="#333333", ls="--", lw=1.2, label="Nominal alpha=0.05")
    ax.axhline(0.12, color="#b2182b", ls=":", lw=1.0, label="Gate threshold (0.12)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Empirical Rejection Rate (alpha=0.05)", fontsize=9.5)
    ax.set_ylim(0.0, 0.22)
    ax.set_title("A. DEV Real-Genome Null Calibration", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Q1 2D classifier plane
    ax = axes[1]
    groups = {
        "Nucleosome Ref (Dyad/MNase)": (["GSE296340_Chem_Dyad", "GSE36979_MNase_Dyad", "dm6_S2_Dyad_DEV"], "#1b9e77", "o"),
        "Retroviral / Somatic SHL": (["SBS17b", "SBS7a", "PFV_WT", "PFV_RQ", "HIV1_293T", "HIV1_HeLa", "MLV_K562"], "#d95f02", "s"),
        "ENCODE TFs (Compositional)": (["CTCF_ENCODE", "SP1_ENCODE", "NRF1_ENCODE", "REST_ENCODE", "YY1_ENCODE", "FOXA1_ENCODE", "FOXA2_ENCODE", "GATA1_ENCODE"], "#7570b3", "^"),
        "Negative / Weak / cfDNA": (["PFV_Naked", "UV_CPD_Naked", "UV_CPD_Cell", "SBS2", "SBS13", "SBS5", "cfDNA_IH02_Mono_Mid", "cfDNA_IH02_Short_5p"], "#666666", "D"),
    }
    annot_arms = {
        "GSE296340_Chem_Dyad": ("GSE296340", (6, -6)),
        "GSE36979_MNase_Dyad": ("GSE36979", (-44, -10)),
        "SBS17b": ("SBS17b", (6, -3)),
        "PFV_WT": ("PFV WT", (6, -2)),
        "HIV1_293T": ("HIV-1", (-34, -3)),
        "CTCF_ENCODE": ("CTCF", (-32, 6)),
        "NRF1_ENCODE": ("NRF1", (-30, -11)),
        "PFV_Naked": ("PFV Naked", (5, 4)),
    }
    for glab, (keys, col, mk) in groups.items():
        xs_g, ys_g = [], []
        for k in keys:
            q1 = d["B_q1_q3_arms"][k]["q1"]
            gx = q1["delta_gc_core_minus_flank"]["estimate"]
            py = max(q1["p_coh_core_minus_flank"]["estimate"], 0.0)
            xs_g.append(gx)
            ys_g.append(py)
            if k in annot_arms:
                txt, off = annot_arms[k]
                ax.annotate(txt, (gx, py), xytext=off, textcoords="offset points", fontsize=7.5)
        ax.scatter(xs_g, ys_g, color=col, marker=mk, s=48, alpha=0.88, label=glab, edgecolors="white", linewidths=0.5)
    ax.axvline(0.0, color="#999999", ls="--", lw=0.9)
    ax.axhline(0.02, color="#1b9e77", ls=":", lw=1.0, label="Rotational threshold (0.02)")
    ax.set_xlabel("Core-minus-Flank Delta GC (Q1 composition)", fontsize=9.5)
    ax.set_ylabel("Core-minus-Flank Coherent Power p_coh", fontsize=9.5)
    ax.set_yscale("symlog", linthresh=0.01)
    ax.set_ylim(-0.004, 3.2)
    ax.set_title("B. Q1 Rotational vs Compositional Separation", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.1, frameon=False, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel C: Q3 spatial morphology curves (normalized p_coh vs smooth delta_gc)
    ax = axes[2]
    show_arms = [
        ("GSE296340_Chem_Dyad", "GSE296340 Chem (p_coh)", "#1b9e77", "-"),
        ("GSE36979_MNase_Dyad", "GSE36979 MNase (p_coh)", "#2b8cbe", "-"),
        ("PFV_WT", "PFV WT (p_coh x2)", "#d95f02", "-"),
        ("HIV1_293T", "HIV-1 293T (p_coh x3)", "#e7298a", "-"),
        ("NRF1_ENCODE", "NRF1 TFBS (GC x10)", "#7570b3", "--"),
    ]
    for key, lab, col, ls in show_arms:
        rec = d["B_q1_q3_arms"][key]
        if "GC" in lab:
            xv = np.asarray(rec["x_comp"])
            yv = np.asarray(rec["delta_gc_smooth15"]) * 10.0
        else:
            xv = np.asarray(rec["x_stft"])
            mult = 2.0 if key == "PFV_WT" else (3.0 if key == "HIV1_293T" else 1.0)
            yv = np.asarray(rec["p_coh"]) * mult
        ax.plot(xv, yv, color=col, ls=ls, lw=1.9, label=lab)
    ax.axvspan(-65, 65, color="#e0ecf4", alpha=0.35, label="Core [-65, +65]")
    ax.set_xlim(-200, 200)
    ax.set_ylim(-0.08, 2.05)
    ax.set_xlabel("Position Relative to Anchor (bp)", fontsize=9.5)
    ax.set_ylabel("p_coh(x) (scaled) / 10x Delta GC", fontsize=9.5)
    ax.set_title("C. Q3 Dyad, SHL ±3.5, and NFR/TF Morphology", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.2, frameon=False, loc="upper left", ncol=1)
    ax.grid(alpha=0.25)

    fig.suptitle("Stage 2 DEV Calibration & Unoriented Nucleosome Core / Shape Readouts (Q1 & Q3)", fontsize=12, fontweight="bold")
    out_p = OUT_DIR / "fig_stage2_q1_q3_core_linker_shape.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_p}")


def plot_q2_q4(d: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.6), dpi=180)
    plt.subplots_adjust(wspace=0.25, hspace=0.34, left=0.07, right=0.97, top=0.91, bottom=0.07)

    # Panel A: Q2 Shifted GSE296340 Oracle
    ax = axes[0, 0]
    deltas = [-73, 0, 40, 73, 120]
    x = np.array(deltas, dtype=float)
    for col, key_est, key_ci, lab, dx in [
        ("#1b9e77", "d_hat_coh_bp", "d_hat_coh_ci95_bp", "d_hat_coh (STFT)", -3.0),
        ("#d95f02", "d_hat_incoh_bp", "d_hat_incoh_ci95_bp", "d_hat_incoh (STFT)", 0.0),
        ("#386cb0", "d_hat_gc_bp", "d_hat_gc_ci95_bp", "d_hat_gc (1-bp)", +3.0),
    ]:
        ys = [d["C_q2_oriented"][f"Oracle_GSE296340_delta_{dl:+d}"]["q2"][key_est] for dl in deltas]
        cis = [d["C_q2_oriented"][f"Oracle_GSE296340_delta_{dl:+d}"]["q2"][key_ci] for dl in deltas]
        yerr_lo = [max(0.0, y - c[0]) for y, c in zip(ys, cis)]
        yerr_hi = [max(0.0, c[1] - y) for y, c in zip(ys, cis)]
        ax.errorbar(x + dx, ys, yerr=[yerr_lo, yerr_hi], fmt="o", color=col, capsize=3, ms=5.5, label=lab)
    ax.plot([-90, 140], [-90, 140], "k--", lw=1.1, label="Identity (y = x)")
    ax.set_xlabel("Injected Oriented Offset delta (bp)", fontsize=9.5)
    ax.set_ylabel("Recovered Offset d_hat (bp)", fontsize=9.5)
    ax.set_title("A. Q2 Shifted GSE296340 Oracle Recovery", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.8, frameon=False, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel B: Real Oriented Biological Landmarks (delta_p_incoh profiles)
    ax = axes[0, 1]
    land_arms = [
        ("cfDNA_Mono_Inward", "cfDNA Mono Inward (d_inc=+80)", "#1b9e77", "-"),
        ("cfDNA_Mono_Outward", "cfDNA Mono Outward (d_inc=-80)", "#66c2a5", "--"),
        ("GENCODE_3SS", "GENCODE 3'SS Exon (+45 bp)", "#d95f02", "-"),
        ("GENCODE_5SS", "GENCODE 5'SS Exon (-40 bp)", "#7570b3", "--"),
    ]
    for k, lab, col, ls in land_arms:
        rec = d["C_q2_oriented"][k]
        ax.plot(rec["x_stft"], rec["delta_p_incoh"], color=col, ls=ls, lw=1.9, label=lab)
    ax.axvline(0.0, color="#444444", ls=":", lw=1.0)
    ax.axhline(0.0, color="#999999", lw=0.7)
    ax.set_xlim(-200, 200)
    ax.set_xlabel("Oriented Offset from Landmark (bp, + = downstream)", fontsize=9.5)
    ax.set_ylabel("Delta P_incoh (K-twin Subtracted)", fontsize=9.5)
    ax.set_title("B. Q2 Real Oriented Dyad Asymmetry (cfDNA & Exons)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, frameon=False, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel C: Q4 Identifiability Ladder (SHL ±s vs Gaussian Jitter)
    ax = axes[1, 0]
    shl_s = [0, 10, 20, 36.5, 50, 70]
    r2_coh_shl = [d["D_q4_shl_ladder"][f"SHL_sym_pm_{s:g}bp"]["q4"]["r2_coh_best"] for s in shl_s]
    dr2_inc_shl = [
        d["D_q4_shl_ladder"][f"SHL_sym_pm_{s:g}bp"]["q4"]["r2_incoh_best"]
        - d["D_q4_shl_ladder"][f"SHL_sym_pm_{s:g}bp"]["q4"]["r2_incoh_s0"]
        for s in shl_s
    ]
    jit_s = [0, 15, 35, 70]
    r2_coh_jit = [d["D_q4_shl_ladder"][f"Gauss_jitter_sig_{s:g}bp"]["q4"]["r2_coh_best"] for s in jit_s]
    dr2_inc_jit = [
        d["D_q4_shl_ladder"][f"Gauss_jitter_sig_{s:g}bp"]["q4"]["r2_incoh_best"]
        - d["D_q4_shl_ladder"][f"Gauss_jitter_sig_{s:g}bp"]["q4"]["r2_incoh_s0"]
        for s in jit_s
    ]
    ax.plot(shl_s, r2_coh_shl, "o-", color="#1b9e77", lw=2.0, label="Symmetric SHL ±s: R²_coh(best)")
    ax.plot(shl_s, dr2_inc_shl, "s--", color="#d95f02", lw=1.8, label="Symmetric SHL ±s: Delta R²_incoh (vs s=0)")
    ax.plot(jit_s, r2_coh_jit, "o-", color="#666666", lw=2.0, label="Gaussian Jitter sigma: R²_coh(best)")
    ax.plot(jit_s, dr2_inc_jit, "s--", color="#999999", lw=1.6, label="Gaussian Jitter sigma: Delta R²_incoh (vs s=0)")
    ax.set_xlabel("Displacement s or Jitter SD sigma (bp)", fontsize=9.5)
    ax.set_ylabel("Fit R² / Gain above s=0 (Delta R²)", fontsize=9.5)
    ax.set_ylim(-0.05, 1.75)
    ax.set_title("C. Q4 Identifiability: Bimodal SHL ±s vs Gaussian Jitter", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel D: Q4 Real-Arm s_hat Recovery vs Literature Benchmarks
    ax = axes[1, 1]
    real_q4 = [
        ("GSE296340_Chem_Dyad", "GSE296340 Chem\n(Dyad=0)", 0.0),
        ("SBS17b", "SBS17b\n(Melanoma/Oes.)", 0.0),
        ("MLV_K562", "MLV K562\n(SHL ~3.0-3.5)", 33.0),
        ("PFV_WT", "PFV WT\n(SHL ±3.5 = 36.5)", 36.5),
        ("HIV1_293T", "HIV-1 293T\n(SHL ±3.5-4.0)", 38.0),
        ("cfDNA_IH02_Short_5p", "cfDNA Short 5'\n(Half-len ~55-62)", 60.0),
        ("GSE36979_MNase_Dyad", "GSE36979 MNase\n(Trim ~55)", 55.0),
    ]
    yp = np.arange(len(real_q4))
    scoh = [d["B_q1_q3_arms"][k]["q4"]["s_hat_coh_bp"] for k, _, _ in real_q4]
    scoh_ci = [d["B_q1_q3_arms"][k]["q4"]["s_hat_coh_ci95_bp"] for k, _, _ in real_q4]
    sgc = [d["B_q1_q3_arms"][k]["q4"]["s_hat_gc_bp"] for k, _, _ in real_q4]
    lit = [lv for _, _, lv in real_q4]
    ax.scatter(lit, yp, marker="*", s=110, color="#333333", zorder=4, label="Expected geometry")
    ax.errorbar(
        scoh, yp - 0.14,
        xerr=[[max(0.0, v - c[0]) for v, c in zip(scoh, scoh_ci)], [max(0.0, c[1] - v) for v, c in zip(scoh, scoh_ci)]],
        fmt="o", color="#1b9e77", capsize=3, ms=6, label="s_hat_coh (±95% CI)"
    )
    ax.scatter(sgc, yp + 0.14, marker="^", s=48, color="#386cb0", label="s_hat_gc (1-bp)")
    ax.set_yticks(yp)
    ax.set_yticklabels([lab for _, lab, _ in real_q4], fontsize=8.5)
    ax.set_xlim(-4, 84)
    ax.set_xlabel("Estimated Symmetric Offset |SHL| s_hat (bp)", fontsize=9.5)
    ax.set_title("D. Q4 Real-Arm Symmetric Offset Recovery (Unoriented)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, frameon=False, loc="lower right")
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("Stage 2 DEV Oriented Distance-to-Dyad (Q2) & Unoriented SHL Offset Recovery (Q4)", fontsize=12, fontweight="bold")
    out_p = OUT_DIR / "fig_stage2_q2_q4_oriented_and_shl.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_p}")


def main() -> None:
    d = json.loads(DATA_JSON.read_text(encoding="utf-8"))
    plot_q1_q3(d)
    plot_q2_q4(d)


if __name__ == "__main__":
    main()
