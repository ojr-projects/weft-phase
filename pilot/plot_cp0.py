#!/usr/bin/env python3
"""Generate CP0 Stipulation-S1 baseline plots from committed CP0 JSON artifacts & DSP core.

Produces:
  - results/fig_cp0_g01_oracles.png: Narrowband R_nb sideband oracle + Rayleigh bias proof
    (Gaussian & AR(1) Markov) + Claim (A) sign-convention overlay with actual simulated r_obs(d) (Steer 17h)
  - results/fig_cp0_g02_null_calibration.png: Registered G0.2 real-genome exchangeable null results
    including lambda_S1, lambda_Scross, BOTH lambda_p metrics, and all 3 GC-arm rows (Steer 14)
  - results/fig_cp0_g02_cp1_null_calibration.png: Steer 15 real-sequence CP1-path non-exchangeable
    null calibration (Arms a, b, d + Arm c overlapping oracle-fail)
  - results/fig_cp0_g03_acf.png: Spatial ACF decay curves across lags 40..5,000 bp (Steer 17a scope noted)
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from dsp_core import ALL_FREQS, F0, N_ON, ON_FREQS, SB_FREQS, s1_coeffs, scross_per_seq

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"


def plot_g01() -> None:
    p = RES_DIR / "cp0_g01_synthetic.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())["oracles"]
    rng = np.random.default_rng([2026, 12, 2, 101])
    t = np.arange(-73, 74, dtype=np.float64)
    periods = 1.0 / np.linspace(1.0 / 13.5, 1.0 / 7.5, 120)
    freqs = 1.0 / periods

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

    # Panel A: Narrowband sideband oracle spectra for S_cross (10.3 vs 8.25 vs 12.5 bp)
    ax = axes[0]
    for per, col, lbl in [(10.3, "#1f77b4", "10.3 bp (PASS)"), (8.25, "#d62728", "8.25 bp (FAIL)"), (12.5, "#ff7f0e", "12.5 bp (FAIL)")]:
        ph = rng.uniform(0, 2 * np.pi, (600, 1))
        xr = np.cos(2.0 * np.pi * t[None, :] / per + ph)
        sc = scross_per_seq(xr, t, freqs).mean(axis=0).real
        sc_norm = sc / max(np.max(np.abs(sc)), 1e-9)
        ax.plot(periods, sc_norm, color=col, lw=1.8, label=f"{lbl} (R_nb={d['4_narrowband_sideband_oracle']['periods'][str(per)]['R_nb_scross']:.2f})")
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14, label="ON [10.0, 10.6]")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12, label="SB [7.5,9.0]∪[11.5,13.5]")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
    ax.axhline(0, color="k", lw=0.6, ls=":")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Normalized S_cross = Re[mean C_m(f)]")
    ax.set_title("G0.1(4): S_cross Sideband Oracle\n(W=67, g=13 base/12 step, NW=1, K=1)", fontsize=9.5)
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel B: Rayleigh bias proof (Gaussian + AR(1) Markov)
    ax = axes[1]
    o3 = d["3_rayleigh_bias_proof"]
    names = ["Naive\nGauss", "Naive\nAR(1)", "Theory\n√π/2", "Cross-Fit\nGauss", "Cross-Fit\nAR(1)"]
    vals = [
        o3["naive_mean_rms"],
        o3.get("markov_naive_mean_rms", o3["naive_mean_rms"]),
        o3["theoretical_rayleigh_rms"],
        o3["crossfit_mean_rms"],
        o3.get("markov_crossfit_mean_rms", 0.0),
    ]
    cols = ["#d62728", "#e377c2", "#7f7f7f", "#2ca02c", "#17becf"]
    bars = ax.bar(names, vals, color=cols, width=0.58)
    ax.axhline(0, color="k", lw=0.7)
    ax.set_ylabel("Mean Aligned Amplitude (RMS units)")
    ax.set_title(f"G0.1(3): Rayleigh Bias Proof (tol ±2.0 SE)\n({o3['n_sims']} Gaussian & AR(1) ρ=0.4 sims)", fontsize=9.5)
    for b in bars:
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.02, f"{h:.4f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylim(-0.08, 1.05)

    # Panel C: Claim (A) sign-convention phasing overlay with ACTUAL simulated r_obs(d) (Steer 17h)
    ax = axes[2]
    phi_dyad = np.radians(40.0)
    c3 = d["6_claimA_phase_sign_oracle"]["cases"][2]
    r_obs = np.array(d["6_claimA_phase_sign_oracle"].get("case3_sim_r_obs", []), dtype=np.float64)
    ww_dyad = 0.4 * np.cos(2.0 * np.pi * F0 * t - phi_dyad)
    rate_fit = 0.4 * np.cos(2.0 * np.pi * F0 * t - np.radians(c3["phi_rate_hat_deg"]))
    rate_pred = 0.4 * np.cos(2.0 * np.pi * F0 * t - np.radians(c3["phi_pred_deg"]))
    if r_obs.size == t.size:
        ax.plot(t, r_obs, color="#aec7e8", lw=1.0, marker=".", ms=3.5, label="Simulated r_obs(d) - 1 (50k muts)")
    ax.plot(t, ww_dyad, color="#9467bd", lw=1.1, ls="--", label="Ref dyad WW-SS (40°, ×0.4)")
    ax.plot(t, rate_fit, color="#1f77b4", lw=1.8, label=f"Fitted cosine φ̂_rate={c3['phi_rate_hat_deg']}°")
    ax.plot(t, rate_pred, color="#2ca02c", lw=1.8, ls=":", label=f"Predicted φ̂_dyad−φ̂_flank={c3['phi_pred_deg']}°")
    ax.set_xlim(-35, 35)
    ax.set_xlabel("Signed offset from dyad d (bp)")
    ax.set_ylabel("Relative rate modulation r(d) − 1")
    ax.set_title(f"G0.1(6): Claim (A) Sign Oracle\n(err={c3['err_deg']}°, A_rot > 0)", fontsize=9.5)
    ax.legend(fontsize=7.2, loc="lower left")

    fig.tight_layout(w_pad=2.0)
    out = RES_DIR / "fig_cp0_g01_oracles.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def plot_g02() -> None:
    """Steer 14: Show ALL registered G0.2 metrics including lambda_p (with 3 excursions) and all GC-arm rows."""
    p = RES_DIR / "cp0_g02_real_nulls.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    p_gc = RES_DIR / "cp0_g02_oracle_fail_gc.json"
    d_gc = json.loads(p_gc.read_text()) if p_gc.exists() else {}

    labels, lam_s1, lam_sc, lp_s1, lp_sc, fwer_s1, fwer_sc = [], [], [], [], [], [], []
    for gname, tiers in d.get("genomes", {}).items():
        if not isinstance(tiers, dict) or "missing" in tiers:
            continue
        for tname, vals in tiers.items():
            if vals.get("skipped"):
                continue
            short_g = gname.replace("human_chr22_DEV", "chr22").replace("yeast_DEV", "yeast").replace("ecoli_k12", "E.coli").replace("mfervidus", "M.ferv")
            short_n = tname.replace("N_10000", "10k").replace("N_5000", "5k").replace("N_1000", "1k").replace("N_", "")
            labels.append(f"{short_g}\n{short_n}")
            lam_s1.append(vals["lambda_S1_2df"])
            lam_sc.append(vals["lambda_Scross_1df"])
            lp_s1.append(vals["lambda_p_S1_maxON"])
            lp_sc.append(vals["lambda_p_Scross_maxON"])
            fwer_s1.append(vals["fwer_S1_maxON"])
            fwer_sc.append(vals["fwer_Scross_maxON"])
    if not labels:
        return

    fig, axes = plt.subplots(1, 3, figsize=(17.5, 4.8))
    x = np.arange(len(labels))
    w = 0.36

    # Panel A: Analytic lambda (S1 2-df, S_cross 1-df)
    ax = axes[0]
    ax.bar(x - w / 2, lam_s1, w, label="λ_S1 (2-df, med=ln 2)", color="#1f77b4")
    ax.bar(x + w / 2, lam_sc, w, label="λ_Scross (1-df, med=0.4549)", color="#2ca02c")
    ax.axhspan(0.95, 1.05, color="#2ca02c", alpha=0.14, label="Target [0.95, 1.05]")
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("Genomic Inflation λ")
    ax.set_ylim(0.85, 1.15)
    ax.set_title("G0.2 (A): Analytic λ (11/11 in band)", fontsize=9.5)
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel B: Permutation-p lambda_p (explicitly showing the 3/22 excursions outside [0.95, 1.05])
    ax = axes[1]
    c_p1 = ["#d62728" if not (0.95 <= v <= 1.05) else "#1f77b4" for v in lp_s1]
    c_p2 = ["#d62728" if not (0.95 <= v <= 1.05) else "#2ca02c" for v in lp_sc]
    ax.bar(x - w / 2, lp_s1, w, color=c_p1, label="λ_p(S1) [red = outside band]")
    ax.bar(x + w / 2, lp_sc, w, color=c_p2, label="λ_p(S_cross) [red = outside band]")
    ax.axhspan(0.95, 1.05, color="#2ca02c", alpha=0.14, label="Target [0.95, 1.05]")
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    for xi, (v1, v2) in enumerate(zip(lp_s1, lp_sc)):
        if not (0.95 <= v1 <= 1.05):
            ax.text(xi - w / 2, v1 + 0.004, f"{v1:.3f}", ha="center", va="bottom", fontsize=6.5, color="#d62728", fontweight="bold")
        if not (0.95 <= v2 <= 1.05):
            ax.text(xi + w / 2, v2 + 0.004, f"{v2:.3f}", ha="center", va="bottom", fontsize=6.5, color="#d62728", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("Permutation-p Inflation λ_p")
    ax.set_ylim(0.85, 1.15)
    ax.set_title("G0.2 (B): λ_p (3/22 outside band; SE≈0.03;\nfixed near 1 by design — Steers 14 & 15)", fontsize=9)
    ax.legend(fontsize=7.2, loc="upper right")

    # Panel C: Oracle-Fail & GC-Arm Summary (registered GC-shift + all 3 GC supplement rows + overlapping)
    ax = axes[2]
    cat_lbls, s1_bars, sc_bars = [], [], []
    of = next(iter(d.get("oracle_fail", {}).values()), None)
    if of:
        cat_lbls.append("Tiled mean\n(by design)")
        s1_bars.append(float(np.mean(fwer_s1)))
        sc_bars.append(float(np.mean(fwer_sc)))
        cat_lbls.append("Reg. GC-shift\n(did NOT fail)")
        s1_bars.append(0.0)  # registered script recorded Scross only for GC arm
        sc_bars.append(of["unstratified_GC_raw_FWER_Scross"])
    if d_gc:
        for key, lbl in [
            ("unmasked_un_detrended_GC_shift", "GC unmasked\nraw (repeats)"),
            ("masked_un_detrended_GC_shift", "GC masked\nno-detrend"),
            ("masked_detrended_GC_shift", "GC masked\ndetrended"),
        ]:
            if key in d_gc:
                cat_lbls.append(lbl)
                s1_bars.append(d_gc[key]["FWER_S1"])
                sc_bars.append(d_gc[key]["FWER_Scross"])
    if of:
        cat_lbls.append("Overlapping\nstride=10")
        s1_bars.append(of["overlapping_naive_FWER_S1"])
        sc_bars.append(of["overlapping_naive_FWER_Scross"])

    xc = np.arange(len(cat_lbls))
    ax.bar(xc - w / 2, s1_bars, w, color="#1f77b4", label="S1 FWER")
    ax.bar(xc + w / 2, sc_bars, w, color="#ff7f0e", label="S_cross FWER")
    for xi, (v1, v2) in enumerate(zip(s1_bars, sc_bars)):
        if v1 > 0:
            ax.text(xi - w / 2, v1 + 0.012, f"{v1:.3f}", ha="center", va="bottom", fontsize=6.5)
        ax.text(xi + w / 2, v2 + 0.012, f"{v2:.3f}", ha="center", va="bottom", fontsize=6.5)
    ax.axhline(0.05, color="k", lw=0.8, ls="--", label="Nominal 0.05")
    ax.axhline(0.15, color="#d62728", lw=0.9, ls=":", label="Oracle-fail bar 0.15")
    ax.set_xticks(xc)
    ax.set_xticklabels(cat_lbls, fontsize=7.2)
    ax.set_ylabel("Empirical FWER")
    ax.set_ylim(0, 0.78)
    ax.set_title("G0.2 (C): GC-Arm Rows & Oracle-Fail\n(Steer 14: GC arm NOT met as registered)", fontsize=9)
    ax.legend(fontsize=7.2, loc="upper left")

    fig.tight_layout(w_pad=1.8)
    out = RES_DIR / "fig_cp0_g02_null_calibration.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def plot_g02_cp1_null() -> None:
    """Steer 15: Plot real-sequence CP1-path non-exchangeable null calibration."""
    p = RES_DIR / "cp0_g02_cp1_null_calibration.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    rows = [
        ("Arm(a) 1Mb\nunmatched", d["arm_a_disjoint_1mb_vs_1mb_unmatched"]),
        ("Arm(a) 1Mb\n1:1 matched", d["arm_a_disjoint_1mb_vs_1mb_matched_1to1"]),
        ("Arm(a) 10Mb\nunmatched", d["arm_a_10mb_alternating_1mb_unmatched"]),
        ("Arm(a) 10Mb\n1:1 matched", d["arm_a_10mb_alternating_1mb_matched_1to1"]),
        ("Arm(b) GC-terc\nunmatched", d["arm_b_gc_tercile_blocks_unmatched"]),
        ("Arm(b) GC-terc\n1:1 matched", d["arm_b_gc_tercile_blocks_matched_1to1"]),
    ]
    lbls = [r[0] for r in rows]
    s1_1 = [r[1]["fwer_S1_one_sided"] for r in rows]
    sc_1 = [r[1]["fwer_Scross_one_sided"] for r in rows]
    s1_2 = [r[1]["fwer_S1_two_sided"] for r in rows]
    sc_2 = [r[1]["fwer_Scross_two_sided"] for r in rows]

    # Append Claim A block-shift and Overlapping oracle-fail
    lbls.append("Arm(d) ClaimA\nblock-shift")
    s1_1.append(d["arm_d_claimA_block_shift_null"]["fwer_S1_mut_block_shift"])
    sc_1.append(0.0)
    s1_2.append(d["arm_d_claimA_block_shift_null"]["fwer_S1_mut_block_shift"])
    sc_2.append(0.0)

    lbls.append("Arm(c) Overlap\nORACLE-FAIL")
    s1_1.append(d["arm_c_oracle_fail_overlapping"]["fwer_S1_naive_window_perm"])
    sc_1.append(d["arm_c_oracle_fail_overlapping"]["fwer_Scross_naive_window_perm"])
    s1_2.append(d["arm_c_oracle_fail_overlapping"]["fwer_S1_naive_window_perm"])
    sc_2.append(d["arm_c_oracle_fail_overlapping"]["fwer_Scross_naive_window_perm"])

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 4.6))
    x = np.arange(len(lbls))
    w = 0.36
    for ax, v_s1, v_sc, title in [
        (axes[0], s1_1, sc_1, "Steer 15: CP1-Path Null Calibration (One-Sided max_ON, α=0.05)"),
        (axes[1], s1_2, sc_2, "Steer 15: CP1-Path Null Calibration (Two-Sided max_ON |T|, α=0.05)"),
    ]:
        ax.bar(x - w / 2, v_s1, w, color="#1f77b4", label="S1 FWER")
        ax.bar(x + w / 2, v_sc, w, color="#2ca02c", label="S_cross FWER")
        for xi, (a, b) in enumerate(zip(v_s1, v_sc)):
            ax.text(xi - w / 2, a + 0.012, f"{a:.3f}", ha="center", va="bottom", fontsize=7)
            if b > 0:
                ax.text(xi + w / 2, b + 0.012, f"{b:.3f}", ha="center", va="bottom", fontsize=7)
        ax.axhline(0.05, color="k", lw=0.8, ls="--", label="Nominal 0.05")
        ax.axhline(0.065, color="#d62728", lw=0.9, ls=":", label="Pass ceiling 0.065")
        ax.axhline(0.15, color="#ff7f0e", lw=0.8, ls="-.", label="Oracle-fail floor 0.15")
        ax.set_xticks(x)
        ax.set_xticklabels(lbls, fontsize=7.0, rotation=15, ha="right")
        ax.set_ylabel("Empirical FWER (>=500 non-exchangeable labelings)")
        ax.set_ylim(0, min(1.08, max(max(v_s1), max(v_sc)) + 0.14))
        ax.set_title(title, fontsize=9.5)
        ax.legend(fontsize=7.3, loc="upper left")

    fig.tight_layout()
    out = RES_DIR / "fig_cp0_g02_cp1_null_calibration.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def plot_g03_acf() -> None:
    p = RES_DIR / "cp0_g03_dyads_acf.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    curves = []
    for k, v in d.items():
        if isinstance(v, dict) and "spatial_acf" in v and "acf_by_lag_bp" in v["spatial_acf"]:
            curves.append((k, v["spatial_acf"]))
    if not curves:
        return
    fig, ax = plt.subplots(figsize=(7.8, 4.4))
    for k, acf in curves:
        lags = [int(lg) for lg, val in acf["acf_by_lag_bp"].items() if val is not None]
        vals = [val for val in acf["acf_by_lag_bp"].values() if val is not None]
        ax.plot(lags, vals, marker="o", lw=1.6, label=f"{k} ({acf['chrom']}, L_ACF={acf['L_ACF_bp']} bp)")
    ax.axhline(0.05, color="#d62728", ls="--", lw=0.9, label="|ACF| = 0.05 threshold")
    ax.axhline(-0.05, color="#d62728", ls="--", lw=0.9)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("Spatial lag (bp, log scale)")
    ax.set_ylabel("Autocorrelation of 10.3-bp W-S S_cross score")
    ax.set_title("G0.3: Spatial ACF Across Lags 40–5,000 bp (DEV; <=0.8 Mb unmasked, W-S S_cross)\n(Steer 17a: search floor 200 bp; 10-kb block independence tested in Steer 15)", fontsize=9)
    ax.legend(fontsize=8)
    fig.tight_layout()
    out = RES_DIR / "fig_cp0_g03_acf.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def main() -> None:
    plot_g01()
    plot_g02()
    plot_g02_cp1_null()
    plot_g03_acf()


if __name__ == "__main__":
    main()
