#!/usr/bin/env python3
"""Generate CP0 Stipulation-S1 baseline plots from committed CP0 JSON artifacts & DSP core.

Produces:
  - results/fig_cp0_g01_oracles.png: Narrowband R_nb sideband oracle (10.3 vs 8.25 & 12.5 bp)
    + Rayleigh bias proof + Claim (A) sign-convention phasing overlay
  - results/fig_cp0_g02_null_calibration.png: Real-genome exchangeable null calibration
    (lambda_S1, lambda_Scross, lambda_p, empirical FWER, and oracle-fail contrast)
  - results/fig_cp0_g03_acf.png: Spatial ACF decay curves across lags 40..5,000 bp (when available)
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

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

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
    ax.set_title("G0.1(4): S_cross Sideband Oracle\n(W=67, g=12, NW=1, K=1)", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel B: Rayleigh bias proof (naive vs cross-fit)
    ax = axes[1]
    o3 = d["3_rayleigh_bias_proof"]
    bars = ax.bar(
        ["Naive\nAlignment", "Theoretical\nRayleigh √π/2", "Split-Window\nCross-Fit"],
        [o3["naive_mean_rms"], o3["theoretical_rayleigh_rms"], o3["crossfit_mean_rms"]],
        color=["#d62728", "#7f7f7f", "#2ca02c"],
        width=0.55,
    )
    ax.axhline(0, color="k", lw=0.7)
    ax.set_ylabel("Mean Aligned Amplitude (RMS units)")
    ax.set_title(f"G0.1(3): Rayleigh Bias Proof\n({o3['n_sims']} pure-noise sims)", fontsize=10)
    for b in bars:
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.02, f"{h:.4f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_ylim(-0.08, 1.05)

    # Panel C: Claim (A) sign-convention phasing overlay (case 3: phi_dyad=40, phi_rate=125)
    ax = axes[2]
    phi_dyad = np.radians(40.0)
    phi_rate = np.radians(125.0)
    ww_dyad = np.cos(2.0 * np.pi * F0 * t - phi_dyad)
    rate_true = np.cos(2.0 * np.pi * F0 * t - phi_rate)
    c3 = d["6_claimA_phase_sign_oracle"]["cases"][2]
    rate_pred = np.cos(2.0 * np.pi * F0 * t - np.radians(c3["phi_pred_deg"]))
    ax.plot(t, ww_dyad, color="#7f77b4", lw=1.2, ls="--", label="Reference dyad WW-SS (40°)")
    ax.plot(t, rate_true, color="#1f77b4", lw=2.0, label=f"Observed r(d)-1 (hat={c3['phi_rate_hat_deg']}°)")
    ax.plot(t, rate_pred, color="#2ca02c", lw=1.6, ls=":", label=f"Predicted φ̂_dyad-φ̂_flank ({c3['phi_pred_deg']}°)")
    ax.set_xlim(-35, 35)
    ax.set_xlabel("Signed offset from dyad d (bp)")
    ax.set_ylabel("Normalized wave")
    ax.set_title(f"G0.1(6): Claim (A) Sign Oracle\n(err={c3['err_deg']}°, A_rot > 0)", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left")

    fig.tight_layout(w_pad=2.2)
    out = RES_DIR / "fig_cp0_g01_oracles.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def plot_g02() -> None:
    p = RES_DIR / "cp0_g02_real_nulls.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    labels, lam_s1, lam_sc, fwer_s1, fwer_sc = [], [], [], [], []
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
            fwer_s1.append(vals["fwer_S1_maxON"])
            fwer_sc.append(vals["fwer_Scross_maxON"])
    if not labels:
        return

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    x = np.arange(len(labels))
    w = 0.35

    ax = axes[0]
    ax.bar(x - w / 2, lam_s1, w, label="λ_S1 (2-df, med=ln 2)", color="#1f77b4")
    ax.bar(x + w / 2, lam_sc, w, label="λ_Scross (1-df, med=0.4549)", color="#2ca02c")
    ax.axhspan(0.95, 1.05, color="#2ca02c", alpha=0.14, label="Target [0.95, 1.05]")
    ax.axhline(1.0, color="k", lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Genomic Inflation λ")
    ax.set_ylim(0.75, 1.25)
    ax.set_title("G0.2: Real-Genome Exchangeable Null Calibration (λ)")
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.bar(x - w / 2, fwer_s1, w, label="Tiled S1 FWER", color="#1f77b4")
    ax.bar(x + w / 2, fwer_sc, w, label="Tiled S_cross FWER", color="#2ca02c")
    # Add oracle-fail bars on the right
    of = next(iter(d.get("oracle_fail", {}).values()), None)
    x_all = list(x)
    lbl_all = list(labels)
    if of:
        xo = len(labels) + 0.5
        ax.bar(xo - w / 2, of["overlapping_naive_FWER_S1"], w, color="#d62728", label="Oracle-Fail: Overlapping S1")
        ax.bar(xo + w / 2, of["overlapping_naive_FWER_Scross"], w, color="#ff7f0e", label="Oracle-Fail: Overlapping S_cross")
        x_all.append(xo)
        lbl_all.append("Oracle-Fail\n(chr22)")
    ax.axhline(0.05, color="k", lw=0.8, ls="--", label="Nominal 0.05")
    ax.axhline(0.065, color="#d62728", lw=0.8, ls=":", label="Gate ceiling 0.065")
    ax.set_xticks(x_all)
    ax.set_xticklabels(lbl_all, fontsize=8)
    ax.set_ylabel("Empirical FWER (10,000 draws)")
    ax.set_ylim(0, 1.05)
    ax.set_title("G0.2: Tiled Calibration vs. Broken-Stat Oracle-Fail")
    ax.legend(fontsize=7.5, loc="upper left")

    fig.tight_layout()
    out = RES_DIR / "fig_cp0_g02_null_calibration.png"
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
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    for k, acf in curves:
        lags = [int(lg) for lg, val in acf["acf_by_lag_bp"].items() if val is not None]
        vals = [val for val in acf["acf_by_lag_bp"].values() if val is not None]
        ax.plot(lags, vals, marker="o", lw=1.6, label=f"{k} ({acf['chrom']}, L_ACF={acf['L_ACF_bp']} bp)")
    ax.axhline(0.05, color="#d62728", ls="--", lw=0.9, label="|ACF| = 0.05 threshold")
    ax.axhline(-0.05, color="#d62728", ls="--", lw=0.9)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("Spatial lag (bp, log scale)")
    ax.set_ylabel("Autocorrelation of 10.3-bp S_cross window score")
    ax.set_title("G0.3: Genomic Spatial ACF Across Lags 40–5,000 bp (DEV)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    out = RES_DIR / "fig_cp0_g03_acf.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


def main() -> None:
    plot_g01()
    plot_g02()
    plot_g03_acf()


if __name__ == "__main__":
    main()
