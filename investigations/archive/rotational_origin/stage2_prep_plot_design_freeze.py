"""Plot `results/fig_origin_stage2_prep_pillar2_design.png` from frozen design JSONs.

Pure plotting — reads ONLY:
  - `results/origin_stage2_prep_pillar2_design.json`
  - `results/origin_stage2_prep_pillar1_blind_power.json`
Zero recomputation, zero outcome data (`esal` and `scer` remain strictly blind).

4 panels:
  a. Pillar 2 `min_te` threshold sensitivity & 3-species ancestral `gbM` counts (Steer 113 ii, vi).
  b. Pillar 2 5-covariate balance: pre-match vs post-match `|SMD|` against `0.10` bar (Steer 113 iii).
  c. Independent outward phase lock: retained-lineage `mCG>=0.50` minus `mCG==0` `Re(A_bg)` (`±5` & `±10 bp` masks) (Steer 113 iv).
  d. Blinded gene-clustered power curves: Pillar 2 3-way interaction (CDS vs true intron) & Pillar 1 `Δβ_M` (Steers 111, 112 iv, 113 v).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
P2_JSON = REPO_ROOT / "results" / "origin_stage2_prep_pillar2_design.json"
P1_JSON = REPO_ROOT / "results" / "origin_stage2_prep_pillar1_blind_power.json"
OUT_FIG = REPO_ROOT / "results" / "fig_origin_stage2_prep_pillar2_design.png"


def main() -> None:
    p2 = json.loads(P2_JSON.read_text(encoding="utf-8"))
    p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.0), constrained_layout=True)

    # Panel a: 3-species ancestral gbM / UM / uncertain counts by min_te (WGT unanimous + synteny)
    ax = axes[0, 0]
    mt_keys = ["min_te_0.01", "min_te_0.02", "min_te_0.05"]
    mt_lbls = ["min_te = 0.01", "min_te = 0.02*", "min_te = 0.05"]
    by_mt = p2["ii_ancestral_gbm_3species"]["by_min_te"]
    x = np.arange(len(mt_keys))
    w = 0.25
    gbm_v = [by_mt[k]["wgt_unanimous_syn"].get("gbM", 0) for k in mt_keys]
    um_v = [by_mt[k]["wgt_unanimous_syn"].get("UM", 0) for k in mt_keys]
    unc_v = [by_mt[k]["wgt_unanimous_syn"].get("uncertain", 0) for k in mt_keys]
    b1 = ax.bar(x - w, gbm_v, w, label="anc gbM (3/3)", color="#2166ac", alpha=0.9)
    b2 = ax.bar(x, um_v, w, label="anc UM (3/3)", color="#4dac26", alpha=0.88)
    b3 = ax.bar(x + w, unc_v, w, label="uncertain", color="#bdbdbd", alpha=0.9)
    for bars in (b1, b2, b3):
        for b in bars:
            h = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, h + max(unc_v) * 0.015, f"{int(h):,}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x)
    ax.set_xticklabels(mt_lbls)
    ax.set_ylim(0, max(unc_v) * 1.24)
    ax.set_ylabel("4-species WGT+synteny genes")
    ax.set_title("a. Pillar 2: 3-species ancestral gbM sensitivity (*frozen primary)")
    ax.legend(frameon=False, fontsize=7.2, loc="upper left")

    # Note species-specific p_nc box cleanly in open middle-upper space
    nc = p2["vi_nonconversion_and_bewick_sensitivity"]
    pnc_txt = "p_nc used: " + ", ".join(f"{sp} {nc[sp]['p_nc_used_primary']:.4f}" for sp in ("atha", "alyr", "bole", "esal"))
    ax.text(0.50, 0.94, pnc_txt, transform=ax.transAxes, ha="center", va="top", fontsize=6.4, bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc", lw=0.7))

    # Panel b: 5-covariate pre vs post |SMD| Love plot
    ax = axes[0, 1]
    m3 = p2["iii_5cov_matching_and_common_support"]
    covs = m3["covariates"]
    cov_nice = {
        "log1p_fpkm": "log1p(atha FPKM)",
        "log10_len": "log10(gene length)",
        "cds_gc3": "CDS GC3",
        "gene_gc": "Gene GC%",
        "gene_cpg_oe": "Gene CpG O/E",
        "log10_dist_tem": "log10(1 + dist teM)",
    }
    pre_v = [abs(m3["pre_smd"][k]) for k in covs]
    post_v = [abs(m3["post_smd"][k]) for k in covs]
    y = np.arange(len(covs))
    ax.scatter(pre_v, y, s=55, color="#d73027", label="Pre-match |SMD|", zorder=3)
    ax.scatter(post_v, y, s=55, color="#1a9850", marker="s", label="Post-match |SMD|", zorder=3)
    for i in range(len(covs)):
        ax.plot([post_v[i], pre_v[i]], [i, i], color="#999999", lw=1.0, zorder=2)
    ax.axvline(0.10, color="#333333", ls="--", lw=1.0, label="0.10 balance target")
    ax.set_yticks(y)
    ax.set_yticklabels([cov_nice.get(k, k) for k in covs])
    ax.invert_yaxis()
    ax.set_xlabel("Absolute standardised mean difference (|SMD|)")
    ax.set_title(f"b. Pillar 2: {len(covs)}-covariate balance ({m3['n_matched_pairs']:,} pairs, cal={m3['frozen_caliper_sd']} SD)")
    ax.legend(frameon=False, fontsize=7.2, loc="lower right")

    # Panel c: Independent outward phase lock (retained species standing mCG>=0.50 vs mCG==0)
    ax = axes[1, 0]
    p4 = p2["iv_independent_outward_phase_lock"]
    ret = p4["retained_lineage_standing_mCG_vs_unmeth"]
    sps = ["atha", "alyr", "bole"]
    xp = np.arange(len(sps))
    d5 = [1e3 * ret[s]["mask_pm5"]["delta_ReA"] for s in sps]
    d10 = [1e3 * ret[s]["mask_pm10"]["delta_ReA"] for s in sps]
    se5 = [1e3 * abs(ret[s]["mask_pm5"]["delta_ReA"] / max(abs(ret[s]["mask_pm5"]["t_stat"]), 1e-6)) for s in sps]
    se10 = [1e3 * abs(ret[s]["mask_pm10"]["delta_ReA"] / max(abs(ret[s]["mask_pm10"]["t_stat"]), 1e-6)) for s in sps]
    ax.bar(xp - 0.18, d5, 0.34, yerr=1.96 * np.array(se5), capsize=3, color="#5e3c99", alpha=0.88, label="±5 bp mask")
    ax.bar(xp + 0.18, d10, 0.34, yerr=1.96 * np.array(se10), capsize=3, color="#e66101", alpha=0.88, label="±10 bp mask")
    ax.axhline(0.0, color="#333333", lw=0.8)
    ax.set_xticks(xp)
    ax.set_xticklabels(["A. thaliana", "A. lyrata", "B. oleracea\n(C6 RC)"])
    ax.set_ylabel("Δ Re(A_bg) × 10³ (mCG≥0.50 − mCG=0)")
    ax.set_title(f"c. Independent outward phase lock (frozen: {p4['frozen_outward_direction_rule']})")
    ax.legend(frameon=False, fontsize=7.2, loc="best")
    ch_aux = p4.get("chodavarapu_2010_chr4_0_1Mb_aux", {})
    if "harmonic_10p3_Re" in ch_aux:
        ax.text(0.02, 0.04, f"Chodavarapu chr4 [0–1 Mb] (0 bp drift): Re={ch_aux['harmonic_10p3_Re']:+.4f}, φ={ch_aux['phi_deg']:+.1f}°", transform=ax.transAxes, fontsize=6.6, bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e7", ec="#d9a441", lw=0.7))

    # Panel d: Blinded α=0.025 power curves (Pillar 2 3-way CDS vs Intron; inset/right Pillar 1 Δβ_M)
    axes[1, 1].axis("off")
    gs_sub = axes[1, 1].get_subplotspec().subgridspec(1, 2, wspace=0.30)
    ax_l = fig.add_subplot(gs_sub[0])
    ax_r = fig.add_subplot(gs_sub[1])

    pw2 = p2["v_blinded_3way_power_alpha0p025"]
    bs = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40]
    for ck, lbl, col, mk in (("cds", "CDS CpGs", "#2166ac", "o"), ("true_intron", "True-intron CpGs", "#b2182b", "s")):
        if "power_grid" not in pw2[ck]:
            continue
        ys = [pw2[ck]["power_grid"][f"beta_{b:.2f}_per_sd_phase"]["power_alpha0p025"] for b in bs]
        ax_l.plot(bs, ys, f"{mk}-", color=col, lw=1.4, ms=4, label=f"{lbl}\n(MDE={pw2[ck]['mde_80pct_log_odds_per_sd_phase']:.2f})")
    ax_l.axhline(0.80, color="#333333", ls="--", lw=0.8)
    ax_l.axhline(0.025, color="#888888", ls=":", lw=0.8)
    ax_l.set_xlabel("3-way β (log-odds / SD phase)", fontsize=7.6)
    ax_l.set_ylabel("Power (α = 0.025 two-sided)", fontsize=7.6)
    ax_l.set_ylim(-0.02, 1.05)
    ax_l.set_title("d1. Pillar 2: 3-way power", fontsize=8.0)
    ax_l.legend(frameon=False, fontsize=6.4, loc="upper left")
    ax_l.tick_params(labelsize=6.9)

    pw1 = p1["gene_clustered_delta_beta_M_power_alpha0p025"]
    dbs = [0.0, 0.20, 0.30, 0.40, 0.50]
    for ns, col, mk in (("100", "#9e9ac8", "^"), ("200", "#6baed6", "s"), ("500", "#238b45", "o")):
        ys = [pw1[ns][f"delta_beta_{db:.2f}_per_sdM"] for db in dbs]
        ax_r.plot(dbs, ys, f"{mk}-", color=col, lw=1.4, ms=4, label=f"N_disr={ns}")
    ax_r.axhline(0.80, color="#333333", ls="--", lw=0.8)
    ax_r.axhline(0.025, color="#888888", ls=":", lw=0.8)
    ax_r.set_xlabel("Δβ_M (log-odds / SD M_ij)", fontsize=7.6)
    ax_r.set_ylim(-0.02, 1.05)
    ax_r.set_title("d2. Pillar 1: Δβ_M power", fontsize=8.0)
    ax_r.legend(frameon=False, fontsize=6.5, loc="lower right")
    ax_r.tick_params(labelsize=6.9)

    fig.suptitle(
        "Blinded Stage-2 Design Freeze: Pillar 2 (Steer 113 i–vi) & Pillar 1 Δβ_M Power (Steers 110–112) — ZERO esal/scer Outcomes Read",
        fontsize=9.8,
        fontweight="bold",
    )
    fig.savefig(OUT_FIG, dpi=170, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"WROTE {OUT_FIG}")


if __name__ == "__main__":
    main()
