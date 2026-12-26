"""Regenerate `results/fig_origin_stage0_opportunities.png` from verified Stage-0 JSONs.

Merges `results/origin_stage0_opportunity_audit.json`, `results/origin_stage0_bole_verified9.json`
(9/9 B. oleracea 1.000000 after exact C6 RC transform), and `results/origin_stage0_4d_pooled_diag.json`
(120 bp 3-bp codon ACF annotation). Pure plotting — zero recomputation.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_FIG = REPO_ROOT / "results" / "fig_origin_stage0_opportunities.png"


def main() -> None:
    d0 = json.loads((REPO_ROOT / "results/origin_stage0_opportunity_audit.json").read_text(encoding="utf-8"))
    db = json.loads((REPO_ROOT / "results/origin_stage0_bole_verified9.json").read_text(encoding="utf-8"))
    p1, p2, cal = d0["pillar1_saccharomyces_dev"], d0["pillar2_brassicaceae_dev"], d0["calibration_arms_dev"]

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.4, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), constrained_layout=True)

    # Panel a: Pillar 1 filtering funnel (without inset since raw sample list is omitted from JSON)
    ax = axes[0, 0]
    fnl = p1["filtering_funnel"]
    labs = ["All\nn>=0", "All\nn>=100", "All\nn>=120", "4D\nn>=0", "4D\nn>=100*", "4D\nn>=120"]
    vals = [
        fnl["all_site_thin_nok0"]["kept"], fnl["all_site_thin_nok100"]["kept"], fnl["all_site_thin_nok120"]["kept"],
        fnl["4d_only_thin_nok0"]["kept"], fnl["4d_only_thin_nok100"]["kept"], fnl["4d_only_thin_nok120"]["kept"],
    ]
    cols = ["#9ecae1", "#6baed6", "#3182bd", "#fc9272", "#de2d26", "#a50f15"]
    bars = ax.bar(labs, vals, color=cols, alpha=0.9)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=7.3)
    fa = p1["frozen_primary_arm"]
    ax.text(0.57, 0.72, f"Frozen 4D arm:\n{fa['n_sets_frozen']:,} choice sets\nMed {int(fa['median_4d_sites_per_set'])} sites/set (IQR {int(fa['iqr_4d_sites_per_set'][0])}–{int(fa['iqr_4d_sites_per_set'][1])})\n{fa['sets_with_both_gc_signs']:,} both GC signs", transform=ax.transAxes, fontsize=7.3, bbox=dict(boxstyle="round,pad=0.35", fc="#fff5f0", ec="#de2d26", lw=0.8))
    ax.set_ylabel("Thinned upper-bound candidates")
    ax.set_title("a. Pillar 1 funnel (*frozen 4D arm: n_ok>=100, anc-4D)")

    # Panel b: Spatial ACF (40 bp - 50 kb) with +/- 1.96 SE bands and 120 bp 3-bp codon annotation
    ax = axes[0, 1]
    for d, lbl, col, mk in (
        (p1["spatial_acf_qf"], "Ancestral Q_f (outer_cos)", "#1b7837", "o"),
        (p1["spatial_acf_turnover_spar"], "spar != anc turnover", "#2166ac", "s"),
        (p1["spatial_acf_turnover_outgroups"], "Outgroup divergence", "#b2182b", "^"),
    ):
        lgs = [int(k) for k in d if d[k]["r"] is not None]
        rs = np.array([d[str(k)]["r"] for k in lgs], dtype=np.float64)
        ses = np.array([d[str(k)]["se_approx"] for k in lgs], dtype=np.float64)
        ax.plot(lgs, rs, f"{mk}-", color=col, lw=1.4, ms=4, label=lbl)
        ax.fill_between(lgs, rs - 1.96 * ses, rs + 1.96 * ses, color=col, alpha=0.14)
    y_120 = float(p1["spatial_acf_turnover_outgroups"]["120"]["r"])
    ax.annotate("120 bp\n(3-bp codon)", xy=(120, y_120), xytext=(220, y_120 - 0.013), arrowprops=dict(arrowstyle="->", lw=0.8, color="#555555"), fontsize=7.0, color="#333333")
    ax.axhline(0, color="#777777", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("Lag (bp, log scale)")
    ax.set_ylabel("Spatial ACF (+/- 1.96 SE)")
    ax.set_title("b. No clear Q_f ACF; non-test turnover ACF (40 bp–50 kb)")
    ax.legend(frameon=False, fontsize=7.2, loc="lower right")

    # Panel c: Genome-wide C/G build verification (4 verified incl. bole 9/9 with C6 RC, 2 rejected!)
    ax = axes[1, 0]
    gw = p2["genomewide_build_and_methylation"]
    sps = ["atha", "alyr", "bole*", "esal", "crub", "brap"]
    fracs = [
        100.0 * gw["atha"]["genomewide_match_frac"],
        100.0 * gw["alyr"]["genomewide_match_frac"],
        100.0 * db["genomewide_match_frac"],
        100.0 * gw["esal"]["genomewide_match_frac"],
        100.0 * gw["crub"]["genomewide_match_frac"],
        100.0 * gw["brap"]["genomewide_match_frac"],
    ]
    oks = [
        gw["atha"]["all_major_contigs_ge_99pct"],
        gw["alyr"]["all_major_contigs_ge_99pct"],
        db["all_9_chroms_ge_99pct"],
        gw["esal"]["all_major_contigs_ge_99pct"],
        gw["crub"]["all_major_contigs_ge_99pct"],
        gw["brap"]["all_major_contigs_ge_99pct"],
    ]
    bcols = ["#2ca25f" if ok else "#cb181d" for ok in oks]
    bars = ax.bar(sps, fracs, color=bcols, alpha=0.88)
    ax.axhline(99.0, color="#333333", ls="--", lw=0.9, label="99% genome-wide gate")
    for b, v in zip(bars, fracs):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.3)
    ax.set_ylim(0, 114)
    ax.set_ylabel("Genome-wide C/G ref match (%)")
    ax.set_title("c. Brassicaceae genome-wide allc check (4 verified, 2 rejected; *C6 RC)")
    ax.legend(frameon=False, fontsize=7.2, loc="upper right")

    # Panel d: CEPH DEV DNMs + dm6 S2 coverage
    axes[1, 1].axis("off")
    gs_sub = axes[1, 1].get_subplotspec().subgridspec(1, 2, wspace=0.35)
    ax_l = fig.add_subplot(gs_sub[0])
    ax_r = fig.add_subplot(gs_sub[1])
    c_nms = ["third\ngen", "second\ngen", "gono-\nsomal", "post-\npgcs"]
    c_keys = ["third_gen.dnms.txt", "second_gen.dnms.txt", "gonosomal.dnms.txt", "post-pgcs.dnms.txt"]
    c_vals = [cal["ceph_dnms_dev_11_autosomes"][k]["n_dev_11_autosomes"] for k in c_keys]
    ax_l.bar(c_nms, c_vals, color="#5e3c99", alpha=0.85)
    for i, v in enumerate(c_vals):
        ax_l.text(i, v + max(c_vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=6.6)
    ax_l.set_ylabel("DEV 11-autosome DNMs", fontsize=7.6)
    ax_l.set_title("d1. CEPH DEV DNMs", fontsize=8.0)
    ax_l.tick_params(labelsize=6.8)
    dm = cal["dm6_s2_coverage"]
    d_arms = ["chr2L", "chr2R", "chr3L", "chr3R", "chrX"]
    d_vals = [100.0 * dm[a]["frac_s2_mapped"] for a in d_arms]
    ax_r.bar(d_arms, d_vals, color="#e66101", alpha=0.85)
    ax_r.set_ylim(0, 100)
    for i, v in enumerate(d_vals):
        ax_r.text(i, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.5)
    ax_r.set_ylabel("S2-mapped valid 147 bp (%)", fontsize=7.6)
    ax_r.set_title("d2. dm6 S2 coverage", fontsize=8.0)
    ax_r.tick_params(labelsize=6.8)

    fig.suptitle("Stage-0 Remedial Blinded Opportunity & Build Audit (DEV Only — Zero Outcomes Read)", fontsize=10.0, fontweight="bold")
    fig.savefig(OUT_FIG, dpi=170, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"WROTE {OUT_FIG}")


if __name__ == "__main__":
    main()
