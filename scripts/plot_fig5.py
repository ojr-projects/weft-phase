"""Figure 5 — Map-free phasing where no matched map exists: 294 healthy plasma DNA libraries and two distant phyla.

Deterministic (fixed jitter seed); reads only committed artefacts:
  results/track6_healthy_cfdna_population.json   (294 libraries from 278 people, equal 50,000 events each)
  results/track5_cross_phylum_uv.json            (Drosophila and C. elegans UV CPD maps)
  results/track5_stage_and_sequence_qc.json      (fly dyad-map symmetry check)
Writes figures/fig5_cfdna_crossphylum.{png,pdf}.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle_phase as S

S.setup()

# ================================================================ data
t6 = S.load("track6_healthy_cfdna_population.json")
t5 = S.load("track5_cross_phylum_uv.json")
qc = S.load("track5_stage_and_sequence_qc.json")

DON = t6["donors"]
D = len(DON)
assert D == t6["n_donors_ok"] == 294 and all(d["n_sub"] == 50000 for d in DON)
COH = {"Cristiano_2019": "Cristiano", "Jiang_HCC_ctrl": "Jiang"}
coh = np.array([COH[d["cohort"]] for d in DON])
nC, nJ = int((coh == "Cristiano").sum()), int((coh == "Jiang").sum())
assert (nC, nJ) == (262, 32)
PEOPLE = {(d["cohort"], d["sample_name"].removesuffix("_Rep")) for d in DON}  # 16 entries are repeat libraries
assert len(PEOPLE) == 278 and sum(d["sample_name"].endswith("_Rep") for d in DON) == D - len(PEOPLE) == 16


def dcol(ch: str, key: str) -> np.ndarray:
    return np.array([d[ch][key] for d in DON], float)


s0, s0w = dcol("rank12", "signed_0deg"), dcol("WW-SS", "signed_0deg")
ph, phw = dcol("rank12", "phi_deg"), dcol("WW-SS", "phi_deg")
R, Rw = dcol("rank12", "R_nb"), dcol("WW-SS", "R_nb")
length = np.array([d["median_short_len_bp"] for d in DON], float)
null = t6["matched_nsub_human_null"]
nul = np.array(null["replicate_signed_0deg"], float)
pop = t6["population_summary"]
comb = pop["combined_healthy"]
cvj = pop["Cristiano_vs_Jiang_rank12"]
pd12 = comb["rank12"]["phase_distribution"]
pdww = comb["WW-SS"]["phase_distribution"]
assert (s0 > 0).all() and abs(s0.mean() - comb["rank12"]["signed_0deg_mean"]) < 1e-5
n_r12, n_ww = int((R >= 2).sum()), int((Rw >= 2).sum())
n_wwJ = int(((Rw >= 2) & (coh == "Jiang")).sum())
assert (n_r12, n_ww, n_wwJ) == (294, 185, 12)
assert (int((np.abs(ph) <= 15).sum()), int((np.abs(ph) <= 10).sum())) == (294, 293)
assert round(R.min(), 2) == 3.88 and round(pd12["circular_sd_deg"], 1) == 3.4 and round(pdww["circular_sd_deg"], 1) == 5.2
assert round(cvj["ratio_signed_0deg_mean"], 2) == 1.18
r_len = comb["corr_rank12_with_median_short_len_bp"]
pr = comb["partial_corr_rank12_median_short_len_given_gc_and_cohort"]
assert abs(np.corrcoef(length, s0)[0, 1] - r_len) < 2e-3

dm = t5["drosophila_GSE267055"]
ce = t5["celegans_GSE280347"]
dm6 = dm["A1_mapfree_by_kmer"]["6mer"]
br = dm["withheld_S2_dyad_bridge"]
assert br["n_valid_s2_dyads"] == 428003 and br["locked_shift_bp"] == 0
STR = ce["primary_0h_CPD_by_PATC_stratum"]
W6 = STR["outside_PATC_strict_100"]["6mer"]
W275 = STR["outside_PATC_275"]["6mer"]  # pre-specified primary stratum
nd_dm = dm["matched_N_pseudo_event_null"]["paired_two_arm_diff"]["sd_signed_diff_0deg"]
nd_ce = ce["matched_N_pseudo_event_null_outside_PATC_275"]["paired_two_arm_diff"]["sd_signed_diff_0deg"]


def pc(block: dict, key: str):
    """(s0, lo, hi, phi, phi_lo, phi_hi, swap P) of a cells-minus-naked contrast, rank-12."""
    r = (block["paired_contrasts"][key] if "paired_contrasts" in block else block[key])["rank12"]
    lo, hi = r["signed_diff_0deg_boot95_ci"]
    plo, phi_ = r["phi_diff_boot95_ci_deg"]
    return r["signed_diff_0deg"], lo, hi, r["phi_diff_deg"], plo, phi_, r["p_swap_two_sided"]


def arm(block: dict, key: str):
    r = block["arms"][key]["rank12"]
    return (r["signed_0deg"], *r["signed_0deg_boot95_ci"])


FLY = [pc(dm6, f"UV0hr_Rep{i}_minus_Naked") for i in (1, 2)]
FLYP = pc(dm6, "UV0hr_Pooled_minus_Naked")
WORM = [pc(W275, f"CPD_0h_Rep{i}_minus_nak_Rep{i}") for i in (1, 2)]
assert all(x[1] > 0 and abs(x[3]) < 30 and x[6] <= 0.001 for x in FLY + WORM)
bp = br["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]
dphi = abs(FLYP[3] - bp["phi_diff_deg"])
assert abs(dphi - t5["verdicts"]["drosophila_primary_6mer"]["fly_bridge_dphi_deg"]) < 0.02
rep_dphi = [t5["verdicts"]["drosophila_primary_6mer"][f"fly_bridge_dphi_rep{i}_deg"] for i in (1, 2)]
nakb = br["arms"]["Naked_DNA"]

# ================================================================ legend
KM = ("6mer", "4mer", "3mer")
OUTS = ("outside_PATC_strict_100", "outside_PATC_275", "whole_genome")
CPK = [f"CPD_0h_Rep{i}_minus_nak_Rep{i}" for i in (1, 2)]
NUK = [f"CPD_noUV_Rep{i}_minus_nak_Rep{i}" for i in (1, 2)]
EFF = [pc(STR[o][k], c)[0] for o in OUTS for k in KM for c in CPK]  # cells minus naked, every configuration
SPLIT = abs(np.array([arm(STR[o][k], "CPD_nak_Rep2")[0] - arm(STR[o][k], "CPD_nak_Rep1")[0] for o in OUTS for k in KM]))
CTRL = [arm(STR[o][k], f"CPD_{c}_Rep{i}") for o in OUTS for k in KM for c in ("nak", "noUV") for i in (1, 2)]
n_in, n_out = sum(c[2] < 0 for c in CTRL), sum(c[1] > 0 for c in CTRL)
assert len(CTRL) == 36 and min(EFF) > 0.06 and max(abs(c[0]) for c in CTRL) < 0.04
fnk = [arm(dm["A1_mapfree_by_kmer"][k], "Naked_DNA") for k in KM]
assert all(c[2] < 0 for c in fnk)
LEG_TITLE = ("Fig. 5 | One mouse-trained template reads nucleosome rotation in healthy human plasma DNA, "
             "and in fly and worm, without a matched nucleosome map.")
LEG = [
    "Apart from the check in d, every estimate is map-free: the DNA sequence around pooled events is projected onto the frozen mouse template. "
    "The main measure is the signed amplitude s₀ (positive = events favour outward-facing minor grooves, negative = "
    "inward, 0 = none); selectivity R is descriptive.",
    f"a) Short plasma DNA fragment ends: {D} libraries from {len(PEOPLE)} healthy people (16 sequenced twice), 50,000 ends each. "
    f"Every library (dot) is positive and far above {null['n_reps']} null data sets of the same size (grey). Amplitude is "
    f"{cvj['ratio_signed_0deg_mean']:.2f} times higher in the Cristiano cohort (dark) than in Jiang (light) and falls "
    f"with fragment length (r = {S.num(r_len)}; {S.num(pr['r'])} after adjusting for GC content and cohort), so a "
    "cancer comparison would need both controlled. Lengths are whole base pairs, spread sideways for visibility.",
    f"b) The same libraries and events scored by both templates. Left: rank-12 clears the descriptive R = 2 cut-off in all {n_r12}, "
    f"single-channel WW/SS in {n_ww} (shaded: libraries only rank-12 detects). Right: both put every library within 30° of "
    f"outward, more tightly with rank-12 (SD {pd12['circular_sd_deg']:.1f}°) than with WW/SS ({pdww['circular_sd_deg']:.1f}°).",
    "c) The same 16 weights across about 700 million years of evolution (tree not to scale). Phase and s₀ with 95% "
    "intervals; the human bars show the central 95% of libraries. Fly and worm values are UV cyclobutane pyrimidine dimers "
    "(CPD) in cells minus naked DNA, two replicates each; grey diamonds = naked DNA alone, slightly but significantly inward in the fly. "
    "Grey bands in the s₀ column: 95% range expected from sampling noise.",
    f"d) Check against a fly nucleosome map not used for the prediction ({br['n_valid_s2_dyads']:,} dyads, S2 cells). "
    f"Left: overlaid on that map, CPDs favour outward grooves in cells but not on naked DNA. Right: for pooled replicates the "
    f"map's phase ({S.sg(bp['phi_diff_deg'])}, vermilion; 95% interval {S.sg(bp['phi_diff_boot95_ci_deg'][0], 0)} to {S.sg(bp['phi_diff_boot95_ci_deg'][1], 0)}) lies {dphi:.1f}° from the map-free "
    f"prediction ({S.sg(FLYP[3])}, purple); the gap is {rep_dphi[0]:.0f}° and {rep_dphi[1]:.0f}° for each replicate "
    "alone. The fly No-UV library has no coordinates, so naked DNA is its only control.",
    f"e) Worm controls: s₀ of naked DNA and unirradiated cells, two replicates each, by genome region and length of sequence matching. Inside "
    "periodic A/T clusters (PATCs) they can look strongly minor-groove-in. Elsewhere they are small but not exactly null "
    f"({n_in} of {len(CTRL)} intervals lie wholly below 0, {n_out} above), and replicate libraries of naked DNA differ by {SPLIT.min():.2f} to {SPLIT.max():.2f}; "
    f"the cells-minus-naked effect (purple band, {min(EFF):.2f} to {max(EFF):.2f}) is larger.",
    "f) Worm CPD, cells minus naked DNA: positive in both replicates in the prespecified primary test (top) and under every "
    "sequence match and PATC cut-off, unlike unirradiated cells. Repair time points are descriptive, (6-4) photoproducts "
    "exploratory, and amplitudes depend on sequencing depth, so rows are not comparable in size. C. elegans has no "
    "base-pair-resolution chemical nucleosome map.",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 6.50
H = PANEL_H + leg_h + 0.06
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


rng = np.random.default_rng(5)
C_DARK, C_LIGHT = "#8F3B00", "#F0A15E"  # Cristiano / Jiang (both minor-groove-out hues)
ccol = {"Cristiano": C_DARK, "Jiang": C_LIGHT}

# ================================================================ (a) donor population
L(0.05, 0.17, "a", f"{D} healthy plasma DNA libraries")
YT, HT, YL = 0.34, 1.62, (-0.05, 0.32)
axn = ax_at(0.50, YT, 0.46, HT)
axn.scatter(rng.uniform(-1, 1, nul.size), nul, s=2.2, color="#9A9A9A", lw=0)
axn.set_xlim(-1.5, 1.5)
axn.set_xticks([])
axn.set_ylabel("signed amplitude s₀", labelpad=1)
axn.text(0, 0.045, "null\n(n = 200)", ha="center", va="bottom", fontsize=S.SMALL - 0.8, color="#666666", linespacing=1.0)
axm = ax_at(0.98, YT, 1.40, HT)
for c in ("Cristiano", "Jiang"):
    m = coh == c
    axm.scatter(length[m] + rng.uniform(-0.28, 0.28, m.sum()), s0[m], s=5 if c == "Cristiano" else 8, color=ccol[c],
                alpha=0.8, lw=0.3, edgecolors="white", zorder=3 if c == "Jiang" else 2)
sl, ic = np.polyfit(length, s0, 1)
xx = np.array([139.7, 144.3])
axm.plot(xx, sl * xx + ic, color=S.INK, lw=0.8, ls=(0, (3, 2)), zorder=4)
axm.text(144.5, 0.308, f"r = {S.num(r_len)}", fontsize=S.SMALL - 0.4, ha="right", va="top")
axm.set_xlim(139.5, 144.6)
axm.set_xticks(range(140, 145))
axm.set_xlabel("median short-fragment length (bp)")
axh = ax_at(2.42, YT, 0.52, HT)
bins = np.arange(0.13, 0.311, 0.008)
for c in ("Cristiano", "Jiang"):
    h_, e_ = np.histogram(s0[coh == c], bins=bins, density=True)
    axh.fill_betweenx(np.repeat(e_, 2)[1:-1], 0, np.repeat(h_, 2), color=ccol[c], alpha=0.75, lw=0)
axh.set_xticks([])
axh.set_xlim(0, None)
axh.text(0.08, 0.262, f"Cristiano\n(n = {nC})", fontsize=S.SMALL - 0.6, color=C_DARK, transform=axh.get_yaxis_transform(),
         va="bottom", linespacing=1.0)
axh.text(0.08, 0.128, f"Jiang\n(n = {nJ})", fontsize=S.SMALL - 0.6, color="#C06A1E", transform=axh.get_yaxis_transform(),
         va="top", linespacing=1.0)
for a_ in (axn, axm, axh):
    a_.set_ylim(*YL)
    a_.axhline(0, color="#BBBBBB", lw=0.6, zorder=0)
for a_ in (axm, axh):
    a_.set_yticks([])
    a_.spines["left"].set_visible(False)
axh.spines["bottom"].set_visible(False)

# ================================================================ (b) head-to-head
L(3.18, 0.17, "b", "Rank-12 versus WW/SS, same libraries and events")
ax = ax_at(3.58, YT, 1.62, HT)
ax.add_patch(Rectangle((0.8, 2), 1.2, 22, fc=S.MAPFREE_L, alpha=0.35, lw=0, zorder=0))
ax.plot([0.8, 16], [0.8, 16], color="#BBBBBB", lw=0.6, zorder=1)
ax.axvline(2, color="#777777", lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.axhline(2, color="#777777", lw=0.7, ls=(0, (3, 2)), zorder=1)
for c, mk in (("Cristiano", "o"), ("Jiang", "^")):
    m = coh == c
    ax.scatter(Rw[m], R[m], s=6 if mk == "o" else 10, marker=mk, color=S.MAPFREE if mk == "o" else "white",
               edgecolors="white" if mk == "o" else S.MAPFREE, lw=0.3 if mk == "o" else 0.7, zorder=3)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.8, 7)
ax.set_ylim(1.5, 24)
for a_, tk in ((ax.xaxis, [1, 2, 5]), (ax.yaxis, [2, 5, 10, 20])):
    a_.set_ticks(tk)
    a_.set_ticklabels([str(v) for v in tk])
    a_.set_minor_formatter(plt.NullFormatter())
ax.set_xlabel("selectivity R, WW/SS")
ax.set_ylabel("selectivity R, rank-12", labelpad=0)
ax.text(0.86, 22, f"only rank-12\n{D - n_ww} libraries", fontsize=S.SMALL - 0.4, color=S.MAPFREE, va="top", linespacing=1.05)
ax.text(6.8, 22, f"both\n{n_ww}", fontsize=S.SMALL - 0.4, ha="right", va="top", linespacing=1.05)
ax.text(6.6, 2.15, "R = 2", fontsize=S.SMALL - 1, color="#777777", ha="right", va="bottom")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=S.MAPFREE, label="Cristiano"),
                   Line2D([], [], marker="^", ls="", ms=3, mfc="white", mec=S.MAPFREE, mew=0.7, label="Jiang")],
          loc="lower right", bbox_to_anchor=(1.02, 0.19), fontsize=S.SMALL - 1, handletextpad=0.1, labelspacing=0.2,
          borderaxespad=0.1)
ax = ax_at(5.62, YT, 1.35, HT)
b_ = np.arange(-20, 20.1, 1.5)
ax.hist(ph, bins=b_, color=S.MAPFREE, alpha=0.85, lw=0)
ax.hist(phw, bins=b_, histtype="step", color="#8E72C4", lw=1.2)
ax.axvline(0, color=S.INK, lw=0.6, ls=(0, (2, 2)))
ax.set_xlim(-20, 20)
ax.set_xticks([-15, 0, 15])
ax.set_xticklabels(["−15°", "0°", "+15°"])
ax.set_xlabel("library phase φ (0° = out)")
ax.set_ylabel("libraries", labelpad=1)
ax.text(0.02, 0.98, f"rank-12\nSD {pd12['circular_sd_deg']:.1f}°", transform=ax.transAxes, fontsize=S.SMALL - 0.4,
        color=S.MAPFREE, va="top", linespacing=1.05)
ax.text(0.98, 0.98, f"WW/SS\nSD {pdww['circular_sd_deg']:.1f}°", transform=ax.transAxes, fontsize=S.SMALL - 0.4,
        color="#8E72C4", va="top", ha="right", linespacing=1.05)

# ================================================================ (c) transfer across phyla
Y2 = 2.54
L(0.05, Y2, "c", "One mouse template, ~700 million years of transfer")
YC, HC = Y2 + 0.14, 1.36
ypos = {"mouse": 0.0, "human": 1.0, "fly1": 2.15, "fly2": 2.85, "worm1": 4.0, "worm2": 4.7}
YLC = (5.15, -0.45)
axt = ax_at(0.08, YC, 1.82, HC)
axt.set_xlim(0, 10)
axt.set_ylim(*YLC)
axt.axis("off")
yf, yw = 2.5, 4.35
tr = dict(color=S.INK, lw=0.9, solid_capstyle="round")
for xs, ys in (([2.6, 4.2], [0, 0]), ([2.6, 4.2], [1, 1]), ([2.6, 2.6], [0, 1]), ([0.5, 2.6], [0.5, 0.5]),
               ([1.9, 4.2], [yf, yf]), ([1.9, 4.2], [yw, yw]), ([1.9, 1.9], [yf, yw]), ([0.5, 1.9], [3.42, 3.42]),
               ([0.5, 0.5], [0.5, 3.42])):
    axt.plot(xs, ys, **tr)
axt.text(0.75, 1.95, "~700 Myr", fontsize=S.SMALL - 0.8, color="#555555", va="center")
axt.text(4.4, 0, "mouse", fontsize=S.SMALL, va="center", color=S.MAPFREE, fontweight="bold")
axt.text(4.4, 1, "human plasma", fontsize=S.SMALL, va="center")
axt.text(4.4, yf, "fly", fontsize=S.SMALL, va="center")
axt.text(4.4, yw, "worm", fontsize=S.SMALL, va="center")
for k, lab in (("fly1", "rep. 1"), ("fly2", "rep. 2"), ("worm1", "rep. 1"), ("worm2", "rep. 2")):
    axt.text(9.9, ypos[k], lab, fontsize=S.SMALL - 0.8, va="center", ha="right", color="#555555")
rows = [("human", (pd12["circular_mean_deg"], *np.percentile(ph, [2.5, 97.5])),
         (s0.mean(), *np.percentile(s0, [2.5, 97.5])), null["sd_signed_0deg"], [])]
rows += [(f"fly{i + 1}", (x[3], x[4], x[5]), x[:3], nd_dm, [arm(dm6, "Naked_DNA")[0]])
         for i, x in enumerate(FLY)]
rows += [(f"worm{i + 1}", (x[3], x[4], x[5]), x[:3], nd_ce, [arm(W275, f"CPD_nak_Rep{i + 1}")[0]]) for i, x in enumerate(WORM)]
axp = ax_at(1.98, YC, 0.98, HC)
axs = ax_at(3.12, YC, 1.10, HC)
axp.axvspan(-30, 30, color="#F0F0F0", lw=0)
for k, (p, plo, phi_), (v, lo, hi), sd, nk in rows:
    y = ypos[k]
    axp.plot([plo, phi_], [y, y], color=S.MAPFREE, lw=1.1)
    axp.plot([p], [y], "D", ms=3.4, color=S.MAPFREE)
    axs.add_patch(Rectangle((-1.96 * sd, y - 0.28), 3.92 * sd, 0.56, fc="#E3E3E3", lw=0))
    for q in nk:
        axs.plot([q], [y], "d", ms=3.2, color=S.NAKED)
    axs.plot([lo, hi], [y, y], color=S.MAPFREE, lw=1.1)
    axs.plot([v], [y], "D", ms=3.4, color=S.MAPFREE)
axp.axvline(0, color=S.OUT, lw=0.8)
axs.axvline(0, color="#777777", lw=0.6)
axp.set_xlim(-40, 40)
axp.set_xticks([-30, 0, 30])
axp.set_xticklabels(["−30°", "0°", "+30°"])
axp.set_xlabel("phase φ (0° = out)")
axs.set_xlim(-0.05, 0.25)
axs.set_xticks([0, 0.1, 0.2])
axs.set_xlabel("signed amplitude s₀")
for a_ in (axp, axs):
    a_.set_ylim(*YLC)
    a_.set_yticks([])
    a_.spines["left"].set_visible(False)
axp.text(0, 0, "template learned here", fontsize=S.SMALL - 0.8, color=S.MAPFREE, ha="center", va="center", style="italic",
         bbox=dict(fc="white", ec="none", pad=0.6))

# ================================================================ (d) fly bridge
L(4.45, Y2, "d", "Checked on a withheld fly map")
ax = ax_at(5.02, YC + 0.06, 0.98, HC - 0.06)
BR = [("UV0hr_Rep1", "cells\nrep. 1", S.OUT), ("UV0hr_Rep2", "cells\nrep. 2", S.OUT), ("Naked_DNA", "naked\nDNA", S.NAKED)]
for i, (k, lab, col) in enumerate(BR):
    v = 100 * br["arms"][k]["signed_0deg_amp"]
    lo, hi = (100 * q for q in br["arms"][k]["signed_0deg_boot95_ci"])
    ax.bar([i], [v], width=0.62, color=col, alpha=0.85, lw=0)
    ax.plot([i, i], [lo, hi], color=S.INK, lw=0.9)
assert br["arms"]["Naked_DNA"]["signed_0deg_boot95_ci"][0] < 0 < br["arms"]["Naked_DNA"]["signed_0deg_boot95_ci"][1]
ax.axhline(0, color=S.INK, lw=0.6)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(-1.0, 2.2)
ax.set_yticks([-1, 0, 1, 2])
ax.set_yticklabels(["−1%", "0", "+1%", "+2%"])
ax.set_xticks(range(3))
ax.set_xticklabels([b[1] for b in BR], fontsize=S.SMALL - 0.6, linespacing=1.0)
ax.tick_params(axis="x", length=0)
ax.spines["bottom"].set_visible(False)
ax.set_ylabel("signed amplitude\non the fly map", labelpad=0, linespacing=1.0)
axd = fig.add_axes([6.10 / S.FIG_W, (H - YC - 0.16 - 0.86) / H, 0.86 / S.FIG_W, 0.86 / H], projection="polar")
axd.set_theta_zero_location("N")
axd.set_theta_direction(-1)
axd.set_ylim(0, 1)
axd.set_yticks([])
axd.set_xticks(np.radians([0, 90, 180, 270]))
axd.set_xticklabels([])
axd.grid(color=S.GRID, lw=0.5)
axd.spines["polar"].set_color("#BBBBBB")
axd.spines["polar"].set_linewidth(0.5)
for lo, hi, col, rad, al in ((*bp["phi_diff_boot95_ci_deg"], S.OUT_L, 1.0, 0.55), (FLYP[4], FLYP[5], S.MAPFREE_L, 0.78, 0.95)):
    th = np.radians(np.linspace(lo, lo + S.arc_width(lo, hi), 50))
    axd.fill_between(th, 0, rad, color=col, alpha=al, lw=0)
for p_, col, rad in ((bp["phi_diff_deg"], S.OUT, 0.97), (FLYP[3], S.MAPFREE, 0.76)):
    axd.annotate("", xy=(math.radians(p_), rad), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, mutation_scale=5, shrinkA=0, shrinkB=0))
fig.text(6.53 / S.FIG_W, 1 - (YC + 0.12) / H, "0° (out)", fontsize=S.SMALL - 0.8, ha="center", va="bottom")
fig.text(6.53 / S.FIG_W, 1 - (YC + 1.16) / H, "±180° (in)", fontsize=S.SMALL - 0.8, ha="center", va="bottom")
for dy, txt, col in ((1.28, f"fly map {S.sg(bp['phi_diff_deg'])}", S.OUT), (1.41, f"map-free {S.sg(FLYP[3])}", S.MAPFREE)):
    fig.text(6.53 / S.FIG_W, 1 - (YC + dy) / H, txt, fontsize=S.SMALL - 0.4, color=col, ha="center", va="bottom")

# ================================================================ (e) PATC trap
Y3 = 4.50
L(0.05, Y3, "e", "C. elegans controls: naked and unirradiated")
YE, HE = Y3 + 0.38, 1.22
ARMS = [("CPD_nak_Rep1", "o"), ("CPD_nak_Rep2", "o"), ("CPD_noUV_Rep1", "s"), ("CPD_noUV_Rep2", "s")]


def ctrl_panel(x, w, groups, ylim, yticks, ylabels):
    ax = ax_at(x, YE, w, HE)
    x0, tk, tl = 0.0, [], []
    for st, kms, head in groups:
        g0 = x0
        for km in kms:
            for j, (k, mk) in enumerate(ARMS):
                v, lo, hi = arm(STR[st][km], k)
                col = S.IN if hi < 0 else S.OUT if lo > 0 else "#8A8A8A"
                ax.plot([x0 + j] * 2, [lo, hi], color=col, lw=0.8)
                ax.plot([x0 + j], [v], mk, ms=2.3, color=col, mec=col, mfc=col if mk == "o" else "white", mew=0.7,
                        zorder=3)
            tk.append(x0 + 1.5)
            tl.append(km[0])
            x0 += 4.9
        ax.add_patch(Rectangle((g0 - 0.9, ylim[0]), x0 - g0 - 0.2, ylim[1] - ylim[0], fc="#F6F6F6", lw=0, zorder=0))
        ax.text((g0 + x0 - 1.9) / 2, ylim[1] * 1.03, head, ha="center", va="bottom", fontsize=S.SMALL - 0.8, linespacing=1.0)
        x0 += 1.6
    ax.axhline(0, color="#555555", lw=0.6, zorder=1)
    ax.set_xlim(-1.1, x0 - 2.4)
    ax.set_ylim(*ylim)
    ax.set_xticks(tk)
    ax.set_xticklabels(tl, fontsize=S.SMALL - 0.6)
    ax.tick_params(axis="x", length=0, pad=1)
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels)
    ax.spines["bottom"].set_visible(False)
    return ax


axi = ctrl_panel(0.52, 0.48, [("inside_PATC_100", ("6mer", "4mer"), "inside\nPATCs")], (-0.32, 0.17),
                 [-0.3, -0.2, -0.1, 0, 0.1], ["−0.3", "−0.2", "−0.1", "0", "+0.1"])
axi.set_ylabel("signed amplitude s₀", labelpad=1)
axo = ctrl_panel(1.50, 1.58, [("outside_PATC_strict_100", KM, "PATC\n< 100"), ("outside_PATC_275", KM, "PATC\n< 275"),
                              ("whole_genome", KM, "whole\ngenome")], (-0.07, 0.16), [-0.05, 0, 0.05, 0.1, 0.15],
                 ["−0.05", "0", "+0.05", "+0.10", "+0.15"])
axo.axhspan(min(EFF), max(EFF), color=S.MAPFREE_L, alpha=0.75, lw=0, zorder=0.5)
axo.text(0.5, (min(EFF) + max(EFF)) / 2, "cells − naked DNA", transform=axo.get_yaxis_transform(), ha="center",
         va="center", fontsize=S.SMALL - 0.6, color=S.MAPFREE)
fig.text(1.79 / S.FIG_W, 1 - (YE + HE + 0.28) / H, "sequence matching (k-mer length)", fontsize=S.SMALL - 0.4, ha="center", va="bottom")
axo.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.5, color="#8A8A8A", label="naked DNA"),
                    Line2D([], [], marker="s", ls="", ms=2.5, mfc="white", mec="#8A8A8A", mew=0.7, label="no-UV cells"),
                    Line2D([], [], color=S.IN, lw=1.2, label="below 0"),
                    Line2D([], [], color=S.OUT, lw=1.2, label="above 0")],
           loc="upper center", bbox_to_anchor=(0.30, -0.235), ncol=4, fontsize=S.SMALL - 1.0, handletextpad=0.3,
           columnspacing=0.8, borderaxespad=0, handlelength=0.8)

# ================================================================ (f) worm forest
L(3.22, Y3, "f", "C. elegans: cells minus naked DNA, both replicates")
ax = ax_at(5.02, Y3 + 0.19, 1.92, 1.44)
RT = ce["descriptive_CPD_repair_timecourse_outside_PATC"]
X64 = ce["exploratory_64PP_outside_PATC"]


def two(block, keys):
    return [pc(block, k)[:3] for k in keys]


rowsf = [("primary: PATC < 275, 6-mer", two(W275, CPK), S.MAPFREE, True),
         ("4-mer", two(STR["outside_PATC_275"]["4mer"], CPK), S.MAPFREE, False),
         ("3-mer", two(STR["outside_PATC_275"]["3mer"], CPK), S.MAPFREE, False),
         ("PATC < 100, 6-mer", two(W6, CPK), S.MAPFREE, False),
         ("whole genome, 6-mer", two(STR["whole_genome"]["6mer"], CPK), S.MAPFREE, False),
         None,
         ("no-UV cells, PATC < 275, 6-mer", two(W275, NUK), "#777777", False),
         None]
rowsf += [(f"CPD after {h} h (descriptive)",
           [pc({"k": RT[f"CPD_{h}h_Rep{i}"]["minus_naked"]}, "k")[:3] for i in (1, 2)], "#9575CD", False) for h in (8, 24, 48)]
rowsf += [None, ("(6-4) photoproducts (exploratory)",
                 two(X64, [f"64PP_0h_Rep{i}_minus_nak_Rep{i}" for i in (1, 2)]), "#9575CD", False)]
y = 0.0
ax.axvspan(-1.96 * nd_ce, 1.96 * nd_ce, color="#E9E9E9", lw=0)
for r in rowsf:
    if r is None:
        y += 0.35
        continue
    lab, vals, col, prim = r
    if prim:
        ax.axhspan(y - 0.47, y + 0.47, color=S.MAPFREE_L, alpha=0.4, lw=0)
    for i, (v, lo, hi) in enumerate(vals):
        yy = y + (-0.19 if i == 0 else 0.19)
        ax.plot([lo, hi], [yy, yy], color=col, lw=0.9)
        ax.plot([v], [yy], "D" if i == 0 else "o", ms=2.9, mfc=col if i == 0 else "white", mec=col, mew=0.8, zorder=3)
    ax.text(-0.066, y, lab, fontsize=S.SMALL - 0.4, ha="right", va="center", fontweight="bold" if prim else "normal",
            color=S.INK if col != "#777777" else "#666666")
    y += 1.0
ax.axvline(0, color="#777777", lw=0.6)
ax.set_xlim(-0.06, 0.24)
ax.set_ylim(y - 0.35, -0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.1, 0.2])
ax.set_xlabel("signed amplitude s₀ (cells − naked)")
ax.legend(handles=[Line2D([], [], marker="D", ls="", ms=2.9, color=S.MAPFREE, label="rep. 1"),
                   Line2D([], [], marker="o", ls="", ms=2.9, mfc="white", mec=S.MAPFREE, mew=0.8, label="rep. 2"),
                   Rectangle((0, 0), 1, 1, fc="#E9E9E9", label="noise (95%)")],
          loc="lower right", bbox_to_anchor=(1.02, 0.985), ncol=3, fontsize=S.SMALL - 1.0, handletextpad=0.3,
          columnspacing=0.9, borderaxespad=0.0, handlelength=0.9, handleheight=0.6)

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig5_cfdna_crossphylum")
print("height (in):", round(H, 2))
