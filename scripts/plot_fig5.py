"""Figure 5 — Map-free phasing where no matched map exists: plasma DNA from 278 healthy plasma samples and two distant phyla.

Deterministic (fixed jitter seed); reads only committed artefacts:
  results/track6_healthy_cfdna_population.json   (per-library values, equal 50,000 events each)
  results/track6_unique_donors_summary.json      (278 samples = unique base sample IDs, one library each; 16 repeat-library pairs)
  results/track5_cross_phylum_uv.json            (Drosophila and C. elegans UV CPD maps)
  results/track5_stage_and_sequence_qc.json      (fly dyad-map symmetry check)
  results/track5_posthoc_equal_depth.json        (post-hoc depth, read-weighting and replicate-pairing check)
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
ph5 = S.load("track5_posthoc_equal_depth.json")

uq = S.load("track6_unique_donors_summary.json")
LIBS = t6["donors"]
DON = [d for d in LIBS if not d["sample_name"].endswith("_Rep")]  # one primary library per base sample ID
D, NL = len(DON), len(LIBS)
assert (D, NL) == (uq["n_unique_individuals"], uq["n_libraries_total"]) == (278, 294)
assert all(d["n_sub"] == 50000 for d in LIBS)
REP = uq["technical_repeat_pairs_16"]
PAIRS = np.array([[x["primary_s0_r12"], x["repeat_s0_r12"]] for x in REP["pairs"]])
assert len(PAIRS) == 16 == NL - D
COH = {"Cristiano_2019": "Cristiano", "Jiang_HCC_ctrl": "Jiang"}
coh = np.array([COH[d["cohort"]] for d in DON])
nC, nJ = int((coh == "Cristiano").sum()), int((coh == "Jiang").sum())
assert (nC, nJ) == (uq["n_unique_cristiano"], uq["n_unique_jiang"]) == (246, 32)


def dcol(ch: str, key: str) -> np.ndarray:
    return np.array([d[ch][key] for d in DON], float)


s0, s0w = dcol("rank12", "signed_0deg"), dcol("WW-SS", "signed_0deg")
ph, phw = dcol("rank12", "phi_deg"), dcol("WW-SS", "phi_deg")
R, Rw = dcol("rank12", "R_nb"), dcol("WW-SS", "R_nb")
length = np.array([d["median_short_len_bp"] for d in DON], float)
null = t6["matched_nsub_human_null"]
nul = np.array(null["replicate_signed_0deg"], float)
usum = uq["unique_individuals_summary"]
comb = usum["combined_278"]
cvj = usum["Cristiano_246_vs_Jiang_32_rank12"]
pd12 = comb["rank12"]["phase_distribution"]
pdww = comb["WW-SS"]["phase_distribution"]
sd12, sdww = comb["rank12"]["signed_0deg_sd"], comb["WW-SS"]["signed_0deg_sd"]
assert (s0 > 0).all() and (s0w > 0).all() and np.abs(phw).max() < 30 and np.abs(ph).max() < 15
assert abs(s0.mean() - comb["rank12"]["signed_0deg_mean"]) < 1e-5
assert abs(s0.std(ddof=1) - sd12) < 1e-4 and abs(s0w.std(ddof=1) - sdww) < 1e-4
n_r12, n_ww = int((R >= 2).sum()), int((Rw >= 2).sum())
assert (n_r12, n_ww) == (comb["rank12"]["n_R_nb_ge_2"], comb["WW-SS"]["n_R_nb_ge_2"]) == (278, 178)
assert [f"{v:.1f}" for v in (pd12["circular_sd_deg"], pdww["circular_sd_deg"])] == ["3.4", "5.1"]
assert [f"{v:.3f}" for v in (sd12, sdww)] == ["0.017", "0.024"]
sd_rep, sd_null = REP["rank12_per_library_sd_from_repeats"], REP["matched_50k_null_sd_rank12"]
assert (f"{sd_rep:.4f}", f"{sd_null:.4f}") == ("0.0101", "0.0112")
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

# post-hoc check: equal read depth before collapsing, and read-weighted (uncollapsed) thinning
MODES = ("equal_depth_6mer", "read_weighted_6mer")
PAIR4 = [f"Rep{i}_minus_Nak{j}" for i in (1, 2) for j in (1, 2)]
W_PH = {m: ph5["celegans_ce11"]["strata"]["outside_PATC_275"][m] for m in MODES}
PH_W = {m: [pc(W_PH[m], k) for k in PAIR4] for m in MODES}
PH_NU = {m: [pc(W_PH[m], f"NoUV{i}_minus_Nak{i}") for i in (1, 2)] for m in MODES}
PH_F = {m: [pc(ph5["drosophila_dm6"][m], f"Rep{i}_minus_Naked") for i in (1, 2)] for m in MODES}
assert all(x[1] > 0 and abs(x[3]) < 12 and x[6] <= 0.001 for d in (PH_W, PH_F) for v in d.values() for x in v)
assert all(q[0] > p[0] for m in MODES for p, q in zip(FLY, PH_F[m]))  # stronger than the primary run ...
assert all(q[0] > p[0] for m in MODES for p, q in zip(WORM, (PH_W[m][0], PH_W[m][3])))  # ... same pairings
assert [f"{x[0]:.3f}" for x in PH_F["read_weighted_6mer"]] == ["0.204", "0.177"]

NU_4 = pc(ph5["celegans_ce11"]["strata"]["outside_PATC_275"]["equal_depth_4mer"], "NoUV2_minus_Nak2")
NU_RW = PH_NU["read_weighted_6mer"][0]
assert all(x[1] < 0 < x[2] for x in PH_NU["equal_depth_6mer"])  # both no-UV pairs span zero at 6-mer equal depth
assert NU_RW[1] > 0 > NU_4[2]  # the two exceptions exclude zero, in opposite directions

# ================================================================ legend
KM = ("6mer", "4mer", "3mer")
OUTS = ("outside_PATC_275", "outside_PATC_strict_100", "whole_genome")
CPK = [f"CPD_0h_Rep{i}_minus_nak_Rep{i}" for i in (1, 2)]
NUK = [f"CPD_noUV_Rep{i}_minus_nak_Rep{i}" for i in (1, 2)]
EFF = [pc(STR[o][k], c)[0] for o in OUTS for k in KM for c in CPK]  # cells minus naked, every configuration
SPLIT = abs(np.array([arm(STR[o][k], "CPD_nak_Rep2")[0] - arm(STR[o][k], "CPD_nak_Rep1")[0] for o in OUTS for k in KM]))
CTRL = [arm(STR[o][k], f"CPD_{c}_Rep{i}") for o in OUTS for k in KM for c in ("nak", "noUV") for i in (1, 2)]
n_in, n_out = sum(c[2] < 0 for c in CTRL), sum(c[1] > 0 for c in CTRL)
assert len(CTRL) == 36 and min(EFF) > 0.06 and max(abs(c[0]) for c in CTRL) < 0.04
fnk = [arm(dm["A1_mapfree_by_kmer"][k], "Naked_DNA") for k in KM]
assert all(c[2] < 0 for c in fnk)
LEG_TITLE = (f"Fig. 5 | {S.TOOL}, with one mouse-trained template, reads nucleosome rotation in healthy human plasma DNA, "
             "and replicates published UV damage patterns in fly and worm without their nucleosome maps.")
LEG = [
    f"All estimates are from {S.TOOL}, without a map, except WW/SS in b and the fly-map values in d. The measure is the signed amplitude s₀: positive = events favour outward-facing "
    "minor grooves, negative = inward.",
    f"a) Short DNA fragment ends from {D} healthy plasma samples (dots; one library each, equal event numbers), with same-size null data (grey) "
    f"and {len(PAIRS)} repeat-library pairs (right). The shift between cohorts is about three times the biological spread within "
    "Cristiano, so studies must control for batch. Lengths are whole base pairs, spread sideways.",
    f"b) The same samples scored by {S.TOOL} and WW/SS: phase, amplitude, and how many pass the descriptive cut-off R ≥ 2.",
    "c) Phase and s₀ with 95% intervals (human: central 95% of samples; tree not to scale). Fly (Morledge-Hampton et al. "
    "2025, S2 cells) and worm (Kose et al. 2025, whole animals) show UV cyclobutane pyrimidine dimers (CPD), in vivo minus "
    "naked DNA. Open diamonds = post-hoc read-weighted check; grey diamonds = naked DNA alone; grey bands = sampling noise (95%).",
    "d) Fly check on an MNase-derived nucleosome map that the template never used. Left: CPD favour outward grooves in "
    f"cells. Right: phase on that map (vermilion, pooled; 95% interval {S.sg(bp['phi_diff_boot95_ci_deg'][0])} to "
    f"{S.sg(bp['phi_diff_boot95_ci_deg'][1])}) and from {S.TOOL} (purple); they differ by {rep_dphi[0]:.0f}° and {rep_dphi[1]:.0f}° in the single replicates.",
    "e) Worm controls. Inside periodic A/T clusters (PATC score ≥ 100) they can mimic a strong inward signal. Elsewhere "
    f"about a quarter of tests ({n_in} of {len(CTRL)}) show a small inward signal, opposite to the in vivo effect (purple band).",
    "f) Worm in vivo minus naked DNA. The post-hoc rows equalise read depth or weight by reads, for all four replicate pairings. "
    "Repair times are descriptive and (6-4) photoproducts exploratory. "
    "No-UV controls are null at 6-mer equal depth, with small shifts in opposite directions under read-weighted 6-mer "
    f"({S.sg(NU_RW[0], 3, unit='')}, Rep 1) or 4-mer equal depth ({S.sg(NU_4[0], 3, unit='')}, Rep 2).",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 6.86
H = PANEL_H + leg_h + 0.06
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


rng = np.random.default_rng(5)
C_DARK, C_LIGHT = "#8F3B00", "#F0A15E"  # Cristiano / Jiang (both minor-groove-out hues)
ccol = {"Cristiano": C_DARK, "Jiang": C_LIGHT}

# ================================================================ (a) donor population
L(0.05, 0.17, "a", f"DNA from {D} healthy plasma samples")
YT, HT, YL = 0.34, 1.62, (-0.05, 0.32)
axn = ax_at(0.50, YT, 0.40, HT)
axn.scatter(rng.uniform(-1, 1, nul.size), nul, s=2.2, color="#9A9A9A", lw=0)
axn.set_xlim(-1.5, 1.5)
axn.set_xticks([])
axn.set_ylabel(f"{S.TOOL} amplitude s₀", labelpad=1)
axn.text(0, 0.045, "null\n(n = 200)", ha="center", va="bottom", fontsize=S.SMALL - 0.8, color="#666666", linespacing=1.0)
axm = ax_at(0.92, YT, 1.18, HT)
for c in ("Cristiano", "Jiang"):
    m = coh == c
    axm.scatter(length[m] + rng.uniform(-0.28, 0.28, m.sum()), s0[m], s=5 if c == "Cristiano" else 8, color=ccol[c],
                alpha=0.8, lw=0.3, edgecolors="white", zorder=3 if c == "Jiang" else 2)
sl, ic = np.polyfit(length, s0, 1)
xx = np.array([139.7, 144.3])
axm.plot(xx, sl * xx + ic, color=S.INK, lw=0.8, ls=(0, (3, 2)), zorder=4)
axm.text(144.5, 0.318, f"r = {S.num(r_len)}", fontsize=S.SMALL - 0.4, ha="right", va="top")
axm.set_xlim(139.5, 144.6)
axm.set_xticks(range(140, 145))
axm.set_xlabel("median short-fragment length (bp)")
axh = ax_at(2.12, YT, 0.40, HT)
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
axr = ax_at(2.62, YT, 0.36, HT)
for x1, x2 in PAIRS:
    axr.plot([0, 1], [x1, x2], color=C_DARK, lw=0.6, marker="o", ms=1.6, alpha=0.75)
axr.set_xlim(-0.35, 1.35)
axr.set_xticks([0, 1])
axr.set_xticklabels(["1st", "2nd"], fontsize=S.SMALL - 0.8)
axr.text(0.5, 0.135, f"{len(PAIRS)} repeat\npairs", ha="center", va="top", fontsize=S.SMALL - 0.8, color=C_DARK, linespacing=1.0)
assert PAIRS.min() > 0.14 and PAIRS.max() < 0.31
for a_ in (axn, axm, axh, axr):
    a_.set_ylim(*YL)
    a_.axhline(0, color="#BBBBBB", lw=0.6, zorder=0)
for a_ in (axm, axh, axr):
    a_.set_yticks([])
    a_.spines["left"].set_visible(False)
axh.spines["bottom"].set_visible(False)

# ================================================================ (b) head-to-head
L(3.18, 0.17, "b", f"{S.TOOL} versus WW/SS, same samples and events")
C_WW = "#8E72C4"
for x, v12, vww, b_, lim, tk, tl, xlab, t12, tww, lead in (
        (3.60, ph, phw, np.arange(-20, 20.1, 1.5), (-20, 20), [-15, 0, 15], ["−15°", "0°", "+15°"], "phase φ (0° = out)",
         f"SD {pd12['circular_sd_deg']:.1f}°", f"SD {pdww['circular_sd_deg']:.1f}°", True),
        (5.02, s0, s0w, np.arange(0.105, 0.316, 0.008), (0.10, 0.31), [0.1, 0.2, 0.3], ["0.1", "0.2", "0.3"],
         "signed amplitude s₀", f"SD {sd12:.3f}", f"SD {sdww:.3f}", False)):
    ax = ax_at(x, YT, 1.18, HT)
    ax.hist(v12, bins=b_, color=S.MAPFREE, alpha=0.85, lw=0)
    ax.hist(vww, bins=b_, histtype="step", color=C_WW, lw=1.2)
    if lead:
        ax.axvline(0, color=S.INK, lw=0.6, ls=(0, (2, 2)))
        ax.set_ylabel("samples", labelpad=1)
    ax.set_xlim(*lim)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    ax.set_xticks(tk)
    ax.set_xticklabels(tl)
    ax.set_xlabel(xlab)
    ax.text(0.01, 0.99, f"{S.TOOL}\n" + t12, transform=ax.transAxes, fontsize=S.SMALL - 0.6, color=S.MAPFREE, va="top",
            linespacing=1.05)
    ax.text(1.0, 0.99, "WW/SS\n" + tww, transform=ax.transAxes, fontsize=S.SMALL - 0.6, color=C_WW, va="top",
            ha="right", linespacing=1.05)
ax = ax_at(6.46, YT, 0.50, HT)
for i, (n, col) in enumerate(((n_r12, S.MAPFREE), (n_ww, C_WW))):
    ax.bar([i], [n], width=0.66, color=col, alpha=0.85, lw=0)
    ax.text(i, n + 4, str(n), ha="center", va="bottom", fontsize=S.SMALL - 0.6, color=col)
ax.set_ylim(0, 320)
ax.set_xlim(-0.55, 1.55)
ax.set_yticks([])
ax.set_xticks([])
for i, (nm, c_) in enumerate(((S.TOOL, "white"), ("WW/SS", S.INK))):
    ax.text(i, 8, nm, rotation=90, ha="center", va="bottom", fontsize=S.SMALL - 0.4, color=c_)
ax.tick_params(axis="x", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("samples\nwith R ≥ 2", labelpad=3)

# ================================================================ (c) transfer across phyla
Y2 = 2.54
L(0.05, Y2, "c", f"{S.TOOL}: one mouse template, ~700 million years")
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
RW = {"fly1": PH_F["read_weighted_6mer"][0], "fly2": PH_F["read_weighted_6mer"][1],
      "worm1": PH_W["read_weighted_6mer"][0], "worm2": PH_W["read_weighted_6mer"][3]}  # same pairings as the primary run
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
    if k in RW:
        axs.plot([RW[k][0]], [y], "D", ms=3.0, mfc="white", mec=S.MAPFREE, mew=0.8, zorder=4)
axp.axvline(0, color=S.OUT, lw=0.8)
axs.axvline(0, color="#777777", lw=0.6)
axp.set_xlim(-40, 40)
axp.set_xticks([-30, 0, 30])
axp.set_xticklabels(["−30°", "0°", "+30°"])
axp.set_xlabel("phase φ (0° = out)")
axs.set_xlim(-0.05, 0.25)
axs.set_xticks([0, 0.1, 0.2])
axs.set_xlabel(f"{S.TOOL} s₀")
for a_ in (axp, axs):
    a_.set_ylim(*YLC)
    a_.set_yticks([])
    a_.spines["left"].set_visible(False)
axp.text(0, 0, "template learned here", fontsize=S.SMALL - 0.8, color=S.MAPFREE, ha="center", va="center", style="italic",
         bbox=dict(fc="white", ec="none", pad=0.6))

# ================================================================ (d) fly bridge
L(4.45, Y2, "d", "Checked on a fly MNase map")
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
for dy, txt, col in ((1.28, f"MNase map {S.sg(bp['phi_diff_deg'])}", S.OUT), (1.41, f"{S.TOOL} {S.sg(FLYP[3])}", S.MAPFREE)):
    fig.text(6.53 / S.FIG_W, 1 - (YC + dy) / H, txt, fontsize=S.SMALL - 0.4, color=col, ha="center", va="bottom")

# ================================================================ (e) PATC trap
Y3 = 4.50
L(0.05, Y3, "e", "C. elegans controls: naked and unirradiated")
YE, HE = Y3 + 0.38, 1.50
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


axi = ctrl_panel(0.52, 0.48, [("inside_PATC_100", ("6mer", "4mer"), "PATC\n≥ 100")], (-0.32, 0.17),
                 [-0.3, -0.2, -0.1, 0, 0.1], ["−0.3", "−0.2", "−0.1", "0", "+0.1"])
axi.set_ylabel(f"{S.TOOL} amplitude s₀", labelpad=1)
axo = ctrl_panel(1.50, 1.58, [("outside_PATC_275", KM, "PATC < 275\n(primary)"), ("outside_PATC_strict_100", KM, "PATC\n< 100"),
                              ("whole_genome", KM, "whole\ngenome")], (-0.07, 0.16), [-0.05, 0, 0.05, 0.1, 0.15],
                 ["−0.05", "0", "+0.05", "+0.10", "+0.15"])
axo.axhspan(min(EFF), max(EFF), color=S.MAPFREE_L, alpha=0.75, lw=0, zorder=0.5)
axo.text(0.5, (min(EFF) + max(EFF)) / 2, "in vivo − naked DNA", transform=axo.get_yaxis_transform(), ha="center",
         va="center", fontsize=S.SMALL - 0.6, color=S.MAPFREE)
fig.text(1.79 / S.FIG_W, 1 - (YE + HE + 0.28) / H, "sequence matching (k-mer length)", fontsize=S.SMALL - 0.4, ha="center", va="bottom")
axo.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.5, color="#8A8A8A", label="naked DNA"),
                    Line2D([], [], marker="s", ls="", ms=2.5, mfc="white", mec="#8A8A8A", mew=0.7, label="no-UV worms"),
                    Line2D([], [], color=S.IN, lw=1.2, label="below 0"),
                    Line2D([], [], color=S.OUT, lw=1.2, label="above 0")],
           loc="upper center", bbox_to_anchor=(0.30, -0.195), ncol=4, fontsize=S.SMALL - 1.0, handletextpad=0.3,
           columnspacing=0.8, borderaxespad=0, handlelength=0.8)

# ================================================================ (f) worm forest
L(3.22, Y3, "f", "C. elegans: in vivo minus naked DNA")
ax = ax_at(5.02, Y3 + 0.19, 1.92, 1.80)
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
         ("post hoc: equal read depth", [x[:3] for x in PH_W[MODES[0]]], S.MAPFREE, False),
         ("post hoc: read-weighted", [x[:3] for x in PH_W[MODES[1]]], S.MAPFREE, False),
         None,
         ("no-UV worms, primary", two(W275, NUK), "#777777", False),
         ("no-UV worms, equal read depth", [x[:3] for x in PH_NU[MODES[0]]], "#777777", False),
         ("no-UV worms, read-weighted", [x[:3] for x in PH_NU[MODES[1]]], "#777777", False),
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
    if len(vals) == 4:
        y += 0.12
    if prim:
        ax.axhspan(y - 0.47, y + 0.47, color=S.MAPFREE_L, alpha=0.4, lw=0)
    for i, (v, lo, hi) in enumerate(vals):
        four = len(vals) == 4  # rows run rep. 1 − naked 1, rep. 1 − naked 2, rep. 2 − naked 1, rep. 2 − naked 2
        yy = y + (0.24 * (i - 1.5) if four else 0.38 * (i - 0.5))
        r1 = i < len(vals) / 2
        ax.plot([lo, hi], [yy, yy], color=col, lw=0.8)
        ax.plot([v], [yy], "D" if r1 else "o", ms=2.2 if four else 2.9, mfc=col if r1 else "white", mec=col, mew=0.8, zorder=3)
    ax.text(-0.066, y, lab, fontsize=S.SMALL - 0.4, ha="right", va="center", fontweight="bold" if prim else "normal",
            color=S.INK if col != "#777777" else "#666666")
    y += 1.12 if len(vals) == 4 else 1.0
ax.axvline(0, color="#777777", lw=0.6)
ax.set_xlim(-0.06, 0.24)
ax.set_ylim(y - 0.35, -0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.1, 0.2])
ax.set_xlabel(f"{S.TOOL} s₀ (in vivo − naked)")
ax.legend(handles=[Line2D([], [], marker="D", ls="", ms=2.9, color=S.MAPFREE, label="rep. 1"),
                   Line2D([], [], marker="o", ls="", ms=2.9, mfc="white", mec=S.MAPFREE, mew=0.8, label="rep. 2"),
                   Rectangle((0, 0), 1, 1, fc="#E9E9E9", label="noise (95%)")],
          loc="lower right", bbox_to_anchor=(1.02, 0.985), ncol=3, fontsize=S.SMALL - 1.0, handletextpad=0.3,
          columnspacing=0.9, borderaxespad=0.0, handlelength=0.9, handleheight=0.6)

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig5_cfdna_crossphylum")
print("height (in):", round(H, 2))
