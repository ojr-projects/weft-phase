"""Figure 3 — Cross-phylum transfer of the frozen mouse sequence template (fly and worm UV damage) and
population-scale rotational phasing of healthy human plasma cell-free DNA (278 unique individuals).

Deterministic; reads only committed result artefacts (read-only, nothing is rerun):
  results/v2_track5_cross_phylum_ktwins.json      fly + worm UV CPD strata, matched real-genome nulls, S2 dyad bridge
  results/track5_posthoc_equal_depth.json         post-hoc equal-depth / read-weighted sensitivity (single control)
  results/track5_cross_phylum_uv.json             unique-site baseline for the same single-control engine (panel i)
  results/v2_track6_healthy_cfdna_ktwins.json     per-library cfDNA amplitudes / phases, matched 50,000-event null
  results/v2_track6_unique_donors_summary.json    unique-individual summaries + technical-repeat variance
Writes figures/fig3_crossphylum_cfdna.{png,pdf}.

Per-individual rotational profiles (panel d) are the first-harmonic curves implied by each individual's fitted
complex 10.3 bp component: y(theta) = Re[(s0 + i*imag) * exp(-i*theta)] = |A| cos(theta - phi).
"""
from __future__ import annotations

import math
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle, FancyArrowPatch, Wedge

import figstyle_phase as fs
from figstyle_phase import (AX, CTRL, FIG_W, GRID, IN, IN_L, INK, MAPFREE, MAPFREE_L, MM, NAKED, OUT, OUT_L,
                            SMALL, TICK)

fs.setup()
MINUS = "−"


def m(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}".replace("-", MINUS)


def pct(x: float, nd: int = 1) -> str:
    return f"{100 * x:.{nd}f}%"


def pfmt(p: float) -> str:
    return "p ≤ 0.001" if p <= 0.001 + 1e-9 else f"p = {p:.2f}"


# ============================================================================ data
X = fs.load("v2_track5_cross_phylum_ktwins.json")
PH = fs.load("track5_posthoc_equal_depth.json")
V1 = fs.load("track5_cross_phylum_uv.json")
C = fs.load("v2_track6_healthy_cfdna_ktwins.json")
U = fs.load("v2_track6_unique_donors_summary.json")

# ---- cross-phylum -------------------------------------------------------------
FLY = X["drosophila_GSE267055"]
WRM = X["celegans_GSE280347"]
fly_pc = FLY["A1_mapfree_by_kmer"]
wrm_st = WRM["primary_0h_CPD_by_PATC_stratum"]
vd_f, vd_w = X["verdicts"]["drosophila_primary_6mer_1to8"], X["verdicts"]["celegans_primary_outside_PATC_275_6mer_1to8"]
assert all(v for k, v in vd_f.items() if isinstance(v, bool)), vd_f
assert all(v for k, v in vd_w.items() if isinstance(v, bool)), vd_w
assert set(fly_pc) == {"6mer", "4mer", "3mer"}

# bridge phase difference, recomputed exactly as the pipeline defines it, then asserted against the verdict
br = FLY["withheld_S2_dyad_bridge"]
br_pc = br["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]
mf_pc = fly_pc["6mer"]["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]["rank12"]
dphi_bridge = abs(fs.wrap_deg(br_pc["phi_diff_deg"] - mf_pc["phi_diff_deg"]))
assert abs(round(dphi_bridge, 2) - vd_f["fly_bridge_dphi_deg"]) < 0.006, (dphi_bridge, vd_f["fly_bridge_dphi_deg"])
assert br["locked_shift_bp"] == 0

# rows of panel b: (group, stratum label, replicate label, contrast dict by k, kind)
def fly_row(name, rep):
    return {k: fly_pc[k]["paired_contrasts"][name]["rank12"] for k in ("6mer", "4mer", "3mer")}


def wrm_row(stratum, name):
    return {k: wrm_st[stratum][k]["paired_contrasts"][name]["rank12"] for k in wrm_st[stratum]}


ROWS = [
    ("fly", None, None, None, None),
    ("fly", "UV minus naked", "rep 1", fly_row("UV0hr_Rep1_minus_Naked", 1), "uv"),
    ("fly", "", "rep 2", fly_row("UV0hr_Rep2_minus_Naked", 2), "uv"),
    ("fly", "", "pooled", fly_row("UV0hr_Pooled_minus_Naked", 0), "uv"),
    ("worm", None, None, None, None),
    ("worm", "PATC < 275 (primary)", "rep 1", wrm_row("outside_PATC_275", "CPD_0h_Rep1_minus_nak_Rep1"), "uv"),
    ("worm", "", "rep 2", wrm_row("outside_PATC_275", "CPD_0h_Rep2_minus_nak_Rep2"), "uv"),
    ("worm", "PATC < 100", "rep 1", wrm_row("outside_PATC_strict_100", "CPD_0h_Rep1_minus_nak_Rep1"), "uv"),
    ("worm", "", "rep 2", wrm_row("outside_PATC_strict_100", "CPD_0h_Rep2_minus_nak_Rep2"), "uv"),
    ("worm", "whole genome", "rep 1", wrm_row("whole_genome", "CPD_0h_Rep1_minus_nak_Rep1"), "uv"),
    ("worm", "", "rep 2", wrm_row("whole_genome", "CPD_0h_Rep2_minus_nak_Rep2"), "uv"),
    ("worm", "PATC ≥ 275 repeats", "rep 1", wrm_row("inside_PATC_275", "CPD_0h_Rep1_minus_nak_Rep1"), "stress"),
    ("worm", "", "rep 2", wrm_row("inside_PATC_275", "CPD_0h_Rep2_minus_nak_Rep2"), "stress"),
    ("worm", "no UV, PATC < 275", "rep 1", wrm_row("outside_PATC_275", "CPD_noUV_Rep1_minus_nak_Rep1"), "nouv"),
    ("worm", "", "rep 2", wrm_row("outside_PATC_275", "CPD_noUV_Rep2_minus_nak_Rep2"), "nouv"),
]
# primary claims hold (asserted, not assumed)
for g, s, r, d, kind in ROWS:
    if kind == "uv" and d is not None:
        assert d["6mer"]["signed_diff_0deg_boot95_ci"][0] > 0 and abs(d["6mer"]["phi_diff_deg"]) <= 30, (s, r)
stress = [d["6mer"] for g, s, r, d, k in ROWS if k == "stress"]
stress_p = sorted(x["p_swap_two_sided"] for x in stress)
stress_n = [wrm_st["inside_PATC_275"]["6mer"]["arms"][a]["n_pairs"] for a in ("CPD_0h_Rep1", "CPD_0h_Rep2")]
nouv = [d["6mer"] for g, s, r, d, k in ROWS if k == "nouv"]
assert all(x["signed_diff_0deg_boot95_ci"][0] <= 0.0 for x in nouv)

NULLS = {  # matched real-genome pseudo-event nulls (1:8 twins), 200 draws each
    "fly": FLY["matched_N_pseudo_event_null"],
    "worm < 100": WRM["matched_N_pseudo_event_null_outside_PATC_strict_100"],
    "worm < 275": WRM["matched_N_pseudo_event_null_outside_PATC_275"],
    "worm, whole genome": WRM["matched_N_pseudo_event_null_whole_genome"],
}
for k, v in NULLS.items():
    assert v["k_twins"] == 8 and v["n_reps"] == 200 and v["calibrated_two_sided_in_2_to_8p5pct"], k
    assert v["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"], k
null_sd_fly = NULLS["fly"]["paired_two_arm_diff"]["sd_signed_diff_0deg"]
null_sd_wrm = NULLS["worm < 275"]["paired_two_arm_diff"]["sd_signed_diff_0deg"]

# ---- post-hoc depth sensitivity (single matched control engine, same as track5_cross_phylum_uv.json) ----------
ph_f = PH["drosophila_dm6"]
ph_w = PH["celegans_ce11"]["strata"]["outside_PATC_275"]
v1_f = V1["drosophila_GSE267055"]["A1_mapfree_by_kmer"]["6mer"]["paired_contrasts"]
v1_w = V1["celegans_GSE280347"]["primary_0h_CPD_by_PATC_stratum"]["outside_PATC_275"]["6mer"]["paired_contrasts"]
DEPTH = [  # (label, marker, [unique sites, equal depth, read-weighted])
    ("fly 1", "o", [v1_f["UV0hr_Rep1_minus_Naked"]["rank12"], ph_f["equal_depth_6mer"]["paired_contrasts"]["Rep1_minus_Naked"]["rank12"],
                    ph_f["read_weighted_6mer"]["paired_contrasts"]["Rep1_minus_Naked"]["rank12"]]),
    ("fly 2", "o", [v1_f["UV0hr_Rep2_minus_Naked"]["rank12"], ph_f["equal_depth_6mer"]["paired_contrasts"]["Rep2_minus_Naked"]["rank12"],
                    ph_f["read_weighted_6mer"]["paired_contrasts"]["Rep2_minus_Naked"]["rank12"]]),
    ("worm 1", "s", [v1_w["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"], ph_w["equal_depth_6mer"]["paired_contrasts"]["Rep1_minus_Nak1"]["rank12"],
                     ph_w["read_weighted_6mer"]["paired_contrasts"]["Rep1_minus_Nak1"]["rank12"]]),
    ("worm 2", "s", [v1_w["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"], ph_w["equal_depth_6mer"]["paired_contrasts"]["Rep2_minus_Nak2"]["rank12"],
                     ph_w["read_weighted_6mer"]["paired_contrasts"]["Rep2_minus_Nak2"]["rank12"]]),
]
for lab, mk, trio in DEPTH:
    for r in trio[1:]:
        assert r["lower95_gt_0"] and r["phi_within_30deg_of_0"], lab

# ---- plasma cfDNA -----------------------------------------------------------------
REP = re.compile(r"_Rep\d*$", re.I)
libs = [r for r in C["donors"] if r["status"] == "OK"]
assert len(libs) == C["n_donors_ok"] == U["n_libraries_ok"]
by_ind: dict[str, list[dict]] = {}
for r in libs:
    by_ind.setdefault(REP.sub("", r["sample_name"]), []).append(r)
prim, pairs = [], []
for base, grp in sorted(by_ind.items()):
    nr = [r for r in grp if not REP.search(r["sample_name"])]
    rp = [r for r in grp if REP.search(r["sample_name"])]
    prim.append(nr[0] if nr else grp[0])
    if nr and rp:
        pairs.append((nr[0], rp[0]))
cris = [r for r in prim if "Cristiano" in r["cohort"]]
jian = [r for r in prim if "Jiang" in r["cohort"]]
N_IND = U["n_unique_individuals"]
assert len(prim) == N_IND and len(cris) == U["n_cristiano_unique"] and len(jian) == U["n_jiang_unique"]
assert len(pairs) == U["n_repeat_pairs"]
assert all(r["n_sub"] == C["n_sub_equal_per_donor"] and r["mono_160_175"]["n_used"] == C["n_sub_equal_per_donor"]
           for r in prim)
CU = U["unique_summaries"]["combined_unique_healthy"]
PD = CU["rank12"]["phase_distribution"]
MONO = U["mono_160_175_unique_nsub"]
TV = U["technical_replicate_variance"]
assert MONO["n_individuals_at_nsub_50k"] == N_IND

s0 = np.array([r["rank12"]["signed_0deg"] for r in prim])
im = np.array([r["rank12"]["imag_f0"] for r in prim])
phi = np.array([r["rank12"]["phi_deg"] for r in prim])
ms0 = np.array([r["mono_160_175"]["rank12"]["signed_0deg"] for r in prim])
mim = np.array([r["mono_160_175"]["rank12"]["imag_f0"] for r in prim])
mphi = np.array([r["mono_160_175"]["rank12"]["phi_deg"] for r in prim])
# re-derive the headline summaries from the per-individual rows and check them against the committed summary
assert int(np.sum(np.abs(phi) <= 10)) == PD["n_within_10deg_of_0"] == N_IND
assert int(np.sum(s0 > 0)) == CU["rank12"]["n_signed_0deg_gt_0"] == N_IND
Rb = math.hypot(np.mean(np.cos(np.radians(phi))), np.mean(np.sin(np.radians(phi))))
assert abs(math.degrees(math.sqrt(-2 * math.log(Rb))) - PD["circular_sd_deg"]) < 0.006
assert abs(round(float(np.mean(ms0 > 0)), 4) - MONO["rank12"]["frac_signed_0deg_gt_0"]) < 1e-9
assert abs(np.mean(ms0) - MONO["rank12"]["signed_0deg_mean"]) < 1e-6
d_r12 = np.array([b["rank12"]["signed_0deg"] - a["rank12"]["signed_0deg"] for a, b in pairs])
assert abs(np.std(d_r12, ddof=1) / math.sqrt(2) - TV["per_library_tech_sd_r12_from_diff_sd"]) < 1e-5
c_s0 = np.array([r["rank12"]["signed_0deg"] for r in cris])
assert abs(np.std(c_s0, ddof=1) - TV["cristiano_total_sd_r12"]) < 1e-5
NULL = C["matched_nsub_human_null"]
null_draws = np.array(NULL["replicate_signed_0deg"])
assert len(null_draws) == NULL["n_reps"] == 200 and NULL["n_sub"] == C["n_sub_equal_per_donor"]
assert abs(np.std(null_draws, ddof=1) - NULL["sd_signed_0deg"]) < 5e-4
CvJ = C["population_summary"]["Cristiano_vs_Jiang_rank12"]
CR, JI = U["unique_summaries"]["cristiano_unique_healthy"], U["unique_summaries"]["jiang_unique_healthy"]
mono_neg = 1 - MONO["rank12"]["frac_signed_0deg_gt_0"]
bio_share = TV["bio_var_share_of_total_vs_tech"]

# ============================================================================ legend
SP_DR = r"$\it{Drosophila}$"
SP_D, SP_C = r"$\it{D.}$ $\it{melanogaster}$", r"$\it{C.}$ $\it{elegans}$"
LEG_TITLE = ("Fig. 3 | One frozen mouse sequence template reads nucleosome rotational phasing in flies, worms and the "
             f"plasma of {N_IND} healthy people.")
LEG = [
    "Vermilion: minor groove facing out from the histone core (0°); blue: facing in (180°); greys: naked DNA, "
    "controls and nulls.",
    "a) A sequence template learned once from mouse embryonic stem cells is applied unchanged to UV damage in "
    f"{SP_DR} S2 cells and living {SP_C} larvae, and to plasma cell-free DNA ends, with no nucleosome map.",
    "b) UV damage (pyrimidine dimers) in S2 cells or living worms minus naked DNA, as the 10.3 bp amplitude towards "
    "groove out (dots, 95% intervals; ticks, shorter 4- and 3-base contexts; needles, phase). Primary contrasts are positive and "
    "outward, beyond the grey 95% null range. Worm strata exclude germline PATC repeats (score ≥ 275 or ≥ 100); "
    f"the repeat-only stratum is a stress test (p = {stress_p[0]:.2f}–{stress_p[1]:.2f}), and unirradiated worms "
    "show no consistent outward signal. Unirradiated S2 cells lack coordinates and were not tested.",
    f"c) Fly phase from independent S2-cell nucleosome dyads matches the map-free phase within {dphi_bridge:.1f}° "
    "(arcs, 95% intervals).",
    f"d) All {N_IND} individuals ({len(cris)} Cristiano et al., {len(jian)} Jiang et al.; "
    f"{C['n_sub_equal_per_donor']:,} fragments each). Each faint strand is one person's profile rebuilt from fitted "
    "amplitude and phase; dark line, mean. Short ends (top) face out; mononucleosome midpoints (bottom) lean "
    f"in ({100 * mono_neg:.1f}% of people) but are not selective for the period (median selectivity "
    f"{MONO['rank12']['R_nb_median']:.2f}; {round(100 * MONO['rank12']['frac_R_nb_ge_2']):d}% reach 2). "
    "Right, values at 0° beside 200 matched null draws (grey).",
    f"e) The same people as phasors (angle, phase; radius, amplitude): all {N_IND} short-fragment phases lie within "
    "±10° of groove out.",
    "f) Amplitude differs by cohort and follows the share of short fragments, not depth; phase does not differ "
    f"(permutation p = {CvJ['circular_mean_perm_p_10000']:.2f}).",
    f"g) {len(pairs)} people sequenced twice (filled, first; open, repeat): technical noise explains most of the spread, "
    f"biology about {round(100 * bio_share):d}%.",
    "h) Matched null draws called significant at 5% stay within the 2–8.5% target.",
    "i) Counting each damaged site once lowers amplitude as libraries saturate; equal-depth subsampling or read "
    "weighting (post-hoc, one matched control) keeps every contrast positive and outward.",
]

# ============================================================================ canvas
PANEL_MM = 171.0
leg_h = fs.legend_height(LEG_TITLE, LEG)
H = PANEL_MM * MM + leg_h + 0.06
print(f"legend {leg_h / MM:.1f} mm; canvas {H / MM:.1f} mm")
assert H / MM <= 246, H / MM
fig = plt.figure(figsize=(FIG_W, H), dpi=300)
A = lambda x, y, w, h, **kw: fs.mm_axes(fig, H, x, y, w, h, **kw)  # noqa: E731
L = lambda x, y, let, t=None: fs.mm_letter(fig, H, x, y, let, t)  # noqa: E731
FT = lambda x, y, t, **kw: fig.text(x / 180, 1 - y / (H / MM), t, **kw)  # noqa: E731
DK = lambda c, f=0.3: fs.mix(c, "black", f)  # noqa: E731


def spines(ax, left=True):
    ax.spines["left"].set_visible(left)
    ax.tick_params(length=2.2, pad=1.5)


# ---------------------------------------------------------------- (a) schematic
L(2, 5, "a", "one template, three phyla")
ax = A(2, 8, 42, 48, data=True)
ax.add_patch(Rectangle((1.5, 37.0), 39, 10.0, fc=MAPFREE_L, ec=MAPFREE, lw=0.6, alpha=0.55))
ax.text(21, 44.6, "frozen sequence template", ha="center", va="center", fontsize=SMALL, color=MAPFREE,
        fontweight="bold")
ax.text(21, 40.2, "learned once, mouse\nembryonic stem cells", ha="center", va="center", fontsize=SMALL - 0.6,
        color=INK, linespacing=1.05)
tx = [7.0, 21.0, 35.0]
labels = [(SP_DR, "UV damage,\nS2 cells"), (r"$\it{C.}$ $\it{elegans}$", "UV damage,\nliving worms"),
          ("human", "plasma cell-\nfree DNA ends")]
for x, (sp, what) in zip(tx, labels):
    ax.add_patch(FancyArrowPatch((21, 36.7), (x, 27.6), arrowstyle="-|>", mutation_scale=6, color=MAPFREE, lw=0.7,
                                 shrinkA=0, shrinkB=0))
    ax.text(x, 26.4, sp, ha="center", va="top", fontsize=SMALL - 0.2)
    ax.text(x, 23.0, what, ha="center", va="top", fontsize=SMALL - 1.0, color="#555555", linespacing=1.05)
ax.text(21, 32.6, "no retraining, no nucleosome map", ha="center", va="center", fontsize=SMALL - 1.0,
        style="italic", color=MAPFREE, bbox=dict(fc="white", ec="none", pad=0.4))
cx, cy, rr = 21, 7.5, 5.6
ax.add_patch(plt.Circle((cx, cy), rr - 2.0, fc="#EDEDED", ec="#BDBDBD", lw=0.5))
ax.text(cx, cy, "histone\ncore", ha="center", va="center", fontsize=SMALL - 1.4, color="#777777", linespacing=1.0)
th = np.linspace(0, 2 * np.pi, 400)
ax.plot(cx + rr * np.cos(th), cy + rr * np.sin(th), color=INK, lw=0.5)
ax.plot([cx + rr, cx + rr + 2.4], [cy, cy], color=OUT, lw=1.4, solid_capstyle="butt")
ax.plot([cx - rr + 2.0, cx - rr + 0.1], [cy, cy], color=IN, lw=1.4, solid_capstyle="butt")
ax.text(cx + rr + 2.9, cy, "minor groove\nout, 0°", ha="left", va="center", fontsize=SMALL - 1.0, color=OUT,
        linespacing=1.0)
ax.text(cx - rr - 0.5, cy, "minor groove\nin, 180°", ha="right", va="center", fontsize=SMALL - 1.0, color=IN,
        linespacing=1.0)

# ---------------------------------------------------------------- (b) cross-phylum strata landscape
L(48, 5, "b", "UV damage, cells or worms minus naked DNA")
bx0, by0, bw, bh = 82, 9, 40, 44
axb = A(bx0, by0, bw, bh)
n = len(ROWS)
XL = (-0.07, 0.30)
axb.set_xlim(*XL)
axb.set_ylim(n, 0)
blocks = {"fly": [], "worm": []}
for i, (g, s_, r, d, k) in enumerate(ROWS):
    blocks[g].append(i)
for g, sd in (("fly", null_sd_fly), ("worm", null_sd_wrm)):
    lo, hi = min(blocks[g]) + 0.85, max(blocks[g]) + 1
    axb.add_patch(Rectangle((-1.96 * sd, lo), 3.92 * sd, hi - lo, fc="#E4E4E4", ec="none", zorder=0))
axb.axvline(0, color="#9E9E9E", lw=0.5, zorder=0.5)
needle_ax = A(bx0 + bw + 1.0, by0, 6, bh, data=True)
row_h = bh / n
XLAB = XL[0] - (XL[1] - XL[0]) * 0.80
for i, (g, s_, r, d, k) in enumerate(ROWS):
    yc = i + 0.5
    if d is None:
        axb.text(XLAB, yc + 0.1, SP_D + " S2 cells" if g == "fly" else SP_C, ha="left", va="center", fontsize=SMALL, clip_on=False)
        continue
    six = d["6mer"]
    v, (lo, hi), ph_ = six["signed_diff_0deg"], six["signed_diff_0deg_boot95_ci"], six["phi_diff_deg"]
    col = NAKED if k == "nouv" else fs.phase_color(ph_)
    mfc = col if k == "uv" else "white"
    axb.plot([max(lo, XL[0]), min(hi, XL[1] - 0.004)], [yc, yc], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    if hi > XL[1]:
        axb.annotate("", xy=(XL[1], yc), xytext=(XL[1] - 0.012, yc),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8, mutation_scale=4.5), annotation_clip=False)
    axb.plot([v], [yc], "o", ms=3.3, color=col, mfc=mfc, mew=0.9, zorder=3)
    for kk in ("4mer", "3mer"):
        if kk in d and XL[0] < d[kk]["signed_diff_0deg"] < XL[1]:
            vv = d[kk]["signed_diff_0deg"]
            axb.plot([vv, vv], [yc - 0.30, yc + 0.30], color=col, lw=0.55, alpha=0.75, zorder=2.5)
    if s_:
        axb.text(XLAB, yc, s_, ha="left", va="center", fontsize=SMALL - 0.5,
                 color=INK if k != "nouv" else "#666666", clip_on=False)
    axb.text(XL[0] - (XL[1] - XL[0]) * 0.03, yc, r, ha="right", va="center", fontsize=SMALL - 1.0,
             color="#555555", clip_on=False)
    ny = bh - (i + 0.5) * row_h
    ln = row_h * 0.42
    t = math.radians(ph_)
    needle_ax.add_patch(plt.Circle((3.0, ny), ln, fc="none", ec="#D0D0D0", lw=0.35))
    needle_ax.plot([3.0, 3.0 + ln * math.cos(t)], [ny, ny + ln * math.sin(t)], color=col, lw=0.9,
                   solid_capstyle="round")
needle_ax.text(3.0, bh + 0.5, "phase", ha="center", va="bottom", fontsize=SMALL - 1.0, color="#555555")
needle_ax.set_ylim(0, bh)
axb.set_yticks([])
axb.spines["left"].set_visible(False)
axb.tick_params(length=2.2, pad=1.5)
axb.set_xticks([0, 0.1, 0.2, 0.3])
axb.set_xticklabels(["0", "0.1", "0.2", "0.3"])
axb.set_xlabel("signed amplitude towards groove out", labelpad=1.5)
axb.text(1.96 * null_sd_fly + 0.004, min(blocks["fly"]) + 1.0, "null 95%", fontsize=SMALL - 1.1, color="#777777",
         va="center", ha="left")
i_st = [i for i, r in enumerate(ROWS) if r[4] == "stress"]
axb.text(0.028, i_st[0] + 1.0, f"{pfmt(stress_p[0])}–{stress_p[1]:.2f}", fontsize=SMALL - 1.2,
         color="#777777", ha="left", va="center")

# ---------------------------------------------------------------- (c) fly dyad bridge (phase dial)
L(135, 5, "c", "fly, independent dyads")
axc = A(130, 10, 46, 37, polar=True)
axc.set_theta_zero_location("E")
axc.set_thetamin(-60)
axc.set_thetamax(60)
axc.set_ylim(0, 1.0)
axc.set_yticks([])
axc.set_xticks(np.radians([-30, 0, 30]))
axc.set_xticklabels([f"{MINUS}30°", "0°\nout", "30°"], fontsize=TICK)
axc.grid(color=GRID, lw=0.5)
axc.spines["polar"].set_color("#BDBDBD")
axc.spines["polar"].set_linewidth(0.5)
for (ph_, ci, col, r0, lw) in ((mf_pc["phi_diff_deg"], mf_pc["phi_diff_boot95_ci_deg"], MAPFREE, 0.92, 1.6),
                               (br_pc["phi_diff_deg"], br_pc["phi_diff_boot95_ci_deg"], INK, 0.68, 1.2)):
    arc = np.linspace(math.radians(ci[0]), math.radians(ci[1]), 80)
    axc.plot(arc, np.full_like(arc, r0), color=col, lw=2.6, alpha=0.28, solid_capstyle="butt")
    axc.annotate("", xy=(math.radians(ph_), r0), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=col, lw=lw, mutation_scale=6, shrinkA=0, shrinkB=0))
axc.text(math.radians(38), 0.62, "map-free\ntemplate", color=MAPFREE, fontsize=SMALL - 0.8, ha="center",
         va="center", linespacing=1.0)
axc.text(math.radians(-17), 0.86, "S2-cell\ndyad map", color=INK, fontsize=SMALL - 0.8, ha="center",
         va="center", linespacing=1.0)
FT(150, 48.5, f"Δφ = {dphi_bridge:.1f}°", fontsize=AX, ha="center", va="top", color=INK)
FT(150, 52.5, "UV minus naked, pooled replicates", fontsize=SMALL - 1.0, ha="center", va="top", color="#555555",
   linespacing=1.05)

# ---------------------------------------------------------------- (d) consistency-scaled curve bundles
L(2, 64, "d", f"{N_IND} healthy individuals, plasma cell-free DNA")
TH = np.linspace(-270, 270, 541)
thr = np.radians(TH)
dx0, dw = 15, 77
facets = [  # (label, s, imag, colour, y range, top, height)
    ("short 100–150 bp\nfragment ends", s0, im, OUT, 0.30, 69, 27),
    ("160–175 bp\nmidpoints", ms0, mim, IN, 0.15, 99, 13.5),
]
for fi, (lab, a_, b_, col, yr, top, hh) in enumerate(facets):
    ax = A(dx0, top, dw, hh)
    for k in range(-1, 2):
        ax.axvline(360 * k, color=OUT, lw=0.45, alpha=0.35, zorder=0)
    for k in (-0.5, 0.5):
        ax.axvline(360 * k, color=IN, lw=0.45, alpha=0.35, zorder=0)
    ax.axhline(0, color="#9E9E9E", lw=0.5, zorder=0.5)
    curves = a_[:, None] * np.cos(thr)[None, :] + b_[:, None] * np.sin(thr)[None, :]
    ax.add_collection(LineCollection([np.column_stack([TH, c]) for c in curves], colors=[col], linewidths=0.35,
                                     alpha=0.10 if fi == 0 else 0.08, zorder=1))
    mean_c = a_.mean() * np.cos(thr) + b_.mean() * np.sin(thr)
    ax.plot(TH, mean_c, color="white", lw=2.0, zorder=3)
    ax.plot(TH, mean_c, color=DK(col, 0.45), lw=1.0, zorder=4)
    ax.set_xlim(TH[0], TH[-1])
    ax.set_ylim(-yr, yr)
    ax.text(TH[0] + 6, yr * 0.97, lab, fontsize=SMALL - 0.5, color=DK(col, 0.25), va="top", ha="left",
            linespacing=1.0)
    spines(ax)
    if fi == 0:
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.set_yticks([-0.2, 0, 0.2])
        ax.set_yticklabels([f"{MINUS}0.2", "0", "0.2"])
        for tx_, tl, tc in ((0, "out", OUT), (-180, "in", IN), (180, "in", IN)):
            ax.text(tx_, yr * 1.02, tl, color=tc, fontsize=SMALL - 0.8, ha="center", va="bottom")
        ax.set_ylabel("signed 10.3 bp profile")
        ax.yaxis.set_label_coords(-0.105, 0.22)
    else:
        ax.set_yticks([-0.1, 0, 0.1])
        ax.set_yticklabels([f"{MINUS}0.1", "0", "0.1"])
        ax.set_xticks([-270, -180, -90, 0, 90, 180, 270])
        ax.set_xticklabels([f"{MINUS}270", f"{MINUS}180", f"{MINUS}90", "0", "90", "180", "270"])
        ax.set_xlabel("rotational setting of the cut (° of helical turn)", labelpad=1.5)
    mx = A(dx0 + dw + 2, top, 21, hh)
    bins = np.arange(-yr, yr + 1e-9, 0.01 if fi == 0 else 0.0075)
    hn, _ = np.histogram(null_draws, bins)
    hi_, _ = np.histogram(a_, bins)
    cen = 0.5 * (bins[1:] + bins[:-1])
    mx.barh(cen, hn / hn.sum(), height=np.diff(bins), color=CTRL, alpha=0.9, lw=0)
    mx.barh(cen, hi_ / hi_.sum(), height=np.diff(bins), color=col, alpha=0.75, lw=0)
    mx.set_ylim(-yr, yr)
    mx.axhline(0, color="#9E9E9E", lw=0.5)
    mx.set_yticks([])
    mx.spines["left"].set_visible(False)
    xmax = max((hn / hn.sum()).max(), (hi_ / hi_.sum()).max()) * 1.05
    mx.set_xlim(0, xmax)
    mx.set_xticks([])
    mx.spines["bottom"].set_visible(fi == 1)
    mx.tick_params(length=0)
    if fi == 0:
        mx.text(xmax * 0.98, yr * 0.96, f"{int(np.sum(a_ > 0))}/{len(a_)} > 0", ha="right", va="top",
                fontsize=SMALL - 0.4, color=DK(OUT))
        mx.text(xmax * 0.98, -0.05, "matched\nnull", ha="right", va="top", fontsize=SMALL - 1.0, color="#777777",
                linespacing=1.0)
    else:
        mx.text(xmax * 0.98, yr * 0.96, f"{pct(mono_neg)} < 0", ha="right", va="top", fontsize=SMALL - 0.4,
                color=DK(IN))
        mx.set_xlabel("share of people", labelpad=2.0)
FT(dx0 + dw + 12.5, 67.6, "value at 0°", fontsize=SMALL - 0.8, ha="center", va="bottom", color="#555555")

# ---------------------------------------------------------------- (e) phase clock (shape of the data)
L(121, 64, "e", "every person as a phasor")
axe = A(130, 69, 40, 40, polar=True)
axe.set_theta_zero_location("E")
axe.set_ylim(0, math.sqrt(0.30))
rt = [0.02, 0.1, 0.2]
axe.set_yticks([math.sqrt(t) for t in rt])
axe.set_yticklabels([f"{t:g}" for t in rt], fontsize=TICK - 1.2, color="#888888")
axe.set_rlabel_position(105)
axe.set_xticks(np.radians([0, 90, 180, 270]))
axe.set_xticklabels(["0°\nout", "", "in\n180°", ""], fontsize=TICK)
axe.tick_params(axis="x", pad=-1)
axe.grid(color=GRID, lw=0.5)
axe.spines["polar"].set_color("#BDBDBD")
axe.spines["polar"].set_linewidth(0.5)
axe.scatter(np.radians(mphi), np.sqrt(np.hypot(ms0, mim)), s=2.0, color=IN, alpha=0.55, lw=0, zorder=3)
axe.scatter(np.radians(phi), np.sqrt(np.hypot(s0, im)), s=2.0, color=OUT, alpha=0.55, lw=0, zorder=3)
for a_, b_, col in ((ms0, mim, IN), (s0, im, OUT)):
    A_ = complex(a_.mean(), b_.mean())
    axe.annotate("", xy=(np.angle(A_), math.sqrt(abs(A_))), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=DK(col, 0.45), lw=1.1, mutation_scale=6, shrinkA=0,
                                 shrinkB=0), zorder=5)
FT(150, 112.0, f"short ends: {PD['n_within_10deg_of_0']}/{N_IND} within ±10°,\ncircular SD "
   f"{PD['circular_sd_deg']:.1f}°", fontsize=SMALL - 0.7, ha="center", va="top", color=DK(OUT), linespacing=1.1)
FT(150, 119.0, "mononucleosome midpoints:\ninward on average, not selective", fontsize=SMALL - 0.7, ha="center", va="top",
   color=DK(IN), linespacing=1.1)

# ---------------------------------------------------------------- (f) cohort sensitivity
L(2, 129, "f", "cohorts, fragment length and depth")
yl = (0.13, 0.29)
cmk = dict(Cristiano=dict(marker="o", s=4.5, color=fs.mix(OUT, "white", 0.15), alpha=0.55, lw=0),
           Jiang=dict(marker="D", s=6.0, facecolor="none", edgecolor=INK, lw=0.5))
ax1 = A(15, 133, 29, 24)
ax2 = A(47, 133, 24, 24)
for rows, key in ((cris, "Cristiano"), (jian, "Jiang")):
    ys = [r["rank12"]["signed_0deg"] for r in rows]
    ax1.scatter([r["short_frac_100_150_of_50_250"] for r in rows], ys, **cmk[key], zorder=3)
    ax2.scatter([r["frag_num_hg38"] / 1e6 for r in rows], ys, **cmk[key], zorder=3)
for ax in (ax1, ax2):
    ax.set_ylim(*yl)
    spines(ax)
ax1.set_ylabel("short-end amplitude")
ax1.set_yticks([0.15, 0.2, 0.25])
ax1.set_xlabel("share of 100–150 bp\nfragments", labelpad=1.5)
ax1.set_xlim(0.07, 0.34)
ax1.set_xticks([0.1, 0.2, 0.3])
ax2.set_xscale("log")
ax2.set_xlim(18, 260)
ax2.set_xticks([20, 50, 100, 200])
ax2.set_xticklabels(["20", "50", "100", "200"])
ax2.xaxis.set_minor_formatter(plt.NullFormatter())
ax2.set_yticks([0.15, 0.2, 0.25])
ax2.set_yticklabels([])
ax2.set_xlabel("fragments sequenced\n(millions)", labelpad=1.5)
ax1.text(0.335, 0.135, f"r = {m(CU['corr_rank12_with_short_frac_100_150_of_50_250'])}", ha="right", va="bottom",
         fontsize=SMALL - 0.7)
ax2.text(250, 0.135, f"r = {m(CU['corr_rank12_with_frag_num_hg38'])}", ha="right", va="bottom", fontsize=SMALL - 0.7)
ax1.text(0.076, 0.287, f"● Cristiano et al., {len(cris)}", fontsize=SMALL - 1.1, color=DK(OUT, 0.15), ha="left",
         va="top")
ax1.text(0.076, 0.274, f"◇ Jiang et al., {len(jian)}", fontsize=SMALL - 1.1, color=INK, ha="left", va="top")
ax2.text(19.5, 0.287, f"phase {m(CR['rank12']['phase_distribution']['circular_mean_deg'])}°\nvs "
         f"{m(JI['rank12']['phase_distribution']['circular_mean_deg'])}°", ha="left", va="top",
         fontsize=SMALL - 1.1, color="#555555", linespacing=1.05)

# ---------------------------------------------------------------- (g) technical repeats + variance budget
L(74, 129, "g", "repeat libraries")
axg = A(80, 133, 22, 17)
order = np.argsort([a["rank12"]["signed_0deg"] for a, b in pairs])
for j, idx in enumerate(order):
    a, b = pairs[idx]
    va_, vb_ = a["rank12"]["signed_0deg"], b["rank12"]["signed_0deg"]
    axg.plot([va_, vb_], [j, j], color="#9E9E9E", lw=0.7, zorder=1)
    axg.plot([va_], [j], "o", ms=2.2, color=OUT, mew=0, zorder=2)
    axg.plot([vb_], [j], "o", ms=2.2, mfc="white", mec=OUT, mew=0.6, zorder=2)
axg.set_ylim(-1, len(pairs))
axg.set_yticks([])
axg.set_xlim(0.16, 0.25)
axg.set_xticks([0.17, 0.2, 0.23])
spines(axg, left=False)
axg.set_xlabel("short-end amplitude", labelpad=1.5)
axg.text(0.161, len(pairs) - 0.8, "● first", fontsize=SMALL - 1.2, color=OUT, va="center")
axg.text(0.161, len(pairs) - 3.0, "○ repeat", fontsize=SMALL - 1.2, color=OUT, va="center")
axv = A(80, 160.5, 22, 3.0, data=True)
axv.set_xlim(0, 1)
axv.set_ylim(0, 1)
axv.add_patch(Rectangle((0, 0), 1 - bio_share, 1, fc=CTRL, ec="none"))
axv.add_patch(Rectangle((1 - bio_share, 0), bio_share, 1, fc=OUT, ec="none"))
axv.text((1 - bio_share) / 2, 0.5, "technical", ha="center", va="center", fontsize=SMALL - 1.2, color=INK)
axv.text(1 - bio_share / 2, 0.5, f"{round(100 * bio_share):d}%", ha="center", va="center", fontsize=SMALL - 1.2,
         color="white", fontweight="bold")
axv.text(0.0, -0.35, "variance", ha="left", va="top", fontsize=SMALL - 1.2, color="#555555")
axv.text(1.0, -0.35, "biology", ha="right", va="top", fontsize=SMALL - 1.2, color=DK(OUT, 0.25))

# ---------------------------------------------------------------- (h) null calibration
L(106, 129, "h", "false positives")
axh = A(122, 137, 16, 20)
hrows = list(NULLS.items())
axh.add_patch(Rectangle((2, -0.6), 6.5, len(hrows) + 0.2, fc="#EEEEEE", ec="none", zorder=0))
axh.axvline(5, color="#777777", lw=0.6, ls=(0, (2, 1.5)), zorder=0.5)
for j, (lab, nv) in enumerate(hrows):
    a1 = 100 * nv["reject_two_sided_p005"]
    a2 = 100 * nv["paired_two_arm_diff"]["reject_two_sided_p005"]
    axh.plot([a1], [j - 0.15], "o", ms=2.9, mfc="white", mec=MAPFREE, mew=0.8, zorder=3)
    axh.plot([a2], [j + 0.15], "o", ms=2.9, color=MAPFREE, mew=0, zorder=3)
    axh.text(-0.7, j, lab.replace(", whole genome", ", genome"), ha="right", va="center", fontsize=SMALL - 1.0)
axh.set_ylim(len(hrows) - 0.4, -0.6)
axh.set_xlim(0, 10)
axh.set_xticks([0, 5, 10])
axh.set_yticks([])
spines(axh, left=False)
axh.set_xlabel("called at 5% (%)", labelpad=1.5)
axh.text(5.25, -0.65, "target", fontsize=SMALL - 1.2, color="#777777", ha="center", va="bottom")
FT(113, 134.0, "○ single sample   ● difference", fontsize=SMALL - 1.1, color=MAPFREE, ha="left", va="center")

# ---------------------------------------------------------------- (i) depth sensitivity
L(146, 129, "i", "read depth")
axi = A(152, 133, 19, 24)
xs = [0, 1, 2]
for lab, mk, trio in DEPTH:
    ys = [r["signed_diff_0deg"] for r in trio]
    axi.plot(xs, ys, color=fs.mix(OUT, "white", 0.35), lw=0.7, zorder=1)
    axi.plot(xs[:1], ys[:1], mk, ms=2.6, mfc="white", mec=OUT, mew=0.6, zorder=2, ls="none")
    axi.plot(xs[1:], ys[1:], mk, ms=2.6, color=OUT, mew=0, zorder=3, ls="none")
    axi.text(2.2, ys[-1], lab, fontsize=SMALL - 1.2, va="center", ha="left", color="#555555")
axi.set_xlim(-0.3, 2.3)
axi.set_ylim(0.06, 0.22)
axi.set_yticks([0.1, 0.15, 0.2])
axi.set_xticks(xs)
axi.set_xticklabels(["unique\nsites", "equal\ndepth", "read\nweight"], fontsize=TICK - 1.2)
spines(axi)
axi.set_ylabel("UV minus naked", labelpad=1.5)

# ---------------------------------------------------------------- legend + save
fs.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_MM * MM - 0.01)
fs.save(fig, "fig3_crossphylum_cfdna")
