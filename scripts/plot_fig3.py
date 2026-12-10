"""Figure 3 — Paired cellular-versus-naked-DNA contrasts: chromatin, not sequence, sets the rotational
phase of retroviral integration and UV photolesions; blind recovery of the +/-36.5 bp (SHL +/-3.5)
intasome docking contacts; and why naked-DNA controls are indispensable.

Deterministic; reads only committed artifacts:
  results/audit3_vault_track2.json, results/audit3_vault_track4.json, results/audit3_vault_summary.json
  results/audit2_valdev_summary.json, results/audit2_valdev_track4.json
  results/sandbox_v03_retroviral_causal.json
Writes figures/fig3_paired_causal.{png,pdf}.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

import figstyle_phase as S

S.setup()

vt2 = S.load("audit3_vault_track2.json")
vt4 = S.load("audit3_vault_track4.json")
a3s = S.load("audit3_vault_summary.json")
a2s = S.load("audit2_valdev_summary.json")
a2t4 = S.load("audit2_valdev_track4.json")
v03 = S.load("sandbox_v03_retroviral_causal.json")

A2 = "A2_HeLa_chem_shiftm1"
pfv_c = vt2["arms"]["PFV_Cellular_WT_hg38"]
pfv_n = vt2["arms"]["PFV_InVitro_NakedDNA_hg38"]
mlv = vt2["arms"]["MLV_K562_WT"]
pair_pfv = vt2["direct_pfv_cell_vs_naked"]
cpd_c = vt4["arms"]["UV_CPD_Cellular_GSE119249"]
cpd_n = vt4["arms"]["UV_CPD_NakedDNA_GSE119249"]
gm = vt4["arms"]["UV_CPD_GM12878_GSE98025"]
pair_cpd = vt4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]
f3 = a2s["falsification_F3_naked_uv"]["UV_64PP_NakedDNA_GSE98025"]
shl = a3s["shl35_docking_arm"]
shl_val = [r for r in a2s["tier2_arms"] if r["arm"] == "SHL35_Docking_PFV_WT_vs_Naked"][0]
pb = v03["arms"]["piggyBat_WT_HCT116_hg38"][A2]["shl35_docking"]

# --- checks against the registered numbers (from the JSONs; nothing typed)
assert pair_pfv["SHL35_cell_minus_naked"]["excess_diff"] == shl["vault_excess_diff"]
assert pair_pfv["A2_HeLa_chem_dev_dir_180"]["p_FWER_cell_vs_naked_swap_1000"] <= 0.001
assert pair_cpd["A2_HeLa_chem_dev_dir_0"]["p_FWER_cell_vs_naked_swap_1000"] <= 0.001
cn = cpd_n["A2_chem_overlay"]
assert cn["p_FWER_shift_1000"] < 0.05 and cn["R_nb_S1_mut"] > 2  # naked CPD is NOT null (Steer 42a)
assert f3["naked_A2_hit_recurs"] and not f3["val_a1_passes_joint_gate"]
assert pfv_n[A2]["p_FWER_shift_1000"] > 0.05


def pfmt(p: float) -> str:
    return "P ≤ 0.001 (1,000 draws)" if p <= 0.0011 else f"P = {p:.3f}"


# ------------------------------------------------------------------ legend text
pa = pair_pfv["A2_HeLa_chem_dev_dir_180"]
ca = pair_cpd["A2_HeLa_chem_dev_dir_0"]
LEG_TITLE = ("Figure 3 | Paired naked-DNA controls show that chromatin, not DNA sequence, sets the rotational "
             "phase of retroviral integration and UV damage, and recover the intasome docking contacts blind.")
LEG = [
    "How to read this figure. Each curve is the relative event rate (1 = background expectation from the local "
    "sequence) at each position around human nucleosome dyads (0 = dyad; minor groove faces out at 0, ±10.3, "
    "±20.6 bp …, in half a turn later). A wave peaking on the vermilion ticks is minor-groove-out phasing; on the "
    "blue ticks, minor-groove-in. All curves are from the locked test set unless marked otherwise. "
    "(a) Design: the same integrase or UV dose is applied to living cells (chromatin) and to deproteinised naked "
    "genomic DNA, and both are read against the same nucleosome map; a sequence preference would appear in both, a "
    "chromatin effect only in cells. The foamy-virus intasome is known structurally to grip the nucleosome at "
    "superhelix locations ±3.5, i.e. ±36.5 bp from the dyad.",
    f"(b) PFV integration in cells (blue) follows a minor-groove-in wave ({S.sg(pfv_c[A2]['phi_rate_deg'])}, "
    f"amplitude {pfv_c[A2]['approx_rel_rate_amp_f0']:.3f}) with twin spikes exactly at ±36.5 bp; on naked DNA "
    f"(grey) it is flat (amplitude {pfv_n[A2]['approx_rel_rate_amp_f0']:.3f}, {pfmt(pfv_n[A2]['p_FWER_shift_1000'])}). "
    f"MLV integration in K562 cells (thin blue, unpaired) shows the same phase ({S.sg(mlv[A2]['phi_rate_deg'])}). "
    "The paired swap test compares cells with naked DNA directly; $A_{\\mathrm{rot}}$ is the cells-minus-naked rotational "
    "contrast projected on the expected phase, in raw units (not comparable with amplitude). "
    "(c) Docking-spike excess, cells minus naked DNA, with bootstrap 95% intervals, on the three disjoint "
    "chromosome sets; the window was fixed on the development set before the other two were opened, and P is a "
    "bootstrap proportion. The non-retroviral piggyBat transposon (development set) shows no spike.",
    f"(d) UV cyclobutane pyrimidine dimers (CPD) in A375 cells (vermilion) follow a minor-groove-out wave "
    f"({S.sg(cpd_c['A2_chem_overlay']['phi_rate_deg'])}, amplitude {cpd_c['A2_chem_overlay']['approx_rel_rate_amp_f0']:.3f}); "
    f"replicated in GM12878 cells (thin, unpaired, {S.sg(gm['A2_chem_overlay']['phi_rate_deg'])}). Naked UV-irradiated "
    "DNA (grey) is not flat: it carries a weak opposite-phase signal "
    f"(amplitude {cn['approx_rel_rate_amp_f0']:.3f}, R = {cn['R_nb_S1_mut']:.2f}, P = {cn['p_FWER_shift_1000']:.3f}, "
    f"{S.sg(cn['phi_rate_deg'])}). The cellular wave is far stronger (paired swap test {pfmt(ca['p_FWER_cell_vs_naked_swap_1000'])}). "
    "(e) The same results as phasors: arrow angle = phase, arrow length = amplitude (square-root scale). Cellular "
    "and naked arrows point in opposite directions or the naked arrow is negligible.",
    "(f) The naked-DNA warning. x = map-free sequence signal (mouse template), y = physical overlay signal (both "
    "as narrowband selectivity R; dashed lines R = 2). Naked UV (6-4) photoproducts, tested on the validation "
    f"holdout, give a strong physical signal (R = {f3['val_a2_R_nb']:.2f}, {pfmt(f3['val_a2_p_FWER'])}, "
    f"{S.sg(f3['val_a2_phi_deg'])}) with no sequence signal (R = {f3['val_a1_R_nb']:.2f}): a periodic overlay on "
    "deproteinised DNA can arise without chromatin. Hence only paired arms support a causal chromatin claim; "
    "unpaired arms (MLV, GM12878) are described as consistent with chromatin phasing.",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 4.72
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


def groove_ticks(ax, y0, y1):
    for k in range(-7, 8):
        ax.plot([10.3 * k] * 2, [y0, y1], color=S.OUT, lw=0.6, alpha=0.7, solid_capstyle="butt")
        if abs(10.3 * (k + 0.5)) <= 73:
            ax.plot([10.3 * (k + 0.5)] * 2, [y0, y1], color=S.IN, lw=0.6, alpha=0.7, solid_capstyle="butt")


# ------------------------------------------------------------------ (a) schematic
L(0.05, 0.17, "a", "Paired design")
ax = ax_at(0.10, 0.30, 1.85, 1.75)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
for (x0, lbl, chrom) in ((0.2, "living cells", True), (5.2, "naked DNA", False)):
    ax.add_patch(Rectangle((x0, 5.2), 4.6, 3.6, fc="#FAFAFA", ec="#BBBBBB", lw=0.6))
    ax.text(x0 + 2.3, 9.15, lbl, ha="center", fontsize=S.SMALL, fontweight="bold")
    for i, xc in enumerate((x0 + 1.15, x0 + 3.45)):
        if chrom:
            ax.add_patch(Circle((xc, 7.0), 0.75, fc="#E3E3E3", ec="#999999", lw=0.5))
            th = np.linspace(0, 1.65 * 2 * np.pi, 200)
            ax.plot(xc + 0.95 * np.cos(th), 7.0 + 0.95 * np.sin(th) * 0.55, color=S.INK, lw=0.7)
        else:
            xx = np.linspace(xc - 1.0, xc + 1.0, 100)
            ax.plot(xx, 7.0 + 0.25 * np.sin(xx * 7), color=S.INK, lw=0.7)
    ax.text(x0 + 2.3, 5.55, "integrase or UV", ha="center", fontsize=S.SMALL - 0.8, color="#555555")
ax.add_patch(FancyArrowPatch((2.5, 5.0), (4.6, 3.6), arrowstyle="-|>", mutation_scale=5, color=S.INK, lw=0.6))
ax.add_patch(FancyArrowPatch((7.5, 5.0), (5.4, 3.6), arrowstyle="-|>", mutation_scale=5, color=S.INK, lw=0.6))
ax.text(5.0, 2.9, "same dyad map, same statistic", ha="center", fontsize=S.SMALL - 0.4)
ax.text(5.0, 1.85, "cells − naked = chromatin effect", ha="center", fontsize=S.SMALL - 0.4, style="italic",
        color=S.MAPFREE)
ax.text(5.0, 0.65, "intasome grips nucleosome at\n±36.5 bp (superhelix location ±3.5)", ha="center",
        fontsize=S.SMALL - 0.8, color="#555555", va="center")

# ------------------------------------------------------------------ (b) PFV curves
L(2.12, 0.17, "b", "Retroviral integration, locked test set")
ax = ax_at(2.45, 0.32, 2.65, 1.70)
c_cell = np.array(vt2["plot_curves"]["PFV_Cellular_WT_hg38"])
c_nak = np.array(vt2["plot_curves"]["PFV_InVitro_NakedDNA_hg38"])
c_mlv = np.array(vt2["plot_curves"]["MLV_K562_WT"])
assert len(c_cell) == len(S.T146)
groove_ticks(ax, 0.22, 0.30)
ax.axhline(1.0, color="#BBBBBB", lw=0.5)
ax.plot(S.T146, c_nak, color=S.NAKED, lw=0.9, label="PFV, naked DNA")
ax.plot(S.T146, c_mlv, color=S.IN, lw=0.6, alpha=0.6, label="MLV, K562 cells (unpaired)")
ax.plot(S.T146, c_cell, color=S.IN, lw=1.2, label="PFV, cells")
for x in (-36.5, 36.5):
    ax.annotate("", xy=(x, 3.12), xytext=(x, 3.42), arrowprops=dict(arrowstyle="-|>", color=S.INK, lw=0.6,
                                                                      mutation_scale=5))
ax.text(0, 3.32, "±36.5 bp docking spikes", ha="center", va="center", fontsize=S.SMALL - 0.4)
ax.set_xlim(-73, 73)
ax.set_ylim(0.22, 4.35)
ax.set_xticks([-73, -36.5, 0, 36.5, 73])
ax.set_xticklabels(["−73", "−36.5", "0", "+36.5", "+73"])
ax.set_xlabel("distance from nucleosome dyad (bp)")
ax.set_ylabel("relative integration rate")
ax.legend(loc="upper left", fontsize=S.SMALL - 0.8, handlelength=1.4, borderaxespad=0.1, labelspacing=0.2)
ax.text(72, 4.3, f"cells − naked, paired swap:\n$A_{{\\mathrm{{rot}}}}$ {pa['A_rot_diff_cell_minus_naked']:+.3f} "
        f"[{pa['A_rot_diff_boot95_ci'][0]:.3f}, {pa['A_rot_diff_boot95_ci'][1]:.3f}]\n"
        f"{pfmt(pa['p_FWER_cell_vs_naked_swap_1000'])}", ha="right", va="top", fontsize=S.SMALL - 1.0,
        color="#444444")

# ------------------------------------------------------------------ (c) SHL docking forest
L(5.25, 0.17, "c", "±36.5 bp docking excess")
ax = ax_at(5.75, 0.32, 1.25, 1.70)
rows = [
    ("development", shl["dev_excess_diff"], shl["dev_boot95_ci"], S.IN),
    ("validation", shl_val["val_excess_diff"], shl_val["val_boot95_ci"], S.IN),
    ("locked test", shl["vault_excess_diff"], shl["vault_boot95_ci"], S.IN),
    ("piggyBat\n(non-retroviral)", pb["excess_over_local_flank"], pb["excess_boot95_ci"], S.NAKED),
]
for i, (lbl, v, ci, col) in enumerate(rows):
    ax.plot(ci, [i, i], color=col, lw=1.3)
    ax.plot([v], [i], "o", ms=4.2, color=col, mfc=col if i < 3 else "white")
    ax.text(-0.28, i, lbl, ha="right", va="center", fontsize=S.SMALL - 0.4)
ax.axvline(0, color="#999999", lw=0.6, ls=(0, (3, 2)))
ax.set_ylim(3.6, -0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.3, 3.1)
ax.set_xlabel("spike excess\n(PFV: cells − naked)")
ax.text(3.05, 2.45, f"bootstrap\nP ≤ 0.001", fontsize=S.SMALL - 1.0, ha="right", va="center", color="#555555")

# ------------------------------------------------------------------ (d) UV CPD curves
L(0.05, 2.65, "d", "UV photolesions, locked test set")
ax = ax_at(0.45, 2.80, 2.55, 1.55)
cc = np.array(vt4["plot_curves"]["UV_CPD_Cellular_GSE119249"])
cnk = np.array(vt4["plot_curves"]["UV_CPD_NakedDNA_GSE119249"])
cg = np.array(vt4["plot_curves"]["UV_CPD_GM12878_GSE98025"])
groove_ticks(ax, 0.83, 0.845)
ax.axhline(1.0, color="#BBBBBB", lw=0.5)
ax.plot(S.T146, cnk, color=S.NAKED, lw=0.9, label="CPD, naked DNA")
ax.plot(S.T146, cg, color=S.OUT, lw=0.6, alpha=0.6, label="CPD, GM12878 (unpaired)")
ax.plot(S.T146, cc, color=S.OUT, lw=1.2, label="CPD, A375 cells")
ax.set_xlim(-73, 73)
ax.set_ylim(0.83, 1.37)
ax.set_xlabel("distance from nucleosome dyad (bp)")
ax.set_ylabel("relative lesion rate")
ax.legend(loc="upper left", fontsize=S.SMALL - 0.8, handlelength=1.4, borderaxespad=0.1, labelspacing=0.2)
ax.text(72, 1.365, f"naked DNA: weak opposite phase\namp {cn['approx_rel_rate_amp_f0']:.3f}, R = "
        f"{cn['R_nb_S1_mut']:.2f}, P = {cn['p_FWER_shift_1000']:.3f}\ncells − naked: $A_{{\\mathrm{{rot}}}}$ "
        f"{ca['A_rot_diff_cell_minus_naked']:+.3f} [{ca['A_rot_diff_boot95_ci'][0]:.3f}, "
        f"{ca['A_rot_diff_boot95_ci'][1]:.3f}]\n{pfmt(ca['p_FWER_cell_vs_naked_swap_1000'])}", ha="right", va="top",
        fontsize=S.SMALL - 1.0, color="#444444")

# ------------------------------------------------------------------ (e) phasors
L(3.20, 2.65, "e", "Phasors: cells vs naked")
ax = fig.add_axes([3.40 / S.FIG_W, (H - 2.92 - 1.40) / H, 1.40 / S.FIG_W, 1.40 / H], projection="polar")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ticks = [0.01, 0.05, 0.1, 0.2, 0.3]
ax.set_ylim(0, math.sqrt(0.34))
ax.set_yticks([math.sqrt(t) for t in ticks])
ax.set_yticklabels([str(t) for t in ticks], fontsize=S.SMALL - 1.6, color="#888888")
ax.set_rlabel_position(68)
ax.set_xticks(np.radians([0, 90, 180, 270]))
ax.set_xticklabels(["0° out", "", "180° in", ""], fontsize=S.SMALL - 0.6)
ax.grid(color=S.GRID, lw=0.5)
ax.spines["polar"].set_color("#CCCCCC")
vecs = [
    ("PFV cells", pfv_c[A2]["phi_rate_deg"], pfv_c[A2]["approx_rel_rate_amp_f0"], S.IN, 1.5, "-"),
    ("PFV naked", pfv_n[A2]["phi_rate_deg"], pfv_n[A2]["approx_rel_rate_amp_f0"], S.NAKED, 1.0, "-"),
    ("CPD cells", cpd_c["A2_chem_overlay"]["phi_rate_deg"], cpd_c["A2_chem_overlay"]["approx_rel_rate_amp_f0"],
     S.OUT, 1.5, "-"),
    ("CPD naked", cn["phi_rate_deg"], cn["approx_rel_rate_amp_f0"], S.NAKED, 1.0, "-"),
    ("(6-4) naked*", f3["val_a2_phi_deg"], f3["val_a2_amp_f0"], "#444444", 1.0, "--"),
]
for lbl, ph, amp, col, lw, ls in vecs:
    ax.annotate("", xy=(math.radians(ph), math.sqrt(amp)), xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=lw, ls=ls, mutation_scale=5, shrinkA=0, shrinkB=0))
hs = [Line2D([], [], color=c, lw=w, ls=s_, label=l) for l, _, _, c, w, s_ in vecs]
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(4.82 / S.FIG_W, 1 - 2.95 / H), fontsize=S.SMALL - 1.0,
           handlelength=1.3, labelspacing=0.25, borderaxespad=0)
fig.text(4.85 / S.FIG_W, 1 - 3.95 / H, "* validation holdout", fontsize=S.SMALL - 1.4, color="#666666")

# ------------------------------------------------------------------ (f) sequence vs physical quadrant
L(5.45, 2.65, "f", "Naked-DNA warning")
ax = ax_at(5.92, 2.85, 1.10, 1.25)
pts = [
    ("PFV cells", pfv_c["A1_mapfree_mouseMC"]["M12"]["rank12"]["R_nb"], pfv_c[A2]["R_nb_S1_mut"], S.IN, "o"),
    ("PFV naked", pfv_n["A1_mapfree_mouseMC"]["M12"]["rank12"]["R_nb"], pfv_n[A2]["R_nb_S1_mut"], S.NAKED, "o"),
    ("CPD cells", cpd_c["A1_mapfree_mouseMC"]["rank12"]["R_nb"], cpd_c["A2_chem_overlay"]["R_nb_S1_mut"], S.OUT, "s"),
    ("CPD naked", cpd_n["A1_mapfree_mouseMC"]["rank12"]["R_nb"], cn["R_nb_S1_mut"], S.NAKED, "s"),
    ("(6-4) naked*", f3["val_a1_R_nb"], f3["val_a2_R_nb"], "#444444", "D"),
]
ax.axvspan(0.03, 2, ymin=0, ymax=1, color="#F6F6F6", lw=0)
ax.axhline(2, color="#999999", lw=0.6, ls=(0, (3, 2)))
ax.axvline(2, color="#999999", lw=0.6, ls=(0, (3, 2)))
offs = {"PFV cells": (4, 3), "PFV naked": (4, -2), "CPD cells": (-4, -6), "CPD naked": (4, 2),
        "(6-4) naked*": (4, 1)}
for lbl, x, yv, col, mk in pts:
    ax.plot([max(x, 0.04)], [yv], mk, ms=4.0, color=col, mfc=col if "naked" not in lbl else "white", mew=0.9)
    ha = "right" if offs[lbl][0] < 0 else "left"
    ax.annotate(lbl, (max(x, 0.04), yv), xytext=offs[lbl], textcoords="offset points", fontsize=S.SMALL - 1.4,
                ha=ha, va="center", color=col if col != S.NAKED else "#555555")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.03, 30)
ax.set_ylim(0.2, 150)
ax.set_xlabel("map-free sequence R")
ax.set_ylabel("physical overlay R")
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.yaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"]); ax.set_yticks([1, 10, 100]); ax.set_yticklabels(["1", "10", "100"])
ax.text(0.035, 120, "physical\nonly", fontsize=S.SMALL - 1.4, va="top", color="#777777", style="italic")

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig3_paired_causal")
