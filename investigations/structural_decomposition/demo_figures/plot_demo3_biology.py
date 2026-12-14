#!/usr/bin/env python3
"""Exploratory demo 3: candidate biology from the new datasets, with the geometry check each claim must pass."""
from demo_common import *

fs.setup()
x = np.arange(-200, 201, 5)
POL, G4 = fs.OUT, fs.MAPFREE


def fwhm(k):
    """Width of the region around the peak that stays above half of it (linear interpolation, outermost crossings)."""
    p = np.array(ARMS_P[k]); xx = np.linspace(-200, 200, 4001); y = np.interp(xx, x, p)
    on = xx[y >= y.max() / 2]
    return on[-1] - on[0]


ARMS_P = {**{k: v["p_coh"] for k, v in STAGE2["B_q1_q3_arms"].items()}, **{k: v["p_coh"] for k, v in SCAN.items()}}
SHAPE = ["GSE296340_Chem_Dyad", "GSE36979_MNase_Dyad", "SBS17b", "HIV1_293T", "PROseq_NHS_Elongating", "PROseq_HS30_Elongating", "Inactive_PQS", "PFV_Naked", "UV_CPD_Naked"]
WID = {k: fwhm(k) for k in SHAPE}
print("FWHM bp:", {k: round(v) for k, v in WID.items()})

TITLE = "Exploratory demo 3 | Candidate biology in polymerase, G-quadruplex and repair data, and how far it can be trusted."
BODY = [
    "DEV chromosomes only. Candidate patterns awaiting audit; intervals are 95% throughout.",
    "a) RNA polymerase II active sites (PRO-seq, K562 cells). Polymerase inside gene bodies sits on a 10.5 bp DNA rhythm, with and without "
    "heat shock. Paused polymerase near gene starts shows none that can be detected; bumps in the grey ridges are small-sample noise.",
    "b) G-quadruplexes (G4). Motifs away from folded-G4 peaks show two sharp crests flanking the motif; folded "
    "G4s in cells show little rhythm. Motif sites are placed to the base, folded sites only by peak summits, "
    "which would blur any rhythm by itself.",
    "c) The same contrasts as numbers, with events per track. Paused and constitutive sites are few, so "
    "their wide intervals show absence of evidence, not proof that nucleosomes are missing.",
    "d) A shape check: each profile scaled to its own peak, with its width at half height. Real nucleosome rhythm (black) reaches "
    "across the 147 bp of wrapped DNA (shaded). The polymerase and G4 crests are much narrower, closer to foamy-virus "
    "integration into naked DNA, which has no nucleosomes. Local sequence preference is therefore a live alternative.",
    "e) Rhythm strength of 30 tracks against local context. The two nucleosome maps swing in opposite directions with "
    "GC content, which may reflect assay bias. All correlations are tiny (under 0.1).",
    "f) UV-repair maps. Left: GC tilts to opposite sides of the repair site in the global-only (CSB) and transcribed-strand-only (XPC) "
    "cells. Right: the estimated shift of the profile also differs in sign, but every interval spans zero, "
    "so a reversal in position is not supported.",
]
lh = fs.legend_height(TITLE, BODY) / MM
P = 158.0
H = P + lh + 2
fig = plt.figure(figsize=(W_MM * MM, H * MM), dpi=300)
banner(fig, H)


def mini(ax, rows, x0, y0, wd, sx, sy, hs, lab_x=1.5):
    o = grill(ax, x, [ssqrt(SCAN[k]["p_coh"]) for k, _, _ in rows], [c for _, _, c in rows], x0, y0, wd, sx, sy, hs, base=1.2)
    for (k, t, c), (ox, oy) in zip(rows, o):
        ax.text(ox + wd + lab_x + .78 * sx, oy + .3, t, fontsize=fs.SMALL, va="center", linespacing=1.0, color="#7B8187" if c == FLAT else mix(c, "black", .2))
    drop = hs * min(0, ssqrt(SCAN[rows[-1][0]]["p_coh"]).min())
    iso_xaxis(ax, x0, y0 + drop, wd, x, (-200, -73, 0, 73, 200), "distance from site (bp)", base=1.2)
    height_ruler(ax, o[0][0] - 1.5, o[0][1], hs, [0, .1, .2, np.sqrt(.07)], ["0", ".01", ".04", ".07"], "coherent power")


# ---------------------------------------------------------------- a: Pol II
letter(fig, H, 2, 8.5, "a", "RNA polymerase II: moving versus paused")
ax = mm_axes(fig, H, 2, 10, 88, 62, data=True)
y = 55
ax.plot([4, 80], [y, y], color=fs.INK, lw=.8)
ax.plot([12, 12], [y, y + 4], color=fs.INK, lw=.9)
ax.annotate("", (18, y + 4), (11.8, y + 4), arrowprops=dict(arrowstyle="-|>,head_width=.15,head_length=.3", color=fs.INK, lw=.9))
ax.text(10.6, y + 4, "gene start", fontsize=fs.SMALL, ha="right", va="center")
ax.add_patch(plt.Rectangle((13.5, y - 1), 6, 2, fc=FLAT, ec="none", zorder=3)), ax.add_patch(plt.Rectangle((34, y - 1), 46, 2, fc=POL, ec="none", zorder=3))
for px, c in ((16.5, "#8A8F94"), (46, POL), (58, POL), (70, POL)):
    ax.add_patch(plt.matplotlib.patches.Ellipse((px, y), 5, 3.6, fc=mix(c, "white", .25), ec=mix(c, "black", .3), lw=.6, zorder=4))
ax.text(16.5, y - 3.8, "paused, +15 to +100 bp", fontsize=fs.SMALL, ha="center", va="center", color="#7B8187")
ax.text(58, y - 3.8, "elongating, beyond +1 kb", fontsize=fs.SMALL, ha="center", va="center", color=mix(POL, "black", .2))
ax.plot([26, 28], [y - 1.2, y + 1.2], color=fs.INK, lw=.8), ax.plot([27.2, 29.2], [y - 1.2, y + 1.2], color=fs.INK, lw=.8)
mini(ax, [("PROseq_NHS_Elongating", "elongating", POL), ("PROseq_HS30_Elongating", "elongating,\nheat shock", mix(POL, "white", .25)),
          ("PROseq_NHS_Paused", "paused", FLAT), ("PROseq_HS30_Paused", "paused,\nheat shock", FLAT)], 7, 9.5, 55, 2.2, 5.2, 72)

# ---------------------------------------------------------------- b: G4
letter(fig, H, 92, 8.5, "b", "G-quadruplexes: bare motif versus folded in cells")
ax = mm_axes(fig, H, 92, 10, 88, 62, data=True)
ax.plot([6, 34], [y, y], color=fs.INK, lw=.8)
for i in range(4):
    ax.add_patch(plt.Rectangle((12.5 + i * 4.2, y - 1), 2.6, 2, fc=G4, ec="none", zorder=3))
ax.text(20, y - 3.8, "unfolded motif (four G-runs)", fontsize=fs.SMALL, ha="center", va="center", color=mix(G4, "black", .2))
ax.plot([46, 57], [y, y], color=fs.INK, lw=.8), ax.plot([65, 76], [y, y], color=fs.INK, lw=.8)
for j in range(3):
    q = np.array([(57, 0), (63, 0), (65.4, 1.5), (59.4, 1.5)]) + [0, y - .3 + j * 1.7]
    ax.add_patch(plt.Polygon(q, fc=mix(G4, "white", .55), ec=mix(G4, "black", .1), lw=.7, zorder=3 + j))
ax.text(61, y - 3.8, "folded, located by peak summit", fontsize=fs.SMALL, ha="center", va="center", color="#555B61")
mini(ax, [("Inactive_PQS", "unfolded\nmotifs", G4), ("eG4_CellSpecific", "folded,\n1 cell line", mix(G4, "white", .45)),
          ("eG4_All", "folded, all", mix(G4, "white", .6)), ("eG4_Constitutive", "folded,\n≥3 lines", FLAT)], 9, 9.5, 55, 2.2, 5.2, 72)

# ---------------------------------------------------------------- c: forest
letter(fig, H, 2, 79, "c", "Central rhythm above the flanks")
ax = mm_axes(fig, H, 31, 82.5, 42, 29)
ROW = [("PROseq_NHS_Elongating", "elongating", POL), ("PROseq_HS30_Elongating", "elongating, heat", POL), ("PROseq_NHS_Paused", "paused", "#9AA0A6"),
       ("PROseq_HS30_Paused", "paused, heat", "#9AA0A6"), None, ("Inactive_PQS", "unfolded motifs", G4), ("eG4_CellSpecific", "folded, 1 line", G4),
       ("eG4_All", "folded, all", G4), ("eG4_Constitutive", "folded, ≥3 lines", "#9AA0A6")]
for i, r in enumerate(ROW):
    if r:
        e = est(SCAN[r[0]]["q1"]["p_coh_core_minus_flank"])
        ax.plot(e[1:], [-i, -i], color=r[2], lw=1.2), ax.plot(e[0], -i, "o", ms=4.6, color=r[2], mec="white", mew=.5, zorder=3)
        ax.text(.0268, -i, f"{SCAN[r[0]]['n_matched_pairs']:,}", fontsize=fs.SMALL, va="center", ha="left", color="#666666")
ax.text(.0268, 1.0, "events", fontsize=fs.SMALL, color="#666666", va="center")
ax.axvline(0, color=fs.INK, lw=.6)
ax.set_yticks([-i for i, r in enumerate(ROW) if r], [r[1] for r in ROW if r], fontsize=fs.SMALL)
ax.set_xticks([-.01, 0, .01, .02], ["−0.01", "0", "0.01", "0.02"]), ax.set_xlim(-.0125, .026), ax.set_ylim(-8.6, .6)
ax.set_xlabel("coherent power, centre minus flank")

# ---------------------------------------------------------------- d: shape check
letter(fig, H, 92, 79, "d", "Shape check: as wide as a nucleosome?")
ax = mm_axes(fig, H, 103, 82.5, 48, 29)
ax.axvspan(-73, 73, color="#EEF0F2", zorder=0)
STY = {"GSE296340_Chem_Dyad": (fs.INK, 1.5, "-", "chemical dyads"), "GSE36979_MNase_Dyad": (fs.INK, 1.2, (0, (3, 1.5)), "MNase dyads"),
       "PROseq_NHS_Elongating": (POL, 1.5, "-", "Pol II, elongating"), "PROseq_HS30_Elongating": (POL, 1.1, (0, (3, 1.5)), "Pol II, heat"),
       "Inactive_PQS": (G4, 1.5, "-", "unfolded G4 motifs"),
       "PFV_Naked": ("#8A8F94", 1.3, (0, (1, 1)), "PFV on naked DNA")}
for i, (k, (c, lw, ls, t)) in enumerate(STY.items()):
    p = np.array(ARMS_P[k])
    ax.plot(x, p / p.max(), color=c, lw=lw, ls=ls, zorder=3)
    yy = 1.0 - i * .18
    ax.plot([212, 238], [yy, yy], color=c, lw=lw, ls=ls, clip_on=False)
    ax.text(246, yy, f"{t}", fontsize=fs.SMALL, va="center", ha="left")
    ax.text(246, yy - .07, f"{WID[k]:.0f} bp", fontsize=5.4, va="center", ha="left", color="#666666")
ax.set_xlim(-200, 200), ax.set_ylim(-.06, 1.06), ax.set_xticks([-200, -73, 0, 73, 200], ["−200", "−73", "0", "+73", "+200"])
ax.set_yticks([0, .5, 1], ["0", "½", "peak"]), ax.set_xlabel("distance from site (bp)")

# ---------------------------------------------------------------- e: compartments
letter(fig, H, 2, 122, "e", "Rhythm strength and genomic context")
ax = mm_axes(fig, H, 31, 127, 50, 23)
FE = [("block_gc", "GC content"), ("near_tss", "near gene start"), ("ctcf_bound", "CTCF-bound"), ("exonic", "exon overlap"), ("raw_density_1kb", "event density")]
for i, (f, t) in enumerate(FE):
    for k, v in COMP.items():
        if k not in ("GSE296340_Chem_Dyad", "GSE36979_MNase_Dyad"):
            ax.plot([v["c_rot"][f]["rho"]] * 2, [-i - .2, -i + .2], color="#B4B9BE", lw=.8, zorder=1)
    a, b = (COMP[k]["c_rot"][f]["rho"] for k in ("GSE296340_Chem_Dyad", "GSE36979_MNase_Dyad"))
    ax.plot([a, b], [-i, -i], color=fs.INK, lw=.7, zorder=2)
    ax.plot(a, -i, "o", ms=5, color=fs.INK, mec="white", mew=.5, zorder=3), ax.plot(b, -i, "s", ms=4.2, mfc="white", mec=fs.INK, mew=1.0, zorder=3)
rmax = max(abs(v["c_rot"][f]["rho"]) for v in COMP.values() for f, _ in FE)
print("max |rho|", rmax); assert rmax < .1
ax.axvline(0, color=fs.INK, lw=.6)
ax.set_yticks([-i for i in range(5)], [t for _, t in FE], fontsize=fs.SMALL), ax.set_ylim(-4.5, .5), ax.set_xlim(-.075, .075)
ax.set_xticks([-.05, 0, .05], ["−0.05", "0", "+0.05"]), ax.set_xlabel("rank correlation with rhythm strength")
ax.text(-.0532, .95, "MNase map", fontsize=fs.SMALL, ha="center", va="center")
ax.text(.0657, .95, "chemical map", fontsize=fs.SMALL, ha="center", va="center")

# ---------------------------------------------------------------- f: XR-seq
letter(fig, H, 92, 122, "f", "UV repair: what reverses, and what does not")
XR = [("XRseq_WT_CPD1h", "wild type", "#A3A9AF"), ("XRseq_CSB_GGNER", "CSB, global", SLATE), ("XRseq_XPC_TCNER", "XPC, transcribed", fs.INK)]
a1, a2 = mm_axes(fig, H, 116, 129, 25, 18), mm_axes(fig, H, 149, 129, 27, 18)
for i, (k, t, c) in enumerate(XR):
    e = np.array(est(SCAN[k]["q2"]["asym_gc_down_minus_up"])) * 100
    a1.plot(e[1:], [-i, -i], color=c, lw=1.2), a1.plot(e[0], -i, "o", ms=4.8, color=c, mec="white", mew=.5)
    q = SCAN[k]["q2"]
    assert q["d_hat_incoh_ci95_bp"][0] < 0 < q["d_hat_incoh_ci95_bp"][1]
    a2.plot(q["d_hat_incoh_ci95_bp"], [-i, -i], color=c, lw=1.2), a2.plot(q["d_hat_incoh_bp"], -i, "o", ms=4.8, mfc="white", mec=c, mew=1.1)
for a in (a1, a2):
    a.axvline(0, color=fs.INK, lw=.6), a.set_ylim(-2.5, .5)
a1.set_yticks([0, -1, -2], [t for _, t, _ in XR], fontsize=fs.SMALL), a2.set_yticks([])
a1.set_xlim(-1.05, 1.05), a1.set_xticks([-1, 0, 1], ["−1", "0", "+1"]), a1.set_xlabel("GC, downstream\nminus upstream (% pts)")
a2.set_xlim(-190, 190), a2.set_xticks([-150, 0, 150], ["−150", "0", "+150"]), a2.set_xlabel("estimated shift of\nprofile (bp)")
a1.text(0, .95, "resolved", fontsize=fs.SMALL, style="italic", ha="center", va="center"), a2.text(0, .95, "not resolved", fontsize=fs.SMALL, style="italic", ha="center", va="center")

fs.legend_block(fig, TITLE, BODY, (lh + 1) * MM)
finish(fig, "demo3_candidate_biology")
