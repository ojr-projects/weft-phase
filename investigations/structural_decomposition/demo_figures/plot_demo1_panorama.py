#!/usr/bin/env python3
"""Exploratory demo 1: shape-of-the-data panorama (41 tracks) and what sits under one pooled score."""
from demo_common import *

fs.setup()
tracks = {**STAGE2["B_q1_q3_arms"], **{k: STAGE2["C_q2_oriented"][k] for k in ("GENCODE_TSS", "GENCODE_3SS")}, **SCAN}
N = len(tracks)
x = np.arange(-200, 201, 5)


def colour(k):
    q = est(tracks[k]["q1"]["p_coh_core_minus_flank"])
    if q[1] <= 0 <= q[2] or k.startswith("XRseq"):
        return FLAT
    c = ARMS.get(k, {}).get("rot_cancellation")
    if c is None or c["coh_z"] < 3:
        return SLATE
    d = abs(fs.wrap_deg(c["coh_phi_deg"]))
    return fs.OUT if d <= 60 else fs.IN if d >= 120 else SLATE


order = sorted(tracks, key=lambda k: -tracks[k]["q1"]["p_coh_core_minus_flank"]["estimate"])
cols = {k: colour(k) for k in order}
n_res = sum(not (est(tracks[k]["q1"]["p_coh_core_minus_flank"])[1] <= 0) for k in order)

TITLE = "Exploratory demo 1 | The shape of the data: most genomic tracks are nearly flat cloth, a few are deeply ridged."
BODY = [
    "DEV chromosomes only (chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22). These are candidate patterns, not confirmed findings.",
    f"a) One ridge per track, {N} in all, ranked by how much the 10.5 bp DNA rhythm near the events exceeds that in "
    "the flanks. Ridge height shows how strongly the rhythm stays in step from event to event (square root of "
    "coherent power, one scale throughout, so faint ridges stay visible). Orange: DNA minor groove facing outwards; blue: "
    "facing inwards; slate: rhythm present but direction unresolved or not computed; pale grey: 95% interval includes "
    "zero, so bumps there are small-sample noise. † UV-repair tracks are binned at 25 bp, too coarse to show a 10.5 bp rhythm, so they are greyed out.",
    "b) The same tracks by rhythm (vertical) and by GC enrichment at the centre (horizontal); bars are 95% intervals. "
    "Chemically mapped dyads and SBS17b rise without GC enrichment; folded G4s and bound CTCF or NRF1 sites shift in GC with "
    "little rhythm. GC-rich centres alone therefore do not imply nucleosome phasing.",
    "c) Rhythm that adds up across events (horizontal) against rhythm present in single events even when their phases "
    "disagree (vertical), both as Z-scores. Open diamonds are planted test signals. Black rings mark hidden "
    "signal: coherent-to-incoherent ratio below 0.25 with a positive excess at P ≤ 0.01. The planted "
    "opposite-phase mixture is caught, as are plasma DNA midpoints and three Pol II tracks; CTCF and NRF1 are not.",
]
lh = fs.legend_height(TITLE, BODY) / MM
P = 152.0
H = P + lh + 2
fig = plt.figure(figsize=(W_MM * MM, H * MM), dpi=300)
banner(fig, H)

# ---------------------------------------------------------------- a: the grill
letter(fig, H, 2, 8.5, "a", f"{N} genomic tracks, one woven landscape")
ax = mm_axes(fig, H, 0, 10, 117, P - 12, data=True)
sx, sy, hs, wd = 0.45, 2.5, 20.0, 60.0
x0, y0 = 5.0, 11.5
org = grill(ax, x, [ssqrt(tracks[k]["p_coh"]) for k in order], [cols[k] for k in order], x0, y0, wd, sx, sy, hs, base=1.3)
for k, (ox, oy) in zip(order, org):
    c = cols[k]
    ax.text(ox + wd + 1.6, oy - 0.1, NAMES[k] + (" †" if k.startswith("XRseq") else ""), fontsize=fs.SMALL, va="center",
            color="#8A8F94" if c == FLAT else mix(c, "black", 0.15))
for s in (-73, 73):  # nucleosome edges, drawn across the cloth
    a = (s + 200) / 400 * wd
    ax.plot([org[-1][0] + a, org[0][0] + a], [org[-1][1] - 0.7, org[0][1] - 0.7], color=fs.INK, lw=0.5, ls=(0, (2, 2)),
            alpha=0.55, zorder=5)
drop = max(0.0, -hs * min(ssqrt(tracks[order[-1]]["p_coh"])))  # the front ridge dips below zero
iso_xaxis(ax, x0, y0 - drop - 0.6, wd, x, (-200, -73, 0, 73, 200), "distance from event (bp)")
ox, oy = org[0]
height_ruler(ax, ox - 1.5, oy, hs, [0, np.sqrt(.1), np.sqrt(.5), 1], ["0", "0.1", "0.5", "1"], "coherent\npower")

# ---------------------------------------------------------------- b: rhythm vs composition
letter(fig, H, 118, 8.5, "b", "Rhythm is not just GC content")
ax = mm_axes(fig, H, 131, 13, 45, 50)
for k in reversed(order):
    py, px = est(tracks[k]["q1"]["p_coh_core_minus_flank"]), est(tracks[k]["q1"]["delta_gc_core_minus_flank"])
    c = cols[k]
    ax.plot(np.array(px[1:]) * 100, [py[0]] * 2, color=c, lw=0.7, alpha=0.8, zorder=2)
    ax.plot([px[0] * 100] * 2, py[1:], color=c, lw=0.7, alpha=0.8, zorder=2)
    ax.plot(px[0] * 100, py[0], "o", ms=3.8, mfc=c, mec="white", mew=0.5, zorder=3)
ax.set_yscale("symlog", linthresh=0.01, linscale=0.8)
ax.set_ylim(-0.03, 2.2), ax.set_xlim(-1.4, 4.2)
ax.set_yticks([-0.01, 0, 0.01, 0.1, 1], ["−0.01", "0", "0.01", "0.1", "1"])
ax.minorticks_off()
ax.set_xticks([-1, 0, 1, 2, 3], ["−1", "0", "+1", "+2", "+3"])
ax.axhline(0, color=fs.INK, lw=0.5), ax.axvline(0, color=fs.INK, lw=0.5)
ax.set_xlabel("GC, centre minus flank (% points)")
ax.set_ylabel("coherent power, centre minus flank", labelpad=0)
for t, px, py, ha in [("chemical dyads", -.3, 1.13, "left"), ("MNase dyads", 2.62, .47, "center"), ("SBS17b", .3, .62, "left"),
                      ("PFV", .42, .27, "left"), ("HIV-1", -.28, .165, "left"), ("MLV", -1.0, .078, "center"),
                      ("SBS7a", -.75, .034, "center"), ("fly dyads", 1.22, .07, "left"), ("gene starts", 2.15, .036, "left"),
                      ("unfolded\nG4 motifs", 1.47, .037, "right"), ("folded G4", 3.25, .0135, "center"),
                      ("Pol II", .72, .0118, "left"), ("CTCF", 3.62, -.0025, "center"), ("YY1", 3.12, -.0105, "left")]:
    ax.text(px, py, t, fontsize=fs.SMALL, ha=ha, va="center", color=fs.INK, zorder=4, linespacing=0.95)

# ---------------------------------------------------------------- c: cancellation map
letter(fig, H, 118, 78, "c", "Hidden rhythm: in step or out of step?")
ax = mm_axes(fig, H, 131, 82.5, 45, 55)
ax.axhspan(-1.96, 1.96, color="#F0F1F2", zorder=0)
ax.axhline(0, color=fs.INK, lw=0.5)


def hidden(c):
    return c["coh_to_incoh_ratio"] < 0.25 and c["incoh_q_p"] <= 0.01 and c["incoh_q_z"] > 0


pts = []
for src, mk in ((ARMS, "o"), (ORACLES, "D")):
    for k, v in src.items():
        c = v["rot_cancellation"]
        if mk == "D":
            ax.plot(c["coh_z"], c["incoh_q_z"], "D", ms=4, mfc="white", mec=HOT if "Hotspot" in k else fs.INK, mew=0.9, zorder=4)
        else:
            ax.plot(c["coh_z"], c["incoh_q_z"], "o", ms=4.2, mfc=cols[k], mec="white", mew=0.5, zorder=3)
        if hidden(c):
            pts.append(k)
            ax.plot(c["coh_z"], c["incoh_q_z"], "o", ms=8.2, mfc="none", mec="black", mew=0.9, zorder=5)
print("ringed as hidden:", pts)
ax.set_xscale("symlog", linthresh=2, linscale=0.5), ax.set_yscale("symlog", linthresh=2, linscale=0.6)
ax.set_xlim(0, 400), ax.set_ylim(-9, 130)
ax.set_xticks([0, 2, 10, 100], ["0", "2", "10", "100"]), ax.set_yticks([-5, 0, 2, 10, 50], ["−5", "0", "2", "10", "50"])
ax.minorticks_off()
ax.set_xlabel("in-step (coherent) rhythm, Z"), ax.set_ylabel("rhythm regardless of step, Z", labelpad=1)
for t, px, py, ha in [("SBS17b", 46, 60, "right"), ("chemical\ndyads", 150, 31, "left"), ("planted,\nall sites", 68, 17, "right"),
                      ("MNase\ndyads", 112, 9.2, "left"), ("plasma DNA\nmidpoints", 5.9, 7.2, "right"), ("Pol II", 25, 4.6, "left"),
                      ("planted opposite halves", 4.7, 34, "center"), ("planted, clustered", 24, 2.6, "left"),
                      ("planted,\nspread out", 9.2, 3.05, "right"), ("HIV-1", 33, .35, "left"), ("CTCF", .35, .85, "left"),
                      ("NRF1", 1.45, -1.62, "right")]:
    ax.text(px, py, t, fontsize=fs.SMALL, ha=ha, va="center", linespacing=1.0, zorder=6)

fs.legend_block(fig, TITLE, BODY, (lh + 1) * MM)
finish(fig, "demo1_shape_of_the_data")
