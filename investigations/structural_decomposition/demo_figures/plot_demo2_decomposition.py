#!/usr/bin/env python3
"""Exploratory demo 2: how the decomposition separates spread-out, clustered and phase-cancelling signals."""
import math

from demo_common import *

fs.setup()
x = np.arange(-200, 201, 5)
DEC = {**{k: v["rot_a1"] for k, v in ORACLES.items()}, **{k: v["rot_a1"] for k, v in FULL["B_core_arms_decomp"].items()},
       **{k: v["decomp"]["rot_a1"] for k, v in FULL["C_new_datasets_scan_and_decomp"].items()}}
for k in ARMS:  # the two committed exports must agree
    assert np.allclose(DEC[k]["block_z_hist_density"], ARMS[k]["rot_block_z_density"])
    assert abs(DEC[k]["i2_pct"] - ARMS[k]["rot_i2_pct"]) < 1e-9

TITLE = "Exploratory demo 2 | One pooled score can hide three different signals; the decomposition tells them apart."
BODY = [
    "DEV chromosomes only. Planted tests mix known nucleosome dyads into background, so the right answer is known.",
    "a) Schematic, with measured values beneath each case. A weak signal spread everywhere and a strong one confined to a few "
    "places give similar pooled scores. Opposite phases cancel and leave little. I² is the share "
    "of variation between 100 kb domains beyond chance.",
    f"b) Domain-by-domain check, one ridge per track ({len(DEC)}). Height is the surplus (or dip) of domains at each "
    "score compared with a bell curve, in standard errors. Smooth cloth means the signal is spread evenly. Only the "
    "planted clusters (magenta, front) swell strongly; no real track matches them.",
    "c) The coherent 10.5 bp profile split by how crowded the neighbourhood is (events within 500 bp, isolated at the back, "
    "crowded in front); all five share one height scale. d) gives the matching amplitudes.",
    "d) Rhythm amplitude with approximate 95% intervals. The planted clusters climb steeply, the spread-out signal does not. SBS17b climbs "
    "gently, from isolated to crowded mutations. Heavily mutated tumours may supply many of the crowded sites, so this could "
    "reflect the donors in e) rather than crowding itself.",
    "e) Where variation sits. Between genomic domains, I² is at most a few per cent for every real track, even where statistically detectable; HIV-1 and MLV (3%) barely exceed "
    "CTCF (2.4%), which has no detectable rhythm. Between tumour donors, SBS17b is strikingly uneven (282 donors).",
    "f) False alarms in 50 signal-free simulations; bars are 95% intervals and the dashed line is the 5% target. "
    "Two incoherent-rhythm checks (open) run high and should not be used as primary evidence.",
]
lh = fs.legend_height(TITLE, BODY) / MM
P = 168.0
H = P + lh + 2
fig = plt.figure(figsize=(W_MM * MM, H * MM), dpi=300)
banner(fig, H)

# ---------------------------------------------------------------- a: schematic + measured read-outs
letter(fig, H, 2, 8.5, "a", "Three ways to build an average (schematic), and what is measured")
ax = mm_axes(fig, H, 5, 10, 170, 29, data=True)
CASES = [("Oracle_Uniform_10pct", "spread thinly everywhere", fs.OUT), ("Oracle_Hotspot_10pct", "packed into a few places", HOT),
         ("Oracle_Opposite_50_50", "strong, but in opposite phases", fs.IN)]
for c, (k, t, col) in enumerate(CASES):
    x0 = 1 + c * 58
    ax.text(x0, 27, t, fontsize=fs.AX, color=mix(col, "black", .15), va="center", fontweight="bold")
    y = 18.5
    ax.plot([x0, x0 + 50], [y, y], color=fs.INK, lw=0.7)
    for i in range(26):
        px = x0 + 1 + i * 1.92
        on = {0: i % 6 == 2, 1: i in (7, 8, 9, 10), 2: True}[c]
        s = -1 if (c == 2 and i % 2) else 1
        h = 4.6 if on else 0.0
        cc = (fs.OUT if s > 0 else fs.IN) if c == 2 else col
        if on:
            ax.annotate("", (px, y + s * h), (px, y), arrowprops=dict(arrowstyle="-|>,head_width=0.11,head_length=0.2", color=cc, lw=0.9, shrinkA=0, shrinkB=0))
        ax.plot(px, y, "o", ms=2.0, color=cc if on else FLAT, zorder=3)
    r, q = ORACLES[k]["rot_a1"], ORACLES[k]["rot_cancellation"]
    for j, (lab, val, hit) in enumerate([("pooled Z", f"{r['pooled_z']:.0f}", False),
                                         ("domain I²", f"{r['i2_pct']:.1f}%", r["p_block_het"] <= .01),
                                         ("in step ÷ out", f"{q['coh_to_incoh_ratio']:.2f}" if q['coh_to_incoh_ratio'] >= .01 else "<0.01",
                                          q["coh_to_incoh_ratio"] < .25 and q["incoh_q_p"] <= .01 and q["incoh_q_z"] > 0)]):
        px = x0 + (0, 16, 33)[j]
        ax.text(px, 9.2, lab, fontsize=fs.SMALL, color="#666666", va="center")
        ax.text(px, 4.6, val, fontsize=10, va="center", fontweight="bold" if hit else "normal", color=mix(col, "black", .1) if hit else fs.INK)

# ---------------------------------------------------------------- b: domain-score cloth
letter(fig, H, 2, 46, "b", "Is the signal spread evenly along the genome?")
ax = mm_axes(fig, H, 0, 48, 90, 76, data=True)
phi = lambda z: 0.5 * (1 + math.erf(z / math.sqrt(2)))
zc = np.array(DEC["SBS17b"]["block_z_hist_centers"])
m = np.abs(zc) <= 2.5
pb = np.array([phi(z + .125) - phi(z - .125) for z in zc])


def surplus(k):
    n = DEC[k]["n_blocks"]
    return (((np.array(DEC[k]["block_z_hist_density"]) * 0.25) - pb) / np.sqrt(pb * (1 - pb) / n))[m]


orc = ["Oracle_Hotspot_10pct", "Oracle_Uniform_10pct", "Oracle_Uniform_100pct", "Oracle_Opposite_50_50"]
rows = sorted((k for k in DEC if k not in orc), key=lambda k: -DEC[k]["pooled_z"]) + orc[::-1]
assert min(DEC[k]["n_blocks"] * pb[m].min() for k in rows) >= 5
sx, sy, hs, wd = 0.36, 1.78, 0.85, 44.0
x0, y0 = 7.0, 11.0
gc = [HOT if "Hotspot" in k else mix(SLATE, "white", .1 if i % 2 else .3) if "Oracle" not in k else mix(fs.MAPFREE, "white", .25) for i, k in enumerate(rows)]
org = grill(ax, zc[m], [surplus(k) for k in rows], gc, x0, y0, wd, sx, sy, hs, base=1.5, grain=2)
for k, (ox, oy), c in zip(rows, org, gc):
    ax.text(ox + wd + 1.3, oy, NAMES[k], fontsize=5.2, va="center", color=mix(c, "black", .25) if "Oracle" in k else "#555B61")
iso_xaxis(ax, x0, y0 + hs * min(0, surplus(rows[-1]).min()), wd, zc[m], (-2, -1, 0, 1, 2), "domain score vs track average (Z)", base=1.5)
ox, oy = org[0]
height_ruler(ax, ox - 1.5, oy, hs, [0, 5], ["0", "+5 s.e."])
print("max |surplus|:", {k: round(float(np.abs(surplus(k)).max()), 1) for k in rows})

# ---------------------------------------------------------------- c: crowding tiers
letter(fig, H, 92, 46, "c", "Does rhythm depend on crowding?")
SETS = [("Oracle_Uniform_10pct", "planted,\nspread out", fs.MAPFREE), ("Oracle_Hotspot_10pct", "planted,\nclustered", HOT),
        ("SBS17b", "SBS17b", fs.IN), ("SBS7a", "SBS7a (UV)", fs.OUT), ("GSE296340_Chem_Dyad", "chemical\ndyads", SLATE)]
src = lambda k: (ORACLES.get(k) or ARMS[k])["density_tiers"]
TN = ["1", "2+", "4+", "  11+"]
MINN = 200
ax = mm_axes(fig, H, 92, 48, 86, 37, data=True)
hs2 = 13.6
low = min(0, min(ssqrt([q for q in src(k) if q["n_events"] >= MINN][-1]["p_coh_81"]).min() for k, _, _ in SETS))
for c, (k, t, col) in enumerate(SETS):
    T = [(i, q) for i, q in enumerate(src(k)) if q["n_events"] >= MINN]
    cx = 5.2 + c * 16.4
    o = grill(ax, x, [ssqrt(q["p_coh_81"]) for _, q in T], [mix(col, "white", .45 - .15 * i) for i, _ in T], cx, 8.5, 12.2, .75, 2.5, hs2, grain=6)
    ax.text(cx + 6.5, 35.5, t, fontsize=fs.SMALL, ha="center", va="center", color=mix(col, "black", .2), linespacing=1.0)
    iso_xaxis(ax, cx, 8.5 + hs2 * low, 12.2, x, (-200, 0, 200), None, fmt=lambda v: "" if v else "0")
ax.text(43, 0.9, "distance from event (−200 to +200 bp)", fontsize=fs.AX, ha="center", va="top")
height_ruler(ax, 4.0, 8.5, hs2, [0, np.sqrt(.1), 1], ["0", ".1", "1"])

# ---------------------------------------------------------------- d: amplitude ladder
letter(fig, H, 92, 91, "d", "Amplitude by neighbourhood")
ax = mm_axes(fig, H, 103, 94, 73, 23)
for c, (k, t, col) in enumerate(SETS):
    T = [(i, q) for i, q in enumerate(src(k)) if q["n_events"] >= MINN]
    px = np.array([c * 5 + i for i, _ in T])
    a = np.array([q["rot_amp_f0"] for _, q in T])
    e = 1.96 * a / np.array([q["rot_snr_z"] for _, q in T])
    ax.plot(px, a, color=col, lw=1.0, zorder=2)
    ax.errorbar(px, a, e, fmt="o", ms=4, color=col, mec="white", mew=.5, elinewidth=.9, zorder=3)
ax.set_xticks([c * 5 + i for c in range(5) for i in range(4)], [TN[i] if i < 3 or c == 3 else "" for c in range(5) for i in range(4)], fontsize=4.9)
ax.tick_params(axis="x", length=1.5)
for c in range(1, 5):
    ax.axvline(c * 5 - 1, color=fs.GRID, lw=.6)
ax.set_xlim(-.7, 23.7), ax.set_ylim(0, 1.5)
ax.set_ylabel("rhythm amplitude"), ax.set_xlabel("events within 500 bp (1, 2–3, 4–10, 11 or more)")

# ---------------------------------------------------------------- e: where does the variation live
letter(fig, H, 2, 130, "e", "Uneven across the genome, or across donors?")
ax = mm_axes(fig, H, 26, 134, 64, 24)
rng = np.random.default_rng(3)
for k in ARMS:
    v = DEC[k]["i2_pct"]
    ax.plot(v, 1 + (0 if k == "SBS17b" else rng.uniform(-.24, .24)), "o", ms=3.6, mfc=FLAT if k != "SBS17b" else fs.IN, mec="white", mew=.4, zorder=4 if k == "SBS17b" else 3)
h = DEC["Oracle_Hotspot_10pct"]["i2_pct"]
ax.plot(h, 1, "D", ms=4.6, mfc="white", mec=HOT, mew=1.1, zorder=4)
ax.text(h + 1.6, 1, "planted clusters", fontsize=fs.SMALL, va="center", color=HOT)
for k, col, dy in (("SBS17b", fs.IN, 0), ("SBS7a", fs.OUT, 0), ("SBS5", "#8A8F94", 0)):
    d = FULL["B_core_arms_decomp"][k]["donor_summary"]
    ax.plot(d["i2_pct"], 0, "o", ms=6, color=col, mec="white", mew=.5, zorder=4)
    ax.text(d["i2_pct"], -.36, k, fontsize=fs.SMALL, ha="center", va="center", color=mix(col, "black", .15))
    print(k, "donor", d)
g17, d17 = DEC["SBS17b"]["i2_pct"], FULL["B_core_arms_decomp"]["SBS17b"]["donor_summary"]["i2_pct"]
ax.plot([g17, d17], [1, 0], color=fs.IN, lw=.8, ls=(0, (3, 2)), zorder=2)
ax.set_yticks([1, 0], ["100 kb domains\n(30 tracks)", "tumour donors\n(3 signatures)"], fontsize=fs.SMALL)
ax.set_ylim(-.65, 1.5), ax.set_xlim(-1.5, 72)
ax.set_xlabel("I², variation beyond chance (%)")

# ---------------------------------------------------------------- f: calibration
letter(fig, H, 98, 130, "f", "Do the checks stay quiet on noise?")
ax = mm_axes(fig, H, 133, 133, 43, 25)
F = [("fpr_rot_block_het", "uneven domains"), ("fpr_rot_lorenz_top10", "top-domain share"), ("fpr_rot_spatial_fwer", "spatial cluster"),
     ("fpr_axial_2phi", "two-phase mixture"), ("fpr_incoh_q", "out-of-step rhythm"), ("fpr_incoh_spatial_fwer", "out-of-step, cluster"),
     ("fpr_incoh_lorenz_top10", "out-of-step, top share"), ("fpr_incoh_block_het", "out-of-step, domains")]
n, z = NULL["n_reps"], 1.96
for i, (k, t) in enumerate(F):
    p = NULL[k]
    mid, half = (p + z * z / 2 / n) / (1 + z * z / n), z * math.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    hi = i >= 6
    ax.plot([100 * (mid - half), 100 * (mid + half)], [-i] * 2, color="#9AA0A6", lw=.9)
    ax.plot(100 * p, -i, "o", ms=4.4, mfc="white" if hi else SLATE, mec=SLATE, mew=.9)
ax.axvline(5, color=fs.INK, lw=.7, ls=(0, (3, 2)), zorder=0)
ax.set_yticks([-i for i in range(len(F))], [t for _, t in F], fontsize=fs.SMALL)
ax.set_xticks([0, 5, 10, 20]), ax.set_xlim(0, 28), ax.set_ylim(-7.6, .6), ax.set_xlabel("false-alarm rate (%)")

fs.legend_block(fig, TITLE, BODY, (lh + 1) * MM)
finish(fig, "demo2_decomposition")
