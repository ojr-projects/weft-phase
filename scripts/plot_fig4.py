"""Figure 4 — Opposite-phase cancer mutagenesis, per-donor plasma cell-free DNA replication, and map-free
germline periodicity.

Deterministic; reads only committed artefacts:
  results/audit3_vault_track1.json, results/audit3_vault_track4.json, results/audit3_vault_summary.json
  results/sandbox_v06_kmer_mask_robustness.json   (development set)
  results/sandbox_v05c_germline_1kgp.json         (development set)
Writes figures/fig4_cancer_cfdna_germline.{png,pdf}.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle_phase as S

S.setup()

vt1 = S.load("audit3_vault_track1.json")
vt4 = S.load("audit3_vault_track4.json")
a3s = S.load("audit3_vault_summary.json")
v06 = S.load("sandbox_v06_kmer_mask_robustness.json")
v5c = S.load("sandbox_v05c_germline_1kgp.json")

A2 = "A2_HeLa_chem_shiftm1"
CANCER = [("SBS7a", "SBS7a (UV)"), ("SBS7d", "SBS7d (UV)"), ("SBS7c", "SBS7c (UV), secondary"),
          ("SBS1", "SBS1 (5mC deamination)"), ("SBS17a", "SBS17a (proposed oxidative)"),
          ("SBS17b", "SBS17b (proposed 5-FU/ROS)")]
summ = {r["arm"]: r for r in a3s["physical_a2_arms"]}
for k, _ in CANCER:
    assert summ[k]["PASS_ALL_5"], k
DONORS = [("cfDNA_Short_100_150_5pEnd", "IH02"), ("cfDNA_IH01_Short_100_150_5pEnd", "IH01"),
          ("cfDNA_BH01_Short_100_150_5pEnd", "BH01")]
don = [(vt4["arms"][k]["A2_chem_overlay"], lbl, k) for k, lbl in DONORS]
amps = [d["approx_rel_rate_amp_f0"] for d, _, _ in don]
phis = [d["phi_rate_deg"] for d, _, _ in don]
phase_spread = max(phis) - min(phis)
amp_fold = max(amps) / min(amps)
assert all(d["p_FWER_shift_1000"] <= 0.0011 for d, _, _ in don)

germ = a3s["separate_germline_a1_only_arm"]
g_arm = vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]
g_r12 = g_arm["A1_mapfree_mouseMC"]["rank12"]
g_ww = g_arm["A1_mapfree_mouseMC"]["WW-SS"]
assert abs(g_r12["snr_z_f0"] - germ["vault_a1_z"]) < 1e-3
g_ci = g_r12["phi_pred_boot95_ci_deg"]
g_arc = S.arc_width(g_ci[0], g_ci[1])
g_hela = germ["vault_a2_HeLa_descriptive"]
g_a2 = g_arm["A2_chem_overlay"]
pw = S.load("sandbox_v07_null_and_power_audit.json")["A2_injected_10p3bp_power_curves"]["amp=0.02"]["N=50000"][
    "power_joint_all4"]

# k-mer / mask robustness matrix (development set)
ARMS6 = list(v06["arms"])
assert len(ARMS6) == 10 and sum(v06["arms"][a]["is_flat_control"] for a in ARMS6) == 2
sbs3_k7 = v06["arms"]["SBS3"]["A2_kmer_conditioning"]["k7mer"]
assert sbs3_k7["R_nb"] < 2.0 and sbs3_k7["p_FWER_shift_200"] < 0.05

# germline 16-cell development grid
G_ARMS = [("Rare_AC2_5_nonCpG", "rare, non-CpG"), ("Rare_AC2_5_CpG", "rare, CpG"),
          ("Common_AF5pct_nonCpG", "common, non-CpG"), ("Common_AF5pct_CpG", "common, CpG")]
G_COLS = [("A1_M5", "WW-SS", "WW/SS\nM5"), ("A1_M10", "WW-SS", "WW/SS\nM10"), ("A1_M5", "rank12", "rank-12\nM5"),
          ("A1_M10", "rank12", "rank-12\nM10")]
assert v5c["n_a1_cells_tested"] == 16 == len(G_ARMS) * len(G_COLS)
BONF = 0.05 / 16

_foc = [a for a in ARMS6 if not v06["arms"][a]["is_flat_control"]]
_ar = [v06["arms"][a]["A2_kmer_conditioning"]["k7mer"]["approx_rel_amp_f0"] /
       v06["arms"][a]["A2_kmer_conditioning"]["k3mer"]["approx_rel_amp_f0"] for a in _foc]
assert len(_foc) == 8
LEG_TITLE = ("Fig. 4 | Opposite rotational phases in cancer mutagenesis, consistent per-donor phasing of plasma "
             "DNA fragment ends, and map-free replication of germline periodicity.")
LEG = [
    "a) Each row is a mutational signature on the test set. The relative mutation rate at the 147 positions "
    "around human nucleosome dyads (slow dyad-centred trend removed with a 21-bp running mean) is averaged by "
    "position within the 10.3-bp helical turn and shown over two turns; each row is scaled to its own maximum "
    "(dark = more mutations; display transform only, the statistics use the unfolded spectrum). The top row is the "
    "dyad map's own WW/SS dinucleotide pattern. UV (SBS7a/c/d) and 5-methylcytosine deamination (SBS1) mutations "
    "concentrate where the minor groove faces out; SBS17a/b concentrate half a turn away, where it faces in. Right: "
    "test-set phase and amplitude. "
    "Causes in brackets follow the COSMIC catalogue; for SBS17a/b they are proposed only (oxidative damage by reactive oxygen species, ROS; 5-fluorouracil chemotherapy, 5-FU, for SBS17b) and unknown in most tumours.",
    "b) Robustness on the development set. Each circle is one analysis: physical overlay with the expected rate "
    "conditioned on 3-, 5- or 7-mer sequence context (left block), and the map-free estimator at three exclusion "
    "masks with the rank-12 or single-channel WW/SS template (right blocks). Circle area grows with narrowband "
    "selectivity R; filled = R ≥ 2 and P ≤ 0.05 (coloured by phase), open = not. Right columns: largest phase "
    "change across 3/5/7-mer conditioning, then the 10.3-bp amplitude at 7-mers divided by that at 3-mers "
    f"(physical overlay; {min(_ar):.2f}–{max(_ar):.2f}× for the eight periodic signatures; per-k values in "
    "Supplementary Table S2). The two flat controls stay open throughout; homologous recombination "
    f"deficiency (SBS3) reaches P = {sbs3_k7['p_FWER_shift_200']:.3f} at 7-mers but fails selectivity "
    f"(R = {sbs3_k7['R_nb']:.2f}). SBS1 shows where rank-12 matters: WW/SS misses at M = 5 and 10 bp, rank-12 does "
    "not.",
    "c) Short (100–150 bp) plasma cell-free DNA fragment ends from three healthy donors, test set, each a "
    f"separate replication. Phases agree within {phase_spread:.1f}° (minor groove out) while amplitudes differ "
    f"{amp_fold:.1f}-fold ({', '.join(f'{lbl} {a:.3f}' for (_, lbl, _), a in zip(don, amps))}); all P ≤ 0.001 "
    "(1,000 draws). Fig. 5 extends this, map-free, to 294 plasma libraries. Inset: the three "
    "donors as phasors (angle = phase, length = amplitude).",
    "d) Rare (allele count 2–5) non-CpG germline variants from the 1000 Genomes Project, test chromosomes "
    f"({germ['vault_a1_n']:,} variant–control pairs). Without any nucleosome map this replicates the minor-groove-in germline "
    "periodicity reported by Pich et al. (2018). The rank-12 spectrum (purple) peaks inside the 10.0–10.6 bp band (shaded) above the flanking periods "
    "(gaps = periods not evaluated), at "
    f"{g_r12['P_star_bp']:.2f} bp with phase {S.sg(g_r12['phi_pred_rate_deg'])} (95% interval {S.sg(g_ci[0])} to "
    f"{S.sg(g_ci[1])}, arc width {g_arc:.1f}°, containing 180°). Rank-12: z = {g_r12['snr_z_f0']:.2f}, "
    f"R = {g_r12['R_nb']:.2f}, P ≤ 0.001 (1,000 draws); the single-channel WW/SS template on the same variants is "
    f"borderline and fails (R = {g_ww['R_nb']:.2f}, P = {g_ww['p_FWER_mb_flip_1000']:.3f}); z fell from "
    f"{germ['dev_a1_z']:.2f} on the development set to {germ['vault_a1_z']:.2f}. Overlaying the same variants on "
    f"somatic HeLa dyads is not significant (P = {g_hela['p_FWER']:.3f}) but underpowered: amplitude "
    f"{100 * g_a2['approx_rel_rate_amp_f0']:.1f}% (95% interval {100 * g_a2['approx_rel_rate_amp_boot95_ci'][0]:.1f}–"
    f"{100 * g_a2['approx_rel_rate_amp_boot95_ci'][1]:.1f}%), against about {100 * pw:.0f}% power for a 2% signal at "
    "50,000 events (Extended Data Fig. 1a).",
    "e) The 16 germline analyses run on the development set (z score of the 10.3-bp signal). Outlined cells pass "
    f"both P ≤ 0.05/16 (Bonferroni) and R ≥ 2; only the rare non-CpG class does, and only with rank-12.",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 4.85
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


def hp(y, w=21):
    y = np.asarray(y, float)
    pad = np.pad(y, w // 2, mode="edge")
    return y - np.convolve(pad, np.ones(w) / w, mode="valid")


# ------------------------------------------------------------------ (a) folded heatmap
L(0.05, 0.17, "a", "Cancer signatures in opposite phase, test set")
ax = ax_at(1.30, 0.42, 2.15, 1.55)
NB = 12
rows = [("WW/SS dyad reference", S.T146, np.array(vt1["ww_dyad_curve"]), S.INK, None)]
for k, lbl in CANCER:
    rows.append((lbl, S.T147, np.array(vt1["plot_curves"][k]), S.OUT if summ[k]["expected_sign"] == "OUT" else S.IN, k))


def fold(t, y):
    u = np.mod(t / 10.3 + 0.5 / NB, 1.0)  # bin 0 centred on the minor-groove-out positions (multiples of 10.3 bp)
    idx = np.floor(u * NB).astype(int)
    yy = hp(y)
    prof = np.array([yy[idx == b].mean() for b in range(NB)])
    assert all((idx == b).sum() >= 8 for b in range(NB))
    return prof


M = np.vstack([fold(r[1], r[2]) for r in rows])
M = M / np.max(np.abs(M), axis=1, keepdims=True)
M2 = np.hstack([M, M, M[:, :1]])
ax.imshow(M2, aspect="auto", cmap="Greys", vmin=-1, vmax=1, extent=(-0.5 / NB, 2 + 0.5 / NB, len(rows) - 0.5, -0.5),
          interpolation="nearest")
for i in range(1, len(rows)):
    ax.axhline(i - 0.5, color="white", lw=0.8)
ax.axhline(0.5, color="white", lw=2.5)
for xc, col in ((0, S.OUT), (0.5, S.IN), (1, S.OUT), (1.5, S.IN), (2, S.OUT)):
    ax.plot([xc, xc], [-0.62, -0.95], color=col, lw=1.6, clip_on=False, solid_capstyle="butt")
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows], fontsize=S.SMALL - 0.4)
for tl, r in zip(ax.get_yticklabels(), rows):
    tl.set_color(r[3])
ax.tick_params(axis="y", length=0)
ax.set_xticks([0, 0.5, 1, 1.5, 2])
ax.set_xticklabels(["out", "in", "out", "in", "out"])
for tl, c in zip(ax.get_xticklabels(), (S.OUT, S.IN, S.OUT, S.IN, S.OUT)):
    tl.set_color(c)
ax.set_xlabel("position within the 10.3-bp helical turn (two turns shown)")
for sp in ("left", "bottom"):
    ax.spines[sp].set_visible(False)
for i, r in enumerate(rows):
    if r[4]:
        s_ = summ[r[4]]
        fig.text(3.52 / S.FIG_W, 1 - (0.42 + 1.55 * (i + 0.5) / len(rows)) / H,
                 f"{S.sg(s_['vault_phi_deg'])}  {s_['vault_amp_f0']:.3f}", fontsize=S.SMALL - 0.6, va="center",
                 color=r[3])
fig.text(3.52 / S.FIG_W, 1 - 0.36 / H, "phase  amp.", fontsize=S.SMALL - 1.0, color="#555555")

# ------------------------------------------------------------------ (b) robustness dot matrix
L(4.32, 0.17, "b", "Robustness to sequence context and masking")
ax = ax_at(4.95, 0.50, 1.95, 1.72)
cols = [("k3mer", "3"), ("k5mer", "5"), ("k7mer", "7"), ("r12M5", "5"), ("r12M10", "10"), ("r12M15", "15"),
        ("wwM5", "5"), ("wwM10", "10"), ("wwM15", "15")]
xpos = [0, 1, 2, 3.6, 4.6, 5.6, 7.2, 8.2, 9.2]
order6 = [a for a in ARMS6 if not v06["arms"][a]["is_flat_control"]] + \
    [a for a in ARMS6 if v06["arms"][a]["is_flat_control"]]
NICE6 = {"SBS4_LungNonPCAWG": "SBS4 (lung)", "MMRd_pool": "MMR-deficient", "SBS3": "SBS3 (HR-deficient)"}
for i, arm in enumerate(order6):
    a = v06["arms"][arm]
    km = a["A2_kmer_conditioning"]
    cells = [(km[k]["R_nb"], km[k]["p_FWER_shift_200"], km[k]["phi_rate_deg"]) for k in ("k3mer", "k5mer", "k7mer")]
    for ch in ("rank12", "WW-SS"):
        for Mk in ("M5", "M10", "M15"):
            c = a["A1_mask_sensitivity"][Mk][ch]
            cells.append((c["R_nb"], c["p_FWER_donor_flip_1000"], c["phi_pred_rate_deg"]))
    for x, (R, p, ph) in zip(xpos, cells):
        sz = 3 + 22 * math.log10(1 + R)
        if R >= 2 and p <= 0.05:
            ax.scatter([x], [i], s=sz, c=S.phase_color(ph), edgecolors="none")
        else:
            ax.scatter([x], [i], s=sz, facecolors="none", edgecolors="#9E9E9E", linewidths=0.6)
    dk = [km[k]["phi_rate_deg"] for k in ("k3mer", "k5mer", "k7mer")]
    spread = max(abs(S.wrap_deg(u - v)) for u in dk for v in dk)
    ax.text(10.1, i, f"{spread:.1f}°", fontsize=S.SMALL - 1.2, va="center", color="#555555")
    ar = km["k7mer"]["approx_rel_amp_f0"] / km["k3mer"]["approx_rel_amp_f0"]
    ax.text(11.5, i, f"{ar:.2f}×", fontsize=S.SMALL - 1.2, va="center", color="#555555")
    lab = NICE6.get(arm, arm)
    ax.text(-0.8, i, lab, fontsize=S.SMALL - 0.8, ha="right", va="center",
            color="#777777" if a["is_flat_control"] else S.INK)
ax.axhline(len(order6) - 2.5, color=S.GRID, lw=0.6)
ax.set_xticks(xpos)
ax.set_xticklabels([c[1] for c in cols], fontsize=S.SMALL - 0.8)
ax.xaxis.tick_top()
ax.tick_params(axis="x", length=0, pad=1)
ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_xlim(-0.6, 12.4)
ax.set_ylim(len(order6) - 0.4, -2.3)
for xc, lbl in ((1, "k-mer\n(physical)"), (4.6, "rank-12, M\n(map-free)"), (8.2, "WW/SS, M\n(map-free)")):
    ax.text(xc, -1.55, lbl, ha="center", va="bottom", fontsize=S.SMALL - 1.2, color="#444444", linespacing=1.0)
ax.text(10.1, -0.95, "Δφ", fontsize=S.SMALL - 1.2, color="#555555", va="bottom")
ax.text(11.5, -0.95, "amp.\n7/3", fontsize=S.SMALL - 1.2, color="#555555", va="bottom", linespacing=1.0)


# ------------------------------------------------------------------ (c) cfDNA donors
L(0.05, 2.62, "c", "Healthy plasma DNA, three donors")
ax = ax_at(0.45, 2.80, 2.05, 1.50)
for kk in range(-7, 8):
    ax.plot([10.3 * kk] * 2, [0.70, 0.715], color=S.OUT, lw=0.6, solid_capstyle="butt")
ax.axhline(1.0, color="#BBBBBB", lw=0.5)
lws = {"IH02": 1.2, "IH01": 0.9, "BH01": 0.9}
shades = {"IH02": S.OUT, "IH01": "#E8894D", "BH01": "#A24400"}
for d, lbl, k in don:
    ax.plot(S.T147, vt4["plot_curves"][k], color=shades[lbl], lw=lws[lbl],
            label=f"{lbl}: amp {d['approx_rel_rate_amp_f0']:.3f}, {S.sg(d['phi_rate_deg'])}")
ax.set_xlim(-73, 73)
ax.set_ylim(0.70, 1.95)
ax.set_xlabel("distance from nucleosome dyad (bp)")
ax.set_ylabel("relative fragment-end rate")
ax.legend(loc="upper left", fontsize=S.SMALL - 1.0, handlelength=1.3, labelspacing=0.2, borderaxespad=0.1)
axi = fig.add_axes([1.95 / S.FIG_W, (H - 2.86 - 0.48) / H, 0.48 / S.FIG_W, 0.48 / H], projection="polar")
axi.set_theta_zero_location("N")
axi.set_theta_direction(-1)
axi.set_ylim(0, 0.15)
axi.set_yticks([])
axi.set_xticks([])
axi.grid(False)
axi.spines["polar"].set_color("#CCCCCC")
for (d, lbl, _), a, p in zip(don, amps, phis):
    axi.annotate("", xy=(math.radians(p), a), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=shades[lbl], lw=1.0, mutation_scale=4, shrinkA=0, shrinkB=0))
axi.text(0, 0.172, "0°", fontsize=S.SMALL - 1.4, ha="center", va="bottom")

# ------------------------------------------------------------------ (d) germline spectrum
L(2.70, 2.62, "d", "Germline variants, map-free, test set")
ax = ax_at(3.10, 2.80, 1.75, 1.50)
freqs = np.array(g_r12["all_freqs_bp_inv"])
spec = np.array(g_r12["s1_spectrum_all_freqs"])
ax.axvspan(*S.ON_BAND, color=S.MAPFREE_L, alpha=0.5, lw=0)
S.broken_spectrum(ax, freqs, spec, color=S.MAPFREE, lw=1.3)
ax.set_xlim(7.3, 13.7)
ax.set_ylim(0, float(np.max(spec)) * 1.55)
ax.set_xlabel("period (bp)")
ax.set_ylabel("rank-12 spectral power")
ax.text(10.3, float(np.max(spec)) * 1.50, f"z = {g_r12['snr_z_f0']:.2f}\nR = {g_r12['R_nb']:.2f}\n"
        f"{S.sg(g_r12['phi_pred_rate_deg'])}", ha="center", va="top", fontsize=S.SMALL - 0.8, color=S.MAPFREE)
ax.text(13.6, float(np.max(spec)) * 1.50, "WW/SS template:\n"
        f"R = {g_ww['R_nb']:.2f}, P = {g_ww['p_FWER_mb_flip_1000']:.3f}\n"
        "HeLa dyad overlay:\n"
        f"R = {g_hela['R_nb']:.2f}, P = {g_hela['p_FWER']:.3f}\n"
        f"z: {germ['dev_a1_z']:.2f} (dev.) → {germ['vault_a1_z']:.2f}", ha="right", va="top",
        fontsize=S.SMALL - 1.4, color="#555555")
axp = fig.add_axes([3.18 / S.FIG_W, (H - 2.85 - 0.42) / H, 0.42 / S.FIG_W, 0.42 / H], projection="polar")
axp.set_theta_zero_location("N")
axp.set_theta_direction(-1)
axp.set_yticks([])
axp.set_xticks([])
axp.set_ylim(0, 1)
axp.spines["polar"].set_color("#CCCCCC")
lo = math.radians(g_ci[0])
th = np.linspace(lo, lo + math.radians(g_arc), 60)
axp.fill_between(th, 0, 1, color=S.MAPFREE_L, lw=0)
axp.annotate("", xy=(math.radians(g_r12["phi_pred_rate_deg"]), 0.95), xytext=(0, 0),
             arrowprops=dict(arrowstyle="-|>", color=S.MAPFREE, lw=1.0, mutation_scale=4, shrinkA=0, shrinkB=0))
axp.plot([math.pi, math.pi], [0, 1], color=S.IN, lw=0.6, ls=(0, (2, 1)))
axp.text(0, 1.15, "0°", fontsize=S.SMALL - 1.6, ha="center", va="bottom")

# ------------------------------------------------------------------ (e) germline 16-cell grid
L(5.15, 2.62, "e", "16 germline analyses (dev.)")
ax = ax_at(5.95, 2.95, 1.0, 1.15)
Z = np.zeros((len(G_ARMS), len(G_COLS)))
for i, (ga, _) in enumerate(G_ARMS):
    for j, (Mk, ch, _) in enumerate(G_COLS):
        c = v5c["arms"][ga][Mk][ch]
        Z[i, j] = c["snr_z_f0"]
        ok = c["passes_joint_A1_gate"] and c["p_FWER_mb_flip_1000"] <= BONF
        if ok:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=S.INK, lw=1.4, zorder=3))
        ax.text(j, i, f"{c['snr_z_f0']:.1f}", ha="center", va="center", fontsize=S.SMALL - 1.4,
                color="white" if c["snr_z_f0"] > 3.2 else S.INK, zorder=4)
ax.imshow(Z, cmap="Purples", vmin=0, vmax=5.5, aspect="auto")
ax.set_xticks(range(len(G_COLS)))
ax.set_xticklabels([c[2] for c in G_COLS], fontsize=S.SMALL - 1.6)
ax.xaxis.tick_top()
ax.set_yticks(range(len(G_ARMS)))
ax.set_yticklabels([g[1] for g in G_ARMS], fontsize=S.SMALL - 1.2)
ax.tick_params(length=0, pad=1)
for sp in ax.spines.values():
    sp.set_visible(False)
n_pass = int(sum(v5c["arms"][ga][Mk][ch]["passes_joint_A1_gate"] and
                 v5c["arms"][ga][Mk][ch]["p_FWER_mb_flip_1000"] <= BONF for ga, _ in G_ARMS for Mk, ch, _ in G_COLS))
ax.set_xlabel(f"{n_pass} of 16 pass (outlined)", fontsize=S.SMALL - 0.8)

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig4_cancer_cfdna_germline")
