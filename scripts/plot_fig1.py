"""Figure 1 — Why single windows fail, how the map-free rank-12 estimator works, and calibration.

Deterministic; reads only committed artefacts:
  results/sandbox_v02_single_window_theory.json
  results/cp1_g1b_claimB.json
  results/sandbox_v01_mc_null_calibration.json
  results/sandbox_v07_null_and_power_audit.json
  results/sandbox_v06_kmer_mask_robustness.json
  results/audit3_vault_track2.json, results/audit3_vault_track4.json
  results/audit3_vault_dyads_qc.json, results/cp1_g10_positive_control.json
  weft_phase/data/mouse_esc_templates_v1.json
Writes figures/fig1_mechanism.{png,pdf}.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from scipy.stats import norm

import figstyle_phase as S

S.setup()

v02 = S.load("sandbox_v02_single_window_theory.json")
cp1 = S.load("cp1_g1b_claimB.json")
mc = S.load("sandbox_v01_mc_null_calibration.json")
v07 = S.load("sandbox_v07_null_and_power_audit.json")
v06 = S.load("sandbox_v06_kmer_mask_robustness.json")
vt2 = S.load("audit3_vault_track2.json")
vt4 = S.load("audit3_vault_track4.json")
dqc = S.load("audit3_vault_dyads_qc.json")
tpl = S.load("weft_phase/data/mouse_esc_templates_v1.json")

DS = [("mouse_GSE82127_chemical", "Mouse, chemical map", "o"),
      ("mouse_GSE82127_mnase_same_cell", "Mouse, MNase map", "s"),
      ("yeast_GSE36063_chemical", "Yeast, chemical map", "^")]

# ---------------------------------------------------------------- data checks
for k, _, _ in DS:
    th = v02[k]["theoretical_ceilings_M0"]
    lam = th["lambda_12"]
    assert abs((1 - 0.5 * math.exp(-lam / 4)) - th["bayes_AUROC_rot_rank12"]) < 2e-4, k
    assert abs(norm.cdf(math.sqrt(lam / 2)) - th["bayes_AUROC_known_rank12"]) < 2e-4, k
auc_mn = cp1["mouse_GSE82127_mnase_same_cell"]["part_ii_iii_5fold_cv"]["AUROC"]
assert auc_mn["M_scross"] < auc_mn["M_acf"]  # the negative result

DIN = [a + b for a in "ACGT" for b in "ACGT"]
WW = {"AA", "AT", "TA", "TT"}
SS = {"CC", "CG", "GC", "GG"}
t5 = tpl["templates"]["M5"]
w12 = np.array(t5["w12_real"]) + 1j * np.array(t5["w12_imag"])
wws = np.array(t5["w_ww_real"]) + 1j * np.array(t5["w_ww_imag"])
nz = {DIN[i] for i in range(16) if abs(wws[i]) > 1e-9}
assert nz == WW | SS, nz

gains = [(0, v02["mouse_GSE82127_chemical"]["theoretical_ceilings_M0"]["fisher_gain_12_vs_ww"])]
for key in sorted(tpl["templates"], key=lambda s: int(s[1:])):
    gains.append((int(key[1:]), tpl["templates"][key]["fisher_gain_12_vs_ww"]))
g_lo, g_hi = min(g for _, g in gains), max(g for _, g in gains)

# head-to-head on the held-out test set: rank-12 vs single-channel WW/SS on identical events, all 14 confirmed arms
vt1 = S.load("audit3_vault_track1.json")
a3s = S.load("audit3_vault_summary.json")
H2H = [  # (label, map-free block)
    ("SBS7a", vt1["arms"]["SBS7a"]["A1_off_dyad_mouseMC"]),
    ("SBS7c", vt1["arms"]["SBS7c"]["A1_off_dyad_mouseMC"]),
    ("SBS7d", vt1["arms"]["SBS7d"]["A1_off_dyad_mouseMC"]),
    ("SBS1", vt1["arms"]["SBS1"]["A1_off_dyad_mouseMC"]),
    ("UV CPD, A375", vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A1_mapfree_mouseMC"]),
    ("UV CPD, GM12878", vt4["arms"]["UV_CPD_GM12878_GSE98025"]["A1_mapfree_mouseMC"]),
    ("plasma DNA, IH02", vt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A1_mapfree_mouseMC"]),
    ("plasma DNA, IH01", vt4["arms"]["cfDNA_IH01_Short_100_150_5pEnd"]["A1_mapfree_mouseMC"]),
    ("plasma DNA, BH01", vt4["arms"]["cfDNA_BH01_Short_100_150_5pEnd"]["A1_mapfree_mouseMC"]),
    ("SBS17a", vt1["arms"]["SBS17a"]["A1_off_dyad_mouseMC"]),
    ("SBS17b", vt1["arms"]["SBS17b"]["A1_off_dyad_mouseMC"]),
    ("PFV, cells", vt2["arms"]["PFV_Cellular_WT_hg38"]["A1_mapfree_mouseMC"]["M12"]),
    ("MLV, K562", vt2["arms"]["MLV_K562_WT"]["A1_mapfree_mouseMC"]["M12"]),
    ("germline, rare non-CpG†", vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]),
]
assert len(H2H) == len(a3s["physical_a2_arms"]) + len(a3s["ojr_extension_cfdna_donors"]) + 1 == 14
assert all(r["vault_a1_passes_joint_gate"] for r in a3s["physical_a2_arms"] + a3s["ojr_extension_cfdna_donors"])
n_se = sum(b_["rank12"]["phi_pred_se_deg"] < b_["WW-SS"]["phi_pred_se_deg"] for _, b_ in H2H)
n_z = sum(b_["rank12"]["snr_z_f0"] > b_["WW-SS"]["snr_z_f0"] for _, b_ in H2H)
assert (n_se, n_z) == (14, 13)
_ng = [b_ for lbl, b_ in H2H if not lbl.startswith("germline")]
n_ng = len(_ng)
ng_r12, ng_ww = (sum(b_[c]["passes_joint_A1_gate"] for b_ in _ng) for c in ("rank12", "WW-SS"))
assert (n_ng, ng_r12, ng_ww) == (13, 13, 8)
n_r12 = sum(b_["rank12"]["passes_joint_A1_gate"] for _, b_ in H2H)
n_ww = sum(b_["WW-SS"]["passes_joint_A1_gate"] for _, b_ in H2H)
ww_miss = [lbl for lbl, b_ in H2H if not b_["WW-SS"]["passes_joint_A1_gate"]]
assert (n_r12, n_ww) == (14, 8), (n_r12, n_ww)

nulls_a1 = v07["A1_real_genome_pseudo_event_null_200disjoint"]
nulls_a2 = v07["A2_real_genome_pseudo_event_null_200disjoint"]
NULL_LABEL = {
    "Track1_donor_offdyad_masked_ctrl_M5_rank12": "Map-free, rank-12, off-dyad events",
    "Track1_donor_offdyad_masked_ctrl_M5_WWSS": "Map-free, WW/SS, off-dyad events",
    "Track1_donor_allDEV_masked_ctrl_M5_rank12": "Map-free, rank-12, all events",
    "Track1_donor_offdyad_LEGACY_unmasked_ctrl_M5_rank12": "Map-free, rank-12, unmasked controls",
    "Generic_macroblock_M5_rank12": "Map-free, block-flip null, M = 5 bp",
    "Generic_macroblock_M6_rank12": "Map-free, block-flip null, M = 6 bp",
    "Generic_macroblock_M12_rank12": "Map-free, block-flip null, M = 12 bp",
}
assert set(nulls_a1) == set(NULL_LABEL), set(nulls_a1) ^ set(NULL_LABEL)
n_rep = {v["n_disjoint_replicates"] for v in nulls_a1.values()} | {nulls_a2["n_disjoint_replicates"]}
assert n_rep == {200}
n_per = sorted({v["mean_n_per_replicate"] for v in nulls_a1.values()})
oracle_max = max(max(v["max_phase_err_boxcar_deg"], v["max_phase_err_dpss_deg"])
                 for v in mc["synthetic_phase_and_mask_oracle"].values())
oracle_masks = sorted(int(k.split("=")[1]) for k in mc["synthetic_phase_and_mask_oracle"])
assert oracle_max < 0.01  # "to numerical precision"
sym = dqc["ww_ss_symmetry_phi_deg"]
g10 = S.load("cp1_g10_positive_control.json")
PAL = [(g10[k]["channels"]["WW-SS"]["phi_dyad_f0_deg"], g10[k]["N_matched_pairs"])
       for k in ("mandatory_mouse_GSE82127_chemical", "descriptive_yeast_GSE36063_chemical")]
assert [n for _, n in PAL] == [837983, 3644] and all(abs(abs(p) - 180) < 1 for p, _ in PAL)

# ---------------------------------------------------------------- legend text
LEG_TITLE = ("Fig. 1 | Single genomic windows cannot read nucleosome rotation; pooled events projected onto a "
             "frozen 16-dinucleotide template can, and the test is calibrated.")
LEG = [
    "DNA on a nucleosome turns its minor groove away from (out) and towards (in) the "
    "histone core every ~10.3 bp. An event type's rotational phase says where it concentrates: 0° = where the minor "
    "groove faces out, 180° = where it faces in. Colours used in every figure: vermilion = out, blue = in, purple = "
    "the map-free estimator (a 16-dinucleotide rank-12 template learned once from mouse embryonic stem cell "
    "chemical maps), lilac = the conventional single-channel WW/SS (A/T versus G/C) template, grey = comparators.",
    "a) Events (mutations, integration sites, lesions, fragment ends) are pooled; the dinucleotide content of "
    "±73 bp around each is turned into a ~10.3-bp spectrum and projected onto the frozen template, giving a phase and "
    "an amplitude with no nucleosome map of the studied cells.",
    "b) Equal-covariance mean-shift bound on the accuracy (AUROC; 0.5 = chance) of "
    "telling one nucleosome window from background, against per-window signal strength λ. With phase known the "
    "upper curve applies; for a new locus phase is unknown, the signal must be squared and the bound falls to "
    "1 − ½·exp(−λ/4) (lower curve). Filled symbols: theory for three maps; open symbols: measured (five-fold "
    "cross-validation), which can exceed the bound where non-rotational composition differs.",
    "c) On the mouse MNase map, statistics that ignore periodicity (grey) beat every periodic "
    "statistic, so lag-autocorrelation's apparent gain (lilac) is mostly non-periodic drift. Our "
    f"single-window cross-spectral test lost to it ({S.num(auc_mn['M_scross'], 3)} versus "
    f"{S.num(auc_mn['M_acf'], 3)}) and was set aside.",
    "d) Eigenvalues of the 16 × 16 dinucleotide covariance collapse after the 12th: base-count conservation (the "
    "base ending one dinucleotide starts the next) fixes four combinations.",
    "e) The template's inner mechanism: each "
    "arrow is one dinucleotide's complex weight (length = weight, angle = phase of its 10.3-bp oscillation). WW/SS "
    "uses eight dinucleotides with two opposite signs; rank-12 weights all 16 with their own phases.",
    "f) This "
    f"multiplies rotational Fisher information {S.num(g_lo)}–{S.num(g_hi)}× for this mouse chemical-map template across the exclusion masks M used here (smaller on MNase and yeast maps; Table 1).",
    f"g) Held-out head-to-head: the {n_ng} confirmed physical-overlay arms and the germline arm, scored by WW/SS "
    "(lilac) and rank-12 (purple) on the same events and mask. Filled = passes the map-free criterion (P ≤ 0.05 and "
    f"R ≥ 2); open = fails; red labels = missed by WW/SS. Rank-12 passes {ng_r12} of {n_ng} and WW/SS {ng_ww} of {n_ng}; "
    "germline (†) is not counted, because it was chosen after rank-12 passed and WW/SS failed on the development set. "
    f"Across all {len(H2H)}, rank-12 gives a tighter phase standard error in {n_se} and a higher z in {n_z}.",
    f"h) Fraction of {sorted(n_rep)[0]} disjoint pseudo-event replicates (random genomic positions, no nucleosome "
    f"signal; mean {n_per[0]:.0f}–{n_per[-1]:.0f} events per replicate for map-free tests, "
    f"{nulls_a2['mean_n_in_window']:.0f} in-window events for the physical overlay) called significant. Calibrated "
    "tests sit near 5% (band = binomial 95% range); filled = P ≤ 0.05, open = P ≤ 0.05 and R ≥ 2. A pooled check on "
    "416,317 such events also found no signal (Supplementary Table S1). Synthetic signals are recovered to numerical "
    f"precision at M = {oracle_masks[0]}–{oracle_masks[-1]} bp.",
    "i) WW/SS is palindromic, so a correctly centred dyad map has a WW/SS phase of ±180°. Unshifted mouse and yeast "
    "chemical maps do; in our processing of the deposited human HeLa bigWig tracks, a −1 bp shift restores palindromic "
    "symmetry (1 bp ≈ 35°) and is used in every physical overlay.",
]

leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 6.32
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731

# ---------------------------------------------------------------- (a) schematic
L(0.05, 0.17, "a", "Rotational geometry and the map-free pipeline")
ax = ax_at(0.12, 0.30, 2.80, 1.62)
ax.set_xlim(-78, 78)
ax.set_ylim(-3.35, 2.0)
ax.axis("off")
t = np.linspace(-73, 73, 1200)
y = np.cos(2 * np.pi * t / 10.3)
ax.add_patch(Rectangle((-66, -0.42), 132, 0.36, fc="#EFEFEF", ec="none"))
ax.text(0, -0.24, "histone octamer surface", ha="center", va="center", fontsize=S.SMALL, color="#666666")
yy = 0.55 + 0.55 * y
ax.fill_between(t, 0.55, yy, where=y >= 0, color=S.OUT, alpha=0.85, lw=0)
ax.fill_between(t, 0.55, yy, where=y < 0, color=S.IN, alpha=0.85, lw=0)
ax.plot(t, yy, color=S.INK, lw=0.5)
ax.plot([0, 0], [-0.05, 1.25], color=S.INK, lw=0.6, ls=(0, (2, 1.5)))
ax.text(0, 1.3, "dyad", ha="center", va="bottom", fontsize=S.SMALL)
ax.text(-73, 1.3, "−73 bp", ha="left", va="bottom", fontsize=S.SMALL, color="#555555")
ax.text(73, 1.3, "+73 bp", ha="right", va="bottom", fontsize=S.SMALL, color="#555555")
ax.annotate("minor groove OUT (0°)", xy=(41.2, 1.1), xytext=(46, 1.75), fontsize=S.SMALL, color=S.OUT,
            ha="center", va="center", arrowprops=dict(arrowstyle="-", color=S.OUT, lw=0.5))
ax.annotate("minor groove IN (180°)", xy=(-46.35, 0.02), xytext=(-46, 1.75), fontsize=S.SMALL,
            color=S.IN, ha="center", va="center", arrowprops=dict(arrowstyle="-", color=S.IN, lw=0.5))
ax.text(0, -0.70, "~10.3-bp helical repeat", ha="center", va="center", fontsize=S.SMALL, color="#555555")
steps = [("pool N\nevents,\n±73 bp", S.INK), ("16 dinucleo-\ntide spectra\nat ~10.3 bp", S.INK),
         ("project on\nfrozen mouse\nrank-12\ntemplate", S.MAPFREE), ("phase φ\n+ amplitude", S.INK)]
xs = np.linspace(-58.5, 58.5, 4)
for i, ((txt, col), xc) in enumerate(zip(steps, xs)):
    ax.add_patch(Rectangle((xc - 18, -2.85), 36, 1.6, fc="white" if col == S.INK else "#F1EAF7", ec=col, lw=0.7))
    ax.text(xc, -2.05, txt, ha="center", va="center", fontsize=S.SMALL - 0.3, color=col, linespacing=1.15)
    if i < 3:
        ax.add_patch(FancyArrowPatch((xc + 18.3, -2.05), (xs[i + 1] - 18.3, -2.05), arrowstyle="-|>",
                                     mutation_scale=5, color=S.INK, lw=0.6, shrinkA=0, shrinkB=0))
ax.text(0, -3.25, "no nucleosome map of the studied cells is needed", ha="center", va="center",
        fontsize=S.SMALL, style="italic", color=S.MAPFREE)

# ---------------------------------------------------------------- (b) ceilings
L(3.05, 0.17, "b", "Single-window bound")
ax = ax_at(3.43, 0.32, 1.40, 1.52)
lam = np.logspace(-2.2, 0.35, 300)
up = norm.cdf(np.sqrt(lam / 2))
lo = 1 - 0.5 * np.exp(-lam / 4)
ax.fill_between(lam, lo, up, color=S.MAPFREE_L, alpha=0.45, lw=0)
ax.plot(lam, up, color=S.MAPFREE, lw=1.1)
ax.plot(lam, lo, color=S.INK, lw=1.1)
ax.text(0.05, 0.598, "phase known", fontsize=S.SMALL, color=S.MAPFREE, ha="center", rotation=14)
ax.text(1.9, 0.512, "phase\nunknown", fontsize=S.SMALL, color=S.INK, ha="right", va="bottom")
ax.text(0.30, 0.588, "squaring\nloss", fontsize=S.SMALL, color=S.MAPFREE, ha="center", style="italic")
for k, lbl, mk in DS:
    th = v02[k]["theoretical_ceilings_M0"]
    au = v02[k]["AUROC_full_DEV"]
    l12 = th["lambda_12"]
    ax.plot([l12], [th["bayes_AUROC_known_rank12"]], mk, ms=3.6, color=S.MAPFREE, mec=S.MAPFREE)
    ax.plot([l12], [th["bayes_AUROC_rot_rank12"]], mk, ms=3.6, color=S.INK)
    ax.plot([l12], [au["Rank12_Rot_KnownPhase_M0"]], mk, ms=4.6, mfc="none", mec=S.MAPFREE, mew=0.7)
    ax.plot([l12], [au["Rank12_Rot_Incoh_M0"]], mk, ms=4.6, mfc="none", mec=S.INK, mew=0.7)
ax.set_xscale("log")
ax.set_xlim(lam[0], lam[-1])
ax.set_ylim(0.495, 0.78)
ax.set_xlabel("per-window signal strength λ")
ax.set_ylabel("single-window AUROC")
hs = [plt.Line2D([], [], marker=mk, ls="none", color="#555555", ms=3.4, label=lbl) for _, lbl, mk in DS]
ax.legend(handles=hs, loc="upper left", fontsize=S.SMALL - 0.5, handletextpad=0.2, borderaxespad=0.1,
          labelspacing=0.2)

# ---------------------------------------------------------------- (c) baseline trap
L(4.98, 0.17, "c", "Baselines leak non-periodic drift")
ax = ax_at(6.0, 0.32, 0.93, 1.52)
au = v02["mouse_GSE82127_mnase_same_cell"]["AUROC_full_DEV"]
rows = [
    ("Rank12_Rot_Incoh_M0", "rank-12, phase unknown", S.MAPFREE),
    ("S_cross_WW", "cross-spectral coherence", S.MAPFREE),
    ("FixedFreq_Z2_raw_box", "10.3-bp power", S.MAPFREE),
    ("M_acf_asym_WW", "lag autocorrelation", S.WWSS),
    ("M_acf_sym_no5_WW", "… slope-balanced", S.WWSS),
    ("Pure_Slope_R30_m_R5_WW", "slope R(30) − R(5) only", "#666666"),
    ("Neg_Lag1_PolyAT_WW", "poly(dA:dT) runs only", "#666666"),
    ("Markov1_Stationary_2mer", "dinucleotide composition", "#666666"),
    ("Markov1_PhaseMarg_pm5bp", "first-order Markov,\nphase-marginalised", "#666666"),
]
yv = np.arange(len(rows))[::-1]
for yi, (k, lbl, col) in zip(yv, rows):
    v = au[k]
    ax.plot([0.5, v], [yi, yi], color=col, lw=1.0)
    ax.plot([v], [yi], "o", ms=3.2, color=col)
    ax.text(v + 0.005, yi, f"{v:.3f}", va="center", fontsize=S.SMALL - 0.8, color=col)
ax.set_yticks(yv)
ax.set_yticklabels([r[1] for r in rows], fontsize=S.SMALL - 0.2)
for tl, r in zip(ax.get_yticklabels(), rows):
    tl.set_color(r[2])
ax.set_xlim(0.5, 0.66)
ax.set_xticks([0.5, 0.55, 0.6, 0.65])
ax.set_xticklabels(["0.50", "", "0.60", ""])
ax.set_xlabel("AUROC, mouse MNase")
ax.axhline(5.5, color=S.GRID, lw=0.6)
ax.axhline(3.5, color=S.GRID, lw=0.6)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, 8.6)

# ---------------------------------------------------------------- (d) eigen spectrum
L(0.05, 2.30, "d", "Rank-12 dinucleotide covariance")
ax = ax_at(0.55, 2.45, 1.75, 1.40)
FLOOR = 3e-7
for k, lbl, mk in DS:
    th = v02[k]["theoretical_ceilings_M0"]
    ev = np.array(list(th["top_12_eigs"]) + list(th["dropped_4_eigs"]), dtype=float)
    assert len(ev) == 16
    ev_plot = np.maximum(ev, FLOOR)
    ax.plot(np.arange(1, 17), ev_plot, "-", color=S.MAPFREE, lw=0.6, alpha=0.6)
    ax.plot(np.arange(1, 13), ev_plot[:12], mk, ms=3.0, color=S.MAPFREE)
    ax.plot(np.arange(13, 17), ev_plot[12:], mk, ms=3.0, mfc="white", mec="#888888", mew=0.6)
ax.axvspan(12.5, 16.6, color="#F2F2F2", lw=0)
ax.set_yscale("log")
ax.set_ylim(FLOOR / 2, 2e-2)
ax.set_xlim(0.4, 16.6)
ax.set_xticks([1, 4, 8, 12, 16])
ax.set_xlabel("eigenvalue rank")
ax.set_ylabel("covariance eigenvalue")
ax.text(14.55, 6e-4, "4 conserved\ncombinations\n(≈ 0)", ha="center", fontsize=S.SMALL - 0.5, color="#666666")
ax.text(6.0, 4e-6, "12 informative\ndirections", ha="center", fontsize=S.SMALL, color=S.MAPFREE)
ax.text(15.3, FLOOR * 0.8, "zero, drawn\nat floor", ha="right", va="bottom", fontsize=S.SMALL - 1.2,
        color="#888888")

# ---------------------------------------------------------------- (e) template fingerprint
L(2.62, 2.30, "e", "Template: 16 complex weights")
ax = ax_at(2.85, 2.42, 1.62, 1.45)
mx = np.max(np.abs(w12))
for i, d in enumerate(DIN):
    r_, c_ = divmod(i, 4)
    cx, cy = c_, 3 - r_
    ax.add_patch(Rectangle((cx - 0.5, cy - 0.5), 1, 1, fc="white", ec=S.GRID, lw=0.5))
    for w, col, lw in ((wws[i], S.WWSS, 1.6), (w12[i], S.MAPFREE, 1.0)):
        if abs(w) < 1e-9:
            continue
        v = 0.42 * w / mx
        ax.add_patch(FancyArrowPatch((cx, cy), (cx + v.real, cy + v.imag), arrowstyle="-|>", mutation_scale=4.5,
                                     color=col, lw=lw, shrinkA=0, shrinkB=0))
    ax.text(cx + 0.46, cy + 0.46, d, fontsize=S.SMALL - 0.8, va="top", ha="right", color="#555555")
ax.set_xlim(-0.55, 3.55)
ax.set_ylim(-0.55, 3.55)
ax.set_aspect("equal")
ax.axis("off")
ax.text(1.5, -0.72, "purple: rank-12   lilac: WW/SS   (M = 5 bp)", ha="center", va="top", fontsize=S.SMALL - 0.3,
        color="#444444")

# ---------------------------------------------------------------- (f) Fisher gain vs mask
L(4.72, 2.30, "f", "Information gain over WW/SS")
ax = ax_at(5.32, 2.45, 1.65, 1.40)
mm = [m for m, _ in gains]
gg = [g for _, g in gains]
ax.axhline(1.0, color="#999999", lw=0.7, ls=(0, (3, 2)))
ax.vlines(mm, 1.0, gg, color=S.MAPFREE, lw=1.6)
ax.plot(mm, gg, "o", ms=4, color=S.MAPFREE)
for m, g in gains:
    ha, dx = ("right", -0.2) if m == 5 else (("left", 0.2) if m == 6 else ("center", 0))
    ax.text(m + dx, g + 0.07, f"{g:.2f}×", ha=ha, va="bottom", fontsize=S.SMALL - 0.6, color=S.MAPFREE)
ax.set_xticks(mm)
ax.set_xlim(-1.5, 16.5)
ax.set_ylim(0.8, 2.65)
ax.set_xlabel("central exclusion mask M (bp)")
ax.set_ylabel("Fisher information gain\nrank-12 / WW-SS")
ax.text(16.3, 1.04, "no gain", fontsize=S.SMALL - 0.4, color="#888888", ha="right", va="bottom")

# ---------------------------------------------------------------- (g) head-to-head, held-out test set
L(0.05, 4.35, "g", "Held-out head-to-head, same events")
ax = ax_at(1.12, 4.55, 1.18, 1.38)
nH = len(H2H)
_ytop = (nH - 0.4 + 0.5) / (nH - 0.4 + 2.6)  # axes fraction at the top edge of the first data row
ax.axvspan(0.3, 2.0, ymin=0, ymax=_ytop, color="#F4F4F4", lw=0)
ax.axvline(2.0, ymin=0, ymax=_ytop, color="#999999", lw=0.7, ls=(0, (3, 2)))
for i, (lbl, b_) in enumerate(H2H):
    ww, rk = b_["WW-SS"], b_["rank12"]
    ax.plot([ww["R_nb"], rk["R_nb"]], [i, i], color="#CCCCCC", lw=0.7, zorder=1)
    for c, col in ((ww, S.WWSS), (rk, S.MAPFREE)):
        ok = c["passes_joint_A1_gate"]
        ax.plot([c["R_nb"]], [i], "o", ms=3.0, mfc=col if ok else "white", mec=col, mew=0.8, zorder=3)
    ax.text(0.27, i, lbl, fontsize=S.SMALL - 1.2, ha="right", va="center",
            color=S.INK if b_["WW-SS"]["passes_joint_A1_gate"] else S.FAIL)
ax.set_xscale("log")
ax.set_xlim(0.3, 40)
ax.set_ylim(nH - 0.4, -2.6)
ax.set_yticks([])
ax.set_xticks([0.5, 1, 2, 5, 10, 20])
ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xlabel("narrowband selectivity R")
ax.spines["left"].set_visible(False)
ax.text(38, -1.9, f"WW/SS passes {ng_ww}/{n_ng}", color="#7E57C2", fontsize=S.SMALL - 0.8, ha="right",
        va="center")
ax.text(38, -0.95, f"rank-12 passes {ng_r12}/{n_ng}", color=S.MAPFREE, fontsize=S.SMALL - 0.8, ha="right",
        va="center", fontweight="bold")

# ---------------------------------------------------------------- (h) null calibration
L(2.62, 4.35, "h", "Calibrated on real genome sequence")
ax = ax_at(4.12, 4.50, 1.30, 1.45)
lo_b = 0.05 - 1.96 * math.sqrt(0.05 * 0.95 / 200)
hi_b = 0.05 + 1.96 * math.sqrt(0.05 * 0.95 / 200)
items = [(NULL_LABEL[k], v) for k, v in nulls_a1.items()] + [("Physical overlay, shift null", nulls_a2)]
ax.axvspan(lo_b, hi_b, color="#EEEEEE", lw=0)
ax.axvline(0.05, color="#999999", lw=0.7, ls=(0, (3, 2)))
for i, (lbl, v) in enumerate(items):
    yi = len(items) - 1 - i
    col = S.INK if lbl.startswith("Physical") else S.MAPFREE
    ax.plot([v["reject_rate_pFWER_le_005"]], [yi], "o", ms=3.6, color=col)
    ax.plot([v["reject_rate_joint_pFWER_le_005_and_Rnb_ge_2"]], [yi], "o", ms=3.6, mfc="white", mec=col, mew=0.7)
ax.set_yticks(range(len(items)))
ax.set_yticklabels([lbl for lbl, _ in items][::-1], fontsize=S.SMALL - 0.4)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 0.12)
ax.set_xticks([0, 0.05, 0.10])
ax.set_xticklabels(["0%", "5%", "10%"])
ax.set_xlabel("false-positive rate (200 nulls)")
ax.set_ylim(-0.7, len(items) - 0.4)

# ---------------------------------------------------------------- (i) dyad symmetry audit (polar)
L(5.55, 4.35, "i", "Dyad-map centring")
ax = ax_at(6.36, 4.50, 0.60, 1.45)
SH = [("mouse, 0 bp", PAL[0][0], "#555555", "s"), ("yeast, 0 bp", PAL[1][0], "#555555", "^"),
      ("HeLa, 0 bp", sym["shift_0_raw"], "#999999", "o"), ("HeLa, −1 bp", sym["shift_m1_adopted"], S.IN, "o"),
      ("HeLa, −2 bp", sym["shift_m2_check"], "#999999", "o")]
ax.axvline(0, color=S.IN, lw=0.7, ls=(0, (3, 2)), zorder=0)
for i, (lbl, p, col, mk) in enumerate(SH):
    dv = S.wrap_deg(p - 180.0)
    ax.plot([0, dv], [i, i], color=col, lw=1.0)
    ax.plot([dv], [i], mk, ms=4.2, color=col, zorder=3)
    ax.text(-52, i - 0.13, lbl, fontsize=S.SMALL - 0.4, ha="right", va="bottom", color=col)
    ax.text(-52, i + 0.02, S.sg(p), fontsize=S.SMALL - 0.4, ha="right", va="top", color=col)
ax.axhline(1.5, color=S.GRID, lw=0.6)
ax.set_xlim(-48, 48)
ax.set_ylim(4.6, -0.6)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([-35, 0, 35])
ax.set_xticklabels(["−35", "0", "+35"], fontsize=S.TICK)
ax.set_xlabel("offset (°)")

# ---------------------------------------------------------------- legend
S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig1_mechanism")
