"""Figure 2 — Pan-domain rotational validation: paired 19-signature cancer matrices (the "shape of the data"
panorama), held-out corduroy waveforms, paired cell-versus-naked benchmarks, the naked (6-4) photoproduct
warning, the 16-dinucleotide versus single-channel head-to-head, and germline variant phasing.

Deterministic; reads only committed result artefacts (read-only, nothing is rerun):
  results/corduroy_sbs19_spatial_profiles_dev.json   19 signatures: sequence-template and dyad-map profiles (a)
  results/v2_vault_final_ktwins.json                 held-out test, eight matched twins: every arm (a, c, e, f)
  results/audit3_vault_track1.json / _track2 / _track4   held-out test profiles around mapped dyads (b, c)
  results/audit3_vault_summary.json                  held-out test verdicts, asserted against the tracks (b, c, f)
  results/audit2_valdev_track4.json                  held-out validation: naked (6-4) photoproducts (d)
  results/sandbox_v03_retroviral_causal.json         development chromosomes: piggyBat docking contrast (c)
Writes figures/fig2_pandomain_rotational.{png,pdf}.

Display-only transforms (stated in the legend): each matrix row is scaled to its own standard deviation; the
dyad-map matrix additionally has a quadratic trend removed and a 3 bp running mean applied per row; ridge
heights in panel b are linear in (rate / mean - 1) times the magnification printed beside each ridge.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import leaves_list, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist

import figstyle_phase as fs
from figstyle_phase import AX, CTRL, FIG_W, GRID, IN, INK, MAPFREE, MAPFREE_L, MM, NAKED, OUT, SMALL, TICK, WWSS

fs.setup()
MINUS = "−"
GREY = "#555555"


def m(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}".replace("-", MINUS)


def pfmt(p: float) -> str:
    return "p ≤ 0.001" if p <= 0.001 + 1e-9 else f"p = {p:.2f}"


# ============================================================================ data
P = fs.load("corduroy_sbs19_spatial_profiles_dev.json")
K = fs.load("v2_vault_final_ktwins.json")
T1 = fs.load("audit3_vault_track1.json")
T2 = fs.load("audit3_vault_track2.json")
T4 = fs.load("audit3_vault_track4.json")
S = fs.load("audit3_vault_summary.json")
V4 = fs.load("audit2_valdev_track4.json")
SB = fs.load("sandbox_v03_retroviral_causal.json")
KA = K["arms"]
assert K["params"]["k_twins"] == 8 and len(KA) == 32
GATE_R = 2.0  # periodicity rule used throughout the pipeline: R >= 2 and family-wise p <= 0.05


def gate(rec: dict) -> bool:
    ok = bool(rec["passes_joint_A1_gate"])
    assert ok == (rec["p_FWER"] <= 0.05 and rec["R_nb"] >= GATE_R), rec  # flag re-derived, not trusted blindly
    return ok


# ---- (a) 19 signatures -----------------------------------------------------------------
ORDER = P["clustered_row_order"]
assert len(ORDER) == 19 and set(ORDER) == set(P["arms"])
T146, T147 = np.array(P["t_step_146"]), np.array(P["t_base_147"], float)
BOTTOM_NAME = {"MMRd_pool": "MMRd pool"}  # short form under the strips; full name in the left list
SIG_NAME = {"SBS4_LiverICGC": "SBS4 liver", "SBS4_LungNonPCAWG": "SBS4 lung", "MMRd_pool": "MMR-deficient pool"}
GROUP_TAG = {"UV Minor-OUT": "UV light", "Bulky Minor-OUT": "bulky adducts", "5mC Deam": "5mC deamination",
             "Blood SHM": "hypermutation", "LiverUnk": "liver, unknown", "Clock": "clock-like", "APOBEC": "APOBEC",
             "MMRd (Flat)": "", "HRD (Flat)": "HR deficiency", "Ox/5-FU Minor-IN": "5-FU / oxidative",
             "ROS Minor-IN": "oxidative"}
A1M = np.array([[np.nan if v is None else v for v in P["arms"][k]["a1_rank12_146"]] for k in ORDER])
A2M = np.array([P["arms"][k]["a2_hela_centered_147"] for k in ORDER])
MASKED = np.isnan(A1M).all(axis=0)
assert np.isnan(A1M).any(axis=0).sum() == MASKED.sum() == 10  # the central +/-5 bp around the mutation
# 3-bp running mean, as for the dyad strips (display only); masked columns stay masked and their neighbours
# average over the unmasked cells in the window
with np.errstate(invalid="ignore"):
    A1S = np.array([np.nanmean(np.stack([np.pad(r, 1, mode="edge")[j:j + len(r)] for j in range(3)]), axis=0)
                    for r in A1M])
A1S[:, MASKED] = np.nan
A1Z = A1S / np.nanstd(A1S, axis=1, keepdims=True)
A2D = np.array([r - np.polyval(np.polyfit(T147, r, 2), T147) for r in A2M])
A2D = np.array([np.convolve(np.pad(r, 1, mode="edge"), np.ones(3) / 3, mode="valid") for r in A2D])
A2Z = A2D / A2D.std(axis=1, keepdims=True)
# display order: average-linkage clustering (correlation distance, optimal leaf order) of each signature's pair of
# profiles taken together, oriented so that the outward-facing signatures come first
_D = pdist(np.hstack([A1Z[:, ~MASKED], A2Z]), "correlation")
_ord = leaves_list(optimal_leaf_ordering(linkage(_D, "average"), _D))
_out = np.array([abs(fs.wrap_deg(P["arms"][ORDER[i]]["a1_phi_deg"])) <= 90 for i in _ord], float)
if _out[: len(_ord) // 2].mean() < _out[len(_ord) // 2:].mean():
    _ord = _ord[::-1]
ORDER = [ORDER[i] for i in _ord]
A1Z, A2Z = A1Z[_ord], A2Z[_ord]
N_SEL_DEV = sum(P["arms"][k]["a1_r_nb"] >= GATE_R for k in ORDER)
TESTED = [k for k in ORDER if k in KA]
N_TEST_PASS = sum(gate(KA[k]["A1"]["rank12"]) for k in TESTED)
FLAT = [k for k in TESTED if KA[k]["group"] == "Negative_Control"]
assert sorted(FLAT) == ["SBS13", "SBS2"] and not any(gate(KA[k]["A1"]["rank12"]) for k in FLAT)
assert N_TEST_PASS == len(TESTED) - len(FLAT)
# development and held-out orientation agree for every signature that passes on the test chromosomes
for k in TESTED:
    if gate(KA[k]["A1"]["rank12"]):
        assert fs.phase_color(KA[k]["A1"]["rank12"]["phi_pred_deg"]) == fs.phase_color(P["arms"][k]["a1_phi_deg"]), k

# ---- (b) held-out waveforms around mapped dyads ----------------------------------------
XG = np.arange(-72.5, 72.51, 0.5)


def curve(track: dict, key: str) -> np.ndarray:
    c = np.asarray(track["plot_curves"][key], float)
    x = T147 if len(c) == 147 else T146
    assert abs(c.mean() - 1.0) < 0.02, (key, c.mean())  # relative rate, mean one
    return np.interp(XG, x, c) - 1.0


SUMM = {a["arm"]: a for a in S["physical_a2_arms"] + S["ojr_extension_cfdna_donors"]}
GERM = S["separate_germline_a1_only_arm"]
G4 = T4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]
assert GERM["vault_a2_HeLa_descriptive"]["R_nb"] == G4["A2_chem_overlay"]["R_nb_S1_mut"]
# (label, curve, colour, magnification); back ridge first
RIDGES = [
    ("PFV integration, cells", curve(T2, "PFV_Cellular_WT_hg38"), IN, 1),
    ("PFV integration, naked DNA", curve(T2, "PFV_InVitro_NakedDNA_hg38"), NAKED, 1),
    ("SBS17b mutations", curve(T1, "SBS17b"), IN, 1),
    ("rare germline variants (map: n.s.)", curve(T4, "Germline_1000G_Rare_AC2_5_nonCpG"), IN, 3),
    ("SBS7a UV mutations", curve(T1, "SBS7a"), OUT, 2),
    ("UV dimers, cells", curve(T4, "UV_CPD_Cellular_GSE119249"), OUT, 3),
    ("UV dimers, naked DNA", curve(T4, "UV_CPD_NakedDNA_GSE119249"), NAKED, 3),
    ("plasma DNA short-fragment ends", curve(T4, "cfDNA_Short_100_150_5pEnd"), OUT, 2),
]
for arm, sign in (("SBS17b", "IN"), ("SBS7a", "OUT"), ("PFV_Cellular_WT_vs_NakedDNA", "IN"),
                  ("UV_CPD_Cellular_vs_NakedDNA_GSE119249", "OUT"), ("cfDNA_Short_100_150_5pEnd", "OUT")):
    assert SUMM[arm]["PASS_ALL_5"] and SUMM[arm]["expected_sign"] == sign, arm
assert GERM["expected_sign"] == "IN" and GERM["PASS_A1_ONLY_RULE"]
PFV_A2 = T2["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]
UV_A2 = T4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]
UVN_A2 = T4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A2_chem_overlay"]

# ---- (c) cells versus naked DNA ----------------------------------------------------------
PAIRS = [("PFV integration", KA["PFV_Cellular_vs_Naked"], IN), ("UV dimers", KA["UV_CPD_Cellular_vs_Naked"], OUT)]
for lab, a, col in PAIRS:
    pc = a["paired_cell_vs_naked_A1"]
    assert pc["amp_diff_boot95_ci"][0] > 0 and pc["p_swap"] <= 0.001, lab
    assert gate(a["A1"]["rank12"]) and not gate(a["naked_A1"]["rank12"]), lab
    assert fs.phase_color(a["A1"]["rank12"]["phi_pred_deg"]) == col, lab
DOCK_T = {k: T2["arms"][k]["A2_HeLa_chem_shiftm1"]["shl35_docking"] for k in T2["arms"]}
DOCK_D = {k: SB["arms"][k]["A2_HeLa_chem_shiftm1"]["shl35_docking"] for k in ("piggyBat_WT_HCT116_hg38",
                                                                           "piggyBat_Mut_HCT116_hg38")}
assert SB["split"].startswith("DEV_ONLY")
DOCK = [  # (label, record, colour, filled)
    ("PFV, cells", DOCK_T["PFV_Cellular_WT_hg38"], IN, True),
    ("PFV, naked DNA", DOCK_T["PFV_InVitro_NakedDNA_hg38"], NAKED, False),
    ("MLV, cells", DOCK_T["MLV_K562_WT"], IN, True),
    ("piggyBat", DOCK_D["piggyBat_WT_HCT116_hg38"], NAKED, False),
    ("piggyBat mutant", DOCK_D["piggyBat_Mut_HCT116_hg38"], NAKED, False),
]
assert S["shl35_docking_passed"] and DOCK[0][1]["excess_boot95_ci"][0] > 0
assert all(d[1]["excess_boot95_ci"][0] <= 0 for d in (DOCK[1], DOCK[3], DOCK[4]))
DOCK_DIFF = T2["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"]
assert abs(DOCK_DIFF["excess_diff"] - S["shl35_docking_arm"]["vault_excess_diff"]) < 1e-9

# ---- (d) naked (6-4) photoproducts, held-out validation ------------------------------------
VAL = []
for lab, key, col in (("UV dimers, cells", "UV_CPD_Cellular_GSE119249", OUT),
                      ("UV dimers, naked DNA", "UV_CPD_NakedDNA_GSE119249", NAKED),
                      ("(6-4) photoproducts,\nnaked DNA", "UV_64PP_NakedDNA_GSE98025", INK)):
    a = V4["arms"][key]
    VAL.append((lab, a["A2_chem_overlay"]["R_nb_S1_mut"], a["A1_mapfree_mouseMC"]["rank12"]["R_nb"], col,
                a["A2_chem_overlay"]["p_FWER_shift_1000"], a["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]))
PP = VAL[2]
assert PP[1] >= GATE_R and PP[4] <= 0.05 and PP[2] < GATE_R and not PP[5]  # map says yes, sequence says no
assert not gate(KA["UV_64PP_NakedDNA_GSE98025"]["A1"]["rank12"])  # and again on the test chromosomes

# ---- (e) 16-dinucleotide projection versus single WW/SS channel, held-out test -----------
DOMAIN = {1: ("o", "cancer signatures"), 2: ("s", "retroviral integration"), 4: ("^", "UV damage")}
PTS = []
for k, a in KA.items():
    r12, ww = a["A1"]["rank12"], a["A1"]["WW-SS"]
    mk, dom = DOMAIN[a["track"]]
    if k.startswith("cfDNA"):
        mk, dom = "D", "plasma DNA"
    elif k.startswith("1000G"):
        mk, dom = "p", "germline variants"
    PTS.append(dict(key=k, x=ww["R_nb"], y=r12["R_nb"], g12=gate(r12), gww=gate(ww), mk=mk, dom=dom,
                    phi=r12["phi_pred_deg"]))
assert not [p["key"] for p in PTS if p["gww"] and not p["g12"]]  # the single channel never wins alone
N_BOTH = sum(p["g12"] and p["gww"] for p in PTS)
N_ONLY12 = sum(p["g12"] and not p["gww"] for p in PTS)
N_NONE = sum(not p["g12"] for p in PTS)
ONLY12 = {p["key"] for p in PTS if p["g12"] and not p["gww"]}
for must in ("SBS1", "MLV_K562_WT", "cfDNA_IH01_Short_100_150_5pEnd", "1000G_chr20_Rare_AC2_5_nonCpG"):
    assert must in ONLY12, must
E_LABEL = {  # key: (text, text position in data units or None for a short offset, alignment)
    "1000G_chr20_Rare_AC2_5_nonCpG": ("rare germline", (0.021, 11.0), "left"),
    "SBS1": ("SBS1", (0.021, 5.0), "left"), "MLV_K562_WT": ("MLV", (0.021, 2.6), "left"),
    "HIV1_293T_WT": ("HIV-1", (3.2, 0.75), "left"), "SBS2": ("SBS2", (0.12, 0.2), "left"),
    "SBS13": ("SBS13", (2.4, 0.2), "left"), "UV_64PP_NakedDNA_GSE98025": ("naked (6-4)", (0.11, 0.023), "left")}
HIV = KA["HIV1_293T_WT"]["A1"]["rank12"]
assert not gate(HIV) and HIV["R_nb"] < GATE_R

# ---- (f) germline variants, chromosome 20 ----------------------------------------------
GERM_ROWS = [  # (key, ring, CpG?)
    ("1000G_chr20_AC1_nonCpG", 0, False), ("1000G_chr20_Rare_AC2_5_nonCpG", 1, False),
    ("1000G_chr20_Common_AF5pct_nonCpG", 2, False), ("1000G_chr20_AC1_CpG", 0, True),
    ("1000G_chr20_Rare_AC2_5_CpG", 1, True), ("1000G_chr20_Common_AF5pct_CpG", 2, True),
]
for k, ring, cpg in GERM_ROWS:
    r = KA[k]["A1"]["rank12"]
    assert gate(r) and fs.phase_color(r["phi_pred_deg"]) == (OUT if cpg else IN), k
NONCPG_PHI = [KA[k]["A1"]["rank12"]["phi_pred_deg"] for k, _, c in GERM_ROWS if not c]
GD = GERM["vault_a2_HeLa_descriptive"]
assert GD["p_FWER"] > 0.05 and GERM["vault_a1_p_FWER"] <= 0.001

# ============================================================================ legend
LEG_TITLE = ("Fig. 2 | A mouse-derived sequence template recovers the rotational setting of human mutations, viral "
             "integrations, UV lesions and germline variants without a human nucleosome map.")
LEG = [
    "Vermilion: minor groove facing out from the histone core (0°); blue: facing in (180°); purple: map-free "
    "scoring; greys: naked DNA and non-selective events. Without a naked-DNA partner, a profile cannot separate "
    "chromatin from DNA sequence preference.",
    f"a) All {len(ORDER)} signatures on development chromosomes, in hierarchically clustered order. "
    "Each pair of strips is one signature: left, template score of the sequence around each "
    "mutation minus matched local twins (central 10 bp masked); right, mutation rate around mapped HeLa dyads "
    "(trend removed; same central band hidden). Strips are 3 bp means scaled to their own spread, so stripes "
    "show phase, not strength; needles and label colours give each route's phase. Far left, 10.3 bp power over "
    f"neighbouring periods on held-out test chromosomes (filled, periodic): {N_TEST_PASS} of "
    f"{len(TESTED)} tested signatures pass; both APOBEC signatures stay flat.",
    "b) Held-out test chromosomes: rate around mapped dyads as ridges (×, vertical magnification, shared within "
    "a pair; n.s., not significant on this map, see f). Blue crests sit in vermilion troughs; PFV spikes mark "
    "integrase docking.",
    f"c) Naked DNA lacks the signal. Top, map-free amplitude in cells against naked DNA ({pfmt(0.001)} for both). "
    "Bottom, integration excess at the docking sites (95% intervals); piggyBat transposase shows none.",
    "d) Frozen held-out validation chromosomes: naked-DNA (6-4) photoproducts look periodic against the nucleosome "
    f"map ({m(PP[1], 1)}) but not by map-free scoring ({m(PP[2])}), so a map overlay alone can mislead.",
    f"e) All {len(PTS)} held-out test arms: {N_BOTH} are periodic by both the 16-dinucleotide projection and the "
    f"single WW/SS channel, {N_ONLY12} by the projection only (shaded) and none by the single channel alone. Open "
    "markers are not periodic, including broadband HIV-1.",
    "f) Germline variants on chromosome 20 by allele frequency (arcs, 95% intervals): non-CpG variants face in, CpG "
    f"variants out. The HeLa map misses the rare non-CpG signal ({pfmt(GD['p_FWER'])}); map-free scoring detects "
    f"it ({pfmt(GERM['vault_a1_p_FWER'])}).",
]

# ============================================================================ canvas
PANEL_MM = 174.5
leg_h = fs.legend_height(LEG_TITLE, LEG)
H = PANEL_MM * MM + leg_h + 0.06
print(f"legend {leg_h / MM:.1f} mm; canvas {H / MM:.1f} mm")
assert H / MM <= 246, H / MM  # A4 page-height budget
fig = plt.figure(figsize=(FIG_W, H), dpi=300)
A = lambda x, y, w, h, **kw: fs.mm_axes(fig, H, x, y, w, h, **kw)  # noqa: E731
L = lambda x, y, let, t=None: fs.mm_letter(fig, H, x, y, let, t)  # noqa: E731
FT = lambda x, y, t, **kw: fig.text(x / 180, 1 - y / (H / MM), t, **kw)  # noqa: E731
DK = lambda c, f=0.3: fs.mix(c, "black", f)  # noqa: E731
MONO = LinearSegmentedColormap.from_list("mono", ["#FFFFFF", "#000000"])
MONO.set_bad("#FFFFFF")  # masked band left as figure background


def tidy(ax, left=True):
    ax.spines["left"].set_visible(left)
    ax.tick_params(length=2.2, pad=1.5)


def sel_color(phi: float, r: float) -> str:
    return fs.phase_color(phi, selective=r >= GATE_R)


# ---------------------------------------------------------------- (a) paired monochrome strips
L(2, 5, "a", f"{len(ORDER)} cancer mutational signatures, development chromosomes")
n = len(ORDER)
MY, MH = 14.0, 46.0
# left: mechanism tags and names are the row labels of the held-out test lollipops
SX0, SW = 36.0, 17.0
lab = A(0, MY, SX0, MH, data=True)
rh = MH / n
for i, k in enumerate(ORDER):
    y = MH - (i + 0.5) * rh
    lab.text(SX0 - 1.2, y, SIG_NAME.get(k, k), ha="right", va="center", fontsize=SMALL - 0.6)
    lab.text(2.0, y, GROUP_TAG[P["arms"][k]["group"]], ha="left", va="center", fontsize=SMALL - 0.6,
             color="#555555")
axs = A(SX0, MY, SW, MH)
axs.set_xscale("log")
axs.set_xlim(0.03, 40)
axs.set_ylim(n, 0)
axs.axvline(GATE_R, color="#777777", lw=0.6, ls=(0, (2, 1.5)), zorder=0.5)
for i, k in enumerate(ORDER):
    yc = i + 0.5
    if k not in KA:
        axs.text(0.036, yc, "not tested", fontsize=SMALL - 1.8, color="#9A9A9A", ha="left", va="center")
        continue
    r = KA[k]["A1"]["rank12"]
    ok = gate(r)
    col = fs.phase_color(r["phi_pred_deg"], selective=ok)
    axs.plot([0.03, r["R_nb"]], [yc, yc], color=col, lw=0.7, zorder=1, solid_capstyle="butt")
    axs.plot([r["R_nb"]], [yc], "o", ms=3.2, color=col, mfc=col if ok else "white", mew=0.8, zorder=3)
axs.set_yticks([])
axs.set_xticks([0.1, 1, 10])
axs.set_xticklabels(["0.1", "1", "10"])
axs.xaxis.set_minor_formatter(plt.NullFormatter())
tidy(axs, left=False)
axs.set_xlabel("10.3 bp power /\nneighbouring periods", labelpad=1.5)
FT(SX0 + SW / 2, MY - 1.6, "held-out test, map-free", fontsize=SMALL, color=MAPFREE, ha="center", va="bottom")
axs.text(GATE_R * 1.25, n - 0.5, "periodic", fontsize=SMALL - 1.6, color="#777777", ha="left", va="center")
# right: one pair of vertical strips per signature (left, map-free; right, around mapped dyads), clustered
CX, CY, CW, CH = 54.0, 11.0, 126.0, 63.0
cv = A(CX, CY, CW, CH, data=True)
PX0, PX1, ST, SH = 68.0 - CX, 177.0 - CX, 16.8 - CY, 36.0  # strip block, mm inside cv (ST from the top)
pitch = (PX1 - PX0) / n
WS, GIN = 1.72, 0.15  # gap between pairs: pitch - 2 WS - GIN = 2.15 mm
YB = CH - ST - SH
ypos = lambda p_: YB + (p_ + 73.5) / 147.0 * SH  # noqa: E731
ypos1 = lambda p_: YB + (p_ + 73.0) / 146.0 * SH  # noqa: E731  (146 steps drawn over the same box)
_mi = np.flatnonzero(MASKED)
band = (-73 + _mi[0], -73 + _mi[-1] + 1)
for i, k in enumerate(ORDER):
    a = P["arms"][k]
    x1 = PX0 + i * pitch
    x2 = x1 + WS + GIN
    cv.imshow(np.ma.masked_invalid(A1Z[i])[:, None], cmap=MONO, vmin=-2.2, vmax=2.2, aspect="auto",
              interpolation="nearest", origin="lower", extent=(x1, x1 + WS, YB, YB + SH))
    cv.imshow(A2Z[i][:, None], cmap=MONO, vmin=-2.2, vmax=2.2, aspect="auto", interpolation="nearest",
              origin="lower", extent=(x2, x2 + WS, YB, YB + SH))
    # the same central band hidden on the dyad strip (display only: those rates are measured, not masked)
    for xs in (x1, x2):
        cv.add_patch(Rectangle((xs, ypos1(band[0])), WS, ypos1(band[1]) - ypos1(band[0]), fc=MONO.get_bad(),
                               ec="none", zorder=1))
    for xs in (x1, x2):
        cv.add_patch(Rectangle((xs, YB), WS, SH, fc="none", ec=INK, lw=0.35, zorder=2))
    for xs, ph, r, nm in ((x1, a["a1_phi_deg"], a["a1_r_nb"], "Corduroy"), (x2, a["a2_phi_deg"], a["a2_r_nb"], "HeLa map")):
        cv.text(xs + WS / 2, YB - 0.8, nm, rotation=90, ha="center", va="top", fontsize=SMALL - 1.4,
                color=sel_color(ph, r))
        xc, yc, ln = xs + WS / 2, YB + SH + 1.9, 0.86
        cv.add_patch(plt.Circle((xc, yc), ln, fc="none", ec="#D0D0D0", lw=0.3))
        cv.plot([xc, xc + ln * math.cos(math.radians(ph))], [yc, yc + ln * math.sin(math.radians(ph))],
                color=sel_color(ph, r), lw=0.9, solid_capstyle="round")
    cv.text(x1 + WS + GIN / 2, YB - 9.7, BOTTOM_NAME.get(k, SIG_NAME.get(k, k)), rotation=90, ha="center", va="top",
            fontsize=SMALL - 0.6)
cv.set_xlim(0, CW)
cv.set_ylim(0, CH)
cv.set_aspect("auto")
cv.plot([PX0 - 0.9, PX0 - 0.9], [ypos(-73.5), ypos(73.5)], color=INK, lw=0.5)
for t in (-60, -30, 0, 30, 60):
    cv.plot([PX0 - 1.7, PX0 - 0.9], [ypos(t), ypos(t)], color=INK, lw=0.5)
    cv.text(PX0 - 2.2, ypos(t), f"{MINUS}{-t}" if t < 0 else str(t), ha="right", va="center", fontsize=TICK)
cv.text(PX0 - 10.0, ypos(0), "position from the mutation (left)\nor nucleosome dyad (right) (bp)",
        rotation=90, ha="center", va="center", fontsize=SMALL, linespacing=1.1)
cv.text(PX0 - 2.2, YB + SH + 2.0, "phase", fontsize=SMALL - 0.8, color=GREY, ha="right", va="center")
cv.text(PX1 - pitch + 2 * WS + GIN + 0.9, ypos(0), "masked", rotation=90, ha="center", va="center",
        fontsize=SMALL - 1.4, color=MAPFREE)
FT(CX + PX0, MY - 1.6, "Corduroy: map-free template score", fontsize=SMALL, color=MAPFREE, ha="left",
   va="bottom")
FT(CX + PX0 + 46, MY - 1.6, "HeLa map: mutation rate around mapped dyads", fontsize=SMALL, color=INK,
   ha="left", va="bottom")

# ---------------------------------------------------------------- (b) corduroy grill
BY = 77.0
L(2, BY, "b", "held-out test chromosomes, around mapped nucleosome dyads")
BH = 53.0
axb = A(2, BY + 2, 118, BH, data=True)
GX0, GY0, GW, GSX, GSY, HS = 9.0, 13.0, 62.0, 2.3, 3.9, 4.4
heights = [c * mag for _, c, _, mag in RIDGES]
org = fs.grill(axb, XG, heights, [c for _, _, c, _ in RIDGES], GX0, GY0, GW, GSX, GSY, HS)
for (name, c, col, mag), (ox, oy) in zip(RIDGES, org):
    axb.text(ox + GW + 0.78 * GSX + 1.4, oy + 0.4, f"{name}  ×{mag}", fontsize=SMALL - 0.8, color=DK(col, 0.25),
             ha="left", va="center")
fs.iso_xaxis(axb, GX0, GY0 - 2.6, GW, XG, [-60, -30, 0, 30, 60], "distance from the nucleosome dyad (bp)")
fs.height_ruler(axb, GX0 - 1.8, GY0, HS, [0, 1.0], ["1", "2"], None)
axb.text(GX0 - 7.5, GY0 + 6.0, "rate / mean\nat ×1", fontsize=SMALL - 1.2, color=GREY, ha="left", va="bottom",
         linespacing=1.05)
# integrase docking spikes on the back ridge
ox, oy = org[0]
pk = []
for s in (-36.5, 36.5):
    j = int(np.argmin(np.abs(XG - s)))
    pk.append((ox + (XG[j] - XG[0]) / (XG[-1] - XG[0]) * GW, oy + HS * heights[0][j]))
cxm, ty = (pk[0][0] + pk[1][0]) / 2, min(p[1] for p in pk) - 1.3
axb.text(cxm, ty, "integrase docking", fontsize=SMALL - 0.8, color=DK(IN, 0.25),
         ha="center", va="center", linespacing=1.05)
for (px, py), sgn in zip(pk, (-1, 1)):
    axb.plot([cxm + sgn * 9.6, px - sgn * 1.2], [ty, ty], color=DK(IN, 0.25), lw=0.45)

# ---------------------------------------------------------------- (c) cells versus naked DNA
CX = 124.0
L(CX, BY, "c", "cells versus naked DNA")
axp = A(CX + 19, BY + 8, 30, 10)
for j, (labp, a, col) in enumerate(PAIRS):
    pc = a["paired_cell_vs_naked_A1"]
    axp.plot([pc["amp_naked_f0"], pc["amp_cell_f0"]], [j, j], color=fs.mix(col, "white", 0.55), lw=1.6, zorder=1,
             solid_capstyle="butt")
    axp.plot([pc["amp_naked_f0"]], [j], "o", ms=3.2, mfc="white", mec=NAKED, mew=0.8, zorder=3)
    axp.plot([pc["amp_cell_f0"]], [j], "o", ms=3.6, color=col, mew=0, zorder=3)
    axp.text(-0.045, j, labp, ha="right", va="center", fontsize=SMALL - 0.6, clip_on=False)
    lo, hi = pc["amp_diff_boot95_ci"]
    axp.text(pc["amp_cell_f0"] + 0.03, j, f"+{m(pc['amp_diff_cell_minus_naked'])}", ha="left", va="center",
             fontsize=SMALL - 0.8, color=DK(col, 0.25))
axp.set_ylim(1.6, -0.6)
axp.set_xlim(-0.02, 0.62)
axp.set_xticks([0, 0.2, 0.4])
axp.set_yticks([])
tidy(axp, left=False)
axp.set_xlabel("map-free 10.3 bp amplitude", labelpad=1.2)
FT(CX + 19, BY + 6.3, "○ naked DNA", fontsize=SMALL - 1.0, color=NAKED, ha="left", va="center")
FT(CX + 34, BY + 6.3, "● cells", fontsize=SMALL - 1.0, color=GREY, ha="left", va="center")
axd = A(CX + 19, BY + 28.5, 30, 18)
axd.axvline(0, color="#9E9E9E", lw=0.5, zorder=0.5)
for j, (labd, d, col, filled) in enumerate(DOCK):
    lo, hi = d["excess_boot95_ci"]
    axd.plot([lo, hi], [j, j], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    axd.plot([d["excess_over_local_flank"]], [j], "o", ms=3.4, color=col, mfc=col if filled else "white", mew=0.8,
             zorder=3)
    axd.text(-0.62, j, labd, ha="right", va="center", fontsize=SMALL - 0.6, clip_on=False)
axd.set_ylim(len(DOCK) - 0.4, -0.6)
axd.set_xlim(-0.45, 2.9)
axd.set_xticks([0, 1, 2])
axd.set_yticks([])
tidy(axd, left=False)
axd.set_xlabel("integration excess, ±36.5 bp", labelpad=1.2)
axd.text(0.75, 3.5, "development\nchromosomes", fontsize=SMALL - 1.4, color="#777777", ha="left", va="center",
         linespacing=1.05)
axd.text(DOCK[0][1]["excess_boot95_ci"][0] - 0.12, 1.0, f"cells {MINUS} naked\n+{m(DOCK_DIFF['excess_diff'])}",
         fontsize=SMALL - 1.2, color=DK(IN, 0.25), ha="right", va="center", linespacing=1.05)

# ---------------------------------------------------------------- (d) naked (6-4) photoproduct warning
RY = 135.0
L(2, RY, "d", "a map overlay can mislead")
axv = A(13, RY + 6, 24, 24)
axv.set_yscale("log")
axv.set_ylim(0.04, 110)
axv.set_xlim(-0.25, 1.25)
axv.axhline(GATE_R, color="#777777", lw=0.6, ls=(0, (2, 1.5)), zorder=0.5)
for labv, ra2, ra1, col, p_a2, ok in VAL:
    hero = labv.startswith("(6-4)")
    axv.plot([0, 1], [ra2, ra1], color=col, lw=1.3 if hero else 0.9, zorder=3 if hero else 2)
    axv.plot([0], [ra2], "o", ms=3.4, color=col, mfc=col if (p_a2 <= 0.05 and ra2 >= GATE_R) else "white", mew=0.8,
             zorder=4)
    axv.plot([1], [ra1], "o", ms=3.4, color=col, mfc=col if ok else "white", mew=0.8, zorder=4)
    axv.text(1.12, ra1, labv, fontsize=SMALL - 0.9, color=DK(col, 0.2) if col != INK else INK, ha="left",
             va="center", linespacing=1.05, clip_on=False, fontweight="bold" if hero else "normal")
axv.set_xticks([0, 1])
axv.set_xticklabels(["nucleosome\nmap", "map-free"])
axv.set_yticks([0.1, 1, 10, 100])
axv.set_yticklabels(["0.1", "1", "10", "100"])
axv.yaxis.set_minor_formatter(plt.NullFormatter())
tidy(axv)
axv.set_ylabel("10.3 bp power /\nneighbouring periods", labelpad=1.5)
axv.text(1.22, GATE_R * 1.12, "periodic", fontsize=SMALL - 1.6, color="#777777", ha="right", va="bottom")

# ---------------------------------------------------------------- (e) head-to-head
EX = 62.0
L(EX, RY, "e", "16 dinucleotides versus one channel")
axe = A(EX + 12, RY + 5, 42, 26)
LIM = (0.015, 40)
axe.set_xscale("log")
axe.set_yscale("log")
axe.set_xlim(*LIM)
axe.set_ylim(*LIM)
axe.add_patch(Rectangle((LIM[0], GATE_R), GATE_R - LIM[0], LIM[1] - GATE_R, fc=MAPFREE_L, ec="none", alpha=0.45,
                        zorder=0))
axe.plot(LIM, LIM, color="#BDBDBD", lw=0.5, zorder=0.6)
axe.axvline(GATE_R, color="#777777", lw=0.6, ls=(0, (2, 1.5)), zorder=0.7)
axe.axhline(GATE_R, color="#777777", lw=0.6, ls=(0, (2, 1.5)), zorder=0.7)
for p in PTS:
    col = fs.phase_color(p["phi"], selective=p["g12"])
    axe.plot([p["x"]], [p["y"]], p["mk"], ms=3.3 if p["mk"] != "p" else 3.9, color=col,
             mfc=col if p["g12"] else "white", mew=0.7, alpha=0.9, zorder=3, ls="none")
    if p["key"] in E_LABEL:
        t, xy, ha = E_LABEL[p["key"]]
        axe.annotate(t, (p["x"], p["y"]), xytext=xy, textcoords="data", fontsize=SMALL - 1.5,
                     color=GREY if not p["g12"] else DK(col, 0.25), ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color="#9A9A9A", lw=0.35, shrinkA=1.0, shrinkB=2.2))
axe.set_xticks([0.1, 1, 10])
axe.set_xticklabels(["0.1", "1", "10"])
axe.set_yticks([0.1, 1, 10])
axe.set_yticklabels(["0.1", "1", "10"])
axe.xaxis.set_minor_formatter(plt.NullFormatter())
axe.yaxis.set_minor_formatter(plt.NullFormatter())
tidy(axe)
axe.set_xlabel("single WW/SS channel", labelpad=1.5)
axe.set_ylabel("16-dinucleotide\nprojection", labelpad=1.5)
axe.text(0.018, 33, f"projection only: {N_ONLY12}", fontsize=SMALL - 1.0, color=MAPFREE, ha="left", va="top")
axe.text(37, 34, f"both: {N_BOTH}", fontsize=SMALL - 1.0, color=GREY, ha="right", va="top",
         bbox=dict(fc="white", ec="none", pad=0.6), zorder=2)
key = A(EX + 56, RY + 7, 12, 22, data=True)
seen = []
for p in PTS:
    if p["dom"] not in seen:
        seen.append(p["dom"])
        yk = 21 - 4.0 * (len(seen) - 1)
        key.plot([1.2], [yk], p["mk"], ms=3.0, color=GREY, mew=0, ls="none")
        key.text(3.0, yk, p["dom"].replace(" ", "\n", 1) if len(p["dom"]) > 12 else p["dom"], fontsize=SMALL - 1.6,
                 color=GREY, ha="left", va="center", linespacing=0.95)

# ---------------------------------------------------------------- (f) germline phase dial
FX = 136.0
L(FX, RY, "f", "germline variants")
axf = A(FX + 7, RY + 5, 28, 28, polar=True)
axf.set_theta_zero_location("E")
RINGS = [0.42, 0.68, 0.94]
axf.set_ylim(0, 1.08)
axf.set_yticks(RINGS)
axf.set_yticklabels([])
axf.set_xticks(np.radians([0, 90, 180, 270]))
axf.set_xticklabels(["0°\nout", "", "in\n180°", ""], fontsize=TICK)
axf.tick_params(axis="x", pad=-1.5)
axf.grid(color=GRID, lw=0.5)
axf.spines["polar"].set_visible(False)
for k, ring, cpg in GERM_ROWS:
    r = KA[k]["A1"]["rank12"]
    col = OUT if cpg else IN
    lo, hi = r["phi_ci95_deg"]
    arc = np.radians(lo + np.linspace(0, fs.arc_width(lo, hi), 60))
    axf.plot(arc, np.full_like(arc, RINGS[ring]), color=col, lw=2.2, alpha=0.30, solid_capstyle="butt", zorder=2)
    axf.plot([math.radians(r["phi_pred_deg"])], [RINGS[ring]], "s" if cpg else "o", ms=3.4, color=col, mew=0,
             zorder=3, ls="none")
for rr, t in zip(RINGS, ("singletons", "rare", "common")):
    axf.text(math.radians(90), rr, t, fontsize=SMALL - 1.8, color="#777777", ha="center", va="center",
             bbox=dict(fc="white", ec="none", pad=0.25))
FT(FX + 3, RY + 35.5, "● non-CpG", fontsize=SMALL - 1.0, color=DK(IN, 0.2), ha="left", va="center")
FT(FX + 3, RY + 38.2, "■ CpG", fontsize=SMALL - 1.0, color=DK(OUT, 0.2), ha="left", va="center")
FT(FX + 42, RY + 35.5, f"HeLa map: {pfmt(GD['p_FWER'])}", fontsize=SMALL - 1.0, color=GREY, ha="right",
   va="center")
FT(FX + 42, RY + 38.2, f"map-free: {pfmt(GERM['vault_a1_p_FWER'])}", fontsize=SMALL - 1.0, color=MAPFREE,
   ha="right", va="center")

# ---------------------------------------------------------------- legend + save
fs.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_MM * MM - 0.01)
fs.save(fig, "fig2_pandomain_rotational")
