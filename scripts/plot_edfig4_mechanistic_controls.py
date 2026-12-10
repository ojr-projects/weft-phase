"""Extended Data Fig. 4 — Mechanistic contrasts, artifacts and negative controls (four wide tracks).

None of these curves comes from the locked test set; every track names its chromosome set on the canvas.
A black dashed line is drawn only where two curves share a phase and come from the same chromosome set.

Deterministic; reads only committed artifacts:
  results/sandbox_v05_track4_atlas.json   (development set: (6-4)PP, NHF1 CPD 0 h / 24 h, TOP2, SPO11)
  results/audit2_valdev_track4.json       (validation holdout: naked (6-4)PP recurrence)
  results/sandbox_v04_pioneer_tfs.json    (development set: transcription-factor bound / unbound curves)
Raw bound profile reconstructed exactly as pilot/sandbox_v04_pioneer_tfs.py L739-740:
  r_bu = r_b / r_u renormalised to mean 1  =>  r_b = (r_bu * r_u) / mean(r_bu * r_u).
Writes figures/edfig4_mechanistic_controls.{png,pdf}.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figstyle_phase as S

S.setup()
v5 = S.load("sandbox_v05_track4_atlas.json")
v2 = S.load("audit2_valdev_track4.json")
tf = S.load("sandbox_v04_pioneer_tfs.json")
assert v5["split"].startswith("DEV_ONLY") and tf["split"].startswith("DEV_ONLY")
assert v2["split"] == "VAL_DEV_ONLY"

A = v5["arms"]


def a2(arm: str) -> dict:
    return A[arm]["A2_chem_overlay"]


def a1r12(arm: str) -> float:
    return A[arm]["A1_mapfree_mouseMC"]["rank12"]["R_nb"]


def curve(src: dict, arm: str) -> tuple[np.ndarray, np.ndarray]:
    c = np.asarray(src[arm], float)
    return (S.T147 if len(c) == 147 else S.T146), c


# ---------------------------------------------------------------- fail-loud headline checks
nk, cl = a2("UV_64PP_NakedDNA_GSE98025"), a2("UV_64PP_Cellular_GSE98025")
nkv = v2["arms"]["UV_64PP_NakedDNA_GSE98025"]["A2_chem_overlay"]
assert (round(nk["R_nb_S1_mut"], 2), nk["p_FWER_shift_1000"]) == (14.47, 0.001)
assert (round(cl["R_nb_S1_mut"], 2), round(cl["p_FWER_shift_1000"], 3)) == (0.21, 0.052)
assert (round(nkv["R_nb_S1_mut"], 2), round(nkv["phi_rate_deg"], 1), round(nkv["approx_rel_rate_amp_f0"], 4),
        nkv["p_FWER_shift_1000"]) == (11.25, -176.1, 0.0457, 0.001)
nkv_a1 = v2["arms"]["UV_64PP_NakedDNA_GSE98025"]["A1_mapfree_mouseMC"]["rank12"]
assert (round(nkv_a1["R_nb"], 2), round(nkv_a1["p_FWER_mb_flip_1000"], 3)) == (0.18, 0.091)
h0, h24 = a2("UV_CPD_0h_NHF1_GSE98025"), a2("UV_CPD_24h_NHF1_GSE98025")
assert (h0["approx_rel_rate_amp_f0"], round(h0["R_nb_S1_mut"], 2), h0["p_FWER_shift_1000"]) == (0.0175, 2.66, 0.001)
assert (h24["approx_rel_rate_amp_f0"], round(h24["R_nb_S1_mut"], 2), round(h24["p_FWER_shift_1000"], 3)) == \
    (0.0032, 0.51, 0.099)
assert (a1r12("UV_CPD_0h_NHF1_GSE98025"), a1r12("UV_CPD_24h_NHF1_GSE98025")) == (3.309, 2.542)
t2, sp = a2("TOP2_CCseq_VP16_RPE1"), a2("SPO11_Meiotic_DSB_Mouse")
assert round(t2["R_nb_S1_mut"], 2) == 0.28 and a1r12("SPO11_Meiotic_DSB_Mouse") == 0.46
assert round(sp["R_nb_S1_mut"], 2) == 1.21
ss = tf["summary_steer26"]
assert (ss["n_tfs_tested"], ss["n_a2_hits"], ss["n_tfs_passing_both_a1_and_a2"]) == (20, 3, 0)
ct = tf["arms"]["CTCF"]["A2_HeLa_chem_shiftm1"]
tp = tf["arms"]["TP53"]["A2_HeLa_chem_shiftm1"]
pfv = tf["arms"]["PFV_Cellular_WT_PosCtrl"]["A2_HeLa_chem_shiftm1"]
assert (ct["R_nb_Bound_over_Unbound"], tp["R_nb_Bound_over_Unbound"], pfv["R_nb_Bound_over_Unbound"]) == \
    (0.253, 0.486, 3.272)
ct_dphi = abs(ct["phi_raw_bound_deg"] - ct["phi_raw_unbound_deg"])
tp_dphi = abs(tp["phi_raw_bound_deg"] - tp["phi_raw_unbound_deg"])
assert round(ct_dphi, 1) == 3.3 and round(tp_dphi, 1) == 1.0

# raw bound profile, reconstructed (L739-740)
bu = np.asarray(tf["plot_curves_bu"]["CTCF"], float)
u = np.asarray(tf["plot_curves_u"]["CTCF"], float)
rb = bu * u / np.mean(bu * u)
xtf = S.T147 if len(bu) == 147 else S.T146

# ---------------------------------------------------------------- tracks
DEV, VAL = "development set (chromosomes 1, 3, 5 … 22)", "validation holdout"
OUT_D, OUT_L = "#8F3B00", "#F0A15E"
IN_D, IN_L = "#003F6B", "#6FB0DC"
TRACKS = [
    ("a", "Naked-DNA artifact: (6-4) photoproducts gain a 10.3-bp component without histones",
     "development set; dotted curve: validation set",
     [(curve(v5["plot_curves"], "UV_64PP_NakedDNA_GSE98025"), S.IN, 1.1, "-",
       f"naked DNA, development  R = {nk['R_nb_S1_mut']:.2f}, P ≤ 0.001"),
      (curve(v2["plot_curves"], "UV_64PP_NakedDNA_GSE98025"), IN_D, 0.9, (0, (1.2, 1.0)),
       f"naked DNA, validation set  R = {nkv['R_nb_S1_mut']:.2f}, P ≤ 0.001"),
      (curve(v5["plot_curves"], "UV_64PP_Cellular_GSE98025"), S.NAKED, 1.1, "-",
       f"cells, development  R = {cl['R_nb_S1_mut']:.2f}, P = {cl['p_FWER_shift_1000']:.3f}")], None),
    ("b", "Repair damps the small 10.3-bp CPD component: NHF1 0 h versus 24 h", "development set; one sample per time point",
     [(curve(v5["plot_curves"], "UV_CPD_0h_NHF1_GSE98025"), S.OUT, 1.1, "-",
       f"0 h  amp. {h0['approx_rel_rate_amp_f0']:.4f}, R = {h0['R_nb_S1_mut']:.2f}, P ≤ 0.001"),
      (curve(v5["plot_curves"], "UV_CPD_24h_NHF1_GSE98025"), S.NAKED, 1.1, "-",
       f"24 h  amp. {h24['approx_rel_rate_amp_f0']:.4f}, R = {h24['R_nb_S1_mut']:.2f}, "
       f"P = {h24['p_FWER_shift_1000']:.3f}")], None),
    ("c", "Double-strand breaks follow nucleosome shape, not the 10.3-bp helical turn", "development set",
     [(curve(v5["plot_curves"], "TOP2_CCseq_VP16_RPE1"), S.INK, 1.1, "-",
       f"TOP2 breaks, etoposide, human RPE-1  R = {t2['R_nb_S1_mut']:.2f}"),
      (curve(v5["plot_curves"], "SPO11_Meiotic_DSB_Mouse"), S.CTRL, 1.3, "-",
       f"SPO11 meiotic breaks, mouse (mouse dyads)  R = {sp['R_nb_S1_mut']:.2f}; map-free R = "
       f"{a1r12('SPO11_Meiotic_DSB_Mouse'):.2f}")], None),
    ("d", "CTCF motif trap: bound-site periodicity is already present in unbound motifs", "development set",
     [((xtf, rb), IN_D, 1.0, "-",
       f"bound sites (raw)  {S.sg(ct['phi_raw_bound_deg'])}, R = {ct['R_nb_raw_bound']:.1f}"),
      ((xtf, u), IN_L, 1.0, "-",
       f"unbound matched motifs  {S.sg(ct['phi_raw_unbound_deg'])}, R = {ct['R_nb_raw_unbound_ctrl']:.1f}"),
      ((xtf, bu), S.NAKED, 1.5, "-",
       f"bound ÷ unbound  R = {ct['R_nb_Bound_over_Unbound']:.2f}, flat")], (rb, u)),
]
YLIM = {"c": (0.40, 1.62)}

LEG_TITLE = ("Extended Data Fig. 4 | Controls that explain what a rotational wave does and does not prove.")
LEG = [
    "Curves are relative event rates around nucleosome dyads (1 = local sequence expectation) at every position "
    "from −73 to +73 bp. None comes from the test set; the chromosome set is named above each track. "
    "Human arms use the symmetry-corrected HeLa chemical dyad map; mouse SPO11 uses the mouse embryonic stem "
    "cell chemical map. Faint vertical lines mark minor-groove-out positions.",
    f"a) All three curves share a broad hill over the nucleosome, but (6-4) photoproducts made in naked, "
    f"histone-free DNA add a statistically strong inward-phase 10.3-bp component on the development set "
    f"(amp. {nk['approx_rel_rate_amp_f0']:.3f}, R = {nk['R_nb_S1_mut']:.2f}) that recurs on the validation "
    f"set (dotted; R = {nkv['R_nb_S1_mut']:.2f}, phase {S.sg(nkv['phi_rate_deg'])}), whereas the same lesion "
    f"in living cells lacks it (amp. {cl['approx_rel_rate_amp_f0']:.3f}, R = {cl['R_nb_S1_mut']:.2f}). The map-free estimator stays null on the naked lesions (validation R = "
    f"{nkv_a1['R_nb']:.2f}), so an unpaired dyad overlay can mislead without a naked-DNA control.",
    f"b) In NHF1 fibroblasts the broad hill remains, but the small outward-phase 10.3-bp CPD component at 0 h "
    f"(amp. {h0['approx_rel_rate_amp_f0']:.4f}) falls to {h24['approx_rel_rate_amp_f0']:.4f} 24 h later, "
    f"consistent with nucleotide excision repair; the map-free signal persists (R = {a1r12('UV_CPD_0h_NHF1_GSE98025'):.2f} to "
    f"{a1r12('UV_CPD_24h_NHF1_GSE98025'):.2f}). One sample per time point: descriptive only.",
    "c) Etoposide-induced TOP2 breaks rise toward linker DNA at the window edges and are depleted at the dyad, "
    "with jagged structure that is not a 10.3-bp wave; mouse meiotic SPO11 breaks show only weak, irregular "
    "modulation. Neither passes narrowband selectivity (R < 2).",
    f"d) Raw CTCF-bound sites (dark) carry a strong wave, but score-matched unbound CTCF motifs nearby (light) "
    f"carry the same wave within {ct_dphi:.1f}° (dashed: their mean). Dividing bound by unbound leaves a flat "
    f"ratio (grey) outside the shaded ±15 bp motif core, which is masked for the bound-over-unbound test. TP53 behaves the same way (phase difference {tp_dphi:.1f}°, ratio R = "
    f"{tp['R_nb_Bound_over_Unbound']:.2f}), whereas foamy-virus integration passed through the identical test "
    f"keeps its wave (R = {pfv['R_nb_Bound_over_Unbound']:.2f}). Only {ss['n_a2_hits']} of {ss['n_tfs_tested']} "
    "factors passed the bound-over-unbound test on the development set and 0 of 5 replicated on the validation "
    "set; low power for some factors means no general negative claim is made.",
]

# ---------------------------------------------------------------- canvas
TRK_H, HDR, GAP = 1.05, 0.36, 0.08
TOP, XLAB = 0.06, 0.40
PANEL_H = TOP + len(TRACKS) * (HDR + TRK_H + GAP) + XLAB
leg_h = S.legend_height(LEG_TITLE, LEG)
H = PANEL_H + leg_h
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
X0, X1 = 0.55, S.FIG_W - 0.10

y = TOP
for i, (let, title, split, curves, pair) in enumerate(TRACKS):
    S.letter(fig, H, 0.06, y + 0.13, let, title)
    fig.text((X1) / S.FIG_W, 1 - (y + 0.13) / H, split, ha="right", va="baseline", fontsize=S.SMALL - 0.4,
             color="#333333", bbox=dict(boxstyle="round,pad=0.25", fc="#F1F1F1", ec="#BBBBBB", lw=0.5))
    ax = fig.add_axes([X0 / S.FIG_W, (H - y - HDR - TRK_H) / H, (X1 - X0) / S.FIG_W, TRK_H / H])
    for k in range(-7, 8):
        if abs(10.3 * k) <= 73:
            ax.axvline(10.3 * k, color=S.OUT_L, lw=0.45, alpha=0.55, zorder=0)
    ax.axhline(1.0, color="#BBBBBB", lw=0.5, zorder=0)
    handles = []
    lo, hi = np.inf, -np.inf
    for (x, c), col, lw, ls, text in curves:
        ax.plot(x, c, color=col, lw=lw, ls=ls, zorder=2)
        handles.append(Line2D([], [], color=col, lw=1.4, ls=ls, label=text))
        lo, hi = min(lo, c.min()), max(hi, c.max())
    if pair is not None:
        ax.axvspan(-15, 15, color="#EDEDED", lw=0, zorder=0)
        ax.text(0, 0.97, "masked motif core", transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=S.SMALL - 1.0, color="#666666")
        ax.plot(xtf, np.mean(pair, axis=0), color="black", lw=0.9, ls=(0, (3.2, 1.6)), zorder=3)
        handles.append(Line2D([], [], color="black", lw=0.9, ls=(0, (3.2, 1.6)), label="bound/unbound pair mean"))
    pad = 0.06 * (hi - lo)
    ax.set_ylim(*YLIM.get(let, (lo - pad, hi + pad)))
    ax.set_xlim(-73, 73)
    ax.set_xticks([-73, -60, -40, -20, 0, 20, 40, 60, 73])
    if i < len(TRACKS) - 1:
        ax.set_xticklabels([])
    else:
        ax.set_xticklabels(["−73", "−60", "−40", "−20", "0", "+20", "+40", "+60", "+73"])
        ax.set_xlabel("distance from chemical nucleosome dyad (bp)")
    ax.set_ylabel("relative rate", fontsize=S.SMALL)
    ax.tick_params(labelsize=S.TICK - 0.6)
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=len(handles),
              fontsize=S.SMALL - 1.0, frameon=False, handlelength=1.8, columnspacing=1.0, borderaxespad=0.05,
              handletextpad=0.4)
    y += HDR + TRK_H + GAP

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "edfig4_mechanistic_controls")
