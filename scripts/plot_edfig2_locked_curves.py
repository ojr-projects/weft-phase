"""Extended Data Fig. 2 — Held-out test-set dyad-centred phase comparisons (six wide tracks).

Every curve is a held-out test-set physical overlay on the symmetry-corrected (−1 bp) human HeLa chemical
dyad map; no development-set or validation-holdout curve is drawn. A black dashed line is the pointwise
mean of each same-phase pair or group; the antiphase pair in track a carries no mean.

Deterministic; reads only committed artefacts:
  results/audit3_vault_track1.json   (somatic signatures)
  results/audit3_vault_track2.json   (PFV, MLV integration)
  results/audit3_vault_track4.json   (UV CPD, plasma cfDNA donors, 1000 Genomes rare non-CpG)
  results/audit3_vault_summary.json  (headline phase / amplitude / R / P per arm)
Writes figures/edfig2_locked_curves.{png,pdf}.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figstyle_phase as S

S.setup()
t1 = S.load("audit3_vault_track1.json")
t2 = S.load("audit3_vault_track2.json")
t4 = S.load("audit3_vault_track4.json")
sm = S.load("audit3_vault_summary.json")
for t in (t1, t2, t4):
    assert "VAULT" in str(t["split"]).upper(), t["split"]  # held-out test set only

PC = {**t1["plot_curves"], **t2["plot_curves"], **t4["plot_curves"]}
ROW = {r["arm"]: r for r in sm["physical_a2_arms"] + sm["ojr_extension_cfdna_donors"]}
GL = sm["separate_germline_a1_only_arm"]
PFV = ROW["PFV_Cellular_WT_vs_NakedDNA"]
UVC = ROW["UV_CPD_Cellular_vs_NakedDNA_GSE119249"]


def stats(arm: str) -> tuple[float, float, float, float | None]:
    r = ROW[arm]
    return r["vault_phi_deg"], r["vault_amp_f0"], r["vault_R_nb"], r.get("vault_p_FWER")


def grid(arm: str) -> tuple[np.ndarray, np.ndarray]:
    c = np.asarray(PC[arm], float)
    if len(c) == 147:
        return S.T147, c
    assert len(c) == 146
    return S.T146, c


def on146(arm: str) -> np.ndarray:
    """Curve on the half-integer 146-point grid (147-point curves linearly interpolated) for group means."""
    x, c = grid(arm)
    return c if len(c) == 146 else np.interp(S.T146, x, c)


# ---------------------------------------------------------------- fail-loud headline checks
phi7a, amp7a, R7a, p7a = stats("SBS7a")
phi17a, amp17a, R17a, _ = stats("SBS17a")
phi17b, amp17b, R17b, _ = stats("SBS17b")
phi1, amp1, R1, _ = stats("SBS1")
phi7d, amp7d, R7d, _ = stats("SBS7d")
phi7c, amp7c, R7c, _ = stats("SBS7c")
phimlv, ampmlv, Rmlv, _ = stats("MLV_K562_WT")
assert (round(phi7a, 2), round(amp7a, 3)) == (1.74, 0.162)
assert (round(phi17b, 2), round(amp17b, 3)) == (179.99, 0.385) and abs(180 - phi17b) <= 0.01
assert (round(phi17a, 2), round(amp17a, 3)) == (178.75, 0.378)
assert (round(phi1, 2), round(phi7d, 1), round(phi7c, 2)) == (6.49, -2.6, 11.56)
assert (round(PFV["vault_phi_deg"], 2), round(PFV["vault_amp_f0"], 3), PFV["vault_a2_n"]) == (179.24, 0.305, 6497)
assert (round(phimlv, 1), round(ampmlv, 3), ROW["MLV_K562_WT"]["vault_a2_n"]) == (-174.8, 0.216, 5606)
assert (round(UVC["vault_phi_deg"], 2), round(UVC["vault_amp_f0"], 3)) == (3.09, 0.078)
DON = [("IH02", "cfDNA_Short_100_150_5pEnd"), ("IH01", "cfDNA_IH01_Short_100_150_5pEnd"),
       ("BH01", "cfDNA_BH01_Short_100_150_5pEnd")]
don = {n: stats(a) for n, a in DON}
assert [round(don[n][1], 3) for n, _ in DON] == [0.076, 0.122, 0.134]
don_phi = [don[n][0] for n, _ in DON]
assert max(don_phi) - min(don_phi) <= 3.6 and all(don[n][3] == 0.001 for n, _ in DON)
gd = GL["vault_a2_HeLa_descriptive"]
g_a2 = t4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A2_chem_overlay"]
pw = S.load("sandbox_v07_null_and_power_audit.json")["A2_injected_10p3bp_power_curves"]
pw = pw["amp=0.02"]["N=50000"]["power_joint_all4"]
assert (gd["R_nb"], round(gd["p_FWER"], 3), GL["vault_a1_R_nb"]) == (1.21, 0.333, 4.282)
assert all(stats(a)[3] == 0.001 for a in ("SBS7a", "SBS7d", "SBS7c", "SBS17a", "SBS17b", "SBS1", "MLV_K562_WT"))
assert PFV["vault_p_FWER_cell_shift"] == 0.001 and UVC["vault_p_FWER_cell_shift"] == 0.001


def lab(name: str, phi: float, amp: float, R: float) -> str:
    return f"{name}  {S.sg(phi)}, amp. {amp:.3f}, R = {R:.1f}"


# ---------------------------------------------------------------- tracks
OUT_D, OUT_M, OUT_L = "#8F3B00", S.OUT, "#F0A15E"
IN_D, IN_M, IN_L = "#003F6B", S.IN, "#6FB0DC"
TRACKS = [
    ("a", "UV melanoma (SBS7a) versus SBS17b: opposite phases, cancelling peaks", "", False,
     [("SBS7a", OUT_M, 1.1, lab("SBS7a", phi7a, amp7a, R7a)),
      ("SBS17b", IN_M, 1.1, lab("SBS17b", phi17b, amp17b, R17b))]),
    ("b", "Three UV signatures in lock-step (minor groove out)", "group mean", True,
     [("SBS7a", OUT_M, 1.0, lab("SBS7a", phi7a, amp7a, R7a)),
      ("SBS7d", OUT_D, 0.8, lab("SBS7d", phi7d, amp7d, R7d)),
      ("SBS7c", OUT_L, 0.8, lab("SBS7c", phi7c, amp7c, R7c))]),
    ("c", "SBS17a and SBS17b: twin waves (minor groove in)", "pair mean", True,
     [("SBS17a", IN_L, 1.0, lab("SBS17a", phi17a, amp17a, R17a)),
      ("SBS17b", IN_D, 1.0, lab("SBS17b", phi17b, amp17b, R17b))]),
    ("d", "UV photolesions, UV melanoma mutations and SBS1 peak together", "group mean", True,
     [("UV_CPD_Cellular_GSE119249", OUT_D, 1.0,
       lab("UV CPD, A375 cells", UVC["vault_phi_deg"], UVC["vault_amp_f0"], UVC["vault_R_nb"])),
      ("SBS7a", OUT_M, 0.9, lab("SBS7a", phi7a, amp7a, R7a)),
      ("SBS1", OUT_L, 0.9, lab("SBS1", phi1, amp1, R1))]),
    ("e", "Two retroviruses share the inward phase; only PFV docks at ±36.5 bp", "pair mean", True,
     [("PFV_Cellular_WT_hg38", IN_D, 1.0,
       lab("PFV, cells", PFV["vault_phi_deg"], PFV["vault_amp_f0"], PFV["vault_R_nb"])),
      ("MLV_K562_WT", IN_L, 1.0, lab("MLV, K562 cells", phimlv, ampmlv, Rmlv))]),
    ("f", "Plasma cell-free DNA (three healthy donors) versus germline variants on the somatic map",
     "three-donor mean", True,
     [("Germline_1000G_Rare_AC2_5_nonCpG", S.NAKED, 1.1,
       f"germline (1000 Genomes rare non-CpG)  R = {gd['R_nb']:.2f}, P = {gd['p_FWER']:.3f}"),
      ("cfDNA_Short_100_150_5pEnd", OUT_D, 0.8, lab("IH02", *don["IH02"][:3])),
      ("cfDNA_IH01_Short_100_150_5pEnd", OUT_M, 0.8, lab("IH01", *don["IH01"][:3])),
      ("cfDNA_BH01_Short_100_150_5pEnd", OUT_L, 0.8, lab("BH01", *don["BH01"][:3]))]),
]
MEAN_OF = {"f": ["cfDNA_Short_100_150_5pEnd", "cfDNA_IH01_Short_100_150_5pEnd", "cfDNA_BH01_Short_100_150_5pEnd"]}

# ---------------------------------------------------------------- legend text
LEG_TITLE = ("Extended Data Fig. 2 | Every held-out rotational comparison, drawn in full across the nucleosome.")
LEG = [
    "Each track shows event rates relative to the local sequence expectation (1 = no preference) at every "
    "position from −73 to +73 bp around 612,876 human HeLa chemical nucleosome dyads, using only the five "
    "held-out test chromosomes (2, 8, 10, 16 and 20). Faint vertical lines mark positions where the minor "
    "groove faces outward (0, ±10.3, ±20.6 bp …); a black dashed line is the point-by-point mean of curves that "
    "share a phase. Phase, amplitude (amp.) and narrowband selectivity R are given above each track; all P ≤ 0.001 "
    "(1,000 draws) unless stated.",
    "a) UV melanoma signature SBS7a peaks where SBS17b dips, and vice versa, across all 14 helical turns: the "
    "two are half a turn apart to within their 95% intervals, so no mean is drawn.",
    "b) The three UV signatures SBS7a, SBS7d and SBS7c rise and fall together; their mean keeps the full wave.",
    "c) SBS17a and SBS17b, whose causes remain uncertain, form near-identical inward-facing waves.",
    "d) Direct UV photolesions (cyclobutane pyrimidine dimers, CPD) in A375 cells, UV melanoma mutations (SBS7a) "
    "and clock-like 5-methylcytosine deamination (SBS1) peak at the same positions.",
    f"e) Foamy virus (PFV, {PFV['vault_a2_n']:,} in-window sites) and murine leukaemia virus (MLV, "
    f"{ROW['MLV_K562_WT']['vault_a2_n']:,} sites) both integrate where the minor groove faces inward; only PFV "
    "adds the two tall spikes at ±36.5 bp where its intasome grips the nucleosome. These are cells-only curves; "
    "the paired naked-DNA control is in Fig. 3.",
    f"f) Short plasma cell-free DNA fragment ends from three healthy donors align within "
    f"{max(don_phi) - min(don_phi):.1f}° in phase, although amplitude varies 1.8-fold; "
    "Fig. 5 extends this to 294 plasma libraries. Rare non-CpG germline variants from the 1000 "
    "Genomes Project show no significant wave on this somatic HeLa map, but the test is underpowered: "
    f"amplitude {100 * g_a2['approx_rel_rate_amp_f0']:.1f}% (95% interval {100 * g_a2['approx_rel_rate_amp_boot95_ci'][0]:.1f}–"
    f"{100 * g_a2['approx_rel_rate_amp_boot95_ci'][1]:.1f}%) in {g_a2['n_in_window']:,} events, against about "
    f"{100 * pw:.0f}% power for a 2% signal at 50,000 (Extended Data Fig. 1a). The map-free estimator detects their "
    f"periodicity (R = {GL['vault_a1_R_nb']:.2f}; Fig. 4d).",
    "Except for the paired PFV and UV CPD contrasts (Fig. 3), these unpaired curves are consistent with, but do "
    "not by themselves prove, nucleosome rotational phasing.",
]

# ---------------------------------------------------------------- canvas
TRK_H, HDR, GAP = 0.86, 0.36, 0.08
TOP, XLAB = 0.06, 0.40
PANEL_H = TOP + len(TRACKS) * (HDR + TRK_H + GAP) + 0.13 + XLAB
leg_h = S.legend_height(LEG_TITLE, LEG)
H = PANEL_H + leg_h
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
X0, X1 = 0.55, S.FIG_W - 0.10

y = TOP
for i, (let, title, mean_lbl, draw_mean, curves) in enumerate(TRACKS):
    hdr = HDR + (0.13 if let == "f" else 0.0)
    S.letter(fig, H, 0.06, y + 0.13, let, title)
    ax = fig.add_axes([X0 / S.FIG_W, (H - y - hdr - TRK_H) / H, (X1 - X0) / S.FIG_W, TRK_H / H])
    for k in range(-7, 8):
        if abs(10.3 * k) <= 73:
            ax.axvline(10.3 * k, color=S.OUT_L, lw=0.45, alpha=0.55, zorder=0)
    ax.axhline(1.0, color="#BBBBBB", lw=0.5, zorder=0)
    handles = []
    lo, hi = np.inf, -np.inf
    for arm, col, lw, text in curves:
        x, c = grid(arm)
        ax.plot(x, c, color=col, lw=lw, zorder=2)
        handles.append(Line2D([], [], color=col, lw=1.4, label=text))
        lo, hi = min(lo, c.min()), max(hi, c.max())
    if draw_mean:
        arms = MEAN_OF.get(let, [a for a, *_ in curves])
        m = np.mean([on146(a) for a in arms], axis=0)
        ax.plot(S.T146, m, color="black", lw=0.9, ls=(0, (3.2, 1.6)), zorder=3)
        handles.append(Line2D([], [], color="black", lw=0.9, ls=(0, (3.2, 1.6)), label=mean_lbl))
    if let == "e":
        for xs in (-36.5, 36.5):
            ax.axvspan(xs - 1.5, xs + 1.5, color=S.IN_L, alpha=0.25, lw=0, zorder=0)
    pad = 0.06 * (hi - lo)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlim(-73, 73)
    ax.set_xticks([-73, -60, -40, -20, 0, 20, 40, 60, 73])
    if i < len(TRACKS) - 1:
        ax.set_xticklabels([])
    else:
        ax.set_xticklabels(["−73", "−60", "−40", "−20", "0", "+20", "+40", "+60", "+73"])
        ax.set_xlabel("distance from human HeLa chemical nucleosome dyad (bp)")
    ax.set_ylabel("relative rate", fontsize=S.SMALL)
    ax.tick_params(labelsize=S.TICK - 0.6)
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3 if len(handles) > 4 else len(handles),
              fontsize=S.SMALL - 1.0, frameon=False, handlelength=1.6, columnspacing=1.0, borderaxespad=0.05,
              handletextpad=0.4)
    y += hdr + TRK_H + GAP

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "edfig2_locked_curves")
