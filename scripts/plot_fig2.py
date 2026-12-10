"""Figure 2 — Shape-of-the-data panorama across four biological systems, cross-split / cross-species
phase concordance, the discovery-to-confirmation funnel, and the transcription-factor self-periodicity trap.

Deterministic; reads only committed artifacts:
  results/sandbox_v01_pancancer_atlas.json, results/sandbox_v03_retroviral_causal.json,
  results/sandbox_v04_pioneer_tfs.json, results/sandbox_v05_track4_atlas.json   (development set)
  results/audit2_valdev_summary.json                                           (validation holdout)
  results/audit3_vault_summary.json, results/audit3_vault_track{1,2,4}.json    (locked test set)
Writes figures/fig2_panorama.{png,pdf}.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figstyle_phase as S

S.setup()

v01 = S.load("sandbox_v01_pancancer_atlas.json")
v03 = S.load("sandbox_v03_retroviral_causal.json")
v04 = S.load("sandbox_v04_pioneer_tfs.json")
v05 = S.load("sandbox_v05_track4_atlas.json")
a2s = S.load("audit2_valdev_summary.json")
a3s = S.load("audit3_vault_summary.json")
vt = {1: S.load("audit3_vault_track1.json"), 2: S.load("audit3_vault_track2.json"),
      4: S.load("audit3_vault_track4.json")}

SYS = {
    "cancer": ("Cancer mutational signatures", "o"),
    "integ": ("Retroviral / transposon integration", "^"),
    "damage": ("DNA damage, breaks, plasma DNA, germline", "s"),
    "tf": ("Transcription-factor binding sites", "D"),
}

# ------------------------------------------------------------------ development-set landscape
dev = []  # dict(name, sys, phi, R, p, n)
for n, a in v01["arms"].items():
    b = a["A2_HeLa_chem_shiftm1"]
    dev.append(dict(name=n, sys="cancer", phi=b["phi_rate_deg"], R=b["R_nb_S1_mut"],
                    p=b["p_FWER_block_shift_1000"], n=a["n_mut_dev_thinned"]))
for n, a in v03["arms"].items():
    b = a["A2_HeLa_chem_shiftm1"]
    dev.append(dict(name=n, sys="integ", phi=b["phi_rate_deg"], R=b["R_nb_S1_mut"], p=b["p_FWER_shift_1000"],
                    n=b["n_in_window"]))
empty_t4 = []
for n, a in v05["arms"].items():
    b = a["A2_chem_overlay"]
    if b.get("n_in_window", 0) == 0:
        assert a["counts"]["n_thinned_200bp"] == 0
        empty_t4.append(n)
        continue
    dev.append(dict(name=n, sys="damage", phi=b["phi_rate_deg"], R=b["R_nb_S1_mut"], p=b["p_FWER_shift_1000"],
                    n=b["n_in_window"]))
tf_rows = []
for n, a in v04["arms"].items():
    b = a["A2_HeLa_chem_shiftm1"]
    if a["role"] == "PosCtrl":
        continue
    dev.append(dict(name=n, sys="tf", phi=b["phi_rate_BU_deg"], R=b["R_nb_Bound_over_Unbound"],
                    p=b["p_FWER_mb_swap_1000_BU"], n=b["n_bound_in_win"]))
for n, a in v04["arms"].items():
    tf_rows.append((n, a["role"], a["A2_HeLa_chem_shiftm1"]))
n_sys = {k: sum(d["sys"] == k for d in dev) for k in SYS}
assert n_sys == {"cancer": 19, "integ": 12, "damage": 15, "tf": 20}, n_sys
assert len(empty_t4) == 2 and len(v05["arms"]) == 17
s26 = v04["summary_steer26"]
assert s26["n_tfs_tested"] == 20 and s26["n_a2_hits"] == 3 and s26["n_tfs_passing_both_a1_and_a2"] == 0
assert sorted(s26["a2_hit_tfs"]) == sorted(n for n, r, b in tf_rows if r != "PosCtrl" and b["passes_joint_A2_gate"])

# ------------------------------------------------------------------ locked test set confirmations
VKEY = {  # summary arm -> (track, track-arm key, A2 key, development-atlas arm name)
    "SBS7a": (1, "SBS7a", "A2_HeLa_chem_shiftm1", "SBS7a"),
    "SBS7d": (1, "SBS7d", "A2_HeLa_chem_shiftm1", "SBS7d"),
    "SBS7c": (1, "SBS7c", "A2_HeLa_chem_shiftm1", "SBS7c"),
    "SBS1": (1, "SBS1", "A2_HeLa_chem_shiftm1", "SBS1"),
    "SBS17a": (1, "SBS17a", "A2_HeLa_chem_shiftm1", "SBS17a"),
    "SBS17b": (1, "SBS17b", "A2_HeLa_chem_shiftm1", "SBS17b"),
    "PFV_Cellular_WT_vs_NakedDNA": (2, "PFV_Cellular_WT_hg38", "A2_HeLa_chem_shiftm1", "PFV_Cellular_WT_hg38"),
    "MLV_K562_WT": (2, "MLV_K562_WT", "A2_HeLa_chem_shiftm1", "MLV_K562_WT"),
    "UV_CPD_Cellular_vs_NakedDNA_GSE119249": (4, "UV_CPD_Cellular_GSE119249", "A2_chem_overlay",
                                              "UV_CPD_Cellular_GSE119249"),
    "UV_CPD_GM12878_GSE98025": (4, "UV_CPD_GM12878_GSE98025", "A2_chem_overlay", "UV_CPD_GM12878_GSE98025"),
    "cfDNA_Short_100_150_5pEnd": (4, "cfDNA_Short_100_150_5pEnd", "A2_chem_overlay", "cfDNA_Short_100_150_5pEnd"),
    "cfDNA_IH01_Short_100_150_5pEnd": (4, "cfDNA_IH01_Short_100_150_5pEnd", "A2_chem_overlay", None),
    "cfDNA_BH01_Short_100_150_5pEnd": (4, "cfDNA_BH01_Short_100_150_5pEnd", "A2_chem_overlay", None),
}
NICE = {
    "SBS7a": "SBS7a (UV)", "SBS7d": "SBS7d (UV)", "SBS7c": "SBS7c (UV), secondary",
    "SBS1": "SBS1 (5mC deamination)", "SBS17a": "SBS17a (proposed oxidative)", "SBS17b": "SBS17b (proposed 5-FU/ROS)",
    "PFV_Cellular_WT_vs_NakedDNA": "PFV integration, cells", "MLV_K562_WT": "MLV integration, K562",
    "UV_CPD_Cellular_vs_NakedDNA_GSE119249": "UV CPD lesions, A375 cells",
    "UV_CPD_GM12878_GSE98025": "UV CPD lesions, GM12878",
    "cfDNA_Short_100_150_5pEnd": "plasma cfDNA ends, donor IH02",
    "cfDNA_IH01_Short_100_150_5pEnd": "plasma cfDNA ends, donor IH01",
    "cfDNA_BH01_Short_100_150_5pEnd": "plasma cfDNA ends, donor BH01",
}
conf = list(a3s["physical_a2_arms"]) + list(a3s["ojr_extension_cfdna_donors"])
assert sorted(r["arm"] for r in conf) == sorted(VKEY)
assert all(r["PASS_ALL_5"] for r in conf)
for r in conf:
    tr, key, a2k, devname = VKEY[r["arm"]]
    b = vt[tr]["arms"][key][a2k]
    assert abs(b["phi_rate_deg"] - r["vault_phi_deg"]) < 0.01, r["arm"]
    r["ci"] = b["phi_rate_boot95_ci_deg"]
    r["devname"] = devname
    r["nom"] = 0.0 if r["expected_sign"] == "OUT" else 180.0
    r["sys"] = "cancer" if tr == 1 else ("integ" if tr == 2 else "damage")
order = sorted([r for r in conf if r["expected_sign"] == "OUT"], key=lambda r: (r["devname"] is None, r["sys"])) + \
    sorted([r for r in conf if r["expected_sign"] == "IN"], key=lambda r: r["sys"])
for i, r in enumerate(order, 1):
    r["num"] = i
num_by_dev = {r["devname"]: r["num"] for r in order if r["devname"]}
# rows with no development-set estimate (the two additional plasma donors); numbered from the ordering, not typed
extra_rows = [r["num"] for r in order if r["devname"] is None]
assert sorted(r["arm"] for r in order if r["devname"] is None) == ["cfDNA_BH01_Short_100_150_5pEnd",
                                                                    "cfDNA_IH01_Short_100_150_5pEnd"]
# development-set share of autosomal sequence, recomputed from the locked split table
_sp = [ln.split("\t") for ln in (S.REPO / "splits/human_chrom_splits.tsv").read_text().strip().split("\n")[1:]]
dev_pct = 100 * sum(int(r[3]) for r in _sp if r[4] == "DEV") / sum(int(r[3]) for r in _sp)
n_dev_chr, n_chr = sum(r[4] == "DEV" for r in _sp), len(_sp)
assert abs(dev_pct - 51.15) < 0.01 and (n_dev_chr, n_chr) == (11, 22)
max_dphi = max(r["abs_dphi_vs_dev_deg"] for r in a3s["physical_a2_arms"])
amp_ratios = [r["amp_ratio_vault_over_dev"] for r in a3s["physical_a2_arms"] if r["group"] == "Tier1"]

# validation-holdout retirements (from the committed summary, not typed)
retired = [r["arm"] for r in a2s["tier1_arms"] + a2s["tier2_arms"] if r.get("PASS_ALL_5") is False]
retired_f2 = list(a2s["falsification_F2_track3_tfs"])
for d in dev:
    d["retired"] = d["name"] in retired or (d["sys"] == "tf" and d["name"] in retired_f2)
    d["sel"] = d["R"] >= 2.0 and d["p"] <= 0.05
    d["num"] = num_by_dev.get(d["name"])

# ------------------------------------------------------------------ funnel counts
def sys_of(arm: str) -> str:
    for d in dev:
        if d["name"] == arm:
            return d["sys"]
    special = {"SHL35_Docking_PFV_WT_vs_Naked": "integ", "PFV_Cellular_WT_vs_NakedDNA": "integ",
               "1000G_Rare_AC2_5_nonCpG_A1_M5": "damage", "UV_CPD_Cellular_vs_NakedDNA_GSE119249": "damage"}
    return special[arm]


val_arms = a2s["tier1_arms"] + a2s["tier2_arms"]
fun = {k: [n_sys[k] + (len(empty_t4) if k == "damage" else 0), 0, 0, 0] for k in SYS}
for r in val_arms:
    k = sys_of(r["arm"])
    fun[k][1] += 1
    passed = r.get("PASS_ALL_5")
    if passed is None:
        passed = r.get("PASS_PRE_REG_RULE", r.get("PASS_A1_ONLY_RULE", r.get("PASS")))
    fun[k][2] += bool(passed)
fun["tf"][1] = len(retired_f2)
fun["tf"][2] = 0
locked = [(sys_of(r["arm"]), True) for r in a3s["physical_a2_arms"]] + [("integ", a3s["shl35_docking_passed"]),
                                                                          ("damage", a3s["germline_a1_only_passed"])]
locked += [("damage", r["PASS_ALL_5"]) for r in a3s["ojr_extension_cfdna_donors"]]
for k, ok in locked:
    fun[k][3] += bool(ok)
assert sum(f[1] for k, f in fun.items() if k != "tf") == 21
assert a2s["tier1_pass_count"] == "10/12" and a2s["tier2_pass_count"] == "3/9"

# ------------------------------------------------------------------ legend
LEG_TITLE = ("Figure 2 | The whole rotational landscape of four human biological systems, and the arms that "
             "survived two sealed replications.")
LEG = [
    f"How to read this figure. (a) Every arm tested on the development set ({n_dev_chr} of {n_chr} human "
    f"autosomes, {dev_pct:.2f}% of autosomal sequence), "
    f"{len(dev)} in total, drawn on a compass of rotational phase measured on an independent human nucleosome map "
    "(HeLa chemical dyads). Angle = phase (top, 0° = minor groove out; bottom, 180° = minor groove in); distance from "
    "the centre = narrowband selectivity R (how much stronger the ~10.3-bp signal is than neighbouring periods; log "
    "scale; dashed circle R = 2). Symbol shape = biological system; filled vermilion/blue = selective (R ≥ 2 and "
    "P ≤ 0.05), open grey = not selective. Numbered black rings = arms later confirmed on the locked test set; "
    "small × = arms retired by the validation holdout. Transcription factors are plotted as bound-over-unbound "
    f"motif contrasts. Two germline arms with no events after filtering are not drawn ({len(empty_t4)} of 17 "
    "damage-system arms). The landscape is two-lobed: real signals pile up at 0° or 180°, controls scatter near "
    "the centre.",
    "(b) Phase of each confirmed arm on the development set (open grey), validation holdout (small grey) and locked "
    "test set (filled, with 95% bootstrap interval), plotted as the deviation from the expected orientation (0° or "
    "180°); the purple diamond is the blind prediction of the mouse-trained map-free template on the same "
    "locked-test events, using no human nucleosome map. Shading = the pre-registered ±30° tolerance. Largest "
    f"locked-test drift from the development estimate: {max_dphi:.2f}°. Causes in brackets follow the COSMIC catalogue; for SBS17a/b they are proposed only (oxidative damage by reactive oxygen species, ROS; 5-fluorouracil chemotherapy, 5-FU, for SBS17b) and unknown in most tumours. (c) Locked-test amplitude divided by the "
    f"development amplitude (physical overlay only; pre-registered window 0.5–2×; primary arms "
    f"{min(amp_ratios):.3f}–{max(amp_ratios):.3f}×). Map-free amplitudes are a different quantity on a different "
    f"scale and are not shown. The two additional plasma donors IH01 and BH01 (rows {extra_rows[0]}–{extra_rows[1]}) "
    "were never analysed on the development set; "
    "their reference is donor IH02.",
    "(d) Arms per system at each stage. Validation-holdout and locked-test counts include secondary arms; "
    "transcription-factor sites entered the holdout only as a falsification test (0 of 5 replicated) and were "
    "retired. Below: the four locked-test tallies, which are pre-registered separately and must not be pooled. "
    "(e) Bulk transcription-factor sites: raw bound-site periodicity (filled) is matched by local unbound copies "
    "of the same motif (phase difference at right), and collapses once the unbound motif is divided out (open). "
    f"{s26['n_a2_hits']} of {s26['n_tfs_tested']} pass the physical criterion on the development set, none passes "
    "both physical and map-free criteria, none replicated, and no negative boundary is claimed. Bottom row: PFV "
    "integration scored with the same two statistical functions (map-free scan and physical overlay) as a positive "
    "control; it skips the motif scoring and unbound-site matching, so it checks the statistics, not the whole "
    "pipeline.",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 6.22
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


def rad(R):
    return math.log10(max(R, 0.1)) + 1.0  # R = 0.1 -> 0, 1 -> 1, 10 -> 2, 100 -> 3


# ------------------------------------------------------------------ (a) polar panorama
L(0.05, 0.17, "a", f"All {len(dev)} development-set arms on one phase compass")
ax = fig.add_axes([0.42 / S.FIG_W, (H - 0.50 - 2.80) / H, 2.80 / S.FIG_W, 2.80 / H], projection="polar")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
rmax = rad(260)
ax.set_ylim(0, rmax)
ax.set_rticks([rad(x) for x in (0.3, 1, 2, 10, 100)])
ax.set_yticklabels(["0.3", "1", "2", "10", "100"], fontsize=S.SMALL - 0.8, color="#777777")
ax.set_rlabel_position(112)
ax.set_xticks(np.radians([0, 45, 90, 135, 180, 225, 270, 315]))
ax.set_xticklabels(["", "", "90°", "", "", "", "−90°", ""], fontsize=S.SMALL)
ax.grid(color=S.GRID, lw=0.5)
ax.spines["polar"].set_visible(False)
th_c = np.linspace(0, 2 * np.pi, 400)
ax.plot(th_c, np.full_like(th_c, rad(2.0)), color="#888888", lw=0.7, ls=(0, (3, 2)))
ax.fill_between(np.radians(np.linspace(-30, 30, 50)), 0, rmax, color=S.OUT, alpha=0.06, lw=0)
ax.fill_between(np.radians(np.linspace(150, 210, 50)), 0, rmax, color=S.IN, alpha=0.06, lw=0)
for d in sorted(dev, key=lambda d: d["sel"]):
    mk = SYS[d["sys"]][1]
    th, rr = math.radians(d["phi"]), rad(d["R"])
    sz = 9 + 5 * math.log10(max(d["n"], 100))
    if d["sel"]:
        ax.scatter([th], [rr], s=sz, marker=mk, c=S.phase_color(d["phi"]), edgecolors="white", linewidths=0.4,
                   zorder=3)
    else:
        ax.scatter([th], [rr], s=sz, marker=mk, facecolors="none", edgecolors="#9E9E9E", linewidths=0.6, zorder=2)
    if d["retired"]:
        ax.scatter([th], [rr], s=10, marker="x", c="#444444", linewidths=0.6, zorder=4)
    if d["num"]:
        ax.scatter([th], [rr], s=sz + 26, marker="o", facecolors="none", edgecolors=S.INK, linewidths=0.8, zorder=5)
numbered = [d for d in dev if d["num"]]
LBL = {}
for grp, (a0, a1) in (("OUT", (-40, 40)), ("IN", (148, 212))):
    pts = sorted([d for d in numbered if (abs(S.wrap_deg(d["phi"])) <= 90) == (grp == "OUT")],
                 key=lambda d: S.wrap_deg(d["phi"]) % 360 if grp == "IN" else S.wrap_deg(d["phi"]))
    for d, ang in zip(pts, np.linspace(a0, a1, len(pts))):
        LBL[d["num"]] = (ang, 3.66)
for d in numbered:
    tl, rl = LBL[d["num"]]
    ax.annotate(str(d["num"]), xy=(math.radians(d["phi"]), rad(d["R"])), xytext=(math.radians(tl), rl),
                fontsize=S.SMALL, ha="center", va="center", fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.4, shrinkA=1.5, shrinkB=2.5),
                annotation_clip=False)
ax.text(math.radians(232), rad(2.0) + 0.14, "R = 2", fontsize=S.SMALL - 0.8, color="#777777", ha="center")
hs = [Line2D([], [], marker=SYS[k][1], ls="none", mfc="#666666", mec="none", ms=4, label=SYS[k][0] + f" ({n_sys[k]})")
      for k in SYS]
hs += [Line2D([], [], marker="o", ls="none", mfc="none", mec=S.INK, ms=6, mew=0.8, label="confirmed on locked test set"),
       Line2D([], [], marker="x", ls="none", mec="#444444", ms=4, mew=0.7, label="retired by validation holdout")]
fig.text(1.82 / S.FIG_W, 1 - 0.36 / H, "0°  minor groove OUT", fontsize=S.SMALL, color=S.OUT, ha="center")
fig.text(1.82 / S.FIG_W, 1 - 3.62 / H, "180°  minor groove IN", fontsize=S.SMALL, color=S.IN, ha="center")
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.05 / S.FIG_W, 1 - 3.72 / H), fontsize=S.SMALL - 0.5,
           ncol=2, handletextpad=0.25, columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

# ------------------------------------------------------------------ (b) phase ladder + (c) amplitude
L(3.72, 0.17, "b", "Phase in three disjoint chromosome sets")
L(6.08, 0.17, "c", "Amplitude")
axb = ax_at(5.05, 0.40, 0.90, 3.0)
axc = ax_at(6.08, 0.40, 0.60, 3.0)
nrow = len(order)
ys = {}
y = 0.0
prev = None
for r in order:
    if prev is not None and r["expected_sign"] != prev:
        y += 0.7
    ys[r["arm"]] = y
    prev = r["expected_sign"]
    y += 1.0
ytop = y - 1.0
for axx in (axb, axc):
    axx.set_ylim(ytop + 0.6, -0.6)
    axx.set_yticks([])
    axx.spines["left"].set_visible(False)
axb.axvspan(-30, 30, color="#F3F3F3", lw=0)
axb.axvline(0, color="#BBBBBB", lw=0.6)
for r in order:
    yy = ys[r["arm"]]
    col = S.OUT if r["expected_sign"] == "OUT" else S.IN
    dv = S.wrap_deg(r["dev_phi_deg"] - r["nom"])
    axb.plot([dv], [yy], "o", ms=3.6, mfc="white", mec="#888888", mew=0.6, zorder=3)
    if r["valdev_phi_deg"] is not None:
        axb.plot([S.wrap_deg(r["valdev_phi_deg"] - r["nom"])], [yy], "o", ms=2.4, color="#9E9E9E", zorder=3)
    lo, hi = (S.wrap_deg(c - r["nom"]) for c in r["ci"])
    assert S.arc_width(r["ci"][0], r["ci"][1]) < 60
    axb.plot([lo, hi], [yy, yy], color=col, lw=1.2, solid_capstyle="butt", zorder=4)
    axb.plot([S.wrap_deg(r["vault_phi_deg"] - r["nom"])], [yy], "o", ms=4.2, color=col, zorder=5)
    axb.plot([S.wrap_deg(r["vault_a1_phi_deg"] - r["nom"])], [yy], "D", ms=3.0, color=S.MAPFREE, zorder=6)
    fig.text(3.72 / S.FIG_W, 1 - (0.40 + 3.0 * (yy + 0.6) / (ytop + 1.2)) / H,
             f"{r['num']:>2}  {NICE[r['arm']]}", fontsize=S.SMALL - 0.3, va="center", ha="left", color=col)
axb.set_xlim(-34, 34)
axb.set_xticks([-30, 0, 30])
axb.set_xticklabels(["−30°", "0", "+30°"])
axb.set_xlabel("deviation from\nexpected phase")
y_split = (ys[[r for r in order if r["expected_sign"] == "IN"][0]["arm"]] + ys[[r for r in order if r["expected_sign"] == "OUT"][-1]["arm"]]) / 2
for axx in (axb, axc):
    axx.axhline(y_split + 0.0, color=S.GRID, lw=0.6)
axb.text(33, -0.55, "minor groove OUT", fontsize=S.SMALL - 0.8, color=S.OUT, ha="right", va="bottom")
axb.text(33, y_split - 0.05, "minor groove IN", fontsize=S.SMALL - 0.8, color=S.IN, ha="right", va="bottom")
axc.axvspan(0.5, 2.0, color="#F3F3F3", lw=0)
axc.axvline(1.0, color="#BBBBBB", lw=0.6)
for r in order:
    yy = ys[r["arm"]]
    col = S.OUT if r["expected_sign"] == "OUT" else S.IN
    axc.plot([r["amp_ratio_vault_over_dev"]], [yy], "o", ms=4.0, color=col)
    axc.text(2.35, yy, f"{r['vault_amp_f0']:.3f}", fontsize=S.SMALL - 1.2, va="center", ha="left", color="#555555")
axc.set_xscale("log")
axc.set_xlim(0.42, 2.25)
axc.set_xticks([0.5, 1, 2])
axc.set_xticklabels(["0.5×", "1×", "2×"])
axc.xaxis.set_minor_formatter(plt.NullFormatter())
axc.set_xlabel("locked test /\ndevelopment")
axc.text(2.35, -0.75, "amp.", fontsize=S.SMALL - 1.2, ha="left", va="bottom", color="#555555")
hs = [Line2D([], [], marker="o", ls="none", mfc="white", mec="#888888", ms=3.6, label="development"),
      Line2D([], [], marker="o", ls="none", color="#9E9E9E", ms=2.4, label="validation"),
      Line2D([], [], marker="o", ls="-", color="#444444", ms=4, lw=1.0, label="locked test ±95% CI"),
      Line2D([], [], marker="D", ls="none", color=S.MAPFREE, ms=3.0, label="mouse map-free prediction")]
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(3.95 / S.FIG_W, 1 - 3.92 / H), ncol=2,
           fontsize=S.SMALL - 0.6, handletextpad=0.3, columnspacing=0.8, labelspacing=0.25, borderaxespad=0)

# ------------------------------------------------------------------ (d) funnel + four tallies
L(0.05, 4.26, "d", "Discovery to confirmation")
ax = ax_at(1.30, 4.62, 2.15, 0.78)
stages = ["development\nset", "validation\nholdout", "replicated", "confirmed,\nlocked test"]
keys = list(SYS)
for i, k in enumerate(keys):
    yy = len(keys) - 1 - i
    for j, v in enumerate(fun[k]):
        fc = S.INK if j == 3 and v > 0 else ("#DADADA" if v > 0 else "white")
        ax.scatter([j], [yy], s=10 + 6 * v, c=fc, edgecolors="#9E9E9E" if v == 0 else "none", linewidths=0.6)
        ax.text(j + 0.2, yy, str(v), fontsize=S.SMALL - 0.4, va="center", ha="left",
                color=S.INK if v else "#9E9E9E")
    fig.text(0.08 / S.FIG_W, 1 - (4.62 + 0.78 * (i + 0.5) / len(keys)) / H,
             {"cancer": "Cancer signatures", "integ": "Integration", "damage": "Damage, plasma, germline",
              "tf": "TF binding sites"}[k],
             fontsize=S.SMALL - 0.4, va="center")
ax.set_xlim(-0.4, 3.7)
ax.set_ylim(-0.6, len(keys) - 0.4)
ax.set_xticks(range(4))
ax.set_xticklabels(stages, fontsize=S.SMALL - 0.4)
ax.xaxis.tick_top()
ax.tick_params(axis="x", length=0, pad=1)
ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)
shl = a3s["shl35_docking_arm"]
germ = a3s["separate_germline_a1_only_arm"]
tallies = [
    ("primary arms", a3s["tier1_pass_count"], "physical overlay"),
    ("secondary arm SBS7c", a3s["tier2_a2_pass_count"],
     "+ ±36.5 bp docking: " + ("pass" if a3s["shl35_docking_passed"] else "fail")),
    ("germline variants", "1/1" if germ["PASS_A1_ONLY_RULE"] else "0/1", "sequence level only"),
    ("extra plasma donors", a3s["ojr_extension_cfdna_extra_pass_count"], "per-donor replication"),
]
for i, (lbl, val, sub) in enumerate(tallies):
    x0 = 0.08 + i * 0.87
    yb = 5.98
    fig.patches.append(plt.Rectangle((x0 / S.FIG_W, 1 - yb / H), 0.83 / S.FIG_W, 0.46 / H,
                                     transform=fig.transFigure, fc="#F3F3F3", ec="none"))
    fig.text((x0 + 0.05) / S.FIG_W, 1 - (yb - 0.36) / H, val, fontsize=S.AX + 1.5, fontweight="bold", va="center")
    fig.text((x0 + 0.05) / S.FIG_W, 1 - (yb - 0.19) / H, lbl, fontsize=S.SMALL - 1.3, va="center")
    fig.text((x0 + 0.05) / S.FIG_W, 1 - (yb - 0.075) / H, sub, fontsize=S.SMALL - 1.6, va="center", color="#555555")
fig.text(0.08 / S.FIG_W, 1 - 6.05 / H, "four locked-test tallies, kept separate (never pooled)",
         fontsize=S.SMALL - 0.8, style="italic", color="#555555", va="top")

# ------------------------------------------------------------------ (e) TF self-periodicity collapse
L(3.72, 4.26, "e", "Transcription-factor sites: motif self-periodicity")
ax = ax_at(4.55, 4.44, 1.62, 1.40)
tf_sorted = sorted([t for t in tf_rows if t[1] != "PosCtrl"], key=lambda t: -t[2]["R_nb_raw_bound"]) + \
    [t for t in tf_rows if t[1] == "PosCtrl"]
for i, (n, role, b) in enumerate(tf_sorted):
    yy = i
    rb, rbu = b["R_nb_raw_bound"], b["R_nb_Bound_over_Unbound"]
    col = S.phase_color(b["phi_raw_bound_deg"], rb >= 2)
    ax.plot([rb, rbu], [yy, yy], color="#CCCCCC", lw=0.7)
    ax.plot([rb], [yy], "o", ms=2.6, color=col)
    ax.plot([rbu], [yy], "o", ms=2.8, mfc="white", mec=S.INK if b["passes_joint_A2_gate"] else "#999999", mew=0.6)
    lbl = "PFV (positive control)" if role == "PosCtrl" else n
    ax.text(0.085, yy, lbl, fontsize=S.SMALL - 1.4, ha="right", va="center",
            color=S.INK if role != "PosCtrl" else S.IN)
    dphi = abs(S.wrap_deg(b["phi_raw_bound_deg"] - b["phi_raw_unbound_deg"]))
    if rb >= 2:
        ax.text(60, yy, f"{dphi:.0f}°", fontsize=S.SMALL - 1.4, ha="left", va="center", color="#555555")
ax.text(60, -1.4, "Δφ bound\nvs unbound", fontsize=S.SMALL - 1.6, ha="left", va="bottom", color="#555555")
ax.axvline(2.0, color="#999999", lw=0.6, ls=(0, (3, 2)))
ax.set_xscale("log")
ax.set_xlim(0.1, 55)
ax.set_ylim(len(tf_sorted) - 0.4, -0.8)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0.1, 1, 2, 10])
ax.set_xticklabels(["0.1", "1", "2", "10"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xlabel("narrowband selectivity R")
hs = [Line2D([], [], marker="o", ls="none", color="#777777", ms=2.8, label="raw bound"),
      Line2D([], [], marker="o", ls="none", mfc="white", mec="#777777", ms=2.8, label="bound ÷ unbound"),
      Line2D([], [], marker="o", ls="none", mfc="white", mec=S.INK, ms=2.8, mew=0.9, label="passes")]
ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.03, 0.42), fontsize=S.SMALL - 1.4, handletextpad=0.2,
          labelspacing=0.25, borderaxespad=0)

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "fig2_panorama")
