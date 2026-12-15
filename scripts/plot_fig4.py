"""Figure 4 — map-free translational core-versus-flank scoring and elongating RNA polymerase II phasing.

Deterministic. Every plotted value and every number printed on the canvas or in the legend is read
at run time from committed artefacts (no hand-typed results):

  investigations/structural_decomposition/results/
    corduroy_final_dev_benchmark.json          development chromosomes
    corduroy_endpoints_val_dev.json            frozen held-out validation chromosomes
    corduroy_endpoints_val_dev_addendum.json   frozen held-out validation chromosomes (DLD-1, 7-mer control)
    corduroy_endpoints_vault_final.json        frozen held-out test chromosomes
    pass18_cal_q1_q4_dev.json                  null-calibration grid and planted-motif oracle (continuous values only)
    pass23_steer77_proseq_seqctrl_dev.json     uniform versus 7-mer / 9-mer control comparison (development)

Scoring-geometry parameters for the schematic are parsed from the engine source
(rust/corduroy-core/src/translational.rs, constants.rs) and the runner (investigations/corduroy_final_runner.py).

    ~/micromamba/envs/chimera/bin/python scripts/plot_fig4.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle_phase as fs  # noqa: E402
from figstyle_phase import (AX, CTRL, FAIL, GRID, INK, MAPFREE, MAPFREE_L, NAKED, SMALL,  # noqa: E402
                            TICK)

MM = fs.MM
REPO = fs.REPO
RD = "investigations/structural_decomposition/results/"

# split shades of the single hero hue (purple = map-free scoring on cellular data)
SPLITS = ("dev", "val", "test")
SPLIT_C = {"dev": fs.mix(MAPFREE, "white", 0.62), "val": fs.mix(MAPFREE, "white", 0.32), "test": MAPFREE}
SPLIT_LAB = {"dev": "development", "val": "held-out validation", "test": "held-out test"}
SPLIT_MS = {"dev": 3.2, "val": 3.2, "test": 4.2}
ORC_C = "#8C8C8C"

LIBS = ("K562_NHS", "K562_HS30", "DLD1_Parental_0h", "DLD1_NELFC_0h")
LIB_LAB = {"K562_NHS": "K562 (no heat shock)", "K562_HS30": "K562 (30 min heat shock)",
           "DLD1_Parental_0h": "DLD-1 parental", "DLD1_NELFC_0h": "DLD-1 NELF-C degron"}
LIB_SHORT = {"K562_NHS": "K562 no HS", "K562_HS30": "K562 HS 30 min",
             "DLD1_Parental_0h": "DLD-1 parental", "DLD1_NELFC_0h": "DLD-1 NELF-C"}
LIB_MK = {"K562_NHS": "o", "K562_HS30": "s", "DLD1_Parental_0h": "^", "DLD1_NELFC_0h": "D"}
# K562 keys used by the earlier held-out validation run (uniform gene-body control)
VAL_K562 = {"K562_NHS": "PROseq_NHS_Elongating", "K562_HS30": "PROseq_HS30_Elongating"}


def minus(s: str) -> str:
    return s.replace("-", "−")


def sgn(x: float, nd: int) -> str:
    return minus(f"{x:+.{nd}f}")


def pfmt(p: float) -> str:
    """Floor p-values (999 permutations) are written p ≤ 0.001."""
    return "p ≤ 0.001" if p <= 0.001 + 1e-12 else f"p = {p:.2f}"


def ints(n: int) -> str:
    return f"{n:,}"


def ro(d: dict, keys=("estimate", "ci95", "p_two_sided")) -> dict:
    for k in keys:
        assert k in d, f"missing readout key {k}"
    assert len(d["ci95"]) == 2 and d["ci95"][0] <= d["estimate"] <= d["ci95"][1]
    return d


# --------------------------------------------------------------------------------------------
# parameters parsed from the engine source (schematic geometry)
# --------------------------------------------------------------------------------------------
def engine_params() -> dict:
    tr = (REPO / "rust/corduroy-core/src/translational.rs").read_text()
    co = (REPO / "rust/corduroy-core/src/constants.rs").read_text()
    rn = (REPO / "investigations/corduroy_final_runner.py").read_text()

    def one(pat, txt, cast=float):
        m = re.findall(pat, txt)
        assert len(m) >= 1, pat
        assert len(set(m)) == 1, (pat, m)
        return cast(m[0])

    p = dict(
        half_win=one(r"const HALF_WIN: usize = (\d+);", tr, int),
        stft_step=one(r"const STFT_STEP: usize = (\d+);", tr, int),
        stft_half=one(r"const STFT_HALF_W: f64 = ([\d.]+);", tr),
        k_twins=one(r"k_twins: (\d+),\n", tr, int),
        d_min=one(r"d_min: (\d+),", tr, int),
        d_max=one(r"d_max: (\d+),", tr, int),
        period=one(r"pub const F0: f64 = 1\.0 / ([\d.]+);", co),
        sb=sorted(float(v) for v in re.search(r"incoh_freqs = \[F0, 1\.0 / ([\d.]+), 1\.0 / ([\d.]+)\]",
                                               tr).groups()),
        core_hi=one(r"x\.abs\(\) > stft_core_lo && x\.abs\(\) <= (\d+)\)", tr, int),
        flank_lo=one(r"x\.abs\(\) >= (\d+) && x\.abs\(\) <= \d+\)\.map\(\|\(i, _\)\| i\)\.collect\(\);\n\s+let core_comp", tr, int),
        flank_hi=one(r"x\.abs\(\) >= \d+ && x\.abs\(\) <= (\d+)\)\.map\(\|\(i, _\)\| i\)\.collect\(\);\n\s+let core_comp", tr, int),
        mr_pro=one(r"sc_real = idx\.scan\(.*?mask_radius=(\d+)", rn, int),
        mr_pfv=one(r"ep1_raw = idx\.compare_pair\(.*?mask_radius=(\d+)", rn, int),
        mr_uv=one(r"ep2_raw = idx\.compare_pair\(.*?mask_radius=(\d+)", rn, int),
        n_perm=one(r"cmp_tx = idx\.compare_pair\(.*?n_perm=(\d+)", rn, int),
        outer=tuple(int(v) for v in re.search(r"\(np\.abs\(x\) >= (\d+)\) & \(np\.abs\(x\) <= (\d+)\)",
                                              (REPO / "investigations/corduroy_valdev_runner.py").read_text()).groups()),
    )
    assert p["half_win"] == 250 and p["k_twins"] >= 1 and p["mr_pro"] > p["mr_uv"]
    return p


# --------------------------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------------------------
def collect() -> dict:
    dev = fs.load(RD + "corduroy_final_dev_benchmark.json")
    val = fs.load(RD + "corduroy_endpoints_val_dev.json")
    add = fs.load(RD + "corduroy_endpoints_val_dev_addendum.json")
    tst = fs.load(RD + "corduroy_endpoints_vault_final.json")
    cal = fs.load(RD + "pass18_cal_q1_q4_dev.json")
    seq = fs.load(RD + "pass23_steer77_proseq_seqctrl_dev.json")
    split_src = {"dev": dev, "val": val, "test": tst}

    # cells versus naked DNA (endpoints 1 and 2)
    naked = {}
    for key, lab in (("endpoint_1_pfv_wt_minus_naked", "pfv"), ("endpoint_2_uv_cpd_cell_minus_naked", "uv")):
        naked[lab] = {s: ro(split_src[s][key]["p_coh_cmf_diff"]) for s in SPLITS}
    assert tst["endpoint_1_pfv_wt_minus_naked"]["legacy_rotational_known"] is True
    assert tst["endpoint_2_uv_cpd_cell_minus_naked"]["legacy_rotational_known"] is True

    # PRO-seq elongating minus strand-oriented 7-mer gene-body control
    arms_dev = dev["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"]
    arms_tst = tst["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"]
    arms_add = add["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"]
    arms_valE = val["endpoint_E_proseq_elongating"]["arms"]
    assert set(arms_dev) == set(arms_tst) == set(LIBS), (set(arms_dev), set(arms_tst))
    assert set(arms_add) == {"DLD1_Parental_0h", "DLD1_NELFC_0h"}, set(arms_add)  # K562 not re-run on validation
    assert set(arms_valE) == set(VAL_K562.values())
    pro = {}
    for lib in LIBS:
        rows = {}
        for s, arms in (("dev", arms_dev), ("test", arms_tst)):
            a = arms[lib]
            assert a["control_type"] == "strand_oriented_7mer_genebody_txctrl"
            rows[s] = dict(r=ro(a["real_minus_7mer_tx_ctrl_compare_pair"]), uniform=False,
                           phi=a["phi_outer_15_65_deg"], phif=a["phi_outer_15_65_flipped_deg"],
                           orc=ro(a["oracle_7mer1_minus_7mer2_compare_pair"]))
        if lib in arms_add:
            a = arms_add[lib]
            assert a["control_type"] == "strand_oriented_7mer_genebody_txctrl"
            rows["val"] = dict(r=ro(a["real_minus_7mer_tx_ctrl_compare_pair"]), uniform=False,
                               phi=a["phi_outer_15_65_deg"], phif=a["phi_outer_15_65_flipped_deg"],
                               orc=ro(a["oracle_7mer1_minus_7mer2_compare_pair"]))
        else:
            a = arms_valE[VAL_K562[lib]]
            assert "control_type" not in a  # earlier held-out run: uniform gene-body control
            rows["val"] = dict(r=ro(a["real_minus_tx_ctrl_compare_pair"]), uniform=True,
                               phi=a["phi_outer_15_65_deg"], phif=a["phi_outer_15_65_flipped_deg"], orc=None)
        pro[lib] = rows
    for lib in LIBS:  # every held-out test contrast at the permutation floor
        assert pro[lib]["test"]["r"]["p_two_sided"] <= 0.001 + 1e-12

    # null calibration grid (continuous false-positive rates only; no categorical calls)
    grid = cal["q1_null_grid"]
    Ns = sorted({int(re.match(r"N(\d+)_mr(\d+)", k).group(1)) for k in grid})
    mrs = sorted({int(re.match(r"N(\d+)_mr(\d+)", k).group(2)) for k in grid})
    assert len(Ns) == 3 and len(mrs) == 3 and len(grid) == 9
    stats = ("p_coh_core_minus_flank", "coh_on_minus_sb_core")
    fpr = {st: np.array([[grid[f"N{n}_mr{m}"][st]["fpr_p05"] for m in mrs] for n in Ns]) for st in stats}
    nrep = {grid[k][st]["n"] for k in grid for st in stats}
    assert len(nrep) == 1
    motif = cal["steer51e_motif_oracle"]
    motif_mr = sorted(int(k[2:]) for k in motif)
    motif_v = [motif[f"mr{m}"]["mean_pcoh_cmf"] for m in motif_mr]

    # uniform versus sequence-matched control (development chromosomes)
    s5a, s5b = seq["endpoint_5a_seqctrl"], seq["endpoint_5b_seqctrl"]
    assert set(s5a) == set(s5b) == set(LIBS)
    comp = {}
    for lib in LIBS:
        ou, o7 = s5b[lib]["oracle_20_pseudo7_vs_unif_exact"], s5b[lib]["oracle_20_pseudo7_vs_7mer_exact"]
        comp[lib] = dict(pow_u=ou["median_max_on"], pow_7=o7["median_max_on"], pass_u=ou["n_pass_rnb2_period"],
                         pass_7=o7["n_pass_rnb2_period"],
                         q_u=ro(s5a[lib]["real_minus_unif"]), q_7=ro(s5a[lib]["real_minus_7mer_rep1"]),
                         q_9=ro(s5a[lib]["real_minus_9mer"]))
    n_draw = re.search(r"oracle_(\d+)_pseudo7_vs_unif_exact", " ".join(s5b[LIBS[0]])).group(1)
    return dict(naked=naked, pro=pro, Ns=Ns, mrs=mrs, fpr=fpr, nrep=nrep.pop(), motif_mr=motif_mr,
                motif_v=motif_v, comp=comp, n_draw=int(n_draw), tst=tst)


# --------------------------------------------------------------------------------------------
# panels
# --------------------------------------------------------------------------------------------
def panel_schematic(ax, P: dict, W: float, Hh: float) -> None:
    """Millimetre drawing surface: the ±250 bp scoring window around one Pol II active site."""
    hw = P["half_win"]
    x0, x1 = 22.0, W - 6.0
    cx = (x0 + x1) / 2
    s = (x1 - x0) / (2 * hw)  # mm per bp

    def X(bp):
        return cx + np.asarray(bp, float) * s

    rail = 13.5
    # flank and core analysis bands (window centres)
    yb, hb = rail + 1.2, 23.0
    for sg in (-1, 1):
        lo, hi = sorted((sg * P["flank_lo"], sg * P["flank_hi"]))
        ax.add_patch(Rectangle((X(lo), yb), X(hi) - X(lo), hb, fc=fs.mix(NAKED, "white", 0.84), ec="none",
                               zorder=0))
    ax.add_patch(Rectangle((X(-P["core_hi"]), yb), X(P["core_hi"]) - X(-P["core_hi"]), hb,
                           fc=fs.mix(MAPFREE, "white", 0.86), ec="none", zorder=0))
    # masked central footprint
    mr = P["mr_pro"]
    ax.add_patch(Rectangle((X(-mr - 0.5), rail - 2.2), X(mr + 0.5) - X(-mr - 0.5), hb + 3.4, fc="white",
                           ec=NAKED, lw=0.5, hatch="////////", zorder=3))
    # illustrative helical signal: 10.3-bp wave whose amplitude is concentrated in the core
    xs = np.arange(-hw, hw + 0.25, 0.25)
    env = 0.25 + 0.75 * np.exp(-0.5 * (xs / 70.0) ** 2)
    wave = env * np.cos(2 * np.pi * xs / P["period"])
    yw = yb + 13.0
    ax.plot(X(xs), yw + 3.2 * wave, color=MAPFREE, lw=0.55, zorder=2)
    # one core and one flank Hann window outline
    for c, col in ((-150.0, NAKED),):
        u = np.linspace(-P["stft_half"], P["stft_half"], 120)
        hann = 0.5 * (1 + np.cos(np.pi * u / P["stft_half"]))
        ax.plot(X(c + u), yb + 0.6 + 6.0 * hann, color=col, lw=0.6, ls=(0, (2.2, 1.2)), zorder=2)
    ax.text(X(-150.0), yb + 7.2, f"{2 * P['stft_half']:.0f}-bp tapered window", fontsize=SMALL - 0.4,
            color=NAKED, ha="center", va="bottom")
    # rail and ticks
    ax.plot([x0, x1], [rail, rail], color=INK, lw=0.7, zorder=4)
    for t in (-hw, -P["flank_hi"], -P["flank_lo"], -P["core_hi"], 0, P["core_hi"], P["flank_lo"], P["flank_hi"], hw):
        ax.plot([X(t)] * 2, [rail, rail - 1.0], color=INK, lw=0.6, zorder=4)
        lab = "0" if t == 0 else minus(f"{t:+d}")
        ax.text(X(t), rail - 1.6, lab, fontsize=TICK - 0.6, ha="center", va="top")
    ax.text(cx, rail - 5.6, "distance from the Pol II active site (bp)", fontsize=AX, ha="center", va="top")
    # Pol II marker + transcription direction
    ax.add_patch(Polygon([(cx - 1.4, rail + 0.0), (cx + 1.4, rail + 0.0), (cx, rail + 2.2)], closed=True,
                         fc=INK, ec="none", zorder=5))
    ax.add_patch(FancyArrowPatch((cx, rail + hb + 2.6), (cx + 14, rail + hb + 2.6), arrowstyle="-|>",
                                 mutation_scale=7, lw=0.7, color=INK, zorder=5, clip_on=False))
    ax.text(cx + 15, rail + hb + 2.6, "transcription", fontsize=SMALL, va="center", ha="left")
    ax.text(cx - 1.5, rail + hb + 2.6, "Pol II", fontsize=SMALL, va="center", ha="right")
    # band labels
    ytop = yb + hb - 1.0
    ax.text(X(-P["core_hi"]) + 0.6, ytop, "core", fontsize=SMALL, color=MAPFREE, va="top", ha="left",
            fontweight="bold")
    for sg in (-1, 1):
        ax.text(X(sg * (P["flank_lo"] + P["flank_hi"]) / 2), ytop, "flank", fontsize=SMALL, color=NAKED,
                va="top", ha="center", fontweight="bold")
    ax.text(X(mr) + 0.8, rail + 2.6, f"{2 * mr + 1}-bp\nfootprint\nmasked", fontsize=SMALL - 0.4, ha="left",
            va="bottom", color=NAKED, linespacing=1.05, zorder=6,
            bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85))
    # twins + projection key, left margin
    kx = 0.5
    ax.text(kx, yb + hb - 1.0, f"{P['period']:.1f}-bp projection\nversus {fs.num(P['sb'][0], 1)}- and "
            f"{P['sb'][1]:.0f}-bp\nsidebands", fontsize=SMALL - 0.3, va="top", ha="left", linespacing=1.1)
    ax.text(kx, yb + 4.0, f"minus {P['k_twins']} matched\nlocal twins,\n"
            f"{ints(P['d_min'])}–{ints(P['d_max'])} bp away", fontsize=SMALL - 0.3, va="bottom", ha="left",
            linespacing=1.1, color=INK)


def panel_flip(ax, D: dict) -> None:
    lim = 0
    for lib in LIBS:
        for s in SPLITS:
            r = D["pro"][lib][s]
            ax.plot(r["phi"], r["phif"], LIB_MK[lib], ms=SPLIT_MS[s] - 0.4, mfc=SPLIT_C[s], mec="white",
                    mew=0.35, zorder=4)
            lim = max(lim, abs(r["phi"]), abs(r["phif"]))
    lim = 10 * np.ceil(lim / 10 + 0.5)
    ax.plot([-lim, 0], [lim, 0], color=CTRL, lw=0.7, zorder=1)
    ax.text(-lim * 0.53, lim * 0.31, "mirror line", fontsize=SMALL - 0.3, color=NAKED, va="top", ha="right",
            rotation=-38, rotation_mode="anchor")
    ax.set_xlim(-lim, 0)
    ax.set_ylim(0, lim)
    ax.set_xticks(np.arange(-lim, 1, 30 if lim > 90 else 20))
    ax.set_xticklabels([minus(f"{int(t)}") for t in ax.get_xticks()])
    ax.set_yticks(np.arange(0, lim + 1, 30 if lim > 90 else 20))
    ax.set_xlabel("Phase, as scored (°)")
    ax.set_ylabel("Phase, strands reversed (°)")
    dev = max(abs(D["pro"][l][s]["phi"] + D["pro"][l][s]["phif"]) for l in LIBS for s in SPLITS)
    D["flip_dev"] = dev
    ax.text(-lim * 0.97, lim * 0.03, f"{4 * len(SPLITS)} library ×\nchromosome sets;\nlargest departure\nfrom mirror {dev:.1f}°",
            fontsize=SMALL - 0.4, ha="left", va="bottom", linespacing=1.05)
    # library marker key
    hs = [Line2D([], [], ls="", marker=LIB_MK[l], ms=3.4, mfc=NAKED, mec="white", mew=0.3, label=LIB_SHORT[l])
          for l in LIBS]
    ax.legend(handles=hs, loc="upper right", fontsize=SMALL - 0.4, handletextpad=0.1, borderaxespad=0.1,
              labelspacing=0.2, bbox_to_anchor=(1.03, 1.03))
    ax.grid(color=GRID, lw=0.4, zorder=0)


def forest_row(ax, y, r, col, ms, open_=False, mk="o"):
    lo, hi = r["ci95"]
    ax.plot([lo, hi], [y, y], color=col if not open_ else fs.mix(col, "white", 0.1), lw=1.0,
            solid_capstyle="butt", zorder=3)
    ax.plot(r["estimate"], y, mk, ms=ms, mfc="white" if open_ else col, mec=col, mew=0.8, zorder=4)


def panel_naked(axs, D: dict, P: dict) -> None:
    titles = {"pfv": "PFV integration, cells − naked DNA", "uv": "UV CPD lesions, cells − naked DNA"}
    for ax, key in zip(axs, ("pfv", "uv")):
        rows = D["naked"][key]
        ys = {s: 2 - i for i, s in enumerate(SPLITS)}
        hi = max(rows[s]["ci95"][1] for s in SPLITS)
        for s in SPLITS:
            forest_row(ax, ys[s], rows[s], SPLIT_C[s], SPLIT_MS[s])
            ax.text(-0.02, ys[s], SPLIT_LAB[s], transform=ax.get_yaxis_transform(), ha="right", va="center",
                    fontsize=SMALL)
        t = rows["test"]
        ax.text(t["ci95"][1] + hi * 0.04, ys["test"], f"{sgn(t['estimate'], 3 if key == 'pfv' else 4)}",
                fontsize=SMALL, va="center", ha="left", color=MAPFREE, fontweight="bold")
        ax.axvline(0, color=INK, lw=0.6, zorder=2)
        ax.set_xlim(-hi * 0.06, hi * 1.45)
        ax.set_ylim(-0.6, 3.0)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_title(titles[key], fontsize=SMALL + 0.2, loc="left", pad=2.0, x=-0.42)
        ax.text(1.0, 1.0, pfmt(max(rows[s]["p_two_sided"] for s in SPLITS)) + " in all three",
                transform=ax.transAxes, fontsize=SMALL - 0.4, ha="right", va="top", color=NAKED)
        ax.tick_params(axis="x", labelsize=TICK - 0.3)
        ax.xaxis.set_major_locator(__import__("matplotlib").ticker.MaxNLocator(4))
    axs[1].set_xlabel("Core-minus-flank coherence difference")


def panel_pro(ax, D: dict, P: dict) -> dict:
    y, ticks, layout = 0.0, [], {}
    seps = []
    for gi, lib in enumerate(LIBS):
        rows = D["pro"][lib]
        y0 = y
        for s in SPLITS:
            r = rows[s]
            forest_row(ax, -y, r["r"], SPLIT_C[s], SPLIT_MS[s], open_=r["uniform"])
            layout[(lib, s)] = -y
            y += 1.0
        orc = rows["test"]["orc"]
        forest_row(ax, -y, orc, ORC_C, 3.0, mk="D")
        layout[(lib, "orc")] = -y
        ax.text(1.005, -y, pfmt(orc["p_two_sided"]), transform=ax.get_yaxis_transform(), fontsize=SMALL - 0.3,
                va="center", ha="left", color=ORC_C)
        t = rows["test"]["r"]
        ax.text(1.005, layout[(lib, "test")], f"{sgn(t['estimate'], 4)}, {pfmt(t['p_two_sided'])}",
                transform=ax.get_yaxis_transform(), fontsize=SMALL - 0.2, va="center", ha="left", color=MAPFREE,
                fontweight="bold")
        ax.text(-0.01, -(y0 + y) / 2, LIB_LAB[lib], transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=SMALL + 0.3)
        y += 0.9
        if gi < len(LIBS) - 1:
            seps.append(-(y - 0.45))
    for sy in seps:
        ax.axhline(sy, color=GRID, lw=0.6, zorder=0)
    ax.axvline(0, color=INK, lw=0.6, zorder=2)
    hi = max(D["pro"][l][s]["r"]["ci95"][1] for l in LIBS for s in SPLITS)
    lo = min(D["pro"][l]["test"]["orc"]["ci95"][0] for l in LIBS)
    ax.set_xlim(min(lo, 0) - hi * 0.04, hi * 1.04)
    ax.set_ylim(-y + 0.4, 0.7)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    import matplotlib.ticker as mt
    ax.xaxis.set_major_locator(mt.MultipleLocator(0.002))
    ax.set_xlabel("Core-minus-flank coherence: PRO-seq 3′ ends − 7-mer-matched gene-body control")
    return layout


def panel_competitor(axL, axR, D: dict) -> None:
    import matplotlib.ticker as mt
    ys = {lib: len(LIBS) - 1 - i for i, lib in enumerate(LIBS)}
    for lib in LIBS:
        c = D["comp"][lib]
        y = ys[lib]
        axL.plot([c["pow_7"], c["pow_u"]], [y, y], color=CTRL, lw=1.0, zorder=1)
        axL.plot(c["pow_u"], y, "o", ms=3.8, mfc=FAIL, mec="white", mew=0.3, zorder=3)
        axL.plot(c["pow_7"], y, "o", ms=3.8, mfc=INK, mec="white", mew=0.3, zorder=3)
        axL.text(c["pow_u"] * 1.35, y, f"{c['pass_u']}/{D['n_draw']}", fontsize=SMALL - 0.3, color=FAIL,
                 va="center", ha="left")
        axL.text(c["pow_7"] / 1.35, y, f"{c['pass_7']}/{D['n_draw']}", fontsize=SMALL - 0.3, color=INK,
                 va="center", ha="right")
        axL.text(-0.04, y, LIB_SHORT[lib], transform=axL.get_yaxis_transform(), ha="right", va="center",
                 fontsize=SMALL)
        # right: real excess under three controls
        for dy, key, col, mk in ((0.22, "q_u", FAIL, "o"), (0.0, "q_7", INK, "o"), (-0.22, "q_9", NAKED, "s")):
            q = c[key]
            axR.plot(q["ci95"], [y + dy] * 2, color=col, lw=0.8, zorder=2)
            axR.plot(q["estimate"], y + dy, mk, ms=2.8, mfc=col, mec="white", mew=0.3, zorder=3)
    axL.set_xscale("log")
    axL.set_xlim(2e-5, 1.0)
    axL.xaxis.set_major_locator(mt.LogLocator(numticks=5))
    axL.xaxis.set_minor_formatter(mt.NullFormatter())
    axL.set_xticks([1e-4, 1e-2, 1])
    axL.set_xticklabels(["0.0001", "0.01", "1"])
    axL.set_xlabel("Sequence-only pseudo-sites:\nmedian 10-bp power")
    axL.set_ylim(-0.6, len(LIBS) - 0.4)
    axL.set_yticks([])
    axL.spines["left"].set_visible(False)
    axL.text(0.98, 1.0, "uniform\ncontrol", transform=axL.transAxes, color=FAIL, fontsize=SMALL - 0.2,
             ha="right", va="bottom", linespacing=1.0)
    axL.text(0.02, 1.0, "7-mer\ncontrol", transform=axL.transAxes, color=INK, fontsize=SMALL - 0.2,
             ha="left", va="bottom", linespacing=1.0)
    axR.axvline(0, color=INK, lw=0.6)
    hi = max(D["comp"][l][k]["ci95"][1] for l in LIBS for k in ("q_u", "q_7", "q_9"))
    axR.set_xlim(-hi * 0.05, hi * 1.08)
    axR.xaxis.set_major_locator(mt.MultipleLocator(0.004))
    axR.set_ylim(-0.6, len(LIBS) - 0.4)
    axR.set_yticks([])
    axR.spines["left"].set_visible(False)
    axR.set_xlabel("Real PRO-seq excess,\nby control")
    hs = [Line2D([], [], ls="", marker=m, ms=3.0, mfc=c, mec="white", mew=0.3, label=l)
          for c, m, l in ((FAIL, "o", "uniform"), (INK, "o", "7-mer"), (NAKED, "s", "9-mer"))]
    axR.legend(handles=hs, loc="lower left", bbox_to_anchor=(0.0, 0.98), ncol=3, fontsize=SMALL - 0.4,
               handletextpad=0.05, columnspacing=0.5, borderaxespad=0.0)


def panel_cal(axs, D: dict) -> None:
    cmap = LinearSegmentedColormap.from_list("cal", [fs.mix(NAKED, "white", 0.45), "white",
                                                     fs.mix(MAPFREE, "white", 0.25)])
    titles = {"p_coh_core_minus_flank": "core − flank\ncoherence", "coh_on_minus_sb_core": "10.3 bp − sideband\n(core)"}
    for i, (ax, st) in enumerate(zip(axs, ("p_coh_core_minus_flank", "coh_on_minus_sb_core"))):
        M = D["fpr"][st]
        ax.imshow(M, cmap=cmap, vmin=0.0, vmax=0.10, aspect="auto", origin="upper")
        for r in range(3):
            for c in range(3):
                ax.text(c, r, f"{M[r, c] * 100:.1f}".rstrip("0").rstrip("."), ha="center", va="center",
                        fontsize=SMALL - 0.3)
        ax.set_xticks(range(3))
        ax.set_xticklabels([str(2 * m + 1) for m in D["mrs"]])
        ax.set_yticks(range(3))
        ax.set_yticklabels([ints(n) for n in D["Ns"]] if i == 0 else [])
        ax.tick_params(length=0, pad=1.5)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(titles[st], fontsize=SMALL - 0.2, pad=2.0, linespacing=1.0)
        ax.set_xlabel("masked bp", labelpad=1.0)
    axs[0].set_ylabel("null events per set", labelpad=1.5)


def panel_motif(ax, D: dict) -> None:
    v = D["motif_v"]
    xs = np.arange(len(v))
    cols = [FAIL, INK]
    ax.bar(xs, v, width=0.6, color=cols, zorder=3)
    ax.axhline(0, color=INK, lw=0.6, zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{2 * m + 1}" for m in D["motif_mr"]])
    ax.set_xlabel("masked bp")
    ax.set_ylabel("Core − flank coherence")
    for x, val in zip(xs, v):
        ax.text(x, max(val, 0) + max(v) * (0.03 if val > 0.01 else 0.10), sgn(val, 3 if abs(val) > 0.01 else 4), ha="center",
                va="bottom", fontsize=SMALL - 0.3, color=INK)
    ax.set_ylim(min(0, min(v)) - max(v) * 0.04, max(v) * 1.22)
    ax.set_xlim(-0.75, len(v) - 0.4)
    ax.set_yticks([0, 0.05])
    ax.set_yticklabels(["0", "0.05"])


# --------------------------------------------------------------------------------------------
def legend_text(D: dict, P: dict) -> tuple[str, list[str]]:
    pro, tst = D["pro"], D["tst"]
    orc_p = [pro[l]["test"]["orc"]["p_two_sided"] for l in LIBS]
    fpr_all = np.concatenate([D["fpr"][k].ravel() for k in D["fpr"]])
    pu = sorted({D["comp"][l]["pass_u"] for l in LIBS})
    p7 = sorted({D["comp"][l]["pass_7"] for l in LIBS})
    assert len(pu) == 1, "uniform-control oracle pass count differs between libraries"
    nd, mr = D["n_draw"], P["mr_pro"]
    rng7 = f"{p7[0]}–{p7[-1]}" if len(p7) > 1 else f"{p7[0]}"
    title = ("Fig. 4 | Map-free translational scoring detects phasing around elongating RNA polymerase II "
             "beyond sequence-matched controls.")
    over = ("A positive core-minus-flank coherence means that the helical 10.3-bp signal is concentrated near "
            "the event, where a nucleosome would sit. For PRO-seq this map-free, 7-mer-controlled result is "
            "consistent with earlier map-based reports of nucleosome-associated Pol II stalling: it excludes local "
            "sequence bias up to 7 bp (9 bp on development chromosomes) and flank background, but cannot prove "
            "histone contact or exclude a longer-range DNA-shape preference of Pol II, as no naked-DNA PRO-seq "
            "control exists.")
    a = (f"a) Tapered {2 * P['stft_half']:.0f}-bp windows in {P['stft_step']}-bp steps project the sequence "
         f"signal onto the {P['period']:.1f}-bp period in the core (up to {P['core_hi']} bp) and the flanks "
         f"({P['flank_lo']}–{P['flank_hi']} bp); the central {2 * mr + 1} bp is masked, and "
         f"{P['k_twins']} sequence-matched twins {ints(P['d_min'])}–{ints(P['d_max'])} bp away are subtracted.")
    b = (f"b) Phase {P['outer'][0]}–{P['outer'][1]} bp from the site inverts when strand labels are reversed "
         "(shades as in c): the signal follows transcription direction.")
    c = ("c) Cells minus naked DNA (95% confidence intervals) for PFV integration and UV CPD lesions on "
         "development, frozen held-out validation and frozen held-out test chromosomes; rotational phasing of "
         "both on the test chromosomes was already known before translational scoring.")
    d = (f"d) PRO-seq 3′ ends minus a strand-oriented 7-mer-matched gene-body control in four libraries from two "
         f"laboratories; test p-values sit at the floor of {P['n_perm']} permutations. DLD-1 replicates on all "
         f"three chromosome sets; K562 was untested against this control on held-out chromosomes before the test "
         f"(open circles: uniform control). Diamonds: control-minus-control null "
         f"(p = {min(orc_p):.2f}–{max(orc_p):.2f}).")
    e = (f"e) Development chromosomes. Sequence-only pseudo-sites show 10-bp power around nucleosome centres "
         f"against a uniform control ({pu[0]} of {nd} draws pass the periodicity rule) but not against the 7-mer "
         f"control ({rng7} of {nd}); the real PRO-seq excess is unchanged across controls.")
    f = (f"f) False-positive rate (%) at p < 0.05 over {D['nrep']} null sets per cell "
         f"({100 * fpr_all.min():.1f}–{100 * fpr_all.max():.1f}%; nominal 5%).")
    g = (f"g) A planted 10-bp periodic motif creates spurious coherence unless the central "
         f"{2 * D['motif_mr'][1] + 1} bp is masked.")
    assert all(pro[l]["test"]["r"]["p_two_sided"] <= 0.001 + 1e-12 for l in LIBS)
    assert tst["endpoint_5_proseq"]["pass"] is True
    return title, [over, a, b, c, d, e, f, g]


def main() -> None:
    fs.setup()
    P = engine_params()
    D = collect()
    assert D["motif_mr"][1] == P["mr_pro"], "motif oracle mask must match the PRO-seq mask"
    title, body = legend_text(D, P)
    # panels (millimetres from the top)
    top_mm = 170.0
    Hl = fs.legend_height(title, body)
    H = top_mm * MM + Hl
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(fs.FIG_W, H), dpi=300)

    # row 1: schematic (a) + strand flip (b)
    fs.mm_letter(fig, H, 3, 5, "a", "Core-versus-flank scoring window")
    axa = fs.mm_axes(fig, H, 3, 6, 124, 40, data=True)
    panel_schematic(axa, P, 124, 40)
    fs.mm_letter(fig, H, 131, 5, "b", "Strand-flip symmetry")
    axb = fs.mm_axes(fig, H, 145, 9, 32, 30)
    panel_flip(axb, D)

    # row 2: cells vs naked (c) + PRO-seq forest (d)
    fs.mm_letter(fig, H, 3, 50, "c", "Cells versus naked DNA")
    axc1 = fs.mm_axes(fig, H, 26, 59, 31, 17)
    axc2 = fs.mm_axes(fig, H, 26, 88, 31, 17)
    panel_naked([axc1, axc2], D, P)
    kax = fs.mm_axes(fig, H, 3, 114, 58, 13, data=True)
    for i, s in enumerate(SPLITS):
        kax.plot(3, 11 - i * 3.2, "o", ms=SPLIT_MS[s], mfc=SPLIT_C[s], mec=SPLIT_C[s])
        kax.text(5.5, 11 - i * 3.2, SPLIT_LAB[s] + " chromosomes", fontsize=SMALL, va="center")
    kax.plot(3, 11 - 3 * 3.2, "o", ms=3.2, mfc="white", mec=SPLIT_C["val"], mew=0.8)
    kax.text(5.5, 11 - 3 * 3.2, "held-out validation, uniform control", fontsize=SMALL, va="center")

    fs.mm_letter(fig, H, 64, 50, "d", "Elongating Pol II versus strand-oriented 7-mer gene-body control")
    axd = fs.mm_axes(fig, H, 93, 57, 58, 66)
    panel_pro(axd, D, P)
    hs = [Line2D([], [], ls="", marker="D", ms=3.0, mfc=ORC_C, mec=ORC_C,
                 label="7-mer control − 7-mer control, held-out test")]
    axd.legend(handles=hs, loc="lower left", bbox_to_anchor=(-0.02, 0.985), fontsize=SMALL - 0.3,
               handletextpad=0.1, borderaxespad=0.0)

    # row 3: competitor (e), calibration (f), mask oracle (g)
    fs.mm_letter(fig, H, 3, 136, "e", "Uniform versus 7-mer-matched control")
    axeL = fs.mm_axes(fig, H, 22, 144, 32, 16)
    axeR = fs.mm_axes(fig, H, 60, 144, 25, 16)
    panel_competitor(axeL, axeR, D)
    fs.mm_letter(fig, H, 92, 136, "f", "Null calibration")
    axf1 = fs.mm_axes(fig, H, 109, 145, 17, 15)
    axf2 = fs.mm_axes(fig, H, 128, 145, 17, 15)
    panel_cal([axf1, axf2], D)
    fs.mm_letter(fig, H, 150, 136, "g", "Mask oracle")
    axg = fs.mm_axes(fig, H, 163, 144, 14, 16)
    panel_motif(axg, D)

    fs.legend_block(fig, title, body, top_in=Hl - 0.03)
    fs.save(fig, "fig4_translational_pol2")
    print(f"canvas: 180 x {H / MM:.1f} mm; legend {Hl / MM:.1f} mm")


if __name__ == "__main__":
    main()
