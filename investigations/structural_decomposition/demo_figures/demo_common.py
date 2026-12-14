"""Shared loaders, isometric "corduroy grill" renderer and helpers for the exploratory demo composites.

Every plotted number is read from committed hg38 DEV result JSONs; nothing is typed by hand.
Type scale, palette and the baked-in legend renderer come from scripts/figstyle_phase.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import figstyle_phase as fs  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection, PolyCollection  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402

MM = fs.MM
W_MM = 180.0
SLATE = "#5B6B7B"    # resolved local periodicity, phase not resolved / not exported
FLAT = "#C4C8CC"     # indistinguishable from zero
HOT = "#A3195B"      # planted hotspot oracle only

INV = REPO / "investigations"
DEMO = json.loads((INV / "structural_decomposition/results/stage2b_demo_plot_data.json").read_text())
FULL = json.loads((INV / "structural_decomposition/results/stage2b_dev_results.json").read_text())
STAGE2 = json.loads((INV / "translational_positioning/results/stage2_dev_results.json").read_text())
assert FULL["meta"]["split"] == "DEV_ONLY" and STAGE2["meta"]["split"] == "DEV_ONLY"

ARMS = DEMO["isometric_ridgeline_arms"]
ORACLES = {k: v for k, v in DEMO["oracles_and_null"].items() if k.startswith("Oracle")}
NULL = DEMO["oracles_and_null"]["pure_dev_null_50rep"]
SCAN = DEMO["new_datasets_scan"]
COMP = DEMO["compartment_attributions"]

NAMES = {
    "GSE296340_Chem_Dyad": "Nucleosome dyads, chemical", "GSE36979_MNase_Dyad": "Nucleosome dyads, MNase",
    "dm6_S2_Dyad_DEV": "Fly nucleosome dyads", "SBS17b": "SBS17b mutations", "SBS7a": "SBS7a (UV) mutations",
    "SBS5": "SBS5 mutations", "SBS2": "SBS2 mutations", "SBS13": "SBS13 mutations",
    "PFV_WT": "PFV integration", "PFV_RQ": "PFV integration, RQ mutant", "PFV_Naked": "PFV, naked DNA",
    "HIV1_293T": "HIV-1 integration, 293T", "HIV1_HeLa": "HIV-1 integration, HeLa",
    "MLV_K562": "MLV integration, K562", "UV_CPD_Cell": "UV lesions, cells", "UV_CPD_Naked": "UV lesions, naked DNA",
    "cfDNA_IH02_Short_5p": "Plasma DNA, short ends", "cfDNA_IH02_Mono_Mid": "Plasma DNA, midpoints",
    "CTCF_ENCODE": "CTCF", "NRF1_ENCODE": "NRF1", "SP1_ENCODE": "SP1", "REST_ENCODE": "REST",
    "YY1_ENCODE": "YY1", "FOXA1_ENCODE": "FOXA1", "FOXA2_ENCODE": "FOXA2", "GATA1_ENCODE": "GATA1",
    "GENCODE_TSS": "Gene starts", "GENCODE_3SS": "3′ splice sites",
    "XRseq_WT_CPD1h": "UV repair, wild type", "XRseq_CSB_GGNER": "UV repair, CSB (global)",
    "XRseq_XPC_TCNER": "UV repair, XPC (transcribed)", "Inactive_PQS": "G4 motifs, unfolded",
    "eG4_All": "Folded G4, all", "eG4_CellSpecific": "Folded G4, one cell line",
    "eG4_Constitutive": "Folded G4, ≥3 cell lines", "PROseq_NHS_All": "Pol II, all",
    "PROseq_NHS_Elongating": "Pol II, elongating", "PROseq_NHS_Paused": "Pol II, paused",
    "PROseq_HS30_All": "Pol II, all (heat)", "PROseq_HS30_Elongating": "Pol II, elongating (heat)",
    "PROseq_HS30_Paused": "Pol II, paused (heat)",
    "Oracle_Uniform_100pct": "Planted: all sites", "Oracle_Uniform_10pct": "Planted: 10%, spread out",
    "Oracle_Hotspot_10pct": "Planted: 10%, clustered", "Oracle_Opposite_50_50": "Planted: opposite halves",
}


def mix(c, target, f):
    a, b = np.array(to_rgb(c)), np.array(to_rgb(target))
    return tuple(a * (1 - f) + b * f)


def ssqrt(v):
    """Signed square root: turns coherent power into an amplitude-like height."""
    v = np.asarray(v, float)
    return np.sign(v) * np.sqrt(np.abs(v))


def mm_axes(fig, H, x, y_top, w, h, data=False):
    """Axes from millimetres (x from left, y from top). data=True -> data units are mm."""
    ax = fig.add_axes([x / W_MM, 1 - (y_top + h) / H, w / W_MM, h / H])
    if data:
        ax.set_xlim(0, w), ax.set_ylim(0, h)
        ax.axis("off")
    return ax


def letter(fig, H, x, y, let, title):
    fig.text(x / W_MM, 1 - y / H, let, fontsize=fs.PANEL, fontweight="bold", va="baseline")
    fig.text((x + 4.2) / W_MM, 1 - y / H, title, fontsize=fs.SUB, style="italic", va="baseline")


def banner(fig, H):
    fig.text(1 - 5 / W_MM, 1 - 3.6 / H, "EXPLORATORY DEMO  ·  hg38 DEV chromosomes only  ·  not yet audited or replicated",
             fontsize=fs.SMALL, color="#7A7A7A", ha="right", va="baseline")


def grill(ax, xs, heights, colors, x0, y0, width, sx, sy, hscale, ribbon=0.78, base=0.7, grain=2, z0=2):
    """Isometric stack of extruded ridges in millimetre coordinates.

    heights[0] is the back ridge, heights[-1] the front one. Each ridge is a solid "wale": a shaded top ribbon
    (lambert-like light from the upper left) over a front face with a fine vertical thread. Height is strictly
    linear in the value passed in, in mm = hscale * value. Returns the (x, y) origin of each ridge."""
    xs = np.asarray(xs, float)
    u = (xs - xs[0]) / (xs[-1] - xs[0]) * width
    n, org = len(heights), []
    for i, (h, col) in enumerate(zip(heights, colors)):
        ox, oy = x0 + (n - 1 - i) * sx, y0 + (n - 1 - i) * sy
        org.append((ox, oy))
        z = z0 + i * 0.02
        yv = oy + hscale * np.asarray(h, float)
        bot = min(oy, yv.min()) - base
        rx, ry = ribbon * sx, ribbon * sy
        # top ribbon, shaded by local slope
        slope = np.diff(yv) / np.diff(u)
        lit = np.tanh(slope * 0.9)
        quads = [[(ox + u[j], yv[j]), (ox + u[j + 1], yv[j + 1]), (ox + u[j + 1] + rx, yv[j + 1] + ry),
                  (ox + u[j] + rx, yv[j] + ry)] for j in range(len(u) - 1)]
        cols = [mix(mix(col, "white", 0.38), "white" if s > 0 else "black", 0.40 * abs(s)) for s in lit]
        ax.add_collection(PolyCollection(quads, facecolors=cols, edgecolors=cols, linewidths=0.25, zorder=z))
        # right end cap
        ax.add_patch(plt.Polygon([(ox + u[-1], bot), (ox + u[-1], yv[-1]), (ox + u[-1] + rx, yv[-1] + ry),
                                  (ox + u[-1] + rx, bot + ry)], fc=mix(col, "black", 0.25), ec="none", zorder=z))
        # front face
        if i < n - 1:  # floor running forward to the next ridge, so a dipping neighbour never shows a see-through gap
            fl = min(bot - sy, oy - sy + hscale * float(np.min(heights[i + 1])))
            ax.add_patch(plt.Polygon([(ox, bot), (ox + u[-1], bot), (ox + u[-1] - sx, fl), (ox - sx, fl)],
                                     fc=mix(col, "white", 0.12), ec="none", zorder=z + 0.003))
        face = [(ox, bot), *zip(ox + u, yv), (ox + u[-1], bot)]
        ax.add_patch(plt.Polygon(face, fc=mix(col, "white", 0.12), ec="none", zorder=z + 0.004))
        if grain:
            ax.add_collection(LineCollection([[(ox + a, bot), (ox + a, b)] for a, b in zip(u[1::grain], yv[1::grain])],
                                             colors="white", linewidths=0.22, alpha=0.33, zorder=z + 0.006))
        ax.plot(ox + u, yv, color=mix(col, "black", 0.30), lw=0.5, zorder=z + 0.008, solid_joinstyle="round")
    return org


def iso_xaxis(ax, x0, y0, width, xs, ticks, label, base=0.7, fmt=None, pad=0.6):
    y = y0 - base - pad
    ax.plot([x0, x0 + width], [y, y], color=fs.INK, lw=0.6)
    lo, hi = xs[0], xs[-1]
    for t in ticks:
        a = x0 + (t - lo) / (hi - lo) * width
        ax.plot([a, a], [y, y - 0.9], color=fs.INK, lw=0.6)
        ax.text(a, y - 1.4, (fmt(t) if fmt else f"{t:+d}".replace("-", "−").replace("+0", "0")),
                fontsize=fs.TICK, ha="center", va="top")
    if label:
        ax.text(x0 + width / 2, y - 4.4, label, fontsize=fs.AX, ha="center", va="top")


def height_ruler(ax, x, y, hscale, ticks, labels, title=None):
    """Vertical ruler; ticks are in plotted-height units."""
    ax.plot([x, x], [y, y + hscale * ticks[-1]], color=fs.INK, lw=0.6)
    for t, s in zip(ticks, labels):
        ax.plot([x - 0.9, x], [y + hscale * t] * 2, color=fs.INK, lw=0.6)
        ax.text(x - 1.3, y + hscale * t, s, fontsize=fs.TICK, ha="right", va="center")
    if title:
        ax.text(x - 1.0, y + hscale * ticks[-1] + 1.8, title, fontsize=fs.SMALL, ha="left", va="bottom", linespacing=1.15)


def finish(fig, stem, checks=True):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.canvas.get_width_height()
    bad = [t.get_text() for t in fig.findobj(plt.Text) if t.get_visible() and t.get_text().strip()
           and (lambda b: b.x0 < 0 or b.y0 < 0 or b.x1 > W or b.y1 > H)(t.get_window_extent(r))]
    assert not bad, f"text clipped by the canvas: {bad}"
    fig.savefig(HERE / f"{stem}.png", dpi=300, metadata={"Software": None})
    fig.savefig(HERE / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None})
    plt.close(fig)
    print("wrote", stem)


def est(block):
    return block["estimate"], *block["ci95"]
