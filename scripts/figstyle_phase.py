"""Shared visual system for the WEFT-Phase publication figures (Mode C, M2).

One palette, one type scale, one legend renderer and one set of read-only JSON
loaders, used by every ``scripts/plot_fig*.py`` and ``scripts/plot_edfig1_governance.py``.

Design rules enforced here
--------------------------
* Full-width composites: 180 mm wide.
* Axis labels and the baked-in explanatory legend share ONE font size (``AX``);
  tick labels are one step smaller, panel letters one step larger.
* Semantic colour binding (identical in every figure):
    - minor groove facing OUT (phase ~0 deg)   -> vermilion  ``OUT``
    - minor groove facing IN  (phase ~180 deg) -> blue       ``IN``
    - map-free mouse-template prediction       -> purple     ``MAPFREE``
    - single-channel WW/SS comparator          -> lilac      ``WWSS``
    - naked (deproteinised) DNA / controls     -> greys      ``NAKED`` / ``CTRL``
  All hues are from the Okabe-Ito / CVD-safe family.
* All numbers are read from committed result JSONs; nothing is typed by hand.
"""
from __future__ import annotations

import json
import re
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
RES = REPO / "results"
FIG_DIR = REPO / "figures"

MM = 1.0 / 25.4
FIG_W = 180 * MM  # full-width composite

# --- type scale (points) ---------------------------------------------------
AX = 7.0      # axis labels AND baked-in legend text (charter: legend == axis-label size)
TICK = 6.2
SMALL = 6.0   # on-canvas annotations
PANEL = 9.5   # panel letters
SUB = 7.0     # italic panel subtitles

# --- palette ---------------------------------------------------------------
OUT = "#D55E00"       # vermilion: minor groove out (~0 deg)
OUT_L = "#F2B48C"
IN = "#0072B2"        # blue: minor groove in (~180 deg)
IN_L = "#9CC7E4"
MAPFREE = "#6A3D9A"   # purple: map-free mouse template / rank-12
MAPFREE_L = "#CAB2D6"
WWSS = "#B39DDB"      # lilac: single-channel WW/SS comparator
NAKED = "#7F7F7F"     # naked DNA
CTRL = "#BDBDBD"      # flat / non-selective controls
INK = "#222222"
GRID = "#E6E6E6"
FAIL = "#C62828"      # failed / retired markers (used sparingly)
AMBER = "#E69F00"     # withdrawn / narrowed (governance figure only)
GREEN = "#009E73"     # passed (governance figure only)

T147 = np.arange(-73.0, 74.0, 1.0)
T146 = np.arange(-72.5, 73.0, 1.0)

ON_BAND = (10.0, 10.6)
SB_LO = (7.5, 9.0)
SB_HI = (11.5, 13.5)


def setup() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": AX,
        "axes.labelsize": AX,
        "axes.titlesize": SUB,
        "xtick.labelsize": TICK,
        "ytick.labelsize": TICK,
        "legend.fontsize": SMALL,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "lines.linewidth": 1.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.hashsalt": "weft-phase",
        "mathtext.default": "regular",
        "legend.frameon": False,
        "axes.titlepad": 3.0,
        "axes.labelpad": 2.0,
    })


def load(name: str) -> dict:
    p = RES / name if not name.startswith("/") else Path(name)
    if not p.exists():
        p = REPO / name
    assert p.exists(), f"missing committed artifact: {name}"
    return json.loads(p.read_text())


def wrap_deg(x: float) -> float:
    return (float(x) + 180.0) % 360.0 - 180.0


def arc_width(lo: float, hi: float) -> float:
    """Width (deg) of a circular interval running counter-clockwise from lo to hi."""
    return (float(hi) - float(lo)) % 360.0


def phase_color(phi: float, selective: bool = True) -> str:
    if not selective:
        return CTRL
    return OUT if abs(wrap_deg(phi)) <= 90.0 else IN


def panel(ax, letter: str, title: str | None = None, x: float = -0.02, y: float = 1.0,
          fig=None, title_dx: float = 0.035) -> None:
    """Bold lowercase panel letter + concise italic subtitle, aligned to the axes' top-left."""
    tgt = ax.transAxes
    ax.text(x, y, letter, transform=tgt, fontsize=PANEL, fontweight="bold", va="bottom", ha="right")
    if title:
        ax.text(x + title_dx - 0.02 if x < 0 else x + title_dx, y, title, transform=tgt,
                fontsize=SUB, style="italic", va="bottom", ha="left")


def fig_panel_letter(fig, x: float, y: float, letter: str, title: str | None = None) -> None:
    fig.text(x, y, letter, fontsize=PANEL, fontweight="bold", va="top", ha="left")
    if title:
        fig.text(x + 0.018, y - 0.001, title, fontsize=SUB, style="italic", va="top", ha="left")


# --- baked-in explanatory legend -------------------------------------------

def _wrap_px(fig, text: str, width_px: float, size: float, weight: str = "normal") -> list[str]:
    """Greedy word wrap measured with the real renderer (no guessed char widths)."""
    r = fig.canvas.get_renderer()
    probe = fig.text(0, 0, "", fontsize=size, fontweight=weight)
    lines: list[str] = []
    for para in text.split("\n"):
        words = para.split(" ")
        cur = ""
        for w in words:
            trial = w if not cur else cur + " " + w
            probe.set_text(trial)
            if probe.get_window_extent(r).width <= width_px or not cur:
                cur = trial
            else:
                lines.append(cur)
                cur = w
        lines.append(cur)
    probe.remove()
    return lines


_PANEL_RE = re.compile(r"^([a-z](?:[,–-][a-z])*\))\s+(.*)$", re.S)


def _legend_layout(fig, title: str, body: list[str], width_px: float, size: float):
    """Lay out the §2.3 legend: bold title line(s); optional plain overview paragraph(s);
    then one paragraph per panel opening with a bold run-in label such as ``a)`` and a
    hanging indent. Returns [(dx_px, text, bold), ...] rows grouped per paragraph."""
    r = fig.canvas.get_renderer()
    paras = [[(0.0, ln, True) for ln in _wrap_px(fig, title, width_px, size, "bold")]]
    for para in body:
        m = _PANEL_RE.match(para)
        if not m:
            paras.append([(0.0, ln, False) for ln in _wrap_px(fig, para, width_px, size)])
            continue
        lab, rest = m.group(1), m.group(2)
        probe = fig.text(0, 0, lab + "  ", fontsize=size, fontweight="bold")
        ind = probe.get_window_extent(r).width
        probe.remove()
        rows = [(0.0, lab, True)]
        lines = _wrap_px(fig, rest, width_px - ind, size)
        rows.append((ind, lines[0], False))
        rows += [(ind, ln, False) for ln in lines[1:]]
        paras.append(rows)
    return paras


def _legend_walk(paras, lh: float):
    """Yield (y_offset, dx_px, text, bold); label + first text line share a baseline."""
    y = 0.0
    for i, rows in enumerate(paras):
        j = 0
        while j < len(rows):
            dx, t, b = rows[j]
            if b and i > 0 and j == 0 and len(rows) > 1:  # panel label shares the line with its text
                yield y, dx, t, True
                j += 1
                dx, t, b = rows[j]
            yield y, dx, t, b
            y += lh
            j += 1
        y += (0.25 if i == 0 else 0.30) * lh
    yield y, None, None, None


def legend_block(fig, title: str, body: list[str], top_in: float, left_in: float = 5 * MM,
                 right_in: float = 5 * MM, size: float = AX, line_h: float = 1.25) -> float:
    """Draw the canonical baked-in legend (MANUSCRIPT_PROTOCOL §2.3) below the panels.

    Line 1: bold ``Fig. N | Title.``; optional 1–2 sentence overview; then each panel on its
    own line opening with a bold ``a)``. ``top_in`` is the distance (inches) from the figure
    bottom at which the block starts. Returns the block height in inches.
    """
    W, H = fig.get_size_inches()
    width_px = (W - left_in - right_in) * fig.dpi
    lh = size * line_h / 72.0
    paras = _legend_layout(fig, title, body, width_px, size)
    last = 0.0
    for dy, dx, t, b in _legend_walk(paras, lh):
        if t is None:
            last = dy
            break
        fig.text((left_in + dx / fig.dpi) / W, (top_in - dy) / H, t, fontsize=size,
                 fontweight="bold" if b else "normal", va="top", ha="left")
    return last


def legend_height(title: str, body: list[str], width_in: float = FIG_W, size: float = AX,
                  line_h: float = 1.25, left_in: float = 5 * MM, right_in: float = 5 * MM) -> float:
    """Measure the legend block height on a scratch canvas (inches)."""
    f = plt.figure(figsize=(width_in, 2.0), dpi=300)
    width_px = (width_in - left_in - right_in) * f.dpi
    lh = size * line_h / 72.0
    h = 0.0
    for dy, dx, t, b in _legend_walk(_legend_layout(f, title, body, width_px, size), lh):
        if t is None:
            h = dy
    plt.close(f)
    return h + 0.05


def save(fig, stem: str) -> None:
    FIG_DIR.mkdir(exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, metadata={"Software": None})
    fig.savefig(FIG_DIR / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None,
                                                   "Creator": None})
    plt.close(fig)
    print(f"wrote figures/{stem}.png and figures/{stem}.pdf")


def broken_spectrum(ax, freqs, vals, **kw):
    """Plot a spectrum only on the evaluated bands; never bridge the un-evaluated gaps."""
    per = 1.0 / np.asarray(freqs)
    vals = np.asarray(vals)
    lbl = kw.pop("label", None)
    for i, (lo, hi) in enumerate((SB_LO, ON_BAND, SB_HI)):
        m = (per >= lo - 1e-6) & (per <= hi + 1e-6)
        o = np.argsort(per[m])
        ax.plot(per[m][o], vals[m][o], label=lbl if i == 0 else None, **kw)


def wrap(s: str, n: int) -> str:
    return "\n".join(textwrap.wrap(s, n))


def letter(fig, H: float, x_in: float, ytop_in: float, let: str, title: str | None = None) -> None:
    """Panel letter + italic subtitle at absolute inch coordinates (x from left, y from top)."""
    W = fig.get_size_inches()[0]
    fig.text(x_in / W, 1 - ytop_in / H, let, fontsize=PANEL, fontweight="bold", va="baseline", ha="left")
    if title:
        fig.text((x_in + 0.16) / W, 1 - ytop_in / H, title, fontsize=SUB, style="italic", va="baseline",
                 ha="left")


def sg(x: float, nd: int = 1, unit: str = "°") -> str:
    """Signed number with a true minus sign (U+2212)."""
    s = f"{x:+.{nd}f}"
    return s.replace("-", "−") + unit


def num(x: float, nd: int = 2) -> str:
    return f"{x:.{nd}f}".replace("-", "−")
