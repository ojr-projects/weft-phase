"""Extended Data Fig. 2 — How many events are needed: injected-signal power of the physical overlay and the
map-free estimator (rank-12 versus single-channel WW/SS) on real human development-set sequence.

Deterministic; reads only committed artifacts:
  results/sandbox_v07_null_and_power_audit.json   (development set; injected 10.3-bp signal)
  results/audit3_vault_summary.json               (locked-test in-window N and amplitude, for the rug)
Writes figures/edfig2_power.{png,pdf}.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

import figstyle_phase as S

S.setup()
v07 = S.load("sandbox_v07_null_and_power_audit.json")
a3s = S.load("audit3_vault_summary.json")
assert v07["split"].startswith("DEV_ONLY")
A2 = v07["A2_injected_10p3bp_power_curves"]
A1 = v07["A1_injected_10p3bp_power_curves"]
JOINT1 = "power_joint_p005_Rnb2_sign"
JOINT2 = "power_joint_all4"


def curve(block: dict, key: str) -> tuple[np.ndarray, np.ndarray]:
    ns = sorted(int(k.split("=")[1]) for k in block)
    return np.array(ns, float), np.array([block[f"N={n}"][key] for n in ns])


def n_at(block: dict, key: str, target: float = 0.8) -> float | None:
    """Smallest tested N whose power reaches ``target`` (no interpolation)."""
    x, y = curve(block, key)
    hit = x[y >= target]
    return float(hit[0]) if hit.size else None


# headline operating points used in the legend, read from the JSON
a2_10_n80 = n_at(A2["amp=0.10"], JOINT2)
a2_05_n80 = n_at(A2["amp=0.05"], JOINT2)
a2_02_n80 = n_at(A2["amp=0.02"], JOINT2)
# where both templates have appreciable power (>= 0.05), rank-12 is never behind WW/SS; checked, not assumed
_pairs = [(A1[M]["rank12"][a][n][JOINT1], A1[M]["WW-SS"][a][n][JOINT1]) for M in A1 for a in ("amp=0.05", "amp=0.10")
          for n in A1[M]["rank12"][a]]
assert all(r >= w for r, w in _pairs if max(r, w) >= 0.05)
assert sum(r < w for r, w in _pairs) == 1  # the single exception: M = 5 bp, 5%, N = 20,000 (0.008 vs 0.010)
r12_10 = A1["M5"]["rank12"]["amp=0.10"]
ww_10 = A1["M5"]["WW-SS"]["amp=0.10"]
assert (a2_10_n80, a2_05_n80, a2_02_n80) == (5000.0, 20000.0, 100000.0)
assert r12_10["N=100000"][JOINT1] == 0.96 and ww_10["N=100000"][JOINT1] == 0.532
assert r12_10["N=5000"][JOINT1] == 0.014

# locked-test physical arms: in-window N and amplitude (rug in panel a)
RUG = [(r["vault_a2_n"], r["vault_amp_f0"]) for r in a3s["physical_a2_arms"]]
RUG += [(r["vault_a2_n"], r["vault_amp_f0"]) for r in a3s["ojr_extension_cfdna_donors"]]
assert len(RUG) == 13 and all(n and n > 0 for n, _ in RUG)  # 10 Tier-1 + SBS7c + 2 extra plasma donors
n_rug = len(RUG)
amp_lo, amp_hi = min(a for _, a in RUG), max(a for _, a in RUG)

LEG_TITLE = ("Extended Data Fig. 2 | How many events are needed. Power to detect an injected 10.3-bp rotational "
             "signal on real human sequence, for the physical overlay and for the map-free estimator with the "
             "rank-12 template or the single-channel WW/SS template.")
LEG = [
    "How to read this figure. Each curve is the fraction of simulated experiments that pass the study's full "
    "detection criterion (P ≤ 0.05, narrowband selectivity R ≥ 2 and the correct rotational sign; the physical "
    "overlay also needs a positive lower 95% bound on the narrowband excess). Events were drawn from real "
    "development-set chromosomes and given a 10.3-bp modulation of known size (2%, 5% or 10% of the mean rate). "
    "The horizontal axis is the number of events on a log scale; the dashed line marks 80% power. Every value is "
    "listed in Supplementary Table S5 Part B.",
    f"(a) Physical overlay on a human nucleosome map. A 10% modulation reaches 80% power at about "
    f"{a2_10_n80:,.0f} in-window events, 5% at about {a2_05_n80:,.0f} and 2% at about {a2_02_n80:,.0f}. Ticks at the "
    f"top: the {n_rug} physical-overlay arms confirmed on the locked test set, placed at their in-window event count "
    f"(their amplitudes range from {100 * amp_lo:.0f}% to {100 * amp_hi:.0f}%, so they are context, not points on "
    "these curves).",
    "(b) Map-free estimator, central mask M = 5 bp (cancer and germline point events). Purple = rank-12 template, "
    "lilac = WW/SS; solid = 10% signal, dashed = 5%. Because it reads rotation from sequence alone, the map-free "
    "estimator needs roughly 10–20 times more events than the physical overlay: at 10% it reaches "
    f"{r12_10['N=50000'][JOINT1]:.2f} power at 50,000 events and {r12_10['N=100000'][JOINT1]:.2f} at 100,000, "
    f"but only {r12_10['N=5000'][JOINT1]:.3f} at 5,000. Wherever either template has appreciable power, rank-12 "
    f"is ahead of WW/SS on the same simulated events (10% signal, 100,000 events: {r12_10['N=100000'][JOINT1]:.2f} versus "
    f"{ww_10['N=100000'][JOINT1]:.2f}). This is the practical payoff of weighting all 16 dinucleotides.",
    "(c) The same comparison at the larger masks used for integration sites (M = 12 bp) and transcription-factor "
    "sites (M = 15 bp), 10% signal. The rank-12 advantage holds at every mask.",
]

leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 2.30
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
L = lambda x, y, l, t=None: S.letter(fig, H, x, y, l, t)  # noqa: E731


def ax_at(x, ytop, w, h, **kw):
    return fig.add_axes([x / S.FIG_W, (H - ytop - h) / H, w / S.FIG_W, h / H], **kw)


def frame(ax, xlabel: str) -> None:
    ax.set_xscale("log")
    ax.set_xlim(1500, 260000)
    ax.set_ylim(-0.02, 1.04)
    ax.axhline(0.8, color=S.INK, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xticks([2e3, 5e3, 1e4, 2e4, 5e4, 1e5, 2e5])
    ax.set_xticklabels(["2k", "5k", "10k", "20k", "50k", "100k", "200k"], fontsize=S.TICK)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.tick_params(labelsize=S.TICK, length=2.5)
    ax.set_xlabel(xlabel, fontsize=S.AX)
    ax.grid(axis="x", color=S.GRID, lw=0.5, which="major")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


# ------------------------------------------------------------------ (a) physical overlay
L(0.05, 0.17, "a", "Physical overlay")
ax = ax_at(0.55, 0.62, 1.85, 1.30)
frame(ax, "in-window events N")
ax.set_xlim(1500, 6.5e5)
ax.set_xticks([2e3, 5e3, 2e4, 1e5, 5e5])
ax.set_xticklabels(["2k", "5k", "20k", "100k", "500k"], fontsize=S.TICK)
assert max(n for n, _ in RUG) < 6.5e5
ax.set_ylabel("power (full criterion)", fontsize=S.AX)
shades = {"amp=0.02": "#BDBDBD", "amp=0.05": "#7F7F7F", "amp=0.10": S.INK}
for k, c in shades.items():
    x, y = curve(A2[k], JOINT2)
    ax.plot(x, y, color=c, lw=1.4, marker="o", ms=2.6, zorder=3)

for k, (xl, yl) in {"amp=0.10": (3300, 0.95), "amp=0.05": (11500, 0.52), "amp=0.02": (60000, 0.22)}.items():
    ax.text(xl, yl, f"{int(round(float(k[4:]) * 100))}%", fontsize=S.SMALL, color=shades[k], ha="left", va="center")
for n, amp in sorted(RUG):
    ax.plot([n, n], [1.0, 1.04], color="#555555", lw=0.8, clip_on=False, zorder=4)
ax.text(1500 * 1.03, 1.075, f"locked-test arms (n = {n_rug})", fontsize=S.SMALL - 0.4, color="#555555",
        va="bottom", ha="left")

# ------------------------------------------------------------------ (b) map-free, M = 5 bp
L(2.75, 0.17, "b", "Map-free, M = 5 bp")
ax = ax_at(3.20, 0.62, 1.85, 1.30)
frame(ax, "events N")
for tmpl, col in (("rank12", S.MAPFREE), ("WW-SS", S.WWSS)):
    for amp, ls in (("amp=0.10", "-"), ("amp=0.05", (0, (3, 1.6)))):
        x, y = curve(A1["M5"][tmpl][amp], JOINT1)
        ax.plot(x, y, color=col, lw=1.5, ls=ls, marker="o", ms=2.4, zorder=3)
from matplotlib.lines import Line2D  # noqa: E402
ax.legend(handles=[Line2D([], [], color=S.MAPFREE, lw=1.5, label="rank-12"),
                   Line2D([], [], color=S.WWSS, lw=1.5, label="WW/SS"),
                   Line2D([], [], color=S.INK, lw=1.0, label="10% signal"),
                   Line2D([], [], color=S.INK, lw=1.0, ls=(0, (3, 1.6)), label="5% signal")],
          loc="upper left", fontsize=S.SMALL, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, handlelength=2.0, borderaxespad=0.2)

# ------------------------------------------------------------------ (c) map-free, other masks, 10%
L(5.40, 0.17, "c", "Map-free, larger masks, 10%")
ax = ax_at(5.85, 0.62, 1.10, 1.30)
frame(ax, "events N")
ax.set_xlim(4000, 260000)
ax.set_xticks([1e4, 1e5])
ax.set_xticklabels(["10k", "100k"], fontsize=S.TICK)
for M, mk in (("M12", "o"), ("M15", "s")):
    for tmpl, col in (("rank12", S.MAPFREE), ("WW-SS", S.WWSS)):
        x, y = curve(A1[M][tmpl]["amp=0.10"], JOINT1)
        ax.plot(x, y, color=col, lw=1.2, marker=mk, ms=2.6, ls="-" if M == "M12" else (0, (1, 1)), zorder=3)
ax.text(2.5e5, 0.04, "● M = 12 bp\n■ M = 15 bp", fontsize=S.SMALL - 0.4, color=S.INK, va="bottom", ha="right")

S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
S.save(fig, "edfig2_power")
