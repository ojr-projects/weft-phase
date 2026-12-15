"""Figure 5 — pooled-signal diagnostics: nucleosome-assay GC bias and between-donor confounding.

Deterministic: every plotted value and every number printed on the canvas or in the legend is read
at run time from the committed endpoint artefacts listed below (no hand-typed results).

    investigations/structural_decomposition/results/corduroy_final_dev_benchmark.json     (development)
    investigations/structural_decomposition/results/corduroy_endpoints_val_dev.json       (validation)
    investigations/structural_decomposition/results/corduroy_endpoints_val_dev_addendum.json
                                                                       (validation, donor meta-regression)
    investigations/structural_decomposition/results/corduroy_endpoints_vault_final.json   (held-out test)

Run from the repository root:

    ~/micromamba/envs/chimera/bin/python scripts/plot_fig5.py
"""
from __future__ import annotations

import numpy as np
from matplotlib.patches import FancyArrowPatch, Rectangle

import figstyle_phase as fs
from figstyle_phase import AX, CTRL, INK, SMALL, TICK

MM = fs.MM
STEM = "fig5_diagnostics_gc_donor"
R = "investigations/structural_decomposition/results/"

# ---- figure-local semantic hues (Okabe-Ito family; phase hues are not used in this figure) ----
CHEM = "#009E73"     # H4S47C chemical cleavage dyads
MNASE = "#CC79A7"    # MNase dyads
MODEL = "#E69F00"    # donor-level covariate models (A1 lighter, A2 full)
A1C = fs.mix(MODEL, "white", 0.50)
A2C = MODEL
BC = "#9E9E9E"       # non-gating model B (neutral grey: cautionary only)
NULLC = "#BDBDBD"

SPLITS = ("dev", "val", "test")
SPLIT_NAME = {"dev": "Development", "val": "Validation", "test": "Test"}
COMPS = ("block_gc", "near_tss", "exonic", "ctcf_bound")
COMP_NAME = {"block_gc": "Block GC content", "near_tss": "Near TSS", "exonic": "Exonic",
             "ctcf_bound": "CTCF-bound"}
R2H = r"$R^2_{\mathrm{het}}$"
TAU2 = r"$\tau^2$"


def f3(x: float) -> str:
    return fs.sg(x, 3, "")


def pstr(p: float, floor: float) -> str:
    """p as text: floored values become 'p ≤ 0.001'; others to three decimals."""
    return f"p ≤ {floor:.3f}" if p <= floor + 1e-9 else f"p = {p:.3f}"


# --------------------------------------------------------------------------------------------
# data (read-only, asserted)
# --------------------------------------------------------------------------------------------
def collect() -> dict:
    dev = fs.load(R + "corduroy_final_dev_benchmark.json")
    val = fs.load(R + "corduroy_endpoints_val_dev.json")
    vad = fs.load(R + "corduroy_endpoints_val_dev_addendum.json")
    tst = fs.load(R + "corduroy_endpoints_vault_final.json")
    assert vad["meta"]["chroms"] == val["meta"]["chroms"], "validation addendum must cover the same chromosomes"
    for a, b in ((dev, val), (dev, tst), (val, tst)):
        assert not set(a["meta"]["chroms"]) & set(b["meta"]["chroms"]), "chromosome sets must be disjoint"

    gc = {s: d["endpoint_4_chem_minus_mnase_gc"]["compartments"] for s, d in zip(SPLITS, (dev, val, tst))}
    for s in SPLITS:
        assert set(gc[s]) == set(COMPS), gc[s].keys()
        for c in COMPS:
            for k in ("rho_chem", "rho_chem_ci95", "rho_mnase", "rho_mnase_ci95", "rho_diff_chem_minus_mnase",
                      "rho_diff_ci95_5mb_boot", "p_circ_shift_chem", "p_circ_shift_mnase", "p_circ_shift_diff",
                      "n_shared_10kb_blocks", "n_5mb_clusters"):
                assert k in gc[s][c], (s, c, k)
            x = gc[s][c]
            assert x["rho_chem_ci95"][0] <= x["rho_chem"] <= x["rho_chem_ci95"][1]
            assert x["rho_mnase_ci95"][0] <= x["rho_mnase"] <= x["rho_mnase_ci95"][1]
            assert abs(x["rho_diff_chem_minus_mnase"] - (x["rho_chem"] - x["rho_mnase"])) < 1e-9

    # circular-shift null size from the p-value floor (p = (1 + #exceed) / (n_shift + 1))
    allp = [gc[s][c][f"p_circ_shift_{t}"] for s in SPLITS for c in COMPS for t in ("chem", "mnase", "diff")]
    pfloor = min(allp)
    n_shift = int(round(1.0 / pfloor)) - 1
    assert n_shift == 999, n_shift  # cross-check with the runner's n_shifts=999
    for p in allp:  # every p must be on the (1 + j) / 1000 lattice
        assert abs(p * (n_shift + 1) - round(p * (n_shift + 1))) < 1e-6

    meta = {"dev": dev["endpoint_3b_sbs17b_confound_attribution"],
            "val": vad["endpoint_3b_sbs17b_confound_attribution"],
            "test": tst["endpoint_3b_sbs17b_confound_attribution"]}
    het = {"dev": dev["endpoint_3_sbs17b_donor_het"], "val": val["endpoint_3_sbs17b_donor_het"],
           "test": tst["endpoint_3_sbs17b_donor_het"]}
    for s in SPLITS:
        m = meta[s]
        for k in ("tau2_dl_null", "k_donors_valid_dl", "model_A1_pure_tech_purity", "model_A2_tech_plus_comp",
                  "model_B_tech_comp_plus_biology"):
            assert k in m, (s, k)
        # the donor meta-regression starts from the same no-covariate DerSimonian-Laird tau^2
        assert abs(m["tau2_dl_null"] - het[s]["global_tau2_dl"]["tau2_dl"]) < 1e-12, s
        assert m["k_donors_valid_dl"] == het[s]["global_tau2_dl"]["n_donors_valid_dl"]
        a1, a2, b = (m["model_A1_pure_tech_purity"], m["model_A2_tech_plus_comp"],
                     m["model_B_tech_comp_plus_biology"])
        for mod in (a1, a2, b):
            assert abs(mod["r2_het"] - max(0.0, 1 - mod["tau2_resid"] / m["tau2_dl_null"])) < 1e-9
        assert abs(a2["delta_r2_het_above_A1"] - (a2["r2_het"] - a1["r2_het"])) < 1e-9
        assert abs(b["delta_r2_het_above_A2"] - (b["r2_het"] - a2["r2_het"])) < 1e-9
        assert (a1["df_model"], a2["df_model"], b["df_model"]) == (5, 12, 18)
        assert b["added_block_df"] == 6 and a2["added_comp_df"] == 7
    # the model B column block (6 terms) is identical in all three sets
    feats = [d["endpoint_3b_sbs17b_confound_attribution"]["model_B_tech_comp_plus_biology"]["features"]
             for d in (dev, vad, tst)]
    assert feats[0] == feats[1] == feats[2] and len(feats[0]) == 19
    pp_floor = 1.0 / 1001.0  # 1,000 covariate-row permutations: smallest attainable p

    return dict(gc=gc, meta=meta, het=het, pfloor=pfloor, n_shift=n_shift, pp_floor=pp_floor)


# --------------------------------------------------------------------------------------------
# panels
# --------------------------------------------------------------------------------------------
def panel_a(ax, D) -> None:
    """Schematic (mm coordinates): 10-kb blocks, rotational amplitude per assay, circular-shift null,
    5-Mb cluster bootstrap. Values are illustrative, not data."""
    n, cw, x0 = 30, 1.80, 12.5
    i = np.arange(n)
    gcv = 0.5 + 0.30 * np.sin(2 * np.pi * i / n * 1.3 + 0.4) + 0.12 * np.sin(2 * np.pi * i / n * 4.1)
    gcv = (gcv - gcv.min()) / (gcv.max() - gcv.min())
    cmap = lambda v: fs.mix("#F4EBDD", "#5B4636", 0.15 + 0.80 * v)  # noqa: E731  sand -> umber (GC)

    def strip(y, vals, h=2.6):
        for j, v in enumerate(vals):
            ax.add_patch(Rectangle((x0 + j * cw, y), cw * 0.92, h, fc=cmap(v), ec="none"))

    H = ax.get_ylim()[1]
    y_gc = H - 6.0
    strip(y_gc, gcv)
    ax.text(x0 - 1.0, y_gc + 1.3, "GC", fontsize=SMALL, ha="right", va="center")
    ax.text(x0, y_gc + 3.6, "one chromosome cut into 10-kb blocks", fontsize=SMALL, ha="left", va="bottom",
            color="#555555")
    # rotational amplitude tracks: chemical rises with GC, MNase falls (illustrative)
    for k, (col, sgn, lab) in enumerate(((CHEM, +1, "H4S47C"), (MNASE, -1, "MNase"))):
        yb = y_gc - 7.2 - k * 6.4
        amp = 0.5 + sgn * 0.42 * (gcv - 0.5) + 0.10 * np.sin(i * 2.7 + k)
        for j, v in enumerate(amp):
            ax.add_patch(Rectangle((x0 + j * cw, yb), cw * 0.70, 4.6 * v, fc=col, ec="none", alpha=0.9))
        ax.plot([x0, x0 + n * cw], [yb, yb], color=INK, lw=0.4)
        ax.text(x0 - 1.0, yb + 1.6, lab, fontsize=SMALL, ha="right", va="center", color=col, fontweight="bold")
    ax.text(x0 + n * cw + 1.0, y_gc - 7.2 + 2.0, "rotational\namplitude", fontsize=SMALL, ha="left",
            va="center", linespacing=1.0, color="#555555")
    # circular shift
    sh = 11
    y_sh = y_gc - 25.0
    strip(y_sh, np.roll(gcv, sh))
    ax.text(x0 - 1.0, y_sh + 1.3, "GC", fontsize=SMALL, ha="right", va="center")
    ax.add_patch(FancyArrowPatch((x0 + (n - 2) * cw, y_sh + 4.0), (x0 + 3 * cw, y_sh + 4.0),
                                 connectionstyle="arc3,rad=0.16", arrowstyle="-|>", mutation_scale=6,
                                 lw=0.7, color=INK))
    ax.text(x0 + n * cw / 2, y_sh + 6.9, f"null: rotate GC track by ≥ 5 Mb, {D['n_shift']} times",
            fontsize=SMALL, ha="center", va="bottom", color=INK,
            bbox=dict(fc="white", ec="none", pad=0.3))
    ax.text(x0 + n * cw + 1.0, y_sh + 1.3, "keeps isochore\nautocorrelation", fontsize=SMALL, ha="left",
            va="center", linespacing=1.0, color="#555555")
    # 5-Mb clusters for the bootstrap
    y_cl = y_sh - 4.0
    for g in range(0, n, 6):
        xa, xb = x0 + g * cw, x0 + (g + 6) * cw - cw * 0.08
        ax.plot([xa, xa, xb, xb], [y_cl + 1.0, y_cl, y_cl, y_cl + 1.0], color="#777777", lw=0.5)
    ax.text(x0 + n * cw / 2, y_cl - 1.0, "5-Mb clusters resampled whole for 95% CIs", fontsize=SMALL,
            ha="center", va="top", color="#555555")


def _ci(ax, y, lo, hi, x, col, ms, filled=True, lw=0.9, z=3):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="butt", zorder=z)
    ax.plot([x], [y], "o", ms=ms, mfc=col if filled else "white", mec=col, mew=0.9, zorder=z + 1)


def panel_b(axL, axR, D) -> None:
    """Block GC content: chemical vs MNase rank correlation, then the difference, in three chromosome sets."""
    gc = D["gc"]
    ys = {"dev": 2.0, "val": 1.0, "test": 0.0}
    for s in SPLITS:
        x = gc[s]["block_gc"]
        y = ys[s]
        bold = s == "test"
        ms = 4.2 if bold else 3.2
        axL.plot([x["rho_mnase"], x["rho_chem"]], [y, y], color="#9A9A9A", lw=0.8, zorder=2)
        _ci(axL, y + 0.12, *x["rho_chem_ci95"], x["rho_chem"], CHEM, ms, filled=bold)
        _ci(axL, y - 0.12, *x["rho_mnase_ci95"], x["rho_mnase"], MNASE, ms, filled=bold)
        axL.text(x["rho_chem_ci95"][1] + 0.004, y + 0.12, f3(x["rho_chem"]), fontsize=SMALL, va="center",
                 ha="left", color=CHEM, fontweight="bold" if bold else "normal")
        axL.text(x["rho_mnase_ci95"][0] - 0.004, y - 0.12, f3(x["rho_mnase"]), fontsize=SMALL, va="center",
                 ha="right", color=MNASE, fontweight="bold" if bold else "normal")
        # difference forest
        d, (lo, hi) = x["rho_diff_chem_minus_mnase"], x["rho_diff_ci95_5mb_boot"]
        _ci(axR, y, lo, hi, d, INK, ms, filled=bold, lw=1.1)
        axR.text(hi + 0.006, y, f"{f3(d)}", fontsize=SMALL, va="center", ha="left",
                 fontweight="bold" if bold else "normal")
        axR.text(hi + 0.006, y - 0.30, f"{lo:.3f}–{hi:.3f}", fontsize=SMALL - 0.5, va="center", ha="left",
                 color="#555555")
    for ax in (axL, axR):
        ax.set_ylim(-0.55, 2.55)
        ax.axvline(0, color=INK, lw=0.6, zorder=1)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axL.set_yticks([ys[s] for s in SPLITS])
    labs = [f"{SPLIT_NAME[s]}\n{gc[s]['block_gc']['n_shared_10kb_blocks']:,} blocks" for s in SPLITS]
    axL.set_yticklabels(labs, fontsize=TICK, linespacing=1.05)
    axL.get_yticklabels()[2].set_fontweight("bold")
    axR.set_yticks([])
    axL.set_xlim(-0.115, 0.13)
    axL.set_xticks([-0.1, -0.05, 0, 0.05, 0.1])
    axL.set_xticklabels([fs.num(t, 2) if t else "0" for t in (-0.1, -0.05, 0, 0.05, 0.1)])
    axL.set_xlabel("ρ with block GC content", linespacing=1.05)
    axR.set_xlim(0, 0.27)
    axR.set_xticks([0, 0.1])
    axR.set_xticklabels(["0", "0.1"])
    axR.set_xlabel("Δρ, chemical − MNase", linespacing=1.05, x=0.38)
    axR.spines["bottom"].set_bounds(0, 0.15)
    top = gc["test"]["block_gc"]
    pmax = max(gc[s]["block_gc"]["p_circ_shift_diff"] for s in SPLITS)
    axR.text(0.118, 2.55, f"all sets {pstr(pmax, D['pfloor'])}", fontsize=SMALL, ha="center", va="bottom",
             color=INK)
    axL.text(top["rho_chem"], 2.62, "H4S47C chemical", color=CHEM, fontsize=SMALL, fontweight="bold",
             ha="center", va="bottom")
    axL.text(top["rho_mnase"], 2.62, "MNase", color=MNASE, fontsize=SMALL, fontweight="bold",
             ha="center", va="bottom")


def panel_c(ax, D) -> None:
    """Held-out test chromosomes: the same contrast for block GC content and three exploratory compartments."""
    t = D["gc"]["test"]
    ys = {c: 3 - k for k, c in enumerate(COMPS)}
    for c in COMPS:
        x, y = t[c], ys[c]
        prim = c == "block_gc"
        ax.plot([x["rho_mnase"], x["rho_chem"]], [y, y], color="#9A9A9A", lw=0.8, zorder=2)
        sig_c = x["p_circ_shift_chem"] <= 0.05
        _ci(ax, y + 0.13, *x["rho_chem_ci95"], x["rho_chem"], CHEM, 3.6, filled=sig_c)
        _ci(ax, y - 0.13, *x["rho_mnase_ci95"], x["rho_mnase"], MNASE, 3.6,
            filled=x["p_circ_shift_mnase"] <= 0.05)
        if not sig_c:
            ax.text(x["rho_chem_ci95"][1] + 0.004, y + 0.13,
                    f"ρ = {f3(x['rho_chem'])}, {pstr(x['p_circ_shift_chem'], D['pfloor'])}",
                    fontsize=SMALL, va="center", ha="left", color=CHEM)
    ax.axhspan(0.5, 2.5, color="#F3F3F3", zorder=0, lw=0)
    ax.text(0.0945, 1.5, "exploratory", fontsize=SMALL, style="italic", color="#666666", ha="right",
            va="center", rotation=90)
    ax.axvline(0, color=INK, lw=0.6, zorder=1)
    ax.set_yticks([ys[c] for c in COMPS])
    ax.set_yticklabels([COMP_NAME[c] for c in COMPS], fontsize=TICK)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.5, 3.5)
    ax.set_xlim(-0.07, 0.096)
    ax.set_xticks([-0.05, 0, 0.05])
    ax.set_xticklabels(["−0.05", "0", "0.05"])
    ax.set_xlabel("Rank correlation with block feature (ρ),\nheld-out test chromosomes", linespacing=1.05)


def panel_d(ax, D) -> None:
    """Circular-shift exceedance ledger: every compartment x assay x chromosome set."""
    gc, pf = D["gc"], D["pfloor"]
    tests = (("chem", "H4S47C"), ("mnase", "MNase"), ("diff", "Δρ"))
    cw, rh, gap = 1.0, 1.0, 0.45
    xs = {}
    for si, s in enumerate(SPLITS):
        for ti, (t, _) in enumerate(tests):
            xs[(s, t)] = si * (3 * cw + gap) + ti * cw
    for ri, c in enumerate(COMPS):
        y = len(COMPS) - 1 - ri
        for s in SPLITS:
            for t, _ in tests:
                p = gc[s][c][f"p_circ_shift_{t}"]
                x = xs[(s, t)]
                if p <= pf + 1e-9:
                    fc, tc, txt = "#3A3A3A", "white", ""
                elif p <= 0.01:
                    fc, tc, txt = "#8C8C8C", "white", f"{p:.3f}"
                elif p <= 0.05:
                    fc, tc, txt = "#CFCFCF", INK, f"{p:.3f}"
                else:
                    fc, tc, txt = "white", INK, f"{p:.3f}"
                edge = CHEM if t == "chem" else MNASE if t == "mnase" else INK
                ax.add_patch(Rectangle((x + 0.05, y + 0.05), cw - 0.1, rh - 0.1, fc=fc, ec=edge, lw=0.6))
                if txt:
                    ax.text(x + cw / 2, y + rh / 2, txt, fontsize=SMALL - 1.2, ha="center", va="center", color=tc)
        ax.text(-0.15, y + rh / 2, COMP_NAME[c], fontsize=TICK, ha="right", va="center",
                fontweight="bold" if c == "block_gc" else "normal")
    ax.text(-0.15, 1.5 * rh + 0.5, "", fontsize=SMALL)
    top = len(COMPS)
    for s in SPLITS:
        x0 = xs[(s, "chem")]
        ax.text(x0 + 1.5 * cw, top + 1.85, SPLIT_NAME[s], fontsize=TICK, ha="center", va="bottom",
                fontweight="bold" if s == "test" else "normal")
        for t, lab in tests:
            ax.text(xs[(s, t)] + cw / 2, top + 0.10, lab, fontsize=SMALL - 0.8, ha="center", va="bottom",
                    color=CHEM if t == "chem" else MNASE if t == "mnase" else INK,
                    rotation=0 if t == "diff" else 90)
    # bracket marking the exploratory rows
    xr = xs[("test", "diff")] + cw + 0.25
    ax.plot([xr, xr + 0.2, xr + 0.2, xr], [0.08, 0.08, 2.92, 2.92], color="#888888", lw=0.5)
    ax.text(xr + 0.45, 1.5, "exploratory", fontsize=SMALL, style="italic", color="#666666", rotation=90,
            ha="left", va="center")
    # key
    ky = -0.55
    keys = ((f"≤ {pf:.3f}", "#3A3A3A"), ("≤ 0.01", "#8C8C8C"), ("≤ 0.05", "#CFCFCF"), ("> 0.05", "white"))
    kx = 0.0
    ax.text(kx, ky, "p:", fontsize=SMALL, ha="left", va="center")
    kx += 0.7
    for lab, col in keys:
        ax.add_patch(Rectangle((kx, ky - 0.28), 0.56, 0.56, fc=col, ec="#666666", lw=0.4))
        ax.text(kx + 0.75, ky, lab, fontsize=SMALL, ha="left", va="center")
        kx += 2.55
    ax.set_xlim(-0.2, xr + 1.2)
    ax.set_ylim(-1.0, top + 2.5)
    ax.axis("off")


def panel_e(ax, D) -> None:
    """Sequential DerSimonian-Laird attenuation of between-donor variance (held-out test set waterfall,
    development and validation levels as ghost markers)."""
    stages = ("null", "A1", "A2", "B")
    lab = {"null": "No\ncovariates", "A1": "+ technical\n(Model A1)", "A2": "+ composition\n(Model A2)",
           "B": "+ tumour type,\nco-signatures\n(Model B)"}

    def levels(s):
        m = D["meta"][s]
        return [m["tau2_dl_null"], m["model_A1_pure_tech_purity"]["tau2_resid"],
                m["model_A2_tech_plus_comp"]["tau2_resid"], m["model_B_tech_comp_plus_biology"]["tau2_resid"]]

    L = levels("test")
    m = D["meta"]["test"]
    ci = D["het"]["test"]["global_tau2_dl"]["tau2_dl_ci95"]
    w = 0.62
    cols = [NULLC, A1C, A2C, BC]
    # first bar: full no-covariate tau^2 with its bootstrap CI
    ax.bar(0, L[0], width=w, color=NULLC, ec="none", zorder=2)
    ax.plot([0, 0], ci, color=INK, lw=0.8, zorder=3)
    ax.plot([-0.08, 0.08], [ci[0]] * 2, color=INK, lw=0.8, zorder=3)
    ax.plot([-0.08, 0.08], [ci[1]] * 2, color=INK, lw=0.8, zorder=3)
    for k in (1, 2, 3):
        lo, hi = sorted((L[k - 1], L[k]))
        # remaining variance (solid, light) + the slice removed (or added) by this step
        ax.bar(k, L[k], width=w, color=fs.mix(cols[k], "white", 0.55), ec="none", zorder=2)
        ax.bar(k, hi - lo, bottom=lo, width=w, color=cols[k], ec="none", zorder=2,
               hatch="////" if k == 3 else None)
        ax.plot([k - 1 + w / 2, k - w / 2], [L[k - 1]] * 2, color="#777777", lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    # residual level labels with R2_het
    r2 = {1: m["model_A1_pure_tech_purity"]["r2_het"], 2: m["model_A2_tech_plus_comp"]["r2_het"],
          3: m["model_B_tech_comp_plus_biology"]["r2_het"]}
    for k in (1, 2, 3):
        top = max(L[k - 1], L[k])
        ax.text(k, top + 0.0011, f"{R2H} = {r2[k]:.2f}", fontsize=SMALL, ha="center", va="bottom",
                fontweight="bold" if k == 2 else "normal", color=INK)
    ax.text(0.0, ci[1] + 0.0011, f"{TAU2} = {L[0]:.4f}", fontsize=SMALL, ha="center", va="bottom")
    # ghost markers: development and validation levels
    for s, mk in (("dev", "D"), ("val", "s")):
        Ls = levels(s)
        ax.plot(range(4), Ls, mk, ms=2.6, mfc="white", mec="#555555", mew=0.6, zorder=4, ls="none")
    ax.plot([], [], "D", ms=2.6, mfc="white", mec="#555555", mew=0.6, label="development")
    ax.plot([], [], "s", ms=2.6, mfc="white", mec="#555555", mew=0.6, label="validation")
    ax.legend(loc="upper center", bbox_to_anchor=(0.47, 1.02), fontsize=SMALL, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25,
              title="other chromosome sets", title_fontsize=SMALL)
    # I² from the same DerSimonian–Laird fit and donor set as τ² (the permutation I² uses all donors)
    g = D["het"]["test"]["global_tau2_dl"]
    assert g["n_donors_valid_dl"] == m["k_donors_valid_dl"]
    ax.text(3.45, 0.055,
            f"{m['k_donors_valid_dl']} donors\nI² = {g['i2_dl_pct']:.1f}%",
            fontsize=SMALL, ha="right", va="top", linespacing=1.15)
    ax.set_xticks(range(4))
    ax.set_xticklabels([lab[s] for s in stages], fontsize=TICK - 0.3, linespacing=1.0)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 0.056)
    ax.set_yticks([0, 0.01, 0.02, 0.03, 0.04, 0.05])
    ax.set_yticklabels(["0", "0.01", "0.02", "0.03", "0.04", "0.05"])
    ax.set_ylabel(f"Between-donor variance ({TAU2})")


def panel_f(axS, axB, D) -> None:
    """Variance explained across chromosome sets (A1, A2; top) and the model B increment (bottom),
    sharing one chromosome-set axis."""
    M = D["meta"]
    xs = np.arange(3)
    for key, col, nm in (("model_A1_pure_tech_purity", A1C, "A1"), ("model_A2_tech_plus_comp", A2C, "A2")):
        v = [M[s][key]["r2_het"] for s in SPLITS]
        axS.plot(xs, v, "-", color=col, lw=1.4, zorder=2)
        for i, (x, y) in enumerate(zip(xs, v)):
            last = i == 2
            axS.plot(x, y, "o", ms=4.8 if last else 3.4, mfc=col if last else "white", mec=col, mew=1.0, zorder=3)
            if nm == "A2" and last:
                axS.text(x + 0.12, y, f"{y:.2f}", fontsize=AX + 2.0, fontweight="bold", ha="left",
                         va="center", color=INK)
            else:
                dy = 0.06 if nm == "A2" else -0.06
                axS.text(x, y + dy, f"{y:.2f}", fontsize=SMALL, ha="center",
                         va="bottom" if dy > 0 else "top", color="#444444")
        axS.text(-0.14, v[0], f"Model {nm}", fontsize=SMALL, ha="right", va="center",
                 color=fs.mix(col, INK, 0.35), fontweight="bold")
    for ax in (axS, axB):
        ax.set_xlim(-1.15, 2.85)
        ax.set_xticks(xs)
    axS.set_xticklabels([])
    axS.tick_params(axis="x", length=0)
    axS.spines["bottom"].set_visible(False)
    axS.set_ylim(0, 1.0)
    axS.set_yticks([0, 0.5, 1.0])
    axS.set_yticklabels(["0", "0.5", "1"])
    axS.set_ylabel(f"Explained ({R2H})")

    # model B increment per chromosome set, on the same x positions
    for i, s in enumerate(SPLITS):
        b = M[s]["model_B_tech_comp_plus_biology"]
        d, p = b["delta_r2_het_above_A2"], b["added_block_p_perm_1000"]
        axB.bar(i, d, width=0.34, color=BC if p <= 0.05 else "white", ec=fs.mix(BC, INK, 0.3), lw=0.7,
                hatch=None if p <= 0.05 else "////", zorder=2)
        axB.text(i + 0.22, max(d, 0) + 0.004, f"{f3(d)}", fontsize=SMALL, ha="left", va="bottom",
                 fontweight="bold" if s == "test" else "normal")
        axB.text(i + 0.22, max(d, 0) - 0.002, pstr(p, D["pp_floor"]), fontsize=SMALL - 0.4, ha="left",
                 va="top", color="#555555")
    axB.axhline(0, color=INK, lw=0.6)
    axB.spines["bottom"].set_visible(False)
    axB.set_ylim(-0.02, 0.06)
    axB.set_yticks([0, 0.05])
    axB.set_yticklabels(["0", "0.05"])
    axB.set_ylabel(f"Δ{R2H}", linespacing=1.0)
    axB.set_xticklabels([f"{SPLIT_NAME[s]}\n{M[s]['k_donors_valid_dl']} donors" for s in SPLITS],
                        fontsize=TICK, linespacing=1.05)
    axB.get_xticklabels()[2].set_fontweight("bold")
    axB.tick_params(axis="x", length=0, pad=3)
    axB.text(-1.10, 0.058, "Model B increment:\ninconsistent, no\nbiological claim", fontsize=SMALL,
             style="italic", ha="left", va="top", color="#555555", linespacing=1.05)


# --------------------------------------------------------------------------------------------
# legend
# --------------------------------------------------------------------------------------------
def legend_text(D) -> tuple[str, list[str]]:
    gc, M, het = D["gc"], D["meta"], D["het"]
    t = gc["test"]["block_gc"]
    pf = D["pfloor"]
    ex = gc["test"]["exonic"]
    mt = M["test"]
    a1t, a2t, bt = (mt["model_A1_pure_tech_purity"], mt["model_A2_tech_plus_comp"],
                    mt["model_B_tech_comp_plus_biology"])
    a2 = {s: M[s]["model_A2_tech_plus_comp"]["r2_het"] for s in SPLITS}
    bb = {s: M[s]["model_B_tech_comp_plus_biology"] for s in SPLITS}
    h = het["test"]
    lo, hi = t["rho_diff_ci95_5mb_boot"]
    tci = h["global_tau2_dl"]["tau2_dl_ci95"]
    title = ("Fig. 5 | Pooled-signal diagnostics expose an assay-specific GC bias and technical and "
             "composition confounding of between-donor differences.")
    over = ("Rotational amplitude is the strength of the 10-bp nucleosome rotational signal; development, frozen "
            "held-out validation and frozen held-out test chromosomes are disjoint sets.")
    body = [
        over,
        "a) Schematic (illustrative values): each 10-kb block's GC content is rank-correlated with each assay's "
        f"rotational amplitude; the null rotates the GC track around its chromosome by at least 5 Mb, "
        f"{D['n_shift']} times, keeping GC isochores intact, and 95% confidence intervals resample whole 5-Mb "
        "clusters.",
        "b) H4S47C chemical-cleavage dyads (green) and MNase dyads (pink) lean in opposite directions with block "
        f"GC content (filled: test, ρ = {f3(t['rho_chem'])} and {f3(t['rho_mnase'])}; "
        f"Δρ = {f3(t['rho_diff_chem_minus_mnase'])}, 95% CI {f3(lo)} to {f3(hi)}), replicating in all three "
        f"sets ({pstr(max(gc[s]['block_gc']['p_circ_shift_diff'] for s in SPLITS), pf)}).",
        "c) The same contrast on test chromosomes for three exploratory block annotations (shaded); open "
        f"markers are not significant (exonic chemical ρ = {f3(ex['rho_chem'])}, "
        f"{pstr(ex['p_circ_shift_chem'], pf)}).",
        "d) Circular-shift p-values for every annotation, assay and set; dark cells beat all "
        f"{D['n_shift']} shifted copies.",
        "e) Between-donor variance of SBS17b rotational amplitude on test chromosomes "
        f"(τ² = {mt['tau2_dl_null']:.4f}, 95% CI {tci[0]:.3f} to {tci[1]:.3f}) shrinks as random-effects "
        "meta-regression adds donor-level terms: Model A1, technical (cohort, signature fraction, assignment "
        "confidence and accuracy, mutation count); Model A2, plus sequence composition of each donor's "
        "mutations (GC, genic, near-TSS, on-dyad, hotspot, CTT context); Model B, plus tumour type, SBS17a "
        "and SBS18. Open markers: development and validation levels.",
        f"f) R²ₕₑₜ, the share of between-donor variance explained, shrinks from development to test "
        f"({a2['dev']:.2f}, {a2['val']:.2f}, {a2['test']:.2f} for Model A2) but stays large. The Model B "
        "increments (bars, with permutation p-values) are inconsistent across chromosome sets and support no biological claim in either "
        "direction.",
    ]
    assert a2["test"] == a2t["r2_het"] and bt is not None
    return title, body


# --------------------------------------------------------------------------------------------
def main() -> None:
    fs.setup()
    D = collect()
    title, body = legend_text(D)
    P = 160.0  # panel block height (mm)
    leg = fs.legend_height(title, body)
    H = P * MM + leg + 2.0 * MM
    fig = fs.plt.figure(figsize=(fs.FIG_W, H), dpi=300)

    # row 1: a schematic | b GC contrast across sets
    axa = fs.mm_axes(fig, H, 2.0, 6.0, 74.0, 50.0, data=True)
    panel_a(axa, D)
    fs.mm_letter(fig, H, 2.0, 5.0, "a", "Block-level GC diagnostic")
    axbL = fs.mm_axes(fig, H, 103.0, 10.0, 44.0, 36.0)
    axbR = fs.mm_axes(fig, H, 150.0, 10.0, 25.0, 36.0)
    panel_b(axbL, axbR, D)
    fs.mm_letter(fig, H, 80.0, 5.0, "b", "Opposite GC bias of the two assays")

    # row 2: c exploratory compartments (test) | d p-value ledger
    axc = fs.mm_axes(fig, H, 24.0, 66.0, 62.0, 27.0)
    panel_c(axc, D)
    fs.mm_letter(fig, H, 2.0, 63.0, "c", "Test chromosomes, by block annotation")
    axd = fs.mm_axes(fig, H, 112.0, 64.0, 66.0, 38.0, data=False)
    panel_d(axd, D)
    fs.mm_letter(fig, H, 92.0, 63.0, "d", f"Circular-shift null, {D['n_shift']} shifts")

    # row 3: e waterfall | f R2 across sets + model B
    axe = fs.mm_axes(fig, H, 14.0, 113.0, 72.0, 34.0)
    panel_e(axe, D)
    fs.mm_letter(fig, H, 2.0, 109.0, "e", "Stepwise attenuation of donor variance")
    axfS = fs.mm_axes(fig, H, 112.0, 113.0, 64.0, 21.0)
    axfB = fs.mm_axes(fig, H, 112.0, 136.0, 64.0, 12.0)
    panel_f(axfS, axfB, D)
    fs.mm_letter(fig, H, 92.0, 109.0, "f", "Replication across chromosome sets")

    fs.legend_block(fig, title, body, top_in=H - P * MM)
    fs.save(fig, STEM)
    print(f"canvas: 180 x {H / MM:.1f} mm (legend {leg / MM:.1f} mm)")


if __name__ == "__main__":
    main()
