"""Stipulation-S1 figure & report generator for the Masked Local Physical Benchmark.

Renders two 180-mm, 300-dpi composites via ``scripts/figstyle_phase.py`` (bold lowercase
panel letters, italic subtitles, #BDBDBD hairline, baked-in 7.0-pt hanging-indent legends)
and programmatically generates ``docs/latent_nucleosome_coordinates/09_MASKED_LOCAL_BENCHMARK_REPORT.md``.
Zero bare ``assert`` statements (``python3 -O`` safe), zero hard-coded result literals.
"""
from __future__ import annotations

import argparse, hashlib, json, math, sys
from pathlib import Path
from typing import Any
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT), str(REPO_ROOT / "scripts")):
    if _p not in sys.path: sys.path.insert(0, _p)

import figstyle_phase as fs  # noqa: E402
from investigations.latent_nucleosome.guard_and_manifest import check_path_allowed  # noqa: E402

OUT_DIR = REPO_ROOT / "results" / "latent_nucleosome" / "masked_local"
SPEC_JSON, BENCH_JSON, OOF_JSON = OUT_DIR / "frozen_spec_and_feasibility.json", OUT_DIR / "masked_local_dev_benchmark.json", OUT_DIR / "oof_summary_deidentified.json"
REPORT_MD = REPO_ROOT / "docs" / "latent_nucleosome_coordinates" / "09_MASKED_LOCAL_BENCHMARK_REPORT.md"
MM = fs.MM
C_BLUE, C_VERM, C_TEAL, C_GOLD, C_PINK, C_SKY, C_INK, C_GRAY = fs.IN, fs.OUT, fs.GREEN, fs.AMBER, "#CC79A7", "#56B4E9", fs.INK, fs.NAKED
HOLE_ARMS = ("Full", "H5", "H10", "H12", "H15", "H20", "H25")
HOLE_M = (0, 5, 10, 12, 15, 20, 25)
OS_ARMS = ("L12", "R12", "Joint12", "Remote_L_60", "Remote_R_60", "Remote_L_73", "Remote_R_73", "Remote_L_90", "Remote_R_90")
OS_SHORT = ("L12", "R12", "Joint", "L60", "R60", "L73", "R73", "L90", "R90")


def _sg(x: float, nd: int = 2) -> str: return f"{float(x):+.{nd}f}".replace("-", "−")
def _nm(x: float, nd: int = 2) -> str: return f"{float(x):.{nd}f}".replace("-", "−")
def _m3(x: float, nd: int = 2, signed: bool = True) -> str:
    return (_sg(1e3 * float(x), nd) if signed else _nm(1e3 * float(x), nd)) + " × 10⁻³"
def _pct(x: float | None, nd: int = 1) -> str: return "suppressed" if x is None else f"{100.0 * float(x):.{nd}f}%"
def _ci3(ci: list[float], nd: int = 2) -> str: return f"[{_sg(1e3 * ci[0], nd)}, {_sg(1e3 * ci[1], nd)}]"
def _sha16(p: Path) -> str:
    if not p.is_file(): return "MISSING"
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
    return h.hexdigest()[:16]

def _pad_ylim(ax: Any, vals: list[float], top_pad: float = 0.30, bot_pad: float = 0.14) -> None:
    fin = [float(v) for v in vals if math.isfinite(float(v))]
    if fin:
        lo, hi = min(fin), max(fin); sp = max(hi - lo, 1e-6)
        ax.set_ylim(lo - bot_pad * sp, hi + top_pad * sp)

def _new_panel(fig: Any, h_in: float, lx: float, ly: float, let: str, sub: str, ax_x: float, ax_y: float, w: float, h: float) -> Any:
    fs.mm_letter(fig, h_in, lx, ly, let, sub)
    ax = fs.mm_axes(fig, h_in, ax_x, ax_y, w, h)
    ax.grid(True, color=fs.GRID, lw=0.45, ls="--", zorder=0); ax.set_axisbelow(True)
    return ax

def _new_canvas(p_mm: float, title: str, body: list[str]) -> tuple[Any, float]:
    h_in = p_mm * MM + fs.legend_height(title, body) + 2.5 * MM
    return fs.plt.figure(figsize=(fs.FIG_W, h_in), dpi=300), h_in

def _save_png(fig: Any, h_in: float, p_mm: float, title: str, body: list[str], out_png: Path) -> None:
    fs.legend_block(fig, title, body, top_in=h_in - p_mm * MM)
    check_path_allowed(out_png); out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw(); r, (w_px, h_px) = fig.canvas.get_renderer(), fig.canvas.get_width_height()
    clipped = [t.get_text() for t in fig.findobj(fs.plt.Text) if t.get_visible() and t.get_text().strip() and (lambda b: b.x0 < -1.0 or b.y0 < -1.0 or b.x1 > w_px + 1.0 or b.y1 > h_px + 1.0)(t.get_window_extent(r))]
    if clipped:
        fs.plt.close(fig); raise RuntimeError(f"Text clipped by canvas in {out_png.name}: {clipped[:6]}")
    fig.savefig(out_png, dpi=300, metadata={"Software": None}); fs.plt.close(fig)

def _err_from_ci(est: float, ci: list[float], scale: float = 1e3) -> tuple[float, float]:
    return max(0.0, scale * (est - ci[0])), max(0.0, scale * (ci[1] - est))


def _fig1_legend(spec: dict[str, Any], bench: dict[str, Any]) -> tuple[str, list[str]]:
    hn, hc, yp, xf = bench["human_distal_noncoding"], bench["human_coding_panels"], bench["yeast_calibration_panel"], bench["cross_species_transfer"]
    h_f, h_12, h_25 = hn["paired_arms"]["Full"]["mask_refitted"], hn["paired_arms"]["H12"]["mask_refitted"], hn["paired_arms"]["H25"]["mask_refitted"]
    p12, p25 = hn["paired_arms"]["H12"]["paired_vs_full"], hn["paired_arms"]["H25"]["paired_vs_full"]
    y_12, yp12 = yp["paired_arms"]["H12"]["mask_refitted"], yp["paired_arms"]["H12"]["paired_vs_full"]
    fx12, y10, clv, sh256 = hn["flex_pos_ws_comparison"]["H12"]["flex_pos_ws"], hn["sensitivities"]["inside_hole_y10"]["H12"], hn["sensitivities"]["cleavage_context_union_mask"]["y10_union_radius_24bp_production_floor"], hn["sensitivities"]["grid_shift_256bp"]["H12"]
    n12, rsc = hn["matched_reassignment_nulls"]["H12"], hn["rival_frequency_scan_h12"]
    fm_h12, m_h12 = hn["family_m_comparison"]["H12_F"]["F_R_vs_B_local"], hn["family_m_comparison"]["H12_M"]["M_R_nested_vs_M_B_env"]
    r1, r2 = hn["replicate_concordance"]["rep1_GSM8968767"]["H12"], hn["replicate_concordance"]["rep2_GSM8968768"]["H12"]
    cds12, er, rh = hc["strict_cds"]["H12"], hc["exon_replay"], hc["real_holes"]
    xf_fr = xf["yeast_to_human_H12"]["frozen_rotation_target_nuisance"]
    title = "Stipulation-S1 | Masked local 10.3-bp physical prediction retains rotational register across central holes on development chromosomes."
    body = [
        f"Paired masked local chemical-dyad prediction on hg38 development interphase distal noncoding DNA ({int(h_12['n_loci']):,} non-empty Y = [−20, +20] bp loci across {int(h_12['n_blocks']):,} 100-kb blocks; explicit empty fraction {100*hn['empty_fraction_paired']:.1f}%; 5-fold 100-kb buffered CV; error bars show 95% whole-block bootstrap CIs) alongside sacCer3 H3Q85C calibration ({int(y_12['n_loci']):,} loci, {int(y_12['n_blocks'])} blocks).",
        f"a) Equal-block OOF log-score gain G_m vs central hole radius m = 0–25 bp: human distal noncoding drops from {_m3(h_f['equal_block_gain'])} (Full) to {_m3(h_12['equal_block_gain'])} at H12 (frozen full-fit {_m3(hn['paired_arms']['H12']['frozen_full_fit']['equal_block_gain'])}) and {_m3(h_25['equal_block_gain'])} at H25, staying above the ≥ 100-kb matched reassignment null ({_m3(n12['mean_null_gain'])}). Yeast calibration stays flat-to-higher across H5–H25 (Full {_m3(yp['paired_arms']['Full']['mask_refitted']['equal_block_gain'])} to H12 {_m3(y_12['equal_block_gain'])}).",
        f"b) Joint block-bootstrap retention G_m / G_0 across m = 5–25 bp: H12 retains {_pct(p12['retention_ratio'])} of Full gain in human distal noncoding and {_pct(yp12['retention_ratio'])} in yeast H3Q85C, falling to {_pct(p25['retention_ratio'])} at the 96-bond H25 floor.",
        f"c) Primary H12 comparators and direct assay-leakage checks: H12 beats B_local ({_m3(h_12['equal_block_gain'])}) and B_support ({_m3(hn['paired_arms']['H12']['vs_B_support']['equal_block_gain'])}), compared against position-specific additive flex_pos_ws ({_m3(fx12['equal_block_gain'])}), strictly inside-hole Y = [−10, +10] bp ({_m3(y10['equal_block_gain'])}), 24-bp cleavage-context union mask ({_m3(clv['equal_block_gain'])}), +256-bp grid shift ({_m3(sh256['equal_block_gain'])}), and matched null.",
        f"d) Family F versus moving-window Family M and biological replicates on paired loci: H12 Family F ({_m3(fm_h12['equal_block_gain'])}) compares with nested Family M (M_R over B + γ|z|²: {_m3(m_h12['equal_block_gain'])}); independent human replicates GSM8968767 ({_m3(r1['equal_block_gain'])}) and GSM8968768 ({_m3(r2['equal_block_gain'])}) agree in sign.",
        f"e) Simultaneous 94-frequency specificity scan on human H12 (choice_lab 91-grid + 10.8 bp + coding aliases): peak sits at {_nm(rsc['peak_period_bp'], 2)} bp ({_m3(rsc['peak_gain'])}; 10.30 bp = {_m3(rsc['target_10p3_gain'])}, simultaneous margin vs best off-band rival {rsc['best_offband_label']} = {_m3(rsc['simultaneous_margin_10p3_minus_best_offband'])}, 95% CI {_ci3(rsc['simultaneous_margin_ci95'])}).",
        f"f) Human coding geometries and cross-species transfer: strict CDS H12 ({_m3(cds12['equal_block_gain'])}, {int(cds12['n_loci']):,} loci), 93-bp Exon_replay ({_m3(er['equal_block_gain'])}, {int(er['n_loci']):,} loci), outcome-blind Real_holes ({_m3(rh['equal_block_gain'])}, {int(rh['n_loci']):,} loci), and Yeast→Human H12 frozen-rotation transfer ({_m3(xf_fr['equal_block_mean'])}).",
    ]
    return title, body


def plot_fig1_masked_prediction(spec: dict[str, Any], bench: dict[str, Any], out_png: Path) -> None:
    title, body = _fig1_legend(spec, bench); p_mm = 118.0; fig, h_in = _new_canvas(p_mm, title, body)
    hn, hc, yp, xf = bench["human_distal_noncoding"], bench["human_coding_panels"], bench["yeast_calibration_panel"], bench["cross_species_transfer"]

    # a) Mask-radius decay
    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "Mask-radius OOF gain decay", 14.0, 8.5, 44.0, 39.0)
    ms = np.asarray(HOLE_M, dtype=np.float64); y_all = [0.0]
    for lbl, src, col, mk, ls in (
        ("Human NC (refit)", {a: hn["paired_arms"][a]["mask_refitted"] for a in HOLE_ARMS}, C_BLUE, "o", "-"),
        ("Human NC (frozen)", {a: hn["paired_arms"][a]["frozen_full_fit"] for a in HOLE_ARMS}, C_SKY, "s", "--"),
        ("Yeast cal (refit)", {a: yp["paired_arms"][a]["mask_refitted"] for a in HOLE_ARMS}, C_TEAL, "^", "-"),
    ):
        ys = [1e3 * src[a]["equal_block_gain"] for a in HOLE_ARMS]
        errs = np.asarray([_err_from_ci(src[a]["equal_block_gain"], src[a]["equal_block_ci95"]) for a in HOLE_ARMS]).T
        ax.errorbar(ms, ys, yerr=errs, color=col, marker=mk, ls=ls, lw=1.1, ms=3.2, capsize=1.8, label=lbl, zorder=3)
        y_all.extend([y + e for y, e in zip(ys, errs[1])] + [y - e for y, e in zip(ys, errs[0])])
    ng = 1e3 * hn["matched_reassignment_nulls"]["H12"]["mean_null_gain"]
    ax.axhline(ng, color=C_GRAY, ls=":", lw=1.0, label="Human ≥100 kb null")
    ax.axvline(12.0, color=C_VERM, ls="--", lw=0.75, alpha=0.8)
    ax.axhline(0.0, color=C_INK, lw=0.55); _pad_ylim(ax, y_all, top_pad=0.42, bot_pad=0.14)
    ax.set_xticks(HOLE_M); ax.set_xlabel("Central hole radius m (bp)"); ax.set_ylabel("Equal-block ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.8, handlelength=1.2, borderpad=0.15)

    # b) Paired retention G_m / G_0
    ax = _new_panel(fig, h_in, 62.0, 5.0, "b", "Paired retention ratio G_m / G_0", 73.5, 8.5, 44.0, 39.0)
    r_arms, r_m, y_r = HOLE_ARMS[1:], np.asarray(HOLE_M[1:], dtype=np.float64), [0.0, 1.0]
    for lbl, src, col, mk in (("Human NC", hn["paired_arms"], C_BLUE, "o"), ("Yeast cal", yp["paired_arms"], C_TEAL, "^")):
        xs_v, ys_v, el, eh = [], [], [], []
        for a, mv in zip(r_arms, r_m.tolist()):
            pv = src[a]["paired_vs_full"]
            if not pv["retention_suppressed"] and pv["retention_ratio"] is not None:
                r0 = float(pv["retention_ratio"]); ci = pv["retention_ci95"]
                xs_v.append(mv); ys_v.append(100.0 * r0); el.append(max(0.0, 100.0 * (r0 - ci[0]))); eh.append(max(0.0, 100.0 * (ci[1] - r0)))
        if xs_v:
            ax.errorbar(xs_v, ys_v, yerr=[el, eh], color=col, marker=mk, lw=1.15, ms=3.4, capsize=2.0, label=lbl, zorder=3)
            y_r.extend([v + e for v, e in zip(ys_v, eh)] + [v - e for v, e in zip(ys_v, el)])
    ax.axhline(100.0, color=C_INK, ls="--", lw=0.7); ax.axvline(12.0, color=C_VERM, ls="--", lw=0.75, alpha=0.8)
    _pad_ylim(ax, [v / 100.0 if v <= 1.0 else v for v in y_r] + [0.0, 100.0], top_pad=0.30, bot_pad=0.10)
    ax.set_xticks(HOLE_M[1:]); ax.set_xlabel("Central hole radius m (bp)"); ax.set_ylabel("Retention G_m / G_0 (%)")
    ax.legend(loc="lower left", fontsize=5.0, handlelength=1.2)

    # c) Primary H12 comparators & direct assay-leakage checks
    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "H12 controls & leakage checks", 133.5, 8.5, 42.5, 39.0)
    c_items = [
        ("Full", hn["paired_arms"]["Full"]["mask_refitted"], C_BLUE),
        ("H12\nB_loc", hn["paired_arms"]["H12"]["mask_refitted"], C_TEAL),
        ("H12\nB_sup", hn["paired_arms"]["H12"]["vs_B_support"], C_SKY),
        ("flex\nW/S", hn["flex_pos_ws_comparison"]["H12"]["flex_pos_ws"], C_GOLD),
        ("Y±10\nhole", hn["sensitivities"]["inside_hole_y10"]["H12"], C_PINK),
        ("Cut\nmask", hn["sensitivities"]["cleavage_context_union_mask"]["y10_union_radius_24bp_production_floor"], C_VERM),
        ("+256\nshift", hn["sensitivities"]["grid_shift_256bp"]["H12"], "#888888"),
    ]
    xs = np.arange(len(c_items) + 1)
    vs = [1e3 * d["equal_block_gain"] for _, d, _ in c_items] + [1e3 * hn["matched_reassignment_nulls"]["H12"]["mean_null_gain"]]
    es_l = [_err_from_ci(d["equal_block_gain"], d["equal_block_ci95"])[0] for _, d, _ in c_items] + [0.0]
    es_h = [_err_from_ci(d["equal_block_gain"], d["equal_block_ci95"])[1] for _, d, _ in c_items] + [0.0]
    ax.bar(xs, vs, yerr=[es_l, es_h], color=[c for _, _, c in c_items] + [C_GRAY], width=0.62, capsize=1.5, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, [v + e for v, e in zip(vs, es_h)] + [v - e for v, e in zip(vs, es_l)] + [0.0], top_pad=0.30, bot_pad=0.14)
    ax.set_xticks(xs); ax.set_xticklabels([l for l, _, _ in c_items] + ["Null"], fontsize=4.6); ax.set_ylabel("Equal-block ΔLL (× 10⁻³)")

    # d) Family F vs Family M & replicate concordance
    ax = _new_panel(fig, h_in, 2.0, 62.5, "d", "Family F vs M & replicates", 14.0, 66.0, 44.0, 39.0)
    fm = hn["family_m_comparison"]; rc = hn["replicate_concordance"]
    d_items = [
        ("Full\nF", fm["Full_F"]["F_R_vs_B_local"], C_BLUE),
        ("Full\nM_nst", fm["Full_M"]["M_R_nested_vs_M_B_env"], C_SKY),
        ("H12\nF", fm["H12_F"]["F_R_vs_B_local"], C_TEAL),
        ("H12\nM_nst", fm["H12_M"]["M_R_nested_vs_M_B_env"], C_GOLD),
        ("Rep1\nH12", rc["rep1_GSM8968767"]["H12"], C_PINK),
        ("Rep2\nH12", rc["rep2_GSM8968768"]["H12"], C_VERM),
    ]
    if "H12_M_clip_y10_paired" in fm: d_items.insert(4, ("H12\nM_clp", fm["H12_M_clip_y10_paired"]["H12_M_clip_y10_nested"], "#999999"))
    xd = np.arange(len(d_items)); vd = [1e3 * d["equal_block_gain"] for _, d, _ in d_items]
    ed = np.asarray([_err_from_ci(d["equal_block_gain"], d["equal_block_ci95"]) for _, d, _ in d_items]).T
    ax.bar(xd, vd, yerr=ed, color=[c for _, _, c in d_items], width=0.60, capsize=1.5, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(vd, ed[1])] + [v - e for v, e in zip(vd, ed[0])] + [0.0], top_pad=0.30, bot_pad=0.14)
    ax.set_xticks(xd); ax.set_xticklabels([l for l, _, _ in d_items], fontsize=4.6); ax.set_ylabel("Equal-block ΔLL (× 10⁻³)")

    # e) 94-frequency simultaneous specificity scan on Human H12
    ax = _new_panel(fig, h_in, 62.0, 62.5, "e", "H12 94-frequency specificity", 73.5, 66.0, 44.0, 39.0)
    rsc = hn["rival_frequency_scan_h12"]
    pers = np.asarray(rsc["periods_bp"], dtype=np.float64); g_s = 1e3 * np.asarray(rsc["equal_block_gains"], dtype=np.float64)
    m_win = (pers >= 7.4) & (pers <= 14.0); o_w = np.argsort(pers[m_win])
    ax.plot(pers[m_win][o_w], g_s[m_win][o_w], color=C_BLUE, lw=1.1, label="H12 F_R ΔLL(P)")
    ax.axvspan(10.0, 10.6, color=C_TEAL, alpha=0.18, label="10.0–10.6 bp")
    ax.axvline(10.3, color=C_VERM, ls="--", lw=0.8, label="10.3 bp")
    ax.axvline(10.8, color=C_GOLD, ls=":", lw=0.85, label="10.8 bp")
    ax.axhline(0.0, color=C_INK, lw=0.55); _pad_ylim(ax, g_s[m_win].tolist() + [0.0], top_pad=0.40, bot_pad=0.14)
    ax.set_xlim(7.3, 14.1); ax.set_xticks([8, 10, 12, 14]); ax.set_xlabel("Candidate period P (bp)"); ax.set_ylabel("Equal-block ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.6, handlelength=1.1, borderpad=0.15)

    # f) Human coding panels & Yeast -> Human transfer
    ax = _new_panel(fig, h_in, 121.5, 62.5, "f", "Coding geometries & transfer", 133.5, 66.0, 42.5, 39.0)
    x_fr, x_ff = xf["yeast_to_human_H12"]["frozen_rotation_target_nuisance"], xf["yeast_to_human_H12"]["fully_frozen_transfer"]
    f_items = [
        ("CDS\nFull", hc["strict_cds"]["Full"]["equal_block_gain"], hc["strict_cds"]["Full"]["equal_block_ci95"], C_BLUE),
        ("CDS\nH12", hc["strict_cds"]["H12"]["equal_block_gain"], hc["strict_cds"]["H12"]["equal_block_ci95"], C_TEAL),
        ("Exon\n93bp", hc["exon_replay"]["equal_block_gain"], hc["exon_replay"]["equal_block_ci95"], C_GOLD),
        ("Real\nholes", hc["real_holes"]["equal_block_gain"], hc["real_holes"]["equal_block_ci95"], C_PINK),
        ("Y→H\nrot", x_fr["equal_block_mean"], x_fr["equal_block_ci95"], C_SKY),
        ("Y→H\nfroz", x_ff["equal_block_mean"], x_ff["equal_block_ci95"], C_VERM),
    ]
    xf_i = np.arange(len(f_items)); vf = [1e3 * g for _, g, _, _ in f_items]
    ef = np.asarray([_err_from_ci(g, ci) for _, g, ci, _ in f_items]).T
    ax.bar(xf_i, vf, yerr=ef, color=[c for _, _, _, c in f_items], width=0.60, capsize=1.5, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(vf, ef[1])] + [v - e for v, e in zip(vf, ef[0])] + [0.0], top_pad=0.30, bot_pad=0.14)
    ax.set_xticks(xf_i); ax.set_xticklabels([l for l, _, _, _ in f_items], fontsize=4.7); ax.set_ylabel("Equal-block ΔLL (× 10⁻³)")
    _save_png(fig, h_in, p_mm, title, body, out_png)


def _fig2_legend(spec: dict[str, Any], bench: dict[str, Any]) -> tuple[str, list[str]]:
    hn, yp, ora = bench["human_distal_noncoding"], bench["yeast_calibration_panel"], bench["real_genome_broken_oracles"]
    hm, ym = hn["paired_arms"]["H12"]["mask_refitted"]["moments"], yp["paired_arms"]["H12"]["mask_refitted"]["moments"]
    hl12, hj12, h73l = hn["one_sided_and_remote"]["L12"], hn["one_sided_and_remote"]["Joint12"], hn["one_sided_and_remote"]["Remote_L_73"]
    yl12, y73l = yp["one_sided_and_remote"]["L12"], yp["one_sided_and_remote"]["Remote_L_73"]
    hrd, yrd = hn["replicate_effective_depth_rep1_vs_rep2"], yp["replicate_effective_depth_rep1_vs_rep2"]
    n_pass = sum(1 for v in ora.values() if v.get("pass"))
    title = "Stipulation-S1 | Local |ΔR₁| confidence calibration and joint outer-fold T_XY versus T_XX transport contrast."
    body = [
        "Local circular moment calibration on Y = [−20, +20] bp (panels a–b), joint outer-fold comparison of one-sided physical dyad prediction (T_XY) against opposite-tract sequence transport (T_XX) on identical loci (panels c–e), and empirical replicate overdispersion across depth quartiles (panel f).",
        f"a) Human hg38 distal noncoding H12 5-bin local |ΔR₁| calibration (training-defined bin edges): continuous slope = {_nm(hm['calibration_slope'], 2)}, individual-locus |ΔR₁| RMS = {_nm(hm['rms_pred_conc'], 4)} (var = {_nm(hm['var_pred_conc'], 6)}), orthogonal residual = {_sg(hm['mean_obs_orth'], 4)}, complex MSE reduction = {_m3(hm['complex_mse_reduction'])}.",
        f"b) Yeast sacCer3 H3Q85C calibration panel H12 5-bin |ΔR₁| calibration: continuous slope = {_nm(ym['calibration_slope'], 2)}, individual-locus |ΔR₁| RMS = {_nm(ym['rms_pred_conc'], 4)} (var = {_nm(ym['var_pred_conc'], 6)}), orthogonal residual = {_sg(ym['mean_obs_orth'], 4)}.",
        f"c) One-sided physical dyad prediction (T_XY equal-block OOF ΔLL): human L12 = {_m3(hl12['cv']['equal_block_gain'])}, Joint12 = {_m3(hj12['cv']['equal_block_gain'])}, Remote L 73.5 bp = {_m3(h73l['cv']['equal_block_gain'])} (octamer overlap {100*h73l['octamer_overlap_frac_d0']:.0f}% at d = 0); yeast L12 = {_m3(yl12['cv']['equal_block_gain'])}, Remote L 73.5 bp = {_m3(y73l['cv']['equal_block_gain'])}.",
        f"d) Opposite-tract sequence transport (T_XX OOF R² gain) estimated in the exact same outer folds with visible-tract GC residualization: human L12↔R12 = {_m3(hl12['joint_txy_txx']['T_XX']['oof_r2_gain'])}, Remote L 73.5 bp = {_m3(h73l['joint_txy_txx']['T_XX']['oof_r2_gain'])}; yeast L12↔R12 = {_m3(yl12['joint_txy_txx']['T_XX']['oof_r2_gain'])}, Remote L 73.5 bp = {_m3(y73l['joint_txy_txx']['T_XX']['oof_r2_gain'])}.",
        "e) Joint T_XY versus T_XX quadrant across all 8 one-sided and remote arms (human circles, yeast triangles): arms falling in the upper-left quadrant (T_XY > 0, T_XX ≤ 0) demonstrate physical register prediction where sequence-to-sequence transport fails.",
        f"f) Empirical replicate harmonic-projection overdispersion φ = Var_emp / Var_indep across depth quartiles: human overall φ = {_nm(hrd.get('overall_overdispersion_ratio', 1.0), 2)} (n = {int(hrd.get('n_paired_loci', 0)):,} paired loci), yeast overall φ = {_nm(yrd.get('overall_overdispersion_ratio', 1.0), 2)} (n = {int(yrd.get('n_paired_loci', 0)):,}); {n_pass}/{len(ora)} real-genome broken-oracle challenges PASS.",
    ]
    return title, body


def plot_fig2_calibration_and_transport(spec: dict[str, Any], bench: dict[str, Any], out_png: Path) -> None:
    title, body = _fig2_legend(spec, bench); p_mm = 118.0; fig, h_in = _new_canvas(p_mm, title, body)
    hn, yp, ora = bench["human_distal_noncoding"], bench["yeast_calibration_panel"], bench["real_genome_broken_oracles"]

    # a & b) Local |ΔR₁| calibration (Human & Yeast H12)
    for lx, ax_x, let, sub, mom, col in (
        (2.0, 14.0, "a", "Human H12 |ΔR₁| calibration", hn["paired_arms"]["H12"]["mask_refitted"]["moments"], C_BLUE),
        (62.0, 73.5, "b", "Yeast H12 |ΔR₁| calibration", yp["paired_arms"]["H12"]["mask_refitted"]["moments"], C_TEAL),
    ):
        ax = _new_panel(fig, h_in, lx, 5.0, let, sub, ax_x, 8.5, 44.0, 39.0)
        bins = mom["concentration_bins"]
        pc = [float(b["mean_pred_conc"]) for b in bins]; op = [float(b["mean_obs_proj"]) for b in bins]; oo = [float(b["mean_obs_orth"]) for b in bins]
        hi = max(pc + op + [0.02]) * 1.15
        ax.plot([0.0, hi], [0.0, hi], color=C_INK, ls="--", lw=0.75, label="Ideal y = x")
        ax.plot(pc, op, color=col, marker="o", lw=1.2, ms=3.5, label="In-phase Re")
        ax.plot(pc, oo, color=C_VERM, marker="s", ls=":", lw=1.0, ms=3.0, label="Orthogonal Im")
        ax.text(0.97, 0.24, f"slope={_nm(mom['calibration_slope'], 2)}\nRMS={_nm(mom['rms_pred_conc'], 3)}", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.0, color=C_INK, bbox={"fc": "white", "ec": "none", "alpha": 0.85, "pad": 0.3})
        _pad_ylim(ax, pc + op + oo + [0.0, hi], top_pad=0.25, bot_pad=0.14); ax.set_xlim(-0.004, hi)
        ax.set_xlabel("Predicted |ΔR₁|"); ax.set_ylabel("Observed projection")
        ax.legend(loc="upper left", fontsize=4.8, handlelength=1.2, borderpad=0.15)

    # c) One-sided & Remote T_XY physical prediction
    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "One-sided physical T_XY", 133.5, 8.5, 42.5, 39.0)
    xo, bw, y_c = np.arange(len(OS_ARMS)), 0.38, [0.0]
    for si, (lbl, src, col) in enumerate((("Human", hn["one_sided_and_remote"], C_BLUE), ("Yeast", yp["one_sided_and_remote"], C_TEAL))):
        vs = [1e3 * src[a]["cv"]["equal_block_gain"] for a in OS_ARMS]
        es = np.asarray([_err_from_ci(src[a]["cv"]["equal_block_gain"], src[a]["cv"]["equal_block_ci95"]) for a in OS_ARMS]).T
        ax.bar(xo + (si - 0.5) * bw, vs, yerr=es, width=bw, color=col, capsize=1.2, edgecolor=C_INK, lw=0.35, label=lbl, zorder=3)
        y_c.extend([v + e for v, e in zip(vs, es[1])] + [v - e for v, e in zip(vs, es[0])])
    ax.axhline(0.0, color=C_INK, lw=0.55); _pad_ylim(ax, y_c, top_pad=0.36, bot_pad=0.14)
    ax.set_xticks(xo); ax.set_xticklabels(OS_SHORT, fontsize=4.4, rotation=32, ha="right"); ax.set_ylabel("T_XY OOF ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.8, handlelength=1.1)

    # d) Opposite-tract sequence transport T_XX
    ax = _new_panel(fig, h_in, 2.0, 62.5, "d", "Opposite-tract sequence T_XX", 14.0, 66.0, 44.0, 39.0)
    txx_arms = [a for a in OS_ARMS if a != "Joint12"]; txx_lbl = [s for a, s in zip(OS_ARMS, OS_SHORT) if a != "Joint12"]
    xt, y_d = np.arange(len(txx_arms)), [0.0]
    for si, (lbl, src, col) in enumerate((("Human", hn["one_sided_and_remote"], C_BLUE), ("Yeast", yp["one_sided_and_remote"], C_TEAL))):
        vs = [1e3 * src[a]["joint_txy_txx"]["T_XX"]["oof_r2_gain"] for a in txx_arms]
        ax.bar(xt + (si - 0.5) * bw, vs, width=bw, color=col, edgecolor=C_INK, lw=0.35, label=lbl, zorder=3)
        y_d.extend(vs)
    ax.axhline(0.0, color=C_INK, lw=0.55); _pad_ylim(ax, y_d, top_pad=0.36, bot_pad=0.18)
    ax.set_xticks(xt); ax.set_xticklabels(txx_lbl, fontsize=4.6, rotation=28, ha="right"); ax.set_ylabel("T_XX OOF R² gain (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.8, handlelength=1.1)

    # e) Joint T_XY vs T_XX scatter
    ax = _new_panel(fig, h_in, 62.0, 62.5, "e", "Joint T_XY vs T_XX quadrant", 73.5, 66.0, 44.0, 39.0)
    xs_e, ys_e = [0.0], [0.0]
    for lbl, src, col, mk in (("Human NC", hn["one_sided_and_remote"], C_BLUE, "o"), ("Yeast cal", yp["one_sided_and_remote"], C_TEAL, "^")):
        txx_v = [1e3 * src[a]["joint_txy_txx"]["T_XX"]["oof_r2_gain"] for a in txx_arms]
        txy_v = [1e3 * src[a]["joint_txy_txx"]["T_XY"]["oof_equal_block_gain"] for a in txx_arms]
        ax.scatter(txx_v, txy_v, color=col, marker=mk, s=22, edgecolor=C_INK, lw=0.4, label=lbl, zorder=4)
        for a_s, xv, yv in zip(txx_lbl, txx_v, txy_v):
            if a_s in ("L12", "L60", "L73", "L90"):
                dx, dy = (4.5, -1.0) if (lbl.startswith("Human") and a_s in ("L60", "L73")) else (3.0, 2.5)
                ax.annotate(a_s, (xv, yv), xytext=(dx, dy), textcoords="offset points", fontsize=4.5, color=col)
        xs_e.extend(txx_v); ys_e.extend(txy_v)
    ax.axhline(0.0, color=C_INK, ls="--", lw=0.65); ax.axvline(0.0, color=C_INK, ls="--", lw=0.65)
    _pad_ylim(ax, ys_e, top_pad=0.35, bot_pad=0.18)
    lo_x, hi_x = min(xs_e), max(xs_e); sp_x = max(hi_x - lo_x, 0.2)
    ax.set_xlim(lo_x - 0.18 * sp_x, hi_x + 0.22 * sp_x)
    ax.set_xlabel("Sequence T_XX R² gain (× 10⁻³)"); ax.set_ylabel("Physical T_XY ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.8, handlelength=1.0)

    # f) Replicate overdispersion across depth quartiles + oracle receipt
    ax = _new_panel(fig, h_in, 121.5, 62.5, "f", "Replicate overdispersion φ", 133.5, 66.0, 42.5, 39.0)
    y_f = [1.0]
    for lbl, rd, col, mk in (("Human rep1/2", hn["replicate_effective_depth_rep1_vs_rep2"], C_BLUE, "o"), ("Yeast rep1/2", yp["replicate_effective_depth_rep1_vs_rep2"], C_TEAL, "^")):
        bs = rd.get("bins", [])
        if bs:
            qx = [int(b["bin"]) for b in bs]; ph = [float(b["overdispersion_ratio"]) for b in bs]
            ax.plot(qx, ph, color=col, marker=mk, lw=1.2, ms=3.8, label=lbl, zorder=3); y_f.extend(ph)
    ax.axhline(1.0, color=C_INK, ls="--", lw=0.7, label="Poisson (φ = 1)")
    _pad_ylim(ax, y_f, top_pad=0.38, bot_pad=0.14); ax.set_xlim(0.7, 4.3); ax.set_xticks([1, 2, 3, 4])
    ax.set_xlabel("Dyad-depth quartile"); ax.set_ylabel("Overdispersion φ = Var / (1/n)")
    n_p = sum(1 for v in ora.values() if v.get("pass"))
    ax.text(0.97, 0.44, f"Oracles: {n_p}/{len(ora)} PASS", transform=ax.transAxes, ha="right", va="center", fontsize=5.0, fontweight="bold", color=C_TEAL if n_p == len(ora) else C_VERM, bbox={"fc": "white", "ec": "none", "alpha": 0.88, "pad": 0.35})
    ax.legend(loc="upper left", fontsize=4.6, handlelength=1.1, borderpad=0.15)
    _save_png(fig, h_in, p_mm, title, body, out_png)


def write_report(spec: dict[str, Any], bench: dict[str, Any], oof: dict[str, Any], out_md: Path) -> None:
    p1_rel = "results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png"
    p2_rel = "results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png"
    hn, hc, yp, xf, dec, ora = bench["human_distal_noncoding"], bench["human_coding_panels"], bench["yeast_calibration_panel"], bench["cross_species_transfer"], bench["decisions_08_s7"], bench["real_genome_broken_oracles"]
    hf, hcod, yf = spec["human_distal_noncoding_feasibility"], spec["human_coding_panels_feasibility"], spec["yeast_calibration_panel_feasibility"]
    h12, h12p, y12 = hn["paired_arms"]["H12"]["mask_refitted"], hn["paired_arms"]["H12"]["paired_vs_full"], yp["paired_arms"]["H12"]["mask_refitted"]
    fx12 = hn["flex_pos_ws_comparison"]["H12"]
    lines = [
        "# Masked Local Physical Prediction Benchmark (`DEV`-Only Report)", "",
        f"> **Programmatically generated from committed JSON artefacts** (`0` hand-typed numbers; git `{bench['git_revision'][:12]}`; split lock SHA256 `{bench['split_lock_sha256'][:16]}`; frozen spec SHA256 `{bench['frozen_spec_sha256'][:16]}`). Strictly `DEV`-only (`hg38` `11` autosomes excluding `chr21`, mitosis excluded from primary; `sacCer3` `8` odd chroms strictly labelled `calibration_and_cross_species_transfer_only`).", "",
        f"> **Mandatory `Stipulation-S1` Visual Inspection Request (`AGENTS.md` Rule 11):** O.J.R., please inspect both newly rendered `Stipulation-S1` PNG plots before closing any alignment or deployment verdict: [`{p1_rel}`](../../{p1_rel}) and [`{p2_rel}`](../../{p2_rel}).", "",
        "## 1. Executive Decisions (`08` §7 Mapping)", "",
        "| Deployment Geometry / Question | Decision | Key Empirical Evidence (`hg38 DEV` Interphase Distal Noncoding, `Y = [−20, +20]` bp) |",
        "|---|---|---|",
        f"| `Full` (`m = 0`) local predictor | **`{dec['Full']}`** | `G_0 = {_m3(hn['paired_arms']['Full']['mask_refitted']['equal_block_gain'])}` (`95%` CI `{_ci3(hn['paired_arms']['Full']['mask_refitted']['equal_block_ci95'])}`), `n = {int(h12['n_loci']):,}` loci (`{int(h12['n_blocks']):,}` `100-kb` blocks) |",
        f"| **`H12` (`m = 12`, Primary) vs strongest nuisance** | **`{dec['H12_primary_vs_nuisance']}`** | `G_12 = {_m3(h12['equal_block_gain'])}` (`95%` CI `{_ci3(h12['equal_block_ci95'])}` vs `B_local`; `{_m3(hn['paired_arms']['H12']['vs_B_support']['equal_block_gain'])}` vs `B_support`), retention `{_pct(h12p['retention_ratio'])}` |",
        f"| `H12` incremental vs `flex_pos_ws` | **`{dec['H12_incremental_vs_flex_pos_ws']}`** | `F_R − flex_pos_ws = {_m3(fx12['paired_F_R_minus_flex']['paired_loss'])}` (`95%` CI `{_ci3(fx12['paired_F_R_minus_flex']['paired_loss_ci95'])}`; `flex_pos_ws` gain `{_m3(fx12['flex_pos_ws']['equal_block_gain'])}`, rank `{fx12['design_rank_flex_pos_ws']['rank']}/{fx12['design_rank_flex_pos_ws']['n_cols']}`) |",
        f"| Local `|ΔR₁|` confidence calibration (`H12`) | **`{dec['local_concentration_calibration']}`** | Continuous slope `{_nm(h12['moments']['calibration_slope'], 3)}`, individual-locus RMS `{_nm(h12['moments']['rms_pred_conc'], 4)}` (var `{_nm(h12['moments']['var_pred_conc'], 6)}`), complex MSE reduction `{_m3(h12['moments']['complex_mse_reduction'])}` |",
        "",
        "## 2. Stage-1 Outcome-Blind Feasibility, Attrition, ACF & Schur Power", "",
        f"- **Human Primary (`hg38 DEV` Interphase Distal Noncoding `>= 2 kb` from genes):** `{int(hf['raw_grid']):,}` raw `512-bp` grid points → `{int(hf['distal_nc']):,}` distal NC → `{int(hf['paired_valid_geom']):,}` paired (`Full..H25`) valid geometry → **`{int(hf['paired_nonempty_y20']):,}` non-empty `Y = [−20, +20]` bp** (`{int(hf['paired_empty_y20']):,}` empty = **`{100*hf['empty_fraction_y20']:.2f}%`** explicit empty fraction; `{int(round(hf['paired_total_dyads'])):,}` dyads) across **`{int(hf['n_blocks_100kb']):,}` `100-kb` blocks**. Spatial ACF sum (`>= 512 bp`) = `{hf['spatial_acf']['acf_sum_ge_512bp']:.6f}`, yielding **`N_eff,dev = {hf['n_eff_dev_loci']:,.1f}`** (**clears `>= 5,000` floor = `{hf['clears_neff_5000_floor']}`**).",
        f"- **Yeast Calibration & Transfer Panel (`sacCer3 DEV` `GSE97290` `H3Q85C`, `calibration_and_transfer_only`):** `{int(yf['raw_grid']):,}` raw grid → `{int(yf['paired_valid_geom']):,}` paired valid → `{int(yf['paired_nonempty_y20']):,}` non-empty (`{100*yf['empty_fraction_y20']:.2f}%` empty; `{int(yf['n_blocks_100kb'])}` `100-kb` blocks; `{int(round(yf['paired_total_dyads'])):,}` dyads).",
        f"- **Human Coding Panels (Outcome-Blind):** `Strict CDS` `{int(hcod['strict_cds']['nonempty']):,}` non-empty (`{int(hcod['strict_cds']['n_blocks']):,}` blocks; mean `[c-73,c+73]` CDS overlap `{100*hc['strict_cds']['mean_crop_cds_frac']:.1f}%`); `Exon_replay` (`93 bp`) `{int(hcod['exon_replay']['nonempty']):,}` (`{int(hcod['exon_replay']['n_blocks']):,}` blocks); `Real_holes` `{int(hcod['real_holes']['nonempty']):,}` (`{int(hcod['real_holes']['n_blocks']):,}` blocks).",
    ]
    sc_r = hc["real_holes_full_schur_choice_information"]["raw_units"]; sc_s = hc["real_holes_full_schur_choice_information"]["standardized_units"]
    lines.extend([
        f"- **Full-Cohort `Real_holes` Schur Choice Information (`§5.2`, `n = {int(sc_r['n_choice_sets']):,}` sets, `{int(sc_r['n_blocks']):,}` blocks, `df = 2`, `NCP = {sc_r['ncp_required']:.4f}`):** Raw units `λ_min = {sc_r['weakest_eigenvalue']:.2f}`, `cond = {sc_r['cond']:.3f}`, `MDE_80 = {sc_r['mde_80_weakest_log_odds']:.4f}`; training-SD standardized (`SD = {hc['real_holes_full_schur_choice_information']['common_z_sd']:.4f}`) `λ_min = {sc_s['weakest_eigenvalue']:.2f}`, `MDE_80 = {sc_s['mde_80_weakest_log_odds']:.4f}`, power at `OR = 1.05` (`log 1.05 = 0.0488`) = `{100*sc_s['power_at_min_odds_ratio']:.1f}%`.", "",
        "## 3. Paired Masked Geometry Sweep (`Full` → `H25`, Family `F`)", "",
        f"Visualized in panels `a`–`c` of [`{p1_rel}`](../../{p1_rel}).", "",
        "| Arm (`m` bp) | Human Equal-Block `G_m` (`×10⁻³`, `95%` CI) | Human Count-Wt (`×10⁻³`) | Frozen Full-Fit (`×10⁻³`) | Paired Loss `G_0−G_m` (`×10⁻³`) | Retention `G_m/G_0` (`95%` CI) | Abs / Base `ΔLL` vs Full (`×10⁻³`) | Yeast Cal `G_m` (`×10⁻³`, Ret) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for a in HOLE_ARMS:
        hmr, hfz, hpv = hn["paired_arms"][a]["mask_refitted"], hn["paired_arms"][a]["frozen_full_fit"], hn["paired_arms"][a]["paired_vs_full"]
        ymr, ypv = yp["paired_arms"][a]["mask_refitted"], yp["paired_arms"][a]["paired_vs_full"]
        r_ci = "suppressed" if hpv["retention_suppressed"] else f"{_pct(hpv['retention_ratio'])} (`[{100*hpv['retention_ci95'][0]:.1f}%, {100*hpv['retention_ci95'][1]:.1f}%]`)"
        lines.append(f"| `{a}` | `{_m3(hmr['equal_block_gain'])}` `{_ci3(hmr['equal_block_ci95'])}` | `{_m3(hmr['count_weighted_gain'])}` | `{_m3(hfz['equal_block_gain'])}` | `{_m3(hpv['paired_loss'])}` | {r_ci} | `{_m3(hpv['paired_abs_ll_delta'])}` / `{_m3(hpv['paired_base_ll_delta'])}` | `{_m3(ymr['equal_block_gain'])}` (`{_pct(ypv['retention_ratio'])}`) |")

    lines.extend([
        "", "## 4. Direct Assay-Leakage Checks (`§4.4`), Family `M`, Replicates & Specificity", "",
        "| Control / Sensitivity (`hg38 DEV` Interphase Distal Noncoding) | `n` Loci (`Blocks`) | Equal-Block `ΔLL` (`×10⁻³`, `95%` CI) | Count-Weighted (`×10⁻³`) | Notes |",
        "|---|---:|---:|---:|---|",
    ])
    sn, fm, rc = hn["sensitivities"], hn["family_m_comparison"], hn["replicate_concordance"]
    for lbl, d, note in (
        ("Inside-hole `Y = [−10, +10]` bp (`Full`)", sn["inside_hole_y10"]["Full"], "21-bp strictly inside H12 hole"),
        ("Inside-hole `Y = [−10, +10]` bp (`H12`)", sn["inside_hole_y10"]["H12"], f"Retention {_pct(sn['inside_hole_y10']['paired_vs_full']['retention_ratio'])}"),
        ("Wide `Y = [−30, +30]` bp (`H12`)", sn["wide_y30"]["H12"], f"Retention {_pct(sn['wide_y30']['paired_vs_full']['retention_ratio'])}"),
        ("Grid-origin `+256 bp` shift (`H12`)", sn["grid_shift_256bp"]["H12"], f"Retention {_pct(sn['grid_shift_256bp']['paired_vs_full']['retention_ratio'])}"),
        ("Cleavage-context union `Y±10` (`±24 bp`, prod floor)", sn["cleavage_context_union_mask"]["y10_union_radius_24bp_production_floor"], "Prediction of reported chemical positions"),
        ("Cleavage-context union `Y±20` (`±34 bp`, short-tract)", sn["cleavage_context_union_mask"]["y20_short_tract_fallback"], f"Prod pass {sn['cleavage_context_union_mask']['y20_union_radius_34bp_production_pass_count']}/{sn['cleavage_context_union_mask']['y20_tested']}"),
        ("Kernel `σ = 0.50 bp` (`H12`)", sn["kernel_sigma_0p5_H12"], "Sharper PSF sensitivity"),
        ("Kernel `σ = 1.50 bp` (`H12`)", sn["kernel_sigma_1p5_H12"], "Broader PSF sensitivity"),
        ("Kernel `+1 bp` export error (`H12`)", sn["kernel_export_err_p1bp_H12"], "Deliberate +1 bp shift"),
        ("Family `F` `H12` (paired `F` vs `M` cohort)", fm["H12_F"]["F_R_vs_B_local"], "Fixed evidence on paired M subset"),
        ("Family `M` `H12` nested (`M_R` vs `M_B_env`)", fm["H12_M"]["M_R_nested_vs_M_B_env"], f"Clip-M y20 pass {fm['H12_M_clip_y20_support_audit']['n_surviving']}/{fm['H12_M_clip_y20_support_audit']['n_tested']}"),
        ("Replicate 1 `GSM8968767` (`H12`)", rc["rep1_GSM8968767"]["H12"], "Independent biological replicate 1"),
        ("Replicate 2 `GSM8968768` (`H12`)", rc["rep2_GSM8968768"]["H12"], "Independent biological replicate 2"),
    ):
        lines.append(f"| {lbl} | `{int(d['n_loci']):,}` (`{int(d['n_blocks']):,}`) | `{_m3(d['equal_block_gain'])}` `{_ci3(d['equal_block_ci95'])}` | `{_m3(d['count_weighted_gain'])}` | {note} |")
    if "H12_M_clip_y10_paired" in fm:
        c10 = fm["H12_M_clip_y10_paired"]
        lines.append(f"| Clipped-to-`F` Family `M` (`Y±10`, `H12`) | `{int(c10['n_surviving']):,}` (`{int(c10['H12_M_clip_y10_nested']['n_blocks']):,}`) | `{_m3(c10['H12_M_clip_y10_nested']['equal_block_gain'])}` `{_ci3(c10['H12_M_clip_y10_nested']['equal_block_ci95'])}` | `{_m3(c10['H12_M_clip_y10_nested']['count_weighted_gain'])}` | Paired `F` = `{_m3(c10['H12_F_y10']['equal_block_gain'])}` |")
    rsc, n_f, n_h = hn["rival_frequency_scan_h12"], hn["matched_reassignment_nulls"]["Full"], hn["matched_reassignment_nulls"]["H12"]
    lines.extend([
        "", f"- **Label Discipline (`§4.4`):** Because no independent naked-DNA `H4S47C` cleavage-bias control is staged, all human gains retain the explicit label **\"prediction of reported chemical positions\"**.",
        f"- **Simultaneous `94`-Frequency Specificity (`H12`):** Target `10.30 bp = {_m3(rsc['target_10p3_gain'])}`, peak `{_nm(rsc['peak_period_bp'], 3)} bp` (`{_m3(rsc['peak_gain'])}`), `10.8 bp` rival = `{_m3(rsc['p_10p8_gain'])}`, best off-band `{rsc['best_offband_label']}` (`{_m3(rsc['best_offband_gain'])}`), simultaneous block-resampled margin = `{_m3(rsc['simultaneous_margin_10p3_minus_best_offband'])}` (`95%` CI `{_ci3(rsc['simultaneous_margin_ci95'])}`).",
        f"- **Repeated `>= 100 kb` Matched Reassignment Nulls (`n = {n_h['n_realizations']}`):** `Full` mean = `{_m3(n_f['mean_null_gain'])}` (FP = `{n_f['fp_count_alpha_0p05']}/{n_f['n_realizations']}`); `H12` mean = `{_m3(n_h['mean_null_gain'])}` (FP = `{n_h['fp_count_alpha_0p05']}/{n_h['n_realizations']}`).",
        f"- **Empirical Replicate Overdispersion (`§5.2` bullet 3):** Human `rep1` vs `rep2` overall `φ = {hn['replicate_effective_depth_rep1_vs_rep2'].get('overall_overdispersion_ratio')}` (median implied `n_sat = {hn['replicate_effective_depth_rep1_vs_rep2'].get('median_implied_n_sat')}`); Yeast `rep1` vs `rep2` overall `φ = {yp['replicate_effective_depth_rep1_vs_rep2'].get('overall_overdispersion_ratio')}` (`n_sat = {yp['replicate_effective_depth_rep1_vs_rep2'].get('median_implied_n_sat')}`).", "",
        "## 5. Local `|ΔR₁|` Calibration & Joint Outer-Fold `T_XY` vs `T_XX` Transport", "",
        f"Visualized in [`{p2_rel}`](../../{p2_rel}).", "",
        "| Arm (`hg38 DEV` NC / `sacCer3 DEV` Cal) | Octamer Overlap (`d = 0`) | Human `T_XY` `ΔLL` (`×10⁻³`, `95%` CI) | Human `T_XX` `R²` (`×10⁻³`) | Human `§7` Status | Yeast `T_XY` `ΔLL` (`×10⁻³`) | Yeast `T_XX` `R²` (`×10⁻³`) |",
        "|---|---:|---:|---:|---|---:|---:|",
    ])
    for oa in OS_ARMS:
        ho, yo = hn["one_sided_and_remote"][oa], yp["one_sided_and_remote"][oa]
        htx = f"`{_m3(ho['joint_txy_txx']['T_XX']['oof_r2_gain'])}`" if "joint_txy_txx" in ho else "—"
        ytx = f"`{_m3(yo['joint_txy_txx']['T_XX']['oof_r2_gain'])}`" if "joint_txy_txx" in yo else "—"
        st_s = dec["one_sided_vs_sequence_transport"].get(oa, "JOINT_CHECK")
        lines.append(f"| `{oa}` | `{100*ho['octamer_overlap_frac_d0']:.1f}%` | `{_m3(ho['cv']['equal_block_gain'])}` `{_ci3(ho['cv']['equal_block_ci95'])}` | {htx} | `{st_s}` | `{_m3(yo['cv']['equal_block_gain'])}` | {ytx} |")

    lines.extend(["", "### Empirical Individual-Locus `|ΔR₁|` Moments (`H12`, `08` §3 & §5.2)", ""])
    for lbl, mom in (("Human `hg38 DEV` Distal NC `H12`", h12["moments"]), ("Human `Strict CDS` `H12`", hc["strict_cds"]["H12"]["moments"]), ("Yeast `sacCer3 DEV` Cal `H12`", y12["moments"])):
        lines.append(f"- **{lbl}:** equal-locus `|ΔR₁|` RMS = `{mom['rms_pred_conc']:.5f}` (var = `{mom['var_pred_conc']:.7f}`), dyad-weighted RMS = `{mom.get('cw_rms_pred_conc', mom['rms_pred_conc']):.5f}`, calibration slope = `{mom['calibration_slope']:.3f}`, orthogonal = `{_sg(mom['mean_obs_orth'], 5)}`, complex MSE reduction = `{_m3(mom['complex_mse_reduction'])}`, `mean |R₂,obs| = {mom['mean_abs_r2_obs']:.4f}`.")

    lines.extend(["", "## 6. Human Coding Panels, Cross-Species Transfer & Real-Genome Broken Oracles", ""])
    for lbl, d in (("Human `Strict CDS` `Full`", hc["strict_cds"]["Full"]), ("Human `Strict CDS` `H12`", hc["strict_cds"]["H12"]), ("Human `Strict CDS` `H12 flex_pos_ws`", hc["strict_cds"]["H12_flex_pos_ws"]), ("Human `Exon_replay` (`93 bp`)", hc["exon_replay"]), ("Human `Real_holes` (outcome-blind union)", hc["real_holes"])):
        lines.append(f"- **{lbl}:** `n = {int(d['n_loci']):,}` (`{int(d['n_blocks']):,}` blocks), equal-block `ΔLL = {_m3(d['equal_block_gain'])}` (`95%` CI `{_ci3(d['equal_block_ci95'])}`), count-weighted `{_m3(d['count_weighted_gain'])}`.")
    for tk in ("yeast_to_human_Full", "yeast_to_human_H12"):
        xv = xf[tk]
        lines.append(f"- **Transfer `{tk}`:** frozen rotation + target nuisance = `{_m3(xv['frozen_rotation_target_nuisance']['equal_block_mean'])}` (`95%` CI `{_ci3(xv['frozen_rotation_target_nuisance']['equal_block_ci95'])}`); fully frozen transfer = `{_m3(xv['fully_frozen_transfer']['equal_block_mean'])}` (`95%` CI `{_ci3(xv['fully_frozen_transfer']['equal_block_ci95'])}`).")
    lines.extend(["", f"- **Real-Genome Broken-Oracle Receipts (`§6`):** `{sum(1 for v in ora.values() if v.get('pass'))}/{len(ora)} PASS` — " + "; ".join(f"`{k}`=`{v['pass']}`" for k, v in ora.items()) + ".", "", "## 7. Claims-to-Artifacts Ledger (`AGENTS.md` Rule 11)", "", "| Deliverable / Role | Repository Path | SHA256 (`16`-hex) | Size |", "|---|---|---|---|"])
    for role, rel in (
        ("Masked Local Projector Engine", "investigations/latent_nucleosome/masked_local_projector.py"),
        ("Masked Local Models & Moments Engine", "investigations/latent_nucleosome/masked_local_models.py"),
        ("WP2 Contract & Adversarial Test Suite", "tests/test_lnc_masked_local_contracts.py"),
        ("Stage-1 & Stage-2 Benchmark Runner", "investigations/latent_nucleosome/run_masked_local_benchmark.py"),
        ("Stipulation-S1 Plotter & Report Writer", "investigations/latent_nucleosome/plot_masked_local_stipulation_s1.py"),
        ("Stage-1 Frozen Spec & Feasibility JSON", "results/latent_nucleosome/masked_local/frozen_spec_and_feasibility.json"),
        ("Stage-2 Full-DEV Benchmark JSON", "results/latent_nucleosome/masked_local/masked_local_dev_benchmark.json"),
        ("Compact De-Identified OOF Summary JSON", "results/latent_nucleosome/masked_local/oof_summary_deidentified.json"),
        ("**Stipulation-S1 Plot 1:** Masked Physical Prediction", p1_rel),
        ("**Stipulation-S1 Plot 2:** Local Concentration & T_XY/T_XX Transport", p2_rel),
    ):
        fp = REPO_ROOT / rel; sz = f"{fp.stat().st_size / 1024.0:.1f} KB" if fp.is_file() else "N/A"
        lines.append(f"| {role} | [`{rel}`](../../{rel}) | `{_sha16(fp)}` | `{sz}` |")
    check_path_allowed(out_md); out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description="Render Masked Local Stipulation-S1 PNGs & report.")
    ap.add_argument("--spec-json", type=Path, default=SPEC_JSON); ap.add_argument("--bench-json", type=Path, default=BENCH_JSON)
    ap.add_argument("--oof-json", type=Path, default=OOF_JSON); ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--report-md", type=Path, default=REPORT_MD); ap.add_argument("--write-report", action="store_true")
    args = ap.parse_args()
    for p in (args.spec_json, args.bench_json, args.oof_json, args.out_dir, args.report_md): check_path_allowed(p)
    fs.setup()
    spec = json.loads(args.spec_json.read_text(encoding="utf-8"))
    bench = json.loads(args.bench_json.read_text(encoding="utf-8"))
    oof = json.loads(args.oof_json.read_text(encoding="utf-8"))
    out1 = args.out_dir / "stipulation_s1_lnc_masked_physical_prediction.png"
    out2 = args.out_dir / "stipulation_s1_lnc_local_concentration_and_transport.png"
    plot_fig1_masked_prediction(spec, bench, out1); plot_fig2_calibration_and_transport(spec, bench, out2)
    outs = [str(out1), str(out2)]
    if args.write_report:
        write_report(spec, bench, oof, args.report_md); outs.append(str(args.report_md))
    print("[plot_masked_local_stipulation_s1] rendered:\n" + "\n".join(f"  {o}" for o in outs))


if __name__ == "__main__":
    main()
