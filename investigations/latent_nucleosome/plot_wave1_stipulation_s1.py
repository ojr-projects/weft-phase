"""Committed Stipulation-S1 figure generator for Wave-1 Latent Nucleosome Coordinates.

Renders 180-mm, 300-dpi composites matching ``figures/fig1_engine_ktwins.png`` via
``scripts/figstyle_phase.py`` (bold lowercase panel letters, italic subtitles, subtle
#BDBDBD hairline, and baked-in hanging-indent legends at axis-label size 7.0 pt).
All empirical numbers are formatted programmatically from committed JSON artefacts.
"""
from __future__ import annotations

import argparse, json, math, sys
from pathlib import Path
from typing import Any
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT), str(REPO_ROOT / "scripts")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import figstyle_phase as fs  # noqa: E402
from investigations.latent_nucleosome.guard_and_manifest import check_path_allowed  # noqa: E402

RESULTS_DIR = REPO_ROOT / "results" / "latent_nucleosome"
TRANSPORT_JSON, FIELD_JSON = RESULTS_DIR / "wave1_disjoint_transport.json", RESULTS_DIR / "wave1_physical_field_benchmark.json"
MM = fs.MM
C_BLUE, C_VERM, C_TEAL, C_GOLD, C_PINK, C_SKY, C_INK, C_GRAY = fs.IN, fs.OUT, fs.GREEN, fs.AMBER, "#CC79A7", "#56B4E9", fs.INK, fs.NAKED


def _sg(x: float, nd: int = 2) -> str: return f"{float(x):+.{nd}f}".replace("-", "−")
def _nm(x: float, nd: int = 2) -> str: return f"{float(x):.{nd}f}".replace("-", "−")
def _m3(x: float, nd: int = 2, signed: bool = True) -> str:
    return (_sg(1e3 * float(x), nd) if signed else _nm(1e3 * float(x), nd)) + " × 10⁻³"

def _pad_ylim(ax: Any, vals: list[float], top_pad: float = 0.28, bot_pad: float = 0.14) -> None:
    finite = [float(v) for v in vals if math.isfinite(float(v))]
    if finite:
        lo, hi = min(finite), max(finite)
        span = max(hi - lo, 1e-6)
        ax.set_ylim(lo - bot_pad * span, hi + top_pad * span)

def _new_panel(fig: Any, h_in: float, lx: float, ly: float, let: str, sub: str,
               ax_x: float, ax_y: float, w: float, h: float) -> Any:
    fs.mm_letter(fig, h_in, lx, ly, let, sub)
    ax = fs.mm_axes(fig, h_in, ax_x, ax_y, w, h)
    ax.grid(True, color=fs.GRID, lw=0.45, ls="--", zorder=0)
    ax.set_axisbelow(True)
    return ax

def _new_canvas(p_mm: float, title: str, body: list[str]) -> tuple[Any, float]:
    h_in = p_mm * MM + fs.legend_height(title, body) + 2.5 * MM
    return fs.plt.figure(figsize=(fs.FIG_W, h_in), dpi=300), h_in


def _save_png(fig: Any, h_in: float, p_mm: float, title: str, body: list[str], out_png: Path) -> None:
    fs.legend_block(fig, title, body, top_in=h_in - p_mm * MM)
    check_path_allowed(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    r, (w_px, h_px) = fig.canvas.get_renderer(), fig.canvas.get_width_height()
    clipped = [
        t.get_text() for t in fig.findobj(fs.plt.Text)
        if t.get_visible() and t.get_text().strip()
        and (lambda b: b.x0 < -1.0 or b.y0 < -1.0 or b.x1 > w_px + 1.0 or b.y1 > h_px + 1.0)(t.get_window_extent(r))
    ]
    if clipped:
        fs.plt.close(fig)
        raise RuntimeError(f"Text clipped by canvas in {out_png.name}: {clipped[:6]}")
    fig.savefig(out_png, dpi=300, metadata={"Software": None})
    fs.plt.close(fig)

def _extract_curve(st_dict: dict[str, Any]) -> tuple[np.ndarray, ...]:
    rows = sorted(st_dict["by_gap"], key=lambda r: int(r["l_cc_bp"]))
    return tuple(np.asarray([sc * float(r[k]) for r in rows], dtype=np.float64) for k, sc in (
        ("l_cc_bp", 1.0), ("shrunk_r2_gain", 1e3), ("block_se_r2", 1e3),
        ("null_unrelated_r2_gain", 1e3), ("null_block_se_r2", 1e3)))

def _row_at_lcc(strata: dict[str, Any], key: str, target_bp: int = 73) -> dict[str, Any]:
    for row in strata[key]["by_gap"]:
        if int(row["l_cc_bp"]) == target_bp:
            return row
    raise ValueError(f"Missing l_cc_bp={target_bp} in stratum {key}")


def _plot_transport_curves(ax: Any, strata: dict[str, Any], specs: tuple[tuple[str, str, str, str, str], ...],
                           null_key: str, top_pad: float = 0.42, leg_kw: dict[str, Any] | None = None) -> None:
    y_vals: list[float] = [0.0]
    for key, lbl, col, mk, ls in specs:
        lcc, r2, se, nr2, nse = _extract_curve(strata[key])
        ax.errorbar(lcc, r2, yerr=1.96 * se, color=col, marker=mk, ls=ls, lw=1.15, ms=3.4, capsize=2, label=lbl)
        if key == null_key:
            ax.plot(lcc, nr2, color=C_GRAY, ls=":", lw=1.0, label="Unrelated-half null")
            ax.fill_between(lcc, nr2 - 1.96 * nse, nr2 + 1.96 * nse, color=C_GRAY, alpha=0.14)
        y_vals.extend((r2 + 1.96 * se).tolist() + (r2 - 1.96 * se).tolist() + nr2.tolist())
    ax.axvline(73.0, color=C_INK, ls="--", lw=0.8, alpha=0.7)
    ax.axhline(0.0, color=C_INK, lw=0.6, alpha=0.55)
    ax.set_xlim(54.0, 154.0)
    ax.set_xticks([60, 73, 90, 108, 148])
    _pad_ylim(ax, y_vals, top_pad=top_pad, bot_pad=0.16)
    ax.set_xlabel("Centre-to-centre distance L_cc (bp)")
    ax.set_ylabel("Shrunk R² gain (× 10⁻³)")
    ax.legend(**({"loc": "upper right", "fontsize": 5.5, "handlelength": 1.5, "borderpad": 0.2} | (leg_kw or {})))


def _transport_legend(tr_data: dict[str, Any]) -> tuple[str, list[str]]:
    st, w_tr, ov = tr_data["strata"], int(tr_data["w_tract_bp"]), tr_data["broken_overlap_oracle"]
    y_nc, y_cd, y_cd90, y_sy = (_row_at_lcc(st, "yeast_noncoding"), _row_at_lcc(st, "yeast_coding_cds"),
                                _row_at_lcc(st, "yeast_coding_cds", 90), _row_at_lcc(st, "yeast_coding_syn_resid"))
    h_nc, h_r154, h_s154, h_r200, h_s200 = (
        _row_at_lcc(st, "human_noncoding"), _row_at_lcc(st, "human_coding_ge154_raw"),
        _row_at_lcc(st, "human_coding_ge154_syn"), _row_at_lcc(st, "human_coding_ge200_raw"),
        _row_at_lcc(st, "human_coding_ge200_syn"),
    )
    title = ("Stipulation-S1 | Disjoint-tract 10.3-bp phase-transport horizon falsifies sequence-only "
             "73-bp extrapolation on development chromosomes.")
    body = [
        f"Out-of-block shrunk R² gain predicting 10.3-bp WW−SS phase in a {w_tr}-bp target tract from a "
        f"disjoint {w_tr}-bp source tract separated by gap g (centre-to-centre distance L_cc = {w_tr} + g; "
        "error bars show ±1.96 × 100-kb block SE; development chromosomes, exposed calibration).",
        f"a) Yeast sacCer3 development chromosomes: noncoding DNA ({int(y_nc['n_windows']):,} windows) is null "
        f"across all gaps (L_cc = 73 bp: {_m3(y_nc['shrunk_r2_gain'])}, z = {_sg(y_nc['block_z'])}). Raw coding "
        f"CDS ({int(y_cd['n_windows']):,} windows) peaks at 90 bp ({_m3(y_cd90['shrunk_r2_gain'])}, "
        f"z = {_sg(y_cd90['block_z'])}; 73 bp: z = {_sg(y_cd['block_z'])}), but synonymous residualisation "
        f"collapses it to noise (73 bp: {_m3(y_sy['shrunk_r2_gain'])}, z = {_sg(y_sy['block_z'])}).",
        f"b) Human hg38 development chromosomes (raw WW−SS): noncoding DNA ≥ 2 kb from genes "
        f"({int(h_nc['n_windows']):,} windows; 73 bp: {_m3(h_nc['shrunk_r2_gain'])}, z = {_sg(h_nc['block_z'])}) "
        f"and internal coding exons (L ≥ 154 bp: {int(h_r154['n_windows']):,} exons, z = {_sg(h_r154['block_z'])}; "
        f"L ≥ 200 bp: {int(h_r200['n_windows']):,} exons, z = {_sg(h_r200['block_z'])}) track the matched-GC "
        "unrelated-half null.",
        f"c) Human coding exons raw versus synonymous-residual WW−SS: amino-acid-preserving synonymous residuals "
        f"remain null at the 73-bp exon lever arm (L ≥ 154 bp: {_m3(h_s154['shrunk_r2_gain'])}, "
        f"z = {_sg(h_s154['block_z'])}; L ≥ 200 bp: {_m3(h_s200['shrunk_r2_gain'])}, z = {_sg(h_s200['block_z'])}).",
        f"d) Block-clustered z-scores at L_cc = 73 bp (dashed line, z = +1.96) contrasted with the broken "
        f"overlapping-tract oracle (gap g = {str(int(ov['overlap_gap_bp'])).replace('-', '−')} bp, "
        f"{int(ov['shared_bases_bp'])} shared bases on human noncoding: R² = {_nm(ov['overlap_r2_gain'], 3)}, "
        f"z = {_sg(ov['overlap_block_z'], 1)}, capped for display), proving the diagnostic flags footprint "
        "leakage immediately.",
    ]
    return title, body


def plot_fig1_transport(tr_data: dict[str, Any], out_png: Path) -> None:
    title, body = _transport_legend(tr_data)
    p_mm = 115.0
    fig, h_in = _new_canvas(p_mm, title, body)
    st = tr_data["strata"]

    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "Yeast sacCer3 development transport decay", 14.5, 8.5, 70.5, 39.0)
    _plot_transport_curves(ax, st, (("yeast_noncoding", "Noncoding", C_BLUE, "o", "-"),
                                    ("yeast_coding_cds", "Coding CDS (raw WW−SS)", C_VERM, "s", "-"),
                                    ("yeast_coding_syn_resid", "Coding CDS (syn-residual)", C_TEAL, "^", "-")),
                           "yeast_noncoding", top_pad=0.40)
    ax.text(74.8, ax.get_ylim()[0] + 0.08 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            "73 bp lever arm", fontsize=fs.SMALL, color=C_INK, va="bottom")

    ax = _new_panel(fig, h_in, 91.5, 5.0, "b", "Human hg38 noncoding versus exons (raw)", 104.5, 8.5, 70.5, 39.0)
    _plot_transport_curves(ax, st, (("human_noncoding", "Noncoding ≥ 2 kb", C_BLUE, "o", "-"),
                                    ("human_coding_ge154_raw", "Exons L ≥ 154 bp (raw)", C_VERM, "s", "-"),
                                    ("human_coding_ge200_raw", "Exons L ≥ 200 bp (raw)", C_GOLD, "D", "-")),
                           "human_noncoding", top_pad=0.46)

    ax = _new_panel(fig, h_in, 2.0, 61.0, "c", "Human exons: raw versus synonymous-residual", 14.5, 64.5, 70.5, 38.5)
    _plot_transport_curves(ax, st, (("human_coding_ge154_raw", "L ≥ 154 bp raw", C_VERM, "s", "-"),
                                    ("human_coding_ge154_syn", "L ≥ 154 bp syn", C_TEAL, "^", "-"),
                                    ("human_coding_ge200_raw", "L ≥ 200 bp raw", C_GOLD, "D", "--"),
                                    ("human_coding_ge200_syn", "L ≥ 200 bp syn", C_PINK, "v", "--")),
                           "human_coding_ge200_syn", top_pad=0.48, leg_kw={"ncol": 2, "columnspacing": 0.8, "handlelength": 1.3})

    ax = _new_panel(fig, h_in, 91.5, 61.0, "d", "73-bp lever-arm z-scores and overlap oracle", 104.5, 64.5, 70.5, 38.5)
    bar_items = [(lbl, float(_row_at_lcc(st, k)["block_z"]), col) for k, lbl, col in (
        ("yeast_noncoding", "Yeast\nNC", C_BLUE), ("yeast_coding_cds", "Yeast\nCDS", C_VERM),
        ("yeast_coding_syn_resid", "Yeast\nsyn", C_TEAL), ("human_noncoding", "Human\nNC", C_SKY),
        ("human_coding_ge154_raw", "Human\nexon", C_GOLD), ("human_coding_ge154_syn", "Human\nsyn", C_PINK))]
    ov_z, cap_h = float(tr_data["broken_overlap_oracle"]["overlap_block_z"]), 15.0
    bar_items.append(("Overlap\noracle", min(ov_z, cap_h), C_GRAY))
    xs, zs = np.arange(len(bar_items)), [b[1] for b in bar_items]
    bars = ax.bar(xs, zs, color=[b[2] for b in bar_items], width=0.58, edgecolor=C_INK, lw=0.55, zorder=3)
    ax.axhline(1.96, color=C_INK, ls="--", lw=0.75, label="z = +1.96 (p = 0.05)")
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, zs + [0.0, 2.5], top_pad=0.30, bot_pad=0.22)
    span_y = ax.get_ylim()[1] - ax.get_ylim()[0]
    for i, (rect, val) in enumerate(zip(bars, zs)):
        dy = (0.010 if 0 <= val < 1.96 else 0.022) * span_y * (1.0 if val >= 0 else -1.0)
        txt = f"+{ov_z:.1f}\n(cap)" if i == len(bars) - 1 and ov_z > cap_h else _sg(val, 2)
        ax.text(rect.get_x() + 0.5 * rect.get_width(), val + dy, txt,
                ha="center", va="bottom" if val >= 0 else "top", fontsize=5.1, fontweight="bold",
                linespacing=0.95, zorder=5,
                bbox={"fc": "white", "ec": "none", "pad": 0.25, "alpha": 0.85} if 0.2 < val < 1.96 else None)
    ax.set_xticks(xs); ax.set_xticklabels([b[0] for b in bar_items], fontsize=5.5)
    ax.set_ylabel("100-kb block z-score"); ax.legend(loc="upper left", fontsize=5.5)
    _save_png(fig, h_in, p_mm, title, body, out_png)


def _yeast_legend(fd_data: dict[str, Any]) -> tuple[str, list[str]]:
    yd = fd_data["yeast_saccer3_gse97290"]
    lad, sym, pscan = yd["model_ladder_oof"], yd["symmetry_check"], yd["period_scan_91"]
    b_rows = fd_data["assay_feasibility_and_blur_sweep"]["empirical_blur_sweep"]
    bins = lad["R_pure"]["concentration_calibration_bins"]
    ceil_n = float(yd["cross_replicate_ceiling"]["rep12_to_rep3_gain_over_B_nats"])
    rp_pct = 100.0 * float(lad["R_pure"]["per_dyad_delta_ll_nats"]) / max(ceil_n, 1e-12)
    b0, b_hi = b_rows[0], b_rows[-1]
    b35 = next(r for r in b_rows if abs(float(r["sigma_bp"]) - 3.5) < 0.05)
    title = ("Stipulation-S1 | Yeast H3Q85C chemical-dyad physical field benchmark confirms pure "
             "10.3-bp rotational phasing on development chromosomes.")
    body = [
        f"Physical chemical-dyad benchmark on sacCer3 development chromosomes (GSE97290; "
        f"{int(yd['n_tiles']):,} 512-bp tiles, {int(round(yd['total_dyads'])):,} dyads, {int(yd['n_blocks'])} "
        "100-kb blocks, 5-fold 100-kb buffered cross-validation; exposed calibration).",
        "a) Observed dyad-aligned WW−SS step profile across ±65 bp shows canonical 10.3-bp peaks (dotted grid) "
        "with an SS trough at the dyad symmetry axis (SHL 0, φ₀ = π).",
        f"b) Palindromic reverse-complement symmetry correlation across candidate shifts (−2 to +2 bp) peaks "
        f"sharply at {int(sym['best_shift_bp'])} bp (r = {_nm(sym['zero_shift_corr'], 3)} vs "
        f"{_nm(sym['rc_symmetry_corr']['-1'], 3)} at −1 bp and {_nm(sym['rc_symmetry_corr']['1'], 3)} at +1 bp), "
        "verifying zero coordinate offset.",
        f"c) Out-of-block ΔLL over the 12-term compositional baseline B (bars, per-dyad ±1.96 block SE; diamonds, "
        f"equal-block): rectified Model R_pure gains {_m3(lad['R_pure']['per_dyad_delta_ll_nats'])} nats/dyad "
        f"(z = {_sg(lad['R_pure']['per_dyad_z'], 1)}; {_nm(rp_pct, 2)}% of the +{_nm(ceil_n, 2)} nats/dyad "
        f"Rep1+2→Rep3 ceiling), exceeding envelope B_env ({_m3(lad['B_env']['per_dyad_delta_ll_nats'])}) and "
        f"flex_ridge ({_m3(lad['flex_ridge']['per_dyad_delta_ll_nats'])}), surviving +256-bp grid shift "
        f"({_m3(yd['shifted_origin_256bp']['per_dyad_delta_ll_nats'])}) and ±73-bp cut-masking "
        f"({_m3(yd['cut_mask_73bp_challenge']['per_dyad_delta_ll_nats'])}), while the ≥ 100-kb block-shift null "
        f"sits at {_m3(yd['block_shift_null']['null_mean_delta_ll_nats'], 3)}.",
        f"d) Five-quintile posterior concentration calibration: observed in-phase dyad projection rises "
        f"monotonically from {_nm(bins[0]['mean_obs_proj_on_pred'], 3)} to {_nm(bins[-1]['mean_obs_proj_on_pred'], 3)} "
        f"along y = x (predicted {_nm(bins[0]['mean_pred_r1_conc'], 3)} to {_nm(bins[-1]['mean_pred_r1_conc'], 3)}), "
        "with small orthogonal residuals.",
        f"e) 91-period specificity scan (7.5–14.5 bp) peaks inside the helical band [10.0, 10.6] bp at "
        f"{_nm(pscan['peak_period_bp'], 3)} bp ({_m3(pscan['peak_oof_delta_ll_nats'])} nats/dyad; canonical "
        f"10.30 bp ranks {int(pscan['rank_10p3_of_91'])}/91 at {_m3(pscan['target_10p3_delta_ll_nats'])}, "
        f"z = {_sg(pscan['target_10p3_z'], 1)}).",
        f"f) Controlled Gaussian blur sweep (σ = {_nm(b0['sigma_bp'], 2)}–{_nm(b_hi['sigma_bp'], 1)} bp): "
        f"rectified R_pure over B_env tracks the pre-fit AssayFeasibilityGate decay from "
        f"{_m3(b0['r_pure_over_b_env_nats'])} to {_m3(b_hi['r_pure_over_b_env_nats'])} nats/dyad, whereas "
        f"unrectified R_raw over B leaks coarse envelope power in the STOP_AT_CEILING zone (σ = 3.5 bp: "
        f"{_m3(b35['r_raw_over_b_nats'])} vs {_m3(b35['r_pure_over_b_env_nats'])}).",
    ]
    return title, body


def plot_fig2_yeast(fd_data: dict[str, Any], out_png: Path) -> None:
    title, body = _yeast_legend(fd_data)
    p_mm = 117.0
    fig, h_in = _new_canvas(p_mm, title, body)
    yd, blur = fd_data["yeast_saccer3_gse97290"], fd_data["assay_feasibility_and_blur_sweep"]
    lad = yd["model_ladder_oof"]

    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "Dyad-aligned WW−SS profile", 13.5, 8.5, 44.5, 39.0)
    offs = np.asarray(yd["dyad_ww_ss_profile"]["offsets_bp"], dtype=np.float64)
    prof = np.asarray(yd["dyad_ww_ss_profile"]["mean_ww_ss"], dtype=np.float64)
    ax.plot(offs, prof, color=C_BLUE, lw=1.05, label="H3Q85C WW−SS")
    ax.axvline(0.0, color=C_VERM, ls="--", lw=0.85, label="Dyad (φ₀ = π)")
    for k in range(-6, 7):
        if k != 0:
            ax.axvline(10.3 * k, color=C_GRAY, ls=":", lw=0.45, alpha=0.45)
    _pad_ylim(ax, prof.tolist(), top_pad=0.36, bot_pad=0.14)
    ax.set_xlim(-68.0, 68.0)
    ax.set_xticks([-60, -30, 0, 30, 60])
    ax.set_xticklabels(["−60", "−30", "0", "30", "60"])
    ax.set_xlabel("Offset from dyad (bp)")
    ax.set_ylabel("Mean WW − SS score")
    ax.legend(loc="upper right", fontsize=5.2, handlelength=1.4, borderpad=0.15)

    ax = _new_panel(fig, h_in, 62.0, 5.0, "b", "Dyad palindromic symmetry", 73.0, 8.5, 44.5, 39.0)
    sym = yd["symmetry_check"]["rc_symmetry_corr"]
    shs = [-2, -1, 0, 1, 2]
    corrs = [float(sym[str(s)]) for s in shs]
    cols = [C_TEAL if s == int(yd["symmetry_check"]["best_shift_bp"]) else C_SKY for s in shs]
    bars = ax.bar(shs, corrs, color=cols, width=0.58, edgecolor=C_INK, lw=0.55, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, corrs + [0.0, 1.0], top_pad=0.22, bot_pad=0.22)
    span_y = ax.get_ylim()[1] - ax.get_ylim()[0]
    for rect, val in zip(bars, corrs):
        ax.text(rect.get_x() + 0.5 * rect.get_width(), val + 0.025 * span_y * (1.0 if val >= 0 else -1.0),
                _nm(val, 3), ha="center", va="bottom" if val >= 0 else "top", fontsize=5.4)
    ax.set_xticks(shs)
    ax.set_xticklabels([str(s).replace("-", "−") for s in shs])
    ax.set_xlabel("Candidate shift (bp)")
    ax.set_ylabel("RC symmetry correlation")

    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "Out-of-block model ladder", 133.5, 8.5, 42.0, 39.0)
    items = [
        ("B_env", lad["B_env"], C_SKY), ("R_pure", lad["R_pure"], C_TEAL),
        ("+256\nshift", yd["shifted_origin_256bp"], C_BLUE), ("±73\ncut", yd["cut_mask_73bp_challenge"], C_PINK),
        ("flex\nridge", lad["flex_ridge"], C_GOLD),
    ]
    xs = np.arange(len(items) + 1)
    vals = [1e3 * float(d["per_dyad_delta_ll_nats"]) for _, d, _ in items] + [1e3 * float(yd["block_shift_null"]["null_mean_delta_ll_nats"])]
    ses = [1e3 * 1.96 * float(d["per_dyad_block_se"]) for _, d, _ in items] + [1e3 * 1.96 * float(yd["block_shift_null"]["null_se_delta_ll_nats"])]
    eqs = [1e3 * float(d["equal_block_delta_ll_nats"]) for _, d, _ in items] + [1e3 * float(yd["block_shift_null"]["null_mean_delta_ll_nats"])]
    ax.bar(xs, vals, yerr=ses, color=[c for _, _, c in items] + [C_GRAY], width=0.58, capsize=2,
           edgecolor=C_INK, lw=0.5, label="Per-dyad ΔLL", zorder=3)
    ax.scatter(xs, eqs, color=C_INK, marker="D", s=11, zorder=4, label="Equal-block")
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, [v + e for v, e in zip(vals, ses)] + [v - e for v, e in zip(vals, ses)] + eqs + [0.0], top_pad=0.40, bot_pad=0.14)
    ceil_n = float(yd["cross_replicate_ceiling"]["rep12_to_rep3_gain_over_B_nats"])
    ax.text(0.98, 0.97, f"Rep ceiling: +{_nm(ceil_n, 2)} nats", transform=ax.transAxes,
            ha="right", va="top", fontsize=5.1, color=C_VERM, fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for lbl, _, _ in items] + ["Block\nnull"], fontsize=5.1)
    ax.set_ylabel("OOF ΔLL vs B (× 10⁻³)")
    ax.legend(loc="upper left", fontsize=5.0, handlelength=1.1, borderpad=0.15)

    ax = _new_panel(fig, h_in, 2.0, 62.0, "d", "Posterior |ΔR₁| calibration", 13.5, 65.5, 44.5, 39.0)
    bins = lad["R_pure"]["concentration_calibration_bins"]
    pred_c = [float(b["mean_pred_r1_conc"]) for b in bins]
    obs_p = [float(b["mean_obs_proj_on_pred"]) for b in bins]
    obs_o = [float(b["mean_obs_orth_proj"]) for b in bins]
    hi_c = max(pred_c + obs_p + [0.02]) * 1.15
    ax.plot([0.0, hi_c], [0.0, hi_c], color=C_INK, ls="--", lw=0.8, label="Ideal y = x")
    ax.plot(pred_c, obs_p, color=C_TEAL, marker="o", lw=1.25, ms=3.6, label="In-phase Re(ΔR₁·ū*)")
    ax.plot(pred_c, obs_o, color=C_VERM, marker="s", ls=":", lw=1.05, ms=3.2, label="Orthogonal Im(ΔR₁·ū*)")
    _pad_ylim(ax, pred_c + obs_p + obs_o + [0.0, hi_c], top_pad=0.32, bot_pad=0.12)
    ax.set_xlim(-0.005, hi_c)
    ax.set_xlabel("Predicted |ΔR₁,pred|")
    ax.set_ylabel("Observed projection")
    ax.legend(loc="upper left", fontsize=5.1, handlelength=1.3, borderpad=0.15)

    ax = _new_panel(fig, h_in, 62.0, 62.0, "e", "91-period rotational scan", 73.0, 65.5, 44.5, 39.0)
    pscan = yd["period_scan_91"]
    per_bp = np.asarray(pscan["periods_bp"], dtype=np.float64)
    per_dll = 1e3 * np.asarray(pscan["oof_delta_ll_nats"], dtype=np.float64)
    ax.plot(per_bp, per_dll, color=C_BLUE, lw=1.15, label="R_pure ΔLL(P)")
    ax.axvspan(10.0, 10.6, color=C_TEAL, alpha=0.18, label="10.0–10.6 bp")
    ax.axvline(10.3, color=C_VERM, ls="--", lw=0.8, label="P = 10.3 bp")
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, per_dll.tolist() + [0.0], top_pad=0.38, bot_pad=0.12)
    ax.set_xlim(7.2, 14.8)
    ax.set_xticks([8, 10, 12, 14])
    ax.set_xlabel("Candidate period P (bp)")
    ax.set_ylabel("OOF ΔLL vs B (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=5.1, handlelength=1.3, borderpad=0.15)

    ax = _new_panel(fig, h_in, 121.5, 62.0, "f", "Blur sweep & Jacobi–Anger", 133.5, 65.5, 42.0, 39.0)
    b_rows = blur["empirical_blur_sweep"]
    sigs = np.asarray([float(r["sigma_bp"]) for r in b_rows], dtype=np.float64)
    th_kl = 1e3 * np.asarray([float(r["gate_d_kl_rot_nats"]) for r in b_rows], dtype=np.float64)
    p_env = 1e3 * np.asarray([float(r["r_pure_over_b_env_nats"]) for r in b_rows], dtype=np.float64)
    r_raw = 1e3 * np.asarray([float(r["r_raw_over_b_nats"]) for r in b_rows], dtype=np.float64)
    ax.plot(sigs, th_kl, color=C_INK, ls="--", marker="^", lw=1.0, ms=3.1, label="Gate D_KL (rot)")
    ax.plot(sigs, p_env, color=C_TEAL, marker="o", lw=1.25, ms=3.4, label="R_pure | B_env")
    ax.plot(sigs, r_raw, color=C_VERM, marker="s", lw=1.05, ms=3.0, label="R_raw | B (raw)")
    ax.axvspan(3.0, float(np.max(sigs)) + 0.15, color=C_VERM, alpha=0.11, label="STOP (σ ≥ 3 bp)")
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, th_kl.tolist() + p_env.tolist() + r_raw.tolist() + [0.0], top_pad=0.40, bot_pad=0.12)
    ax.set_xlim(0.4, 5.3)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_xlabel("Gaussian blur SD σ (bp)")
    ax.set_ylabel("KL / OOF ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=5.0, handlelength=1.3, borderpad=0.15)
    _save_png(fig, h_in, p_mm, title, body, out_png)


def _human_legend(fd_data: dict[str, Any]) -> tuple[str, list[str]]:
    hd, xf = fd_data["human_hg38_gse296340"], fd_data["cross_species_transfer"]
    sv = hd["shift_verification"]
    nc, ex, cds = hd["strata"]["noncoding"], hd["strata"]["coding_exon"], hd["strata"]["strict_within_cds"]
    nc_rp, ex_rp, cds_rp = (nc["model_ladder_oof"]["R_pure"], ex["model_ladder_oof"]["R_pure"],
                            cds["model_ladder_oof"]["R_pure"])
    v_nc, v_ex, v_cds, v_b0 = (nc["phase_2df_vector"], ex["phase_2df_vector"],
                               cds["phase_2df_vector"], sv["broken_shift0_phase_2df_vector"])
    t_yh_nc = xf["yeast_to_human_noncoding"]["transfer_1_frozen_rotational"]
    t_yh_ex = xf["yeast_to_human_coding_exon"]["transfer_1_frozen_rotational"]
    t_hy = xf["human_to_yeast"]["transfer_1_frozen_rotational"]
    title = ("Stipulation-S1 | Human HeLa H4S47C physical field confirms canonical WW−SS phase in "
             "coding exons and cross-species transfer.")
    body = [
        f"Physical chemical-dyad benchmark on 11 hg38 development autosomes (GSE296340; "
        f"{int(nc['n_tiles']):,} noncoding ≥ 2 kb tiles, {int(ex['n_tiles']):,} internal L ≥ 154 bp coding-exon "
        f"tiles, and {int(cds['n_tiles']):,} strict within-CDS tiles; 5-fold 100-kb buffered cross-validation; "
        "exposed calibration).",
        f"a) Mandatory −1-bp coordinate verification: raw bigWig palindromic symmetry peaks at −1 bp "
        f"(r = {_nm(sv['raw_unshifted_rc_corr']['-1'], 3)} vs {_nm(sv['raw_unshifted_rc_corr']['0'], 3)} at 0 bp); "
        f"applying −1 bp restores a 0-bp peak (r = {_nm(sv['post_shiftm1_rc_corr']['0'], 3)}).",
        "b) Dyad-aligned WW−SS profiles show identical canonical 10.3-bp phase (SS trough at SHL 0) in "
        "noncoding DNA and internal coding exons after −1-bp staging, whereas the broken 0-bp shift sits off-register.",
        f"c) Out-of-block ΔLL over baseline B: rectified R_pure gains {_m3(nc_rp['per_dyad_delta_ll_nats'])} nats/dyad "
        f"in noncoding DNA (z = {_sg(nc_rp['per_dyad_z'], 1)}), {_m3(ex_rp['per_dyad_delta_ll_nats'])} in internal "
        f"coding exons (z = {_sg(ex_rp['per_dyad_z'], 1)}), and {_m3(cds_rp['per_dyad_delta_ll_nats'])} in strict "
        f"within-CDS dyads (z = {_sg(cds_rp['per_dyad_z'], 1)}), exceeding B_env and flex_ridge across every stratum.",
        f"d) Two-degree-of-freedom phase vector (β_c, β_s): human coding exons (β_c = {_sg(v_ex['beta_c'], 2)}, "
        f"φ_eff = {_nm(v_ex['effective_dyad_phase_rad'], 3)} rad) and strict within-CDS dyads "
        f"(φ_eff = {_nm(v_cds['effective_dyad_phase_rad'], 3)} rad) retain the canonical φ₀ ≈ π WW−SS register of "
        f"noncoding DNA (β_c = {_sg(v_nc['beta_c'], 2)}, φ_eff = {_nm(v_nc['effective_dyad_phase_rad'], 3)} rad) "
        f"with no anti-WW−SS inversion, whereas broken 0-bp staging rotates off-axis (β_s = {_sg(v_b0['beta_s'], 2)}).",
        "e) Five-quintile |ΔR₁| posterior calibration on human noncoding and coding-exon tiles tracks y = x "
        "monotonically, demonstrating calibrated single-tile phase uncertainty in both strata.",
        f"f) Cross-species phase transfer: fully frozen yeast (φ₀ = π, β_yeast) predicts human noncoding dyads "
        f"({_m3(t_yh_nc['per_dyad_delta_ll_nats'])} nats/dyad, z = {_sg(t_yh_nc['per_dyad_z'], 1)}) and human "
        f"coding exons ({_m3(t_yh_ex['per_dyad_delta_ll_nats'])}, z = {_sg(t_yh_ex['per_dyad_z'], 1)}); frozen "
        f"human parameters transfer reciprocally to yeast ({_m3(t_hy['per_dyad_delta_ll_nats'])}, "
        f"z = {_sg(t_hy['per_dyad_z'], 1)}).",
    ]
    return title, body


def plot_fig3_human(fd_data: dict[str, Any], out_png: Path) -> None:
    title, body = _human_legend(fd_data)
    p_mm = 117.0
    fig, h_in = _new_canvas(p_mm, title, body)
    hd, xf = fd_data["human_hg38_gse296340"], fd_data["cross_species_transfer"]

    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "−1-bp coordinate verification", 13.5, 8.5, 44.5, 39.0)
    shs = [-2, -1, 0, 1, 2]
    raw_c = [float(hd["shift_verification"]["raw_unshifted_rc_corr"][str(s)]) for s in shs]
    fix_c = [float(hd["shift_verification"]["post_shiftm1_rc_corr"][str(s)]) for s in shs]
    w, x = 0.36, np.arange(len(shs))
    ax.bar(x - 0.5 * w, raw_c, width=w, color=C_VERM, edgecolor=C_INK, lw=0.5, label="Raw bigWig", zorder=3)
    ax.bar(x + 0.5 * w, fix_c, width=w, color=C_TEAL, edgecolor=C_INK, lw=0.5, label="Staged −1 bp", zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, raw_c + fix_c + [0.0], top_pad=0.34, bot_pad=0.14)
    ax.set_xticks(x)
    ax.set_xticklabels([str(s).replace("-", "−") for s in shs])
    ax.set_xlabel("Additional shift (bp)")
    ax.set_ylabel("RC symmetry correlation")
    ax.legend(loc="upper right", fontsize=5.2, handlelength=1.2, borderpad=0.15)

    ax = _new_panel(fig, h_in, 62.0, 5.0, "b", "Dyad WW−SS: exons vs noncoding", 73.0, 8.5, 44.5, 39.0)
    offs = np.asarray(hd["profiles"]["offsets_bp"], dtype=np.float64)
    p_nc = np.asarray(hd["profiles"]["noncoding_ww_ss"], dtype=np.float64)
    p_ex = np.asarray(hd["profiles"]["coding_exon_ww_ss"], dtype=np.float64)
    p_r0 = np.asarray(hd["profiles"]["broken_shift0_ww_ss"], dtype=np.float64)
    ax.plot(offs, p_nc, color=C_BLUE, lw=1.05, label="Noncoding (−1 bp)")
    ax.plot(offs, p_ex, color=C_TEAL, lw=1.0, label="Coding exons (−1 bp)")
    ax.plot(offs, p_r0, color=C_VERM, ls=":", lw=0.9, alpha=0.85, label="Broken 0-bp shift")
    ax.axvline(0.0, color=C_INK, ls="--", lw=0.75)
    _pad_ylim(ax, p_nc.tolist() + p_ex.tolist() + p_r0.tolist(), top_pad=0.46, bot_pad=0.14)
    ax.set_xlim(-68.0, 68.0)
    ax.set_xticks([-60, -30, 0, 30, 60])
    ax.set_xticklabels(["−60", "−30", "0", "30", "60"])
    ax.set_xlabel("Offset from dyad (bp)")
    ax.set_ylabel("Mean WW − SS score")
    ax.legend(loc="upper right", fontsize=4.8, handlelength=1.1, borderpad=0.15,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.88)

    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "OOF ΔLL by human stratum", 133.5, 8.5, 42.0, 39.0)
    st_keys = (("pooled", "Pooled", C_BLUE), ("noncoding", "Noncoding", C_SKY),
               ("coding_exon", "Exon L≥154", C_TEAL), ("strict_within_cds", "Within-CDS", C_PINK))
    m_keys = (("B_env", "B_env"), ("R_pure", "R_pure"), ("R_2df", "R_2df"), ("flex_ridge", "ridge"))
    xg, bw, y_all = np.arange(len(m_keys)), 0.19, [0.0]
    for si, (sk, slbl, scol) in enumerate(st_keys):
        lad = hd["strata"][sk]["model_ladder_oof"]
        ms = [1e3 * float(lad[mk]["per_dyad_delta_ll_nats"]) for mk, _ in m_keys]
        es = [1e3 * 1.96 * float(lad[mk]["per_dyad_block_se"]) for mk, _ in m_keys]
        ax.bar(xg + (si - 1.5) * bw, ms, yerr=es, width=bw, color=scol, capsize=1.5,
               edgecolor=C_INK, lw=0.4, label=slbl, zorder=3)
        y_all.extend([m + e for m, e in zip(ms, es)] + [m - e for m, e in zip(ms, es)])
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, y_all, top_pad=0.40, bot_pad=0.14)
    ax.set_xticks(xg)
    ax.set_xticklabels([ml for _, ml in m_keys], fontsize=5.5)
    ax.set_ylabel("OOF ΔLL vs B (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.9, handlelength=1.1, borderpad=0.15)

    ax = _new_panel(fig, h_in, 2.0, 62.0, "d", "2-df rotational phase vector", 13.5, 65.5, 44.5, 39.0)
    pts = (
        ("Yeast H3Q85C", fd_data["yeast_saccer3_gse97290"]["phase_2df_vector"], C_GOLD, "^"),
        ("Human NC", hd["strata"]["noncoding"]["phase_2df_vector"], C_BLUE, "o"),
        ("Human exon", hd["strata"]["coding_exon"]["phase_2df_vector"], C_TEAL, "s"),
        ("Within-CDS", hd["strata"]["strict_within_cds"]["phase_2df_vector"], C_PINK, "D"),
        ("Broken 0 bp", hd["shift_verification"]["broken_shift0_phase_2df_vector"], C_VERM, "X"),
    )
    xs_p, ys_p = [0.0], [0.0]
    for lbl, vec, col, mk in pts:
        bc, bs = float(vec["beta_c"]), float(vec["beta_s"])
        sc, ss = float(vec.get("se_c", 0.0)), float(vec.get("se_s", 0.0))
        ax.errorbar([bc], [bs], xerr=1.96 * sc, yerr=1.96 * ss, color=col, marker=mk,
                    ms=4.2, lw=1.0, capsize=2, label=lbl, zorder=4)
        xs_p.extend([bc - 2 * sc, bc + 2 * sc])
        ys_p.extend([bs - 2 * ss, bs + 2 * ss])
    ax.axhline(0.0, color=C_INK, ls="--", lw=0.7)
    ax.axvline(0.0, color=C_INK, ls="--", lw=0.7)
    lim_x, lim_y = max(abs(v) for v in xs_p + [0.15]) * 1.15, max(abs(v) for v in ys_p + [0.15]) * 1.25
    ax.set_xlim(-0.25 * lim_x, lim_x)
    ax.set_ylim(-lim_y, lim_y * 1.18)
    ax.text(lim_x * 0.96, 0.36 * lim_y, "WW−SS axis\n(φ₀ = π)", ha="right", va="bottom",
            fontsize=5.1, color=C_INK, linespacing=1.05)
    ax.set_xlabel("In-register β_c (−Re z_d)")
    ax.set_ylabel("Quadrature β_s (Im z_d)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.21, 0.99), fontsize=4.9, handlelength=1.1, borderpad=0.15)

    ax = _new_panel(fig, h_in, 62.0, 62.0, "e", "Human |ΔR₁| calibration", 73.0, 65.5, 44.5, 39.0)
    all_c: list[float] = [0.0]
    for sk, lbl, col, mk in (("noncoding", "Noncoding ≥ 2 kb", C_BLUE, "o"),
                             ("coding_exon", "Coding exon", C_TEAL, "s")):
        bins = hd["strata"][sk]["model_ladder_oof"]["R_pure"]["concentration_calibration_bins"]
        pc = [float(b["mean_pred_r1_conc"]) for b in bins]
        op = [float(b["mean_obs_proj_on_pred"]) for b in bins]
        ax.plot(pc, op, color=col, marker=mk, lw=1.2, ms=3.6, label=lbl)
        all_c.extend(pc + op)
    hi = max(all_c + [0.02]) * 1.12
    ax.plot([0.0, hi], [0.0, hi], color=C_INK, ls="--", lw=0.8, label="Ideal y = x")
    _pad_ylim(ax, all_c + [hi], top_pad=0.28, bot_pad=0.12)
    ax.set_xlim(-0.005, hi)
    ax.set_xlabel("Predicted |ΔR₁,pred|")
    ax.set_ylabel("Observed projection")
    ax.legend(loc="upper left", fontsize=5.1, handlelength=1.3, borderpad=0.15)

    ax = _new_panel(fig, h_in, 121.5, 62.0, "f", "Cross-species phase transfer", 133.5, 65.5, 42.0, 39.0)
    arms = (("yeast_to_human_noncoding", "Y→H\nNC"), ("yeast_to_human_coding_exon", "Y→H\nExon"),
            ("human_to_yeast", "H→Y\nYeast"))
    tiers = (("transfer_1_frozen_rotational", "1. Frozen (φ₀, β)", C_SKY),
             ("transfer_2_recalibrated_amplitude", "2. Frozen φ₀ + β_R", C_TEAL),
             ("transfer_3_target_free_phase_2df", "3. Target 2-df", C_GOLD))
    xa, bw, y_xf = np.arange(len(arms)), 0.24, [0.0]
    for ti, (tk, tlbl, tcol) in enumerate(tiers):
        ms = [1e3 * float(xf[ak][tk]["per_dyad_delta_ll_nats"]) for ak, _ in arms]
        es = [1e3 * 1.96 * float(xf[ak][tk]["per_dyad_block_se"]) for ak, _ in arms]
        ax.bar(xa + (ti - 1) * bw, ms, yerr=es, width=bw, color=tcol, capsize=1.8,
               edgecolor=C_INK, lw=0.45, label=tlbl, zorder=3)
        y_xf.extend([m + e for m, e in zip(ms, es)] + [m - e for m, e in zip(ms, es)])
    ax.axhline(0.0, color=C_INK, lw=0.6)
    _pad_ylim(ax, y_xf, top_pad=0.52, bot_pad=0.12)
    ax.set_xticks(xa)
    ax.set_xticklabels([al for _, al in arms], fontsize=5.5)
    ax.set_ylabel("OOF ΔLL vs B (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=4.9, handlelength=1.1, borderpad=0.15)
    _save_png(fig, h_in, p_mm, title, body, out_png)


def main() -> None:
    ap = argparse.ArgumentParser(description="Render Wave-1 Stipulation-S1 PNG figures.")
    ap.add_argument("--transport-json", type=Path, default=TRANSPORT_JSON)
    ap.add_argument("--field-json", type=Path, default=FIELD_JSON)
    ap.add_argument("--out-dir", type=Path, default=RESULTS_DIR)
    args = ap.parse_args()
    for p in (args.transport_json, args.field_json, args.out_dir):
        check_path_allowed(p)
    fs.setup()
    tr = json.loads(args.transport_json.read_text(encoding="utf-8"))
    fd = json.loads(args.field_json.read_text(encoding="utf-8"))
    outs = tuple(args.out_dir / f"stipulation_s1_lnc_{s}.png" for s in (
        "disjoint_transport_horizon", "yeast_h3q85c_field", "human_h4s47c_coding_vs_noncoding"))
    plot_fig1_transport(tr, outs[0]); plot_fig2_yeast(fd, outs[1]); plot_fig3_human(fd, outs[2])
    print("[plot_wave1_stipulation_s1] rendered:\n" + "\n".join(f"  {o}" for o in outs))


if __name__ == "__main__":
    main()
