"""Experiment A (Maize Mu) — Order-4 Stipulation-S1 Multi-Panel Phasing Plot CLI.

Standalone, deterministic, schema-validated plotting CLI rendering the O.J.R.
Stipulation-S1 diagnostic figure directly from the JSON output of
`investigations/tree_of_life/exp_a_order4_runner.py`:

  - Panel A: Primary (±10) + sensitivity masks (±7, ±8, ±15) within-tile 10.3 bp
    conditional OR & 95% CI vs. OR_min = 1.05 & null 1.00, annotated with Col 1–5
    gate states and overall deterministic verdict (PASS / FAIL / AMBIGUOUS /
    NUMERICAL_FAILURE).
  - Panel B: Primary bound_B_primary_ts + all 7 pre-registered secondary endpoints
    (thinned_10kb marked Col-1 consistency only, bound_B_inv_m_coord, singleton_1p1t,
    bound_B_strict, bound_C_ts, bound_C_all, clean_bound_B_ts) forest plot with
    95% CIs and sample counts.
  - Panel C: Col-5 Recovery-Corrected Border-Recovery Gate (concordant vs. left-only
    vs. right-only vs. recovery-corrected beta_corr & artefact_share_corr; full union
    tile set vs. concordant-tile-restricted sensitivity).
  - Panel D: Steer-183 Read-Depth (reads_1, reads_2_3, reads_ge4) & Tissue
    (Endosperm, Primary_Leaf, Pollen, Root) subgroup breakdown + spectral rival
    comparison (10.3 bp vs. strongest off-band rival & 10/30 bp comb harmonics).

ZERO AST `assert` statements (`python3 -O` enforced).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
import numpy as np

PLOTTER_VERSION: str = "order4_stipulation_s1_plotter_v1.0"
DEFAULT_DPI: int = 220
Z_CI95: float = 1.959963984540054
DEFAULT_OR_MIN: float = 1.05

VALID_VERDICTS: frozenset[str] = frozenset({"PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE"})
VALID_BORDER_STATUSES: frozenset[str] = frozenset({
    "PASS_BORDER", "FAIL_BORDER_ARTEFACT", "AMBIGUOUS_BORDER_NOISE", "NUMERICAL_FAILURE", "NOT_EVALUATED",
})
SEALED_CHROMS: frozenset[str] = frozenset({"chr2", "chr3", "chr5", "chr6", "chr8", "chr9"})

MASK_ORDER: tuple[tuple[str, str], ...] = (
    ("pm10", "±10 bp (Primary)"),
    ("pm7", "±7 bp (Sens.)"),
    ("pm8", "±8 bp (Sens.)"),
    ("pm15", "±15 bp (Outer)"),
)
SECONDARY_ENDPOINT_ORDER: tuple[tuple[str, str], ...] = (
    ("thinned_10kb", "thinned_10kb [Col-1]"),
    ("bound_B_inv_m_coord", "bound_B_inv_m_coord"),
    ("singleton_1p1t", "singleton_1p1t"),
    ("bound_B_strict", "bound_B_strict"),
    ("bound_C_ts", "bound_C_ts"),
    ("bound_C_all", "bound_C_all"),
    ("clean_bound_B_ts", "clean_bound_B_ts"),
)
READ_DEPTH_ORDER: tuple[tuple[str, str], ...] = (
    ("reads_1", "Reads = 1"),
    ("reads_2_3", "Reads 2–3"),
    ("reads_ge4", "Reads ≥ 4"),
)
TISSUE_ORDER: tuple[tuple[str, str], ...] = (
    ("Endosperm", "Endosperm"),
    ("Primary_Leaf", "Primary Leaf"),
    ("Pollen", "Pollen"),
    ("Root", "Root"),
)

# CVD-safe Okabe-Ito palette
COL_BLUE = "#0072B2"
COL_VERMILION = "#D55E00"
COL_GREEN = "#009E73"
COL_ORANGE = "#E69F00"
COL_PURPLE = "#CC79A7"
COL_SKY = "#56B4E9"
COL_SLATE = "#2B2D42"
COL_GRAY = "#6C757D"
COL_LIGHT_BG = "#F4F6F9"

VERDICT_COLORS: dict[str, tuple[str, str]] = {
    "PASS": (COL_GREEN, "#E8F6F1"),
    "FAIL": (COL_VERMILION, "#FDEEE7"),
    "AMBIGUOUS": (COL_ORANGE, "#FDF6E6"),
    "NUMERICAL_FAILURE": (COL_PURPLE, "#F8ECF3"),
}


class Order4PlotSchemaError(ValueError):
    """Raised when an input Order-4 JSON fails strict schema or integrity validation."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise Order4PlotSchemaError(msg)


def _is_num(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool)


def _to_float(val: Any) -> float:
    return float(val) if _is_num(val) else float("nan")


def _extract_ci(ci_raw: Any, label: str, *, allow_nonfinite: bool = False) -> tuple[float, float]:
    _require(isinstance(ci_raw, (list, tuple)) and len(ci_raw) == 2, f"{label} must be [lo, hi], got {ci_raw!r}")
    _require(_is_num(ci_raw[0]) and _is_num(ci_raw[1]), f"{label} bounds must be numeric, got {ci_raw!r}")
    lo, hi = float(ci_raw[0]), float(ci_raw[1])
    if math.isfinite(lo) and math.isfinite(hi):
        _require(lo <= hi + 1e-12, f"{label} lower bound {lo} > upper bound {hi}")
    elif not allow_nonfinite:
        raise Order4PlotSchemaError(f"{label} contains non-finite bounds: {ci_raw!r}")
    return lo, hi


def _gate_pass(gate_res: Mapping[str, Any], key: str) -> bool | None:
    wf = gate_res.get("waterfall")
    if not isinstance(wf, Mapping) or key not in wf or wf[key] is None:
        return None
    _require(isinstance(wf[key], Mapping), f"waterfall[{key!r}] must be mapping or None")
    return int(wf[key].get("pass_count", 0)) >= 1


def _extract_union_border_dict(gate_res: Mapping[str, Any]) -> Mapping[str, Any]:
    diag = gate_res.get("step_diagnostics")
    _require(isinstance(diag, Mapping), "Missing step_diagnostics in pm10 result")
    b_diag = diag.get("col5_border_gate")
    _require(isinstance(b_diag, Mapping), "Missing step_diagnostics.col5_border_gate in pm10 result")
    per_draw = b_diag.get("per_draw")
    _require(isinstance(per_draw, list) and len(per_draw) >= 1 and isinstance(per_draw[0], Mapping), "Missing per_draw[0] border dict")
    return per_draw[0]


def _validate_border_dict(bd: Mapping[str, Any], label: str, *, allow_nonfinite: bool) -> None:
    b_stat = bd.get("border_status")
    _require(isinstance(b_stat, str) and b_stat in VALID_BORDER_STATUSES, f"{label} invalid border_status={b_stat!r}")
    nf = allow_nonfinite or (b_stat == "NUMERICAL_FAILURE")
    for k in ("left_only_or", "right_only_or", "concordant_or", "border_corrected_or", "beta_corr", "q_hat"):
        _require(k in bd and _is_num(bd[k]), f"{label} missing numeric key {k!r}")
        if not nf:
            _require(math.isfinite(float(bd[k])), f"{label}.{k} must be finite")
    _extract_ci(bd.get("ci95_border_corrected_or"), f"{label}.ci95_border_corrected_or", allow_nonfinite=nf)


def validate_order4_payload(payload: Any) -> Mapping[str, Any]:
    """Validate that `payload` strictly conforms to `exp_a_order4_runner.py` output schema."""
    _require(isinstance(payload, Mapping), "Top-level Order-4 JSON must be a JSON object.")
    for req_key in ("primary_mask", "primary_results_by_mask", "border_breakdowns_pm10", "secondary_endpoints", "verdict"):
        _require(req_key in payload, f"Order-4 JSON missing required top-level key {req_key!r}.")

    ld = payload.get("loader_diagnostics")
    if isinstance(ld, Mapping) and isinstance(ld.get("dev_chroms_loaded"), list):
        bad_ch = sorted(set(str(c) for c in ld["dev_chroms_loaded"]) & SEALED_CHROMS)
        _require(not bad_ch, f"Sealed non-DEV chromosome(s) found in loader_diagnostics: {bad_ch}")

    verdict = payload["verdict"]
    _require(isinstance(verdict, Mapping), "'verdict' must be an object.")
    v_str = verdict.get("verdict")
    _require(isinstance(v_str, str) and v_str in VALID_VERDICTS, f"Invalid verdict={v_str!r}.")
    allow_nf = v_str == "NUMERICAL_FAILURE"
    _require(isinstance(verdict.get("sub_label"), str) and bool(verdict["sub_label"].strip()), "Missing verdict.sub_label.")
    _require(isinstance(verdict.get("direction"), str), "Missing verdict.direction.")
    _require(isinstance(verdict.get("primary_gates_passed"), Mapping), "Missing verdict.primary_gates_passed.")
    _require(isinstance(verdict.get("summary_text"), str), "Missing verdict.summary_text.")
    _extract_ci(verdict.get("primary_or_ci95"), "verdict.primary_or_ci95", allow_nonfinite=allow_nf)

    prim_mask = payload["primary_mask"]
    _require(isinstance(prim_mask, str) and bool(prim_mask.strip()), "'primary_mask' must be non-empty string.")
    by_mask = payload["primary_results_by_mask"]
    _require(isinstance(by_mask, Mapping) and len(by_mask) > 0, "'primary_results_by_mask' must be non-empty object.")
    _require(prim_mask in by_mask and "pm10" in by_mask, f"Primary mask {prim_mask!r}/'pm10' missing from primary_results_by_mask.")

    for mk, m_res in by_mask.items():
        _require(isinstance(m_res, Mapping) and isinstance(m_res.get("waterfall"), Mapping), f"Mask {mk!r} invalid.")
        diag = m_res.get("step_diagnostics")
        _require(isinstance(diag, Mapping), f"Mask {mk!r} missing step_diagnostics.")
        m_nf = allow_nf or bool(m_res.get("numerical_failure", False))
        for nk in ("col1_or_hat", "col1_p_block", "col2_oof_delta_ll_per_event_mean", "col3_observed_margin_mean"):
            _require(nk in diag and _is_num(diag[nk]), f"Mask {mk!r} missing numeric {nk}.")
            if not m_nf:
                _require(math.isfinite(float(diag[nk])), f"Mask {mk!r} {nk} is non-finite.")
        _extract_ci(diag.get("col1_or_ci95"), f"{mk}.col1_or_ci95", allow_nonfinite=m_nf)

    _validate_border_dict(_extract_union_border_dict(by_mask["pm10"]), "pm10.border", allow_nonfinite=allow_nf)

    bd_pm10 = payload["border_breakdowns_pm10"]
    _require(isinstance(bd_pm10, Mapping), "'border_breakdowns_pm10' must be an object.")
    _require(isinstance(bd_pm10.get("concordant_tile_restricted_sensitivity"), Mapping), "Missing concordant_tile_restricted_sensitivity.")
    _validate_border_dict(bd_pm10["concordant_tile_restricted_sensitivity"], "restricted.border", allow_nonfinite=True)
    _require(isinstance(bd_pm10.get("by_read_depth"), Mapping), "Missing by_read_depth.")
    _require(isinstance(bd_pm10.get("by_tissue"), Mapping), "Missing by_tissue.")

    sec = payload["secondary_endpoints"]
    _require(isinstance(sec, Mapping), "'secondary_endpoints' must be an object.")
    for ep_key, _ in SECONDARY_ENDPOINT_ORDER:
        _require(ep_key in sec and isinstance(sec[ep_key], Mapping), f"Missing pre-registered endpoint {ep_key!r}.")
        ep_obj = sec[ep_key]
        _require(isinstance(ep_obj.get("metadata"), Mapping), f"Endpoint {ep_key!r} missing metadata.")
        gr = ep_obj.get("gate_results")
        _require(isinstance(gr, Mapping) and isinstance(gr.get("waterfall"), Mapping), f"Endpoint {ep_key!r} missing gate_results.")
        ed = gr.get("step_diagnostics")
        _require(isinstance(ed, Mapping) and _is_num(ed.get("col1_or_hat")), f"Endpoint {ep_key!r} missing col1_or_hat.")
        _extract_ci(ed.get("col1_or_ci95"), f"{ep_key}.col1_or_ci95", allow_nonfinite=allow_nf or bool(gr.get("numerical_failure", False)))
    return payload


def _fmt_p(p_val: float) -> str:
    if not math.isfinite(p_val):
        return "NaN"
    if p_val < 1e-4:
        return f"{p_val:.1e}"
    return f"{p_val:.4f}" if p_val < 0.01 else f"{p_val:.3f}"


def _compact_gates(gate_res: Mapping[str, Any]) -> str:
    if bool(gate_res.get("numerical_failure", False)):
        return "NUM_FAIL"
    keys = ("col1_fixed_score", "col2_pos_oof_gain", "col3_beats_rivals_76_live", "col4_coding_comb_and_lopo", "col5_border_recovery_gate")
    chars = ["-" if _gate_pass(gate_res, k) is None else ("P" if _gate_pass(gate_res, k) else "F") for k in keys]
    return f"C1–5:[{''.join(chars)}]"


def _short_border_status(status: str) -> str:
    return {
        "PASS_BORDER": "PASS",
        "FAIL_BORDER_ARTEFACT": "FAIL_ART",
        "AMBIGUOUS_BORDER_NOISE": "AMBIG",
        "NUMERICAL_FAILURE": "NUM_FAIL",
        "NOT_EVALUATED": "N/A",
    }.get(status, status)


def _stratum_or_ci(bd: Mapping[str, Any], bk: str, sek: str, ork: str, sd_f0: float) -> tuple[float, float, float]:
    or_h, b, se = _to_float(bd.get(ork)), _to_float(bd.get(bk)), _to_float(bd.get(sek))
    if math.isfinite(b) and math.isfinite(se) and se >= 0.0 and math.isfinite(sd_f0) and sd_f0 > 0.0:
        return (math.exp(b * sd_f0) if not math.isfinite(or_h) else or_h), math.exp((b - Z_CI95 * se) * sd_f0), math.exp((b + Z_CI95 * se) * sd_f0)
    return or_h, or_h, or_h


def _or_axis_bounds(vals: Sequence[float], or_min: float, *, right_pad_frac: float) -> tuple[float, float, float]:
    """Return `(x_lo, x_hi, text_x)` with dedicated right-hand annotation column (zero bar overlap)."""
    finite = [v for v in vals if math.isfinite(v) and v > 0.0]
    finite.extend([1.0, or_min])
    lo, hi = min(finite), max(finite)
    if lo < 0.995:
        lo = min(lo, 1.0 / or_min)
    span = max(hi - lo, 0.08)
    x_lo = lo - 0.10 * span
    text_x = hi + 0.05 * span
    x_hi = hi + right_pad_frac * span
    return x_lo, x_hi, text_x


def _draw_panel_a_masks(ax: Any, payload: Mapping[str, Any], or_min: float) -> None:
    by_mask = payload["primary_results_by_mask"]
    verdict = payload["verdict"]
    prim_key = str(payload["primary_mask"])

    rows: list[tuple[str, str, Mapping[str, Any]]] = [(mk, lbl, by_mask[mk]) for mk, lbl in MASK_ORDER if mk in by_mask]
    seen = {mk for mk, _, _ in rows}
    rows.extend((mk, mk, by_mask[mk]) for mk in sorted(by_mask) if mk not in seen)

    y_pos = np.arange(len(rows), dtype=np.float64)[::-1]
    vals: list[float] = []
    for mk, _, m_res in rows:
        d = m_res["step_diagnostics"]
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{mk}.ci", allow_nonfinite=True)
        vals.extend([_to_float(d.get("col1_or_hat")), lo, hi])

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.08)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-1.25, len(rows) - 0.30)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, ls="-", alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    if x_lo < 1.0 / or_min + 0.005:
        ax.axvline(1.0 / or_min, color=COL_GRAY, lw=0.9, ls=":", alpha=0.7, zorder=1)

    for idx, (mk, _lbl, m_res) in enumerate(rows):
        y = float(y_pos[idx])
        is_prim = mk == prim_key
        d = m_res["step_diagnostics"]
        or_h = _to_float(d.get("col1_or_hat"))
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{mk}.ci", allow_nonfinite=True)
        p_val = _to_float(d.get("col1_p_block"))
        num_fail = bool(m_res.get("numerical_failure", False))
        c5_pass = _gate_pass(m_res, "col5_border_recovery_gate")
        if is_prim:
            ax.axhspan(y - 0.36, y + 0.36, color="#EAF2F8", alpha=0.75, zorder=0)
        col = COL_PURPLE if num_fail else (COL_BLUE if is_prim else (COL_GREEN if c5_pass else COL_VERMILION))
        if math.isfinite(or_h) and math.isfinite(lo) and math.isfinite(hi):
            ax.errorbar(or_h, y, xerr=[[max(0.0, or_h - lo)], [max(0.0, hi - or_h)]], fmt="D" if is_prim else "o",
                        color=col, ecolor=col, elinewidth=2.0 if is_prim else 1.5, capsize=3.8, markersize=7.0 if is_prim else 5.8, zorder=4)
            txt = f"{or_h:.4f} [{lo:.3f}, {hi:.3f}]  p={_fmt_p(p_val)}\n{_compact_gates(m_res)}  Border:{_short_border_status(str(d.get('col5_border_status', 'N/A')))}"
        else:
            ax.plot(1.0, y, marker="x", color=COL_PURPLE, markersize=8.0, mew=2.0, zorder=4)
            txt = f"NON-FINITE  [{_compact_gates(m_res)}]"
        ax.text(text_x, y, txt, va="center", ha="left", fontsize=7.4, color=COL_SLATE, fontweight="bold" if is_prim else "normal", zorder=5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in rows], fontsize=8.6)
    ax.set_xlabel("Within-tile 10.3 bp Conditional OR (per 1 SD, 95% 100-kb Block CI)", fontsize=8.6)
    ax.set_title("A. Primary (±10) & Sensitivity Masks (±7, ±8, ±15) — OR & Col 1–5 Gates", fontsize=9.8, fontweight="bold", loc="left")
    ax.grid(axis="x", color="#DDE2E8", lw=0.6, alpha=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    v_str = str(verdict["verdict"])
    v_col, v_bg = VERDICT_COLORS.get(v_str, (COL_SLATE, COL_LIGHT_BG))
    reasons = ", ".join(str(r) for r in verdict.get("reason_codes", [])[:3])
    box_txt = f"Verdict: {v_str} ({verdict['sub_label']}) | Dir: {verdict['direction']} | Border: {verdict['border_status']}\n{reasons}"
    ax.text(0.015, 0.025, box_txt, transform=ax.transAxes, fontsize=7.2, va="bottom", ha="left", color=COL_SLATE,
            bbox={"boxstyle": "round,pad=0.32", "facecolor": v_bg, "edgecolor": v_col, "lw": 1.1, "alpha": 0.96}, zorder=6)


def _draw_panel_b_endpoints(ax: Any, payload: Mapping[str, Any], or_min: float) -> None:
    prim_res = payload["primary_results_by_mask"][str(payload["primary_mask"])]
    sec = payload["secondary_endpoints"]
    verdict = payload["verdict"]
    ld = payload.get("loader_diagnostics", {})
    obs_c = ld.get("observed_counts", {}) if isinstance(ld, Mapping) else {}
    prim_n = int(obs_c.get("bound_B_primary_ts", round(float(prim_res.get("n_events_mean", 0.0)))))

    rows: list[tuple[str, str, Mapping[str, Any], int]] = [("bound_B_primary_ts", "bound_B_primary_ts (Primary)", prim_res, prim_n)]
    for ep_k, ep_lbl in SECONDARY_ENDPOINT_ORDER:
        ep_o = sec[ep_k]
        n_ev = int(ep_o["metadata"].get("n_events", round(float(ep_o["gate_results"].get("n_events_mean", 0.0)))))
        rows.append((ep_k, ep_lbl, ep_o["gate_results"], n_ev))

    y_pos = np.arange(len(rows), dtype=np.float64)[::-1]
    vals: list[float] = []
    for ep_k, _, gr, _ in rows:
        d = gr["step_diagnostics"]
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{ep_k}.ci", allow_nonfinite=True)
        vals.extend([_to_float(d.get("col1_or_hat")), lo, hi])

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.22)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-0.65, len(rows) - 0.35)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, ls="-", alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    if x_lo < 1.0 / or_min + 0.005:
        ax.axvline(1.0 / or_min, color=COL_GRAY, lw=0.9, ls=":", alpha=0.7, zorder=1)

    thin_cons = verdict.get("thinned_10kb_col1_consistent")
    for idx, (ep_k, _lbl, gr, n_ev) in enumerate(rows):
        y = float(y_pos[idx])
        is_prim, is_thin = (ep_k == "bound_B_primary_ts"), (ep_k == "thinned_10kb")
        d = gr["step_diagnostics"]
        or_h = _to_float(d.get("col1_or_hat"))
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{ep_k}.ci", allow_nonfinite=True)
        num_fail = bool(gr.get("numerical_failure", False))
        c1, c4, c5 = _gate_pass(gr, "col1_fixed_score"), _gate_pass(gr, "col4_coding_comb_and_lopo"), _gate_pass(gr, "col5_border_recovery_gate")

        if is_prim:
            ax.axhspan(y - 0.36, y + 0.36, color="#EAF2F8", alpha=0.75, zorder=0)
        elif is_thin:
            ax.axhspan(y - 0.36, y + 0.36, color="#FEF9E7", alpha=0.75, zorder=0)

        col = COL_PURPLE if num_fail else (COL_BLUE if is_prim else (COL_ORANGE if is_thin else (COL_GREEN if (c5 is True or (c5 is None and c4 is True)) else (COL_SKY if c1 else COL_VERMILION))))
        mk = "D" if is_prim else ("s" if is_thin else "o")
        if math.isfinite(or_h) and math.isfinite(lo) and math.isfinite(hi):
            ax.errorbar(or_h, y, xerr=[[max(0.0, or_h - lo)], [max(0.0, hi - or_h)]], fmt=mk, color=col, ecolor=col,
                        elinewidth=1.8 if is_prim else 1.4, capsize=3.2, markersize=6.4 if is_prim else 5.2, zorder=4)
            if is_thin:
                ctag = "CONSIST" if thin_cons is True else ("INCONSIST" if thin_cons is False else "N/A")
                txt = f"{or_h:.4f} [{lo:.3f}, {hi:.3f}] | n={n_ev:,} | Col-1:{ctag}"
            else:
                txt = f"{or_h:.4f} [{lo:.3f}, {hi:.3f}] | n={n_ev:,} | {_compact_gates(gr)}"
        else:
            ax.plot(1.0, y, marker="x", color=COL_PURPLE, markersize=7.5, mew=1.8, zorder=4)
            txt = f"NON-FINITE | n={n_ev:,} | NUM_FAIL"
        ax.text(text_x, y, txt, va="center", ha="left", fontsize=7.1, color=COL_SLATE, fontweight="bold" if is_prim else "normal", zorder=5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _, _ in rows], fontsize=8.2)
    ax.set_xlabel("Within-tile 10.3 bp Conditional OR (±10 Mask, 95% 100-kb Block CI)", fontsize=8.6)
    ax.set_title("B. Primary + All 7 Pre-Registered Endpoints (±10 Forest Plot)", fontsize=9.8, fontweight="bold", loc="left")
    ax.grid(axis="x", color="#DDE2E8", lw=0.6, alpha=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _draw_panel_c_border_gate(ax: Any, payload: Mapping[str, Any], or_min: float) -> None:
    prim_pm10 = payload["primary_results_by_mask"]["pm10"]
    sd_f0 = _to_float(prim_pm10["step_diagnostics"].get("col1_sd_within_f0", 1.0))
    sd_f0 = sd_f0 if (math.isfinite(sd_f0) and sd_f0 > 0.0) else 1.0

    u_bd = _extract_union_border_dict(prim_pm10)
    r_bd = payload["border_breakdowns_pm10"]["concordant_tile_restricted_sensitivity"]

    specs = (
        ("Concordant", "beta_concordant", "se_concordant_block", "concordant_or", None),
        ("Left-only", "beta_left_only", "se_left_only_block", "left_only_or", None),
        ("Right-only", "beta_right_only", "se_right_only_block", "right_only_or", None),
        ("Recovery-Corr.\n(beta_corr)", "beta_corr", "se_corr_block", "border_corrected_or", "ci95_border_corrected_or"),
    )
    y_base = np.arange(len(specs), dtype=np.float64)[::-1]
    u_pts, r_pts, vals = [], [], []
    for _, bk, sek, ork, cik in specs:
        if cik is not None:
            u_lo, u_hi = _extract_ci(u_bd.get(cik), "union.ci_corr", allow_nonfinite=True)
            r_lo, r_hi = _extract_ci(r_bd.get(cik), "restr.ci_corr", allow_nonfinite=True)
            u_t = (_to_float(u_bd.get(ork)), u_lo, u_hi)
            r_t = (_to_float(r_bd.get(ork)), r_lo, r_hi)
        else:
            u_t = _stratum_or_ci(u_bd, bk, sek, ork, sd_f0)
            r_t = _stratum_or_ci(r_bd, bk, sek, ork, sd_f0)
        u_pts.append(u_t)
        r_pts.append(r_t)
        vals.extend(u_t)
        vals.extend(r_t)

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.02)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-1.38, len(specs) - 0.25)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, ls="-", alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    ax.axhspan(-0.40, 0.40, color="#EDF7F3", alpha=0.75, zorder=0)

    for idx in range(len(specs)):
        yb, is_corr = float(y_base[idx]), (idx == 3)
        u_or, u_lo, u_hi = u_pts[idx]
        r_or, r_lo, r_hi = r_pts[idx]
        u_col = COL_GREEN if is_corr else COL_BLUE
        r_col = COL_VERMILION if is_corr else COL_GRAY
        if math.isfinite(u_or) and math.isfinite(u_lo) and math.isfinite(u_hi):
            ax.errorbar(u_or, yb + 0.14, xerr=[[max(0.0, u_or - u_lo)], [max(0.0, u_hi - u_or)]], fmt="D" if is_corr else "o",
                        color=u_col, ecolor=u_col, elinewidth=1.8 if is_corr else 1.4, capsize=3.2, markersize=6.4 if is_corr else 5.5, zorder=4)
            ax.text(text_x, yb + 0.14, f"Union: {u_or:.4f} [{u_lo:.3f}, {u_hi:.3f}]", va="center", ha="left", fontsize=7.1, color=u_col, fontweight="bold" if is_corr else "normal")
        else:
            ax.text(text_x, yb + 0.14, "Union: NaN", va="center", ha="left", fontsize=7.1, color=COL_PURPLE)
        if math.isfinite(r_or) and math.isfinite(r_lo) and math.isfinite(r_hi):
            ax.errorbar(r_or, yb - 0.14, xerr=[[max(0.0, r_or - r_lo)], [max(0.0, r_hi - r_or)]], fmt="s", mfc="white", mec=r_col,
                        color=r_col, ecolor=r_col, elinewidth=1.2, capsize=2.8, markersize=5.2, zorder=3)
            ax.text(text_x, yb - 0.14, f"Restr: {r_or:.4f} [{r_lo:.3f}, {r_hi:.3f}]", va="center", ha="left", fontsize=6.9, color=COL_GRAY)

    leg_handles = [
        Line2D([0], [0], marker="o", color=COL_BLUE, lw=1.4, markersize=5.5, label="Full Union Tiles (Primary Col 5)"),
        Line2D([0], [0], marker="s", color=COL_GRAY, mfc="white", mec=COL_GRAY, lw=1.2, markersize=5.2, label="Concordant-Tile Restricted"),
    ]
    ax.legend(handles=leg_handles, loc="upper right", fontsize=7.0, frameon=True, framealpha=0.94)
    ax.set_yticks(y_base)
    ax.set_yticklabels([s[0] for s in specs], fontsize=8.4)
    ax.set_xlabel("Conditional 10.3 bp OR (±10 Mask, 95% 100-kb Block CI)", fontsize=8.6)
    ax.set_title("C. Col-5 Recovery-Corrected Border Gate (Union vs. Restricted)", fontsize=9.8, fontweight="bold", loc="left")
    ax.grid(axis="x", color="#DDE2E8", lw=0.6, alpha=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    u_art, r_art = _to_float(u_bd.get("artefact_share_corr")), _to_float(r_bd.get("artefact_share_corr"))
    u_q, u_bc = _to_float(u_bd.get("q_hat")), _to_float(u_bd.get("beta_corr"))
    u_plr, u_pcd = _to_float(u_bd.get("p_left_minus_right")), _to_float(u_bd.get("p_conc_given_det"))
    art_u_s = f"{u_art:.1%}" if math.isfinite(u_art) else "NaN"
    art_r_s = f"{r_art:.1%}" if math.isfinite(r_art) else "NaN"
    bc_s = f"{u_bc:+.4f}" if math.isfinite(u_bc) else "NaN"
    stat_box = (
        f"Union: {u_bd['border_status']} | q_hat={u_q:.3f} | beta_corr={bc_s} | art_share={art_u_s} (<50%)\n"
        f"p_LR={_fmt_p(u_plr)}, p_C|D={_fmt_p(u_pcd)} | Restricted: {r_bd['border_status']} (art_share={art_r_s})\n"
        f"Caveat (Steer 183): pass cannot rule out recovery bias shared identically by both borders"
    )
    ax.text(0.015, 0.02, stat_box, transform=ax.transAxes, fontsize=6.8, va="bottom", ha="left", color=COL_SLATE,
            bbox={"boxstyle": "round,pad=0.30", "facecolor": COL_LIGHT_BG, "edgecolor": COL_GRAY, "lw": 0.9, "alpha": 0.96}, zorder=6)


def _draw_panel_d_subgroups_and_rivals(fig: Any, sub_spec: Any, payload: Mapping[str, Any], or_min: float) -> None:
    inner = GridSpecFromSubplotSpec(1, 2, subplot_spec=sub_spec, width_ratios=[1.35, 1.0], wspace=0.34)
    ax_sub = fig.add_subplot(inner[0, 0])
    ax_riv = fig.add_subplot(inner[0, 1])

    bd_pm10 = payload["border_breakdowns_pm10"]
    by_rd = bd_pm10.get("by_read_depth", {})
    by_tis = bd_pm10.get("by_tissue", {})
    prim_pm10 = payload["primary_results_by_mask"]["pm10"]

    group_rows = [(lbl, by_rd.get(k) if isinstance(by_rd, Mapping) else None) for k, lbl in READ_DEPTH_ORDER]
    group_rows.extend((lbl, by_tis.get(k) if isinstance(by_tis, Mapping) else None) for k, lbl in TISSUE_ORDER)
    y_pos = np.arange(len(group_rows), dtype=np.float64)[::-1]

    parsed: list[dict[str, Any]] = []
    vals: list[float] = []
    for lbl, obj in group_rows:
        row: dict[str, Any] = {"label": lbl, "L": float("nan"), "R": float("nan"), "C": float("nan"), "corr": float("nan"), "tag": "N/A"}
        if isinstance(obj, Mapping):
            mode = str(obj.get("mode", "missing"))
            if mode == "full_border_gate" and isinstance(obj.get("border_gate"), Mapping):
                bg = obj["border_gate"]
                row["L"], row["R"] = _to_float(bg.get("left_only_or")), _to_float(bg.get("right_only_or"))
                row["C"], row["corr"] = _to_float(bg.get("concordant_or")), _to_float(bg.get("border_corrected_or"))
                row["tag"] = _short_border_status(str(bg.get("border_status", "N/A")))
            elif mode == "per_stratum_only":
                for sk, tk in (("left_only", "L"), ("right_only", "R"), ("concordant", "C")):
                    if isinstance(obj.get(sk), Mapping):
                        row[tk] = _to_float(obj[sk].get("or_hat"))
                row["tag"] = "L/R only"
            else:
                row["tag"] = "low-N"
        vals.extend(v for k in ("L", "R", "C", "corr") for v in (row[k],) if math.isfinite(v))
        parsed.append(row)

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=0.45)
    ax_sub.set_xlim(x_lo, x_hi)
    ax_sub.set_ylim(-1.35, len(parsed) - 0.35)
    ax_sub.axvline(1.0, color=COL_SLATE, lw=1.0, ls="-", alpha=0.75, zorder=1)
    ax_sub.axvline(or_min, color=COL_GREEN, lw=1.0, ls="--", alpha=0.8, zorder=1)
    ax_sub.axhline(float(y_pos[2]) - 0.5, color=COL_GRAY, lw=0.8, ls=":", alpha=0.75)

    series = (("C", "Concordant", "o", COL_BLUE, 0.16), ("L", "Left-only", "^", COL_SKY, 0.05),
              ("R", "Right-only", "v", COL_ORANGE, -0.05), ("corr", "Corrected", "D", COL_GREEN, -0.16))
    for idx, row in enumerate(parsed):
        y = float(y_pos[idx])
        for key, _sl, mk, col, dy in series:
            if math.isfinite(row[key]):
                ax_sub.plot(row[key], y + dy, marker=mk, color=col, markersize=5.0, ls="None", zorder=4)
        ax_sub.text(text_x, y, row["tag"], va="center", ha="left", fontsize=7.0, color=COL_SLATE)

    ax_sub.set_yticks(y_pos)
    ax_sub.set_yticklabels([r["label"] for r in parsed], fontsize=7.9)
    ax_sub.set_xlabel("Conditional 10.3 bp OR (±10)", fontsize=8.3)
    ax_sub.set_title("D1. Steer-183 Read-Depth & Tissue", fontsize=9.2, fontweight="bold", loc="left")
    ax_sub.grid(axis="x", color="#DDE2E8", lw=0.6, alpha=0.8)
    ax_sub.spines["top"].set_visible(False)
    ax_sub.spines["right"].set_visible(False)
    handles = [Line2D([0], [0], marker=mk, color=col, ls="None", markersize=5.0, label=sl) for _, sl, mk, col, _ in series]
    ax_sub.legend(handles=handles, loc="lower center", fontsize=6.6, frameon=True, framealpha=0.95, ncol=2)

    # --- D2: Spectral Rival Comparison ---
    d = prim_pm10["step_diagnostics"]
    dll_f0 = _to_float(d.get("col2_oof_delta_ll_per_event_mean"))
    margin = _to_float(d.get("col3_observed_margin_mean"))
    riv_bp = _to_float(d.get("col3_strongest_rival_period_median_bp"))
    dll_riv = (dll_f0 - margin) if (math.isfinite(dll_f0) and math.isfinite(margin)) else float("nan")
    dll_10, dll_30 = _to_float(d.get("col4_comb_10p0_gain_mean")), _to_float(d.get("col4_comb_30p0_gain_mean"))
    lb_p, lb_s = _to_float(d.get("col3_lb_percentile_mean")), _to_float(d.get("col3_lb_studentized_mean"))
    lopo_pos = _to_float(d.get("col4_lopo_mean_positive_plants"))
    n_pl = int(prim_pm10.get("n_plants", 17))

    riv_lbl = f"Rival\n({riv_bp:.1f}bp)" if math.isfinite(riv_bp) else "Top Rival"
    labels = ["Target\n10.3bp", riv_lbl, "Comb\n10.0bp", "Comb\n30.0bp"]
    raw_vals = [dll_f0, dll_riv, dll_10, dll_30]
    p_vals = [v * 1e4 if math.isfinite(v) else 0.0 for v in raw_vals]
    x_b = np.arange(len(labels), dtype=np.float64)
    bars = ax_riv.bar(x_b, p_vals, width=0.56, color=[COL_BLUE, COL_VERMILION, COL_ORANGE, COL_GRAY], edgecolor=COL_SLATE, lw=0.7, zorder=3)
    ax_riv.axhline(0.0, color=COL_SLATE, lw=0.9, zorder=2)

    y_min, y_max = min(min(p_vals), 0.0), max(max(p_vals), 0.2)
    y_span = max(y_max - y_min, 1.0)
    ax_riv.set_ylim(y_min - 0.16 * y_span, y_max + 0.48 * y_span)
    for bp, rv, pv in zip(bars, raw_vals, p_vals):
        ax_riv.text(bp.get_x() + bp.get_width() / 2.0, pv + (0.025 * y_span if pv >= 0 else -0.025 * y_span),
                    f"{pv:+.2f}" if math.isfinite(rv) else "NaN", ha="center", va="bottom" if pv >= 0 else "top", fontsize=7.0, color=COL_SLATE)

    ax_riv.set_xticks(x_b)
    ax_riv.set_xticklabels(labels, fontsize=7.4)
    ax_riv.set_ylabel("OOF ΔLL / event (×10⁻⁴)", fontsize=8.3)
    ax_riv.set_title("D2. Spectral Rivals (±10)", fontsize=9.2, fontweight="bold", loc="left")
    ax_riv.grid(axis="y", color="#DDE2E8", lw=0.6, alpha=0.8)
    ax_riv.spines["top"].set_visible(False)
    ax_riv.spines["right"].set_visible(False)

    m3 = prim_pm10.get("model2_vs_model3")
    m3_s = f" | M2−M3:{float(m3['oof_delta_ll_m2_vs_m3_per_event_mean'])*1e4:+.2f}" if (isinstance(m3, Mapping) and _is_num(m3.get("oof_delta_ll_m2_vs_m3_per_event_mean"))) else ""
    note = f"Margin:{margin*1e4:+.2f} | LBp:{lb_p*1e4:+.2f}, LBs:{lb_s*1e4:+.2f}\nLOPO:{lopo_pos:.1f}/{n_pl} (≥14){m3_s}"
    ax_riv.text(0.03, 0.97, note, transform=ax_riv.transAxes, fontsize=6.5, va="top", ha="left", color=COL_SLATE,
                bbox={"boxstyle": "round,pad=0.26", "facecolor": COL_LIGHT_BG, "edgecolor": COL_GRAY, "lw": 0.8, "alpha": 0.95}, zorder=5)


def render_order4_stipulation_s1_plot(
    payload: Mapping[str, Any],
    out_png: Path,
    *,
    dpi: int = DEFAULT_DPI,
    title_prefix: str | None = None,
) -> dict[str, Any]:
    """Validate an Order-4 runner payload and render the deterministic 4-panel Stipulation-S1 PNG."""
    validate_order4_payload(payload)
    _require(int(dpi) >= 72, f"dpi must be >= 72, got {dpi}")

    fspec = payload.get("frozen_spec", {})
    or_min = float(fspec.get("target_mde_or_pre_detection", DEFAULT_OR_MIN)) if isinstance(fspec, Mapping) else DEFAULT_OR_MIN
    mode_str = str(payload.get("mode", "unknown"))
    verdict = payload["verdict"]
    v_str = str(verdict["verdict"])
    v_col, v_bg = VERDICT_COLORS.get(v_str, (COL_SLATE, COL_LIGHT_BG))

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#495057", "axes.linewidth": 0.8, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0})
    fig = plt.figure(figsize=(16.8, 11.6), dpi=int(dpi), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, left=0.140, right=0.975, top=0.880, bottom=0.085, wspace=0.36, hspace=0.35)

    _draw_panel_a_masks(fig.add_subplot(gs[0, 0]), payload, or_min)
    _draw_panel_b_endpoints(fig.add_subplot(gs[0, 1]), payload, or_min)
    _draw_panel_c_border_gate(fig.add_subplot(gs[1, 0]), payload, or_min)
    _draw_panel_d_subgroups_and_rivals(fig, gs[1, 1], payload, or_min)

    head_prefix = f"{title_prefix} — " if title_prefix else ""
    mode_tag = "REAL DEV" if mode_str == "real_dev" else f"MODE: {mode_str.upper()}"
    fig.suptitle(f"{head_prefix}Experiment A (Maize Mu) — Order-4 Stipulation-S1 Phasing Diagnostic ({mode_tag})",
                 fontsize=13.0, fontweight="bold", color=COL_SLATE, y=0.972)

    p_or = _to_float(verdict.get("primary_or_hat"))
    p_lo, p_hi = _extract_ci(verdict.get("primary_or_ci95"), "verdict.primary_or_ci95", allow_nonfinite=True)
    p_p = _to_float(verdict.get("primary_p_col1"))
    sub_banner = (
        f"FINAL VERDICT: {v_str} [{verdict['sub_label']}]  |  "
        f"Primary ±10 OR = {p_or:.4f} (95% CI [{p_lo:.4f}, {p_hi:.4f}], Col-1 p = {_fmt_p(p_p)})  |  "
        f"Col-5 Border: {verdict['border_status']}  |  panel_restricted (17 plants, 100-kb, α=0.025)"
    )
    fig.text(0.5, 0.927, sub_banner, ha="center", va="center", fontsize=8.6, fontweight="bold", color=COL_SLATE,
             bbox={"boxstyle": "round,pad=0.35", "facecolor": v_bg, "edgecolor": v_col, "lw": 1.3})

    footer = (
        "O.J.R. Stipulation-S1 Diagnostic Plot (20-col frozen X_order4, E4_gw exact 31-mer eligibility, DEV chroms chr1/chr4/chr7/chr10 only).\n"
        "thinned_10kb is pre-registered as a Col-1 directional & effect-size consistency check (Col-4 non-gating). "
        "Border pass cannot rule out recovery bias shared identically by both borders (Steer 183)."
    )
    fig.text(0.5, 0.024, footer, ha="center", va="center", fontsize=7.5, color=COL_GRAY)

    out_path = Path(out_png)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=int(dpi), format="png", facecolor="white", metadata={"Software": PLOTTER_VERSION})
    plt.close(fig)

    size_bytes = out_path.stat().st_size
    _require(size_bytes > 0, f"Rendered PNG is empty at {out_path}")
    return {
        "plotter_version": PLOTTER_VERSION,
        "out_png": str(out_path.resolve()),
        "bytes": int(size_bytes),
        "verdict": v_str,
        "sub_label": str(verdict["sub_label"]),
        "mode": mode_str,
    }


def load_and_render(
    order4_json: Path,
    out_png: Path,
    *,
    dpi: int = DEFAULT_DPI,
    title_prefix: str | None = None,
) -> dict[str, Any]:
    """Load Order-4 JSON from disk, validate strictly, and render the Stipulation-S1 PNG."""
    in_path = Path(order4_json)
    _require(in_path.is_file(), f"Order-4 JSON file not found: {in_path}")
    try:
        payload = json.loads(in_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise Order4PlotSchemaError(f"Failed to parse Order-4 JSON at {in_path}: {exc}") from exc
    return render_order4_stipulation_s1_plot(payload, out_png, dpi=dpi, title_prefix=title_prefix)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Render deterministic 4-panel O.J.R. Stipulation-S1 phasing plot from Order-4 JSON.")
    parser.add_argument("--order4-json", type=Path, required=True, help="Path to Order-4 runner output JSON.")
    parser.add_argument("--out-png", type=Path, required=True, help="Destination path for rendered PNG.")
    parser.add_argument("--dpi", type=int, default=DEFAULT_DPI, help=f"Output PNG DPI (default: {DEFAULT_DPI}).")
    parser.add_argument("--title-prefix", type=str, default=None, help="Optional title prefix.")
    args = parser.parse_args(list(argv) if argv is not None else None)

    summary = load_and_render(args.order4_json, args.out_png, dpi=int(args.dpi), title_prefix=args.title_prefix)
    print(f"[Stipulation-S1] Rendered {summary['out_png']} ({summary['bytes']:,} bytes) | verdict={summary['verdict']} ({summary['sub_label']})")
    return 0


__all__ = ["PLOTTER_VERSION", "Order4PlotSchemaError", "validate_order4_payload", "render_order4_stipulation_s1_plot", "load_and_render", "main"]

if __name__ == "__main__":
    raise SystemExit(main())
