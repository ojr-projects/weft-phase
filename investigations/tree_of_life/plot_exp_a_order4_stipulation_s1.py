"""Experiment A (Maize Mu) — Order-4 Stipulation-S1 Multi-Panel Phasing Plot CLI.

Standalone, deterministic, schema-validated plotting CLI rendering the O.J.R.
Stipulation-S1 diagnostic figure directly from the JSON output and Steer-192
hashed `.npz` evidence archive of `investigations/tree_of_life/exp_a_order4_runner.py`.
ZERO AST `assert` statements (`python3 -O` enforced), `<= 700 LOC`.
"""
from __future__ import annotations

import argparse
import hashlib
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

PLOTTER_VERSION: str = "order4_stipulation_s1_plotter_v2.0"
DEFAULT_DPI: int = 220
Z_CI95: float = 1.959963984540054
DEFAULT_OR_MIN: float = 1.05

VALID_VERDICTS: frozenset[str] = frozenset({"PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE"})
VALID_BORDER_STATUSES: frozenset[str] = frozenset({
    "PASS_BORDER", "FAIL_BORDER_ARTEFACT", "AMBIGUOUS_BORDER_NOISE",
    "AMBIGUOUS_BORDER_UNEVEN_RECOVERY", "NUMERICAL_FAILURE", "NOT_EVALUATED",
})
SEALED_CHROMS: frozenset[str] = frozenset({"chr2", "chr3", "chr5", "chr6", "chr8", "chr9"})
GATE_WF_KEYS: tuple[tuple[str, str], ...] = (
    ("col1", "col1_fixed_score"), ("col2", "col2_pos_oof_gain"),
    ("col3", "col3_beats_rivals_76_live"), ("col4", "col4_coding_comb_and_lopo"),
    ("col5", "col5_border_recovery_gate"),
)
MASK_ORDER: tuple[tuple[str, str], ...] = (
    ("pm10", "±10 bp (Primary)"), ("pm7", "±7 bp (Sens.)"),
    ("pm8", "±8 bp (Sens.)"), ("pm15", "±15 bp (Outer)"),
)
SECONDARY_ENDPOINT_ORDER: tuple[tuple[str, str], ...] = (
    ("thinned_10kb", "thinned_10kb [Col-1]"), ("bound_B_inv_m_coord", "bound_B_inv_m_coord"),
    ("singleton_1p1t", "singleton_1p1t"), ("bound_B_strict", "bound_B_strict"),
    ("bound_C_ts", "bound_C_ts"), ("bound_C_all", "bound_C_all"), ("clean_bound_B_ts", "clean_bound_B_ts"),
)
READ_DEPTH_ORDER: tuple[tuple[str, str], ...] = (("reads_1", "Reads = 1"), ("reads_2_3", "Reads 2–3"), ("reads_ge4", "Reads ≥ 4"))
TISSUE_ORDER: tuple[tuple[str, str], ...] = (("Endosperm", "Endosperm"), ("Primary_Leaf", "Primary Leaf"), ("Pollen", "Pollen"), ("Root", "Root"))

# CVD-safe Okabe-Ito palette
COL_BLUE, COL_VERMILION, COL_GREEN, COL_ORANGE = "#0072B2", "#D55E00", "#009E73", "#E69F00"
COL_PURPLE, COL_SKY, COL_SLATE, COL_GRAY, COL_LIGHT_BG = "#CC79A7", "#56B4E9", "#2B2D42", "#6C757D", "#F4F6F9"
VERDICT_COLORS: dict[str, tuple[str, str]] = {
    "PASS": (COL_GREEN, "#E8F6F1"), "FAIL": (COL_VERMILION, "#FDEEE7"),
    "AMBIGUOUS": (COL_ORANGE, "#FDF6E6"), "NUMERICAL_FAILURE": (COL_PURPLE, "#F8ECF3"),
}


class Order4PlotSchemaError(ValueError):
    """Raised when an input Order-4 JSON or evidence archive fails strict schema validation."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise Order4PlotSchemaError(msg)


def _is_num(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool)


def _to_float(val: Any) -> float:
    return float(val) if _is_num(val) else float("nan")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
    for req_key in ("loader_diagnostics", "primary_mask", "primary_results_by_mask", "border_breakdowns_pm10", "secondary_endpoints", "verdict"):
        _require(req_key in payload, f"Order-4 JSON missing required top-level key {req_key!r}.")

    # Steer 205: require non-empty loader_diagnostics with valid DEV chromosomes (zero sealed leaks)
    ld = payload["loader_diagnostics"]
    _require(isinstance(ld, Mapping), "'loader_diagnostics' must be an object.")
    dev_ch = ld.get("dev_chroms_loaded")
    _require(isinstance(dev_ch, list) and len(dev_ch) > 0, "'loader_diagnostics.dev_chroms_loaded' must be a non-empty list.")
    bad_ch = sorted(set(str(c) for c in dev_ch) & SEALED_CHROMS)
    _require(not bad_ch, f"Sealed non-DEV chromosome(s) found in loader_diagnostics: {bad_ch}")

    verdict = payload["verdict"]
    _require(isinstance(verdict, Mapping), "'verdict' must be an object.")
    v_str = verdict.get("verdict")
    _require(isinstance(v_str, str) and v_str in VALID_VERDICTS, f"Invalid verdict={v_str!r}.")
    allow_nf = v_str == "NUMERICAL_FAILURE"
    _require(isinstance(verdict.get("sub_label"), str) and bool(verdict["sub_label"].strip()), "Missing verdict.sub_label.")
    _require(isinstance(verdict.get("direction"), str), "Missing verdict.direction.")
    pg = verdict.get("primary_gates_passed")
    _require(isinstance(pg, Mapping), "Missing verdict.primary_gates_passed.")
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

    # Steer 205: refuse PASS verdict beside failed primary gates or mismatched primary_gates_passed
    prim_res = by_mask[prim_mask]
    union_bd = _extract_union_border_dict(by_mask["pm10"])
    _validate_border_dict(union_bd, "pm10.border", allow_nonfinite=allow_nf)
    wf_flags: dict[str, bool] = {}
    for short_k, wf_k in GATE_WF_KEYS:
        passed = bool(_gate_pass(prim_res, wf_k))
        wf_flags[short_k] = passed
        if short_k in pg:
            _require(bool(pg[short_k]) == passed, f"verdict.primary_gates_passed[{short_k!r}]={pg[short_k]!r} contradicts primary waterfall ({passed}).")
    if v_str == "PASS":
        failed_g = [k for k, ok in wf_flags.items() if not ok]
        _require(not failed_g, f"Inconsistent payload: verdict='PASS' beside failed primary gate(s) {failed_g}.")
        _require(not bool(prim_res.get("numerical_failure", False)), "Inconsistent payload: verdict='PASS' beside numerical_failure=True.")
        _require(str(union_bd.get("border_status")) == "PASS_BORDER", f"Inconsistent payload: verdict='PASS' beside border_status={union_bd.get('border_status')!r}.")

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
    return f"{p_val:.1e}" if p_val < 1e-4 else (f"{p_val:.4f}" if p_val < 0.01 else f"{p_val:.3f}")


def _compact_gates(gate_res: Mapping[str, Any]) -> str:
    if bool(gate_res.get("numerical_failure", False)):
        return "NUM_FAIL"
    chars = ["-" if _gate_pass(gate_res, wf_k) is None else ("P" if _gate_pass(gate_res, wf_k) else "F") for _, wf_k in GATE_WF_KEYS]
    return f"C1–5:[{''.join(chars)}]"


def _short_border_status(status: str) -> str:
    return {
        "PASS_BORDER": "PASS", "FAIL_BORDER_ARTEFACT": "FAIL_ART/NOISE",
        "AMBIGUOUS_BORDER_NOISE": "AMBIG_NOISE", "AMBIGUOUS_BORDER_UNEVEN_RECOVERY": "AMBIG_UR",
        "NUMERICAL_FAILURE": "NUM_FAIL", "NOT_EVALUATED": "N/A",
    }.get(status, status)


def _stratum_or_ci(bd: Mapping[str, Any], bk: str, sek: str, ork: str, sd_f0: float) -> tuple[float, float, float]:
    or_h, b, se = _to_float(bd.get(ork)), _to_float(bd.get(bk)), _to_float(bd.get(sek))
    if math.isfinite(b) and math.isfinite(se) and se >= 0.0 and math.isfinite(sd_f0) and sd_f0 > 0.0:
        return (math.exp(b * sd_f0) if not math.isfinite(or_h) else or_h), math.exp((b - Z_CI95 * se) * sd_f0), math.exp((b + Z_CI95 * se) * sd_f0)
    return or_h, or_h, or_h


def _or_axis_bounds(vals: Sequence[float], or_min: float, *, right_pad_frac: float) -> tuple[float, float, float]:
    finite = [v for v in vals if math.isfinite(v) and v > 0.0] + [1.0, or_min]
    lo, hi = min(finite), max(finite)
    if lo < 0.995:
        lo = min(lo, 1.0 / or_min)
    span = max(hi - lo, 0.08)
    return lo - 0.10 * span, hi + right_pad_frac * span, hi + 0.05 * span


def _style_axis(ax: Any, *, grid_axis: str = "x", title: str = "", xlabel: str = "", title_fs: float = 9.6) -> None:
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=8.4)
    if title:
        ax.set_title(title, fontsize=title_fs, fontweight="bold", loc="left")
    ax.grid(axis=grid_axis, color="#DDE2E8", lw=0.6, alpha=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _load_pm10_spectrum_evidence(payload: Mapping[str, Any], base_dir: Path | None) -> dict[str, Any] | None:
    """Load the 91-frequency rival spectrum from the Steer-192 `.npz` evidence file if present."""
    prim_key = str(payload["primary_mask"])
    prim_res = payload["primary_results_by_mask"][prim_key]
    raw_path, exp_sha = prim_res.get("evidence_npz_path"), prim_res.get("evidence_npz_sha256")
    ev_arch = payload.get("evidence_archive")
    if raw_path is None and isinstance(ev_arch, Mapping):
        m_ev = ev_arch.get("masks", {})
        if isinstance(m_ev, Mapping) and isinstance(m_ev.get(prim_key), Mapping):
            raw_path = m_ev[prim_key].get("path") or m_ev[prim_key].get("rel_path")
            exp_sha = exp_sha or m_ev[prim_key].get("sha256")
    if not isinstance(raw_path, str) or not raw_path.strip():
        return None
    cand = Path(raw_path)
    if not cand.is_file() and base_dir is not None:
        rel_c = (Path(base_dir) / raw_path).resolve()
        if rel_c.is_file():
            cand = rel_c
    if not cand.is_file():
        return None
    if isinstance(exp_sha, str) and exp_sha.strip():
        got_sha = _sha256_file(cand)
        _require(got_sha == exp_sha, f"Steer-192 evidence SHA256 mismatch for {cand}: {got_sha} != {exp_sha}")
    with np.load(cand, allow_pickle=False) as z:
        if "oof_dll_per_freq" not in z or ("freqs" not in z and "freqs_bp" not in z and "periods_bp" not in z):
            return None
        oof_raw = np.asarray(z["oof_dll_per_freq"], dtype=np.float64)
        oof_dll = oof_raw[0] if (oof_raw.ndim == 2 and oof_raw.shape[0] >= 1) else oof_raw
        if "freqs" in z:
            freqs = np.asarray(z["freqs"], dtype=np.float64)
            periods = np.asarray(z["periods_bp"], dtype=np.float64) if "periods_bp" in z else (1.0 / np.maximum(freqs, 1e-12))
        else:
            p_raw = np.asarray(z["periods_bp"] if "periods_bp" in z else z["freqs_bp"], dtype=np.float64)
            if np.nanmax(p_raw) > 1.5:
                periods, freqs = p_raw, 1.0 / np.maximum(p_raw, 1e-12)
            else:
                freqs, periods = p_raw, 1.0 / np.maximum(p_raw, 1e-12)
        if freqs.ndim != 1 or oof_dll.shape != freqs.shape or freqs.size < 10:
            return None
        f0_key = "f0_idx" if "f0_idx" in z else ("f0_index" if "f0_index" in z else None)
        riv_key = "live_offband_1df_indices" if "live_offband_1df_indices" in z else ("live_offband_indices" if "live_offband_indices" in z else None)
        return {
            "path": str(cand), "freqs_bp": freqs, "periods_bp": periods, "oof_dll_per_freq": oof_dll,
            "f0_index": int(z[f0_key].item()) if f0_key is not None else int(np.argmin(np.abs(periods - 10.3))),
            "live_offband_indices": np.asarray(z[riv_key], dtype=np.int64) if riv_key is not None else np.arange(freqs.size, dtype=np.int64),
            "live_coding_indices": np.asarray(z["live_coding_indices"], dtype=np.int64) if "live_coding_indices" in z else np.empty(0, dtype=np.int64),
            "offband_comb_indices": np.asarray(z["offband_comb_indices"], dtype=np.int64) if "offband_comb_indices" in z else np.empty(0, dtype=np.int64),
            "target_band_mask": np.asarray(z["target_band_mask"], dtype=bool) if "target_band_mask" in z else np.zeros(freqs.size, dtype=bool),
        }


def _draw_panel_a_masks(ax: Any, payload: Mapping[str, Any], or_min: float) -> None:
    by_mask, verdict, prim_key = payload["primary_results_by_mask"], payload["verdict"], str(payload["primary_mask"])
    rows: list[tuple[str, str, Mapping[str, Any]]] = [(mk, lbl, by_mask[mk]) for mk, lbl in MASK_ORDER if mk in by_mask]
    seen = {mk for mk, _, _ in rows}
    rows.extend((mk, mk, by_mask[mk]) for mk in sorted(by_mask) if mk not in seen)

    y_pos = np.arange(len(rows), dtype=np.float64)[::-1]
    vals = []
    for mk, _, m_res in rows:
        d = m_res["step_diagnostics"]
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{mk}.ci", allow_nonfinite=True)
        vals.extend([_to_float(d.get("col1_or_hat")), lo, hi])

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.15)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-1.28, len(rows) - 0.30)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    if x_lo < 1.0 / or_min + 0.005:
        ax.axvline(1.0 / or_min, color=COL_GRAY, lw=0.9, ls=":", alpha=0.7, zorder=1)

    for idx, (mk, _lbl, m_res) in enumerate(rows):
        y, is_prim, d = float(y_pos[idx]), (mk == prim_key), m_res["step_diagnostics"]
        or_h, p_val = _to_float(d.get("col1_or_hat")), _to_float(d.get("col1_p_block"))
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{mk}.ci", allow_nonfinite=True)
        num_fail, c5_pass = bool(m_res.get("numerical_failure", False)), _gate_pass(m_res, "col5_border_recovery_gate")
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
        ax.text(text_x, y, txt, va="center", ha="left", fontsize=7.2, color=COL_SLATE, fontweight="bold" if is_prim else "normal", zorder=5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in rows], fontsize=8.4)
    _style_axis(ax, title="A. Primary (±10) & Sensitivity Masks (±7, ±8, ±15) — OR & Col 1–5 Gates",
                xlabel="Within-tile 10.3 bp Conditional OR (per 1 SD, 95% 100-kb Block CI)")
    v_str = str(verdict["verdict"])
    v_col, v_bg = VERDICT_COLORS.get(v_str, (COL_SLATE, COL_LIGHT_BG))
    reasons = ", ".join(str(r) for r in verdict.get("reason_codes", [])[:3])
    ax.text(0.015, 0.025, f"Verdict: {v_str} ({verdict['sub_label']}) | Dir: {verdict['direction']} | Border: {verdict['border_status']}\n{reasons}",
            transform=ax.transAxes, fontsize=7.0, va="bottom", ha="left", color=COL_SLATE,
            bbox={"boxstyle": "round,pad=0.30", "facecolor": v_bg, "edgecolor": v_col, "lw": 1.1, "alpha": 0.96}, zorder=6)


def _draw_panel_b_endpoints(ax: Any, payload: Mapping[str, Any], or_min: float) -> None:
    prim_res, sec, verdict = payload["primary_results_by_mask"][str(payload["primary_mask"])], payload["secondary_endpoints"], payload["verdict"]
    obs_c = payload["loader_diagnostics"].get("observed_counts", {})
    prim_n = int(obs_c.get("bound_B_primary_ts", round(float(prim_res.get("n_events_mean", 0.0))))) if isinstance(obs_c, Mapping) else int(round(float(prim_res.get("n_events_mean", 0.0))))

    rows = [("bound_B_primary_ts", "bound_B_primary_ts (Primary)", prim_res, prim_n, False)]
    for ep_k, ep_lbl in SECONDARY_ENDPOINT_ORDER:
        ep_o = sec[ep_k]
        meta = ep_o["metadata"]
        sw = meta.get("sum_weights")
        raw_n = int(meta.get("n_events", round(float(ep_o["gate_results"].get("n_events_mean", 0.0)))))
        use_eff = (sw is not None and math.isfinite(float(sw)) and int(round(float(sw))) != raw_n)
        rows.append((ep_k, ep_lbl, ep_o["gate_results"], int(round(float(sw))) if use_eff else raw_n, use_eff))

    y_pos = np.arange(len(rows), dtype=np.float64)[::-1]
    vals = []
    for ep_k, _, gr, _, _ in rows:
        d = gr["step_diagnostics"]
        lo, hi = _extract_ci(d.get("col1_or_ci95"), f"{ep_k}.ci", allow_nonfinite=True)
        vals.extend([_to_float(d.get("col1_or_hat")), lo, hi])

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.42)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-0.65, len(rows) - 0.35)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    if x_lo < 1.0 / or_min + 0.005:
        ax.axvline(1.0 / or_min, color=COL_GRAY, lw=0.9, ls=":", alpha=0.7, zorder=1)

    thin_cons = verdict.get("thinned_10kb_col1_consistent")
    for idx, (ep_k, _lbl, gr, n_ev, use_eff) in enumerate(rows):
        y, is_prim, is_thin = float(y_pos[idx]), (ep_k == "bound_B_primary_ts"), (ep_k == "thinned_10kb")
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
        n_tag = f"n_eff={n_ev:,}" if use_eff else f"n={n_ev:,}"
        if math.isfinite(or_h) and math.isfinite(lo) and math.isfinite(hi):
            ax.errorbar(or_h, y, xerr=[[max(0.0, or_h - lo)], [max(0.0, hi - or_h)]], fmt="D" if is_prim else ("s" if is_thin else "o"),
                        color=col, ecolor=col, elinewidth=1.8 if is_prim else 1.4, capsize=3.2, markersize=6.4 if is_prim else 5.2, zorder=4)
            thin_tag = ("CI overlaps primary; sig." if c1 else "CI overlaps primary; not significant") if thin_cons is True else ("INCONSIST" if thin_cons is False else "N/A")
            txt = f"{or_h:.4f} [{lo:.3f}, {hi:.3f}] | {n_tag} | " + (thin_tag if is_thin else _compact_gates(gr))
        else:
            ax.plot(1.0, y, marker="x", color=COL_PURPLE, markersize=7.5, mew=1.8, zorder=4)
            txt = f"NON-FINITE | {n_tag} | NUM_FAIL"
        ax.text(text_x, y, txt, va="center", ha="left", fontsize=6.7, color=COL_SLATE, fontweight="bold" if is_prim else "normal", zorder=5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _, _, _ in rows], fontsize=8.2)
    _style_axis(ax, title="B. Primary + All 7 Pre-Registered Endpoints (±10 Forest Plot)",
                xlabel="Within-tile 10.3 bp Conditional OR (±10 Mask, 95% 100-kb Block CI)")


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
            u_t = (_to_float(u_bd.get(ork)), *_extract_ci(u_bd.get(cik), "union.ci_corr", allow_nonfinite=True))
            r_t = (_to_float(r_bd.get(ork)), *_extract_ci(r_bd.get(cik), "restr.ci_corr", allow_nonfinite=True))
        else:
            u_t, r_t = _stratum_or_ci(u_bd, bk, sek, ork, sd_f0), _stratum_or_ci(r_bd, bk, sek, ork, sd_f0)
        u_pts.append(u_t)
        r_pts.append(r_t)
        vals.extend(u_t + r_t)

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=1.18)
    ax.set_xlim(x_lo, x_hi)
    # Steer 205: reserve dedicated empty band above y=3.14 so the legend NEVER overlaps the first label!
    ax.set_ylim(-1.48, len(specs) + 0.18)
    ax.axvline(1.0, color=COL_SLATE, lw=1.0, alpha=0.75, zorder=1)
    ax.axvline(or_min, color=COL_GREEN, lw=1.1, ls="--", alpha=0.85, zorder=1)
    ax.axhspan(-0.40, 0.40, color="#EDF7F3", alpha=0.75, zorder=0)

    for idx in range(len(specs)):
        yb, is_corr = float(y_base[idx]), (idx == 3)
        u_or, u_lo, u_hi = u_pts[idx]
        r_or, r_lo, r_hi = r_pts[idx]
        u_col, r_col = (COL_GREEN if is_corr else COL_BLUE), (COL_VERMILION if is_corr else COL_GRAY)
        if math.isfinite(u_or) and math.isfinite(u_lo) and math.isfinite(u_hi):
            ax.errorbar(u_or, yb + 0.14, xerr=[[max(0.0, u_or - u_lo)], [max(0.0, u_hi - u_or)]], fmt="D" if is_corr else "o",
                        color=u_col, ecolor=u_col, elinewidth=1.8 if is_corr else 1.4, capsize=3.2, markersize=6.4 if is_corr else 5.5, zorder=4)
            ax.text(text_x, yb + 0.14, f"Union: {u_or:.4f} [{u_lo:.4f}, {u_hi:.4f}]", va="center", ha="left", fontsize=6.8, color=u_col, fontweight="bold" if is_corr else "normal")
        else:
            ax.text(text_x, yb + 0.14, "Union: NaN", va="center", ha="left", fontsize=6.8, color=COL_PURPLE)
        if math.isfinite(r_or) and math.isfinite(r_lo) and math.isfinite(r_hi):
            ax.errorbar(r_or, yb - 0.14, xerr=[[max(0.0, r_or - r_lo)], [max(0.0, r_hi - r_or)]], fmt="s", mfc="white", mec=r_col,
                        color=r_col, ecolor=r_col, elinewidth=1.2, capsize=2.8, markersize=5.2, zorder=3)
            ax.text(text_x, yb - 0.14, f"Restr: {r_or:.4f} [{r_lo:.4f}, {r_hi:.4f}]", va="center", ha="left", fontsize=6.6, color=COL_GRAY)

    leg_handles = [
        Line2D([0], [0], marker="o", color=COL_BLUE, lw=1.4, markersize=5.5, label="Full Union Tiles (Primary Col 5)"),
        Line2D([0], [0], marker="s", color=COL_GRAY, mfc="white", mec=COL_GRAY, lw=1.2, markersize=5.2, label="Concordant-Tile Restricted"),
    ]
    ax.legend(handles=leg_handles, loc="upper left", bbox_to_anchor=(0.01, 0.995), ncol=2, fontsize=6.9, frameon=True, framealpha=0.95)
    ax.set_yticks(y_base)
    ax.set_yticklabels([s[0] for s in specs], fontsize=8.4)
    _style_axis(ax, title="C. Col-5 Recovery-Corrected Border Gate (Union vs. Restricted)",
                xlabel="Conditional 10.3 bp OR (±10 Mask, 95% 100-kb Block CI)")

    u_art, r_art, u_ur = _to_float(u_bd.get("artefact_share_corr")), _to_float(r_bd.get("artefact_share_corr")), _to_float(u_bd.get("max_artefact_share_uneven"))
    u_q, u_bc, u_plr, u_pcd = _to_float(u_bd.get("q_hat")), _to_float(u_bd.get("beta_corr")), _to_float(u_bd.get("p_left_minus_right")), _to_float(u_bd.get("p_conc_given_det"))
    ur_s = f" | max_uneven={u_ur:.1%}" if math.isfinite(u_ur) else ""
    stat_box = (
        f"Union: {u_bd['border_status']} | q_hat={u_q:.3f} | beta_corr={u_bc:+.4f} | art={u_art:.1%}{ur_s}\n"
        f"p_LR={_fmt_p(u_plr)}, p_C|D={_fmt_p(u_pcd)} | Restricted: {r_bd['border_status']} (art={r_art:.1%})\n"
        f"FAIL = artefact or noisy single-border calls; PASS allows <50% artefact & shared-bias caveat"
    ) if (math.isfinite(u_art) and math.isfinite(r_art) and math.isfinite(u_bc)) else (
        f"Union: {u_bd['border_status']} | q_hat={u_q:.3f} | Restricted: {r_bd['border_status']}\n"
        f"FAIL = artefact or noisy single-border calls; PASS allows <50% artefact & shared-bias caveat"
    )
    ax.text(0.015, 0.02, stat_box, transform=ax.transAxes, fontsize=6.5, va="bottom", ha="left", color=COL_SLATE,
            bbox={"boxstyle": "round,pad=0.28", "facecolor": COL_LIGHT_BG, "edgecolor": COL_GRAY, "lw": 0.9, "alpha": 0.96}, zorder=6)


def _draw_panel_d2_spectrum_or_fallback(ax_riv: Any, prim_pm10: Mapping[str, Any], spec_ev: dict[str, Any] | None) -> bool:
    """Plot full 91-frequency rival spectrum from Steer-192 `.npz` evidence (or 4-bar fallback)."""
    d = prim_pm10["step_diagnostics"]
    dll_f0, margin = _to_float(d.get("col2_oof_delta_ll_per_event_mean")), _to_float(d.get("col3_observed_margin_mean"))
    riv_bp, lb_p, lb_s = _to_float(d.get("col3_strongest_rival_period_median_bp")), _to_float(d.get("col3_lb_percentile_mean")), _to_float(d.get("col3_lb_studentized_mean"))
    lopo_pos, n_pl = _to_float(d.get("col4_lopo_mean_positive_plants")), int(prim_pm10.get("n_plants", 17))
    m3 = prim_pm10.get("model2_vs_model3")
    m3_s = f" | M2−M3:{float(m3['oof_delta_ll_m2_vs_m3_per_event_mean'])*1e4:+.2f}" if (isinstance(m3, Mapping) and _is_num(m3.get("oof_delta_ll_m2_vs_m3_per_event_mean"))) else ""
    note = f"Margin:{margin*1e4:+.2f} | LBp:{lb_p*1e4:+.2f}, LBs:{lb_s*1e4:+.2f}\nLOPO:{lopo_pos:.1f}/{n_pl} (≥14){m3_s}"

    if spec_ev is not None:
        freqs, periods, y_sc = spec_ev["freqs_bp"], spec_ev["periods_bp"], spec_ev["oof_dll_per_freq"] * 1e4
        f0_i, riv_idx, cod_idx, cmb_idx, tband = int(spec_ev["f0_index"]), spec_ev["live_offband_indices"], spec_ev["live_coding_indices"], spec_ev["offband_comb_indices"], spec_ev["target_band_mask"]
        order = np.argsort(freqs)
        ax_riv.axhline(0.0, color=COL_SLATE, lw=0.85, zorder=1)
        if np.any(tband):
            ax_riv.axvspan(float(np.min(freqs[tband])), float(np.max(freqs[tband])), color="#D6EAF8", alpha=0.55, zorder=0)
        ax_riv.plot(freqs[order], y_sc[order], color="#AEB6BF", lw=0.9, zorder=2)
        if riv_idx.size > 0:
            ax_riv.scatter(freqs[riv_idx], y_sc[riv_idx], s=14, color=COL_GRAY, alpha=0.75, zorder=3, label="76 rivals")
            top_i = int(riv_idx[int(np.nanargmax(y_sc[riv_idx]))])
            ax_riv.scatter([freqs[top_i]], [y_sc[top_i]], s=46, marker="o", color=COL_VERMILION, edgecolor=COL_SLATE, lw=0.7, zorder=5, label=f"Top ({periods[top_i]:.1f}bp)")
        if cod_idx.size > 0:
            ax_riv.scatter(freqs[cod_idx], y_sc[cod_idx], s=26, marker="^", color=COL_PURPLE, zorder=4, label="Coding 3/6/9")
        if cmb_idx.size > 0:
            ax_riv.scatter(freqs[cmb_idx], y_sc[cmb_idx], s=24, marker="s", color=COL_ORANGE, zorder=4, label="Comb 15/30")
        ax_riv.scatter([freqs[f0_i]], [y_sc[f0_i]], s=56, marker="D", color=COL_BLUE, edgecolor="white", lw=0.7, zorder=6, label=f"10.3bp")
        fin_y = y_sc[np.isfinite(y_sc)]
        y_min, y_max = (float(min(np.min(fin_y), 0.0)), float(max(np.max(fin_y), 0.2))) if fin_y.size else (-0.5, 1.0)
        y_sp = max(y_max - y_min, 0.8)
        ax_riv.set_ylim(y_min - 0.14 * y_sp, y_max + 0.58 * y_sp)
        ax_riv.set_xlim(0.015, 0.515)
        ax_riv.set_xticks([1.0 / 30.0, 1.0 / 10.3, 1.0 / 6.0, 1.0 / 3.0, 0.5])
        ax_riv.set_xticklabels(["30bp", "10.3bp", "6bp", "3bp", "2bp"], fontsize=7.0)
        ax_riv.set_ylabel("OOF ΔLL / event (×10⁻⁴)", fontsize=8.2)
        _style_axis(ax_riv, grid_axis="y", title="D2. Full 91-Freq Rival Spectrum (±10)", xlabel="Frequency f (91 freqs; ticks: period)", title_fs=9.1)
        ax_riv.legend(loc="upper right", bbox_to_anchor=(0.99, 0.80), fontsize=5.9, frameon=True, framealpha=0.92, ncol=2, handletextpad=0.3, columnspacing=0.6)
        ax_riv.text(0.02, 0.98, note, transform=ax_riv.transAxes, fontsize=6.2, va="top", ha="left", color=COL_SLATE,
                    bbox={"boxstyle": "round,pad=0.23", "facecolor": COL_LIGHT_BG, "edgecolor": COL_GRAY, "lw": 0.8, "alpha": 0.95}, zorder=7)
        return True

    # Graceful 4-bar fallback ONLY when a synthetic fixture has no Steer-192 .npz attached
    dll_riv = (dll_f0 - margin) if (math.isfinite(dll_f0) and math.isfinite(margin)) else float("nan")
    dll_10, dll_30 = _to_float(d.get("col4_comb_10p0_gain_mean")), _to_float(d.get("col4_comb_30p0_gain_mean"))
    labels = ["Target\n10.3bp", f"Rival\n({riv_bp:.1f}bp)" if math.isfinite(riv_bp) else "Top Rival", "Comb\n10.0bp", "Comb\n30.0bp"]
    raw_vals = [dll_f0, dll_riv, dll_10, dll_30]
    p_vals = [v * 1e4 if math.isfinite(v) else 0.0 for v in raw_vals]
    x_b = np.arange(len(labels), dtype=np.float64)
    bars = ax_riv.bar(x_b, p_vals, width=0.56, color=[COL_BLUE, COL_VERMILION, COL_ORANGE, COL_GRAY], edgecolor=COL_SLATE, lw=0.7, zorder=3)
    ax_riv.axhline(0.0, color=COL_SLATE, lw=0.9, zorder=2)
    y_min, y_max = min(min(p_vals), 0.0), max(max(p_vals), 0.2)
    y_sp = max(y_max - y_min, 1.0)
    ax_riv.set_ylim(y_min - 0.16 * y_sp, y_max + 0.48 * y_sp)
    for bp, rv, pv in zip(bars, raw_vals, p_vals):
        ax_riv.text(bp.get_x() + bp.get_width() / 2.0, pv + (0.025 * y_sp if pv >= 0 else -0.025 * y_sp),
                    f"{pv:+.2f}" if math.isfinite(rv) else "NaN", ha="center", va="bottom" if pv >= 0 else "top", fontsize=7.0, color=COL_SLATE)
    ax_riv.set_xticks(x_b)
    ax_riv.set_xticklabels(labels, fontsize=7.3)
    ax_riv.set_ylabel("OOF ΔLL / event (×10⁻⁴)", fontsize=8.2)
    _style_axis(ax_riv, grid_axis="y", title="D2. Spectral Rivals (±10, summary)", title_fs=9.1)
    ax_riv.text(0.03, 0.97, note, transform=ax_riv.transAxes, fontsize=6.4, va="top", ha="left", color=COL_SLATE,
                bbox={"boxstyle": "round,pad=0.25", "facecolor": COL_LIGHT_BG, "edgecolor": COL_GRAY, "lw": 0.8, "alpha": 0.95}, zorder=5)
    return False


def _draw_panel_d_subgroups_and_rivals(fig: Any, sub_spec: Any, payload: Mapping[str, Any], or_min: float, spec_ev: dict[str, Any] | None) -> bool:
    inner = GridSpecFromSubplotSpec(1, 2, subplot_spec=sub_spec, width_ratios=[1.20, 1.18], wspace=0.33)
    ax_sub, ax_riv = fig.add_subplot(inner[0, 0]), fig.add_subplot(inner[0, 1])
    bd_pm10 = payload["border_breakdowns_pm10"]
    by_rd, by_tis = bd_pm10.get("by_read_depth", {}), bd_pm10.get("by_tissue", {})
    prim_pm10 = payload["primary_results_by_mask"]["pm10"]

    group_rows = [(lbl, by_rd.get(k) if isinstance(by_rd, Mapping) else None) for k, lbl in READ_DEPTH_ORDER]
    group_rows.extend((lbl, by_tis.get(k) if isinstance(by_tis, Mapping) else None) for k, lbl in TISSUE_ORDER)
    y_pos = np.arange(len(group_rows), dtype=np.float64)[::-1]

    parsed, vals = [], []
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

    x_lo, x_hi, text_x = _or_axis_bounds(vals, or_min, right_pad_frac=0.62)
    ax_sub.set_xlim(x_lo, x_hi)
    ax_sub.set_ylim(-1.35, len(parsed) - 0.35)
    ax_sub.axvline(1.0, color=COL_SLATE, lw=1.0, alpha=0.75, zorder=1)
    ax_sub.axvline(or_min, color=COL_GREEN, lw=1.0, ls="--", alpha=0.8, zorder=1)
    ax_sub.axhline(float(y_pos[2]) - 0.5, color=COL_GRAY, lw=0.8, ls=":", alpha=0.75)

    series = (("C", "Concordant", "o", COL_BLUE, 0.16), ("L", "Left-only", "^", COL_SKY, 0.05),
              ("R", "Right-only", "v", COL_ORANGE, -0.05), ("corr", "Corrected", "D", COL_GREEN, -0.16))
    for idx, row in enumerate(parsed):
        y = float(y_pos[idx])
        for key, _sl, mk, col, dy in series:
            if math.isfinite(row[key]):
                ax_sub.plot(row[key], y + dy, marker=mk, color=col, markersize=5.0, ls="None", zorder=4)
        ax_sub.text(text_x, y, row["tag"], va="center", ha="left", fontsize=6.6, color=COL_SLATE)

    ax_sub.set_yticks(y_pos)
    ax_sub.set_yticklabels([r["label"] for r in parsed], fontsize=7.9)
    _style_axis(ax_sub, title="D1. Read-Depth & Tissue", xlabel="Conditional 10.3 bp OR (±10)", title_fs=9.1)
    handles = [Line2D([0], [0], marker=mk, color=col, ls="None", markersize=5.0, label=sl) for _, sl, mk, col, _ in series]
    ax_sub.legend(handles=handles, loc="lower center", fontsize=6.3, frameon=True, framealpha=0.95, ncol=2)
    return _draw_panel_d2_spectrum_or_fallback(ax_riv, prim_pm10, spec_ev)


def render_order4_stipulation_s1_plot(
    payload: Mapping[str, Any],
    out_png: Path,
    *,
    dpi: int = DEFAULT_DPI,
    title_prefix: str | None = None,
    base_dir: Path | None = None,
) -> dict[str, Any]:
    """Validate an Order-4 runner payload and render the deterministic 4-panel Stipulation-S1 PNG."""
    validate_order4_payload(payload)
    _require(int(dpi) >= 72, f"dpi must be >= 72, got {dpi}")

    spec_ev = _load_pm10_spectrum_evidence(payload, base_dir)
    fspec = payload.get("frozen_spec", {})
    or_min = float(fspec.get("target_mde_or_pre_detection", DEFAULT_OR_MIN)) if isinstance(fspec, Mapping) else DEFAULT_OR_MIN
    mode_str, verdict = str(payload.get("mode", "unknown")), payload["verdict"]
    v_str = str(verdict["verdict"])
    v_col, v_bg = VERDICT_COLORS.get(v_str, (COL_SLATE, COL_LIGHT_BG))

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#495057", "axes.linewidth": 0.8, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0})
    fig = plt.figure(figsize=(17.0, 11.8), dpi=int(dpi), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, left=0.135, right=0.978, top=0.878, bottom=0.085, wspace=0.35, hspace=0.35)

    _draw_panel_a_masks(fig.add_subplot(gs[0, 0]), payload, or_min)
    _draw_panel_b_endpoints(fig.add_subplot(gs[0, 1]), payload, or_min)
    _draw_panel_c_border_gate(fig.add_subplot(gs[1, 0]), payload, or_min)
    used_full_spectrum = _draw_panel_d_subgroups_and_rivals(fig, gs[1, 1], payload, or_min, spec_ev)

    head_prefix = f"{title_prefix} — " if title_prefix else ""
    mode_tag = "REAL DEV" if mode_str == "real_dev" else f"MODE: {mode_str.upper()}"
    fig.suptitle(f"{head_prefix}Experiment A (Maize Mu) — Order-4 Stipulation-S1 Phasing Diagnostic ({mode_tag})",
                 fontsize=13.0, fontweight="bold", color=COL_SLATE, y=0.972)

    p_or, p_p = _to_float(verdict.get("primary_or_hat")), _to_float(verdict.get("primary_p_col1"))
    p_lo, p_hi = _extract_ci(verdict.get("primary_or_ci95"), "verdict.primary_or_ci95", allow_nonfinite=True)
    u_bd = _extract_union_border_dict(payload["primary_results_by_mask"]["pm10"])
    c_or = _to_float(verdict.get("or_corrected", u_bd.get("border_corrected_or")))
    c_tag = f" | Corr OR={c_or:.4f}" if math.isfinite(c_or) else ""
    sub_banner = (
        f"FINAL VERDICT: {v_str} [{verdict['sub_label']}]  |  "
        f"Primary ±10 OR={p_or:.4f} [{p_lo:.4f}, {p_hi:.4f}], p={_fmt_p(p_p)}{c_tag}  |  "
        f"Col-5: {verdict['border_status']}  |  panel_restricted (17 plants, 100-kb, α=0.025)"
    )
    fig.text(0.5, 0.927, sub_banner, ha="center", va="center", fontsize=8.4, fontweight="bold", color=COL_SLATE,
             bbox={"boxstyle": "round,pad=0.34", "facecolor": v_bg, "edgecolor": v_col, "lw": 1.3})

    footer = (
        "O.J.R. Stipulation-S1 Diagnostic Plot (20-col frozen X_order4, E4_gw exact 31-mer eligibility, DEV chroms chr1/chr4/chr7/chr10 only).\n"
        "thinned_10kb is pre-registered as Col-1 consistency only. Border FAIL = artefact or noisy single-border calls; PASS requires <50% artefact across Ruling-A uneven-recovery range & cannot rule out shared two-border bias."
    )
    fig.text(0.5, 0.024, footer, ha="center", va="center", fontsize=7.3, color=COL_GRAY)

    out_path = Path(out_png)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=int(dpi), format="png", facecolor="white", metadata={"Software": PLOTTER_VERSION})
    plt.close(fig)

    size_bytes = out_path.stat().st_size
    _require(size_bytes > 0, f"Rendered PNG is empty at {out_path}")
    return {
        "plotter_version": PLOTTER_VERSION, "out_png": str(out_path.resolve()), "bytes": int(size_bytes),
        "verdict": v_str, "sub_label": str(verdict["sub_label"]), "mode": mode_str,
        "used_full_91freq_spectrum": bool(used_full_spectrum),
    }


def load_and_render(order4_json: Path, out_png: Path, *, dpi: int = DEFAULT_DPI, title_prefix: str | None = None) -> dict[str, Any]:
    """Load Order-4 JSON from disk, validate strictly, and render the Stipulation-S1 PNG."""
    in_path = Path(order4_json)
    _require(in_path.is_file(), f"Order-4 JSON file not found: {in_path}")
    try:
        payload = json.loads(in_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise Order4PlotSchemaError(f"Failed to parse Order-4 JSON at {in_path}: {exc}") from exc
    return render_order4_stipulation_s1_plot(payload, out_png, dpi=dpi, title_prefix=title_prefix, base_dir=in_path.parent)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Render deterministic 4-panel O.J.R. Stipulation-S1 phasing plot from Order-4 JSON.")
    parser.add_argument("--order4-json", type=Path, required=True, help="Path to Order-4 runner output JSON.")
    parser.add_argument("--out-png", type=Path, required=True, help="Destination path for rendered PNG.")
    parser.add_argument("--dpi", type=int, default=DEFAULT_DPI, help=f"Output PNG DPI (default: {DEFAULT_DPI}).")
    parser.add_argument("--title-prefix", type=str, default=None, help="Optional title prefix.")
    args = parser.parse_args(list(argv) if argv is not None else None)
    summary = load_and_render(args.order4_json, args.out_png, dpi=int(args.dpi), title_prefix=args.title_prefix)
    print(f"[Stipulation-S1] Rendered {summary['out_png']} ({summary['bytes']:,} bytes) | verdict={summary['verdict']} ({summary['sub_label']}) | 91freq={summary['used_full_91freq_spectrum']}")
    return 0


__all__ = ["PLOTTER_VERSION", "Order4PlotSchemaError", "validate_order4_payload", "render_order4_stipulation_s1_plot", "load_and_render", "main"]

if __name__ == "__main__":
    raise SystemExit(main())
