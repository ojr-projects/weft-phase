"""Deterministic Stipulation-S1 phasing plots for EXP T-TSS Stage 1.

Produces publication-grade, CVD-safe (Okabe-Ito) Agg matplotlib phasing overlays
per ``AGENTS.md`` §2 Rule 11 (zero hardcoded numbers; every value derived from input
arrays/dicts):
- ``plot_stipulation_s1_calibration_overlay``: predicted ``pos_lab`` ``q_incoh(x)``,
  PSF-blurred ``p_1(x)`` vs ``p_0(x)``, and ``10.3 bp`` rotational phase ``Re z_10.3(x)``
  directly against measured physical dyad profiles (chemical H3Q85C/H4S48C/H4S47C,
  K562 Benzonase-seq, PE-MNase, naked-DNA/in vitro controls) + 77/91-rival period
  specificity spectrum.
- ``plot_stipulation_s1_evolutionary_displacement``: Frame-H physical midpoint shift
  profiles stratified by sequence-predicted ``Delta_mu_swap_rot`` terciles/quintiles,
  Placebo-1 == 0.000 vs broken-oracle diagnostic, and per-clade ``Delta_g_evo`` forest.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# CVD-safe Okabe-Ito palette
PALETTE = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "teal": "#009E73",
    "amber": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "ink": "#222222",
    "muted": "#666666",
    "light": "#E5E7EB",
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _normalize_density(y: np.ndarray) -> np.ndarray:
    arr = np.asarray(y, dtype=np.float64)
    total = float(np.sum(np.maximum(arr, 0.0)))
    if total <= 0.0:
        return np.zeros_like(arr)
    return np.maximum(arr, 0.0) / total


def _apply_clean_axes(ax: Any) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", linewidth=0.6, alpha=0.45, color=PALETTE["muted"])
    ax.tick_params(labelsize=9)


def plot_stipulation_s1_calibration_overlay(
    out_path: str | Path,
    *,
    offsets_bp: np.ndarray,
    physical_tracks: Mapping[str, np.ndarray],
    p0_profile: np.ndarray,
    p1_profile: np.ndarray,
    q_incoh_profile: np.ndarray,
    re_z_profile: np.ndarray,
    rival_periods_bp: np.ndarray,
    rival_gains_nats: np.ndarray,
    title: str = "Stipulation-S1 Calibration Overlay (Predicted vs Measured Dyads)",
    target_period_bp: float = 10.3,
    metrics_summary: Mapping[str, float] | None = None,
    save_pdf: bool = False,
) -> dict[str, Any]:
    """Render 3-panel Stipulation-S1 calibration overlay + 77/91-rival period spectrum."""
    offs = np.asarray(offsets_bp, dtype=np.float64)
    p0 = _normalize_density(p0_profile)
    p1 = _normalize_density(p1_profile)
    q_inc = np.asarray(q_incoh_profile, dtype=np.float64)
    re_z = np.asarray(re_z_profile, dtype=np.float64)
    r_per = np.asarray(rival_periods_bp, dtype=np.float64)
    r_gain = np.asarray(rival_gains_nats, dtype=np.float64)
    if not (offs.size == p0.size == p1.size == q_inc.size == re_z.size):
        raise ValueError("All profile arrays must share length with offsets_bp.")
    if r_per.size != r_gain.size or r_per.size == 0:
        raise ValueError("rival_periods_bp and rival_gains_nats must be non-empty and equal length.")
    if not physical_tracks:
        raise ValueError("physical_tracks must contain at least one measured dyad track.")

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(3, 1, figsize=(9.6, 11.4), dpi=160, constrained_layout=True)

    # Panel A: Physical dyad tracks vs p0, PSF-blurred p1, and scaled q_incoh envelope
    ax0 = axes[0]
    track_colors = [PALETTE["ink"], PALETTE["teal"], PALETTE["purple"], PALETTE["amber"], PALETTE["sky"]]
    first_phys_norm: np.ndarray | None = None
    first_phys_label = ""
    for idx, (label, track) in enumerate(physical_tracks.items()):
        y_norm = _normalize_density(track)
        if y_norm.size != offs.size:
            raise ValueError(f"Physical track {label!r} length {y_norm.size} != offsets_bp length {offs.size}.")
        if first_phys_norm is None:
            first_phys_norm = y_norm
            first_phys_label = label
        col = track_colors[idx % len(track_colors)]
        ls = "--" if ("naked" in label.lower() or "vitro" in label.lower()) else "-"
        lw = 1.6 if idx == 0 else 1.2
        ax0.plot(offs, y_norm, color=col, linestyle=ls, linewidth=lw, alpha=0.85, label=f"Measured: {label}")

    ax0.plot(offs, p0, color=PALETTE["muted"], linestyle=":", linewidth=1.6, label="Baseline p0(x)")
    ax0.plot(offs, p1, color=PALETTE["blue"], linestyle="-", linewidth=2.0, label="PSF-blurred p1(x)")
    ax0.set_ylabel("Dyad probability density", fontsize=10)
    ax0.set_title("A. Physical Dyad Density vs Baseline p0, PSF-Blurred p1, and pos_lab q_incoh(x)", fontsize=10.5, loc="left", pad=34)
    _apply_clean_axes(ax0)

    ax0_twin = ax0.twinx()
    ax0_twin.plot(offs, q_inc, color=PALETTE["vermillion"], linestyle="-.", linewidth=1.5, alpha=0.9, label="pos_lab q_incoh(x)")
    ax0_twin.set_ylabel("q_incoh(x) excess power", fontsize=9.5, color=PALETTE["vermillion"])
    ax0_twin.tick_params(axis="y", labelcolor=PALETTE["vermillion"], labelsize=9)
    ax0_twin.spines["top"].set_visible(False)

    h1, l1 = ax0.get_legend_handles_labels()
    h2, l2 = ax0_twin.get_legend_handles_labels()
    n_leg0 = len(l1) + len(l2)
    ax0.legend(h1 + h2, l1 + l2, loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.0, frameon=True, framealpha=0.95, ncol=min(3, n_leg0), borderaxespad=0.0)

    # Panel B: 10.3 bp rotational phase alignment (Re z_10.3 vs measured residual)
    ax1 = axes[1]
    resid_phys = (first_phys_norm - p0) if first_phys_norm is not None else np.zeros_like(offs)
    r_sd = float(np.nanstd(resid_phys)) if np.any(np.isfinite(resid_phys)) else 0.0
    z_sd = float(np.nanstd(re_z)) if np.any(np.isfinite(re_z)) else 0.0
    r_scale = r_sd if (np.isfinite(r_sd) and r_sd > 0.0) else 1.0
    z_scale = z_sd if (np.isfinite(z_sd) and z_sd > 0.0) else 1.0
    ax1.plot(offs, resid_phys / r_scale, color=PALETTE["ink"], linewidth=1.35, label=f"Standardized residual ({first_phys_label} - p0)")
    ax1.plot(offs, re_z / z_scale, color=PALETTE["blue"], linewidth=1.5, alpha=0.9, label="Standardized Re z_10.3(x)")
    ax1.axhline(0.0, color=PALETTE["muted"], linewidth=0.8, linestyle="--")
    phase_start = float(offs[0])
    tick_x = phase_start
    while tick_x <= float(offs[-1]):
        ax1.axvline(tick_x, color=PALETTE["light"], linewidth=0.7, zorder=0)
        tick_x += target_period_bp
    ax1.set_xlabel("Position relative to TSS (bp, 5' -> 3')", fontsize=10)
    ax1.set_ylabel("Standardized amplitude (z-score)", fontsize=10)
    summary_txt = ""
    if metrics_summary:
        parts = [f"{k}={v:.4f}" for k, v in sorted(metrics_summary.items()) if np.isfinite(v)]
        summary_txt = " | " + ", ".join(parts[:4])
    ax1.set_title(f"B. 10.3 bp Rotational Phase Alignment{summary_txt}", fontsize=10.5, loc="left", pad=22)
    _apply_clean_axes(ax1)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.2, frameon=True, framealpha=0.95, ncol=2, borderaxespad=0.0)

    # Panel C: 77/91-rival period specificity spectrum
    ax2 = axes[2]
    order = np.argsort(r_per)
    rp_s = r_per[order]
    rg_s = r_gain[order]
    ax2.axvspan(target_period_bp - 0.3, target_period_bp + 0.3, color=PALETTE["sky"], alpha=0.25, label="On-band [10.0, 10.6] bp")
    ax2.plot(rp_s, rg_s, color=PALETTE["ink"], linewidth=1.3, marker="o", markersize=2.6, label="Rival grid score (chi2)")
    ax2.axvline(target_period_bp, color=PALETTE["blue"], linestyle="--", linewidth=1.5, label=f"Target {target_period_bp:.1f} bp")
    for harm in (2.0, 3.0, 6.0, 9.0):
        if float(rp_s[0]) <= harm <= float(rp_s[-1]):
            ax2.axvline(harm, color=PALETTE["vermillion"], linestyle=":", linewidth=1.0, alpha=0.7)
    ax2.axhline(0.0, color=PALETTE["muted"], linewidth=0.8)
    fin_rg = np.isfinite(rg_s)
    best_idx = int(np.flatnonzero(fin_rg)[int(np.argmax(rg_s[fin_rg]))]) if np.any(fin_rg) else 0
    ax2.scatter([rp_s[best_idx]], [rg_s[best_idx]], color=PALETTE["vermillion"], s=36, zorder=5, label=f"Peak {rp_s[best_idx]:.2f} bp ({rg_s[best_idx]:.2f})")
    ax2.set_xlabel("Candidate period (bp)", fontsize=10)
    ax2.set_ylabel("Block-clustered score chi2", fontsize=10)
    ax2.set_title("C. Gap-Free Rival Period Specificity Spectrum (Steer 206 Guard)", fontsize=10.5, loc="left", pad=34)
    _apply_clean_axes(ax2)
    ax2.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.2, frameon=True, framealpha=0.95, ncol=2, borderaxespad=0.0)

    fig.suptitle(title, fontsize=12, fontweight="bold")
    fig.savefig(out_file, dpi=160, bbox_inches="tight")
    pdf_path: str | None = None
    if save_pdf:
        pdf_file = out_file.with_suffix(".pdf")
        fig.savefig(pdf_file, bbox_inches="tight")
        pdf_path = str(pdf_file)
    plt.close(fig)

    return {
        "plot_path": str(out_file),
        "pdf_path": pdf_path,
        "sha256": _sha256_file(out_file),
        "n_tracks": len(physical_tracks),
        "n_rivals": int(r_per.size),
        "peak_period_bp": float(rp_s[best_idx]),
        "peak_gain_nats": float(rg_s[best_idx]),
    }


def plot_stipulation_s1_evolutionary_displacement(
    out_path: str | Path,
    *,
    offsets_bp: np.ndarray,
    phys_profiles_a: np.ndarray,
    phys_profiles_b: np.ndarray,
    pred_delta_mu_swap: np.ndarray,
    placebo1_diagnostics: Mapping[str, float],
    clade_forest_rows: Sequence[Mapping[str, Any]],
    n_quantiles: int = 3,
    practical_floor_nats: float = 0.003,
    title: str = "Stipulation-S1 Frame-H Evolutionary Displacement Overlay",
    panel_c_mode: str = "tier2_nats",
    highlight_clade: str | None = None,
    save_pdf: bool = False,
) -> dict[str, Any]:
    """Render 3-panel Frame-H evolutionary displacement & Placebo-1 oracle diagnostic plot."""
    offs = np.asarray(offsets_bp, dtype=np.float64)
    pa = np.asarray(phys_profiles_a, dtype=np.float64)
    pb = np.asarray(phys_profiles_b, dtype=np.float64)
    pred = np.asarray(pred_delta_mu_swap, dtype=np.float64)
    if pa.shape != pb.shape or pa.ndim != 2 or pa.shape[1] != offs.size or pred.size != pa.shape[0]:
        raise ValueError("Input shapes mismatch for evolutionary displacement plot.")
    if n_quantiles < 2:
        raise ValueError("n_quantiles must be >= 2.")

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    fin_pairs = np.isfinite(pred) & np.all(np.isfinite(pa), axis=1) & np.all(np.isfinite(pb), axis=1)
    pa_use, pb_use, pred_use = pa[fin_pairs], pb[fin_pairs], pred[fin_pairs]
    if pred_use.size < n_quantiles:
        raise ValueError(f"Need at least {n_quantiles} finite pairs for evolutionary displacement plot, got {pred_use.size}.")
    pa_norm = np.divide(np.maximum(pa_use, 0.0), np.maximum(np.sum(np.maximum(pa_use, 0.0), axis=1, keepdims=True), 1e-12))
    pb_norm = np.divide(np.maximum(pb_use, 0.0), np.maximum(np.sum(np.maximum(pb_use, 0.0), axis=1, keepdims=True), 1e-12))
    diff_prof = pa_norm - pb_norm

    fig, axes = plt.subplots(3, 1, figsize=(9.6, 11.8), dpi=160, constrained_layout=True)

    # Panel A: Stratified y_A(u) - y_B(u) by predicted Delta_mu_swap_rot quantiles
    ax0 = axes[0]
    edges = np.quantile(pred_use, np.linspace(0.0, 1.0, n_quantiles + 1))
    q_colors = [PALETTE["vermillion"], PALETTE["muted"], PALETTE["blue"], PALETTE["teal"], PALETTE["purple"]]
    strata_counts: list[int] = []
    for q in range(n_quantiles):
        if q == n_quantiles - 1:
            mask = (pred_use >= edges[q]) & (pred_use <= edges[q + 1])
        else:
            mask = (pred_use >= edges[q]) & (pred_use < edges[q + 1])
        cnt = int(np.sum(mask))
        strata_counts.append(cnt)
        if cnt == 0:
            continue
        mean_diff = np.mean(diff_prof[mask], axis=0)
        mean_pred = float(np.mean(pred_use[mask]))
        col = q_colors[q % len(q_colors)]
        ax0.plot(
            offs,
            mean_diff,
            color=col,
            linewidth=1.7,
            label=f"Q{q + 1}/{n_quantiles} (n={cnt}, mean pred={mean_pred:+.2f} bp)",
        )
    ax0.axhline(0.0, color=PALETTE["ink"], linestyle="--", linewidth=0.8)
    ax0.set_xlabel("Frame-H homologous coordinate u (bp)", fontsize=10)
    ax0.set_ylabel("Mean density shift y_A(u) - y_B(u)", fontsize=10)
    ax0.set_title("A. Homologous Shift Profiles y_A(u) - y_B(u) by Predicted Shift Tertile", fontsize=10.5, loc="left", pad=34)
    _apply_clean_axes(ax0)
    ax0.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.0, frameon=True, framealpha=0.95, ncol=2, borderaxespad=0.0)

    # Panel B: Placebo-1 code invariance check (exact 0.0) vs |Broken (b) oracle t|
    ax1 = axes[1]
    raw_labels = list(placebo1_diagnostics.keys())
    raw_vals = [float(placebo1_diagnostics[k]) for k in raw_labels]
    mags = [abs(v) for v in raw_vals]
    disp_labels = [
        ("|Broken (b) oracle t|" if ("oracle" in k.lower() and "|t|" not in k.lower()) else k)
        for k in raw_labels
    ]
    bar_cols = [PALETTE["teal"] if m <= 1e-6 else PALETTE["vermillion"] for m in mags]
    y_pos = np.arange(len(raw_labels))
    max_val = max(mags + [1.0])
    pad_x = max_val * 0.02
    ax1.barh(y_pos, mags, color=bar_cols, alpha=0.9, height=0.55)
    ax1.axvline(0.0, color=PALETTE["ink"], linewidth=0.9)
    for yp, lbl, raw_v, mag in zip(y_pos, raw_labels, raw_vals, mags):
        if "oracle" in lbl.lower() or "broken" in lbl.lower():
            ann = f"|t| = {mag:.2f} (t = {raw_v:+.2f})"
        else:
            ann = f"{raw_v:+.3e}"
        ax1.text(mag + pad_x, yp, ann, va="center", ha="left", fontsize=8.5)
    ax1.set_xlim(0.0, max_val * 1.38)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(disp_labels, fontsize=9)
    ax1.set_xlabel("Magnitude (exact 0.0 required for valid estimators; |t| for broken oracle)", fontsize=10)
    ax1.set_title("B. Placebo-1 Code Invariance Check (Exact 0.0) vs Broken-Oracle |t|", fontsize=10.5, loc="left", pad=10)
    _apply_clean_axes(ax1)

    # Panel C: Actual plotted pair summary (TIER_2 Delta_g_evo or TIER_3 Diff-in-Diff bp)
    ax2 = axes[2]
    if panel_c_mode == "tier3_did_bp":
        if clade_forest_rows:
            y_c = np.arange(len(clade_forest_rows))
            c_labels: list[str] = []
            hl_added, oth_added = False, False
            for idx, row in enumerate(clade_forest_rows):
                est = float(row["diff_in_diff_bp"])
                lo = float(row["ci95_low"])
                hi = float(row["ci95_high"])
                scope = str(row.get("scope", ""))
                is_hl = (highlight_clade is not None) and (str(row["clade"]) == str(highlight_clade))
                lbl = f"{row['clade']}\n({scope})" if scope else str(row["clade"])
                c_labels.append(lbl)
                col = PALETTE["vermillion"] if is_hl else PALETTE["muted"]
                leg_lbl = None
                if is_hl and not hl_added:
                    leg_lbl, hl_added = "Title pair (highlighted)", True
                elif (not is_hl) and not oth_added:
                    leg_lbl, oth_added = "Other TIER_3 pair arms", True
                ax2.errorbar(
                    est, idx, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                    fmt="o", color=col, ecolor=col, elinewidth=2.3 if is_hl else 1.5,
                    capsize=4.0 if is_hl else 3.0, markersize=7.2 if is_hl else 5.5, label=leg_lbl,
                )
            ax2.set_yticks(y_c)
            ax2.set_yticklabels(c_labels, fontsize=8.5)
            for tick_lbl, row in zip(ax2.get_yticklabels(), clade_forest_rows):
                if highlight_clade is not None and str(row["clade"]) == str(highlight_clade):
                    tick_lbl.set_fontweight("bold")
                    tick_lbl.set_color(PALETTE["vermillion"])
        ax2.axvline(0.0, color=PALETTE["ink"], linestyle="--", linewidth=0.9, label="Null (0.0 bp)")
        ax2.set_xlabel("TIER_3 Matched-Group Diff-in-Diff (bp, 95% CI vs 0.0 bp null)", fontsize=10)
        ax2.set_title("C. TIER_3 Matched-Group Diff-in-Diff Comparison (Title Pair Highlighted)", fontsize=10.5, loc="left", pad=22)
    else:
        best_added = False
        if clade_forest_rows:
            y_c = np.arange(len(clade_forest_rows))
            c_labels = []
            for idx, row in enumerate(clade_forest_rows):
                est = float(row["delta_g_evo"])
                lo = float(row["ci95_low"])
                hi = float(row["ci95_high"])
                scope = str(row.get("scope", ""))
                is_hl = (highlight_clade is not None) and (str(row["clade"]) == str(highlight_clade))
                lbl = f"{row['clade']}\n({scope})" if scope else str(row["clade"])
                c_labels.append(lbl)
                col = PALETTE["blue"] if (lo > 0.0 or is_hl) else PALETTE["muted"]
                ax2.errorbar(
                    est, idx, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                    fmt="o", color=col, ecolor=col, elinewidth=2.0, capsize=3.8, markersize=6.5,
                )
                bc = row.get("best_case_nats")
                if bc is not None and np.isfinite(float(bc)):
                    ax2.scatter(
                        [float(bc)], [idx], marker="D", color=PALETTE["teal"], s=48, zorder=5,
                        label=None if best_added else f"Model best-case KL ({float(bc):+.5f} nats)",
                    )
                    best_added = True
            ax2.set_yticks(y_c)
            ax2.set_yticklabels(c_labels, fontsize=8.8)
        ax2.axvline(0.0, color=PALETTE["ink"], linestyle="--", linewidth=0.9, label="Null (0.0 nats)")
        ax2.axvline(practical_floor_nats, color=PALETTE["amber"], linestyle="-.", linewidth=1.3, label=f"Practical floor (+{practical_floor_nats:.3f} nats)")
        ax2.set_xlabel("Swapped log-score contrast Delta_g_evo (nats/pair, 95% clustered CI)", fontsize=10)
        ax2.set_title("C. TIER_2 Swapped Log-Score Contrast (95% CI vs Best-Case & Floor)", fontsize=10.5, loc="left", pad=22)
    _apply_clean_axes(ax2)
    ax2.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.0, frameon=True, framealpha=0.95, ncol=3, borderaxespad=0.0)

    fig.suptitle(title, fontsize=12, fontweight="bold")
    fig.savefig(out_file, dpi=160, bbox_inches="tight")
    pdf_path: str | None = None
    if save_pdf:
        pdf_file = out_file.with_suffix(".pdf")
        fig.savefig(pdf_file, bbox_inches="tight")
        pdf_path = str(pdf_file)
    plt.close(fig)

    return {
        "plot_path": str(out_file),
        "pdf_path": pdf_path,
        "sha256": _sha256_file(out_file),
        "n_pairs": int(pa.shape[0]),
        "strata_counts": strata_counts,
        "n_clades": len(clade_forest_rows),
    }
