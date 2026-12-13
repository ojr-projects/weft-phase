"""Publication-Quality Plotting Helpers for WEFT-Phase CLI (`scan`, `overlay`, `demo`).

Matplotlib is an optional dependency (`pip install 'weft-phase[plot]'`). Every spectrum
uses broken segments across un-evaluated period gaps (never linearly bridging gaps), and
every paired cellular-vs-naked overlay includes the black dashed midpoint mean line.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np

from weft_phase.dsp import T_BASE_147, T_STEP_146

OUT_GUIDES = [k * 10.2 for k in range(-6, 7)]


def _require_plt():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except ImportError as exc:
        raise ImportError(
            "matplotlib is required for --plot. Install with: pip install 'weft-phase[plot]' (or pip install matplotlib)."
        ) from exc


def _plot_broken_spectrum(ax, freqs: np.ndarray, vals: np.ndarray, **kwargs) -> None:
    per = 1.0 / np.asarray(freqs, dtype=np.float64)
    vals_a = np.asarray(vals, dtype=np.float64)
    segs = [
        (per >= 7.5) & (per <= 9.01),
        (per >= 9.99) & (per <= 10.61),
        (per >= 11.49) & (per <= 13.51),
    ]
    lbl = kwargs.pop("label", None)
    for si, m in enumerate(segs):
        ps, vs = per[m], vals_a[m]
        ord_i = np.argsort(ps)
        ax.plot(ps[ord_i], vs[ord_i], label=(lbl if si == 0 else None), **kwargs)


def plot_scan_result(res: dict, out_path: str | Path) -> Path:
    """Plot broken-line map-free A1 narrowband spectrum (and naked comparison if present)."""
    plt = _require_plt()
    a1 = res["A1"]
    if "rank12" not in a1:
        raise ValueError("Cannot plot scan result without valid rank12 spectrum.")
    mc = a1["rank12"]
    ww = a1["WW-SS"]
    freqs = np.asarray(mc["all_freqs_bp_inv"], dtype=np.float64)
    spec_mc = np.asarray(mc["s1_spectrum"], dtype=np.float64)
    spec_ww = np.asarray(ww["s1_spectrum"], dtype=np.float64)

    has_nak = "naked_A1" in res and "rank12" in res["naked_A1"]
    fig, axes = plt.subplots(1, 2 if has_nak else 1, figsize=(13.5 if has_nak else 8.2, 4.8))
    ax = axes[0] if has_nak else axes

    _plot_broken_spectrum(ax, freqs, spec_mc, color="#1f77b4", lw=2.0,
                          label=f"Rank-12 (M={a1['mask_M_bp']} bp): R_nb={mc['R_nb']:.2f}, z={mc['snr_z_f0']:.2f}, p {mc['p_FWER_str']}, φ={mc['phi_pred_deg']:+.1f}°")
    _plot_broken_spectrum(ax, freqs, spec_ww, color="#ff7f0e", lw=1.4, ls="--",
                          label=f"1-ch WW-SS: R_nb={ww['R_nb']:.2f}, z={ww['snr_z_f0']:.2f}, p {ww['p_FWER_str']}")
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.13, label="ON [10.0, 10.6] bp")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.11, label="SB [7.5,9.0]∪[11.5,13.5] bp")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.11)
    ymax = max(float(np.max(spec_mc)), float(np.max(spec_ww)), 1e-8)
    ax.set_ylim(0.0, ymax * 1.42)
    ax.set_xlabel("Period (bp) [un-evaluated gaps unplotted]")
    ax.set_ylabel("Map-Free A1 Power |Z(f)|²")
    k_lbl = f", 1:K_eff={a1['K_eff_mean']:.1f}" if a1.get("K_eff_mean") else ""
    ax.set_title(f"WEFT-Phase Map-Free A1 Scan ({mc['orientation']}; N={a1['n_a1_pairs']:,}{k_lbl})")
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.93)

    if has_nak:
        ax2 = axes[1]
        nmc = res["naked_A1"]["rank12"]
        spec_n = np.asarray(nmc["s1_spectrum"], dtype=np.float64)
        _plot_broken_spectrum(ax2, freqs, spec_mc, color="#1f77b4", lw=2.0, label=f"Cellular Rank-12 (R_nb={mc['R_nb']:.2f}, p {mc['p_FWER_str']})")
        _plot_broken_spectrum(ax2, freqs, spec_n, color="#d62728", lw=1.7, label=f"Naked Ctrl Rank-12 (R_nb={nmc['R_nb']:.2f}, p {nmc['p_FWER_str']})")
        ax2.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.13)
        ax2.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.11)
        ax2.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.11)
        ax2.set_ylim(0.0, max(float(np.max(spec_mc)), float(np.max(spec_n)), 1e-8) * 1.40)
        ax2.set_xlabel("Period (bp)")
        ax2.set_ylabel("Map-Free A1 Power |Z(f)|²")
        pair = res.get("paired_cell_vs_naked_A1", {})
        ax2.set_title(f"Paired Cellular vs. Naked Control (swap p {pair.get('p_swap_str', 'n/a')})")
        ax2.legend(fontsize=7.6, loc="upper right", framealpha=0.93)

    fig.tight_layout()
    p_out = Path(out_path)
    fig.savefig(p_out, dpi=150)
    plt.close(fig)
    return p_out


def plot_overlay_result(res: dict, out_path: str | Path) -> Path:
    """Plot context-normalized A2 dyad overlay curve (with black dashed pair mean if --naked supplied)."""
    plt = _require_plt()
    a2 = res["A2"]
    r_obs = np.asarray(res["curve_r_obs"], dtype=np.float64)
    dx = T_BASE_147 if r_obs.size == 147 else T_STEP_146

    fig, ax = plt.subplots(figsize=(13.5, 4.6))
    for gx in OUT_GUIDES:
        ax.axvline(gx, color="#888888", lw=(0.75 if abs(gx) < 1e-6 else 0.45), ls=(":" if abs(gx) < 1e-6 else "--"), alpha=(0.55 if abs(gx) < 1e-6 else 0.25))
    ax.axhline(1.0, color="#444444", lw=0.6, ls=":", alpha=0.75)

    ax.plot(dx, r_obs, color="#1f77b4", lw=1.9,
            label=f"Events ({a2['sign']}): φ={a2['phi_rate_deg']:+.2f}°, amp={a2['amp_f0']:.3f}, R_nb={a2['R_nb']:.2f}, p {a2['p_FWER_str']}")
    ys = [r_obs]
    if "naked_curve_r_obs" in res and "naked_A2" in res and "R_nb" in res["naked_A2"]:
        r_nak = np.asarray(res["naked_curve_r_obs"], dtype=np.float64)
        na2 = res["naked_A2"]
        ax.plot(dx, r_nak, color="#d62728", lw=1.65,
                label=f"Naked Ctrl: φ={na2['phi_rate_deg']:+.2f}°, amp={na2['amp_f0']:.3f}, R_nb={na2['R_nb']:.2f}, p {na2['p_FWER_str']}")
        ax.plot(dx, 0.5 * (r_obs + r_nak), color="#111111", lw=1.35, ls="--", alpha=0.92, zorder=6, label="Pair mean ½(r₁+r₂)")
        ys.append(r_nak)
    elif "ww_dyad_curve" in res:
        ww = np.asarray(res["ww_dyad_curve"], dtype=np.float64)
        ww_c = ww - ww.mean()
        ww_sc = 1.0 + 0.08 * (ww_c / max(float(np.max(np.abs(ww_c))), 1e-9))
        ax.plot(T_STEP_146, ww_sc, color="#d62728", lw=1.1, ls=":", alpha=0.8, label=f"Dyad WW-SS ref (scaled; φ={res['dyad_qc']['ww_ss_phi_deg']:+.1f}°)")
        ys.append(ww_sc)

    all_y = np.concatenate(ys)
    ymin, ymax = float(np.min(all_y)), float(np.max(all_y))
    span = max(ymax - ymin, 0.08)
    ax.set_ylim(ymin - 0.10 * span, ymax + 0.36 * span)
    ax.set_xlim(-73.5, 73.5)
    ax.set_xlabel("Signed offset from chemical/reference dyad d (bp) [vertical guides: minor-groove-OUT d = 0, ±10.2k bp]")
    ax.set_ylabel(f"{a2['k_mer_conditioning']}-mer context-normalized rate r(d) = O/E")
    ax.set_title(f"WEFT-Phase Physical A2 Dyad Overlay — {res['claim_scope']}")
    ax.legend(fontsize=7.8, loc="upper right", ncol=3, framealpha=0.93)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    p_out = Path(out_path)
    fig.savefig(p_out, dpi=150)
    plt.close(fig)
    return p_out


def plot_demo_result(res: dict, out_path: str | Path) -> Path:
    """Plot clean 2-panel verification figure for `weft-phase demo`."""
    plt = _require_plt()
    fig, axes = plt.subplots(2, 1, figsize=(13.5, 7.6))

    # Panel A: Map-Free A1 spectra
    ax = axes[0]
    for key, col, lbl in [
        ("OUT_0deg", "#e66101", "Planted OUT (0°)"),
        ("IN_180deg", "#1f77b4", "Planted IN (180°)"),
        ("Null_Control", "#7f7f7f", "Random Null"),
    ]:
        mc = res[key]["A1"]["rank12"]
        _plot_broken_spectrum(ax, np.asarray(mc["all_freqs_bp_inv"]), np.asarray(mc["s1_spectrum"]), color=col, lw=1.9,
                              label=f"{lbl}: φ_A1={mc['phi_pred_deg']:+.1f}°, R_nb={mc['R_nb']:.1f}, p {mc['p_FWER_str']}")
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.12, label="ON [10.0, 10.6] bp")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.10, label="Sidebands")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.10)
    ymax = max(max(res[k]["A1"]["rank12"]["s1_spectrum"]) for k in ("OUT_0deg", "IN_180deg", "Null_Control"))
    ax.set_ylim(0.0, ymax * 1.42)
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Map-Free A1 Power |Z(f)|²")
    ax.set_title("A. Map-Free A1 Recovery (Zero Dyad Map Used — Bundled Mouse ESC Template)")
    ax.legend(fontsize=7.8, loc="upper right", ncol=2, framealpha=0.93)

    # Panel B: Physical A2 OUT vs IN couplet + black dashed pair mean
    ax2 = axes[1]
    c_out = np.asarray(res["OUT_0deg"]["curve_r_obs"])
    c_in = np.asarray(res["IN_180deg"]["curve_r_obs"])
    for gx in OUT_GUIDES:
        ax2.axvline(gx, color="#888888", lw=(0.75 if abs(gx) < 1e-6 else 0.45), ls=(":" if abs(gx) < 1e-6 else "--"), alpha=(0.55 if abs(gx) < 1e-6 else 0.25))
    ax2.axhline(1.0, color="#444444", lw=0.6, ls=":")
    a2o, a2i = res["OUT_0deg"]["A2"], res["IN_180deg"]["A2"]
    ax2.plot(T_BASE_147, c_out, color="#e66101", lw=1.85, label=f"Planted OUT: φ={a2o['phi_rate_deg']:+.1f}°, R_nb={a2o['R_nb']:.1f}")
    ax2.plot(T_BASE_147, c_in, color="#1f77b4", lw=1.85, label=f"Planted IN: φ={a2i['phi_rate_deg']:+.1f}°, R_nb={a2i['R_nb']:.1f}")
    ax2.plot(T_BASE_147, 0.5 * (c_out + c_in), color="#111111", lw=1.35, ls="--", alpha=0.92, label="Pair mean ½(r₁+r₂)")
    all_y = np.concatenate([c_out, c_in])
    span = max(float(np.max(all_y) - np.min(all_y)), 0.1)
    ax2.set_ylim(float(np.min(all_y)) - 0.10 * span, float(np.max(all_y)) + 0.36 * span)
    ax2.set_xlim(-73.5, 73.5)
    ax2.set_xlabel("Offset from dyad d (bp) [vertical guides: minor-groove-OUT d = 0, ±10.2k bp]")
    ax2.set_ylabel("3-mer context-normalized O/E")
    ax2.set_title("B. Physical A2 Overlay: Opposite-Phase OUT vs. IN Waves Cancelling in the Black Dashed Pair Mean")
    ax2.legend(fontsize=7.8, loc="upper right", ncol=3, framealpha=0.93)

    fig.tight_layout()
    p_out = Path(out_path)
    fig.savefig(p_out, dpi=150)
    plt.close(fig)
    return p_out
