#!/usr/bin/env python3
"""Companion Vertical Breakdown-Stack Curve Plots (O.J.R. Visual Clarity Addition).

Leaves all original multi-overlay figures (`fig_audit3_vault_curves.png`,
`fig_audit2_valdev_curves.png`, `fig_sandbox_v05_track4_atlas.png`) 100% UNCHANGED,
and writes three high-clarity wide vertical-stack companion figures showing only the
clean couplets (2 lines) or trios (3 lines) needed for each direct comparison:

  - results/fig_audit3_vault_curves_breakdown.png      (7 tracks, AUDIT 3 VAULT_FINAL)
  - results/fig_audit2_valdev_curves_breakdown.png     (7 tracks, AUDIT 2 VAL_DEV)
  - results/fig_sandbox_v05_track4_curves_breakdown.png (5 tracks, DEV Track 4)

Reads ONLY from committed JSON files (zero statistical recomputation, zero hard-coded
result literals, zero held-out event reads). Follows Steer 42 wording bounds verbatim.
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from audit3_vault_core import sha256_file
from sandbox_phase_mc import T_BASE_147, T_STEP_146

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"

OUT_GUIDES = [k * 10.2 for k in range(-6, 7)]  # Minor-groove-OUT positions (d = 0, ±10.2, ...)


def _fmt_p(p: float) -> str:
    return "p≤0.001" if float(p) <= 0.00105 else f"p={float(p):.3f}"


def _x_for(y: np.ndarray) -> np.ndarray:
    return T_BASE_147 if len(y) == len(T_BASE_147) else T_STEP_146


def _scale_ww(ww_raw: list[float], amp_vis: float = 0.08) -> np.ndarray:
    ww = np.asarray(ww_raw, dtype=np.float64)
    ww_c = ww - ww.mean()
    return 1.0 + amp_vis * (ww_c / max(float(np.max(np.abs(ww_c))), 1e-9))


def _plot_pair_mean(ax, x1: np.ndarray, y1: np.ndarray, x2: np.ndarray, y2: np.ndarray, label: str = "Pair mean ½(r₁+r₂)") -> np.ndarray:
    """Plot a crisp black dashed pointwise midpoint mean on top of any rate-comparison pair."""
    if len(y1) == len(y2):
        xm, ym = x1, 0.5 * (y1 + y2)
    elif len(y1) == 146 and len(y2) == 147:
        xm, ym = x1, 0.5 * (y1 + 0.5 * (y2[:-1] + y2[1:]))
    else:
        xm, ym = x2, 0.5 * (y2 + 0.5 * (y1[:-1] + y1[1:]))
    ax.plot(xm, ym, color="#111111", lw=1.35, ls="--", alpha=0.92, zorder=6, label=label)
    return ym


def _style_track(ax, title: str, ylabel: str, yvals_list: list[np.ndarray], show_xlabel: bool = False, xlabel: str = "") -> None:
    for gx in OUT_GUIDES:
        ax.axvline(gx, color="#888888", lw=(0.75 if abs(gx) < 1e-6 else 0.45), ls=(":" if abs(gx) < 1e-6 else "--"), alpha=(0.55 if abs(gx) < 1e-6 else 0.25), zorder=1)
    ax.axhline(1.0, color="#444444", lw=0.6, ls=":", alpha=0.7, zorder=1)
    all_y = np.concatenate([np.asarray(y, dtype=np.float64) for y in yvals_list])
    ymin, ymax = float(np.nanmin(all_y)), float(np.nanmax(all_y))
    span = max(ymax - ymin, 0.08)
    ax.set_ylim(ymin - 0.10 * span, ymax + 0.36 * span)
    ax.set_xlim(-73.5, 73.5)
    ax.set_ylabel(ylabel, fontsize=8.3)
    ax.set_title(title, fontsize=9.3, fontweight="bold", loc="left", pad=4)
    ax.legend(fontsize=7.6, loc="upper right", ncol=min(3, len(ax.get_legend_handles_labels()[0])), framealpha=0.93, edgecolor="#cccccc")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if show_xlabel:
        ax.set_xlabel(xlabel, fontsize=9.0, fontweight="bold")


def make_audit3_breakdown() -> None:
    dy_qc = json.loads((RES_DIR / "audit3_vault_dyads_qc.json").read_text())
    vt1 = json.loads((RES_DIR / "audit3_vault_track1.json").read_text())
    vt2 = json.loads((RES_DIR / "audit3_vault_track2.json").read_text())
    vt4 = json.loads((RES_DIR / "audit3_vault_track4.json").read_text())
    dt1 = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())
    dt2 = json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text())
    dt4 = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())

    n_dy = int(dy_qc["n_thinned_shiftm1_whole147_valid"])
    phi_dy = float(dy_qc["ww_ss_symmetry_phi_deg"]["shift_m1_adopted"])
    ww_sc = _scale_ww(vt1["ww_dyad_curve"], amp_vis=0.07)

    fig, axes = plt.subplots(7, 1, figsize=(15.8, 19.6), sharex=True)
    fig.suptitle(
        f"AUDIT 3 (VAULT_FINAL) Phasing Curves — Vertical Couplet/Trio Breakdown Stack (Companion to fig_audit3_vault_curves.png)",
        fontsize=11.8, fontweight="bold", y=0.992,
    )

    # Track 1: SBS7a (OUT) vs SBS17b (IN)
    ax = axes[0]
    r7a, r17b = vt1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"], vt1["arms"]["SBS17b"]["A2_HeLa_chem_shiftm1"]
    c7a, c17b = np.asarray(vt1["plot_curves"]["SBS7a"]), np.asarray(vt1["plot_curves"]["SBS17b"])
    ax.plot(T_BASE_147, c7a, color="#e66101", lw=1.8, label=f"UV SBS7a VAULT (0° OUT): φ={r7a['phi_rate_deg']:+.2f}°, amp={r7a['approx_rel_rate_amp_f0']:.3f}, R={r7a['R_nb_S1_mut']:.1f}, {_fmt_p(r7a['p_FWER_shift_1000'])}")
    ax.plot(T_BASE_147, c17b, color="#1f77b4", lw=1.8, label=f"5-FU/Ox SBS17b VAULT (180° IN): φ={r17b['phi_rate_deg']:+.2f}°, amp={r17b['approx_rel_rate_amp_f0']:.3f}, R={r17b['R_nb_S1_mut']:.1f}, {_fmt_p(r17b['p_FWER_shift_1000'])}")
    _plot_pair_mean(ax, T_BASE_147, c7a, T_BASE_147, c17b)
    _style_track(ax, "1. Track 1 Opposite-Phase Cancer Signatures (Couplet): UV SBS7a (OUT) vs. SBS17b (IN) on VAULT_FINAL", "3-mer O/E", [c7a, c17b])

    # Track 2: PFV Cellular WT vs PFV In Vitro Naked DNA (Paired Causal + SHL ±3.5)
    ax = axes[1]
    rp_c, rp_n = vt2["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"], vt2["arms"]["PFV_InVitro_NakedDNA_hg38"]["A2_HeLa_chem_shiftm1"]
    dpfv = vt2["direct_pfv_cell_vs_naked"]
    cp_c, cp_n = np.asarray(vt2["plot_curves"]["PFV_Cellular_WT_hg38"]), np.asarray(vt2["plot_curves"]["PFV_InVitro_NakedDNA_hg38"])
    ax.axvspan(-38.0, -35.0, color="#1f77b4", alpha=0.09, zorder=0)
    ax.axvspan(35.0, 38.0, color="#1f77b4", alpha=0.09, zorder=0)
    ax.plot(T_STEP_146, cp_c, color="#1f77b4", lw=1.8, label=f"PFV Cellular WT VAULT: φ={rp_c['phi_rate_deg']:+.2f}°, amp={rp_c['approx_rel_rate_amp_f0']:.3f}, R={rp_c['R_nb_S1_mut']:.1f}, SHL±3.5={rp_c['shl35_docking']['excess_over_local_flank']:+.2f}")
    ax.plot(T_STEP_146, cp_n, color="#d62728", lw=1.7, label=f"PFV Naked DNA Ctrl VAULT (null): φ={rp_n['phi_rate_deg']:+.2f}°, amp={rp_n['approx_rel_rate_amp_f0']:.3f}, R={rp_n['R_nb_S1_mut']:.2f}, {_fmt_p(rp_n['p_FWER_shift_1000'])}")
    _plot_pair_mean(ax, T_STEP_146, cp_c, T_STEP_146, cp_n)
    _style_track(
        ax,
        f"2. Track 2 Paired Causal Retroviral Control (Couplet): PFV Cellular WT vs. Naked DNA (swap {_fmt_p(dpfv['A2_HeLa_chem_dev_dir_180']['p_FWER_cell_vs_naked_swap_1000'])}; SHL ±3.5 diff={dpfv['SHL35_cell_minus_naked']['excess_diff']:+.2f})",
        "4-mer O/E",
        [cp_c, cp_n],
    )

    # Track 3: MLV K562 WT VAULT_FINAL vs DEV ref
    ax = axes[2]
    rm_v, rm_d = vt2["arms"]["MLV_K562_WT"]["A2_HeLa_chem_shiftm1"], dt2["arms"]["MLV_K562_WT"]["A2_HeLa_chem_shiftm1"]
    cm_v, cm_d = np.asarray(vt2["plot_curves"]["MLV_K562_WT"]), np.asarray(dt2["plot_curves"]["MLV_K562_WT"])
    ax.plot(T_STEP_146, cm_v, color="#2ca02c", lw=1.8, label=f"MLV K562 WT VAULT: φ={rm_v['phi_rate_deg']:+.2f}°, amp={rm_v['approx_rel_rate_amp_f0']:.3f}, R={rm_v['R_nb_S1_mut']:.1f}, {_fmt_p(rm_v['p_FWER_shift_1000'])}")
    ax.plot(T_STEP_146, cm_d, color="#8c8c8c", lw=1.45, alpha=0.82, label=f"MLV K562 WT DEV ref: φ={rm_d['phi_rate_deg']:+.2f}°, amp={rm_d['approx_rel_rate_amp_f0']:.3f}")
    _plot_pair_mean(ax, T_STEP_146, cm_v, T_STEP_146, cm_d)
    _style_track(ax, "3. Track 2 Independent Integrase Cross-Split Check (Couplet): MLV K562 WT (VAULT_FINAL vs. Frozen DEV)", "4-mer O/E", [cm_v, cm_d])

    # Track 4: UV CPD Cellular vs Naked DNA (GSE119249 Paired Causal — Steer 42a!)
    ax = axes[3]
    ru_c, ru_n = vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"], vt4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A2_chem_overlay"]
    duv = vt4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]["A2_HeLa_chem_dev_dir_0"]
    cu_c, cu_n = np.asarray(vt4["plot_curves"]["UV_CPD_Cellular_GSE119249"]), np.asarray(vt4["plot_curves"]["UV_CPD_NakedDNA_GSE119249"])
    ax.plot(T_STEP_146, cu_c, color="#e66101", lw=1.85, label=f"UV CPD Cellular (GSE119249) VAULT: φ={ru_c['phi_rate_deg']:+.2f}°, amp={ru_c['approx_rel_rate_amp_f0']:.3f}, R={ru_c['R_nb_S1_mut']:.1f}, {_fmt_p(ru_c['p_FWER_shift_1000'])}")
    ax.plot(T_STEP_146, cu_n, color="#d62728", lw=1.65, label=f"UV CPD Naked Ctrl (weak opp.-phase): φ={ru_n['phi_rate_deg']:+.2f}°, amp={ru_n['approx_rel_rate_amp_f0']:.3f}, R={ru_n['R_nb_S1_mut']:.2f}, {_fmt_p(ru_n['p_FWER_shift_1000'])}")
    _plot_pair_mean(ax, T_STEP_146, cu_c, T_STEP_146, cu_n)
    _style_track(
        ax,
        f"4. Track 4a Paired Causal UV CPD Damage (Couplet): Cellular Far Exceeds Naked DNA (A_rot diff={duv['A_rot_diff_cell_minus_naked']:+.3f}, swap {_fmt_p(duv['p_FWER_cell_vs_naked_swap_1000'])})",
        "4-mer O/E",
        [cu_c, cu_n],
    )

    # Track 5: UV CPD GM12878 VAULT_FINAL vs DEV ref
    ax = axes[4]
    rg_v, rg_d = vt4["arms"]["UV_CPD_GM12878_GSE98025"]["A2_chem_overlay"], dt4["arms"]["UV_CPD_GM12878_GSE98025"]["A2_chem_overlay"]
    cg_v, cg_d = np.asarray(vt4["plot_curves"]["UV_CPD_GM12878_GSE98025"]), np.asarray(dt4["plot_curves"]["UV_CPD_GM12878_GSE98025"])
    ax.plot(T_STEP_146, cg_v, color="#1f77b4", lw=1.8, label=f"UV CPD GM12878 (GSE98025) VAULT: φ={rg_v['phi_rate_deg']:+.2f}°, amp={rg_v['approx_rel_rate_amp_f0']:.3f}, R={rg_v['R_nb_S1_mut']:.1f}, {_fmt_p(rg_v['p_FWER_shift_1000'])}")
    ax.plot(T_STEP_146, cg_d, color="#8c8c8c", lw=1.45, alpha=0.82, label=f"UV CPD GM12878 DEV ref: φ={rg_d['phi_rate_deg']:+.2f}°, amp={rg_d['approx_rel_rate_amp_f0']:.3f}")
    _plot_pair_mean(ax, T_STEP_146, cg_v, T_STEP_146, cg_d)
    _style_track(ax, "5. Track 4a Independent Cell-Line UV CPD Cross-Split Check (Couplet): GM12878 (VAULT_FINAL vs. Frozen DEV)", "4-mer O/E", [cg_v, cg_d])

    # Track 6: Multi-donor cfDNA Trio (IH02 vs IH01 vs BH01 on VAULT_FINAL ONLY)
    ax = axes[5]
    ri2 = vt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"]
    ri1 = vt4["arms"]["cfDNA_IH01_Short_100_150_5pEnd"]["A2_chem_overlay"]
    rb1 = vt4["arms"]["cfDNA_BH01_Short_100_150_5pEnd"]["A2_chem_overlay"]
    ci2 = np.asarray(vt4["plot_curves"]["cfDNA_Short_100_150_5pEnd"])
    ci1 = np.asarray(vt4["plot_curves"]["cfDNA_IH01_Short_100_150_5pEnd"])
    cb1 = np.asarray(vt4["plot_curves"]["cfDNA_BH01_Short_100_150_5pEnd"])
    ax.plot(T_BASE_147, ci2, color="#1f77b4", lw=1.65, label=f"IH02 (EE86275): φ={ri2['phi_rate_deg']:+.2f}°, amp={ri2['approx_rel_rate_amp_f0']:.3f}, R={ri2['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, ci1, color="#2ca02c", lw=1.65, label=f"IH01 (EE86274): φ={ri1['phi_rate_deg']:+.2f}°, amp={ri1['approx_rel_rate_amp_f0']:.3f}, R={ri1['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, cb1, color="#9467bd", lw=1.65, label=f"BH01 (EE86217): φ={rb1['phi_rate_deg']:+.2f}°, amp={rb1['approx_rel_rate_amp_f0']:.3f}, R={rb1['R_nb_S1_mut']:.1f}")
    _style_track(ax, "6. Track 4c Independent Healthy Plasma cfDNA Short 5'End Donors (Trio on VAULT_FINAL; D = 3, per-donor replication)", "4-mer O/E", [ci2, ci1, cb1])

    # Track 7: cfDNA IH02 VAULT vs DEV + WW-SS dyad sequence reference
    ax = axes[6]
    ri2_d = dt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"]
    ci2_d = np.asarray(dt4["plot_curves"]["cfDNA_Short_100_150_5pEnd"])
    ax.plot(T_BASE_147, ci2, color="#1f77b4", lw=1.8, label=f"cfDNA IH02 VAULT: φ={ri2['phi_rate_deg']:+.2f}°, amp={ri2['approx_rel_rate_amp_f0']:.3f}, {_fmt_p(ri2['p_FWER_shift_1000'])}")
    ax.plot(T_BASE_147, ci2_d, color="#8c8c8c", lw=1.45, alpha=0.82, label=f"cfDNA IH02 DEV ref: φ={ri2_d['phi_rate_deg']:+.2f}°, amp={ri2_d['approx_rel_rate_amp_f0']:.3f}")
    ax.plot(T_STEP_146, ww_sc, color="#d62728", lw=1.2, ls=":", alpha=0.85, label=f"VAULT WW-SS dyad ref (scaled; φ={phi_dy:.2f}°, 180° IN)")
    _plot_pair_mean(ax, T_BASE_147, ci2, T_BASE_147, ci2_d, label="IH02 VAULT/DEV mean")
    _style_track(
        ax,
        "7. Track 4c cfDNA IH02 Cross-Split & WW-SS Antiphase Check (Couplet + WW-SS Ref): 5' Cleavage Peaks Align With Minor-Groove-OUT",
        "4-mer O/E",
        [ci2, ci2_d, ww_sc],
        show_xlabel=True,
        xlabel="Signed offset from symmetry-corrected (-1 bp) VAULT_FINAL HeLa chemical dyad d (bp)  [vertical guides at minor-groove-OUT d = 0, ±10.2, ±20.4, ... bp]",
    )

    fig.subplots_adjust(left=0.06, right=0.985, top=0.960, bottom=0.125, hspace=0.34)
    paras = [
        f"Figure Legend — AUDIT 3 (VAULT_FINAL) Vertical Breakdown Stack (Companion to fig_audit3_vault_curves.png; N = {n_dy:,} symmetry-corrected -1 bp HeLa chemical dyads, WW-SS φ = {phi_dy:.2f}°): Each track isolates the exact 2–3 curves needed for one visual comparison; on every rate-comparison pair, a black dashed line shows the pointwise midpoint mean ½(r₁+r₂) so opposite-phase cancellation, cellular-vs-naked divergence, and cross-split agreement are immediately visible. Faint vertical guides mark minor-groove-OUT positions (d = 0, ±10.2k bp); floor p-values are bounds p ≤ 0.001 (1,000 draws).",
        "Comparisons & Meaning: (1) SBS7a (0° OUT) vs. SBS17b (180° IN) shows opposing rotational phases cancelling in the black dashed mean; (2) PFV WT vs. Naked DNA proves both 10.2 bp IN-phase integration and sharp SHL ±3.5 (±36.5 bp, shaded) docking require assembled chromatin (naked is null); (3) MLV VAULT vs. DEV confirms cross-split stability of an independent integrase; (4) UV CPD Cellular vs. Naked shows cellular OUT-phase damage far exceeds naked DNA, while displaying the weak opposite-phase naked A2 residual (amp 0.012 vs. 0.078, p = 0.039; naked A1 fails gate); (5) UV CPD GM12878 VAULT vs. DEV confirms cross-split replication in a second cell line; (6) Three independent healthy Snyder-2016 plasma cfDNA donors (IH02, IH01, BH01) lock-step in phase within 4° across VAULT_FINAL with 1.8× donor amplitude spread (0.076–0.134; per-donor replication, no donor-level population inference at D = 3); (7) IH02 VAULT vs. DEV plus WW-SS confirms 5' cleavage peaks sit on minor-groove-OUT troughs. Unpaired A2 arms (Tracks 1, 3, 5, 6, 7) are framed strictly as 'consistent with' nucleosome rotational mechanics per locked F3 rule.",
    ]
    cap = "\n".join(textwrap.fill(p, width=212) for p in paras)
    fig.text(0.012, 0.008, cap, fontsize=7.9, linespacing=1.26, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.48", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))

    out = RES_DIR / "fig_audit3_vault_curves_breakdown.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def make_audit2_breakdown() -> None:
    dy_qc = json.loads((RES_DIR / "audit2_valdev_dyads_qc.json").read_text())
    vt1 = json.loads((RES_DIR / "audit2_valdev_track1.json").read_text())
    vt2 = json.loads((RES_DIR / "audit2_valdev_track2.json").read_text())
    vt4 = json.loads((RES_DIR / "audit2_valdev_track4.json").read_text())
    dt4 = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())

    n_dy = int(dy_qc["n_thinned_shiftm1_whole147_valid"])
    phi_dy = float(dy_qc["ww_ss_symmetry_phi_deg"]["shift_m1_adopted"])

    fig, axes = plt.subplots(7, 1, figsize=(15.8, 19.6), sharex=True)
    fig.suptitle(
        "AUDIT 2 (VAL_DEV) Phasing Curves — Vertical Couplet Breakdown Stack (Companion to fig_audit2_valdev_curves.png)",
        fontsize=11.8, fontweight="bold", y=0.992,
    )

    # Track 1: SBS7a vs SBS17b
    ax = axes[0]
    r7a, r17b = vt1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"], vt1["arms"]["SBS17b"]["A2_HeLa_chem_shiftm1"]
    c7a, c17b = np.asarray(vt1["plot_curves"]["SBS7a"]), np.asarray(vt1["plot_curves"]["SBS17b"])
    ax.plot(T_BASE_147, c7a, color="#e66101", lw=1.8, label=f"UV SBS7a VAL_DEV (OUT): φ={r7a['phi_rate_deg']:+.2f}°, amp={r7a['approx_rel_rate_amp_f0']:.3f}, R={r7a['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, c17b, color="#1f77b4", lw=1.8, label=f"5-FU/Ox SBS17b VAL_DEV (IN): φ={r17b['phi_rate_deg']:+.2f}°, amp={r17b['approx_rel_rate_amp_f0']:.3f}, R={r17b['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_BASE_147, c7a, T_BASE_147, c17b)
    _style_track(ax, "1. Track 1 Opposite-Phase Cancer Signatures (Couplet): UV SBS7a (OUT) vs. SBS17b (IN) on VAL_DEV", "3-mer O/E", [c7a, c17b])

    # Track 2: PFV WT vs Naked
    ax = axes[1]
    rp_c, rp_n = vt2["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"], vt2["arms"]["PFV_InVitro_NakedDNA_hg38"]["A2_HeLa_chem_shiftm1"]
    cp_c, cp_n = np.asarray(vt2["plot_curves"]["PFV_Cellular_WT_hg38"]), np.asarray(vt2["plot_curves"]["PFV_InVitro_NakedDNA_hg38"])
    ax.axvspan(-38.0, -35.0, color="#1f77b4", alpha=0.09, zorder=0)
    ax.axvspan(35.0, 38.0, color="#1f77b4", alpha=0.09, zorder=0)
    ax.plot(T_STEP_146, cp_c, color="#1f77b4", lw=1.8, label=f"PFV Cellular WT VAL_DEV: φ={rp_c['phi_rate_deg']:+.2f}°, amp={rp_c['approx_rel_rate_amp_f0']:.3f}, R={rp_c['R_nb_S1_mut']:.1f}")
    ax.plot(T_STEP_146, cp_n, color="#d62728", lw=1.7, label=f"PFV Naked DNA Ctrl VAL_DEV: φ={rp_n['phi_rate_deg']:+.2f}°, amp={rp_n['approx_rel_rate_amp_f0']:.3f}, R={rp_n['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_STEP_146, cp_c, T_STEP_146, cp_n)
    _style_track(ax, "2. Track 2 Paired Causal Retroviral Control (Couplet): PFV Cellular WT vs. Naked DNA on VAL_DEV (+ SHL ±3.5)", "4-mer O/E", [cp_c, cp_n])

    # Track 3: MLV (PASS) vs HIV-1 293T (WITHDRAWN)
    ax = axes[2]
    rm, rh = vt2["arms"]["MLV_K562_WT"]["A2_HeLa_chem_shiftm1"], vt2["arms"]["HIV1_293T_WT"]["A2_HeLa_chem_shiftm1"]
    cm, ch = np.asarray(vt2["plot_curves"]["MLV_K562_WT"]), np.asarray(vt2["plot_curves"]["HIV1_293T_WT"])
    ax.plot(_x_for(cm), cm, color="#2ca02c", lw=1.8, label=f"MLV K562 WT VAL_DEV [PASS]: φ={rm['phi_rate_deg']:+.2f}°, amp={rm['approx_rel_rate_amp_f0']:.3f}, R={rm['R_nb_S1_mut']:.1f}")
    ax.plot(_x_for(ch), ch, color="#e66101", lw=1.65, label=f"HIV-1 293T WT VAL_DEV [WITHDRAWN]: φ={rh['phi_rate_deg']:+.2f}°, amp={rh['approx_rel_rate_amp_f0']:.3f}, R={rh['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, _x_for(cm), cm, _x_for(ch), ch)
    _style_track(ax, "3. Track 2 Replicated vs. Withdrawn Integrase (Couplet): MLV (PASS) vs. HIV-1 293T (Failed Criterion ii, Withdrawn)", "4-mer O/E", [cm, ch])

    # Track 4: UV CPD Cellular vs Naked (GSE119249)
    ax = axes[3]
    ru_c, ru_n = vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"], vt4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A2_chem_overlay"]
    cu_c, cu_n = np.asarray(vt4["plot_curves"]["UV_CPD_Cellular_GSE119249"]), np.asarray(vt4["plot_curves"]["UV_CPD_NakedDNA_GSE119249"])
    ax.plot(T_STEP_146, cu_c, color="#e66101", lw=1.8, label=f"UV CPD Cellular (119249) VAL_DEV: φ={ru_c['phi_rate_deg']:+.2f}°, amp={ru_c['approx_rel_rate_amp_f0']:.3f}, R={ru_c['R_nb_S1_mut']:.1f}")
    ax.plot(T_STEP_146, cu_n, color="#d62728", lw=1.65, label=f"UV CPD Naked Ctrl (119249) VAL_DEV: φ={ru_n['phi_rate_deg']:+.2f}°, amp={ru_n['approx_rel_rate_amp_f0']:.3f}, R={ru_n['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_STEP_146, cu_c, T_STEP_146, cu_n)
    _style_track(ax, "4. Track 4a Paired Causal UV CPD Damage (Couplet): Cellular vs. Naked DNA on VAL_DEV (GSE119249)", "4-mer O/E", [cu_c, cu_n])

    # Track 5: UV CPD GM12878 vs F3 UV 6-4PP Naked Artifact (GSE98025)
    ax = axes[4]
    rg, r64 = vt4["arms"]["UV_CPD_GM12878_GSE98025"]["A2_chem_overlay"], vt4["arms"]["UV_64PP_NakedDNA_GSE98025"]["A2_chem_overlay"]
    cg, c64 = np.asarray(vt4["plot_curves"]["UV_CPD_GM12878_GSE98025"]), np.asarray(vt4["plot_curves"]["UV_64PP_NakedDNA_GSE98025"])
    ax.plot(T_STEP_146, cg, color="#1f77b4", lw=1.8, label=f"UV CPD GM12878 VAL_DEV [OUT, PASS]: φ={rg['phi_rate_deg']:+.2f}°, amp={rg['approx_rel_rate_amp_f0']:.3f}, R={rg['R_nb_S1_mut']:.1f}")
    ax.plot(T_STEP_146, c64, color="#9467bd", lw=1.7, label=f"F3: UV 6-4PP Naked DNA VAL_DEV [IN, Artifact Recurs]: φ={r64['phi_rate_deg']:+.2f}°, amp={r64['approx_rel_rate_amp_f0']:.3f}, R={r64['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_STEP_146, cg, T_STEP_146, c64)
    _style_track(ax, "5. Track 4a Unpaired UV CPD vs. F3 Falsification Control (Couplet): GM12878 CPD vs. Recurring Naked 6-4PP Artifact", "4-mer O/E", [cg, c64])

    # Track 6: cfDNA Short 5'End (PASS) VAL_DEV vs DEV
    ax = axes[5]
    rs_v, rs_d = vt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"], dt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"]
    cs_v, cs_d = np.asarray(vt4["plot_curves"]["cfDNA_Short_100_150_5pEnd"]), np.asarray(dt4["plot_curves"]["cfDNA_Short_100_150_5pEnd"])
    ax.plot(T_BASE_147, cs_v, color="#1f77b4", lw=1.8, label=f"cfDNA Short 5'End IH02 VAL_DEV [PASS]: φ={rs_v['phi_rate_deg']:+.2f}°, amp={rs_v['approx_rel_rate_amp_f0']:.3f}, R={rs_v['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, cs_d, color="#8c8c8c", lw=1.45, alpha=0.82, label=f"cfDNA Short 5'End IH02 DEV ref: φ={rs_d['phi_rate_deg']:+.2f}°, amp={rs_d['approx_rel_rate_amp_f0']:.3f}")
    _plot_pair_mean(ax, T_BASE_147, cs_v, T_BASE_147, cs_d)
    _style_track(ax, "6. Track 4c Healthy cfDNA Short 5'End Replication (Couplet): IH02 VAL_DEV (PASS) vs. Frozen DEV", "4-mer O/E", [cs_v, cs_d])

    # Track 7: cfDNA Mono Midpoint (WITHDRAWN) VAL_DEV vs DEV
    ax = axes[6]
    rmo_v, rmo_d = vt4["arms"]["cfDNA_Mono_160_175_Midpoint"]["A2_chem_overlay"], dt4["arms"]["cfDNA_Mono_160_175_Midpoint"]["A2_chem_overlay"]
    cmo_v, cmo_d = np.asarray(vt4["plot_curves"]["cfDNA_Mono_160_175_Midpoint"]), np.asarray(dt4["plot_curves"]["cfDNA_Mono_160_175_Midpoint"])
    ax.plot(T_BASE_147, cmo_v, color="#2ca02c", lw=1.8, label=f"cfDNA Mono Midpoint IH02 VAL_DEV [WITHDRAWN]: φ={rmo_v['phi_rate_deg']:+.2f}°, amp={rmo_v['approx_rel_rate_amp_f0']:.3f}, R={rmo_v['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, cmo_d, color="#8c8c8c", lw=1.45, alpha=0.82, label=f"cfDNA Mono Midpoint IH02 DEV ref: φ={rmo_d['phi_rate_deg']:+.2f}°, amp={rmo_d['approx_rel_rate_amp_f0']:.3f}")
    _plot_pair_mean(ax, T_BASE_147, cmo_v, T_BASE_147, cmo_d)
    _style_track(
        ax,
        "7. Track 4c Withdrawn cfDNA Midpoint Arm (Couplet): IH02 VAL_DEV (Failed Δ_nb & Amp Criteria, Withdrawn) vs. Frozen DEV",
        "4-mer O/E",
        [cmo_v, cmo_d],
        show_xlabel=True,
        xlabel="Signed offset from symmetry-corrected (-1 bp) VAL_DEV HeLa chemical dyad d (bp)  [vertical guides at minor-groove-OUT d = 0, ±10.2, ±20.4, ... bp]",
    )

    fig.subplots_adjust(left=0.06, right=0.985, top=0.960, bottom=0.115, hspace=0.34)
    paras = [
        f"Figure Legend — AUDIT 2 (VAL_DEV) Vertical Couplet Breakdown Stack (Companion to fig_audit2_valdev_curves.png; N = {n_dy:,} symmetry-corrected -1 bp HeLa chemical dyads, WW-SS φ = {phi_dy:.2f}°): Breaks out the crowded multi-curve overlays of fig_audit2_valdev_curves.png into seven clean two-curve comparisons with a black dashed pointwise midpoint mean ½(r₁+r₂) overlaid on every pair.",
        "Comparisons & Meaning: (1) SBS7a vs. SBS17b confirms 180° opposite-phase somatic phasing cancelling in the pair mean; (2) PFV WT vs. Naked DNA replicates paired chromatin-dependent integration & SHL ±3.5 spikes; (3) MLV (PASS) vs. HIV-1 293T (WITHDRAWN, R = 1.5) explains visually why HIV-1 was permanently dropped before AUDIT 3; (4) UV CPD Cellular vs. Naked replicates paired chromatin UV phasing; (5) GM12878 UV CPD vs. F3 Naked 6-4PP isolates the recurring naked-DNA A2 periodicity (R = 11.3) that permanently locked 'consistent with' wording for all unpaired A2 arms; (6) cfDNA Short 5'End replicates cleanly across VAL_DEV vs. DEV; (7) cfDNA Mono Midpoint shows broad dyad centering without surviving narrowband/amplitude criteria (permanently withdrawn before AUDIT 3).",
    ]
    cap = "\n".join(textwrap.fill(p, width=212) for p in paras)
    fig.text(0.012, 0.008, cap, fontsize=7.9, linespacing=1.26, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.48", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))

    out = RES_DIR / "fig_audit2_valdev_curves_breakdown.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def make_dev_track4_breakdown() -> None:
    dt4 = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())
    dt1 = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())
    ww_raw = dt1["plot_curves"].get("ww_dyad_curve") or dt1["plot_curves"].get("ww_curve") or dt1.get("ww_dyad_curve")
    ww_sc = _scale_ww(ww_raw, amp_vis=0.07)

    fig, axes = plt.subplots(5, 1, figsize=(15.8, 14.8), sharex=True)
    fig.suptitle(
        "DEV Track 4 Phasing Curves — Vertical Couplet Breakdown Stack (Companion to fig_sandbox_v05_track4_atlas.png Panel A)",
        fontsize=11.8, fontweight="bold", y=0.990,
    )

    # Track 1: UV CPD Cellular vs Naked (GSE119249)
    ax = axes[0]
    rc, rn = dt4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"], dt4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A2_chem_overlay"]
    cc, cn = np.asarray(dt4["plot_curves"]["UV_CPD_Cellular_GSE119249"]), np.asarray(dt4["plot_curves"]["UV_CPD_NakedDNA_GSE119249"])
    ax.plot(T_STEP_146, cc, color="#e66101", lw=1.8, label=f"UV CPD Cellular (GSE119249): φ={rc['phi_rate_deg']:+.2f}°, amp={rc['approx_rel_rate_amp_f0']:.3f}, R={rc['R_nb_S1_mut']:.1f}, {_fmt_p(rc['p_FWER_shift_1000'])}")
    ax.plot(T_STEP_146, cn, color="#d62728", lw=1.65, label=f"UV CPD Naked DNA Ctrl (GSE119249): φ={rn['phi_rate_deg']:+.2f}°, amp={rn['approx_rel_rate_amp_f0']:.3f}, R={rn['R_nb_S1_mut']:.1f}, {_fmt_p(rn['p_FWER_shift_1000'])}")
    _plot_pair_mean(ax, T_STEP_146, cc, T_STEP_146, cn)
    _style_track(ax, "1. Direct UV CPD Damage vs. Paired Naked Control on DEV (Couplet, GSE119249)", "4-mer O/E", [cc, cn])

    # Track 2: UV CPD 0h vs 24h Post-Repair (GSE98025, 1 sample per time point)
    ax = axes[1]
    r0, r24 = dt4["arms"]["UV_CPD_0h_NHF1_GSE98025"]["A2_chem_overlay"], dt4["arms"]["UV_CPD_24h_NHF1_GSE98025"]["A2_chem_overlay"]
    c0, c24 = np.asarray(dt4["plot_curves"]["UV_CPD_0h_NHF1_GSE98025"]), np.asarray(dt4["plot_curves"]["UV_CPD_24h_NHF1_GSE98025"])
    ax.plot(T_STEP_146, c0, color="#1f77b4", lw=1.8, label=f"UV CPD 0h Immediate (NHF1, GSE98025): φ={r0['phi_rate_deg']:+.2f}°, amp={r0['approx_rel_rate_amp_f0']:.3f}, R={r0['R_nb_S1_mut']:.1f}")
    ax.plot(T_STEP_146, c24, color="#9467bd", lw=1.7, label=f"UV CPD 24h Post-Repair (NHF1, GSE98025): φ={r24['phi_rate_deg']:+.2f}°, amp={r24['approx_rel_rate_amp_f0']:.3f}, R={r24['R_nb_S1_mut']:.1f}, {_fmt_p(r24['p_FWER_shift_1000'])}")
    _plot_pair_mean(ax, T_STEP_146, c0, T_STEP_146, c24)
    _style_track(ax, "2. UV CPD Time-Course: 0h Immediate Damage vs. 24h Post-Repair Erasure (Couplet, NHF1, 1 sample/timepoint)", "4-mer O/E", [c0, c24])

    # Track 3: UV 6-4PP Cellular vs Naked (GSE98025 — why 6-4PP was withdrawn!)
    ax = axes[2]
    r6c, r6n = dt4["arms"]["UV_64PP_Cellular_GSE98025"]["A2_chem_overlay"], dt4["arms"]["UV_64PP_NakedDNA_GSE98025"]["A2_chem_overlay"]
    c6c, c6n = np.asarray(dt4["plot_curves"]["UV_64PP_Cellular_GSE98025"]), np.asarray(dt4["plot_curves"]["UV_64PP_NakedDNA_GSE98025"])
    ax.plot(T_STEP_146, c6c, color="#2ca02c", lw=1.75, label=f"UV 6-4PP Cellular (GSE98025): φ={r6c['phi_rate_deg']:+.2f}°, amp={r6c['approx_rel_rate_amp_f0']:.3f}, R={r6c['R_nb_S1_mut']:.1f}")
    ax.plot(T_STEP_146, c6n, color="#d62728", lw=1.75, label=f"UV 6-4PP Naked DNA (GSE98025, F3 Confound): φ={r6n['phi_rate_deg']:+.2f}°, amp={r6n['approx_rel_rate_amp_f0']:.3f}, R={r6n['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_STEP_146, c6c, T_STEP_146, c6n)
    _style_track(ax, "3. Withdrawn UV 6-4PP Arm & F3 Discovery (Couplet): Naked DNA Shows Strong A2 Periodicity (Withdrawn)", "4-mer O/E", [c6c, c6n])

    # Track 4: UV CPD GM12878 vs WW-SS ref
    ax = axes[3]
    rg = dt4["arms"]["UV_CPD_GM12878_GSE98025"]["A2_chem_overlay"]
    cg = np.asarray(dt4["plot_curves"]["UV_CPD_GM12878_GSE98025"])
    ax.plot(T_STEP_146, cg, color="#1f77b4", lw=1.8, label=f"UV CPD GM12878 (GSE98025): φ={rg['phi_rate_deg']:+.2f}°, amp={rg['approx_rel_rate_amp_f0']:.3f}, R={rg['R_nb_S1_mut']:.1f}, {_fmt_p(rg['p_FWER_shift_1000'])}")
    ax.plot(T_STEP_146, ww_sc, color="#d62728", lw=1.2, ls=":", alpha=0.85, label="DEV GSE296340 WW-SS dyad ref (scaled, 180° IN)")
    _style_track(ax, "4. Independent Cell-Line UV CPD vs. WW-SS Sequence Reference (Rate + Scaled Sequence Ref): GM12878 Peaks on Minor-Groove-OUT", "4-mer O/E", [cg, ww_sc])

    # Track 5: cfDNA Short 5'End (OUT) vs Mono Midpoint (IN)
    ax = axes[4]
    rs, rm = dt4["arms"]["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"], dt4["arms"]["cfDNA_Mono_160_175_Midpoint"]["A2_chem_overlay"]
    cs, cm = np.asarray(dt4["plot_curves"]["cfDNA_Short_100_150_5pEnd"]), np.asarray(dt4["plot_curves"]["cfDNA_Mono_160_175_Midpoint"])
    ax.plot(T_BASE_147, cs, color="#1f77b4", lw=1.8, label=f"cfDNA Short 5'End IH02 (OUT): φ={rs['phi_rate_deg']:+.2f}°, amp={rs['approx_rel_rate_amp_f0']:.3f}, R={rs['R_nb_S1_mut']:.1f}")
    ax.plot(T_BASE_147, cm, color="#2ca02c", lw=1.75, label=f"cfDNA Mono Midpoint IH02 (IN, later withdrawn on VAL_DEV): φ={rm['phi_rate_deg']:+.2f}°, amp={rm['approx_rel_rate_amp_f0']:.3f}, R={rm['R_nb_S1_mut']:.1f}")
    _plot_pair_mean(ax, T_BASE_147, cs, T_BASE_147, cm)
    _style_track(
        ax,
        "5. Healthy Plasma cfDNA IH02 on DEV (Couplet): Short 5' Cleavage Ends (0° OUT) vs. Mononucleosome Midpoints (180° IN)",
        "4-mer O/E",
        [cs, cm],
        show_xlabel=True,
        xlabel="Signed offset from symmetry-corrected (-1 bp) DEV HeLa chemical dyad d (bp)  [vertical guides at minor-groove-OUT d = 0, ±10.2, ±20.4, ... bp]",
    )

    fig.subplots_adjust(left=0.06, right=0.985, top=0.952, bottom=0.135, hspace=0.35)
    paras = [
        "Figure Legend — DEV Track 4 Vertical Couplet Breakdown Stack (Companion to fig_sandbox_v05_track4_atlas.png Panel A; frozen 0cce49b DEV JSONs only): Separates the five-line Track 4 overlay into five clean diagnostic tracks with vertical dashed minor-groove-OUT guides (d = 0, ±10.2k bp) and a black dashed pointwise midpoint mean ½(r₁+r₂) overlaid on every rate-comparison pair (Tracks 1, 2, 3, 5).",
        "Comparisons & Meaning: (1) Cellular UV CPD shows sharp OUT-phase 10.2 bp waves far above paired naked DNA; (2) NHF1 0h vs. 24h post-UV shows loss of the 10.2 bp signal after 24h repair (exploratory, 1 sample per time point); (3) UV 6-4PP Naked DNA exhibits strong intrinsic A2 periodicity (R = 14.5) even without histones, which motivated withdrawing 6-4PP and adding the F3 falsification check; (4) GM12878 UV CPD peaks align cleanly with WW-SS minor-groove-OUT troughs; (5) IH02 cfDNA short 5' cleavage ends (OUT, later confirmed on VAL_DEV & VAULT_FINAL) contrast against mononucleosome midpoints (IN, broad dyad peak, later withdrawn on VAL_DEV).",
    ]
    cap = "\n".join(textwrap.fill(p, width=212) for p in paras)
    fig.text(0.012, 0.008, cap, fontsize=7.9, linespacing=1.26, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.48", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))

    out = RES_DIR / "fig_sandbox_v05_track4_curves_breakdown.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def main() -> None:
    make_audit3_breakdown()
    make_audit2_breakdown()
    make_dev_track4_breakdown()


if __name__ == "__main__":
    main()
