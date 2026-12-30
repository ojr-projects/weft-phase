#!/usr/bin/env python3
"""AUDIT 3 (`VAULT_FINAL`) Dedicated Stipulation-S1 Figure Renderer (Strictly Separate From Runner — Steer 31).

Reads ONLY from committed `results/audit3_vault_*.json`, `results/audit2_valdev_*.json`,
and frozen `results/sandbox_*.json` files. Contains ZERO statistical computations and
ZERO hard-coded result numbers in any title, label, or caption (Steer 33g).

Writes:
  - results/fig_audit3_vault_replication.png   (DEV vs VAL_DEV vs VAULT_FINAL phase, amp & scoreboard)
  - results/fig_audit3_vault_curves.png        (4-panel r(d) phasing overlays incl. 3-donor cfDNA)
  - results/fig_audit3_vault_germline_a1.png   (Dedicated Stipulation-S1 1000G A1-only spectrum plot)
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
from dsp_core import ALL_FREQS, N_ON
from sandbox_phase_mc import T_BASE_147, T_STEP_146

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"


def _unw(deg: float) -> float:
    return deg + 360.0 if deg < -90.0 else deg


def _plot_broken_spectrum(ax, freqs: np.ndarray, vals: np.ndarray, **kwargs) -> None:
    per = 1.0 / freqs
    segs = [
        (per >= 7.5) & (per <= 9.01),
        (per >= 9.99) & (per <= 10.61),
        (per >= 11.49) & (per <= 13.51),
    ]
    lbl = kwargs.pop("label", None)
    for si, m in enumerate(segs):
        ps, vs = per[m], vals[m]
        ord_i = np.argsort(ps)
        ax.plot(ps[ord_i], vs[ord_i], label=(lbl if si == 0 else None), **kwargs)


def make_replication_figure(summary: dict, dy_qc: dict) -> None:
    fig = plt.figure(figsize=(17.8, 12.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18], hspace=0.35, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    phys = summary["physical_a2_arms"]
    extra = summary["ojr_extension_cfdna_donors"]
    all_a2 = phys + extra

    # Panel A: DEV vs VAULT_FINAL Phase
    ax_a.plot([-90, 270], [-90, 270], color="#444444", lw=1.2, ls="--", label="Exact Agreement (y = x)")
    ax_a.fill_between([-90, 270], [-120, 240], [-60, 300], color="#1f77b4", alpha=0.10, label="±30° Pre-Registered Band")
    for r in phys:
        col = "#2ca02c" if r["PASS_ALL_5"] else "#d62728"
        ax_a.scatter([_unw(r["dev_phi_deg"])], [_unw(r["vault_phi_deg"])], color=col, s=78, edgecolor="k", lw=0.8, zorder=5)
    for r in extra:
        col = "#1f77b4" if r["PASS_ALL_5"] else "#d62728"
        ax_a.scatter([_unw(r["dev_phi_deg"])], [_unw(r["vault_phi_deg"])], color=col, marker="D", s=65, edgecolor="k", lw=0.8, zorder=5)
    ax_a.scatter([], [], color="#2ca02c", s=78, edgecolor="k", label="Carried A2 Arm PASS (all 5)")
    ax_a.scatter([], [], color="#1f77b4", marker="D", s=65, edgecolor="k", label="+2 cfDNA Donor PASS (all 5)")
    ax_a.scatter([], [], color="#d62728", s=78, edgecolor="k", label="FAIL")
    ax_a.set_xlim(-60, 250)
    ax_a.set_ylim(-60, 250)
    ax_a.set_xticks([0, 90, 180])
    ax_a.set_xticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_a.set_yticks([0, 90, 180])
    ax_a.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_a.set_xlabel("Frozen DEV A2 Phase φ̂_DEV (deg)")
    ax_a.set_ylabel("Unsealed VAULT_FINAL A2 Phase φ̂_VAULT (deg)")
    ax_a.set_title("A. DEV vs. VAULT_FINAL Rotational Phase Confirmation", fontsize=9.5)
    ax_a.legend(fontsize=7.4, loc="upper left", framealpha=0.92)

    # Panel B: DEV vs VAULT_FINAL Amplitude
    max_amp = max(max(r["dev_amp_f0"], r["vault_amp_f0"]) for r in all_a2)
    amp_lim = max(0.43, round(max_amp + 0.05, 2))
    xs_line = np.linspace(0.0, amp_lim + 0.02, 100)
    ax_b.plot(xs_line, xs_line, color="#444444", lw=1.2, ls="--", label="1:1 Parity (y = x)")
    ax_b.fill_between(xs_line, 0.5 * xs_line, 2.0 * xs_line, color="#ff7f0e", alpha=0.11, label="Criterion (v): 0.5×–2.0× Band")
    # Clean non-overlapping label offsets for Panel B (Steer 42g legibility fix)
    custom_offsets = {
        "UV_CPD_GM12878": (10, -14),
        "UV_CPD Cell": (-54, 16),
        "SBS1": (-38, 28),
        "SBS7c": (14, -14),
        "cfDNA IH02": (18, 2),
        "cfDNA IH01": (16, 16),
        "cfDNA BH01": (16, 26),
        "SBS7a": (12, -12),
        "SBS7d": (10, -14),
        "MLV_K562_WT": (10, -16),
        "PFV WT": (-46, 12),
        "SBS17a": (-52, 12),
        "SBS17b": (-44, -18),
    }
    for idx_r, r in enumerate(all_a2):
        is_ex = r in extra
        col = ("#1f77b4" if is_ex else "#2ca02c") if r["PASS_ALL_5"] else "#d62728"
        mk = "D" if is_ex else "o"
        ax_b.scatter([r["dev_amp_f0"]], [r["vault_amp_f0"]], color=col, marker=mk, s=(65 if is_ex else 75), edgecolor="k", lw=0.8, zorder=5)
        lbl = (
            r["arm"]
            .replace("_Cellular_WT_vs_NakedDNA", " WT")
            .replace("_Cellular_vs_NakedDNA_GSE119249", " Cell")
            .replace("_GSE98025", "")
            .replace("cfDNA_Short_100_150_5pEnd", "cfDNA IH02")
            .replace("cfDNA_IH01_Short_100_150_5pEnd", "cfDNA IH01")
            .replace("cfDNA_BH01_Short_100_150_5pEnd", "cfDNA BH01")
        )
        dx_o, dy_o = custom_offsets.get(lbl, (8 if r["dev_amp_f0"] < 0.30 else -32, 10 if (idx_r % 2 == 0) else -13))
        ax_b.annotate(
            lbl, (r["dev_amp_f0"], r["vault_amp_f0"]), xytext=(dx_o, dy_o), textcoords="offset points",
            fontsize=6.7, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.80),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.8),
        )
    ax_b.set_xlim(0.0, amp_lim)
    ax_b.set_ylim(0.0, amp_lim)
    ax_b.set_xlabel("Frozen DEV Relative Cosine Amplitude amp_f0")
    ax_b.set_ylabel("Unsealed VAULT_FINAL Relative Cosine Amplitude amp_f0")
    ax_b.set_title("B. DEV vs. VAULT_FINAL Amplitude Consistency (0.5×–2.0×)", fontsize=9.5)
    ax_b.legend(fontsize=7.5, loc="upper left", framealpha=0.92)

    # Panel C: Scoreboard across DEV, VAL_DEV, and VAULT_FINAL
    xc = np.arange(len(all_a2))
    w = 0.27
    dev_a = [r["dev_amp_f0"] * 100.0 for r in all_a2]
    val_a = [(r["valdev_amp_f0"] * 100.0 if r.get("valdev_amp_f0") is not None else 0.0) for r in all_a2]
    vlt_a = [r["vault_amp_f0"] * 100.0 for r in all_a2]
    cols_v = [("#1f77b4" if r in extra else "#2ca02c") if r["PASS_ALL_5"] else "#d62728" for r in all_a2]

    ax_c.bar(xc - w, dev_a, width=w, color="#cccccc", edgecolor="#555555", lw=0.7, label="DEV amp_f0 (%)")
    ax_c.bar(xc, val_a, width=w, color="#9ecae1", edgecolor="#3182bd", lw=0.7, label="VAL_DEV amp_f0 (%) [0 where O.J.R. VAULT-only donor]")
    ax_c.bar(xc + w, vlt_a, width=w, color=cols_v, edgecolor="k", lw=0.7, label="VAULT_FINAL amp_f0 (%): Green=Carried PASS, Blue=+2 cfDNA PASS, Red=FAIL")
    ax_c.axvline(len(phys) - 0.5, color="#333333", lw=1.2, ls=":")
    for i, r in enumerate(all_a2):
        top_y = max(dev_a[i], val_a[i], vlt_a[i]) + 0.8
        st = "PASS" if r["PASS_ALL_5"] else "FAIL"
        ax_c.text(i, top_y, f"{st}\nR={r['vault_R_nb']:.1f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=cols_v[i])
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(
        [r["arm"].replace("_vs_NakedDNA", "\nvsNaked").replace("_GSE119249", "").replace("_GSE98025", "").replace("_Short_100_150_5pEnd", "\n5'End").replace("_", "\n") for r in all_a2],
        fontsize=6.5,
    )
    ax_c.set_ylabel("Relative Cosine Amplitude amp_f0 (%)")
    ax_c.set_ylim(0, max(max(dev_a), max(val_a), max(vlt_a)) + 8.5)
    ax_c.set_title(
        f"C. Complete VAULT_FINAL Scoreboard — Tier-1 A2: {summary['tier1_pass_count']} | Tier-2 A2 (SBS7c): {summary['tier2_a2_pass_count']} | SHL ±3.5: {'PASS' if summary['shl35_docking_passed'] else 'FAIL'} | +2 cfDNA Donors: {summary['ojr_extension_cfdna_extra_pass_count']} | Separate 1000G A1-Only: {'PASS' if summary['germline_a1_only_passed'] else 'FAIL'}",
        fontsize=9.1,
    )
    ax_c.legend(fontsize=7.4, loc="upper right", framealpha=0.92)

    n_dy = int(dy_qc["n_thinned_shiftm1_whole147_valid"])
    phi_dy = float(dy_qc["ww_ss_symmetry_phi_deg"]["shift_m1_adopted"])
    bp_v = int(dy_qc["vault_autosome_bp"])
    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.22)
    paras = [
        f"Figure Legend (Plain Language — AUDIT 3 Unsealed VAULT_FINAL Single-Shot Confirmation): Pre-committed runner executed ONCE on the 5 VAULT_FINAL autosomes (chr2, chr8, chr10, chr16, chr20; {bp_v/1e6:.1f} Mb) against newly staged symmetry-corrected (-1 bp, WW-SS φ = {phi_dy:.2f}°) GSE296340 HeLa chemical dyads (N = {n_dy:,}). All values in this figure are read dynamically from committed JSONs.",
        f"Headline Tally: Tier-1 Physical A2 arms = {summary['tier1_pass_count']} PASS; Tier-2 Physical A2 (SBS7c) = {summary['tier2_a2_pass_count']} PASS; SHL ±3.5 PFV docking contrast = {'PASS' if summary['shl35_docking_passed'] else 'FAIL'} (diff = {summary['shl35_docking_arm']['vault_excess_diff']:+.3f}, CI {summary['shl35_docking_arm']['vault_boot95_ci']}); O.J.R.-authorized +2 deep healthy cfDNA donors (IH01, BH01) = {summary['ojr_extension_cfdna_extra_pass_count']} PASS; Separate 1000G chr16+chr20 A1-only sequence-level arm = {'PASS' if summary['germline_a1_only_passed'] else 'FAIL'} (z = {summary['separate_germline_a1_only_arm']['vault_a1_z']:.2f}, R_nb = {summary['separate_germline_a1_only_arm']['vault_a1_R_nb']:.2f}, p = {summary['separate_germline_a1_only_arm']['vault_a1_p_FWER']:.3f}).",
    ]
    cap = "\n".join(textwrap.fill(p, width=224) for p in paras)
    fig.text(0.012, 0.010, cap, fontsize=8.1, linespacing=1.28, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))
    out = RES_DIR / "fig_audit3_vault_replication.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def make_curves_figure(dy_qc: dict, vt1: dict, vt2: dict, vt4: dict) -> None:
    dev_t1_c = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["plot_curves"]["arms"]
    dev_t2_c = json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text())["plot_curves"]
    dev_t4_c = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())["plot_curves"]

    fig, axes = plt.subplots(2, 2, figsize=(16.8, 11.4))
    ww = np.asarray(vt1["ww_dyad_curve"], dtype=np.float64)
    ww_c = ww - ww.mean()
    ww_sc_1 = 1.0 + 0.12 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ww_sc_2 = 1.0 + 0.08 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    phi_dy = float(dy_qc["ww_ss_symmetry_phi_deg"]["shift_m1_adopted"])

    ax = axes[0, 0]
    for arm, col, lbl in [("SBS7a", "#ff7f0e", "UV SBS7a (0° OUT)"), ("SBS17b", "#1f77b4", "5-FU/Ox SBS17b (180° IN)")]:
        r2 = vt1["arms"][arm]["A2_HeLa_chem_shiftm1"]
        ax.plot(T_BASE_147, vt1["plot_curves"][arm], color=col, lw=1.6, label=f"{lbl} VAULT: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        ax.plot(T_BASE_147, dev_t1_c[arm], color=col, lw=0.95, ls="--", alpha=0.55, label=f"{lbl} DEV ref")
    ax.plot(T_STEP_146, ww_sc_1, color="#d62728", lw=0.9, ls=":", alpha=0.8, label=f"VAULT GSE296340 WW-SS (φ={phi_dy:.1f}°)")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAULT_FINAL HeLa chemical dyad d (bp)")
    ax.set_ylabel("3-mer context-normalized rate r(d) = O/E")
    ax.set_title("A. Track 1 Opposite-Phase Confirmation: SBS7a (OUT) vs. SBS17b (IN) — VAULT vs. DEV", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    ax = axes[0, 1]
    for arm, col, lbl in [
        ("PFV_Cellular_WT_hg38", "#1f77b4", "PFV Cellular WT"),
        ("PFV_InVitro_NakedDNA_hg38", "#d62728", "PFV Naked DNA"),
        ("MLV_K562_WT", "#2ca02c", "MLV K562 WT"),
    ]:
        r2 = vt2["arms"][arm]["A2_HeLa_chem_shiftm1"]
        ax.plot(T_STEP_146, vt2["plot_curves"][arm], color=col, lw=1.55, label=f"{lbl} VAULT: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        if arm in dev_t2_c:
            ax.plot(T_STEP_146, dev_t2_c[arm], color=col, lw=0.9, ls="--", alpha=0.45)
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAULT_FINAL HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("B. Track 2 Retroviral Confirmation (Solid=VAULT, Dashed=DEV): PFV WT vs. Naked + SHL ±3.5, MLV", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    ax = axes[1, 0]
    for arm, col, lbl in [
        ("UV_CPD_Cellular_GSE119249", "#ff7f0e", "UV CPD Cellular (119249)"),
        ("UV_CPD_NakedDNA_GSE119249", "#d62728", "UV CPD Naked Ctrl (119249)"),
        ("UV_CPD_GM12878_GSE98025", "#1f77b4", "UV CPD GM12878 (98025)"),
    ]:
        r2 = vt4["arms"][arm]["A2_chem_overlay"]
        ax.plot(T_STEP_146, vt4["plot_curves"][arm], color=col, lw=1.55, label=f"{lbl} VAULT: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        if arm in dev_t4_c:
            ax.plot(T_STEP_146, dev_t4_c[arm], color=col, lw=0.9, ls="--", alpha=0.45)
    ax.plot(T_STEP_146, ww_sc_2, color="#2ca02c", lw=0.9, ls=":", alpha=0.8, label="VAULT WW-SS ref")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAULT_FINAL HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("C. Track 4a Direct UV CPD Damage Confirmation (Solid=VAULT, Dashed=DEV)", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    ax = axes[1, 1]
    for arm, col, lbl in [
        ("cfDNA_Short_100_150_5pEnd", "#1f77b4", "cfDNA IH02 5'End (EE86275)"),
        ("cfDNA_IH01_Short_100_150_5pEnd", "#2ca02c", "cfDNA IH01 5'End (EE86274)"),
        ("cfDNA_BH01_Short_100_150_5pEnd", "#9467bd", "cfDNA BH01 5'End (EE86217)"),
    ]:
        r2 = vt4["arms"][arm]["A2_chem_overlay"]
        ax.plot(T_BASE_147, vt4["plot_curves"][arm], color=col, lw=1.5, label=f"{lbl} VAULT: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
    if "cfDNA_Short_100_150_5pEnd" in dev_t4_c:
        ax.plot(T_BASE_147, dev_t4_c["cfDNA_Short_100_150_5pEnd"], color="#1f77b4", lw=0.95, ls="--", alpha=0.55, label="cfDNA IH02 DEV ref")
    ax.plot(T_STEP_146, ww_sc_2, color="#d62728", lw=0.9, ls=":", alpha=0.8, label="VAULT WW-SS ref")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAULT_FINAL HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("D. Track 4c Multi-Donor Healthy Plasma cfDNA Short 5'End Confirmation (3 Snyder-2016 dsDNA Donors)", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    n_dy = int(dy_qc["n_thinned_shiftm1_whole147_valid"])
    fig.tight_layout(rect=[0.0, 0.14, 1.0, 1.0], h_pad=2.1, w_pad=1.8)
    cap = textwrap.fill(
        f"Stipulation-S1 Phasing Curves Overlay (AUDIT 3 Unsealed VAULT_FINAL vs. Frozen DEV Reference): Solid curves show VAULT_FINAL context-normalized rates r(d) = O(d)/E(d) around VAULT_FINAL GSE296340 (-1 bp) HeLa chemical dyads (N = {n_dy:,}; WW-SS φ = {phi_dy:.2f}°); dashed curves show frozen DEV reference curves. Panel D overlays all 3 independent healthy deep-WGS Snyder-2016 dsDNA plasma donors (IH02, IH01, BH01) on VAULT_FINAL (framed strictly as 'consistent with' nucleosome-guided cleavage per locked F3 rule).",
        width=224,
    )
    fig.text(0.012, 0.012, cap, fontsize=8.1, linespacing=1.28, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))
    out = RES_DIR / "fig_audit3_vault_curves.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def make_germline_a1_figure(summary: dict, vt4: dict) -> None:
    """Dedicated Stipulation-S1 spectrum plot for the separate 1000G A1-only sequence-level arm."""
    g_arm = vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]
    mc = g_arm["A1_mapfree_mouseMC"]["rank12"]
    g_sum = summary["separate_germline_a1_only_arm"]
    freqs = np.asarray(mc["all_freqs_bp_inv"], dtype=np.float64)
    spec = np.asarray(mc["s1_spectrum_all_freqs"], dtype=np.float64)

    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.8))
    ax = axes[0]
    _plot_broken_spectrum(
        ax, freqs, spec, color="#1f77b4", lw=1.9,
        label=f"1000G chr16+chr20 Rare AC=2–5 non-CpG A1 (M=5 rank-12): P*={mc['P_star_bp']:.2f} bp, R_nb={mc['R_nb']:.2f}, p={mc['p_FWER_mb_flip_1000']:.3f}, z={mc['snr_z_f0']:.2f}",
    )
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14, label="ON [10.0, 10.6] bp")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12, label="SB [7.5,9.0]∪[11.5,13.5] bp")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
    ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
    ax.set_ylabel("Map-Free A1 Power |Z_MC(f)|²")
    ax.set_ylim(0.0, float(np.max(spec)) * 1.42)  # Headroom so legend never covers ON-band peak (Steer 42g)
    ax.set_title("A. Separate 1000G Sequence-Level A1 Spectrum (VAULT_FINAL chr16 + chr20)", fontsize=9.4)
    ax.legend(fontsize=7.3, loc="upper right", framealpha=0.94)

    ax2 = axes[1]
    r_a2 = vt4["plot_curves"]["Germline_1000G_Rare_AC2_5_nonCpG"]
    a2_meta = g_sum["vault_a2_HeLa_descriptive"]
    ax2.plot(T_BASE_147, r_a2, color="#7f7f7f", lw=1.3, label=f"HeLa A2 overlay (descriptive): R_nb={a2_meta['R_nb']:.2f}, p={a2_meta['p_FWER']:.3f}, φ={a2_meta['phi_deg']}°")
    ax2.axhline(1.0, color="k", lw=0.6, ls=":")
    ax2.axvline(0.0, color="k", lw=0.6, ls=":")
    ax2.set_xlim(-73, 73)
    ax2.set_xlabel("Offset from VAULT_FINAL HeLa chemical dyad d (bp)")
    ax2.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax2.set_title("B. Descriptive HeLa Chemical Dyad Overlay (A2 Companion — Tissue-Mismatched)", fontsize=9.4)
    ax2.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout(rect=[0.0, 0.16, 1.0, 1.0])
    cap = textwrap.fill(
        f"Stipulation-S1 Spectrum & Companion Plot — Separate 1000G Germline A1-Only Arm (VAULT_FINAL chr16 + chr20, N_A1 = {g_sum['vault_a1_n']:,}, cap 80,000): Panel A shows the map-free mouse-trained Kirchhoff rank-12 (M = 5 bp) narrowband spectrum (broken across un-evaluated gaps) of rare non-CpG variants vs local 3-mer-matched controls (φ_A1 = {g_sum['vault_a1_phi_deg']}°, verdict = {'PASS' if g_sum['PASS_A1_ONLY_RULE'] else 'FAIL'}). Panel B shows the descriptive HeLa chemical dyad A2 overlay (shows sequence-level periodicity only, not physical dyad position in somatic HeLa cells).",
        width=186,
    )
    fig.text(0.012, 0.014, cap, fontsize=8.0, linespacing=1.26, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.45", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))
    out = RES_DIR / "fig_audit3_vault_germline_a1.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out} (sha256={sha256_file(out)})", flush=True)


def main() -> None:
    import sys
    summary = json.loads((RES_DIR / "audit3_vault_summary.json").read_text())
    dy_qc = json.loads((RES_DIR / "audit3_vault_dyads_qc.json").read_text())
    vt1 = json.loads((RES_DIR / "audit3_vault_track1.json").read_text())
    vt2 = json.loads((RES_DIR / "audit3_vault_track2.json").read_text())
    vt4 = json.loads((RES_DIR / "audit3_vault_track4.json").read_text())
    make_replication_figure(summary, dy_qc)
    if "--skip-curves" not in sys.argv:
        make_curves_figure(dy_qc, vt1, vt2, vt4)
    make_germline_a1_figure(summary, vt4)


if __name__ == "__main__":
    main()
