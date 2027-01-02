"""Committed Stipulation-S1 figure & report generator for Wave-2 (+ Wave-3 WP1).
Renders 180-mm 300-dpi composites via ``scripts/figstyle_phase.py`` (0 AST asserts).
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
RESULTS_DIR = REPO_ROOT / "results" / "latent_nucleosome"
REPORT_MD = REPO_ROOT / "docs" / "latent_nucleosome_coordinates" / "07_WAVE2_RESULTS_REPORT.md"
STAGING_JSON, ARM_A_JSON = RESULTS_DIR / "wave2_staging_receipt.json", RESULTS_DIR / "wave2_arm_a_synonymous_decomposition.json"
ARM_B_JSON, ARM_C_JSON = RESULTS_DIR / "wave2_arm_b_mitotic_override.json", RESULTS_DIR / "wave2_arm_c_splice_locking_gate.json"
W2_TIGHT_JSON = RESULTS_DIR / "masked_local" / "w2_tightening_v2.json"
MM = fs.MM
C_BLUE, C_VERM, C_TEAL, C_GOLD, C_PINK, C_SKY, C_INK, C_GRAY = fs.IN, fs.OUT, fs.GREEN, fs.AMBER, "#CC79A7", "#56B4E9", fs.INK, fs.NAKED
_SUP_MAP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def _sg(x: float, nd: int = 2) -> str: return f"{float(x):+.{nd}f}".replace("-", "−")
def _nm(x: float, nd: int = 2) -> str: return f"{float(x):.{nd}f}".replace("-", "−")
def _m3(x: float, nd: int = 2, signed: bool = True) -> str: return (_sg(1e3 * float(x), nd) if signed else _nm(1e3 * float(x), nd)) + " × 10⁻³"
def _pv(p: float) -> str:
    p = float(p)
    if p >= 0.001: return f"{p:.3f}"
    if p <= 0.0: return "< 10⁻³⁰⁰"
    exp = int(math.floor(math.log10(p))); return f"{p / (10.0 ** exp):.1f} × 10{str(exp).translate(_SUP_MAP)}"
def _pad_ylim(ax: Any, vals: list[float], top_pad: float = 0.30, bot_pad: float = 0.14) -> None:
    fin = [float(v) for v in vals if math.isfinite(float(v))]
    if fin: lo, hi = min(fin), max(fin); span = max(hi - lo, 1e-6); ax.set_ylim(lo - bot_pad * span, hi + top_pad * span)
def _new_panel(fig: Any, h_in: float, lx: float, ly: float, let: str, sub: str, ax_x: float, ax_y: float, w: float, h: float) -> Any:
    fs.mm_letter(fig, h_in, lx, ly, let, sub); ax = fs.mm_axes(fig, h_in, ax_x, ax_y, w, h); ax.grid(True, color=fs.GRID, lw=0.45, ls="--", zorder=0); ax.set_axisbelow(True); return ax
def _new_canvas(p_mm: float, title: str, body: list[str]) -> tuple[Any, float]:
    h_in = p_mm * MM + fs.legend_height(title, body) + 2.5 * MM; return fs.plt.figure(figsize=(fs.FIG_W, h_in), dpi=300), h_in
def _save_png(fig: Any, h_in: float, p_mm: float, title: str, body: list[str], out_png: Path) -> None:
    fs.legend_block(fig, title, body, top_in=h_in - p_mm * MM); check_path_allowed(out_png); out_png.parent.mkdir(parents=True, exist_ok=True); fig.canvas.draw()
    r, (w_px, h_px) = fig.canvas.get_renderer(), fig.canvas.get_width_height()
    clipped = [t.get_text() for t in fig.findobj(fs.plt.Text) if t.get_visible() and t.get_text().strip() and (lambda b: b.x0 < -1.0 or b.y0 < -1.0 or b.x1 > w_px + 1.0 or b.y1 > h_px + 1.0)(t.get_window_extent(r))]
    if clipped: fs.plt.close(fig); raise RuntimeError(f"Text clipped by canvas in {out_png.name}: {clipped[:6]}")
    fig.savefig(out_png, dpi=300, metadata={"Software": None}); fs.plt.close(fig)


# ---------------- Composite 1: Arm W2-A Synonymous vs Protein Decomposition ----------------

def _arm_a_legend(ad: dict[str, Any]) -> tuple[str, list[str]]:
    yd, hd = ad["yeast_saccer3_gse97290"], ad["human_hg38_gse296340"]
    ys_aa, ys_s3 = yd["C_AA"]["strict_within_cds"], yd["C_S3"]["strict_within_cds"]
    hs_aa, hs_s3 = hd["C_AA"]["interphase_strict_within_cds"], hd["C_S3"]["interphase_strict_within_cds"]
    yb_br, hb_br = yd["C_broken_nuc"]["strict_within_cds"], hd["C_broken_nuc"]["strict_within_cds"]
    ys_c1, hs_c1 = ys_s3["couplings_1df_sandwich"], hs_s3["couplings_1df_sandwich"]
    ys_nl, hs_nl = ys_s3["pseudo_observed_syn_null"]["couplings_1df_sandwich"], hs_s3["pseudo_observed_syn_null"]["couplings_1df_sandwich"]
    ys_dll, hs_dll = ys_s3["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], hs_s3["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"]
    ys_al, hs_al = ys_s3["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], hs_s3["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"]
    h_hi, h_si = hd["C_S3"]["interphase_high_tpm"]["couplings_1df_sandwich"], hd["C_S3"]["interphase_silent"]["couplings_1df_sandwich"]
    title = ("Stipulation-S1 | Co-located counterfactual decomposition separates protein-constrained and "
             "synonymous rotational phasing against physical chemical dyads.")
    body = [
        f"Exact additive field decomposition z_obs(d) = z_prot(d) + Z_syn(d) (max linearity error "
        f"< 10⁻¹²; zero intronic leakage into Z_syn) evaluated on sacCer3 H3Q85C (GSE97290) and hg38 "
        f"HeLa H4S47C (GSE296340, −1 bp) development chromosomes under 5-fold 100-kb buffered cross-validation "
        f"(K = {int(ad['n_draws'])} thinned reversible swaps under C_AA and MCMC-S3 C_S3; exposed calibration).",
        f"a) Yeast sacCer3 strict within-CDS ({int(ys_s3['n_tiles']):,} tiles) and genic CDS tiles: under "
        f"MCMC-S3 C_S3, β_prot = {_nm(ys_c1['beta_prot'], 2)} ± {_nm(ys_c1['se_prot'], 2)} and β_syn = "
        f"{_nm(ys_c1['beta_syn'], 2)} ± {_nm(ys_c1['se_syn'], 2)} (ratio β_syn / β_prot = "
        f"{_nm(ys_c1['ratio_beta_syn_over_prot'], 2)}; C_AA ratio "
        f"{_nm(ys_aa['couplings_1df_sandwich']['ratio_beta_syn_over_prot'], 2)}), while pseudo-observed "
        f"synonymous draws sit at β_syn = {_sg(ys_nl['beta_syn'], 2)} and the broken frame-ignoring "
        f"nucleotide shuffle distorts the ratio to {_nm(yb_br['couplings_1df_sandwich']['ratio_beta_syn_over_prot'], 2)}.",
        f"b) Human hg38 HeLa H4S47C coding exons and strict within-CDS ({int(hs_s3['n_tiles']):,} tiles): "
        f"under C_S3 strict CDS, β_prot = {_nm(hs_c1['beta_prot'], 2)} ± {_nm(hs_c1['se_prot'], 2)} and "
        f"β_syn = {_nm(hs_c1['beta_syn'], 2)} ± {_nm(hs_c1['se_syn'], 2)} (ratio "
        f"{_nm(hs_c1['ratio_beta_syn_over_prot'], 2)}; C_AA ratio "
        f"{_nm(hs_aa['couplings_1df_sandwich']['ratio_beta_syn_over_prot'], 2)}), versus pseudo-null "
        f"β_syn = {_sg(hs_nl['beta_syn'], 2)}.",
        f"c) Out-of-block incremental ΔLL of R_prot + Z_syn (1-df, φ₀ = π) over R_prot alone: strict CDS "
        f"C_S3 adds {_m3(ys_dll['per_dyad_delta_ll_nats'])} nats/dyad in yeast (z = {_sg(ys_dll['per_dyad_z'], 1)}) "
        f"and {_m3(hs_dll['per_dyad_delta_ll_nats'])} in human (z = {_sg(hs_dll['per_dyad_z'], 1)}), whereas "
        f"pseudo-null draws stay near zero and the broken nucleotide-shuffle oracle jumps to "
        f"{_m3(yb_br['oof_delta_ll']['R_prot_syn_1df_over_R_prot']['per_dyad_delta_ll_nats'])} (yeast) and "
        f"{_m3(hb_br['oof_delta_ll']['R_prot_syn_1df_over_R_prot']['per_dyad_delta_ll_nats'])} (human).",
        f"d) Direct dyad-weighted in-register synonymous excess (dyad − Model B): yeast strict CDS C_S3 "
        f"measures {_m3(ys_al['mean_in_register_r_syn'])} (z = {_sg(ys_al['z_in_register_1df'], 1)}) and "
        f"human strict CDS C_S3 measures {_m3(hs_al['mean_in_register_r_syn'])} (z = {_sg(hs_al['z_in_register_1df'], 1)}), "
        f"contrasted against calibrated pseudo-null draws.",
        f"e) Human C_S3 coupling across GSE296336 HeLa interphase expression tiers (Silent β_syn = "
        f"{_nm(h_si['beta_syn'], 2)} to High TPM β_syn = {_nm(h_hi['beta_syn'], 2)}) alongside mitotic "
        f"strict within-CDS H4S47C dyads.",
        f"f) Two-degree-of-freedom synonymous coupling vector (β_syn,c, β_syn,s) with ±1.96 block-sandwich SE: "
        f"both yeast (β_syn,c = {_nm(ys_s3['couplings_2df_sandwich']['beta_syn_c'], 2)}) and human "
        f"(β_syn,c = {_nm(hs_s3['couplings_2df_sandwich']['beta_syn_c'], 2)}) synonymous components align "
        f"along the canonical φ₀ = π axis (|Δφ| ≤ {_nm(max(abs(ys_s3['couplings_2df_sandwich']['phase_offset_from_pi_rad']), abs(hs_s3['couplings_2df_sandwich']['phase_offset_from_pi_rad'])), 2)} rad), "
        "while pseudo-null vectors cluster at the origin.",
    ]
    return title, body


def plot_fig1_arm_a(ad: dict[str, Any], out_png: Path) -> None:
    title, body = _arm_a_legend(ad)
    p_mm = 117.0; fig, h_in = _new_canvas(p_mm, title, body)
    yd, hd = ad["yeast_saccer3_gse97290"], ad["human_hg38_gse296340"]

    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "Yeast H3Q85C: β_prot vs β_syn", 13.5, 8.5, 44.5, 39.0)
    y_rows = [("Genic\nC_AA", yd["C_AA"]["genic_cds_tiles"]["couplings_1df_sandwich"]), ("Strict\nC_AA", yd["C_AA"]["strict_within_cds"]["couplings_1df_sandwich"]), ("Strict\nC_S3", yd["C_S3"]["strict_within_cds"]["couplings_1df_sandwich"]), ("Pseudo\nnull", yd["C_S3"]["strict_within_cds"]["pseudo_observed_syn_null"]["couplings_1df_sandwich"]), ("Broken\nshuf", yd["C_broken_nuc"]["strict_within_cds"]["couplings_1df_sandwich"])]
    xs, bw = np.arange(len(y_rows)), 0.36
    bp, ep = [float(r["beta_prot"]) for _, r in y_rows], [1.96 * float(r["se_prot"]) for _, r in y_rows]
    bs, es = [float(r["beta_syn"]) for _, r in y_rows], [1.96 * float(r["se_syn"]) for _, r in y_rows]
    ax.bar(xs - 0.5 * bw, bp, yerr=ep, width=bw, color=C_BLUE, capsize=1.6, edgecolor=C_INK, lw=0.45, label="β_prot", zorder=3)
    ax.bar(xs + 0.5 * bw, bs, yerr=es, width=bw, color=C_TEAL, capsize=1.6, edgecolor=C_INK, lw=0.45, label="β_syn", zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(bp + bs, ep + es)] + [v - e for v, e in zip(bp + bs, ep + es)] + [0.0], top_pad=0.38, bot_pad=0.14)
    ax.set_xticks(xs); ax.set_xticklabels([lbl for lbl, _ in y_rows], fontsize=5.2); ax.set_ylabel("Coupling β (rad⁻¹)"); ax.legend(loc="upper right", fontsize=5.0, handlelength=1.1, borderpad=0.15)
    ax = _new_panel(fig, h_in, 62.0, 5.0, "b", "Human H4S47C: β_prot vs β_syn", 73.0, 8.5, 44.5, 39.0)
    h_rows = [("Exon\nC_S3", hd["C_S3"]["interphase_coding_exon_tiles"]["couplings_1df_sandwich"]), ("Strict\nC_AA", hd["C_AA"]["interphase_strict_within_cds"]["couplings_1df_sandwich"]), ("Strict\nC_S3", hd["C_S3"]["interphase_strict_within_cds"]["couplings_1df_sandwich"]), ("Mitot\nC_S3", hd["C_S3"]["mitotic_strict_within_cds"]["couplings_1df_sandwich"]), ("Pseudo\nnull", hd["C_S3"]["interphase_strict_within_cds"]["pseudo_observed_syn_null"]["couplings_1df_sandwich"])]
    xs = np.arange(len(h_rows))
    bp, ep = [float(r["beta_prot"]) for _, r in h_rows], [1.96 * float(r["se_prot"]) for _, r in h_rows]
    bs, es = [float(r["beta_syn"]) for _, r in h_rows], [1.96 * float(r["se_syn"]) for _, r in h_rows]
    ax.bar(xs - 0.5 * bw, bp, yerr=ep, width=bw, color=C_BLUE, capsize=1.6, edgecolor=C_INK, lw=0.45, label="β_prot", zorder=3)
    ax.bar(xs + 0.5 * bw, bs, yerr=es, width=bw, color=C_VERM, capsize=1.6, edgecolor=C_INK, lw=0.45, label="β_syn", zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(bp + bs, ep + es)] + [v - e for v, e in zip(bp + bs, ep + es)] + [0.0], top_pad=0.38, bot_pad=0.14)
    ax.set_xticks(xs); ax.set_xticklabels([lbl for lbl, _ in h_rows], fontsize=5.2); ax.set_ylabel("Coupling β (rad⁻¹)"); ax.legend(loc="upper right", fontsize=5.0, handlelength=1.1, borderpad=0.15)
    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "OOF ΔLL: Z_syn over R_prot", 133.5, 8.5, 42.0, 39.0)
    c_items = [("Y\nC_AA", yd["C_AA"]["strict_within_cds"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_SKY), ("Y\nC_S3", yd["C_S3"]["strict_within_cds"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_TEAL), ("Y\nnull", yd["C_S3"]["strict_within_cds"]["pseudo_observed_syn_null"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_GRAY), ("H\nC_AA", hd["C_AA"]["interphase_strict_within_cds"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_BLUE), ("H\nC_S3", hd["C_S3"]["interphase_strict_within_cds"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_VERM), ("H\nnull", hd["C_S3"]["interphase_strict_within_cds"]["pseudo_observed_syn_null"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], C_GRAY)]
    xs, vs, es = np.arange(len(c_items)), [1e3 * float(d["per_dyad_delta_ll_nats"]) for _, d, _ in c_items], [1e3 * 1.96 * float(d["per_dyad_block_se"]) for _, d, _ in c_items]
    ax.bar(xs, vs, yerr=es, color=[c for _, _, c in c_items], width=0.58, capsize=1.8, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(vs, es)] + [v - e for v, e in zip(vs, es)] + [0.0], top_pad=0.34, bot_pad=0.14)
    ax.set_xticks(xs); ax.set_xticklabels([l for l, _, _ in c_items], fontsize=5.1); ax.set_ylabel("OOF ΔLL vs R_prot (× 10⁻³)")
    ax = _new_panel(fig, h_in, 2.0, 62.0, "d", "Dyad-aligned r_syn excess", 13.5, 65.5, 44.5, 39.0)
    d_items = [("Y C_AA", yd["C_AA"]["strict_within_cds"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_SKY), ("Y C_S3", yd["C_S3"]["strict_within_cds"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_TEAL), ("Y null", yd["C_S3"]["strict_within_cds"]["pseudo_observed_syn_null"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_GRAY), ("H C_AA", hd["C_AA"]["interphase_strict_within_cds"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_BLUE), ("H C_S3", hd["C_S3"]["interphase_strict_within_cds"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_VERM), ("H null", hd["C_S3"]["interphase_strict_within_cds"]["pseudo_observed_syn_null"]["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"], C_GRAY)]
    xs, vs, es = np.arange(len(d_items)), [1e3 * float(d["mean_in_register_r_syn"]) for _, d, _ in d_items], [1e3 * 1.96 * float(d["se_in_register_r_syn"]) for _, d, _ in d_items]
    ax.bar(xs, vs, yerr=es, color=[c for _, _, c in d_items], width=0.58, capsize=1.8, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(vs, es)] + [v - e for v, e in zip(vs, es)] + [0.0], top_pad=0.34, bot_pad=0.14)
    ax.set_xticks(xs); ax.set_xticklabels([l.replace(" ", "\n") for l, _, _ in d_items], fontsize=5.1); ax.set_ylabel("Excess r_syn (× 10⁻³)")

    ax = _new_panel(fig, h_in, 62.0, 62.0, "e", "Human C_S3 by TPM tier", 73.0, 65.5, 44.5, 39.0)
    t_keys = [("interphase_silent", "Silent"), ("interphase_low_tpm", "Low"), ("interphase_mid_tpm", "Mid"), ("interphase_high_tpm", "High"), ("mitotic_strict_within_cds", "Mitot\nCDS")]
    t_ok = [(lbl, hd["C_S3"][k]["couplings_1df_sandwich"]) for k, lbl in t_keys if k in hd["C_S3"]]
    xt = np.arange(len(t_ok))
    bp = [float(r["beta_prot"]) for _, r in t_ok]; ep = [1.96 * float(r["se_prot"]) for _, r in t_ok]
    bs = [float(r["beta_syn"]) for _, r in t_ok]; es = [1.96 * float(r["se_syn"]) for _, r in t_ok]
    ax.errorbar(xt, bp, yerr=ep, color=C_BLUE, marker="o", lw=1.2, ms=3.5, capsize=2, label="β_prot")
    ax.errorbar(xt, bs, yerr=es, color=C_VERM, marker="s", lw=1.2, ms=3.5, capsize=2, label="β_syn")
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(bp + bs, ep + es)] + [v - e for v, e in zip(bp + bs, ep + es)] + [0.0], top_pad=0.40, bot_pad=0.14)
    ax.set_xticks(xt); ax.set_xticklabels([l for l, _ in t_ok], fontsize=5.3); ax.set_ylabel("Coupling β (rad⁻¹)")
    ax.legend(loc="lower left", fontsize=5.0, handlelength=1.2, borderpad=0.15)

    ax = _new_panel(fig, h_in, 121.5, 62.0, "f", "2-df synonymous vector", 133.5, 65.5, 41.0, 39.0)
    pts = [
        ("Yeast C_S3", yd["C_S3"]["strict_within_cds"]["couplings_2df_sandwich"], C_TEAL, "o"),
        ("Human C_S3", hd["C_S3"]["interphase_strict_within_cds"]["couplings_2df_sandwich"], C_VERM, "s"),
        ("Human C_AA", hd["C_AA"]["interphase_strict_within_cds"]["couplings_2df_sandwich"], C_BLUE, "^"),
        ("Yeast null", yd["C_S3"]["strict_within_cds"]["pseudo_observed_syn_null"]["couplings_2df_sandwich"], C_GRAY, "D"),
        ("Human null", hd["C_S3"]["interphase_strict_within_cds"]["pseudo_observed_syn_null"]["couplings_2df_sandwich"], C_GOLD, "x"),
    ]
    xs_p, ys_p = [0.0], [0.0]
    for lbl, v, col, mk in pts:
        bc, bs = float(v["beta_syn_c"]), float(v["beta_syn_s"]); sc, ss = 1.96 * float(v["se_syn_c"]), 1.96 * float(v["se_syn_s"])
        ax.errorbar([bc], [bs], xerr=sc, yerr=ss, color=col, marker=mk, ms=3.8, lw=0.95, capsize=1.8, label=lbl, zorder=4)
        xs_p.extend([bc - sc, bc + sc]); ys_p.extend([bs - ss, bs + ss])
    ax.axhline(0.0, color=C_INK, ls="--", lw=0.65); ax.axvline(0.0, color=C_INK, ls="--", lw=0.65)
    _pad_ylim(ax, ys_p + [-0.5, 0.5], top_pad=0.38, bot_pad=0.18)
    lo_x, hi_x = min(xs_p + [-0.6]), max(xs_p + [0.6]); sp_x = max(hi_x - lo_x, 0.5)
    x_lo, x_hi = lo_x - 0.12 * sp_x, hi_x + 0.12 * sp_x
    ax.set_xlim(x_lo, x_hi)
    ax.set_xticks([t for t in (-2, 0, 2, 4, 6) if x_lo + 0.1 <= t <= x_hi - 0.1])
    ax.set_xlabel("In-register β_syn,c"); ax.set_ylabel("Quadrature β_syn,s")
    ax.legend(loc="upper left", fontsize=4.7, handlelength=1.0, borderpad=0.12)
    _save_png(fig, h_in, p_mm, title, body, out_png)


# ---------------- Composite 2: Arm W2-B Mitotic Override & Arm W2-C Splice Gate ----------------

def _arms_bc_legend(bd: dict[str, Any], cd: dict[str, Any], v2: dict[str, Any] | None = None) -> tuple[str, list[str]]:
    bt, did = bd["tiers"], bd["difference_in_differences"]
    nc, hi, hex_t = bt["Distal_Noncoding"], bt["High_TPM_Genic"], bt["High_TPM_Coding_Exon"]
    did_hi = did["High_TPM_Genic_minus_Distal_Noncoding"]["per_dyad_zero_shot_DiD"]
    did_ex = did["High_TPM_Coding_Exon_minus_Distal_Noncoding"]["per_dyad_zero_shot_DiD"]
    n_did, br_b = bd["block_shift_null_ge100kb"]["null_DiD_High_minus_Noncoding"], bd["broken_unshifted_0bp_mitotic_oracle"]
    c2 = cd["test_c2_local_decoy_choice_gate"]; d3, d5, d5_br = c2["3ss"]["all_decoys_3_to_25bp"], c2["5ss"]["all_decoys_3_to_25bp"], c2["5ss"]["broken_unmasked_winner_oracle"]
    if v2 is not None and "s25_wave2c1_like_for_like_spectrum" in v2:
        nc_s = v2["s25_wave2c1_like_for_like_spectrum"]["distal_noncoding_shams"]
        t3n, t3m, t5n, t5m = (nc_s[k]["target_10p3_net"] for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"))
        pk3n, p3_sh = nc_s["3ss_NS"]["period_scan_91"]["peak_period_bp"], max(max(nc_s[k]["fixed_vs_scan_quadrature_parity"]["fixed_vs_explicit_target_re_err"], nc_s[k]["fixed_vs_scan_quadrature_parity"]["fixed_vs_explicit_target_im_err"]) for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"))
        e_txt = (f"e) Arm W2-C1 like-for-like sham-subtracted 91-period phasor scan (u ∈ [15, 135] bp, complex sham mean subtracted per exon before modulus; shaded band = 20-shift null median to 95th percentile; fixed-vs-scan Re/Im error ≤ {_pv(max(p3_sh, 1e-16))}): "
                 f"3′ss exhibits weak broad locking (NS |C| = {_nm(t3n['resultant_C'], 3)}, p = {_pv(t3n['p_value'])}, equiv. Gaussian scale σ_eq = {_nm(t3n['equivalent_gaussian_attenuation_scale_bp'], 1)} bp; M |C| = {_nm(t3m['resultant_C'], 3)}, p = {_pv(t3m['p_value'])}) peaking off-band at {_nm(pk3n, 2)} bp, "
                 f"whereas 5′ss clears Disk-TOST equivalence below 0.025 in interphase (NS |C| = {_nm(t5n['resultant_C'], 3)}, p_TOST = {_pv(t5n['disk_tost_0p025']['p_tost'])}; M |C| = {_nm(t5m['resultant_C'], 3)}, p_TOST = {_pv(t5m['disk_tost_0p025']['p_tost'])}).")
    else:
        c1 = cd["test_c1_subturn_boundary_locking"]; c3n, c3m, c5n, c5m = c1["3ss_NS"], c1["3ss_M"], c1["5ss_NS"], c1["5ss_M"]
        e_txt = (f"e) Arm W2-C1 91-period sub-turn phasor scan (u ∈ [15, 135] bp): 3′ss NS |C| = {_nm(c3n['resultant_C'], 3)} (p = {_pv(c3n['p_value'])}, equiv. scale σ_eq = {_nm(c3n['implied_total_jitter_sigma_bp'], 1)} bp, peak {_nm(c3n['period_scan_91']['peak_period_bp'], 2)} bp); "
                 f"5′ss clears Disk-TOST below 0.025 (NS p_TOST = {_pv(c5n['disk_tost_0p025']['p_tost'])}; M p_TOST = {_pv(c5m['disk_tost_0p025']['p_tost'])}).")
    title = ("Stipulation-S1 | Transcription-dependent mitotic rotational attenuation (Arm W2-B) and "
             "splice-boundary physical locking and local decoy choice gate (Arm W2-C).")
    body = [
        f"Paired hg38 development-chromosome analyses across 11 autosomes (chr21 excluded): Arm W2-B compares "
        f"interphase (NS) versus mitotic (M) HeLa H4S47C dyads on identical 512-bp tiles stratified by GSE296336 "
        f"transcription (frozen yeast β_R = {_nm(bd['frozen_yeast_beta_R'], 2)}); Arm W2-C tests "
        f"{int(cd['cohort_summary']['n_mane_expressed_internal_exons_ge154_gt500bp_tss_tes']):,} expressed "
        f"MANE_Select internal coding exons (L ≥ 154 bp, > 500 bp from TSS/TES; exposed calibration).",
        f"a) Zero-shot Model R_pure (φ₀ = π) OOF ΔLL over Model B across paired tiles: interphase coupling "
        f"remains strong across all tiers (Noncoding {_m3(nc['NS']['zero_shot_R_pure_delta_ll'])}, High TPM "
        f"{_m3(hi['NS']['zero_shot_R_pure_delta_ll'])}, High-TPM exons {_m3(hex_t['NS']['zero_shot_R_pure_delta_ll'])}, an overlapping subset of High TPM), "
        f"while mitosis drops specifically in actively transcribed loci (High TPM {_m3(hi['M']['zero_shot_R_pure_delta_ll'])}; "
        f"High-TPM exons {_m3(hex_t['M']['zero_shot_R_pure_delta_ll'])}).",
        f"b) Paired mitotic shift ΔGain(M − NS) with ±1.96 100-kb block SE: monotonic transcription-dependent "
        f"mitotic attenuation yields DiD(High − Noncoding) = {_m3(did_hi['estimate'])} (z = {_sg(did_hi['z_score'], 2)}, "
        f"p = {_pv(did_hi['p_value_two_sided'])}) and DiD(High exon − Noncoding) = {_m3(did_ex['estimate'])} "
        f"(z = {_sg(did_ex['z_score'], 2)}, p = {_pv(did_ex['p_value_two_sided'])}); the ≥ 100-kb block-shift null "
        f"DiD sits at {_m3(n_did['estimate'])} (p = {_pv(n_did['p_value_two_sided'])}), and the broken 0-bp mitotic "
        f"oracle rotates off-axis by Δφ = {_sg(br_b['r2df_phase_delta_from_pi_rad'], 2)} rad.",
        f"c) Stratum-fitted coupling shift Δβ_R(M − NS) declines monotonically from {_sg(nc['coupling_shift_delta_beta_R_M_minus_NS']['estimate'], 2)} "
        f"in Noncoding to {_sg(hi['coupling_shift_delta_beta_R_M_minus_NS']['estimate'], 2)} in High TPM and "
        f"{_sg(hex_t['coupling_shift_delta_beta_R_M_minus_NS']['estimate'], 2)} in High-TPM exons; cross-state "
        f"single-replicate Jensen–Shannon divergence exceeds within-state replicate baselines by "
        f"+{_nm(hex_t['jensen_shannon_divergence']['djs_excess_cross_minus_within_nats'], 3)} nats "
        f"(z = {_sg(hex_t['jensen_shannon_divergence']['djs_excess_z'], 1)}).",
        "d) Coarse H4S47C translational dyad profiles (−150 to +150 bp; 5-bp rolling mean) across 3′ss and 5′ss "
        "in NS and M show flat exon-versus-intron occupancy (~1.0×, free of MNase AT-digestion bias) outside the "
        "sharp assay-cleavage spikes at junction offsets +1 bp (3′ss) and +6 bp (5′ss).",
        e_txt,
        f"f) Arm W2-C2 local 3–25 bp splice-decoy choice (common ±4-bp union hole; {int(d3['n_choice_sets']):,} 3′ss "
        f"and {int(d5['n_choice_sets']):,} 5′ss sets): clean common-hole 2-df rotational norm ‖θ_std‖ is null at "
        f"both 3′ss ({_nm(d3['theta_norm_std'], 3)}, p = {_pv(d3['p_value_2df'])}) and 5′ss "
        f"({_nm(d5['theta_norm_std'], 3)}, p = {_pv(d5['p_value_2df'])}; error caps show 95% Disk-TOST upper bound; effects < log 1.05 remain unresolved where upper bound exceeds log 1.05), "
        f"matching ≥ 100-kb nulls while the broken unmasked-winner 5′ss oracle fails loudly "
        f"(‖θ_std‖ = {_nm(d5_br['theta_norm_std'], 3)}, T² = {_nm(d5_br['hotelling_t2'], 1)}, p = {_pv(d5_br['p_value_2df'])}).",
    ]
    return title, body


def plot_fig2_arms_bc(bd: dict[str, Any], cd: dict[str, Any], out_png: Path, v2: dict[str, Any] | None = None) -> None:
    title, body = _arms_bc_legend(bd, cd, v2)
    p_mm = 117.0; fig, h_in = _new_canvas(p_mm, title, body)
    bt = bd["tiers"]
    t_specs = [("Distal_Noncoding", "NC"), ("Silent_Genic", "Silent"), ("Low_TPM_Genic", "Low"), ("Mid_TPM_Genic", "Mid"), ("High_TPM_Genic", "High"), ("High_TPM_Coding_Exon", "High\nexon")]

    ax = _new_panel(fig, h_in, 2.0, 5.0, "a", "W2-B: Zero-shot R_pure (NS vs M)", 13.5, 8.5, 44.5, 39.0)
    xs, bw = np.arange(len(t_specs)), 0.36
    ns_v = [1e3 * float(bt[k]["NS"]["zero_shot_R_pure_delta_ll"]) for k, _ in t_specs]
    ns_e = [1e3 * 1.96 * float(bt[k]["NS"]["zero_shot_R_pure_se"]) for k, _ in t_specs]
    m_v = [1e3 * float(bt[k]["M"]["zero_shot_R_pure_delta_ll"]) for k, _ in t_specs]
    m_e = [1e3 * 1.96 * float(bt[k]["M"]["zero_shot_R_pure_se"]) for k, _ in t_specs]
    ax.bar(xs - 0.5 * bw, ns_v, yerr=ns_e, width=bw, color=C_BLUE, capsize=1.5, edgecolor=C_INK, lw=0.45, label="Interphase (NS)", zorder=3)
    ax.bar(xs + 0.5 * bw, m_v, yerr=m_e, width=bw, color=C_VERM, capsize=1.5, edgecolor=C_INK, lw=0.45, label="Mitosis (M)", zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.6); _pad_ylim(ax, [v + e for v, e in zip(ns_v + m_v, ns_e + m_e)] + [0.0], top_pad=0.34, bot_pad=0.06)
    ax.set_xticks(xs); ax.set_xticklabels([l for _, l in t_specs], fontsize=5.1); ax.set_ylabel("Zero-shot ΔLL (× 10⁻³)")
    ax.legend(loc="upper right", fontsize=5.0, handlelength=1.1, borderpad=0.15)

    ax = _new_panel(fig, h_in, 62.0, 5.0, "b", "W2-B: Paired ΔGain (M − NS)", 73.0, 8.5, 44.5, 39.0)
    b_rows = [(lbl, bt[k]["paired_zero_shot_delta_gain_M_minus_NS"], C_TEAL if idx < 3 else C_VERM) for idx, (k, lbl) in enumerate(t_specs)]
    b_rows.append(("Null\nDiD", bd["block_shift_null_ge100kb"]["null_DiD_High_minus_Noncoding"], C_GRAY))
    xb = np.arange(len(b_rows))
    bv = [1e3 * float(d["estimate"]) for _, d, _ in b_rows]; be = [1e3 * 1.96 * float(d["block_se"]) for _, d, _ in b_rows]
    ax.bar(xb, bv, yerr=be, color=[c for _, _, c in b_rows], width=0.58, capsize=1.6, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.65)
    _pad_ylim(ax, [v + e for v, e in zip(bv, be)] + [v - e for v, e in zip(bv, be)] + [0.0], top_pad=0.30, bot_pad=0.18)
    did_ex = bd["difference_in_differences"]["High_TPM_Coding_Exon_minus_Distal_Noncoding"]["per_dyad_zero_shot_DiD"]
    ax.text(0.98, 0.96, f"DiD(Ex−NC): {_sg(1e3*did_ex['estimate'], 1)}×10⁻³\n(p = {_pv(did_ex['p_value_two_sided'])})", transform=ax.transAxes, ha="right", va="top", fontsize=4.9, color=C_VERM, fontweight="bold", linespacing=1.1)
    ax.set_xticks(xb); ax.set_xticklabels([l for l, _, _ in b_rows], fontsize=4.9); ax.set_ylabel("ΔGain M − NS (× 10⁻³)")

    ax = _new_panel(fig, h_in, 121.5, 5.0, "c", "W2-B: Coupling Δβ_R (M − NS)", 133.5, 8.5, 42.0, 39.0)
    db_v = [float(bt[k]["coupling_shift_delta_beta_R_M_minus_NS"]["estimate"]) for k, _ in t_specs]
    db_e = [1.96 * float(bt[k]["coupling_shift_delta_beta_R_M_minus_NS"]["fold_se"]) for k, _ in t_specs]
    xc = np.arange(len(t_specs))
    ax.bar(xc, db_v, yerr=db_e, color=[C_SKY, C_SKY, C_TEAL, C_GOLD, C_VERM, C_PINK], width=0.58, capsize=1.6, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.axhline(0.0, color=C_INK, lw=0.65); _pad_ylim(ax, [v + e for v, e in zip(db_v, db_e)] + [v - e for v, e in zip(db_v, db_e)] + [0.0], top_pad=0.34, bot_pad=0.16)
    djs_h = bt["High_TPM_Coding_Exon"]["jensen_shannon_divergence"]["djs_excess_cross_minus_within_nats"]
    ax.text(0.97, 0.96, f"Excess D_JS: +{_nm(djs_h, 3)} nats", transform=ax.transAxes, ha="right", va="top", fontsize=4.9, color=C_INK)
    ax.set_xticks(xc); ax.set_xticklabels([l for _, l in t_specs], fontsize=5.0); ax.set_ylabel("Δβ_R (M − NS)")

    ax = _new_panel(fig, h_in, 2.0, 62.0, "d", "W2-C1: Coarse dyad profile", 13.5, 65.5, 44.5, 39.0)
    cp = cd["coarse_translational_profiles"]; offs = np.asarray(cp["offsets_bp"], dtype=np.float64)
    ker5 = np.ones(5) / 5.0
    p3n, p3m = np.convolve(cp["3ss_NS_mean_dyads_per_exon"], ker5, mode="same"), np.convolve(cp["3ss_M_mean_dyads_per_exon"], ker5, mode="same")
    p5n, p5m = np.convolve(cp["5ss_NS_mean_dyads_per_exon"], ker5, mode="same"), np.convolve(cp["5ss_M_mean_dyads_per_exon"], ker5, mode="same")
    m_in = (offs >= -140) & (offs <= 140)
    ax.plot(offs[m_in], p3n[m_in], color=C_BLUE, lw=1.05, label="3′ss NS")
    ax.plot(offs[m_in], p3m[m_in], color=C_SKY, ls="--", lw=0.95, label="3′ss M")
    ax.plot(offs[m_in], p5n[m_in], color=C_VERM, lw=1.05, label="5′ss NS")
    ax.plot(offs[m_in], p5m[m_in], color=C_GOLD, ls="--", lw=0.95, label="5′ss M")
    ax.axvline(0.0, color=C_INK, ls=":", lw=0.75)
    _pad_ylim(ax, p3n[m_in].tolist() + p3m[m_in].tolist() + p5n[m_in].tolist() + p5m[m_in].tolist(), top_pad=0.38, bot_pad=0.12)
    ax.set_xlim(-145, 145); ax.set_xticks([-120, -60, 0, 60, 120]); ax.set_xticklabels(["−120", "−60", "0", "60", "120"])
    ax.set_xlabel("Offset from splice site (bp)"); ax.set_ylabel("Dyads / exon / bp")
    ax.legend(loc="upper right", ncol=2, fontsize=4.6, columnspacing=0.6, handlelength=1.1, borderpad=0.12)

    ax = _new_panel(fig, h_in, 62.0, 62.0, "e", "W2-C1: Like-for-like 91-period scan", 73.0, 65.5, 44.5, 39.0)
    if v2 is not None and "s25_wave2c1_like_for_like_spectrum" in v2:
        nc_s = v2["s25_wave2c1_like_for_like_spectrum"]["distal_noncoding_shams"]
        per = np.asarray(nc_s["3ss_NS"]["period_scan_91"]["periods_bp"], dtype=np.float64)
        y3n, y3m, y5n, y5m = (np.asarray(nc_s[k]["period_scan_91"]["sham_subtracted_resultant_by_period"]) for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"))
        n_med = np.mean([np.asarray(nc_s[k]["period_scan_91"]["multi_shift_null_envelope"]["null_median_by_period"]) for k in ("3ss_NS", "5ss_NS")], axis=0)
        n_p95 = np.max([np.asarray(nc_s[k]["period_scan_91"]["multi_shift_null_envelope"]["null_p95_by_period"]) for k in ("3ss_NS", "5ss_NS")], axis=0)
        ax.fill_between(per, n_med, n_p95, color=C_GRAY, alpha=0.22, label="Shift null 50–95%", zorder=1)
        ax.plot(per, n_p95, color=C_GRAY, ls="-.", lw=0.7, zorder=2)
    else:
        c1 = cd["test_c1_subturn_boundary_locking"]; per = np.asarray(c1["3ss_NS"]["period_scan_91"]["periods_bp"], dtype=np.float64)
        y3n, y3m, y5n, y5m = (np.asarray(c1[k]["period_scan_91"]["resultant_by_period"]) for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"))
        n_p95 = np.full_like(per, float(np.mean([r["resultant_C"] for k in ("3ss_NS", "5ss_NS") for r in c1[k]["block_shifted_null_ge100kb"]])))
        ax.plot(per, n_p95, color=C_GRAY, ls="-.", lw=0.75, label="≥100 kb null")
    ax.plot(per, y3n, color=C_BLUE, lw=1.05, label="3′ss NS"); ax.plot(per, y3m, color=C_SKY, ls="--", lw=0.95, label="3′ss M")
    ax.plot(per, y5n, color=C_VERM, lw=1.05, label="5′ss NS"); ax.plot(per, y5m, color=C_GOLD, ls="--", lw=0.95, label="5′ss M")
    ax.axvspan(10.0, 10.6, color=C_TEAL, alpha=0.16); ax.axhline(0.025, color=C_INK, ls=":", lw=0.8, label="TOST δ=0.025")
    _pad_ylim(ax, y3n.tolist() + y3m.tolist() + y5n.tolist() + y5m.tolist() + n_p95.tolist() + [0.0, 0.025], top_pad=0.38, bot_pad=0.06)
    ax.set_xlim(7.3, 14.7); ax.set_xticks([8, 10, 12, 14]); ax.set_xlabel("Candidate period P (bp)"); ax.set_ylabel("Sham-sub. |C|")
    ax.legend(loc="upper right", ncol=2, fontsize=4.3, columnspacing=0.5, handlelength=1.05, borderpad=0.12)

    ax = _new_panel(fig, h_in, 121.5, 62.0, "f", "W2-C2: Local decoy choice gate", 133.5, 65.5, 42.0, 39.0)
    c2 = cd["test_c2_local_decoy_choice_gate"]
    f_items = [
        ("3′\nAll", c2["3ss"]["all_decoys_3_to_25bp"], C_BLUE), ("3′\nL≥1.2", c2["3ss"]["high_leverage_L_ge_1p2"], C_SKY),
        ("3′\nNull", c2["3ss"]["distant_block_null_ge100kb"], C_GRAY), ("3′\nBrk", c2["3ss"]["broken_unmasked_winner_oracle"], C_PINK),
        ("5′\nAll", c2["5ss"]["all_decoys_3_to_25bp"], C_TEAL), ("5′\nL≥1.2", c2["5ss"]["high_leverage_L_ge_1p2"], C_GOLD),
        ("5′\nNull", c2["5ss"]["distant_block_null_ge100kb"], C_GRAY), ("5′\nBrk", c2["5ss"]["broken_unmasked_winner_oracle"], C_VERM),
    ]
    xf = np.arange(len(f_items))
    th_v = [float(d["theta_norm_std"]) for _, d, _ in f_items]
    up_e = [max(0.0, float(d["disk_tost_log1p05"]["r_upper_95"]) - float(d["theta_norm_std"])) for _, d, _ in f_items]
    ax.bar(xf, th_v, color=[c for _, _, c in f_items], width=0.62, edgecolor=C_INK, lw=0.45, zorder=3)
    ax.errorbar(xf, th_v, yerr=[np.zeros(len(f_items)), up_e], fmt="none", ecolor=C_INK, elinewidth=0.75, capsize=1.8, zorder=4)
    ax.axhline(math.log(1.05), color=C_INK, ls="--", lw=0.8, label="δ = log(1.05)")
    _pad_ylim(ax, [v + u for v, u in zip(th_v, up_e)] + [0.0, math.log(1.05)], top_pad=0.30, bot_pad=0.05)
    ax.set_xticks(xf); ax.set_xticklabels([l for l, _, _ in f_items], fontsize=4.6); ax.set_ylabel("2-df ‖θ_std‖ (+95% UB)")
    ax.legend(loc="upper left", fontsize=4.9, handlelength=1.2, borderpad=0.12)
    _save_png(fig, h_in, p_mm, title, body, out_png)


def _sha16(p: Path) -> str:
    return hashlib.sha256(check_path_allowed(p).read_bytes()).hexdigest()[:16] if p.is_file() else "MISSING"


def _v2_addendum_lines(v2: dict[str, Any]) -> list[str]:
    s22, s23, s24, s25, s26 = (v2[k] for k in ("s22_additive_ww_ss_and_pairwise", "s23_wave2a_intact_and_s3_audit", "s24_wave2b_exon_mix_and_shift_null", "s25_wave2c1_like_for_like_spectrum", "s26_wave2c2_outcome_blind_risk_sets"))
    p22, pw22 = s22["additive_ww_ss_parity"], s22["pairwise_16state_orthogonality"]
    y_aa, y_s3, h_aa, h_s3 = s23["yeast_3way_strict_cds"]["C_AA_analytical"], s23["yeast_3way_strict_cds"]["C_S3_long_uncapped"], s23["human_3way_strict_cds"]["C_AA"], s23["human_3way_strict_cds"]["C_S3"]
    yn, ese, vt0, vt2 = s23["yeast_c_s3_pseudo_null_diagnosis"], s23["human_ese_ess_motif_preserving_sensitivity"], s23["variance_definitions_table"][0], s23["variance_definitions_table"][2]
    ds_hs, ds_hn, sn_hs, sn_sl = s24["standardized_DiD_High_minus_Silent"], s24["standardized_DiD_High_minus_Noncoding"], s24["shift_50draw_interaction_null"]["High_minus_Silent"], s24["shift_50draw_interaction_null"]["linear_tier_slope"]
    eq_si, eq_nc = s24["interphase_equivalence_tests"]["NS_High_std_minus_Silent_Genic"], s24["interphase_equivalence_tests"]["NS_High_std_minus_Distal_Noncoding"]
    out = ["", "---", "", "## 5. Wave-3 WP1 Tightening Controls & Refinements (`w2_tightening_v2.json`)", "",
           f"- **§5.1 (`08` §2.2) Exact Additive `WW-SS = (x_i + x_{{i+1}})/2` & 16-State Pairwise Residual:** Max discrepancy across `16` dinucleotides, real masked steps, `PrefixSum3x3TrigGLS`, `project_sequence_field`, `forward_tile_log_probs` probs & tile LL is `{_pv(max(p22['lut16_max_err'], p22['real_dev_step_max_err'], p22['masked_gls_max_err'], p22['field_projector_max_err'], p22['forward_probs_max_err'], p22['forward_tile_ll_max_err']))}` (`all_below_1e_13 = {p22['all_below_1e_13']}`; finite-masked step vs `|cos(π f₀)|·z_base` gap `{p22['ideal_cos_pi_f0_vs_masked_step_gap']:.5f}`). `WW-SS` training-frequency-orthogonalized pairwise residual is `{_pv(pw22['ww_ss_pairwise_residual_max_abs'])}` (`purely_additive = {pw22['ww_ss_is_purely_additive']}`); `TA-AT` orthogonalized residual (`l2 = {pw22['ta_at_template']['l2_norm']:.3f}`, rank `{pw22['ta_at_template']['design_rank']}`, max orth err `{_pv(pw22['ta_at_template']['max_fold_training_orth_err'])}`, RC err `{_pv(pw22['ta_at_template']['max_fold_rc_sym_err'])}`) yields yeast `DEV` OOF `ΔLL = {_m3(pw22['yeast_dev_oof_ta_at_residual']['over_12term_cubic_B']['per_dyad_delta_ll'])}` (`z = {_sg(pw22['yeast_dev_oof_ta_at_residual']['over_12term_cubic_B']['z'], 2)}`) over `12`-term cubic and `{_m3(pw22['yeast_dev_oof_ta_at_residual']['over_link_additive_plus_12term_cubic']['per_dyad_delta_ll'])}` (`z = {_sg(pw22['yeast_dev_oof_ta_at_residual']['over_link_additive_plus_12term_cubic']['z'], 2)}`) over link-additive + `12`-term cubic.", "",
           "### §5.2 (`08` §2.3) Arm W2-A Intact-Sequence 3-Way Fit, Exact `C_AA` & Yeast `C_S3` Null Diagnosis", "",
           f"- **Exact Analytical `C_AA` vs Exhaustive Enumeration:** Max error `{_pv(max(r['caa_max_err_analytical_vs_exact'] for r in s23['exhaustive_caa_and_s3_checks']))}` across `5` real yeast CDSs (vs `MC-80` RMSE `{max(r['caa_mc80_rmse_vs_exact'] for r in s23['exhaustive_caa_and_s3_checks']):.4f}`).",
           f"- **Yeast `C_S3` Pseudo-Null Diagnosis (Shared MC Error Coupling):** Shared-chain fixed-`B` (`ΔLL = {_m3(yn['long_shared_mu_fixed_B']['per_dyad_delta_ll_nats'])}`, `z = {_sg(yn['long_shared_mu_fixed_B']['per_dyad_z'], 2)}`) drops cleanly to zero with an independent reference chain under both fixed-`B` (`ΔLL = {_m3(yn['long_indep_mu_fixed_B']['per_dyad_delta_ll_nats'])}`, `z = {_sg(yn['long_indep_mu_fixed_B']['per_dyad_z'], 2)}`) and full-recoding `Model B` (`ΔLL = {_m3(yn['long_indep_mu_full_recoding_B']['per_dyad_delta_ll_nats'])}`, `z = {_sg(yn['long_indep_mu_full_recoding_B']['per_dyad_z'], 2)}`).",
           f"- **Variance Definitions & Split-Chain MC Debiasing:** Uncentered `v_cond_coding` on valid CDS centers: Yeast `C_AA` exact `{vt0['yeast_C_AA_exact']:.4f}`, Yeast `C_S3` raw `{vt0['yeast_C_S3_raw']:.4f}` = split-chain MC-debiased `{vt0['yeast_C_S3_mc_debiased']:.4f}` + MC variance share `{vt0['yeast_C_S3_mc_var_share']:.4f}` (`S3_debiased/AA = {vt2['yeast_S3_debiased_over_AA']:.3f}`); Human tile `C_AA` `{vt0['human_C_AA_tile']:.4f}`, `C_S3` `{vt0['human_C_S3_tile']:.4f}` (`S3/AA = {vt2['human_S3_over_AA']:.3f}`); Human ESE/ESS motif-preserving sensitivity freezes `{100*ese['frozen_codon_fraction']:.2f}%` of codons (`retained share vs S3 = {ese['retained_syn_share_vs_s3']:.3f}`).", "",
           "| Cohort / Ensemble (Strict CDS, Identical 5-Fold `100-kb` Folds) | `β_intact` (`β_c, β_s`) | `ΔLL(constraint vs B)` | `ΔLL(intact vs B)` | `ΔLL(intact vs constraint)` (`z`) | `ΔLL(free vs intact)` (`z`) |", "|---|---:|---:|---:|---:|---:|"]
    for lbl, d in (("Yeast `C_AA` (analytical)", y_aa), ("Yeast `C_S3` (long uncapped)", y_s3), ("Human `C_AA`", h_aa), ("Human `C_S3`", h_s3)):
        out.append(f"| {lbl} | `{d['mean_fold_beta_intact']:.2f}` (`{d['mean_fold_beta_constraint']:.2f}, {d['mean_fold_beta_syn']:.2f}`) | `{_m3(d['oof_constraint_over_B']['per_dyad_delta_ll_nats'])}` | `{_m3(d['oof_intact_over_B']['per_dyad_delta_ll_nats'])}` | `{_m3(d['oof_intact_over_constraint']['per_dyad_delta_ll_nats'])}` (`{_sg(d['oof_intact_over_constraint']['per_dyad_z'], 1)}`) | `{_m3(d['oof_free_over_intact']['per_dyad_delta_ll_nats'])}` (`{_sg(d['oof_free_over_intact']['per_dyad_z'], 2)}`) |")
    out.extend(["", "### §5.3 (`08` §2.4) Arm W2-B Exon-Mix Standardization, Per-Replicate, `+256 bp` Origin & `50`-Draw Shift Null", "",
                f"- **Exon-Mix Standardized `DiD` (target exon overlap `{100*s24['target_exon_overlap_frac']:.2f}%`; `High_TPM_Coding_Exon` is an overlapping subset of `High_TPM_Genic`, not independent replication):** `High − Silent = {_m3(ds_hs['estimate'])}` (`z = {_sg(ds_hs['z_score'], 2)}`, `p = {_pv(ds_hs['p_value_two_sided'])}`); `High − Noncoding = {_m3(ds_hn['estimate'])}` (`z = {_sg(ds_hn['z_score'], 2)}`, `p = {_pv(ds_hn['p_value_two_sided'])}`). Against the `50`-draw `≥ 100-kb` shift interaction null: `High − Silent` `p_emp = {sn_hs['empirical_p_two_sided']:.4f}` (`z = {_sg(sn_hs['z_vs_null_sd'], 2)}`), linear tier slope `p_emp = {sn_sl['empirical_p_two_sided']:.4f}` (`z = {_sg(sn_sl['z_vs_null_sd'], 2)}`). Pure non-exonic (`isex = 0`) `High_TPM_Genic` shift: `{_m3(s24['tiers']['High_TPM_Genic']['pure_non_exonic_isex0']['delta_M_minus_NS']['estimate'])}` (`z = {_sg(s24['tiers']['High_TPM_Genic']['pure_non_exonic_isex0']['delta_M_minus_NS']['z_score'], 2)}`).",
                f"- **Interphase Equivalence & Observational Scope:** Standardized `NS(High − Silent) = {_m3(eq_si['estimate'])}` (`90%` CI `[{_sg(1e3*eq_si['ci90'][0], 2)}, {_sg(1e3*eq_si['ci90'][1], 2)}] × 10⁻³`, `p_TOST(±10⁻²) = {_pv(eq_si['p_tost'])}`); `NS(High − NC) = {_m3(eq_nc['estimate'])}` (`90%` CI `[{_sg(1e3*eq_nc['ci90'][0], 2)}, {_sg(1e3*eq_nc['ci90'][1], 2)}] × 10⁻³`, `p_TOST = {_pv(eq_nc['p_tost'])}`). `+256 bp` grid-origin sensitivity (`chr19/22`): `High ΔGain = {_m3(s24['grid_origin_plus256bp_sensitivity']['High_TPM_Genic']['delta_M_minus_NS']['estimate'])}` vs `NC {_m3(s24['grid_origin_plus256bp_sensitivity']['Distal_Noncoding']['delta_M_minus_NS']['estimate'])}`. Observational association only (causal attribution requires perturbation).",
                f"- **Per-Replicate Zero-Shot `R_pure` (`×10⁻³`):** " + "; ".join(f"`{tk}`: " + ", ".join(f"`{rk}={_sg(1e3*rv['zero_shot_delta_ll'], 1)}`" for rk, rv in s24["tiers"][tk]["per_replicate"].items()) for tk in ("Distal_Noncoding", "Silent_Genic", "High_TPM_Genic") if tk in s24["tiers"]),
                "", "### §5.4 (`08` §2.5) Arm W2-C1 Like-for-Like Sham-Subtracted 91-Period Spectrum & Quadrature Parity", "",
                f"- **Coordinate & Scale Convention:** `{s25['coordinate_convention']['u_bond_conversion']}`; `{s25['coordinate_convention']['donor_5ss_orientation']}`; `{s25['coordinate_convention']['attenuation_scale_note']}`.", "",
                "| Sham Control / Junction-State | `10.30 bp` Net `|C|` (`p`) | Equiv. `σ_eq` (bp) | Sham-Sub. `91`-Period Peak (bp, `|C|`) | Rival Contrast `10.30 − max off` (`95%` CI, `P>0`) | Fixed-vs-Scan Max `Re/Im` Err |", "|---|---:|---:|---:|---:|---:|"])
    for slbl, skey in (("Distal Noncoding", "distal_noncoding_shams"), ("Matched Coding", "matched_coding_shams")):
        for jk in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"):
            if jk not in s25[skey]: continue
            d = s25[skey][jk]; tn, ps, fp = d["target_10p3_net"], d["period_scan_91"], d["fixed_vs_scan_quadrature_parity"]; rc = ps["simultaneous_rival_contrast_10p3_minus_max_offband"]
            merr = max(fp["fixed_vs_explicit_target_re_err"], fp["fixed_vs_explicit_target_im_err"], fp["grid_10p3_re_err"], fp["grid_10p3_im_err"])
            out.append(f"| `{slbl}` — `{jk}` | `{tn['resultant_C']:.4f}` (`{_pv(tn['p_value'])}`) | `{tn['equivalent_gaussian_attenuation_scale_bp']:.2f}` | `{ps['peak_period_bp']:.2f}` (`{ps['peak_resultant']:.4f}`) | `{_sg(rc['point'], 4)}` (`[{_sg(rc['boot_ci95'][0], 4)}, {_sg(rc['boot_ci95'][1], 4)}]`, `{rc['prob_positive']:.2f}`) | `{_pv(max(merr, 1e-16))}` |")
    out.extend(["", "### §5.5 (`08` §2.6) Arm W2-C2 Outcome-Blind `25-bp` Motif-Bin Risk Sets & Sensitive `3'ss` Oracle", "",
                f"- **Scope & Bond-Support Diagnostics:** `{s26['cohort_scope_note']}`. `3'ss` narrow `±4` union median `{s26['results']['3ss']['bond_support_diagnostics']['narrow_union_median_min_bonds']:.0f}` bonds (`{100*s26['results']['3ss']['bond_support_diagnostics']['narrow_union_frac_ge96']:.1f}% ≥ 96`), full `[-45.5,+5.5]` union median `{s26['results']['3ss']['bond_support_diagnostics']['full_tract_union_median_min_bonds']:.0f}` (`{100*s26['results']['3ss']['bond_support_diagnostics']['full_tract_union_frac_ge96']:.1f}% ≥ 96`, `{100*s26['results']['3ss']['bond_support_diagnostics']['full_tract_union_frac_ge64']:.1f}% ≥ 64`); `5'ss` narrow median `{s26['results']['5ss']['bond_support_diagnostics']['narrow_union_median_min_bonds']:.0f}` (`{100*s26['results']['5ss']['bond_support_diagnostics']['narrow_union_frac_ge96']:.1f}% ≥ 96`), full `[-5.5,+15.5]` median `{s26['results']['5ss']['bond_support_diagnostics']['full_tract_union_median_min_bonds']:.0f}` (`{100*s26['results']['5ss']['bond_support_diagnostics']['full_tract_union_frac_ge96']:.1f}% ≥ 96`). Effects `< log(1.05)` remain unresolved wherever `r_upper95 > log(1.05) = 0.0488`.", "",
                "| Junction / Evaluation | Sets (`Blocks`) | `‖θ_std‖` | `T²` (`p_2df`) | OOF `ΔLL` (`×10⁻³`, `z`) | `r_upper95` (`Unresolved < log 1.05?`) |", "|---|---:|---:|---:|---:|---:|"])
    for sk in ("3ss", "5ss"):
        for k, lbl in (("narrow_union_ge96_all", "Narrow `±4` (`≥96` bonds)"), ("narrow_union_ge96_high_sym_lever_ge1p2", "High Sym-Lever `≥1.2`"), ("full_splice_tract_union", "Full Splice-Tract Union"), ("moving_window_donor_null", "Moving-Window Donor Null"), ("rotated_donor_copy_comparison", "Rotated Donor Copy"), ("sensitive_broken_oracle", "Sensitive Broken Oracle")):
            v = s26["results"][sk][k]
            if v.get("status") == "INSUFFICIENT_SETS": continue
            out.append(f"| `{sk}` — {lbl} | `{int(v['n_choice_sets']):,}` (`{int(v['n_blocks']):,}`) | `{v['theta_norm_std']:.4f}` | `{v['hotelling_t2']:.2f}` (`{_pv(v['p_value_2df'])}`) | `{_m3(v['oof_delta_ll'])}` (`{_sg(v['oof_delta_ll_z'], 2)}`) | `{v['disk_tost_log1p05']['r_upper_95']:.4f}` (`{v['effect_below_log1p05_unresolved']}`) |")
    return out


def write_wave2_report(stg: dict[str, Any], ad: dict[str, Any], bd: dict[str, Any], cd: dict[str, Any], out_md: Path, v2: dict[str, Any] | None = None) -> None:
    """Programmatically write 07_WAVE2_RESULTS_REPORT.md directly from committed Wave-2 JSONs."""
    yd, hd = ad["yeast_saccer3_gse97290"], ad["human_hg38_gse296340"]
    ys3, hs3 = yd["C_S3"]["strict_within_cds"], hd["C_S3"]["interphase_strict_within_cds"]
    ys_c1, hs_c1 = ys3["couplings_1df_sandwich"], hs3["couplings_1df_sandwich"]
    ys_dl, hs_dl = ys3["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], hs3["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"]
    bt, did = bd["tiers"], bd["difference_in_differences"]
    did_hi = did["High_TPM_Genic_minus_Distal_Noncoding"]["per_dyad_zero_shot_DiD"]
    did_ex = did["High_TPM_Coding_Exon_minus_Distal_Noncoding"]["per_dyad_zero_shot_DiD"]
    c1, c2 = cd["test_c1_subturn_boundary_locking"], cd["test_c2_local_decoy_choice_gate"]
    ex_s, mi_s = stg["gse296336_expression"], stg["gse296340_mitotic_h4s47c"]
    p1_rel = "results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png"
    p2_rel = "results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png"

    lines = [
        "# Wave-2 Empirical Results Report — Latent Nucleosome Coordinates (Arms W2-A, W2-B & W2-C)", "",
        "> **Mode & Split Seal:** `SANDBOX` (`DEV_ONLY` under `CORDUROY_DEV_LOCK_v1_STEER50C`; `val_dev_sealed = true`, `vault_final_sealed = true`). Every parser enforces a line-1 positive `DEV` allow-list (`sacCer3`: `8` odd chromosomes; `hg38`: `11` autosomes `chr1,3,5,7,9,11,13,15,17,19,22`; `VAL_DEV` `chr21` excluded on line 1).",
        "> **Programmatic Integrity:** Every number, confidence interval, p-value, and SHA256 prefix below is generated directly from committed Wave-2 JSONs (`0` hard-coded result literals, `0` AST `assert` statements under `python3 -O`).",
        f"> **Mandatory Stipulation-S1 Visual Inspection (`AGENTS.md` Rule 11):** Numeric gates alone do not close rotational alignment verdicts. O.J.R. is explicitly asked to inspect both committed `Stipulation-S1` plots listed in §6: `{p1_rel}` and `{p2_rel}`.", "",
        "---", "", "## 1. Executive Summary & Headline Wave-2 Verdicts", "",
        "| Wave-2 Arm | Cohort / Gate | Headline `DEV` Metric | Null & Broken-Oracle Check |", "|---|---|---|---|",
        f"| **Staging (`GSE296336` + Mitotic `GSE296340`)** | `11` `hg38 DEV` autosomes (`chr21` excluded; cache `{stg['cache_total_mb']:.1f} MB`, `0` `.bw` left) | `{int(ex_s['n_dev_protein_coding_genes']):,}` genes (`Silent={ex_s['gene_tier_counts']['Silent']}`, `Low={ex_s['gene_tier_counts']['Low_TPM']}`, `Mid={ex_s['gene_tier_counts']['Mid_TPM']}`, `High={ex_s['gene_tier_counts']['High_TPM']}`); Mitotic `m_rep1={int(mi_s['replicates']['m_rep1']['total_integer_dyads']):,}`, `m_rep2={int(mi_s['replicates']['m_rep2']['total_integer_dyads']):,}` | Raw `best_shift=-1` → post-shift `0` (`rc_corr={mi_s['replicates']['m_rep1']['post_shiftm1_symmetry_chr1_chr22']['zero_shift_corr']:.4f}` / `{mi_s['replicates']['m_rep2']['post_shiftm1_symmetry_chr1_chr22']['zero_shift_corr']:.4f}`) |",
        f"| **Arm W2-A (Yeast `C_S3` Strict CDS)** | `sacCer3 DEV` `GSE97290` (`{int(ys3['n_tiles']):,}` tiles, `{int(round(ys3['total_dyads'])):,}` dyads) | `β_prot={ys_c1['beta_prot']:.2f} ± {ys_c1['se_prot']:.2f}`, `β_syn={ys_c1['beta_syn']:.2f} ± {ys_c1['se_syn']:.2f}` (`ratio={ys_c1['ratio_beta_syn_over_prot']:.2f}`); `ΔLL(Z_syn|R_prot)={_m3(ys_dl['per_dyad_delta_ll_nats'])}` (`z={_sg(ys_dl['per_dyad_z'], 1)}`) | Pseudo-null `β_syn={_sg(ys3['pseudo_observed_syn_null']['couplings_1df_sandwich']['beta_syn'], 2)}`; broken nuc-shuffle `ΔLL={_m3(yd['C_broken_nuc']['strict_within_cds']['oof_delta_ll']['R_prot_syn_1df_over_R_prot']['per_dyad_delta_ll_nats'])}` |",
        f"| **Arm W2-A (Human `C_S3` Strict CDS)** | `hg38 DEV` `GSE296340` (`{int(hs3['n_tiles']):,}` tiles, `{int(round(hs3['total_dyads'])):,}` dyads) | `β_prot={hs_c1['beta_prot']:.2f} ± {hs_c1['se_prot']:.2f}`, `β_syn={hs_c1['beta_syn']:.2f} ± {hs_c1['se_syn']:.2f}` (`ratio={hs_c1['ratio_beta_syn_over_prot']:.2f}`); `ΔLL(Z_syn|R_prot)={_m3(hs_dl['per_dyad_delta_ll_nats'])}` (`z={_sg(hs_dl['per_dyad_z'], 1)}`) | Pseudo-null `β_syn={_sg(hs3['pseudo_observed_syn_null']['couplings_1df_sandwich']['beta_syn'], 2)}`; broken nuc-shuffle `ΔLL={_m3(hd['C_broken_nuc']['strict_within_cds']['oof_delta_ll']['R_prot_syn_1df_over_R_prot']['per_dyad_delta_ll_nats'])}` |",
        f"| **Arm W2-B (Interphase vs Mitosis Override)** | Paired identical `512-bp` tiles across `5` TPM tiers + `High_TPM` exons (`frozen β_R={bd['frozen_yeast_beta_R']:.3f}`) | Monotonic mitotic rotational drop with TPM: `DiD(High − NC)={_m3(did_hi['estimate'])}` (`z={_sg(did_hi['z_score'], 2)}`, `p={_pv(did_hi['p_value_two_sided'])}`); `DiD(High exon − NC)={_m3(did_ex['estimate'])}` (`z={_sg(did_ex['z_score'], 2)}`, `p={_pv(did_ex['p_value_two_sided'])}`) | `≥100-kb` null `DiD={_m3(bd['block_shift_null_ge100kb']['null_DiD_High_minus_Noncoding']['estimate'])}` (`p={_pv(bd['block_shift_null_ge100kb']['null_DiD_High_minus_Noncoding']['p_value_two_sided'])}`); broken `0-bp` mitotic `Δφ={_sg(bd['broken_unshifted_0bp_mitotic_oracle']['r2df_phase_delta_from_pi_rad'], 2)}` rad |",
        f"| **Arm W2-C1 (Splice Boundary Locking)** | `{int(cd['cohort_summary']['n_mane_expressed_internal_exons_ge154_gt500bp_tss_tes']):,}` expressed `MANE_Select` exons (`u ∈ [15, 135]` bp) | `3′ss`: `|C|={c1['3ss_NS']['resultant_C']:.4f}` (`NS`, `p={_pv(c1['3ss_NS']['p_value'])}`, `σ_eq={c1['3ss_NS']['implied_total_jitter_sigma_bp']:.2f}` bp, off-band peak `{c1['3ss_NS']['period_scan_91']['peak_period_bp']:.2f}` bp); `5′ss`: `|C|={c1['5ss_NS']['resultant_C']:.4f}` (`NS` **TOST-equivalent `< 0.025`**, `p_TOST={_pv(c1['5ss_NS']['disk_tost_0p025']['p_tost'])}`) | Sham `|C| ≤ {max(c1[k]['interior_sham_baseline_resultant_C'] for k in ('3ss_NS','3ss_M','5ss_NS','5ss_M')):.4f}` (`p ≥ {min(c1[k]['interior_sham_baseline_p_value'] for k in ('3ss_NS','3ss_M','5ss_NS','5ss_M')):.2f}`); `12/12` `≥100-kb` shifted nulls calibrated (`p ≥ {min(r['p_value'] for k in ('3ss_NS','3ss_M','5ss_NS','5ss_M') for r in c1[k]['block_shifted_null_ge100kb']):.2f}`) |",
        f"| **Arm W2-C2 (Local `3–25 bp` Decoy Choice)** | Common `±4-bp` union hole (`{int(c2['3ss']['all_decoys_3_to_25bp']['n_choice_sets']):,}` `3′ss` / `{int(c2['5ss']['all_decoys_3_to_25bp']['n_choice_sets']):,}` `5′ss` sets) | Null at both junctions: `3′ss` `‖θ_std‖={c2['3ss']['all_decoys_3_to_25bp']['theta_norm_std']:.4f}` (`p={_pv(c2['3ss']['all_decoys_3_to_25bp']['p_value_2df'])}`, `OOF z={_sg(c2['3ss']['all_decoys_3_to_25bp']['oof_delta_ll_z'], 2)}`); `5′ss` `‖θ_std‖={c2['5ss']['all_decoys_3_to_25bp']['theta_norm_std']:.4f}` (`p={_pv(c2['5ss']['all_decoys_3_to_25bp']['p_value_2df'])}`) | `≥100-kb` nulls null (`p={_pv(c2['3ss']['distant_block_null_ge100kb']['p_value_2df'])} / {_pv(c2['5ss']['distant_block_null_ge100kb']['p_value_2df'])}`); broken unmasked-winner `5′ss` oracle fails (`T²={c2['5ss']['broken_unmasked_winner_oracle']['hotelling_t2']:.1f}`, `p={_pv(c2['5ss']['broken_unmasked_winner_oracle']['p_value_2df'])}`) |",
        "", "---", "", "## 2. Arm W2-A — Co-Located Synonymous vs. Protein Rotational Decomposition", "",
        f"Visualized in committed `Stipulation-S1` plot [`{p1_rel}`](../../{p1_rel}) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).", "",
        f"- **Exact Linearity & Ensemble Diagnostics:** Yeast `C_AA` max linear err `{_pv(yd['C_AA']['decomp_diagnostics']['max_linear_decomp_err'])}` (`v_cond = {yd['C_AA']['decomp_diagnostics']['v_cond_coding_weighted']:.4f}`, dead `{100*yd['C_AA']['decomp_diagnostics']['dead_exon_fraction']:.2f}%`); Yeast `C_S3` max err `{_pv(yd['C_S3']['decomp_diagnostics']['max_linear_decomp_err'])}` (`v_cond = {yd['C_S3']['decomp_diagnostics']['v_cond_coding_weighted']:.4f}`); Human `C_AA` max err `{_pv(hd['C_AA']['decomp_diagnostics']['max_linear_decomp_err'])}` (`v_cond = {hd['C_AA']['decomp_diagnostics']['v_cond_coding_weighted']:.4f}`); Human `C_S3` max err `{_pv(hd['C_S3']['decomp_diagnostics']['max_linear_decomp_err'])}` (`v_cond = {hd['C_S3']['decomp_diagnostics']['v_cond_coding_weighted']:.4f}`, dead `{100*hd['C_S3']['decomp_diagnostics']['dead_exon_fraction']:.2f}%`).", "",
        "| Organism / Stratum / Ensemble | Tiles (Blocks) | `β_prot ± SE` | `β_syn ± SE` | Ratio `β_syn / β_prot` | OOF `ΔLL(Z_syn | R_prot)` (`×10⁻³`, `z`) | Dyad Excess `r_syn` (`×10⁻³`, `z`) | `2-df` `T²` (`p`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    a_rows = [
        ("Yeast Genic CDS (`C_AA`)", yd["C_AA"]["genic_cds_tiles"]),
        ("Yeast Strict CDS (`C_AA`)", yd["C_AA"]["strict_within_cds"]),
        ("Yeast Strict CDS (`C_AA` Pseudo-Null)", yd["C_AA"]["strict_within_cds"]["pseudo_observed_syn_null"]),
        ("Yeast Strict CDS (`C_S3`)", yd["C_S3"]["strict_within_cds"]),
        ("Yeast Strict CDS (`C_S3` Pseudo-Null)", yd["C_S3"]["strict_within_cds"]["pseudo_observed_syn_null"]),
        ("Yeast Strict CDS (`Broken Nuc-Shuffle`)", yd["C_broken_nuc"]["strict_within_cds"]),
        ("Human Exon Tiles (`C_S3`)", hd["C_S3"]["interphase_coding_exon_tiles"]),
        ("Human Strict CDS (`C_AA`)", hd["C_AA"]["interphase_strict_within_cds"]),
        ("Human Strict CDS (`C_S3`)", hd["C_S3"]["interphase_strict_within_cds"]),
        ("Human MANE Expressed (`C_S3`)", hd["C_S3"]["interphase_mane_expressed"]),
        ("Human Silent Exons (`C_S3`)", hd["C_S3"]["interphase_silent"]),
        ("Human High-TPM Exons (`C_S3`)", hd["C_S3"]["interphase_high_tpm"]),
        ("Human Mitotic Strict CDS (`C_S3`)", hd["C_S3"]["mitotic_strict_within_cds"]),
        ("Human Strict CDS (`C_S3` Pseudo-Null)", hd["C_S3"]["interphase_strict_within_cds"]["pseudo_observed_syn_null"]),
        ("Human Strict CDS (`Broken Nuc-Shuffle`)", hd["C_broken_nuc"]["strict_within_cds"]),
    ]
    for lbl, st in a_rows:
        c1s, c2s = st["couplings_1df_sandwich"], st["couplings_2df_sandwich"]
        dl, al = st["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"], st["direct_dyad_syn_alignment"]["excess_dyad_minus_model_B"]
        lines.append(f"| {lbl} | `{int(st['n_tiles']):,}` (`{int(st['n_blocks']):,}`) | `{c1s['beta_prot']:.2f} ± {c1s['se_prot']:.2f}` | `{c1s['beta_syn']:.2f} ± {c1s['se_syn']:.2f}` | `{c1s['ratio_beta_syn_over_prot']:.2f}` | `{_m3(dl['per_dyad_delta_ll_nats'])}` (`{_sg(dl['per_dyad_z'], 1)}`) | `{_m3(al['mean_in_register_r_syn'])}` (`{_sg(al['z_in_register_1df'], 1)}`) | `{c2s['hotelling_t2_2df']:.1f}` (`{_pv(c2s['hotelling_p_2df'])}`) |")
    yaa_n = yd["C_AA"]["strict_within_cds"]["pseudo_observed_syn_null"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"]
    ys3_n = ys3["pseudo_observed_syn_null"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"]
    hs3_n = hs3["pseudo_observed_syn_null"]["oof_delta_ll"]["R_prot_syn_1df_over_R_prot"]
    ys3_rat = abs(ys_dl["per_dyad_delta_ll_nats"] / max(abs(ys3_n["per_dyad_delta_ll_nats"]), 1e-12))
    lines.extend(["", f"- **Pseudo-Null Calibration Note:** Exact-permutation yeast `C_AA` (`ΔLL = {_m3(yaa_n['per_dyad_delta_ll_nats'])}`, `z = {_sg(yaa_n['per_dyad_z'], 2)}`) and human `C_S3` (`ΔLL = {_m3(hs3_n['per_dyad_delta_ll_nats'])}`, `z = {_sg(hs3_n['per_dyad_z'], 2)}`) pseudo-nulls calibrate cleanly at zero, while yeast `C_S3` retains a small finite-burn-in/finite-`K_eff` residual (`{_m3(ys3_n['per_dyad_delta_ll_nats'])}`, `{ys3_rat:.0f}×` below observed) on long multi-hundred-codon yeast CDSs."])

    lines.extend([
        "", "---", "", "## 3. Arm W2-B — Interphase vs. Mitosis Transcriptional Rotational Override", "",
        f"Visualized in panels `a`–`c` of committed `Stipulation-S1` plot [`{p2_rel}`](../../{p2_rel}) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).", "",
        "| Transcriptional Tier (`hg38 DEV`, Paired Identical `512-bp` Tiles) | Paired Tiles (`100-kb` Blocks) | Zero-Shot `R_pure` `NS` (`×10⁻³`) | Zero-Shot `R_pure` `M` (`×10⁻³`) | Paired `ΔGain (M − NS)` (`×10⁻³`, `z`) | Fitted `β_{R,NS}` → `β_{R,M}` (`Δβ_R`) | Excess Cross-State `D_JS` (`nats`, `z`) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ])
    for tk in ("Distal_Noncoding", "Silent_Genic", "Low_TPM_Genic", "Mid_TPM_Genic", "High_TPM_Genic", "High_TPM_Coding_Exon"):
        v = bt[tk]; pg, db, js = v["paired_zero_shot_delta_gain_M_minus_NS"], v["coupling_shift_delta_beta_R_M_minus_NS"], v["jensen_shannon_divergence"]
        lines.append(f"| `{tk}` | `{int(v['n_tiles']):,}` (`{int(v['n_blocks']):,}`) | `{_m3(v['NS']['zero_shot_R_pure_delta_ll'])}` | `{_m3(v['M']['zero_shot_R_pure_delta_ll'])}` | `{_m3(pg['estimate'])}` (`{_sg(pg['z_score'], 2)}`) | `{v['NS']['fitted_beta_R']:.2f} → {v['M']['fitted_beta_R']:.2f}` (`{_sg(db['estimate'], 3)}`) | `+{js['djs_excess_cross_minus_within_nats']:.4f}` (`{_sg(js['djs_excess_z'], 1)}`) |")

    lines.extend(["", "### `100-kb` Block-Clustered Difference-in-Differences (`DiD`) & Controls", "", "| Contrast | Per-Dyad Zero-Shot `DiD` (`×10⁻³`, `95%` CI) | `z` (`p`) | Equal-Tile `DiD` (`×10⁻³`, `z`) | `ΔΔβ_R` |", "|---|---:|---:|---:|---:|"])
    for dk, dv in did.items():
        pd, eq = dv["per_dyad_zero_shot_DiD"], dv["equal_tile_zero_shot_DiD"]
        lines.append(f"| `{dk}` | `{_m3(pd['estimate'])}` (`[{_sg(1e3*pd['ci95'][0], 2)}, {_sg(1e3*pd['ci95'][1], 2)}]`) | `{_sg(pd['z_score'], 2)}` (`{_pv(pd['p_value_two_sided'])}`) | `{_m3(eq['estimate'])}` (`{_sg(eq['z_score'], 2)}`) | `{_sg(dv['delta_beta_R_DiD'], 3)}` |")
    nd = bd["block_shift_null_ge100kb"]["null_DiD_High_minus_Noncoding"]; brb = bd["broken_unshifted_0bp_mitotic_oracle"]
    lines.append(f"| `>= 100 kb Block-Shift Null (High − NC)` | `{_m3(nd['estimate'])}` (`[{_sg(1e3*nd['ci95'][0], 2)}, {_sg(1e3*nd['ci95'][1], 2)}]`) | `{_sg(nd['z_score'], 2)}` (`{_pv(nd['p_value_two_sided'])}`) | — | — |")
    hi_t, ex_t, nc_t = bt["High_TPM_Genic"], bt["High_TPM_Coding_Exon"], bt["Distal_Noncoding"]
    lines.extend([
        "", f"- **Broken `0-bp` Unshifted Mitotic Oracle (`chr22`, `{brb['n_tiles']}` tiles):** Collapses zero-shot `R_pure` to `{_m3(brb['zero_shot_R_pure_delta_ll'])}` and rotates `R_2df` off-axis by `Δφ = {_sg(brb['r2df_phase_delta_from_pi_rad'], 3)}` rad (`oracle_caught = {brb['oracle_caught']}`).",
        f"- **Biophysical Interpretation:** Active interphase transcription does **not** erode intrinsic `10.3-bp` rotational coupling relative to silent/noncoding DNA (`NS` `{_m3(ex_t['NS']['zero_shot_R_pure_delta_ll'], 1)}`–`{_m3(hi_t['NS']['zero_shot_R_pure_delta_ll'], 1)}` vs `{_m3(nc_t['NS']['zero_shot_R_pure_delta_ll'], 1)}` noncoding). Instead, mitotic condensation produces a monotonic, transcription-dependent rotational attenuation (`{_m3(hi_t['paired_zero_shot_delta_gain_M_minus_NS']['estimate'], 1)}` to `{_m3(ex_t['paired_zero_shot_delta_gain_M_minus_NS']['estimate'], 1)}`, `Δβ_R = {_sg(hi_t['coupling_shift_delta_beta_R_M_minus_NS']['estimate'], 2)}` to `{_sg(ex_t['coupling_shift_delta_beta_R_M_minus_NS']['estimate'], 2)}`) specifically at actively transcribed genes and high-TPM coding exons.", "",
        "---", "", "## 4. Arm W2-C — `3'ss` / `5'ss` Physical Locking (C1) & Local Decoy Choice Gate (C2)", "",
        f"Visualized in panels `d`–`f` of committed `Stipulation-S1` plot [`{p2_rel}`](../../{p2_rel}) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).", "",
        f"- **Cohort Integrity:** `{int(cd['cohort_summary']['n_mane_expressed_internal_exons_ge154_gt500bp_tss_tes']):,}` constitutive `MANE_Select` expressed (`NS > 0`) internal `L ≥ 154 bp` coding exons (`> 500 bp` from TSS/TES); canonical dinucleotides verified at **`{100*cd['cohort_summary']['canonical_3ss_AG_frac']:.2f}%`** (`3'ss AG`) and **`{100*cd['cohort_summary']['canonical_5ss_GT_frac']:.2f}%`** (`5'ss GT`).",
        "- **Coarse `H4S47C` Translational Profiles:** Exon-versus-intron dyad occupancy across `[-140, +140]` bp is flat (`~1.0×`, unlike GC-biased MNase exon enrichment peaks), punctuated only by sharp local hydroxyl-radical cleavage spikes right at the invariant junction offsets (`+1 bp` at `3'ss`, `+6 bp` at `5'ss`, outside the `u ∈ [15, 135]` bp C1 window).", "",
        "### Test C1 — Sub-Turn `10.3-bp` Dyad Phase Locking (`u ∈ [15, 135]` bp, Sham-Subtracted)", "",
        "| Junction / State | Exons (Blocks) | Resultant `|C|` | `T²` (`p`) | Equiv. Gaussian `σ_eq` (bp) | `91`-Period Peak (bp) | `Disk-TOST (0.025)` `r_upper95` (`p_TOST`, Eq?) | Sham `|C|` (`p`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for ck in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"):
        v = c1[ck]; tt = v["disk_tost_0p025"]
        lines.append(f"| `{ck}` | `{int(v['n_exons']):,}` (`{int(v['n_blocks']):,}`) | `{v['resultant_C']:.4f}` | `{v['hotelling_t2']:.2f}` (`{_pv(v['p_value'])}`) | `{v['implied_total_jitter_sigma_bp']:.2f}` | `{v['period_scan_91']['peak_period_bp']:.2f}` (`{v['period_scan_91']['peak_resultant']:.4f}`) | `{tt['r_upper_95']:.4f}` (`{_pv(tt['p_tost'])}`, `{tt['equivalent_below_0p025']}`) | `{v['interior_sham_baseline_resultant_C']:.4f}` (`{_pv(v['interior_sham_baseline_p_value'])}`) |")

    lines.extend(["", "### Test C2 — Local Single-Octamer Splice-Decoy Choice Gate (`Δ = 3..25 bp`, Common `±4-bp` Union Hole)", "", "| Splice Site / Subset | Choice Sets (Blocks) | `‖θ_std‖` | `T²` (`p_2df`) | OOF `ΔLL` (`×10⁻³`, `z`) | `Disk-TOST (log 1.05)` `r_upper95` (`MDE_80`) |", "|---|---:|---:|---:|---:|---:|"])
    for sk in ("3ss", "5ss"):
        for sub_k, lbl in (("all_decoys_3_to_25bp", "All `3–25 bp`"), ("high_leverage_L_ge_1p2", "High-leverage `L ≥ 1.2`"), ("distant_block_null_ge100kb", "`≥ 100 kb` Null"), ("broken_unmasked_winner_oracle", "Broken Unmasked-Winner Oracle")):
            v = c2[sk][sub_k]; tt = v["disk_tost_log1p05"]
            lines.append(f"| `{sk}` — {lbl} | `{int(v['n_choice_sets']):,}` (`{int(v['n_blocks']):,}`) | `{v['theta_norm_std']:.4f}` | `{v['hotelling_t2']:.2f}` (`{_pv(v['p_value_2df'])}`) | `{_m3(v['oof_delta_ll_nats_per_set'])}` (`{_sg(v['oof_delta_ll_z'], 2)}`) | `{tt['r_upper_95']:.4f}` (`{tt['mde_80']:.4f}`) |")

    if v2 is not None: lines.extend(_v2_addendum_lines(v2))
    lines.extend(["", "---", "", "## 6. Claims-to-Artifacts Ledger & Mandatory `Stipulation-S1` Inspection (`AGENTS.md` Rule 11)", "", f"> **Action Requested from O.J.R. (`AGENTS.md` Rule 11):** Please visually inspect both committed `Stipulation-S1` PNG plots (`{p1_rel}` and `{p2_rel}`) alongside their regenerating scripts and JSON receipts.", "", "| Deliverable / Role | Repository Path | SHA256 Prefix (`16`-hex) | Size |", "|---|---|---|---|"])
    ledger = [
        ("Wave-2 Guarded Staging & Counterfactual Decomp", "investigations/latent_nucleosome/wave2_staging_and_decomp.py"),
        ("Arm W2-A Synonymous vs Protein Runner", "investigations/latent_nucleosome/run_wave2_arm_a_synonymous.py"),
        ("Arms W2-B & W2-C Override & Splice Gate Runner", "investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py"),
        ("Wave-3 WP1 Tightening & Additive Parity Runner", "investigations/latent_nucleosome/wave2_tightening_controls.py"),
        ("Wave-2 `Stipulation-S1` Plotter & Report Generator", "investigations/latent_nucleosome/plot_wave2_stipulation_s1.py"),
        ("Wave-2 Mathematical & Seal Unit Tests", "tests/test_lnc_wave2.py"),
        ("Wave-3 WP1 Tightening & Additive Unit Tests", "tests/test_lnc_w2_tightening_and_additive.py"),
        ("Wave-2 Staging Receipt JSON (Preserved Untouched)", "results/latent_nucleosome/wave2_staging_receipt.json"),
        ("Arm W2-A Synonymous Decomposition JSON (Preserved Untouched)", "results/latent_nucleosome/wave2_arm_a_synonymous_decomposition.json"),
        ("Arm W2-B Mitotic Override JSON (Preserved Untouched)", "results/latent_nucleosome/wave2_arm_b_mitotic_override.json"),
        ("Arm W2-C Splice Locking & Decoy Gate JSON (Preserved Untouched)", "results/latent_nucleosome/wave2_arm_c_splice_locking_gate.json"),
        ("Wave-3 WP1 Tightening Controls v2 JSON", "results/latent_nucleosome/masked_local/w2_tightening_v2.json"),
        ("**Stipulation-S1 Plot 1:** Arm W2-A Synonymous vs Protein", p1_rel),
        ("**Stipulation-S1 Plot 2:** Arm W2-B Mitotic Override & Arm W2-C Splice Gate", p2_rel),
    ]
    for role, rel in ledger:
        fp = REPO_ROOT / rel; sz = f"{fp.stat().st_size / 1024.0:.1f} KB" if fp.is_file() else "N/A"
        lines.append(f"| {role} | [`{rel}`](../../{rel}) | `{_sha16(fp)}` | `{sz}` |")
    check_path_allowed(out_md); out_md.parent.mkdir(parents=True, exist_ok=True); out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description="Render Wave-2 Stipulation-S1 PNG figures & optional report.")
    ap.add_argument("--staging-json", type=Path, default=STAGING_JSON); ap.add_argument("--arm-a-json", type=Path, default=ARM_A_JSON)
    ap.add_argument("--arm-b-json", type=Path, default=ARM_B_JSON); ap.add_argument("--arm-c-json", type=Path, default=ARM_C_JSON)
    ap.add_argument("--tight-json", type=Path, default=W2_TIGHT_JSON); ap.add_argument("--out-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--report-md", type=Path, default=REPORT_MD); ap.add_argument("--fig2-only", action="store_true"); ap.add_argument("--write-report", action="store_true")
    args = ap.parse_args()
    for p in (args.staging_json, args.arm_a_json, args.arm_b_json, args.arm_c_json, args.tight_json, args.out_dir, args.report_md): check_path_allowed(p)
    fs.setup(); rendered = []
    ad = json.loads(args.arm_a_json.read_text(encoding="utf-8")) if args.arm_a_json.is_file() else None
    v2 = json.loads(args.tight_json.read_text(encoding="utf-8")) if args.tight_json.is_file() else None
    if ad is not None and not args.fig2_only:
        out1 = args.out_dir / "stipulation_s1_lnc_wave2_synonymous_vs_protein.png"; plot_fig1_arm_a(ad, out1); rendered.append(str(out1))
    bd, cd = json.loads(args.arm_b_json.read_text(encoding="utf-8")), json.loads(args.arm_c_json.read_text(encoding="utf-8"))
    out2 = args.out_dir / "stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png"; plot_fig2_arms_bc(bd, cd, out2, v2=v2); rendered.append(str(out2))
    if args.write_report and ad is not None:
        write_wave2_report(json.loads(args.staging_json.read_text(encoding="utf-8")), ad, bd, cd, args.report_md, v2=v2); rendered.append(str(args.report_md))
    print("[plot_wave2_stipulation_s1] rendered:\n" + "\n".join(f"  {o}" for o in rendered))


if __name__ == "__main__": main()
