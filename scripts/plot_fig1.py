"""Figure 1 — the Corduroy pooling engine: matched local K-twins, calibration, runtime and dyad audit.

Deterministic. Every plotted value and every number printed on the canvas or in the legend is read
at run time from committed artefacts (no hand-typed results):

    results/corduroy_fig1_rust_bench.json                       Rust versus Python timing and parity
    investigations/k_twins_power/results/arms_dev.json          1:1 versus 1:K on identical events (development)
    investigations/k_twins_power/results/valdev_replication.json   same, frozen held-out validation chromosomes
    investigations/k_twins_power/results/null_calibration.json  real-genome null designs, window-offset correlation
    investigations/k_twins_power/results/oracle_fail_check.json naive per-event sign flips (must fail), repeats
    results/v2_all_splits_summary.json                          software versions compared, held-out test chromosomes
    results/sandbox_v07_null_and_power_audit.json               injected-signal power curves
    results/audit3_vault_dyads_qc.json                          dyad symmetry phase at 0, -1 and -2 bp

Two contrasts are kept strictly apart (panels d and e):
  * d: 1:1 versus 1:8 controls on the SAME events (only K changes) -- the clean K-twins effect;
  * e: software version 1 versus 2 on held-out test chromosomes, where K AND the number of
       event-control pairs change together -- drawn against the event-count expectation.

Run from the repository root:

    ~/micromamba/envs/chimera/bin/python scripts/plot_fig1.py
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Arc, Circle, FancyArrowPatch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle_phase as fs  # noqa: E402
from figstyle_phase import (AX, CTRL, FAIL, GRID, IN, INK, MAPFREE, MAPFREE_L, NAKED, OUT,  # noqa: E402
                            SMALL, TICK)

MM = fs.MM
STEM = "fig1_engine_ktwins"
KT = "investigations/k_twins_power/results/"
DIM = "#555555"
ONE = "#8A8A8A"          # 1:1 control baseline (neutral grey)
HERO = MAPFREE           # 1:8 K-twins / rank-12 engine (purple)

# display names for arms that can appear by name on the canvas (labels only; no results)
NAME = {
    "SBS7a": "SBS7a", "SBS7d": "SBS7d", "SBS7c": "SBS7c", "SBS17a": "SBS17a", "SBS17b": "SBS17b",
    "SBS1": "SBS1", "SBS18": "SBS18", "SBS5": "SBS5", "SBS40": "SBS40", "SBS12": "SBS12",
    "SBS4_LungNonPCAWG": "SBS4, lung", "SBS4_LiverICGC": "SBS4, liver",
    "PFV_Cellular_WT_hg38": "PFV integration", "MLV_K562_WT": "MLV integration",
    "HIV1_293T_WT": "HIV-1 integration",
    "UV_CPD_Cellular_GSE119249": "UV CPD, cells", "UV_CPD_GM12878_GSE98025": "UV CPD, GM12878",
    "cfDNA_Short_100_150_5pEnd": "cfDNA short 5′ ends", "cfDNA_Mono_160_175_Midpoint": "cfDNA mono midpoints",
    "1000G_Rare_AC2_5_nonCpG": "Germline rare non-CpG", "1000G_AC1_nonCpG": "Germline singleton non-CpG",
    "1000G_Rare_AC2_5_CpG": "Germline rare CpG", "1000G_AC1_CpG": "Germline singleton CpG",
    "1000G_Common_AF5pct_nonCpG": "Germline common non-CpG", "1000G_Common_AF5pct_CpG": "Germline common CpG",
}
# short tags for the version-comparison scatter (held-out test arm keys)
TAG_E = {"SBS7a": "SBS7a", "UV_CPD_Cell": "UV CPD, cells", "UV_CPD_GM12878_GSE98025": "UV CPD,\nGM12878",
         "SBS7d": "SBS7d"}


def norm_arm(k: str) -> str:
    """Germline arms are named after the chromosome used in each set; strip it so sets pair up."""
    return re.sub(r"^1000G_chr\d+_", "1000G_", k)


def ints(n: float) -> str:
    return f"{int(round(n)):,}"


def x_(v: float, nd: int = 2) -> str:
    return f"×{v:.{nd}f}"


def wilson(k: float, n: int, z: float = 1.959964) -> tuple[float, float]:
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


# --------------------------------------------------------------------------------------------
# data (read-only, asserted)
# --------------------------------------------------------------------------------------------
def collect() -> dict:
    D: dict = {}

    # ---- matched-K comparison on identical events ------------------------------------------
    sets = {"dev": fs.load(KT + "arms_dev.json"), "val": fs.load(KT + "valdev_replication.json")}
    arms: dict = {}
    for s, js in sets.items():
        assert "arms" in js and len(js["arms"]) >= 30, s
        for k, a in js["arms"].items():
            for key in ("by_K", "cluster_unit", "n_events_matched", "n_clusters", "d_min", "d_max", "mask_M_bp",
                        "match_mode"):
                assert key in a, (s, k, key)
            assert a["cluster_unit"] in ("donor_groups", "10kb_macroblocks"), a["cluster_unit"]
            assert set(a["by_K"]) == {"1", "2", "4", "8", "all"}, (s, k)
            for kk, b in a["by_K"].items():
                assert "rank12" in b["channels"]
                # the tabulated theory is exactly 2 / (1 + mean(1/K)) and its square root
                tv = 2.0 / (1.0 + b["mean_inv_K"])
                assert abs(b["theo_var_ratio_1_over_K"] - tv) < 2e-3, (s, k, kk)
                assert abs(b["theo_snr_gain_vs_1"] - math.sqrt(tv)) < 2e-3, (s, k, kk)
            r1, r8 = a["by_K"]["1"]["channels"]["rank12"], a["by_K"]["8"]["channels"]["rank12"]
            assert abs(r8["emp_snr_gain_vs_1"] - r8["snr_z_f0"] / r1["snr_z_f0"]) < 0.02, (s, k)
            assert abs(r8["emp_ci_width_ratio_vs_1"] - r8["phi_ci95_width_deg"] / r1["phi_ci95_width_deg"]) < 0.02
            arms.setdefault(norm_arm(k), {})[s] = a
    assert all(set(v) == {"dev", "val"} for v in arms.values()), "every arm must exist in both sets"
    D["arms"] = arms
    D["n_arms"] = len(arms)

    def r12(a, K):
        return a["by_K"][K]["channels"]["rank12"]

    D["r12"] = r12
    # arms whose signal passes the detection gate at BOTH control ratios on BOTH chromosome sets
    det = [k for k, v in arms.items()
           if all(r12(v[s], K)["passes_joint_A1_gate"] for s in ("dev", "val") for K in ("1", "8"))]
    assert 10 <= len(det) < len(arms)
    for k in det:
        assert k in NAME, f"no display name for detected arm {k}"
        assert len({arms[k][s]["cluster_unit"] for s in ("dev", "val")}) == 1
    D["det"] = det
    D["other"] = [k for k in arms if k not in det]
    grp = {"donor": [k for k in det if arms[k]["val"]["cluster_unit"] == "donor_groups"],
           "block": [k for k in det if arms[k]["val"]["cluster_unit"] == "10kb_macroblocks"]}
    assert grp["donor"] and grp["block"]
    D["grp"] = grp
    D["med"] = {g: {s: float(np.median([r12(arms[k][s], "8")["emp_snr_gain_vs_1"] for k in ks]))
                    for s in ("dev", "val")} for g, ks in grp.items()}
    D["med_theo"] = {g: float(np.median([arms[k]["val"]["by_K"]["8"]["theo_snr_gain_vs_1"] for k in ks]))
                     for g, ks in grp.items()}
    D["med_ci"] = {g: float(np.median([r12(arms[k]["val"], "8")["emp_ci_width_ratio_vs_1"] for k in ks]))
                   for g, ks in grp.items()}
    og = [r12(arms[k][s], "8")["emp_snr_gain_vs_1"] for k in D["other"] for s in ("dev", "val")]
    D["other_rng"] = (min(og), max(og))
    # control-band geometry shared by the detected arms
    geo = {(arms[k][s]["d_min"], arms[k][s]["d_max"]) for k in det for s in ("dev", "val")}
    assert len(geo) == 1, geo
    D["band"] = geo.pop()
    masks = sorted({arms[k][s]["mask_M_bp"] for k in arms for s in ("dev", "val")})
    D["mask"] = masks[0]
    assert all(arms[k][s]["match_mode"] == "3mer" for k in det for s in ("dev", "val"))
    D["keff_det"] = (min(arms[k][s]["by_K"]["8"]["K_eff_mean"] for k in det for s in ("dev", "val")),
                     max(arms[k][s]["by_K"]["8"]["K_eff_mean"] for k in det for s in ("dev", "val")))
    # event-level variance follows the theory for every arm, K and set
    dev_max = max(abs(r12(a[s], K)["emp_var_event_ratio_1_over_K"] - a[s]["by_K"][K]["theo_var_ratio_1_over_K"])
                  for a in arms.values() for s in ("dev", "val") for K in ("2", "4", "8", "all"))
    assert dev_max < 0.15, dev_max  # strongest-signal arms sit slightly below the curve
    D["var_dev_max"] = dev_max

    # ---- window-offset correlation and null calibration ------------------------------------
    nc = fs.load(KT + "null_calibration.json")
    oc = fs.load(KT + "oracle_fail_check.json")
    toc = nc["twin_overlap_correlation"]["M5"]
    assert len(toc["rho_complex_1_to_250"]) == 250
    assert abs(toc["rho_complex_1_to_250"][9] - toc["rho_at_lag10"]) < 1e-9
    assert abs(toc["rho_complex_1_to_250"][4] - toc["rho_at_lag5"]) < 1e-9
    D["rho"] = np.asarray(toc["rho_complex_1_to_250"], float)
    D["rho10"], D["rho_band"] = toc["rho_at_lag10"], toc["mean_abs_rho_200_to_500"]

    def cal(d, lab, fail=False):
        row = {"label": lab, "fail": fail}
        for K in ("1", "8"):
            b = d["by_K"][K] if "by_K" in d else d[K]
            n, p = b["n_reps"], b["reject_rate_pFWER_le_005"]
            assert abs(p * n - round(p * n)) < 1e-6, (lab, K)
            row[K] = (p, *wilson(round(p * n), n), n)
        assert row["1"][3] == row["8"][3]
        row["n"] = row["1"][3]
        return row

    ds, ck = nc["designs"], oc["checks"]
    for key in ("A1_macroblock_M5_200_500_200reps", "D2_spaced150_M5_200_1500_200reps",
                "D1_spaced150_M5_200_500_200reps", "B1_donor_D120_M5_200_500_200reps",
                "B2_donor_small_D25_M5_200_500_200reps", "E_oracle_fail_unmasked_ctrl_100reps"):
        assert key in ds, key
    for key in ("oracle_fail_overlapping_stride10_naive", "D1_spaced150_400reps", "oracle_fail_unmasked_highN_20reps"):
        assert key in ck, key
    for key in ("A1_macroblock_M5_200_500_200reps", "D2_spaced150_M5_200_1500_200reps",
                "D1_spaced150_M5_200_500_200reps"):
        assert ds[key]["meta"]["cluster_mode"] == "macroblock"
    assert ck["D1_spaced150_400reps"]["meta"]["cluster_mode"] == "macroblock"
    nd1 = ds["B1_donor_D120_M5_200_500_200reps"]["meta"]["n_donors"]
    nd2 = ds["B2_donor_small_D25_M5_200_500_200reps"]["meta"]["n_donors"]
    ev_lo = ds["E_oracle_fail_unmasked_ctrl_100reps"]["by_K"]["8"]["mean_n_per_rep"]
    ev_hi = ck["oracle_fail_unmasked_highN_20reps"]["by_K"]["8"]["mean_n_per_rep"]

    def kr(v):
        return f"{v / 1000:.0f}k"

    D["cal"] = [
        cal(ds["A1_macroblock_M5_200_500_200reps"], "Block flips, 200–500 bp band"),
        cal(ds["D2_spaced150_M5_200_1500_200reps"], "Block flips, 200–1,500 bp band"),
        cal(ds["D1_spaced150_M5_200_500_200reps"], "Block flips, twins ≥ 150 bp apart"),
        cal(ck["D1_spaced150_400reps"], "…same design, repeated"),
        cal(ds["B1_donor_D120_M5_200_500_200reps"], f"Donor flips, {nd1} donors"),
        cal(ds["B2_donor_small_D25_M5_200_500_200reps"], f"Donor flips, {nd2} donors"),
        cal(ds["E_oracle_fail_unmasked_ctrl_100reps"], f"Unmasked controls, {kr(ev_lo)} events"),
        cal(ck["oracle_fail_unmasked_highN_20reps"], f"Unmasked controls, {kr(ev_hi)} events"),
        cal(ck["oracle_fail_overlapping_stride10_naive"], "Overlapping events, per-event flips", fail=True),
    ]
    D["cal_main"] = D["cal"][0]
    D["cal_fail"] = D["cal"][-1]
    assert D["cal_fail"]["1"][0] > 0.3 and D["cal_fail"]["8"][0] > 0.3, "the naive design must reject falsely"
    assert D["cal_main"]["1"][0] <= 0.08 and D["cal_main"]["8"][0] <= 0.08
    good = [r[K][0] for r in D["cal"][:6] for K in ("1", "8")]
    D["cal_rng"] = (min(good), max(good))

    # ---- software versions on held-out test chromosomes ------------------------------------
    v = fs.load("v2_all_splits_summary.json")["vault_final_v1_vs_v2"]["arms_v1_vs_v2"]
    both, fb, keff = [], [], []
    for k, a in v.items():
        v2 = a["v2"]
        for key in ("n_a1_pairs", "K_eff_mean", "control_band_bp", "band_fallback_triggered", "ci95_width_deg",
                    "snr_z_f0", "phi_deg", "passes_joint_gate", "group"):
            assert key in v2, (k, key)
        keff.append((k, v2["K_eff_mean"], v2["band_fallback_triggered"]))
        if v2["band_fallback_triggered"]:
            fb.append(k)
        if a.get("v1"):
            v1 = a["v1"]
            assert abs(a["ci95_narrowing_v1_over_v2"] - v1["ci95_width_deg"] / v2["ci95_width_deg"]) < 0.02, k
            assert abs(a["snr_ratio_v2_over_v1"] - v2["snr_z_f0"] / v1["snr_z_f0"]) < 0.02, k
            both.append(dict(key=k, n1=v1["n_a1_pairs"], n2=v2["n_a1_pairs"], nar=a["ci95_narrowing_v1_over_v2"],
                             snr=a["snr_ratio_v2_over_v1"], phi=v2["phi_deg"], gate=bool(v2["passes_joint_gate"]),
                             naked=v2["group"].startswith("Naked")))
    assert len(both) >= 10 and fb
    bands = {tuple(a["v2"]["control_band_bp"]) for a in v.values()}
    prim = {tuple(v[k]["v2"]["control_band_bp"]) for k in v if not v[k]["v2"]["band_fallback_triggered"]}
    wide = {tuple(v[k]["v2"]["control_band_bp"]) for k in fb}
    assert len(prim) == 1 and len(wide) == 1 and bands == prim | wide
    D["band_prim"], D["band_wide"] = prim.pop(), wide.pop()
    assert D["band_prim"] == D["band"], "test-chromosome primary band must equal the matched-K band"
    D["test"] = dict(both=both, fb=fb, keff=keff, n=len(v))
    D["fb_k"] = (min(x[1] for x in keff if x[2]), max(x[1] for x in keff if x[2]))
    D["nar_rng"] = (min(b["nar"] for b in both), max(b["nar"] for b in both))
    D["n_within"] = sum(1 for b in both
                        if math.sqrt(b["n2"] / b["n1"]) * 0.97 <= b["nar"] <= math.sqrt(2 * b["n2"] / b["n1"]) * 1.03)
    D["uv"] = next(b for b in both if b["key"] == "UV_CPD_Cell")
    D["s7a"] = next(b for b in both if b["key"] == "SBS7a")
    assert D["s7a"]["nar"] == D["nar_rng"][1]

    # ---- injected-signal power ---------------------------------------------------------------
    pw = fs.load("sandbox_v07_null_and_power_audit.json")["A2_injected_10p3bp_power_curves"]
    amps = sorted(pw, key=lambda s: float(s.split("=")[1]))
    assert len(amps) == 3
    P = {}
    for a in amps:
        ns = sorted(int(k.split("=")[1]) for k in pw[a])
        assert ns[0] == 2000 and ns[-1] == 200000 and 5000 in ns
        P[float(a.split("=")[1])] = dict(N=ns, p=[pw[a][f"N={n}"]["power_p_le_005"] for n in ns],
                                         j=[pw[a][f"N={n}"]["power_joint_all4"] for n in ns])
    D["pw"] = P

    # ---- runtime and parity --------------------------------------------------------------------
    rb = fs.load("corduroy_fig1_rust_bench.json")
    assert len(rb["scales"]) == 3
    for sc in rb["scales"]:
        assert abs(sc["speedup_factor"] - sc["python_median_sec"] / sc["rust_median_sec"]) < 0.01
        assert len(sc["python_times_sec"]) == len(sc["rust_times_sec"]) == 3
        assert abs(sc["phi_diff_deg"] - abs(sc["py_phi_deg"] - sc["rs_phi_deg"])) < 1e-6
    D["rb"] = rb
    D["par"] = dict(proj=rb["proj_gls_exact_parity_max_diff"],
                    phi=max(sc["phi_diff_deg"] for sc in rb["scales"]),
                    z=max(abs(sc["py_z"] - sc["rs_z"]) for sc in rb["scales"]),
                    rnb=max(abs(sc["py_R_nb"] - sc["rs_R_nb"]) for sc in rb["scales"]),
                    rnb_rel=max(abs(sc["py_R_nb"] - sc["rs_R_nb"]) / sc["py_R_nb"] for sc in rb["scales"]))
    full = rb["full_5pillar_heldout_test_run"]
    for key in ("elapsed_sec", "peak_vmhwm_gb", "n_chroms"):
        assert key in full
    D["full"] = full
    D["sp"] = (min(sc["speedup_factor"] for sc in rb["scales"]), max(sc["speedup_factor"] for sc in rb["scales"]))

    # ---- dyad symmetry audit ------------------------------------------------------------------
    dq = fs.load("audit3_vault_dyads_qc.json")
    sym = dq["ww_ss_symmetry_phi_deg"]
    assert set(sym) == {"shift_0_raw", "shift_m1_adopted", "shift_m2_check"}
    D["sym"] = sym
    D["sym_step"] = (abs(fs.wrap_deg(sym["shift_m1_adopted"] - sym["shift_0_raw"])),
                     abs(fs.wrap_deg(sym["shift_m2_check"] - sym["shift_m1_adopted"])))
    assert abs(abs(sym["shift_m1_adopted"]) - 180) < 2 and abs(abs(sym["shift_0_raw"]) - 180) > 20
    D["n_dyads"] = dq["n_thinned_shiftm1_whole147_valid"]
    return D


# --------------------------------------------------------------------------------------------
# panels
# --------------------------------------------------------------------------------------------
def panel_a(ax, D) -> None:
    """Schematic in mm: event window, exclusion zone, control band with K twins, fallback band,
    variance bars (theory only), and the achieved K on held-out test chromosomes (data)."""
    W, H = ax.get_xlim()[1], ax.get_ylim()[1]
    dmin, dmax = D["band"]
    wide = D["band_wide"][1]
    cx, s = W / 2, 0.062  # mm per bp
    X = lambda bp: cx + bp * s  # noqa: E731
    yt, hh = H - 14.0, 4.6
    half = (len(fs.T147) - 1) // 2
    edge = (W / 2 - 1.5) / s
    ax.plot([X(-edge), X(edge)], [yt + hh / 2] * 2, color="#9A9A9A", lw=0.6, zorder=1)
    for sgn in (-1, 1):
        a, b = sorted((X(sgn * dmin), X(sgn * dmax)))
        ax.add_patch(Rectangle((a, yt), b - a, hh, fc=fs.mix(MAPFREE_L, "white", 0.35), ec="none", zorder=2))
        a2, b2 = sorted((X(sgn * dmax), X(sgn * edge)))
        ax.add_patch(Rectangle((a2, yt), b2 - a2, hh, fc="white", ec=MAPFREE_L, lw=0.5, hatch="////", zorder=2))
    # event window with its masked centre
    ax.add_patch(Rectangle((X(-half), yt - 0.5), 2 * half * s, hh + 1.0, fc=HERO, ec="none", zorder=3))
    ax.add_patch(Rectangle((X(-D["mask"]), yt - 0.5), 2 * D["mask"] * s, hh + 1.0, fc="white", ec="none", zorder=4))
    # K twins (illustrative positions) with identical trinucleotide glyphs
    K = 8
    offs = (-468, -402, -331, -238, 221, 287, 372, 451)
    assert len(offs) == K and all(dmin <= abs(o) <= dmax for o in offs)
    tri = ("#3B3B3B", "#B0B0B0", "#6E6E6E")

    def glyph(xc, y):
        for j, c in enumerate(tri):
            ax.add_patch(Rectangle((xc - 1.2 + j * 0.8, y), 0.72, 0.9, fc=c, ec="none", zorder=5))

    for o in offs:
        ax.add_patch(Rectangle((X(o) - 0.45, yt), 0.9, hh, fc=fs.mix(HERO, "white", 0.25), ec="none", zorder=3))
        glyph(X(o), yt + hh + 0.7)
    glyph(X(0), yt + hh + 1.2)
    top = yt + hh + 2.6
    ax.text(X(0), top + 2.6, f"event: {len(fs.T147)}-bp window", fontsize=SMALL, ha="center", va="bottom",
            color=HERO, fontweight="bold")
    ax.text(X(-(dmin + dmax) / 2), top, f"{K} twins, same trinucleotide", fontsize=SMALL, ha="center", va="bottom",
            color=INK)
    ax.text(X((dmin + dmax) / 2), top, f"control band, {dmin}–{dmax} bp", fontsize=SMALL, ha="center",
            va="bottom", color=INK)
    # under-track notes
    yb = yt - 1.6
    ax.plot([X(-dmin), X(-dmin), X(dmin), X(dmin)], [yb + 0.7, yb, yb, yb + 0.7], color="#777777", lw=0.5)
    ax.text(X(0), yb - 0.6, f"no controls within {dmin} bp", fontsize=SMALL, ha="center", va="top", color=DIM)
    for sgn, ha in ((-1, "left"), (1, "right")):
        ax.text(X(sgn * edge), yb - 0.6, f"fallback to {wide:,} bp", fontsize=SMALL, ha=ha, va="top", color=MAPFREE)

    # estimator and variance bars (theory, not data)
    y0 = 12.6
    ax.text(1.0, y0 + 5.4, "score = event − mean of its K twins", fontsize=SMALL, ha="left", va="center", color=INK)
    ax.text(1.0, y0 + 0.4, f"each window: mask centre ±{D['mask']:.0f} bp,\nGLS detrend, project on the\nrank-12 template",
            fontsize=SMALL, ha="left", va="center", color=DIM, linespacing=1.05)
    bx, u = 50.0, 10.0  # bar origin, mm per sigma^2
    ax.text(bx - 5.0, y0 + 5.4, "noise variance of the score", fontsize=SMALL, ha="left", va="center", color=INK)
    rows = (("1:1", 2.0, ONE, y0 + 2.7), (f"1:{K}", 1.0 + 1.0 / K, HERO, y0 + 0.3))
    for lab, val, col, y in rows:
        ax.add_patch(Rectangle((bx, y - 0.85), u * val, 1.7, fc=col, ec="none"))
        ax.text(bx - 0.8, y, lab, fontsize=SMALL, ha="right", va="center", color=col, fontweight="bold")
        ax.text(bx + u * val + 0.8, y, f"{val:g}σ²", fontsize=SMALL, ha="left", va="center", color=col)
    ax.plot([bx + u] * 2, [y0 - 1.0, y0 + 4.0], color=INK, lw=0.6, ls=(0, (2, 1.5)), zorder=5)
    ax.text(bx - 5.0, y0 - 2.5, "dashed: σ² floor (K → ∞), gain ≤ √2", fontsize=SMALL, ha="left", va="center",
            color=DIM)

    # achieved K on held-out test chromosomes (data): one dot per arm
    ks = D["test"]["keff"]
    lo, hi = 4.0, 8.0
    assert all(lo <= k[1] <= hi for k in ks)
    xa, xb, yk = 31.0, W - 3.0, 3.3
    KX = lambda k: xa + (k - lo) / (hi - lo) * (xb - xa)  # noqa: E731
    ax.plot([xa, xb], [yk, yk], color=INK, lw=0.6)
    for t in range(int(lo), int(hi) + 1):
        ax.plot([KX(t)] * 2, [yk, yk - 0.7], color=INK, lw=0.6)
        ax.text(KX(t), yk - 1.0, f"{t}", fontsize=TICK, ha="center", va="top")
    rng = np.random.default_rng(7)
    for _, k, f in sorted(ks, key=lambda t: t[1]):
        ax.plot(KX(k), yk + 1.2 + rng.uniform(-0.45, 0.45), "o", ms=2.6, mfc="white" if f else HERO,
                mec=HERO, mew=0.7, alpha=1.0 if f else 0.75, zorder=3)
    ax.text(1.0, yk + 0.6, "twins found per event,\ntest chromosomes", fontsize=SMALL, ha="left", va="center",
            color=INK, linespacing=1.05)
    ax.text(KX(D["fb_k"][0]) - 1.0, yk + 2.6, f"open: fallback band ({len(D['test']['fb'])} arms)", fontsize=SMALL,
            ha="left", va="bottom", color=MAPFREE)


def panel_b(ax, D) -> None:
    """Correlation of the complex score between two windows as a function of their offset."""
    rho = D["rho"]
    lag = np.arange(1, len(rho) + 1)
    dmin = D["band"][0]
    ax.axvspan(dmin, 262, color=fs.mix(MAPFREE_L, "white", 0.35), lw=0, zorder=0)
    ax.axhline(0, color=INK, lw=0.5, zorder=1)
    ax.plot(lag, rho, color=HERO, lw=0.8, zorder=3)
    ax.set_xlim(0, 262)
    ax.set_ylim(-1.05, 1.05)
    ax.set_xticks([0, 100, 200])
    ax.set_yticks([-1, 0, 1])
    ax.set_yticklabels(["−1", "0", "1"])
    ax.set_xlabel("Offset between windows (bp)")
    ax.set_ylabel("Score correlation (ρ)", labelpad=0)
    ax.annotate(f"ρ = {D['rho10']:.2f}\nat 10 bp", xy=(10, D["rho10"]), xytext=(60, 0.80), fontsize=SMALL,
                ha="left", va="center", linespacing=1.05,
                arrowprops=dict(arrowstyle="-", lw=0.4, color=DIM, shrinkA=1, shrinkB=1))
    ax.text(258, -0.60, f"band:\nmean |ρ|\n= {D['rho_band']:.2f}", fontsize=SMALL, ha="right", va="center",
            color=MAPFREE, linespacing=1.05)
    half = len(fs.T147)
    ax.plot([half, half], [-1.05, -0.80], color=DIM, lw=0.5)
    ax.text(half - 4, -0.93, f"{half} bp", fontsize=SMALL, ha="right", va="center", color=DIM)


def panel_c(ax, D) -> None:
    """Variance shrinkage: event level follows the theory; cluster level depends on the cluster unit."""
    arms, r12 = D["arms"], D["r12"]
    xs = np.linspace(1, 9.5, 200)
    for a in arms.values():
        for s in ("dev", "val"):
            pts = sorted((1.0 / a[s]["by_K"][K]["mean_inv_K"], r12(a[s], K)["emp_var_event_ratio_1_over_K"])
                         for K in ("1", "2", "4", "8"))
            ax.plot(*zip(*pts), color=HERO, lw=0.45, alpha=0.30, zorder=3, solid_joinstyle="round")
    ax.plot(xs, 2.0 / (1.0 + 1.0 / xs), color=INK, lw=0.9, ls=(0, (3, 1.5)), zorder=4)
    ax.axhline(2.0, color="#777777", lw=0.5, zorder=1)
    xmax = 0.0
    for a in arms.values():
        for s in ("dev", "val"):
            donor = a[s]["cluster_unit"] == "donor_groups"
            xk, yk = 1.0 / a[s]["by_K"]["8"]["mean_inv_K"], r12(a[s], "8")["emp_var_cluster_ratio_1_over_K"]
            xmax = max(xmax, xk)
            assert 0.9 < yk < 2.0, yk
            ax.plot(xk, yk, "s" if donor else "o", ms=2.6, mfc="white" if donor else fs.mix(HERO, "white", 0.2),
                    mec=ONE if donor else HERO, mew=0.6, zorder=5 if donor else 6, alpha=0.9)
    assert xmax < 7.4, xmax
    ax.set_xlim(0.8, 7.4)
    ax.set_ylim(0.62, 2.08)
    ax.set_xticks([1, 3, 5, 7])
    ax.set_yticks([1.0, 1.5, 2.0])
    ax.set_yticklabels(["1", "1.5", "2"])
    ax.spines["left"].set_bounds(0.9, 2.08)
    ax.set_xlabel("Effective twins per event")
    ax.set_ylabel("Variance, 1:1 ÷ 1:K", labelpad=1, y=0.58)
    ax.text(0.95, 2.02, "ceiling 2 (K → ∞)", fontsize=SMALL, ha="left", va="bottom", color=DIM)
    for yk, mk, lab, mfc, mec in ((0.82, "o", "1:8, per 10-kb block", fs.mix(HERO, "white", 0.2), HERO),
                                  (0.68, "s", "1:8, per donor", "white", ONE)):
        ax.plot(2.05, yk, mk, ms=2.6, mfc=mfc, mec=mec, mew=0.6)
        ax.text(2.3, yk, lab, fontsize=SMALL, ha="left", va="center", color=INK)
    ax.annotate("2K/(K + 1)", xy=(2.0, 4.0 / 3.0), xytext=(1.0, 1.72), fontsize=SMALL, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, color=DIM, shrinkA=1, shrinkB=1))


def panel_d(axL, axR, D) -> dict:
    """Head-to-head on identical events: SNR gain (left) and phase CI width (right)."""
    arms, r12, grp = D["arms"], D["r12"], D["grp"]
    pitch, head = 1.0, 1.25
    ys, y = {}, 0.0
    heads = {}
    for g in ("block", "donor"):
        heads[g] = y
        y -= head
        for k in sorted(grp[g], key=lambda k: -r12(arms[k]["val"], "8")["emp_snr_gain_vs_1"]):
            ys[k] = y
            y -= pitch
        y -= 0.25
    y_sep = y + 0.35
    y_strip = (y - 0.35, y - 3.0)
    y_bot = y_strip[1] - 0.45
    y_top = 0.75
    lo, hi = 0.88, 1.70
    for ax in (axL, axR):
        ax.set_ylim(y_bot, y_top)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
    # reference lines
    axL.axvline(1.0, color=INK, lw=0.6, zorder=1)
    axL.plot([math.sqrt(2.0)] * 2, [y_bot, 0.3], color=HERO, lw=0.6, ls=(0, (3, 1.5)), zorder=1)
    axL.text(math.sqrt(2.0) + 0.012, -0.12, "√2 ceiling", fontsize=SMALL, color=HERO, ha="left", va="center")
    for g in ("block", "donor"):
        yy = [ys[k] for k in grp[g]]
        for ax in (axL, axR):
            ax.axhspan(min(yy) - 0.5, max(yy) + 0.5, color="#F6F4F9" if g == "block" else "#F5F5F5", lw=0, zorder=0)
        name = "Clustered by 10-kb block" if g == "block" else "Clustered by donor"
        axL.text(lo - 0.005, heads[g] - 0.12, name, fontsize=SMALL, style="italic", ha="right", va="center",
                 color=INK, clip_on=False)
        yh = heads[g] - 0.12 if g == "donor" else heads[g] - 0.12
        axL.text(1.012, yh, f"median {x_(D['med'][g]['val'])}", fontsize=SMALL, ha="left", va="center",
                 color=DIM)
        axR.text(1.6, yh, f"median {x_(D['med_ci'][g])}", fontsize=SMALL, ha="left", va="center", color=DIM)
    for k, yk in ys.items():
        a = arms[k]
        col = fs.phase_color(r12(a["val"], "8")["phi_pred_deg"])
        gd, gv = (r12(a[s], "8")["emp_snr_gain_vs_1"] for s in ("dev", "val"))
        assert lo < gd < hi and lo < gv < hi, (k, gd, gv)
        th = a["val"]["by_K"]["8"]["theo_snr_gain_vs_1"]
        axL.plot([th, th], [yk - 0.40, yk + 0.40], color=HERO, lw=1.3, solid_capstyle="butt", zorder=2)
        axL.plot([gd, gv], [yk, yk], color=fs.mix(col, "white", 0.45), lw=0.8, zorder=3)
        axL.plot(gd, yk, "o", ms=2.9, mfc="white", mec=col, mew=0.8, zorder=4)
        axL.plot(gv, yk, "o", ms=3.7, mfc=col, mec=col, mew=0.6, zorder=5)
        axL.text(lo - 0.005, yk, NAME[k], fontsize=TICK, ha="right", va="center", clip_on=False)
        # phase CI width on validation chromosomes
        w1, w8 = r12(a["val"], "1")["phi_ci95_width_deg"], r12(a["val"], "8")["phi_ci95_width_deg"]
        assert 1.6 < w8 < 62 and 1.6 < w1 < 62
        axR.plot([w1, w8], [yk, yk], color=fs.mix(col, "white", 0.35), lw=0.9, zorder=3)
        axR.plot(w1, yk, "o", ms=2.9, mfc="white", mec=ONE, mew=0.8, zorder=4)
        axR.plot(w8, yk, "o", ms=3.7, mfc=col, mec=col, mew=0.6, zorder=5)
        axR.text(1.03, yk, x_(r12(a["val"], "8")["emp_ci_width_ratio_vs_1"]), transform=axR.get_yaxis_transform(),
                 fontsize=SMALL, ha="left", va="center", color=DIM, clip_on=False)
    # strip: all arms without a detected signal (noise ratios), both sets
    axL.plot([-0.9, 1.0], [y_sep] * 2, color="#999999", lw=0.5, transform=axL.get_yaxis_transform(), clip_on=False)
    axR.axhline(y_sep, color="#999999", lw=0.5)
    rng = np.random.default_rng(11)
    n_lo = n_hi = 0
    for k in D["other"]:
        for s in ("dev", "val"):
            g = r12(arms[k][s], "8")["emp_snr_gain_vs_1"]
            yj = rng.uniform(y_strip[1] + 0.25, y_strip[0] - 0.25)
            if g < lo:
                n_lo += 1
                continue
            if g > hi:
                n_hi += 1
                continue
            axL.plot(g, yj, "o", ms=2.7, mfc=CTRL if s == "val" else "white", mec=NAKED, mew=0.6, zorder=3)
    ymid = float(np.mean(y_strip))
    axL.text(lo - 0.005, ymid, f"Other {len(D['other'])} arms:\nno signal detected\nat both ratios", fontsize=SMALL,
             style="italic", ha="right", va="center", color=DIM, linespacing=1.05, clip_on=False)
    axR.text(0.03, (ymid - y_bot) / (y_top - y_bot),
             f"off this scale:\n{n_lo} below (to {x_(D['other_rng'][0])}),\n{n_hi} above (to {x_(D['other_rng'][1])})",
             transform=axR.transAxes, fontsize=SMALL, ha="left", va="center", color=DIM, linespacing=1.1)
    axL.set_xlim(lo, hi)
    axL.set_xticks([1.0, 1.2, 1.4, 1.6])
    axL.set_xticklabels(["1", "1.2", "1.4", "1.6"])
    axL.set_xlabel("Signal-to-noise, 1:8 ÷ 1:1")
    axR.set_xscale("log")
    axR.set_xlim(1.5, 62)
    axR.set_xticks([2, 5, 10, 20, 50])
    axR.set_xticklabels(["2", "5", "10", "20", "50"])
    axR.minorticks_off()
    axR.set_xlabel("Phase 95% CI width (°)")
    # marker key (top of the right-hand axis)
    return dict(n_lo=n_lo, n_hi=n_hi)


def panel_e(ax, D) -> None:
    """Software versions on held-out test chromosomes: CI narrowing against the change in event count."""
    both = D["test"]["both"]
    xs = np.geomspace(0.5, 14, 100)
    ax.fill_between(xs, np.sqrt(xs), np.sqrt(2 * xs), color=fs.mix(MAPFREE_L, "white", 0.35), lw=0, zorder=1)
    ax.plot(xs, np.sqrt(xs), color=INK, lw=0.8, zorder=2)
    ax.plot(xs, np.sqrt(2 * xs), color=HERO, lw=0.7, ls=(0, (3, 1.5)), zorder=2)
    ax.plot([1.0, 1.0], [0.44, 4.6], color="#999999", lw=0.5, zorder=0)
    ax.axhline(1.0, color="#999999", lw=0.5, zorder=0)
    for b in both:
        r = b["n2"] / b["n1"]
        assert 0.5 < r < 14 and 0.6 < b["nar"] < 8
        if b["naked"]:
            ax.plot(r, b["nar"], "o", ms=3.4, mfc="white", mec=NAKED, mew=0.8, zorder=4)
        else:
            ax.plot(r, b["nar"], "o", ms=3.8, mfc=fs.phase_color(b["phi"]), mec="white", mew=0.4, zorder=5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.5, 14)
    ax.set_ylim(0.44, 10.0)
    ax.set_xticks([0.5, 1, 2, 5, 10])
    ax.set_xticklabels(["0.5", "1", "2", "5", "10"])
    ax.set_yticks([1, 2, 4, 8])
    ax.set_yticklabels(["1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_xlabel("Event–control pairs, new ÷ old version")
    ax.set_ylabel("Phase CI narrowing (×)", labelpad=1)
    s7, uv = D["s7a"], D["uv"]
    ax.annotate(f"SBS7a {x_(s7['nar'])}\n{ints(s7['n1'])} → {ints(s7['n2'])}",
                xy=(s7["n2"] / s7["n1"], s7["nar"]), xytext=(13.3, 7.3), fontsize=SMALL, ha="right", va="center",
                linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.4, color=DIM, shrinkA=1, shrinkB=2,
                                                  relpos=(0.85, 0.0)))
    ax.annotate(f"UV CPD {x_(uv['nar'])}\n{ints(uv['n1'])} → {ints(uv['n2'])}",
                xy=(uv["n2"] / uv["n1"], uv["nar"]), xytext=(0.56, 7.3), fontsize=SMALL, ha="left", va="center",
                linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.4, color=DIM, shrinkA=1, shrinkB=2,
                                                  relpos=(1.0, 0.2)))
    kx = 1.75
    ax.plot([kx, kx * 1.35], [0.80, 0.80], color=INK, lw=0.8)
    ax.text(kx * 1.45, 0.80, "event count alone, √ratio", fontsize=SMALL, ha="left", va="center", color=INK)
    ax.plot([kx, kx * 1.35], [0.635, 0.635], color=HERO, lw=0.7, ls=(0, (3, 1.5)))
    ax.text(kx * 1.45, 0.635, "with K-twins ceiling, ×√2", fontsize=SMALL, ha="left", va="center", color=HERO)
    ax.plot(kx * 1.16, 0.505, "o", ms=3.2, mfc="white", mec=NAKED, mew=0.8)
    ax.text(kx * 1.45, 0.505, "naked-DNA controls", fontsize=SMALL, ha="left", va="center", color=DIM)


def panel_f(ax, D) -> None:
    """False-positive rate at alpha = 0.05 across null designs (Wilson 95% intervals)."""
    rows = D["cal"]
    n = len(rows)
    ax.axvline(5.0, color=INK, lw=0.6, zorder=1)
    for i, r in enumerate(rows):
        y = n - 1 - i
        if r["fail"]:
            ax.axhspan(y - 0.5, y + 0.5, color=fs.mix(FAIL, "white", 0.90), lw=0, zorder=0)
        for K, dy in (("1", 0.17), ("8", -0.17)):
            p, lo, hi, _ = r[K]
            assert lo * 100 > 0.8 and hi * 100 < 85, (r["label"], lo, hi)
            col = FAIL if r["fail"] else (ONE if K == "1" else HERO)
            ax.plot([lo * 100, hi * 100], [y + dy] * 2, color=col, lw=0.8, solid_capstyle="butt", zorder=3)
            ax.plot(p * 100, y + dy, "o", ms=3.0, mfc="white" if K == "1" else col, mec=col, mew=0.8, zorder=4)
        ax.text(-0.04, y, r["label"], transform=ax.get_yaxis_transform(), fontsize=TICK, ha="right", va="center",
                color=FAIL if r["fail"] else INK, fontweight="bold" if r["fail"] else "normal")
        ax.text(1.03, y, f"{r['n']}", transform=ax.get_yaxis_transform(), fontsize=SMALL, ha="left", va="center",
                color=DIM)
    yh = n + 0.05
    ax.text(1.03, yh, "runs", transform=ax.get_yaxis_transform(), fontsize=SMALL, ha="left", va="center", color=DIM)
    f = D["cal_fail"]
    ax.text(f["1"][1] * 100 * 0.90, 0, f"{f['1'][0] * 100:.0f}%, {f['8'][0] * 100:.0f}%", fontsize=SMALL,
            ha="right", va="center", color=FAIL, fontweight="bold", zorder=5,
            bbox=dict(fc=fs.mix(FAIL, "white", 0.90), ec="none", pad=0.4))
    ax.set_xscale("log")
    ax.set_xlim(0.8, 85)
    ax.set_xticks([1, 5, 20, 80])
    ax.set_xticklabels(["1", "5", "20", "80"])
    ax.minorticks_off()
    ax.set_ylim(-0.6, n + 0.45)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("False-positive rate (%)")
    tr = ax.get_yaxis_transform()
    ax.plot(-0.62, yh, "o", ms=3.0, mfc="white", mec=ONE, mew=0.8, transform=tr, clip_on=False)
    ax.text(-0.56, yh, "1:1", transform=tr, fontsize=SMALL, ha="left", va="center", color=ONE)
    ax.plot(-0.30, yh, "o", ms=3.0, mfc=HERO, mec=HERO, mew=0.8, transform=tr, clip_on=False)
    ax.text(-0.24, yh, "1:8", transform=tr, fontsize=SMALL, ha="left", va="center", color=HERO)
    ax.text(5.0, yh, "5%", fontsize=SMALL, ha="center", va="center", color=INK,
            bbox=dict(fc="white", ec="none", pad=0.6))


def panel_g(ax, D) -> None:
    """Injected-signal power against the number of pooled events."""
    P = D["pw"]
    amps = sorted(P)
    shades = {amps[0]: fs.mix(HERO, "white", 0.60), amps[1]: fs.mix(HERO, "white", 0.30), amps[2]: HERO}
    ax.axvspan(1500, 5000, color="#F1F1F1", lw=0, zorder=0)
    ax.axvline(5000, color=INK, lw=0.6, ls=(0, (2, 1.5)), zorder=1)
    for a in amps:
        d = P[a]
        ax.plot(d["N"], d["j"], color=shades[a], lw=0.8, ls=(0, (2, 1.2)), zorder=2)
        ax.plot(d["N"], d["p"], "-o", color=shades[a], lw=1.2, ms=2.6, mfc=shades[a], mec="white", mew=0.3, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(1500, 260000)
    ax.set_ylim(0, 1.04)
    ax.set_xticks([2000, 5000, 20000, 200000])
    ax.set_xticklabels(["2,000", "5,000", "20,000", "200,000"])
    ax.minorticks_off()
    ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Pooled events (N)")
    ax.set_ylabel("Detection power", labelpad=1)
    lab_at = {amps[2]: (2250, 0.93), amps[1]: (11500, 0.62), amps[0]: (60000, 0.42)}
    for a in amps:
        x, y = lab_at[a]
        ax.text(x, y, f"{a * 100:.0f}%", fontsize=SMALL, color=fs.mix(shades[a], INK, 0.25), fontweight="bold",
                ha="left", va="center")
    ax.plot([52000, 80000], [0.10, 0.10], color=DIM, lw=0.8, ls=(0, (2, 1.2)))
    ax.text(90000, 0.10, "all criteria", fontsize=SMALL, ha="left", va="center", color=DIM)


def panel_h(ax, axT, D) -> None:
    """Runtime (log-log) with repeat timings, and a step-by-step agreement ledger."""
    sc = D["rb"]["scales"]
    n = [s["n_events_input"] for s in sc]
    for key, col, lab in (("python", ONE, "Python"), ("rust", HERO, "Rust")):
        med = [s[f"{key}_median_sec"] for s in sc]
        ax.plot(n, med, "-", color=col, lw=1.2, zorder=3)
        for s in sc:
            ax.plot([s["n_events_input"]] * 3, s[f"{key}_times_sec"], "o", ms=2.4, mfc="white", mec=col, mew=0.6,
                    zorder=4)
        ax.text(n[-1] * 1.12, med[-1], lab, fontsize=SMALL, color=col, fontweight="bold", ha="left", va="center")
    for s in sc:
        ym = math.sqrt(s["python_median_sec"] * s["rust_median_sec"])
        ax.text(s["n_events_input"] * 1.10, ym * 0.60 if s is not sc[-1] else ym * 0.38, x_(s["speedup_factor"]),
                fontsize=SMALL, ha="left", va="center", color=INK, fontweight="bold")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1400, 62000)
    ax.set_ylim(0.045, 1.6)
    ax.set_xticks(n)
    ax.set_xticklabels([f"{round(v / 1000)}k" for v in n])
    ax.set_yticks([0.1, 1])
    ax.set_yticklabels(["0.1", "1"])
    ax.minorticks_off()
    ax.set_xlabel("Events scored")
    ax.set_ylabel("Run time (s)", labelpad=0)
    # agreement ledger (mm coordinates)
    W, H = axT.get_xlim()[1], axT.get_ylim()[1]
    par, full = D["par"], D["full"]
    assert par["proj"] == 0.0
    rows = (("Projection step", "identical", True),
            ("Phase", f"≤ {par['phi']:.2f}°", False),
            ("z-score", f"≤ {par['z']:.3f}", False),
            ("Narrowband ratio", f"≤ {par['rnb']:.2f} ({par['rnb_rel'] * 100:.1f}%)", False))
    y = H - 1.5
    axT.text(0.0, y, "Rust − Python, largest gap", fontsize=SMALL, ha="left", va="center", color=DIM,
             style="italic")
    for lab, val, exact in rows:
        y -= 3.3
        axT.add_patch(Rectangle((0.0, y - 0.8), 1.6, 1.6, fc=HERO if exact else "white", ec=HERO, lw=0.7))
        axT.text(2.6, y, lab, fontsize=SMALL, ha="left", va="center")
        axT.text(W, y, val, fontsize=SMALL, ha="right", va="center", fontweight="bold" if exact else "normal")
    y -= 2.4
    axT.plot([0, W], [y, y], color=fs.RULE, lw=0.5)
    axT.text(0.0, y - 3.2, f"Whole held-out test run\n({full['n_chroms']} chromosomes): {full['elapsed_sec']:.0f} s,\n"
                           f"{full['peak_vmhwm_gb']:.2f} GB peak memory", fontsize=SMALL, ha="left", va="center",
             linespacing=1.1)


def panel_i(ax, D) -> None:
    """Phase dial of the dyad symmetry audit (mm coordinates)."""
    W, H = ax.get_xlim()[1], ax.get_ylim()[1]
    R = 8.0
    cx, cy = W - R - 4.2, H / 2 + 1.8
    ax.add_patch(Circle((cx, cy), R, fc="white", ec="#888888", lw=0.6))
    for deg in range(0, 360, 30):
        a = math.radians(deg)
        ax.plot([cx + (R - 0.7) * math.cos(a), cx + R * math.cos(a)],
                [cy + (R - 0.7) * math.sin(a), cy + R * math.sin(a)], color="#888888", lw=0.4)
    ax.plot([cx - R, cx + R], [cy, cy], color=GRID, lw=0.6, zorder=1)
    ax.text(cx + R + 0.7, cy, "0°", fontsize=SMALL, ha="left", va="center", color=OUT, fontweight="bold")
    sym = D["sym"]
    assert 90 < sym["shift_0_raw"] < 180 and -180 < sym["shift_m2_check"] < -90
    for key, col, lw in (("shift_0_raw", NAKED, 0.8), ("shift_m2_check", NAKED, 0.8), ("shift_m1_adopted", IN, 1.4)):
        a = math.radians(sym[key])
        ax.add_patch(FancyArrowPatch((cx, cy), (cx + (R - 0.4) * math.cos(a), cy + (R - 0.4) * math.sin(a)),
                                     arrowstyle="-|>", mutation_scale=6, lw=lw, color=col, zorder=4,
                                     shrinkA=0, shrinkB=0))
    xl = cx - R - 1.0
    ax.text(xl, cy + R * 0.78, f"as published\n{fs.sg(sym['shift_0_raw'], 1)}", fontsize=SMALL, ha="right",
            va="center", color=DIM, linespacing=1.05)
    ax.text(xl, cy, f"−1 bp\n{fs.sg(sym['shift_m1_adopted'], 1)}", fontsize=SMALL, ha="right", va="center",
            color=IN, fontweight="bold", linespacing=1.05)
    ax.text(xl, cy - R * 0.78, f"−2 bp\n{fs.sg(sym['shift_m2_check'], 1)}", fontsize=SMALL, ha="right", va="center",
            color=DIM, linespacing=1.05)
    a0, a1 = sym["shift_0_raw"], sym["shift_0_raw"] + D["sym_step"][0]
    ax.add_patch(Arc((cx, cy), 2 * (R - 3.4), 2 * (R - 3.4), theta1=a0, theta2=a1, color=INK, lw=0.6))
    ax.text(W / 2 - 1.5, 0.3, f"symmetric only at 0° or ±180°;\n1 bp turns the phase by {D['sym_step'][0]:.0f}°",
            fontsize=SMALL, ha="center", va="bottom", color=DIM, linespacing=1.05)


# --------------------------------------------------------------------------------------------
# legend
# --------------------------------------------------------------------------------------------
def legend_text(D, dinfo=None) -> tuple[str, list[str]]:
    dmin, dmax = D["band"]
    wide = D["band_wide"][1]
    t, sym = D["test"], D["sym"]
    f = D["cal_fail"]
    P = D["pw"]
    amps = sorted(P)
    i5 = P[amps[0]]["N"].index(5000)
    n_hi = next(n for n, p in zip(P[amps[0]]["N"], P[amps[0]]["p"]) if p >= 0.9)
    uv = D["uv"]
    assert P[amps[2]]["p"][i5] >= 0.9 > P[amps[1]]["p"][i5]
    title = ("Fig. 1 | Matched local controls, calibrated nulls and a dyad symmetry check for pooled detection of "
             "nucleosome phasing.")
    c_lo, c_hi = D["cal_rng"]
    body = [
        "Corduroy pools thousands of events and compares each with up to K nearby sequence-matched controls "
        "(K-twins).",
        f"a) Schematic. Each event window is scored against K windows on the same trinucleotide {dmin}–{dmax} bp "
        f"away ({dmin}–{wide:,} bp when too few exist); averaging K controls cuts noise variance from 2σ² towards "
        f"σ², a signal-to-noise gain of at most √2. Dots: twins found per event in {t['n']} arms on frozen "
        f"held-out test chromosomes (open: {len(t['fb'])} arms using the wider band).",
        f"b) Scores of overlapping windows are correlated (ρ = {D['rho10']:.2f} at 10 bp) but nearly independent "
        f"in the control band (mean |ρ| = {D['rho_band']:.2f}).",
        "c) Noise variance at 1:1 divided by 1:K: per event, every arm tracks theory (thin lines against the "
        "dashed curve), but after averaging within clusters at 1:8 (markers) donor clusters gain less, as "
        "between-donor differences dominate.",
        f"d) Same events with 1:8 and 1:1 controls for the {len(D['det'])} arms detected at both ratios (filled, "
        f"frozen held-out validation chromosomes; open, development; tick, theoretical gain; vermilion, "
        f"minor groove out; blue, in), and phase confidence-interval widths on validation chromosomes (open "
        f"grey, 1:1). Block-clustered arms mostly reach theory; donor-clustered arms gain little "
        f"(median {x_(D['med']['donor']['val'])}).",
        f"e) Software versions on test chromosomes differ in K and in the number of event–control pairs: "
        f"intervals narrowed {x_(D['nar_rng'][0])} to {x_(D['nar_rng'][1])}, in {D['n_within']} of "
        f"{len(t['both'])} arms between event count alone (solid) and the added K-twins ceiling (dashed); "
        f"UV CPD's {x_(uv['snr'])} signal-to-noise rise used {uv['n2'] / uv['n1']:.1f} times more pairs.",
        f"f) False positives on real-genome null events (95% intervals). Shared controls break one-to-one "
        f"event–control symmetry, so whole 10-kb blocks or donors are sign-flipped ({c_lo * 100:.0f}% to "
        f"{c_hi * 100:.0f}% across designs); flipping overlapping events singly rejects "
        f"{f['1'][0] * 100:.0f}% (1:1) and {f['8'][0] * 100:.0f}% (1:8).",
        f"g) Power to detect a simulated 10.3-bp modulation of the event rate (solid, p ≤ 0.05; dashed, all four "
        f"detection criteria): at 5,000 events only a {amps[2] * 100:.0f}% modulation is reliably found "
        f"({P[amps[2]]['p'][i5] * 100:.0f}%) and {amps[0] * 100:.0f}% needs about {n_hi:,}, so single "
        f"nucleosomes cannot be called.",
        f"h) Rust is {x_(D['sp'][0])} to {x_(D['sp'][1])} faster than the Python implementation (medians of "
        f"three timings); the projection step is numerically identical and end-to-end outputs agree closely, "
        f"not exactly.",
        f"i) Dyads are mirror axes, so the symmetry phase must be 0° or ±180°: published HeLa dyads sit at "
        f"{fs.sg(sym['shift_0_raw'], 1)}; −1 bp restores {fs.sg(sym['shift_m1_adopted'], 1)}.",
    ]
    return title, body


# --------------------------------------------------------------------------------------------
def main() -> None:
    fs.setup()
    D = collect()
    title, body = legend_text(D)
    P = 165.5  # panel block height (mm)
    leg = fs.legend_height(title, body)
    H = P * MM + leg + 2.0 * MM
    fig = fs.plt.figure(figsize=(fs.FIG_W, H), dpi=300)

    # row 1: a schematic | b window-offset correlation | c variance shrinkage
    fs.mm_letter(fig, H, 2.0, 5.0, "a", "Matched local K-twins")
    axa = fs.mm_axes(fig, H, 2.0, 6.5, 86.0, 42.0, data=True)
    panel_a(axa, D)
    fs.mm_letter(fig, H, 91.0, 5.0, "b", "Why 200 bp away")
    axb = fs.mm_axes(fig, H, 101.5, 9.0, 31.0, 30.0)
    panel_b(axb, D)
    fs.mm_letter(fig, H, 136.0, 5.0, "c", "Variance shrinks as predicted")
    axc = fs.mm_axes(fig, H, 147.0, 9.0, 30.5, 30.0)
    panel_c(axc, D)

    # row 2: d head-to-head forest | e versions | f calibration
    fs.mm_letter(fig, H, 2.0, 53.0, "d", "1:8 versus 1:1 controls on identical events")
    axdL = fs.mm_axes(fig, H, 36.0, 56.0, 38.0, 63.0)
    axdR = fs.mm_axes(fig, H, 77.0, 56.0, 24.0, 63.0)
    panel_d(axdL, axdR, D)
    fs.mm_letter(fig, H, 113.0, 53.0, "e", "Version upgrade: more events, not only K")
    axe = fs.mm_axes(fig, H, 124.5, 56.5, 53.0, 25.0)
    panel_e(axe, D)
    fs.mm_letter(fig, H, 113.0, 93.5, "f", "False-positive calibration at α = 0.05")
    axf = fs.mm_axes(fig, H, 153.0, 94.5, 19.0, 24.5)
    panel_f(axf, D)

    # row 3: g power | h runtime + agreement | i dyad dial
    fs.mm_letter(fig, H, 2.0, 132.5, "g", "Pooling requirement, by signal size")
    axg = fs.mm_axes(fig, H, 13.0, 136.5, 41.0, 20.5)
    panel_g(axg, D)
    fs.mm_letter(fig, H, 60.0, 132.5, "h", "Rust engine: speed and agreement")
    axh = fs.mm_axes(fig, H, 70.5, 136.5, 26.0, 20.5)
    axhT = fs.mm_axes(fig, H, 106.0, 134.5, 37.0, 29.0, data=True)
    panel_h(axh, axhT, D)
    fs.mm_letter(fig, H, 144.0, 132.5, "i", "Dyad symmetry check")
    axi = fs.mm_axes(fig, H, 145.0, 134.5, 34.0, 30.0, data=True)
    panel_i(axi, D)

    fs.legend_block(fig, title, body, top_in=H - P * MM)
    fs.save(fig, STEM)
    print(f"canvas: 180 x {H / MM:.1f} mm (legend {leg / MM:.1f} mm)")
    print(f"detected arms {len(D['det'])} (donor {len(D['grp']['donor'])}, block {len(D['grp']['block'])}); "
          f"others {len(D['other'])}; max |event variance - theory| {D['var_dev_max']:.3f}; "
          f"version pairs within band {D['n_within']}/{len(D['test']['both'])}")


if __name__ == "__main__":
    main()
