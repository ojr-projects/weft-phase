#!/usr/bin/env python3
"""
Steer 44 zero-rerun re-tabulation of Track 6-Healthy plasma cfDNA libraries.

Reads ONLY the existing committed `results/track6_healthy_cfdna_population.json`
(no remote streaming, no pipeline rerun) and deduplicates the 16 Cristiano
`*_Rep` technical repeat libraries by retaining the primary non-`_Rep` library
for each individual (278 unique individuals = 246 Cristiano + 32 Jiang;
294 total libraries), while summarizing the 16 repeat pairs as a direct
technical-replicate variance estimate.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
IN_JSON = ROOT / "results" / "track6_healthy_cfdna_population.json"
OUT_JSON = ROOT / "results" / "track6_unique_donors_summary.json"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _circular_summary(phi_deg: np.ndarray, rng: np.random.Generator, n_boot: int = 10000) -> dict:
    rad = np.deg2rad(phi_deg)
    c = float(np.mean(np.cos(rad)))
    s = float(np.mean(np.sin(rad)))
    R_bar = float(math.hypot(c, s))
    mean_deg = float(np.rad2deg(math.atan2(s, c)))
    circ_sd_deg = float(np.rad2deg(math.sqrt(max(0.0, -2.0 * math.log(max(R_bar, 1e-12))))))
    n = int(phi_deg.size)
    # V-test around 0 deg: u = sqrt(2n) * R_bar * cos(mean_rad - 0)
    u_val = float(math.sqrt(2.0 * n) * c)
    v_p = float(stats.norm.sf(u_val))
    idx = rng.integers(0, n, size=(n_boot, n))
    cb = np.cos(rad[idx]).mean(axis=1)
    sb = np.sin(rad[idx]).mean(axis=1)
    mb = np.rad2deg(np.arctan2(sb, cb))
    # Wrap residuals around point estimate
    diff = ((mb - mean_deg + 180.0) % 360.0) - 180.0
    lo, hi = np.percentile(diff, [2.5, 97.5])
    ci_lo = ((mean_deg + float(lo) + 180.0) % 360.0) - 180.0
    ci_hi = ((mean_deg + float(hi) + 180.0) % 360.0) - 180.0
    return {
        "n_individuals": n,
        "circular_mean_deg": round(mean_deg, 2),
        "circular_mean_boot95_ci_deg": [round(ci_lo, 2), round(ci_hi, 2)],
        "circular_mean_boot_se_deg": round(float(np.std(diff, ddof=1)), 2),
        "resultant_R_bar": round(R_bar, 4),
        "circular_sd_deg": round(circ_sd_deg, 2),
        "V_test_u_around_0deg": round(u_val, 2),
        "V_test_p_around_0deg": v_p,
        "phi_min_deg": round(float(np.min(phi_deg)), 2),
        "phi_max_deg": round(float(np.max(phi_deg)), 2),
        "n_within_10deg_of_0": int(np.sum(np.abs(phi_deg) <= 10.0)),
        "n_within_15deg_of_0": int(np.sum(np.abs(phi_deg) <= 15.0)),
        "frac_within_30deg_of_0": round(float(np.mean(np.abs(phi_deg) <= 30.0)), 6),
    }


def _partial_corr(x: np.ndarray, y: np.ndarray, covs: list[np.ndarray]) -> dict:
    X = np.column_stack([np.ones(x.size)] + [np.asarray(c, dtype=np.float64) for c in covs])
    bx, *_ = np.linalg.lstsq(X, x, rcond=None)
    by, *_ = np.linalg.lstsq(X, y, rcond=None)
    rx = x - X @ bx
    ry = y - X @ by
    r, p = stats.pearsonr(rx, ry)
    return {"r": round(float(r), 4), "p": float(p)}


def _summarize_group(rows: list[dict], seed: int, include_cohort_cov: bool = False) -> dict:
    rng = np.random.default_rng(seed)
    n = len(rows)
    out: dict = {"n_individuals": n}
    for ch in ("rank12", "WW-SS"):
        s0 = np.array([r[ch]["signed_0deg"] for r in rows], dtype=np.float64)
        phi = np.array([r[ch]["phi_deg"] for r in rows], dtype=np.float64)
        rnb = np.array([r[ch]["R_nb"] for r in rows], dtype=np.float64)
        idx = rng.integers(0, n, size=(10000, n))
        bm = s0[idx].mean(axis=1)
        ci = [round(float(np.percentile(bm, 2.5)), 6), round(float(np.percentile(bm, 97.5)), 6)]
        out[ch] = {
            "signed_0deg_mean": round(float(np.mean(s0)), 6),
            "signed_0deg_mean_boot95_ci": ci,
            "signed_0deg_median": round(float(np.median(s0)), 6),
            "signed_0deg_iqr": [round(float(np.percentile(s0, 25)), 6), round(float(np.percentile(s0, 75)), 6)],
            "signed_0deg_p05_p95": [round(float(np.percentile(s0, 5)), 6), round(float(np.percentile(s0, 95)), 6)],
            "signed_0deg_min_max": [round(float(np.min(s0)), 6), round(float(np.max(s0)), 6)],
            "signed_0deg_sd": round(float(np.std(s0, ddof=1)), 6),
            "n_signed_0deg_gt_0": int(np.sum(s0 > 0.0)),
            "frac_signed_0deg_gt_0": round(float(np.mean(s0 > 0.0)), 6),
            "R_nb_median": round(float(np.median(rnb)), 3),
            "R_nb_iqr": [round(float(np.percentile(rnb, 25)), 3), round(float(np.percentile(rnb, 75)), 3)],
            "R_nb_min": round(float(np.min(rnb)), 3),
            "n_R_nb_ge_2": int(np.sum(rnb >= 2.0)),
            "frac_R_nb_ge_2": round(float(np.mean(rnb >= 2.0)), 6),
            "phase_distribution": _circular_summary(phi, rng),
        }
    s0 = np.array([r["rank12"]["signed_0deg"] for r in rows], dtype=np.float64)
    med_len = np.array([r["median_short_len_bp"] for r in rows], dtype=np.float64)
    sfrac = np.array([r["short_frac_100_150_of_50_250"] for r in rows], dtype=np.float64)
    gc = np.array([r["mean_window_gc"] for r in rows], dtype=np.float64)
    depth = np.array([r["frag_num_hg38"] for r in rows], dtype=np.float64)
    for cname, arr in [
        ("median_short_len_bp", med_len),
        ("short_frac_100_150_of_50_250", sfrac),
        ("mean_window_gc", gc),
        ("frag_num_hg38", depth),
    ]:
        r, p = stats.pearsonr(s0, arr)
        out[f"corr_rank12_with_{cname}"] = round(float(r), 4)
        out[f"corr_rank12_with_{cname}_p"] = float(p)
    if include_cohort_cov:
        coh = np.array([1.0 if "Cristiano" in r["cohort"] else 0.0 for r in rows], dtype=np.float64)
        out["partial_corr_rank12_median_short_len_given_gc_and_cohort"] = _partial_corr(s0, med_len, [gc, coh])
        out["partial_corr_rank12_mean_window_gc_given_len_and_cohort"] = _partial_corr(s0, gc, [med_len, coh])
    else:
        out["partial_corr_rank12_median_short_len_given_gc"] = _partial_corr(s0, med_len, [gc])
        out["partial_corr_rank12_mean_window_gc_given_len"] = _partial_corr(s0, gc, [med_len])
    return out


def main() -> None:
    src = json.loads(IN_JSON.read_text(encoding="utf-8"))
    libs = src["donors"]
    assert len(libs) == 294, f"Expected 294 libraries, found {len(libs)}"

    by_ind: dict[str, list[dict]] = {}
    for row in libs:
        sn = row.get("sample_name") or row["eid"]
        base = re.sub(r"_Rep\d*$", "", sn, flags=re.I)
        by_ind.setdefault(base, []).append(row)

    primary_rows: list[dict] = []
    repeat_pairs: list[dict] = []
    for base, grp in sorted(by_ind.items()):
        non_rep = [r for r in grp if not re.search(r"_Rep\d*$", r.get("sample_name") or "", flags=re.I)]
        rep = [r for r in grp if re.search(r"_Rep\d*$", r.get("sample_name") or "", flags=re.I)]
        assert len(non_rep) == 1, f"Individual {base} has {len(non_rep)} non-Rep libraries"
        primary_rows.append(non_rep[0])
        if rep:
            assert len(rep) == 1
            a, b = non_rep[0], rep[0]
            d_s0_r12 = b["rank12"]["signed_0deg"] - a["rank12"]["signed_0deg"]
            d_s0_ww = b["WW-SS"]["signed_0deg"] - a["WW-SS"]["signed_0deg"]
            d_phi_r12 = ((b["rank12"]["phi_deg"] - a["rank12"]["phi_deg"] + 180.0) % 360.0) - 180.0
            d_phi_ww = ((b["WW-SS"]["phi_deg"] - a["WW-SS"]["phi_deg"] + 180.0) % 360.0) - 180.0
            repeat_pairs.append({
                "individual_id": base,
                "primary_eid": a["eid"],
                "repeat_eid": b["eid"],
                "primary_s0_r12": a["rank12"]["signed_0deg"],
                "repeat_s0_r12": b["rank12"]["signed_0deg"],
                "diff_s0_r12": round(float(d_s0_r12), 6),
                "diff_s0_ww": round(float(d_s0_ww), 6),
                "diff_phi_r12_deg": round(float(d_phi_r12), 2),
                "diff_phi_ww_deg": round(float(d_phi_ww), 2),
            })

    cris = [r for r in primary_rows if "Cristiano" in r["cohort"]]
    jiang = [r for r in primary_rows if "Jiang" in r["cohort"]]
    assert len(primary_rows) == 278 and len(cris) == 246 and len(jiang) == 32 and len(repeat_pairs) == 16

    # Between-cohort comparison on unique individuals (246 vs 32)
    c_s0 = np.array([r["rank12"]["signed_0deg"] for r in cris], dtype=np.float64)
    j_s0 = np.array([r["rank12"]["signed_0deg"] for r in jiang], dtype=np.float64)
    u_stat, mw_p = stats.mannwhitneyu(c_s0, j_s0, alternative="two-sided")

    rng = np.random.default_rng(20261211)
    c_phi = np.deg2rad([r["rank12"]["phi_deg"] for r in cris])
    j_phi = np.deg2rad([r["rank12"]["phi_deg"] for r in jiang])
    all_phi = np.concatenate([c_phi, j_phi])
    def _cmean(a: np.ndarray) -> float:
        return math.degrees(math.atan2(float(np.mean(np.sin(a))), float(np.mean(np.cos(a)))))
    obs_dphi = ((_cmean(c_phi) - _cmean(j_phi) + 180.0) % 360.0) - 180.0
    n_c = c_phi.size
    n_perm = 10000
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(all_phi)
        dp = ((_cmean(perm[:n_c]) - _cmean(perm[n_c:]) + 180.0) % 360.0) - 180.0
        if abs(dp) >= abs(obs_dphi):
            ge += 1
    perm_p = (ge + 1) / (n_perm + 1)

    # Technical replicate variance decomposition (16 repeat pairs)
    diffs_r12 = np.array([p["diff_s0_r12"] for p in repeat_pairs], dtype=np.float64)
    diffs_ww = np.array([p["diff_s0_ww"] for p in repeat_pairs], dtype=np.float64)
    dphi_r12 = np.array([p["diff_phi_r12_deg"] for p in repeat_pairs], dtype=np.float64)
    # Per-library technical SD = RMS(diff)/sqrt(2) and sample SD(diff)/sqrt(2)
    tech_sd_r12_from_sd = float(np.std(diffs_r12, ddof=1) / math.sqrt(2.0))
    tech_sd_r12_rms = float(np.sqrt(np.mean(diffs_r12 ** 2) / 2.0))
    cris_total_sd = float(np.std(c_s0, ddof=1))
    null_sd = float(src["matched_nsub_human_null"]["sd_signed_0deg"])
    implied_bio_sd_from_tech = math.sqrt(max(0.0, cris_total_sd ** 2 - tech_sd_r12_from_sd ** 2))
    implied_bio_sd_from_null = math.sqrt(max(0.0, cris_total_sd ** 2 - null_sd ** 2))

    # Sensitivity check: retain _Rep library instead of primary for the 16 repeated individuals
    alt_rows = []
    for base, grp in sorted(by_ind.items()):
        rep = [r for r in grp if re.search(r"_Rep\d*$", r.get("sample_name") or "", flags=re.I)]
        alt_rows.append(rep[0] if rep else grp[0])
    alt_s0 = np.array([r["rank12"]["signed_0deg"] for r in alt_rows], dtype=np.float64)

    result = {
        "purpose": "Steer 44 zero-rerun unique-individual re-tabulation of Track 6-Healthy cfDNA (one primary non-_Rep library per individual)",
        "source_json": str(IN_JSON.relative_to(ROOT)),
        "source_json_sha256": _sha256(IN_JSON),
        "deduplication_rule": "Strip trailing '_Rep' from sample_name; retain the single primary non-'_Rep' library per individual (zero rerun).",
        "n_libraries_total": 294,
        "n_unique_individuals": 278,
        "n_unique_cristiano": 246,
        "n_unique_jiang": 32,
        "n_repeat_pairs": 16,
        "unique_individuals_summary": {
            "combined_278": _summarize_group(primary_rows, seed=4401, include_cohort_cov=True),
            "Cristiano_2019_246": _summarize_group(cris, seed=4402, include_cohort_cov=False),
            "Jiang_32": _summarize_group(jiang, seed=4403, include_cohort_cov=False),
            "Cristiano_246_vs_Jiang_32_rank12": {
                "diff_signed_0deg_mean": round(float(np.mean(c_s0) - np.mean(j_s0)), 6),
                "ratio_signed_0deg_mean": round(float(np.mean(c_s0) / np.mean(j_s0)), 4),
                "mannwhitney_U": float(u_stat),
                "mannwhitney_p": float(mw_p),
                "cristiano_circular_mean_deg": round(_cmean(c_phi), 2),
                "jiang_circular_mean_deg": round(_cmean(j_phi), 2),
                "diff_circular_mean_deg": round(obs_dphi, 2),
                "circular_mean_perm_p_10000": round(float(perm_p), 5),
            },
        },
        "technical_repeat_pairs_16": {
            "n_pairs": 16,
            "rank12_pair_diff_mean": round(float(np.mean(diffs_r12)), 6),
            "rank12_pair_diff_sd": round(float(np.std(diffs_r12, ddof=1)), 6),
            "rank12_per_library_sd_from_repeats": round(tech_sd_r12_from_sd, 6),
            "rank12_per_library_rms_sd_from_repeats": round(tech_sd_r12_rms, 6),
            "matched_50k_null_sd_rank12": round(null_sd, 6),
            "cristiano_246_total_sd_rank12": round(cris_total_sd, 6),
            "implied_between_individual_sd_vs_repeats": round(implied_bio_sd_from_tech, 6),
            "implied_between_individual_sd_vs_50k_null": round(implied_bio_sd_from_null, 6),
            "rank12_pair_abs_dphi_median_deg": round(float(np.median(np.abs(dphi_r12))), 2),
            "rank12_pair_dphi_sd_deg": round(float(np.std(dphi_r12, ddof=1)), 2),
            "WW_SS_pair_diff_sd": round(float(np.std(diffs_ww, ddof=1)), 6),
            "pairs": repeat_pairs,
        },
        "sensitivity_retain_rep_library_combined_278": {
            "mean_signed_0deg": round(float(np.mean(alt_s0)), 6),
            "sd_signed_0deg": round(float(np.std(alt_s0, ddof=1)), 6),
        },
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "combined_278_r12": result["unique_individuals_summary"]["combined_278"]["rank12"],
        "combined_278_ww": result["unique_individuals_summary"]["combined_278"]["WW-SS"],
        "Cristiano_246_r12": result["unique_individuals_summary"]["Cristiano_2019_246"]["rank12"],
        "Cristiano_246_ww": result["unique_individuals_summary"]["Cristiano_2019_246"]["WW-SS"],
        "vs_Jiang": result["unique_individuals_summary"]["Cristiano_246_vs_Jiang_32_rank12"],
        "repeats_16": {k: v for k, v in result["technical_repeat_pairs_16"].items() if k != "pairs"},
    }, indent=2))


if __name__ == "__main__":
    main()
