"""Astra Gate G2b v2 — Committed A1-vs-A2 Alignment & Twin-Neutrality Diagnostic (`Steers 85, 89, 93`).

Hard-binds to `astra_guard.load_validated_astra_cache(..., allow_pickle=False)` on the
11 human DEV autosomes (including chr22). Evaluates the primary non-CDS, non-recurrent
cohort with descriptive labels (`Steer 93` — no "neutral twins" / "replicates outside dyads").
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import astra_guard as ag
from dsp_cc import DEV_CHROMS, MOTIF_ACCA, MOTIF_GCCA
from weft_phase.dsp import F0, F0_IDX, wrap_deg

CACHE_DIR = Path(__file__).resolve().parent / "cache_dev"
MANIFEST_PATH = CACHE_DIR / "astra_dev_cache_manifest.json"
HELA_DYADS_DEV = REPO_ROOT / "data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
OUT_JSON = REPO_ROOT / "results/cc_choice_dev_a1_a2_diag.json"


def _c_stat(z: np.ndarray) -> dict:
    v = complex(np.mean(z))
    return {
        "n": int(z.size),
        "re": round(float(v.real), 5), "im": round(float(v.imag), 5),
        "amp": round(float(abs(v)), 5),
        "phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(v.imag, v.real))))), 2),
    }


def _c_diff(z1: np.ndarray, z0: np.ndarray) -> dict:
    v = complex(np.mean(z1) - np.mean(z0))
    return {
        "n1": int(z1.size), "n0": int(z0.size),
        "re": round(float(v.real), 5), "im": round(float(v.imag), 5),
        "amp": round(float(abs(v)), 5),
        "phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(v.imag, v.real))))), 2),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-amended-g1", action="store_true")
    ap.add_argument("--exploratory-g1-override", action="store_true")
    args = ap.parse_args()

    r, manifest = ag.load_validated_astra_cache(
        CACHE_DIR / "rcca_dev.npz", MANIFEST_PATH, "rcca",
        expected_split="DEV", require_g1_pass=(not args.exploratory_g1_override),
        allow_amended_g1=args.allow_amended_g1, expected_max_motif=1,
    )
    prim = r["kept_m6"] & (r["is_cds"] == 0) & (r["locus_recurrence"] == 1)
    d = r["d_r12_m6"][prim, F0_IDX]
    ze = r["z_ev_r12_m6"][prim, F0_IDX]
    zc = ze - d
    dw = r["d_ww_m6"][prim, F0_IDX]
    y, s, m, p0, ci = r["y"][prim], r["strand"][prim], r["motif"][prim], r["p0"][prim], r["chrom_i"][prim]

    twin_desc = {
        "note": "Descriptive twin difference only (no formal equivalence margin tested; Steer 93).",
        "z_ev_2ndC": _c_stat(ze[y == 1]),
        "z_ev_1stC": _c_stat(ze[y == 0]),
        "z_ev_diff_2nd_minus_1st": _c_diff(ze[y == 1], ze[y == 0]),
        "z_ctrl_2ndC": _c_stat(zc[y == 1]),
        "z_ctrl_1stC": _c_stat(zc[y == 0]),
        "z_ctrl_diff_2nd_minus_1st": _c_diff(zc[y == 1], zc[y == 0]),
        "mean_abs_z_ev_2ndC": round(float(np.mean(np.abs(ze[y == 1]))), 5),
        "mean_abs_z_ev_1stC": round(float(np.mean(np.abs(ze[y == 0]))), 5),
    }

    a1_unw = {
        "r12_all": _c_stat(d), "r12_1stC": _c_stat(d[y == 0]), "r12_2ndC": _c_stat(d[y == 1]),
        "r12_diff_2nd_minus_1st": _c_diff(d[y == 1], d[y == 0]),
        "r12_plus_all": _c_stat(d[s == 0]), "r12_minus_all": _c_stat(d[s == 1]),
        "r12_plus_diff_2nd_minus_1st": _c_diff(d[(s == 0) & (y == 1)], d[(s == 0) & (y == 0)]),
        "r12_minus_diff_2nd_minus_1st": _c_diff(d[(s == 1) & (y == 1)], d[(s == 1) & (y == 0)]),
        "ww_ss_all": _c_stat(dw), "ww_ss_diff_2nd_minus_1st": _c_diff(dw[y == 1], dw[y == 0]),
    }

    by_c: dict[str, list[int]] = {c: [] for c in DEV_CHROMS}
    with gzip.open(HELA_DYADS_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            ch = ag.extract_dev_chrom_from_line(line, 0)
            if ch is not None:
                by_c[ch].append(int(line.split("\t", 2)[1]))
    dyads = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in by_c.items()}

    hit_flag = np.zeros(y.size, dtype=bool)
    off = np.full(y.size, np.nan, dtype=np.float64)
    for idx, ch in enumerate(DEV_CHROMS):
        dyc = dyads[ch]
        sel = np.nonzero(ci == idx)[0]
        cp = p0[sel].astype(np.float64) + 0.5
        sgn = 1.0 - 2.0 * s[sel].astype(np.float64)
        lo = np.searchsorted(dyc, cp - 73.5, side="left")
        hi = np.searchsorted(dyc, cp + 73.5, side="right")
        hl = hi > lo
        if np.any(hl):
            off[sel[hl]] = sgn[hl] * (cp[hl] - dyc[lo[hl]])
    hit_flag = np.isfinite(off) & (off >= -72.5) & (off <= 73.5)

    zh_pos = np.exp(+2j * np.pi * F0 * off[hit_flag])
    zh_neg = np.conj(zh_pos)
    a1_h = d[hit_flag]
    y_h, s_h, m_h = y[hit_flag], s[hit_flag], m[hit_flag]

    corr_blk = {
        "n_events_hitting_dyad": int(np.sum(hit_flag)),
        "n_events_outside_dyad": int(np.sum(~hit_flag)),
        "corr_a1_re_vs_cos_pyr": round(float(np.corrcoef(a1_h.real, zh_pos.real)[0, 1]), 4),
        "corr_a1_im_vs_plus_sin_pyr": round(float(np.corrcoef(a1_h.imag, zh_pos.imag)[0, 1]), 4),
        "corr_a1_im_vs_minus_sin_pyr": round(float(np.corrcoef(a1_h.imag, zh_neg.imag)[0, 1]), 4),
        "mean_phase_diff_arg_a1_conj_a2pos_deg": round(float(wrap_deg(float(np.degrees(np.angle(np.mean(a1_h * np.conj(zh_pos))))))), 2),
        "note": "Predictor cross-moment reflects template alignment irrespective of choice outcome (Steer 89).",
    }

    subsets = {
        "note": "Outside-dyad contrast is descriptive only (`Steer 93`).",
        "p_2ndC_hela_hit": round(float(np.mean(y_h)), 4),
        "p_2ndC_non_hela_hit": round(float(np.mean(y[~hit_flag])), 4),
        "a1_hela_hit_diff": _c_diff(a1_h[y_h == 1], a1_h[y_h == 0]),
        "a1_outside_dyad_diff_descriptive": _c_diff(d[(~hit_flag) & (y == 1)], d[(~hit_flag) & (y == 0)]),
        "a2pos_diff": _c_diff(zh_pos[y_h == 1], zh_pos[y_h == 0]),
        "a2pos_plus_diff": _c_diff(zh_pos[(s_h == 0) & (y_h == 1)], zh_pos[(s_h == 0) & (y_h == 0)]),
        "a2pos_minus_diff": _c_diff(zh_pos[(s_h == 1) & (y_h == 1)], zh_pos[(s_h == 1) & (y_h == 0)]),
        "a2pos_acca_diff": _c_diff(zh_pos[(m_h == MOTIF_ACCA) & (y_h == 1)], zh_pos[(m_h == MOTIF_ACCA) & (y_h == 0)]),
        "a2pos_gcca_diff": _c_diff(zh_pos[(m_h == MOTIF_GCCA) & (y_h == 1)], zh_pos[(m_h == MOTIF_GCCA) & (y_h == 0)]),
    }

    binned = {}
    for nm, sc in (("a2_cos_pyr", zh_pos.real), ("a2_sin_pyr", zh_pos.imag)):
        hi, lo = sc > 0.5, sc < -0.5
        ph, pl = float(np.mean(y_h[hi])), float(np.mean(y_h[lo]))
        binned[nm] = {"n_hi": int(np.sum(hi)), "p2_hi_pct": round(100 * ph, 2),
                      "n_lo": int(np.sum(lo)), "p2_lo_pct": round(100 * pl, 2),
                      "diff_hi_minus_lo_pp": round(100 * (ph - pl), 2)}
    for nm, sc in (("a1_re_primary", d.real), ("a1_im_primary", d.imag)):
        q25, q75 = np.percentile(sc, [25, 75])
        hq, lq, hh = sc >= q75, sc <= q25, sc > 0.0
        binned[nm] = {"p2_q4_pct": round(100 * float(np.mean(y[hq])), 2),
                      "p2_q1_pct": round(100 * float(np.mean(y[lq])), 2),
                      "diff_q4_minus_q1_pp": round(100 * float(np.mean(y[hq]) - np.mean(y[lq])), 2),
                      "diff_gt0_minus_le0_pp": round(100 * float(np.mean(y[hh]) - np.mean(y[~hh])), 2)}

    out = {
        "gate": "G2b_V2_A1_A2_ALIGNMENT_DIAGNOSTIC",
        "split_scope": "11 DEV autosomes including chr22",
        "manifest_g1_strict_original_pass": bool(manifest["gate_g1_strict_original_pass"]),
        "manifest_g1_v2_amended_pass": bool(manifest["gate_g1_v2_amended_pass"]),
        "exploratory_g1_override_used": bool(args.exploratory_g1_override),
        "n_primary_dev": int(y.size),
        "twin_control_descriptive": twin_desc,
        "a1_unweighted_summary": a1_unw,
        "a1_vs_a2_predictor_alignment": corr_blk,
        "a1_vs_a2_subsets": subsets,
        "binned_p2_ndc_share": binned,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {OUT_JSON}: N={y.size:,}, predictor phase diff={corr_blk['mean_phase_diff_arg_a1_conj_a2pos_deg']:+.2f}°")


if __name__ == "__main__":
    main()
