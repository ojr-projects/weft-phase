#!/usr/bin/env python3
"""CP1 Steer 18 & Steer 19 Diagnostic Script (DEV Only; does NOT alter cp1_g10_positive_control.json):

1. Steer 18(b): Quantifies where the TA-AT and WW-SS signals sit in Mouse GSE82127 chemical
   and Yeast GSE36063 chemical matched dyad-minus-control profiles, computing T_diff max_ON,
   R_nb, and Delta_nb when central steps |t| <= cut are replaced by the flank mean for
   cut in {0, 3.5, 6.5, 12.5, 22.5} bp — explicitly demonstrating where the TA-AT signal
   disappears (|t| <= 12.5 bp) while WW-SS remains robust across the entire core.
2. Steer 19 (G1.0 symmetry check): Checks WW-SS dyad phase phi(f0) against 0/180 deg symmetry
   for EVERY Stage-1 dyad set (Mouse chem & MNase, Yeast chem, Human GSE36979 MNase, and
   Human GSE296340 interphase/metaphase/shared across coordinate shifts -2..+2 bp), plus
   left-right palindrome symmetry correlation of WW-SS & TA-AT around d=0.

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser & chromosome loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).

Writes:
  - results/cp1_g10_ta_exclusion_diag.json
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp1_g10_positive_control import load_staged_tsv
from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    _basis,
    channel_signals,
    detrend_quad,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
OUT_JSON = REPO_ROOT / "results" / "cp1_g10_ta_exclusion_diag.json"
F0_IDX = int(np.argmin(np.abs(ON_FREQS - F0)))


def wrap_deg(x: float) -> float:
    return float((x + 180.0) % 360.0 - 180.0)


def dist_to_sym_deg(phi_deg: float) -> float:
    """Angular distance from nearest symmetry axis (0 deg or 180 deg)."""
    a = abs(wrap_deg(phi_deg))
    return round(float(min(a, 180.0 - a)), 2)


def compute_mean_profiles(
    organism: str,
    dev_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    ctrls_by_c: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], int, int]:
    chs = ("TA-AT", "WW-SS")
    sd = {q: np.zeros(146, dtype=np.float64) for q in chs}
    sc = {q: np.zeros(146, dtype=np.float64) for q in chs}
    nd, nc = 0, 0
    bs = 40000
    for c in sorted(DEV_SETS[organism]):
        if is_vault_final(organism, c):  # VERY FIRST GUARD
            continue
        seq = dev_seqs[c]
        for is_d, arr in ((True, dyads_by_c[c]), (False, ctrls_by_c[c])):
            for st in range(0, arr.size, bs):
                sub = arr[st : st + bs]
                codes = encode_seqs([seq[int(p) - 73 : int(p) + 74] for p in sub])
                sg = channel_signals(codes)
                for q in chs:
                    if is_d:
                        sd[q] += sg[q][0].sum(axis=0)
                    else:
                        sc[q] += sg[q][0].sum(axis=0)
            if is_d:
                nd += int(arr.size)
            else:
                nc += int(arr.size)
    return {q: sd[q] / max(nd, 1) for q in chs}, {q: sc[q] / max(nc, 1) for q in chs}, nd, nc


def analyze_exclusion(pd_m: np.ndarray, pc_m: np.ndarray) -> dict:
    t = np.arange(-72.5, 73.0, 1.0)
    B = _basis(t, ALL_FREQS, nw=1.0)
    diff = pd_m - pc_m
    top_idx = sorted(np.argsort(-np.abs(diff))[:8].tolist())
    top_steps = [
        {"t_bp": float(t[i]), "dyad": round(float(pd_m[i]), 5), "ctrl": round(float(pc_m[i]), 5), "diff": round(float(diff[i]), 5)}
        for i in top_idx
    ]
    cuts_out = []
    for cut in (0.0, 3.5, 6.5, 12.5, 22.5):
        a = pd_m.copy()
        b = pc_m.copy()
        if cut > 0:
            a[np.abs(t) <= cut] = pd_m[np.abs(t) > cut].mean()
            b[np.abs(t) <= cut] = pc_m[np.abs(t) > cut].mean()
        za = (detrend_quad(a[None, :], t) @ B)[0]
        zb = (detrend_quad(b[None, :], t) @ B)[0]
        s1_diff = np.abs(za) ** 2 - np.abs(zb) ** 2
        r_nb, d_nb = narrowband_metrics(s1_diff[:N_ON], s1_diff[N_ON:])
        p_star = float(1.0 / ON_FREQS[int(np.argmax(s1_diff[:N_ON]))])
        cuts_out.append({
            "central_cut_bp": cut,
            "T_diff_max_ON": round(float(s1_diff[:N_ON].max()), 7),
            "P_star_bp": round(p_star, 4),
            "R_nb": round(float(r_nb), 3),
            "Delta_nb": round(float(d_nb), 7),
            "phi_dyad_f0_deg": round(wrap_deg(float(np.degrees(-np.angle(za[F0_IDX])))), 2),
        })
    return {
        "flank_mean_abs_t_gt_6_5": {"dyad": round(float(pd_m[np.abs(t) > 6.5].mean()), 5), "ctrl": round(float(pc_m[np.abs(t) > 6.5].mean()), 5)},
        "top8_largest_abs_diff_steps": top_steps,
        "central_exclusion_sweep": cuts_out,
    }


def dyad_symmetry_check(organism: str, dev_seqs: dict[str, str], dyads_by_c: dict[str, np.ndarray], shifts: tuple[int, ...] = (0,)) -> dict:
    """Compute WW-SS phase phi(f0) & palindrome symmetry corr(prof, prof[::-1]) for shifts."""
    t = np.arange(-72.5, 73.0, 1.0)
    res = {}
    bs = 40000
    for sh in shifts:
        ww_s = np.zeros(146, dtype=np.float64)
        ta_s = np.zeros(146, dtype=np.float64)
        z_ww = np.zeros(ALL_FREQS.size, dtype=np.complex128)
        n = 0
        for c in sorted(DEV_SETS[organism]):
            if is_vault_final(organism, c):  # VERY FIRST GUARD
                continue
            seq = dev_seqs[c]
            L = len(seq)
            arr = dyads_by_c[c] + sh
            arr = arr[(arr >= 74) & (arr < L - 75)]
            for st in range(0, arr.size, bs):
                sub = arr[st : st + bs]
                codes = encode_seqs([seq[int(p) - 73 : int(p) + 74] for p in sub])
                sg = channel_signals(codes)
                ww, tw = sg["WW-SS"]
                ta, _ = sg["TA-AT"]
                ww_s += ww.sum(axis=0)
                ta_s += ta.sum(axis=0)
                z_ww += s1_coeffs(ww, tw, ALL_FREQS, detrend=True).sum(axis=0)
            n += int(arr.size)
        ww_m = ww_s / max(n, 1)
        ta_m = ta_s / max(n, 1)
        z_m = z_ww / max(n, 1)
        phi = wrap_deg(float(np.degrees(-np.angle(z_m[F0_IDX]))))
        # Exact palindrome symmetry correlation (reversed profile should match forward profile at true center!)
        c_ww = float(np.corrcoef(ww_m, ww_m[::-1])[0, 1])
        c_ta = float(np.corrcoef(ta_m, ta_m[::-1])[0, 1])
        res[f"shift_{sh:+d}bp"] = {
            "n_dyads": n,
            "phi_dyad_WW_f0_deg": round(phi, 2),
            "dist_from_0_or_180_deg": dist_to_sym_deg(phi),
            "ww_palindrome_corr": round(c_ww, 5),
            "ta_palindrome_corr": round(c_ta, 5),
            "passes_5deg_symmetry": bool(dist_to_sym_deg(phi) <= 5.0),
        }
    return res


def main() -> None:
    out: dict = {"steer18_ta_at_exclusion": {}, "steer19_dyad_symmetry_audit": {}}

    print("1. Mouse GSE82127 chemical TA-AT/WW-SS central exclusion sweep + symmetry...", flush=True)
    mm_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))
    mm_cd = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    mm_cc = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse")
    pd_m, pc_m, nd_m, nc_m = compute_mean_profiles("mouse", mm_seqs, mm_cd, mm_cc)
    out["steer18_ta_at_exclusion"]["mouse_GSE82127_chemical"] = {
        "n_dyads": nd_m,
        "n_ctrls": nc_m,
        "TA-AT": analyze_exclusion(pd_m["TA-AT"], pc_m["TA-AT"]),
        "WW-SS": analyze_exclusion(pd_m["WW-SS"], pc_m["WW-SS"]),
    }
    out["steer19_dyad_symmetry_audit"]["mouse_GSE82127_chem"] = dyad_symmetry_check("mouse", mm_seqs, mm_cd, shifts=(0,))
    mm_mn = load_staged_tsv(STAGED_DIR / "mouse_gse82127_mnase_dev_matched_dyads.tsv.gz", "mouse")
    out["steer19_dyad_symmetry_audit"]["mouse_GSE82127_mnase"] = dyad_symmetry_check("mouse", mm_seqs, mm_mn, shifts=(0,))

    print("2. Yeast GSE36063 chemical TA-AT/WW-SS central exclusion sweep + symmetry...", flush=True)
    sc_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "sacCer2_chromFa.tar.gz", "yeast", set(DEV_SETS["yeast"]))
    sc_d = load_staged_tsv(STAGED_DIR / "yeast_gse36063_dev_matched_dyads.tsv.gz", "yeast")
    sc_c = load_staged_tsv(STAGED_DIR / "yeast_gse36063_dev_matched_ctrls.tsv.gz", "yeast")
    pd_y, pc_y, nd_y, nc_y = compute_mean_profiles("yeast", sc_seqs, sc_d, sc_c)
    out["steer18_ta_at_exclusion"]["yeast_GSE36063_chemical"] = {
        "n_dyads": nd_y,
        "n_ctrls": nc_y,
        "TA-AT": analyze_exclusion(pd_y["TA-AT"], pc_y["TA-AT"]),
        "WW-SS": analyze_exclusion(pd_y["WW-SS"], pc_y["WW-SS"]),
    }
    out["steer19_dyad_symmetry_audit"]["yeast_GSE36063_chem"] = dyad_symmetry_check("yeast", sc_seqs, sc_d, shifts=(0,))

    print("3. Human GSE296340 (-2..+2 bp shift sweep across ALL 11 DEV chroms) + GSE36979 symmetry...", flush=True)
    hg_seqs, _ = load_fasta_with_lens(DATA_DIR / "shared" / "hg38.fa.gz", "human", set(DEV_SETS["human"]))
    for tag, fn, shs in [
        ("human_GSE296340_interphase", "human_gse296340_interphase_dev_dyads.tsv.gz", (-2, -1, 0, 1, 2)),
        ("human_GSE296340_metaphase", "human_gse296340_metaphase_dev_dyads.tsv.gz", (-2, -1, 0, 1, 2)),
        ("human_GSE296340_shared", "human_gse296340_shared_dev_dyads.tsv.gz", (-2, -1, 0, 1, 2)),
        ("human_GSE36979_mnase", "human_gse36979_mnase_dev_dyads.tsv.gz", (-1, 0, 1)),
    ]:
        dys = load_staged_tsv(STAGED_DIR / fn, "human")
        out["steer19_dyad_symmetry_audit"][tag] = dyad_symmetry_check("human", hg_seqs, dys, shifts=shs)

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
