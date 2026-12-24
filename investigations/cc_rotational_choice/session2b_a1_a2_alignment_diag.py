"""Astra Gate G2b — Committed A1-vs-A2 Phase Alignment & Twin-Neutrality Diagnostic.

Strictly human DEV autosomes only (`chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`).
Programmatically reproduces every A1-vs-A2 alignment, twin-neutrality, binned P(2nd-C),
and joint OLS statistic cited in `docs/audit/HANDOFF_AUDIT_26_ASTRA_DEV.md` (`AGENTS.md`
Section 2 Rule 6 — zero ad-hoc terminal numbers in handoffs).

Reads ONLY:
  - `investigations/cc_rotational_choice/cache_dev/rcca_dev.npz` (DEV cache from Gate G1)
  - `data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz` (DEV dyads)

Writes:
  - `results/cc_choice_dev_a1_a2_diag.json`
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from dsp_cc import (
    DEV_CHROMS,
    MOTIF_ACCA,
    MOTIF_GCCA,
    VAL_DEV_CHROMS_SET,
    VAULT_FINAL_CHROMS_SET,
    DEV_CHROMS_SET,
    assert_dev_only,
)
from weft_phase.dsp import F0, F0_IDX, wrap_deg

CACHE_NPZ = Path(__file__).resolve().parent / "cache_dev/rcca_dev.npz"
HELA_DYADS_DEV = REPO_ROOT / "data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
OUT_JSON = REPO_ROOT / "results/cc_choice_dev_a1_a2_diag.json"


def _is_dev_chrom_fast(raw: str) -> str | None:
    c = raw.strip()
    if not c.startswith("chr"):
        c = "chr" + c
    if c in VAULT_FINAL_CHROMS_SET or c in VAL_DEV_CHROMS_SET or c not in DEV_CHROMS_SET:
        return None
    return c


def _c_stat(z: np.ndarray) -> dict:
    v = complex(np.mean(z))
    return {
        "n": int(z.size),
        "re": round(float(v.real), 5),
        "im": round(float(v.imag), 5),
        "amp": round(float(abs(v)), 5),
        "phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(v.imag, v.real))))), 2),
    }


def _c_diff(z1: np.ndarray, z0: np.ndarray) -> dict:
    v = complex(np.mean(z1) - np.mean(z0))
    return {
        "n1": int(z1.size),
        "n0": int(z0.size),
        "re": round(float(v.real), 5),
        "im": round(float(v.imag), 5),
        "amp": round(float(abs(v)), 5),
        "phi_deg": round(float(wrap_deg(float(np.degrees(np.arctan2(v.imag, v.real))))), 2),
    }


def main() -> None:
    r = np.load(CACHE_NPZ, allow_pickle=True)
    kept = r["kept_m6"]
    d = r["d_r12_m6"][kept, F0_IDX]
    ze = r["z_ev_r12_m6"][kept, F0_IDX]
    zc = ze - d
    dw = r["d_ww_m6"][kept, F0_IDX]
    y = r["y"][kept]
    s = r["strand"][kept]
    m = r["motif"][kept]
    p0 = r["p0"][kept]
    ci = r["chrom_i"][kept]

    for ch in DEV_CHROMS:
        assert_dev_only(ch)

    # 1. Twin-control neutrality & raw A1 component breakdown (all 74,044 matched DEV events)
    twin_neutrality = {
        "z_ev_2ndC": _c_stat(ze[y == 1]),
        "z_ev_1stC": _c_stat(ze[y == 0]),
        "z_ev_diff_2nd_minus_1st": _c_diff(ze[y == 1], ze[y == 0]),
        "z_ctrl_2ndC": _c_stat(zc[y == 1]),
        "z_ctrl_1stC": _c_stat(zc[y == 0]),
        "z_ctrl_diff_2nd_minus_1st": _c_diff(zc[y == 1], zc[y == 0]),
        "mean_abs_z_ev_2ndC": round(float(np.mean(np.abs(ze[y == 1]))), 5),
        "mean_abs_z_ev_1stC": round(float(np.mean(np.abs(ze[y == 0]))), 5),
    }

    a1_unweighted = {
        "r12_all": _c_stat(d),
        "r12_1stC": _c_stat(d[y == 0]),
        "r12_2ndC": _c_stat(d[y == 1]),
        "r12_diff_2nd_minus_1st": _c_diff(d[y == 1], d[y == 0]),
        "r12_plus_all": _c_stat(d[s == 0]),
        "r12_minus_all": _c_stat(d[s == 1]),
        "r12_plus_diff_2nd_minus_1st": _c_diff(d[(s == 0) & (y == 1)], d[(s == 0) & (y == 0)]),
        "r12_minus_diff_2nd_minus_1st": _c_diff(d[(s == 1) & (y == 1)], d[(s == 1) & (y == 0)]),
        "ww_ss_all": _c_stat(dw),
        "ww_ss_diff_2nd_minus_1st": _c_diff(dw[y == 1], dw[y == 0]),
    }

    # 2. Load -1 bp HeLa interphase H4S47C DEV dyads (first-line DEV guard)
    dyads_by_c: dict[str, list[int]] = {c: [] for c in DEV_CHROMS}
    with gzip.open(HELA_DYADS_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            parts = line.split("\t")
            ch = _is_dev_chrom_fast(parts[0])
            if ch is None:
                continue
            dyads_by_c[ch].append(int(parts[1]))
    dyads = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in dyads_by_c.items()}

    # Match event midpoints to HeLa dyads in exact [-73, +73] pyrimidine-strand bins (matching session2)
    hit_flag = np.zeros(y.size, dtype=bool)
    hit_a2_pos = np.full(y.size, np.nan + 0j, dtype=np.complex128)
    pair_dp, pair_a1, pair_y, pair_s, pair_m = [], [], [], [], []
    for idx, ch in enumerate(DEV_CHROMS):
        dyc = dyads[ch]
        sel = np.nonzero(ci == idx)[0]
        lo = np.searchsorted(dyc, p0[sel] - 73, side="left")
        hi = np.searchsorted(dyc, p0[sel] + 74, side="right")
        for loc_i, ev_i in enumerate(sel):
            if hi[loc_i] <= lo[loc_i]:
                continue
            dg = p0[ev_i] - dyc[lo[loc_i] : hi[loc_i]]
            dp = dg if s[ev_i] == 0 else (dyc[lo[loc_i] : hi[loc_i]] - (p0[ev_i] + 1))
            ok = (dp >= -73) & (dp <= 73)
            if not np.any(ok):
                continue
            dp_ok = dp[ok].astype(np.float64) + 0.5
            z_ev_pos = np.exp(+2j * np.pi * F0 * dp_ok)  # matches A1 cos + i sin convention
            hit_flag[ev_i] = True
            hit_a2_pos[ev_i] = np.mean(z_ev_pos)
            for vp in dp_ok:
                pair_dp.append(vp)
                pair_a1.append(d[ev_i])
                pair_y.append(int(y[ev_i]))
                pair_s.append(int(s[ev_i]))
                pair_m.append(int(m[ev_i]))

    dp_arr = np.asarray(pair_dp, dtype=np.float64)
    a1_h = np.asarray(pair_a1, dtype=np.complex128)
    y_h = np.asarray(pair_y, dtype=np.uint8)
    s_h = np.asarray(pair_s, dtype=np.uint8)
    m_h = np.asarray(pair_m, dtype=np.uint8)
    zh_pos = np.exp(+2j * np.pi * F0 * dp_arr)  # A1 sign convention: cos + i*sin
    zh_neg = np.conj(zh_pos)                    # session2 a2_mh_twoway_test convention: exp(-i*2pi*f0*d)

    # 3. Direct correlation & phase lock between A1 and physical A2 (same HeLa-hit events)
    phase_diff_pos = float(wrap_deg(float(np.degrees(np.angle(np.mean(a1_h * np.conj(zh_pos)))))))
    corr_block = {
        "n_events_hitting_dyad": int(np.sum(hit_flag)),
        "n_events_outside_dyad": int(np.sum(~hit_flag)),
        "n_event_dyad_pairs": int(dp_arr.size),
        "corr_a1_re_vs_cos_pyr": round(float(np.corrcoef(a1_h.real, zh_pos.real)[0, 1]), 4),
        "corr_a1_im_vs_plus_sin_pyr": round(float(np.corrcoef(a1_h.imag, zh_pos.imag)[0, 1]), 4),
        "corr_a1_im_vs_minus_sin_pyr": round(float(np.corrcoef(a1_h.imag, zh_neg.imag)[0, 1]), 4),
        "corr_a1_re_vs_minus_sin_pyr": round(float(np.corrcoef(a1_h.real, zh_neg.imag)[0, 1]), 4),
        "corr_a1_im_vs_cos_pyr": round(float(np.corrcoef(a1_h.imag, zh_pos.real)[0, 1]), 4),
        "mean_phase_diff_arg_a1_conj_a2pos_deg": round(phase_diff_pos, 2),
        "sign_convention_note": (
            "session2 a2_mh_twoway_test uses exp(-i*2*pi*f0*d) = cos - i*sin, which is the exact "
            "complex conjugate of A1's cos + i*sin projection; conjugating A2 angles maps them onto A1's frame."
        ),
    }

    # 4. Event-level A1 contrast inside vs outside HeLa dyads + A2_pos breakdowns
    a1_vs_a2_subsets = {
        "p_2ndC_hela_hit": round(float(np.mean(y[hit_flag])), 4),
        "p_2ndC_non_hela_hit": round(float(np.mean(y[~hit_flag])), 4),
        "a1_hela_hit_all": _c_stat(a1_h),
        "a1_hela_hit_1stC": _c_stat(a1_h[y_h == 0]),
        "a1_hela_hit_2ndC": _c_stat(a1_h[y_h == 1]),
        "a1_hela_hit_diff_2nd_minus_1st": _c_diff(a1_h[y_h == 1], a1_h[y_h == 0]),
        "a1_non_hela_hit_diff_2nd_minus_1st": _c_diff(d[(~hit_flag) & (y == 1)], d[(~hit_flag) & (y == 0)]),
        "a2pos_all": _c_stat(zh_pos),
        "a2pos_1stC": _c_stat(zh_pos[y_h == 0]),
        "a2pos_2ndC": _c_stat(zh_pos[y_h == 1]),
        "a2pos_diff_2nd_minus_1st": _c_diff(zh_pos[y_h == 1], zh_pos[y_h == 0]),
        "a2pos_plus_diff_2nd_minus_1st": _c_diff(zh_pos[(s_h == 0) & (y_h == 1)], zh_pos[(s_h == 0) & (y_h == 0)]),
        "a2pos_minus_diff_2nd_minus_1st": _c_diff(zh_pos[(s_h == 1) & (y_h == 1)], zh_pos[(s_h == 1) & (y_h == 0)]),
        "a2pos_acca_diff_2nd_minus_1st": _c_diff(zh_pos[(m_h == MOTIF_ACCA) & (y_h == 1)], zh_pos[(m_h == MOTIF_ACCA) & (y_h == 0)]),
        "a2pos_gcca_diff_2nd_minus_1st": _c_diff(zh_pos[(m_h == MOTIF_GCCA) & (y_h == 1)], zh_pos[(m_h == MOTIF_GCCA) & (y_h == 0)]),
    }

    # 5. Direct binned P(2nd-C) by physical A2 cos/sin and map-free A1 Re/Im
    binned_p2 = {}
    for nm, sc in (("a2_cos_pyr", zh_pos.real), ("a2_sin_pyr", zh_pos.imag)):
        hi = sc > 0.5
        lo = sc < -0.5
        p_hi = float(np.mean(y_h[hi]))
        p_lo = float(np.mean(y_h[lo]))
        binned_p2[nm] = {
            "n_hi_gt_0p5": int(np.sum(hi)), "p2_hi_pct": round(100.0 * p_hi, 2),
            "n_lo_lt_m0p5": int(np.sum(lo)), "p2_lo_pct": round(100.0 * p_lo, 2),
            "diff_hi_minus_lo_pp": round(100.0 * (p_hi - p_lo), 2),
        }
    for nm, sc in (("a1_re_all74k", d.real), ("a1_im_all74k", d.imag)):
        q25, q75 = np.percentile(sc, [25, 75])
        hi_q = sc >= q75
        lo_q = sc <= q25
        hi_h = sc > 0.0
        binned_p2[nm] = {
            "p2_q4_pct": round(100.0 * float(np.mean(y[hi_q])), 2),
            "p2_q1_pct": round(100.0 * float(np.mean(y[lo_q])), 2),
            "diff_q4_minus_q1_pp": round(100.0 * float(np.mean(y[hi_q]) - np.mean(y[lo_q])), 2),
            "p2_gt0_pct": round(100.0 * float(np.mean(y[hi_h])), 2),
            "p2_le0_pct": round(100.0 * float(np.mean(y[~hi_h])), 2),
            "diff_gt0_minus_le0_pp": round(100.0 * float(np.mean(y[hi_h]) - np.mean(y[~hi_h])), 2),
        }

    # 6. Joint OLS of y on standardized [A2_cos, A2_sin, A1_re, A1_im] on HeLa hits
    X = np.column_stack([
        hit_a2_pos[hit_flag].real,
        hit_a2_pos[hit_flag].imag,
        d[hit_flag].real,
        d[hit_flag].imag,
    ])
    Xz = (X - X.mean(axis=0)) / X.std(axis=0)
    Xz1 = np.column_stack([np.ones(Xz.shape[0], dtype=np.float64), Xz])
    yh = y[hit_flag].astype(np.float64)
    beta = np.linalg.lstsq(Xz1, yh, rcond=None)[0]
    resid = yh - Xz1 @ beta
    se = np.sqrt(np.diag(np.linalg.inv(Xz1.T @ Xz1) * float(np.var(resid))))
    joint_ols = {}
    for nm, bv, sv in zip(("intercept", "A2_cos", "A2_sin", "A1_re", "A1_im"), beta, se):
        joint_ols[nm] = {
            "beta": round(float(bv), 5),
            "se": round(float(sv), 5),
            "z": round(float(bv / sv), 2),
        }

    out = {
        "gate": "G2b_A1_A2_ALIGNMENT_DIAGNOSTIC",
        "split_scope": "human_DEV_11_odd_autosomes_ONLY",
        "n_matched_dev": int(y.size),
        "twin_control_neutrality": twin_neutrality,
        "a1_unweighted_summary": a1_unweighted,
        "a1_vs_a2_correlation_and_sign": corr_block,
        "a1_vs_a2_subsets": a1_vs_a2_subsets,
        "binned_p2_ndc_share": binned_p2,
        "joint_ols_hela_hits_unclustered": {
            "n_events": int(yh.size),
            "note": "Descriptive unclustered OLS comparing standardized A2 and A1 axes on identical HeLa-hit events.",
            "terms": joint_ols,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {OUT_JSON}")
    print(f"  phase diff arg(A1*conj(A2pos)) = {phase_diff_pos:+.2f} deg | "
          f"r(Re,cos)={corr_block['corr_a1_re_vs_cos_pyr']}, r(Im,+sin)={corr_block['corr_a1_im_vs_plus_sin_pyr']}")
    print(f"  Joint OLS z: A2_cos={joint_ols['A2_cos']['z']:+.2f}, A2_sin={joint_ols['A2_sin']['z']:+.2f}, "
          f"A1_re={joint_ols['A1_re']['z']:+.2f}, A1_im={joint_ols['A1_im']['z']:+.2f}")


if __name__ == "__main__":
    main()
