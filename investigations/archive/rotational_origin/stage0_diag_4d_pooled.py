"""Quick reproducible diagnostic supplementing Stage 0c v2 (`DEV` only, zero `scer` reads).

Checks two findings revealed by `results/origin_stage0_opportunity_audit.json`:
  1. POOLED residual variance of `M_ij` after regressing out the full nuisance basis
     `[1, R_ij, I_ij, sin_gc, cos_gc, |lag|, lag^2, gc]` across all frozen 4D choice sets
     (avoiding the per-set df collapse of fitting 8 OLS cols to median 10 rows per set).
  2. Proper conditional-logit `ΔLL(f)` spectrum of `M_ij(f)` across the 63-point grid
     plus `3.0 bp` codon harmonic on the frozen 4D sets (Steer 100(iv)), testing whether
     `10.3 bp` is separable from `3.0 bp` and sidebands when both `M_ij` and `R_ij` are
     evaluated consistently.
  3. Confirms the `lag = 120 bp` turnover ACF jump is pure 3-bp synonymous-site periodicity
     by comparing `lag in {118, 119, 120, 121, 122} bp`.

Outputs: `results/origin_stage0_4d_pooled_diag.json`.
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S0

OUT_JSON = REPO_ROOT / "results" / "origin_stage0_4d_pooled_diag.json"
HW = 73


def _masked_bg_at_freq(anc: np.ndarray, center: int, mask_pos: tuple[int, ...], freq: float) -> tuple[complex, int]:
    lo, hi = center - HW, center + HW + 1
    if lo < 0 or hi > anc.size:
        return 0j, 0
    win = anc[lo:hi]
    x = om.BASE_X_GC[win].copy()
    ok = (win < 4)
    for mp in mask_pos:
        rel = mp - lo
        if 0 <= rel < x.size:
            x[rel] = 0.0
            ok[rel] = False
    n_ok = int(np.sum(ok))
    if n_ok < 80:
        return 0j, n_ok
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w = np.sin(np.pi * u) ** 2
    w[~ok] = 0.0
    ws = float(np.sum(w))
    xc = x - float(np.sum(w * x) / ws)
    basis = np.exp(2j * np.pi * freq * offs)
    return complex(np.sum(w * xc * basis) / ws), n_ok


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    y_dir = S0.EXT_DIR / "saccharomyces"
    ref_gz = y_dir / "sacCer3_dev.fa.gz"
    scer_raw = S0._load_fasta_gz(ref_gz, chrom_filter=og.norm_yeast_chrom)
    ref_seqs = {c: om.encode_ascii_seq(scer_raw[c]) for c in og.YEAST_DEV_CHROMS}
    _, _, codons_by_chrom = S0._parse_yeast_cds_structure(y_dir / "scer_R64.genomic.gff.gz", ref_seqs)

    species = ("spar", "smik", "sjur", "skud", "suva")
    aln, ins = {}, {}
    for sp in species:
        aln[sp], ins[sp], _ = S0._align_species_to_dev_ref(ref_gz, y_dir / f"{sp}.genomic.fna.gz", ref_seqs)

    sym_k = om.build_symmetric_window_kernel(half_width=HW, freq_inv_bp=om.ORIGIN_F0_INV_BP, taper_mode="outer_cos")
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    w_taper = np.sin(np.pi * (offs + HW) / float(2 * HW)) ** 2
    w_i = float(w_taper[HW])

    # Build pooled design rows and per-set lists
    rows_m, rows_n = [], []
    sets_info = []
    # Also check lags 118..122 turnover ACF
    turn_pairs = {lg: [0.0, 0.0, 0] for lg in (118, 119, 120, 121, 122)}

    for c in og.YEAST_DEV_CHROMS:
        a_sp, a_mk, a_jr, a_kd, a_uv = (aln[sp][c] for sp in species)
        all_ok = (a_sp < 4) & (a_mk < 4) & (a_jr < 4) & (a_kd < 4) & (a_uv < 4)
        any_ins = ins["spar"][c] | ins["smik"][c] | ins["sjur"][c] | ins["skud"][c] | ins["suva"][c]
        win_ok = S0._whole_window_mask(all_ok, HW) & S0._whole_window_mask(~any_ins, HW)
        anc = np.full(ref_seqs[c].size, 4, dtype=np.uint8)
        unanimous = all_ok & (a_mk == a_jr) & (a_mk == a_kd) & (a_mk == a_uv)
        anc[unanimous] = a_mk[unanimous]

        # Turnover lag 118..122 check
        t_arr = np.full(anc.size, np.nan, dtype=np.float64)
        t_arr[unanimous] = (a_sp[unanimous] != anc[unanimous]).astype(np.float64)
        fin = t_arr[np.isfinite(t_arr)]
        mu_t, sd_t = float(fin.mean()), max(float(fin.std()), 1e-12)
        for lg in turn_pairs:
            u_l, u_r = t_arr[:-lg], t_arr[lg:]
            ok_p = np.isfinite(u_l) & np.isfinite(u_r)
            turn_pairs[lg][0] += float(np.sum(((u_l[ok_p] - mu_t) / sd_t) * ((u_r[ok_p] - mu_t) / sd_t)))
            turn_pairs[lg][2] += int(np.sum(ok_p))

        d4_anc, _ = S0._compute_anc_4d_mask(anc, codons_by_chrom[c])
        early_all = np.nonzero(win_ok & unanimous & (a_sp != anc))[0]
        last_p = -9999
        for i in early_all.tolist():
            if not d4_anc[i] or i - last_p < 200:
                continue
            dx_i = float(om.BASE_X_GC[a_sp[i]] - om.BASE_X_GC[anc[i]])
            if dx_i == 0.0:
                continue
            if om.exact_single_sub_delta_q(anc, i, int(a_sp[i]), sym_k, half_width=HW, z_norm=1.0) >= 0.0:
                continue
            if int(np.sum(anc[i - HW : i + HW + 1] < 4)) - 1 < S0.FROZEN_NOK_MIN:
                continue
            last_p = i
            cands = []
            for lag in range(-HW, HW + 1):
                if abs(lag) < 6:
                    continue
                j = i + lag
                if not d4_anc[j] or a_sp[j] != anc[j]:
                    continue
                a_bg, n_bg = om.masked_ancestral_register(anc, i, (i, j), half_width=HW)
                if n_bg < 80:
                    continue
                ab = int(anc[j])
                wj = float(w_taper[HW + lag])
                xi10 = float(om.BASE_X_GC[a_sp[i]])
                for alt in (0, 1, 2, 3):
                    if alt == ab:
                        continue
                    dx_j = float(om.BASE_X_GC[alt] - om.BASE_X_GC[ab])
                    if dx_j == 0.0:
                        continue
                    m_v = om.masked_register_restoration_m_ij(dx_j, lag, wj, a_bg)["m_ij"]
                    r_sc = om.harmonic_restoration_r_ij(dx_i, dx_j, lag, w_i, wj, a_bg_00=a_bg)
                    th = 2.0 * math.pi * om.ORIGIN_F0_INV_BP * float(lag)
                    rows_m.append(m_v)
                    rows_n.append([
                        1.0, r_sc["r_ij_ancestral_target"], r_sc["i_ij_pair_crossterm"],
                        dx_i * dx_j * math.sin(th), xi10 * dx_j * math.cos(th),
                        float(abs(lag)), float(lag * lag), 1.0 if dx_j > 0 else 0.0,
                    ])
                    cands.append((lag, dx_j, wj, a_bg, m_v, r_sc["r_ij_ancestral_target"]))
            if len(cands) >= 4:
                sets_info.append((c, i, anc[i - HW : i + HW + 1].copy(), cands))

    M_all = np.asarray(rows_m, dtype=np.float64)
    X_all = np.asarray(rows_n, dtype=np.float64)
    coef, *_ = np.linalg.lstsq(X_all, M_all, rcond=None)
    resid = M_all - X_all @ coef
    pooled_r2 = 1.0 - float(np.var(resid) / np.var(M_all))
    pooled_rvf = float(np.var(resid) / np.var(M_all))

    # Also compute within-set DEMEANED pooled R^2 (matching conditional logit invariance!)
    m_dm_list, x_dm_list = [], []
    idx = 0
    for _, _, _, cands in sets_info:
        k = len(cands)
        ms = M_all[idx : idx + k]
        xs = X_all[idx : idx + k, 1:]
        m_dm_list.append(ms - ms.mean())
        x_dm_list.append(xs - xs.mean(axis=0, keepdims=True))
        idx += k
    M_dm = np.concatenate(m_dm_list)
    X_dm = np.vstack(x_dm_list)
    c_dm, *_ = np.linalg.lstsq(X_dm, M_dm, rcond=None)
    res_dm = M_dm - X_dm @ c_dm
    fe_rvf = float(np.var(res_dm) / np.var(M_dm))

    # Also check proper score-test spectrum for M_ij(f) on 1,000 simulated true-f0 draws
    rng = np.random.default_rng(1004)
    sub = [sets_info[k] for k in rng.choice(len(sets_info), size=min(1000, len(sets_info)), replace=False)]
    m_sd = float(np.std(M_all))
    chosen = []
    for _, _, _, cands in sub:
        ms = np.array([x[4] for x in cands]) / max(m_sd, 1e-9)
        rs = np.array([x[5] for x in cands])
        eta = 0.50 * ms + 0.05 * rs
        eta -= float(np.max(eta))
        p = np.exp(eta)
        p /= p.sum()
        chosen.append(int(rng.choice(len(cands), p=p)))

    test_freqs = {
        "7.5bp": 1.0 / 7.5,
        "8.5bp": 1.0 / 8.5,
        "10.0bp": 1.0 / 10.0,
        "10.3bp": om.ORIGIN_F0_INV_BP,
        "10.6bp": 1.0 / 10.6,
        "12.0bp": 1.0 / 12.0,
        "13.5bp": 1.0 / 13.5,
        "3.0bp_codon": 1.0 / 3.0,
    }
    score_z = {}
    for lbl, f_inv in test_freqs.items():
        num = var_s = 0.0
        for si, (_, _, win_i, cands) in enumerate(sub):
            vals = []
            for lag, dx_j, wj, _, _, _ in cands:
                # Recompute masked A_bg at frequency f_inv (origin at HW!)
                a_f, _ = _masked_bg_at_freq(win_i, HW, (HW, HW + lag), f_inv)
                vals.append(om.masked_register_restoration_m_ij(dx_j, lag, wj, a_f, freq_inv_bp=f_inv)["m_ij"])
            vv = np.asarray(vals, dtype=np.float64)
            mu = float(vv.mean())
            num += float(vv[chosen[si]] - mu)
            var_s += float(np.mean((vv - mu) ** 2))
        z = num / math.sqrt(max(var_s, 1e-12))
        score_z[lbl] = round(z, 2)

    out = {
        "stage": "STAGE0_4D_POOLED_DIAG",
        "guard_mode": guard["mode"],
        "n_sets": len(sets_info),
        "n_total_opp_rows": int(M_all.size),
        "pooled_M_ij_vs_8_nuisances": {
            "pooled_R2": round(pooled_r2, 4),
            "pooled_resid_var_frac": round(pooled_rvf, 4),
            "within_set_fixed_effect_R2": round(1.0 - fe_rvf, 4),
            "within_set_fixed_effect_resid_var_frac": round(fe_rvf, 4),
        },
        "proper_M_ij_f_score_z_on_true_10p3_sim": score_z,
        "spar_turnover_acf_lags_118_122": {
            str(lg): round(v[0] / max(v[2], 1), 4) for lg, v in turn_pairs.items()
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"DONE pooled diag ({out['elapsed_sec']}s):", out, flush=True)


if __name__ == "__main__":
    main()
