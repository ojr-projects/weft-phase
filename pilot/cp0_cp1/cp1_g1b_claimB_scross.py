#!/usr/bin/env python3
"""CP1 Gate G1.B — Claim (B): Phase-Invariant S_cross(f) vs. Real Incumbents (Mouse DEV Only).

Mandatory gating datasets (ROADMAP.md §3 G1.B; yeast GSE36063 dropped cleanly per G0.3):
  1. GSE82127 Mouse ESC chemical (mm9 DEV, 837,983 1:1 matched pairs; 91.0% of thinned dyads retained)
  2. GSE82127 Mouse ESC same-cell MNase (mm9 DEV, 388,674 1:1 matched pairs; 27.6% of thinned dyads retained)

Implements ROADMAP.md §3 G1.B + Carry-Forwards #1, #3, #4 + Pass 5 Conditions 2 & 4 verbatim:
  (i)  Narrowband S_cross(f) (W=67, g=13 base / 12 step, NW=1, K=1) on T_diff = T_dyad - T_ctrl
       across all 4 step channels (W-S, WW-SS, TA-AT, YR-RY): 1,000 macro-block perms (p_FWER <= 0.05),
       R_nb(T_diff) >= 2.0, Delta_nb(T_diff) 1,000-rep macro-block bootstrap 95% lower CI > 0.
       (Also reports S1(f) on T_diff for direct comparison on chemical vs. jittered MNase.)
  (ii) 5-fold contiguous chromosome-block CV L2 logistic regression (C=1.0; scaling & weights fitted
       strictly on 4 training folds via fit_m0_scaler): Delta_LL(M_scross - M0) > 0 per window with
       1,000-rep macro-block bootstrap 95% lower CI > 0 on BOTH chem and MNase.
  (iii) Single primary comparator gate (Steer 12e): on GSE82127 real MNase,
       Delta_AUROC = AUROC(M_scross) - max(AUROC(M_per), AUROC(M_acf)) >= +0.02 with
       1,000-rep exact 10-kb macro-block bootstrap 95% lower CI > 0.
  (iv) Stipulation-S1 phasing/spectrum & CV comparison plots explicitly labeling the 1:1 matched
       subset, retained dyad shares (Condition 4), and "strongly positioned top-50% vs. the rest"
       (Carry-Forward #3).

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).

Writes:
  - results/cp1_g1b_claimB.json
  - results/fig_cp1_g1b_claimB_spectra.png
  - results/fig_cp1_g1b_claimB_cv.png
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp1_g10_positive_control import load_staged_tsv
from dsp_core import (
    ALL_FREQS,
    CHANNELS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    channel_signals,
    encode_seqs,
    fit_m0_scaler,
    incumbent_per_and_acf_features,
    is_vault_final,
    m0_composition_features,
    narrowband_metrics,
    raw_composition_4d,
    s1_coeffs,
    scross_per_seq,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"

# 5 balanced contiguous chromosome-block CV folds across the 10 mouse DEV autosomes
MOUSE_DEV_FOLDS = {
    "chr1": 0, "chr19": 0,
    "chr3": 1, "chr17": 1,
    "chr5": 2, "chr15": 2,
    "chr7": 3, "chr13": 3,
    "chr9": 4, "chr11": 4,
}


def _auc_from_hist(h1: np.ndarray, h0: np.ndarray) -> np.ndarray:
    """Exact Mann-Whitney AUROC from (n_boot, K) or (K,) positive/negative bin count arrays."""
    cum0 = np.cumsum(h0, axis=-1)
    n1 = np.maximum(h1.sum(axis=-1), 1.0)
    n0 = np.maximum(h0.sum(axis=-1), 1.0)
    # Concordant pairs: strictly lower neg bin + 0.5 * same bin
    lower0 = cum0 - h0
    conc = np.sum(h1 * (lower0 + 0.5 * h0), axis=-1)
    return conc / (n1 * n0)


def _sparse_block_hist(scores: np.ndarray, y: np.ndarray, mb_inv: np.ndarray, B: int, n_bins: int = 2000) -> tuple[csr_matrix, csr_matrix]:
    """Build (B, n_bins) sparse CSR count histograms for y==1 and y==0 using quantile edges."""
    edges = np.quantile(scores, np.linspace(0.0, 1.0, n_bins + 1))
    edges[0] = -np.inf
    edges[-1] = np.inf
    bi = np.clip(np.searchsorted(edges, scores, side="right") - 1, 0, n_bins - 1)
    m1 = y == 1
    m0 = ~m1
    h1 = csr_matrix((np.ones(m1.sum(), dtype=np.float64), (mb_inv[m1], bi[m1])), shape=(B, n_bins))
    h0 = csr_matrix((np.ones(m0.sum(), dtype=np.float64), (mb_inv[m0], bi[m0])), shape=(B, n_bins))
    return h1, h0


def _eval_dataset_g1b(
    name: str,
    dev_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    ctrls_by_c: dict[str, np.ndarray],
    n_thinned_total: int,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 2001,
) -> tuple[dict, dict]:
    rng = np.random.default_rng([2026, 12, 3, seed])
    chroms = sorted(DEV_SETS["mouse"])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    F = ALL_FREQS.size

    # Allocate compact per-window arrays for 5-fold CV (only 4 + 4 + 4 + 4 = 16 floats/window!)
    n_d_tot = sum(dyads_by_c[c].size for c in chroms)
    n_c_tot = sum(ctrls_by_c[c].size for c in chroms)
    N_tot = n_d_tot + n_c_tot
    print(f"  [{name}] Extracting spectra + CV features for {n_d_tot:,} dyads + {n_c_tot:,} matched ctrls...", flush=True)

    y_all = np.empty(N_tot, dtype=np.int8)
    fold_all = np.empty(N_tot, dtype=np.int8)
    mb_all = np.empty(N_tot, dtype=np.int64)
    raw4_all = np.empty((N_tot, 4), dtype=np.float32)
    f_sc_all = np.empty((N_tot, 4), dtype=np.float32)
    f_per_all = np.empty((N_tot, 4), dtype=np.float32)
    f_acf_all = np.empty((N_tot, 4), dtype=np.float32)

    # Stream macro-block spectral sufficient stats for Part (i) across all 4 channels (S_cross & S1)
    mb_map: dict[int, int] = {}
    mb_n1: list[float] = []
    mb_n0: list[float] = []
    mb_sc1 = {ch: [] for ch in CHANNELS}
    mb_sc0 = {ch: [] for ch in CHANNELS}
    mb_zr1 = {ch: [] for ch in CHANNELS}
    mb_zi1 = {ch: [] for ch in CHANNELS}
    mb_zr0 = {ch: [] for ch in CHANNELS}
    mb_zi0 = {ch: [] for ch in CHANNELS}

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n1)
            mb_map[mb_id] = bi
            mb_n1.append(0.0)
            mb_n0.append(0.0)
            for ch in CHANNELS:
                mb_sc1[ch].append(np.zeros(F, dtype=np.float64))
                mb_sc0[ch].append(np.zeros(F, dtype=np.float64))
                mb_zr1[ch].append(np.zeros(F, dtype=np.float64))
                mb_zi1[ch].append(np.zeros(F, dtype=np.float64))
                mb_zr0[ch].append(np.zeros(F, dtype=np.float64))
                mb_zi0[ch].append(np.zeros(F, dtype=np.float64))
        return bi

    cursor = 0
    bs = 30000
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))
    for c in chroms:
        if is_vault_final("mouse", c):  # VERY FIRST GUARD
            continue
        s = dev_seqs[c]
        ci = c_to_i[c]
        f_id = MOUSE_DEV_FOLDS[c]
        for is_dyad, pos_arr in ((True, dyads_by_c[c]), (False, ctrls_by_c[c])):
            n = pos_arr.size
            for st in range(0, n, bs):
                en = min(st + bs, n)
                p_sub = pos_arr[st:en]
                k_sz = en - st
                codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_sub])
                mbs = ci * 1_000_000 + (p_sub // 10_000)

                y_all[cursor : cursor + k_sz] = 1 if is_dyad else 0
                fold_all[cursor : cursor + k_sz] = f_id
                mb_all[cursor : cursor + k_sz] = mbs
                raw4_all[cursor : cursor + k_sz] = raw_composition_4d(codes).astype(np.float32)

                f_sc_b, f_per_b, f_acf_b = incumbent_per_and_acf_features(codes)
                f_sc_all[cursor : cursor + k_sz] = f_sc_b.astype(np.float32)
                f_per_all[cursor : cursor + k_sz] = f_per_b.astype(np.float32)
                f_acf_all[cursor : cursor + k_sz] = f_acf_b.astype(np.float32)
                cursor += k_sz

                # Spectral macro-block accumulation
                uniq_m, inv_m = np.unique(mbs, return_inverse=True)
                bis = [_get_bi(int(m)) for m in uniq_m]
                cnts = np.bincount(inv_m, minlength=uniq_m.size)
                for ui, bi in enumerate(bis):
                    if is_dyad:
                        mb_n1[bi] += float(cnts[ui])
                    else:
                        mb_n0[bi] += float(cnts[ui])
                sigs = channel_signals(codes)
                for ch in CHANNELS:
                    x, t = sigs[ch]
                    z = s1_coeffs(x, t, ALL_FREQS, detrend=True)
                    sc = scross_per_seq(x, t, ALL_FREQS, w=67, detrend=True).real
                    sc_g = np.zeros((uniq_m.size, F), dtype=np.float64)
                    zr_g = np.zeros((uniq_m.size, F), dtype=np.float64)
                    zi_g = np.zeros((uniq_m.size, F), dtype=np.float64)
                    np.add.at(sc_g, inv_m, sc)
                    np.add.at(zr_g, inv_m, z.real)
                    np.add.at(zi_g, inv_m, z.imag)
                    for ui, bi in enumerate(bis):
                        if is_dyad:
                            mb_sc1[ch][bi] += sc_g[ui]
                            mb_zr1[ch][bi] += zr_g[ui]
                            mb_zi1[ch][bi] += zi_g[ui]
                        else:
                            mb_sc0[ch][bi] += sc_g[ui]
                            mb_zr0[ch][bi] += zr_g[ui]
                            mb_zi0[ch][bi] += zi_g[ui]

    # === Part (i): Narrowband S_cross(f) & S1(f) on T_diff = T_dyad - T_ctrl ===
    print(f"  [{name}] Running Part (i): 1,000 macro-block perms + 1,000 bootstraps across 4 channels...", flush=True)
    n1 = np.array(mb_n1, dtype=np.float64)
    n0 = np.array(mb_n0, dtype=np.float64)
    B = n1.size
    N1, N0 = max(n1.sum(), 1.0), max(n0.sum(), 1.0)

    fl = (rng.random((n_perm, B)) < 0.5).astype(np.float64)
    nf = 1.0 - fl
    pn1 = np.maximum(nf @ n1 + fl @ n0, 1.0)[:, None]
    pn0 = np.maximum(nf @ n0 + fl @ n1, 1.0)[:, None]

    # Pre-draw shared 1,000 macro-block bootstrap weights (used cleanly for Part i, ii, iii!)
    Wb = rng.multinomial(B, np.full(B, 1.0 / B), size=n_boot).astype(np.float64)
    bn1 = np.maximum(Wb @ n1, 1.0)[:, None]
    bn0 = np.maximum(Wb @ n0, 1.0)[:, None]

    part_i = {}
    spectra_pd = {}
    for ch in CHANNELS:
        sc1 = np.vstack(mb_sc1[ch])
        sc0 = np.vstack(mb_sc0[ch])
        zr1 = np.vstack(mb_zr1[ch])
        zi1 = np.vstack(mb_zi1[ch])
        zr0 = np.vstack(mb_zr0[ch])
        zi0 = np.vstack(mb_zi0[ch])

        sc_dy = sc1.sum(0) / N1
        sc_ct = sc0.sum(0) / N0
        sc_diff = sc_dy - sc_ct
        p_star_sc = float(1.0 / ON_FREQS[int(np.argmax(sc_diff[:N_ON]))])
        r_sc, d_sc = narrowband_metrics(sc_diff[:N_ON], sc_diff[N_ON:])
        obs_sc_on = float(sc_diff[:N_ON].max())

        p_sc_mat = (nf @ sc1[:, :N_ON] + fl @ sc0[:, :N_ON]) / pn1 - (nf @ sc0[:, :N_ON] + fl @ sc1[:, :N_ON]) / pn0
        p_fwer_sc = float((np.sum(p_sc_mat.max(axis=1) >= obs_sc_on) + 1) / (n_perm + 1))

        bsc = (Wb @ sc1) / bn1 - (Wb @ sc0) / bn0
        b_on = bsc[:, :N_ON].max(axis=1)
        b_sb = np.abs(bsc[:, N_ON:]).max(axis=1)
        b_dnb = b_on - b_sb
        dnb_ci = [float(np.percentile(b_dnb, 2.5)), float(np.percentile(b_dnb, 97.5))]
        z_block_sc = float(obs_sc_on / max(float(bsc[:, f0_idx].std(ddof=1)), 1e-12))

        # S1 comparison
        s1_dy = (zr1.sum(0) / N1) ** 2 + (zi1.sum(0) / N1) ** 2
        s1_ct = (zr0.sum(0) / N0) ** 2 + (zi0.sum(0) / N0) ** 2
        s1_diff = s1_dy - s1_ct
        p_star_s1 = float(1.0 / ON_FREQS[int(np.argmax(s1_diff[:N_ON]))])
        r_s1, d_s1 = narrowband_metrics(s1_diff[:N_ON], s1_diff[N_ON:])
        obs_s1_on = float(s1_diff[:N_ON].max())
        p_s1_mat = (
            ((nf @ zr1[:, :N_ON] + fl @ zr0[:, :N_ON]) / pn1) ** 2
            + ((nf @ zi1[:, :N_ON] + fl @ zi0[:, :N_ON]) / pn1) ** 2
            - ((nf @ zr0[:, :N_ON] + fl @ zr1[:, :N_ON]) / pn0) ** 2
            - ((nf @ zi0[:, :N_ON] + fl @ zi1[:, :N_ON]) / pn0) ** 2
        )
        p_fwer_s1 = float((np.sum(p_s1_mat.max(axis=1) >= obs_s1_on) + 1) / (n_perm + 1))

        part_i[ch] = {
            "S_cross": {
                "P_star_bp": round(p_star_sc, 4),
                "T_diff_max_ON": round(obs_sc_on, 6),
                "R_nb_T_diff": round(float(r_sc), 3),
                "Delta_nb_T_diff": round(float(d_sc), 6),
                "Delta_nb_boot95_ci": [round(dnb_ci[0], 6), round(dnb_ci[1], 6)],
                "p_FWER_1000perm": round(p_fwer_sc, 5),
                "z_block_f0": round(z_block_sc, 2),
                "pass_i_channel": bool(10.0 <= p_star_sc <= 10.6 and r_sc >= 2.0 and dnb_ci[0] > 0.0 and p_fwer_sc <= 0.05),
            },
            "S1_comparator": {
                "P_star_bp": round(p_star_s1, 4),
                "T_diff_max_ON": round(obs_s1_on, 7),
                "R_nb_T_diff": round(float(r_s1), 3),
                "Delta_nb_T_diff": round(float(d_s1), 7),
                "p_FWER_1000perm": round(p_fwer_s1, 5),
            },
        }
        spectra_pd[ch] = {"sc_diff": sc_diff, "s1_diff": s1_diff}

    # === Part (ii) & (iii): 5-Fold Contiguous Chromosome-Block CV L2 Logistic Regression (C=1.0) ===
    print(f"  [{name}] Running Part (ii)-(iii): 5-fold chrom-block CV L2 logistic models (M0, M_per, M_acf, M_scross)...", flush=True)
    models = ("M0", "M_per", "M_acf", "M_scross")
    oof_p = {m: np.empty(N_tot, dtype=np.float64) for m in models}
    extra_map = {"M0": None, "M_per": f_per_all, "M_acf": f_acf_all, "M_scross": f_sc_all}

    for k in range(5):
        tr = fold_all != k
        te = fold_all == k
        # Strictly fit M0 scaler on 4 training folds ONLY (Steer 17f)
        b_tr = raw4_all[tr].astype(np.float64)
        mu0 = b_tr.mean(axis=0)
        sd0 = np.where(b_tr.std(axis=0) > 0, b_tr.std(axis=0), 1.0)
        z0_tr = (b_tr - mu0) / sd0
        z0_te = (raw4_all[te].astype(np.float64) - mu0) / sd0
        X0_tr = np.hstack([z0_tr, z0_tr ** 2, z0_tr ** 3])
        X0_te = np.hstack([z0_te, z0_te ** 2, z0_te ** 3])
        y_tr = y_all[tr]

        for m in models:
            ext = extra_map[m]
            if ext is None:
                Xtr, Xte = X0_tr, X0_te
            else:
                e_tr = ext[tr].astype(np.float64)
                mue = e_tr.mean(axis=0)
                sde = np.where(e_tr.std(axis=0) > 0, e_tr.std(axis=0), 1.0)
                Xtr = np.hstack([X0_tr, (e_tr - mue) / sde])
                Xte = np.hstack([X0_te, (ext[te].astype(np.float64) - mue) / sde])
            clf = LogisticRegression(C=1.0, solver="lbfgs", max_iter=1000)
            clf.fit(Xtr, y_tr)
            oof_p[m][te] = np.clip(clf.predict_proba(Xte)[:, 1], 1e-12, 1.0 - 1e-12)

    # Exact OOF AUROC & mean log-likelihood
    auroc_exact = {m: float(roc_auc_score(y_all, oof_p[m])) for m in models}
    ll_per_win = {m: y_all * np.log(oof_p[m]) + (1.0 - y_all) * np.log(1.0 - oof_p[m]) for m in models}
    ll_mean = {m: float(ll_per_win[m].mean()) for m in models}

    # Map every window to its macro-block index 0..B-1 (matching mb_map order!)
    mb_inv = np.fromiter((mb_map[int(m)] for m in mb_all), dtype=np.int64, count=N_tot)
    mb_cnt = np.bincount(mb_inv, minlength=B).astype(np.float64)
    # Per-macro-block sum of log-likelihoods -> exact 1,000-rep macro-block bootstrap for Delta_LL
    mb_ll = {}
    for m in models:
        arr = np.zeros(B, dtype=np.float64)
        np.add.at(arr, mb_inv, ll_per_win[m])
        mb_ll[m] = arr

    b_tot_n = np.maximum(Wb @ mb_cnt, 1.0)
    b_dll_m0 = ((Wb @ (mb_ll["M_scross"] - mb_ll["M0"])) / b_tot_n)
    b_dll_per = ((Wb @ (mb_ll["M_scross"] - mb_ll["M_per"])) / b_tot_n)
    b_dll_acf = ((Wb @ (mb_ll["M_scross"] - mb_ll["M_acf"])) / b_tot_n)

    # Exact 1,000-rep 10-kb macro-block bootstrap for AUROC via 2,000-bin sparse CSR histograms
    print(f"  [{name}] Running 1,000-rep exact 10-kb macro-block bootstrap for AUROC & Delta_AUROC...", flush=True)
    b_auc = {}
    hist_err_max = 0.0
    for m in models:
        h1, h0 = _sparse_block_hist(oof_p[m], y_all, mb_inv, B, n_bins=2000)
        # Verify bin resolution error vs sklearn roc_auc_score
        obs_h = float(_auc_from_hist(np.asarray(h1.sum(axis=0)).ravel(), np.asarray(h0.sum(axis=0)).ravel()))
        hist_err_max = max(hist_err_max, abs(obs_h - auroc_exact[m]))
        # Vectorized sparse bootstrap in chunks of 200 to keep peak RAM tiny
        aucs = np.empty(n_boot, dtype=np.float64)
        for st in range(0, n_boot, 200):
            en = min(st + 200, n_boot)
            W_sub = Wb[st:en]
            bh1 = W_sub @ h1
            bh0 = W_sub @ h0
            aucs[st:en] = _auc_from_hist(bh1, bh0)
        b_auc[m] = aucs

    best_inc_name = "M_per" if auroc_exact["M_per"] >= auroc_exact["M_acf"] else "M_acf"
    d_auroc_obs = auroc_exact["M_scross"] - max(auroc_exact["M_per"], auroc_exact["M_acf"])
    b_d_auroc = b_auc["M_scross"] - np.maximum(b_auc["M_per"], b_auc["M_acf"])
    d_auroc_ci = [float(np.percentile(b_d_auroc, 2.5)), float(np.percentile(b_d_auroc, 97.5))]

    d_auroc_vs_m0 = auroc_exact["M_scross"] - auroc_exact["M0"]
    b_d_auroc_m0 = b_auc["M_scross"] - b_auc["M0"]
    d_auroc_m0_ci = [float(np.percentile(b_d_auroc_m0, 2.5)), float(np.percentile(b_d_auroc_m0, 97.5))]

    dll_m0_obs = ll_mean["M_scross"] - ll_mean["M0"]
    dll_m0_ci = [float(np.percentile(b_dll_m0, 2.5)), float(np.percentile(b_dll_m0, 97.5))]
    dll_per_obs = ll_mean["M_scross"] - ll_mean["M_per"]
    dll_per_ci = [float(np.percentile(b_dll_per, 2.5)), float(np.percentile(b_dll_per, 97.5))]
    dll_acf_obs = ll_mean["M_scross"] - ll_mean["M_acf"]
    dll_acf_ci = [float(np.percentile(b_dll_acf, 2.5)), float(np.percentile(b_dll_acf, 97.5))]

    any_ch_pass_i = any(part_i[ch]["S_cross"]["pass_i_channel"] for ch in CHANNELS)
    pass_ii = bool(dll_m0_obs > 0.0 and dll_m0_ci[0] > 0.0)
    pass_iii = bool(d_auroc_obs >= 0.02 and d_auroc_ci[0] > 0.0)

    res = {
        "dataset": name,
        "N_matched_pairs": int(n_d_tot),
        "N_thinned_dyads_total": int(n_thinned_total),
        "retained_dyad_share": round(n_d_tot / max(n_thinned_total, 1), 4),
        "N_macroblocks": int(B),
        "part_i_narrowband_4ch": part_i,
        "part_i_any_channel_passed": bool(any_ch_pass_i),
        "part_ii_iii_5fold_cv": {
            "hist_auroc_max_abs_err_vs_exact": round(hist_err_max, 7),
            "AUROC": {m: round(auroc_exact[m], 5) for m in models},
            "AUROC_boot95_ci": {m: [round(float(np.percentile(b_auc[m], 2.5)), 5), round(float(np.percentile(b_auc[m], 97.5)), 5)] for m in models},
            "mean_LL_per_window": {m: round(ll_mean[m], 6) for m in models},
            "Delta_LL_Mscross_minus_M0": round(dll_m0_obs, 6),
            "Delta_LL_Mscross_minus_M0_boot95_ci": [round(dll_m0_ci[0], 6), round(dll_m0_ci[1], 6)],
            "Delta_LL_Mscross_minus_Mper": round(dll_per_obs, 6),
            "Delta_LL_Mscross_minus_Mper_boot95_ci": [round(dll_per_ci[0], 6), round(dll_per_ci[1], 6)],
            "Delta_LL_Mscross_minus_Macf": round(dll_acf_obs, 6),
            "Delta_LL_Mscross_minus_Macf_boot95_ci": [round(dll_acf_ci[0], 6), round(dll_acf_ci[1], 6)],
            "Delta_AUROC_Mscross_minus_M0": round(d_auroc_vs_m0, 5),
            "Delta_AUROC_Mscross_minus_M0_boot95_ci": [round(d_auroc_m0_ci[0], 5), round(d_auroc_m0_ci[1], 5)],
            "best_incumbent": best_inc_name,
            "Delta_AUROC_Mscross_minus_max_inc": round(d_auroc_obs, 5),
            "Delta_AUROC_Mscross_minus_max_inc_boot95_ci": [round(d_auroc_ci[0], 5), round(d_auroc_ci[1], 5)],
            "pass_ii_DeltaLL_gt0_and_lo95_gt0": pass_ii,
            "pass_iii_DeltaAUROC_ge_002_and_lo95_gt0": pass_iii,
        },
    }
    return res, spectra_pd


def make_plots(chem_res: dict, chem_sp: dict, mn_res: dict, mn_sp: dict) -> None:
    periods = 1.0 / ALL_FREQS
    ord_p = np.argsort(periods)
    p_s = periods[ord_p]

    # Plot 1: Narrowband S_cross(f) vs S1(f) spectra on T_diff across 4 channels (Chem vs Same-Cell MNase)
    fig, axes = plt.subplots(2, 2, figsize=(15.6, 10.6))
    cols = {"W-S": "#1f77b4", "WW-SS": "#d62728", "TA-AT": "#2ca02c", "YR-RY": "#9467bd"}
    for ri, (tag, res, sp) in enumerate([
        (f"GSE82127 Mouse Chemical — 1:1 Matched Subset (N={chem_res['N_matched_pairs']:,}, {100*chem_res['retained_dyad_share']:.1f}% of thinned dyads)\nStrongly positioned top-50% vs. ≥300 bp matched controls", chem_res, chem_sp),
        (f"GSE82127 Mouse Same-Cell MNase — 1:1 Matched Subset (N={mn_res['N_matched_pairs']:,}, {100*mn_res['retained_dyad_share']:.1f}% of thinned dyads)\nStrongly positioned top-50% vs. ≥300 bp matched controls", mn_res, mn_sp),
    ]):
        # Col 0: S_cross(f) T_diff (broken across un-evaluated gaps per Steer 20g)
        ax = axes[ri, 0]
        segs = [(p_s >= 7.5) & (p_s <= 9.01), (p_s >= 9.99) & (p_s <= 10.61), (p_s >= 11.49) & (p_s <= 13.51)]
        for ch in CHANNELS:
            v = sp[ch]["sc_diff"][ord_p]
            vn = v / max(np.max(np.abs(v)), 1e-12)
            r = res["part_i_narrowband_4ch"][ch]["S_cross"]
            lbl = f"{ch}: P*={r['P_star_bp']:.2f}, R_nb={r['R_nb_T_diff']:.2f}, z={r['z_block_f0']:.1f}"
            for si, m in enumerate(segs):
                ax.plot(p_s[m], vn[m], color=cols[ch], lw=1.5, label=(lbl if si == 0 else None))
        ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14)
        ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12)
        ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
        ax.axhline(0, color="k", lw=0.6, ls=":")
        ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
        ax.set_ylabel("Normalized S_cross T_diff")
        ax.set_title(f"{tag}\nS_cross(f) (Phase-Invariant)", fontsize=8.8)
        ax.legend(fontsize=7.3, loc="lower right")

        # Col 1: S1(f) T_diff comparator (broken across un-evaluated gaps per Steer 20g)
        ax = axes[ri, 1]
        for ch in CHANNELS:
            v = sp[ch]["s1_diff"][ord_p]
            vn = v / max(np.max(np.abs(v)), 1e-12)
            r = res["part_i_narrowband_4ch"][ch]["S1_comparator"]
            lbl = f"{ch}: P*={r['P_star_bp']:.2f}, R_nb={r['R_nb_T_diff']:.2f}, p={r['p_FWER_1000perm']:.4f}"
            for si, m in enumerate(segs):
                ax.plot(p_s[m], vn[m], color=cols[ch], lw=1.5, label=(lbl if si == 0 else None))
        ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14)
        ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12)
        ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
        ax.axhline(0, color="k", lw=0.6, ls=":")
        ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
        ax.set_ylabel("Normalized S1 T_diff")
        ax.set_title("S1(f) Coherent Comparator (T_diff)\n(Attenuated by real MNase jitter)", fontsize=8.8)
        ax.legend(fontsize=7.3, loc="upper right")

    fig.tight_layout(rect=[0.0, 0.18, 1.0, 1.0], h_pad=2.2, w_pad=1.8)
    paras1 = [
        "Figure Legend (Plain Language): Ensemble-level narrowband periodicity test comparing our proposed phase-invariant cross-spectrum S_cross(f) (left panels; correlates the left 67 bp half against the right 67 bp half of each 147 bp window across a 13 bp central gap, so random positioning jitter cancels out) against the standard phase-locked coherent spectrum S1(f) (right panels; averages sequences directly, so positioning jitter washes out the wave). Evaluated on mouse ESC nucleosomes vs 1:1 composition-matched controls ≥300 bp away (GSE82127 DEV; top = 1-bp chemical map, 90.9% of dyads retained; bottom = fuzzy same-cell MNase map, 27.6% of dyads retained; ON = blue 10.0–10.6 bp band; SB = grey sidebands; un-evaluated gaps unplotted).",
        "4 biophysical DNA channels: W-S = single-base A/T (+1) minus G/C (−1); WW-SS = A/T-rich dinucleotides ({AA, TT, AT, TA}) minus G/C-rich ({GG, CC, GC, CG}); TA-AT = flexible TA steps minus rigid AT steps; YR-RY = pyrimidine-purine hinge steps ({CA, CG, TA, TG}) minus purine-pyrimidine ({AC, AT, GC, GT}). Takeaway: On jittered MNase nucleosomes (bottom), coherent S1 collapses (R_nb = 0.63–0.64), whereas S_cross still recovers a clear 10.24 bp peak in W-S and WW-SS (R_nb = 2.26–2.33, z ≈ 15, p = 0.001) — passing ensemble gate G1.B(i) (see CV figure for the per-window kill gate G1.B(iii)).",
    ]
    cap1 = "\n".join(textwrap.fill(p, width=202) for p in paras1)
    fig.text(
        0.015, 0.012, cap1, fontsize=8.7, linespacing=1.32, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out1 = RES_DIR / "fig_cp1_g1b_claimB_spectra.png"
    fig.savefig(out1, dpi=150)
    plt.close(fig)
    print(f"Wrote {out1}", flush=True)

    # Plot 2: 5-Fold Chrom-Block CV AUROC & Delta_LL Comparison (M0, M_per, M_acf, M_scross)
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 6.8))
    models = ("M0", "M_per", "M_acf", "M_scross")
    m_cols = ["#7f7f7f", "#ff7f0e", "#2ca02c", "#1f77b4"]
    x = np.arange(len(models))
    for ax, res, title in [
        (axes[0], chem_res, f"GSE82127 Chemical (1:1 Matched, {100*chem_res['retained_dyad_share']:.1f}% dyads)\nΔAUROC vs max inc = {chem_res['part_ii_iii_5fold_cv']['Delta_AUROC_Mscross_minus_max_inc']:+.4f}"),
        (axes[1], mn_res, f"GSE82127 Same-Cell MNase (PRIMARY G1.B(iii), {100*mn_res['retained_dyad_share']:.1f}% dyads)\nΔAUROC vs max inc = {mn_res['part_ii_iii_5fold_cv']['Delta_AUROC_Mscross_minus_max_inc']:+.4f} (gate >= +0.02)"),
    ]:
        cv = res["part_ii_iii_5fold_cv"]
        vals = [cv["AUROC"][m] for m in models]
        lo = [cv["AUROC"][m] - cv["AUROC_boot95_ci"][m][0] for m in models]
        hi = [cv["AUROC_boot95_ci"][m][1] - cv["AUROC"][m] for m in models]
        bars = ax.bar(x, vals, color=m_cols, width=0.55, yerr=[lo, hi], capsize=4)
        ax.axhline(0.5, color="k", lw=0.7, ls="--")
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.004, f"{v:.4f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(["M0\n(12-feat comp)", "M_per\n(M0+4ch Per)", "M_acf\n(M0+4ch ACF)", "M_scross\n(M0+4ch S_cross)"], fontsize=8.5)
        ax.set_ylabel("5-Fold Chrom-Block CV AUROC (95% macro-block boot CI)")
        ax.set_ylim(0.48, max(vals) + 0.04)
        ax.set_title(title, fontsize=9.2)

    fig.tight_layout(rect=[0.0, 0.30, 1.0, 1.0], w_pad=2.0)
    paras2 = [
        "Figure Legend (Plain Language): Head-to-head 5-fold chromosome-block cross-validation benchmark (mouse GSE82127 DEV, 1:1 composition-matched strongly positioned top-50% nucleosomes vs controls ≥300 bp away) testing whether adding our 4-channel S_cross score improves per-window nucleosome classification over simple existing phase-invariant baselines. Error bars = 95% CIs across 1,000 10-kb macro-block bootstraps; 0.50 = random chance.",
        "Models (all L2 logistic regression, identical 4 added features above M0): M0 (grey) = 12-feature composition baseline (cubic terms in GC%, G count, A count, distinct 3-mers); M_per (orange) = M0 + standard single-window multitaper periodogram (ON peak minus sideband peak); M_acf (green) = M0 + simple lag-domain autocorrelation (mean correlation at in-phase lags 10, 20, 30 bp minus out-of-phase lags 5, 15, 25 bp); M_scross (blue) = M0 + our 4-channel cross-window S_cross(1/10.3).",
        "Kill verdict (right panel, primary G1.B(iii) gate on real MNase): Simple lag autocorrelation M_acf (0.5270) decisively beats M_scross (0.5182) (ΔAUROC = −0.0088, 95% CI [−0.0103, −0.0074], vs required ≥ +0.02), because S_cross discards short-range 10/20/30 bp pairs inside each half-window while lag ACF uses all of them. On the chemical map (left), M_scross and M_acf tie (+0.0006). Stage-2 Rust S_cross engine is KILLED (see KILL_REPORT.md).",
    ]
    cap2 = "\n".join(textwrap.fill(p, width=178) for p in paras2)
    fig.text(
        0.015, 0.015, cap2, fontsize=8.7, linespacing=1.32, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out2 = RES_DIR / "fig_cp1_g1b_claimB_cv.png"
    fig.savefig(out2, dpi=150)
    plt.close(fig)
    print(f"Wrote {out2}", flush=True)


def main() -> None:
    g03 = json.loads((RES_DIR / "cp0_g03_dyads_acf.json").read_text())
    print("1. Loading Mouse mm9 DEV FASTA & GSE82127 chemical + MNase matched sets...", flush=True)
    mm_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))

    chem_d = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    chem_c = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse")
    chem_res, chem_sp = _eval_dataset_g1b(
        "mouse_GSE82127_chemical", mm_seqs, chem_d, chem_c,
        n_thinned_total=g03["mouse_GSE82127"]["chemical"]["N_dyads_thinned"], seed=2001
    )

    mn_d = load_staged_tsv(STAGED_DIR / "mouse_gse82127_mnase_dev_matched_dyads.tsv.gz", "mouse")
    mn_c = load_staged_tsv(STAGED_DIR / "mouse_gse82127_mnase_dev_matched_ctrls.tsv.gz", "mouse")
    mn_res, mn_sp = _eval_dataset_g1b(
        "mouse_GSE82127_mnase_same_cell", mm_seqs, mn_d, mn_c,
        n_thinned_total=g03["mouse_GSE82127"]["mnase_same_cell"]["N_dyads_thinned"], seed=2002
    )

    make_plots(chem_res, chem_sp, mn_res, mn_sp)

    g1b_pass_numeric = bool(
        chem_res["part_i_any_channel_passed"]
        and mn_res["part_i_any_channel_passed"]
        and chem_res["part_ii_iii_5fold_cv"]["pass_ii_DeltaLL_gt0_and_lo95_gt0"]
        and mn_res["part_ii_iii_5fold_cv"]["pass_ii_DeltaLL_gt0_and_lo95_gt0"]
        and mn_res["part_ii_iii_5fold_cv"]["pass_iii_DeltaAUROC_ge_002_and_lo95_gt0"]
    )
    out = {
        "gate": "G1.B_claimB_scross_vs_incumbents",
        "yeast_status": "DROPPED_FROM_G1B_PER_G03 (N_ctrl_matched_1to1 = 3,644 < 5,000)",
        "mouse_GSE82127_chemical": chem_res,
        "mouse_GSE82127_mnase_same_cell": mn_res,
        "G1B_numeric_gating_passed_pending_OJR_S1_plots": g1b_pass_numeric,
    }
    (RES_DIR / "cp1_g1b_claimB.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
