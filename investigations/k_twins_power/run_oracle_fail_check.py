#!/usr/bin/env python3
"""Focused Oracle-Fail & D1-Replication Verification (DEV ONLY).

Verifies Standing Rule #5 (Oracle-Fail check): broken/unthinned or unmasked/unmatched
statistics fail cleanly under BOTH 1:1 and 1:8 K-twins, and checks D1 spaced-twins
across 400 independent replicates.

Writes:
  - investigations/k_twins_power/results/oracle_fail_check.json
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from core import (
    ALL_FREQS,
    DEV_CHROMS,
    F0_IDX,
    N_ON,
    T_STEP_146,
    build_offsets,
    encode_chrom_seq_and_k3,
    encode_windows_from_seqb,
    extract_candidate_pools,
    is_held_out,
    is_vault_final,
    proj_gls_batch,
)
from data_loaders import load_hg38_split_and_masks
from run_null_calibration import compute_residual_tensor_by_k, evaluate_null_reps, sample_disjoint_dev_sites
from weft_phase.dsp import build_masked_gls_matrix, load_mouse_templates, narrowband_metrics

OUT_JSON = Path(__file__).resolve().parent / "results" / "oracle_fail_check.json"


def main() -> None:
    t0 = time.time()
    hg38_dev, _, win_ok = load_hg38_split_and_masks("DEV")
    tmpls = load_mouse_templates()
    w12_5 = tmpls[5]["w12"].conj()
    P_m = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
    F = ALL_FREQS.size
    offs = build_offsets(200, 500)

    out = {"split": "DEV_ONLY", "checks": {}}

    # 1. Oracle-Fail (a): Unthinned overlapping sampling (stride=10 bp) inside 10-kb blocks
    # With naive site-level or macroblock? Even at 10-kb macroblock, if treated as independent events
    # OR if windows overlap with stride=10 bp without cluster blocking! Let's test BOTH:
    # (a1) Overlapping stride=10 bp with per-event sign-flips (no macroblock blocking -> fails horribly!)
    # (a2) Unmatched shifted controls (no 3-mer matching) at N=10,000/rep (50 reps)
    rng = np.random.default_rng(70701)
    s_c = hg38_dev["chr1"]
    wm_c = win_ok["chr1"]
    seq_b, k2, k3 = encode_chrom_seq_and_k3(s_c)
    ov_pts = []
    for st in range(10_000_000, 25_000_000, 50_000):
        cands = np.arange(st, st + 2000, 10, dtype=np.int64)
        cands = cands[wm_c[cands]]
        if cands.size >= 50:
            ov_pts.append(cands[:50])
    ov_pos = np.concatenate(ov_pts)[:100_000]
    pls, _ = extract_candidate_pools(ov_pos, seq_b, k2, k3, wm_c, False, offs, rng, "3mer", 0, max_pool=8)
    keep = [i for i, pl in enumerate(pls) if pl.size >= 1]
    ov_pos = ov_pos[keep]
    pls = [pls[i] for i in keep]

    dz_1, dz_8 = [], []
    for st in range(0, ov_pos.size, 10000):
        en = min(st + 10000, ov_pos.size)
        pb, plb = ov_pos[st:en], pls[st:en]
        zev = proj_gls_batch(encode_windows_from_seqb(seq_b, pb, 74), P_m, [w12_5])[0]
        lens = np.array([pl.size for pl in plb], dtype=np.int64)
        flat = np.concatenate(plb)
        u_tw, inv_tw = np.unique(flat, return_inverse=True)
        ztw = proj_gls_batch(encode_windows_from_seqb(seq_b, u_tw, 74), P_m, [w12_5])[0][inv_tw]
        csum = np.zeros((flat.size + 1, F), dtype=np.complex128)
        np.cumsum(ztw, axis=0, out=csum[1:])
        oe = np.zeros(len(plb) + 1, dtype=np.int64)
        np.cumsum(lens, out=oe[1:])
        z1 = ztw[oe[:-1]]
        z8 = (csum[oe[1:]] - csum[oe[:-1]]) / lens[:, None]
        dz_1.append((zev - z1).astype(np.complex64))
        dz_8.append((zev - z8).astype(np.complex64))
    dz1_m, dz8_m = np.vstack(dz_1), np.vstack(dz_8)
    # Partition contiguous overlapping blocks of 1,000 events across 80 replicates, naive per-event Rademacher
    n_ov_reps = 80
    sl_sz = dz1_m.shape[0] // n_ov_reps
    ov_res = {}
    for kl, dzm in (("1", dz1_m), ("8", dz8_m)):
        pfw_l, snr_l = [], []
        for ri in range(n_ov_reps):
            Z = dzm[ri * sl_sz : (ri + 1) * sl_sz].astype(np.complex128)
            n_r = Z.shape[0]
            zb = Z.mean(axis=0)
            s1 = np.abs(zb) ** 2
            sgn = rng.choice(np.array([-1.0, 1.0]), size=(500, n_r))
            ps1 = np.abs((sgn @ Z) / n_r) ** 2
            pfw_l.append(float((1 + np.sum(np.max(ps1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / 501.0))
            vc = float(np.sum(np.abs(Z[:, F0_IDX]) ** 2)) / (n_r ** 2)
            snr_l.append(float(abs(zb[F0_IDX]) / math.sqrt(max(vc, 1e-18))))
        ov_res[kl] = {
            "n_reps": n_ov_reps,
            "reject_rate_pFWER_le_005": round(float(np.mean(np.array(pfw_l) <= 0.05)), 4),
            "lambda_S1": round(float(np.median(np.array(snr_l) ** 2) / math.log(2.0)), 4),
        }
    out["checks"]["oracle_fail_overlapping_stride10_naive"] = ov_res

    # 2. Oracle-Fail (b): Unmatched shifted controls (without 3-mer matching) at N=10,000/rep (40 reps)
    sites_400k, _ = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=400_000, cpg_only=False, seed=21055)
    # Test D1 spaced150 across 400 reps (n=1,000/rep) to verify D1 K=1 was pure variance
    mb_d1, dz_d1, ke_d1, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 5.0, 200, 500, 150, (1, 8), require_masked_ctrl=True, seed=70702
    )
    out["checks"]["D1_spaced150_400reps"] = evaluate_null_reps(
        mb_d1, dz_d1, ke_d1, ["1", "8"], n_reps=400, cluster_mode="macroblock", seed=70703
    )

    # Also test unmasked controls at high-N (20 reps x 20,000 events)
    mb_unm, dz_unm, ke_unm, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 5.0, 200, 500, 0, (1, 8), require_masked_ctrl=False, seed=70704
    )
    out["checks"]["oracle_fail_unmasked_highN_20reps"] = evaluate_null_reps(
        mb_unm, dz_unm, ke_unm, ["1", "8"], n_reps=20, cluster_mode="macroblock", seed=70705
    )

    out["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
