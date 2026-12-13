#!/usr/bin/env python3
"""Step 3: Real-Genome Null Calibration & Twin-Overlap Physics for 1:K K-Twins (DEV ONLY).

Tests whether `Z_event - mean(K twins)` stays strictly calibrated under macro-block
and skewed-donor Rademacher sign-flips despite broken per-event sign symmetry for K > 1.

Designs (all strictly on human DEV autosomes; VAULT_FINAL & VAL_DEV blocked):
  - Design A1: 10-kb macro-blocks, M=5 bp, rank12, +/-[200, 500], 200 disjoint reps + 20 high-N reps
  - Design A2: 10-kb macro-blocks, M=12 bp, rank12, +/-[200, 500], 200 disjoint reps
  - Design B1: Skewed donor clusters (D=120, Kish N_eff~55), M=5 bp, 200 disjoint reps
  - Design B2: Extreme small donor clusters (D=25, Kish N_eff~14), M=5 bp, 200 disjoint reps
  - Design C1/C2: CpG-only 3-mer stratum (+/-[200, 500] & +/-[200, 1500]), equal vs IVW w=K/(K+1)
  - Design D1/D2: Spaced twins (min_twin_sep=150 bp) in +/-[200, 500] & +/-[200, 1500]
  - Design E: Mandatory Oracle-Fail (unmasked controls -> must fail calibration!)
  - Empirical twin-overlap correlation rho(Delta) for Delta in [1..500] bp (M=5 & M=12)

Writes:
  - investigations/k_twins_power/results/null_calibration.json
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2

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
from weft_phase.dsp import build_masked_gls_matrix, encode_seqs, load_mouse_templates, narrowband_metrics

OUT_JSON = Path(__file__).resolve().parent / "results" / "null_calibration.json"
LN2 = math.log(2.0)
CHI2_1_MED = 0.454936400119


def _skew(arr: np.ndarray) -> float:
    if arr.size < 3:
        return 0.0
    c = arr - float(np.mean(arr))
    s2 = float(np.mean(c * c))
    if s2 <= 1e-30:
        return 0.0
    return float(np.mean(c ** 3) / (s2 ** 1.5))


def sample_disjoint_dev_sites(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    n_total: int = 400_000,
    cpg_only: bool = False,
    seed: int = 21001,
) -> tuple[dict[str, np.ndarray], dict]:
    """Sample strictly non-overlapping (D_min >= 200 bp) real DEV sites across all 11 DEV autosomes."""
    rng = np.random.default_rng([2026, 12, 13, seed])
    chroms = sorted(c for c in DEV_CHROMS["human"] if not is_held_out("human", c))
    valid_counts = np.array([int(win_ok[c][80:-80].sum()) for c in chroms], dtype=np.float64)
    quotas = np.maximum((valid_counts / valid_counts.sum() * n_total).astype(np.int64), 1000)

    out: dict[str, np.ndarray] = {}
    tot = 0
    for c, q in zip(chroms, quotas):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        wm = win_ok[c]
        s_c = hg38_dev[c]
        L_c = len(s_c)
        slot_starts = np.arange(1600, L_c - 1600, 250, dtype=np.int64)
        cands = slot_starts + rng.integers(0, 50, size=slot_starts.size)
        cands = cands[wm[cands]]
        if cpg_only and cands.size:
            sb = np.frombuffer(s_c.encode("ascii"), dtype=np.uint8)
            is_cg = ((sb[cands] == ord("C")) & (sb[cands + 1] == ord("G"))) | (
                (sb[cands - 1] == ord("C")) & (sb[cands] == ord("G"))
            )
            cands = cands[is_cg]
        if cands.size > q:
            sel = np.sort(rng.choice(cands, size=int(q), replace=False))
        else:
            sel = cands
        out[c] = sel
        tot += int(sel.size)
    return out, {"n_sites": tot, "cpg_only": cpg_only}


def compute_residual_tensor_by_k(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    sites_by_c: dict[str, np.ndarray],
    mask_radius: float,
    d_min: int,
    d_max: int,
    min_twin_sep: int,
    k_values: tuple[int | str, ...],
    require_masked_ctrl: bool = True,
    seed: int = 3001,
) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, np.ndarray], np.ndarray]:
    """Compute per-event residual spectra (n_sites, n_K, F) in complex64 plus macroblock IDs and K_eff."""
    rng = np.random.default_rng(seed)
    tmpls = load_mouse_templates()
    w12_c = tmpls[int(round(mask_radius))]["w12"].conj()
    P_m = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=mask_radius, taper="dpss")
    F = ALL_FREQS.size
    offs = build_offsets(d_min=d_min, d_max=d_max)
    k_labels = [str(k) for k in k_values]

    mb_list = []
    dz_by_k: dict[str, list[np.ndarray]] = {kl: [] for kl in k_labels}
    keff_by_k: dict[str, list[np.ndarray]] = {kl: [] for kl in k_labels}
    chroms = sorted(c for c in sites_by_c.keys() if not is_held_out("human", c))

    for ci, c in enumerate(chroms):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        ps = sites_by_c[c]
        if ps.size == 0:
            continue
        s = hg38_dev[c]
        seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
        wm_ctrl = win_ok[c] if require_masked_ctrl else np.ones(len(s), dtype=np.bool_)
        pools, _ = extract_candidate_pools(
            ps, seq_b, k2, k3, wm_ctrl, False, offs, rng,
            match_mode="3mer", min_twin_sep=min_twin_sep, max_pool=0,
        )
        keep = [i for i, pl in enumerate(pools) if pl.size >= 1]
        if not keep:
            continue
        ps = ps[keep]
        pools_k = [pools[i] for i in keep]
        mb_list.append(ci * 1_000_000 + (ps // 10_000))

        chunk_sz = 10_000
        for st in range(0, ps.size, chunk_sz):
            en = min(st + chunk_sz, ps.size)
            pb = ps[st:en]
            pls = pools_k[st:en]
            z_ev = proj_gls_batch(encode_windows_from_seqb(seq_b, pb, 74), P_m, [w12_c])[0]

            lens = np.array([pl.size for pl in pls], dtype=np.int64)
            flat_tw = np.concatenate(pls)
            u_tw, inv_tw = np.unique(flat_tw, return_inverse=True)
            z_tw_u = proj_gls_batch(encode_windows_from_seqb(seq_b, u_tw, 74), P_m, [w12_c])[0]
            z_tw_flat = z_tw_u[inv_tw]
            csum = np.zeros((flat_tw.size + 1, F), dtype=np.complex128)
            np.cumsum(z_tw_flat, axis=0, out=csum[1:])
            offs_ev = np.zeros(len(pls) + 1, dtype=np.int64)
            np.cumsum(lens, out=offs_ev[1:])
            s_idx = offs_ev[:-1]

            for kl, kval in zip(k_labels, k_values):
                ke = lens if kval == "all" else np.minimum(lens, int(kval))
                z_ctrl = (csum[s_idx + ke] - csum[s_idx]) / ke[:, None]
                dz_by_k[kl].append((z_ev - z_ctrl).astype(np.complex64))
                keff_by_k[kl].append(ke.astype(np.int16))

    mb_all = np.concatenate(mb_list)
    dz_dict = {kl: np.vstack(dz_by_k[kl]) for kl in k_labels}
    ke_dict = {kl: np.concatenate(keff_by_k[kl]) for kl in k_labels}
    return mb_all, dz_dict, ke_dict, np.array([len(k_labels)], dtype=np.int64)


def evaluate_null_reps(
    mb_all: np.ndarray,
    dz_dict: dict[str, np.ndarray],
    ke_dict: dict[str, np.ndarray],
    k_labels: list[str],
    n_reps: int = 200,
    n_perm: int = 1000,
    cluster_mode: str = "macroblock",
    n_donors: int = 120,
    ivw: bool = False,
    seed: int = 4001,
) -> dict:
    """Evaluate disjoint real-genome replicates across K with shared Rademacher sign matrices."""
    rng = np.random.default_rng([2026, 12, 13, seed])
    N_tot = mb_all.size
    perm = rng.permutation(N_tot)
    rep_slices = np.array_split(perm, n_reps)
    F = ALL_FREQS.size

    if cluster_mode == "donor":
        w_d = rng.lognormal(0.0, 0.9, size=n_donors)
        w_d /= w_d.sum()
        kish_n = float((w_d.sum() ** 2) / np.sum(w_d ** 2))
        signs_fixed = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, n_donors))
    else:
        kish_n = None

    # Pre-generate cluster assignments and sign matrices per rep so ALL K share identical RNG draws
    rep_meta = []
    for sl in rep_slices:
        n_r = int(sl.size)
        if cluster_mode == "macroblock":
            u_m, inv_m = np.unique(mb_all[sl], return_inverse=True)
            B = int(u_m.size)
            sgn = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
            rep_meta.append((sl, inv_m, B, sgn))
        else:
            d_ids = rng.choice(n_donors, size=n_r, p=w_d)
            rep_meta.append((sl, d_ids, n_donors, signs_fixed))

    out_k = {}
    var_1_mean = None
    for kl in k_labels:
        dz_all = dz_dict[kl]
        ke_all = ke_dict[kl]
        p_fwer_a = np.empty(n_reps)
        p_f0_a = np.empty(n_reps)
        snr_a = np.empty(n_reps)
        rnb_a = np.empty(n_reps)
        var_ev_a = np.empty(n_reps)
        skew_ev_a = np.empty(n_reps)
        skew_cl_a = np.empty(n_reps)
        ke_means = []

        for ri, (sl, clus_idx, B, sgn) in enumerate(rep_meta):
            ke_r = ke_all[sl].astype(np.float64)
            ke_means.append(float(np.mean(ke_r)))
            w_r = (ke_r / (ke_r + 1.0)) if ivw else np.ones(sl.size, dtype=np.float64)
            w_tot = float(w_r.sum())
            Zs = dz_all[sl].astype(np.complex128) * w_r[:, None]

            mz = np.zeros((B, F), dtype=np.complex128)
            np.add.at(mz, clus_idx, Zs)
            z_bar = mz.sum(axis=0) / w_tot
            s1 = np.abs(z_bar) ** 2
            rnb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])

            p_s1 = np.abs((sgn @ mz) / w_tot) ** 2
            p_fw = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / (n_perm + 1.0))
            p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1[F0_IDX]))) / (n_perm + 1.0))
            var_c = float(np.sum(np.abs(mz[:, F0_IDX]) ** 2)) / max(w_tot ** 2, 1e-18)
            snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_c, 1e-18)))

            dz0 = dz_all[sl, F0_IDX].astype(np.complex128)
            var_ev = float(np.mean(np.abs(dz0) ** 2) - abs(np.mean(dz0)) ** 2)

            p_fwer_a[ri] = p_fw
            p_f0_a[ri] = p_f0
            snr_a[ri] = snr_z
            rnb_a[ri] = rnb
            var_ev_a[ri] = var_ev
            skew_ev_a[ri] = _skew(dz0.real)
            skew_cl_a[ri] = _skew(mz[:, F0_IDX].real)

        lam_s1 = float(np.median(snr_a ** 2) / LN2)
        chi_p = chi2.isf(np.clip(p_f0_a, 1e-12, 1.0 - 1e-12), df=1)
        lam_p = float(np.median(chi_p) / CHI2_1_MED)
        mean_var = float(np.mean(var_ev_a))
        if kl == "1":
            var_1_mean = mean_var

        mean_inv_k = float(np.mean(1.0 / ke_all.astype(np.float64)))
        out_k[kl] = {
            "n_reps": n_reps,
            "mean_n_per_rep": round(float(N_tot / n_reps), 1),
            "K_eff_mean": round(float(np.mean(ke_all)), 3),
            "mean_inv_K": round(mean_inv_k, 5),
            "theo_var_ratio": round(2.0 / (1.0 + mean_inv_k), 4),
            "emp_var_ratio": round((var_1_mean / mean_var) if (var_1_mean and mean_var > 0) else 1.0, 4),
            "reject_rate_pFWER_le_005": round(float(np.mean(p_fwer_a <= 0.05)), 4),
            "reject_rate_pf0_le_005": round(float(np.mean(p_f0_a <= 0.05)), 4),
            "reject_rate_joint": round(float(np.mean((p_fwer_a <= 0.05) & (rnb_a >= 2.0))), 4),
            "lambda_S1": round(lam_s1, 4),
            "lambda_p": round(lam_p, 4),
            "R_nb_median": round(float(np.median(rnb_a)), 4),
            "R_nb_p95": round(float(np.percentile(rnb_a, 95)), 4),
            "R_nb_p99": round(float(np.percentile(rnb_a, 99)), 4),
            "mean_event_skew_re": round(float(np.mean(skew_ev_a)), 4),
            "mean_clus_skew_re": round(float(np.mean(skew_cl_a)), 4),
        }

    meta_d = {"cluster_mode": cluster_mode, "ivw": ivw, "n_reps": n_reps}
    if kish_n is not None:
        meta_d["n_donors"] = n_donors
        meta_d["kish_N_eff"] = round(kish_n, 2)
    return {"meta": meta_d, "by_K": out_k}


def measure_twin_overlap_correlation(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    seed: int = 9901,
) -> dict:
    """Measure empirical complex correlation rho(Delta) between Z(p) and Z(p+Delta) at f0 on chr1 DEV."""
    rng = np.random.default_rng(seed)
    c = "chr1"
    if is_vault_final("human", c):
        raise RuntimeError("chr1 blocked")
    s = hg38_dev[c]
    wm = win_ok[c]
    # Sample 400 base anchors spaced >= 2000 bp apart where [p, p+500] are all valid
    L_c = len(s)
    slots = np.arange(5000, L_c - 5000, 2000, dtype=np.int64)
    rng.shuffle(slots)
    anchors = []
    for p in slots:
        if np.all(wm[p : p + 501]):
            anchors.append(int(p))
            if len(anchors) >= 350:
                break
    anc = np.array(anchors, dtype=np.int64)
    tmpls = load_mouse_templates()

    out = {}
    for m_bp in (5.0, 12.0):
        w12_c = tmpls[int(m_bp)]["w12"].conj()
        P_m = build_masked_gls_matrix(T_STEP_146, np.array([ALL_FREQS[F0_IDX]]), mask_radius=m_bp, taper="dpss")
        # Compute Z(p + d) for all d in 0..500 at once: (350 * 501 = 175,350 windows -> ~0.3s!)
        all_pos = (anc[:, None] + np.arange(0, 501, dtype=np.int64)[None, :]).ravel()
        Z_all = proj_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + 74] for p in all_pos]), P_m, [w12_c])[0][:, 0]
        Z_mat = Z_all.reshape(anc.size, 501)
        Z_mat = Z_mat - np.mean(Z_mat, axis=0, keepdims=True)
        z0 = Z_mat[:, 0]
        denom0 = float(np.mean(np.abs(z0) ** 2))
        rho_complex = []
        rho_re = []
        for d in range(1, 501):
            zd = Z_mat[:, d]
            num_c = float(np.real(np.mean(z0 * np.conj(zd))))
            den_c = math.sqrt(denom0 * float(np.mean(np.abs(zd) ** 2)))
            rho_complex.append(num_c / max(den_c, 1e-18))
            r_num = float(np.mean(z0.real * zd.real))
            r_den = math.sqrt(float(np.mean(z0.real ** 2)) * float(np.mean(zd.real ** 2)))
            rho_re.append(r_num / max(r_den, 1e-18))

        rc = np.array(rho_complex)
        rr = np.array(rho_re)
        # Summary over key windows: overlapping [1..146], near-band [200..500], and peak lags
        out[f"M{int(m_bp)}"] = {
            "mean_rho_1_to_50": round(float(np.mean(rc[:50])), 4),
            "mean_abs_rho_1_to_146": round(float(np.mean(np.abs(rc[:146]))), 4),
            "mean_rho_200_to_500": round(float(np.mean(rc[199:500])), 5),
            "mean_abs_rho_200_to_500": round(float(np.mean(np.abs(rc[199:500]))), 5),
            "rho_at_lag10": round(float(rc[9]), 4),
            "rho_at_lag11": round(float(rc[10]), 4),
            "rho_at_lag5": round(float(rc[4]), 4),
            "rho_at_lag206": round(float(rc[205]), 4),
            "rho_complex_1_to_250": [round(float(x), 4) for x in rc[:250]],
            "rho_re_1_to_250": [round(float(x), 4) for x in rr[:250]],
        }
    return out


def main() -> None:
    t0 = time.time()
    print("=== Step 3: Real-Genome Null Calibration & Twin-Overlap Physics (DEV ONLY) ===", flush=True)
    hg38_dev, _, win_ok = load_hg38_split_and_masks("DEV")

    k_vals = (1, 2, 4, 8, "all")
    k_labels = [str(k) for k in k_vals]

    print("1. Measuring empirical twin-overlap correlation rho(Delta)...", flush=True)
    overlap_corr = measure_twin_overlap_correlation(hg38_dev, win_ok)
    for mk, mv in overlap_corr.items():
        print(f"   [{mk}] lag5={mv['rho_at_lag5']:+.3f} lag10={mv['rho_at_lag10']:+.3f} | "
              f"mean_rho[200..500]={mv['mean_rho_200_to_500']:+.5f} (|rho|={mv['mean_abs_rho_200_to_500']:.4f})", flush=True)

    print("2. Sampling 400k non-overlapping DEV pseudo-events...", flush=True)
    sites_400k, meta_400k = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=400_000, cpg_only=False, seed=21001)
    print(f"   Sampled {meta_400k['n_sites']:,} generic DEV sites.", flush=True)

    results = {
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL untouched)",
        "sites_generic": meta_400k,
        "twin_overlap_correlation": overlap_corr,
        "designs": {},
    }

    # Design A1 + B1 + B2 + high-N (all share M=5, +/-[200,500] unspaced!)
    print("3. Computing M=5 +/-[200,500] unspaced residual tensor...", flush=True)
    mb_a1, dz_a1, ke_a1, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 5.0, 200, 500, 0, k_vals, require_masked_ctrl=True, seed=3001
    )
    results["designs"]["A1_macroblock_M5_200_500_200reps"] = evaluate_null_reps(
        mb_a1, dz_a1, ke_a1, k_labels, n_reps=200, cluster_mode="macroblock", seed=4001
    )
    results["designs"]["A1_highN_macroblock_M5_200_500_20reps"] = evaluate_null_reps(
        mb_a1, dz_a1, ke_a1, k_labels, n_reps=20, cluster_mode="macroblock", seed=4002
    )
    results["designs"]["B1_donor_D120_M5_200_500_200reps"] = evaluate_null_reps(
        mb_a1, dz_a1, ke_a1, k_labels, n_reps=200, cluster_mode="donor", n_donors=120, seed=4003
    )
    results["designs"]["B2_donor_small_D25_M5_200_500_200reps"] = evaluate_null_reps(
        mb_a1, dz_a1, ke_a1, k_labels, n_reps=200, cluster_mode="donor", n_donors=25, seed=4004
    )
    del dz_a1

    # Design A2 (M=12)
    print("4. Computing M=12 +/-[200,500] unspaced residual tensor...", flush=True)
    mb_a2, dz_a2, ke_a2, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 12.0, 200, 500, 0, k_vals, require_masked_ctrl=True, seed=3002
    )
    results["designs"]["A2_macroblock_M12_200_500_200reps"] = evaluate_null_reps(
        mb_a2, dz_a2, ke_a2, k_labels, n_reps=200, cluster_mode="macroblock", seed=4005
    )
    del dz_a2

    # Design D1 & D2 (Spaced twins min_twin_sep=150 bp)
    print("5. Computing Spaced Twins (sep>=150 bp) in [200,500] & [200,1500]...", flush=True)
    mb_d1, dz_d1, ke_d1, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 5.0, 200, 500, 150, k_vals, require_masked_ctrl=True, seed=3003
    )
    results["designs"]["D1_spaced150_M5_200_500_200reps"] = evaluate_null_reps(
        mb_d1, dz_d1, ke_d1, k_labels, n_reps=200, cluster_mode="macroblock", seed=4006
    )
    del dz_d1

    mb_d2, dz_d2, ke_d2, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_400k, 5.0, 200, 1500, 150, k_vals, require_masked_ctrl=True, seed=3004
    )
    results["designs"]["D2_spaced150_M5_200_1500_200reps"] = evaluate_null_reps(
        mb_d2, dz_d2, ke_d2, k_labels, n_reps=200, cluster_mode="macroblock", seed=4007
    )
    del dz_d2

    # Design C1 & C2 (CpG-only stratum + IVW check)
    print("6. Computing CpG-only 3-mer stratum (equal vs IVW)...", flush=True)
    sites_cpg, meta_cpg = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=200_000, cpg_only=True, seed=21002)
    results["sites_cpg"] = meta_cpg
    mb_c1, dz_c1, ke_c1, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_cpg, 5.0, 200, 500, 0, k_vals, require_masked_ctrl=True, seed=3005
    )
    results["designs"]["C1_cpg_equal_200_500_100reps"] = evaluate_null_reps(
        mb_c1, dz_c1, ke_c1, k_labels, n_reps=100, cluster_mode="macroblock", ivw=False, seed=4008
    )
    results["designs"]["C1_cpg_ivw_200_500_100reps"] = evaluate_null_reps(
        mb_c1, dz_c1, ke_c1, k_labels, n_reps=100, cluster_mode="macroblock", ivw=True, seed=4009
    )
    del dz_c1

    mb_c2, dz_c2, ke_c2, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_cpg, 5.0, 200, 1500, 0, k_vals, require_masked_ctrl=True, seed=3006
    )
    results["designs"]["C2_cpg_equal_200_1500_100reps"] = evaluate_null_reps(
        mb_c2, dz_c2, ke_c2, k_labels, n_reps=100, cluster_mode="macroblock", ivw=False, seed=4010
    )
    results["designs"]["C2_cpg_ivw_200_1500_100reps"] = evaluate_null_reps(
        mb_c2, dz_c2, ke_c2, k_labels, n_reps=100, cluster_mode="macroblock", ivw=True, seed=4011
    )
    del dz_c2

    # Design E (Mandatory Oracle-Fail Check: unmasked controls!)
    print("7. Computing Oracle-Fail Design E (unmasked controls)...", flush=True)
    sites_200k, _ = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=200_000, cpg_only=False, seed=21003)
    mb_e, dz_e, ke_e, _ = compute_residual_tensor_by_k(
        hg38_dev, win_ok, sites_200k, 5.0, 200, 500, 0, k_vals, require_masked_ctrl=False, seed=3007
    )
    results["designs"]["E_oracle_fail_unmasked_ctrl_100reps"] = evaluate_null_reps(
        mb_e, dz_e, ke_e, k_labels, n_reps=100, cluster_mode="macroblock", seed=4012
    )
    del dz_e

    results["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {results['runtime_sec']}s", flush=True)
    for dname, dobj in results["designs"].items():
        print(f"\n--- {dname} ---")
        for kl in k_labels:
            r = dobj["by_K"][kl]
            print(
                f"  K={kl:3s} (Keff={r['K_eff_mean']:5.2f}) | varRatio={r['emp_var_ratio']:.3f} (theo {r['theo_var_ratio']:.3f}) | "
                f"rej_FWER={r['reject_rate_pFWER_le_005']:.3f} rej_f0={r['reject_rate_pf0_le_005']:.3f} rej_j={r['reject_rate_joint']:.3f} | "
                f"lam_S1={r['lambda_S1']:.3f} lam_p={r['lambda_p']:.3f} Rnb_p95={r['R_nb_p95']:.2f} skew={r['mean_event_skew_re']:+.3f}"
            )


if __name__ == "__main__":
    main()
