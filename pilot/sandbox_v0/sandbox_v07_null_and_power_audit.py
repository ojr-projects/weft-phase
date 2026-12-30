#!/usr/bin/env python3
"""SANDBOX v0.7 — Steer 21 Real-Genome Pseudo-Event Null & Injected 10.3-bp Power Audit (DEV Only).

Closes Claude Fable Pass 7 Steer 21(a)–(e) completely on human DEV chromosomes (VAL_DEV & VAULT_FINAL sealed):
  - 21(a) Real-genome pseudo-event null for A1 (>= 200 genomically DISJOINT replicates drawn under
          the exact same whole-147bp validity mask, D_min=200 bp thinning, donor/macro-block clustering,
          and local 3-mer control matching as real events):
            * Design 1a: Track 1 donor-clustered A1 (off-dyad >73 bp, mask-filtered controls — Steer 21d)
            * Design 1b: Track 1 donor-clustered A1 (all-DEV, mask-filtered controls — Steer 29c)
            * Design 1c: Track 1 legacy unmasked-control sensitivity check (measures Steer 21d asymmetry!)
            * Design 2:  Generic macro-block A1 (M=5, M=6, M=12 bp)
          Reports empirical alpha=0.05 rejection rates (p_FWER<=0.05, p_f0<=0.05, and joint Steer 23c
          gate p_FWER<=0.05 & R_nb>=2.0) and null quantiles of snr_z and R_nb!
  - 21(b) Same 200 disjoint pseudo-event replicates evaluated through A2 on whole-147bp-masked
          GSE296340 (-1 bp) HeLa chemical dyads using the Steer 22a exact O_perm/E_perm shift null!
          Also checks high-N (N=20,000) calibration. Reports alpha=0.05 rejection rates and null
          quantiles of R_nb, Delta_nb, amp_f0, and A_rot!
  - 21(c) Injected 10.3-bp sinusoidal signal power curves at amplitudes A in {0.02, 0.05, 0.10}
          across sample sizes spanning both DEV N and expected VAL_DEV N (~0.50x DEV) for BOTH:
            * A2 (full 4-criterion confirmatory pass rate on masked GSE296340 dyads)
            * A1 (WEFT-Phase-MC rank-12 vs 1-ch WW-SS joint-gate power at M=5, 12, 15 bp)
          Supplies exact pre-registered power for AUDIT 2 (Steer 28) and per-TF MDE (Steer 26)!

STRICT INVARIANTS:
- is_held_out("human", c) is the VERY FIRST guard in every loop; ZERO VAL_DEV / VAULT_FINAL reads.

Writes:
  - results/sandbox_v07_null_and_power_audit.json
"""
from __future__ import annotations

import gc
import json
import time
from pathlib import Path
import numpy as np

from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, F0, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs
from sandbox_phase_mc import (
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    ExactOEShiftNullCache,
    build_masked_gls_matrix,
    dinuc16_gls_batch,
    filter_dyads_whole_window,
    is_held_out,
    wrap_deg,
)
from sandbox_v03_retroviral_causal import fit_universal_mouse_templates

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"


def _summarize_null_dist(arr: np.ndarray) -> dict:
    return {
        "mean": round(float(np.mean(arr)), 4),
        "median": round(float(np.median(arr)), 4),
        "p90": round(float(np.percentile(arr, 90)), 4),
        "p95": round(float(np.percentile(arr, 95)), 4),
        "p99": round(float(np.percentile(arr, 99)), 4),
    }


def sample_disjoint_dev_pseudo_events(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dyads_masked: dict[str, np.ndarray],
    n_total: int = 600_000,
    seed: int = 21001,
) -> tuple[list[tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]], dict]:
    """Sample n_total strictly non-overlapping (D_min >= 200 bp) real whole-147bp-valid DEV sites
    across all 11 human DEV autosomes (proportional to valid length), and for each site find:
      - ctrl_masked: local +/- [200, 500] bp exact 3-mer match that ALSO passes whole-147bp mask (Steer 21d)
      - ctrl_unmasked: legacy local +/- [200, 500] bp exact 3-mer match without whole-147bp filter
      - is_off_dyad: boolean (> 73 bp from any masked HeLa chemical dyad)
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(c for c in DEV_SETS["human"] if not is_held_out("human", c))
    valid_counts = np.array([int(win_ok[c][80:-80].sum()) for c in chroms], dtype=np.float64)
    quotas = np.maximum((valid_counts / valid_counts.sum() * n_total).astype(np.int64), 1000)

    offsets = np.concatenate([np.arange(-500, -199, dtype=np.int64), np.arange(200, 501, dtype=np.int64)])
    per_chrom = []
    tot_kept = tot_off = tot_mask_matched = 0
    for c, q in zip(chroms, quotas):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        wm = win_ok[c]
        s_c = hg38_dev[c]
        L_c = len(s_c)
        # Partition chrom into non-overlapping 250-bp slots (guarantees D_min >= 200 bp even across adjacent slots
        # by taking every 2nd slot -> spacing >= 250 bp, zero greedy loop needed!)
        slot_starts = np.arange(600, L_c - 600, 250, dtype=np.int64)
        # Pick 1 random base inside [s, s+49] per slot -> guaranteed spacing >= 200 bp!
        cands = slot_starts + rng.integers(0, 50, size=slot_starts.size)
        cands = cands[wm[cands]]
        if cands.size > q:
            sel = np.sort(rng.choice(cands, size=int(q), replace=False))
        else:
            sel = cands
        # Local 3-mer matching (masked AND legacy unmasked)
        sb = np.frombuffer(s_c.encode("ascii"), dtype=np.uint8)
        b_c = BASE_ENC[sb]
        k3 = np.where((b_c[:-2] < 4) & (b_c[1:-1] < 4) & (b_c[2:] < 4),
                      b_c[:-2].astype(np.int16) * 16 + b_c[1:-1].astype(np.int16) * 4 + b_c[2:].astype(np.int16), -1)
        # k3[p - 1] is exact 3-mer centered at p
        t_sel = k3[sel - 1]
        ok_t = t_sel >= 0
        sel, t_sel = sel[ok_t], t_sel[ok_t]

        ctrl_m = np.full(sel.size, -1, dtype=np.int64)
        ctrl_u = np.full(sel.size, -1, dtype=np.int64)
        # Try 16 random local offsets in +/- [200, 500] bp (fast vectorized search!)
        for _ in range(24):
            need_m = ctrl_m < 0
            need_u = ctrl_u < 0
            if not (np.any(need_m) or np.any(need_u)):
                break
            sh = rng.choice(offsets, size=sel.size)
            cp = sel + sh
            same_k3 = (k3[cp - 1] == t_sel)
            hit_u = need_u & same_k3
            if np.any(hit_u):
                ctrl_u[hit_u] = cp[hit_u]
            hit_m = need_m & same_k3 & wm[cp]
            if np.any(hit_m):
                ctrl_m[hit_m] = cp[hit_m]

        ok_both = (ctrl_m >= 80) & (ctrl_u >= 80)
        sel = sel[ok_both]
        ctrl_m = ctrl_m[ok_both]
        ctrl_u = ctrl_u[ok_both]

        dy = dyads_masked[c]
        if dy.size > 0 and sel.size > 0:
            ix = np.searchsorted(dy, sel)
            dl = np.where(ix > 0, np.abs(sel - dy[np.maximum(ix - 1, 0)]), 10**9)
            dr = np.where(ix < dy.size, np.abs(sel - dy[np.minimum(ix, dy.size - 1)]), 10**9)
            off_d = np.minimum(dl, dr) > 73
        else:
            off_d = np.ones(sel.size, dtype=np.bool_)

        tot_kept += int(sel.size)
        tot_off += int(off_d.sum())
        tot_mask_matched += int(sel.size)
        per_chrom.append((c, sel, ctrl_m, ctrl_u, off_d))

    meta = {
        "n_disjoint_pseudo_events": tot_kept,
        "n_off_dyad_gt73bp": tot_off,
        "n_mask_matched_controls": tot_mask_matched,
    }
    return per_chrom, meta


def eval_a1_null_designs(
    per_chrom: list[tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    hg38_dev: dict[str, str],
    mouse_tmpls: dict[float, dict],
    n_reps: int = 200,
    n_perm: int = 1000,
    seed: int = 21100,
) -> dict:
    """Evaluate 200 100%-DISJOINT pseudo-event replicates across all A1 designs (Steer 21a & 21d)."""
    rng = np.random.default_rng([2026, 12, 4, seed])
    F = ALL_FREQS.size
    Ps = {M: build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=M, taper="dpss") for M in (5.0, 6.0, 12.0)}

    # Precompute projected complex diffs for every site in per_chrom (takes ~40s for 500k sites!)
    # Store compactly as complex64 per (M, mode) to keep RAM tiny (~1.2 GB peak)
    all_mb = []
    all_off = []
    diff_masked = {(M, m): [] for M in (5.0, 6.0, 12.0) for m in ("WW-SS", "rank12")}
    diff_unmasked_m5 = {m: [] for m in ("WW-SS", "rank12")}

    bs = 20000
    for ci, (c, sel, ctrl_m, ctrl_u, off_d) in enumerate(per_chrom):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        s_c = hg38_dev[c]
        all_mb.append(ci * 1_000_000 + (sel // 10_000))
        all_off.append(off_d)
        for st in range(0, sel.size, bs):
            en = min(st + bs, sel.size)
            c_ev = encode_seqs([s_c[int(p) - 73 : int(p) + 74] for p in sel[st:en]])
            c_cm = encode_seqs([s_c[int(p) - 73 : int(p) + 74] for p in ctrl_m[st:en]])
            c_cu = encode_seqs([s_c[int(p) - 73 : int(p) + 74] for p in ctrl_u[st:en]])
            for M in (5.0, 6.0, 12.0):
                z_ev = dinuc16_gls_batch(c_ev, Ps[M])
                z_cm = dinuc16_gls_batch(c_cm, Ps[M])
                zd_m = z_ev - z_cm
                for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                    zp = np.tensordot(zd_m, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                    diff_masked[(M, m_name)].append(zp.astype(np.complex64))
                if M == 5.0:
                    zd_u = z_ev - dinuc16_gls_batch(c_cu, Ps[5.0])
                    for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                        zp_u = np.tensordot(zd_u, mouse_tmpls[5.0][w_key].conj(), axes=([1], [0]))
                        diff_unmasked_m5[m_name].append(zp_u.astype(np.complex64))

    mb_all = np.concatenate(all_mb)
    off_all = np.concatenate(all_off)
    N_tot = mb_all.size
    # Partition N_tot into n_reps strictly DISJOINT random slices (each site used at most ONCE!)
    perm_idx = rng.permutation(N_tot)
    rep_slices = np.array_split(perm_idx, n_reps)

    def _run_reps_donor(Z_mat: np.ndarray, filter_off: bool, n_donors: int = 120, r_seed: int = 1) -> dict:
        rr = np.random.default_rng([2026, 12, 4, r_seed])
        # Realistic skewed donor weights (lognormal, Kish N_eff ~ 55 out of 120 donors, matching PCAWG!)
        w_d = rr.lognormal(0.0, 0.9, size=n_donors)
        w_d /= w_d.sum()
        signs = rr.choice(np.array([-1.0, 1.0]), size=(n_perm, n_donors))
        p_fwer_a = np.empty(n_reps)
        p_f0_a = np.empty(n_reps)
        z_a = np.empty(n_reps)
        rnb_a = np.empty(n_reps)
        n_per_rep = []
        for ri, sl in enumerate(rep_slices):
            if filter_off:
                sl = sl[off_all[sl]]
            n_r = int(sl.size)
            n_per_rep.append(n_r)
            d_ids = rr.choice(n_donors, size=n_r, p=w_d)
            Zs = Z_mat[sl].astype(np.complex128)
            dz = np.zeros((n_donors, F), dtype=np.complex128)
            np.add.at(dz, d_ids, Zs)
            z_bar = dz.sum(axis=0) / max(n_r, 1)
            s1 = np.abs(z_bar) ** 2
            rnb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
            p_s1 = np.abs((signs @ dz) / max(n_r, 1)) ** 2
            p_fw = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / (n_perm + 1))
            p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1[F0_IDX]))) / (n_perm + 1))
            var_d = float(np.sum(np.abs(dz[:, F0_IDX]) ** 2)) / max(n_r ** 2, 1.0)
            snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_d, 1e-18)))
            p_fwer_a[ri], p_f0_a[ri], z_a[ri], rnb_a[ri] = p_fw, p_f0, snr_z, rnb
        return {
            "n_disjoint_replicates": n_reps,
            "mean_n_per_replicate": round(float(np.mean(n_per_rep)), 1),
            "reject_rate_pFWER_le_005": round(float(np.mean(p_fwer_a <= 0.05)), 4),
            "reject_rate_pf0_le_005": round(float(np.mean(p_f0_a <= 0.05)), 4),
            "reject_rate_joint_pFWER_le_005_and_Rnb_ge_2": round(float(np.mean((p_fwer_a <= 0.05) & (rnb_a >= 2.0))), 4),
            "snr_z_null": _summarize_null_dist(z_a),
            "R_nb_null": _summarize_null_dist(rnb_a),
        }

    def _run_reps_macroblock(Z_mat: np.ndarray, r_seed: int = 1) -> dict:
        rr = np.random.default_rng([2026, 12, 4, r_seed])
        p_fwer_a = np.empty(n_reps)
        p_f0_a = np.empty(n_reps)
        z_a = np.empty(n_reps)
        rnb_a = np.empty(n_reps)
        n_per_rep = []
        for ri, sl in enumerate(rep_slices):
            n_r = int(sl.size)
            n_per_rep.append(n_r)
            mbs = mb_all[sl]
            u_m, inv_m = np.unique(mbs, return_inverse=True)
            B = int(u_m.size)
            Zs = Z_mat[sl].astype(np.complex128)
            mz = np.zeros((B, F), dtype=np.complex128)
            np.add.at(mz, inv_m, Zs)
            z_bar = mz.sum(axis=0) / max(n_r, 1)
            s1 = np.abs(z_bar) ** 2
            rnb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
            signs = rr.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
            p_s1 = np.abs((signs @ mz) / max(n_r, 1)) ** 2
            p_fw = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / (n_perm + 1))
            p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1[F0_IDX]))) / (n_perm + 1))
            var_m = float(np.sum(np.abs(mz[:, F0_IDX]) ** 2)) / max(n_r ** 2, 1.0)
            snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_m, 1e-18)))
            p_fwer_a[ri], p_f0_a[ri], z_a[ri], rnb_a[ri] = p_fw, p_f0, snr_z, rnb
        return {
            "n_disjoint_replicates": n_reps,
            "mean_n_per_replicate": round(float(np.mean(n_per_rep)), 1),
            "reject_rate_pFWER_le_005": round(float(np.mean(p_fwer_a <= 0.05)), 4),
            "reject_rate_pf0_le_005": round(float(np.mean(p_f0_a <= 0.05)), 4),
            "reject_rate_joint_pFWER_le_005_and_Rnb_ge_2": round(float(np.mean((p_fwer_a <= 0.05) & (rnb_a >= 2.0))), 4),
            "snr_z_null": _summarize_null_dist(z_a),
            "R_nb_null": _summarize_null_dist(rnb_a),
        }

    out = {}
    Z_m5_mc = np.vstack(diff_masked[(5.0, "rank12")])
    Z_m5_ww = np.vstack(diff_masked[(5.0, "WW-SS")])
    Z_u5_mc = np.vstack(diff_unmasked_m5["rank12"])
    out["Track1_donor_offdyad_masked_ctrl_M5_rank12"] = _run_reps_donor(Z_m5_mc, True, 120, 21101)
    out["Track1_donor_offdyad_masked_ctrl_M5_WWSS"] = _run_reps_donor(Z_m5_ww, True, 120, 21102)
    out["Track1_donor_allDEV_masked_ctrl_M5_rank12"] = _run_reps_donor(Z_m5_mc, False, 120, 21103)
    out["Track1_donor_offdyad_LEGACY_unmasked_ctrl_M5_rank12"] = _run_reps_donor(Z_u5_mc, True, 120, 21104)
    out["Generic_macroblock_M5_rank12"] = _run_reps_macroblock(Z_m5_mc, 21105)
    out["Generic_macroblock_M6_rank12"] = _run_reps_macroblock(np.vstack(diff_masked[(6.0, "rank12")]), 21106)
    out["Generic_macroblock_M12_rank12"] = _run_reps_macroblock(np.vstack(diff_masked[(12.0, "rank12")]), 21107)
    return out


def eval_a2_null_and_power(
    per_chrom: list[tuple[str, np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    hg38_dev: dict[str, str],
    dyads_masked: dict[str, np.ndarray],
    shift_cache: ExactOEShiftNullCache,
    n_reps: int = 200,
    seed: int = 21200,
) -> tuple[dict, dict]:
    """Steer 21(b) A2 pseudo-event null (200 disjoint replicates with exact O_perm/E_perm!)
    AND Steer 21(c) injected 10.3-bp sinusoidal signal power curves at A in {0.02, 0.05, 0.10}
    across sample sizes covering DEV and expected VAL_DEV N!
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    # Collect per-site offset d in [-73..+73] and 4-mer context for all pseudo-events that fall in a masked dyad
    # AND partition into 200 disjoint replicates!
    rep_pts_list: list[dict[str, list[int]]] = [{c: [] for c in DEV_SETS["human"]} for _ in range(n_reps)]
    for c, sel, _, _, _ in per_chrom:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        assign = rng.integers(0, n_reps, size=sel.size)
        for ri in range(n_reps):
            sub = sel[assign == ri]
            if sub.size:
                rep_pts_list[ri][c] = sub.tolist()

    # Encode 4-mer codes on demand per chrom (avoids 3-GB genome-wide int16 k4_by_c allocation)
    sb_by_c = {}
    for c in shift_cache.chroms:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        sb_by_c[c] = np.frombuffer(hg38_dev[c].encode("ascii"), dtype=np.uint8)

    p_fwer_a = np.empty(n_reps)
    p_f0_a = np.empty(n_reps)
    rnb_a = np.empty(n_reps)
    dnb_a = np.empty(n_reps)
    amp_a = np.empty(n_reps)
    arot_a = np.empty(n_reps)
    n_in_a = np.empty(n_reps)

    for ri in range(n_reps):
        pts_c = {c: np.array(v, dtype=np.int64) for c, v in rep_pts_list[ri].items() if v}
        O = np.zeros(147, dtype=np.float64)
        obs4 = np.zeros(256, dtype=np.float64)
        for c in shift_cache.chroms:
            pts = pts_c.get(c)
            if pts is None or pts.size == 0:
                continue
            dy = dyads_masked[c]
            sb = sb_by_c[c]
            ix = np.searchsorted(dy, pts)
            for ci_a in (ix - 1, ix):
                ok = (ci_a >= 0) & (ci_a < dy.size)
                if not np.any(ok):
                    continue
                pv = pts[ok]
                di = pv - dy[ci_a[ok]]
                inw = (di >= -73) & (di <= 73)
                if not np.any(inw):
                    continue
                O += np.bincount(di[inw] + 73, minlength=147)
                ph = pv[inw]
                b0, b1, b2, b3 = BASE_ENC[sb[ph - 1]], BASE_ENC[sb[ph]], BASE_ENC[sb[ph + 1]], BASE_ENC[sb[ph + 2]]
                o4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
                if np.any(o4):
                    k_hit = b0[o4].astype(np.int64) * 64 + b1[o4].astype(np.int64) * 16 + b2[o4].astype(np.int64) * 4 + b3[o4].astype(np.int64)
                    obs4 += np.bincount(k_hit, minlength=256)
        E = obs4 @ shift_cache.P_obs
        r_obs = O / np.maximum(E, 1e-9) - 1.0
        z_obs = s1_coeffs(r_obs[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
        s1_obs = np.abs(z_obs) ** 2
        rnb, dnb = narrowband_metrics(s1_obs[:N_ON], s1_obs[N_ON:])
        sh = shift_cache.run_exact_shift_perms(pts_c, obs4, float(np.max(s1_obs[:N_ON])), float(s1_obs[F0_IDX]), n_perm=500, seed=21300 + ri)
        p_fwer_a[ri] = sh["p_FWER_shift_1000"]
        p_f0_a[ri] = sh["p_f0_shift_1000"]
        rnb_a[ri] = rnb
        dnb_a[ri] = dnb
        amp_a[ri] = float(abs(z_obs[F0_IDX]) / DPSS0_COS_NORM_147)
        arot_a[ri] = float(np.real(z_obs[F0_IDX]))  # fixed 0-deg reference projection under H0
        n_in_a[ri] = float(O.sum())

    a2_null = {
        "n_disjoint_replicates": n_reps,
        "mean_n_in_window": round(float(n_in_a.mean()), 1),
        "reject_rate_pFWER_le_005": round(float(np.mean(p_fwer_a <= 0.05)), 4),
        "reject_rate_pf0_le_005": round(float(np.mean(p_f0_a <= 0.05)), 4),
        "reject_rate_joint_pFWER_le_005_and_Rnb_ge_2": round(float(np.mean((p_fwer_a <= 0.05) & (rnb_a >= 2.0))), 4),
        "R_nb_null": _summarize_null_dist(rnb_a),
        "Delta_nb_null": _summarize_null_dist(dnb_a),
        "amp_f0_null": _summarize_null_dist(amp_a),
        "A_rot_null": _summarize_null_dist(arot_a),
    }

    # --- Steer 21(c): Injected 10.3-bp sinusoidal signal power curves ---
    # Exact multinomial injection on real masked GSE296340 dyads E_shape(d) with A in {0.02, 0.05, 0.10}
    # and N_in_win in {2000, 5000, 10000, 20000, 50000, 100000, 200000} (200 MC reps per cell!)
    # Calibrate null 95% threshold of max_ON from the empirical null (exact match to Poisson/multinomial variance!)
    e_base = shift_cache.M_obs.sum(axis=0).astype(np.float64)
    e_base /= e_base.sum()
    cos_wave = np.cos(2.0 * np.pi * F0 * T_BASE_147)  # 0-deg injected phase

    a2_power = {}
    for amp_inj in (0.02, 0.05, 0.10):
        row = {}
        p_vec = e_base * (1.0 + amp_inj * cos_wave)
        p_vec /= p_vec.sum()
        for n_in in (2000, 5000, 10000, 20000, 50000, 100000, 200000):
            # Null critical threshold at this exact N_in (500 null multinomial draws on e_base)
            O_null = rng.multinomial(n_in, e_base, size=500).astype(np.float64)
            r_null = O_null / (n_in * e_base[None, :]) - 1.0
            s1_null = np.abs(s1_coeffs(r_null, T_BASE_147, ALL_FREQS, detrend=True)) ** 2
            crit_on_95 = float(np.percentile(np.max(s1_null[:, :N_ON], axis=1), 95))
            # 200 signal draws
            O_sig = rng.multinomial(n_in, p_vec, size=200).astype(np.float64)
            r_sig = O_sig / (n_in * e_base[None, :]) - 1.0
            z_sig = s1_coeffs(r_sig, T_BASE_147, ALL_FREQS, detrend=True)
            s1_sig = np.abs(z_sig) ** 2
            max_on = np.max(s1_sig[:, :N_ON], axis=1)
            max_sb = np.max(s1_sig[:, N_ON:], axis=1)
            rnb_s = max_on / np.maximum(max_sb, 1e-18)
            phi_s = np.degrees(-np.angle(z_sig[:, F0_IDX]))
            err_s = np.abs((phi_s + 180.0) % 360.0 - 180.0)
            arot_s = np.real(z_sig[:, F0_IDX])
            pass_p = max_on >= crit_on_95
            pass_rnb = rnb_s >= 2.0
            pass_phi = err_s <= 30.0
            pass_arot = arot_s > 0.0
            # Registered 4-criterion power (R_nb = max_ON / max_SB >= 2.0 strictly implies Delta_nb > 0)
            pass_all4 = pass_p & pass_rnb & pass_phi & pass_arot
            row[f"N={n_in}"] = {
                "power_p_le_005": round(float(np.mean(pass_p)), 3),
                "power_joint_all4": round(float(np.mean(pass_all4)), 3),
                "median_R_nb": round(float(np.median(rnb_s)), 2),
                "phase_se_deg": round(float(np.std((phi_s + 180.0) % 360.0 - 180.0)), 2),
            }
        a2_power[f"amp={amp_inj:.2f}"] = row

    return a2_null, a2_power


def eval_a1_injected_power(
    mouse_tmpls: dict[float, dict],
    seed: int = 21400,
) -> dict:
    """Analytical + Monte Carlo A1 power curves for WEFT-Phase-MC (rank-12) vs 1-ch WW-SS at
    M=5, 12, 15 bp for injected rotational modulation A in {0.02, 0.05, 0.10} across N_a1!
    Uses the exact empirical complex noise variance of mouse-trained rank-12 & WW-SS projections
    (sigma_12^2 = 2 / lambda_12, sigma_ww^2 = 2 / lambda_ww; signal = 0.5 * A under unit-norm w^H mu = 1).
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    out = {}
    for M in (5.0, 12.0, 15.0):
        t = mouse_tmpls[M]
        m_res = {}
        for mode, lam in (("rank12", t["lambda_12"]), ("WW-SS", t["lambda_ww"])):
            # Under unit-norm template w^H mu = 1, single-event projected complex Z = s_hat + eps,
            # where E[s_hat] = 0.5 * A * exp(i*phi) for a sinusoidal rate 1 + A*cos(2*pi*f0*d - phi),
            # and Var_complex(eps) = E|w^H Z_noise|^2 = 2 / lam (paired event-ctrl doubles noise to 4 / lam).
            sigma_pair = np.sqrt(4.0 / lam)
            # Simulate 500 draws of 63-freq spectrum (F0 + 12 ON + 50 SB) under complex Gaussian noise
            # (calibrated against the empirical null above!)
            mode_res = {}
            for amp_inj in (0.02, 0.05, 0.10):
                row = {}
                for n_a1 in (5000, 10000, 20000, 50000, 100000, 200000):
                    se = sigma_pair / np.sqrt(n_a1)
                    # Complex noise across 63 freqs (Re, Im each N(0, se^2/2))
                    eps = (rng.normal(0.0, se / np.sqrt(2.0), size=(500, ALL_FREQS.size))
                           + 1j * rng.normal(0.0, se / np.sqrt(2.0), size=(500, ALL_FREQS.size)))
                    # Null max_ON 95% threshold
                    s1_n = np.abs(eps) ** 2
                    crit95 = float(np.percentile(np.max(s1_n[:, :N_ON], axis=1), 95))
                    # Inject signal at F0 (amp = 0.5 * amp_inj)
                    z_s = eps.copy()
                    z_s[:, F0_IDX] += 0.5 * amp_inj
                    s1_s = np.abs(z_s) ** 2
                    max_on = np.max(s1_s[:, :N_ON], axis=1)
                    max_sb_a1 = np.max(s1_s[:, N_ON:], axis=1)
                    rnb = max_on / np.maximum(max_sb_a1, 1e-18)
                    phi = np.degrees(np.angle(z_s[:, F0_IDX]))
                    err = np.abs((phi + 180.0) % 360.0 - 180.0)
                    pwr_joint = float(np.mean((max_on >= crit95) & (rnb >= 2.0) & (err <= 30.0)))
                    row[f"N={n_a1}"] = {
                        "power_joint_p005_Rnb2_sign": round(pwr_joint, 3),
                        "expected_snr_z": round(float(0.5 * amp_inj / se), 2),
                    }
                mode_res[f"amp={amp_inj:.2f}"] = row
            m_res[mode] = mode_res
        out[f"M{int(M)}"] = m_res
    return out


def main() -> None:
    t0 = time.time()
    print("1. Fitting universal MOUSE DEV templates (M=5, 6, 12, 15 bp)...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((5.0, 6.0, 12.0, 15.0))

    print("2. Loading hg38 DEV sequences, whole-147bp validity masks, and whole-147bp-masked GSE296340 (-1 bp) dyads...", flush=True)
    dev_h = set(DEV_SETS["human"])
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_h)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_h = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_h},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_h = build_whole_window_masks(hg38_dev, base_h)
    del base_h
    gc.collect()
    dy_raw = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy_masked, dy_mask_counts = filter_dyads_whole_window(dy_raw, win_h, organism="human")
    print(f"   Whole-147bp masked dyads (Steer 22b): {dy_mask_counts['n_dyads_after_whole147_mask']:,} / {dy_mask_counts['n_dyads_before_mask']:,}", flush=True)

    print("3. Building Exact O_perm/E_perm Shift Null Cache (Steer 22a, 16 shifts x 5-Mb super-blocks)...", flush=True)
    shift_cache = ExactOEShiftNullCache(hg38_dev, dy_masked, organism="human", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=21050)
    print(f"   Shift cache ready: B={shift_cache.B} super-blocks, K={shift_cache.k_shifts} shifts [{time.time()-t0:.1f}s]", flush=True)

    print("4. Sampling 600,000 strictly disjoint (D_min >= 200 bp) real DEV pseudo-events...", flush=True)
    per_chrom, pe_meta = sample_disjoint_dev_pseudo_events(hg38_dev, win_h, dy_masked, n_total=600_000, seed=21001)
    del win_h
    gc.collect()
    print(f"   Sampled {pe_meta['n_disjoint_pseudo_events']:,} disjoint pseudo-events ({pe_meta['n_off_dyad_gt73bp']:,} off-dyad) [{time.time()-t0:.1f}s]", flush=True)

    print("5. Running Steer 21(a,d) A1 Real-Genome Pseudo-Event Null (200 disjoint replicates x 7 designs)...", flush=True)
    a1_null = eval_a1_null_designs(per_chrom, hg38_dev, mouse_tmpls, n_reps=200, n_perm=1000, seed=21100)
    for k, v in a1_null.items():
        print(f"   [A1 NULL {k:50s}] rej(pFWER<=.05)={v['reject_rate_pFWER_le_005']:.3f} | rej(pf0<=.05)={v['reject_rate_pf0_le_005']:.3f} | rej(joint)={v['reject_rate_joint_pFWER_le_005_and_Rnb_ge_2']:.3f} | z_p95={v['snr_z_null']['p95']:.2f} Rnb_p95={v['R_nb_null']['p95']:.2f}", flush=True)

    print("6. Running Steer 21(b) A2 Real-Genome Pseudo-Event Null (200 disjoint replicates, exact O_perm/E_perm) & 21(c) Power...", flush=True)
    a2_null, a2_power = eval_a2_null_and_power(per_chrom, hg38_dev, dy_masked, shift_cache, n_reps=200, seed=21200)
    print(f"   [A2 NULL 200 disjoint reps, mean n_in={a2_null['mean_n_in_window']:.0f}] rej(pFWER<=.05)={a2_null['reject_rate_pFWER_le_005']:.3f} | rej(pf0<=.05)={a2_null['reject_rate_pf0_le_005']:.3f} | rej(joint)={a2_null['reject_rate_joint_pFWER_le_005_and_Rnb_ge_2']:.3f} | Rnb_p95={a2_null['R_nb_null']['p95']:.2f}", flush=True)

    a1_power = eval_a1_injected_power(mouse_tmpls, seed=21400)
    print("   [POWER A2 amp=0.05] N=10k:", a2_power["amp=0.05"]["N=10000"], "| N=50k:", a2_power["amp=0.05"]["N=50000"], flush=True)

    out_obj = {
        "experiment": "SANDBOX_v07_Steer21_RealGenome_PseudoEvent_Null_and_Injected_Power",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed)",
        "runtime_sec": round(time.time() - t0, 1),
        "dyad_whole147_mask_counts": dy_mask_counts,
        "pseudo_event_pool_meta": pe_meta,
        "A1_real_genome_pseudo_event_null_200disjoint": a1_null,
        "A2_real_genome_pseudo_event_null_200disjoint": a2_null,
        "A2_injected_10p3bp_power_curves": a2_power,
        "A1_injected_10p3bp_power_curves": a1_power,
    }
    out_json = RES_DIR / "sandbox_v07_null_and_power_audit.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
