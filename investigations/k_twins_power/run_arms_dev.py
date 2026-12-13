#!/usr/bin/env python3
"""Step 4: Compare 1:1 vs 1:K K-Twins on Matched Event Sets Across All DEV Arms.

Evaluates K in {1, 2, 4, 8, 'all'} on 100% identical matched event sets across:
  - Passing arms: Track 1 (SBS7a, SBS7d, SBS7c, SBS17a, SBS17b, SBS1),
    Track 2 (PFV_WT, MLV_WT), Track 4 (UV_CPD_Cell_119249, UV_CPD_GM12878,
    cfDNA_Short_IH02, 1000G_chr22_Rare_AC2_5_nonCpG, 1000G_chr22_AC1_nonCpG)
  - Failed / retired arms: Retired Tier-2 somatic (SBS18, SBS5, SBS40, SBS12,
    SBS4_Lung, SBS4_Liver, SBS9, SBS22), Track 2 (HIV1_293T_WT, HIV1_HeLa,
    piggyBat_WT, piggyBat_Mut), Track 4 (cfDNA_Mono_IH02, 1000G_chr22_Rare_CpG,
    1000G_chr22_AC1_CpG, 1000G_chr22_Common_nonCpG, 1000G_chr22_Common_CpG),
    and Track 3 TFBS (8 TFs: FOXA1, SOX2, SPI1, MAX, NRF1, CTCF, GATA3, TP53)
  - Negative / naked controls & paired Cell-vs-Naked contrasts:
    PFV_Naked, UV_CPD_Naked, UV_64PP_Naked, SBS2, SBS13, SBS3, MMRd_pool

STRICT INVARIANT: DEV ONLY (VAL_DEV and VAULT_FINAL strictly blocked).

Writes:
  - investigations/k_twins_power/results/arms_dev.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from core import (
    ALL_FREQS,
    DEV_CHROMS,
    F0_IDX,
    N_ON,
    T_STEP_146,
    T_STEP_147_HALF,
    eval_ktwins_nested,
    is_held_out,
    is_vault_final,
    proj_gls_batch,
    summarize_spectrum_rademacher,
)
from data_loaders import (
    DATA_DIR,
    T3_DIR,
    FastChainLiftOverSplit,
    build_empirical_pwm_split,
    load_1000g_germline_split,
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
    load_unibind_tf_split,
    split_chroms,
)
from weft_phase.analysis import _compare_paired_a1
from weft_phase.dsp import BASE_LUT, build_masked_gls_matrix, encode_seqs, load_mouse_templates

OUT_JSON = Path(__file__).resolve().parent / "results" / "arms_dev.json"
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _compact_arm_res(res: dict) -> dict:
    """Keep compact summary + full K table (strip long spectral arrays from JSON bloat)."""
    out = {k: v for k, v in res.items() if k != "by_K"}
    out["by_K"] = {}
    for kl, kd in res.get("by_K", {}).items():
        kd_c = {k: v for k, v in kd.items() if k != "channels"}
        kd_c["channels"] = {}
        for ch, cd in kd.get("channels", {}).items():
            kd_c["channels"][ch] = {k: v for k, v in cd.items() if k != "s1_spectrum"}
        out["by_K"][kl] = kd_c
    return out


def eval_track3_tf_ktwins(
    tf: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    split: str = "DEV",
    k_vals: tuple[int | str, ...] = (1, 2, 4, 8, "all"),
    seed: int = 5101,
) -> dict:
    """Evaluate 1:K local PWM-score-matched unbound motif controls (+/-2.5 kb, >=500 bp from bound)
    at M=15 bp for a Track 3 TF on `split`.
    """
    rng = np.random.default_rng([2026, 12, 13, seed])
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    bound_by_c, all_bound_by_c, dom_w, is_half = load_unibind_tf_split(tf, split, hg38_seqs, win_ok)
    hg38_codes = {
        c: BASE_LUT[np.frombuffer(hg38_seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        for c in sorted(target)
        if not is_held_out("human", c, allow_val_dev=allow_vd)
    }
    pwm_fwd, pwm_rev, bound_scores = build_empirical_pwm_split(bound_by_c, hg38_codes, dom_w, is_half, split=split)

    tmpls = load_mouse_templates()
    w_conj_list = [tmpls[15]["w12"].conj(), tmpls[15]["w_ww"].conj()]
    ch_list = ["rank12", "WW-SS"]
    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    P_m = build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=15.0, taper="dpss")
    F = ALL_FREQS.size
    r_end = 75 if is_half else 74
    c_off = (dom_w // 2 - 1) if is_half else (dom_w // 2)
    half_span = 2500

    k_labels = [str(k) for k in k_vals]
    mb_map: dict[int, int] = {}
    mb_w: dict[str, list[float]] = {kl: [] for kl in k_labels}
    mb_z: dict[tuple[str, str], list[np.ndarray]] = {(kl, ch): [] for kl in k_labels for ch in ch_list}
    keff_lists: dict[str, list[np.ndarray]] = {kl: [] for kl in k_labels}
    score_errs_k1: list[float] = []
    score_errs_k8: list[float] = []

    def _gbi(mid: int) -> int:
        bi = mb_map.get(mid)
        if bi is None:
            bi = len(mb_w[k_labels[0]])
            mb_map[mid] = bi
            for kl in k_labels:
                mb_w[kl].append(0.0)
                for ch in ch_list:
                    mb_z[(kl, ch)].append(np.zeros(F, dtype=np.complex128))
        return bi

    n_in = n_matched = 0
    chroms = sorted(c for c in target if not is_held_out("human", c, allow_val_dev=allow_vd))
    for ci, c in enumerate(chroms):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        bp, bst, _ = bound_by_c[c]
        bsc = bound_scores[c]
        n_in += int(bp.size)
        if bp.size == 0:
            continue
        arr_c = hg38_codes[c]
        w_ok = win_ok[c]
        all_b = all_bound_by_c[c]
        L_c = arr_c.size
        s_str = hg38_seqs[c]

        kept_b_idx = []
        pools_u: list[tuple[np.ndarray, np.ndarray]] = []
        for i in range(bp.size):
            p0 = int(bp[i])
            target_sc = float(bsc[i])
            lo = max(85, p0 - half_span)
            hi = min(L_c - 85 - dom_w, p0 + half_span)
            if hi - lo < 1200:
                continue
            sub = arr_c[lo : hi + dom_w]
            n_pos = hi - lo
            centers = np.arange(lo + c_off, lo + c_off + n_pos, dtype=np.int64)
            ok = (w_ok[centers] & w_ok[centers + 1]) & (np.abs(centers - p0) >= 500)
            if all_b.size > 0 and np.any(ok):
                i0 = int(np.searchsorted(all_b, lo + c_off - 500))
                i1 = int(np.searchsorted(all_b, hi + c_off + 500, side="right"))
                for b_near in all_b[i0:i1]:
                    lo_ex = int(b_near) - 500 - (lo + c_off)
                    hi_ex = int(b_near) + 501 - (lo + c_off)
                    if hi_ex > 0 and lo_ex < n_pos:
                        ok[max(0, lo_ex) : min(n_pos, hi_ex)] = False
            v_idx = np.flatnonzero(ok)
            if v_idx.size < 20:
                continue
            s_f = np.zeros(v_idx.size, dtype=np.float32)
            s_r = np.zeros(v_idx.size, dtype=np.float32)
            ok_acgt = np.ones(v_idx.size, dtype=np.bool_)
            for k in range(dom_w):
                bk = sub[v_idx + k]
                ok_acgt &= (bk < 4)
                bk_c = np.minimum(bk, 3)
                s_f += pwm_fwd[bk_c, k]
                s_r += pwm_rev[bk_c, k]
            if not np.any(ok_acgt):
                continue
            df = np.where(ok_acgt, np.abs(s_f - target_sc), 1e9)
            dr = np.where(ok_acgt, np.abs(s_r - target_sc), 1e9)
            use_f = df <= dr
            best_err = np.where(use_f, df, dr)
            best_st = np.where(use_f, 1, -1)
            hit_i = np.flatnonzero(best_err <= 2.0)
            if hit_i.size == 0:
                continue
            # Sort by closest PWM score match, then take up to 32 closest
            ord_h = hit_i[np.argsort(best_err[hit_i], kind="mergesort")][:32]
            kept_b_idx.append(i)
            pools_u.append((centers[v_idx[ord_h]], best_st[ord_h].astype(np.int8)))
            score_errs_k1.append(float(best_err[ord_h[0]]))
            score_errs_k8.append(float(np.mean(best_err[ord_h[:8]])))

        if not kept_b_idx:
            continue
        k_idx = np.asarray(kept_b_idx, dtype=np.int64)
        bp_k = bp[k_idx]
        bst_k = bst[k_idx]
        n_matched += int(bp_k.size)

        def _extract_oriented(pos_a: np.ndarray, st_a: np.ndarray) -> np.ndarray:
            seqs_o = []
            for pv, sv in zip(pos_a.tolist(), st_a.tolist()):
                w_s = s_str[pv - 73 : pv + r_end]
                if sv < 0:
                    w_s = w_s.translate(COMP_TRANS)[::-1]
                seqs_o.append(w_s)
            return encode_seqs(seqs_o)

        chunk_sz = 4000
        for st in range(0, bp_k.size, chunk_sz):
            en = min(st + chunk_sz, bp_k.size)
            pb, sb = bp_k[st:en], bst_k[st:en]
            pls = pools_u[st:en]
            mbs = ci * 1_000_000 + (pb // 10_000)
            um, im = np.unique(mbs, return_inverse=True)
            bis = [_gbi(int(m)) for m in um]

            z_ev_list = proj_gls_batch(_extract_oriented(pb, sb), P_m, w_conj_list)

            lens = np.array([pl[0].size for pl in pls], dtype=np.int64)
            flat_p = np.concatenate([pl[0] for pl in pls])
            flat_s = np.concatenate([pl[1] for pl in pls])
            z_tw_flat_list = proj_gls_batch(_extract_oriented(flat_p, flat_s), P_m, w_conj_list)

            offs_ev = np.zeros(len(pls) + 1, dtype=np.int64)
            np.cumsum(lens, out=offs_ev[1:])
            s_idx = offs_ev[:-1]

            for kl, kval in zip(k_labels, k_vals):
                ke = lens if kval == "all" else np.minimum(lens, int(kval))
                keff_lists[kl].append(ke)
                cnts = np.bincount(im, minlength=um.size)
                for ui, bi in enumerate(bis):
                    mb_w[kl][bi] += float(cnts[ui])
                for chi, ch in enumerate(ch_list):
                    csum = np.zeros((flat_p.size + 1, F), dtype=np.complex128)
                    np.cumsum(z_tw_flat_list[chi], axis=0, out=csum[1:])
                    z_ctrl = (csum[s_idx + ke] - csum[s_idx]) / ke[:, None]
                    dz = z_ev_list[chi] - z_ctrl
                    gr = np.zeros((um.size, F), dtype=np.float64)
                    gi = np.zeros((um.size, F), dtype=np.float64)
                    np.add.at(gr, im, dz.real)
                    np.add.at(gi, im, dz.imag)
                    for ui, bi in enumerate(bis):
                        mb_z[(kl, ch)][bi] += gr[ui] + 1j * gi[ui]

    B = len(mb_map)
    out = {
        "tf": tf,
        "dom_w": int(dom_w),
        "is_half": bool(is_half),
        "n_bound_input": int(n_in),
        "n_bound_matched_pwm": int(n_matched),
        "n_clusters": int(B),
        "mean_pwm_err_k1": round(float(np.mean(score_errs_k1)) if score_errs_k1 else 0.0, 3),
        "mean_pwm_err_k8": round(float(np.mean(score_errs_k8)) if score_errs_k8 else 0.0, 3),
        "by_K": {},
    }
    if B < 20 or n_matched < 100:
        return out

    signs = rng.choice(np.array([-1.0, 1.0]), size=(1000, B))
    boot_idx = rng.integers(0, B, size=(1000, B))
    for kl in k_labels:
        ke = np.concatenate(keff_lists[kl])
        mean_inv_k = float(np.mean(1.0 / ke))
        theo_ceil = float(np.sqrt(2.0 / (1.0 + mean_inv_k)))
        w_clus = np.asarray(mb_w[kl], dtype=np.float64)
        k_entry = {
            "K_eff_mean": round(float(np.mean(ke)), 3),
            "theo_snr_gain_vs_1": round(theo_ceil, 4),
            "channels": {},
        }
        for ch in ch_list:
            Z_clus = np.vstack(mb_z[(kl, ch)])
            res_ch = summarize_spectrum_rademacher(Z_clus, w_clus, signs, boot_idx, 1000, 1000)
            res_ch.pop("s1_spectrum", None)
            k_entry["channels"][ch] = res_ch
        out["by_K"][kl] = k_entry

    base = out["by_K"]["1"]["channels"]
    for kl, kd in out["by_K"].items():
        for ch in ch_list:
            c_cur = kd["channels"][ch]
            c_1 = base[ch]
            sg = c_cur["snr_z_f0"] / max(c_1["snr_z_f0"], 1e-12)
            rg = c_cur["R_nb"] / max(c_1["R_nb"], 1e-12) if c_1["R_nb"] > 0 else 0.0
            kd["channels"][ch]["emp_snr_gain_vs_1"] = round(sg, 4)
            kd["channels"][ch]["emp_Rnb_gain_vs_1"] = round(rg, 4)
    return out


def main() -> None:
    t0 = time.time()
    print("=== Step 4: 1:1 vs 1:K K-Twins Across All DEV Arms ===", flush=True)
    hg38_dev, _, win_ok = load_hg38_split_and_masks("DEV")
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="DEV")
    k_vals = (1, 2, 4, 8, "all")

    results: dict = {
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL strictly sealed)",
        "arms": {},
        "paired_cell_vs_naked": {},
        "track3_tfs_pwm_matched": {},
    }

    # 1. Track 1 Somatic (18 arms covering passing, retired Tier-2, and negative controls)
    print("\n[1/5] Track 1 Somatic Arms (M=5 bp, donor-clustered, max_events=120k)...", flush=True)
    t1_data = load_track1_somatic("DEV", hg38_dev, win_ok)
    t1_arms = [
        ("SBS7a", "passing"), ("SBS7d", "passing"), ("SBS7c", "passing"),
        ("SBS17a", "passing"), ("SBS17b", "passing"), ("SBS1", "passing"),
        ("SBS18", "retired_tier2"), ("SBS5", "retired_tier2"), ("SBS40", "retired_tier2"),
        ("SBS12", "retired_tier2"), ("SBS4_LungNonPCAWG", "retired_tier2"), ("SBS4_LiverICGC", "retired_tier2"),
        ("SBS9", "failed_tier2"), ("SBS22", "failed_tier2"),
        ("SBS2", "negative_ctrl"), ("SBS13", "negative_ctrl"), ("SBS3", "negative_ctrl"), ("MMRd_pool", "negative_ctrl"),
    ]
    for ai, (arm, grp) in enumerate(t1_arms):
        pos_by_c, grp_by_c = t1_data[arm]
        res = eval_ktwins_nested(
            hg38_dev, win_ok, pos_by_c, organism="human", mask_radius=5.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            groups_by_c=grp_by_c, max_events=120_000, seed=3100 + ai,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 1
        results["arms"][arm] = c_res
        r1 = c_res["by_K"]["1"]["channels"]["rank12"]
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  T1 {arm:18s} ({grp:13s}) n={c_res['n_events_matched']:6d} Keff8={c_res['by_K']['8']['K_eff_mean']:4.2f} | "
              f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
              f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 2. Track 2 Retroviral & TE (M=12 bp, 10-kb macro-blocks)
    print("\n[2/5] Track 2 Retroviral/TE Arms (M=12 bp, 10-kb macro-blocks, max_events=100k)...", flush=True)
    t2_specs = [
        ("PFV_Cellular_WT_hg38", "passing", 200, 500),
        ("MLV_K562_WT", "passing", 200, 500),
        ("HIV1_293T_WT", "failed", 200, 500),
        ("HIV1_HeLa_All_Matched", "failed", 200, 500),
        ("piggyBat_WT_HCT116_hg38", "failed", 200, 1000),
        ("piggyBat_Mut_HCT116_hg38", "failed", 200, 1000),
        ("PFV_InVitro_NakedDNA_hg38", "negative_ctrl", 200, 500),
    ]
    mb_t2 = {}
    for ai, (arm, grp, dmin, dmax) in enumerate(t2_specs):
        pos_by_c, is_half, mmode = load_track2_arm(arm, "DEV", hg38_dev, win_ok, fast_lo=fast_lo, seed=4000 + ai)
        used_sets = {c: set(int(x) for x in pa.tolist()) for c, pa in pos_by_c.items()} if mmode == "ttaa" else None
        need_mb = arm in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38")
        out = eval_ktwins_nested(
            hg38_dev, win_ok, pos_by_c, organism="human", mask_radius=12.0, is_half=is_half,
            k_values=k_vals, d_min=dmin, d_max=dmax, match_mode=mmode,
            max_events=100_000, seed=4100 + ai, used_sets=used_sets, return_mb_dicts=need_mb,
        )
        if need_mb:
            res, mb_d = out
            mb_t2[arm] = mb_d
        else:
            res = out
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 2
        results["arms"][arm] = c_res
        r1 = c_res["by_K"]["1"]["channels"]["rank12"]
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  T2 {arm:26s} ({grp:13s}) n={c_res['n_events_matched']:6d} Keff8={c_res['by_K']['8']['K_eff_mean']:4.2f} | "
              f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
              f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # Paired PFV Cell vs Naked A1 swap across K
    if "PFV_Cellular_WT_hg38" in mb_t2 and "PFV_InVitro_NakedDNA_hg38" in mb_t2:
        sw_pfv = {}
        for kl in [str(k) for k in k_vals]:
            zc, nc = mb_t2["PFV_Cellular_WT_hg38"][kl]["mb_z_r12"], mb_t2["PFV_Cellular_WT_hg38"][kl]["mb_w"]
            zn, nn = mb_t2["PFV_InVitro_NakedDNA_hg38"][kl]["mb_z_r12"], mb_t2["PFV_InVitro_NakedDNA_hg38"][kl]["mb_w"]
            sw_pfv[kl] = _compare_paired_a1(zc, nc, zn, nn, n_perm=1000, n_boot=1000, seed=4301)
        results["paired_cell_vs_naked"]["PFV_Cell_vs_Naked_A1"] = sw_pfv

    # 3. Track 4a UV & 4c cfDNA (M=6 bp, max_events=80k)
    print("\n[3/5] Track 4a UV & 4c cfDNA Arms (M=6 bp, max_events=80k)...", flush=True)
    mb_uv = {}
    for ai, (arm, grp) in enumerate([
        ("UV_CPD_Cellular_GSE119249", "passing"),
        ("UV_CPD_GM12878_GSE98025", "passing"),
        ("UV_CPD_NakedDNA_GSE119249", "negative_ctrl"),
        ("UV_64PP_NakedDNA_GSE98025", "negative_ctrl"),
    ]):
        pos_by_c, is_half = load_track4_uv_arm(arm, "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
        need_mb = arm in ("UV_CPD_Cellular_GSE119249", "UV_CPD_NakedDNA_GSE119249")
        out = eval_ktwins_nested(
            hg38_dev, win_ok, pos_by_c, organism="human", mask_radius=6.0, is_half=is_half,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=6001 + ai, return_mb_dicts=need_mb,
        )
        if need_mb:
            res, mb_d = out
            mb_uv[arm] = mb_d
        else:
            res = out
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["arms"][arm] = c_res
        r1 = c_res["by_K"]["1"]["channels"]["rank12"]
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} Keff8={c_res['by_K']['8']['K_eff_mean']:4.2f} | "
              f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
              f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    if "UV_CPD_Cellular_GSE119249" in mb_uv and "UV_CPD_NakedDNA_GSE119249" in mb_uv:
        sw_uv = {}
        for kl in [str(k) for k in k_vals]:
            zc, nc = mb_uv["UV_CPD_Cellular_GSE119249"][kl]["mb_z_r12"], mb_uv["UV_CPD_Cellular_GSE119249"][kl]["mb_w"]
            zn, nn = mb_uv["UV_CPD_NakedDNA_GSE119249"][kl]["mb_z_r12"], mb_uv["UV_CPD_NakedDNA_GSE119249"][kl]["mb_w"]
            sw_uv[kl] = _compare_paired_a1(zc, nc, zn, nn, n_perm=1000, n_boot=1000, seed=6501)
        results["paired_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_A1"] = sw_uv

    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_dev, win_ok)
    for ai, (arm, pos_d, grp) in enumerate([
        ("cfDNA_Short_100_150_5pEnd", cf_short, "passing"),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, "retired_tier1"),
    ]):
        res = eval_ktwins_nested(
            hg38_dev, win_ok, pos_d, organism="human", mask_radius=6.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=6201 + ai,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["arms"][arm] = c_res
        r1 = c_res["by_K"]["1"]["channels"]["rank12"]
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} Keff8={c_res['by_K']['8']['K_eff_mean']:4.2f} | "
              f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
              f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 4. Track 4d 1000G chr22 Germline (M=5 bp)
    print("\n[4/5] Track 4d 1000G chr22 Germline Arms (M=5 bp)...", flush=True)
    g1k = load_1000g_germline_split("DEV", hg38_dev, win_ok)
    for bi, (bname, grp) in enumerate([
        ("Rare_AC2_5_nonCpG", "passing"),
        ("AC1_nonCpG", "passing"),
        ("Rare_AC2_5_CpG", "failed"),
        ("AC1_CpG", "failed"),
        ("Common_AF5pct_nonCpG", "failed"),
        ("Common_AF5pct_CpG", "failed"),
    ]):
        arm = f"1000G_chr22_{bname}"
        res = eval_ktwins_nested(
            hg38_dev, win_ok, g1k[bname], organism="human", mask_radius=5.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=6700 + bi,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["arms"][arm] = c_res
        r1 = c_res["by_K"]["1"]["channels"]["rank12"]
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} Keff8={c_res['by_K']['8']['K_eff_mean']:4.2f} | "
              f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
              f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 5. Track 3 TFBS (8 focal TFs with 1:K PWM-matched unbound controls, M=15 bp)
    print("\n[5/5] Track 3 TFBS (8 TFs, 1:K PWM-matched unbound controls, M=15 bp)...", flush=True)
    for ti, tf in enumerate(("FOXA1", "SOX2", "SPI1", "MAX", "NRF1", "CTCF", "GATA3", "TP53")):
        tres = eval_track3_tf_ktwins(tf, hg38_dev, win_ok, split="DEV", k_vals=k_vals, seed=5100 + ti)
        results["track3_tfs_pwm_matched"][tf] = tres
        if "1" in tres["by_K"]:
            r1 = tres["by_K"]["1"]["channels"]["rank12"]
            r8 = tres["by_K"]["8"]["channels"]["rank12"]
            print(f"  T3 {tf:8s} n={tres['n_bound_matched_pwm']:6d} Keff8={tres['by_K']['8']['K_eff_mean']:4.2f} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} Rnb={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} ({r8['emp_snr_gain_vs_1']:.2f}x) Rnb={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    results["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {results['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
