#!/usr/bin/env python3
"""Step 6: Out-of-Sample VAL_DEV Replication of 1:1 vs 1:K K-Twins.

Evaluates K in {1, 2, 4, 8, 'all'} strictly on VAL_DEV chromosomes (chr4, 6, 12, 14, 18, 21)
across passing arms, failed/retired arms, Track 3 TFs, and negative/naked controls.

STRICT INVARIANT: `is_vault_final()` blocks VAULT_FINAL (`chr2, chr8, chr10, chr16, chr20`)
as the VERY FIRST statement in every chromosome/parser loop; zero VAULT_FINAL bytes read.

Writes:
  - investigations/k_twins_power/results/valdev_replication.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from core import F0_IDX, eval_ktwins_nested, summarize_spectrum_rademacher
from data_loaders import (
    DATA_DIR,
    FastChainLiftOverSplit,
    load_1000g_germline_split,
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)
from run_arms_dev import _compact_arm_res, eval_track3_tf_ktwins
from weft_phase.analysis import _compare_paired_a1

OUT_JSON = Path(__file__).resolve().parent / "results" / "valdev_replication.json"


def _run_track1_v2_and_dl(hg38_vd: dict, win_ok: dict, t1_data: dict, results: dict) -> None:
    """Run combined_v2_preset (1:8, uncapped, [200,1500]) + DL-IVW across Track 1 VAL_DEV arms."""
    v2_t1_arms = [
        ("SBS17b", "passing"), ("SBS1", "passing"),
        ("SBS5", "retired_tier2"), ("SBS40", "retired_tier2"), ("SBS18", "retired_tier2"),
        ("SBS4_LungNonPCAWG", "retired_tier2"), ("SBS4_LiverICGC", "retired_tier2"),
        ("SBS2", "negative_ctrl"), ("SBS13", "negative_ctrl"),
    ]
    for ai, (arm, grp) in enumerate(v2_t1_arms):
        pos_by_c, grp_by_c = t1_data[arm]
        res, mb_d = eval_ktwins_nested(
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=5.0, is_half=False,
            k_values=(8,), d_min=200, d_max=1500, match_mode="3mer",
            groups_by_c=grp_by_c, max_events=None, ivw=False,
            seed=17100 + ai, allow_val_dev=True, return_mb_dicts=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 1
        results["combined_v2_preset"][arm] = c_res
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]

        if res.get("cluster_unit") == "donor_groups":
            d_keys = sorted(mb_d["8"]["mb_w"].keys())
            dn = np.array([mb_d["8"]["mb_w"][dk] for dk in d_keys], dtype=np.float64)
            dz_sum = np.vstack([mb_d["8"]["mb_z_r12"][dk] for dk in d_keys])
            Dk = dn.size
            mu_d = dz_sum / dn[:, None]
            sigma2_e = float(res["by_K"]["8"]["channels"]["rank12"]["var_event_f0"])
            v_d = np.maximum(sigma2_e, 1e-18) / dn
            w_fe = 1.0 / v_d
            mu_fe = np.sum(w_fe * mu_d[:, F0_IDX]) / np.sum(w_fe)
            Q = float(np.sum(w_fe * (np.abs(mu_d[:, F0_IDX] - mu_fe) ** 2)))
            df_q = max(Dk - 1, 1)
            C_dl = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
            tau2 = max(0.0, (Q - df_q) / max(C_dl, 1e-12))
            I2 = max(0.0, (Q - df_q) / max(Q, 1e-12))
            w_dl = 1.0 / (v_d + tau2)
            Z_dl = mu_d * w_dl[:, None]
            rng_dl = np.random.default_rng(17900 + ai)
            signs_dl = rng_dl.choice(np.array([-1.0, 1.0]), size=(1000, Dk))
            boot_dl = rng_dl.integers(0, Dk, size=(1000, Dk))
            dl_sum = summarize_spectrum_rademacher(Z_dl, w_dl, signs_dl, boot_dl, 1000, 1000)
            dl_sum.pop("s1_spectrum", None)
            dl_entry = {
                "group": grp,
                "n_events_matched": c_res["n_events_matched"],
                "n_donors": int(Dk),
                "kish_N_eff_event": round(float((dn.sum() ** 2) / np.sum(dn ** 2)), 2),
                "kish_eff_dl": round(float((w_dl.sum() ** 2) / np.sum(w_dl ** 2)), 2),
                "I2": round(I2, 4),
                "tau2_dl": round(tau2, 7),
                "event_n_d_rank12": r8,
                "dl_ivw_rank12": dl_sum,
            }
            results["track1_dl_ivw"][arm] = dl_entry
            print(f"  VAL v2+DL {arm:18s} n={c_res['n_events_matched']:6d} D={Dk:4d} I2={I2:.2f} | "
                  f"ev z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} | "
                  f"DL z={dl_sum['snr_z_f0']:5.2f} R={dl_sum['R_nb']:5.2f} p={dl_sum['p_FWER']:.4f}", flush=True)


def main() -> None:
    t0 = time.time()
    if "--update-dl-ivw" in sys.argv:
        print("=== Updating VAL_DEV Track 1 v2 + DL-IVW (VAULT_FINAL STRICTLY SEALED) ===", flush=True)
        hg38_vd, _, win_ok = load_hg38_split_and_masks("VAL_DEV")
        t1_data = load_track1_somatic("VAL_DEV", hg38_vd, win_ok)
        results = json.loads(OUT_JSON.read_text())
        results.setdefault("combined_v2_preset", {})
        results["track1_dl_ivw"] = {}
        _run_track1_v2_and_dl(hg38_vd, win_ok, t1_data, results)
        OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
        print(f"\nUpdated {OUT_JSON} in {round(time.time() - t0, 1)}s", flush=True)
        return

    print("=== Step 6: Out-of-Sample VAL_DEV Replication (VAULT_FINAL STRICTLY SEALED) ===", flush=True)
    hg38_vd, _, win_ok = load_hg38_split_and_masks("VAL_DEV")
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="VAL_DEV")
    k_vals = (1, 2, 4, 8, "all")

    results: dict = {
        "split": "VAL_DEV_ONLY (chr4, chr6, chr12, chr14, chr18, chr21; VAULT_FINAL strictly sealed)",
        "arms": {},
        "paired_cell_vs_naked": {},
        "track3_tfs_pwm_matched": {},
        "combined_v2_preset": {},
        "track1_dl_ivw": {},
    }

    # 1. Track 1 Somatic (passing + retired Tier-2 + negative controls)
    print("\n[1/6] VAL_DEV Track 1 Somatic Arms (M=5 bp, donor-clustered, max_events=120k)...", flush=True)
    t1_data = load_track1_somatic("VAL_DEV", hg38_vd, win_ok)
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
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=5.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            groups_by_c=grp_by_c, max_events=120_000, seed=13100 + ai, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 1
        results["arms"][arm] = c_res
        if "1" in c_res["by_K"]:
            r1 = c_res["by_K"]["1"]["channels"]["rank12"]
            r8 = c_res["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T1 {arm:18s} ({grp:13s}) n={c_res['n_events_matched']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 2. Track 2 Retroviral/TE
    print("\n[2/6] VAL_DEV Track 2 Retroviral/TE Arms (M=12 bp)...", flush=True)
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
        pos_by_c, is_half, mmode = load_track2_arm(arm, "VAL_DEV", hg38_vd, win_ok, fast_lo=fast_lo, seed=14000 + ai)
        used_sets = {c: set(int(x) for x in pa.tolist()) for c, pa in pos_by_c.items()} if mmode == "ttaa" else None
        need_mb = arm in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38")
        out = eval_ktwins_nested(
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=12.0, is_half=is_half,
            k_values=k_vals, d_min=dmin, d_max=dmax, match_mode=mmode,
            max_events=100_000, seed=14100 + ai, allow_val_dev=True, used_sets=used_sets, return_mb_dicts=need_mb,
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
        if "1" in c_res["by_K"]:
            r1 = c_res["by_K"]["1"]["channels"]["rank12"]
            r8 = c_res["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T2 {arm:26s} ({grp:13s}) n={c_res['n_events_matched']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    if "PFV_Cellular_WT_hg38" in mb_t2 and "PFV_InVitro_NakedDNA_hg38" in mb_t2:
        sw_pfv = {}
        for kl in [str(k) for k in k_vals]:
            zc, nc = mb_t2["PFV_Cellular_WT_hg38"][kl]["mb_z_r12"], mb_t2["PFV_Cellular_WT_hg38"][kl]["mb_w"]
            zn, nn = mb_t2["PFV_InVitro_NakedDNA_hg38"][kl]["mb_z_r12"], mb_t2["PFV_InVitro_NakedDNA_hg38"][kl]["mb_w"]
            sw_pfv[kl] = _compare_paired_a1(zc, nc, zn, nn, n_perm=1000, n_boot=1000, seed=14301)
        results["paired_cell_vs_naked"]["PFV_Cell_vs_Naked_A1"] = sw_pfv

    # 3. Track 4a UV & 4c cfDNA
    print("\n[3/6] VAL_DEV Track 4a UV & 4c cfDNA Arms (M=6 bp)...", flush=True)
    mb_uv = {}
    for ai, (arm, grp) in enumerate([
        ("UV_CPD_Cellular_GSE119249", "passing"),
        ("UV_CPD_GM12878_GSE98025", "passing"),
        ("UV_CPD_NakedDNA_GSE119249", "negative_ctrl"),
        ("UV_64PP_NakedDNA_GSE98025", "negative_ctrl"),
    ]):
        pos_by_c, is_half = load_track4_uv_arm(arm, "VAL_DEV", hg38_vd, win_ok, fast_lo=fast_lo)
        need_mb = arm in ("UV_CPD_Cellular_GSE119249", "UV_CPD_NakedDNA_GSE119249")
        out = eval_ktwins_nested(
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=6.0, is_half=is_half,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=16001 + ai, allow_val_dev=True, return_mb_dicts=need_mb,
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
        if "1" in c_res["by_K"]:
            r1 = c_res["by_K"]["1"]["channels"]["rank12"]
            r8 = c_res["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    if "UV_CPD_Cellular_GSE119249" in mb_uv and "UV_CPD_NakedDNA_GSE119249" in mb_uv:
        sw_uv = {}
        for kl in [str(k) for k in k_vals]:
            zc, nc = mb_uv["UV_CPD_Cellular_GSE119249"][kl]["mb_z_r12"], mb_uv["UV_CPD_Cellular_GSE119249"][kl]["mb_w"]
            zn, nn = mb_uv["UV_CPD_NakedDNA_GSE119249"][kl]["mb_z_r12"], mb_uv["UV_CPD_NakedDNA_GSE119249"][kl]["mb_w"]
            sw_uv[kl] = _compare_paired_a1(zc, nc, zn, nn, n_perm=1000, n_boot=1000, seed=16501)
        results["paired_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_A1"] = sw_uv

    cf_short, cf_mono = load_cfdna_ih02_split("VAL_DEV", hg38_vd, win_ok)
    for ai, (arm, pos_d, grp) in enumerate([
        ("cfDNA_Short_100_150_5pEnd", cf_short, "passing"),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, "retired_tier1"),
    ]):
        res = eval_ktwins_nested(
            hg38_vd, win_ok, pos_d, organism="human", mask_radius=6.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=16201 + ai, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["arms"][arm] = c_res
        if "1" in c_res["by_K"]:
            r1 = c_res["by_K"]["1"]["channels"]["rank12"]
            r8 = c_res["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 4. Track 4d 1000G chr18 Germline (M=5 bp)
    print("\n[4/6] VAL_DEV Track 4d 1000G chr18 Germline Arms (M=5 bp)...", flush=True)
    g1k = load_1000g_germline_split("VAL_DEV", hg38_vd, win_ok)
    for bi, (bname, grp) in enumerate([
        ("Rare_AC2_5_nonCpG", "passing"),
        ("AC1_nonCpG", "passing"),
        ("Rare_AC2_5_CpG", "failed"),
        ("AC1_CpG", "failed"),
        ("Common_AF5pct_nonCpG", "failed"),
        ("Common_AF5pct_CpG", "failed"),
    ]):
        arm = f"1000G_chr18_{bname}"
        res = eval_ktwins_nested(
            hg38_vd, win_ok, g1k[bname], organism="human", mask_radius=5.0, is_half=False,
            k_values=k_vals, d_min=200, d_max=500, match_mode="3mer",
            max_events=80_000, seed=16700 + bi, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["arms"][arm] = c_res
        if "1" in c_res["by_K"]:
            r1 = c_res["by_K"]["1"]["channels"]["rank12"]
            r8 = c_res["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T4 {arm:28s} ({grp:13s}) n={c_res['n_events_matched']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 5. Track 3 TFBS (6 focal TFs incl. GATA3, 1:K PWM-matched unbound controls)
    print("\n[5/6] VAL_DEV Track 3 TFBS (6 focal TFs, M=15 bp)...", flush=True)
    for ti, tf in enumerate(("FOXA1", "SOX2", "SPI1", "MAX", "NRF1", "GATA3")):
        tres = eval_track3_tf_ktwins(tf, hg38_vd, win_ok, split="VAL_DEV", k_vals=k_vals, seed=15100 + ti)
        results["track3_tfs_pwm_matched"][tf] = tres
        if "1" in tres["by_K"]:
            r1 = tres["by_K"]["1"]["channels"]["rank12"]
            r8 = tres["by_K"]["8"]["channels"]["rank12"]
            print(f"  VAL T3 {tf:8s} n={tres['n_bound_matched_pwm']:6d} | "
                  f"1:1 z={r1['snr_z_f0']:5.2f} R={r1['R_nb']:5.2f} p={r1['p_FWER']:.4f} | "
                  f"1:8 z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    # 6. Combined v2 Preset (1:8, uncapped max_events=None, d_max=1500, ivw=False, dpss_nw1.0) + Track 1 DL-IVW
    print("\n[6/6] VAL_DEV Combined v2 Preset (1:8, uncapped, band=[200,1500], ivw=False, dpss_nw1.0) + DL-IVW...", flush=True)
    _run_track1_v2_and_dl(hg38_vd, win_ok, t1_data, results)

    # Non-Track1 combined_v2_preset arms
    for ai, (arm, grp) in enumerate([
        ("PFV_Cellular_WT_hg38", "passing"),
        ("PFV_InVitro_NakedDNA_hg38", "negative_ctrl"),
        ("HIV1_293T_WT", "failed"),
    ]):
        pos_by_c, is_half, mmode = load_track2_arm(arm, "VAL_DEV", hg38_vd, win_ok, fast_lo=fast_lo, seed=17300 + ai)
        res = eval_ktwins_nested(
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=12.0, is_half=is_half,
            k_values=(8,), d_min=200, d_max=1500, match_mode=mmode,
            max_events=None, ivw=False, seed=17400 + ai, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 2
        results["combined_v2_preset"][arm] = c_res
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  VAL v2    {arm:28s} n={c_res['n_events_matched']:6d} | z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    for ai, (arm, grp) in enumerate([
        ("UV_CPD_Cellular_GSE119249", "passing"),
        ("UV_CPD_NakedDNA_GSE119249", "negative_ctrl"),
    ]):
        pos_by_c, is_half = load_track4_uv_arm(arm, "VAL_DEV", hg38_vd, win_ok, fast_lo=fast_lo)
        res = eval_ktwins_nested(
            hg38_vd, win_ok, pos_by_c, organism="human", mask_radius=6.0, is_half=is_half,
            k_values=(8,), d_min=200, d_max=1500, match_mode="3mer",
            max_events=None, ivw=False, seed=17500 + ai, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["combined_v2_preset"][arm] = c_res
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  VAL v2    {arm:28s} n={c_res['n_events_matched']:6d} | z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    for ai, (arm, pos_d, grp) in enumerate([
        ("cfDNA_Short_100_150_5pEnd", cf_short, "passing"),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, "retired_tier1"),
    ]):
        res = eval_ktwins_nested(
            hg38_vd, win_ok, pos_d, organism="human", mask_radius=6.0, is_half=False,
            k_values=(8,), d_min=200, d_max=1500, match_mode="3mer",
            max_events=None, ivw=False, seed=17600 + ai, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["combined_v2_preset"][arm] = c_res
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  VAL v2    {arm:28s} n={c_res['n_events_matched']:6d} | z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    for bi, (bname, grp) in enumerate([
        ("Rare_AC2_5_nonCpG", "passing"),
        ("Rare_AC2_5_CpG", "failed"),
        ("Common_AF5pct_nonCpG", "failed"),
    ]):
        arm = f"1000G_chr18_{bname}"
        res = eval_ktwins_nested(
            hg38_vd, win_ok, g1k[bname], organism="human", mask_radius=5.0, is_half=False,
            k_values=(8,), d_min=200, d_max=1500, match_mode="3mer",
            max_events=None, ivw=False, seed=17700 + bi, allow_val_dev=True,
        )
        c_res = _compact_arm_res(res)
        c_res["group"] = grp
        c_res["track"] = 4
        results["combined_v2_preset"][arm] = c_res
        r8 = c_res["by_K"]["8"]["channels"]["rank12"]
        print(f"  VAL v2    {arm:28s} n={c_res['n_events_matched']:6d} | z={r8['snr_z_f0']:5.2f} R={r8['R_nb']:5.2f} p={r8['p_FWER']:.4f}", flush=True)

    results["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {results['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
