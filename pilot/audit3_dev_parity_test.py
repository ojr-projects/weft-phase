#!/usr/bin/env python3
"""Steer 32 Mandatory Committed DEV Parity Test: AUDIT 3 Functions vs. Frozen `0cce49b` Originals.

Verifies exact numerical parity on real `DEV` data (`VAL_DEV` and `VAULT_FINAL` strictly sealed)
for EVERY re-implemented helper and driver in `pilot/audit3_vault_core.py` and
`pilot/audit3_vault_runner.py` against its frozen `0cce49b` original:
  1. `FastChainLiftOverSplit("DEV")` vs `sandbox_v01.FastChainLiftOver` (5,000 chr22 coords)
  2. `compute_dyad_ww_and_ctx64_split("DEV")` vs `cp1_g1a_claimA_somatic.compute_dyad_ww_and_ctx64`
  3. `precompute_dyad_4mer_split("DEV")` vs `sandbox_v03.precompute_dyad_4mer_and_ttaa`
  4. `ExactOEShiftNullCacheSplit("DEV")` (`k=3` & `k=4`, `is_half=False` & `True`) vs `sandbox_phase_mc.ExactOEShiftNullCache`
  5. Track 1 `run_a1_track1_split` + `run_a2_track1_split` vs frozen `sandbox_v01.run_a1_mapfree_mc` + `cp1_g1a.run_a2_overlay` (real `DEV` `SBS17b`!)
  6. Track 2 `load_integration_arm_split` + `run_a1_track2_split` + `run_a2_generic_split` vs frozen `sandbox_v03` (`load_integration_arm`, `run_a1_integration_mc`, `run_a2_integration_overlay` on real `DEV` `PFV_Cellular_WT_hg38`!)
  7. Track 4 `filter_and_thin_split` + `run_a1_track4_split` vs frozen `sandbox_v05` (`filter_and_thin_dev`, `run_a1_generic_mc` on real `DEV` `PFV_Cellular_WT_hg38`!)

STRICT INVARIANT: `DEV` ONLY — ZERO `VAL_DEV` or `VAULT_FINAL` chromosomes read!

Writes:
  - results/audit3_dev_parity_test.json
"""
from __future__ import annotations

import gc
import json
import time
from pathlib import Path
import numpy as np

from audit3_vault_core import (
    DATA_DIR,
    REPO_ROOT,
    RES_DIR,
    STAGED_DIR,
    ExactOEShiftNullCacheSplit,
    FastChainLiftOverSplit,
    build_split_masks,
    compute_dyad_ww_and_ctx64_split,
    load_hg_split,
    load_split_dyads,
    precompute_dyad_4mer_split,
    run_a2_generic_split,
)
from audit3_vault_runner import (
    filter_and_thin_split,
    load_integration_arm_split,
    run_a1_track1_split,
    run_a1_track2_split,
    run_a1_track4_split,
    run_a2_track1_split,
)
from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import compute_dyad_ww_and_ctx64, load_somatic_dev, run_a2_overlay
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, _BASE_LUT as BASE_ENC
from sandbox_phase_mc import ExactOEShiftNullCache, T_STEP_146, build_masked_gls_matrix, filter_dyads_whole_window, wrap_deg
from sandbox_v01_pancancer_atlas import FastChainLiftOver, run_a1_mapfree_mc
from sandbox_v03_retroviral_causal import (
    T2_DIR,
    fit_universal_mouse_templates,
    load_integration_arm,
    precompute_dyad_4mer_and_ttaa,
    run_a1_integration_mc,
    run_a2_integration_overlay,
)
from sandbox_v05_damage_dsb_cfdna_germline import filter_and_thin_dev, run_a1_generic_mc


def main() -> None:
    t0 = time.time()
    dev_set = set(DEV_SETS["human"])
    print("=== STEER 32 DEV PARITY TEST: AUDIT 3 vs. FROZEN 0cce49b ===", flush=True)

    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    chain_gz = DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"
    dy_path = STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"

    print("1. Loading hg38 DEV via both frozen and AUDIT 3 loaders...", flush=True)
    hg38_f, lens_f = load_hg_autosomes(hg38_fa, keep_chroms=dev_set)
    hg38_a, lens_a = load_hg_split(hg38_fa, "DEV")
    assert set(hg38_f.keys()) == set(hg38_a.keys()) == dev_set
    assert all(hg38_f[c] == hg38_a[c] for c in dev_set)
    # Free duplicate FASTA copy after exact byte-for-byte equality assertion
    hg38_f = hg38_a
    gc.collect()

    base_f = build_chrom_mask_arrays({c: lens_f[c] for c in dev_set}, umap_gz, rmsk_gz, trf_gz)
    base_a, win_a = build_split_masks(hg38_a, lens_a, "DEV", umap_gz, rmsk_gz, trf_gz)
    assert all(np.array_equal(base_f[c], base_a[c]) for c in dev_set)
    win_f = build_whole_window_masks(hg38_a, base_f)
    assert all(np.array_equal(win_f[c], win_a[c]) for c in dev_set)
    # Free duplicate mask copies after exact equality assertion
    base_f = base_a
    win_f = win_a
    gc.collect()

    dy_f, meta_f = filter_dyads_whole_window(load_staged_tsv(dy_path, "human"), win_f, "human")
    dy_a, meta_a = load_split_dyads(dy_path, win_a, "DEV")
    assert meta_f == meta_a and all(np.array_equal(dy_f[c], dy_a[c]) for c in dev_set)
    checks = {"fasta_masks_dyads_exact": True, "n_dyads_dev": meta_a["n_dyads_after_whole147_mask"]}

    print("2. Checking FastChainLiftOverSplit vs frozen FastChainLiftOver (5,000 chr22 coords)...", flush=True)
    lo_f = FastChainLiftOver(chain_gz, dev_set)
    lo_a = FastChainLiftOverSplit(chain_gz, "DEV")
    pts = np.random.default_rng(777).integers(16_000_000, 50_000_000, size=5000, dtype=np.int64)
    ok_f, ci_f, pos_f = lo_f.lift_batch("chr22", pts)
    ok_a, ci_a, pos_a = lo_a.lift_batch("chr22", pts)
    assert np.array_equal(ok_f, ok_a) and np.array_equal(ci_f[ok_f], ci_a[ok_a]) and np.array_equal(pos_f[ok_f], pos_a[ok_a])
    checks["fast_liftover_5000_exact"] = {"passed": True, "n_lifted": int(ok_f.sum())}

    print("3. Checking compute_dyad_ww_and_ctx64 & precompute_dyad_4mer exact parity...", flush=True)
    info_f = compute_dyad_ww_and_ctx64(hg38_f, dy_f)
    info_a = compute_dyad_ww_and_ctx64_split(hg38_a, dy_a, "DEV")
    ww_max_diff = float(np.max(np.abs(info_f[0] - info_a[0])))
    ctx_max_diff = int(np.max(np.abs(info_f[4] - info_a[4])))
    assert ww_max_diff < 1e-14 and ctx_max_diff == 0 and abs(info_f[3] - info_a[3]) < 1e-12
    m4i_f, m4h_f, _ = precompute_dyad_4mer_and_ttaa(hg38_f, dy_f)
    m4i_a, m4h_a = precompute_dyad_4mer_split(hg38_a, dy_a, "DEV")
    assert np.array_equal(m4i_f, m4i_a) and np.array_equal(m4h_f, m4h_a)
    checks["dyad_ww_ctx64_4mer_exact"] = {"passed": True, "ww_max_abs_diff": ww_max_diff, "ctx64_max_abs_diff": ctx_max_diff, "m4_exact": True}

    print("4. Checking ExactOEShiftNullCacheSplit (k=3 & k=4 half) vs frozen ExactOEShiftNullCache...", flush=True)
    sc3_f = ExactOEShiftNullCache(hg38_f, dy_f, organism="human", k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
    sc3_a = ExactOEShiftNullCacheSplit(hg38_a, dy_a, "DEV", k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
    assert np.array_equal(sc3_f.M_obs, sc3_a.M_obs) and np.array_equal(sc3_f.M_blk, sc3_a.M_blk)

    sc4h_f = ExactOEShiftNullCache(hg38_f, dy_f, organism="human", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
    sc4h_a = ExactOEShiftNullCacheSplit(hg38_a, dy_a, "DEV", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
    assert np.array_equal(sc4h_f.M_obs, sc4h_a.M_obs) and np.array_equal(sc4h_f.M_blk, sc4h_a.M_blk)
    checks["exact_oe_shift_cache_k3_and_k4half_exact"] = {"passed": True, "B_k3": sc3_a.B, "B_k4half": sc4h_a.B}

    print("5. Checking Track 1 A1 + A2 drivers on real DEV SBS17b...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((5.0, 12.0, 15.0))
    P_m5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
    som = load_somatic_dev(STAGED_DIR / "human_dev_somatic.tsv.gz")["SBS17b"]
    # Build tri64 tuple schema expected by sandbox_v01.run_a1_mapfree_mc
    m_dict_17b = {}
    for c in sorted(dev_set):
        tp, td = som["by_chrom"][c]
        s_bytes = np.frombuffer(hg38_f[c].encode("ascii"), dtype=np.uint8)
        b0, b1, b2 = BASE_ENC[s_bytes[tp - 1]], BASE_ENC[s_bytes[tp]], BASE_ENC[s_bytes[tp + 1]]
        ok3 = (b0 < 4) & (b1 < 4) & (b2 < 4)
        tp, td = tp[ok3], td[ok3]
        tri64 = (b0[ok3].astype(np.uint8) * 16 + b1[ok3].astype(np.uint8) * 4 + b2[ok3].astype(np.uint8))
        m_dict_17b[c] = (tp, td, tri64)

    a1_t1_f = run_a1_mapfree_mc("SBS17b", hg38_f, m_dict_17b, dy_f, mouse_tmpls[5.0], P_m5, seed=3103, masks_hg38=base_f, off_dyad_only=True)
    a1_t1_a = run_a1_track1_split(hg38_a, m_dict_17b, dy_a, mouse_tmpls[5.0], P_m5, base_a, "DEV", off_dyad_only=True, seed=3103)
    assert a1_t1_f["n_paired_a1"] == a1_t1_a["n_paired_a1"]
    assert a1_t1_f["rank12"] == a1_t1_a["rank12"], f"T1 A1 mismatch: {a1_t1_f['rank12']} vs {a1_t1_a['rank12']}"

    phi_flank_mc = wrap_deg(info_f[3] - a1_t1_f["rank12"]["phi_pred_rate_deg"])
    phi_flank_ww = wrap_deg(info_f[3] - a1_t1_f["WW-SS"]["phi_pred_rate_deg"])
    a2_t1_f, pd_f = run_a2_overlay("SBS17b", hg38_f, dy_f, som, phi_flank_mc, phi_flank_ww, info_f, n_perm=1000, n_boot=1000, seed=3203, is_gating=False, shift_cache=sc3_f)
    a2_t1_a, r_a = run_a2_track1_split(hg38_a, dy_a, som["by_chrom"], len(som["donors"]), a1_t1_a["rank12"]["phi_pred_rate_deg"], 180.0, info_a, sc3_a, "DEV", seed=3203)
    r_diff_t1 = float(np.max(np.abs(pd_f["r_obs"] - r_a)))
    assert r_diff_t1 < 1e-12
    assert a2_t1_f["n_mut_in_window_obs"] == a2_t1_a["n_mut_in_window_obs"]
    assert a2_t1_f["R_nb_S1_mut"] == a2_t1_a["R_nb_S1_mut"]
    assert a2_t1_f["p_FWER_block_shift_1000"] == a2_t1_a["p_FWER_shift_1000"]
    assert a2_t1_f["phi_rate_deg"] == a2_t1_a["phi_rate_deg"]
    assert a2_t1_f["approx_rel_rate_amp_f0"] == a2_t1_a["approx_rel_rate_amp_f0"]
    assert a2_t1_f["Delta_nb_donor_boot95_ci"] == a2_t1_a["Delta_nb_boot95_ci"]
    checks["track1_sbs17b_a1_and_a2_exact"] = {
        "passed": True,
        "a1_rank12_identical": True,
        "a2_r_obs_max_abs_diff": r_diff_t1,
        "a2_R_nb": a2_t1_a["R_nb_S1_mut"],
        "a2_amp_f0": a2_t1_a["approx_rel_rate_amp_f0"],
        "a2_phi_deg": a2_t1_a["phi_rate_deg"],
        "a2_p_FWER": a2_t1_a["p_FWER_shift_1000"],
    }

    print("6. Checking Track 2 load + A1 + A2 & Track 4 filter/thin + A1 on real DEV PFV_Cellular_WT_hg38...", flush=True)
    pfv_files = sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz"))
    pos_f, meta_pf = load_integration_arm(pfv_files, "hg38", "pfv_2bp", hg38_f, win_f, lo_f, seed=4000)
    pos_a, meta_pa = load_integration_arm_split(pfv_files, "hg38", "pfv_2bp", hg38_a, win_a, lo_a, "DEV", seed=4000)
    assert meta_pf["n_thinned_200bp"] == meta_pa["n_thinned_200bp"] and all(np.array_equal(pos_f[c], pos_a[c]) for c in dev_set)

    a1_t2_f = run_a1_integration_mc("PFV_WT", pos_f, True, False, hg38_f, win_f, mouse_tmpls, seed=4100)
    a1_t2_a = run_a1_track2_split(pos_a, True, hg38_a, win_a, mouse_tmpls, "DEV", seed=4100)
    assert a1_t2_f == a1_t2_a, f"T2 A1 mismatch!"

    phi_p = a1_t2_f["M12"]["rank12"]["phi_pred_rate_deg"]
    a2_t2_f, r2_f = run_a2_integration_overlay("PFV_WT", pos_f, True, False, hg38_f, dy_f, m4i_f, m4h_f, np.zeros(146, dtype=np.int64), phi_p, seed=4200, shift_cache=sc4h_f, a1_mask_M_bp=12.0)
    a2_t2_a, r2_a = run_a2_generic_split("PFV_WT", pos_a, True, hg38_a, dy_a, m4i_a, m4h_a, phi_p, 180.0, sc4h_a, "DEV", seed=4200, a1_mask_M_bp=12.0)
    r_diff_t2 = float(np.max(np.abs(r2_f - r2_a)))
    assert r_diff_t2 < 1e-12
    assert a2_t2_f["n_in_window"] == a2_t2_a["n_in_window"]
    assert a2_t2_f["R_nb_S1_mut"] == a2_t2_a["R_nb_S1_mut"]
    assert a2_t2_f["p_FWER_shift_1000"] == a2_t2_a["p_FWER_shift_1000"]
    assert a2_t2_f["phi_rate_deg"] == a2_t2_a["phi_rate_deg"]
    assert a2_t2_f["approx_rel_rate_amp_f0"] == a2_t2_a["approx_rel_rate_amp_f0"]
    assert a2_t2_f["Delta_nb_boot95_ci"] == a2_t2_a["Delta_nb_boot95_ci"]
    assert a2_t2_f["shl35_docking"]["excess_over_local_flank"] == a2_t2_a["shl35_docking"]["excess_over_local_flank"]
    checks["track2_pfv_load_a1_a2_exact"] = {
        "passed": True,
        "a1_identical": True,
        "a2_r_obs_max_abs_diff": r_diff_t2,
        "a2_R_nb": a2_t2_a["R_nb_S1_mut"],
        "a2_amp_f0": a2_t2_a["approx_rel_rate_amp_f0"],
        "a2_p_FWER": a2_t2_a["p_FWER_shift_1000"],
        "shl35_excess": a2_t2_a["shl35_docking"]["excess_over_local_flank"],
    }

    # Track 4 filter_and_thin_split + run_a1_track4_split vs frozen sandbox_v05
    ft_f, c_ft_f = filter_and_thin_dev(pos_f, "human", hg38_f, win_f, None, seed=6001)
    ft_a, c_ft_a = filter_and_thin_split(pos_a, hg38_a, win_a, None, "DEV", seed=6001)
    assert c_ft_f["n_thinned_200bp"] == c_ft_a["n_thinned_200bp"] and all(np.array_equal(ft_f[c], ft_a[c]) for c in dev_set)
    a1_t4_f = run_a1_generic_mc("PFV_T4_check", "human", ft_f, True, 12.0, hg38_f, win_f, mouse_tmpls[12.0], match_dinuc_at_center=True, seed=6101)
    a1_t4_a = run_a1_track4_split(ft_a, True, 12.0, hg38_a, win_a, mouse_tmpls[12.0], True, "DEV", seed=6101)
    assert a1_t4_f == a1_t4_a, f"T4 A1 mismatch!"
    checks["track4_filter_thin_and_a1_exact"] = {
        "passed": True,
        "n_thinned": c_ft_a["n_thinned_200bp"],
        "a1_identical": True,
    }

    out = {
        "test": "STEER_32_AUDIT3_DEV_PARITY_TEST_VS_FROZEN_0CCE49B",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL strictly sealed)",
        "all_checks_passed": True,
        "runtime_sec": round(time.time() - t0, 1),
        "checks": checks,
    }
    out_p = RES_DIR / "audit3_dev_parity_test.json"
    out_p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"=== ALL STEER 32 DEV PARITY CHECKS PASSED (EXACT MATCH) in {out['runtime_sec']}s -> {out_p.name} ===", flush=True)


if __name__ == "__main__":
    main()
