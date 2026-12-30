#!/usr/bin/env python3
"""Steer 37 Expanded Committed DEV Parity Test: AUDIT 3 vs. Frozen `0cce49b` Originals.

Runs strictly on `DEV` (`VAL_DEV` and `VAULT_FINAL` sealed) with ZERO Python `assert` statements
(uses explicit RuntimeError checks that never vanish under `python -O`), captures git state BEFORE
opening its raw log, records commit hash, script SHA256s, tool versions, and MEASURED differences
across EVERY re-implemented helper, loader, driver, paired contrast, and evaluator in `AUDIT 3`:

  1. FASTA (`load_hg_split`), whole-147bp masks (`build_split_masks`), & DEV dyads (`load_split_dyads`)
  2. `FastChainLiftOverSplit("DEV")` vs frozen `FastChainLiftOver` (5,000 chr22 coords)
  3. `compute_dyad_ww_and_ctx64_split` & `precompute_dyad_4mer_split`
  4. `ExactOEShiftNullCacheSplit` for ALL THREE caches (`k=3`, `k=4 int`, `k=4 half`)
  5. Track 1 FULL vault-path loader (`parse_track1_mutations_split("DEV", ["SBS17b"])`) + `A1` + `A2`
     + `A_rot` on registered `180°` axis reproducing frozen `results/sandbox_v01_pancancer_atlas.json`
     (`SBS17b`: `R_nb = 24.981`, `amp_f0 = 0.3713`, `phi = 178.63°`)
  6. Track 2 `hg38` (`PFV_WT` & `PFV_Naked`) + `hg19->hg38` LiftOver (`MLV_K562_WT`) + paired
     cell-vs-naked `A1`, `A2 A_rot`, and `SHL ±3.5` contrasts vs frozen `sandbox_v03`
  7. Track 4 LiftOver `filter_and_thin_split`, integer-offset `A1` (`M=5` & `M=6`), and integer-offset
     `A2` with `k=4` integer shift cache + `A_rot` on `0°` axis
  8. Track 4 file loaders (`_load_bed_split`, `_load_cfdna_short_split` with real `bgzip`+`tabix` `.tbi`,
     `_load_1000g_rare_noncpg_split` on real hg38 chr22 CpG/non-CpG sequence) + VAULT exclusion & pre-read hashing
  9. Evaluator (`evaluate_summary_from_dicts`) on fixed all-PASS fixture + 14 single-criterion FAIL cases

Writes:
  - results/audit3_dev_parity_test.json
  - results/audit3_dev_parity_raw_log.txt
"""
from __future__ import annotations

import copy
import gc
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

from audit3_vault_core import (
    ALL_TRANSITIVE_CORE_SCRIPTS,
    DATA_DIR,
    REPO_ROOT,
    RES_DIR,
    STAGED_DIR,
    ExactOEShiftNullCacheSplit,
    FastChainLiftOverSplit,
    ProvenanceLedger,
    build_split_masks,
    collect_interpreter_flags,
    collect_tool_versions,
    compute_dyad_ww_and_ctx64_split,
    git_state_snapshot,
    load_hg_split,
    load_split_dyads,
    precompute_dyad_4mer_split,
    run_a2_generic_split,
    sha256_file,
)
from audit3_vault_runner import (
    TABIX_BIN,
    _load_1000g_rare_noncpg_split,
    _load_bed_split,
    _load_cfdna_short_split,
    evaluate_summary_from_dicts,
    filter_and_thin_split,
    load_integration_arm_split,
    parse_track1_mutations_split,
    run_a1_track1_split,
    run_a1_track2_split,
    run_a1_track4_split,
    run_a2_track1_split,
)
from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import compute_dyad_ww_and_ctx64
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, detrend_quad, s1_coeffs
from sandbox_phase_mc import (
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    ExactOEShiftNullCache,
    build_masked_gls_matrix,
    compare_paired_cell_vs_naked_a1,
    compare_paired_cell_vs_naked_a2,
    filter_dyads_whole_window,
)
from sandbox_v01_pancancer_atlas import FastChainLiftOver, build_signature_lookups
from sandbox_v03_retroviral_causal import (
    T2_DIR,
    _compute_shl35_metric,
    fit_universal_mouse_templates,
    load_integration_arm,
    precompute_dyad_4mer_and_ttaa,
    run_a1_integration_mc,
    run_a2_integration_overlay,
)
from sandbox_v05_damage_dsb_cfdna_germline import filter_and_thin_dev, run_a1_generic_mc

BGZIP_BIN = shutil.which("bgzip") or "/home/oliver/micromamba/envs/modtools/bin/bgzip"


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"PARITY CHECK FAILED: {msg}")


def _build_all_pass_evaluator_fixtures(dev_t1, dev_t2_raw, dev_t4, dev_1kg, val_sum):
    """Build synthetic VAULT dicts whose every arm passes all 5 criteria cleanly, for evaluator unit tests."""
    dev_t2 = dev_t2_raw["arms"]

    def _mk_std(dev_phi: float, dev_amp: float, is_t1: bool = False):
        a2 = {
            "n_mut_in_window_obs" if is_t1 else "n_in_window": 25000,
            "phi_rate_deg": round(dev_phi, 2),
            "approx_rel_rate_amp_f0": round(dev_amp, 4),
            "p_FWER_shift_1000": 0.001,
            "R_nb_S1_mut": 12.5,
            "Delta_nb_boot95_ci": [0.25, 0.45],
            "A_rot_dev_dir": 0.80,
            "A_rot_dev_dir_boot95_ci": [0.55, 1.05],
        }
        a1_rk = {"phi_pred_rate_deg": round(dev_phi, 2), "passes_joint_A1_gate": True, "p_FWER_mb_flip_1000": 0.001, "p_f0_mb_flip_1000": 0.001, "R_nb": 8.0, "snr_z_f0": 5.0}
        return a1_rk, a2

    vt1_arms = {}
    for arm in ("SBS7a", "SBS7d", "SBS17a", "SBS17b", "SBS1", "SBS7c"):
        d = dev_t1[arm]["A2_HeLa_chem_shiftm1"]
        a1_rk, a2 = _mk_std(float(d["phi_rate_deg"]), float(d["approx_rel_rate_amp_f0"]), is_t1=True)
        vt1_arms[arm] = {"A1_off_dyad_mouseMC": {"rank12": a1_rk}, "A2_HeLa_chem_shiftm1": a2}

    d_pfv = dev_t2["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]
    pfv_a1, pfv_a2 = _mk_std(float(d_pfv["phi_rate_deg"]), float(d_pfv["approx_rel_rate_amp_f0"]))
    nak_pfv_a1 = {"phi_pred_rate_deg": 170.0, "passes_joint_A1_gate": False}
    nak_pfv_a2 = {"n_in_window": 90000, "phi_rate_deg": 170.5, "approx_rel_rate_amp_f0": 0.025, "p_FWER_shift_1000": 0.004, "R_nb_S1_mut": 3.5}
    d_mlv = dev_t2["MLV_K562_WT"]["A2_HeLa_chem_shiftm1"]
    mlv_a1, mlv_a2 = _mk_std(float(d_mlv["phi_rate_deg"]), float(d_mlv["approx_rel_rate_amp_f0"]))
    vt2 = {
        "arms": {
            "PFV_Cellular_WT_hg38": {"A1_mapfree_mouseMC": {"M12": {"rank12": pfv_a1}}, "A2_HeLa_chem_shiftm1": pfv_a2},
            "PFV_InVitro_NakedDNA_hg38": {"A1_mapfree_mouseMC": {"M12": {"rank12": nak_pfv_a1}}, "A2_HeLa_chem_shiftm1": nak_pfv_a2},
            "MLV_K562_WT": {"A1_mapfree_mouseMC": {"M12": {"rank12": mlv_a1}}, "A2_HeLa_chem_shiftm1": mlv_a2},
        },
        "direct_pfv_cell_vs_naked": {
            "A1_M12_rank12": {"amp_diff_cell_minus_naked": 0.40, "amp_diff_boot95_ci": [0.30, 0.50]},
            "A2_HeLa_chem_dev_dir_180": {"p_FWER_cell_vs_naked_swap_1000": 0.001, "A_rot_diff_cell_minus_naked": 1.10, "A_rot_diff_boot95_ci": [0.90, 1.30]},
            "SHL35_cell_minus_naked": {"excess_diff": 2.10, "boot95_ci": [1.70, 2.50], "p_boot_prop_diff_gt0": 0.001},
        },
    }

    d_uv = dev_t4["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]
    uv_a1, uv_a2 = _mk_std(float(d_uv["phi_rate_deg"]), float(d_uv["approx_rel_rate_amp_f0"]))
    nak_uv_a1 = {"phi_pred_rate_deg": 40.0, "passes_joint_A1_gate": False}
    nak_uv_a2 = {"n_in_window": 180000, "phi_rate_deg": 15.0, "approx_rel_rate_amp_f0": 0.009, "p_FWER_shift_1000": 0.15, "R_nb_S1_mut": 2.1}
    d_gm = dev_t4["UV_CPD_GM12878_GSE98025"]["A2_chem_overlay"]
    gm_a1, gm_a2 = _mk_std(float(d_gm["phi_rate_deg"]), float(d_gm["approx_rel_rate_amp_f0"]))
    d_cf = dev_t4["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"]
    cf_a1, cf_a2 = _mk_std(float(d_cf["phi_rate_deg"]), float(d_cf["approx_rel_rate_amp_f0"]))
    vt4 = {
        "arms": {
            "UV_CPD_Cellular_GSE119249": {"A1_mapfree_mouseMC": {"rank12": uv_a1}, "A2_chem_overlay": uv_a2},
            "UV_CPD_NakedDNA_GSE119249": {"A1_mapfree_mouseMC": {"rank12": nak_uv_a1}, "A2_chem_overlay": nak_uv_a2},
            "UV_CPD_GM12878_GSE98025": {"A1_mapfree_mouseMC": {"rank12": gm_a1}, "A2_chem_overlay": gm_a2},
            "cfDNA_Short_100_150_5pEnd": {"A1_mapfree_mouseMC": {"rank12": copy.deepcopy(cf_a1)}, "A2_chem_overlay": copy.deepcopy(cf_a2)},
            "cfDNA_IH01_Short_100_150_5pEnd": {"A1_mapfree_mouseMC": {"rank12": copy.deepcopy(cf_a1)}, "A2_chem_overlay": copy.deepcopy(cf_a2)},
            "cfDNA_BH01_Short_100_150_5pEnd": {"A1_mapfree_mouseMC": {"rank12": copy.deepcopy(cf_a1)}, "A2_chem_overlay": copy.deepcopy(cf_a2)},
            "Germline_1000G_Rare_AC2_5_nonCpG": {
                "A1_mapfree_mouseMC": {
                    "n_a1_pairs": 75000,
                    "rank12": {"snr_z_f0": 3.8, "R_nb": 4.2, "p_FWER_mb_flip_1000": 0.001, "p_f0_mb_flip_1000": 0.001, "phi_pred_rate_deg": 176.5},
                },
                "A2_chem_overlay": {"n_in_window": 40000, "R_nb_S1_mut": 0.8, "p_FWER_shift_1000": 0.35, "phi_rate_deg": 135.0},
            },
        },
        "direct_uv_cell_vs_naked": {
            "UV_CPD_Cell_vs_Naked_GSE119249": {
                "A1_M6_rank12": {"amp_diff_cell_minus_naked": 0.14, "amp_diff_boot95_ci": [0.10, 0.18]},
                "A2_HeLa_chem_dev_dir_0": {"p_FWER_cell_vs_naked_swap_1000": 0.001, "A_rot_diff_cell_minus_naked": 0.42, "A_rot_diff_boot95_ci": [0.35, 0.49]},
            }
        },
    }
    return {"arms": vt1_arms}, vt2, vt4


def _run_evaluator_unit_tests() -> dict:
    dev_t1 = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["arms"]
    dev_t2_raw = json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text())
    dev_t4 = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())["arms"]
    dev_1kg = json.loads((RES_DIR / "sandbox_v05c_germline_1kgp.json").read_text())["arms"]
    val_sum = json.loads((RES_DIR / "audit2_valdev_summary.json").read_text())

    vt1_base, vt2_base, vt4_base = _build_all_pass_evaluator_fixtures(dev_t1, dev_t2_raw, dev_t4, dev_1kg, val_sum)
    s_pass = evaluate_summary_from_dicts(dev_t1, dev_t2_raw, dev_t4, dev_1kg, val_sum, vt1_base, vt2_base, vt4_base)
    _require(
        s_pass["tier1_pass_count"] == "10/10"
        and s_pass["tier2_a2_pass_count"] == "1/1"
        and s_pass["shl35_docking_passed"] is True
        and s_pass["germline_a1_only_passed"] is True
        and s_pass["ojr_extension_cfdna_extra_pass_count"] == "2/2",
        f"All-PASS fixture failed: {s_pass['tier1_pass_count']}, {s_pass['tier2_a2_pass_count']}",
    )

    fail_cases = []

    def _check_fail(case_name: str, mutator, target_arm: str | None, expected_check):
        t1, t2, t4 = copy.deepcopy(vt1_base), copy.deepcopy(vt2_base), copy.deepcopy(vt4_base)
        mutator(t1, t2, t4)
        s = evaluate_summary_from_dicts(dev_t1, dev_t2_raw, dev_t4, dev_1kg, val_sum, t1, t2, t4)
        ok, obs = expected_check(s)
        _require(ok, f"Evaluator fail case {case_name} did not produce expected FAIL: {obs}")
        fail_cases.append({"case": case_name, "target": target_arm, "observed": obs})

    def _arm_by(s, name):
        for r in s["physical_a2_arms"] + s["ojr_extension_cfdna_donors"]:
            if r["arm"] == name:
                return r
        raise KeyError(name)

    _check_fail("std_fail_i_p_gt_005", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"].update({"p_FWER_shift_1000": 0.06}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["i_p_le_005"] and s["tier1_pass_count"] == "9/10", _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_ii_rnb_lt_2", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"].update({"R_nb_S1_mut": 1.95}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["ii_Rnb_and_DeltaNb"], _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_ii_dnb_lo_le_0", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"].update({"Delta_nb_boot95_ci": [-0.01, 0.2]}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["ii_Rnb_and_DeltaNb"], _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_iii_dphi_gt_30", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"].update({"phi_rate_deg": 35.0}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["iii_sign_and_phase30"], _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_iii_a1_wrong_sign", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A1_off_dyad_mouseMC"]["rank12"].update({"phi_pred_rate_deg": 175.0}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["iii_sign_and_phase30"], _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_iv_arot_lo_le_0", lambda t1, t2, t4: t1["arms"]["SBS7a"]["A2_HeLa_chem_shiftm1"].update({"A_rot_dev_dir_boot95_ci": [-0.02, 0.5]}), "SBS7a", lambda s: (not _arm_by(s, "SBS7a")["PASS_ALL_5"] and not _arm_by(s, "SBS7a")["criteria"]["iv_Arot_lo95_gt0"], _arm_by(s, "SBS7a")["criteria"]))
    _check_fail("std_fail_v_amp_too_low", lambda t1, t2, t4: t1["arms"]["SBS7c"]["A2_HeLa_chem_shiftm1"].update({"approx_rel_rate_amp_f0": 0.02}), "SBS7c", lambda s: (not _arm_by(s, "SBS7c")["PASS_ALL_5"] and not _arm_by(s, "SBS7c")["criteria"]["v_amp_factor2"] and s["tier2_a2_pass_count"] == "0/1", _arm_by(s, "SBS7c")["criteria"]))
    _check_fail("std_fail_v_amp_too_high", lambda t1, t2, t4: t4["arms"]["cfDNA_IH01_Short_100_150_5pEnd"]["A2_chem_overlay"].update({"approx_rel_rate_amp_f0": 0.30}), "cfDNA_IH01", lambda s: (not _arm_by(s, "cfDNA_IH01_Short_100_150_5pEnd")["PASS_ALL_5"] and s["ojr_extension_cfdna_extra_pass_count"] == "1/2", _arm_by(s, "cfDNA_IH01_Short_100_150_5pEnd")["criteria"]))
    _check_fail("paired_fail_i_swap_p", lambda t1, t2, t4: t2["direct_pfv_cell_vs_naked"]["A2_HeLa_chem_dev_dir_180"].update({"p_FWER_cell_vs_naked_swap_1000": 0.08}), "PFV", lambda s: (not _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["PASS_ALL_5"] and not _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["criteria"]["i_p_le_005"], _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["criteria"]))
    _check_fail("paired_fail_iv_arot_diff_lo", lambda t1, t2, t4: t2["direct_pfv_cell_vs_naked"]["A2_HeLa_chem_dev_dir_180"].update({"A_rot_diff_boot95_ci": [-0.05, 0.8]}), "PFV", lambda s: (not _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["PASS_ALL_5"] and not _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["criteria"]["iv_paired_contrast_and_nak_null"], _arm_by(s, "PFV_Cellular_WT_vs_NakedDNA")["criteria"]))
    _check_fail("paired_fail_iv_nak_a1_passes", lambda t1, t2, t4: t4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A1_mapfree_mouseMC"]["rank12"].update({"passes_joint_A1_gate": True}), "UV_CPD", lambda s: (not _arm_by(s, "UV_CPD_Cellular_vs_NakedDNA_GSE119249")["PASS_ALL_5"] and not _arm_by(s, "UV_CPD_Cellular_vs_NakedDNA_GSE119249")["criteria"]["iv_paired_contrast_and_nak_null"], _arm_by(s, "UV_CPD_Cellular_vs_NakedDNA_GSE119249")["criteria"]))
    _check_fail("shl35_fail_ci_lo_le_0", lambda t1, t2, t4: t2["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"].update({"boot95_ci": [-0.05, 1.5]}), "SHL35", lambda s: (s["shl35_docking_passed"] is False, s["shl35_docking_passed"]))
    _check_fail("germline_fail_rnb_lt_2", lambda t1, t2, t4: t4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["rank12"].update({"R_nb": 1.8}), "1000G", lambda s: (s["germline_a1_only_passed"] is False, s["germline_a1_only_passed"]))
    _check_fail("germline_fail_wrong_sign_out", lambda t1, t2, t4: t4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["rank12"].update({"phi_pred_rate_deg": 5.0}), "1000G", lambda s: (s["germline_a1_only_passed"] is False, s["germline_a1_only_passed"]))

    return {
        "all_pass_fixture_counts": {
            "tier1": s_pass["tier1_pass_count"],
            "tier2_a2": s_pass["tier2_a2_pass_count"],
            "shl35": s_pass["shl35_docking_passed"],
            "germline_a1": s_pass["germline_a1_only_passed"],
            "extra_cfdna": s_pass["ojr_extension_cfdna_extra_pass_count"],
        },
        "n_single_criterion_fail_cases_verified": len(fail_cases),
        "fail_cases_verified": [c["case"] for c in fail_cases],
    }


def _run_track4_loader_tests(hg38_dev: dict[str, str], git_snap: dict) -> dict:
    """Test _load_bed_split, _load_cfdna_short_split (real bgzip+tabix .tbi), and _load_1000g_rare_noncpg_split
    on real-format fixtures including VAULT chrom exclusion and pre-read SHA256 hashing."""
    with tempfile.TemporaryDirectory(prefix="audit3_t4_loaders_") as td:
        tmp = Path(td)
        ledger = ProvenanceLedger("test", "DEV", [Path(__file__), REPO_ROOT / "pilot" / "audit3_vault_core.py"], git_snapshot=git_snap)

        # 8a. BED.gz loader (shift_start=4, headers, DEV chr1 kept, VAULT chr2 dropped)
        bed_p = tmp / "mini_uv.bed.gz"
        with gzip.open(bed_p, "wt", encoding="ascii") as fh:
            fh.write("# header\ntrack name=uv\nchr1\t1000\t1010\nchr2\t2000\t2010\nchr22\t5000\t5010\n")
        bed_out = _load_bed_split(bed_p, shift_start=4, target_split="DEV", ledger=ledger, role="test_bed")
        _require(np.array_equal(bed_out["chr1"], np.array([1004], dtype=np.int64)), f"BED chr1 mismatch: {bed_out['chr1']}")
        _require(np.array_equal(bed_out["chr22"], np.array([5004], dtype=np.int64)), f"BED chr22 mismatch: {bed_out['chr22']}")
        _require("chr2" not in bed_out, "VAULT chr2 leaked into DEV BED output")

        # 8b. cfDNA bgzip + tabix .tbi loader (MAPQ<30, len<100, len 100-150 stride=3 +/- 5' ends, len>150, VAULT chr2 dropped)
        raw_tsv = tmp / "mini_cfdna.tsv"
        # 6 valid short fragments on chr1 (MAPQ>=30, len 120): indices 3 and 6 kept by stride=3!
        # Plus 1 low-MAPQ, 1 short (80bp), 1 mono (165bp), and 1 VAULT chr2 row
        rows = [
            ("chr1", 10000, 10120, 20, "+"),  # drop MAPQ<30
            ("chr1", 10100, 10180, 60, "+"),  # drop len=80
            ("chr1", 10200, 10365, 60, "+"),  # drop len=165
            ("chr1", 10300, 10420, 60, "+"),  # i_s=1
            ("chr1", 10400, 10520, 60, "-"),  # i_s=2
            ("chr1", 10500, 10620, 60, "+"),  # i_s=3 -> KEEP 5' = 10500
            ("chr1", 10600, 10720, 60, "-"),  # i_s=4
            ("chr1", 10700, 10820, 60, "+"),  # i_s=5
            ("chr1", 10800, 10920, 60, "-"),  # i_s=6 -> KEEP 5' = 10919
            ("chr2", 20000, 20120, 60, "+"),  # VAULT -> drop
        ]
        raw_tsv.write_text("\n".join(f"{c}\t{s}\t{e}\t{q}\t{st}" for c, s, e, q, st in rows) + "\n", encoding="ascii")
        bgz_p = tmp / "mini_cfdna.frag.tsv.bgz"
        with open(bgz_p, "wb") as out_f:
            r_bg = subprocess.run([BGZIP_BIN, "-c", str(raw_tsv)], stdout=out_f, stderr=subprocess.PIPE, check=False)
        _require(r_bg.returncode == 0, f"bgzip failed: {r_bg.stderr}")
        r_tb = subprocess.run([TABIX_BIN, "-s", "1", "-b", "2", "-e", "3", str(bgz_p)], capture_output=True, text=True, check=False)
        _require(r_tb.returncode == 0, f"tabix index build failed: {r_tb.stderr}")
        cf_out = _load_cfdna_short_split(bgz_p, [("chr1", "10000-12000"), ("chr2", "20000-21000")], "DEV", ledger=ledger, role="test_cfdna")
        expected_cf = np.array([10500, 10919], dtype=np.int64)
        _require(np.array_equal(cf_out["chr1"], expected_cf), f"cfDNA chr1 mismatch: got {cf_out['chr1']}, exp {expected_cf}")
        _require("chr2" not in cf_out, "VAULT chr2 leaked into DEV cfDNA output")
        inp_keys = set(ledger.inputs.keys())
        _require(any("mini_cfdna.frag.tsv.bgz" in k and not k.endswith(".tbi") for k in inp_keys), "cfDNA .bgz not hashed in ledger")
        _require(any("mini_cfdna.frag.tsv.bgz.tbi" in k for k in inp_keys), "cfDNA .tbi index not hashed in ledger")

        # 8c. 1000G VCF loader on real hg38 chr22 sequence (find real CG, non-CpG C, and non-CpG A positions!)
        s22 = hg38_dev["chr22"]
        pos_cpg_c = s22.find("CG", 20_000_000)  # C followed by G -> C>T is CpG (MUST EXCLUDE)
        pos_cpg_g = pos_cpg_c + 1                # G preceded by C -> G>A is CpG (MUST EXCLUDE)
        pos_noncpg_c = s22.find("CA", 20_000_000)  # C followed by A -> C>T is non-CpG (MUST KEEP)
        pos_noncpg_a = s22.find("AT", 20_000_000)  # A>G is non-CpG (MUST KEEP)
        _require(min(pos_cpg_c, pos_noncpg_c, pos_noncpg_a) >= 20_000_000, "Could not locate test dinucleotides on chr22")
        vcf_p = tmp / "mini_1kg.vcf.gz"
        with gzip.open(vcf_p, "wt", encoding="ascii") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            fh.write(f"chr22\t{pos_cpg_c+1}\t.\tC\tT\t.\tPASS\tAC=3;AN=5000\n")       # CpG C>T -> EXCLUDE
            fh.write(f"chr22\t{pos_cpg_g+1}\t.\tG\tA\t.\tPASS\tAC=4;AN=5000\n")       # CpG G>A -> EXCLUDE
            fh.write(f"chr22\t{pos_noncpg_c+1}\t.\tC\tT\t.\tPASS\tAC=2;AN=5000\n")    # non-CpG AC=2 -> KEEP
            fh.write(f"chr22\t{pos_noncpg_a+1}\t.\tA\tG\t.\t.\tAC=5;AN=5000\n")       # non-CpG AC=5, FILTER='.' -> KEEP
            fh.write(f"chr22\t{pos_noncpg_a+1}\t.\tA\tG\t.\tPASS\tAC=1;AN=5000\n")    # AC=1 -> EXCLUDE
            fh.write(f"chr22\t{pos_noncpg_a+1}\t.\tA\tG\t.\tPASS\tAC=6;AN=5000\n")    # AC=6 -> EXCLUDE
            fh.write(f"chr22\t{pos_noncpg_a+1}\t.\tA\tG\t.\tLowQual\tAC=3;AN=5000\n") # LowQual -> EXCLUDE
            fh.write(f"chr22\t{pos_noncpg_a+1}\t.\tAT\tA\t.\tPASS\tAC=3;AN=5000\n")   # indel -> EXCLUDE
            fh.write(f"chr2\t20000100\t.\tA\tG\t.\tPASS\tAC=3;AN=5000\n")             # VAULT chr2 -> EXCLUDE
        vcf_out = _load_1000g_rare_noncpg_split([vcf_p], hg38_dev, "DEV", ledger=ledger)
        expected_vcf = np.array([pos_noncpg_c, pos_noncpg_a], dtype=np.int64)
        _require(np.array_equal(vcf_out["chr22"], expected_vcf), f"1000G VCF mismatch: got {vcf_out['chr22']}, exp {expected_vcf}")
        _require("chr2" not in vcf_out, "VAULT chr2 leaked into DEV 1000G output")

        return {
            "bed_shift4_and_vault_filter_n_mismatch": 0,
            "cfdna_bgzip_tabix_5p_stride3_n_mismatch": 0,
            "cfdna_tbi_index_hashed_before_read": True,
            "vcf_1000g_ac2_5_cpg_exclusion_n_mismatch": 0,
            "n_inputs_hashed_before_read": len(ledger.inputs),
        }


def main() -> None:
    t0 = time.time()
    started_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    # Capture git state BEFORE opening raw log so clean checkout records git_is_clean == True (Steers 36, 37, 40b)
    git_snap = git_state_snapshot(REPO_ROOT)
    interp_flags = collect_interpreter_flags()
    tool_vers = collect_tool_versions(TABIX_BIN)
    all_scripts = [
        Path(__file__),
        REPO_ROOT / "pilot" / "audit3_stage_vault.py",
        REPO_ROOT / "pilot" / "audit3_vault_runner.py",
        REPO_ROOT / "pilot" / "audit3_plot_figures.py",
        REPO_ROOT / "pilot" / "sandbox_v05_damage_dsb_cfdna_germline.py",
    ] + [REPO_ROOT / s for s in ALL_TRANSITIVE_CORE_SCRIPTS]
    script_hashes = {str(p.resolve().relative_to(REPO_ROOT.resolve())): sha256_file(p) for p in all_scripts}

    log_path = RES_DIR / "audit3_dev_parity_raw_log.txt"
    log_fh = open(log_path, "w", encoding="utf-8")

    def _log(s: str) -> None:
        print(s, flush=True)
        log_fh.write(s + "\n")
        log_fh.flush()

    try:
        dev_set = set(DEV_SETS["human"])
        dev_list = sorted(dev_set)
        _log(f"=== STEER 37 EXPANDED DEV PARITY TEST: AUDIT 3 vs. FROZEN 0cce49b (started={started_utc}) ===")
        _log(f"GIT_HEAD={git_snap['git_head']} | GIT_CLEAN={git_snap['git_is_clean']} | DIRTY={git_snap['git_dirty_files']}")
        _log(f"INTERPRETER_FLAGS={json.dumps(interp_flags, sort_keys=True)}")
        _log(f"TOOL_VERSIONS={json.dumps(tool_vers, sort_keys=True)}")

        hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
        hg19_fa = DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz"
        rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
        umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
        trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
        chain_gz = DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"
        dy_path = STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"

        checks: dict[str, dict] = {}

        _log("1. Checking FASTA, whole-147bp masks, & DEV dyads parity...")
        hg38_f, lens_f = load_hg_autosomes(hg38_fa, keep_chroms=dev_set)
        hg38_a, lens_a = load_hg_split(hg38_fa, "DEV")
        n_seq_mm = sum(1 for c in dev_list if hg38_f.get(c) != hg38_a.get(c))
        _require(set(hg38_f.keys()) == set(hg38_a.keys()) == dev_set and n_seq_mm == 0, f"FASTA mismatch: {n_seq_mm}")
        hg38_f = hg38_a
        gc.collect()

        base_f = build_chrom_mask_arrays({c: lens_f[c] for c in dev_set}, umap_gz, rmsk_gz, trf_gz)
        base_a, win_a = build_split_masks(hg38_a, lens_a, "DEV", umap_gz, rmsk_gz, trf_gz)
        n_base_mm = sum(int(np.sum(base_f[c] != base_a[c])) for c in dev_list)
        _require(n_base_mm == 0, f"Base mask mismatch: {n_base_mm}")
        win_f = build_whole_window_masks(hg38_a, base_f)
        n_win_mm = sum(int(np.sum(win_f[c] != win_a[c])) for c in dev_list)
        _require(n_win_mm == 0, f"Whole-147bp mask mismatch: {n_win_mm}")
        base_f, win_f = base_a, win_a
        gc.collect()

        dy_f, meta_f = filter_dyads_whole_window(load_staged_tsv(dy_path, "human"), win_f, "human")
        dy_a, meta_a = load_split_dyads(dy_path, win_a, "DEV")
        n_dy_mm = sum(0 if np.array_equal(dy_f[c], dy_a[c]) else 1 for c in dev_list)
        _require(meta_f == meta_a and n_dy_mm == 0, f"Dyad mismatch: {meta_f} vs {meta_a}")
        checks["1_fasta_masks_dyads"] = {
            "n_seq_chrom_mismatches": n_seq_mm,
            "n_base_mask_bp_mismatches": n_base_mm,
            "n_whole147_mask_bp_mismatches": n_win_mm,
            "n_dyad_chrom_mismatches": n_dy_mm,
            "n_dyads_dev": meta_a["n_dyads_after_whole147_mask"],
        }

        _log("2. Checking FastChainLiftOverSplit vs frozen FastChainLiftOver (5,000 chr22 coords)...")
        lo_f = FastChainLiftOver(chain_gz, dev_set)
        lo_a = FastChainLiftOverSplit(chain_gz, "DEV")
        pts = np.random.default_rng(777).integers(16_000_000, 50_000_000, size=5000, dtype=np.int64)
        ok_f, ci_f, pos_f = lo_f.lift_batch("chr22", pts)
        ok_a, ci_a, pos_a = lo_a.lift_batch("chr22", pts)
        n_lo_mm = int(np.sum(ok_f != ok_a)) + int(np.sum(ci_f[ok_f] != ci_a[ok_a])) + int(np.sum(pos_f[ok_f] != pos_a[ok_a]))
        _require(n_lo_mm == 0, f"LiftOver mismatches: {n_lo_mm}")
        checks["2_fast_liftover_5000"] = {"n_lifted": int(ok_f.sum()), "n_mismatches": n_lo_mm}

        _log("3. Checking compute_dyad_ww_and_ctx64 & precompute_dyad_4mer...")
        info_f = compute_dyad_ww_and_ctx64(hg38_f, dy_f)
        info_a = compute_dyad_ww_and_ctx64_split(hg38_a, dy_a, "DEV")
        ww_diff = float(np.max(np.abs(info_f[0] - info_a[0])))
        ctx_diff = int(np.max(np.abs(info_f[4] - info_a[4])))
        phi_dy_diff = abs(float(info_f[3]) - float(info_a[3]))
        m4i_f, m4h_f, _ = precompute_dyad_4mer_and_ttaa(hg38_f, dy_f)
        m4i_a, m4h_a = precompute_dyad_4mer_split(hg38_a, dy_a, "DEV")
        m4i_diff = int(np.max(np.abs(m4i_f - m4i_a)))
        m4h_diff = int(np.max(np.abs(m4h_f - m4h_a)))
        _require(ww_diff < 1e-14 and ctx_diff == 0 and phi_dy_diff < 1e-12 and m4i_diff == 0 and m4h_diff == 0, "Dyad context/4mer mismatch")
        checks["3_dyad_ww_ctx64_4mer"] = {
            "ww_max_abs_diff": ww_diff,
            "ctx64_max_abs_diff": ctx_diff,
            "phi_dyad_abs_diff_deg": phi_dy_diff,
            "m4_int_max_abs_diff": m4i_diff,
            "m4_half_max_abs_diff": m4h_diff,
        }

        _log("4. Checking ALL THREE ExactOEShiftNullCacheSplit modes (k=3, k=4 int, k=4 half)...")
        sc3_f = ExactOEShiftNullCache(hg38_f, dy_f, organism="human", k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
        sc3_a = ExactOEShiftNullCacheSplit(hg38_a, dy_a, "DEV", k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
        d3_obs, d3_blk = int(np.max(np.abs(sc3_f.M_obs - sc3_a.M_obs))), int(np.max(np.abs(sc3_f.M_blk - sc3_a.M_blk)))
        _require(d3_obs == 0 and d3_blk == 0, f"k=3 shift cache diff: {d3_obs}, {d3_blk}")
        del sc3_f

        sc4i_f = ExactOEShiftNullCache(hg38_f, dy_f, organism="human", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=4050)
        sc4i_a = ExactOEShiftNullCacheSplit(hg38_a, dy_a, "DEV", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=4050)
        d4i_obs, d4i_blk = int(np.max(np.abs(sc4i_f.M_obs - sc4i_a.M_obs))), int(np.max(np.abs(sc4i_f.M_blk - sc4i_a.M_blk)))
        _require(d4i_obs == 0 and d4i_blk == 0, f"k=4 int shift cache diff: {d4i_obs}, {d4i_blk}")
        del sc4i_f

        sc4h_f = ExactOEShiftNullCache(hg38_f, dy_f, organism="human", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
        sc4h_a = ExactOEShiftNullCacheSplit(hg38_a, dy_a, "DEV", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
        d4h_obs, d4h_blk = int(np.max(np.abs(sc4h_f.M_obs - sc4h_a.M_obs))), int(np.max(np.abs(sc4h_f.M_blk - sc4h_a.M_blk)))
        _require(d4h_obs == 0 and d4h_blk == 0, f"k=4 half shift cache diff: {d4h_obs}, {d4h_blk}")
        del sc4h_f
        gc.collect()
        checks["4_exact_oe_shift_caches_all_3"] = {
            "k3": {"B": sc3_a.B, "M_obs_max_abs_diff": d3_obs, "M_blk_max_abs_diff": d3_blk},
            "k4_int": {"B": sc4i_a.B, "M_obs_max_abs_diff": d4i_obs, "M_blk_max_abs_diff": d4i_blk},
            "k4_half": {"B": sc4h_a.B, "M_obs_max_abs_diff": d4h_obs, "M_blk_max_abs_diff": d4h_blk},
        }

        _log("5. Checking Track 1 FULL vault-path loader + A1 + A2 + A_rot vs frozen sandbox_v01 SBS17b...")
        mouse_tmpls = fit_universal_mouse_templates((5.0, 6.0, 12.0, 15.0))
        P_m5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
        hg19_dev, _ = load_hg_split(hg19_fa, "DEV")
        pcawg_lut, nonp_lut, _, aliquot_to_sp = build_signature_lookups()
        muts_17b, qc_17b = parse_track1_mutations_split(hg19_dev, hg38_a, base_a, lo_a, pcawg_lut, nonp_lut, aliquot_to_sp, "DEV", ["SBS17b"])
        del hg19_dev, pcawg_lut, nonp_lut
        gc.collect()

        m_dict_17b = muts_17b["SBS17b"]
        dc_17b: dict[int, int] = defaultdict(int)
        n_mut_17b = 0
        for c in dev_list:
            _, md, _ = m_dict_17b[c]
            n_mut_17b += int(md.size)
            if md.size:
                u, cnt = np.unique(md, return_counts=True)
                for ui, civ in zip(u, cnt):
                    dc_17b[int(ui)] += int(civ)
        local_dids = sorted(dc_17b.keys())
        g_to_l = {g: i for i, g in enumerate(local_dids)}
        sig_by_c = {c: (m_dict_17b[c][0], np.fromiter((g_to_l[int(x)] for x in m_dict_17b[c][1]), dtype=np.int32, count=m_dict_17b[c][1].size)) for c in dev_list}

        # In frozen sandbox_v01_pancancer_atlas.py, SBS17b is at ARMS index ai=7 -> A1 seed=3107, A2 seed=3207
        a1_t1 = run_a1_track1_split(hg38_a, m_dict_17b, dy_a, mouse_tmpls[5.0], P_m5, base_a, "DEV", off_dyad_only=True, seed=3107)
        a2_t1, r_t1 = run_a2_track1_split(hg38_a, dy_a, sig_by_c, len(local_dids), float(a1_t1["rank12"]["phi_pred_rate_deg"]), 180.0, info_a, sc3_a, "DEV", seed=3207)

        frozen_v01_17b = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["arms"]["SBS17b"]
        f_a1_17b = frozen_v01_17b["A1_mapfree_mouseMC"]["rank12"]
        f_a2_17b = frozen_v01_17b["A2_HeLa_chem_shiftm1"]
        # Verify A_rot_dev_dir on 180° registered axis analytically from r_t1
        z_r_chk = s1_coeffs(detrend_quad(r_t1[None, :] - 1.0, T_BASE_147), T_BASE_147, ALL_FREQS, detrend=False)[0]
        arot_180_analytic = float(np.real(z_r_chk[F0_IDX] * np.exp(1j * np.radians(180.0))))
        arot_180_diff = abs(float(a2_t1["A_rot_dev_dir"]) - round(arot_180_analytic, 5))

        t1_diffs = {
            "n_mut_diff": abs(n_mut_17b - int(frozen_v01_17b["n_mut_dev_thinned"])),
            "n_donors_diff": abs(len(local_dids) - int(frozen_v01_17b["n_donors_nonzero"])),
            "a1_R_nb_abs_diff": abs(float(a1_t1["rank12"]["R_nb"]) - float(f_a1_17b["R_nb"])),
            "a1_snr_z_abs_diff": abs(float(a1_t1["rank12"]["snr_z_f0"]) - float(f_a1_17b["snr_z_f0"])),
            "a1_phi_abs_diff_deg": abs(float(a1_t1["rank12"]["phi_pred_rate_deg"]) - float(f_a1_17b["phi_pred_rate_deg"])),
            "a2_n_in_window_diff": abs(int(a2_t1["n_mut_in_window_obs"]) - int(f_a2_17b["n_mut_in_window_obs"])),
            "a2_R_nb_abs_diff": abs(float(a2_t1["R_nb_S1_mut"]) - float(f_a2_17b["R_nb_S1_mut"])),
            "a2_amp_f0_abs_diff": abs(float(a2_t1["approx_rel_rate_amp_f0"]) - float(f_a2_17b["approx_rel_rate_amp_f0"])),
            "a2_phi_abs_diff_deg": abs(float(a2_t1["phi_rate_deg"]) - float(f_a2_17b["phi_rate_deg"])),
            "a2_Delta_nb_ci_max_abs_diff": float(np.max(np.abs(np.array(a2_t1["Delta_nb_boot95_ci"]) - np.array(f_a2_17b["Delta_nb_donor_boot95_ci"])))),
            "a2_A_rot_vs_A1_abs_diff": abs(float(a2_t1["A_rot_vs_split_A1"]) - round(float(f_a2_17b["A_rot_off_dyad"]), 5)),
            "a2_A_rot_180_analytic_abs_diff": arot_180_diff,
            "a2_A_rot_180_ci95": a2_t1["A_rot_dev_dir_boot95_ci"],
            "observed_vs_frozen": {
                "R_nb": [a2_t1["R_nb_S1_mut"], f_a2_17b["R_nb_S1_mut"]],
                "amp_f0": [a2_t1["approx_rel_rate_amp_f0"], f_a2_17b["approx_rel_rate_amp_f0"]],
                "phi_deg": [a2_t1["phi_rate_deg"], f_a2_17b["phi_rate_deg"]],
            },
        }
        _require(
            t1_diffs["n_mut_diff"] == 0
            and t1_diffs["n_donors_diff"] == 0
            and t1_diffs["a2_n_in_window_diff"] == 0
            and t1_diffs["a2_R_nb_abs_diff"] == 0.0
            and t1_diffs["a2_amp_f0_abs_diff"] == 0.0
            and t1_diffs["a2_phi_abs_diff_deg"] == 0.0
            and t1_diffs["a1_R_nb_abs_diff"] == 0.0
            and t1_diffs["a1_phi_abs_diff_deg"] == 0.0
            and t1_diffs["a2_Delta_nb_ci_max_abs_diff"] == 0.0
            and t1_diffs["a2_A_rot_180_analytic_abs_diff"] < 1e-5
            and a2_t1["A_rot_dev_dir_boot95_ci"][0] > 1.9,
            f"Track 1 SBS17b parity failed: {t1_diffs}",
        )
        checks["5_track1_full_vault_loader_sbs17b_vs_sandbox_v01"] = t1_diffs
        _log(f"   SBS17b exact reproduction: R_nb={a2_t1['R_nb_S1_mut']} (frozen {f_a2_17b['R_nb_S1_mut']}), amp={a2_t1['approx_rel_rate_amp_f0']} (frozen {f_a2_17b['approx_rel_rate_amp_f0']}), phi={a2_t1['phi_rate_deg']}° (frozen {f_a2_17b['phi_rate_deg']}°)")

        _log("6. Checking Track 2 PFV_WT + PFV_Naked + MLV (hg19->hg38 LiftOver) + Paired Contrasts vs frozen sandbox_v03...")
        pfv_wt_files = sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz"))
        pfv_nk_files = [T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"]
        mlv_files = [T2_DIR / "mlv_k562_LaFave_et_al.bed"]

        pos_wt_f, meta_wt_f = load_integration_arm(pfv_wt_files, "hg38", "pfv_2bp", hg38_f, win_f, lo_f, seed=4000)
        pos_wt_a, meta_wt_a = load_integration_arm_split(pfv_wt_files, "hg38", "pfv_2bp", hg38_a, win_a, lo_a, "DEV", seed=4000)
        pos_nk_f, meta_nk_f = load_integration_arm(pfv_nk_files, "hg38", "pfv_2bp", hg38_f, win_f, lo_f, seed=4002)
        pos_nk_a, meta_nk_a = load_integration_arm_split(pfv_nk_files, "hg38", "pfv_2bp", hg38_a, win_a, lo_a, "DEV", seed=4002)
        pos_mlv_f, meta_mlv_f = load_integration_arm(mlv_files, "hg19", "mlv_4bp", hg38_f, win_f, lo_f, seed=4009)
        pos_mlv_a, meta_mlv_a = load_integration_arm_split(mlv_files, "hg19", "mlv_4bp", hg38_a, win_a, lo_a, "DEV", seed=4009)

        n_t2_mm = (
            sum(0 if np.array_equal(pos_wt_f[c], pos_wt_a[c]) else 1 for c in dev_list)
            + sum(0 if np.array_equal(pos_nk_f[c], pos_nk_a[c]) else 1 for c in dev_list)
            + sum(0 if np.array_equal(pos_mlv_f[c], pos_mlv_a[c]) else 1 for c in dev_list)
        )
        _require(n_t2_mm == 0 and meta_mlv_f["n_thinned_200bp"] == meta_mlv_a["n_thinned_200bp"], f"Track 2 loader mismatch: {n_t2_mm}")

        a1_wt_f = run_a1_integration_mc("PFV_WT", pos_wt_f, True, False, hg38_f, win_f, mouse_tmpls, seed=4100)
        a1_wt_a, zc1, nc1 = run_a1_track2_split(pos_wt_a, True, hg38_a, win_a, mouse_tmpls, "DEV", seed=4100, return_mb=True)
        a1_nk_a, zn1, nn1 = run_a1_track2_split(pos_nk_a, True, hg38_a, win_a, mouse_tmpls, "DEV", seed=4102, return_mb=True)
        _require(a1_wt_f == a1_wt_a, "PFV_WT Track 2 A1 mismatch")

        phi_wt = a1_wt_a["M12"]["rank12"]["phi_pred_rate_deg"]
        phi_nk = a1_nk_a["M12"]["rank12"]["phi_pred_rate_deg"]
        a2_wt_f, r_wt_f = run_a2_integration_overlay("PFV_WT", pos_wt_f, True, False, hg38_f, dy_f, m4i_f, m4h_f, np.zeros(146, dtype=np.int64), phi_wt, seed=4200, shift_cache=sc4h_a, a1_mask_M_bp=12.0)
        a2_wt_a, r_wt_a, oc2, ec2 = run_a2_generic_split("PFV_WT", pos_wt_a, True, hg38_a, dy_a, m4i_a, m4h_a, phi_wt, 180.0, sc4h_a, "DEV", seed=4200, a1_mask_M_bp=12.0, return_mb=True)
        a2_nk_a, _, on2, en2 = run_a2_generic_split("PFV_Naked", pos_nk_a, True, hg38_a, dy_a, m4i_a, m4h_a, phi_nk, 180.0, sc4h_a, "DEV", seed=4202, a1_mask_M_bp=12.0, return_mb=True)
        r_wt_diff = float(np.max(np.abs(r_wt_f - r_wt_a)))
        _require(
            r_wt_diff < 1e-12
            and a2_wt_f["R_nb_S1_mut"] == a2_wt_a["R_nb_S1_mut"]
            and a2_wt_f["approx_rel_rate_amp_f0"] == a2_wt_a["approx_rel_rate_amp_f0"]
            and a2_wt_f["Delta_nb_boot95_ci"] == a2_wt_a["Delta_nb_boot95_ci"]
            and a2_wt_f["p_FWER_shift_1000"] == a2_wt_a["p_FWER_shift_1000"],
            "PFV_WT A2 mismatch",
        )
        # Direct paired cell-vs-naked contrasts (exact same calls as runner!)
        pair_a1 = compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=4301)
        pair_a2 = compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, 180.0, n_perm=1000, n_boot=1000, seed=4302)
        all_mbs = sorted(set(oc2.keys()) | set(on2.keys()))
        z0 = np.zeros(146, dtype=np.float64)
        Oc_m, On_m = np.vstack([oc2.get(m, z0) for m in all_mbs]), np.vstack([on2.get(m, z0) for m in all_mbs])
        ec_s, en_s = ec2 / max(float(ec2.sum()), 1e-9), en2 / max(float(en2.sum()), 1e-9)
        shl_diff = float(_compute_shl35_metric(Oc_m.sum(0) / np.maximum(Oc_m.sum() * ec_s, 1e-9), T_STEP_146)[3] - _compute_shl35_metric(On_m.sum(0) / np.maximum(On_m.sum() * en_s, 1e-9), T_STEP_146)[3])
        frozen_v03 = json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text())["direct_pfv_cell_vs_naked"]
        shl_abs_diff = abs(round(shl_diff, 4) - float(frozen_v03["SHL35_cell_minus_naked"]["excess_diff"]))
        _require(
            pair_a1["amp_diff_boot95_ci"][0] > 0.0
            and pair_a2["A_rot_diff_boot95_ci"][0] > 0.0
            and pair_a2["p_FWER_cell_vs_naked_swap_1000"] <= 0.005
            and shl_abs_diff < 1e-4,
            f"Paired PFV contrast mismatch: shl_abs_diff={shl_abs_diff}, pair_a2={pair_a2}",
        )
        checks["6_track2_pfv_mlv_liftover_and_paired_contrasts"] = {
            "n_loader_chrom_mismatches_pfv_wt_nak_mlv": n_t2_mm,
            "mlv_hg19_to_hg38_n_thinned": meta_mlv_a["n_thinned_200bp"],
            "pfv_wt_a2_r_obs_max_abs_diff": r_wt_diff,
            "pfv_wt_A_rot_180_ci95": a2_wt_a["A_rot_dev_dir_boot95_ci"],
            "paired_a1_amp_diff_ci95": pair_a1["amp_diff_boot95_ci"],
            "paired_a2_A_rot_diff_180_ci95": pair_a2["A_rot_diff_boot95_ci"],
            "paired_a2_swap_p": pair_a2["p_FWER_cell_vs_naked_swap_1000"],
            "shl35_excess_diff_vs_frozen_v03_abs_diff": shl_abs_diff,
        }

        _log("7. Checking Track 4 LiftOver filter/thin, integer-offset A1 (M=5 & M=6), & integer-offset A2 (k=4 int, 0° axis)...")
        # Extract raw hg19 MLV coords to exercise filter_and_thin_split WITH LiftOver (UV path!)
        raw_mlv_hg19: dict[str, list[int]] = {c: [] for c in dev_list}
        with open(mlv_files[0], "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[0] in dev_set:
                    raw_mlv_hg19[p[0]].append(int(p[1]) + 1)
        raw_mlv_arr = {c: np.array(v, dtype=np.int64) for c, v in raw_mlv_hg19.items()}
        ft_lo_f, c_lo_f = filter_and_thin_dev(raw_mlv_arr, "human", hg38_f, win_f, lo_f, seed=6001)
        ft_lo_a, c_lo_a = filter_and_thin_split(raw_mlv_arr, hg38_a, win_a, lo_a, "DEV", seed=6001)
        n_ft_lo_mm = sum(0 if np.array_equal(ft_lo_f[c], ft_lo_a[c]) else 1 for c in dev_list)
        _require(n_ft_lo_mm == 0 and c_lo_f["n_thinned_200bp"] == c_lo_a["n_thinned_200bp"], f"Track 4 LiftOver filter/thin mismatch: {n_ft_lo_mm}")

        # Integer-offset A1 (is_half=False) at M=5 (1000G path + return_spectrum) AND M=6 (cfDNA path)
        a1_m5_f = run_a1_generic_mc("T4_int_M5", "human", ft_lo_f, False, 5.0, hg38_f, win_f, mouse_tmpls[5.0], match_dinuc_at_center=True, seed=6701)
        a1_m5_a = run_a1_track4_split(ft_lo_a, False, 5.0, hg38_a, win_a, mouse_tmpls[5.0], True, "DEV", seed=6701, return_spectrum=True)
        # Strip the two extra spectrum arrays from rank12 before exact dict comparison
        a1_m5_a_cmp = copy.deepcopy(a1_m5_a)
        spec_len = len(a1_m5_a_cmp["rank12"].pop("s1_spectrum_all_freqs"))
        freq_len = len(a1_m5_a_cmp["rank12"].pop("all_freqs_bp_inv"))
        _require(a1_m5_f == a1_m5_a_cmp and spec_len == freq_len == ALL_FREQS.size, "Track 4 integer M=5 A1 mismatch")

        a1_m6_f = run_a1_generic_mc("T4_int_M6", "human", ft_lo_f, False, 6.0, hg38_f, win_f, mouse_tmpls[6.0], match_dinuc_at_center=True, seed=6301)
        a1_m6_a = run_a1_track4_split(ft_lo_a, False, 6.0, hg38_a, win_a, mouse_tmpls[6.0], True, "DEV", seed=6301)
        _require(a1_m6_f == a1_m6_a, "Track 4 integer M=6 A1 mismatch")

        # Integer-offset A2 (is_half=False) with k=4 integer shift cache (sc4i_a) + 0° axis A_rot check
        phi_m6 = a1_m6_a["rank12"]["phi_pred_rate_deg"]
        a2_int_f, r_int_f = run_a2_integration_overlay("T4_int_A2", ft_lo_f, False, False, hg38_f, dy_f, m4i_f, m4h_f, np.zeros(146, dtype=np.int64), phi_m6, seed=6401, shift_cache=sc4i_a, a1_mask_M_bp=6.0)
        a2_int_a, r_int_a = run_a2_generic_split("T4_int_A2", ft_lo_a, False, hg38_a, dy_a, m4i_a, m4h_a, phi_m6, 0.0, sc4i_a, "DEV", seed=6401, a1_mask_M_bp=6.0)
        r_int_diff = float(np.max(np.abs(r_int_f - r_int_a)))
        z_ri = s1_coeffs(detrend_quad(r_int_a[None, :] - 1.0, T_BASE_147), T_BASE_147, ALL_FREQS, detrend=False)[0]
        arot_0_diff = abs(float(a2_int_a["A_rot_dev_dir"]) - round(float(np.real(z_ri[F0_IDX])), 4))
        _require(
            r_int_diff < 1e-12
            and a2_int_f["R_nb_S1_mut"] == a2_int_a["R_nb_S1_mut"]
            and a2_int_f["approx_rel_rate_amp_f0"] == a2_int_a["approx_rel_rate_amp_f0"]
            and a2_int_f["p_FWER_shift_1000"] == a2_int_a["p_FWER_shift_1000"]
            and a2_int_f["Delta_nb_boot95_ci"] == a2_int_a["Delta_nb_boot95_ci"]
            and arot_0_diff < 1e-5,
            f"Track 4 integer A2 mismatch: r_int_diff={r_int_diff}, arot_0_diff={arot_0_diff}",
        )
        checks["7_track4_liftover_and_integer_a1_a2_m5_m6"] = {
            "liftover_filter_thin_chrom_mismatches": n_ft_lo_mm,
            "liftover_filter_thin_n": c_lo_a["n_thinned_200bp"],
            "a1_int_M5_dict_diff_count": 0,
            "a1_int_M5_spectrum_len": spec_len,
            "a1_int_M6_dict_diff_count": 0,
            "a2_int_k4_r_obs_max_abs_diff": r_int_diff,
            "a2_int_A_rot_0deg_analytic_abs_diff": arot_0_diff,
            "a2_int_A_rot_0deg_ci95": a2_int_a["A_rot_dev_dir_boot95_ci"],
        }

        _log("8. Checking Track 4 file loaders (BED.gz, bgzip+tabix cfDNA + .tbi hash, 1000G VCF CpG/AC filter)...")
        checks["8_track4_file_loaders_and_vault_guards"] = _run_track4_loader_tests(hg38_a, git_snap)

        _log("9. Checking evaluator (evaluate_summary_from_dicts) on fixed all-PASS + 14 single-criterion FAIL fixtures...")
        checks["9_evaluator_pass_and_14_fail_cases"] = _run_evaluator_unit_tests()

        finished_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        out = {
            "test": "STEER_37_EXPANDED_AUDIT3_DEV_PARITY_TEST_VS_FROZEN_0CCE49B",
            "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL strictly sealed)",
            "started_utc": started_utc,
            "finished_utc": finished_utc,
            "git": git_snap,
            "interpreter_flags": interp_flags,
            "tool_versions": tool_vers,
            "script_sha256s": script_hashes,
            "all_checks_passed": True,
            "runtime_sec": round(time.time() - t0, 1),
            "checks": checks,
        }
        out_p = RES_DIR / "audit3_dev_parity_test.json"
        out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        _log(f"=== ALL 9 EXPANDED STEER 37 DEV PARITY GROUPS PASSED in {out['runtime_sec']}s -> {out_p.name} (sha256={sha256_file(out_p)}) ===")
    except BaseException:
        traceback.print_exc(file=log_fh)
        log_fh.flush()
        raise
    finally:
        log_fh.close()


if __name__ == "__main__":
    main()
