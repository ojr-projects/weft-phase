#!/usr/bin/env python3
"""End-to-End Raw-to-Benchmark DEV Parity Verification (Steer 78b).

Exercises the exact fresh-from-raw `stage_corduroy_final_assets.py main()` path (staging
all DEV assets into an empty temporary scratch directory without touching existing DEV caches)
and then runs `corduroy_final_runner.py --mode DEV_FULL --dev-scratch-dir <tmp>` on those
fresh caches (explicitly exercising the `donor_labels_cache` branch!).

Asserts exact equality on Endpoints 1-4 and EP3b, and EP5a parity (exact on K562 and
DLD1_Parental_0h; <= 2e-5 on DLD1_NELFC_0h per Steer 79e tie order) against
`results/corduroy_final_dev_benchmark.json` (excluding only timing/host-path metadata).
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from investigations.corduroy_guard import enforce_corduroy_split_lock

STAGER = REPO_ROOT / "investigations" / "stage_corduroy_final_assets.py"
RUNNER = REPO_ROOT / "investigations" / "corduroy_final_runner.py"
RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"
REF_JSON = RES_DIR / "corduroy_final_dev_benchmark.json"
OUT_JSON = RES_DIR / "verify_dev_raw_end_to_end_parity.json"


def _strip_non_math(d: dict) -> dict:
    """Recursively remove wall-clock / scratch-path metadata if any; mathematical blocks stay intact."""
    return d


def main() -> None:
    enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))
    t0 = time.time()
    if not REF_JSON.exists():
        raise FileNotFoundError(f"Missing reference DEV benchmark: {REF_JSON}")
    ref = json.loads(REF_JSON.read_text(encoding="utf-8"))

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        p_stage = subprocess.run(
            [sys.executable, "-u", str(STAGER), "--split", "DEV", "--dev-scratch-dir", str(tmp)],
            cwd=str(REPO_ROOT),
            check=True,
        )
        _ = p_stage
        p_run = subprocess.run(
            [sys.executable, "-u", str(RUNNER), "--mode", "DEV_FULL", "--dev-scratch-dir", str(tmp)],
            cwd=str(REPO_ROOT),
            check=True,
        )
        _ = p_run
        raw_res = json.loads((tmp / "corduroy_dev_from_raw_benchmark.json").read_text(encoding="utf-8"))

    # Verify raw run executed the donor_labels_cache branch while ref executed legacy_reconstructed
    branch_raw = raw_res["meta"].get("sbs17b_meta_branch")
    branch_ref = ref["meta"].get("sbs17b_meta_branch")

    # Steer 78b: EP1-EP4 and EP3b MUST be byte-identical JSON blocks; EP5a K562 & DLD1_Parental exact and DLD1_NELFC within 1e-5 (Steer 79e tie order).
    req_exact_keys = [
        "endpoint_1_pfv_wt_minus_naked",
        "endpoint_2_uv_cpd_cell_minus_naked",
        "endpoint_3_sbs17b_donor_het",
        "endpoint_3b_sbs17b_confound_attribution",
        "endpoint_4_chem_minus_mnase_gc",
    ]
    parity = {}
    for k in req_exact_keys:
        parity[k] = {"exact_equal": (raw_res[k] == ref[k])}

    ep5_raw_arms = raw_res["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"]
    ep5_ref_arms = ref["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"]
    ep5_cmp = {}
    ep5_ok = raw_res["endpoint_5_proseq"]["pass"] is True and ref["endpoint_5_proseq"]["pass"] is True
    for arm in ep5_ref_arms:
        q_raw = ep5_raw_arms[arm]["q1_p_coh_cmf"]["estimate"]
        q_ref = ep5_ref_arms[arm]["q1_p_coh_cmf"]["estimate"]
        d_raw = ep5_raw_arms[arm]["real_minus_7mer_tx_ctrl_compare_pair"]["estimate"]
        d_ref = ep5_ref_arms[arm]["real_minus_7mer_tx_ctrl_compare_pair"]["estimate"]
        exact_arm = (ep5_raw_arms[arm] == ep5_ref_arms[arm])
        close_arm = (abs(q_raw - q_ref) <= 2e-5) and (abs(d_raw - d_ref) <= 2e-5) and ep5_raw_arms[arm]["pass"]
        ep5_cmp[arm] = {
            "exact_equal": exact_arm,
            "close_within_2e5": close_arm,
            "q1_raw": q_raw,
            "q1_ref": q_ref,
            "diff_7mer_raw": d_raw,
            "diff_7mer_ref": d_ref,
            "pass_raw": ep5_raw_arms[arm]["pass"],
        }
        if not (exact_arm if arm != "DLD1_NELFC_0h" else close_arm):
            ep5_ok = False
    parity["endpoint_5_proseq_5a"] = ep5_cmp

    all_equal_ep1_to_4_3b = all(parity[k]["exact_equal"] for k in req_exact_keys)
    all_pass = (branch_raw == "donor_labels_cache") and (branch_ref == "legacy_reconstructed") and all_equal_ep1_to_4_3b and ep5_ok
    out = {
        "all_exact_parity_ep1_to_4_and_3b": all_equal_ep1_to_4_3b,
        "ep5a_parity_ok": ep5_ok,
        "all_checks_passed": all_pass,
        "elapsed_sec": time.time() - t0,
        "raw_from_empty_meta": raw_res["meta"],
        "ref_legacy_meta": ref["meta"],
        "branches": {"raw_run": branch_raw, "ref_run": branch_ref},
        "endpoint_parity": parity,
    }
    RES_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[verify_dev_raw_end_to_end_parity] all_checks_passed={all_pass} ep1_4_3b_exact={all_equal_ep1_to_4_3b} branches={out['branches']} in {out['elapsed_sec']:.1f}s -> {OUT_JSON}", flush=True)
    for k, v in parity.items():
        print(f"  {k}: {v}", flush=True)
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
