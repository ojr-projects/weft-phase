#!/usr/bin/env python3
"""Benchmark Rust Corduroy vs. Python weft_phase v1.1.0 across three synthetic scales."""
from __future__ import annotations

import json
import statistics
import time
from pathlib import Path
import numpy as np

import corduroy
from corduroy.cli import _make_synthetic_dataset
from weft_phase.analysis import run_mapfree_scan as py_run_mapfree_scan
from weft_phase.dsp import ALL_FREQS, T_STEP_146, build_masked_gls_matrix, proj_gls_batch

REPO_ROOT = Path(__file__).resolve().parent.parent
VAULT_FINAL_JSON = (
    REPO_ROOT / "investigations" / "structural_decomposition" / "results" / "corduroy_endpoints_vault_final.json"
)
OUT_PATH = REPO_ROOT / "results" / "corduroy_fig1_rust_bench.json"


def main() -> None:
    """Run deterministic 3-size runtime and numerical-parity benchmark (zero held-out data read)."""
    configs = [
        {"label": "small_2k", "length": 800_000, "step": 400},
        {"label": "medium_8k", "length": 2_400_000, "step": 300},
        {"label": "large_24k", "length": 6_000_000, "step": 250},
    ]
    rng = np.random.default_rng(42)
    enc_parity = rng.integers(0, 5, size=(128, 147), dtype=np.uint8)
    p_mat = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0)
    w_list = [np.ones(16, dtype=np.complex128)]
    z_py_parity = proj_gls_batch(enc_parity, p_mat, w_list)
    z_rs_parity = corduroy.proj_gls_batch_rs(enc_parity, p_mat, w_list)
    proj_gls_max_diff = float(np.max(np.abs(np.asarray(z_py_parity) - np.asarray(z_rs_parity))))
    assert proj_gls_max_diff < 1e-13, f"Exact proj_gls parity check failed: {proj_gls_max_diff}"

    rows = []
    for cfg in configs:
        seqs, win_ok, events = _make_synthetic_dataset(length=cfg["length"], step=cfg["step"], seed=42)
        t_py_list = []
        t_rs_list = []
        r_py = None
        r_rs = None
        for rep in range(3):
            t0 = time.perf_counter()
            r_py = py_run_mapfree_scan(
                seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=500, n_boot=500, seed=42 + rep
            )
            t_py_list.append(time.perf_counter() - t0)

            t0 = time.perf_counter()
            r_rs = corduroy.run_mapfree_scan(
                seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=500, n_boot=500, seed=42 + rep
            )
            t_rs_list.append(time.perf_counter() - t0)

        assert r_py is not None and r_rs is not None
        py12 = r_py["A1"]["rank12"]
        rs12 = r_rs["A1"]["rank12"]
        assert bool(py12["passes_joint_A1_gate"]) and bool(rs12["passes_joint_A1_gate"]), (
            f"Joint A1 gate failed: py={py12['passes_joint_A1_gate']}, rs={rs12['passes_joint_A1_gate']}"
        )
        phi_diff_deg = abs(((float(py12["phi_pred_deg"]) - float(rs12["phi_pred_deg"]) + 180.0) % 360.0) - 180.0)
        assert phi_diff_deg < 3.0, f"Phase agreement check failed: phi_diff_deg={phi_diff_deg:.3f}"

        t_py_med = statistics.median(t_py_list)
        t_rs_med = statistics.median(t_rs_list)
        rows.append(
            {
                "label": cfg["label"],
                "seq_bp": cfg["length"],
                "n_events_input": int(events["chr1"].size),
                "n_a1_pairs": int(r_rs["A1"]["n_a1_pairs"]),
                "k_eff_mean": float(r_rs["A1"]["K_eff_mean"]),
                "n_perm": 500,
                "n_boot": 500,
                "python_times_sec": [round(x, 4) for x in t_py_list],
                "rust_times_sec": [round(x, 4) for x in t_rs_list],
                "python_median_sec": round(t_py_med, 4),
                "rust_median_sec": round(t_rs_med, 4),
                "speedup_factor": round(t_py_med / max(t_rs_med, 1e-9), 2),
                "py_phi_deg": round(float(py12["phi_pred_deg"]), 3),
                "rs_phi_deg": round(float(rs12["phi_pred_deg"]), 3),
                "phi_diff_deg": round(phi_diff_deg, 3),
                "py_z": round(float(py12["snr_z_f0"]), 4),
                "rs_z": round(float(rs12["snr_z_f0"]), 4),
                "py_R_nb": round(float(py12["R_nb"]), 4),
                "rs_R_nb": round(float(rs12["R_nb"]), 4),
            }
        )
        print(
            f"  {cfg['label']:10s} | pairs={rows[-1]['n_a1_pairs']:6d} | "
            f"py={t_py_med:.3f}s rs={t_rs_med:.3f}s | speedup={rows[-1]['speedup_factor']:.2f}x | "
            f"phi_diff={phi_diff_deg:.3f}deg",
            flush=True,
        )

    vf_meta = json.loads(VAULT_FINAL_JSON.read_text(encoding="utf-8"))["meta"]
    payload = {
        "benchmark": "Corduroy Rust Core vs Python weft_phase v1.1.0 (run_mapfree_scan, 1:8 K-twins, n_perm=500, n_boot=500)",
        "proj_gls_exact_parity_max_diff": proj_gls_max_diff,
        "scales": rows,
        "full_5pillar_heldout_test_run": {
            "elapsed_sec": round(float(vf_meta["elapsed_sec"]), 2),
            "peak_vmhwm_gb": round(float(vf_meta["peak_vmhwm_gb"]), 2),
            "n_chroms": len(vf_meta["chroms"]),
        },
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[COMPLETE] Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
