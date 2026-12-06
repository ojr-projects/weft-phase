#!/usr/bin/env python3
"""Minimal zero-download Python API example for WEFT-Phase.

Run directly after `pip install -e .` (or `pip install git+https://github.com/ojr-projects/weft-phase.git`):
    python examples/python_api_example.py
"""
from __future__ import annotations

from weft_phase.analysis import run_demo


def main() -> None:
    res = run_demo(seed=2026)

    sym = res["check_dyads"]
    print(f"Dyad symmetry check: shift={sym['recommended_shift_bp']:+d} bp, "
          f"WW-SS phi={sym['recommended_ww_ss_phi_deg']:+.2f} deg, "
          f"palindrome r={sym['recommended_palindrome_corr']:.4f}")

    for key, label in [
        ("OUT_0deg", "Planted OUT (0 deg)"),
        ("IN_180deg", "Planted IN (180 deg)"),
        ("Null_Control", "Random Null"),
    ]:
        mc = res[key]["A1"]["rank12"]
        a2 = res[key]["A2"]
        print(
            f"  {label:20s} | "
            f"Map-Free A1: phi={mc['phi_pred_deg']:+6.1f} deg, R_nb={mc['R_nb']:5.1f}, "
            f"p {mc['p_FWER_str']}, gate={'PASS' if mc['passes_joint_A1_gate'] else 'FAIL'} | "
            f"Physical A2: phi={a2['phi_rate_deg']:+6.1f} deg, R_nb={a2['R_nb']:5.1f}, "
            f"p {a2['p_FWER_str']}, gate={'PASS' if a2['passes_A2_gate'] else 'FAIL'}"
        )


if __name__ == "__main__":
    main()
