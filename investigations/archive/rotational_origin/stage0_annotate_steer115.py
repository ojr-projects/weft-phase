"""Apply Steer 115(i) programmatic annotations to `results/origin_stage0_opportunity_audit.json`.

Fixes the stale `'126/341'` string directly from `compartment_counts` (`0/86`), and marks
the per-set `0.0` residual variance and `R_nb = 0.94` scan explicitly as superseded inside
the JSON (cross-referencing `origin_stage0_4d_pooled_diag.json` and
`origin_stage2_prep_pillar1_blind_power.json`). Zero recomputation of raw alignments.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og

S0_JSON = REPO_ROOT / "results" / "origin_stage0_opportunity_audit.json"
DIAG_JSON = REPO_ROOT / "results" / "origin_stage0_4d_pooled_diag.json"


def main() -> None:
    d = json.loads(S0_JSON.read_text(encoding="utf-8"))
    diag = json.loads(DIAG_JSON.read_text(encoding="utf-8"))
    p1 = d["pillar1_saccharomyces_dev"]
    comp = p1["compartment_counts"]
    p1["frozen_primary_arm"]["focal_intergenic_arm_status"] = (
        f"REJECTED ({comp['whole_window_intergenic_nonprom']} whole-window intergenic; "
        f"{comp['focal_intergenic_nonprom']} focal-only non-promoter windows post-insertion filter)"
    )
    pm = diag["pooled_M_ij_vs_8_nuisances"]
    p1["m_ij_separability_and_common_support_steer101_102"]["_superseded_note_steer115i"] = (
        "SUPERSEDED (df collapse: 8 nuisance cols fitted per set on ~10 rows). "
        f"See results/origin_stage0_4d_pooled_diag.json: pooled_resid_var_frac={pm['pooled_resid_var_frac']}, "
        f"within_set_fixed_effect_resid_var_frac={pm['within_set_fixed_effect_resid_var_frac']}."
    )
    p1["codon_3bp_separability_sim_steer100iv"]["_superseded_note_steer115i"] = (
        "SUPERSEDED (omits nuisance columns; full 63-period scan with full nuisance columns is in "
        "results/origin_stage2_prep_pillar1_blind_power.json -> full_63_period_scan_with_nuisance_steer112ii)."
    )
    og.write_json_atomic(S0_JSON, d)
    print("ANNOTATED", S0_JSON, "->", p1["frozen_primary_arm"]["focal_intergenic_arm_status"])


if __name__ == "__main__":
    main()
