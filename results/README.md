# `results/` — Track-Organized Results Directory

> **Standing Convention:** All new investigation tracks (including `pos_lab` / `Exp T-TSS` and future Tier-1 AWS tracks) MUST write outputs to their own subdirectory `results/<track>/` rather than top-level `results/`.

## Subdirectory Layout

| Directory | Purpose |
| --- | --- |
| `exp_a_maize_mu/` | Closed Experiment A (Maize *Mu* DEV) pre-Order-4 calibration, power waterfall, outer-band checks, W22 chromatin ref audit, and Stipulation-S1 figures |
| `pombe_hermes/` | *S. pombe* Hermes choice benchmark JSON and Stipulation-S1 figure |
| `logs/` | Archived run logs (e.g., `tol_exp_a_order4_real_dev_run_20261230.log`) |
| `archive/cp0_legacy/` | Legacy CP0 dyads spatial-ACF summary (`cp0_g03_dyads_acf.json`) |
| `archive/tol_stage0_stage1/` | Historical Tree-of-Life Stage-0/Stage-1 inventories and C1/C2 calibration artifacts not path-pinned by active B13 scripts |
| `archive/legacy_v1_corduroy/` | Archived v1/Corduroy Audit 2/3 & Track 5/6 results |
| `archive/rotational_origin/` | Archived Rotational Origin feasibility/calibration artifacts |

## Top-Level Path-Pinned Artifacts (DO NOT MOVE)

The remaining top-level items are strictly path-pinned by frozen locks, receipts, unit tests, or frozen B13 AWS-plan scripts:

- **Maize `Exp A` Order-4 & Blind Outer-Band Lock / Receipt / Runner / Tests (`splits/EXP_A_ORDER4_EXECUTION_LOCK.json`, `exp_a_order4_runner.py`, `exp_a_blind_outer_band_check.py`, `test_exp_a_blind_outer_band_check.py`):**
  - `tol_exp_a_blind_opportunity.json` (SHA256-locked input in lock & receipt)
  - `tol_exp_a_blind_outer_band_receipt.json` (single-shot blind outer-band receipt, pinned by `CANONICAL_REAL_RECEIPT_JSON` in `exp_a_blind_outer_band_check.py` to refuse repeat real-DEV runs)
  - `tol_exp_a_blind_outer_band_real_dev.json` (`CANONICAL_REAL_OUT_JSON`, SHA256-recorded in `tol_exp_a_blind_outer_band_receipt.json`)
  - `tol_exp_a_outer_band_margins.json` (verified live by `tests/test_exp_a_blind_outer_band_check.py`)
  - `tol_exp_a_order4_run_receipt.json` (single-shot receipt, named in lock crash rule)
  - `tol_exp_a_order4_real_dev.json` (`CANONICAL_OUT_JSON`, SHA256-recorded in receipt)
  - `tol_exp_a_order4_stipulation_s1_spec.json` (`CANONICAL_FIG_STUB_PATH`)
  - `order4_evidence/` & `tol_exp_a_order4_checkpoints/` (untracked local evidence/checkpoint dirs referenced by absolute path in receipt & lock crash rule)
- **Frozen B13 AWS-Plan Ledger & Script Inputs (`docs/TOL_AWS_75_25_AUDIT_LOG.md`, `investigations/tree_of_life/aws_plan_*.py`):**
  - `aws_plan_paramecium_sizing.json`, `aws_plan_rice_miriq_sizing.json`, `aws_plan_tier1_others_sizing.json` (SHA256-hashed in `docs/TOL_AWS_75_25_AUDIT_LOG.md` and linked in `docs/aws_plan/`)
  - `tol_stage0_rice_miriq.json` (live input read by `aws_plan_rice_miriq_sizing.py`)
  - `tol_exp_a_w22_maps.json` (live input read by `aws_plan_tier1_others_sizing.py`)
