# `pilot/` — Legacy Stage-1 & v1/v2 Pilot Scripts

Historical Dec 1–13, 2026 Python/NumPy/SciPy prototype scripts organized by phase:

| Directory | Contents | Count |
| --- | --- | ---: |
| `cp0_cp1/` | CP0/CP1 staging, synthetic/real-genome null calibration, `dsp_core.py`, and initial plotting helpers (`cp0_*.py`, `cp1_*.py`, `plot_*.py`) | 19 |
| `sandbox_v0/` | Early SANDBOX v0.1–v0.7 analyses (`sandbox_phase_mc.py`, pan-cancer, retroviral, pioneer TF, DSB/cfDNA/germline, k-mer robustness) | 12 |
| `audit_v1/` | Frozen v1 Audit 2 (`VAL_DEV`) and Audit 3 (`VAULT_FINAL`) staging, runners, parity/safeguard tests, and plotting (`audit2_*.py`, `audit3_*.py`) | 9 |
| `v2_tracks/` | Cross-phylum UV (`track5_*`), healthy cfDNA (`track6_*`), and v2 `k`-twins runners/summaries (`run_v2_*.py`, `summarize_v2_all_splits.py`) | 9 |

> **Note:** Active Tree-of-Life and `pos_lab` code lives under `investigations/tree_of_life/` and `weft_phase/` rather than `pilot/`. `tests/test_weft_phase_cli.py` retains numerical parity checks against `pilot/cp0_cp1/dsp_core.py`, `pilot/sandbox_v0/sandbox_phase_mc.py`, and `pilot/sandbox_v0/sandbox_v03_retroviral_causal.py`.
