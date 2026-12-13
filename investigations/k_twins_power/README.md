# `1:K` K-Twins & Tool-Wide Power Investigation (`investigations/k_twins_power/`)

Self-contained exploratory sandbox benchmarking a **`1:K` matched local 3-mer control ("K-twins")** estimator (`K in {1, 2, 4, 8, all}` sampled without replacement from `±[200, 500]` bp) against the current `1:1` map-free `A1` baseline, plus tool-wide variance-reduction and statistical power improvements.

> **Governance & Isolation:** Strictly isolated from main package files (`weft_phase/`, `pilot/`, `splits/`, `results/`, `manuscript/` remain untouched). `VAULT_FINAL` chromosomes (`chr2, chr8, chr10, chr16, chr20` human; `chr2, chr8, chr10, chr16` mouse) are guarded at the first line of every parser/evaluation loop and were never accessed. Out-of-sample replication ran strictly on `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`).

## Key Findings (TL;DR)
- **Adopt `1:8` K-twins (with `d_min=200, d_max=1500` expanded band fallback when needed, equal event weights, `DL-IVW` donor weighting for Track 1, uncapped event evaluation via `proj_gls_batch` `15.2x` speedup, and `D_min=150 bp` thinning floor).** See full evidence in [REPORT.md](REPORT.md).

## Directory Contents
- [REPORT.md](REPORT.md) — Full empirical, theoretical, calibration, replication, and adoption report.
- [core.py](core.py) — Fast vectorized GLS projector (`proj_gls_batch`, `15.2x` speedup at `< 1.5e-14` parity), nested K-twins evaluator (`eval_ktwins_nested`), and Rademacher / bootstrap spectral summaries.
- [data_loaders.py](data_loaders.py) — Split-guarded (`DEV` / `VAL_DEV` only, `VAULT_FINAL` hard-blocked) streaming & `.npz`-caching loaders for `hg38`, Track 1, Track 2, Track 3 (UniBind + empirical PWM), Track 4a UV (`GSE119249` + `GSE98025`), Track 4c cfDNA (`IH02`), and Track 4d `1000G` (`chr22` `DEV`, `chr18` `VAL_DEV`).
- [run_null_calibration.py](run_null_calibration.py) — Real-genome null calibration across macroblock, skewed donor (`D=120` & small-`D=25`), spaced twins (`min_sep=150 bp`), `[200, 1500]` bp CpG/IVW, and `rho(Delta)` lag curve -> [results/null_calibration.json](results/null_calibration.json).
- [run_oracle_fail_check.py](run_oracle_fail_check.py) — Unambiguous oracle-fail verification (`stride=10` naive sign-flips & high-$N$ unmasked controls) + 400-replicate `D1_spaced150` check -> [results/oracle_fail_check.json](results/oracle_fail_check.json).
- [run_arms_dev.py](run_arms_dev.py) — `1:1` vs `1:K` matched-event comparison across all `DEV` passing, retired/failed, Track 3 TFBS, and negative/naked arms -> [results/arms_dev.json](results/arms_dev.json).
- [run_design_power_probes.py](run_design_power_probes.py) — Probes A–F (`max_events` uncapping, `[200, 1500]` band & IVW, tapers/radial envelope, `HIV1` broadband check, Track 1 `DL-IVW`, `D_min` thinning floor) -> [results/design_power_probes.json](results/design_power_probes.json).
- [run_valdev_replication.py](run_valdev_replication.py) — Out-of-sample `VAL_DEV` replication of `1:K`, `combined_v2_preset`, and `DL-IVW` -> [results/valdev_replication.json](results/valdev_replication.json).
- [plot_summary.py](plot_summary.py) — Deterministic generator for [figures/fig1_ktwins_gain_and_calibration.png](figures/fig1_ktwins_gain_and_calibration.png), [figures/fig2_arms_dev_and_valdev.png](figures/fig2_arms_dev_and_valdev.png), and [figures/fig3_design_power_waterfall.png](figures/fig3_design_power_waterfall.png).

## Reproduction Commands
```bash
PY=/home/oliver/micromamba/envs/chimera/bin/python3
PYTHONPATH=/home/oliver/code/weft-phase:/home/oliver/code/weft-phase/investigations/k_twins_power

PYTHONPATH=$PYTHONPATH $PY investigations/k_twins_power/core.py
PYTHONPATH=$PYTHONPATH $PY -u investigations/k_twins_power/run_null_calibration.py
PYTHONPATH=$PYTHONPATH $PY -u investigations/k_twins_power/run_oracle_fail_check.py
PYTHONPATH=$PYTHONPATH $PY -u investigations/k_twins_power/run_arms_dev.py
PYTHONPATH=$PYTHONPATH $PY -u investigations/k_twins_power/run_design_power_probes.py
PYTHONPATH=$PYTHONPATH $PY -u investigations/k_twins_power/run_valdev_replication.py
$PY investigations/k_twins_power/plot_summary.py
```
