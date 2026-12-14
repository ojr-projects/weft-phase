# `DEV` Audit Handoff — `Corduroy` Sovereign Engine & Biological Extensions (Stages 1–2B)

- **Date:** 2026-12-14
- **Track:** `weft-phase` (`Corduroy` Pivot — Map-Free Nucleosome Rotational & Translational Geometry + Null-Calibrated Structural Decomposition)
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT`** *(Corduroy Stage 1–2B `DEV` Freeze before `VAL_DEV` replication)*
- **Frozen `DEV` Candidate Commit:** **`6e2e213`** *(spanning Stage 1 [`c257ff1`], Stage 2 [`5a14c01`], and Stage 2B [`6e2e213`])*
- **Held-Out Split Seal Status:**
  - **All New `Corduroy` Capabilities (`Q1`–`Q4`, Structural Decomposition) & New Datasets 1–3 (`XR-seq GSE67941`, `eG4/Inactive_PQS GSE133379`, `PRO-seq GSE89230`):** **`VAL_DEV` = SEALED (0 reads / 0 writes)** | **`VAULT_FINAL` = SEALED (0 reads / 0 writes)**. Every Stage 2 and Stage 2B analysis ran strictly on `DEV` autosomes (`mm9 DEV`: `chr1,3,5,7,9,11,13,15,17,19`; `hg38 DEV`: `chr1,3,5,7,9,11,13,15,17,19,22`; `dm6 DEV`: `chr2L, chr3L`).
  - *(Historical context only: the frozen legacy `weft_phase v1.0.0`/`v1.1.0` rotational pipeline had already spent its legacy `VAL_DEV`/`VAULT_FINAL` arms in Audits 2–3 and Phase 2; all legacy files remain completely untouched here.)*
- **Untouched Legacy / Frozen Paths:** `weft_phase/`, `results/`, `figures/`, `manuscript/`, and `/home/oliver/code/WEFT` (`git diff --stat f87ae8c..6e2e213 -- weft_phase/ results/ figures/ manuscript/` is empty).

---

## 1. Executive Summary & Trajectory (`LAB_NOTEBOOK.md` Entries 14–15)

Following the author-approved pivot to make `Corduroy` feature-complete across rotational, translational, and structural-decomposition nucleosome geometry strictly on `DEV` prior to any `VAL_DEV` run, we built and calibrated three linked stages:

1. **Stage 1 (`c257ff1`) — Sovereign Rust Engine (`rust/corduroy-core` + PyO3 `corduroy-py`):**
   - Replaces Python inner loops with a standalone Rust library (`constants.rs`, `dsp.rs`, `templates.rs`, `matching.rs`, `scan.rs`, `inference.rs`) wrapped by PyO3 (`rust/corduroy-py`), matching `weft_phase v1.1.0` (`1:8` local K-twins with `[200, 1500]` bp fallback, DPSS-0, `proj_gls_batch`, `run_a1_from_matched`, `compare_paired_a1`) to `< 1e-13` across `7/7` Rust unit tests (`tests/core_tests.rs`) and `tests/test_corduroy_parity.py`, with `2.11×–7.70×` speedups.
2. **Stage 2 (`5a14c01`) — Map-Free Translational Nucleosome Positioning (`Q1`–`Q4`):**
   - Implemented `TranslationalCorpus` / `TranslationalIndex` (`rust/corduroy-core/src/translational.rs`, `expand_win147_to_win501`, `run_translational_scan`).
   - Resolved a `63-bp` central-notch STFT sidelobe inversion on `mm9 GSE82127` chemical `DEV` dyads by adopting an **`81-bp` Hann window (`STFT_HALF_W = 40`) with unit-$L^2$-normalized `[F0 = 1/10.5, SB_hi = 1/7.5, SB_lo = 1/15.0]` projectors**, turning `mm9 GSE82127` from inverted to textbook dyad-locked (`Q1 = CORE_ENRICHED_ROTATIONAL`, `dIncoh_cmf = +2.507`, `pCoh_cmf = +1.145`, `Q3 = DYAD_LOCKED_CORE`).
   - Benchmarked `Q1`–`Q4` across `~490` `DEV` scans (`26` unoriented `Q1/Q3`, `19` strand-oriented `Q2`, `10` `SHL`/jitter `Q4` arms, `200`-rep `DEV` nulls + oracle-fail check):
     - **`Q1` (`KEEP`, refine gate):** `p_coh_cmf` cleanly separates dyads (`+0.071` to `+1.103`) and retroviral/somatic arms (`+0.055` to `+0.650`) from all 8 GC-rich ENCODE TFs (`<= +0.0084`) and naked controls (`+0.0024`–`+0.0038`), recommending a practical effect floor (`|p_coh_cmf| > 0.02`) alongside `p <= 0.05` so massive-`N` naked DNA doesn't trigger on `0.002` residuals.
     - **`Q2` (`KEEP`):** Recovers shifted `GSE296340` dyad oracles (`0, +40, +73, +120, -73` bp) within `0–3 bp`, `cfDNA` mononucleosome inward/outward ends at `+80..+95 bp` / `-80..-95 bp`, and `GENCODE 3'SS/5'SS` exonic nucleosomes at `+45 / -40 bp`.
     - **`Q3` (`KEEP`):** Spectral-first morphology (`p_coh`, `delta_p_incoh`, `delta_gc_smooth15`) avoids the negative core-mean GC trap (`-0.0079` raw on `mm9` H4S47C chemical dyads).
     - **`Q4` (`KEEP SHL ±s` gated by `R²_coh`; `PARK` Twist Gradient):** Recovers planted `±s` oracles (`0..70 bp`, `r2 = 0.80–0.96`) and real literature SHLs (`PFV_WT s_coh=35.0/s_gc=37.0`, `HIV1_293T 35.0/36.0`, `MLV_K562 30.0/36.0`, `cfDNA_Short_5p 55.0/60.0`), while pure Gaussian jitter (`sigma = 15, 35, 70`) collapses `r2_coh_best` (`0.002–0.134`). Twist gradient (`twist_center_vs_outer_bp`) saturated at `±0.300 bp` under jitter and is parked.
3. **Stage 2B (`6e2e213`) — Map-Free Structural Decomposition & Datasets 1–3 (`DEV` Only):**
   - Implemented [`decompose.rs`](../../rust/corduroy-core/src/decompose.rs) computing `100-kb` domain heterogeneity (`I2, Q, p_het`) via `10-kb` sub-block permutations (preserving local `<10-kb` twin structure), normalized Lorenz top-10 excess & `5%/10%` trimmed retention, banded spatial ACF (`100 kb–10 Mb`) + `300-kb`/`1-Mb` sliding-window FWER scan, `O(N)` pre-thin `±500 bp` raw-density stratification (`singleton_d1`, `low_d2_3`, `medium_d4_10`, `dense_d11plus` + `81-pt` STFT curves), unit-$L^2$ sideband-subtracted incoherent `q_rot` (`coh_to_incoh_ratio`) + Rademacher `axial_2phi`, donor heterogeneity (`groups_by_c`), and post-hoc `DEV` compartment attributions.
   - Staged **Datasets 1–3 strictly on `hg38 DEV`** (`XR-seq GSE67941`, `eG4/Inactive_PQS GSE133379`, `PRO-seq GSE89230`), surfacing **5 candidate biological insights** queued here for Claude Fable `DEV` audit before any `VAL_DEV` run:
     1. **`PRO-seq GSE89230`:** Elongating Pol II (`NHS` `rotZ = +28.3, pCoh = +0.0168, Q4 r2 = 0.697`; `HS30` `rotZ = +24.6, pCoh = +0.0141, Q4 r2 = 0.683`, clearing `CORE_ENRICHED_ROTATIONAL`) carries crisp `10.5-bp` rotational periodicity plus hidden incoherent power (`qZ = +3.04 / +4.08`, `p = 0.004`), whereas promoter-paused Pol II is flat (`rotZ = +2.5 / -0.0`, `OCCUPANCY_AGNOSTIC_NULL`).
     2. **`eG4 GSE133379` vs. `Inactive_PQS`:** Unfolded `Inactive_PQS` (`n = 17,349`, `>500 bp` from cellular G4P) retains strong LOO coherent nucleosome periodicity (`pCoh = +0.0168, Q4 r2 = 0.433`), which collapses ~8× in `eG4_All` (`n = 41,359, pCoh = +0.0021, dGC = +0.0326`) and vanishes in `eG4_Constitutive` (`n = 4,118, pCoh = -0.0008`).
     3. **`SBS17b` Dual Paradox:** Uniform across `100-kb` genomic domains (`I2 = 0.7%, p_het = 0.064, p_Lor = 0.980, p_sp = 0.159`), yet stratified by donor (`282` donors: `I2 = 63.6%, top10_share = 0.555, p = 0.010`) and amplified monotonically across pre-thin `1-kb` mutation density tiers (`singleton_d1 -> low_d2_3 -> medium_d4_10`: `rot_amp_f0 0.7298 -> 0.8566 -> 0.9441`, `q1_p_coh_cmf 0.5714 -> 0.7726 -> 0.9365`; compartment `c_rot ~ raw_density_1kb rho = +0.0480, p = 1.38e-20`, event-level `rho = +0.036, p = 3.71e-21`).
     4. **`cfDNA_IH02_Mono_Mid` Hidden Incoherent Signal:** Weak coherent `A1` (`cohZ = +8.1, coh/inc = 0.040`) masks strong sideband-subtracted incoherent `10.5-bp` power (`qZ = +5.19, p = 0.004`), distinguishing blurred mononucleosomes from true NFR TFs (`CTCF_ENCODE` `qZ = +1.31`, `NRF1_ENCODE` `qZ = -1.62`).
     5. **Chemical vs. MNase `GC` Isochore Sign Flip & `XR-seq` Opposite `Q2` Polarity:** `GSE296340` (`c_rot ~ block_gc rho = +0.0657, p = 1.02e-62`) vs. `GSE36979` (`rho = -0.0532, p = 1.62e-42`); `XRseq_CSB_GGNER` (`Q2 d_inc = -115.0`) vs. `XRseq_XPC_TCNER` (`+95.0`).

---

## 2. Changed & Untouched Files (`f87ae8c..6e2e213`, 40 Files)

- **Rust Workspace (`rust/`):**
  - `rust/Cargo.toml`, `rust/Cargo.lock`
  - `rust/corduroy-core/Cargo.toml`, `src/{lib,constants,dsp,templates,matching,scan,inference,translational,decompose}.rs`, `tests/{core_tests,translational_tests,decompose_tests}.rs`
  - `rust/corduroy-py/Cargo.toml`, `pyproject.toml`, `src/lib.rs`, `python/corduroy/{__init__,cli}.py`
- **Python Verification & Investigations:**
  - `tests/{test_corduroy_parity,test_corduroy_translational,test_corduroy_decompose}.py`
  - `investigations/translational_positioning/`: `build_mm9_template.py`, `run_stage2_dev.py`, `plot_stage2_diagnostics.py`, `REPORT.md`, `results/mm9_translational_template_dev.json`, `results/stage2_dev_results.json`, `fig_stage2_q1_q3_core_linker_shape.png`, `fig_stage2_q2_q4_oriented_and_shl.png`
  - `investigations/structural_decomposition/`: `stage_extra_dev_datasets.py`, `run_stage2b_dev.py`, `plot_stage2b_diagnostics.py`, `REPORT.md`, `CLAUDE_DEMO_PLOT_PROMPT.md`, `results/stage2b_dev_results.json`, `results/stage2b_demo_plot_data.json`, `fig_stage2b_calibration_and_new_datasets.png`
  - `LAB_NOTEBOOK.md` (Entries 14–15)
- **Strictly Untouched:** `weft_phase/`, `results/`, `figures/`, `manuscript/`, `/home/oliver/code/WEFT` (`git diff --stat f87ae8c..6e2e213 -- weft_phase/ results/ figures/ manuscript/` is empty). Any exploratory demo figures generated inside `investigations/structural_decomposition/demo_figures/` by Claude Opus 5.5 are visual demos strictly scoped to these frozen `DEV` JSONs and outside audit-gate computations.
- **Post-Final-Edit Test Verification (`6e2e213`):**
  - `cargo test --manifest-path rust/Cargo.toml --release`: **10/10 passed** (`core_tests`: 7, `decompose_tests`: 1, `translational_tests`: 2; `0` failed).
  - `PYTHONPATH=rust/corduroy-py/python /home/oliver/micromamba/envs/chimera/bin/python -m unittest discover -s tests -v`: **21/21 passed** (`9.224s`, `0` failed, `0` errors, `0` skipped).

---

## 3. Summary of Fresh Internal Code & Data Integrity Reviews (`AGENTS.md` §3.3)

1. **Stage 1 (`6cfa5399` on `c257ff1`):** Audited `corduroy-core` and PyO3 bindings against `weft_phase v1.1.0`; verified `< 1e-13` numerical parity (`7/7` Rust tests + `test_corduroy_parity.py`).
2. **Stage 2 (`43b36c42` on `5a14c01`):** Audited `translational.rs`, `TranslationalIndex`, `build_mm9_template.py`, `run_stage2_dev.py`, and `stage2_dev_results.json`; verified strict `DEV`-only bounds/guards and `20/20` unit tests.
3. **Stage 2B (`41998c56` on `6e2e213` — `PASS, 0 bugs found`):** Independently verified `HG38_DEV_SET` first-line guards across every loader and all 3 `.npz` caches in `/home/oliver/data/weft_phase_ext/stage2b_dev_cache/` (`0` `VAL_DEV`/`VAULT_FINAL` keys), `O(N)` pre-thin `raw_d1k` sweep, `100-kb`/`10-kb` permutation invariance, `1e-14`–`1e-19` parity between `scan` (`translational.rs`) and `decomp` (`decompose.rs`) across all 13 Section-C arms, zero `NaN`/`Inf` values, and exact match between `stage2b_dev_results.json` and `stage2b_demo_plot_data.json` (plus corrected minor Lorenz y-axis prose `"Cumulative Share of |Z_d|"` in `plot_stage2b_diagnostics.py`).

---

## 4. Claims-to-Artifacts Ledger & Mandatory Stipulation-S1 Plots (`O.J.R. Rule 11`)

> **Visual Inspection Request (`O.J.R. Rule 11`):** Both Claude Fable and O.J.R. are requested to inspect the three committed Stipulation-S1 diagnostic plots below alongside the JSON metrics before clearing `VAL_DEV` replication.

| Stage / Claim | Committed Script(s) | Committed JSON / Report | Stipulation-S1 Diagnostic Plot (`O.J.R. Rule 11`) |
|---|---|---|---|
| **Stage 1: Rust Engine Parity (`< 1e-13` vs `v1.1.0`)** | `rust/corduroy-core/`, `tests/test_corduroy_parity.py` | `LAB_NOTEBOOK.md` (Entry 14) | *(numerical parity suite)* |
| **Stage 2: `Q1` Core/Linker & `Q3` Footprint Morphology (`~490` `DEV` scans)** | `investigations/translational_positioning/build_mm9_template.py`, `run_stage2_dev.py`, `plot_stage2_diagnostics.py` | `investigations/translational_positioning/REPORT.md`, `results/stage2_dev_results.json`, `results/mm9_translational_template_dev.json` | [`fig_stage2_q1_q3_core_linker_shape.png`](../investigations/translational_positioning/fig_stage2_q1_q3_core_linker_shape.png) |
| **Stage 2: `Q2` Oriented Displacement & `Q4` `SHL ±s` vs. Jitter** | `investigations/translational_positioning/run_stage2_dev.py`, `plot_stage2_diagnostics.py` | `investigations/translational_positioning/REPORT.md`, `results/stage2_dev_results.json` | [`fig_stage2_q2_q4_oriented_and_shl.png`](../investigations/translational_positioning/fig_stage2_q2_q4_oriented_and_shl.png) |
| **Stage 2B: `50`-Rep Nulls, Oracles, `30`-Arm Decomposition & Datasets 1–3 (`XR-seq`, `eG4/PQS`, `PRO-seq`)** | `investigations/structural_decomposition/stage_extra_dev_datasets.py`, `run_stage2b_dev.py`, `plot_stage2b_diagnostics.py` | `investigations/structural_decomposition/REPORT.md`, `results/stage2b_dev_results.json`, `results/stage2b_demo_plot_data.json` | [`fig_stage2b_calibration_and_new_datasets.png`](../investigations/structural_decomposition/fig_stage2b_calibration_and_new_datasets.png) |

---

## 5. Oracle-Fail Proofs & Honest Caveats (Reported Upfront)

### 5.1 Oracle-Fail & Calibration Proofs
1. **Twin-Free Control Failure (`Stage 2`, `oracle_unsubtracted_50rep`):** Turning off K-twins (`use_twins=False`) causes `GC cmf` FPR@0.05 to fail loudly at **`0.180`** (mean `z_gc = +1.221`), whereas `null_unstranded_200rep` (`use_twins=True`) holds nominal `0.040–0.050` across all 5 readouts (`GC 0.050, poly-AT 0.045, Incoh 0.050, p_coh 0.045, Asym 0.040`).
2. **`Q4` Gaussian Jitter Identifiability Proof (`Stage 2`):** Synthetic pure Gaussian jitter (`sigma = 15, 35, 70` bp) collapses `r2_coh_best` to `0.134, 0.002, 0.061` (plus boundary saturation on twist gradient), whereas genuine real-data SHL arms retain `r2_coh_best = 0.86–0.98` and recover exact cryo-EM/literature offsets.
3. **Chemical Dyad Negative Core-Mean GC (`Stage 2`):** Raw `mm9 chr1` (`core 0.3829` vs `flank 0.3908 = -0.0079`) and `hg38` H4S47C chemical dyads lack core GC elevation, proving that `GC`-only morphology classifiers misclassify genuine chemical dyads unless spectral `p_coh`/`delta_p_incoh` leads `Q3`.
4. **Stage 2B Pure `DEV` Null & Planted Oracles (`50` reps, `N = 20,000`):**
   - Null FPR@0.05: `fpr_rot_block_het = 0.020`, `fpr_rot_lorenz_top10 = 0.020`, `fpr_axial_2phi = 0.040`, `fpr_incoh_q = 0.020`, `fpr_incoh_spatial_fwer = 0.040`, `fpr_rot_spatial_fwer = 0.100`, `fpr_incoh_lorenz_top10 = 0.100`, **`fpr_incoh_block_het = 0.140`**.
   - Planted `GSE296340` spike-ins cleanly separate: `Oracle_Hotspot_10pct` (`rotZ = +19.3, I2 = 7.8%, p_het = 0.003, p_spatial_fwer = 0.003, top1_share = 0.777`) vs. `Oracle_Uniform_10pct` (`rotZ = +15.3, I2 = 0.0%, p_het = 0.824, p_spatial_fwer = 0.515, top1_share = 0.234`), and `Oracle_Opposite_50_50` (`rotZ = +7.1, coh/inc = 0.005, qP = 0.003, 2phiP = 0.003`).

### 5.2 Honest Caveats Flagged for Audit Decision
1. **Elevated `fpr_incoh_block_het = 0.140` (`7/50` reps):** The incoherent `100-kb` block $Q$-test runs slightly hot on 50 `DEV` null replicates. We treat `rot_block_het` (`0.020`) and `incoh_q` (`0.020`) as primary gates and seek Fable guidance on whether to pre-register `incoh_block_het` as descriptive-only or adjust its permutation/variance estimator before `VAL_DEV`.
2. **Gated `axial_2phi` Cancellation Rule:** Unimodal $0^\circ / 180^\circ$ arms naturally satisfy $\cos(2\phi) = +1$, so raw `axial_2phi_p <= 0.01` fires on `GSE296340` (`2phiZ = 54.4`), `SBS17b` (`8.4`), and `PFV_WT` (`3.5`). Cancellation diagnosis strictly requires **`coh_to_incoh_ratio < 0.25` AND `incoh_q_p <= 0.01`** (using `axial_2phi_p <= 0.01` as a secondary bimodal vs. uniform-scatter discriminator).
3. **`XR-seq GSE67941` Binning Resolution:** Public BED/bigWig tracks are `25-bp` binned, below the `~5.25-bp` Nyquist ceiling for `10.5-bp` periodicity; interpret `XR-seq` solely via translational/domain geometry (`Q1`, `Q2`), not rotational phasing.
4. **`null_stranded_200rep` Compositional Variance:** `GC cmf` (`0.090`) and `poly-AT cmf` (`0.085`) show mild strand-skew inflation (`< 0.12`) while `Incoh cmf` (`0.045`) and `p_coh cmf` (`0.030`) hold nominal size.
5. **Pre-Registered `VAL_DEV` Decision Boundaries Needed:** Requesting Fable sign-off on exact thresholds before unsealing `VAL_DEV` for `Corduroy`: `Q1` (`|p_coh_cmf| > 0.02` + `p <= 0.05`), `Q4` (`r2_coh_best >= 0.50` OR `delta_r2_incoh >= 0.20`), and exact `VAL_DEV` replication endpoints for Datasets 1–3 (`PROseq` Elongating vs. Paused, `eG4` vs. `Inactive_PQS`, `XRseq CSB` vs. `XPC`), `SBS17b` density/donor heterogeneity, and `cfDNA` incoherent power.

---

## 6. Copy-Paste Prompt for Claude Fable (`Corduroy Stage 1–2B DEV Audit`)

```text
AUDIT (Corduroy Stage 1-2B DEV Freeze — commit 6e2e213): Please review docs/audit/HANDOFF_AUDIT_CORDUROY_DEV.md, AUDIT_STATE.md, LAB_NOTEBOOK.md (Entries 14-15), investigations/translational_positioning/REPORT.md, investigations/structural_decomposition/REPORT.md, the Rust engine (rust/corduroy-core/src/{translational,decompose}.rs), and all 3 Stipulation-S1 diagnostic plots (fig_stage2_q1_q3_core_linker_shape.png, fig_stage2_q2_q4_oriented_and_shl.png, fig_stage2b_calibration_and_new_datasets.png).
Focus your statistical & methodological audit on: (1) strict VAL_DEV & VAULT_FINAL seal compliance for all new Corduroy capabilities and Datasets 1-3 (PRO-seq, eG4/Inactive_PQS, XR-seq), (2) Q1-Q4 translational estimators, 81-bp Hann spectral-first classification, Q1 >0.02 effect floor, and Q4 SHL ±s vs Gaussian-jitter R^2 gating, (3) Stage 2B 100-kb/10-kb decomposition nulls (including incoh_block_het=0.140 calibration, gated axial_2phi cancellation rule, and pre-thin raw_d1k density stratification), and (4) pre-registered VAL_DEV thresholds/replication slate for the 5 highlighted DEV biology candidates.
Log your pass in docs/audit/AUDIT_LOG.md tagging each steer [BLOCKING] or [WORDING], and confirm whether we are cleared to draft the VAL_DEV pre-registration once steers resolve.
Note: Zero VAL_DEV or VAULT_FINAL reads have occurred for any Corduroy Stage 1-2B feature or newly staged dataset; exploratory demo figures remain out of audit scope.
```
