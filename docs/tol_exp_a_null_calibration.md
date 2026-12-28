# Experiment A (Maize *Mu*, `GSE279993` + W22 v2) — Order 2 Real-`DEV`-Support Blind Null Calibration & Oracle-Fail Suite

**Regenerating script:** [`investigations/tree_of_life/exp_a_blind_null_calibration.py`](../investigations/tree_of_life/exp_a_blind_null_calibration.py)  
**Verified JSON artifact:** [`results/tol_exp_a_null_calibration.json`](../results/tol_exp_a_null_calibration.json)  
**Stipulation-S1 diagnostic plot:** [`results/fig_tol_exp_a_blind_null_calibration.png`](../results/fig_tol_exp_a_blind_null_calibration.png) *(O.J.R., please inspect all 4 panels alongside the numeric calibration tables below before accepting the Order-2 calibration verdict.)*  
**Lock & guard status:** `TOL_STAGE0_LOCK_v1` enforced at startup and in every chromosome, FASTA header, and cache loop under `python3 -O` (`0` AST `assert` statements). `DEV` = W22 v2 `chr10, chr7, chr4, chr1` ONLY; `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) hard-refused and skipped before read.  
**Frozen Corduroy binary:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`, untouched).  
**100% phase-outcome blindness:** `real_observed_coordinates_read = false`, `real_10_3bp_phase_outcomes_computed = false`. Column `1` (`center_0based`, real observed *Mu* coordinates `j_obs`) of `dev_events_common_contract.npz` is never read or retained; all `5` files in `dev_opportunity_v2/` passed exact SHA256 verification against `results/tol_exp_a_blind_opportunity.json`.  
**Compute profile:** `4` single-threaded forked workers (`<= 4` CPU threads), peak RSS **`1.3115 GB` decimal** (`< 3.5 GB` ceiling), total elapsed **`2,677.43 s`** (`420` full real-`DEV` null cohorts + `40` full 5-fold buffered-CV `77`-rival specificity cohorts + `132` exact full-refit benchmarks).  
**Two-sided family error target:** **`alpha = 0.025`** (preserving the pre-registered `Exp A` / `Exp B` family allocation without recycling).

---

## Executive Verdict (Order 2 · Calibrate)

**`all_order2_calibration_gates_pass = true`:** On real W22 v2 `DEV` candidate sequences across all `4` `DEV` chromosomes (`80` real occupied `100-kb` genomic blocks, `114` `25-kb` blocks, `207` `500-bp` tiles, `92,762` `E4`-eligible `147-bp` candidate windows, `17` active plants / `43` biological samples with empirical `N_eff_plant = 15.833`), the corrected conditional site-choice procedure (`choice_lab.projector`, `choice_lab.likelihood`, `choice_lab.clustered_cv`) holds calibrated family-wise error at **`alpha = 0.025`** across all `4` null regimes—including a misspecified nonlinear/epistatic motif + nonlinear PCR-recovery stress null, `1p/1t` singleton ascertainment replay, full `182`-test multiplicity (`91` gap-free frequencies × `{±7, ±10}` masks via shared block resampling), and the full OOF `Model 2 vs Model 1` `Delta_LL` + `77`-rival simultaneous specificity gate—while **all `3` mandatory broken comparators visibly and decisively fail**:

1. **Broken Oracle #1 (Unrestricted genomic controls under motif/hotspot bias) FAILS:** Comparing simulated insertions against `40,000` unrestricted clean `147-bp` W22 `DEV` genomic controls without tile/motif conditioning inflates error at `alpha = 0.025` to **`64.17%` (`77/120`, 95% Wilson CI `[0.553, 0.722]`, mean `Z = -2.902`)** on `S1(1/10.3) = |z|^2` spectral power, **`17.50%` (`21/120`, CI `[0.117, 0.253]`)** on signed `beta_cos(1/10.3)`, and **`50.00%` (`60/120`, CI `[0.412, 0.588]`)** under `91`-frequency Bonferroni—far above the `0.15` oracle-fail floor.
2. **Broken Oracle #2 (`9-bp`-only `±4` TSD mask challenged by the real `15-bp` target motif alone) FAILS:** Under `Null_S4_Motif15bpOnly_Oracle2_Challenge` (site choice driven purely by the empirical `15-bp` `[-7, +7]` target motif alone, zero shoulder, zero hotspots, zero `10.3 bp` phasing), masking only `±4` (`9 bp`, leaving `±5..±7` exposed) produces **`74.00%` (`74/100`, 95% CI `[0.646, 0.816]`, mean `Z = +2.841`)** false rejections even with valid `100-kb` block-clustered SEs (`78.00%` unclustered). On the exact same simulated cohorts, `±7` step-touching exclusion (`130` steps retained; protected-base mutation invariance error `0.0`) restores nominal calibration (**`3.00%` [`3/100`]** sign-flip; **`2.00%` [`2/100`]** asymptotic).
3. **Broken Oracle #3 (Unclustered site-level SEs under shared multi-plant hotspots) FAILS:** When `17` active plants share realistic site-level hotspot heterogeneity (`22.26%–27.63%` cross-plant coordinate recurrence, `DEFF_100kb = 2.288–2.479`), naive unclustered site/set-level model SEs inflate error to **`11.67%` (`14/120`, CI `[0.071, 0.186]`)** in `Null_S1` and **`11.00%` (`11/100`, CI `[0.063, 0.186]`)** in `Null_S2` at `F0` alone (and **`21.67%` [`26/120`]** / **`33.00%` [`33/100`]** under `91`-freq Bonferroni). Genomic-block clustering (`100-kb` and `25-kb` blocks, which keep all `17` plants sharing a locus inside the same cluster) restores calibration (`0.00%–2.50%` across single-freq and `182`-test FWER).
4. **Critical Panel-Inference Finding (`17` Plants under Shared Hotspots & `V_2way` Stability):** One-axis plant-only sign-flips (`17` plants) **also inflate to `10.83%` (`13/120`) in `S1` and `12.00%` (`12/100`) in `S2`** because plants sharing the exact same hotspot genomic coordinates have positively correlated plant-level score sums, whereas `100-kb`/`25-kb` genomic-block clustering and `V_additive_upper_bound = V_plant + V_block` remain calibrated (`0.00%–2.50%`). Under `singleton_1p1t` replay (`S3`, where hotspot recurrence is censored so `DEFF_100kb = 0.977` and `V_block ≈ V_cell`), raw `V_2way_raw` produces negative eigenvalues (`min_eig < 0`) in **`1.00%` (`1/100`)** of `1-df` draws and **`2.00%` (`2/100`)** of `2-df` draws (`100-kb` and `25-kb`), confirming that Order-4 inference must use **genomic-block clustered panel-restricted inference** (reporting raw `V_2way` eigenvalues verbatim without silent clipping).
5. **Fast Score vs. Exact Full Refit Parity Near `p = 0.025`:** Across `132` benchmarked null draws (`73` right inside the `[0.005, 0.10]` boundary window around `p = 0.025`), `FitNullOnceScanner` agrees with exact full conditional-Bernoulli LRT refits on **`132 / 132` (`100.0%`)** of decisions (`73 / 73 = 100.0%` near boundary), with boundary median `|p_score - p_lrt| = 0.000061` and max `= 0.000262`.

---

## 1. Verified `DEV` Opportunity Cache & Real-`DEV` Support Panel

All `5` binary cache files in `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` matched their Order-1 SHA256 digests verbatim before any sequence extraction:

| Cache File | Bytes | Verified SHA256 | Status |
|---|---:|---|---|
| `dev_eligibility_chr1.npz` | `4,981,470` | `1cc86aa57ded02f75fe08af1dd2f43f63c75ba05f4fdec4cb745e79e0d3d2ff4` | Verified |
| `dev_eligibility_chr4.npz` | `4,318,944` | `27e345fb8c8e318ac6808dcddacdd87a06909ccea929c0dcc93143df4dde7379` | Verified |
| `dev_eligibility_chr7.npz` | `2,979,799` | `4b74c6bff324169781c6d80249ca2a092fae2c8d5bbc133459f10047cd1a4518` | Verified |
| `dev_eligibility_chr10.npz` | `2,505,781` | `313bf440fd6b694783d840c65d410e9a2831a05e12352bc7fd6fe972b08a922d` | Verified |
| `dev_events_common_contract.npz` | `2,359,523` | `56236c717672bc02ff427eae76cff5702f7bc6c0b16e000101235bb163babe9b` | Verified (`center_0based` dropped unread) |

Real W22 v2 `DEV` calibration panel stratified across all `4` permitted `DEV` chromosomes (`28.27 s` load + `91`-freq dual-mask `BatchProjector`, peak RSS `1.3115 GB`):

| `DEV` Chromosome | Length (bp) | Occupied `100-kb` Blocks Avail. | Selected `100-kb` Blocks | Selected `500-bp` Tiles | Real `E4` Candidates (`100%` of Tile) | Unrestricted Clean `147-bp` BG Controls | Sealed Headers Skipped Before Break |
|---|---:|---:|---:|---:|---:|---:|---|
| `chr10` | `149,450,367` | `1,128` | `13` | `35` | `15,587` | `6,500` | `chr2, chr3, chr5, chr6, chr8, chr9` |
| `chr7` | `181,422,836` | `1,297` | `15` | `39` | `17,608` | `7,500` | `chr2, chr3, chr5, chr6` |
| `chr4` | `254,269,898` | `1,918` | `22` | `57` | `25,506` | `11,000` | `chr2, chr3` |
| `chr1` | `310,925,244` | `2,497` | `30` | `76` | `34,061` | `15,000` | *(none; first in FASTA)* |
| **Total `DEV`** | **`896,068,345`** | **`6,840`** | **`80`** (`114` `25-kb` blocks) | **`207`** (median `m_E4 = 500`) | **`92,762`** | **`40,000`** | **`0` sealed bases read** |

- **Projector invariance & scanner parity checks:** Protected-base mutation invariance max error on real W22 `DEV` windows = **`0.0`** (`±7` mask) and **`0.0`** (`±10` mask). Max parity discrepancy between batched `FitNullOnceScanner.orthogonalize_in_w_metric` and single-frequency `scan_frequency` across all `420` draws = **`4.26e-14`** (`< 1e-11` gate). Vectorized `77`-rival OOF likelihood parity vs `evaluate_dataset_likelihood` = `< 1e-12`.
- **Competitor grid:** Frozen `91`-frequency gap-free grid (`F0 = 1/10.3 bp`, index `44`; `14` target-band `[10.0, 10.6] bp`; `77` off-band rivals including `13` in `[9.0, 10.0] bp`, `13` in `[10.6, 11.5] bp`, `4` coding harmonics `{2, 3, 6, 9} bp`, and `3` comb harmonics `{10, 15, 30} bp`). Mean least retained Fisher information fraction at `F0` (`±7` mask) = **`0.9554`** (`95.5%` after conditioning on the `18`-column extended-motif + composition-cubic + complexity + softmask + recoverability nuisance basis).

---

## 2. Main Calibration & Mandatory 3-Comparator Oracle-Fail Panel (`alpha = 0.025`)

Every rate below reports exact rejection count `k / n` and exact `95%` Wilson CI at two-sided `alpha = 0.025`:

### 2.1 Corrected Procedure Across All 4 Real-`DEV` Null Regimes (Single-Frequency, Full `182`-Test Shared Resampling & OOF Specificity)

| Null Scenario (`DEV` `chr1,4,7,10`, `17` plants) | Draws `n` | Mean Events / Sets (`Recur %` / `DEFF_100k`) | `100-kb` `F0` `±7` Sign-Flip | `100-kb` `F0` `±10` Sign-Flip | `100-kb` `91`-Freq FWER (`±7`, Shared SF) | **`100-kb` `182`-Test FWER (`±7 & ±10`, Shared SF)** | **`25-kb` `182`-Test FWER (`±7 & ±10`, Shared SF)** | Unadjusted `min(182)` (Naive, No Multiplicity) | `17`-Plant Sign-Flip (`F0` `±7`) | `V_add = V_p + V_b` (`F0` `±7`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Null_S1` Primary Lineage** (`bound_B`, `15-bp` + `±8..±10` + 2-border + hotspots) | `120` | `870.9 / 738.6` (`22.3%` / `2.29`) | `0.000` (`0/120`, `[0.000, 0.031]`) | `0.008` (`1/120`, `[0.001, 0.046]`) | `0.017` (`2/120`, `[0.005, 0.059]`) | **`0.025`** (`3/120`, `[0.009, 0.071]`) | **`0.025`** (`3/120`, `[0.009, 0.071]`) | `0.458` (`55/120`) | `0.108` (`13/120`) | `0.000` (`0/120`) |
| **`Null_S2` Misspecified Motif Stress** (`+` epistatic motif + nonlinear PCR recovery) | `100` | `828.3 / 718.0` (`27.6%` / `2.48`) | `0.010` (`1/100`, `[0.002, 0.054]`) | `0.030` (`3/100`, `[0.010, 0.085]`) | `0.010` (`1/100`, `[0.002, 0.054]`) | **`0.010`** (`1/100`, `[0.002, 0.054]`) | **`0.010`** (`1/100`, `[0.002, 0.054]`) | `0.410` (`41/100`) | `0.120` (`12/100`) | `0.010` (`1/100`) |
| **`Null_S3` Singleton `1p/1t` Replay** (`34.1%` retention, `65.9%` hotspot censoring) | `100` | `510.2 / 473.5` (`29.6%` pre / `0.98`) | `0.020` (`2/100`, `[0.006, 0.070]`) | `0.030` (`3/100`, `[0.010, 0.085]`) | `0.050` (`5/100`, `[0.022, 0.112]`) | **`0.040`** (`4/100`, `[0.016, 0.098]`) | **`0.030`** (`3/100`, `[0.010, 0.085]`) | `0.460` (`46/100`) | `0.030` (`3/100`) | `0.010` (`1/100`) |
| **`Null_S4` `15-bp` Motif Alone** (clean Oracle #2 challenge, zero hotspots) | `100` | `1,565.6 / 1,148.3` (`9.1%` / `1.00`) | `0.030` (`3/100`, `[0.010, 0.085]`) | `0.030` (`3/100`, `[0.010, 0.085]`) | `0.030` (`3/100`, `[0.010, 0.085]`) | **`0.030`** (`3/100`, `[0.010, 0.085]`) | **`0.030`** (`3/100`, `[0.010, 0.085]`) | `0.390` (`39/100`) | `0.020` (`2/100`) | `0.000` (`0/100`) |
| **Pooled All `420` Real-`DEV` Nulls** | **`420`** | — | **`0.014`** (`6/420`, `[0.007, 0.031]`) | **`0.024`** (`10/420`, `[0.013, 0.043]`) | **`0.026`** (`11/420`, `[0.015, 0.046]`) | **`0.026`** (`11/420`, `[0.015, 0.046]`) | **`0.024`** (`10/420`, `[0.013, 0.043]`) | `0.431` (`181/420`) | — | **`0.005`** (`2/420`) |

### 2.2 Mandatory 3-Comparator Oracle-Fail Summary (`alpha = 0.025`)

| Broken Comparator | Scenario Challenged | Broken Mechanism | Empirical Error at `alpha = 0.025` (`k / n`) | 95% Wilson CI | Mean Stat / Z | Corrected Procedure on Exact Same Draws | Oracle-Fail Verdict |
|---|---|---|---:|---|---:|---:|---|
| **Broken Oracle #1a** | `Null_S1` Primary Lineage | Unrestricted genomic controls (`beta_cos`, `F0` / `91`-freq Bonf) | **`0.175`** (`21/120`) / **`0.500`** (`60/120`) | `[0.117, 0.253]` / `[0.412, 0.588]` | `Z = -0.833` | `0.000` (`0/120`) / `0.017` (`2/120`) | **FAILS (`>> 0.15`)** |
| **Broken Oracle #1b** | `Null_S1` Primary Lineage | Unrestricted genomic controls (`S1 = |z|^2` spectral power, `F0`) | **`0.642`** (`77/120`) | `[0.553, 0.722]` | `Z = -2.902` | `0.000` (`0/120`) | **FAILS (`>> 0.15`)** |
| **Broken Oracle #2** | `Null_S4` `15-bp` Motif Alone | `9-bp` (`±4`) TSD mask + `9-bp` motif adj. (`100-kb` clustered / uncl.) | **`0.740`** (`74/100`) / **`0.780`** (`78/100`) | `[0.646, 0.816]` / `[0.689, 0.850]` | `Z = +2.841` | `0.030` (`3/100`) (`±7` SF) / `0.020` (`2/100`) (`±7` asymp.) | **FAILS (`>> 0.025`)** |
| **Broken Oracle #3** | `Null_S1` & `Null_S2` Shared Hotspots | Naive unclustered site-level SEs (`F0` / `91`-freq Bonf) | **`0.117`** (`14/120`) & **`0.110`** (`11/100`) (`0.217` / `0.330` Bonf91) | `[0.071, 0.186]` & `[0.063, 0.186]` | `chi2 = 1.90` / `2.54` (`DEFF = 2.29 / 2.48`) | `0.000` (`0/120`) & `0.010` (`1/100`) (`100-kb` SF) | **FAILS (`>> 0.025`)** |

---

## 3. Buffered-Block CV `Model 1` vs `Model 2` OOF `Delta_LL` & `77`-Rival Simultaneous Specificity Calibration

Using `choice_lab.clustered_cv.assign_buffered_block_folds(..., n_folds=5, buffer_bp=100_000.0)`, `paired_oof_two_way_inference`, and `simultaneous_specificity_test` (re-selecting the strongest of all `77` off-band rivals inside every shared block-bootstrap resample at `alpha = 0.025`):

| Scenario | CV Draws `n` | Mean OOF `Delta_LL` / Event (`M2 - M1`) | Gate 1: Positive OOF CI Excl. 0 | Gate 2: Simultaneous Specificity LB `> 0` | **Joint Gate (`Gate 1 & Gate 2`) FWER** | Mean Spec. Percentile LB / Studentized LB | Draw-0 `run_three_model_cv` Check (`M2-M1` / `M3-M1` `Delta_LL`, `M2` Full OR/SD) |
|---|---:|---:|---:|---:|---:|---:|---|
| `Null_S1` Primary Lineage | `24` | `-0.001816` | `0.000` (`0/24`, `[0.000, 0.138]`) | `0.000` (`0/24`, `[0.000, 0.138]`) | **`0.000`** (`0/24`, `[0.000, 0.138]`) | `-0.018287` / `-0.023887` | `-0.000732` / `-0.018998`, OR `= 1.0694` |
| `Null_S2` Motif Stress | `16` | `-0.000849` | `0.000` (`0/16`, `[0.000, 0.194]`) | `0.000` (`0/16`, `[0.000, 0.194]`) | **`0.000`** (`0/16`, `[0.000, 0.194]`) | `-0.019871` / `-0.025473` | `+0.000921` / `-0.021805`, OR `= 0.9330` |
| **Pooled `S1 + S2`** | **`40`** | — | **`0.000`** (`0/40`, `[0.000, 0.088]`) | **`0.000`** (`0/40`, `[0.000, 0.088]`) | **`0.000`** (`0/40`, `[0.000, 0.088]`) | — | Confirmed end-to-end `M1/M2/M3` wiring |

---

## 4. Boundary Score-vs-Refit Parity (`FitNullOnceScanner` vs Exact Full Conditional-Bernoulli Refit)

Calling `choice_lab.likelihood.benchmark_score_vs_refit(..., decision_boundary=0.025, boundary_window=(0.005, 0.10))` across `132` null draws (including every draw across all `4` scenarios whose score `p`-value landed in `[0.005, 0.10]`):

| Subset | Draws `n` | Median `|p_score - p_lrt|` | `p95` `|p_score - p_lrt|` | **Max `|p_score - p_lrt|`** | Median / Max Rel. Stat Diff `|S - LRT|/LRT` | **Decision Agreement at `alpha = 0.025`** | Median Actual-Fit OR / Within-Set SD |
|---|---:|---:|---:|---:|---:|---:|---:|
| **All benchmarked draws** | `132` | `0.000042` | `0.000185` | `0.000369` | `0.000418` / `0.002764` | **`132 / 132` (`100.0%`)** | `1.00242` |
| **Near-boundary (`p in [0.005, 0.10]`)** | **`73`** | **`0.000061`** | **`0.000176`** | **`0.000262`** | **`0.000573` / `0.002734`** | **`73 / 73` (`100.0%`)** | `0.94976` |

---

## 5. Two-Way Sandwich `V_2way` Raw Eigenvalue Diagnostics (`G = 17 < 20` Active Plants)

Evaluated via `choice_lab.clustered_cv.two_way_sandwich_covariance(..., mode="panel_restricted", min_groups=20)` without silent PSD clipping:

| Scenario | `DEFF_100kb` Mean | `1-df` `100-kb` `min_eig < 0` | `2-df` `100-kb` `min_eig < 0` | `2-df` `25-kb` `min_eig < 0` | `1-df` `100-kb` `min_eig` (`p05 / p50 / p95`) | `2-df` `100-kb` `min_eig` (`p05 / p50 / p95`) |
|---|---:|---:|---:|---:|---|---|
| `Null_S1` Primary Lineage (`n = 120`) | `2.2877` | `0.0%` (`0/120`) | `0.0%` (`0/120`) | `0.0%` (`0/120`) | `11.592 / 20.235 / 33.827` | `8.404 / 14.790 / 24.588` |
| `Null_S2` Motif Stress (`n = 100`) | `2.4794` | `0.0%` (`0/100`) | `0.0%` (`0/100`) | `0.0%` (`0/100`) | `11.479 / 21.094 / 32.999` | `8.998 / 16.588 / 25.991` |
| **`Null_S3` Singleton `1p/1t` (`n = 100`)** | **`0.9769`** | **`1.0%` (`1/100`)** | **`2.0%` (`2/100`)** | **`2.0%` (`2/100`)** | `2.529 / 5.585 / 9.364` | **`0.662 / 3.557 / 6.561`** |
| `Null_S4` Motif Alone (`n = 100`) | `1.0033` | `0.0%` (`0/100`) | `0.0%` (`0/100`) | `0.0%` (`0/100`) | `7.700 / 16.982 / 32.939` | `3.792 / 10.098 / 20.202` |

**Governance takeaway for Order 4:**
1. Under shared multi-plant hotspots (`bound_B_primary`, `S1`/`S2`), **genomic-block clustering (`100-kb` primary, `25-kb` sensitivity)** is mandatory—both naive site-level SEs (`11.0%–11.7%` error at `F0`) AND plant-only `17`-plant sign-flips (`10.8%–12.0%` error) fail under shared-locus cross-plant correlation, while `100-kb`/`25-kb` block clustering and `V_additive_upper_bound = V_plant + V_block` remain calibrated (`<= 0.025`).
2. Under `singleton_1p1t` (`S3`), where cross-plant recurrence is removed (`V_block ≈ V_cell`), raw `V_2way_raw` becomes non-positive-definite in `2.0%` of `2-df` draws with `G = 17` plants. Primary Order-4 inference must therefore be **panel-restricted genomic-block clustered inference** (supported by `V_additive_upper_bound` and raw `V_2way` eigenvalue logging).
3. Including the extended motif (`[-7, +7]` core plus `±8..±10` minor shoulder) in the fitted nuisance baseline `X_nuisance` leaves `mean_least_retained_info_f0_pm7 = 0.9554` (`95.5%` retained Fisher information at `F0 = 1/10.3 bp`) while eliminating extended-motif leakage across both masks (`±7` primary and `±10` sensitivity; `182`-test dual-mask FWER = `0.025` in `S1`, `0.010` in `S2`, `0.026` pooled across all `420` draws).

---

## 6. Claims-to-Artifacts Ledger

- **Script:** [`investigations/tree_of_life/exp_a_blind_null_calibration.py`](../investigations/tree_of_life/exp_a_blind_null_calibration.py) (`0` AST `assert`s; runs cleanly under `python3 -O`; reuses `choice_lab` directly).
- **Primary JSON:** [`results/tol_exp_a_null_calibration.json`](../results/tol_exp_a_null_calibration.json) (all headline metrics, Wilson CIs, `V_2way` eigenvalues, and refit parity points).
- **Stipulation-S1 Diagnostic Figure:** [`results/fig_tol_exp_a_blind_null_calibration.png`](../results/fig_tol_exp_a_blind_null_calibration.png) (generated 100% programmatically via `--plot-only` strictly from `results/tol_exp_a_null_calibration.json`; **submitted for O.J.R. visual inspection**).
- **Upstream Order-1 Inputs Verified:** [`results/tol_exp_a_blind_opportunity.json`](../results/tol_exp_a_blind_opportunity.json) and `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` (`5/5` SHA256 verified).
