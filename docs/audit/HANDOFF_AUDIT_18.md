# Pass 18 `DEV` Audit Handoff — `Corduroy` Steers 50–59 Resolution, Honest Biology Re-Tests & Stage 2C Unsupervised Clustering

- **Date:** 2026-12-14
- **Track:** `weft-phase` (`Corduroy` Stage 1–2C — Map-Free Nucleosome Rotational/Translational Geometry, Structural Decomposition & Unsupervised Subcomponent Clustering)
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT (PASS 18)`** *(Strict `DEV`-Only Candidate Freeze Prior to `VAL_DEV` Pre-Registration)*
- **Frozen `DEV` Candidate Commit:** **`193e6a9aace2551e3ed05c250ebc74ee217ce445`** (`193e6a9`, pushed to `origin/main`)
- **Held-Out Split Seal Status (`Steer 50 a–c`):**
  - **All New `Corduroy` Capabilities (`Q1`–`Q4`, Structural Decomposition, Stage 2C Clustering) & Datasets 1–3 (`XR-seq GSE67941`, `eG4/Inactive_PQS GSE133379`, `PRO-seq GSE89230`):** **`VAL_DEV` = SEALED (0 reads / 0 writes)** | **`VAULT_FINAL` = SEALED (0 reads / 0 writes)**.
  - Enforced mechanically by `splits/CORDUROY_DEV_LOCK.json` and [`investigations/corduroy_guard.py`](../../investigations/corduroy_guard.py) (`tests/test_corduroy_lock.py`: `2/2` pass under `python -O`, no `assert`-only checks). No `VAL_DEV` or `VAULT_FINAL` read is permitted until Pass 18 clears and O.J.R. issues written commit authorization naming the exact endpoints (specifying blind vs. legacy-known `f1484c3` arms per Steer 50b).
- **Untouched Frozen Paths:** `weft_phase/`, `results/`, `figures/`, `manuscript/`, `/home/oliver/code/WEFT`, and exploratory `investigations/structural_decomposition/demo_figures/`.

---

## 1. Steer-by-Steer Resolution Ledger (Pass 17 Steers 50–59)

| Steer | Tag | Resolution Implemented & Verified (`193e6a9`, `DEV` Only) | Verified Artifact / Result |
|---|---|---|---|
| **50** | `[BLOCKING]` | Hard lockfile `splits/CORDUROY_DEV_LOCK.json` + `enforce_corduroy_split_lock("DEV")` in every DEV runner (`test_corduroy_lock.py` `2/2` `-O` pass); `AUDIT_STATE.md` reconciled; zero `VAL_DEV`/`VAULT_FINAL` reads; draft pre-registration & falsifying controls deferred pending Fable Pass 18 clearance + O.J.R. written commit authorization. | `splits/CORDUROY_DEV_LOCK.json`, `tests/test_corduroy_lock.py` |
| **51** | `[BLOCKING]` | Restored `d_min=600, d_max=2000, n_perm=999, n_boot=200` + exact Metropolis–Hastings degree weights (`matching.rs`, `translational.rs`), eliminating `z_gc = -0.50` bias (`mean_z_gc` across all 9 `3 N × 3 mask` cells in `[-0.045, +0.098]`, `200` reps each, `FPR@0.05 = 0.020–0.095`); unified Q1 rule in code & text; added planted aperiodic central motif oracle (`mr=1` `20/20` `CORE_ENRICHED_ROTATIONAL` -> `mr=20` `0/20`); evaluated `q1_pcoh_floor` ROC (`PFV_WT +0.2519`, `SBS17b +0.7042`, `UV_CPD_Cell +0.0101`, `PROseq_HS30_All +0.0120`, `PFV_Naked +0.0036`, `UV_CPD_Naked +0.0020`; at `floor >= 0.005`, null FPR = `0.000`); implemented paired block-Rademacher + Hajek `compare_pair` (`50`-rep `100k vs 15k` null `FPR = 0.08/0.02/0.00`; `PFV_WT vs Naked p_coh_cmf_diff z = +15.82, p <= 0.001`). | `results/pass18_cal_q1_q4_dev.json` (`q1_null_grid`, `steer51e_motif_oracle`, `q1_pcoh_floor_roc`, `compare_pair_calibration`) |
| **52** | `[BLOCKING]` | Implemented unambiguous Q4 gate & `NON_IDENTIFIABLE_JITTER_OR_FLAT` verdict directly in `translational.rs`; removed uncalibrated `s_coh` & spurious `delta_r2_incoh` bypass (`s_gc` + `s_incoh` only); `200`-rep Q4 null gives `0.000` false identifiability; `15`-rep SHL + jitter ladder gives `15/15` `IDENTIFIABLE_SHL` at `SHL 0` (`s_gc=0.0, s_inc=1.0`) and `SHL +/-36.5` (`36.0, 36.3`), collapsing to `0/15` at `sigma >= 10 bp`; `PFV_WT vs Naked` tested directly via `compare_pair`. | `translational.rs`, `results/pass18_cal_q1_q4_dev.json` (`q4_calibration`) |
| **53** | `[BLOCKING]` | Replaced Stage 2B `u_loo` Cauchy pole with 2-fold alternating 100-kb domain cross-fit, added `coh_p`, unified MH weight clamping (`max(1e-12)`), and calibrated all kept metrics across `3 N × 3 mask × 200` reps (`rot_coh 0.025–0.070`, `rot_het 0.005–0.030`, `rot_lor 0.015–0.075`, `rot_sp 0.040–0.085`, `incoh_q_comp_adj 0.035–0.075`, `axial_2phi 0.020–0.085`, `donor_het 0.025–0.095`); ran `50`-rep exchangeable twin-null across 6 real arms (`mean_rotZ [-0.24, +0.21]`, `qAdj_FPR 0.020–0.100`); `50`-rep uniform-signal het check (`rot_het 0.08, rot_lor 0.02, rot_sp 0.04, donor_het 0.06`); density-matched hotspot MDE ladder (`hot_10pct` `lor=0.75/het=0.45`, `hot_20pct`/`hot_40pct` `1.00`). Uncalibrated `incoh_block_het`/incoh Lorenz/spatial removed from claims. | `decompose.rs`, `results/pass18_cal_s2b_dev.json` |
| **54** | `[BLOCKING]` | Added 7-feature 147-bp composition-adjusted incoherent `q_adj` (`decompose.rs`) + `compare_decomposition_pair` comparing arms by tested differences & CIs; `Steer 54c` oracles separate dilution (`Dil 0.10..1.00`: `cohZ 3.54..51.59 > 2phiZ 1.45..18.21`, ratio `0.033..1.644`), jitter (`Jit 0 -> 2.50 -> 5.25 bp`: `2phiZ 17.91 -> 1.10 -> 1.23`, `qAdjZ = 9.97 -> 9.12 -> 9.34`), and `50/50` opposite-phase (`cohZ = +4.83`, `qAdjZ = +10.21`, `2phiZ = +15.93`, ratio `0.018`); `XRseq_CSB_GGNER` real `qAdjZ = -4.79` (`p <= 0.0033`) vs twin-null (`+0.97, p = 0.3733`) and vs `XPC` (`diff z = -2.68, p = 0.011`) proves genuine 147-bp repair depletion/broadening beyond 3-mer matching. Permutation-floor p-values reported with `<=`. | `decompose.rs`, `results/pass18_cal_s2b_dev.json`, `results/pass18_biology_dev.json` |
| **55** | `[BLOCKING]` | **`PRO-seq` Re-Test (`mr = 1, 6, 12, 20`, outer `\|x\| >= 50`, 200-draw downsampling):** `Elongating` retains coherent phasing at `mr=20` (`HS30 pCoh_z = +6.35`, `NHS +6.83`; outer `15–65 bp` phase `-54° to -71°`, though `Q1` calls `CORE_ENRICHED_COMPOSITIONAL_ONLY` at default `0.02` floor), whereas `Paused` (`n = 3,981 / 3,895`) is null (`pCoh_z = +0.47 / -0.78` vs 200-draw downsampled `Elongating` `+1.61 ± 0.67` / `+1.67 ± 0.65`, hit `0.29 / 0.34`). Retained strictly as a cautious `DEV` hypothesis. | `results/pass18_biology_dev.json` (`proseq_analysis`) |
| **56** | `[BLOCKING]` | **`eG4 vs Inactive_PQS` HONESTLY WITHDRAWN (NULL):** Pre-thinned `1:1` matching of canonical `<= 32 bp` motifs centered on motif & oriented by strand with `mr = 18/20` (covering motif width) yields **NULL** on both `all_sites (n=10,981)` (`rot_c_diff z = +0.57 / +1.00`, `qAdj_diff z = +0.97 / +0.94`, `dInc_z = -0.16 / -0.32`) and `tss_gt_2kb (n=8,565)` (`rot_c_diff z = +1.01 / +0.84`, `qAdj_diff z = +0.57 / +0.63`). Withdrawn as evidence of G4 nucleosome eviction. | `results/pass18_biology_dev.json` (`eg4_vs_pqs`) |
| **57** | `[BLOCKING]` | **`SBS17b` Gradients:** Within-donor paired density (`140` shared donors) confirms genuine dense excess (`dense_rot_mean = 1.057` vs `singleton = 0.813`, `rot_c_diff z = +7.46, p <= 0.001`; `p_coh_cmf_diff z = +6.62, p <= 0.001`); exposure-quartile `donor I2` rises monotonically `Q1 30.1% (p = 0.086)` -> `Q2 39.2% (p = 0.017)` -> `Q3 57.1% (p <= 0.001)` -> `Q4 85.1% (p <= 0.001)`; post-200-bp-within-donor-thinning tiers (`d1, d2_3, d4_10`) yield `SBS17b [0.799, 0.923, 1.086]` (`rho = +1.000`) & `Chem Dyads [0.936, 0.989, 0.995]` (`rho = +1.000`) vs flat `SBS5` (`rho = -0.400, p = 0.600`). | `results/pass18_biology_dev.json` (`sbs17b_analysis`) |
| **58** | `[BLOCKING]` | **`Q2` & Compartments:** `3'SS/5'SS`, `XR-seq` opposite polarity, and `"mirrors cleanly"` remain withdrawn; `Q2` gated on bootstrap CI width (`<= 40 bp`), giving `0.000` false identifiability on `200`-rep stranded null; `Chem vs MNase` compartments tested with `999` circular shifts `>= 5 Mb` using exact average-rank ties (`scipy.stats.rankdata`) + `5-Mb` block-bootstrap 95% CIs: all 4 differences pass `p_circ_shift_diff <= 0.001` (`block_gc +0.1154 [0.103, 0.128]`, `near_tss +0.0488 [0.036, 0.062]`, `exonic +0.0400 [0.027, 0.053]`, `ctcf_bound +0.0433 [0.032, 0.055]`). | `results/pass18_biology_dev.json` (`xrseq_and_compartments`) |
| **59** | `[WORDING]` | Pass 16 waiver record in `AUDIT_LOG.md`; Pass 18 plots (`fig_pass18_calibration_grid.png`, `fig_pass18_biology_and_stage2c.png`) free of raw underscores, overlapping labels, hard-coded stars, and uncalibrated Lorenz panels; `stage_extra_dev_datasets.py` comment reconciled; `AUDIT_STATE.md` review scope clarified. | `plot_pass18_summary.py`, PNGs, `AUDIT_STATE.md` |

---

## 2. Stage 2C Unsupervised Subcomponent Clustering (`cluster.rs`, `stage2c_cluster_dev.json`)

Implemented sovereign full-covariance heteroscedastic Extreme Deconvolution (`ECM`, Bovy, Hogg & Roweis 2011) in [`cluster.rs`](../../rust/corduroy-core/src/cluster.rs) with Empirical-Bayes shrunk $d \times d$ sub-block sampling covariances (`nu0 = 20`), Mahalanobis Cochran $Q$ test, full-covariance `K=1` parametric bootstrap LRT, split-half replication gate (`ARI >= 0.25` & `cross_half_delta_ll > 0`), configurable domain scale (default `domain_bp = 500_000`, `50-kb` even/odd sub-blocks, GC-quadratic residualized), and Level 3 `10`-fold spatial CV symmetric NNLS (`shifts = [0, 20, 35, 50, 70]`).

- **Methodological Diagnostic Recorded on `DEV`:** An initial diagonal-covariance `100-kb` draft produced spurious `k_bic = 2/3` (`dLL = +55..+230, ARI ~ 0.00`) because `q_incoh_adj` is quadratic in `Z_ev` (`Cov(rot_re, q_incoh_adj) = 2 * mu_re * Var(rot_re) != 0`), and small-df raw block variances inflated null `CONTINUOUS_HETEROGENEITY` (`20/20` on null domains), while `100-kb` `domain_50dyad_50null` sat near its Bayes ARI ceiling (`0.187`, power `0.10`). Upgrading to full $d \times d$ covariance + Empirical-Bayes shrinkage (`nu0 = 20`) + `500-kb` domains eliminated every fake split while keeping `Peak VmHWM = 11.99 GB`:
  - **`20`-rep Calibration Nulls:** `pure_random_null` (`donors_fp = 0.00` [non-unimodal `0.15`], `domains_fp = 0.00` [non-unimodal `0.20`]); `uniform_gse296340_null` (`donors_fp = 0.00` [non-unimodal `0.05`], `domains_fp = 0.00` [non-unimodal `0.00`]).
  - **`10`-rep Planted Binary-Mixture Oracles:** `donor_50dyad_50null` (`power = 1.00, ARI = 1.00`), `donor_50ph0_50ph180` (`1.00, ARI = 1.00`), `domain_50dyad_50null` (`1.00, ARI = 0.422`), `domain_50ph0_50ph180` (`1.00, ARI = 0.971`).
  - **Real `DEV` Discovery (`19` L1 Donor Cohorts + `16` L2 Domain Arms):** **All cohorts and domain arms select `k_sel = 1` (`k_bic = 1`)** — detecting **continuous heterogeneity without discrete bimodal subtypes** in `SBS17a/b`, `SBS1`, `Chem_Dyad`, `MNase_Dyad`, `PFV_WT` (`M_qual = 284/2508`), `XRseq_CSB/WT`, and clean `UNIMODAL_HOMOGENEOUS` in `SBS7a`, `SBS5`, `HIV1_293T`, `UV_CPD_Cell`, `cfDNA`, `XRseq_XPC`, and `PROseq`.
  - **Level 3 `10`-Fold Spatial CV NNLS (`stage2c_cluster_dev.json`):** `GSE296340_Chem_Dyad` (`CV R2 gc = 0.802, incoh = 0.775`, `w_gc[0] = 0.87`), `SBS17b` (`incoh = 0.873`), `GSE36979_MNase_Dyad` (`incoh = 0.284`), `PROseq_HS30_Elongating` (`incoh = 0.125`). *(Zero discrete subgroup overclaims!)*

---

## 3. Fresh Internal Code & Data Integrity Review (`bd7acc3a`) & Post-Edit Tests

1. **Internal Reviewer (`bd7acc3a`, `Pass 18 Code and Data Integrity Reviewer`) Fixes Applied Before Freeze (`193e6a9`):**
   - Fixed duplicate symmetric design columns (`[-70..-20, 0, +20..+70]` -> `[0, 20, 35, 50, 70]`) in `_level3_nnls_ensemble` (`run_stage2c_cluster_dev.py`).
   - Fixed `{0, 1}` tie-breaking bug (`argsort(argsort)` -> `scipy.stats.rankdata(..., method="average")`) in `_circular_shift_compartments` (`run_pass18_biology_dev.py`).
   - Added trailing E-step recomputation when `!converged`, lowered Cholesky minimum pivot thresholds for tiny-variance features, and added singular pivot guard in `residualize_gc_quadratic` (`cluster.rs`).
   - Removed 2 copy-pasted duplicate `cluster_donors`/`cluster_domains` methods in `corduroy/__init__.py` and added PyO3 length/parameter validation in `rust/corduroy-py/src/lib.rs`.
   - Added explicit `HG38_DEV_SET` guard in `verify_step1_stats_dev.py` and explicit tier lookup in `plot_pass18_summary.py`.
2. **Post-Final-Edit Verifications on Commit `193e6a9`:**
   - `cargo test --manifest-path rust/Cargo.toml --release`: **0 warnings, 12/12 passed** (`cluster_tests`: 2, `core_tests`: 7, `decompose_tests`: 1, `translational_tests`: 2).
   - `python -m unittest discover -s tests -v`: **25/25 passed** (`12.217s`, `0` failed, `0` skipped).
   - `python -O -m unittest tests/test_corduroy_lock.py -v`: **2/2 passed** (`0.001s`).
   - Regenerated & verified `pass18_biology_dev.json` (`204.5s`, `VmHWM = 12.02 GB`) and `stage2c_cluster_dev.json` (`402.0s`, `VmHWM = 11.99 GB`) plus both PNGs cleanly after all reviewer fixes.

---

## 4. Claims-to-Artifacts Ledger & Mandatory Stipulation-S1 Plots (`O.J.R. Rule 11`)

> **Visual Inspection Request (`O.J.R. Rule 11`):** Both Claude Fable and O.J.R. are requested to inspect the two Pass 18 diagnostic PNGs below alongside the JSONs before clearing `VAL_DEV` pre-registration.

| Claim / Suite | Regenerating Script | Verified Output JSON | Diagnostic Plot (`O.J.R. Rule 11`) |
|---|---|---|---|
| **Core `Q1`/`Q2`/`Q4` & Stage 2B Sanity Gates** | `investigations/structural_decomposition/verify_step1_stats_dev.py` | `results/verify_step1_stats_dev.json` | — |
| **Steers 51–52: `Q1`/`Q2`/`Q4` Null Grids, `51e` Motif Oracle, `p_coh` ROC, `compare_pair`, SHL + Jitter** | `investigations/structural_decomposition/run_pass18_cal_q1_q4_dev.py` | `results/pass18_cal_q1_q4_dev.json` (`33.3 min`, `11.98 GB`) | [`fig_pass18_calibration_grid.png`](../../investigations/structural_decomposition/fig_pass18_calibration_grid.png) (Panels A, C) |
| **Steers 53–54: Stage 2B Null Grid, 6-Arm Twin-Nulls, MDE Ladder, `54c` Dilution/Jitter/Opposite-Phase** | `investigations/structural_decomposition/run_pass18_cal_s2b_dev.py` | `results/pass18_cal_s2b_dev.json` (`31.8 min`, `11.98 GB`) | [`fig_pass18_calibration_grid.png`](../../investigations/structural_decomposition/fig_pass18_calibration_grid.png) (Panels A, B) |
| **Steers 54–58: `eG4` Withdrawal, `PRO-seq`, `SBS17b`, `XR-seq` & `Chem vs MNase` Compartments, Paired Controls** | `investigations/structural_decomposition/run_pass18_biology_dev.py` | `results/pass18_biology_dev.json` (`204.5s`, `12.02 GB`) | [`fig_pass18_biology_and_stage2c.png`](../../investigations/structural_decomposition/fig_pass18_biology_and_stage2c.png) (Panels A–C) |
| **Stage 2C Full-Cov GMM Nulls, 4 Planted Oracles (`500-kb`), L1/L2 Discovery & L3 Spatial CV NNLS** | `investigations/unsupervised_clustering/run_stage2c_cluster_dev.py` | `results/stage2c_cluster_dev.json` (`402.0s`, `11.99 GB`) | [`fig_pass18_calibration_grid.png`](../../investigations/structural_decomposition/fig_pass18_calibration_grid.png) (D), [`fig_pass18_biology_and_stage2c.png`](../../investigations/structural_decomposition/fig_pass18_biology_and_stage2c.png) (D) |

---

## 5. Honest Caveats Flagged Upfront

1. **Stage 2C `pure_random_null` `domains_false_cont_rate = 0.20` (`4/20`):** Under uniform random draws across `500-kb` domains, `CONTINUOUS_HETEROGENEITY` triggers on `4/20` (`p_homogeneity_k1 <= 0.05 && ratio_tau_to_se_k1 > 0.05`), while `REPLICATED_SUBGROUPS` holds `0.00` (`0/20`) on both `pure_random_null` and `uniform_gse296340_null` (`0.00` non-unimodal on `uniform_gse296340_null` domains!). Thus Stage 2C subgroup discovery (`k >= 2`) is strictly conservative, while `CONTINUOUS_HETEROGENEITY` on sparse domain sets (`<10` sub-blocks) should be interpreted alongside L1/Stage 2B donor $I^2$.
2. **`eG4` Honest Withdrawal & `PRO-seq` Scope:** `eG4 vs Inactive_PQS` (`Steer 56`) is genuinely null once pre-thinned, canonical `<= 32 bp`, and length/GC-matched (`mr=18/20`). `PRO-seq` Elongating vs. Paused (`Steer 55`) remains low-power at matched N (`downsampled pCoh_z = +1.61 / +1.67`) and calls `CORE_ENRICHED_COMPOSITIONAL_ONLY` at the `0.02` floor; proposed for `VAL_DEV` solely as an exploratory continuity check, not a headline genomic eviction/pausing claim.
3. **`run_pass18_biology_dev.py` Peak RAM (`12.02 GB`):** Just at the `12.0 GB` local ceiling (`run_stage2c_cluster_dev.py` = `11.99 GB`); `VAL_DEV` runs will request EC2 Spot or split chrom/arm batches.
4. **`cfDNA` L3 NNLS `INSUFFICIENT_FOLDS`:** Existing staged `cfDNA_IH02` lies on a subset of DEV autosomes so fewer than 5 of 10 `10-Mb` modulus folds met `>= 100` matched pairs.

---

## 6. Copy-Paste Prompt for Claude Fable (`Pass 18 DEV Audit`)

```text
AUDIT (Pass 18 — Corduroy Stage 1–2C DEV Freeze, commit 193e6a9): Please audit docs/audit/HANDOFF_AUDIT_18.md, AUDIT_STATE.md, LAB_NOTEBOOK.md (Entry 16), rust/corduroy-core/src/{matching,translational,decompose,cluster}.rs, and the 2 PNG plots (fig_pass18_calibration_grid.png, fig_pass18_biology_and_stage2c.png).
Focus on: (1) resolution of Pass 17 Steers 50–59 [BLOCKING]/[WORDING] against pass18_cal_q1_q4_dev.json, pass18_cal_s2b_dev.json, and pass18_biology_dev.json, (2) Stage 2C full-covariance Extreme Deconvolution & 500-kb domain clustering (stage2c_cluster_dev.json), (3) Stage 1 parity / seal enforcement (splits/CORDUROY_DEV_LOCK.json, test_corduroy_lock.py), and (4) which DEV hypotheses clear Pass 18 for formal VAL_DEV pre-registration.
Log your Pass 18 verdict and any remaining [BLOCKING] or [WORDING] steers in docs/audit/AUDIT_LOG.md; note zero VAL_DEV or VAULT_FINAL reads have occurred.
```
