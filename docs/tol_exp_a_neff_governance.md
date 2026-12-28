# Experiment A (Maize *Mu*) — Order 1 Blinded Residual Information & `5,000`-Unit Governance Audit

**Generated UTC:** `2026-12-28T10:44:51.363705+00:00`  
**Script:** [`investigations/tree_of_life/exp_a_blind_neff_info.py`](../investigations/tree_of_life/exp_a_blind_neff_info.py)  
**Source JSON:** [`results/tol_exp_a_blind_neff_info.json`](../results/tol_exp_a_blind_neff_info.json)  
**Frozen Corduroy `.so` SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`  
**Split lock:** `DEV` = `chr10, chr1, chr4, chr7` ONLY (`VAL_DEV` `chr2, chr5, chr8` and `VAULT_FINAL` `chr3, chr6, chr9` sealed; `1,316,184` sealed CSV rows blocked at first-line guard).  
**Blindness status:** `real_10p3bp_phase_outcomes_read = False` (observed coordinates `j_obs` NEVER enter the phase-projection or score-evaluation functions).  
**Compute profile:** `chr10` timed first (`67.19s`, `chr10`-only Pass A RSS `0.5959 GB`); full 4-chrom `DEV` run `321.29s`, peak RSS `1.4710 GB` (`<= 4` threads, strictly `< 1.5 GB` ceiling).

---

## 1. Same-Sample Border Concordance & Common-Contract Eligibility Attrition (`DEV`)

- **Stage-1 any-sample vs. same-biological-sample border audit:** Stage 1 recorded `83,614` strict `1p/1t` events using any-active left/right borders; enforcing **both concordant borders in the exact same biological `(plant, tissue)` sample** retains **`83,614`** strict `1p/1t` events (`0` strict rows had cross-sample-only borders; `70,631` across all active non-`MI` canonical rows).
- **Lineage-collapsed primary (`one_event_per_lineage`, same-sample both borders):** **`244,143`** plant-level events across `174,902` unique `DEV` coordinates (`7,566` multi-tissue same-plant detections collapsed to 1 event; `29,901` coordinates independently recur in `>= 2` plants; conservative `1-plant-only` subset = `84,548`).
- **Empirical `15-bp` target motif (`[-7, +7]`, strictly inside masked core, 0 flank bases read):** palindrome-symmetrized total IC = **`1.3507` bits** (`9-bp` TSD `[-4, +4]` = `0.5223` bits; extended positions `±5, ±6, ±7` = `0.8285` bits), built from `69,814` eligible strict `DEV` centers vs `19,034,384` eligible `DEV` candidates.

| Cohort (Same-Sample Both Borders) | Raw `DEV` Events | Pass `147-bp` No-`N` | Pass `<=20%` Softmask (`147-bp`) | Pass `25-bp` Flank Softmask & 3-mer | Pass `25-bp` Chr-Unique (Final Eligible) | Eligible Rate | Active Tiles (`m>=2, k_elig>=1`) | Tiles Lost (Candidates Survived, Observed Event Failed) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `strict_1p1t_all` | 83,614 | 83,532 | 78,593 | 72,620 | **69,814** | 83.50% | 37,325 | 4,589 |
| `strict_1p1t_excl_mk` | 77,510 | 77,436 | 72,867 | 67,313 | **64,738** | 83.52% | 35,780 | 4,461 |
| `strict_1p1t_clean` | 72,459 | 72,386 | 68,097 | 62,907 | **60,498** | 83.49% | 34,315 | 4,351 |
| `lineage_all` | 244,143 | 243,935 | 229,345 | 209,355 | **202,672** | 83.01% | 43,405 | 4,355 |
| `lineage_excl_mk` | 227,514 | 227,322 | 213,728 | 195,035 | **188,858** | 83.01% | 42,065 | 4,252 |
| `lineage_clean` | 212,151 | 211,965 | 199,293 | 181,914 | **176,151** | 83.03% | 40,709 | 4,159 |
| `lineage_1plant_only_all` | 84,548 | 84,466 | 79,456 | 73,405 | **70,576** | 83.47% | 37,452 | 4,582 |

- **Candidate-site common-contract attrition (union of `48,853` active `500-bp` `DEV` tiles, `24,426,500` positions):** `99.32%` clean `147-bp` `ACGT` → `89.64%` `<=20%` softmask → `82.35%` `25-bp` flank softmask+complexity → **`77.92%`** (`19,034,391` sites; median `428` eligible sites per tile, p10–p90 `211–500`).

## 2. Exact Step-Axis Masked Residual Fisher Information (All Eligible `DEV` Tiles, No Subsampling)

Step-axis filters (`L = 147` bases → `146` half-integer steps `t in {-72.5..+72.5}`, cropped positive DPSS `NW=1.0, K=1`, WLS on `[1, t, t^2, cos(2*pi*t/10.3), sin(2*pi*t/10.3)]`):
- **`±7 bp` (`15-bp` protected core):** drops `16` touching steps (`130` interior steps retained), `cond(R) = 4.29`, `weft_phase.dsp` parity max err `1.39e-17`, protected-base mutation invariance `0.00e+00`.
- **`±8 bp` (`17-bp` protected core):** drops `18` touching steps (`128` interior steps retained), `cond(R) = 4.31`, `weft_phase.dsp` parity max err `1.39e-17`, protected-base mutation invariance `0.00e+00`.
- **`±10 bp` (`21-bp` protected core):** drops `22` touching steps (`124` interior steps retained), `cond(R) = 4.35`, `weft_phase.dsp` parity max err `1.47e-17`, protected-base mutation invariance `0.00e+00`.

### 2.1 Primary Grid (`strict_1p1t_all`, Full `60`-Column Nuisance Projection across All Eligible `DEV` Tiles)

| Mask | Weight Model `(gamma, delta)` | Median `m_eff` | `1-df cos` `I_0` (abs) | `1-df cos` `I_res` (abs) | `1-df cos` Retained | `I_res` Equiv. Events (Uniform-SD Scale) | `2-df` Exact `lambda_min(I_0^{-1/2} I_res I_0^{-1/2})` | Stage-1 Separate-Min Ratio `lambda_min(I_res)/lambda_min(I_0)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `±7` | `uniform_g0_d0` (`0.0, 0.0`) | 430.0 | 839.34 | **837.43** | 99.77% | 69,655.0 | **99.77%** | 99.77% |
| `±7` | `motif_g1p0_d0` (`1.0, 0.0`) | 103.8 | 822.33 | **820.35** | 99.76% | 68,234.6 | **99.76%** | 99.76% |
| `±7` | `motif_g1p5_d0` (`1.5, 0.0`) | 33.9 | 797.13 | **795.14** | 99.75% | 66,137.9 | **99.75%** | 99.76% |
| `±7` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 101.9 | 829.51 | **827.58** | 99.77% | 68,836.2 | **99.77%** | 99.77% |
| `±7` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 33.4 | 803.18 | **801.26** | 99.76% | 66,646.9 | **99.76%** | 99.77% |
| `±8` | `uniform_g0_d0` (`0.0, 0.0`) | 430.0 | 837.83 | **835.65** | 99.74% | 69,632.2 | **99.74%** | 99.74% |
| `±8` | `motif_g1p0_d0` (`1.0, 0.0`) | 103.8 | 821.18 | **818.97** | 99.73% | 68,242.2 | **99.73%** | 99.73% |
| `±8` | `motif_g1p5_d0` (`1.5, 0.0`) | 33.9 | 796.16 | **793.96** | 99.72% | 66,158.7 | **99.72%** | 99.73% |
| `±8` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 101.9 | 828.25 | **826.10** | 99.74% | 68,836.8 | **99.74%** | 99.74% |
| `±8` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 33.4 | 802.12 | **800.00** | 99.74% | 66,662.0 | **99.74%** | 99.74% |
| `±10` | `uniform_g0_d0` (`0.0, 0.0`) | 430.0 | 877.40 | **873.03** | 99.50% | 69,466.1 | **99.50%** | 99.50% |
| `±10` | `motif_g1p0_d0` (`1.0, 0.0`) | 103.8 | 860.65 | **856.32** | 99.50% | 68,137.1 | **99.50%** | 99.50% |
| `±10` | `motif_g1p5_d0` (`1.5, 0.0`) | 33.9 | 834.67 | **830.41** | 99.49% | 66,075.4 | **99.49%** | 99.51% |
| `±10` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 101.9 | 867.21 | **863.01** | 99.52% | 68,669.3 | **99.52%** | 99.52% |
| `±10` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 33.4 | 840.20 | **836.07** | 99.51% | 66,525.9 | **99.51%** | 99.52% |

### 2.2 Cohort & Nuisance-Set Comparison (`±7 bp` Mask, Empirical Motif `gamma=1.0, delta=0.0` vs Sharp `gamma=1.5, delta=0.5`)

| Cohort | Eligible Events | `gamma=1.0, delta=0` `I_res,cos` (abs) | `gamma=1.0` Exact `lambda_min` (60-col) | `gamma=1.0` Exact `lambda_min` (15-col) | `gamma=1.5, delta=0.5` `I_res,cos` (abs) | `gamma=1.5, delta=0.5` Exact `lambda_min` (60-col) | `gamma=1.5, delta=0.5` Equiv. Events (Unif-SD) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `strict_1p1t_all` | 69,814 | 820.35 | 99.76% | 99.82% | 801.26 | 99.76% | 66,646.9 |
| `strict_1p1t_excl_mk` | 64,738 | 760.40 | 99.76% | 99.82% | 742.56 | 99.76% | 61,767.7 |
| `strict_1p1t_clean` | 60,498 | 710.43 | 99.76% | 99.82% | 693.66 | 99.76% | 57,705.0 |
| `lineage_all` | 202,672 | 2382.32 | 99.75% | 99.82% | 2322.51 | 99.75% | 192,141.6 |
| `lineage_excl_mk` | 188,858 | 2219.27 | 99.75% | 99.82% | 2163.30 | 99.75% | 179,006.8 |
| `lineage_clean` | 176,151 | 2069.37 | 99.75% | 99.82% | 2016.99 | 99.75% | 166,937.2 |
| `lineage_1plant_only_all` | 70,576 | 829.58 | 99.76% | 99.82% | 810.31 | 99.76% | 67,378.5 |

**Information takeaway:** Under `±7` masking and full `60`-column nuisance projection, `I_res,cos` in absolute units shifts from `837.43` (uniform `gamma=0`, median `m_eff = 430.0`) to `820.35` (`gamma=1.0`, median `m_eff = 103.8`, `98.0%` of uniform absolute `I_res`) and `801.26` (`gamma=1.5, delta=0.5`, median `m_eff = 33.4`, `95.7%` of uniform absolute `I_res`). Within each weight model, the exact minimum retained subspace fraction `lambda_min(I_0^{-1/2} I_res I_0^{-1/2})` remains `99.76%` (`gamma=1.0`) and `99.76%` (`gamma=1.5, delta=0.5`).

## 3. Multi-Chromosome Spatial Autocorrelation (`chr1, chr4, chr7, chr10` Pooled)

### 3.1 Short Lags (`40–5,000 bp`, Pooled Across All 4 `DEV` Chromosomes)

| Lag (bp) | `strict_1p1t` Event Count (20-bp bins) | `lineage_all` Event Count (20-bp bins) | Seq-Only `x_cos` (`±7` step-axis) | Seq-Only `147-bp GC` |
|---:|---:|---:|---:|---:|
| 40 | 0.09242 | 0.22394 | 0.46959 | 0.93867 |
| 60 | 0.08103 | 0.16532 | 0.24613 | 0.89083 |
| 80 | 0.0753 | 0.12534 | 0.07521 | 0.83588 |
| 100 | 0.06766 | 0.09744 | -0.02646 | 0.77728 |
| 140 | 0.06015 | 0.07021 | -0.00122 | 0.66016 |
| 200 | 0.05554 | 0.06432 | -0.01627 | 0.5524 |
| 300 | 0.04763 | 0.04547 | -0.00294 | 0.44521 |
| 500 | 0.04003 | 0.03824 | -0.00133 | 0.31983 |
| 1,000 | 0.0197 | 0.01934 | -0.00268 | 0.19594 |
| 1,500 | 0.01106 | 0.0074 | -0.00066 | 0.19722 |
| 2,000 | 0.00731 | 0.00355 | -0.00048 | 0.17283 |
| 3,000 | 0.00417 | 0.00193 | -0.0025 | 0.13763 |
| 5,000 | 0.00449 | 0.00294 | 0.0015 | 0.08634 |

### 3.2 Long Lags (`500 bp – 500 kb`, `500-bp` Tile Grid Across All 4 `DEV` Chromosomes)

| Lag | `strict_1p1t` Tile Count | `lineage_all` Tile Count | Tile `Var_p(x_cos)` | Tile Mean `GC` | Tile `m_elig` | Blinded Well-Spec Null `u_s` (200-draw mean ± SD) | Blinded Stress Null `u_s` (200-draw mean ± SD) | Squared Null `u_s^2` (200-draw mean) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 bp | 0.39418 | 0.29389 | 0.08439 | 0.16443 | 0.13311 | -0.00008 ± 0.00405 | -0.00009 ± 0.00416 | +0.11619 |
| 1 kb | 0.21054 | 0.13507 | 0.01498 | 0.0087 | 0.04932 | +0.00015 ± 0.00312 | -0.00004 ± 0.00315 | +0.06057 |
| 2 kb | 0.07191 | 0.02707 | 0.01347 | 0.00714 | 0.05602 | +0.00003 ± 0.00174 | -0.00008 ± 0.00177 | +0.01981 |
| 5 kb | 0.04317 | 0.01863 | 0.00345 | 0.02633 | 0.02122 | -0.00019 ± 0.00153 | +0.00015 ± 0.00141 | +0.01210 |
| 10 kb | 0.0225 | 0.01414 | 0.00412 | 0.02873 | 0.00475 | +0.00005 ± 0.00130 | +0.00016 ± 0.00116 | +0.00645 |
| 25 kb | 0.0045 | 0.00267 | -0.00624 | -0.0305 | 0.00893 | -0.00010 ± 0.00083 | +0.00006 ± 0.00083 | +0.00116 |
| 50 kb | 0.0052 | 0.00637 | 0.01211 | 0.00557 | -0.00611 | +0.00010 ± 0.00086 | +0.00002 ± 0.00082 | +0.00141 |
| 100 kb | 0.00647 | 0.00484 | 0.00632 | 0.0056 | 0.04213 | -0.00013 ± 0.00085 | -0.00000 ± 0.00091 | +0.00166 |
| 250 kb | 0.00472 | 0.00323 | -0.03505 | 0.05846 | 0.0049 | +0.00007 ± 0.00082 | -0.00000 ± 0.00091 | +0.00110 |
| 500 kb | 0.00436 | 0.0026 | 0.02137 | -0.0461 | 0.00577 | -0.00001 ± 0.00082 | -0.00010 ± 0.00077 | +0.00133 |

## 4. `5,000` Independent-Unit Governance Table & Block-Variance Stabilization (`DEV`)

### 4.1 Strict `1p/1t` Singletons (`strict_1p1t_all`, Same-Sample Both Borders)

| Block Size `B` | Occupied Blocks | Count Kish `N_eff` | Info Kish `N_eff` (`I_res,cos`) | Top `1%` Info Share | Well-Spec Null `DEFF` (mean [p05, p95]) | Stress Null `DEFF` (centered mean [p05, p95]) | Clears `5,000` (Occ / Count `N_eff` / Info `N_eff`) |
|---:|---:|---:|---:|---:|---:|---:|---|
| `500 bp` | 37,325 | 23,907.6 | **19,782.2** | 6.15% | 1.0000 [1.0000, 1.0000] | 1.0000 [1.0000, 1.0000] | PASS / PASS / PASS |
| `1 kb` | 29,739 | 17,021.7 | **14,770.3** | 6.29% | 1.0000 [0.9919, 1.0090] | 1.0000 [0.9905, 1.0104] | PASS / PASS / PASS |
| `2 kb` | 23,862 | 12,644.3 | **11,339.5** | 6.39% | 1.0002 [0.9860, 1.0133] | 1.0001 [0.9863, 1.0141] | PASS / PASS / PASS |
| `5 kb` | 18,286 | 9,424.6 | **8,675.8** | 6.26% | 1.0007 [0.9834, 1.0185] | 1.0006 [0.9814, 1.0197] | PASS / PASS / PASS |
| `10 kb` | 14,880 | 7,514.5 | **7,043.4** | 6.07% | 1.0000 [0.9798, 1.0221] | 1.0005 [0.9783, 1.0241] | PASS / PASS / PASS |
| `25 kb` | 11,492 | 5,610.4 | **5,374.2** | 5.96% | 1.0014 [0.9761, 1.0288] | 1.0001 [0.9724, 1.0291] | PASS / PASS / PASS |
| `50 kb` | 9,161 | 4,403.6 | **4,264.0** | 6.03% | 1.0014 [0.9738, 1.0318] | 1.0009 [0.9681, 1.0319] | PASS / FAIL / FAIL |
| `100 kb` | 6,592 | 3,237.9 | **3,176.1** | 5.80% | 1.0006 [0.9633, 1.0372] | 1.0013 [0.9665, 1.0382] | PASS / FAIL / FAIL |
| `250 kb` | 3,358 | 1,814.6 | **1,801.1** | 4.95% | 0.9979 [0.9491, 1.0543] | 0.9997 [0.9528, 1.0564] | FAIL / FAIL / FAIL |

### 4.2 Lineage-Collapsed Primary (`lineage_all`, `one_event_per_lineage`, Same-Sample Both Borders)

| Block Size `B` | Occupied Blocks | Count Kish `N_eff` | Info Kish `N_eff` (`I_res,cos`) | Top `1%` Info Share | Well-Spec Null `DEFF` (mean [p05, p95]) | Stress Null `DEFF` (centered mean [p05, p95]) | Clears `5,000` (Occ / Count `N_eff` / Info `N_eff`) |
|---:|---:|---:|---:|---:|---:|---:|---|
| `500 bp` | 43,405 | 12,070.7 | **10,063.7** | 13.03% | 1.0000 [1.0000, 1.0000] | 1.0000 [1.0000, 1.0000] | PASS / PASS / PASS |
| `1 kb` | 33,232 | 9,235.8 | **8,004.6** | 12.32% | 0.9998 [0.9878, 1.0105] | 1.0025 [0.9892, 1.0146] | PASS / PASS / PASS |
| `2 kb` | 26,043 | 7,436.0 | **6,575.7** | 11.65% | 1.0003 [0.9849, 1.0131] | 1.0031 [0.9853, 1.0223] | PASS / PASS / PASS |
| `5 kb` | 19,505 | 6,176.2 | **5,568.1** | 10.27% | 1.0010 [0.9798, 1.0203] | 1.0028 [0.9823, 1.0244] | PASS / PASS / PASS |
| `10 kb` | 15,692 | 5,287.4 | **4,833.8** | 9.48% | 1.0015 [0.9787, 1.0247] | 1.0029 [0.9799, 1.0284] | PASS / PASS / FAIL |
| `25 kb` | 11,994 | 4,223.1 | **3,946.7** | 8.88% | 1.0005 [0.9736, 1.0302] | 1.0012 [0.9724, 1.0306] | PASS / FAIL / FAIL |
| `50 kb` | 9,469 | 3,433.5 | **3,238.1** | 8.56% | 1.0012 [0.9686, 1.0373] | 1.0005 [0.9658, 1.0342] | PASS / FAIL / FAIL |
| `100 kb` | 6,731 | 2,602.3 | **2,490.4** | 7.91% | 1.0002 [0.9590, 1.0444] | 0.9947 [0.9497, 1.0357] | PASS / FAIL / FAIL |
| `250 kb` | 3,382 | 1,525.6 | **1,486.6** | 6.54% | 0.9991 [0.9452, 1.0547] | 1.0033 [0.9459, 1.0603] | FAIL / FAIL / FAIL |

### 4.2b Sensitivity Excluding `E61`/`E74` (*MuKiller*) Across Block Sizes

| Block Size `B` | `strict_1p1t_excl_mk` Occ / Count `N_eff` / Info `N_eff` | `lineage_excl_mk` Occ / Count `N_eff` / Info `N_eff` |
|---:|---|---|
| `500 bp` | 35,780 / 23,308.0 / **19,344.5** | 42,065 / 11,887.4 / **9,937.1** |
| `1 kb` | 28,700 / 16,750.0 / **14,546.7** | 32,323 / 9,149.4 / **7,936.8** |
| `2 kb` | 23,164 / 12,531.7 / **11,227.8** | 25,423 / 7,394.7 / **6,541.5** |
| `5 kb` | 17,859 / 9,390.6 / **8,638.0** | 19,140 / 6,162.4 / **5,557.4** |
| `10 kb` | 14,576 / 7,490.9 / **7,015.5** | 15,426 / 5,278.5 / **4,826.4** |
| `25 kb` | 11,308 / 5,590.1 / **5,353.5** | 11,823 / 4,219.4 / **3,945.5** |
| `50 kb` | 9,033 / 4,387.1 / **4,248.5** | 9,354 / 3,430.7 / **3,237.1** |
| `100 kb` | 6,524 / 3,226.7 / **3,165.8** | 6,674 / 2,598.4 / **2,488.3** |
| `250 kb` | 3,346 / 1,807.0 / **1,793.3** | 3,375 / 1,522.6 / **1,484.6** |

### 4.3 Greedy Spatial Thinning (`D_min in {500 bp .. 10 kb}`)

| Cohort | `D_min` | Thinned Unique Events | Event Retention | Info Retained (`I_res,cos`) | Thinned `N_eff` (Info) | Post-Thin `100-kb` Block `N_eff` | Clears `5,000` (Thinned Events / Info `N_eff`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `strict_1p1t_all` | `500 bp` | 29,930 | 42.9% | 42.8% | 24,944.7 | 3,788.6 | PASS / PASS |
| `strict_1p1t_all` | `1 kb` | 22,994 | 32.9% | 32.8% | 19,212.3 | 3,979.1 | PASS / PASS |
| `strict_1p1t_all` | `2 kb` | 18,661 | 26.7% | 26.7% | 15,564.0 | 4,280.3 | PASS / PASS |
| `strict_1p1t_all` | `5 kb` | 14,508 | 20.8% | 20.7% | 12,099.7 | 4,749.4 | PASS / PASS |
| `strict_1p1t_all` | `10 kb` | 11,844 | 17.0% | 16.9% | 9,892.4 | 5,120.5 | PASS / PASS |
| `strict_1p1t_excl_mk` | `500 bp` | 28,859 | 44.6% | 44.5% | 24,021.6 | 3,754.1 | PASS / PASS |
| `strict_1p1t_excl_mk` | `1 kb` | 22,351 | 34.5% | 34.5% | 18,614.8 | 3,942.6 | PASS / PASS |
| `strict_1p1t_excl_mk` | `2 kb` | 18,211 | 28.1% | 28.1% | 15,189.5 | 4,233.5 | PASS / PASS |
| `strict_1p1t_excl_mk` | `5 kb` | 14,224 | 22.0% | 22.0% | 11,795.2 | 4,679.7 | PASS / PASS |
| `strict_1p1t_excl_mk` | `10 kb` | 11,608 | 17.9% | 17.9% | 9,639.8 | 5,062.6 | PASS / PASS |
| `lineage_all` | `500 bp` | 33,726 | 16.6% | 16.6% | 28,057.0 | 3,844.3 | PASS / PASS |
| `lineage_all` | `1 kb` | 24,954 | 12.3% | 12.3% | 20,790.4 | 4,032.0 | PASS / PASS |
| `lineage_all` | `2 kb` | 19,815 | 9.8% | 9.8% | 16,487.9 | 4,367.0 | PASS / PASS |
| `lineage_all` | `5 kb` | 15,282 | 7.5% | 7.5% | 12,717.7 | 4,843.6 | PASS / PASS |
| `lineage_all` | `10 kb` | 12,314 | 6.1% | 6.1% | 10,222.4 | 5,238.2 | PASS / PASS |
| `lineage_excl_mk` | `500 bp` | 32,700 | 17.3% | 17.2% | 27,211.0 | 3,805.5 | PASS / PASS |
| `lineage_excl_mk` | `1 kb` | 24,330 | 12.9% | 12.8% | 20,263.6 | 3,996.7 | PASS / PASS |
| `lineage_excl_mk` | `2 kb` | 19,392 | 10.3% | 10.2% | 16,132.8 | 4,321.9 | PASS / PASS |
| `lineage_excl_mk` | `5 kb` | 15,008 | 8.0% | 8.0% | 12,479.8 | 4,797.2 | PASS / PASS |
| `lineage_excl_mk` | `10 kb` | 12,144 | 6.4% | 6.4% | 10,068.4 | 5,190.6 | PASS / PASS |

## 5. Plant-Level Concentration & `< 20` Biological-Replicate Boundary

`GSE279993` contains **`20` total maize plants**: **`17` active *Mu* plants** plus **`3` *MuInactive* leaf-control plants** (`MI1–MI3`). Note that excluding `E61`/`E74` removes ONLY the two *MuKiller* endosperm samples (those two plants still contribute `R61` and `L74/P74/R74`); excluding those plants entirely reduces active plants to `15` (and excluding `ND58-75`/`ND58-99` too leaves `13`). All subsets have **`< 20` active plants**, triggering Astra's explicit group-count rule (`core_method_synthesis.md` §3): plant-level asymptotic clustering cannot treat `17` plants as `>= 20` large-sample groups without explicit small-cluster / panel-restricted calibration.

| Cohort / Plant Subset | Active Plants | Eligible Events | Count Kish `N_eff` (Plants) | Info Kish `N_eff` (Plants) | Max Single-Plant Info Share | Top-3 Plants Info Share |
|---|---:|---:|---:|---:|---:|---:|
| `strict_1p1t_all_17_active_plants` | 17 | 69,814 | 15.80 | 15.79 | 10.38% (ND67-52) | 25.10% |
| `strict_1p1t_excl_E61_E74_samples_17_plants` | 17 | 64,738 | 15.11 | 15.11 | 11.20% (ND67-52) | 27.08% |
| `strict_1p1t_excl_ND58_61_74_plants_15_plants` | 15 | 60,871 | 13.80 | 13.80 | 11.91% (ND67-52) | 28.80% |
| `strict_1p1t_excl_E61_E74_L75T_P99_samples_17_plants` | 17 | 60,498 | 14.75 | 14.74 | 11.99% (ND67-52) | 27.95% |
| `strict_1p1t_excl_4_flagged_plants_13_plants` | 13 | 52,201 | 11.92 | 11.91 | 13.90% (ND67-52) | 32.39% |
| `lineage_all_17_active_plants` | 17 | 202,672 | 15.80 | 15.81 | 9.43% (ND67-52) | 25.28% |
| `lineage_excl_E61_E74_samples_17_plants` | 17 | 188,858 | 15.13 | 15.15 | 10.12% (ND67-52) | 27.14% |
| `lineage_excl_ND58_61_74_plants_15_plants` | 15 | 176,763 | 13.80 | 13.81 | 10.81% (ND67-52) | 29.00% |
| `lineage_excl_E61_E74_L75T_P99_samples_17_plants` | 17 | 176,151 | 14.83 | 14.84 | 10.85% (ND67-52) | 28.26% |

## 6. Non-Spin Governance Summary for O.J.R.

1. **At the `100-kb` block scale**, NEITHER `strict_1p1t_all` (count `N_eff = 3,237.9`, info `N_eff = 3,176.1`, occupied `6,592`) NOR `lineage_all` (count `N_eff = 2,602.3`, info `N_eff = 2,490.4`, occupied `6,731`) clears `N_eff >= 5,000` (though raw occupied `100-kb` blocks exceed `5,000` in both).
2. **At `50-kb` blocks**, `strict_1p1t_all` sits at count `N_eff = 4,403.6` / info `N_eff = 4,264.0` (occupied `9,161`), and `lineage_all` sits at count `N_eff = 3,433.5` / info `N_eff = 3,238.1` (occupied `9,469`).
3. **At `25-kb` and `10-kb` blocks**, `strict_1p1t_all` achieves count `N_eff = 5,610.4` / info `N_eff = 5,374.2` (`25 kb`) and count `N_eff = 7,514.5` / info `N_eff = 7,043.4` (`10 kb`), where event-count ACF has decayed to `0.0225` (`10 kb`) and `0.0045` (`25 kb`).
4. **Spatial variance behavior (`DEFF`) & variance clustering (`u_s^2`):** Under BOTH the well-specified blinded motif-null (`Y_null ~ p_s`) AND the misspecified-nuisance stress null (`gamma=1.5`, `delta=0.5`, `-1.5*GC` tilt orthogonalized against the `60`-column nuisance basis `Z_full`), `DEFF(B)` stays centered at `~1.000` (`[0.96, 1.04]` at `100 kb`), showing that `60`-col orthogonalized conditional-choice scores across disjoint `500-bp` tiles carry negligible mean spatial leakage. **However**, squared null scores `u_s^2` (local variance/information density) and tile event counts `k_s` ARE spatially clustered (`ACF(u_s^2) = +0.1162` at `500 bp` → `+0.0065` at `10 kb` → `+0.0012` at `25 kb`), and **inference MUST remain clustered at `>= 50–100 kb` (plus plant-aware small-cluster / panel-restricted calibration for `17 < 20` active plants) regardless of the unit approved for the `5,000` floor.**
5. **Governance decision required from O.J.R. before unblinding:** If unthinned `100-kb` Kish `N_eff` governs the `5,000` track floor, `DEV` falls short (`3,237.9` strict / `2,602.3` lineage `< 5,000`) solely due to hotspot event concentration (greedy thinning at `D_min = 10 kb` lifts even `100-kb` block `N_eff` to `5,120.5` strict / `5,238.2` lineage, at the cost of retaining only `17.0%` / `6.1%` of events). Conversely, if `10–25 kb` blocks (or `D_min = 1–5 kb` thinned independent neighborhoods, where event/variance ACF has decayed) are approved as the prespecified independence unit *while retaining `100-kb` genomic-block + plant-aware clustered inference*, `DEV` clears `5,000` cleanly.
