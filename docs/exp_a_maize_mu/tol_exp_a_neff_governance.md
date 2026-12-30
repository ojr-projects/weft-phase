# Experiment A (Maize *Mu*) — Order 1 Blinded Residual Information & `5,000`-Unit Governance Audit (Unified Genome-Wide `31-mer E4_gw`)

**Generated UTC:** `2026-12-28T17:30:00.320581+00:00`  
**Script:** [`investigations/tree_of_life/exp_a_blind_neff_info.py`](../investigations/tree_of_life/exp_a_blind_neff_info.py)  
**Source JSON:** [`results/tol_exp_a_blind_neff_info.json`](../results/tol_exp_a_blind_neff_info.json)  
**Frozen Corduroy `.so` SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`  
**Eligibility Contract (Steer 153):** Unified genome-wide `31-mer E4_gw` (`genome_wide_w22_v2_all_191_contigs`), read directly from `dev_opportunity_v2/` (`5/5` core `.npz` SHA256 hashes verified against `results/tol_exp_a_blind_opportunity.json`).  
**Split Lock:** `DEV` = `chr10, chr1, chr4, chr7` ONLY (`VAL_DEV` `chr2, chr5, chr8` and `VAULT_FINAL` `chr3, chr6, chr9` sealed; `0` held-out event rows read; `1,316,184` sealed rows skipped during cache construction).  
**Blindness & Mask Disclosure (Steers 156, 159 & 189):** `real_10p3bp_phase_outcomes_read = False`. Raw parsed event arrays (`ev_arr`, etc.) are freed after Pass A, but `elig_positions` retains observed `E4_gw`-eligible coordinates in memory past Pass A for Pass B/downstream eligibility/count indexing and greedy spatial thinning (observed coordinates are NOT deleted after Pass A), while NEVER being passed to `compute_tile_blind_design` or any `10.3 bp` phase-projection / scoring function. Because `exp_a_blind_opportunity.py` previously reported per-offset base composition across `[-15, +15]` (`per_offset_pm15`), **`±10 bp` (`124/146` interior steps)** is adopted as the O.J.R.-authorized primary mask alongside `±7`, `±8`, and **`±15 bp` (`114/146` steps, zero-inspected outer check)**.  
**Compute Profile:** `chr10` timed first (`58.65s`, `chr10`-only Pass A RSS `0.5046 GB`); full 4-chrom `DEV` run `286.11s`, peak RSS `1.3983 GB` (`<= 4` threads, strictly `< 1.5 GB` ceiling).

---

## 1. Unified Genome-Wide `31-mer E4_gw` Cache Verification & Five-Cohort Contract (Steer 153)

All governance metrics below share the **exact same genome-wide `31-mer E4_gw` eligibility rule** used by Order 4 (`dev_opportunity_v2/`). The old discordant `25-mer` chr-unique Pass A has been removed, and the former `lineage_all` label is explicitly renamed **`bound_C_all`** (`244,143` raw / `217,999` `E4_gw`).

| Verified `dev_opportunity_v2/` Core Cache File | Bytes | SHA256 (Matched to `tol_exp_a_blind_opportunity.json`) |
|---|---:|---|
| `dev_eligibility_chr10.npz` | 2,707,704 | `992e0d5feec3646141a1937e30c627130387fa9e1f978748d82a055a4c54b6a5` |
| `dev_eligibility_chr7.npz` | 3,211,904 | `fc8ee188b9c8aba0aeccbd26fe9bfd9ca34b92c3efd2b16347b400d5a911d1d1` |
| `dev_eligibility_chr4.npz` | 4,657,273 | `f2f8a370754e61768dbdced9911b6507d39a207247b38cdea0f9e9f6f04271f2` |
| `dev_eligibility_chr1.npz` | 5,393,789 | `4d80362bed0d39775a169435f77268d2bbe35f85c306d769fa149853bffe8833` |
| `dev_events_common_contract.npz` | 2,373,509 | `fe421c1f3c484e8407a6e234e62a5d7487e832f24cc7d170f58b1f48ac06c736` |

| Cohort (`E4_gw` Same-Sample Both Borders) | Raw `DEV` Events | `E4_gw` Eligible Events (`m>=2`) | `E4_gw` Rate | Unique `E4_gw` Coords | Shared-Coord Event Frac | `sum(c^2)/sum(c)` Var Multiplier | Active `500-bp` Tiles |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bound_B_primary_ts` | 168,619 | **150,529** | 89.27% | 134,066 | 19.49% | 1.28371 | 44,311 |
| `bound_B_primary_all` | 169,553 | **151,346** | 89.26% | 134,883 | 19.39% | 1.28217 | 44,382 |
| `bound_B_strict` | 152,470 | **136,074** | 89.25% | 126,632 | 13.23% | 1.15274 | 44,118 |
| `singleton_1p1t` | 83,614 | **74,209** | 88.75% | 74,209 | 0.00% | 1.00000 | 38,831 |
| `bound_C_all` | 244,143 | **217,999** | 89.29% | 156,011 | 40.75% | 2.62665 | 44,770 |
| `bound_B_primary_ts_excl_mk` | 156,433 | **139,658** | 89.28% | 125,251 | 18.51% | 1.26274 | 42,911 |
| `bound_B_primary_ts_clean` | 145,601 | **129,955** | 89.25% | 117,455 | 17.40% | 1.24036 | 41,505 |
| `singleton_1p1t_clean` | 72,459 | **64,305** | 88.75% | 64,305 | 0.00% | 1.00000 | 35,757 |

- **Candidate-site space across `44,770` union active `500-bp` `DEV` tiles (`22,385,000` bp):** `19,612,050` genome-wide `E4_gw`-eligible candidate positions (`87.61%`; median `496` per tile, p10–p90 `303–500`).
- **Empirical `21-bp` target motif (`[-10, +10]`, palindrome-symmetrized on `134,066` `bound_B_primary_ts` unique `E4_gw` coords vs `19,612,050` `E4_gw` candidates):** total `[-10, +10]` IC = **`2.0395` bits** (`9-bp` TSD `[-4, +4]` = `0.7286` bits; `±5..±7` = `1.1661` bits; **`±8..±10` shoulder = `0.1448` bits**, max single-position shoulder IC = `0.0320` bits).

## 2. Step-Axis Masks (`±10` Primary), Cross-Mask `r^2` Efficiency (Steer 161), & Residual Fisher Information (Steer 156)

All step-axis cropped-DPSS (`NW=1.0, K=1`) WLS filters on `[1, t, t^2, cos(2*pi*t/10.3), sin(2*pi*t/10.3)]` pass 7 exact invariants (`weft_phase.dsp` parity `< 1e-13`, quadratic null `< 1e-13`, protected-base mutation invariance `< 1e-14`, convolution parity `< 1e-13`):
- **`±7 bp` (`15-bp` protected core, Sensitivity):** drops `16` touching steps (`130/146` interior steps retained), `cond(R) = 4.29`, `weft_phase.dsp` max err `1.39e-17`, mutation invariance `0.00e+00`.
- **`±8 bp` (`17-bp` protected core, Sensitivity):** drops `18` touching steps (`128/146` interior steps retained), `cond(R) = 4.31`, `weft_phase.dsp` max err `1.39e-17`, mutation invariance `0.00e+00`.
- **`±10 bp` (`21-bp` protected core, **PRIMARY (O.J.R. 2026-12-28)**):** drops `22` touching steps (`124/146` interior steps retained), `cond(R) = 4.35`, `weft_phase.dsp` max err `1.47e-17`, mutation invariance `0.00e+00`.
- **`±15 bp` (`31-bp` protected core, **Zero-inspected outer check**):** drops `32` touching steps (`114/146` interior steps retained), `cond(R) = 4.51`, `weft_phase.dsp` max err `1.39e-17`, mutation invariance `0.00e+00`.

### 2.1 Mask-Widening Cost: Within-Tile Cross-Mask `r^2` (Steer 161 — Strictly Separate from Nuisance Retention)

> **Steer 161 distinction:** Within-mask nuisance-projection retention (`lambda_min(I_0^{-1/2} I_res I_0^{-1/2})`, §2.2 below) measures **only** collinearity lost to nuisance terms inside a fixed mask. The **information cost of widening the mask** (`±7 -> ±8 -> ±10 -> ±15`) is measured strictly by the within-tile cross-mask squared correlation `r^2` below across all `44,311` active `E4_gw` `DEV` tiles:

| Mask | Retained Steps | Uniform `cos / sin` `r^2` vs `±7` | Uniform `cos / sin` `r^2` vs `±10` (Primary) | Uniform `cos / sin` `r^2` vs Unmasked `±0` | `bound_B_primary_ts` (`gamma=1.0`) `cos / sin` `r^2` vs `±7` | `bound_B_primary_ts` (`gamma=1.0`) `cos / sin` `r^2` vs `±10` |
|---|---:|---:|---:|---:|---:|---:|
| `±0` | 146 | 0.8008 / 0.8048 | 0.7229 / 0.7445 | 1.0000 / 1.0000 | 0.8188 / 0.8134 | 0.7390 / 0.7546 |
| `±7` | 130 | 1.0000 / 1.0000 | 0.8919 / 0.9477 | 0.8008 / 0.8048 | 1.0000 / 1.0000 | 0.8961 / 0.9489 |
| `±8` | 128 | 0.9942 / 0.9691 | 0.9057 / 0.9927 | 0.7990 / 0.7603 | 0.9943 / 0.9695 | 0.9094 / 0.9930 |
| `±10` | 124 | 0.8919 / 0.9477 | 1.0000 / 1.0000 | 0.7229 / 0.7445 | 0.8961 / 0.9489 | 1.0000 / 1.0000 |
| `±15` | 114 | 0.7515 / 0.7866 | 0.8633 / 0.8273 | 0.6133 / 0.6236 | 0.7560 / 0.7885 | 0.8638 / 0.8282 |

### 2.2 Within-Mask Residual Fisher Information (`bound_B_primary_ts`, Full `78`-Column Nuisance Projection incl. `[-10, +10]` Base Indicators)

Per Steer 156, `_MOTIF_OFFSETS` is expanded to `[-10, +10]` (`63` base indicators + `s_motif^2` + `7` `147-bp` composition/3-mer + `7` `31-bp` flank recoverability = **`78` full nuisance columns**), ensuring `±8..±10` motif shoulder bases are always adjusted when `±7` or `±8` is scored.

| Mask | Weight Model `(gamma, delta)` | Median `m_eff` | `1-df cos` `I_0` (abs) | `1-df cos` `I_res` (abs) | Within-Mask Nuisance Retention (`cos`) | `I_res` Equiv. Events (Unif-SD) | `2-df` Within-Mask `lambda_min` (`78`-col) |
|---|---|---:|---:|---:|---:|---:|---:|
| `±7` | `uniform_g0_d0` (`0.0, 0.0`) | 496.0 | 1803.89 | **1658.96** | 91.97% | 138,435.1 | **91.97%** |
| `±7` | `motif_g1p0_d0` (`1.0, 0.0`) | 62.6 | 1731.22 | **1602.28** | 92.55% | 133,705.0 | **92.55%** |
| `±7` | `motif_g1p5_d0` (`1.5, 0.0`) | 18.3 | 1627.83 | **1510.24** | 92.78% | 126,024.9 | **92.76%** |
| `±7` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 60.7 | 1753.96 | **1622.65** | 92.51% | 135,405.1 | **92.51%** |
| `±7` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 18.0 | 1645.35 | **1525.72** | 92.73% | 127,316.5 | **92.72%** |
| `±8` | `uniform_g0_d0` (`0.0, 0.0`) | 496.0 | 1800.20 | **1680.55** | 93.35% | 140,524.4 | **93.35%** |
| `±8` | `motif_g1p0_d0` (`1.0, 0.0`) | 62.6 | 1729.55 | **1623.15** | 93.85% | 135,724.4 | **93.85%** |
| `±8` | `motif_g1p5_d0` (`1.5, 0.0`) | 18.3 | 1626.99 | **1529.89** | 94.03% | 127,926.4 | **94.03%** |
| `±8` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 60.7 | 1752.28 | **1643.79** | 93.81% | 137,450.3 | **93.81%** |
| `±8` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 18.0 | 1644.45 | **1545.56** | 93.99% | 129,237.1 | **93.99%** |
| `±10` | `uniform_g0_d0` (`0.0, 0.0`) | 496.0 | 1885.13 | **1879.89** | 99.72% | 150,110.8 | **98.09%** |
| `±10` | `motif_g1p0_d0` (`1.0, 0.0`) | 62.6 | 1820.71 | **1815.52** | 99.71% | 144,970.6 | **98.06%** |
| `±10` | `motif_g1p5_d0` (`1.5, 0.0`) | 18.3 | 1715.53 | **1710.61** | 99.71% | 136,593.7 | **98.00%** |
| `±10` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 60.7 | 1843.50 | **1838.38** | 99.72% | 146,796.6 | **98.13%** |
| `±10` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 18.0 | 1732.81 | **1727.96** | 99.72% | 137,978.8 | **98.06%** |
| `±15` | `uniform_g0_d0` (`0.0, 0.0`) | 496.0 | 2034.34 | **2026.48** | 99.61% | 149,947.7 | **99.61%** |
| `±15` | `motif_g1p0_d0` (`1.0, 0.0`) | 62.6 | 1969.68 | **1962.34** | 99.63% | 145,201.8 | **99.63%** |
| `±15` | `motif_g1p5_d0` (`1.5, 0.0`) | 18.3 | 1858.35 | **1851.44** | 99.63% | 136,995.9 | **99.63%** |
| `±15` | `motif_g1p0_d0p5` (`1.0, 0.5`) | 60.7 | 1991.86 | **1984.63** | 99.64% | 146,851.2 | **99.64%** |
| `±15` | `motif_g1p5_d0p5` (`1.5, 0.5`) | 18.0 | 1874.88 | **1868.06** | 99.64% | 138,225.6 | **99.64%** |

### 2.3 All-Cohort Residual Fisher Information Comparison (Primary `±10 bp` Mask, `gamma=1.0, delta=0.0` vs Sharp `gamma=1.5, delta=0.5`)

| Cohort (`E4_gw`) | Eligible Events | `±10` `gamma=1.0` `I_res,cos` (abs) | Within-Mask `lambda_min` (`78`-col) | Within-Mask `lambda_min` (`15`-col) | `±10` `gamma=1.5, delta=0.5` `I_res,cos` (abs) | `±15` `gamma=1.0` `I_res,cos` (abs) | `±7` `gamma=1.0` `I_res,cos` (abs) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bound_B_primary_ts` | 150,529 | **1815.52** | 98.06% | 98.33% | 1727.96 | 1962.34 | 1602.28 |
| `bound_B_primary_all` | 151,346 | **1825.62** | 98.06% | 98.33% | 1737.66 | 1973.24 | 1611.20 |
| `bound_B_strict` | 136,074 | **1643.11** | 98.06% | 98.34% | 1563.57 | 1775.66 | 1450.12 |
| `singleton_1p1t` | 74,209 | **897.32** | 98.04% | 98.33% | 853.88 | 969.07 | 792.01 |
| `bound_C_all` | 217,999 | **2630.48** | 98.08% | 98.35% | 2497.98 | 2840.41 | 2321.05 |
| `bound_B_primary_ts_excl_mk` | 139,658 | **1683.63** | 98.06% | 98.33% | 1602.26 | 1819.74 | 1485.91 |
| `bound_B_primary_ts_clean` | 129,955 | **1566.03** | 98.06% | 98.33% | 1490.12 | 1692.82 | 1382.18 |
| `singleton_1p1t_clean` | 64,305 | **777.09** | 98.05% | 98.33% | 739.27 | 839.23 | 685.96 |

## 3. Multi-Chromosome Spatial Autocorrelation (`chr1, chr4, chr7, chr10` Pooled, `E4_gw`)

### 3.1 Short Lags (`40–5,000 bp`)

| Lag (bp) | `bound_B_primary_ts` Event Count (20-bp bins) | `singleton_1p1t` Event Count (20-bp bins) | `bound_C_all` Event Count (20-bp bins) | Seq-Only `x_cos` (`±10` primary) | Seq-Only `147-bp GC` |
|---:|---:|---:|---:|---:|---:|
| 40 | 0.22407 | 0.09603 | 0.23562 | 0.39221 | 0.93867 |
| 60 | 0.19243 | 0.08653 | 0.17866 | 0.21120 | 0.89083 |
| 80 | 0.16075 | 0.08036 | 0.13626 | 0.05989 | 0.83588 |
| 100 | 0.13507 | 0.07123 | 0.10359 | -0.03779 | 0.77728 |
| 140 | 0.10892 | 0.06380 | 0.07311 | -0.00218 | 0.66016 |
| 200 | 0.09915 | 0.05867 | 0.06662 | -0.01466 | 0.55240 |
| 300 | 0.07844 | 0.04926 | 0.04609 | -0.00230 | 0.44521 |
| 500 | 0.06432 | 0.04164 | 0.03886 | -0.00218 | 0.31983 |
| 1,000 | 0.03151 | 0.02039 | 0.01900 | -0.00184 | 0.19594 |
| 1,500 | 0.01365 | 0.01141 | 0.00721 | -0.00068 | 0.19722 |
| 2,000 | 0.00799 | 0.00762 | 0.00384 | -0.00033 | 0.17283 |
| 3,000 | 0.00474 | 0.00437 | 0.00204 | -0.00229 | 0.13763 |
| 5,000 | 0.00553 | 0.00471 | 0.00280 | 0.00159 | 0.08634 |

### 3.2 Long Lags (`500 bp – 500 kb`, `500-bp` Tile Grid)

| Lag | `bound_B_primary_ts` Tile Count | `singleton_1p1t` Tile Count | `bound_C_all` Tile Count | Tile `Var_p(x_cos ±10)` | Tile Mean `GC` | Tile `m_elig (E4_gw)` | Indep-Tile Code-Check `u_s` (mean ± SD) | Indep-Tile Squared `u_s^2` (mean) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 500 bp | 0.40667 | 0.39948 | 0.29026 | 0.07227 | 0.15884 | 0.16527 | +0.00001 ± 0.00459 | +0.11912 |
| 1 kb | 0.19925 | 0.21192 | 0.13087 | 0.02019 | 0.01459 | 0.08809 | +0.00016 ± 0.00340 | +0.05645 |
| 2 kb | 0.05079 | 0.07264 | 0.02686 | 0.02008 | 0.00201 | 0.06020 | +0.00027 ± 0.00186 | +0.01318 |
| 5 kb | 0.03171 | 0.04336 | 0.01872 | 0.01332 | 0.02283 | 0.00909 | -0.00004 ± 0.00150 | +0.00856 |
| 10 kb | 0.02023 | 0.02302 | 0.01516 | 0.00984 | 0.02542 | -0.00007 | -0.00001 ± 0.00133 | +0.00550 |
| 25 kb | 0.00363 | 0.00437 | 0.00246 | 0.00719 | -0.02299 | -0.00554 | -0.00002 ± 0.00086 | +0.00094 |
| 50 kb | 0.00554 | 0.00501 | 0.00648 | 0.00712 | 0.01309 | 0.02697 | +0.00011 ± 0.00102 | +0.00159 |
| 100 kb | 0.00613 | 0.00585 | 0.00417 | -0.01084 | 0.01085 | -0.02031 | +0.00011 ± 0.00086 | +0.00165 |
| 250 kb | 0.00488 | 0.00479 | 0.00387 | -0.00966 | 0.08568 | -0.00319 | +0.00001 ± 0.00090 | +0.00137 |
| 500 kb | 0.00368 | 0.00457 | 0.00312 | 0.02412 | -0.02607 | 0.03025 | +0.00007 ± 0.00089 | +0.00101 |

## 4. `5,000`-Unit Governance (`E4_gw`), Block Scales, 5-Offset Sensitivity, Dependent-Score Oracle & Thinning

> **Steer 154 Verbatim Shortfall & O.J.R. Ruling (`2026-12-28`):** Under the unified genome-wide `31-mer E4_gw` eligibility rule, **`bound_B_primary_ts` (`150,529`) and `bound_B_primary_all` (`151,346`) count Kish `N_eff` and info Kish `N_eff` fall strictly below `5,000` at `100 kb`, `50 kb`, AND `25 kb`** (across all 5 block offsets). Shorter blocks (`25 kb`, `10 kb`, `5 kb`) are **NOT** claimed to clear the prespecified `5,000`-unit floor. Instead, O.J.R. explicitly issued the following ruling on `2026-12-28`: **5,000-unit floor [WAIVED — O.J.R. 2026-12-28] on demonstrated power under 100-kb block clustering (17 active plants = panel_restricted scope), with D_min = 10 kb greedy thinning retained as a mandatory secondary sensitivity check.**

### 4.1 Primary Endpoint `bound_B_primary_ts` (`150,529` `E4_gw` Events, `±10 bp` Primary Info Weights)

*Note (Steer 157):* The independent-tile `DEFF` columns below are strictly a **score-aggregation code check** (`E[DEFF]=1` by construction because Pass C draws tiles independently) and are **NOT** evidence of genomic independence. See §4.4 for the failing dependent-score oracle.

| Block Size `B` | Occupied Blocks | Count Kish `N_eff` | Uniq-Coord Kish `N_eff` | Info Kish `N_eff` (`±10 I_res,cos`) | Top `1%` Info Share | Code-Check Indep-Tile `DEFF` (Well-Spec, mean [p05, p95]) | Code-Check Indep-Tile `DEFF` (Stress, mean [p05, p95]) | Raw `>= 5,000` (Occ / Count / Info) |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `500 bp` | 44,311 | **19,018.7** | 20,912.3 | **15,732.0** | 8.94% | 1.0000 [1.0000, 1.0000] | 1.0000 [1.0000, 1.0000] | PASS / PASS / PASS |
| `1 kb` | 33,941 | **13,449.1** | 14,572.3 | **11,641.0** | 8.74% | 0.9998 [0.9891, 1.0093] | 0.9986 [0.9882, 1.0090] | PASS / PASS / PASS |
| `2 kb` | 26,621 | **10,093.9** | 10,817.3 | **8,999.7** | 8.73% | 0.9998 [0.9833, 1.0162] | 0.9966 [0.9812, 1.0127] | PASS / PASS / PASS |
| `5 kb` | 19,888 | **7,871.4** | 8,328.5 | **7,168.4** | 8.02% | 1.0003 [0.9811, 1.0185] | 0.9977 [0.9763, 1.0186] | PASS / PASS / PASS |
| `10 kb` | 15,976 | **6,476.3** | 6,793.4 | **6,008.1** | 7.65% | 1.0004 [0.9766, 1.0245] | 0.9961 [0.9717, 1.0227] | PASS / PASS / PASS |
| `25 kb` | 12,200 | **4,969.3** | 5,159.2 | **4,720.8** | 7.47% | 1.0002 [0.9721, 1.0260] | 0.9978 [0.9701, 1.0266] | PASS / FAIL / FAIL |
| `50 kb` | 9,625 | **3,964.1** | 4,093.3 | **3,797.0** | 7.34% | 0.9992 [0.9690, 1.0300] | 0.9967 [0.9640, 1.0280] | PASS / FAIL / FAIL |
| `100 kb` | 6,823 | **2,965.3** | 3,048.0 | **2,876.2** | 6.92% | 0.9998 [0.9667, 1.0371] | 0.9977 [0.9600, 1.0376] | PASS / FAIL / FAIL |
| `250 kb` | 3,404 | **1,704.4** | 1,737.1 | **1,676.7** | 5.63% | 0.9983 [0.9472, 1.0503] | 0.9933 [0.9418, 1.0444] | FAIL / FAIL / FAIL |

### 4.2 All Five `E4_gw` Cohorts Across Block Scales (`500 bp`..`250 kb`, Count Kish `N_eff` / Info Kish `N_eff`)

| Block Size `B` | `bound_B_primary_ts` (`150,529`) | `bound_B_primary_all` (`151,346`) | `bound_B_strict` (`136,074`) | `singleton_1p1t` (`74,209`) | `bound_C_all` (`217,999`) |
|---:|---|---|---|---|---|
| `500 bp` | 19,018.7 / **15,732.0** | 18,999.6 / **15,682.3** | 20,659.0 / **16,997.5** | 24,585.9 / **20,312.4** | 12,289.9 / **10,163.1** |
| `1 kb` | 13,449.1 / **11,641.0** | 13,443.5 / **11,616.0** | 14,441.4 / **12,502.7** | 17,437.5 / **15,128.9** | 9,456.4 / **8,132.4** |
| `2 kb` | 10,093.9 / **8,999.7** | 10,093.4 / **8,987.4** | 10,737.3 / **9,586.2** | 12,929.6 / **11,622.5** | 7,605.1 / **6,683.8** |
| `5 kb` | 7,871.4 / **7,168.4** | 7,873.0 / **7,162.2** | 8,275.5 / **7,558.9** | 9,622.3 / **8,871.4** | 6,341.0 / **5,686.0** |
| `10 kb` | 6,476.3 / **6,008.1** | 6,479.2 / **6,005.7** | 6,753.4 / **6,287.7** | 7,645.3 / **7,183.9** | 5,418.3 / **4,933.1** |
| `25 kb` | 4,969.3 / **4,720.8** | 4,971.7 / **4,720.5** | 5,144.9 / **4,904.1** | 5,691.8 / **5,473.7** | 4,298.9 / **4,018.8** |
| `50 kb` | 3,964.1 / **3,797.0** | 3,966.3 / **3,798.0** | 4,091.8 / **3,935.1** | 4,459.3 / **4,329.8** | 3,485.4 / **3,291.3** |
| `100 kb` | 2,965.3 / **2,876.2** | 2,966.3 / **2,877.1** | 3,051.4 / **2,970.1** | 3,283.8 / **3,222.7** | 2,641.9 / **2,525.8** |
| `250 kb` | 1,704.4 / **1,676.7** | 1,704.5 / **1,677.1** | 1,740.7 / **1,717.3** | 1,835.3 / **1,820.7** | 1,545.5 / **1,500.9** |

### 4.3 Five-Offset Block-Phase Sensitivity (`offset = 0, B/5, 2B/5, 3B/5, 4B/5`, `25 kb`–`250 kb`)

| Cohort (`E4_gw`) | `25 kb` Count `N_eff` (min–max) | `25 kb` Info `N_eff` (min–max) | `50 kb` Count `N_eff` (min–max) | `50 kb` Info `N_eff` (min–max) | `100 kb` Count `N_eff` (min–max) | `100 kb` Info `N_eff` (min–max) |
|---|---|---|---|---|---|---|
| `bound_B_primary_ts` | 4,889.7–4,969.3 | 4,632.2–4,720.8 | 3,943.3–3,985.8 | 3,768.2–3,818.4 | 2,947.7–2,988.9 | 2,856.9–2,893.9 |
| `bound_B_primary_all` | 4,892.1–4,971.7 | 4,632.1–4,720.5 | 3,944.9–3,988.2 | 3,768.8–3,819.1 | 2,949.3–2,990.6 | 2,858.2–2,895.1 |
| `bound_B_strict` | 5,070.6–5,144.9 | 4,819.4–4,904.1 | 4,065.0–4,114.0 | 3,903.1–3,953.5 | 3,026.6–3,066.8 | 2,942.4–2,979.7 |
| `singleton_1p1t` | 5,618.7–5,691.8 | 5,389.1–5,473.7 | 4,438.1–4,491.1 | 4,305.4–4,352.1 | 3,247.9–3,288.7 | 3,189.3–3,224.1 |
| `bound_C_all` | 4,202.1–4,298.9 | 3,909.7–4,018.8 | 3,458.3–3,485.4 | 3,252.6–3,291.3 | 2,620.0–2,672.9 | 2,503.4–2,544.3 |

### 4.4 Failing Dependent-Score Oracle (`bound_B_primary_ts`, Steers 157 & 188)

Evaluated over `2,000` Monte Carlo draws on all `44,311` `E4_gw` `bound_B_primary_ts` tiles (`150,529` events, exact shared-coordinate multiplier `sum(c^2)/sum(c) = 1.28371`, `19.49%` shared-coord events). Proves that **naive event-level and `500-bp` tile-level variances FAIL** (`DEFF > 1.28`, inflated Type-I error at nominal `alpha = 0.05`) while **`100-kb` block clustering** absorbs shared-coordinate coupling and aligned `50-kb` block correlation (`4.60%–4.95%`), subject to the explicit boundary and range limits below:

| Oracle Scenario | True `Var(S) / V_naive_event` (`DEFF`) | True `Var(S) / V_tile` (`DEFF`) | Mean `V_100kb / V_tile` (`DEFF`) | True `Var(S) / V_100kb` | Type-I Err (`alpha=0.05`) Naive Event | Type-I Err (`alpha=0.05`) Naive `500-bp` Tile | Type-I Err (`alpha=0.05`) `100-kb` Clustered |
|---|---:|---:|---:|---:|---:|---:|---:|
| `S0_indep_events_control` | **0.9916** | **0.9916** | 0.9988 | 0.9928 | 4.50% | 4.45% | **4.40%** |
| `S1_shared_coord_only_rho0` | **1.3278** | **1.0357** | 1.0000 | 1.0357 | 8.00% | 4.90% | **4.85%** |
| `S2_shared_coord_plus_50kb_rho0p05_aligned` | **3.0545** | **1.8927** | 1.8881 | 1.0022 | 26.10% | 16.10% | **4.95%** |
| `S3_shared_coord_plus_50kb_rho0p10_aligned` | **4.6657** | **2.3976** | 2.4694 | 0.9707 | 36.75% | 20.45% | **4.60%** |
| `S4_shared_coord_plus_50kb_rho0p05_shifted25kb` | **3.1419** | **1.9465** | 1.7682 | 1.1007 | 27.70% | 16.20% | **6.30%** |

> **Oracle limits (Steer 188):** (1) When correlated `50-kb` domains straddle `100-kb` block boundaries (`S4_shared_coord_plus_50kb_rho0p05_shifted25kb`), empirical false positives are **`6.30%` (`~6.3%`) at a nominal `5%` level** (`True Var(S) / V_100kb = 1.1007`), **not exact `5.0%`**. (2) Spatial dependence **longer than `100 kb`** AND **within-plant correlation across `100-kb` blocks** were **NOT simulated** in this Order-1 oracle.

### 4.5 Greedy Spatial Thinning (`D_min = 500 bp .. 10 kb`, 5 Seeds; `D_min = 10 kb` Mandatory Secondary Sensitivity)

| Cohort (`E4_gw`) | `D_min` | Thinned Unique Events (seed0 / 5-seed range) | Event Retention | Info Retained (`±10 I_res,cos`) | Thinned Unit Info `N_eff` | Post-Thin `100-kb` Block Kish `N_eff` (5-seed range) |
|---|---:|---|---:|---:|---:|---|
| `bound_B_primary_ts` | `500 bp` | 34,343 (34,343–34,421) | 22.8% | 22.8% | 28,411.1 | **3,876.3–3,885.7** |
| `bound_B_primary_ts` | `1 kb` | 25,500 (25,450–25,500) | 16.9% | 16.9% | 21,067.7 | **4,077.7–4,087.2** |
| `bound_B_primary_ts` | `2 kb` | 20,249 (20,217–20,264) | 13.5% | 13.5% | 16,689.3 | **4,404.8–4,412.7** |
| `bound_B_primary_ts` | `5 kb` | 15,579 (15,573–15,614) | 10.3% | 10.4% | 12,846.4 | **4,895.7–4,912.6** |
| `bound_B_primary_ts` | `10 kb` | 12,575 (12,535–12,575) | 8.3% | 8.4% | 10,347.3 | **5,296.7–5,313.7** |
| `bound_B_primary_all` | `500 bp` | 34,414 (34,331–34,448) | 22.7% | 22.7% | 28,450.2 | **3,874.1–3,891.3** |
| `bound_B_primary_all` | `1 kb` | 25,483 (25,465–25,508) | 16.8% | 16.8% | 21,040.0 | **4,073.9–4,087.9** |
| `bound_B_primary_all` | `2 kb` | 20,264 (20,264–20,296) | 13.4% | 13.4% | 16,675.9 | **4,406.1–4,417.4** |
| `bound_B_primary_all` | `5 kb` | 15,589 (15,580–15,600) | 10.3% | 10.4% | 12,824.0 | **4,891.0–4,918.1** |
| `bound_B_primary_all` | `10 kb` | 12,585 (12,558–12,585) | 8.3% | 8.3% | 10,341.8 | **5,300.8–5,316.6** |
| `bound_B_strict` | `500 bp` | 34,268 (34,215–34,311) | 25.2% | 25.1% | 28,305.1 | **3,869.8–3,888.2** |
| `bound_B_strict` | `1 kb` | 25,394 (25,383–25,466) | 18.7% | 18.6% | 20,986.7 | **4,064.8–4,074.0** |
| `bound_B_strict` | `2 kb` | 20,262 (20,192–20,262) | 14.9% | 14.9% | 16,720.0 | **4,391.9–4,412.9** |
| `bound_B_strict` | `5 kb` | 15,591 (15,544–15,591) | 11.5% | 11.4% | 12,808.5 | **4,894.7–4,910.3** |
| `bound_B_strict` | `10 kb` | 12,555 (12,555–12,577) | 9.2% | 9.2% | 10,339.5 | **5,286.3–5,309.6** |
| `singleton_1p1t` | `500 bp` | 30,940 (30,908–30,984) | 41.7% | 41.6% | 25,616.9 | **3,834.0–3,840.7** |
| `singleton_1p1t` | `1 kb` | 23,798 (23,692–23,798) | 32.1% | 32.1% | 19,700.8 | **4,027.8–4,036.1** |
| `singleton_1p1t` | `2 kb` | 19,253 (19,185–19,253) | 25.9% | 25.9% | 15,909.2 | **4,326.1–4,341.2** |
| `singleton_1p1t` | `5 kb` | 14,939 (14,891–14,939) | 20.1% | 20.2% | 12,318.9 | **4,803.6–4,818.6** |
| `singleton_1p1t` | `10 kb` | 12,113 (12,104–12,116) | 16.3% | 16.4% | 9,956.3 | **5,204.9–5,219.3** |
| `bound_C_all` | `500 bp` | 34,620 (34,563–34,676) | 15.9% | 15.9% | 28,618.9 | **3,883.7–3,895.7** |
| `bound_C_all` | `1 kb` | 25,607 (25,586–25,607) | 11.8% | 11.7% | 21,120.9 | **4,084.5–4,090.7** |
| `bound_C_all` | `2 kb` | 20,319 (20,274–20,347) | 9.3% | 9.3% | 16,710.1 | **4,407.2–4,424.0** |
| `bound_C_all` | `5 kb` | 15,590 (15,590–15,630) | 7.1% | 7.2% | 12,810.8 | **4,907.0–4,925.6** |
| `bound_C_all` | `10 kb` | 12,559 (12,559–12,611) | 5.8% | 5.8% | 10,309.1 | **5,314.9–5,328.0** |

## 5. Plant-Level Concentration & `panel_restricted` Scope (`17` Active Plants: `15 ND58` + `2 ND67`)

`GSE279993` contains `20` total maize plants: **`17` active *Mu* plants** (`15` `ND58` + `2` `ND67`) plus `3` *MuInactive* leaf-control plants (`MI1–MI3`). Because `17 < 20` active plants, Order 4 operates under **`panel_restricted` scope** (no claim to maize plants outside this panel), requiring `100-kb` genomic-block clustering, small-sample plant-cluster calibration, and leave-one-plant-out checks.

| Cohort / Plant Subset (`E4_gw`, `±10` Info) | Active Plants | Eligible Events | Count Kish `N_eff` (Plants) | Info Kish `N_eff` (Plants) | Max Single-Plant Info Share | Top-3 Plants Info Share |
|---|---:|---:|---:|---:|---:|---:|
| `bound_B_primary_ts_17_active_plants` | 17 | 150,529 | 15.84 | 15.85 | 9.86% (ND67-52) | 25.00% |
| `bound_B_primary_ts_excl_E61_E74_samples_17_plants` | 17 | 139,658 | 15.12 | 15.13 | 10.63% (ND67-52) | 26.96% |
| `bound_B_primary_ts_excl_ND58_61_74_plants_15_plants` | 15 | 131,382 | 13.84 | 13.85 | 11.30% (ND67-52) | 28.66% |
| `bound_B_primary_ts_clean_17_plants` | 17 | 129,955 | 14.76 | 14.77 | 11.43% (ND67-52) | 27.76% |
| `bound_B_primary_ts_excl_4_flagged_plants_13_plants` | 13 | 112,429 | 11.98 | 11.99 | 13.22% (ND67-52) | 32.09% |
| `bound_B_primary_all_17_active_plants` | 17 | 151,346 | 15.83 | 15.84 | 9.86% (ND67-52) | 25.04% |
| `bound_B_strict_17_active_plants` | 17 | 136,074 | 15.83 | 15.85 | 9.98% (ND67-52) | 24.96% |
| `singleton_1p1t_17_active_plants` | 17 | 74,209 | 15.80 | 15.80 | 10.30% (ND67-52) | 25.06% |
| `singleton_1p1t_clean_17_plants` | 17 | 64,305 | 14.76 | 14.77 | 11.90% (ND67-52) | 27.78% |
| `bound_C_all_17_active_plants` | 17 | 217,999 | 15.79 | 15.81 | 9.37% (ND67-52) | 25.30% |

## 6. Non-Spin Governance Record & Pass 37 Steer Closure

1. **Steer 153 (`E4_gw` unified contract & `bound_B_primary` endpoint):** Rebuilt strictly on `dev_opportunity_v2/` (`5/5` core `.npz` SHA256s verified). All five cohorts (`bound_B_primary_ts = 150,529`, `bound_B_primary_all = 151,346`, `bound_B_strict = 136,074`, `singleton_1p1t = 74,209`, and explicitly relabeled `bound_C_all = 217,999`) share one exact genome-wide `31-mer E4_gw` denominator.
2. **Steer 154 (`5,000`-unit shortfall & O.J.R. waiver):** Under `E4_gw`, `bound_B_primary_ts` count / info Kish `N_eff` is **`2,965.3` / `2,876.2` at `100 kb`**, **`3,964.1` / `3,797.0` at `50 kb`**, and **`4,969.3` / `4,720.8` at `25 kb`** (`4,889.7–4,969.3` across 5 offsets) — falling below `5,000` at all three scales. No shorter block scale is claimed to clear the floor. Per O.J.R.'s `2026-12-28` ruling: **5,000-unit floor [WAIVED — O.J.R. 2026-12-28] on demonstrated power under 100-kb block clustering (17 active plants = panel_restricted scope), with D_min = 10 kb greedy thinning retained as a mandatory secondary sensitivity check.** (post-thin `100-kb` Kish `N_eff` at `D_min = 10 kb`: `5,296.7–5,313.7` across 5 seeds).
3. **Steers 156 & 161 (`±10` primary mask, `[-10, +10]` base indicators, cross-mask `r^2`):** Primary mask is **`±10 bp` (`124` interior steps)** alongside `±7` (`130`), `±8` (`128`), and `±15` (`114`, zero-inspected outer check). `_MOTIF_OFFSETS` spans `[-10, +10]` (`63` base indicators in `78`-col `Z_full`). Within-tile cross-mask `r^2` (`±7` vs `±10`: `0.8919` cos / `0.9477` sin uniform; `0.8961` / `0.9489` `bound_B_primary_ts`) is reported separately from within-mask nuisance retention (`lambda_min`).
4. **Steers 157 & 188 (tautological `DEFF` withdrawn + failing dependent-score oracle & explicit limits):** Independent-tile `DEFF ~ 1` is relabeled strictly as a score-aggregation code check. Under the failing dependent-score oracle (`S2`, `rho_50kb = 0.05` + exact `bound_B_primary_ts` shared-coord multiplier `1.2837`), naive event variance FAILS (`DEFF = 3.0545`, Type-I error `26.10%`) and naive `500-bp` tile variance FAILS (`DEFF = 1.8927`, Type-I error `16.10%`), while `100-kb` block clustering absorbs aligned `50-kb` correlation (`Var/V_100kb = 1.0022`, Type-I error `4.95%`). **Explicit oracle limits (Steer 188):** when correlated `50-kb` domains straddle `100-kb` block boundaries (`S4`), empirical false positives are **`6.30%` (`~6.3%`) at a nominal `5%` level** (`Var/V_100kb = 1.1007`, not exact `5.0%`), and dependence **longer than `100 kb`** as well as **within-plant correlation across blocks** was **NOT simulated** in the Order-1 oracle.
5. **Steers 159 & 189 (accurate blindness & coordinate-retention disclosure):** While raw parsed event arrays are freed after Pass A, `elig_positions` retains observed `E4_gw`-eligible coordinates in memory past Pass A for Pass B/downstream eligibility/count indexing and greedy spatial thinning (observed coordinates are NOT deleted after Pass A), while NEVER being passed to `compute_tile_blind_design` or any `10.3 bp` phase-projection / scoring function; `per_offset_pm15` (`[-15, +15]`) prior inspection is explicitly disclosed (`±15` = zero-inspected outer check).
