# Tree-of-Life Experiment A (Maize *Mu*) — Unified Full-Size Order 3 Blind 5-Column Power Waterfall & Border-Recovery Gate Validation

- **Audit Version:** `TOL_EXP_A_ORDER3_UNIFIED_POWER_WATERFALL_v2_E4_GW`
- **Generated UTC:** `2026-12-28T20:17:06.694894+00:00`
- **Regenerating Script:** [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py)
- **Frozen Order-4 Pipeline Called Directly:** [exp_a_order4_pipeline.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_order4_pipeline.py)
- **Verified JSON Artifact:** [tol_exp_a_power_waterfall.json](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/tol_exp_a_power_waterfall.json)
- **Stipulation-S1 Diagnostic Plot:** [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) *(O.J.R. visual inspection requested per Standing Rule 11 before signing off Order-4 unblinding.)*
- **Split & Lock Governance:** `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY (`VAL_DEV` = `chr2, chr5, chr8` and `VAULT_FINAL` = `chr3, chr6, chr9` hard-refused at startup and in every chromosome/FASTA/cache loop by [tol_guard.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/tol_guard.py)); `0` AST `assert` statements; verified cleanly under `python3 -O`.
- **Frozen Engine SHA256:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (untouched).
- **Structural Phase Blindness (`Steer 175(iii)`):** `real_10_3bp_phase_outcomes_computed = false`. In `dev_events_common_contract.npz`, column 1 (`center_0based`) is loaded inside the 2-D `events` array and immediately discarded unused (`del raw_ev`) without ever being retained, indexed, or correlated with any phase or rival-grid projection; in `dev_border_strata.npz`, only the file SHA256 is verified and `center_0based` is never read. All 6 `.npz` SHA256 digests in `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` were verified against [tol_exp_a_blind_opportunity.json](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/tol_exp_a_blind_opportunity.json).
- **Compute Footprint:** Single-process `OMP_NUM_THREADS=4` (`<= 4` threads, zero worker duplication), total runtime `3358.41 s` (`55.97 min`, within 1-hour local ceiling), peak RSS `5.2233 GB` (`4.86 GiB`, single-scenario batches `3.54–3.68 GB`, 3-scenario associative batches `4.79–5.22 GB`; well within 12 GB local workstation RAM ceiling).

---

## Executive Verdict (Pre-Registered `OR_min = 1.05`, Primary Mask `±10`, `E4_gw`)

1. **Unified Pipeline & Realism (`Steers 169, 171, 175(i)`):** Unlike the superseded v1 power run (which used fixed true 11-column nuisance coefficients and `sigma = 0` shared sites), this unified Order-3 engine calls [exp_a_order4_pipeline.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_order4_pipeline.py) directly (`fit_order4_null_batch`, `evaluate_order4_gates`, `evaluate_border_recovery_gate`), fitting all `18` columns of `X_order4` (core `[-7, +7]` + shoulder `±8..±10` PWM, cubic GC, `147-bp` distinct 3-mers, softmask, `imm31`, flank GC asymmetry) **fresh in every simulated cohort** (whole-`DEV` and leak-free across all 5 buffered `100-kb` CV training folds). Every simulated cohort embeds real-data-matched shared hotspots (mean `1.1157` events/site, `sum(c^2)/sum(c) = 1.2645`, `100-kb` `DEFF = 1.201`) AND realistic two-border recovery + `bound_B` lineage rules (mean `151,120.7` `bound_B` concordant events, `L/C = 2.07`, `1p1t/bound_B = 0.541`).
2. **Pre-Registered `OR_min = 1.05` Target (`Steers 171, 172`):** Under primary `bound_B_primary_ts` (`E4_gw`, `150,529` real events, `44,311` active tiles, `mode="panel_restricted"`, `G = 17` active plants, `76` live 1-df off-band rivals with `2.0 bp` structurally zero, two-sided `alpha = 0.025`), **primary mask `±10` (`124` interior steps) achieves `97.0%` (`97/100`, approximate 95% Wilson CI `[91.5%, 99.0%]`) joint Col-5 final-gate power at pre-detection `OR_min = 1.05`** (post-ascertainment recovered `OR_hat = 1.0454`, pre-detection **`MDE_80%` = `1.034`**). Calibrated sensitivity masks: **`±7` (`130` steps) `MDE_80%` = `1.035`** (`97.0%` at `1.05`), **`±8` (`128` steps) `MDE_80%` = `1.035`** (`97.0%`), and **`±15` (`114` steps, zero-inspected outer check) `MDE_80%` = `1.036`** (`97.0%`).
3. **Null Calibration, Rival Specificity & Border-Recovery Gate (`Steers 173, 175(ii)`):** Under `S_null` (`OR = 1.00`), Col 5 false-positive rate is `0/100` (approximate 95% Wilson upper limit `3.7%`). All wrong-period (`9.5`, `11.0`, `12.0 bp`) and `50/50` mixture (`10.3 + 9.5 bp`) stress tests yield `0/100` Col-5 false promotions (approximate 95% Wilson upper limit `3.7%` per scenario for `0/100`). On the two border-confound stress nulls (`OR = 1.00`) that pass Col 1–4 — **`arm_S` symmetric border confound** (Col 4 `100/100`) and **asymmetric 1-border confound** (Col 4 `100/100`) — **Col 5 Border-Recovery Gate reduces false promotion to `0/100` (upper limit `3.7%`) and `0/100` (upper limit `3.7%`)**, while retaining **`97/100` (`97.0%`)** of true pre-detection `OR = 1.05` cohorts.
4. **Paired 3-Stage Ascertainment Shrinkage (`Steer 175(ix)`):** On the exact same `100` full-`DEV` cohorts at pre-detection `OR = 1.05` (`beta_std = 0.048790`), **`bound_B_primary_ts` (Stage 3a) exhibits `9.2%` total log-OR shrinkage** (`OR_hat = 1.0453`, comprising `5.9%` hotspot-marginalization attenuation already present at Stage 1 `OR_hat = 1.0470` plus `3.3%` post-border/within-plant `bound_B` saturation), whereas **`singleton_1p1t` (Stage 3b) suffers `31.4%` total log-OR attenuation** (`OR_hat = 1.0340`, paired `3b - 3a` slope shift `-0.010853` `[-0.011388, -0.010319]`). At `OR = 1.08`, `bound_B` shrinks by `9.0%` vs `31.9%` for `1p/1t`.

---

## 1. Verified 6-File `E4_gw` Cache & 4-Mask Projector Parity

- `dev_border_strata.npz` (5,772,986 B): `3ad7c3c33b7b454a2b832167391c428bb32b6b1598bdc843baad5133911db9a4`
- `dev_eligibility_chr1.npz` (5,393,789 B): `4d80362bed0d39775a169435f77268d2bbe35f85c306d769fa149853bffe8833`
- `dev_eligibility_chr10.npz` (2,707,704 B): `992e0d5feec3646141a1937e30c627130387fa9e1f978748d82a055a4c54b6a5`
- `dev_eligibility_chr4.npz` (4,657,273 B): `f2f8a370754e61768dbdced9911b6507d39a207247b38cdea0f9e9f6f04271f2`
- `dev_eligibility_chr7.npz` (3,211,904 B): `fc8ee188b9c8aba0aeccbd26fe9bfd9ca34b92c3efd2b16347b400d5a911d1d1`
- `dev_events_common_contract.npz` (2,373,509 B): `fe421c1f3c484e8407a6e234e62a5d7487e832f24cc7d170f58b1f48ac06c736`

| Mask Radius | Role | Valid Steps (`/146`) | Live 1-df Rivals | `cond(f0)` / `cond_max` | GEMM vs `BatchProjector` Err | Protected-Base Mutation Err | Within-Tile `SD(f0)` |
|---|---|---:|---:|---:|---:|---:|---:|
| `±10` | **Primary (O.J.R. 2026-12-28)** | `124` | `76` | `4.3530` / `4.4719` | `5.55e-17` | `0.00e+00` | `0.111817` |
| `±7` | Calibrated sensitivity | `130` | `76` | `4.2905` / `4.4444` | `0.00e+00` | `0.00e+00` | `0.109377` |
| `±8` | Calibrated sensitivity | `128` | `76` | `4.3058` / `4.4617` | `8.33e-17` | `0.00e+00` | `0.109264` |
| `±15` | Zero-inspected outer check | `114` | `76` | `4.5110` / `4.5539` | `0.00e+00` | `0.00e+00` | `0.116176` |

---

## 2. Exact Pre-Detection `MDE_80%` Summary (3 Decimals, `R = 100` Cohorts)

| Endpoint / Mask | Role | Pre-Det. `MDE_80%` Col 1 | Pre-Det. `MDE_80%` Col 4 | **Pre-Det. `MDE_80%` Col 5 (Joint)** | Col 5 Power at `OR_min = 1.05` `[Approx. 95% Wilson CI]` | Clears `80%` at `1.05`? |
|---|---|---:|---:|---:|---:|---|
| `bound_B_primary_ts` (`±10`) | **Primary (`±10`)** | `1.024` | `1.033` | **`1.034`** | `0.97` `[0.915, 0.990]` | **Yes** |
| `bound_B_primary_ts` (`±7`) | Sensitivity (`±7`) | `1.024` | `1.035` | **`1.035`** | `0.97` `[0.915, 0.990]` | **Yes** |
| `bound_B_primary_ts` (`±8`) | Sensitivity (`±8`) | `1.024` | `1.035` | **`1.035`** | `0.97` `[0.915, 0.990]` | **Yes** |
| `bound_B_primary_ts` (`±15`) | Zero-inspected (`±15`) | `1.024` | `1.036` | **`1.036`** | `0.97` `[0.915, 0.990]` | **Yes** |
| `1/m_coord` unique-coord (`±10`) | Sensitivity | — | — | **`1.041`** | `0.97` `[0.915, 0.990]` | Yes |
| `singleton_1p1t` (`±10`) | Sensitivity | — | — | **`1.067`** | `0.57` `[0.472, 0.663]` | No |
| `D_min = 10 kb` thinned (`±10`, Col 4) | Sensitivity | — | — | **`>1.080`** | `0.00` `[0.000, 0.037]` | No |

---

## 3. Complete 5-Column Cumulative Waterfall (`bound_B_primary_ts`, Primary `±10`, `R = 100` Cohorts)

*All intervals are **approximate 95% Wilson score intervals** (`Steer 175(vi)`). Extra expected hits/`1,000` events is a **descriptive non-proper translation** (`Steer 149`).*

| Scenario | Pre-Det. `OR` | Recov. `OR_hat` | Col 1: Fixed Score | Col 2: `+OOF Delta_LL` | Col 3: `+76 Rivals` | Col 4: `+Coding/LOPO` | **Col 5: `+Border Gate`** | OOF `Delta_LL`/ev | Desc. Non-Proper Hits/1k | `DEFF_100kb` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S_null_OR1p00` | `1.000` | `1.0005` | `0.04` `[0.016, 0.098]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `-0.0000043` | `+0.00013` | `1.203` |
| `B_target_10p3_OR1p03` | `1.030` | `1.0279` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.78` `[0.689, 0.850]` | `0.72` `[0.625, 0.799]` | **`0.68` `[0.583, 0.763]`** | `+0.0003692` | `+0.00838` | `1.202` |
| `B_target_10p3_OR1p04` | `1.040` | `1.0368` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.98` `[0.930, 0.995]` | `0.98` `[0.930, 0.995]` | **`0.97` `[0.915, 0.990]`** | `+0.0006390` | `+0.01414` | `1.203` |
| `B_target_10p3_OR1p05` | `1.050` | `1.0454` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.97` `[0.915, 0.990]`** | `+0.0009633` | `+0.02045` | `1.201` |
| `B_target_10p3_OR1p08` | `1.080` | `1.0726` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.97` `[0.915, 0.990]`** | `+0.0024123` | `+0.05007` | `1.198` |
| `B_target_10p3_neg_OR0p952` | `0.952` | `0.9577` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.96` `[0.902, 0.984]`** | `+0.0009123` | `+0.01760` | `1.202` |
| `C_wrong_9p5_OR1p05` | `1.050` | `0.9980` | `0.06` `[0.028, 0.125]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `-0.0000023` | `+0.00008` | `1.204` |
| `C_wrong_11p0_OR1p05` | `1.050` | `1.0114` | `0.95` `[0.888, 0.978]` | `0.21` `[0.142, 0.300]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `+0.0000571` | `+0.00157` | `1.208` |
| `C_wrong_12p0_OR1p05` | `1.050` | `0.9857` | `0.99` `[0.946, 0.998]` | `0.58` `[0.482, 0.672]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `+0.0000974` | `+0.00191` | `1.203` |
| `C_mix50_10p3_9p5_OR1p05` | `1.050` | `1.0215` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `+0.0002176` | `+0.00497` | `1.204` |
| `C_jitter_pm2_10p3_OR1p05` | `1.050` | `1.0239` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `+0.0002724` | `+0.00213` | `1.160` |
| `C_jitter_pm2_10p3_OR1p08` | `1.080` | `1.0417` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.53` `[0.433, 0.625]` | `0.53` `[0.433, 0.625]` | **`0.51` `[0.413, 0.606]`** | `+0.0008212` | `+0.00615` | `1.159` |
| `C_border_armS_sym_null` | `1.000` | `1.3858` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `+0.0517650` | `+1.21094` | `1.198` |
| `C_border_asym_1border_null` | `1.000` | `1.2941` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `+0.0324496` | `+0.74788` | `1.179` |

### 3.1 Calibrated Sensitivity Masks (`±7`, `±8`, `±15` Zero-Inspected Check) — Col 5 Joint Rates

| Scenario | `±10` (Primary, `124` stp) | `±7` (`130` stp) | `±8` (`128` stp) | `±15` (`114` stp, zero-insp.) |
|---|---:|---:|---:|---:|
| `S_null_OR1p00` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` |
| `B_target_10p3_OR1p03` | `0.68` `[0.583, 0.763]` | `0.61` `[0.512, 0.700]` | `0.61` `[0.512, 0.700]` | `0.50` `[0.404, 0.596]` |
| `B_target_10p3_OR1p04` | `0.97` `[0.915, 0.990]` | `0.96` `[0.902, 0.984]` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` |
| `B_target_10p3_OR1p05` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` |
| `B_target_10p3_OR1p08` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` | `0.97` `[0.915, 0.990]` |
| `B_target_10p3_neg_OR0p952` | `0.96` `[0.902, 0.984]` | `0.96` `[0.902, 0.984]` | `0.96` `[0.902, 0.984]` | `0.96` `[0.902, 0.984]` |

### 3.2 Mandatory Endpoint Sensitivities (`±10` at `OR = 1.00, 1.05, 1.08`)

| Sensitivity Endpoint | Pre-Det. `OR` | Mean Events (`N`) | Recov. `OR_hat` | Col 1: Fixed Score | Col 2: `+OOF Delta_LL` | Col 3: `+76 Rivals` | Col 4: `+Coding/LOPO` | Col 5: `+Border Gate` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `singleton_1p1t` | `1.00` | `81,727.5` | `1.0007` | `0.01` `[0.002, 0.054]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` |
| `singleton_1p1t` | `1.05` | `81,715.8` | `1.0344` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.64` `[0.542, 0.727]` | `0.59` `[0.492, 0.681]` | `0.57` `[0.472, 0.663]` |
| `singleton_1p1t` | `1.08` | `81,686.4` | `1.0544` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.97` `[0.915, 0.990]` |
| `unique_coord_inv_m` | `1.00` | `135,504.4` | `1.0006` | `0.03` `[0.010, 0.085]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` |
| `unique_coord_inv_m` | `1.05` | `135,447.8` | `1.0429` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.97` `[0.915, 0.990]` |
| `unique_coord_inv_m` | `1.08` | `135,467.0` | `1.0687` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.97` `[0.915, 0.990]` |
| `thinned_10kb` | `1.00` | `10,161.4` | `1.0017` | `0.02` `[0.005, 0.070]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | — |
| `thinned_10kb` | `1.05` | `10,154.8` | `1.0456` | `0.97` `[0.915, 0.990]` | `0.31` `[0.228, 0.406]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | — |
| `thinned_10kb` | `1.08` | `10,158.6` | `1.0732` | `1.00` `[0.963, 1.000]` | `0.97` `[0.915, 0.990]` | `0.15` `[0.093, 0.233]` | `0.13` `[0.078, 0.210]` | — |

### 3.3 Non-Gating `Model 2` vs Widened-Ridge `Model 3` (`[1e0..1e6]`, `±10`, `Steer 175(iv)`)

*Disclosure (`Steer 175(iv)`):* `Model 2 vs Model 3` is strictly non-gating. Widening the inner-CV ridge grid to `[1e0..1e6]` cures the old `1e4`-cap null overfitting (`Model 3` selects `1e6` in `98.4%` of `S_null` folds, giving `P(M2 > M3) = 0.35` under `S_null` vs `1.00` under true `OR = 1.03–1.08`). `Frac. Folds at Ridge Max (1e6)` is reported across every scenario.

| Scenario (`±10`) | `M2 - M1` (`Delta_LL`/ev) | `M3 - M1` (`Delta_LL`/ev) | `M2 - M3` (`Delta_LL`/ev) | `P(M2 > M3)` | Frac. Folds at Ridge Max (`1e6`) |
|---|---:|---:|---:|---:|---:|
| `S_null_OR1p00` | `-0.0000043` | `+0.0000030` | `-0.0000073` | `0.35` | `0.984` |
| `B_target_10p3_OR1p03` | `+0.0003692` | `+0.0001352` | `+0.0002340` | `1.00` | `0.200` |
| `B_target_10p3_OR1p05` | `+0.0009633` | `+0.0005809` | `+0.0003824` | `1.00` | `0.000` |
| `B_target_10p3_OR1p08` | `+0.0024123` | `+0.0019254` | `+0.0004869` | `1.00` | `0.000` |
| `C_wrong_11p0_OR1p05` | `+0.0000571` | `+0.0005397` | `-0.0004826` | `0.00` | `0.000` |
| `C_jitter_pm2_10p3_OR1p05` | `+0.0002724` | `+0.0360565` | `-0.0357841` | `0.00` | `0.000` |
| `C_jitter_pm2_10p3_OR1p08` | `+0.0008212` | `+0.0366734` | `-0.0358522` | `0.00` | `0.000` |

---

## 4. Border-Recovery Gate Validation (`Steer 173`) & Paired 3-Stage Ascertainment (`Steer 175(ix)`)

| Scenario | `OR_L` / `OR_R` / `OR_C` (mean) | Mean `explained_frac` | Mean `p_LR` | Mean `p(conc|det)` | Marginal Col 5 Pass | Fail Sign | Fail Asym | Fail Recov `>=50%` | Col 4 -> Col 5 Joint |
|---|---|---|---|---|---:|---:|---:|---:|---|
| `S_null_OR1p00` | `0.9999` / `1.0001` / `1.0005` | `2.800` | `0.5468` | `0.4812` | `32/100` | `68` | `1` | `3` | `0/100` -> **`0/100`** |
| `B_target_10p3_OR1p05` | `1.0442` / `1.0441` / `1.0453` | `0.062` | `0.5453` | `0.4478` | `97/100` | `0` | `3` | `0` | `100/100` -> **`97/100`** |
| `B_target_10p3_OR1p08` | `1.0711` / `1.0708` / `1.0725` | `0.040` | `0.5146` | `0.4359` | `97/100` | `0` | `3` | `0` | `100/100` -> **`97/100`** |
| `C_border_armS_sym_null` | `1.0817` / `1.0818` / `1.3785` | `0.755` | `0.4991` | `0.0000` | `0/100` | `0` | `3` | `100` | `100/100` -> **`0/100`** |
| `C_border_asym_1border_null` | `1.2898` / `0.8753` / `1.2910` | `0.762` | `0.0000` | `0.0000` | `0/100` | `100` | `100` | `100` | `100/100` -> **`0/100`** |

### 4.2 Paired 3-Stage Ascertainment Shrinkage (`Stage 1 -> Stage 2 -> Stage 3a bound_B vs Stage 3b singleton_1p1t`)

| Scenario (`OR_pre`) | Stage | Mean Events (Ret. vs S1) | Mean `OR_hat` | Log-OR Shrinkage vs Pre-Det. | Paired Bias `[95% CI]` | Paired `3b - 3a` Slope `[95% CI]` |
|---|---|---:|---:|---:|---:|---:|
| `S_null_OR1p00` (`1.00`) | Stage 1 Pre-recovery | `1,618,803.0` (`1.000`) | `0.99977` | — | `-0.000228` `[-0.000584, +0.000129]` | `+0.000002` `[-0.000523, +0.000527]` |
| `S_null_OR1p00` (`1.00`) | Stage 2 Post-border | `153,004.4` (`0.095`) | `1.00058` | — | `+0.000579` `[-0.000016, +0.001173]` |  |
| `S_null_OR1p00` (`1.00`) | Stage 3a `bound_B` | `151,191.6` (`0.093`) | `1.00050` | — | `+0.000497` `[-0.000101, +0.001094]` |  |
| `S_null_OR1p00` (`1.00`) | Stage 3b `singleton_1p1t` | `81,727.5` (`0.051`) | `1.00050` | — | `+0.000499` `[-0.000155, +0.001152]` |  |
| `B_target_10p3_OR1p05` (`1.05`) | Stage 1 Pre-recovery | `1,618,600.6` (`1.000`) | `1.04698` | `-5.9%` | `-0.002886` `[-0.003222, -0.002549]` | `-0.010853` `[-0.011388, -0.010319]` |
| `B_target_10p3_OR1p05` (`1.05`) | Stage 2 Post-border | `152,954.5` (`0.095`) | `1.04571` | `-8.4%` | `-0.004100` `[-0.004755, -0.003445]` |  |
| `B_target_10p3_OR1p05` (`1.05`) | Stage 3a `bound_B` | `151,120.7` (`0.093`) | `1.04531` | `-9.2%` | `-0.004482` `[-0.005119, -0.003844]` |  |
| `B_target_10p3_OR1p05` (`1.05`) | Stage 3b `singleton_1p1t` | `81,715.8` (`0.051`) | `1.03403` | `-31.4%` | `-0.015335` `[-0.016083, -0.014587]` |  |
| `B_target_10p3_OR1p08` (`1.08`) | Stage 1 Pre-recovery | `1,618,633.7` (`1.000`) | `1.07502` | `-6.0%` | `-0.004625` `[-0.004948, -0.004303]` | `-0.017574` `[-0.018064, -0.017084]` |
| `B_target_10p3_OR1p08` (`1.08`) | Stage 2 Post-border | `153,015.4` (`0.095`) | `1.07300` | `-8.4%` | `-0.006506` `[-0.007085, -0.005928]` |  |
| `B_target_10p3_OR1p08` (`1.08`) | Stage 3a `bound_B` | `151,180.1` (`0.093`) | `1.07252` | `-9.0%` | `-0.006951` `[-0.007539, -0.006364]` |  |
| `B_target_10p3_OR1p08` (`1.08`) | Stage 3b `singleton_1p1t` | `81,686.4` (`0.051`) | `1.05384` | `-31.9%` | `-0.024525` `[-0.025133, -0.023918]` |  |
| `C_border_armS_sym_null` (`1.00`) | Stage 1 Pre-recovery | `1,618,562.1` (`1.000`) | `0.99991` | — | `-0.000093` `[-0.000485, +0.000299]` | `-0.033208` `[-0.033697, -0.032720]` |
| `C_border_armS_sym_null` (`1.00`) | Stage 2 Post-border | `159,622.3` (`0.099`) | `1.38660` | — | `+0.326854` `[+0.326252, +0.327455]` |  |
| `C_border_armS_sym_null` (`1.00`) | Stage 3a `bound_B` | `157,254.5` (`0.097`) | `1.37854` | — | `+0.321017` `[+0.320439, +0.321595]` |  |
| `C_border_armS_sym_null` (`1.00`) | Stage 3b `singleton_1p1t` | `84,234.7` (`0.052`) | `1.33351` | — | `+0.287809` `[+0.287197, +0.288420]` |  |
| `C_border_asym_1border_null` (`1.00`) | Stage 1 Pre-recovery | `1,618,520.3` (`1.000`) | `0.99988` | — | `-0.000125` `[-0.000505, +0.000254]` | `-0.027316` `[-0.027827, -0.026804]` |
| `C_border_asym_1border_null` (`1.00`) | Stage 2 Post-border | `155,818.2` (`0.096`) | `1.29652` | — | `+0.259679` `[+0.259107, +0.260251]` |  |
| `C_border_asym_1border_null` (`1.00`) | Stage 3a `bound_B` | `153,705.3` (`0.095`) | `1.29104` | — | `+0.255444` `[+0.254875, +0.256013]` |  |
| `C_border_asym_1border_null` (`1.00`) | Stage 3b `singleton_1p1t` | `82,443.9` (`0.051`) | `1.25626` | — | `+0.228128` `[+0.227400, +0.228857]` |  |

---

## 5. Verbatim `exp_a_order4_pipeline.py` Full-Path Verification (`Steer 175(v)`)

Executed `pipe.fit_order4_cv_and_scores_batch` + `pipe.evaluate_border_recovery_gate` + `pipe.evaluate_order4_gates` 100% verbatim on `4` single-cohort real-`DEV` test draws (`400` real `E4_gw` tiles, `400` `100-kb` blocks, `23.15 s`; explicitly scoped to these `4` checks per `Steer 175(v)`):

| Verbatim Case | Concordant / L / R Events | Max Newton Grad | `OR_hat` | Verbatim `OR_L` / `OR_R` / `OR_C` | Verbatim `p_LR` / `p_cd` | Verbatim Border Gate | Col 1–5 Verbatim |
|---|---:|---:|---:|---|---|---|---:|
| `S_null` | `8,565` / `17,022` / `16,996` | `2.01e-11` | `0.9792` | `0.9947` / `0.9851` / `0.9792` | `3.50e-01` / `3.80e-01` | **PASS** (`clean`) | `00000` |
| `OR1p08_strong` | `8,360` / `16,469` / `16,693` | `1.59e-11` | `1.0680` | `1.0716` / `1.0757` / `1.0680` | `7.41e-01` / `6.05e-01` | **PASS** (`clean`) | `11000` |
| `armS_sym_border` | `8,880` / `16,832` / `16,964` | `4.66e-11` | `1.3646` | `1.0579` / `1.0678` / `1.3648` | `3.93e-01` / `2.41e-98` | **FAIL** (`rule_b_concordance_recovery_explains_ge_50pct`) | `11110` |
| `asym_1border` | `8,745` / `17,290` / `16,688` | `6.05e-11` | `1.2621` | `1.2756` / `0.8466` / `1.2622` | `7.25e-235` / `6.28e-51` | **FAIL** (`rule_a_single_border_sign_disagreement,rule_a_left_vs_right_asymmetry,rule_b_concordance_recovery_explains_ge_50pct`) | `11110` |

---

## 6. Stipulation-S1 Plot & Claims-to-Artifacts Ledger

- **Stipulation-S1 Plot:** [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (regenerated via `--replot-only`; Panel (b) separates non-target/border false promotion from jittered true `10.3 bp` detection per `Steer 175(vii)`). **O.J.R. visual inspection requested per Standing Rule 11.**

| Claim / Deliverable | Regenerating Script | Machine-Readable Artifact | Stipulation-S1 Plot |
|---|---|---|---|
| Lock/split guard (`DEV` `chr1,4,7,10`, `0` AST `assert`s, `python3 -O`), frozen `.so` SHA256, 6/6 `dev_opportunity_v2/` SHA256, `center_0based` discarded unused | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`split_lock`, `verified_dev_opportunity_v2_sha256`) | — |
| Frozen `exp_a_order4_pipeline.py` 4-mask parity (`±10/±7/±8/±15`, `76` live 1-df rivals) & verbatim full-path verification | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`projector_parity_and_invariance`, `verbatim_order4_pipeline_parity_check`) | — |
| Unified 5-Column Waterfall (`R = 100` full-`DEV` cohorts, fresh `18`-col `X_order4` fit/draw, shared hotspots + embedded border/`bound_B`), 3-decimal `MDE_80%`, `±10/±7/±8/±15`, sensitivities (`1p/1t`, `1/m_coord`, `10 kb`), widened-ridge `Model 3` | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`mde80_summary`, `waterfall_by_scenario`) | [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (Panels a, b) |
| Border-Recovery Gate (`arm_S` symmetric & asymmetric 1-border vs `OR = 1.05`) & Paired 3-Stage Ascertainment (`bound_B` vs `1p/1t` shrinkage) | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`waterfall_by_scenario.*.paired_3stage_ascertainment`) | [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (Panels b, c) |
