# Tree-of-Life Experiment A (Maize *Mu*) — Unified 20-Column Order 3 Blind 5-Column Power Waterfall & Steer-180 Border-Recovery Gate Validation

- **Audit Version:** `TOL_EXP_A_ORDER3_UNIFIED_POWER_WATERFALL_v3_20COL`
- **Generated UTC:** `2026-12-29T12:09:05.514775+00:00`
- **Frozen Pipeline Version:** `order4_unified_v2.0_20col_frozen` (`20`-col primary `X_order4` = 18 legacy + `outer_pm15_gc_c`, `outer_pm15_ww_ss`)
- **Frozen Engine SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`
- **Structural Phase Blindness:** `real_10_3bp_phase_outcomes_computed = False`.
- **Estimator Disclosure (`Steer 184`):** Order 3 fits a pooled `20`-column nuisance baseline via `pipe.fit_order4_null_batch` per tail strength and applies a first-order orthogonalized score correction (`U_raw - U_x @ P_pool`) to feed the 5-gate waterfall; the separate per-draw Newton diagnostic (`per_draw_nuisance_refit_diag`) does NOT re-evaluate the 5-fold tile probabilities. The verbatim `exp_a_order4_pipeline` check uses `include_model3=False, n_boot_spec=200` (vs real Order 4's `include_model3=True, n_boot_spec=2000`).
- **Border-Ratio Power Qualification, Pre- vs. Post-Ruling-A Distinction (`Steers 196, 211`), & `FAIL_BORDER_ARTEFACT` Interpretation:**
  - **Pre-Ruling-A rates (what this frozen Order-3 JSON `ebfed388...` and Panel (b) of `fig_tol_exp_a_power_waterfall.png` display):** Simulated Order-3 power cohorts generate `2.07` left-only events per concordant event (mean `2.074` at `OR = 1.05`, `0%` false single-border calls) versus **`2.94`** in real `DEV` data (`442,375 / 150,529`). Under the **pre-Ruling-A** (equal-`q`) Col-5 rule, Col-5 power at `OR_min = 1.05` is **`0.97–0.99`** with `0%` false single-border calls, **`0.87` (`87/100`)** at `25%` false single-border calls (ratio `2.76`), and **`~0.53` (`32/60`)** at `30%` false single-border calls (ratio `2.96`, Pass 41 Part C).
  - **Post-Ruling-A rates (the locked Order-4 rule — `Steer 211`, Pass 42 `8bb2ae6`):** Under the locked **full-gate + Ruling-A** rule (`BORDER_GATE_UNEVEN_QC_GRID = (0.37, 0.40, 0.45, 0.50, 0.55)`), a true `OR = 1.05` at real size and the real `2.94` SB/C ratio with `0%` false single-border calls passes in **`48/60` cohorts (`80%`, 95% CI `68–88%`; `11 AMBIGUOUS`, `1 FAIL`)** — distinct from the pre-Ruling-A `0.97–0.99` range — and archived full-gate cohorts at **`25%` false single-border calls** drop from pre-Ruling-A **`87/100` (`0.87`)** to **`0/100` (`0.00`)** (quarantined as `AMBIGUOUS`). On `2026-12-29 23:15Z`, O.J.R. explicitly accepted this Ruling-A `AMBIGUOUS` risk prior to signing the Order-4 lock.
  - **`FAIL_BORDER_ARTEFACT` meaning:** A `FAIL_BORDER_ARTEFACT` state means **`artefact or noisy single-border calls`** — i.e., *cannot be told apart from a border artefact or noisy single-border calls* from single-border vs concordant counts alone.
- **Outer Single-Border Tiles Scope (`Steer 201`):** In the real `DEV` `E4_gw` union, **`52%` of single-border tiles, holding `17%` of their single-border events**, lie outside the `44,311` primary `bound_B_primary_ts` tiles (not `~43%`, which was a lower bound). **Orders 2 and 3 did NOT simulate these outer single-border tiles**; both simulated single-border strata strictly on the `44,311` primary tiles.
- **Stipulation-S1 Visual Inspection Callout (O.J.R. & Opus 5.6):** Please inspect [`results/fig_tol_exp_a_power_waterfall.png`](../results/fig_tol_exp_a_power_waterfall.png) (regenerated strictly from [`results/tol_exp_a_power_waterfall.json`](../results/tol_exp_a_power_waterfall.json)). Numeric tables alone do not close the Order-3 power claim without visual confirmation of Panel (a) (5-gate waterfall & 3-tail power range), Panel (b) (Steer-180 border mixtures & noisy single-border stress), and Panel (c) (paired 3-stage ascertainment).
- **Compute Footprint:** `workers = 32`, `omp_num_threads = 1`, runtime `1590.38 s` (`26.51 min`), peak RSS `1.9428 GB`.

---

## 1. Three-Tail-Strength Power Range at `OR_min = 1.05` (`Steers 181, 186`, `R = 100` Cohorts)

| Mask | Tail `0.0` (No Tail) | Tail `0.5` (Half Tail) | Tail `1.0` (Full `E31` Tail) | Power Range `[min, max]` | `MDE_80%` (No Tail — assumes zero `±11..±15` tail) |
|---|---:|---:|---:|---:|---:|
| `pm10` | `0.97` | `0.99` | `0.99` | **`[0.97, 0.99]`** | `1.034` |
| `pm7` | `0.97` | `0.99` | `0.99` | **`[0.97, 0.99]`** | `1.034` |
| `pm8` | `0.97` | `0.98` | `0.99` | **`[0.97, 0.99]`** | `1.035` |
| `pm15` | `0.97` | `0.99` | `0.99` | **`[0.97, 0.99]`** | `1.036` |

*Note (`Steers 196, 211`):* The table above and §3 (plus Panel (b) of `fig_tol_exp_a_power_waterfall.png`) show **pre-Ruling-A** (equal-`q` Col-5) rates (`0.97–0.99` at `0%` false SB; `0.87` at `25%` false SB; `~0.53` at `30%` false SB). Under the locked **full-gate + Ruling-A** rule, the `0%`-false-SB full-gate PASS rate at real size and real `2.94` SB/C ratio is **`48/60 = 80%` (95% CI `68–88%`)**, and the `25%`-false-SB rate drops from **`87/100` (`0.87`) to `0/100` (`0.00`)** (see `docs/tol_exp_a_border_recovery_range.md`). In the border-status column of §3, `FAIL_BORDER_ARTEFACT` denotes **artefact or noisy single-border calls** (cannot be told apart from a border artefact or noisy single-border calls).

---

## 2. Exact Pre-Detection `MDE_80%` Summary (`Steer 186` Boundary Bounds, `tail = 0.0`, `R = 100`)

| Endpoint / Mask | Col 1 `MDE_80%` | Col 4 `MDE_80%` | **Col 5 Joint `MDE_80%`** | Col 5 Power at `OR = 1.05` |
|---|---:|---:|---:|---:|
| `bound_B_primary_ts` (`pm10`) | `<= 1.030` | `1.033` | **`1.034`** | `0.97` |
| `bound_B_primary_ts` (`pm7`) | `<= 1.030` | `1.034` | **`1.034`** | `0.97` |
| `bound_B_primary_ts` (`pm8`) | `<= 1.030` | `1.035` | **`1.035`** | `0.97` |
| `bound_B_primary_ts` (`pm15`) | `<= 1.030` | `1.036` | **`1.036`** | `0.97` |
| `singleton_1p1t` (`pm10`) | — | — | **`1.068`** | `0.55` |
| `unique_coord_inv_m` (`pm10`) | — | — | **`<= 1.050`** | `0.97` |
| `thinned_10kb` (`pm10`) | — | — | **`> 1.080`** | `0.00` |

---

## 3. Complete 5-Column Cumulative Waterfall (`bound_B_primary_ts`, `±10`, `tail = 0.0`, `R = 100`)

| Scenario | Pre-Det `OR` | Recov `OR_hat` | Col 1 | Col 2 | Col 3 | Col 4 | **Col 5** | Border Status Counts |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `S_null_OR1p00` | `1.000` | `1.0007` | `0.04` `[0.016, 0.098]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'AMBIGUOUS_BORDER_NOISE': 68, 'FAIL_BORDER_ARTEFACT': 29, 'PASS_BORDER': 3}` |
| `B_target_10p3_OR1p03` | `1.030` | `1.0281` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.75` `[0.657, 0.825]` | `0.70` `[0.604, 0.781]` | **`0.66` `[0.563, 0.745]`** | `{'FAIL_BORDER_ARTEFACT': 4, 'PASS_BORDER': 96}` |
| `B_target_10p3_OR1p04` | `1.040` | `1.0371` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.99` `[0.946, 0.998]`** | `{'FAIL_BORDER_ARTEFACT': 1, 'PASS_BORDER': 99}` |
| `B_target_10p3_OR1p05` | `1.050` | `1.0455` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.97` `[0.915, 0.990]`** | `{'FAIL_BORDER_ARTEFACT': 3, 'PASS_BORDER': 97}` |
| `B_target_10p3_OR1p08` | `1.080` | `1.0728` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.97` `[0.915, 0.990]`** | `{'FAIL_BORDER_ARTEFACT': 3, 'PASS_BORDER': 97}` |
| `B_target_10p3_neg_OR0p952` | `0.952` | `0.9579` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.97` `[0.915, 0.990]`** | `{'FAIL_BORDER_ARTEFACT': 3, 'PASS_BORDER': 97}` |
| `C_wrong_9p5_OR1p05` | `1.050` | `0.9975` | `0.10` `[0.055, 0.174]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'AMBIGUOUS_BORDER_NOISE': 60, 'FAIL_BORDER_ARTEFACT': 16, 'PASS_BORDER': 24}` |
| `C_wrong_11p0_OR1p05` | `1.050` | `1.0116` | `0.95` `[0.888, 0.978]` | `0.23` `[0.158, 0.322]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'AMBIGUOUS_BORDER_NOISE': 3, 'FAIL_BORDER_ARTEFACT': 1, 'PASS_BORDER': 96}` |
| `C_wrong_12p0_OR1p05` | `1.050` | `0.9862` | `0.98` `[0.930, 0.995]` | `0.54` `[0.443, 0.634]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 5, 'PASS_BORDER': 95}` |
| `C_mix50_10p3_9p5_OR1p05` | `1.050` | `1.0214` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 7, 'PASS_BORDER': 93}` |
| `C_jitter_pm2_10p3_OR1p05` | `1.050` | `1.0221` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 5, 'PASS_BORDER': 95}` |
| `C_jitter_pm2_10p3_OR1p08` | `1.080` | `1.0397` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.80` `[0.711, 0.867]` | `0.79` `[0.700, 0.858]` | **`0.77` `[0.678, 0.842]`** | `{'FAIL_BORDER_ARTEFACT': 2, 'PASS_BORDER': 98}` |
| `C_border_armS_sym_null` | `1.000` | `1.3860` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `C_border_asym_1border_null` | `1.000` | `1.2943` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_mix_1p01_tilt_0p02` | `1.010` | `1.0370` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.98` `[0.930, 0.995]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_mix_1p02_tilt_0p03` | `1.020` | `1.0600` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_mix_1p03_tilt_0p05` | `1.030` | `1.0992` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_noisy_sb_25pct_OR1p05` | `1.050` | `1.0460` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.87` `[0.790, 0.922]`** | `{'FAIL_BORDER_ARTEFACT': 13, 'PASS_BORDER': 87}` |
| `D_noisy_sb_60pct_OR1p05` | `1.050` | `1.0458` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_noisy_sb_75pct_OR1p05` | `1.050` | `1.0455` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.00` `[0.000, 0.037]`** | `{'FAIL_BORDER_ARTEFACT': 100}` |
| `D_noisy_sb_sparse_OR1p05` | `1.050` | `1.0453` | `0.93` `[0.863, 0.966]` | `0.12` `[0.070, 0.198]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** | `{'AMBIGUOUS_BORDER_NOISE': 46, 'FAIL_BORDER_ARTEFACT': 2, 'PASS_BORDER': 52}` |

### 3.1 Half-Tail (`0.5`) & Full `E31` Tail (`1.0`) Waterfall (`±10`)

| Tail | Scenario | Recov `OR_hat` | Col 1 | Col 2 | Col 3 | Col 4 | **Col 5** |
|---|---|---:|---:|---:|---:|---:|---:|
| `tail_0p5` | `S_null_OR1p00` | `1.0013` | `0.05` `[0.022, 0.112]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** |
| `tail_0p5` | `B_target_10p3_OR1p03` | `1.0277` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.72` `[0.625, 0.799]` | `0.69` `[0.594, 0.772]` | **`0.69` `[0.594, 0.772]`** |
| `tail_0p5` | `B_target_10p3_OR1p04` | `1.0364` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.97` `[0.915, 0.990]` | `0.96` `[0.902, 0.984]` | **`0.91` `[0.838, 0.952]`** |
| `tail_0p5` | `B_target_10p3_OR1p05` | `1.0460` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.99` `[0.946, 0.998]`** |
| `tail_0p5` | `B_target_10p3_OR1p08` | `1.0725` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.94` `[0.875, 0.972]`** |
| `tail_0p5` | `B_target_10p3_neg_OR0p952` | `0.9581` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.99` `[0.946, 0.998]`** |
| `tail_1p0` | `S_null_OR1p00` | `1.0013` | `0.03` `[0.010, 0.085]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | **`0.00` `[0.000, 0.037]`** |
| `tail_1p0` | `B_target_10p3_OR1p03` | `1.0285` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.74` `[0.646, 0.816]` | `0.73` `[0.636, 0.807]` | **`0.71` `[0.615, 0.790]`** |
| `tail_1p0` | `B_target_10p3_OR1p04` | `1.0365` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.99` `[0.946, 0.998]` | **`0.99` `[0.946, 0.998]`** |
| `tail_1p0` | `B_target_10p3_OR1p05` | `1.0464` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.99` `[0.946, 0.998]`** |
| `tail_1p0` | `B_target_10p3_OR1p08` | `1.0726` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`1.00` `[0.963, 1.000]`** |
| `tail_1p0` | `B_target_10p3_neg_OR0p952` | `0.9586` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`0.98` `[0.930, 0.995]`** |
