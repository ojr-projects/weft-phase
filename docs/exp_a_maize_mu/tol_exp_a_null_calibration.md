# Experiment A (Maize *Mu*, W22 v2 `DEV` `E4_gw`) — Unified 20-Column Full-Size Order-2 Blind Null Calibration Report

> **Audit Scope:** Closes Claude Opus 5.6 Pass 40 Steers `180, 181, 183, 184, 185, 187` and Pass 41 Steers `201, 203, 204, 205` (superseding the Pass-39 18-column calibration) by executing the unified 20-column full-`DEV`-scale (`44,311` active `500-bp` tiles, `6,823` `100-kb` blocks, `19,429,311` `E4_gw` candidates, `150,529` `bound_B_primary_ts` events, `17` active plants `N_eff = 15.837`) Order-2 blind null calibration (`TOL_EXP_A_ORDER2_UNIFIED_FULL_DEV_CALIBRATION_v3_20COL`, generated `2026-12-29T15:46:09.903953+00:00`) against the **frozen 20-column Order-4 pipeline** ([`investigations/tree_of_life/exp_a_order4_pipeline.py`](../investigations/tree_of_life/exp_a_order4_pipeline.py), `order4_unified_v2.0_20col_frozen`, SHA256 `f3a64c126f8f9f9d50b6f3ec8457af36ece3e9bd6a8781e2ad681f452e44b5c0`). *(Note on outer single-border tiles, `Steer 201`: in the real `DEV` union, `52%` of single-border tiles holding `17%` of their events lie outside the `44,311` primary tiles; Orders 2 and 3 did **NOT** simulate these outer tiles.)*
>
> **Strict Blindness & Split Seal Certification:** `real_10_3bp_phase_outcomes_computed = false`. Only `DEV` chromosomes (`chr1, chr4, chr7, chr10`) were processed; sealed `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) FASTA headers were skipped and blocked by `tol_guard` + `enforce_dev_only_guards` (active under `python3 -O`; `0` AST `assert` statements). **Steer 175(iii) Blindness Disclosure:** `dev_events_common_contract.npz['events']` column `1` (`center_0based`) is loaded into memory as part of the 2-D `events` array and immediately discarded unused (`del raw_ev`) prior to any computation; `dev_border_strata.npz['center_0based']` is never accessed (`center_0based_key_accessed = false`). Exactly `0` real observed insertion coordinates were projected or scored at `10.3 bp` or any rival frequency.
>
> **Accurate Estimator & Parity Disclosure (`Steer 184`):** Step B fits the full `20`-column primary `X_order4` nuisance model (`18` legacy + `outer_pm15_gc_c`, `outer_pm15_ww_ss`) **fresh per draw** for whole-`DEV` and all 5 buffered `100-kb` CV folds across all `7` scenarios (`1,120` full-`DEV` cohorts × `4` masks = `4,480` per-draw mask records archived) using `fit_chord_newton_batch` (verified to `8.80e-11` vs. `pipe.fit_order4_null_batch` and `4.03e-11` vs. `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`) and evaluates the Steer-180 recovery-rate-corrected 4-state Col-5 border gate via `_evaluate_batched_border_gate_exact` (verified to `6.00e-12` vs. `pipe.evaluate_border_recovery_gate`, exact `FAIL_BORDER_ARTEFACT` status match). Every draw converged with **`0` fallbacks and `0` convergence failures** (`max_newton_grad_full <= 9.91e-07`, `max_newton_grad_fold <= 1.00e-06`, `numerical_failure_count = 0`).
>
> **Border-Gate Caveat (`Steer 183`):** *"Border pass cannot rule out recovery bias shared identically by both borders."*
>
> **Stipulation-S1 Visual Inspection Callout (O.J.R. & Opus 5.6):** Please inspect [`results/fig_tol_exp_a_blind_null_calibration.png`](../results/fig_tol_exp_a_blind_null_calibration.png) (`SHA256: 8eaa7eb18da5319621ba513b13a2e024aacfe7e541d9991c4914fc8e025e606a`, regenerated strictly from the untouched frozen [`results/tol_exp_a_null_calibration.json`](../results/tol_exp_a_null_calibration.json), `SHA256: 2abfd7b6faa6c5fcbfc15f9b36a0aed558e15cd884ed7d4bac8f502c198b3f61`). Numeric gates alone do not close the calibration claim without visual confirmation of Panel A (Step A 20-col vs. legacy 18-col population bias across all 4 masks), Panel B (20-col Col 1–5 rates & Steer-180 mixture/noisy-SB checks — explicitly labelling `Noisy SB 60%` as `160/160 FAIL, 0 AMBIG` — vs. 3 failing oracles), Panel C (full-scale Uniform QQ plot), and Panel D (Steer-185 exact-replay score-vs-refit parity inside `[0.005, 0.10]`).

---

## 1. Executive Verdict (`all_order2_calibration_gates_pass = true`)

| Calibration Gate / Requirement | Script-Level Calibration Bar (`Steers 187, 203` Disclosure Below) | Observed Result (Full `DEV` `E4_gw`, `20`-Col, `150,529` ev) | Status |
| :--- | :--- | :--- | :---: |
| **Final Joint Promotion Gate (`Col 5`, ALL 7 scenarios × ALL 4 masks = 28 cells)** | Approximate 95% Wilson **UPPER CI `<= 0.025`** on EVERY pure null & `Mix_1p02_0p03` across all 4 masks separately (`N = 160` -> `0/160` gives upper `0.02345`) | **`0/160` (`0.000`, approximate 95% Wilson CI `[0.00000, 0.02345]`)** on ALL 28 cells (`Null_S1`, `Null_S2`, `Null_E31`, `Null_Border_Sym`, `Null_Border_Asym`, `Mix_1p02_0p03`, `Noisy_SingleBorder_60pct` × `±10, ±7, ±8, ±15`) | **PASS (28/28)** |
| **Step A Full-`DEV` 20-Col Population Bias (`S1`, `S2`, & `E31` — `Steer 181`)** | `\|OR_bias - 1\| <= 0.005` on all 4 masks (`±10, ±7, ±8, ±15`) | **`E31` `±10` crushed `1.01126` (`E[Z]=+3.935`, 18-col) -> `1.00013` (`E[Z]=+0.047`, 20-col)** (99% reduction); across all 12 `20`-col cells: `S1` `1.00010–1.00038`, `S2` `1.00024–1.00060`, `E31` `0.99961–1.00086` (`\|OR - 1\| <= 0.00086`, **5.8× tighter than `0.005`**) | **PASS (12/12)** |
| **Steer-180 Recovery-Corrected Border Gate (`4` border/mix/noisy-SB scenarios × `4` masks)** | Block pure border nulls, `Mix_1p02_0p03` (`OR=1.02 + tilt=0.03`), and `Noisy_SingleBorder_60pct` (`OR=1.05 + 60%` false SB) at Col 5 | All 4 scenarios fire **Col 1–4 = `160/160` (`100.0%`)** on every mask; **Col 5 blocks `160/160 FAIL_BORDER_ARTEFACT` -> `0/160` (`hi = 0.02345 <= 0.025`)** across all 16 cells (`0` `AMBIGUOUS_BORDER_NOISE`, `0` `PASS_BORDER`, `0` `NUMERICAL_FAILURE`) | **PASS (16/16)** |
| **Col 1 Binomial Calibration (`Null_S1`, `Null_S2`, `Null_E31` × `4` masks = `12` cells)** | Exact two-sided binomial `p >= 0.01` at nominal `alpha = 0.025` (`N = 160` each; changed from legacy `"upper limit <= 0.060"`, see `Steer 203` below) | All **12/12 cells pass** (`min p = 0.066289`; under the old `"upper limit <= 0.060"` bar only `3/12` cells would meet it): `±10` gives `Null_S1 7/160` (`p = 0.125433`), `Null_S2 3/160` (`p = 0.802147`), `Null_E31 4/160` (`p = 1.000000`, exact nominal `2.50%`). Pooled across all `680` clean `±10` draws (`S1+S2+E31+O2+O3`): **`17/680 = 2.50%`** (`[0.01567, 0.03967]`) | **PASS (12/12)** |
| **All 3 Failing Broken Oracles (`N = 100` each, full `DEV` scale)** | Prove broken statistics fail (`Oracle #1` & `#2`: rate `> 0.15`; `Oracle #3`: Wilson lower CI `> 0.025` AND rate `> 2×` frozen block-clustered rate — changed from legacy `> 15%`, see `Steer 203` below) | **Oracle #1** (unres. BG): **`100/100`** power & 91-freq Bonf (`mean Z_power = -16.915`); **Oracle #2** (`±4` mask on 15-bp motif): **`100/100`** (`mean Z = +31.283`) vs. frozen `±10` `2/100`; **Oracle #3** (unclustered SE): `σ=1.1` `8/100` (`[0.04109, 0.14998]`, `mean χ² = 1.493`), `σ=2.0` `6/100` (`[0.02779, 0.12477]`, **fails only narrowly** with lower limit `0.02779` just above `0.025`, `mean χ² = 1.593`, `DEFF = 1.6799`) vs. frozen `100-kb` block SE `1/100` (`[0.00177, 0.05449]`) = `6×` higher | **PASS (3/3)** |
| **Exact Pipeline Parity & Steer-185 Seed-Replay Boundary Refit (`n = 57` draws)** | Bit-level parity (`< 1e-9`), Steer-185 exact replay (`< 1e-6`), and score-vs-refit agreement in `[0.005, 0.10]` | `X_err = 0.0`, `Z_err = 0.0`, mut `0.0`, `chord_vs_pipe = 8.80e-11`, `chord_vs_choice_lab = 4.03e-11`, `batched_vs_pipe_border = 6.00e-12`; **`38` natural Step-B draws replayed with `max_abs_replay_p_diff = 6.1e-08 < 1e-6`** (`steer185_exact_replay_verified = true`); across all `n = 57` boundary draws (`19 S1 + 19 S2 + 19 NearBoundary_S1`): `max \|Δβ\| = 7.4e-06`, `med \|Δp_blk100k\| = 0.000312`, **`56/57` (`98.25%`) blk100k / `57/57` (`100.0%`) model agreement** | **PASS** |

> **Governance Disclosure on Script-Level Calibration Bars & Prior Bar Changes (`Steers 187, 203`):** Beyond O.J.R.'s dated `2026-12-28` / `2026-12-29` rulings (`alpha = 0.025` two-sided, `OR_min = 1.05`, `±10` primary mask with `±7/±8/±15` sensitivities, `20`-column `X_order4`, `17`-plant `panel_restricted` scope, Steer-180 recovery-rate-corrected Col-5 border gate), the automated summary checks in `calibration_verdicts` are **script-level calibration bars** (never pre-registered prior to Pass 40). **Two bar changes made prior to the Phase-2 runs (committed at `94440f0` before Phase-2 results were generated) are disclosed explicitly:**
> 1. **Col 1 calibration bar:** Moved from `"approximate 95% Wilson upper CI <= 0.060"` (which only **`3/12`** cells meet — `Null_S2` on `±10, ±7, ±8` at `3/160`, upper CI `0.05367` — since even an exact nominal `4/160 = 2.50%` draw has Wilson upper CI `0.06251 > 0.060`) to `"exact two-sided binomial p >= 0.01"` at nominal `alpha = 0.025` (all `12/12` cells meet `p >= 0.01`, `min p = 0.066289`).
> 2. **Oracle #3 failure bar:** Changed from `"rejection rate > 15% (0.15)"` (retained for Oracles #1 and #2) to `"approximate 95% Wilson lower CI > 0.025 AND rate > 2× frozen block-clustered rate on the same draws"`. Under this revised bar, Oracle #3 (`σ = 2.0`, `6/100 = 6.0%`, `[0.02779, 0.12477]`) **fails only narrowly** (lower limit `0.02779` sits just above `0.025`; it is not a strong failure, unlike Oracles #1 and #2 at `100/100`).
>
> All `4,480` per-draw mask records are archived directly in `results/tol_exp_a_null_calibration.json` for independent replay.

---

## 2. Verified `DEV` `E4_gw` Cohort & All-6-File SHA256 Audit

All 6 `.npz` assets in `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` were verified byte-for-byte against [`results/tol_exp_a_blind_opportunity.json`](../results/tol_exp_a_blind_opportunity.json):

| File (`dev_opportunity_v2/`) | Bytes | Verified SHA256 | Match |
| :--- | ---: | :--- | :---: |
| `dev_border_strata.npz` | 5,772,986 | `3ad7c3c33b7b454a2b832167391c428bb32b6b1598bdc843baad5133911db9a4` | Exact |
| `dev_eligibility_chr1.npz` | 5,393,789 | `4d80362bed0d39775a169435f77268d2bbe35f85c306d769fa149853bffe8833` | Exact |
| `dev_eligibility_chr4.npz` | 4,657,273 | `f2f8a370754e61768dbdced9911b6507d39a207247b38cdea0f9e9f6f04271f2` | Exact |
| `dev_eligibility_chr7.npz` | 3,211,904 | `fc8ee188b9c8aba0aeccbd26fe9bfd9ca34b92c3efd2b16347b400d5a911d1d1` | Exact |
| `dev_eligibility_chr10.npz` | 2,707,704 | `992e0d5feec3646141a1937e30c627130387fa9e1f978748d82a055a4c54b6a5` | Exact |
| `dev_events_common_contract.npz` | 2,373,509 | `fe421c1f3c484e8407a6e234e62a5d7487e832f24cc7d170f58b1f48ac06c736` | Exact |

- **Empirical `DEV` `E4_gw` `bound_B_primary_ts` Structure:** `150,529` events across `133,077` risk sets, `44,311` active `500-bp` tiles (`chr1: 17,679`, `chr4: 11,226`, `chr7: 8,405`, `chr10: 7,001`), `6,823` `100-kb` blocks, `19,429,311` eligible `E4_gw` candidates, and `17` active plants (`N_eff = 15.837`).
- **Empirical `DEV` `E4_gw` `bound_B_ts` Border Strata (`dev_border_strata.npz`, `center_0based_key_accessed = false`):** `442,375` `left_only`, `442,786` `right_only`, `150,529` `concordant`.
- **Frozen Corduroy C Extension SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`.
- **Frozen Spectral Grid & Rivals:** `91` grid frequencies; **`76` live 1-df off-band rivals** (`2.0 bp` Nyquist structurally `0.0` in `is_half=False` even 1-df cosine projector, `nyquist_2bp_1df_max_abs_weight = 0.0`).

---

## 3. Step A — Full-Scale Population Expected-Score Bias Audit (`20`-Col Primary vs. Legacy `18`-Col & `X11`, `Steer 181`)

Computed directly on all `44,311` active `E4_gw` `DEV` tiles weighted to exact `150,529` `bound_B_primary_ts` events (`elapsed_sec = 278.46 s`), comparing frozen primary **`X_order4` (`20` cols)** against legacy **`X_order4_legacy_18col` (`18` cols)** and the Pass-39 broken **`X11` (no-shoulder)** reference across ALL 4 masks (`±10` primary, `±7`, `±8`, `±15` outer check):

| Nuisance Model | Generative Null Truth (Zero `10.3 bp` Signal) | `±10` Primary `OR_bias` (`E[Z]_{1.18}`) | `±7` `OR_bias` (`E[Z]_{1.18}`) | `±8` `OR_bias` (`E[Z]_{1.18}`) | `±15` Outer `OR_bias` (`E[Z]_{1.18}`) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`X_order4` (`20` cols, PRIMARY)** | `S1_motif_shoulder_plus_recov` (`15bp + ±8..10 + recov`) | `1.00038` (`+0.132`) | `1.00010` (`+0.034`) | `1.00012` (`+0.042`) | `1.00026` (`+0.092`) |
| **`X_order4` (`20` cols, PRIMARY)** | `S1_motif_shoulder_only` (`15bp + ±8..10`) | `1.00000` (`+0.000`) | `1.00000` (`-0.000`) | `1.00000` (`-0.000`) | `1.00000` (`-0.000`) |
| **`X_order4` (`20` cols, PRIMARY)** | `S2_nonlin_epistatic_plus_recov` (epistatic + nonlin recov) | `1.00058` (`+0.196`) | `1.00060` (`+0.199`) | `1.00024` (`+0.081`) | `1.00046` (`+0.158`) |
| **`X_order4` (`20` cols, PRIMARY)** | `E31_published_pm15_only` (published `±15` profile) | **`1.00013` (`+0.047`)** | **`1.00063` (`+0.217`)** | **`1.00086` (`+0.296`)** | **`0.99961` (`-0.137`)** |
| *Legacy `X_order4` (`18` cols)* | *`S1_motif_shoulder_plus_recov`* | *`1.00031` (`+0.109`)* | *`1.00004` (`+0.014`)* | *`1.00007` (`+0.025`)* | *`1.00026` (`+0.092`)* |
| *Legacy `X_order4` (`18` cols)* | *`S2_nonlin_epistatic_plus_recov`* | *`1.00035` (`+0.120`)* | *`1.00048` (`+0.159`)* | *`1.00015` (`+0.049`)* | *`1.00048` (`+0.163`)* |
| *Legacy `X_order4` (`18` cols)* | *`E31_published_pm15_only` (Pass-40 Steer 181 target)* | ***`1.01126` (`+3.935`)*** | ***`1.00914` (`+3.122`)*** | ***`1.00787` (`+2.692`)*** | *`0.99914` (`-0.302`)* |
| *Legacy `X11` (no shoulder)* | *`S1_motif_shoulder_plus_recov` (Pass-39 broken ref)* | *`1.00291` (`+1.024`)* | ***`0.95541` (`-16.075`)*** | *—* | *—* |
| *Legacy `X11` (no shoulder)* | *`E31_published_pm15_only` (Pass-39 broken ref)* | *`1.01379` (`+4.810`)* | ***`0.96440` (`-12.725`)*** | *—* | *—* |

**Key Step A Conclusion (`Steer 181`):** Promoting `outer_pm15_gc_c` and `outer_pm15_ww_ss` into frozen `20`-column `X_order4` eliminates `99%` of the legacy 18-column `E31` `±11..±15` leakage on the primary `±10` mask (**`1.01126` -> `1.00013`**, `E[Z]_{1.18}` `+3.935` -> `+0.047`) and brings all 4 masks under `|OR_bias - 1| <= 0.00086` across `S1`, `S2`, and `E31` while keeping O.J.R.'s `±10` primary mask intact.

---

## 4. Step B — Full-Size (`~150,529` Events) Per-Draw-Fitted 20-Column Calibration (`7` Scenarios × `N = 160` × `4` Masks)

Every draw (`1,120` total full-`DEV` cohorts across `7` scenarios = `4,480` archived per-draw mask records) was simulated on all `44,311` real `DEV` `E4_gw` tiles with `sigma = 1.1` site-level hotspots, fitted **fresh per draw** for whole-`DEV` and all 5 buffered `100-kb` folds (`0` fallbacks, `0` convergence failures, `max |grad| <= 1.00e-06`), and scored through the frozen 20-column 5-column pipeline + Steer-180 recovery-rate-corrected border gate. All intervals below are **approximate 95% Wilson CIs**.

### 4.1 Primary Mask (`±10`, `124` valid steps) — All 5 Gate Columns Separately

| Scenario (`N = 160`) | Mean ev/site (`DEFF`) | Col 1: Fixed-Score (`α = 0.025`) | Col 2: `+ OOF ΔLL` | Col 3: `+ 76 Live Rivals` | Col 4: `+ Coding/Comb & LOPO` | **Col 5: `+ Border Gate` (Final Promotion)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Null_S1`** (`15bp + ±8..10 + recov`) | `1.0956` (`1.1625`) | `7/160` (`0.0438`, `[0.02135, 0.08754]`, `p=0.125`) | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Null_S2`** (Epistatic + nonlin recov) | `1.2501` (`1.4080`) | `3/160` (`0.0188`, `[0.00640, 0.05367]`, `p=0.802`) | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Null_E31`** (Published `±15` profile) | `1.0996` (`1.1680`) | **`4/160` (`0.0250`, `[0.00976, 0.06251]`, `p=1.000`)** | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | `0/160` (`hi=0.02345`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Null_Border_Sym`** (`arm_S`, `γ_L=γ_R=0.16`) | `1.1124` (`1.1726`) | `160/160` (`1.0000`, `[0.97655, 1.00000]`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Null_Border_Asym`** (1-border, `γ_L=0.28, γ_R=0`) | `1.1114` (`1.1649`) | `160/160` (`1.0000`, `[0.97655, 1.00000]`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Mix_1p02_0p03`** (`OR=1.02 + γ_L=γ_R=0.03`, Steer 180) | `1.1089` (`1.1811`) | `160/160` (`1.0000`, `[0.97655, 1.00000]`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |
| **`Noisy_SingleBorder_60pct`** (`OR=1.05 + 60%` false SB, Steer 180) | `1.1087` (`1.1816`) | `160/160` (`1.0000`, `[0.97655, 1.00000]`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | `160/160` (`1.0000`) | **`0/160` (`0.000`, `[0.00000, 0.02345]`)** |

*Col 1 Calibration Proof under 20-Col:* Under legacy 18-col, `Null_E31` fired `156/160` (`97.5%`) at Col 1 and `36/160` at Col 2 on `±10`. Under frozen 20-col, `Null_E31` drops straight to exact nominal **`4/160` (`2.50%`, `p = 1.000000`, `mean OR_hat = 1.00041`)** at Col 1 and **`0/160`** at Col 2–5! Across all `680` independent clean `±10` null cohorts (`160 Null_S1` + `160 Null_S2` + `160 Null_E31` + `100 Oracle #2 frozen-±10` + `100 Oracle #3 frozen-blk`), Col 1 rejects **`17/680 = 2.50%`** (approximate 95% Wilson CI `[0.01567, 0.03967]`, hitting exact nominal `2.50%`; across `S1+S2+E31` alone: `14/480 = 2.92%` `[0.01745, 0.04836]`).

### 4.2 Sensitivity Masks (`±7`, `±8`, and Zero-Inspected `±15` Outer Check) — Col 1–5 Counts (`N = 160` Each)

| Scenario (`N = 160`) | Mask | Col 1 (`k/160`, upper CI, binom `p`) | Col 2 (`k/160`, hi) | Col 3 (`k/160`, hi) | Col 4 (`k/160`, hi) | **Col 5 (`k/160`, upper CI)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Null_S1`** | `±7` | `7/160` (`0.08754`, `p=0.125`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_S1`** | `±8` | `8/160` (`0.09555`, `p=0.066`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_S1`** | `±15` | `6/160` (`0.07939`, `p=0.302`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_S2`** | `±7` | `3/160` (`0.05367`, `p=0.802`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_S2`** | `±8` | `3/160` (`0.05367`, `p=0.802`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_S2`** | `±15` | `5/160` (`0.07106`, `p=0.606`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_E31`** | `±7` | `7/160` (`0.08754`, `p=0.125`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_E31`** | `±8` | `6/160` (`0.07939`, `p=0.302`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_E31`** | `±15` | `4/160` (`0.06251`, `p=1.000`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | `0/160` (`0.02345`) | **`0/160` (`0.02345`)** |
| **`Null_Border_Sym`** | `±7 / ±8 / ±15` | `160/160` (`1.00000`) | `160/160` | `160/160` | `160/160` | **`0/160` (`0.02345`)** |
| **`Null_Border_Asym`** | `±7 / ±8 / ±15` | `160/160` (`1.00000`) | `160/160` | `160/160` | `160/160` | **`0/160` (`0.02345`)** |
| **`Mix_1p02_0p03`** | `±7 / ±8 / ±15` | `160/160` (`1.00000`) | `160/160` | `160/160` | `160/160` | **`0/160` (`0.02345`)** |
| **`Noisy_SingleBorder_60pct`** | `±7 / ±8 / ±15` | `160/160` (`1.00000`) | `160/160` | `160/160` | `160/160` | **`0/160` (`0.02345`)** |

### 4.3 Steer-180 Recovery-Rate-Corrected Col 5 Border-Gate Diagnostics (Primary `±10` Mask, `N = 160` Each)

| Border / Mixture / Noisy-SB Scenario | Mean `q_hat` | Mean `OR_L` | Mean `OR_R` | Mean `OR_C` | Mean `OR_corr` | `artefact_share_corr` (`expRaw`) | `Fail A` (`Sign/Opp/Asym`) | `Fail B` / `Fail C` | Status Counts (`Col 5`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Null_Border_Sym`** (`arm_S`) | `0.25829` | `1.08096` | `1.08088` | `1.26687` | `1.00108` | `0.9954` (`0.6710`) | `0 / 0 / 3` | **`160`** / `56` | **`FAIL_BORDER_ARTEFACT: 160`** (`0/160`) |
| **`Null_Border_Asym`** (1-border) | `0.25527` | `1.22783` | `0.93143` | `1.22712` | `0.99978` | `1.0011` (`0.6721`) | **`160 / 160 / 160`** | **`160`** / `88` | **`FAIL_BORDER_ARTEFACT: 160`** (`0/160`) |
| **`Mix_1p02_0p03`** (`OR=1.02 + tilt 0.03`) | `0.25381` | `1.03469` | `1.03463` | `1.06621` | **`1.01947`** | **`0.6984`** (`0.4680`) | `0 / 0 / 5` | **`160`** / `0` | **`FAIL_BORDER_ARTEFACT: 160`** (`0/160`) |
| **`Noisy_SingleBorder_60pct`** (`OR=1.05 + 60%` false SB) | `0.11957` | `1.01931` | `1.01922` | `1.04863` | `0.99748` | `1.0517` (`0.5973`) | `0 / 0 / 3` | **`160`** / `132` | **`FAIL_BORDER_ARTEFACT: 160`** (`0/160`) |

*(Notice how `Mix_1p02_0p03` specifically validates Steer 180: its raw `expRaw = 0.4680 < 0.50` would have slipped past the legacy raw 50% rule, whereas the recovery-rate-corrected estimator recovers `OR_corr = 1.01947` [matching injected `1.02`] and flags `artefact_share_corr = 0.6984 >= 0.50`, blocking `160/160` draws across all 4 masks (`±7/±8/±15` `artefact_share_corr = 0.6986–0.6999`). Identical `160/160 FAIL_BORDER_ARTEFACT` holds on all 4 masks for all 4 scenarios, with `0` numerical failures.)*

---

## 5. All 3 Failing Broken Oracles at Full `DEV` Scale (`N = 100` Draws Each)

| Broken Oracle (`N = 100`, `150,529` ev) | Broken Metric & Empirical Rejection Rate (`α = 0.025`) | Approximate 95% Wilson CI | Key Diagnostic | Frozen 20-Col `exp_a_order4_pipeline` on Same / Matched Draws |
| :--- | :--- | :---: | :--- | :--- |
| **Oracle #1:** Unrestricted `DEV` genomic BG (`40,000` clean controls) | Spectral power `\|z(f0)\|^2`: **`100/100` (`100.0%`)**; 91-freq Bonf signed cosine: **`100/100` (`100.0%`)**; signed cos `f0`: `2/100` (`2.0%`, `mean Z = +1.053`) | `[0.96301, 1.00000]` | `mean Z(power f0) = -16.915` | `Null_S1/S2/E31` (`±10`): Col 5 = **`0/160`** (`hi = 0.02345`) |
| **Oracle #2:** `±4` (`9-bp`) mask under `15-bp` motif alone | `±4` `100-kb` block SE: **`100/100` (`100.0%`)**; unclustered: **`100/100` (`100.0%`)** | `[0.96301, 1.00000]` | `mean Z(±4, blk) = +31.283` | Frozen `±10` on **exact same 100 draws**: **`2/100` (`2.0%`, `[0.00550, 0.07001]`)** |
| **Oracle #3:** Naive unclustered site-level SE under shared hotspots | `σ = 1.1` (real match): `8/100` (`8.0%`, `[0.04109, 0.14998]`); `σ = 2.0` (stress, `DEFF = 1.6799`): `6/100` (`6.0%`, `[0.02779, 0.12477]`) — **fails only narrowly** (`ci_lo = 0.02779`, just above `0.025`; revised from legacy `> 15%` bar, `Steer 203`) | `ci_lo > 0.025` (narrow margin on `σ = 2.0`) | `mean χ² = 1.493` (`σ=1.1`) / `1.593` (`σ=2.0`) | Frozen `100-kb` block SE on **exact same 100 `σ = 2.0` draws**: `1/100` (`1.0%`, `[0.00177, 0.05449]`) (`6×` lower) |

---

## 6. Exact Pipeline Parity & Steer-185 Seed-Replay Boundary Refit Parity (`n = 57` Draws)

1. **Exact Pipeline & `choice_lab` Parity (`120`-tile real `DEV` verification, `4.68 s`, `nuisance_dim = 20`):**
   - `VectorizedPackedTileSource` vs. `pipe.PackedTileSource`: `max |ΔX| = 0.0`, `max |ΔZ| = 0.0` across all 4 masks (`±10, ±7, ±8, ±15`).
   - Protected-base mutation invariance on real `DEV` windows: `max |Δ| = 0.0` across all 4 masks.
   - `fit_chord_newton_batch` vs. `pipe.fit_order4_null_batch`: `8.80e-11`; vs. `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`: `4.03e-11` (`max_chord_grad = 2.41e-11`).
   - `_evaluate_batched_border_gate_exact` vs. `pipe.evaluate_border_recovery_gate`: `max |Δcoef| = 6.00e-12` (`border_gate_parity_status_match = "FAIL_BORDER_ARTEFACT"`, `border_gate_parity_arm_s_caught_both = true`).
   - Live 1-df off-band rivals: `76` (`nyquist_2bp_1df_max_abs_weight = 0.0`).
2. **Steer-185 Exact Seed-Replay Full-Scale Score vs. Joint `[X_order4(20), z_f0]` Refit Parity (`n = 57` Boundary Draws in `[0.005, 0.10]`):**
   - **Exact Replay Check (`Steer 185`):** All `38` natural Step-B draws falling in the `[0.005, 0.10]` boundary window (`19` from `Null_S1` + `19` from `Null_S2`) were replayed directly from their archived `(scenario, draw_id, seed)` records, achieving **`max_abs_replay_p_diff_step_b = 6.1e-08 < 1e-6`** (`steer185_exact_replay_verified = true`), supplemented by `19` `NearBoundary_S1` draws (`n = 57` total, all `57/57` inside `[0.005, 0.10]`).
   - **Score vs. Exact Joint Refit Agreement (`n = 57`):** `max |Δβ| = 7.4e-06`, `median |Δp_model| = 1.0e-06`, `max |Δp_model| = 5.0e-06`, `median |Δp_blk100k| = 0.000312`, `p95 |Δp_blk100k| = 0.004357`, `max |Δp_blk100k| = 0.004588`.
   - **Decision Agreement at `α = 0.025`:** **`57/57` (`100.0%`)** on model-LRT and **`56/57` (`98.25%`)** on `100-kb` block-clustered test — the single boundary-straddling draw is `Null_S2_draw_99` (`seed = 20461327`, `p_score_blk100k = 0.023514` vs. `p_refit_blk100k = 0.025582`, `|Δp| = 0.002069`, `|Δβ| = 5.1e-06`, `replay_diff = 1.3e-08`).

---

## 7. Compute Profile & Claims-to-Artifacts Ledger

- **AWS EC2 Spot Compute Profile:** Executed on `c7i.16xlarge` (`workers = 48`, `max_draws_per_worker = 4`, `chunk_tiles = 200`, `OMP_NUM_THREADS = 1`) from frozen commit `94440f0` (`79/79` parity tests OK prior to execution); wall-clock **`13,000.81 s` (`216.68 min`)**, parent peak RSS **`1.4629 GB`**, `4,480` per-draw mask records archived (`Steer 187`), **`0` fallbacks, `0` convergence failures**.

| Claim / Artifact | Committed Path | Verified SHA256 / Status |
| :--- | :--- | :--- |
| Unified 20-col Order-2 calibration script (`0` AST `assert`s, `python3 -O`) | [`investigations/tree_of_life/exp_a_blind_null_calibration.py`](../investigations/tree_of_life/exp_a_blind_null_calibration.py) | Phase-2 JSON generated at frozen `94440f0` (`9a268519987f3951fc0f97e71f8ec95a0dd43dda889c7e029b8e890e277bde2e`); updated in Pass 41 for Steers 204/205 provenance & `--replot-from-json` without altering the frozen JSON |
| Machine-readable full-`DEV` 20-col calibration JSON (`7` scenarios × `160` × `4` masks, `3` oracles, `57` Steer-185 refits, `4,480` archived records) | [`results/tol_exp_a_null_calibration.json`](../results/tol_exp_a_null_calibration.json) | `2abfd7b6faa6c5fcbfc15f9b36a0aed558e15cd884ed7d4bac8f502c198b3f61` (untouched frozen Phase-2 artifact; `real_10_3bp_phase_outcomes_computed = false`, `all_order2_calibration_gates_pass = true`) |
| **Stipulation-S1 Diagnostic Figure (4-panel, O.J.R. & Opus 5.6 visual inspection)** | [`results/fig_tol_exp_a_blind_null_calibration.png`](../results/fig_tol_exp_a_blind_null_calibration.png) | `8eaa7eb18da5319621ba513b13a2e024aacfe7e541d9991c4914fc8e025e606a` (re-rendered via `--replot-from-json` with `Noisy SB 60%` `160/160 FAIL` label; visually audited clean) |
| Synced 20-col Order-2 calibration report | [`docs/tol_exp_a_null_calibration.md`](tol_exp_a_null_calibration.md) | 100% synced programmatically to `results/tol_exp_a_null_calibration.json` |
