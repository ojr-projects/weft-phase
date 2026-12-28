# Tree-of-Life Experiment A (Maize *Mu*) — Order 3 Blind Power Waterfall & Paired 3-Stage Ascertainment Censoring Diagnostic

- **Audit Version:** `TOL_EXP_A_ORDER3_POWER_WATERFALL_v1`
- **Generated UTC:** `2026-12-28T12:31:48.529612+00:00`
- **Regenerating Script:** [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py)
- **Verified JSON Artifact:** [tol_exp_a_power_waterfall.json](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/tol_exp_a_power_waterfall.json)
- **Stipulation-S1 Diagnostic Plot:** [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) *(O.J.R. visual inspection requested per Standing Rule 11 before freezing any Order-3 alignment/sizing decision.)*
- **Split & Lock Governance:** `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY (`VAL_DEV` = `chr2, chr5, chr8` and `VAULT_FINAL` = `chr3, chr6, chr9` hard-refused at startup, FASTA parsing, and cache load by [tol_guard.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/tol_guard.py)); `0` AST `assert` statements; verified cleanly under `python3 -O`.
- **Frozen Engine SHA256:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (untouched).
- **Structural Phase Blindness:** `real_10_3bp_phase_outcomes_computed = false`, `observed_event_coords_column_dropped_on_load = true`. Column 1 (`center_0based`) of `dev_events_common_contract.npz` is explicitly dropped on load; every simulated outcome `Y_sim` is generated strictly on real W22 v2 `DEV` `E4`-eligible candidate supports after verifying all 5 SHA256 digests in `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` against [tol_exp_a_blind_opportunity.json](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/tol_exp_a_blind_opportunity.json).
- **Compute Footprint:** `OMP_NUM_THREADS=4`, total runtime `1258.33 s` (`20.97 min`), peak RSS `3.2086 GB` (`< 3.5 GB` cap).

---

## Executive Verdict (Order 3 · Size and Freeze — 100% Blind to Real `10.3 bp` Outcomes)

1. **Where Power Is Lost:** At two-sided `alpha = 0.025` (`z = 2.241403`, preserving the `Exp A`/`Exp B` allocation with no recycling), **Col 1 (`Fixed-score test`)** reaches `100%` power at `OR = 1.02` across both `bound_B_primary` (`153,424` events; `135,458` informative `bio × tile` sets; `44,821` active tiles; `6,840` `100-kb` blocks; `17` plants) and `singleton_1p1t` (`75,742` events; `72,597` sets; `39,336` tiles; `6,721` blocks). The dominant power bottleneck is **Col 3 (`+ Beats competing periods`)** against the full `91`-frequency (`77` off-band rivals, explicitly including the `[9.0, 10.0]` and `[10.6, 11.5]` gaps) competitor grid with per-resample rival re-selection:
   - **`bound_B_primary` (`±7` primary mask):** `MDE_80%` jumps from `OR = 1.01576` (Col 1) to **`OR = 1.02916` (Col 4 joint)** — clearing `80%` joint power at `OR = 1.03` (`86%`, 95% Wilson CI `[77.86%, 91.47%]`) and reaching `100%` (`[96.30%, 100.00%]`) at `OR = 1.05` and `1.08` (and `100%` with `100%` negative sign recovery at `OR = 1/1.05 = 0.95238`). Under `±10` sensitivity, `MDE_80%` Col 4 is nearly identical at **`1.02959`** (`83%` at `OR = 1.03`, `100%` at `1.05`).
   - **`singleton_1p1t` (`±7` primary mask):** `MDE_80%` Col 4 degrades to **`OR = 1.04588`** (`0%` at `OR = 1.02`, **`10%` at `OR = 1.03`**, `98%` at `OR = 1.05`, `100%` at `OR = 1.08`; `±10` sensitivity **`1.04712`**). Thus, relying on `singleton_1p1t` as primary loses `76` percentage points of Col 4 joint power at `OR = 1.03` (`86% -> 10%`).
2. **Calibration & Period-Resolution Specificity:** Under **Scenario A (Null, `OR = 1.00`)**, Col 1 empirical type-I error is `5%` (`[2.15%, 11.18%]`, `bound_B ±7`) / `4%` (`bound_B ±10`) / `2%` (`1p/1t ±7` and `±10`), and **Col 2–Col 4 joint false-positive rates are `0.00%` (`0/100`, 95% Wilson CI `[0.00%, 3.70%]`) across all four regime × mask cells**. Under **Scenario C**, nearby off-band injections (`9.5 bp`, `11.0 bp`, `12.0 bp`) and `50/50` `10.3 + 9.5 bp` mixtures achieve **`0.00%` (`0/100`, `[0.00%, 3.70%]`) false promotion at both Col 3 and Col 4**, proving that gap-free rival competition completely eliminates false promotion even when `11.0 bp` (`88%` Col 2) or `12.0 bp` (`51%` Col 2) leaks into the `10.3 bp` score. Under **`±2 bp` coordinate jitter** (theoretical amplitude retention `0.6653`, power retention `0.442624`), Col 4 power collapses from `100% -> 0%` at `OR = 1.05` and `100% -> 24%` (`±7`) / `0%` (`±10`) at `OR = 1.08`, because jitter both attenuates the `10.3 bp` contrast and shifts the `15-bp` core motif into the flanks (activating the `3 bp` coding/comb gate and `Model 3`).
3. **Paired 3-Stage Ascertainment Censoring Verdict:** Across `25` paired multi-plant cohorts (`1,500` real `DEV` tiles, exact `choice_lab` solver parity max error `6.65e-15`), `singleton_1p1t` censoring is **unbiased under the null** (`OR = 1.00`: paired Stage 3b − Stage 3a log-OR difference `-0.000105`, 95% CI `[-0.004109, +0.003899]`) **but severely attenuates true `10.3 bp` signals by selectively censoring recurrent hotspots**:
   - At `OR = 1.05` (`beta_std_true = 0.048790`), `Stage 1` (`1.04838`, power `100%`) -> `Stage 2` post-border (`1.04679`, power `76%`) -> `Stage 3a bound_B` (`1.04134`, bias `-0.008375`, power `68%`) vs **`Stage 3b singleton_1p1t` (`1.02858`, bias `-0.020780` [`-42.6%` log-OR attenuation], OR distortion `-0.02142`, power crashes to `28%`)**; paired `3b - 3a` difference is **`-0.012405` (`[-0.017811, -0.006998]`)**.
   - At `OR = 1.08` (`beta_std_true = 0.076961`), `Stage 3b` attenuates `1.07767 -> 1.05087` (`-35.7%` log-OR attenuation, paired `3b - 3a = -0.018930` `[-0.023638, -0.014221]`).
   - Under an unmodeled flank-linked border-recovery confound (`arm_S_border_confound_null`, `OR = 1.00`, border tilt `0.25`), spurious inflation appears cleanly at **`Stage 2` (`OR = 0.99835 -> 1.27314`, bias `+0.241418`, power `100%`)**, cleanly separating border-recovery confounding (Stage 1 -> Stage 2) from recurrence-censoring attenuation (Stage 3a -> Stage 3b).
   - **Order-3 Freeze Recommendation:** Lock **`bound_B_primary` with `±7` primary mask (`±10` sensitivity)** as the primary Experiment A estimand, retaining `singleton_1p1t` strictly as a secondary sensitivity check with its quantified `-35.7%` to `-42.6%` hotspot-censoring attenuation documented up front.

---

## 1. Real-`DEV` Support, Projector Parity & Exact 4-Column Waterfall

### 1.1 Support, Verified Digests & Projector Diagnostics

All 5 `dev_opportunity_v2/` files matched their committed SHA256 digests in `tol_exp_a_blind_opportunity.json`:
- `dev_eligibility_chr1.npz`: `1cc86aa57ded02f75fe08af1dd2f43f63c75ba05f4fdec4cb745e79e0d3d2ff4`
- `dev_eligibility_chr4.npz`: `27e345fb8c8e318ac6808dcddacdd87a06909ccea929c0dcc93143df4dde7379`
- `dev_eligibility_chr7.npz`: `4b74c6bff324169781c6d80249ca2a092fae2c8d5bbc133459f10047cd1a4518`
- `dev_eligibility_chr10.npz`: `313bf440fd6b694783d840c65d410e9a2831a05e12352bc7fd6fe972b08a922d`
- `dev_events_common_contract.npz`: `56236c717672bc02ff427eae76cff5702f7bc6c0b16e000101235bb163babe9b`

| Regime × Mask | Events (`N`) | Informative `bio×tile` Sets | Active Tiles | Active `100-kb` Blocks | Valid Steps | `cond(f0)` / `cond_max` | GEMM vs `BatchProjector` Err | Protected-Base Mutation Err | `I_res(f0)` | Retained Info `lambda_min` | Within-Set `SD(f0)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bound_B_primary` (`±7`) | 153,424 | 135,458 | 44,821 | 6,840 | 130 | 4.2905 / 4.4444 | `0.0` | `0.0` | 1,750.7350 | `0.998907` | `0.109569` |
| `bound_B_primary` (`±10`) | 153,424 | 135,458 | 44,821 | 6,840 | 124 | 4.3530 / 4.4719 | `0.0` | `0.0` | 1,832.7553 | `0.999155` | `0.112010` |
| `singleton_1p1t` (`±7`) | 75,742 | 72,597 | 39,336 | 6,721 | 130 | 4.2905 / 4.4444 | `0.0` | `0.0` | 871.4405 | `0.998938` | `0.109467` |
| `singleton_1p1t` (`±10`) | 75,742 | 72,597 | 39,336 | 6,721 | 124 | 4.3530 / 4.4719 | `0.0` | `0.0` | 912.2262 | `0.999186` | `0.111912` |

*Notes:* Projector parity and protected-base invariance were verified on `20` tiles (`8,890` candidates) for both `±7` (`15-bp` core) and `±10` (`21-bp` core). Buffered `5`-fold `100-kb` genomic-region CV embargoes `[1, 2, 2, 2, 1]` boundary blocks per fold. The `91`-frequency competitor grid contains `77` off-band rivals (explicitly covering `[9.0, 10.0]` and `[10.6, 11.5]` gaps; Nyquist `2.0 bp` uses the identifiable alternating column `beta_sin` on the half-integer step axis) evaluated over `B = 200` shared block-bootstrap resamples per cohort with per-resample rival re-selection. The leave-one-plant-out (LOPO) gate requires `17/17` leave-one-plant-out training sign match plus `>= 14/17` held-out plants positive (exact two-sided binomial `p = 0.012726 <= 0.025`).

### 1.2 Exact `MDE_80%` Summary (`Col 1` vs `Col 4` Joint Power `>= 80%`, `R = 100` Real-`DEV` Cohorts)

| Regime | Mask | `MDE_80%` Col 1 (`Fixed-score`) | **`MDE_80%` Col 4 (`All gates`)** | Col 4 Power at `OR = 1.03` | Col 4 Power at `OR = 1.05` | Clears `80%` at `OR = 1.03`? | Clears `80%` at `OR = 1.05`? |
|---|---|---:|---:|---:|---:|---|---|
| `bound_B_primary` | `±7` (primary) | `1.01576` | **`1.02916`** | `0.86` `[0.779, 0.915]` | `1.00` `[0.963, 1.000]` | **Yes** | **Yes** |
| `bound_B_primary` | `±10` (sensitivity) | `1.01580` | **`1.02959`** | `0.83` `[0.745, 0.891]` | `1.00` `[0.963, 1.000]` | **Yes** | **Yes** |
| `singleton_1p1t` | `±7` (primary) | `1.01589` | **`1.04588`** | `0.10` `[0.055, 0.174]` | `0.98` `[0.930, 0.995]` | No | **Yes** |
| `singleton_1p1t` | `±10` (sensitivity) | `1.01589` | **`1.04712`** | `0.14` `[0.085, 0.221]` | `0.91` `[0.838, 0.952]` | No | **Yes** |

### 1.3 Astra's 4-Column "Where Power Is Lost" Waterfall — Primary Mask (`±7`, `R = 100` Cohorts/Scenario, `alpha = 0.025`)

#### Panel A: `bound_B_primary` (`153,424` events, `±7` primary mask)

| Scenario | Col 1: Fixed-Score `p <= 0.025` `[95% CI]` | Col 2: `+ Pos. OOF Gain` `[95% CI]` | Col 3: `+ Beats Rivals` `[95% CI]` | Col 4: `+ All Gates` `[95% CI]` | Mean `OR_hat` | Mean OOF `Delta_LL` / ev (`M2-M1`) | Extra Expected Hits / 1,000 ev | Strongest Rival Median (bp) | Mean LOPO Pos. Plants (`/17`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_null_OR1p00` | `0.05` `[0.022, 0.112]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.99985` | `-0.0000024` | `0.00012` | `10.670` | `8.25` |
| `B_target_10p3_OR1p02` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.16` `[0.101, 0.244]` | `0.14` `[0.085, 0.221]` | `1.02024` | `+0.0001879` | `0.00738` | `10.670` | `13.86` |
| `B_target_10p3_OR1p03` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.88` `[0.802, 0.930]` | **`0.86`** `[0.779, 0.915]` | `1.02998` | `+0.0004107` | `0.01584` | `10.670` | `15.47` |
| `B_target_10p3_OR1p05` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`1.00`** `[0.963, 1.000]` | `1.04962` | `+0.0011087` | `0.04277` | `10.670` | `16.74` |
| `B_target_10p3_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`1.00`** `[0.963, 1.000]` | `1.08032` | `+0.0028253` | `0.10809` | `10.670` | `16.98` |
| `B_target_10p3_neg_OR0p952` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`1.00`** `[0.963, 1.000]` | `0.95186` | `+0.0011534` | `0.04471` | `10.670` | `16.68` |
| `C_wrong_9p5_OR1p05` | `0.15` `[0.093, 0.233]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.00334` | `+0.0000009` | `0.00030` | `9.474` | `8.80` |
| `C_wrong_11p0_OR1p05` | `1.00` `[0.963, 1.000]` | `0.88` `[0.802, 0.930]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.01606` | `+0.0001159` | `0.00445` | `11.032` | `12.91` |
| `C_wrong_12p0_OR1p05` | `0.99` `[0.946, 0.998]` | `0.51` `[0.413, 0.606]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.98737` | `+0.0000728` | `0.00324` | `12.019` | `12.46` |
| `C_jitter_pm2_10p3_OR1p05` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.02770` | `+0.0003504` | `0.00743` | `3.000` | `15.16` |
| `C_jitter_pm2_10p3_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.60` `[0.502, 0.691]` | `0.24` `[0.167, 0.332]` | `1.04711` | `+0.0010019` | `0.01959` | `10.670` | `16.48` |
| `C_mix50_10p3_9p5_OR1p05` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.02635` | `+0.0003164` | `0.01218` | `9.908` | `15.06` |
| `C_mix50_10p3_9p5_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.04181` | `+0.0007930` | `0.03004` | `9.863` | `16.41` |

#### Panel B: `singleton_1p1t` (`75,742` events, `±7` primary mask)

| Scenario | Col 1: Fixed-Score `p <= 0.025` `[95% CI]` | Col 2: `+ Pos. OOF Gain` `[95% CI]` | Col 3: `+ Beats Rivals` `[95% CI]` | Col 4: `+ All Gates` `[95% CI]` | Mean `OR_hat` | Mean OOF `Delta_LL` / ev (`M2-M1`) | Extra Expected Hits / 1,000 ev | Strongest Rival Median (bp) | Mean LOPO Pos. Plants (`/17`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_null_OR1p00` | `0.02` `[0.006, 0.070]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.00001` | `-0.0000086` | `0.00021` | `9.272` | `8.16` |
| `B_target_10p3_OR1p02` | `1.00` `[0.963, 1.000]` | `0.71` `[0.615, 0.790]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.01998` | `+0.0001784` | `0.00757` | `10.670` | `12.61` |
| `B_target_10p3_OR1p03` | `1.00` `[0.963, 1.000]` | `0.99` `[0.946, 0.998]` | `0.16` `[0.101, 0.244]` | `0.10` `[0.055, 0.174]` | `1.03049` | `+0.0004233` | `0.01745` | `10.670` | `14.04` |
| `B_target_10p3_OR1p05` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.98` `[0.930, 0.995]` | **`0.98`** `[0.930, 0.995]` | `1.04991` | `+0.0011283` | `0.04460` | `10.670` | `15.76` |
| `B_target_10p3_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | **`1.00`** `[0.963, 1.000]` | `1.08007` | `+0.0028341` | `0.10921` | `10.670` | `16.84` |
| `B_target_10p3_neg_OR0p952` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.95` `[0.888, 0.978]` | **`0.95`** `[0.888, 0.978]` | `0.95232` | `+0.0011374` | `0.04413` | `10.670` | `15.99` |
| `C_wrong_9p5_OR1p05` | `0.10` `[0.055, 0.174]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.00365` | `-0.0000021` | `0.00055` | `9.474` | `8.79` |
| `C_wrong_11p0_OR1p05` | `0.96` `[0.902, 0.984]` | `0.39` `[0.300, 0.488]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.01637` | `+0.0001191` | `0.00559` | `11.032` | `12.05` |
| `C_wrong_12p0_OR1p05` | `0.83` `[0.745, 0.891]` | `0.12` `[0.070, 0.198]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `0.98776` | `+0.0000633` | `0.00290` | `12.019` | `11.06` |
| `C_jitter_pm2_10p3_OR1p05` | `1.00` `[0.963, 1.000]` | `0.95` `[0.888, 0.978]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.02635` | `+0.0003165` | `0.00717` | `3.000` | `13.53` |
| `C_jitter_pm2_10p3_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.14` `[0.085, 0.221]` | `0.14` `[0.085, 0.221]` | `1.04642` | `+0.0009756` | `0.01929` | `10.670` | `15.73` |
| `C_mix50_10p3_9p5_OR1p05` | `1.00` `[0.963, 1.000]` | `0.98` `[0.930, 0.995]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.02643` | `+0.0003161` | `0.01263` | `9.908` | `13.72` |
| `C_mix50_10p3_9p5_OR1p08` | `1.00` `[0.963, 1.000]` | `1.00` `[0.963, 1.000]` | `0.00` `[0.000, 0.037]` | `0.00` `[0.000, 0.037]` | `1.04208` | `+0.0008068` | `0.03254` | `9.908` | `15.21` |

### 1.4 Sensitivity Mask (`±10` Core Mask, `21 bp` Masked) — `bound_B_primary` vs `singleton_1p1t`

| Scenario | `bound_B ±10` Col 1 | `bound_B ±10` Col 2 | `bound_B ±10` Col 3 | `bound_B ±10` Col 4 `[95% CI]` | `1p/1t ±10` Col 1 | `1p/1t ±10` Col 2 | `1p/1t ±10` Col 3 | `1p/1t ±10` Col 4 `[95% CI]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_null_OR1p00` | `0.04` | `0.00` | `0.00` | `0.00` `[0.000, 0.037]` | `0.02` | `0.00` | `0.00` | `0.00` `[0.000, 0.037]` |
| `B_target_10p3_OR1p02` | `1.00` | `0.99` | `0.16` | `0.10` `[0.055, 0.174]` | `1.00` | `0.56` | `0.00` | `0.00` `[0.000, 0.037]` |
| `B_target_10p3_OR1p03` | `1.00` | `1.00` | `0.87` | `0.83` `[0.745, 0.891]` | `1.00` | `1.00` | `0.21` | `0.14` `[0.085, 0.221]` |
| `B_target_10p3_OR1p05` | `1.00` | `1.00` | `1.00` | `1.00` `[0.963, 1.000]` | `1.00` | `1.00` | `0.92` | `0.91` `[0.838, 0.952]` |
| `B_target_10p3_OR1p08` | `1.00` | `1.00` | `1.00` | `1.00` `[0.963, 1.000]` | `1.00` | `1.00` | `1.00` | `1.00` `[0.963, 1.000]` |
| `B_target_10p3_neg_OR0p952` | `1.00` | `1.00` | `1.00` | `1.00` `[0.963, 1.000]` | `1.00` | `1.00` | `0.96` | `0.94` `[0.875, 0.972]` |
| `C_wrong_9p5_OR1p05` | `0.07` | `0.00` | `0.00` | `0.00` `[0.000, 0.037]` | `0.06` | `0.00` | `0.00` | `0.00` `[0.000, 0.037]` |
| `C_wrong_11p0_OR1p05` | `0.99` | `0.43` | `0.00` | `0.00` `[0.000, 0.037]` | `0.81` | `0.09` | `0.00` | `0.00` `[0.000, 0.037]` |
| `C_wrong_12p0_OR1p05` | `1.00` | `0.92` | `0.00` | `0.00` `[0.000, 0.037]` | `0.97` | `0.32` | `0.00` | `0.00` `[0.000, 0.037]` |
| `C_jitter_pm2_10p3_OR1p05` | `1.00` | `1.00` | `0.00` | `0.00` `[0.000, 0.037]` | `1.00` | `1.00` | `0.00` | `0.00` `[0.000, 0.037]` |
| `C_jitter_pm2_10p3_OR1p08` | `1.00` | `1.00` | `0.15` | `0.00` `[0.000, 0.037]` | `1.00` | `1.00` | `0.09` | `0.02` `[0.006, 0.070]` |
| `C_mix50_10p3_9p5_OR1p05` | `1.00` | `1.00` | `0.00` | `0.00` `[0.000, 0.037]` | `1.00` | `0.85` | `0.00` | `0.00` `[0.000, 0.037]` |
| `C_mix50_10p3_9p5_OR1p08` | `1.00` | `1.00` | `0.00` | `0.00` `[0.000, 0.037]` | `1.00` | `1.00` | `0.00` | `0.00` `[0.000, 0.037]` |

*Sign recovery:* Across all positive and negative `10.3 bp` target scenarios (including `B_target_10p3_neg_OR0p952`), Col 1 sign recovery given pass is `100%` (`1.00`) in every single regime × mask combination (`OR_hat = 0.95186` for `bound_B ±7`, `0.95461` for `bound_B ±10`, `0.95232` for `1p/1t ±7`, `0.95497` for `1p/1t ±10`).

---

## 2. Practical Effect Translation, `Model 2` vs `Model 3`, and Direct `choice_lab` Benchmark

### 2.1 Full-`DEV` `Model 2` (1-df `10.3 bp`) vs `Model 3` (132-col Regularized Free-Position Flank Predictor, `±7`)

On the identical flanking span (`132` flank `W-S` base columns outside `±7`, inner-CV ridge grid `{10, 50, 250, 1000, 5000, 25000}`), the structured `1-df` `10.3 bp` model (`Model 2`) beats the free-position flank predictor (`Model 3`) in `100%` of replicates whenever the true signal is `10.3 bp` (or null), while `Model 3` decisively beats `Model 2` (`0%` `M2 > M3`) whenever the true signal is an off-band period (`9.5`, `11.0`, `12.0 bp`), a `±2 bp` jittered core-leakage signal, or a high-amplitude `50/50` mixture (`OR = 1.08`):

| Scenario (`±7`) | `bound_B`: `M2 - M1` (`Delta_LL`/ev) | `bound_B`: `M3 - M1` (`Delta_LL`/ev) | `bound_B`: `M2 - M3` (`Delta_LL`/ev) | `bound_B`: `P(M2 > M3)` | `1p/1t`: `M2 - M3` (`Delta_LL`/ev) | `1p/1t`: `P(M2 > M3)` | `bound_B` Extra Expected Hits / 1,000 ev |
|---|---:|---:|---:|---:|---:|---:|---:|
| `A_null_OR1p00` | `-0.0000024` | `-0.0003498` | `+0.0003474` | `1.00` | `+0.0005044` | `1.00` | `0.00012` |
| `B_target_10p3_OR1p02` | `+0.0001879` | `-0.0001623` | `+0.0003503` | `1.00` | `+0.0005106` | `1.00` | `0.00738` |
| `B_target_10p3_OR1p03` | `+0.0004107` | `+0.0000508` | `+0.0003599` | `1.00` | `+0.0005443` | `1.00` | `0.01584` |
| `B_target_10p3_OR1p05` | `+0.0011087` | `+0.0007076` | `+0.0004010` | `1.00` | `+0.0006291` | `1.00` | `0.04277` |
| `B_target_10p3_OR1p08` | `+0.0028253` | `+0.0023349` | `+0.0004903` | `1.00` | `+0.0008702` | `1.00` | `0.10809` |
| `B_target_10p3_neg_OR0p952` | `+0.0011534` | `+0.0007650` | `+0.0003884` | `1.00` | `+0.0006524` | `1.00` | `0.04471` |
| `C_wrong_9p5_OR1p05` | `+0.0000009` | `+0.0007466` | `-0.0007458` | `0.00` | `-0.0005128` | `0.00` | `0.00030` |
| `C_wrong_11p0_OR1p05` | `+0.0001159` | `+0.0007709` | `-0.0006550` | `0.00` | `-0.0004004` | `0.03` | `0.00445` |
| `C_wrong_12p0_OR1p05` | `+0.0000728` | `+0.0007425` | `-0.0006698` | `0.00` | `-0.0004159` | `0.02` | `0.00324` |
| `C_jitter_pm2_10p3_OR1p05` | `+0.0003504` | `+0.0333885` | `-0.0330381` | `0.00` | `-0.0330226` | `0.00` | `0.00743` |
| `C_jitter_pm2_10p3_OR1p08` | `+0.0010019` | `+0.0336203` | `-0.0326184` | `0.00` | `-0.0326700` | `0.00` | `0.01959` |
| `C_mix50_10p3_9p5_OR1p05` | `+0.0003164` | `+0.0002283` | `+0.0000881` | `0.82` | `+0.0002687` | `0.96` | `0.01218` |
| `C_mix50_10p3_9p5_OR1p08` | `+0.0007930` | `+0.0010909` | `-0.0002979` | `0.00` | `-0.0000001` | `0.47` | `0.03004` |

**Practical Interpretation:** Because each `500-bp` tile averages `~444` eligible candidate positions (`~2.25` expected random hits per `1,000` events), a conditional odds ratio of `OR = 1.03–1.08` per within-set SD translates to `+0.01584` to `+0.10809` extra expected correct exact-coordinate site choices per `1,000` events (`+0.04277` at `OR = 1.05`, or `~1.9%` relative lift over the `~2.25/1,000` within-tile base rate). That modest per-event predictive lift is precisely why the full-`DEV` `bound_B` cohort (`153,424` events) is needed to resolve `10.3 bp` from its adjacent `10.67 bp` off-band rival.

### 2.2 Direct Candidate-Level `choice_lab` Parity Benchmark (`60` Real `DEV` Sets, `66` Events, `27,568` Candidates)

To cross-verify our vectorized full-`DEV` score/cumulant approximation directly against exact candidate-level penalized multinomial Newton refits in [likelihood.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/choice_lab/likelihood.py) and [clustered_cv.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/choice_lab/clustered_cv.py) (`run_three_model_cv`, `66`-column reflection-even folded `Model 3`, `17` plants, `60` `100-kb` blocks, `within_set_sd_f0_pm7 = 0.108863`, `elapsed = 82.93 s`):

| Injected `OR` | Score Stat / `p_score` | Exact LRT / `p_lrt` | Score vs LRT Decision Agrees? | Cumulant vs Exact `Delta_LL` Rel. Err | Two-Way CGM Raw Min Eig. | Negative Eigenvalues? | Smooth Expected Hits / 1k (`M2-M1`) | Tie-Aware Discrete Top-k Hits / 1k (`M2-M1`) |
|---:|---:|---:|---|---:|---:|---|---:|---:|
| `1.00` | `1.2656` / `0.260598` | `1.2705` / `0.259671` | **Yes** | `0.002467` | `+0.000495` | No | `+0.11805` | `-15.15152` |
| `1.05` | `0.9374` / `0.332949` | `0.9386` / `0.332633` | **Yes** | `0.000612` | `+0.000317` | No | `-0.68651` | `0.00000` |
| `1.08` | `2.5662` / `0.109169` | `2.5845` / `0.107914` | **Yes** | `0.007081` | `+0.000787` | No | `-0.32708` | `-15.15152` |

*Governance notice emitted verbatim by `choice_lab`:* `"panel_restricted mode active with G=17 (< 20) groups; population-level extrapolation is unsupported and Rademacher sign-flip p-value floor is 2^(-(G-1)) = 1.52588e-05."` The quadratic cumulant expansion matches exact candidate-level `Delta_LL` within `0.06%–0.71%` relative error (`<= 0.007081`), validating the exact-support full-`DEV` waterfall engine.

---

## 3. Scenario C: Period-Resolution Limit, Coordinate Jitter & Mixture Misclassification

1. **Gap-Free Off-Band Rivals (`9.5`, `11.0`, `12.0 bp` at `OR = 1.05`):**
   - `9.5 bp` (`9.4737 bp` in the `[9.0, 10.0]` gap) has negligible bleed into `10.3 bp` (Col 1 `15%`, Col 2 `0%`, **Col 3/4 `0%`**; strongest rival accurately locks onto `9.474 bp`).
   - `11.0 bp` (`11.0317 bp` in the `[10.6, 11.5]` gap) and `12.0 bp` (`12.0194 bp` sideband) both trigger high Col 1 (`100%` and `99%` on `bound_B ±7`) and Col 2 (`88%` and `51%`) pass rates because finite-window sidelobes overlap `10.3 bp`. **Col 3 (`+ Beats competing periods`) cuts false promotion to `0.00%` (`0/100`, `[0.00%, 3.70%]`) in every single case**, identifying the exact true injected rival (`11.032 bp` and `12.019 bp`). This directly proves why closing the `[9.0, 10.0]` and `[10.6, 11.5]` gaps is non-negotiable.
2. **`±2 bp` Uniform Coordinate Jitter (`10.3 bp` at `OR = 1.05` and `1.08`):**
   - From [tol_guard.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/tol_guard.py), `±2 bp` uniform jitter retains only `0.6653` of the `10.3 bp` amplitude (`0.442624` of spectral power, `0.0 deg` phase shift). On real W22 v2 `DEV` sequences, `OR = 1.05` attenuates to `OR_hat = 1.02770` (`bound_B ±7`), AND jitter shifts the strong `15-bp` core insertion motif (`±7`) by up to `±2 bp` out into the unmasked flank positions `±8, ±9`, producing a massive `Model 3` flank gain (`+0.0333885` nats/ev) and triggering the `3 bp` coding/comb rival (`median strongest rival = 3.000 bp`). Consequently, Col 4 joint power drops to **`0.00%`** at `OR = 1.05` and **`24%` (`±7`) / `0.00%` (`±10`)** at `OR = 1.08`. Thus, `Exp A` requires clean `<= ±1 bp` TSD-centered coordinates (confirmed at `99.9%+` precision in Order 1) and uses `Model 3` + `3 bp` comb checks as an automatic detector of coordinate misalignment.
3. **`50/50` Mixture (`10.3 + 9.5 bp` at `OR = 1.05` and `1.08`):**
   - A `50/50` mixture passes Col 1 (`100%`) and Col 2 (`100%` `bound_B ±7`) with attenuated `OR_hat = 1.02635` (`OR = 1.05`) and `1.04181` (`OR = 1.08`), but **Col 3 cleanly rejects `100/100` replicates (`0.00%` false promotion, `[0.00%, 3.70%]`)** as `period_unresolved` because the intermediate rival (`9.908` / `9.863 bp`) competes directly with `10.3 bp`.

---

## 4. Astra's Paired 3-Stage Ascertainment Censoring Diagnostic

Across `25` paired multi-plant cohorts simulated on `1,500` real `DEV` tiles (`within_set_sd_f0_pm7 = 0.108682`, exact penalized conditional-choice solver parity vs `choice_lab.likelihood.fit_conditional_choice` (`family="multinomial"`) max error `6.65e-15`, elapsed `227.23 s`), the **exact same simulated insertions** are tracked through:
- **Stage 1 (`Pre-recovery`):** All true simulated insertions across `17` plants before border dropout or multi-plant deduplication (`~21,800` events/cohort).
- **Stage 2 (`Post-border`):** After realistic symmetric/asymmetric two-border recoverability attrition (`~5,210–5,350` events, `23.9%–24.5%` retention vs Stage 1).
- **Stage 3a (`bound_B`):** Lineage-collapsed within-plant deduplication (`~4,801–4,916` events, `22.0%–22.5%` retention vs Stage 1).
- **Stage 3b (`singleton_1p1t`):** Restricting to unique `1 plant / 1 tissue` (single biological sample) sites (`~3,121–3,182` events, `14.3%–14.6%` retention vs Stage 1; `~65.0%` global retention vs `bound_B`, dropping to **`~55.8%` inside hotspots**).

| Arm (`beta_std_true`) | Stage | Mean Events (Ret. vs S1) | Mean `beta_std_hat` | Paired Slope Bias `mean [95% CI]` | Mean `OR_hat` (`OR` Dist.) | Power (`alpha = 0.025`) `[95% CI]` | Paired `Stage 3b − Stage 3a` Slope `[95% CI]` |
|---|---|---:|---:|---:|---:|---:|---:|
| **`arm_A_null_OR1p00`** (`0.000000`) | Stage 1 Pre-recovery | 21,794.2 (`1.000`) | `-0.001567` | `-0.001567` `[-0.004138, +0.001004]` | `0.99845` (`-0.00155`) | `0.00` `[0.000, 0.133]` | `-0.000105` `[-0.004109, +0.003899]` |
| | Stage 2 Post-border | 5,206.4 (`0.239`) | `-0.003459` | `-0.003459` `[-0.009500, +0.002582]` | `0.99666` (`-0.00334`) | `0.04` `[0.007, 0.195]` | |
| | Stage 3a `bound_B` | 4,801.3 (`0.220`) | `-0.006074` | `-0.006074` `[-0.012295, +0.000146]` | `0.99406` (`-0.00594`) | `0.04` `[0.007, 0.195]` | |
| | Stage 3b `singleton_1p1t` | 3,121.1 (`0.143`) | `-0.006180` | `-0.006180` `[-0.012716, +0.000357]` | `0.99397` (`-0.00603`) | `0.00` `[0.000, 0.133]` | |
| **`arm_B_target_OR1p05`** (`+0.048790`) | Stage 1 Pre-recovery | 21,800.9 (`1.000`) | `+0.047223` | `-0.001567` `[-0.004384, +0.001250]` | `1.04838` (`-0.00162`) | `1.00` `[0.867, 1.000]` | **`-0.012405`** `[-0.017811, -0.006998]` |
| | Stage 2 Post-border | 5,220.9 (`0.240`) | `+0.045627` | `-0.003163` `[-0.008817, +0.002492]` | `1.04679` (`-0.00321`) | `0.76` `[0.566, 0.885]` | |
| | Stage 3a `bound_B` | 4,816.8 (`0.221`) | `+0.040415` | `-0.008375` `[-0.013835, -0.002915]` | `1.04134` (`-0.00866`) | `0.68` `[0.484, 0.828]` | |
| | **Stage 3b `singleton_1p1t`** | 3,126.0 (`0.143`) | **`+0.028010`** | **`-0.020780`** `[-0.028207, -0.013352]` | **`1.02858`** (`-0.02142`) | **`0.28`** `[0.143, 0.476]` | |
| **`arm_B_target_OR1p08`** (`+0.076961`) | Stage 1 Pre-recovery | 21,831.9 (`1.000`) | `+0.074771` | `-0.002190` `[-0.005466, +0.001086]` | `1.07767` (`-0.00233`) | `1.00` `[0.867, 1.000]` | **`-0.018930`** `[-0.023638, -0.014221]` |
| | Stage 2 Post-border | 5,224.5 (`0.239`) | `+0.074701` | `-0.002260` `[-0.007656, +0.003136]` | `1.07766` (`-0.00234`) | `1.00` `[0.867, 1.000]` | |
| | Stage 3a `bound_B` | 4,825.9 (`0.221`) | `+0.068412` | `-0.008550` `[-0.014875, -0.002224]` | `1.07094` (`-0.00906`) | `1.00` `[0.867, 1.000]` | |
| | **Stage 3b `singleton_1p1t`** | 3,137.6 (`0.144`) | **`+0.049482`** | **`-0.027479`** `[-0.033989, -0.020969]` | **`1.05087`** (`-0.02913`) | **`0.80`** `[0.609, 0.911]` | |
| **`arm_S_border_confound_null`** (`0.000000`, tilt `0.25`) | Stage 1 Pre-recovery | 21,810.6 (`1.000`) | `-0.001671` | `-0.001671` `[-0.004173, +0.000830]` | `0.99835` (`-0.00165`) | `0.00` `[0.000, 0.133]` | `-0.017696` `[-0.022381, -0.013012]` |
| | **Stage 2 Post-border** | 5,350.9 (`0.245`) | **`+0.241418`** | **`+0.241418`** `[+0.236632, +0.246204]` | **`1.27314`** (`+0.27314`) | **`1.00`** `[0.867, 1.000]` | |
| | Stage 3a `bound_B` | 4,915.7 (`0.225`) | `+0.232583` | `+0.232583` `[+0.227029, +0.238136]` | `1.26198` (`+0.26198`) | `1.00` `[0.867, 1.000]` | |
| | Stage 3b `singleton_1p1t` | 3,182.0 (`0.146`) | `+0.214886` | `+0.214886` `[+0.207376, +0.222397]` | `1.23994` (`+0.23994`) | `1.00` `[0.867, 1.000]` | |

**Mechanism:** Even when border recoverability is properly modeled (`arm_B_target_OR1p05` and `OR1p08`), `Stage 3b` (`singleton_1p1t`) discards multi-plant recurrent sites whose probability of being hit `>= 2` times increases with the true `10.3 bp` insertion hazard. Truncating `count >= 2` to `0` disproportionately censors the high-hazard tail of the `10.3 bp` distribution, compressing the observed slope by `-42.6%` at `OR = 1.05` (`-35.7%` at `OR = 1.08`) on top of losing `35%` of total events (`44%` inside hotspots). By contrast, `Stage 3a` (`bound_B_primary`) preserves `91%–92%` of Stage 2 events and experiences only minor within-plant saturation bias (`-17.2%` at `OR = 1.05`, `-11.1%` at `OR = 1.08`), confirming `bound_B_primary` as the primary estimand.

---

## 5. Stipulation-S1 Diagnostic Plot & Claims-to-Artifacts Ledger

- **Stipulation-S1 Plot:** [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (generated 100% programmatically from [tol_exp_a_power_waterfall.json](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/tol_exp_a_power_waterfall.json) via `exp_a_blind_power_waterfall.py --replot-only`).
  - **Panel (a):** 4-column cumulative waterfall across `OR in {1.00, 1.02, 1.03, 1.05, 1.08}` for `bound_B_primary` (`±7`) vs `singleton_1p1t` (`±7`) with `95%` Wilson error bars, `80%` joint power threshold, and annotated `MDE_80%` (`1.029` vs `1.046`).
  - **Panel (b):** Scenario C wrong-period (`9.5`, `11.0`, `12.0 bp`), `±2 bp` coordinate jitter (`OR = 1.05, 1.08`), and `50/50` `10.3 + 9.5 bp` mixture detection vs Col 3/Col 4 false promotion rates (`0.00` across all non-target/mixture arms).
  - **Panel (c):** Paired 3-stage ascertainment censoring slope trajectories (`Stage 1 -> Stage 2 -> Stage 3a bound_B vs Stage 3b singleton_1p1t`) with `95%` paired CIs and stage-wise power annotations across null (`OR = 1.00`), target (`OR = 1.05, 1.08`), and border-confound stress null arms.
- **O.J.R. Inspection Notice:** Per Standing Rule 11 (O.J.R. Stipulation S1), **please visually inspect [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png)** alongside this report before finalizing Order-3 sizing freeze.

### Claims-to-Artifacts Ledger

| Claim / Deliverable | Regenerating Script | Machine-Readable Artifact | Stipulation-S1 Visual Artifact |
|---|---|---|---|
| Lock/split guard (`DEV` `chr1/4/7/10`, `0` AST `assert`s, `python3 -O`), frozen `.so` SHA256, `dev_opportunity_v2/` 5/5 SHA256, `center_0based` dropped | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`split_lock`, `verified_dev_opportunity_v2_sha256`, `real_10_3bp_phase_outcomes_computed`) | — |
| Projector GEMM parity (`0.0`), protected-base invariance (`0.0`), Fisher info retention (`>= 0.9989`) | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`projector_parity_and_invariance`, `fisher_info_retention_summary`) | — |
| 4-Column Waterfall (`Scenarios A, B, B-neg, C`), `95%` Wilson CIs, `MDE_80%` (`bound_B` `1.02916` vs `1p/1t` `1.04588`), `±7` & `±10` | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`mde80_summary`, `waterfall_by_scenario`) | [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (Panels a, b) |
| `Model 2` vs `Model 3` (132-col full-`DEV` & 66-col direct `choice_lab`), extra hits/1,000 events, `panel_restricted` two-way CGM | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`waterfall_by_scenario.*.model2_vs_model3`, `choice_lab_candidate_level_benchmark`) | — |
| Paired 3-Stage Ascertainment Censoring Diagnostic (`Stage 1 -> 2 -> 3a bound_B vs 3b 1p/1t`, `choice_lab` parity `6.65e-15`) | [exp_a_blind_power_waterfall.py](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/investigations/tree_of_life/exp_a_blind_power_waterfall.py) | `tol_exp_a_power_waterfall.json` (`paired_3stage_ascertainment`) | [fig_tol_exp_a_power_waterfall.png](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-phase/results/fig_tol_exp_a_power_waterfall.png) (Panel c) |
