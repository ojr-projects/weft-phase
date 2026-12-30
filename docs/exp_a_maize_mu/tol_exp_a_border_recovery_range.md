# Experiment A (Maize *Mu*) — Pass 41 Ruling A (Steer 194): Empirical Recovery Range & Uneven-Recovery Border Gate Specification

**Status:** Frozen pre-outcome specification (strictly blind; `real_10_3bp_phase_outcomes_computed = false`).  
**Governing Ruling:** Pass 41 Ruling A (O.J.R., 2026-12-29; `docs/audit/AUDIT_LOG.md` L4734–4747), adding to Ruling 2 (Col 5 Border-Recovery Gate).  
**Committed Source & Result Artifacts:**
- Pipeline implementation: `investigations/tree_of_life/exp_a_order4_pipeline.py` (`BORDER_GATE_UNEVEN_QC_GRID`, `evaluate_border_uneven_recovery_grid`, `classify_border_recovery_from_fits`, `evaluate_border_recovery_gate`, `compute_order4_verdict`)
- Blind derivation & simulation script: `investigations/tree_of_life/exp_a_border_range_sim.py`
- Blind simulation & read-count output JSON: `results/tol_exp_a_border_range_sim.json`

---

## 1. Strict Blindness Statement

All empirical bounds below were derived **exclusively** from read-count and border-stratum columns (`flags_bitmask`, `elig_bitmask`, `border_stratum`, `left_reads`, `right_reads`, `plant_idx`, `bio_idx_or_neg1`) of `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/dev_border_strata.npz` (`SHA256 = 3ad7c3c33b7b454a2b832167391c428bb32b6b1598bdc843baad5133911db9a4`). Genomic coordinates (`center_0based`, `tile_500_id`) and `10.3 bp` periodicity outcomes were **never opened or computed**. All border-gate simulation cohorts in §4 are 100% synthetic W22-like packed tiles calibrated to the real `DEV` event totals (`N_C = 150,529`, `q_hat = 0.253796`).

---

## 2. Empirical Read-Count & Border-Stratum Evidence (`DEV`, `E4_gw` Eligible)

Filtering to `bound_B_primary_ts`-compatible `E4_gw` eligible border rows (`(flags & 32) == 0`, `(flags & 128) != 0`, `(elig & 16) != 0`) yields:

| Quantity | Value |
|---|---:|
| Left-only events (`N_L`) | 442,375 |
| Right-only events (`N_R`) | 442,786 |
| Concordant events (`N_C`) | 150,529 |
| Total detected events | 1,035,690 |
| `N_L / N_C` ratio | 2.9388 |
| `N_R / N_C` ratio | 2.9415 |
| Empirical marginal recovery `q_hat = 2*N_C / (2*N_C + N_L + N_R)` | **0.253796** |
| Concordant fraction with `left_reads + right_reads >= 4` | 0.50403 (75,871 / 150,529) |
| Concordant `corr(log1p(L), log1p(R))` | 0.72125 |

### Conditional Concordance vs. Observed Read Depth

Conditioned on seeing one border with `r` reads, the empirical probability of also seeing the opposite border rises monotonically from `0.171` at `1` read to `0.953–0.968` at `>= 50` reads:

| Observed Read Bin (`r`) | `N` (Left-detected) | `P(Right \| Left = r)` | `N` (Right-detected) | `P(Left \| Right = r)` |
|---|---:|---:|---:|---:|
| `1` | 415,234 | 0.17058 | 415,518 | 0.17106 |
| `2` | 96,387 | 0.31212 | 96,439 | 0.31019 |
| `3` | 33,666 | 0.45375 | 33,666 | 0.45090 |
| `4–5` | 24,064 | 0.60559 | 23,947 | 0.60634 |
| `6–9` | 12,823 | 0.77564 | 12,951 | 0.77345 |
| `10–19` | 6,921 | 0.89554 | 6,959 | 0.89050 |
| `20–49` | 2,784 | 0.94504 | 2,804 | 0.94151 |
| `>= 50` | 1,025 | 0.96780 | 1,031 | 0.95344 |

This strong depth–concordance gradient (and `corr(log1p(L), log1p(R)) = 0.721`) directly refutes equal recovery across insertions: concordant events are drawn preferentially from higher-recovery insertions (`qC > q_hat > qL`).

---

## 3. Mathematical Derivation & Committed Recovery Range

### 3.1 Exact Stratum Conservation & Uneven-Recovery Multiplier

Suppose each insertion `i` has its own baseline border recovery rate `q_i`, with both borders detected independently conditional on `q_i`, and a first-order symmetric recovery tilt `g` on the `10.3 bp` score `z`:
- Marginal empirical recovery ratio:
  $$\hat{q} = \frac{2 N_C}{2 N_C + N_L + N_R} = \frac{\mathbb{E}[q^2]}{\mathbb{E}[q]} = 0.253796.$$
- Mean recovery rates within concordant (`C`) and single-border (`L`/`R`) strata:
  $$q_C = \mathbb{E}[q \mid C] = \frac{\mathbb{E}[q^3]}{\mathbb{E}[q^2]} = \frac{T}{\hat{q}}, \qquad q_L = \mathbb{E}[q \mid L] = \frac{\mathbb{E}[q^2(1-q)]}{\mathbb{E}[q(1-q)]} = \frac{\hat{q} - T}{1 - \hat{q}} = \frac{\hat{q}(1 - q_C)}{1 - \hat{q}},$$
  where $T = \mathbb{E}[q^3] / \mathbb{E}[q] = \mathbb{E}[q^2 \mid \text{detected on one border}]$.
- Under true biological slope $\beta_{\text{bio}}$ plus symmetric recovery logit tilt $g$:
  $$\beta_C = \beta_{\text{bio}} + 2(1 - q_C)\,g, \qquad \beta_{\text{single}} = \beta_{\text{bio}} + (1 - 2 q_L)\,g,$$
  so $\Delta_{\text{art}} = \beta_C - \beta_{\text{single}} = (1 - 2 q_C + 2 q_L)\,g$. Solving for the recovery-induced share of $\beta_C$ yields the Ruling-A uneven-recovery multiplier:
  $$M(q_C, q_L) = \frac{2(1 - q_C)}{1 - 2 q_C + 2 q_L} = \frac{2(1 - \hat{q})(1 - q_C)}{1 + \hat{q} - 2 q_C}, \qquad \text{artefact\_share}_{\text{uneven}}(q_C, q_L) = \frac{M(q_C, q_L)\,\Delta_{\text{art}}}{\beta_C}.$$
- **Identifiability singularity:** The denominator $1 - 2 q_C + 2 q_L$ decreases linearly in $q_C$ and vanishes at
  $$q_C^{\text{sing}} = \frac{1 + \hat{q}}{2} = 0.62690.$$
  At $q_C \to 0.6269$, a pure recovery artefact produces identical slopes on single-border and concordant events ($\Delta_{\text{art}} \to 0$), so no contrast between border strata can separate recovery bias from biological preference.

### 3.2 Data-Supported Lower Bound & Parametric Estimates

1. **Unbiased non-parametric Jensen lower bounds** ($\mathbb{E}[h(g)^2] \le \mathbb{E}[q^2 \mid \text{det}] = T$ for any observable stratum $g$):
   | Grouping `g` | Unbiased `T` lower bound | `qC` lower bound | Coupled `qL` | Multiplier `M(qC, qL)` | Equal-`q` rule measured share on pure artefact |
   |---|---:|---:|---:|---:|---:|
   | `plant_only` | 0.066752 | 0.26301 | 0.25066 | 1.51131 | 0.98749 |
   | `depth_only (cap 60)` | 0.090923 | 0.35825 | 0.21827 | 1.78255 | 0.83723 |
   | `depth x plant (cap 60)` | **0.093910** | **0.37002** | **0.21427** | **1.83002** | **0.81551** |
   | `depth x bio (plant x tissue, cap 60)` | 0.095375 | 0.37579 | 0.21230 | 1.85494 | 0.80456 |

   The `depth x plant` unbiased lower bound gives **`qC_min = 0.37`** (matching Pass 41 Part C `recov.py` to 4 decimal places).

2. **Parametric overdispersed Negative Binomial mixture fit (16 read-depth bins):**
   A pure Poisson mixture fails to match the observed `r = 2, 3` single-border counts (over-predicting `q_hat = 0.37–0.48`) because PCR amplification introduces per-border count overdispersion. Fitting a 3-component Negative Binomial mixture (`r_nb = 0.8283`, component means `[0.165, 1.385, 13.220]`, weights `[0.9191, 0.0748, 0.0061]`, component recovery rates `[0.140, 0.557, 0.904]`) closely matches all 16 single-border and concordant read-depth bins (`fitted q_hat = 0.2628` vs. observed `0.2538`) and implies **`qC = 0.4325`, `qL = 0.2023`, `M = 2.103`**.

3. **Upper end justification (`qC_max = 0.55`):**
   - Covers the entire non-parametric lower bound (`0.37`), the overdispersed NB mixture fit (`0.433`), the Pass 41 Part D 5-cell Gamma-Poisson upper fit (`0.551`), and the most uneven case simulated in Pass 41 Part C (`qC = 0.55`, where the pre-Ruling-A gate leaked `98%` of pure artefacts).
   - Extending the gating upper end beyond `0.55` approaches the `qC = 0.6269` singularity: at `qC = 0.60` (`M = 11.10`), pure sampling noise on a clean true `OR = 1.05` (`0%` false calls) drops PASS power to `67%–76%` (below the 80% Ruling-A threshold; see §4).

### 3.3 Committed Ruling-A Gating Grid (`BORDER_GATE_UNEVEN_QC_GRID`)

At empirical `q_hat = 0.253796`:

| Point | Role | `qC` | Coupled `qL(qC)` | `1 - 2qC + 2qL` | Multiplier `M(qC, qL)` | Equal-`q` rule share on pure artefact |
|---|---|---:|---:|---:|---:|---:|
| Equal-`q` baseline | Existing Col 5 check | 0.25380 | 0.25380 | 1.00000 | 1.49241 | 1.00000 |
| **Grid 1 (lower bound)** | **Committed Ruling A** | **0.37000** | **0.21427** | **0.68855** | **1.82994** | 0.81555 |
| **Grid 2** | **Committed Ruling A** | **0.40000** | **0.20407** | **0.60814** | **1.97323** | 0.75633 |
| **Grid 3** | **Committed Ruling A** | **0.45000** | **0.18706** | **0.47413** | **2.32005** | 0.64327 |
| **Grid 4** | **Committed Ruling A** | **0.50000** | **0.17006** | **0.34012** | **2.94017** | 0.50759 |
| **Grid 5 (upper bound)** | **Committed Ruling A** | **0.55000** | **0.15305** | **0.20610** | **4.36671** | 0.34177 |
| Sensitivity U1 | Non-gating diagnostic | 0.58000 | 0.14285 | 0.12570 | 6.68268 | 0.22332 |
| Sensitivity U2 | Non-gating diagnostic | 0.60000 | 0.13605 | 0.07209 | 11.09673 | 0.13449 |

**Exact Decision Rule (Pass 41 Ruling A):**
1. Evaluate all existing equal-recovery Col 5 checks first (`NUMERICAL_FAILURE`, `FAIL_BORDER_ARTEFACT`, `AMBIGUOUS_BORDER_NOISE`, `PASS_BORDER`). Existing `FAIL_BORDER_ARTEFACT` (`"artefact or noisy single-border calls"`), `AMBIGUOUS_BORDER_NOISE`, and `NUMERICAL_FAILURE` states are **never altered** by Ruling A.
2. If existing checks return `PASS_BORDER`, compute `artefact_share_uneven(qC, qL)` at every point of `BORDER_GATE_UNEVEN_QC_GRID = (0.37, 0.40, 0.45, 0.50, 0.55)` using the dataset's empirical `q_hat` (clamping `qC_eff = max(qC, q_hat)` if a subgroup has `q_hat > qC`).
3. If `artefact_share_uneven < 0.50` at **every** point in the committed grid, retain `PASS_BORDER`. Otherwise, downgrade `PASS_BORDER` to **`AMBIGUOUS_BORDER_UNEVEN_RECOVERY`**, which maps to overall Order-4 verdict **`AMBIGUOUS`**.

---

## 4. Ruling-A Simulation Results (`R = 100` Cohorts per Scenario)

Simulated on 100% synthetic W22-like 20-column tiles (`120` 100-kb blocks, `240` tiles, `90` candidates/tile, `N_C = 150,529` target concordant events, `q_hat = 0.2538`, scored by the frozen `exp_a_order4_pipeline.evaluate_border_recovery_gate`; full JSON in `results/tol_exp_a_border_range_sim.json`):

| Scenario | True OR | Tilt `g` | `qC_true` | False SB | **Ruling A PASS** | **Ruling A FAIL** | **Ruling A AMBIG** | Old Equal-`q` PASS | Mean `OR_C` | Mean `OR_corr` (eq-`q`) | Mean `share_eq` | Mean `max share_uneven` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pure_artefact_equal_q` | 1.00 | 0.0360 | 0.2538 | 0% | **0.00** | **1.00** | **0.00** | 0.00 | 1.0551 | 1.0001 | 0.998 | 2.916 |
| `pure_artefact_uneven_qC_0p37` | 1.00 | 0.0450 | 0.3700 | 0% | **0.00** | **1.00** | **0.00** | 0.00 | 1.0580 | 1.0107 | 0.810 | 2.366 |
| `pure_artefact_uneven_qC_0p50` | 1.00 | 0.0550 | 0.5000 | 0% | **0.00** | **0.57** | **0.43** | 0.43 | 1.0566 | 1.0274 | 0.506 | 1.480 |
| `pure_artefact_uneven_qC_0p55` | 1.00 | 0.0600 | 0.5500 | 0% | **0.03** | **0.02** | **0.95** | 0.98 | 1.0553 | 1.0365 | 0.332 | 0.970 |
| `mixture_1p01_plus_0p020` | 1.01 | 0.0200 | 0.2538 | 0% | **0.00** | **1.00** | **0.00** | 0.00 | 1.0407 | 1.0102 | 0.742 | 2.169 |
| `mixture_1p02_plus_0p015` | 1.02 | 0.0150 | 0.2538 | 0% | **0.00** | **0.73** | **0.27** | 0.27 | 1.0435 | 1.0199 | 0.533 | 1.559 |
| `mixture_1p02_plus_0p030` | 1.02 | 0.0300 | 0.2538 | 0% | **0.00** | **1.00** | **0.00** | 0.00 | 1.0666 | 1.0198 | 0.694 | 2.028 |
| `mixture_1p02_plus_0p030_uneven_qC_0p50` | 1.02 | 0.0300 | 0.5000 | 0% | **0.04** | **0.02** | **0.94** | 0.98 | 1.0511 | 1.0352 | 0.303 | 0.888 |
| `mixture_1p03_plus_0p0135` | 1.03 | 0.0135 | 0.2538 | 0% | **0.00** | **0.02** | **0.98** | 0.98 | 1.0515 | 1.0300 | 0.408 | 1.192 |
| `mixture_1p04_plus_0p010` | 1.04 | 0.0100 | 0.2538 | 0% | **0.07** | **0.04** | **0.89** | 0.96 | 1.0560 | 1.0399 | 0.280 | 0.818 |
| `true_1p05_false_0pct_equal_q` | 1.05 | 0.0000 | 0.2538 | 0% | **0.98** | **0.01** | **0.01** | 0.99 | 1.0500 | 1.0494 | 0.007 | 0.076 |
| `true_1p05_false_0pct_uneven_qC_0p50` | 1.05 | 0.0000 | 0.5000 | 0% | **0.97** | **0.02** | **0.01** | 0.98 | 1.0502 | 1.0499 | 0.001 | 0.064 |
| `true_1p05_false_0pct_uneven_qC_0p55` | 1.05 | 0.0000 | 0.5500 | 0% | **0.94** | **0.04** | **0.02** | 0.96 | 1.0503 | 1.0497 | 0.007 | 0.072 |
| `true_1p05_false_25pct_matched_obs_ratio` | 1.05 | 0.0000 | 0.3120 | 25% | **0.00** | **0.03** | **0.97** | 0.97 | 1.0498 | 1.0311 | 0.366 | 1.072 |
| `true_1p05_false_25pct_order3_q0p325` | 1.05 | 0.0000 | 0.3250 | 25% | **0.01** | **0.02** | **0.97** | 0.98 | 1.0501 | 1.0315 | 0.362 | 0.985 |
| `true_1p05_false_30pct_matched_obs_ratio` | 1.05 | 0.0000 | 0.3270 | 30% | **0.00** | **0.20** | **0.80** | 0.80 | 1.0499 | 1.0274 | 0.442 | 1.293 |

*(Zero `NUMERICAL_FAILURE` draws across all 1,600 simulated cohorts.)*

### Key Takeaways, Mandatory Ruling-A Escalation Check & Pass-42 Full-Gate Note (`Steer 211`)

> **Pass-42 Full-Gate + Ruling-A Power & O.J.R. Pre-Outcome Acceptance (`Steer 211`, `8bb2ae6`, `2026-12-29 23:15Z`):**
> - The **`94%–98%`** pass rates in the table above evaluate the **border gate alone** in a simplified synthetic simulation (`120` blocks, `240` tiles).
> - Across **all five gates + Ruling A** at real `DEV` size and the real `2.94` single-border-to-concordant ratio with **`0%` false single-border calls**, a true `OR = 1.05` passed in **`48/60` cohorts (`80%`, 95% CI `68–88%`; `11 AMBIGUOUS`, `1 FAIL`)** — sitting on the `80%` trigger rather than clearly above it (Claude Opus 5.6 Pass 42).
> - In the simplified simulation, false single-border calls lower the pass rate quickly (`56/60` at `5%`, `33/60` at `10%`, `13/60` at `15%`). On archived full-gate cohorts at **`25%` false single-border calls**, the PASS rate drops from **pre-Ruling-A `87/100` (`0.87`)** to **`0/100` (`0.00`)** under Ruling A (the `0.53` rate at `30%` false calls quoted in `docs/tol_exp_a_power_waterfall.md` is likewise a pre-Ruling-A rate).
> - `AMBIGUOUS` (`AMBIGUOUS_BORDER_UNEVEN_RECOVERY`) therefore means **"cannot be told apart from a recovery artefact"**, not evidence against an effect. On `2026-12-29 23:15Z`, **O.J.R. explicitly accepted this `AMBIGUOUS` risk prior to signing `splits/EXP_A_ORDER4_EXECUTION_LOCK.json`**.

1. **Clean true `OR = 1.05` (`0%` false single-border calls) — Simplified Border-Gate-Alone (`94–98%`) vs. Full-Gate + Ruling-A (`48/60 = 80%`):**
   - In the simplified border-gate-alone simulation (`R = 100` above), clean `OR = 1.05` (`0%` false single-border calls) passes Ruling A in **98%** (equal recovery), **97%** (uneven `qC = 0.50`), and **94%** (uneven `qC = 0.55`) of cohorts (vs. `96%–99%` pre-Ruling-A; only `1%–2%` converted to `AMBIGUOUS_BORDER_UNEVEN_RECOVERY` by sampling noise in `delta_art`). As noted above (`Steer 211`), the full 5-gate + Ruling-A rate at real size and `2.94` SB/C ratio is **`48/60 = 80%` (95% CI `68–88%`)**.
   - Non-gating upper sensitivity check confirms why `qC_max = 0.55` is the right upper boundary: extending to `qC = 0.58` reduces clean `OR = 1.05` (`0%` false calls) pass rates to `87%–89%`, and extending to `qC = 0.60` drops them to **`67%–76%`** (below 80%) due to noise amplification near the `0.6269` singularity.
2. **Uneven-recovery artefacts & mixtures — CLOSED:**
   - Pure artefacts at `qC = 0.50` (`43%` old PASS) and `qC = 0.55` (`98%` old PASS) drop to **`0%`** and **`3%`** PASS (`43%` and `95%` `AMBIGUOUS_BORDER_UNEVEN_RECOVERY`).
   - The uneven `1.02 + 0.030` (`qC = 0.50`) mixture drops from `98%` old PASS to **`4%`** PASS (`94% AMBIGUOUS`), and uniform mixtures `1.03 + 0.0135` and `1.04 + 0.010` drop from `98%`/`96%` old PASS to **`0%`** and **`7%`** PASS (`98%`/`89% AMBIGUOUS`).
3. **False single-border call trade-off (Steers 194 & 196, explicitly disclosed):**
   - If `25%–30%` of single-border calls are unphased noise (the alternative explanation for the empirical `L/C = 2.94` ratio), single-border OR is attenuated by `25%–30%` relative to concordant OR.
   - Because read counts alone cannot separate `25%–30%` false single-border calls from uneven-recovery artefacts at `qC = 0.55`, Ruling A holds **`97%`** (`25%` noise) and **`80%`** (`30%` noise) of those cohorts as **`AMBIGUOUS_BORDER_UNEVEN_RECOVERY`** (`0%–1%` PASS; `2%–20%` `FAIL_BORDER_ARTEFACT`, explicitly labeled `"artefact or noisy single-border calls"`).
   - Thus, Ruling A eliminates false-PASS leakage from uneven recovery while preserving `94%–98%` power for clean `OR = 1.05` signals and honestly quarantining attenuated single-border calls as `AMBIGUOUS` rather than falsely claiming `PASS` or falsely declaring `FAIL`.

---

## 5. Companion Pipeline Upgrades Locked Alongside Ruling A

All pipeline-side Pass 41 steers are implemented and unit-tested (`python3 -O`, `0` AST `assert`s) in `investigations/tree_of_life/exp_a_order4_pipeline.py` and `tests/test_exp_a_order4_pipeline.py`:
- **Steer 192:** `evaluate_border_recovery_gate(..., return_evidence_arrays=True)`, `extract_order4_evidence_arrays(...)`, `extract_border_evidence_arrays(...)`, `recompute_gates_from_evidence_npz(...)`, and `recompute_border_gate_from_evidence_npz(...)` enable full hashed `.npz` archival and bit-identical recomputation of all 5 gates.
- **Steer 194 (Ruling A):** `BORDER_GATE_UNEVEN_QC_GRID = (0.37, 0.40, 0.45, 0.50, 0.55)` wired into `evaluate_border_recovery_gate` and `compute_order4_verdict` (`PASS_BORDER -> AMBIGUOUS_BORDER_UNEVEN_RECOVERY -> AMBIGUOUS`).
- **Steer 196:** `FAIL_BORDER_ARTEFACT` explicitly labeled `"artefact or noisy single-border calls (cannot be told apart from a border artefact or noisy single-border calls)"`.
- **Steer 197:** `or_corrected`, `or_corrected_ci95_low`, `or_corrected_ci95_high`, `uncorrected_only_meets_or_min`, and `or_min_scale_note` (clarifying pre-detection `OR_min = 1.05` vs. post-detection observed `~1.046`) returned in both border gate and `Order4Verdict`.
- **Steer 199 (pipeline half):** `ORDER4_AUTH_LOCK_PATH` corrected to `splits/EXP_A_ORDER4_EXECUTION_LOCK.json`; legacy `run_order4_real_dev(...)` retired (unconditionally raises `RuntimeError` redirecting to `exp_a_order4_runner.py`).
- **Steer 200:** `Order4Verdict.non_gating_conflicts` records every conflict or numerical failure in `±7`, `±8`, `±15` border check, or secondary endpoints even when overall verdict is `PASS`, and `compute_order4_verdict` docstring reflects that **any** thinned reversal downgrades to `AMBIGUOUS`.
