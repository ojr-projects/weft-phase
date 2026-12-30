# Experiment A (Maize *Mu*) — Single-Shot Real `DEV` Order-4 Report

> **DETERMINISTIC VERDICT: `FAIL` (`FAIL_NO_OOF_GAIN`) — `meets_or_min_1p05 = false` (CONFIRMED & CLOSED BY CLAUDE OPUS 5.6 PASS 43, `8d77581`)**  
> **HELD-OUT SEALS INTACT:** `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) remain **strictly sealed and untouched** (`val_dev_sealed = true`, `vault_final_sealed = true` in both `investigations/tree_of_life/TOL_STAGE0_LOCK.json` and `splits/EXP_A_ORDER4_EXECUTION_LOCK.json`).  
> **STIPULATION-S1 DIAGNOSTIC PLOT (O.J.R. visual inspection requested):** [`results/fig_tol_exp_a_order4_stipulation_s1.png`](../results/fig_tol_exp_a_order4_stipulation_s1.png) (`sha256: 372bb57346f1cb12bad1531092fa408ce6d6d9285b56ae8763ff119f8f0baae9`, updated per Pass-43 Steer 220; spec [`results/tol_exp_a_order4_stipulation_s1_spec.json`](../results/tol_exp_a_order4_stipulation_s1_spec.json), `sha256: b6209d3e09a48414b08a87c945e3ad27af60f30ca5db4ad6b7654cdb7ad9ad27`).

---

## 1. Executive Summary & Pre-Registered Verdict

Under Claude Opus 5.6 Pass 42 clearance (`8bb2ae6`) and O.J.R.'s signed execution lock (`splits/EXP_A_ORDER4_EXECUTION_LOCK.json`, `sha256: ac3a4b09bd076a173e9340ed2dbd4fcedccac708fa58fc8b3761a1b70ba8cc9a`), the frozen `20`-column `order4_unified_v2.0_20col_frozen` pipeline (`exp_a_order4_runner.py` `ddaee1ee...`, `exp_a_order4_pipeline.py` `88515233...`, Corduroy `_core...so` `68a1a948...`) was executed once on the real `DEV` chromosomes (`chr1, chr4, chr7, chr10`; `GSE279993` + W22 v2 `E4_gw` exact genome-wide `31-mer` mask; archived execution log [`results/logs/tol_exp_a_order4_real_dev_run_20261230.log`](../results/logs/tol_exp_a_order4_real_dev_run_20261230.log), `sha256: 0aaa8817135a2e7e1c2beffbd5169e052ac4f53304ba2af45a91ba69ab164e31`).

Every numerical result in this report is read directly from [`results/tol_exp_a_order4_real_dev.json`](../results/tol_exp_a_order4_real_dev.json) (`sha256: 11c1658043cea16ffe85feef85a9e5c997b7135d309e62976c5a346f84927573`) and was independently confirmed in Claude Opus 5.6 Pass 43 (`8d77581`, `docs/audit/pass43_order4/`) with **0 mismatches across 162 independent non-pipeline checks** and **0 differences across 2,296 pipeline-recompute fields** over all `11` gate `.npz` archives (starting from the saved pre-gate block scores and fits; raw-position fits were not rerun).

| Criterion | Pre-Registered Rule | Observed Real `DEV` Value (`±10` Primary) | Outcome |
|---|---|---|---|
| **Final Verdict** | 4-state (`PASS / FAIL / AMBIGUOUS / NUMERICAL_FAILURE`) | **`FAIL` (`FAIL_NO_OOF_GAIN`)** (`PRIMARY_COL2_OOF_GAIN_NOT_POSITIVE`) | **FAIL** |
| **Col 1 — Fixed 10.3 bp Score** | Two-sided `100-kb` block `α = 0.025` (`panel_restricted`, `17` plants) | `β = +0.110682 ± 0.025308`, `z = 4.3730`, `p = 1.225e-05`*, **`OR = 1.01245`** (`[1.00685, 1.01808]`, `DEFF = 1.1757`) | PASS |
| **Col 2 — Positive OOF ΔLL** | 5-fold `100-kb`-buffered OOF `1.25%` block-bootstrap LB `> 0` (`n_boot = 2,000`) | `ΔLL/event = +0.0000691`, **`1.25%` boot LB = `-0.0000085`** (`< 0` in `40/40` other seeds; `13th / 91` freqs; `panel_no_target_gain`) | **FAIL** |
| **Col 3 — Beats 76 Live Rivals** | Positive lower bound vs max of `76` off-band 1-df rivals | Strongest rival **`3.00 bp`** (`+0.0002952`, **`4.27×`** stronger); margin `-0.0002261`, `LB_pct = -0.0003723`, `LB_stud = -0.0004268` | **FAIL** |
| **Col 4 — Coding Comb & LOPO** | Coding comb & `>= 14/17` positive plants | LOPO **`12 / 17`** (`< 14`); `10.0 bp` comb `+0.0000893 > 10.3 bp` (`+0.0000691`), `30.0 bp` `+0.0000592` | **FAIL** |
| **Col 5 — Border-Recovery Gate** | Equal-`q` & Pass-41 Ruling-A uneven-recovery `< 50%` artefact | **`AMBIGUOUS_BORDER_NOISE`**: **`OR_corr = 1.00602`** (`[1.00173, 1.01032]`), equal-`q` artefact **`51.50%`**, Ruling-A max **`150.69%`** | **FAIL (Ambig.)** |
| **Pre-Detection Target `OR_min`** | `OR_min = 1.05` (expected post-detection `~1.046`) | Uncorrected `1.01245`, corrected `1.00602` (`meets_or_min_1p05 = false`) | **NOT MET** |
| **Model 2 vs Model 3 (non-gating)** | `10.3 bp` 1-df vs `126`-col position-ridge (`λ = 10.0`, 5/5 folds) | `M3 vs M1 = +0.0210211`, `M2 vs M3 = -0.0209521` (`M2` captures `0.33%` of `M3`) | Negative |

*\*Pass-42 `Steer 212` / Pass-43 `Steer 219` caveat on Col-1 `p = 1.225e-05`: in Pass-42 null simulations, an unmodelled outer-band sequence tail of the observed real-`DEV` size moved the Col-1 OR by `~+0.01` (`50–57/60` null cohorts significant at Gate 1 alone, stopped by Gates 2–5). The observed Col-1 excess here is `+0.01245`.*

**Scientific Conclusion (Verified Negative Finding & Scope of Exclusion — Pass-43 Steers `216–219`):** On `150,529` concordant `E4_gw` Maize *Mu* insertions across `44,311` tiles (`6,823` `100-kb` blocks, `17` active plants; `dropped_unexplained = 0`), there is **no specific fixed-phase `10.3 bp` sequence-phase preference** (this test evaluates a DNA-sequence score, not directly measured nucleosome positions; any suggestion of nucleosome-free-region targeting is inference from the prior *Mu* literature, not tested here). Specifically:
- **What is excluded:** A fixed-phase `10.3 bp` preference of **`OR >= 1.05` is excluded at every mask** (`±7`, `±8`, `±10`, `±15 bp`; pre-Ruling-A `MDE_80% ≈ 1.034`). An observed effect of **`>= 1.02` is excluded only at the primary `±10` mask** (where the observed upper 95% bound `1.01808` corresponds to `~1.020` on the pre-detection scale) **and at `±15`** (`1.01679`); it is **not** excluded in general, because the 95% upper limits reach `1.02463` at `±8`, `1.03277` at `±7` (point estimate `1.02692`), and `1.02102` on `clean_bound_B_ts`.
- **What is NOT excluded:** A spread-out / jittered phase preference is not excluded — in Order-3 simulations, a true `OR = 1.05` with `±2 bp` phase jitter attenuated to `1.022` and failed Gate 3 in `100%` of cohorts.
- **Why the nominal Col-1 signal fails:** The tiny nominal Col-1 association at `±10 bp` (`OR = 1.01245`, recovery-corrected `OR = 1.00602`) decays monotonically as the central mask widens (`±7 → ±8 → ±10 → ±15 bp`), fails Gate 2 (`1.25%` block-bootstrap lower bound `-0.0000085 <= 0`, `< 0` in `40/40` other seeds), is exceeded **`3.0×–5.4×`** by the **`3.00 bp` rival** (hypothesized to reflect triplet/coding periodicity, though no coding-vs-noncoding split was run) across all four masks and `6/7` secondary endpoints (Col 3), fails leave-one-plant-out consistency (`12/17 < 14/17`, Col 4), is uninformative at `10-kb` thinning (`OR = 1.00081 [0.98355, 1.01837]`, overlapping the primary estimate while excluding `1.05`), and fails the Col-5 Border-Recovery Gate (`51.50%` equal-`q` artefact share rising to `150.69%` / `OR_corr = 0.99375` across the Pass-41 Ruling-A uneven-recovery grid).

---

## 2. Primary (`±10`) & Sensitivity Mask Decay (`±7 → ±8 → ±10 → ±15 bp`)

All four masks evaluate the identical `150,529` `bound_B_primary_ts` concordant events (`6,823` active `100-kb` blocks, `17` active plants) and `105,405` union tiles (`442,375` `left_only`, `442,786` `right_only`, `150,529` `concordant`, `q_hat = 0.253796`) for the Col-5 Border-Recovery Gate:

| Mask (Steps) | Col 1–5 | Observed `OR` `[95% CI]` | Col-1 `z` (`p`) | OOF `ΔLL/ev` (`10.3 bp`) | Strongest Rival (`ΔLL/ev`) | Col-3 Margin (`LB_stud`) | LOPO | `OR_corr` `[95% CI]` | Equal-`q` / Ruling-A Max Art. | Border Status |
|---|---|---|---|---|---|---|---|---|---|---|
| **`±7 bp`** (`130`) | `PPFFF` | `1.02692` `[1.02111, 1.03277]` | `9.171` (`4.67e-20`) | `+0.0003249` | **`3.00 bp`** (`+0.0009854`) | `-0.0006606` (`-0.0010591`) | `16/17` | `1.01745` `[1.01305, 1.02186]` | `34.90%` / `102.11%` | `AMBIGUOUS_BORDER_UNEVEN_RECOVERY` |
| **`±8 bp`** (`128`) | `PPFFF` | `1.01884` `[1.01309, 1.02463]` | `6.458` (`1.06e-10`) | `+0.0001574` | **`3.00 bp`** (`+0.0005688`) | `-0.0004115` (`-0.0006993`) | `12/17` | `1.01096` `[1.00659, 1.01536]` | `41.59%` / `121.70%` | `AMBIGUOUS_BORDER_UNEVEN_RECOVERY` |
| **`±10 bp` (Primary)** (`124`) | **`PFFFF`** | **`1.01245` `[1.00685, 1.01808]`** | **`4.373` (`1.23e-05`)** | **`+0.0000691`** | **`3.00 bp` (`+0.0002952`)** | **`-0.0002261` (`-0.0004268`)** | **`12/17`** | **`1.00602` `[1.00173, 1.01032]`** | **`51.50%` / `150.69%`** | **`AMBIGUOUS_BORDER_NOISE`** |
| **`±15 bp`** (`114`) | `PFFFF` | `1.01120` `[1.00564, 1.01679]` | `3.962` (`7.43e-05`) | `+0.0000567` | **`3.00 bp`** (`+0.0003045`) | `-0.0002477` (`-0.0004523`) | `12/17` | `1.00585` `[1.00158, 1.01015]` | `47.61%` / `139.30%` | `AMBIGUOUS_BORDER_UNEVEN_RECOVERY` |

Key observations across the mask sweep:
- **Monotonic shoulder decay:** Observed `OR` drops `1.02692 → 1.01884 → 1.01245 → 1.01120` (`OR_corr`: `1.01745 → 1.01096 → 1.00602 → 1.00585`) as the central mask excludes the `±7..±10 bp` target-site shoulder (`±7` 95% CI `[1.0211, 1.0328]` is disjoint from primary `±10` `[1.0069, 1.0181]`, flagged in `non_gating_conflicts`).
- **Universal `3.00 bp` rival dominance:** On every mask, `3.00 bp` beats `10.3 bp` by `3.03×` (`±7`), `3.61×` (`±8`), `4.27×` (`±10`), and `5.37×` (`±15`), driving strongly negative studentized Col-3 lower bounds (`-0.0010591` to `-0.0004268`). At `±10 bp`, the top frequencies in the 91-frequency spectrum are `3.000 bp` (`+0.0002952`), followed by the `~10.0 bp` cluster (`10.000 bp` `+0.0000893`, `10.047 bp` `+0.0000887`, `9.908 bp` `+0.0000881`, `10.095 bp` `+0.0000871`), placing `10.300 bp` (`+0.0000691`) at rank **`13 / 91`**.
- **Model 3 dominates Model 2 everywhere:** `M3 vs M1` is `+0.0221707` (`±7`), `+0.0221738` (`±8`), `+0.0210211` (`±10`), and `+0.0209939` (`±15`), whereas `M2 vs M3` is `-0.0218458` to `-0.0209371`.

---

## 3. Col-5 Border-Recovery Gate & Pass-41 Ruling-A Uneven-Recovery Grid (`±10 bp`)

On the primary full-union tile set (`105,405` union tiles, `7,959` `100-kb` blocks; `52.2%` outer single-border tiles holding `17.0%` of single-border events retained with zero silent drops; `q_hat = 0.253796`):

- **Stratum ORs:** `left_only` (`n = 442,375`) **`1.00771`** (`p = 1.283e-05`), `right_only` (`n = 442,786`) **`1.00856`** (`p = 1.118e-06`), `concordant` (`n = 150,529`) **`1.01245`** (`p = 1.228e-05`).
- **Symmetry & concordance tilt:** `p(L − R) = 0.70036`; concordance tilt `p(C | det) = 0.10640` (non-significant).
- **Equal-`q` recovery-corrected estimate:** `β_corr = +0.05368 ± 0.01948` (`z = 2.755`, `p = 0.00586`), **`OR_corr = 1.00602`** (`95%` CI **`[1.00173, 1.01032]`**), equal-`q` artefact share **`51.50%`** (`0.51501`), status **`AMBIGUOUS_BORDER_NOISE`** (single-border estimates are attenuated without a significant concordance tilt to separate signal from artefact).
- **Concordant-tile-restricted sensitivity (`367,274` L / `367,715` R / `150,529` C, `q_hat = 0.290583`):** `L_OR = 1.00506`, `R_OR = 1.00774`, `C_OR = 1.01245`, **`OR_corr = 1.00388`** (`[0.99962, 1.00816]`), equal-`q` artefact share **`68.72%`**, Ruling-A max **`162.26%`**, `p_LR = 0.26723`, `p_C|D = 0.03350`, status **`AMBIGUOUS_BORDER_NOISE`**.

**Pass-41 Ruling-A Uneven-Recovery Grid (`±10 bp` primary full-union):**

| Assumed `qC` | Derived `qL` | Multiplier | Uneven Artefact Share | `β_corr` (Uneven) | **`OR_corr` (Uneven)** | Passes `< 50%` Limit? |
|---:|---:|---:|---:|---:|---:|---|
| `0.37` | `0.21427` | `1.8299` | `63.15%` (`0.6315`) | `+0.04079` | **`1.00457`** | No |
| `0.40` | `0.20407` | `1.9732` | `68.09%` (`0.6809`) | `+0.03531` | **`1.00396`** | No |
| `0.45` | `0.18706` | `2.3200` | `80.06%` (`0.8006`) | `+0.02207` | **`1.00247`** | No |
| `0.50` | `0.17006` | `2.9402` | `101.46%` (`1.0146`) | `-0.00162` | **`0.99982`** | No |
| `0.55` | `0.15305` | `4.3667` | `150.69%` (`1.5069`) | `-0.05611` | **`0.99375`** | No |

Across the entire committed uneven-recovery range (`qC = 0.37 → 0.55`), `OR_corr` falls monotonically from **`1.00457` to `0.99375`** and artefact share exceeds `50%` at every grid point (`63.15% → 150.69%`). All sensitivity masks likewise cross `100%` max uneven artefact share (`±7`: `102.11%`, `OR_corr = 0.99944`; `±8`: `121.70%`, `0.99596`; `±15`: `139.30%`, `0.99563`).

---

## 4. All 7 Pre-Registered Secondary Endpoints (`±10 bp`)

| Endpoint | `N` Events (`100-kb` Blk) | Col 1–5 | Observed `OR` `[95% CI]` | Col-1 `z` (`p`) | OOF `ΔLL/ev` | Strongest Rival (`ΔLL/ev`) | LOPO | Border Status (`OR_corr` `[95% CI]`) |
|---|---:|---|---|---|---|---|---|---|
| **`thinned_10kb`** *(Col-1 check)* | `12,545` (`6,761`) | `FFFF-` | **`1.00081`** `[0.98355, 1.01837]` | `0.091` (`0.9272`) | `-0.0000830` | **`3.00 bp`** (`+0.0009975`) | `4/17` | `NOT_EVALUATED` |
| **`bound_B_inv_m_coord`** | `134,066`* (`6,823`) | `PFFF-` | `1.01181` `[1.00656, 1.01709]` | `4.421` (`9.82e-06`) | `+0.0000605` | **`3.00 bp`** (`+0.0002201`) | `12/17` | `NOT_EVALUATED` |
| **`singleton_1p1t`** | `74,209` (`6,706`) | `PFFFF` | `1.01088` `[1.00348, 1.01833]` | `2.886` (`0.00390`) | `+0.0000411` | **`9.91 bp`** (`+0.0000616`) | `12/17` | `AMBIGUOUS_BORDER_NOISE` (`1.00480` `[0.99896, 1.01068]`) |
| **`bound_B_strict`** | `136,074` (`6,819`) | `PFFFF` | `1.01063` `[1.00502, 1.01627]` | `3.725` (`1.95e-04`) | `+0.0000487` | **`3.00 bp`** (`+0.0001941`) | `12/17` | `AMBIGUOUS_BORDER_NOISE` (`1.00484` `[1.00042, 1.00928]`) |
| **`bound_C_ts`** | `189,901` (`6,828`) | `PFFFF` | `1.00729` `[1.00204, 1.01256]` | `2.723` (`0.00646`) | `+0.0000220` | **`3.00 bp`** (`+0.0003085`) | `12/17` | `PASS_BORDER` (`1.00675` `[1.00294, 1.01057]`) |
| **`bound_C_all`** | `217,999` (`6,830`) | `FFFFF` | `1.00625` `[1.00031, 1.01223]` | `2.062` (`0.03917`) | `+0.0000137` | **`3.00 bp`** (`+0.0003572`) | `11/17` | `PASS_BORDER` (`1.00715` `[1.00341, 1.01090]`) |
| **`clean_bound_B_ts`** | `129,955` (`6,723`) | `PPFFF` | `1.01499` `[1.00900, 1.02102]` | `4.923` (`8.52e-07`) | `+0.0001020` | **`3.00 bp`** (`+0.0002844`) | `13/17` | `AMBIGUOUS_BORDER_NOISE` (`1.00500` `[1.00039, 1.00963]`) |

*\*Effective inverse-multiplicity weight sum across `150,529` coordinate-weighted events.*

Not a single secondary endpoint clears Col 3 or Col 4. Notably:
- **`thinned_10kb`** (where dense local hotspots are thinned to `D_min = 10 kb`; `OR = 1.00081, z = 0.091, p = 0.9272`, OOF `-0.0000830`, LOPO `4/17`) is **uninformative at this effect size** (Pass-43 `Steer 217`): its 95% CI `[0.98355, 1.01837]` contains the primary estimate `1.01245` (differing by `~1.4` SE), and it had only `~20%` power to detect `1.01245`, while providing strong evidence against `OR >= 1.05`.
- **`clean_bound_B_ts`** (excluding `B73 MuKiller` and GEO-mismatched samples) is the only secondary endpoint to clear Col 2, and that Col-2 pass is **marginal** (failing in `4/40` other bootstrap seeds per Pass-43 `Steer 218`); it fails Col 3 (`3.00 bp` beats `10.3 bp`, margin `-0.0001824`), Col 4 (`13/17 < 14`), and Col 5 (`AMBIGUOUS_BORDER_NOISE`, `OR_corr = 1.00500`) regardless.
- Even on `bound_C_ts` and `bound_C_all` where Col-5 Border passes (`OR_corr = 1.00675 / 1.00715`), Col 2–4 all fail, observed ORs are `< 1.008`, and per the Steer-180/183 caveat, a border pass cannot rule out recovery bias shared identically by both borders.

---

## 5. Steer-183 Read-Depth & Tissue Border Breakdowns (`±10 bp`, Non-Gating)

| Subgroup | `N` (`L / R / C`) | `q_hat` | `L_OR` | `R_OR` | `C_OR` | `OR_corr` `[95% CI]` | Equal-`q` / Max Uneven Art. | `p_LR` / `p_C\|D` | Status |
|---|---|---|---|---|---|---|---|---|---|
| **Read depth `= 1`** *(L/R only)* | `344,405 / 344,440 / 0` | — | `1.00823` | `1.00827` | — | — | — | `z_L=4.29`, `z_R=4.36` | `per_stratum_only` |
| **Read depth `2–3`** | `84,693 / 85,011 / 74,658` | `0.4680` | `1.00621` | `1.00978` | `1.00907` | `1.00793` `[1.00238, 1.01351]` | `12.60%` / `15.41%` | `0.481` / `0.816` | `PASS_BORDER` |
| **Read depth `>= 4`** | `13,277 / 13,335 / 75,871` | `0.8508` | `1.00382` | `1.00821` | `1.01581` | `1.01287` `[1.00620, 1.01959]` | `18.44%` / `18.44%` | `0.722` / `0.162` | `PASS_BORDER` |
| **Tissue `Endosperm`** | `224,963 / 225,652 / 75,690` | `0.2515` | `1.00678` | `1.00620` | `1.01221` | `1.00366` `[0.99773, 1.00963]` | `69.89%` / `207.66%` | `0.852` / `0.265` | `AMBIGUOUS_BORDER_NOISE` |
| **Tissue `Pollen`** | `57,651 / 57,527 / 33,521` | `0.3679` | `1.00993` | `1.00286` | `1.01697` | `1.00362` `[0.99545, 1.01185]` | `78.55%` / `131.94%` | `0.231` / `0.053` | `AMBIGUOUS_BORDER_NOISE` |
| **Tissue `Primary_Leaf`** | `146,063 / 145,891 / 35,396` | `0.1952` | `1.00982` | `1.01335` | `1.01113` | `1.01185` `[1.00295, 1.02084]` | `-6.44%` / `-8.92%` | `0.356` / `0.847` | `PASS_BORDER` |
| **Tissue `Root`** | `13,698 / 13,716 / 5,922` | `0.3017` | `0.99180` | `1.02145` | `0.99902` | `1.00950` `[0.98958, 1.02983]` | `1065.6%` / `2377.4%` | `0.017` / `0.733` | `FAIL_BORDER_ARTEFACT`* |

*\*Per Steer 196, `FAIL_BORDER_ARTEFACT` means artefact or noisy single-border calls (cannot be told apart); per Steer 180/183, `PASS_BORDER` cannot rule out recovery bias shared identically by both borders.*

Even in `reads_ge4` (`OR_corr = 1.01287`) and `Primary_Leaf` (`OR_corr = 1.01185`), effect sizes remain tiny (`<< 1.05`), while the two largest concordant tissues (`Endosperm` `75,690`, `Pollen` `33,521`) both collapse to `OR_corr = 1.0036` (`95%` CIs crossing `1.000`, `70–79%` equal-`q` artefact share).

---

## 6. Governance Compliance, `Steer 212` Non-Trigger & Stipulation-S1 Visual Inspection

- **`Steer 212` Post-`PASS` Outer-Band Sensitivity Check Not Triggered:** O.J.R.'s 2026-12-29 `23:15Z` pre-outcome sign-off approved the pre-set `Steer 212` outer-band check (`±16..±25` & `±26..±35` `GC` & `WW-SS`, non-verdict-changing) strictly as a **post-`PASS`** diagnostic. Because the single-shot real `DEV` run returned **`FAIL` (`FAIL_NO_OOF_GAIN`)**, `Steer 212` was not triggered and no additional real-`DEV` analysis was run.
- **Single-Shot Lock, Archived Run Log & Held-Out Seals:** Run receipt [`results/tol_exp_a_order4_run_receipt.json`](../results/tol_exp_a_order4_run_receipt.json) (`status = "completed"`, `git_head = bf994f168d8c1727ea2f1fa362194b2a383e7e91`, UTC `2026-12-29T23:21:01Z → 2026-12-30T09:16:47Z`, wall `9h 55m 46s` / `elapsed_sec = 38,030.838 s`, peak RSS `3.0253 GB`) and archived execution log [`results/logs/tol_exp_a_order4_real_dev_run_20261230.log`](../results/logs/tol_exp_a_order4_real_dev_run_20261230.log) (`sha256: 0aaa8817135a2e7e1c2beffbd5169e052ac4f53304ba2af45a91ba69ab164e31`, `/usr/bin/time -v` wall `9:56:02`, max RSS `2,954,376 KB`, `Exit status: 0`, `EXIT_CODE = 0`) permanently block any repeat invocation (`Order4RepeatRunError`). Both `VAL_DEV` and `VAULT_FINAL` remain **100% sealed and untouched**.
- **Stipulation-S1 Visual Audit (`results/fig_tol_exp_a_order4_stipulation_s1.png`, `sha256: 372bb573...`):** Visual inspection confirms all 5 panels (A: `±10/±7/±8/±15` masks, B: Primary + 7 secondary endpoints forest plot with `thinned_10kb` labelled `"CI overlaps primary; not significant"` and `bound_B_inv_m_coord` effective `n_eff=134,066`, C: Union vs Restricted Col-5 Border-Recovery Gate with 4-decimal `[0.9996, 1.0082]` restricted CI, D1: Read-depth & tissue breakdowns, D2: full 91-frequency rival spectrum showing `3.00 bp` towering at `2.95 × 10^-4` over `10.3 bp` at `0.69 × 10^-4`) are crisp, legible, free of overlap/clipping, and exact against the JSON. **O.J.R. visual inspection of [`results/fig_tol_exp_a_order4_stipulation_s1.png`](../results/fig_tol_exp_a_order4_stipulation_s1.png) is formally requested.**

---

## 7. Local Evidence Archive SHA256 Manifest (19 `.npz` Files — Retained Uncommitted on Disk)

Per repository size hygiene (`< 50 MB` blob rule), the `19` pre-gate evidence `.npz` archives (`275.92 MB` total under `results/order4_evidence/`) and `12` atomic checkpoints (`0.17 MB` under `results/tol_exp_a_order4_checkpoints/`) are retained intact on local disk and NOT committed to git; all `31` exact SHA256 digests are locked in [`results/tol_exp_a_order4_run_receipt.json`](../results/tol_exp_a_order4_run_receipt.json) and independently confirmed in Pass 43 (`8d77581`, `docs/audit/pass43_order4/`: **0 mismatches in 162 independent non-pipeline checks** and **0 differences in 2,296 pipeline-recompute fields** across all `11` gate archives):

| # | Evidence File (`results/order4_evidence/`) | SHA256 | Independent Recomputation |
|---:|---|---|---|
| 1 | `mask_pm10.npz` | `2751745413a96d9d50b311d23373285530341027feb4a69069289a72e771aa87` | `0` mismatches |
| 2 | `mask_pm7.npz` | `7d070053b799c3edb38796f424ea562c48ac15c05fe180d1edf8224332ccaa93` | `0` mismatches |
| 3 | `mask_pm8.npz` | `2e7fd3613f2afa3fa874d41b72bb826014f571ec0e183a23285c6183fa52d03f` | `0` mismatches |
| 4 | `mask_pm15.npz` | `ddeed58333b0888dbe12abfd3c4f84965f834004d4824c1516d6ea8db479900f` | `0` mismatches |
| 5 | `endpoint_thinned_10kb_pm10.npz` | `5412bbd04a378cf6eaa78493967bc507cbe4ed9a26ceddd7449504c481082cea` | `0` mismatches |
| 6 | `endpoint_bound_B_inv_m_coord_pm10.npz` | `c13e95b79ca445783050f14e0c809a69cd26f2b6f02ad040e320ee13df125521` | `0` mismatches |
| 7 | `endpoint_singleton_1p1t_pm10.npz` | `961f920f1f553578b4a824201162007dc0d187a70be1f6bcae70cc74c085603c` | `0` mismatches |
| 8 | `endpoint_bound_B_strict_pm10.npz` | `a21c5ac3fb91a6d550ea8a8eb95dbf34c8e27c0c75fb4ea47e5eb2554575d695` | `0` mismatches |
| 9 | `endpoint_bound_C_ts_pm10.npz` | `79afe8069c032b32416fb30bd62d9cb10381376629f7090dc45277f1bb03d677` | `0` mismatches |
| 10 | `endpoint_bound_C_all_pm10.npz` | `6d7418ce05d7e0105413c5ddd937b01e9096878470775869174fb06c394db3ef` | `0` mismatches |
| 11 | `endpoint_clean_bound_B_ts_pm10.npz` | `6035e258beb2fd5b1b6264480ed98415b61ac107fd05edeb8a345bc565b4bf6a` | `0` mismatches |
| 12 | `border_pm10_concordant_tile_restricted.npz` | `501b6df6a69a6e52fb48b90702219533b2fc06d989785a33dc220ec3dfd51baf` | `0` mismatches |
| 13 | `border_pm10_read_depth_reads_1.npz` | `b9d716fce8011424032a44d6ae73b58d7e3797b9de23e48cacdc713496e45e36` | `0` mismatches (L/R-only) |
| 14 | `border_pm10_read_depth_reads_2_3.npz` | `c4e01a112cc0b821a49666631935289595eb9f1f0818743087a0e5db46395a08` | `0` mismatches |
| 15 | `border_pm10_read_depth_reads_ge4.npz` | `5dda972373e401b338f5ffa3700978c4307a09fdfeacd80de7134ad1d4b3c44f` | `0` mismatches |
| 16 | `border_pm10_tissue_Endosperm.npz` | `acb781661be281c09ed901ad8a6f4b5fd22f364bf0ca3da36440b3635259a8aa` | `0` mismatches |
| 17 | `border_pm10_tissue_Pollen.npz` | `25dd081f1b9ee1dfa6a10a79643bb70731eb569ced66fcdedff3af242c49949b` | `0` mismatches |
| 18 | `border_pm10_tissue_Primary_Leaf.npz` | `3ad7f400e1e094cef384fabffae831202c860336521031076b2b0bd8834313e4` | `0` mismatches |
| 19 | `border_pm10_tissue_Root.npz` | `98088fe8e733429f06bffb85d6c983d0a7dabaf7306bcbf776afc10507cb11db` | `0` mismatches |
