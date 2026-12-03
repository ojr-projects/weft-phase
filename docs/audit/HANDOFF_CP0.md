# Audit Handoff — `CP0` Fixes (Pass 5 — Addressing Pass 4 Steers `14–17`) — `WEFT-Phase`

## 1. Commit & Scope
- **Prior Audited `CP0` Snapshot (Pass 4 — NOT signed off):** `9d17932` / `134368e` (Pass 4 log & check script committed at `218aec7`).
- **Submitted `CP0` Fix Commit (Pass 5):** `6f494e5` (`git diff 218aec7..6f494e5` covers all Pass 4 fixes; `HEAD` adds only `AUDIT_STATE.md` and this updated `docs/audit/HANDOFF_CP0.md`).
- **Files Changed / Added (`218aec7..HEAD`):**
  - Core DSP + matching + macro-block engine (`555 LOC`): `pilot/dsp_core.py`
  - New Steer 15 `CP1`-path null calibration script & artifact: `pilot/cp0_g02_cp1_null_calibration.py`, `results/cp0_g02_cp1_null_calibration.json`, `results/fig_cp0_g02_cp1_null_calibration.png`
  - Updated `CP0` scripts, results & plots: `pilot/cp0_g01_synthetic_oracles.py`, `pilot/cp0_g03_dyads_and_acf.py`, `pilot/cp0_g03_human_somatic_and_splits.py`, `pilot/plot_cp0.py`, `results/cp0_downloads_aws.json`, `results/cp0_g01_synthetic.json`, `results/cp0_g03_dyads_acf.json`, `results/cp0_g03_human_somatic.json`, `results/fig_cp0_g01_oracles.png`, `results/fig_cp0_g02_null_calibration.png`, `results/fig_cp0_g03_acf.png`
  - Governance & split protocol updates: `ROADMAP.md`, `splits/SPLIT_PROTOCOL.md`, `AUDIT_STATE.md`, `docs/audit/HANDOFF_CP0.md`
  - **Local Staged Tables Present for Direct Inspection (`data/staged/`, gitignored, `57 MB`, all `20/20` files verified against SHA256 hashes in `cp0_g03_dyads_acf.json` & `cp0_g03_human_somatic.json`):** all `*_dev_{dyads,ctrls,matched_dyads,matched_ctrls}.tsv.gz` for Yeast, Human `GSE296340`/`GSE36979`, Mouse `GSE82127` (chem + MNase), and `human_dev_somatic.tsv.gz`.
- **Files Untouched (including Steer 14 no-rerun guarantee):** `results/cp0_g02_real_nulls.json`, `results/cp0_g02_oracle_fail_gc.json`, `pilot/cp0_g02_real_nulls.py`, `pilot/cp0_g02_oracle_fail_gc.py`, `splits/*_chrom_splits.tsv` (unchanged SHA256s), `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `docs/audit/pass4_cp0_check.py`. **ZERO `CP1`/`G1` statistics computed; `VAL_DEV` & `VAULT_FINAL` untouched; zero secrets/IPs/buckets/keypaths in tracked files.**

## 2. Steer-by-Steer Closure & Claims-to-Artifacts Ledger

### Steer 14 `[BLOCKING]` — Honest `G0.2` Record & Complete Plot (NO Reruns, NO New Seeds)
- **Explicit deviation record (also stated in `AUDIT_STATE.md` and `ROADMAP.md` §4):** Registered `G0.2` (`results/cp0_g02_real_nulls.json`, `all_passed: false`) was **NOT met as registered** on two exact lines:
  1. `3/22` `λ_p` values (`1.0507`, `0.9371`, `0.9477`) sit outside `[0.95, 1.05]` (`SE ≈ 0.029–0.030` across `22` simultaneous draws at `10k/20k` draws; intentionally not re-rolled), and per Steer 15 both `λ_p` and tiled FWER are fixed near nominal by construction.
  2. Registered oracle-fail arm (b) (`unstratified GC-shifted halves MUST fail FWER > 0.15`) did **not** fail: `unstratified_GC_raw_FWER_Scross = 0.064` (`oracle_fail.pass: false`). Supplement `results/cp0_g02_oracle_fail_gc.json` also records `oracle_fail_pass: false` (`unmasked_un_detrended` `FWER_S1 = 0.098`; its `FWER_Scross = 0.264` drops to `0.038` under `umap k50 + rmsk + TRF` without detrending, showing a repeat-masking effect rather than a GC-shift failure).
- **Plot fixed:** [`results/fig_cp0_g02_null_calibration.png`](../../results/fig_cp0_g02_null_calibration.png) now displays analytic `λ` (Panel A), BOTH `λ_p` series with the 3 red excursions labeled (Panel B), AND the registered GC-shift bar (`0.064`) plus all 3 rows from `cp0_g02_oracle_fail_gc.json` alongside the overlapping oracle-fail (Panel C).
- **Decision for O.J.R.:** Accepting `G0.2` with these recorded deviations (relying on Steer 15 below for actual `CP1`-path null calibration) is O.J.R.'s decision, as Fable recommended in Pass 4.

### Steer 15 `[BLOCKING]` — Real-Sequence `CP1`-Path Non-Exchangeable Null Calibration
- **Script & Artifacts:** `pilot/cp0_g02_cp1_null_calibration.py` (calling the exact shared `pilot/dsp_core.py` `whole_window_valid_mask`, `match_1to1_composition`, and `macroblock_perm_and_boot`) → `results/cp0_g02_cp1_null_calibration.json`; Stipulation-S1 plot: [`results/fig_cp0_g02_cp1_null_calibration.png`](../../results/fig_cp0_g02_cp1_null_calibration.png).
- **Input:** `2,240,033` edge-unbiased whole-147bp-valid control windows across all 11 human `DEV` autosomes (`123,788` 10-kb macro-blocks; **ZERO real dyads or mutations touched**).

| Steer 15 Arm (Non-Exchangeable Real Human `DEV` Sequence) | `n_reps` | `FWER_S1` (1-sided / 2-sided) | `FWER_Scross` (1-sided / 2-sided) | `Boot CI95 excl 0` (`S1`/`S_cross`) | Status (`<= 0.065`) |
|---|---:|---|---|---|---|
| **Arm (a) Disjoint `1-Mb vs 1-Mb`** (unmatched) | `671` | `0.0492` / `0.0537` | `0.0462` / `0.0402` | `0.0045` / `0.0611` | **PASS** |
| **Arm (a) Disjoint `1-Mb vs 1-Mb`** (`1:1` matched) | `669` | `0.0538` / `0.0523` | `0.0448` / `0.0404` | `0.0000` / `0.0643` | **PASS** |
| **Arm (a) `10-Mb` alternating `1-Mb`** (unmatched) | `500` | `0.0580` / `0.0560` | `0.0380` / `0.0380` | `0.0040` / `0.0680` | **PASS** |
| **Arm (a) `10-Mb` alternating `1-Mb`** (`1:1` matched) | `500` | `0.0460` / `0.0520` | `0.0420` / `0.0460` | `0.0060` / `0.0660` | **PASS** |
| **Arm (b) Top vs Bottom GC-tercile blocks** (unmatched) | `500` | `0.0220` / `0.0400` | `0.0500` / `0.0520` | `0.0000` / `0.0660` | **PASS** |
| **Arm (b) Top vs Bottom GC-tercile blocks** (`1:1` matched) | `500` | `0.0420` / `0.0400` | **`0.0680`** / `0.0600` | `0.0040` / `0.0700` | **1-sided `0.068` (`34/500`, `+1.85 SE`); 2-sided PASS** |
| **Arm (d) Claim (A) macro-block dyad-shift null (`chr22`)** | `500` | `0.0180` | *N/A* | *N/A* | **PASS** |
| **Arm (c) Oracle-Fail (overlapping `stride=10`, naive perm)** | `500` | **`0.5260`** | **`0.6820`** | *N/A* | **FAILS `> 0.15` AS REQ.** |

*(Honest note: Arm (b) matched 1-sided `S_cross = 0.0680` (`34/500`, binomial `SE = 0.0098`) sits `0.003` above `0.065`, leaving `steer15_all_gating_arms_passed: false` in JSON; intentionally not seed-shopped. Its 2-sided counterpart is `0.0600`, its unmatched counterpart is `0.0500`, and all Arm (a) & Arm (d) entries are `<= 0.058`.)*

### Steer 16 `[BLOCKING]` — Whole-147bp Validity, Edge-Unbiased Controls, 1:1 Matching, BigWig Audit & Local Staged Tables
- **Script & Artifact:** `pilot/cp0_g03_dyads_and_acf.py` → `results/cp0_g03_dyads_acf.json` (plus all 20 compact staged tables pulled to local `data/staged/` and verified 100% SHA256-exact).
- **(16a) Real-dataset mask-edge & dyad-exclusion diagnostics (unified whole-147bp validity + random-priority control thinning):**

| Dataset (`DEV`, `D_min = 200 bp`) | `N_dyads_thinned` | `N_ctrl_unmatched` | **`N_ctrl_matched_1to1`** (`caliper=0.50 SD`) | `N_macroblocks` (matched) | `first_valid_run` (`dyad`/`ctrl`) | `masked_L73 / R73` | `fully_valid_147bp` | `300–305 bp` (`right`/`left` of dyad) | `mean |ΔGC|` / `ΔGC` bias | `CP1` Role (`>= 5,000` floor) |
|---|---:|---:|---:|---:|---|---|---|---|---|---|
| **Human `GSE296340` interphase** | `1,230,816` | `562,083` | **`530,769`** | `130,064` | `0.0` / `0.0` | `0.0 / 0.0` | `1.0` | `0.0209 / 0.0208` | `0.00402 / +0.00040` | **PASS** (Claim A primary; metaphase `1,181,865`; shared `208,444`; `GSE36979` `876,926`) |
| **Mouse `GSE82127` chemical** | `922,230` | `1,053,768` | **`837,983`** | `121,700` | `0.0` / `0.0` | `0.0 / 0.0` | `1.0` | `0.0229 / 0.0227` | `0.00422 / -0.00022` | **PASS** (`G1.0` & `G1.B` mandatory) |
| **Mouse `GSE82127` MNase** | `1,409,084` | `484,484` | **`388,674`** | `120,335` | `0.0` / `0.0` | `0.0 / 0.0` | `1.0` | `0.0358 / 0.0352` | `0.00408 / +0.00113` | **PASS** (`G1.B` mandatory) |
| **Yeast `GSE36063` chemical** | `8,176` | `5,216` | **`3,644`** | `534` | `0.0` / `0.0` | `0.0 / 0.0` | `1.0` | `0.0450 / 0.0445` | `0.00708 / +0.00056` | **`DROPPED_FROM_G1B`** (`< 5,000`; `G1.0` descriptive only) |

- **(16c) `GSE296340` bigWig format audit (`bigwig_format_audit` in `cp0_g03_dyads_acf.json`):** All 4 `_umap.bw` files (`GSM8968767–GSM8968770`, `7.00–7.08M` `DEV` intervals each) have **`width_min = p50 = p95 = max = 1 bp` (`frac_width_eq_1 = 1.0`)**, **`nn_spacing_min = 121 bp`**, **`nn_spacing_p50 = 175–180 bp`**, **`frac_spacing_lt_100bp = 0.0`** → confirmed **author sparse 1-bp unique dyad maps**. Calling/pooling rule documented explicitly in `SPLIT_PROTOCOL.md` §2.1 & JSON: pool `rep1 + rep2` whole-147bp-valid calls (`2.30–2.38M`/rep), retain `score >= pooled median` (`3.74` interphase, `frac_kept = 0.5011`), greedy thin at `D_min = 200 bp`.

### Steer 17 `[WORDING]` — All 9 Items `(a)–(i)` Addressed
- **(a) ACF scope:** Explicitly noted in `cp0_g03_dyads_acf.json`, `ROADMAP.md`, and `fig_cp0_g03_acf.png` (`<= 0.8 Mb` unmasked `W-S S_cross`, search floor `200 bp`; 10-kb block independence tested in Steer 15).
- **(b) Conservative MDEs:** Reported both window/iid and cluster-level MDEs: `SBS17b` `MDE_80%` = `0.76%` (iid all-mut), `1.20%` (40% on-dyad), **`2.35%`** (40% on-dyad + donor-clustered); dyad macro-block Cohen's `d` = `0.0110` (human), `0.0114` (mouse chem & MNase), `0.1714` (yeast).
- **(c) Symmetric gap:** `ROADMAP.md` §2 & `dsp_core.py` now state exact `g = 13 bp` on 147-bp base channel (`[-73,-7]` & `[+7,+73]`, 13 excluded central bases) and `g = 12` steps on 146-step dinucleotide channels.
- **(d) `G0.1(3)` `±2.0 SE` + Markov noise:** Restored `2.0 SE` in `ROADMAP.md` & `cp0_g01_synthetic_oracles.py` and added AR(1) Markov (`ρ = 0.4`, `1,000` sims: naive `0.8869`, cross-fit `0.00078 ± 0.00152`, `z = 0.514`; Gaussian `z = 1.064`; **`6/6 PASS`**).
- **(e) Yeast mask:** Upgraded to canonical both-strand 50-mer uniqueness within `DEV` + TRF, and explicitly documented lack of UCSC RepeatMasker/umap for `sacCer2` in `SPLIT_PROTOCOL.md` §2.1 & JSON.
- **(f) Train-fold `M0` scaling:** Added `fit_m0_scaler(train_codes)` and optional `(mu, sd)` arguments to `m0_composition_features` in `pilot/dsp_core.py`.
- **(g) MNase tie-breaking & `>= median` share:** Explicitly recorded `"tie_breaking": "leftmost_position_within_60bp_bin"` and `"frac_kept_ge_median": 0.5801` (mouse MNase median `5.0`) in JSON & `SPLIT_PROTOCOL.md`.
- **(h) `fig_cp0_g01_oracles.png` Panel C:** Now plots the actual simulated `case3_sim_r_obs` (`50,000` simulated mutations) alongside the fitted and predicted cosines.
- **(i) `SBS17b=0, SBS28>0` sample count:** Machine-written in `cp0_g03_human_somatic.json`: **`11`** PCAWG samples (all `11` `-US` controlled-access), `0` non-PCAWG, `0` open-access.

## 3. O.J.R. Stipulation-S1 Plot Inspection & Decision Requests
O.J.R., please inspect all four updated `CP0` Stipulation-S1 plots:
1. [`results/fig_cp0_g01_oracles.png`](../../results/fig_cp0_g01_oracles.png) — updated with AR(1) Markov Rayleigh proof + actual simulated `r_obs(d) - 1` points in Panel C (Steers 17d, 17h).
2. [`results/fig_cp0_g02_null_calibration.png`](../../results/fig_cp0_g02_null_calibration.png) — updated with `λ_p` (3 red excursions) + registered GC-shift (`0.064`) + all 3 GC-arm supplement rows (Steer 14).
3. [`results/fig_cp0_g02_cp1_null_calibration.png`](../../results/fig_cp0_g02_cp1_null_calibration.png) — new Steer 15 real-sequence `CP1`-path non-exchangeable calibration plot (Arms a, b, d vs Arm c overlapping oracle-fail).
4. [`results/fig_cp0_g03_acf.png`](../../results/fig_cp0_g03_acf.png) — 3-species spatial ACF with Steer 17a scope explicitly noted.

*(Open decision for O.J.R.: accept `G0.2` with the recorded Steer 14 deviations and the single `0.068` (`34/500`, `+1.85 SE`) 1-sided Steer 15 Arm (b) tick, unlocking `CP1` once Fable verifies Steers 14–17 in Pass 5.)*

## 4. Copy-Paste Prompt for Claude Fable (Pass 5 — `CP0` Fix Verification)
```text
Verify weft-phase Pass 4 CP0 fixes (Pass 5) at commit 6f494e5 (plus HEAD for AUDIT_STATE.md & docs/audit/HANDOFF_CP0.md; diff from Pass 4 log commit 218aec7).
Start with docs/audit/HANDOFF_CP0.md, then inspect pilot/dsp_core.py, pilot/cp0_g02_cp1_null_calibration.py, pilot/cp0_g03_dyads_and_acf.py, pilot/cp0_g01_synthetic_oracles.py, pilot/cp0_g03_human_somatic_and_splits.py, pilot/plot_cp0.py, results/cp0_g02_cp1_null_calibration.json, results/cp0_g03_dyads_acf.json, the local staged tables in data/staged/ (all 20 files present for direct verification), and all 4 Stipulation-S1 plots results/fig_cp0_*.png.
Verify closure of Steers 14, 15, 16, and 17 (including honest G0.2 deviation record with untouched cp0_g02_real_nulls.json, Steer 15 CP1-path calibration + Arm b 0.068 1-sided note, Steer 16 mask-edge tables, 1:1 matching & yeast drop from G1.B, and GSE296340 bigWig format audit).
Append Pass 5 to docs/audit/AUDIT_LOG.md with explicit scope declaration, steer closure table, O.J.R. Stipulation-S1 plot review pointers, and whether CP0 can now be signed off to unlock CP1.
```
