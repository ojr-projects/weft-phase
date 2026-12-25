# Audit Handoff — `CP1` Fixes (Pass 7 — Addressing Pass 6 Steers `18–20`) — `WEFT-Phase`

## 1. Commit & Scope
- **Prior Audited `CP1` Snapshot (Pass 6 — NOT signed off):** `8d9d39f` / `9d76cc6` (Pass 6 log & check script committed at `5be5f46`).
- **Submitted `CP1` Fix Commit (Pass 7):** `b306b21` (`git diff 5be5f46..b306b21` covers all Pass 6 fixes; `HEAD` adds only `ROADMAP.md`, `AUDIT_STATE.md`, and this updated `docs/audit/HANDOFF_CP1.md`).
- **Confirmed Two-Claim Status (`DEV` Split Only; Pass 6 Confirmed):**
  1. **Claim (A) (`G1.A` — WEFT v1 Steer 9 Closure):** **`DEV`-only numeric pass on criteria `(i)–(iv)`** (independently confirmed in Pass 6, surviving `k = 5, 7`-mer conditioning). Gate `(v)` (O.J.R. Stipulation-S1 plot review), `VAL_DEV` internal replication, and `VAULT_FINAL` single-shot confirmation remain outstanding, and the cell-type mismatch (tumour `SBS17b` mutations overlaid onto HeLa S3 chemical dyads) remains an explicit biological caveat.
  2. **Claim (B) (`G1.B` — `S_cross` Stage-2 Rust Engine):** **KILLED on primary gate `G1.B(iii)`** (confirmed in Pass 6; see [`KILL_REPORT.md`](../../KILL_REPORT.md), scoped per Steer 20h). **Do NOT build the Stage-2 Sovereign Rust engine.**
- **Files Changed / Added (`5be5f46..HEAD`):**
  - New committed diagnostics: `pilot/cp1_g10_ta_exclusion_diag.py` (`226 LOC`) → `results/cp1_g10_ta_exclusion_diag.json`; `pilot/cp1_g1a_steer19_and_kmer_diag.py` (`417 LOC`) → `results/cp1_g1a_steer19_and_kmer_diag.json`
  - New `shift = -1 bp` corrected staged tables (local `data/staged/`, gitignored; original `CP0`-locked tables left UNTOUCHED): `human_gse296340_{interphase,metaphase,shared}_dev_dyads_shiftm1.tsv.gz`
  - Updated scripts (4 vault guards per Steer 20i + broken-line spectra per Steer 20g): `pilot/cp1_g10_positive_control.py`, `pilot/cp1_g1a_claimA_somatic.py`, `pilot/cp1_g1b_claimB_scross.py`
  - Updated Stipulation-S1 plots: `results/fig_cp1_g10_positive_control.png`, `results/fig_cp1_g1a_claimA_overlay.png` (now on symmetry-corrected `-1 bp` coordinates + broken-line spectra), `results/fig_cp1_g1b_claimB_spectra.png`
  - Kill report & governance: `KILL_REPORT.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `docs/audit/HANDOFF_CP1.md`
- **Files Untouched (including Steer 18d guarantee):** `results/cp1_g10_positive_control.json`, `results/cp1_g1a_claimA.json`, `results/cp1_g1b_claimB.json`, `results/cp1_precheck_multichannel_null.json`, `pilot/dsp_core.py`, all `pilot/cp0_*.py`, all `splits/*`, `docs/audit/AUDIT_LOG.md`, `docs/audit/pass*_check.py`. **`VAL_DEV` & `VAULT_FINAL` strictly untouched; zero Rust code; zero secrets.**

---

## 2. Steer-by-Steer Closure & Machine-Verified Ledger

### Steer 18 `[BLOCKING]` — Honest `G1.0` `TA-AT` Failure Record & Committed Central-Exclusion Diagnostic
- **(18a) Explicit record (also in `ROADMAP.md` §4 with `G1.0` unticked and `AUDIT_STATE.md`):** **`G1.0` was NOT MET as registered on `TA-AT`.** Untouched `results/cp1_g10_positive_control.json` records `pass_G10_channel: false` for `TA-AT` (`R_nb = 1.160` mouse `GSE82127`, `0.330` yeast `GSE36063`) and `G10_mandatory_passed: false` (while `WW-SS` passes: `P* = 10.29 bp`, `R_nb = 9.365`, `p = 0.001`, `φ = -179.92°`). Furthermore, `G1.A` and `G1.B` were executed in commit `8d9d39f` without first halting on this registered `G1.0` failure.
- **(18b & 18c) Committed central-exclusion diagnostic (`pilot/cp1_g10_ta_exclusion_diag.py` → `results/cp1_g10_ta_exclusion_diag.json`):**
  - On Mouse `GSE82127` chemical (`N = 837,983` matched pairs), the largest `TA-AT` dyad-minus-control features are symmetric dyad-proximal spikes at `t = ±3.5 bp` (`+0.099` / `+0.100`) and dips at `t = ±9.5 bp` (`-0.054` / `-0.052`) against a flank level of `-0.010`.
  - Replacing `|t| <= cut` with the flank mean yields:
    - **`TA-AT`:** `cut = 0 bp` → `T_diff = 0.001684`, `R_nb = 1.160`; `±3.5 bp` → `0.000569`, `R_nb = 3.083`; `±6.5 bp` → `0.000280`, `R_nb = 3.500`; **`±12.5 bp` → `0.000146` (`11.5×` drop), `R_nb = 0.851` (`Delta_nb = -2.6e-5`)**; `±22.5 bp` → `0.000109`, `R_nb = 1.820`. Thus the `TA-AT` signal in `GSE82127` lives mainly within `±10 bp` of the dyad, and we drop the broad `"canonical TA-AT phase"` claim.
    - **`WW-SS`:** `cut = 0 bp` → `0.05515`, `R_nb = 9.365`; `±3.5 bp` → `0.04381`, `R_nb = 3.948`; `±6.5 bp` → `0.04367`, `R_nb = 4.750`; `±12.5 bp` → `0.04192`, `R_nb = 3.74`; `±22.5 bp` → `0.03650`, `R_nb = 3.30`. The positive control is robust across the full nucleosome core on `WW-SS` (the channel Claim A uses).
- **(18d) Decision for O.J.R.:** Accepting the `G1.0` `TA-AT` deviation (as Claude Fable recommends in Pass 6) is O.J.R.'s decision.

### Steer 19 `[BLOCKING]` — `GSE296340` 1-bp Coordinate-Offset Diagnosis, Corrected Staged Tables & Side-by-Side `G1.A` Rerun
- **Root-cause diagnosis (`results/cp0_geo_details.json` + `results/cp1_g10_ta_exclusion_diag.json`):** GEO processing metadata confirms `GSE296340` dyads were called with the 1-based R package `NuCMap` (`https://github.com/jipingw/NuCMap`) and deposited as 1-bp bigWig intervals `[p, p+1)`, creating a `+1 bp` off-by-one shift in 0-based `GRCh38` coordinates (`35°` at `10.3 bp`). Across all 11 human `DEV` chromosomes:
  - **`shift = 0 bp` (deposited):** interphase `φ_dyad,WW = +144.92°` (`35.08°` off `180°`), palindrome correlation `WW-SS = -0.0129`, `TA-AT = -0.1300`.
  - **`shift = -1 bp` (corrected):** interphase **`φ_dyad,WW = +179.96°` (`0.04°` off `180°`), palindrome `WW-SS = 0.99988`, `TA-AT = 0.99973`**; metaphase **`-179.96°` (`0.99991` / `0.99950`)**; shared **`-179.89°` (`0.99952` / `0.99813`)** — matching Mouse `GSE82127` (`-179.92°`), Yeast `GSE36063` (`-179.09°`), and Human `GSE36979` (`+179.72°`, `0.99935`). This `0°/180°` (`<= 5°`) dyad-symmetry check is now committed in `pilot/cp1_g10_ta_exclusion_diag.py` for every Stage-1 dyad set.
- **New corrected staged tables (`data/staged/`, re-enforcing whole-147bp validity; original `CP0` tables untouched pending O.J.R. approval):**
  - `human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz`: `1,227,165` dyads (`3,651` dropped at left mask edge), SHA256 `55d934ab64b0018737c00056deaa7db46eb1d730d4a4f5b05a82eb6e1b8f43f0`
  - `human_gse296340_metaphase_dev_dyads_shiftm1.tsv.gz`: `1,178,360` dyads, SHA256 `ff79c9f6fa2e48562a58580ece324e65211ca87e60eb4592434389b4b747c689`
  - `human_gse296340_shared_dev_dyads_shiftm1.tsv.gz`: `207,842` dyads, SHA256 `77fc2e50ae4784e15da4f7bb22d5c4bbc11ab2a8112028e5bd5885913cdfbd9b`
- **Side-by-side `G1.A` `SBS17b` interphase gating results (`pilot/cp1_g1a_steer19_and_kmer_diag.py` → `results/cp1_g1a_steer19_and_kmer_diag.json`):**

| Coordinate Convention | `n_mut` | `P*` (bp) | `R_nb` | `p_shift` | `φ_dyad,WW` | `φ_pred` (off-dyad) | `φ_rate` | `err` (`<= 30°`) | `A_rot` (`95%` donor-boot CI) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Original (`shift = 0 bp`, `cp1_g1a_claimA.json`)** | `75,096` | `10.3415` | `25.394` | `0.001` | `+144.92°` | `+144.58°` | `+143.66°` | `-0.93°` | `+2.1353` (`[2.0055, 2.2438]`) |
| **Corrected (`shift = -1 bp`, `steer19_and_kmer_diag.json`)** | `74,857` | `10.3415` | `25.559` | `0.001` | **`+179.96°`** | **`+179.56°`** | **`+178.50°`** | **`-1.06°`** | **`+2.1362`** (`[2.0060, 2.2405]`) |

*(Sensitivity `-1 bp`: Metaphase `err = -0.39°`, `R_nb = 29.10`, `A_rot = +2.064`; Shared `±2 bp` `err = -4.17°`, `R_nb = 20.94`, `A_rot = +2.834`; `GSE36979` MNase `φ_rate = +177.26°`, `err = -2.06°`, `A_rot = +1.950`; Descriptive `SBS28` `-1 bp` `err = +3.63°`, `R_nb = 18.34`.)*

### Steer 20 `[WORDING]` — All 9 Items `(a)–(i)` Closed
- **(a) 64-trinuc statement + committed `k = 1, 3, 5, 7`-mer conditioning (`results/cp1_g1a_steer19_and_kmer_diag.json`):** `cp1_g1a_claimA_somatic.py` conditions on 64 reference-strand trinucleotides (not 96 pyrimidine-collapsed). On corrected `-1 bp` `GSE296340` interphase: `k=1` (`amp=0.312`, `R_nb=14.83`, `φ=178.29°`), `k=3` (`0.344`, `25.56`, `178.50°`), `k=5` (`0.348`, `33.91`, `178.54°`), **`k=7` (`0.358`, `47.82`, `178.53°`; `>= 20,000`-occ subset: `0.350`, `28.31`, `178.51°`)**; sequence-only `E_k7/E_k3` has `amp = 0.0148`, `R_nb = 0.84` (nearly zero). Same stability on `GSE36979` MNase (`k=3` `amp=0.311` vs `k=7` `amp=0.314`, `R_nb=67.69`).
- **(b) Block-shift null description & 5-shift `E_shift_exact` verification:** The block-shift permutation uses flat expectation `O/(total/147)` and destroys sequence phasing, so `p_shift` tests pooled positional periodicity (whereas `k = 1..7`-mer conditioning isolates nucleosome phasing from short-range context). Across 5 full-dataset shifts (`steer19_and_kmer_diag.json`), `E_shift_exact(d)` has mean max relative deviation `0.0094` (`< 1%`) and `S1_max_ON <= 1.8e-5` (5 orders of magnitude below observed `4.591`).
- **(c) Measured masked share of shifted windows:** Called `-1 bp` dyads have `0.0%` masked bases (`obs/exp = 0.9986` against `DEV`-valid-bp trinucleotide rates). Across 5 full shifts (`±[250, 500] bp`), **`31.18%` of shifted bases fall inside masked sequence** (only `52.94%` of shifted windows remain whole-147bp valid), giving an expected unmasked-base ratio of `1.4531×` × trinucleotide ratio `1.0468×` = `1.521×`, accounting for nearly all of the observed `1.558×` count ratio.
- **(d) `"Off-dyad"` & `φ_mut-flank ≈ 0°` stated plainly:** `"Off-dyad"` means `> 73 bp` from the `1.23M` called top-50% `200-bp`-thinned dyads (such mutations may still occupy uncalled nucleosomes; A1 is referred to as mutation-anchored flanking periodicity rather than strictly `"sequence-only"`). Because `φ_mut-flank,WW = +0.40° ≈ 0°`, the registered prediction reduces plainly to `"SBS17b mutation rate peaks where WW peaks in dyad coordinates"`.
- **(e) `DEV`-only scope & cell-type caveat:** Stated explicitly in §1 and `ROADMAP.md` (`DEV`-only numeric pass on `(i)–(iv)`, with `(v)`, `VAL_DEV`, `VAULT_FINAL`, and tumour-vs-HeLa mismatch outstanding).
- **(f) `R_nb = 69` vs `25` caveat:** Higher `R_nb` on `GSE36979` MNase (`69.4`) than `GSE296340` chemical (`25.6`) reflects a lower sideband floor, NOT a stronger effect (fitted `f0` amplitudes are `0.311` MNase vs `0.344` chemical).
- **(g) Broken-line spectral plots:** All three spectral figures (`fig_cp1_g10_positive_control.png`, `fig_cp1_g1a_claimA_overlay.png`, `fig_cp1_g1b_claimB_spectra.png`) now break lines cleanly across un-evaluated gaps (`9.0–10.0` and `10.6–11.5 bp`).
- **(h) `KILL_REPORT.md` written at exact width:** See [`KILL_REPORT.md`](../../KILL_REPORT.md) (explicitly noting `< 0.013` max AUROC gain over `M0`, `S_cross` passing (i)/(ii) and tying on chemical, and killing the per-window MNase superiority claim).
- **(i) Vault guards added:** `is_vault_final` added as the first statement in all 4 `DEV` chromosome loops (`cp1_g10_positive_control.py` line 113; `cp1_g1a_claimA_somatic.py` lines 112, 179, 405).

---

## 3. O.J.R. Stipulation-S1 Plot Inspection & Decisions Required
O.J.R., please inspect the updated Stipulation-S1 plots and confirm three decisions (after Fable's Pass 7 verification):
1. **[`results/fig_cp1_g1a_claimA_overlay.png`](../../results/fig_cp1_g1a_claimA_overlay.png)** *(carries `G1.A(v)` gate decision)*: now plotted on symmetry-corrected `-1 bp` `GSE296340` coordinates — Panel C shows the blue chemical and orange `GSE36979` MNase curves aligned peak-for-peak with zero 1-bp shift (`φ = 178.5°` vs `177.3°`).
2. **[`results/fig_cp1_g10_positive_control.png`](../../results/fig_cp1_g10_positive_control.png)** *(broken-line spectra; `TA-AT` NOT MET noted in title)* + **[`results/fig_cp1_g1b_claimB_spectra.png`](../../results/fig_cp1_g1b_claimB_spectra.png)** *(broken-line spectra)* + **[`results/fig_cp1_g1b_claimB_cv.png`](../../results/fig_cp1_g1b_claimB_cv.png)**.
- **Three O.J.R. decisions once Pass 7 clears:** (i) accept the `G1.0` `TA-AT` deviation (as Fable recommends), (ii) approve adopting the `-1 bp` symmetry-corrected `GSE296340` coordinate convention for `VAL_DEV`/`VAULT_FINAL`, and (iii) confirm `G1.A(v)` visual pass + `KILL_REPORT.md` acceptance and whether to proceed to Claim (A) `VAL_DEV` replication + `VAULT_FINAL` confirmation in Python.

## 4. Copy-Paste Prompt for Claude Fable (Pass 7 — Verification of Pass 6 Steers `18–20`)
```text
Verify weft-phase Pass 6 CP1 fixes (Pass 7) at commit b306b21 (plus HEAD for ROADMAP.md, AUDIT_STATE.md & docs/audit/HANDOFF_CP1.md; diff from Pass 6 log commit 5be5f46).
Start with docs/audit/HANDOFF_CP1.md and KILL_REPORT.md, then inspect pilot/cp1_g10_ta_exclusion_diag.py, results/cp1_g10_ta_exclusion_diag.json, pilot/cp1_g1a_steer19_and_kmer_diag.py, results/cp1_g1a_steer19_and_kmer_diag.json, the new shift=-1 bp staged tables in data/staged/ (human_gse296340_*_shiftm1.tsv.gz), the diffs to pilot/cp1_g10_positive_control.py, pilot/cp1_g1a_claimA_somatic.py, pilot/cp1_g1b_claimB_scross.py, and the updated Stipulation-S1 plots results/fig_cp1_*.png.
Verify closure of Steers 18, 19, and 20 (including untouched cp1_g10_positive_control.json, honest G1.0 NOT MET record, GSE296340 -1 bp symmetry proof & side-by-side G1.A rerun, k=1..7 & 5-shift mask-share diagnostics, broken-line spectra, 4 vault guards, and KILL_REPORT.md scope).
Append Pass 7 to docs/audit/AUDIT_LOG.md with explicit scope declaration, steer closure table, O.J.R. Stipulation-S1 plot review pointers, and whether CP1 can now be signed off.
```
