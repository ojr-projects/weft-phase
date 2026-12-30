# `pos_lab` A1–A3 Technical Specification & Real Multi-Clade Physical Dyad Calibration

> **Status:** Pass-44 remediation recalibration complete (`DEV` chromosomes for *S. cerevisiae* and Human; `exposed calibration data` for *S. pombe* `chrI+II` — no registered split; `ZERO` downloads; `ZERO` `VAL_DEV`/`VAULT_FINAL` reads; verified against `splits/CORDUROY_DEV_LOCK.json` [`mode = DEV_ONLY`, `val_dev_sealed = true`, `vault_final_sealed = true`]).
> **Regenerating script:** `investigations/tree_of_life/pos_lab/calibrate_physical_dyads.py` (`OMP_NUM_THREADS=4 python3 -O`, runtime `125.03 s`, `635 LOC`, `0` AST `assert`s, rerun-deterministic with `0` non-timing JSON diffs).
> **Unified public path (`Steer 224`):** Private profile builder deleted; ALL clade and comparator profiles are constructed strictly through public `profiles_from_stft_km(..., include_p_coh=False, mode="km8", compute_composition=True)` so point estimates and block CIs share identical channels (`q_incoh`, `delta_gc`, `delta_poly_at` in `Q2/Q3`; plus LOO `p_coh` via `z_coh_blocks` in `Q1`).
> **Primary artifacts:** `results/pos_lab/multiclade_dyad_calibration.json` (`45b06a90...`, `5,986` lines, `177,061 B`) and O.J.R. Stipulation-S1 figure `results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png` (`3aa1d05e...`, `903,972 B`).
> **O.J.R. & Claude Opus 5.6 Stipulation-S1 Inspection Request:** Please visually inspect `results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png` (Panels A–D) verifying all four Pass-44 Steer-235 fixes: (A) clade header strips cleanly above scaled traces with zero overlap at `x = 0`, (B) all four `ΔGC` traces including Human `GSE296340` H4S47C (AT-rich) beside Human `GSE36979` MNase (GC-rich), (C) open marker + dashed CI for `Q2 UNRESOLVED` Human `+95 bp` with zero clipped whiskers, and (D2b) 12-seed 3-clade `mr = 20` bars with labels and legend cleanly clear of the `|z| = 3` line and frame.

---

## 1. `pos_lab` A1–A3 Module & Public API Specification

All six foundational modules are unified under `investigations/tree_of_life/pos_lab/__init__.py` (`284 LOC`, `120` `__all__` exports, `0` AST `assert`s across the entire package and test suite; strictly `python3 -O` safe; all `8` `pos_lab/*.py` modules `<= 674 LOC`):

| Pillar | Module (`LOC`) | Core Public API | Key Statistical / DSP Guarantees (Post Pass-44 Steers `221–236`) |
|---|---|---|---|
| **A1 DSP & Masking** | `pos_lab.masking_gls` (`674`) | `PrefixSumMultiHoleGLS`, `stft_profile_multi_hole`, `encode_dinuc_signal`, `compute_composition_profiles`, `dense_wls_reference` | Exact $O(15H)$ prefix-sum multi-hole / asymmetric masked quadratic-detrended GLS on `[1, u, u^2, cos, sin]`; overlap-safe interval merging; exact L2 gain normalization `V_gain`; per-event validity mask `valid_per_event` + valid-window-only averaging + `np.nan` for empty/gapped offsets (zero silent `0.0` fills; `Steer 225`); per-event `gc_per_event` / `poly_at_per_event`. |
| **A1 Incoherent Power** | `pos_lab.incoh_power` (`639`) | `stft_km_incoh_profile`, `solve_km_sideband_weights`, `solve_km_weights_for_stft`, `compute_km_incoh_contrast`, `compute_paired_km_log_ratio`, `compute_coding_sentinel`, `legacy_delta_p_incoh` | Transfer-kernel-matched 6/8-sideband (KM-Whittle) incoherent rotational power cancelling `{white, MA(1), 1/f, 1/f^2}` colored-PSD & wide-mask curvature; Conflict C6 positivity floor guard; explicit `np.nan` + `p0_invalid_triggered = True` whenever `p0_norm` is `NaN`/`±inf`/`<= 0` (`Steer 225`); 2/3/6/9 bp coding sentinels; `ORACLE_BROKEN_LEGACY` comparator. |
| **A1 Profiles & `Q1`** | `pos_lab.profiles` (`437`) | `PositioningProfiles`, `profiles_from_stft_km`, `evaluate_q1_adaptive`, `compute_adaptive_bands`, `kornberg_stryer_comb`, `tss_dual_barrier_bases`, `loo_p_coh_from_blocks`, `cross_gyre_coherence`, `oracle_broken_mouse_legacy` | Single unified public builder `profiles_from_stft_km` building matching block arrays for every fitted channel (`z_coh_blocks`, `q_incoh_blocks`, `delta_gc_blocks`, `delta_poly_at_blocks`, and `p_coh_blocks` when `include_p_coh=True`) both with and without twins (`Steer 224`); full finite-only (`NaN`-preserving) aggregation (`Steer 225`); missing blocks (`< 2`) return `UNRESOLVED_NO_BLOCKS` + `p = NaN` (`Steer 222`). |
| **A1 Array & TSS** | `pos_lab.array_fit` (`626`) | `evaluate_q2_q3_array`, `fit_tss_dual_barrier`, `evaluate_q4_shl_deconvolution` (plus re-exports of `profiles`) | `±500 bp` Kornberg–Stryer sequence-array fitting (`Q2` dyad offset `d`, `Q3` sequence-array period `∈ [135, 235] bp` with boundary-touching `UNRESOLVED_BOUNDARY` gate within `1.0 bp` [`Steer 223`], unconstrained sign `β_GC`); dual-barrier `fit_tss_dual_barrier` with separate `status_plus1`/`status_minus1`/`status_nfr_width`/`status_nrl` + amplitude-dependent signed block-projection permutation tests (`Steer 221`); `UNRESOLVED_NO_BLOCKS` + `p = NaN` without blocks (`Steer 222`); **`Q4` withdrawn on real DNA by default (`WITHDRAWN_REQUIRES_DYAD_BASELINE`, `Steer 227`)**. |
| **A2 Self-Calibration** | `pos_lab.self_calibrate` (`648`) | `calibrate_template_from_fasta`, `calibrate_template_from_windows`, `evaluate_templates_on_windows`, `apply_rc_gauge_fix`, `rc_conjugacy_error`, `SEALED_CHROMS_BY_ASSEMBLY` | Strictly event-blind split-flank complex CCA (`gap_bp >= 12`), exact RC conjugacy gauge fixing (`rc_max_err == 0.0`), BBP Empirical-Bayes shrinkage toward canonical `WW-SS` with honest `NO_IMPROVEMENT_OVER_WW_SS` label (`Steer 234`), and mandatory explicit `dev_chroms` + `assembly`/`forbidden_chroms` refusal guard at entry AND first in the FASTA/BED parser loops (`Steer 226`). |
| **A3 Inference Bounds** | `pos_lab.inference_bounds` (`671`) | `tost_equivalence_1df`, `disk_tost_equivalence`, `tost_equivalence`, `fieller_phase_ci`, `angle_in_circular_ci`, `StratifiedTwinMatcher`, `fit_overdispersed_null_and_scan_91freq` | 1-df Schuirmann & 2-df Berger IUT Disk TOST + `MDE_80%`; Cholesky-whitened Hotelling (default, 2-df exact `1 - α` ellipse) / F-bar Fieller circular phase CIs gating `phase_identifiable` on exact 2-df `T² > crit_ident_sq` (`~5%` null identifiability, `Steer 236`); `StratifiedTwinMatcher` with mutually exclusive `node_block_ids`/`event_block_ids` (`0.0` permutation diff, `Steer 229`); 91-freq GLM score scan with primary `p_f0_clustered` and explicitly qualified `p_f0_lrt_unclustered_diagnostic` (`Steer 236`). |

---

## 2. Real Multi-Clade Physical Dyad Calibration (Unified Public Builder)

### 2.1 Cached Physical Dyad Sources, Data-Split Labels & Split Guards (`Steers 226, 236`)
Every FASTA and dyad parser executes its forbidden-chromosome exclusion guard as the **very first statement** of the parsing loop:

1. ***S. pombe* (`GSE46975`, `GSM1142337` H4S47C paired-end dyad cleavage, `ASM294v2`, `chrI` + `chrII` — `exposed calibration data`, NOT `DEV`):** No held-out split is registered for *S. pombe*, so `chrI+II` is labeled strictly as **`exposed calibration data`** (`chrIII` / `NC_003421.2` excluded via explicit `forbidden_chroms`). Paired-end fragments (`125–185 bp`) call exact dyads at `roll(cov_hi, +2) + roll(cov_lo, -3)` (`N = 10,000`, `42` `250 kb` macro-blocks).
2. ***S. cerevisiae* (`sacCer3` `DEV` 8 chromosomes ONLY: `chrI, III, V, VII, IX, XI, XIII, XV`):**
   - Primary H4S47C map: `GSE36063` lifted to `sacCer3` (`N = 8,125`, `40` `150 kb` macro-blocks).
   - Cross-assay H3Q85C comparator: `GSE97290` pooled `GSM2561057–1059` (`N = 25,000`, `DEV` 8 chromosomes only).
3. ***Human* (`hg38` `DEV` 11 autosomes ONLY: `chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`; `VAL_DEV` & `VAULT_FINAL` sealed):**
   - Primary chemical map: `GSE296340` H4S47C interphase (`N = 15,000`, `48` `5 Mb` macro-blocks).
   - MNase comparator: `GSE36979` 147-bp MNase midpoints (`N = 15,000`, native `hg18` `chr22 = 49,691,432 bp` lifted to `hg38` `DEV` in `data/staged/human_gse36979_mnase_dev_dyads.tsv.gz`).

### 2.2 True Dyads (`shift = 0 bp`), Sequence-Array Period (`Q3`), & Real-Genome Nulls (`Steers 224, 227, 231, 232, 236`)

`Q3` measures **sequence-array period** (fitted across `q_incoh`, `delta_gc`, `delta_poly_at` over `±420 bp`, `nrl_bounds = [135, 235] bp`), **not** directly measured dyad-to-dyad spacing. `Q4` returns **`WITHDRAWN_REQUIRES_DYAD_BASELINE`** on all clades (`Steer 227`).

| Clade / Assay (Split Label) | `N` (`B`) | `Q1` Status (`p_omni`) & Individual Channels (`cmf`, `p_FWER`) | `Q2` `d_hat` (`95%` CI, bp) | `Q3` **Seq.-Array Period** (`95%` CI, bp) | `R²` (`1-pk`) / `γ` / `σ_step` | `β_GC` (`GC` sign) | `\|Z₀\|` / Hotelling Fieller CI | Real-Genome Null (`Q1`, `Q2/Q3`, Disk TOST `δ = 0.015`, Fieller) |
|---|---:|---|---|---|---|---|---|---|
| ***S. pombe* H4S47C** (`exposed cal.`, `chrI+II`) | `10,000` (`42`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`): `p_coh +0.000921 (0.0020)`, `q_incoh +0.1565 (0.0040)`, `ΔGC -0.02508 (0.0040)`, `ΔpAT +0.00171 (0.5589 n.s.)` | **`-1.23`** (`[-4.08, +2.62]`, `RESOLVED`) | **`152.80`** (`[150.42, 154.53]`, `RESOLVED`) | `0.506` (`0.142`) / `0.880` / `19.72 bp` | `-0.0612` (`AT_RICH_CORE`) | `0.0355` / `17.9°` (`True`) | `NULL_FLAT` (`0.980`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00526` (`p = 4.91e-09`); Fieller `False` |
| ***S. cerevisiae* H4S47C** (`sacCer3 DEV`) | `8,125` (`40`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`): `p_coh +0.006907 (0.0020)`, `q_incoh +0.0972 (0.0060)`, `ΔGC -0.00095 (0.8623 n.s.)`, `ΔpAT -0.01124 (0.0060)` | **`-2.84`** (`[-11.05, +3.91]`, `RESOLVED`) | **`177.38`** (`[169.99, 184.01]`, `RESOLVED`) | `0.528` (`0.303`) / `0.625` / `0.00 bp` | `+0.0074` (`FLAT`) | `0.0770` / `12.0°` (`True`) | `NULL_FLAT` (`0.641`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00816` (`p = 7.10e-05`); Fieller `False` |
| ***Human* `GSE296340` H4S47C** (`hg38 DEV`) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`, **coherent-driven**): `p_coh +0.001742 (0.0020)`, **`q_incoh +0.0246 (0.0739 n.s.)`**, `ΔGC -0.01938 (0.0040)`, `ΔpAT +0.00783 (0.0040)` | **`-4.58`** (`[-9.00, +0.02]`, `RESOLVED`) | **`192.29`** (`[188.08, 201.20]`, `RESOLVED`) | `0.489` (`0.092`) / `0.903` / **`35.00 bp` (at UB)** | `-0.0283` (`AT_RICH_CORE`) | `0.0392` / `8.9°` (`True`) | `NULL_FLAT` (`0.238`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00345` (`p = 8.19e-13`); Fieller `False` |
| *Comparator:* ***S. cerevisiae* H3Q85C** (`sacCer3 DEV`) | `25,000` (`40`) | `ROTATIONAL_CORE_ENRICHED`: `p_coh +0.003238 (0.0025)`, `q_incoh +0.0325 (0.0125)`, `ΔGC +0.00715 (0.0075)`, `ΔpAT -0.01118 (0.0050)` | **`+0.35`** (`[-17.75, +5.32]`, `RESOLVED`) | **`184.23`** (`[176.17, 194.32]`, `RESOLVED`) | `0.407` / `0.604` / `0.00 bp` | **`+0.0090` (`GC_RICH_CORE`)** | — | — |
| *Comparator:* ***Human* `GSE36979` MNase** (`hg38 DEV`, `±73 bp` holes) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`GC_RICH_CORE`): `p_coh +0.000359 (0.0025)`, **`q_incoh +0.0040 (0.9776 n.s.)`**, `ΔGC +0.03395 (0.0025)`, `ΔpAT -0.01707 (0.0025)` | — | — | Multi-hole cuts `±75 bp` `P_coh` **`27.2×`** (`6.11e-03 → 2.24e-04`) | **`ΔGC(0) = +3.63%`**, `ΔpAT(0) = -2.39%` | — | — |

- **Scope of non-overlapping `Q3` intervals (`Steer 231`):** Non-overlapping 95% CIs hold across the **three H4S47C maps only** (`[150.42, 154.53]` vs `[169.99, 184.01]` vs `[188.08, 201.20] bp`). The *S. cerevisiae* `GSE97290` H3Q85C sequence-array period (`184.23 [176.17, 194.32] bp`) overlaps Human H4S47C and exceeds the `164–166 bp` directly measured H3Q85C dyad-to-dyad spacing (`~149 bp` in *S. pombe* H4S47C vs `152.80 [150.42, 154.53] bp`). We record this gap between sequence-array period and physical dyad spacing honestly without asserting an untested mechanism. Human `σ_step = 35.00 bp` sits at the upper search bound `[0, 35] bp`.
- **Assay & clade `ΔGC` polarity (`Steer 235`):** In Human `DEV`, `GSE296340` H4S47C is AT-rich (`β_GC = -0.0283`) while `GSE36979` MNase is GC-rich (`ΔGC(0) = +3.63%`), so Panel B plots all four traces to show that `ΔGC` polarity reflects both assay and clade while `pos_lab`'s sign-free `β_GC` avoids anti-alignment in every case.

### 2.3 Coordinate-Shift Input-Tracking / Self-Consistency Check & Full `Q1` Channel Breakdown (`Steer 232`)

Shifting the extraction coordinates on the exact same physical dyad windows tests whether the estimator tracks its shifted input (a **same-window self-consistency / input-tracking check**, **not** independent evidence of accuracy). Every individual `Q1` channel is tabulated below, explicitly flagging conflicting or non-significant channels:

| Clade | Shift (bp) | `Q2` Status & `d_hat` (`95%` CI, bp) | Offset Error (mod per.) / `exp ∈ CI` | `Q1` Status (`p_omni`) | `p_coh` `cmf` (`p_FWER`) | `q_incoh` `cmf` (`p_FWER`) | `ΔGC` `cmf` | `Δpoly-AT` `cmf` | Rot. Conflict? |
|---|---:|---|---|---|---|---:|---:|---:|---|
| ***S. pombe*** | `+0` | `RESOLVED` `-1.23` (`[-4.08, +2.62]`) | `-1.23` / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | `+0.000921` (`0.0020`) | `+0.1565` (`0.0040`) | `-0.02508` | `+0.00171` | No |
| ***S. pombe*** | `+25` | `RESOLVED` `-26.71` (`[-29.01, -21.49]`) | `-1.71` / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.000530` (`0.0025`) | `+0.0436` (`0.0349`) | `-0.02339` | `+0.00481` | No |
| ***S. pombe*** | `+50` | `RESOLVED` `-51.72` (`[-55.71, -47.35]`) | `-1.72` / `True` | `LINKER_NFR_ENRICHED` (`0.0025`) | `-0.000015` (`0.4838` n.s.) | `-0.0489` (`0.0349`) | `+0.01101` | `+0.00088` | **Yes (`p_coh` n.s.)** |
| ***S. pombe*** | `+75` | `RESOLVED` `+76.58` (`[+72.88, +80.04]`, `≡ -76.2`) | `-1.21` / `True` | `LINKER_NFR_ENRICHED` (`0.0025`) | `-0.000287` (`0.0025`) | `-0.0579` (`0.0075`) | `+0.04708` | `-0.00854` | No |
| ***S. cerevisiae*** | `+0` | `RESOLVED` `-2.84` (`[-11.05, +3.91]`) | `-2.84` / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | `+0.006907` (`0.0020`) | `+0.0972` (`0.0060`) | `-0.00095` | `-0.01124` | No |
| ***S. cerevisiae*** | `+25` | `RESOLVED` `-27.46` (`[-33.26, -23.12]`) | `-2.46` / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.004316` (`0.0025`) | `+0.0479` (`0.0249`) | `-0.00069` | `-0.01386` | No |
| ***S. cerevisiae*** | `+50` | `RESOLVED` `-52.67` (`[-57.41, -48.29]`) | `-2.67` / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.000993` (`0.0025`) | **`-0.0068` (`0.9950` neg/n.s.)** | `-0.00412` | `-0.00077` | **Yes (`q_incoh < 0`)** |
| ***S. cerevisiae*** | `+75` | `RESOLVED` `-77.19` (`[-82.82, -72.96]`) | `-2.19` / `True` | `LINKER_NFR_ENRICHED` (`0.0025`) | `-0.000086` (`0.0299`) | `-0.0448` (`0.0075`) | `+0.00893` | `+0.01197` | No |
| ***S. cerevisiae*** | `+80` | `RESOLVED` `-82.19` (`[-97.83, -77.05]`) | `-2.19` / `True` | `LINKER_NFR_ENRICHED` (`0.0025`) | `-0.000416` (`0.0025`) | `-0.0481` (`0.0125`) | `+0.00902` | `+0.01473` | No |
| ***Human*** | `+0` | `RESOLVED` `-4.58` (`[-9.00, +0.02]`) | **`-4.58`** / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | `+0.001742` (`0.0020`) | **`+0.0246` (`0.0739` n.s.)** | `-0.01938` | `+0.00783` | **Yes (`q_incoh` n.s.)** |
| ***Human*** | `+25` | `RESOLVED` `-30.15` (`[-34.12, -26.25]`) | **`-5.15`** / **`False`** | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.001419` (`0.0025`) | **`+0.0065` (`0.8379` n.s.)** | `-0.01694` | `+0.00615` | **Yes (`q_incoh` n.s.)** |
| ***Human*** | `+50` | `RESOLVED` `-54.94` (`[-57.70, -49.24]`) | **`-4.94`** / `True` | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.000470` (`0.0025`) | **`-0.0211` (`0.1022` neg/n.s.)** | `-0.00369` | `-0.00068` | **Yes (`q_incoh < 0`)** |
| ***Human*** | `+75` | `RESOLVED` `-79.63` (`[-82.73, -75.86]`) | **`-4.63`** / **`False`** | `ROTATIONAL_CORE_ENRICHED` (`0.0025`) | `+0.000138` (`0.0025`) | **`-0.0301` (`0.0249` neg)** | `+0.01436` | `-0.00835` | **Yes (`q_incoh < 0`)** |
| ***Human*** | `+95` | **`UNRESOLVED`** `+88.73` (`[+0.75, +97.52]`, `≡ -103.6`) | `-8.56` / `True` | `LINKER_NFR_ENRICHED` (`0.0025`) | `-0.000311` (`0.0025`) | `-0.0265` (`0.0349`) | `+0.02220` | `-0.00706` | No |

- **Honest Human offset & channel conflict (`Steer 232`):** Human `GSE296340` H4S47C exhibits a consistent **`~−5 bp` offset** (`-4.58` to `-5.15 bp`), with 95% CIs at `+25` and `+75 bp` excluding exact `-25` and `-75 bp`. Human `Q1` calls at `0/+25/+50/+75 bp` rest on `p_coh`; `q_incoh` is non-significant at `0` (`p = 0.0739`) and `+25`, and **negative** at `+50` (`-0.0211`) and `+75` (`-0.0301, p = 0.0249`). Similarly, *S. cerevisiae* `q_incoh` is negative (`-0.0068, p = 0.9950`) at `+50 bp`.

### 2.4 `AGENTS.md` Rule 5 Broken-Oracle Checks (Real DNA, `12` Seeds Across All `3` Clades; `Steer 233`)

1. **`oracle_broken_mouse_legacy` (hardcoded `[105, 195] bp` flank + hardcoded `+GC = core`):**
   - Anti-aligns *S. pombe* (`exposed calibration data`) by **`+86.0 bp`** and flips `Q1` to **`LINKER_NFR_ENRICHED`** (`legacy_gc_cmf = -0.00401`); also anti-aligns *S. cerevisiae* (`+93.0 bp`) and Human H4S47C (`-93.0 bp`, `LINKER_NFR_ENRICHED`). `pos_lab` resolves `-1.23 / -2.84 / -4.58 bp`.
2. **`ORACLE_BROKEN_LEGACY` (`legacy_delta_p_incoh`, equal-weight `1/7.5, 1/15.0`) vs `pos_lab KM-8` under `mr = 20` hole (`[-19.5, 20.5]`, `stft_half_w = 40 bp`, `N = 12,000` real genomic null windows/seed × `12` seeds):**

| Clade (Split Label) | Legacy `\|z\| > 3` (`k/12`) | Legacy Mean `\|z\|` (Mean `z`, Max `\|z\|`) | `KM-8` `\|z\| > 3` (`k/12`) | `KM-8` `\|z\| > 2` (`k/12`) | `KM-8` Mean `\|z\|` (Mean `z`, Max `\|z\|`) | Mean `\|z\|` Reduction | JSON Flags (`maj_gt3` / `km8_much_red` / `label`) |
|---|---:|---|---:|---:|---|---:|---|
| ***Human*** (`hg38 DEV`) | **`11/12`** | **`5.26`** (`+5.26`, `6.00`) | **`0/12`** | `1/12` | **`1.07`** (`+1.07`, `2.15`) | **`4.9×`** | `true` / `true` / `MUCH_REDUCED_NOT_ZERO` |
| ***S. cerevisiae*** (`sacCer3 DEV`) | **`12/12`** | **`4.52`** (`+4.52`, `6.21`) | **`0/12`** | `4/12` | **`1.41`** (`+1.25`, `2.75`) | **`3.2×`** | `true` / `true` / `MUCH_REDUCED_NOT_ZERO` |
| ***S. pombe*** (`exposed cal.`) | **`2/12`** (`9/12 > 2`) | **`2.49`** (`+2.49`, `4.19`) | **`0/12`** | `2/12` | **`0.76`** (`-0.71`, `2.48`) | **`3.3×`** | `false` (`any=true`) / `true` / `MUCH_REDUCED_NOT_ZERO` |

- **Honest description (`Steer 233`):** `KM-8` bias is **much reduced** (`3.2×–4.9×` smaller mean `|z|`, `0/36` seeds with `|z| > 3` vs `25/36` for Legacy), **not** `"calibrated"` to exact zero — Human (`mean z = +1.07`) and *S. cerevisiae* (`mean z = +1.25`) retain a small positive offset on real genomic windows that may reflect genuine genome-wide `~10 bp` periodicity.

### 2.5 Honest A2 Disjoint-Chromosome Self-Calibration (`calibrate_template_from_fasta`, `gap_bp = 12`; `Steers 226, 234`)

| Clade (Split Label; Guard Args; Train -> Disjoint Eval) | `N_train` / `N_eval` | `ρ₁` / `ρ_edge` (`BBP`) | `α_EB` (`status`) | `rc_max_err` | `r_EB` (`z`) | `r_CCA` (`z`) | `r_WW-SS` (`z`) | `Δ(CCA − WW-SS)` `z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ***S. pombe*** (`exposed cal.`; `forb=chrIII`; `chrI` -> `chrII`) | `37,951` / `30,000` | `0.0149` / `0.0178` (`0.84`) | `0.000` (`NO_IMPROVEMENT_OVER_WW_SS`) | `0.0` | `-0.00466` (`-1.13`) | `-0.00015` (`-0.04`) | `-0.00466` (`-1.13`) | `+0.80` |
| ***S. cerevisiae*** (`DEV`; `assembly="sacCer3"`; `I,V,IX,XIII` -> `III,VII,XI,XV`) | `14,770` / `21,533` | `0.0322` / `0.0285` (`1.13`) | `0.044` (`NO_IMPROVEMENT_OVER_WW_SS`) | `0.0` | `+0.02167` (`+4.44`) | `+0.01712` (`+3.54`) | **`+0.02175` (`+4.46`)** | `-1.29` |
| ***Human*** (`DEV`; `assembly="hg38"`, softmasked; `1..11` -> `13..22`) | `40,000` / `30,000` | `0.0159` / `0.0173` (`0.92`) | `0.000` (`NO_IMPROVEMENT_OVER_WW_SS`) | `0.0` | `+0.00444` (`+1.09`) | `+0.00238` (`+0.58`) | `+0.00444` (`+1.09`) | `-0.36` |

- **Honest takeaway (`Steer 234`):** Held-out *S. cerevisiae* `DEV` exhibits genuine genome-wide `WW-SS` periodicity (**`z = +4.46`**, sideband-net `+0.02289`). The BBP Empirical-Bayes rule detects **`NO_IMPROVEMENT_OVER_WW_SS`** (`BBP <= 1.13`, `α_EB <= 0.044`) and shrinks onto canonical `WW-SS`; raw CCA vs `WW-SS` differences (`z = +0.80, -1.29, -0.36`) are statistically indistinguishable, so no `"prevents overfitting"` claim is made.

---

## 3. Honest Methodological Boundaries & Withdrawn Features

1. **Unified channel alignment (`Steer 224`):** `profiles_from_stft_km(..., include_p_coh=False)` fits phase-blind channels (`q_incoh`, `delta_gc`, `delta_poly_at`) identically in `Q2/Q3` point estimates and block CIs (because `P_coh` decoheres beyond `k = 0`), while `evaluate_q1_adaptive` uses all four channels (`p_coh` via LOO `z_coh_blocks`, `q_incoh`, `delta_gc`, `delta_poly_at`).
2. **`Q4` SHL deconvolution withdrawn on real DNA (`Steer 227`):** `evaluate_q4_shl_deconvolution` returns `WITHDRAWN_REQUIRES_DYAD_BASELINE` by default because real outer-gyre (`SHL ±2.5..±4.5`) `WW-SS` amplitude peaks cause unimodal-dyad nulls to fire on true dyads. Any future real-DNA SHL claim requires implementing and calibrating a matched real-dyad baseline.
3. **Sequence-array period vs physical spacing (`Steer 231`):** `Q3` estimates sequence-array period (`152.8 / 177.4 / 192.3 bp` H4S47C; `184.2 bp` yeast H3Q85C) rather than direct dyad-to-dyad spacing (`~149 bp` *S. pombe*, `164–166 bp` yeast H3Q85C). Human `σ_step = 35.00 bp` sits at the upper bound `[0, 35] bp`.
4. **Statistical inference caveats (`Steer 236`):** `fieller_phase_ci` defaults to `method="hotelling"` with exact 2-df ellipse identifiability (`~5%` null identifiability, fixing the prior `~8%` F-bar mismatch); in `fit_overdispersed_null_and_scan_91freq`, `p_f0_clustered` is the primary block-clustered test while `p_f0_lrt_unclustered_diagnostic` is strictly diagnostic and ignores block clustering and quasi-dispersion.
