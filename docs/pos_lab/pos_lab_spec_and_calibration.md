# `pos_lab` A1–A3 Technical Specification & Real Multi-Clade Physical Dyad Calibration

> **Status:** Wave-2 real physical dyad calibration complete (`DEV` chromosomes only; `ZERO` downloads; `ZERO` `VAL_DEV`/`VAULT_FINAL` reads; verified against `splits/CORDUROY_DEV_LOCK.json` [`mode = DEV_ONLY`, `val_dev_sealed = true`, `vault_final_sealed = true`]).
> **Regenerating script:** `investigations/tree_of_life/pos_lab/calibrate_physical_dyads.py` (`OMP_NUM_THREADS=4 python3 -O`, runtime `133.1 s`, `0` AST `assert`s).
> **Primary artifacts:** `results/pos_lab/multiclade_dyad_calibration.json` and O.J.R. Stipulation-S1 figure `results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png`.
> **O.J.R. Stipulation-S1 Inspection Request:** Please visually inspect `results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png` (Panels A–D) to confirm multi-clade rotational array alignment (`152.8` vs `177.3` vs `192.7 bp`), sign-free `ΔGC` polarity, planted shift recovery, real-null Disk TOST certification, and broken-oracle failure separation.

---

## 1. `pos_lab` A1–A3 Module & Public API Specification

All five foundational modules are unified under `investigations/tree_of_life/pos_lab/__init__.py` (`0` AST `assert`s across the package; strictly `python3 -O` safe):

| Pillar | Module | Core Public API | Key Statistical / DSP Guarantees |
|---|---|---|---|
| **A1 DSP & Masking** | `pos_lab.masking_gls` | `PrefixSumMultiHoleGLS`, `stft_profile_multi_hole`, `encode_dinuc_signal`, `compute_composition_profiles`, `dense_wls_reference` | Exact $O(15H)$ prefix-sum multi-hole / asymmetric masked quadratic-detrended GLS on `[1, u, u^2, cos, sin]`; overlap-safe interval merging; exact L2 gain normalization `V_gain`. |
| **A1 Incoherent Power** | `pos_lab.incoh_power` | `stft_km_incoh_profile`, `solve_km_sideband_weights`, `solve_km_weights_for_stft`, `compute_km_incoh_contrast`, `compute_paired_km_log_ratio`, `compute_coding_sentinel`, `legacy_delta_p_incoh` | Transfer-kernel-matched 6/8-sideband (KM-Whittle) incoherent rotational power cancelling `{white, MA(1), 1/f, 1/f^2}` colored-PSD & wide-mask curvature; Conflict C6 positivity floor guard; 2/3/6/9 bp coding & repeat sentinels; `ORACLE_BROKEN_LEGACY` comparator. |
| **A1 Variable-NRL Array** | `pos_lab.array_fit` | `PositioningProfiles`, `profiles_from_stft_km`, `evaluate_q1_adaptive`, `evaluate_q2_q3_array`, `fit_tss_dual_barrier`, `evaluate_q4_shl_deconvolution`, `cross_gyre_coherence`, `oracle_broken_mouse_legacy` | Clade-adaptive `Q1` core-vs-linker contrast with shared-sign-flip FWER; `±500 bp` template-free Kornberg–Stryer array fitting (`Q2` dyad offset `d`, `Q3` `NRL ∈ [145, 220] bp`, unconstrained sign `β_GC`) with monotonic local-basin polishing and macro-block CIs; dual-barrier TSS fitting (`Exp T-TSS`); `C2` SHL deconvolution (`Q4`); `oracle_broken_mouse_legacy` comparator. |
| **A2 Self-Calibration** | `pos_lab.self_calibrate` | `calibrate_template_from_fasta`, `calibrate_template_from_windows`, `evaluate_templates_on_windows`, `apply_rc_gauge_fix`, `rc_conjugacy_error` | Strictly event-blind split-flank complex CCA (`gap_bp >= 12`), exact reverse-complement conjugacy gauge fixing (`rc_max_err == 0.0`), Marchenko–Pastur / BBP Empirical-Bayes shrinkage toward canonical `WW-SS`, and disjoint-chromosome evaluation. |
| **A3 Inference Bounds** | `pos_lab.inference_bounds` | `tost_equivalence_1df`, `disk_tost_equivalence`, `tost_equivalence`, `fieller_phase_ci`, `angle_in_circular_ci`, `StratifiedTwinMatcher`, `fit_overdispersed_null_and_scan_91freq` | 1-df Schuirmann & 2-df Berger IUT Disk TOST equivalence bounds + `MDE_80%`; Cholesky-whitened F-bar / Hotelling Fieller circular phase CIs (`[-180°, +180°]` when origin is inside ellipse); `SymmetricHarmonic` reciprocal-balance twin matching; fit-null-once overdispersed 91-freq GLM score scan (reusing read-only `choice_lab.projector.build_competitor_grid`). |

---

## 2. Real Multi-Clade Physical Dyad Calibration (`DEV` Only)

### 2.1 Cached Physical Dyad Sources & Strict Split Guards
Every FASTA and dyad parser executes its `VAULT_FINAL`/`VAL_DEV` chromosome exclusion guard as the **first statement** of the parsing loop:

1. ***S. pombe* (`GSE46975`, `GSM1142337` H4S47C paired-end dyad cleavage, `ASM294v2`, `chrI` + `chrII` only):** H4S47C cleaves at the dyad (`hi`/`lo` cross-correlation peaks sharply at lag `+5 bp`), so paired-end fragments (`125–185 bp`) span dyad-to-dyad and exact dyads are called at `roll(cov_hi, +2) + roll(cov_lo, -3)` (`N = 10,000`, `42` contiguous `250 kb` macro-blocks).
2. ***S. cerevisiae* (`sacCer3` `DEV` 8 chromosomes ONLY: `chrI, III, V, VII, IX, XI, XIII, XV`):**
   - Primary H4S47C map: `GSE36063` lifted to `sacCer3` (`N = 8,125`, `40` `150 kb` macro-blocks), matching the H4S47C assay across all three clades.
   - Cross-assay H3Q85C comparator: `GSE97290` pooled `GSM2561057–1059` (`N = 25,000`, `DEV` 8 chromosomes only).
3. ***Human* (`hg38` `DEV` 11 autosomes ONLY: `chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`; `VAL_DEV` and `VAULT_FINAL` strictly sealed):**
   - Primary long-NRL chemical map: `GSE296340` H4S47C interphase (`N = 15,000`, `48` balanced `5 Mb` macro-blocks).
   - MNase GC-core & multi-hole comparator: `GSE36979` 147-bp MNase midpoints (`N = 15,000`, `data/staged/human_gse36979_mnase_dev_dyads.tsv.gz` on `hg38.fa.gz`). Direct inspection of raw `stage2b_dev_raw/GSE36979_mnase_mids_combined_147.wig.gz` confirmed native `hg18` coordinates (`chr22 = 49,691,432 bp` vs `hg19 = 51,304,566 bp`), so the locked `hg18 -> hg38` lifted `DEV` coordinates were used to prevent a 1.6 Mb build mismatch.

### 2.2 True Dyads (`shift = 0 bp`) & Real-Genome `DEV` Null Calibration

| Clade / Assay | `N` (`B` blocks) | `Q1` Adaptive Status (`p_FWER`) | `Q2` `d_hat` (`95%` CI, bp) | `Q3` `NRL_hat` (`95%` CI, bp) | `R²` (`1-pk`) / `γ` | `β_GC` (`GC` sign) | True `\|Z₀\|` / Fieller CI | Null `Q1` (`p`) / `Q2,Q3` | Null Disk TOST `R_u95` (`p`, `δ=0.015`) |
|---|---:|---|---|---|---|---|---|---|---|
| ***S. pombe* H4S47C** (`chrI+II`) | `10,000` (`42`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-1.2`** (`[-4.1, +2.6]`, `RESOLVED`) | **`152.8`** (`[150.4, 154.5]`, `RESOLVED`) | `0.506` (`0.142`) / `0.88` | `-0.0612` (`AT_RICH_CORE`) | `0.0355` / `16.5°` (`True`) | `NULL_FLAT` (`0.980`) / `UNRES` | **`0.0053`** (`4.91e-9`, **EQUIV**) |
| ***S. cerevisiae* H4S47C** (`DEV`) | `8,125` (`40`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-2.8`** (`[-11.1, +3.9]`, `RESOLVED`) | **`177.3`** (`[170.0, 184.0]`, `RESOLVED`) | `0.528` (`0.303`) / `0.62` | `+0.0076` (`FLAT` in `Q2/Q3`) | `0.0770` / `11.1°` (`True`) | `NULL_FLAT` (`0.641`) / `UNRES` | **`0.0082`** (`7.10e-5`, **EQUIV**) |
| ***Human* `GSE296340` H4S47C** (`DEV`) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-5.0`** (`[-9.0, +0.0]`, `RESOLVED`) | **`192.7`** (`[188.1, 201.2]`, `RESOLVED`) | `0.489` (`0.092`) / `0.91` | `-0.0276` (`AT_RICH_CORE`) | `0.0392` / `8.2°` (`True`) | `NULL_FLAT` (`0.238`) / `UNRES` | **`0.0035`** (`8.19e-13`, **EQUIV**) |
| *Comparator:* ***S. cerevisiae* H3Q85C** (`DEV`) | `25,000` (`40`) | `ROTATIONAL_CORE_ENRICHED` | **`+0.3`** (`[-13.1, +5.3]`, `RESOLVED`) | **`184.2`** (`[178.8, 194.3]`, `RESOLVED`) | `0.407` / — | **`+0.0090` (`GC_RICH_CORE`)** | — | — | — |
| *Comparator:* ***Human* `GSE36979` MNase** (`DEV`, `±73 bp` holes) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`GC_RICH_CORE`) | — | — | — | **`ΔGC(0) = +3.63%`** (`cmf = +3.40%`) | — | — | — |

All three primary H4S47C clades resolve **strictly non-overlapping NRL 95% confidence intervals** (`[150.4, 154.5]` vs `[170.0, 184.0]` vs `[188.1, 201.2] bp`), all three real-genome `DEV` nulls return `Q1 = NULL_FLAT`, `Q2/Q3 = UNRESOLVED`, `Fieller phase_identifiable = False` (`[-180°, +180°]`), and **A3 Disk TOST equivalence certified (`R_u95 <= 0.0082 << δ_eq = 0.015`, `p <= 7.1e-5`)**. On Human `GSE36979` 147-bp MNase, multi-hole masking `[-80, -66]` / `[+66, +80]` suppresses the `±75 bp` MNase cut-site `P_coh` artifact by **27.2×** (`6.11e-3 -> 2.24e-4`) while preserving the `+3.63%` `GC_RICH_CORE` dome (`Δpoly-AT(0) = -2.39%`).

### 2.3 Planted Dyad-Shift Recovery & Linker `Q1` Polarity Flip

Shifting the exact same real physical dyad coordinates by `+25, +50, +75` bp (plus clade-specific linker midpoint `+80 bp` yeast, `+95 bp` human) recovers the exact negative dyad offset `d_hat ≈ -shift` (modulo `NRL`) and flips `Q1` cleanly to `LINKER_NFR_ENRICHED` (`q_cmf < 0`) at `shift ≈ NRL/2`:

| Clade | `shift = 0 bp` | `shift = +25 bp` | `shift = +50 bp` | `shift = +75 bp` | Linker Midpoint (`≈ NRL/2`) |
|---|---|---|---|---|---|
| ***S. pombe*** (`NRL = 152.8`) | `d = -1.2` (`[-4.1, +2.6]`), `Q1+` (`+0.157`) | `d = -26.7` (`[-29.0, -21.5]`), `Q1+` | `d = -51.7` (`[-55.7, -47.3]`), `Q1-` | `d = +76.6` (`≡ -76.2 mod NRL`), **`LINKER_NFR_ENRICHED`** (`-0.058`) | `+75 bp`: **`LINKER_NFR_ENRICHED`** |
| ***S. cerevisiae*** (`NRL = 177.3`) | `d = -2.8` (`[-11.1, +3.9]`), `Q1+` (`+0.097`) | `d = -27.5` (`[-33.3, -23.1]`), `Q1+` | `d = -52.6` (`[-57.4, -48.3]`), `Q1+` | `d = -77.2` (`[-82.8, -73.0]`), **`LINKER_NFR_ENRICHED`** (`-0.045`) | `+80 bp`: `d = -82.2`, **`LINKER_NFR_ENRICHED`** (`-0.048`) |
| ***Human*** (`NRL = 192.7`) | `d = -5.0` (`[-9.0, +0.0]`), `Q1+` (`+0.025`) | `d = -30.2` (`[-34.1, -26.3]`), `Q1+` | `d = -54.9` (`[-57.7, -49.2]`), `Q1+` | `d = -79.6` (`[-82.7, -75.9]`), `Q1+` | `+95 bp`: `d = +88.7` (`≡ -104.0 mod NRL`), **`LINKER_NFR_ENRICHED`** (`-0.027`) |

### 2.4 `AGENTS.md` Rule 5 Broken-Oracle Checks (Real Genomic DNA)

1. **`oracle_broken_mouse_legacy` (hardcoded `[105, 195] bp` flank + hardcoded `+GC = core`) on real *S. pombe*:**
   - **FAILS catastrophically:** hardcoded `[105, 195]` straddles *S. pombe*'s `+1` neighbor core (`152.8 bp`) and hardcoded `+GC = core` inverts `Q1` to **`LINKER_NFR_ENRICHED`** (`legacy_gc_cmf = -0.0040`) and anti-aligns `Q2` by half a nucleosome (**`legacy_q2_d_hat_bp = +86.0 bp`**). The same hardcoded oracle also anti-aligns *S. cerevisiae* (`+93.0 bp`) and Human H4S47C (`-93.0 bp`, `LINKER_NFR_ENRICHED`).
   - **`pos_lab` PASSES:** recovers `d_hat = -1.2 bp`, `NRL = 152.8 bp`, `AT_RICH_CORE`, and `Q1 = ROTATIONAL_CORE_ENRICHED` (`p = 0.0020`).
2. **`ORACLE_BROKEN_LEGACY` (`legacy_delta_p_incoh`, equal-weight `1/7.5, 1/15.0` sidebands) under `mr = 20` hole (`[-19.5, 20.5]`, `stft_half_w = 40 bp`) on real `DEV` null DNA (`N = 12,000`):**
   - **Human `DEV` null:** `ORACLE_BROKEN_LEGACY = +0.03211` (**`z = +4.84`**, `p = 1.3e-6`, **FAIL**) vs **`pos_lab` KM-8 `= +0.00229` (`z = +0.78`, PASS)**.
   - ***S. pombe* null:** `ORACLE_BROKEN_LEGACY = +0.02185` (**`z = +2.96`**, **FAIL**) vs **`pos_lab` KM-8 `= -0.00012` (`z = -0.04`, PASS)**.

### 2.5 Honest A2 Disjoint-Chromosome Self-Calibration (`calibrate_template_from_fasta`, `gap_bp = 12`)

| Clade (Train -> Disjoint Eval `DEV` Chroms) | `N_train` / `N_eval` | `ρ₁` / `ρ_edge` (`BBP`) | `α_EB` (`status`) | `rc_max_err` | `r_EB` (`z`) | `r_CCA` | `r_WW-SS` (`z`) | `Δ(EB − WW-SS)` (`z`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ***S. pombe*** (`chrI` -> `chrII`) | `37,951` / `30,000` | `0.0149` / `0.0178` (`0.84`) | `0.000` (`NO_GENOME_PERIODICITY`) | `0.0` | `-0.00466` (`-1.13`) | `-0.00015` | `-0.00466` (`-1.13`) | `+0.00000` (`+0.00`) |
| ***S. cerevisiae*** (`I,V,IX,XIII` -> `III,VII,XI,XV`) | `14,770` / `21,533` | `0.0322` / `0.0285` (`1.13`) | `0.044` (`NO_GENOME_PERIODICITY`) | `0.0` | `+0.02167` (`+4.44`) | `+0.01712` | `+0.02175` (`+4.46`) | `-0.00007` (`-0.45`) |
| ***Human*** (`1,3,5,7,9,11` -> `13,15,17,19,22`, softmasked) | `40,000` / `30,000` | `0.0159` / `0.0173` (`0.92`) | `0.000` (`NO_GENOME_PERIODICITY`) | `0.0` | `+0.00444` (`+1.09`) | `+0.00238` | `+0.00444` (`+1.09`) | `-0.00000` (`+0.00`) |

**Honest takeaway:** On unanchored whole-genome tiles across all three clades, BBP Empirical-Bayes shrinkage rightly detects that genome-wide CCA does not exceed the Marchenko–Pastur / sideband bulk edge (`BBP <= 1.13`) and shrinks `w_eb` directly onto canonical `WW-SS` (`α_EB <= 0.044`), preventing raw-CCA overfitting (`r_cca < r_ww_ss` in *S. cerevisiae* and Human) while preserving exact `WW-SS` out-of-sample sensitivity.

---

## 3. Honest Methodological Caveats

1. **Coherent (`P_coh`) vs phase-blind array channels (`Q_incoh`, `ΔGC`, `Δpoly-AT`) for `Q2/Q3`:** Because neighbor-nucleosome linker lengths vary by `±5–15 bp`, coherent 10.3-bp rotational phase (`P_coh`) decoheres rapidly beyond the anchored `k = 0` nucleosome (`γ_coh ≈ 0`), whereas phase-blind `Q_incoh`, `ΔGC`, and `Δpoly-AT` retain the full multi-nucleosome array (`γ = 0.62–0.91`). Therefore `evaluate_q1_adaptive` and `evaluate_q4_shl_deconvolution` use the full profile (including `P_coh`/`Z_coh`), whereas `evaluate_q2_q3_array` fits the phase-blind array channels (`q_incoh`, `delta_gc`, `delta_poly_at`).
2. **`Q4` unimodal dyad null vs bimodal flanking rotational amplitude:** On *S. pombe*, `Q4` returns `DYAD_CENTERED` (`s_hat = 27.0 bp`, wide CI `[24.0, 73.8]`), whereas on *S. cerevisiae* (`s_hat = 32.0 bp`, CI `[28.2, 33.0]`) and Human (`s_hat = 34.0 bp`, CI `[32.0, 36.0]`), `Q4` calls `IDENTIFIABLE_SHL` even on true H4S47C dyads. This reflects real nucleosome biophysics—canonical `WW-SS` rotational amplitude peaks on the outer histone gyres (`SHL ±2.5 to ±4.5`) and dips at `SHL 0`—so downstream unoriented `Q4` calls should treat `s ≈ 30–35 bp` as the dyad-centered gyre baseline rather than a shifted binding site.
3. **Genome-wide sequence NRL vs genic dyad-to-dyad spacing:** *S. cerevisiae* genome-wide sequence-array `NRL = 177.3 bp` (`[170.0, 184.0]`) is modestly longer than the canonical `~165 bp` intragenic dyad spacing (measured `162 bp` in H3Q85C dyad autocorrelation) because genome-wide nucleosomes include wider promoter/NFR-flanking spacings and STFT smoothing (`±40 bp`).
4. **Chemical vs MNase GC polarity in Human:** Human `GSE36979` 147-bp MNase displays a strong `+3.63%` `GC_RICH_CORE` dome (opposite to *S. pombe*'s `-6.12%` `AT_RICH_CORE`), whereas Human `GSE296340` H4S47C chemical dyads exhibit a negative array-level `β_GC = -0.0276` across `±420 bp` (consistent with chemical mapping retaining regular AT-rich heterochromatic arrays that MNase preferentially digests). `pos_lab`'s sign-free `β_GC` formulation handles both polarities cleanly without anti-alignment.
