> [!WARNING]
> **SUPERSEDED BY PASS 18/19 (`docs/audit/AUDIT_LOG.md`, Steers 51–67; `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`).**
> This early Stage 2 exploratory SANDBOX note is **historical only** and its retired claims must not be cited. Specifically superseded: (1) uncalibrated `z_gc` (`-0.25 SD` pre-MH degree-weighting artifact — later resolved by exact MH degree weighting in `matching.rs`); (2) retired `Q2` real-arm distance claims (`cfDNA` `"mirrors cleanly"` at `±80–95 bp` and `GENCODE 3'SS/5'SS` exonic offsets — later withdrawn after permutation CIs showed unidentifiability); (3) retired `Q4` `"nail exact literature SHLs"` claims and the old `Q4` `r2_coh_best / delta_r2_incoh` gate (`Q4` remains deferred from confirmatory claims per Steer 61 until mixture/jitter/unmasked-null thresholds pass); (4) uncalibrated Stage 2 `q1_pcoh_floor = 0.02` & `"textbook"` wording; and (5) any implied pre-registration status beyond the restricted `VAL_DEV` Endpoints `1–4` (+ Exploratory `E`) in `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`.

# Stage 2 DEV-Only Evaluation Report — `Corduroy` Rust Translational Nucleosome Positioning (`Q1`–`Q4`)

**Split Discipline:** Strictly `DEV` autosomes only (`mm9 DEV`: `chr1,3,5,7,9,11,13,15,17,19`; `hg38 DEV`: `chr1,3,5,7,9,11,13,15,17,19,22`; `dm6 DEV`: `chr2L, chr3L`). Zero `VAL_DEV` or `VAULT_FINAL` sequences, caches, or event files were read. Zero modifications were made to frozen `weft_phase/`, `results/`, `figures/`, or `manuscript/` artifacts.

---

## Executive Verdicts (`Q1`–`Q4`)

| Question | Estimand | DEV Benchmark Result | Verdict | Required Adjustment / Role in `Corduroy` |
|---|---|---|---|---|
| **Q1** | **Core vs. Linker Occupancy** (`[-65, +65]` vs `[±95, ±195]` bp) | `null_unstranded` FPR@0.05 = `0.050` (`gc`), `0.050` (`incoh`), `0.045` (`p_coh`). Separates nucleosome references (`p_coh_cmf = +0.071` to `+1.103`), retroviral/somatic arms (`+0.055` to `+0.650`) from ALL 8 GC-rich ENCODE TFs (`CTCF`..`GATA1`, `p_coh_cmf <= +0.008`) & naked DNA (`+0.002–+0.004`). | **KEEP (REFINE gate)** | Keep as core classifier! Require practical effect floor `|p_coh_cmf| > 0.02` alongside permutation `p <= 0.05` (prevents massive-`n` `0.002–0.004` naked residuals from tripping `p=0.001`), and always highlight pairwise cell-vs-naked contrasts. |
| **Q2** | **Oriented Distance to Dyad** (`[-200, +200]` bp on `+`/`-` strands) | Shifted `GSE296340` oracle (`delta ∈ {0, +40, +73, +120, -73}`) recovered within **`0–3 bp`** across `d_hat_coh`, `d_hat_incoh`, and `d_hat_gc` (`r = 0.902–0.986`). On real oriented plasma `cfDNA`: `Mono Inward` gives `d_incoh = +80`, `d_gc = +88`, `d_coh = +95` bp (~`167/2`); `Mono Outward` mirrors cleanly (`-80, -88, -95` bp). `GENCODE 3'SS/5'SS` recover the exonic nucleosome (`d_incoh = +45` vs `-40` bp). | **KEEP** | Keep `d_hat_coh`, `d_hat_incoh`, `d_hat_gc`, and `asym_aa_minus_tt`. Recommend surfacing correlation threshold (`r >= 0.50`) & NFR-aware smoothing so CpG-island TF/TSS promoters (`d_coh r ~ 0.59`, NFR center trough) aren't forced to single global lag without confidence annotation. |
| **Q3** | **Unoriented Footprint Shape** (`dome`, `outer_core`, `trough`, `neighbor`, FWHM) | `81-bp` Hann + unit-L2 `[1/7.5, 1/15.0]` STFT separates chemical dyad-locked bell (`GSE296340`: `DYAD_LOCKED_CORE`, `p_coh` peak `1.48` at `0`), MNase outer-core plateau (`GSE36979`: `CORE_WIDE_OR_SHL_SHOULDER`, `p_coh` twin peaks `1.17` at `±50–75` vs `0.09` at `0`), SHL shoulders (`PFV_WT`, `HIV1_293T`), and TF NFR/GC domes (`CORE_WIDE_GC_DOME` / `LINKER_DIP_INVERTED`). | **KEEP** | Keep `p_coh(x)`, `delta_p_incoh(x)`, and `delta_gc_smooth15(x)` profiles + morphology classification; remember GC-composition alone inverted on H4S47C chemical maps (`-0.0055` / `-0.0076`), so morphology **must** prioritize spectral `p_coh`/`delta_p_incoh` ahead of GC composition (fixed and verified here). |
| **Q4** | **Unoriented Symmetric `SHL ±s` vs. Jitter Identifiability & Twist Gradient** | Exact `±s` oracle (`0, 10, 20, 36.5, 50, 70` bp) recovered across `s_gc` (`0, 10, 20, 36, 50, 70`, `r2=0.80–0.87`) and `s_incoh` (`0, 10, 25, 35, 50, 70`, `r2=0.83–0.96`) with large `ΔR²` vs `s=0` (`+0.507` at `±36.5`, `+0.822` at `±50`). Crucial identifiability breakthrough: under pure **Gaussian jitter** (`σ = 15, 35, 70`), `r2_coh_best` collapses (`0.134, 0.002, 0.061`) while genuine real-data SHL arms keep `r2_coh_best = 0.86–0.98` and nail exact literature SHLs: **`PFV_WT` `s_coh=35.0` / `s_gc=37.0` bp (`SHL ±3.5`), `HIV1_293T` `s_coh=35.0` / `s_gc=36.0` bp, `MLV_K562` `s_coh=30.0` / `s_gc=36.0` bp, `cfDNA_Short_5p` `s_coh=55.0` / `s_gc=60.0` bp**. Conversely, **twist gradient** (`twist_center_vs_outer_bp`) saturated at discrete frequency bounds (`±0.300 bp`) under jitter and is weak (`-0.274 bp` on `GSE296340`, `+0.14–0.37` on SHL arms). | **KEEP `SHL ±s` (gated by `R²_coh` / `ΔR²`); PARK Twist Gradient** | Ship `Q4` bimodal `s_hat` gated strictly by identifiability (`r2_coh_best >= 0.50` OR `delta_r2_incoh >= 0.20` AND finite non-boundary CI) so jittered/flat arms emit explicit `NON_IDENTIFIABLE_JITTER_OR_FLAT` instead of boundary artifacts. Park/demote `twist_center_vs_outer_bp` to exploratory diagnostic only (not a headline biological readout). |

---

## 1. Key Engineering Breakthroughs During Stage 2 SANDBOX
1. **Fixing the STFT Center-Notch Sidelobe Inversion (`translational.rs`):**
   Initial testing on `mm9 GSE82127` with `mask_radius=6` and the `63-bp` (`STFT_HALF_W=31`) `[1/8.3, 1/12.5]` filter inverted `delta_p_incoh` at the dyad (`-1.024`) because the `13-bp` central mask notch leaked `10.5-bp` power into the `1/12.5` Hann mainlobe and broke white-noise variance balance across filters. Widening to an `81-bp` Hann window (`STFT_HALF_W=40`), moving sidebands outside the mainlobe (`[1/7.5, 1/15.0]`), and unit-L2-normalizing each `[F0, SB_hi, SB_lo]` projector turned `mm9 GSE82127` from inverted (`-0.107`) to textbook dyad-locked (`delta_incoh_cmf = +2.507, z = +6.73, p = 0.001`; `Incoh dome = +8.00, outer = -1.17, trough = -3.61, neighbor = +5.68`).
2. **Mouse & Human Chemical Maps Lack Positive Core-Mean GC:**
   Verified directly on raw `mm9 chr1` FASTA (`core 0.3829` vs `flank 0.3908`, diff `-0.0079`, matching Rust `-0.0077`): H4S47C chemical dyads oscillate strongly at `10.5 bp` (dips to `0.312` GC at `±3, ±9, ±15 bp`) rather than sitting inside a GC-rich dome like MNase (`GSE36979`, `+0.0262`) or TF promoters (`CTCF`, `SP1`, `NRF1`). Classifying occupancy via **coherent rotational power (`p_coh`)** cleanly separates true nucleosomes from compositional-only GC domes.
3. **Reusable `TranslationalCorpus` / `TranslationalIndex`:**
   Eliminating repeated `1.56 GB` Python→Rust FFI encoding and `LocalKmerIndex` rebuilds cut the full `~490`-scan `hg38 DEV` suite from a projected `~68 min` down to **`12m56s` (`774.2 s`)** locally (`index` build `8.9 s`, zero parity drift verified by `test_corduroy_translational.py`).

---

## 2. Section-by-Section Summary of `stage2_dev_results.json`

### A. Real-Genome Calibration & Oracle-Fail Proof (`N = 15,000` DEV draws, `k_twins = 8`)
- `null_unstranded_200rep` (`use_twins=True`): `FPR@0.05` = **`0.050`** (`GC cmf`), **`0.045`** (`poly-AT cmf`), **`0.050`** (`Incoh cmf`), **`0.045`** (`p_coh cmf`), **`0.040`** (`Asym AA-TT`); `z_incoh` mean/SD = `[+0.090, 0.985]`.
- `null_stranded_200rep` (`use_twins=True`): `FPR@0.05` = **`0.045`** (`Incoh cmf`), **`0.030`** (`p_coh cmf`), **`0.030`** (`Asym AA-TT`), with mild `0.090` (`GC cmf`) / `0.085` (`poly-AT cmf`) variance from asymmetric sequence skew (still `< 0.12`).
- `oracle_unsubtracted_50rep` (`use_twins=False`, no K-twins): fails loudly at **`0.180` (`GC cmf`)**, mean `z_gc = +1.221` (confirms unsubtracted regional bias breaks calibration).

### B. Representative `Q1` / `Q3` Arms Across Chromatin Classes
- **Dyad / MNase References:** `GSE296340_Chem_Dyad` (`pCoh=+1.1033, dInc=+4.09, Q3=DYAD_LOCKED_CORE`), `GSE36979_MNase_Dyad` (`pCoh=+0.8543, dGC=+0.0262, Q3=CORE_WIDE_OR_SHL_SHOULDER`), `dm6_S2_Dyad_DEV` (`pCoh=+0.0707`, `CORE_ENRICHED_ROTATIONAL`).
- **Rotational Retroviral / Somatic Damage:** `SBS17b` (`pCoh=+0.6499, dInc=+25.32`), `PFV_WT` (`pCoh=+0.2554`), `PFV_RQ` (`pCoh=+0.2520`), `HIV1_293T` (`pCoh=+0.1688`), `MLV_K562` (`pCoh=+0.1192`), `HIV1_HeLa` (`pCoh=+0.0793`), `SBS7a` (`pCoh=+0.0547`), `cfDNA_IH02_Short_5p` (`pCoh=+0.0216`).
- **ENCODE TFs (Compositional Domes Only):** `SP1`, `NRF1` (`dInc=-5.89, p=0.002`), `REST` (`dInc=-5.96`), `YY1`, `FOXA1` (`dInc=-3.44`), `FOXA2`, `GATA1` all register `pCoh <= 0.0084` and classify `CORE_ENRICHED_COMPOSITIONAL_ONLY` (`CTCF_ENCODE` flagged `dInc=+3.54, p=0.011`, `pCoh=+0.0018 n.s.`).
- **Negative / Weak Controls:** `PFV_Naked` (`pCoh=+0.0038`), `UV_CPD_Naked` (`pCoh=+0.0024`), `SBS2` (`+0.0017`, `MIXED_OR_MODERATE`), `SBS13` (`+0.0040`, `LINKER_NFR_ENRICHED`), `cfDNA_IH02_Mono_Mid` (`+0.0034`, `LINKER_NFR_ENRICHED`).

See diagnostic plots:
- [fig_stage2_q1_q3_core_linker_shape.png](file:///home/oliver/code/weft-phase/investigations/translational_positioning/fig_stage2_q1_q3_core_linker_shape.png)
- [fig_stage2_q2_q4_oriented_and_shl.png](file:///home/oliver/code/weft-phase/investigations/translational_positioning/fig_stage2_q2_q4_oriented_and_shl.png)

---

## Next Up (Queued per O.J.R.) — Structural Decomposition of Pooling Contributions

Directly requested by O.J.R. on `2026-12-13`: after Stage 2 wrap-up, build a **Structural Decomposition of Pooling Contributions** across every pooled rotational (`A1`) and translational (`Q1`–`Q4`) calculation:
1. Decompose pooled complex vectors / scalar sums down to **individual macro-blocks and individual events** (`contribution` vector/projection along the pooled consensus phase/profile and per-event rotational/translational score).
2. Test whether observed pooled statistics are **homogeneous across events/loci** or driven by **spatially/genomically clustered hotspots or discrete feature subpopulations denser/stronger than expected by chance** (comparing observed cluster concentration / Gini / local density excesses / variance-to-mean / leave-top-decile-out robustness against empirical `1:K` matched twin null distributions).
3. Integrate clean structural-decomposition diagnostics into `Corduroy` (`DEV`-first calibration, then cross-check once ready).
