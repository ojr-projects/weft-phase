# `AUDIT 2B` Pre-Registration (`VAL_DEV` Addendum — Option 1: `EP3b` + `7-mer`-Controlled `EP5a`)

> **GOVERNANCE STATUS:** **`VAL_DEV` AND `VAULT_FINAL` ARE SEALED (`DEV_ONLY` MODE).**
> `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`) was **SPENT** in Pass 21 (`AUDIT 2 PASSED`, `7be514a`) for Pass 20 `EP1–EP4` and `GSE89230` (`K562`) map-free `EP-E`. Those Pass 21 pass-gate endpoints are **NOT re-run** here. This updated addendum (`Pass 23`, Option 1 following `Pass 22` Steers `77–79`) pre-registers strictly the fresh Path B endpoints (`EP3b` and `DLD-1` `EP5a` with a strand-oriented `7-mer`-matched gene-body control) on `VAL_DEV`, while dropping `EP5b` as a confirmatory pass/fail gate and retaining `E_7mer(d)` strictly as a non-gating descriptive companion.

---

## 1. Frozen Held-Out `VAL_DEV` Chromosomes & Parameters
- **Chromosomes (`6`):** `chr4, chr6, chr12, chr14, chr18, chr21`.
- **`VAULT_FINAL` (`5`):** `chr2, chr8, chr10, chr16, chr20` — **SEALED (`vault_final_sealed = true`, never read by any Corduroy script; legacy rotational results for PFV and UV are known from legacy `AUDIT 3`, and the legacy vault chemical dyad table is reused in `AUDIT 3`).**
- **Binary:** Frozen Pass 20 `_core.cpython-312-x86_64-linux-gnu.so` (`SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`).
- **Runner / Mode:** `investigations/corduroy_final_runner.py --mode VAL_DEV_ADDENDUM` reading staged `VAL_DEV` caches prepared by `investigations/stage_corduroy_final_assets.py --split VAL_DEV`.
- **Single-File Staging & Re-Opened Caches Disclosure (`Pass 22` Request 4):** `stage_corduroy_final_assets.py --split VAL_DEV` re-opens pre-existing `VAL_DEV` `.npz` caches (`hg38`, `SBS17b`, `PFV`, `UV`, `GSE89230`) solely to verify array keys; the ONLY new `VAL_DEV` file created is `/home/oliver/data/weft_phase_ext/stage2b_dev_cache/proseq_gse144786_val_dev.npz` (`DLD-1 >= 2` reads).

---

## 2. Pre-Registered Endpoints on `VAL_DEV` (`VAL_DEV_ADDENDUM`)

### Endpoint `3b` — `SBS17b` Between-Donor Heterogeneity Covariate Attribution (Diagnostic — `1` Sentence + Extended Data Note)
- **Dataset / Cache:** `track1_val_dev_win147.npz` (`SBS17b`, reconstructed donor ID map verified `np.array_equal` against cache) joined to frozen `PCAWG` / `nonPCAWG` sample metadata (`-AdenoCa` -> `-AdenoCA` harmonized). *(Note: the `3b` block recomputes and outputs the global `tau^2_DL` from Pass 21 `EP3` as the regression null baseline without re-running `EP3`'s donor permutation test or bootstrap.)*
- **Per-Donor Projection Rule:** Identical to Pass 20 Endpoint 3 (`mr = 6`, `thin_bp = 200`, `k_twins = 8`, donors `id >= 0` with `n_matched_pairs >= 10` AND `len(macro_blocks) >= 2`, projected onto `VAL_DEV` pooled `coh_phi_deg`).
- **3-Tier Nested DerSimonian–Laird Random-Effects Meta-Regression:**
  1. **`Model A1` (`Cohort/Purity & Sequencing Covariates`, `5` features):** `is_pcawg + sbs17b_frac + mean_posterior + accuracy + log10_n_matched_split`.
  2. **`Model A2` (`+ Genomic Compartment & CTT Subtype`, `+7` features):** `A1 + mean_block_gc + frac_genebody + frac_exonic + frac_near_tss + frac_on_chem_dyad + frac_hotspot_1kb + trinuc_CTT_frac`.
  3. **`Model B` (`+ Harmonized Tumor Biology` above `A2`):** `A2` + harmonized `cancer_type` indicators (`>= 5` valid donors) + `sbs17a_ratio + sbs18_frac`.
- **Pre-Registered Diagnostic Criteria (`Pass` / Attribution Rule):**
  - `Model A2` accounts for substantial between-donor variance: **`R²_het >= 0.40` AND `1,000`-rep permutation `p_perm_1000 <= 0.01`**.
  - Report incremental `Model B` above `Model A2` (`delta_r2_het_above_A2`, `added_block_p_wald`, `added_block_p_perm_1000` with `1,000` residualized permutations) faithfully without directional gating.
  - **Cautionary Wording Scope (`Steer 79c`):** `Model A2` variables such as genomic compartment distribution, `frac_on_chem_dyad`, and `trinuc_CTT_frac` are donor-level covariates that may reflect both technical/calling differences and mutational/chromatin biology. The supported claim is strictly that these donor-level covariates account for most of the between-donor variance and `cancer_type` / `sbs17a_ratio` / `sbs18_frac` adds nothing beyond them (NO tissue-only model is reported as a confounding before-value, and `EP3 + EP3b` is reported strictly as a **cautionary heterogeneity diagnostic** in `1` main-text sentence + Extended Data Note).

### Endpoint `5a` — Independent Human `PRO-seq` Map-Free `Q1` vs. Strand-Oriented `7-mer` Gene-Body Control (Flagship Biology)
- **New Datasets Staged on `VAL_DEV`:** Shilatifard-lab DLD-1 untreated `PRO-seq` (`GSE144786`: `GSM4296321_PRO-seq-08-Parental-0h` & `GSM4296314_PRO-seq-01-NELFC-AID-0h`) lifted `hg19 -> hg38` via `FastChainLiftOverAnySplit(..., "VAL_DEV")` and thresholded strictly at the **frozen `DEV` `>= 2` discrete read cutoffs**:
  - `DLD1_Parental_0h`: `abs(val) >= 1.4367749691009521` (`1.5 × unit_1read_dev`)
  - `DLD1_NELFC_0h`: `abs(val) >= 0.5258505195379257` (`1.5 × unit_1read_dev`)
- **Primary Confirmatory Comparison (`EP5a`, `mr = 20`, `Elongating`):**
  - Evaluated cleanly on `DLD1_Parental_0h_Elongating` and `DLD1_NELFC_0h_Elongating` against a **strand-oriented `7-mer`-matched gene-body control (`7mer_TxCtrl`)** sampled from identical chromosome, identical strand, and exact centered `7-mer` (`[pos-3 .. pos+3]`, oriented `5'->3'` on transcript strand, `4^7 = 16,384` states) using deterministic per-(library, chrom) seeds (`PROSEQ_7MER_SEEDS[lib] + crc32(chrom) % 100000`, `n_perm = 999, n_boot = 200, thin_bp = 200, max_events = 150_000, k_twins = 8`).
  - **Trimming-Invariant Pass Rule (ALL 3 conditions required for BOTH DLD-1 libraries):**
    1. `q1_p_coh_cmf.estimate > 0` AND `q1_p_coh_cmf.p_two_sided <= 0.01`,
    2. `q1_coh_on_minus_sb.estimate > 0` AND `q1_coh_on_minus_sb.p_two_sided <= 0.01`,
    3. `real_minus_7mer_tx_ctrl_compare_pair.estimate > 0` AND `ci95[0] > 0` AND `p_two_sided <= 0.01`.
  - **Controls & Oracle-Fail (`Steer 77b/d`):** Report `real_minus_7mer_rep2_compare_pair`, the inline **`oracle_7mer1_minus_7mer2_compare_pair`** (`ctrl_7mer_1 - ctrl_7mer_2`), `tx_ctrl_7mer_q1_p_coh_cmf`, `DLD1 Paused [TSS +15..100]` negative controls, `phi_outer_15_65`, and strand-flip inversion.
  - *(Phase-Offset Note & `Steer 79f`: The phase-box `[-90°, -35°]` was dropped because phase varies across libraries: `K562` sits near `-60°..-67°`, while `DLD1_Parental_0h` sits near `-92°` and `DLD1_NELFC_0h` near `-49°`. We mark any `1–2 bp` 3′-base trimming convention difference between labs strictly as **inference**; it does not explain the `43°` phase difference between `DLD1_Parental_0h` and `DLD1_NELFC_0h` within the same lab.)*

### Non-Gating Descriptive Companion `5b` — Physical `GSE296340` Dyad Overlay with Exact `E_7mer(d)` (`NOT` a Confirmatory Gate)
- **Disposition (`Option 1`, `Pass 22` Steer `77`):** `EP5b` is **DROPPED as a confirmatory pass/fail endpoint** after Pass 22 (`AUDIT_LOG.md:2410–2441`) and `run_pass23_steer77_proseq_seqctrl_dev.py` demonstrated on `DEV` that uniform `TxCtrl` fails the sequence-only oracle (`20/20` `7-mer` pseudo-draws pass in every library) and `K562_HS30` fails `R_nb >= 2.0` (`R_nb = 1.42`) against exact `E_7mer(d)`.
- **Scope (`Steer 79`, `Pass 22` Request 4):** `corduroy_final_runner.py` computes exact analytical `E_7mer(d)` overlay (`gating: false`, zero `"pass"` key, plus `20` `7-mer` pseudo-draws and `proximal <= 73 vs distal > 150` `Q1`) purely as a **non-gating descriptive companion** across `K562_NHS`, `K562_HS30`, `DLD1_Parental_0h`, and `DLD1_NELFC_0h` (explicitly noting these are new descriptive statistics on the `K562` libraries whose `5a` gate was already spent in Pass 21).

---

## 3. Run Conditions & Outcomes
- Subject strictly to Pass 20c **Run Conditions 1–6** (pre-unlock `<AUTH_SHA>` commit, single-file lock commit touching only `splits/CORDUROY_DEV_LOCK.json` with `vault_final_sealed: true`, pre- and post-reseal `.so` SHA256 logging, single-shot staging then runner with full committed stdout logs, immediate re-seal, zero commits while unlocked, honest reporting of every endpoint pass/fail).
- Zero §3 excluded items (`eG4/PQS`, `XR-seq`, `Q4` phase mixtures, Stage 2C GMM discrete subgroups, `EP5b` confirmatory dyad-overlay gate, or `SBS17b` tumor-biology claims) are promoted.
- **Outcome Rule:** If `EP5a` passes on `2/2` DLD-1 libraries on `VAL_DEV`, promote `EP5a` across all `4` libraries (`K562_NHS`, `K562_HS30`, `DLD1_Parental_0h`, `DLD1_NELFC_0h`) into `AUDIT 3` (`VAULT_FINAL`). If `EP5a` fails on `VAL_DEV`, drop `EP5a` cleanly from `VAULT_FINAL`. If `EP3b` fails `R²_het >= 0.40`, keep only Pass 21 `EP3` or drop `EP3` per Fable/O.J.R. triage.
