# `AUDIT 2B` Pre-Registration (`VAL_DEV` Addendum — Path B Follow-Up Endpoints Only)

> **GOVERNANCE STATUS:** **`VAL_DEV` AND `VAULT_FINAL` ARE SEALED (`DEV_ONLY` MODE).**
> `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`) was **SPENT** in Pass 21 (`AUDIT 2 PASSED`, `7be514a`) for Pass 20 `EP1–EP4` and `GSE89230` (`K562`) map-free `EP-E`. Those Pass 21 endpoints are **NOT re-run** here. This addendum pre-registers strictly the two **new, untested** Path B endpoints/assets on `VAL_DEV` prior to requesting `VAULT_FINAL` unlock.

---

## 1. Frozen Held-Out `VAL_DEV` Chromosomes & Parameters
- **Chromosomes (`6`):** `chr4, chr6, chr12, chr14, chr18, chr21`.
- **`VAULT_FINAL` (`5`):** `chr2, chr8, chr10, chr16, chr20` — **SEALED (`vault_final_sealed = true`) and NEVER touched.**
- **Binary:** Frozen Pass 20 `_core.cpython-312-x86_64-linux-gnu.so` (`SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`).
- **Runner / Mode:** `investigations/corduroy_final_runner.py --mode VAL_DEV_ADDENDUM` reading staged `VAL_DEV` caches prepared by `investigations/stage_corduroy_final_assets.py --split VAL_DEV`.

---

## 2. Pre-Registered New Endpoints on `VAL_DEV`

### Endpoint `3b` — `SBS17b` Between-Donor Heterogeneity Confound Attribution (Diagnostic — `1` Sentence + Extended Data Note)
- **Dataset / Cache:** `track1_val_dev_win147.npz` (`SBS17b`, reconstructed donor ID map verified `np.array_equal` against cache) joined to frozen `PCAWG` / `nonPCAWG` sample metadata (`-AdenoCa` -> `-AdenoCA` harmonized).
- **Per-Donor Projection Rule:** Identical to Pass 20 Endpoint 3 (`mr = 6`, `thin_bp = 200`, `k_twins = 8`, donors `id >= 0` with `n_matched_pairs >= 10` AND `len(macro_blocks) >= 2`, projected onto `VAL_DEV` pooled `coh_phi_deg`).
- **3-Tier Nested DerSimonian–Laird Random-Effects Meta-Regression:**
  1. **`Model A1` (`Pure Technical & Purity`, `5` covariates):** `is_pcawg + sbs17b_frac + mean_posterior + accuracy + log10_n_matched_dev`.
  2. **`Model A2` (`+ Genomic Compartment & CTT Subtype`, `+7` covariates):** `A1 + mean_block_gc + frac_genebody + frac_exonic + frac_near_tss + frac_on_chem_dyad + frac_hotspot_1kb + trinuc_CTT_frac`.
  3. **`Model B` (`+ Harmonized Tumor Biology` above `A2`):** `A2` + harmonized `cancer_type` indicators (`>= 5` valid donors) + `sbs17a_ratio + sbs18_frac`.
- **Pre-Registered Diagnostic Criteria (`Pass` / Attribution Rule):**
  - `Model A2` explains substantial donor variance: **`R²_het >= 0.40` AND `1,000`-rep permutation `p_perm_1000 <= 0.01`**.
  - Report incremental `Model B` above `Model A2` (`delta_r2_het_above_A2`, `added_block_p_wald`, `added_block_p_perm_1000` with `1,000` residualized permutations) faithfully without directional gating (testing whether apparent tumor-tissue variance vanishes once technical/compositional covariates are controlled).
  - **Scope Cap:** Even if confirmed, `EP3 + EP3b` is reported strictly as a **cautionary heterogeneity & confound diagnostic** (`1` sentence in main text + Extended Data Note), NOT a biological discovery.

### Endpoint `5` — Independent Human `PRO-seq` & Physical Dyad Overlay (Flagship Biology)
- **New Datasets Staged on `VAL_DEV`:** Shilatifard-lab DLD-1 untreated `PRO-seq` (`GSE144786`: `GSM4296321_PRO-seq-08-Parental-0h` & `GSM4296314_PRO-seq-01-NELFC-AID-0h`) lifted `hg19 -> hg38` via `FastChainLiftOverAnySplit(..., "VAL_DEV")` and thresholded strictly at the **frozen `DEV` `>= 2` discrete read cutoffs**:
  - `DLD1_Parental_0h`: `abs(val) >= 1.4367749691009521` (`1.5 × unit_1read_dev`)
  - `DLD1_NELFC_0h`: `abs(val) >= 0.5258505195379257` (`1.5 × unit_1read_dev`)
- **Sub-Endpoint `5a` (Independent `DLD-1` Map-Free `Q1`, `mr = 20`, `Elongating`):**
  - Evaluated cleanly on `DLD1_Parental_0h_Elongating` and `DLD1_NELFC_0h_Elongating` vs 1:1 `(chrom, strand)`-matched gene-body `TxCtrl` (`seed = 20262071`, `n_perm = 999, n_boot = 200, thin_bp = 200, max_events = 150_000, k_twins = 8`).
  - **Trimming-Invariant Pass Rule (ALL 3 conditions required for BOTH DLD-1 libraries):**
    1. `q1_p_coh_cmf.estimate > 0` AND `q1_p_coh_cmf.p_two_sided <= 0.01`,
    2. `q1_coh_on_minus_sb.estimate > 0` AND `q1_coh_on_minus_sb.p_two_sided <= 0.01`,
    3. `real_minus_tx_ctrl_compare_pair.estimate > 0` AND `ci95[0] > 0` AND `p_two_sided <= 0.01`.
  - *(Rationale for dropping the ad-hoc `[-90°, -35°]` box recorded on `DEV`: `GSE89230` vs `GSE144786` differ by a 1–2 bp 3'-base trimming convention shifting rotational phase by `~35–70°`. `phi_outer_15_65`, strand-flip inversion, and `DLD1 Paused [TSS +15..100]` negative controls are reported alongside descriptively.)*
- **Sub-Endpoint `5b` (Direct Physical `GSE296340` HeLa Chemical Dyad Overlay on Gene Bodies):**
  - Across ALL `4` elongating libraries (`K562_NHS`, `K562_HS30`, `DLD1_Parental_0h >=2r`, `DLD1_NELFC_0h >=2r`), orient `d = strand_tx * (pos_pol2 - pos_dyad) in [-73, +73]` strictly around unambiguous strand-specific GENCODE protein-coding gene-body `GSE296340` `VAL_DEV` dyads (`human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz`), normalized against `TxCtrl` (`r(d) = [O(d)/E_txctrl(d)] * (E_tot/O_tot)`).
  - Compute quadratic-detrended Slepian `S1(f)` (`L=147, NW=1.0, K=1`) on `r(d) - 1` (`ON = [10.0, 10.6] bp`, `SB = [7.5, 9.0] ∪ [11.5, 13.5] bp`).
  - **Pass Rule (ALL 4 libraries):** `norm_r_s1_r_nb >= 2.0` AND `norm_r_p_star_bp in [10.0, 10.6]` AND **`1,000`-rep macro-shift dyad `p_FWER <= 0.01` (`delta in ±[250, 500] bp`)**.
  - **Descriptive Mechanistic Companion:** Entry (`[-73, -1]`) vs exit (`[+1, +73]`) relative rates and proximal (`<= 73 bp`) vs distal (`> 150 bp`) `Q1` `compare_pair`.

---

## 3. Run Conditions & Outcomes
- Subject strictly to Pass 20c **Run Conditions 1–6** (pre-unlock `<AUTH_SHA>` commit, single-file lock commit, single-shot staging then runner with full committed logs, immediate re-seal, zero `VAULT_FINAL` reads, honest reporting of every endpoint pass/fail).
- Zero §6 excluded items (`eG4/PQS`, `XR-seq`, `Q4` phase mixtures, Stage 2C GMM discrete subgroups, or `SBS17b` tissue-biology claims) are evaluated.
- **Outcome Rule:** If `EP5` passes both `5a` (`2/2` DLD-1) and `5b` (`4/4` physical dyad overlays) on `VAL_DEV`, promote full `EP5` into `AUDIT 3` (`VAULT_FINAL`). If `EP5` fails on `VAL_DEV`, drop `EP5` cleanly from `VAULT_FINAL`. If `EP3b` fails `R²_het >= 0.40`, keep only Pass 21 `EP3` or drop `EP3` cleanly per Fable/O.J.R. triage.
