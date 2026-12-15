# Manuscript Narrative Outline (`outline.md`) — `Corduroy`

> **Stage:** Mode C `M1` (Gemini Neon). Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md) §§1–2.4 and Pass 25 `AUDIT 3` wording rules (`Steers 83–84`). **All workflow ritual (vaults, unsealing, SHA256 seals, AI hillclimbing, audit passes/steers, procedural `Extended Data Note 1`) is excluded from the manuscript.**

---

## Working Title
**Corduroy: a map-free Rust engine for rotational and translational nucleosome geometry across genomes**

*(Author: **Oliver J. Rimington**)*

---

## Structured Abstract (`Motivation / Results / Conclusion`, ~220–250 words, `3–5` headline numbers)
- **Motivation:** DNA wrapping around the histone octamer creates ~10.3 bp rotational periodicity and core-versus-linker translational structure that shape mutagenesis, viral integration, DNA damage, and cell-free DNA fragmentation. Existing analyses rely on reference nucleosome maps that are tissue-specific, blind to unmappable compartments such as the germline, and sensitive to 1 bp export shifts or sequence-composition artefacts.
- **Results:** We present **Corduroy**, a Rust-accelerated map-free engine combining (i) **1:8 matched local K-twins** with `[200, 1500]` bp sparse-neighbourhood fallback and a 16-dinucleotide Kirchhoff rank-12 spectral projector trained solely on mouse embryonic stem cell chemical dyads, (ii) continuous **Q1 translational core-versus-flank coherence** across `±250 bp` windows, and (iii) pooled-signal heterogeneity and circular-shift compartment diagnostics. On a frozen held-out chromosome test set (`chr2`, `chr8`, `chr10`, `chr16`, `chr20`), Corduroy predicts rotational phase blindly across cancer signatures (`SBS17b` at `180.0°`), paired cellular-versus-naked retroviral (`PFV`) and UV photolesion benchmarks, `1000 Genomes` rare non-CpG germline variants where somatic dyad maps are null, and **278 healthy plasma cell-free DNA individuals** (`Short 100–150 bp` circular SD `2.7°`, rescued mononucleosomal midpoints `98.9%` minor-groove-in). Map-free translational scoring further demonstrates elongation-associated gene-body phasing in human `PRO-seq` (`|x| > 20 bp`) exceeding strand-oriented `7-mer`-matched gene-body controls across all **four libraries from two independent laboratories** (`p <= 0.001`, `999` permutations), consistent with prior map-based nucleosome-stalling reports. Pooled diagnostics expose systematic opposite GC-isochore bias between chemical and MNase dyad maps (`Δρ = +0.118`, `p <= 0.001`) and show that donor technical and compartment covariates explain **63%** of held-out `SBS17b` between-donor variance.
- **Conclusion:** Corduroy delivers fast, self-calibrated rotational and translational chromatin inference across species without target-species nucleosome maps while explicitly bounding mixture and single-locus identifiability limits.

---

## 1. Introduction (~3–4 crisp paragraphs)
1. **Rotational and Translational Chromatin Geometry:** DNA wraps ~147 bp around the histone octamer, alternating minor-groove exposure every ~10.3 bp (`Luger 1997`, `Satchwell 1986`, `Segal 2006`) while dividing the genome into nucleosome cores and flanking linkers (`Pich 2018`, `Maskell 2015`, `Snyder 2016`).
2. **Four Unresolved Bottlenecks:** (i) dependence on cell-type-matched physical nucleosome maps (unavailable for primary tumour mixtures, cross-phylum UV studies, or the human germline); (ii) `±1 bp` (`35°`) map coordinate shifts and local `k`-mer confounding; (iii) inability of purely rotational statistics to distinguish core versus flanking translational structure or naked-DNA sequence affinity; and (iv) the information-theoretic ceiling of single-window nucleosome calling (`AUROC ≈ 0.56` under unknown phase; lag-autocorrelation baselines owe most apparent gain on MNase maps to non-periodic lag-5 `poly(dA:dT)` drift).
3. **Overview of `Corduroy` (Three Validated Pillars):**
   - **Pillar 1 (`scan`):** Map-free `1:8` local `K`-twins rotational phasing with automatic `[200, 1500]` bp sparse fallback, weighted-GLS rank-12 projection, and expectation-normalized dyad symmetry auditing (`2.1–7.7×` Rust speedup).
   - **Pillar 2 (`translational`):** Continuous `Q1` translational core-versus-flank coherence (`p_coh_cmf`, `coh_on_minus_sb_core`) across `±250 bp` windows with block-level paired contrast (`compare_pair`).
   - **Pillar 3 (`decompose`):** Macro-block heterogeneity (`p_donor_het`, `τ²_DL`) and circular chromosome-shift compartment diagnostics.

---

## 2. Results (Linear Flow Mapped 1-to-1 to Figs. 1–5 + Main Tables 1–2)

### 2.1 The `Corduroy` engine: `1:8` local K-twins, Rust acceleration, and dyad symmetry auditing (`Figure 1`)
- Briefly motivate set-wise pooling from the single-window unknown-phase ceiling (referring to `Supplementary Note 1` & `Supplementary Table S1`).
- Show theoretical and empirical variance reduction from `1:1` (`2σ²`) to `1:8` matched local 3-mer twins (`(1 + 1/K)σ²`, narrowing phase CIs up to `4.1×` on held-out arms, boosting `UV CPD` SNR `3.09×`, and rescuing `SBS5`, `SBS40`, `SBS18`, `SBS12`, `cfDNA 160–175 bp` midpoints, and all `6` `1000G` germline strata).
- Report Rust `corduroy` `< 10⁻¹³` spectral parity vs. Python `weft_phase`, `2.1–7.7×` runtime speedups, `122 s` / `6.85 GB` full 5-pillar held-out chromosome execution, calibrated real-genome macro-block Rademacher nulls, and the `WW-SS` symmetry audit catching the silent `-1 bp` (`+145.2° -> -179.8°`) shift in human HeLa H4S47C dyads.

### 2.2 Pan-domain rotational validation, paired cancer signature geometry, and germline phasing (`Figure 2`; `Table 1`; `Supplementary Tables S2–S4`)
- **"Shape of the Data" Panorama:** Present the full 19-signature human cancer panel on the development split as paired monochrome `[-73, +73]` bp matrices—map-free mouse rank-12 `A1` versus physical `-1 bp` HeLa `A2` dyads in identical hierarchically clustered row order—paired with an isometric 3D ridged "corduroy grill" comparison across biological systems (`SBS7a`/`17b`, `PFV`, `UV CPD`, `cfDNA`, `1000G`).
- Highlight Kirchhoff rank-12 (`1.85–2.28×` Fisher gain) rescuing real held-out arms where single-channel `WW-SS` fails narrowband selectivity (`SBS1`, `PFV`, `MLV`, `SBS7d`, `cfDNA IH01`, `1000G`).
- Report paired cellular-versus-naked causal benchmarks (`PFV` + blind cryo-EM `SHL ±3.5` docking absent in `piggyBat`, `UV CPD` vs. weak antiphase naked baseline and naked `(6-4)`PP warning) and `1000G` germline (`Rare AC=2–5 non-CpG` minor-groove-in vs. CpG minor-groove-out, where somatic HeLa dyads are null).

### 2.3 Cross-phylum conservation and population-scale plasma cell-free DNA (`Figure 3`; `Table 1`; `Supplementary Tables S5–S6`)
- **~600 Myr Cross-Species Transfer:** Single `7.6 KB` mouse ESC template transfers to *Drosophila* (`S2` MNase `6.5°` bridge) and *C. elegans* UV CPD damage (`PATC < 275` primary stratum, `1:8` real-genome nulls calibrated).
- **278 Unique Healthy Plasma cfDNA Individuals:** Consistency-scaled overlay of all `278` `Short 100–150 bp` 5′ cleavage profiles (`278/278` within `±10°` of `0°`, circular SD `2.7°`, median `R_nb = 8.25`; 16 repeat pairs separate technical noise from `~27%` biological variance) paired with rescued population-wide minor-groove-in phasing at `160–175 bp` mononucleosomal midpoints (`98.9% < 0`).

### 2.4 Map-free translational positioning (`Q1`) and elongating RNA polymerase II phasing (`Figure 4`; `Table 2`; `Steers 83, 84c, 84e`)
- Establish `Q1` core-minus-flank (`p_coh_cmf`) calibration on real-genome nulls and paired cellular-versus-naked controls (`EP1 PFV WT−Naked = +0.301`, `EP2 UV CPD Cell−Naked = +0.0099`, `p <= 0.001` [999 draws], explicitly disclosing per `Steer 84c` that rotational phasing of both datasets on the held-out test chromosomes was already known from the earlier pipeline).
- **Map-Free, `7-mer`-Controlled Human Gene-Body `PRO-seq` Demonstration of Pillar 2 (`EP5a`):** Across `|x| > 20 bp` (`mr = 20`, `41-bp` active-site mask), elongating RNA Pol II `3′` ends (`PRO-seq`) show significant translational coherence exceeding strand-oriented `7-mer`-matched gene-body controls, replicated on held-out test chromosomes across all **four libraries from two independent laboratories** (`K562_NHS +0.00681`, `K562_HS30 +0.00397`, `DLD1_Parental_0h +0.00834`, `DLD1_NELFC_0h +0.00344`; all `p <= 0.001`, `999` draws; `K562` `7-mer`-controlled `PRO-seq` previously untested on these chromosomes, `DLD-1` replicated across 3 splits), consistent with prior map-based nucleosome-stalling reports `(Churchman & Weissman 2011; Weber, Ramachandran & Henikoff 2014; Gajos et al. 2021; Chen et al. 2026)`, while all `7m1−7m2` control-versus-control oracles remain null (`p = 0.26–0.80`).
- **Causal Boundary (`EP5a`):** This `7-mer`-controlled gene-body contrast rules out local `<= 7-mer` (and `9-mer` on development chromosomes) gene-body sequence bias and local flank background, and is consistent with nucleosome-associated rotational phasing, without directly proving histone contact or excluding `> 7–9 bp` intrinsic Pol II DNA-shape preference in the absence of a paired *in vitro* naked-DNA control.
- **Steer 83 & 84e Discipline:** Explicitly do NOT claim specificity relative to `Paused` Pol II (note briefly that paused subsets have low sample sizes `n = 1,400–1,715` on held-out test chromosomes with wide CIs spanning zero, including nominal `K562_NHS` `p = 0.032` and `DLD1_NELFC_0h` `p = 0.029`). Mention descriptive `E_7mer(d)` dyad overlays (`5b`) only as an unstable companion (`R_nb = 0.90–12.02`, 20-draw floor) in `Supplementary Note 1`, making no physical dyad-position claim.

### 2.5 Pooled-signal diagnostics: nucleosome-assay GC bias and between-donor confounding (`Figure 5`; `Table 2`; `Steers 81, 84a–b, 84f`)
- **Assay Divergence Under Circular Chromosome Shifts (`EP4`):** Across `10-kb` macro-blocks, `H4S47C` chemical cleavage (`ρ = +0.067`) and `MNase` (`ρ = -0.051`) show opposing correlations with block GC content on held-out test chromosomes (`Δρ = +0.118`, `95% CI [+0.101, +0.134]`, `p <= 0.001`, 999 `>= 5 Mb` circular shifts; consistent across development `+0.115` and validation `+0.133`). Label secondary compartments (`near_tss`, `exonic`, `ctcf_bound`) explicitly as **exploratory** (`Steer 84f`), noting `exonic` chemical `ρ = +0.005` (`p = 0.404`).
- **Cautionary Between-Donor Diagnostic (`EP3` / `EP3b`):** `SBS17b` exhibits genuine between-donor rotational heterogeneity (`I² = 50.7%`, `τ²_DL = 0.0264`, `p <= 0.001`), yet donor-level technical and compartment covariates (`Model A2`) explain **63%** (`R²_het = 0.628`) of variance on the held-out test set (beside `0.739` validation and `0.822` development). Adding tumour tissue, `SBS17a`, and `SBS18` (`Model B`) yields inconsistent effects across splits (`+0.0013` dev, `+0.0497` val `p = 0.003`, `-0.0069` test `p = 0.453`), supporting no biological tissue or mutational-mechanism claim in either direction (`Steers 81 & 84b`).

---

## 3. Discussion (~4–5 paragraphs)
- **Why Three Lean Pillars Work Across Scales and Species:** Conservation of histone-DNA minor-groove bending explains ~600 Myr transfer of a single mouse template, while `1:8` local K-twins and macro-block circular/Rademacher tests neutralize sequence-composition and spatial-autocorrelation confounders.
- **Established Map-Free Identifiability Boundaries (Honest Tool Guardrails):** Clearly state what our systematic falsification experiments ruled out: (i) phase-unknown single-window nucleosome calling (`S_cross` / lag autocorrelation), (ii) categorical `Q1` labels (`14–25%` null FPR), (iii) unoriented `SHL ±s` (`Q4`) fitting under 20%/80% signal-plus-jitter mixtures, (iv) unexplained incoherent `q_adj` offsets and `25-bp`-binned motif artefacts (`XR-seq`), and (v) discrete subgroup claims where pooling heterogeneity is continuous (`Stage 2C GMM 0/35`).
- **Practical Usage (`corduroy` Rust/Python CLI & API):** Walk through `corduroy demo / scan / translational / decompose / overlay / check-dyads` and runtime scaling.
- **Limitations & Future Outlook:** `N >= 5,000` pooling regime; `~31–44%` unique non-repeat autosome coverage; preprint status of `GSE296340`; clinical multi-donor cfDNA & Tree-of-Life extensions.

---

## 4. Methods (Standalone Scientific Methods from `4.1` Onward — ZERO Process/Vault/Audit Detail)
- `4.1` Chromosome partitions, whole-window mappability masking, and spatial thinning
- `4.2` Masked-support weighted GLS, Kirchhoff rank-12 projection (`A1`), and `1:K` local `K`-twins matching
- `4.3` Symmetry-audited expectation-normalized physical dyad overlay (`A2`)
- `4.4` Coherent translational core-versus-flank scoring (`Q1`) and paired block inference (`compare_pair`)
- `4.5` Between-donor DerSimonian–Laird meta-regression and circular chromosome-shift compartment diagnostics
- `4.6` Datasets, coordinate conventions, software architecture, and pruned three-pillar `corduroy` CLI/API (`weft-phase` / `corduroy` v1.1.0)

---

## Code and Data Availability
- Explicit GitHub URL (`https://github.com/ojr-projects/weft-phase`, MIT license), public accessions (`GSE82127`, `GSE296340`, `GSE36979`, `GSE97973`, `GSE119249`, `GSE98025`, `GSE267055`, `GSE280347`, `GSE89230`, `GSE144786`, FinaleDB, PCAWG, `1000G`), neutral repository artifact-key pointer, and **exact-version closing AI declaration** (**Gemini Neon**, **Claude Fable 5.2**, **Claude Opus 5.5**, **Oliver J. Rimington**).

---

## References
- Canonical `[1]`–`[51]` hanging-indent format with clickable `https://doi.org/...` links.

---

## Supplementary Material
- **`Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections`** *(plain scientific prose only, zero workflow/vault/AI jargon)*:
  1. Single-window cross-spectral negative result (`S_cross`) and non-periodic lag-5 `poly(dA:dT)` drift.
  2. Transcription factor binding site motif self-periodicity (`Track 3`, `0/5` validation replication), `eG4`/`PQS` sequence confounding, `XR-seq` `25-bp` binning aliasing, and non-rotational DSB comparators (`TOP2`, `SPO11`).
  3. Disqualified translational & mixture diagnostics: `Q1` categorical null false-positives (`14–25%`), `Q4` unoriented `SHL` mixture confounding, incoherent `q_adj` limitations, continuous-over-discrete `Stage 2C GMM` (`0/35` replicated clusters), `PRO-seq` descriptive dyad overlay instability (`5b`, 20-draw floor, `Steer 84e`), and low-power `Paused` Pol II subsets (`n = 1,400–1,757`, `Steer 83`).
  4. Coordinate & protocol adjustments: `-1 bp` `GSE296340` HeLa symmetry correction, cross-phylum `6-mer` / `PATC < 275` / `320-Mb` cfDNA / equal-depth sensitivity notes, and `TA–AT` chemical-cleavage spike deviation.
- **`Supplementary Tables S1–S7`** (offloading dense CIs, secondary $p$-values, sensitivity cohorts, and dataset specs out of body text):
  - **S1:** Single-window AUROC decomposition and `1:8` K-twins vs. `1:1` paired SNR/CI comparison.
  - **S2:** Full real-genome null calibration, high-`N` pooled nulls, and `-1 bp` dyad symmetry audit.
  - **S3:** Complete 19-signature cancer atlas + `3/5/7-mer` & `M = 5–15 bp` robustness + 16-cell `1000G` grid.
  - **S4:** Cross-split replication (`DEV` / `VAL` / `TEST`) for translational `EP1–EP5a` and diagnostic `EP3b`/`EP4` (including `Paused` PRO-seq & descriptive `5b` metrics per `Steers 83–84`).
  - **S5:** Cross-phylum (*Drosophila* & *C. elegans*) sensitivity strata, naked/`No-UV` matrices, and equal-depth checks.
  - **S6:** Healthy plasma cfDNA population metrics (`278` unique individuals / `294` libraries / `16` repeat pairs).
  - **S7:** Public datasets, accessions, coordinate conventions, and retired negative-control matrices (`20` TFs, `eG4`, `XR-seq`).
