# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Phase`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3 & §3.7 Rules 1–9):** All three splits MUST be strictly disjoint on a **single axis**, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery data. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off**, and the `VAULT_FINAL` exclusion guard MUST be the very first statement in every parser loop.

> **Reconciled Sample-Size Floors (`Steer 10`):**
> - `N_dev >= 10,000` (`docs/META_PLAN.md` §3.7 Rule 1): condition required before *ever* using a double-axis split — **not triggered here**, because `weft-phase` enforces **strictly single-axis splits only**.
> - `N_dev >= 2,000` (`docs/META_PLAN.md` §3.7 Rule 1): general meta-plan floor for blind `9-df` whole-matrix scans.
> - **`N_dev >= 5,000` (`weft-phase` Stage-1 track floor):** minimum post-filter **independent blocks (`N_blocks`)** for dyad arms and post-thinning mutations (`N_mut,thinned`, reported alongside Kish donor effective size `N_donors,eff`) for somatic-mutation arms on `DEV`. Any signature or arm below `5,000` after filtering is dropped before `CP1`.

---

## 1. Per-Dataset Single-Axis Disjoint Splits (Stage 1 Only)

Every Stage-1 dataset is partitioned on **one** axis (nuclear autosome / chromosome identity) into three **strictly disjoint** sets (`DEV ∩ VAL_DEV = DEV ∩ VAULT_FINAL = VAL_DEV ∩ VAULT_FINAL = ∅`). Sex chromosomes (`chrX`, `chrY`) and mitochondrial DNA (`chrM`) are excluded from all Stage-1 splits to avoid ploidy/dosage confounds.

| Dataset / Arm | Genome Build (Verify in `CP0`) | Split Axis | `DEV` (~50%) | `VAL_DEV` (~25%) | `VAULT_FINAL` (~25%, **SEALED**) | Notes |
|---|---|---|---|---|---|---|
| **Human Dyads & Somatic Mutations:** `GSE296340` (preprint-stage HeLa S3 interphase/metaphase chemical map), `GSE36979` (MNase), PCAWG + non-PCAWG `SBS17b`/`SBS28` (lifted `hg19 → hg38`, `-minMatch=1.0`) | `hg38` (native to `GSE296340`; verified in `CP0`) | Human autosome (`chr1–chr22`, 22 total) | **11 chroms (~51.4%):** `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22` | **6 chroms (~25.3%):** `chr4, chr6, chr12, chr14, chr18, chr21` | **5 chroms (~23.5%):** `chr2, chr8, chr10, chr16, chr20` | Single-axis chromosome split ONLY (no chrom × cohort split). Per O.J.R. Pass 1 triage #2, this round starts afresh with zero inference from WEFT v1; PCAWG + non-PCAWG mutation calls are pooled onto this single chromosome axis (cohort tracked as covariate/stratum only). `chr22` sits strictly in `DEV` so `CP0` exchangeable nulls never touch `VAL_DEV` or `VAULT_FINAL`. |
| **Mouse ESC Chemical + Same-Cell MNase:** `GSE82127` | `mm10`/`mm9` (native build verified in `CP0`) | Mouse autosome (`chr1–chr19`, 19 total) | **10 chroms (~51%):** `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19` | **5 chroms (~25%):** `chr4, chr6, chr12, chr14, chr18` | **4 chroms (~24%):** `chr2, chr8, chr10, chr16` | Same chromosome split shared across `GSE82127` chemical and same-cell MNase tracks so real-jitter comparisons stay paired within each split. |
| **Yeast Chemical Dyads:** `GSE36063` | `sacCer3` (verified in `CP0`) | Yeast nuclear chromosome (`chrI–chrXVI`, 16 total) | **8 chroms (~50%):** `chrI, chrIII, chrV, chrVII, chrIX, chrXI, chrXIII, chrXV` | **4 chroms (~25%):** `chrIV, chrVIII, chrXII, chrXVI` | **4 chroms (~25%):** `chrII, chrVI, chrX, chrXIV` | `DEV` chromosomes also supply the yeast `CP0` real-genome exchangeable null calibration windows. |
| **Prokaryote Null-Calibration Genomes (`CP0` only):** *E. coli* K-12 MG1655, *M. fervidus* DSM 2088 | RefSeq complete genome (verified in `CP0`) | Non-overlapping tiled genomic blocks (`CP0` null only) | `100%` used for `CP0` exchangeable split-half null calibration (`1,000` random disjoint half-splits) | *N/A (`CP0` null only)* | *N/A (`CP0` null only)* | Null-calibration controls only in Stage 1 — no discovery claim gated on prokaryotes in `CP1`. |

### Explicitly Deferred Stage-2 Datasets (Splits NOT Defined Yet)
The following datasets are **deferred to Stage 2 (`CP2`–`CP3`, gated on `CP1` survival)** and will receive explicit locked single-axis splits in this file before any Stage-2 discovery begins:
- `GSE97290` (Chereji yeast chemical map), `GSE99197` (END-seq), `GSE84689`/`GSE85253` (SPO11 DSBs), RID v2.0 (HIV/MLV), stitched-flank L1/Alu, 20-genome / full GTDB prokaryote Tree-of-Life panel (clade-transition blocking; 20-genome panel is strictly descriptive if ever piloted because phylogenetic effective `N_eff ≈ 2–3`), Zoonomia 241-mammal HAL (mandatory AWS spot), NCAP-SELEX (`PRJEB22684`), and Habitat #5 chromatin-model audits (`NuPoP v2`, `DNAcycP2`, `ChromBPNet`, `AlphaGenome`).

---

## 2. Pre-Registered Units of Independence, Masking & Permutation (`Steer 7`)

Per `docs/META_PLAN.md` §3.7 Rules 2 & 8 and `docs/DEV_INSIGHTS.md` §3.7 ("Tile the windows; never sample them with overlap"), every Stage-1 arm declares its exact exchangeable unit before `CP0`, and `CP0` computes `N_dev` and analytical `MDE_80%` strictly in those units:

1. **Dyad-Anchored Arms (`GSE36063`, `GSE82127` chem & MNase, `GSE296340`, `GSE36979`):**
   - **Masking:** Unique mappability (`umap k50 == 1.0` for human/mouse; unique 50-mer self-alignment mask for yeast if UMAP track unavailable, documented in `CP0`) + TRF + RepeatMasker masking enforced in `CP0`.
   - **Primary dyad selection (`GSE296340`):** Primary = **interphase** dyads with positioning score in the top `50%` (median split, native column verified in `CP0`); sensitivity strata = **metaphase** and **shared interphase ∩ metaphase (`±2 bp`)**.
   - **Independence unit (`N_blocks`):** Non-overlapping tiled genomic blocks of width `B = max(1,000 bp, L_ACF)` where `L_ACF` is the lag (`40–5,000 bp`) at which spatial autocorrelation of the `10.3-bp` window score falls below `|ACF| < 0.05` in `CP0`. Retain at most **1 highest-scoring dyad per block** (guaranteeing `>= 512 bp` center-to-center spacing and zero sequence overlap between `L = 147` windows).
   - **Off-structure controls (Claim B):** Non-overlapping control windows (`L = 147`) whose centers lie **`>= 300 bp` away from every called dyad** (sharing zero bases with any nucleosome core), matched 1:1 to dyad blocks on chromosome, `umap k50 == 1.0`, TRF mask, and window composition (`GC%`, `AT%`, distinct 3-mer quantile).
   - **Permutation / bootstrap unit:** Block-level label permutation (`1,000` replicates within chromosome & composition strata) and block-level bootstrap (`1,000` replicates) / 5-fold contiguous chromosome-block CV.

2. **Somatic Mutation Arms (`SBS17b`, `SBS28` — Claim A1 & A2):**
   - **Coordinate handling (`hg19 → hg38`):** Lift over PCAWG/non-PCAWG mutations via UCSC `liftOver` (`hg19ToHg38.over.chain.gz`, `-minMatch=1.0`, exact single-base unique mapping, dropping unmapped/multi-mapped loci and asserting exact reference base match in `hg38.fa`). Keep `GSE296340` dyad coordinates native to `hg38` (never lift over dyads).
   - **Masking & spatial thinning:** Enforce `umap k50 == 1.0` + TRF/RepeatMasker masking, then thin mutations within each donor to minimum spacing **`>= 200 bp`** so flanking `L = 147` windows never overlap (eliminating kataegis/clustered-mutation duplication).
   - **Independence units:** Report BOTH spatially thinned mutation count (`N_mut,thinned`) AND Kish donor effective sample size `N_donors,eff = (Σ_i n_i)² / Σ_i n_i²` in `CP0`.
   - **Null & uncertainty:** For **A1** (sequence-only re-measurement), use donor-blocked permutations against trinucleotide-matched local control bases (`±500 bp`, `>= 200 bp` from mutation); for **A2** (chemical-dyad overlay `r(d) = O(d)/E(d)` on non-overlapping dyads spaced `>= max(150 bp, L_ACF)`), use **`1,000` block-shifted dyad permutations** (uniform random shift `δ ∈ [250, 500] bp` per independent dyad block within chromosome, preserving exact donor clustering and 96-trinucleotide composition) plus **`1,000` donor-cluster bootstraps** for the `95%` CI on `A_rot`.

3. **`CP0` Exchangeable Real-Genome Null Panel (Human `chr22`, Yeast `DEV`, *E. coli*, *M. fervidus*):**
   - **Independence unit:** Strictly non-overlapping tiled windows (`stride = max(L, L_ACF)`), randomly split into two disjoint exchangeable halves across `1,000` replicates per genome × `N` tier (`N ∈ {10^3, 5×10^3, 10^4}` blocks, capped by available non-overlapping tiles).

---

## 3. Split Registry & SHA256 Checksums
*(Populate exact manifests, verified post-filter independent-unit counts, and SHA256 hashes at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Dataset | Split | Role | Manifest Path | `N_blocks` / `N_mut,thinned` (`N_donors,eff`) | Rule / Seed | SHA256 | Seal Status |
|---|---|---|---|---:|---|---|---|
| Human (`GSE296340`, `GSE36979`, `SBS17b`/`SBS28`) | `DEV` | `CP0`–`CP1` calibration & smoke | *(TBD at CP0)* | — | 11 autosomes (`chr1,3,5,7,9,11,13,15,17,19,22`) | `TBD` | `LOCKED (Pre-CP0)` |
| Human | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | — | 6 autosomes (`chr4,6,12,14,18,21`) | `TBD` | `LOCKED (CP1+)` |
| Human | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | — | 5 autosomes (`chr2,8,10,16,20`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |
| Mouse (`GSE82127` chem + MNase) | `DEV` | `CP0`–`CP1` smoke & Claim (B) | *(TBD at CP0)* | — | 10 autosomes (`chr1,3,5,7,9,11,13,15,17,19`) | `TBD` | `LOCKED (Pre-CP0)` |
| Mouse | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | — | 5 autosomes (`chr4,6,12,14,18`) | `TBD` | `LOCKED (CP1+)` |
| Mouse | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | — | 4 autosomes (`chr2,8,10,16`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |
| Yeast (`GSE36063`) | `DEV` | `CP0` nulls + `CP1` control/Claim (B) | *(TBD at CP0)* | — | 8 chroms (`chrI,III,V,VII,IX,XI,XIII,XV`) | `TBD` | `LOCKED (Pre-CP0)` |
| Yeast | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | — | 4 chroms (`chrIV,VIII,XII,XVI`) | `TBD` | `LOCKED (CP1+)` |
| Yeast | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | — | 4 chroms (`chrII,VI,X,XIV`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |

---

## 4. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
