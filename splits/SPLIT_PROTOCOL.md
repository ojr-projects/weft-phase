# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Phase`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3 & §3.7 Rules 1–9):** All three splits MUST be strictly disjoint on a **single axis**, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery data. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off**, and the `VAULT_FINAL` exclusion guard MUST be the very first statement in every parser loop.

> **Reconciled Sample-Size Floors (`Steers 10, 11d, 12a`):**
> - `N_dev >= 10,000` (`docs/META_PLAN.md` §3.7 Rule 1): condition required before *ever* using a double-axis split — **not triggered here**, because `weft-phase` enforces **strictly single-axis splits only**.
> - `N_dev >= 2,000` (`docs/META_PLAN.md` §3.7 Rule 1): general meta-plan floor for blind `9-df` whole-matrix scans.
> - **`N_dev >= 5,000` (`weft-phase` Stage-1 floor):** minimum post-filter directly spaced dyads (`N_dyads,thinned`), matched off-structure controls (`N_ctrl`), and spatially thinned somatic mutations (`N_mut,thinned`) on `DEV`.
> - **`N_donors,eff >= 15` (`weft-phase` Claim A donor floor):** minimum Kish effective donor count on `DEV` required for a somatic signature to gate `G1.A` with a donor-cluster bootstrap CI (signatures with `N_donors,eff < 15` are automatically reported as per-donor descriptive secondary arms).

---

## 1. Per-Dataset Single-Axis Disjoint Splits (Stage 1 Only)

Every Stage-1 dataset is partitioned on **one** axis (nuclear autosome / chromosome identity) into three **strictly disjoint** sets (`DEV ∩ VAL_DEV = DEV ∩ VAULT_FINAL = VAL_DEV ∩ VAULT_FINAL = ∅`). Sex chromosomes (`chrX`, `chrY`) and mitochondrial DNA (`chrM`) are excluded from all Stage-1 splits to avoid ploidy/dosage confounds. **Exact bp shares for every organism are measured directly from the reference FASTA in `CP0` (`Steer 13`).**

| Dataset / Arm | Genome Build (Verify in `CP0`) | Split Axis | `DEV` | `VAL_DEV` | `VAULT_FINAL` (**SEALED**) | Notes |
|---|---|---|---|---|---|---|
| **Human Dyads & Somatic Mutations:** `GSE296340` (preprint-stage HeLa S3 interphase/metaphase chemical map), `GSE36979` (MNase, descriptive comparator), PCAWG + non-PCAWG `SBS17b`/`SBS28` (lifted `hg19 → hg38`, `-minMatch=1.0`) | `hg38` (native to `GSE296340`; verified in `CP0`) | Human autosome (`chr1–chr22`, 22 total) | **11 chroms** *(~51.2% approx; exact share measured at `CP0`)*: `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22` | **6 chroms** *(~25.3% approx; exact at `CP0`)*: `chr4, chr6, chr12, chr14, chr18, chr21` | **5 chroms** *(~23.5% approx; exact at `CP0`)*: `chr2, chr8, chr10, chr16, chr20` | Single-axis chromosome split ONLY (no chrom × cohort split). Per O.J.R. Pass 1 triage #2, this round starts afresh with zero inference from WEFT v1; PCAWG + non-PCAWG mutation calls are pooled onto this single chromosome axis (cohort tracked as covariate/stratum only). `chr22` sits strictly in `DEV` so `CP0` exchangeable nulls never touch `VAL_DEV` or `VAULT_FINAL`. |
| **Mouse ESC Chemical + Same-Cell MNase:** `GSE82127` | `mm10`/`mm9` (native build verified in `CP0`) | Mouse autosome (`chr1–chr19`, 19 total) | **10 chroms** *(exact bp share measured at `CP0`)*: `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19` | **5 chroms** *(exact bp share measured at `CP0`)*: `chr4, chr6, chr12, chr14, chr18` | **4 chroms** *(exact bp share measured at `CP0`)*: `chr2, chr8, chr10, chr16` | Mandatory gating dataset for `G1.0` and `G1.B`. Same chromosome split shared across `GSE82127` chemical and same-cell MNase tracks so real-jitter comparisons stay paired within each split. |
| **Yeast Chemical Dyads:** `GSE36063` | `sacCer3` (verified in `CP0`) | Yeast nuclear chromosome (`chrI–chrXVI`, 16 total) | **8 chroms** *(exact bp share measured at `CP0`; recalled ~44%)*: `chrI, chrIII, chrV, chrVII, chrIX, chrXI, chrXIII, chrXV` | **4 chroms** *(exact bp share measured at `CP0`; recalled ~34%)*: `chrIV, chrVIII, chrXII, chrXVI` | **4 chroms** *(exact bp share measured at `CP0`; recalled ~22%)*: `chrII, chrVI, chrX, chrXIV` | Co-gating dataset iff yeast clears `G0.3` (`N_dyads,thinned >= 5,000` and `N_ctrl >= 5,000`); otherwise dropped cleanly from `G1.B`. `DEV` chromosomes also supply the yeast `CP0` exchangeable null windows. |
| **Prokaryote Null-Calibration Genomes (`CP0` only):** *E. coli* K-12 MG1655, *M. fervidus* DSM 2088 | RefSeq complete genome (verified in `CP0`) | Non-overlapping tiled genomic blocks (`CP0` null only) | `100%` used for `CP0` exchangeable split-half null calibration (`1,000` random disjoint half-splits) | *N/A (`CP0` null only)* | *N/A (`CP0` null only)* | Null-calibration controls only in Stage 1 — no discovery claim gated on prokaryotes in `CP1`. |

### Explicitly Deferred Stage-2 Datasets (Splits NOT Defined Yet)
The following datasets are **deferred to Stage 2 (`CP2`–`CP3`, gated on `CP1` survival)** and will receive explicit locked single-axis splits in this file before any Stage-2 discovery begins:
- `GSE97290` (Chereji yeast chemical map), `GSE99197` (END-seq), `GSE84689`/`GSE85253` (SPO11 DSBs), RID v2.0 (HIV/MLV), stitched-flank L1/Alu, 20-genome / full GTDB prokaryote Tree-of-Life panel (clade-transition blocking; 20-genome panel is strictly descriptive if ever piloted because phylogenetic effective `N_eff ≈ 2–3`), Zoonomia 241-mammal HAL (mandatory AWS spot), NCAP-SELEX (`PRJEB22684`), and Habitat #5 chromatin-model audits (`NuPoP v2`, `DNAcycP2`, `ChromBPNet`, `AlphaGenome`).

---

## 2. Pre-Registered Units of Independence, Spacing, Controls & Permutation (`Steers 7, 11c–d, 12a–b`)

Per `docs/META_PLAN.md` §3.7 Rules 2 & 8 and `docs/DEV_INSIGHTS.md` §3.7 ("Tile the windows; never sample them with overlap"), every Stage-1 arm enforces direct spacing and declares its exact exchangeable unit before `CP0`:

1. **Unified Dyad-Anchored Rule (`GSE36063`, `GSE82127` chem & MNase, `GSE296340`, `GSE36979` — applies identically to `G1.0`, `G1.A(A2)`, and `G1.B`):**
   - **Masking:** Unique mappability (`umap k50 == 1.0` for human/mouse; unique 50-mer self-alignment mask for yeast if UMAP track unavailable, documented in `CP0`) + TRF + RepeatMasker masking enforced in `CP0`.
   - **Primary dyad selection (`GSE296340`):** Primary = **interphase** dyads with positioning score in the top `50%` (median split, native column verified in `CP0`); sensitivity strata = **metaphase** and **shared interphase ∩ metaphase (`±2 bp`)**. Same top-50% score filter applied to `GSE82127` and `GSE36063` before thinning.
   - **Direct greedy score-ranked spacing thinning (`Steer 11c` — NO adjacent-block boundary loophole):** Sort all masked top-50% dyads on each chromosome in descending order of positioning score and greedily accept a dyad iff its center lies at distance **`>= D_min = max(200 bp, L_ACF)`** from every already-accepted dyad (where `L_ACF` is the `CP0` spatial-ACF lag across `40–5,000 bp` where `|ACF| < 0.05`). Because `D_min >= 200 bp > 147 bp`, no two accepted `L = 147` windows can share even a single base. Report exact `N_dyads,thinned` in `CP0` (floor `>= 5,000`).
   - **Off-structure controls & `CP0` contingency (`Steer 11d`):** Primary control pool = `L = 147` windows whose centers lie **`>= 300 bp` from every top-50% called dyad** (sharing zero bases with any primary nucleosome core), thinned directly to **`D_min = max(200 bp, L_ACF)`**, and matched 1:1 to accepted dyads on chromosome, `umap k50 == 1.0`, TRF/RepeatMasker mask, and window composition (`GC%`, `AT%`, distinct 3-mer decile). **`CP0` `G0.3` checks `N_ctrl >= 5,000` explicitly.** If `N_ctrl < 5,000` on any dataset at `CP0`, do **NOT** silently relax or run `G1`: either **(i) drop that dataset** from `G1.B` (if `GSE82127` still clears), OR **(ii) submit a revised control definition** (e.g., midpoint-linker / anti-phase windows centered `>= 74 bp` from nearest top-50% dyad or bottom-10% occupancy troughs) in `docs/audit/HANDOFF_CP0.md` for Claude Fable + O.J.R. sign-off before computing any `G1` statistic.
   - **Resampling & CV unit (macro-blocks):** Group directly spaced dyads and their matched controls into **contiguous genomic macro-blocks of width `max(10 kb, 2 × L_ACF)`** (exact `N_macroblocks` reported in `CP0`). All `G1.0`/`G1.B` permutations (`1,000` reps within chromosome & composition strata), bootstrap `95%` CIs (`1,000` reps), and 5-fold contiguous chromosome-block CV folds resample at the **macro-block** level.

2. **Somatic Mutation Arms (`SBS17b`, `SBS28` — Claim A1 & A2):**
   - **Coordinate handling (`hg19 → hg38`):** Lift over PCAWG/non-PCAWG mutations via UCSC `liftOver` (`hg19ToHg38.over.chain.gz`, `-minMatch=1.0`, exact single-base unique mapping, dropping unmapped/multi-mapped loci and asserting exact reference base match in `hg38.fa`). Keep `GSE296340` dyad coordinates native to `hg38` (never lift over dyads).
   - **Signature assignment & contamination control (`Steer 12b`):** Assign each SNV to signature `S ∈ {SBS17b, SBS28}` iff its per-mutation SigProfiler posterior probability satisfies **`P(S | sample, ctx) >= 0.70` AND `S` is the argmax signature** (from `pcawg/SigProfilier_PCAWG_WGS_probabilities_SBS.csv`; verify non-PCAWG per-mutation table availability in `CP0`, and if absent compute exact Bayes posterior `e_S W_{c,S} / Σ_k e_k W_{c,k}` from the cached SigProfiler sample exposure vector and COSMIC v3 signature matrix). For `SBS28`, run a mandatory **`SBS17b`-contamination control** restricted strictly to `SBS17b`-negative tumours (`SBS17b` exposure `= 0`) and `T[T>G]T` mutations with `P(SBS28) >= 0.70, P(SBS17b) < 0.05`.
   - **Masking & spatial thinning:** Enforce `umap k50 == 1.0` + TRF/RepeatMasker masking, then thin mutations within each donor to minimum spacing **`>= 200 bp`** so flanking `L = 147` windows never overlap.
   - **Independence units & donor gating floor (`Steer 12a`):** Report BOTH `N_mut,thinned` (floor `>= 5,000`) AND Kish effective donor count `N_donors,eff = (Σ_i n_i)² / Σ_i n_i²` (gating floor **`>= 15`** on `DEV`). Any signature with `N_donors,eff < 15` (expected for `SBS28`, genome-wide Kish `N_eff ≈ 4.9`) is automatically reported as a **per-donor descriptive secondary arm** (plus `SBS17b`-negative control) and does not gate Claim (A).
   - **Null & uncertainty:** For **A1** (sequence-only re-measurement), donor-blocked permutations against trinucleotide-matched local control bases (`±500 bp`, `>= 200 bp` from mutation); for **A2** (chemical-dyad overlay `r(d) = O(d)/E(d)` on the exact same `D_min = max(200 bp, L_ACF)` directly spaced `GSE296340` dyads), **`1,000` macro-block dyad-shift permutations** (uniform random shift `δ ∈ [250, 500] bp` per 10-kb macro-block within chromosome, preserving exact donor clustering and 96-trinucleotide composition) plus **`1,000` donor-cluster bootstraps** for `95%` CIs on `A_rot` and `Δ_nb`.

3. **`CP0` Exchangeable Real-Genome Null Panel (Human `chr22`, Yeast `DEV`, *E. coli*, *M. fervidus*):**
   - **Independence unit:** Strictly non-overlapping tiled windows (`stride = max(200 bp, L_ACF)`), randomly split into two disjoint exchangeable halves across `1,000` replicates per genome × `N` tier (`N ∈ {10^3, 5×10^3, 10^4}` windows, capped by available non-overlapping tiles).

---

## 3. Split Registry & SHA256 Checksums
*(Populate exact manifests, measured FASTA bp shares, verified post-filter independent-unit counts, and SHA256 hashes at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Dataset | Split | Role | Manifest Path | Measured FASTA % | `N_dyads,thinned` / `N_ctrl` / `N_mut,thinned` (`N_donors,eff`) | Rule / Seed | SHA256 | Seal Status |
|---|---|---|---|---:|---:|---|---|---|
| Human (`GSE296340`, `GSE36979`, `SBS17b`/`SBS28`) | `DEV` | `CP0`–`CP1` calibration & smoke | *(TBD at CP0)* | `TBD` | — | 11 autosomes (`chr1,3,5,7,9,11,13,15,17,19,22`) | `TBD` | `LOCKED (Pre-CP0)` |
| Human | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | `TBD` | — | 6 autosomes (`chr4,6,12,14,18,21`) | `TBD` | `LOCKED (CP1+)` |
| Human | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | `TBD` | — | 5 autosomes (`chr2,8,10,16,20`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |
| Mouse (`GSE82127` chem + MNase) | `DEV` | `CP0`–`CP1` mandatory smoke & Claim (B) | *(TBD at CP0)* | `TBD` | — | 10 autosomes (`chr1,3,5,7,9,11,13,15,17,19`) | `TBD` | `LOCKED (Pre-CP0)` |
| Mouse | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | `TBD` | — | 5 autosomes (`chr4,6,12,14,18`) | `TBD` | `LOCKED (CP1+)` |
| Mouse | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | `TBD` | — | 4 autosomes (`chr2,8,10,16`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |
| Yeast (`GSE36063`) | `DEV` | `CP0` nulls + conditional `CP1` control/Claim (B) | *(TBD at CP0)* | `TBD` | — | 8 chroms (`chrI,III,V,VII,IX,XI,XIII,XV`) | `TBD` | `LOCKED (Pre-CP0)` |
| Yeast | `VAL_DEV` | `CP1`–`CP3` internal replication | *(TBD at CP0)* | `TBD` | — | 4 chroms (`chrIV,VIII,XII,XVI`) | `TBD` | `LOCKED (CP1+)` |
| Yeast | `VAULT_FINAL` | Single-shot post-`CP3` confirmation | *(TBD at CP0)* | `TBD` | — | 4 chroms (`chrII,VI,X,XIV`) | `TBD` | **`SEALED (POST-CP3 ONLY)`** |

---

## 4. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
