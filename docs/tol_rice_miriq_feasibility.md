# Stage-0 Feasibility & Denominator Inventory: Rice MNU (`MiRiQ` / `PRJDB13293`)

> **Verdict:** **`STOP_AT_INVENTORY`** (under Astra's ordered decision table in [genomics_synthesis.md](../genomics_synthesis.md) §2 and [RECOMMENDATIONS.md](mega_investigation/RECOMMENDATIONS.md) §4.1).
> **Regenerating Script:** [stage0_rice_miriq_inventory.py](../investigations/tree_of_life/stage0_rice_miriq_inventory.py) (1 thread, metadata/HTTP/small-slice inspection only, zero multi-GB downloads, zero `10.3 bp` phase calculations, `DEV`-only parser guard `chr01, chr04, chr07, chr10` enforced as the first statement in every variant loop).
> **Machine-Readable Artifact:** [tol_stage0_rice_miriq.json](../results/tol_stage0_rice_miriq.json).

---

## Executive Decision Matrix (Astra's Ordered 3-Question Gate)

| Order | Question | Gate Verdict | Hard Evidence Summary (`results/tol_stage0_rice_miriq.json`) |
|---|---|---|---|
| **Q1** | **Is a site-level study possible?** | **PASS (with schema & nesting caveats)** | Bulk site-level exports exist: `16` gzipped GFF3 files (`320.70 MB`) on `miriqfiles.agr.kyushu-u.ac.jp/local/` (plus tabix-indexed versioned GFF3s under `/jbrowse2/data{0.0..3.0}/`) and an independent third-party `PED` re-calling on **Zenodo `13373529`** (`mnu.zip`, `30.96 MB`). Exact `IRGSP-1.0` (`GCA_001433935.1`, `373,245,519 bp`) coordinates and stable `NIM` plant IDs are present. **Caveats:** Official GFF3s lack genomic-strand `REF`/`ALT` columns (HGVS strings are transcript-strand-oriented and rows are inflated `1.19–3.76×`); all 4 MiRiQ releases (`266 -> 721 -> 1,154 -> ~1,354` plants) are **ONE nested cumulative BioProject (`PRJDB13293`)** mixing `M1` leaves (`NIM 1–496`) with bulked `M2` pools (`NIM 497–1383`) and `4` sequencing instruments. |
| **Q2** | **At which bases could a variant have been called (the denominator)?** | **HARD FAIL (stops track)** | **Zero** per-line callable `G:C` bases, gVCFs, callable BEDs, BAM/CRAMs, or depth tracks exist anywhere in MiRiQ, JBrowse2, Zenodo `13373529`, `PRJDB13293`, or PMC supplements; both official GFF3s and Zenodo `mnu.zip` are **positives-only lists**. Rebuilding denominators from raw `PRJDB13293` FASTQs requires **`803.03 GB`** (`DRA014011` alone, `53.5×` local `15 GB` ceiling), **`3,324.38 GB`** (`MiRiQ 1.0`, `221.6×`), or **`6,846.04 GB`** (full `PRJDB13293`, `456.4×`). **Singleton censoring is confirmed both in Methods and empirically:** `0` positions with `>= 2` samples across all 4 releases on `DEV` high+moderate tracks, with **`8.22%` (`88/1,071`)** high-impact and **`8.40%` (`1,245/14,817`)** moderate-impact `MiRiQ 0.0` `DEV` sites vanishing among retained `NIM`s by `MiRiQ 3.0`. **Case-only `G:C` fallback is disqualified:** `G:C->T:A/C:G` is only **`2.40%–2.66%`** of `DEV` moderate SNVs across `MiRiQ 0.0–3.0` with **`28.01–43.94` lower median `QUAL`** (`MiRiQ 1.0–3.0`, `p = 9.87 × 10^-7` to `7.89 × 10^-20`) and **`24.8%–37.3%`** predicted false-positive contamination from the `1.3%` overall `QV > 80` FP rate. |
| **Q3** | **Physical MNase reference & conditional Stage-0 split** | **CONDITIONAL PASS (tissue & build caveats)** | `GSE53027` (`PMC4031139`, Wu et al. 2014) processed files (`240.77 MB`, `200 OK`) are on **`TIGR5` (build mismatch vs `IRGSP-1.0`)**, and raw `36 bp` PE FASTQs total `18.00 GB` (`> 15 GB` local limit). Newer **`GSE155267`** (`PMC7658359`, Du et al. 2020) maps WT Nipponbare seedling PE MNase-seq to **`MSU7` (coordinate-identical to `IRGSP-1.0`)** with `7.44 GB` raw PE FASTQs (`56.54 M` pairs, fits locally; processed bigWigs are `10 bp`-binned). No rice `SAM-seq` exists. All public rice MNase-seq maps profile vegetative seedlings/shoots rather than fertilized egg cells (`18 h` post-anthesis). Because Q2 fails hard, the balanced `IRGSP-1.0` split is documented strictly as **STANDBY / NOT REGISTERED**. |

---

## 1. Question 1 — Is a Site-Level Study Possible?

### 1.1 Live Portal, Bulk File Exports, and Third-Party Re-Calling
- **Official MiRiQ Portal (`https://miriq.agr.kyushu-u.ac.jp/`, HTTP `200`, `468 B` React/Vite SPA):** The frontend bundle (`assets/index-Bxs1qLFE.js`) exposes a live bulk download table (`https://miriqfiles.agr.kyushu-u.ac.jp/local/`, advertised `"Transfer rate is limited to a maximum of 40 kB/s"`, burst-measured `114.0 KiB/s` on a `256 KiB` Range read) and a JBrowse2 instance (`/jbrowse2/`, burst-measured `131.8 KiB/s`) serving four cumulative releases (`MiRiQ 0.0`, `1.0`, `2.0`, and default `MiRiQ 3.0`).
- **Official bulk files (`16` gzipped GFF3s, all HTTP `200`, total `320.70 MB` compressed):** Split by gene model (`MSU`, `RAP`), variant class (`pm`, `indel`), and SnpEff impact (`high`, `moderate`, `low`, `modifier`). The bulk noncoding/flanking point-mutation files are `RAP_pmmodifier.gff.gz` (`165.03 MB` in `MiRiQ 3.0`; `111.08 MB` in `MiRiQ 1.0`; `40.68 MB` in `MiRiQ 0.0`) and `MSU_pmmodifier.gff.gz` (`120.09 MB` in `MiRiQ 3.0`).
- **Third-party bulk export discovered — Zenodo `13373529` (`doi:10.5281/zenodo.13373529`, Akio Miyao, 2024-08-26):** `mnu.zip` (`30.96 MB`, `md5:d4871338de841f95a332ca772bb06d91`) contains per-chromosome tab-delimited SNP calls (`mnu_chr1.txt` .. `mnu_chr12.txt`) generated with **PED (Polymorphic Edge Detection)** from the Kyushu `NIM001..NIM750` WGS reads against `IRGSP-1.0`. Streaming the first `128 KiB` of `mnu_chr1.txt` (`DEV` `chr1`, `5,188` rows) confirms explicit genomic `+`-strand `REF`/`ALT`, genotype (`0/1` and `1/1`), allele frequency (`0.303–1.000`, median `0.464`), read depth (`5–60`, median `19`), stable `NIM` IDs (`647` unique `NIM001..NIM750`), and `84.70%` unannotated noncoding (`-`) calls.

### 1.2 Reference Build, Strand Convention, and Filter Contradictions (Verified on `DEV` `chr01`)
- **Exact `IRGSP-1.0` build parity:** `/jbrowse2/IRGSP-1.0_genome.fasta.fai` defines `12` nuclear chromosomes (`chr01`–`chr12`, total `373,245,519 bp`) matching Ensembl Plants `IRGSP-1.0` (`GCA_001433935.1`) identically on every chromosome (`fai_matches_ensembl_irgsp1_exact = true`).
- **GFF3 strand & duplication trap:** Official MiRiQ `.gff.gz` files contain `.` in column 7 (`strand`) and have **no explicit genomic `REF`/`ALT` columns**. Alleles appear only inside SnpEff HGVS strings in column 9 (`Note=NIMxxx:...`), which are **transcript-strand-oriented** on genic/upstream/downstream annotations and genomic-`+`-strand-oriented on `intergenic_region` rows. Direct byte-range lookups against `IRGSP-1.0_genome.fasta` on `DEV` `chr01` prove this:
  - `chr01:1847` (`FASTA = C`, `NIM383`): `OS01G0100100` (`+`) reports `c.-1602C>T`, `EPlOSAG00000002326` (`-`) reports `n.*784G>A` (reverse-complemented), and `intergenic_region` reports `n.1847C>T`.
  - `chr01:2161` (`FASTA = A`, `NIM072`): `OS01G0100100` (`+`) reports `c.-1288A>T`, whereas `EPlOSAG00000002326` (`-`) reports `n.*470T>A`.
  - `chr01:10188` (`FASTA = g`, lowercase soft-masked repeat, `NIM1056`): proves RepeatMasked **SNVs** are retained in MiRiQ (`PMC9288566` RepeatMask-filtered InDels only).
  - Multi-annotation duplication inflates row counts `1.19–1.21×` in `RAP_pmhigh`/`RAP_pmmoderate` and **`3.758×`** (`357` rows for `95` unique sites) in the `DEV` `chr01` `RAP_pmmodifier.gff.gz` slice. *(By contrast, `/api/search/stock` returns explicit `ref` and `alt` fields, but is a web query endpoint rather than a bulk dump.)*
- **Portal vs. Methods filter contradiction:** The live MiRiQ `/info` page states *"No quality-score-based filtering was applied to retain as many variants as possible"*, contradicting `PMC9288566` (`QV > 80` filter). Empirical inspection of `DEV` records proves **`QUAL >= 80.0` IS strictly enforced across all four releases**: `0` sites with `QUAL < 80.0` out of `4,350` `MiRiQ 3.0` `DEV` high-impact sites (min `80.75`), `63,551` `DEV` moderate sites (min `80.03`), and `95` `DEV` `chr01` modifier sites (min `82.76`).

### 1.3 Plant-ID Reconciliation, Cumulative Nesting, and Batch / Generation Heterogeneity
All MiRiQ releases belong to **one single BioProject (`PRJDB13293` / `DRP010678`, `1,368` runs, `NIM 1..1383` with `15` gaps in `1..24`)** composed of four disjoint DDBJ Sequence Read Archive submissions (`0` pairwise `NIM` overlap across all 6 submission pairs):

| DRA Submission | Public Date | Runs (`NIM` Range) | Sequencing Instruments | ENA Sample Title Pattern | Raw FASTQ Size (Decimal GB / Binary GiB) | Ratio to `15 GB` Local Limit | Raw Depth (Min / Med / Max) |
|---|---|---|---|---|---|---|---|
| `DRA014011` (`PMC9288566` / `MiRiQ 0.0`) | `2023-10-22` | `266` (`NIM 1..281`) | HiSeq X Ten (`167`), NovaSeq 6000 (`70`), HiSeq 2500 (`29`) | `M1` (`266`) | **`803.03 GB`** (`747.88 GiB`) | **`53.5×`** | `13.91× / 21.35× / 51.15×` |
| `DRA016274` (added for `PMC10799713` / `MiRiQ 1.0`) | `2023-10-22` | `469` (`NIM 282..750`) | NovaSeq 6000 (`405`), DNBSEQ-T7 (`50`), HiSeq X Ten (`14`) | `M1` (`469`)* | **`2,521.36 GB`** (`2,348.20 GiB`) | **`168.1×`** | `16.46× / 38.05× / 82.23×` |
| `DRA018099` (added for `MiRiQ 2.0`) | `2025-06-02` | `433` (`NIM 751..1183`) | NovaSeq 6000 (`267`), HiSeq X Ten (`96`), DNBSEQ-T7 (`70`) | `M2` (`416`), `M1` (`17`) | **`2,713.09 GB`** (`2,526.76 GiB`) | **`180.9×`** | `16.11× / 34.17× / 54.58×` |
| `DRA023359` (added for `MiRiQ 3.0`) | `2026-10-16` | `200` (`NIM 1184..1383`) | NovaSeq 6000 (`200`) | `M2` (`200`) | **`808.56 GB`** (`753.03 GiB`) | **`53.9×`** | `17.21× / 21.06× / 51.67×` |
| **Combined `MiRiQ 1.0` (`DRA014011`+`016274`)** | — | **`735`** (`721` in MiRiQ 1.0) | 4 platforms | Mixed `M1` + bulked `M2`* | **`3,324.38 GB`** (`3,096.07 GiB`) | **`221.6×`** | — |
| **Total `PRJDB13293` (`MiRiQ 3.0`)** | — | **`1,368`** (`1,343` on `DEV`) | 4 platforms | Mixed `M1` + `M2` | **`6,846.04 GB`** (`6,375.87 GiB`) | **`456.4×`** | `15.516 Tb` total bases |

*\*Metadata discrepancy caught:* Although `DRA016274` ENA sample titles label all `469` runs (`NIM 282..750`) as *"M1 plant"*, `PMC10799713` Methods explicitly states (`mentions_m2_bulk_nim_497_750 = true`): *"Total genomic DNA was extracted from leaf samples of the M1 plants (plant ID NIM 1~496) and the bulked M2 plants (NIM 497~750, n = 6–10 for each line)."*

- **Direct `DEV` plant-ID nesting (`RAP_pmhigh` + `RAP_pmmoderate` union on `chr01, chr04, chr07, chr10`):**
  - `MiRiQ 0.0 -> 1.0`: `250 / 252` (`99.21%`) of `MiRiQ 0.0` `NIM`s are retained inside `MiRiQ 1.0` (`NIM70`, `NIM104` dropped; `469` added, total `719` `NIM`s observed on `DEV`).
  - `MiRiQ 1.0 -> 2.0`: `719 / 719` (`100.0%`) retained (`0` dropped; `428` added, total `1,147`).
  - `MiRiQ 2.0 -> 3.0`: `1,147 / 1,147` (`100.0%`) retained (`0` dropped; `196` added, total `1,343`).
  - **Conclusion:** The `266`-plant (`PMC9288566`) and `721`-plant (`PMC10799713`) publications — plus `MiRiQ 2.0`/`3.0` — are strictly **one cumulative nested resource**, not independent replications, and sequencing batch / platform / `M1`-vs-`M2` status is omitted from the MiRiQ GFF3s.

---

## 2. Question 2 — At Which Bases Could a Variant Have Been Called (The Denominator)?

### 2.1 Absence of Any Callable-Site Denominator (**HARD FAIL**)
- **Zero callable tracks exist publicly:** Exhaustive inspection of all four JBrowse2 `config.json` files (`MiRiQ 0.0`, `1.0`, `2.0`, `3.0`: `18–20` tracks each, **100% `Gff3TabixAdapter`**, `has_bam_cram_bigwig_vcf_or_bed = false`), negative HTTP HEAD probes on `miriqfiles.agr.kyushu-u.ac.jp/local/` (`403` directory index; `404` on `NIM001.bam`, `vcf.tar.gz`, `callable.bed.gz`), Zenodo `13373529` (`mnu.zip` only, `has_callable_denominator_files = false`), `PRJDB13293`, and `PMC9288566`/`PMC10799713` confirms **zero per-line callable `G:C` intervals, gVCFs, callable BEDs, depth bigWigs, or BAM/CRAM alignments are distributed**.
- `PMC9288566` and `PMC10799713` provide only cohort-wide scalar averages (`14.9×` / `95.3%` breadth at `DP >= 4` for `266` plants; `24.5×` / `98.0%` breadth for `721` plants), whereas per-plant raw coverage spans **`13.91×` to `82.23×`** across `4` sequencing instruments and `2` library prep kits (`TruSeq Nano`, `NEBNext Ultra II FS`). Under Astra's rule (*"No mutation-rate analysis from a positives-only list"*), local variation in coverage, mappability, GC bias, and calling depth cannot be controlled without per-line callable intervals.
- Reconstructing per-line callable `G:C` bases from raw `PRJDB13293` FASTQs requires `803.03 GB` (`DRA014011`) to `6,846.04 GB` (full `PRJDB13293`) — **`53.5×` to `456.4×` above the `15 GB` local scratch threshold**.

### 2.2 Noncoding Inclusion & Confirmed Recurrence Pre-Filtering (Singleton-Censoring Trap)
- **Noncoding sites ARE included:** The `DEV` `chr01` `256 KiB` slice of `data3.0/RAP_pmmodifier.gff.gz` confirms `upstream_gene_variant` (`155`), `downstream_gene_variant` (`135`), `intron_variant` (`32`), and `intergenic_region` (`15`) calls (`has_intergenic_and_intronic = true`), consistent with `PMC9288566` (`22.6%` intergenic, `33.3%`/`33.5%` upstream/downstream, `4.1%` exonic) and Zenodo `mnu_chr1.txt` (`84.70%` noncoding `-`).
- **Recurrence pre-filtering (singleton censoring) is confirmed BOTH by Methods and empirically:**
  - `PMC9288566` Methods explicitly states (`mentions_unique_heterozygous_single_plant = true`, `mentions_all_homozygous_removed = true`): *"Unique heterozygous variants present only in a single plant were defined as positive variants based on GATK joint genotyping for variant calls of multiple samples... All homozygous mutations were removed."*
  - Live MiRiQ `/info` confirms: *"Sites where the same variant occurred in multiple M1 plants were excluded."*
  - **Hard `DEV` empirical proof:** Across all four MiRiQ releases, **`dev_positions_with_ge2_samples = 0`** (`dev_max_samples_per_position = 1`) on every single audited `DEV` track (`1,071` to `4,350` high-impact sites; `14,817` to `63,551` moderate-impact sites).
  - **Direct empirical measurement of singleton-censoring attrition across cumulative releases (`DEV` chromosomes `chr01, chr04, chr07, chr10`, restricted to retained `NIM` plants):**

| Release Transition | Retained `NIM` Overlap | `DEV` `RAP_pmhigh` Lost in Retained `NIM`s (`QUAL >= 120`) | `DEV` `RAP_pmmoderate` Lost in Retained `NIM`s (`QUAL >= 120`) |
|---|---|---|---|
| `MiRiQ 0.0 -> 1.0` | `250 / 252` (`99.21%`) | `39 / 1,071` (**`3.64%`**; `21` with `QUAL >= 120`) | `583 / 14,817` (**`3.93%`**; `234` with `QUAL >= 120`) |
| `MiRiQ 1.0 -> 2.0` | `719 / 719` (`100.0%`) | `107 / 2,939` (**`3.64%`**; `68` with `QUAL >= 120`) | `1,618 / 42,329` (**`3.82%`**; `1,154` with `QUAL >= 120`) |
| `MiRiQ 2.0 -> 3.0` | `1,147 / 1,147` (`100.0%`) | `26 / 3,924` (**`0.66%`**; `10` with `QUAL >= 120`) | `565 / 57,090` (**`0.99%`**; `268` with `QUAL >= 120`) |
| **`MiRiQ 0.0 -> 3.0`** | **`250 / 252` (`99.21%`)** | **`88 / 1,071` (`8.22%`; `46` with `QUAL >= 120`)** | **`1,245 / 14,817` (`8.40%`; `625` with `QUAL >= 120`)** |

  Because GATK `GenotypeGVCFs` was re-run jointly at each release expansion, roughly half of the `8.22%–8.40%` attrition in retained `MiRiQ 0.0` plants occurs at high-confidence sites (`QUAL >= 120`, well above the `80.0` threshold), directly manifesting Astra's singleton-censoring trap (`p_s * prod_{r!=s}(1 - p_r)`), which preferentially deletes mutational hotspots as cohort size increases.
- **Zenodo `13373529` (`PED`) does NOT rescue recurrence or the denominator:** While `mnu_chr1.txt` retains `54 / 4,833` (`1.12%`) multi-sample positions and `311 / 5,188` (`6.00%`) homozygous `1/1` calls on `DEV` `chr1`, `252 / 409` (`61.6%`) of rows at recurrent positions are `1/1` homozygous and `283 / 409` (`69.2%`) are `T>C` (`253 / 311 = 81.4%` of all `1/1` calls are `T>C` vs `0` `A>G` `1/1` calls) — diagnostic of standing Nipponbare reference/mismapping artifacts rather than clean MNU recurrence — and Zenodo still supplies zero callable-base denominator.

### 2.3 Evaluation of the Case-Only Substitution-Class Fallback at Called `G:C` Sites (**DISQUALIFIED**)
Astra's table permits a separate case-only comparison of substitution classes at called `G:C` sites *only* if error filters are comparable, minority-class counts are sufficient, and classes do not differ mainly in call quality. Our `DEV` audit of `RAP_pmmoderate.gff.gz` **disqualifies this fallback on both count/FP-contamination and call-quality grounds**:

| MiRiQ Release (`DEV` `RAP_pmmoderate`) | `G:C->A:T` Count (%) | `G:C->A:T` Median `QUAL` | `G:C->T:A/C:G` Count (%) | `G:C->T:A/C:G` Median `QUAL` | Median `QUAL` Gap | Two-Sided Mann-Whitney `U` (`z`, `p`) |
|---|---|---|---|---|---|---|
| `MiRiQ 0.0` (`n = 14,817`) | `13,733` (`92.68%`) | `201.75` | `358` (`2.42%`) | `191.05` | `+10.70` | `z = 1.64`, `p = 0.101` |
| `MiRiQ 1.0` (`n = 42,329`) | `39,169` (`92.54%`) | `271.52` | `1,014` (`2.40%`) | `243.51` | **`+28.01`** | **`z = 4.89`, `p = 9.87 × 10^-7`** |
| `MiRiQ 2.0` (`n = 57,090`) | `52,451` (`91.87%`) | `267.43` | `1,520` (`2.66%`) | `223.49` | **`+43.94`** | **`z = 9.11`, `p = 7.89 × 10^-20`** |
| `MiRiQ 3.0` (`n = 63,551`) | `58,391` (`91.88%`) | `254.75` | `1,663` (`2.62%`) | `218.78` | **`+35.97`** | **`z = 8.22`, `p = 2.06 × 10^-16`** |

1. **Tiny `G:C` minority class:** Although `~8%` of all MiRiQ SNVs are non-`G:C->A:T`, `4.90%–5.50%` across `MiRiQ 0.0–3.0` (`5.07%–5.50%` in `MiRiQ 1.0–3.0`) occur at **`A:T` sites**, leaving **only `2.40%–2.66%`** across `MiRiQ 0.0–3.0` (`1,014–1,663` `DEV` moderate sites in `MiRiQ 1.0–3.0`; `3.68%–3.83%` on `DEV` high-impact across `MiRiQ 0.0–3.0`) as non-transition calls at `G:C` sites (`G:C->T:A` + `G:C->C:G`).
2. **Severe call-quality disparity (`p <= 9.87 × 10^-7` in `MiRiQ 1.0–3.0`):** `G:C->T:A/C:G` calls sit `28.0–43.9` `QUAL` points below `G:C->A:T` calls (`p = 2.06 × 10^-16` in `MiRiQ 3.0`), reflecting enrichment for marginal sequencing/mapping errors.
3. **False-positive contamination math:** `PMC9288566` Sanger validation measured `98.7%` TP (`1.3%` overall FP) at `QV > 80`. If `50%` to `75%` of those `1.3%` overall FPs fall in the `2.62%` `G:C` transversion class (`MiRiQ 3.0`), **`24.8%` to `37.3%`** of the entire `G:C->T:A/C:G` control class consists of false positives. Per Astra's rule (*"Drop it if the classes differ mainly in call quality"*), the case-only fallback is cleanly rejected.

---

## 3. Question 3 — Physical MNase Reference & Conditional Standby Split Design

### 3.1 Rice Nipponbare MNase-seq and SAM-seq Reference Audit

| Resource (Paper / BioProject) | Tissue & Cultivar | Build Parity vs `IRGSP-1.0` | Processed Files (HTTP `200`) | Raw FASTQ Size (ENA) | Suitability for `10.3 bp` Rotational Anchoring |
|---|---|---|---|---|---|
| **`GSE53027`** (Wu et al. 2014, `PMC4031139`, `PRJNA230696`) | 2-week seedling leaf (`Nipponbare`) | **MISMATCH (`TIGR5`)** in processed files (`36 bp` MAQ alignments) | `3` files (`240.77 MB` total: `142.00 MB` SE GFF + `49.38 MB` × 2 peak BEDs) | `19.15 GB` total (`18.00 GB` PE across 6 runs + `1.15 GB` SE) — **`> 15 GB` local limit** | Processed files unusable on `IRGSP-1.0` without coordinate remap; raw `36 bp` PE remap exceeds `15 GB` local ceiling. |
| **`GSE155267`** (Du et al. 2020, `PMC7658359`, `PRJNA649224`) | Seedling (`Nipponbare` WT + `oschz1`) | **EXACT PARITY (`MSU7` = `IRGSP-1.0` pseudomolecules)** | `4` files (`453.77 MB`: `GSM4698303/04` RPKM bigWigs `136.60 + 99.59 MB`, `107.77 MB` wig, `109.80 MB` peaks) | **`7.44 GB`** (`6.92 GiB`) for WT `Nipponbare` PE (`SRR12339295/96`, `56,538,383` PE reads) — **fits `< 15 GB` locally** | **Best available physical reference** if raw WT PE reads are remapped for exact fragment midpoints (processed bigWigs use DeepTools `binsize = 10 bp`, too coarse for `10.3 bp` rotational dyads). |
| **`SRP102413`** (Zhang et al. 2018, `PMC5787291`, `PRJNA380239`) | 5-week shoot (`Nipponbare`, ctrl vs `-Pi`) | Raw only (no GEO processed tracks) | None | `13.89 GB` control SE MNase-seq (`SRR5371700/01`) | **Single-end reads only** — cannot compute exact paired-end fragment midpoints. |
| **`GSE196604`** (2023, `PRJNA805789`) | Seedlings (`Nipponbare`, `93-11`) | `MSU7.0` | `2` WT files (`2.86 MB` BED + `84.39 MB` bigWig) | — | **MH-seq** (open-chromatin accessibility covariate only, not core nucleosome dyads). |
| **Rice `SAM-seq`** | — | — | None | None | **Absent:** EuropePMC search (`3` review/unrelated hits) confirms **no published Nipponbare `SAM-seq` map exists**. |

- **Binding Tissue Caveat:** Every public Nipponbare MNase-seq dataset profiles **vegetative seedling leaf/shoot chromatin**, whereas MiRiQ MNU lesions occur in **single fertilized egg cells (`~18 h` post-anthesis)** (further filtered by `M1 -> M2` gametophytic/embryonic transmission in `NIM 497–1383`). Even a build-matched `GSE155267` dyad map could only test physical consistency at constitutive/tissue-invariant nucleosome arrays, never prove fertilized-egg rotational chromatin geometry.

### 3.2 Final Verdict & Conditional Standby Split Design
- **Binding Stage-0 Verdict:** **`STOP_AT_INVENTORY`**. Do **NOT** advance `Rice MiRiQ` to Stage-1 registration or open `VAL_DEV` / `VAULT_FINAL`. Without per-line callable `G:C` denominators and with strict singleton pre-filtering (`8.22%–8.40%` empirical attrition on retained `MiRiQ 0.0` lines) plus a disqualified case-only fallback (`2.62%` minority class, `p = 2.06 × 10^-16` `QUAL` deficit), processed `MiRiQ` / `Zenodo 13373529` exports cannot support a calibrated mutation-rate or rotational-phase study.
- **Conditional AWS Spot Rescue Path (ONLY if Maize Mu fails AND O.J.R. authorizes paid raw-WGS compute):** Stream a single homogeneous `M1` Illumina batch from `DRA014011` (e.g., the `167` `HiSeq X Ten` `M1` lines out of `266` runs / `803.03 GB` total; never mixing `M2` pools or `DNBSEQ-T7`), generate per-line `mosdepth`/gVCF callable `G:C` BEDs plus unfiltered heterozygous calls with parental-consensus (non-singleton) subtraction, and anchor physical checks to remapped WT PE `GSE155267` (`7.44 GB`).
- **Standby Single-Axis `IRGSP-1.0` Split (`STANDBY_ONLY_NOT_REGISTERED`):** Preserves the exact 3-way modulo-3 chromosome split from `W5.1a` / `genomics_03` / `genomics_05` so no future rice track cross-leaks splits (organellar `Mt`/`Pt` and unplaced scaffolds excluded):

| Partition (`STANDBY ONLY`) | `IRGSP-1.0` Chromosomes | Chromosome Count | Nuclear Length (`bp`) | Length (`Mb`) | Genome Share |
|---|---|---|---|---|---|
| **`DEV`** | `chr01, chr04, chr07, chr10` | `4` | `131,678,525` | `131.68` | `35.28%` |
| **`VAL_DEV` (SEALED)** | `chr02, chr05, chr08, chr11` | `4` | `123,359,812` | `123.36` | `33.05%` |
| **`VAULT_FINAL` (SEALED)** | `chr03, chr06, chr09, chr12` | `4` | `118,207,182` | `118.21` | `31.67%` |
| **Total (`IRGSP-1.0` nuclear)** | `chr01`–`chr12` | **`12`** | **`373,245,519`** | **`373.25`** | **`100.00%`** |
