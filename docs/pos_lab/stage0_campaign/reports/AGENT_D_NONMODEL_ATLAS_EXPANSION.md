# Agent D (`nonmodel-atlas`) — Stage 0 Forensic Report: Non-Model Eukaryotic Atlas Expansion, *Tetrahymena* Circularity Audit, and Deduplicated `30–60+` Map-Free Inventory

> **STAGE 0 COMPLIANCE DECLARATION:** Pure metadata, API-header, and provenance audit ONLY. Zero biological TSS-linked positioning outcomes computed; zero evolutionary agreement statistics examined; zero models fitted; zero `VAL_DEV`/`VAULT_FINAL`/spent vaults read; zero exposed genomes reclassified as fresh; zero bulk biological downloads executed; zero tracked repository files outside Agent D's three exclusive deliverables touched.

**Exclusive Deliverables Produced:**
1. [`docs/pos_lab/stage0_campaign/reports/AGENT_D_NONMODEL_ATLAS_EXPANSION.md`](AGENT_D_NONMODEL_ATLAS_EXPANSION.md) *(this report)*
2. [`docs/pos_lab/stage0_campaign/raw_inventories/agent_d_species.tsv`](../raw_inventories/agent_d_species.tsv) — **`103` atomic deduplicated eukaryotic species rows** (`1` row = `1` unique NCBI taxid; exact `24` tab-separated columns verified on all `104` lines)
3. [`docs/pos_lab/stage0_campaign/raw_inventories/agent_d_pairs.tsv`](../raw_inventories/agent_d_pairs.tsv) — **`15` evolutionary and mechanistic contrast rows** (exact `17` tab-separated columns verified on all `16` lines)

---

## Executive Summary & Headline Stage 0 Verdicts

Live queries against Zenodo REST API (`14048241`), ENA Portal API (`filereport` & `read_run` searches), NCBI GEO SOFT headers, NCBI PMC XML (`PMC11754650`, `PMC5754203`), EPDnew FTP HTTP HEADs, YeasTSS, and the live TSSHub `/api/species` endpoint establish five decisive Stage 0 findings:

1. ***Tetrahymena thermophila* (`PMC11754650` / Zenodo `14048241`) Circularity Proven & Clean Salvage Path Verified:** The published `Tetrahymena_Genome_annotation_V2024_TSSanno.gff3` on Zenodo `14048241` is **circularly contaminated** by a Random Forest trained on **MNase-seq well-positioned nucleosomes, H3K4me3, H2A.Z, and 6mA** plus ATAC-seq NFR peaks (`eTSS`/`pTSS`), and edge-shifts Cap-seq clusters by gene orientation. Furthermore, `PRJNA1048844` contains **only `n = 1` Cap-seq run** (`SRR30503809`, `4.791 GB` PE) and **zero standalone MNase-seq runs** (only `2` native ChIP inputs). **Salvage:** Call pure chromatin-free 5'-tag clusters directly from raw `SRR30503809` aligned to `Tetrahymena_Genome_V2024.fasta` (`180` non-rDNA + `1` rDNA = `181` complete MAC chromosomes, `103.34 Mb`, mean 5'-UTR `192.54 bp`, NCBI Translation Table 6), and pair with **independent multi-replicate PE MNase-seq** (`GSE64061` *in vivo* + *in vitro* + naked gDNA, `GSE77660`, `GSE94421`). Local `/home/oliver/data/weft_shared/exploratory_atlas/tetrahymena/` contains only Soo 2021 ribozyme CSVs (`0%` prior chromatin/TSS exposure -> `FRESH_75_25_ELIGIBLE`).
2. **Six Fresh / Lock-Compatible Non-Model Physical Calibration Joins Verified Outside Standard Models:**
   - ***Tetrahymena thermophila*** (Alveolata/Ciliophora, `23% GC`, `FRESH_75_25_ELIGIBLE`, includes *in vivo* vs *in vitro* contrast `GSE64061`)
   - ***Paramecium tetraurelia*** (Alveolata/Ciliophora, `28% GC`, exact `5` `5pCap` runs `ERR1827414`–`418` in `PRJEB19343` + `PRJEB39679` vegetative PE MNase w/ `2` naked-DNA controls; strictly bound to `Exp B` locked WGD1 partition `4e21542c...`)
   - ***Plasmodium falciparum* 3D7** (Alveolata/Apicomplexa, `19.4% GC` extreme test; live ENA audit corrects `PRJEB11803` [1-run WGS stub] -> actual Adjalley 2016 CAGE `PRJNA284257`/`GSE68982` + `GSE103036` + `ERP001570`, paired with Kensche PE MNase `PRJNA276079` `118.347 GB` + `GSE228947`, respecting Tier 1 #4 `3D7 v3` `75/25` split)
   - ***Toxoplasma gondii* ME49/RH** (Alveolata/Apicomplexa, `~52% GC`, `~800 nt` median 5'-UTR; `GSE159515`/`PRJNA670025` Markus 2021 RAMPAGE + `PRJNA342418` `4` PE MNase inputs `35.655 GB`; forensically excludes `GSE136060` [ChIP-only] & `PRJNA1330822` [CUT&RUN mis-tagged as `MNase-Seq`])
   - ***Neurospora crassa*** (Fungi/Pezizomycotina, `~48% GC`; `GSE135498` Duttke csRNA-seq + `GSE141676` [shared Rapid PE MNase protocol across *N. crassa*, *S. cerevisiae*, and *S. pombe*!] + `GSE98911` PE MNase; `FRESH_75_25_ELIGIBLE`)
   - ***Chlamydomonas reinhardtii*** (Archaeplastida/Chlorophyta, `64% GC` extreme high-GC test; `GSE233927` dual orthogonal `csRNA-seq` + `5'GRO-seq` + `GSM1666100` MNase)
   - *(Plus `6` fresh Saccharomycotina yeasts intersecting `PRJNA510689` × `GSE21960`, led by fresh pre-WGD sister pair ***Lachancea kluyveri* vs *L. waltii***, plus ***Sorghum bicolor*** [`PRJEB42222` + `PRJNA952350`, Tier 1 #3a split], and tissue-mismatched sensitivity join ***Strongylocentrotus purpuratus*** [embryo CAGE `GSE169227` vs female gonad PE MNase `GSE283453`].)*
3. **Critical Forensic Disproofs That Prevent Bad Downstream Joins:**
   - ***Cryptococcus neoformans* & *C. deneoformans* (`GSE133695`/`PRJNA552283`):** Wallace 2020 `"DNA"` runs (`GSM3916399`) are **genomic `DNA-Seq`, NOT MNase-seq**, `GSE46692` has only `Bisulfite-Seq + RNA-Seq` for *Cryptococcus*, and ENA `tax_tree(5206)` returns **`0` `MNase-Seq` runs**. *Cryptococcus* is therefore a **Tier-1 Map-Free Basidiomycota Sister Pair** (`~20 Myr`, `n = 3` reps × 4 conditions), NOT a physical MNase calibration join.
   - **Stramenopiles, Amoebozoa, & Sister *Plasmodium* Gaps:** `GSE46692` (`PRJNA201680`) contains PE MNase-seq **only** for prasinophyte algae *Ostreococcus lucimarinus* (`4` runs incl. *in vitro* + naked) and *Micromonas pusilla* (`1` run), NOT diatoms (`0` MNase-seq & `0` CAGE in diatoms/oomycetes). *Dictyostelium discoideum* has high-quality PE MNase + naked DNA (`GSE70122`), but **zero** genome-wide single-base TSS maps. Non-*falciparum* *Plasmodium* species have **`0`** ENA MNase-seq runs and **`0`** genome-wide CAGE/Cap-seq datasets.
   - **Hard Trans-Splicing & DVNP Quarantines (`INCOMPATIBLE`):** All Dinoflagellates (*Breviolum minutum*, *Amphidinium carterae* — histone-depleted DVNP chromatin + universal 22-nt `DinoSL`) and all Trypanosomatids/Euglenids (*Trypanosoma brucei/cruzi*, *Leishmania major*, *Euglena gracilis* — universal SL trans-splicing on ~150–200 polycistronic dSSRs) are quarantined `INCOMPATIBLE`. *Ciona intestinalis* (`~50%` 16-nt SL trans-spliced + operons) is restricted strictly to its verified non-SL monocistronic subset (`PARTIALLY_VERIFIED`), with ***Branchiostoma lanceolatum*** (`GSE106429` CAGE) serving as the clean non-SL basal chordate anchor.
4. **Deduplicated `30–60+` Map-Free Atlas Target Cleared (`56` `VERIFIED` Fresh/Lock-Compatible + `7` Exposed Calibration/Pending + `3` Restricted TSS = `66` Species Total):** Live auditing of `TSSHub /api/species` (`102` raw entries) caught **`46` unreleased fungal rows** under `PRJNA1261085` (`0` public ENA runs), **~35 copy-pasted wrong assemblies** (`GCA_000167515.2` & human `GCA_000001405.1`), **duplicate species/subspecies rows**, and **mislabeled standard RNA-seq / 454 EST BioProjects** (*Setaria viridis*, *Salvia miltiorrhiza*). Even after strict purging, **`56` `VERIFIED` deduplicated species** (plus `3` `PARTIALLY_VERIFIED` TSS species and `7` `BLOCKED_BY_PRIOR_EXPOSURE` anchors) across **Alveolata, Fungi (4 subphyla/phyla), Unicellular Holozoa, Cnidaria, Arthropoda (3 orders), Nematoda, Echinodermata, Cephalochordata, Tunicata, Vertebrata (Teleostei, Aves, Mammalia), and Archaeplastida (Chlorophyta -> Charophyta -> Bryophyta -> Lycopodiophyta -> Angiospermae)** cleanly satisfy Objective 3!

| `agent_d_species.tsv` `evidence_state` | Atomic Deduplicated Species (`N = 103`) | Role in `Exp T-TSS` |
|---|---:|---|
| **`VERIFIED`** | **`56`** | Eligible single-base TSS species (`4` Alveolata, `15` Fungi, `1` Holozoa, `23` Metazoa, `13` Archaeplastida), incl. `15` with paired physical maps (respecting standing splits/locks) |
| **`BLOCKED_BY_PRIOR_EXPOSURE`** | **`7`** | Verified TSS + physical maps, strictly locked to calibration-only (*S. pombe*, *S. cerevisiae*, *D. melanogaster*, *C. elegans*, *H. sapiens*, *M. musculus*) or `STOP_AT_INVENTORY` (*O. sativa* pending O.J.R. B2 ruling) |
| **`PARTIALLY_VERIFIED`** | **`11`** | `3` restricted/caveated TSS species (*S. purpuratus* tissue-mismatched MNase, *C. intestinalis* non-SL subset only, *K. marxianus* `PRJNA277420` run check) + `8` MNase-only species lacking measured TSS (*O. trifallax*, *D. discoideum*, *A. nidulans*, *F. fujikuroi*, *D. hansenii*, *N. glabratus*, *O. lucimarinus*, *M. pusilla*) |
| **`UNVERIFIED_LEAD`** | **`21`** | Missing TSS/MNase supergroup gaps (`14` taxa), `4` representative non-Saccharomycotina fungi from embargoed `PRJNA1261085` (`46` total TSSHub rows quarantined), `3` unverified TSSHub `RNA-Seq`-tagged plants |
| **`INCOMPATIBLE`** | **`8`** | `2` DVNP+`DinoSL` dinoflagellates, `4` SL-trans-spliced Excavata, `2` TSSHub mis-indexed non-TSS plants (*S. viridis* RNA-Seq, *S. miltiorrhiza* 454 EST) |

---

## 1. Forensic Audit of *Tetrahymena thermophila* (`PRJNA1048844`, `PMC11754650`, Zenodo `14048241`)

### 1.1 Zenodo `14048241` Exact File Manifest (Live REST API)
- **Record:** `https://zenodo.org/api/records/14048241` | **DOI:** `10.5281/zenodo.14048241`
- **Title:** *Comprehensive genome annotation of the model ciliate Tetrahymena thermophila by in-depth epigenetic and transcriptomic profiling* (`PMC11754650`, *Nucleic Acids Research*)
- **Total Archive Size:** **`13` files, `325,591,044` bytes (`325.59 MB`)**

| File Name (`key`) | Exact Bytes | Size (MB) | MD5 Checksum | Stage-0 Eligibility Verdict |
|---|---:|---:|---|---|
| `Tetrahymena_Genome_V2024.fasta` | `104,643,069` | `104.64` | `f2988dd9608928b67e4e8648b2f08217` | **ELIGIBLE** (polished `180` non-rDNA + `1` rDNA = `181` MAC chroms) |
| `Tetrahymena_Genome_annotation_V2024.gff3` | `23,812,913` | `23.81` | `d2e8ab16023eb1e016ba697978e5b4fe` | **CDS/EXON MASK ONLY** (never use GFF3 5' ends as TSS) |
| `Tetrahymena_Genome_annotation_V2024_TSSanno.gff3` | `23,812,914` | `23.81` | `a650dd9f60335c5f4c47b3d1a3ada27b` | **INCOMPATIBLE / CIRCULAR** (RF on MNase/H3K4me3/H2A.Z/6mA + ATAC + edge-shifted Cap-seq!) |
| `Tetrahymena_Genome_annotation_V2024_TSSanno_addAS-NAT-NC.gff3` | `27,821,973` | `27.82` | `12c9db7b5ba04c3103869621997078d2` | **INCOMPATIBLE / CIRCULAR** (inherits circular `eTSS`/`pTSS`) |
| `Tetrahymena_Thermophila_Genome2024.gtf` | `26,578,973` | `26.58` | `2bc52798dd303f49efaadf85e98396a0` | **CDS/EXON MASK ONLY** |
| `Tetrahymena_Genome_annotation_V2024_gene.fasta` | `66,341,484` | `66.34` | `e5a11108ddc5e184706fc29802be5e83` | Reference transcript sequences |
| `Tetrahymena_Genome_annotation_V2024_Protein.fasta` | `19,340,132` | `19.34` | `235f759f3dc1c54dbd2fa7ecd74b9674` | Orthology resource (NCBI Table 6 translated) |
| `Tetrahymena_Genome_annotation_V2024_Protein_addAnno.fasta` | `18,969,727` | `18.97` | `bc1feb052c09c20aae6a2805bb31af58` | Orthology resource |
| `TGD2024_Tname2Annotation.xlxs` *(sic)* | `6,342,024` | `6.34` | `ab6e2c6bcd93a2a56987fa4e26c900ee` | Functional metadata |
| `TGD2024_Tname_AnnotationGO.txt` | `3,634,036` | `3.63` | `13402501f5dfb394aa979e6e6269baf3` | GO metadata |
| `Tetrahymena_Genome_annotation_V2024T2021_gene-change-information.txt` | `1,534,119` | `1.53` | `8c00a56cf3a2cb112a80b92dce52d246` | Gene-model provenance |
| `Tetrahymena_Genome_annotation_V2024_Tname2gname.txt` | `1,387,946` | `1.39` | `a2e1119a867bf6fcf4493f22d5e1e0b0` | Gene ID mapping |
| `Scripts_of_Pipeline.zip` | `1,371,734` | `1.37` | `8ce970b83f978b2969616bc40aad0c01` | GAET pipeline code |

### 1.2 ENA `PRJNA1048844` Exact Run-Level Manifest (`32` Runs, `82.554 GB`)
Live ENA Portal filereport (`32` runs total: **`31` `PAIRED`** Illumina runs + **`1` `SINGLE`** GridION Nanopore DRS run):

| Assay Category | Runs | Layout | Growth State | ENA Run Accessions | FastQ Volume (GB) | Role in `Exp T-TSS` |
|---|---:|---|---|---|---:|---|
| **Cap-seq** | **`1`** | `PAIRED` | Vegetative growth | **`SRR30503809`** (`NovaSeq 6000`) | **`4.791`** | **PRIMARY CLEAN TSS SOURCE** (re-align raw PE reads; note `n = 1` replicate!) |
| **Native ChIP MNase Input** | **`2`** | `PAIRED` | Vegetative growth | `SRR28019676` (`WT-H2A.Z_input`, `1.304 GB`), `SRR28019679` (`WT-H3K4me3_input`, `1.117 GB`) | **`2.421`** | **SECONDARY ONLY** (same-study batch coupling; `PRJNA1048844` has **0 standalone MNase-seq runs**!) |
| **H3K4me3 & H2A.Z ChIP** | `2` | `PAIRED` | Vegetative growth | `SRR28019680` (`2.887 GB`), `SRR28019678` (`1.199 GB`) | `4.086` | Excluded (do NOT use for TSS calling) |
| **ATAC-seq** | `2` | `PAIRED` | Vegetative growth | `SRR28019682` (`4.629 GB`), `SRR28019683` (`3.731 GB`) | `8.360` | Excluded (do NOT use for TSS calling) |
| **WGS / WGBS (Polishing)** | `2` | `PAIRED` | Vegetative growth | `SRR28019691` (`2.653 GB`), `SRR28019692` (`1.880 GB`) | `4.533` | Reference polishing only |
| **Nanopore DRS** | `1` | `SINGLE` | Vegetative growth | `SRR28019681` (`GridION`) | `6.998` | TES / splicing support only |
| **ssRNA-seq** | `2` | `PAIRED` | Vegetative growth | `SRR28019671` (`2.756 GB`), `SRR28019677` (`2.655 GB`) | `5.411` | Strand/CDS verification only |
| **RNA-seq (Growth)** | `3` | `PAIRED` | Vegetative growth | `SRR28019670` (`1.860`), `SRR28019672` (`1.744`), `SRR28019673` (`2.466`) | `6.070` | Expression covariate |
| **RNA-seq (Starvation 24h)** | `3` | `PAIRED` | Starvation 24h | `SRR28019668` (`2.035`), `SRR28019669` (`2.161`), `SRR28019684` (`2.204`) | `6.400` | Out-of-condition |
| **RNA-seq (Conjugation 4–10h)** | `14` | `PAIRED` | Conjugation 4h/5h/6h/8h/10h | `SRR28019662`–`67`, `SRR28019674`–`75`, `SRR28019685`–`90` | `33.484` | Out-of-condition |
| **Total `PRJNA1048844`** | **`32`** | `31 PE / 1 SE` | — | — | **`82.554`** | — |

### 1.3 CRITICAL Circularity Audit (`PMC11754650` Full-Text XML Methods §§7–11, 20–22)
Direct inspection of the NCBI PMC XML of `PMC11754650` **confirms severe target-to-anchor circularity** in the published Zenodo TSS annotation (`Tetrahymena_Genome_annotation_V2024_TSSanno.gff3`):
1. **Direct MNase-seq & Epigenetic Training (§§9, 20):** The authors trained a Random Forest (`randomForest`, 500 trees, `10,460` genes) using **H3K4me3, H2A.Z, 6mA, AND well-positioned nucleosomes from MNase-seq** (`120–260 bp`) to predict `24,351` TSS regions, then intersected them within `±200 bp` of `23,094` ATAC-seq NFR peak centers (`eTSS`, `20,825` genes; `pTSS`, `4,521` genes) and **shifted the TSSs of `15,316` genes to align with chromatin-derived `eTSS` peaks**.
2. **Incomplete Cap-seq Coverage & Edge-Shifting Distortion (§§11, 20):** Cap-seq (`SRR30503809`, FirstChoice RLM-RACE CIP+TAP) yielded `aTSS` clusters for `17,301` of `27,643` genes (`13,259` with `eTSS`, `1,742` with `pTSS`), leaving **`~8,045–10,349` genes in `V2024_TSSanno.gff3` with purely chromatin-derived TSSs**. Worse, §11 states: *"TSSs at single-base resolution were shifted to the most downstream or upstream positions according to the orientation of overlapped genes"* — replacing the dominant initiation mode with a biased extreme cluster boundary!
3. **Zero-Circularity Salvage Protocol + Independent Physical Maps:**
   - **Pure TSS extraction:** Download ONLY `SRR30503809` (`4.791 GB` PE Cap-seq), filter MIC-IES reads per §3, align directly to `Tetrahymena_Genome_V2024.fasta`, and call **chromatin-free 5'-tag clusters** (dominant peak + tag-weighted profile + IQR breadth, zero RF/ATAC/MNase/gene-edge shifting). Explicitly log the **`n = 1` Cap-seq replicate** limitation (replicate-split TSS jitter cannot be estimated internally unless a second independent *Tetrahymena* Cap-seq library is found).
   - **Independent Physical Maps (Breaking Same-Study Batch Risk):** Instead of relying on `PRJNA1048844`'s two ChIP inputs (`SRR28019676`/`79`), pair `SRR30503809` with **independent multi-replicate PE MNase-seq**:
     - **`GSE64061` (`PRJNA269988`, Beh et al. 2015, `17` runs = `23.681 GB`, `15` PE + `2` SE):** Vegetative log-phase (`fix_lightdig` × 2, `nofix/native_heavydig` × 2), starved (`× 4`), ***in vitro* reconstituted chromatin** (`3 µg` & `5 µg` octamer, light & heavy digests, `× 6`), **AND naked `gDNA_MNaseDigest` control (`GSM1696986`)**! This unlocks a built-in ***in vivo* vs *in vitro* intrinsic-affinity contrast** (`P03`).
     - **`GSE77660` (`PRJNA312451`, `6` PE runs = `29.792 GB`, CU428):** `2` MAC heavy + `2` MAC light + `2` MIC heavy replicates.
     - **`GSE94421` (`PRJNA369660`):** Additional *Tetrahymena* + *Oxytricha* chromatin controls.

### 1.4 MAC Genome Architecture, 5'-UTR Support, Genetic Code & `75/25` Split Feasibility
- **MAC Chromosome Architecture (`PMC11754650` §22):** `Tetrahymena_Genome_V2024.fasta` (`103.34 Mb`, `77% AT` / `23% GC`, Pilon-polished with `3,759` insertions, `135` deletions, `91` SNPs) comprises **`180` complete telomere-to-telomere non-rDNA MAC chromosomes + `1` rDNA minichromosome (`chr181`) = `181` MAC chromosomes** (upgraded from `~225` legacy scaffolds in TGD2014).
- **5'-UTR Length Distribution (§21):** Mean 5'-UTR = **`192.54 bp`** (3'-UTR = `238.61 bp`; `26,047` genes with both UTRs). Because `192.54 bp` exceeds the core `+1` scoring window `W = [+20, +160] bp`, *Tetrahymena* provides far stronger **noncoding post-CDS-mask `+1` sequence support** than compact budding/fission yeasts or *Paramecium*!
- **Genetic Code (Mandatory `A3` Guard):** Ciliate nuclear code (**NCBI Translation Table 6**: **`TAA` and `TAG` encode Glutamine (`Gln`)**, leaving `TGA` as the sole stop codon). Every `A3` CDS/frame-mask script MUST explicitly configure Table 6.
- **`6mA` (`ApT`) Linker Methylation Confound:** High-density `6mA` occurs at `ApT` sites in internucleosomal linkers downstream of TSSs (`PRJNA932808`; Wang 2017/2018); `TA-AT` step channels must be reported alongside GC/WW-SS and tested against `GSE64061` *in vitro* chromatin.
- **Prior Exposure & `75/25` Split Feasibility:** Local `/home/oliver/data/weft_shared/exploratory_atlas/tetrahymena/` holds only `Soo2021_30C.csv`, `Soo2021_37C.csv`, and `Soo2021_manuscript.xml` (Group-I intron ribozyme DMS). Genomic exposure is **`0%` (`FRESH_75_25_ELIGIBLE`)**. The `180` non-rDNA MAC chromosomes support an ideal single-axis whole-chromosome split (`~135` DEV / `~45` VAULT_FINAL, excluding `chr181` rDNA and `±1 kb` telomere ends, grouping paralogous LRR/tandem-duplicate gene families).

---

## 2. Non-Model Physical Calibration Joins & Supergroup Breadth Audit

| Supergroup / Phylum | Taxon | TSS Resource (Verified) | Physical Nucleosome Map (Verified) | Exposure / Split Lock | Stage-0 Verdict & Key Catch |
|---|---|---|---|---|---|
| **Alveolata · Ciliophora** | *Tetrahymena thermophila* | `PRJNA1048844` `SRR30503809` (`4.79 GB` PE Cap-seq, `n=1`) | `GSE64061` (`23.68 GB` *in vivo*/*in vitro*/gDNA), `GSE77660` (`29.79 GB`) | `FRESH_75_25_ELIGIBLE` (`180` non-rDNA MAC chroms) | **`VERIFIED` Tier-1 Flagship**; exclude circular Zenodo `V2024_TSSanno.gff3`; Table 6 code |
| **Alveolata · Ciliophora** | *Paramecium tetraurelia* | `PRJEB19343` `ERR1827414–418` (`5` PE `5pCap`, `26.26 GB`: `ERR1827414` `7.34 GB` & `ERR1827415` `0.13 GB` veg) | `PRJEB39679` (`4` PE MNase `30.00 GB`: `2` veg + `2` naked DNA!) | **`EXP_B_WGD1_LOCKED_75_25`** (`4e21542c...`, `400` DEV / `129` VAULT) | **`VERIFIED` Tier-1 Physical Join**; short `~20–50 bp` 5'-UTRs require CDS + `A3` strata; Table 6 |
| **Alveolata · Apicomplexa** | *Plasmodium falciparum* 3D7 (`19.4% GC`) | `GSE68982`/`PRJNA284257` Adjalley CAGE (`32.66 GB`, `6 TP × 2`); `GSE103036`; `ERP001570`; `EPDnew` | `PRJNA276079` Kensche (`55` PE MNase + `5` gDNA = `118.35 GB`); `GSE228947` (`13.90 GB`) | **`TIER1_4_SPLIT_RESPECTED`** (`VAULT = chr2,3,9,12` `25.02%`) | **`VERIFIED` Tier-1 Extreme-GC**; `PRJEB11803` is a 1-run WGS stub (not CAGE); long 5'-UTRs |
| **Alveolata · Apicomplexa** | *Toxoplasma gondii* (`~52% GC`) | `GSE159515`/`PRJNA670025` Markus RAMPAGE (`6` PE `12.01 GB`, `ME49` Tz/Bz + `RH` Tz) | `PRJNA342418` (`4` PE MNase inputs `35.66 GB`); **exclude `GSE136060` (ChIP) & `PRJNA1330822` (CUT&RUN)** | `FRESH_75_25_ELIGIBLE` (`14` chroms) | **`VERIFIED` Tier-1 Physical Join**; `~800 nt` median 5'-UTR; pairs w/ *Pf* for `19.4% ↔ 52% GC`! |
| **Alveolata · Apicomplexa** | *P. knowlesi*, *P. berghei*, *P. vivax* | **NONE** (`0` genome-wide CAGE/Cap-seq) | **NONE** (`0` ENA `MNase-Seq` in non-*Pf* `tax_tree(5820)`) | Tier 1 #4 provisional (`Pk`) | **`UNVERIFIED_LEAD` (Failed Join)**; do not substitute GFF3/RNA-seq starts |
| **Alveolata · Dinoflagellata** | *Breviolum minutum*, *Amphidinium carterae* | **QUARANTINED** (universal 22-nt `DinoSL` trans-splicing) | `0` canonical `MNase-Seq` (`GSE241969` is omniATAC/5hmU/DVNP) | `QUARANTINED_NEG_CTRL` | **`INCOMPATIBLE`**; histone-depleted DVNP liquid-crystalline chromatin + universal `DinoSL` |
| **Stramenopiles** | *Phaeodactylum*, *Thalassiosira*, *Phytophthora* spp. | **NONE** (`0` genome-wide CAGE/Cap-seq/csRNA) | **NONE** (`GSE46692` has BS/RNA only for diatoms; `0` ENA `MNase-Seq`) | `FRESH_UNAVAILABLE` | **`UNVERIFIED_LEAD`**; documented supergroup gap |
| **Excavata** | *Trypanosoma brucei/cruzi*, *Leishmania*, *Euglena* | **QUARANTINED** (universal SL trans-splicing on ~150–200 PTU dSSRs; `0` primary PRO-cap) | `GSE90593` (`9.71 GB` PE), `GSE176341` (`14.05 GB` PE) exist | `QUARANTINED_INCOMPATIBLE` | **`INCOMPATIBLE`**; mature 5' ends are SL acceptors; *Naegleria gruberi* (`UNVERIFIED_LEAD`) is best non-SL gap |
| **Amoebozoa** | *Dictyostelium discoideum* (`77.6% AT`), *Acanthamoeba* | **NONE** (`0` genome-wide CAGE/TSS-seq/Cap-seq) | `GSE70122`/`PRJNA287709` (`9` PE MNase `36.34 GB` incl. naked DNA) | `FRESH_UNAVAILABLE_FOR_TSS` (`REMI-seq` Tier X) | **`PARTIALLY_VERIFIED` (MNase only)**; ATG forbidden -> cannot enter T-TSS without TSS |
| **Fungi · Pezizomycotina** | *Neurospora crassa* (`~48% GC`) | `GSE135498` Duttke csRNA-seq (`6` GSMs w/ input + total RNA) | `GSE141676` (`2` WT PE Rapid MNase shared w/ *S.cer*/*S.pombe*!) + `GSE98911` (`6` PE) | `FRESH_75_25_ELIGIBLE` (`7` chroms) | **`VERIFIED` Tier-1 Flagship**; solves clade-vs-MNase confounding via `GSE141676` 3-species bridge! |
| **Fungi · Basidiomycota** | *Cryptococcus neoformans* & *C. deneoformans* | `GSE133695` Wallace 2020 (`108` runs `159.32 GB`, `3` reps × 4 conds) + `GSE237320` | **NONE** (`GSM3916399` is genomic `DNA-Seq`, NOT MNase; `0` ENA `MNase-Seq`!) | `FRESH_75_25_ELIGIBLE` (`14` chroms each) | **`VERIFIED` Tier-1 Map-Free Sister Pair**; forensically disproved as physical MNase join |
| **Fungi · Other Non-Sacch.** | *Aspergillus luchuensis*, *S. japonicus*; *A. nidulans*, *F. fujikuroi* | `GSE135849`/`132729` (*A. luc* CAGE); `PRJNA510689` (*S. jap* CAGE) | `PRJNA647848` (*A. nid* `2` PE MNase `4.63 GB`, no CAGE); `GSE237764` (*F. fuj* MNase, no CAGE) | `FRESH_75_25_ELIGIBLE` | **`VERIFIED` Map-Free** (*A. luc*, *S. jap* [fix wrong TSSHub assembly!]); `U. maydis` & `S. punctatus` = `UNVERIFIED_LEAD` |
| **Fungi · Saccharomycotina** | *Lachancea kluyveri*, *L. waltii*, *K. lactis*, *C. albicans*, *Y. lipolytica*, *N. castellii* | `PRJNA510689` Lu & Lin YeasTSS (`2` SE nAnT-iCAGE reps each) | `GSE21960` Tsankov 2010 MNase (`5` GSMs each; verify SE/PE layout) | `FRESH_75_25_ELIGIBLE` (`0%` exposure!) | **`VERIFIED` Tier-1 Physical Yeasts**; *L. kluyveri* vs *L. waltii* = flagship fresh pre-WGD evolutionary pair! |
| **Holozoa · Filasterea** | *Capsaspora owczarzaki* (`54% GC`) | `GSE135498` Duttke csRNA-seq (`3` GSMs) | `0` MNase (`GSE71131` ATAC/ChIP only) | `FRESH_75_25_ELIGIBLE` (`84` scaffolds) | **`VERIFIED` Map-Free**; premier unicellular pre-metazoan anchor (*Salpingoeca*/*Creolimax* = `UNVERIFIED_LEAD`) |
| **Metazoa · Cnidaria** | *Nematostella vectensis* (`40.6% GC`) & *Hydra viridissima* (`29% GC`) | `GSE135498` (*N. vec* csRNA); `GSE329227`/`PRJNA1446962` (*H. vir* CAGE) | `0` ENA `MNase-Seq` in `tax_tree(6073)` (ChIP/ATAC only) | `FRESH_75_25_ELIGIBLE` | **`VERIFIED` Map-Free Basal Metazoa Pair** (*Amphimedon* sponge = `UNVERIFIED_LEAD`: RNA-seq/CEL-seq only) |
| **Metazoa · Deuterostomia** | *Strongylocentrotus purpuratus*, *Branchiostoma lanceolatum*, *Ciona intestinalis* | `GSE169227` (*S. pur* DNAFORM CAGE `36.0 GB`); `GSE106429` (*B. lan* CAGE `3.87 GB`); `PRJDA46247`/`PRJNA294340` (*Ciona*) | `GSE283453` (*S. pur* `15` PE MNase `67.27 GB` **female gonad**); `0` MNase in *B. lan* & *Ciona* | `FRESH_75_25_ELIGIBLE` | *B. lan* **`VERIFIED` clean basal chordate**; *S. pur* **`PARTIALLY_VERIFIED`** (embryo CAGE vs gonad MNase mismatch!); *Ciona* **`PARTIALLY_VERIFIED`** (`~50%` SL quarantine -> non-SL subset only!) |
| **Archaeplastida · Deep Green** | *Chlamydomonas reinhardtii* (`64% GC`); *K. nitens*, *M. polymorpha*, *P. patens*, *S. moellendorffii* | `GSE233927` (dual csRNA + 5'GRO in *C.rei*, *P.pat*, *S.moe*); `PRJDB15075` (*K.nit*); `PRJDB8530` (*M.pol*) | `GSM1666100` (*C.rei* MNase); `GSE46692` PE MNase in *O. lucimarinus* & *M. pusilla* (no TSS) | `FRESH_75_25_ELIGIBLE` | **`VERIFIED` Tier-1 High-GC Physical Join** (*C. reinhardtii*) + full aquatic-to-land Viridiplantae gradient |

---

## 3. Deduplicated `30–60+` Species Map-Free Atlas & Portal Forensic Audit (Objective 3)

### 3.1 Portal-by-Portal Audit & Five Critical `TSSHub` Quality Catches
1. **EPDnew (`https://epd.expasy.org/ftp/epdnew/`):** **`16` unique species**, 100% live HTTP 200 BEDs (`246 KB`–`1.68 MB`): `H. sapiens`, `M. musculus`, `R. norvegicus`, `C. lupus familiaris`, `M. mulatta`, `G. gallus`, `D. rerio`, `D. melanogaster`, `A. mellifera`, `C. elegans`, `A. thaliana`, `Z. mays`, `H. vulgare`, `S. cerevisiae`, `S. pombe`, `P. falciparum`. *(Cleanest compact reference BED source; `5` of these are `BLOCKED_BY_PRIOR_EXPOSURE` calibration-only.)*
2. **FANTOM5:** **`6` unique vertebrate species** (`H. sapiens`, `M. musculus`, `R. norvegicus`, `C. lupus familiaris`, `M. mulatta`, `G. gallus`) — `100%` subset of EPDnew (zero extra unique species after deduplication; main portal timed out on automated HEAD, so use EPDnew/ENA mirrors).
3. **YeasTSS (`PRJNA510689` + `PRJNA390293`) vs Tsankov (`GSE21960`):**
   - `PRJNA510689` (`22` runs, `30.98 GB`) = **`11` species** (`2` SE nAnT-iCAGE reps each: *C. albicans*, *S. pombe*, *S. japonicus*, *L. kluyveri*, *L. waltii*, *K. lactis*, *N. castellii*, *Y. lipolytica*, *S. paradoxus*, *S. mikatae*, *S. x bayanus*/*uvarum*).
   - `PRJNA390293` (`26` runs, `19.94 GB`) = **`4` *Saccharomyces* species** (*S. cerevisiae*, *S. paradoxus*, *S. uvarum*, *S. kudriavzevii*).
   - **Exact Tsankov `GSE21960` (`12` budding yeasts) Intersection:** **`10/12` species** intersect released CAGE (`D. hansenii` and `N. glabratus` lack released CAGE because they sit in TSSHub's unreleased `PRJNA1261085`!).
4. **Duttke csRNA-seq (`GSE135498` + `GSE233927`):** **`14` unique species** (`0` overlap between the two series!): `GSE135498` (`40` GSMs: *H. sapiens*, *M. musculus*, *N. crassa*, *C. owczarzaki*, *N. vectensis*, *O. sativa*) + `GSE233927` (`68` GSMs: *A. thaliana* [incl. **6d seedling `GSM8179736/37`** matching `GSE274066` seedling MNase!], *C. papaya*, *C. reinhardtii*, *D. melanogaster*, *H. vulgare*, *P. patens*, *S. moellendorffii*, *Z. mays*).
5. **Batut & Gingeras 5-Fly Developmental RAMPAGE (`GSE89335` / `PMC5754203`):** **`5` *Drosophila* species** (`119` embryonic RAMPAGE libraries: *D. melanogaster* `23`, *D. simulans* `22`, *D. erecta* `23`, *D. ananassae* `22`, *D. pseudoobscura* `29`).
6. **TSSHub (`https://tsshub.org/api/species` — `102` raw rows) — FIVE CRITICAL FORENSIC CATCHES:**
   - **Catch 1 (Embargoed BioProject):** **`46` fungal rows** (incl. *B. cinerea*, *F. verticillioides*, *S. commune*, *S. octosporus*, *D. hansenii*, *N. glabratus*, plus `40` other yeasts) cite **`PRJNA1261085`**, which returns **`0` public runs on ENA**. All `46` MUST be quarantined as `UNVERIFIED_LEAD` until public release!
   - **Catch 2 (Copy-Pasted Wrong Assemblies):** `~35` yeast rows copy-paste `GCA_000167515.2` (*Y. lipolytica*) onto unrelated species (*S. japonicus*, *L. kluyveri*, *L. waltii*, *K. lactis*, *N. castellii*, *S. mikatae*, etc.), and `Brettanomyces bruxellensis` lists human GRCh37 (`GCA_000001405.1`)! **Never trust TSSHub's `assembly_accession` column.**
   - **Catch 3 (Duplicate Species/Subspecies Rows):** `S. kudriavzevii` appears twice (`114524`), `O. sativa` + `O. sativa Japonica Group`, `Z. mays` + `Z. mays subsp. mays`, `S. uvarum` + `S. bayanus` (synonym), and `C. neoformans` + `C. neoformans var. neoformans` (*C. deneoformans*).
   - **Catch 4 (Mislabeled Non-TSS Runs):** `PRJNA354250` (*Setaria viridis*) is **`43` standard PE `RNA-Seq` runs** (`84.53 GB`); `PRJNA210241` (*Salvia miltiorrhiza*) is **`2` 454 EST cDNA runs** (`0.76 GB`) — both purged as **`INCOMPATIBLE`**. Three more (`V. vinifera` `PRJNA1164469`, `G. arboreum` `PRJNA507565`, `S. aralocaspica` `PRJNA428881`) are quarantined `UNVERIFIED_LEAD` pending cap-enrichment verification.
   - **Catch 5 (Verified Net Additions from TSSHub):** After purging all `46` unreleased rows, duplicates, and RNA-seq/EST errors, TSSHub contributes **`18` genuinely ENA-verified fresh species**: `6` avian sisters (`PRJNA880269`, `54` CAGE runs `123.89 GB`), `3` FAANG ruminants (`Bos taurus` `PRJEB43513`, `Bos indicus` `PRJEB44817`, `Ovis aries` `PRJEB34864` = `24.19 GB` combined!), `Galleria mellonella` (`PRJNA1191010`, `1.97 GB`), `Aspergillus luchuensis` (`PRJNA560273`), `Klebsormidium nitens` (`PRJDB15075`), `Marchantia polymorpha` (`PRJDB8530`), `Glycine max` (`PRJNA757465` STRIPE-seq), `Sorghum bicolor` (`PRJEB42222`), `Triticum aestivum` + `T. urartu` (`PRJNA814385`), and `Strongylocentrotus purpuratus` (`PRJNA715756` DNAFORM CAGE) + `Ciona intestinalis` (restricted non-SL).
7. **Standalone Non-Model Discoveries Added Beyond All Portals:** *Tetrahymena thermophila* (`SRR30503809`), *Paramecium tetraurelia* (`PRJEB19343` `ERR1827414–418`), *Toxoplasma gondii* (`GSE159515`), *Branchiostoma lanceolatum* (`GSE106429`), and *Hydra viridissima* (`GSE329227`).

### 3.2 Deduplicated Clade Tally (`agent_d_species.tsv` Exact Parity)
- **Total `VERIFIED` fresh / lock-compatible single-base TSS species:** **`56`**
  - **Alveolata (`4`):** *T. thermophila*, *P. tetraurelia*, *P. falciparum*, *T. gondii* *(all 4 have paired physical MNase maps!)*
  - **Fungi (`15`):** *N. crassa*, *C. neoformans*, *C. deneoformans*, *A. luchuensis*, *S. japonicus*, *S. paradoxus*, *S. mikatae*, *S. uvarum/bayanus*, *S. kudriavzevii*, *L. kluyveri*, *L. waltii*, *K. lactis*, *C. albicans*, *Y. lipolytica*, *N. castellii* *(`10` have paired physical MNase maps!)*
  - **Unicellular Holozoa (`1`):** *C. owczarzaki*
  - **Metazoa (`23`):** *N. vectensis*, *H. viridissima*, *B. lanceolatum*, *D. simulans*, *D. erecta*, *D. ananassae*, *D. pseudoobscura*, *A. mellifera*, *G. mellonella*, *D. rerio*, *G. gallus*, *A. platyrhynchos*, *D. novaehollandiae*, *C. japonica*, *M. gallopavo*, *P. cristatus*, *T. guttata*, *B. taurus*, *B. indicus*, *O. aries*, *R. norvegicus*, *C. lupus familiaris*, *M. mulatta*
  - **Archaeplastida (`13`):** *C. reinhardtii*, *K. nitens*, *M. polymorpha*, *P. patens*, *S. moellendorffii*, *C. papaya*, *G. max*, *A. thaliana*, *S. bicolor*, *H. vulgare*, *T. aestivum*, *T. urartu*, *Z. mays*
- **Plus `3` `PARTIALLY_VERIFIED` TSS species** (*S. purpuratus*, *C. intestinalis* non-SL subset, *K. marxianus*) and **`7` `BLOCKED_BY_PRIOR_EXPOSURE` calibration/pending anchors** (*S. pombe*, *S. cerevisiae*, *D. melanogaster*, *C. elegans*, *H. sapiens*, *M. musculus*, *O. sativa*) = **`66` deduplicated species with single-base TSS across `5` eukaryotic supergroups (`56` clean `VERIFIED` outside blocked anchors!)**.

---

## 4. Prioritized Non-Model Evolutionary Pairs & Mechanistic Contrasts (`agent_d_pairs.tsv`)

All `15` pairs in `agent_d_pairs.tsv` (`13` `VERIFIED`, `1` `PARTIALLY_VERIFIED`, `1` `UNVERIFIED_LEAD` failed-join ledger) are prioritized to directly test `BLUEPRINT_TIER1_T_TSS.md` §1 & §7.2:

1. **Top 5 Tier-1 Physical / Mechanistic Stage-1 Promotion Targets:**
   - **`P01` (*P. falciparum* `19.4% GC` vs *T. gondii* `~52% GC`):** Flagship Apicomplexan extreme-GC physical transfer contrast (`VERIFIED`, both long 5'-UTRs, independent PE MNase).
   - **`P02` (*T. thermophila* vs *P. tetraurelia*):** Flagship Ciliophora physical contrast (`VERIFIED`, matched naked-DNA controls, Table 6 code, contrasting `192 bp` vs `~25 bp` 5'-UTRs, respecting `Exp B` WGD1 lock).
   - **`P03` (*T. thermophila* *in vivo* MAC vs *in vitro* reconstituted chromatin `GSE64061`):** Direct Blueprint §7.2 *"Same DNA, different contexts"* test isolating intrinsic DNA affinity from cellular remodeling on identical pure Cap-seq promoters (`VERIFIED`).
   - **`P04` (*Lachancea kluyveri* vs *L. waltii*):** Premier **100% fresh pre-WGD physical evolutionary displacement pair** (`VERIFIED`, identical `PRJNA510689` CAGE + `GSE21960` MNase + `~4,200` 1:1 YGOB syntenic promoters, zero prior exposure!).
   - **`P05` (*Neurospora crassa* vs *S. cerevisiae* & *S. pombe* via `GSE141676`):** Shared 3-species Rapid PE MNase assay-bridge separating MNase systematics (calibrated against chemical dyads) from genuine fungal subphylum transfer (`VERIFIED`).
2. **Top Tier-2 Map-Free Evolutionary Pairs (Prospective Prediction Targets):**
   - **`P06` (*Cryptococcus neoformans* vs *C. deneoformans*):** Cleanest Basidiomycota sister TSS pair (`~20 Myr`, `~5,800` 1:1 syntenic promoters, `n = 3` reps × 4 conditions).
   - **`P07` (4 fresh *Drosophila* sisters in `GSE89335`):** `22–29` matched embryonic RAMPAGE stages spanning `2–35 Myr` (`> 9,000` 1:1 syntenic promoters).
   - **`P09` (Viridiplantae terrestrialization gradient)**, **`P10` (7-bird identical-fibroblast CAGE w/ macro- vs micro-chromosome GC contrast)**, **`P11` (Cnidaria *Nematostella* vs *Hydra*)**, **`P12` (Basal Deuterostomes *S. purpuratus* vs *B. lanceolatum*, tissue-mismatched sea urchin MNase sensitivity)**, **`P13` (Fresh FAANG ruminants *Bos* vs *Ovis*)**, **`P14` (Poaceae *Sorghum*/*Maize*/*Triticum* respecting all plant locks)**, and **`P08` (*S. pombe* vs *S. japonicus*)**.
3. **Explicit Stage-0 Failed Join Recorded (`P15`):** *P. falciparum* vs *P. knowlesi*/*P. berghei* held at `UNVERIFIED_LEAD` because non-*falciparum* *Plasmodium* species have `0` ENA MNase-Seq runs and `0` genome-wide single-base TSS maps.

---

## 5. Stage-0 Integrity & Compliance Verification
- **Strict Read-Only Repo Integrity:** Zero modifications to `investigations/tree_of_life/pos_lab/`, `splits/`, `AUDIT_STATE.md`, or any tracked file outside Agent D's three exclusive deliverables.
- **TSV Machine-Validation:** Programmatically verified `agent_d_species.tsv` (`103` atomic species rows, `0` duplicate taxids/names, exact `24` columns across all `104` lines, strictly controlled `evidence_state` vocabulary) and `agent_d_pairs.tsv` (`15` rows, exact `17` columns across all `16` lines).
- **Standing Seal & Exposure Fidelity:** Preserved `Exp A` Maize `33/33/33` lock, Rice `MiRiQ` `STOP_AT_INVENTORY`, *Paramecium* `Exp B` WGD1 `4e21542c...` lock, *Plasmodium* Tier 1 #4 `3D7 v3` split, *Sorghum* Tier 1 #3a split, and `BLOCKED_BY_PRIOR_EXPOSURE` tags for all exposed calibration genomes.
