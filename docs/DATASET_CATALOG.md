# Master Dataset Catalog (Primary SANDBOX & Reserve Archive) — `weft-phase`

> **Created:** 2026-12-03 (`SANDBOX` Mode Kickoff — Compiled by 4 Specialist Data Scout Agents)
> **Standing Compliance:** **ZERO CRISPR/Cas9 datasets** (explicitly excluding CRISPR-KO samples in `GSE137193`). **ZERO `VAL_DEV` or `VAULT_FINAL` data opened or inspected.** All projections use the SHA256-locked single-axis chromosome splits in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md):
> - **Human (`hg38`):** `DEV` **51.15%** (`chr1,3,5,7,9,11,13,15,17,19,22`) | `VAL_DEV` **25.34%** (`chr4,6,12,14,18,21`) | `VAULT_FINAL` **23.51%** (`chr2,8,10,16,20`, SEALED)
> - **Mouse (`mm9`/`mm10`):** `DEV` **52.10%** (`chr1,3,5,7,9,11,13,15,17,19`) | `VAL_DEV` **25.98%** (`chr4,6,12,14,18`) | `VAULT_FINAL` **21.91%** (`chr2,8,10,16`, SEALED)
> - **Yeast (`sacCer2`/`sacCer3`):** `DEV` **44.21%** (`chrI,III,V,VII,IX,XI,XIII,XV`) | `VAL_DEV` **34.14%** (`chrIV,VIII,XII,XVI`) | `VAULT_FINAL` **21.65%** (`chrII,VI,X,XIV`, SEALED)
> - **Synthetic SELEX (`lig147`):** Deterministic hash of deduplicated ligand sequence (`50% DEV / 25% VAL_DEV / 25% VAULT_FINAL`).

---

## Quick Storage & Staging Budget (Local Primary `SANDBOX` Core)

| Track | Immediate Primary Datasets | Est. New Download | Local Ceiling Status (`<= 15 GB`) |
|---|---|---:|---|
| **Track 1 (Pan-Cancer Signatures + Human Dyads)** | Local PCAWG + non-PCAWG (`0 MB`!) + `GSE296340` (staged) + `GSE36979` (staged) + `GSE296337` (HeLa MNase, `~1 GB`) | **`~1.0 GB`** | Zero-download somatic panel! |
| **Track 2 (Retroviral & TE Integrations + Naked DNA)** | `GSE97973` PFV cell+naked (`75 MB`, native `hg38`) + `GSE264152`/`GSE279615` HIV-1 (`~55 MB` WT/KO BEDs) + `GSE310967` HIV/MVV/PFV chrom vs naked (`~30 MB`) + `LaFave2014` MLV (`13 MB`) + `GSE245531` piggyBat (`5 MB`, `hg38`) | **`~0.20 GB`** | Tiny & ultra-high `N`! |
| **Track 3 (Pioneer vs. Non-Pioneer TFs + Unbound Controls)** | UniBind 2021 `hg38` Robust (`1.47 GB`) + ~20 JASPAR 2024 `hg38` per-motif unbound tracks (`~1.2 GB`) + local ENCODE cache (`0 MB`) | **`~2.70 GB`** | Native `hg38`, zero liftOver! |
| **Track 4 (Damage/Repair, DSBs, cfDNA, Germline)** | `GSE119249` CPD cell+naked (`1.7 GB`) + 6 `GSE98025` GSMs (`1.18 GB`) + `GSE136943` TOP2 CC-seq (`1.30 GB`) + `GSE84689` SPO11 (`62 MB`) + FinaleDB `BH01` `DEV`-only tabix stream (`~2.7 GB`) + local `1000G chr22` (`0 MB`) + CEPH DNMs (`3 MB`) | **`~6.95 GB`** | Fits cleanly locally! |
| **TOTAL IMMEDIATE PRIMARY `SANDBOX`** | **All 4 Biological Tracks + Built-In Negative Controls** | **`~10.85 GB`** | **STRICTLY `<= 15 GB` LOCAL CEILING** |

---

## Track 1: Pan-Cancer Somatic Mutational Signatures & Human Nucleosome Maps

### 1.1 Primary Datasets (Immediate SANDBOX)
1. **PCAWG ICGC-Open Consensus WGS SNVs + SigProfiler Probabilities** *(ALREADY LOCAL — `0 MB` download)*
   - **Paths:** `/home/oliver/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (`883 MB`), `SigProfilier_PCAWG_WGS_probabilities_SBS.csv` (`48 MB`), `pcawg_sample_sheet.tsv`.
   - **URLs:** `https://dcc.icgc.org/api/v1/download?fn=/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` | Synapse `syn11738669` / `syn11726601`.
   - **Build / N:** `hg19 → hg38` (`1,951` open ICGC donors, `~20.9M` raw SBS mutations; excludes 828 controlled TCGA-US donors).
2. **Alexandrov et al. (2020) Non-PCAWG Open WGS SNVs** *(ALREADY LOCAL — `0 MB` download)*
   - **Paths:** `/home/oliver/data/weft_shared/nonpcawg/WGS_Other.20180413.simple.gz` (`217 MB`), `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`, `sigProfiler_SBS_signatures_2019_05_22.csv`.
   - **Build / N:** `hg19 → hg38` (`1,741` deduplicated open WGS donors after removing 149 PCAWG overlaps & 13 low-accuracy samples, `~24M` raw SBS mutations). Exact Bayes posterior `e_S W_{c,S} / Σ_k e_k W_{c,k}`.
3. **Human Nucleosome Reference Maps:**
   - **`GSE296340`** (HeLa S3 `H4S47C` 1-bp chemical cleavage, native `hg38`, interphase `1.23M` `DEV` dyads — **already staged** with `-1 bp` symmetry fix `shiftm1`).
   - **`GSE296337`** (HeLa S3 **same-cell companion paired-end MNase-seq**, native `hg38`, `~0.5–2 GB` — separates assay bias from tissue mismatch!).
   - **`GSE36979`** (GM12878/LCL paired-end MNase, `hg18 → hg38` — **already staged**).
   - **`NucMap 2.0`** (`https://ngdc.cncb.ac.cn/nucmap/downloads`, `hg38`/`hg19`, `100–500 MB`/cell line) + **`GSE132705`** (HCT116 colon MNase) + **`GSE74340`** (primary colon/lung MNase) for tissue-matched vs. tissue-mismatched `A2` overlay matrix.

#### Exact Combined Local Open-Access Tier-1 Signatures (`P >= 0.70` & `argmax`, `N_total >= 40k` AND `Kish N_eff >= 15`)
| Signature | Etiology / Context | `P70` Total | Est. `DEV` | Est. `VAL` | Est. `VAULT` | `P70` Kish `N_eff` | Biophysical Phase Hypothesis |
|---|---|---:|---:|---:|---:|---:|---|
| **`SBS7a`** *(pool `7a+7b`)* | UV CPD (`C>T`) | `15.69M` *(`21.22M`)* | `8.02M` | `3.97M` | `3.69M` | **`45.2`** *(`58.6`)* | **STRONG Minor-Groove-OUT (`~0°`)** — opposite to `SBS17b`! |
| **`SBS7c` / `SBS7d`** | UV (`T>A` / `T>C`) | `414k` / `254k` | `212k` / `130k` | `105k` / `64k` | `97k` / `60k` | **`36.8`** / **`43.9`** | **Minor-Groove-OUT (`~0°`)** (`T>N` base-comp check!) |
| **`SBS17b` / `SBS17a`** | 5-FU / oxidative (`T>G` / `T>C`) | `1.21M` / `436k` | `621k` / `223k` | `307k` / `111k` | `285k` / `103k` | **`75.9`** / **`67.4`** | **STRONG Minor-Groove-IN (`~180°`)** (already verified `CP1`!) |
| **`SBS18`** | ROS / 8-oxoG (`C>A`) | `294k` | `150k` | `74k` | `69k` | **`139.9`** | **Minor-Groove-IN (`~180°`)** (BER steric hindrance) |
| **`SBS4` (`Liver-HCC` ICGC)** | Tobacco/PAH (`C>A`) | `61.9k` *(+`703k` Lung)* | `31.7k` | `15.7k` | `14.6k` | **`36.0`** *(Lung `7.4`)* | **Minor-Groove-OUT (`~0°`)** (stratify Liver vs. Lung!) |
| **`SBS1`** | 5mC deamination (`CpG>TpG`) | `1.42M` | `725k` | `359k` | `333k` | **`667.0`** | Weak / literature-contested (CpG methylation confounder!) |
| **`SBS2` / `SBS13`** | APOBEC3A/B (`TCN`) | `607k` / `631k` | `310k` / `323k` | `154k` / `160k` | `143k` / `148k` | **`49.0`** / **`51.7`** | Weak rotational / strong linker-enriched |
| **`SBS9`** | Pol-eta SHM (B-NHL/CLL) | `114k` | `58.3k` | `28.9k` | `26.8k` | **`17.0`** | Blood tissue-matched comparator (`GSE36979` LCL) |
| **`SBS5` / `SBS40` / `SBS3`** | Clock-like / HRD | `5.18M` / `2.00M` / `984k` | `2.65M` / `1.02M` / `503k` | `1.31M` / `506k` / `249k` | `1.22M` / `469k` / `231k` | **`669`** / **`286`** / **`162`** | **FLAT / NULL ROTATIONAL CONTROLS** |
| **`SBS12` / `MMRd_pool`** | Liver TCR / MSI (`6+15+21+26+44`) | `71.3k` / `578k` | `36.5k` / `296k` | `18.1k` / `147k` | `16.8k` / `136k` | **`26.0`** / **`15.9`** | **FLAT / WEAK ROTATIONAL CONTROLS** |

*Critical Track-1 Traps Caught:* (1) `SBS10a/b` (POLE) is TCGA-US controlled-only in PCAWG (`0`/`9` open local `P70` muts); (2) solo `SBS7b` collapses under `P>=0.70` due to `SBS7a` overlap (pool `SBS7a+7b`); (3) stratify `SBS4` Liver vs. Lung so 19 lung donors don't drag `N_eff` to `8.7`; (4) pool `MMRd` (`SBS6+15+21+26+44`) to clear `N_eff=15.9`.

### 1.2 Track 1 Reserve Catalog (Not Staged Immediately)
| Dataset / Study | Accession / URL | Access | Est. Size / Cohort | Future Value |
|---|---|---|---|---|
| **ICGC Legacy Release 28 Open S3** | `s3://icgc25k-open/release_28/Projects/` (`--endpoint-url https://object.genomeinformatics.org --no-sign-request`; `LUSC-KR`, `LUSC-CN`, `COCA-CN`, `GACA-CN`, `MELA-AU`, `ESAD-UK`) | **OPEN (Anonymous S3)** | `~100–500 MB`/project | Top open supplement to add **POLE (`SBS10a/b`)**, **Lung `SBS4`**, and **`SBS22` (AA)**! |
| **COSMIC Whole-Genome Screens** | `https://cancer.sanger.ac.uk/cosmic/download` | **OPEN (Academic login)** | `~2–5 GB` (`hg38`) | Broad published WGS aggregation (requires deduplication + `SigProfilerAssignment`). |
| **ICGC-ARGO Open-Filter VCFs** | `https://platform.icgc-argo.org/` | **OPEN (Free account)** | Variable (`hg38`) | Post-PCAWG open slices of Mutographs cohorts. |
| **BBGLab Pich 2018 Companion Repo** | `https://bitbucket.org/bbglab/nucleosome-periodicity` | **OPEN** | `<100 MB` | Exact reference sign convention for minor-groove-in vs. minor-groove-out comparison. |
| **Valouev 2011 CD4+ / In Vitro MNase** | `GSE25133` (`hg18 → hg38`) | **OPEN** | `~2–5 GB` | Unique human *in vitro* reconstituted vs. *in vivo* CD4+ MNase pair! |
| **ENCODE SYDH GM12878 / K562 MNase** | `GSE35586` (`hgdownload.cse.ucsc.edu/.../wgEncodeSydhNsome*.bigWig`) | **OPEN** | `~1.5–2.5 GB`/track | Classic ENCODE blood-lineage MNase comparators. |
| **Mieczkowski 2016 K562 MNase Titration** | `GSE78984` (`hg19 → hg38`) | **OPEN** | `~2–4 GB` | Low vs. high MNase digestion sensitivity check. |
| **Yazdi 2015 H1/H9 hESC MNase** | `GSE49140` (`hg19 → hg38`) | **OPEN** | `~1–3 GB` | Human pluripotent stem-cell reference (human counterpart to mouse `GSE82127`). |
| **Stergachis 2020 Fiber-seq (K562/GM12878)** | `GSE146942` (`hg38`) | **OPEN** | `~5–20 GB` | Zero-MNase, single-molecule PacBio HiFi human nucleosome footprints! |
| **Schep 2015 NucleoATAC / NOMe-seq** | `GSE65360` (GM12878), `GSE21823` (IMR90 lung), `GSE58638` (HCT116 colon) | **OPEN** | `~0.5–5 GB` | Zero-MNase enzymatic & ATAC chromatin footprints in lung & colon. |
| **Schones 2008 CD4+ T-Cell MNase** | `GSE10437` (`hg18 → hg38`) | **OPEN** | `~1–2 GB` | Resting vs. activated primary T-cell chromatin. |
| **Hartwig Medical Foundation (HMF)** | `hartwigmedicalfoundation.nl` (~5,000+ metastatic WGS) | **CONTROLLED (DAR)** | Multi-TB GCP | Gold-standard metastatic validation if DAR filed later. |
| **Genomics England 100k / Mutographs / TCGA WGS** | `signal.mutationalsignatures.com` / `daco.icgc-argo.org` / `phs000178` | **CONTROLLED (TRE/DACO/dbGaP)** | Massive | Future institutional expansion; open summaries only. |

---

## Track 2: Retroviral & Transposable Element 1-bp Integrations + In Vitro Naked-DNA Controls

### 2.1 Primary Datasets (Immediate SANDBOX — All Verified Live HTTP 200)
1. **`GSE97973` — Human PFV Cellular + Massive Paired In Vitro Deproteinized Human DNA (Native `hg38`!)** *(Lesbats/Cherepanov/Engelman, Nat Commun 2017)*
   - **URLs:** Full tar `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97973/suppl/GSE97973_RAW.tar` (`75.4 MB`); naked control `GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz` (`67.5 MB`, `~3–4M` sites); 4 cellular lines WT+`R540Q` (`~250k–400k` sites, `~7.8 MB`).
   - **Schema & TSD:** Native `hg38` BED6 reporting the **exact central 2-bp step** of the 4-bp TSD (stranded). **Mask `[-12, +12] bp`**; check `BfaI` (`CTAG`) distance distribution.
2. **`GSE264152` + `GSE279615` — Massive Stranded Human HIV-1 WT + `CPSF6-KO` / `SETD2-KO` / `MLL1-KO`** *(Engelman/Singh lab, 2025–2026)*
   - **URLs:** `GSE264152_RAW.tar` (`160.3 MB`; 7 WT HEK293T reps `GSM8212892–898` = `17.8 MB`) + `GSE279615_RAW.tar` (`37.8 MB`; 4 WT + SETD2-KO + MLL1-KO).
   - **Schema & TSD:** `hg19 → hg38`, stranded 1-bp BED6 (`~1.2M–2.5M` WT unique sites → `DEV ~600k–1.3M`). **CRITICAL:** Verify `+2`/`-2` shift to base #3 of the 5-bp TSD on `DEV` `chr1` logo before analysis; **mask `[-12, +12] bp`**.
3. **`GSE310967` — Direct Biochemical Causal Ablation: Recombinant HIV-1, MVV & PFV Intasomes on Human-Histone Chromatin vs. Sonicated Naked DNA + Co-Mapped `H4(S47C)` Dyads** *(2026)*
   - **URLs:** `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE310nnn/GSE310967/suppl/GSE310967_{HIV1,MVV,PFV}_{Me0,Me3,Me3_LEDGF,Naked_sonicated}_merged_replicates_integrated_under150bp_from_fragmentation_site.psl.gz` (`1–7 MB` each; `~30 MB` total).
   - **Build / Split:** `sacCer3` (yeast DNA reconstituted with human histones; matches `splits/yeast_chrom_splits.tsv`!). Provides an exact **sonicated naked-DNA control for HIV-1 itself** alongside simultaneous H4(S47C) dyads!
4. **`LaFave et al. 2014` (`Sultana2019` mirror) + `GSE269015` — Human MLV Gammaretrovirus (WT + BET-Independent `W390A`)**
   - **URLs:** `https://raw.githubusercontent.com/retrogenomics/Sultana2019/master/datasets/others/published/mlv_k562_LaFave_et_al.bed` (`20.8 MB`, `~260k` unique stranded 4-bp TSDs, `hg19 → hg38`); `GSM8305113_IS_hg38_GFP.bed.gz` (`40 KB`, native `hg38`, WT vs. `W390A`). **Mask `[-12, +12] bp`**.
5. **`GSE245531` (`piggyBat`, `hg38`) + `GSE58744` (`Sleeping Beauty` & `piggyBac`, CD4+ T cells) — Human DNA Transposons**
   - **URLs:** `GSE245531_RAW.tar` (`4.9 MB`, native `hg38` stranded BED6, `~200k–350k` sites → `DEV ~100k–180k`); `GSE58744_RAW.tar` (`154 KB`, SB/PB ~10–15k each). **Controls MUST be unused genomic `TTAA`/`TA` sites**; **mask `[-12, +12] bp`**.
6. **`HGSVC3` Long-Read Polymorphic `Alu`/`L1` (`hg38`) + `Flasch 2019` *De Novo* `LINE-1`**
   - **URLs:** `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Variant_Calls/1.0/GRCh38/variants_GRCh38_sv_insdel_alt_HGSVC2024v1.0.vcf.gz` (`~20k–35k` 1-bp MEIs); Flasch 2019 Zenodo `8233858` (`~17k` *de novo* L1; note `9.89 GB` tar is mostly 1000× random controls — read `.docx` guide first; lightweight `1.6k` pilot in `Sultana2019`). Anchor on `5'-TTTT|AA-3'` ORF2p nick, **mask `[-15, +15] bp`**.

### 2.2 Track 2 Reserve Catalog (Not Staged Immediately)
| Dataset / Accession | Element(s) & Cell/Substrate | Est. N & Build | Open URL / Access | Future Value |
|---|---|---|---|---|
| **`GSE67730`** (Maskell *Nature* 2015) | PFV WT, **`IN K168E`**, **`P135E/T240E`** nucleosome-interface mutants + **naked human DNA** | `~1.5–2M` naked, `~150k` cell (`hg19`, `37.4 MB`) | `ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67730/suppl/GSE67730_RAW.tar` | Direct `hg19` replication + **nucleosome-interface mutant** causal test! |
| **`GSE264150`** (Engelman/Singh 2025) | HIV-1 WT + `SON`/`SRRM2` speckle KD in HeLa & U2OS | `~200k–400k` (`hg19`, `37.1 MB`) | `ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264150/suppl/GSE264150_RAW.tar` | HeLa-matched HIV-1 overlay directly onto `GSE296340` HeLa chemical dyads! |
| **`Wang et al. 2007`** (`Bushman2007.integ`) | HIV-1 in Jurkat T cells | `58,240` (`hg19`, `972 KB`) | `raw.githubusercontent.com/gui11aume/genome_structure_and_HIV_integration/master/analysis/hiv_datasets/Bushman2007.integ` | Classic historical positive control reproducing Wang 2007 10-bp periodicity! |
| **`GSE281026`** (2024) | HIV-1 in primary CD4+ T cells, HeLa, Jurkat | `~100k–200k` (`hg38`, `3.8 MB`) | `ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281026/suppl/GSE281026_RAW.tar` | Native `hg38` primary CD4+, **CAUTION: UNSTRANDED `.`** (phase blur unless re-called from SRA). |
| **`GSE206255`** / **`GSE134382`** / **`GSE135295`** | HIV-1 microglia (`hg38`), primary CD4+ (Lucic), B-HIVE+LEDGIN (Vansant) | `2k–15k` each | GEO FTP | Cell-type & pharmacological LEDGIN perturbation comparisons. |
| **`RID v2.0`** (NCI) | Meta-database of HIV/MLV/HTLV/ASV (`>1M` sites) | `>1M` (`hg19`) | `https://rid.ncifcrf.gov/` (**reCAPTCHA web UI**, no bulk FTP) | Manual clinical-reservoir verification only. |
| **`SRP065157` / `SRP065607`** (Singh/Sowd) | HIV-1 WT, LEDGF-KO, CPSF6-KO | `~500k–1M` (raw SRA FASTQ) | Open SRA | Superseded by ready BEDs in `GSE264152`/`GSE279615`. |
| **`Kirk et al. 2016`** (*Nat Microbiol*) | HIV-1, HTLV-1, MLV, PFV, ASLV, MMTV + naked controls | `~100k–500k` | DOI `10.1038/nmicrobiol.2016.212` | Comparative retroviral panel (esp. HTLV-1 & ASLV). |
| **`GSE70676`** (MLV HSPC) | MLV in human HSPCs | `~30k–60k` (`hg19`, **unstranded**) | GEO FTP (`481 KB`) | Primary hematopoietic MLV comparator. |
| **`GSE87786`** (Ballandras-Colas 2017) | Sheep **MVV** cellular + **naked sheep DNA** | `~250k` naked, `~2k` cell (`oviAri3`, `5.1 MB`) | GEO FTP | Cross-species mammalian lentivirus + naked control. |
| **`De Jong 2014` / `GSE48606` / `GSE197237`** | Mouse ESC Sleeping Beauty, piggyBac, MMTV | `~10k–150k` (`mm9`/`mm10`) | PLOS/Figshare & GEO | Unselected mouse transposons paired with `GSE82127`! |
| **`PCAWG Retrotransposition`** (`syn21052009`) | Somatic cancer `L1`/`Alu`/`SVA` (2,954 tumors) | `~19,166` (`hg19`) | ICGC/Synapse | Somatic L1 complement to Flasch *de novo* L1. |
| **`Gangadharan 2010`** (`PMC3009821`) | Yeast **`Hermes`** *in vivo* (`360k`) vs. **naked DNA (`140k`)** | `~500k` (`sacCer`, `9.5 MB`) | `ncbi.nlm.nih.gov/pmc/articles/PMC3009821/bin/1016382107_sd01.xls` | Gold-standard yeast DNA transposon causal pair! |
| **`GSE33986` / `GSE337686` / `GSE97890–93`** | Yeast `Ty1` & `Ty3` LTR retrotransposons | `~10k–100k` (`sacCer`) | GEO FTP | Yeast nucleosome-targeting (`Ty1`) vs. tRNA-TSS (`Ty3`) contrast. |
| **`GSE263224` / `GSE263225`** | *Arabidopsis* `Tal1`/`Evade` retrotransposon | `~10k–50k` | GEO FTP | Plant CENH3-chromatin Tree-of-Life reserve. |

---

## Track 3: Pioneer vs. Non-Pioneer Transcription Factor Binding & In Vitro Nucleosome-SELEX

### 3.1 Primary Datasets (Immediate SANDBOX — All Verified Live HTTP 200)
1. **UniBind 2021 (`20220914`, `hg38` Robust `TFBS_per_TF`)** — Exact strand-oriented, DAMO/PWM-refined, CentriMo-QC'd motif centers!
   - **URL:** `https://unibind.uio.no/static/data/20220914/bulk_Robust/Homo_sapiens/damo_hg38_TFBS_per_TF.tar.gz` (**`1.47 GB`**, native `hg38`).
   - **Empirically Measured Whole-147bp-Valid Thinned `N_DEV` (from `chr5` benchmark):**
     - **Pioneers (all clear `N_DEV >= 5,000`):** `FOXA1` (`57k–80k+`), `GATA3` (`57k–70k+`), `ESR1` (`39k–55k+`), `SPI1/PU.1` (`35k–45k+`), `NR3C1/GR` (`31k–45k+`), `CEBPA` (`26k–35k+`, `50.8%` rmsk), `POU5F1/OCT4` (`18k–22k+`, `16.1%` LTR), `ASCL1` (`13k–15k`), `TP53/p53` (`12k–20k` all-76 ds), `SOX2` (`9k–14k` all-21 ds), `KLF4` (`9k–11k`), plus `FOXA2` (`25k+`) & `CEBPB` (`40k+`).
     - **Translational Organizer:** `CTCF` (`51k–65k+`).
     - **Non-Pioneer NDR Controls:** `MAX` (`44k–55k+`), `YY1` (`28k–35k+`), `MYC` (`27k–35k+`), `CREB1` (`19k–23k+`), `SP1` (`18k–20k+`), `NRF1` (`7k–10k`). *(Drop solo `ELK1` [`~2.3k`] or pool with `ELF1`/`GABPA`.)*
2. **JASPAR 2024 `hg38` Per-Motif Tracks (1:1 Matched Unbound Negative Controls)**
   - **URL:** `https://mencius-pub.uio.no/JASPAR/JASPAR_TFBSs/2024/hg38/<MATRIX_ID>.tsv.gz` (`5–166 MB` per TF; `~1.2 GB` for ~20 TFs).
   - **Protocol:** Sites `>= 500 bp` from any UniBind/ReMap peak, whole-147bp valid, `D_min=200 bp` thinned, matched 1:1 on `(PWM_score, GC_frac, A_count, distinct_3mer)` within `0.50 SD`.
   - **CRITICAL MOTIF-PERIODICITY GUARD:** `TP53` (`RRRCWWGYYY-RRRCWWGYYY`) has an intrinsic 10.0-bp `WW`/`SS` repeat inside its 20-bp motif! Always use **masked-support GLS (`|t| > 12–15 bp`)** + bound-vs-unbound subtraction + `GSE296340` physical dyad overlay!
3. **Already-Local ENCODE `hg38` ChIP-seq Cache (`0 MB` download):** 83 IDR narrowPeak BEDs in `/home/oliver/data/chip/_downloads/` (`FOXA1`, `FOXA2`, `CEBPB`, `CTCF`, `GATA1/2`, `HNF4A`, `SP1`, `YY1`, `CREB1`, `NRF1`, `MAX`, `ELK1`, `REST`) for single-cell-line & summit-vs-motif jitter cross-checks.

### 3.2 Track 3 Reserve Catalog (Not Staged Immediately)
| Dataset / Accession | Species & Assay | TFs Covered | Est. Size | Open URL / Notes |
|---|---|---|---|---|
| **NCAP-SELEX (`PRJEB22684`)** (Zhu *Nature* 2018) | Synthetic `lig147`/`lig200` in vitro nucleosome vs. free-DNA SELEX | 248 TFs incl. **`FOXA2`, `SOX2/11`, `GATA3/4/6`, `CEBPB`, `PAX7`, `FOXO1`** vs. **`CREB1`, `ELF1`, `ETV4`** + `Nucleosome-SELEX` *(NOTE: NO `TP53`, `FOXA1`, `KLF4`, `MYC`, `MAX`, `SP1`!)* | `456.5 GB` full (`~8–10 GB` targeted 9-TF subset) | ENA API `PRJEB22684`; gold-standard in vitro rotational binding test (Stage 1b/2). |
| **TP53/63/73 Pioneer-seq (`PRJNA1048449`)** (Wilson 2025) | In vitro 147-bp nucleosome Pioneer-seq | **`TP53`, `TP63`, `TP73`** (fills `PRJEB22684` gap!) | **`1.63 GB`** (18 runs) | ENA API `PRJNA1048449`; lightweight direct test of `p53` rotational binding! |
| **OSKM vs. Myc/Max Pioneer-seq (`PRJNA892950`)** (Buck lab) | In vitro nucleosome Pioneer-seq + MNase | **`OCT4`, `SOX2`, `KLF4`** vs. **`Myc/Max`** | `19.64 GB` (`~2–4 GB` subset) | ENA API `PRJNA892950`. |
| **Meers/Henikoff CUT&RUN (`GSE128499`)** | Human hESC→endoderm (`<120 bp` free vs. `>150 bp` intact nucleosome!) | `FOXA1/2`, `POU5F1`, `SOX2/17`, `GATA4`, `NANOG`, `CTCF` | `6.06 GB` | GEO FTP; isolates TF-bound intact nucleosomes directly in vivo! |
| **ReMap 2022 (`hg38`)** | 1,210 regulators (8,103 datasets) | Exhaustive union mask for unbound controls | `1.46 GB` (`nr`) | `https://remap.univ-amu.fr/storage/remap2022/hg38/MACS2/remap2022_nr_macs2_hg38_v1_0.bed.gz` |
| **Vierstra 2020 DNase Footprints** | Base-res footprints + archetype motifs (243 cell types) | `4.46M` consensus footprints (`hg38`) | `428 MB` | Zenodo `3905306`; antibody-free open-chromatin comparator. |
| **UniBind 2021 Permissive (Human) & Robust (Mouse)** | DAMO motif-centered TFBS | 268+ human (`1.61 GB`) / mouse `mm10` (`1.30 GB`) | `1.3–1.6 GB` | `unibind.uio.no/static/data/20220914/`; mouse pairs with mESC `GSE82127`! |
| **Zeitlinger mESC ChIP-nexus (`GSE137193`)** | 1-bp ChIP-nexus (`mm10 → mm9`) | mESC WT `Oct4`, `Sox2`, `Nanog`, `Klf4`, `Essrb`, `Pbx`, `Zic3` (**EXCLUDE 4 CRISPR-KO GSMs per Standing Rule #1!**) | `13.07 GB` | GEO FTP; ultra-high-res Stage-2 mESC comparator. |
| **Pugh Lab PCRP ChIP-exo (`GSE151287`) & CTCF (`GSE110681`)** | ChIP-exo 5.0 (K562) | **Only ~5% (~30–40 TFs) cognate-enriched** (`CTCF`, `NRF1`, `YY1`, `USF1`, `REST`) | `15.1 MB` | GEO FTP; validated subset comparator only. |
| **ChIP-Atlas 3.0 (`hg38`) & Soufi/Zaret OSKM (`GSE36570`/`GSE62777`)** | 300k+ ChIP experiments / 48h fibroblast OSKM reprogramming | Rare pioneers & early closed-chromatin OSKM | Multi-GB / ~hundreds MB | Backup & reprogramming closed-chromatin arm. |

---

## Track 4: Direct DNA Damage vs. Repair, DSBs, Plasma `cfDNA` Ends & Unmappable Germline Chromatin

### 4.1 Primary Datasets (Immediate SANDBOX — All Verified Live HTTP 200)
1. **Arm 4a — Direct UV Damage vs. Repair Phase-Shift (True 1-bp BEDs; Avoid 25-bp Binned GEO XR-seq `.bw`!):**
   - **`GSE119249`** (Mao 2018 *PNAS*, NHF1 **CPD-seq**, `hg19 → hg38`): Standalone 1-bp BEDs: `CPDs_UV_cellular.bed.gz` (`1,082 MB`, `N_dev ~ 1.5–3M` thinned), **`CPDs_UV_naked.bed.gz`** (`541 MB` — zero-nucleosome naked DNA control!), `CPDs_noUV_control.bed.gz` (`113 MB`).
   - **`GSE98025`** (Hu/Sancar 2017 *PNAS*, **HS-Damage-seq**, `hg19 → hg38`): Download 6 per-GSM 1-bp BEDs (`1.18 GB` total): NHF1 **CPD `0h` (`GSM2585687`, `180 MB`) vs. `24h` residual (`GSM2585693`, `95 MB`)** (direct repair-induced rotational phase-shift test!), plus **GM12878 CPD cell vs. naked** (`282/375 MB`) and **6-4PP cell vs. naked** (`70/176 MB` — strong CPD rotational vs. weak 6-4PP internal contrast!).
2. **Arm 4b — 1-bp DNA Double-Strand Breaks (Zero CRISPR):**
   - **`GSE136943`** (Gittens/Neale 2019 *Nat Commun*, human RPE-1 **TOP2 CC-seq**, `hg19 → hg38`): Standalone 1-bp covalent cleavage maps (`Asyn_VP16` `742 MB` vs. `Asyn_UT` `555 MB`, plus `G1_VP16`/`G1_UT` `36 MB` — avoids END-seq resection smearing!). **Mask `[-6, +6] bp`** TOP2 motif; filter 4-bp Watson/Crick staggered pairs.
   - **`GSE84689`** (Lange/Keeney 2016 *Cell*, mouse **SPO11-oligo**, `mm10`, matches locked mouse split!): `GSM2247727_B6_total_raw.txt.gz` (`61.7 MB`, `DEV ~50k–200k` thinned sites across `~7,300` hotspots) + `Atm-/-` controls. Mask `[-4, +4] bp` SPO11 motif & stratify PRDM9 motifs.
3. **Arm 4c — Ultra-Deep Plasma `cfDNA` Cleavage Ends (Native `hg38`, Tabix-Streamable `DEV`-Only!):**
   - **FinaleDB — Snyder 2016 (`GSE71378`):** `EE86217` (`BH01`, `1.06B` frags, `5.31 GB` total → **`~2.7 GB` `DEV`-only HTTPS tabix stream!**), `EE86274` (`IH01`), `EE86275` (`IH02`) from `https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz` (+ `.tbi`).
   - **Built-in Controls:** Short intra-core (`100–150 bp`) vs. mononucleosome (`160–175 bp`) fragments; **`5′` end only** (avoids 3′ end-repair fill-in); **mask `[-4, +4] bp` / 4-mer end-motif conditioning** (`DNASE1L3` `CCNN` vs. `DNASE1` `TNNN` vs. `DFFB` `A/GNNN`!) + fragment midpoints!
4. **Arm 4d — Unmappable Germline Chromatin (Sperm vs. Oocyte!):**
   - **Zero-Download Local Smoke Ready Now:** `/home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz` (`345 MB`, strictly `DEV` `chr22`, `~400–500k` `AC=1` singletons!) + `roulette_chr22.tsv.gz` (`385 MB` mutability baseline!). *(Strictly guard against `chr18`/`chr20` in the same folder!)*
   - **CEPH 3-Gen Phased `dnSNVs`** (`https://raw.githubusercontent.com/quinlan-lab/ceph-dnm-manuscript/master/data/third_gen.dnms.txt`, `3.14 MB`, `24,975` DNMs phased **paternal sperm [~90% protamine] vs. maternal oocyte [100% histone]**!) + **`denovo-db` non-SSC WGS** (`7.73 MB`, filter `SequenceType=="genome"` only — NEVER mix WES!) + full 11 `DEV` chroms of **1000G NYGC 30×** (`~11–13 GB` when scaling beyond `chr22`).

### 4.2 Track 4 Reserve Catalog (Not Staged Immediately)
| Dataset / Accession | Organism & Assay | Access & Build / Size | Future Scientific Value |
|---|---|---|---|
| **`GSE103487` + `GSE162125`** (Wyrick) | NHF1 0h CPD-seq + deep naked DNA (`Cdipy` separated) | Open GEO (`1.15 GB`, `hg19`, 1-bp `.wig.gz`) | Direct replicate of `GSE119249` with explicit `Cdipy` link to melanoma `SBS7a`. |
| **`GSE67941` / `GSE76391`** (Sancar XR-seq) | NHF1 + `XPC-/-` + `CSB-/-` CPD/6-4PP XR-seq | Open SRA (`10–30 GB` raw FASTQ; GEO `.bw` are **25-bp binned!**) | True 1-bp excised-oligo XR-seq separating GGR vs. TCR (Stage 2 AWS). |
| **`GSE82213` / `GSE97675`** (Sancar) | Human Cisplatin Damage-seq & BPDE-dG tXR-seq | Open GEO/SRA (`hg19`) | Links smoking (`SBS4`) & cisplatin adducts to nucleosome repair geometry. |
| **`GSE79977` / `GSE98031`** (Wyrick Yeast) | Yeast 1-bp CPD-seq (`rad16Δ`, `279 MB`) & NMP-seq BER (`403 MB`) | Open GEO (`sacCer3`, 1-bp `.wig.gz`) | Cross-species NER (`rad16Δ`) vs. BER (`Mag1`) on yeast nucleosomes! |
| **`GSE138846`** (*Drosophila* XR-seq) | *Drosophila* S2 early CPD XR-seq | Open GEO (`1.3 GB`, `dm6`) | Insect NER chromatin Tree-of-Life bridge. |
| **`GSE99194` / `GSE129524` / `GSE136365`** | Human Nalm-6/MCF7/HCT116 (± `RAD21-AID`) END-seq & sBLISS (`hg38`) | Open GEO (`230–340 MB`/file) | Cohesin-ablation & endogenous DSB translational comparators (note END-seq resection smearing). |
| **`GSE78172`** (DSBCapture) & **`GSE167259`** (SAR-seq) | Keratinocyte endogenous DSBs / post-mitotic neuron SSBs | Open GEO (`12.8 GB` / `109 GSMs`) | Replication-free neuronal SSB repair & endogenous breaks. |
| **`GSE85253`** (S1-seq) / **`GSE26449`** (Yeast SPO11) / **`GSE134225`** (GLOE-seq) | Yeast 1-bp resection (`sacCer2`!), SPO11 (`20 MB`), Okazaki ends | Open GEO (`sacCer2`/`sacCer3`) | Direct zero-liftOver pairing with `GSE36063` yeast chemical dyads! |
| **FinaleDB 295 Healthy Plasma Runs** (Cristiano 2019 DELFI) | 298 healthy human plasma WGS runs (`hg38` tabix S3) | Open S3 (`~1 GB`/donor) | Gives `N_donors >= 30–298` for donor-cluster CIs + cancer vs. healthy tissue phase! |
| **`EGAS00001003174/3514/4342`** (Lo/Jiang) | *Dnase1l3-/-*, *Dffb-/-*, *Dnase1-/-* cfDNA | **CONTROLLED (EGA DAC)** | Causal genetic nuclease-KO dissection (use end-motif stratification in SANDBOX meanwhile). |
| **`gnomAD v4.1` Genomes Sites VCF** (`76,215` WGS) | `~300M+` autosomal `AC=1` singletons (`hg38`) | Open AWS S3 (`chr22 = 8.7 GB`; 11 `DEV` chroms `~250 GB` → **AWS Spot**) | Ultimate germline statistical power (`150M+` `DEV` singletons). |
| **Halldorsson 2019 (`200.7k` `hg38`) / Jónsson 2017 (`108.8k`) / An 2018 (`255k`) / Goldmann 2016 / Kessler 2020 / Gene4Denovo2** | Phased paternal vs. maternal WGS `dnSNVs` | Open via journal SI / browser (`4–30 MB`) | Expands maternal oocyte `DEV` `dnSNVs` from `~2.5k` (CEPH) to **`~20k+`**! |
