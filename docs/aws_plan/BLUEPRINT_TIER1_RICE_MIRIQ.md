# Stage-0 AWS EC2 Spot Engineering & Cost Blueprint — Tier 1 #1: Rice `MiRiQ` Pure-`M1` `MNU` (`PRJDB13293` + `IRGSP-1.0` MNase-seq)

> **Binding Track Disposition:** **`STOP_AT_INVENTORY`** *(RETAINED — ZERO PAID AWS COMPUTE AUTHORIZED; NO SUPERSEDING LOCK ACTIVE YET).*
> Lifting `STOP_AT_INVENTORY` requires: (a) an explicit written **O.J.R. ruling** on superseding registration scope for `PRJDB13293`, (b) a **formal superseding lock JSON** (with SHA256 hashes) replacing the standby 3-way partition in [tol_rice_miriq_feasibility.md](../tol_rice_miriq_feasibility.md), (c) review of the [Chromosome Exposure Ledger](#32-chromosome-exposure-ledger-and-prior-seal-conflict-disclosure-b2) below, and (d) live timestamped `aws ec2 describe-spot-price-history` quotes before any spending authority.
>
> **Programmatic Audit Script:** [aws_plan_rice_miriq_sizing.py](../../investigations/tree_of_life/aws_plan_rice_miriq_sizing.py) (`schema_version = aws_plan_rice_miriq_sizing_v2`, `script_sha256 = de89c49a42bec7af27c284fad7982ab343587d99e5694966d3d1e42873717d8d`, `OMP_NUM_THREADS=1`, `python3 -O` [`python_optimize_flag = 1`], runtime-verified `0` AST `assert` statements, peak RSS `35.3 MB` `< 250 MB`, elapsed `18.2 s`, `25` HTTP requests [`21` HEAD, `4` GET, `4` transient retry failures], `562,977` total HTTP GET bytes downloaded, `0` sequencing GET URLs, `0` FASTQ/BAM/SRA writes; *runtime audit fields are bounded strictly to this single Stage-0 metadata sizing run and do not certify independent Git history or external compute runs*).
> **Machine-Readable Artifact:** [aws_plan_rice_miriq_sizing.json](../../results/aws_plan_rice_miriq_sizing.json) (1:1 parity with every number and table below).
> **Prior Feasibility Context:** [tol_rice_miriq_feasibility.md](../tol_rice_miriq_feasibility.md) (`STOP_AT_INVENTORY` upheld in Pass 38, `Steer 166 [WORDING]`): processed MiRiQ GFF3s and Zenodo `13373529` are positives-only lists with zero callable denominators and confirmed singleton pre-filtering (`0` multi-sample sites across all 4 releases). Rebuilding per-plant `DEV`-only callable `G:C` denominators and unfiltered candidate het SNVs directly from raw `PRJDB13293` WGS reads on AWS EC2 Spot is the sole rigorous rescue path.

---

## Executive Summary

| Parameter | Phase 1 (`DRA014011` Pure `M1`) | Phase 1 Homogeneous Subset (`HiSeq X Ten`) | Phase 2 (`NIM 1–496` Pure `M1` Leaves) |
|---|---|---|---|
| **Track Status** | **`STOP_AT_INVENTORY`** | **`STOP_AT_INVENTORY`** | **`STOP_AT_INVENTORY`** |
| **Runs / Unique `NIM` Plants** | **`266`** (`NIM 1–281`, `15` gaps in `1–24`) | **`167`** (`NIM 115–281`, `0` gaps) | **`481`** (`NIM 1–496`: `266` `DRA014011` + `215` `DRA016274`) |
| **Excluded Runs (`NIM 497–1383`)** | — | — | **`887`** runs excluded as **pooled M2 or later uncertified material** (`4,893.77 GB`, incl. `17` `M1`-labelled runs in `DRA018099`) |
| **Sequencing Platforms** | `100%` Illumina (`167` HiSeq X Ten, `70` NovaSeq 6000, `29` HiSeq 2500) | `100%` `HiSeq X Ten` (`151 bp` PE) | **`100%` Illumina (`0` `DNBSEQ-T7`!)**: `285` NovaSeq 6000, `167` HiSeq X Ten, `29` HiSeq 2500 |
| **Total Raw FASTQ Volume (Decimal / Binary)** | **`803.03 GB`** (`747.88 GiB`) | **`496.40 GB`** (`462.31 GiB`) | **`1,952.27 GB`** (`1,818.19 GiB`) |
| **Total Sequenced Bases / Median Raw Depth** | `2,266.49 Gb` (`21.35×` med, `13.91–51.15×`) | `1,412.43 Gb` (`21.17×` med, `13.91–51.15×`) | `5,242.68 Gb` (`26.07×` med, `13.91–82.23×`) |
| **Retained `DEV`-Only Compact Outputs (`5–15 MB`/plant + MNase)** | `3.16–4.79 GB` (`0` `VAULT_FINAL` records) | `2.17–3.30 GB` (`0` `VAULT_FINAL` records) | `5.31–8.02 GB` (`0` `VAULT_FINAL` records) |
| **Proposed `75/25` `IRGSP-1.0` Split (Pending O.J.R. Superseding Lock)** | **`DEV` `74.8412%` (`279.34 Mb`, `GC 43.5462%`)** | same | **`VAULT_FINAL` `25.1588%` (`chr03, chr05, chr12`; `93.90 Mb`, `GC 43.5632%`, `|ΔGC| = 0.0170 pp`)** |
| **Primary x86_64 NVMe Spot (`c6id.8xlarge`, `eu-west-2`, ENA `.fastq.gz`)*** | **`$45.03` base / `$92.52` cons-`2×` / `$136.46` stress** | **`$28.88` base / `$59.24` cons-`2×` / `$86.62` stress** | **`$101.11` base / `$208.29` cons-`2×` / `$309.93` stress** |
| **Lower-Cost x86_64 (`c6id.8xlarge` `us-east-1` / `c7i.8xlarge` `eu-west-2`)*** | `$37.75–$37.94` base / `$75.49–$77.37` cons-`2×` | `$24.21–$24.41` base / `$48.48–$49.54` cons-`2×` | `$84.70–$84.88` base / `$169.39–$174.13` cons-`2×` |
| **ARM64 Graviton3 NVMe Option (`c7gd.8xlarge`, `eu-west-2` / `us-east-1`)*** | `$32.07–$38.31` base / `$65.62–$78.47` cons-`2×` | `$20.60–$24.61` base / `$42.09–$50.33` cons-`2×` | `$71.78–$85.82` base / `$147.40–$176.33` cons-`2×` |
| **Tokyo x86_64 NVMe Spot (`c6id.8xlarge`, `ap-northeast-1`, DDBJ `.bz2`)*** | `$50.08` base / `$102.93` cons-`2×` / `$151.88` stress | `$32.08` base / `$65.82` cons-`2×` / `$96.33` stress | `$112.54` base / `$231.95` cons-`2×` / `$345.20` stress |
| **Wall Time (`4 × 32-vCPU` Fleet, Base, incl. Un-Divided Setup)** | **`16.90 h`** (`c6id`) / `15.25 h` (`c7i`) | **`11.10 h`** (`c6id`) / `10.07 h` (`c7i`) | **`37.12 h`** (`c6id`) / `33.30 h` (`c7i`) |

*\*All USD rates are **modelled estimates** derived from published AWS Linux On-Demand reference prices (`0.35×` base Spot, `0.70×` conservative `2×` Spot) with `10%` base / `15%` conservative & stress Spot interruption retry buffers and scenario-scaled EBS storage durations. Live timestamped `aws ec2 describe-spot-price-history` quotes are mandatory before spending authority.*

---

## 1. Programmatic ENA / DDBJ Run & Sample Metadata Audit (`PRJDB13293`)

Live query of the ENA Portal API (`accession=PRJDB13293`, secondary study `DRP010678`, `HTTP 200`, `4.413 s`) returns **`1,368` paired-end WGS runs** (`100% PAIRED`, `2` FASTQ files per run, `51,506,094,392` read pairs, `15,515.69 Gb` total bases, **`6,846.04 GB`** decimal / **`6,375.87 GiB`** binary across `NIM 1–1383` with `15` gaps at `NIM 5, 6, 10, 13–24`).

### 1.1 Zero Parental / WT Nipponbare Control Runs in `PRJDB13293`
- **`non_nim_runs_in_bioproject = 0`** and **`parental_or_wt_control_runs_in_bioproject = 0`** across all `1,368` runs in `PRJDB13293`. Every sequencing run in the BioProject is an MNU-treated `NIM` mutant line.
- **Implication for Variant Filtering (Avoiding MiRiQ's Singleton-Censoring Trap):** Because no unmutagenized parental Nipponbare WGS control exists inside `PRJDB13293`, standing parental polymorphisms (differences between the Kyushu Nipponbare stock and `IRGSP-1.0`) and systematic alignment artifacts must be removed via a **cohort-level standing-allele panel** (e.g., excluding `DEV` loci with cohort allele frequency `AF_cohort >= 5%` OR `>= 2` homozygous `1/1` carriers across the cohort), **NOT** by MiRiQ's `count == 1` singleton pre-filter. That removes shared stock polymorphisms while preserving genuine low-multiplicity (`k = 2, 3, ...`) MNU mutational recurrence. This filter is validated separately in [Stage B2](#52-stage-b2--separate-multi-plant-parental-and-recurrence-filter-check-510-plants-dev-only).

### 1.2 Full BioProject Submission Breakdown (`DRA014011`–`DRA023359`)

| Partition / Submission | Public Date | Runs (`NIM` Range) | Layout & Read Lengths (`bp`) | Instruments | Total FASTQ (Decimal GB / Binary GiB) | Per-Run FASTQ (Min / Med / Max GB) | Total Bases (`Gb`) | Raw Depth (Min / Med / Max) |
|---|---|---|---|---|---|---|---|---|
| **`DRA014011`** (`Phase 1`, pure `M1`) | `2023-10-22` | `266` (`NIM 1–281`) | `PAIRED` (`150`: 79, `151`: 167, `250`: 20) | HiSeq X Ten (`167`), NovaSeq 6000 (`70`), HiSeq 2500 (`29`) | **`803.03 GB`** (`747.88 GiB`) | `1.775 / 2.859 / 6.622` | `2,266.49` | `13.91× / 21.35× / 51.15×` |
| `DRA016274` (all runs; mixed `M1` + pooled `M2`*) | `2023-10-22` | `469` (`NIM 282–750`) | `PAIRED` (`150`: 469) | NovaSeq 6000 (`405`), DNBSEQ-T7 (`50`), HiSeq X Ten (`14`) | `2,521.36 GB` (`2,348.20 GiB`) | `2.364 / 5.465 / 11.803` | `6,549.91` | `16.46× / 38.05× / 82.23×` |
| `DRA018099` (`MiRiQ 2.0`, excluded) | `2025-06-02` | `433` (`NIM 751–1183`) | `PAIRED` (`150`: 433) | NovaSeq 6000 (`267`), HiSeq X Ten (`96`), DNBSEQ-T7 (`70`) | `2,713.09 GB` (`2,526.76 GiB`) | `3.315 / 6.326 / 12.481` | `5,096.25` | `16.11× / 34.17× / 54.58×` |
| `DRA023359` (`MiRiQ 3.0`, excluded) | `2026-10-16` | `200` (`NIM 1184–1383`) | `PAIRED` (`150`: 200) | NovaSeq 6000 (`200`) | `808.56 GB` (`753.03 GiB`) | `3.370 / 3.959 / 10.085` | `1,603.04` | `17.21× / 21.06× / 51.67×` |
| **Total `PRJDB13293`** | — | **`1,368`** (`NIM 1–1383`) | `PAIRED` (`150`: 1,181; `151`: 167; `250`: 20) | NovaSeq (`942`), HiSeq X (`277`), DNBSEQ-T7 (`120`), HiSeq 2500 (`29`) | **`6,846.04 GB`** (`6,375.87 GiB`) | `1.775 / 4.944 / 12.481` | **`15,515.69`** | `13.91× / 28.66× / 82.23×` |

*\*Critical Metadata Hygiene Discovery:* Although `DRA016274` ENA sample titles label all `469` runs as `M1`, `PMC10799713` Methods certifies that **only `NIM 1–496` are single-plant `M1` leaf DNA**, whereas **`NIM 497–750` (`254` runs in `DRA016274`, `1,372.11 GB`) are pooled `M2` material (`n = 6–10` seedlings/line)**.

### 1.3 Exact Phase 1 vs Phase 2 Pure-`M1` Partition & Platform Stratification
Cross-filtering `PRJDB13293` to the `PMC10799713`-certified pure `M1` leaf boundary (`NIM 1–496`) strictly excludes all `887` runs in `NIM 497–1383` (**pooled M2 or later uncertified material**). Because all `50` `DNBSEQ-T7` runs and `14` `HiSeq X Ten` runs in `DRA016274` fall inside `NIM 497–750`, **Phase 2 (`481` pure `M1` plants) is `100%` Illumina with zero `DNBSEQ-T7` runs**:

| Analysis Tier / Partition | Runs (`NIM` Range) | Submission Breakdown | Platform Breakdown (`runs`, `share%`, `GB`, `med depth`, `read len`) | Total FASTQ (GB / GiB) | Per-Run FASTQ (Min / Med / Mean / P90 / Max GB) | Total Bases (`Gb`) |
|---|---|---|---|---|---|---|
| **Phase 1 (`DRA014011` Pure `M1`)** | **`266`** (`NIM 1–281`) | `DRA014011` (`266`) | • `HiSeq X Ten`: `167` (`62.78%`, `496.40 GB`, `21.17×`, `151 bp`)<br>• `Illumina NovaSeq 6000`: `70` (`26.32%`, `225.89 GB`, `22.76×`, `150 bp`)<br>• `Illumina HiSeq 2500`: `29` (`10.90%`, `80.73 GB`, `18.22×`, `150`/`250 bp`) | **`803.03 GB`** (`747.88 GiB`) | `1.775 / 2.859 / 3.019 / 4.050 / 6.622` | **`2,266.49`** |
| **Phase 1 Homogeneous Subset (`HiSeq X Ten`)** | **`167`** (`NIM 115–281`) | `DRA014011` (`167`) | • `HiSeq X Ten`: `167` (`100.0%`, `496.40 GB`, `21.17×`, `151 bp`) | **`496.40 GB`** (`462.31 GiB`) | `1.775 / 2.809 / 2.972 / 4.008 / 6.622` | **`1,412.43`** |
| **Phase 2 Increment (`DRA016274`, `NIM 282–496`)** | **`215`** (`NIM 282–496`) | `DRA016274` (`215`) | • `Illumina NovaSeq 6000`: `215` (`100.0%`, `1,149.24 GB`, `33.43×`, `150 bp`) | **`1,149.24 GB`** (`1,070.32 GiB`) | `3.233 / 4.827 / 5.345 / 7.932 / 11.803` | **`2,976.19`** |
| **Phase 2 Total (`NIM 1–496` Pure `M1` Leaves)** | **`481`** (`NIM 1–496`) | `DRA014011` (`266`) + `DRA016274` (`215`) | • `Illumina NovaSeq 6000`: `285` (`59.25%`, `1,375.14 GB`, `30.38×`, `150 bp`)<br>• `HiSeq X Ten`: `167` (`34.72%`, `496.40 GB`, `21.17×`, `151 bp`)<br>• `Illumina HiSeq 2500`: `29` (`6.03%`, `80.73 GB`, `18.22×`, `150`/`250 bp`) | **`1,952.27 GB`** (`1,818.19 GiB`) | `1.775 / 3.642 / 4.059 / 6.853 / 11.803` | **`5,242.68`** |
| **Excluded (`NIM 497–1383` — pooled M2 or later uncertified material)** | **`887`** (`NIM 497–1383`) | `DRA016274` (`254`) + `DRA018099` (`433`) + `DRA023359` (`200`) | `NovaSeq 6000` (`657`), `DNBSEQ-T7` (`120`), `HiSeq X Ten` (`110`) | **`4,893.77 GB`** (`4,557.68 GiB`) | `2.364 / 5.699 / 5.517 / 6.949 / 12.481` | **`10,273.01`** |

- **Audit Note on Excluded `DRA018099` `M1`-Labelled Runs (`B2`):** The `887` excluded runs (`NIM 497–1383`, `4,893.77 GB`) are canonically described as **pooled M2 or later uncertified material**. Specifically, `17` runs in `DRA018099` (`NIM 751–767`, `162.14 GB`, all `Illumina NovaSeq 6000`) carry `"M1 plant"` in their ENA sample titles; because `DRA018099` was released on `2025-06-02` (post-`PMC10799713` `MiRiQ 2.0`) without peer-reviewed Methods certifying `M1` leaf vs pooled `M2` DNA, all `17` remain strictly excluded (`481 + 887 = 1,368` exact partition conservation).
- **Mandatory Batch Stratification Covariates for Downstream Analysis:**
  1. `submission_accession` (`DRA014011` vs `DRA016274`),
  2. `instrument_model` (`HiSeq X Ten` vs `Illumina NovaSeq 6000` vs `Illumina HiSeq 2500`; `0` `DNBSEQ-T7`),
  3. `inferred_read_length_bp` (`150 bp` / `151 bp` vs `20` runs at `250 bp` on `HiSeq 2500` in `DRA014011`),
  4. `per_plant_callable_depth_and_breadth` (raw coverage spans `13.91×–51.15×` in Phase 1 and `13.91×–82.23×` in Phase 2),
  5. `library_prep_era` (`TruSeq Nano` vs `NEBNext Ultra II FS` across 2022–2023 submissions).

### 1.4 Live Ingress Mirror Verification & Direct `.fastq.gz` Streaming Mandate (`B11`)
HTTP `HEAD` probes confirmed live `HTTP 200` reachability across ENA, DDBJ, and AWS Open Data S3 for both `DRA014011` and `DRA016274`:

| Mirror / Endpoint | Closest AWS Region | Sample `DRA014011` (`DRR362068` / `NIM 83`) | Sample `DRA016274` (`DRR464526` / `NIM 385`) | Operational Policy (`B11`) |
|---|---|---|---|---|
| **ENA HTTPS (`.fastq.gz`)** | `eu-west-2` (also usable from `us-east-1`) | `HTTP 200` — R1 `1,426.87 MB` + R2 `1,427.94 MB` = **`2,854.81 MB`** | `HTTP 200` — R1 `2,415.18 MB` | **MANDATED PRIMARY SOURCE:** Direct `.fastq.gz` streaming with `tee >(sha256sum)`, smallest payload, zero `.sra` unpacking temp explosion. |
| **DDBJ HTTPS (`.fastq.bz2`)** | `ap-northeast-1` | `HTTP 200` — R1 `1,506.94 MB` + R2 `1,648.21 MB` = **`3,155.15 MB`** (`+10.5%` vs ENA gz) | `HTTP 200` — R1 `2,589.78 MB` (`+7.2%` vs ENA gz) | **DIRECT-STREAM FAILOVER:** Larger payload, `+0.03 vCPU-h/Gb` `bzip2` overhead, higher Tokyo Spot pricing. |
| **AWS Open Data (`s3://sra-pub-run-odp`)** | `us-east-1` (`x-amz-bucket-region` verified) | `HTTP 200` — `.sra` **`2,565.21 MB`** | `HTTP 200` — `.sra` **`4,999.77 MB`** | **FORBIDDEN BY DEFAULT (`B11`):** `prefetch`/`fasterq-dump` `.sra` unpacking is prohibited unless an extra `5×–7×` temp NVMe budget per plant (`236.1–330.5 GB` extra for `4` max-size runs) is explicitly provisioned and benchmarked per NCBI `sra-tools` storage guidance. |

---

## 2. Reference Genome (`IRGSP-1.0`) & Nipponbare PE MNase-seq Assets

All URLs and exact byte counts below were verified live via HTTP `HEAD` / ENA API during this audit (zero local rice reference exists under `/home/oliver/data/`):

### 2.1 `IRGSP-1.0` Reference & RepeatMasker Files

| Asset | Live Verified URL | HTTP | Exact Bytes | Size (Decimal MB / Binary MiB) | Usage Role |
|---|---|---|---|---|---|
| **NCBI RefSeq `IRGSP-1.0` FASTA (`.fna.gz`)** | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_genomic.fna.gz` | `200` | `118,932,090` | **`118.93 MB`** (`113.42 MiB`) | Primary archival `IRGSP-1.0` FASTA (normalize `NC_029256.1`–`NC_029267.1` → `chr01`–`chr12` via assembly report). |
| **NCBI RefSeq RepeatMasker (`_rm.out.gz`)** | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_rm.out.gz` | `200` | `13,122,624` | **`13.12 MB`** (`12.51 MiB`) | Official `IRGSP-1.0` RepeatMasker overlay for callable-`G:C` repeat stratification. |
| **NCBI RefSeq Assembly Report** | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_assembly_report.txt` | `200` | `6,552` | `0.01 MB` (`0.01 MiB`) | Authoritative RefSeq/GenBank ↔ `chr01`–`chr12` accession map. |
| NCBI GenBank `GCA_001433935.1` FASTA (`.fna.gz`) | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/433/935/GCA_001433935.1_IRGSP-1.0/GCA_001433935.1_IRGSP-1.0_genomic.fna.gz` | `200` | `118,730,868` | `118.73 MB` (`113.23 MiB`) | Mirror fallback (`AP014957.1`–`AP014968.1`). |
| Ensembl Plants r60 `IRGSP-1.0` FASTA (`.fa.gz`) | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz` | `200` | `114,731,629` | `114.73 MB` (`109.42 MiB`) | Fast `eu-west-2` mirror fallback (`1`–`12` chromosome names). |
| MiRiQ JBrowse2 `IRGSP-1.0` FASTA (uncompressed) | `https://miriq.agr.kyushu-u.ac.jp/jbrowse2/IRGSP-1.0_genome.fasta` | `200` | `379,466,370` | `379.47 MB` (`361.89 MiB`) | Exact `chr01`–`chr12` FASTA used by MiRiQ (rate-limited host; prefer NCBI/Ensembl on AWS). |
| MiRiQ Repeat Unit GFF3 (`.gff.gz`) | `https://miriq.agr.kyushu-u.ac.jp/jbrowse2/irgsp1_repeat_unit.sorted.gff.gz` | `200` | `4,727,011` | `4.73 MB` (`4.51 MiB`) | Secondary repeat-unit cross-check track. |

### 2.2 Nipponbare Paired-End MNase-seq Physical Reference Datasets

| Dataset (BioProject / Paper) | Tissue & Cultivar | PE Runs | Layout & Read Length | Total Read Pairs / Bases | Total Raw FASTQ (GB / GiB) | Streaming Source (`B11`) | Engineering Role |
|---|---|---|---|---|---|---|---|
| **`GSE155267`** (`PRJNA649224`, Du et al. 2020, `PMC7658359`) | Vegetative seedling (`Nipponbare` WT) | **`2`** (`SRR12339295`: `4.864 GB`, `SRR12339296`: `2.572 GB`) | `PAIRED`, `150 bp` (`HiSeq 3000`) | `56,538,383` pairs (`16.96 Gb`) | **`7.44 GB`** (`6.92 GiB`) | Direct ENA `.fastq.gz` (zero `.sra` unpack) | **Primary physical PE MNase-seq map** (`MSU7` = `IRGSP-1.0`; remap raw PE reads for exact `1 bp` mononucleosome fragment midpoints; `~0.25` node-h on 32 vCPU). |
| **`GSE53027`** (`PRJNA230696`, Wu et al. 2014, `PMC4031139`) | 2-week vegetative seedling leaf (`Nipponbare`) | **`6`** (`SRR1043692`–`SRR1043697`, `2.930–3.052 GB` each) | `PAIRED`, `36 bp` (`GAII`) | `273,628,941` pairs (`19.70 Gb`) | **`18.00 GB`** (`16.76 GiB`) | Direct ENA `.fastq.gz` (zero `.sra` unpack) | **Secondary/replication PE MNase-seq map** (processed GEO tracks are `TIGR5`, so raw PE remap to `IRGSP-1.0` is mandatory; `~0.50` node-h on 32 vCPU). |

> **MANDATORY BIOLOGICAL TISSUE-MISMATCH CAVEAT:** Both `GSE155267` and `GSE53027` profile **vegetative seedling/leaf chromatin**, whereas `MiRiQ` MNU mutagenesis occurs in **single fertilized egg cells (`~18 h` post-anthesis)**. No published Nipponbare `SAM-seq` or fertilized-egg MNase-seq map exists. Physical MNase-seq anchoring can test rotational chromatin consistency **only at constitutive / tissue-invariant nucleosome arrays** and cannot validate egg-specific nucleosome positioning.

---

## 3. Prior Seals, Chromosome Exposure Ledger & Proposed `75/25` `IRGSP-1.0` Split (`B2`)

> **Binding Governance Status:** **`STOP_AT_INVENTORY`** (`STOP_AT_INVENTORY__SUPERSEDING_75_25_LOCK_PENDING_OJR_RULING`).
> Excludes organellar (`Mt`, `Pt`) and unplaced scaffolds (`373,245,519 bp` nuclear total, `162,550,069` GC bases, genome-wide `GC = 43.5504%`).

### 3.1 Exact `IRGSP-1.0` 12-Chromosome Lengths, NCBI GC Content & Prior-Seal Mapping

Exact chromosome lengths from `results/tol_stage0_rice_miriq.json` match NCBI Datasets v2 (`GCA_001433935.1/sequence_reports?role=assembled-molecule`, `HTTP 200`) on all `12/12` nuclear chromosomes:

| Chrom | GenBank / RefSeq | Length (`bp`) | Length (`Mb`) | Exact GC Count | Exact `GC%` | Size Rank (Desc) | Standby 3-Way Role (`tol_rice_miriq_feasibility.md`) | Proposed `75/25` Role (Pending O.J.R. Superseding Lock) |
|---|---|---|---|---|---|---|---|---|
| `chr01` | `AP014957.1` / `NC_029256.1` | `43,270,923` | `43.271` | `18,934,359` | `43.7577%` | `1` | `DEV_INSPECTED` | **`DEV`** (unchanged) |
| `chr02` | `AP014958.1` / `NC_029257.1` | `35,937,250` | `35.937` | `15,568,253` | `43.3207%` | `3` | `VAL_DEV_SEALED` | **`DEV`** *(requires O.J.R. superseding lock)* |
| **`chr03`** | `AP014959.1` / `NC_029258.1` | **`36,413,819`** | **`36.414`** | **`15,904,692`** | **`43.6776%`** | **`2`** | `VAULT_FINAL_SEALED` | **`VAULT_FINAL`** (unchanged) |
| `chr04` | `AP014960.1` / `NC_029259.1` | `35,502,694` | `35.503` | `15,701,553` | `44.2264%` | `4` | `DEV_INSPECTED` | **`DEV`** (unchanged) |
| **`chr05`** | `AP014961.1` / `NC_029260.1` | **`29,958,434`** | **`29.958`** | **`13,164,005`** | **`43.9409%`** | **`6`** | `VAL_DEV_SEALED` | **`VAULT_FINAL`** *(requires O.J.R. superseding lock)* |
| `chr06` | `AP014962.1` / `NC_029261.1` | `31,248,787` | `31.249` | `13,619,007` | `43.5825%` | `5` | `VAULT_FINAL_SEALED` | **`DEV`** *(requires O.J.R. superseding lock)* |
| `chr07` | `AP014963.1` / `NC_029262.1` | `29,697,621` | `29.698` | `12,915,559` | `43.4902%` | `7` | `DEV_INSPECTED` | **`DEV`** (unchanged) |
| `chr08` | `AP014964.1` / `NC_029263.1` | `28,443,022` | `28.443` | `12,337,781` | `43.3772%` | `9` | `VAL_DEV_SEALED` | **`DEV`** *(requires O.J.R. superseding lock)* |
| `chr09` | `AP014965.1` / `NC_029264.1` | `23,012,720` | `23.013` | `10,012,829` | `43.5100%` | `12` | `VAULT_FINAL_SEALED` | **`DEV`** *(requires O.J.R. superseding lock)* |
| `chr10` | `AP014966.1` / `NC_029265.1` | `23,207,287` | `23.207` | `10,106,611` | `43.5493%` | `11` | `DEV_INSPECTED` | **`DEV`** (unchanged) |
| `chr11` | `AP014967.1` / `NC_029266.1` | `29,021,106` | `29.021` | `12,446,497` | `42.8877%` | `8` | `VAL_DEV_SEALED` | **`DEV`** *(requires O.J.R. superseding lock)* |
| **`chr12`** | `AP014968.1` / `NC_029267.1` | **`27,531,856`** | **`27.532`** | **`11,838,923`** | **`43.0008%`** | **`10`** | `VAULT_FINAL_SEALED` | **`VAULT_FINAL`** (unchanged) |
| **Total** | `12` nuclear chromosomes | **`373,245,519`** | **`373.246`** | **`162,550,069`** | **`43.5504%`** | `1–12` | `4 / 4 / 4` (Active Standby) | **`9 DEV / 3 VAULT` (Proposed Only)** |

### 3.2 Chromosome Exposure Ledger and Prior-Seal Conflict Disclosure (`B2`)

Derived programmatically from `results/tol_stage0_rice_miriq.json` (`generated_utc = 2026-12-28T10:42:26.744969+00:00`):

- **`10.3 bp` Rotational Phase Outcomes Computed on ANY Chromosome (`chr01`–`chr12`):** **`0`** (`phase_calculations_performed = false`).
- **Chromosomes With `0` Variant Records Read (`8/12`):** **`chr02, chr03, chr05, chr06, chr08, chr09, chr11, chr12`** (excluded by the first-line `DEV`-only parser guard in `stage0_rice_miriq_inventory.py`; only chromosome length and NCBI GC counts were read).
- **Chromosomes Inspected Strictly for Track 1C Metadata/Schema Checks (`4/12` — `chr01, chr04, chr07, chr10`):**
  - `MiRiQ 0.0 / 1.0 / 2.0 / 3.0` `RAP_pmhigh.gff.gz`: `1,300` / `3,495` / `4,653` / `5,179` `DEV` rows parsed (`1,071` / `2,939` / `3,924` / `4,350` unique positions; `2,331` / `6,181` / `8,296` / `9,119` non-`DEV` rows dropped by guard).
  - `MiRiQ 0.0 / 1.0 / 2.0 / 3.0` `RAP_pmmoderate.gff.gz`: `17,826` / `50,924` / `68,729` / `76,520` `DEV` rows parsed (`14,817` / `42,329` / `57,090` / `63,551` unique positions; `32,065` / `89,194` / `120,386` / `133,940` non-`DEV` rows dropped by guard).
  - `MiRiQ 3.0` `RAP_pmmodifier.gff.gz` `256 KiB` slice (`chr01` only): `357` `DEV` rows (`95` unique sites).
  - Zenodo `13373529` `mnu_chr1.txt` `128 KiB` stream (`chr01` only): `5,188` `DEV` rows (`4,833` unique positions).
  - `IRGSP-1.0` `chr01` FASTA strand spot-checks (`6` coordinates) and `1` stock API schema example record (`chr01:1999088`).
- **Explicit Prior-Seal Reassignment Conflict:** [tol_rice_miriq_feasibility.md](../tol_rice_miriq_feasibility.md) still declares the standby 3-way partition (`DEV`: `chr01,04,07,10`; `VAL_DEV`: `chr02,05,08,11`; `VAULT_FINAL`: `chr03,06,09,12`) sealed. Moving previously sealed `VAL_DEV` chromosomes (`chr02, chr08, chr11`) and `VAULT_FINAL` chromosomes (`chr06, chr09`) into `75% DEV` — and placing `chr05` in `25% VAULT_FINAL` — **CANNOT take effect without BOTH (1) a written O.J.R. ruling on superseding registration scope for `PRJDB13293` AND (2) a formal superseding lock JSON with SHA256 hashes recorded in `splits/SPLIT_PROTOCOL.md`**. Until both are executed, `Rice MiRiQ` strictly retains **`STOP_AT_INVENTORY`**.

### 3.3 Deterministic Anti-Cherry-Picking Selection Rule & Exhaustive 220-Subset Audit
- **Algebraic Zero-Leak Size-Stride Rule:** Sort all `12` nuclear chromosomes by descending bp length (ranks `1..12`) and form the `4` size-stratified quartile-stride groups (`rank mod 4 ∈ {1, 2, 3, 0}`). Select the **UNIQUE** stride group strictly disjoint from the `4` Stage-0 previously inspected `DEV` chromosomes (`{chr01, chr04, chr07, chr10}`):
  - `rank ≡ 1 (mod 4)` (`chr01, chr06, chr08`, `27.5858%`): rejected (contains inspected `chr01`).
  - **`rank ≡ 2 (mod 4)` (`chr03, chr05, chr12`, ranks `2, 6, 10`)**: **UNIQUE ZERO-LEAK STRIDE GROUP (`0` overlap with prior `DEV`)**.
  - `rank ≡ 3 (mod 4)` (`chr02, chr07, chr10`, `23.8026%`): rejected (contains inspected `chr07, chr10`).
  - `rank ≡ 0 (mod 4)` (`chr04, chr09, chr11`, `23.4528%`): rejected (contains inspected `chr04`).
- **Joint Optimality Across All $\binom{12}{3} = 220$ Subsets (`56` zero-leak subsets):** **`VAULT_FINAL = {chr03, chr05, chr12}`** is simultaneously the #1 lowest `|ΔGC|` partition among all zero-leak 3-chromosome combinations within `±0.25 pp` of `25.00%`:

| Candidate Split | `VAULT_FINAL` Chroms (`3/12`) | `DEV` (`bp` / `%`) | `VAULT_FINAL` (`bp` / `%`) | `|VAULT% − 25%|` | `DEV` GC% vs `VAULT` GC% (`|ΔGC|`) | Zero-Leak vs Stage-0 `DEV`? | Reassigned From Prior Sealed → `DEV` |
|---|---|---|---|---|---|---|---|
| **Recommended (`rank ≡ 2 mod 4`)** | **`chr03, chr05, chr12`** | **`279,341,410`** (**`74.8412%`**) | **`93,904,109`** (**`25.1588%`**) | **`0.1588 pp`** | `43.5462%` vs `43.5632%` (**`0.0170 pp`**) | **YES (`0` overlap)** | `chr02, chr06, chr08, chr09, chr11` (requires O.J.R. lock) |
| Alt A (`bp`-min zero-leak) | `chr02, chr08, chr11` | `279,844,141` (`74.9759%`) | `93,401,378` (`25.0241%`) | `0.0241 pp` | `43.6663%` vs `43.2034%` (`0.4629 pp`) | YES (`0` overlap) | `chr03, chr05, chr06, chr09, chr12` (`27×` worse GC gap) |
| Alt B (strict subset of prior `VAULT_FINAL`) | `chr03, chr06, chr12` | `278,051,057` (`74.4955%`) | `95,194,462` (`25.5045%`) | `0.5045 pp` | `43.5846%` vs `43.4507%` (`0.1339 pp`) | YES (`0` overlap) | `chr02, chr05, chr08, chr09, chr11` (`+0.50 pp` bp error) |

---

## 4. Pre-Outcome `DEV`-Only Seal, Callable-vs-Caller Parity & Stream-and-Discard Architecture (`B3`, `B11`)

### 4.1 Per-Plant Zero-`VAULT_FINAL`-Outcome, Zero-Persistent-FASTQ/BAM Pipeline
Each `32 vCPU / 64 GB RAM` worker runs **`4` simultaneous pipelines × `8` threads = `32 vCPU` exact (ZERO thread oversubscription!)** on local NVMe (`/mnt/nvme/work/<DRR>/`, `c6id.8xlarge`/`c7gd.8xlarge`) or dedicated `350 GB` GP3 scratch (`/mnt/gp3/work/<DRR>/` on `400 GB` GP3 EBS, `c7i.8xlarge`):

1. **Separated One-Time Shared Prep (`1.00` node-h on `1` node) + Per-Node Setup (`0.50 h` on EVERY node — NOT divided by `N_nodes`):**
   - *Shared prep (runs once on 1 node, staged to S3):* Build normalized `IRGSP-1.0` `chr01`–`chr12` FASTA + `bwa-mem2 index` + `samtools faidx`, `genmap map -K 50 -E 0` (`k50 == 1.0`) BED, sorted RepeatMasker BED, `dev_chroms.bed` (`chr01,02,04,06,07,08,09,10,11`), and remap `GSE155267` WT PE (`7.44 GB`, `~0.25` node-h) / optional `GSE53027` PE (`18.00 GB`, `~0.50` node-h) via direct ENA `.fastq.gz`.
   - *Per-node setup (runs independently on every worker node):* OS/conda pinned-version verification + staging `IRGSP-1.0` reference/index (`~5.0 GB`) and locked `dev_chroms.bed` with SHA256 verification.
2. **Direct `.fastq.gz` Ingress With Streaming Raw-Input SHA256 (`B11`, `B12`):**
   - Stream R1 and R2 `.fastq.gz` directly from ENA HTTPS (or DDBJ `.fastq.bz2` failover) using **`curl --retry 5 ... | tee >(sha256sum > R1.fastq.gz.sha256) > R1.fastq.gz`** (and identically for R2), verifying both ENA `fastq_md5` and our locally computed raw SHA256 digests prior to deletion.
   - **Prohibition:** `prefetch` / `fasterq-dump` `.sra` unpacking is **FORBIDDEN** unless an explicit `5×–7×` temporary NVMe budget per plant is provisioned and benchmarked.
3. **Full-Reference Alignment, Sort, Markdup & IMMEDIATE `DEV`-Only BAM Filter (`B3`, `8` Threads/Plant):**
   - **Alignment pipe (`4` `bwa-mem2` + `2` `samtools sort` + `2` `samtools fixmate/markdup` = `8` threads exact):**
     `bwa-mem2 mem -t 4 -R "@RG\tID:<DRR>\tSM:<NIM>\tPL:ILLUMINA\tPU:<SUB>_<INST>" irgsp1.fa R1.fastq.gz R2.fastq.gz | samtools fixmate -@ 1 -m -u - - | samtools sort -@ 2 -m 1G -T /mnt/nvme/work/<DRR>/sort -u - | samtools markdup -@ 1 -T /mnt/nvme/work/<DRR>/md - /mnt/nvme/work/<DRR>/<DRR>.markdup.bam`
   - Aligning against the **full** `IRGSP-1.0` reference ensures reads originating from `chr03, chr05, chr12` cannot misalign onto `DEV` chromosomes.
   - **Immediately delete raw `.fastq.gz` files** after recording their streaming SHA256 digests.
   - **MANDATORY PRE-OUTCOME SEAL (`B3`):** Immediately index `<DRR>.markdup.bam` and **extract `DEV` chromosomes ONLY BEFORE ANY CALLING OR DEPTH EXTRACTION**:
     `samtools view -@ 2 -b -L dev_chroms.bed /mnt/nvme/work/<DRR>/<DRR>.markdup.bam > /mnt/nvme/work/<DRR>/<DRR>.dev.bam && samtools index -@ 2 /mnt/nvme/work/<DRR>/<DRR>.dev.bam && rm -f /mnt/nvme/work/<DRR>/<DRR>.markdup.bam /mnt/nvme/work/<DRR>/<DRR>.markdup.bam.bai`
   - **ZERO `VAULT_FINAL` (`chr03, chr05, chr12`) variant calls, depth values, or callable intervals are ever materialized, retained, or uploaded during `DEV` work.**
4. **`DEV`-Only Unfiltered Candidate Calling & Callable `G:C` Denominator Extraction (`8` Threads/Plant):**
   - *Calling (`4` threads, matched `--no-BAQ` & overlap rules):*
     `bcftools mpileup -B -f irgsp1.fa -R dev_chroms.bed -q 30 -Q 20 -d 8000 --ff UNMAP,SECONDARY,QCFAIL,DUP -a FORMAT/DP,AD,ADF,ADR -Ou <DRR>.dev.bam | bcftools call -mv -Oz -o <DRR>.dev.cand.vcf.gz && tabix -p vcf <DRR>.dev.cand.vcf.gz`
   - *`DEV` median depth (`2` threads):* `mosdepth -t 2 --no-per-base --flag 1796 --mapq 30 <DRR>.dev.qc <DRR>.dev.bam` → exact nuclear `DEV` median depth `M_DP_DEV`.
   - *Exact matched `DEV` callable BED (`2` threads):* Stream **`samtools depth -s -b dev_chroms.bed -q 20 -Q 30 -d 8000 -G 0x704 <DRR>.dev.bam`** (enforcing overlapping paired-end mate deduplication `-s`, `baseQ >= 20`, `MQ >= 30`, identical `-d 8000` cap, and `0x704` flag exclusion) into a run-length BED encoder emitting bgzipped intervals where `10 <= DP <= 3 * M_DP_DEV`.
   - **Pre-Upload Seal Assertion:** Programmatically verify that `chr03`, `chr05`, and `chr12` have **exact count `0` records** in both `<DRR>.dev.cand.vcf.gz` and `<DRR>.dev.callable_dp10_3xmed.bed.gz` before S3 upload!
5. **Immutable Manifest, Verified Upload & Immediate Scratch Purge:**
   - Emit `<DRR>.manifest.json` (raw streaming SHA256s + ENA MD5 checks + reference/mask/lock SHA256s + `DEV` output SHA256s + pinned tool versions + sanitized log SHA256), upload compact `DEV` outputs (`~5–15 MB`/plant) to private S3, verify checksum, and `rm -rf /mnt/nvme/work/<DRR>/`.
6. **One-Shot Post-Opus `VAULT_FINAL` Unseal (Separate Future Run Only):**
   - `VAULT_FINAL` (`chr03, chr05, chr12`) outcomes are materialized **ONLY** in a separate one-shot post-Opus confirmatory unseal run using the exact frozen pipeline, pinned tool versions, and locked manifests, filtering `-L vault_final_chroms.bed` immediately after full-reference alignment.

### 4.2 Mandatory Callable-vs-Caller Parity Unit Test (`B3`)
Executed programmatically on the `DRR362068` `DEV` slice **`chr01:1-5,000,000`** during Stage B1:
1. **Overlapping paired-end mate parity:** Verify `samtools depth -s` (do not double-count overlapping mates) matches `bcftools mpileup` default paired-end overlap handling.
2. **Base-quality & BAQ parity:** Verify `bcftools mpileup -B` (`--no-BAQ`) matches `samtools depth -q 20` identically (preventing silent BAQ downgrading of callable bases below `Q20`).
3. **Mapping-quality, flag & depth-cap parity:** Verify `MQ >= 30` (`-q 30` in `bcftools` vs `-Q 30` in `samtools depth`), flag exclusion `0x704` (`UNMAP,SECONDARY,QCFAIL,DUP` = `1796`), and identical max-depth cap `-d 8000`.
4. **Missing-genotype (`./.`) & `FORMAT/DP` agreement:** Run an all-sites `bcftools call -m` check over `chr01:1-5,000,000` confirming: (a) **`0` missing genotypes (`./.`)** at `G:C` bases inside the emitted callable BED (`10 <= DP <= 3 * M_DP_DEV`), and (b) **`>= 99.99%` exact 1:1 agreement** between `FORMAT/DP` and `samtools depth -s -q 20 -Q 30 -d 8000 -G 0x704`.

### 4.3 Exact Zero-Oversubscription Thread, RAM & Scratch Derivation (`B11`)
- **Concurrency & Thread Budget (`0` Oversubscription):** **`4` simultaneous pipelines × `8` threads = `32 vCPU` exact** (`4` `bwa-mem2` + `2` `samtools sort` + `2` `fixmate/markdup` during alignment; `4` `bcftools` + `2` `samtools depth -s` + `2` `mosdepth/bgzip` during calling/depth).
- **RAM Budget:** `4` plants × `8.0 GB` = **`32.0 GB` peak RSS** inside `64.0 GB` node RAM (`32.0 GB` OS/page-cache headroom).
- **Peak Scratch Derivation (`4 × 2.65 × plant_gb + 5.0 GB ref_index + spill`):**
  - Phase 1 median (`2.859 GB` + `15 GB` spill): **`50.3 GB`**
  - Phase 2 median (`3.642 GB` + `20 GB` spill): **`63.6 GB`**
  - Phase 2 `p90` (`6.853 GB` + `30 GB` spill): **`107.6 GB`**
  - Absolute worst case (`4` simultaneous max-size `11.803 GB` runs): base `4 × 2.65 × 11.803 + 5.0 = 130.1 GB`, plus **`50.0 GB`** `DEV`-extraction overlap & sort spill = **`180.1 GB`**:
    - On **`c6id.8xlarge` / `c7gd.8xlarge` (`1,900 GB` local NVMe)**: **`9.48%`** peak NVMe utilization.
    - On **`c7i.8xlarge` (EBS-only)**: explicitly sized **`400 GB` GP3 EBS (`350 GB` scratch + `50 GB` OS/logs)** → **`51.46%`** peak scratch utilization.
    - *Why `.sra` unpacking is forbidden:* Unpacking `.sra` via `prefetch`/`fasterq-dump` adds `5×–7×` temp storage (`236.1–330.5 GB` extra across `4` max-size runs), pushing worst-case scratch to `416–511 GB` and overflowing `c7i.8xlarge` GP3 scratch.

---

## 5. Separated Validation Benchmarks (Resource/Parity vs. Multi-Plant Recurrence, `B3` & `B11`)

### 5.1 Stage B1 — Single-Plant Resource, Scratch & Parity Benchmark (`DRR362068`, `DEV` Only)
- **Target Plant:** **`DRR362068`** (`NIM 83`, `SAMD00454023`, `DRX347969`, `Illumina NovaSeq 6000`, `PAIRED` `150 bp`, `26,383,895` read pairs, `7.915 Gb` bases, **`21.21×` raw coverage**, **`2.855 GB`** ENA `.fastq.gz`).
- **Scope:** Measures sustained direct `.fastq.gz` ingress MB/s, streaming raw SHA256 digests, per-stage CPU/wall minutes, whole-process peak RSS, peak NVMe/GP3 scratch high-water mark, compact `DEV` output size, `DEV` callable `G:C` fraction, callable-vs-caller parity unit test (`>= 99.99%` DP parity, `0` `./.`), and `0` `VAULT_FINAL` records. **Does NOT claim to validate multi-plant recurrence or parental filtering.**
- **Go / No-Go Gate:** Proceed to Stage B2 **ONLY IF**: (1) peak RSS `<= 14.0 GB/plant` (fits `4` plants cleanly in `64 GB`), (2) scratch high-water mark confirms `4`-plant concurrency inside local NVMe (or `350 GB` GP3 on `c7i`), (3) callable-vs-caller parity test passes (`>= 99.99%` exact DP parity, `0` `./.`), (4) `0` `VAULT_FINAL` records emitted, and (5) repriced Phase 1 Spot USD stays within O.J.R.'s approved ceiling.

### 5.2 Stage B2 — Separate Multi-Plant Parental and Recurrence Filter Check (`5–10` Plants, `DEV` Only)
- **Scope:** Separately authorized **only after Stage B1 clears and reprices**. Runs `5–10` `DRA014011` plants strictly on `DEV` chromosomes to validate cohort-level standing-polymorphism filtering (`cohort_AF >= 5%` or `>= 2` homozygous `1/1` carriers on `DEV`) vs. retention of genuine low-multiplicity (`k >= 2` het) MNU recurrence with balanced strand support (`ADF`/`ADR`) and `0` `VAULT_FINAL` records materialized.

---

## 6. Transparent AWS EC2 Spot Engineering & Cost Modeling (`B9`, `B10`)

### 6.1 Real EC2 Instance Catalog, Fleet Setup & Pricing Model
- **Real AWS EC2 Configurations (Verified in AWS EC2 Documentation):**
  - **`c6id.8xlarge`** (`x86_64` Intel Ice Lake AVX-512, `32 vCPU / 64 GB RAM / 1,900 GB NVMe / 12.5 Gbps`, `100 GB` GP3 OS EBS) — **Primary x86_64 NVMe configuration**.
  - **`c7gd.8xlarge`** (`arm64` AWS Graviton3, `32 vCPU / 64 GB RAM / 1,900 GB NVMe / 15 Gbps`, `100 GB` GP3 OS EBS) — Optional ARM64 cost-reduction candidate (requires Stage-B1 aligner parity check via `bwa-mem2` SIMDe or `bwa mem` before selection).
  - **`c7i.8xlarge`** (`x86_64` 4th Gen Xeon Sapphire Rapids AVX-512, `32 vCPU / 64 GB RAM / EBS-only + explicit 400 GB GP3 scratch / 12.5 Gbps`).
- **Base CPU & Fleet Overhead Equations (`B10`):**
  - `0.60 vCPU-h / Gb` on `c7i.8xlarge` (`0.29` `bwa-mem2` + `0.08` `fixmate/sort/markdup/DEV-filter` + `0.18` `bcftools -B` `DEV` call + `0.05` `samtools depth -s` / `mosdepth` / `sha256`); `1.12×` IPC factor for `c6id.8xlarge` (`0.672 vCPU-h/Gb`); `1.05×` modelled factor for `c7gd.8xlarge` (`0.630 vCPU-h/Gb`); `+0.03 vCPU-h/Gb` for DDBJ `.bz2` decompression; `0.85` parallel efficiency (`27.2` effective vCPUs across `4` pipelines × `8` threads).
  - **Setup NOT Divided by `N_nodes` (`4`-node fleet):** `shared_one_time_prep = 1.00` node-h (runs once on `1` node) + `per_node_setup = 0.50 h` (runs independently on **every** node = `4 × 0.50 = 2.00` node-h, total **`3.00` setup node-hours** and **`1.50 h` wall-time overhead** — never divided by `4`!).
  - **Retry & Scenario-Scaled EBS (`B10`):** `1.10×` (`+10%`) Spot retry buffer in base Spot; **`1.15×` (`+15%`)** Spot retry buffer + genuine **`2×` Spot hourly rate** in conservative-`2×` and stress (`1.5×` slower CPU + throttled `25 MB/s` aggregate ingress) scenarios. **EBS storage hours scale strictly to each scenario's actual total node-hours** (never reusing base EBS hours in stress scenarios!).
- **Pricing Disclaimer:** All USD figures are **modelled estimates** (`0.35×` base Spot, `0.70×` conservative `2×` Spot of published Linux On-Demand rates) and **require timestamped `aws ec2 describe-spot-price-history` evidence before spending authority**.

### 6.2 Aggregate Fleet Ingress Arithmetic & Sensitivity Grid (`B10`)

Exact required aggregate fleet ingress to remain CPU-bound on `4` nodes is computed directly as:
$$\text{AggregateIngress}_{\text{req}}\;(\text{MB/s}) = \frac{\text{TotalFASTQ\_GB} \times 1000}{\text{CPU\_WallHours}_{4\text{-node}} \times 3600}$$

- **Phase 1 (`803.03 GB`):** On `c7i.8xlarge` (`12.50 h` CPU wall time across `4` nodes), required aggregate ingress is **`17.85 MB/s`** (`4.46 MB/s` per node); on `c7gd.8xlarge` (`13.12 h`), **`17.00 MB/s`** (`4.25 MB/s`/node); on `c6id.8xlarge` (`14.00 h`), **`15.93 MB/s`** (`3.98 MB/s`/node).
- **Phase 2 (`1,952.27 GB`):** On `c7i.8xlarge` (`28.91 h`), **`18.76 MB/s`** (`4.69 MB/s`/node); on `c7gd.8xlarge` (`30.36 h`), **`17.86 MB/s`** (`4.47 MB/s`/node); on `c6id.8xlarge` (`32.38 h`), **`16.75 MB/s`** (`4.19 MB/s`/node).

| Cohort (`FASTQ GB` / `Bases Gb`) | `10 MB/s` (Throttled) | `17.85 MB/s` (P1 `c7i` Threshold) | `25 MB/s` (Stress Ingress) | `50 MB/s` | `100 MB/s` (Nominal 4-Node Fleet) | `200 MB/s` | `4`-Node CPU Wall (`c7i` / `c6id`) | Required Aggregate Ingress (`c7i` / `c6id`) |
|---|---|---|---|---|---|---|---|---|
| **Phase 1 (`266` plants: `803.03 GB` / `2,266.49 Gb`)** | `22.31 h` | **`12.50 h`** | `8.92 h` | `4.46 h` | **`2.23 h`** | `1.12 h` | `12.50 h` / `14.00 h` | **`17.85 MB/s`** / **`15.93 MB/s`** |
| **Phase 1 `HiSeq X Ten` (`167` plants: `496.40 GB` / `1,412.43 Gb`)** | `13.79 h` | `7.72 h` | `5.52 h` | `2.76 h` | **`1.38 h`** | `0.69 h` | `7.79 h` / `8.72 h` | **`17.70 MB/s`** / **`15.81 MB/s`** |
| **Phase 2 (`481` plants: `1,952.27 GB` / `5,242.68 Gb`)** | `54.23 h` | `30.38 h` | `21.69 h` | `10.85 h` | **`5.42 h`** | `2.71 h` | `28.91 h` / `32.38 h` | **`18.76 MB/s`** / **`16.75 MB/s`** |

### 6.3 Full Region & Instance Cost Matrix (Modelled USD — `4`-Node Fleet, Un-Divided Setup, Scenario-Scaled EBS)

#### Phase 1 — `DRA014011` (`266` Pure `M1` Plants, `803.03 GB` FASTQ, `2,266.49 Gb`, `3.16–4.79 GB` `DEV` Retained)

| Instance (`32 vCPU / 64 GB`) | Region & Direct Stream Source | Modelled Spot (`Base / 2×` $/h) | `4`-Node CPU Wall / Req. Agg. Ingress | Node-Hours (`Base / Cons-2× / Stress`) | Wall Hours (`Base / Stress`) | EBS+S3+Egress (`Base / Cons-2× / Stress` $) | **Total Base Spot ($)** | **Total Cons. `2×` Spot (+15% Retry, $)** | **Stress (`1.5× CPU + 2× Spot + 15% Retry`, $)** | On-Demand Ceiling ($) |
|---|---|---|---|---|---|---|---|---|---|---|
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `eu-west-2` (ENA `.fastq.gz`) | `$0.676 / $1.352` | `14.00 h` / `15.93 MB/s` | `64.60 / 67.39 / 99.59` | `16.90 / 25.65 h` | `$1.37 / $1.40 / $1.81` | **`$45.03`** | **`$92.52`** | **`$136.46`** | `$115.28` |
| **`c7gd.8xlarge`** (`1.9 TB NVMe`, ARM64*) | `eu-west-2` (ENA `.fastq.gz`) | `$0.609 / $1.217` | `13.12 h` / `17.00 MB/s` | `60.75 / 63.37 / 93.56` | `15.94 / 24.14 h` | `$1.32 / $1.35 / $1.74` | **`$38.31`** | **`$78.47`** | **`$115.59`** | `$97.76` |
| **`c7i.8xlarge`** (`400 GB GP3`) | `eu-west-2` (ENA `.fastq.gz`) | `$0.594 / $1.188` | `12.50 h` / `17.85 MB/s` | `58.00 / 60.50 / 89.24` | `15.25 / 23.06 h` | `$3.50 / $3.62 / $5.08` | **`$37.94`** | **`$75.49`** | **`$111.11`** | `$93.18` |
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `us-east-1` (ENA `.fastq.gz`) | `$0.565 / $1.129` | `14.00 h` / `15.93 MB/s` | `64.60 / 67.39 / 99.59` | `16.90 / 25.65 h` | `$1.25 / $1.28 / $1.63` | **`$37.75`** | **`$77.37`** | **`$114.07`** | `$96.35` |
| **`c7gd.8xlarge`** (`1.9 TB NVMe`, ARM64*) | `us-east-1` (ENA `.fastq.gz`) | `$0.508 / $1.016` | `13.12 h` / `17.00 MB/s` | `60.75 / 63.37 / 93.56` | `15.94 / 24.14 h` | `$1.21 / $1.24 / $1.57` | **`$32.07`** | **`$65.62`** | **`$96.62`** | `$81.73` |
| **`c7i.8xlarge`** (`400 GB GP3`) | `us-east-1` (ENA `.fastq.gz`) | `$0.500 / $1.000` | `12.50 h` / `17.85 MB/s` | `58.00 / 60.50 / 89.24` | `15.25 / 23.06 h` | `$3.08 / $3.19 / $4.45` | **`$32.08`** | **`$63.69`** | **`$93.70`** | `$78.54` |
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `ap-northeast-1` (DDBJ `.bz2`) | `$0.717 / $1.435` | `14.70 h` / `15.18 MB/s` | `67.67 / 70.61 / 104.42` | `17.67 / 26.86 h` | `$1.56 / $1.59 / $2.04` | **`$50.08`** | **`$102.93`** | **`$151.88`** | `$128.16` |

#### Phase 2 — `NIM 1–496` Pure `M1` Leaves (`481` Plants, `1,952.27 GB` FASTQ, `5,242.68 Gb`, `5.31–8.02 GB` `DEV` Retained)

| Instance (`32 vCPU / 64 GB`) | Region & Direct Stream Source | Modelled Spot (`Base / 2×` $/h) | `4`-Node CPU Wall / Req. Agg. Ingress | Node-Hours (`Base / Cons-2× / Stress`) | Wall Hours (`Base / Stress`) | EBS+S3+Egress (`Base / Cons-2× / Stress` $) | **Total Base Spot ($)** | **Total Cons. `2×` Spot (+15% Retry, $)** | **Stress (`1.5× CPU + 2× Spot + 15% Retry`, $)** | On-Demand Ceiling ($) |
|---|---|---|---|---|---|---|---|---|---|---|
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `eu-west-2` (ENA `.fastq.gz`) | `$0.676 / $1.352` | `32.38 h` / `16.75 MB/s` | `145.48 / 151.95 / 226.43` | `37.12 / 57.36 h` | `$2.76 / $2.85 / $3.79` | **`$101.11`** | **`$208.29`** | **`$309.93`** | `$258.64` |
| **`c7gd.8xlarge`** (`1.9 TB NVMe`, ARM64*) | `eu-west-2` (ENA `.fastq.gz`) | `$0.609 / $1.217` | `30.36 h` / `17.86 MB/s` | `136.57 / 142.64 / 212.47` | `34.89 / 53.87 h` | `$2.65 / $2.73 / $3.62` | **`$85.82`** | **`$176.33`** | **`$262.19`** | `$218.88` |
| **`c7i.8xlarge`** (`400 GB GP3`) | `eu-west-2` (ENA `.fastq.gz`) | `$0.594 / $1.188` | `28.91 h` / `18.76 MB/s` | `130.21 / 135.99 / 202.49` | `33.30 / 51.37 h` | `$7.54 / $7.83 / $11.21` | **`$84.88`** | **`$169.39`** | **`$251.77`** | `$208.29` |
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `us-east-1` (ENA `.fastq.gz`) | `$0.565 / $1.129` | `32.38 h` / `16.75 MB/s` | `145.48 / 151.95 / 226.43` | `37.12 / 57.36 h` | `$2.50 / $2.57 / $3.39` | **`$84.70`** | **`$174.13`** | **`$259.03`** | `$216.12` |
| **`c7gd.8xlarge`** (`1.9 TB NVMe`, ARM64*) | `us-east-1` (ENA `.fastq.gz`) | `$0.508 / $1.016` | `30.36 h` / `17.86 MB/s` | `136.57 / 142.64 / 212.47` | `34.89 / 53.87 h` | `$2.40 / $2.47 / $3.23` | **`$71.78`** | **`$147.40`** | **`$219.10`** | `$182.94` |
| **`c7i.8xlarge`** (`400 GB GP3`) | `us-east-1` (ENA `.fastq.gz`) | `$0.500 / $1.000` | `28.91 h` / `18.76 MB/s` | `130.21 / 135.99 / 202.49` | `33.30 / 51.37 h` | `$6.61 / $6.87 / $9.78` | **`$71.72`** | **`$142.86`** | **`$212.27`** | `$175.54` |
| **`c6id.8xlarge`** (`1.9 TB NVMe`) | `ap-northeast-1` (DDBJ `.bz2`) | `$0.717 / $1.435` | `34.00 h` / `15.95 MB/s` | `152.60 / 159.40 / 237.60` | `38.90 / 60.15 h` | `$3.12 / $3.21 / $4.24` | **`$112.54`** | **`$231.95`** | **`$345.20`** | `$287.90` |

*(Optional `167`-plant homogeneous `HiSeq X Ten` Phase-1 pilot: `$20.60–$32.08` base Spot / `$40.91–$65.82` conservative `2×` Spot / `$59.61–$96.33` stress across all 7 real AWS configurations; `$28.88 / $59.24 / $86.62` on `eu-west-2` `c6id.8xlarge` and `$24.21 / $49.54 / $72.41` on `us-east-1` `c6id.8xlarge`.)*

*\*ARM64 Graviton3 (`c7gd.8xlarge`) requires Stage-B1 aligner parity validation prior to production selection.*

---

## 7. Provenance, Termination Controls & Staged O.J.R. Authorization Gates (`B12`, `B13`)

1. **Streaming Raw-Input SHA256 & Immutable Manifests (`B12`):** Every plant computes `raw_r1_fastq_gz_sha256` and `raw_r2_fastq_gz_sha256` in-stream via `tee >(sha256sum)` before deleting raw `.fastq.gz` files, verifying ENA `fastq_md5` alongside immutable SHA256 digests for `IRGSP-1.0` FASTA, RepeatMasker BED, `genmap k50` BED, the superseding partition lock JSON, `dev_chroms.bed`, retained `DEV` outputs (`.dev.cand.vcf.gz`, `.tbi`, `.dev.callable_dp10_3xmed.bed.gz`, `.dev.mosdepth.summary.txt`), pinned tool versions (`bwa-mem2`, `samtools`, `bcftools`, `mosdepth`, `genmap`, `curl`/`aria2c`), and sanitized execution logs (scrubbed of AWS account IDs, instance IPs, IAM ARNs, and private S3 URIs).
2. **Explicit Termination & Residual-Storage Controls (`B12`):**
   - Configure EC2 **`InstanceInitiatedShutdownBehavior=terminate`** (explicitly distinct from Spot **`InstanceInterruptionBehavior=terminate`**) so guest `shutdown -h now` on job completion or error trap permanently terminates the instance rather than stopping it.
   - Set **`DeleteOnTermination=true`** on all attached EBS root and GP3 scratch block devices, and use **one-time** (never persistent) Spot requests.
   - Run mandatory **external operator post-run verification** (`aws ec2 describe-instances`, `aws ec2 describe-spot-instance-requests`, `aws ec2 describe-volumes --filters Name=status,Values=available`) after every benchmark or batch to certify `0` surviving instances, `0` open Spot requests, and `0` orphaned EBS volumes.
3. **Zero Credentials or Infrastructure Secrets in Git:** All `.pem` SSH keys, EC2 public/private IPs, AWS account IDs, IAM credentials, and S3 bucket names stay strictly outside Git (`~/.ssh/` and shell environment variables only).
4. **Staged Authorization Gates (`STOP_AT_INVENTORY` Currently Active):**
   - **Gate 0 (CURRENT = `STOP_AT_INVENTORY`):** No paid compute authorized. Requires written O.J.R. ruling on `PRJDB13293` superseding scope + formal superseding lock JSON + live timestamped `aws ec2 describe-spot-price-history`.
   - **Gate 1:** Separate O.J.R. authorization for **Stage B1** (`1`-plant `DRR362068` resource & parity benchmark, `DEV` only).
   - **Gate 2:** Separate O.J.R. authorization for **Stage B2** (`5–10`-plant parental/recurrence filter check, `DEV` only) after Stage-B1 repricing.
   - **Gate 3:** Separate O.J.R. authorization for **Phase 1** (`266` plants, `DEV` only) and optional **Phase 2** (`+215` `DRA016274` pure-`M1` plants, `DEV` only).
   - **Gate 4:** Post-Opus confirmatory unseal authorization for one-shot **`VAULT_FINAL` (`chr03, chr05, chr12`)** extraction.
