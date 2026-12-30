# AWS Spot Stage-0 Sizing & Execution Blueprint — Tier 1 #3, #4, and #5 (*Sorghum* `EMS`, *C. elegans* `MMP`, Dual-Species *Plasmodium* `piggyBac`, and Maize `W22` Chromatin Bridge)

> **Status:** Post-Audit Stage-0 Live-API Metadata, Schema, `75%/25%` Split & Modelled AWS Spot Cost Sizing COMPLETE — **Codex audit items `B5`, `B6`, `B7`, `B8`, `B9`, `B10`, `B11`, `B12`, and `B13` addressed.**  
> **Runtime Self-Audit (`results/aws_plan_tier1_others_sizing.json` -> `runtime_execution_audit`):** `OMP_NUM_THREADS=1`; `python3 -O` (`optimize=1`); `0` AST `assert` statements; measured peak RSS **`219.54 MB`** (`< 250 MB`); `27` HTTP GET + `1` HTTP HEAD metadata requests (`8,153,091` response bytes total; **`0`** FASTQ/BAM/archive URLs requested; **`0`** sealed vault event files opened; verified EC2 catalogue check passed). *(Scope note: certifies ONLY this single metadata-only script execution, not historical git commits or unrelated workspace files — `B13`.)*  
> **Committed Sizing Script:** [`investigations/tree_of_life/aws_plan_tier1_others_sizing.py`](../../investigations/tree_of_life/aws_plan_tier1_others_sizing.py)  
> **Machine Artifact (1:1 Source of Truth):** [`results/aws_plan_tier1_others_sizing.json`](../../results/aws_plan_tier1_others_sizing.json)  
> **Reused Verified W22 Source:** [`results/tol_exp_a_w22_maps.json`](../../results/tol_exp_a_w22_maps.json) (`Exp A` `33/33/33` lock preserved untouched!)

---

## Executive Portfolio Summary & Separate Spending Ceilings (1:1 Parity with JSON)

> **Rate & Scratch Qualification (`B9`/`B10`/`B11`):** Every instance type below is a verified AWS EC2 configuration (`c6id.8xlarge`, `c6id.16xlarge`, `g5.12xlarge`, plus `c7gd.8xlarge` / `c7i.8xlarge` / `c7i.16xlarge` documented in `aws_cost_model_assumptions`). All Spot hourly rates are **modelled planning scenarios** pending live `aws ec2 describe-spot-price-history` quotes in the target deployment region prior to O.J.R. authorization. All peak scratch and throughput figures are **modelled estimates** until empirically measured on each workload's separately authorized 1-unit benchmark.

| Tier 1 Arm / Expansion | Recommended AWS Scope (Stream-and-Discard) | Raw Volume (GB) | Verified Instance(s) & Wall Time (Exp `1.15×` / Stress `1.35×`) | Modelled Spot USD (Low / Expected / `2×`-Rate Base Hrs / **Genuine `2×` Ceiling**) | Split Lock Policy & Prior Exposure |
|---|---|---:|---|---|---|
| **#3a · *Sorghum bicolor* `BTx623` Core** *(Jiao 2016 pooled `M3` families + `BTx623` MNase)* | `PRJNA295938` (`SRP063947`, `256` pooled `20`-plant `M3` families = `1,733.372 GB`) + `PRJNA952350` (`8` PE MNase = `55.748 GB`) | **`1,789.120`** | `4× c6id.16xlarge` (`6.32 h` / `7.42 h`) + `1× c6id.8xlarge` (`1.51 h` / `1.77 h`) | `$23.36` / **`$30.65`** / `$60.87` / **`$71.46`** | **`75/25`** (`7` `DEV` / `3` `VAULT_FINAL`: `chr6,9,10` = `26.61%`); **`0%` virgin** |
| **#3b · *C. elegans* `MMP` `EMS` vs `ENU` Core** *(Pure strains ONLY + separated Illumina MNase)* | `PRJNA176266` (`SRP018046`): pure `EMS` `VC20xxx` (`732` strains, `2,442` runs, `1,053.394 GB`) + pure `ENU` `VC30xxx` (`260` strains, `809` runs, `425.010 GB`) [`48.76%` saved!] + separated Illumina MNase (`SRP002047` `33.354 GB` + `PRJNA475796` `3.971 GB`) | **`1,515.729`** | `3× c6id.16xlarge` (`7.07 h` / `8.30 h`) + `1× c6id.8xlarge` (`1.13 h` / `1.32 h`) | `$19.46` / **`$25.56`** / `$50.81` / **`$59.65`** | **`75/25`** (`4` `DEV`: `II,IV,V,X` / `2` `VAULT_FINAL`: `I,III` = `28.78%` whole-genome, `29.05%` post center+`PATC<275`+`whole147`); **PRIOR `ce11` TRACK-5 UV EXPOSURE DISCLOSED** |
| **#4 · Dual-Species *Plasmodium* `piggyBac` Core** | `PRJNA276079` (`GSE66185`, `60` PE MNase+gDNA = `118.347 GB`, skipping `8` RNA-Seq) + `PRJNA1116591` (`75` WT PE Tn-Seq = `175.573 GB` [`61` primary obs + `14` tech repeats], skipping `4` drug + `1` RNA-Seq) | **`293.920`** | `1× c6id.8xlarge` (`2.44 h`/`2.86 h` + `3.23 h`/`3.79 h`) | `$2.56` / **`$3.35`** / `$6.64` / **`$7.79`** | **`75/25`** (*Pf* `3D7 v3` `25.0221%`; *Pk* `24.9884%` applies to **`PkA1H1 v1` ONLY**, provisional pending `PkA1HT` reconciliation); **`0%` virgin**; physical dyad anchor = ***Pf* ONLY** |
| **#5 · Maize `W22` Chromatin Bridge Core** *(Companion to `Exp A`)* | `PRJNA407954` (`SRP118121`, `4` PE DNS-seq = `56.768 GB`) + `PRJNA709664` (`2` PE leaf ATAC = `16.854 GB`) -> `W22 v2` | **`73.622`** | `1× c6id.16xlarge` (`1.65 h` / `1.93 h`) | `$1.47` / **`$1.93`** / `$3.84` / **`$4.51`** | **`Exp A` `33/33/33` LOCK UNTOUCHED** (`DEV=chr1,4,7,10`, `42.24%`); Leaf/Shoot broad/metaplot ONLY |
| **CORE TOTAL — Recommended Bundle (#3a + #3b + #4 + #5 Core)** | **All 4 Tier-1 core arms (no optional expansions)** | **`3,672.391` (`3.672 TB`)** | **Parallelizable in `< 9 h` stress wall time** | **`$46.85` / `$61.49` / `$122.16` / `$143.41`** | Genuine `2.0×` Spot rate + `1.35×` stress retry + stress-duration EBS + un-divided per-node setup |
| *Optional Expansion 1 · Sorghum Addo-Quaye `M3`* | *`PRJNA297450` (`SRP065118`, `600` runs -> `586` BioSamples)* | *`2,085.383`* | *`4× c6id.16xlarge` (`7.51 h` / `8.82 h`)* | *`$26.95` / **`$35.36`** / `$70.23` / **`$82.44`*** | *Budgeted separately; same `BTx623 v3.1.1` `7/3` lock* |
| *Optional Expansion 2 · `PRJEB31716` *Pf* Raw Fallback* | *`PRJEB31716` *Pf* (`1,908` runs, `624` BioSamples)* | *`240.734`* | *`2× c6id.16xlarge` (`1.39 h` / `1.63 h`)* | *`$2.49` / **`$3.26`** / `$6.49` / **`$7.62`*** | *Budgeted separately; requires run-to-transfection mapping* |
| *Optional Expansion 3 · `PRJEB31716` *Pk* Raw Fallback* | *`PRJEB31716` *Pk* (`1,201` runs, `585` BioSamples)* | *`649.311`* | *`2× c6id.16xlarge` (`3.07 h` / `3.60 h`)* | *`$5.48` / **`$7.20`** / `$14.32` / **`$16.81`*** | *Budgeted separately; requires run-to-transfection mapping* |
| *Optional Expansion 4 · `B73` `SAM-seq` GPU (DEFER)* | *`PRJEB69301` (`4` B73 SAM-seq `654.86 GB` + `9` EcoGII gDNA `476.10 GB`)* | *`1,130.960`* | *`1× g5.12xlarge` (`41.11 h` exp / `68.51 h` stress)* | *`$53.99` / **`$99.36`** / `$198.03` / **`$330.00`*** | *STRICTLY DEFERRED & UNBENCHMARKED; `Q1` allele-identical `B73<->W22` `DEV` loci only* |
| **COMBINED — Core + Opt 1 (Addo-Quaye `M3`)** | Core #3–#5 + Sorghum Cohort-2 replication | **`5,757.774` (`5.758 TB`)** | — | **`$73.80` / `$96.85` / `$192.39` / `$225.85`** | Separate expected AND `2×` conservative ceiling |
| **COMBINED — Core + All CPU Optional Expansions** | Core #3–#5 + Addo-Quaye + `PRJEB31716` *Pf* & *Pk* | **`6,647.819` (`6.648 TB`)** | — | **`$81.77` / `$107.31` / `$213.20` / `$250.28`** | Separate expected AND `2×` conservative ceiling |
| **COMBINED — Upper Bound (Incl. Deferred `B73` GPU)** | All Core + all CPU & deferred GPU optional expansions | **`7,778.779` (`7.779 TB`)** | — | **`$135.76` / `$206.67` / `$411.23` / `$580.28`** | Separate expected AND `2×` conservative ceiling |

**Modelled Cost & Fleet Basis (`aws_cost_model_assumptions`, `B9`/`B10`):**
- **Verified EC2 Catalogue (`MODELLED_PENDING_LIVE_SPOT_HISTORY`):** `c6id.8xlarge` (`32 vCPU`, `64 GiB`, `1,900 GB` local NVMe, `$0.44` low / `$0.58` exp / `$1.16` `2.0×`), `c6id.16xlarge` (`64 vCPU`, `128 GiB`, `3,800 GB` local NVMe, `$0.88` low / `$1.16` exp / `$2.32` `2.0×`), `c7gd.8xlarge` (optional Graviton3 arm64 `32 vCPU`, `64 GiB`, `1,900 GB` NVMe, `$0.38` / `$0.50` / `$1.00` requiring arm64 aligner benchmark), `c7i.8xlarge` (`$0.42` / `$0.54` / `$1.08`), `c7i.16xlarge` (`$0.84` / `$1.08` / `$2.16`), `g5.12xlarge` (`48 vCPU`, `192 GiB`, `4× A10G`, `3,800 GB` local NVMe, `$1.80` / `$2.40` / `$4.80`, strictly deferred).
- **Per-Node Setup & Fleet Ingress:** Per-node setup (`0.30–0.45 h/node`: boot, reference download/staging onto each node's local NVMe, SHA256 check, final upload) is **NEVER divided by `N_nodes`** (`total_setup_node_hrs = N_nodes × per_node_setup_hrs`). Ingress enforces BOTH per-node (`50 MB/s = 180 GB/h` conservative; `100 MB/s = 360 GB/h` nominal) AND an aggregate fleet cap (`150 MB/s = 540 GB/h` across concurrent nodes).
- **Genuine `2×` Conservative Ceiling:** Uses **exact `2.0×` expected Spot compute rate** × **stress-duration billable hours (`1.35×` Spot interruption/retry buffer vs `1.15×` expected)** + **stress-duration GP3 EBS storage** (`$0.08/GB-month` prorated over stress wall hours; internet ingress `$0.00/GB`).

### Fleet Setup, Aggregate Ingress & Modelled Scratch Audit (All Workloads)

| Arm / Batch | Raw GB | Instance (`×` Nodes) | Setup Node-Hrs (`Per-Node × N`) | Work Compute Wall / Node (`h`) | Req. Agg. Ingress (`MB/s`) | Bottleneck (`50` & `100 MB/s` Capped) | Modelled Peak Scratch / Node (`GB`) | Available Scratch (`GB`) |
|---|---:|---|---:|---:|---:|---|---:|---:|
| **#3a Sorghum Jiao Pooled-`M3`** | `1,733.372` | `c6id.16xlarge` (`×4`) | `1.60` (`0.40×4`) | `5.10` | `94.44` | `COMPUTE_BOUND` | `95.0` *(est.)* | `3,800` NVMe |
| *#3a Opt. Addo-Quaye `M3`* | *`2,085.383`* | *`c6id.16xlarge` (`×4`)* | *`1.60` (`0.40×4`)* | *`6.13`* | *`94.44`* | *`COMPUTE_BOUND`* | *`65.0` (est.)* | *`3,800` NVMe* |
| **#3a Sorghum `BTx623` MNase (`8`)** | `55.748` | `c6id.8xlarge` (`×1`) | `0.30` (`0.30×1`) | `1.01` | `15.28` | `COMPUTE_BOUND` | `35.0` *(est.)* | `1,900` NVMe |
| **#3b Worm `MMP` Pure `EMS`+`ENU`** | `1,478.404` | `c6id.16xlarge` (`×3`) | `1.05` (`0.35×3`) | `5.80` | `70.83` | `COMPUTE_BOUND` | `42.0` *(est.)* | `3,800` NVMe |
| **#3b Worm Illumina `ce11` MNase** | `37.325` | `c6id.8xlarge` (`×1`) | `0.30` (`0.30×1`) | `0.68` | `15.28` | `COMPUTE_BOUND` | `16.0` *(est.)* | `1,900` NVMe |
| **#4 *Pf* `GSE66185` MNase+gDNA (`60`)** | `118.347` | `c6id.8xlarge` (`×1`) | `0.30` (`0.30×1`) | `1.82` | `18.06` | `COMPUTE_BOUND` | `32.0` *(est.)* | `1,900` NVMe |
| **#4 *Pk* `PRJNA1116591` WT (`75`)** | `175.573` | `c6id.8xlarge` (`×1`) | `0.30` (`0.30×1`) | `2.51` | `19.44` | `COMPUTE_BOUND` | `28.0` *(est.)* | `1,900` NVMe |
| *#4 Opt. `PRJEB31716` *Pf* (`1,908`)* | *`240.734`* | *`c6id.16xlarge` (`×2`)* | *`0.70` (`0.35×2`)* | *`0.86`* | *`77.78`* | *`COMPUTE_BOUND`* | *`30.0` (est.)* | *`3,800` NVMe* |
| *#4 Opt. `PRJEB31716` *Pk* (`1,201`)* | *`649.311`* | *`c6id.16xlarge` (`×2`)* | *`0.70` (`0.35×2`)* | *`2.32`* | *`77.78`* | *`COMPUTE_BOUND`* | *`40.0` (est.)* | *`3,800` NVMe* |
| **#5 Maize `W22` DNS+ATAC (`6`)** | `73.622` | `c6id.16xlarge` (`×1`) | `0.45` (`0.45×1`) | `0.98` | `20.83` | `COMPUTE_BOUND` | `78.0` *(est.)* | `3,800` NVMe |
| *#5 Opt. `B73` `SAM-seq` GPU (DEFER)* | *`1,130.960`* | *`g5.12xlarge` (`×1`)* | *`0.75` (`0.75×1`)* | *`25.0–50.0`* | *`6.28–12.57`* | *`COMPUTE_BOUND`* | *`680.0` (est., unbench.)* | *`3,800` NVMe* |

*All scratch figures above are **modelled estimates** (`MODELLED_ESTIMATE_UNVERIFIED_UNTIL_1_UNIT_BENCHMARK`). Concurrency limits and pricing MUST be updated from empirical high-water marks measured on the 7 separately authorized 1-unit benchmarks below before seeking scale-up sign-off (`B11`).*

### Mandatory Register of Separately Authorized 1-Unit Benchmarks (`B11` — Strictly `1` Single Unit per Distinct Workload)

| Benchmark ID | Distinct Workload | Exact Single Unit (`n_units = 1`) | Raw Size (GB) | Verified Instance | Mandatory Measurements & Acceptance Gate |
|---|---|---|---:|---|---|
| **(a) `sorghum_jiao_m3_pool_wgs`** | Sorghum pooled-`M3` WGS | `SRR2549378` (`SAMN04126451`, `1` family) | `11.461` | `1× c6id.8xlarge` | Verify bimodal pooled `VAF` (`~0.50` `M2`-het + `~1.00` `M2`-hom), canonical `G:C->A:T >= 85%` (`VAF>=0.25, AD>=3`), callable `G:C` parity, streaming SHA256, ingress MB/s, CPU/wall time, peak RSS, scratch high-water mark, output size |
| **(b) `sorghum_btx623_mnase_control`** | Sorghum `BTx623` MNase control | `SRR24069887` (`SAMN34073751`, `leaf control`) | `3.445` | `1× c6id.8xlarge` | Verify `142–152 bp` mononucleosome peak, streaming SHA256, ingress MB/s, CPU/wall time, peak RSS, scratch high-water mark, output size |
| **(c) `worm_mmp_pure_ems_1_strain`** | Worm pure-`EMS` WGS | `VC20008` (`3` lanes merged: `SRR944395–97`) | `1.473` | `1× c6id.8xlarge` | Verify `GC->AT` spectrum (`~90%` expected, `>= 80%` QC), callable `G:C`/`A:T` in centers + `PATC<275`, streaming SHA256, ingress, CPU/wall, peak RSS, scratch, output size |
| **(d) `worm_mmp_pure_enu_1_strain`** | Worm pure-`ENU` WGS | `VC30000` (`3` lanes merged: `SRR956158–60`) | `1.424` | `1× c6id.8xlarge` | Verify `ENU` `A:T` (`~25–45%`) + `G:C` spectrum, callable `G:C`/`A:T` in centers + `PATC<275`, streaming SHA256, ingress, CPU/wall, peak RSS, scratch, output size |
| **(e) `plasmodium_pf_gse66185_mnase_1_run`** | *Pf* `3D7 v3` MNase | `SRR1813356` (`GSE66185`) | `1.446` | `1× c6id.8xlarge` | Verify `3D7 v3` Chr 7/8 alignment concordance, `142–152 bp` mononucleosome peak, streaming SHA256, ingress, CPU/wall, peak RSS, scratch, output size |
| **(f) `plasmodium_pk_prjna1116591_day9_1_run`** | *Pk* Tn-Seq Day9 | `SRR29184413` (`PkTPN16_Day9_S12_L001_R1_001.fastq.gz`) | `1.644` | `1× c6id.8xlarge` | **ONLY after `PkA1H1 v1` vs `PkA1HT` assembly certification:** verify `100.0%` `TTAA` junction match, streaming SHA256, ingress, CPU/wall, peak RSS, scratch, output size |
| **(g) `maize_w22_heavy_dns_largest_1_run`** | **Maize `W22` Heavy DNS (LARGEST library — NOT ATAC!)** | **`SRR6051245`** (`Heavy Rep2`, `204,217,055` `2×50 bp` pairs) | **`17.389`** | **`1× c6id.16xlarge`** | Establishes true worst-case peak NVMe scratch, peak RSS, ingress MB/s, `W22 v2` `bowtie2` wall time, `DEV`-only filter, streaming SHA256, and output size for all `6` W22 runs |
| *(Deferred)* | *Optional `B73` `SAM-seq` GPU* | *`PRJEB69301` — STRICTLY DEFERRED & UNBENCHMARKED* | *`1,130.960`* | *`g5.12xlarge`* | *No benchmark authorized; requires separate future 1-run GPU authorization if ever un-deferred* |

*(Optional expansions — Addo-Quaye `SRR2759192` [`5.160 GB`] and Worm `GSE20136` germline-containing `SRR065093` [`1.448 GB`] — each require their own 1-unit benchmark if separately authorized.)*

---

## Live-API Forensic Accession Corrections (8 Traps Caught Before Spending `$0.01` on AWS)

1. **`PRJNA395918` (cited candidate for Addo-Quaye 2018 Sorghum) -> WRONG:** Live ENA confirms `PRJNA395918` (`SRP113623`) is **`16` paired-end RNA-Seq runs (`26.058 GB`) of *Rattus norvegicus***.
2. **`PMC5844304` (cited PMCID for Addo-Quaye 2018) -> WRONG (off by 9):** Live NCBI confirms `PMC5844304` is a zebrafish Cas9 NLS paper. Addo-Quaye et al. 2018 (*G3*, DOI `10.1534/g3.117.300301`, PMID `29378822`) is **`PMC5844295`**, and its exact BioProject is **`PRJNA297450` (`SRP065118`, `600` runs -> `586` BioSamples, `2,085.383 GB`)**.
3. **`SRP063947` vs `PRJNA297450` (Sorghum) -> TWO DISTINCT COHORTS:** Jiao et al. 2016 (*The Plant Cell*, `PMC4981137`, `256` pooled `20`-plant `M3` families, `1,733.372 GB`) is **`SRP063947` -> `PRJNA295938`**, NOT `PRJNA297450`.
4. **`PRJNA185838` (cited candidate for Worm MMP) -> WRONG:** Live ENA confirms `PRJNA185838` is **`1` run (`1.154 GB`) of *Schaalia vaccimaxillae DSM 15804***. True BioProject for Thompson et al. 2013 (`SRP018046`) is **`PRJNA176266`** (`7,758` runs, `2,038` BioSamples, `2,885.091 GB`).
5. **`GSE11997` & `GSE26543` (cited candidates for *C. elegans* MNase) -> WRONG:** `GSE11997` is mouse `Gpx3` liver microarray; `GSE26543` is human blood methylation. Valouev et al. 2008 is strictly **`SRP000191` (`4` AB SOLiD `2×25 bp` color-space runs, `13.629 GB`)** -> use modern paired-end Illumina `GSE20136` (`SRP002047`) + `PRJNA475796` with strict stage/control separation.
6. **`PRJNA276465` (cited candidate for `GSE66185`) -> WRONG:** Live ENA confirms `PRJNA276465` is **`76` *Homo sapiens* RNA-Seq runs (`224.546 GB`)**. True BioProject for `GSE66185` is **`PRJNA276079` (`SRP055417`, `68` runs, `135.192 GB`)**.
7. **`PRJNA1116591` vs Oberstaller 2025 (`64`-transfection `PkA1HT`) -> TWO COMPANION *SCIENCE* 2025 PAPERS + REPEAT AUDIT:** `PRJNA1116591` (`194.388 GB`, `80` runs) is **Elsworth et al. 2025** (*Science*, `PMC12104972`, strain `H`/`YH1`: `75` WT Tn-Seq runs = **`61` primary `(pool/branch, day)` observations + `14` technical repeats**, plus `4` excluded drug runs + `1` excluded RNA-Seq). Companion paper **Oberstaller et al. 2025** (*Science*, `PMC12131478`, `64` transfections on `PkA1HT`) has `Zenodo 13852567` (`0.196 MB`, R scripts only; `contains_processed_rds_data = false`).
8. **`PRJEB31716` (Sanger Umbrella QIseq) -> MULTI-SPECIES / MULTI-STRAIN UMBRELLA:** Live ENA shows `PRJEB31716` (`ERP114305`, `3,173` AMPLICON runs, `1,247.353 GB`) spans *P. falciparum 3D7* (`1,908` runs, `624` BioSamples, `240.734 GB`, incl. `12` `Dd2`-tagged runs), *P. knowlesi* (`1,201` runs, `585` BioSamples, `649.311 GB`, spanning `1,188` strain `H` + `12` unspecified + `1` strain `Nuri`), and **`64` runs across `55` non-*Pf*/*Pk* protist species** (`357.309 GB`, excluded).

---

## 1. Tier 1 #3a — *Sorghum bicolor* `BTx623` `EMS` + `BTx623` MNase-seq (`0%` Virgin)

### 1.1 Biological Sampling Unit Correction (`B5`) & Live BioSample Reconciliation
- **Jiao et al. 2016 (`PMC4981137`, `PRJNA295938` / `SRP063947`):** Per DNA Sample Preparation (`PMC4981137`), sequencing libraries were constructed from **pooled leaf tissue of `20` `M3` plants per family** — **NOT** homozygous `M4` individuals (`"M4"` describes the progeny seed resource derived from those `M3` families). Live ENA confirms `256` runs map `1:1` to **`256` unique BioSamples (`256` independent biological families, `0` multi-run BioSamples)**.
- **Pooled-Family Ascertainment & Caller Model (`B5`):**
  - `M2` homozygous-alt founder (`1/3` of mutant lines): all `20` `M3` plants carry `2` alt copies -> expected pooled **`VAF ≈ 1.00`**.
  - `M2` heterozygous founder (`2/3` of mutant lines): `M3` progeny segregate `1:2:1` across `40` haploid chromosomes -> expected pooled **`VAF ≈ 0.50`** (`Binomial SD ≈ 0.079` before read-depth sampling).
  - `M3` de novo single-plant mutations (`1/40` chromosomes): expected pooled `VAF ≈ 0.025` (below `16×` detection -> excluded).
  - **Caller & Denominator Alignment:** Strict diploid homozygous calling (`AF >= 0.85`) is **FORBIDDEN** (it discards `~2/3` of genuine `M2`-het families!). Primary pooled-family caller requires **`DP >= 8` (Jiao `~16×`; sensitivity `DP >= 6`), `AD >= 3`, and pooled `VAF >= 0.25`** (primary `>= 0.25`; sensitivity `>= 0.30` plus stratified `VAF >= 0.85` `M2`-hom vs `0.25 <= VAF < 0.85` `M2`-het diagnostics). Callable `G:C` denominators `E(x)` enforce identical `DP`, `MAPQ >= 30`, `BQ >= 20`, non-overlapping mate counting, `umap k50 == 1.0`, `RepeatMasker`/`TRF`, and non-coding filters.
- **Optional Cohort-2 (`Addo-Quaye et al. 2018`, `PRJNA297450` / `SRP065118`, `PMC5844295`) BioSample Reconciliation (`B5`):** Live ENA shows **`600` runs reconcile to exactly `586` unique BioSamples**: **`572` single-run BioSamples + `14` two-run BioSamples** (e.g., `SAMN04129412` = `SRR2759764` + `SRR2759765`; `572 × 1 + 14 × 2 = 600`). Multi-run BioSamples MUST be merged per BioSample (marking PCR duplicates across merged lanes) BEFORE calling and denominator counting so `1` BioSample = `1` biological family (`N = 586`, never `600`).

### 1.2 Ancestral/Artifact vs. Genuine-Recurrence Separation (`B6` — Blanket `>= 2` Exclusion Removed!)
- **Blanket `>= 2`-line recurrence censoring is REMOVED** (restoring Standing Rule 1 hotspot retention!).
- **Exclude shared parental/pre-mutagenesis background & mapping artifacts:** (a) sites present in parental WT `BTx623` controls/reference diffs when available; (b) sites appearing across **`>= 3%` of independent families** (`k_bg_cutoff = 8` of `256` families in Jiao [5% sensitivity: `13`]; `k_bg_cutoff = 18` of `586` families in Addo-Quaye [5% sensitivity: `30`]); and (c) sites failing strand-bias, BQ/MQ rank-sum, excess local depth (`> 2.5×` sample median DP paralog flag), `umap k50 == 1.0`, or `RepeatMasker`/`TRF` QC.
- **Retain genuine low-count independent recurrences (`2..k_bg_cutoff - 1`, i.e., `2..7` in Jiao, `2..17` in Addo-Quaye):** Keep each QC-passing recurrent observation as a separate family-level mutation event `Y(x)` paired with exact per-family callable exposure `E(x) = sum_i I(callable in family i)`. Report BOTH primary retained-recurrence (`1 <= k < k_bg_cutoff`) AND unique-site (`k == 1`) sensitivity endpoints on `DEV`.

### 1.3 Live-Verified Datasets, `75%/25%` Split & Modelled Spot Cost (`Tier 1 #3a`)

| Dataset | Exact BioProject / SRA | Biological Unit & Sampling | Runs (`BioSamples`) | Layout & Spot Len | Raw FASTQ (GB) |
|---|---|---|---:|---|---:|
| **Jiao 2016 `EMS`** *(Core)* | **`PRJNA295938`** / `SRP063947` | Pooled `20` `M3` plants/family (`M4` progeny resource; `~16×` WGS; `PMC4981137`) | `256` (`256`; `0` multi-run) | `PAIRED`, `200.0 bp/spot` (`HiSeq 2000`) | **`1,733.372`** (`4.216 / 6.527 / 23.699`) |
| **Sorghum MNase-seq** *(Core Anchor)* | **`PRJNA952350`** / `SRP430922` | Chen et al. 2024; verified cultivar **`BTx623`** (`14-day seedlings`) | **`8` MNase** *(of `78` total)* | `PAIRED`, `300.0 bp/spot` (`2×150 bp`) | **`55.748`** (`4` ctrl = `25.981 GB`; `4` PEG = `29.767 GB`) |
| *Addo-Quaye 2018 `EMS`* *(Optional Opt 1)* | *`PRJNA297450` / `SRP065118`* | *`M3` `BTx623` families (`572` 1-run + `14` 2-run BioSamples; `~7×`; `PMC5844295`)* | *`600` (`586`)* | *`PAIRED`, `196.1 bp/spot` (`HiSeq 2500`)* | *`2,085.383` (`1.337 / 3.422 / 8.588`)* |
| *Ensembl Plants VCF* *(Stage-0 only)* | `sorghum_bicolor.vcf.gz` | HTTP `200`, `120,078,483 B` (`0.1201 GB`); lacks per-family `E(x)` & pooled VAF | — | Processed VCF | `0.120` |

- **Split (`GCF_000003195.3`, `10` chroms = `683,645,045 bp`; `MT`/`Pltd` excluded):** **`DEV` = `chr1, 2, 3, 4, 5, 7, 8`** (`501,717,896 bp`, **`73.39%`**) | **`VAULT_FINAL` = `chr6, 9, 10`** (`181,927,149 bp`, **`26.6113%`**, `1.61 pp` from `25%`). Restrict to `DEV` chromosomes BEFORE outcome generation/upload!
- **Modelled Spot USD (`B9`/`B10`):**
  - **Core #3a (`1,789.120 GB`):** Jiao `4× c6id.16xlarge` (`$22.68` / `$29.76` / `$59.10` / `$69.38`) + MNase `1× c6id.8xlarge` (`$0.68` / `$0.89` / `$1.77` / `$2.08`) = **`$23.36` low / `$30.65` expected / `$60.87` `2×`-rate base / `$71.46` genuine `2×` ceiling**.
  - **Optional Expansion 1 (Addo-Quaye, `2,085.383 GB`, `4× c6id.16xlarge`):** **`$26.95` low / `$35.36` expected / `$70.23` `2×`-rate base / `$82.44` genuine `2×` ceiling**.

---

## 2. Tier 1 #3b — *C. elegans* Million Mutation Project (`MMP`) `EMS` vs `ENU` + Separated Illumina MNase

> **MANDATORY PRIOR GENOME EXPOSURE DISCLOSURE (`AUDIT_STATE.md`):** **`ce11` (`WBcel235`) is NOT a `0%`-virgin genome.** It was previously analyzed in **Track 5 Cross-Phylum UV** (`GSE280347`, `Kose 2025`; `pilot/run_v2_track5_cross_phylum.py`, commits `7553808`/`ab29e02`), including `PATC < 100` / `< 275` stratification and matched real-genome nulls (`outside_PATC_275` Rep1 `φ = -0.39°`). MMP provides a **new germline chemical-alkylation modality (`EMS` vs `ENU`)** on a previously exposed genome substrate; `PATC` thresholds (`< 275` primary, `< 100` sensitivity) and Rockman & Kruglyak (2009) center boundaries remain strictly frozen (zero retuning on `VAULT_FINAL`), preserving the prespecified `PATC`-rich arm control and explicit O.J.R. sign-off.

### 2.1 `732` vs `737` EMS Reconciliation, Revised Treatment Gate (`B7`) & Recurrence Retention (`B6`)
- **Exact `5`-Strain EMS Discrepancy Resolution (`PRJNA176266` vs Thompson et al. 2013 `PMC3787271`):**
  - Thompson et al. (`PMC3787271`) report **`2,047` total strains** (`2,007` mutagenized = `737` EMS + `260` ENU + `1,000` mixed EMS+ENU + `10` UV/TMP, plus `40` wild isolates).
  - Live ENA `PRJNA176266` holds **`2,038` unique BioSamples** (`7,758` runs, `2,885.091 GB`): **`732` `VC20xxx` (EMS, `-5`), `260` `VC30xxx` (ENU, `0` diff), `998` `VC40xxx/VC41xxx` (mixed EMS+ENU, `-2`), `8` `VC10xxx` (confirmed UV/TMP `VC10124–VC10166`, `-2`), and `40` wild isolates (`0` diff)** — accounting for the exact `9`-strain deposit shortfall (`5 + 0 + 2 + 2 + 0 = 9`). Treatment assignment MUST cross-check every strain ID against Thompson et al. 2013 Supplemental Table 1 (`strain -> mutagen` lookup) before AWS scale-up rather than relying on prefix heuristics alone.
- **Revised Treatment-Verification Gate (`B7` — Old `> 95%` Gate Removed!):** Thompson et al. (`PMC3787271`) report **`~90%` `GC->AT` for pure EMS** (and `~80%` for mixed EMS+ENU); a `> 95%` cutoff would erroneously discard roughly half of genuine EMS strains! New gate: (1) assign treatment via Thompson Supplemental Table 1 + `VC20xxx`/`VC30xxx` cross-check; (2) run an empirically grounded per-strain QC screen flagging any EMS strain with **`< 80%` `GC->AT`** (or ENU strain outside `~25–45%` `A:T` substitutions) in a transparent outlier audit table rather than silently dropping genuine EMS strains.
- **Ancestral/Artifact vs. Genuine-Recurrence Separation (`B6` — Blanket `>= 2` Exclusion Removed!):** Exclude sites matching parental `VC2010`/`N2` fixed-difference catalogs, sites appearing in **`>= 3%` of pure strains** (`k_bg_cutoff = 30` of `992` strains; `5%` sensitivity = `50`), or sites failing strand-bias, BQ/MQ rank-sum, excess-DP (`> 2.5×` median), `umap k50 == 1.0`, or `RepeatMasker`/`TRF` QC. **RETAIN genuine `2..29` independent strain recurrences** as separate strain-level events `Y(x)` paired with exact per-strain callable `E_GC(x)`, `E_AT(x)` denominators, and report BOTH primary (`1 <= k < 30`) AND unique-site (`k == 1`) sensitivity endpoints on `DEV`.

| MMP Strain Series (`PRJNA176266`) | Mutagen & Groove Chemistry | Runs | ENA Strains (`PMC3787271`) | Raw FASTQ (GB) | Disposition |
|---|---|---:|---:|---:|---|
| **`VC20xxx`** *(Pure `EMS`)* | Pure `EMS` (`~90%` `GC->AT` major-groove) | **`2,442`** | **`732`** (`737`, `-5`) | **`1,053.394`** | **INCLUDE** (cross-check Supp. Table 1) |
| **`VC30xxx`** *(Pure `ENU`)* | Pure `ENU` (`A:T` + `G:C`) | **`809`** | **`260`** (`260`, `0`) | **`425.010`** | **INCLUDE** (cross-check Supp. Table 1) |
| **`VC40xxx` + `VC41xxx`** *(Mixed)* | Mixed `EMS + ENU` (`~80%` `GC->AT`) | `4,244` | `998` (`1,000`, `-2`) | `1,342.462` | **STRICTLY EXCLUDED** |
| **`VC10xxx`** *(UV/TMP)* | Confirmed UV/TMP (`VC10124–VC10166`) | `29` | `8` (`10`, `-2`) | `11.573` | **STRICTLY EXCLUDED** |
| **Wild Isolates (`CB`/`JU`/etc.)** | Natural polymorphisms | `234` | `40` (`40`, `0`) | `52.652` | **STRICTLY EXCLUDED** |
| **Included Pure Total (`VC20xxx + VC30xxx`)** | **Clean `EMS` vs `ENU` contrast** | **`3,251`** | **`992`** (`997`) | **`1,478.404`** | **SAVES `1,406.687 GB` (`48.76%`)!** |

### 2.2 Strictly Separated `GSE20136` (`SRP002047`) & `PRJNA475796` MNase Stages and Controls (`B7`)
**NEVER pool naked DNA, germlineless somatic adults, germline-containing adults, embryos, XO L3 larvae, or sperm!** Live ENA partitioning of all `26` Illumina runs (`37.325 GB` total):

| Study / GEO Group | Biological Stage / Control Role | Runs | Run Accessions | Raw FASTQ (GB) | Permitted Analytical Role |
|---|---|---:|---|---:|---|
| **`GSE20136` · `GSM590213`** | **Germline-containing adults** | `6` | `SRR065093–SRR065098` | **`9.154`** | **PRIMARY germline-matched chromatin map** |
| **`GSE20136` · `GSM590215`** | **Naked DNA MNase control** | `3` | `SRR065100–SRR065102` | **`4.289`** | **SEPARATE naked-DNA A/T cleavage-bias control ONLY** |
| **`GSE20136` · `GSM514736`** | **Germlineless adults (somatic)** | `6` | `SRR037043–SRR037048` | **`8.963`** | **SEPARATE somatic-only contrast (NEVER pooled with germline!)** |
| **`GSE20136` · `GSM514735`** | **Embryos** | `6` | `SRR037037–SRR037042` | **`9.000`** | **SEPARATE embryo developmental stage** |
| **`GSE20136` · `GSM590214`** | **XO hermaphrodite L3 larvae** | `1` | `SRR065099` | **`1.947`** | **SEPARATE larval stage (NEVER pooled with adults/embryos!)** |
| **`PRJNA475796` · Early embryo** | Early embryo MNase (`N2`, `2` reps) | `2` | `SRR7298013–SRR7298014` | **`1.936`** | **SEPARATE early-embryo replication track** |
| **`PRJNA475796` · Sperm** | Sperm MNase (`N2`, `2` reps) | `2` | `SRR7298015–SRR7298016` | **`2.035`** | **SEPARATE male-germline sperm track** |

*(Legacy Valouev 2008 `SRP000191` = `4` AB SOLiD `2×25 bp` color-space runs [`13.629 GB`] remains archival only.)*

### 2.3 Frozen Explicit `ce11` Chromosome-Centre Coordinates & Post-Mask `75%/25%` Opportunity Balance (`B7`)
Explicit low-recombination center domain boundaries are frozen verbatim from **Rockman & Kruglyak (2009) *PLoS Genetics* Table 1 (`PMC2652117`)**, completely independent of `PATC` thresholds, and intersected with read-only Track-5 frozen `ce11_patc_scores.npz` & `ce11_whole147_mask.npz`:
- **Frozen `ce11` Center Intervals (`[start, end)` bp):** `chrI` `3,858,000–11,040,000` (`7,182,000 bp`, `47.65%`); `chrII` `4,879,000–12,020,000` (`7,141,000 bp`, `46.74%`); `chrIII` `3,722,000–10,340,000` (`6,618,000 bp`, `48.01%`); `chrIV` `3,896,000–12,970,000` (`9,074,000 bp`, `51.87%`); `chrV` `5,897,000–16,550,000` (`10,653,000 bp`, `50.91%`); `chrX` `6,137,000–12,480,000` (`6,343,000 bp`, `35.80%`; kept in `DEV` for autosome-only sensitivity check).

| Mask Stratum (`ce11`, `GCF_000002985.6`) | All 6 Chroms Total bp (`%` Genome) | All 6 Chroms `DEV (II,IV,V,X)` / `VAULT (I,III)` | Autosome-Only (`chrI–V`) Total bp (`%` Auto) | Autosome-Only `DEV (II,IV,V)` / `VAULT (I,III)` |
|---|---:|---:|---:|---:|
| Whole chromosome (`MT` excluded) | `100,272,607` (`100.00%`) | `71.22%` / `28.78%` | `82,553,665` (`100.00%`) | `65.05%` / `34.95%` |
| **Explicit RK2009 Centers ONLY** | **`47,011,000` (`46.88%`)** | **`70.65%` / `29.35%`** | **`40,668,000` (`49.26%`)** | **`66.07%` / `33.93%`** |
| Centers + `PATC < 275` (primary) | `46,957,658` (`46.83%`) | `70.64%` / `29.36%` | `40,615,382` (`49.20%`) | `66.05%` / `33.95%` |
| Centers + `PATC < 100` (sensitivity) | `46,272,466` (`46.15%`) | `70.80%` / `29.20%` | `39,969,280` (`48.42%`) | `66.20%` / `33.80%` |
| **Centers + `PATC < 275` + `whole147_valid`** | **`38,270,208` (`38.17%`)** | **`70.95%` / `29.05%`** | **`32,803,455` (`39.74%`)** | **`66.11%` / `33.89%`** |
| Centers + `PATC < 100` + `whole147_valid` | `37,856,000` (`37.75%`) | `71.10%` / `28.90%` | `32,409,189` (`39.26%`) | `66.24%` / `33.76%` |
| *Prespecified `PATC`-Rich Arm Control (`~center & PATC>=275`)* | *`1,441,852` (`1.44%`)* | *`51.72%` / `48.28%`* | *`1,404,051` (`1.70%`)* | *`50.42%` / `49.58%`* |

- **Modelled Spot USD (`Tier 1 #3b` Core, `1,515.729 GB`):** MMP Pure WGS `3× c6id.16xlarge` (`$18.95` / `$24.89` / `$49.49` / `$58.10`) + Illumina `ce11` MNase `1× c6id.8xlarge` (`$0.51` / `$0.67` / `$1.32` / `$1.55`) = **`$19.46` low / `$25.56` expected / `$50.81` `2×`-rate base / `$59.65` genuine `2×` ceiling**.

---

## 3. Tier 1 #4 — Dual-Species *Plasmodium* `piggyBac` (*P. falciparum* + *P. knowlesi*, `0%` Virgin)

> **Physical Dyad Anchor Scope:** Physical mononucleosome dyad confirmation (`Stipulation-S1`) is strictly ***P. falciparum* ONLY** (`GSE66185` MNase-seq + sonicated gDNA re-aligned onto `3D7 v3`). No standalone published *P. knowlesi* MNase-seq or ATAC-seq exists; *P. knowlesi* provides orthogonal sequence-phasing, extreme GC-regime transfer (`19.4% -> 37.5% GC`), and longitudinal fitness-slope neutrality replication.

### 3.1 `PkA1H1 v1` vs `PkA1HT` Assembly Separation & Certification Gate (`B8`)
- **`PkA1H1 v1` (NCBI `GCA_900162085.1`):** `14` nuclear chromosomes = **`24,270,815 bp`** (plus `API` `34,438 bp`, `MIT` `5,957 bp`; `142` sequencing gaps, `~24.32 Mb` total). The computed **`24.9884%`** (`24.99%`) `VAULT_FINAL` split (`PkA1H1_03, 04, 07, 11_v1` = `6,064,892 / 24,270,815 bp`) applies **EXCLUSIVELY to `PkA1H1 v1` (`GCA_900162085.1`)**!
- **`PkA1HT` (`Zenodo 13845107`, `PKA1HT_v1_zenodo.zip`, `10.551 MB`, `md5:bdd45ee2fc999e31edeaa0cd77869425`):** Separate gapless (`0` gaps) PacBio HiFi assembly (**`25.29 Mb`**) with **`18` sequences**: `14` nuclear chromosomes (`10` telomere-to-telomere, `4` single-end telomeric) + `MT` + `API` + **`2` unordered contigs** (carrying the two remaining unassembled chromosome ends).
- **`PKNH` (`GCF_000006355.2`, `23.939 Mb`):** Legacy RefSeq strain `H` assembly — NEVER mix coordinates with `PkA1H1 v1` or `PkA1HT`.
- **Mandatory Pre-Certification Gate (`B8`):** Before certifying the *Pk* `75%/25%` partition or launching *Pk* AWS runs: (1) freeze ONE canonical primary *Pk* assembly (`PkA1HT` for Oberstaller 2025 + compatibility audit for Elsworth 2025 `H`/`YH1`), (2) recompute exact `14`-chromosome nuclear lengths and `TTAA` site balance directly from `PkA1HT` FASTA (excluding `MT`, `API`, and the `2` unordered contigs), and (3) run a `minimap2` `1:1` synteny audit between `PkA1H1 v1` and `PkA1HT` confirming zero split-straddling structural rearrangements.

### 3.2 `PRJNA1116591` Technical-Repeat Audit & `PRJEB31716` Multi-Strain Umbrella Audit (`B8`)
- **`PRJNA1116591` (Elsworth et al. 2025, `80` runs, `194.388 GB`):** Excludes `1` RNA-Seq (`8.049 GB`) and `4` DHA/GNF179 drug runs (`10.766 GB`). Live BioSample filename audit of the **`75` WT Tn-Seq runs (`175.573 GB`)** separates:
  - **`PkTPN15–PkTPN24` longitudinal pools (`48` runs):** **`10` independent biological transfection pools** -> **`38` primary `(pool, day)` observations** (`10` Day9, `10` Day14, `10` Day19, `3` Day4, `1` Day5, `3` Day6, `1` Day7) + **`10` explicit technical repeats** (`2` `SheenaRepeat`, `3` `REPEAT_65/67/69deg` PCR-temperature tests on `PkTPN21_Day9`, `3` `REPEAT_index_cycles10` PCR-cycle tests, `2` `_N` re-preps on `PkTPN15/20_Day19`).
  - **`SetA`/`SetB` WT time-series (`27` runs):** `4` longitudinal WT culture branches (`SetA_WT1`, `SetA_WT2` sharing `SetA_d0`; `SetB_WT1`, `SetB_WT2`) -> **`23` primary `(branch, day)` observations** + **`4` technical repeats** (`day3_N`, `day4_N`, `repeatsample89`, duplicate `dayFINAL_66`).
  - **Total WT (`75` runs):** **`61` primary `(biological_unit, day)` observations + `14` technical repeats**. Technical repeats MUST be merged or QC-checked strictly within their parent `(pool/branch, day)` unit — NEVER counted as extra biological transfections (`N_pools = 10` `PkTPN` + `SetA`/`SetB`, NOT `75`)!
- **`PRJEB31716` (`ERP114305`, `3,173` runs, `1,247.353 GB`):** Multi-species, multi-strain Sanger umbrella:
  - *P. falciparum 3D7*: `1,908` runs (`624` BioSamples, `240.734 GB`, incl. `12` `Dd2`-tagged runs).
  - *P. knowlesi*: `1,201` runs (`585` BioSamples, `649.311 GB`) spanning `Plasmodium knowlesi strain H` (`1,188`), unspecified `Plasmodium knowlesi` (`12`), and `Plasmodium knowlesi strain Nuri` (`1`).
  - Excluded non-*Pf*/*Pk* protists: `64` runs across `55` distinct species (`357.309 GB`).
  - **Rule:** Inspect Apollo `10.17863/CAM.100629` + *Science* Data S1–S3/S1–S9 first; NEVER blindly stage raw `PRJEB31716` without verified per-run-to-transfection provenance manifests!

### 3.3 Splits & Modelled Spot Cost (`Tier 1 #4`)
- ***P. falciparum* `3D7 v3` (`GCF_000002765.6`, `14` chroms = `23,292,622 bp`):** `DEV` (`10` chroms: `1, 4, 5, 6, 7, 8, 10, 11, 13, 14` = `17,464,320 bp`, `74.9779%`, keeping BOTH `chr7` and `chr8` in `DEV` for PlasmoDB 6.1 end-swap check) | `VAULT_FINAL` (`4` chroms: `2, 3, 9, 12` = `5,828,302 bp`, **`25.0221%`**).
- ***P. knowlesi* (`PkA1H1 v1` ONLY, `GCA_900162085.1`, `14` chroms = `24,270,815 bp`, PROVISIONAL pending `PkA1HT` reconciliation):** `DEV` (`10` chroms: `01, 02, 05, 06, 08, 09, 10, 12, 13, 14` = `18,205,923 bp`, `75.0116%`) | `VAULT_FINAL` (`4` chroms: `03, 04, 07, 11` = `6,064,892 bp`, **`24.9884%`**).
- **Modelled Spot USD (`B9`/`B10`):**
  - **Core #4 (`293.920 GB`):** *Pf* `GSE66185` (`118.347 GB`, `1× c6id.8xlarge` = `$1.10` / `$1.44` / `$2.86` / `$3.35`) + *Pk* `PRJNA1116591` WT (`175.573 GB`, `1× c6id.8xlarge` = `$1.46` / `$1.91` / `$3.78` / `$4.44`) = **`$2.56` low / `$3.35` expected / `$6.64` `2×`-rate base / `$7.79` genuine `2×` ceiling**.
  - **Optional Expansion 2 (`PRJEB31716` *Pf*, `240.734 GB`, `2× c6id.16xlarge`):** **`$2.49` / `$3.26` / `$6.49` / `$7.62`**.
  - **Optional Expansion 3 (`PRJEB31716` *Pk*, `649.311 GB`, `2× c6id.16xlarge`):** **`$5.48` / `$7.20` / `$14.32` / `$16.81`**.

---

## 4. Tier 1 #5 — Maize `W22` Physical Chromatin Bridge (Companion to `Exp A`)

- **Split Lock Policy:** **PRESERVE `Exp A`'S EXISTING `33/33/33` LOCK STRICTLY UNTOUCHED** (`Zm-W22-REFERENCE-NRGENE-2.0` `GCA_001644905.2`; `DEV = chr1, chr4, chr7, chr10` = `896,068,345 bp` [`42.2392%` of `2,121,413,640 bp`]; `VAL_DEV` & `VAULT_FINAL` sealed; `mu_outcomes_accessed = false`). Do **NOT** convert `Exp A` to `75/25`!
- **Core AWS W22 Alignment (`73.622 GB`, `6` PE runs -> `W22 v2`):**
  1. **`PRJNA407954` (`SRP118121`, Springer 2018 W22 DNS-seq — NOT `PRJNA412120`!):** `4` PE `2×50 bp` runs = **`56.768 GB`** (`31.144 GB` Heavy `366.61M` pairs + `25.624 GB` Light `301.94M` pairs). **Permitted role:** Leaf/Shoot broad occupancy + Light-vs-Heavy DNS covariate + `DEV`-only aggregate Stipulation-S1 midpoint metaplot **ONLY** (NOT single-site dyads; NOT Endosperm, Pollen, or Root).
  2. **`PRJNA709664` (`SRP310029`, Noshay 2021 W22 3rd-leaf ATAC-seq):** `2` PE `2×51 bp` replicates = **`16.854 GB`**. **Permitted role:** Leaf broad accessibility covariate **ONLY**.
  3. **Local Companion (`0` AWS):** `GSE254486` MaizeCODE `W22 v2`-native ChIP-seq peaks (`24` files, `41.61 MB`) covering **Endosperm** & **Root**.
- **Mandatory 1-Unit Benchmark (`B11`):** Benchmark **`SRR6051245` (`Heavy Rep2`, `17.389 GB`, `204,217,055` `2×50 bp` pairs — the LARGEST W22 DNS library, NOT ATAC!)** on `1× c6id.16xlarge` to empirically bound worst-case NVMe scratch, RAM, ingress, and `W22 v2` alignment time before authorizing the remaining `5` W22 runs.
- **Modelled Spot USD (`B9`/`B10`):**
  - **Core #5 (`73.622 GB`, `1× c6id.16xlarge`, `1.65 h` exp / `1.93 h` stress):** **`$1.47` low / `$1.93` expected / `$3.84` `2×`-rate base / `$4.51` genuine `2×` ceiling**.
  - **Optional Expansion 4 — `PRJEB69301` `B73` `SAM-seq` GPU (`1,130.960 GB`, `1× g5.12xlarge`, STRICTLY DEFERRED & UNBENCHMARKED):** **`$53.99` low / `$99.36` expected / `$198.03` `2×`-rate base / `$330.00` genuine `2×` ceiling** (`41.11 h` exp / `68.51 h` stress GPU-node-hrs). Deferred by default because unbenchmarked GPU overhead buys only a cross-genotype leaf track restricted to `Q1` translational agreement on reciprocal sequence-identical `B73 <-> W22` `DEV` (`chr1,4,7,10`) loci.

---

## 5. Mandatory `AGENTS.md` §4 Provenance, Streaming SHA256 & Termination Controls (`B12`/`B13`)

Every AWS EC2 Spot run across Tier 1 #3a, #3b, #4, and #5 enforces `aws_cost_model_assumptions.security_provenance_and_termination_policy`:
1. **Strict Secret & Endpoint Isolation:** All `.pem` SSH keys, EC2 public/private IPs and hostnames, AWS IAM credentials, account IDs, and private S3 bucket URIs MUST remain strictly outside git (`~/.ssh/` and ephemeral shell env vars only; zero secrets committed).
2. **Streaming Raw-Input SHA256 & Four-Layer Immutable Manifests (`B12`):** Every FASTQ stream computes an immutable raw-input SHA256 digest on the fly via process substitution **`curl -fSL <url> | tee >(sha256sum > <run>.fastq.gz.sha256) | ...`** (never relying on ENA MD5s or output hashes alone!). Every run/batch emits a JSON manifest recording: (i) raw-input streaming SHA256 + byte count + ENA MD5 + URL, (ii) reference FASTA & aligner-index SHA256, (iii) chromosome/partition lock manifest SHA256 verified **BEFORE** outcome generation, and (iv) retained output SHA256 + pinned tool/container versions (`bwa-mem2`, `bowtie2`, `samtools`, `bcftools`, `cutadapt`, `python3`) + sanitized stdout/stderr logs (IPs/hostnames/ARNs/bucket URIs stripped).
3. **Explicit Termination & External Post-Run Residual Controls (`B12`):**
   - Launch every instance with **`InstanceInitiatedShutdownBehavior=terminate`** so trap-guarded `sudo shutdown -h now` on completion, fatal error, or hard max-runtime watchdog actually **terminates** the EC2 instance rather than stopping it with lingering EBS charges.
   - Launch Spot requests with **`InstanceInterruptionBehavior=terminate`** (distinct from guest-initiated shutdown; governs AWS capacity reclamation) and **`DeleteOnTermination=true`** on scratch EBS volumes.
   - **External Post-Run Residual Check:** A guest shutdown trap alone cannot certify termination. After every benchmark or batch exits, the local operator control plane MUST run `aws ec2 describe-instances`, `aws ec2 describe-volumes`, and `aws ec2 describe-spot-instance-requests` to confirm **`0` running/stopped instances, `0` orphaned EBS volumes, and `0` open Spot requests**.
4. **Separate Benchmark vs. Scale-Up Authorization (`B11`/`B13`):** Written O.J.R. sign-off + live Spot price history quotes + `0` open `[BLOCKING]` steers are required separately for (a) each 1-unit benchmark and (b) any scale-up after empirical repricing. Runtime safety telemetry in `results/aws_plan_tier1_others_sizing.json` is measured programmatically per invocation (zero static safety declarations).
