# Stage-0 AWS EC2 Spot Engineering & Cost Blueprint — Tier 1 #2: *Paramecium tetraurelia* `Exp B` (`ISWI1` / `ICOP` IES Excision Fidelity)

**Schema & Audit Manifest:** [`results/aws_plan_paramecium_sizing.json`](../../results/aws_plan_paramecium_sizing.json) (`AWS_PLAN_TIER1_PARAMECIUM_EXPB_v2`)  
**Regenerating Script:** [`investigations/tree_of_life/aws_plan_paramecium_sizing.py`](../../investigations/tree_of_life/aws_plan_paramecium_sizing.py) (`script_sha256: 58cdc836675e4a18...`)  
**Runtime Execution Audit (Measured for Current Script Run Only — `B13`):** `OMP_NUM_THREADS=1`, `python_optimize_flag=1` (`python3 -O`), `ast_assert_count_measured=0`, `peak_rss_mb_measured=192.46 MB` (`< 250 MB`), `sequencing_data_urls_fetched_measured=0`, `biological_outcome_urls_fetched_measured=0`, `total_mb_fetched_measured=41.834 MB` (max single metadata/paralogy fetch `27.270 MB`; note this runtime audit certifies only the current script execution and does not certify prior untracked working-tree history outside Git).  
**Prior Repo Exposure:** `0%` (*Paramecium tetraurelia* MIC/MAC+IES and `PRJEB21344`/`PRJEB64685` have never been scored in `weft-phase`)

---

## 1. Executive Summary (Codex Audit `B4`, `W2`, `B9`–`B13` Resolved)

- **Live ENA Inventory (`PRJEB21344` + `PRJEB64685`):** **`37` total paired-end runs** (`281.628 GB` effective decimal download volume = `268.091 GB` ENA `fastq_bytes` + **`13.537 GB` `submitted_ftp`-only fallback** on `ERR9746266` & `ERR9746267` where ENA reports `fastq_bytes = 0` and missing `fastq_md5`).
  - **DNA-only runs (`22` runs, `256.377 GB` effective):** `8` primary `Exp B` WGS retention/alternative-boundary runs (`63.761 GB`), `2` secondary WGS cofactor/pilot runs (`15.067 GB`), `6` `PGM`-co-depletion DNA-input WGS controls (`27.858 GB`), and `6` `PGM`-co-depletion developing-MAC Atlantis dsDNase-seq nucleosome-density runs (`149.690 GB` effective; strictly separate from WGS retention).
  - **Excluded transcriptomic QC runs (`15` runs in `PRJEB64685`, `25.251 GB`):** `11` `Oligo-dT` mRNA-seq KD-efficiency libraries (`21.009 GB`) + `4` small RNA-seq libraries (`4.242 GB`) — strictly excluded from the AWS DNA pipeline.
- **Dual-Inventory Hash Deduplication vs. Biological Reuse (`W2`):**
  - Audited dynamically across **BOTH `submitted_md5` (`44/44` runs populated) AND `fastq_md5` (`42/44` populated; `ERR9746266` & `ERR9746267` flagged as missing `fastq_md5` and covered via `submitted_md5`)** across `PRJEB12406`, `PRJEB21344`, and `PRJEB64685`.
  - **File-level vs. biological reuse (`W2`):** `PRJEB21344` (2022) and `PRJEB64685` (2025) share **`0` overlapping `submitted_md5` and `0` overlapping `fastq_md5` run-pairs**, confirming distinct deposited FASTQ files (fresh `ND7-KD` `ERR12053504` and `ND7/PGM-KD` controls `ERR12053508`/`ERR12057048` in 2025). **Non-overlapping file MD5s do NOT establish biological independence:** Singh et al. 2025 (`PMC11789628`) explicitly reused Singh et al. 2022 (`PMC9670198`) `ISWI1`-KD data as a published positive control (zero `ISWI1`-KD runs exist in `PRJEB64685`). Primary `ISWI1`-KD vs. `ND7`-KD remains strictly **`n = 2` biological replicates** (`PRJEB21344`), and `ICOP1`/`ICOP2`/`ICOP1/2` remains strictly **`n = 1` per condition** (`PRJEB64685`).
  - **2017 (`PRJEB12406`) vs. 2022 (`PRJEB21344`) deduplication catch:** **`3` WGS runs in `PRJEB21344` are `100%` `submitted_md5`-identical re-deposits of `PRJEB12406` (Swart et al. 2017):** `ERR2010817` == `ERR1212639`, `ERR2010820` == `ERR1212640`, `ERR2010818` == `ERR1212638`. **NEVER pool `PRJEB12406` with `PRJEB21344`.**
- **Genuine WGD-Ohnolog Connected-Component Partition Locked Pre-`B0` (`B4`):**
  - Constructed directly from live NCBI `GCA_000165425.1` (`697` scaffolds, `72,094,543 bp`, `39,642` genes), Ensembl Protists Compara release 116 (`331,511` unique within-species paralog pairs; `327,222` cross-scaffold), canonical strain 51 IES GFF3 (`44,928` exact IESs, `0` unmatched scaffolds), and cross-validated at **`100.0%` (`103/103`)** scaffold-edge recall against published Johri/Gout WGD1 ohnologs (**zero artificial pairs/quartets/octets, zero `B0` read-alignment circularity**).
  - **Empirical giant-component discovery:** Transitive **WGD1+WGD2** collapses **`93.538%`** of MAC bp (`226` scaffolds, `42,203 / 44,928` = `93.935%` of IESs) into one giant component, **WGD1+WGD2+WGD3** collapses **`96.333%`** (`236` scaffolds, `43,404` IESs), and unfiltered `>=80%`-id paralogs collapse **`96.448%`** (`263` scaffolds, `43,471` IESs).
  - **Adopted policy & locked manifest (`manifest_sha256: 4e21542c14bb40f77d2c356f313ee3ea600fc60a5576f5538c90c6ee9f93d1e0`):** Lock atomic components at **WGD1 syntenic ohnolog blocks (`RBH >= 50%` identity, `>= 3` collinear anchors within `<= 15`-gene gap; `529` components, `51` multi-scaffold blocks, largest = `11.706% < 25%`)**, apply deterministic reference-only min-cut refinement minimizing cross-partition `WGD2+WGD3 + RBH_all + >=80%-id` links within `[74.75%, 75.25%]` MAC bp, and pre-register an immutable `VAULT_FINAL` paralogy-exclusion mask (`1,371` IESs, `masked_ies_list_sha256: c5828e3334880484...`). Result:
    - **`DEV`:** `526` scaffolds (`400` WGD1 components, `38` multi-scaffold blocks, **Kish `N_eff_IES = 18.65`**, `N_eff_bp = 18.47`), `54,249,592 bp` (**`75.2478%`**), **`33,987` exact IESs (`75.648%`)**, `461` long isolated IESs (`L >= 300 bp`, `> 250 bp` from neighbor).
    - **`VAULT_FINAL`:** `171` scaffolds (`129` WGD1 components, `13` multi-scaffold blocks, **Kish `N_eff_IES = 8.87`**, `N_eff_bp = 9.38`), `17,844,951 bp` (**`24.7522%`**), `10,941` raw IESs (`24.352%`), of which **`9,570` (`87.47%`) are strictly paralogy-clean** (`145` paralogy-clean long isolated IESs).
    - **Cross-partition leakage:** **`0.000%` (`0/10,083`)** WGD1 syntenic (`RBH >= 50%`), **`0.000%` (`0/10,604`)** WGD1 syntenic (`RBH all`), **`1.320%` (`265/20,079`)** WGD1+WGD2 syntenic (down `28×` from naive `36.605%`), and **`5.365%` (`1,330/24,792`)** WGD1+WGD2+WGD3 syntenic (down `6.9×` from naive `36.814%`), with all residual cross-split paralog host genes masked out of `VAULT_FINAL`.
- **Verified AWS EC2 Instances (`B9`), Separated `B0-res` / `B0-rep` (`B11`), & Genuine `2×`+Retry Budget (`B10`, `eu-west-2` London, Modelled Pending Live Spot Quote):**
  - Primary x86_64: **`c6id.4xlarge`** (`16` vCPU, `32 GiB` RAM, `950 GB` NVMe, strictly `1` library in flight, `<= 75.0 GB` peak scratch); ARM64 alternative: **`c7gd.4xlarge`** (`16` vCPU Graviton3, `32 GiB` RAM, `950 GB` NVMe, `1` library in flight, `<= 75.0 GB`); 2-library concurrent x86_64 alternative: **`c6id.8xlarge`** (`32` vCPU, `64 GiB` RAM, `1,900 GB` NVMe, `2` libraries concurrently, **`<= 160.0 GB`** peak scratch).
  - **`B0-res` (1st Authorized Unit — `1` Single Library `ERR2010816`, `7.818 GB`):** `c6id.4xlarge` **`$0.42` Base / `$0.85` `2×` / `$1.19` `2×`+Retry Ceiling** (`c7gd.4xlarge`: `$0.38` / `$0.77` / `$1.08`).
  - **`B0-rep` (2nd Separate Auth — Replicate Concordance `+3` Incremental Runs, `26.584 GB`):** `c6id.4xlarge` **`$1.01` Base / `$2.01` `2×` / `$2.52` `2×`+Retry Ceiling** (standalone 4-run: `$1.33` / `$2.64` / `$3.29`).
  - **`B1` Core `Exp B` WGS (`8` WGS runs, `63.761 GB`, zero DNase-seq):** `c6id.4xlarge` **`$2.57` Base / `$5.11` `2×` / `$6.12` `2×`+Retry Ceiling**.
  - **`B2` Developing-MAC `PGM` DNase-seq Control Only (`8` runs, `160.317 GB`, strictly separate):** `c6id.4xlarge` **`$3.91` Base / `$7.79` `2×` / `$9.28` `2×`+Retry Ceiling**.
  - **`B2` Combined Core WGS + Core DNase-seq (`16` runs, `224.078 GB`):** `c6id.4xlarge` **`$6.33` Base / `$12.60` `2×` / `$14.82` `2×`+Retry Ceiling** (`B2` full all `22` DNA runs: `$7.50` / `$14.93` / `$17.50`).

---

## 2. Live ENA, Zenodo & GitHub Metadata Audit

### 2.1 Why Raw ENA Processing Is Strictly Required
Inspection of the live `Swart-lab/ICOP_code` and `Swart-lab/IES_nuc_density` GitHub schemas (directory listings/metadata only; zero outcome values read) confirms why raw ENA FASTQ processing via `ParTIES` (`MIRET` + `MILORD`) is unavoidable for `Exp B`:
1. `Swart-lab/ICOP_code/Nucleosome_density/input_files/ICOP_IRS.tab.gz` (`635,752 B`) stores **summary `IRS` ratios ONLY** (`ies_name`, `ICOP1`, `ICOP2`, `ICOP1_2`, `ICOP1_2_PGM_MAC`, `CTRL_ICOP`, `CTRL_PGM_MAC_ICOP`) — `extend_miret_table.py` drops raw `ies+` (retained) and `ies-` (precisely excised) molecule counts required by Astra's overdispersed binomial model.
2. `ICOP_IRS.tab.gz` omits `PRJEB21344` per-replicate `ISWI1-KD1`/`ISWI1-KD2`/`ND7-KD1`/`ND7-KD2` counts and omits all **`ParTIES MILORD` alternative-`TA` boundary-choice junctions and callable coverage denominators**.
3. Edmond (`10.17617/3.ZBOLU8`) returns `HTTP 403 Forbidden` to automated clients, whereas ENA (`PRJEB21344` & `PRJEB64685`) is open, live, checksummed, and `< 2 ms` from AWS `eu-west-2`.

### 2.2 Project-Level Summary (`PRJEB64685`, `PRJEB21344`, and `PRJEB12406` Dedup Reference)

| BioProject | Study / Paper | Total Runs | Layout | ENA `fastq_bytes` (GB) | `submitted_ftp` Fallback (GB) | Effective Download (GB) | Strategy Breakdown |
|---|---|---:|---|---:|---:|---:|---|
| **`PRJEB21344`** (`ERP023586`) | Singh et al. 2022 (*EMBO J.*, `PMC9670198`; Univ. Bern) | `14` | `100% PAIRED` | `122.066` | `13.537` (`ERR9746266/67`) | **`135.603`** | `10` WGS (`61.926 GB`), `4` DNase-seq tagged `MNase-Seq` (`73.677 GB` eff) |
| **`PRJEB64685`** (`ERP149877`) | Singh et al. 2025 (*Genome Res.*, `PMC11789628`; MPI Dev. Biol.) | `23` | `100% PAIRED` | `146.025` | `0.000` | **`146.025`** | `6` WGS (`44.760 GB`), `2` DNase-seq tagged `MNase-Seq` (`76.013 GB`), `15` OTHER mRNA/sRNA (`25.251 GB`) |
| **Combined `Exp B` Target** | `PRJEB21344` + `PRJEB64685` | **`37`** (`22` DNA) | `100% PAIRED` | **`268.091`** | **`13.537`** | **`281.628`** (`256.377` DNA) | `16` WGS (`106.686 GB`), `6` DNase-seq (`149.690 GB` eff), `15` excluded RNA (`25.251 GB`) |
| *`PRJEB12406`* (`ERP013880`) | *Swart et al. 2017 (dedup reference ONLY — DO NOT POOL)* | *`7`* | *`100% PAIRED`* | *`61.351`* | *`0.000`* | *`61.351`* | *`7` WGS (`3` runs `submitted_md5`-identical to `PRJEB21344`)* |

> **ENA `read_count` Convention Audit:** In `PRJEB21344` & `PRJEB12406` (`2017–2022`), ENA `read_count` records **paired spots** (`2×75`, `2×125`, or `2×150 bp`). In `PRJEB64685` (`2023` NextSeq 2000 / NovaSeq 6000), ENA `read_count` records **individual mate reads** (`151.0`, `101.0`, or `150.0 bp/mate`). All downstream compute sizing converts strictly to **read pairs**.

### 2.3 Bucket 1 — WGS Retention & Alternative-Boundary Libraries (`ISWI1`-KD, `ICOP`-KD, & Controls)

| Project | Run | Condition / Role | Rep Group | Instrument | Mate Len (bp) | Inferred Pairs | Eff. Size (GB) | Pipeline Scope |
|---|---|---|---|---|---:|---:|---:|---|
| `PRJEB21344` | `ERR2010816` | `ISWI1-KD` (`ISWI1-KD(b)` / `ISWI-KD1`) | `ISWI1_vs_ND7_rep1` | HiSeq 3000 | `125.0` | `47,934,959` | `7.818` | **Primary (`B0-res` + `B1`)** |
| `PRJEB21344` | `ERR2010819` | `ND7-KD (CTRL)` (`ND7-KD1`) | `ISWI1_vs_ND7_rep1` | HiSeq 3000 | `125.0` | `47,539,144` | `7.510` | **Primary (`B0-rep` + `B1`)** |
| `PRJEB21344` | `ERR2010817` | `ISWI1-KD` (`ISWI1-KD(a)` / `ISWI-KD2` == `ERR1212639`) | `ISWI1_vs_ND7_rep2` | HiSeq 3000 | `150.2` | `43,603,348` | `8.874` | **Primary (`B0-rep` + `B1`)** |
| `PRJEB21344` | `ERR2010820` | `ND7-KD (CTRL)` (`ND7-KD2` == `ERR1212640`) | `ISWI1_vs_ND7_rep2` | HiSeq 3000 | `150.4` | `49,490,633` | `10.201` | **Primary (`B0-rep` + `B1`)** |
| `PRJEB64685` | `ERR12053504` | `ND7-KD (CTRL)` (fresh 2025 CTRL) | `ICOP_2025_wgs_n1` | NextSeq 2000 | `151.0` | `45,720,883` | `6.631` | **Primary (`B1`)** |
| `PRJEB64685` | `ERR12053505` | `ICOP1-KD` (`ICOPa` / `WCP1_S30`) | `ICOP_2025_wgs_n1` | NextSeq 2000 | `151.0` | `56,951,448` | `8.495` | **Primary (`B1`)** |
| `PRJEB64685` | `ERR12053506` | `ICOP2-KD` (`ICOPb` / `WCP2_S31`) | `ICOP_2025_wgs_n1` | NextSeq 2000 | `151.0` | `66,357,012` | `9.620` | **Primary (`B1`)** |
| `PRJEB64685` | `ERR12053507` | `ICOP1/2-KD` (`ICOPa/b` / `WCP1_2_S32`) | `ICOP_2025_wgs_n1` | NextSeq 2000 | `151.0` | `31,649,190` | `4.612` | **Primary (`B1`)** |
| *Subtotal Core* | *`8` runs* | *Core `ISWI1` (`34.402 GB`) + `ICOP` (`29.359 GB`)* | *`n=2` `ISWI1`, `n=1` `ICOP`* | — | — | *`389,246,617`* | ***`63.761`*** | ***`B1_core_exp_b_wgs`*** |
| `PRJEB21344` | `ERR2010818` | `PTCAF1-KD` (== `ERR1212638`) | `PTCAF1_single` | HiSeq 3000 | `150.4` | `53,055,251` | `11.013` | Secondary cofactor (`B1_ext`) |
| `PRJEB21344` | `ERR2798681` | `WCP1/2-KD` (2018 early `ICOP1/2` pilot; no 2018 CTRL) | `WCP1_2_2018_pilot_unmatched` | HiSeq 3000 | `150.4` | `22,707,010` | `4.053` | Exclude from `ISWI1` primary |

### 2.4 Bucket 2 — Developing-MAC Nucleosome-Density Libraries (`PGM` Co-Depletion — Strictly Separate from WGS Retention!)

> **Critical Biological Qualification (`B4`):** In both Singh et al. (2022) and Singh et al. (2025), nucleosome density on IESs is assayed by **Atlantis dsDNase-seq (`125–175 bp` fragment size-selection; tagged `MNase-Seq` in ENA)** in **`PGM` co-depleted developing new macronuclei (anlagen)** paired with matched `PGM`-co-depletion WGS DNA-input controls (arresting PiggyMac excision so IESs remain present). These developing-MAC density controls are kept **strictly separate** from Bucket 1 WGS excision-retention outcomes and are **never** untreated germline MIC or vegetative somatic MAC maps.

| Project | Run | Assay Role | Condition | Pair Group | Instrument | Mate Len (bp) | Inferred Pairs | Eff. Size (GB) | Hash / Source Note |
|---|---|---|---|---|---|---:|---:|---:|---|
| `PRJEB21344` | `ERR2798685` | DNA-input WGS | `ND7/PGM-KD` (`PGM_MAC1`) | `ISWI1_PGM_nuc_pair` (`n=1`) | HiSeq 3000 | `150.3` | `23,141,207` | `3.942` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR2798686` | DNA-input WGS | `ISWI1/PGM-KD` (`ISWI1/PGM_MAC`) | `ISWI1_PGM_nuc_pair` (`n=1`) | HiSeq 3000 | `150.4` | `28,662,165` | `4.820` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR2798687` | DNase-seq (`125–175 bp`) | `ISWI1/PGM-KD` (`I1Pg18`) | `ISWI1_PGM_nuc_pair` (`n=1`) | HiSeq 2000 | `144.9` | `180,780,227` | `29.343` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR2798688` | DNase-seq (`125–175 bp`) | `ND7/PGM-KD` (`Pg18`) | `ISWI1_PGM_nuc_pair` (`n=1`) | HiSeq 2000 | `137.9` | `204,046,600` | `30.797` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB64685` | `ERR12053508` | DNA-input WGS | `ND7/PGM-KD` (`PGM_ND7_S29`) | `ICOP_PGM_nuc_pair` (`n=1`) | NextSeq 2000 | `151.0` | `56,508,185` | `8.171` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB64685` | `ERR12053509` | DNA-input WGS | `ICOP1/2/PGM-KD` (`WCP1_2_PGM_S33`) | `ICOP_PGM_nuc_pair` (`n=1`) | NextSeq 2000 | `151.0` | `48,498,502` | `7.231` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB64685` | `ERR12057047` | DNase-seq (`125–175 bp`) | `ICOP1/2/PGM-KD` (`511-1`) | `ICOP_PGM_nuc_pair` (`n=1`) | NextSeq 2000 | `101.0` | `377,741,100` | `37.042` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB64685` | `ERR12057048` | DNase-seq (`125–175 bp`) | `ND7/PGM-KD` (`511-2 DNAseSeq`) | `ICOP_PGM_nuc_pair` (`n=1`) | NextSeq 2000 | `101.0` | `397,847,864` | `38.971` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR9746264` | DNA-input WGS (opt.) | `ND7/PGM-KD` (`EV_PGM` / `ERS12021512`) | `NOWA1_PGM_nuc_pair` (`n=1`) | NovaSeq 6000 | `75.2` | `23,198,590` | `1.840` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR9746265` | DNA-input WGS (opt.) | `NOWA1/2/PGM-KD` (`N1Pgm` / `ERS12021513`) | `NOWA1_PGM_nuc_pair` (`n=1`) | NovaSeq 6000 | `75.2` | `23,428,746` | `1.855` | ENA `fastq_ftp` (both MD5s) |
| `PRJEB21344` | `ERR9746266` | DNase-seq (opt.) | `NOWA1/2/PGM-KD` (`ERS12021514`) | `NOWA1_PGM_nuc_pair` (`n=1`) | NovaSeq 6000 | *N/A* | *`~92.73M` est.* | **`6.954`** | **`submitted_ftp` ONLY (`fastq_md5` missing)** |
| `PRJEB21344` | `ERR9746267` | DNase-seq (opt.) | `ND7/PGM-KD` (`ERS12021515`) | `NOWA1_PGM_nuc_pair` (`n=1`) | NovaSeq 6000 | *N/A* | *`~87.77M` est.* | **`6.583`** | **`submitted_ftp` ONLY (`fastq_md5` missing)** |

- **Bucket 3 (Excluded from AWS DNA Pipeline — `PRJEB64685` `OTHER`, `15` runs, `25.251 GB`):** `11` `Oligo-dT` mRNA-seq KD-efficiency libraries (`ERR12057011`–`ERR12057021`, `21.009 GB`) + `4` small RNA-seq libraries (`ERR12057053`–`ERR12057056`, `4.242 GB`).
- **Bucket 4 (Comparative IES Catalogue & Reference Assets):**
  - **Zenodo `4836464`** (`10.5281/zenodo.4836464`, Sellis et al. 2021 *PLOS Biol.*, `2021-01-04`): `PaperReproducibility_v3.tar.gz` = **`221.51 MB`** (`221,513,697 B`, `md5:459940f944434418f0508c3fc4fc046a`) — 9-species comparative IES catalogue & evolutionary age assignments.
  - ***P. tetraurelia* Reference & Paralogy Assets (Live-Verified SHA256s in Stage 0):** `GCA_000165425.1` assembly report (`0.065 MB`, `sha256: 1ba0d58f5269efb1...`), NCBI `feature_table.txt.gz` (`1.143 MB`, `sha256: 3d9f458fcbbeb29e...`), Ensembl Protists Compara `116` homologies (`27.270 MB`, `sha256: fe8efd05a111ddcc...`), Swart-lab `internal_eliminated_sequence_MAC_with_IES.gff3` (`13.052 MB`, `sha256: 05607f487e38ee5f...`, exact `44,928` strain 51 IESs), and Johri/Gout `duplicates.flipped.zip` (`0.227 MB`, `sha256: eb484c9577332ad8...`).

### 2.5 Dual-Inventory Hash Audit (`submitted_md5` + `fastq_md5`) & Biological Reuse Distinction (`W2`)

| Comparison (`44` Total Runs Audited) | `submitted_md5` Matches (`44/44` present) | `fastq_md5` Matches (`42/44` present) | Missing-Hash Flags | Interpretation (`W2`) |
|---|---:|---:|---|---|
| `PRJEB12406` (`2017`) ↔ `PRJEB21344` (`2022`) | **`3` run-pairs** (`ERR1212639==ERR2010817`, `ERR1212640==ERR2010820`, `ERR1212638==ERR2010818`) | `0` | `ERR9746266`, `ERR9746267` lack `fastq_md5` | Exact file-level re-deposits of Rep 2 & `PTCAF1`; **NEVER pool `PRJEB12406` with `PRJEB21344`** |
| `PRJEB21344` (`2022`) ↔ `PRJEB64685` (`2025`) | **`0` run-pairs** | **`0` run-pairs** | `0` runs lack both hashes; `2` lack `fastq_md5` only | Distinct deposited files (`ERR12053504`/`508`/`7048` are fresh 2025 controls), **NOT biological independence**: Singh et al. 2025 (`PMC11789628`) explicitly reused Singh et al. 2022 (`PMC9670198`) `ISWI1`-KD as a positive control. Primary `ISWI1`-KD stays `n=2`; `ICOP` stays `n=1`. |

---

## 3. Genuine WGD-Ohnolog Connected-Component Graph & Locked `75/25` Partition (`B4`)

### 3.1 Real Connected-Component Structure Across WGD Tiers (Empirical Giant-Component Discovery)
Replacing all artificial rank-ordered scaffold groupings, `aws_plan_paramecium_sizing.py` builds the **actual** *P. tetraurelia* paralogy graph directly over all **`697` MAC scaffolds (`72,094,543 bp`, `39,642` mapped genes, `44,928` exact canonical IESs with `0` unmatched scaffolds)** using live Ensembl Protists Compara release 116 (`331,511` unique within-species paralog gene pairs; `327,222` cross-scaffold; `12,724` cross-scaffold RBH pairs; `11,261` RBH pairs `>= 50%` protein identity), detecting collinear syntenic ohnolog blocks (`>= 3` anchors within `<= 15`-gene gap). External cross-validation against the published Johri/Gout WGD1 ohnolog table (`duplicates.flipped.zip`, `103` scaffold edges, `1,947` gene pairs) confirms **`100.0%` (`103/103`) scaffold-edge recall**.

| Genuine Graph Regime (Live `697` MAC Scaffolds, `44,928` IESs) | Scaffold Edges | Supporting Gene Pairs | Total Comps (`Multi-Scaf`) | Giant Comp (Scaf / `% bp` / IES `%`) | Kish `N_eff` (IES) | `75/25` Partitionable? |
|---|---:|---:|---:|---|---:|---|
| Unmerged `697` scaffolds *(baseline — NOT WGD-safe)* | `0` | `0` | `697` (`0`) | `1` scaf / `1.362%` / `588` (`1.309%`) | `172.53` | Yes (leaks `38.0%` WGD1!) |
| Published Johri/Gout WGD1 subset *(external xval)* | `103` | `1,947` | `595` (`70`) | `9` scaf / `5.590%` / `2,588` (`5.760%`) | `62.51` | Yes (partial gene subset) |
| **WGD1 Syntenic (`RBH >= 50%`, `>= 3` anchors) — LOCKED ATOMIC LAYER** | **`188`** | **`10,083`** | **`529` (`51`)** | **`25` scaf / `11.706%` / `5,489` (`12.217%`)** | **`26.75`** | **YES (`< 25%`, `100%` WGD1 xval)** |
| WGD1 Syntenic (`RBH all`, `>= 3` anchors) | `216` | `10,604` | `514` (`36`) | `39` scaf / `17.099%` / `7,896` (`17.575%`) | `15.54` | Yes (absorbs `<50%` WGD2 links) |
| **WGD1 + WGD2 Syntenic (`top-3 >= 35%`, `>= 3` anchors)** | **`504`** | **`20,079`** | **`463` (`3`)** | **`226` scaf / `93.538%` / `42,203` (`93.935%`)** | **`1.13`** | **NO — GIANT COMPONENT!** |
| **WGD1 + WGD2 + WGD3 Syntenic (`top-7 >= 25%`, `>= 3` anchors)** | **`987`** | **`24,792`** | **`461` (`2`)** | **`236` scaf / `96.333%` / `43,404` (`96.608%`)** | **`1.07`** | **NO — GIANT COMPONENT!** |
| **All Paralogs `min_id >= 80%` (unsyntenic)** | **`1,407`** | **`10,538`** | **`432` (`4`)** | **`263` scaf / `96.448%` / `43,471` (`96.757%`)** | **`1.07`** | **NO — GIANT COMPONENT!** |

### 3.2 Giant-Component Policy, Pre-`B0` Lock & Cross-Partition Leakage Comparison
Because post-WGD rearrangements cause **WGD1+WGD2 (`93.538%`)** and **WGD1+WGD2+WGD3 (`96.333%`)** to collapse into a single giant component, transitive WGD1+2+3 components cannot be partitioned at `75%/25%`. We therefore lock a concrete three-part **Giant-Component Policy** strictly from reference & annotation metadata **BEFORE any `B0` alignment**:
1. **Atomic WGD1 Component Layer:** Freeze atomic units at the **`529` WGD1 syntenic connected components** (`RBH >= 50%`, `>= 3` collinear anchors; `51` multi-scaffold WGD1 homeolog blocks + `478` singletons; giant = `11.706% < 25%`; `100.0%` recall of published Johri/Gout WGD1 edges). Whole scaffolds remain atomic, keeping both `5'`/`3'` ends of every IES and all intra-scaffold neighbors strictly together.
2. **Deterministic Reference-Only Min-Cut `75%/25%` Partition:** Partition the `529` atomic WGD1 components using deterministic Kernighan-Lin 1-flip / 2-swap min-cut refinement minimizing cross-partition `WGD1+2+3` syntenic, `RBH_all`, and `>= 80%`-id paralog edges within `[74.75%, 75.25%]` MAC bp (**zero `VAL_DEV`**).
3. **Immutable `VAULT_FINAL` Paralogy-Exclusion Mask + Zero `B0` Circularity:** Pre-register an exclusion mask dropping every `VAULT_FINAL` IES whose host gene (`37,406 / 44,928` = `83.26%` of IESs lie inside annotated MAC genes) has ANY residual cross-partition `WGD1+2+3` syntenic, `RBH_all`, or `>= 80%`-id paralog in `DEV` (`1,371` masked IESs; `masked_ies_list_sha256: c5828e3334880484460b8d37cf53ee1cacf1628800d964339a3d20790e658e5b`). **Eliminating `B0` circularity:** the `697`-scaffold partition manifest (`manifest_sha256: 4e21542c14bb40f77d2c356f313ee3ea600fc60a5576f5538c90c6ee9f93d1e0`, stored in full inside `results/aws_plan_paramecium_sizing.json`) is **locked now**. Any cross-partition multi-mapping reads (`MAPQ < 10` or `XA`/`NH > 1`) observed later during `B0-res`, or `±250 bp` flank self-homology / `k=50/100` mappability hits, become an **additive post-lock QC exclusion mask** and NEVER alter scaffold-to-split membership.

| Partition Method (`GCA_000165425.1`, `44,928` IESs) | `DEV` bp (`%`) / IESs / Comps (`Kish N_eff`) | `VAULT_FINAL` bp (`%`) / Raw IESs / **Paralogy-Clean IESs (`%`)** | Cross-Split WGD1 (`RBH>=50%` / `all`) | Cross-Split `WGD1+2` / `WGD1+2+3` | Cross-Split `id >= 80%` | Long Isolated IESs (`DEV` / `VAULT` clean) |
|---|---|---|---|---|---|---|
| Naive unmerged `697` scaffolds *(NOT WGD-safe)* | `54,070,527` (`74.9995%`) / `33,790` / `521` (`128.94`) | `18,024,016` (`25.0005%`) / `11,138` / `5,123` (`46.00%`) | `38.014%` / `37.995%` | `36.605%` / `36.814%` | `37.208%` | `465` / `95` |
| WGD1 atomic (`529` comps), greedy `75/25` | `54,070,757` (`74.9998%`) / `33,426` / `394` (`18.30`) | `18,023,786` (`25.0002%`) / `11,502` / `8,879` (`77.20%`) | `0.000%` / `0.368%` | `10.030%` / `12.919%` | `9.679%` | `463` / `135` |
| **LOCKED WGD1 atomic + `WGD2/3/hi80` min-cut `75/25`** | **`54,249,592` (`75.2478%`) / `33,987` / `400` (`18.65`)** | **`17,844,951` (`24.7522%`) / `10,941` / `9,570` (`87.47%`)** | **`0.000%` / `0.000%`** | **`1.320%` / `5.365%`** | **`6.159%`** | **`461` / `145`** |

> **Effective Independent-Unit Qualification (`B4`):** Although `DEV` contains **`33,987` raw IESs** (`>> 5,000` locus floor) across `400` WGD1 connected components (`38` multi-scaffold WGD1 homeolog blocks + `362` singletons), the unequal block sizes yield **Kish effective independent component count `N_eff_IES = 18.65` in `DEV` and `N_eff_IES = 8.87` in `VAULT_FINAL`** (`N_eff_bp = 18.47` and `9.38`). All block-clustered variance estimators, wild/block bootstraps, and `MDE` claims must use these genuine WGD1 homeolog blocks rather than treating `44,928` IESs as i.i.d.

---

## 4. Stream-and-Discard AWS Pipeline, Separated `B0-res` / `B0-rep` Gates & Cost Model (`B9`–`B12`)

### 4.1 Per-Library Stream-and-Discard Architecture & Concurrency-Safe Scratch Bounds (`B11`)
1. **Reference Staging (Once per Node, `< 2 GB`):** Stage `ptetraurelia_mac_51.fa` (`GCA_000165425.1`), `internal_eliminated_sequence_MAC_with_IES.gff3`, deterministically build `ptetraurelia_mac_51_with_ies.fa` via `ParTIES RefIES`, build `bowtie2` (`MAC` + `MAC+IES`) and `hisat2` (`MAC+IES`) indices on local NVMe (`/mnt/nvme/refs/`), and record their SHA256 manifest.
2. **Explicit Concurrency-Matched NVMe Scratch Ceilings (No Contradiction):**
   - **`c6id.4xlarge` / `c7gd.4xlarge` (`950 GB` local NVMe, strictly `1` library in flight):** WGS max run (`ERR2010818` `11.013 GB`) peaks at `<= 43.0 GB` NVMe (`11.0 GB` gz + `22.0 GB` dual BAMs + `6.0 GB` sort tmp + `4.0 GB` refs/logs); DNase-seq max run (`ERR12057048` `38.971 GB`) peaks at `<= 73.0 GB` NVMe (`39.0 GB` gz + `18.0 GB` size-selected BAM + `12.0 GB` sort tmp + `4.0 GB` refs/logs). Hard 1-library ceiling = **`75.0 GB`** (`12.7×` headroom vs `950 GB` NVMe).
   - **`c6id.8xlarge` (`1,900 GB` local NVMe, `2` libraries concurrently @ `16` threads each):** Budgeted explicitly at `<= 88.0 GB` (WGS × 2) and `<= 150.0 GB` (DNase × 2) with hard 2-library ceiling = **`160.0 GB`** (`11.9×` headroom vs `1,900 GB` NVMe — NEVER claiming `< 80 GB` at 2-library concurrency).
3. **Anti-Bloat & Streaming Raw-Input SHA256 Rule (`B12`):**
   - Stream every ENA FASTQ download through **`curl -sSL <url> | tee >(sha256sum > run_R1.sha256) >(md5sum > run_R1.md5) > run_R1.fastq.gz`** — verifying ENA `md5` AND recording an immutable raw-input `SHA256` before alignment.
   - **NEVER `gunzip` FASTQs to disk** and **NEVER write uncompressed `.sam`** (`hisat2 | awk 125-175bp | samtools view -f 2 -b | samtools sort`). Upload compact `< 50 MB`/run (`MIRET`/`MILORD`) or `< 100 MB`/run (`htseq`/midpoint) outputs + SHA256 manifest to private S3, then `rm -rf` FASTQ & BAM immediately.

### 4.2 Two Separately Priced & Authorized Benchmark Gates (`B0-res` → `B0-rep`, `B11`)
1. **`B0-res` (1st Authorized Unit — Single-Library Resource & Schema Benchmark):** **`1` single WGS library (`ERR2010816`, `ISWI1-KD1`, `7.818 GB`, `47,934,959` pairs)**. Must pass 3 gates before any further authorization:
   - *`MAC+IES` `TA` Parity & Schema:* `100.0%` coordinate/sequence parity between `GCA_000165425.1`, `ParTIES RefIES`, and `internal_eliminated_sequence_MAC_with_IES.gff3`; non-null integer `(ies+, ies-)` from `MIRET` across `44,928` IESs with `> 85%` properly-paired mapping rate; valid `MILORD` alternative-`TA` junctions + callable coverage denominators; verified streaming raw-input SHA256.
   - *Measured Telemetry:* Empirically log `ENA -> eu-west-2` ingress MB/s, per-stage CPU & wall time, whole-process peak RAM (`/usr/bin/time -v` / cgroup), scratch high-water mark (`du`/`df` telemetry vs `75.0 GB` ceiling), and retained output MB.
   - *Repricing Gate:* Re-project exact `B0-rep` / `B1` / `B2` Spot USD from empirical rates + live Spot quote before requesting `B0-rep` authorization. *(If optional `B2` DNase-seq is later requested, run 1 single DNase library micro-benchmark first.)*
2. **`B0-rep` (2nd Separate Authorization — Replicate Concordance on Locked `DEV` Only):** Only after `B0-res` clears, process the remaining **`3` runs** (`ERR2010819` `ND7-KD1`, `ERR2010817` `ISWI-KD2`, `ERR2010820` `ND7-KD2`, `26.584 GB` incremental; reusing `ERR2010816` S3 checkpoint — or `4` runs `34.402 GB` standalone) to verify library-depth parity and biological replicate concordance between Rep 1 (`2×125 bp`) and Rep 2 (`2×150 bp`) strictly inside locked `DEV` scaffolds.

### 4.3 Verified Real AWS EC2 Instances (`B9`) & Genuine `2×` + Retry Cost Model (`B10`, `eu-west-2` London)

> **Pricing Qualification (`B9`):** All USD figures below are **MODELLED estimates** pending a live timestamped `aws ec2 describe-spot-price-history --region eu-west-2 --instance-types c6id.4xlarge c7gd.4xlarge c6id.8xlarge` quote captured before requesting spending authorization. All unavailable instance families have been purged (`0` invalid instance references).

- **Verified Real `eu-west-2` Instances (`30 GB` gp3 root EBS = `$0.004/hr`, `DeleteOnTermination=true`; NVMe = `$0.00/hr`):**
  - **`c6id.4xlarge` (Primary x86_64):** `16` vCPU Intel Ice Lake, `32 GiB` RAM, `950 GB` NVMe, **`1` lib concurrent (`<= 75 GB` scratch)**; modelled `$0.42/hr` Base Spot, `$0.84/hr` `2×` Spot, `$0.966/hr` On-Demand.
  - **`c7gd.4xlarge` (ARM64 Graviton3 Alternative):** `16` vCPU Graviton3, `32 GiB` RAM, `950 GB` NVMe, **`1` lib concurrent (`<= 75 GB` scratch)**; modelled `$0.38/hr` Base Spot, `$0.76/hr` `2×` Spot, `$0.869/hr` On-Demand *(requires ARM64 verification of `bowtie2`/`hisat2`/`ParTIES` during `B0-res` if chosen)*.
  - **`c6id.8xlarge` (2-Library Parallel x86_64 Alternative):** `32` vCPU Intel Ice Lake, `64 GiB` RAM, `1,900 GB` NVMe, **`2` libs concurrent (`<= 160 GB` scratch, `1.85×` multi-run speedup)**; modelled `$0.84/hr` Base Spot, `$1.68/hr` `2×` Spot, `$1.932/hr` On-Demand.
- **Fleet Overhead & Genuine `2×` Stress Formula (`B10`):** Per-node setup/index time (`setup_per_node_hr`) is strictly per-node (`n_nodes × setup_per_node_hr`, NEVER divided by `n_nodes`). Conservative base wall time sums `setup + ingress(60 MB/s) + compute` (`20,000` WGS pairs/s, `55,000` DNase pairs/s on 16 vCPU; aggregate ingress required to feed compute is `3.26–10.25 MB/s << 60 MB/s`, so every scope is `COMPUTE_BOUND`). The **`2×` + Retry Ceiling** applies **genuine `2×` Spot rate** × **stress duration (`+15%` compute+ingress interruption retry + `1` full node re-bootstrap)** + **stress-duration EBS** (never base-duration EBS).

| Execution Scope (Separate Auth Stages) | Runs (`WGS`/`DNase`) | Eff. GB | Instance (`Conc` / `Scratch Ceil`) | Base Wall Cons. / Nom. (hr) | Stress+Retry Wall (hr) | Modelled Base Spot USD | Modelled `2×` Spot (Same Dur.) | **Modelled `2×`+Retry Ceiling USD** | Modelled On-Demand USD |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|
| **`B0-res` 1-Lib Resource Bench** (`ERR2010816`) | `1` (`1`/`0`) | `7.818` | `c6id.4xlarge` (`1` / `75 GB`) | `1.00` / `0.85` | `1.41` | **`$0.42`** | `$0.85` | **`$1.19`** | `$0.97` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `1.00` / `0.85` | `1.41` | `$0.38` | `$0.77` | `$1.08` | `$0.87` |
| **`B0-rep` Replicate Gate (+3 Incr.)** | `3` (`3`/`0`) | `26.584` | `c6id.4xlarge` (`1` / `75 GB`) | `2.38` / `1.94` | `2.99` | **`$1.01`** | `$2.01` | **`$2.52`** | `$2.31` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `2.38` / `1.94` | `2.99` | `$0.91` | `$1.82` | `$2.28` | `$2.07` |
| | | | `c6id.8xlarge` (`2` / `160 GB`) | `1.48` / `1.22` | `1.96` | `$1.25` | `$2.49` | `$3.29` | `$2.86` |
| **`B0-rep` Replicate Gate (4 Standalone)** | `4` (`4`/`0`) | `34.402` | `c6id.4xlarge` (`1` / `75 GB`) | `3.13` / `2.54` | `3.90` | `$1.33` | `$2.64` | `$3.29` | `$3.03` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `3.13` / `2.54` | `3.90` | `$1.20` | `$2.39` | `$2.98` | `$2.73` |
| **`B1` Core `Exp B` WGS Only** (`ISWI1`×4 + `ICOP`×4) | `8` (`8`/`0`) | `63.761` | `c6id.4xlarge` (`1` / `75 GB`) | `6.05` / `4.85` | `7.26` | **`$2.57`** | `$5.11` | **`$6.12`** | `$5.87` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `6.05` / `4.85` | `7.26` | `$2.32` | `$4.62` | `$5.54` | `$5.28` |
| | | | `c6id.8xlarge` (`2` / `160 GB`) | `3.57` / `2.86` | `4.40` | `$3.01` | `$6.01` | `$7.41` | `$6.91` |
| **`B1` Extended WGS** (+ `PTCAF1` + `WCP1/2`, opt.) | `10` (`10`/`0`) | `78.828` | `c6id.4xlarge` (`1` / `75 GB`) | `7.17` / `5.74` | `8.55` | `$3.04` | `$6.05` | `$7.21` | `$6.96` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `7.17` / `5.74` | `8.55` | `$2.75` | `$5.48` | `$6.53` | `$6.26` |
| **`B2` DNase Control Only** (`PGM` dev-MAC, opt.) | `8` (`4`/`4`) | `160.317` | `c6id.4xlarge` (`1` / `75 GB`) | `9.23` / `7.33` | `11.00` | **`$3.91`** | `$7.79` | **`$9.28`** | `$8.95` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `9.23` / `7.33` | `11.00` | `$3.54` | `$7.05` | `$8.40` | `$8.06` |
| | | | `c6id.8xlarge` (`2` / `160 GB`) | `5.54` / `4.37` | `6.75` | `$4.67` | `$9.32` | `$11.37` | `$10.72` |
| **`B2` Combined Core WGS + Core DNase** (opt.) | `16` (`12`/`4`) | `224.078` | `c6id.4xlarge` (`1` / `75 GB`) | `14.93` / `11.83` | `17.55` | **`$6.33`** | `$12.60` | **`$14.82`** | `$14.48` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `14.93` / `11.83` | `17.55` | `$5.73` | `$11.41` | `$13.41` | `$13.04` |
| | | | `c6id.8xlarge` (`2` / `160 GB`) | `8.75` / `6.89` | `10.45` | `$7.39` | `$14.74` | `$17.60` | `$16.95` |
| **`B2` Full All `22` DNA** (incl. `NOWA1/2` + cofactors) | `22` (`16`/`6`) | `256.377` | `c6id.4xlarge` (`1` / `75 GB`) | `17.69` / `14.01` | `20.73` | **`$7.50`** | `$14.93` | **`$17.50`** | `$17.16` |
| | | | `c7gd.4xlarge` (`1` / `75 GB`) | `17.69` / `14.01` | `20.73` | `$6.79` | `$13.52` | `$15.84` | `$15.45` |
| | | | `c6id.8xlarge` (`2` / `160 GB`) | `10.32` / `8.11` | `12.25` | `$8.71` | `$17.37` | `$20.62` | `$19.97` |

### 4.4 Provenance, Manifests & Termination Controls (`B12`)
- **Four Immutable SHA256 Manifests per Run/Batch:** (1) streaming raw-input FASTQ `SHA256` + verified ENA `MD5` (`tee >(sha256sum) >(md5sum)`); (2) reference FASTA/GFF3/aligner-index `SHA256`; (3) locked WGD1 partition manifest `SHA256` (`4e21542c14bb40f7...`); (4) compact output (`MIRET`/`MILORD`/`htseq`/`samtools stats`) `SHA256`. ENA MD5s and output hashes alone are insufficient.
- **Tool Pinning & Sanitized Logs:** Record exact versions of `bowtie2`, `hisat2`, `samtools`, `bedtools`, `htseq-count`, `ParTIES` commit SHA, `perl`, `python3`, and EC2 AMI ID per node. Redact AWS account IDs, ARNs, private IPs, bucket names, and tokens from all logs prior to archival. Keep all `.pem` keys, `~/.aws/` credentials, IPs, and private S3 buckets strictly outside Git.
- **Guest Shutdown vs. Spot Interruption & External Termination Verification:**
  - Launch one-shot Spot requests (`Type=one-time`, NEVER persistent auto-relaunch) with **both** `InstanceInitiatedShutdownBehavior=terminate` (governing guest OS `shutdown -h now` on normal completion or idle watchdog) **and** `InstanceInterruptionBehavior=terminate` (governing EC2 control-plane Spot reclamation after the 2-minute IMDSv2 notice at `http://169.254.169.254/latest/meta-data/spot/instance-action`, which the runner polls every `5 s` to flush checkpoint logs).
  - **External Control-Plane Verification (Mandatory — Guest Trap Alone Cannot Certify Termination):** After every run/batch, verify from the local workstation that (a) `aws ec2 describe-instances` reports `State.Name == terminated`, (b) `aws ec2 describe-spot-instance-requests` reports `State in (cancelled, closed)`, and (c) `aws ec2 describe-volumes --filters Name=status,Values=available` confirms **ZERO residual/orphaned EBS volumes** (`DeleteOnTermination=true` on root gp3).

---

## 5. Astra's `Exp B` Statistical & Negative-Control Contract (`Ledger §2B`)

1. **Primary Unit & Estimand:** One IES = one locus unit, clustered by the locked WGD1 syntenic connected components (`DEV`: `400` components, `38` multi-scaffold homeolog blocks, Kish `N_eff_IES = 18.65`). Fit an **overdispersed binomial** model (beta-binomial / quasi-binomial with locus and biological-replicate effects) on `ParTIES MIRET` molecule counts `(retained = ies+, informative = ies+ + ies-)` estimating the **`condition × pre-excision inward-oriented 1/10.3 bp⁻¹ flank score`** interaction (`ISWI1-KD` vs. matched `ND7-KD` primary; `ICOP1/2-KD` vs. `ND7-KD` related-pathway secondary — NOT an independent `ISWI1` repeat).
2. **Predefined Flank Score & Nuisance Adjustment:** Mean of the two inward-oriented (`MAC[-]` → `IES[+]`), masked real projections at exact `1/10.3 bp⁻¹` (fixed orientation, zero physical sign claim). Adjust for `condition ×` flexible IES length spline, length modulo `~10.3 bp` periodicity (`26–28, 36–38, 46–48 bp` peaks vs. troughs), terminal `TA` / `TAYAGYNR` motif quality, local GC steps, trivial complexity baseline (`distinct 3-mer + dinucleotide + GC%`), link-additive full-window + composition-cubic baseline, coding status & reading frame (`0/1/2`), IES evolutionary age (`Sellis 2021`), baseline WGS coverage, and known epigenetic pathway dependence (`EZL1`, `Dcl2/3/5`, `PTCAF1`). Avoid selecting extreme retention tails.
3. **Opposite-End Two-Boundary Control & Long Isolated IES Check:** Because `> 90%` of *P. tetraurelia* IESs are `< 150 bp`, the opposite IES boundary falls inside a `147 bp` scoring window. Mitigate strictly via: (i) masking **both** terminal motifs wherever either enters a window; (ii) explicit two-boundary length + GC-step composition baseline; (iii) **retained-side-only (MAC-flank-only)** directional check; (iv) full-window validation restricted to **long isolated IESs (`L_IES >= 300 bp`, `> 250 bp` from nearest neighbor IES: `620` total — `461` in `DEV`, `145` paralogy-clean in `VAULT_FINAL`)**; and (v) an **oracle-fail real-sequence control** preserving paired `TA` spacing on which an unmasked/one-boundary statistic MUST fail.
4. **Separate Alternative-`TA` Boundary-Choice Follow-Up (`MILORD`):** Conditional on an excision error (`MILORD` alternative/cryptic junctions), enumerate all unused candidate `TA` pairs in the same IES neighborhood and model boundary competition adjusting for admissible excised length distribution, `TAYAGYNR` motif, reading frame, and junction observability/mappability. **Retention and boundary choice have distinct denominators — a sparse boundary-choice arm cannot be rescued by a positive retention arm (and vice versa).**
5. **Replicate Scope & Stipulation-S1 Plots:** With `n = 2` biological replicates for `ISWI1-KD` vs. `ND7-KD` (`n = 1` for `ICOP`), bound generalization honestly to within-experiment locus replication across independent WGD1 homeolog blocks if replicate overdispersion limits cross-experiment inference. Before any alignment verdict in Stage 1+, produce committed-script **Stipulation-S1 phasing plots** overlaying `Exp B` flank/retention profiles against matched off-structure / paired-`TA` controls and separate `PGM`-co-depletion developing-MAC DNase-seq density profiles for O.J.R. inspection.
