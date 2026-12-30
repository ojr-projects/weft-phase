# Tree-of-Life Stage-0 Setup, Provenance & Schema Audit

**Governed by:** [`docs/tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md`](tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md)  
**Machine-readable manifest:** [`results/tol_stage0_provenance_audit.json`](../results/tol_stage0_provenance_audit.json) (`biological_outcomes_read: false`, `phase_calculations_run: false`)  
**Locks & guards:** [`investigations/tree_of_life/TOL_STAGE0_LOCK.json`](../investigations/tree_of_life/TOL_STAGE0_LOCK.json), [`investigations/tree_of_life/tol_guard.py`](../investigations/tree_of_life/tol_guard.py), [`tests/test_tol_safeguards.py`](../tests/test_tol_safeguards.py)  
**Frozen Corduroy binary:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`)

---

## 1. Track Transition & Prior-Track Closure

Both pillars of the retired `rotational_origin` plan are closed and archived with full git history (`docs/archive/rotational_origin/`, `results/archive/rotational_origin/`, `investigations/archive/rotational_origin/`, `docs/audit/archive/`):
- **Pillar 2:** Confirmed closed at Pass 32 (`9a10ada`, Steers `127–128`). *Pillar 2 closed before outcomes: insufficient information for the registered contrast. No E. salsugineum substitution was examined. A test in two species that kept gene-body methylation found no effect specific to 10.3 bp, but could not exclude one as large as the planned design could detect.*
- **Pillar 1:** Closed by O.J.R. after Pass 35 (`2e55cee`, Steers `136–144`; no real tip outcome read). Per Steer 144, the earlier `655a063` *"WORTH DESIGNING"* feasibility result assumed all earlier changes were correctly placed, and Pass 35 found about 40% are not.
- **External scratch reclaimed (`~3.46 GB`):** Deleted dead `brassicaceae_dev/` (`2.9 GB`), `ceph_dnms/` (`3.8 MB`), and `dm6_fly_p1/` (`553 MB`). Preserved reusable *S. cerevisiae* / *S. pombe* chemical-dyad calibration assets (`1.468 GB` decimal, `23` files) in `/home/oliver/data/weft_phase_ext/tol_calibration_refs/`.

---

## 2. Prior Exposure Inventory (`Ledger §5 Stage 0`)

- **Previously exposed in this repo (calibration or retired tracks only):** `hg38` (legacy `VAL_DEV`/`VAULT_FINAL` spent), `mm10`, `sacCer2`/`sacCer3` (Brogaard `GSE36063` & Chereji `GSE97290` dyads), `spombe ASM294v2` (`GSE46975` dyads), `dm6` (UV/S2 calibration + archived P1 blinded fly feasibility; zero real tip outcomes), `ce11`, and Brassicaceae (`atha`/`alyr`/`bole`; `esal`/`Conringia` never read).
- **Fresh unexposed Tree-of-Life targets (`0%` prior exposure):**
  - **Experiment A:** Maize `Mu` (`GSE279993` / `Zm-W22-REFERENCE-NRGENE-2.0`).
  - **Experiment B:** *Paramecium tetraurelia* & 9-species IES / `ISWI1` / `ICOP` (`Zenodo 4836464`, `PRJEB21344`, `PRJEB64685`).
  - **Calibration C2:** Introners (`lgozasht/Introner-elements`, `PMID 40402243`).

---

## 3. Experiment A — Maize `Mu` (`GSE279993` + W22 v2): **LOCAL-READY**

### Verified Files & Checksums (staged in `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/`)
| File | Size (MB) | SHA256 | Rows × Cols |
|---|---:|---|---:|
| `GSE279993_MuSeq2_data_for_maize_tissues.csv.gz` | `25.53` | `522373b662fa...` (full in JSON) | `2,253,850 × 57` |
| `GSE279993_MuSeq2_data_for_maize_tissues_Left_Border.csv.gz` | `15.13` | `4d737a24247c...` (full in JSON) | `2,253,850 × 57` |
| `GSE279993_MuSeq2_data_for_maize_tissues_Right_Border.csv.gz` | `15.14` | `32efa20add84...` (full in JSON) | `2,253,850 × 57` |

### Key Schema & Metadata Findings (zero sequence lookup, zero outcomes read)
- **Sample inventory:** `56` GSMs across **`20` distinct plants** (`Endosperm: 17`, `Pollen: 15`, `Primary Leaf: 8`, `Leaf: 6`, `Root: 6`, `MuInactive Leaf: 4`), matching the `56` sample columns (`E105` … `L83_3xDilution`, including `3x/10x/30x` dilution controls for `L79` and `L83`!).
- **Genotype flags to filter/tag before Stage 1:** `W22 MuActive: 44`, `W22 Mu-Active, W22 Mu-Inactive: 6` (plants `ND58-79` & `ND58-83`), `W22 Mu-Inactive: 4` (`ND59-1/2/3` etc.), `B73 MuKiller & W22 MuActive: 1` (`ND58-74`), `W22 MuActive & B73 MuKiller: 1` (`ND58-61`).
- **Coordinate format:** Column 0 is unnamed and encodes **both borders** in the combined table (`'chr1:9375,9367'`), matching `Left_Border` (`'chr1:9375'`) and `Right_Border` (`'chr1:9367'`). Note `9375 - 9367 + 1 = 9 bp` (canonical Mu TSD span); Stage 1 must explicitly verify 1-based vs 0-based convention, strand polarity, and ordering directly against W22 v2 FASTA.
- **W22 v2 Reference (`GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0`):**
  - **FASTA live on NCBI FTP:** `genomic.fna.gz` = **`633.87 MB`** (`1.293 MB/s` 1-MB range probe → `~8 min` download, well under `15 GB` scratch limit).
  - **Minor annotation gap:** NCBI FTP directory has `genomic.gbff.gz` but **no `.gff.gz`**, `ftp.gramene.org/nam/release-3/` returned zero `W22` hits, and `download.maizegdb.org` returned HTTP `403`/timeout on scripted HTTP. Stage 1 can parse gene coordinates from `genomic.gbff.gz` (or grab `Zm00004b` GFF3 manually if needed for promoter/gene-position covariates).

### Proposed Single-Axis Split Design (awaiting O.J.R. sign-off before Stage 1)
- **Primary split axis:** **Non-overlapping W22 chromosome blocks / whole chromosomes** (`DEV`: `chr1, chr4, chr7, chr10`; `VAL_DEV`: `chr2, chr5, chr8`; `VAULT_FINAL`: `chr3, chr6, chr9`), keeping **all plants, tissues, and local matched candidates inside the same chromosome together**. Plant-level leave-one-plant-out consistency (`ND58-*` / `ND67-*`) is evaluated inside `DEV` only during hillclimbing.

---

## 4. Experiment B — *Paramecium* IES + `ISWI1` / `ICOP`: **DECISION NEEDED (403 on Edmond / Raw FASTQs > 15 GB)**

### Verified Endpoints & Bottlenecks
- **Comparative 9-species IES catalogue (`Zenodo 4836464`):** `PaperReproducibility_v3.tar.gz` (**`221.51 MB`**, `md5:459940f944434418f0508c3fc4fc046a`) is **LIVE** (`0.154 MB/s` slow probe → `~24 min` download).
- **Swart-lab GitHub repos (code + coordinate files only, NO processed per-IES retention count tables):**
  - `Swart-lab/ICOP_code`: `IES_retention/` (`ParTIES` scripts + `IES_Retention_scores_ICOP_paper.ipynb`), `Alternative_excision/` (`MILORD`), `Nucleosome_density/`, `KD-efficiency/`, `sRNA_analysis/`.
  - `Swart-lab/IES_nuc_density/data/`: **`internal_eliminated_sequence_MAC_with_IES.bed`** (`14.22 MB`) and **`.gff3`** (`13.05 MB`).
- **Edmond `10.17617/3.ZBOLU8`:** Returned **`HTTP 403: Forbidden`** to scripted HTTP client. Processed retention/proteomics/source tables may require manual browser download from Edmond or journal supplements (`PMC9670198` Singh 2022 *EMBO J.*; `PMC11789628` Singh 2025 *Genome Research*).
- **Raw ENA FASTQ volumes (BOTH exceed the `15 GB` local raw scratch ceiling!):**
  - **`PRJEB21344` (Singh 2022 `ISWI1` / `ND7` / `PTCAF1`):** `14` runs = **`122.066 GB` decimal** (`10` WGS = `61.926 GB`, incl. `ISWI-KD1` `7.82 GB`, `ISWI-KD2` `8.87 GB`, `ND7-KD1` `7.51 GB`, `ND7-KD2` `10.20 GB`; `4` MNase-Seq = `60.140 GB`).
  - **`PRJEB64685` (Singh 2025 `ICOP`):** `23` runs = **`146.025 GB` decimal** (`6` WGS = `44.760 GB`; `15` OTHER/sRNA = `25.251 GB`; **`2` MNase-Seq = `76.013 GB`**).

### Proposed Path & Single-Axis Split Design
- **Access decision for O.J.R.:** (a) Download processed per-IES retention / alternative-excision tables manually from `PMC9670198` / `PMC11789628` / Edmond `10.17617/3.ZBOLU8` into local scratch (fast, zero AWS needed), **or** (b) authorize an AWS EC2 Spot box to run `ParTIES` (`MIRET` / `MILORD`) on the `PRJEB21344` core `ISWI1`/`ND7` WGS pair (`34.4 GB`) + `PRJEB64685` `ICOP` WGS (`44.8 GB`).
- **Proposed split axis (once tables are joined at the same IES):** **MAC scaffold + orthologous IES family clusters** (keeping both ends of every IES, paralogs, and nearby read-sharing IESs in the same split).

---

## 5. Shared Calibration C (`C1` tRNAs + `C2` Introners): **LOCAL-READY**

- **C1 (`tol_calibration_refs/`):** `23` reused files (`1.468 GB` decimal, all SHA256-logged in JSON), incl. `scer_R64.genomic.fna.gz`, `scer_R64.genomic.gff.gz`, 5 sister *Saccharomyces* genomes, `yeast_h3q85c_gse97290/*.bw`, and `spombe_h4s47c_gse46975/`.
  - `scer_R64.genomic.gff.gz` structure audit (zero dyad/phase reads): **`299` `tRNA` features** (`275` nuclear excl. MT `NC_001224.1`; `166` `+` / `133` `-`; `71–133 bp`; `62` multi-exon; `has_precursor_feature_type: true` — precursor vs mature `5′/3′` boundary definitions must be pinned before scoring!).
- **C2 (`lgozasht/Introner-elements`, `PMID 40402243`):** **`all_introners_2024.tar.gz` (`4.81 MB`)** and `all_Introners.tar.gz` (`1.39 MB`) are tiny and live on GitHub.

---

## 6. Next Decision for O.J.R.
1. Approve (or adjust) the **single-axis chromosome-block split** for **Experiment A (Maize Mu)** and authorize downloading the `633.87 MB` W22 v2 FASTA (`genomic.fna.gz` + `genomic.gbff.gz`) to produce Ledger §1's **Stage-1 feasibility table** (attrition, callable alternatives, residual information, effective size, power at prespecified effect).
2. For **Experiment B (*Paramecium*)**, either drop in the processed per-IES retention/alternative-excision tables via browser from Edmond/PMC supplements, or say whether to budget an AWS Spot pass on `PRJEB21344` + `PRJEB64685` WGS (`79.2 GB` combined).
3. Approve running **Calibration C1** (isolated nuclear yeast tRNAs) + **C2** (`4.81 MB` introner archive schema check) in parallel locally.
