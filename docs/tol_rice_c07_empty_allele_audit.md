# Stage-0 Provenance, Schema & Ledger Exp D Audit — Astra `C07` (*Oryza* Pangenome Empty-Allele Benchmark)

- **Regenerating script (1 thread, `python3 -O`):** [`investigations/tree_of_life/stage0_rice_empty_allele_c07.py`](../investigations/tree_of_life/stage0_rice_empty_allele_c07.py)
- **Machine-readable audit artifact:** [`results/tol_stage0_rice_c07.json`](../results/tol_stage0_rice_c07.json)
- **Governance status:** `biological_outcomes_read: false`, `phase_10p3_calculations_run: false`, `crispr_analyzed: false`, `multi_gb_downloads_performed: false`, `disk_staged_mb: 0.0`, `network_mb_transferred_total: 16.694 MB`, `val_dev_records_processed: 0`, `vault_final_records_processed: 0`, `prior_oryza_exposure_zero: true` (`0` *Oryza* files in `/home/oliver/data/weft_shared/` or `/home/oliver/data/weft_phase_ext/`).
- **Overall Verdict:** **FEASIBLE FOR `LEDGER EXP D` EMPTY-ALLELE BENCHMARK (`<= 15 GB` LOCAL DISK VIA RAW-BYTES STREAMING) — WITH 5 CRITICAL SCHEMA, TAXONOMY & COMPUTE TRAPS RESOLVED BELOW.**

---

## Executive Summary — 5 Forensic Catches That Steer `C07`

1. **Misassigned Weedy-Rice Deposit & BioProject Confirmed & Purged (`Zenodo 7265880` + `PRJCA011659`):**
   - `Zenodo 7265880` (`10.5281/zenodo.7265880`, creator `Shang Lianguang`, `2022-10-31`) is **NOT** Shang et al. (2022, *Cell Research*) 251-accession *Oryza* super-pangenome; its verified title is *"Compare Analysis with a High-quality Genome of Weedy Rice Reveals the Evolutionary Game of De-domestication"* (`A02.SV.vcf` `14.91 MB` + `All.population.SV.vcf` `11.15 GB`). Both VCF headers declare `##fileformat=VCFv4.1` and `##source=SURVIVOR`; in `A02.SV.vcf` (`32 KB` slice, `SVMETHOD=SURVIVOR1.0.7`), `11/14` `DEV` `Chr1` records have `REF=N` or symbolic breakends (`All.population.SV.vcf` has `238` `SRR5337*` sample columns; `0` complete `Chr1` records fit inside its `64 KB` header+first-record prefix). Companion NGDC BioProject `PRJCA011659` is *"Weedy rice A02"* (*O. sativa* only). Both are purged and replaced by **Guo et al. 2025 *Nature*** (`Figshare Plus 25697817` / `PRJCA024131`) and **Shang et al. 2022 *Cell Research*** (`PRJCA004295` / `RiceSuperPIRdb`).
2. **Guo 2025 Selectable VCFs Fit `<= 15 GB`, Are Per-Accession (NOT Pre-Merged), and Split Sequence-Exactness vs. Synteny Across Two Tarballs:**
   - `SVIMasm.vcf.tar.gz` (**`2.5211 GB`**) contains **149 per-accession single-sample VCFs** (`OL3102_SVIM_asm.vcf`, `25.11 MB` uncompressed, `##fileformat=VCFv4.2`, `##source=SVIM-asm-v1.0.2`, `GT=1/1`) with **base-exact `REF` and `ALT` nucleotide strings** (`3,927 / 3,933 = 99.85%` seq-resolved; `2,832` seq-resolved `>= 50 bp` vs **`0` symbolic `INS`/`DEL`**) matching `IRGSP-1.0` `chr01` at **exact `0-bp` precision (`418 / 418 = 100.0%`)**.
   - `149genomes_SyRI.vcf.tar.gz` (**`10.7138 GB`** compressed; **`~139.2 GB` uncompressed — MUST be streamed from `.tar.gz` using raw-bytes filtering, NEVER unpacked to disk!**) contains **149 8-column per-accession SyRI VCFs** (`OL3102_Nip_mummer_syrisyri.vcf`, `934.35 MB` uncompressed, `##fileformat=VCFv4.3`, `0` sample/GT columns). **`SyRI` emits symbolic `<INS>`/`<DEL>` (`REF=N`, `192` in `chr01` prefix) for large SVs** and base-exact strings only for smaller indels (`51` `>= 50 bp`), **while supplying essential collinear synteny (`<SYN>`/`<SYNAL>` with exact query `ChrB;StartB;EndB`) and rearrangement/divergence masks (`<INV>`, `<TRANS>`, `<DUP>`, `<HDR>`, `<NOTAL>`)**.
   - **`cuteSV.vcf.tar.gz` (`3.5658 GB`) has a verified `+1 bp` coordinate offset** (`197/1,549 = 12.72%` at `0 bp` vs **`1,549/1,549 = 100.0%`** at `-1 bp` shift; `4,855/4,855` `GT=./.`), independently corroborated by Guo 2025's GitHub script (`$2-1`). Use **`SVIMasm.vcf.tar.gz` + raw-bytes-streamed `149genomes_SyRI.vcf.tar.gz`** (optionally cross-checked with `pbsv.vcf.tar.gz`, `2,142/2,142 = 100.0%` at `0 bp`), and **never** use raw `cuteSV.vcf.tar.gz`.
   - `TE_annotation.tar.gz` (`1.2637 GB`) has EDTA structural TEs with explicit `tsd=` attributes (`1,675` features in prefix), **but uses contig-level `seqid`s (`OL3102_022`) rather than chromosome coordinates**.
3. **Critical Outgroup Taxonomy Correction (Guo 2025 vs. Shang 2022 / NCBI):**
   - Verified directly via ENA `PRJEB73710` (`878` runs, `6,960.4 GB` raw) + `gene_pan.tar.gz` header: Guo 2025's `149` genomes comprise **`16` *O. sativa*** (noting `Gla4` = cultivated *O. sativa indica* Guangluai 4, **NOT** African *O. glaberrima*!) + **`129` *O. rufipogon*** + **`4` outgroups = `3` African *O. longistaminata* (`OL2296`, `OL3101`, `OL3102`) + `1` Australian *O. meridionalis* (`OM1952`)**. Guo 2025 has **`0` *O. glaberrima* and `0` *O. barthii* assemblies**.
   - Conversely, **Shang 2022 (`PRJCA004295` / `RiceSuperPIRdb`)** covers *O. sativa*, *O. rufipogon*, *O. glaberrima*, and *O. barthii*, **AND NCBI FTP directly serves live HiFi/chromosome-level FASTAs** (`349.66 MB` gzipped / `~1.101 GB` uncompressed for the 3-genome core bundle: `IRGSP-1.0` `118.93 MB` + *O. glaberrima* `GCA_051998545.1` `116.94 MB` + *O. barthii* `GCA_051998365.1` `113.78 MB` — well under the `< 2 GB` budget).
4. **`RiceSuperPIRdb` HTTP & Schema Forensics:**
   - `RiceSuperPIRdb` (`http://www.ricesuperpir.com/web/download/search`) is **live (`HTTP 200`, `252` rows = `T2T-NIP` + `223 NH*` + `28 CW*`)**. Its server returns **`HTTP 403` to `HEAD` requests**, whereas **`Range GET` returns `HTTP 206` live** for individual `.fa.gz` assemblies (`114.69–116.97 MB` each, `0.074–0.083 MB/s`) and `.1M.vcf` files (`21.80–59.84 MB`), while `vg_result.tar.gz` and `minigraph_result.tar.gz` are **dead links (`HTTP 404`)**.
   - Crucially, `NH001.1M.vcf` (`0/33` both-exact) and `CW37.1M.vcf` (`0/37` both-exact) are **`##fileformat=VCFv4.1` `##source=SURVIVOR` (`SVMETHOD=SURVIVOR1.0.7`) read-mapped merges (`minimap2` + `ngmlr` BAMs) with `REF=N` on `INS`, `ALT=N` or `<DEL>` on `DEL`, and `CIPOS` jitter** — unusable as base-exact empty-allele SV truth compared to Guo 2025 `SVIM-asm` + `SyRI`.
5. **Non-Tautological `DEV` `chr01` (`0–4.94 Mb`) `Ledger Exp D` Audit, Streaming Compute Proof & Yield Reality Check:**
   - Joining `OL3102_SVIM_asm.vcf` (`300` `>= 50 bp` SVs: `157 INS`, `143 DEL`) with `OL3102` `SyRI` blocks proves **only `116 / 300` (`38.67%`; `51 INS`, `65 DEL`) sit cleanly inside collinear `<SYN>` blocks (`±250 bp` free of `<HDR>`/`<DUP>`/`<INV>`/`<NOTAL>`)**.
   - Among those `51` clean-`SYN` `INS`, `29` (`28` non-homopolymer) carry a `3–15 bp` right-boundary sequence match (capturing both candidate TE TSDs and right-boundary microhomology); all `29/29` pass our algebraic VCF-to-IRGSP coordinate-splicing round-trip check (`8/8` Step-2 coordinate/GFF3/RC unit tests pass). Crucially, performing **non-tautological virtual excision directly on the independently assembled `OL3102` `chr1` FASTA** anchored `13/29` via exact `±250 bp` seeds: **`10/13` carried small flanking indels** relative to `IRGSP-1.0` across `501 bp`, and the **`3/13`** exact-`501-bp`-length reconstructions showed **`99.4%–99.8%` (`mean 99.60%`, `0/3` 0-SNP)** base identity against observed empty `IRGSP-1.0` (`1–3` flanking outgroup SNPs per `501 bp`). Directly on `OL3102` `chr1` FASTA, `67/116` match at 0-mismatch 41-bp junction verbatim and `89/116` (`48/65` `DEL` observed-empty haplotypes) match via 15-bp flanking seeds.
   - **Measured Streaming Throughput & Yield:** Naive 1-thread UTF-8 Python parsing of `~139.2 GB` uncompressed `SyRI` runs at `30.98 MB/s` (**`74.9 min`**, exceeding 1h), whereas raw-bytes `DEV`+structural-tag pre-filtering runs at **`219.0 MB/s` (`10.6 min` + `0.5 min` `SVIM-asm` = `11.1 min` total 1-thread CPU, `0.94 GB` est. peak RAM)**. Anchored strictly to empirical `OL3102` `DEV` `chr01` rates (`1.5×–4.0×` 145-genome collapsed multiplicity; zero external TE-count attribution), strict TSD-bearing TE insertions on `DEV` (`chr01,04,07,10` = `35.28%`) project **`560–2,089`** clean independent origins (ample for a blinded `Exp D` reconstruction benchmark, `< 5,000` for standalone TE discovery), while all clean `MH <= 4` collapsed `SVIM-asm >= 50 bp` `INS+DEL` project **`3,112–8,300`** independent loci.

---

## 1. Deposit Inventory, URLs, Sizes (`<= 15 GB` Constraint) & Transfer Speeds

### 1.1 Guo et al. 2025 *Nature* (`10.1038/s41586-025-08883-6`) — Figshare Plus `25697817` (`163.353 GB`, 18 files)
- **Figshare Plus DOI:** `10.25452/figshare.plus.25697817.v1` (`HTTP 200`).
- **Companions:** NGDC `PRJCA024131` (`HTTP 200`; lists *O. sativa*, *O. rufipogon*, *O. longistaminata*, *O. meridionalis*), ENA `PRJEB73710` (`HTTP 200`, `878` runs, `6,960.4 GB` raw — do NOT download raw!), Zenodo code `10.5281/zenodo.14881729` (`HTTP 200`, `8` archives), GitHub `dongling-hub/Wild-rice-Pangenome-Project` (`HTTP 200`). `RicePanDb` (`http://ricepandb.ncgr.ac.cn/`) returned **`Connection refused`** (`3` attempts).

| File (`Figshare 25697817`) | File ID | Size (GB) | Fits `<= 15 GB`? | Range Speed (`MB/s`) | C07 Role & Schema Note |
|---|---:|---:|:---:|---:|---|
| `SVIMasm.vcf.tar.gz` | `46738705` | **`2.5211`** | **YES** | `3.333` | **PRIMARY SV CALLSET.** 149 single-sample assembly VCFs (`VCFv4.2`, `SVIM-asm-v1.0.2`), `99.85%` base-exact `REF`/`ALT`, `100.0%` `0-bp` `IRGSP-1.0` match. |
| `149genomes_SyRI.vcf.tar.gz` | `46768666` | **`10.7138`** | **YES (compressed)** | `0.734` | **PRIMARY SYNTENY MASK.** 149 8-col SyRI VCFs (`VCFv4.3`, `~139.2 GB` uncompressed -> **MUST stream in raw bytes**); large SVs are symbolic `<INS>`/`<DEL>`. |
| `TE_annotation.tar.gz` | `46670713` | **`1.2637`** | **YES** | `2.937` | EDTA GFF3 (`tsd=` present on structural TEs), **contig-level `seqid`s** (`OL3102_022`). |
| `pbsv.vcf.tar.gz` | `46765597` | `4.2647` | YES | — | Optional read-depth (`AD:DP:SAC`) cross-check (`100.0%` `0-bp` match). |
| `cuteSV.vcf.tar.gz` | `46739695` | `3.5658` | YES | — | **DO NOT USE:** `+1 bp` coordinate offset (`100.0%` at `-1 bp`) and `GT=./.`. |
| `hic_assembly.tar.gz` | `49689012` | `3.6967` | YES | `2.816` | 30 Hi-C chromosome assemblies (starts with `Gla4.final.fa`, `404.74 MB` — *O. sativa* Guangluai 4). |
| `gene_pan.tar.gz` | `45875037` | `0.0464` | YES | — | Verified 145 Asian sample roster (`16 O. sativa` + `129 O. rufipogon`). |
| `chromosome_level.tar.gz` | `46868638` | `18.0450` | **NO (>15 GB)** | — | 149 chr-level FASTAs (exceeds `15 GB`; use NCBI/RiceSuperPIRdb individual FASTAs). |
| `graph_pan.tar.gz` | `46884886` | `21.8159` | **NO (>15 GB)** | — | Minigraph-Cactus GFA (`144OrOs_default.gfa.gz`, `2.92 GB` inside; exceeds `15 GB` tarball ceiling). |

### 1.2 Shang et al. 2022 *Cell Research* (`PRJCA004295` / `RiceSuperPIRdb`) vs. Purged Weedy-Rice Deposit (`Zenodo 7265880` / `PRJCA011659`)

| Resource / Endpoint | HTTP Status (`HEAD` / `GET`) | Size / Rows | Verified Schema & Disposition |
|---|---|---|---|
| **PURGED:** `Zenodo 7265880` (`A02.SV.vcf`, `All.population.SV.vcf`) | `200` / `206` | `0.0149 GB` + `11.1493 GB` | **MISASSIGNED PAPER** (*Weedy Rice De-domestication*, `VCFv4.1`, `SURVIVOR` / `SURVIVOR1.0.7`, `11/14` `A02.SV.vcf` `Chr1` recs `REF=N`/symbolic; `All.population.SV.vcf` has `238` `SRR5337*` cols, `0` complete `Chr1` recs in `64 KB` prefix). **PURGE.** |
| **PURGED:** NGDC `PRJCA011659` | `200` | *O. sativa* only | **MISASSIGNED BIOPROJECT** (*"Weedy rice A02"*). **PURGE.** |
| **TRUE SHANG 2022:** NGDC `PRJCA004295` | `200` | 4 species | *"Super-Pangenome of wild and cultivated rice"* (*O. sativa*, *O. rufipogon*, *O. glaberrima*, *O. barthii*). |
| `RiceSuperPIRdb` `/web/download/search` | `200` | `252` rows | Live JSON catalog: `1` `T2T-NIP` + `223` `NH*` + `28` `CW*`. |
| `RiceSuperPIRdb` `vg_result.tar.gz` & `minigraph_result.tar.gz` | `403` / **`404`** | N/A | **DEAD LINKS (`HTTP 404` on GET).** |
| `RiceSuperPIRdb` `NIP-T2T.fa.gz`, `NH001.cr.fa.gz`, `CW37.cr.fa.gz` | `403` / **`206`** | `114.69–116.97 MB` (`0.074–0.083 MB/s`) | **LIVE individual FASTAs** via `GET`/`Range` (slow CN link; NCBI FTP is `~5–6×` faster). |
| `RiceSuperPIRdb` `NH001.1M.vcf`, `CW37.1M.vcf` | `403` / **`206`** | `21.80 MB` / `59.84 MB` | **UNUSABLE FOR EXACT SV TRUTH:** `VCFv4.1`, `SURVIVOR` (`SURVIVOR1.0.7`) read-mapped (`minimap2`+`ngmlr`), **`0/33` & `0/37`** both-base-exact (`REF=N`, `ALT=N`, `<DEL>`). |

### 1.3 Directly Downloadable Reference & Outgroup HiFi FASTAs (`< 2 GB` Total Budget — ALL `HTTP 206` LIVE on NCBI FTP)

| Assembly | Accession | Gzipped (`MB`) | Est. Uncompressed (`MB`) | Speed (`MB/s`) | Role in `C07` |
|---|---|---:|---:|---:|---|
| *O. sativa* Japonica `IRGSP-1.0` | `GCF_001433935.1` | `118.93` | `374.6` | `0.476` | **Core Reference** (exact Guo 2025 coordinate system) |
| *O. glaberrima* HiFi/T2T (`ASM5199854v1`) | `GCA_051998545.1` | `116.94` | `368.4` | `0.454` | **African Outgroup #1** (cultivated AA, ~0.6–0.8 Mya) |
| *O. barthii* HiFi/T2T (`ASM5199836v1`) | `GCA_051998365.1` | `113.78` | `358.4` | `0.470` | **African Outgroup #2** (wild AA, ~0.6–0.8 Mya) |
| *O. glaberrima* RefSeq (`OglaRS2`) | `GCF_000147395.1` | `110.58` | `348.3` | `0.506` | Optional RefSeq African outgroup comparator |
| *O. rufipogon* HiFi/T2T (`ASM3799707v1`) | `GCA_037997075.1` | `128.95` | `406.2` | `0.445` | Optional Asian wild observed-empty FASTA |
| *O. longistaminata* (`ASM980554v1`) | `GCA_009805545.1` | `112.76` | `355.2` | `0.462` | Same species as Guo 2025 `OL3102` |

- **Recommended 3-genome core bundle** (`IRGSP-1.0` + *O. glaberrima* `GCA_051998545.1` + *O. barthii* `GCA_051998365.1`) = **`349.66 MB` gzipped (`~1.101 GB` uncompressed)** — comfortably under the `< 2 GB` FASTA ceiling!

---

## 2. `Ledger Exp D` Steps 1–3 Verification & Schema Audit (Strictly `DEV` `chr01` Only; Zero Phase Outcomes)

### 2.1 Caller Schema, `IRGSP-1.0` `chr01` Exactness & Local Parse Speed (`OL3102` First-Member Byte-Range Slice)

| Caller (`Guo 2025`) | Uncompressed Member (`MB`) | Sample Cols | `DEV` Recs Scanned (`VAL_DEV`/`VAULT` Skipped) | Seq-Resolved `>=50 bp` / Symbolic `INS+DEL` | `IRGSP-1.0` `chr01` Exact `0-bp` Match | `-1 bp` Shifted Match | Local Full-Parse Speed (`1T`, `MB/s`) |
|---|---:|---:|---|---:|---:|---:|---:|
| **`SVIM-asm`** | `25.11` | `1` (`1/1`) | `3,933` (`3,312` / `1,441`) | **`2,832` / `0`** | **`418/418 (100.0%)`** | `47/418 (11.24%)` | `123.70` |
| **`SyRI`** | `934.35` | `0` (8-col) | `120,434` (`0` / `0`) | `51` / **`192`** | **`5,000/5,000 (100.0%)`** | `1,185/5,000 (23.70%)` | `30.98` (raw-bytes: **`219.0`**) |
| **`pbsv`** | `202.02` | `1` (`1/1`,`0/1`) | `3,732` (`0` / `0`) | `2,843` / `0` | **`2,142/2,142 (100.0%)`** | `298/2,142 (13.91%)` | `123.40` |
| **`cuteSV`** | `120.58` | `1` (`./.`) | `4,855` (`0` / `0`) | `3,232` / `0` | **`197/1,549 (12.72%)`** | **`1,549/1,549 (100.0%)`** | `146.34` |

*(Cross-caller `DEL >= 50 bp` parity against `143` `SVIM-asm` deletions on `chr01`: `pbsv` matches `96` at exact `0 bp`; `cuteSV` matches only `2` at `0 bp` vs **`52` at `+1 bp`**.)*

### 2.2 Step 1 (Reciprocal Synteny), Step 2 (TSD/Coordinate Parity & Real-Assembly Excision), and Step 3 (Polarization & Collapsing)

1. **Step 1 — Reciprocal Synteny & Clean Biallelic Haplotypes (`chr01` `0–4.94 Mb` `DEV` Slice):**
   - Out of **`300` `SVIM-asm` `>= 50 bp` events** (`157 INS`, `143 DEL`) in `OL3102` vs. `IRGSP-1.0` (`4.942 Mb`), **`116` (`38.67%`; `51 INS`, `65 DEL`)** sit strictly inside collinear `SyRI` `<SYN>` blocks with `±250 bp` free of any `<INV>`, `<TRANS>`, `<DUP>`, `<HDR>`, or `<NOTAL>` (`150` outside `<SYN>` `±250 bp`, `27` overlap `<HDR>`, `7` overlap `<DUP>`).
   - Verifying directly against the assembled **`OL3102.transfer.merge.chr.fasta` (`chr1`, `5.354 Mb` prefix)** inside `SyRI`'s `ChrB:StartB..EndB` interval yields **`67 / 116`** exact `0`-mismatch junction hits and **`89 / 116`** seed-anchored matches (`48 / 65` `DEL` observed-empty haplotypes matched via exact 15-bp flanking seeds despite ~1.5–2 Mya *O. longistaminata* divergence).
2. **Step 2 — Coordinate Unit Tests, Microhomology (`m`), and Non-Tautological `OL3102` Real-FASTA Virtual Excision:**
   - **Unit Tests (`8/8 PASS` under `python3 -O`):** Exact `C[:s] + C[e+d:]` and `C[:s-d] + C[e:]` reconstruction, half-integer vs. integer target midpoints (`d = 3, 4, 5, 8, 9`), reverse-complement conjugacy, EDTA GFF3 1-based closed `repeat_region` (TSD-included) vs. `LTRRT` (TSD-excluded) parity, `501-bp` contig-edge cropping guard, and noncanonical 3-bp host-deletion failure detection all pass `8/8`.
   - **Real `chr01` Microhomology & Right-Boundary Duplication Audit:** Across the `300` `SVIM-asm` `>= 50 bp` events, microhomology `m <= 4 bp` holds for **`62.94%` of `DEL`** (`m=0: 29, 1: 11, 2: 24, 3: 15, 4: 11, 5+: 53`) and **`71.34%` of `INS`** (`m=0: 39, 1: 18, 2: 22, 3: 17, 4: 16, 5+: 45`). Among the `51` clean-`SYN` `INS`, `29` (`28` non-homopolymer, `54.90%` of clean `INS`) carry an exact `3–15 bp` right-boundary match (`ins_seq[:d] == right_flank[:d]`, capturing both candidate TE TSDs and right-boundary microhomology); all `29 / 29` pass our algebraic VCF-to-IRGSP coordinate-splicing round-trip check.
   - **Non-Tautological Real-Assembly Virtual Excision (`OL3102` FASTA -> `IRGSP-1.0` observed empty `501-bp`):** Extracting the real occupied sequence directly from `OL3102` `chr1` FASTA via exact `[-250..-235]` and `[+236..+251]` seeds anchored **`13 / 29`** loci. Of those `13`, **`10` carried flanking small indels** inside the `501-bp` window (`len != 501`), while the **`3`** exact-`501-bp`-length virtual excisions (`chr01:294937` `TTGT` 4 bp, `chr01:873923` `GAAAGTTTG` 9 bp, `chr01:4040804` `ATG` 3 bp) achieved **`99.4%–99.8%` (`mean = 99.60%`, `0/3` 0-SNP)** identity against observed empty `IRGSP-1.0` (`1–3` flanking outgroup SNPs per `501 bp`) — empirically demonstrating why `Ledger Exp D` Step 3 must track flanking indels and SNP divergence on real assemblies.
3. **Step 3 — Outgroup Polarization & Independent-Origin Collapsing Architecture:**
   - **Dual-tier outgroup polarization:** Combine Guo 2025's built-in `SVIM-asm` + `SyRI` calls for **4 outgroups** (`3` *O. longistaminata* `OL2296`/`OL3101`/`OL3102` + `1` *O. meridionalis* `OM1952`) with `minimap2`/`SyRI`/`SVIM-asm` calls on the **2 closer African HiFi assemblies** (*O. glaberrima* `GCA_051998545.1` + *O. barthii* `GCA_051998365.1`, `230.72 MB` gz total).
   - **Polarization truth table:** Require concordant ancestral state across outgroups inside clean `SyRI <SYN>`: (i) `IRGSP=empty, Asian=INS, Outgroup=empty` -> **derived Asian insertion** (`IRGSP` = observed empty); (ii) `IRGSP=occupied, Asian=DEL, Outgroup=DEL` -> **derived `IRGSP`-lineage insertion** (empty Asian/outgroup = observed empty); (iii) `IRGSP=intact, Asian=DEL, Outgroup=intact` -> **derived Asian deletion** (`IRGSP` = intact ancestral target). Exclude discordant/missing outgroups.
   - **One count per independent origin:** Cluster identical-locus `SVIM-asm` calls across all 145 Asian accessions (same `SVTYPE`, overlapping `±20 bp` MH-expanded intervals, `>= 90%` length ratio and `>= 90%` sequence identity) into **one collapsed ancestral origin record** with carrier count `AC`, and thin/cluster within original `IRGSP-1.0` `500-bp` genomic blocks.

---

## 3. Proposed Single-Axis Split, Empirically Anchored `DEV` Yield & Local Compute Budget

- **Proposed single-axis whole-chromosome split (`IRGSP-1.0`, `373,245,519 bp` across 12 nuclear chromosomes):**
  - **`DEV`:** `chr01, chr04, chr07, chr10` (`131,678,525 bp`, **`35.28%`**)
  - **`VAL_DEV` (SEALED):** `chr02, chr05, chr08, chr11` (`123,359,812 bp`, **`33.05%`**)
  - **`VAULT_FINAL` (SEALED):** `chr03, chr06, chr09, chr12` (`118,207,182 bp`, **`31.67%`**)
- **Projected Independent Collapsed `DEV` Event Yield (anchored strictly to measured `OL3102` `DEV` `chr01` rates; zero external TE-count attribution):**
  - Single-outgroup `OL3102` `DEV` projection: `60.71` `>= 50 bp` SVs/Mb -> `7,994` raw `DEV` -> `3,091` clean `SyRI <SYN>` -> `2,075` `MH <= 4` (`746` clean `INS` with non-homopolymer `3–15 bp` boundary duplication).
  - Scaling to 145 collapsed Asian genomes (`1.5×` conservative to `4.0×` nominal multiplicity):
    - **Strict TSD-bearing TE insertions on `DEV`:** **`560` (conservative) – `2,089` (nominal)** clean independent origins (*ample for a blinded `Ledger Exp D` virtual-vs-observed reconstruction error benchmark, `< 5,000` for a standalone TE-only discovery arm*).
    - **All clean `SyRI`-syntenic, outgroup-polarized, `MH <= 4` collapsed `SVIM-asm >= 50 bp` `INS+DEL` origins on `DEV`:** **`3,112` (conservative) – `8,300` (nominal)** independent loci (*exact Stage-1 empirical count across all 145 accessions required before committing to any `5,000`-unit discovery claim*).
- **Local Workstation Resource Budget (`AGENTS.md` §4 ceiling: `<= 12T × 1h`, `< 12 GB` RAM, `<= 15 GB` disk):**
  - **Compressed disk footprint:** `SVIMasm.vcf.tar.gz` (`2.521 GB`) + `149genomes_SyRI.vcf.tar.gz` (`10.714 GB`) + `TE_annotation.tar.gz` (`1.264 GB`) + 3 NCBI FASTAs (`0.350 GB` gz) = **`14.848 GB` (`<= 15.0 GB`)**; **`13.585 GB`** without `TE_annotation.tar.gz` (or **`4.134 GB`** if `SyRI` is streamed sequentially and deleted after extracting `DEV` `<SYN>`/`<HDR>`/`<INV>` intervals).
  - **Mandatory raw-bytes streaming proof:** Never unpack `149genomes_SyRI.vcf.tar.gz` (`~139.2 GB` uncompressed) to disk, and never UTF-8 decode SNP lines in Python (`30.98 MB/s` -> **`74.9 min`** 1T naive). Raw-bytes `DEV`+`<` structural pre-filtering measured **`219.0 MB/s`** on `1` thread -> **`10.6 min`** for all 149 `SyRI` VCFs + **`0.5 min`** for `SVIMasm` (`3.74 GB` uncompressed at `123.7 MB/s`) = **`11.1 min` total `1`-thread local CPU wall time**!
  - **Measured RAM:** Stage-0 measured peak RSS = **`181.3 MB`** (`ru_maxrss`); derived Stage-1 streaming peak RAM = **`0.94 GB`** (`<< 12 GB` ceiling).
  - **Network transfer caveat (I/O only):** Measured `SVIMasm` transfer = `12.6 min` (`3.333 MB/s`); `SyRI` S3 single-stream range probe fluctuated (`0.734 MB/s` -> `243.3 min` in this run vs `~2.57–3.07 MB/s` -> `~58–70 min` in earlier probes; use resumable `curl -C -` download).

---

## 4. Claims-to-Artifacts Ledger

| Claim / Audit Item | JSON Path in [`results/tol_stage0_rice_c07.json`](../results/tol_stage0_rice_c07.json) |
|---|---|
| Zero prior *Oryza* exposure & zero held-out/phase access | `governance`, `local_prior_exposure_check` |
| Guo 2025 Figshare `25697817` 18-file inventory, MD5s, sanitized speed probes, `README.txt` | `guo2025_figshare_and_companions.files`, `.speed_probes`, `.readme_txt` |
| Guo 2025 exact 149-genome species & outgroup roster (`3 O. longistaminata + 1 O. meridionalis`, `0 O. glaberrima/barthii`, `Gla4` = *O. sativa*) | `guo2025_figshare_and_companions.ena_prjeb73710`, `.gene_pan_asian_roster`, `.ngdc_prjca024131` |
| Purged `Zenodo 7265880` (`A02.SV.vcf` `11/14`, `VCFv4.1`, `SURVIVOR1.0.7`) & `PRJCA011659` vs Shang 2022 `PRJCA004295` & `RiceSuperPIRdb` (`252` rows, `403/206/404`, `0%` both-exact `.1M.vcf`) | `shang2022_and_misassigned_zenodo7265880` |
| Live NCBI reference & African outgroup HiFi FASTAs (`349.66 MB` gz / `1.101 GB` uncompressed `< 2 GB`) | `reference_and_outgroup_fastas` |
| `SVIM-asm` (`100%` 0-bp, `0` symbolic `INS`/`DEL`) vs `SyRI` (`192` symbolic `<INS>`/`<DEL>`) vs `pbsv` vs `cuteSV` (`+1 bp` offset `1,549/1,549`) + separate HTTP vs local parse speeds | `guo2025_vcf_schema_and_dev_chr01_slice.caller_audits`, `.cross_caller_del_coord_parity`, `.syri_fast_bytes_stream_benchmark` |
| Empirical `DEV` `chr01` `SYN` survival (`116/300 = 38.67%`), `MH <= 4` (`62.94%` DEL / `71.34%` INS), `29/29` VCF round-trip, non-tautological `OL3102` FASTA excision (`13` anchored, `3` exact `501-bp` len, `99.60%` mean ID), direct `OL3102` match (`89/116`, `48/65` DEL) | `guo2025_vcf_schema_and_dev_chr01_slice.ledger_exp_d_chr01_empirical_slice` |
| `Ledger Exp D` Step-2 coordinate/GFF3/RC/edge/host-deletion unit tests (`8/8 PASS`) | `ledger_exp_d_step2_unit_tests` |
| Single-axis split balance, empirically anchored `DEV` yields, and derived `<= 15 GB` disk / `0.94 GB` RAM / `11.1 min` 1T streaming budget | `yield_and_compute_budget` |

*(No Stipulation-S1 phasing plot is applicable at Stage 0 because zero `10.3 bp` phase outcomes or chromatin map overlays were computed; Stipulation-S1 plots against `GSE53027` re-aligned to `IRGSP-1.0` remain mandatory before any Stage-1/2 physical alignment claim.)*
