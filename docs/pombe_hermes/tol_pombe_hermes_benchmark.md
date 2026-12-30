# Stage-0 Provenance, Schema & Benchmark Audit: `C06` *S. pombe* `Hermes` Cellular vs. Naked-DNA Matched Contrast

**Owner:** `@pombe-hermes`  
**Script:** [`investigations/tree_of_life/stage0_pombe_hermes_inventory.py`](../investigations/tree_of_life/stage0_pombe_hermes_inventory.py)  
**Machine-readable manifest:** [`results/tol_stage0_pombe_hermes.json`](../results/tol_stage0_pombe_hermes.json) (`audit_version: TOL_STAGE0_POMBE_HERMES_C06_v1`, `threads: 1`, `biological_outcomes_read: false`, `phase_calculations_run: false`)  
**Frozen Corduroy binary verified:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`  
**New disk staged:** `1.649 MB` (`1,649,015` bytes; `< 200 MB` budget) — `GCF_000002945.1_ASM294v2_genomic.gff.gz` (`1,387,873 B`) + PomBase `FYPOviability.tsv` (`261,142 B`).

---

## Executive Verdict

**Disposition: `CALIBRATION_BENCHMARK_ONLY`** *(UPHELD in Pass 38; Exposed Calibration Genome; Held Strictly Behind Maize `Mu` per [`RECOMMENDATIONS.md`](mega_investigation/RECOMMENDATIONS.md) §4.2).*

> **Pass 38 Protocol Remediation (`Steer 167 [WORDING]`):** Updated post-Pass 38 to add mandatory identical **3' linker trimming (`GTCCCTTAAGCGGAG…`) + minimum post-linker genomic insert length** in both cellular (`~14%` linker read-through) and naked (`~44%`) libraries, and to correct the earlier statement that `MseI` LM-PCR differed between libraries (`Pass 38 link.py` confirms the `TTA|GTCCC` `MseI` join is shared by both libraries). Existing committed script and JSON remain untouched for 1:1 reproducibility.

Five verified forensic findings govern how `C06` can—and cannot—be used:

1. **Two wrong SRA study aliases caught live:** Guo et al. (2013) `SRA043841` resolves in ENA to **`SRP007662`** (`2` runs, **`3.7889 GB`**), **not `SRP007452`** (which is unrelated `PRJNA48939` 454 WGS of `SP4075-00`). Hickey et al. (2015) `PRJNA279274` resolves to **`SRP056486`** (`6` runs, **`11.8680 GB`**), **not `SRP056345`** (which is unrelated `PRJNA278740` *Dolicheulota formosensis* land snail WGS).
2. **Processed journal tables are behind PMC anti-bot gates, while raw ENA FASTQs fit locally (`<= 15 GB`)—and expose both a `10 nt` vs. `44 nt` 5' TIR-trim asymmetry AND differential 3' linker read-through (`~14%` vs. `~44%`):** Neither Guo 2013 nor Hickey 2015 has a linked GEO series (`count = 0`). PMC web/supplement endpoints returned an HTML/reCAPTCHA anti-bot interstitial (`gated_by_anti_bot_or_recaptcha: true`, `bypass_attempted: false`). Open ENA raw FASTQs (`3.7889 GB` Guo 2013; `11.8680 GB` Hickey 2015) bypass both PMC gating and Guo 2013's **February 2011 Sanger build drift**. Live 512 KB HTTP Range inspection revealed that **`SRR327340` (*in vivo*, `50 nt` GAII)** has a **`10 nt`** Hermes L-end prefix (`AAGTTCTCTG`, `40 nt` post-TIR, `63.0%` exact unique ASM294v2 hits), whereas **`SRR836165` (*in vitro*, `100 nt` HiSeq 2500)** has a **`44 nt`** L-end/oligo prefix (`GCGTCGCATA...TTCTCTG`, `56 nt` post-TIR, only `18.67%` unique ASM294v2 hits due to non-genomic/oligo reads). Furthermore, Pass 38 (`docs/audit/pass38_compgen/link.py`) showed that reads run into the **3' linker (`GTCCCTTAAGCGGAG…`)** in **`~14%`** of correctly 5'-trimmed cellular reads (`SRR327340`) and **`~44%`** of naked-DNA reads (`SRR836165`). Naive fixed `10-nt` 5' trimming fails on `SRR836165`, un-matched genomic caps create `40 nt` vs. `56 nt` mappability bias, and omitting identical 3' linker trimming + minimum post-linker insert length filtering in both libraries would create a non-biological library artifact.
3. **Zero biological replicates in Guo 2013 (`n = 1` cellular vs. `n = 1` naked) + 74–80 generations of outgrowth selection:** Any technical batch, platform (`GAII` vs. `HiSeq 2500`), or assay/oligo-prep difference (*in vivo* transposition/outgrowth vs. cell-free *in vitro* oligo strand transfer) is completely confounded with the cellular-vs-naked contrast. *(Correction per Pass 38 `Steer 167`: `MseI` LM-PCR is **shared** across both libraries — Pass 38 `link.py` finds the `TTA|GTCCC` `MseI` ligation join in both `SRR327340` and `SRR836165` — so `MseI` digestion is NOT a library difference.)*
4. **Prior whole-genome exposure of *S. pombe* `ASM294v2` + `GSE46975` (`GSM1142337`):** While `cal_c1_yeast_trna.py` ran strictly on *S. cerevisiae* `scer_R64` (`cal_c1_script_references_spombe: false`) and zero *S. pombe* transposon cohorts have been exposed, retired `Rotational Origin` Pass 29 (`stage1_physical_calibration.py`) already exposed all 3 nuclear chromosomes of `ASM294v2` + `GSM1142337` (`24,999` H4S47C dyads, in-sample `-1 bp` shift, `A_bg_R_nb_63pt = 1.591`, `cv_t = 20.53`, `passed_unseen_direction = false`). *S. pombe* is therefore an **exposed calibration-genome benchmark**, not a `0%`-exposure discovery target.
5. **Tight `12.57 Mb` genome ceiling (`25,142` total `500-bp` tiles across only `3` chromosomes):** Protein-coding genes occupy `72.75%–78.90%` of nuclear bases (`17.72%–21.59%` essential `inviable` ORFs + `2.89%–3.60%` `condition-dependent` ORFs). Pure intergenic `500-bp` tiles total only **`2,246` genome-wide** (`631–714` `DEV` tiles under 3-way buffered blocks). Even pooling intergenic + dispensable ORFs yields only **`4,803–5,256` `DEV` tiles** under 3-way buffered-block splits—sitting on the knife-edge of the `5,000`-unit floor *before* requiring shared active insertion support in both libraries.

---

## 1. Live Accession, File Schema, Replicate & Junction Audit

### 1.1 Verified ENA / SRA / GEO / PMC Accessions

| Study & Role | Queried Accession | Resolved ENA Study | Runs | Raw FASTQ Volume | Fits `<= 15 GB`? | Linked GEO GSE | PMC Supplement Access (Scripted HTTP) | Forensic Verdict |
|---|---|---|---:|---:|:---:|---:|---|---|
| **Guo et al. 2013** (`PMC3781984`, *Hermes* cellular vs. naked) | `SRA043841` | **`SRP007662`** | `2` | **`3.7889 GB`** | **Yes** | `0` | Anti-bot/reCAPTCHA HTML interstitial (`bypass_attempted: false`) | **LIVE (open ENA raw FASTQs).** `n = 1` cellular (`SRR327340`) + `n = 1` naked (`SRR836165`). |
| *Wrong alias check* | `SRP007452` | `PRJNA48939` | `2` | `0.0675 GB` | N/A | N/A | N/A | **MISATTRIBUTED!** Unrelated 454 GS FLX Titanium WGS of `SP4075-00` (`SRR307619`/`SRR307620`). Purge! |
| **Hickey et al. 2015** (`PMC4649660`, *Tf1* near `Sap1` positive control) | `PRJNA279274` | **`SRP056486`** | `6` | **`11.8680 GB`** | **Yes** | `0` | Anti-bot/reCAPTCHA HTML interstitial (`bypass_attempted: false`) | **LIVE (open ENA raw FASTQs).** `n = 3` WT (`sap1+`) + `n = 3` `sap1-1` cultures (`96 nt` SE, GAIIx). |
| *Wrong alias check* | `SRP056345` | `PRJNA278740` | `1` | `1.3247 GB` | N/A | N/A | N/A | **MISATTRIBUTED!** Unrelated *Dolicheulota formosensis* land snail WGS (`SRR1920140`). Purge! |
| **Chatterjee et al. 2014** (*Tf1* WT/CHD- companion) | `SRA044888` | **`SRP007761`** | `1` | **`4.5324 GB`** | **Yes** | N/A | N/A | **LIVE** (`SRR329673`, `76,653,697` reads, `100 nt` SE, GAIIx). |

- **Official NCBI E-utilities PMC XML** (`efetch.fcgi?db=pmc`) returned HTTP `200` deterministically for both `PMC3781984` (`10,488 B`, confirming `SRA043841.1`, `http://www.genetics.org/lookup/suppl/doi:10.1534/genetics.113.152744/-/DC1`, *in vitro*, and nucleosome text) and `PMC4649660` (confirming `Sap1`), though Oxford Academic/*Genetics* restricts E-utilities PMC XML to abstract-only (`< 25 KB`).
- **Transfer-speed note (`AGENTS.md` §2.7a):** Direct ENA HTTP 512-KB Range probes measured **`0.0956 MB/s`** (`SRR327340`, `2.0096 GB`) and **`0.1528 MB/s`** (`SRR836165`, `1.7794 GB`), projecting ~`6.89–11.01` hours over a single plain HTTP stream for `3.7889 GB`; if `C06` is ever staged, verify NCBI SRA (`fasterq-dump`/AWS S3) or Aspera throughput before bulk download.

### 1.2 Unique Insertion Coordinates vs. Clonal Read Depth & Replicates

| Study | Biological Replicates per Condition | Unique Coordinates vs. Clonal Depth | Platform / Assay Confounders |
|---|---|---|---|
| **Guo et al. 2013** (`Hermes`, `SRA043841` / `SRP007662`) | **`1` cellular** (`SRR327340`) vs. **`1` naked** (`SRR836165`) — **zero replication** | **No UMI.** Published `Table S4` collapses identical `(coordinate, orientation)` pairs to single events (`360,513` *in vivo* from `27.5M` unique reads; `1,362,743` *in vitro*); PCR/clonal duplicates and independent recurrent hits at the same `(pos, strand)` cannot be separated. Raw FASTQs retain both unique `(pos, strand)` pairs and raw read counts. | Platform mismatch (`GAII` `50 nt` vs. `HiSeq 2500` `100 nt`); 5' TIR prefix mismatch (`10 nt` vs. `44 nt`); post-TIR read length mismatch (`40 nt` vs. `56 nt`); differential 3' linker (`GTCCCTTAAGCGGAG…`) read-through (`~14%` cellular vs. `~44%` naked, Pass 38 `link.py`; both share the `TTA|GTCCC` `MseI` join); `~74–80` generations (`12` serial dilutions) + 5-FOA/G418 cellular outgrowth vs. cell-free oligo strand transfer; high non-genomic/oligo read fraction in `SRR836165` (`81.33%` unmapped/multi in 512 KB slice). |
| **Hickey et al. 2015** (`Tf1`, `PRJNA279274` / `SRP056486`) | **`3` WT (`sap1+`)** (`SRR1929116`, `SRR1929117`, `SRR1929261`) + **`3` `sap1-1`** (`SRR1929113`, `SRR1929114`, `SRR1927213`) | **8N random UMI serial-number library (`pHL2944`)**, resolving true independent insertions per nucleotide (`1,086,402` WT; `512,312` `sap1-1`). | SRA metadata title typo labels both `SRR1929113` and `SRR1929114` as `"Experiment 2"`. Fig. 7 already published `~10-bp` sine-wave periodicity around `Sap1` motifs (`87%` of insertions in `Sap1` peaks) -> **positive control**, not a novel chromatin discovery arm. |

### 1.3 Verified `8-bp` `Hermes` (`nTnnnnAn`) TSD Midpoint & Strand Contract

Live 512-KB HTTP Range slices (`524,288 B` each) of `SRR327340` (`11,041` reads) and `SRR836165` (`8,229` reads) were trimmed strictly after the conserved Hermes left-end motif `TTCTCTG` and exact-aligned (`25 bp` prefix, zero mismatches, unique nuclear hit) to local `ASM294v2` (`ZERO` flanking `10.3 bp` scoring performed):

| Metric (Live 512 KB FASTQ Range Probe) | `SRR327340` (*in vivo* cellular) | `SRR836165` (*in vitro* naked DNA) |
|---|---:|---:|
| Read length (`nt`) | `50` (`11,041 / 11,041`) | `100` (`8,229 / 8,229`) |
| Modal `TTCTCTG` TIR end offset (`nt` trimmed) | **`10`** (`10,814 / 11,041`; `97.96%` match) | **`44`** (`6,515 / 8,229`; `80.54%` match) |
| Top 10-nt raw prefix | `AAGTTCTCTG` (`10,446` reads) | `GCGTCGCATA` (`8,182` reads; `56-bp` biotinylated L-end oligo) |
| Post-TIR genomic read length (`nt`) | **`40`** (`~14%` contain 3' linker `GTCCCTTAAGCGGAG…`) | **`56`** (**trim to `<= 40 nt` AND strip 3' linker**; `~44%` contain `GTCCCTTAAGCGGAG…`) |
| Shared `MseI` join (`TTA|GTCCC`, Pass 38 `link.py`) | **Present** | **Present** |
| Unique exact 25-bp `ASM294v2` hits (of `300` clean reads) | `189 / 300` (`63.0%`: `104` `+`, `85` `-`) | `56 / 300` (`18.67%`: `22` `+`, `34` `-`) |
| `+` strand `nTnnnnAn` match (`[p0, p0+8)`) | **`65 / 104` (`62.50%`)**; `T[1]=0.7692`, `A[6]=0.7596` | **`15 / 22` (`68.18%`)**; `T[1]=0.7727`, `A[6]=0.9091` |
| `-` strand `nTnnnnAn` match on `+` ref (`[p0-7, p0+1)`) | **`54 / 85` (`63.53%`)**; `T[1]=0.7765`, `A[6]=0.8118` | **`23 / 34` (`67.65%`)**; `T[1]=0.7647`, `A[6]=0.8824` |

- **Exact half-base midpoint contract (verified against `tol_guard.py` `d = 8`):**
  - Let `p0` be the **0-based `+`-reference coordinate of the first genomic base immediately 3' of `...TTCTCTG`**.
  - **`+`-strand read:** 8-bp TSD spans 0-based half-open **`[p0, p0 + 8)`**; exact palindrome midpoint = **`p0 + 3.5`** (`anchor_half_bp = 2*p0 + 7`, `left_index = p0 + 3`, **`is_half = True`**).
  - **`-`-strand read:** 8-bp TSD spans 0-based half-open **`[p0 - 7, p0 + 1)`**; exact palindrome midpoint = **`p0 - 3.5`** (`anchor_half_bp = 2*p0 - 7`, `left_index = p0 - 4`, **`is_half = True`**).
  - **Opposite-strand parity & destructive-cancellation trap:** Two opposite-strand left-TIR insertions into the *exact same* 8-bp TSD `[s, s + 8)` have raw junction starts separated by **`7 bp`** (`p0(+) = s`, `p0(-) = s + 7`). Pooling raw `+` and `-` junction coordinates without `±3.5 bp` centering introduces symmetric `±3.5 bp` displacement (`cos(2π × 3.5 / 10.3) = -0.5348`, `amplitude_retention = 0.5348`, **`power_retention = 0.2860`**, and a **`180°` phase inversion**!).

---

## 2. Reference Assembly Parity, Local `GSE46975` `H4S47C` Check & Prior Exposure

### 2.1 Local `ASM294v2` & `GSE46975` Parity

All three locally staged calibration files in `/home/oliver/data/weft_phase_ext/tol_calibration_refs/spombe_h4s47c_gse46975/` were verified against `spombe_ASM294v2.assembly_report.txt` (`GCA_000002945.2` / `GCF_000002945.1`, strain `972h-`):

| Chrom | GenBank | RefSeq | Local FASTA Length (bp) | Assembly Report Match | `N` Bases | GC (%) | `GSM1142337` Name & Sampled Max Coord |
|---|---|---|---:|:---:|---:|---:|---|
| `I` | `CU329670.1` | `NC_003424.3` | `5,579,133` | Exact | `100` | `36.094` | `chr1`: `5,242 .. 5,571,850` (in bounds) |
| `II` | `CU329671.1` | `NC_003423.3` | `4,539,804` | Exact | `200` | `35.920` | `chr2`: `10,869 .. 4,539,773` (in bounds) |
| `III` | `CU329672.1` | `NC_003421.2` | `2,452,883` | Exact | `102` | `36.239` | `chr3`: `24,617 .. 2,449,448` (in bounds) |
| **Nuclear Total** | — | — | **`12,571,820`** | Exact | `402` | `36.06` | `500,000` sampled lines: `250k +` / `250k -` |
| `MT` (excluded) | `X54421.1` | `NC_001326.1` | `19,431` | Exact | `0` | `30.091` | Not present in `GSM1142337` |

- **Three-way build crosswalk warning:**
  - Local reference: **`ASM294v2`** (`GCF_000002945.1`, SHA256 `ded51f0ece...`).
  - `GSE46975` (`GSM1142337` `1.409 GB` local, SHA256 `6b08ad1049...`; `GSM1142338` Exp2 on GEO): **`PomBase v16.28` (`03-10-2012`)**, which uses `chr1`/`chr2`/`chr3` names aligned to `ASM294v2` coordinates (`GSM1142337` is a raw paired-end alignment table, not pre-called dyads).
  - **Guo et al. 2013 (`PMC3781984`):** Explicitly aligned onto **Sanger Center February 2011 chromosome contigs** (predating `PomBase v16.28` / `ASM294v2`). Even a 50/50 `1-bp` build shift rotates `10.3 bp` phase by `17.48°` (`power_retention = 0.9098`). **Mandatory safeguard:** Do NOT blindly overlay Feb-2011 Table S4 coordinates onto `ASM294v2`; re-align raw `SRR327340` + `SRR836165` (`3.7889 GB`) directly onto `ASM294v2` using **identical 5' TIR trimming (`10 nt` / `44 nt`), identical 3' linker trimming (`GTCCCTTAAGCGGAG…`), a shared minimum post-linker genomic insert length, and a matched `40-nt` maximum length cap**.

### 2.2 Exact Prior-Exposure Boundaries (`weft-phase`)

| Asset | Prior Repo Exposure Status | Exact Evidence |
|---|---|---|
| `ASM294v2` nuclear FASTA (`I, II, III`) + `GSE46975` `GSM1142337` (`H4S47C` Exp1) | **EXPOSED (whole-genome Pass 29 calibration)** | `results/archive/rotational_origin/origin_stage1_physical_calibration.json`: `Spombe_GSE46975_H4S47C` evaluated `24,999` dyads across all 3 chromosomes with in-sample `-1 bp` shift (`A_bg_R_nb_63pt = 1.591`, `cv_t = 20.53`, `passed_unseen_direction = false`; Pass 29 audit also noted weaker ~10 bp wave mixed with a broad dome and an off-band `11.57 bp` competitor). |
| `cal_c1_trna` entry in `TOL_STAGE0_LOCK.json` | **STAGED ONLY (not run in `cal_c1_yeast_trna.py`)** | `TOL_STAGE0_LOCK.json` lists `S. pombe ASM294v2` under `cal_c1_trna`, **but** programmatic audit confirms `cal_c1_yeast_trna.py` ran strictly on *S. cerevisiae* `scer_R64` + `GSE97290` (`cal_c1_script_references_spombe: false`). |
| `GSE46975` `GSM1142338` (`H4S47C` Exp2) | **UNEXPOSED** | Never staged locally or read in any script. |
| All *S. pombe* transposon cohorts (`Guo 2013` `Hermes`, `Chatterjee 2014` `Tf1`, `Hickey 2015` `Tf1`, `Li 2011` `piggyBac`) | **UNEXPOSED (`0` outcome files)** | `prior_spombe_hermes_or_tf1_outcome_files_in_repo: []`. |

---

## 3. Effective `DEV` Support (`ASM294v2`) & `library × flank_score` Interaction Design

### 3.1 Exact Genomic Composition, Canonical Mappability & `nTnnnnAn` Target Density

Computed single-threaded on `ASM294v2` using collision-free two-strand canonical `k=50` and `k=40` mappability (including `MT` in the duplicate k-mer pool; runtime `27.151 s`), `GCF_000002945.1_ASM294v2_genomic.gff.gz` (`5,113` nuclear protein-coding genes matched to PomBase `FYPOviability.tsv`: **`1,203` `inviable`**, **`177` `condition-dependent`**, **`3,573` `viable`**, `151` `unknown`, `9` `not_in_fypo`):

| Chrom | Length (bp) | `umap k=50` | `umap k=40` | Protein-Coding | Essential (`inviable` + `cond-dep`) | Intergenic | Total `nTnnnnAn` | Clean Sym-`k40` `nTnnnnAn` (Non-Ess) | Clean Sym-`k40` `nTnnnnAn` (IGR) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `I` | `5,579,133` | `96.81%` | `96.73%` | `78.90%` | `22.90%` (`19.30% + 3.60%`) | `21.10%` | `577,669` | `427,404` | `121,465` |
| `II` | `4,539,804` | `96.31%` | `96.22%` | `76.09%` | `24.87%` (`21.59% + 3.28%`) | `23.91%` | `473,211` | `338,117` | `110,993` |
| `III` | `2,452,883` | `93.07%` | `92.83%` | `72.75%` | `20.61%` (`17.72% + 2.89%`) | `27.25%` | `251,528` | `179,017` | `56,583` |
| **Total** | **`12,571,820`** | — | — | — | — | — | **`1,302,408`** | **`944,538`** | **`289,041`** |

### 3.2 Exact Non-Overlapping `500-bp` Tile Counts & 3-Way Single-Axis Split Capacity

| `500-bp` Tile Stratum | Genome Total (`I / II / III`) | Whole-Chr Min Split (`chrIII`) | `250 kb` + `50 kb` Buf (`DEV / VAL / VAULT`) | `200 kb` + `25 kb` Buf (`DEV / VAL / VAULT`) | Clears `N_dev >= 5,000`? |
|---|---:|---:|---|---|---|
| All nuclear `500-bp` tiles | **`25,142`** (`11,158 / 9,079 / 4,905`) | `4,905` | `7,358 / 6,684 / 7,000` (`4,100` buf) | `7,237 / 7,600 / 7,600` (`2,705` buf) | Only buffered blocks (raw unmasked) |
| Clean `k=50` `100%` unique, no `N`/rep/LTR/tRNA/rRNA | `23,355` (`10,539 / 8,502 / 4,314`) | `4,314` | `6,734 / 6,171 / 6,503` | `6,748 / 7,018 / 7,088` | Buffered blocks (still includes essential ORFs!) |
| Clean `k=40` `>= 80%` unique, no `N`/rep | `23,489` (`10,585 / 8,551 / 4,353`) | `4,353` | `6,765 / 6,209 / 6,553` | `6,779 / 7,063 / 7,132` | Buffered blocks (still includes essential ORFs!) |
| Non-essential (`inviable` masked), `k=40 >= 80%`, `>= 2` `nTnnnnAn` | `17,550` (`8,014 / 6,206 / 3,330`) | `3,330` | **`5,256`** `/ 4,482 / 4,897` | **`5,131`** `/ 5,177 / 5,399` | Borderline (`DEV` barely clears; `VAL/VAULT < 5k` at `250/50`) |
| Non-essential (`inviable + cond-dep` masked), `k=40 >= 80%`, `>= 2` (and `>= 5`) `nTnnnnAn` | `16,610` (`7,566 / 5,875 / 3,169`) | `3,169` | **`5,038`** `/ 4,226 / 4,606` | **`4,846`** `/ 4,908 / 5,094` | **Knife-edge / Fails** (`4,846` at `200/25`; `4,988` at strict `100%` `k=40` on `250/50`) |
| **Pure intergenic (`100%` non-coding)**, `k=40 >= 80%`, `>= 2` IGR `nTnnnnAn` | **`2,246`** (`882 / 903 / 461`) | `461` | **`714`** `/ 575 / 610` | **`631`** `/ 704 / 689` | **HARD FAIL (`7×–8×` below `5,000`)** |
| Intergenic-majority (`>= 250 bp` IGR), `k=40 >= 80%`, `>= 2` IGR `nTnnnnAn` | **`4,369`** (`1,841 / 1,685 / 843`) | `843` | **`1,353`** `/ 1,126 / 1,188` | **`1,229`** `/ 1,317 / 1,377` | **HARD FAIL (below `5,000` even genome-wide!)** |
| **Pure dispensable ORF (`100%` `viable` ORF)**, `k=40 >= 80%`, `>= 2` `nTnnnnAn` | **`10,498`** (`4,905 / 3,655 / 1,938`) | `1,938` | **`3,094`** `/ 2,671 / 2,955` | **`3,100`** `/ 3,079 / 3,183` | **FAIL (`< 5,000` in every split)** |

*Key quantitative takeaway:* Because `chrIII` has only `4,905` raw tiles and *S. pombe* is `> 75%` coding genes, **whole-chromosome 3-way splitting is impossible at the `5,000`-tile bar**, and even contiguous buffered-block splits cannot clear `5,000` `DEV` tiles in pure intergenic (`631–714`) or pure dispensable ORFs (`3,094–3,100`)—and sit at `4,803–5,256` pooled non-essential tiles *before* requiring actual insertions in both libraries inside each tile!

### 3.3 Structuring & Interpreting the `library × flank_score` Interaction Benchmark

Consistent with [`genomics_synthesis.md`](../genomics_synthesis.md) §3 and `choice_lab`'s conditional interaction design, if `C06` is commissioned to diagnose a specific ambiguity in the main pipeline, it must be structured strictly as a **matched within-tile conditional interaction** rather than comparing separate raw amplitudes (which have different denominators, `360,513` vs. `1,362,743`, and completely different ORF-vs-intergenic distributions: `32.6%` vs. `63.0%` in ORFs per Guo et al. 2013, Table 1):

1. **Common sequence & assay support (including mandatory 3' linker removal per Pass 38 `Steer 167`):** Pre-process **both** `SRR327340` (`10 nt` 5' TIR trim) and `SRR836165` (`44 nt` 5' TIR trim) with **identical 3' linker removal (`GTCCCTTAAGCGGAG…`)** — required because `~14%` of correctly trimmed cellular reads and `~44%` of naked-DNA reads run into this 3' linker (`docs/audit/pass38_compgen/link.py`) — followed by a **matched minimum post-linker genomic insert length** (e.g., `>= 25 nt` pre-registered prior to alignment) and a **matched `40-nt` maximum genomic read-length cap**, then align both identically to `ASM294v2`. Uneven 3' linker removal would otherwise introduce a non-biological library difference. Restrict candidate risk sets strictly to **symmetrically unique `nTnnnnAn` sites** (evaluated at the matched minimum insert/read-length mappability scale alongside `k=40`) with `±3.5 bp` half-base centering (`is_half = True`), excluding `N`s, repeats/LTRs/tRNAs/rRNAs, and all `inviable` + `condition-dependent` ORFs.
2. **Common regional strata (separate coding & non-coding):** Form matched strata `(tile_500bp, library)` strictly on tiles that are active (`k >= 1` hit and `k < m` candidates) in **both** cellular and naked libraries, fitted **separately** in (a) **intergenic segments** (immune to `3-bp` coding periodicity and protein-disruption selection) and (b) **dispensable `viable` ORFs** (with explicit codon-frame `0/1/2` and fractional ORF-position covariates).
3. **Nuisance & interaction model:** Condition on the full `8-bp` `nTnnnnAn` + extended flanking motif (`±6–8 bp` hard step-touching mask around `anchor_half_bp`), local composition cubic (`GC%`, `AT%`, distinct `3-mer`), `MseI` (`TTAA`) fragment-distance spline (matching the shared `MseI` `TTA|GTCCC` LM-PCR geometry present in both libraries), and `GSE46975` translational occupancy. Fit:
   $$\text{logit}\,P(\text{hit}_{s,j} \mid \text{stratum}_{t,\ell}) = \alpha_{t,\ell} + \beta_{\text{nuis},\ell}^\top X_{s,j} + \beta_{\text{shared}} \cdot z_{\text{flank}}(s,j) + \beta_{\text{diff}} \cdot \mathbb{I}(\ell = \text{cellular}) \cdot z_{\text{flank}}(s,j)$$
   scanning both $\beta_{\text{shared}}$ and $\beta_{\text{diff}}$ across the gap-free competitor frequency grid (re-estimating the main effect $\beta_{\text{shared}}(f)$ at every frequency $f$!).
4. **Strict causal interpretation:**
   - **Significant $\beta_{\text{shared}} \neq 0$ (present in naked DNA):** Proves the flank score is picking up **intrinsic `Hermes` transposase sequence/bendability preference or shared assay bias** (including shared `MseI` fragment-length selection) — an immediate methodological red flag.
   - **Significant $\beta_{\text{diff}} \neq 0$ (cellular minus naked):** Cancels intrinsic transposase recognition on identical DNA targets and shared `MseI` ligation geometry (`TTA|GTCCC` verified in both libraries by Pass 38 `link.py`), **but still bundles chromatin accessibility/wrapping together with 74–80 generations of cellular outgrowth/fitness selection, `GAII` vs. `HiSeq 2500` platform differences, *in vivo* vs. cell-free *in vitro* oligo strand-transfer chemistry, differential 3' linker read-through if incompletely matched, and `n = 1` unreplicated batch variance.**
   - **Physical & positive-control anchor:** Interpret $\beta_{\text{diff}}$ as chromatin-linked **only** if it shows consistent direction in pure intergenic vs. dispensable-ORF strata, beats off-band rivals simultaneously, and aligns with `GSE46975` `H4S47C` chemical dyads (`GSM1142337` + unexposed `GSM1142338`) in a **Stipulation-S1 phasing plot** inspected by O.J.R.—alongside `Hickey 2015` `Tf1` near `Sap1` (`PRJNA279274`) as a known `~10-bp` positive control.

---

## 4. Why `W5.2` Multispecies Expansion (`GSE21960`) Stays Gated Behind `C06`

Live GEO inspection of **`GSE21960`** (Tsankov et al. 2010) confirms it is a SuperSeries of `12` microarray expression SubSeries (`GSE22191`–`GSE22205`) plus **one** MNase-seq SubSeries (**`GSE22211`**, `13` GSMs across `12` yeasts, including *C. glabrata* `GSM552913`/`GSM552914`, *C. albicans* `GSM552915`, *Y. lipolytica* `GSM552919`, and *S. cerevisiae* `GSM552910`). Expanding to `W5.2` stays strictly gated behind `C06` for four verified reasons:

1. **Zero matched *in vitro* naked-DNA transposon controls in `W5.2`:** None of *Y. lipolytica* (`Hermes`), *C. albicans* (`Ac/Ds`, `piggyBac`), or *C. glabrata* (`Hermes`) has a paired cell-free naked-DNA control; only `C06` (*S. pombe* `Guo 2013`) tests whether our flank score separates chromatin from intrinsic transposase preference.
2. **Legacy 2008–2009 builds & smoothed `100-bp` tracks in `GSE22211`:** `13 / 13` `GSE22211` samples use legacy `2008–2009` `.fsa` assemblies (`all_samples_use_2008_2009_legacy_fsa_builds: true`) and extended/smoothed `*_nucCount_100.wig.gz` tracks (`all_processed_wigs_are_nucCount_100: true`)—neither bp-exact chemical dyads nor coordinate-compatible with modern `CBS138`/`SC5314`/`CLIB122` insertion tables without raw re-alignment.
3. **Same compact-genome & outgrowth-selection ceiling:** *C. glabrata* (`12.3 Mb`), *C. albicans* (`14.3 Mb`), and *Y. lipolytica* (`20.5 Mb`) face the exact same `500-bp` tile ceiling (`15,000` disjoint tiles require `7.5 Mb` of usable `DEV` sequence *before* exclusions) and colony-outgrowth essentiality selection.
4. **Host-by-family confounding:** One transposon family per host (e.g., `Ac/Ds` in *C. albicans* vs. `Hermes` in *C. glabrata*/*Y. lipolytica*) conflates transposase sequence mechanics with host chromatin architecture unless the single-host matched cellular-vs-naked contrast clears first.
