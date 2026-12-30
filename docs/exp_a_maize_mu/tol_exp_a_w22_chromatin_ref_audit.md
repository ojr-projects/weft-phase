# Track #1a Audit: W22 Chromatin, MNase, and Accessibility Reference Inventory

**Status:** COMPLETE — Strictly BLIND (`DEV`-locked to `Zm-W22-REFERENCE-NRGENE-2.0` `chr1,4,7,10`; ZERO *Mu* insertion event files read or overlapped; ZERO edits to any frozen `94440f0` code, tests, splits, or results).
**Machine-Readable Artifact:** [`results/tol_exp_a_w22_chromatin_ref_audit.json`](../results/tol_exp_a_w22_chromatin_ref_audit.json)
**Prior Context Audited:** [`docs/tol_exp_a_w22_map_bridge.md`](tol_exp_a_w22_map_bridge.md) and [`docs/mega_investigation/RECOMMENDATIONS.md`](mega_investigation/RECOMMENDATIONS.md) §3
**Target Reference & Split Lock:** `Zm-W22-REFERENCE-NRGENE-2.0` (`GCA_001644905.2`; `chr1–10 = 2,121,413,640 bp`; `DEV` `chr1,4,7,10 = 896,068,345 bp` [`42.24%`]; `VAL_DEV` `chr2,5,8` and `VAULT_FINAL` `chr3,6,9` sealed).

---

## 1. Executive Verdict (Order-4 Stipulation-S1 Physical Alignment on `W22 v2` `DEV`)

1. **NO single-site, dyad-resolved W22 mononucleosome reference exists publicly (`dyad_resolution_usable = false` for every public W22 dataset).** Exhaustive live NCBI SRA/GEO/ENA verification confirms that across all public archives there are only **5** W22 MNase/DNS SRA experiments (`PRJNA407954 / SRP118121` [4 runs] + excluded ultra-low-depth SE `PRJNA384363` [1 run]), **3** W22 ATAC-seq SRA experiments (`PRJNA709664` [2 runs] + `PRJNA1174408` [1 run]), and **0** W22 pollen chromatin/MNase/ATAC/ChIP experiments.
2. **Only ONE public W22 dataset can support an Order-4 Stipulation-S1 physical phasing plot — and ONLY as an aggregate `Leaf / Primary_Leaf` midpoint profile after AWS EC2 Spot alignment:**
   - **`SRP118121 / PRJNA407954`** (Springer et al. 2018, *Nature Genetics* `s41588-018-0158-0`, Heavy-digest paired-end `2 x 50 bp` runs `SRR6051244` + `SRR6051245`, `31.144 GB` gzipped FASTQ; `aggregate_leaf_stipulation_s1_usable = true`, `dyad_resolution_usable = false`). **SRA Strategy Metadata Note (`Steer 205`):** NCBI SRA lists both Heavy runs (`SRR6051244`, `SRR6051245`) under library strategy `"WGS"` and only the two Light runs (`SRR6051233`, `SRR6051243`) under `"MNase-Seq"`, while the SRA run titles confirm Heavy DNS-seq.
   - Why not single-site dyads: `366,606,898` raw Heavy pairs across `2.121 Gb` = `0.1728` raw fragments/bp (`25.40` raw fragments per `147 bp` footprint -> `~6–10` usable fragments/nucleosome after `2 x 50 bp` maize repeat unique-mappability and `142–152 bp` mononucleosome filtering), zero naked-DNA MNase cleavage control, and all 4 runs share a single BioSample (`SAMN07664462`).
   - **Critical Forensic Accession Correction (re-confirmed):** `PRJNA412120` is **NOT** W22 maize (it is 17 clinical WGS runs of *Burkholderia pseudomallei*). `SRP118121` belongs to **`PRJNA407954`**.
3. **W22 Seedling Leaf Accessibility (`PMC8496265` / `PRJNA709664`) is broad leaf-accessibility covariate adjustment ONLY (`dyad_resolution_usable = false`, `aggregate_leaf_stipulation_s1_usable = false`).** Two biological replicates of W22 3rd-leaf Tn5 ATAC-seq (`SRR13920267` + `SRR13920266`, `2 x 51 bp`, `16.854 GB` raw FASTQ) have **zero** processed BED/bigWig tracks on GEO (`count = 0`) or Figshare (`10.25387/g3.14637411` holds only an Excel table and PDF). Tn5 cuts linkers/NFRs and cannot pinpoint 147 bp nucleosome dyads.
4. **Immediate Local `W22 v2`-Native Broad-Chromatin Covariate (`GSE254486`, `< 42 MB`, zero liftover):** MaizeCODE (`GSE254486 / PRJNA1070661`, SuperSeries `GSE254496`) provides **24 live HTTP `200` MACS2 peak files (`41.61 MB` total)** and **8 Input `.bw` files (`9.095 GB`)** already aligned to **`W22 v2`** using native `chr1..chr10` names (verified via live HTTP `206` decompression). It covers **`Endosperm`** and **`Root`** (`+` coleoptilar nodes and immature ears) as **broad histone-state covariates ONLY** (`dyad_resolution_usable = false`).
   - **MaizeCODE Pollen Clarification (New Verification):** Although MaizeCODE `GSE254496` includes W22 pollen, live GSM inspection proves **0 W22 pollen ChIP/ATAC/MNase samples** exist in `GSE254486`; all 6 W22 pollen GSMs live in `GSE254489` and are **RNA-seq / RAMPAGE / shRNA-seq only**.
5. **Newly Cataloged W22 Chromatin Dataset (`PRJNA759188 / SRP335800`):** Exhaustive SRA search identified Gent lab homozygous W22 wild-type (`Mdr1/Mdr1`) paired-end `2 x 150 bp` **CUT&Tag** (`H3K27me3`, `H3K56ac`, `IgG`) in **15-DAP endosperm** and **developing 2nd leaf** (`12` WT runs, `37.042 GB` raw FASTQ, GEO `0`). Because CUT&Tag maps pA-Tn5 around specific histone marks rather than unbiased genome-wide nucleosome dyads (`dyad_resolution_usable = false`), it is an optional raw-realigned histone covariate only (redundant with immediate `< 42 MB` `GSE254486` active-mark peaks in endosperm, though unique for W22 `H3K27me3`).
6. **Cross-Genotype B73 Single-Molecule Datasets Verified Non-W22 (Do NOT Liftover):**
   - **Maize Fiber-seq (`PRJNA1119563`, Bubb et al.):** BioSample verification (`SAMN41659384`, `SAMN41659386`) confirms **100% B73 (`cultivar: B73`, Etiolated leaf, `0` W22 runs)**; `26.19 GB` PacBio Sequel II + `5.03 GB` ATAC raw, GEO `0`.
   - **B73 SAM-seq (`PRJEB69301`, Leduque et al.):** **100% B73**, `654.86 GB` raw ONT native + `476.10 GB` naked gDNA (`1,130.96 GB` total), **0** live processed tracks (NAR Data Availability DOI `10.1101/2023.11.15.567180` resolves to the bioRxiv preprint; Zenodo `10925534` is code only).
   - Per `RECOMMENDATIONS.md` §3, neither B73 resource can be lifted over to W22 across divergent TE/chromatin structure; at most they could serve as secondary checks restricted strictly to reciprocal sequence-identical `B73 <-> W22` `DEV` intervals.

---

## 2. Existing Local Context Audit

- **Local W22 Reference Genome Staged:** `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/` contains:
  - `GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz` (`633,869,526 B`; verified FASTA header `>CM004348.2 Zea mays subsp. mays cultivar W22 chromosome 1...`)
  - `GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt` (maps NCBI GenBank accessions `CM004348.2`..`CM004357.2` <-> `chr1`..`chr10`; `DEV` `chr1`=`CM004348.2`, `chr4`=`CM004351.2`, `chr7`=`CM004354.2`, `chr10`=`CM004357.2`).
- **Local W22 Chromatin Tracks Present:** **NONE (`0` files).** No W22 MNase-seq, DNS-seq, ATAC-seq, or ChIP-seq files exist anywhere under `/home/oliver/data/`, `/home/oliver/data/weft_phase_ext/`, or `/home/oliver/data/weft_shared/`. (The staged `GSE279993` *Mu* CSVs in `tol_stage0/maize_mu/` were strictly **UNREAD**.)
- **Processed-Track Portals Re-Verified Live:**
  - `https://download.maizegdb.org/Zm-W22-REFERENCE-NRGENE-2.0/` -> Timeout (`10.15 s`)
  - `https://jbrowse.maizegdb.org/data/Zm-W22-REFERENCE-NRGENE-2.0/trackList.json` -> HTTP `403 Forbidden`
  - `https://data.cyverse.org/dav-anon/iplant/projects/maizegdb/maizegdb/Zm-W22-REFERENCE-NRGENE-2.0/` -> HTTP `307` redirect to `https://unblockme.cyverse.org/`
  - `https://maizecode.org/` & `https://maize-pangenome.gramene.org/` -> HTTP `200` (all MaizeCODE `W22 v2` processed peaks/Input tracks are already mirrored directly via NCBI GEO FTP under `GSE254486`).

---

## 3. Master Audit Matrix: W22-Native & Excluded Reference Datasets

| Dataset / Citation | Accessions | Assay & Layout (Verified Read Len) | Tissue (`GSE279993` Match) | Build / Processed Status | Exact Size & Local `<= 15 GB`? | Live HTTP & 256 KiB Speed Probe | `dyad_resolution_usable` | Permitted Role (`RECOMMENDATIONS.md` §3) |
|---|---|---|---|---|---|---|---|---|
| **W22 DNS-seq (MNase)** *(Springer et al. 2018, `s41588-018-0158-0`)* | `SRP118121` / **`PRJNA407954`** (`SAMN07664462`; `SRR6051233/43/44/45`) | Paired-end DNS-seq: 2 Light (SRA `"MNase-Seq"`) + 2 Heavy (SRA `"WGS"`, run titles confirm Heavy DNS-seq; `2 x 50 bp`, nominal `150 bp`) | 9-day seedling shoots (**Leaf / Primary_Leaf** only) | Raw FASTQ only (`0` GEO/ENA processed tracks). Align directly to `W22 v2`. | `56.768 GB` all 4 (`31.144 GB` Heavy; `25.624 GB` Light) — **NO** (AWS Spot) | HTTP `200`/`206`; ENA stream **`1.47–5.92 MB/s`** (TTFB `1.0–7.0 s`) | **`false`** *(aggregate Leaf S1: **`true`**)* | **Aggregate `DEV` Leaf/Shoot Stipulation-S1 midpoint profile + occupancy/DNS covariate** (AWS alignment; NOT single-site dyads) |
| **W22 Leaf ATAC-seq** *(Noshay et al. 2021, `PMC8496265`)* | `PRJNA709664` / `SRP310029` (`SAMN18236163/64`; `SRR13920267/66`) | Paired-end Tn5 ATAC-seq (`2 x 51 bp`; 2 bio reps) | 3rd leaf V2 seedlings (**Leaf / Primary_Leaf** only) | Raw FASTQ only (`0` GEO; Figshare tables/PDF only). Align directly to `W22 v2`. | `16.854 GB` (Rep1 `6.675`, Rep2 `10.178`) — **NO** (AWS Spot) | HTTP `200`/`206`; ENA stream **`4.50–5.40 MB/s`** | **`false`** | **Broad leaf accessibility covariate ONLY** (cannot locate dyads) |
| **MaizeCODE W22 ChIP-seq** *(2024)* | **`GSE254486`** / `PRJNA1070661` (`GSE254496`; `32` W22 GSMs) | Paired-end `H3K27ac`, `H3K4me3` (`narrowPeak.gz`), `H3K4me1` (`broadPeak.gz`), `Input` (`.bw`) | **Endosperm**, **Root tips**, coleoptilar nodes, ears (**0 Pollen**) | **Native `W22 v2` processed!** Verified `chr1..chr10` naming (`0` liftover). | **`41.61 MB`** (24 peaks) — **YES** (`9.095 GB` 8 Input `.bw`) | HTTP `200`/`206`; NCBI GEO stream **`0.74–0.91 MB/s`** (effective `0.42–0.44 MB/s`) | **`false`** | **Immediate local broad active-chromatin covariate ONLY** (`Endosperm` & `Root`) |
| **214-Inbred W22 Leaf ATAC** *(2024)* | `PRJNA1174408` / `SRP539299` (`SAMN44340828`; `SRR31036488`) | Paired-end Tn5 ATAC-seq (`2 x 150 bp`; `n=1` rep) | 9-day seedling leaf (**Leaf / Primary_Leaf** only) | Raw FASTQ only (`0` GEO). Align directly to `W22 v2`. | `10.727 GB` (`74.58M` pairs) — **YES** | HTTP `200`/`206`; ENA stream **`5.82 MB/s`** | **`false`** | Backup broad leaf accessibility covariate (`n=1` replicate) |
| **W22 WT CUT&Tag** *(Gent lab, newly cataloged)* | `PRJNA759188` / `SRP335800` (`12` WT `Mdr1/Mdr1` runs) | Paired-end pA-Tn5 CUT&Tag (`2 x 150 bp`; `H3K27me3`, `H3K56ac`, `IgG`) | 15-DAP **Endosperm** & developing 2nd **Leaf** | Raw FASTQ only (`0` GEO). Align directly to `W22 v2`. | `37.042 GB` (12 WT runs) — **NO** (AWS Spot) | HTTP `206`; ENA stream **`6.29 MB/s`** | **`false`** | Optional broad histone-mark covariate (`H3K27me3` repressive / `H3K56ac` active; not unbiased dyads) |
| **W22 Low-Depth SE MNase** *(excluded)* | `PRJNA384363` (`SRR5466398` input, `SRR5466397` CENH3) | Single-end MNase (`~150.6 bp`) | W22 leaf/shoot | Raw FASTQ only | `1.107 GB` (`11.11M` input reads = `0.0052` reads/bp) | N/A (excluded) | **`false`** | **EXCLUDED** — single-end & ultra-low depth |
| **B73xW22 F1 MOA-seq** *(excluded)* | `GSE294039` / `PRJNA1101486` (6 of 150 GSMs) | MOA-seq TF footprints | `B73xW22` **F1 hybrid** leaf | Processed tarballs (GEO `200`) | N/A (excluded) | N/A (excluded) | **`false`** | **EXCLUDED** — F1 hybrid (not inbred W22) & TF footprints |
| **B73 Maize Fiber-seq** *(excluded proxy)* | `PRJNA1119563` (Bubb et al.) | PacBio Sequel II Fiber-seq + ATAC | **B73 ONLY** (`SAMN41659384/86`), Etiolated leaf | Raw FASTQ only (`0` GEO); B73-only | `26.19 GB` Fiber-seq + `5.03 GB` ATAC | HTTP `200` (`SRR29269842` HEAD) | **`false`** | **EXCLUDED as W22 ref** — cross-genotype B73 proxy only |
| **B73 SAM-seq** *(excluded proxy)* | `PRJEB69301` (`PMC11194078`, Leduque et al.) | ONT PromethION native `.tar.gz` | **B73 ONLY**, 7-day 2nd leaf | `0` processed tracks; B73-only | `1,130.96 GB` (`654.86` SAM + `476.10` gDNA) — **NO** | HTTP `200` (`ERR12804561` HEAD `31.26 GB`) | **`false`** | **EXCLUDED** — cross-genotype B73 proxy & intractable `1.13 TB` raw ONT |

*Operational Transfer Note:* Live probes confirmed `ftp.sra.ebi.ac.uk` (`193.62.193.165:443`) sustains **`1.47–6.29 MB/s`** per stream on 256 KiB ranges (projected `~1.5–5.5 h` single-stream for `31.1 GB` Heavy DNS-seq on AWS), but imposes aggressive per-IP burst connection throttling (`Errno 111 Connection refused` on rapid sequential probes, observed on `SRR6051233_1` HEAD even though its 256 KiB range probe succeeded at `4.52 MB/s`). Any AWS staging pipeline MUST use paced requests with retries (`curl --retry 5 --retry-all-errors`) or NCBI SRA `prefetch`/`fasterq-dump`.

---

## 4. Exact Verified Download URLs (Primary W22 Resources)

### 4.1 `SRP118121 / PRJNA407954` (W22 DNS-seq — Heavy-Digest Priority for AWS `DEV` Alignment)
*(Note: NCBI SRA lists both Heavy runs `SRR6051244` and `SRR6051245` under strategy `"WGS"` and only the Light runs `SRR6051233` and `SRR6051243` under `"MNase-Seq"`, with run titles confirming Heavy DNS-seq.)*
- Heavy Rep1 (`13.755 GB`, `162,389,843` pairs):
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/004/SRR6051244/SRR6051244_1.fastq.gz` (`6,827,510,410 B`)
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/004/SRR6051244/SRR6051244_2.fastq.gz` (`6,927,632,354 B`)
- Heavy Rep2 (`17.389 GB`, `204,217,055` pairs):
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/005/SRR6051245/SRR6051245_1.fastq.gz` (`8,582,876,982 B`)
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/005/SRR6051245/SRR6051245_2.fastq.gz` (`8,806,349,528 B`)
- Light Rep1 & Rep2 (`25.624 GB` combined; needed only if differential `Light - Heavy` DNS accessibility covariate is also built):
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/003/SRR6051233/SRR6051233_{1,2}.fastq.gz` (`11.831 GB`)
  - `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/003/SRR6051243/SRR6051243_{1,2}.fastq.gz` (`13.793 GB`)

### 4.2 `PRJNA709664 / SRP310029` (`PMC8496265` W22 3rd-Leaf ATAC-seq)
- Rep1 `WN1A` (`6.675 GB`, `118,569,147` pairs): `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR139/067/SRR13920267/SRR13920267_{1,2}.fastq.gz`
- Rep2 `WN2A` (`10.178 GB`, `180,052,711` pairs): `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR139/066/SRR13920266/SRR13920266_{1,2}.fastq.gz`

### 4.3 `GSE254486 / PRJNA1070661` (MaizeCODE Native `W22 v2` Peaks — Immediate Local `< 42 MB`)
- All 24 peak URLs (`41.61 MB` total) & 8 Input `.bw` URLs (`9.095 GB`) are verified HTTP `200` on NCBI GEO FTP (`https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8285nnn/GSM82853{53..84}/suppl/...`), including:
  - Endosperm (`GSM8285369–GSM8285374`, 6 peak files = `9.16 MB`; Input `.bw` `GSM8285375–76` = `2.22 GB`)
  - Root tips (`GSM8285377–GSM8285382`, 6 peak files = `11.12 MB`; Input `.bw` `GSM8285383–84` = `1.72 GB`)
  - Complete per-file URL list is stored in [`results/tol_exp_a_w22_maps.json`](../results/tol_exp_a_w22_maps.json) and representative live 256 KiB probes in [`results/tol_exp_a_w22_chromatin_ref_audit.json`](../results/tol_exp_a_w22_chromatin_ref_audit.json).

---

## 5. Build Compatibility, Liftover & Fragment-Filtering Requirements

1. **Zero `B73 -> W22` Liftover Permitted:** All primary W22 references (`SRP118121`, `PRJNA709664`, `GSE254486`, `PRJNA1174408`, `PRJNA759188`) are **100% homozygous W22** and map natively to **`Zm-W22-REFERENCE-NRGENE-2.0` (`GCA_001644905.2`)**.
2. **FASTA Header / Contig Mapping Check:** Local NCBI FASTA uses GenBank IDs (`CM004348.2`..`CM004357.2`), whereas `GSE254486` peaks and our split lock use `chr1`..`chr10`. Any alignment or BED-overlap pipeline MUST apply the verified `assembly_report.txt` bijection (`CM004348.2=chr1`, `CM004351.2=chr4`, `CM004354.2=chr7`, `CM004357.2=chr10`) and drop `VAL_DEV` (`chr2,5,8`), `VAULT_FINAL` (`chr3,6,9`), and unplaced scaffolds as its very first filter.
3. **Mandatory Fragment Filtering for `SRP118121` Aggregate Stipulation-S1 Phasing Plot (AWS Stage):**
   - Align `SRR6051244` and `SRR6051245` separately to `W22 v2` (`bowtie2 --no-mixed --no-discordant --maxins 500` or `bwa-mem2`), retain uniquely mapped proper pairs (`MAPQ >= 30`, deduplicated), and restrict immediately to `DEV` (`chr1,4,7,10`).
   - Filter **strict mononucleosome inserts (`142–152 bp`)** for primary fragment-midpoint pileups, plus a pre-registered **fragment-length sensitivity check (`135–160 bp`)** and **Rep1-vs-Rep2 concordance check** (mandatory because both runs share `SAMN07664462`).
   - Explicitly flag absence of a naked-DNA MNase control (potential A/T cleavage bias and end-nibbling jitter).

---

## 6. Honest Tissue-Scope Compatibility Matrix (`GSE279993` *Mu* Tissues)

| `GSE279993` *Mu* Tissue | W22 Single-Site Dyad Reference? | W22 Aggregate Stipulation-S1 MNase Midpoint Track? | W22 Broad Chromatin / Accessibility Covariate? | Honest Physical Claim Ceiling (`RECOMMENDATIONS.md` §3) |
|---|---|---|---|---|
| **`Primary_Leaf` / `Leaf`** | **NO** | **YES (AWS-gated):** `SRP118121` Heavy (`142–152 bp` midpoints, 9-day shoots) | **YES (AWS-gated):** `PRJNA709664` 3rd-leaf ATAC (`16.85 GB`) & `SRP118121` DNS (`Light - Heavy`); optional `PRJNA759188` 2nd-leaf CUT&Tag | **Aggregate `DEV` leaf/shoot rotational metaplot + accessibility adjustment ONLY** (cannot anchor single-site dyads) |
| **`Endosperm`** | **NO** | **NO** (`0` W22 endosperm MNase datasets) | **YES (Local immediate `< 10 MB`):** `GSE254486` MaizeCODE `H3K27ac`/`H3K4me3`/`H3K4me1` peaks (+ optional `PRJNA759188` CUT&Tag) | **Broad active-chromatin covariate adjustment ONLY** — leaf MNase/ATAC CANNOT establish endosperm dyad geometry |
| **`Root`** | **NO** | **NO** (`0` W22 root MNase datasets) | **YES (Local immediate `< 12 MB`):** `GSE254486` MaizeCODE `H3K27ac`/`H3K4me3`/`H3K4me1` peaks | **Broad active-chromatin covariate adjustment ONLY** — leaf MNase/ATAC CANNOT establish root dyad geometry |
| **`Pollen`** | **NO** | **NO** (`0` W22 pollen MNase datasets) | **NO** (`0` W22 pollen ATAC/ChIP/MNase datasets anywhere in NCBI GEO/SRA/ENA; MaizeCODE `GSE254489` pollen is RNA/RAMPAGE/shRNA only) | **ZERO W22 physical chromatin reference available** — pollen rotational geometry CANNOT be physically anchored from public W22 data |
