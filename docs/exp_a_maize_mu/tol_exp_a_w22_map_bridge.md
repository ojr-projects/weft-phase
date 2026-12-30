# Astra C05 Audit: W22 Physical Chromatin & Accessibility Map Bridge

**Status:** Stage-0 Metadata & Live-URL Audit COMPLETE (`DEV`-locked; ZERO *Mu* insertion outcomes read; ZERO multi-GB files downloaded; strictly 1 thread).
**Programmatic Audit Script:** [`investigations/tree_of_life/exp_a_w22_map_inventory.py`](../investigations/tree_of_life/exp_a_w22_map_inventory.py) (verified under `python3 -O`).
**Verified Machine Artifact:** [`results/tol_exp_a_w22_maps.json`](../results/tol_exp_a_w22_maps.json).
**Target Reference & Split Lock:** `Zm-W22-REFERENCE-NRGENE-2.0` (`GCA_001644905.2`; chromosomes 1–10 = `2,121,413,640 bp`; `DEV` `chr1,4,7,10` = `896,068,345 bp` [`42.24%`]; `VAL_DEV` & `VAULT_FINAL` sealed).

---

## Executive Decision Summary

1. **No single-site, dyad-resolved W22 mononucleosome reference exists today.** Under Astra's §3 ruling (`docs/mega_investigation/RECOMMENDATIONS.md`), no public W22 dataset can anchor single-site `10.3 bp` rotational phase in *any* `GSE279993` tissue without either new chemical-cleavage / ultra-deep MNase mapping or restricting physical interpretation to aggregate leaf/shoot comparisons.
2. **Critical Accession Correction on `SRP118121`:** The frequently cited BioProject `PRJNA412120` is **NOT** maize W22 — live ENA/NCBI queries prove `PRJNA412120` is 17 clinical WGS runs of the bacterium ***Burkholderia pseudomallei***. Springer et al. (2018) W22 DNS-seq (`SRP118121`) actually belongs to BioProject **`PRJNA407954`** (`DNS-seq in Zea mays W22`, 4 paired-end `2 x 50 bp` runs, 100% W22, `56.768 GB` total / `31.144 GB` Heavy-only).
3. **Verdict on `SRP118121` (`PRJNA407954`) Heavy-Digest Reads:** **Broad occupancy / DNS accessibility + DEV-only aggregate metaplot (Stipulation-S1) ONLY — NOT a single-site dyad anchor.** Combined Heavy Rep1 + Rep2 provide `366,606,898` raw pairs (`0.1728` raw fragments/bp; `25.40` raw fragments per `147 bp` footprint before maize repeat mappability and strict mononucleosome size attrition -> `~6–10` usable fragments/nucleosome), share a single BioSample (`SAMN07664462`), lack a naked-DNA MNase cleavage control, and require **AWS EC2 Spot** alignment (`31.144 GB` Heavy-only > `15 GB` local ceiling; zero live processed bigWig/BED tracks on GEO, ENA, MaizeGDB, or CyVerse).
4. **Immediate Local Same-Genotype W22 Covariate Asset (`GSE254486` MaizeCODE):** Live GEO audit uncovered **32 `W22 v2`-native paired-end ChIP-seq + Input GSMs** (`PRJNA1070661`, SuperSeries `GSE254496`) across **`endosperm`**, **`root tips`**, **`coleoptilar nodes`**, and **`immature ears`**. All **24 processed peak files** (`H3K27ac`, `H3K4me3` `narrowPeak.gz`; `H3K4me1` `broadPeak.gz`) return live **HTTP 200** and total only **`41.61 MB`** (plus 8 Input `.bw` files totaling `9.095 GB`). This is **broad chromatin-state covariate adjustment ONLY**, but it is the **only** same-genotype, `W22 v2`-aligned, immediately downloadable resource covering `GSE279993`'s **`Endosperm`** and **`Root`** tissues.
5. **W22 Leaf ATAC-seq (`PMC8496265` / `PRJNA709664`):** Two biological replicates of W22 3rd-leaf ATAC-seq (`2 x 51 bp`, `16.854 GB` raw FASTQ) with **ZERO** processed BED/bigWig tracks on GEO (`count = 0`) or Figshare (`10.25387/g3.14637411` holds only a `15,481 B` Excel workbook and `218,740 B` PDF). Broad leaf accessibility adjustment only (secondary single-rep backup: `PRJNA1174408` / `SRR31036488`, `2 x 150 bp`, `10.727 GB`).
6. **Severe Unclosed Tissue Gap:** Across all public GEO/ENA/SRA deposits, there are **ZERO W22 pollen** chromatin accessibility or MNase-seq datasets and **ZERO W22 endosperm or root MNase-seq** datasets. Per Astra §3, seedling leaf/shoot chromatin maps cannot anchor rotational geometry in pollen, root, or endosperm.
7. **Secondary Comparators (`B73` SAM-seq & Rice `GSE53027`):** `PRJEB69301` (`PMC11194078`) has **ZERO** live processed tracks (the published *NAR* Data Availability prints bioRxiv preprint DOI `10.1101/2023.11.15.567180` instead of a track repository; Zenodo `10.5281/zenodo.10925534` is only `397,101 B` of normalization code) and **`654.86 GB`** raw ONT B73 SAM-seq + **`476.10 GB`** naked gDNA (`1,130.96 GB` total) — intractable locally and strictly bounded to reciprocal, sequence-identical `B73 <-> W22` `DEV` intervals. Rice `GSE53027` (`PMC4031139`) has `240.77 MB` of live processed files on **obsolete `TIGR5`** (`120 bp` `NucleR` FFT peaks) and `17.997 GB` of `2 x 36 bp` paired-end reads across 6 lanes of a single biological replicate (`GSM1280538`); strictly a cross-species monocot comparator (useful for Rice MNU if remapped to `IRGSP-1.0`, never for W22 maize).

---

## 1. Master Inventory Matrix (Live API & HTTP Verification)

| Resource | Primary Accessions | Genotype & Tissue (`GSE279993` Match) | Layout & Verified Read Len | Reference Build / Processed Status | Raw Size (GB) / Processed Size | `<= 15 GB` Local? | Permitted Role (Astra §3) |
|---|---|---|---|---|---|---|---|
| **W22 DNS-seq (MNase)** *(Springer 2018)* | `SRP118121` / **`PRJNA407954`** *(NOT `PRJNA412120`)* | **W22** (`100%`), 9-day seedling shoots (`SAMN07664462`) -> **Leaf/Shoot only** *(misses Endosperm, Pollen, Root)* | `PAIRED`, `2 x 50 bp` (HTTP `206`), 2 Light + 2 Heavy | **No live processed tracks** (GEO `0`, ENA analyses `0`, MaizeGDB timeout/`403`, CyVerse `307`). Must align to `W22 v2`. | `56.768 GB` all 4 (`31.144 GB` Heavy; `25.624 GB` Light) | **NO** -> AWS EC2 Spot | Broad occupancy/DNS + **aggregate DEV leaf/shoot Stipulation-S1 midpoint profile** (NOT single-site dyads) |
| **W22 Leaf ATAC-seq** *(Noshay 2021, `PMC8496265`)* | `PRJNA709664` / `SRP310029` | **W22** (2 of 8 runs: `SAMN18236163/64`), 3rd leaf V2 seedling -> **Leaf only** *(misses Endosperm, Pollen, Root)* | `PAIRED`, `2 x 51 bp` (HTTP `206`), 2 bio reps | Paper used `W22 v2` + `B73 v4`; **no processed BED/bw** (GEO `0`; Figshare `g3.14637411` tables/PDF only). | `16.854 GB` (Rep1 `6.675`, Rep2 `10.178`) | **NO** (both reps) / Rep1 sequential | **Broad leaf accessibility covariate ONLY** (cannot locate dyads) |
| **MaizeCODE W22 ChIP-seq** *(2024)* | **`GSE254486`** / `PRJNA1070661` (`GSE254496`) | **W22** (`32` GSMs), **endosperm**, **root tips**, coleoptilar nodes, ears -> **Matches Endosperm & Root** *(misses Leaf, Pollen)* | `PAIRED` (2 bio reps/tissue; `H3K27ac`, `H3K4me3`, `H3K4me1`, `Input`) | **`W22 v2` native!** Live HTTP `200` on all 24 peak `.gz` + 8 Input `.bw` files on NCBI GEO FTP. | Processed: **`41.61 MB`** peaks; `9.095 GB` Input `.bw` | **YES** (peaks `< 42 MB`!) | **Broad active-chromatin covariate ONLY** (first immediate `W22 v2` Endosperm/Root track) |
| **214-Inbred Leaf ATAC** *(2024)* | `PRJNA1174408` / `SRP539299` (`SRR31036488`) | **W22** (`1` of 214 runs: `SAMN44340828`), 9-day seedling leaf -> **Leaf only** | `PAIRED`, `2 x 150 bp` (HTTP `206`), `n=1` rep | No GEO GSE (`0`); raw FASTQ only. | `10.727 GB` (`74.58M` pairs) | **YES** (raw FASTQ) | Broad leaf accessibility backup only (`n=1` replicate) |
| **F1 Hybrid MOA-seq** *(excluded)* | `GSE294039` / `PRJNA1101486` | `B73xW22` **F1 hybrid** leaf (6 of 150 GSMs) | MOA-seq TF footprints | GEO HTTP `200`, processed tarballs | N/A (excluded) | N/A | **EXCLUDED** — not homozygous W22 inbred; TF footprints != nucleosomes |
| **Low-Depth W22 Input/ChIP** *(excluded)* | `PRJNA384363` / `SRP105290` | **W22** CENH3 ChIP + MNase input (`SRR5466397/98`) | `SINGLE`, `~150.6 bp` | Raw FASTQ only | `1.107 GB` (`11.11M` input reads = `0.0052` reads/bp) | N/A | **EXCLUDED** — single-end and ultra-low depth |
| **B73 SAM-seq** *(Leduque 2024, `PMC11194078`)* | `PRJEB69301` (`ERP154248`) | **B73** (`B73_USA SMH2013`), 7-day 2nd leaf (cross-genotype!) | `SINGLE` ONT PromethION (`OXFORDNANOPORE_NATIVE`) | Paper cites `B73v4`; **zero processed tracks** (GEO `0`, ENA analyses `0`, NAR DOI is bioRxiv preprint `10.1101/2023.11.15.567180`, Zenodo `10925534` is code only). | **`654.86 GB`** B73 SAM-seq + **`476.10 GB`** gDNA (`1,130.96 GB` total) | **NO** (AWS GPU only) | **STRICTLY SECONDARY:** reciprocal sequence-identical `B73 <-> W22` `DEV` intervals ONLY; no liftover transfer |
| **Rice Nipponbare MNase** *(Wu 2014, `PMC4031139`)* | `GSE53027` / `PRJNA230696` / `SRP033533` | ***O. sativa* Nipponbare**, 2-wk seedling leaf (cross-species!) | Rep1 `SINGLE` `36 bp` (`2` runs); Rep2 `PAIRED` `2 x 36 bp` (`6` lanes of `GSM1280538`) | Processed GEO HTTP `200` on **obsolete `TIGR5`** (`120 bp` `NucleR` peaks + SE GFF). Remapping needed for `IRGSP-1.0`. | Processed: `240.77 MB` (`49.385 MB` each peak file); Raw PE: `17.997 GB` (`273.63M` pairs) | Processed **YES**; all 6 PE lanes **NO** (`~3.0 GB`/lane) | **Cross-species monocot comparator ONLY** (relevant to Rice MNU on `IRGSP-1.0`, never W22 maize) |

---

## 2. Detailed Primary Audit: Same-Genotype W22 Resources

### 2.1 W22 MNase / DNS-seq (`SRP118121` / True BioProject `PRJNA407954`, Springer et al. 2018)

- **Forensic BioProject Catch:** Querying ENA/NCBI for `PRJNA412120` returned 17 paired-end runs of *Burkholderia pseudomallei* (`"Loss of efflux-pump regulation decreases meropenem susceptibility in Burkholderia pseudomallei"`). All 4 runs of `SRP118121` live under **`PRJNA407954`** (`"DNS-seq in Zea mays W22"`, registered `2017/09/19`).
- **Complete Run Table (100% W22; zero B73/PH207 runs in `SRP118121`):**

| Run | Experiment | Library Name | SRA Strategy Tag | Layout & Verified Len | Read Pairs | Gzipped FASTQ (GB) | Live Range Probe |
|---|---|---|---|---|---:|---:|---|
| `SRR6051233` | `SRX3198100` | `Light Rep1` | `MNase-Seq` | `PAIRED`, `2 x 50 bp` | `139,416,524` | `11.831` | HTTP `206` (`50 bp`) |
| `SRR6051243` | `SRX3198101` | `Light Rep2` | `MNase-Seq` | `PAIRED`, `2 x 50 bp` | `162,523,197` | `13.793` | ENA verified |
| `SRR6051244` | `SRX3198102` | `Heavy Rep1` | `WGS` *(mistag; `size fractionation`)* | `PAIRED`, `2 x 50 bp` | `162,389,843` | `13.755` | HTTP `206` (`50 bp`) |
| `SRR6051245` | `SRX3198103` | `Heavy Rep2` | `WGS` *(mistag; `size fractionation`)* | `PAIRED`, `2 x 50 bp` | `204,217,055` | `17.389` | HTTP `206` (`50 bp`) |
| **Totals** | **4 runs** | **2 Light + 2 Heavy** | `nominal_length = 150 +/- 50` | **`2 x 50 bp`** | **Heavy: `366,606,898`** / **Light: `301,939,721`** | **`56.768 GB`** (`31.144 GB` Heavy) | All live on ENA |

- **Processed Track Probes:** GEO/GDS search for `SRP118121 OR PRJNA407954` returned `count = 0` (HTTP `200`). ENA `result=analysis` returned `0` files (HTTP `200`). MaizeGDB `download.maizegdb.org/Zm-W22-REFERENCE-NRGENE-2.0/` timed out (previously Cloudflare HTTP `522`), `jbrowse.maizegdb.org` returned HTTP `403`, and CyVerse WebDAV redirected HTTP `307` to `https://unblockme.cyverse.org/`. **Result:** raw alignment to `Zm-W22-REFERENCE-NRGENE-2.0` (`GCA_001644905.2`) on **AWS EC2 Spot** is mandatory.
- **Replicate & Tissue Caveat:** All 4 runs reference a single BioSample (`SAMN07664462`: `9-day-old shoots from Zea mays W22 seedlings`, `tissue: seedling above-ground tissue`, `geo_loc_name: USA: Tallahassee`). Rep1 vs Rep2 concordance must be checked empirically on `DEV` (`chr1,4,7,10`) before treating them as independent biological replicates. Tissue matches only `GSE279993` `Leaf` / `Primary Leaf` — **not** `Endosperm`, `Pollen`, or `Root`.
- **Can `SRP118121` Heavy Reads Yield a Dyad-Resolved W22 Reference on `DEV`?**
  - **Single-site bp-resolved dyad calling: NO.** `366,606,898` raw Heavy pairs across `2,121,413,640 bp` (`chr1–10`) equals only **`0.1728` raw fragments/bp** (`25.40` raw fragments per `147 bp` footprint). After maize repetitive-TE unique-mappability filtering (`2 x 50 bp`) and mononucleosome length filtering (`142–152 bp`), usable coverage drops to roughly `~6–10` fragments per nucleosome (`~0.04–0.07` midpoints/bp) — far too sparse for single-site rotational dyad calls. Moreover, `SRP118121` lacks a naked-DNA MNase control, so MNase's `A/T`-preferential exonucleolytic cleavage and end-nibbling jitter cannot be removed at individual sites.
  - **Broad occupancy / DNS & aggregate `DEV` leaf/shoot Stipulation-S1 metaplot: YES (on AWS).** Because the Heavy libraries are paired-end (`2 x 50 bp`, `nominal_length = 150`), aligning `SRR6051244` + `SRR6051245` to `W22 v2` and filtering strict mononucleosome fragments (`142–152 bp`) can yield (a) broad nucleosome occupancy and differential `Light - Heavy` (`DNS`) accessibility covariates and (b) an aggregate `DEV`-only fragment-midpoint metaplot (`Stipulation-S1` phasing plot) pooled across tens of thousands of `Leaf`/`Primary Leaf` *Mu* sites (with mandatory Rep1-vs-Rep2 split check and fragment-length sensitivity check).

### 2.2 W22 Seedling Leaf Accessibility (`PMC8496265` / `PRJNA709664`) & Other W22 Deposits

- **`PMC8496265` (Noshay et al. 2021, *G3*, `PRJNA709664` / `SRP310029`):**
  - 8 paired-end NextSeq 500 runs across B73, Mo17, Oh43, and W22; 2 biological replicates for W22 (`SAMN18236163` `WN1A` -> `SRR13920267`, `118,569,147` pairs, `6.675 GB`; `SAMN18236164` `WN2A` -> `SRR13920266`, `180,052,711` pairs, `10.178 GB`; total `16.854 GB`; live HTTP `206` verified `2 x 51 bp`).
  - Tissue: `3rd leaf` of `three leaf` (`13`-day / V2) seedlings. Matches `GSE279993` `Leaf` / `Primary Leaf` only.
  - Processed availability: GEO search `count = 0`; Figshare `10.25387/g3.14637411` (`article 14637411`, HTTP `200`) contains only `Noshay et al_supplemental tables.xlsx` (`15,481 B`) and `Noshay et al_SuppFigures.pdf` (`218,740 B`). **No processed ACR BED/bigWig files exist.**
  - Physical resolution: Paper called ACRs with `MACS2 --nomodel --extsize 147` followed by `50 bp` windows (`25 bp` step). Per Astra §3, **broad leaf accessibility covariate adjustment only** — cannot locate nucleosome dyads or represent pollen, root, or endosperm.
- **`GSE254486` (`PRJNA1070661`, MaizeCODE W22 ChIP-seq, SuperSeries `GSE254496`):**
  - **32 W22 paired-end GSMs** already mapped to **`W22 v2`** (`bowtie2 --end-to-end --maxins 1500`) across 4 tissues (`2` biological reps each): **`endosperm`**, **`root tips`**, **`coleoptilar nodes`**, and **`immature ears`**.
  - All **24 processed MACS2 peak files** (`H3K27ac`, `H3K4me3` `narrowPeak.gz`; `H3K4me1` `broadPeak.gz`) verified live HTTP `200`, totaling **`41.61 MB`** (immediately locally feasible!). All **8 Input `.bw` files** verified live HTTP `200`, totaling `9.095 GB`.
  - Physical resolution: Broad active-chromatin/regulatory covariate adjustment only (not dyad-resolved). Critically fills the **Endosperm** and **Root** broad-chromatin covariate gap for `GSE279993` on native `W22 v2`.
- **Other Public W22 Deposits:**
  - `PRJNA1174408` (`SRP539299`, `SRR31036488`): 1 paired-end `2 x 150 bp` (HTTP `206`) 9-day W22 seedling leaf ATAC-seq run (`74,577,454` pairs, `10.727 GB`, no GEO processed files). Single-replicate (`n=1`) broad leaf accessibility backup.
  - `GSE294039`: 6 `B73xW22` **F1 hybrid** leaf MOA-seq samples — excluded (non-inbred F1, TF footprint assay).
  - `PRJNA384363`: `SRR5466398` (`11,110,402` single-end MNase input reads = `0.0052` reads/bp) + `SRR5466397` (`1,316,995` ChIP reads) — excluded (single-end, ultra-low depth).

---

## 3. Secondary Cross-Genotype & Monocot Comparators (Strict Scope Check)

### 3.1 B73 Single-Molecule `SAM-seq` (`PRJEB69301` / `PMC11194078`, Leduque et al. 2024)

- **File Reality & Broken Data-Availability DOI:** ENA `PRJEB69301` contains 19 `OXFORDNANOPORE_NATIVE` `.tar.gz` archives (`6` *Arabidopsis* + `4` B73 7-day 2nd-leaf SAM-seq + `9` B73 EcoGII naked-gDNA runs) and **ZERO** FASTQ or ENA analysis files (`n_analyses = 0`, GEO `count = 0`). The 4 B73 SAM-seq runs (`ERR12814815`, `ERR12804490`, `ERR12814848`, `ERR12804561`; smallest run `ERR12804561` verified HTTP `200` at `31,259,498,189 B`) total **`654.86 GB`**, and the 9 naked-gDNA k-mer calibration runs total **`476.10 GB`** (`1,130.96 GB` total maize raw ONT).
- **Processed Track Verification:** The *NAR* paper's Data Availability statement cites `DOI:10.1101/2023.11.15.567180` for genome-wide tracks, which Crossref (`HTTP 200`) confirms is `type = posted-content` (the authors' own bioRxiv preprint, NOT a track deposit). Zenodo `10.5281/zenodo.10925534` (`record 10925535`, HTTP `200`) holds only `aedera/m6anormalization-release.zip` (`397,101 B` of Python scripts).
- **Astra Scope Boundary:** Intractable without multi-TB AWS GPU basecalling, and even if processed, **strictly permissible ONLY on reciprocal, sequence-identical `B73 <-> W22` `DEV` intervals (`chr1,4,7,10`)**; genotype-specific chromatin/TE features cannot be transferred to W22 by coordinate liftover. **Recommendation: DO NOT STAGE for Stage-1 maize.**

### 3.2 Rice Nipponbare MNase-seq (`GSE53027` / `PRJNA230696` / `SRP033533`, Wu et al. 2014, `PMC4031139`)

- **Processed GEO Files (Live HTTP `200` & `206`, `240.77 MB` total — Obsolete `TIGR5` Build):**
  - `GSE53027_Nuc.pos.bed.peak.txt.gz` (`49.385 MB`) & `GSE53027_all_peaks.bed.txt.gz` (`49.385 MB`): `120 bp` `NucleR` FFT-smoothed intervals (`chr01 28 148 nucl1 ...`) called on **`TIGR5` (MSU5)** from paired-end fragments `<= 200 bp` trimmed to the middle `40 bp`.
  - `GSE53027_MNase-seq.single.end.gff.gz` (`142.001 MB`): `36 bp` single-end read coordinates on **`TIGR5`**.
- **Raw ENA Runs (`SRP033533`):** Rep 1 (`GSM1280536` + `GSM1280537`, 2 SE runs `36 bp`, `38,067,622` reads, `1.150 GB`); Rep 2 (`GSM1280538`, 6 PE lanes `SRR1043692–SRR1043697`, verified HTTP `206` `2 x 36 bp`, `273,628,941` pairs, **`17.997 GB`** total, `~2.93–3.05 GB`/lane).
- **Scope Boundary:** Cross-species monocot comparator only (cannot anchor W22 maize). If Rice MNU (`MiRiQ`) advances on `IRGSP-1.0` (MSU7), do **not** use the obsolete `TIGR5` GEO files; remap paired-end Rep 2 lanes directly to `IRGSP-1.0` (noting all 6 PE lanes derive from one biological replicate `GSM1280538`).

---

## 4. Actionable Recommendation for Exp A (`Maize Mu`) Stage-1 Bridge

1. **Immediate Local Broad-Chromatin Covariates (`< 45 MB`, `0` alignment):** Use **`GSE254486`** (`24` live `W22 v2` peak files, `41.61 MB` total) for `DEV`-only broad chromatin-state covariate adjustment in **`Endosperm`** and **`Root`** (plus coleoptilar nodes / ears).
2. **Deferred AWS Stage (ONLY if blinded `DEV` attrition + joint-power gates clear!):** Stage **`SRP118121` (`PRJNA407954`)** (`31.144 GB` Heavy-only or `56.768 GB` full DNS-seq) and **`PRJNA709664`** (`16.854 GB` W22 3rd-leaf ATAC-seq) on an AWS EC2 Spot box, align directly to `W22 v2` (`GCA_001644905.2`), and restrict outputs to `DEV` (`chr1,4,7,10`) for (a) leaf accessibility / DNS covariate adjustment and (b) a `Leaf`/`Primary Leaf`-only aggregate `Stipulation-S1` midpoint check (explicitly flagged as non-single-site and non-pollen/root/endosperm).
3. **Do NOT stage** `PRJEB69301` (`1.13 TB` raw ONT B73 SAM-seq with zero processed tracks), `GSE294039` (F1 hybrid), or `PRJNA384363` (ultra-low-depth SE).
