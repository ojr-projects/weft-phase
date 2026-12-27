# Dataset Search: Direct Test of Methylation-Driven Rotational CpG Mutation

> **Scope:** Literature and public data inventory only (no analysis executed, no large downloads, no outcome/phase previews, no changes to Pillar 2's frozen rule). Sealed splits (`VAL_DEV`, `VAULT_FINAL`, human `chr18`/`chr20`, *Conringia*/*Iljinskaea*) remain closed.
>
> **Proposed test:** Do inherited `CpG → TpG/CpA` mutations at germline-**methylated** CpGs follow the `~10.3 bp` rotational setting of DNA on the nucleosome more strongly than those at germline-**unmethylated** CpGs, using **measured base-resolution chemical nucleosome maps** in human or mouse?

---

## Verdict

**Feasible with conditions** — and **not feasible** using human de novo trio cohorts, duplex sperm sequencing, or any mouse mutation cohort alone.

Three verified constraints govern feasibility:

1. **The limiting number (Q3) eliminates every de novo cohort.** Unmethylated sperm CpGs outside CpG islands (CGIs), promoters, and repeats represent a small minority of CpGs and mutate ~8–15× slower than methylated CpGs. Even the largest managed-access human trio cohort (10,557 Genomics England trios) yields only **~38–417** expected unmethylated non-CGI/non-promoter CpG transitions inside chemical dyads—roughly 1–2 orders of magnitude below our `v0.7` power requirement (`N ≥ 10k–50k` in-window events for 2–5% rotational amplitude).
2. **No germ-cell base-resolution chemical nucleosome map exists (Q4).** Only two mammalian genome-wide chemical cleavage (`H4S47C`) maps exist in public archives: mouse mESCs (`GSE82127`) and human HeLa S3 (`GSE296340` / `GSE264401`). Both come from the **same laboratory** (Ji-Ping Wang & Xiaozhong Wang, Northwestern University), both are somatic/ESC proxies rather than germ cells, and both have already been used in this repository (`GSE296340` across all three human chromosome splits).
3. **Only `gnomAD v4.1` genomes clear the event-count floor** (~34k–672k rare unmethylated non-CGI/non-promoter CpG transitions genome-wide; ~12k–235k in chemical dyads), and doing so forces three heavy conditions: (a) explicit modeling of differential saturation/recurrence, (b) strict control for regulatory/chromatin/selection confounding of unmethylated non-CGI CpGs, and (c) transparent labeling of the reused somatic chemical map.

---

## Recommended Combination (Discovery + Unseen Confirmation)

- **Species:** Human (`GRCh38`).
- **Germline methylation (primary):** [Molaro et al. (2011) `GSE30340`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30340) ([`PMC3205962`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3205962/)) — open human sperm WGBS (2 donors, `16×` autosomal average, `96%` of `28M` CpGs, `hg18`→`hg38` liftOver). *Secondary cross-check:* [Okae et al. (2014) `JGAS00000000006`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4263407/) human sperm PBAT WGBS (3 donors, `24.5×`, `hg19`→`hg38`; portal download terms `UNVERIFIED`) or open ENCODE bulk adult testis WGBS (`ENCFF638QVP`, `ENCFF715DMX`; bulk somatic+germ caveat).
- **Nucleosome map:** [Li et al. (2026) `GSE296340`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296340) ([`PMC13144420`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13144420/)) — HeLa S3 interphase `H4S47C` chemical cleavage map (`GRCh38`, `-1 bp` symmetry-corrected; the sole human chemical map; previously used in unrelated tracks on `DEV`/`VAL_DEV`/`VAULT_FINAL`, never crossed with sperm methylation or `gnomAD`).
- **Mutations — Discovery (`DEV`):** [`gnomAD v4.1` genomes](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) (`76,215` WGS, `GRCh38`, open aggregate VCFs) **excluding the overlapping `HGDP + 1000G` subset**, restricted to the 11 `DEV` autosomes (`chr1,3,5,7,9,11,13,15,17,19,22`), modeled with a **saturation/recurrence-aware rate framework** (or downsampled allele number) rather than raw binary presence or singleton counts.
- **Mutations — Unseen confirmation** (keeping `chr18` and `chr20` permanently closed):
  1. *Primary interaction (`methylated vs. unmethylated × rotational phase`):* `gnomAD v4.1` non-`HGDP+1kGP` genomes on a newly locked, untouched subset of non-`DEV` chromosomes excluding `chr18`/`chr20` (`chr2,4,6,8,10,12,14,16,21`). Under `ROTATIONAL_ORIGIN_PLAN.md` §5, this qualifies as **unseen-cohort-overall** but only **within-cohort chromosome-split confirmation on a reused somatic chemical map** (no independent human chemical map exists).
  2. *Ancillary methylated-only de novo check (zero saturation/selection bias):* Unseen [Halldorsson et al. (2019) deCODE](https://pubmed.ncbi.nlm.nih.gov/30679340/) (`200,435` DNMs; open Science supplement via browser) to confirm the methylated-CpG rotational slope on true transmitted DNMs (underpowered for the unmethylated arm).

---

## Q1. Whole-Genome, Base-Resolution Germline Methylation Datasets

| Species & Cell Type | Accession & Ref | Assay | Build | Coverage & CpGs | Per-CpG File & Size | Access Terms | Separates 5mC vs 5hmC? |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Human sperm (2 donors; + chimp) | [`GSE30340`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30340) · Molaro 2011 ([`PMC3205962`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3205962/)) | WGBS | `hg18` | `16×` autosomal; `96%` of `28M` CpGs (`~70%` meth: `72%`, `67%`) | Yes: meth `203M`, cov `179M`, HMR `1.1M` `.bedgraph.gz` | Open (GEO) | **No** |
| Human GV/MI oocytes & sperm (3 donors) | `JGAS00000000006` · Okae 2014 ([`PMC4263407`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4263407/)) | PBAT WGBS | `hg19` | Oocyte `7.0×` (`87.5%` ≥1×); Sperm `24.5×` (`94.9%` ≥1×, `88.2%` ≥5×) | `UNVERIFIED` (per-CpG file/size) | JGA (`UNVERIFIED` portal gate; paper states unrestricted) | **No** |
| Human PGCs (4W–19W; 364 GSMs) | [`GSE63818`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63818) · Guo 2015 ([`PMID 26046443`](https://pubmed.ncbi.nlm.nih.gov/26046443/)) | Bulk WGBS/PBAT + `TA-PBAT` (`GSM1677836`) | `hg19` | `UNVERIFIED` mean depth (globally demethylated at 10–11W) | Yes: `~2.2–4.2 GB`/file `.bed.gz` | Open (GEO) | **No** (PBAT); `TA-PBAT` details `UNVERIFIED` |
| Human gametes/embryos (673 GSMs incl. MII oocytes) | [`GSE81233`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81233) · Zhu 2018 ([`PMID 29255258`](https://pubmed.ncbi.nlm.nih.gov/29255258/)) | scBS-seq | `UNVERIFIED` | `UNVERIFIED` merged depth | Yes: `~202–372 MB`/cell `.Cmet.bed.gz` (`434.8 GB` tar) | Open (GEO) | **No** |
| Human prospermatogonia & adult SSC | `JGAS000887` / `JGAS000888` · Kojima 2026 ([`PMC13237064`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13237064/)) | scBS-seq | `UNVERIFIED` | `UNVERIFIED` | `UNVERIFIED` | Controlled (NBDC Human DB) | **No** |
| Human bulk adult testis (37 & 54 yr) | ENCODE `ENCFF638QVP`, `ENCFF715DMX` (cited in [`PMC12611766`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12611766/)) | WGBS | `UNVERIFIED` (API 405) | `UNVERIFIED` (API 405) | `UNVERIFIED` (API 405) | Open (ENCODE) | **No** |
| Mouse sperm & oocyte (13 GSMs) | [`GSE56697`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56697) · Wang 2014 ([`PMC4096154`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4096154/)) | MethylC-Seq (+ TAB/fCAB in 2-cell only) | `mm10` | `16×`/strand (`~32×` total; `~90%` CpGs) | Yes: sperm `184 MB`, oocyte `180 MB` `.bed.gz` (`3.02 GB` tar) | Open (GEO) | **No** in gametes (TAB-seq is 2-cell only) |
| Mouse AGSC (`Thy1+`/`Kit+`), SC, ST, sperm | [`GSE49623`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49623) (SuperSeries `GSE49624`) · Hammoud 2014 ([`PMID 24835570`](https://pubmed.ncbi.nlm.nih.gov/24835570/)) | WGBS | `mm9` | `UNVERIFIED` mean depth | Yes: `35–50 MB` `.useq.gz`/stage | Open (GEO) | **No** in `GSE49623` (`GSE49624` 5hmC assay type `UNVERIFIED`) |
| Mouse P0.5 PSG & P7.5 `Kit-`/`Kit+` SG | `DRA002477` / `DRA002402` · Kubo 2015 ([`PMC4546090`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4546090/)) | PBAT WGBS + **TrueMethyl `oxBS-seq`** (P0.5 PSG) | `mm10` | `>15.5×`/strand (`>31×` total, `94.3–94.4%` CG); oxBS depth `UNVERIFIED` | Raw reads in DDBJ; processed per-CpG `UNVERIFIED` | Open (DDBJ) | **Yes (P0.5 PSG via oxBS-seq)**; No for P7.5 PBAT |
| Mouse GV oocyte & sperm | `DRA000484` · Kobayashi 2012 ([`PMC3252278`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3252278/)) | MethylC-seq / WBA-seq | `UNVERIFIED` | Oocyte `18.8×` (`40.0%` CG meth); Sperm `12.5×` (`89.4%` CG meth) | Raw reads in DDBJ; processed per-CpG `UNVERIFIED` | Open (DDBJ) | **No** |
| Mouse NGO & GVO oocytes (+ `Dnmt` KOs) | `DRA000570` · Shirane 2013 ([`PMC3630097`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3630097/)) | PBAT WGBS | `UNVERIFIED` | GVO `6.8×`/strand (`86.1%` CG ≥1×) | Raw reads in DDBJ; processed per-CpG `UNVERIFIED` | Open (DDBJ) | **No** |
| Mouse PGCs (E10.5–E12.5; 69 GSMs) | [`GSE76973`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76973) · Hill 2018 ([`PMC5856367`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5856367/)) | WGBS + **Aba-Seq** (5hmC) | `mm9` | `UNVERIFIED` mean depth (demethylating PGCs) | Yes: `17–35 MB` `.bismark.cov.txt.gz`/sample | Open (GEO) | **Yes (Aba-Seq 5hmC in PGCs)** |
| Mouse PGCs (E6.5–E16.5) | `ERP001953` · Seisenberger 2012 ([`PMC3533687`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3533687/)) | BS-Seq | `UNVERIFIED` | `UNVERIFIED` | Raw reads in ENA; processed per-CpG `UNVERIFIED` | Open (ENA) | **No** |

*Excluded (non-whole-genome):* [`GSE49828`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49828) (Guo 2014, [`PMID 25079557`](https://pubmed.ncbi.nlm.nih.gov/25079557/)) contains **only RRBS/scRRBS** for human MII oocytes and sperm (its WGBS files cover ICM and liver only).

---

## Q2. Usable Germline & Rare-Variant Mutation Sources

| Cohort & Ref / Accession | Type & Sample Size | Total Mutations | `CpG→TpG/CpA` (Reported or Est.) | Callable Territory Published? | Access Terms | Cohort Overlap |
| --- | --- | --- | --- | --- | --- | --- |
| **CEPH/Utah 3-gen** · Sasani 2019 ([`PMC6759356`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6759356/), [GitHub](https://github.com/quinlan-lab/ceph-dnm-manuscript)) | 33 families (603 seq.; 70 2nd-gen + 3rd-gen) | `4,671` (2nd) + `22,644` non-shared (3rd) = `27,315` (+`288` mosaic) | `UNVERIFIED` exact (est. `~4.6k` at 17%) | `UNVERIFIED` per-site mask (per-child fraction used in paper) | Open (GitHub TSVs, `~3.8 MB`) | Independent (partially in `denovo-db`?) |
| **deCODE 2017** · Jónsson 2017 ([`PMID 28959963`](https://pubmed.ncbi.nlm.nih.gov/28959963/)) | 1,548 Icelandic trios (35×) | `108,778` DNMs (incl. indels) | `UNVERIFIED` exact (est. `~18.5k` at 17%) | `UNVERIFIED` | Open supplement (superseded by 2019) | **Subset of deCODE 2019** |
| **deCODE 2019** · Halldorsson 2019 ([`PMID 30679340`](https://pubmed.ncbi.nlm.nih.gov/30679340/)) | 2,976 Icelandic trios | `200,435` DNMs | `UNVERIFIED` exact (est. `~34.1k` at 17%) | `UNVERIFIED` per-site mask | Open Science supp. (browser req.; 403 headless) | Supersedes Jónsson 2017; included in `Li & Luscombe 2020` |
| **SSC** · An 2018 ([`PMC6432922`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6432922/)) | 1,902 ASD quartets (7,608 seq., 35.5×) | `255,106` DNMs | `UNVERIFIED` exact (est. `~43.4k` at 17%) | `UNVERIFIED` | Controlled (SFARIbase; **autism/NDD research only**) | Included in `denovo-db` v1.6+ SSC files |
| **TOPMed** · Kessler 2020 ([`PMC7007577`](https://pmc.ncbi.nlm.nih.gov/articles/PMC7007577/)) | 1,465 diverse trios (`1,449` post-QC) | `93,325` (`93,099` spectrum subset) | `UNVERIFIED` exact (`43.31%` all `C>T`; est. `~15.8k` CpG) | `DP≥10, Q≥30` autosomal bases defined; mask file `UNVERIFIED` | Controlled (dbGaP) | Amish, BAGS, CFS, etc. |
| **Genomics England 100kGP** · Garcia-Salinas 2025 ([`PMC12081642`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081642/)) | up to `10,557` trios (rare disease) | `688,948` dnSNVs | `UNVERIFIED` exact (est. `~117.1k` at 17%) | `UNVERIFIED` | Managed TRE (GEL Research Environment) | Distinct UK cohort |
| **Jiangsu Birth Cohort** · Qin 2026 ([`PMC13668677`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668677/)) | `7,851` families (`24,030` WGS) | `390,924` dnSNVs (`39,330` EPZM + `351,594` germline) | `UNVERIFIED` exact (est. `~66.5k` at 17%) | Consensus GIAB+`GQ≥20,DP≥10` (`87.2%`); mask file `UNVERIFIED` | Controlled (GVM `GVM001081`, DAC email) | Distinct Chinese cohort |
| **`denovo-db` v1.6.1** · Turner 2017 ([`PMC5210614`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5210614/), [portal](https://denovo-db.gs.washington.edu/denovo-db/index.jsp)) | Aggregated WES + WGS literature compendium | `~420k` total (WGS-only `UNVERIFIED`; `36.6k` used in Entry 3) | `UNVERIFIED` | No (heterogeneous studies) | Open non-SSC TSV/VCF; **SSC restricted to ASD** | **Overlaps SSC & published trios** |
| **NanoSeq Bulk Sperm** · Neville 2025 ([`PMC12611766`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12611766/)) | 81 semen samples (57 donors, TwinsUK) | **`6,653` SNVs** | `UNVERIFIED` exact (est. `~1.1k` at 17%) | Yes (per-base duplex coverage in `dNdScv`/methods) | Controlled EGA (`EGAD00001015590`/`592`); non-TwinsUK GitHub | TwinsUK; somatic-free pre-transmission window |
| **`gnomAD` v3.1.2 / v4.1 Genomes** · Chen 2024 ([`PMC11629659`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11629659/), [v4.1](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/)) | `76,156` (v3.1.2) / `76,215` (v4.1) WGS (`GRCh38`) | `644,267,978` short nuclear variants (v3.1.2; v4.1 SNV/singleton `UNVERIFIED`) | `UNVERIFIED` exact (millions; saturated at mCpG) | Coverage & 1 kb Gnocchi windows (`2.69M` windows) published | Open (aggregate VCF/HT) | **Contains `HGDP + 1000G` subset** (must subtract!) |
| **1000G NYGC 30×** · Byrska-Bishop 2022 ([`PMC9439720`](https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/)) | `3,202` WGS (602 trios, `GRCh38`) | `117,175,809` small-variant loci (`125.5M` alt alleles) | `UNVERIFIED` exact | Standard 1kGP masks | Open (no restrictions) | **Subset of `gnomAD` v3/v4**; **exposed in repo** |
| **BRIDGES ERVs** · Carlson 2018 ([`PMC6138700`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6138700/)) | `3,560` EUR WGS (9.6×) | `35,574,417` autosomal singletons | `UNVERIFIED` exact | `UNVERIFIED` | `UNVERIFIED` | Distinct cohort (9.6× lowers singleton sensitivity) |
| **Mouse BXD RILs** · Sasani 2022 ([`PMC9272728`](https://pmc.ncbi.nlm.nih.gov/articles/PMC9272728/), `PRJEB45429`) | 94 inbred mouse lines (≥20 gen) | `63,914` singleton SNVs (`mm10`) | `14.2%` `SBS1` (`~9,076` CpG transitions) | Repeat/segdup filters documented ([GitHub](https://github.com/tomsasani/bxd_mutator_manuscript)) | Open (ENA + GitHub/Zenodo) | Independent mouse panel (`Mutyh` C>A QTL) |
| **Mouse Pedigrees** · Lindsay 2019 ([`PMC6731245`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6731245/), `PRJEB1407`/`14877`) | 6 pedigrees (40 offspring) | `746` autosomal SNVs (+7 MNVs) | `UNVERIFIED` exact | Depth mask method described | Open (ENA + Supp. Data 1) | Independent mouse panel |
| **Mouse MA Lines** · Uchimura 2015 ([`PMC4509997`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509997/)) & 2022 ([`PMC9104692`](https://pmc.ncbi.nlm.nih.gov/articles/PMC9104692/), `DRA012698`) | 2 WT + 2 `Pold1` mutator MA lines; 5 mice (100×/900×) | `~370` WT candidate SNVs (`64` validated subset); 2022 mosaic tree | Total CpG rate `16.8×` non-CpG (2015); `46%` `C>T` (2022) | `UNVERIFIED` | Open (DRA + Supp. Data) | Independent C57BL/6 lines |
| **Mouse Quartet** · Milholland 2017 ([`PMC5436103`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5436103/)) | 1 C57BL/6 quartet + ref. 15 | Tiny (<100s; exact `UNVERIFIED`) | `UNVERIFIED` | `UNVERIFIED` | Supp. Tables | Reuses prior mouse data |

---

## Q3. The Limiting Number (Arithmetic & Assumptions)

**Verified anchors:** Human genome has `~28M` CpGs (`56M` cytosines), of which `~70%` are methylated in human sperm (`GSE30340`; Molaro 2011), leaving `~20–30%` (`~5.6–8.4M`) unmethylated/hypomethylated overall. Most promoter HMRs overlap CGIs and H3K4me3 (`91%` of `25.8k` H3K4me3 promoters in sperm; Molaro 2011), and low-CpG-density (`<1%`) HMRs lie almost exclusively in repeats (Molaro 2011). Methylated CpGs mutate to T at `u_m = 1.17 × 10⁻⁷` per cytosine per generation (Agarwal & Przeworski 2021, [`PMC8683084`](https://pmc.ncbi.nlm.nih.gov/articles/PMC8683084/)). Exact `hg38` post-mask unmethylated non-CGI/non-promoter sperm CpG count `N_u` is **`UNVERIFIED`** pending computation; we bracket it explicitly:

- **Assumed `N_u` (fraction `f_u` of `28M` CpGs outside CGIs, promoters, and repeats):** Low `1%` (`280k` CpGs / `560k` cytosines) · Mid `3%` (`840k` / `1.68M`) · High `6%` (`1.68M` / `3.36M`).
- **Assumed unmethylated rate `u_u` (ratio `r = u_m / u_u`):** Low `0.8 × 10⁻⁸` (`r ≈ 15`) · Mid `1.1 × 10⁻⁸` (`r ≈ 11`) · High `1.5 × 10⁻⁸` (`r ≈ 8`).
- **Share of all `CpG→TpG/CpA` mutations falling in `N_u`:** `p_u = f_u / (0.30 + r × 0.70)` = **`0.093%` (Low) · `0.375%` (Mid) · `1.02%` (High)**. *(Cross-check per diploid trio: `4 × N_u × u_u` = `0.0090 / 0.037 / 0.101` muts/trio vs `~10` CpG transitions/trio.)*
- **Chemical-dyad overlap factor:** `~35%` (midpoint of `~25–50%` whole-147bp-valid `GSE296340` retention in `LAB_NOTEBOOK.md`).
- **Mouse BXD:** Mouse sperm is `89.4%` methylated (Kobayashi 2012, [`PMC3252278`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3252278/)); with `f_u ∈ {0.5%, 1.5%, 3%}` and `r ∈ {15, 11, 8}`, `p_u = f_u / (0.106 + r × 0.894) ≈ 0.037% / 0.15% / 0.41%` of `9,076` `SBS1` mutations.
- **Population rare-variant assumption:** `gnomAD v4.1` rare variants (`AF < 10⁻⁴` / `AC ≤ 5`, approximate genealogy length `L ≈ 8–15M` gen; `UNVERIFIED` exact value for 76,215 WGS) yield `1 − exp(−u_u L) ≈ 6% / 12% / 20%` polymorphic cytosines in `N_u`. `1000G` singletons assume `1% / 2% / 3%` of `N_u` cytosines.

| Mutation Source | Est. Total `CpG→TpG/CpA` | Genome-Wide Unmeth. Non-CGI (Low / Mid / High) | Inside Chemical Dyads (~35%) (Low / Mid / High) |
| --- | --- | --- | --- |
| NanoSeq bulk sperm (`6,653` SNVs) | `~1,130` (17% est.) | `~1 / ~4 / ~12` | `<1 / ~1 / ~4` |
| CEPH 3-gen (`27,315` DNMs) | `~4,644` (17% est.) | `~4 / ~17 / ~47` | `~1 / ~6 / ~16` |
| deCODE 2019 (`200,435` DNMs) | `~34,074` (17% est.) | `~32 / ~128 / ~347` | `~11 / ~45 / ~122` |
| SSC quartets (`255,106` DNMs) | `~43,368` (17% est.) | `~40 / ~163 / ~441` | `~14 / ~57 / ~154` |
| Qin 2026 JBC (`390,924` dnSNVs) | `~66,457` (17% est.) | `~62 / ~249 / ~676` | `~22 / ~87 / ~237` |
| Genomics England (`688,948` DNMs) | `~117,121` (17% est.) | `~108 / ~439 / ~1,191` | `~38 / ~154 / ~417` |
| Mouse BXD (`63,914` SNVs) | `~9,076` (`14.2%` `SBS1`) | `~3 / ~14 / ~37` | `~1 / ~5 / ~13` |
| 1000G NYGC 30× singletons | — (rate-based) | `~5.6k / ~33.6k / ~100.8k` | `~2.0k / ~11.8k / ~35.3k` |
| **`gnomAD v4.1` rare (`AF<10⁻⁴`)** | — (rate-based) | **`~34k / ~202k / ~672k`** | **`~12k / ~71k / ~235k`** |

**Conclusion:** Every de novo and mouse dataset fails power by 1–2 orders of magnitude for the unmethylated-vs-methylated interaction. **Only `gnomAD v4.1` clears the limiting number.**

---

## Q4. Base-Resolution Chemical Nucleosome Maps (Human & Mouse)

**No base-resolution chemical-cleavage nucleosome map exists for human or mouse germ cells** (spermatogonia, oocytes, or sperm). Mature sperm replaces most histones with protamines, retaining histones preferentially at unmethylated H3K4me3-marked promoter HMRs (Molaro 2011), so somatic/ESC chemical maps serve only as imperfect proxies for spermatogonial/oocyte chromatin.

| Species & Cell Type | Accession & Ref | Lab / Independence | Build & Size | Repo Exposure |
| --- | --- | --- | --- | --- |
| *M. musculus* mESC (A12, `H4S47C`) | [`GSE82127`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE82127) · Voong 2016 ([`PMC5135608`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5135608/)) | Ji-Ping Wang & Xiaozhong Wang (Northwestern Univ.) | `mm9`; `Chemical_NCPscore.txt.gz` `3.86 GB` (`20.1 GB` tar) | **Used heavily on mouse `DEV`** (10 autosomes) |
| *H. sapiens* HeLa S3 clone 2 interphase & metaphase (`H4S47C`) | [`GSE296340`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296340) (companion `GSE264401`, `PRJNA1102344`) · Li 2026 ([`PMC13144420`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13144420/)) | **Same lab** — Ji-Ping Wang & Xiaozhong Wang (Northwestern Univ.) | `GRCh38.p13`; `Occu-center.bw` `~14.0–14.2 GB`/rep (`57.3 GB` tar) | **Used on ALL 3 human splits** (`DEV`, `VAL_DEV`, `VAULT_FINAL`, `-1 bp` shifted) |

*Checked and excluded:* Kato et al. (2026, *Genome Res.*, [`PMID 42833892`](https://pubmed.ncbi.nlm.nih.gov/42833892/), `H2A-A122C`) is **budding yeast**, not mammalian.

---

## Q5. Novelty Landscape

- **Pich et al. (2018), *Cell* ([`PMID 30388444`](https://pubmed.ncbi.nlm.nih.gov/30388444/)):** Established 10 bp mutation periodicity tracking minor-groove orientation around nucleosomes across tumors and human/*Arabidopsis* germline variation (full text paywalled; CpG methylation stratification `UNVERIFIED`).
- **Li & Luscombe (2020), *Nat. Commun.* ([`PMC7070026`](https://pmc.ncbi.nlm.nih.gov/articles/PMC7070026/)):** Combined `>300k` human DNMs with MNase strong nucleosomes; translational stability elevates A/T and non-CpG C/G rates (~30% raw) but **not** `CpG>TpG` after covariate adjustment.
- **Prendergast & Semple (2011), *Genome Res.* ([`PMC3205563`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3205563/)):** Showed positive and negative selection acting on human substitutions to maintain nucleosome positioning (no chemical dyads or methylation split).
- **Tolstorukov et al. (2011), *NSMB* ([`PMC3188321`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3188321/)):** Mapped human SNPs and indels across MNase nucleosome occupancy, linking chromatin structure to sequence variability.
- **Sasaki et al. (2009), *Science* ([`PMC2757552`](https://pmc.ncbi.nlm.nih.gov/articles/PMC2757552/)):** Reported ~200 bp periodicity in medaka germline divergence/indels downstream of TSSs relative to blastula nucleosome cores.
- **Brown et al. (2018), *PLoS Genet.* ([`PMC6287878`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6287878/)) & Song et al. (2011), *JBC* ([`PMC3057863`](https://pmc.ncbi.nlm.nih.gov/articles/PMC3057863/)):** Showed ~10 bp UV mutation oscillation in melanoma (outward-facing peaks) and rotational modulation of 5mC deamination specifically **within UV-induced CPDs** (not spontaneous germline 5mC deamination).
- **Hinz et al. (2010), *PNAS* ([`PMC2842065`](https://pmc.ncbi.nlm.nih.gov/articles/PMC2842065/)) & Cole et al. (2010), *JBC* ([`PMC2807341`](https://pmc.ncbi.nlm.nih.gov/articles/PMC2807341/)):** In vitro NCP biochemistry showing UDG uracil excision depends sharply on rotational orientation (`U-Out` vs `U-In`).
- **Sutton et al. (2024), *DNA Repair* ([`PMC11611610`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11611610/)) & Ferrara et al. (2025), *Biochemistry* ([`PMC13674524`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13674524/)):** Screened BER enzymes across 27 NCP positions and demonstrated that **thymine DNA glycosylase (TDG)**—which maintains CpGs and excises deaminated intermediates—combines sequence context with nucleosome rotational preference in vitro.
- **Gao et al. (2019), *PNAS* ([`PMC6511033`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511033/)), Agarwal & Przeworski (2021), *eLife* ([`PMC8683084`](https://pmc.ncbi.nlm.nih.gov/articles/PMC8683084/)), & Carlson et al. (2018), *Nat. Commun.* ([`PMC6138700`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6138700/)):** Quantified methylation-driven germline `CpG>TpG` mutability, exonic mCpG saturation (`u_m = 1.17 × 10⁻⁷`), and 7-mer/epigenomic ERV heterogeneity without measuring base-resolution ~10.3 bp rotational phase.

**What would still be new:** Demonstrating an in vivo germline **methylated-vs-unmethylated `CpG × ~10.3 bp` rotational phase interaction** on base-resolution chemical dyads outside CGIs/promoters—directly linking biochemical 5mC-deamination and TDG/BER rotational mechanics to inherited human variation above sequence context alone.

---

## Q6. Repository Exposure Audit

Checked against `LAB_NOTEBOOK.md`, `docs/audit/AUDIT_LOG.md`, `results/origin_stage0_exposure_audit.json`, and `docs/ROTATIONAL_ORIGIN_PLAN.md` §5:

- **Previously examined (cannot serve as fresh confirmation by relabeling chromosomes per Plan §5):**
  - `1000G NYGC 30×`: `chr19`, `chr22` (`DEV`); `chr18` (`VAL_DEV`, spent); `chr20` (`VAULT_FINAL`, spent) — both `chr18`/`chr20` hard-blocked.
  - `CEPH`: 11 `DEV` autosomes examined (`LAB_NOTEBOOK.md` Entry 3, `N=1,185` pat / `274` mat) and staged in Stage 0 (`third_gen = 12,097`).
  - `denovo-db` WGS: examined on `DEV` (`LAB_NOTEBOOK.md` Entry 3, `N=36.6k`, `A1 MC z=2.0, p=0.023`).
  - `GSE82127` (mouse mESC chemical map): 10 mouse `DEV` autosomes used heavily for training/calibration.
  - `GSE296340` (human HeLa S3 chemical map): used across **all three** human splits (`DEV`, `VAL_DEV`, `VAULT_FINAL`) in prior non-methylation tracks.
- **Unexamined (0 analysis hits in `AUDIT_LOG.md`):**
  - `gnomAD v3.1.2 / v4.1`, `TOPMed` (`Kessler 2020`), `BRIDGES` (`Carlson 2018`), `SSC` (`An 2018` directly; verify `denovo-db` file did not include SSC rows), and **all mouse mutation cohorts** (`BXD`, `Lindsay 2019`, `Uchimura 2015/2022`, `Milholland 2017`): 0 hits.
  - `deCODE` (`Halldorsson 2019`), `GEL` (`Garcia-Salinas 2025`), `NanoSeq sperm` (`Neville 2025`), `Qin 2026`: listed only in `origin_stage0_exposure_audit.json` access inventory; never downloaded or analyzed.

---

## Top Three Problems Most Likely to Sink the Test

1. **Regulatory, chromatin-state, and purifying-selection confounding of unmethylated non-CGI sperm CpGs.** Non-CGI/non-promoter unmethylated sperm CpGs are not neutral bulk DNA—they concentrate in active enhancers, TF/CTCF binding sites, and regulatory HMRs with systematically different nucleosome occupancy, DNA bending/accessibility, and purifying selection than methylated intergenic CpGs.
2. **Differential mutation saturation and recurrence in `gnomAD v4.1`.** Methylated CpGs mutate ~8–15× faster and are heavily saturated across `76k` genomes (recurrent mutations deplete `AC=1` singletons and compress binary polymorphism rates), whereas unmethylated CpGs remain unsaturated. Any naive comparison of rotational amplitude between the two classes will be severely biased without a coalescent/Poisson recurrence model or allele-number downsampling.
3. **Somatic proxy nucleosome map (`HeLa S3`), protamine replacement, and zero independent map replication.** No germ-cell chemical map exists; mature sperm replaces most histones with protamines; and `GSE296340` has already been used across every human split in this repository—capping confirmation below a fully independent map-plus-cohort standard.

---

## What Could Not Be Verified (`UNVERIFIED`)

- Exact `hg38` post-mask count of uniquely mappable unmethylated non-CGI/non-promoter sperm CpGs (`N_u`).
- Exact `gnomAD v4.1` (`76,215` WGS) SNV-only count, singleton count, and coalescent genealogy length `L`.
- Exact reported `CpG→TpG/CpA` counts in individual trio/duplex studies (`CEPH`, `deCODE 2017/2019`, `SSC`, `TOPMed`, `GEL`, `Qin 2026`, `NanoSeq`), where only total DNMs or pooled `C>T` were printed in accessed abstracts/text (Q3 uses a 17% estimate).
- Whether the paywalled full text of Pich et al. (2018, *Cell*) stratified germline mutation periodicity by CpG methylation.
- Portal-level download terms and processed per-CpG file sizes for `JGAS00000000006` (Okae 2014), `JGAS000887`/`JGAS000888` (Kojima 2026), `DRA000484`, `DRA000570`, `DRA002477`/`DRA002402`, and `ERP001953`.
- ENCODE API metadata (assembly, depth, file size) for `ENCFF638QVP` and `ENCFF715DMX` (HTTP `405 Not Allowed`).
- Mean read depth for `GSE49623`, `GSE63818`, `GSE76973`, and `GSE81233`; exact build/depth of `GSE81233` merged oocytes; exact 5hmC assay protocol of `GSE63818` `TA-PBAT` (`GSM1677836`) and `GSE49624`'s non-`GSE49623` 5hmC subseries.
- Availability of downloadable per-site callable-territory mask files for `Halldorsson 2019`, `CEPH`, `SSC`, `TOPMed`, `GEL`, `Qin 2026`, and `BXD`.
- Exact WGS-only variant count in `denovo-db v1.6.1`, exact overlap between `denovo-db v1.6.1` and `CEPH`/`SSC`, and whether Entry 3's `denovo-db` run touched only non-SSC rows.
- Exact `GSE30340` FTP byte sizes were taken from prior opened FTP listing (`203M`, `179M`, `1.1M`); not re-fetched in the resumed check.
- Wild-mouse population WGS variant catalogs outside pedigree/BXD studies (not audited here).
