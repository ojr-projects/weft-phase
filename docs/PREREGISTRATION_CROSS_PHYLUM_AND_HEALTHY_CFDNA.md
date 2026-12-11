# Pre-Registration: Cross-Phylum Zero-Map Validation (`Track 5`) & Multi-Donor Healthy Plasma `cfDNA` Distribution (`Track 6-Healthy`)

- **Repository:** `https://github.com/ojr-projects/weft-phase`
- **Principal Investigator:** Oliver J. Rimington (O.J.R.)
- **Status:** **FROZEN PRIOR TO ANY DOWNLOAD OR EXECUTION OF TARGET EVENT DATA**
- **Timestamping:** Committed to public `main` and tagged publicly as `prereg-v2-crossphylum-healthy-cfdna` (optional mirror to OSF by O.J.R.) **before** any file from `GSE267055`, `GSE280347`, `S2_nucleosome_map.bed`, or the `Cristiano` / `Jiang` `FinaleDB` healthy cohorts is downloaded or analyzed.
- **Frozen Estimator Lock:** Uses the exact pre-existing frozen mouse ESC Kirchhoff rank-12 template (`weft_phase/data/mouse_esc_templates_v1.json`, SHA256 pinned in repo; 16 complex dinucleotide weights per exclusion mask, trained exclusively on mouse ESC `GSE82127` development chromosomes). **Zero parameters are trained, tuned, or selected on *Drosophila*, *C. elegans*, or the `Cristiano`/`Jiang` healthy plasma cohorts.**

---

## 1. Scope & Explicit Deferrals

1. **In scope for this manuscript revision (`WEFT-Phase` Paper 1):**
   - **Part A (`Track 5` — Cross-Phylum Map-Free Validation):** Single-shot blind application of the frozen mouse ESC template (`M = 6` bp) to paired cellular-versus-naked UV CPD damage maps in ***Drosophila melanogaster*** (`dm6`, `GSE267055`, with withheld S2 nucleosome map bridge) and ***Caenorhabditis elegans*** (`ce11`, `GSE280347`, no base-pair-resolution chemical nucleosome map, explicitly controlling for Periodic $A_n/T_n$ Clusters [PATCs]).
   - **Part B (`Track 6-Healthy` — Population-Level Healthy Plasma `cfDNA` Distribution):** Single-shot application of the frozen mouse ESC template (`M = 6` bp, `100–150 bp` 5' ends) across all qualifying healthy donors from `Cristiano et al. (2019)` (`D ≤ 262`) and `Jiang et al.` (`D ≤ 32`) via open-access de-identified `FinaleDB` `hg38` fragment coordinate summaries, replacing `D = 3` per-donor replication with a donor-level population distribution of phase and unbiased signed amplitude at equal subsampled event counts.
2. **Explicitly deferred to a separate pre-registered study (NOT included in Paper 1):**
   - **Cancer-versus-healthy `cfDNA` contrast (Option A):** Deferred to its own dedicated pre-registered clinical study with 1-bp fragment-length standardization, 4-mer end-motif reweighting, genomic-bin/CNV reweighting, cohort/batch/age/sex covariates, `Jiang` HBV & cirrhosis non-cancer disease controls, dose-response against tumour fraction/stage, and a pre-specified `±0.2 SD` equivalence bound for a clean null.

---

## 2. Part A (`Track 5`): Cross-Phylum Map-Free UV Damage Protocol

### 2.1 Datasets & Single-Shot Policy
Because zero parameters are tuned on *Drosophila* or *C. elegans* (and both genomes have few chromosomes—5 major arms + X in *Drosophila*, 6 chromosomes with distinct arms vs. centers in *C. elegans*), **no chromosome holdout split is used**: every dataset receives **exactly one frozen single-shot evaluation**. All outcomes (passes, misses, nulls) will be reported verbatim.

| Species | Build | Chemical Map Status | GEO Accession | Primary Arms (0 h CPD) | Controls | Non-Primary Arms |
| :--- | :---: | :--- | :---: | :--- | :--- | :--- |
| ***Drosophila melanogaster*** (Insecta, ~700 Myr from mouse) | `dm6` (chr2L, chr2R, chr3L, chr3R, chrX) | Withheld bridge: S2 MNase dyads (`S2_nucleosome_map.bed`, Morledge-Hampton 2025) | `GSE267055` | `GSM8259006` (`UV0hr_A1`, Rep1), `GSM8259007` (`UV0hr_rep2_A3`, Rep2) | Paired naked DNA (`GSM8259008`), No-UV (`GSM8259005`), matched-$N$ `dm6` pseudo-event null | None |
| ***Caenorhabditis elegans*** (Nematoda, ~700 Myr from mouse) | `ce11` (chrI–V, chrX) | **No base-pair-resolution chemical nucleosome map** *(MNase maps exist; never write "zero nucleosome map")* | `GSE280347` (`PMID 41189058`) | `GSM8595188` (`0h CPD Rep1`), `GSM8595189` (`0h CPD Rep2`) | Paired naked DNA (`GSM9094672`, `GSM9094676`, 2 reps), No-UV (`GSM9097180`, `GSM9094677`, 2 reps), matched-$N$ `ce11` pseudo-event null | **Descriptive:** `8 h / 24 h / 48 h` CPD (`GSM8595190–95`); **Exploratory:** `(6-4)PP` (`0/8/24/48 h`, naked, No-UV) |

### 2.2 Whole-147-bp Masking, PATC Stratification & Sequence-Only Centering Check
1. **Whole-147-bp Genome Mask (identical definition to human `hg38`):** Every base in `[p - 73, p + 73]` must be unambiguous `A/C/G/T`, uniquely mappable by exact 50-mer uniqueness (`k50 == 1.0`, computed deterministically on `dm6` and `ce11`), outside UCSC RepeatMasker (`rmsk.txt.gz`), and outside UCSC Tandem Repeats Finder (`simpleRepeat.txt.gz`).
2. **Spatial Thinning:** Deterministic random-priority greedy thinning at minimum spacing **`200 bp`** per chromosome (identical to human).
3. **Mandatory Sequence-Only Lesion-Centering Check (BEFORE any phase computation):** Because a 1-bp error rotates phase by ~35°, for every dataset and strand (`+` and `-`), tabulate base composition at offsets `-2, -1, 0, +1, +2, +3` relative to the parsed coordinate and verify that dipyrimidine (`TT/TC/CT/CC` on the lesion strand; `AA/GA/AG/GG` on the opposite strand) enrichment sits **strictly at offsets `(0, +1)`** (half-integer midpoint `p + 0.5`). Any file-format offset is resolved strictly from this sequence-only check before any spectral statistic is computed.
4. **Local Control Matching (Anti-PATC Guard):**
   - For **both** species, pair each thinned lesion with a local whole-147-bp-valid control within `±500 bp` (`≥ 200 bp` away) matched on **5-mer** context (primary for *C. elegans* and *Drosophila*) AND report **3-mer** and **7-mer** (where available) context matching alongside it for full transparency.
5. ***C. elegans* PATC Stratification (`PATC_2_0`, Frøkjær-Jensen et al., 2016):**
   - Score the `ce11` genome using the official Frøkjær-Jensen balanced PATC algorithm (`github.com/AmhedVargas/PATC_2_0`) with the standard published cutoff (`PATC >= 275` vs. `< 275`; also reporting a strict `PATC < 100` sensitivity cutoff).
   - Report all *C. elegans* cellular, naked, and **cells-minus-naked** contrasts across three explicit strata: **(i) outside PATC regions (primary *C. elegans* check)**, **(ii) inside PATC regions**, and **(iii) whole genome**.

### 2.3 Primary Endpoint & Pre-Registered Acceptance Criteria (Option B)
- **Frozen Estimator:** Masked-support weighted GLS (`M = 6` bp, half-integer center `pos + 0.5`) projected onto the frozen mouse ESC Kirchhoff rank-12 template (`w_12`), yielding per-event complex projection $z_i(f_0)$ at $f_0 = 1/10.3\text{ bp}^{-1}$.
- **Primary Endpoint (DO NOT use `R` as pass/fail gate):**
  - The **signed cells-minus-naked contrast projected onto `0°`** (minor-groove-out, pre-fixed from human UV CPDs):
    $$
    \Delta_{\mathrm{signed}}(0^\circ) = \mathrm{Re}\!\left[\bar{z}_{\mathrm{cells}}(f_0) - \bar{z}_{\mathrm{naked}}(f_0)\right],
    $$
    with 95% confidence interval from 1,000 10-kb macro-block bootstraps and two-sided/one-sided swap $P$-value from 1,000 variance-stabilized 10-kb macro-block label-swap permutations.
  - Narrowband selectivity $R$ and its 1,000-draw macro-block bootstrap 95% CI are reported descriptively for every arm (alongside `WW/SS` vs. `rank-12` continuous $z$ and signed projections), but **`R` is NOT the pass/fail endpoint**.
- **Strict Pass Criteria (ALL 4 required per species):**
  1. **Replicate-consistent positive contrast:** Lower 95% bootstrap CI bound of $\Delta_{\mathrm{signed}}(0^\circ) > 0$ in **BOTH biological replicates** separately (for *C. elegans*, required specifically **outside PATC regions**, and reported inside PATCs and whole-genome; note two replicates confirm direction consistency, not $N = 2$ population inference).
  2. **Phase concordance with human prediction:** Estimated rotational phase of the cellular-minus-naked contrast $\hat{\phi} = \arg(\bar{z}_{\mathrm{cells}}(f_0) - \bar{z}_{\mathrm{naked}}(f_0))$ falls within **`±30°` of `0°`** (minor-groove-out) in both replicates.
  3. **No-UV negative control null:** The No-UV control arm shows no significant minor-groove-out signal (95% bootstrap CI of signed `0°` projection overlaps 0, or one-sided $P > 0.05$).
  4. **Matched-$N$ real-genome pseudo-event null calibrated:** On each genome (`dm6`, `ce11`), run **200 disjoint/resampled real-genome pseudo-event null replicates at the ACTUAL post-thinning real event count $N$** (NOT $N \approx 500$!), verifying nominal Type-I error (~5%, within binomial 95% band `[2.0%, 8.5%]`) and unbiased zero mean for $\Delta_{\mathrm{signed}}(0^\circ)$.
- **Fly Bridge Unblinding Protocol (`S2_nucleosome_map.bed`, `dm6`):**
  1. **Step 1 (Sequence-only, ZERO events):** Run `weft-phase check-dyads` WW/SS palindrome symmetry audit across integer shifts `{-2, -1, 0, +1, +2}` bp on whole-147-bp-valid S2 dyads and lock the shift restoring `±180°` symmetry before unblinding.
  2. **Step 2 (Single unblinding):** Run expectation-normalized (`k = 4`-mer) physical overlay of `GSE267055` `0 h` CPD cells vs. naked DNA onto the symmetry-verified S2 dyads. **Bridge Pass Criterion:** Physical overlay cells-minus-naked phase falls within **`±30°`** of the blind map-free mouse-template phase (with lower 95% CI bound of physical signed `0°` contrast `> 0`).
- **Pre-Specified Non-Primary Arms:**
  - *Descriptive only:* *C. elegans* `8 h / 24 h / 48 h` CPD time series (formation + repair confounded).
  - *Exploratory only:* *C. elegans* `(6-4)PP` (`0 h`, `8 h`, `24 h`, `48 h`, naked, No-UV) — null is not a failure and a hit is not a headline.

---

## 3. Part B (`Track 6-Healthy`): Multi-Donor Healthy Plasma `cfDNA` Population Distribution

### 3.1 Data-Use Verification & Cohort Definition
- **Open-access status verified:** `FinaleDB` (Zheng et al., 2021, *Bioinformatics*) distributes de-identified, genotype-stripped fragment coordinate summaries (`[chr, start, end, mapq, strand]`, zero raw sequence reads) under open access for computational fragmentomics research.
- **Included healthy cohorts (ALL `hg38` healthy WGS donors in `FinaleDB` from the two multi-donor cohorts):**
  - **Cohort 1 (`Cristiano et al., 2019`, `publication.id = 8`):** All `D = 262` `Healthy` WGS donors (`hg38.frag.tsv.bgz`).
  - **Cohort 2 (`Jiang et al.`, `publication.id = 6`):** All `D = 32` `Healthy` WGS donors (`hg38.frag.tsv.bgz`).
  - *(Plus existing `Snyder et al. 2016` healthy donors `IH02/IH01/BH01` shown for reference only, kept strictly separate from the `Cristiano` + `Jiang` summary.)*

### 3.2 Equal-Subsample Unbiased Donor-Level Protocol (Anti-Bias Lock)
1. **Frozen Genomic Regions & Parameters:** To keep throughput fast via HTTP range-request tabix streaming while avoiding low-$N$ variance and chromosome-specific idiosyncrasies, stream `100–150 bp` fragments (`MAPQ >= 30`, standard autosomal chromosomes) across a pre-fixed deterministic set of whole-147-bp-valid euchromatic windows (specifically: **all five `VAULT_FINAL`-sized 20-Mb windows across `chr1, chr2, chr3, chr4, chr5, chr6, chr7, chr8, chr10, chr11` = `200 Mb`**, or **full autosomes** if needed to guarantee **`N_sub = 50,000` thinned (`200 bp`) 5' ends per donor** — exact window list locked in the committed runner script before running the cohort; every donor uses the identical genomic window set!).
2. **Equal Subsampling Per Donor (Anti-`|z|²` Bias Lock):**
   - Exclude any donor with fewer than **`N_sub = 50,000`** whole-147-bp-valid thinned `100–150 bp` 5' ends (reporting exact exclusion count and reason verbatim).
   - For every qualifying donor, deterministically subsample **exactly `N_sub = 50,000`** thinned 5' ends (with 3-mer local controls within `±500 bp`, `≥ 200 bp` away, whole-147-bp valid) and project onto the frozen mouse ESC rank-12 (`M = 6` bp) template (also recording `WW/SS` at the exact same `N_sub`).
3. **Unbiased Per-Donor & Population Endpoints (Donor = Statistical Unit):**
   - **Per-donor primary amplitude:** Unbiased **signed projected amplitude onto `0°`**, $a_d = \mathrm{Re}(\bar{z}_d(f_0))$, which has exact expectation 0 under the null and zero upward bias at finite $N$ (unlike $|\bar{z}_d|^2$ or $R_d$).
   - **Per-donor rotational phase:** $\hat{\phi}_d = \arg(\bar{z}_d(f_0)) \in (-180^\circ, +180^\circ]$.
   - **Per-donor covariates logged:** Median fragment length within `100–150 bp`, short-fragment fraction (`100–150 bp / 50–250 bp`), total `fragNum`, mean window GC content.
   - **Population-level summaries (reported separately for `Cristiano` and `Jiang`, and combined):**
     - Donor-level mean, median, IQR, 5th–95th percentile, and 10,000-draw donor-bootstrap 95% CI of $a_d$ (`rank-12` and `WW/SS`);
     - Donor-level circular mean phase $\bar{\phi}$, circular resultant length $\bar{R}_{\mathrm{circ}}$, circular SD, V-test $P$-value for concentration around `0°`, and exact proportion of individual donors with $|\hat{\phi}_d| \le 30^\circ$;
     - Between-cohort comparison (`Cristiano` vs. `Jiang`) of $a_d$ and $\bar{\phi}$ (explicitly noting batch/library-prep differences between cohorts) and partial correlation of $a_d$ with donor median short-fragment length and GC content;
     - Matched-`N_sub = 50,000` human real-genome pseudo-event null distribution plotted directly beside the healthy donor distribution!

---

## 4. Commit & External Timestamp Lock
Before any download or script execution on `GSE267055`, `GSE280347`, `S2_nucleosome_map.bed`, or `Cristiano`/`Jiang` `FinaleDB` files:
1. This document is committed to `main` and pushed to `origin/main` (`https://github.com/ojr-projects/weft-phase`).
2. An annotated public GitHub tag `prereg-v2-crossphylum-healthy-cfdna` is created on that exact commit and pushed to `origin` (optionally mirrored by O.J.R. to OSF).
3. All subsequent result JSONs record the exact pre-registration tag/commit SHA in their header.
