# `AUDIT 3` Multi-Donor `cfDNA` Plan & Paper-2 Diagnostic Follow-Up Notes

> **Status:** **AUTHORIZED BY O.J.R. (2026-12-04 — Explicit Scope Extension for `AUDIT 3` `VAULT_FINAL`)**
> **Governance Seal:** `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) remains strictly sealed until Claude Fable Pass 11 clears Steers 31, 32, 35–38 and O.J.R. signs off unsealing.

---

## Part 1 — Paper 1 / `AUDIT 3` Addition: +2 Deep Snyder-2016 Healthy `cfDNA` Donors

### Rationale
On `DEV` and held-out `VAL_DEV`, `cfDNA_Short_100_150_5pEnd` replicated cleanly across chromosomes (`VAL_DEV`: `A1 z = 9.5, R_nb = 4.1, p = 0.001, φ = -0.7°`; `A2 amp = 0.0888` [`0.96× DEV`], `R_nb = 14.8, Δ_nb lo = +0.2114, p = 0.001, φ = -7.9°`), while `cfDNA_Mono_160_175_Midpoint` failed criterion `(ii)` and is **permanently withdrawn**. However, `IH02` (`EE86275`) is a single individual. Adding **2 additional deep-WGS healthy donors from the exact same study and dsDNA library prep** eliminates the single-individual fluke objection with zero cross-study library-prep confounding.

### Target Donors (Same Study: Snyder et al. 2016 `GSE71378`, FinaleDB Native `hg38` dsDNA)
1. **`IH02` (`EE86275`)** — already replicated on `DEV` & `VAL_DEV` (`2.57 GB` full `.frag.tsv.bgz` + `.tbi`).
2. **`IH01` (`EE86274`)** — independent healthy adult plasma, identical Snyder-2016 dsDNA prep & FinaleDB `hg38` schema (`https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86274/hg38/EE86274.hg38.frag.tsv.bgz` + `.tbi`).
3. **`BH01` (`EE86217`)** — independent healthy adult plasma, ultra-deep (`~1.06B` fragments), identical Snyder-2016 dsDNA prep & FinaleDB `hg38` schema (`https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz` + `.tbi`).

### Exact Execution & Statistical Framing Protocol (Post-Pass 9 Approval Only)
1. **Arm Scope:** Test **`cfDNA_Short_100_150_5pEnd` ONLY** (`100–150 bp` fragments, `MAPQ >= 30`, `5′` cleavage end, `M = 6 bp` masked rank-12 `A1` with central 3-mer matched controls, 4-mer conditioned exact `O/E` `A2` on `-1 bp` HeLa dyads). Do **not** resurrect withdrawn `cfDNA_Mono_160_175_Midpoint`.
2. **Split & Tabix Discipline:**
   - **Step A (Steer 35 Disclosure — Aborted `DEV` Streaming Attempts):** Two `DEV` remote-`tabix` streaming attempts (`16:06–16:20 UTC` and `16:33–16:39 UTC` on 2026-12-04) via uncommitted `pilot/audit3_pre_cfdna_dev_donors.py` were cancelled on `chr1` of `EE86274` due to `~30 KB/s` home-link throttling (zero `DEV` results ever computed or seen; `EE86274` `10 kb` speed test returned `4,026` raw lines via `wc -l`). Neither `IH01` nor `BH01` has been analyzed on `DEV` or `VAL_DEV`.
   - **Step B (Pre-Register `AUDIT 3`):** Lock exact `IH01` + `BH01` + `IH02` `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) regions, stride, seeds, local pre-download & pre-read `.bgz`+`.tbi` hashing (Steer 36), and reference (`IH02` frozen `0cce49b` `DEV` `φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928`, `OUT = 0°`) in `docs/AUDIT3_PREREGISTRATION.md` BEFORE touching `VAULT_FINAL`.
   - **Step C (Single-Shot `AUDIT 3` on `VAULT_FINAL`):** Run `IH02`, `IH01`, and `BH01` **ONCE** on `VAULT_FINAL` (`20 Mb` windows across all 5 `VAULT_FINAL` chroms = `100 Mb`, matching `DEV`/`VAL_DEV` sampling density).
3. **Honest Statistical Claim Boundary:**
   - **Pass rule:** Per-donor independent replication — each of the 3 donors (`IH02`, `IH01`, `BH01`) evaluated independently against all 5 confirmatory criteria `(i)–(v)` on `VAULT_FINAL`.
   - **Explicit wording:** Report as **"replicated independently across 3/3 deep-WGS healthy donors (`IH02`, `IH01`, `BH01`) from the Snyder 2016 dsDNA cohort, consistent with nucleosome-guided cleavage"** (retaining `"consistent with"` per locked F3 rule since no paired naked-DNA nuclease control exists, and explicitly noting that `D = 3` is per-donor independent replication, NOT a donor-level cluster bootstrap).
4. **Compute Budget:** `< 5 minutes` total on local WSL2 or EC2; `< 1 GB` streamed slices.

---

## Part 2 — Paper 2 / Follow-Up Diagnostic Study Plan (Strictly After Paper 1 Release Trio)

### Scientific Question
Once Paper 1 establishes `WEFT-Phase-MC` as a calibrated map-free rotational chromatin spectrometer (with replicated `cfDNA` `5′`-end phasing in `3/3` healthy donors), can **map-free `A1` rotational phasing features of plasma `cfDNA` short fragments** (`100–150 bp` `5′`-end amplitude `|Z_MC(f0)|`, phase `φ̂_A1`, narrowband `R_nb`, and nuclease-stratified `CCNN` [`DNASE1L3`] vs. `TNNN` [`DNASE1`] vs. `A/GNNN` [`DFFB`] rotational contrast) provide **orthogonal diagnostic signal separating cancer vs. healthy plasma** beyond standard fragmentomics?

### Target Cohort & Design (`N >= 100–400` Independent Donors — True Donor-Level Inference!)
- **Primary Open Discovery + Validation Cohort:** **FinaleDB Cristiano et al. (2019, *Nature*, DELFI)** — `~200+` healthy controls and `~200+` multi-cancer plasma WGS runs (`hg38`, uniform low-pass `~1–2×` dsDNA prep, same study & processing pipeline).
- **Secondary External Generalization Cohort (Study-Held-Out):** Independent FinaleDB cancer vs. healthy cohorts (matched by `dsDNA` prep; never mix `ssDNA` vs. `dsDNA` or EDTA vs. Streck tubes across cases and controls!).
- **Split Architecture:** **Donor-level** 3-way split (`50% DEV_DONORS` / `25% VAL_DONORS` / `25% VAULT_DONORS`, stratified by cancer stage & sequencing batch), plus **chromosome-level** consistency checks.

### Mandatory Kill Gates & Incumbent Baselines (`META_PLAN.md` §3.7 Rules 7–9)
Paper 2 is **killed cleanly** unless `WEFT-Phase-MC` `cfDNA` features beat ALL strong fragmentomic incumbents on held-out donor CV:
1. **Baseline `M0` (Trivial Fragmentomics + Composition):** Fragment-length ratio (`short 100–150 bp / mono 160–175 bp`, DELFI core feature) + global `4-mer` `5′` end-motif diversity/MDS score (Jiang/Lo 2020) + window GC/composition cubic.
2. **Primary Diagnostic Gate (`ΔAUROC`):** Held-out donor-split CV **`ΔAUROC(M0 + WEFT-Phase-MC A1 - M0) >= +0.02`** with **donor-bootstrap 95% lower CI strictly `> 0`** (evaluated both pan-cancer and in Stage I/II early-stage tumors where low tumor fraction matters most).
3. **Mechanistic Sanity Gate:** Verify whether cancer-vs-healthy rotational differences are driven by:
   - (a) shift in `DNASE1L3` (`CCNN`) vs. `DNASE1` (`TNNN`) cleavage fraction (pure nuclease shift), vs.
   - (b) genuine **within-end-motif** rotational amplitude/phase change (reflecting altered tumor chromatin wrapping / sub-nucleosomal exposure!).
4. **Pre-Analytical Robustness Gate:** Confirm signal survives stratification by blood-collection center, fragment-size QC, and sequencing depth (`1×` downsampling oracle).

### Compute & Storage Note
- Streaming `~400` low-pass (`~150–300 MB` full file; `~30–60 MB` filtered `100–150 bp` slices) DELFI runs requires **`~15–25 GB`** scratch → automatically escalate to an **AWS EC2 Spot box** (`c7i.4xlarge` / `16 vCPU`).
