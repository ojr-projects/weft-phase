# Pillar 1 Blinded *Drosophila* Test — Pre-Registered Design (Steers 132–135)

> **Design only — NO data downloaded, NO count run, NO simulation run, NO real tip change read.**
> This design addresses Pass 33–34 ([`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md), Steers 129–135). The `droSim1` feasibility result at `655a063` (**`WORTH DESIGNING` — feasibility on simulated outcomes only**, power passed narrowly at `340/400` vs minimum `336/400`) remains untouched and final for that exact legacy `droSim1` site set.
> All non-Tree-C fly groups (`obscura`, `virilis`, `montium`, `ananassae`, etc.), `VAL_DEV`, `VAULT_FINAL`, `esal`, `scer`, *Conringia*, and *Iljinskaea* remain **sealed**. Naming a replication group below does **not** unseal it.

---

## Executive Summary (Page 1)

### Recommendation: **`READY FOR DESIGN AUDIT`**

Every required methodological, genome, polymorphism-filtering, polarization, error-model, statistical, and replication-group choice is fixed and sourced from public repository metadata and peer-reviewed literature. Modern single-strain long-read assemblies exist for all five Tree C species, and two complementary high-quality public *D. simulans* inbred-line WGS panels exist (`PRJEB7673` + `PRJNA318623`). **Do not execute any download or count until an independent external design auditor (Pass 34 recommended a different auditor from Claude Opus 5.6) clears this design AND O.J.R. gives written approval.**

### Master Fixed-Choices Table

| Item | Fixed Choice | Reason | Primary Source(s) |
| --- | --- | --- | --- |
| **Tree C Tip (`T`)** | **`GCF_016746395.2`** (`Prin_Dsim_3.1`, `w501`, single female, PacBio RSII + Illumina HiSeq, `cN50=22.32 Mb`, `sN50=23.40 Mb`) | Clears pre-written quality rule: single-strain, long-read + short-read polished, Chr-level RefSeq, established release | NCBI `GCF_016746395.2` / `PRJNA377886` / `SAMN06473875` |
| **Witness 1 (`W1`)** | **`GCF_004382195.2`** (`ASM438219v2`, `sech25`, single male, PacBio + Illumina Pilon, `cN50=19.91 Mb`, `sN50=24.96 Mb`) | Single-strain, Chr-level RefSeq, published QV `44.0–46.3` | NCBI `GCF_004382195.2` / `PRJNA383250`; Chakraborty et al. (2021) |
| **Witness 2 (`W2`, ref)** | **`GCF_000001215.4`** (`Release 6 plus ISO1 MT` / `dm6`, `iso-1`, `cN50=21.49 Mb`, `sN50=25.29 Mb`) | Canonical finished `dm6` reference + annotations; reference QV `~44.3` | NCBI `GCF_000001215.4` / `PRJNA13812`; Chakraborty et al. (2021) |
| **Outside 1 (`out1`)** | **`GCF_016746365.2`** (`Prin_Dyak_Tai18E2_2.1`, `Tai18E2`, single female, PacBio RSII + Illumina HiSeq, `cN50=18.74 Mb`, `sN50=25.18 Mb`) | Single-strain, long-read + short-read polished, Chr-level RefSeq | NCBI `GCF_016746365.2` / `PRJNA647028` / `SAMN15573791` |
| **Outside 2 (`out2`)** | **`GCA_018904525.1`** (`ASM1890452v1`, `14021-0224.01`, single female, ONT MinION + Illumina HiSeq, `cN50=20.39 Mb`) | Single-strain peer-reviewed assembly; beats RefSeq `DereRS2` (`GCF_003286155.1`), which pools 3 strains (`00,06,07`) | NCBI `GCA_018904525.1` / `PRJNA675888`; Kim et al. (2021 *eLife*) |
| **Alignment Pipeline** | `lastz` v1.04.22 (`HOXD55`, `E=30 H=2000 K=2200 L=6000 O=400`) → `axtChain -linearGap=medium -minScore=3000` → `chainPreNet` → `chainNet -minSpace=1` → `netSyntenic` → `netToAxt`; keep Steers 129–130 filters unchanged | Standard UCSC close-*Drosophila* pairwise recipe; deterministic, auditable, preserves exact Steer 129–130 base-level overlap & 1 kb inv-buffer logic | UCSC Genome Browser *Drosophila* chaining/netting spec; Pass 33–34 |
| **Tip Pop. Panels** | **`PRJEB7673`** (21 Madagascar inbred lines, 9-gen sib, paired HiSeq 2000, `~56.5×` mean) **+** **`PRJNA318623` / `SRP075682`** (170 Zuma Beach CA inbred lines, 15-gen sib, single HiSeq 2500, `~10–12.2×` mean); both remapped to `Prin_Dsim_3.1` (`bwa-mem2` + `bcftools`) | Pairs deep paired-end ancestral-range panel (catches ancestral standing variation) with large-`N` cosmopolitan panel (catches intermediate/high-frequency polymorphism) | ENA `PRJEB7673`, Jackson et al. (2017); SRA `SRP075682`/`PRJNA318623`, Signor et al. (2018) |
| **Fixed-Call Rule** | Callable iff `≥ 15` MD lines (`GQ ≥ 30`, `10 ≤ DP ≤ 150`, `MQ ≥ 40`) AND `≥ 100` ZB lines (`DP ≥ 5`, `MQ ≥ 40`); fixed for allele $b$ iff `b == b_asm` (`Prin_Dsim_3.1`), `freq_MD(b) = 1.00` (0 alt hom/het), AND `freq_ZB(b) ≥ 0.99` | Rejects missing/low-coverage sites, assembly-vs-population errors, and common/moderate polymorphism while keeping deep ancestral monomorphism strict | Fixed design rule (§2b); calibrated against residual leakage via `e_res` |
| **Option-Exclusion Rule** | **Symmetric:** drop EVERY uncallable, polymorphic, or assembly-discordant site identically from BOTH numerator and denominator (unchanged AND changed sites alike); `X_10` and `M_sj(f)` remain strictly ancestral | Blind to tip base & loss/gain; cannot favour losses over gains or on-period over off-period sites | Fixed design rule (§2c) |
| **Quarantined Interface** | `QuarantinedTipAndPop`: ONLY component reading tip/pop bases; returns pooled `(comp, 3-mer / 100 kb block, GC_dir)` rates `c_call`, `c_mono_given_call`, `r_fixed_given_mono` | Zero site-level outcomes or loss/gain/distance/period splits leak into design, count, or simulation | Extends `QuarantinedTipSeq` (`stage2_p1_fly_feasibility.py`) |
| **Residual Error Fraction** | **`e_res = 0.10` (`10%`)** of apparent fixed tip changes carry zero biological effect | Cautious upper bound summing `≤ 1%` assembly/mapping + `5–8%` near-fixed polymorphism (`f > 0.95` passing `n_MD≥15, n_ZB≥100`) + `1–2%` residual `sec→sim` introgression/paralogy | Chakraborty et al. (2021); Jackson et al. (2017); Schrider et al. (2018) |
| **Polarisation Rule** | **Strict 4-species agreement (`W1 == W2 == out1 == out2`)** for BOTH pooled tip rates AND scored later options | Unifies tip rates & options (Steer 132(ii)); eliminates `C`-node ancestral ILS sorting an old allele into `sim` as a faux post-stem change | Phylogenetic reasoning (§3); Pass 33 Steer 132(ii) |
| **Next Blinded Count** | Tree C only; identical compartments, masks, thinning (`200 bp`), weights, `400/400` floor, `0.20` true effect among genuine (`(1-0.10)=0.90`) changes, 63 grid periods, `1000/1000/400/100/100/200/200/200` draws, seeds `2026122800–2026122811`, 4 verdict rules; **ONE RUN, FINAL** | Matches Pass 34 rules with `e_res = 0.10` error mixture & random pooled `1 - (c_call * c_mono_given_call)` option thinning | Pass 34 Steer 133 (§4) |
| **Real Test & Success** | Single look at $\Delta\beta_M$ (`1/10.3`, `100 kb` block-clustered SE, `z_crit` from Step 4); success iff $\widehat{\Delta\beta}_M > 0$, 95% CI excludes `0`, AND $R_{\mathrm{nb}} \ge 2.0$ | Pre-registered binary bar; sequence-order claim only (no histone-facing or causal selection claim) | §5 |
| **Replication Group** | **`virilis` group (`montana` phylad) — SEALED:** tip *D. montana* (`GCA_040285305.1`), witnesses *D. flavomontana* (`GCA_040285245.1`) & *D. lacicola* (`GCA_035045355.1`; `W1` vs `W2` ordering to be verified blind — see Unresolved #7), outside *D. virilis* (`GCF_030788295.1`, own non-`dm6` Chr-level RefSeq ref, `cN50=29.14 Mb`) & *D. americana* (`GCA_030788265.1`, `30.83 Mb`), tip WGS `PRJNA828433` (`94` PE samples, `~71×`) | Clears all 5 pre-written gates: own non-`dm6` reference, `~2.1–3.8 Mya` `mon–flav` divergence (fewer seg. polymorphisms than `sim–sec`), modern long-read assemblies, large deep PE tip WGS panel | §6; NCBI/ENA metadata; Poikela et al. (`PRJNA828433`/`PRJNA939085`); Yusuf et al. (2022) |

### Unresolved Items (Explicit — Nothing Hidden)

| # | Unresolved Item | Status / Why Open | Resolution Trigger |
| --- | --- | --- | --- |
| 1 | Local tools (`lastz` v1.04.22, Kent utils `axtChain`/`chainMergeSort`/`chainPreNet`/`chainNet`/`netSyntenic`/`netToAxt`/`faToTwoBit`, `bwa-mem2`, `bcftools`) are not yet installed in WSL (`minimap2` and `samtools` are present) | Design-only phase; no installs/downloads permitted yet | Install pinned versions in dedicated micromamba env after design audit + O.J.R. approval |
| 2 | Individual Merqury QV scores for `Prin_Dsim_3.1` (`GCF_016746395.2`), `Prin_Dyak_Tai18E2_2.1` (`GCF_016746365.2`), and `GCA_018904525.1` are **not** published inside NCBI assembly metadata | Extrapolated from peer-reviewed sister/pipeline cohorts (PacBio+Illumina QV `44.0–46.3` in Chakraborty et al. 2021; ONT+Illumina high genic accuracy in Kim et al. 2021 *eLife*); marked unverified individually | Covered conservatively by `e_res = 0.10` + 2-panel population concordance; compute Merqury QV during staging if raw reads are optionally checked |
| 3 | Sample-level inbreeding/independence and exact reference-read mapping metadata of the 94 *D. montana* paired-end samples in `PRJNA828433` (`SRP523248`) | Not opened/inspected to keep the `virilis` group strictly sealed | Verify metadata & QC only if/when O.J.R. authorizes unsealing `virilis` post-Tree-C |
| 4 | Exact fixed-substitution survival fraction on `Prin_Dsim_3.1` + `PRJEB7673` + `PRJNA318623` under strict 4-species polarization | Cannot be known without running the blinded count | Rough estimate in §7 (does NOT alter any choice) |
| 5 | Exact CLI/filtering details not yet pinned: (a) `RepeatMasker`/`trf` flags & whether `dm6` keeps its existing UCSC soft-mask; (b) `bcftools mpileup/call` flags (`-q`, `-Q`, `-m`/`-c`, multiallelic & indel-proximity handling, ploidy / `chrX` depth bounds); (c) whether `freq_ZB ≥ 0.99` counts **diploid alleles** (`≥ 198/200` for 100 lines) or **haploid lines** (`≥ 99/100`), and how residual hets count; (d) verifying exact BioSample-to-run mapping between `PRJNA318623` (linked to `Sz49` in some web indexes) and `SRP075682` (170 lines) | Design-only phase; must be frozen before any download/variant-calling script runs | Lock in exact command spec + staging check before authorized execution |
| 6 | Exact `QuarantinedTipAndPop` pooling & Step 4 thinning mechanics: (a) EB-shrinkage/clipping formula for `c_call` and `c_mono_given_call` (mirroring `ctx_rate` × `block_mult` or separate raw `(comp, 100 kb block, GC_dir)` rates); (b) whether `±1 bp` flanking bases for `3-mer` context require `W1 == W2` (current code) or strict `W1 == W2 == out1 == out2`; (c) RNG seed for Step 4 `p_keep` option thinning and whether thinning is drawn **once** before scenarios or **independently per draw** | Left open between the current `stage2_p1_fly_feasibility.py` conventions and the new `QuarantinedTipAndPop` wrapper | Pin in code freeze prior to running the single final Tree C blinded count |
| 7 | `montana`-phylad `W1` vs `W2` species-tree ordering (`D. flavomontana` vs `D. lacicola` relative to `D. montana`) and introgression risk | Morales-Hojas et al. (2011) places `(montana, lacicola)` and `(flavomontana, borealis)` as sister pairs, other trees place `flavomontana` basal, and Yusuf et al. (2022) documents phylogenetic discordance and introgression within the *montana* phylad. Both `D. virilis` and `D. americana` are securely outside the *montana* phylad, so the tip-branch test is valid, **but** misordering `W1`/`W2` would misdefine the `C → P` stem | Verify `((T, W1), W2)` ordering blindly from genome-wide site concordance (and confirm introgression bounds) before running any `virilis` stem/tip count if/when O.J.R. unseals `virilis` |

---

## 1. Tree C Genomes & Alignment Pipeline (Steer 133)

### 1.1 Pre-Specified Assembly Quality Rule (Written Before Comparing Candidates; Blind to Event Counts)

1. **Single-strain origin (mandatory):** Derived from a single inbred line/isoline/individual (reject multi-strain mosaics or pools).
2. **Modern high-contiguity backbone + high base accuracy:** Long-read backbone (PacBio or ONT) with short-read polishing (or finished BAC/Sanger reference for `dm6`), contig N50 `≥ 15 Mb`.
3. **Curation & peer-review preference:** Prefer NCBI RefSeq curated (`GCF_`) and established peer-reviewed releases over unreviewed 2026 GenBank submissions (`GCA_05...`). If a species' RefSeq fails Rule 1, select the highest-contiguity peer-reviewed single-strain long-read + short-read-polished GenBank assembly.

### 1.2 Candidate Assembly Comparison (Metadata Verified via NCBI Datasets v2 API, 2026-12-27)

All assemblies below carry open INSDC/NCBI public-domain licences (no controlled access or redistribution restrictions).

| Species (Role) | Accession | Name | Strain (1 vs Multi) | Sequencing Tech | `cN50` / `sN50` (Mb) | Len (Mb) | Level | Base Accuracy / Notes | Status |
| --- | --- | --- | --- | --- | ---: | ---: | --- | --- | --- |
| *D. simulans* (`T`) | `GCA_000259055.1` | `dsim_caf1` (`droSim1`) | `w501` (**multi-strain mosaic**) | 4× Sanger WGS mosaic | `0.02 / 0.86` | — | Chr | Legacy 2006 mosaic; fails Rules 1 & 2 | Rejected |
| *D. simulans* (`T`) | `GCA_000754195.3` | `ASM75419v3` | `w501` (1) | Illumina; Sanger | `0.45 / 23.54` | — | Chr | Low `cN50`; fails Rule 2 | Rejected |
| *D. simulans* (`T`) | `GCA_004382185.1` | `ASM438218v1` | `WXD1` (1, male) | PacBio (+ Illumina Pilon) | `22.91 / 24.21` | `146.8` | Chr | QV `44.0–46.3` (Chakraborty 2021); GenBank | Runner-up |
| *D. simulans* (`T`) | `GCA_058152285.1` | `ASM5815228v1` | `w501` (1, male) | Revio; ONT; NovaSeq; T7 | `53.73 / 53.73` | `156.1` | Chr | 2026-06 GenBank; no peer-reviewed paper verified | Deferred (Rule 3) |
| ***D. simulans* (`T`)** | **`GCF_016746395.2`** | **`Prin_Dsim_3.1`** | **`w501` (1, female)** | **PacBio RSII; Illumina HiSeq** | **`22.32 / 23.40`** | **`131.7`** | **Chr** | **RefSeq curated (`PRJNA377886`); QV unverified indiv.** | **CHOSEN** |
| *D. sechellia* (`W1`) | `GCF_000005215.3` | `dsec_caf1` (`droSec1`) | `Rob3c` (1) | 4.9× Sanger WGS | `0.04 / 2.12` | `166.6` | Scaf | Legacy 2006 low-coverage; fails Rule 2 | Rejected |
| *D. sechellia* (`W1`) | `GCA_018904445.1` | `ASM1890444v1` | `14021-0248.01` (1) | ONT MinION; Illumina | `16.61 / 16.61` | `147.9` | Scaf | GenBank, lower `cN50`, scaffold-level | Runner-up |
| ***D. sechellia* (`W1`)** | **`GCF_004382195.2`** | **`ASM438219v2`** | **`sech25` (1, male)** | **PacBio (+ Illumina Pilon)** | **`19.91 / 24.96`** | **`153.1`** | **Chr** | **RefSeq; QV `44.0–46.3` (Chakraborty 2021)** | **CHOSEN** |
| ***D. melanogaster* (`W2`, ref)** | **`GCF_000001215.4`** | **`Release 6 + ISO1 MT` (`dm6`)** | **`iso-1` (1 strain, mixed sex)** | **Finished BAC/Sanger** | **`21.49 / 25.29`** | **`143.7`** | **Chr** | **RefSeq; QV `~44.3` (Chakraborty 2021)** | **CHOSEN** |
| *D. yakuba* (`out1`) | `GCF_000005975.2` | `dyak_caf1` (`droYak3`) | `Tai18E2` (1) | 9.1× Sanger WGS | `0.12 / 21.77` | `165.7` | Chr | Legacy 2006; fails Rule 2 | Rejected |
| *D. yakuba* (`out1`) | `GCA_018904385.1` | `ASM1890438v1` | `14021-0261.01` (1) | ONT MinION; Illumina | `21.47 / 21.47` | `151.3` | Contig | GenBank contig-level (Kim 2021 *eLife*) | Runner-up |
| ***D. yakuba* (`out1`)** | **`GCF_016746365.2`** | **`Prin_Dyak_Tai18E2_2.1`** | **`Tai18E2` (1, female)** | **PacBio RSII; Illumina HiSeq** | **`18.74 / 25.18`** | **`147.9`** | **Chr** | **RefSeq curated (`PRJNA647028`); QV unverified indiv.** | **CHOSEN** |
| *D. erecta* (`out2`) | `GCF_000005135.1` | `dere_caf1` (`droEre2`) | `14021-0224.01` (1) | 10.6× Sanger WGS | `0.45 / 18.75` | `152.7` | Scaf | Legacy 2006; fails Rule 2 | Rejected |
| *D. erecta* (`out2`) | `GCF_003286155.1` | `DereRS2` | `14021-0224.00,06,07` (**3 pooled**) | PacBio Sequel; Illumina | `22.15 / 22.15` | `146.5` | Contig | **Fails Rule 1 (multi-strain pool)** | Rejected |
| *D. erecta* (`out2`) | `GCA_056824685.1` | `ASM5682468v1` | `14021-0224.01` (1) | ONT (unpolished?) | `26.34 / 26.34` | `145.6` | Contig | 2026-04 GenBank; no Illumina polish listed | Deferred (Rule 3) |
| ***D. erecta* (`out2`)** | **`GCA_018904525.1`** | **`ASM1890452v1`** | **`14021-0224.01` (1, female)** | **ONT MinION; Illumina HiSeq** | **`20.39 / 20.39`** | **`135.7`** | **Scaf** | **Peer-reviewed Kim 2021 *eLife* (`PRJNA675888`); QV unverified indiv.** | **CHOSEN** |

### 1.3 Pairwise Alignment, Chaining & Netting Pipeline (to `dm6`)

Because the four chosen non-`dm6` assemblies lack pre-built UCSC `dm6` pairwise `.net.axt.gz` files, align each independently to `dm6` (`GCF_000001215.4`, keeping existing `dm6` `k50`/RepeatMasker/TRF masks and annotations unchanged):
1. Soft-mask repeats on each query assembly with `RepeatMasker` (Drosophila library) + `trf` (`2 7 7 80 10 50 500 -m -h`). Convert reference and queries with `faToTwoBit`.
2. **`lastz` v1.04.22** (target = `dm6` per chromosome arm, query = soft-masked species contigs/chromosomes): UCSC close-*Drosophila* settings — `H=2000 E=30 K=2200 L=6000 O=400 --scores=HOXD55.q --format=lav` (with standard `--masking=50` on soft-masked query/target).
3. **Chaining & netting (UCSC Kent utils, pinned release ≥ v455):** `lavToPsl` → `axtChain -linearGap=medium -minScore=3000` (from `psl`) → `chainMergeSort` → `chainPreNet` → `chainNet -minSpace=1` → `netSyntenic` → `netToAxt` → `axtSort` → gzip to `dm6.<sp>.net.gz` and `dm6.<sp>.net.axt.gz`.
4. **Filters:** Apply the **exact Steer 129–130 parser** (`parse_net_1to1_syntenic_mask` + two-pass `parse_axt_project_to_dm6`): base-level both-strand query-overlap removal across all target chromosomes, `top`/`syn`/`inv` interiors kept, `±1 kb` buffer around every nested `inv` and top-level `-` breakpoint, `nonSyn` and `dup` excluded, exact `dm6` base-parity check (`0` mismatches required).
5. **Expected runtime & footprint:** ~15–25 min per species on 12 CPU threads (`< 4 GB` RAM per species; `~1–1.5 h` total locally, or `~15 min` total on a 32-vCPU Spot instance). **Note:** exceeds the 1-hour local ceiling slightly if run sequentially with RepeatMasker — request AWS Spot or run across 2 short sessions after approval.

---

## 2. Errors & Polymorphism in *D. simulans* (Steer 133)

### 2a. Public *D. simulans* Population Datasets (ENA/SRA Metadata Verified, 2026-12-27)

All datasets below are open-access INSDC (NCBI SRA / ENA) public-domain-style releases.

| Accession | Publication | Origin | Lines / Runs | Inbreeding | Layout / Platform | Est. Cov. / Sample | Orig. Ref. | Role |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **`PRJEB7673`** (`ERP008607`) | Jackson et al. (2017, *GBE*) | Madagascar (ancestral range) | `21` lines (`23` runs) | 9-gen full-sib | Paired-end HiSeq 2000 | `~56.5×` mean (`~59.6×` med) | `dsim r2.02` | **CHOSEN (primary deep panel)** |
| **`PRJNA318623`** (`SRP075682`) | Signor et al. (2018, *GBE*) | Zuma Beach, CA | `170` lines (`183` runs) | 15-gen full-sib | Single-end HiSeq 2500 | `~10–12.2×` mean (`~11.1×` med) | `dsim r2.02` | **CHOSEN (large-`N` panel)** |
| `PRJNA215932` (`SRP040290`) | Rogers et al. (2014, *MBE*) | Multiple African/global | `20` samples (`78` runs) | Inbred lines | Paired-end HiSeq 2500 | High (`~243×` raw/sample) | Legacy `dsim` | Excluded (small `N`, heterogeneous multi-run; redundant with `PRJEB7673`) |
| `PRJNA308281` (`SRP068763`) | Hill et al. (2016) | Global (P-element study) | `9` samples (`18` runs) | Inbred | Single-end HiSeq 2000 | `~121×` raw/sample | Legacy `dsim` | Excluded (`N=9` too small) |

*Remapping pipeline (when authorized):* Align raw reads from `PRJEB7673` and `PRJNA318623` to **`Prin_Dsim_3.1` (`GCF_016746395.2`)** with `bwa-mem2` (default scoring; mark duplicates with `samtools markdup`) and genotype jointly per panel with `bcftools mpileup/call` (diploid mode to detect residual heterozygosity in inbred lines).

### 2b. Exact Definition of a Fixed Tip Change

At each aligned site projected from `Prin_Dsim_3.1` onto `dm6`:
- **Population-callable:**
  - `≥ 15` of `21` `PRJEB7673` (MD) lines pass `GQ ≥ 30`, `10 ≤ DP ≤ 150`, `MQ ≥ 40` (and homozygous or called heterozygous), **AND**
  - `≥ 100` of `170` `PRJNA318623` (ZB) lines pass `DP ≥ 5`, `MQ ≥ 40` (and homozygous or called heterozygous).
  - Sites failing either threshold (missing data / extreme depth / low mapping quality) are **uncallable** and excluded.
- **Monomorphic (fixed) for allele $b \in \{\mathrm{A,C,G,T}\}$:**
  - Population consensus equals the assembly base: **`b == b_asm` (`Prin_Dsim_3.1`)**. Any assembly-vs-population disagreement disqualifies the site (catches residual `Prin_Dsim_3.1` sequencing/consensus errors).
  - **MD (`PRJEB7673`):** allele frequency of `b` is **`1.00`** (`0` alternate homozygote or heterozygote calls across all called MD lines).
  - **ZB (`PRJNA318623`):** allele frequency of `b` is **`≥ 0.99`** (allows at most `1` stray sequencing-error/residual-het allele out of `100+` single-end `~10×` lines while still rejecting common and low-frequency polymorphism).
- **Fixed tip change:** site is **population-callable**, **monomorphic for $b$**, and $b$ is a GC-changing substitution from the ancestral base ($b_{\text{anc}}$, strictly polarized per §3). *(Exact `bcftools` flags, multiallelic/indel-proximity filtering, `chrX` sex-specific depth bounds, and diploid-allele vs haploid-line counting for `freq_ZB ≥ 0.99` and residual hets are explicitly held in **Unresolved Item #5** to be frozen before staging.)*

### 2c. Choice-Set Handling of Polymorphic, Uncallable, or Discordant Options

- **Symmetric exclusion rule:** Every site failing §2b (uncallable, polymorphic, or assembly-discordant) is **dropped identically from BOTH the numerator (observed hits) AND the denominator (eligible options)** — whether `b_asm == b_anc` (unchanged) or `b_asm != b_anc` (changed). *(This tip/population filter applies strictly to later options and tip hits on `Prin_Dsim_3.1`, **not** to the earlier ancestral `C → P` stem substitution `T_s`, which is defined purely from `W1/W2/out1/out2`.)*
- **Why it cannot bias loss-vs-gain or period specificity:** Exclusion depends solely on mapping depth, mapping quality, residual heterozygosity, and segregating variation in `D. simulans` — **never** on the stem label (`T_s`), `D_i`, lag, `M_sj(f)`, or restoration sign. Ancestral windows `X_10` and predictors `M_sj(f)` remain fixed strictly on non-tip bases (`W1/W2/out1/out2`), so dropping an option removes an opportunity slot without altering any remaining option's score.
- **Rejected alternative:** Dropping *only* changed sites that are polymorphic while keeping unchanged polymorphic sites would deflate the numerator asymmetrically relative to the denominator and bias rates downward unevenly across local diversity ($\pi$) regimes; **it is forbidden**.

### 2d. Quarantined Pooled-Rate Interface (`QuarantinedTipAndPop`)

Replace `QuarantinedTipSeq` with `QuarantinedTipAndPop`, which encapsulates `Prin_Dsim_3.1` AND the `PRJEB7673`/`PRJNA318623` call matrices. It exposes **only** `compute_pooled_fixed_tip_rates_blind()` (guarded by an explicit caller token and zero `assert` statements), returning strictly pooled scalars (mirroring `stage2_p1_fly_feasibility.py`'s factorized `ctx_rate[64]` by `3-mer` × `block_mult[(arm, 100 kb block, GC_dir)]` empirical-Bayes pooling for `r_fixed_given_mono`; see **Unresolved Item #6** for `c_call`/`c_mono_given_call` pooling and flanking-base polarization):
1. `c_call`: fraction of strict-polarized ancestral sites passing callability (§2b);
2. `c_mono_given_call`: fraction of callable sites passing monomorphism & `Prin_Dsim_3.1` concordance;
3. `r_fixed_given_mono`: pooled rate of GC-changing fixed tip substitutions among monomorphic callable sites.

No site-level tip/population mask or call ever leaves the quarantine object during design, counting, or Step 4 simulation. In Step 4, each eligible option is dropped independently at pooled rate `1 - (c_call * c_mono_given_call)` before simulating hits (RNG seed & once-vs-per-draw timing held in **Unresolved Item #6**).

### 2e. Justified Cautious Residual Error Fraction: **`e_res = 0.10` (`10%`)**

Even after upgrading to `Prin_Dsim_3.1` and applying dual-panel fixed-call filtering, a fraction of apparent fixed tip changes will carry no genuine post-stem evolutionary signal:
1. **Residual assembly / mapping error (`≤ 1%`):** High-depth PacBio+Illumina assemblies achieve QV `44.0–46.3` (`~2.5–4 × 10⁻⁵` error/bp; Chakraborty et al. 2021), ~100× below the `~0.002–0.003` tip divergence rate; requiring concordance with two independent Illumina panels further suppresses random errors.
2. **Near-fixed segregating polymorphism leakage (`~5%–8%`):** *D. simulans* has very high ancestral nucleotide diversity (`π ≈ 0.028–0.037` at neutral short introns / 4D sites; Begun et al. 2007; Jackson et al. 2017). A high-frequency polymorphism at `f = 0.96–0.98` can pass `freq_MD = 1.00` in `n = 15–21` lines (`0.96^21 ≈ 0.42`, `0.98^15 ≈ 0.74`) and `freq_ZB ≥ 0.99` in `n = 100` cosmopolitan lines (haploid `≥ 99/100`: `0.087` at `f = 0.96`, `0.403` at `f = 0.98`; diploid `≥ 198/200`: `0.013` at `f = 0.96`, `0.235` at `f = 0.98`; note MD and ZB frequencies are correlated due to the cosmopolitan bottleneck). Cautious upper bound: `~7%` of apparent fixed changes may still be near-fixed polymorphism.
3. **Residual `sec → sim` introgression / unmasked paralogy (`~1%–2%`):** Historical gene flow exists within the *simulans* clade (Garrigan et al. 2012; Schrider et al. 2018), though biased predominantly `sim → sec`.

Summing cautiously: **`1% + 7% + 2% = 10%` → fixed `e_res = 0.10`.**

---

## 3. One Unified Polarisation Rule (Steer 132(ii))

**Fixed rule:** Require strict 4-species ancestral agreement — **`W1 == W2 == out1 == out2`** (`D. sechellia == D. melanogaster == D. yakuba == D. erecta`, all `< 4`) — for **BOTH** pooled fixed tip rates **AND** every scored later option in every choice set.

- **Reason (not chosen by event count):** The previous run required `W1 == W2 == out1 == out2` for tip rates but only `W1 == W2` for scored options. Under `C`-node ancestral polymorphism (ILS), a site where `out1` or `out2` differs from `W1 == W2` can carry an ancestral allele sorting directly into *D. simulans*, mimicking a post-stem mutation without having occurred on `P → simulans`. Requiring 4-species agreement everywhere makes the rate denominator and the scored option pool **mathematically identical** and eliminates the Pass 33 Steer 132(ii) mismatch.
- **Diagnostic only:** Report the unpolarized (`W1 == W2`) pooled rate as a non-gating descriptive diagnostic, never used in simulation or scoring.

---

## 4. The Next Blinded Count (Specified — DO NOT RUN YET)

- **Scope:** **Tree C only** (`Prin_Dsim_3.1` tip, `ASM438219v2` `W1`, `dm6` `W2`, `Prin_Dyak_Tai18E2_2.1` `out1`, `GCA_018904525.1` `out2`), autosomes `2L, 2R, 3L, 3R` combined across `intron` + `distal intergenic` (`chrX` reported separately only, excluded from verdict).
- **Unchanged parameters:** Same compartments, `k50`/RepeatMasker/TRF masks, Steer 129–130 overlap & 1 kb inv-buffer filters, `200 bp` thinning, cross-fitted 5-fold overlap weights, `±5 bp` double-site mask, `n_ok >= 60`, exact `1/10.3` + 63 grid periods, `400 / 400` early-close floor (in effective fixed hit sets after pooled `c_call * c_mono_given_call` thinning), `0.20` target effect (among genuine changes), scenario magnitudes matching `stage2_p1_fly_feasibility.py` (`b_eq_maint_040`: `β_M = 0.40`; `c_true_020` / `c_info_010` / `c_info_040`: `Δβ_M = 0.20 / 0.10 / 0.40`; `d_false_8p0_040` / `d_false_11p5_040`: `Δβ_M = 0.40` at `8.0 / 11.5 bp`; `e_blockvar_020`: `Δβ_M = 0.20, block SD = 0.20`), draw counts (`a: 1,000`, `b: 1,000`, `c_020: 400`, `c_010: 100`, `c_040: 100`, `d_8p0: 200`, `d_11p5: 200`, `e_blockvar: 200`), single permitted widening (`0.96` quantile of `|Δβ_M / SE_cl|` on `500 + 500` draws using `cal_widen` and `cal_widen + 100000`, rounded to 3 decimals, `max(1.96, ·)`), and the **four exact verdict rules**.
- **Pre-registered fresh seeds:**
  - `propensity = 2026122800`, `a_null = 2026122801`, `b_eq_maint = 2026122802`, `c_020 = 2026122803`, `c_010 = 2026122804`, `c_040 = 2026122805`, `d_8p0 = 2026122806`, `d_11p5 = 2026122807`, `e_blockvar = 2026122808`, `cal_widen = 2026122809`, `a_recheck = 2026122810`, `b_recheck = 2026122811` *(plus `p_keep` option-thinning seed — see Unresolved Item #6)*.
- **Error-injection simulation law (`e_res = 0.10`):**
  1. Independently keep each eligible option with pooled probability `p_keep = c_call * c_mono_given_call` (per compartment/context/block), re-dropping any set falling below `MIN_OPTS_PER_SET = 2`. *(Assumption/caveat: IID thinning ignores spatial clustering of uncallable or high-`π` sites, so real set-size variance across blocks will be slightly higher than simulated.)*
  2. At each surviving option, take `r_fixed = r_fixed_given_mono` and decompose hits into two independent Bernoulli components:
     - **Genuine component:** base rate `(1 - 0.10) * r_fixed`, modulated using `simulate_choices_pooled`'s exact set-level normalization `p_gen = clip(((1 - 0.10) * r_fixed * exp(eta)) / e_bar, 0, 0.99)` (preserving expected genuine hits per set; `e_bar = sum(r_fixed * exp(eta)) / sum(r_fixed)`), where true `Δβ_M` / `β_M` / block SD act **only** on the `90%` genuine changes.
     - **Error / leakage component:** `p_err = clip(0.10 * r_fixed, 0, 0.99)`, **always carrying zero effect (`β_M = 0, Δβ_M = 0`)**.
     - Observed simulated hit = `genuine_hit OR error_hit`, i.e. exact marginal probability `p_total = 1 - (1 - p_gen) * (1 - p_err)` (deducts the negligible `O(r^2)` overlap at `r ~ 0.002–0.003` rather than naive additive clipping).
  3. All four original verdict rules must pass **with errors included**:
     1. `a_null` and `b_eq_maint_040`: lower 95% CP bound of interval FPR `≤ 0.05`.
     2. `c_true_020`: lower 95% CP bound of full detection rate `≥ 0.80` (`≥ 336/400`).
     3. `e_blockvar_020`: full detection rate `≥ 0.70`.
     4. `d_false_8p0` and `d_false_11p5`: upper 95% CP bound of full detection rate `≤ 0.05`.
- **One run, FINAL:** If early close triggers (`< 400/400`) or ANY rule fails, **Pillar 1 closes permanently**. No second genome set, filter tweak, or lower error fraction.

---

## 5. The Real Test (Specified — DO NOT RUN YET)

- **Primary estimand:** Loss-minus-gain slope difference **$\Delta\beta_M$** at exact frequency $f_0 = 1/10.3\ \mathrm{bp}^{-1}$, fit via the frozen exact weighted conditional multinomial logit (`_fly_clogit_fast.c`, stratified by compartment, `|lag| × gd1 × gd2 + comp × gd2 + sign × gd2` nuisances, pooled `r_fixed` offset) with **`100 kb` block-clustered Liang–Zeger SEs**.
- **Critical value:** Use the exact `z_crit` fixed by Step 4 calibration (`1.96`, or the single widened value if Step 4 triggers widening).
- **Binary success rule (ONE LOOK — zero re-tuning):**
  $$\widehat{\Delta\beta}_M > 0 \quad \text{AND} \quad \widehat{\Delta\beta}_M - z_{\text{crit}}\,\mathrm{SE}_{\text{cl}} > 0 \quad \text{AND} \quad R_{\mathrm{nb}, 63} = \frac{\max_{P \in [10.0, 10.6]} z^2(P)}{\max_{P \in [7.5, 9.0] \cup [11.5, 13.5]} z^2(P)} \ge 2.0.$$
  Anything else is **not a success**.
- **Exact pre-registered result wording:**
  - **Pass:** *"On fixed, strict-polarized non-coding substitutions along the D. simulans terminal branch (Tree C), later GC-changing substitutions favoured restoring ~10.3 bp sequence order more strongly after an earlier disrupting substitution than after a matched order-strengthening substitution (Δβ_M = [est], 95% CI [lo, hi], R_nb = [val]). This establishes a sequence-order contrast in one lineage; it does not prove histone-facing direction or selection over phase-modulated transmission bias."*
  - **Null:** *"On fixed, strict-polarized non-coding substitutions along the D. simulans terminal branch (Tree C), the pre-registered test did not detect preferential restoration of ~10.3 bp sequence order (Δβ_M = [est], 95% CI [lo, hi], R_nb = [val])."*
  - **Wrong-direction:** *"On fixed, strict-polarized non-coding substitutions along the D. simulans terminal branch (Tree C), the loss-minus-gain slope was negative (Δβ_M = [est], 95% CI [lo, hi], R_nb = [val]), opposite to the pre-registered direction; this does not support preferential restoration of ~10.3 bp sequence order."*
- **Alternative explanations — ruled out vs NOT ruled out by loss-vs-gain $\Delta\beta_M$:**
  - **Ruled out:** (1) uniform/global GC-biased gene conversion (gBGC) or base-composition drift; (2) local `≤ 5 bp` sequence-context mutability (`±5 bp` double-masked + 3-mer pooled offset); (3) standing lag-dependent mutation clustering / MNMs shared across arms; (4) static, disruption-independent maintenance of existing `10.3 bp` order (`β_M`); (5) linear regional mutation-rate or composition heterogeneity (`100 kb` block multiplier + propensity balance on `|D_i|, Q_00, local_gc, n_opts`).
  - **NOT ruled out:** (1) **concave / nonlinear saturation** as a function of current order $Q_P$ alone (requires an independent matched-$Q_P$ control beyond this primary test); (2) **chromatin/phase-modulated gBGC or repair** whose strength varies nonlinearly with `10.3 bp` order; (3) **arm-specific lag × GC-direction clustering** not shared between losses and gains; (4) residual `dm6` reference-alignment bias, `sec → sim` introgression, or unmasked assembly/polymorphism artifacts exceeding `e_res = 0.10`.
- **Claim ceiling:** Sequence-level `~10.3 bp` GC/AT order (`Q_f`) **only**. **Zero** histone-facing claim (`stage1_histone_face_gate_passed = false`) and **zero** causal natural-selection claim.

---

## 6. Untouched Replication Group (Steer 134 — Metadata Only, ALL Groups Stay SEALED)

### 6.1 Pre-Specified Eligibility & Ranking Rule (Written Before Comparison)

All 5 gates are required: **(G1)** 5 species in `((T, W1), W2)` + two outside species (`out1, out2`), unrelated to Tree C (`melanogaster` subgroup); **(G2)** own chromosome-level reference genome (**not `dm6`**); **(G3)** single-strain long-read assemblies (`cN50 ≥ 3 Mb`) for all 5 species; **(G4)** open public population WGS panel for tip `T` (`≥ 20` samples, `≥ 20×` depth); **(G5)** moderate divergence between `T` and `W1` (`~1–5 Mya` preferred so fixed differences substantially exceed segregating polymorphism). Rank passing groups by (1) tip WGS depth × sample size, (2) assembly contiguity (`min cN50`), and (3) lower known introgression risk.

### 6.2 Metadata Comparison of Untouched *Drosophila* Groups

| Group | Proposed `T` · `W1, W2` · `out1, out2` (NCBI Acc., `cN50`) | Own Ref (`!= dm6`) | `T–W1` Split / Introgression | Tip WGS Panel (ENA/SRA) | Gates & Rank |
| --- | --- | --- | --- | --- | --- |
| ***virilis* (`montana` phylad)** | **`D. montana`** (`GCA_040285305.1`, `11.00 Mb`) · `D. flavomontana` (`GCA_040285245.1`, `9.78 Mb`), `D. lacicola` (`GCA_035045355.1`, `7.15 Mb`) · `D. virilis` (`GCF_030788295.1`, `29.14 Mb`), `D. americana` (`GCA_030788265.1`, `30.83 Mb`) | **Yes:** `D. virilis` `GCF_030788295.1` (Chr-level RefSeq) | `~2.1–3.8 Mya` (`mon–flav`; phylad `~4–9 Mya`); old inversions fixed pre-split, **but** discordance & introgression reported in *montana* phylad (Yusuf et al. 2022; see Unresolved #7) | **`PRJNA828433`** (`94` PE samples, `~71×` est. cov) + `PRJNA588720` (`6` pools) | **5/5 — RANK #1 (CHOSEN, SEALED)** |
| *obscura* | `D. pseudoobscura` (`GCF_009870125.1`, `30.71 Mb`) · `D. persimilis` (`GCA_020698555.2`, `18.75 Mb`), `D. miranda` (`GCF_003369915.1`, `11.98 Mb`) · `D. lowei` (`GCA_008121275.1`, `5.04 Mb`), `D. affinis` (`GCA_037356375.1`, `16.49 Mb`) | Yes: `D. pseudoobscura` `GCF_009870125.1` | `~1 Mya` (`pse–per`, **extensive ongoing introgression**; `mir ~2 Mya`, `low ~5–11 Mya`) | `PRJNA1413398` (`64` PE samples, `~33–62×` cov; Manat et al. *G3*) | 5/5 — Rank #2 (backup noted only; higher introgression risk & shallower `pse–per`) |
| *montium* (`serrata` subgroup) | `D. serrata` (`GCF_035046125.1`, `3.75 Mb`) · `D. birchii` (`GCA_035046345.1`, `20.24 Mb`), `D. bunnanda` (`GCA_035046265.1`, `20.72 Mb`) · `D. kikkawai` (`GCF_030179895.1`, `27.87 Mb`), `D. jambulina` (`GCA_018152175.1`, `24.62 Mb`) | Partial (`GCF_035046125.1` is Scaf, not Chr) | Crown `montium ~15–19 Mya`; `ser–bir–bun` late Pliocene/Pleistocene | `PRJNA419238` (`110` PE inbred lines, `~26×`; Reddiex et al. 2018) | Fails G2 (`serrata` not Chr-level); lower `cN50` (`3.75 Mb`) |
| *ananassae* | `D. ananassae` (`GCF_017639315.1`, `26.43 Mb`) · `D. pallidosa` (`GCA_040805635.1`, **`0.11 Mb`**), `D. bipectinata` (`GCF_030179905.1`, `18.72 Mb`) · `D. malerkotliana` (`GCA_018153235.1`, `20.14 Mb`) | Yes (`GCF_017639315.1`) | Incomplete taxon sampling (no 5th close high-`cN50` genome) | Not audited after G3 fail | Fails G3 (`pallidosa cN50 = 0.11 Mb`, only 4 strong genomes) |

### 6.3 Named Replication Group, Blinded Power Check & Unsealing Authority

- **Named primary replication group (KEPT STRICTLY SEALED):** **`virilis` group (`montana` phylad)** — tip *D. montana*, witnesses *D. flavomontana* & *D. lacicola* (`W1` vs `W2` ordering to be verified blind per **Unresolved Item #7** before defining `C → P` stem changes; *D. virilis* and *D. americana* are validly outside the *montana* phylad), reference coordinate genome *D. virilis* (**NOT `dm6`**). *(No post-hoc swapping: if `virilis` fails its blinded power check or real test, **do not substitute `obscura`**; limit the Pillar 1 claim to discovery in one lineage.)*
- **Blinded power check (when authorized):** Run the **exact** §§1–4 procedure on *D. virilis* coordinates (`lastz` pairwise alignments to `GCF_030788295.1`, Steer 129–130 filters, `PRJNA828433` fixed-call filter, strict 4-species polarization, `e_res = 0.10` mixture, `400/400` floor, identical 4 verdict rules).
- **Same success rule:** Exact §5 binary rule ($\widehat{\Delta\beta}_M > 0$, calibrated 95% CI excluding `0`, AND $R_{\mathrm{nb}} \ge 2.0$, one look).
- **Unsealing authority:** Requires **written authorization from O.J.R.** naming an exact commit SHA, strictly **after** (1) independent external audit of this design, (2) Tree C final blinded count passing, (3) Tree C real test completing and passing external audit, and (4) `virilis` blinded power check passing external audit.

---

## 7. Rough Pre-Count Feasibility Estimate (Published Figures Only — Does NOT Change Any Choice)

> **Label: ROUGH ESTIMATE ONLY.** Derived purely from published numbers and Pass 34 outputs; does **not** alter any choice above.

- **Starting point (Pass 34, legacy `droSim1`):** `N_eff,hit = 904.7 / 919.6`, power `340/400 = 85.0%` (narrowly above `336/400`). Pass 34 showed a `20%` error dilution (`0.20 → 0.16`) drops power to **`75%`** (FAIL).
- **Published polymorphism vs divergence in *D. simulans*:** `sim–sec` split `~0.25–0.5 Mya` (Garrigan et al. 2012; Schrider et al. 2018); neutral short-intron/4D `π ≈ 0.028–0.037` (Begun et al. 2007; Jackson et al. 2017; lower in constrained non-coding DNA, `~0.013–0.020`). With raw `sim` tip branch divergence `~0.002–0.003` (`strict` rate), a substantial fraction of raw apparent tip differences are segregating polymorphism, assembly errors, or shared ancestral alleles (note: the polymorphism fraction in *fixed* vs *apparent* changes depends strongly on coalescence depth vs branch length — roughly `~30%–55%` of `w501`-minus-ancestor apparent changes could be unfixed or uncallable across `MD+ZB`).
- **Competing shifts on Tree C:**
  1. Modern single-strain long-read assemblies (`Prin_Dsim_3.1`, `ASM438219v2`, `Prin_Dyak_Tai18E2_2.1`, `GCA_018904525.1`) vs CAF1: roughly **`+15% to +35%`** more intact 147 bp syntenic windows (fewer assembly gaps).
  2. Strict 4-species polarization on options (replacing `W1 == W2`): roughly **`−10% to −15%`** fewer options per set (matching Pass 33's `333/327` vs `378/370` unpolarized gap).
  3. Fixed-call + callability filtering (`PRJEB7673` `≥ 15` MD + `PRJNA318623` `≥ 100` ZB): roughly **`−30% to −60%`** fewer surviving fixed hits / options.
  4. Cautious residual error fraction (`e_res = 0.10`): dilutes true `0.20` to effective **`0.18`**, raising the required `N_eff,hit` for `≥ 80%` lower-bound power above `~1,000–1,100` per arm.
- **Combined rough projection:** **`N_eff,hit ≈ 300–650` per arm** (with effective effect `0.18`).
- **Honest bottom line:** There is a **substantial risk (`> 50%`) that the next blinded Tree C count CLOSES** — either below the `400` floor or below `80%` lower-bound power at `e_res = 0.10`. **Per §4, no parameter, genome, filter, or error fraction will be relaxed if that happens.**

---

## 8. Key Citations

1. **Chakraborty et al. (2021)**, *Genome Research* 31(3):380–396 — *D. simulans* complex PacBio+Illumina assemblies (`ASM438219v2`, `WXD1`), QV `44.0–46.3`, `dm6` reference QV `~44.3`.
2. **Kim et al. (2021)**, *eLife* 10:e66405 — 101 drosophilid ONT+Illumina assemblies (`PRJNA675888`, incl. `D. erecta` `GCA_018904525.1`).
3. **Jackson et al. (2017)**, *Genome Biology and Evolution* 9(1):102–123 — `PRJEB7673`, 21 Madagascar *D. simulans* 9-gen inbred lines, `r2.02` mapping, `π`.
4. **Signor et al. (2018)**, *Genome Biology and Evolution* 10(1):189–206 — `SRP075682` (`PRJNA318623`), 170 Zuma Beach CA *D. simulans* 15-gen inbred lines.
5. **Rogers et al. (2014)**, *Molecular Biology and Evolution* (`PRJNA215932`); **Hill, Schlötterer & Betancourt (2016)** (`PRJNA308281`).
6. **Garrigan et al. (2012)**, *Genome Research* 22(8):1499–1511; **Schrider et al. (2018)**, *PLOS Genetics* — `sim–sec` divergence `~0.25–0.5 Mya` and introgression.
7. **Begun et al. (2007)**, *PLoS Biology* 5(11):e310 — *D. simulans* `dsim_caf1` multi-strain mosaic assembly, intronic polymorphism (`π ≈ 0.028`), and divergence.
8. **Poikela et al. (`PRJNA828433`, `PRJNA939085`, `PRJNA588720`)** — *D. montana*/*D. flavomontana* WGS (`~2.1–3.8 Mya` split); **Morales-Hojas et al. (2011)** — *virilis* group phylogeny & dating (`~4–9 Mya`, pairing `(montana, lacicola)` and `(flavomontana, borealis)`); **Yusuf et al. (2022)**, *Evolution Letters* — *virilis* group phylogenetic discordance and introgression.
9. **Manat et al. (*G3*, `PRJNA1413398`)** — *D. pseudoobscura* population genomics (`60` retained / `64` sampled lines); **Korunes et al. (2021)** — *obscura* introgression.
10. **Reddiex, Allen & Chenoweth (2018)**, *G3* 8(4):1335–1346 (`PRJNA419238`) — *D. serrata* reference panel; **Conner et al. (2021)** — *montium* group divergence (`~15–19 Mya`).
11. **NCBI Datasets v2 & ENA Portal API** (metadata-only queries, 2026-12-27): all accessions, BioProjects, strains, sequencing technologies, N50s, run counts, and estimated depths verified directly.
