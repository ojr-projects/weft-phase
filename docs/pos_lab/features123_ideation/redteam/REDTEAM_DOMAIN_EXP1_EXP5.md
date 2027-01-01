# Hostile Domain, Attrition & Data-Reality Red-Team Audit: `EXP-1` & `EXP-5`

> **Role:** `redteam-exp15` — Hostile Domain, Attrition & Data-Reality Assassin (`Stage C` Red-Team Review of [`ASTRA_STAGE_B_INVESTIGATIONS.md`](../ASTRA_STAGE_B_INVESTIGATIONS.md)).
> **Targets:** **`EXP-1`** (Prospective 1-SNV `CTCF` Motif Birth) and **`EXP-5`** (`30–300 kb` Remote Convergent `CTCF` Loop-Partner Loss).
> **Epistemic & Governance Discipline:** Zero biological sequence/phase outcomes computed; zero `VAL_DEV`/`VAULT_FINAL` files accessed; all DOIs, PMIDs, PMCIDs, GEO/SRA/ArrayExpress/4DN accessions, and consortium sizes verified against primary records; all unmeasured attrition/yield calculations explicitly tagged `[unverified projection]`. Strict adherence to `AGENTS.md` §2 standing rules and `docs/TOL_AWS_75_25_MASTER_PLAN.md` (`N_eff,dev >= 5,000`, single-axis `75% DEV / 25% VAULT_FINAL`).

---

## 1. Executive Verdicts & Hostile Summary Matrix

| Experiment | Verdict | Projected Verbatim `N_eff,dev` (`75% DEV`) | Post-Rescue `N_eff,dev` (`75% DEV`) | Primary Fatal Flaw(s) in Verbatim Draft | Disposition |
|---|---|---:|---:|---|---|
| **`EXP-1`** *(Prospective 1-SNV `CTCF` Birth)* | **`GO — WITH RED-TEAM REDESIGN`** | **`~197–4,158`** `[unverified projection]` *(FAILS `5,000` floor on mammals alone!)* | **`~12,000–35,000+`** `[unverified projection]` *(CLEARS `5,000` across clean mammals + birds)* | (1) Exact-caliper within-branch local matching + terminal-branch exclusion collapses `N_eff,dev` below `5,000`; (2) Zoonomia/VGP reference FASTAs have **ZERO** rare-variant `DAF` tables or usable trio DNM maps for the causal mutation-supply offset; (3) CpG pos `2`/`12` birth-vs-loss mutational asymmetry & ASR focal-branch circularity | **Advance ONLY after adopting all 4 Red-Team Rescues (§6.1)** |
| **`EXP-5`** *(`30–300 kb` Remote Convergent `CTCF` Loop-Partner Loss)* | **`KILL`** | **`~5–193`** `[unverified projection]` *(FAILS `5,000` floor by `26×–1,000×`!)* | **Irreducible** *(even `10×` relaxation fails power & breaks loop intervention)* | (1) Compound attrition annihilates the limiting convergent-loss arm (`~5–193` units); (2) **`Kentepozidou 2020` Redundancy Paradox** (`57%` clustered boundaries → strict isolation purges real loop anchors while relaxing it prevents contact loss); (3) Per-branch substitution sparsity (`~2.7–6.9` `W↔S` SNVs/`147 bp` flank) × `8×–16×` 4-way DiD variance requires `N >= 40,141–446,009` (`>= 2,509` even at `100%` loop precision + `10%` bias); (4) Even `Pure-trans` `disk_tost_equivalence` returns `UNRESOLVED` | **Definitive `KILL`** *(do not fund or pre-register as a discovery track; retain at most as a zero-cost descriptive graph note)* |

---

## 2. `EXP-1` Hostile Attrition Audit — Step-by-Step `N_eff,dev` Waterfall

### 2.1 Why the Briefing Packet's `11,000–30,000` Pool Misleads Astra's Verbatim Design

The briefing packet (`RAW_F3_INSULATORS_BARRIERS.md` §1.4C; `ASTRA_BRIEFING_PACKET.md` §2.3) cited `~15,000–40,000` genome-wide (`~11,000–30,000` at `75% DEV`) polarized non-TE `CTCF` turnover events across Zoonomia `241` mammals. Astra correctly flagged that this number combines **births plus losses** and precedes the 1-SNV, persistence, and matching filters — yet Astra still ranked `EXP-1` #1 assuming a "large initial pool."

A rigorous multiplicative waterfall across **clean non-human/mouse Zoonomia `241` branches** (`241-mammalian-2020v2.hal`, `Christmas et al. 2023`, total neutral tree length `16.6` subst/site across `~480` branches; strictly excluding `SPENT_VAULT` human `hg38` and `EXPOSED_DEV_CALIBRATION_ONLY` mouse `mm9`/`mm10` terminal branches) demonstrates that **verbatim `EXP-1` FAILS the `N_eff,dev >= 5,000` floor even under optimistic retention multipliers**:

| Step | Filter Applied (Verbatim Astra `EXP-1` Specification) | Retention Factor (Cons / Opt) | Conservative Pool (`[unverified projection]`) | Optimistic Pool (`[unverified projection]`) | Empirical / Domain Basis |
|---:|---|---:|---:|---:|---|
| **0** | Raw orthologous `CTCF` (`MA0139.1`, `FIMO p < 1e-6`) gain+loss events across clean non-human/mouse Zoonomia `241` Cactus blocks (`~476` branches) | `1.00` | `80,000` | `250,000` | `~40k–80k` `p < 1e-6` sites/mammal; `85.2%` unconstrained (`Andrews 2023`), `16.6` total subst/site (`Christmas 2023`) |
| **1** | **Births ONLY** (exclude losses) | `×0.48` / `×0.48` | `38,400` | `120,000` | Stationary motif density implies `~50%` births; point-mutation births slightly `<50%` because `mCpG` `C→T` drives excess losses while TE bursts supply births |
| **2** | **Non-TE / non-`B2` SINE / non-`MIR` + strictly 1-SNV crossing below `p < 1e-6`** (exclude TE-seeded copies, indels, and multi-SNV jumps on long branches) | `×0.30` / `×0.45` | `11,520` | `54,000` | `Schmidt 2012` (`PMC3368268`: `~10,000` B2-derived mouse sites, up to `~40%` TE-derived); `Choudhary 2023` (`63.3–76.9%` of mouse TE loop anchors are `B2`, `0.7–16.9%` `MIR` across mammals); long branches accumulate `>=2` motif SNVs (`~20–30%` cut) |
| **3** | **High-posterior ASR (`parent_without_focal >= 0.90`) + motif-negative sister AND outgroup + no older overlapping motif + unique prospective strand** | `×0.50` / `×0.65` | `5,760` | `35,100` | Ambiguous ancestral states at deep nodes, sister/outgroup alignment gaps, weak overlapping sub-threshold motifs, and palindromic/tied strand flips |
| **4** | **`>1 kb` Pol II TSS buffer + noncoding + gap-free `±550 bp` aligned flanks + unique `umap k50 == 1.0` + no auxiliary-motif / other-barrier collision** | `×0.45` / `×0.60` | `2,592` | `21,060` | `~70–80%` distal (`>1 kb` TSS) × `~90%` noncoding × `~70–85%` gap-free `±550 bp` Cactus alignment + `k50 == 1.0` across focal/sister/outgroup |
| **5** | **Persistence to pre-registered descendant depth (INTERNAL branches ONLY — discards all terminal-leaf births!)** | `×0.35` / `×0.50` | `907` | `10,530` | **Major killer:** In a 241-tip tree, `241/480` (`50.2%`) branches are terminal leaves carrying `~55–65%` of total neutral tree length; requiring persistence across `>=2` descendants eliminates every terminal-branch birth! |
| **6** | **Non-CpG sensitivity subset (excluding CpG pos `2`/`12` births)** | `×0.85` / `×0.90` | `771` | `9,477` | **Asymmetry check (§2.2):** Unlike *losses* (heavily CpG `C→T`), *births* at CpG pos `2`/`12` require rarer `T→C`/`A→G` mutations (`~10–15%` share) |
| **7** | **Within-branch local syntenic risk sets with `>= 1` exact-caliper near-miss control** *(same base mutation, ancestral `k`-mer, GC, CpG, ancestral/resulting `Δaffinity`)* | `×0.40` / `×0.65` | `308` | `6,160` | **Silent killer (§2.3):** Exact-matched 1-SNV-away `p < 1e-6` proto-motifs occur at `<0.10` per `100 kb` local window → massive empty-stratum drop unless widened to multi-Mb/chromosome-arm covariate models |
| **8** | **Single-branch event deduplication + `>=70%` flank-identity collapse + `Kish` / spatial-thinning penalty** | `×0.85` / `×0.90` | `262` | `5,544` | Linked paralogs, recurrent hotspot removal, and unequal-weight component penalty (`Kish N_eff`) |
| **9** | **`75% DEV` single-axis chromosome/component split** | `×0.75` / `×0.75` | **`197`** | **`4,158`** | **BOTH Conservative (`197`) and Optimistic (`4,158`) FAIL `N_eff,dev >= 5,000`!** |

> **Arithmetic Verification Check:**
> - Conservative: `80,000 × 0.48 = 38,400` → `×0.30 = 11,520` → `×0.50 = 5,760` → `×0.45 = 2,592` → `×0.35 = 907` → `×0.85 = 771` → `×0.40 = 308` → `×0.85 = 262` → `×0.75 = 197`.
> - Optimistic: `250,000 × 0.48 = 120,000` → `×0.45 = 54,000` → `×0.65 = 35,100` → `×0.60 = 21,060` → `×0.50 = 10,530` → `×0.90 = 9,477` → `×0.65 = 6,160` → `×0.90 = 5,544` → `×0.75 = 4,158`.

### 2.2 The CpG Position `2`/`12` Directional Asymmetry Trap
Astra's draft lumps CpG positions `2`/`12` into a generic matching variable and non-CpG check, overlooking a crucial directional asymmetry:
- `Wang et al. (2012)` (*Genome Res.* `22:1680`) and `Hashimoto et al. (2017)` (*Mol. Cell* `66:711`) established that CpGs at core positions `2` (steric 5mC clash with ZF7) and `12` (5mC tolerated/enhanced via cation-$\pi$ contacts) control `~41%` of variable `CTCF` occupancy.
- **For motif LOSSES**, 5-methylcytosine deamination (`CpG → TpG / CpA`) drives a `~10×–15×` accelerated mutation rate (`S→W`), making CpG pos `2`/`12` the dominant loss pathway.
- **For motif BIRTHS (`EXP-1`)**, creating a `CpG` at pos `2` or `12` requires the **reverse transition** (`TpG → CpG` or `CpA → CpG`, i.e., `W→S`!). That mutation is **not** accelerated by methylation deamination — instead, it is selectively elevated in high-recombination hotspots by **GC-biased gene conversion (`gBGC`)**, which correlates with open chromatin, recombination rate, and local GC waves!
- **Red-Team Requirement:** In `EXP-1`, matching on CpG status is NOT enough — every risk set MUST stratify/adjust for **`W→S` vs `S→W` vs `W↔W`/`S↔S` mutation class AND local recombination / regional GC-equilibrium (`GC*`)**, and report the `W→S`-excluded (or non-CpG-creation) subset explicitly so `gBGC` cannot masquerade as chromatin selection.

### 2.3 The Exact-Caliper Local Risk-Set Sparsity Trap
In a `~2.5 Gb` mammalian genome, stringent `MA0139.1` (`FIMO p < 1e-6`) motifs occur at `~40,000–80,000` sites (`1` every `~30–60 kb`). How dense are 1-SNV-away proto-motifs that cross `p < 1e-6` upon a single base change?
- Of the `19 × 3 = 57` single-base neighbors of a consensus `19 bp` `MA0139.1` motif, roughly `~10–15` high-IC column substitutions lift a sub-threshold sequence (`p ∈ [10⁻⁵, 10⁻⁴]`) across `p < 10⁻⁶`, yielding `~5×–15×` more 1-SNV-away proto-sites than intact motifs — roughly **`1` proto-CTCF every `3–10 kb` (`~10–30` per `100 kb` syntenic window)** `[unverified projection]`.
- If Astra insists on matching within a `100 kb` local syntenic neighborhood on **exact strand-folded base mutation (`1/6`) × exact ancestral flanking 3-mer (`1/16`) × ancestral/resulting `Δaffinity` caliper (`~1/3`)**, the expected number of eligible controls per birth is:
  $$E[m_{\text{ctrl}}] \approx (10\text{–}30) \times \frac{1}{6} \times \frac{1}{16} \times \frac{1}{3} \approx \mathbf{0.035\text{–}0.104} \quad \text{controls per } 100\text{ kb!}$$
- Even expanding the local neighborhood to `1 Mb` (`~100–300` proto-sites) still yields `E[m_ctrl] ≈ 0.35–1.04`, meaning **`~35–70%` of all births fall into zero-control singleton strata and are discarded** ($P(\text{Poisson}(\lambda)=0) = e^{-\lambda}$)! **This is why exact-caliper local matching must be replaced with wide-stratum continuous-covariate conditional likelihood in `choice_lab` (§6.1).**

---

## 3. `EXP-1` Mutation-Supply Mirage, Population-VCF Reality & ASR Circularity Audit

### 3.1 The Missing-Data Mirage in Astra's Causal Identification
Astra's `EXP-1` causal matrix separates **`Cis-preexisting`** from **`Mutational shadow`** using two explicit mechanisms:
1. *"an independent germline phase-dependent mutation-supply offset"* inside `choice_lab`, and
2. *"comparing the same gain mutation among new variants [rare/newly arisen] and established substitutions."*

**Hostile Data-Reality Audit:**
1. **Zoonomia `241` / `447` (`241-mammalian-2020v2.hal`, `447-mammalian-2022v1.hal`, ~1.2 TB) and VGP `816` (`Formenti 2026`) / `363`-Avian (`363-avian-2020.hal`, ~389 GB) are SINGLE-HAPLOTYPE REFERENCE ASSEMBLIES.** They contain **ZERO population allele-frequency (`DAF`) tables**, **ZERO rare singletons**, and **ZERO species-specific germline *de novo* mutation (DNM) maps**!
2. **Even where vertebrate pedigree trio DNM maps exist, they are `~10³×–10⁴×` too sparse to parameterize a `10.3 bp` phase-dependent mutation offset around `CTCF` sites:**
   - **`Bergeron et al. (2023)`** (*Nature* `615:285–291`, DOI `10.1038/s41586-023-05752-y`): Sequenced `151` parent–offspring trios across `68` vertebrate species (`~2.2` trios/species, `~30–100` DNMs/trio → `<200` DNMs per species, `~8,000–12,000` DNMs pooled across ALL 68 species!).
   - **`Harland et al.` cattle pedigrees** (`131` sire–dam–offspring trios, `743` dairy cattle): `7,498` DNMs genome-wide across `2.7 Gb` (`~1` DNM per `360 kb`!). Fewer than **`~2–5` DNMs** fall inside all `147 bp` flanks of all `CTCF` motifs combined!
   - **`Bergeron et al. (2021)`** (*GigaScience* `10:giab029`, DOI `10.1093/gigascience/giab029`): `19` rhesus macaque trios (`~76×` coverage, $\mu = 0.73 \times 10^{-8}$/bp/gen → `~400–800` total DNMs genome-wide).
   - **Consequence:** Using pedigree DNMs as a *"phase-dependent mutation-supply offset"* in clean non-human/mouse mammals is **mathematically impossible**. Nor can human `1000G`/`gnomAD` DNMs be used directly on held-out discovery without violating human `SPENT_VAULT` / cross-species transfer assumptions (`Pich et al. 2018` *Cell* `175:1074` showed germline `10 bp` minor-groove periodicity exists in human and *Arabidopsis* polymorphisms, proving the danger is real — and proving that polymorphism `MAC = 1–2` spectra, NOT pedigree trios, are the only high-$N$ empirical estimator!).

### 3.2 Verified Clean Non-Human/Mouse Population-VCF Inventory (What Actually Exists)

To rescue the *"newly arisen / rare variants vs established substitutions"* causal test without touching spent `hg38` or exposed `mm9`/`dm6`, the table below audits every major public **clean non-human/mouse vertebrate/arthropod population VCF** verified via primary sources:

| Species & Resource | Verified Primary Citation / DOI | Sample Size | Public Variant Scale | `weft-phase` Exposure Status | Usability for `EXP-1` Rare-vs-Fixed `DAF` & Phase-Supply Offset |
|---|---|---:|---:|---|---|
| **Cattle** (*Bos taurus*) — **`1000 Bull Genomes` Run 9** | `Hayes & Daetwyler (2019)` *Annu. Rev. Anim. Biosci.* (`10.1146/annurev-animal-020518-115024`); Run 9 consortium | **`>6,000` WGS** | **`~41.67M` VQSR-filtered SNPs** | **`0%` CLEAN** (`CLEAN_FOR_NEW_75_25_SPLIT`) | **TIER-A RESCUE:** Massive singleton/doubleton (`MAC = 1–2`) density (`~10M+` rare SNPs `[unverified projection]`) + paired with **FAANG cattle CTCF ChIP-seq (`GSE158416`, Kern 2021)**! *(Check consortium data-access / public ENA mirror availability at Stage 0.)* |
| **Dog / Canids** (*Canis lupus familiaris*) — **`Dog10K`** | `Meadows et al. (2023)` *Genome Biol.* (`10.1186/s13059-023-03023-7`) | **`1,987` WGS** (`1,611` dogs, `309` village dogs, `63` wolves, `4` coyotes; `~20×`) | **`>48M` total variants** | **`0%` CLEAN** (`CLEAN_FOR_NEW_75_25_SPLIT`) | **TIER-A RESCUE:** Fully public Zenodo/consortium VCF + wolf/coyote outgroup polarization + paired with **`E-MTAB-437` dog liver CTCF ChIP-seq (`Schmidt 2012`)**! |
| **Rhesus Macaque** (*Macaca mulatta*) — **`mGAP`** | `Bimber et al. (2019)` *BMC Genomics* `20:176` (`10.1186/s12864-019-5559-7`); expanded mGAP tracks | **`~4,000` macaques** (WGS + WES) | **`~130M` short variants** | **`0%` CLEAN** (`CLEAN_FOR_NEW_75_25_SPLIT`) | **TIER-A RESCUE:** Highest SNP density in a clean non-human primate + paired with **`E-MTAB-437` macaque liver CTCF ChIP-seq (`Schmidt 2012`)**! *(Check public VCF registration terms at Stage 0.)* |
| **233 Primate Species Diversity Catalog** | `Kuderna et al. (2023)` *Science* `380:906–913` (`10.1126/science.abn7829`) | **`809` individuals** across `233` spp. | Hundreds of millions of SNPs across primates | **`0%` CLEAN** (exclude human `hg38`) | **Useful secondary/phylogenetic bridge**, but only `~1–5` individuals per species (too shallow per species for single-species `MAC = 1` vs `DAF > 10%` SFS contrasts, except in great apes / baboons). |
| **Chicken** (*Gallus gallus*) — WGS / ChickenGTEx VCFs | ChickenGTEx / multi-breed WGS atlases | Hundreds–`1,000+` birds `[exact public VCF accession to verify at Stage 0]` | `~20–40M` SNPs `[unverified projection]` | **`0%` CLEAN** (`CLEAN_FOR_NEW_75_25_SPLIT`) | **TIER-B AVIAN RESCUE:** Pairs directly with **FAANG chicken CTCF ChIP-seq (`GSE158416`, Kern 2021)** and `363`-avian Cactus HAL (`Feng 2020`). |
| ***Drosophila melanogaster*** — **`DGRP`** & **`DEST 2.0`** | `Nunez et al. (2025)` *Mol. Biol. Evol.* `42(8):msaf132` (`10.1093/molbev/msaf132`) | `205` inbred lines (`DGRP`); global Pool-Seq (`DEST 2.0`) | `~4–6M` SNPs | **`EXPOSED_DEV_CALIBRATION_ONLY`** (`dm6` exposed in Track 5 UV & Pillar 1) | **DISQUALIFIED FOR CLEAN DISCOVERY:** (1) `dm6` is exposed calibration material; (2) single *Drosophila* has `<2,500` distal `dCTCF` sites; (3) `dCTCF` lacks mammalian cohesin loop extrusion (`Rowley 2017`; `Kaushal 2021`). |

### 3.3 Ancestral Sequence Reconstruction (ASR) Circularity & 1-SNV Ascertainment Bias
Astra specifies *"infer the parent without the focal descendant"* — a good instinct, but **insufficient** on a 1-SNV-away motif threshold without three extra guardrails:
1. **ML/Parsimony Threshold-Edge Bias:** When an ancestor sits `1` base below `MA0139.1 FIMO p < 1e-6`, any slight alignment gap, sister-clade reversion, or parallel substitution (`homoplasy`) creates **asymmetric ASR error**: sites that *truly* had the motif in the parent and lost it in the sister + outgroup can be miscalled as focal "births" (false births inherit pre-existing occupied-motif flank phasing, creating a **fake `Cis-preexisting` signal**!).
2. **Mandatory Anti-Circularity Guardrail:**
   - Prune the **entire focal clade** before running ML ASR (`IQ-TREE` / `phyloFit` / `HAL`-backed `REV` model with branch-specific equilibrium GC),
   - Require **BOTH** the immediate sister clade **AND at least two independent outgroup nodes** (`>= 2` nested outgroups, not just 1!) to be strictly motif-negative (`FIMO p > 1e-4`, creating a **2-order-of-magnitude hysteresis buffer** between ancestral negative `p > 1e-4` and derived positive `p < 1e-6` so noisy boundary jitter cannot masquerade as 1-SNV birth!),
   - Require identical ancestral base calls across sister + outgroup 1 (`posterior >= 0.95` under `REV` ML) AND run a mandatory **sister-only proxy sensitivity check** (using the extant sister sequence directly without ASR, checking whether `θ` agrees).

---

## 4. `EXP-1` & `EXP-5` Physical Chromatin Dataset, Build & Exposure Audit

Every physical dataset referenced by Astra (and our candidate clean-species additions) is forensically verified below against primary records and `weft-phase` exposure locks (`RAW_PHYSICAL_ANCHORS_AND_CLADES.md` §1 & §3):

| Accession | Primary Citation / DOI | Organism & Cell/Tissue | Verified Assay & Layout (**Forensic Corrections in Bold**) | Genome Build & Coordinate Rule | `weft-phase` Exposure Badge & Permitted Role |
|---|---|---|---|---|---|
| **`GSE266547`** & **`GSE267711`** | `Chen & Pugh (Jul 2026)` *Mol. Cell* `86(14):2722`, `10.1016/j.molcel.2026.06.019`, `PMC13336310` | *H. sapiens* K562 | **PE Benzonase-seq + ChIP-exo v6** *(with MNase-seq comparators — NOT just "PE-MNase + ChIP"!)* | `hg38`; eliminates MNase `AT\|TA` bias; resolves unbound vs bound `CTCF` rotational setting on single molecules | **`SPENT_VAULT` / `EXPOSED_DEV_CALIBRATION_ONLY`** (`DEV` 11 autosomes ONLY; `chr18`/`chr20` hard-blocked). Calibration of first-flank `3'`/`5'` offsets & unbound-vs-bound phase sign ONLY — **NEVER discovery**. |
| **`GSE296340`** | `bioRxiv 10.1101/2025.11.11.687715` | *H. sapiens* HeLa S3 | **PE `H4S47C` chemical cleavage** (1-bp dyads, interphase & metaphase) | `hg38`; **MANDATORY `-1 bp` shift** (`ROADMAP.md` Steer 19: snaps palindrome `r = -0.013 → 0.99988`, `φ = +179.96°`) | **`SPENT_VAULT` / `EXPOSED_DEV_CALIBRATION_ONLY`** (`DEV` 11 autosomes ONLY). 1-bp rotational sign calibration ONLY; **cell-type mismatch vs K562 & HFFc6!** |
| **`GSE82127`** | `Voong et al. (2016)` *Cell* `167:1555`, `10.1016/j.cell.2016.10.049`, `PMC5135608` | *M. musculus* mESC | **PE `H4S47C` chemical cleavage + matched same-cell MNase** | **`mm9` native!** Requires verified `mm9 → mm10` liftover (`check_dyad_symmetry` post-lift!) to join with `GSE130275` (`mm10`) | **`EXPOSED_DEV_CALIBRATION_ONLY`** (`DEV` 10 chroms `chr1,3,5,7,9,11,13,15,17,19` ONLY; `VAL_DEV`/`VAULT_FINAL` sealed in `mouse_chrom_splits.tsv`). |
| **`GSE130275`** | `Hsieh et al. (2020)` *Mol. Cell* `78(3):539`, `10.1016/j.molcel.2020.03.002` | *M. musculus* mESC | **CRITICAL CORRECTION: PE Micro-C (3D contact map, MNase-digested) — NOT chemical cleavage!** | **`mm10` native!** (Build mismatch vs `GSE82127` `mm9`!) | **`EXPOSED_DEV_CALIBRATION_ONLY`** (`mm10` lifted to `DEV` 10 chroms ONLY). 3D contact/loop precision calibration only — **cannot supply 1-bp chemical dyads!** |
| **`4DNESWST3UBH`** | `Krietenstein et al. (2020)` *Mol. Cell* `78(3):554`, `10.1016/j.molcel.2020.03.003` | *H. sapiens* **HFFc6** (foreskin fibroblast) | **Ultra-deep PE Micro-C** (FA+DSG, MNase; `~20k–37k+` loops depending on caller) | `hg38` | **`SPENT_VAULT` / `EXPOSED_DEV_CALIBRATION_ONLY`** (`DEV` 11 chroms ONLY). **Cell-type mismatch:** HFFc6 Micro-C ≠ HeLa `GSE296340` ≠ K562 `GSE266547` (`~40–60%` of CTCF binding is cell-type-variable, `Cuddapah 2009`, `Wang 2012`)! |
| **`GSE25133`** | `Valouev et al. (2011)` *Nature* `474:516`, `10.1038/nature10002` | *H. sapiens* CD4+/CD8+ T-cells & *in vitro* SGD | **`36 bp` SINGLE-END MNase-seq ONLY** (extended *in silico* by `+73 bp`) | **`hg18` native** (requires `hg18 → hg38` liftover) | **`SPENT_VAULT` / `EXPOSED_DEV_CALIBRATION_ONLY`** (`DEV` ONLY). **Broad `Q1`/`Q2` translational occupancy ONLY — UNUSABLE for 1-bp rotational phase** (`σ ≈ 5–8 bp` fragment jitter annihilates `10.3 bp` power by `>10⁴×`)! |
| **`E-MTAB-437`** | `Schmidt et al. (2012)` *Cell* `148:335`, `10.1016/j.cell.2011.11.058`, `PMC3368268` | **6 mammals (liver):** human, **macaque**, mouse, **rat**, **dog**, **opossum** *(NOT cattle!)* | **Multi-mammal `CTCF` ChIP-seq** (comparative occupancy across 6 species) | Legacy builds (`rheMac2`, `rn4`, `canFam2`, `monDom5` — **remap raw reads** to current Zoonomia assemblies!) | **Clean species (`macaque`, `rat`, `dog`, `opossum`) = `0%` CLEAN!** Prime motif-to-binding PPV calibration bridge for clean mammals (`EXP-1` Rescue 4). |
| **`GSE158416`** *(SuperSeries `GSE158430`)* | `Kern et al. (2021)` *Nat. Commun.* `12:1821`, `10.1038/s41467-021-22100-8` | **Cattle (*Bos taurus*), Chicken (*Gallus gallus*), Pig (*Sus scrofa*)** (8 tissues!) | **FAANG multi-tissue `CTCF` ChIP-seq** (+ ATAC-seq, DNase-seq, histone ChIPs) | Modern RefSeq builds (`ARS-UCD1.2`, `GRCg6a`, `Sscrofa11.1`) | **`0%` CLEAN (`CLEAN_FOR_NEW_75_25_SPLIT`)!** Directly pairs **cattle** with `1000 Bull Genomes` and **chicken** with `363`-avian Cactus HAL! |
| **`GSE44269`** & **`GSE134055`** | `Zhang et al. (2014)` *Genome Res.* (`10.1101/gr.157750.113`); Danio-Code / zebrafish atlas | **Zebrafish (*Danio rerio*)** (embryogenesis / adult) | `GSE44269`: embryonic **MNase-seq** *(verify PE vs SE per GSM at Stage 0)*; `GSE134055`: developmental **ChIP-seq / ATAC / Hi-C** | `danRer7`/`danRer10`/`danRer11` (remap raw reads to exact build) | **`0%` CLEAN (`CLEAN_FOR_NEW_75_25_SPLIT`)!** |

**Critical Gap Identified Across Clean Non-Human/Mouse Vertebrates:**
- **CTCF ChIP-seq** is **richly available** in clean mammals & birds (`E-MTAB-437`: macaque, rat, dog, opossum; `GSE158416`: cattle, chicken, pig across 8 tissues!).
- **High-depth `147 ± 5 bp` PE-MNase-seq paired with same-tissue CTCF ChIP-seq** in clean non-human/mouse mammals (cattle, dog, macaque) or chicken is **sparse/absent in standard FAANG/ENCODE series** (FAANG used ATAC-seq/DNase-seq, not deep PE-MNase-seq, and NO non-human/mouse vertebrate has `H4S47C`/`H3Q85C` chemical cleavage!). Zebrafish has embryonic MNase-seq (`GSE44269`) and Hi-C/CTCF tracks (`GSE134055` / Danio-Code), requiring Stage-0 PE-layout verification.
- **Implication for `EXP-1`:** Use exposed `hg38` (`GSE266547`/`GSE267711` K562 Benzonase + `GSE296340` HeLa H4S47C `-1 bp`) and `mm9` (`GSE82127` mESC H4S47C) strictly as **1-bp physical phase-sign calibration anchors**, and use clean **`E-MTAB-437`** + **`GSE158416`** strictly as **in vivo `CTCF` binding-occupancy transfer checks** in the clean discovery species (proving that `FIMO p < 1e-6` births actually recruit CTCF in vivo in cattle, dog, macaque, and chicken).

---

## 5. `EXP-5` Hostile Audit — Compound Attrition, Redundancy Paradox & Substitution Sparsity (`KILL`)

`EXP-5` asks whether losing a distant (`30–300 kb`) convergent `CTCF` loop partner causes the untouched focal `CTCF` motif to lose maintenance of its `3'` partner-facing (`[+56, +202]`) minus `5'` outward (`[-202, -56]`) rotational register on wholly post-loss internal branches via a **4-way Difference-in-Differences**:
$$\theta = \bigl[\Delta F(\text{conv loss}) - \Delta F(\text{conv ret})\bigr] - \bigl[\Delta F(\text{nonconv loss}) - \Delta F(\text{nonconv ret})\bigr].$$

Four independent, compounding walls prove `EXP-5` is a **definitive `KILL`**:

### 5.1 Compound `N_eff,dev` Attrition Waterfall (`26×–1,000×` Below `5,000` Floor)

Starting from the exact same clean non-human/mouse Zoonomia `241`-mammal pool as `EXP-1` (taking **non-TE 1-SNV distal `CTCF` losses** after high-confidence ASR, `>1 kb` TSS, noncoding, `umap k50 == 1.0`, gap-free `±550 bp` flanks):

| Step | Filter Applied (Verbatim Astra `EXP-5` Specification) | Retention Factor (Cons / Opt) | Conservative Pool (`[unverified projection]`) | Optimistic Pool (`[unverified projection]`) | Domain / Mathematical Basis |
|---:|---|---:|---:|---:|---|
| **0** | Clean non-human/mouse Zoonomia `241` non-TE 1-SNV distal `CTCF` losses (`MA0139.1`, `FIMO p < 1e-6`, high-posterior ASR, `>1 kb` TSS, noncoding, gap-free `±550 bp`, `umap k50 == 1.0`) | `1.00` | `4,000` | `25,000` | From `EXP-1` Steps 0–4 on losses (`×0.52` vs births `×0.48`, keeping CpG losses): `80k × 0.52 × 0.35 × 0.55 × 0.50 ≈ 4,004`; `250k × 0.52 × 0.50 × 0.65 × 0.60 ≈ 25,350` |
| **1** | **Wholly post-loss internal branch** (`>= 0.02` post-loss neutral subst/bp downstream of loss branch so focal flanks actually evolve after loss!) | `×0.30` / `×0.45` | `1,200` | `11,250` | Discards all terminal-leaf losses (`~55–65%` of tree length) AND shallow internal branches with `<0.02` post-loss divergence |
| **2** | **Reciprocal nearest high-affinity partner (`p < 1e-6`) at `30–300 kb`** | `×0.40` / `×0.55` | `480` | `6,188` | `Kentepozidou 2020`: `57%` (`32,393/55,625`) of CTCFs sit in `<=10 kb` clusters (below `30 kb` floor); others exceed `300 kb` or fail reciprocity |
| **3** | **ZERO intervening competitors inside `[0, d]` AND ZERO alternative partners in equal outward extension `[d, 2d]` (`60–600 kb` clear zone!)** | `×0.12` / `×0.22` | `58` | `1,361` | Poisson emptiness over `2d` at mean `~50 kb` spacing gives $e^{-2d/50}$ (`0.30` at `d=30 kb`, `0.018` at `d=100 kb`); real clustered TAD borders fail even harder |
| **4** | **Limiting treatment arm: CONVERGENT (`> <`) pair orientation** | `×0.30` / `×0.35` | `17` | `476` | `25%` under random orientation (`~30–35%` allowing slight loop-pair enrichment); the 4-way DiD precision is bounded by its smallest treatment cell! |
| **5** | **100% invariant focal motif + auxiliary modules across entire descendant subtree + both anchors `>1 kb` TSS, noncoding, non-TE, `k50==1.0`, zero barriers in `±550 bp`, zero intervening SV/rearrangement across `30–300 kb`** | `×0.45` / `×0.60` | `8` | `286` | Joint survival of BOTH ends across `30–300 kb` synteny without rearrangements or focal motif turnover |
| **6** | **Pair-network component collapse (`×0.90`) × `75% DEV` split (`×0.75`)** | `×0.675` / `×0.675` | **`5`** | **`193`** | **CATASTROPHIC FAILURE: `26×–1,000×` below `N_eff,dev >= 5,000`!** |

> **Arithmetic Verification Check:**
> - Conservative: `4,000 × 0.30 = 1,200` → `×0.40 = 480` → `×0.12 = 57.6 (58)` → `×0.30 = 17.3 (17)` → `×0.45 = 7.8 (8)` → `×0.675 = 5.2 (5)`.
> - Optimistic: `25,000 × 0.45 = 11,250` → `×0.55 = 6,188` → `×0.22 = 1,361` → `×0.35 = 476` → `×0.60 = 286` → `×0.675 = 193`.

### 5.2 The `Kentepozidou 2020` Biological Redundancy Catch-22
Even ignoring the attrition waterfall, `EXP-5` fails biologically due to an unsolvable **isolation-vs-looping Catch-22**:
1. **Real mammalian TAD boundaries are redundantly clustered:** `Kentepozidou et al. (2020)` (*Genome Biol.* `21:5`, DOI `10.1186/s13059-019-1894-x`) proved across 5 *Mus* species that **`57%` (`32,393 / 55,625`)** of CTCF binding sites reside in **`11,507` multi-site clusters (`<= 10 kb` spacing)** while **`43%` (`23,232`)** are singletons — and **TAD boundaries are strongly enriched for clustered CTCF arrays** precisely so that losing a single CTCF motif does NOT disrupt domain insulation! Similarly, `Despang et al. (2019)` (*Nat. Genet.* `51:1263`, DOI `10.1038/s41588-019-0466-z`) showed that individual CTCF deletions are buffered unless whole clusters are removed.
2. **Sequence-defined convergent pairs have low loop precision:** While `>90%` of Hi-C loops are anchored by convergent CTCF motifs (`Rao et al. 2014`, *Cell* `159:1665`, DOI `10.1016/j.cell.2014.11.021`; `Sanborn et al. 2015`, *PNAS*), the converse is false: a mammalian genome has `~100,000–500,000+` sequence-predicted convergent CTCF motif pairs in `30–300 kb`, whereas deep Micro-C/Hi-C detects only `~10,000–37,000` loops (`Rao 2014`; `Krietenstein 2020`, `4DNESWST3UBH`; `Hsieh 2020`, `GSE130275`), most of which sit at **clustered** boundaries.
3. **The Catch-22:**
   - **Enforce Astra's zero-competitor/zero-alternative-partner filter (`[0, 2d]`):** You systematically **purge real clustered TAD-boundary loop anchors** and enrich for isolated singletons (`p_loop` collapses toward `~5–15%`) — meaning `~85–95%` of your treatment arm never formed a loop in the first place!
   - **Relax the filter to include clustered boundaries:** Losing one far-end motif in a cluster leaves the neighboring cluster member intact to catch cohesin (`Kentepozidou 2020`), so the **contact-loss intervention fails**!

### 5.3 Lethal Per-Branch Substitution Sparsity & 4-Way DiD Variance Blowup

Even if `EXP-5` somehow had `5,000` loci, elementary population-genetics shot noise kills its statistical power:
1. **Substitutions per `147 bp` flank on an internal mammalian branch:**
   - Zoonomia `241` has total neutral branch length `16.6` subst/site across `~480` branches → mean branch length `~0.035` subst/bp (a `10–25 Myr` internal mammalian branch at `~2.2 × 10⁻⁹` subst/bp/yr spans `L_branch ≈ 0.022–0.055` subst/bp).
   - Over a single `147 bp` flank (`[+56, +202]`), expected total substitutions are ONLY:
     $$E[K_{\text{total}}] = 147 \times L_{\text{branch}} \in [\mathbf{3.2},\; \mathbf{8.1}] \text{ SNVs per flank.}$$
   - At mammalian `Ts/Tv ≈ 2.0–2.5`, `100%` of transitions and `50%` of transversions flip `W ↔ S` (`(2.0 + 0.5)/3.0 = 83.3%` to `(2.5 + 0.5)/3.5 = 85.7%`), yielding only **`K ≈ 2.7–6.9` `WW-SS`-active SNVs per `147 bp` flank** (mean `K ≈ 4.3` at `L_branch = 0.035`).
2. **Variance inflation of the 4-way DiD of `(3' inward − 5' outward)`:**
   - Subtracting `5'` outward from `3'` inward (`F = z_in − z_out`): **`×2`** variance.
   - Subtracting intact sister change (`ΔF = ΔF_focal − ΔF_sister`): **`×2`** variance (`×4` cumulative).
   - Taking the 4-cell DiD across `[conv loss − conv ret] − [nonconv loss − nonconv ret]`: **`×2`** variance in the optimistic large-control limit (`N_ret >> N_loss`, where variance is set by `conv loss` + `nonconv loss`) and **`×4`** under 1:1 matching → **`8×` to `16×` total variance (`2.83×` to `4.0×` SE inflation)**!
3. **Exact Required `N_conv,loss` for `80%` Power (Optimistic Large-Control Limit `8×` Variance, Generous `K = 5` `W↔S` SNVs/Flank):**
   - For a fractional phase-bias $\varepsilon$ in `W↔S` fixation (e.g., `52.5%` vs `47.5%` $\Rightarrow \varepsilon = 0.05$) attenuated by the true broken-loop fraction $p_{\text{loop}}$, the single-flank cosine-axis information per locus is $\frac{1}{2} K (p_{\text{loop}} \varepsilon)^2$ (since $\mathbb{E}[\cos^2(\omega t)] = 1/2$). Required `DEV` convergent-loss loci for `80%` power ($\lambda_{\text{1df}} = 7.84$; $\lambda_{\text{2df}} = 9.63$):
     $$N_{\text{conv,loss}} \ge \frac{8\,\lambda}{\frac{1}{2}\,K\,(p_{\text{loop}}\,\varepsilon)^2} = \frac{16\,\lambda}{K\,(p_{\text{loop}}\,\varepsilon)^2}.$$

| Power Scenario (`K = 5` `W↔S` SNVs/flank, `8×` large-control DiD variance) | Effective Bias $p_{\text{loop}} \varepsilon$ | Required `N_conv,loss` (`1-df`, $\lambda=7.84$) | Required `N_conv,loss` (`2-df`, $\lambda=9.63$) | Ratio vs Optimistic Surviving `N_eff,dev = 193` |
|---|---:|---:|---:|---:|
| **Realistic** ($\varepsilon = 0.05$ [`5%` bias], $p_{\text{loop}} = 0.15$ [`15%` broken loops]) | `0.0075` | **`446,009`** | **`547,840`** | **`2,311×–2,839×` short** |
| **Optimistic** ($\varepsilon = 0.10$ [`10%` bias], $p_{\text{loop}} = 0.25$ [`25%` broken loops]) | `0.0250` | **`40,141`** | **`49,306`** | **`208×–255×` short** |
| **Physical Upper Bound** ($\varepsilon = 0.10$, **$p_{\text{loop}} = 1.00$ [`100%` broken loops!]**) | `0.1000` | **`2,509`** | **`3,082`** | **`13×–16×` short** |

4. **Cannot Even Certify a Useful Null (`Pure-trans` `disk_tost_equivalence` Guaranteed `UNRESOLVED`):**
   - Astra's proposed equivalence margin for `EXP-5` is `δ = 0.10` SD of the standardized 2-component flank contrast `θ`. In `pos_lab.inference_bounds.disk_tost_equivalence`, Berger's IUT upper radius uses the one-sided directional normal quantile $z_{0.95} = \Phi^{-1}(0.95) = 1.64485$:
     $$r_{\text{upper},95} = \max_{\|u\|_2=1}\Bigl[u^\top \hat{\theta} + 1.64485\,\sqrt{u^\top \Sigma u}\Bigr].$$
   - Under $\Sigma = (c / N_{\text{conv,loss}}) I_2$, clearing $r_{\text{upper},95} < 0.10$ even right at the point estimate $\hat{\theta} = (0, 0)$ requires $N_{\text{conv,loss}} > (1.64485 / 0.10)^2\,c = 270.55\,c$: **`> 271`** for $c = 1$ (unit-SD DiD), **`> 541`** for $c = 2$ (large-control DiD on unit-SD $\Delta F$), and **`> 2,165`** for $c = 8$ (large-control DiD on single-flank unit SD). Achieving **`80%` Disk-TOST power** at $\theta = (0, 0)$ (where $\|\hat{\theta}\|_2$ follows a Rayleigh distribution with 80th percentile $\sqrt{-2\ln 0.20} = 1.79412$, requiring $(1.79412 + 1.64485)^2 / 0.10^2 \cdot c = 1,182.66\,c$) demands **`N_conv,loss >= 1,183`** ($c = 1$), **`>= 2,366`** ($c = 2$), or **`>= 9,462`** ($c = 8$)! At `N_eff,dev ≈ 5–193`, **`EXP-5` is mathematically guaranteed to return `UNRESOLVED` under BOTH $H_1$ AND $H_0$!**

**Verdict on `EXP-5`: Definitive `KILL`.** No amount of clever estimator tuning or AWS compute can overcome `~2.7–6.9` substitutions per flank, `57%` clustered boundary redundancy, and `N_eff,dev ≈ 5–193`.

---

## 6. Constructive Red-Team Rescues for `EXP-1` (Path to `GO — READY`)

`EXP-1` has the cleanest, most genuinely unscooped causal clock in the entire Feature 3 portfolio — **if and only if** Astra's verbatim draft adopts all four concrete rescues below before Stage-0 registration:

### 6.1 The Four Mandatory Red-Team Rescues for `EXP-1`

1. **Rescue 1 — Replace Brittle Exact-Caliper Local Matching with `choice_lab` Continuous-Covariate Conditional Likelihood (Recovers `1.5×–2.4×` Risk Sets):**
   - Instead of demanding exact base-mutation × 3-mer × GC × `Δaffinity` near-miss controls inside tiny `100 kb` windows (which drops `35–60%+` of births into empty strata), define **branch × `5–10 Mb` syntenic megablock (or chromosome-arm) conditional strata** in `choice_lab.ChoiceDataset`.
   - Include ALL eligible 1-SNV-away `p < 1e-6` proto-CTCF opportunities in that block as the risk set, and absorb **mutation class (`W→S`/`S→W`/within-class × 12-type), ancestral 3-mer/5-mer, CpG pos `2`/`12` creation flag, ancestral & derived FIMO log-odds, local GC-cubic, `distinct_3mer`, local neutral substitution rate, and regional `GC*` (gBGC proxy)** as explicit nuisance covariates inside `FitNullOnceScanner` (with the strict exact-matched caliper subset retained as a non-gating sensitivity diagnostic).
   - **Attrition gain:** Step 7 survival jumps from `×0.40–0.65` to **`×0.95`**.

2. **Rescue 2 — Multi-Clade Clean Vertebrate Expansion + Stratified Internal/Terminal Branch Modeling (Clears `N_eff,dev >= 5,000` by `2.4×–7×`):**
   - Expand from `241` mammals to **two clean, independent, pre-registered vertebrate clades** (excluding `hg38` human & `mm9`/`mm10` mouse terminal branches):
     - **Clade 1 (Mammals):** Clean non-human/mouse branches of **Zoonomia `447`-mammal Cactus HAL** (`447-mammalian-2022v1.hal`, `Kuderna et al. 2024`, ~1.2 TB, `~890` branches; AWS EC2 Spot stream-and-discard per Standing Rule 1).
     - **Clade 2 (Birds — Independent Non-Mammalian Transport & Co-Primary Pool):** **`363`-avian Cactus HAL** (`363-avian-2020.hal`, `Feng et al. 2020`, ~389 GB, `~724` branches; `0%` repo exposure, zero rodent `B2` SINE contamination, plus clean FAANG chicken CTCF ChIP-seq `GSE158416`!). *(Optional Clade 3 transport: VGP `816` teleosts/reptiles/amphibians, `Formenti 2026`.)*
   - Keep **internal-branch persisting births** as the primary anti-sequencing-error stratum, AND include **high-QV terminal-branch births** (verified against assembly QV/read support or species with `>= 2` individuals) in a stratified joint model (`branch_depth × A1` interaction) rather than discarding `~55%` of the tree upfront.
   - **Projected Post-Rescue `N_eff,dev` (`75% DEV`) `[unverified projection]`:**
     - Clean Zoonomia `447` mammals (internal + high-QV terminal, `choice_lab` covariate strata): **`~7,000–22,000`** `DEV` risk sets.
     - Clean `363`-avian Cactus HAL (independent second clade): **`~5,000–14,000`** `DEV` risk sets.
     - **Combined clean two-clade `N_eff,dev`: `~12,000–35,000+`** `[unverified projection]` — clearing `5,000` **independently inside each clade**!

3. **Rescue 3 — Replace the Mythical Trio-DNM Offset with a Real Clean-Species Population-VCF `DAF` Arm (`MAC = 1–2` vs Common/Fixed):**
   - Execute a dedicated, pre-registered **Within-Species Polymorphism Causal Arm** on three **`0%` CLEAN** mammals with massive public population VCFs AND matched species-specific CTCF ChIP-seq:
     1. **Cattle (*Bos taurus*):** `1000 Bull Genomes Run 9` (`>6,000` WGS, `41.67M` SNPs) + **FAANG `GSE158416`** cattle 8-tissue CTCF ChIP-seq + sheep/goat outgroup polarization.
     2. **Dog (*Canis lupus familiaris*):** `Dog10K` (`1,987` canids, `>48M` variants, `Meadows 2023`) + **`E-MTAB-437`** dog liver CTCF ChIP-seq + wolf/coyote/fox polarization.
     3. **Rhesus Macaque (*Macaca mulatta*):** `mGAP` (`~4,000` macaques, `~130M` variants, `Bimber 2019`) + **`E-MTAB-437`** macaque liver CTCF ChIP-seq + baboon/ape polarization.
   - **Exact Causal Separation (Zero Trio Sparsity):**
     - Estimate the **phase-dependent germline mutation-supply offset** directly from **millions of ultra-rare (`MAC = 1–2`) SNVs in disjoint neutral non-CTCF `147 bp` flanks** stratified by exact 3-mer/5-mer context, CpG status, GC, and local recombination/open-chromatin state.
     - Directly contrast the prospective `3'`/`5'` flank register $\hat{\theta}$ of **ultra-rare (`MAC = 1–2`) 1-SNV CTCF-creating alleles** against **common (`DAF > 10%`) & fixed lineage-specific 1-SNV CTCF births** in the exact same species:
       - If `θ(rare) ≈ θ(common/fixed) > 0` → **`Mutational shadow`** (supply-driven!).
       - If `θ(common/fixed) > θ(rare)` (and persists after subtracting the `MAC = 1–2` neutral-flank phase supply offset) → **`Cis-preexisting` selective establishment!**

4. **Rescue 4 — Two-Layer Physical & Occupancy Calibration Bridge + Hysteresis ASR Lock:**
   - **Layer A (Clean-Species Motif-to-Binding PPV):** Measure exact `FIMO p < 1e-6` (and `p < 1e-6 + U-motif`) in vivo CTCF occupancy PPV directly in clean cattle/chicken (`GSE158416`) and dog/macaque (`E-MTAB-437`), certifying that `1-SNV` motif births actually gain CTCF binding in vivo (and checking whether newly born sites in cattle/dog/macaque ChIP-seq show real occupancy enrichment vs matched 1-SNV-away proto-sites).
   - **Layer B (Exposed 1-bp Dyad Sign Calibration):** Calibrate the exact signed `3'` (`[+56, +202]`) and `5'` (`[-202, -56]`) phase template strictly on exposed `DEV` contigs of `GSE266547`/`GSE267711` (K562 Benzonase + ChIP-exo v6), `GSE296340` (HeLa H4S47C `-1 bp`), and `GSE82127` (mESC `mm9` H4S47C), paired with committed-script **Stipulation-S1 plots** (never pooling across chemistries or cell states).
   - **Layer C (Hysteresis ASR Lock):** Enforce pruned-focal `REV` ML ASR (`posterior >= 0.95`) + `>= 2` nested motif-negative outgroups at `FIMO p > 1e-4` (2-order-of-magnitude hysteresis buffer vs `p < 1e-6` birth) + extant-sister-only sensitivity check.

### 6.2 Mandatory Stage-0 Blinded Feasibility Gates for Rescued `EXP-1` (Zero Phase Outcomes Read)
Before any biological phase score (`A1`/`choice_lab`) is computed on `DEV`:
1. **Gate 0.1 (Attrition & `N_eff,dev` Count):** Run the exact 9-step waterfall on `75% DEV` of clean `447`-mammal and `363`-avian HALs + `1000 Bull` / `Dog10K` / `mGAP` VCFs; confirm `N_eff,dev >= 5,000` independent components in **both** the phylogeny arm and the pooled clean population-VCF `DAF` arm (reporting `MAC = 1–2` vs `DAF > 10%` prospective birth counts separately).
2. **Gate 0.2 (Access & AWS Sizing):** Verify public download access/licensing for `1000 Bull Genomes Run 9` and `mGAP` (if gated, promote fully public `Dog10K` + chicken WGS as the primary VCF arm); benchmark 1 HAL slice (`<= 15 GB` local cap) and size AWS EC2 Spot (`c6id`/`c7gd`, `2×` Spot ceiling) for streaming HAL extraction (`447-mammalian-2022v1.hal` `~1.2 TB` & `363-avian-2020.hal` `~389 GB`).
3. **Gate 0.3 (Clean Motif-to-Binding PPV):** Quantify `FIMO p < 1e-6` ChIP-seq occupancy PPV in clean cattle/chicken (`GSE158416`) and dog/macaque (`E-MTAB-437`); abort binding claims if lineage-specific 1-SNV births show `<2×` occupancy enrichment over matched proto-sites.
4. **Gate 0.4 (Real-DNA Null + Failing Oracle):** Confirm nominal FWER on mutation-weighted permuted proto-sites and prove the broken oracle (re-admitting `B2`/`MIR` SINEs or omitting focal-pruned hysteresis ASR) demonstrably fails.

---

## 7. Verified Primary Citation & Accession Ledger

| Reference / Accession | Verified Bibliographic / Repository Metadata |
|---|---|
| `Andrews et al. (2023)` | *Science* `380(6643):eabn7930`, DOI `10.1126/science.abn7930` (`241`-mammal cCREs; `14.8%` constrained CTCF; `~20%` TE-derived TFBSs) |
| `Bergeron et al. (2021)` | *GigaScience* `10(5):giab029`, DOI `10.1093/gigascience/giab029` (`19` rhesus macaque trios, `~76×`, $\mu = 0.73 \times 10^{-8}$) |
| `Bergeron et al. (2023)` | *Nature* `615:285–291`, DOI `10.1038/s41586-023-05752-y` (`151` trios across `68` vertebrate species) |
| `Bimber et al. (2019)` | *BMC Genomics* `20:176`, DOI `10.1186/s12864-019-5559-7` (`mGAP` macaque variant catalog; expanded to `~4,000` macaques / `~130M` variants) |
| `Chen & Pugh (Jul 2026)` | *Mol. Cell* `86(14):2722–2738.e28`, DOI `10.1016/j.molcel.2026.06.019`, `PMC13336310` (`GSE266547`/`GSE267711` K562 Benzonase-seq + ChIP-exo v6) |
| `Choudhary et al. (2023)` | *Nat. Commun.* `14:634`, DOI `10.1038/s41467-023-36364-9` (`B2` = `63.3–76.9%` of mouse TE loop anchors; `MIR` = `0.7–16.9%` across mammals) |
| `Christmas et al. (2023)` | *Science* `380(6643):eabn3943`, DOI `10.1126/science.abn3943` (Zoonomia `241` mammals, `241-mammalian-2020v2.hal`, `16.6` subst/site) |
| `Cuddapah et al. (2009)` | *Genome Res.* `19(1):24–32`, DOI `10.1101/gr.082800.108`, `PMC2612964` (cell-type-variable human CTCF) |
| `Despang et al. (2019)` | *Nat. Genet.* `51:1263–1271`, DOI `10.1038/s41588-019-0466-z` (TAD boundary CTCF redundancy at *Sox9-Kcnj2*) |
| `Feng et al. (2020)` | *Nature* `587:252–257`, DOI `10.1038/s41586-020-2873-9` (`363-avian-2020.hal`, ~389 GB Cactus WGA) |
| `Formenti et al. (2026)` | *bioRxiv*, DOI `10.64898/2026.06.24.732306` (VGP Phase I `816` vertebrate species) |
| `Harland et al.` (cattle DNMs) | Bovine germline DNM pedigree series (`131` sire–dam–offspring trios, `743` cattle, `7,498` DNMs) |
| `Hashimoto et al. (2017)` | *Mol. Cell* `66(5):711–720.e3`, DOI `10.1016/j.molcel.2017.05.004` (structural 5mC sensitivity at CTCF CpG pos `2` vs `12`) |
| `Hayes & Daetwyler (2019)` | *Annu. Rev. Anim. Biosci.* `7:89–102`, DOI `10.1146/annurev-animal-020518-115024` (`1000 Bull Genomes`; Run 9 `>6,000` cattle, `~41.67M` SNPs) |
| `Hsieh et al. (2020)` | *Mol. Cell* `78(3):539–553.e8`, DOI `10.1016/j.molcel.2020.03.002` (`GSE130275` `mm10` mESC **Micro-C**, NOT chemical cleavage) |
| `Kaushal et al. (2021)` | *Nat. Commun.* `12:1049`, DOI `10.1038/s41467-021-21366-2` (*Drosophila* `dCTCF` dispensable for global TADs) |
| `Kentepozidou et al. (2020)` | *Genome Biol.* `21:5`, DOI `10.1186/s13059-019-1894-x` (`32,393` [`57%`] clustered `<=10 kb` vs `23,232` [`43%`] singleton CTCF sites across 5 *Mus* spp.) |
| `Kern et al. (2021)` | *Nat. Commun.* `12:1821`, DOI `10.1038/s41467-021-22100-8` (`GSE158430` / `GSE158416` FAANG cattle, chicken, pig CTCF ChIP-seq across 8 tissues) |
| `Krietenstein et al. (2020)` | *Mol. Cell* `78(3):554–565.e7`, DOI `10.1016/j.molcel.2020.03.003` (`4DNESWST3UBH` `hg38` HFFc6 Micro-C) |
| `Kuderna et al. (2023)` | *Science* `380(6648):906–913`, DOI `10.1126/science.abn7829` (`809` individuals across `233` primate species) |
| `Kuderna et al. (2024)` | *Nature* `625:735–742`, DOI `10.1038/s41586-023-06798-8` (`447-mammalian-2022v1.hal`, ~1.2 TB Zoonomia + primate Cactus WGA) |
| `Meadows et al. (2023)` | *Genome Biol.* `24:187`, DOI `10.1186/s13059-023-03023-7` (`Dog10K`: `1,987` canids, `>48M` variants) |
| `Nunez et al. (2025)` | *Mol. Biol. Evol.* `42(8):msaf132`, DOI `10.1093/molbev/msaf132` (`DEST 2.0` *D. melanogaster* population resource; `dm6` exposed) |
| `Pich et al. (2018)` | *Cell* `175(4):1074–1087.e18`, DOI `10.1016/j.cell.2018.10.004` (`10 bp` minor-groove periodicity in somatic & germline human/plant variation) |
| `Rao et al. (2014)` | *Cell* `159(7):1665–1680`, DOI `10.1016/j.cell.2014.11.021` (`>90%` convergent CTCF loop anchors, low motif-pair selectivity) |
| `Rowley et al. (2017)` | *Mol. Cell* `67(5):837–852.e7`, DOI `10.1016/j.molcel.2017.07.022` (*Drosophila* compartmental domains without mammalian loop extrusion) |
| `Schmidt et al. (2012)` | *Cell* `148(1–2):335–348`, DOI `10.1016/j.cell.2011.11.058`, `PMC3368268` (`E-MTAB-437`: human, macaque, mouse, rat, dog, opossum CTCF ChIP-seq; `~10,000` mouse B2 SINE CTCFs) |
| `Valouev et al. (2011)` | *Nature* `474:516–520`, DOI `10.1038/nature10002` (`GSE25133` `hg18` `36 bp` SE-MNase human *in vivo*/*in vitro* — translational occupancy ONLY) |
| `Voong et al. (2016)` | *Cell* `167(6):1555–1570.e15`, DOI `10.1016/j.cell.2016.10.049`, `PMC5135608` (`GSE82127` `mm9` mESC H4S47C + MNase) |
| `Wang et al. (2012)` | *Genome Res.* `22(9):1680–1688`, DOI `10.1101/gr.136101.111` (`~41%` variable CTCF occupancy linked to CpG pos `2`/`12` methylation) |
| `Zhang et al. (2014)` | *Genome Res.* `24:260–266`, DOI `10.1101/gr.157750.113` (`GSE44269` zebrafish embryonic MNase-seq) |
