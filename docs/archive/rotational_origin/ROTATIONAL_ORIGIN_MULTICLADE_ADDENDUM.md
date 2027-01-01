# Rotational Origin Plan — Multi-Clade Pillar 1 & Physical-Bridge Addendum

> **Status:** Standalone proposal addendum for **Astra** to review and integrate into [`ROTATIONAL_ORIGIN_PLAN.md`](ROTATIONAL_ORIGIN_PLAN.md). Drafted 26 Dec 2026 following Pass 28 (`AUDIT 0`, `0b6be9d`) and Pass 29 (`AUDIT 1a`, `ff3a7a2`). Changes no locked split, unseals no held-out partition (`splits/CORDUROY_DEV_LOCK.json` remains `DEV_ONLY`), and authorizes no Stage-2 outcome access.

---

## 1. Purpose & Current Status (Post-`AUDIT 1a`)

No *S. cerevisiae* (`scer`) or *E. salsugineum* (`esal`) evolutionary outcomes have been read yet. Stages 0–1 established clean foundational assets:
- Base-level `sacCer2 → sacCer3` liftover for `GSE36063` `H4S47C` is verified and closed (`Steer 103`, identical 147 bp sequence on all 4 lifted tables).
- *B. oleracea* (`GSM1942116` vs `GCF_000695525.1_BOL`) passed full 9/9-chromosome verification after discovering chromosome `C6` (`NC_027753.1`) is an exact reverse complement (`Steer 104` closed for `atha`, `alyr`, `bole`, and `esal`; `crub` and `brap` remain excluded pending matching builds).
- All 4 real-genome discrimination checks (`oracle1`–`oracle4`) separate broken vs. intact estimators on `chr22` `DEV` DNA, and provenance/hard-block safeguards (`Conringia`/`Iljinskaea`, `chr18`/`chr20`, `VAL_DEV`/`VAULT_FINAL`) passed (`Steer 106` closed).

At the same time, Pass 28 and Pass 29 uncovered **four structural and statistical bottlenecks** affecting budding-yeast Pillar 1 and the Stage-1 physical calibration gate. This addendum proposes **promoting a non-coding *Drosophila* subtree to Pillar 1's primary `DEV` clade**, **expanding Stage-3 blind replication into a multi-clade panel** (*Drosophila*, *Anopheles*, *Mus*, and Brassicaceae plants), and presenting **two clean options for resolving the Stage-1 physical bridge (`Steers 109–110`)**.

---

## 2. Why Budding Yeast Is Structurally Tight for Pillar 1

Budding yeast was chosen as the initial development clade for its gold-standard `H4S47C` chemical cleavage map (`GSE36063`), not because its genome suits a non-coding phylogenetic choice test. Blinded Stage-0/1 auditing revealed four compounding constraints:

1. **Compact-genome intergenic collapse (`Steer 100`):** Once whole-147 bp windows are required to align gap-free, insertion-free, and syntenic across five *Saccharomyces* species, **zero whole-window intergenic non-promoter windows remain** (and `86` focal-only intergenic bases yielded zero disruptions). Pillar 1 in yeast is therefore restricted strictly to **ancestor-defined fourfold-degenerate (`4D`) synonymous coding sites**, narrowing any claim to coding DNA and requiring synonymous-codon nulls that preserve protein sequence, per-gene codon usage, and neighboring context.
2. **Squeezed choice sets & gene clustering (`Steers 100, 102, 112`):** Restricting both disruption and candidate second-step sites to `4D` positions shrinks the `2,156` upper-bound `DEV` choice sets to a **median of `5` candidate sites per set** (IQR `3–6`). They fall inside `1,093` genes, with **`74%` (`1,606/2,156`) sharing a gene with another set**, and `spar != anc` still mixes shared internal-branch changes with private *S. paradoxus* changes—so realized post-unblinding `N` could be substantially lower.
3. **Conceptual tightening from co-substitution → maintenance → compensation (`Steers 101, 111–112`):**
   - Original `R_ij` cancels `A_00` algebraically (a lag-only kernel), so a positive `β_restore` would show periodic co-substitution rather than conservation of a pre-existing chromatin register.
   - Its replacement `M_ij = 2 Re[w_j Δx_j e^{iθ} conj(A_bg)]` depends on the masked ancestral register, but contains nothing about the change at site `i`—so `β_M > 0` tests *standing maintenance*, not *compensation*.
   - Proving **compensatory evolution** requires a disruption-dependent estimand such as the **disrupted-minus-undisrupted contrast (`Δβ_M`)** (Pass 29 counted `5,547` undisrupted `4D` index sets before matching), controlled for a full **`lag × GC-direction` nuisance kernel**, post-disruption rate offset, `±5 bp` masking around affected sites, and **gene-level clustering**. Estimating a two-group difference demands far more statistical power than a single-group slope—precisely where yeast `4D` is tightest.
4. **Physical-gate failure under the `±5 bp` mask (`Steers 109–110`):** See §5 below.

**Recommendation for yeast:** Do **not** abandon the ongoing blinded yeast `4D` power check—finish it first. Treat *Saccharomyces* `4D` as a **secondary, power-gated coding arm**: retain it only if blinded realized-`N` and gene-clustered `Δβ_M` power clear a pre-declared consequential effect size; otherwise retire yeast `4D` cleanly before reading any `scer` outcome.

---

## 3. Promoting a Non-Coding *Drosophila* Subtree to Pillar 1 Primary `DEV` Clade

To test compensatory evolution cleanly without compact-genome coding constraints, Pillar 1 should **develop and freeze its statistical estimator on a closely related, non-coding *Drosophila* subtree**:

- **Solves yeast's core bottlenecks:** Abundant alignable introns and intergenic DNA (large, unconstrained candidate sets with no 3-bp coding-frame spacing), large effective population size ($N_e$), and no mammalian-style CpG methylation eroding background periodicity.
- **Built-in phylogenetic independence:** The 101-species long-read drosophilid assembly resource (Kim et al., *eLife* 2021; `PRJNA675888`) provides multiple closely related, cleanly rooted subtrees with strong outgroups.
- **Exposure hygiene:** Because `dm6` (`D. melanogaster`) chromosomes `chr2L`/`chr3L` (and all 5 major arms in Track 5 UV) were previously exposed in this repository, **do not treat `dm6` as a fresh holdout**. Either use a cleanly scoped *melanogaster*-group subtree strictly for `DEV` design/calibration and `dm6` mapped-vs-masked bridging (while keeping at least one **unrelated drosophilid clade**—e.g., *obscura*, *virilis*, or *montium* group—completely unopened for blind Stage-3 replication), or designate two wholly unexposed subtrees as `DEV` vs. blind Stage 3.
- **Trade-off to note:** *Drosophila* lacks a base-pair `H4S47C` chemical cleavage map (relying on MNase maps with heavy entry/exit cutting bias), which reinforces why linking Pillar 1 to mammalian/plant physical maps (§4–§5) matters.

---

## 4. Frozen Multi-Clade Stage-3 Replication Panel (Flagship Bar)

For a subtle evolutionary effect like rotational-face conservation, a single-clade finding—especially in cramped coding-only yeast—invites reviewer skepticism (*"a codon quirk or lineage artifact"*). Reproducing **the exact same frozen, disruption-dependent estimator (`Δβ_M`)** across independent branches of the tree of life establishes generality while supplying built-in biological contrasts across $N_e$, methylation state, and genome architecture.

### Proposed Panel

| Clade | Role & Biological Contrast | Key Strength | Main Technical Guardrail |
|---|---|---|---|
| **1. *Drosophila* (2 unrelated subtrees)** | Primary Pillar 1 `DEV` clade + 1st blind Stage-3 replication (high $N_e$, zero CpG methylation, non-coding) | Abundant unconstrained introns/intergenic DNA; large $N_e$; Kim et al. 2021 long-read assemblies | Exclude `dm6` from blind-holdout claims; filter inversions/admixture; no `H4S47C` map yet |
| **2. *Anopheles* (*A. gambiae* species complex)** | Blind Stage-3 replication (high $N_e$, negligible CpG methylation, non-coding) | Enormous $N_e$; rich non-coding DNA; close relatives with dense variation | Widespread historical introgression can scramble branch order—restrict strictly to verified non-introgressed syntenic blocks (e.g., low-introgression X/autosomal regions) |
| **3. *Mus* species complex** (*M. musculus* subsp., *M. spretus*, *M. caroli*, *M. pahari*; rat outgroup) | Blind Stage-3 replication + **direct chemical-map anchor** (moderate-high mammalian $N_e$, heavily methylated, non-coding) | Abundant non-coding DNA; anchored directly by our strongest gold-standard `H4S47C` map (`GSE82127` mouse ESC) | Heavy CpG methylation—mask CpG contexts and isolate non-CpG `W↔S` compensation; heavy multi-Gb alignments require AWS Spot (`AGENTS.md` §4) |
| **4. Brassicaceae plants** (*A. thaliana*, *A. lyrata*, *B. oleracea*, *E. salsugineum*; sealed *C. planisiliqua*) | Blind Stage-3 Pillar 1 replication + **Pillar 2 *CMT3*/`gbM`-loss experiment** | Already staged & 9/9 verified (`atha`, `alyr`, `bole`, `esal`); abundant true exon-excluded introns; natural contrast between `gbM` and `UM` genes | Mask TEs; explicit *Brassica* genome-triplication 1-to-1 orthology rule (`Steer 113(i)`); keep *Conringia*/*Iljinskaea* hard-blocked until Stage 3 |

*Optional secondary extensions (only after core panel clears):* A tight outcrossing *Caenorhabditis* sister pair (*C. remanei*/*C. latens* or *C. briggsae*/*C. nigoni*, aggressively masking `PATC` repeats; *C. elegans–C. briggsae* is too diverged for gap-free non-coding windows), or social bees (*Apis*/*Bombus*) / *Heliconius* butterflies (smaller $N_e$).

### Why Sequencing Still Matters (Do Not Open All Clades Simultaneously)

Opening every clade during `DEV` debugging would burn our strongest independent tests while the statistical estimator is still changing—and waste compute on multi-Gb mammalian alignments before nuisance terms are frozen. Instead:
1. **Finish `DEV` design freezes first** (Pillar 2 `Steer 113` on `atha`/`alyr`/`bole`/`esal`; Pillar 1 `Δβ_M` + full `lag × GC-direction` + context/codon controls on the primary non-coding *Drosophila* `DEV` subtree, keeping yeast `4D` only if blind power passes).
2. **Freeze code, estimands, stopping rules, and minimum consequential effect sizes** via external audit (`AUDIT 1b`).
3. **Run the frozen, zero-tuning replication panel** across the sealed unrelated *Drosophila* clade, *Anopheles*, *Mus* (non-CpG, escalating alignments to AWS Spot), Brassicaceae introns, and sealed *Conringia planisiliqua* for Pillar 2.

---

## 5. Physical-Bridge Resolution (`Steers 109–110`) — Two Options for Astra

Under the Stage-1 `±5 bp` central mask, the masked flanking harmonic (`A_bg`) strongly predicted unseen 2-fold chromosome-block rotational direction (`CV t = +20.5..+66.0`, `65–67%` accuracy in *S. cerevisiae*), **but**:
- Off-band periods also yielded large `t` (`21–61`; slightly exceeding `10.3 bp` in *S. pombe*).
- Registered **power `R_nb`** missed `2.0` on mouse (`1.47`), human (`1.84`), and both *S. cerevisiae* chemistries (`H4S47C 1.30`, `H3Q85C 1.20–1.54`).
- Whole-window `Q_f` showed signal in *S. cerevisiae* `H4S47C` and mouse, but was null across all three *S. cerevisiae* `H3Q85C` replicates and negative in human `H4S47C` and *S. pombe* (`Steer 110`).

Pass 29 noted diagnostically that widening the central mask from `±5 bp` to **`±10 bp`** (masking sharp `±7 bp` central/cleavage features) lifts power `R_nb` to **`3.95` (mouse), `5.56` (human), `3.09` (*S. cerevisiae* `H4S47C`), and `2.66–3.18` (`H3Q85C`)**, before dropping back below `2.0` at `±20 bp`. Because that observation is post hoc on inspected `DEV` data, **it cannot retroactively rescue the Stage-1 gate**. Two clean paths remain:

- **Option 1 — Pre-register a `±10 bp` masked-harmonic gate on strictly unexposed physical maps (recommended if retaining histone-face framing):**
  - Freeze `±10 bp` central masking, **power `R_nb >= 2.0`**, and unseen directional CV **strictly beating the best off-band period** before running.
  - Test once on unexposed physical calibration data that carry **zero evolutionary holdout contamination**: (a) **unexposed mouse `GSE82127` `H4S47C` chromosomes** (strictly a Stage-1 physical map, zero Pillar 1/2 evolutionary outcomes), plus (b) an **independent *Arabidopsis* nucleosome map** (which simultaneously satisfies Pillar 2's `Steer 113(iv)` independent outward-phase lock).
  - Keep yeast `VAL_DEV`/`VAULT_FINAL` and *Conringia* completely sealed.
  - If passed, `A_bg` (±10 bp) is validated as the rotational-register predictor and used to define Pillar-1 disruptions directly (replacing `Q_f`/`D_i`, resolving `Steer 110` cleanly; whole-window `Q_f` remains strictly a sequence-order readout).
- **Option 2 — Accept Plan §7.2 sequence-order fallback:**
  - Leave the failed histone-face gate as-is and restrict all Pillars 1 & 2 claims strictly to **sequence-level ~10.3 bp rotational order** (`Steer 109(iv)` wording), dropping mechanical histone-face conservation language.

---

## 6. Specific Decisions Requested from Astra

1. **Pillar 1 primary `DEV` clade:** Approve promoting an unexposed (or cleanly partitioned) non-coding *Drosophila* subtree to Pillar 1's primary `DEV` clade, relegating *Saccharomyces* `4D` to a blind power-gated secondary coding arm?
2. **Stage-3 multi-clade replication panel:** Confirm the 4-clade replication panel (unrelated *Drosophila* clade, non-introgressed *Anopheles gambiae* complex, non-CpG *Mus* complex anchored by `GSE82127`, and Brassicaceae introns/Pillar 2) and specify exact species/outgroup triplets and introgression/masking rules to lock in `SPLIT_PROTOCOL.md`.
3. **Physical-bridge path (`Steers 109–110`):** Choose **Option 1** (pre-registered `±10 bp` gate on unexposed mouse `GSE82127` + independent *Arabidopsis* nucleosome map) vs. **Option 2** (sequence-order fallback).
4. **Disruption-dependent primary estimand (`Steer 111`):** Confirm the exact frozen primary contrast (`Δβ_M` = disrupted minus matched undisrupted `4D`/non-coding index sets vs. `R_ij × |A_bg|` interaction), disruption caller (`A_bg` vs. `Q_f`), and minimum consequential effect size / stopping rule for low-`N` arms.
5. **Compute & Pillar 2 decoupling:** Confirm whether Pillar 2 (`Steer 113` blinded design freeze on `atha`/`alyr`/`bole`/`esal`) should proceed independently to unlock `esal` Stage 2 immediately, and authorize planning an AWS Spot run for the Stage-3 *Mus* (and 101-drosophilid / *Anopheles*) whole-genome alignments once `AUDIT 1b` clears.
