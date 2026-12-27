# Pillar 1 Blinded *Drosophila* Feasibility Count

## Verdict: **CLOSE** (`EARLY CLOSE` — Failed Limit: Number of Events)

**Pillar 1 closed before outcomes: the available fly data cannot reliably test the registered effect.** This is **not** evidence against the hypothesis that evolution preferentially restores disrupted ~10.3 bp sequence order.

- **Early-close rule (frozen at `9665b34`):** Autosomes (`2L`, `2R`, `3L`, `3R`) combined across both compartments (`intron` + `distal intergenic`) must supply at least **400 Kish-effective hit losses AND 400 Kish-effective hit gains** in at least one of the three fixed trees.
- **Outcome:** **No tree clears 400.** Best tree (Tree C, `tip=droSim1`) reaches **333.1 effective hit losses** and **326.6 effective hit gains** (rough scaling for a `0.20` log-odds effect needs ~800 per arm). Step 3 simulations were therefore skipped as specified by the Early Close rule.
- **Zero real tip outcomes read:** Tip bases were quarantined inside `QuarantinedTipSeq` and used solely for pooled `(compartment, 3-mer / 100 kb block, GC-direction)` tip substitution rates. All 7 UCSC pairwise alignments passed exact base parity (`0` mismatches against `dm6.fa`).

---

## 1. Fixed Trees & Phylogeny Check

All three fixed trees are supported by *Drosophila* phylogenomics; none are combined (they share branches). Tree C is the primary candidate by blinded information only.

| Tree | Tip · Witnesses · Outside | Phylogeny & Gene-Flow Check |
| --- | --- | --- |
| **A** | `dm6` · `droSim1, droYak3` · `droEug2, droBia2` (`droTak2` helper) | Monophyletic *melanogaster* subgroup stem (`out → C`) and `(mel, sim)` clade (`P`) ([Suvorov et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8752469/)). No known gene flow breaks stem→tip ordering, but `dm6` is the alignment reference (see Limits). |
| **B** | `droEre2` · `droYak3, dm6` · `droEug2, droBia2` (`droTak2` helper) | Consensus species tree `((ere, yak), mel)` ([Pollard et al. 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1626107/), [Suvorov et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8752469/)). High incomplete lineage sorting among `(mel, yak, ere)` (`44.7%` species tree vs `29.5%`/`25.8%` discordant substitutions); pooled tip rates therefore require strict `W1 == W2 == out1 == out2` polarization (unpolarized rate reported alongside). |
| **C** | `droSim1` · `droSec1, dm6` · `droYak3, droEre2` (no helper) | Species tree `((sim, sec), mel)` well supported ([Suvorov et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8752469/)). Historical `sim ↔ sec` introgression ([Garrigan et al. 2012](https://pubmed.ncbi.nlm.nih.gov/25193308/), [Schrider et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5933812/)) stays within `(sim, sec)` and does not reverse `out → C` stem-before-tip order, though `P → sim` is shallow. |

---

## 2. Blinded Opportunity Funnels & Effective Hit Sets

**Autosomes (`2L, 2R, 3L, 3R`) — compartment bases & whole-147-bp alignment:** `intron` pure-147 bp = `27.66%` (`base 29.76%`), `intergenic` pure-147 bp = `20.56%` (`base 21.38%`), using `110,095` UCSC transcripts (`±20 bp` splice, `±1 kb` promoter), `4,215` ORegAnno regions, `22,064` CpG islands, and `347,665` NCBI GFF exon/CDS features (`0` regulatory features in NCBI Release 6 GFF). Individual species syntenic 147 bp valid fractions (`k50 == 1.0`, RepeatMasker, TRF, gap-free, insertion-free, 1-to-1 leaf AXT): `droSim1 0.2155` (note the fixed ~12.5 Mb `chr3R` inversion is excluded as `type inv`), `droSec1 0.2697`, `droYak3 0.1185`, `droEre2 0.1578`, `droEug2 0.0807`, `droBia2 0.0517`, `droTak2 0.0890`. Requiring all 5 species simultaneously to hold a gap-free, insertion-free, 1-to-1 syntenic 147 bp window leaves only **`1.16%` (Tree A)**, **`1.81%` (Tree B)**, and **`3.80%` (Tree C)** of autosomes.

| Tree · Compartment (Autosomes) | `win147` Valid | Stem GC Cands (Helper) | Anc `≥135` | Thinned `200 bp` | Losses / Gains | `N_eff` (L / G) | Exp. Hits / Set (`p_hit`) | **`N_eff,hit` (L / G)** | 100 kb Blocks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **A · intron** | `12,754` | `261` (`21`) | `249` | `143` | `79 / 64` | `68.5 / 58.1` | `0.756` (`0.518`) | **`35.2 / 30.5`** | `74` |
| **A · intergenic** | `10,981` | `186` (`14`) | `179` | `100` | `51 / 49` | `42.9 / 43.4` | `0.515` (`0.395`) | **`16.9 / 17.1`** | `60` |
| **A · COMBINED** | `23,735` | `447` (`35`) | `428` | `243` | `130 / 113` | — | `0.657` (`0.468`) | **`52.0 / 47.4`** | `108` |
| **B · intron** | `13,522` | `253` (`20`) | `241` | `146` | `76 / 70` | `65.6 / 62.9` | `1.028` (`0.633`) | **`42.4 / 39.1`** | `92` |
| **B · intergenic** | `13,844` | `208` (`15`) | `205` | `125` | `69 / 56` | `59.6 / 50.6` | `0.874` (`0.572`) | **`33.4 / 29.6`** | `75` |
| **B · COMBINED** | `27,366` | `461` (`35`) | `446` | `271` | `145 / 126` | — | `0.957` (`0.604`) | **`75.8 / 68.6`** | `145` |
| **C · intron** | `264,253` | `2,590` (`0`) | `2,542` | `1,560` | `809 / 751` | `756.7 / 705.7` | `0.311` (`0.259`) | **`193.8 / 183.9`** | `354` |
| **C · intergenic** | `232,163` | `2,006` (`0`) | `1,974` | `1,254` | `628 / 626` | `588.5 / 591.2` | `0.282` (`0.238`) | **`139.5 / 142.9`** | `274` |
| **C · COMBINED** | `496,416` | `4,596` (`0`) | `4,516` | `2,814` | `1,437 / 1,377` | — | `0.298` (`0.250`) | **`333.1 / 326.6`** | `459` |

*Zero exact `D_i` ties excluded; 100% of thinned sets retained `>= 2` later options. Post-weighting SMDs for Tree C fell to `|SMD| <= 0.013` across all numeric covariates (`|D_i|`, `Q_00`, `local_gc`, `n_opts`).*

**Pooled autosomal tip GC-changing rates (`W→S` / `S→W` per site, strict outgroup-polarized vs unpolarized diagnostic):**
- Tree A: intron `0.00212 / 0.01104` (unpol. `0.00301 / 0.01305`), intergenic `0.00211 / 0.00731` (unpol. `0.00275 / 0.00849`).
- Tree B: intron `0.00811 / 0.00830` (unpol. `0.01016 / 0.00962`), intergenic `0.00711 / 0.00742` (unpol. `0.00963 / 0.00945`).
- Tree C: intron `0.00217 / 0.00302` (unpol. `0.00258 / 0.00334`), intergenic `0.00168 / 0.00288` (unpol. `0.00207 / 0.00326`).

**`chrX` (reported strictly separately; excluded from Early Close, tree choice, and verdict):**
- Tree A: intron `6` sets (`4L/2G`, `N_eff,hit = 1.1 / 0.4`), intergenic `0` sets.
- Tree B: intron `6` sets (`5L/1G`, `N_eff,hit = 1.3 / 0.4`), intergenic `1` set (`0L/1G`, `N_eff,hit = 0.0 / 0.3`).
- Tree C: intron `71` sets (`35L/36G`, `N_eff,hit = 6.0 / 6.6`), intergenic `22` sets (`11L/11G`, `N_eff,hit = 3.2 / 3.1`).

---

## 3. Why It Failed & Required Limits

- **Dominant bottleneck:** Requiring **all 5 species** to share a gap-free, insertion-free, 1-to-1 syntenic 147 bp non-coding window collapses autosomes to `1.16%–3.80%` (driven heavily by indel density in `droEug2`/`droBia2`/`droYak3` and excluded inversions such as `chr3R` in `droSim1`). Even in Tree C, which avoids the more distant outgroups and retains `2,814` thinned sets, the shallow `P → droSim1` terminal branch leaves only `~25%` of sets carrying an eligible GC-changing tip substitution (`N_eff,hit = 333.1 / 326.6`, below the generous `400` early-close floor and far below the `~800` needed for `0.20` log-odds power).
- **Required limits:**
  1. All eight species (`dm6, droSim1, droSec1, droYak3, droEre2, droEug2, droBia2, droTak2`) are now **`DEV` material** and cannot serve as fresh replication.
  2. **`dm6` is the alignment coordinate system**, which favours well-aligned conserved DNA and compromises strict blinding for Tree A (where `dm6` is the tip).
  3. Any claim here concerns **sequence-level ~10.3 bp GC/AT order (`Q_f`)**, not histone-facing direction (the Stage-1 physical gate remains `false`).
  4. **No rescue attempts:** Filters were not loosened, trees were not combined, and no species were added or switched (`chrX`, yeast, mosquitoes, mice, plants remain untouched).

## 4. Artifacts & Reproducibility

- **Freeze commit:** `9665b34` (`FREEZE_V2`, fixing a `.net` parent bounding-box overlap bug from `56f5aa3` prior to any stem/tip count; internal code review caught and fixed a critical 1D/2D `valid_opt` indexing bug in `_fly_clogit_fast.c` plus 4 defensive issues prior to `56f5aa3`).
- **Results JSON:** `results/origin_p1_fly_feasibility.json` (includes SHA256 hashes of all 25 data/annotation files; runtime `41.0s`, peak RSS `4.19 GB`).
- **Simple figure:** `results/fig_origin_p1_fly_feasibility.png` (Panel A: thinned vs effective hit sets; Panel B: effective hit sets vs the `400` Early Close floor).
- **External audit handoff:** `docs/audit/HANDOFF_AUDIT_32_ORIGIN_PILLAR1_FLY_FEASIBILITY.md`.
