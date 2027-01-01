# WEFT-Phase manuscript: second-round review notes (version dated 11 December 2026)

**Manuscript:** "Map-free nucleosome rotational geometry across human somatic, germline, plasma and cross-phylum genomes" (O. J. Rimington, 46 pages)

**Reviewer:** Claude (same model family as the study's auditor, so not an independent review)

**Basis:** full text of the PDF, visual inspection of Figs 1 and 5, arithmetic rechecks from the manuscript's own tables, and web checks of several references. No code or raw data was examined.

**Status of items:** every item is a reviewer observation to verify against the repository and data before acting. Items marked UNVERIFIED could not be confirmed either way.

---

## 1. Verdict

- The first-round problems are fixed properly. Nothing found is fatal.
- The new Section 2.6 (plasma population and cross-phylum) was built in about a day and is the least mature part. It repeats the first round's central mistake once: a result is presented as a prediction when the source paper already reported it (item 3.1).
- The plasma baseline is ready. The cross-phylum part needs items 3.1, 3.2 and 3.4 first, roughly a day or two of work.
- The paper should be cut down. See Section 6.

## 2. What is now fixed, and checks that passed

**Fixed since round one**
- Germline arm reframed as a map-free replication of Pich et al. 2018, with the HeLa overlay described as underpowered.
- HeLa -1 bp shift: unshifted mouse (-179.9°) and yeast (-179.1°) controls reported; wording is now "in our processing of the deposited bigWig tracks".
- Fig. 1c label corrected (0.597 composition, 0.621 phase-marginalised Markov).
- High-N pooled null (416,317 events) reported in Table S1 Part B.
- Explanation of why sign-flip P can reject in flat controls, and why R is unstable, now in Methods and Supplementary Note 1.
- Sabarinathan 2016 citation repositioned; "ceiling" replaced by "equal-covariance bound"; overprecision removed.
- Head-to-head now leads with injected-signal power and excludes the germline arm from the pass count.
- Repository confirmed public (github.com/ojr-projects/weft-phase; MIT; top-level `docs`, `examples`, `figures`, `manuscript`, `pilot`, `results`, `scripts`, `splits`, `tests`, `weft_phase`).
- Morledge-Hampton et al. 2025 (Genome Research 35(2):257-267) and Kose et al. 2025 (NAR 53(20), gkaf1080) confirmed as real, correctly cited papers.

**Recomputed and consistent**

| Claim | Check | Result |
|---|---|---|
| 278 individuals, 294 libraries | 246 + 32; 262 + 32 | Holds |
| WW/SS passes R ≥ 2 in 178 of 278 | 166 + 12 | Holds |
| Plasma mean more than 17 SD above null | (0.196 - 0.001) / 0.011 = 17.7 | Holds |
| Cohort amplitude ratio 1.18x | 0.200 / 0.169 | Holds |
| Biological SD within Cristiano below 0.01 | sqrt(0.0136² - 0.0101²) ≈ 0.009 | Holds |
| Fly pooled gap 7.7° | -8.4° versus -0.8° | Holds |
| Null SD ratio WW/SS to rank-12 | 0.016 / 0.011 ≈ 1.45, variance ratio ≈ 2.1, in line with the Fisher gain at M = 6 | Consistent |

---

## 3. Fix before upload (ranked)

### 3.1 The fly result is not a blind prediction of anything unknown

- **Problem:** Section 2.6 and the abstract present outward-facing CPD phasing in Drosophila as something the mouse template "blindly predicted". Figure 1 of the source paper (Morledge-Hampton et al. 2025, the manuscript's own ref 30) is titled "CPD-seq reads are enriched at dipyrimidines and minor-out positions in Drosophila", with panel C showing damage enrichment by rotational position normalised to naked DNA.
- **Why it matters:** this is the same error as the round-one Pich 2018 issue. "Blind" is true only in the narrow sense that no fly map was used.
- **Action:**
  - State plainly that the source paper already reported minor-out CPD enrichment in fly nucleosomes, and describe the result as a map-free replication of it.
  - Read Kose et al. 2025 in full and check whether it reports a nucleosome or rotational analysis for worm damage. If it does, the same rewording applies. UNVERIFIED.
  - Remove "blindly predicted" from the abstract for the fly, or qualify it.

### 3.2 The fly bridge is weak, and the abstract quotes its most flattering number

- **Evidence:**
  - Map phase -8.4° with 95% interval -45.3° to +23.9° (69° wide).
  - Per-replicate gaps between map and map-free phase are 17° and 15° (Fig. 5d caption). Only the pooled point estimate gives "within 8°".
  - Overlay amplitude on the fly map is +0.015 (0.005 to 0.023). Its descriptive R interval is 0.53 to 6.91.
  - Table S1 Part D calls it a "Drosophila S2 MNase/dyad map". Its WW/SS symmetry phase is -170.4°, about 10° from ±180°, yet it is "locked at shift 0". The HeLa map was corrected for a 35° offset; a 10° offset here is carried into the bridge uncorrected.
  - The earlier plan named chemical H4S47C dyads (GSE96688). The manuscript does not say why the bridge map changed.
- **Action:**
  - In the abstract, replace "within 8° of a withheld fly map" with a statement that the map confirms the outward orientation, and give the interval.
  - Name the map type (MNase-derived) in the main text.
  - Explain the change from the planned chemical map, or use the chemical map if it exists and is usable. UNVERIFIED whether GSE96688 is a fly chemical map.
  - Consider a stronger bridge: yeast. The yeast chemical map (ref 9) is already loaded and symmetric at -179.1°, and the yeast UV damage dataset (ref 5, Mao et al. 2016) should include a naked-DNA control (UNVERIFIED). Caveat: the genome is small, so thinned event counts may be marginal for the map-free estimator.

### 3.3 "Uniquely enables" is not met

- **Problem:** the Introduction says Section 2.6 demonstrates "what map-free rotational phasing uniquely enables".
  - Plasma: Table 2 shows the HeLa physical overlay already works on plasma fragment ends in three donors. An unmatched map suffices.
  - Fly: a nucleosome map exists and is used.
  - Worm: MNase maps exist (the manuscript says so).
- **What the plasma result actually shows:** healthy individuals are nearly identical in rotational amplitude (biological SD below 0.01), while the between-cohort shift is 0.031. Batch is about three times biology. That is a solid baseline and a warning for clinical use, not an enablement.
- **Action:**
  - Drop "uniquely". Say map-free analysis removes the need for a matched map and scales to hundreds of libraries cheaply.
  - Frame the plasma result as a population baseline plus a design constraint.
  - Optional: run the HeLa overlay on a subset of the 278 to show the two approaches agree at donor level.

### 3.4 Worm controls are not null, and the uncertainty is understated

- **Controls:**
  - Fig. 5e caption: 10 of 36 control intervals lie wholly below zero and 1 above. About 5% would be expected by chance.
  - Table S6 Part B: naked replicates differ from each other (z = -5.05 at 3-mer outside PATC < 275; z = -3.94 whole genome).
  - Several No-UV minus naked contrasts are significant (for example +0.032, P = 0.001).
  - The abstract's "no control arm significantly minor-groove-out under primary 6-mer matching" picks the convenient direction and context.
- **Uncertainty:**
  - Two replicates per species. Bootstrap intervals and swap P-values are within-library only (the manuscript says this).
  - On the primary test the effect is 0.086 to 0.096 against library-to-library control variation of about 0.027: a ratio near 3, with n = 2.
  - "Two to five times larger" compares a pooled effect range (0.06 to 0.18, including the fly) with the control range. Report the ratio per stratum.
- **Design issues:**
  - Cell-to-naked pairing (Rep 1 with Naked 1, Rep 2 with Naked 2) is arbitrary. Report all four pairings.
  - Reads are collapsed to unique sites, so amplitude falls as depth approaches saturation (0.054 at 24.2 million sites, 0.143 to 0.171 at 9.6 to 12.1 million). Cells and naked libraries of different depth are therefore not on the same scale. Downsample reads to equal depth before collapsing, as was done for plasma, or weight by read count.
  - Methods 4.7 states the pseudo-event nulls have zero mean by construction, have "no fail case on record" and cannot capture library variation. A test that cannot fail should not be listed as a passed acceptance criterion.
- **Fly-specific:**
  - Both fly replicates are contrasted against the same single naked library, so the two contrasts are not independent.
  - The two replicates differ beyond their intervals (+0.175 [0.148 to 0.204] versus +0.114 [0.084 to 0.139]).
  - "Three of three evaluable criteria" should read "the No-UV criterion could not be tested because the deposited file has no coordinates".
- **Action:** state the control results plainly ("controls show small minor-groove-in signals, opposite in sign to the cellular effect, in about a quarter of tests"), make the equal-depth fix, report all pairings, and describe the evidence as two concordant replicates rather than as interval-based significance.

### 3.5 "Pre-specified" is now unverifiable

- **Problem:** the Study provenance section, Extended Data governance figure and audit note were removed. "Pre-specified", "frozen" and "primary" remain throughout.
- **Signs of post-hoc adjustment in the text itself:** Supplementary Note 1 lists deviations (6-mer and 4-mer controls instead of the planned 5-mer and 7-mer; 320 Mb plasma windows instead of 200 Mb or whole autosomes; a worm primary stratum "now leading Table 3"; acceptance criterion "non-positive No-UV controls").
- **Action:**
  - Either link a timestamped protocol (public tag or registry entry dated before the first look) and cite it wherever "pre-specified" is used, or replace the word with "fixed before evaluation" only where that can be shown, and "chosen" elsewhere.
  - Restore a short provenance paragraph in Methods: who set criteria, when the held-out sets were opened, what the AI systems did.
  - The author statement says the author "reviewed all analyses and code". Keep that sentence only if it is literally true of Section 2.6.

### 3.6 Germline amplitude interval is not evidence

- **Problem:** "estimated physical modulation is 1.6% (95% CI 0.6%-2.9%)" appears beside P = 0.333 (Section 2.4, Fig. 4d, Extended Data Fig. 2f, Table 2). An amplitude magnitude cannot reach zero, so its bootstrap interval excludes zero by construction.
- **Action:** report the signed amplitude projected on the expected phase (180°) with its interval, which can include zero.

### 3.7 Data labels to check

- **Cristiano healthy count:** the published abstract gives 245 healthy individuals. The manuscript has 246 unique individuals. Reconcile.
- **"Technical repeats":** inferred from a "Rep" filename suffix in FinaleDB. Confirm from the source paper's methods what those libraries are.
- **Reuse terms:** confirm FinaleDB's terms cover the Cristiano-derived fragment files (the original deposit was controlled access). UNVERIFIED.
- **Worm assay name:** the manuscript calls both datasets "CPD-seq". The worm data come from the Sancar laboratory, whose damage assay is usually Damage-seq. Confirm and correct. UNVERIFIED.
- **"Cellular" for worm:** the worm paper describes whole-organism maps. Use "in vivo" or "whole animal".

### 3.8 References still unconfirmed

- **Ref 11 (Li et al. 2026, Mol Syst Biol 22(5), 738-765):** bioRxiv preprint and GEO record exist; journal details UNVERIFIED.
- **Ref 25 (Pathak et al. 2026, mBio):** UNVERIFIED; not found by title.
- **Ref 17 (Hickman et al. 2025):** not checked.

---

## 4. Smaller fixes

- **Abstract leads with an R count** ("278 versus 178 of 278") after the text concedes R is descriptive. Lead with the phase and amplitude SDs only.
- **"Higher z on 13 of 14"** includes noise-level differences (SBS7a 6.9 versus 6.7; SBS17a 8.0 versus 7.8; SBS7c 4.6 versus 4.4). The phase standard-error comparison is the stronger statement; use that.
- **High-N null:** Table S1 Part B shows a null physical-overlay R of 3.45 (above the R ≥ 2 gate) with P = 0.09. Say so in the text; it supports the point about R. The sentence "largest map-free z = 1.19, smallest P = 0.09" mixes map-free and overlay values.
- **Fig. 3 title** still says chromatin, "not DNA sequence, sets the rotational phase" and that docking contacts were recovered "blind". The ±36.5 bp window was fixed on the development set. Soften both.
- **Overreach:** "prove" (Discussion, naked (6-4) sentence); "archaeal or bacterial histone-like chromatin" (last sentence). Bacterial nucleoid proteins are not nucleosomes; drop "bacterial" and hedge "archaeal".
- **Inconsistent range:** cells-minus-naked effect is "0.06 to 0.14" in the Fig. 5e caption and "0.06-0.18" in the text and Supplementary Note.
- **PATC threshold wording** is confusing ("outside PATC ≥ 275", "PATC < 275", "PATC < 100 as the stricter cut"). Define once, in one direction.
- **Process leftovers to delete:** "without rerun", "zero rerun", "now leading Table 3", "zero exclusions", "no fail case on record", "neutral file-lookup key", and internal repository keys (`audit3_vault_*`, `sandbox_v07_*`, `cp1_g10_*`) in Table S7.
- **Bootstrap R intervals** for the 14 human arms were promised and not supplied (Table 2 caption defers to Table 3). Add them or say why not.
- **Table 2** is unreadable in extracted form and very wide. See Section 6.

---

## 5. Vibe check

- Broader than round one, and on the original material more defensible.
- The plasma baseline (278 people) is a real improvement on "three donors".
- The cross-phylum result is promising but currently oversold; with items 3.1, 3.2 and 3.4 addressed it becomes an honest "the template transfers, as expected from prior work, without a map".
- The paper grew from 37 to 46 pages and from four stories to six. Section 2.6 is the densest prose in it.

---

## 6. Should it be cut down in size overall?

**Yes.** Cut the main text by roughly a third, keep it as one paper, and move detail to the supplement.

### 6.1 Why cut

- The manuscript makes one argument (rotational phase can be read from sequence with a frozen template, provided you control for sequence traps) but presents six results at equal weight.
- The best material (paired naked controls, the naked (6-4) warning, the motif trap, the plasma baseline) is buried among numbers.
- Most numbers appear three times: in the text, in a table and in a figure caption.
- A reader who skims will not find the point, and readers of a single-author, AI-assisted preprint will skim.

### 6.2 Why not split into two papers

- The method paper alone is the weaker paper: where it is well validated, a map already exists.
- The applications alone are thin without the method and its calibration.
- Splitting doubles the reference, provenance and review burden.

### 6.3 What to cut or move

| Section | Action |
|---|---|
| Title | Shorten. For example: "Reading nucleosome rotational phase from sequence without a matched map". |
| Abstract | At most 200 words and about five numbers. No confidence intervals, no R counts. |
| 2.1 single-window bound | One paragraph plus Fig. 1b-c. Move Table 1 to the supplement. |
| 2.1 calibration | Two sentences plus Fig. 1h. Detail stays in Table S1. |
| 2.2 panorama | Keep Fig. 2 and one paragraph. Remove the numbered four-category list; Table 2 carries it. |
| Table 2 | Main version: arm, N, physical phase and interval, map-free phase, one precision column. Move WW/SS columns and notes to a supplementary table. |
| 2.3 paired controls | Keep in full. This is the strongest section. |
| 2.4 cancer robustness | Two sentences; the k-mer and mask grid is already in Table S2. |
| 2.4 germline | One short paragraph. |
| 2.5 negative results | One paragraph on the motif trap, one sentence listing other non-replications, pointer to Supplementary Note 1. |
| 2.6 | Split into two subsections (plasma; cross-species). One number per claim. Move the control-matrix paragraph to the supplement and keep a three-sentence summary. |
| Table 3 | Main version: one row per system. Move sensitivity and stress rows to Table S6. |
| Discussion | Remove repeated numbers. Keep the four guardrails and the limitations. |
| Figure captions | Halve them. A caption should say what is plotted, not restate the result and its statistics. |

### 6.4 What not to cut

- The paired cellular-versus-naked design and the naked (6-4) warning.
- The existence and outcome of every negative result (compress, do not delete).
- The list of sequence traps (coordinate offsets, motif self-periodicity, PATCs).
- Limitations and the shared-donor caveat on chromosome splits.
- A short provenance statement (item 3.5).

### 6.5 Rules for the rewrite

- Each number appears once: in the text, or a table, or a caption.
- One claim per sentence; no nested parentheses.
- Main text target: about 4,500 words, five figures, two tables.
- No process narration in the paper (reruns, deviations as they happened, internal file names). Deviations go in Supplementary Note 1 in neutral language.

### 6.6 If the aim is to upload soon

- Preprints are versioned. A sound option is to post now with the round-one scope plus fixes plus the plasma baseline, and add the cross-species section in a second version once items 3.1, 3.2 and 3.4 are done.
- This also removes the least mature section from the first public version.

---

## 7. Suggested order of work

1. Item 3.1: reword the fly result; read Kose 2025 for a worm equivalent.
2. Item 3.7: reconcile the Cristiano count, repeat libraries, reuse terms and the worm assay name.
3. Item 3.4: equal-depth downsampling and all four pairings for worm; rerun; restate controls plainly.
4. Item 3.2: fix the bridge description; decide on a chemical-map or yeast bridge.
5. Items 3.3, 3.5, 3.6: rewording and the provenance paragraph.
6. Section 6: cut and restructure.
7. Section 4 and item 3.8: small fixes and remaining reference checks.
8. One human domain reader (nucleosome or UV-damage specialist) on Section 2.6 before upload.
