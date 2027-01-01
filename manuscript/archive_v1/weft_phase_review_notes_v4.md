# WEFT-Phase manuscript: fourth-round review notes (42-page version, 11 December 2026)

**Manuscript:** "Reading nucleosome rotational phase from sequence without a matched map" (O. J. Rimington)

**Reviewer:** Claude Fable 5.2, fresh context. Same model family as the study's auditor, so not an independent review.

**Question asked:** is the paper pitched appropriately, is anything obvious missing or weird, is it too long, is it aligned with the field?

**Scope:** this round steps back from line-level checks. Rounds 1 to 3 verified numbers and wording; I did not repeat that work.

- **Read:** `manuscript/draft.md` in full (main text, both tables, Supplementary Note 1, Tables S1 to S8); Figs 1, 2 and 5 as rendered PNGs; the round-3 notes in full and the round-1 and round-2 headings; one result file (`results/sandbox_v05_track4_atlas.json`, for item 3.1); a keyword search of `docs/audit/AUDIT_LOG*.md` for (6-4) photoproducts.
- **Not read:** the compiled PDF and `.tex`; Figs 3 and 4; Extended Data Figs 1 to 3; pipeline code; `FIGURE_SPEC.md`, the checklist, the M4/M5 reviews and both reference checks.
- **Not checked:** no reference was looked up this round. Every statement below about the outside literature is from memory and is marked (inference).

---

## 1. Verdict

- The numbers and caveats are in good shape. The remaining problem is the pitch, not the evidence.
- The paper is not too long. It is too dense and too broad, and it is organised around how the project was run instead of what a reader in the field wants to know.
- Three things would look odd to a chromatin reader:
  - the motivation is overstated against the paper's own results (2.1);
  - the paper never says in plain words what the map-free number measures (2.2);
  - nearly every biological result is a replication, but the paper does not say which, if any, are new (2.3).
- One analysis looks missing by the paper's own logic: the paired human (6-4) photoproduct contrast (3.1).

---

## 2. Pitch

### 2.1 The motivating problem is softer than stated, and the paper's own data show it

- **Claim in the abstract:** measuring rotational geometry "normally requires a matched nucleosome map, unavailable for plasma, the germline and most species".
- **What the paper does:** it overlays tumours, virus integrations, UV damage, plasma DNA and germline variants on one HeLa map, and they work. A borrowed map is standard practice (inference: Pich et al. used lymphoblastoid maps for all tumour types), because rotational setting is largely sequence-directed and shared between cell types.
- **Power:** Table S2 Part C shows the borrowed-map overlay is far more sensitive. At a 5% signal it reaches 0.70 power with 10,000 events. The map-free scan reaches 0.23 to 0.37 with 100,000. (If the injected amplitudes are not on the same scale in the two modes, say so; a reader will make this comparison.)
- **Consequence:** in human, map-free is the weaker tool. Its real uses are:
  - species with no base-pair map;
  - an independent check that cannot be corrupted by a map coordinate error (the HeLa 1-bp offset is the paper's own example);
  - cheap screening at scale.
- **Action:** rewrite the motivation around those three uses. State the power cost next to the benefit in the Introduction, not only in the Discussion's guardrail list.

### 2.2 The paper never says what the map-free estimator measures

- **What it is:** the scan asks whether the sequence around a set of events carries the nucleosome's ~10-bp dinucleotide pattern, and at what phase the events sit relative to it. It reads phase against sequence-encoded rotational preference, not against where nucleosomes actually are.
- **Assumption this needs:** that nucleosomes at those sites follow the sequence preference. Events on nucleosomes that are not sequence-set contribute nothing.
- **Why it matters:**
  - The amplitude s₀ is a product of two things: how strongly events prefer one face, and what share of the sampled nucleosomes are rotationally sequence-set. It is not comparable between species, genomic regions or cohorts without that caveat. This bears directly on the fly-versus-worm amplitudes and on the 1.18-fold plasma cohort shift.
  - It explains, without mystery, why PATCs and motif self-periodicity are traps.
- **Units:** s₀ = +0.196 is never interpreted. If s₀ = 1 means "as periodic as mouse chemical dyads", say so once.
- **Lineage (inference):** aligning sequences at events and looking for 10-bp A/T periodicity is decades old (integration-site alignments, plasma fragment ends, the original nucleosome core sequence work). WEFT-Phase is a calibrated, 16-channel, controlled version of that. Saying so in the Introduction costs two sentences and removes the "is this new?" objection.
- **Action:** add one plain paragraph at the start of Section 2.1 or in the Introduction: what is measured, what is assumed, what s₀ means.

### 2.3 Say what is new and what is replication

- **Observation:** as far as I can tell, every confirmed biological result was already published: UV signatures and SBS17 phases, cellular CPD orientation, foamy virus docking at SHL ±3.5, plasma end periodicity, germline periodicity, fly and worm UV phasing. The text now says "replicated published" for fly and worm, but not for the human results.
- **Risk:** a reader in the field will assume the paper is claiming these, then recognise them, and discount the whole paper.
- **What is new, as I read it:**
  - the 16-dinucleotide pooled estimator and its calibration;
  - the measured gain over WW/SS on real data;
  - the paired cell-versus-naked discipline, including the naked (6-4) result;
  - the HeLa coordinate offset and the symmetry check;
  - the motif self-periodicity trap;
  - cross-species transfer of one template.
- **Action:**
  - Add a column to Table 1: "Previously reported (ref)". If any row is new (SBS1? MLV?), that becomes visible. If none is, that is a clean benchmark and can be said with confidence.
  - Pitch the paper as a validated tool plus a set of controls. Do not pitch it as a survey of rotational biology.

### 2.4 The project's process is still the paper's skeleton

- **Symptoms in the main text** (counts are for abstract through Methods):
  - "frozen" appears 20 times, "arm" 16 times, "held-out" 10 times;
  - "Cat. 1: Primary (10/10)", "Cat. 2: Secondary (1/1 + Pass)", "Categories are not pooled", "carried", "five fixed replication criteria";
  - split percentages to two decimals (51.15%, 25.34%, 23.51%);
  - the sentence that splits "guard against analysis overfitting rather than dataset artefacts" appears in Section 2.2, the Discussion, Methods 4.1 and Supplementary Note 1.
- **Why it reads oddly:** the template was trained in mouse. Nothing was fitted on human chromosomes. A reader will ask why chromosomes were split at all when the same tumours and donors sit on both sides. The honest answer (to stop the analyst tuning choices) is a Methods point.
- **Second effect:** Results are organised as a funnel (66 screened, 21 tested, 14 confirmed) instead of by question. The funnel is worth one sentence and Fig. 2d.
- **Action:**
  - Describe the split design once, in Methods, in three sentences. Keep one clause in Section 2.2.
  - Replace "arm" with "dataset" or "event class". Drop "frozen" except where the template is first introduced.
  - Re-label Table 1 by biology (UV, oxidative signatures, integration, plasma, germline). Remove the category scoring.
  - Round the percentages.

### 2.5 The paper opens with a negative result about a detector nobody proposed

- **Problem:** the first Results sentence of the abstract, the first Results section and Fig. 1b,c are about single-window detection with phase-invariant spectra. That was this project's own earlier idea. The field already accepts that sequence predicts individual nucleosome positions weakly (inference).
- **Confusing detail:** Table S1 shows an aligned Markov model reaching AUROC 0.87 on the mouse chemical map, well above the "phase-known bound" of 0.69. So "single windows cannot read rotational phase" is true only for the narrow class tested. A reader will stumble on this.
- **Second detail:** measured values exceed the phase-unknown "bound" on two of three maps (0.525 versus 0.504; the caption admits this). The text says they "follow these bounds closely". Call it a reference curve.
- **Action:** cut this to one short paragraph that motivates pooling. Move the baseline dissection (slope, poly(dA:dT), Markov) to the supplement. Take it out of the abstract. Fig. 1b,c could become one panel.

### 2.6 Branding and title

- **"Rank-12" and "Kirchhoff":** the method is named after a numerical detail. What gives the gain is using all 16 dinucleotides with covariance weighting. The rank deficiency only explains why a pseudoinverse is used. "Kirchhoff" will puzzle readers; the fact is that dinucleotide counts are linearly dependent because each base ends one dinucleotide and starts the next.
- **Inconsistency:** the text says "exact rank 12". Fig. 1d shows three small non-zero eigenvalues (about 10⁻⁵) and one zero, labelled "≈ 0". Say "effectively rank 12" or explain the three.
- **Home-grown terms:** "physical overlay" (the field would say map-based or dyad-aligned profile), "symmetry-audited", "narrowband selectivity", "docking excess", "macro-block swap". Each is defensible; together they make the paper sound like it comes from outside the field.
- **Title:** "Reading nucleosome rotational phase from sequence" suggests per-locus prediction, which the paper shows does not work. Suggest "...of pooled genomic events...".
- **Action:** call it "the 16-dinucleotide template" in the title, abstract and headings. Mention rank 12 once, in Methods.

---

## 3. Missing or weird

### 3.1 The human (6-4) photoproduct story stops one step short

- **What the paper says:** naked (6-4) photoproducts give a strong map-based wave; cellular ones are flat; so unpaired overlays mislead and "only paired contrasts establish chromatin causality".
- **What is missing:** the paired contrast itself. The paper has both arms.
- **What the result file shows** (development chromosomes only; `direct_cellular_vs_naked / UV_64PP_Cell_vs_Naked_GSE98025`):
  - map-free, cells minus naked: +0.071 (95% CI +0.045 to +0.093), swap P = 0.001; cells alone 0.091, naked alone 0.020;
  - HeLa map, cells minus naked: signed difference +0.326 (+0.286 to +0.363), phase of the difference curve −1.6°.
- **Reading:** chromatin appears to push (6-4) photoproducts outward, as it does CPDs. In cells this roughly cancels the naked-DNA sequence wave, so the cellular overlay looks flat. That matches the worm (6-4) result in Section 2.7 and makes the story stronger: the paired contrast recovers an effect that both unpaired arms hide.
- **Cautions:**
  - It is a development-set result. The cellular arm was not taken to held-out chromosomes.
  - The map-based difference is mostly the naked arm inverted (an earlier audit pass made this point about the ratio). The map-free difference is the more independent of the two.
  - The cellular map-free arm alone failed the selectivity gate (R = 1.52).
  - I read the JSON only, not the code that produced it.
- **Action:** either report the paired (6-4) contrast as an exploratory development-set result, or say why it is not reported. At minimum, stop calling the cellular signal "flat" without qualification and drop "artefact" for the naked wave. The naked wave may be real sequence-dependent photochemistry.

### 3.2 The yeast test is still the obvious absent one

- Raised in rounds 2 and 3 as optional. I raise it again only because it bears on the pitch.
- Yeast has a chemical map already used here, published CPD maps (ref. 5 is that study; the dataset is already in `docs/DATASET_CATALOG.md`), and is more distant than fly or worm.
- A reader who sees "~700 million years" and a yeast chemical map in the same paper will ask why the species with the best map was not the transfer test.
- **Action:** run it, or add one sentence saying why not.

### 3.3 Plasma section prescribes a study that was not done

- Section 2.6 calls the cohort shift "an essential clinical design constraint" and lists what cancer studies "will require" (1-bp length stratification, end-motif and bin reweighting, disease controls). None of these was tested here.
- A two-cohort difference between different library preparations is expected. The useful findings are narrower:
  - the signal is present in all 278 samples;
  - the 16-dinucleotide template is less noisy than WW/SS on the same events;
  - person-to-person variation is small (under 5% of the mean), which is discouraging for biomarker use and should be said plainly.
- **Action:** cut the prescriptions to one sentence in the Discussion. Remove "clinical" from Results.

### 3.4 Smaller oddities

- **Archaea and "Tree of Life":** the Discussion's last sentence extends to archaeal histones. Archaeal histone particles wrap much shorter DNA (inference), so a ±73-bp template would not apply as it stands. Three animals do not support "Tree of Life". Cut.
- **Transcription factors:** bulk ChIP-bound sites are mostly nucleosome-depleted and come from many cell types, overlaid on HeLa dyads. The design can show the motif self-periodicity trap. It cannot test pioneer-factor rotational preference. Say this in one clause and drop the pioneer versus non-pioneer framing from the text and from the Table S5 title.
- **"Inverting its sign" (Section 2.3):** naked DNA giving a weak inward CPD signal is expected, because TT sits where the minor groove faces in (inference: also reported in the yeast and melanoma literature). Present it as expected, not as a finding.
- **"~700 million years":** used four times. Histone–DNA mechanics are physics and histones are among the most conserved proteins, so transfer is the expected outcome. Use the figure once.
- **Over-precision:** read counts to the unit (9,134,090), AUROCs to four decimals, 100.0% purity. Round in the main text.

---

## 4. Length and redundancy

- **Size:** main prose is about 4,600 words (abstract 200, Introduction 260, Results 2,640, Discussion 370, Methods 1,310), plus two tables. The supplement is about 9,900 words. That is normal for a methods paper.
- **The problem is density:** many sentences carry three numbers and two caveats. The abstract has 15 numeric values and four undefined terms in its first two Results sentences.
- **Breadth:** the paper makes about nine separate claims with equal weight. Pick three headline claims (the method beats WW/SS on real data; paired controls are necessary; one template transfers across species) and let the rest support them.

| Section | Verdict | Suggestion |
|---|---|---|
| Abstract | Too dense | Open with one plain sentence on what the method does. Remove the bound, "rank-12" and "symmetry-audited". Keep about six numbers. |
| Introduction | Too thin (260 words) | Add the lineage and borrowed-map points from 2.1 and 2.2. It can grow by 150 words. |
| 2.1 Single-window bound | Over-weighted | One paragraph; the rest to the supplement (item 2.5). |
| 2.1 Calibration, power, symmetry check | Core | Keep. |
| 2.2 Panorama | Useful | Keep. State the funnel once. |
| Table 1 | Useful | Re-label by biology; add the "previously reported" column. |
| 2.3 Paired controls | Strongest section | Keep; complete the (6-4) story. |
| 2.4 Germline | Weak result with a long defence | Two sentences. The omnibus-versus-projection explanation belongs in the supplement. |
| 2.5 Negatives | Useful, short | Keep. The second paragraph is a list and can move to Supplementary Note 1. |
| 2.6 Plasma | Over-interpreted | Cut by a third (item 3.3). |
| 2.7 Cross-phylum, last two paragraphs | Reads as a reply to reviewers | Move the control matrix and the post-hoc detail to the supplement. Leave two sentences. |
| Table 2 | Overloaded | The last column holds five results per cell. Drop the post-hoc and control rows; they are in Table S7. |
| Discussion | Summary plus caveats; no engagement with prior work | Add one paragraph placing the method against borrowed-map overlays and sequence models of positioning. Drop the repeated split caveat. |
| Supplementary Note 1 | Partly repeats the main text | Item 5 ("cohort and confounder caveats") restates Sections 2.6 and 2.7 nearly word for word. Cut it. |

---

## 5. Alignment with the field

- **Reference list is light for the breadth:** 37 references across eight biological systems.
- **Missing lineages, all (inference), to be checked by the reference pass and not taken from me:**
  - sequence periodicity and nucleosome positioning models beyond refs 2 and 3 (early 10-bp periodicity work; the 601 sequence; the genome-wide sequence-model debate around 2009);
  - classic nucleosomal integration-site work from the 1990s showing integration at outward-facing major grooves. Refs 4 and 8 are not the natural citations for that sentence in the Introduction;
  - plasma DNA: the original report of a 10-bp ladder in short fragments, and the nuclease work that explains it;
  - rotational positioning of transcription-factor motifs on nucleosomes beyond ref. 22.
- **Vocabulary:** see 2.4 and 2.6. The trial-style terms and home-grown names are the main reason the paper does not sound like it comes from inside the field.
- **Venue:** the Motivation/Results/Conclusion abstract suggests a bioinformatics methods journal. For that audience the weight should sit on method, calibration, comparison with alternatives and software. The comparison that audience will ask for first is map-free against a borrowed map (2.1), not only rank-12 against WW/SS.

---

## 6. Suggested order of work

1. Decide the pitch: validated tool plus controls, with known biology as the benchmark (2.3). The other edits follow from it.
2. Rewrite the abstract and Introduction around 2.1 and 2.2.
3. Remove the process skeleton and rename terms (2.4, 2.6).
4. Shrink the single-window material (2.5).
5. Check and report, or explain, the paired human (6-4) contrast (3.1).
6. Trim Sections 2.4, 2.6 and 2.7 and Table 2 (Section 4 table).
7. Add the missing lineages after checking them (Section 5).
8. Optional: the yeast test (3.2).

A human reader from a chromatin or UV-damage laboratory remains the most valuable next step. The pitch questions in Section 2 are the ones they would settle fastest.
