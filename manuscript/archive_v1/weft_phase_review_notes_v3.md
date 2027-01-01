# WEFT-Phase manuscript: third-round review notes (42-page version, 11 December 2026)

**Manuscript:** "Reading nucleosome rotational phase from sequence without a matched map" (O. J. Rimington)

**Reviewer:** Claude (same model family as the study's auditor, so not an independent review)

**Basis:** full text of the PDF, arithmetic rechecks from the manuscript's own tables, and web checks of references. No code or raw data was examined. Figures were read from their extracted text and captions only in this round.

**Status of items:** reviewer observations to verify before acting. UNVERIFIED marks anything that could not be confirmed either way.

---

## 1. Verdict

- The round-two fixes are good. Most were done properly, several were done better than asked (the post-hoc equal-depth and read-weighted analysis with all four worm pairings).
- The paper is close to uploadable. Two remaining items are factual errors a reader would catch (3.1, 3.2). One needs the author's own check (3.3). The rest is wording.
- Length is much improved: 46 to 42 pages, with a tighter abstract, shorter captions and Table 1 moved to the supplement.

## 2. Round-two fixes: status

| Round-two item | Status |
|---|---|
| 3.1 Fly result presented as blind prediction | Fixed. Both source papers are now credited with the prior finding; "replicated published" used throughout. |
| 3.1 Check Kose 2025 for a worm equivalent | Fixed and verified (see 2.1 below). |
| 3.2 Fly bridge oversold | Fixed. Abstract no longer quotes "within 8°"; interval, replicate gaps, MNase origin and the uncorrected -170.4° are all stated. |
| 3.2 Change of bridge map unexplained | Explained, but the explanation is in the wrong place (item 3.8). |
| 3.2 Yeast bridge | Not done. Optional. |
| 3.3 "Uniquely enables" | Fixed. Now "removes the need for matched maps and scales cheaply". |
| 3.4 Worm controls understated | Fixed in the main text (13 of 39 intervals, per-stratum ratios). One residual selective statement (item 3.4). |
| 3.4 Equal depth, all four pairings | Done, labelled post hoc. |
| 3.4 Nulls that cannot fail | Fixed. Now described as SE-calibration checks, not an acceptance test. |
| 3.4 "3 of 3 evaluable" | Fixed. |
| 3.5 Pre-specification unverifiable | Addressed with a public release tag. Needs the author's check (item 3.3). |
| 3.6 Germline amplitude interval | Changed to a signed projection, which raises a new question (item 3.6). |
| 3.7 Cristiano count | Disclosed but not resolved (item 3.2). |
| 3.7 Worm assay name, "cellular" | Fixed. Now "whole-animal in vivo Damage-seq". |
| 3.8 References | Ref 25 confirmed. Ref 11 DOI resolves to the publisher (item 2.1). |
| Section 4 small fixes | Mostly done: Fig. 3 title, "prove", "bacterial", abstract R count, z count, internal file keys. |
| Section 6 cut-down | Done to a useful degree. |

### 2.1 Web checks this round

- **Ref 25 (Pathak et al. 2026, mBio 17(4), e00090-26):** confirmed on the publisher page. Title, journal, volume and issue match.
- **Ref 11 (Li et al. 2026, Mol Syst Biol):** the DOI resolves to the publisher, but the page could not be read. Journal details still not directly confirmed.
- **Ref 17 (Hickman et al. 2025):** not checked.
- **Kose et al. 2025 (worm source paper), read for content:**
  - Reports ~10-bp periodicity around nucleosome dyads for both CPDs and (6-4) photoproducts.
  - Raw damage peaks at minor-in positions; peaks move to minor-out only after normalising to a sequence-based simulation.
  - Dyads were called with nucleoATAC from whole-animal ATAC-seq (9,149 dyad centres), not from an MNase or chemical map.
  - Assay is "Damage-seq"; whole L1 larvae were irradiated.
  - Repair: slower in nucleosomal than linker DNA. Rotational periodicity of CPD repair disappears after normalisation; the authors conclude repair acts uniformly across the nucleosome.
- **Pre-registration release tag:** could not be loaded (fetch-service rate limit on GitHub, not a refusal by the site). UNVERIFIED.

### 2.2 Recomputed and consistent

| Claim | Check | Result |
|---|---|---|
| 13 of 39 control intervals below zero, 1 above | Count of asterisks in Table S7 Part B (10 worm + 3 fly; 1 above) | Holds |
| Worm contrast about 3-4x control variation | 0.086-0.096 / 0.027 | Holds |
| Fly contrast about 5-8x naked bias | 0.114-0.175 / 0.021 | Holds |
| All four worm pairings within ±11° | -3.4°, -5.4°, +11.0°, +10.1° (equal depth) | Holds |
| Per-library repeat SD 0.0101 | 0.0143 / √2 | Holds |
| Cohort shift about 3x biological SD | 0.031 / 0.009 | Holds, but see 3.1 |

---

## 3. Remaining issues (ranked)

### 3.1 Abstract misstates the cohort shift

- **Problem:** the abstract says the plasma analysis reveals "a threefold inter-cohort shift". The shift is 1.18-fold (0.200 versus 0.169). "Threefold" is the ratio of that shift to the estimated biological SD. The Discussion states it correctly.
- **Second problem:** the ratio itself is fragile. The biological SD (about 0.009) comes from subtracting two variances, with the technical term estimated from 16 "Rep" pairs whose nature is not established (item 3.2).
- **Action:** in the abstract, say "a 1.18-fold amplitude shift between cohorts, larger than the spread between individuals". Avoid "threefold" in the abstract; keep "roughly three times" in the text with the caveat that it rests on 16 repeat pairs.

### 3.2 "Individuals", "people" and "sequenced twice" are not established

- **Problem:** Section 2.6 now discloses 246 FinaleDB base sample IDs (244 CGPLH + 2 CGH) against 245 healthy individuals in the Cristiano paper. The mismatch is stated, not resolved.
- **Inconsistency:** the abstract, Table 2, Fig. 5 and the Discussion still say "278 individuals" or "278 healthy people". The Fig. 5a caption says "people sequenced twice" for the Rep-suffixed libraries, while the text calls them only "Rep-suffixed pairs".
- **Action:**
  - Check the Cristiano supplementary sample table: what the two CGH IDs are, and what "Rep" denotes.
  - If that cannot be resolved, write "278 samples (unique base IDs)" everywhere and "16 repeat libraries" rather than "people sequenced twice".
  - Move the ID breakdown out of the opening sentence of 2.6 into Methods.

### 3.3 Pre-registration: author must confirm what the tag shows

- **Not checked by the reviewer:** the tag page would not load.
- **Points to confirm:**
  - The release publication time precedes the first download of fly, worm and plasma target data.
  - The driver agent reported a "live feasibility probe" of these datasets before the protocol was locked. If that touched only accessibility, say so in Methods 4.1 ("dataset availability was checked before registration; no target data were analysed").
  - The tag is named "prereg-v2". State what v1 was, or rename.
  - The tag text contains the criteria actually used for the primary tests (PATC < 275, sign and ±30° phase rule, the cells-minus-naked endpoint).
  - Methods 4.1 lists four later adaptations, including the switch to 6-mer controls, which defines the "primary" contrast. Say plainly which elements were registered and which were chosen afterwards.
- **New blanket sentence:** "All criteria, chromosome splits and masks were set by the author before evaluating held-out data." Keep only if true of the R ≥ 2 gate, the five replication criteria and the per-domain masks.

### 3.4 Two selective statements about the post-hoc worm and fly results

- **Worm No-UV:** Table 2 and the Fig. 5f caption say unirradiated worms are null or give "no consistent signal". Table S7 Part D shows that under read weighting, No-UV 1 minus Naked 1 is +0.031 (95% CI +0.002 to +0.060, P = 0.016), in the same direction as the effect and about a quarter of its size. At 4-mer equal depth, No-UV 2 minus Naked 2 is -0.022 (CI excludes zero).
- **Fly replicates:** the text says read weighting gives +0.204 and +0.177, "tightening replicate agreement". Under equal depth the replicates remain apart (+0.202 versus +0.124, intervals not overlapping). Only the favourable mode is quoted.
- **Action:** report both modes for both statements in the main text. One sentence each.

### 3.5 New mechanistic claim from a post-hoc analysis

- **Claim (Section 2.7):** worm amplitude stays higher at 8-48 h than at 0 h under equal depth, "showing that post-UV amplitude growth is not purely site saturation and is consistent with slower nucleosomal repair [31]".
- **Support:** the source paper does report slower repair in nucleosomal than linker DNA, so a growing nucleosomal share of surviving lesions is a coherent reading.
- **Tension:**
  - The same paper found rotational repair uniform after normalisation, so the growth should not be described as a rotational repair preference.
  - The manuscript's own human NHF1 time course is described the other way: the physical wave fades by 24 h, "consistent with repair".
- **Action:** keep the observation, drop "showing that", and add one clause distinguishing enrichment of nucleosomal lesions in the surviving pool from rotational repair bias. Or move the whole point to the supplement.

### 3.6 Germline signed projection now disagrees with its own P-value

- **Problem:** the HeLa overlay is reported as non-significant (P = 0.333), and beside it a signed projection of +1.6% with 95% CI +0.4% to +2.8%, which excludes zero. The text still says "consistent with limited power".
- **Questions a reader will ask:**
  - What is "the development direction"? If it is a phase estimated from a development-set overlay that was itself not significant, it is arbitrary. The expected orientation (180°, minor groove in) is the defensible choice.
  - Why does a bootstrap interval imply roughly z = 2.7 while the permutation test gives P = 0.33? Either the omnibus test is much less powerful than a one-direction projection, or the bootstrap understates variance (for example by not resampling the expectation term).
- **Action:** project on 180°, say plainly "weak evidence in the expected direction; the omnibus test is not significant", and check that the bootstrap and the shift null use comparable variance.

### 3.7 Description of the worm source result

- **Problem:** Section 2.7 says both source studies "previously reported ~10-bp minor-groove-out periodicity using nucleosome maps". For the worm paper, minor-out appears only after normalising to a sequence simulation (raw peaks are minor-in), and dyads came from ATAC-seq-based calls.
- **Why it helps you:** raw minor-in damage in worm matches the small minor-in signal in your naked and No-UV controls. One clause makes the two papers agree visibly.
- **Action:** reword to "reported minor-groove-out enrichment after sequence normalisation, on ATAC-derived dyad calls".

### 3.8 Process narration still in Results and captions

- Section 2.7: "(an informal earlier note's chemical-map accession proved to be mouse scMNase)". Readers never saw that note. Delete from Results; the Supplementary Note entry is enough, or drop it entirely.
- Table 1 caption: "bootstrap R intervals were not serialised for frozen human test runs". Say "were not computed".
- Section 2.6, first sentence: nested dashes and sample-ID counts. Split it.

---

## 4. Small points

- **Discussion:** "Transfer across ~700 million years reflects conserved histone-DNA bending mechanics". The previous version said "is consistent with". Restore the hedge.
- **Fly bridge "independent":** the MNase dyad map comes from the same source paper, and the overlay largely repeats that paper's own analysis. Call it "the source study's MNase map".
- **"Ubiquitous in healthy blood"** rests on two cohorts. Say "present in every library from both cohorts".
- **Section 2.7 final paragraph** (post-hoc analysis) is now the densest passage. It could be halved, with the numbers left in Table S7 Part D.
- **Yeast bridge** (chemical map plus yeast UV data) remains the obvious way to strengthen cross-species validation. Optional for this version.
- **Ref 17** still unchecked; ref 11 journal details not directly confirmed.

---

## 5. Is it ready?

- After 3.1 and 3.2 (factual) and the author's own check of 3.3, yes, for a preprint.
- Items 3.4 to 3.8 are an hour or two of wording.
- A human domain reader on Sections 2.6 and 2.7 is still the most valuable remaining step.

## 6. Suggested order of work

1. 3.1: correct the abstract.
2. 3.2: resolve or relabel sample IDs and repeat libraries.
3. 3.3: author confirms tag timing and content; adjust Methods 4.1.
4. 3.4 and 3.5: report both post-hoc modes; soften the repair interpretation.
5. 3.6: project germline on 180°; reconcile interval and P.
6. 3.7, 3.8 and Section 4: wording.
