# Stage M5 editorial and visual review (`review_m5_opus.md`)

**Reviewer:** Claude Fable 5.2. The protocol assigns M5 to Claude Opus 5.5 and the file keeps the protocol's name, but this pass was run by Fable 5.2; where the visual check below says "Opus 5.5" in the request, read "Fable 5.2".
**Target:** `manuscript/draft.md` at `636c50f`, `figures/fig1`–`fig5` PNGs, `manuscript/FIGURE_SPEC.md` Section 2.
**For:** Gemini Neon (`manuscript/m5_triage.md`), then O.J.R.

**Overall.** The draft is free of vault, hash and audit vocabulary, and the Pass 25 steers are mostly honoured: the PRO-seq causal boundary is stated correctly in the Abstract, Results 2.4, Discussion limitations and the Fig. 4 legend. It is not ready for M6 as it stands. Eleven items need a decision or a correction: three undisclosed facts about how the held-out chromosomes were used, three sentences that claim more than the data support, and five table or figure entries that do not match the committed artefacts.

Tags: `[SUBSTANTIVE]` changes what the paper claims or corrects a wrong number; `[MINOR]` is wording, rounding or style. Line numbers refer to `draft.md`.

---

## 1. Scope

**Read in full:** `docs/MANUSCRIPT_PROTOCOL.md` §§2.1–2.4; `docs/audit/AUDIT_LOG.md` Pass 25 (and the Pass 24 steer text); `manuscript/draft.md`; `manuscript/review_m4_neon.md`; `manuscript/FIGURE_SPEC.md` Section 2; all five figure PNGs.

**Checked by script against the draft:** `corduroy_endpoints_vault_final.json`, `corduroy_endpoints_val_dev.json`, `corduroy_endpoints_val_dev_addendum.json`, `corduroy_final_dev_benchmark.json` (all of Table 2 and Supplementary Table S6); `results/v2_all_splits_summary.json` (Table 1 human rows, S1 test columns, S3); `results/v2_track5_cross_phylum_ktwins.json` (S4); `results/v2_track6_unique_donors_summary.json` (S5); `investigations/k_twins_power/results/null_calibration.json` and `valdev_replication.json` (S2, S1 validation $n$).

**Read in part:** `investigations/corduroy_final_runner.py` (the PRO-seq arm function only); `scripts/plot_fig1.py` (null-design list only); `scripts/plot_process_governance.py` and the audit log (grep for the UV build fix and the retired cfDNA arm).

**Not read or not checked:** `FIGURE_SPEC.md` Section 1; `outline.md`; `references_seed.md`; `figures/process_governance.*`; plotting scripts other than the two greps above; `pass23_steer77_proseq_seqctrl_dev.json` and the Fig. 4e–g calibration values; the Rust benchmark, power-curve and dyad-QC artefacts behind Fig. 1g–i; S1 validation $Z$ and interval columns; Table 1 fly and worm phase and $R_{\mathrm{nb}}$ cells; every reference. No pipeline code was run.

**Inference, not verified:** item 3.1 rests on an algebraic argument about the scorer, not a test. Item 2.1 rests on the statement in `FIGURE_SPEC.md` Section 2 (process-diagram correction 3), which I did not trace back to the notebook.

---

## 2. Undisclosed use of the held-out chromosomes

Protocol §2.1 strips workflow ritual but requires non-replications and post-hoc corrections to stay in the paper in plain prose. Three are missing.

**2.1 `[SUBSTANTIVE]` The 1:8 rotational results are a second evaluation of the test chromosomes.** `FIGURE_SPEC.md` records that the 1:8 re-run read the validation and test chromosomes after the 1:1 version had already been evaluated there. Table 1, S3, Fig. 2a/e and the sentence "Expanding from 1:1 to 1:8 matching rescued four weaker periodic cancer arms" (L45) all present these as frozen held-out results with no qualification. The four "rescued" arms (SBS5, SBS12, SBS18, SBS40) failed the first held-out evaluation and passed the second. Add a Supplementary Note item saying plainly that the test chromosomes were first evaluated with 1:1 controls, that the 1:8 results are a re-evaluation of the same chromosomes, and which arms changed status. Replace "rescued" with a neutral phrase in L45, S1 and S3. Only the translational and diagnostic endpoints (Table 2) were first-look.

**2.2 `[SUBSTANTIVE]` The UV genome-build correction was made after the test chromosomes had been examined.** Supplementary Note item 2 (L304) reads as if the hg19/hg38 mismatch was caught beforehand, and gives a bare "$Z = 37.50$" with no "before" value. The repository record treats it as the one correction made after the held-out look. State the timing and give before → after.

**2.3 `[SUBSTANTIVE]` The mononucleosome-midpoint arm failed held-out validation and is presented as a finding.** On pooled libraries this arm failed the detection rule on validation chromosomes and was withdrawn; on test chromosomes one of three libraries passes. In the 278-person cohort the median $R_{\mathrm{nb}}$ is 1.11 and only 25% of individuals reach 2.0, the paper's own threshold, which it uses to call HIV-1 "broadband". Results 2.3 (L77) and Fig. 3d–e nonetheless state that midpoints "invert to minor-groove-in orientations across 98.9% of donors". The sign consistency is real. Describe it as a sign-consistent but non-selective signal that did not pass the detection rule, in L77, and record the failed arm in Supplementary Note 1. The Fig. 3 legend needs one clause to the same effect.

---

## 3. Claims that outrun the evidence

**3.1 `[SUBSTANTIVE]` The strand-flip result (Fig. 4b, L83) is a check that cannot fail.** The flipped score is computed on the same sites with strand labels negated. For a dyad-symmetric template this returns the negative of the original phase by construction, whatever the data; the 0.2–0.4° residuals are numerical. It is a sound implementation check. It is not evidence that "the signal follows transcription direction" (Fig. 4 legend b). The evidence for directionality is that the phases sit away from 0° and ±180° (−37° to −92° across libraries and partitions), and no interval on those phases is committed. Reword L83 and legend b as a software consistency check, and either drop the directionality claim or support it with phase intervals. If the template is not dyad-symmetric this objection weakens; please confirm.

**3.2 `[SUBSTANTIVE]` Discussion L124 breaks the limit on the donor-attribution result.** "Apparent between-donor variation in somatic cancer signatures largely reflects sequencing cohort, assignment quality, and regional mutation composition rather than tissue-specific chromatin mechanics" generalises one signature (SBS17b) to all, reads an association as a cause, and makes a tissue claim in the negative direction. The agreed supported statement is that donor-level technical and composition covariates account for most between-donor variance in SBS17b, with no tissue or mechanism claim either way. Results 2.5 gets this right; the Discussion should match.

**3.3 `[SUBSTANTIVE]` "Technical confounding" overstates in the 2.5 heading and the Fig. 5 title.** Technical covariates alone (Model A1) explain 37% on test chromosomes. The 63% needs the composition covariates (GC, genic, near-TSS, on-dyad, hotspot, CTT context), which are not technical and may be biological. Use "technical and composition covariates" in both, as the Abstract already does.

**3.4 `[SUBSTANTIVE]` Discussion L124 claims the gene-body test separates chromatin from sequence preference.** "Paired cellular-versus-naked benchmarks and controlled gene-body tests separate genuine *in vivo* nucleosomal protection from confounding sequence preference" is true of the naked-DNA pairs and contradicts the paper's own PRO-seq boundary. Split the sentence: naked-DNA pairs separate the two; the 7-mer-controlled test excludes sequence context up to 7 bp only.

**3.5 `[SUBSTANTIVE]` Unirradiated worms are not "null" (L75, Table 1 L64, S4 L393).** For the primary 6-mer contrast the two replicates are +0.014 (interval −0.003 to +0.032) and −0.024 (−0.042 to −0.005); the second excludes zero, so "Crosses 0" in S4 is wrong. With 4-mer and 3-mer contexts replicate 1 is positive with intervals excluding zero ($p$ = 0.004 and ≤ 0.001). The honest statement is "no consistent outward signal: replicates differ in sign and are about one-fifth the size of the irradiated contrast". The Fig. 3 legend's "no outward signal" would be safer as "no consistent outward signal".

**3.6 `[MINOR]` Smaller over-statements.**
- L45 "All 12 … replicate cleanly": SBS4 liver passes at $p$ = 0.032 with a 103° phase interval and sits on the threshold line in Fig. 2a. Say 12 pass the detection rule and one is marginal.
- L47 "naked DNA remains flat" for PFV: the naked arm is significant but non-selective ($p \leq 0.001$, $R_{\mathrm{nb}}$ = 1.44, amplitude 0.007 against 0.434). Use the HIV-1 wording.
- L83 "stays near nominal 5% (2.5–9.5%)": two cells are at 9% and 9.5% of 200 sets, which is not near 5%. Give the range without "near nominal".
- L124 "confirms … an invariant sequence language": use "is consistent with a conserved". The ~600 million year figure is cited to two UV-mapping papers; it needs a divergence-time source or removal (M6).
- L307 a failed replication does not "show" motif self-periodicity; say the signal did not replicate.
- L112 "confirm separation" for annotations labelled exploratory: use "show the same direction". The exonic difference is driven by the MNase side.
- L164 "establishes that … modulation is concentrated tightly over the central nucleosome zone" presumes a nucleosome at the event. Use the Fig. 4 legend's wording ("near the event, where a nucleosome would sit").
- L37 "end-to-end" 122 s is scoring time; data staging took a further ~6.5 min.
- Intensifiers: "cleanly" appears 11 times, "strictly" 6, plus "decisively", "striking", "Crucially", "proves", "solves". Cut most.

---

## 4. Numbers that do not match the artefacts

**4.1 `[SUBSTANTIVE]` S4 fly rows (L388–389) report the wrong contrast.** +0.0162 [+0.0068, +0.0248] and +0.0171 [+0.0087, +0.0253] are the amplitudes around the independent S2 dyad map. The map-free "6-mer 1:8" contrasts the rows are labelled as are +0.165 [+0.150, +0.181] and +0.106 [+0.091, +0.122], which is what Fig. 3b plots. Also in S4: worm PATC < 275 is +0.08 to +0.11 across replicates, not "+0.09 to +0.10"; and "1:8" should give the achieved K, which is about 1.8 in flies and 2.5 in worms, all on the wider band.

**4.2 `[SUBSTANTIVE]` S2 does not contain the design that sets the "3% to 10%" range (L35, L345–354).** The 10% and 9% values come from the "twins at least 150 bp apart, 200–500 bp band" design, which Fig. 1f shows (with its 400-run repeat) and S2 omits. S2 instead lists designs the figure does not show, including one at 0%. "Nine designs" counts the failing naive design among the nine. Make S2 list the same designs as Fig. 1f, add any extras as extras, and reword L35.

**4.3 `[SUBSTANTIVE]` Donor counts behind $I^2$ and $\tau^2$ differ (L114, S6 L423, Fig. 5e).** $\tau^2$ = 0.0264 and the meta-regression use the 150 donors meeting the inclusion rule. $I^2$ = 50.7% is the permutation value from the donor summary, which lists 277 donors; the 150-donor value is 64.2%. The text, S6 and the Fig. 5e annotation ("150 donors, $I^2$ = 50.7%") pair them. Either report 64.2% with the 150 donors or state both donor counts. Please confirm which donor set the permutation $I^2$ uses.

**4.4 `[SUBSTANTIVE]` S6 dyad-overlay $p$ range is wrong (L419).** The four $R_{\mathrm{nb}}$ $p$-values are 0.048, 0.286, 0.048 and 0.143, so the range is 0.048–0.286, not 0.048–0.143. In L313, "at most 1/20 exceedances" refers to a different quantity (control draws passing the periodicity rule) and should say so.

**4.5 `[MINOR]` Permutation count for the donor models.** Table 2's note says 999 permutations, but the three donor-attribution rows used 1,000 (floor 1/1001; Model B 0.453 = 453/1001). State both counts.

**4.6 `[MINOR]` Model B $p$-values.** Table 2 gives only the test $p$ (0.453). The validation increment was nominally significant ($p$ = 0.003) and development was not ($p$ = 0.641). Fig. 5f shows all three; add them to S6 so the prose "inconsistent" is backed by a table.

**4.7 `[MINOR]` Rounding and small slips.**
- 0.738 against 0.739: the raw value is 0.738456, so 0.738 is correct. Fig. 5 prints 0.74 and needs no change. The only 0.739 left in `manuscript/` is `FIGURE_SPEC.md` L85 (Section 1). Delete the S6 footnote sentence "0.73846 rounds to 0.738" (L425); it answers a question no reader has.
- S6 paused intervals: K562 HS30 upper bound is +0.0242 (not +0.0243); DLD-1 NELFC lower bound is −0.0069 (not −0.0070).
- S6 exonic row puts the chemical-only $p$ (0.404) in the $p$ column beside a $\Delta\rho$ whose own $p$ is ≤ 0.001. Give both, labelled.
- S1 PFV "test pair ratio ×1.1": the pair counts are 16,673 and 16,933, a ratio of ×0.98.
- S1 MLV shows a validation ratio (×1.54) in a test column although a test value exists (×1.24).
- Fig. 1a says 34 test arms and Fig. 2e says 32. State which two are excluded from 2e.

Everything else I checked in Table 2, Table 1 (human rows), S3, S5 and the remaining S6 rows matches the artefacts.

---

## 5. Steer compliance

| Steer | Status |
|---|---|
| 81 (Model B supports no claim) | Met in Results 2.5 and Fig. 5f. **Broken in Discussion L124** (item 3.2). |
| 83 (paused subsets) | Met: $n$, intervals, both nominal values, "underpowered", never a negative control. Absent from Fig. 4. |
| 84a (held-out headline values) | Met: 63% leads; all three partitions in Table 2. |
| 84b (all three Model B values) | Met for values; $p$-values incomplete in tables (item 4.6). |
| 84c (prior rotational knowledge of PFV and UV) | Met (L85, Fig. 4 legend c). |
| 84d (floor $p$ with permutation count) | Met, except the count for the donor models (item 4.5). |
| 84e (dyad overlays descriptive only) | Met in wording; $p$ range wrong (item 4.4). |
| 84f (secondary compartments exploratory) | Met in text, S6 and Fig. 5c–d. |
| 84g (later analyses exploratory) | Nothing new found. See item 2.1 for the earlier re-evaluation. |
| PRO-seq causal boundary | Met in Abstract, L89, L128 and the Fig. 4 overview. Contradicted once in L124 (item 3.4). |

---

## 6. Readability and house style

All `[MINOR]`.

- **Process vocabulary.** No vault, hash or audit tokens. Residual workflow words: "confirmatory" (5 uses, including "five multi-pillar confirmatory endpoints", L37), "non-gating" (Table 2 note, S6), "Rescued" (S1, S3), "retired" and "pruned" (L176, S7), "pipeline upgrade" (L33). "Our strict multi-criterion replication rule" (L45) is never defined; Methods 4.2 defines only the two-part detection rule.
- **Abstract.** 236 words, but about nine numbers against a target of three to five. "(all within ±10° of minor groove out)" reads as applying to the whole list, including the groove-in arms; attach it to the plasma cohort. "Self-calibrated" in the Conclusion is undefined.
- **Dense paragraphs.** L33 (nine ratios), L35, L47 and L89 (one 60-word parenthesis) still echo table cells. L31 is a single 75-word sentence.
- **Spelling.** "vectorized" (L37) → "vectorised". Reference titles keep their original spelling.
- **Table titles.** Table 1 says "on frozen held-out test chromosomes" but includes fly, worm and cohort rows. Table 2 says "validation and test" but has a development column.
- **Counts that disagree.** Transcription factors: "20 direct binding maps" (L126), "five candidate factors … 0/5" (L307), "Retired 20 TF binding sites (0/5)" (S7). Say 20 screened, 5 taken forward, none replicated, if that is the case. S7 calls the germline data "phase-3" and "expanded WGS" in the same row.
- **References.** [38]–[41] are still stubs, and [41] has a DOI I could not assess. [23] is a preprint on which every human dyad comparison depends. These are M6 items.

---

## 7. Figures

No clipping, overlap or illegible text in any of the five PNGs. Legend geometry is consistent. Changes needed follow from the items above.

| Figure | Change | Tag |
|---|---|---|
| Fig. 4b and legend b | Recast as an implementation check; drop "the signal follows transcription direction" unless supported (item 3.1). | `[SUBSTANTIVE]` |
| Fig. 5 title; panel e annotation | "technical and composition covariates" (item 3.3); fix the "150 donors, $I^2$ = 50.7%" pairing (item 4.3). | `[SUBSTANTIVE]` |
| Fig. 3 legend d/e | One clause that midpoints are sign-consistent but below the selectivity threshold (item 2.3). | `[SUBSTANTIVE]` |
| Fig. 3 legend b | "no consistent outward signal" (item 3.5). | `[MINOR]` |
| Fig. 2a/e | If item 2.1 is accepted, no canvas change; the disclosure goes in Supplementary Note 1. | — |
| Fig. 5f | Leave at two decimals (0.74). No 0.738/0.739 conflict on canvas. | — |
| Fig. 1 height | 245.6 mm passes the script's 246 mm assertion. Leave it. | — |
| All | Unit hyphenation differs: "10.3-bp", "10-kb" in Figs 1, 4, 5; "10.3 bp", "3 bp" in Figs 2, 3. Fig. 5 overview says "10-bp" where the rest say 10.3. Panel titles are capitalised in Figs 1, 4, 5 and lower-case in Figs 2, 3. Pick one of each. | `[MINOR]` |
| Fig. 3b | The "$p$ = 0.04–0.10" label sits on the repeat-stratum interval line. | `[MINOR]` |

`process_governance` needs no change from this review: no tally or steer count moves. I did not re-inspect it.

---

## 8. Suggested triage order

1. Decide items 2.1–2.3 first; they set what "held-out" means in Table 1 and S3 and need O.J.R.'s view.
2. Fix the wrong table entries (4.1–4.4); these are mechanical.
3. Reword the five over-claims (3.1–3.5) and regenerate Figs 3, 4 and 5 legends and titles.
4. Sweep section 4.5–4.7 and section 6 in one pass.

— Claude Fable 5.2
