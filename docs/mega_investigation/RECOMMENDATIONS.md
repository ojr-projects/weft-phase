# Corduroy | What to do next

**Keep maize Mu first. Hold the phase test. Start a rice data inventory in parallel.** The next milestone is a blinded decision on whether the maize study can distinguish a flanking signal from target recognition and differential recovery. Defer the engine rewrite and any wider species survey until a specific failure justifies them.

[Core methods synthesis](../../core_method_synthesis.md) · [Genomics synthesis](../../genomics_synthesis.md) · [Existing experiments ledger](../tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md) · [Stage 0 lock](../../investigations/tree_of_life/TOL_STAGE0_LOCK.json)

This is a recommendation after reviewing both syntheses, source code, published metadata and the existing feasibility report. No new cohort analysis, power run, split change or authorisation is implied. Keep all maize work on the permitted W22 v2 DEV chromosomes 1, 4, 7 and 10. Keep both held-out partitions sealed.

## 1. The biological question worth the investment

Given a recovered insertion in a small region of maize DNA, does a fixed 10.3 bp signal **outside the entire target motif** help predict which eligible centre was used? The [maize series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279993) already has a [tissue and hotspot analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13228492/). Reproducing those observations on the same plants would establish provenance. The opportunity for discovery lies in predicting finer choices within those regions.

### Check what the pilot actually measured

The [Stage 1 report](../TOL_STAGE1_FEASIBILITY_REPORT.md) gives 83,614 provisional DEV events, 7,022 occupied 100 kb blocks and a Kish effective block count of 3,365.9. They answer different questions. The [event parser](../../investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py#L179-L198) aggregates border support across active columns. A companion check restricts the merged table to one plant and tissue. Verify their agreement per sample before using this as a same-sample count. The current code does not establish that wrong pairings actually occurred.

The [information calculation](../../investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py#L666-L717) gives each clean position equal probability. Within a surviving tile it uses the full event count and then scales to the entire provisional cohort. It never requires every observed centre to survive its candidate mask. The [power curve](../../investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py#L749-L788) draws two Gaussian scores under assumed dispersion. This explains how 99.72% retained information and 98.55% projected power at 0.02 can coexist with uncertainty about feasibility. Neither is an estimate of the chance of passing the actual decision rule.

The coordinate check also deserves more precise wording. [Offsets of up to two bases](../../investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py#L386-L404) bring adjacent sequence into shifted nine-base windows. The check used local composition, without computing the event-linked flanking harmonic. Record this limited exposure accurately.

## 2. Three decisions before looking at phase

### A. Can we reconstruct the alternatives that could have been observed?

Make one row per eligible centre within plant × tissue × non-overlapping 500 bp tile. Apply the same coverage, mapping, repeat, parental sequence and two-border recoverability rules to used and unused sites. Eligibility must be measurable in the absence of an insertion. Keep a separate count of observed sites lost at each filter. Reconcile L75T and P99, collapse technical replicates and prespecify exclusions for uncertain identities and E61/E74.

My preference for a future registration is the ledger's one-event rule for shared lineages. Preserve the existing strict screen unchanged and record any change of primary endpoint before outcome access. Keep identifiable independent recurrences across plants. Never assign an ambiguous shared event to a convenient tissue. Compare conservative exclusion of ambiguous events with a prespecified alternative assignment or bound. Under that proposal, the pilot's single-plant, single-tissue filter becomes a sensitivity analysis. It can systematically remove the strongest hotspots. If only that subset is available, restrict inference to recovery of singletons. If unused-site detectability cannot be bounded, stop the targeting study.

### B. Can we separate motif recognition from flanking periodicity?

Verify the approximately 15-base palindrome in [Supplementary Fig. S1 and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13228492/). Protect at least the central ±7 bases and discard every dinucleotide step touching them. Require an invariance test in which changing any protected base leaves the flank score unchanged at fixed coordinates. Check wider masks on identical candidates. Without independent polarity use the reflection-even component alone.

Build the small conditional-choice reference in the [methods synthesis](../../core_method_synthesis.md) outside the released engine. Compare three predictors on the same buffered genomic folds across all plants.

1. Extended motif, local complexity and composition, gene context, recovery and available accessibility.
2. The same model plus the fixed masked flank score.
3. A regularised positional sequence model with comparable tuning effort and the same input span.

The second versus first comparison tests added prediction. The third asks whether the period is a useful low-dimensional description. The WW minus SS channel is additive in adjacent base indicators, so fitting unrestricted positional base effects alongside that harmonic can make its coefficient unidentified. A tie with a flexible model supports a compact description at most.

### C. Is the complete decision adequately powered?

Agree the biological minimum in conditional odds per within-set SD **before** sizing. Resolve the 5,000 independent-unit rule with O.J.R. using thinning, spatial dependence of opportunity and null scores, cluster variance stability and plant concentration. If effective 100 kb blocks govern, the pilot falls short. A finer unit needs independent justification. Keep inference clustered even if thinned neighbourhoods qualify.

Request one table showing **where power is lost**. Each column adds a requirement on the same real-genome draws.

| Scenario | Fixed-score test | Also positive predictive gain | Also beats competing periods | All gates including controls |
|---|---|---|---|---|
| Full motif and recovery alone, including recurrent hotspots | False positives | False positives | False positives | Family error |
| Minimum useful 10.3 bp effect, conservative yield | Detection | Retained power | Retained power | Joint power |
| Nearby wrong periods, coordinate error or mixtures | Detection | Transfer | Misclassification | False promotion |

Regenerate event ascertainment before filtering. Require an intentionally broken analysis to fail on each null panel. In particular, challenge a nine-base adjustment with a longer motif alone. Preserve the ledger's A/B allocation if paired. Require calibrated error and at least 80% joint power at the agreed effect, reporting simulation uncertainty. Stop if information is insufficient.

**Use a paired diagnostic before buying more data.** For each simulated cohort, retain the known event choices before recovery, after border filtering and after singleton selection. Fit the same contrast at all three stages. A slope that appears only at the final stage implicates recurrence censoring. A slope lost at border filtering calls for a better recovery model. If even the original choices cannot separate the injected period from rivals, prioritise independent sequence contexts or stop. More depth on those same choices cannot resolve that limitation.

## 3. What would change the scientific claim?

- **Prediction** requires positive out-of-fold conditional log likelihood gain per event with paired cluster uncertainty excluding zero. Check plant exclusions separately.
- **Specificity** additionally requires a positive simultaneous lower bound against the strongest prespecified off-band rival, including the usual sideband gaps. Re-select the rival in each resample. Preserve the native A1 gates for A1. If neighbouring periods cannot be resolved, report the resolution limit and stop the rotational claim.
- **Physical interpretation** additionally requires consistent direction, dominant symmetry, distance-matched controls and independent tissue-compatible alignment. Check [W22 above-ground MNase](https://www.nature.com/articles/s41588-018-0158-0) and [W22 seedling leaf accessibility](https://pmc.ncbi.nlm.nih.gov/articles/PMC8496265/) before cross-genotype proxies. Verify build and fragment resolution. Leaf accessibility alone cannot locate dyads or establish pollen and root geometry. Submit the relevant Stipulation-S1 plots for O.J.R. inspection.

## 4. Spend the remaining effort in this order

1. **Rice MiRiQ now, metadata only.** Reconcile plant IDs across the [selected original cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC9288566/) and [expanded release](https://pmc.ncbi.nlm.nih.gov/articles/PMC10799713/). Require per-plant callable G:C opportunities or a validated common intersection and reconstruct recurrence filtering. If maize stops and rice passes, register a separate study of recoverable substitutions in sampled survivors. It cannot replicate Mu targeting.
2. **Fission yeast Hermes if the method needs a benchmark.** Compare the same score between [cellular and naked-DNA libraries](https://pmc.ncbi.nlm.nih.gov/articles/PMC3781984/) on shared support. The interaction still includes library and growth effects. Use it to diagnose a specific ambiguity.
3. **Keep the rest in reserve.** Retain rice empty alleles for reconstruction checks. Revisit Paramecium only with tractable counts and verified denominators. If neither lead is identifiable, document the limiting evidence and any defensible bounds. A larger archive cannot recover missing opportunities.
