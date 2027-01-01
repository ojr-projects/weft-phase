# First study | Can synonymous codon order predict a concealed splice junction?

[Method](01_METHOD.md) · [Five research directions](02_RESEARCH_DIRECTIONS.md)

> Given only the synonymous sequence choices within an internal coding exon, can we predict the rotational register of its splice junctions better than expected from the encoded protein, codon usage, exon length and known splicing constraints?

**Proposed decision.** Start with the upstream acceptor of an internal coding exon. Give the predictor 31 complete interior codons and tell it that the acceptor is somewhere in a 30-bond interval upstream. Test whether the ordering of synonymous choices improves the forecast of the concealed bond at a 10.3 bp period. Keep the downstream donor for a separately gated mirror experiment. The 30-bond bin and 31-codon crop are initial design choices. They expose almost three candidate turns and roughly nine turns of interior signal without requiring a complete nucleosome-length tract. They are not empirically optimised.

The design does not assume one nucleosome per exon, a centred dyad, a preferred face or an available nucleosome map. Its first result can establish sequence information. A physical interpretation requires a second result on independently measured dyads. A selection claim requires a third, evolutionary comparison.

## 1. Why the obvious test can be circular

If a predictor is given a full exon, its two ends are already known. If it sees a centred crop and exact length, it can recover both ends by arithmetic. Even an asymmetric run of missing values can tell it where the junction is. Aligning to the largest fitted harmonic and measuring the harmonic again rewards optimisation.

We therefore separate three objects.

* **Outcome** is the true bond's offset inside a fixed genomic bin.
* **Input** is a constant-length interior coding tract that would be identical for every proposed offset in that bin.
* **Counterfactual control** holds the genomic boundaries, exon length, protein and codon inventory fixed while changing the allocation of synonymous codons to permitted positions.

The interval contains geometric alternatives. They need not be AG motifs or viable splice sites. This is a location-prediction task. Testing actual choices among viable sites belongs to [direction 2](02_RESEARCH_DIRECTIONS.md).

## 2. Build the prediction problem without leaking the label

### Geometry

Work in transcript orientation. Use integer indices for **bonds**, so base $i$ occupies the space between bonds $i$ and $i+1$ and has centre $i+0.5$. Dinucleotide steps fall on integer bonds. This is the genomic base-centre convention shifted by half a base. Reverse-complement negative strands before applying the rule.

On each permitted contig fix a 30-bond grid with a reproducible origin from the assembly and contig identifier, independent of junctions. Let $r$ be the leftmost bond of the bin containing the true acceptor $a$, and $k=a-r\in\{0,\ldots,29\}$. Let $b$ be the opposite donor bond. The extractor knows the labels. The predictor never receives the genomic coordinate, transcript identifier or annotation table.

| Quantity | Proposed construction |
|---|---|
| Candidate acceptors | All 30 bonds $r,\ldots,r+29$, with the same choice support for every retained example |
| Interior start $s$ | First complete in-frame codon starting at or after $r+42$, hence $s=r+42+h$ with $h\in\{0,1,2\}$ |
| Supplied sequence | Exactly 93 bases in $[s,s+93)$, ending no later than bond $r+137$ |
| Crop origin $c$ | Midpoint $s+46.5$ in bond coordinates |
| Opposite boundary | Require $b\ge r+154$ and one continuous coding segment throughout the crop |
| Permitted positional metadata | The crop offset $h$ relative to the bin, supplied to every model and controlled in the null |

For example, with $r=0$ and $h=1$, all 30 alternatives use the **same** coding bases [43,136). The acceptor could be bond 2 or bond 28. No padding, feature length or shifted sequence changes between these alternatives. This example illustrates indexing only.

The latest candidate acceptor is at least 13 bp before the crop. Even the latest crop ends at least 17 bp before the required donor. These margins exclude the shared acceptor [−45.5,+5.5] and donor [−5.5,+15.5] protected base centres, including the wider donor [−10.5,+20.5] check. For every other boundary within 300 bp protect its own tract and everything beyond it. Reject a crop if any such hole, overlap, ambiguous base or incomplete codon enters the supplied region. Never encode eligibility by a per-position mask.

**Frame is supplied for extraction.** The first experiment is conditional on a correct translation frame. The offset $h$ may contain information about splice phase. Include it in the baseline, balance it in controls and inspect performance within each $h$. Never supply annotated splice phase along with the crop offset to a predictor intended to infer the bond. Their combination restricts the answer modulo three.

**Exact length is a conditioning variable in the paired experiment.** Every recoding has precisely the original exon length, distance to the donor and eligibility. Keep these out of the anonymous predictor. Evaluate stratified by length and fit a separate length-informed nuisance comparator without supplying the donor coordinate. Report any gain that disappears under this comparator. The eligibility rule can skew $k$ near the shortest allowed lengths. Fit the empirical bin prior on training genes and repeat on exons long enough for every grid phase to pass ($L=b-a\ge154$ bp). Do not assume a uniform label distribution.

### Extraction acceptance tests

1. Replacing $k$ with any other candidate after freezing the bin and interior translation frame leaves the input bytes, validity, feature tensor and baseline metadata unchanged. Only the candidate phase and outcome index may vary.
2. Check the extractor against hand-indexed examples on both strands, at $k=0,29$ and each $h$. Reject examples with two incompatible transcript frames.
3. Attempt to predict $k$ from record order, padding, crop geometry, missingness, file names and fold IDs. Remove these channels. Quantify the remaining legitimate $h$ and eligibility prior. A deliberately exposed donor coordinate plus exact length must recover the answer, demonstrating that the leakage test can fail.
4. Change grid origin in a locked sensitivity run, regenerating eligibility and controls. Cluster repeated genes together. Never select the most favourable grid.

## 3. Cohort and independence

Use one well-annotated mammalian deployment first. The preferred development sandbox is **permitted, already exposed human hg38 development contigs**, subject to the live exposure ledger. Human data cannot supply fresh confirmation. Identify a clean, RNA-backed non-human mammalian panel only after checking current locks, overlap with other tracks and the feasibility of a new registered split. Never infer eligibility from an older list of clean assemblies.

Use internal constitutive U2 coding exons with both junctions supported on the exact assembly by at least five unique split reads with at least eight bases of overhang in each of two independent replicates. Require a unique coding frame, unambiguous transcript orientation, unique k50 mappability equal to 1, >500 bp from all relevant Pol II starts and ends, and no overlapping coding locus or conflicting alternative boundary. Exclude unsupported gene predictions. Audit splice-aligner and annotation effects with an independently supported subset. Keep repeats out of the primary crop and match repeat environment in controls.

Begin with one eligible exon per gene selected by a fixed outcome-blind hash. Group paralogues, orthologues, syntenic copies, overlapping windows and near-duplicate flanks before fold assignment. Measure ACF from 40–5,000 bp and extend if needed. Thin by at least the larger of 200 bp and the measured dependence range. Apply a 100 kb embargo to training neighbours. Keep every recoding, grid origin and endpoint of one component together. Use nested grouped out-of-fold evaluation within DEV. A second species is an independent transfer test only to the extent that genes and histories are independent.

**First output should be a feasibility ledger.** Count eligible exons, genes, linked components, codons that can move, distinct permitted recodings, conditional variation in both quadratures, effective DEV units and expected precision after every filter. Report the loss due to the 93 bp crop and opposing-boundary exclusion explicitly. The target population is relatively long internal exons. It cannot establish behaviour in short exons. Require at least 5,000 effective DEV units, adequate biological groups for the claimed scope and ≥80% power at the registered effect and equivalence margins. No yield is assumed. If the filter leaves too few informative genes, stop before a production sweep.

## 4. Isolate the contribution of synonymous choices

An ordinary WW−SS coefficient over a coding segment contains protein, codon and dinucleotide information. Third bases alone are a poor shortcut. Some synonymous changes occur elsewhere and a single base can change two neighbouring dinucleotides.

For each real crop $X_i$, construct a conditional reference set $\mathcal C_i$ and a documented weighting rule. Compute the full WW−SS step signal for each legal encoding. With $z_f$ the complex, gain-normalised masked GLS projection from [the method](01_METHOD.md), use

$$
Z_{if}=z_f(X_i)-\mathbb E_{\mathcal C_i}[z_f(X)].
$$

This centres the observed projection against alternatives for **the same protein and codon inventory**. Include the observed assignment in its reference set. Use identical weights, coordinate origins, taper and trend on every encoding. Do not divide each example by its own tiny conditional SD. Scale the two components by a common training-only factor. Carry zero-variation examples as zero-information rows and report their fraction. Fix any exclusion for low opportunity before looking at phase or outcomes.

### Reference construction

* **Basic control.** Permute complete observed codons only among positions encoding the same amino acid within the crop. This preserves the amino-acid string, per-amino-acid codon counts, overall base composition and per-codon-position base counts. It need not preserve codon pairs, RNA motifs or local GC gradients.
* **Primary constrained control.** Predefine a finite catalogue of exonic splice enhancers and silencers, local GC bins and codon-pair summaries without consulting the outcome. Protect critical motif positions and reject assignments creating or erasing protected hits, including hits spanning crop edges. Match local composition and adjacency summaries. Freeze enough codons at both crop edges to enclose every context used by a movable position. No exterior base may affect the set of legal swaps, its weights or the residual sent to the predictor. Check longer-range constraints requiring exterior context only in a separate sensitivity analysis.
* **A tractable first sampler.** Pair disjoint occurrences of the same amino acid by a deterministic rule using amino-acid position alone. Separate movable positions far enough that their constraint neighbourhoods do not overlap. Freeze other codons. Enumerate legal orientations of each pair, conditioning on its unordered codon multiset and the invariant summaries. Where constraints factorise, average the independent swap states exactly for linear projections. Recompute every affected step, including across codon boundaries. For coupled constraints enumerate a small joint set or freeze the affected pairs. Verify against exhaustive enumeration on short crops.
* **Sensitivity.** Repeat with broader within-amino-acid permutations, a different predeclared pairing and extra controls for codon optimality, RNA structure and protein secondary structure. Keep a separate regulatory-motif perturbation panel. A result that needs unrestricted shuffling is compatible with splice regulation or codon context.

A fair swap is an explicit conditional exchangeability assumption. Conserved RNA structure, codon-pair preferences and positional selection can violate it. Check balance and swap predictability using independent coding regions, quantify mobility by gene, and retain a matched natural-sequence test with no recoding. If the constrained sampler has negligible variation or severe imbalance, the synonymous attribution is unidentified. A model fitted to the same sequences cannot certify its own null.

## 5. Fit one forecast and score it out of sample

Let $\omega_f=2\pi f$ and $j_k=r+k$. The same residual coefficient is propagated to every proposed bond.

$$
V_{if}(k)=Z_{if}\exp\{i\omega_f(j_k-c_i)\}.
$$

Fit a normalised circular modulation of a baseline location distribution $p_0$ on the 30 alternatives,

$$
p_f(k\mid i)=
\frac{p_0(k\mid i)\exp\{\beta_c\operatorname{Re}V_{if}(k)+
\beta_s\operatorname{Im}V_{if}(k)\}}
{\sum_{\ell=0}^{29}p_0(\ell\mid i)\exp\{\beta_c\operatorname{Re}V_{if}(\ell)+
\beta_s\operatorname{Im}V_{if}(\ell)\}}.
$$

Learn **one phase relationship across training genes**. Freeze both coefficients before scoring a test gene. No per-exon phase maximisation, confidence selection or best-frequency choice. This is a two-parameter prediction of a periodic modulation of bond location. It does not recover exact splice coordinates de novo.

A crop-level nuisance added equally to all logits cancels. Let nuisance features affect the distribution over offsets through training-only regularised interactions with offset contrasts or a directly fitted multiclass baseline. Check rank and common support. Use the same baseline and hyperparameter budget across frequencies.

| Comparator | Information available |
|---|---|
| Geometry | Training distribution of $k$ given $h$ and allowed sampling strata |
| Protein and usage | Geometry, ordered amino acids, codon inventory, amino-acid periodicity, degeneracy and expression strata |
| Strong nuisance $p_0$ | Above plus GC gradients, poly-A/T, dinucleotide and distinct 3-mer complexity, ESE/ESS scores, full-window link-additive controls and the twelve composition-cubic terms |
| Periodic addition | $p_0$ plus the two propagated synonymous components at exactly 1/10.3 |
| Flexible incumbent | Separate regularised free-position coding model on the same interior, without a joint saturated-plus-harmonic fit |

The cubic terms are powers 1–3 of GC fraction, G count, A count and distinct 3-mer count. Keep geometric prediction from the anonymous crop distinct from explanatory comparisons with additional nuisance metadata. Exclude target-containing splice scores, transcript identifiers, exterior sequence and exact endpoint coordinates from every model. Compare full-sequence, protein-expected and synonymous-residual projections separately. If the flexible fit already spans the proposed term, interpret predictive differences as model comparisons.

**Primary endpoint.** Average paired out-of-fold $\log p_{1/10.3}(k_i)-\log p_0(k_i)$ in nats per independent gene component, with a block-resampled lower confidence bound. Report bits per component too. Report held-out circular prediction error and calibration against actual outcome frequencies, along with the signed two-component coefficient and its joint uncertainty. A positive gain against a weak prior is insufficient.

### The hard spectral objection

Check 2, 3, 6 and 9 bp sentinels, the full 91-frequency competitor grid and the nearby 10.8 bp protein rival. Test the fixed target against the best off-band forecast, reselecting the best rival within every block resample. Compare generalisation with the flexible incumbent and the length-informed nuisance variant. Use the live quadrature at Nyquist.

There is also a coding-specific alias. On a lattice $t=t_0+3m$, frequencies $f$ and $f+1/3$ have identical complex samples up to a constant phase. The reflected alias $1/3-f$ is equally problematic for real signals. Add both admissible aliases of $1/10.3$ to the rival set. Tabulate the rank and coherence of the actual residual design after constraints. Recomputing neighbouring steps helps in some settings but cannot guarantee identification. Compare across degeneracy patterns and frame strata. If the surviving variation cannot discriminate these alternatives, report a coding association of unresolved frequency.

The projection alone does not settle the alias question. If two residual projections are proportional on the codon lattice, propagation to the 30 candidate bonds may still separate them because the candidates span all three phases. Conversely, restricting candidate offsets to one residue class modulo three could restore the degeneracy. Compare the two-column candidate matrices **after** subtracting each row's baseline-weighted mean over candidates. Inspect their singular values and the principal angles between target and rival column spaces. If the spaces coincide, no amount of replication identifies the frequency from this design.

A short crop also has little ability to separate nearby pitches. Estimate their distinguishability on the actual support **before** registering a specificity claim. Failure to discriminate 10.3 from 10.8 bp cannot be repaired by a small nominal p-value. An enriched periodic family may justify a new longer-tract study. It does not clear the specific nucleosome claim.

## 6. Try to break the result

| Real-material challenge | Valid analysis | Broken comparator that should fail |
|---|---|---|
| Coding composition | Matched real coding crops with sham interior bonds, preserving frame, neighbourhood and distance distribution | Treat arbitrary bases as exchangeable and ignore frame |
| Optimisation | Permute outcome assignments among comparable independent gene blocks, rerunning fitting and selection | Rotate each crop to maximise its own apparent agreement, then test the same agreement |
| Boundary leakage | Withhold the entire search interval and use constant input support | Supply exact length and opposite bond, or a mask ending at the target |
| Protein and regulation | Compare observed assignments with constrained synonymous alternatives, preserving protected motifs | Shuffle codons across amino acids or remove motif constraints on a motif-enriched panel |
| Physical specificity | Compare masked forecasts with independent dyads and matched off-structure locations | Count MNase cut-associated sequence as a dyad preference on a cleavage-bias panel |

Validate the real-sequence sham construction for known gradients. Keep recodings paired within a gene. When treating a legal assignment as pseudo-observed, regenerate its residual, nuisance features and every training-dependent step symmetrically. Use full-pipeline randomisation for selected comparisons and clustered uncertainty for the frozen out-of-fold contrast. Never count permutations as new biological units. A stress panel that the corresponding broken estimator passes is uninformative.

## 7. Decide what each result permits

1. **Feasibility.** Lock endpoint, opportunity, margins and split after the inventory. Compute block-based power at the adjusted familywise error rate. Derive attainable log gain from prespecified effect scenarios on actual eligible crops. Benchmark one small unit and clear the 20–40 replicate adversarial probe first. A short probe catches wiring failures and cannot certify error rates. Freeze the fold plan and select either a directional or an equivalence confirmation before any independent evaluation. The mirror donor test cannot rescue a failed primary.
2. **Sequence information.** Require a strictly positive lower bound on out-of-fold gain over the strong baseline, a positive advantage over the relevant incumbent, and a positive observed-versus-constrained-control contrast. Check natural nulls and held-out calibration. If this fails, do not start a broad organism sweep.
3. **Period specificity.** Require a positive simultaneous lower bound versus the strongest off-band, protein and alias competitors. Inspect the 10.0–10.6 bp region as a band. Do not claim precision to a tenth of a base from model-grid spacing.
4. **Physical bridge.** On independent permitted human chemical data, test whether the **same** synonymous component predicts physical dyad register beyond the protein expectation and assay bias. Use disjoint blocks for learning physical sign and evaluating it. Compare on-structure with distance-matched controls, and verify generalisation in another suitable chemical system only with its own permitted split. Raw single-end or uncorrected MNase maps cannot settle this. The exon task may pass while this step fails.
5. **Evolutionary follow-up.** Only if the physical bridge works, compare inferred ancestral and derived synonymous changes with independently measured mutation opportunity and rare-to-fixed directional changes. Current predictive information alone cannot distinguish positioning selection from mutational imprinting.

**Proposed equivalence decision.** Scale the two-component predictor using a common, training-only RMS magnitude. As a provisional practical margin use $\delta=\log(1.05)$ for the norm of the two coefficients, meaning a 5% odds multiplier for a one-unit difference along the most favourable direction. Translate this into an expected log-score improvement on the empirical support before freeze and justify or replace it scientifically. For equivalence use [Disk TOST](../../investigations/tree_of_life/pos_lab/inference_bounds.py) with the joint block covariance from a prespecified common estimating equation using cross-fitted nuisance predictions. Refit the entire estimation procedure in the block bootstrap. Require the allocated upper radius below $\delta$ and an independently powered upper bound on predictive gain below its registered margin. Do not infer absence from an insignificant coefficient, a weakly identified frequency or collapsed recoding support.

| Outcome | Defensible conclusion |
|---|---|
| Sequence, specificity and physical tests pass | Synonymous ordering predicts a physically relevant register in the eligible population. Selection remains open. |
| Sequence passes, specificity fails | Interior coding information predicts boundary position. The helical interpretation is unresolved. |
| Sequence and specificity pass, physical test fails | A sequence periodicity predicts the bond. Physical attribution is unsupported. |
| Adequate power and equivalence pass | This model excludes a useful average effect at the frozen scale in these exons. |
| Insufficient independent genes, recoding freedom, precision or assay sensitivity | Inconclusive. Identify the limiting measurement before redesign. |

## 8. Minimum proposed handoff

Start with the extractor contract, a leakage test, a small real-crop sampler and the baseline runner. No array model or new Rust engine is required. Preserve existing split restrictions, act on the exclusion guard first in every parser, log DEV iterations and use the repository's internal review and audit gates before confirmation. This document authorises no unsealing.

Future committed scripts should produce a cohort flow and effective-N ledger, per-fold predictions and null receipts, the simultaneous frequency comparison, and two Stipulation-S1 plots. The proposed filenames are `stipulation_s1_exon_boundary_register.png` for held-out boundary forecasts against matched controls and `stipulation_s1_exon_physical_register.png` for independent dyads against the sequence prediction and off-structure controls. These are planned artifacts. List both in the claims ledger and ask O.J.R. to inspect them before an alignment verdict.

**First go/no-go question.** After enforcing real protein, codon and regulatory constraints, is there enough independent synonymous variation to distinguish a 10.3 bp prediction from coding and protein aliases? Answer that before investing in a genome-wide latent dyad model.
