# How much rotational information survives a hidden landmark?

**Independent methods review and implementation brief for Neon** · Development data only · Proposed benchmark, no new empirical results

[Method](01_METHOD.md) · [Research directions](02_RESEARCH_DIRECTIONS.md) · [Exon pilot](03_SYNONYMOUS_EXON_PILOT.md) · [Execution plan](04_REVIEW_AND_EXECUTION_PLAN.md) · [Wave 1](05_WAVE1_BENCHMARK_REPORT.md) · [Power guide](06_CAPABILITIES_LIMITS_AND_POWER_GUIDE.md) · [Wave 2](07_WAVE2_RESULTS_REPORT.md)

## 1. Decision for Neon

**Keep the rotational predictor. Test it at the scale and with the missing bases of the intended biological query before using it to size a discovery study.** The most useful next experiment asks how well a fixed piece of visible DNA predicts the positions of independent chemical dyad observations near a concealed coordinate.

The existing evidence supports a statistical association between local sequence and the distribution of reported dyads in the assayed systems. It does not yet certify the rotational confidence of the particle covering a particular base, intrinsic affinity in the absence of cellular machinery, or an evolutionary mechanism. Defer absolute dyad calls, linker calls and a new comparative sweep.

**First work package**

1. Record the exact code and input receipts. Preserve the original results. Correct the C1 frequency-scan mismatch in a versioned output and add the parity test in §2.5. This correction can proceed independently of the benchmark.
2. Build the fixed-window physical prediction test in §§3–6. Start with one small allowed block per assay for indexing and timing. Then estimate eligibility, common support, spatial dependence and attainable power without inspecting the new contrasts.
3. Freeze the primary comparison, folds, controls, minimum useful effect and decision rules. Run the short adversarial probe, request a fresh code and data-integrity review, resolve failures and only then run the settled DEV benchmark.
4. Return the evidence package in §8. Update the [power guide](06_CAPABILITIES_LIMITS_AND_POWER_GUIDE.md) from measured, geometry-specific performance. Keep proposed design thresholds labelled as such until then.

This is a review of the current reports, saved outputs and implementation. It is neither an external audit ruling nor a rerun. The numbered findings below are local review items. Existing external steers and split restrictions remain in force.

## 2. Findings that change interpretation or implementation

### 2.1 A failed transport test leaves an important biological question open

The [Wave 1 transport code](../../investigations/latent_nucleosome/circular_queries.py#L300) rotates one tract's coefficient through a given distance and fits a real multiplier on other blocks. It measures the predictable, in-phase component of a second **sequence** coefficient. Its reported cross-product test and out-of-fold improvement in squared error are distinct statistics. Preserve both labels.

Let $Z_L$ and $Z_R$ be sequence projections at origins separated by $L$, $Y$ a measured dyad coordinate, $c$ the first origin and $\omega=2\pi/10.3$. The following quantities answer different questions.

$$
T_{XX}=\operatorname{Re}E[Z_L e^{i\omega L}\overline{Z_R}],
\qquad
T_{XY}=E[Z_L e^{i\omega(Y-c)}].
$$

A third endpoint replaces $Y$ by a junction or another biological decision. A tract can predict a physical register while the other tract carries very little information about it. Independent noise in the second tract depresses detectable sequence transport. An offset in quadrature can also escape the real projection. Conversely, two tracts can share a coding repeat without predicting a dyad.

The pitch-dispersion explanation in guide §1 is a hypothesis. For a constant pitch within each window with small Gaussian between-window variation, first-order expansion gives

$$
A(L)\simeq\exp\{-\tfrac12(2\pi L\sigma_P/P^2)^2\}.
$$

The guide's illustrative $P=10.3$, $\sigma_P=0.20$ and $L=73$ imply substantial retained amplitude under that model. This calculation alone cannot identify the cause of weak transport. Within-window pitch drift would require a different model. Likewise, removing a yeast signal with synonymous residualisation cannot identify protein secondary structure as its unique origin.

**Disposition.** Keep the negative result for the tested predictor, tracts and populations. Remove the universal distance ban from the biological interpretation. Retain a practical hold on one-sided extrapolation pending the direct physical test. An ancestral seam association, post-indel compensation and prediction of a concealed junction each need an endpoint-specific test. The [Pass 48 finding](../audit/AUDIT_LOG.md) similarly limits the translational negative to the evaluated model and attainable effects.

### 2.2 WW−SS has an exact additive representation

Encode A/T as $x=+1$ and G/C as $x=-1$. The [implemented lookup table](../../investigations/tree_of_life/pos_lab/masking_gls.py) on valid steps gives

$$
w_i=1_{\rm WW}-1_{\rm SS}=(x_i+x_{i+1})/2.
$$

Thus the step channel is a centred two-base average. Its ideal unwindowed amplitude response is $|\cos(\pi f)|$. For finite masked fits compute the exact step values before projection. Merely multiplying a tapered base projection by the ideal response need not reproduce it.

This identity gives us a powerful positive software control. Require the step channel and its additive reconstruction to agree on every valid position, masked projection, score and prediction. A difference is evidence of a wiring error. The current [12-feature baseline](../../investigations/latent_nucleosome/field_projector.py#L399) controls broad composition and context. It is not an unrestricted position-specific additive model. Predictive gain above it supports spatially arranged sequence information. It cannot by itself establish a dinucleotide interaction.

For a genuinely new pairwise test, project a prespecified 16-state step template onto an intercept plus left- and right-base indicators under **training-only** step frequencies. Retain the residual, check orthogonality on training support and RC symmetry, and freeze it for prediction. On full support the interaction space has at most nine dimensions before symmetry constraints. A zero residual for WW−SS is expected. Test a nonzero residual against the full link-additive plus composition-cubic model and an equally tuned flexible incumbent. Keep this extension secondary.

### 2.3 Wave 2 A now warrants an additional comparison and a null investigation

[Wave 2 §2](07_WAVE2_RESULTS_REPORT.md) is now available. It reports out-of-fold improvement when the observed synonymous residual is added to the constrained sequence component in both strict-CDS panels. That is a worthwhile predictive result. Three questions remain.

**Does the decomposition improve upon the intact sequence?** The [decomposition](../../investigations/latent_nucleosome/wave2_staging_and_decomp.py#L405) satisfies $Z=Z_{\rm constraint}+Z_{\rm syn}$ by construction. In the [joint score](../../investigations/latent_nucleosome/run_wave2_arm_a_synonymous.py#L82), imposing $\beta_{\rm constraint}=\beta_{\rm syn}$ recovers the ordinary intact-sequence model with the same rectifier. Add this equal-coefficient fit to every fold. Compare constrained-only, intact sequence and free two-component fits on identical CDS supports, nuisance fits and kernels. The existing coefficient-difference statistic is relevant. It does not supply the missing paired out-of-fold comparison. If the free fit only beats constrained-only, report recovery of predictive information lost during recoding.

**What is actually preserved?** The [S3 sampler](../../investigations/latent_nucleosome/wave2_staging_and_decomp.py#L250) uses shifted bins of half-sequence GC, CpG counts and counts of purine-rich six-mers. These bins permit changes within bins. A count of purine-rich six-mers cannot enforce the identities or positions of known ESE/ESS motifs. Describe S3 as a particular proxy-constrained ensemble. Retain the protein and codon inventory checks. For a splice-regulatory claim add an explicit motif-preserving sensitivity analysis and report how much variation remains. Outside recoded intervals the constrained sequence includes unchanged DNA. The term labelled “protein” is therefore a reference sequence expectation, not a pure protein effect.

**Why is the yeast S3 pseudo-observation predictive?** The yeast strict-CDS S3 pseudo-null in §2 has positive out-of-fold gain and rejects the joint zero test. Its smaller size relative to the real signal cannot certify calibration. A single null draw cannot estimate the false-positive rate. Finite mixing is plausible but unproven.

* On short real CDSs enumerate reachable assignments and compare the sampled centre and residual with the exact conditional expectation. For the simple within-amino-acid ensemble, compute the WW−SS expectation analytically from the marginal codon-position frequencies using §2.2.
* Vary starting assignment, chain length and draws separately, stratifying by CDS length. Track effective sample sizes of the **projected** coordinates, between-chain disagreement, mobile positions and disconnected swap components. Acceptance alone does not measure mixing.
* Use independent chains for the estimated mean and pseudo-observations. Check whether sharing a noisy estimated mean between the two regressors induces opposite errors. Repeat with an independent reference estimate for each component and with a recomputed pseudo-observation pipeline. Inspect the [current null substitution](../../investigations/latent_nucleosome/run_wave2_arm_a_synonymous.py#L52), which retains the original baseline features. Distinguish tests conditional on a fixed baseline from a full recoding null.
* Reconcile variance definitions. The [Wave 2 diagnostic](../../investigations/latent_nucleosome/wave2_staging_and_decomp.py#L437) is a ratio of summed squared projected magnitudes on coding centres. The guide also uses a fraction relative to the unconstrained synonymous residual. Record numerator, denominator, weighting, support and centring for each. Never multiply by the synonymous share twice.

Do not use an unresolved recoding null to calibrate synonymous discovery. This need not delay an independent benchmark of the raw physical predictor.

### 2.4 Wave 2 B supports an expression-stratified association

The [paired state comparison](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L210) controls locus identity. The high-expression groups show a larger reduction in forecast performance in the reported mitotic samples. The full set of tiers is not strictly monotone. High-expression exon tiles overlap the high-expression gene group. They cannot count as independent replication. The [tier construction](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L68) deliberately enriches high-expression tiles for exon overlap. Standardise that mix across tiers or reweight to a declared target population.

Use the same tiles, callable positions and depth-matched replicates. Report assay-specific blur and origin sensitivity by state. Separate a per-dyad change, an equal-tile change and a change in fitted coupling. Fit a predeclared state-by-expression interaction with uncertainty paired across loci and with biological replicate contrasts visible. Thousands of genomic blocks cannot create independent cell-state replicates. Refit across a distribution of matched shifts and directly compare the observed interaction with that distribution. A nonsignificant single shifted control is insufficient. Avoid causal attribution to transcription, condensation or intrinsic affinity without a discriminating perturbation or a matched histone-only bridge. Absence of interphase erosion needs a prespecified equivalence test.

### 2.5 Wave 2 C1 needs a like-for-like spectrum

**Correct before reusing the figure or quoting its spectral peak as sham-subtracted.** In [the fixed test and scan](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L320), the fixed statistic uses the sham-subtracted vector. The scan reconstructs only the observed, callable-support-adjusted vector from counts and masks. The [legend](../../investigations/latent_nucleosome/plot_wave2_stipulation_s1.py#L273) describes both as sham-subtracted. The plotted null line is a summary of fixed-frequency shifts, not a frequency-specific null envelope.

For every period compute each exon's count-normalised phasor minus its callable-support phasor. Compute the same quantity on each matched sham, average the sham **vectors** within exon, subtract, then aggregate exons and take the modulus last. Store the exact target frequency explicitly in addition to the regular grid. With the original sample, offsets and weights, the fixed path and scan must agree in **both quadratures** to numerical tolerance. Reuse the same sham IDs across frequencies and resample linked blocks together. Save separate raw, support-adjusted and sham-subtracted curves, with a simultaneous rival comparison. Match sham coding environment, frame, composition, depth and support in an additional sensitivity rather than relying solely on distal noncoding shams.

The [current offsets](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L447) count inward from the first or last exonic base. Document the half-base conversion to distance from the splice bond and the orientation reversal at the donor before comparing signed phases. Preserve the original convention for the parity test. A shift of origin rotates the vector even when its magnitude is unchanged.

The inverse Gaussian transform of a resultant is an **equivalent attenuation scale**. Even a simple mixture gives $|C|=\pi_{\rm locked}\rho_{\rm intrinsic}\exp(-\omega^2\sigma^2/2)$ before considering subtraction and phase heterogeneity. The locked fraction, intrinsic concentration and positional jitter cannot all be recovered from one modulus. Remove a literal barrier-jitter interpretation. The donor equivalence finding is limited to the tested aggregate vector, margin and sampling rule. It does not imply equivalence of donor choice effects.

### 2.6 Wave 2 C2 does not yet close the choice question

The all-decoy confidence radii in [Wave 2 §4](07_WAVE2_RESULTS_REPORT.md) exceed $\log(1.05)$ for both ends. The fitted models show no convincing improvement. Meaningful effects at the stated margin remain unresolved. The broken donor analysis responds strongly, while the analogous acceptor stress does not establish the intended failure. Add a sensitive acceptor-specific control.

Several implementation differences matter for transport to new questions.

* The [cohort loader](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L46) filters a MANE annotation with positive gene-level counts. That alone does not measure junction use or constitutive PSI. Call these annotated exons in expressed genes. Require independent junction evidence before making a splice-choice claim.
* The [candidate builder](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py#L476) finds nearby motifs around the known winner. The high-leverage subset uses winner-relative separations. A real risk set should be reconstructible with the outcome hidden. Enumerate groups by fixed bins or motif graph rules before revealing use, keep every competitor and define pair geometry symmetrically. Never let a broken oracle's validity mask select the clean cohort.
* The decoy run allows 72 valid bonds rather than the guide's 96. Its nine-base local holes do not cover an entire acceptor tract. Report actual supports and repeat on exact protected unions, including auxiliary sequence used by the nuisance model. State explicitly which motif information remains deliberately visible to that model.
* [Common-hole projection](../../investigations/latent_nucleosome/circular_queries.py#L168) shares the protected bases but reads separately centred coefficients. Moving a window changes evidence and taper weights. The guide's exact lever arm applies to one fixed distribution queried at different offsets. The current distant control also rotates one donor coefficient across a set. It should instead repeat the same moving-window estimator on matched donor material when testing that estimator.

## 3. The scale mismatch to resolve

[Wave 1 concentration bins](../../investigations/latent_nucleosome/conditional_fit.py#L410) summarise changes in the predicted distribution of **reported positions across a tile**. A 512 bp interval may contain multiple particles. Two sharp but opposed registers can cancel. Several modest preferences sharing a phase can reinforce one another. Neither observation determines the confidence of a local prediction at a hidden landmark.

For a fixed distribution on $D$, baseline $p_B$ and strand $s$, define

$$
\Delta R(j)=\sum_{d\in D}(p(d)-p_B(d))e^{i\omega s(j-d)}.
$$

Then $\Delta R(j+\Delta)=e^{i\omega s\Delta}\Delta R(j)$ and **the magnitude is constant for every query in the same distribution**. The exact pairwise lever arm is $2|\sin(\omega\Delta/2)|$. It cannot also provide position-specific confidence within that distribution. To estimate local confidence, define a new neighbourhood per independent query or set, calibrate on that scale, and keep it fixed within a choice set.

The next benchmark should estimate three things separately.

1. How much physical prediction remains after a landmark is hidden?
2. How far can a visible tract predict **measured** local dyad register, even when it cannot predict another sequence tract?
3. Do local confidence estimates predict the size of observed effects on new blocks under the same masks?

## 4. Masked local physical prediction benchmark

### 4.1 Freeze the population and outcome

**Proposed primary.** In allowed human interphase distal noncoding DNA, does the 10.3 bp coordinate from the fixed 147 bp crop with the central 12 bp radius protected improve prediction of local chemical dyad positions beyond matched nuisance and envelope controls? Use this single geometry as the first decision. Report budding yeast as a separately fitted calibration and transfer panel. Follow with human coding regions and the exact exon geometry. These are proposed choices to settle before measuring effects.

* Reuse guarded, staged human hg38 GSE296340 H4S47C interphase and budding yeast sacCer3 GSE97290 H3Q85C data. Use the [Wave 1 staging receipt](../../results/latent_nucleosome/wave1_staging_receipt.json) and the live positive allow-lists. Apply the registered human export correction once. Verify assembly, strand, replicate identity, count units, fragment-centre parity and dyad symmetry on each assay. Keep mitosis outside primary calibration.
* Use a sequence-independent grid of query centres $c$ fixed by contig and a recorded seed. Start at 512 bp stride with an offset independent of read depth and annotation. Do not centre on observed peaks. Require room for the largest requested context and the assay halo. A second grid origin is a sensitivity, with overlapping loci linked.
* For each grid point take integer base-centred offsets $y=-20,\ldots,20$ as the primary observed interval. This gives several turns of support close to the hidden coordinate. Record all reported dyads there, conditional on local count. No dyad means no conditional score. Report the empty fraction, without forcing a uniform observation or silently dropping it from the cohort ledger. Check narrower and wider intervals separately. This endpoint cannot identify occupancy or a unique particle.
* Determine eligibility using mappability, repeats, sequence validity, assay support and geometry before using outcomes. Use unique k50 mappability and repeat-matched controls for background comparisons. Keep different strata and assays separate. Annotate strict CDS using the outcome interval's membership, and distinguish it from a tile that merely intersects an exon. Record the fraction of the evidence crop in CDS. For sparse coding loci, use a separate annotation-defined, outcome-blind sampling frame and declare its narrower population.
* For each planned paired contrast take the intersection of eligible loci and observed positions. Freeze it across its arms, including the full comparator. Report attrition and an arm-specific availability analysis. Do not make an exceptional one-sided diagnostic determine the primary cohort. No arm may select sites using measured phase, posterior concentration, performance, a winning splice site or a test-fold coverage peak.

### 4.2 Define the input geometries exactly

Use genomic base centres $c-73,\ldots,c+73$ and step midpoints $t-c=-72.5,\ldots,72.5$. Use the Wave 1 DPSS taper with $NW=1$, the same trend convention and the existing phase sign. Freeze the actual taper vector and scaling. For a central hole of integer radius $m>0$, hide base centres $|b-c|<m$. Dropping every incident step removes exactly $2m$ steps before any further masking. For $m=0$ hide none. In a half-open base API the central interval is $[c-m+1,c+m)$ for positive $m$. Keep natural gaps separate in the receipt.

| Arm | Visible evidence | What it tests |
|---|---|---|
| Full | All valid steps in the crop | Local reference on the identical population |
| H5, H10, **H12**, H15, H20, H25 | Apply the central rule with the named $m$ | Empirical information loss through the guide's nominal floor |
| L12 and R12 | Only one of H12's two flanks at a time | Whether either side predicts physical register by itself |
| Joint12 | Fit L12 and R12 separately, transport to $c$, combine with weights learnt only on training blocks | Whether two weak estimates complement one another |
| Remote L and R | A fixed 48-base tract on one side with midpoint nearest to 60, 73 or 90 bp from $c$ | Direct comparison with the earlier sequence-transport experiment |
| Exon replay | The original 93-base interior in [the pilot](03_SYNONYMOUS_EXON_PILOT.md), with one fixed candidate bin and no exposed junction | Whether the intended information restriction predicts independent local dyads |
| Real holes | Union of all protected bases for each outcome-blind candidate set | Whether symmetric artificial holes predicted the actual cost of protection |

H12 already pools the two flanks in one fit. Concatenating them in the same coordinates is not a new experiment. Joint12 instead allows separate estimates and a training-only combination. Keep their true genomic separation. Never join flanks end to end or interpolate across the hole. At 48 bases the midpoint lies on a half-base. Use the exact signed displacement, for example mirrored ±73.5 bp, rather than silently rounding it. Report how much of the evidence can overlap a 147 bp footprint for each possible $d$. A successful remote arm may be reading part of that same particle.

**Support exception for diagnostics.** A single H12 flank has only 61 steps before further masking. A 48-base tract has 47. Neither can clear the production 96-bond floor. Implement a separate, explicitly labelled short-tract evaluator with dense WLS parity, valid fraction, leverage, Schur conditioning and gain checks. Proposed starting limits are at least 80% of that arm's nominal steps, at least 15 retained and condition number at most 10. Use a tract-length taper for remote windows. Compare mirrored one-sided fits under identical weighting. Check the actual singular values before freeze. If the default centred taper makes the diagnostic ill-conditioned, report that failure. Never silently lower the production guard.

At H25, 96 steps remain even on perfect sequence. One more invalid step can change eligibility. Compute the count, retained taper mass and noise gain on the **actual** retained positions. None is itself a physical information ratio.

### 4.3 Fit two forecast families

**F, fixed evidence, primary.** Fit one complex coefficient $z_{icm}$ per locus and geometry using only visible sequence. If $d$ is a candidate physical centre in genomic coordinates, the register score in the canonical gauge is

$$
r_{im}(d)=-\operatorname{Re}\{z_{icm}e^{i\omega(d-c)}\}.
$$

Check the sign against a dense projection translated to the same origin with unchanged weights. Estimate one signed coupling on training loci, with the preferred direction frozen independently. Never rotate individual loci to their observed dyad. Use an oriented two-component sensitivity only when an external orientation exists. The fixed-origin amplitude is constant within the locus, so an additive term in $|z_{icm}|^2$ or $-\log I_0(\beta |z_{icm}|)$ alone cancels under conditional normalisation. Record this identity in a test. A varying envelope needs separate, position-dependent features.

**M, moving evidence, secondary.** For each $d$ use the [existing projector](../../investigations/latent_nucleosome/field_projector.py#L338) on its own centred window. The protected bases stay at the **same genomic coordinates** for every $d$, including halo centres. Recompute every dependent feature. Fit B, B plus the position-dependent envelope, and the rectified register. Include a nested version with the same free envelope in the null and alternative. The [current B_env and R_pure](../../investigations/latent_nucleosome/conditional_fit.py#L205) are separate models. The Bessel correction removes a particular idealised phase average. It does not guarantee that real occupancy gradients, masks or assay effects vanish.

Moving crops can see additional distal DNA. Run a sensitivity clipping their union to F's visible domain and report its support failures. Compare F and M on identical outcome positions. Do not credit a difference to tapering when the available sequence also changed.

**Baselines and leakage.** Recreate the original B features for continuity. Add support-only, GC-step, local complexity, poly-A/T and coarse position effects. Compute every sequence feature, including flanking GC and motif summaries, with the same hidden bases excluded. Candidate-varying features must not reach into a hidden side in a one-sided arm. A locus-only constant cancels, so use training-fitted interactions with prespecified offset contrasts where needed. Include the full link-additive and cubic composition controls for interaction claims. Compare a separately regularised positional model on the identical visible domain. Check design rank and report when it spans the harmonic. An improvement over coarse composition and an improvement over a strong positional model are separate decisions.

For F, one useful rival is the visible sequence's position-specific additive W/S fit evaluated at each candidate-relative offset. For M, include the exact additive reconstruction as a parity check. Use the same tuning budget for all models. Keep an explicit distinction between sequence features allowed for forecasting and assay nuisance estimates used only for observation correction.

### 4.4 Use the same physical observation model in training and scoring

Let $Y_i$ be the fixed callable observed interval and $D_i$ its extension by the entire non-negligible response halo. Let $K_a(y\mid d)$ describe the reported coordinate given a centre under assay $a$, and $e_i(d)$ the independently defined exposure. Define

$$
q_{im}(y)=
\frac{\sum_{d\in D_i}K_a(y\mid d)e_i(d)\exp\{s_{B,im}(d)+\beta_m r_{im}(d)\}}
{\sum_{v\in Y_i}\sum_{d\in D_i}K_a(v\mid d)e_i(d)\exp\{s_{B,im}(d)+\beta_m r_{im}(d)\}} .
$$

This expression is for F. M replaces the log intensity with its own score. Use the same response in fitting, reload, cross-validation and transfer. Normalise after modelling edge loss. Keep physical exposure and observed callability fixed across compared models. A sequence hole removes predictor evidence. It must **not** automatically erase reported dyads in the hole. Reject an unsupported locus symmetrically. Never award a forecast by shrinking its outcome space.

Use the runner's recorded kernel as the reference and separately test plausible assay-specific widths and ±1 bp export errors. Reconcile the guide's effective widths with the [actual fit settings](../../investigations/latent_nucleosome/run_wave1_benchmarks.py#L389) before inferring physical effect sizes. Apply blur once. If a statistic already lives on the observed scale, a second absolute attenuation factor double-counts it. A systematic origin error rotates the vector. Random independent jitter attenuates it.

**Check direct assay leakage.** The H12 hole hides the query centre, but the 41-position outcome interval extends beyond the hole. A sequence preference of the assay at a reported position could therefore help prediction. Repeat the full versus H12 comparison with the same central 21 reported positions in both arms, then run a separate challenge hiding the union of relevant cleavage contexts for all outcomes and response-halo positions. Derive the offsets from independent chemistry-specific controls. The latter mask may have too little support for the production projector. Report that limitation explicitly. Where no independent bias control exists, retain the label “prediction of reported chemical positions”.

**Two readouts.** First quantify a frozen full-fit model applied under masks, keeping the full-model feature scaling. Then measure recoverable performance with nuisance and coupling refitted under each mask inside training folds. The latter is the proposed primary. Report both, with a matched baseline for each. Test target-fitted nuisance plus source rotation separately from a fully frozen transfer.

## 5. What to measure and what would count as success

### 5.1 Primary estimand

For counts $n_i(y)$ and total $n_i>0$, compute an out-of-fold paired gain

$$
g_{im}=\sum_{y\in Y_i}\frac{n_i(y)}{n_i}
\log\frac{q_{im}(y)}{q_{B,im}(y)}.
$$

Average eligible loci within each independent block, then average blocks equally to obtain $G_m$. Retain a count-weighted companion result. Freeze how linked components spanning blocks are weighted. The primary test is the lower confidence bound of $G_{12}$ against the strongest prespecified nuisance comparator on the paired F cohort. Report the incremental contrast against the separately tuned flexible incumbent as well. Never select the weakest denominator after scoring.

Compute the paired loss $G_0-G_m$ and retention $G_m/G_0$ with the same loci resampled jointly. Suppress the ratio if the full-model denominator is weak or crosses zero. Matched baselines can change with the mask. Also report the paired difference of **absolute** model log scores and the corresponding baseline change. A gain can rise simply because masking damaged the baseline more.

**Physical register check.** Compute forecast and observed first moments from $q_{im}$ and $n_i(y)/n_i$ on the same $Y_i$. Subtract the baseline moment from both, using the same negative-exponent convention as §3. Compare the observed projection along the predicted direction, the orthogonal component and the squared complex prediction error against the baseline. Use continuous calibration slopes and training-defined concentration bins. Preserve near-zero predictions without forcing a direction. Report the second moment to identify possible cancellation. Compare to distance-matched off-structure coordinates, and distinguish even from odd components.

For the one-sided test, score a second endpoint on the same loci. Use the original disjoint-tract statistic to predict the opposite sequence tract from the same visible tract, with physical predictions kept independent of that second tract. Estimate both endpoints in the same outer folds and resample them jointly. A positive physical score with weak sequence transport is the critical counterexample to the blanket horizon rule. Do not compare p-values or subtract scores measured in different units.

Require independent replicate agreement in direction, adequate precision and a positive out-of-fold log gain before attributing local predictive value. A gain driven only by broad occupancy, with no register improvement, fails the rotational interpretation. For a claim specific to 10.3 bp, include nearby pitch, both sidebands, gaps and coding sentinels from the [choice projector specification](../choice_lab/tol_choice_projector_spec.md), plus 10.8 bp and coding aliases where relevant. Re-select the best rival within each block resample. The Wave 1 local period sweep is a different grid. If neighbouring pitches cannot be distinguished, report a band-level result.

### 5.2 Practical calibration and power

Before fitting the new contrasts, define the smallest useful effect from the named downstream application. Record the anticipated choice-set distribution, minimum odds contrast, callable effective population and error budget. Compare its required information with estimates from separate calibration blocks. If no application margin can be justified yet, the experiment can measure predictive utility and uncertainty, but cannot certify deployment or a useful negative.

For expected localisation gain use the scenario-specific $D_{\rm KL}(q_*\|q_B)$ after the observation model on the real support. For a downstream choice set with candidate rows $X_i$, fitted baseline probabilities $p_i$ and one selected site, start from

$$
W_i=\operatorname{diag}(p_i)-p_i p_i^\top,\qquad
I=\sum_i X_i^\top W_i X_i .
$$

Project out the nuisance columns with the information Schur complement. For multiple selections use the exact conditional subset covariance. Use the actual measured candidate vectors and a common training-only scale. Check eigenvalues, effective rank and the weak direction, then estimate uncertainty and power with the linked biological units. Balanced binary probabilities, random phase and a fixed common posterior are special cases. A 5% odds multiplier per standardised projection is different from a 5% odds difference between the two actual alternatives.

Treat the guide's equations as planning approximations conditional on their assumptions.

* The Gaussian first-harmonic attenuation is exact for independent additive Gaussian shift. Its square approximates information attenuation in a suitable weak-signal regime. It is not a universal multiplier for nonlinear likelihoods, alternative kernels or selected peak lists.
* Estimate RMS and variance from individual local forecasts with declared weights. The RMS of quintile means omits within-bin variance. Measure the masked distribution anew. A forecast dose response alone cannot exclude a concentration-dependent sequence bias.
* Re-estimate effective depth from replicate heterogeneity and block covariance. For paired state effects include the covariance term in the variance of the difference. Do not assume fixed independent dyads per locus or a universal saturation constant.
* Simulate neither the sequence null nor its calibration from the fitted harmonic. For prospective sensitivity, apply explicitly labelled effect scenarios to the actual design and resample real block residuals. Verify false positives separately on real negative panels. For equivalence, use the actual covariance, a fixed margin, an allocated upper radius and the expected true-effect range. Isotropic zero-effect constants are planning cases.

## 6. Tests to run before trusting a result

**Independence and scope.** Use the live split manifest and positive DEV allow-lists as the first operation in every parser loop. No held-out access, repartitioning of exposed material or modification of the frozen WEFT foundation. Group overlapping crops, paralogues, near-identical sequence, orthologues, linked exons and all replicates of a locus. Use buffered outer folds with an initial 100 kb embargo, extended for measured dependence, and inner folds for tuning. Verify zero shared support or linked components across training and evaluation. Measure ACF from 40–5,000 bp and beyond if needed. Report raw loci, callable opportunities, blocks, effective units, independent biological groups and post-filter uncertainty for every arm.

The yeast panel is a physical calibration resource. It cannot clear the discovery floor by counting reads or tiles. Apply the 5,000-effective-DEV-unit floor and 80% power requirement to each proposed discovery arm unless explicitly waived by O.J.R. Restrict biological generalisation when there are fewer than 20 independent groups. Cross-validation on exposed data remains development evidence. Predeclare one primary test, allocate familywise error for any additional claims, and retain all other contrasts as diagnostics. Bootstrap whole linked components, preserving paired geometry and replicates. Check the uncertainty from refitting the model, not just test-fold observations conditional on one fit.

### Deterministic contracts

* Verify all 16 WW−SS entries, exact additive parity, fractional origins, reflected coefficients, tiled versus unchunked output, dense versus accelerated WLS, taper placement and step counts at every mask radius.
* With cohort eligibility frozen, replace **all hidden sequence** by an alternative valid string. Every masked feature, nuisance transform, scale, fit input and prediction must remain unchanged. Repeat for each excluded side. Conversely a visible high-leverage change must move a suitable projection.
* With a candidate set frozen, permute its order and change the stored winner. Input evidence and availability must remain identical up to row order. Regenerate groups without winner labels. Verify the exact lever-arm identity for a shared distribution and measure its departure for moving projections.
* Check probability conservation, finite gradients, response halo padding, refusal on zero support and fit/reload parity. Confirm identical observed counts and offsets across all paired forecasts. Record any exclusion by reason.
* For W2-C1, require agreement of direct and scanned estimates using identical sham draws at the target frequency. Use one dataset with a demonstrably nonzero sham vector so a missing subtraction cannot pass.

### Real-genome challenges

| Challenge | Required valid comparison | Deliberately broken analysis and expected failure |
|---|---|---|
| Feature leakage | Paired masked forecasts on identical observed material | Leave hidden bases visible to one nuisance feature. Hidden-base replacement must detect the change. |
| Optimising noise | Disjoint development blocks with a frozen phase and all eligible loci | Pick phase using the evaluation dyads, then score them again. The real null must expose spurious gain. |
| Local sequence structure | Repeated distant matched reassignments preserving assay, support, GC, gene context, frame, coverage and mask geometry | Reinsert the true pair or share physical observations across folds. The pairing or leakage detector must fail. |
| Orientation and assay | Independent replicates and known-coordinate chemical controls | Deliberate one-base export error must rotate phase or fail the symmetry check. Test a cut-sensitive control with and without the relevant cut sequence. |
| Coding specificity | Frame-matched real tracts and the constrained recoding panel | Break amino-acid matching or leave splice tracts exposed. Demonstrate sensitivity on an affected stress panel. |
| Shared posterior versus moving crop | Same risk sets with the estimator reproduced in the negative control | Substitute a phase-rotated copy for a moving-window control. Compare the resulting support, amplitude and covariance to detect mismatch. |

The first three deterministic checks can use constructed fixtures. Calibration claims require real genomic material. For every panel require both an acceptable valid analysis and an observed failure of the intended broken comparator. A single shifted null or one broken oracle on a different endpoint cannot certify familywise error. Predefine the error tolerance, Monte Carlo precision and action for an inconclusive stress panel.

## 7. Decision rules and order of work

| Finding | Decision |
|---|---|
| Full local predictor fails despite reliable assay and adequate precision | Stop downstream deployment. Investigate conditioning interval, support, chemistry and baseline before changing pitch. |
| Full works, H12 loses useful precision or predictive value | Restrict application to validated narrower masks. If H12 is underpowered, label it unresolved. |
| H12 predicts register above nuisance, but the flexible incumbent performs as well | Report a compact predictive description. Do not claim unique information or clear a discovery gate requiring incremental gain. |
| One-sided physical prediction works while sequence transport fails | Reopen only the measured side, distance, support and biological context. Test the hidden landmark independently. |
| Joint flanks work while either side alone is unresolved | Prioritise symmetric candidate competition. Do not infer an interaction from two individually weak estimates. |
| Physical gain survives, but confidence calibration fails | Use aggregate prediction only. Defer confidence quintiles and dose-response power projections. |
| Local calibration and actual candidate information pass | Register a separate DEV site-choice study with its own nulls, strong incumbents, power and held-out policy. |
| The two-component effect is below margin with adequate power and predictive gain also bounded | Exclude the prespecified effect for the tested geometry and population. Leave untested estimators and mechanisms open. |

**Implementation sequence.** Reuse the current guard, coordinate, projection and assay code through small new adapters. Keep sample construction, masks, scoring, resampling and reporting separable. Preserve the older runners as reproducible references. Commit the runner and frozen specification before outcome analysis. Log iterations in the lab notebook. For substantial code obtain the charter's fresh internal review of guards, coordinates, conditioning sets, baseline leakage and rerun dependencies.

Time a single unit locally first. Build a real-data runner skeleton, design audit and adversarial probe of 20–40 replicates under two minutes before production sweeps of 100 or more. Include sparse counts, uneven strata, overlapping tracts, finite-support edges, response misspecification and propensity imbalance. A short probe tests wiring. It cannot establish nominal familywise error. Estimate resources before scaling, observe the local ceiling and recommend Spot if projected heavy work exceeds 20–30 minutes. No paid run or unsealing is authorised by this brief.

## 8. Claims-to-artifacts ledger and return package

**Existing evidence.** O.J.R., please inspect each Stipulation-S1 plot below before closing any associated alignment verdict. For the last row, examine panel e against the separate fixed-frequency and sweep implementations. These links identify prior work, not new validation.

| Review item | Source evidence | Stipulation-S1 plot for O.J.R. |
|---|---|---|
| Sequence transport and horizon | [Wave 1 §4](05_WAVE1_BENCHMARK_REPORT.md) · [Transport JSON](../../results/latent_nucleosome/wave1_disjoint_transport.json) | [results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png](../../results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png) |
| Yeast physical prediction | [Wave 1 §5.2](05_WAVE1_BENCHMARK_REPORT.md) · [Field JSON](../../results/latent_nucleosome/wave1_physical_field_benchmark.json) | [results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png](../../results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png) |
| Human physical prediction | [Wave 1 §5.3](05_WAVE1_BENCHMARK_REPORT.md) · [Oracle JSON](../../results/latent_nucleosome/wave1_oracles_and_adversarial.json) | [results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png](../../results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png) |
| Synonymous decomposition | [Wave 2 §2](07_WAVE2_RESULTS_REPORT.md) · [Arm A JSON](../../results/latent_nucleosome/wave2_arm_a_synonymous_decomposition.json) | [results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png) |
| Paired states, splice scan and choice | [Wave 2 §§3–4](07_WAVE2_RESULTS_REPORT.md) · [Arm B JSON](../../results/latent_nucleosome/wave2_arm_b_mitotic_override.json) · [Arm C JSON](../../results/latent_nucleosome/wave2_arm_c_splice_locking_gate.json) | [results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png) |

**Proposed outputs, not yet created.** Put the machine-readable record in `results/latent_nucleosome/masked_local/`. The return package should include the frozen input and split hashes, code revision, exact command, seeds, exclusions, fold and linkage receipts, de-identified out-of-fold predictions, paired gain and calibration tables, error and power checks, all broken-oracle outcomes, run times and a short decision per deployment geometry. Write every numerical claim, table and diagnostic from committed regenerating scripts. Preserve failed arms. Do not copy empirical numbers into the guide by hand.

O.J.R., please inspect both planned comparisons when rendered.

* `results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png` — Stipulation-S1 plot comparing full and masked physical forecasts with measured chemical outcomes, nuisance forecasts and matched real controls.
* `results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png` — Stipulation-S1 plot comparing local concentration calibration and one-sided physical prediction with the sequence-only transport reference, by organism and geometry.

Follow [AGENTS.md §2 Rule 11](../../AGENTS.md) and [the shared style implementation](../../scripts/figstyle_phase.py) from the first render. Each Stipulation-S1 plot needs an explanatory legend inside the exported canvas below the panels, a plain-English overview, panel explanations at axis-label size and all numbers drawn programmatically from the committed JSONs. Update the claims ledger with explicit repository-relative paths and request O.J.R.'s inspection in every alignment handoff.

### Copy-paste brief for Neon

> Read this review alongside 05, 06 and 07. Work only on authorised DEV or exposed calibration material.
>
> First prove hidden-base invariance and fix the C1 fixed-frequency versus scan discrepancy in a versioned output.
>
> Build the fixed-evidence H12 versus full chemical-dyad benchmark with paired support and the one-sided controls.
>
> Freeze the design after eligibility, information, null and compute checks. Run the short adversarial probe and fresh code review before scaling.
>
> Return measured prediction loss, calibration and power by geometry, the unresolved Wave 2 controls, and a decision on which biological questions are ready.
