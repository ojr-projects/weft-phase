# Latent nucleosome coordinates from sequence

**Method proposal** · [Five biological questions](02_RESEARCH_DIRECTIONS.md) · [First study](03_SYNONYMOUS_EXON_PILOT.md)

Can DNA alone tell us which face of a helix is favoured, which turn contains a nucleosome centre, and how uncertain both answers are? The useful product is a field of predictions that another investigator can query at previously unseen coordinates. A convincing alignment after recentering the input sequences is insufficient evidence.

The first deliverable is a **local rotational forecast**. Absolute positioning, occupancy and arrays each require a separate validation. No new estimator or empirical result is claimed here.

## 1. Decide what the coordinates mean

Imagine two equally likely centres a turn apart. They imply nearly the same face and different dyads. Now put them half a turn apart. Their first circular moments almost cancel even though both locations are sharply specified. A single best centre and a single average phase both discard information we need.

| Output | Meaning | Evidence needed to name it |
|---|---|---|
| Complex sequence coefficient | Strength and phase of a local periodic sequence pattern | Reproducible projection, calibrated noise and a common sign convention |
| Rotational forecast | Distribution of physical dyad register modulo a turn, conditional on sampling a dyad locally | Out-of-block prediction of independent physical registers |
| Translational forecast | Distribution over candidate centre coordinates within a declared interval | Resolving the correct turn beyond same-face alternatives |
| Occupancy or array forecast | Probability of coverage, gaps and joint configurations of several particles | Independent count or occupancy calibration and joint spacing evidence |

An *in vivo* fit predicts the distribution detectable in that cellular context. A histone-only fit targets intrinsic preference under that reconstitution. Agreement supports physical sufficiency under those conditions. It does not establish the evolutionary origin of the sequence. Keep the two fits separate. A bulk dyad distribution also mixes cells, alternative physical configurations and measurement uncertainty. It cannot on its own tell us how uncertain the location of a single particle is in one cell.

## 2. Generate the field before seeing a landmark

### Coordinate contract

Use zero-based genomic bases and half-open intervals. The centre of [a,b) is $(a+b-1)/2$ in base-centre coordinates. A bond between bases $g$ and $g+1$ is $g+1/2$. Project dinucleotides at step midpoints, keeping fractional coordinates. Never round a fragment centre to simplify the FFT. Use a canonical genomic strand for the field. Transform to a supplied biological strand only at query time.

Tile each allowed contig by a fixed rule independent of gene annotation, assay peaks and read density. A first implementation scores every integer candidate centre using 147 bases, with a wider fixed context for nuisance features. Cache one score per centre. Retain enough flanking sequence across computational chunk boundaries to make interior answers invariant to chunk size. Declare separate support for half-base observations through the assay model.

Accept sequence, coordinates, an allowed-contig manifest, a fixed validity mask and frozen parameters. Reject feature IDs, transcript ends, distances to landmarks, called peaks and any outcome-dependent window. Hash the field and its input manifest before joining annotations. The first parser operation rejects sealed units. Use only authorised development or explicitly exposed calibration material.

**Two distinct interfaces matter.** A dense field can see the sequence motif of the landmark even without annotations. For a test excluding that motif, recompute all competing predictions from a common protected region, including intersecting steps and nuisance features. Apply the same exclusion to every alternative. If the mask itself reveals the winning position, use a fixed remote crop or reject that design. A feature-conditioned crop is a separate experiment with a narrower claim.

### Sequence projection

Let $P=10.3$ bp, $\omega=2\pi/P$ and $c$ be the crop origin. Regress the WW−SS step signal on a quadratic trend and cosine and sine of $\omega(t-c)$ using a frozen Hann taper. With the repository convention,

$$
z_c=\hat\beta_{\cos}-i\hat\beta_{\sin},
\qquad \hat y_{\rm periodic}(t)=\operatorname{Re}\{z_c e^{i\omega(t-c)}\}.
$$

The propagated complex value at $j$ is $z_c e^{i\omega(j-c)}$. Changing the coordinate origin on identical weighted support must leave this prediction invariant. Moving the actual window changes the evidence. A reverse complement conjugates the coefficient for an RC-symmetric channel with reflected weights and support. A physically unoriented dyad score must be invariant under reflection. Do not let a free sine term on a canonical chromosome strand invent polarity. For an independently oriented query both quadratures are available.

Start with the public [masked GLS implementation](../../investigations/tree_of_life/pos_lab/masking_gls.py). Drop steps touching invalid bases, retain current support, conditioning and gain checks, and return missing outcomes with reasons. Record the coefficient, covariance, valid fraction and mask geometry. A large standard error is evidence against trusting a phase estimate. Never replace an almost-zero coefficient by a unit vector.

Compare WW−SS with event-blind [A2 templates](../../investigations/tree_of_life/pos_lab/self_calibrate.py) learnt on disjoint permitted contigs. Lock the sign from independent calibration. Compare global versus clade-specific amplitude and phase transfer explicitly. Estimate incoherent power with [KM-8](../../investigations/tree_of_life/pos_lab/incoh_power.py) as a separate diagnostic. Strong power with an unpredictable face is a meaningful possible result.

### The first physical predictor

For each candidate dyad $d$, evaluate the signed in-register component at $d$ using a symmetric core window. Use an RC-even score $r_d$ such as the real part of $z_d$ with a sign fixed on calibration data. A richer template must respect the same symmetry. Fit nested score functions with common support.

| Model | Additional information | Test |
|---|---|---|
| B | GC and its gradients, poly-A/T, dinucleotide composition, complexity, full-window link-additive terms and composition cubics | Can ordinary composition predict the observations? |
| R | B plus one signed register feature with a shared fitted amplitude | Does rotational information improve prediction? |
| T | R plus a low-dimensional, symmetric core-versus-flank envelope, for example inner and outer core power relative to flanking power | Does slow variation identify the right turn? |
| Flexible comparator | Separate ridge positional and sequence-context fit with the same support and training budget | Is the restricted interpretation worth its predictive cost? |

Fit the composition cubic as powers 1–3 of GC fraction, G count, A count and distinct 3-mer count. Keep a saturated positional representation separate from the periodic channel. Check linear dependence explicitly. If a baseline already spans the candidate feature, a unique coefficient is not identified. Include an envelope-only ablation to distinguish T's contribution from R's.

Use fixed non-overlapping evaluation tiles, initially 512 bp with a predeclared shifted-grid robustness check. These are conditioning intervals, not assumed single-particle territories. For callable candidate centres $D$ in a tile, define

$$
p_\theta(d\mid X,D)=\frac{\exp s_\theta(d)}{\sum_{u\in D}\exp s_\theta(u)}.
$$

This predicts the position of a randomly sampled dyad conditional on the interval. Several particles can contribute. Do not centre tiles on observed peaks. Empty tiles contain no conditional location information. Keep a ledger of them for occupancy evaluation. Store unnormalised scores too, so a later query can use a declared interval without stitching together separately normalised tiles. Check dependence on interval width and grid origin.

### Fit to what the assay actually observes

For assay $a$, define $K_a(y\mid d)$ as the probability of reporting position $y$ given a physical centre $d$. Include build conversion, parity, strand offsets and blur. Let $e_a(d)$ denote independently estimated detectability. For observed positions $Y$ the testable forecast is

$$
q_a(y)=
\frac{\sum_d K_a(y\mid d)e_a(d)\exp s_\theta(d)}
{\sum_{v\in Y}\sum_d K_a(v\mid d)e_a(d)\exp s_\theta(d)}.
$$

Include candidate centres outside the tile whose measurement can enter it. Model losses at edges before conditioning. When cut bias depends on the reported site, use a joint response matrix instead of assuming factorisation. Estimate its nuisance parameters on independent controls. If digestibility and position cannot be separated, label the forecast assay-specific.

Fit and score the **same** function using the count-weighted log score $\sum_y n_y\log q_a(y)$. Convolve probabilities or intensities. Blurring the inputs to a nonlinear softmax defines a different model. Require a saved-model round trip that reproduces every probability and score on the fitting data, including nonzero blur, missing sites and tile edges. Compare identity, calibrated and plausible perturbed response matrices. A shift in assay origin can masquerade as a phase shift or lineage-specific sign reversal.

A conditional multinomial loss is a predictive objective. Reads are not independent evolutionary replicates. Report both per-read and equal-block performance, preselect one primary weighting and use biological replicates and genomic blocks for uncertainty. Fit any regularisation or concentration rescaling inside training folds only.

## 3. Query the field without manufacturing structure

For a query $j$ and a predeclared neighbourhood $D_j$, retain the whole centre distribution. Its first rotational moment is

$$
R_1(j)=\sum_{d\in D_j}p_\theta(d\mid X,D_j)e^{i\omega(j-d)}.
$$

For transcript orientation $s=\pm1$, replace $j-d$ with $s(j-d)$. This is a dyad-relative coordinate. Mapping it to a groove label needs an independent physical sign reference. Report $|R_1|$, the full distribution, its second moment, turn masses and an uncertainty estimate across training blocks. A small first moment with high second moment can indicate opposed registers. Never turn an unidentified angle into zero degrees.

A finite interval or asymmetric hole can itself induce a moment. Compare against $R_1$ from B and a uniform distribution on the same valid support. For a signed preference use the two components of $R_1-R_{1,B}$, or average a preregistered nonlinear outcome over the full distribution. For nonlinear links, averaging a probability and applying a link to an averaged coordinate are different models. Specify which is meant. Propagate refitting and calibration uncertainty through the final query by block resampling.

A candidate-choice question needs the full risk set. Score every legal option under the same field and conditioning support. Compare conditional likelihood with and without the coordinate, holding opportunity and local motif strength fixed. The selected option cannot define the search interval, mask or phase. If the test simply asks whether sequence used to fit the angle aligns after rotation, it is circular.

### A useful falsification before fitting a map

Take two disjoint tracts of the same genomic window on a fixed grid with a gap of at least 12 bp. Fit a complex coefficient on each, transporting both to one global origin. Predict the right-hand quadratures from the left with one shrinkage factor learnt on separate blocks, then exchange sides. Measure the improvement in squared prediction error over the composition baseline. Compare to matched unrelated right halves, preserving strand, gap, coding frame where applicable and local composition. Include a deliberately overlapping split to expose false apparent transport from shared steps.

Vary the separation on a fixed schedule. If extrapolation fails by the distance required for a biological query, do not propagate a precise local angle there. Successful transport demonstrates coherence in sequence. It still needs the physical check below. Separating tracts prevents direct reuse of bases, while separating genes or blocks prevents model-selection leakage. Neither split replaces the other.

## 4. Validate each inferential step independently

### A. Geometry and implementation

Use deterministic algebraic fixtures for signs, whole- and half-turn offsets, reverse complements, translation of origins, odd and even centres, holes and ties. Compare prefix-sum projection with dense WLS. Check that concatenated chunks reproduce a single uninterrupted scan. Verify probability conservation, exact zero weight for forbidden positions, explicit missingness for no support and finite gradients against numerical differences. Fixtures test software. Only real genomes calibrate inference.

### B. Does it predict a new physical observation?

1. Partition before fitting. Keep homologues, overlapping windows, duplicate flanks, all technical replicates and paired treatments together. Start with a 100 kb spatial embargo and extend it to cover dependence. Use nested blocked cross-validation within allowed material. Entire species transfers require a distinct evaluation.
2. Begin with permitted, exposed chemical calibration data in budding yeast (GSE97290) and human HeLa (GSE296340). Check the latter's one-based export conversion. Use independent biological replicates where available. Evaluate paired histone-only versus cellular yeast data separately using verified paired-end GSE72106 or GSE132225 material. Confirm actual library layout, build and compatible regions before inclusion. See the [local map inventory](../pos_lab/features123_ideation/ASTRA_BRIEFING_PACKET.md).
3. Measure cleavage bias using naked controls, fragment-end profiles and dyad symmetry. For paired MNase restrict the primary fragment band to 147±5 bp and challenge the result by removing cut-associated sequence around ±73 bp. Keep single-end reconstructions for broad occupancy only. Never promote an assay to rotational resolution on the strength of its own fitted phase.
4. Separate three transfers. First test a fully frozen model. Then retain phase and recalibrate amplitude on disjoint target calibration blocks. Finally allow a target-specific fit. Report each against its own baseline. A successful third fit does not rescue a failed first transfer.
5. Use phase of observed held-out dyads relative to tile origins, with the same response model as the forecasts. Evaluate complex moment error, calibration of observed versus forecast projections in fixed concentration bins and log score. Demand improvement over B, assay-only bias and the best matched rival. A pooled spectral peak alone cannot establish local prediction.

### C. Does it identify the turn?

Partition reported coordinates into disjoint turn bins $b(y)=\lfloor(y-o)/P\rfloor$ from a fixed origin $o$. Compute bin probabilities by summing on the actual discrete lattice. Then the log-score difference between models decomposes **exactly** into

$$
\log\frac{q_1(y)}{q_0(y)}
=\log\frac{q_1(b)}{q_0(b)}
+\log\frac{q_1(y\mid b)}{q_0(y\mid b)}.
$$

The first term tests coarse location. The second tests within-turn localisation. Neither is perfectly phase-pure because bins span ten or eleven bases. Repeat with fixed alternative origins and use a complementary matched test against candidate positions displaced by approximately one or two turns, balancing residual phase and callability. Also compare against half-turn displacements. Beating half-turn decoys while failing against same-face decoys supports a narrower rotational claim.

Report predicted-set coverage at several nominal masses **and set width**, log score and distance-sensitive error for the whole distribution. Evaluate against independent reads or replicate density, never a peak picked using the same reads. Check calibration within confidence strata and on the complete eligible population. Broad intervals can cover well while saying almost nothing.

### D. Can it describe occupancy or neighbouring particles?

Only after translation passes, model a set of centres $C$ on a contiguous segment, including the empty configuration. One possible extension assigns weight

$$
w(C)=\exp\{\textstyle\sum_{d\in C}(s_d+\mu)\}
\prod_{k>1}h(d_k-d_{k-1}).
$$

Use a spacing potential $h$ and an activity parameter $\mu$. A forward sum over previous allowed centres plus a backward pass yields marginals. Check short segments against exact enumeration. Include gaps and test sensitivity to exclusion length, edge conditions and soft versus hard penalties. A flat-score run with the same spacing prior must reveal how much ordering the prior creates by itself.

Conditional location scores cannot identify the activity scale. Require independently normalised coverage for occupancy and same-molecule or suitable joint observations for neighbour claims. Validate spacing on direct measurements. [Q1–Q3](../../investigations/tree_of_life/pos_lab/array_fit.py) describe aggregate sequence profiles and can serve as comparators. A Q3 sequence period is not a measured repeat length. Q4 remains withdrawn on real DNA.

## 5. The hardest mathematical obstacles

| Obstacle | Consequence | Decisive check or limit |
|---|---|---|
| Translation symmetry | A periodic score can be essentially unchanged under a one-turn displacement. Longer averaging may only sharpen the same ambiguity. | Test same-face competitors. Without independent envelope information, release a register only. |
| Phase estimation at low amplitude | The angle of a noisy vector is unstable. Picking the largest of many correlated peaks makes noise look precise. | Preserve magnitude, compare the entire search on real nulls and score fresh evidence. |
| Unknown pitch | For period error $\Delta P$, extrapolation through distance $L$ accumulates approximately $2\pi L|\Delta P|/P^2$ radians of error. | Freeze the principal pitch. Test distance-dependent decay and alternate pitches without selecting one per locus. |
| Assay blur | A Gaussian position error of SD $\sigma$ multiplies the first harmonic by $\exp(-\omega^2\sigma^2/2)$. Inversion amplifies noise. | Forward-model the assay. Demonstrate accessible signal before promising physical resolution. |
| Confounding by sequence | GC, gene architecture, coding periodicity or enzyme preferences can predict both feature and measured dyad. | Compare nested controls, alternate assays, held-out flanks, on-structure and distance-matched off-structure regions. |
| Heterogeneity | A mixture of opposed registers can mimic weak amplitude. Local confidence can also be systematically overstated in a new species. | Check higher moments, replicate agreement and out-of-clade calibration. Do not infer a mixture from a small resultant alone. |
| Shared information | A masked candidate, an exon midpoint or an optimised confidence cutoff can encode the answer. | Require annotation-removal invariance for the dense field and label-swap invariance for protected candidate scoring. |
| Mutation versus selection | Present-day DNA may retain an imprint of past positioning. It can even reposition histones today. | Keep predictive, biophysical and evolutionary claims separate. The last needs an independent temporal or mutation-supply contrast. |

## 6. Build order and stop rules

**Before fitting**, estimate the measurable scale. For a plausible alternative observed forecast $q_*$, the expected improvement over B if that alternative were exactly true is $D_{\rm KL}(q_*\|q_B)$. Compute this after blur on the actual support using disjoint calibration estimates. It is a scenario-specific benchmark, not a universal ceiling. Compare with independent replicate predictability, a block-based 80% minimum detectable effect and the practical threshold. An unreachable target yields an infeasible design. It cannot falsify the biology.

| Build increment | Proposed new module responsibility | Acceptance condition |
|---|---|---|
| 1 | Coordinate transforms, sequence projection and frozen field schema | Algebra, masking, chunking and leakage checks pass |
| 2 | Assay response, nested conditional fits and scoring | Identical fit/score path and valid real-genome nulls |
| 3 | Circular queries, marginalisation and blocked uncertainty | Positive lower bound on held-out rotational gain and calibrated concentration |
| 4 | Envelope fit and turn attribution | Positive incremental coarse gain and same-face discrimination |
| 5 | Optional spacing model | Independent occupancy and joint-spacing validation |

Reuse [choice likelihoods](../choice_lab/tol_choice_likelihood_spec.md) only where there is a defined choice set. Keep these modules separate from the existing frozen engines. [Audit log, Passes 44–48](../audit/AUDIT_LOG.md) documents the relevant lessons on profile calibration, smooth background, fit/score parity and attainable power. No promoter analysis is part of this proposal.

For each inference family, predeclare the primary score, a practical margin, biological unit and multiplicity budget. Require at least 5,000 effective DEV units for a discovery arm after spatial, phylogenetic and gene clustering. Report panel-limited inference below 20 independent biological groups. Calibrate with matched real-genome nulls and demonstrate a broken comparator on every stress panel. Examples include picking the best phase then scoring the same sequence, retaining nuclease cuts on a bias panel, and counting neighbouring positions as independent. Check correct-pipeline error and broken-pipeline failure separately. A null from the fitted model cannot certify the method.

Use a short 20–40-replicate adversarial probe before any heavy sweep. Keep all held-out partitions sealed. Future runs require committed regenerating scripts, a split manifest, out-of-fold predictions, null and power reports, and a committed-script Stipulation-S1 plot for each map or control comparison. O.J.R. must inspect those plots before an alignment verdict. No stage inherits clearance from the preceding stage.

**The useful stopping point may be a rotational forecast with no defensible dyad call.** That would still allow an independent test of where biological decisions fall on a helical turn.
