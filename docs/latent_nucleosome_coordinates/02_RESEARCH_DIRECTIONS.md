# Five research directions for latent nucleosome coordinates

[Method and validation](01_METHOD.md) · [First exon study](03_SYNONYMOUS_EXON_PILOT.md)

The common question is whether an independently predicted chromatin coordinate helps explain a biological decision. The five directions differ in how much of the coordinate system must work and what can independently verify the answer.

| Direction | Minimum usable prediction | Independent evidence | Main way the result could mislead |
|---|---|---|---|
| 1. Synonymous coding | Local sequence register | A concealed junction position, then measured dyads | Coding or crop geometry predicts the junction |
| 2. Splice-site competition | Register at every candidate on common support | Which site is used and how often | The winning motif leaks into the score |
| 3. Evolution after an indel | Ancestral register and a signed displacement | Changes on later branches | Coordinate arithmetic looks like compensation |
| 4. Landmark placement | Calibrated centre distributions and spacing | Withheld annotations and physical arrays | A spacing prior creates its own pattern |
| 5. Physical displacement | Calibrated intrinsic centre distributions | Matched cellular maps and independent perturbation or natural variation | The two assays have different biases |

Each study needs its own effective sample size, matched real-genome nulls, failing oracle, predictive baseline and prespecified useful effect. A credible negative requires adequate sensitivity and a bound on the relevant effect. Signed two-component effects use Disk TOST. Prediction gains, power differences and distributional distances need their own bounds. No direction requires opening a held-out partition to establish feasibility.

## 1. Has synonymous codon choice evolved to accommodate nucleosomal geometry?

**Question.** With the protein fixed, do the positions of synonymous codons carry information about where exon boundaries fall within a helical turn?

The first test predicts a concealed splice bond from a fixed interior coding segment. Compare the actual codon ordering with matched rearrangements that preserve the translated protein and codon counts. Condition on coding frame, local composition, expression and splice-regulatory constraints. Use one independent gene or linked orthogroup component as the unit. The [pilot](03_SYNONYMOUS_EXON_PILOT.md) specifies what the predictor may see.

**What would make this biological?** First show that the same interior signal predicts independent physical registers. Then test whether derived synonymous changes preferentially restore the ancestral register after a disruption. Compare the direction of rare mutation input with the direction of common and fixed changes. Control biased gene conversion, codon optimality and conserved RNA motifs. A physical preference can arise from a historical mutation imprint. Evidence of selective maintenance needs a difference beyond mutation supply.

**A useful negative** would bound how much information synonymous ordering adds after the protein and regulatory controls. It would leave open effects of amino-acid sequence, intronic DNA or the cellular machinery.

### If translation becomes reliable, which end absorbs a mismatch?

Let $a$ be the upstream acceptor bond, $b$ the downstream donor bond and $d$ a candidate centre in transcript coordinates. Write $u=d-a$, $v=b-d$ and $L=b-a$. Since $u+v=L$, the ends cannot be treated as independent observations. The same restriction holds modulo a turn.

| Model | As exon length increases, keeping comparable exons together |
|---|---|
| Centre retained | Mean $u$ and $v$ each increase at approximately half the rate of $L$ |
| Acceptor retained | $u$ stays approximately fixed and $v$ absorbs the difference |
| Donor retained | $v$ stays approximately fixed and $u$ absorbs the difference |
| Both registers favoured | Some length remainders permit both preferences. Other lengths may be depleted or split between alternative registers |
| No junction-specific geometry | Length-matched controls reproduce the entire relationship |

Model the joint distribution conditional on exact length and integrate over all plausible centres. Compare against the same query on matched controls with identical length and frame. Test selection on the distribution of lengths in a **separate** opportunity model. Conditioning on length removes the very signal needed for that latter claim. Include empty and multiple-particle possibilities before asking how often an exon actually hosts one nucleosome.

## 2. Do alternative splice sites compete for favourable chromatin geometry?

**Question.** Within a transcript with several eligible acceptors or donors, does an independently estimated register improve prediction of the chosen bond?

Start with RNA-supported alternatives sharing the opposite junction in a matched tissue. Construct each candidate set without using the eventual read proportions. Protect the union of all candidate motifs, branch tracts and neighbouring boundaries. Use the same remaining sequence and positioning distribution to score every offset. Keep the task separate from predicting a hidden bond in direction 1.

For a single selected site use conditional choice. For a known number of selected sites use the [conditional subset likelihood](../choice_lab/tol_choice_likelihood_spec.md). For quantitative read fractions, fit a separately validated overdispersed count model with the common read denominator. Reads from a gene stay together. Adjust for motif strength, branchpoint distance, splice enhancers and silencers, expression, frame disruption, annotation quality and an independent splice predictor. Check whether that predictor already used the evaluation genes.

**Discriminator.** A portable geometric preference predicts residual choice among closely matched sites, including pairs whose motif-strength ordering opposes the geometric forecast. Use half-turn versus near-whole-turn separations and compare with the full frequency grid. Letting only the winning motif remain visible is the broken oracle.

**A useful negative** limits incremental predictive value for the observed competition set. It says little about sites that were never transcribed or were removed by RNA surveillance. A positive result still needs matched chromatin evidence before being attributed to nucleosomes.

## 3. Does evolution repair rotational disruption caused by indels?

**Question.** After an insertion or deletion changes the relative register of two conserved tracts, do later substitutions or secondary length changes restore that register more often than expected?

Infer the parent from an unaffected sister and informative outgroups. Fit the rotation independently on each conserved flank, excluding the indel and ambiguous alignment. For signed length change $k$, the purely geometric change is $\omega k$ modulo $2\pi$. Subtract that immediate expected shift. The endpoint is the subsequent change relative to the displaced state on a descendant branch wholly after the event.

For initial mismatch $\psi$ and later additional change $\Delta$, score restoration by $\cos(\psi+\Delta)-\cos\psi$. Compare against matched undisturbed loci given the same estimated initial mismatch and against opportunity-weighted changes on real flanks. Use independent estimates of initial state and later change where possible. Otherwise shared measurement error alone induces apparent recovery. Analyse compensating substitutions and secondary indels separately.

**Discriminator.** A restoring process should be strongest near half-turn disruptions, weak near full-turn changes and directed towards the pre-event register. Match length, microhomology, local repeats, mutation context, frame and ascertainment. Count each origin once, joining its descendants and linked indels. A broken analysis that calls the initial phase shift itself a repair must fail.

**A useful negative** bounds directional recovery over the measured evolutionary interval. If the phase is unreliable before an indel or the event cannot be polarised, the experiment is unresolved. A credible positive requires an input-versus-fixation comparison or another independent selective contrast.

## 4. Where do different biological landmarks fall within a precomputed array?

**Question.** In the same genome, do splice junctions, isolated Pol III boundaries and distal architectural motifs occupy different positions relative to independently predicted cores and linkers?

This requires the highest level of spatial validation. Begin within one physically mapped species. Freeze a sequence-only field, then reveal one feature class at a time. For each eligible landmark compute the marginal probability of core, outer wrap, edge or linker membership under the configuration model. A linker requires evidence about the gap between neighbouring particles. A low score at a single coordinate is insufficient.

Compare actual landmarks with callable alternatives matched on functional region, composition, local density, mappability, repeat class and distance from other barriers. Use matched frame and synonymous controls for coding sequence. Protect Pol III bodies and factor footprints, and remove architectural motif modules and TE copies from candidate comparisons. Use the [feature-specific contract](../pos_lab/features123_ideation/ASTRA_BRIEFING_PACKET.md) with current exposure restrictions.

**Discriminator.** A feature-by-position interaction should persist on independently measured arrays and exceed predictions from the same spacing prior run on flat sequence scores. The unit is an independent genomic neighbourhood, with overlapping arrays and homologous regions linked. Species comparisons require independent branch contrasts. A shared nucleus can separate local variation from some global variation in remodeler supply.

**A useful negative** excludes a material difference in placement among the tested feature classes after matching. An aggregate sequence period alone cannot establish a linker preference. Stop if the physical array model fails or the feature classes have no common comparison population.

## 5. Where does the cell override intrinsic positioning?

**Question.** At the same DNA sequence, is the difference between histone-only and cellular positioning repeatable, directional and associated with a specific biological state?

Start with matched histone-only and cellular maps on the same assembly. Fit the intrinsic model on independent reconstituted regions. Predict unseen loci and ask whether their observed cellular maps systematically depart from the intrinsic prediction after aligning assay resolution and sequence-dependent detection bias. Keep matched replicates for estimating the disagreement expected from measurement alone.

Compare full distributions before reducing them to displacements. For sharply identified corresponding peaks, report a signed shift and its uncertainty. For multimodal or changing particle counts, report redistribution of mass, register change and occupancy change separately. A shift in the dominant peak can reflect a change in population proportions. A cross-section cannot identify the trajectory of an individual nucleosome.

**Discriminator.** In yeast, compare histone-only, compatible factor/remodeler additions and cellular maps where available. Predict in advance which treatment should move the distribution towards its cellular state. Use untreated replicate pairs and chemistry-matched controls. The biological unit is a linked locus across treatments. A broken comparison deliberately ignores resolution differences. The novelty target is repeatable, factor-associated disagreement and its long-term evolutionary consequences, beyond a histogram of preferred sliding increments.

**A useful negative** bounds systematic disagreement above assay and replicate variation. If the predicted intrinsic positions themselves fail on held-out reconstitution, the difference cannot be attributed to a cellular override.

## Suggested order

Start with direction 1 because it can fail informatively before an absolute dyad predictor exists. Direction 2 is the first test of actual site choice. Direction 3 becomes valuable once phase transport is credible. Direction 5 can start in one well-mapped organism as soon as the translational model works. Defer direction 4 until occupancy and neighbouring-particle predictions earn independent support. None of these questions requires assuming that an internal exon normally contains exactly one nucleosome.
