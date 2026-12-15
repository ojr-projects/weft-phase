# Corduroy: a map-free Rust engine for rotational and translational nucleosome geometry across genomes

Oliver J. Rimington

2026-12-15

## Abstract

**Motivation:** DNA wrapping around the histone octamer creates an ~10.3 bp rotational periodicity and a broader core-versus-linker translational architecture that modulate mutagenesis, viral integration, DNA damage, and cell-free DNA fragmentation. Existing analyses rely on reference nucleosome maps that are tissue-specific, blind to unmappable genomic compartments such as the germline, and fragile to single-base export shifts or local sequence-composition bias.

**Results:** We present Corduroy, a Rust-accelerated map-free software engine combining three validated statistical pillars: matched local sequence-twin rotational projection trained solely on mouse embryonic stem cell chemical dyads, continuous core-versus-flank translational coherence scoring across ±250 bp windows, and macro-block heterogeneity and circular-shift diagnostics. Across frozen held-out test chromosomes, Corduroy recovers rotational phase blindly in human cancer signatures, paired cellular-versus-naked retroviral and ultraviolet damage benchmarks, rare non-CpG germline variants where somatic dyad maps are null, and 278 healthy plasma cell-free DNA individuals (all within ±10° of minor groove out). Map-free translational scoring further demonstrates elongation-associated gene-body phasing in human PRO-seq (*|x|* > 20 bp) exceeding strand-oriented 7-mer-matched gene-body controls across all four libraries from two independent laboratories (*p* ≤ 0.001, 999 permutations), consistent with prior map-based nucleosome-stalling reports. Pooled diagnostics expose opposite GC-isochore correlations between chemical cleavage and micrococcal nuclease dyad maps (Δρ = +0.118, *p* ≤ 0.001) and show that donor technical and sequence-composition covariates account for 63% of held-out between-donor variance in signature SBS17b.

**Conclusion:** Corduroy provides fast, self-calibrated rotational and translational chromatin geometry across species without target-species nucleosome maps while explicitly bounding single-locus, causal, and pooling identifiability limits.

---

## 1. Introduction

Wrapping roughly 147 bp of duplex DNA around the histone octamer bends the sugar–phosphate backbone through a recurring ~10.3 bp helical repeat, alternately exposing and shielding the minor groove against enzymes, mutagens, and integration complexes [1–4]. Superimposed on this rotational modulation is a translational architecture spanning ~147 bp nucleosome cores and ~15–50 bp linkers that partitions chromosomal repair, transcription elongation, and cell-free DNA cleavage [1, 5, 6]. Both geometric layers leave durable genomic footprints across somatic cancer genomes [7, 8], retroviral integration libraries [9–12], ultraviolet cyclobutane pyrimidine dimer (CPD) lesions [13–15], plasma cell-free DNA [6, 16–18], and inherited variation [7, 19].

despite widespread interest in chromatin-modulated genomics, existing observational pipelines remain constrained by four structural bottlenecks. First, standard overlays require a matched experimental nucleosome map—from micrococcal nuclease digestion (MNase-seq) [20] or H4S47C chemical cleavage [21–23]—even though primary tumour mixtures, whole-organism ultraviolet exposure studies, and germline mutagenesis lack cell-type-matched physical maps. Second, experimental nucleosome maps suffer from digestion sequence preferences and silent 1 bp export shifts: a 1 bp dyad offset rotates inferred minor-groove orientation by roughly 35°, while physical overlays alone cannot separate chromatin protection from intrinsic DNA affinity without paired naked-DNA controls [11, 14]. Third, local *k*-mer background and GC isochores confound simple compositional baselines across Mb-scale domains [24, 25]. Fourth, phase-unknown single-window nucleosome calling encounters a narrowband statistical ceiling near random chance once flanking drift is removed [26], meaning informative geometric inference requires pooled multi-locus evidence with calibrated controls [4].

To resolve these bottlenecks cleanly, we developed Corduroy, an open-source Rust and Python tool that infers both rotational and translational nucleosome geometry directly from sequence around genomic event sets without target-species nucleosome maps. Built around a minimal 7.6 KB frozen template derived once from mouse embryonic stem cell chemical dyads [22], Corduroy couples a 16-dinucleotide masked generalised least-squares spectral projector with adaptive 1:8 local sequence-twin matching, extends spectral projection outward into a tapered core-versus-flank translational statistic, and audits pooled findings for assay GC bias and donor-level confounding. Systematic falsification across negative controls and independent chromosome partitions restricts the released engine strictly to these three statistically calibrated pillars and documents clear identifiability boundaries where single-locus or purely map-free claims fail.

---

## 2. Results

### 2.1 The Corduroy engine, 1:8 local controls, and dyad symmetry auditing

Because single 147 bp windows carry weak rotational information when translational phase is unknown, Corduroy pools genomic event sets and pairs every event window against up to eight local control windows matched on central trinucleotide and separated by 200–500 bp (falling back adaptively to 200–1,500 bp when local pools are sparse; Fig. 1a and Methods 4.2). Overlapping windows within 10 bp correlate strongly (*ρ* = 0.84), whereas pairwise correlation decays cleanly to noise (mean |*ρ*| = 0.03) inside the 200–500 bp exclusion band (Fig. 1b). Subtracting the mean template projection of *K* matched controls shrinks per-event control variance from 2*σ*² toward (1 + 1/*K*)*σ*², predicting up to a √2 ceiling in event-level signal-to-noise ratio (Fig. 1a).

Real-data benchmarks expose both the exact reach and the clustering boundary of local twin matching (Fig. 1c–e; Supplementary Table S1). Measured per event across 37 biological arms in development and frozen held-out validation chromosomes, variance shrinkage tracks the theoretical 2*K*/(*K* + 1) expectation cleanly (Fig. 1c). After aggregating within independent sampling units, arms clustered by 10 kb genomic macro-blocks—including retroviral integration, cellular UV dimers, plasma cell-free DNA, and rare germline variants—reach the theoretical ceiling, achieving a median ×1.30 signal-to-noise gain against a ×1.32 theoretical expectation on validation chromosomes alongside narrowed phase confidence intervals (median ×0.79; Fig. 1d). By contrast, cancer mutational signatures clustered at the donor level show almost no median signal-to-noise rise (×1.07; median ×0.85 phase interval width) because between-donor variation dominates within-donor control noise (Fig. 1c, d). Across the broader pipeline upgrade on frozen held-out test chromosomes, phase confidence intervals narrow ×0.96 to ×4.07 across 16 evaluable arms—a combined gain of *K* = 8 matching and expanded sample sizes, illustrated by UV dimers whose ×3.09 signal-to-noise rise accompanied a ×7.2 expansion in event–control pairs (Fig. 1e).

Shared local controls break strict one-to-one event–control exchangeability when *K* > 1, so valid inference requires flipping signs coherently across whole 10 kb blocks or whole donors (Methods 4.2). Across nine disjoint real-genome pseudo-event null designs, block-level and donor-level Rademacher sign-flips maintain Type I error between 3% and 10% at nominal *α* = 0.05, whereas an unclustered control flipping overlapping events at 10 bp stride falsely rejects 49% (1:1) and 64% (1:8) of true nulls (Fig. 1f; Supplementary Table S2). Power simulations across injected 10.3 bp modulations show that 5,000 pooled events yield 96% joint detection power for a 10% modulation and 50.5% for a 5% modulation, while a subtle 2% modulation requires roughly 100,000 events—confirming that Corduroy operates strictly in a multi-locus pooling regime rather than single-nucleosome calling (Fig. 1g).

Implementing the rotational, translational, and decomposition kernels in compiled Rust yields ×1.41 to ×2.14 end-to-end speedups over vectorized Python across 2,000 to 24,000 event scales, evaluating all five multi-pillar confirmatory endpoints across five frozen test chromosomes in 122 s at 6.85 GB peak memory (Fig. 1h). Numerical agreement with Python is exact on the masked projection step and agrees end to end within 0.01° in predicted phase, 0.002 in *Z*-score, and 0.6% in narrowband ratio across independent random twin draws (Fig. 1h). Finally, because true nucleosome dyads are palindromic twofold symmetry axes, expected weak/strong dinucleotide density around physical dyads must align strictly with 0° or ±180° (Methods 4.3). Applied to published human HeLa interphase H4S47C dyads [23], this audit flags a silent 1 bp coordinate offset (+145.2°), which a −1 bp adjustment restores cleanly to −179.8° (Fig. 1i).

![Figure 1](../figures/fig1_engine_ktwins.png)

### 2.2 Pan-domain rotational validation, paired cancer signature geometry, and germline phasing

To evaluate broad generalization without human nucleosome training data, Corduroy applies the frozen 7.6 KB mouse embryonic stem cell template directly across cancer signatures, retroviral insertions, UV lesions, plasma DNA, and germline variants (Fig. 2; Table 1). Across the full 19-signature human cancer panel on development chromosomes, row-scaled [−73, +73] bp map-free projection patterns (central ±5 bp masked) reproduce the spatial phase stripes of −1 bp-adjusted human HeLa H4S47C dyads across the identical hierarchically clustered ordering (Fig. 2a). All 12 periodic cancer signatures tested on frozen held-out test chromosomes replicate cleanly—spanning minor-groove-out UV melanoma signatures (SBS7a, SBS7c, SBS7d) [35, 36], 5-methylcytosine deamination (SBS1), tobacco mutagenesis (SBS4 lung), and minor-groove-in oxidative or 5-fluorouracil signatures (SBS17a, SBS17b, SBS18, SBS5, SBS12, SBS40)—while APOBEC deaminases (SBS2 and SBS13) remain flat negative controls (Fig. 2a; Supplementary Table S3) [7, 8, 34]. Expanding from 1:1 to 1:8 matching rescued weaker periodic cancer arms (SBS5, SBS12, SBS18, and SBS40) that previously lacked narrowband power or clear minor-groove orientation under the stricter replication rules (Supplementary Table S1).

Projecting empirical event profiles around mapped human dyads across biological domains produces aligned 10.3 bp corduroy ridges whose minor-groove-in crests sit directly opposite minor-groove-out troughs (Fig. 2b). On frozen held-out test chromosomes, cellular prototype foamy virus (PFV) integration peaks at ±180° minor-groove-in orientations with sharp ±36.5 bp spikes matching structural cryo-electron microscopy superhelical location ±3.5 integrase docking [10], whereas paired *in vitro* naked-DNA integration remains flat (cells-minus-naked docking excess +2.22; Fig. 2b, c) [11]. By contrast, murine leukaemia virus exhibits smaller docking enrichment [12], HIV-1 integration remains broadband beneath the selectivity threshold [33, 37], and piggyBat transposase controls on development chromosomes show none [32] (Fig. 2c). Cellular UV CPD damage [13, 14] shows robust minor-groove-out phasing (+0.58° to +2.52°), reversing weak opposite-phase background on naked DNA (Fig. 2b, c; Table 1).

Figure 2 also exposes why map-free sequence scoring resolves two classical pitfalls of reference physical dyad maps. On frozen held-out validation chromosomes, naked-DNA ultraviolet (6-4) photoproducts generate strong false rotational selectivity against the HeLa chemical dyad map (narrowband ratio 11.3), yet remain non-periodic under map-free sequence projection (0.18; Fig. 2d), demonstrating that an unpaired physical overlay cannot distinguish nucleosome protection from sequence preference. Conversely, across all 32 held-out test arms, the full 16-dinucleotide rank-12 projector outperforms the classical single-channel weak/strong dinucleotide projection: 15 arms pass both methods, 11 pass solely with all 16 dinucleotides—including SBS1, MLV integration, donor plasma cell-free DNA, and rare germline variants—and zero pass with the single channel alone (Fig. 2e). Finally, on chromosome 20 of the 1000 Genomes Project [19], Corduroy separates minor-groove-in non-CpG variants from minor-groove-out CpG transitions across singletons, rare alleles (*AC* = 2–5), and common alleles (*AF* ≥ 5%), detecting rare non-CpG chromatin phasing (*p* ≤ 0.001) where somatic HeLa dyads are null (*p* = 0.33; Fig. 2f).

![Figure 2](../figures/fig2_pandomain_rotational.png)

**Table 1 | Rotational phasing benchmarks across biological domains on frozen held-out test chromosomes.**

| Domain / arm | Matched pairs (map-free) | Map-free phase (°) | Map-free $R_{\mathrm{nb}}$ | Map-free *p* | HeLa dyad phase (°) | Verification summary |
|---|---:|---:|---:|---:|---:|---|
| Cancer mutagenesis, SBS7a (UV melanoma) | 1,065,581 | +0.5 | 11.80 | ≤ 0.001 | +2.1 | Minor groove out; 12 of 14 tested signatures pass |
| Cancer mutagenesis, SBS17b (5-FU / ROS) | 101,720 | +179.8 | 17.52 | ≤ 0.001 | +179.8 | Minor groove in; high between-donor *I*² |
| Cancer mutagenesis, SBS2 / SBS13 (APOBEC) | 45,088 / 46,092 | +146.4 / −166.0 | 0.05 / 0.27 | 0.83 / 0.36 | — | Negative controls (flat non-periodic) |
| Retroviral, PFV cells vs. naked DNA | 16,673 | +177.0 | 4.25 | ≤ 0.001 | +175.7 | Cellular excess +0.43; SHL ±3.5 docking +2.22 |
| Retroviral, HIV-1 293T WT | 37,671 | +179.4 | 1.33 | ≤ 0.001 | — | Broadband below $R_{\mathrm{nb}} \geq 2.0$ selectivity |
| Ultraviolet, A375 CPD cells vs. naked DNA | 545,367 | +0.6 | 17.04 | ≤ 0.001 | +2.5 | Cellular excess +0.14; naked (6-4)PP flat (0.02) |
| Ultraviolet, *D. melanogaster* CPD vs. naked | 380,585 (pooled) | +6.5 vs. S2 | > 2.0 | ≤ 0.001 | — | Consistent across 2 replicates and S2 MNase bridge |
| Ultraviolet, *C. elegans* CPD (*PATC* < 275) | 157,071+ | ≈ 0 | > 2.0 | ≤ 0.001 | — | Consistent in 2 replicates; unirradiated null |
| Plasma cell-free DNA, 278 individuals (5′ ends) | 50,000 per library | +0.3 (mean) | 8.25 (med.) | ≤ 0.001 | −3.4 to +4.2 | 278/278 within ±10°; circular SD 2.7° |
| Plasma cell-free DNA, 160–175 bp midpoints | 50,000 per library | ≈ ±180 | 1.11 (med.) | — | — | 98.9% negative at 0° (minor groove in) |
| Germline 1000G, chr20 rare non-CpG (*AC* = 2–5) | 57,172 | +157.1 | 11.81 | ≤ 0.001 | +172.9 (n.s.) | HeLa dyad overlay null ($R_{\mathrm{nb}} = 1.21$, *p* = 0.33) |

*Note: $R_{\mathrm{nb}}$ denotes narrowband 10.3 bp spectral selectivity relative to neighbouring period sidebands; map-free *p* values report macro-block or donor-level Rademacher permutation bounds (999 draws).*

### 2.3 Cross-phylum conservation and population-scale plasma cell-free DNA

Because core histone–DNA minor-groove bending rules are conserved across metazoans, the single mouse embryonic stem cell template transfers directly without retraining to whole-organism UV CPD maps in *Drosophila melanogaster* and *Caenorhabditis elegans* (Fig. 3a–c; Supplementary Table S5) [15, 27]. After pairing irradiated embryos or worms against matched naked DNA, cellular damage exhibits consistent minor-groove-out 10.3 bp amplitudes in both *Drosophila* replicates and pooled reads (Fig. 3b). Moreover, the map-free phase inferred in flies agrees within 6.5° with an independent *Drosophila* S2 MNase nucleosome map across matched confidence arcs (Fig. 3c).

In *C. elegans*, somatic autosomal regions outside germline periodic Aₙ/Tₙ cluster (PATC) repeats [28, 29] replicate positive minor-groove-out damage across both replicates whether excluding PATC scores ≥ 275, < 100, or whole-genome reads, while unirradiated worms remain null (Fig. 3b). Isolating the small PATC ≥ 275 repeat stress test yields wider intervals and weak nominal signal (*p* = 0.04–0.10), confirming why germline tandem repeats must be stratified away from nucleosome estimates. Crucially, all matched 1:8 real-genome null draws in both fly and worm stay calibrated inside the 2–8.5% nominal window (Fig. 3h). Because unique-site collapsing attenuates observed amplitudes as deep sequencing saturates distinct genomic coordinates, post-hoc equal-depth subsampling and read-weighted sensitivity analyses confirm that every cross-phylum cellular-versus-naked contrast remains robustly positive and minor-groove-out (Fig. 3i).

At population scale across 278 unique healthy human plasma donors (294 FinaleDB libraries from Cristiano et al. [17] and Jiang et al. [18], downsampled to 50,000 fragments each), Corduroy captures fragment-level rotational cleavage geometry with single-library sensitivity (Fig. 3d–g; Supplementary Table S6). Rebuilding each individual's first-harmonic wave from its fitted amplitude and phase reveals extraordinary rotational synchrony: all 278 short-fragment (100–150 bp) 5′ end profiles face minor groove out, lying within ±10° of 0° with a cohort circular standard deviation of just 2.7° (Fig. 3d, e). Conversely, mononucleosomal fragment midpoints (160–175 bp) flip cleanly toward minor-groove-in orientation across 98.9% of donors (mean 0° projection −0.045), clearly separated from 200 matched human null draws (Fig. 3d, e). Short-end amplitude tracks each cohort's proportion of short 100–150 bp fragments (*r* = 0.58) rather than sequencing depth (*r* = 0.16), while fitted rotational phase remains invariant across cohorts (*p* = 0.91; Fig. 3f). Sixteen longitudinally paired repeat libraries isolate modest biological variation (~27% of total observed spread) beneath technical sampling noise (Fig. 3g).

![Figure 3](../figures/fig3_crossphylum_cfdna.png)

### 2.4 Map-free translational core-versus-flank scoring and elongating RNA polymerase II

Purely rotational tests cannot distinguish whether a 10.3 bp motif sits tightly at the nucleosome core or reflects broader chromatin structure around an active biological landmark. Corduroy's second pillar solves this by sliding 80 bp Hann-tapered, quadratically detrended windows in 5 bp steps across a ±250 bp field, comparing mean 10.3 bp spectral coherence (net of 7.5 bp and 15 bp sidebands) across core centres (≤ 65 bp) minus flanking centres (105–195 bp), while masking the central 41 bp footprint and subtracting eight sequence-matched twins 600–2,000 bp away (Fig. 4a and Methods 4.4). Under strand reversal, fitted outer translational phases invert cleanly along the mirror diagonal within 0.4° across all 12 library-by-chromosome evaluations, confirming directional fidelity relative to transcription orientation (Fig. 4b). Null calibration across a 3 × 3 grid of event counts and footprint masks stays centred near the nominal 5% false-positive rate (2.5–9.5%), while a planted 10 bp motif oracle confirms that masking 41 bp eliminates spurious central-motif coherence (+0.096 at a 3 bp mask versus −0.0001 at 41 bp; Fig. 4f, g).

As positive biological validation on paired cellular-versus-naked chromatin datasets where rotational phasing on the held-out test chromosomes was already known prior to translational testing, both PFV retroviral integration (+0.301) and cellular UV CPD damage (+0.0099) exhibit significant positive core-minus-flank translational coherence on frozen held-out test chromosomes (*p* ≤ 0.001, 999 permutations), replicating cleanly across development and validation partitions (Fig. 4c; Table 2).

We next applied Pillar 2 to precision nuclear run-on sequencing (PRO-seq) of elongating RNA polymerase II active sites across human gene bodies (*|x|* > 20 bp) in four libraries spanning two cell lines and two independent laboratories (K562 non-heat-shock and 30 min heat-shock [30]; DLD-1 parental and NELF-C auxin-degron [31]; Fig. 4d; Table 2). Because gene bodies carry pronounced local nucleotide composition gradients, we built strand-oriented 7-mer-matched gene-body controls directly alongside each library. Real-data comparison on development chromosomes confirms why 7-mer control matching is decisive: against uniform controls, sequence-only pseudo-sites around nucleosome centres trigger false periodicity in 20 of 20 draws, whereas strand-oriented 7-mer controls eliminate false periodicity (0–1 of 20 draws) while leaving the biological PRO-seq translational excess virtually unchanged even under stricter 9-mer matching (Fig. 4e).

Consistent with prior map-based reports of nucleosome-associated RNA polymerase II stalling [38–41], elongating Pol II 3′ ends exceed strand-oriented 7-mer-matched gene-body controls in every library across development, validation, and frozen held-out test chromosomes (K562 no heat shock +0.0068, K562 heat shock +0.0040, DLD-1 parental +0.0083, and DLD-1 NELF-C degron +0.0034 on held-out test chromosomes; all *p* ≤ 0.001, 999 permutations; DLD-1 replicated across all three chromosome sets and K562 previously untested against 7-mer controls on held-out chromosomes; Fig. 4d; Table 2). Simultaneously, paired 7-mer-control-versus-7-mer-control null oracles on the same test chromosomes remain flat (*p* = 0.26–0.80; Fig. 4d). Critically, this controlled contrast defines a clear causal boundary: it rules out local sequence composition bias up to 7-mers (and 9-mers on development chromosomes) as well as local flank background, and is consistent with nucleosome-associated rotational phasing, but without a paired *in vitro* naked-DNA PRO-seq control it cannot directly prove physical histone contact or exclude intrinsic polymerase DNA-shape preferences extending beyond 7–9 bp. Promoter-proximal paused polymerase subsets are underpowered across held-out chromosomes and are not treated as negative controls, and unstable descriptive overlays against physical dyads are omitted from inference (Supplementary Note 1; Supplementary Table S4).

![Figure 4](../figures/fig4_translational_pol2.png)

**Table 2 | Translational coherence (core minus flank) and pooled-signal diagnostics across held-out validation and test chromosomes.**

| Pillar / analysis | Condition / model | Development est. | Validation est. | Held-out test est. | Test 95% CI | Test *p* |
|---|---|---:|---:|---:|---|---|
| Translational coherence | PFV cells − naked DNA | +0.2482 | +0.2937 | +0.3014 | [+0.2558, +0.3487] | ≤ 0.001 |
| Translational coherence | UV CPD cells − naked DNA | +0.0080 | +0.0077 | +0.0099 | [+0.0075, +0.0119] | ≤ 0.001 |
| Translational coherence | PRO-seq K562 NHS − 7-mer ctrl | +0.0053 | +0.0051 (unif.) | +0.0068 | [+0.0040, +0.0098] | ≤ 0.001 |
| Translational coherence | PRO-seq K562 HS30 − 7-mer ctrl | +0.0041 | +0.0041 (unif.) | +0.0040 | [+0.0022, +0.0060] | ≤ 0.001 |
| Translational coherence | PRO-seq DLD-1 Parental − 7-mer ctrl | +0.0069 | +0.0062 | +0.0083 | [+0.0060, +0.0116] | ≤ 0.001 |
| Translational coherence | PRO-seq DLD-1 NELFC − 7-mer ctrl | +0.0033 | +0.0036 | +0.0034 | [+0.0021, +0.0049] | ≤ 0.001 |
| Assay GC bias | Chemical − MNase Δρ (block GC) | +0.1154 | +0.1327 | +0.1177 | [+0.1012, +0.1340] | ≤ 0.001 |
| Donor attribution | SBS17b Model A1 (technical only) $R^2_{\mathrm{het}}$ | 0.429 | 0.333 | 0.372 | — | ≤ 0.001 |
| Donor attribution | SBS17b Model A2 (+ composition) $R^2_{\mathrm{het}}$ | 0.822 | 0.738 | 0.628 | — | ≤ 0.001 |
| Donor attribution | SBS17b Model B (+ tumour/co-sig) $\Delta R^2_{\mathrm{het}}$ | +0.001 | +0.050 | −0.007 | — | 0.453 |

*Note: Exploratory genomic compartments, PRO-seq 7-mer-control null oracles, underpowered paused PRO-seq subsets, and full $\tau^2$ heterogeneity confidence intervals are reported in Supplementary Table S4.*

### 2.5 Pooled diagnostics uncover assay GC bias and donor-level technical confounding

Because pooling thousands of events can amplify subtle systematic biases, Corduroy's third pillar pairs spatial block diagnostics with random-effects meta-regression (Fig. 5). Cutting each chromosome into 10 kb blocks reveals systematic assay-specific GC bias across independent nucleosome maps (Fig. 5a, b). Evaluating rank correlations under 999 ≥ 5 Mb circular chromosome rotations (preserving multi-megabase GC isochores) and 5 Mb cluster-bootstrap intervals, H4S47C chemical dyad rotational amplitude correlates positively with block GC (*ρ* = +0.067 on held-out test chromosomes) whereas MNase dyad rotational amplitude correlates negatively (*ρ* = −0.051), producing a highly consistent divergence (Δρ = +0.118, 95% CI +0.101 to +0.134, *p* ≤ 0.001) across development (+0.115), validation (+0.133), and test chromosomes (Fig. 5b, d; Table 2). Extending this circular-shift diagnostic across three secondary compartment annotations marked explicitly as exploratory shows consistent chemical-minus-MNase separation near transcription start sites and CTCF sites, whereas exonic chemical correlation vanishes on test chromosomes (*ρ* = +0.005, *p* = 0.404; Fig. 5c, d; Supplementary Table S4).

Applying Pillar 3 to somatic cancer mutagenesis exposes an equally cautionary confounding pattern in SBS17b. Although SBS17b displays genuine between-donor rotational heterogeneity across 150 test-chromosome donors (permutation *I*² = 50.7%, DerSimonian–Laird *τ*² = 0.0264, *p* ≤ 0.001; Fig. 5e), sequential meta-regression shows that donor technical covariates alone (Model A1: cohort indicator, SBS17b fraction, assignment confidence, accuracy, and matched log-counts) absorb 37% of held-out heterogeneity, and adding each donor's mutational sequence composition (Model A2: block GC, genic/exonic/TSS/dyad fractions, hotspot rate, and trinucleotide CTT share) explains 63% of held-out between-donor variance (*R*²ₕₑₜ = 0.628 on held-out test chromosomes beside 0.738 on validation and 0.822 on development chromosomes; Fig. 5e, f; Table 2). Adding biological covariates—tumour tissue type alongside co-occurring SBS17a and SBS18 burdens (Model B)—produces inconsistent, non-replicating Δ*R*²ₕₑₜ increments across splits (+0.001 at *p* = 0.641 on development, +0.050 at *p* = 0.003 on validation, and −0.007 at *p* = 0.453 on held-out test chromosomes; Fig. 5f), supporting no biological tissue or mutational-mechanism claim in either direction.

![Figure 5](../figures/fig5_diagnostics_gc_donor.png)

---

## 3. Discussion

Corduroy demonstrates that both rotational minor-groove orientation and translational core-versus-flank chromatin coherence can be inferred cleanly across divergent biological systems—spanning human tumours, retroviral integrases, plasma cell-free DNA, *Drosophila*, and *C. elegans*—using a single compact template trained once on mouse embryonic stem cell chemical dyads [22]. Rather than tuning tissue-specific positioning predictors or relying on fragile single-locus calls, Corduroy treats chromatin geometry as a pooled statistical inference problem equipped with matched local sequence-twin subtraction, tapered core-versus-flank contrasts, and cluster-aware permutation tests.

Two biological and methodological implications emerge from this architecture. First, paired cellular-versus-naked benchmarks and controlled gene-body tests separate genuine *in vivo* nucleosomal protection from confounding sequence preference. Naked-DNA UV (6-4) photoproducts can create spurious 10.3 bp periodicity against a physical HeLa map while remaining flat under map-free projection, and human gene bodies trigger false periodicity against uniform controls unless matched tightly by strand-oriented 7-mer context. Conversely, chemical cleavage and MNase reference dyads diverge linearly across 10 kb GC isochores, while apparent between-donor variation in somatic cancer signatures largely reflects sequencing cohort, assignment quality, and regional mutation composition rather than tissue-specific chromatin mechanics. Second, single-template transfer across ~600 million years of metazoan evolution [15, 27] confirms that DNA minor-groove bending around the histone octamer creates an invariant sequence language readable even in unmapped compartments such as rare non-CpG germline variants [19].

Equally important are the boundaries established by systematic negative tests documented alongside our main results (Supplementary Note 1; Supplementary Table S7). We rule out single-window phase-unknown nucleosome calling because non-periodic lag-5 poly(dA:dT) runs drive apparent autocorrelation baselines on MNase maps while true 10.3 bp cross-spectral power collapses under split-window null cross-fitting. We reject discrete subgroup clustering on pooled mutational signatures (zero of 35 tested subgroup structures replicated), uncalibrated categorical translational labels that yield 14–25% null false positives, transcription factor motif self-periodicity across 20 direct binding maps that failed held-out replication, G-quadruplex maps sensitive to footprint masking, and 25 bp binned repair data aliased near nucleosome periodicity. As a result, Corduroy ships exclusively with its three statistically validated endpoints (rotational scan, translational scoring, and heterogeneity/GC decomposition) plus dyad symmetry checking (overlay and check-dyads).

Practical limitations define clear scope boundaries for users. Pooled inference requires roughly 5,000 events for strong 10% modulations and up to 100,000 events for subtle 2% shifts, and unique 50-mer mappability plus tandem-repeat exclusion restrict evaluable human autosomes to roughly one-third of whole 147 bp windows (Methods 4.1). All human physical dyad validations rely on interphase H4S47C cleavage data currently in preprint [23], and the *in vivo* PRO-seq translational demonstration remains observational absent a paired *in vitro* naked-DNA elongation control. Within these explicit boundaries, Corduroy provides a fast, reproducible command-line and Python framework for multi-locus chromatin geometry across mapped and unmapped genomes alike.

---

## 4. Methods

### 4.1 Chromosome partitions, mappability masking, and spatial thinning

Human analyses partition autosomes into three disjoint chromosome groups: development chromosomes (chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22), frozen held-out validation chromosomes (chr4, chr6, chr12, chr14, chr18, chr21), and frozen held-out test chromosomes (chr2, chr8, chr10, chr16, chr20). Every candidate site must satisfy whole-window unique 50-mer mappability (Umap *k*50 = 1.0) [43] across all bases of the target evaluation window ([−73, +73] bp for rotational analysis; [−250, +250] bp for translational analysis) and must contain zero bases overlapping UCSC Tandem Repeats Finder intervals [44] or ambiguous N bases. Because human autosomal windows pass whole-147 bp masking across 33.18% of test chromosome length, repeat-heavy strata such as *C. elegans* germline PATC repeats [28, 29] are stratified explicitly. Events within each dataset and chromosome are greedily thinned with minimum spacing 200 bp (400 bp for 501 bp translational windows when specified) to limit local clustering prior to matching.

### 4.2 Masked-support weighted GLS, Kirchhoff rank-12 projection, and 1:8 K-twins

Given an oriented 147 bp sequence around event *i* (centred at integer position *x* = 0, or half-integer *x* = ±0.5 for dinucleotide-bridged UV photoproducts and transposon cut sites), dinucleotide step indicators are encoded on the 146 base-step grid *t* ∈ {−72.5, …, +72.5}. Bases strictly within ±*M* bp of the central event (default *M* = 5 bp for point mutations and fragments; *M* = 6 bp for bridged lesions; *M* = 12 bp for integrases; *M* = 20 bp for 41 bp RNA Pol II footprints) are masked to prevent direct mutagen sequence preference from biasing phase estimation.

On the surviving unmasked support *U*, Corduroy solves weighted generalised least squares across a 63-frequency grid *f* ∈ [1/16, 1/6] bp⁻¹ covering the ~10.3 bp nucleosome band (*f*₀ = 1/10.3 bp⁻¹) and flanking sidebands [42], jointly orthogonalizing harmonic cosines and sines against an intercept and linear–quadratic trend:

$$\mathbf{P}(f) = (\mathbf{X}_U^\top \mathbf{X}_U)^{-1} \mathbf{X}_U^\top, \qquad \mathbf{X}_U = [1,\ t_U,\ t_U^2,\ \cos(2\pi f t_U),\ \sin(2\pi f t_U)]$$

Let $\mathbf{W}_{12} \in \mathbb{C}^{16 \times 1}$ denote the frozen rank-12 spectral eigenvector weighting the 16 dinucleotides extracted once from mouse embryonic stem cell H4S47C dyads [22]. Intuitively, projecting dinucleotide step indicators through $\mathbf{W}_{12}$ cancels global base-composition drift and combines minor-groove bending propensity across all 16 dinucleotides without using target-species nucleosome positions. Each event yields complex spectral projections $z_i(f)$.

For each event *i*, Corduroy searches the identical chromosome, whole-window mask, and strand-consistent central trinucleotide pool at distance 200–500 bp (expanding adaptively to 200–1,500 bp only if zero twins fall inside 200–500 bp), sampling up to *K* = 8 twins without replacement and enforcing minimum spacing between twins. Differencing produces the locally balanced residual $d_i(f) = z_i(f) - \frac{1}{K_{\text{eff}}} \sum_{k=1}^{K_{\text{eff}}} z_{i,k}(f)$. Because shared local twins break individual symmetry ($d_i \neq_d -d_i$ when *K* > 1), hypothesis testing aggregates $d_i(f)$ into macro-cluster sums (10 kb genomic blocks for locus arms; donors for cancer signatures) and evaluates both the two-sided narrowband ratio $R_{\mathrm{nb}} = \max_{f \in \mathrm{on}} |S_1(f)| / \max_{f \in \mathrm{sb}} |S_1(f)|$ and macro-cluster Rademacher sign-flip *p*-values (999 flips, with joint gate requiring $p_{\mathrm{FWER}} \leq 0.05$ and $R_{\mathrm{nb}} \geq 2.0$).

### 4.3 Symmetry-audited expectation-normalized physical dyad overlay

Physical validation (overlay and check-dyads) evaluates pooled event rates relative to −1 bp symmetry-corrected HeLa interphase H4S47C dyads [23] on whole-147 bp unmasked windows. For an event–dyad separation *d* ∈ [−73, +73], observed event counts are normalized against expected counts induced by the background sequence context around those identical dyads under trinucleotide or 7-mer expectation. Because authentic nucleosome dyads form C₂ palindromic axes, weak/strong (AT vs. GC) dinucleotide modulation around true dyads must peak at 0° or ±180°. The shift audit evaluates phases across −2, −1, 0, +1, and +2 bp shifts and flags any coordinate offset exceeding 15° from the symmetry axis (correcting the HeLa dyads from +145.2° to −179.8°).

### 4.4 Coherent translational core-versus-flank scoring and paired block inference

For translational Pillar 2, sequences spanning [−250, +250] bp are evaluated across overlapping 80 bp Hann-tapered windows [42] stepped every 5 bp across −200 to +200 bp (centres within 65 bp assigned to the core zone, centres within 105–195 bp assigned to flanks, and central ±*M* bp masked). Within each sliding window, quadratic trends are removed and complex projections at 10.3 bp and flanking sidebands (7.5 bp and 15 bp) are computed along the mouse template direction before subtracting up to *K* = 8 local matched twins separated by 600–2,000 bp (Methods 4.2):

$$p_{\mathrm{coh,cmf}} = \overline{S_{\mathrm{coh}}(\mathrm{core})} - \overline{S_{\mathrm{coh}}(\mathrm{flanks})}$$

Intuitively, a positive $p_{\mathrm{coh,cmf}}$ score establishes that 10.3 bp helical modulation is concentrated tightly over the central nucleosome zone rather than persisting across surrounding linkers. Paired comparisons align macro-blocks across conditions and estimate cluster-bootstrap 95% confidence intervals alongside paired sign-swap permutation *p*-values (999 draws; minimum attainable floor *p* ≤ 0.001).

### 4.5 Between-donor heterogeneity and circular chromosome-shift diagnostics

Pillar 3 quantifies pooling heterogeneity across donors or 10 kb macro-blocks using macro-block cluster sums projected onto the cohort phase axis. Donor-level between-study heterogeneity $\tau^2_{\mathrm{DL}}$ is estimated via DerSimonian–Laird random effects [45] across donors contributing at least 10 matched pairs across at least two macro-blocks, alongside permutation *I*² (999 draws). Sequential weighted meta-regression partitions variance explained ($R^2_{\mathrm{het}} = 1 - \tau^2_{\mathrm{resid}}/\tau^2_{\mathrm{null}}$) across technical covariates (Model A1), mutation sequence-composition covariates (Model A2), and biological tumour-type and co-signature terms (Model B).

For genomic block diagnostics comparing physical chemical cleavage and MNase rotational amplitudes across 10 kb blocks, Spearman rank correlations with block GC content, near-TSS share, exonic share, and CTCF-site overlap are tested against 999 circular chromosome rotations shifted by at least 5 Mb (preserving long-range GC isochores), with 95% confidence intervals computed via 5 Mb block bootstrap (500 resamples).

### 4.6 Datasets, coordinate conventions, and pruned Corduroy CLI/API

All analyses use frozen public datasets without retraining: mouse ESC H4S47C chemical dyads (GSE82127) [22], human HeLa H4S47C dyads (GSE296340, −1 bp corrected) [23], human LCL MNase dyads (GSE36979) [20], PCAWG and non-PCAWG somatic cancer signatures [8], PFV (GSE97973) [11], MLV (K562) [12], piggyBat (GSE245531) [32], HIV-1 (GSE279615 / GSE264152) [33], human UV CPD (GSE119249 [14], GSE98025 [13]), *Drosophila* UV CPD (GSE267055) [15], *C. elegans* UV CPD (GSE280347) [27], plasma cfDNA from 278 healthy individuals (FinaleDB: Cristiano et al. [17] and Jiang et al. [18]), 1000 Genomes phase-3 variants [19], and K562 (GSE89230) [30] and DLD-1 (GSE144786) [31] PRO-seq libraries (Supplementary Table S7).

The pruned Python and Rust package (corduroy v1.1.0) exposes strictly the three validated endpoints plus physical overlay utilities (scan, translational, decompose, overlay, and check-dyads), moving exploratory mixture fitting into the experimental module without altering the compiled Rust extension.

---

## Code and Data Availability

The complete Corduroy Rust/Python package, plotting scripts, confirmatory endpoints, and documentation are publicly available under an MIT licence at `https://github.com/ojr-projects/weft-phase`. All genomic sequence tracks and public functional datasets derive from the public GEO, PCAWG, FinaleDB, and 1000 Genomes accessions catalogued in Supplementary Table S7. Within the repository, confirmatory output summaries reside under `results/` (rotational, cross-phylum, cell-free DNA, and runtime benchmark JSONs) and `investigations/structural_decomposition/results/` (translational and heterogeneity endpoint JSONs for the development, held-out validation, and held-out test chromosome partitions).

*AI-assisted development and author responsibility.* Statistical prototyping, pipeline implementation, and manuscript drafting were performed with **Gemini Neon**; independent read-only code and statistical audits were performed by **Claude Fable 5.2**; and publication figures, deterministic plotting scripts, and PDF typesetting were produced with **Claude Opus 5.5**, all under the direction of **Oliver J. Rimington**, who designed the study, reviewed all analyses and code, and takes full responsibility for the content of this manuscript.

---

## References

[1] Luger, K., Mäder, A. W., Richmond, R. K., Sargent, D. F., & Richmond, T. J. (1997). Crystal structure of the nucleosome core particle at 2.8 Å resolution. *Nature* **389**, 251–260. https://doi.org/10.1038/38444

[2] Satchwell, S. C., Drew, H. R., & Travers, A. A. (1986). Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* **191**(4), 659–675. https://doi.org/10.1016/0022-2836(86)90452-3

[3] Lowary, P. T., & Widom, J. (1998). New DNA sequence rules for high affinity binding to histone octamer and sequence-directed nucleosome positioning. *Journal of Molecular Biology* **276**(1), 19–42. https://doi.org/10.1006/jmbi.1997.1494

[4] Segal, E., Fondufe-Mittendorf, Y., Chen, L., Thåström, A., Field, Y., Moore, I. K., Wang, J.-P. Z., & Widom, J. (2006). A genomic code for nucleosome positioning. *Nature* **442**, 772–778. https://doi.org/10.1038/nature04979

[5] Kaplan, N. et al. (2009). The DNA-encoded nucleosome organization of a eukaryotic genome. *Nature* **458**, 362–366. https://doi.org/10.1038/nature07667

[6] Snyder, M. W., Kircher, M., Hill, A. J., Daza, R. M., & Shendure, J. (2016). Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell* **164**(1–2), 57–68. https://doi.org/10.1016/j.cell.2015.11.050

[7] Pich, O. et al. (2018). Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* **175**(4), 1074–1087.e18. https://doi.org/10.1016/j.cell.2018.10.004

[8] Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101. https://doi.org/10.1038/s41586-020-1943-3

[9] Pryciak, P. M., & Varmus, H. E. (1992). Nucleosomes, DNA-binding proteins, and DNA sequence modulate retroviral integration target site selection. *Cell* **69**(5), 769–780. https://doi.org/10.1016/0092-8674(92)90289-O

[10] Maskell, D. P. et al. (2015). Structural basis for retroviral integration into nucleosomes. *Nature* **523**, 366–369. https://doi.org/10.1038/nature14495

[11] Lesbats, P. et al. (2017). Structural basis for spumavirus GAG tethering to chromatin. *Proceedings of the National Academy of Sciences* **114**(21), 5509–5514. https://doi.org/10.1073/pnas.1621159114

[12] LaFave, M. C. et al. (2014). MLV integration site selection is driven by strong enhancers and active promoters. *Nucleic Acids Research* **42**(7), 4257–4269. https://doi.org/10.1093/nar/gkt1399

[13] Hu, J., Adebali, O., Adar, S., & Sancar, A. (2017). Dynamic maps of UV damage formation and repair for the human genome. *Proceedings of the National Academy of Sciences* **114**(26), 6758–6763. https://doi.org/10.1073/pnas.1706522114

[14] Elliott, K. et al. (2018). Elevated pyrimidine dimer formation at distinct genomic bases underlies promoter mutation hotspots in UV-exposed cancers. *PLOS Genetics* **14**(12), e1007849. https://doi.org/10.1371/journal.pgen.1007849

[15] Morledge-Hampton, B. S., Selvam, K., Chauhan, M., Goodman, A. G., & Wyrick, J. J. (2025). Ultraviolet damage and repair maps in *Drosophila* reveal the impact of domain-specific changes in nucleosome repeat length on repair efficiency. *Genome Research* **35**(2), 257–267. https://doi.org/10.1101/gr.279605.124

[16] Zheng, H., Zhu, M. S., & Liu, Y. (2021). FinaleDB: a browser and database of cell-free DNA fragmentation patterns. *Bioinformatics* **37**(16), 2502–2503. https://doi.org/10.1093/bioinformatics/btaa999

[17] Cristiano, S. et al. (2019). Genome-wide cell-free DNA fragmentation in patients with cancer. *Nature* **570**(7761), 385–389. https://doi.org/10.1038/s41586-019-1272-6

[18] Jiang, P. et al. (2015). Lengthening and shortening of plasma DNA in hepatocellular carcinoma patients. *Proceedings of the National Academy of Sciences* **112**(11), E1317–E1325. https://doi.org/10.1073/pnas.1500076112

[19] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**(18), 3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004

[20] Gaffney, D. J. et al. (2012). Controls of nucleosome positioning in the human genome. *PLOS Genetics* **8**(11), e1003036. https://doi.org/10.1371/journal.pgen.1003036

[21] Brogaard, K., Xi, L., Wang, J.-P., & Widom, J. (2012). A map of nucleosome positions in yeast at base-pair resolution. *Nature* **486**, 496–501. https://doi.org/10.1038/nature11142

[22] Voong, L. N. et al. (2016). Insights into nucleosome organization in mouse embryonic stem cells through chemical mapping. *Cell* **167**(6), 1555–1570.e15. https://doi.org/10.1016/j.cell.2016.10.049

[23] Li, K. et al. (2025, preprint). Differential nucleosome organization in human interphase and metaphase chromosomes. *bioRxiv*. https://doi.org/10.1101/2025.11.11.687715

[24] Zhang, Y. et al. (2009). Intrinsic histone–DNA interactions are not the major determinant of nucleosome positions in vivo. *Nature Structural & Molecular Biology* **16**(8), 847–852. https://doi.org/10.1038/nsmb.1636

[25] Struhl, K., & Segal, E. (2013). Determinants of nucleosome positioning. *Nature Structural & Molecular Biology* **20**(3), 267–273. https://doi.org/10.1038/nsmb.2506

[26] Xi, L., Fondufe-Mittendorf, Y., Xia, L., Flatow, J., Widom, J., & Wang, J.-P. (2010). Predicting nucleosome positioning using a duration Hidden Markov Model. *BMC Bioinformatics* **11**, 346. https://doi.org/10.1186/1471-2105-11-346

[27] Kose, C., Azgari, C., Lindsey-Boltz, L. A., Adebali, O., & Sancar, A. (2025). Chromatin context shapes DNA damage formation and nucleotide excision repair dynamics in *Caenorhabditis elegans*. *Nucleic Acids Research* **53**(20), gkaf1080. https://doi.org/10.1093/nar/gkaf1080

[28] Fire, A., Alcazar, R., & Tan, F. (2006). Unusual DNA structures associated with germline genetic activity in *Caenorhabditis elegans*. *Genetics* **173**(3), 1259–1273. https://doi.org/10.1534/genetics.106.057364

[29] Frøkjær-Jensen, C. et al. (2016). An abundant class of non-coding DNA can prevent stochastic gene silencing in the *C. elegans* germline. *Cell* **166**(2), 343–357. https://doi.org/10.1016/j.cell.2016.05.072

[30] Vihervaara, A. et al. (2017). Transcriptional response to stress is pre-wired by promoter and enhancer architecture. *Nature Communications* **8**, 255. https://doi.org/10.1038/s41467-017-00151-0

[31] Aoi, Y. et al. (2020). NELF regulates a promoter-proximal step distinct from RNA Pol II pause-release. *Molecular Cell* **78**(2), 261–274.e5. https://doi.org/10.1016/j.molcel.2020.02.014

[32] Hickman, A. B. et al. (2025). Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* **16**, 1219. https://doi.org/10.1038/s41467-024-55784-9

[33] Pathak, R. et al. (2026). Relationship between the distribution of LEDGF along genes and positions of HIV-1 DNA integration. *mBio* **17**(4), e00090-26. https://doi.org/10.1128/mbio.00090-26

[34] Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A., & López-Bigas, N. (2016). Nucleotide excision repair is impaired by binding of transcription factors to DNA. *Nature* **532**, 264–267. https://doi.org/10.1038/nature17661

[35] Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J., & Roberts, S. A. (2018). Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* **14**(11), e1007823. https://doi.org/10.1371/journal.pgen.1007823

[36] Mao, P., Smerdon, M. J., Roberts, S. A., & Wyrick, J. J. (2016). Chromosomal landscape of UV damage formation and repair at single-nucleotide resolution. *Proceedings of the National Academy of Sciences* **113**(32), 9057–9062. https://doi.org/10.1073/pnas.1606667113

[37] Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C., & Bushman, F. D. (2007). HIV integration site selection: analysis by massively parallel pyrosequencing reveals association with epigenetic modifications. *Genome Research* **17**(8), 1186–1194. https://doi.org/10.1101/gr.6286907

[38] Churchman, L. S., & Weissman, J. S. (2011). *Nature* **469**, 368–373. https://doi.org/10.1038/nature09652

[39] Weber, C. M., Ramachandran, S., & Henikoff, S. (2014). *Molecular Cell*. https://doi.org/10.1016/j.molcel.2014.02.014

[40] Gajos, M. et al. (2021). *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkab208

[41] Chen et al. (2026). *Molecular Cell*. https://doi.org/10.1016/j.molcel.2026.06.019

[42] Thomson, D. J. (1982). Spectrum estimation and harmonic analysis. *Proceedings of the IEEE* **70**(9), 1055–1096. https://doi.org/10.1109/PROC.1982.12433

[43] Karimzadeh, M., Ernst, C., Kundaje, A., & Hoffman, M. M. (2018). Umap and Bismap: quantifying genome and methylome mappability. *Nucleic Acids Research* **46**(20), e120. https://doi.org/10.1093/nar/gky677

[44] Benson, G. (1999). Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* **27**(2), 573–580. https://doi.org/10.1093/nar/27.2.573

[45] DerSimonian, R., & Laird, N. (1986). Meta-analysis in clinical trials. *Controlled Clinical Trials* **7**(3), 177–188. https://doi.org/10.1016/0197-2456(86)90046-2

[46] Riudavets Puig, R., Boddie, P., Khan, A., Castro-Mondragon, J. A., & Mathelier, A. (2021). UniBind: maps of high-confidence direct TF-DNA interactions across nine species. *BMC Genomics* **22**, 482. https://doi.org/10.1186/s12864-021-07760-6

[47] Zhu, F. et al. (2018). The interaction landscape between transcription factors and the nucleosome. *Nature* **562**, 76–81. https://doi.org/10.1038/s41586-018-0549-5

[48] Zheng, K.-W. et al. (2020). Detection of genomic G-quadruplexes in living cells using a small artificial protein. *Nucleic Acids Research* **48**(20), 11706–11720. https://doi.org/10.1093/nar/gkaa841

[49] Hu, J., Adar, S., Selby, C. P., Lieb, J. D., & Sancar, A. (2015). Genome-wide analysis of human global and transcription-coupled excision repair of UV damage at single-nucleotide resolution. *Genes & Development* **29**(9), 948–960. https://doi.org/10.1101/gad.261271.115

[50] Gittens, W. H. et al. (2019). A nucleotide resolution map of Top2-linked DNA breaks in the yeast and human genome. *Nature Communications* **10**, 4846. https://doi.org/10.1038/s41467-019-12802-5

[51] Lange, J. et al. (2016). The landscape of mouse meiotic double-strand break formation, processing, and repair. *Cell* **167**(3), 695–708.e16. https://doi.org/10.1016/j.cell.2016.09.035

---

## Supplementary Material

### Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections

Several candidate methods and biological hypotheses failed internal or held-out validation checks and were either retired from Corduroy or restricted cleanly from confirmatory claims:

1. **Single-window phase-unknown calling and cross-spectral autocorrelation:** Phase-invariant cross-spectral power collapses under split-window null cross-fitting (cross-fit RMS 0.0016 versus raw Rayleigh artefact 0.887), and unstratified lag autocorrelation on experimental MNase maps owes most discrimination to non-periodic lag-5 poly(dA:dT) composition drift rather than 10.3 bp phasing. Corduroy therefore operates strictly on pooled event sets and rejects single-locus nucleosome calling.
2. **Coordinate and data-processing corrections:** Published human HeLa interphase H4S47C dyads [23] exhibited a +145.2° weak/strong dinucleotide phase around the annotated centre; shifting coordinates by −1 bp restored exact twofold symmetry (−179.8°). Additionally, an initial cross-pipeline human UV run mapped GSE119249 [14] coordinates under hg19 rather than hg38 before coordinate liftover correction restored cellular phasing (*Z* = 37.50). Both corrections were incorporated cleanly prior to final held-out testing.
3. **Retired rotational comparators:** Direct transcription factor binding sites from UniBind [46, 47] failed held-out replication across five candidate factors on validation chromosomes (0/5 replicated), showing intrinsic binding-motif self-periodicity rather than host chromatin wrapping. Experimental G-quadruplex maps (GSE133379) [48] were null once masked to radius 20 bp, 25 bp binned excision-repair sequencing (GSE67941) [49] introduced artificial aliasing inside the ~10.3 bp band, and TOP2 (GSE136943) [50] and meiotic SPO11 (GSE84689) [51] double-strand breaks showed no selective 10.3 bp rotational signal.
4. **Disqualified translational diagnostics and mixture models:** Categorical translational calls produced 14–25% false-positive rates on real-genome nulls, unoriented superhelical-location mixture models collapsed when 20% positioned sites were mixed with 80% positional jitter, and discrete Gaussian mixture clustering failed cross-partition replication (0/35 tested subgroup structures replicated), confirming that pooling heterogeneity varies continuously across donors rather than falling into discrete subtypes.
5. **PRO-seq paused subsets and descriptive dyad overlays:** Across held-out test chromosomes, promoter-proximal paused Pol II subsets carry small sample sizes (*n* = 1,400–1,715 matched pairs) with wide confidence intervals straddling zero (including nominal *p* = 0.032 in K562 non-heat-shock and *p* = 0.029 in DLD-1 NELF-C degron), making them uninformative as negative controls. Similarly, descriptive analytical 7-mer-normalized overlays around physical HeLa dyads vary unstably across libraries and splits ($R_{\mathrm{nb}} = 0.90\text{–}12.02$ on test chromosomes) and are excluded from confirmatory inference.
6. **Cross-phylum and chemical-channel sensitivities:** *C. elegans* germline PATC repeats [28, 29] confound chromatin versus naked-DNA differences unless stratified away (*p* = 0.04–0.10 in repeat-only loci under 1:8 matching); equal-depth read subsampling and read-weighted sensitivity tests confirm that unique-site collapsing does not induce false cross-phylum positivity; and single TA–AT step projections were replaced by the full 16-dinucleotide projector after failing narrowband selectivity.

---

### Supplementary Table S1 | Paired 1:8 versus 1:1 local control comparison on held-out validation chromosomes and version comparison on held-out test chromosomes

| Arm | Clustering unit | Val *n* | Val *Z* (1:1) | Val *Z* (1:8) | Val CI width (1:1 → 1:8, °) | Test pair ratio | Test CI narrowing |
|---|---|---:|---:|---:|---:|---:|---:|
| MLV integration (K562) | 10 kb blocks | 13,781 | 7.14 | 10.58 | 21.8 → 14.2 | — | ×1.54 (val) |
| PFV integration (cells) | 10 kb blocks | 19,464 | 19.27 | 25.06 | 7.9 → 6.0 | ×1.1 | — |
| UV CPD (A375 cells) | 10 kb blocks | 75,579 | 9.78 | 13.27 | 15.1 → 12.3 | ×7.2 | ×3.03 |
| UV CPD (GM12878) | 10 kb blocks | 76,025 | 9.71 | 12.70 | 16.5 → 12.4 | — | — |
| cfDNA short 5′ ends | 10 kb blocks | 69,796 | 8.80 | 10.63 | 17.0 → 13.9 | — | — |
| Germline rare non-CpG | 10 kb blocks | 70,965 | 4.02 | 4.18 | 42.9 → 39.2 | — | — |
| SBS7a (UV melanoma) | Donor groups | 103,715 | 6.40 | 6.53 | 9.3 → 6.8 | ×9.7 | ×4.07 |
| SBS17b (5-FU / ROS) | Donor groups | 102,657 | 8.22 | 8.24 | 2.4 → 2.1 | — | — |
| SBS5 (clock-like) | Donor groups | 107,568 | 7.03 | 7.88 | 20.5 → 18.1 | — | Rescued |
| SBS40 (clock-like) | Donor groups | 108,264 | 5.11 | 6.39 | 27.2 → 18.3 | — | Rescued |
| SBS18 (oxidative) | Donor groups | 20,089 | 5.77 | 6.33 | 22.0 → 19.3 | — | Rescued |
| SBS12 (liver unknown) | Donor groups | 6,318 | 3.86 | 4.22 | 24.3 → 17.5 | — | Rescued |

---

### Supplementary Table S2 | Real-genome null calibration designs and dyad symmetry audit

| Design | Control band (bp) | Replicates | Mean *n* | *K* = 1 FPR | *K* = 8 FPR | Notes |
|---|---|---:|---:|---:|---:|---|
| 10 kb macro-block flips (*M* = 5) | 200–500 | 200 | 1,788 | 4.0% | 3.5% | Calibrated primary design |
| 10 kb macro-block flips (*M* = 12) | 200–500 | 200 | 1,788 | 2.5% | 4.5% | Integrase mask calibrated |
| High-*N* macro-block flips (*M* = 5) | 200–500 | 20 | 17,883 | 0.0% | 0.0% | Calibrated at high count |
| Donor flips (*D* = 120) | 200–500 | 200 | 1,788 | 4.0% | 3.0% | Multi-cohort tumour scale |
| Small-cohort donor flips (*D* = 25) | 200–500 | 200 | 1,788 | 5.5% | 8.0% | Conservatism slightly softer |
| 150 bp spaced twins, adaptive fallback | 200–1,500 | 200 | 1,975 | 3.5% | 3.5% | Sparse fallback calibrated |
| CpG equal-weighted fallback | 200–1,500 | 100 | 346 | 5.0% | 4.0% | CpG strata calibrated |
| Unmasked control (oracle check) | 200–500 | 100 | 1,990 | 5.0% | 5.0% | 15% at 20k (*n* = 20 runs) |
| Overlapping stride-10 naive flips (oracle) | 200–500 | 80 | — | 48.8% | 63.8% | Fails severely without blocking |
| HeLa dyad shift audit (0 → −1 → −2 bp) | — | 1 | 612,876 | — | — | +145.2° → −179.8° → −144.8° |

---

### Supplementary Table S3 | Complete cancer signature panel and germline strata (1000 Genomes)

| Arm / stratum | Held-out test *n* | Test $R_{\mathrm{nb}}$ (16-dinuc) | Test phase (°) | Test *p* | Pass gate |
|---|---:|---:|---:|---:|---|
| SBS1 (5mC deamination) | 104,109 | 5.22 | +4.1 | ≤ 0.001 | Pass (projection only) |
| SBS4 lung (non-PCAWG) | 49,765 | 3.98 | +3.0 | ≤ 0.001 | Pass (dyad overlay null) |
| SBS4 liver (ICGC) | 3,380 | 2.25 | −11.1 | 0.032 | Dyad overlay null |
| SBS5 (clock-like) | 373,434 | 22.16 | +178.0 | ≤ 0.001 | Pass (rescued) |
| SBS7a (UV melanoma) | 1,065,581 | 11.80 | +0.5 | ≤ 0.001 | Pass |
| SBS7c (UV melanoma) | 29,244 | 18.78 | +8.3 | ≤ 0.001 | Pass |
| SBS7d (UV melanoma) | 15,778 | 3.99 | +4.3 | ≤ 0.001 | Pass (projection only) |
| SBS12 (liver unknown) | 5,213 | 19.71 | −175.3 | ≤ 0.001 | Pass (rescued) |
| SBS17a (5-FU / ROS) | 34,875 | 17.88 | −179.4 | ≤ 0.001 | Pass |
| SBS17b (5-FU / ROS) | 101,720 | 17.52 | +179.8 | ≤ 0.001 | Pass |
| SBS18 (oxidative) | 21,330 | 8.45 | +177.2 | ≤ 0.001 | Pass (rescued) |
| SBS40 (clock-like) | 140,390 | 7.46 | −177.2 | ≤ 0.001 | Pass (rescued) |
| SBS2 / SBS13 (APOBEC) | 45,088 / 46,092 | 0.05 / 0.27 | +146.4 / −166.0 | 0.83 / 0.36 | Flat negative control |
| 1000G chr20 rare non-CpG (*AC* = 2–5) | 57,172 | 11.81 | +157.1 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 *AC* = 1 non-CpG | 64,014 | 4.86 | +169.2 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 common non-CpG (*AF* ≥ 5%) | 24,341 | 2.50 | −159.6 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 rare CpG (*AC* = 2–5) | 24,188 | 9.21 | −6.4 | ≤ 0.001 | Pass (200–1,500 fallback) |

---

### Supplementary Table S4 | Cross-partition translational controls, exploratory compartments, and heterogeneity details

| Analysis / subset | Partition | Sample size (*n* or blocks) | Estimate | 95% CI | *p* | Classification |
|---|---|---:|---:|---|---:|---|
| PRO-seq K562 NHS paused | Held-out test | 1,400 | +0.0152 | [−0.0070, +0.0496] | 0.032 | Underpowered (excluded) |
| PRO-seq K562 HS30 paused | Held-out test | 1,422 | −0.0012 | [−0.0186, +0.0243] | 0.835 | Underpowered (excluded) |
| PRO-seq DLD-1 Parental paused | Held-out test | 1,441 | −0.0005 | [−0.0264, +0.0283] | 0.943 | Underpowered (excluded) |
| PRO-seq DLD-1 NELFC paused | Held-out test | 1,715 | +0.0129 | [−0.0070, +0.0394] | 0.029 | Underpowered (excluded) |
| PRO-seq 7-mer control null oracle | Held-out test | 4 libraries | −0.0002 to −0.00004 | — | 0.26–0.80 | Null control calibrated |
| GC bias, near TSS | Held-out test | 36,610 blocks | Δρ = +0.0390 | [+0.0223, +0.0541] | ≤ 0.001 | Exploratory |
| GC bias, exonic | Held-out test | 36,610 blocks | Δρ = +0.0306 ($\rho_{\mathrm{chem}} = +0.005$) | [+0.0147, +0.0475] | 0.404 (chem) | Exploratory |
| GC bias, CTCF-bound | Held-out test | 36,610 blocks | Δρ = +0.0308 | [+0.0175, +0.0450] | ≤ 0.001 | Exploratory |
| SBS17b between-donor $\tau^2$ | Held-out test | 150 donors | $\tau^2 = 0.0264$ ($I^2 = 50.7\%$) | [0.0120, 0.0433] | ≤ 0.001 | Confirmed heterogeneity |

---

### Supplementary Table S5 | Cross-phylum UV CPD sensitivity strata and equal-depth validation

| Species | Stratum / comparison | Control contrast | Signed Δ(0°) or *d* | 95% CI | *p* | Notes |
|---|---|---|---:|---|---:|---|
| *D. melanogaster* | 0 h UV Rep 1 vs. naked DNA | 6-mer 1:8 | +0.0162 | [+0.0068, +0.0248] | ≤ 0.001 | Aligned +6.5° vs. S2 MNase |
| *D. melanogaster* | 0 h UV Rep 2 vs. naked DNA | 6-mer 1:8 | +0.0171 | [+0.0087, +0.0253] | ≤ 0.001 | Null calibrated (2–8.5%) |
| *D. melanogaster* | Equal-depth subsampled Rep 1 | 6-mer 1:1 (post-hoc) | 0.169 (abs.) | [0.148, 0.189] | ≤ 0.001 | Saturation invariant |
| *C. elegans* | *PATC* < 275 (primary, 2 reps) | 6-mer 1:8 | +0.09 to +0.10 | Positive > 0 | ≤ 0.001 | Both reps replicate cleanly |
| *C. elegans* | *PATC* ≥ 275 (repeat stress test) | 6-mer 1:8 | Positive trend | Broad intervals | 0.04–0.10 | Germline repeat confound |
| *C. elegans* | Unirradiated control (*PATC* < 275) | 6-mer 1:8 | Null | Crosses 0 | Null | Negative biological check |

---

### Supplementary Table S6 | Population-scale healthy plasma cell-free DNA cohorts (*D* = 278 unique individuals)

| Cohort / fragment class | Libraries / donors | Mean 0° projection | Circular mean (°) | Circular SD (°) | Fraction minor groove out | Notes |
|---|---:|---:|---:|---:|---:|---|
| Combined short ends (100–150 bp) | 278 donors (294 libs) | +0.195 | +0.33 | 2.73 | 100.0% (278/278 within ±10°) | Median $R_{\mathrm{nb}} = 8.25$ |
| Combined mononucleosome midpoints (160–175 bp) | 278 donors | −0.045 | ≈ ±180 | — | 1.1% (98.9% minor groove in) | Median $R_{\mathrm{nb}} = 1.11$ |
| Cristiano et al. vs. Jiang et al. phase | 246 vs. 32 donors | — | +0.33 vs. +0.35 | — | — | Phase *p* = 0.91; *r* = 0.58 short share |
| Repeat pairs (technical noise split) | 16 pairs | Technical SD 0.011 | Median |Δ*φ*| = 2.88° | — | — | Biological variance share ~27% |

---

### Supplementary Table S7 | Public accessions, coordinate conventions, and retired negative-control benchmarks

| Dataset / benchmark | Public accession / source | Genome & event centre | Outcome in Corduroy | Reference |
|---|---|---|---|---|
| Mouse ESC H4S47C dyads | GSE82127 | mm9 / mm10 → 16-dinuc rank-12 | Primary frozen template | [22] |
| Human HeLa H4S47C dyads | GSE296340 (preprint) | hg38 (−1 bp symmetry-adjusted) | Primary human physical reference | [23] |
| Human LCL MNase dyads | GSE36979 | hg38 | Assay GC-bias comparator | [20] |
| PCAWG / non-PCAWG cancer signatures | ICGC / PCAWG | hg38 integer SNV | 12/14 periodic; 2 flat controls | [8] |
| Retroviral PFV & MLV / piggyBat / HIV-1 | GSE97973 / K562 / GSE245531 / GSE279615 | hg38 half-int / int | PFV & MLV pass; HIV-1 broadband | [11, 12, 32, 33] |
| Human UV CPD & (6-4)PP | GSE119249 / GSE98025 | hg38 half-int | Cellular CPD passes; naked (6-4) flat | [13, 14] |
| Cross-phylum *Drosophila* & *C. elegans* UV | GSE267055 / GSE280347 | dm6 / ce11 half-int | Both transfer cleanly | [15, 27] |
| Healthy human plasma cfDNA | FinaleDB (Cristiano / Jiang) | hg38 5′ ends & midpoints | 278/278 synchronised | [16–18] |
| 1000 Genomes phase-3 variants | 1000G expanded WGS | hg38 chr18 / chr20 | Rare non-CpG in vs. CpG out | [19] |
| Human PRO-seq K562 & DLD-1 | GSE89230 / GSE144786 | hg38 active-site 3′ ends | 4/4 libraries exceed 7-mer control | [30, 31] |
| Retired 20 TF binding sites (UniBind) | UniBind direct TF-DNA | hg38 TF motif centres | Retired (0/5 val replication) | [46] |
| Retired G-quadruplexes, XR-seq, TOP2, SPO11 | GSE133379 / GSE67941 / GSE136943 / GSE84689 | hg38 / mm10 | Null after masking / 25 bp bin alias | [48–51] |
