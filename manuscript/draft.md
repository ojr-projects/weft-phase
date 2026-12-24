# Corduroy: a map-free Rust engine for rotational and translational nucleosome geometry across genomes

Oliver J. Rimington

2026-12-15

## Abstract

**Motivation:** DNA wrapping around the histone octamer creates an ~10.3 bp rotational periodicity and a broader core-versus-linker translational architecture that modulate mutagenesis, viral integration, DNA damage, and cell-free DNA fragmentation. Existing analyses rely on reference nucleosome maps that are tissue-specific, blind to unmappable compartments such as the germline, and fragile to single-base export shifts or local sequence-composition bias.

**Results:** We present Corduroy, a Rust-accelerated map-free software engine combining matched local sequence-twin rotational projection trained solely on mouse embryonic stem cell chemical dyads, continuous core-versus-flank translational coherence scoring, and macro-block heterogeneity and circular-shift diagnostics. Across frozen held-out test chromosomes, Corduroy recovers rotational phase blindly in human cancer signatures, paired cellular-versus-naked retroviral and ultraviolet damage benchmarks, rare non-CpG germline variants where somatic dyad maps are null, and 278 healthy plasma cell-free DNA individuals (where all 278 short-end profiles fall within ±10° of minor groove out). Map-free translational scoring further demonstrates elongation-associated gene-body phasing in human PRO-seq exceeding strand-oriented 7-mer-matched gene-body controls across all four libraries from two independent laboratories ($p \leq 0.001$), consistent with prior map-based nucleosome-stalling reports. Pooled diagnostics expose opposite GC-isochore correlations between chemical cleavage and micrococcal nuclease dyad maps ($\Delta\rho = +0.118$, $p \leq 0.001$) and show that donor technical and composition covariates account for 63% of held-out between-donor variance in signature SBS17b.

**Conclusion:** Corduroy provides fast, control-calibrated rotational and translational chromatin geometry across species without target-species nucleosome maps while explicitly bounding single-locus, causal, and pooling identifiability limits.

---

## 1. Introduction

Wrapping roughly 147 bp of duplex DNA around the histone octamer bends the sugar–phosphate backbone through a recurring ~10.3 bp helical repeat, alternately exposing and shielding the minor groove against enzymes, mutagens, and integration complexes [1–4]. Superimposed on this rotational modulation is a translational architecture spanning ~147 bp nucleosome cores and ~15–50 bp linkers that partitions chromosomal repair, transcription elongation, and cell-free DNA cleavage [1, 5, 6]. Both geometric layers leave durable genomic footprints across somatic cancer genomes [7, 8], retroviral integration libraries [9–12], ultraviolet cyclobutane pyrimidine dimer (CPD) lesions [13–15], plasma cell-free DNA [6, 16–18], and inherited variation [7, 19].

Despite widespread interest in chromatin-modulated genomics, existing observational pipelines remain constrained by four structural bottlenecks. First, standard overlays require a matched experimental nucleosome map—from micrococcal nuclease digestion (MNase-seq) [20], H4S47C chemical cleavage [21–23], or recent Benzonase-seq and ChIP-exo rotational and translational profiling [24]—even though primary tumour mixtures, whole-organism ultraviolet exposure studies, and germline mutagenesis lack cell-type-matched physical maps. Second, experimental nucleosome maps suffer from digestion sequence preferences and silent 1 bp export shifts: a 1 bp dyad offset rotates inferred minor-groove orientation by roughly 35°, while physical overlays alone cannot separate chromatin protection from intrinsic DNA affinity without paired naked-DNA controls [11, 14]. Third, local *k*-mer background and GC isochores confound simple compositional baselines across Mb-scale domains [25, 26]. Fourth, single-locus sequence-based predictors [4, 27] do not overcome the narrowband statistical ceiling we observe when calling phase-unknown individual windows once flanking drift is removed (Supplementary Note 1), meaning informative geometric inference requires pooled multi-locus evidence with calibrated controls.

To resolve these bottlenecks, we developed Corduroy, an open-source Rust and Python tool built around three statistically calibrated pillars: Pillar 1 performs map-free rotational phasing via 16-dinucleotide spectral projection trained once on mouse embryonic stem cell chemical dyads [22] and paired with adaptive 1:8 local sequence-twin matching; Pillar 2 extends projection outward across flanking linkers into a continuous core-versus-flank translational coherence test; and Pillar 3 decomposes pooled signals via macro-block heterogeneity models and circular-shift diagnostics. Systematic falsification across negative controls and independent chromosome partitions restricts the released engine to these three pillars and documents clear identifiability boundaries where single-locus or purely map-free claims fail.

---

## 2. Results

### 2.1 The Corduroy engine, 1:8 local controls, and dyad symmetry checking

Across a 147 bp sequence centred on each genomic event, Corduroy encodes all 16 dinucleotide step indicators, masks the central damaged nucleotides, and projects out linear–quadratic base-composition drift onto a frozen mouse rank-12 minor-groove eigenvector. Each event window is then compared against up to eight local control windows matched on central trinucleotide at 200–500 bp spacing, falling back adaptively to 200–1,500 bp when local pools are sparse (Fig. 1a and Methods 4.2). Overlapping windows within 10 bp correlate strongly ($\rho = 0.84$), whereas pairwise score correlation decays to noise (mean $|\rho| = 0.03$) inside the control band (Fig. 1b). Subtracting the mean projection of $K$ matched controls shrinks per-event control variance from $2\sigma^2$ toward $(1 + 1/K)\sigma^2$, predicting up to a $\sqrt{2}$ ceiling in event-level signal-to-noise ratio (Fig. 1a).

Real-data comparisons expose how realised gain depends on the independent sampling unit (Fig. 1c–e; Supplementary Table S1). Measured per event across 37 biological arms in development and frozen held-out validation chromosomes, variance shrinkage tracks the theoretical $2K/(K + 1)$ expectation (Fig. 1c). After aggregating within independent units, arms clustered by 10 kb genomic macro-blocks—such as retroviral insertions, cellular UV dimers, plasma cell-free DNA, and rare germline variants—reach theory (median $\times 1.30$ validation gain versus $\times 1.32$ expectation), whereas donor-clustered cancer signatures gain little in signal-to-noise (median $\times 1.07$) because between-donor variation dominates within-donor control noise (Fig. 1c, d). Comparing software versions on frozen held-out test chromosomes, phase confidence intervals narrow $\times 0.96$ to $\times 4.07$ across 16 evaluable arms, combining *K*-twins matching with expanded sample counts—illustrated by UV dimers whose $\times 3.09$ signal-to-noise rise accompanied a $\times 7.2$ expansion in event–control pairs (Fig. 1e).

Shared local controls break one-to-one event–control exchangeability when $K > 1$, so hypothesis testing must flip signs coherently across whole 10 kb blocks or whole donors (Methods 4.2). Across eight calibrated real-genome pseudo-event null designs, cluster-level Rademacher sign-flips maintain Type I error between 3% and 10% at nominal $\alpha = 0.05$, whereas flipping overlapping events singly at 10 bp stride falsely rejects 49% (1:1) and 64% (1:8) of true nulls (Fig. 1f; Supplementary Table S2). Injected 10.3 bp modulation simulations show that 5,000 pooled events yield 96% power for a 10% modulation and 50.5% for a 5% modulation, whereas a subtle 2% modulation requires roughly 100,000 events—establishing that Corduroy operates in a multi-locus pooling regime rather than single-nucleosome calling (Fig. 1g).

Implementing the rotational, translational, and decomposition kernels in compiled Rust yields $\times 1.41$ to $\times 2.14$ end-to-end speedups over vectorised Python across 2,000 to 24,000 events, scoring all five multi-pillar analyses across five frozen test chromosomes in 122 s (plus ~6.5 min data staging) at 6.85 GB peak memory (Fig. 1h). Numerical parity with Python is exact on the masked projection step and agrees end to end within $0.01^\circ$ in phase, $0.002$ in $Z$-score, and $0.6\%$ in narrowband ratio across independent random twin draws (Fig. 1h).

Separately, because authentic nucleosome dyads form palindromic twofold symmetry axes, weak/strong dinucleotide modulation around physical dyads must align with $0^\circ$ or $\pm 180^\circ$ (Methods 4.3). Applied to published human HeLa interphase H4S47C dyads [23], this symmetry check flags a silent 1 bp coordinate offset ($+145.2^\circ$), which a $-1$ bp adjustment restores to $-179.8^\circ$ (Fig. 1i).

![Figure 1](../figures/fig1_engine_ktwins.png)

### 2.2 Pan-domain rotational validation, paired cancer signature geometry, and germline phasing

Applying the frozen 7.6 KB mouse embryonic stem cell template directly across human cancer signatures, retroviral insertions, UV lesions, plasma DNA, and germline variants demonstrates broad map-free generalisation (Fig. 2; Table 1). Across the 19-signature human cancer panel on development chromosomes, row-scaled $[{-73}, +73]$ bp map-free projection patterns reproduce the spatial phase stripes of $-1$ bp-adjusted human HeLa H4S47C dyads in identical clustered order (Fig. 2a). Twelve of 14 tested signatures pass the detection rule on frozen held-out test chromosomes—spanning minor-groove-out UV melanoma, 5-methylcytosine deamination, and tobacco signatures alongside minor-groove-in clock-like, oxidative, and 5-fluorouracil signatures, with SBS4 liver marginal ($p = 0.032$, $103^\circ$ phase interval)—while APOBEC deaminases (SBS2 and SBS13) remain flat negative controls (Fig. 2a; Supplementary Table S3) [7, 8, 28, 29]. Four weaker periodic cancer signatures (SBS5, SBS12, SBS18, and SBS40) that did not meet the detection rule under 1:1 controls pass upon 1:8 re-evaluation of the same held-out chromosomes (Supplementary Note 1; Supplementary Table S1).

Projecting empirical event profiles around mapped human dyads produces aligned 10.3 bp corduroy ridges whose minor-groove-in crests sit opposite minor-groove-out troughs (Fig. 2b). On frozen held-out test chromosomes, cellular prototype foamy virus (PFV) integration peaks at minor-groove-in orientations with sharp $\pm 36.5$ bp spikes matching structural cryo-electron microscopy integrase docking [10], whereas paired *in vitro* naked DNA is statistically non-selective ($R_{\mathrm{nb}} = 1.44$, amplitude $0.007$ versus $0.434$ in cells; Fig. 2b, c) [11]. Murine leukaemia virus shows smaller docking enrichment [12], HIV-1 exhibits a previously reported periodic orientation preference [30] while remaining broadband beneath the narrowband selectivity threshold in HEK293T data ($R_{\mathrm{nb}} = 1.33$) [31], and piggyBat transposase controls on development chromosomes show none (Fig. 2c) [32]. Cellular UV CPD damage in human cells [13, 14]—extending earlier single-nucleotide yeast UV damage maps [33]—exhibits consistent minor-groove-out phasing ($+0.6^\circ$ in A375 melanoma; $-4.4^\circ$ in GM12878 lymphoblasts), whereas paired naked DNA lacks narrowband periodicity ($R_{\mathrm{nb}} = 0.87$, $p = 0.153$; Fig. 2b, c; Table 1).

Map-free scoring also resolves two classical limitations of physical dyad overlays. On frozen held-out validation chromosomes, naked-DNA ultraviolet (6-4) photoproducts appear spuriously periodic against the physical HeLa dyad map ($R_{\mathrm{nb}} = 11.3$) yet remain non-periodic under map-free projection ($0.18$; Fig. 2d), showing that unpaired overlays cannot separate nucleosome protection from sequence preference. Across all 32 held-out test arms, the full 16-dinucleotide projector outperforms the single weak/strong dinucleotide channel: 15 arms pass both methods, 11 pass solely with all 16 dinucleotides—including SBS1, MLV integration, donor cfDNA, and rare germline variants—and zero pass with the single channel alone (Fig. 2e). Finally, on chromosome 20 of the 1000 Genomes Project [19], Corduroy separates minor-groove-in non-CpG variants from minor-groove-out CpG transitions across allele frequencies, detecting rare non-CpG chromatin phasing ($p \leq 0.001$, 999 permutations) where somatic HeLa dyads are null ($p = 0.33$; Fig. 2f).

![Figure 2](../figures/fig2_pandomain_rotational.png)

**Table 1 | Rotational phasing benchmarks across human held-out chromosomes and cross-phylum or population cohorts.**

| Domain / arm | Matched pairs (map-free) | Map-free phase (°) | Map-free $R_{\mathrm{nb}}$ | Map-free $p$ | HeLa dyad phase (°) | Verification summary |
|---|---:|---:|---:|---:|---:|---|
| Cancer mutagenesis, SBS7a (UV melanoma) | 1,065,581 | +0.5 | 11.80 | ≤ 0.001 | +1.7 | Minor groove out; 12 of 14 tested signatures pass |
| Cancer mutagenesis, SBS17b (5-FU / ROS) | 101,720 | +179.8 | 17.52 | ≤ 0.001 | +180.0 | Minor groove in; high between-donor heterogeneity |
| Cancer mutagenesis, SBS2 / SBS13 (APOBEC) | 45,088 / 46,092 | +146.4 / −166.0 | 0.05 / 0.27 | 0.83 / 0.36 | — | Negative controls (flat non-periodic) |
| Retroviral, PFV cells vs. naked DNA | 16,673 | +177.0 | 4.25 | ≤ 0.001 | +179.2 | Cellular excess +0.43; SHL ±3.5 docking +2.22 |
| Retroviral, HIV-1 293T WT | 37,671 | +179.4 | 1.33 | ≤ 0.001 | — | Broadband below $R_{\mathrm{nb}} \geq 2.0$ selectivity |
| Ultraviolet, A375 CPD cells vs. naked DNA | 545,367 | +0.6 | 17.04 | ≤ 0.001 | +3.1 | Cellular excess +0.14; GM12878 naked (6-4)PP flat (0.02 test; 0.18 val.) |
| Ultraviolet, *D. melanogaster* CPD vs. naked | 199,824 (pooled) | −0.9 | 8.27 | ≤ 0.001 | — | Consistent across 2 replicates ($\Delta\phi = 6.5^\circ$ vs. S2 MNase) |
| Ultraviolet, *C. elegans* CPD (PATC < 275) | 170,530 (pooled) | −5.8 | 8.68 | ≤ 0.001 | — | Consistent in 2 replicates; no consistent outward unirradiated signal |
| Plasma cell-free DNA, 278 individuals (5′ ends) | 50,000 per library | +0.3 (mean) | 8.25 (med.) | ≤ 0.001 | +1.2 to +4.7 | 278/278 within ±10°; circular SD 2.7° |
| Plasma cell-free DNA, 160–175 bp midpoints | 50,000 per library | — | 1.11 (med.) | — | — | Sign-consistent (98.9% $< 0$ at $0^\circ$) but non-selective |
| Germline 1000G, chr20 rare non-CpG (AC = 2–5) | 57,172 | +157.1 | 11.81 | ≤ 0.001 | +172.9 (n.s.) | HeLa dyad overlay null ($R_{\mathrm{nb}} = 1.21$, $p = 0.33$) |

*Note: $R_{\mathrm{nb}}$ denotes narrowband 10.3 bp spectral selectivity relative to neighbouring period sidebands; map-free $p$ values report macro-block or donor-level Rademacher permutation bounds (999 draws).*

### 2.3 Cross-phylum conservation and population-scale plasma cell-free DNA

Because core histone–DNA minor-groove bending rules are conserved across metazoans, the single mouse embryonic stem cell template transfers without retraining to UV CPD maps in *Drosophila melanogaster* S2 cells and whole *Caenorhabditis elegans* L1 larvae (Fig. 3a–c; Supplementary Table S4) [15, 34]. After pairing irradiated S2 cells or L1 larvae against matched naked DNA, cellular damage exhibits consistent minor-groove-out 10.3 bp amplitudes in both *Drosophila* S2 replicates and pooled reads (Fig. 3b). Moreover, the map-free phase inferred in flies agrees within 6.5° with an independent *Drosophila* S2 MNase nucleosome map (Fig. 3c).

In *C. elegans*, somatic autosomal regions replicate positive minor-groove-out damage across both biological replicates whether restricting to periodic $\mathrm{A}_n/\mathrm{T}_n$ cluster (PATC) scores $< 275$ [35, 36], stricter scores $< 100$, or evaluating whole-genome reads, while unirradiated worms show no consistent outward signal (replicates differ in sign and are roughly one-fifth the irradiated contrast; Fig. 3b). Isolating the small PATC $\geq 275$ repeat stress test yields wide intervals and weak nominal signal ($p = 0.04\text{--}0.10$), confirming why germline tandem repeats must be stratified away from nucleosome estimates. All matched 1:8 real-genome null draws in both species stay calibrated inside the 2–8.5% target band (Fig. 3h), and post-hoc equal-depth subsampling and read-weighted checks confirm every cellular-versus-naked contrast remains positive and minor-groove-out despite coordinate saturation (Fig. 3i).

At population scale across 278 unique healthy plasma donors (294 FinaleDB libraries from Cristiano et al. [17] and Jiang et al. [18]), Corduroy captures fragment-level rotational cleavage geometry with single-library sensitivity (Fig. 3d–g; Supplementary Table S5). Rebuilding each individual's first-harmonic wave shows tight population synchrony: all 278 short-fragment (100–150 bp) 5′ end profiles align within $\pm 10^\circ$ of $0^\circ$ (circular SD $2.7^\circ$). By contrast, mononucleosomal midpoints (160–175 bp) show a sign-consistent ($98.9\%$ negative at $0^\circ$) but non-selective pattern (median $R_{\mathrm{nb}} = 1.11$, with only $25\%$ of individuals reaching $R_{\mathrm{nb}} \geq 2.0$; Supplementary Note 1). Short-end amplitude tracks short-fragment share rather than sequencing depth while fitted phase stays invariant across cohorts, and 16 longitudinal repeat pairs separate technical noise from modest (~27%) biological variance (Fig. 3f, g; Supplementary Table S5).

![Figure 3](../figures/fig3_crossphylum_cfdna.png)

### 2.4 Map-free translational core-versus-flank scoring and elongating RNA polymerase II

Purely rotational tests cannot distinguish whether a 10.3 bp motif sits tightly at the nucleosome core or reflects broader background structure around an active biological landmark. Corduroy's second pillar addresses this by sliding tapered quadratically detrended windows across a $\pm 250$ bp field (masking the central 41 bp footprint, $|x| > 20$ bp), contrasting core 10.3 bp spectral coherence against flanking linker zones after subtracting eight local sequence twins (Fig. 4a and Methods 4.4). As an orientation-consistency implementation check, reversing strand labels negates fitted outer phases along the mirror diagonal within $0.4^\circ$ across all 12 library-by-chromosome evaluations (Fig. 4b). Null calibration spans 2.5–9.5% across event counts and mask widths, while a planted 10 bp motif oracle confirms that masking 41 bp removes spurious central-motif coherence ($+0.096$ at 3 bp mask versus $-0.0001$ at 41 bp; Fig. 4f, g).

As positive biological validation on paired cellular-versus-naked chromatin datasets where rotational phasing on the held-out test chromosomes was already known prior to translational testing, both PFV retroviral integration ($+0.301$) and cellular UV CPD damage ($+0.0099$) exhibit significant positive core-minus-flank translational coherence on frozen held-out test chromosomes ($p \leq 0.001$, 999 permutations), replicating across development and validation partitions (Fig. 4c; Table 2).

We next applied Pillar 2 to precision nuclear run-on sequencing (PRO-seq) of elongating RNA polymerase II active sites across human gene bodies ($|x| > 20$ bp) in four libraries spanning K562 and DLD-1 cells from two independent laboratories [37, 38] (Fig. 4d; Table 2). Because gene bodies carry pronounced local nucleotide composition gradients, we built strand-oriented 7-mer-matched gene-body controls directly alongside each library. Comparison on development chromosomes demonstrates why 7-mer matching is essential: sequence-only pseudo-sites around nucleosome centres falsely trigger 10 bp periodicity in 20 of 20 draws against uniform controls, whereas strand-oriented 7-mer controls suppress false positives (0–1 of 20 draws) while leaving the biological PRO-seq excess virtually unchanged under 7-mer or 9-mer matching (Fig. 4e).

Consistent with prior map-based reports of nucleosome-associated RNA polymerase II stalling in yeast and *Drosophila* [39, 40], elongating Pol II 3′ ends exceed strand-oriented 7-mer-matched gene-body controls across every library and chromosome partition ($+0.0034$ to $+0.0083$ on held-out test chromosomes, all $p \leq 0.001$, 999 permutations; DLD-1 replicated across all three splits and K562 previously untested against 7-mer controls on held-out chromosomes; Fig. 4d; Table 2). Simultaneously, paired 7-mer-control null oracles on the same chromosomes remain flat ($p = 0.26\text{--}0.80$). This controlled contrast rules out local sequence composition bias up to 7-mers (and 9-mers on development chromosomes) as well as local flank background, and is consistent with nucleosome-associated rotational phasing, without directly proving physical histone contact or excluding intrinsic polymerase sequence or DNA-shape preferences extending beyond 7–9 bp (for example, conserved DNA-sequence-induced gene-body pausing [41]) absent a paired *in vitro* naked-DNA control. Underpowered paused polymerase subsets and unstable descriptive physical dyad overlays are excluded from inference (Supplementary Note 1; Supplementary Table S6).

![Figure 4](../figures/fig4_translational_pol2.png)

**Table 2 | Translational coherence (core minus flank) and pooled-signal diagnostics across chromosome partitions.**

| Pillar / analysis | Condition / model | Development est. | Validation est. | Held-out test est. | Test 95% CI | Test $p$ |
|---|---|---:|---:|---:|---|---|
| Translational coherence | PFV cells − naked DNA | +0.2482 | +0.2937 | +0.3014 | [+0.2558, +0.3487] | ≤ 0.001 |
| Translational coherence | UV CPD cells − naked DNA | +0.0080 | +0.0077 | +0.0099 | [+0.0075, +0.0119] | ≤ 0.001 |
| Translational coherence | PRO-seq K562 NHS − 7-mer ctrl | +0.0053 | +0.0051 (unif.) | +0.0068 | [+0.0040, +0.0098] | ≤ 0.001 |
| Translational coherence | PRO-seq K562 HS30 − 7-mer ctrl | +0.0041 | +0.0041 (unif.) | +0.0040 | [+0.0022, +0.0060] | ≤ 0.001 |
| Translational coherence | PRO-seq DLD-1 Parental − 7-mer ctrl | +0.0069 | +0.0062 | +0.0083 | [+0.0060, +0.0116] | ≤ 0.001 |
| Translational coherence | PRO-seq DLD-1 NELFC − 7-mer ctrl | +0.0033 | +0.0036 | +0.0034 | [+0.0021, +0.0049] | ≤ 0.001 |
| Assay GC bias | Chemical − MNase $\Delta\rho$ (block GC) | +0.1154 | +0.1327 | +0.1177 | [+0.1012, +0.1340] | ≤ 0.001 |
| Donor attribution | SBS17b Model A1 (technical only) $R^2_{\mathrm{het}}$ | 0.429 | 0.333 | 0.372 | — | ≤ 0.001 |
| Donor attribution | SBS17b Model A2 (+ composition) $R^2_{\mathrm{het}}$ | 0.822 | 0.738 | 0.628 | — | ≤ 0.001 |
| Donor attribution | SBS17b Model B (+ tumour/co-sig) $\Delta R^2_{\mathrm{het}}$ | +0.001 | +0.050 | −0.007 | — | 0.453 |

*Note: Translational and assay GC-bias permutation $p$-values use 999 draws ($p \leq 0.001$ floor); donor-attribution permutations use 1,000 draws ($p = 0.001$ floor; Model B development $p = 0.641$, validation $p = 0.003$). Term *unif.* denotes the uniform gene-body control evaluated in the earlier K562 validation run. Exploratory genomic compartments, PRO-seq 7-mer null oracles, underpowered paused PRO-seq subsets, descriptive physical overlays, and full heterogeneity intervals appear in Supplementary Table S6.*

### 2.5 Pooled diagnostics uncover assay GC bias and donor-level technical and composition confounding

Because pooling thousands of events can amplify subtle biases, Corduroy's third pillar pairs spatial block diagnostics with random-effects meta-regression (Fig. 5). Cutting each chromosome into 10 kb blocks reveals systematic assay-specific GC bias across independent nucleosome maps (Fig. 5a, b). Evaluating rank correlations under 999 circular chromosome rotations shifted by at least 5 Mb to preserve multi-megabase isochores, H4S47C chemical cleavage correlates positively with block GC whereas MNase cleavage correlates negatively on held-out test chromosomes ($\Delta\rho = +0.118$, $p \leq 0.001$), replicating across all three partitions (Fig. 5b, d; Table 2). Three secondary compartment annotations tagged explicitly as exploratory show the same direction near transcription start sites and CTCF sites while exonic contrast is driven by MNase (chemical $\rho = +0.005$, $p = 0.404$; Fig. 5c, d; Supplementary Table S6).

Applying Pillar 3 to somatic mutagenesis exposes an equally cautionary confounding pattern in SBS17b (Fig. 5e, f). Genuine between-donor rotational heterogeneity exists across the 150 test-chromosome donors meeting inclusion criteria ($I^2_{\mathrm{DL}} = 64.2\%$, $\tau^2 = 0.0264$, $p \leq 0.001$; permutation $I^2 = 50.7\%$ across all 277 donors), yet sequential meta-regression shows that technical sequencing covariates (Model A1) plus donor mutational sequence composition (Model A2) absorb 63% of held-out between-donor variance ($R^2_{\mathrm{het}} = 0.628$ alongside 0.738 validation and 0.822 development; Table 2). Adding tumour tissue type and co-occurring SBS17a or SBS18 burdens (Model B) produces inconsistent, non-replicating increments across partitions ($+0.001$ to $+0.050$ and $-0.007$; Table 2), supporting no biological tissue or mutational-mechanism claim in either direction (Fig. 5f).

![Figure 5](../figures/fig5_diagnostics_gc_donor.png)

---

## 3. Discussion

Corduroy demonstrates that both rotational minor-groove orientation and translational core-versus-flank chromatin coherence can be inferred across divergent biological systems—spanning human tumours, retroviral integrases, plasma cell-free DNA, *Drosophila*, and *C. elegans*—using a single compact template trained once on mouse embryonic stem cell chemical dyads [22]. Rather than tuning tissue-specific positioning predictors or relying on fragile single-locus calls, Corduroy treats chromatin geometry as a pooled statistical inference problem equipped with matched local sequence-twin subtraction, tapered core-versus-flank contrasts, and cluster-aware permutation tests.

Two biological and methodological implications emerge from this architecture. First, paired cellular-versus-naked benchmarks separate genuine *in vivo* nucleosomal protection from confounding sequence preference—exposing how naked-DNA UV (6-4) photoproducts create spurious 10.3 bp periodicity against a physical HeLa map while remaining flat under map-free projection. In human gene bodies lacking a paired *in vitro* naked-DNA partner, strand-oriented 7-mer matching removes sequence bias up to 7 bp that otherwise triggers false periodicity against uniform controls. Conversely, chemical cleavage and MNase reference dyads diverge monotonically across 10 kb GC isochores, while donor-level technical and sequence-composition covariates account for most between-donor variance in signature SBS17b, supporting no tissue or mutational-mechanism claim in either direction. Second, single-template transfer across divergent metazoan phyla [15, 34] is consistent with a conserved sequence language of histone–DNA minor-groove bending readable even in unmapped compartments such as rare non-CpG germline variants [19].

Equally important are the boundaries established by systematic negative tests documented alongside our main results (Supplementary Note 1; Supplementary Table S7). We rule out single-window phase-unknown nucleosome calling because non-periodic lag-5 poly(dA:dT) runs drive apparent autocorrelation baselines on MNase maps while true 10.3 bp cross-spectral power collapses under split-window null cross-fitting. We also exclude discrete subgroup clustering on pooled mutational signatures (zero of 35 tested subgroup structures replicated), uncalibrated categorical translational labels that yield 14–25% null false positives, five candidate transcription factor binding maps screened from 20 factors that failed held-out validation, G-quadruplex maps sensitive to footprint masking, and 25 bp binned repair data aliased near nucleosome periodicity. As a result, Corduroy ships exclusively with its three validated endpoints (rotational scan, translational scoring, and heterogeneity/GC decomposition) plus dyad symmetry checking (overlay and check-dyads).

Practical limitations define clear scope boundaries for users. Pooled inference requires roughly 5,000 events for strong 10% modulations and up to 100,000 events for subtle 2% shifts, and unique 50-mer mappability plus tandem-repeat exclusion restrict evaluable human autosomes to roughly one-third of whole 147 bp windows (Methods 4.1). All human physical dyad validations rely on a single interphase HeLa H4S47C cleavage map [23], and the *in vivo* PRO-seq translational demonstration remains observational absent a paired *in vitro* naked-DNA elongation control. Within these explicit boundaries, Corduroy provides a fast, reproducible command-line and Python framework for multi-locus chromatin geometry across mapped and unmapped genomes alike.

---

## 4. Methods

### 4.1 Chromosome partitions, mappability masking, and spatial thinning

Human analyses partition autosomes into three disjoint chromosome groups: development chromosomes (chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22), frozen held-out validation chromosomes (chr4, chr6, chr12, chr14, chr18, chr21), and frozen held-out test chromosomes (chr2, chr8, chr10, chr16, chr20). Every candidate site must satisfy whole-window unique 50-mer mappability (Umap $k$50 = 1.0) [42] across all bases of the target evaluation window ($[{-73}, +73]$ bp for rotational analysis; $[{-250}, +250]$ bp for translational analysis) and must contain zero bases overlapping UCSC Tandem Repeats Finder intervals [43] or ambiguous N bases. Because human autosomal windows pass whole-147 bp masking across ~33.2% of test chromosome length, repeat-heavy strata such as *C. elegans* germline PATC repeats [35, 36] are stratified explicitly. Events within each dataset and chromosome are greedily thinned with minimum spacing 200 bp (400 bp for 501 bp translational windows when specified) to limit local clustering prior to matching.

### 4.2 Masked-support weighted GLS, Kirchhoff rank-12 projection, and 1:8 K-twins

Given an oriented 147 bp sequence around event $i$ (centred at integer position $x = 0$, or half-integer $x = \pm 0.5$ for dinucleotide-bridged UV photoproducts and transposon cut sites), dinucleotide step indicators are encoded on the 146 base-step grid $t \in \{{-72.5}, \dots, +72.5\}$. Bases within $\pm M$ bp of the central event (default $M = 5$ bp for point mutations and fragments; $M = 6$ bp for bridged lesions; $M = 12$ bp for integrases; $M = 20$ bp for 41 bp RNA Pol II footprints) are masked to prevent direct mutagen sequence preference from biasing phase estimation.

On the surviving unmasked support $U$, Corduroy evaluates weighted generalised least squares across a 63-frequency grid $f \in [1/16, 1/6]\ \mathrm{bp}^{-1}$ covering the ~10.3 bp nucleosome band ($f_0 = 1/10.3\ \mathrm{bp}^{-1}$) and flanking sidebands [44], jointly orthogonalising harmonic cosines and sines against an intercept and linear–quadratic trend:

$$\mathbf{P}(f) = (\mathbf{X}_U^\top \mathbf{X}_U)^{-1} \mathbf{X}_U^\top, \qquad \mathbf{X}_U = [1,\ t_U,\ t_U^2,\ \cos(2\pi f t_U),\ \sin(2\pi f t_U)]$$

Let $\mathbf{W}_{12} \in \mathbb{C}^{16 \times 1}$ denote the frozen rank-12 spectral eigenvector weighting the 16 dinucleotides extracted once from mouse embryonic stem cell H4S47C dyads [22]. Intuitively, projecting dinucleotide step indicators through $\mathbf{W}_{12}$ cancels global base-composition drift and combines minor-groove bending propensity across all 16 dinucleotides without using target-species nucleosome positions. Each event yields complex spectral projections $z_i(f)$.

For each event $i$, Corduroy searches the identical chromosome, whole-window mask, and strand-consistent central trinucleotide pool at distance 200–500 bp (expanding adaptively to 200–1,500 bp only if zero twins fall inside 200–500 bp), sampling up to $K = 8$ twins without replacement and enforcing minimum spacing between twins. Differencing produces the locally balanced residual:

$$d_i(f) = z_i(f) - \frac{1}{K_{\mathrm{eff}}} \sum_{k=1}^{K_{\mathrm{eff}}} z_{i,k}(f)$$

Because shared local twins break individual symmetry ($d_i \neq_d -d_i$ when $K > 1$), hypothesis testing aggregates $d_i(f)$ into macro-cluster sums $S_1(f)$ across 10 kb genomic blocks or donors. Spectral selectivity is quantified by the narrowband ratio:

$$R_{\mathrm{nb}} = \frac{\max_{f \in \mathrm{on}} |S_1(f)|}{\max_{f \in \mathrm{sb}} |S_1(f)|}$$

with joint significance requiring both macro-cluster Rademacher sign-flip family-wise error $p_{\mathrm{FWER}} \leq 0.05$ (999 flips) and $R_{\mathrm{nb}} \geq 2.0$.

### 4.3 Symmetry-checked expectation-normalised physical dyad overlay

Physical validation (overlay and check-dyads) evaluates pooled event rates relative to $-1$ bp symmetry-corrected HeLa interphase H4S47C dyads [23] on whole-147 bp unmasked windows. For an event–dyad separation $d \in [{-73}, +73]$, observed event counts are normalised against expected counts induced by the background sequence context around those identical dyads under trinucleotide or 7-mer expectation. Because authentic nucleosome dyads form $\mathrm{C}_2$ palindromic axes, weak/strong (AT versus GC) dinucleotide modulation around true dyads must peak at $0^\circ$ or $\pm 180^\circ$. The shift verification evaluates phases across $-2$, $-1$, $0$, $+1$, and $+2$ bp shifts and flags any coordinate offset exceeding $15^\circ$ from the symmetry axis (correcting the HeLa dyads from $+145.2^\circ$ to $-179.8^\circ$).

### 4.4 Coherent translational core-versus-flank scoring and paired block inference

For translational Pillar 2, sequences spanning $[{-250}, +250]$ bp are evaluated across overlapping 80 bp Hann-tapered windows stepped every 5 bp from $-200$ to $+200$ bp (window centres within 65 bp assigned to the core zone, window centres within 105–195 bp assigned to flanks, and central $\pm M$ bp masked). Within each sliding window, quadratic trends are removed and complex projections at 10.3 bp and flanking sidebands (7.5 bp and 15 bp) are computed along the mouse template direction before subtracting up to $K = 8$ local matched twins separated by 600–2,000 bp (Methods 4.2):

$$p_{\mathrm{coh,cmf}} = \overline{S_{\mathrm{coh}}(\mathrm{core})} - \overline{S_{\mathrm{coh}}(\mathrm{flanks})}$$

Intuitively, a positive $p_{\mathrm{coh,cmf}}$ score indicates that 10.3 bp helical modulation is concentrated near the event, where a nucleosome would sit, rather than persisting across surrounding linkers. Paired comparisons align macro-blocks across conditions and estimate cluster-bootstrap 95% confidence intervals alongside paired sign-swap permutation $p$-values (999 draws; minimum attainable floor $p \leq 0.001$).

### 4.5 Between-donor heterogeneity and circular chromosome-shift diagnostics

Pillar 3 quantifies pooling heterogeneity across donors or 10 kb macro-blocks using macro-block cluster sums projected onto the cohort phase axis. Donor-level between-study heterogeneity $\tau^2_{\mathrm{DL}}$ is estimated via DerSimonian–Laird random effects [45] across donors contributing at least 10 matched pairs across at least two macro-blocks, alongside permutation $I^2$ (999 draws). Sequential weighted meta-regression partitions variance explained ($R^2_{\mathrm{het}} = 1 - \tau^2_{\mathrm{resid}}/\tau^2_{\mathrm{null}}$) across technical covariates (Model A1), mutation sequence-composition covariates (Model A2), and biological tumour-type and co-signature terms (Model B), tested via 1,000-permutation significance bounds.

For genomic block diagnostics comparing physical chemical cleavage and MNase rotational amplitudes across 10 kb blocks, Spearman rank correlations with block GC content, near-TSS share, exonic share, and CTCF-site overlap are tested against 999 circular chromosome rotations shifted by at least 5 Mb (preserving long-range GC isochores), with 95% confidence intervals computed via 5 Mb block bootstrap (500 resamples).

### 4.6 Datasets, coordinate conventions, and released Corduroy CLI/API

All analyses use frozen public sequence and functional datasets across seven biological domains—chemical and MNase nucleosome maps [20, 22, 23], somatic cancer signatures [8], retroviral and transposase insertions [11, 12, 31, 32], human and cross-phylum ultraviolet damage [13–15, 34], healthy plasma cell-free DNA cohorts [16–18], expanded 1000 Genomes variants [19], and PRO-seq elongation libraries [37, 38]—alongside negative-control comparators [46–51], with complete accessions and coordinate conventions catalogued in Supplementary Table S7.

The released Python and Rust package (corduroy v1.1.0) exposes the three validated endpoints plus physical overlay utilities (scan, translational, decompose, overlay, and check-dyads), placing exploratory mixture fitting inside the experimental module without altering the compiled Rust extension.

---

## Code and Data Availability

The complete Corduroy Rust/Python package, plotting scripts, reported endpoint runners, and documentation are publicly available under an MIT licence at `https://github.com/ojr-projects/weft-phase`. All genomic sequence tracks and functional datasets derive from the public GEO, PCAWG, FinaleDB, and 1000 Genomes accessions catalogued in Supplementary Table S7. Within the repository, primary result summaries reside under `results/` (rotational, cross-phylum, cell-free DNA, and runtime benchmark JSONs) and `investigations/structural_decomposition/results/` (translational and heterogeneity endpoint JSONs for the development, held-out validation, and held-out test chromosome partitions).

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

[15] Morledge-Hampton, B., Selvam, K., Chauhan, M., Goodman, A. G., & Wyrick, J. J. (2025). Ultraviolet damage and repair maps in *Drosophila* reveal the impact of domain-specific changes in nucleosome repeat length on repair efficiency. *Genome Research* **35**(2), 257–267. https://doi.org/10.1101/gr.279605.124

[16] Zheng, H., Zhu, M. S., & Liu, Y. (2021). FinaleDB: a browser and database of cell-free DNA fragmentation patterns. *Bioinformatics* **37**(16), 2502–2503. https://doi.org/10.1093/bioinformatics/btaa999

[17] Cristiano, S. et al. (2019). Genome-wide cell-free DNA fragmentation in patients with cancer. *Nature* **570**, 385–389. https://doi.org/10.1038/s41586-019-1272-6

[18] Jiang, P. et al. (2015). Lengthening and shortening of plasma DNA in hepatocellular carcinoma patients. *Proceedings of the National Academy of Sciences* **112**(11), E1317–E1325. https://doi.org/10.1073/pnas.1500076112

[19] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**(18), 3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004

[20] Gaffney, D. J. et al. (2012). Controls of nucleosome positioning in the human genome. *PLOS Genetics* **8**(11), e1003036. https://doi.org/10.1371/journal.pgen.1003036

[21] Brogaard, K., Xi, L., Wang, J.-P., & Widom, J. (2012). A map of nucleosome positions in yeast at base-pair resolution. *Nature* **486**, 496–501. https://doi.org/10.1038/nature11142

[22] Voong, L. N. et al. (2016). Insights into nucleosome organization in mouse embryonic stem cells through chemical mapping. *Cell* **167**(6), 1555–1570.e15. https://doi.org/10.1016/j.cell.2016.10.049

[23] Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* **22**(5), 738–765. https://doi.org/10.1038/s44320-026-00192-y

[24] Chen, H. et al. (2026). Genome-wide rotational and translational phasing of nucleosomes with human transcription factors. *Molecular Cell* **86**(14), 2722–2738.e28. https://doi.org/10.1016/j.molcel.2026.06.019

[25] Zhang, Y. et al. (2009). Intrinsic histone–DNA interactions are not the major determinant of nucleosome positions in vivo. *Nature Structural & Molecular Biology* **16**(8), 847–852. https://doi.org/10.1038/nsmb.1636

[26] Struhl, K., & Segal, E. (2013). Determinants of nucleosome positioning. *Nature Structural & Molecular Biology* **20**(3), 267–273. https://doi.org/10.1038/nsmb.2506

[27] Xi, L., Fondufe-Mittendorf, Y., Xia, L., Flatow, J., Widom, J., & Wang, J.-P. (2010). Predicting nucleosome positioning using a duration Hidden Markov Model. *BMC Bioinformatics* **11**, 346. https://doi.org/10.1186/1471-2105-11-346

[28] Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A., & López-Bigas, N. (2016). Nucleotide excision repair is impaired by binding of transcription factors to DNA. *Nature* **532**, 264–267. https://doi.org/10.1038/nature17661

[29] Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J., & Roberts, S. A. (2018). Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* **14**(11), e1007823. https://doi.org/10.1371/journal.pgen.1007823

[30] Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C., & Bushman, F. D. (2007). HIV integration site selection: analysis by massively parallel pyrosequencing reveals association with epigenetic modifications. *Genome Research* **17**(8), 1186–1194. https://doi.org/10.1101/gr.6286907

[31] Pathak, R. et al. (2026). Relationship between the distribution of LEDGF along genes and positions of HIV-1 DNA integration. *mBio* **17**(4), e00090-26. https://doi.org/10.1128/mbio.00090-26

[32] Hickman, A. B. et al. (2025). Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* **16**, 458. https://doi.org/10.1038/s41467-024-55784-9

[33] Mao, P., Smerdon, M. J., Roberts, S. A., & Wyrick, J. J. (2016). Chromosomal landscape of UV damage formation and repair at single-nucleotide resolution. *Proceedings of the National Academy of Sciences* **113**(32), 9057–9062. https://doi.org/10.1073/pnas.1606667113

[34] Kose, C., Azgari, C., Lindsey-Boltz, L. A., Adebali, O., & Sancar, A. (2025). Chromatin context shapes DNA damage formation and nucleotide excision repair dynamics in *Caenorhabditis elegans*. *Nucleic Acids Research* **53**(20), gkaf1080. https://doi.org/10.1093/nar/gkaf1080

[35] Fire, A., Alcazar, R., & Tan, F. (2006). Unusual DNA structures associated with germline genetic activity in *Caenorhabditis elegans*. *Genetics* **173**(3), 1259–1273. https://doi.org/10.1534/genetics.106.057364

[36] Frøkjær-Jensen, C. et al. (2016). An abundant class of non-coding DNA can prevent stochastic gene silencing in the *C. elegans* germline. *Cell* **166**(2), 343–357. https://doi.org/10.1016/j.cell.2016.05.072

[37] Vihervaara, A. et al. (2017). Transcriptional response to stress is pre-wired by promoter and enhancer architecture. *Nature Communications* **8**, 255. https://doi.org/10.1038/s41467-017-00151-0

[38] Aoi, Y. et al. (2020). NELF regulates a promoter-proximal step distinct from RNA Pol II pause-release. *Molecular Cell* **78**(2), 261–274.e5. https://doi.org/10.1016/j.molcel.2020.02.014

[39] Churchman, L. S., & Weissman, J. S. (2011). Nascent transcript sequencing visualizes transcription at nucleotide resolution. *Nature* **469**, 368–373. https://doi.org/10.1038/nature09652

[40] Weber, C. M., Ramachandran, S., & Henikoff, S. (2014). Nucleosomes are context-specific, H2A.Z-modulated barriers to RNA polymerase. *Molecular Cell* **53**(5), 819–830. https://doi.org/10.1016/j.molcel.2014.02.014

[41] Gajos, M., Jasnovidova, O., van Bömmel, A., Freier, S., Vingron, M., & Mayer, A. (2021). Conserved DNA sequence features underlie pervasive RNA polymerase pausing. *Nucleic Acids Research* **49**(8), 4402–4420. https://doi.org/10.1093/nar/gkab208

[42] Karimzadeh, M., Ernst, C., Kundaje, A., & Hoffman, M. M. (2018). Umap and Bismap: quantifying genome and methylome mappability. *Nucleic Acids Research* **46**(20), e120. https://doi.org/10.1093/nar/gky677

[43] Benson, G. (1999). Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* **27**(2), 573–580. https://doi.org/10.1093/nar/27.2.573

[44] Thomson, D. J. (1982). Spectrum estimation and harmonic analysis. *Proceedings of the IEEE* **70**(9), 1055–1096. https://doi.org/10.1109/PROC.1982.12433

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

Several candidate methods, held-out evaluations, and biological hypotheses failed internal or held-out validation checks and are documented here in full:

#### 1. Re-evaluation of held-out chromosomes and failed pooled midpoint arm
Human held-out test chromosomes were first evaluated using 1:1 local matched controls; the 1:8 rotational results reported in Table 1 and Supplementary Table S3 represent a subsequent re-evaluation of those identical held-out chromosomes (by contrast, all translational and heterogeneity analyses in Table 2 were evaluated on held-out chromosomes once, at first look). Four weaker periodic cancer signatures (SBS5, SBS12, SBS18, and SBS40) that failed the detection rule under 1:1 controls passed on re-evaluation with 1:8 controls. Separately, pooled mononucleosome midpoints (160–175 bp) failed held-out validation and were excluded from primary detection: on test chromosomes, only one of three pooled libraries passes the narrowband threshold, and across 278 individual healthy donors median narrowband ratio stays below threshold ($R_{\mathrm{nb}} = 1.11$; 25% of individuals reach $R_{\mathrm{nb}} \geq 2.0$), indicating a sign-consistent but non-selective signal.

#### 2. Single-window phase-unknown calling and cross-spectral autocorrelation
Phase-invariant cross-spectral power collapses under split-window null cross-fitting (cross-fit RMS $0.0016$ versus raw Rayleigh artefact $0.887$), and unstratified lag autocorrelation on experimental MNase maps owes most discrimination to non-periodic lag-5 poly(dA:dT) composition drift rather than 10.3 bp phasing. Corduroy therefore operates on pooled event sets and rejects single-locus nucleosome calling.

#### 3. Coordinate and post-evaluation genome-build corrections
Published human HeLa interphase H4S47C dyads [23] exhibited a $+145.2^\circ$ weak/strong dinucleotide phase around the annotated centre; shifting coordinates by $-1$ bp was applied prior to held-out testing to restore exact twofold symmetry ($-179.8^\circ$). Separately, a genome-build mismatch mapping GSE119249 human UV CPD coordinates [14] against hg19 rather than hg38 was discovered and corrected via liftover after initial evaluation of the held-out test chromosomes ($Z = 0.59$ at $p = 0.71$ before correction versus $Z = 37.50$ at $p \leq 0.001$ after correction).

#### 4. Excluded rotational comparators
Twenty direct transcription factor binding maps from UniBind [46] (motivated by reported transcription-factor–nucleosome rotational preferences [24, 47]) were screened; five candidate factors evaluated on held-out validation chromosomes did not replicate (0/5 passed). Experimental G-quadruplex maps (GSE133379) [48] were null once masked to radius 20 bp, 25 bp binned excision-repair sequencing (GSE67941) [49] introduced artificial aliasing inside the ~10.3 bp band, and TOP2 (GSE136943) [50] and meiotic SPO11 (GSE84689) [51] double-strand breaks showed no selective 10.3 bp rotational signal.

#### 5. Disqualified translational diagnostics and mixture models
Categorical translational calls produced 14–25% false-positive rates on real-genome nulls, unoriented superhelical-location mixture models collapsed when 20% positioned sites were mixed with 80% positional jitter, and discrete Gaussian mixture clustering failed cross-partition replication (0/35 tested subgroup structures replicated), confirming that pooling heterogeneity varies continuously across donors rather than falling into discrete subtypes.

#### 6. PRO-seq paused subsets and descriptive dyad overlays
Across held-out test chromosomes, promoter-proximal paused Pol II subsets carry small sample sizes ($n = 1,400\text{--}1,715$ matched pairs) with wide confidence intervals straddling zero (including nominal $p = 0.032$ in K562 non-heat-shock and $p = 0.029$ in DLD-1 NELF-C degron), making them uninformative as negative controls. Similarly, descriptive analytical 7-mer-normalised overlays around physical HeLa dyads vary unstably across libraries and splits ($R_{\mathrm{nb}} = 0.90\text{--}12.02$ on held-out test chromosomes, with $p = 0.048\text{--}0.286$ against a 20-draw empirical permutation floor; at most 1 of 20 pseudo-7-mer control draws passes the periodicity rule; Supplementary Table S6) and are excluded from inference.

#### 7. Cross-phylum and chemical-channel sensitivities
*C. elegans* germline PATC repeats [35, 36] show wide intervals and weak nominal signal ($p = 0.04\text{--}0.10$ under 1:8 matching); equal-depth read subsampling and read-weighted sensitivity tests confirm that unique-site collapsing does not induce false cross-phylum positivity; and single TA–AT step projections were replaced by the full 16-dinucleotide projector after failing narrowband selectivity.

---

### Supplementary Table S1 | Paired 1:8 versus 1:1 local control comparison on held-out validation chromosomes and version comparison on held-out test chromosomes.

| Arm | Clustering unit | Val $n$ | Val $Z$ (1:1) | Val $Z$ (1:8) | Val CI width (1:1 → 1:8, °) | Test pair ratio | Test CI narrowing |
|---|---|---:|---:|---:|---:|---:|---:|
| MLV integration (K562) | 10 kb blocks | 13,781 | 7.14 | 10.58 | 21.8 → 14.2 | ×0.99 | ×1.24 |
| PFV integration (cells) | 10 kb blocks | 19,464 | 19.27 | 25.06 | 7.9 → 6.0 | ×0.98 | ×1.30 |
| UV CPD (A375 cells) | 10 kb blocks | 75,579 | 9.78 | 13.27 | 15.1 → 12.3 | ×7.2 | ×3.03 (CI; SNR ×3.09) |
| UV CPD (GM12878) | 10 kb blocks | 76,025 | 9.71 | 12.70 | 16.5 → 12.4 | — | — |
| cfDNA short 5′ ends | 10 kb blocks | 69,796 | 8.80 | 10.63 | 17.0 → 13.9 | — | — |
| Germline rare non-CpG | 10 kb blocks | 70,965 | 4.02 | 4.18 | 42.9 → 39.2 | — | — |
| SBS7a (UV melanoma) | Donor groups | 103,715 | 6.40 | 6.53 | 9.3 → 6.8 | ×9.7 | ×4.07 |
| SBS17b (5-FU / ROS) | Donor groups | 102,657 | 8.22 | 8.24 | 2.4 → 2.1 | — | — |
| SBS5 (clock-like) | Donor groups | 107,568 | 7.03 | 7.88 | 20.5 → 18.1 | — | Passed at 1:8 |
| SBS40 (clock-like) | Donor groups | 108,264 | 5.11 | 6.39 | 27.2 → 18.3 | — | Passed at 1:8 |
| SBS18 (oxidative) | Donor groups | 20,089 | 5.77 | 6.33 | 22.0 → 19.3 | — | Passed at 1:8 |
| SBS12 (liver unknown) | Donor groups | 6,318 | 3.86 | 4.22 | 24.3 → 17.5 | — | Passed at 1:8 |

*Note: On validation chromosomes, MLV 1:8 vs. 1:1 on identical events narrows the phase CI ×1.54. For A375 UV CPD across software versions, ×3.03 measures phase CI narrowing whereas ×3.09 measures SNR rise in Fig. 1e.*

---

### Supplementary Table S2 | Real-genome null calibration designs (matching Fig. 1f) and dyad symmetry check.

| Design | Control band (bp) | Replicates | Mean $n$ | $K = 1$ FPR | $K = 8$ FPR | Notes |
|---|---|---:|---:|---:|---:|---|
| Block flips ($M = 5$) | 200–500 | 200 | 1,788 | 4.0% | 3.5% | Primary macro-block design |
| Block flips, adaptive fallback | 200–1,500 | 200 | 1,975 | 3.5% | 3.5% | Sparse fallback calibrated |
| Block flips, twins ≥ 150 bp apart | 200–500 | 200 | 1,788 | 10.0% | 9.0% | Upper end of calibrated range |
| Block flips, twins ≥ 150 bp (repeat) | 200–500 | 400 | 895 | 4.8% | 4.0% | 400-replicate verification |
| Donor flips ($D = 120$) | 200–500 | 200 | 1,788 | 4.0% | 3.0% | Multi-cohort tumour scale |
| Donor flips ($D = 25$) | 200–500 | 200 | 1,788 | 5.5% | 8.0% | Small-cohort donor clusters |
| Unmasked controls (~2k events) | 200–500 | 100 | 1,990 | 5.0% | 5.0% | Unmasked control check |
| Unmasked controls (~20k events) | 200–500 | 20 | 19,901 | 5.0% | 15.0% | Unmasked 20-run check |
| Overlapping stride-10, per-event flips | 200–500 | 80 | — | 48.8% | 63.8% | Failing naive permutation oracle |
| HeLa dyad shift check (0 → −1 → −2 bp) | — | 1 | 612,876 | — | — | +145.2° → −179.8° → −144.8° |

*Note: Additional secondary calibration runs ($M = 12$ integrase mask: 2.5% and 4.5%; high-$N$ 20-replicate block flips: 0.0% and 0.0%; CpG fallback: 5.0% and 4.0%) likewise remained calibrated.*

---

### Supplementary Table S3 | Complete cancer signature panel and germline strata (1000 Genomes).

| Arm / stratum | Held-out test $n$ | Test $R_{\mathrm{nb}}$ (16-dinuc) | Test phase (°) | Test $p$ | Status |
|---|---:|---:|---:|---:|---|
| SBS1 (5mC deamination) | 104,109 | 5.22 | +4.1 | ≤ 0.001 | Pass (projection only) |
| SBS4 lung (non-PCAWG) | 49,765 | 3.98 | +3.0 | ≤ 0.001 | Pass (dyad overlay null) |
| SBS4 liver (ICGC) | 3,380 | 2.25 | −11.1 | 0.032 | Marginal ($p = 0.032$; dyad overlay null) |
| SBS5 (clock-like) | 373,434 | 22.16 | +178.0 | ≤ 0.001 | Pass (passed at 1:8) |
| SBS7a (UV melanoma) | 1,065,581 | 11.80 | +0.5 | ≤ 0.001 | Pass |
| SBS7c (UV melanoma) | 29,244 | 18.78 | +8.3 | ≤ 0.001 | Pass |
| SBS7d (UV melanoma) | 15,778 | 3.99 | +4.3 | ≤ 0.001 | Pass (projection only) |
| SBS12 (liver unknown) | 5,213 | 19.71 | −175.3 | ≤ 0.001 | Pass (passed at 1:8) |
| SBS17a (5-FU / ROS) | 34,875 | 17.88 | −179.4 | ≤ 0.001 | Pass |
| SBS17b (5-FU / ROS) | 101,720 | 17.52 | +179.8 | ≤ 0.001 | Pass |
| SBS18 (oxidative) | 21,330 | 8.45 | +177.2 | ≤ 0.001 | Pass (passed at 1:8) |
| SBS40 (clock-like) | 140,390 | 7.46 | −177.2 | ≤ 0.001 | Pass (passed at 1:8) |
| SBS2 / SBS13 (APOBEC) | 45,088 / 46,092 | 0.05 / 0.27 | +146.4 / −166.0 | 0.83 / 0.36 | Flat negative control |
| 1000G chr20 rare non-CpG (AC = 2–5) | 57,172 | 11.81 | +157.1 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 AC = 1 non-CpG | 64,014 | 4.86 | +169.2 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 common non-CpG (AF ≥ 5%) | 24,341 | 2.50 | −159.6 | ≤ 0.001 | Pass (projection only) |
| 1000G chr20 rare CpG (AC = 2–5) | 24,188 | 9.21 | −6.4 | ≤ 0.001 | Pass (200–1,500 fallback) |

*Note: Floor $p$-values ($p \leq 0.001$) reflect 999 cluster-level Rademacher permutations. Fig. 1a lists 34 held-out test datasets (scoring PFV and A375 UV cellular and naked-DNA arms individually), whereas Fig. 2e pairs cellular and naked datasets into 32 combined arms.*

---

### Supplementary Table S4 | Cross-phylum UV CPD sensitivity strata and equal-depth validation.

| Species | Stratum / comparison | Control contrast | Signed $\Delta(0^\circ)$ or $d$ | 95% CI | $p$ | Notes |
|---|---|---|---:|---|---:|---|
| *D. melanogaster* | 0 h UV Rep 1 vs. naked DNA | 6-mer 1:8 ($K_{\mathrm{eff}} \approx 1.8$, 200–1,500 bp) | +0.165 | [+0.150, +0.181] | ≤ 0.001 | Aligned $+6.5^\circ$ vs. S2 MNase |
| *D. melanogaster* | 0 h UV Rep 2 vs. naked DNA | 6-mer 1:8 ($K_{\mathrm{eff}} \approx 1.8$, 200–1,500 bp) | +0.106 | [+0.091, +0.122] | ≤ 0.001 | Null calibrated (2–8.5%) |
| *D. melanogaster* | Equal-depth subsampled Rep 1 | 6-mer 1:1 (post-hoc) | 0.169 (abs.) | [0.148, 0.189] | ≤ 0.001 | Saturation invariant |
| *C. elegans* | PATC < 275 (Rep 1 / Rep 2 vs. naked) | 6-mer 1:8 ($K_{\mathrm{eff}} \approx 2.5$, 200–1,500 bp) | +0.108 / +0.080 | [+0.090, +0.124] / [+0.063, +0.099] | ≤ 0.001 | Both reps replicate |
| *C. elegans* | PATC $\geq 275$ (repeat stress test) | 6-mer 1:8 ($K_{\mathrm{eff}} \approx 3.5$) | +0.183 / +0.262 | [−0.037, +0.398] / [+0.027, +0.500] | 0.04–0.10 | Germline repeat confound |
| *C. elegans* | Unirradiated vs. naked (PATC < 275) | 6-mer 1:8 | +0.014 / −0.024 | [−0.003, +0.032] / [−0.042, −0.005] | 0.064 / 0.996 | No consistent outward signal |

*Note: Cross-phylum floor $p$-values ($p \leq 0.001$) reflect 999 macro-block swap permutations (one-sided outward contrast for unirradiated Rep 2 yields $p = 0.996$ outward, $p = 0.011$ two-sided).*

---

### Supplementary Table S5 | Population-scale healthy plasma cell-free DNA cohorts ($D = 278$ unique individuals).

| Cohort / fragment class | Libraries / donors | Mean $0^\circ$ projection | Circular mean (°) | Circular SD (°) | Fraction minor groove out | Notes |
|---|---:|---:|---:|---:|---:|---|
| Combined short ends (100–150 bp) | 278 donors (294 libs) | +0.195 | +0.33 | 2.73 | 100.0% (278/278 within $\pm 10^\circ$) | Median $R_{\mathrm{nb}} = 8.25$ |
| Combined mononucleosome midpoints (160–175 bp) | 278 donors | −0.045 | — (98.9% $< 0$ at $0^\circ$) | — | 1.1% (98.9% minor groove in) | Non-selective (median $R_{\mathrm{nb}} = 1.11$; 25% $\geq 2.0$) |
| Cristiano et al. vs. Jiang et al. phase | 246 vs. 32 donors | — | +0.33 vs. +0.35 | — | — | Phase $p = 0.91$; $r = 0.58$ short share |
| Repeat pairs (technical noise split) | 16 pairs | Technical SD 0.011 | Median $|\Delta\phi| = 2.88^\circ$ | — | — | Biological variance share ~27% |

*Note: Combined Cristiano et al. counts reflect 246 unique FinaleDB healthy donor identifiers (versus 245 reported in the primary study); cross-cohort phase permutations use 999 draws.*

---

### Supplementary Table S6 | Cross-partition translational controls, exploratory compartments, descriptive dyad overlays, and heterogeneity details.

| Analysis / subset | Partition | Sample size ($n$ or blocks) | Estimate | 95% CI | $p$ | Classification |
|---|---|---:|---:|---|---:|---|
| PRO-seq K562 NHS paused | Held-out test | 1,400 | +0.0152 | [−0.0070, +0.0496] | 0.032 | Underpowered (excluded) |
| PRO-seq K562 HS30 paused | Held-out test | 1,422 | −0.0012 | [−0.0186, +0.0242] | 0.835 | Underpowered (excluded) |
| PRO-seq DLD-1 Parental paused | Held-out test | 1,441 | −0.0005 | [−0.0264, +0.0283] | 0.943 | Underpowered (excluded) |
| PRO-seq DLD-1 NELFC paused | Held-out test | 1,715 | +0.0129 | [−0.0069, +0.0394] | 0.029 | Underpowered (excluded) |
| PRO-seq 7-mer control null oracle | Held-out test | 4 libraries | −0.0002 to −0.00004 | — | 0.26–0.80 | Null control calibrated |
| Descriptive physical dyad overlays (4 libs) | Held-out test | 133,157 dyads | $R_{\mathrm{nb}} = 0.90\text{--}12.02$ | — | 0.048–0.286 (20-draw) | Descriptive only |
| GC bias, near TSS | Held-out test | 36,610 blocks | $\Delta\rho = +0.0390$ | [+0.0223, +0.0541] | ≤ 0.001 | Exploratory |
| GC bias, exonic | Held-out test | 36,610 blocks | $\Delta\rho = +0.0306$ ($\rho_{\mathrm{chem}} = +0.005$) | [+0.0147, +0.0475] | $\Delta\rho \leq 0.001$; chem $0.404$ | Exploratory |
| GC bias, CTCF-bound | Held-out test | 36,610 blocks | $\Delta\rho = +0.0308$ | [+0.0175, +0.0450] | ≤ 0.001 | Exploratory |
| SBS17b between-donor $\tau^2$ | Held-out test | 150 valid donors | $\tau^2 = 0.0264$ ($I^2_{\mathrm{DL}} = 64.2\%$) | [0.0120, 0.0433] | ≤ 0.001 | 277-donor perm. $I^2 = 50.7\%$ |
| SBS17b Model B (+ tumour/co-sig) | Development / validation / held-out test | 180 / 156 / 150 donors | +0.0013 / +0.0497 / −0.0069 | — | 0.641 / 0.003 / 0.453 | Inconsistent (no bio claim) |

*Note: Floor $p$-values ($p \leq 0.001$) reflect 999 permutations for PRO-seq and GC bias and 1,000 permutations for SBS17b meta-regression; descriptive PRO-seq dyad overlays use an empirical 20-draw pseudo-7-mer floor ($p = 0.048$).*

---

### Supplementary Table S7 | Public accessions, coordinate conventions, and excluded negative-control benchmarks.

| Dataset / benchmark | Public accession / source | Genome & event centre | Outcome in Corduroy | Reference |
|---|---|---|---|---|
| Mouse ESC H4S47C dyads | GSE82127 | mm9 / mm10 → 16-dinuc rank-12 | Primary frozen template | [22] |
| Human HeLa H4S47C dyads | GSE296340 | hg38 (−1 bp symmetry-adjusted) | Primary human physical reference | [23] |
| Human LCL MNase dyads | GSE36979 | hg38 | Assay GC-bias comparator | [20] |
| PCAWG / non-PCAWG cancer signatures | ICGC / PCAWG | hg38 integer SNV | 12/14 periodic; 2 flat controls | [8] |
| Retroviral PFV & MLV / piggyBat / HIV-1 | GSE97973 / SRS392021 (Sultana2019 mirror) / GSE245531 / GSE279615 | hg38 half-int / int | PFV & MLV pass; HIV-1 broadband | [11, 12, 32, 31] |
| Human UV CPD & (6-4)PP | GSE119249 / GSE98025 | hg38 half-int | A375 & GM12878 cellular CPD pass; GM12878 naked (6-4)PP flat | [13, 14] |
| Cross-phylum *Drosophila* & *C. elegans* UV | GSE267055 / GSE280347 | dm6 / ce11 half-int | Both transfer without retraining | [15, 34] |
| Healthy human plasma cfDNA | FinaleDB (Cristiano / Jiang) | hg38 5′ ends & midpoints | 278/278 synchronised short ends | [16–18] |
| 1000 Genomes variants | 1000G expanded 30× WGS | hg38 chr18 / chr20 | Rare non-CpG in vs. CpG out | [19] |
| Human PRO-seq K562 & DLD-1 | GSE89230 / GSE144786 | hg38 active-site 3′ ends | 4/4 libraries exceed 7-mer control | [37, 38] |
| Excluded TF binding sites (UniBind) | UniBind direct TF-DNA | hg38 TF motif centres | 20 screened, 5 val. tested (0/5 replicated) | [46] |
| Excluded G-quadruplexes, XR-seq, TOP2, SPO11 | GSE133379 / GSE67941 / GSE136943 / GSE84689 | hg38 / mm10 | Null after masking / 25 bp bin alias | [48–51] |
