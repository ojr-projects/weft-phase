# Map-Free Nucleosome Rotational Geometry Across Human Cancer, Retroviral Integration, DNA Damage, and Plasma Cell-Free DNA

## Abstract

**Motivation:** Wrapping 147 bp of DNA around the histone octamer rotates the DNA minor groove inward toward the histone surface and outward toward solvent every ~10.3 bp. This helical periodicity modulates somatic mutagenesis, retroviral integration, ultraviolet photolesion formation, and apoptotic fragmentation. Existing analyses depend on external reference nucleosome maps, which are cell-type-specific, vulnerable to silent 1-bp export shifts, and unavailable for unmappable compartments such as the human germline or heterogeneous primary tissues.

**Results:** We first establish why single-window nucleosome detection under unknown phase encounters an information-theoretic squaring-loss ceiling, and demonstrate that prior autocorrelation baselines owe most of their apparent accuracy on micrococcal nuclease maps to non-periodic poly(dA:dT) drift. Moving to pooled point-event inference, we introduce WEFT-Phase, a map-free spectral estimator that projects masked 16-dinucleotide generalized least-squares spectra onto a frozen 7.6-kB mouse embryonic stem cell chemical-dyad Kirchhoff rank-12 template without requiring any target-species nucleosome map, paired with a symmetry-audited, expectation-normalized physical dyad overlay toolkit. Across a three-split chromosome design (development set, validation holdout, and single-shot locked test set), all 10 of 10 primary physical overlay arms, 1 of 1 replicated secondary somatic signature (SBS7c), and structural ±36.5-bp retroviral docking (foamy virus cells minus naked DNA) confirmed on the locked test set (*P* ≤ 0.001, 1,000 draws; maximum phase drift 9.6°). The frozen mouse template passed map-free detection across all 14 confirmed locked test-set arms (13 physical-overlay confirmations predicted blindly plus the sequence-level germline arm), rescuing 6 of 14 arms where the conventional single-channel WW/SS template failed narrowband selectivity. Paired cellular-versus-naked controls establish direct chromatin specificity for foamy virus integration and ultraviolet cyclobutane pyrimidine dimers while exposing a weak opposite-phase signal in naked ultraviolet DNA and a physical-only artifact in naked (6-4) photoproducts. Short plasma cell-free DNA fragment ends replicate minor-groove-out phasing across three healthy donors (amplitudes 0.076–0.134, phases within 3.6°), and map-free rank-12 projection confirms minor-groove-in periodicity in rare non-CpG human germline variants where somatic HeLa dyad overlays are null. Equally, our falsification gates retired single-window cross-spectral detection, bulk transcription factor binding sites (whose raw periodicity mirrors unbound motifs), and weak or non-replicating viral and somatic arms.

**Availability:** Installable pure-Python package and command-line interface (`weft-phase`) with bundled templates and a zero-download verification demo at https://github.com/ojr-projects/weft-phase (MIT license).

---

## 1. Introduction

The nucleosome core particle wraps 147 bp of duplex DNA in roughly 1.65 left-handed superhelical turns around a histone octamer, exposing alternating faces of the DNA minor and major grooves every ~10.3 bp (Luger et al., 1997). Because sequence-dependent bending favors AT-rich dinucleotides (AA, AT, TA, TT; collectively WW) where the minor groove faces inward toward the histones and GC-rich dinucleotides (CC, CG, GC, GG; collectively SS) half a turn away where the minor groove faces outward, nucleosome core DNA carries a ~10.3-bp rotational sequence oscillation (Satchwell et al., 1986; Segal et al., 2006). That periodic accessibility leaves opposite-phase footprints across diverse biological processes: ultraviolet photolesions and melanoma mutations concentrate where the minor groove faces outward—modulated jointly by lesion formation and nucleotide excision repair accessibility (Sabarinathan et al., 2016)—whereas SBS17a/b mutations (cause unknown in most tumors; oxidative damage proposed, and 5-fluorouracil exposure for SBS17b) and retroviral integrations concentrate half a turn away where the minor groove faces inward (Wang et al., 2007; Mao et al., 2016; Pich et al., 2018; Brown et al., 2018).

Despite broad biological relevance, measuring rotational chromatin geometry in practice faces three persistent obstacles. First, standard overlay pipelines require an external nucleosome dyad map matched to the cells under study. High-resolution chemical cleavage maps (H4S47C; Brogaard et al., 2012; Voong et al., 2016; Li et al., 2026) exist for only a handful of model cell lines, leaving the human germline, heterogeneous primary tumors, and mixed-tissue liquid biopsies without matched reference maps. Second, physical dyad overlays are surprisingly fragile: public tracks exported from 1-based pipelines can carry silent 1-bp coordinate shifts that rotate measured phases by ~35°, intrinsic sequence motifs around cleavage or binding sites can mimic 10-bp chromatin waves unless strictly masked, and an unpaired overlay on a reference map cannot distinguish nucleosome mechanics from intrinsic naked-DNA sequence affinity. Third, it has remained unclear whether phase-invariant spectral detectors can usefully locate individual nucleosomes from single 147-bp windows without alignment, or whether sequence-based rotational inference is fundamentally a pooled, set-wise statistical regime.

Here we resolve all three questions within a unified spectral and statistical framework, WEFT-Phase. We first derive and verify the exact single-window information-theoretic ceiling under unknown rotational phase, explaining why single-locus rotational callers hit a severe squaring-loss floor while pooled inference succeeds. We then introduce a masked-support 16-dinucleotide generalized least-squares (GLS) estimator projected onto a frozen mouse embryonic stem cell Kirchhoff rank-12 template, alongside a symmetry-audited, expectation-normalized physical overlay engine and paired cellular-versus-naked swap tests. Evaluated across four human biological systems under a strict three-split chromosome design (development set, validation holdout, and single-shot locked test set), WEFT-Phase recovers human cancer, retroviral, ultraviolet damage, plasma cell-free DNA, and germline rotational phases without human nucleosome maps while transparently documenting every falsified hypothesis and retired arm.

---

## 2. Results

### 2.1 Single-window rotational ceilings and the map-free Kirchhoff rank-12 estimator

We first tested whether phase-invariant spectral statistics can identify individual nucleosome windows from DNA sequence alone. For a single 147-bp window with rotational signal-to-noise parameter λ, an oracle that knows the translational dyad position achieves a phase-known area under the receiver operating characteristic curve (AUROC) scaling with √λ. When the translational phase of a new genomic locus is unknown, however, any phase-invariant statistic must discard phase by squaring the complex Fourier coefficient, compressing the Bayes-optimal single-window ceiling to 1 − ½ exp(−λ/4) (Figure 1b; Table 2). Across five-fold chromosome-block cross-validation on three high-resolution development maps—mouse embryonic stem cell chemical dyads (837,983 pairs), same-cell mouse micrococcal nuclease (MNase) dyads (388,674 pairs), and yeast chemical dyads (3,644 pairs)—empirical phase-known and phase-unknown rank-12 accuracies track these theoretical curves closely (Figure 1b; Table 2). On mouse chemical dyads, losing phase drops single-window AUROC from 0.696 to 0.546; on mouse MNase dyads, where cleavage jitter lowers λ to 0.035, phase-unknown rotational accuracy collapses to 0.525.

This ceiling directly explained an early negative result in our study. Our pre-registered phase-invariant cross-spectral coherence statistic failed to beat a lag-autocorrelation comparator on mouse MNase dyads in the pre-registered multi-channel logistic model with composition covariates (AUROC 0.518 versus 0.527, difference −0.0088; standalone WW/SS single-feature AUROCs 0.5081 versus 0.5205 in Table 2) and was retired before any held-out evaluation (Figure 1c; Extended Data Fig. 1). Decomposing that comparator revealed why: the lag-autocorrelation baseline used an asymmetric lag contrast whose apparent gain came largely from non-periodic poly(dA:dT) decay at short lags. A purely non-periodic slope statistic, $R(30) - R(5)$, scored 0.537 and negative lag-1 autocorrelation scored 0.565, whereas balancing the lag symmetry collapsed autocorrelation accuracy to 0.506 (Figure 1c; Table 2). Stationary dinucleotide composition alone reached 0.597, and phase-marginalized first-order Markov likelihoods reached 0.621 on MNase and 0.686 on mouse chemical dyads. Thus, single-locus nucleosome calling is dominated by non-periodic composition and aligned Markov transitions rather than phase-invariant 10.3-bp periodicity.

Pooling *N* genomic point events reverses this trade-off because coherent averaging across events aligned to a biological landmark converts weak per-locus rotational signal into set-wise signal-to-noise scaling with *N*λ (Figure 1a). To extract the full rotational information carried by all 16 dinucleotides without using any target-species nucleosome map, WEFT-Phase computes masked-support weighted GLS Fourier coefficients across ±73 bp around each event and projects them onto a frozen complex template learned once from mouse embryonic stem cell chemical dyads (Voong et al., 2016; Figure 1a,d–f). Because the base ending one dinucleotide must begin the next (Kirchhoff flow conservation), the 16 × 16 complex spectral covariance matrix has exact rank 12, with four eigenvalues collapsing to near zero (Figure 1d). Weighting all 16 dinucleotides with their individual complex phases across this 12-dimensional subspace (Figure 1e) multiplies rotational Fisher information by 1.85- to 2.28-fold for the frozen mouse chemical-map template across central motif-exclusion masks *M* = 0 to 15 bp (Figure 1f; corresponding gains are 1.33-fold on mouse MNase and 1.40-fold on yeast chemical maps, Table 2). Exact weighted-GLS orthogonalization eliminates 2*f*₀ mask-edge leakage, recovering injected phases to within 0.00° on synthetic oracles across *M* = 0 to 15 bp (Supplementary Table S5).

Real-data head-to-head comparisons immediately demonstrate the practical value of rank-12 projection over single-channel WW/SS. Across all 14 confirmed locked test-set arms (13 physical-overlay confirmations predicted blindly plus the sequence-level germline arm; Table 1), rank-12 passes map-free narrowband detection on 14 of 14 arms (*R* = 3.02–22.08), whereas conventional WW/SS evaluated on the exact same events and masks passes only 8 of 14—failing narrowband selectivity (*R* < 2) on SBS7d, SBS1, cellular foamy virus integration (*R* = 1.99 vs. 3.66), murine leukemia virus integration, plasma donor IH01, and rare non-CpG germline variants (*R* = 1.93 vs. 4.28; Figure 1g). The same advantage appears in development-set stress tests, where WW/SS misses SBS1 at *M* = 5 bp (*R* = 0.44 vs. 5.51) and *M* = 10 bp (Figure 4b).

To verify Type-I error calibration on real mammalian DNA, we evaluated 200 disjoint sets of random pseudo-events matched to local sequence context on the human development set (mean 454–694 events per replicate for map-free tests and 240 in-window events for the physical overlay; Figure 1h; Supplementary Table S5). Permutation *P* ≤ 0.05 rejection rates sat near the nominal 5% rate across all seven map-free configurations (3.0%–7.0%) and the expectation-normalized physical shift null (3.5%), falling to 1.0%–3.5% under the joint narrowband criterion (*P* ≤ 0.05 and *R* ≥ 2); an independent high-*N* pooled check confirmed calibration at larger sample sizes (Supplementary Table S5). Finally, auditing WW/SS palindrome symmetry on the human HeLa chemical dyad map (GSE296340; Li et al., 2026) exposed a silent +1-bp (+35°) export offset: published coordinates yielded a WW/SS phase of +145.2° on 612,876 locked test-set dyads, whereas applying a −1-bp correction restored −179.8° (within 0.2° of exact ±180° symmetry; −2 bp overshot to −144.8°; Figure 1i). We therefore applied the −1-bp correction in every physical overlay and built this check directly into the `weft-phase check-dyads` command.

### 2.2 Cross-domain rotational panorama and single-shot locked test-set confirmation

To map the breadth of rotational chromatin geometry without cherry-picking, we surveyed 66 non-empty event arms across four human biological systems on the development set (51.15% of human autosomal sequence; two phased germline singleton classes contained zero variants after filtering and are omitted from the 68-arm catalog): 19 pan-cancer somatic mutational signatures (3,671 deduplicated open whole-genome tumors; Alexandrov et al., 2020), 12 retroviral and transposon integration arms, 15 non-empty DNA damage, repair, double-strand break, plasma cell-free DNA, and germline arms, and 20 transcription factor binding-site panels (Figure 2a; Supplementary Tables S1, S3, and S4). Plotting all 66 development-set arms on a single rotational phase compass reveals a strongly two-lobed topography: selective biological signals cluster sharply around 0° (minor groove facing outward) or 180° (minor groove facing inward), while flat negative controls, non-rotational double-strand breaks, and unbound-corrected transcription factor sites scatter near the low-selectivity center (*R* < 2; Figure 2a).

Arms meeting pre-registered criteria on the development set were locked and tested once on the disjoint validation holdout (25.34% of autosomal sequence; Supplementary Table S2). On the validation holdout, 10 of 12 primary arms and 3 of 9 secondary arms passed all five criteria; HIV-1 integration in HEK293T cells, mononucleosomal plasma cell-free DNA midpoints (160–175 bp), six weak or underpowered secondary somatic signatures (SBS18, SBS5, SBS40, SBS12, and lung/liver SBS4), and all five tested transcription factors (0 of 5 replicated) were retired strictly according to pre-registered rules before the locked test set was opened (Figure 2d; Supplementary Table S2; Extended Data Fig. 1).

We then unsealed the locked test set (five held-out chromosomes, 23.51% of autosomal sequence) exactly once under a 58-hash cryptographic pre-flight lock. Following pre-registration, outcomes are reported across four strictly separate categories without pooling (Figure 2d; Table 1):

1. Primary physical overlay arms: 10 of 10 passed all five pre-registered criteria (all *P* ≤ 0.001, 1,000 draws; maximum phase drift from the development set 9.56°; locked-test-to-development amplitude ratios 0.814–1.116×, well inside the 0.5–2.0× tolerance; Figure 2b–c; Table 1). All 10 primary arms also passed the blind map-free estimator using only the mouse template.
2. Secondary replicated physical overlay and structural docking arms: SBS7c passed (1 of 1; *P* ≤ 0.001, 1,000 draws), and foamy virus ±36.5-bp docking excess (cells minus naked DNA) passed (+2.218, 95% bootstrap interval +1.860 to +2.597, *P* ≤ 0.001, 1,000 draws).
3. Separate sequence-level germline arm: rare non-CpG variants from the 1000 Genomes Project (chromosomes 16 and 20) passed the pre-registered map-free criterion (*z* = 3.55, *R* = 4.28, *P* ≤ 0.001, 1,000 draws), while their descriptive somatic HeLa dyad overlay remained null (*R* = 1.21, *P* = 0.333).
4. Extended healthy plasma cell-free DNA donor replication: both newly evaluated healthy donors (IH01 and BH01, bringing the cohort to three Snyder et al. donors) independently passed all five criteria (2 of 2; both *P* ≤ 0.001, 1,000 draws).

Across all 13 physical-overlay confirmations on the locked test set, the frozen 7.6-kB mouse embryonic stem cell template predicted human rotational phase blindly to within 0.2°–12.8° of independent human HeLa chemical dyads (median difference 4.6°, with every arm well inside the ±30° pre-registered tolerance; Figure 2b; Table 1). Note that map-free template amplitudes and physical relative-rate amplitudes measure distinct quantities on different scales and are never merged (Figure 2c shows physical overlay ratios only).

### 2.3 Paired cellular-versus-naked controls establish chromatin causality and recover cryo-EM intasome docking

Because an unpaired physical overlay on a nucleosome map cannot exclude intrinsic sequence preferences of an enzyme or mutagen, causal chromatin claims require applying the exact same integrase or mutagen to living cells and to deproteinized naked genomic DNA (Figure 3a). On the locked test set, cellular prototype foamy virus (PFV) wild-type integration (GSE97973; Lesbats et al., 2017) displays a pronounced minor-groove-in wave (+179.2°, amplitude 0.305, *R* = 8.87, *P* ≤ 0.001, 1,000 draws), whereas paired *in vitro* integration into deproteinized naked human DNA is completely flat (amplitude 0.008, *R* = 0.50, *P* = 0.254; Figure 3b; Table 1). Direct 10-kb macro-block swap tests confirm cellular dominance in both the physical overlay (raw projected rotational contrast $A_{\mathrm{rot}} = +1.703$, 95% CI +1.496 to +1.921, *P* ≤ 0.001, 1,000 draws) and the map-free mouse-template scan (difference +0.435, *P* ≤ 0.001, 1,000 draws). Unpaired murine leukemia virus (MLV) integration in K562 cells (LaFave et al., 2014) replicates the same minor-groove-in phase (−174.8°, amplitude 0.216) without PFV's ±36.5-bp docking spikes (Figure 3b; Extended Data Fig. 3; Table 1).

Overlaying PFV integrations onto symmetry-corrected 1-bp human HeLa chemical dyads also recovers two sharp, symmetric integration spikes centered precisely at ±36.5 bp from the dyad (superhelical location SHL ±3.5; Figure 3b). These peaks correspond to the exact nucleosome-binding interface resolved by cryo-electron microscopy, where the PFV intasome engages both DNA gyres and one H2A–H2B heterodimer, lifting the DNA to integrate at SHL ±3.5 (Maskell et al., 2015). Using the ±36.5-bp window fixed on the development set before unsealing held-out chromosomes, the cellular-minus-naked spike excess confirmed on the locked test set (+2.218, 95% bootstrap CI +1.860 to +2.597, bootstrap proportion *P* ≤ 0.001, 1,000 draws), replicating both the development and validation splits (Figure 3c; Supplementary Tables S2 and S3). By contrast, the non-retroviral mammalian DNA transposon piggyBat (GSE245531; Hickman et al., 2025; tested on the development set against unused TTAA sites) shows no ±36.5-bp docking spike (+0.179 wild-type, +0.068 mutant; Figure 3c; Supplementary Table S3).

Paired ultraviolet cyclobutane pyrimidine dimer (CPD) maps in human A375 cells versus naked genomic DNA (GSE119249; Elliott et al., 2018) yield the exact opposite rotational orientation (Figure 3d–e). Cellular UV CPDs peak sharply where the minor groove faces outward (+3.09°, amplitude 0.078, *R* = 72.71, *P* ≤ 0.001, 1,000 draws), replicated in independent lymphoblastoid GM12878 HS-Damage-seq data (GSE98025; Hu et al., 2017; −7.20°, amplitude 0.041; Table 1). Importantly, naked UV-irradiated DNA is not flat on the physical dyad overlay: it carries a weak but statistically significant signal in the opposite, minor-groove-in phase (amplitude 0.012, *R* = 3.29, *P* = 0.039, phase −175.95°; Figure 3d–e). Cellular chromatin thus not only amplifies CPD modulation more than sixfold but reverses its sign relative to naked DNA (direct swap $A_{\mathrm{rot}} = +0.515$, 95% CI +0.462 to +0.570, *P* ≤ 0.001, 1,000 draws; Table 1).

A validation-holdout falsification test underscores why naked-DNA controls remain essential for causal interpretation. Ultraviolet (6-4) photoproducts mapped on deproteinized naked DNA (GSE98025) generate a strong physical dyad-overlay periodicity on the validation holdout (amplitude 0.046, *R* = 11.25, *P* ≤ 0.001, 1,000 draws, phase −176.1°) while remaining completely null in the map-free sequence estimator (*R* = 0.18, *P* = 0.091) and flat in cellular (6-4) photoproducts on the development set (Figure 3f; Extended Data Fig. 4; Supplementary Tables S2 and S3). Because a periodic physical overlay can emerge on naked DNA without histones—likely through higher-order sequence context interactions beyond 4-mers—only paired cellular-versus-naked contrasts (PFV and UV CPD) establish direct chromatin causality, whereas unpaired arms (such as MLV, GM12878 CPDs, somatic signatures, and plasma cell-free DNA) are reported strictly as consistent with nucleosome rotational phasing.

### 2.4 Opposite-phase cancer mutagenesis, plasma cell-free DNA replication, and map-free germline discovery

Folding locked test-set somatic mutation profiles across the 10.3-bp helical turn makes the opposite-phase geometry of human cancer mutagenesis immediately visible (Figure 4a; Table 1), and unfolded ±73-bp dyad-centered comparisons confirm consistent peak-for-peak alignment across all 14 helical turns (Extended Data Fig. 3). Ultraviolet signatures SBS7a, SBS7d, and secondary replicated SBS7c, together with clock-like 5-methylcytosine deamination SBS1, peak on outward-facing minor grooves in phase with direct UV CPD formation (phases −2.6° to +11.6°, amplitudes 0.078–0.216; Extended Data Fig. 3; Table 1). Conversely, gastric and oesophageal signatures SBS17a and SBS17b concentrate half a turn away on inward-facing minor grooves—SBS17b reaching +179.99° at amplitude 0.385, within 0.01° of exact antiphase—mirroring the WW/SS nucleosome sequence reference (Figure 4a; Extended Data Fig. 3; Table 1).

To exclude local sequence-context artifacts—particularly CpG-island or extended-motif confounding in SBS1—we tested eight focal periodic signatures and two pre-declared flat negative controls (homologous recombination deficiency SBS3 and pooled mismatch-repair deficiency) across 3-, 5-, and 7-mer context conditioning and central exclusion masks *M* = 5, 10, and 15 bp on the development set (Figure 4b; Supplementary Table S1). All focal periodic signatures retained stable rotational phase across 3-mer to 7-mer conditioning (maximum phase shift 0.1°–2.2°) and fixed-$f_0$ relative amplitudes within 0.93–1.25× between 3- and 7-mer conditioning (Figure 4b; Supplementary Table S1). Both flat negative controls failed narrowband selectivity throughout: SBS3 reached nominal permutation significance at 7-mers (*P* = 0.035, 200 draws) but remained flat in selectivity (*R* = 1.17 < 2), and mismatch-repair deficiency stayed null (*P* = 0.78). Notably, SBS1 highlights why the 16-dinucleotide rank-12 template matters: single-channel WW/SS misses SBS1 at *M* = 5 bp (*R* = 0.44) and *M* = 10 bp (*R* = 0.52), whereas rank-12 clears the joint gate at all three mask radii (Figure 4b; Supplementary Table S1).

In human plasma cell-free DNA (Snyder et al., 2016; streamed from FinaleDB, Zheng et al., 2021), short intra-core fragments (100–150 bp) provide a direct liquid-biopsy readout of apoptotic nuclease cleavage on nucleosomal DNA. On five locked test-set 20-Mb euchromatic regions (100 Mb total), 5' cleavage ends replicate strong minor-groove-out phasing independently in all three healthy donors (IH02 amplitude 0.076, IH01 0.122, BH01 0.134; all *P* ≤ 0.001, 1,000 draws; Figure 4c; Table 1). While rotational phases agree tightly across donors within 3.6° (+1.2° to +4.7°), modulation amplitudes vary 1.8-fold. Because only *D* = 3 healthy donors were evaluated, these results establish per-donor replication consistent with nucleosome rotational cleavage, not a donor-level population estimate.

Finally, map-free projection detects a rotational footprint in the human germline where somatic nucleosome maps fail. On the development set (chromosomes 19 and 22), evaluating 16 germline cells (four allele-frequency/CpG strata × two masks × two templates) under strict Bonferroni correction (*P* ≤ 0.05/16) eliminated an earlier exploratory opposite-phase CpG claim and left only rare (allele count 2–5) non-CpG variants passing both Bonferroni significance and *R* ≥ 2—exclusively with rank-12 (Figure 4e; Supplementary Table S3). On the locked test set (chromosomes 16 and 20; 73,919 variant–control pairs; Byrska-Bishop et al., 2022), this pre-registered sequence-level arm confirmed minor-groove-in periodicity under rank-12 (*z* = 3.55 vs. 4.88 on development, *R* = 4.28, peak period 10.44 bp, *P* ≤ 0.001, 1,000 draws; Figure 4d; Table 1). Its estimated phase (+167.2°) has a 95% circular confidence interval from +143.1° to −168.3° (angular width 48.6°, spanning 180°). Single-channel WW/SS on the identical variants is borderline and fails the joint gate (*R* = 1.93, *P* = 0.057), and overlaying those same variants onto somatic HeLa chemical dyads yields a visibly flat null profile (*R* = 1.21, *P* = 0.333; Extended Data Fig. 3). Thus, map-free rotational phasing uncovers a germline sequence-level periodicity that is invisible to somatic cell-line dyad overlays.

### 2.5 Negative results, motif self-periodicity traps, and retired arms

Our falsification gates also retired several non-replicating arms and exposed a major practical confound—motif self-periodicity—that can mimic nucleosome phasing. Across 20 human transcription factors from UniBind 2021 (13 pioneer factors, CTCF, and 6 non-pioneers across 201 ChIP-seq datasets; Riudavets Puig et al., 2021; Zhu et al., 2018), strong raw rotational periodicity at bound binding sites—including CTCF, TP53, ESR1, YY1, and CREB1—was matched in phase to within 1.0°–4.1° by local (±2.5 kb, ≥ 500 bp away) empirical-PWM score-matched unbound motif occurrences, collapsing flat once unbound motif affinity was divided out (Figure 2e; Extended Data Fig. 4; Supplementary Table S4). Once unbound motif affinity was divided out and the central ±15 bp motif core masked, only 3 of 20 factors passed the physical bound-over-unbound criterion on the development set (SPI1, MAX, and NRF1; 1 of 13 pioneers versus 2 of 6 non-pioneers; SOX2 fell below threshold at *R* = 1.96), 0 of 20 passed both map-free and physical criteria, and 0 of 5 factors tested on the validation holdout replicated (Supplementary Tables S2 and S4). Among all 80 tested map-free cells (20 factors × 2 masks × 2 templates), only FOXA1 rank-12 and SOX2 WW/SS cleared the map-free gate. Running PFV cellular integration through the same map-free and physical-overlay statistical functions as a positive control cleared both map-free (*z* = 22.6, *R* = 3.62) and physical (*R* = 3.27, fixed-$f_0$ amplitude 19.1%) criteria (Figure 2e). With analytic *P*-criterion-only 80%-power detectable amplitudes of 4.2%–18.9% across the 20 factors, we claim no universal negative boundary for pioneer factors; rather, bulk steady-state ChIP-seq binding sites show no replicating genome-wide rotational excess after controlling for motif self-periodicity.

Other non-rotational contrasts behaved as expected mechanistically. Etoposide-induced topoisomerase II double-strand breaks (GSE136943; Gittens et al., 2019) showed linker enrichment and dyad-core depletion rather than intra-core 10.3-bp waves (*R* = 0.28), and mouse meiotic SPO11 double-strand breaks (GSE84689; Lange et al., 2016) produced a broadband AT-rich hotspot hill (*R* = 0.46) rather than narrowband rotational phasing (Extended Data Fig. 4; Supplementary Table S3). In addition, a single-sample descriptive repair time course on the development set (NHF1 UV CPDs; Extended Data Fig. 4; Supplementary Table S3) showed physical-overlay modulation attenuating from 0 h (amplitude 0.0175, *R* = 2.66) to 24 h (amplitude 0.0032, *R* = 0.51, *P* = 0.099) while map-free signal persisted (*R* = 3.31 to 2.54), consistent with nucleotide excision repair erasing chromatin-coupled lesion periodicity. On the validation holdout, HEK293T HIV-1 integration (Pathak et al., 2026) failed narrowband selectivity (*R* = 1.52, lower 95% $\Delta_{\mathrm{nb}}$ CI −0.090), mononucleosomal plasma cell-free DNA midpoints failed the $\Delta_{\mathrm{nb}}$ lower CI criterion (−0.013), and APOBEC signatures SBS2 and SBS13 were indeterminate (Supplementary Table S2). A separate descriptive HeLa-matched HIV-1 arm (pooling two untreated and six knockdown libraries targeting SON, SRRM2, or both; development phase −138°) was underpowered on the validation holdout (*n* = 341 in-window sites) and likewise retired. All retired arms were excluded from the locked test set.

---

## 3. Discussion

A single 7.6-kB template learned from mouse embryonic stem cell chemical dyads predicts the rotational phase of human cancer mutations, retroviral integrations, ultraviolet photolesions, plasma cell-free DNA ends, and rare germline variants without ever touching a human nucleosome map. This cross-species transfer is consistent with conserved histone–DNA bending mechanics—the preference of all 16 dinucleotides along the 10.3-bp helical repeat—rather than species- or tissue-specific chromatin states. Exploiting all 12 independent dinucleotide spectral modes rather than the single WW/SS contrast roughly doubles rotational Fisher information for the mouse chemical-map template used here (1.85–2.28× across masks; compared with 1.33× on mouse MNase and 1.40× on yeast in Table 2) and rescues 6 of 14 confirmed locked test-set arms (13 physical-overlay confirmations predicted blindly plus the sequence-level germline arm) that single-channel WW/SS misses, including SBS7d, SBS1, PFV, MLV, plasma donor IH01, and human germline variants.

Equally important are the empirical guardrails established by our negative results, power calibration, and falsification tests. First, single-window rotational sequence callers face a hard squaring-loss ceiling when phase is unknown, meaning WEFT-Phase is strictly a set-wise population estimator rather than a single-locus nucleosome caller. In our real-genome injected-signal calibration (Extended Data Fig. 2; Supplementary Table S5), the physical overlay reaches ≥ 80% joint power at roughly 5,000 in-window events for a 10% modulation (power 0.85) and 20,000 events for 5% (0.89), whereas the map-free rank-12 estimator at *M* = 5 bp requires roughly 50,000–100,000 events for a 10% signal (power 0.63–0.96, roughly doubling WW/SS power of 0.53 at 100,000) and more than 200,000 events for a 5% signal (0.62 versus 0.17 for WW/SS); stronger 20%–38% physical-overlay modulations such as PFV, MLV, and SBS17a/b succeed at ~5,600–44,000 in-window events on the locked test set. Second, auditing dyad symmetry before physical overlay caught a silent 1-bp (35°) shift in published human chemical dyads, and masking tandem repeats and low-mappability regions across every base of each 147-bp window prevented satellite repeats from generating spurious 10-bp peaks. Third, our paired naked-DNA tests demonstrate that unpaired physical overlays—even with exact 4-mer context normalization—can still produce periodic signals on deproteinized DNA, as seen mildly for naked UV CPDs (weak opposite phase) and strongly for naked (6-4) photoproducts. Researchers using the `weft-phase` CLI should therefore supply `--naked` whenever an *in vitro* control exists and interpret unpaired hits as consistent with nucleosome rotational phasing.

Several limitations define clear priorities for future work. All analyses were restricted to uniquely mappable, non-repetitive euchromatin (~33% of human autosomal sequence after whole-147-bp masking), leaving constitutive heterochromatin and satellite repeats outside scope. Our human physical reference (GSE296340; Li et al., 2026) is a single HeLa chemical map; every primary rotational sign and phase was independently confirmed by the mouse-trained map-free estimator, and an early development-set check showed the symmetry-corrected HeLa map aligning peak-for-peak with human lymphoblastoid MNase dyads on SBS17b (Gaffney et al., 2012). Our plasma cell-free DNA extension replicated across three healthy donors (*D* = 3), revealing a 1.8-fold amplitude spread that motivates scaling to multi-donor clinical cancer cohorts (*D* ≥ 20 donors) for formal donor-level inference. Finally, because `weft-phase` requires only a reference genome and point-event coordinates, the same map-free framework can be extended to non-model eukaryotes, archaeal and bacterial histone-like chromatin across the Tree of Life, and emerging single-molecule chromatin assays.

---

## 4. Methods

### 4.1 Procedural provenance and anti-leakage governance

Initial biological hypotheses, mathematical framing, and validation criteria were established by the principal investigator and iteratively refined through AI-assisted statistical hillclimbing strictly inside the isolated chromosome development set. Before any held-out chromosomes were unsealed, frozen code and results underwent read-only adversarial statistical and software audits by an independent model family, enforced by SHA256-locked single-execution splits (validation holdout and locked test set each opened once, then permanently spent) and a verbatim record of all retired hypotheses, negative results, and software fixes. Complete procedural provenance, audit-pass and steer tallies, and anti-sandbagging controls are documented in Extended Data Fig. 1 and Extended Data Note 1. Having bounded discovery provenance above, Sections 4.2–4.7 present the mathematical, statistical, and empirical specifications in standard standalone form.

### 4.2 Chromosome splits, whole-window masking, and spatial thinning

To eliminate adaptive overfitting across all tracks, autosomes were partitioned once along a single axis into three strictly disjoint sets locked by SHA256 hashes prior to analysis: for human GRCh38, the development set comprised 11 chromosomes (chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22; 51.15% of autosomal bases), the validation holdout comprised 6 chromosomes (chr4, chr6, chr12, chr14, chr18, chr21; 25.34%), and the locked test set comprised 5 chromosomes (chr2, chr8, chr10, chr16, chr20; 23.51%). Analogous chromosome splits were locked for mouse mm9 and yeast sacCer3 (Supplementary Table S6).

Every base position *p* in any 147-bp analysis window [*p* − 73, *p* + 73] was required to be an unambiguous A/C/G/T nucleotide with unique 50-mer mappability (Umap *k*50 = 1.0; Karimzadeh et al., 2018), outside RepeatMasker annotations, and outside Tandem Repeats Finder intervals (Benson, 1999). Whole-147-bp validity was enforced identically on events, local controls, and reference dyads (retaining 33.18% of locked test-set autosomal positions and 612,876 HeLa chemical dyads). To remove local clustering and spatial autocorrelation, events were thinned by deterministic random-priority greedy spacing enforcing a minimum distance of 200 bp (within each donor for somatic cancer cohorts and globally per chromosome for pooled assays).

### 4.3 Masked-support weighted GLS and Kirchhoff rank-12 template estimation

For each thinned event $i$ centered at genomic coordinate $p_i$ (or half-integer midpoint $p_i + 0.5$ for even-width target-site duplications and pyrimidine dimers) and its local control $c_i$ matched on central 3-mer context within ±500 bp (at distance ≥ 200 bp, whole-147-bp valid), we extract the 146 dinucleotide steps $x_{i,d}(t) \in \{0, 1\}$ for all 16 dinucleotides $d \in \{0, \dots, 15\}$ at coordinates $t \in \{-72.5, \dots, +72.5\}$ (or 147 steps on $\{-73, \dots, +73\}$ for half-integer centers). To suppress central enzyme or mutagen sequence motifs without introducing $2f_0$ spectral leakage from mask edges, we construct a linear complex projection matrix $\mathbf{P}(M)$ on the unmasked support $|t| > M$ ($M \in \{5, 6, 10, 12, 15\}$ bp) weighted by the zero-order Slepian discrete prolate spheroidal taper $w(t)$ with time-bandwidth product $NW = 1.0$ (Thomson, 1982).

Let $\mathbf{W} = \mathrm{diag}(w_{\mathrm{norm}})$ on $|t| > M$ and let $\mathbf{Q}$ be an orthonormal basis for the weighted quadratic trend $[1, u, u^2]$ under $\mathbf{W}$. At each frequency $f$ on the registered 63-point grid—13 ON-band frequencies spanning periods $[10.0, 10.6]$ bp centered at $f_0 = 1/10.3\text{ bp}^{-1}$ and 50 sideband frequencies spanning $[7.5, 9.0] \cup [11.5, 13.5]$ bp—we project the weighted harmonic columns $\mathbf{C}(f) = [\cos(2\pi f t), \sin(2\pi f t)]$ orthogonal to $\mathbf{Q}$ via $\tilde{\mathbf{C}} = (\mathbf{I} - \mathbf{Q}\mathbf{Q}^\top)\mathbf{W}^{1/2}\mathbf{C}$ and solve the exact $2 \times 2$ normal equations:

$$
\mathbf{P}_{:, f} = \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_0 - i \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_1 .
$$

Intuitively, this single matrix multiplication simultaneously detrends slow GC curvature, tapers window edges, and inverts the cosine–sine coupling created by removing the central ±$M$ bp motif core. Applying $\mathbf{P}(M)$ yields 16-dimensional complex vectors $\mathbf{Z}_i(f) \in \mathbb{C}^{16}$ for events and matched controls, with difference $\Delta\mathbf{Z}_i(f) = \mathbf{Z}_i(f) - \mathbf{Z}_{c_i}(f)$.

To learn the frozen cross-species template without using human nucleosome maps, we computed mean nucleosome-minus-control dinucleotide Fourier vectors $\boldsymbol{\mu}(f_0)$ and the $16 \times 16$ Hermitian background covariance $\mathbf{\Sigma}(f_0)$ on mouse embryonic stem cell chemical dyads (GSE82127, mouse development chromosomes only). Because the four single-base flow-conservation identities enforce exact rank 12 on $\mathbf{\Sigma}(f_0)$, we form its rank-12 Moore–Penrose pseudoinverse $\mathbf{\Sigma}_{12}^{+}$ from the top 12 eigenmodes and define the Fisher-optimal projection vector:

$$
\mathbf{w}_{12} = \frac{\mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}}{\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}} , \qquad \lambda_{12} = \boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu} .
$$

Projecting human event–control differences onto $\mathbf{w}_{12}$ yields scalar complex spectra $z_i(f) = \mathbf{w}_{12}^\dagger \Delta\mathbf{Z}_i(f)$. Averaging over $N$ events produces $\bar{z}(f)$, power $S_1(f) = |\bar{z}(f)|^2$, narrowband selectivity $R = \max_{\mathrm{ON}} S_1(f) / \max_{\mathrm{SB}} S_1(f)$, peak period $P^* = 1 / \arg\max_{\mathrm{ON}} S_1(f)$, and predicted rotational phase $\hat{\phi} = \arg(\bar{z}(f_0))$ wrapped to $(-180^\circ, +180^\circ]$, where $0^\circ$ denotes minor-groove-out and $\pm 180^\circ$ denotes minor-groove-in. Inference uses 1,000 cluster-level Rademacher sign flips (by tumor donor for somatic cancer cohorts with ≥ 20 donors, and by 10-kb genomic macro-blocks otherwise) to obtain family-wise error-corrected $P$ across all 13 ON-band frequencies alongside single-frequency $P$ at $f_0$; the joint map-free gate requires $P \le 0.05$ and $R \ge 2.0$. Frozen templates for $M \in \{5, 6, 10, 12, 15\}$ bp are bundled directly inside `weft_phase/data/mouse_esc_templates_v1.json` (7,605 bytes).

### 4.4 Dyad symmetry audit and expectation-normalized physical overlay

Before overlaying events onto any physical dyad map, WEFT-Phase evaluates the WW/SS dinucleotide profile across integer coordinate shifts $\delta \in \{-2, -1, 0, +1, +2\}$ bp. Because nucleosomal WW/SS is palindromic around the true dyad axis and peaks at ±5.15 bp, correctly centered dyads maximize palindrome correlation and exhibit a WW/SS phase near ±180°; a 1-bp shift rotates this phase by ~35°.

For physical overlay on symmetry-verified whole-147-bp-valid dyads, each thinned event falling within ±73 bp of a dyad contributes to observed position counts $O(d)$ and context counts $C(k)$ across all $4^k$ local $k$-mers ($k = 3$ for point SNVs; $k = 4$ for dinucleotides, fragment ends, and even-width TSDs; $k = 3, 5, 7$ for robustness tests). Let $M(k, d)$ denote the exact count of $k$-mer $k$ at dyad offset $d$ across all valid dyads, with conditional distribution $P(d \mid k) = M(k, d) / \sum_{d'} M(k, d')$. The context-normalized relative event rate is:

$$
r(d) = \frac{O(d)}{E(d)} , \qquad E(d) = \sum_k C(k)\, P(d \mid k) .
$$

Quadratic detrending of $r(d) - 1$ followed by Slepian DPSS-0 ($NW = 1.0$) harmonic projection gives complex coefficients $Z_{\mathrm{rate}}(f)$, observed phase $\hat{\phi}_{\mathrm{rate}} = -\arg(Z_{\mathrm{rate}}(f_0))$, narrowband selectivity $R$, excess power $\Delta_{\mathrm{nb}} = \max_{\mathrm{ON}} |Z_{\mathrm{rate}}|^2 - \max_{\mathrm{SB}} |Z_{\mathrm{rate}}|^2$, and equivalent relative cosine amplitude at $f_0$ obtained by dividing $|Z_{\mathrm{rate}}(f_0)|$ by the exact detrended DPSS-0 unit-cosine norm (5.7297 for $L = 146$; 5.7485 for $L = 147$). Statistical significance uses an exact expectation-normalized block-displacement null: dyads in 10-kb macro-blocks are shifted randomly by $\pm[250, 500]$ bp (16 independent shift banks combined across 5-Mb permutation blocks over 1,000 draws), recomputing both shifted observations $O_{\mathrm{perm}}$ and shifted $k$-mer expectations $E_{\mathrm{perm}}$ for every permutation draw. Uncertainty intervals for $\Delta_{\mathrm{nb}}$, amplitude, phase, and projected rotational amplitude $A_{\mathrm{rot}} = \mathrm{Re}(Z_{\mathrm{rate}}(f_0)\exp(i\phi_{\mathrm{ref}}))$ (reported in raw unnormalized DPSS units) come from 1,000 cluster bootstraps (by donor for cancer signatures, by 10-kb macro-block otherwise). Circular 95% confidence intervals are computed on wrapped residuals around the point estimate and reported with their explicit angular arc width.

### 4.5 Paired cellular-versus-naked contrasts and SHL ±3.5 docking

When paired cellular and *in vitro* naked-DNA controls exist, cellular specificity is tested directly by 1,000 variance-stabilized 10-kb macro-block label-swap permutations. In the physical overlay, each permutation swaps cellular and naked block count vectors, normalizes each swapped arm to its pooled context expectation, and rescales the resulting difference spectrum by the exact variance factor $(1/N_c + 1/N_n) / (1/N'_c + 1/N'_n)$ to guarantee nominal Type-I error even under extreme sample-size imbalance (such as 10:1 naked-to-cellular ratios). Analogous variance-stabilized complex difference swaps are applied in the map-free scan.

Structural retroviral intasome docking at SHL ±3.5 is quantified from the mean relative integration rate in $[-37.0, -36.0]$ bp and $[+36.0, +37.0]$ bp minus the local flank mean across $[\pm 32.0, \pm 34.5]$ and $[\pm 38.5, \pm 41.0]$ bp, with the window locked on the development set and uncertainty evaluated by 1,000 macro-block bootstraps (reporting the bootstrap proportion $P$ that cellular excess fails to exceed naked excess).

### 4.6 Single-window information-theoretic decomposition and transcription factor controls

For the single-window benchmark (Table 2; Figure 1b–c), mouse chemical dyads (GSE82127), same-cell mouse MNase dyads, and yeast chemical dyads (GSE36063) were paired 1:1 with composition-matched local off-dyad windows and evaluated by 5-fold (mouse) or 4-fold (yeast) chromosome-block cross-validation across phase-invariant spectral statistics, asymmetric and slope-balanced lag autocorrelations, pure non-periodic drift statistics, rank-12 phase-known and phase-unknown detectors, and first-order Markov models (stationary, ±5-bp phase-marginalized, and aligned NuPoP-equivalent; Xi et al., 2010). Under a circularly symmetric complex Gaussian model with equal class covariance and non-centrality parameter $\lambda$, the Bayes-optimal phase-known AUROC is $\Phi(\sqrt{\lambda/2})$ and the phase-unknown ceiling is $1 - \frac{1}{2}\exp(-\lambda/4)$; on MNase maps, slight non-rotational covariance and poly(dA:dT) differences between dyad and control windows allow empirical quadratic forms to sit slightly above this equal-covariance pure-mean-shift ceiling.

For the 20-factor UniBind 2021 panel (201 Robust DAMO BED files), each factor was locked to its single dominant motif width *W* to prevent monomer/heterodimer center mixing, reverse-complementing minus-strand windows in map-free scans and signing dyad offsets by strand in physical overlays. Unbound controls were selected within ±2.5 kb (≥ 500 bp from any bound peak of the same factor) by minimizing empirical-PWM score difference (|ΔPWM| ≤ 2.0 bits, post-thinning control-to-bound ratio 0.28–0.80×). Bound-over-unbound rotational excess was tested by variance-stabilized 10-kb macro-block swaps; analytic *P*-criterion-only 80%-power detectable amplitudes were computed from noncentral chi-square swap-null variance (distinct from a joint-gate injection test).

### 4.7 Datasets and software implementation

All datasets analyzed in this study are publicly accessible and listed with exact accessions, genome builds, coordinate conventions, and repository mappings in Supplementary Table S6. Somatic mutations combined deduplicated open-access ICGC PCAWG and non-PCAWG cohorts (3,671 WGS tumors; Alexandrov et al., 2020) assigned to COSMIC signatures at posterior probability ≥ 0.70 and argmax, lifted from GRCh37 to GRCh38 with strict forward-strand reference-base verification. Plasma cell-free DNA fragments for healthy donors IH02 (EE86275), IH01 (EE86274), and BH01 (EE86217) from Snyder et al. (2016) were streamed strictly by chromosome split via tabix from FinaleDB (GRCh38) using strand-aware 5' fragment ends (100–150 bp) and fragment midpoints (160–175 bp).

The reusable `weft-phase` Python package (NumPy and SciPy core dependencies; Matplotlib optional) implements four subcommands (`demo`, `scan`, `overlay`, `check-dyads`) with automatic BED/VCF/TSV detection, flexible chromosome-prefix matching, `--dyad-shift` support, and bundled mouse ESC templates (`weft_phase/data/mouse_esc_templates_v1.json`). A zero-download test suite (`python -m unittest discover -s tests -v`) verifies 15-digit numerical parity against the audited research scripts, 10:1 imbalanced swap-null calibration, coordinate centering, and wheel packaging.

---

## 5. Main Tables

### Table 1. Locked test-set confirmatory outcomes across all four pre-registered reporting categories

All physical overlays use symmetry-corrected (−1 bp) human HeLa chemical dyads (GSE296340) on the five locked test-set chromosomes (chr2, chr8, chr10, chr16, chr20; 23.51% of human autosomes). Map-free predictions use the frozen mouse embryonic stem cell rank-12 template with zero human nucleosome maps at each domain's pre-registered central exclusion mask *M* (*M* = 5 bp for cancer and germline SNVs, *M* = 6 bp for UV CPDs and cfDNA ends, *M* = 12 bp for retroviral integrations). Circular 95% confidence intervals include explicit angular arc width (*w*). The four pre-registered reporting categories are strictly separated and must not be pooled. Permutation-floor *P*-values are reported as *P* ≤ 0.001 (1,000 draws).

| Category | Arm (*M*) | Face | In-window *N* | Physical φ (95% CI; *w*) | Map-free φ (rank-12) | Physical amp (*f*₀) | Physical *R* | Map-free *R* (rank-12 / WW/SS) | *P* (1,000 draws) | Notes / Paired contrast |
| :--- | :--- | :---: | ---: | :---: | :---: | ---: | ---: | :---: | :---: | :--- |
| **Cat. 1: Primary physical (10/10)** | SBS7a (*M* = 5) | Out | 483,604 | +1.7° (+0.3° to +3.3°; 3.0°) | +2.1° | 0.162 | 43.66 | 15.19 / 7.27 | ≤ 0.001 | Unpaired; consistent with phasing |
| Cat. 1 | SBS7d (*M* = 5) | Out | 7,022 | −2.6° (−10.8° to +5.0°; 15.8°) | +9.8° | 0.216 | 25.20 | 3.17 / 1.15 | ≤ 0.001 | Rank-12 rescues WW/SS |
| Cat. 1 | SBS17a (*M* = 5) | In | 15,282 | +178.8° (+174.8° to −177.5°; 7.7°) | −179.5° | 0.378 | 36.81 | 17.10 / 3.64 | ≤ 0.001 | Unpaired; strong minor-in |
| Cat. 1 | SBS17b (*M* = 5) | In | 43,507 | +180.0° (+177.8° to −177.7°; 4.5°) | +179.8° | 0.385 | 35.90 | 17.54 / 7.21 | ≤ 0.001 | +179.99° (0.01° from 180°) |
| Cat. 1 | SBS1 (*M* = 5) | Out | 48,354 | +6.5° (−1.8° to +14.5°; 16.3°) | +1.7° | 0.086 | 13.87 | 3.02 / 1.01 | ≤ 0.001 | Rank-12 rescues WW/SS |
| Cat. 1 | PFV cells vs. naked (*M* = 12) | In | 6,497 | +179.2° (+172.5° to −174.0°; 13.5°) | +175.7° | 0.305 | 8.87 | 3.66 / 1.99 | ≤ 0.001 | Paired swap *P* ≤ 0.001; naked null (amp 0.008, *R* = 0.50, *P* = 0.254); rank-12 rescues WW/SS |
| Cat. 1 | MLV K562 (*M* = 12) | In | 5,606 | −174.8° (+174.4° to −164.1°; 21.5°) | +179.9° | 0.216 | 11.55 | 3.18 / 1.14 | ≤ 0.001 | Unpaired; rank-12 rescues WW/SS |
| Cat. 1 | UV CPD A375 vs. naked (*M* = 6) | Out | 214,494 | +3.1° (−1.4° to +7.8°; 9.2°) | +2.5° | 0.078 | 72.71 | 8.16 / 3.04 | ≤ 0.001 | Paired swap *P* ≤ 0.001; naked weak opposite-phase (amp 0.012, *R* = 3.29, *P* = 0.039, −176.0°, *w* = 61.2°) |
| Cat. 1 | UV CPD GM12878 (*M* = 6) | Out | 99,215 | −7.2° (−20.5° to +6.2°; 26.7°) | +5.6° | 0.041 | 29.40 | 8.85 / 5.06 | ≤ 0.001 | Independent cell line (unpaired) |
| Cat. 1 | Plasma cfDNA IH02 (*M* = 6) | Out | 48,532 | +1.2° (−8.8° to +11.7°; 20.5°) | −3.4° | 0.076 | 12.23 | 6.32 / 2.29 | ≤ 0.001 | Healthy donor EE86275 (100–150 bp 5' ends) |
| **Cat. 2: Secondary & docking (1/1 + Pass)** | SBS7c (*M* = 5) | Out | 11,664 | +11.6° (−5.1° to +30.8°; 35.9°) | +1.4° | 0.078 | 4.93 | 22.08 / 3.08 | ≤ 0.001 | Replicated secondary somatic arm |
| Cat. 2 | PFV ±36.5-bp docking | SHL ±3.5 | 6,497 | — | — | — | — | — | ≤ 0.001 | SHL ±3.5 excess +2.218 (cells minus naked, not a rotational amplitude); 95% CI +1.860 to +2.597; bootstrap *P* |
| **Cat. 3: Sequence-level germline (1/1)** | 1000G rare non-CpG (*M* = 5) | In | 73,919 pairs (62,740 in-win) | *(HeLa null: R = 1.21, P = 0.333)* | +167.2° | — | — | 4.28 / 1.93 | ≤ 0.001 | Map-free CI +143.1° to −168.3° (*w* = 48.6°); *z*: 4.88 → 3.55; WW/SS *P* = 0.057; *P*\* = 10.44 bp |
| **Cat. 4: Extended cfDNA donors (2/2)** | Plasma cfDNA IH01 (*M* = 6) | Out | 46,233 | +4.7° (−1.8° to +11.5°; 13.3°) | +4.2° | 0.122 | 10.64 | 4.94 / 0.71 | ≤ 0.001 | Donor EE86274; rank-12 rescues WW/SS; *D* = 3 no population inference |
| Cat. 4 | Plasma cfDNA BH01 (*M* = 6) | Out | 50,514 | +1.7° (−4.0° to +7.2°; 11.2°) | −3.9° | 0.134 | 21.62 | 6.87 / 2.11 | ≤ 0.001 | Donor EE86217; 1.8× amplitude spread across 3 donors |

---

### Table 2. Single-window information-theoretic ceilings and empirical cross-validation AUROC decomposition

Evaluated on development-set nucleosome dyads paired 1:1 with composition-matched local off-dyad windows (5-fold chromosome-block cross-validation for mouse; 4-fold for yeast). The theoretical phase-unknown rotational ceiling $1 - \frac{1}{2}\exp(-\lambda_{12}/4)$ assumes equal class covariance; on mouse MNase dyads, slight non-rotational covariance and poly(dA:dT) differences allow empirical quadratic phase-unknown scores (0.5247) to sit slightly above the pure mean-shift ceiling (0.5044). Cross-spectral and lag-autocorrelation rows report standalone single-feature WW/SS AUROCs (compared with the multi-channel composition-adjusted model in Section 2.1).

| Metric / Classifier | Mouse ESC chemical (*N* = 837,983) | Mouse ESC MNase (*N* = 388,674) | Yeast chemical (*N* = 3,644) |
| :--- | ---: | ---: | ---: |
| Single-channel WW/SS signal $\lambda_{\mathrm{WW}}$ (*M* = 0) | 0.2313 | 0.0264 | 0.6550 |
| Kirchhoff rank-12 signal $\lambda_{12}$ (*M* = 0; gain) | 0.5060 (2.19×) | 0.0352 (1.33×) | 0.9196 (1.40×) |
| Theoretical phase-unknown ceiling (rank-12) | 0.5594 | 0.5044 | 0.6027 |
| Theoretical phase-known ceiling (rank-12) | 0.6925 | 0.5528 | 0.7511 |
| Cross-spectral coherence (retired single-window test) | 0.5122 | 0.5081 | 0.5206 |
| Asymmetric lag autocorrelation (baseline) | 0.5103 | 0.5205 | 0.5273 |
| Slope-balanced lag autocorrelation (no lag 5) | 0.5100 | 0.5058 | 0.5269 |
| Pure non-periodic slope $R(30) - R(5)$ | 0.5137 | 0.5371 | 0.5314 |
| Negative lag-1 poly(dA:dT) decay only | 0.5038 | 0.5655 | 0.5736 |
| Rank-12 rotational, phase unknown (empirical) | 0.5464 | 0.5247 | 0.5683 |
| Rank-12 rotational, phase known (empirical) | 0.6962 | 0.5520 | 0.7586 |
| Stationary 2-mer composition (first-order Markov) | 0.5317 | 0.5970 | 0.6276 |
| Phase-marginalized (±5 bp) first-order Markov | 0.6860 | 0.6209 | 0.8146 |
| Aligned first-order Markov (NuPoP-equivalent; Xi et al., 2010) | 0.8706 | 0.6767 | 0.9553 |

---

## 6. Code and Data Availability

The installable `weft-phase` Python package, bundled frozen mouse ESC templates (`weft_phase/data/mouse_esc_templates_v1.json`), unit and numerical-parity test suite (`tests/test_weft_phase_cli.py`), deterministic research scripts (`pilot/`), publication figure scripts (`scripts/`), and committed result JSONs, SHA256 pre-flight locks, and unmodified run logs (`results/`, `splits/`) are publicly available at https://github.com/ojr-projects/weft-phase under the MIT license. A compact mapping between the plain-language names used in this manuscript and internal repository keys is provided in Supplementary Table S6.

---

## 7. References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578, 94–101. doi:10.1038/s41586-020-1943-3
- Benson, G. (1999). Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* 27(2), 573–580. doi:10.1093/nar/27.2.573
- Brogaard, K., Xi, L., Wang, J.-P. & Widom, J. (2012). A map of nucleosome positions in yeast at base-pair resolution. *Nature* 486, 496–501. doi:10.1038/nature11142
- Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J. & Roberts, S. A. (2018). Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* 14(11), e1007823. doi:10.1371/journal.pgen.1007823
- Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* 185(18), 3426–3440.e19. doi:10.1016/j.cell.2022.08.004
- Elliott, K. et al. (2018). Elevated pyrimidine dimer formation at distinct genomic bases underlies promoter mutation hotspots in UV-exposed cancers. *PLOS Genetics* 14(12), e1007849. doi:10.1371/journal.pgen.1007849
- Gaffney, D. J. et al. (2012). Controls of nucleosome positioning in the human genome. *PLOS Genetics* 8(11), e1003036. doi:10.1371/journal.pgen.1003036
- Gittens, W. H. et al. (2019). A nucleotide resolution map of Top2-linked DNA breaks in the yeast and human genome. *Nature Communications* 10, 4846. doi:10.1038/s41467-019-12802-5
- Hickman, A. B. et al. (2025). Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* 16, 458. doi:10.1038/s41467-024-55784-9
- Hu, J., Adebali, O., Adar, S. & Sancar, A. (2017). Dynamic maps of UV damage formation and repair for the human genome. *Proceedings of the National Academy of Sciences* 114(26), 6758–6763. doi:10.1073/pnas.1706522114
- Karimzadeh, M., Ernst, C., Kundaje, A. & Hoffman, M. M. (2018). Umap and Bismap: quantifying genome and methylome mappability. *Nucleic Acids Research* 46(20), e120. doi:10.1093/nar/gky677
- LaFave, M. C. et al. (2014). MLV integration site selection is driven by strong enhancers and active promoters. *Nucleic Acids Research* 42(7), 4257–4269. doi:10.1093/nar/gkt1399
- Lange, J. et al. (2016). The landscape of mouse meiotic double-strand break formation, processing, and repair. *Cell* 167(3), 695–708.e16. doi:10.1016/j.cell.2016.09.035
- Lesbats, P. et al. (2017). Structural basis for spumavirus GAG tethering to chromatin. *Proceedings of the National Academy of Sciences* 114(21), 5509–5514. doi:10.1073/pnas.1621159114
- Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* 22(5), 738–765. doi:10.1038/s44320-026-00192-y
- Luger, K., Mäder, A. W., Richmond, R. K., Sargent, D. F. & Richmond, T. J. (1997). Crystal structure of the nucleosome core particle at 2.8 Å resolution. *Nature* 389, 251–260. doi:10.1038/38444
- Mao, P., Smerdon, M. J., Roberts, S. A. & Wyrick, J. J. (2016). Chromosomal landscape of UV damage formation and repair at single-nucleotide resolution. *Proceedings of the National Academy of Sciences* 113(32), 9057–9062. doi:10.1073/pnas.1606667113
- Maskell, D. P. et al. (2015). Structural basis for retroviral integration into nucleosomes. *Nature* 523, 366–369. doi:10.1038/nature14495
- Pathak, R. et al. (2026). Relationship between the distribution of LEDGF along genes and positions of HIV-1 DNA integration. *mBio* 17(4), e00090-26. doi:10.1128/mbio.00090-26
- Pich, O. et al. (2018). Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* 175(4), 1074–1087.e18. doi:10.1016/j.cell.2018.10.004
- Riudavets Puig, R. et al. (2021). UniBind: maps of high-confidence direct TF-DNA interactions across nine species. *BMC Genomics* 22, 482. doi:10.1186/s12864-021-07760-6
- Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A. & López-Bigas, N. (2016). Nucleotide excision repair is impaired by binding of transcription factors to DNA. *Nature* 532, 264–267. doi:10.1038/nature17661
- Satchwell, S. C., Drew, H. R. & Travers, A. A. (1986). Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* 191(4), 659–675. doi:10.1016/0022-2836(86)90452-3
- Segal, E. et al. (2006). A genomic code for nucleosome positioning. *Nature* 442, 772–778. doi:10.1038/nature04979
- Snyder, M. W., Kircher, M., Hill, A. J., Daza, R. M. & Shendure, J. (2016). Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell* 164(1–2), 57–68. doi:10.1016/j.cell.2015.11.050
- Thomson, D. J. (1982). Spectrum estimation and harmonic analysis. *Proceedings of the IEEE* 70(9), 1055–1096. doi:10.1109/PROC.1982.12433
- Voong, L. N. et al. (2016). Insights into nucleosome organization in mouse embryonic stem cells through chemical mapping. *Cell* 167(6), 1555–1570.e15. doi:10.1016/j.cell.2016.10.049
- Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C. & Bushman, F. D. (2007). HIV integration site selection: analysis by massively parallel pyrosequencing reveals association with epigenetic modifications. *Genome Research* 17(8), 1186–1194. doi:10.1101/gr.6286907
- Xi, L. et al. (2010). Predicting nucleosome positioning using a duration Hidden Markov Model. *BMC Bioinformatics* 11, 346. doi:10.1186/1471-2105-11-346
- Zheng, H., Zhu, M. S. & Liu, Y. (2021). FinaleDB: a browser and database of cell-free DNA fragmentation patterns. *Bioinformatics* 37(16), 2502–2503. doi:10.1093/bioinformatics/btaa999
- Zhu, F. et al. (2018). The interaction landscape between transcription factors and the nucleosome. *Nature* 562, 76–81. doi:10.1038/s41586-018-0549-5

---

## Extended Data Note 1: Procedural AI-Assisted Derivation and Anti-Leakage Governance Record

*(Procedural context for Methods Section 4.1 and Extended Data Fig. 1; not an empirical claim in its own right.)*

This study was conducted under a human-directed, cross-model adversarial research workflow designed specifically to prevent adaptive overfitting, p-hacking, Goodharting, and selective reporting during AI-assisted method development. Scientific questions, split architecture, kill criteria, and release decisions were directed by the human principal investigator (O.J.R.). Mathematical derivation, software implementation, and exploratory iteration were performed by an AI implementer (Gemini Neon) strictly inside isolated development chromosome splits (`SANDBOX` on `DEV`). Independent read-only statistical, methodological, and code audits were conducted by a separate model family (Claude Fable / Opus) across 14 recorded audit passes (`docs/audit/AUDIT_LOG.md`), with edit rights strictly withheld from the auditor during all data and statistical passes.

Four auditable structural controls bound the work against AI-slop, Goodharting, and sandbagging concerns:

1. **Physical Single-Shot Data Seals and Cryptographic Pre-Registration:** All exploratory hillclimbing was quarantined to the `DEV` chromosome split (51.15% of human autosomes). Both `VAL_DEV` (25.34%) and `VAULT_FINAL` (23.51%) remained physically sealed behind first-line parser guards, frozen pre-registrations, SHA256-pinned scripts and inputs (`splits/AUDIT3_LOCK.json`, 58 hashes, lock SHA256 `eab2d7cc667fe91aaf0ff104d5e87331a316ebd69d2f76d97b1a5b22dde0d1e5`), and OS-level hard-refusal preflight checks verified by a 26-test refusal suite (`results/audit3_safeguard_tests.json`). `VAL_DEV` (`AUDIT 2`) and `VAULT_FINAL` (`AUDIT 3`) were each unsealed exactly once and permanently spent.
2. **Cross-Family Read-Only Adversarial Auditing:** Across 14 audit passes (`Pre-CP0` through `AUDIT 3` and Pass 14 pre-release verification), the independent auditor issued 42 numbered steers: 29 `[BLOCKING]` halts (preventing progression until verified closed on clean commits) and 13 `[WORDING]` refinements. One steer (`Steer 8`, Stage-1 scope/debt cap) was waived in full by O.J.R., and one (`Steer 6`) was waived in part. Every confirmatory verdict on `VAL_DEV` (Pass 9) and `VAULT_FINAL` (Pass 13) was independently recomputed by the auditor directly from committed JSON outputs and unmodified raw stdout logs. Pass 14 formally verified and closed the final three release-wording steers (Steers 26, 30, and 42) across the converged manuscript and figures (`7b17c82` / `9abdf9d`), leaving zero open steers.
3. **Verbatim Anti-Sandbagging Ledger of Kills, Withdrawals, and Provenance Disclosures:** Every negative result, retired branch, narrowed claim, and operational blemish remains committed verbatim in `KILL_REPORT.md`, `LAB_NOTEBOOK.md`, `AUDIT_STATE.md`, and Extended Data Fig. 1:
   - *Killed at CP1 / CP2:* Claim B phase-invariant single-window `S_cross` lost to lag autocorrelation on mouse MNase (0.5182 vs. 0.5270, ΔAUROC −0.00881) and was killed; the planned Stage-2 Rust crate was cancelled.
   - *Logged positive-control deviation:* `G1.0` `TA-AT` failed narrowband selectivity on yeast/mouse chemical dyads due to cleavage-proximal ±3.5-bp spikes (signed off by O.J.R.).
   - *Withdrawn or narrowed development-set claims (Passes 7–8):* The "240×" PFV ratio, "9/9 at p=0.001" Track 2 summary, "6-4PP Cell/Naked 23.2" ratio, "4/4 opposite-phase germline" claim, "8/8 strengthen" k-mer phrasing, and Track 3 pioneer core/edge eviction and negative-boundary claims were all formally withdrawn or narrowed after audit.
   - *Validation-holdout retirements (`AUDIT 2`):* `HIV1_293T_WT`, `cfDNA_Mono_160_175_Midpoint`, six weak secondary somatic arms (`SBS18`, `SBS5`, `SBS40`, `SBS12`, `SBS4_Lung`, `SBS4_Liver`), `F1` APOBEC (indeterminate), and `F2` Track 3 TFs (0/5 replicated) were retired before `VAULT_FINAL`; `F3` naked (6-4) photoproducts recurred in physical overlay, enforcing "consistent with" wording for all unpaired arms.
   - *Provenance disclosures (Steers 31, 35, 40, 41, 42f):* `AUDIT 2` ran from uncommitted runner scripts subsequently committed at `766b81a` (remedied by strict hard-refusal lockfiles before `AUDIT 3`); one draft pre-check script was aborted prior to any output (Steer 35); an AWS EC2 Spot worker reclaimed ~1 min after archiving all Track 4 outputs to S3 (Steer 41d); and a documentation-only edit to `AGENTS.md` occurred during the final seconds of the local `AUDIT 3` Track 1–2 run (Steer 42f).
   - *Pre-release internal review (`c2cb1d2`, `cceac8a`):* A fresh-context internal review subagent caught and fixed 7 bugs in the installable `weft_phase` CLI/package (including even-width BED centering and imbalanced paired-swap variance stabilization) prior to commit.
4. **Null Calibration and Deterministic Parity:** All estimators passed real-genome pseudo-event null calibration (200 disjoint replicates plus high-*N* pooled verification), synthetic zero-bias phase/mask oracles, and 15-digit numerical parity tests linking the release CLI (`weft_phase`) to the audited research scripts (`pilot/`).

---

## Supplementary Tables

### Supplementary Table S1. Complete development-set pan-cancer atlas (19 signatures) and 3/5/7-mer & central-mask robustness (8 focal + 2 flat controls)

#### Part A. All 19 pan-cancer somatic mutational signatures on the development set (primary mask *M* = 5 bp, rank-12 channel)

| Signature | Map-free *z* (rank-12) | Map-free *R* | Map-free *P* (1,000 draws) | Map-free φ | Physical *N* (in-window) | Physical amp (*f*₀) | Physical *R* | Physical *P* (1,000 draws) | Physical φ | Disposition |
| :--- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | :---: | ---: | :--- |
| SBS7a | 6.56 | 16.91 | ≤ 0.001 | +2.1° | 869,345 | 0.1676 | 39.26 | ≤ 0.001 | −1.1° | Primary → Confirmed |
| SBS7a+7b | 7.04 | 15.51 | ≤ 0.001 | +1.1° | 1,194,326 | 0.1556 | 53.66 | ≤ 0.001 | −0.8° | Pooled companion to SBS7a |
| SBS7c | 4.48 | 12.58 | ≤ 0.001 | −5.0° | 21,758 | 0.0921 | 8.11 | ≤ 0.001 | +7.5° | Secondary → Confirmed |
| SBS7d | 5.92 | 3.47 | ≤ 0.001 | +0.9° | 13,265 | 0.2114 | 28.22 | ≤ 0.001 | +1.2° | Primary → Confirmed |
| SBS4 (Liver ICGC) | 3.32 | 6.16 | ≤ 0.001 | +2.7° | 2,927 | 0.1027 | 3.14 | 0.008 | −13.5° | Secondary → Retired (val.) |
| SBS4 (Lung non-PCAWG) | 2.57 | 3.65 | ≤ 0.001 | +5.3° | 36,694 | 0.0418 | 4.29 | ≤ 0.001 | +6.2° | Secondary → Retired (val.) |
| SBS22 | 1.25 | 0.30 | 0.329 | +60.6° | 12,481 | 0.0156 | 0.45 | 0.801 | +27.2° | Flat control |
| SBS17b | 8.18 | 17.91 | ≤ 0.001 | +179.9° | 73,342 | 0.3713 | 24.98 | ≤ 0.001 | +178.6° | Primary → Confirmed |
| SBS17a | 7.89 | 14.69 | ≤ 0.001 | −179.1° | 24,951 | 0.3592 | 34.53 | ≤ 0.001 | −175.7° | Primary → Confirmed |
| SBS18 | 7.18 | 9.36 | ≤ 0.001 | −176.7° | 16,550 | 0.0807 | 3.57 | ≤ 0.001 | +172.7° | Secondary → Retired (val.) |
| SBS1 | 6.17 | 3.67 | ≤ 0.001 | −3.1° | 85,418 | 0.0770 | 11.99 | ≤ 0.001 | +10.6° | Primary → Confirmed |
| SBS2 | 0.53 | 0.51 | 0.143 | −9.3° | 38,480 | 0.0243 | 0.69 | 0.067 | −161.7° | APOBEC falsification (indet.) |
| SBS13 | 0.53 | 0.36 | 0.331 | −63.9° | 39,831 | 0.0327 | 1.89 | 0.010 | +171.4° | APOBEC falsification (indet.) |
| SBS9 | 2.42 | 3.17 | ≤ 0.001 | +177.9° | 5,824 | 0.0443 | 1.80 | 0.304 | −113.8° | Flat / weak physical |
| SBS5 | 5.34 | 5.80 | ≤ 0.001 | +173.8° | 308,779 | 0.0191 | 5.15 | ≤ 0.001 | −177.1° | Secondary → Retired (val.) |
| SBS40 | 5.86 | 4.24 | ≤ 0.001 | −172.8° | 112,333 | 0.0216 | 2.07 | ≤ 0.001 | +173.9° | Secondary → Retired (val.) |
| SBS3 | 2.02 | 0.80 | ≤ 0.001 | +151.5° | 59,945 | 0.0073 | 0.64 | 0.133 | +155.5° | Flat control |
| SBS12 | 4.60 | 27.65 | ≤ 0.001 | +174.9° | 4,156 | 0.0986 | 7.33 | 0.002 | +173.3° | Secondary → Retired (val.) |
| MMR-deficient pool | 2.35 | 0.85 | 0.005 | +176.9° | 36,005 | 0.0131 | 0.98 | 0.417 | −164.1° | Flat control |

#### Part B. Higher-order 3/5/7-mer conditioning and *M* = 5, 10, 15 bp central-mask stress test (development set)

Fixed-frequency relative amplitudes at 10.3 bp (matching the locked-test convention) and 200-shift family-wise error-corrected *P*-values on in-window nucleosomal sites (counts slightly below Part A because 7-mer conditioning requires unambiguous flanking bases across the 7-mer window), alongside rank-12 map-free narrowband ratio *R* and donor-blocked *z* across central-mask widths *M* = 5, 10, and 15 bp.

| Signature | *N* (in-win) | 3-mer *R* / amp (*f*₀) | 5-mer *R* / amp (*f*₀) | 7-mer *R* / amp (*f*₀) | 7-mer φ (*P*) | *M* = 5 rank-12 *R* (*z*) | *M* = 10 rank-12 *R* (*z*) | *M* = 15 rank-12 *R* (*z*) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SBS1 | 78,183 | 12.91 / 0.0811 | 16.13 / 0.0856 | 16.37 / 0.0841 | +10.8° (≤ 0.005) | 5.51 (6.30) | 2.11 (5.70) | 3.41 (6.72) |
| SBS7a | 787,829 | 39.07 / 0.1734 | 59.62 / 0.1745 | 166.33 / 0.1618 | −1.2° (≤ 0.005) | 9.54 (7.29) | 11.94 (6.71) | 6.26 (6.02) |
| SBS4 (Lung) | 33,170 | 4.51 / 0.0425 | 3.73 / 0.0431 | 3.65 / 0.0398 | +7.7° (0.010) | 1.26 (2.83) | 3.95 (2.66) | 1.63 (2.71) |
| SBS17b | 67,143 | 25.94 / 0.3826 | 34.74 / 0.3857 | 48.73 / 0.3956 | +178.4° (≤ 0.005) | 16.12 (8.23) | 8.37 (8.26) | 4.65 (8.24) |
| SBS18 | 15,045 | 3.86 / 0.0846 | 4.08 / 0.0842 | 6.28 / 0.0904 | +174.4° (≤ 0.005) | 11.86 (7.41) | 7.35 (6.85) | 4.84 (5.87) |
| SBS12 | 3,750 | 3.96 / 0.0967 | 4.64 / 0.0946 | 6.49 / 0.1079 | +177.0° (≤ 0.005) | 19.36 (4.34) | 6.98 (4.10) | 3.79 (3.84) |
| SBS5 | 279,422 | 5.61 / 0.0186 | 6.20 / 0.0197 | 8.02 / 0.0228 | +179.4° (≤ 0.005) | 11.62 (5.94) | 2.81 (4.62) | 6.01 (5.05) |
| SBS40 | 101,963 | 2.56 / 0.0247 | 3.55 / 0.0261 | 7.61 / 0.0309 | +177.5° (≤ 0.005) | 5.24 (6.18) | 3.70 (6.05) | 4.37 (4.33) |
| SBS3 (flat ctrl) | 54,226 | 0.77 / 0.0085 | 1.01 / 0.0120 | 1.17 / 0.0151 | +173.8° (0.035) | 1.29 (2.36) | 1.24 (1.36) | 1.62 (1.67) |
| MMR-deficient pool (flat ctrl) | 32,573 | 0.82 / 0.0106 | 0.17 / 0.0026 | 0.45 / 0.0056 | −153.9° (0.781) | 0.78 (1.87) | 0.18 (1.15) | 0.37 (1.07) |

---

### Supplementary Table S2. Validation holdout replication and falsification matrix

All arms evaluated once on the six validation-holdout chromosomes (chr4, chr6, chr12, chr14, chr18, chr21; 25.34% of human autosomes) using the frozen development-set estimator.

| Group | Arm | In-window *N* | Physical φ | \|Δφ vs. dev.\| | Physical amp (*f*₀) | Amp ratio | Physical *R* | $\Delta_{\mathrm{nb}}$ lo95 | *P* (1,000 draws) | Outcome |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| Primary (10/12) | SBS7a | 483,874 | +1.0° | 2.2° | 0.1554 | 0.93× | 34.59 | +0.927 | ≤ 0.001 | Pass → Carried |
| Primary | SBS7d | 7,245 | −0.9° | 2.1° | 0.2058 | 0.97× | 26.86 | +0.927 | ≤ 0.001 | Pass → Carried |
| Primary | SBS17a | 13,305 | +177.6° | 6.8° | 0.3330 | 0.93× | 13.55 | +2.843 | ≤ 0.001 | Pass → Carried |
| Primary | SBS17b | 40,081 | +179.2° | 0.5° | 0.3472 | 0.94× | 50.07 | +3.384 | ≤ 0.001 | Pass → Carried |
| Primary | SBS1 | 39,374 | −2.0° | 12.6° | 0.0669 | 0.87× | 6.53 | +0.095 | ≤ 0.001 | Pass → Carried |
| Primary | PFV (cells vs. naked) | 7,254 | +174.8° | 8.7° | 0.2313 | 0.83× | 8.91 | +1.030 | ≤ 0.001 | Pass → Carried |
| Primary | MLV (K562) | 6,018 | +179.5° | 3.9° | 0.2593 | 1.02× | 31.41 | +1.546 | ≤ 0.001 | Pass → Carried |
| Primary | HIV-1 (HEK293T WT) | 17,169 | +162.8° | 3.0° | 0.1008 | 0.66× | 1.52 | −0.090 | ≤ 0.001 | **Fail (ii) → Retired** |
| Primary | UV CPD (A375 vs. naked) | 198,934 | +0.3° | 2.4° | 0.0676 | 0.90× | 52.98 | +0.127 | ≤ 0.001 | Pass → Carried |
| Primary | UV CPD (GM12878) | 111,156 | −6.8° | 1.2° | 0.0491 | 0.97× | 15.48 | +0.050 | ≤ 0.001 | Pass → Carried |
| Primary | Plasma cfDNA 5' ends (IH02) | 62,200 | −7.9° | 13.3° | 0.0888 | 0.96× | 14.79 | +0.211 | ≤ 0.001 | Pass → Carried |
| Primary | Plasma cfDNA midpoints (160–175 bp) | 51,211 | −169.6° | 6.7° | 0.0322 | 0.85× | 2.68 | −0.013 | 0.006 | **Fail (ii) → Retired** |
| Secondary (3/9) | SBS7c | 13,092 | −7.0° | 14.5° | 0.0910 | 0.99× | 17.08 | +0.155 | ≤ 0.001 | Pass → Carried |
| Secondary | SBS18 | 8,127 | +177.7° | 5.0° | 0.0581 | 0.72× | 1.74 | −0.132 | 0.035 | **Fail (ii) → Retired** |
| Secondary | SBS5 | 162,484 | +171.0° | 12.0° | 0.0184 | 0.96× | 2.02 | −0.005 | ≤ 0.001 | **Fail (ii) → Retired** |
| Secondary | SBS4 (Lung non-PCAWG) | 19,043 | +21.3° | 15.1° | 0.0326 | 0.78× | 1.08 | −0.073 | 0.065 | **Fail (i,ii) → Retired** |
| Secondary | SBS40 | 58,904 | −168.4° | 17.7° | 0.0184 | 0.85× | 2.68 | −0.018 | 0.011 | **Fail (ii) → Retired** |
| Secondary | SBS12 | 2,423 | −171.1° | 15.6° | 0.1666 | 1.69× | 7.18 | −0.017 | ≤ 0.001 | **Fail (ii) → Retired** |
| Secondary | SBS4 (Liver ICGC) | 1,516 | −40.1° | 26.6° | 0.1014 | 0.99× | 3.48 | −0.505 | 0.128 | **Fail (i,ii) → Retired** |
| Secondary | 1000G rare non-CpG (map-free) | 75,861 pairs | +177.3° | 16.4° | *(z = 3.43)* | — | 3.47 | — | ≤ 0.001 | Pass → Carried (sequence-level only) |
| Secondary | PFV ±36.5-bp docking (cells − naked) | 7,254 | — | — | +2.094 excess | — | — | — | ≤ 0.001 | Pass → Carried |
| Descriptive | HIV-1 pooled HeLa (2 untreated + 6 SON/SRRM2 KD; dev. −138°) | 341 | −117.3° | 20.4° | 0.1203 | 0.58× | 0.65 | −3.011 | 0.683 | Underpowered; retired |
| Falsification | APOBEC SBS2 / SBS13 | 18,978 / 19,536 | +158.1° / −156.3° | — | — | — | 1.59 / 0.64 | — | 0.034 / 0.246 | Indeterminate |
| Falsification | 5 transcription factors (NRF1, MAX, SPI1, SOX2, FOXA1) | 1,369–19,990 | — | 16.7°–48.0° | 0.012–0.062 | — | 0.09–1.23 | — | 0.050–0.973 | **0/5 replicate → Retired** |
| Falsification | Naked UV (6-4)PP (GSE98025) | 237,593 | −176.1° | — | 0.0457 | — | 11.25 | — | ≤ 0.001 | **Physical-only artifact recurs** (map-free *R* = 0.18) |

---

### Supplementary Table S3. Complete development-set retroviral/transposon, UV/DSB/cfDNA/germline catalog and 16-cell germline Bonferroni grid

#### Part A. Retroviral and DNA transposon integration arms (development set, primary mask *M* = 12 bp, rank-12 channel)

| Arm | Thinned *N* | Map-free *z* | Map-free *R* | Map-free φ | Physical *N* | Physical amp (*f*₀) | Physical *R* | Physical *P* | Physical φ | SHL ±3.5 excess (arm alone) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| PFV wild-type (cells) | 33,702 | 23.92 | 4.16 | −177.0° | 12,126 | 0.2782 | 6.03 | ≤ 0.001 | −176.5° | +2.578 |
| PFV GAG R540Q (cells) | 17,308 | 15.55 | 3.85 | +177.5° | 6,041 | 0.2411 | 9.33 | ≤ 0.001 | +178.6° | +2.437 |
| PFV naked human DNA | 542,731 | 2.20 | 0.90 | −32.3° | 204,213 | 0.0092 | 0.22 | 0.074 | +162.8° | −0.095 |
| Simian FV wild-type (cells) | 6,059 | 10.59 | 2.87 | +178.4° | 1,958 | 0.1919 | 4.37 | ≤ 0.001 | −172.8° | +1.386 |
| HIV-1 pooled HeLa (2 untreated + 6 SON/SRRM2 KD) | 2,275 | 3.95 | 1.50 | +173.0° | 864 | 0.2064 | 7.44 | 0.011 | −137.7° | +1.045 |
| HIV-1 HEK293T WT | 108,515 | 29.53 | 1.33 | +179.4° | 41,012 | 0.1522 | 2.63 | ≤ 0.001 | +165.7° | +1.063 |
| HIV-1 HEK293T SETD2-KO | 60,621 | 23.62 | 1.39 | +176.4° | 23,274 | 0.1534 | 2.49 | ≤ 0.001 | +175.0° | +1.146 |
| HIV-1 U2OS WT | 174,159 | 29.81 | 1.25 | −179.8° | 60,525 | 0.1221 | 1.65 | ≤ 0.001 | +166.6° | +0.964 |
| HIV-1 U2OS CPSF6-KD | 109,094 | 33.13 | 1.46 | +178.5° | 32,687 | 0.1613 | 2.65 | ≤ 0.001 | +172.9° | +1.119 |
| MLV K562 WT | 31,549 | 12.96 | 2.58 | +179.7° | 13,405 | 0.2536 | 45.25 | ≤ 0.001 | +175.6° | +0.764 |
| piggyBat WT (HCT116, vs. unused TTAA) | 6,890 | 0.17 | 0.47 | +155.1° | 2,680 | 0.1107 | 2.63 | 0.027 | −173.5° | +0.179 |
| piggyBat mutant (HCT116, vs. unused TTAA) | 37,256 | 1.47 | 1.41 | +155.3° | 15,428 | 0.0905 | 7.21 | ≤ 0.001 | −175.8° | +0.068 |

*Note:* The cellular-minus-naked SHL ±3.5 docking contrast cited in Section 2.3 (+2.673) equals PFV wild-type (+2.578) minus PFV naked human DNA (−0.095).

#### Part B. DNA damage, repair, double-strand breaks, plasma cfDNA, and germline arms (development set, 17 arms; primary mask *M* = 6 bp for UV/DSB/cfDNA and *M* = 5 bp for germline, rank-12 channel)

| Arm | Thinned *N* | Map-free *z* | Map-free *R* | Map-free φ | Physical *N* | Physical amp (*f*₀) | Physical *R* | Physical *P* | Physical φ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| UV CPD cellular (A375, GSE119249) | 1,332,211 | 10.68 | 10.00 | +0.9° | 480,287 | 0.0755 | 112.86 | ≤ 0.001 | −2.1° |
| UV CPD naked DNA (GSE119249) | 1,256,360 | 1.33 | 2.57 | −96.3° | 455,508 | 0.0086 | 2.44 | 0.019 | +173.2° |
| UV CPD 0 h (NHF1, 1 sample) | 1,187,502 | 9.55 | 3.31 | −5.7° | 427,561 | 0.0175 | 2.66 | ≤ 0.001 | −4.3° |
| UV CPD 24 h (NHF1, 1 sample) | 1,045,224 | 6.66 | 2.54 | −2.4° | 377,222 | 0.0032 | 0.51 | 0.099 | −117.2° |
| UV CPD GM12878 (GSE98025) | 576,545 | 9.90 | 7.70 | +4.5° | 199,770 | 0.0505 | 18.91 | ≤ 0.001 | −5.6° |
| UV (6-4)PP cellular (GSE98025) | 964,485 | 6.99 | 1.52 | −7.5° | 356,005 | 0.0093 | 0.21 | 0.052 | −4.7° |
| UV (6-4)PP naked DNA (GSE98025) | 1,228,887 | 1.51 | 0.16 | +0.3° | 443,545 | 0.0478 | 14.47 | ≤ 0.001 | +179.0° |
| TOP2 CC-seq VP16 (RPE-1) | 200,142 | 4.40 | 0.26 | +6.4° | 65,492 | 0.0320 | 0.28 | ≤ 0.001 | −172.0° |
| TOP2 CC-seq untreated (RPE-1) | 1,933 | 2.01 | 0.19 | −169.6° | 459 | 0.1390 | 0.46 | 0.259 | +136.4° |
| Plasma cfDNA 5' ends (IH02, 100–150 bp) | 298,074 | 9.86 | 7.68 | −2.1° | 105,232 | 0.0928 | 16.80 | ≤ 0.001 | +5.4° |
| Plasma cfDNA midpoints (IH02, 160–175 bp) | 226,651 | 4.02 | 4.03 | +175.0° | 84,507 | 0.0378 | 9.77 | ≤ 0.001 | −176.3° |
| 1000G phased AC=1 CpG / non-CpG (2 arms) | 0 | — | — | — | 0 | — | — | — | — |
| CEPH paternal sperm DNMs | 1,185 | 1.08 | 0.53 | +129.9° | 453 | 0.0466 | 0.31 | 0.889 | −152.2° |
| CEPH maternal oocyte DNMs | 274 | 0.56 | 0.10 | −119.4° | 106 | 0.1323 | 0.32 | 0.937 | −177.8° |
| denovo-db WGS DNMs | 36,645 | 1.99 | 1.82 | +173.9° | 13,351 | 0.0152 | 0.42 | 0.852 | +105.9° |
| Mouse meiotic SPO11 DSBs (mm9) | 445,300 | 5.33 | 0.46 | +178.9° | 55,299 | 0.0136 | 1.21 | 0.006 | +13.8° |

#### Part C. 1000 Genomes development-set 16-cell Bonferroni grid (chr19 + chr22)

| Variant class | Mask | Template | *z* | *R* | Raw *P* | Bonferroni *P* (×16) | φ | Clears Bonf. & *R* ≥ 2 |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: |
| Rare AC=2–5 CpG | 5 bp | WW/SS | 0.22 | 0.13 | 0.8591 | 1.0000 | −53.0° | No |
| Rare AC=2–5 CpG | 5 bp | rank-12 | 1.97 | 2.35 | 0.0190 | 0.3037 | −22.5° | No |
| Rare AC=2–5 CpG | 10 bp | WW/SS | 0.40 | 0.17 | 0.8601 | 1.0000 | +65.4° | No |
| Rare AC=2–5 CpG | 10 bp | rank-12 | 2.39 | 3.05 | 0.0050 | 0.0800 | −1.9° | No |
| Rare AC=2–5 non-CpG | 5 bp | WW/SS | 2.01 | 1.66 | 0.0320 | 0.5115 | −157.5° | No |
| Rare AC=2–5 non-CpG | 5 bp | rank-12 | 4.88 | 9.63 | ≤ 0.001 | 0.0160 | −166.3° | **Yes** |
| Rare AC=2–5 non-CpG | 10 bp | WW/SS | 1.80 | 0.98 | 0.0789 | 1.0000 | −156.9° | No |
| Rare AC=2–5 non-CpG | 10 bp | rank-12 | 4.18 | 4.34 | ≤ 0.001 | 0.0160 | −168.4° | **Yes** |
| Common AF ≥ 5% CpG | 5 bp | WW/SS | 1.37 | 1.84 | 0.2627 | 1.0000 | −58.0° | No |
| Common AF ≥ 5% CpG | 5 bp | rank-12 | 1.92 | 1.13 | 0.0490 | 0.7832 | −29.1° | No |
| Common AF ≥ 5% CpG | 10 bp | WW/SS | 0.55 | 0.71 | 0.7702 | 1.0000 | −78.0° | No |
| Common AF ≥ 5% CpG | 10 bp | rank-12 | 2.05 | 1.78 | 0.0380 | 0.6074 | −52.5° | No |
| Common AF ≥ 5% non-CpG | 5 bp | WW/SS | 0.42 | 0.17 | 0.8521 | 1.0000 | +153.3° | No |
| Common AF ≥ 5% non-CpG | 5 bp | rank-12 | 2.71 | 1.66 | ≤ 0.001 | 0.0160 | −156.5° | No (*R* < 2) |
| Common AF ≥ 5% non-CpG | 10 bp | WW/SS | 1.21 | 0.38 | 0.3756 | 1.0000 | +157.8° | No |
| Common AF ≥ 5% non-CpG | 10 bp | rank-12 | 2.92 | 1.51 | ≤ 0.001 | 0.0160 | −164.3° | No (*R* < 2) |

---

### Supplementary Table S4. Complete development-set 20-TF pioneer versus non-pioneer atlas and PFV positive control

Single uninterrupted development-set run across 201 UniBind Robust DAMO BED files (analytic *P*-criterion-only 80%-power detectable relative amplitude in parentheses, not a joint-gate injection). Exactly 3 of 20 TFs pass the physical bound-over-unbound gate (SPI1, MAX, NRF1; 1/13 pioneers vs. 2/6 non-pioneers); 0 of 20 pass both map-free and physical criteria; among all 80 map-free cells (20 TFs × 2 masks × 2 templates), FOXA1 (15-bp mask, rank-12: *R* = 3.98, peak period 10.00 bp, *P* ≤ 0.001, *P*(*f*₀) = 0.012) and SOX2 (15-bp mask, WW/SS: *R* = 2.36, peak period 10.60 bp, *P* ≤ 0.001, *P*(*f*₀) = 0.067) clear the map-free gate. No negative boundary is claimed.

| Factor | Role | Width | Bound *N* | Unbound *N* | Map-free *M* = 15 rank-12 (*z*, *R*, *P*, $P(f_0)$, *P*\*) | Physical B/U *N* | Physical amp (*f*₀; MDE₈₀ *P*-only) | Physical B/U *R* | Physical *P* | Physical φ | Passes physical |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :---: | ---: | :---: | ---: | :---: |
| FOXA1 | Pioneer | 12 | 102,517 | 65,261 | *z* = 2.1, *R* = 3.98, ≤ 0.001, 0.012, 10.00 bp | 36,398 | 5.0% (4.4%) | 1.22 | 0.002 | −152.4° | No |
| FOXA2 | Pioneer | 11 | 107,675 | 70,830 | *z* = 0.9, *R* = 1.14, ≤ 0.001, 0.421, 10.00 bp | 38,979 | 3.5% (4.2%) | 1.26 | 0.017 | −165.5° | No |
| GATA3 | Pioneer | 8 | 56,780 | 44,976 | *z* = 1.1, *R* = 1.05, 0.063, 0.281, 10.60 bp | 21,088 | 3.0% (5.5%) | 0.81 | 0.163 | −144.6° | No |
| ESR1 | Pioneer | 17 | 51,960 | 34,059 | *z* = 0.3, *R* = 0.15, 0.689, 0.928, 10.60 bp | 21,002 | 2.4% (5.9%) | 0.38 | 0.482 | −175.9° | No |
| SPI1 | Pioneer | 20 | 80,415 | 38,240 | *z* = 0.5, *R* = 1.16, ≤ 0.001, 0.783, 10.60 bp | 30,536 | 5.4% (5.2%) | 2.10 | 0.005 | −75.4° | **Yes** |
| NR3C1 | Pioneer | 17 | 39,811 | 30,635 | *z* = 1.0, *R* = 1.09, 0.262, 0.393, 10.00 bp | 15,047 | 6.0% (6.4%) | 0.85 | 0.005 | +78.7° | No |
| CEBPA | Pioneer | 12 | 37,651 | 21,840 | *z* = 1.5, *R* = 0.72, 0.243, 0.115, 10.14 bp | 13,729 | 4.2% (7.4%) | 0.91 | 0.117 | +164.4° | No |
| CEBPB | Pioneer | 10 | 60,131 | 31,318 | *z* = 0.6, *R* = 0.59, 0.288, 0.680, 10.00 bp | 21,516 | 4.9% (6.2%) | 1.01 | 0.046 | −10.0° | No |
| POU5F1 | Pioneer | 11 | 21,250 | 16,021 | *z* = 0.2, *R* = 0.22, 0.416, 0.956, 10.60 bp | 8,285 | 5.0% (9.1%) | 0.27 | 0.278 | +126.4° | No |
| SOX2 | Pioneer | 11 | 48,918 | 38,948 | *z* = 0.7, *R* = 1.32, ≤ 0.001, 0.589, 10.60 bp | 17,773 | 6.4% (5.7%) | 1.96 | 0.005 | −74.7° | No (*R* = 1.961) |
| KLF4 | Pioneer | 12 | 23,546 | 14,790 | *z* = 0.4, *R* = 0.14, 0.953, 0.836, 10.60 bp | 9,113 | 7.0% (9.0%) | 0.77 | 0.017 | −111.4° | No |
| TP53 | Pioneer | 18 | 25,175 | 18,053 | *z* = 0.2, *R* = 0.48, 0.485, 0.949, 10.00 bp | 9,554 | 3.5% (8.3%) | 0.49 | 0.566 | +171.6° | No |
| ASCL1 | Pioneer | 10 | 30,383 | 19,994 | *z* = 0.9, *R* = 1.53, 0.146, 0.413, 10.60 bp | 11,742 | 5.0% (7.9%) | 0.93 | 0.102 | −61.4° | No |
| CTCF | Organizer | 19 | 71,008 | 38,581 | *z* = 2.2, *R* = 0.61, ≤ 0.001, 0.012, 10.00 bp | 27,104 | 3.0% (5.6%) | 0.25 | 0.138 | +146.3° | No |
| MAX | Non-pioneer | 10 | 63,472 | 40,943 | *z* = 1.3, *R* = 0.75, 0.370, 0.191, 10.29 bp | 24,341 | 5.9% (5.5%) | 2.26 | 0.004 | −59.8° | **Yes** |
| YY1 | Non-pioneer | 12 | 39,754 | 27,026 | *z* = 0.6, *R* = 0.11, 0.748, 0.673, 10.60 bp | 13,290 | 1.0% (6.9%) | 0.13 | 0.813 | −131.9° | No |
| MYC | Non-pioneer | 12 | 51,989 | 38,760 | *z* = 0.7, *R* = 0.20, 0.724, 0.624, 10.00 bp | 18,420 | 5.4% (5.7%) | 1.20 | 0.011 | +17.2° | No |
| CREB1 | Non-pioneer | 13 | 31,303 | 23,636 | *z* = 1.4, *R* = 0.61, 0.129, 0.125, 10.60 bp | 10,951 | 4.5% (7.4%) | 1.75 | 0.226 | −0.0° | No |
| SP1 | Non-pioneer | 15 | 35,939 | 24,163 | *z* = 0.2, *R* = 0.76, 0.493, 0.964, 10.60 bp | 13,094 | 3.1% (7.0%) | 0.21 | 0.310 | +40.0° | No |
| NRF1 | Non-pioneer | 11 | 12,180 | 3,411 | *z* = 0.6, *R* = 0.16, 0.844, 0.687, 10.00 bp | 3,792 | 16.3% (18.9%) | 2.91 | 0.031 | +120.1° | **Yes** |
| PFV WT (positive control) | Pos. control | 2 (TSD) | 33,705 | 33,573 | *z* = 22.6, *R* = 3.62, ≤ 0.001, ≤ 0.001, 10.39 bp | 12,131 | 19.1% (6.4%) | 3.27 | ≤ 0.001 | −174.7° | **Yes** |

---

### Supplementary Table S5. Real-genome null calibration, injected 10.3-bp joint-criterion power curves, synthetic phase oracles, and dyad symmetry audit

#### Part A. Real-genome pseudo-event null calibration (200 disjoint replicates)

All real-genome null checks ran on whole-147-bp-valid unique non-repeat human development-set sequence; per-replicate sample sizes are moderate (mean 454–694 events; 240 in-window) and were supplemented by an independent auditor high-*N* pooled check (`pilot/pass8_null_pooled_check.py`).

| Configuration | Replicates | Mean *N* / rep | Reject *P* ≤ 0.05 | Reject *P* ≤ 0.05 & *R* ≥ 2 |
| :--- | ---: | ---: | ---: | ---: |
| Map-free rank-12, off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 7.0% | 2.0% |
| Map-free WW/SS, off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 3.0% | 1.0% |
| Map-free rank-12, all events, donor flips (*M* = 5 bp) | 200 | 694.1 | 5.0% | 3.0% |
| Map-free rank-12, unmasked legacy controls (*M* = 5 bp) | 200 | 453.8 | 6.5% | 2.0% |
| Map-free rank-12, 10-kb block flips (*M* = 5 bp) | 200 | 694.1 | 5.5% | 2.5% |
| Map-free rank-12, 10-kb block flips (*M* = 6 bp) | 200 | 694.1 | 6.0% | 3.5% |
| Map-free rank-12, 10-kb block flips (*M* = 12 bp) | 200 | 694.1 | 5.0% | 1.0% |
| Physical dyad overlay, expectation-normalized shift null | 200 | 240.3 (in-win) | 3.5% | 2.5% |

#### Part B. Injected 10.3-bp signal joint-criterion power calibration (development set)

Joint detection power (*P* ≤ 0.05, *R* ≥ 2, and correct rotational sign; physical overlay additionally requiring positive lower 95% $\Delta_{\mathrm{nb}}$ CI) across injected 10.3-bp modulation amplitudes (2%, 5%, 10%) and sample sizes *N* (visualized in Extended Data Fig. 2; `results/sandbox_v07_null_and_power_audit.json`).

| Estimator / Mask | Injected amp | *N* = 5,000 | *N* = 10,000 | *N* = 20,000 | *N* = 50,000 | *N* = 100,000 | *N* = 200,000 |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Physical dyad overlay (in-window *N*) | 2% | 0.030 | 0.065 | 0.125 | 0.435 | 0.855 | 0.975 |
| Physical dyad overlay (in-window *N*) | 5% | 0.265 | 0.700 | 0.885 | 1.000 | 1.000 | 1.000 |
| Physical dyad overlay (in-window *N*) | 10% | 0.850 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| Map-free rank-12 (*M* = 5 bp) | 5% | 0.004 | 0.004 | 0.008 | 0.062 | 0.226 | 0.622 |
| Map-free WW/SS (*M* = 5 bp) | 5% | 0.000 | 0.002 | 0.010 | 0.024 | 0.026 | 0.166 |
| Map-free rank-12 (*M* = 5 bp) | 10% | 0.014 | 0.040 | 0.124 | 0.628 | 0.960 | 1.000 |
| Map-free WW/SS (*M* = 5 bp) | 10% | 0.004 | 0.008 | 0.028 | 0.162 | 0.532 | 0.920 |
| Map-free rank-12 (*M* = 12 bp) | 5% | 0.002 | 0.006 | 0.012 | 0.114 | 0.374 | 0.878 |
| Map-free WW/SS (*M* = 12 bp) | 5% | 0.000 | 0.004 | 0.008 | 0.038 | 0.140 | 0.444 |
| Map-free rank-12 (*M* = 12 bp) | 10% | 0.032 | 0.064 | 0.204 | 0.824 | 0.996 | 1.000 |
| Map-free WW/SS (*M* = 12 bp) | 10% | 0.002 | 0.016 | 0.084 | 0.458 | 0.870 | 1.000 |
| Map-free rank-12 (*M* = 15 bp) | 10% | 0.012 | 0.058 | 0.248 | 0.842 | 0.998 | 1.000 |
| Map-free WW/SS (*M* = 15 bp) | 10% | 0.008 | 0.012 | 0.040 | 0.330 | 0.782 | 0.994 |

*Synthetic phase/mask oracles:* Maximum phase error across *M* ∈ {0, 5, 10, 12, 15} bp = 0.0000000000° (`results/sandbox_v01_mc_null_calibration.json`).
*HeLa chemical dyad symmetry audit (GSE296340, locked test set, 612,876 dyads):* Shift 0 bp (published) = +145.15°; shift −1 bp (adopted) = −179.81°; shift −2 bp = −144.78° (`results/audit3_vault_dyads_qc.json`).

---

### Supplementary Table S6. Public datasets, coordinate conventions, and plain-language-to-repository artifact key

| Manuscript term / Dataset | Source / Accession | Build & center convention | Repository key / artifact path |
| :--- | :--- | :--- | :--- |
| Development set | Locked human split (11 chroms, 51.15%) | GRCh38 | `DEV` (`splits/human_chrom_splits.tsv`) |
| Validation holdout | Locked human split (6 chroms, 25.34%) | GRCh38 | `VAL_DEV` (`results/audit2_valdev_summary.json`) |
| Locked test set | Locked human split (5 chroms, 23.51%) | GRCh38 | `VAULT_FINAL` (`results/audit3_vault_summary.json`) |
| Map-free estimator (mouse template) | Mouse ESC H4S47C dyads (`GSE82127`) | mm9 → frozen JSON (7.6 kB) | `A1` / `rank12` (`weft_phase/data/mouse_esc_templates_v1.json`) |
| Physical dyad overlay | Human HeLa H4S47C (`GSE296340`; Li et al., 2026) | GRCh38, −1 bp symmetry shift | `A2` (`results/audit3_vault_dyads_qc.json`) |
| Pan-cancer somatic mutations | PCAWG + non-PCAWG (Alexandrov 2020) | GRCh37 → GRCh38 (+ strand), *M* = 5 | `Track 1` (`results/audit3_vault_track1.json`, `sandbox_v01`) |
| PFV cells vs. naked DNA | Lesbats et al. 2017 (`GSE97973`, `GSM2584468`) | GRCh38, 2-bp TSD half-int, *M* = 12 | `Track 2` (`results/audit3_vault_track2.json`, `sandbox_v03`) |
| MLV K562 integration | LaFave et al. 2014 | GRCh37 → GRCh38, 4-bp TSD half-int | `MLV_K562_WT` (`results/audit3_vault_track2.json`) |
| HIV-1 & piggyBat comparators | `GSE264152`, `GSE279615`, `GSE245531` | 1-bp / TTAA half-int, *M* = 12 | `sandbox_v03_retroviral_causal.json` |
| UV CPD A375 cells vs. naked | Elliott et al. 2018 (`GSE119249`) | GRCh37 → GRCh38, dimer half-int, *M* = 6 | `Track 4a` (`results/audit3_vault_track4.json`) |
| UV CPD GM12878 & (6-4)PP | Hu et al. 2017 (`GSE98025`) | GRCh37 → GRCh38, dimer half-int, *M* = 6 | `results/audit3_vault_track4.json`, `audit2_valdev_track4.json` |
| TOP2 & mouse SPO11 DSBs | `GSE136943` (RPE-1), `GSE84689` (mouse) | 4-bp staggered / mm10 → mm9 | `results/sandbox_v05_track4_atlas.json` |
| Plasma cfDNA (IH02, IH01, BH01) | Snyder 2016 (`GSE71378`) via FinaleDB | GRCh38 `EE86275/74/17`, 5' end, *M* = 6 | `results/audit3_vault_track4.json` |
| 1000G rare non-CpG germline | Byrska-Bishop 2022 (NYGC 30× phased) | GRCh38 chr16+20, AC = 2–5, *M* = 5 | `results/audit3_vault_track4.json`, `sandbox_v05c_germline_1kgp.json` |
| 20-TF pioneer panel | UniBind 2021 Robust DAMO (201 BEDs) | GRCh38, dominant width *W*, *M* = 15 | `Track 3` (`results/sandbox_v04_pioneer_tfs.json`) |
