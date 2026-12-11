# Reading nucleosome rotational phase of pooled genomic events from sequence

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** Nucleosomal DNA rotates its minor groove every ~10.3 bp, biasing mutagenesis, retroviral integration, ultraviolet damage and plasma DNA cleavage. Aligning events to a borrowed nucleosome map is sensitive where a reliable map exists, but base-pair maps are unavailable for most species and can carry silent 1-bp offsets rotating phases by ~35°.

**Results:** We introduce WEFT-Phase, testing whether sequence around pooled genomic events carries the ~10.3-bp nucleosomal dinucleotide pattern using a covariance-weighted 16-dinucleotide template learned once from mouse chemical dyads. Across established human rotational benchmarks, the mouse template predicted all 13 map-based phases within 12.8° and outperformed AT/GC (WW/SS) scoring, tightening phase precision across all 14 human test datasets and 278 healthy plasma samples (phase SD 3.4° versus 5.1°), where a 1.18-fold cohort shift exceeded within-cohort spread. Paired cellular-versus-naked controls separated chromatin phasing from sequence preference, caught a 1-bp HeLa map shift, exposed motif self-periodicity in transcription-factor sites, and revealed opposing naked-DNA photochemistry for (6-4) photoproducts. Without target maps, the mouse template replicated published outward ultraviolet damage in *Drosophila* and *Caenorhabditis elegans* outside periodic A/T clusters.

**Conclusion:** Covariance-weighted 16-dinucleotide projection provides a calibrated map-free estimator and coordinate-independent check for pooled rotational chromatin analysis across eukaryotes when paired controls exclude non-chromatin periodicity.

---

## 1. Introduction

The nucleosome wraps 147 bp of duplex DNA around a histone octamer, alternating minor- and major-groove exposure every ~10.3 bp [1]. Sequence-dependent bending favours AT-rich dinucleotides (AA, AT, TA, TT; WW) where the minor groove faces inward toward the histones and GC-rich dinucleotides (CC, CG, GC, GG; SS) half a turn away where it faces outward [2, 3, 38]. Although intrinsic DNA mechanics explain only part of translational nucleosome occupancy *in vivo* relative to chromatin remodellers and trans-acting barriers [39–41], rotational orientation around the histone surface remains strongly coupled to DNA sequence across cell types. This periodic exposure leaves opposite-phase footprints across diverse biological processes: ultraviolet photolesions and melanoma mutations concentrate on outward-facing minor grooves through formation and repair dynamics [4–7, 19], retroviral integrations and SBS17a/b cancer mutations concentrate half a turn away on outward-facing major grooves (inward-facing minor grooves) [4, 8, 42], and nuclease cleavage in blood generates a ~10-bp ladder of short cell-free DNA (cfDNA) fragments with outward-facing 5' ends [26, 43, 44].

Aligning genomic events onto an external nucleosome map—even one borrowed from another human cell line—is standard and remains the most sensitive approach whenever a reliable map exists, because rotational preference transfers across tissues [4]. Sequence-based estimation adds value in three distinct regimes: organisms lacking base-pair chemical maps (H4S47C; [9–11]), an independent reference check immune to silent 1-bp (~35°) map coordinate offsets, and uniform screening across hundreds of libraries without matched maps. This carries an explicit power trade-off: as calibrated below, a borrowed map needs roughly tenfold fewer events than sequence-only inference to detect weak modulations.

Searching flanking sequences around pooled events for ~10-bp A/T periodicity has a long history in nucleosome, retroviral and cfDNA studies [2, 8, 26, 42]. WEFT-Phase formalises this idea into a calibrated, covariance-weighted 16-dinucleotide projection learned once from mouse embryonic stem cell chemical dyads [10]. Crucially, the sequence estimator reads phase relative to *sequence-encoded rotational preference*, not mapped nucleosome occupancy: it assumes sampled nucleosomes follow sequence preference, while events on non-sequence-positioned nucleosomes add noise. Normalised to unit response on mouse chemical dyads, its signed 0° amplitude $s_0 = 1$ equals mouse chemical-dyad periodicity; smaller values reflect the product of event rotational selectivity and the fraction of sampled nucleosomes that are rotationally sequence-set, explaining why $s_0$ cannot be compared naively across species or cohorts and why periodic repeats or motifs act as traps.

Using established human and cross-species rotational biology as a benchmark, we present WEFT-Phase as a validated sequence tool paired with a control discipline—quantifying its gain over WW/SS, establishing paired-control and coordinate-symmetry safeguards, profiling 278 healthy plasma cfDNA samples, and testing transfer of the mouse template to *Drosophila melanogaster* and *Caenorhabditis elegans*.

---

## 2. Results

### 2.1 Pooling motivation, the 16-dinucleotide template, calibration and coordinate check

Single 147-bp genomic windows carry too little phase-invariant 10.3-bp spectral information to call individual nucleosomes reliably. Under an equal-covariance complex Gaussian model with rotational signal-to-noise $\lambda$, a phase-knowing linear detector reaches AUROC $\Phi(\sqrt{\lambda/2})$, whereas discarding unknown phase compresses phase-invariant spectral detection toward the reference curve $1 - \frac{1}{2}\exp(-\lambda/4)$ (Fig. 1b; Supplementary Table S1). Across chromosome-block cross-validation on mouse chemical, mouse micrococcal nuclease (MNase) and yeast chemical dyads, losing phase drops mouse chemical rotational AUROC from 0.70 to 0.55 and leaves mouse MNase near chance at 0.525—slightly above the equal-covariance reference curve because of residual covariance and poly(dA:dT) differences (Fig. 1b). Accordingly, a phase-invariant cross-spectral detector did not beat lag autocorrelation on mouse MNase (0.518 versus 0.527), whereas non-periodic composition (0.60) and aligned position-specific Markov models (0.68 on mouse MNase; 0.87 on mouse chemical dyads; [12]) drove single-locus accuracy (Fig. 1c; Supplementary Note 1; Supplementary Table S1).

Pooling $N$ events aligned to a biological landmark overcomes this single-window floor because coherent averaging scales set-wise rotational signal with $N\lambda$ (Fig. 1a). WEFT-Phase computes masked-support weighted generalised least-squares (GLS) Fourier coefficients across ±73 bp around each event and projects all 16 dinucleotides onto a frozen complex template learned once from mouse embryonic stem cell chemical dyads [10] (Fig. 1a,d–f). Because each base ends one dinucleotide and starts the next, the $16 \times 16$ dinucleotide covariance matrix is effectively rank 12—one exact zero eigenvalue from unit total probability and three boundary-broken flow-conservation modes near $10^{-5}$ on finite 147-bp windows (Fig. 1d; Methods 4.2)—so weights are formed via its rank-12 pseudoinverse. Weighting all 16 dinucleotides with their individual phases (Fig. 1e) multiplies rotational Fisher information by 1.85–2.28× across central exclusion masks $M = 0$–15 bp on the mouse chemical map (versus 1.33× on mouse MNase and 1.40× on yeast chemical dyads, indicating that part of the mouse chemical-map gain may reflect H4S47C cleavage preference; Fig. 1f; Supplementary Table S1). Weighted-GLS orthogonalisation removes $2f_0$ mask-edge leakage to numerical precision (Supplementary Table S2).

Two independent comparisons confirm the advantage of the 16-dinucleotide template over single-channel WW/SS, alongside the expected power gap relative to a borrowed nucleosome map. In injected-signal simulations on human sequence using the same physical modulation amplitude $A$ ($1 + A\cos(2\pi f_0 d)$; Extended Data Fig. 1; Supplementary Table S2 Part C), a borrowed map reaches 0.70 joint power at 10,000 events for a 5% signal, whereas sequence-only scanning requires ~100,000 events for 0.23–0.37 power at 5% and reaches 0.96 power at 10% ($M = 5$ bp)—nearly double WW/SS power (0.53) on identical events. Across all 14 human test benchmarks below, the 16-dinucleotide template delivers strictly tighter circular phase standard errors than WW/SS on 14 of 14 datasets (Table 1; Fig. 1g) and clears the joint 10.3-bp selectivity criterion ($R \ge 2$, $P \le 0.05$) on all 13 non-germline overlay benchmarks plus germline, versus 8 of 13 non-germline datasets for WW/SS.

Null calibration on real human development sequence held across both moderate and large $N$ (Fig. 1h; Supplementary Table S2 Parts A–B). Across 200 disjoint local-matched pseudo-event replicates (mean 454–694 events), nominal $P \le 0.05$ rejection stayed near 5% (1.0%–3.5% jointly with $R \ge 2$). In a pooled high-$N$ check across ~416,000 real-genome pseudo-events, sequence scans remained null throughout (largest $z = 1.19$, smallest $P = 0.16$) and map-based overlay amplitudes were 0.0006–0.0008, though one 4-mer overlay slice reached $R = 3.45$ ($P = 0.09$), illustrating that the extreme-value ratio $R$ fluctuates on flat spectra.

Finally, auditing WW/SS palindrome symmetry catches silent 1-bp coordinate errors before map-based overlay (Fig. 1i; Supplementary Table S2 Part D). In the identical 0-based convention, unshifted mouse (GSE82127; −179.9°) and yeast (GSE36063; −179.1°) chemical dyads sit within 1° of ±180°. By contrast, in our processing of deposited human HeLa chemical-dyad bigWig tracks (GSE296340; [11]), raw 0-bp coordinates yielded +145.2°, whereas shifting −1 bp restored −179.8° (−2 bp overshot to −144.8°; Fig. 1i). Because 1 bp rotates every measured phase by ~35°, every HeLa overlay below applies −1 bp, and this palindrome check is built into the package.

### 2.2 Cross-domain human benchmark

To benchmark WEFT-Phase across established human rotational biology without cherry-picking, we screened 66 non-empty event classes across four systems on 11 development chromosomes (~51% of autosomes)—19 pan-cancer mutational signatures from 3,671 whole-genome tumours [13], 12 retroviral and transposon integration datasets, 15 DNA damage, break, plasma cfDNA and germline datasets, and 20 transcription-factor binding panels—and confirmed replicating signals across disjoint validation (~25%) and test (~24%) chromosome sets (Methods 4.1; Fig. 2a,d; Supplementary Tables S3–S5). Across the full panorama, selective signals separate cleanly into opposite lobes around 0° (minor groove out) and 180° (minor groove in), while flat controls scatter near the low-selectivity centre (Fig. 2a). On the validation chromosomes, 13 of 21 tested event classes replicated (excluding HEK293T HIV-1, mononucleosomal cfDNA midpoints, six weaker somatic signatures and all five tested transcription factors; Supplementary Table S4 Part A).

On the test chromosomes, all 11 carried map-based datasets plus two additional Snyder et al. healthy plasma donors [26] replicated with maximum phase drift of 9.6° from development and amplitude ratios of 0.81–1.12×, alongside cellular foamy virus SHL ±3.5 enrichment and sequence-only germline replication (Fig. 2b–d; Table 1). Across all 13 map-based benchmarks, the mouse 16-dinucleotide template predicted human rotational phase within 0.2°–12.8° of independent HeLa chemical dyads (median 4.6°; Fig. 2b; Table 1). Because chromosome splits share donors across chromosomes, they protect against analysis tuning rather than dataset artefacts, and as shown next, only paired cellular-versus-naked contrasts establish chromatin causality.

### Table 1 | Human test-chromosome benchmark across established rotational biology.

Map-based overlays align events to symmetry-corrected (−1 bp) human HeLa chemical dyads (GSE296340) on five test chromosomes (~24% of autosomes). Sequence predictions use the mouse embryonic stem cell 16-dinucleotide template with zero human maps at per-domain central exclusion masks $M$ ($M = 5$ bp SNVs, $M = 6$ bp UV/cfDNA, $M = 12$ bp retroviruses). Prior report cites published rotational periodicity for each biological class. Full WW/SS $z$, $R$ and $P$ values and map-based amplitudes appear in Supplementary Table S4 Part B (bootstrap $R$ intervals were not computed for human test runs and appear for plasma and cross-phylum cohorts in Table 2).

| Biology / Event class (*M*) | Prior report | In-window *N* | Map-based φ (95% CI) | Sequence φ (16-dinuc.) | Sequence φ SE (16-d / WW) | Notes |
| :--- | :---: | ---: | :---: | :---: | :---: | :--- |
| UV mutagenesis: SBS7a (*M* = 5) | [4, 6] | 483,604 | +1.7° (+0.3° to +3.3°) | +2.1° | 2.0° / 2.7° | Minor out; unpaired |
| UV mutagenesis: SBS7d (*M* = 5) | [4, 6] | 7,022 | −2.6° (−10.8° to +5.0°) | +9.8° | 5.1° / 9.6° | Minor out; WW/SS *R* < 2 |
| UV mutagenesis: SBS7c (*M* = 5) | [4, 6] | 11,664 | +11.6° (−5.1° to +30.8°) | +1.4° | 4.1° / 5.8° | Minor out; secondary |
| Clock mutagenesis: SBS1 (*M* = 5) | [4] | 48,354 | +6.5° (−1.8° to +14.5°) | +1.7° | 5.2° / 11.1° | Minor out; WW/SS *R* < 2 |
| Inward mutagenesis: SBS17a (*M* = 5) | [4] | 15,282 | +178.8° (+174.8° to −177.5°) | −179.5° | 1.1° / 1.5° | Minor in; unpaired |
| Inward mutagenesis: SBS17b (*M* = 5) | [4] | 43,507 | +180.0° (+177.8° to −177.7°) | +179.8° | 0.6° / 0.7° | Minor in; unpaired |
| Integration: PFV cells vs. naked (*M* = 12) | [14, 16, 42] | 6,497 | +179.2° (+172.5° to −174.0°) | +175.7° | 2.1° / 3.3° | Swap *P* ≤ 0.001; naked null; WW *R* < 2 |
| Integration: PFV SHL ±3.5 (±36.5 bp) | [16] | 6,497 | — | — | — | Cell − naked excess +2.22 (+1.86 to +2.60) |
| Integration: MLV K562 (*M* = 12) | [15, 42] | 5,606 | −174.8° (+174.4° to −164.1°) | +179.9° | 5.3° / 7.9° | Minor in; unpaired; WW/SS *R* < 2 |
| UV lesions: CPD A375 vs. naked (*M* = 6) | [5, 18, 19] | 214,494 | +3.1° (−1.4° to +7.8°) | +2.5° | 3.3° / 6.3° | Swap *P* ≤ 0.001; naked weak minor-in |
| UV lesions: CPD GM12878 (*M* = 6) | [19] | 99,215 | −7.2° (−20.5° to +6.2°) | +5.6° | 4.5° / 5.7° | Minor out; unpaired |
| Plasma cfDNA: donor IH02 (*M* = 6) | [26, 43] | 48,532 | +1.2° (−8.8° to +11.7°) | −3.4° | 3.9° / 5.5° | Minor out; EE86275 |
| Plasma cfDNA: donor IH01 (*M* = 6) | [26, 43] | 46,233 | +4.7° (−1.8° to +11.5°) | +4.2° | 3.7° / 7.2° | Minor out; EE86274; WW/SS *R* < 2 |
| Plasma cfDNA: donor BH01 (*M* = 6) | [26, 43] | 50,514 | +1.7° (−4.0° to +7.2°) | −3.9° | 2.7° / 4.5° | Minor out; EE86217 |
| Germline: 1000G rare non-CpG (*M* = 5) | [4] | 62,740 (73,919 pairs) | *(HeLa *R* = 1.21, *P* = 0.333)* | +167.2° | 11.9° / 25.7° | Signed 180° proj. +1.6% (+0.4% to +2.8%) |

### 2.3 Paired cellular-versus-naked controls separate chromatin phasing from sequence preference

Causal chromatin attribution requires applying the same enzyme or mutagen to living cells and to deproteinised naked DNA (Fig. 3a). On test chromosomes, cellular prototype foamy virus (PFV) integration (GSE97973; [14]) shows a strong minor-groove-in wave (amplitude 0.305), whereas paired *in vitro* naked-DNA integration is flat (amplitude 0.008, $R = 0.50$; Fig. 3b; Supplementary Table S4 Part B). Block-swap tests confirm cellular specificity in both map-based overlay ($A_{\mathrm{rot}} = +1.70$, 95% CI +1.50 to +1.92, $P \le 0.001$) and sequence scan (+0.435, $P \le 0.001$). Unpaired murine leukaemia virus (MLV) integration in K562 cells [15] shares the minor-groove-in phase without PFV's focal docking peaks (Fig. 3b; Extended Data Fig. 2e). Cellular PFV overlays also recover the twin cryo-electron microscopy intasome docking spikes at ±36.5 bp (SHL ±3.5; [16]), confirming cellular-minus-naked excess on test chromosomes (+2.22; Fig. 3c; Table 1), whereas the DNA transposon piggyBat (GSE245531; [17]) showed no SHL ±3.5 enrichment on development chromosomes (Fig. 3c; Supplementary Table S3 Part C).

Paired ultraviolet cyclobutane pyrimidine dimer (CPD) maps in human A375 cells versus naked DNA (GSE119249; [18]) exhibit the opposite phase (Fig. 3d–e). Cellular CPDs peak on outward-facing minor grooves (amplitude 0.078), replicated in GM12878 HS-Damage-seq (GSE98025; [19]; Table 1). As expected from dipyrimidine (TT) preference where the minor groove faces inward [5, 6], naked UV-irradiated DNA carries a weak minor-groove-in signal on the map-based overlay (amplitude 0.012, −176.0°, $R = 3.29$; Fig. 3d–e). Chromatin thus overrides this intrinsic sequence bias, producing a sixfold larger opposite-phase cellular wave (paired swap $A_{\mathrm{rot}} = +0.515$, 95% CI +0.462 to +0.570, $P \le 0.001$).

Ultraviolet (6-4) photoproducts (GSE98025; [19]) show why paired controls are essential in both directions. On deproteinised naked DNA, (6-4) photoproducts generate a substantial minor-groove-in wave on the HeLa dyad overlay ($R = 11.25$, amplitude 0.046, −176.1° on validation chromosomes; Fig. 3f; Extended Data Fig. 3a; Supplementary Table S4 Part A) while remaining null in the sequence scan ($R = 0.18$)—likely reflecting higher-order sequence-dependent photochemistry correlated with dyad sequence context rather than chromatin. On development chromosomes, the unpaired cellular (6-4) overlay appeared nearly flat ($R = 0.21$, $P = 0.052$; Supplementary Table S3 Part D). Crucially, however, an exploratory paired cellular-minus-naked contrast on those development chromosomes recovered a clear outward-facing chromatin shift in both the sequence scan ($+0.071$, 95% CI $+0.045$ to $+0.093$, swap $P \le 0.001$; cells $0.091$ versus naked $0.020$) and the map-based difference ($A_{\mathrm{rot}} = +0.326$, $+0.286$ to $+0.363$, difference phase $-1.6^\circ$, noting that the map difference largely reflects inverting the strong naked wave and cellular map-free alone had $R = 1.52$ and was not carried to held-out chromosomes). Chromatin thus appears to bias human (6-4) photoproducts outward, nearly cancelling the opposing naked-DNA photochemical wave so that neither unpaired dataset alone reveals the chromatin effect.

### 2.4 Cancer mutagenesis robustness and map-free germline replication

Folding test-set somatic mutations across the 10.3-bp helical turn separates opposite-phase human cancer mutagenesis cleanly (Fig. 4a; Extended Data Fig. 2a–d; Table 1): ultraviolet signatures SBS7a/c/d and 5-methylcytosine deamination SBS1 peak on outward-facing minor grooves with cellular UV CPDs, whereas SBS17a/b peak half a turn away on inward-facing minor grooves (amplitude ~0.38; Supplementary Table S4 Part B). Across 3-, 5- and 7-mer conditioning and masks $M = 5, 10$ and 15 bp on development chromosomes, all eight periodic signatures kept stable phase (≤ 2.2° shift) and amplitude (0.93–1.25×), while flat controls SBS3 and mismatch-repair deficiency failed narrowband selectivity throughout, and the 16-dinucleotide template rescued SBS1 where WW/SS missed it at $M = 5$ and 10 bp (Fig. 4b; Supplementary Table S3 Part B).

In the human germline, where Pich et al. [4] reported minor-groove-in mutation periodicity using nucleosome maps, screening a 16-cell Bonferroni grid on development chromosomes isolated rare (allele count 2–5) non-CpG variants exclusively under the 16-dinucleotide template (Fig. 4e; Supplementary Table S3 Part E). On test chromosomes (1000 Genomes chr16 and chr20; [20]), the sequence template replicated this minor-groove-in periodicity without a map ($z = 3.55$, $R = 4.28$, $P \le 0.001$; Fig. 4d; Table 1), whereas aligning the same variants to somatic HeLa dyads showed only weak directional evidence at 180° (signed projection +1.6%, 95% block-bootstrap CI +0.4% to +2.8%) and a non-significant 13-frequency omnibus dyad-shift test ($R = 1.21$, $P = 0.333$; Extended Data Fig. 2f; power and variance reconciliation in Supplementary Note 1).

### 2.5 Motif self-periodicity and negative controls

Motif self-periodicity emerged as a major practical trap. Across 20 human transcription factors from UniBind 2021 (201 ChIP-seq datasets; [21, 22]), raw 10.3-bp periodicity at bound motifs—including CTCF, TP53, ESR1, YY1 and CREB1—was mirrored within 1.0°–4.1° in score-matched unbound motif sites and collapsed once unbound affinity was divided out (Fig. 2e; Extended Data Fig. 3d; Supplementary Table S5). After unbound correction and ±15-bp masking, 3 of 20 factors passed the map-based gate on development chromosomes, 0 of 20 passed both estimators, and 0 of 5 replicated on validation chromosomes, whereas cellular PFV passed easily through the same code (Fig. 2e). Because bulk multi-tissue ChIP-seq sites are largely nucleosome-depleted and aligned here to HeLa dyads (with detectable amplitudes of 4%–19%), this panel demonstrates the motif self-periodicity trap rather than testing pioneer-factor engagement on nucleosomes. Other mechanistic controls and non-replications—linker-enriched topoisomerase II breaks [23], broadband mouse SPO11 breaks [24], single-sample NHF1 repair damping [19], HEK293T HIV-1 integration [25], mononucleosomal cfDNA midpoints and APOBEC SBS2/SBS13—are summarised in Extended Data Fig. 3b–c, Supplementary Note 1 and Supplementary Tables S3–S4.

### 2.6 Healthy plasma cfDNA population baseline

To benchmark map-free scaling across a large multi-cohort dataset, we streamed all 294 open-access healthy human plasma cfDNA libraries in FinaleDB [27]—comprising 278 unique base sample IDs across Cristiano et al. [28] (246 base IDs plus 16 Rep-suffixed repeat libraries) and Jiang et al. [29] (32 base IDs; Methods 4.5). Subsampling every library to 50,000 paired thinned short-fragment 5' ends removed $N$-dependent bias (Fig. 5a–b; Table 2; Supplementary Table S6).

Outward-facing cleavage was present in every library from both cohorts. Across the 278 unique base sample IDs, the 16-dinucleotide template averaged $s_0 = +0.196$ (~20% of mouse chemical-dyad periodicity) against a matched-50,000 human pseudo-event null near zero (+0.001 ± 0.011), with every sample landing within ±15° of 0° (Table 2). On identical subsampled events, both templates gave positive $s_0$ and phase within ±30° in every sample, but the 16-dinucleotide template substantially tightened dispersion over WW/SS—narrowing circular phase SD from 5.1° to 3.4° and amplitude SD from 0.024 to 0.017 (Fig. 5b; Supplementary Table S6).

Within Cristiano, the 16 repeat-library pairs differed with per-library SD 0.0101 (matching the 0.0112 subsampling null SD against Cristiano's 0.0136 total SD), implying true within-cohort biological variation below 0.01 (under 5% of the mean, resting on 16 repeat pairs). By contrast, whereas phase agreed within 1.2° between cohorts, amplitude shifted 1.18-fold (0.031, $P = 4.3 \times 10^{-18}$)—roughly three times the estimated biological SD—and correlated with short-fragment length controlling for cohort and GC (partial $r = -0.18$, $P = 0.002$) and short-fragment fraction ($r = +0.54$; Supplementary Table S6). Tight biological uniformity alongside a larger batch shift is discouraging for naive biomarker discrimination without strict cohort and fragment-length control.

### 2.7 Cross-phylum map-free replication

We tested whether the mouse 16-dinucleotide template transfers across ~700 million years to replicate published nucleosomal ultraviolet damage periodicity in two ecdysozoans without target-species maps (Methods 4.5; Fig. 5c–f; Table 2). (We did not use *S. cerevisiae* [5] as a sequence-transfer test because its compact ~12-Mb genome yields too few 200-bp-thinned, 6-mer-matched lesion pairs to clear the map-free power floor in Extended Data Fig. 1.) Morledge-Hampton et al. [30] (*Drosophila melanogaster* S2 CPD-seq; dm6, GSE267055) previously reported minor-groove-out periodicity on an S2 MNase map, and Kose et al. [31] (*Caenorhabditis elegans* whole-animal L1 *in vivo* Damage-seq; ce11, GSE280347) reported minor-groove-out enrichment after sequence normalisation on ATAC-derived dyad calls (with raw peaks minor-groove-in, consistent with the small minor-groove-in background in our controls below). In both species, inference rests on two concordant biological replicates per species (bootstrap intervals and swap $P$-values reflect within-library noise).

In *Drosophila* S2 cells, 0 h cellular CPDs minus the shared naked-DNA library replicated outward-facing phasing in both replicates under 6-mer controls (+0.175 at −1.9° and +0.114 at +3.5°; concordant at 3- and 4-mer; Table 2; Supplementary Table S7 Part A; the deposited fly No-UV file GSM8259005 contains only a 16-row dinucleotide summary without coordinates). Evaluated afterward, the source study's S2 MNase-derived dyad map [30] confirmed outward orientation across both replicates and pooled data (pooled −8.4°, 95% CI −45.3° to +23.9°; replicate gaps 17° and 15°; dyad WW/SS −170.4° carried uncorrected at shift 0; Fig. 5d; Table 2).

In *C. elegans*—which has MNase and ATAC-derived maps but no base-pair chemical map—autosomes harbour ~10-bp periodic $\text{A}_n/\text{T}_n$ clusters (PATCs; [32, 33]) that phase dipyrimidines without histones. Strictly outside PATCs (primary PATC < 275 across 148 bp, 6-mer controls), whole-animal *in vivo* 0 h CPD Damage-seq minus paired naked DNA replicated outward-facing phasing in both replicates (+0.096 at −12.7° and +0.086 at −2.6°), matching PATC < 100, whole-genome scans and 3-/4-mer controls (Fig. 5e–f; Table 2; Supplementary Table S7 Part A).

Across the 39 outside-PATC and whole-genome single-arm controls (36 worm plus 3 fly naked tests), 13 of 39 intervals lie below zero—minor-groove-in, opposite to the *in vivo* effect—and 1 sits barely above (+0.011 at 3-mer PATC < 100), with ~0.02–0.04 library-to-library spread (~3–4× smaller than primary worm chromatin contrasts, ~5–8× smaller than fly) and strong minor-in artefacts inside PATCs (Supplementary Table S7 Part B). In a post-hoc sensitivity analysis equalising valid read depth before collapsing (~9.1 million fly; ~10.0 million worm), running uncollapsed read-weighted thinning and testing all four worm pairings, every 6-mer and 4-mer 0 h contrast stayed strongly positive within ±11° of 0° in worm PATC < 275; fly replicates remained separated under equal depth (+0.202 versus +0.124) and narrowed under read weighting (+0.204 versus +0.177), while worm No-UV minus naked was null at 6-mer equal depth, +0.031 in Rep 1 under read-weighted 6-mer and −0.022 in Rep 2 at 4-mer equal depth (Supplementary Table S7 Part D). Equal-depth 8–48 h worm repair contrasts stayed above 0 h—consistent with slower nucleosomal than linker repair enlarging the nucleosomal share of surviving lesions rather than rotational repair bias [31]—and exploratory worm (6-4) photoproducts likewise phased near 0° [31] (Supplementary Table S7 Part A).

### Table 2 | Healthy plasma cfDNA population baseline and cross-phylum map-free replication.

Sequence analyses use the mouse 16-dinucleotide template ($M = 6$ bp) with no target-species tuning. Primary endpoint is signed 0° amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$ (normalised so $s_0 = 1$ equals mouse chemical-dyad periodicity); descriptive $R$ shows donor IQR or 95% block-bootstrap CI. Full cohort, stratum, control, repair and post-hoc equal-depth matrices appear in Supplementary Tables S6 and S7.

| System | Stratum / Design | Sample size | Signed 0° amp $s_0$ (95% CI or SD) | Phase φ (95% CI or SD) | Descriptive *R* (IQR or 95% CI) | Verification summary |
| :--- | :--- | ---: | :---: | :---: | :---: | :--- |
| Healthy plasma cfDNA (Cristiano [28] + Jiang [29]) | 100–150 bp 5' ends, equal *N* | *D* = 278 base IDs (294 libs; 50k/lib) | +0.196 (SD 0.017) | +0.7° (SD 3.4°) | 7.82 (IQR 6.68–9.26) | Null +0.001 ± 0.011; 16 Rep pairs SD 0.010; cohort shift 1.18×; WW/SS φ SD 5.1° |
| *D. melanogaster* S2 CPD-seq [30] | 0 h Rep 1 & 2 − shared Naked (6-mer) | 70,393 & 71,519 vs. 67,799 | +0.175 (+0.148 to +0.204) / +0.114 (+0.084 to +0.139) | −1.9° / +3.5° | 9.17 (3.79–13.84) / 4.27 (1.68–6.91) | Both swap *P* ≤ 0.001; eq. depth +0.202/+0.124, read-weighted +0.204/+0.177 |
| *D. melanogaster* S2 MNase dyad bridge [30] | Pooled 0 h − Naked (shift = 0) | 428,003 dyads | +0.015 (+0.005 to +0.023, map) | −8.4° (−45.3° to +23.9°) | 3.49 (0.53–6.91, cell) | Source MNase map confirms outward face; rep gaps 17° & 15°; dyad WW/SS −170.4° |
| *C. elegans* *in vivo* Damage-seq [31] | Primary: PATC < 275, 0 h Rep 1 & 2 − Naked (6-mer) | 73,323 & 75,624 vs. 71,685 & 73,750 | +0.096 (+0.068 to +0.125) / +0.086 (+0.060 to +0.113) | −12.7° / −2.6° | 3.65 (1.54–8.17) / 6.75 (1.57–8.55) | Both swap *P* ≤ 0.001; all 4 eq.-depth (+0.098–+0.126) & rw. (+0.115–+0.140) pairings pass |

---

## 3. Discussion

WEFT-Phase occupies a clear niche alongside existing chromatin tools. When a reliable nucleosome dyad map already exists in the same or a related cell type, map-based dyad alignment remains far more sensitive, needing roughly an order of magnitude fewer events than sequence-only inference to resolve weak rotational modulations [4, 10, 11]. Likewise, predicting individual nucleosome positions requires position-specific sequence models such as duration hidden Markov models [3, 12] rather than phase-invariant spectra, and translational occupancy *in vivo* is heavily shaped by remodellers and trans-acting factors [39–41]. What covariance-weighted 16-dinucleotide projection provides is a calibrated, map-free pooled estimator that (i) transfers across eukaryotes lacking base-pair nucleosome maps, (ii) supplies a coordinate-independent check immune to silent 1-bp reference-map shifts, and (iii) scales uniformly across large sequencing cohorts while substantially outperforming single-channel WW/SS on real data. Because the ~2× Fisher-information gain is specific to the mouse chemical-map template (versus 1.33× on mouse MNase and 1.40× on yeast chemical dyads), part of that training-set gain may include H4S47C cleavage preference; nonetheless, cross-phylum transfer is consistent with conserved histone–DNA bending mechanics across all 16 dinucleotides.

Our controls establish four practical guardrails for rotational spectral analyses. First, WEFT-Phase is strictly a pooled estimator requiring roughly 50,000–100,000 events to detect 10% sequence-set modulations (Extended Data Fig. 1), and its amplitude $s_0$ conflates event selectivity with the fraction of sampled nucleosomes that follow sequence preference, preventing naive cross-species or cross-cohort amplitude comparisons. Second, the 147-bp DPSS ($NW = 1.0$) main lobe spans ~9.6–11.1 bp, so $R$ cannot separate 10.3 bp from 10.0 or 10.8 bp, and sign-flip $P$-values can reject broadband background at large $N$ and must never be read without narrowband selectivity or a paired control. Third, 1-bp dyad offsets, motif self-periodicity and *C. elegans* PATCs can each fabricate or rotate ~10-bp waves unless audited and masked. Fourth, paired cellular-versus-naked controls are indispensable: naked (6-4) photoproducts generate a strong map-based wave from intrinsic photochemistry that masks an opposing chromatin effect in unpaired cellular overlays.

Two limitations frame future work. Whole-147-bp unique non-repeat masking restricts inference to euchromatin (~33% of human autosomes; ~70% of fly and worm), and our human map-based benchmarks rely on a single HeLa chemical map (whose phases agree with sequence predictions and lymphoblastoid MNase dyads on SBS17b [34]). In plasma cfDNA, tight within-cohort biological uniformity (below 5% of the mean) alongside a larger 1.18-fold inter-cohort shift shows that any future cancer-versus-healthy comparison will require strict fragment-length stratification, end-motif and genomic-bin reweighting, and non-cancer disease controls. Requiring only a reference genome and pooled coordinates, WEFT-Phase extends rotational chromatin analysis across eukaryotes without requiring matched base-pair maps.

---

## 4. Methods

### 4.1 Study design, chromosome splits, masking and spatial thinning

To prevent analyst overfitting while developing masks, thresholds ($R \ge 2$) and the five replication criteria on human data, GRCh38 autosomes were partitioned into three disjoint sets—11 development (~51%), 6 validation (~25%) and 5 test (~24%) chromosomes—with analogous splits for mouse mm9 and yeast sacCer3 (exact autosomal fractions in Supplementary Table S8). All masks, per-domain exclusion radii ($M$) and replication criteria were fixed under the author's direction before evaluating the validation and test chromosomes. Because the same donors and tumours span chromosomes, these splits guard against analysis tuning rather than dataset-specific batch effects. For *Drosophila*, *C. elegans* and the multi-donor plasma cohorts, dataset availability was verified before locking the protocol, no target data were analysed beforehand, and the core endpoints (signed 0° projection, ±30° phase rule, paired *in vivo*-minus-naked contrast, PATC < 275 primary stratum and equal-count plasma subsampling) were committed under a timestamped public release tag (v2 denoting the second-stage expansion) prior to downloading target files (Code and data availability); four subsequent adaptations—6-/4-mer cross-phylum controls, 320-Mb plasma windows, base-ID deduplication and post-hoc equal-depth checks—were chosen afterwards (Supplementary Note 1).

Every base in each 147-bp window $[p - 73, p + 73]$ (148 bp for half-integer centres) required unambiguous A/C/G/T sequence, unique 50-mer mappability (Umap $k$50 = 1.0 for human [35]; exact genome-wide unique 50-mers for dm6 and ce11), and exclusion of RepeatMasker and Tandem Repeats Finder intervals [36] (retaining ~33% of human test autosomes, ~70% of dm6 and ~71% of ce11). Events were thinned by deterministic random-priority greedy spacing enforcing ≥ 200 bp separation.

### 4.2 Masked-support weighted GLS and 16-dinucleotide template estimation

For each thinned event $i$ at $p_i$ (or $p_i + 0.5$ for even-width events) and its local $k$-mer-matched control $c_i$ within ±500 bp (distance ≥ 200 bp, whole-window valid; $k = 3$ for human and plasma, $k = 6, 4, 3$ cross-phylum), we extract 16 dinucleotide indicator series $x_{i,d}(t) \in \{0, 1\}$ over 146 steps ($t \in \{-72.5, \dots, +72.5\}$, or 147 steps on $\{-73, \dots, +73\}$). On $|t| > M$ ($M \in \{5, 6, 10, 12, 15\}$ bp) weighted by the zero-order Slepian DPSS taper $w(t)$ ($NW = 1.0$; [37]), let $\mathbf{W} = \mathrm{diag}(w_{\mathrm{norm}})$ and let $\mathbf{Q}$ be an orthonormal basis for weighted quadratic drift $[1, u, u^2]$. Across 63 frequencies—13 ON-band $[10.0, 10.6]$ bp around $f_0 = 1/10.3\text{ bp}^{-1}$ and 50 sideband $[7.5, 9.0] \cup [11.5, 13.5]$ bp—projecting $\mathbf{C}(f) = [\cos(2\pi f t), \sin(2\pi f t)]$ via $\tilde{\mathbf{C}} = (\mathbf{I} - \mathbf{Q}\mathbf{Q}^\top)\mathbf{W}^{1/2}\mathbf{C}$ yields:

$$
\mathbf{P}_{:, f} = \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_0 - i \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_1 .
$$

Applying $\mathbf{P}(M)$ gives event-minus-control spectra $\Delta\mathbf{Z}_i(f) \in \mathbb{C}^{16}$. On mouse embryonic stem cell chemical dyads (GSE82127, mouse development chromosomes), dinucleotide flow conservation (each base ends one dinucleotide and starts the next) makes the background covariance $\mathbf{\Sigma}(f_0)$ effectively rank 12—one exact zero eigenvalue from unit total probability and three boundary-broken modes near $10^{-5}$ on finite 147-bp windows—so its rank-12 Moore–Penrose pseudoinverse $\mathbf{\Sigma}_{12}^{+}$ and mean dyad vector $\boldsymbol{\mu}(f_0)$ define:

$$
\mathbf{w}_{12} = \frac{\mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}}{\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}} , \qquad \lambda_{12} = \boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu} .
$$

This normalisation sets $\mathbf{w}_{12}^\dagger \boldsymbol{\mu}(f_0) = 1$, so projecting event–control differences onto $\mathbf{w}_{12}$ gives $z_i(f) = \mathbf{w}_{12}^\dagger \Delta\mathbf{Z}_i(f)$ in units of mouse chemical-dyad periodicity, with power $S_1(f) = |\bar{z}(f)|^2$, selectivity $R = \max_{\mathrm{ON}} S_1 / \max_{\mathrm{SB}} S_1$, phase $\hat{\phi} = \arg(\bar{z}(f_0))$ ($0^\circ$ minor-groove-out, $\pm 180^\circ$ minor-groove-in), and signed 0° amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$. Cluster Rademacher sign flips (1,000 draws; by donor when ≥ 20 donors exist, else 10-kb blocks) test $\mathbb{E}[\Delta Z(f)] = 0$ across ON frequencies. Because broadband background differences can reject $\mathbb{E}[\Delta Z] = 0$ at large $N$ even in flat controls, sign-flip $P$ is not a test of 10.3-bp periodicity on its own and is never presented without $R$ or a paired control.

### 4.3 Dyad symmetry check and expectation-normalised map-based overlay

Before map-based overlay, WW/SS palindrome symmetry is checked across shifts $\delta \in \{-2, -1, 0, +1, +2\}$ bp; true dyads sit near ±180°, whereas a 1-bp shift rotates phase by ~35°. On symmetry-verified dyads, thinned events within ±73 bp yield counts $O(d)$ and $k$-mer counts $C(k)$ ($k = 3$ SNVs; $k = 4$ dinucleotides, ends and even-width duplications; $k = 3, 5, 7$ stress tests). With $P(d \mid k) = M(k, d) / \sum_{d'} M(k, d')$, the expectation-normalised rate is:

$$
r(d) = \frac{O(d)}{E(d)} , \qquad E(d) = \sum_k C(k)\, P(d \mid k) .
$$

Quadratic detrending of $r(d) - 1$ and DPSS-0 ($NW = 1.0$) projection yield $Z_{\mathrm{rate}}(f)$, phase $\hat{\phi}_{\mathrm{rate}} = -\arg(Z_{\mathrm{rate}}(f_0))$, $R$, excess power $\Delta_{\mathrm{nb}}$, and relative amplitude dividing $|Z_{\mathrm{rate}}(f_0)|$ (or signed $A_{\mathrm{rot}} = \mathrm{Re}(Z_{\mathrm{rate}}(f_0)\exp(i\phi_{\mathrm{ref}}))$) by the unit-cosine norm (5.7297 for $L = 146$; 5.7485 for $L = 147$). Significance uses 1,000 10-kb block-displacement draws ($\pm[250, 500]$ bp) recomputing $O_{\mathrm{perm}}$ and $E_{\mathrm{perm}}$; intervals use 1,000 cluster bootstraps. Held-out replication required phase within ±30° of development, $R \ge 2$ with lower 95% $\Delta_{\mathrm{nb}}$ CI > 0, $P \le 0.05$, positive lower 95% $A_{\mathrm{rot}}$ CI, and amplitude within 0.5–2.0× of development.

### 4.4 Paired contrasts, single-window benchmarks and transcription factors

Cellular specificity uses 1,000 variance-stabilised 10-kb block label-swap permutations rescaled by $(1/N_c + 1/N_n) / (1/N'_c + 1/N'_n)$. SHL ±3.5 enrichment compares mean rates in $[\pm 36.0, \pm 37.0]$ bp against flanks $[\pm 32.0, \pm 34.5] \cup [\pm 38.5, \pm 41.0]$ bp (1,000 block bootstraps). Single-window benchmarks (Supplementary Table S1) paired mouse chemical (GSE82127), mouse MNase and yeast chemical (GSE36063) dyads 1:1 with composition-matched off-dyad windows under chromosome-block cross-validation [12]. For the 20 UniBind 2021 factors (201 Robust DAMO BEDs), each factor used its dominant width $W$, strand-oriented windows and score-matched unbound controls within ±2.5 kb (≥ 500 bp from bound peaks; $|\Delta\mathrm{PWM}| \le 2.0$ bits).

### 4.5 Multi-donor plasma cfDNA and cross-phylum protocols

All 294 open-access healthy human GRCh38 plasma cfDNA libraries from Cristiano et al. [28] (262 libraries: 246 unique FinaleDB base sample IDs—244 CGPLH and 2 CGH IDs, compared with 245 healthy individuals reported in the published primary cohort—plus 16 Rep-suffixed repeat libraries) and Jiang et al. [29] (32 unique samples) were streamed from FinaleDB [27] over 16 chosen 20-Mb windows (320 Mb total). Short fragments (100–150 bp, MAPQ ≥ 30) were converted to 5' ends, thinned at 200 bp, matched to local 3-mer controls, subsampled without replacement to $N = 50,000$ pairs/library, and scored with the mouse 16-dinucleotide and WW/SS templates ($M = 6$ bp). Sample-level summaries ($D = 278$ unique base IDs) retained one primary non-Rep library per base ID, using 10,000-draw bootstraps and 200 matched-50,000 human pseudo-event nulls.

*Drosophila* S2 CPD-seq (dm6, GSE267055; [30]; Rep 1 pools two GSM8259006 runs) and *C. elegans* whole-animal L1 *in vivo* Damage-seq (ce11, GSE280347; [31]) used exact unique 50-mer, RepeatMasker and TRF 148-bp masks. Sequence-only centring mapped GSE267055 WIG tracks to 0-based $\mathrm{round}(x - 0.5) - 1$ and GSE280347 10-bp BEDs to start + 4 (100% dipyrimidine purity on both strands across all 32 pre-filtered files versus ≤ 69% shifted). *C. elegans* PATC scores used the Frøkjær-Jensen balanced scorer [33] (outside PATC < 275 primary, PATC < 100 sensitivity, inside PATC ≥ 100/275 and whole genome). Primary contrasts scored *in vivo* minus naked under chosen 6-mer controls (also 4- and 3-mer) alongside 200 matched-real-$N$ SE-calibration nulls ($N \approx 65,000$–$76,000$; < 1% overlap; exchangeability guarantees zero mean, so these check block-SE calibration rather than forming an acceptance test). The *Drosophila* S2 MNase dyad bridge [30] (428,003 valid dyads) locked shift = 0 (WW/SS −170.4°, palindrome *r* = 0.977) before overlay. In the post-hoc sensitivity analysis, we (i) downsampled every library without replacement to equal valid read depth before collapsing (~9.1 million reads in dm6; ~10.0 million across 0 h, naked and 8–48 h in ce11), (ii) ran uncollapsed read-weighted 200-bp thinning with priority $\mathrm{Exp}(1)/c_i$, and (iii) evaluated all four worm pairings (Rep 1/2 × Naked 1/2).

### 4.6 Software implementation

Public datasets, accessions and coordinate conventions appear in Supplementary Table S8. The weft-phase Python package (NumPy/SciPy; Matplotlib optional) provides four subcommands (demo, scan, overlay and dyad check) with automatic BED/VCF/TSV detection, chromosome-prefix matching, dyad shifts, paired swap tests, bundled mouse templates and an offline test suite.

---

## Code and data availability

The installable `weft-phase` Python package, bundled frozen mouse templates (`weft_phase/data/mouse_esc_templates_v1.json`), offline test suite (`tests/test_weft_phase_cli.py`), analysis scripts (`pilot/`), figure scripts (`scripts/`) and committed outputs (`results/`) are publicly available under the MIT licence at https://github.com/ojr-projects/weft-phase (cross-phylum and plasma protocol timestamped before target-data download at https://github.com/ojr-projects/weft-phase/releases/tag/prereg-v2-crossphylum-healthy-cfdna). Running `python -m unittest discover -s tests -v` executes the offline suite without external downloads. Public dataset accessions and coordinate conventions appear in Supplementary Table S8.

*AI-assisted development and author responsibility.* Statistical prototyping, pipeline implementation, and manuscript drafting were performed with **Gemini Neon**; independent read-only code and statistical audits were performed by **Claude Fable 5.2**; and publication figures, deterministic plotting scripts, and PDF typesetting were produced with **Claude Opus 5.5**, all under the direction of **Oliver J. Rimington**, who designed the study, directed all analyses, reviewed the outputs and code, and takes full responsibility for the content of this manuscript.

---

## References

- [1] Luger, K., Mäder, A. W., Richmond, R. K., Sargent, D. F. & Richmond, T. J. (1997). Crystal structure of the nucleosome core particle at 2.8 Å resolution. *Nature* **389**, 251–260. https://doi.org/10.1038/38444
- [2] Satchwell, S. C., Drew, H. R. & Travers, A. A. (1986). Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* **191**(4), 659–675. https://doi.org/10.1016/0022-2836(86)90452-3
- [3] Segal, E. et al. (2006). A genomic code for nucleosome positioning. *Nature* **442**, 772–778. https://doi.org/10.1038/nature04979
- [4] Pich, O. et al. (2018). Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* **175**(4), 1074–1087.e18. https://doi.org/10.1016/j.cell.2018.10.004
- [5] Mao, P., Smerdon, M. J., Roberts, S. A. & Wyrick, J. J. (2016). Chromosomal landscape of UV damage formation and repair at single-nucleotide resolution. *Proceedings of the National Academy of Sciences* **113**(32), 9057–9062. https://doi.org/10.1073/pnas.1606667113
- [6] Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J. & Roberts, S. A. (2018). Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* **14**(11), e1007823. https://doi.org/10.1371/journal.pgen.1007823
- [7] Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A. & López-Bigas, N. (2016). Nucleotide excision repair is impaired by binding of transcription factors to DNA. *Nature* **532**, 264–267. https://doi.org/10.1038/nature17661
- [8] Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C. & Bushman, F. D. (2007). HIV integration site selection: analysis by massively parallel pyrosequencing reveals association with epigenetic modifications. *Genome Research* **17**(8), 1186–1194. https://doi.org/10.1101/gr.6286907
- [9] Brogaard, K., Xi, L., Wang, J.-P. & Widom, J. (2012). A map of nucleosome positions in yeast at base-pair resolution. *Nature* **486**, 496–501. https://doi.org/10.1038/nature11142
- [10] Voong, L. N. et al. (2016). Insights into nucleosome organization in mouse embryonic stem cells through chemical mapping. *Cell* **167**(6), 1555–1570.e15. https://doi.org/10.1016/j.cell.2016.10.049
- [11] Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* **22**(5), 738–765. https://doi.org/10.1038/s44320-026-00192-y
- [12] Xi, L. et al. (2010). Predicting nucleosome positioning using a duration hidden Markov model. *BMC Bioinformatics* **11**, 346. https://doi.org/10.1186/1471-2105-11-346
- [13] Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101. https://doi.org/10.1038/s41586-020-1943-3
- [14] Lesbats, P. et al. (2017). Structural basis for spumavirus GAG tethering to chromatin. *Proceedings of the National Academy of Sciences* **114**(21), 5509–5514. https://doi.org/10.1073/pnas.1621159114
- [15] LaFave, M. C. et al. (2014). MLV integration site selection is driven by strong enhancers and active promoters. *Nucleic Acids Research* **42**(7), 4257–4269. https://doi.org/10.1093/nar/gkt1399
- [16] Maskell, D. P. et al. (2015). Structural basis for retroviral integration into nucleosomes. *Nature* **523**, 366–369. https://doi.org/10.1038/nature14495
- [17] Hickman, A. B. et al. (2025). Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* **16**, 458. https://doi.org/10.1038/s41467-024-55784-9
- [18] Elliott, K. et al. (2018). Elevated pyrimidine dimer formation at distinct genomic bases underlies promoter mutation hotspots in UV-exposed cancers. *PLOS Genetics* **14**(12), e1007849. https://doi.org/10.1371/journal.pgen.1007849
- [19] Hu, J., Adebali, O., Adar, S. & Sancar, A. (2017). Dynamic maps of UV damage formation and repair for the human genome. *Proceedings of the National Academy of Sciences* **114**(26), 6758–6763. https://doi.org/10.1073/pnas.1706522114
- [20] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**(18), 3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004
- [21] Riudavets Puig, R. et al. (2021). UniBind: maps of high-confidence direct TF-DNA interactions across nine species. *BMC Genomics* **22**, 482. https://doi.org/10.1186/s12864-021-07760-6
- [22] Zhu, F. et al. (2018). The interaction landscape between transcription factors and the nucleosome. *Nature* **562**, 76–81. https://doi.org/10.1038/s41586-018-0549-5
- [23] Gittens, W. H. et al. (2019). A nucleotide resolution map of Top2-linked DNA breaks in the yeast and human genome. *Nature Communications* **10**, 4846. https://doi.org/10.1038/s41467-019-12802-5
- [24] Lange, J. et al. (2016). The landscape of mouse meiotic double-strand break formation, processing, and repair. *Cell* **167**(3), 695–708.e16. https://doi.org/10.1016/j.cell.2016.09.035
- [25] Pathak, R. et al. (2026). Relationship between the distribution of LEDGF along genes and positions of HIV-1 DNA integration. *mBio* **17**(4), e00090-26. https://doi.org/10.1128/mbio.00090-26
- [26] Snyder, M. W., Kircher, M., Hill, A. J., Daza, R. M. & Shendure, J. (2016). Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell* **164**(1–2), 57–68. https://doi.org/10.1016/j.cell.2015.11.050
- [27] Zheng, H., Zhu, M. S. & Liu, Y. (2021). FinaleDB: a browser and database of cell-free DNA fragmentation patterns. *Bioinformatics* **37**(16), 2502–2503. https://doi.org/10.1093/bioinformatics/btaa999
- [28] Cristiano, S. et al. (2019). Genome-wide cell-free DNA fragmentation in patients with cancer. *Nature* **570**(7761), 385–389. https://doi.org/10.1038/s41586-019-1272-6
- [29] Jiang, P. et al. (2015). Lengthening and shortening of plasma DNA in hepatocellular carcinoma patients. *Proceedings of the National Academy of Sciences* **112**(11), E1317–E1325. https://doi.org/10.1073/pnas.1500076112
- [30] Morledge-Hampton, B. S., Selvam, K., Chauhan, M., Goodman, A. G. & Wyrick, J. J. (2025). Ultraviolet damage and repair maps in *Drosophila* reveal the impact of domain-specific changes in nucleosome repeat length on repair efficiency. *Genome Research* **35**(2), 257–267. https://doi.org/10.1101/gr.279605.124
- [31] Kose, C., Azgari, C., Lindsey-Boltz, L. A., Adebali, O. & Sancar, A. (2025). Chromatin context shapes DNA damage formation and nucleotide excision repair dynamics in *Caenorhabditis elegans*. *Nucleic Acids Research* **53**(20), gkaf1080. https://doi.org/10.1093/nar/gkaf1080
- [32] Fire, A., Alcazar, R. & Tan, F. (2006). Unusual DNA structures associated with germline genetic activity in *Caenorhabditis elegans*. *Genetics* **173**(3), 1259–1273. https://doi.org/10.1534/genetics.106.057364
- [33] Frøkjær-Jensen, C. et al. (2016). An abundant class of non-coding DNA can prevent stochastic gene silencing in the *C. elegans* germline. *Cell* **166**(2), 343–357. https://doi.org/10.1016/j.cell.2016.05.072
- [34] Gaffney, D. J. et al. (2012). Controls of nucleosome positioning in the human genome. *PLOS Genetics* **8**(11), e1003036. https://doi.org/10.1371/journal.pgen.1003036
- [35] Karimzadeh, M., Ernst, C., Kundaje, A. & Hoffman, M. M. (2018). Umap and Bismap: quantifying genome and methylome mappability. *Nucleic Acids Research* **46**(20), e120. https://doi.org/10.1093/nar/gky677
- [36] Benson, G. (1999). Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* **27**(2), 573–580. https://doi.org/10.1093/nar/27.2.573
- [37] Thomson, D. J. (1982). Spectrum estimation and harmonic analysis. *Proceedings of the IEEE* **70**(9), 1055–1096. https://doi.org/10.1109/PROC.1982.12433
- [38] Lowary, P. T. & Widom, J. (1998). New DNA sequence rules for high affinity binding to histone octamer and sequence-directed nucleosome positioning. *Journal of Molecular Biology* **276**(1), 19–42. https://doi.org/10.1006/jmbi.1997.1494
- [39] Kaplan, N. et al. (2009). The DNA-encoded nucleosome organization of a eukaryotic genome. *Nature* **458**, 362–366. https://doi.org/10.1038/nature07667
- [40] Zhang, Y. et al. (2009). Intrinsic histone–DNA interactions are not the major determinant of nucleosome positions in vivo. *Nature Structural & Molecular Biology* **16**(8), 847–852. https://doi.org/10.1038/nsmb.1636
- [41] Struhl, K. & Segal, E. (2013). Determinants of nucleosome positioning. *Nature Structural & Molecular Biology* **20**(3), 267–273. https://doi.org/10.1038/nsmb.2506
- [42] Pryciak, P. M. & Varmus, H. E. (1992). Nucleosomes, DNA-binding proteins, and DNA sequence modulate retroviral integration target site selection. *Cell* **69**(5), 769–780. https://doi.org/10.1016/0092-8674(92)90289-O
- [43] Lo, Y. M. D. et al. (2010). Maternal plasma DNA sequencing reveals the genome-wide genetic and mutational profile of the fetus. *Science Translational Medicine* **2**(61), 61ra91. https://doi.org/10.1126/scitranslmed.3001720
- [44] Serpas, L. et al. (2019). *Dnase1l3* deletion causes aberrations in length and end-motif frequencies in plasma DNA. *Proceedings of the National Academy of Sciences* **116**(2), 641–649. https://doi.org/10.1073/pnas.1815031116

---

## Extended Data

*(Scientific Extended Data Figures 1–3 are embedded on full-width pages: Extended Data Fig. 1, injected-signal power calibration; Extended Data Fig. 2, frozen held-out test-set dyad-centred phase comparison stack; Extended Data Fig. 3, mechanistic controls, artefacts and negative-control dyad-curve stack.)*

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations and data-processing corrections

1. Single-window cross-spectral negative result and baseline decomposition. Phase-invariant cross-spectral coherence ($S_{\mathrm{cross}}$) was evaluated as a single-window nucleosome detector on mouse ESC MNase dyads against an asymmetric lag-autocorrelation comparator in a composition-adjusted model. Cross-spectral coherence scored AUROC 0.5182 versus 0.5270 for lag autocorrelation (difference −0.0088), so single-window calling was stopped. Decomposing the autocorrelation baseline showed that its gain came largely from non-periodic poly(dA:dT) decay at short lags: pure non-periodic slope $R(30) - R(5)$ (0.5371) and negative lag-1 autocorrelation (0.5655) both outperformed it, whereas balancing lag symmetry dropped accuracy to 0.5058 (Supplementary Table S1). Stationary dinucleotide composition (0.5970), phase-marginalised first-order Markov (0.6209) and aligned Markov models (0.6767 on mouse MNase; 0.8706 on mouse chemical dyads; [12]) drove single-locus accuracy.
2. TA–AT channel deviation on chemical dyad maps. On mouse and yeast H4S47C chemical dyads, the single TA–AT difference channel failed narrowband selectivity because of sharp cleavage-proximal spikes at ±3.5 bp, whereas WW/SS and the full 16-dinucleotide projection passed cleanly.
3. Coordinate and data-processing corrections.
   - *Human HeLa chemical dyads (GSE296340):* In our processing of deposited width-1 bigWig intervals, raw 0-based coordinates yielded WW/SS phase +145.2° on 612,876 test-set dyads, whereas a −1-bp shift restored palindromic symmetry (−179.8°; −2 bp overshot to −144.8°). Unshifted mouse (GSE82127; −179.9°) and yeast (GSE36063; −179.1°) chemical maps served as 0-bp controls in the identical coordinate convention. All HeLa overlays apply −1 bp.
   - *Cross-phylum lesion centring:* Sequence-only centring before phase computation mapped *Drosophila* GSE267055 WIG tracks to 0-based $\mathrm{round}(x - 0.5) - 1$ and *C. elegans* GSE280347 10-bp BED intervals to start + 4 (100% dipyrimidine purity on both strands across all 32 pre-filtered files versus ≤ 69% shifted).
   - *Software package review corrections:* Independent code review of the weft-phase package prior to release fixed seven implementation defects, including even-width BED centring and variance stabilisation of imbalanced paired-swap permutations.
4. Protocol adaptations and post-hoc sensitivity checks.
   - *Control context width:* Cross-phylum local controls used 6-mer primary and 4-mer sensitivity matching (alongside 3-mer) rather than the originally planned 5-mer and 7-mer contexts; exact 6-mer matching within ±500 bp retains 18%–26% of thinned sites, and results agree across 3-, 4- and 6-mer controls.
   - *Drosophila bridge map:* An informal early note cited GSE96688 as a candidate fly chemical dyad map, but GSE96688 is a mouse single-cell MNase dataset; the committed protocol therefore used the *Drosophila* S2 MNase dyad map from Morledge-Hampton et al. [30] (WW/SS phase −170.4°, carried uncorrected at shift 0).
   - *Plasma window span and deduplication:* Plasma streaming used 16 fixed 20-Mb windows (320 Mb total) rather than 200 Mb or full autosomes so the shallowest libraries cleared 50,000 matched pairs (~46,000 projected on 200 Mb). In FinaleDB, 262 Cristiano healthy libraries comprise 246 unique base sample IDs (244 CGPLH and 2 CGH IDs, versus 245 healthy individuals in the primary Cristiano cohort) plus 16 Rep-suffixed repeat libraries; sample-level summaries retain one primary non-Rep library per base ID ($D = 278$ total), with the 16 Rep-suffixed pairs providing a repeat-variance benchmark.
   - *Fly controls, site saturation and post-hoc equal-depth check:* *Drosophila* No-UV (GSM8259005) deposited only a 16-row dinucleotide summary without coordinates and could not be tested; fly Rep 1 pools two runs of GSM8259006, and both fly replicates share one naked library. Because primary cross-phylum runs collapsed reads to unique genomic sites—which attenuates $s_0$ with site saturation (pooling the two 0 h worm replicates reduced cell-alone $s_0$ by 16%–42%)—and paired worm Rep 1/2 with Naked 1/2 arbitrarily, a post-hoc sensitivity analysis evaluated equal-read-depth downsampling before collapsing (9,134,090 reads in fly; 10,009,147 in worm), uncollapsed read-weighted thinning, and all four worm pairings (Supplementary Table S7 Part D). At 4-mer, equal depth slightly lowered fly Rep 1 (0.175 to 0.170) and worm PATC < 275 Rep 2 − Naked 2 (0.086 to 0.074), though every 0 h contrast stayed strongly positive.
5. Non-replications, germline variance reconciliation and statistical notes.
   - *Validation-set non-replications and mechanistic controls:* HEK293T HIV-1 integration ($R = 1.52$, lower 95% $\Delta_{\mathrm{nb}}$ CI −0.090), mononucleosomal cfDNA midpoints (160–175 bp; lower $\Delta_{\mathrm{nb}}$ CI −0.013), six weaker secondary somatic signatures (SBS18, SBS5, SBS40, SBS12, lung SBS4, liver SBS4), APOBEC signatures SBS2/SBS13 (indeterminate), and all five validation-tested transcription factors (0 of 5) did not replicate on validation chromosomes. On development chromosomes, topoisomerase II breaks [23] showed linker enrichment ($R = 0.28$), mouse SPO11 breaks [24] showed broadband modulation ($R = 0.46$), and a single-sample NHF1 UV CPD time course [19] damped physically between 0 h and 24 h while retaining sequence-based phasing.
   - *Germline omnibus-versus-projection reconciliation:* On test chromosomes, aligning 1000G rare non-CpG variants to HeLa dyads gave signed 180° modulation +1.6% (95% 10-kb block-bootstrap CI +0.4% to +2.8%), whereas the 13-frequency omnibus dyad-shift test was non-significant ($R = 1.21$, $P = 0.333$; single-frequency shift $P = 0.183$). This difference reflects both lower statistical power of a 13-frequency omnibus shift test relative to a 1-df directional projection (~44% joint power at 50,000 events for a 2% signal; Extended Data Fig. 1a) and wider variance under 1-Mb dyad displacements than 10-kb event-block resampling at fixed dyads.
   - *Sign-flip $P$-values and selectivity $R$:* Cluster sign-flip $P$-values test $\mathbb{E}[\Delta Z] = 0$ and can reject broadband background at large $N$ in flat controls (SBS3 $z = 2.02, P \le 0.001, R = 0.80$; HIV-1 HEK293T $z = 29.5, R = 1.33$). Conversely, $R = \max_{\mathrm{ON}} / \max_{\mathrm{SB}}$ has a noisy extreme-value denominator (reaching 3.45 at $P = 0.09$ on one high-$N$ 4-mer null slice and varying between Supplementary Table S3 Parts A and B when 7-mer filtering removes ~6%–9% of events). Continuous metrics ($z$, $s_0$, phase SE) are therefore reported alongside $R$.

---

### Supplementary Table S1 | Single-window reference curves and empirical cross-validation AUROC decomposition.

Evaluated on development-set nucleosome dyads paired 1:1 with composition-matched local off-dyad windows (5-fold chromosome-block cross-validation for mouse; 4-fold for yeast). The equal-covariance phase-unknown reference curve $1 - \frac{1}{2}\exp(-\lambda_{12}/4)$ and phase-known reference curve $\Phi(\sqrt{\lambda_{12}/2})$ apply strictly to equal-covariance 10.3-bp spectral detectors; slight non-rotational covariance and poly(dA:dT) differences allow empirical quadratic scores to exceed the phase-unknown reference slightly, while aligned position-specific Markov models leverage non-periodic positional transitions beyond 10.3-bp Fourier power. Cross-spectral and lag-autocorrelation rows report standalone single-feature WW/SS AUROCs.

| Metric / Classifier | Mouse ESC chemical (*N* = 837,983) | Mouse ESC MNase (*N* = 388,674) | Yeast chemical (*N* = 3,644) |
| :--- | ---: | ---: | ---: |
| Single-channel WW/SS signal $\lambda_{\mathrm{WW}}$ (*M* = 0) | 0.2313 | 0.0264 | 0.6550 |
| 16-dinucleotide rank-12 signal $\lambda_{12}$ (*M* = 0; gain) | 0.5060 (2.19×) | 0.0352 (1.33×) | 0.9196 (1.40×) |
| Equal-covariance phase-unknown reference curve | 0.5594 | 0.5044 | 0.6027 |
| Equal-covariance phase-known reference curve | 0.6925 | 0.5528 | 0.7511 |
| Cross-spectral coherence (single-window test, not pursued) | 0.5122 | 0.5081 | 0.5206 |
| Asymmetric lag autocorrelation (baseline) | 0.5103 | 0.5205 | 0.5273 |
| Slope-balanced lag autocorrelation (no lag 5) | 0.5100 | 0.5058 | 0.5269 |
| Pure non-periodic slope $R(30) - R(5)$ | 0.5137 | 0.5371 | 0.5314 |
| Negative lag-1 poly(dA:dT) decay only | 0.5038 | 0.5655 | 0.5736 |
| 16-dinucleotide rotational, phase unknown (empirical) | 0.5464 | 0.5247 | 0.5683 |
| 16-dinucleotide rotational, phase known (empirical) | 0.6962 | 0.5520 | 0.7586 |
| Stationary 2-mer composition (first-order Markov) | 0.5317 | 0.5970 | 0.6276 |
| Phase-marginalised (±5 bp) first-order Markov | 0.6860 | 0.6209 | 0.8146 |
| Aligned first-order Markov (NuPoP-equivalent; [12]) | 0.8706 | 0.6767 | 0.9553 |

---

### Supplementary Table S2 | Null calibration, high-*N* pooled verification, injected-signal power and dyad symmetry check.

#### Part A. Real-genome pseudo-event null calibration (200 disjoint replicates, human development set)

| Configuration | Replicates | Mean *N* / rep | Reject *P* ≤ 0.05 | Reject *P* ≤ 0.05 & *R* ≥ 2 |
| :--- | ---: | ---: | ---: | ---: |
| Sequence 16-dinuc., off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 7.0% | 2.0% |
| Sequence WW/SS, off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 3.0% | 1.0% |
| Sequence 16-dinuc., all events, donor flips (*M* = 5 bp) | 200 | 694.1 | 5.0% | 3.0% |
| Sequence 16-dinuc., unmasked legacy controls (*M* = 5 bp) | 200 | 453.8 | 6.5% | 2.0% |
| Sequence 16-dinuc., 10-kb block flips (*M* = 5 bp) | 200 | 694.1 | 5.5% | 2.5% |
| Sequence 16-dinuc., 10-kb block flips (*M* = 6 bp) | 200 | 694.1 | 6.0% | 3.5% |
| Sequence 16-dinuc., 10-kb block flips (*M* = 12 bp) | 200 | 694.1 | 5.0% | 1.0% |
| Map-based dyad overlay, expectation-normalised shift null | 200 | 240.3 (in-win) | 3.5% | 2.5% |

#### Part B. High-*N* pooled real-genome pseudo-event null check (416,317 events, pooled and in four groups)

Evaluated on real human development sequence across realistic sample sizes ($N = 35,774$ to $416,317$ per test). Pooled sequence amplitudes were 0.002–0.008 (against 0.04–0.44 in real datasets), and pooled map-based overlay amplitudes were 0.0006–0.0008 at 144,189 in-window events ($P = 0.95$).

| Statistic | *N* per test | Largest *z* | Largest *R* | Smallest *P* |
| :--- | :---: | ---: | ---: | ---: |
| Sequence 16-dinuc. (*M* = 5 bp), masked controls, all sites | 104,079–416,317 | 0.96 | 0.57 | 0.32 |
| Sequence 16-dinuc. (*M* = 5 bp), masked controls, off-dyad | 67,893–272,128 | 0.87 | 0.52 | 0.57 |
| Sequence 16-dinuc. (*M* = 5 bp), unmasked controls, off-dyad | 67,893–272,128 | 1.07 | 0.68 | 0.50 |
| Sequence WW/SS (*M* = 5 bp); 16-dinuc. (*M* = 6, 12 bp) | 35,917–416,317 | 1.19 | 1.29 | 0.16 |
| Map-based overlay, 4-mer expectation | 35,774–144,189 | — | 3.45 | 0.09 |
| Map-based overlay, 3-mer expectation | 35,832–144,189 | — | 0.34 | 0.66 |

#### Part C. Injected 10.3-bp signal joint-criterion power calibration (human development set)

Both modes inject the same physical modulation amplitude $A$ ($1 + A\cos(2\pi f_0 d)$, assuming sampled events sit on nucleosomes with mouse chemical-dyad periodicity for the sequence rows). Joint detection power requires $P \le 0.05$, $R \ge 2$ and correct sign (map-based overlay also requires lower 95% $\Delta_{\mathrm{nb}}$ CI > 0; Extended Data Fig. 1).

| Estimator / Mask | Injected amp | *N* = 5,000 | *N* = 10,000 | *N* = 20,000 | *N* = 50,000 | *N* = 100,000 | *N* = 200,000 |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Map-based dyad overlay (in-window *N*) | 2% | 0.030 | 0.065 | 0.125 | 0.435 | 0.855 | 0.975 |
| Map-based dyad overlay (in-window *N*) | 5% | 0.265 | 0.700 | 0.885 | 1.000 | 1.000 | 1.000 |
| Map-based dyad overlay (in-window *N*) | 10% | 0.850 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| Sequence 16-dinuc. (*M* = 5 bp) | 5% | 0.004 | 0.004 | 0.008 | 0.062 | 0.226 | 0.622 |
| Sequence WW/SS (*M* = 5 bp) | 5% | 0.000 | 0.002 | 0.010 | 0.024 | 0.026 | 0.166 |
| Sequence 16-dinuc. (*M* = 5 bp) | 10% | 0.014 | 0.040 | 0.124 | 0.628 | 0.960 | 1.000 |
| Sequence WW/SS (*M* = 5 bp) | 10% | 0.004 | 0.008 | 0.028 | 0.162 | 0.532 | 0.920 |
| Sequence 16-dinuc. (*M* = 12 bp) | 5% | 0.002 | 0.006 | 0.012 | 0.114 | 0.374 | 0.878 |
| Sequence WW/SS (*M* = 12 bp) | 5% | 0.000 | 0.004 | 0.008 | 0.038 | 0.140 | 0.444 |
| Sequence 16-dinuc. (*M* = 12 bp) | 10% | 0.032 | 0.064 | 0.204 | 0.824 | 0.996 | 1.000 |
| Sequence WW/SS (*M* = 12 bp) | 10% | 0.002 | 0.016 | 0.084 | 0.458 | 0.870 | 1.000 |
| Sequence 16-dinuc. (*M* = 15 bp) | 10% | 0.012 | 0.058 | 0.248 | 0.842 | 0.998 | 1.000 |
| Sequence WW/SS (*M* = 15 bp) | 10% | 0.008 | 0.012 | 0.040 | 0.330 | 0.782 | 0.994 |

#### Part D. Synthetic phase/mask oracles and cross-species dyad symmetry check

Synthetic phase/mask oracles recovered injected phases to numerical precision across $M \in \{0, 5, 10, 12, 15\}$ bp with zero $2f_0$ leakage. Dyad WW/SS palindrome symmetry across four species in the identical 0-based coordinate convention:

| Dyad map | Shift applied | Valid dyads | WW/SS phase φ | Symmetry note |
| :--- | :---: | ---: | ---: | :--- |
| Mouse ESC chemical (GSE82127) | 0 bp (unshifted) | 837,983 | −179.9° | Palindromic control (±180°) |
| Yeast chemical (GSE36063) | 0 bp (unshifted) | 3,644 | −179.1° | Palindromic control (±180°) |
| *Drosophila* S2 MNase dyad map | 0 bp (unshifted) | 428,003 | −170.4° | Palindrome *r* = 0.977 (~10° off ±180°, shift = 0) |
| Human HeLa chemical (GSE296340, test) | 0 bp (raw bigWig) | 612,876 | +145.2° | ~35° (+1 bp) offset |
| Human HeLa chemical (GSE296340, test) | −1 bp (adopted) | 612,876 | −179.8° | Restores ±180° symmetry |
| Human HeLa chemical (GSE296340, test) | −2 bp (check) | 612,876 | −144.8° | Overshoots by ~35° |

---

### Supplementary Table S3 | Development-set pan-cancer, integration, DNA damage, cfDNA and germline catalogue.

#### Part A. All 19 pan-cancer somatic mutational signatures on the development set (*M* = 5 bp, 16-dinucleotide channel)

| Signature | Seq. *z* | Seq. *R* | Seq. *P* (1,000 draws) | Seq. φ | Map *N* (in-win) | Map amp (*f*₀) | Map *R* | Map *P* (1,000 draws) | Map φ | Disposition |
| :--- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | :---: | ---: | :--- |
| SBS7a | 6.56 | 16.91 | ≤ 0.001 | +2.1° | 869,345 | 0.1676 | 39.26 | ≤ 0.001 | −1.1° | Primary → Confirmed |
| SBS7a+7b | 7.04 | 15.51 | ≤ 0.001 | +1.1° | 1,194,326 | 0.1556 | 53.66 | ≤ 0.001 | −0.8° | Pooled companion |
| SBS7c | 4.48 | 12.58 | ≤ 0.001 | −5.0° | 21,758 | 0.0921 | 8.11 | ≤ 0.001 | +7.5° | Secondary → Confirmed |
| SBS7d | 5.92 | 3.47 | ≤ 0.001 | +0.9° | 13,265 | 0.2114 | 28.22 | ≤ 0.001 | +1.2° | Primary → Confirmed |
| SBS4 (Liver ICGC) | 3.32 | 6.16 | ≤ 0.001 | +2.7° | 2,927 | 0.1027 | 3.14 | 0.008 | −13.5° | Secondary → Not replicated |
| SBS4 (Lung non-PCAWG) | 2.57 | 3.65 | ≤ 0.001 | +5.3° | 36,694 | 0.0418 | 4.29 | ≤ 0.001 | +6.2° | Secondary → Not replicated |
| SBS22 | 1.25 | 0.30 | 0.329 | +60.6° | 12,481 | 0.0156 | 0.45 | 0.801 | +27.2° | Flat control |
| SBS17b | 8.18 | 17.91 | ≤ 0.001 | +179.9° | 73,342 | 0.3713 | 24.98 | ≤ 0.001 | +178.6° | Primary → Confirmed |
| SBS17a | 7.89 | 14.69 | ≤ 0.001 | −179.1° | 24,951 | 0.3592 | 34.53 | ≤ 0.001 | −175.7° | Primary → Confirmed |
| SBS18 | 7.18 | 9.36 | ≤ 0.001 | −176.7° | 16,550 | 0.0807 | 3.57 | ≤ 0.001 | +172.7° | Secondary → Not replicated |
| SBS1 | 6.17 | 3.67 | ≤ 0.001 | −3.1° | 85,418 | 0.0770 | 11.99 | ≤ 0.001 | +10.6° | Primary → Confirmed |
| SBS2 | 0.53 | 0.51 | 0.143 | −9.3° | 38,480 | 0.0243 | 0.69 | 0.067 | −161.7° | APOBEC (indeterminate) |
| SBS13 | 0.53 | 0.36 | 0.331 | −63.9° | 39,831 | 0.0327 | 1.89 | 0.010 | +171.4° | APOBEC (indeterminate) |
| SBS9 | 2.42 | 3.17 | ≤ 0.001 | +177.9° | 5,824 | 0.0443 | 1.80 | 0.304 | −113.8° | Weak map (*R* < 2) |
| SBS5 | 5.34 | 5.80 | ≤ 0.001 | +173.8° | 308,779 | 0.0191 | 5.15 | ≤ 0.001 | −177.1° | Secondary → Not replicated |
| SBS40 | 5.86 | 4.24 | ≤ 0.001 | −172.8° | 112,333 | 0.0216 | 2.07 | ≤ 0.001 | +173.9° | Secondary → Not replicated |
| SBS3 | 2.02 | 0.80 | ≤ 0.001 | +151.5° | 59,945 | 0.0073 | 0.64 | 0.133 | +155.5° | Flat control (broadband *P*, *R* < 2) |
| SBS12 | 4.60 | 27.65 | ≤ 0.001 | +174.9° | 4,156 | 0.0986 | 7.33 | 0.002 | +173.3° | Secondary → Not replicated |
| MMR-deficient pool | 2.35 | 0.85 | 0.005 | +176.9° | 36,005 | 0.0131 | 0.98 | 0.417 | −164.1° | Flat control (broadband *P*, *R* < 2) |

#### Part B. Higher-order 3/5/7-mer conditioning and *M* = 5, 10, 15 bp central-mask stress test (development set)

Counts are ~6%–9% smaller than in Part A because 7-mer conditioning requires unambiguous flanking bases across the 7-mer window and independent local control redraws.

| Signature | *N* (in-win) | 3-mer *R* / amp (*f*₀) | 5-mer *R* / amp (*f*₀) | 7-mer *R* / amp (*f*₀) | 7-mer φ (*P*) | *M* = 5 16-d *R* (*z*) | *M* = 10 16-d *R* (*z*) | *M* = 15 16-d *R* (*z*) |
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

#### Part C. Retroviral and DNA transposon integration datasets (development set, *M* = 12 bp, 16-dinucleotide channel)

| Dataset | Thinned *N* | Seq. *z* | Seq. *R* | Seq. φ | Map *N* | Map amp (*f*₀) | Map *R* | Map *P* | Map φ | SHL ±3.5 excess |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| PFV wild-type (cells) | 33,702 | 23.92 | 4.16 | −177.0° | 12,126 | 0.2782 | 6.03 | ≤ 0.001 | −176.5° | +2.578 |
| PFV GAG R540Q (cells) | 17,308 | 15.55 | 3.85 | +177.5° | 6,041 | 0.2411 | 9.33 | ≤ 0.001 | +178.6° | +2.437 |
| PFV naked human DNA | 542,731 | 2.20 | 0.90 | −32.3° | 204,213 | 0.0092 | 0.22 | 0.074 | +162.8° | −0.095 |
| Simian FV wild-type (cells) | 6,059 | 10.59 | 2.87 | +178.4° | 1,958 | 0.1919 | 4.37 | ≤ 0.001 | −172.8° | +1.386 |
| HIV-1 pooled HeLa (2 WT + 6 SON/SRRM2 KD) | 2,275 | 3.95 | 1.50 | +173.0° | 864 | 0.2064 | 7.44 | 0.011 | −137.7° | +1.045 |
| HIV-1 HEK293T WT | 108,515 | 29.53 | 1.33 | +179.4° | 41,012 | 0.1522 | 2.63 | ≤ 0.001 | +165.7° | +1.063 |
| HIV-1 HEK293T SETD2-KO | 60,621 | 23.62 | 1.39 | +176.4° | 23,274 | 0.1534 | 2.49 | ≤ 0.001 | +175.0° | +1.146 |
| HIV-1 U2OS WT | 174,159 | 29.81 | 1.25 | −179.8° | 60,525 | 0.1221 | 1.65 | ≤ 0.001 | +166.6° | +0.964 |
| HIV-1 U2OS CPSF6-KD | 109,094 | 33.13 | 1.46 | +178.5° | 32,687 | 0.1613 | 2.65 | ≤ 0.001 | +172.9° | +1.119 |
| MLV K562 WT | 31,549 | 12.96 | 2.58 | +179.7° | 13,405 | 0.2536 | 45.25 | ≤ 0.001 | +175.6° | +0.764 |
| piggyBat WT (HCT116, vs. unused TTAA) | 6,890 | 0.17 | 0.47 | +155.1° | 2,680 | 0.1107 | 2.63 | 0.027 | −173.5° | +0.179 |
| piggyBat mutant (HCT116, vs. unused TTAA) | 37,256 | 1.47 | 1.41 | +155.3° | 15,428 | 0.0905 | 7.21 | ≤ 0.001 | −175.8° | +0.068 |

#### Part D. DNA damage, repair, double-strand breaks, plasma cfDNA and germline datasets (development set, *M* = 6 bp for UV/DSB/cfDNA and *M* = 5 bp for germline, 16-dinucleotide channel)

| Dataset | Thinned *N* | Seq. *z* | Seq. *R* | Seq. φ | Map *N* | Map amp (*f*₀) | Map *R* | Map *P* | Map φ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| UV CPD cellular (A375, GSE119249) | 1,332,211 | 10.68 | 10.00 | +0.9° | 480,287 | 0.0755 | 112.86 | ≤ 0.001 | −2.1° |
| UV CPD naked DNA (GSE119249) | 1,256,360 | 1.33 | 2.57 | −96.3° | 455,508 | 0.0086 | 2.44 | 0.019 | +173.2° |
| UV CPD 0 h (NHF1, GSE98025, 1 sample) | 1,187,502 | 9.55 | 3.31 | −5.7° | 427,561 | 0.0175 | 2.66 | ≤ 0.001 | −4.3° |
| UV CPD 24 h (NHF1, GSE98025, 1 sample) | 1,045,224 | 6.66 | 2.54 | −2.4° | 377,222 | 0.0032 | 0.51 | 0.099 | −117.2° |
| UV CPD GM12878 (GSE98025) | 576,545 | 9.90 | 7.70 | +4.5° | 199,770 | 0.0505 | 18.91 | ≤ 0.001 | −5.6° |
| UV (6-4)PP cellular (GSE98025) | 964,485 | 6.99 | 1.52 | −7.5° | 356,005 | 0.0093 | 0.21 | 0.052 | −4.7° |
| UV (6-4)PP naked DNA (GSE98025) | 1,228,887 | 1.51 | 0.16 | +0.3° | 443,545 | 0.0478 | 14.47 | ≤ 0.001 | +179.0° |
| TOP2 CC-seq VP16 (RPE-1) | 200,142 | 4.40 | 0.26 | +6.4° | 65,492 | 0.0320 | 0.28 | ≤ 0.001 | −172.0° |
| TOP2 CC-seq untreated (RPE-1) | 1,933 | 2.01 | 0.19 | −169.6° | 459 | 0.1390 | 0.46 | 0.259 | +136.4° |
| Plasma cfDNA 5' ends (IH02, 100–150 bp) | 298,074 | 9.86 | 7.68 | −2.1° | 105,232 | 0.0928 | 16.80 | ≤ 0.001 | +5.4° |
| Plasma cfDNA midpoints (IH02, 160–175 bp) | 226,651 | 4.02 | 4.03 | +175.0° | 84,507 | 0.0378 | 9.77 | ≤ 0.001 | −176.3° |
| 1000G phased AC=1 CpG / non-CpG (2 classes) | 0 | — | — | — | 0 | — | — | — | — |
| CEPH paternal sperm DNMs | 1,185 | 1.08 | 0.53 | +129.9° | 453 | 0.0466 | 0.31 | 0.889 | −152.2° |
| CEPH maternal oocyte DNMs | 274 | 0.56 | 0.10 | −119.4° | 106 | 0.1323 | 0.32 | 0.937 | −177.8° |
| denovo-db WGS DNMs | 36,645 | 1.99 | 1.82 | +173.9° | 13,351 | 0.0152 | 0.42 | 0.852 | +105.9° |
| Mouse meiotic SPO11 DSBs (mm9) | 445,300 | 5.33 | 0.46 | +178.9° | 55,299 | 0.0136 | 1.21 | 0.006 | +13.8° |

#### Part E. 1000 Genomes development-set 16-cell Bonferroni grid (chr19 + chr22)

| Variant class | Mask | Template | *z* | *R* | Raw *P* | Bonferroni *P* (×16) | φ | Clears Bonf. & *R* ≥ 2 |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: |
| Rare AC=2–5 CpG | 5 bp | WW/SS | 0.22 | 0.13 | 0.8591 | 1.0000 | −53.0° | No |
| Rare AC=2–5 CpG | 5 bp | 16-dinuc. | 1.97 | 2.35 | 0.0190 | 0.3037 | −22.5° | No |
| Rare AC=2–5 CpG | 10 bp | WW/SS | 0.40 | 0.17 | 0.8601 | 1.0000 | +65.4° | No |
| Rare AC=2–5 CpG | 10 bp | 16-dinuc. | 2.39 | 3.05 | 0.0050 | 0.0800 | −1.9° | No |
| Rare AC=2–5 non-CpG | 5 bp | WW/SS | 2.01 | 1.66 | 0.0320 | 0.5115 | −157.5° | No |
| Rare AC=2–5 non-CpG | 5 bp | 16-dinuc. | 4.88 | 9.63 | ≤ 0.001 | 0.0160 | −166.3° | Yes |
| Rare AC=2–5 non-CpG | 10 bp | WW/SS | 1.80 | 0.98 | 0.0789 | 1.0000 | −156.9° | No |
| Rare AC=2–5 non-CpG | 10 bp | 16-dinuc. | 4.18 | 4.34 | ≤ 0.001 | 0.0160 | −168.4° | Yes |
| Common AF ≥ 5% CpG | 5 bp | WW/SS | 1.37 | 1.84 | 0.2627 | 1.0000 | −58.0° | No |
| Common AF ≥ 5% CpG | 5 bp | 16-dinuc. | 1.92 | 1.13 | 0.0490 | 0.7832 | −29.1° | No |
| Common AF ≥ 5% CpG | 10 bp | WW/SS | 0.55 | 0.71 | 0.7702 | 1.0000 | −78.0° | No |
| Common AF ≥ 5% CpG | 10 bp | 16-dinuc. | 2.05 | 1.78 | 0.0380 | 0.6074 | −52.5° | No |
| Common AF ≥ 5% non-CpG | 5 bp | WW/SS | 0.42 | 0.17 | 0.8521 | 1.0000 | +153.3° | No |
| Common AF ≥ 5% non-CpG | 5 bp | 16-dinuc. | 2.71 | 1.66 | ≤ 0.001 | 0.0160 | −156.5° | No (*R* < 2) |
| Common AF ≥ 5% non-CpG | 10 bp | WW/SS | 1.21 | 0.38 | 0.3756 | 1.0000 | +157.8° | No |
| Common AF ≥ 5% non-CpG | 10 bp | 16-dinuc. | 2.92 | 1.51 | ≤ 0.001 | 0.0160 | −164.3° | No (*R* < 2) |

---

### Supplementary Table S4 | Validation-set replication matrix and extended test-set 16-dinucleotide versus WW/SS comparison.

#### Part A. Validation-set replication and negative-control matrix (6 chromosomes: chr4, chr6, chr12, chr14, chr18, chr21)

| Group | Dataset | In-window *N* | Map φ | \|Δφ vs. dev.\| | Map amp (*f*₀) | Amp ratio | Map *R* | $\Delta_{\mathrm{nb}}$ lo95 | *P* (1,000 draws) | Outcome |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| Primary (10/12) | SBS7a | 483,874 | +1.0° | 2.2° | 0.1554 | 0.93× | 34.59 | +0.927 | ≤ 0.001 | Pass → Tested |
| Primary | SBS7d | 7,245 | −0.9° | 2.1° | 0.2058 | 0.97× | 26.86 | +0.927 | ≤ 0.001 | Pass → Tested |
| Primary | SBS17a | 13,305 | +177.6° | 6.8° | 0.3330 | 0.93× | 13.55 | +2.843 | ≤ 0.001 | Pass → Tested |
| Primary | SBS17b | 40,081 | +179.2° | 0.5° | 0.3472 | 0.94× | 50.07 | +3.384 | ≤ 0.001 | Pass → Tested |
| Primary | SBS1 | 39,374 | −2.0° | 12.6° | 0.0669 | 0.87× | 6.53 | +0.095 | ≤ 0.001 | Pass → Tested |
| Primary | PFV (cells vs. naked) | 7,254 | +174.8° | 8.7° | 0.2313 | 0.83× | 8.91 | +1.030 | ≤ 0.001 | Pass → Tested |
| Primary | MLV (K562) | 6,018 | +179.5° | 3.9° | 0.2593 | 1.02× | 31.41 | +1.546 | ≤ 0.001 | Pass → Tested |
| Primary | HIV-1 (HEK293T WT) | 17,169 | +162.8° | 3.0° | 0.1008 | 0.66× | 1.52 | −0.090 | ≤ 0.001 | Fail (*R* < 2) |
| Primary | UV CPD (A375 vs. naked) | 198,934 | +0.3° | 2.4° | 0.0676 | 0.90× | 52.98 | +0.127 | ≤ 0.001 | Pass → Tested |
| Primary | UV CPD (GM12878) | 111,156 | −6.8° | 1.2° | 0.0491 | 0.97× | 15.48 | +0.050 | ≤ 0.001 | Pass → Tested |
| Primary | Plasma cfDNA 5' ends (IH02) | 62,200 | −7.9° | 13.3° | 0.0888 | 0.96× | 14.79 | +0.211 | ≤ 0.001 | Pass → Tested |
| Primary | Plasma cfDNA midpoints (160–175 bp) | 51,211 | −169.6° | 6.7° | 0.0322 | 0.85× | 2.68 | −0.013 | 0.006 | Fail (lo95 < 0) |
| Secondary (3/9) | SBS7c | 13,092 | −7.0° | 14.5° | 0.0910 | 0.99× | 17.08 | +0.155 | ≤ 0.001 | Pass → Tested |
| Secondary | SBS18 | 8,127 | +177.7° | 5.0° | 0.0581 | 0.72× | 1.74 | −0.132 | 0.035 | Fail |
| Secondary | SBS5 | 162,484 | +171.0° | 12.0° | 0.0184 | 0.96× | 2.02 | −0.005 | ≤ 0.001 | Fail |
| Secondary | SBS4 (Lung non-PCAWG) | 19,043 | +21.3° | 15.1° | 0.0326 | 0.78× | 1.08 | −0.073 | 0.065 | Fail |
| Secondary | SBS40 | 58,904 | −168.4° | 17.7° | 0.0184 | 0.85× | 2.68 | −0.018 | 0.011 | Fail |
| Secondary | SBS12 | 2,423 | −171.1° | 15.6° | 0.1666 | 1.69× | 7.18 | −0.017 | ≤ 0.001 | Fail |
| Secondary | SBS4 (Liver ICGC) | 1,516 | −40.1° | 26.6° | 0.1014 | 0.99× | 3.48 | −0.505 | 0.128 | Fail |
| Secondary | 1000G rare non-CpG (sequence) | 75,861 pairs | +177.3° | 16.4° | *(z = 3.43)* | — | 3.47 | — | ≤ 0.001 | Pass → Tested (seq.) |
| Secondary | PFV ±36.5-bp docking (cells − naked) | 7,254 | — | — | +2.094 excess | — | — | — | ≤ 0.001 | Pass → Tested |
| Descriptive | HIV-1 pooled HeLa (2 WT + 6 SON/SRRM2 KD) | 341 | −117.3° | 20.4° | 0.1203 | 0.58× | 0.65 | −3.011 | 0.683 | Underpowered |
| Negative control | APOBEC SBS2 / SBS13 | 18,978 / 19,536 | +158.1° / −156.3° | — | — | — | 1.59 / 0.64 | — | 0.034 / 0.246 | Indeterminate |
| Negative control | 5 transcription factors (NRF1, MAX, SPI1, SOX2, FOXA1) | 1,369–19,990 | — | 16.7°–48.0° | 0.012–0.062 | — | 0.09–1.23 | — | 0.050–0.973 | 0/5 replicate |
| Negative control | Naked UV (6-4)PP (GSE98025) | 237,593 | −176.1° | — | 0.0457 | — | 11.25 | — | ≤ 0.001 | Map-only wave recurs (seq. *R* = 0.18) |

#### Part B. Extended test-set map-based and 16-dinucleotide versus WW/SS metrics (companion to Main Table 1)

| Dataset (*M*) | Face | Map CI width *w* | Map amp (*f*₀) / *R* | Seq. *z* (16-d / WW) | Seq. *R* (16-d / WW) | Seq. *P* (16-d / WW) | Additional notes |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :--- |
| SBS7a (*M* = 5) | Out | 3.0° | 0.162 / 43.7 | 6.9 / 6.7 | 15.2 / 7.3 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| SBS7d (*M* = 5) | Out | 15.8° | 0.216 / 25.2 | 5.1 / 3.7 | 3.2 / 1.2 | ≤ 0.001 / ≤ 0.001 | WW/SS *R* < 2 |
| SBS17a (*M* = 5) | In | 7.7° | 0.378 / 36.8 | 8.0 / 7.8 | 17.1 / 3.6 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| SBS17b (*M* = 5) | In | 4.5° | 0.385 / 35.9 | 8.3 / 8.4 | 17.5 / 7.2 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| SBS1 (*M* = 5) | Out | 16.3° | 0.086 / 13.9 | 7.8 / 3.9 | 3.0 / 1.0 | ≤ 0.001 / ≤ 0.001 | WW/SS *R* < 2 |
| PFV cells vs. naked (*M* = 12) | In | 13.5° | 0.305 / 8.9 | 18.7 / 12.1 | 3.66 / 1.99 | ≤ 0.001 / ≤ 0.001 | Naked amp 0.008 (*R* = 0.50); WW/SS *R* < 2 |
| MLV K562 (*M* = 12) | In | 21.5° | 0.216 / 11.6 | 7.8 / 5.1 | 3.2 / 1.1 | ≤ 0.001 / ≤ 0.001 | WW/SS *R* < 2 |
| UV CPD A375 vs. naked (*M* = 6) | Out | 9.2° | 0.078 / 72.7 | 12.1 / 6.7 | 8.2 / 3.0 | ≤ 0.001 / ≤ 0.001 | Naked −176.0°, amp 0.012, *R* = 3.3 |
| UV CPD GM12878 (*M* = 6) | Out | 26.7° | 0.041 / 29.4 | 9.0 / 7.1 | 8.8 / 5.1 | ≤ 0.001 / ≤ 0.001 | Unpaired cell line |
| Plasma cfDNA IH02 (*M* = 6) | Out | 20.5° | 0.076 / 12.2 | 10.4 / 7.4 | 6.3 / 2.3 | ≤ 0.001 / ≤ 0.001 | Healthy donor EE86275 |
| SBS7c (*M* = 5) | Out | 35.9° | 0.078 / 4.9 | 4.6 / 4.4 | 22.1 / 3.1 | ≤ 0.001 / ≤ 0.001 | Unpaired secondary |
| 1000G rare non-CpG (*M* = 5) | In | — | +0.016 (signed 180°) / 1.2 | 3.6 / 1.9 | 4.28 / 1.93 | ≤ 0.001 / 0.057 | Seq. CI width 48.6°; *P*\* = 10.44 bp |
| Plasma cfDNA IH01 (*M* = 6) | Out | 13.3° | 0.122 / 10.6 | 10.9 / 5.5 | 4.9 / 0.7 | ≤ 0.001 / ≤ 0.001 | Donor EE86274; WW/SS *R* < 2 |
| Plasma cfDNA BH01 (*M* = 6) | Out | 11.2° | 0.134 / 21.6 | 14.6 / 9.2 | 6.9 / 2.1 | ≤ 0.001 / ≤ 0.001 | Donor EE86217 |

---

### Supplementary Table S5 | Development-set 20-TF motif self-periodicity atlas, with the PFV positive control.

Evaluated across 201 UniBind Robust DAMO BED files (analytic $P$-criterion-only 80%-power detectable relative amplitude in parentheses). Because bulk multi-tissue ChIP-seq peaks are largely nucleosome-depleted and aligned to HeLa dyads, this panel tests motif self-periodicity control rather than pioneer-factor nucleosome engagement. Exactly 3 of 20 TFs pass the map-based bound-over-unbound gate on development chromosomes (SPI1, MAX, NRF1); 0 of 20 pass both estimators; 0 of 5 replicate on validation chromosomes.

| Factor | Width | Bound *N* | Unbound *N* | Sequence *M* = 15 16-d (*z*, *R*, *P*, $P(f_0)$, *P*\*) | Map B/U *N* | Map amp (*f*₀; MDE₈₀ *P*-only) | Map B/U *R* | Map *P* | Map φ | Passes map |
| :--- | ---: | ---: | ---: | :--- | ---: | :---: | ---: | :---: | ---: | :---: |
| FOXA1 | 12 | 102,517 | 65,261 | *z* = 2.1, *R* = 3.98, ≤ 0.001, 0.012, 10.00 bp | 36,398 | 5.0% (4.4%) | 1.22 | 0.002 | −152.4° | No |
| FOXA2 | 11 | 107,675 | 70,830 | *z* = 0.9, *R* = 1.14, ≤ 0.001, 0.421, 10.00 bp | 38,979 | 3.5% (4.2%) | 1.26 | 0.017 | −165.5° | No |
| GATA3 | 8 | 56,780 | 44,976 | *z* = 1.1, *R* = 1.05, 0.063, 0.281, 10.60 bp | 21,088 | 3.0% (5.5%) | 0.81 | 0.163 | −144.6° | No |
| ESR1 | 17 | 51,960 | 34,059 | *z* = 0.3, *R* = 0.15, 0.689, 0.928, 10.60 bp | 21,002 | 2.4% (5.9%) | 0.38 | 0.482 | −175.9° | No |
| SPI1 | 20 | 80,415 | 38,240 | *z* = 0.5, *R* = 1.16, ≤ 0.001, 0.783, 10.60 bp | 30,536 | 5.4% (5.2%) | 2.10 | 0.005 | −75.4° | Yes |
| NR3C1 | 17 | 39,811 | 30,635 | *z* = 1.0, *R* = 1.09, 0.262, 0.393, 10.00 bp | 15,047 | 6.0% (6.4%) | 0.85 | 0.005 | +78.7° | No |
| CEBPA | 12 | 37,651 | 21,840 | *z* = 1.5, *R* = 0.72, 0.243, 0.115, 10.14 bp | 13,729 | 4.2% (7.4%) | 0.91 | 0.117 | +164.4° | No |
| CEBPB | 10 | 60,131 | 31,318 | *z* = 0.6, *R* = 0.59, 0.288, 0.680, 10.00 bp | 21,516 | 4.9% (6.2%) | 1.01 | 0.046 | −10.0° | No |
| POU5F1 | 11 | 21,250 | 16,021 | *z* = 0.2, *R* = 0.22, 0.416, 0.956, 10.60 bp | 8,285 | 5.0% (9.1%) | 0.27 | 0.278 | +126.4° | No |
| SOX2 | 11 | 48,918 | 38,948 | *z* = 0.7, *R* = 1.32, ≤ 0.001, 0.589, 10.60 bp | 17,773 | 6.4% (5.7%) | 1.96 | 0.005 | −74.7° | No (*R* = 1.96) |
| KLF4 | 12 | 23,546 | 14,790 | *z* = 0.4, *R* = 0.14, 0.953, 0.836, 10.60 bp | 9,113 | 7.0% (9.0%) | 0.77 | 0.017 | −111.4° | No |
| TP53 | 18 | 25,175 | 18,053 | *z* = 0.2, *R* = 0.48, 0.485, 0.949, 10.00 bp | 9,554 | 3.5% (8.3%) | 0.49 | 0.566 | +171.6° | No |
| ASCL1 | 10 | 30,383 | 19,994 | *z* = 0.9, *R* = 1.53, 0.146, 0.413, 10.60 bp | 11,742 | 5.0% (7.9%) | 0.93 | 0.102 | −61.4° | No |
| CTCF | 19 | 71,008 | 38,581 | *z* = 2.2, *R* = 0.61, ≤ 0.001, 0.012, 10.00 bp | 27,104 | 3.0% (5.6%) | 0.25 | 0.138 | +146.3° | No |
| MAX | 10 | 63,472 | 40,943 | *z* = 1.3, *R* = 0.75, 0.370, 0.191, 10.29 bp | 24,341 | 5.9% (5.5%) | 2.26 | 0.004 | −59.8° | Yes |
| YY1 | 12 | 39,754 | 27,026 | *z* = 0.6, *R* = 0.11, 0.748, 0.673, 10.60 bp | 13,290 | 1.0% (6.9%) | 0.13 | 0.813 | −131.9° | No |
| MYC | 12 | 51,989 | 38,760 | *z* = 0.7, *R* = 0.20, 0.724, 0.624, 10.00 bp | 18,420 | 5.4% (5.7%) | 1.20 | 0.011 | +17.2° | No |
| CREB1 | 13 | 31,303 | 23,636 | *z* = 1.4, *R* = 0.61, 0.129, 0.125, 10.60 bp | 10,951 | 4.5% (7.4%) | 1.75 | 0.226 | −0.0° | No |
| SP1 | 15 | 35,939 | 24,163 | *z* = 0.2, *R* = 0.76, 0.493, 0.964, 10.60 bp | 13,094 | 3.1% (7.0%) | 0.21 | 0.310 | +40.0° | No |
| NRF1 | 11 | 12,180 | 3,411 | *z* = 0.6, *R* = 0.16, 0.844, 0.687, 10.00 bp | 3,792 | 16.3% (18.9%) | 2.91 | 0.031 | +120.1° | Yes |
| PFV WT (positive control) | 2 (TSD) | 33,705 | 33,573 | *z* = 22.6, *R* = 3.62, ≤ 0.001, ≤ 0.001, 10.39 bp | 12,131 | 19.1% (6.4%) | 3.27 | ≤ 0.001 | −174.7° | Yes |

---

### Supplementary Table S6 | Healthy plasma cfDNA population diagnostics (*D* = 278 unique base sample IDs; 294 libraries; equal *N* = 50,000 paired 5' ends/library).

Primary rows retain the single primary non-Rep library per FinaleDB base sample ID; all-294-library totals and the 16 Rep-suffixed repeat pairs are reported alongside. Both 16-dinucleotide and WW/SS templates yield positive $s_0$ and phase within ±30° in every sample and library.

| Cohort / Template | Unit (*D* or *L*) | Mean $s_0$ (SD) | Range $s_0$ (p05–p95) | Circular mean φ (SD) | Descriptive *R* ≥ 2 (median *R*) | Covariate & repeat diagnostics (16-dinuc. $s_0$) |
| :--- | ---: | :---: | :---: | :---: | :---: | :--- |
| Unique base IDs, 16-dinuc. | 278 samples | +0.196 (0.017) | +0.169 to +0.219 | +0.7° (3.4°) | 278/278 (100.0%; 7.82) | Short len *r* = −0.45 (partial −0.18, *P* = 0.002); short frac *r* = +0.54; depth *r* = +0.14 (*P* = 0.018) |
| Unique base IDs, WW/SS | 278 samples | +0.196 (0.024) | +0.156 to +0.231 | +0.7° (5.1°) | 178/278 (64.0%; 2.28) | 278/278 positive & within ±30°; wider phase & amplitude SD |
| Cristiano unique, 16-dinuc. | 246 base IDs | +0.200 (0.014) | +0.179 to +0.220 | +0.5° (3.3°) | 246/246 (100.0%; 7.90) | 244 CGPLH + 2 CGH IDs; short len *r* = −0.19; GC *r* = +0.03; WW/SS 166/246 ≥ 2 |
| Jiang unique, 16-dinuc. | 32 base IDs | +0.169 (0.012) | +0.150 to +0.185 | +1.7° (4.1°) | 32/32 (100.0%; 7.09) | Cristiano/Jiang ratio 1.18× (*P* = 4.3 × 10⁻¹⁸); WW/SS 12/32 ≥ 2 |
| All streamed libraries (16-d / WW) | 294 libraries | +0.197 (0.016) / +0.196 (0.023) | +0.169 to +0.219 | +0.6° (3.4°) / +0.7° (5.2°) | 294/294 (7.84) / 185/294 (2.25) | Includes 16 Cristiano Rep-suffixed repeat libraries |
| Rep-suffixed repeat pairs (Cristiano) | 16 pairs | Diff mean +0.0002 (SD 0.0143) | Per-lib SD 0.0101 (RMS 0.0098) | Median \|Δφ\| 2.5° (SD 4.3°) | — | Implied biological SD within Cristiano < 0.01 (≤ 5% of mean) |
| Matched-50k human null (16-d / WW) | 200 reps | +0.001 (0.011) / +0.002 (0.016) | −0.017 to +0.018 | Uniform (17% within ±30°) | — | Variance-calibrated exact *N* = 50,000 paired thinned pseudo-events |

---

### Supplementary Table S7 | Cross-phylum (*Drosophila* and *C. elegans*) sensitivity strata, full control matrix, nulls and post-hoc equal-depth check.

#### Part A. Primary, sensitivity, repair and exploratory contrasts (unique-site collapsed primary run, mouse 16-dinucleotide template, *M* = 6 bp)

Swap $P$-values are two-sided 10-kb macro-block label-swap permutations (1,000 draws) except the S2 MNase bridge row (one-sided > 0). Sample counts show paired *in vivo* versus naked (c/n) on single-replicate rows and Rep 1 / Rep 2 counts (R1/R2) on summary rows.

| Species / Stratum | Context | Contrast | *N* (paired) | Signed 0° amp $s_0$ (95% CI) | Phase φ (95% CI) | Swap *P* |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| *D. melanogaster* (dm6) | 6-mer | 0 h Rep 1 − Naked | 70,393 / 67,799 (c/n) | +0.175 (+0.148 to +0.204) | −1.9° (−11.0° to +7.0°) | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 6-mer | 0 h Rep 2 − Naked | 71,519 / 67,799 (c/n) | +0.114 (+0.084 to +0.139) | +3.5° (−10.8° to +18.4°) | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 317,492 / 318,201 (R1/R2) | +0.175 / +0.119 | −1.5° / −0.4° | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 367,562 / 366,994 (R1/R2) | +0.172 / +0.124 | +1.9° / +6.7° | ≤ 0.001 (2-sided) |
| *D. melanogaster* S2 MNase bridge | 4-mer | Rep 1 / Rep 2 / Pooled − Naked | 233k–238k in-win | +0.016 / +0.017 / +0.015 | −19.1° / −11.5° / −8.4° | ≤ 0.001 (1-sided) |
| *C. elegans* PATC < 275 (primary) | 6-mer | 0 h Rep 1 − Naked 1 | 73,323 / 71,685 (c/n) | +0.096 (+0.068 to +0.125) | −12.7° (−30.0° to +4.9°) | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 275 (primary) | 6-mer | 0 h Rep 2 − Naked 2 | 75,624 / 73,750 (c/n) | +0.086 (+0.060 to +0.113) | −2.6° (−21.9° to +15.4°) | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 275 | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 247,708 / 248,730 (R1/R2) | +0.096 / +0.086 | −0.6° / +3.7° | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 275 | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 285,160 / 284,767 (R1/R2) | +0.109 / +0.074 | −0.7° / +1.2° | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 100 | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 65,464 / 67,111 (R1/R2) | +0.104 / +0.087 | +5.8° / +13.5° | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 100 | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 232,537 / 232,626 (R1/R2) | +0.087 / +0.070 | +1.1° / −4.5° | ≤ 0.001 (2-sided) |
| *C. elegans* PATC < 100 | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 269,337 / 268,746 (R1/R2) | +0.084 / +0.063 | +5.8° / −6.0° | ≤ 0.001 (2-sided) |
| *C. elegans* whole genome | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 75,526 / 78,546 (R1/R2) | +0.140 / +0.124 | −2.7° / −1.5° | ≤ 0.001 (2-sided) |
| *C. elegans* inside PATC (≥ 275) | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 1,721 / 1,724 (R1/R2) | +0.110 / +0.234 (CIs span 0) | +7.5° / −31.7° | 0.487 / 0.162 |
| *C. elegans* descriptive repair (8 h, PATC < 100) | 6-mer | 8 h Rep 1 / Rep 2 − Naked | 68,153 / 68,856 (R1/R2) | +0.173 / +0.145 | +5.4° / −2.1° | ≤ 0.001 (2-sided) |
| *C. elegans* descriptive repair (24 h, PATC < 100) | 6-mer | 24 h Rep 1 / Rep 2 − Naked | 68,503 / 68,541 (R1/R2) | +0.155 / +0.148 | −3.1° / +11.8° | ≤ 0.001 (2-sided) |
| *C. elegans* descriptive repair (48 h, PATC < 100) | 6-mer | 48 h Rep 1 / Rep 2 − Naked | 68,464 / 67,629 (R1/R2) | +0.183 / +0.140 | +3.2° / +8.3° | ≤ 0.001 (2-sided) |
| *C. elegans* exploratory (6-4)PP (PATC < 100) | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 62,409 / 56,598 (R1/R2) | +0.125 / +0.131 | +0.8° / +0.4° | ≤ 0.001 (2-sided) |

#### Part B. Complete cross-phylum naked-DNA and No-UV control matrix

Across the 39 outside-PATC and whole-genome single-arm control tests (36 worm plus 3 fly naked tests), 13 intervals lie wholly below zero (10 of 36 worm tests and all 3 fly naked tests; minor-groove-in, opposite to the *in vivo* effect) and 1 barely above (+0.011 at 3-mer PATC < 100); the separate 16-test inside-PATC positive-confound stress rows are shown below. Naked Rep 1 − Rep 2 uses an independent-arm SE approximation from single-arm bootstrap intervals.

| Species / Stratum | Context | Naked Rep 1 / Rep 2 alone ($s_0$) | No-UV Rep 1 / Rep 2 alone ($s_0$) | No-UV − Naked Rep 1 / Rep 2 ($s_0$; 2-sided *P*) | Approx. Nak 1 − Nak 2 (diff; *z*) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *D. melanogaster* (dm6) | 6-mer | −0.021 (−0.041 to −0.002) | Not testable (no coords) | Not testable | — |
| *D. melanogaster* (dm6) | 4-mer | −0.027 (−0.036 to −0.018) | Not testable (no coords) | Not testable | — |
| *D. melanogaster* (dm6) | 3-mer | −0.023 (−0.032 to −0.015) | Not testable (no coords) | Not testable | — |
| *C. elegans* PATC < 275 | 6-mer | −0.013 / +0.015 (CIs span 0) | −0.008 / −0.010 (CIs span 0) | +0.005 (0.730) / −0.024 (0.125) | −0.027 (*z* = −1.84) |
| *C. elegans* PATC < 275 | 4-mer | −0.025* / −0.005 | −0.004 / −0.020* | +0.021 (0.012) / −0.016 (0.062) | −0.020 (*z* = −2.36) |
| *C. elegans* PATC < 275 | 3-mer | −0.037* / +0.004 | −0.005 / −0.016* | +0.032 (0.001) / −0.020 (0.011) | −0.041 (*z* = −5.05) |
| *C. elegans* PATC < 100 | 6-mer | −0.012 / +0.009 (CIs span 0) | −0.019 / +0.004 (CIs span 0) | −0.006 (0.703) / −0.005 (0.772) | −0.021 (*z* = −1.38) |
| *C. elegans* PATC < 100 | 4-mer | −0.006 / +0.007 (CIs span 0) | +0.010 / +0.003 (CIs span 0) | +0.016 (0.047) / −0.005 (0.547) | −0.013 (*z* = −1.59) |
| *C. elegans* PATC < 100 | 3-mer | −0.011* / +0.011* | −0.002 / +0.002 (CIs span 0) | +0.009 (0.243) / −0.009 (0.243) | −0.022 (*z* = −2.92) |
| *C. elegans* whole genome | 6-mer | −0.039* / −0.007 | −0.005 / −0.013 (CIs span 0) | +0.034 (0.028) / −0.007 (0.672) | −0.032 (*z* = −2.13) |
| *C. elegans* whole genome | 4-mer | −0.033* / −0.002 | −0.006 / −0.018* | +0.027 (0.002) / −0.016 (0.064) | −0.030 (*z* = −3.51) |
| *C. elegans* whole genome | 3-mer | −0.032* / −0.002 | −0.008 / −0.018* | +0.024 (0.002) / −0.016 (0.045) | −0.030 (*z* = −3.94) |
| *C. elegans* inside PATC (≥ 100) | 6-mer | −0.134* / +0.055 | −0.059 / −0.125* | +0.075 (0.334) / −0.180 (0.020) | −0.189 (*z* = −2.58) |
| *C. elegans* inside PATC (≥ 100) | 4-mer | −0.220* / −0.052 | −0.110* / −0.218* | +0.109 (0.031) / −0.166 (0.003) | −0.167 (*z* = −3.24) |
| *C. elegans* inside PATC (≥ 275) | 6-mer | +0.034 / −0.011 (CIs span 0) | −0.003 / −0.235 (CIs span 0) | −0.037 (0.806) / −0.224 (0.202) | +0.045 (*z* = +0.28) |
| *C. elegans* inside PATC (≥ 275) | 4-mer | −0.203* / −0.163* | −0.162 / −0.513* | +0.041 (0.771) / −0.350 (0.003) | −0.040 (*z* = −0.35) |

*Asterisk denotes a single-arm 95% block-bootstrap CI excluding zero.*

#### Part C. Matched-real-*N* cross-phylum SE-calibration nulls (200 replicates each, 6-mer matched)

| Genome / Stratum | Matchable pool | Pool overlap | *N* / replicate | 1-arm mean $s_0$ | 1-arm reject (2-sided) | 2-arm diff reject (2-sided) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *D. melanogaster* (dm6) | 8,274,017 | 0.85% | 70,393 | +0.0010 | 6.0% | 6.5% |
| *C. elegans* PATC < 275 | 9,884,703 | 0.74% | 73,323 | +0.0001 | 4.0% | 4.0% |
| *C. elegans* PATC < 100 | 8,639,736 | 0.76% | 65,464 | −0.0002 | 5.0% | 3.0% |
| *C. elegans* whole genome | 10,279,773 | 0.73% | 75,526 | +0.0004 | 4.0% | 5.0% |

#### Part D. Post-hoc equal-read-depth, read-weighted (uncollapsed) and all-4-worm-pairings sensitivity check (6-mer primary, *M* = 6 bp)

Equal-depth mode draws exact equal valid reads without replacement before collapsing (9,134,090 reads/library in dm6; 10,009,147 reads/library across 0 h, naked and 8–48 h in ce11). Read-weighted mode skips collapsing via $\mathrm{Exp}(1)/c_i$ read-proportional 200-bp thinning. All 4-mer and PATC < 100 combinations are similarly positive (every 0 h contrast *P* ≤ 0.001, one-sided swap; at 4-mer equal depth, fly Rep 1 is +0.170, worm PATC < 275 Rep 2 − Nak 2 is +0.074, and worm PATC < 275 No-UV 2 − Nak 2 is −0.022, 95% CI −0.038 to −0.004).

| Species / Stratum | Mode | Contrast | Signed 0° amp $s_0$ (95% CI) | Phase φ | Swap *P* (1-sided > 0) |
| :--- | :--- | :--- | :---: | ---: | :---: |
| *D. melanogaster* (dm6) | Equal depth (9.13M) | 0 h Rep 1 − Naked / Rep 2 − Naked | +0.202 (+0.175 to +0.228) / +0.124 (+0.096 to +0.150) | +1.1° / −7.4° | ≤ 0.001 / ≤ 0.001 |
| *D. melanogaster* (dm6) | Read-weighted | 0 h Rep 1 − Naked / Rep 2 − Naked | +0.204 (+0.176 to +0.230) / +0.177 (+0.150 to +0.206) | −3.2° / −7.9° | ≤ 0.001 / ≤ 0.001 |
| *C. elegans* PATC < 275 | Equal depth (10.01M) | 0 h Rep 1 − Nak 1 / Rep 1 − Nak 2 | +0.126 (+0.097 to +0.154) / +0.116 (+0.089 to +0.146) | −3.4° / −5.4° | ≤ 0.001 / ≤ 0.001 |
| *C. elegans* PATC < 275 | Equal depth (10.01M) | 0 h Rep 2 − Nak 1 / Rep 2 − Nak 2 | +0.108 (+0.078 to +0.138) / +0.098 (+0.070 to +0.130) | +11.0° / +10.1° | ≤ 0.001 / ≤ 0.001 |
| *C. elegans* PATC < 275 | Equal depth (10.01M) | No-UV 1 − Nak 1 / No-UV 2 − Nak 2 | +0.019 (−0.012 to +0.051) / +0.005 (−0.026 to +0.037) | −13.9° / −74.3° | 0.099 / 0.382 |
| *C. elegans* PATC < 275 | Equal depth (10.01M) | 8 h / 24 h / 48 h Rep 1 − Nak 1 | +0.200 / +0.187 / +0.200 (Rep 2: +0.185 / +0.172 / +0.191) | −1.5° to +0.5° | ≤ 0.001 |
| *C. elegans* PATC < 275 | Read-weighted | 0 h Rep 1 − Nak 1 / Rep 1 − Nak 2 | +0.134 (+0.104 to +0.163) / +0.115 (+0.086 to +0.145) | +7.2° / −4.0° | ≤ 0.001 / ≤ 0.001 |
| *C. elegans* PATC < 275 | Read-weighted | 0 h Rep 2 − Nak 1 / Rep 2 − Nak 2 | +0.140 (+0.112 to +0.167) / +0.121 (+0.090 to +0.151) | +10.2° / +0.1° | ≤ 0.001 / ≤ 0.001 |
| *C. elegans* PATC < 275 | Read-weighted | No-UV 1 − Nak 1 / No-UV 2 − Nak 2 | +0.031 (+0.002 to +0.060) / −0.028 (−0.054 to +0.003) | +24.7° / −149.8° | 0.016 / 0.951 |
| *C. elegans* PATC < 275 | Read-weighted | 8 h / 24 h / 48 h Rep 1 − Nak 1 | +0.193 / +0.201 / +0.210 (Rep 2: +0.179 / +0.175 / +0.191) | −6.3° to +3.6° | ≤ 0.001 |
| *C. elegans* PATC < 100 | Equal depth / Read-wt. | All 4 pairings (0 h − Nak 1/2) | +0.094 to +0.133 (eq.) / +0.096 to +0.154 (rw.) | −13.7° to +7.7° | ≤ 0.001 |

---

### Supplementary Table S8 | Public datasets, accessions and coordinate conventions.

| Dataset / Analysis component | Source / Accession | Genome build & centring convention |
| :--- | :--- | :--- |
| Human chromosome splits | 11 dev (51.15%) / 6 val (25.34%) / 5 test (23.51%) autosomes (`splits/human_chrom_splits.tsv`) | GRCh38, whole-147-bp valid (Umap *k*50 = 1.0, rmsk, TRF) |
| Mouse 16-dinucleotide template | Mouse ESC H4S47C dyads (GSE82127; [10]) | mm9, 16 complex weights per mask (`weft_phase/data/mouse_esc_templates_v1.json`) |
| Human map-based dyad reference | HeLa H4S47C chemical dyads (GSE296340; [11]) | GRCh38, −1 bp symmetry shift restoring ±180° |
| Yeast chemical dyad benchmark | *S. cerevisiae* H4S47C dyads (GSE36063; [9]) | sacCer3, 0 bp unshifted control |
| Pan-cancer somatic mutations | PCAWG + non-PCAWG cohorts (Alexandrov et al. [13]) | GRCh37 → GRCh38 (+ strand), *M* = 5 bp |
| PFV cells vs. naked DNA | Lesbats et al. [14] (GSE97973, GSM2584468) | GRCh38, 2-bp TSD half-integer midpoint, *M* = 12 bp |
| MLV K562 integration | LaFave et al. [15] | GRCh37 → GRCh38, 4-bp TSD half-integer midpoint, *M* = 12 bp |
| HIV-1 & piggyBat comparators | GSE264152, GSE279615 [25], GSE245531 [17] | GRCh38, 1-bp / TTAA half-integer midpoint, *M* = 12 bp |
| UV CPD A375 cells vs. naked | Elliott et al. [18] (GSE119249) | GRCh37 → GRCh38, dimer half-integer midpoint, *M* = 6 bp |
| UV CPD GM12878, NHF1 & (6-4)PP | Hu et al. [19] (GSE98025) | GRCh37 → GRCh38, dimer half-integer midpoint, *M* = 6 bp |
| TOP2 & mouse SPO11 DSBs | GSE136943 [23], GSE84689 [24] | GRCh38 4-bp staggered / mm10 → mm9, *M* = 6 bp |
| Initial plasma cfDNA (3 donors) | Snyder et al. [26] (GSE71378) via FinaleDB [27] | GRCh38 EE86275/74/17, 100–150 bp 5' ends, *M* = 6 bp |
| Population plasma cfDNA (278 base IDs / 294 lib.) | Cristiano et al. [28] (246 + 16 Rep) & Jiang et al. [29] (32) via FinaleDB | GRCh38, 320 Mb, exact *N* = 50,000 pairs/lib, *M* = 6 bp |
| 1000G rare non-CpG germline | Byrska-Bishop et al. [20] (NYGC 30× phased) | GRCh38 chr16+20, AC = 2–5, *M* = 5 bp |
| 20-TF motif self-periodicity panel | UniBind 2021 Robust DAMO (201 BEDs; [21]) | GRCh38, dominant motif width *W*, *M* = 15 bp |
| *D. melanogaster* UV CPD & S2 MNase bridge | Morledge-Hampton et al. [30] (GSE267055, S2 dyad map) | dm6, half-int WIG (`round(x−0.5)−1`), S2 MNase shift = 0, *M* = 6 bp |
| *C. elegans* UV Damage-seq, repair & (6-4)PP | Kose et al. [31] (GSE280347), PATC scorer [33] | ce11, 10-bp BED (`start + 4`), PATC < 275 primary / < 100, *M* = 6 bp |
