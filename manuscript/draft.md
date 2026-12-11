# Map-free nucleosome rotational geometry across human somatic, germline, plasma and cross-phylum genomes

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** Nucleosomal DNA rotates its minor groove every ~10.3 bp, shaping somatic mutation, retroviral integration, ultraviolet damage and plasma DNA fragmentation. Measuring this geometry normally requires a matched nucleosome map, unavailable for liquid biopsies, the human germline and most non-model species.

**Results:** Single genomic windows cannot read rotational phase reliably because unknown phase imposes an equal-covariance squaring-loss bound, whereas autocorrelation baselines gain mainly from poly(dA:dT) drift. We introduce WEFT-Phase, a pooled estimator projecting masked 16-dinucleotide spectra onto a frozen rank-12 template learned once from mouse embryonic stem cell chemical dyads, paired with a symmetry-audited physical overlay. On frozen held-out human chromosomes, all 10 primary physical arms replicated, while the mouse template blindly predicted all 13 confirmations within 12.8° and replicated germline periodicity without a map. Paired cellular-versus-naked controls separate chromatin phasing from sequence preference for foamy virus integration and ultraviolet cyclobutane pyrimidine dimers, whereas naked (6-4) photoproducts show that unpaired overlays can mislead. Across 278 healthy plasma individuals (294 libraries) at equal event count, WEFT-Phase recovered outward-facing cleavage in every library with tighter phase and amplitude dispersion than WW/SS (phase SD 3.4° versus 5.1°; descriptive selectivity 278 versus 178 of 278). Across ~700 million years, the same template blindly predicted outward-facing ultraviolet damage in *Drosophila melanogaster* (within 8° of a withheld fly map, 95% CI −45° to +24°) and *Caenorhabditis elegans*—which lacks a base-pair chemical map—outside periodic A/T clusters, with no control arm significantly minor-groove-out under primary 6-mer matching.

**Conclusion:** Nucleosome rotational geometry can be read directly from reference sequence and pooled coordinates across clinical cohorts and distant phyla without matched maps, provided sequence controls and repeat masks exclude non-chromatin periodicity.

---

## 1. Introduction

The nucleosome core particle wraps 147 bp of duplex DNA in roughly 1.65 left-handed superhelical turns around a histone octamer, alternating the orientation of the minor and major grooves every ~10.3 bp [1]. Sequence-dependent bending favours AT-rich dinucleotides (AA, AT, TA, TT; collectively WW) where the minor groove faces inward toward the histones and GC-rich dinucleotides (CC, CG, GC, GG; collectively SS) half a turn away where the minor groove faces outward, imprinting a ~10.3-bp rotational oscillation onto nucleosome-bound DNA [2, 3]. This periodic exposure imprints opposite-phase footprints across diverse biological processes: ultraviolet photolesions and melanoma mutations concentrate where the minor groove faces outward through both lesion formation and nucleosomal repair dynamics [4–6, 19] (alongside broader impairment of nucleotide excision repair at transcription-factor-bound and nucleosome-embedded DNA [7]), whereas SBS17a/b mutations (aetiology unknown in most tumours; oxidative damage proposed, and 5-fluorouracil exposure for SBS17b) and retroviral integrations concentrate half a turn away where the minor groove faces inward and the major groove faces outward [4, 8].

Measuring rotational chromatin geometry in practice still faces three obstacles. First, standard overlay analyses depend on an external nucleosome dyad map matched to the cells under study. Base-pair-resolution chemical cleavage maps (H4S47C; [9–11]) exist for only a few cultured model lines, leaving mixed-tissue plasma cell-free DNA (cfDNA), the human germline and most metazoan species without matched reference maps. Second, physical dyad overlays are fragile: deposited coordinate tracks can carry 1-bp offsets that rotate measured phases by ~35°, intrinsic sequence motifs around enzyme cleavage or binding sites can mimic 10-bp chromatin waves unless masked, and an unpaired overlay onto a reference map cannot separate nucleosome mechanics from intrinsic naked-DNA sequence affinity. Third, it has remained uncertain whether phase-invariant spectral statistics can usefully identify individual nucleosomes from single 147-bp windows, or whether sequence-based rotational inference is fundamentally a pooled statistical regime.

Here we address these three questions within a unified spectral framework, WEFT-Phase. We first establish the single-window equal-covariance bound under unknown rotational phase, explaining why single-locus rotational callers hit a squaring-loss floor while pooled averaging succeeds. We then introduce a masked-support 16-dinucleotide generalised least-squares (GLS) estimator projected onto a frozen mouse embryonic stem cell Kirchhoff rank-12 template, alongside a symmetry-audited, expectation-normalised physical overlay and variance-stabilised cellular-versus-naked swap tests. After mapping four human biological systems across chromosome-disjoint development, validation and test sets—reporting negative results and artefacts alongside positive confirmations—we demonstrate what map-free rotational phasing uniquely enables: a donor-level population distribution across 278 healthy individuals (294 plasma cfDNA libraries) and blind cross-phylum transfer across ~700 million years to *Drosophila melanogaster* and *Caenorhabditis elegans*.

---

## 2. Results

### 2.1 Single-window rotational bounds and the map-free Kirchhoff rank-12 estimator

We first tested whether phase-invariant spectral statistics can distinguish individual nucleosome windows from composition-matched local background windows using sequence alone. Under a circularly symmetric complex Gaussian model with equal class covariance and rotational signal-to-noise parameter $\lambda$, an oracle that knows the translational dyad position achieves an area under the receiver operating characteristic curve (AUROC) of $\Phi(\sqrt{\lambda/2})$. When translational phase is unknown, any phase-invariant detector must discard phase by squaring the complex Fourier coefficient, compressing the equal-covariance mean-shift bound to $1 - \frac{1}{2}\exp(-\lambda/4)$ (Fig. 1b; Table 1). Across chromosome-block cross-validation on three high-resolution development maps—mouse embryonic stem cell chemical dyads, same-cell mouse micrococcal nuclease (MNase) dyads and yeast chemical dyads—empirical phase-known and phase-unknown accuracies track these theoretical curves closely (Fig. 1b; Table 1). Losing phase drops mouse chemical-dyad single-window AUROC from 0.696 to 0.546, and on mouse MNase dyads, where cleavage jitter lowers $\lambda$ to 0.035, phase-unknown rotational accuracy sits at 0.525 (slightly above the pure mean-shift bound because of residual covariance and poly(dA:dT) differences).

This squaring-loss bound explains a negative result. A phase-invariant cross-spectral coherence statistic did not beat a lag-autocorrelation baseline on mouse MNase dyads in a composition-adjusted model (AUROC 0.518 versus 0.527), so we did not pursue single-window detection further (Fig. 1c; Table 1). Decomposing that baseline showed that its apparent gain came largely from non-periodic poly(dA:dT) decay at short lags: a purely non-periodic slope contrast and negative lag-1 autocorrelation both outperformed it, whereas balancing lag symmetry collapsed autocorrelation accuracy to 0.506 (Fig. 1c; Table 1). Stationary dinucleotide composition and phase-marginalised first-order Markov models reached substantially higher accuracy (0.597 and 0.621 on mouse MNase; Table 1), confirming that single-locus nucleosome calling is governed by non-periodic composition and aligned Markov transitions rather than phase-invariant 10.3-bp periodicity.

Pooling $N$ genomic point events reverses this trade-off because coherent averaging aligned to a biological landmark converts weak per-locus rotational information into set-wise signal scaling with $N\lambda$ (Fig. 1a). To capture the rotational information carried by all 16 dinucleotides without a target-species nucleosome map, WEFT-Phase computes masked-support weighted GLS Fourier coefficients across ±73 bp around each event and projects them onto a frozen complex template learned once from mouse embryonic stem cell chemical dyads (16 complex weights per central exclusion mask; [10]; Fig. 1a,d–f). Because the base ending one dinucleotide must begin the next (Kirchhoff flow conservation), the 16 × 16 complex spectral covariance matrix has exact rank 12, with four eigenvalues collapsing to zero (Fig. 1d). Weighting all 16 dinucleotides with their individual complex phases across this 12-dimensional subspace (Fig. 1e) multiplies rotational Fisher information by 1.85- to 2.28-fold across central masks $M = 0$ to 15 bp for this mouse chemical-map template (Fig. 1f; corresponding gains are 1.33-fold on mouse MNase and 1.40-fold on yeast chemical dyads, so part of the larger mouse chemical-map gain may reflect H4S47C cleavage sequence preference; Table 1). Exact weighted-GLS orthogonalisation eliminates $2f_0$ mask-edge leakage, recovering injected synthetic phases to numerical precision across all tested masks (Supplementary Table S1).

Two independent lines of evidence show the practical advantage of rank-12 projection over single-channel WW/SS. In injected-signal calibration on real human development sequence (Extended Data Fig. 1; Supplementary Table S1 Part C), rank-12 nearly doubles joint detection power over WW/SS at $M = 5$ bp (0.96 versus 0.53 for a 10% signal at 100,000 events), with a consistent margin across larger masks. On the 14 human arms confirmed on the frozen held-out test chromosomes (Table 2; Fig. 1g), rank-12 delivers strictly tighter circular phase standard errors than WW/SS on all 14 arms and higher continuous 10.3-bp signal-to-noise $z$ on 13 of 14 (with a near-tie on saturated SBS17b). Because narrowband selectivity $R = \max_{\mathrm{ON}} S_1 / \max_{\mathrm{SB}} S_1$ has a noisy extreme-value denominator, threshold counts are less stable than continuous metrics; nevertheless, rank-12 clears the joint map-free criterion on all 13 non-germline physical-overlay arms plus the germline arm (versus 8 of 13 non-germline arms for WW/SS, noting that the germline arm was selected after rank-12 passed and WW/SS failed on the development set; Table 2). An unconfounded real-population comparison across 278 healthy plasma individuals below confirms the same separation.

Type-I error calibration was verified on real human development sequence in two regimes (Fig. 1h; Supplementary Table S1 Parts A–B). Across 200 disjoint pseudo-event replicates matched to local sequence context (mean 454–694 events per replicate; 240 in-window for the physical overlay), nominal $P \le 0.05$ rejection rates stayed near 5% across all configurations and fell to 1.0%–3.5% under the joint narrowband criterion. Because small systematic biases invisible at $N \approx 500$ can emerge at realistic sample sizes, an independent high-$N$ pooled check across 416,317 real-genome pseudo-events ($N = 35,774$ to $416,317$ per test) confirmed that neither masking, off-dyad selection, local control matching nor $k$-mer expectation manufactures 10.3-bp signal from random genomic sites (largest map-free $z = 1.19$, smallest $P = 0.09$; pooled physical-overlay amplitude 0.0006–0.0008; Supplementary Table S1 Part B).

Finally, auditing WW/SS palindrome symmetry before physical overlay provides an essential coordinate safeguard (Fig. 1i; Supplementary Table S1 Part D). Processed in the identical 0-based coordinate convention, unshifted mouse chemical dyads (GSE82127; 837,983 dyads) and yeast chemical dyads (GSE36063; 3,644 dyads) sit at −179.9° and −179.1°, within 1° of exact ±180° symmetry. By contrast, in our processing of the deposited human HeLa chemical-dyad bigWig tracks (GSE296340; 612,876 test-set dyads; [11]), raw 0-bp coordinates yielded +145.2°, whereas a −1-bp shift restored −179.8° (and −2 bp overshot to −144.8°; Fig. 1i). Whether arising from an export convention or cleavage-asymmetry centring, a 1-bp offset rotates every measured phase by ~35°; we therefore applied the −1-bp shift in every HeLa physical overlay and built this symmetry check into the software package.

### Table 1 | Single-window equal-covariance bounds and empirical cross-validation AUROC decomposition.

Evaluated on development-set nucleosome dyads paired 1:1 with composition-matched local off-dyad windows (5-fold chromosome-block cross-validation for mouse; 4-fold for yeast). The equal-covariance phase-unknown mean-shift bound $1 - \frac{1}{2}\exp(-\lambda_{12}/4)$ and phase-known bound $\Phi(\sqrt{\lambda_{12}/2})$ assume equal class covariance; slight non-rotational covariance and poly(dA:dT) differences allow empirical quadratic scores to exceed the pure mean-shift bound slightly. Cross-spectral and lag-autocorrelation rows report standalone single-feature WW/SS AUROCs (compared with the multi-channel composition-adjusted model in Section 2.1).

| Metric / Classifier | Mouse ESC chemical (*N* = 837,983) | Mouse ESC MNase (*N* = 388,674) | Yeast chemical (*N* = 3,644) |
| :--- | ---: | ---: | ---: |
| Single-channel WW/SS signal $\lambda_{\mathrm{WW}}$ (*M* = 0) | 0.2313 | 0.0264 | 0.6550 |
| Kirchhoff rank-12 signal $\lambda_{12}$ (*M* = 0; gain) | 0.5060 (2.19×) | 0.0352 (1.33×) | 0.9196 (1.40×) |
| Theoretical phase-unknown bound (rank-12) | 0.5594 | 0.5044 | 0.6027 |
| Theoretical phase-known bound (rank-12) | 0.6925 | 0.5528 | 0.7511 |
| Cross-spectral coherence (single-window test, not pursued) | 0.5122 | 0.5081 | 0.5206 |
| Asymmetric lag autocorrelation (baseline) | 0.5103 | 0.5205 | 0.5273 |
| Slope-balanced lag autocorrelation (no lag 5) | 0.5100 | 0.5058 | 0.5269 |
| Pure non-periodic slope $R(30) - R(5)$ | 0.5137 | 0.5371 | 0.5314 |
| Negative lag-1 poly(dA:dT) decay only | 0.5038 | 0.5655 | 0.5736 |
| Rank-12 rotational, phase unknown (empirical) | 0.5464 | 0.5247 | 0.5683 |
| Rank-12 rotational, phase known (empirical) | 0.6962 | 0.5520 | 0.7586 |
| Stationary 2-mer composition (first-order Markov) | 0.5317 | 0.5970 | 0.6276 |
| Phase-marginalised (±5 bp) first-order Markov | 0.6860 | 0.6209 | 0.8146 |
| Aligned first-order Markov (NuPoP-equivalent; [12]) | 0.8706 | 0.6767 | 0.9553 |

### 2.2 Cross-domain human rotational panorama and confirmation on frozen held-out chromosomes

To map the breadth of human rotational chromatin geometry without selective reporting, we surveyed 66 non-empty event arms across four biological systems on the development chromosomes (11 autosomes, 51.15% of autosomal bases; two phased germline singleton classes contained zero variants after filtering): 19 pan-cancer somatic mutational signatures from 3,671 open whole-genome tumours [13], 12 retroviral and transposon integration arms, 15 DNA damage, repair, double-strand break, plasma cfDNA and germline arms, and 20 transcription factor binding-site panels (Fig. 2a; Supplementary Tables S2, S4 and S5). Across all 66 arms, selective rotational signals cluster sharply into two opposite lobes around 0° (minor groove facing outward) and 180° (minor groove facing inward), whereas flat negative controls, non-rotational double-strand breaks and unbound-corrected transcription factor panels scatter near the low-selectivity centre (Fig. 2a).

Arms meeting five fixed criteria on the development set (phase, selectivity, significance, projected amplitude and amplitude stability; Methods 4.3) were evaluated on a frozen held-out validation set of six chromosomes (25.34% of autosomal sequence; Supplementary Table S3). There, 10 of 12 primary arms and 3 of 9 secondary arms replicated across all five criteria; HIV-1 integration in HEK293T cells, mononucleosomal plasma cfDNA midpoints, six weaker secondary somatic signatures and all five tested transcription factors (0 of 5) did not replicate and were not carried forward (Fig. 2d; Supplementary Table S3).

Replicated arms were then evaluated on a frozen held-out test set of five further chromosomes (23.51% of autosomal sequence), reporting outcomes in four separate categories without pooling (Fig. 2d; Table 2). Note that because chromosome splits partition the same tumours, donors and experiments across chromosomes, these held-out checks guard against analysis overfitting rather than dataset-specific artefacts; moreover, as shown in Section 2.3, naked-DNA (6-4) photoproducts can generate a physical overlay signal without histones, so only paired cellular-versus-naked contrasts establish chromatin causality, whereas unpaired arms are consistent with nucleosome rotational phasing.

1. Primary physical overlay arms: all 10 of 10 replicated every criterion, with maximum phase drift of 9.6° from the development set and test-to-development amplitude ratios of 0.81–1.12× (Fig. 2b–c; Table 2). Every primary arm also passed the blind map-free estimator using only the mouse template.
2. Secondary replicated physical overlay and structural docking arms: SBS7c passed, and cellular-minus-naked foamy virus ±36.5-bp docking excess confirmed strongly (+2.22, 95% CI +1.86 to +2.60; Table 2).
3. Separate sequence-level germline arm: rare non-CpG variants from the 1000 Genomes Project replicated minor-groove-in periodicity under the map-free rank-12 estimator, whereas their somatic HeLa dyad overlay stayed null (Table 2).
4. Initial healthy plasma cfDNA donor replication: two additional healthy Snyder et al. donors (IH01 and BH01, alongside IH02) independently replicated outward-facing 5'-end phasing (Table 2; scaled to 278 individuals / 294 libraries in Section 2.6).

Across all 13 physical-overlay confirmations on the test chromosomes, the frozen mouse embryonic stem cell template predicted human rotational phase blindly to within 0.2°–12.8° of independent human HeLa chemical dyads (median difference 4.6°; Fig. 2b; Table 2). Map-free template amplitudes and physical relative-rate amplitudes are distinct quantities on different scales and are never pooled (Fig. 2c shows physical overlay ratios only).

### Table 2 | Frozen held-out test-set outcomes across the four reporting categories.

Physical overlays use symmetry-corrected (−1 bp) human HeLa chemical dyads (GSE296340) on the five test chromosomes (chr2, chr8, chr10, chr16, chr20; 23.51% of autosomes). Map-free predictions use the frozen mouse embryonic stem cell rank-12 template with zero human nucleosome maps at each domain's fixed central exclusion mask $M$ ($M = 5$ bp for cancer and germline SNVs, $M = 6$ bp for UV CPDs and cfDNA ends, $M = 12$ bp for retroviral integrations). Map-free continuous $z$ (at $f_0 = 1/10.3\text{ bp}^{-1}$), circular phase SE, selectivity $R$ and family-wise 13-frequency ON-band permutation $P$ (1,000 draws) are shown for both rank-12 and single-channel WW/SS (continuous $z$ and phase SEs quantify precision here; bootstrap intervals for $R$ are additionally reported for the cross-phylum and multi-donor cohorts in Table 3). The four reporting categories are defined separately and not pooled.

| Category | Arm (*M*) | Face | In-window *N* | Physical φ (95% CI; *w*) | Map-free φ (rank-12) | Physical amp (*f*₀) / *R* | Map-free *z* (r12 / WW) | Map-free φ SE (r12 / WW) | Map-free *R* (r12 / WW) | Map-free *P* (r12 / WW) | Notes |
| :--- | :--- | :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Cat. 1: Primary (10/10) | SBS7a (*M* = 5) | Out | 483,604 | +1.7° (+0.3° to +3.3°; 3.0°) | +2.1° | 0.162 / 43.7 | 6.9 / 6.7 | 2.0° / 2.7° | 15.2 / 7.3 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| Cat. 1 | SBS7d (*M* = 5) | Out | 7,022 | −2.6° (−10.8° to +5.0°; 15.8°) | +9.8° | 0.216 / 25.2 | 5.1 / 3.7 | 5.1° / 9.6° | 3.2 / 1.2 | ≤ 0.001 / ≤ 0.001 | WW/SS *R* < 2 |
| Cat. 1 | SBS17a (*M* = 5) | In | 15,282 | +178.8° (+174.8° to −177.5°; 7.7°) | −179.5° | 0.378 / 36.8 | 8.0 / 7.8 | 1.1° / 1.5° | 17.1 / 3.6 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| Cat. 1 | SBS17b (*M* = 5) | In | 43,507 | +180.0° (+177.8° to −177.7°; 4.5°) | +179.8° | 0.385 / 35.9 | 8.3 / 8.4 | 0.6° / 0.7° | 17.5 / 7.2 | ≤ 0.001 / ≤ 0.001 | Unpaired |
| Cat. 1 | SBS1 (*M* = 5) | Out | 48,354 | +6.5° (−1.8° to +14.5°; 16.3°) | +1.7° | 0.086 / 13.9 | 7.8 / 3.9 | 5.2° / 11.1° | 3.0 / 1.0 | ≤ 0.001 / ≤ 0.001 | WW/SS *R* < 2 |
| Cat. 1 | PFV cells vs. naked (*M* = 12) | In | 6,497 | +179.2° (+172.5° to −174.0°; 13.5°) | +175.7° | 0.305 / 8.9 | 18.7 / 12.1 | 2.1° / 3.3° | 3.66 / 1.99 | ≤ 0.001 / ≤ 0.001 | Paired swap *P* ≤ 0.001; naked null (*R* = 0.50); WW/SS *R* < 2 |
| Cat. 1 | MLV K562 (*M* = 12) | In | 5,606 | −174.8° (+174.4° to −164.1°; 21.5°) | +179.9° | 0.216 / 11.6 | 7.8 / 5.1 | 5.3° / 7.9° | 3.2 / 1.1 | ≤ 0.001 / ≤ 0.001 | Unpaired; WW/SS *R* < 2 |
| Cat. 1 | UV CPD A375 vs. naked (*M* = 6) | Out | 214,494 | +3.1° (−1.4° to +7.8°; 9.2°) | +2.5° | 0.078 / 72.7 | 12.1 / 6.7 | 3.3° / 6.3° | 8.2 / 3.0 | ≤ 0.001 / ≤ 0.001 | Paired swap *P* ≤ 0.001; naked weak opposite phase (−176.0°, amp 0.012, *R* = 3.3) |
| Cat. 1 | UV CPD GM12878 (*M* = 6) | Out | 99,215 | −7.2° (−20.5° to +6.2°; 26.7°) | +5.6° | 0.041 / 29.4 | 9.0 / 7.1 | 4.5° / 5.7° | 8.8 / 5.1 | ≤ 0.001 / ≤ 0.001 | Unpaired cell line |
| Cat. 1 | Plasma cfDNA IH02 (*M* = 6) | Out | 48,532 | +1.2° (−8.8° to +11.7°; 20.5°) | −3.4° | 0.076 / 12.2 | 10.4 / 7.4 | 3.9° / 5.5° | 6.3 / 2.3 | ≤ 0.001 / ≤ 0.001 | Healthy donor EE86275 |
| Cat. 2: Secondary (1/1 + Pass) | SBS7c (*M* = 5) | Out | 11,664 | +11.6° (−5.1° to +30.8°; 35.9°) | +1.4° | 0.078 / 4.9 | 4.6 / 4.4 | 4.1° / 5.8° | 22.1 / 3.1 | ≤ 0.001 / ≤ 0.001 | Unpaired secondary |
| Cat. 2 | PFV ±36.5-bp docking | SHL ±3.5 | 6,497 | — | — | — | — | — | — | — | Excess +2.22 (95% CI +1.86 to +2.60; bootstrap *P* ≤ 0.001) |
| Cat. 3: Sequence-level (1/1) | 1000G rare non-CpG (*M* = 5) | In | 73,919 pairs (62,740 in-win) | *(HeLa null: amp 0.016, R = 1.21, P = 0.333)* | +167.2° | 0.016 / 1.2 | 3.6 / 1.9 | 11.9° / 25.7° | 4.28 / 1.93 | ≤ 0.001 / 0.057 | Map-free CI +143.1° to −168.3° (*w* = 48.6°); *P*\* = 10.44 bp |
| Cat. 4: Extended cfDNA (2/2) | Plasma cfDNA IH01 (*M* = 6) | Out | 46,233 | +4.7° (−1.8° to +11.5°; 13.3°) | +4.2° | 0.122 / 10.6 | 10.9 / 5.5 | 3.7° / 7.2° | 4.9 / 0.7 | ≤ 0.001 / ≤ 0.001 | Donor EE86274; WW/SS *R* < 2 |
| Cat. 4 | Plasma cfDNA BH01 (*M* = 6) | Out | 50,514 | +1.7° (−4.0° to +7.2°; 11.2°) | −3.9° | 0.134 / 21.6 | 14.6 / 9.2 | 2.7° / 4.5° | 6.9 / 2.1 | ≤ 0.001 / ≤ 0.001 | Donor EE86217 |

### 2.3 Paired cellular-versus-naked controls separate chromatin phasing from sequence preference

Because an unpaired physical overlay cannot exclude intrinsic enzyme or mutagen sequence affinity, causal chromatin attribution requires applying the same integrase or mutagen to living cells and to deproteinised naked genomic DNA (Fig. 3a). On the frozen test chromosomes, cellular prototype foamy virus (PFV) wild-type integration (GSE97973; [14]) displays a strong minor-groove-in wave (phase +179.2°, amplitude 0.305), whereas paired *in vitro* integration into naked human DNA is flat (amplitude 0.008, $R = 0.50$; Fig. 3b; Table 2). Direct 10-kb macro-block swap tests confirm cellular specificity in both the physical overlay (raw projected contrast $A_{\mathrm{rot}} = +1.70$, 95% CI +1.50 to +1.92, $P \le 0.001$) and the map-free scan (difference +0.435, $P \le 0.001$). Unpaired murine leukaemia virus (MLV) integration in K562 cells [15] shows the same minor-groove-in phase (−174.8°) without PFV's focal docking spikes (Fig. 3b; Extended Data Fig. 2e; Table 2).

Overlaying cellular PFV integrations onto symmetry-corrected human HeLa chemical dyads also recovers twin integration spikes centred at ±36.5 bp from the dyad (superhelical location SHL ±3.5; Fig. 3b). These peaks match the nucleosome-binding interface resolved by cryo-electron microscopy, where the PFV intasome engages both DNA gyres and one H2A–H2B heterodimer, lifting the DNA to integrate at SHL ±3.5 [16]. With the ±36.5-bp window fixed on the development set, cellular-minus-naked docking excess confirmed on the test set (+2.22, 95% CI +1.86 to +2.60; Fig. 3c; Supplementary Tables S3 and S4), whereas the non-retroviral mammalian DNA transposon piggyBat (GSE245531; [17]) showed no SHL ±3.5 spike on the development set (Fig. 3c; Supplementary Table S4).

Paired ultraviolet cyclobutane pyrimidine dimer (CPD) maps in human A375 cells versus naked DNA (GSE119249; [18]) exhibit the opposite rotational orientation (Fig. 3d–e). Cellular UV CPDs peak where the minor groove faces outward (+3.1°, amplitude 0.078), replicated in independent GM12878 HS-Damage-seq data (GSE98025; [19]; Table 2). Crucially, naked UV-irradiated DNA is not completely flat on the physical overlay: it carries a weak opposite-phase signal (amplitude 0.012, phase −176.0°, $R = 3.29$; Fig. 3d–e). Cellular chromatin thus amplifies CPD modulation more than sixfold while reversing its sign relative to naked DNA (paired swap $A_{\mathrm{rot}} = +0.515$, 95% CI +0.462 to +0.570, $P \le 0.001$).

A naked-DNA control on the validation set underscores why paired controls remain mandatory. Ultraviolet (6-4) photoproducts formed on deproteinised naked DNA (GSE98025) generate a substantial physical-overlay periodicity ($R = 11.25$, amplitude 0.046, phase −176.1°; Fig. 3f; Extended Data Fig. 3a; Supplementary Table S3) while remaining null in the map-free sequence estimator ($R = 0.18$) and flat in cellular (6-4) photoproducts on the development set (Supplementary Table S4). As a hypothesis, higher-order sequence-context interactions beyond 4-mers may correlate with dyad positioning on histone-free DNA. Regardless of mechanism, this control demonstrates that an unpaired physical overlay can produce strong 10.3-bp waves without chromatin; only paired cellular-versus-naked contrasts establish chromatin causality, whereas all unpaired arms are reported strictly as consistent with nucleosome rotational phasing.

### 2.4 Opposite-phase cancer mutagenesis and map-free germline replication

Folding test-set somatic mutation profiles across the 10.3-bp helical turn displays the opposite-phase geometry of human cancer mutagenesis cleanly (Fig. 4a; Table 2), and unfolded ±73-bp dyad-centred comparisons confirm peak-for-peak alignment across all 14 helical turns (Extended Data Fig. 2a–d). Ultraviolet signatures SBS7a, SBS7d and SBS7c, together with clock-like 5-methylcytosine deamination SBS1, peak on outward-facing minor grooves in phase with direct cellular UV CPDs, whereas gastric and oesophageal signatures SBS17a and SBS17b concentrate half a turn away on inward-facing minor grooves (amplitude ~0.38, phases +178.8° and +180.0° with 95% CI widths 7.7° and 4.5°; Fig. 4a; Table 2).

To test whether extended sequence motifs confound these signatures—especially CpG context in SBS1—we evaluated eight focal periodic signatures and two flat negative controls (homologous recombination deficiency SBS3 and pooled mismatch-repair deficiency) across 3-, 5- and 7-mer context conditioning and central exclusion masks $M = 5, 10$ and 15 bp on the development set (Fig. 4b; Supplementary Table S2 Part B). All eight periodic signatures retained stable rotational phase across 3-mer to 7-mer conditioning (maximum phase shift ≤ 2.2°) and stable fixed-$f_0$ relative amplitudes (0.93–1.25× between 3- and 7-mers), whereas both flat controls failed narrowband selectivity throughout (Supplementary Table S2 Part B). Notably, single-channel WW/SS missed SBS1 at $M = 5$ and 10 bp, whereas rank-12 detected SBS1 across all three mask radii (Fig. 4b).

In the human germline, Pich et al. [4] previously reported minor-groove-in mutation periodicity using nucleosome maps. On our development chromosomes, evaluating 16 allele-frequency/CpG strata under Bonferroni correction left only rare (allele count 2–5) non-CpG variants clearing both significance and selectivity, exclusively under rank-12 (Fig. 4e; Supplementary Table S4 Part C). On the frozen test chromosomes (1000 Genomes Project chr16 and chr20, 73,919 pairs; [20]), rank-12 replicated this minor-groove-in germline periodicity without any nucleosome map (phase +167.2°, 95% CI width 48.6° spanning 180°, $z = 3.55$, $R = 4.28$, $P \le 0.001$; Fig. 4d; Table 2). Overlaying the identical germline variants onto somatic HeLa chemical dyads yielded a non-significant result ($R = 1.21$, $P = 0.333$; Extended Data Fig. 2f), consistent with low statistical power rather than absence of chromatin phasing: the estimated physical modulation is 1.6% (95% CI 0.6%–2.9%) across 62,740 in-window events, where injected-signal calibration gives only ~44% joint power for a 2% signal at 50,000 events (Extended Data Fig. 1a; Supplementary Table S1 Part C). Thus, map-free rank-12 projection replicates the germline rotational periodicity of Pich et al. [4] directly from genomic sequence where this somatic dyad overlay is underpowered.

### 2.5 Negative results and motif self-periodicity

Several biological arms did not replicate, and motif self-periodicity emerged as a major practical confound. Across 20 human transcription factors from UniBind 2021 (13 pioneer factors, CTCF and 6 non-pioneers across 201 ChIP-seq datasets; [21, 22]), strong raw 10.3-bp periodicity at bound motifs—including CTCF, TP53, ESR1, YY1 and CREB1—was mirrored within 1.0°–4.1° in local empirical-PWM score-matched unbound motif occurrences and collapsed flat once unbound motif affinity was divided out (Fig. 2e; Extended Data Fig. 3d; Supplementary Table S5). After unbound correction and ±15-bp core masking, only 3 of 20 factors passed the physical bound-over-unbound criterion on the development set (SPI1, MAX and NRF1), 0 of 20 passed both map-free and physical criteria, and 0 of 5 replicated on the validation set (Supplementary Tables S3 and S5). Running cellular PFV integration through the same statistical functions as a positive control cleared both criteria easily (Fig. 2e). Because analytic single-criterion detectable amplitudes span 4.2%–18.9% across these 20 factors, we claim no universal negative boundary for pioneer factors; bulk steady-state ChIP-seq sites simply show no replicating genome-wide rotational excess once motif self-periodicity is controlled.

Other non-rotational contrasts behaved as expected mechanistically (Extended Data Fig. 3b–c; Supplementary Tables S3 and S4). Etoposide-induced topoisomerase II double-strand breaks (GSE136943; [23]) showed linker enrichment and dyad-core depletion ($R = 0.28$), mouse meiotic SPO11 breaks (GSE84689; [24]) showed only weak, irregular modulation ($R = 0.46$ map-free), and a single-sample descriptive NHF1 UV CPD time course (GSE98025) showed the small physical 10.3-bp wave damping between 0 h and 24 h while the map-free signal persisted (Extended Data Fig. 3b). On the validation set, HEK293T HIV-1 integration (GSE279615; [25]), mononucleosomal plasma cfDNA midpoints and APOBEC signatures SBS2/SBS13 did not pass replication criteria and were not evaluated on the test set (Supplementary Table S3).

### 2.6 Population-level plasma cfDNA distribution and cross-phylum map-free validation

To test WEFT-Phase in the two regimes where matched base-pair nucleosome maps are genuinely absent—clinical liquid-biopsy cohorts and evolutionarily distant genomes—we executed a single frozen evaluation using the exact mouse embryonic stem cell template without target-cohort or target-species tuning. Throughout this section, the primary endpoint is the unbiased signed 0° projected amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$, while narrowband selectivity $R$ is reported descriptively with bootstrap intervals or donor IQRs (Table 3; Fig. 5).

First, to replace per-donor replication across three Snyder et al. samples [26] with a donor-level population distribution, we streamed all 294 open-access healthy human whole-genome plasma cfDNA libraries in FinaleDB [27] across two independent cohorts—Cristiano et al. [28] and Jiang et al. [29]—over 320 Mb of uniquely mappable GRCh38 sequence, subsampling every library to exactly 50,000 paired thinned short-fragment 5' ends to remove $N$-dependent bias (zero exclusions; Table 3; Fig. 5a–b). Because 16 Cristiano libraries are technical repeats of base samples in the same cohort, deduplicating to one primary library per person yields 278 unique healthy individuals (246 Cristiano and 32 Jiang; Methods 4.6). Every individual and every library showed strong minor-groove-out cleavage, averaging $s_0 = +0.196$ across the 278 individuals against a variance-calibrated matched-50,000 human pseudo-event null near zero (+0.001 ± 0.011)—more than 17 SD above the null. Individual phases clustered tightly around 0° (circular mean +0.7°, SD 3.4°), with all 278 individuals landing within ±15° (Table 3; Supplementary Table S6 Part D). Moreover, the 16 technical repeat pairs differed with per-library SD 0.0101 (matching the 0.0112 subsampling null SD against Cristiano's total SD of 0.0136), showing that most of the library-to-library spread at 50,000 pairs is subsampling noise and that true between-individual biological SD within Cristiano is below 0.01 (≤ 5% of the mean).

Across these 278 individuals on identical subsampled events, both templates gave positive $s_0$ and phase within ±30° in every person, but Kirchhoff rank-12 delivered tighter precision on the primary continuous quantities—reducing circular phase SD from 5.1° to 3.4° and amplitude SD from 0.024 to 0.017—and cleared the descriptive $R \ge 2$ threshold in all 278 individuals (100%, versus 178 of 278 for WW/SS; 294 versus 185 across all 294 libraries; Fig. 5b; Table 3). Comparing the two cohorts also revealed an important clinical design constraint: whereas rotational phase is nearly invariant across sequencing centres (differing by 1.2°), amplitude shifts 1.18-fold between Cristiano and Jiang ($P = 4.3 \times 10^{-18}$) and correlates with fragment length after controlling for GC content and cohort (partial $r = -0.18$, $P = 0.002$), as well as with short-fragment fraction ($r = +0.54$) and weakly with library depth ($r = +0.14, P = 0.018$; Supplementary Table S6 Part D). Map-free plasma phasing is thus present in every library from both cohorts, while future cancer-versus-healthy studies require dedicated fragment-length stratification and batch control.

Second, we tested cross-phylum transfer of the frozen mouse template across ~700 million years of divergence using paired cellular-versus-naked ultraviolet CPD-seq datasets in two ecdysozoans (Methods 4.7; Table 3; Fig. 5c–f). Note that block-bootstrap CIs and swap $P$-values in both species quantify within-library sampling noise across two biological replicates per species. In *Drosophila melanogaster* S2 cells (dm6, GSE267055; [30]), used as a withheld-map bridge, the deposited No-UV control (GSM8259005) contained only a 16-row dinucleotide summary table without genomic coordinates and could not be evaluated; the fly dataset therefore tested three of three evaluable criteria plus the dyad bridge. Blind mouse-template projection of 0 h cellular CPDs minus paired naked DNA recovered clear minor-groove-out phasing in both biological replicates under 6-mer local controls (Rep 1: $s_0 = +0.175$, phase −1.9°; Rep 2: $s_0 = +0.114$, phase +3.5°; both swap $P \le 0.001$; concordant across 3-mer and 4-mer controls, with variance-calibrated matched-real-$N$ fly nulls at 6.0%–6.5%; Table 3; Supplementary Table S6 Parts A and C). Evaluated after the map-free projection in the same frozen run, the withheld *Drosophila* S2 nucleosome dyad map (428,003 valid dyads, sequence-locked at 0-bp shift with palindrome correlation 0.977) confirmed outward-facing phasing across both replicates and pooled data (−8.4° pooled, 95% CI −45.3° to +23.9°, point estimate agreeing with the blind mouse-template prediction within 7.7°; Fig. 5d; Table 3).

Finally, we applied the identical frozen mouse template to *Caenorhabditis elegans* (ce11, GSE280347; [31]), a nematode with no base-pair-resolution chemical nucleosome map (MNase maps exist) whose autosomes contain ~10-bp periodic $\text{A}_n/\text{T}_n$ clusters (PATCs; [32, 33]) capable of phasing dipyrimidine lesions without histones. In the pre-specified primary stratum strictly outside PATC ≥ 275 (6-mer local controls), paired cellular 0 h CPDs minus naked DNA passed every acceptance criterion in both biological replicates (Rep 1: $s_0 = +0.096$, phase −12.7°; Rep 2: $s_0 = +0.086$, phase −2.6°; both swap $P \le 0.001$), matching the stricter sensitivity cut outside PATC ≥ 100 (+0.104 at +5.8°; +0.087 at +13.5°), whole-genome scans and 3-/4-mer controls, with variance-calibrated matched-real-$N$ worm nulls at 3.0%–5.0% (Fig. 5e–f; Table 3; Supplementary Table S6 Parts A and C).

Reporting the full control matrix clarifies the non-chromatin background honestly (Supplementary Table S6 Part B). No control arm was significantly minor-groove-out under primary 6-mer or 4-mer matching (at 3-mer outside PATC < 100, worm naked Rep 2 reached +0.011, 95% CI +0.001 to +0.022, opposite to −0.011 in naked Rep 1), and worm controls were null at 6-mer outside PATC < 275 and < 100. Across higher-depth 3- and 4-mer contexts, however, naked DNA carried a small significant minor-groove-in signal in the fly ($s_0 = -0.021$ to $-0.027$) and in one worm replicate ($-0.025$ to $-0.039$), and inside PATC ≥ 100 at 4-mer controls both unirradiated No-UV replicates ($-0.110$ and $-0.218$) and naked Rep 1 ($-0.220$) showed strong minor-groove-in artefacts (whereas the pre-specified inside-PATC ≥ 275 6-mer stratum had only ~1,700 pairs with no significant control arm and positive cellular projection; Supplementary Table S6 Part B). Library-to-library control differences reached ~0.02–0.04 across replicates, whereas the cellular-minus-naked chromatin effect (0.06–0.18) was two to five times larger. In descriptive post-UV repair time points outside PATCs (8, 24 and 48 h), CPD phasing remained minor-groove-out in sign and phase across all replicates, and in an exploratory analysis worm (6-4) photoproducts also showed positive cells-minus-naked projection near 0° (Supplementary Table S6 Part A); because collapsing reads to unique sites reduces $s_0$ with site saturation (Methods 4.7), amplitudes are not compared across libraries of different depth.

### Table 3 | Population-level healthy plasma cfDNA (*D* = 278 unique individuals; 294 libraries) and cross-phylum map-free validation using the frozen mouse template.

All analyses use the frozen mouse embryonic stem cell rank-12 template ($M = 6$ bp, 16 complex weights) with zero target-cohort or target-species tuning. Primary endpoint is the unbiased signed 0° projected amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$; descriptive narrowband selectivity $R$ is reported with bootstrap 95% intervals (paired $R_{\mathrm{diff}}$ for cells-minus-naked contrasts; donor IQR for plasma cfDNA). Plasma rows show deduplicated unique individuals (one primary non-repeat library per person; all-294-library and 16-repeat-pair diagnostics in Supplementary Table S6 Part D). Worm primary row shows the pre-specified PATC < 275 stratum alongside the stricter PATC < 100 sensitivity cut.

| System / Cohort | Stratum / Control | Sample size (*N* or *D*) | Signed 0° amp $s_0$ (95% CI or SD) | Phase φ (95% CI or SD) | Descriptive *R* (95% CI or IQR) | Null / Bridge verification |
| :--- | :--- | ---: | :---: | :---: | :---: | :--- |
| Healthy plasma cfDNA (unique) | 100–150 bp 5' ends, equal *N* | *D* = 278 (*N* = 50k/lib) | +0.196 (+0.195 to +0.198; SD 0.017) | +0.7° (+0.3° to +1.1°; SD 3.4°) | 7.82 (IQR 6.68–9.26; 278/278 ≥ 2) | 50k null: +0.001 ± 0.011; 16 repeats SD 0.010; WW/SS SD 5.1° (178/278 ≥ 2) |
| Healthy cfDNA (Cristiano [28]) | 100–150 bp 5' ends, unique | *D* = 246 (*N* = 50k/lib) | +0.200 (+0.198 to +0.202; SD 0.014) | +0.5° (+0.1° to +0.9°; SD 3.3°) | 7.90 (IQR 6.70–9.31; 246/246 ≥ 2) | 16 extra repeat libraries (262 total); WW/SS 166/246 ≥ 2 |
| Healthy cfDNA (Jiang [29]) | 100–150 bp 5' ends, unique | *D* = 32 (*N* = 50k/lib) | +0.169 (+0.165 to +0.173; SD 0.012) | +1.7° (+0.3° to +3.1°; SD 4.1°) | 7.09 (IQR 6.50–8.63; 32/32 ≥ 2) | 1.18× cohort amp shift; WW/SS 12/32 ≥ 2 |
| *D. melanogaster* CPD 0 h Rep 1 − Naked | 6-mer paired (dm6, GSE267055) | 70,393 vs. 67,799 | +0.175 (+0.148 to +0.204) | −1.9° (−11.0° to +7.0°) | 9.17 (3.79–13.84) | 3/3 evaluable (No-UV no coords); swap *P* ≤ 0.001; 70k null 6.0%–6.5% |
| *D. melanogaster* CPD 0 h Rep 2 − Naked | 6-mer paired (dm6, GSE267055) | 71,519 vs. 67,799 | +0.114 (+0.084 to +0.139) | +3.5° (−10.8° to +18.4°) | 4.27 (1.68–6.91) | Swap *P* ≤ 0.001; fly naked alone −0.021 (−0.041 to −0.002) |
| *D. melanogaster* S2 dyad bridge | Withheld map (shift = 0, pooled) | 428,003 dyads | +0.015 (+0.005 to +0.023, phys.) | −8.4° (−45.3° to +23.9°) | 3.49 (0.53–6.91, cell) | \|Δφ point est. vs. map-free\| = 7.7° (CI −45° to +24°) |
| *C. elegans* CPD 0 h Rep 1 − Naked | Primary: outside PATC (< 275), 6-mer | 73,323 vs. 71,685 | +0.096 (+0.068 to +0.125) | −12.7° (−30.0° to +4.9°) | 3.65 (1.54–8.17) | Swap *P* ≤ 0.001; 73k null 4.0% |
| *C. elegans* CPD 0 h Rep 2 − Naked | Primary: outside PATC (< 275), 6-mer | 75,624 vs. 73,750 | +0.086 (+0.060 to +0.113) | −2.6° (−21.9° to +15.4°) | 6.75 (1.57–8.55) | Swap *P* ≤ 0.001; No-UV Rep 1/2 null at 6-mer |
| *C. elegans* CPD 0 h Rep 1 / 2 − Naked | Sensitivity: outside PATC (< 100), 6-mer | 65,464 / 67,111 | +0.104 / +0.087 | +5.8° / +13.5° | 5.45 / 4.25 | Swap *P* ≤ 0.001; 65k null 3.0%–5.0%; full controls in Supplementary Table S6 |
| *C. elegans* inside PATC (≥ 100) | Sensitivity stress: Naked / No-UV, 4-mer | 15,002–15,143 / 12,783–14,180 | −0.220, −0.052 / −0.110, −0.218 | +178.7°, +136.2° / −159.0°, −170.4° | 11.06, 0.82 / 4.38, 8.93 | PATC confound (pre-specified ≥ 275 6-mer underpowered, Supplementary Table S6) |

---

## 3. Discussion

A single frozen template of 16 complex weights per mask, learned once from mouse embryonic stem cell chemical dyads, recovers rotational chromatin phase across human somatic cancers, retroviral integrations, ultraviolet photolesions, germline variants, 278 healthy plasma cfDNA individuals (294 libraries), *Drosophila melanogaster* and *Caenorhabditis elegans* without ever consulting a target-species nucleosome map. Transfer across ~700 million years of metazoan divergence is consistent with conserved histone–DNA bending mechanics across all 16 dinucleotides rather than tissue- or species-specific chromatin states. Exploiting the full 12-dimensional Kirchhoff dinucleotide subspace nearly doubles injected-signal detection power over single-channel WW/SS, tightens phase uncertainty on all 14 human test-set arms, and narrows plasma cfDNA dispersion across 278 individuals at equal event count (circular SD 3.4° versus 5.1°; amplitude SD 0.017 versus 0.024; descriptive selectivity $R \ge 2$ in 278 versus 178 of 278, while both templates recover positive amplitude and phase within ±30° in every individual). Note that the 1.85–2.28× Fisher-information gain is specific to the mouse chemical-map template (compared with 1.33× on mouse MNase and 1.40× on yeast chemical maps) and may include a contribution from H4S47C cleavage sequence bias.

Our negative results and falsification controls define concrete guardrails for applying rotational spectral methods responsibly. First, single-window phase-unknown callers hit a strict squaring-loss bound, establishing WEFT-Phase as a pooled estimator requiring roughly 50,000–100,000 events for 10% map-free modulations (Extended Data Fig. 1; Supplementary Table S1). Second, with a DPSS taper ($NW = 1.0$) on 147 bp, the spectral main lobe spans ~9.6–11.1 bp, so narrowband selectivity $R$ cannot distinguish 10.3-bp periodicity from 10.0 or 10.8 bp; furthermore, because sign-flip $P$-values test $\mathbb{E}[\Delta Z] = 0$ and can reject broadband background at large $N$, $P$ must never be interpreted alone without narrowband selectivity or a paired control. Third, three distinct sequence traps—1-bp reference-map coordinate offsets, transcription-factor motif self-periodicity and *C. elegans* periodic A/T clusters—can each fabricate or rotate ~10-bp signals unless audited and masked. Fourth, naked-DNA (6-4) photoproducts prove that unpaired physical overlays can generate strong 10.3-bp waves without histones, making paired cellular-versus-naked controls indispensable for causal chromatin claims.

Several limitations frame next steps. Whole-147-bp unique non-repeat masking restricts inference to euchromatin (~33% of human autosomes; ~70% of *Drosophila* and *C. elegans* genomes), excluding satellite repeats and constitutive heterochromatin. Within the human benchmarks, chromosome splits share donors and experiments across splits, guarding against analysis overfitting rather than dataset-specific artefacts, and the human physical overlay relies on a single HeLa chemical map (whose phases align with mouse-template predictions and with lymphoblastoid MNase dyads on SBS17b; GSE36979, [34]). In plasma cfDNA, establishing the 278-individual healthy baseline revealed an important 1.18-fold inter-cohort amplitude shift and fragment-length dependence; evaluating whether rotational phase or amplitude separates cancer from healthy plasma—including non-cancer disease controls and 1-bp fragment-length, end-motif and genomic-bin reweighting—belongs in a dedicated, independently pre-specified clinical study. Finally, because WEFT-Phase requires only a reference genome and pooled event coordinates, it opens rotational chromatin analysis to non-model eukaryotes and archaeal or bacterial histone-like chromatin across the Tree of Life.

---

## 4. Methods

### 4.1 Chromosome splits, whole-window masking and spatial thinning

For human GRCh38 benchmarks, autosomes were partitioned along a single axis into three disjoint sets: a development set of 11 chromosomes (chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22; 51.15% of autosomal bases), a frozen held-out validation set of 6 chromosomes (chr4, chr6, chr12, chr14, chr18, chr21; 25.34%), and a frozen held-out test set of 5 chromosomes (chr2, chr8, chr10, chr16, chr20; 23.51%). Analogous disjoint chromosome splits were used for mouse mm9 and yeast sacCer3 (Supplementary Table S7). Because the same tumours, donors and experiments contribute across chromosomes, these splits protect against analysis overfitting rather than dataset-specific batch effects. For cross-phylum *Drosophila* (dm6) and *C. elegans* (ce11) validation and the multi-donor healthy plasma cfDNA study, zero parameters were tuned on the target datasets, so each dataset was evaluated in a single frozen pass without chromosome splitting.

Every base in each 147-bp analysis window $[p - 73, p + 73]$ (or 148-bp half-integer window $[p - 73, p + 74]$) was required to be an unambiguous A/C/G/T nucleotide with unique 50-mer mappability (Umap $k$50 = 1.0 for human [35]; exact genome-wide unique 50-mers for dm6 and ce11), outside RepeatMasker annotations and outside Tandem Repeats Finder intervals [36]. Whole-window validity was enforced identically on events, local controls and reference dyads (retaining 33.18% of human test autosomes, 69.91% of dm6 and 71.03% of ce11). To eliminate local clustering and spatial autocorrelation, events were thinned by deterministic random-priority greedy spacing enforcing a minimum separation of 200 bp (within each donor for somatic cohorts and plasma cfDNA, and per chromosome for pooled assays).

### 4.2 Masked-support weighted GLS and Kirchhoff rank-12 template estimation

For each thinned event $i$ at coordinate $p_i$ (or half-integer midpoint $p_i + 0.5$ for even-width target-site duplications and pyrimidine dimers) and its local control $c_i$ matched on central $k$-mer context within ±500 bp (at distance ≥ 200 bp, whole-window valid; $k = 3$ for human benchmarks and plasma cfDNA, $k = 6, 4, 3$ for cross-phylum dipyrimidines), we extract the 146 dinucleotide indicator series $x_{i,d}(t) \in \{0, 1\}$ for all 16 dinucleotides $d \in \{0, \dots, 15\}$ at $t \in \{-72.5, \dots, +72.5\}$ (or 147 steps on $\{-73, \dots, +73\}$ for half-integer centres). To suppress central sequence motifs without $2f_0$ mask-edge spectral leakage, we construct a linear complex projection matrix $\mathbf{P}(M)$ on $|t| > M$ ($M \in \{5, 6, 10, 12, 15\}$ bp) weighted by the zero-order Slepian discrete prolate spheroidal taper $w(t)$ with $NW = 1.0$ [37].

Let $\mathbf{W} = \mathrm{diag}(w_{\mathrm{norm}})$ on $|t| > M$ and let $\mathbf{Q}$ be an orthonormal basis for the weighted quadratic trend $[1, u, u^2]$ under $\mathbf{W}$. At each frequency $f$ on the 63-point grid—13 ON-band frequencies spanning $[10.0, 10.6]$ bp centred at $f_0 = 1/10.3\text{ bp}^{-1}$ and 50 sideband frequencies spanning $[7.5, 9.0] \cup [11.5, 13.5]$ bp—we project the weighted harmonic columns $\mathbf{C}(f) = [\cos(2\pi f t), \sin(2\pi f t)]$ orthogonal to $\mathbf{Q}$ via $\tilde{\mathbf{C}} = (\mathbf{I} - \mathbf{Q}\mathbf{Q}^\top)\mathbf{W}^{1/2}\mathbf{C}$ and solve the exact $2 \times 2$ normal equations:

$$
\mathbf{P}_{:, f} = \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_0 - i \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_1 .
$$

Intuitively, this single linear projection detrends slow GC curvature, tapers window edges and inverts the cosine–sine coupling induced by removing the central ±$M$ bp core. Applying $\mathbf{P}(M)$ yields complex vectors $\mathbf{Z}_i(f) \in \mathbb{C}^{16}$ and event-minus-control differences $\Delta\mathbf{Z}_i(f) = \mathbf{Z}_i(f) - \mathbf{Z}_{c_i}(f)$.

The cross-species template was learned once on mouse embryonic stem cell chemical dyads (GSE82127, mouse development chromosomes only) from mean dyad-minus-control Fourier vectors $\boldsymbol{\mu}(f_0)$ and the $16 \times 16$ Hermitian background covariance $\mathbf{\Sigma}(f_0)$. Because four single-base flow-conservation identities enforce exact rank 12 on $\mathbf{\Sigma}(f_0)$, we form its rank-12 Moore–Penrose pseudoinverse $\mathbf{\Sigma}_{12}^{+}$ from the top 12 eigenmodes and define:

$$
\mathbf{w}_{12} = \frac{\mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}}{\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}} , \qquad \lambda_{12} = \boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu} .
$$

Projecting event–control differences onto $\mathbf{w}_{12}$ gives scalar complex spectra $z_i(f) = \mathbf{w}_{12}^\dagger \Delta\mathbf{Z}_i(f)$, mean spectrum $\bar{z}(f)$, power $S_1(f) = |\bar{z}(f)|^2$, narrowband selectivity $R = \max_{\mathrm{ON}} S_1(f) / \max_{\mathrm{SB}} S_1(f)$, peak period $P^* = 1 / \arg\max_{\mathrm{ON}} S_1(f)$, predicted phase $\hat{\phi} = \arg(\bar{z}(f_0)) \in (-180^\circ, +180^\circ]$ ($0^\circ$ minor-groove-out, $\pm 180^\circ$ minor-groove-in), and unbiased signed 0° projected amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$. Note that with $NW = 1.0$ on 147 bp, the DPSS main lobe spans roughly 9.6–11.1 bp, so $R$ cannot distinguish 10.3 bp from 10.0 or 10.8 bp.

In the human discovery atlas, cluster-level Rademacher sign flips (1,000 draws; by tumour donor when ≥ 20 donors exist, and by 10-kb macro-blocks otherwise) compute both single-frequency $z$ and $P(f_0)$ at $f_0 = 1/10.3\text{ bp}^{-1}$ and family-wise error-corrected $P$ across all 13 ON-band frequencies (which can diverge from single-frequency $z$ when a spectrum peaks away from $f_0$ or rises across the band). Because cluster sign-flip $P$-values test the global null $\mathbb{E}[\Delta Z(f)] = 0$ across the 13 ON-band frequencies, broadband local background differences can reject this null at large $N$ even in flat controls; sign-flip $P$ is therefore not a standalone test of 10.3-bp periodicity and is never interpreted without narrowband selectivity $R$ or a paired cellular-versus-naked contrast. Frozen templates (16 complex weights per mask for $M \in \{5, 6, 10, 12, 15\}$ bp) are bundled with the software package.

### 4.3 Dyad symmetry audit and expectation-normalised physical overlay

Before physical overlay, WEFT-Phase evaluates the WW/SS profile across integer shifts $\delta \in \{-2, -1, 0, +1, +2\}$ bp. Because nucleosomal WW/SS is palindromic around the true dyad axis and peaks at ±5.15 bp, correctly centred dyads maximise palindrome correlation and yield a WW/SS phase near ±180°, whereas a 1-bp shift rotates phase by ~35°.

On symmetry-verified whole-window-valid dyads, each thinned event within ±73 bp of a dyad contributes to observed counts $O(d)$ and context counts $C(k)$ across all $4^k$ local $k$-mers ($k = 3$ for SNVs; $k = 4$ for dinucleotides, fragment ends and even-width TSDs; $k = 3, 5, 7$ for robustness tests). With $M(k, d)$ counting $k$-mer $k$ at dyad offset $d$ across all valid dyads and $P(d \mid k) = M(k, d) / \sum_{d'} M(k, d')$, the context-normalised relative rate is:

$$
r(d) = \frac{O(d)}{E(d)} , \qquad E(d) = \sum_k C(k)\, P(d \mid k) .
$$

Quadratic detrending of $r(d) - 1$ followed by Slepian DPSS-0 ($NW = 1.0$) harmonic projection yields complex coefficients $Z_{\mathrm{rate}}(f)$, phase $\hat{\phi}_{\mathrm{rate}} = -\arg(Z_{\mathrm{rate}}(f_0))$, narrowband selectivity $R$, excess power $\Delta_{\mathrm{nb}} = \max_{\mathrm{ON}} |Z_{\mathrm{rate}}|^2 - \max_{\mathrm{SB}} |Z_{\mathrm{rate}}|^2$, and equivalent relative cosine amplitude at $f_0$ obtained by dividing $|Z_{\mathrm{rate}}(f_0)|$ by the detrended DPSS-0 unit-cosine norm (5.7297 for $L = 146$; 5.7485 for $L = 147$). Significance uses an expectation-normalised block-displacement null: dyads in 10-kb macro-blocks are shifted randomly by $\pm[250, 500]$ bp (16 shift banks combined across 5-Mb permutation blocks over 1,000 draws), recomputing both $O_{\mathrm{perm}}$ and $E_{\mathrm{perm}}$ on every draw. Uncertainty intervals for $\Delta_{\mathrm{nb}}$, amplitude, phase and raw projected amplitude $A_{\mathrm{rot}} = \mathrm{Re}(Z_{\mathrm{rate}}(f_0)\exp(i\phi_{\mathrm{ref}}))$ come from 1,000 cluster bootstraps. Held-out replication required all five fixed criteria: phase within ±30° of development, $R \ge 2$ with lower 95% $\Delta_{\mathrm{nb}}$ CI > 0, permutation $P \le 0.05$, positive lower 95% $A_{\mathrm{rot}}$ CI, and amplitude within 0.5–2.0× of development.

### 4.4 Paired cellular-versus-naked contrasts and SHL ±3.5 docking

When paired cellular and *in vitro* naked-DNA libraries exist, cellular specificity is tested by 1,000 variance-stabilised 10-kb macro-block label-swap permutations. Each swap exchanges cellular and naked block vectors and rescales the difference spectrum by the exact variance factor $(1/N_c + 1/N_n) / (1/N'_c + 1/N'_n)$ to maintain nominal Type-I error under severe sample-size imbalance. Structural retroviral docking at SHL ±3.5 is quantified from the mean relative integration rate in $[-37.0, -36.0]$ and $[+36.0, +37.0]$ bp minus the flanking mean across $[\pm 32.0, \pm 34.5]$ and $[\pm 38.5, \pm 41.0]$ bp, with uncertainty from 1,000 macro-block bootstraps.

### 4.5 Single-window decomposition and transcription factor controls

For single-window benchmarks (Table 1; Fig. 1b–c), mouse chemical dyads (GSE82127), same-cell mouse MNase dyads and yeast chemical dyads (GSE36063) were paired 1:1 with composition-matched off-dyad windows and evaluated by chromosome-block cross-validation across phase-invariant spectral detectors, lag autocorrelations, non-periodic drift statistics, rank-12 detectors and first-order Markov models (including NuPoP-equivalent aligned models [12]). Under equal-covariance circularly symmetric complex Gaussian distributions with non-centrality $\lambda$, the phase-known bound is $\Phi(\sqrt{\lambda/2})$ and the phase-unknown bound is $1 - \frac{1}{2}\exp(-\lambda/4)$.

For the 20-factor UniBind 2021 panel (201 Robust DAMO BED files), each factor was restricted to its dominant motif width $W$, reverse-complementing minus-strand windows in map-free scans and signing dyad offsets by strand in physical overlays. Unbound controls were selected within ±2.5 kb (≥ 500 bp from any bound peak of the same factor) by minimising empirical-PWM score difference ($|\Delta\mathrm{PWM}| \le 2.0$ bits). Bound-over-unbound excess was tested by variance-stabilised 10-kb macro-block swaps.

### 4.6 Multi-donor plasma cfDNA population protocol

All 294 open-access healthy human GRCh38 whole-genome plasma cfDNA libraries from Cristiano et al. (262 libraries: 246 unique individuals plus 16 technical repeat libraries suffixed with Rep; [28]) and Jiang et al. (32 unique individuals; [29]) were streamed from FinaleDB [27] across 16 fixed 20-Mb euchromatic windows (320 Mb total; ~34% whole-147-bp valid). Short fragments (100–150 bp, MAPQ ≥ 30) were converted to strand-aware 5' ends, thinned at 200 bp, matched to local 3-mer controls within ±500 bp, and subsampled deterministically without replacement to exactly $N = 50,000$ pairs per library, removing $N$-dependent bias (amplitude still correlates with short-fragment fraction and weakly with total library depth). Each library was scored with the frozen mouse rank-12 and WW/SS templates ($M = 6$ bp). For individual-level inference ($D = 278$ unique individuals = 246 Cristiano + 32 Jiang), the existing per-library outputs were deduplicated without rerun by retaining the single primary non-repeat library per individual, while the 16 repeat pairs provided a direct technical-replicate variance estimate. Population summaries used 10,000-draw bootstraps, circular V-tests around 0° and a 200-replicate variance-calibrated matched-50,000 human pseudo-event null. Covariate associations tested median short-fragment length, short-fragment fraction (100–150 bp / 50–250 bp), mean window GC and library depth, including partial correlations adjusting for cohort and GC.

### 4.7 Cross-phylum *Drosophila* and *C. elegans* protocol

Paired cellular and naked ultraviolet CPD-seq libraries for *Drosophila melanogaster* S2 cells (dm6, GSE267055; [30]; Rep 1 pools two sequencing runs of GSM8259006) and *Caenorhabditis elegans* (ce11, GSE280347; [31]) were processed using exact genome-wide unique 50-mer, RepeatMasker and TRF whole-148-bp masks, collapsing lesion reads to unique genomic sites per library. Because collapsing reads to unique sites attenuates $s_0$ as unique-site density approaches saturation (pooling the two 0 h worm replicates reduces cell-alone $s_0$ by 16%–42%, from 0.092–0.095 at 15.5–18.9 million valid sites to 0.054 at 24.2 million sites, whereas 8–48 h libraries with 9.6–12.1 million sites yield 0.143–0.171), amplitudes are not directly comparable across libraries of different depth. Before computing any phase, sequence-only centring scanned offsets across strands: GSE267055 half-integer WIG coordinates mapped to 0-based $\mathrm{round}(x - 0.5) - 1$, and GSE280347 10-bp BED intervals mapped to start + 4 (100.0% dipyrimidine purity on both strands across all 32 deposited files, noting that deposited tracks were pre-filtered to dipyrimidines by their authors so 100% is expected at the true offset versus ≤ 69% at shifted offsets).

For *C. elegans*, per-base PATC scores were computed across ce11 using the Frøkjær-Jensen balanced PATC scorer (mode F; [33]), stratifying into outside-PATC (pre-specified primary PATC < 275 and stricter sensitivity PATC < 100 across the full 148-bp window), inside-PATC and whole-genome sets. Primary endpoints used the signed 0° projection of paired cells-minus-naked differences under 6-mer local controls (retaining 18%–26% of thinned sites; also reporting 4-mer and 3-mer controls), requiring lower 95% block-bootstrap CI > 0 and phase within ±30° of 0° in both replicates, non-positive No-UV controls (*Drosophila* GSM8259005 deposited only a 16-row summary table without genomic coordinates and was not evaluable), and variance-calibrated 200-replicate matched-real-$N$ genome-wide pseudo-event nulls ($N = 65,464$ to $75,526$; < 0.9% pool overlap). Note that these pseudo-event nulls test the block-level standard error of $s_0$ at real $N$ using a normal $z$-test (their zero mean is guaranteed by event–control exchangeability; they do not evaluate the bootstrap-CI lower bound directly, have no fail case on record, and cannot capture library-to-library variation); accordingly, block-bootstrap CIs and swap $P$-values quantify within-library sampling noise across two biological replicates per species. For the withheld *Drosophila* S2 nucleosome dyad bridge (428,003 valid dyads from [30]), sequence-only symmetry locked shift = 0 (WW/SS phase −170.4°, palindrome correlation 0.977) before evaluating the physical overlay after the map-free projection in the same frozen run.

### 4.8 Software implementation

All public datasets, accessions and coordinate conventions are listed in Supplementary Table S7. The weft-phase Python package (NumPy and SciPy core dependencies; Matplotlib optional) provides four subcommands (demo, scan, overlay and dyad check) with automatic BED/VCF/TSV detection, chromosome-prefix matching, configurable dyad coordinate shifts, paired naked-DNA swap tests and the bundled frozen mouse templates, backed by an offline unit and numerical-parity test suite.

---

## Code and data availability

The installable `weft-phase` Python package, bundled frozen mouse templates (`weft_phase/data/mouse_esc_templates_v1.json`), offline test suite (`tests/test_weft_phase_cli.py`), research scripts (`pilot/`), figure scripts (`scripts/`) and committed summary outputs (`results/`) are publicly available under the MIT licence at https://github.com/ojr-projects/weft-phase. Running `python -m unittest discover -s tests -v` executes the offline test suite without external downloads. Public dataset accessions and a neutral file-lookup key are provided in Supplementary Table S7.

*AI-assisted development and author responsibility.* Statistical prototyping, pipeline implementation, and manuscript drafting were performed with **Gemini Neon**; independent read-only code and statistical audits were performed by **Claude Fable 5.2**; and publication figures, deterministic plotting scripts, and PDF typesetting were produced with **Claude Opus 5.5**, all under the direction of **Oliver J. Rimington**, who designed the study, reviewed all analyses and code, and takes full responsibility for the content of this manuscript.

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

---

## Extended Data

*(Scientific Extended Data Figures 1–3 are embedded on full-width pages: Extended Data Fig. 1, injected-signal power calibration; Extended Data Fig. 2, frozen held-out test-set dyad-centred phase comparison stack; Extended Data Fig. 3, mechanistic controls, artefacts and negative-control dyad-curve stack.)*

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations and data-processing corrections

1. Single-window cross-spectral negative result. Phase-invariant cross-spectral coherence ($S_{\mathrm{cross}}$) was tested as a single-window nucleosome detector on mouse ESC MNase dyads against a lag-autocorrelation comparator in a multi-channel composition-adjusted model. Cross-spectral coherence scored AUROC 0.5182 versus 0.5270 for lag autocorrelation (difference −0.0088), so single-window detection was stopped and subsequent work focused on pooled estimation.
2. TA–AT channel deviation on chemical dyad maps. During initial positive-control checks on mouse and yeast H4S47C chemical dyads, the single TA–AT dinucleotide difference channel failed narrowband selectivity because of sharp cleavage-proximal spikes at ±3.5 bp, whereas the WW/SS channel and full 16-dinucleotide rank-12 projection passed cleanly.
3. Coordinate and data-processing corrections.
   - *Human HeLa chemical dyads (GSE296340):* In our processing of the deposited width-1 bigWig intervals, raw 0-based coordinates yielded WW/SS phase +145.2° on 612,876 test-set dyads, whereas shifting coordinates by −1 bp restored palindromic symmetry (−179.8°; −2 bp overshot to −144.8°). Unshifted mouse (GSE82127; −179.9°) and yeast (GSE36063; −179.1°) chemical maps served as 0-bp controls in the same coordinate system. All HeLa physical overlays use the −1-bp shift.
   - *Cross-phylum lesion centring:* Sequence-only centring before any phase computation established that *Drosophila* GSE267055 WIG tracks store 1-based half-integer dimer midpoints (mapped to 0-based $\mathrm{round}(x - 0.5) - 1$) and *C. elegans* GSE280347 BED tracks store 10-bp intervals with the dimer at start + 4 (using the interval start directly would have introduced a ~140° phase error). All 32 deposited fly and worm files show 100.0% dipyrimidine purity at these offsets on both strands (expected by construction because the authors pre-filtered files to dipyrimidines, versus ≤ 69% at shifted offsets).
   - *Software package review corrections:* Independent code review of the installable weft-phase CLI prior to release identified and fixed seven implementation defects, including even-width BED centring and variance stabilisation of imbalanced paired-swap permutations.
4. Protocol deviations in cross-phylum and plasma cfDNA evaluations.
   - *Control context width:* Cross-phylum local controls used 6-mer primary and 4-mer sensitivity matching (alongside 3-mer) rather than the originally planned 5-mer and 7-mer contexts; exact 6-mer matching within ±500 bp retains 18%–26% of thinned sites, and results agree across 3-, 4- and 6-mer controls.
   - *Worm PATC primary stratum:* The pre-specified primary worm stratum is outside PATC ≥ 275 (now leading Table 3), with PATC < 100 as the stricter sensitivity cut; both clear all criteria.
   - *Plasma window span and deduplication:* Plasma cfDNA streaming used 16 fixed 20-Mb windows (320 Mb total) rather than 200 Mb or full autosomes because the shallowest libraries would have fallen just below 50,000 matched pairs on 200 Mb (~46,000 projected). Furthermore, 16 of 262 Cristiano FinaleDB libraries are technical repeats of base samples in the cohort, so individual-level summaries were re-tabulated without rerun on the 278 unique individuals (246 Cristiano + 32 Jiang), with the 16 repeat pairs reported as technical-replicate precision.
   - *Fly controls, pooling and unique-site collapsing:* *Drosophila* No-UV (GSM8259005) deposited only a 16-row dinucleotide summary table without genomic coordinates, so the fly evaluation tests three of three evaluable criteria plus the S2 dyad bridge. Fly Rep 1 pools two sequencing runs of GSM8259006. In both fly and worm, lesion reads were collapsed to unique genomic sites, which lowers $s_0$ with site saturation (pooling the two 0 h worm replicates reduces cell-alone $s_0$ by 16%–42%) and makes amplitudes non-comparable across libraries of different depth.
5. Non-replications and narrowed interpretations.
   - *Validation-set non-replications:* HEK293T HIV-1 integration ($R = 1.52$, lower 95% $\Delta_{\mathrm{nb}}$ CI −0.090), mononucleosomal plasma cfDNA midpoints (160–175 bp; lower $\Delta_{\mathrm{nb}}$ CI −0.013), six weaker secondary somatic signatures (SBS18, SBS5, SBS40, SBS12, lung SBS4, liver SBS4), APOBEC signatures SBS2/SBS13 (indeterminate), and all five validation-tested transcription factors (0 of 5) did not replicate on the validation chromosomes and were not carried to the test set.
   - *Naked-DNA (6-4) photoproduct artefact:* Because naked-DNA UV (6-4) photoproducts generated a recurring physical-overlay periodicity ($R = 14.5$ on development, $R = 11.3$ on validation) despite null map-free signal ($R = 0.18$), all unpaired arms are interpreted strictly as consistent with nucleosome rotational phasing rather than proof of chromatin causality.
   - *Sign-flip $P$-values and selectivity $R$:* Cluster sign-flip $P$-values test $\mathbb{E}[\Delta Z] = 0$ and can reject broadband background at large $N$ in flat controls (for example, SBS3 $z = 2.02, P \le 0.001, R = 0.80$; HIV-1 HEK293T $z = 29.5, R = 1.33$). Conversely, $R = \max_{\mathrm{ON}} / \max_{\mathrm{SB}}$ has a noisy extreme-value denominator that varies across slightly different event subsets (as seen between Supplementary Table S2 Parts A and B, where 7-mer filtering removes ~6%–9% of events). Continuous metrics ($z$, signed projected amplitude $s_0$, phase SE) are therefore reported alongside $R$.
   - *Cohort and confounder caveats:* Human chromosome splits share donors and experiments across splits. In the 278-individual healthy plasma cfDNA cohort (294 libraries), rotational phase agreed within 1.2° between Cristiano et al. and Jiang et al., but amplitude shifted 1.18-fold between cohorts and correlated with fragment length (partial $r = -0.18$, $P = 0.002$), confirming that future cancer-versus-healthy studies require fragment-length stratification, end-motif and genomic-bin reweighting, and non-cancer disease controls. In *C. elegans*, periodic $\text{A}_n/\text{T}_n$ clusters (PATCs) can generate strong minor-groove-in signals on naked and unirradiated DNA (reaching $s_0 \approx -0.22$ inside PATC ≥ 100 at 4-mer controls), making paired cellular-versus-naked contrasts and PATC exclusion advisable even though whole-genome paired contrasts also pass. Cross-phylum control arms also show library-to-library variation of ~0.02–0.04 (full control matrix in Supplementary Table S6 Part B), two to five times smaller than the 0.06–0.18 cellular-minus-naked chromatin signal.

---

### Supplementary Table S1 | Null calibration, high-*N* pooled verification, injected-signal power and dyad symmetry audit.

#### Part A. Real-genome pseudo-event null calibration (200 disjoint replicates, human development set)

| Configuration | Replicates | Mean *N* / rep | Reject *P* ≤ 0.05 | Reject *P* ≤ 0.05 & *R* ≥ 2 |
| :--- | ---: | ---: | ---: | ---: |
| Map-free rank-12, off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 7.0% | 2.0% |
| Map-free WW/SS, off-dyad events, donor flips (*M* = 5 bp) | 200 | 453.8 | 3.0% | 1.0% |
| Map-free rank-12, all events, donor flips (*M* = 5 bp) | 200 | 694.1 | 5.0% | 3.0% |
| Map-free rank-12, unmasked legacy controls (*M* = 5 bp) | 200 | 453.8 | 6.5% | 2.0% |
| Map-free rank-12, 10-kb block flips (*M* = 5 bp) | 200 | 694.1 | 5.5% | 2.5% |
| Map-free rank-12, 10-kb block flips (*M* = 6 bp) | 200 | 694.1 | 6.0% | 3.5% |
| Map-free rank-12, 10-kb block flips (*M* = 12 bp) | 200 | 694.1 | 5.0% | 1.0% |
| Physical dyad overlay, expectation-normalised shift null | 200 | 240.3 (in-win) | 3.5% | 2.5% |

#### Part B. High-*N* pooled real-genome pseudo-event null check (416,317 events, pooled and in four groups)

Evaluated on real human development sequence across realistic sample sizes ($N = 35,774$ to $416,317$ per test). Pooled map-free amplitudes were 0.002–0.008 (against 0.04–0.44 in real arms), and pooled physical-overlay amplitudes were 0.0006–0.0008 at 144,189 in-window events ($P = 0.95$).

| Statistic | *N* per test | Largest *z* | Largest *R* | Smallest *P* |
| :--- | :---: | ---: | ---: | ---: |
| Map-free rank-12 (*M* = 5 bp), masked controls, all sites | 104,079–416,317 | 0.96 | 0.57 | 0.32 |
| Map-free rank-12 (*M* = 5 bp), masked controls, off-dyad | 67,893–272,128 | 0.87 | 0.52 | 0.57 |
| Map-free rank-12 (*M* = 5 bp), unmasked controls, off-dyad | 67,893–272,128 | 1.07 | 0.68 | 0.50 |
| Map-free WW/SS (*M* = 5 bp); rank-12 (*M* = 6, 12 bp) | 35,917–416,317 | 1.19 | 1.29 | 0.16 |
| Physical overlay, 4-mer expectation | 35,774–144,189 | — | 3.45 | 0.09 |
| Physical overlay, 3-mer expectation | 35,832–144,189 | — | 0.34 | 0.66 |

#### Part C. Injected 10.3-bp signal joint-criterion power calibration (human development set)

Joint detection power ($P \le 0.05$, $R \ge 2$ and correct rotational sign; physical overlay additionally requiring positive lower 95% $\Delta_{\mathrm{nb}}$ CI) across injected modulation amplitudes and sample sizes (Extended Data Fig. 1).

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

#### Part D. Synthetic phase/mask oracles and cross-species dyad symmetry audit

Synthetic phase/mask oracles recovered injected phases to numerical precision across $M \in \{0, 5, 10, 12, 15\}$ bp with zero $2f_0$ leakage. Dyad WW/SS palindrome symmetry audit across four species in the identical 0-based coordinate convention:

| Dyad map | Shift applied | Valid dyads | WW/SS phase φ | Symmetry note |
| :--- | :---: | ---: | ---: | :--- |
| Mouse ESC chemical (GSE82127) | 0 bp (unshifted) | 837,983 | −179.9° | Palindromic control (±180°) |
| Yeast chemical (GSE36063) | 0 bp (unshifted) | 3,644 | −179.1° | Palindromic control (±180°) |
| *Drosophila* S2 MNase/dyad map | 0 bp (unshifted) | 428,003 | −170.4° | Palindrome *r* = 0.977 (locked shift = 0) |
| Human HeLa chemical (GSE296340, test) | 0 bp (raw bigWig) | 612,876 | +145.2° | ~35° (+1 bp) offset |
| Human HeLa chemical (GSE296340, test) | −1 bp (adopted) | 612,876 | −179.8° | Restores ±180° symmetry |
| Human HeLa chemical (GSE296340, test) | −2 bp (check) | 612,876 | −144.8° | Overshoots by ~35° |

---

### Supplementary Table S2 | Development-set pan-cancer atlas of 19 signatures, with 3/5/7-mer and central-mask robustness.

#### Part A. All 19 pan-cancer somatic mutational signatures on the development set (primary mask *M* = 5 bp, rank-12 channel)

| Signature | Map-free *z* | Map-free *R* | Map-free *P* (1,000 draws) | Map-free φ | Physical *N* (in-window) | Physical amp (*f*₀) | Physical *R* | Physical *P* (1,000 draws) | Physical φ | Disposition |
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
| SBS9 | 2.42 | 3.17 | ≤ 0.001 | +177.9° | 5,824 | 0.0443 | 1.80 | 0.304 | −113.8° | Weak physical (*R* < 2) |
| SBS5 | 5.34 | 5.80 | ≤ 0.001 | +173.8° | 308,779 | 0.0191 | 5.15 | ≤ 0.001 | −177.1° | Secondary → Not replicated |
| SBS40 | 5.86 | 4.24 | ≤ 0.001 | −172.8° | 112,333 | 0.0216 | 2.07 | ≤ 0.001 | +173.9° | Secondary → Not replicated |
| SBS3 | 2.02 | 0.80 | ≤ 0.001 | +151.5° | 59,945 | 0.0073 | 0.64 | 0.133 | +155.5° | Flat control (broadband *P*, *R* < 2) |
| SBS12 | 4.60 | 27.65 | ≤ 0.001 | +174.9° | 4,156 | 0.0986 | 7.33 | 0.002 | +173.3° | Secondary → Not replicated |
| MMR-deficient pool | 2.35 | 0.85 | 0.005 | +176.9° | 36,005 | 0.0131 | 0.98 | 0.417 | −164.1° | Flat control (broadband *P*, *R* < 2) |

#### Part B. Higher-order 3/5/7-mer conditioning and *M* = 5, 10, 15 bp central-mask stress test (development set)

Counts are ~6%–9% smaller than in Part A because 7-mer conditioning requires unambiguous flanking bases across the 7-mer window and independent local control redraws; because $R = \max_{\mathrm{ON}} / \max_{\mathrm{SB}}$ divides by the extreme-value sideband maximum, $R$ fluctuates more across this subset than continuous $z$ (for example, lung SBS4 $z = 2.57$ versus $2.83$ while $R = 3.65$ versus $1.26$).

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

### Supplementary Table S3 | Frozen held-out validation-set replication and negative-control matrix.

Evaluated on the six validation chromosomes (chr4, chr6, chr12, chr14, chr18, chr21; 25.34% of human autosomes) using the frozen development-set estimator.

| Group | Arm | In-window *N* | Physical φ | \|Δφ vs. dev.\| | Physical amp (*f*₀) | Amp ratio | Physical *R* | $\Delta_{\mathrm{nb}}$ lo95 | *P* (1,000 draws) | Outcome |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| Primary (10/12) | SBS7a | 483,874 | +1.0° | 2.2° | 0.1554 | 0.93× | 34.59 | +0.927 | ≤ 0.001 | Pass → Carried |
| Primary | SBS7d | 7,245 | −0.9° | 2.1° | 0.2058 | 0.97× | 26.86 | +0.927 | ≤ 0.001 | Pass → Carried |
| Primary | SBS17a | 13,305 | +177.6° | 6.8° | 0.3330 | 0.93× | 13.55 | +2.843 | ≤ 0.001 | Pass → Carried |
| Primary | SBS17b | 40,081 | +179.2° | 0.5° | 0.3472 | 0.94× | 50.07 | +3.384 | ≤ 0.001 | Pass → Carried |
| Primary | SBS1 | 39,374 | −2.0° | 12.6° | 0.0669 | 0.87× | 6.53 | +0.095 | ≤ 0.001 | Pass → Carried |
| Primary | PFV (cells vs. naked) | 7,254 | +174.8° | 8.7° | 0.2313 | 0.83× | 8.91 | +1.030 | ≤ 0.001 | Pass → Carried |
| Primary | MLV (K562) | 6,018 | +179.5° | 3.9° | 0.2593 | 1.02× | 31.41 | +1.546 | ≤ 0.001 | Pass → Carried |
| Primary | HIV-1 (HEK293T WT) | 17,169 | +162.8° | 3.0° | 0.1008 | 0.66× | 1.52 | −0.090 | ≤ 0.001 | Fail (*R* < 2) → Not carried |
| Primary | UV CPD (A375 vs. naked) | 198,934 | +0.3° | 2.4° | 0.0676 | 0.90× | 52.98 | +0.127 | ≤ 0.001 | Pass → Carried |
| Primary | UV CPD (GM12878) | 111,156 | −6.8° | 1.2° | 0.0491 | 0.97× | 15.48 | +0.050 | ≤ 0.001 | Pass → Carried |
| Primary | Plasma cfDNA 5' ends (IH02) | 62,200 | −7.9° | 13.3° | 0.0888 | 0.96× | 14.79 | +0.211 | ≤ 0.001 | Pass → Carried |
| Primary | Plasma cfDNA midpoints (160–175 bp) | 51,211 | −169.6° | 6.7° | 0.0322 | 0.85× | 2.68 | −0.013 | 0.006 | Fail (lo95 < 0) → Not carried |
| Secondary (3/9) | SBS7c | 13,092 | −7.0° | 14.5° | 0.0910 | 0.99× | 17.08 | +0.155 | ≤ 0.001 | Pass → Carried |
| Secondary | SBS18 | 8,127 | +177.7° | 5.0° | 0.0581 | 0.72× | 1.74 | −0.132 | 0.035 | Fail → Not carried |
| Secondary | SBS5 | 162,484 | +171.0° | 12.0° | 0.0184 | 0.96× | 2.02 | −0.005 | ≤ 0.001 | Fail → Not carried |
| Secondary | SBS4 (Lung non-PCAWG) | 19,043 | +21.3° | 15.1° | 0.0326 | 0.78× | 1.08 | −0.073 | 0.065 | Fail → Not carried |
| Secondary | SBS40 | 58,904 | −168.4° | 17.7° | 0.0184 | 0.85× | 2.68 | −0.018 | 0.011 | Fail → Not carried |
| Secondary | SBS12 | 2,423 | −171.1° | 15.6° | 0.1666 | 1.69× | 7.18 | −0.017 | ≤ 0.001 | Fail → Not carried |
| Secondary | SBS4 (Liver ICGC) | 1,516 | −40.1° | 26.6° | 0.1014 | 0.99× | 3.48 | −0.505 | 0.128 | Fail → Not carried |
| Secondary | 1000G rare non-CpG (map-free) | 75,861 pairs | +177.3° | 16.4° | *(z = 3.43)* | — | 3.47 | — | ≤ 0.001 | Pass → Carried (sequence-level) |
| Secondary | PFV ±36.5-bp docking (cells − naked) | 7,254 | — | — | +2.094 excess | — | — | — | ≤ 0.001 | Pass → Carried |
| Descriptive | HIV-1 pooled HeLa (2 WT + 6 SON/SRRM2 KD) | 341 | −117.3° | 20.4° | 0.1203 | 0.58× | 0.65 | −3.011 | 0.683 | Underpowered |
| Negative control | APOBEC SBS2 / SBS13 | 18,978 / 19,536 | +158.1° / −156.3° | — | — | — | 1.59 / 0.64 | — | 0.034 / 0.246 | Indeterminate |
| Negative control | 5 transcription factors (NRF1, MAX, SPI1, SOX2, FOXA1) | 1,369–19,990 | — | 16.7°–48.0° | 0.012–0.062 | — | 0.09–1.23 | — | 0.050–0.973 | 0/5 replicate |
| Negative control | Naked UV (6-4)PP (GSE98025) | 237,593 | −176.1° | — | 0.0457 | — | 11.25 | — | ≤ 0.001 | Physical-only artefact recurs (map-free *R* = 0.18) |

---

### Supplementary Table S4 | Development-set integration, DNA damage, cfDNA and germline catalogue, with the germline Bonferroni grid.

#### Part A. Retroviral and DNA transposon integration arms (development set, *M* = 12 bp, rank-12 channel)

| Arm | Thinned *N* | Map-free *z* | Map-free *R* | Map-free φ | Physical *N* | Physical amp (*f*₀) | Physical *R* | Physical *P* | Physical φ | SHL ±3.5 excess |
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

#### Part B. DNA damage, repair, double-strand breaks, plasma cfDNA and germline arms (development set, *M* = 6 bp for UV/DSB/cfDNA and *M* = 5 bp for germline, rank-12 channel)

| Arm | Thinned *N* | Map-free *z* | Map-free *R* | Map-free φ | Physical *N* | Physical amp (*f*₀) | Physical *R* | Physical *P* | Physical φ |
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
| Rare AC=2–5 non-CpG | 5 bp | rank-12 | 4.88 | 9.63 | ≤ 0.001 | 0.0160 | −166.3° | Yes |
| Rare AC=2–5 non-CpG | 10 bp | WW/SS | 1.80 | 0.98 | 0.0789 | 1.0000 | −156.9° | No |
| Rare AC=2–5 non-CpG | 10 bp | rank-12 | 4.18 | 4.34 | ≤ 0.001 | 0.0160 | −168.4° | Yes |
| Common AF ≥ 5% CpG | 5 bp | WW/SS | 1.37 | 1.84 | 0.2627 | 1.0000 | −58.0° | No |
| Common AF ≥ 5% CpG | 5 bp | rank-12 | 1.92 | 1.13 | 0.0490 | 0.7832 | −29.1° | No |
| Common AF ≥ 5% CpG | 10 bp | WW/SS | 0.55 | 0.71 | 0.7702 | 1.0000 | −78.0° | No |
| Common AF ≥ 5% CpG | 10 bp | rank-12 | 2.05 | 1.78 | 0.0380 | 0.6074 | −52.5° | No |
| Common AF ≥ 5% non-CpG | 5 bp | WW/SS | 0.42 | 0.17 | 0.8521 | 1.0000 | +153.3° | No |
| Common AF ≥ 5% non-CpG | 5 bp | rank-12 | 2.71 | 1.66 | ≤ 0.001 | 0.0160 | −156.5° | No (*R* < 2) |
| Common AF ≥ 5% non-CpG | 10 bp | WW/SS | 1.21 | 0.38 | 0.3756 | 1.0000 | +157.8° | No |
| Common AF ≥ 5% non-CpG | 10 bp | rank-12 | 2.92 | 1.51 | ≤ 0.001 | 0.0160 | −164.3° | No (*R* < 2) |

---

### Supplementary Table S5 | Development-set 20-TF pioneer versus non-pioneer atlas, with the PFV positive control.

Evaluated across 201 UniBind Robust DAMO BED files (analytic $P$-criterion-only 80%-power detectable relative amplitude in parentheses). Exactly 3 of 20 TFs pass the physical bound-over-unbound criterion (SPI1, MAX, NRF1; 1/13 pioneers versus 2/6 non-pioneers); 0 of 20 pass both map-free and physical criteria; 0 of 5 replicated on the validation set. No universal negative boundary is claimed.

| Factor | Role | Width | Bound *N* | Unbound *N* | Map-free *M* = 15 rank-12 (*z*, *R*, *P*, $P(f_0)$, *P*\*) | Physical B/U *N* | Physical amp (*f*₀; MDE₈₀ *P*-only) | Physical B/U *R* | Physical *P* | Physical φ | Passes physical |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :---: | ---: | :---: | ---: | :---: |
| FOXA1 | Pioneer | 12 | 102,517 | 65,261 | *z* = 2.1, *R* = 3.98, ≤ 0.001, 0.012, 10.00 bp | 36,398 | 5.0% (4.4%) | 1.22 | 0.002 | −152.4° | No |
| FOXA2 | Pioneer | 11 | 107,675 | 70,830 | *z* = 0.9, *R* = 1.14, ≤ 0.001, 0.421, 10.00 bp | 38,979 | 3.5% (4.2%) | 1.26 | 0.017 | −165.5° | No |
| GATA3 | Pioneer | 8 | 56,780 | 44,976 | *z* = 1.1, *R* = 1.05, 0.063, 0.281, 10.60 bp | 21,088 | 3.0% (5.5%) | 0.81 | 0.163 | −144.6° | No |
| ESR1 | Pioneer | 17 | 51,960 | 34,059 | *z* = 0.3, *R* = 0.15, 0.689, 0.928, 10.60 bp | 21,002 | 2.4% (5.9%) | 0.38 | 0.482 | −175.9° | No |
| SPI1 | Pioneer | 20 | 80,415 | 38,240 | *z* = 0.5, *R* = 1.16, ≤ 0.001, 0.783, 10.60 bp | 30,536 | 5.4% (5.2%) | 2.10 | 0.005 | −75.4° | Yes |
| NR3C1 | Pioneer | 17 | 39,811 | 30,635 | *z* = 1.0, *R* = 1.09, 0.262, 0.393, 10.00 bp | 15,047 | 6.0% (6.4%) | 0.85 | 0.005 | +78.7° | No |
| CEBPA | Pioneer | 12 | 37,651 | 21,840 | *z* = 1.5, *R* = 0.72, 0.243, 0.115, 10.14 bp | 13,729 | 4.2% (7.4%) | 0.91 | 0.117 | +164.4° | No |
| CEBPB | Pioneer | 10 | 60,131 | 31,318 | *z* = 0.6, *R* = 0.59, 0.288, 0.680, 10.00 bp | 21,516 | 4.9% (6.2%) | 1.01 | 0.046 | −10.0° | No |
| POU5F1 | Pioneer | 11 | 21,250 | 16,021 | *z* = 0.2, *R* = 0.22, 0.416, 0.956, 10.60 bp | 8,285 | 5.0% (9.1%) | 0.27 | 0.278 | +126.4° | No |
| SOX2 | Pioneer | 11 | 48,918 | 38,948 | *z* = 0.7, *R* = 1.32, ≤ 0.001, 0.589, 10.60 bp | 17,773 | 6.4% (5.7%) | 1.96 | 0.005 | −74.7° | No (*R* = 1.96) |
| KLF4 | Pioneer | 12 | 23,546 | 14,790 | *z* = 0.4, *R* = 0.14, 0.953, 0.836, 10.60 bp | 9,113 | 7.0% (9.0%) | 0.77 | 0.017 | −111.4° | No |
| TP53 | Pioneer | 18 | 25,175 | 18,053 | *z* = 0.2, *R* = 0.48, 0.485, 0.949, 10.00 bp | 9,554 | 3.5% (8.3%) | 0.49 | 0.566 | +171.6° | No |
| ASCL1 | Pioneer | 10 | 30,383 | 19,994 | *z* = 0.9, *R* = 1.53, 0.146, 0.413, 10.60 bp | 11,742 | 5.0% (7.9%) | 0.93 | 0.102 | −61.4° | No |
| CTCF | Organiser | 19 | 71,008 | 38,581 | *z* = 2.2, *R* = 0.61, ≤ 0.001, 0.012, 10.00 bp | 27,104 | 3.0% (5.6%) | 0.25 | 0.138 | +146.3° | No |
| MAX | Non-pioneer | 10 | 63,472 | 40,943 | *z* = 1.3, *R* = 0.75, 0.370, 0.191, 10.29 bp | 24,341 | 5.9% (5.5%) | 2.26 | 0.004 | −59.8° | Yes |
| YY1 | Non-pioneer | 12 | 39,754 | 27,026 | *z* = 0.6, *R* = 0.11, 0.748, 0.673, 10.60 bp | 13,290 | 1.0% (6.9%) | 0.13 | 0.813 | −131.9° | No |
| MYC | Non-pioneer | 12 | 51,989 | 38,760 | *z* = 0.7, *R* = 0.20, 0.724, 0.624, 10.00 bp | 18,420 | 5.4% (5.7%) | 1.20 | 0.011 | +17.2° | No |
| CREB1 | Non-pioneer | 13 | 31,303 | 23,636 | *z* = 1.4, *R* = 0.61, 0.129, 0.125, 10.60 bp | 10,951 | 4.5% (7.4%) | 1.75 | 0.226 | −0.0° | No |
| SP1 | Non-pioneer | 15 | 35,939 | 24,163 | *z* = 0.2, *R* = 0.76, 0.493, 0.964, 10.60 bp | 13,094 | 3.1% (7.0%) | 0.21 | 0.310 | +40.0° | No |
| NRF1 | Non-pioneer | 11 | 12,180 | 3,411 | *z* = 0.6, *R* = 0.16, 0.844, 0.687, 10.00 bp | 3,792 | 16.3% (18.9%) | 2.91 | 0.031 | +120.1° | Yes |
| PFV WT (positive control) | Pos. control | 2 (TSD) | 33,705 | 33,573 | *z* = 22.6, *R* = 3.62, ≤ 0.001, ≤ 0.001, 10.39 bp | 12,131 | 19.1% (6.4%) | 3.27 | ≤ 0.001 | −174.7° | Yes |

---

### Supplementary Table S6 | Cross-phylum (*Drosophila* and *C. elegans*) sensitivity strata, full control matrix, repair series, exploratory (6-4)PP and 278-individual (294-library) plasma cfDNA diagnostics.

#### Part A. *Drosophila melanogaster* (dm6, GSE267055) and *Caenorhabditis elegans* (ce11, GSE280347) primary, sensitivity, repair and exploratory contrasts (frozen mouse template, *M* = 6 bp)

Swap $P$-values are two-sided 10-kb macro-block label-swap permutations (1,000 draws) except the S2 physical bridge row, which is one-sided (> 0). Because lesion reads are collapsed to unique sites, $s_0$ decreases with site saturation (pooling the two 0 h worm replicates reduces cell-alone $s_0$ by 16%–42%); 8–48 h repair and (6-4)PP amplitudes are therefore not directly comparable in magnitude to 0 h CPDs. Sample counts show paired cells versus naked (c/n) on single-replicate rows and Rep 1 / Rep 2 cellular counts (R1/R2) on summary rows.

| Species / Stratum | Context | Contrast | *N* (paired) | Signed 0° amp $s_0$ (95% CI) | Phase φ (95% CI) | Swap *P* |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| *D. melanogaster* (dm6) | 6-mer | 0 h Rep 1 − Naked | 70,393 / 67,799 (c/n) | +0.175 (+0.148 to +0.204) | −1.9° (−11.0° to +7.0°) | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 6-mer | 0 h Rep 2 − Naked | 71,519 / 67,799 (c/n) | +0.114 (+0.084 to +0.139) | +3.5° (−10.8° to +18.4°) | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 317,492 / 318,201 (R1/R2) | +0.175 / +0.119 | −1.5° / −0.4° | ≤ 0.001 (2-sided) |
| *D. melanogaster* (dm6) | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 367,562 / 366,994 (R1/R2) | +0.172 / +0.124 | +1.9° / +6.7° | ≤ 0.001 (2-sided) |
| *D. melanogaster* S2 bridge | 4-mer | Rep 1 / Rep 2 / Pooled − Naked | 233k–238k in-win | +0.016 / +0.017 / +0.015 | −19.1° / −11.5° / −8.4° | ≤ 0.001 (1-sided) |
| *C. elegans* outside PATC (< 275, primary) | 6-mer | 0 h Rep 1 − Naked 1 | 73,323 / 71,685 (c/n) | +0.096 (+0.068 to +0.125) | −12.7° (−30.0° to +4.9°) | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 275, primary) | 6-mer | 0 h Rep 2 − Naked 2 | 75,624 / 73,750 (c/n) | +0.086 (+0.060 to +0.113) | −2.6° (−21.9° to +15.4°) | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 275) | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 247,708 / 248,730 (R1/R2) | +0.096 / +0.086 | −0.6° / +3.7° | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 275) | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 285,160 / 284,767 (R1/R2) | +0.109 / +0.074 | −0.7° / +1.2° | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 100) | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 65,464 / 67,111 (R1/R2) | +0.104 / +0.087 | +5.8° / +13.5° | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 100) | 4-mer | 0 h Rep 1 / Rep 2 − Naked | 232,537 / 232,626 (R1/R2) | +0.087 / +0.070 | +1.1° / −4.5° | ≤ 0.001 (2-sided) |
| *C. elegans* outside PATC (< 100) | 3-mer | 0 h Rep 1 / Rep 2 − Naked | 269,337 / 268,746 (R1/R2) | +0.084 / +0.063 | +5.8° / −6.0° | ≤ 0.001 (2-sided) |
| *C. elegans* whole genome | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 75,526 / 78,546 (R1/R2) | +0.140 / +0.124 | −2.7° / −1.5° | ≤ 0.001 (2-sided) |
| *C. elegans* inside PATC (≥ 275) | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 1,721 / 1,724 (R1/R2) | +0.110 / +0.234 (CIs span 0) | +7.5° / −31.7° | 0.487 / 0.162 |
| *C. elegans* descriptive repair (8 h, < 100) | 6-mer | 8 h Rep 1 / Rep 2 − Naked | 68,153 / 68,856 (R1/R2) | +0.173 / +0.145 (lower depth) | +5.4° / −2.1° | ≤ 0.001 (2-sided) |
| *C. elegans* descriptive repair (24 h, < 100) | 6-mer | 24 h Rep 1 / Rep 2 − Naked | 68,503 / 68,541 (R1/R2) | +0.155 / +0.148 (lower depth) | −3.1° / +11.8° | ≤ 0.001 (2-sided) |
| *C. elegans* descriptive repair (48 h, < 100) | 6-mer | 48 h Rep 1 / Rep 2 − Naked | 68,464 / 67,629 (R1/R2) | +0.183 / +0.140 (lower depth) | +3.2° / +8.3° | ≤ 0.001 (2-sided) |
| *C. elegans* exploratory (6-4)PP (< 100) | 6-mer | 0 h Rep 1 / Rep 2 − Naked | 62,409 / 56,598 (R1/R2) | +0.125 / +0.131 | +0.8° / +0.4° | ≤ 0.001 (2-sided) |

#### Part B. Complete cross-phylum naked-DNA and No-UV control matrix (single-arm $s_0$, No-UV − Naked contrasts, and approximate Naked Rep 1 − Rep 2)

Every naked-DNA and No-UV replicate is reported across all strata and control contexts (rank-12, $M = 6$ bp). No control arm is significantly minor-groove-out ($s_0 > 0$) under primary 6-mer or 4-mer matching (at 3-mer outside PATC < 100, Naked Rep 2 reaches +0.011, 95% CI +0.001 to +0.022, opposite to −0.011 in Naked Rep 1). Naked Rep 1 − Naked Rep 2 uses an independent-arm SE approximation computed directly from the single-arm bootstrap intervals (not a paired block swap).

| Species / Stratum | Context | Naked Rep 1 / Rep 2 alone ($s_0$) | No-UV Rep 1 / Rep 2 alone ($s_0$) | No-UV − Naked Rep 1 / Rep 2 ($s_0$; 2-sided *P*) | Approx. Nak 1 − Nak 2 (diff; *z*) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *D. melanogaster* (dm6) | 6-mer | −0.021 (−0.041 to −0.002) | Not evaluable (no coords) | Not evaluable | — |
| *D. melanogaster* (dm6) | 4-mer | −0.027 (−0.036 to −0.018) | Not evaluable | Not evaluable | — |
| *D. melanogaster* (dm6) | 3-mer | −0.023 (−0.032 to −0.015) | Not evaluable | Not evaluable | — |
| *C. elegans* outside PATC (< 275) | 6-mer | −0.013 / +0.015 (CIs span 0) | −0.008 / −0.010 (CIs span 0) | +0.005 (0.730) / −0.024 (0.125) | −0.027 (*z* = −1.84) |
| *C. elegans* outside PATC (< 275) | 4-mer | −0.025* / −0.005 | −0.004 / −0.020* | +0.021 (0.012) / −0.016 (0.062) | −0.020 (*z* = −2.36) |
| *C. elegans* outside PATC (< 275) | 3-mer | −0.037* / +0.004 | −0.005 / −0.016* | +0.032 (0.001) / −0.020 (0.011) | −0.041 (*z* = −5.05) |
| *C. elegans* outside PATC (< 100) | 6-mer | −0.012 / +0.009 (CIs span 0) | −0.019 / +0.004 (CIs span 0) | −0.006 (0.703) / −0.005 (0.772) | −0.021 (*z* = −1.38) |
| *C. elegans* outside PATC (< 100) | 4-mer | −0.006 / +0.007 (CIs span 0) | +0.010 / +0.003 (CIs span 0) | +0.016 (0.047) / −0.005 (0.547) | −0.013 (*z* = −1.59) |
| *C. elegans* outside PATC (< 100) | 3-mer | −0.011* / +0.011* | −0.002 / +0.002 (CIs span 0) | +0.009 (0.243) / −0.009 (0.243) | −0.022 (*z* = −2.92) |
| *C. elegans* whole genome | 6-mer | −0.039* / −0.007 | −0.005 / −0.013 (CIs span 0) | +0.034 (0.028) / −0.007 (0.672) | −0.032 (*z* = −2.13) |
| *C. elegans* whole genome | 4-mer | −0.033* / −0.002 | −0.006 / −0.018* | +0.027 (0.002) / −0.016 (0.064) | −0.030 (*z* = −3.51) |
| *C. elegans* whole genome | 3-mer | −0.032* / −0.002 | −0.008 / −0.018* | +0.024 (0.002) / −0.016 (0.045) | −0.030 (*z* = −3.94) |
| *C. elegans* inside PATC (≥ 100) | 6-mer | −0.134* / +0.055 | −0.059 / −0.125* | +0.075 (0.334) / −0.180 (0.020) | −0.189 (*z* = −2.58) |
| *C. elegans* inside PATC (≥ 100) | 4-mer | −0.220* / −0.052 | −0.110* / −0.218* | +0.109 (0.031) / −0.166 (0.003) | −0.167 (*z* = −3.24) |
| *C. elegans* inside PATC (≥ 275) | 6-mer | +0.034 / −0.011 (CIs span 0) | −0.003 / −0.235 (CIs span 0) | −0.037 (0.806) / −0.224 (0.202) | +0.045 (*z* = +0.28) |
| *C. elegans* inside PATC (≥ 275) | 4-mer | −0.203* / −0.163* | −0.162 / −0.513* | +0.041 (0.771) / −0.350 (0.003) | −0.040 (*z* = −0.35) |

*Asterisk denotes a single-arm 95% block-bootstrap CI excluding zero.*

#### Part C. Matched-real-*N* cross-phylum variance-calibrated pseudo-event nulls (200 replicates each, 6-mer matched)

| Genome / Stratum | Matchable pool | Pool overlap | *N* / replicate | 1-arm mean $s_0$ | 1-arm reject (2-sided) | 2-arm diff reject (2-sided) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *D. melanogaster* (dm6) | 8,274,017 | 0.85% | 70,393 | +0.0010 | 6.0% | 6.5% |
| *C. elegans* outside PATC (< 275) | 9,884,703 | 0.74% | 73,323 | +0.0001 | 4.0% | 4.0% |
| *C. elegans* outside PATC (< 100) | 8,639,736 | 0.76% | 65,464 | −0.0002 | 5.0% | 3.0% |
| *C. elegans* whole genome | 10,279,773 | 0.73% | 75,526 | +0.0004 | 4.0% | 5.0% |

#### Part D. Healthy plasma cfDNA population diagnostics (*D* = 278 unique individuals; 294 total libraries; equal *N* = 50,000 paired 5' ends/library)

Primary rows deduplicate the 16 Cristiano technical repeat libraries by retaining the primary non-repeat library per individual (zero rerun); all-294-library totals and the 16 technical repeat pairs are shown alongside. Both rank-12 and WW/SS yield positive $s_0$ and phase within ±30° in every individual and library.

| Cohort / Template | Unit (*D* or *L*) | Mean $s_0$ (SD) | Range $s_0$ (p05–p95) | Circular mean φ (SD) | Descriptive *R* ≥ 2 (median *R*) | Covariate & technical diagnostics (rank-12 $s_0$) |
| :--- | ---: | :---: | :---: | :---: | :---: | :--- |
| Unique individuals, rank-12 | 278 individuals | +0.196 (0.017) | +0.169 to +0.219 | +0.7° (3.4°) | 278/278 (100.0%; 7.82) | Short len *r* = −0.45 (partial −0.18, *P* = 0.002); short frac *r* = +0.54; depth *r* = +0.14 (*P* = 0.018) |
| Unique individuals, WW/SS | 278 individuals | +0.196 (0.024) | +0.156 to +0.231 | +0.7° (5.1°) | 178/278 (64.0%; 2.28) | 278/278 positive & within ±30°; wider phase & amplitude SD |
| Cristiano unique, rank-12 | 246 individuals | +0.200 (0.014) | +0.179 to +0.220 | +0.5° (3.3°) | 246/246 (100.0%; 7.90) | Short len *r* = −0.19; GC *r* = +0.03; WW/SS 166/246 ≥ 2 |
| Jiang unique, rank-12 | 32 individuals | +0.169 (0.012) | +0.150 to +0.185 | +1.7° (4.1°) | 32/32 (100.0%; 7.09) | Cristiano/Jiang ratio 1.18× (*P* = 4.3 × 10⁻¹⁸); WW/SS 12/32 ≥ 2 |
| All streamed libraries (rank-12 / WW/SS) | 294 libraries | +0.197 (0.016) / +0.196 (0.023) | +0.169 to +0.219 | +0.6° (3.4°) / +0.7° (5.2°) | 294/294 (7.84) / 185/294 (2.25) | Includes 16 Cristiano repeat libraries |
| Technical repeat pairs (Cristiano) | 16 pairs | Diff mean +0.0002 (SD 0.0143) | Per-lib SD 0.0101 (RMS 0.0098) | Median \|Δφ\| 2.5° (SD 4.3°) | — | Implied biological SD within Cristiano < 0.01 (≤ 5% of mean) |
| Matched-50k human null (rank-12 / WW/SS) | 200 reps | +0.001 (0.011) / +0.002 (0.016) | −0.017 to +0.018 | Uniform (17% within ±30°) | — | Variance-calibrated exact *N* = 50,000 paired thinned pseudo-events |

---

### Supplementary Table S7 | Public datasets, coordinate conventions and neutral repository lookup key.

| Dataset / Analysis component | Source / Accession | Build & centring convention | Repository file key |
| :--- | :--- | :--- | :--- |
| Human chromosome splits | 11 dev / 6 val / 5 test autosomes | GRCh38 | `splits/human_chrom_splits.tsv` |
| Frozen mouse ESC template | Mouse ESC H4S47C dyads (GSE82127; [10]) | mm9, 16 weights/mask | `weft_phase/data/mouse_esc_templates_v1.json` |
| Human physical dyad reference | HeLa H4S47C (GSE296340; [11]) | GRCh38, −1 bp symmetry shift | `results/audit3_vault_dyads_qc.json` |
| Yeast chemical dyad benchmark | *S. cerevisiae* H4S47C (GSE36063; [9]) | sacCer3, unshifted control | `results/cp1_g10_positive_control.json` |
| Null calibration, high-*N* check & power grid | Human development sequence | GRCh38, *M* ∈ {0, 5, 10, 12, 15} | `results/sandbox_v07_null_and_power_audit.json`, `docs/audit/pass8_null_pooled_check.py` |
| Pan-cancer somatic mutations | PCAWG + non-PCAWG (Alexandrov [13]) | GRCh37 → GRCh38 (+ strand), *M* = 5 | `results/audit3_vault_track1.json`, `sandbox_v01` |
| PFV cells vs. naked DNA | Lesbats et al. [14] (GSE97973, GSM2584468) | GRCh38, 2-bp TSD half-int, *M* = 12 | `results/audit3_vault_track2.json`, `sandbox_v03` |
| MLV K562 integration | LaFave et al. [15] | GRCh37 → GRCh38, 4-bp TSD half-int | `results/audit3_vault_track2.json` |
| HIV-1 & piggyBat comparators | GSE264152, GSE279615 [25], GSE245531 [17] | 1-bp / TTAA half-int, *M* = 12 | `results/sandbox_v03_retroviral_causal.json` |
| UV CPD A375 cells vs. naked | Elliott et al. [18] (GSE119249) | GRCh37 → GRCh38, dimer half-int, *M* = 6 | `results/audit3_vault_track4.json` |
| UV CPD GM12878, NHF1 & (6-4)PP | Hu et al. [19] (GSE98025) | GRCh37 → GRCh38, dimer half-int, *M* = 6 | `results/audit3_vault_track4.json`, `sandbox_v05` |
| TOP2 & mouse SPO11 DSBs | GSE136943 [23], GSE84689 [24] | 4-bp staggered / mm10 → mm9 | `results/sandbox_v05_track4_atlas.json` |
| Initial plasma cfDNA (3 donors) | Snyder [26] (GSE71378) via FinaleDB | GRCh38 EE86275/74/17, 5' end, *M* = 6 | `results/audit3_vault_track4.json` |
| Population plasma cfDNA (278 indiv. / 294 lib.) | Cristiano [28] (246+16 rep) & Jiang [29] (32) | GRCh38, 320 Mb, *N* = 50k/lib, *M* = 6 | `results/track6_healthy_cfdna_population.json`, `track6_unique_donors_summary.json` |
| 1000G rare non-CpG germline | Byrska-Bishop [20] (NYGC 30× phased) | GRCh38 chr16+20, AC = 2–5, *M* = 5 | `results/audit3_vault_track4.json`, `sandbox_v05c` |
| 20-TF pioneer panel | UniBind 2021 Robust DAMO (201 BEDs; [21]) | GRCh38, dominant width *W*, *M* = 15 | `results/sandbox_v04_pioneer_tfs.json` |
| *D. melanogaster* UV CPD & S2 bridge | Morledge-Hampton [30] (GSE267055) | dm6, half-int WIG, S2 shift = 0, *M* = 6 | `results/track5_cross_phylum_uv.json` |
| *C. elegans* UV CPD, repair & (6-4)PP | Kose [31] (GSE280347), PATC [33] | ce11, BED `start + 4`, PATC masked, *M* = 6 | `results/track5_cross_phylum_uv.json` |
