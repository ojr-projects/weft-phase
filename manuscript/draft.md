# Reading nucleosome rotational phase from sequence without a matched map

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** Nucleosomal DNA rotates its minor groove every ~10.3 bp, shaping mutation, retroviral integration, ultraviolet damage and plasma fragmentation. Measuring this geometry normally requires a matched nucleosome map, unavailable for plasma, the germline and most species.

**Results:** Single windows cannot read rotational phase reliably under an equal-covariance squaring-loss bound. We introduce WEFT-Phase, projecting masked 16-dinucleotide spectra onto a frozen rank-12 template from mouse chemical dyads, paired with a symmetry-audited physical overlay. On frozen held-out human chromosomes, all 10 primary physical arms replicated, and the mouse template predicted all 13 overlay phases within 12.8° while replicating germline periodicity map-free. Paired cellular-versus-naked controls separate chromatin phasing from sequence preference for foamy virus integration and ultraviolet dimers, whereas naked (6-4) photoproducts show unpaired overlays mislead. Across 278 healthy plasma samples, WEFT-Phase recovered outward cleavage in every sample with tighter dispersion than WW/SS (phase SD 3.4° versus 5.1°), revealing a 1.18-fold inter-cohort shift exceeding within-cohort spread. Across ~700 million years, the same template replicated published outward ultraviolet damage without maps in *Drosophila* (confirmed on the source MNase map) and *Caenorhabditis elegans* outside periodic A/T clusters.

**Conclusion:** Rotational chromatin geometry can be read from sequence and pooled coordinates when controls exclude non-chromatin periodicity.

---

## 1. Introduction

The nucleosome wraps 147 bp of DNA around a histone octamer, alternating minor- and major-groove exposure every ~10.3 bp [1]. Bending favours AT-rich dinucleotides (AA, AT, TA, TT; WW) where the minor groove faces inward and GC-rich dinucleotides (CC, CG, GC, GG; SS) half a turn away where it faces outward [2, 3]. This exposure creates opposite-phase footprints: ultraviolet photolesions and melanoma mutations concentrate on outward-facing minor grooves via formation and repair dynamics [4–7, 19], whereas SBS17a/b mutations and retroviral integrations concentrate on inward-facing minor grooves [4, 8].

Measuring rotational geometry faces three obstacles. Base-pair chemical maps (H4S47C; [9–11]) exist for only a few cultured lines, leaving plasma cell-free DNA (cfDNA), the human germline and most metazoans without matched maps. Physical overlays are also fragile: 1-bp coordinate shifts rotate phases by ~35°, sequence motifs mimic 10-bp waves unless masked, and unpaired overlays cannot separate chromatin from naked-DNA sequence preference. Finally, whether phase-invariant spectral statistics can call individual nucleosomes from single 147-bp windows has remained unclear.

We address all three questions with WEFT-Phase. We derive the single-window equal-covariance bound under unknown phase, introduce a masked-support 16-dinucleotide generalised least-squares (GLS) estimator projected onto a frozen mouse rank-12 template, and pair it with a symmetry-audited physical overlay and cellular-versus-naked swap tests. After benchmarking four human systems across chromosome-disjoint splits, we show how map-free phasing removes the need for matched maps and scales cheaply: establishing a 278-sample healthy plasma baseline and batch constraint, and replicating published rotational ultraviolet damage across ~700 million years in *Drosophila melanogaster* and *Caenorhabditis elegans*.

---

## 2. Results

### 2.1 Single-window rotational bounds and the map-free Kirchhoff rank-12 estimator

We first tested whether phase-invariant spectra can separate individual nucleosome windows from composition-matched local background using sequence alone. Under an equal-covariance complex Gaussian model with rotational signal-to-noise $\lambda$, a dyad-knowing oracle reaches AUROC $\Phi(\sqrt{\lambda/2})$, whereas unknown phase imposes a squaring-loss mean-shift bound of $1 - \frac{1}{2}\exp(-\lambda/4)$ (Fig. 1b; Supplementary Table S1). Across chromosome-block cross-validation on mouse chemical, same-cell mouse micrococcal nuclease (MNase) and yeast chemical dyads, empirical accuracies follow these bounds closely: losing phase drops mouse chemical AUROC from 0.696 to 0.546 and leaves mouse MNase at 0.525 (Fig. 1b; Supplementary Table S1). Consistently, phase-invariant cross-spectral coherence did not beat a lag-autocorrelation baseline on mouse MNase in a composition-adjusted model (0.518 versus 0.527), so single-window calling was stopped (Fig. 1c; Supplementary Note 1). That baseline's apparent gain came from non-periodic poly(dA:dT) decay at short lags—pure slope and negative lag-1 autocorrelation beat it, while slope-balanced autocorrelation fell to 0.506—whereas stationary composition (0.597), phase-marginalised Markov (0.621) and aligned Markov models [12] drove single-locus accuracy (Fig. 1c; Supplementary Table S1).

Pooling $N$ aligned point events reverses this floor because coherent averaging scales set-wise signal with $N\lambda$ (Fig. 1a). WEFT-Phase computes masked-support weighted GLS Fourier coefficients across ±73 bp and projects all 16 dinucleotides onto a frozen complex template learned once from mouse embryonic stem cell chemical dyads [10] (Fig. 1a,d–f). Because the base ending one dinucleotide begins the next (Kirchhoff flow conservation), the $16 \times 16$ complex spectral covariance has exact rank 12 (Fig. 1d). Weighting all 16 dinucleotides across this subspace multiplies rotational Fisher information by 1.85–2.28× across masks $M = 0$–15 bp on the mouse chemical map (versus 1.33× on mouse MNase and 1.40× on yeast chemical dyads, so part of the chemical-map gain may reflect H4S47C cleavage preference; Fig. 1e–f; Supplementary Table S1). Weighted-GLS orthogonalisation removes $2f_0$ mask-edge leakage to numerical precision (Supplementary Table S2).

Rank-12 projection outperforms single-channel WW/SS in both simulation and real data. On real human development sequence with injected 10% signals at 100,000 events ($M = 5$ bp), rank-12 nearly doubles joint detection power over WW/SS (0.96 versus 0.53; Extended Data Fig. 1; Supplementary Table S2 Part C). Across the 14 human arms confirmed on frozen held-out test chromosomes, rank-12 achieves strictly tighter circular phase SEs on all 14 arms (Table 1; Fig. 1g) and clears the joint map-free gate on all 13 non-germline overlay arms plus germline, versus 8 of 13 non-germline arms for WW/SS.

Real-genome null calibration held across both moderate and realistic $N$ (Fig. 1h; Supplementary Table S2 Parts A–B). Across 200 disjoint local-matched pseudo-event replicates (mean 454–694 events), nominal $P \le 0.05$ rejection stayed near 5% (1.0%–3.5% jointly with $R \ge 2$). In a pooled high-$N$ check across 416,317 real-genome pseudo-events, map-free scans stayed null throughout (largest map-free $z = 1.19$, smallest $P = 0.16$) and overlay amplitudes were 0.0006–0.0008, though one 4-mer overlay slice reached $R = 3.45$ ($P = 0.09$), underscoring why $R$ fluctuates on flat spectra (Supplementary Table S2 Part B).

Finally, auditing WW/SS palindrome symmetry catches silent 1-bp coordinate shifts before overlay (Fig. 1i; Supplementary Table S2 Part D). In the identical 0-based convention, unshifted mouse (GSE82127; −179.9°) and yeast (GSE36063; −179.1°) chemical dyads sit within 1° of ±180°. By contrast, in our processing of deposited human HeLa chemical-dyad bigWig tracks (GSE296340; [11]), raw 0-bp coordinates yielded +145.2°, whereas shifting −1 bp restored −179.8° (−2 bp overshot to −144.8°; Fig. 1i). Because 1 bp rotates phase by ~35°, every HeLa overlay applies −1 bp, and this symmetry check is built into the package.

### 2.2 Cross-domain human panorama and held-out replication

To map human rotational geometry without selective reporting, we screened 66 non-empty arms across four systems on 11 development chromosomes (51.15% of autosomes): 19 pan-cancer signatures from 3,671 whole-genome tumours [13], 12 retroviral and transposon arms, 15 DNA damage, break, plasma cfDNA and germline arms, and 20 transcription factor panels (Fig. 2a; Supplementary Table S3). Selective signals cluster into two opposite lobes around 0° (minor groove out) and 180° (minor groove in), while flat controls scatter near the centre. On six frozen held-out validation chromosomes (25.34%), 10 of 12 primary and 3 of 9 secondary arms met all five fixed replication criteria (Methods 4.3), whereas HEK293T HIV-1, mononucleosomal cfDNA midpoints, six weaker somatic signatures and all five tested transcription factors (0 of 5) did not replicate and were not carried forward (Fig. 2d; Supplementary Table S4 Part A).

Carried arms were evaluated on five frozen held-out test chromosomes (23.51%) across four unpooled reporting categories (Fig. 2b–d; Table 1). All 10 primary physical arms replicated (maximum phase drift 9.6° from development; amplitude ratios 0.81–1.12×), alongside secondary SBS7c, cellular foamy virus docking excess, map-free germline replication, and two additional Snyder et al. plasma donors (Table 1). Across all 13 physical confirmations, the frozen mouse template predicted human phase within 0.2°–12.8° of HeLa chemical dyads (median 4.6°; Fig. 2b). Because chromosome splits share tumours and donors across chromosomes, they guard against analysis overfitting rather than dataset-specific artefacts; only paired cellular-versus-naked contrasts establish chromatin causality, whereas unpaired arms are consistent with nucleosome rotational phasing.

### Table 1 | Frozen held-out test-set outcomes across the four human reporting categories.

Physical overlays use symmetry-corrected (−1 bp) HeLa chemical dyads (GSE296340) on the five test chromosomes (chr2, chr8, chr10, chr16, chr20). Map-free estimates use the frozen mouse rank-12 template with zero human maps at fixed masks $M$ ($M = 5$ bp SNVs, $M = 6$ bp UV/cfDNA, $M = 12$ bp retroviruses). Full WW/SS $z$, $R$ and $P$ values and physical amplitudes appear in Supplementary Table S4 Part B (bootstrap $R$ intervals were not computed for frozen human test runs and appear for plasma and cross-phylum cohorts in Table 2). Categories are not pooled.

| Category | Arm (*M*) | In-window *N* | Physical φ (95% CI) | Map-free φ (rank-12) | Map-free φ SE (r12 / WW) | Notes |
| :--- | :--- | ---: | :---: | :---: | :---: | :--- |
| Cat. 1: Primary (10/10) | SBS7a (*M* = 5) | 483,604 | +1.7° (+0.3° to +3.3°) | +2.1° | 2.0° / 2.7° | Minor out; unpaired |
| Cat. 1 | SBS7d (*M* = 5) | 7,022 | −2.6° (−10.8° to +5.0°) | +9.8° | 5.1° / 9.6° | Minor out; WW/SS *R* < 2 |
| Cat. 1 | SBS17a (*M* = 5) | 15,282 | +178.8° (+174.8° to −177.5°) | −179.5° | 1.1° / 1.5° | Minor in; unpaired |
| Cat. 1 | SBS17b (*M* = 5) | 43,507 | +180.0° (+177.8° to −177.7°) | +179.8° | 0.6° / 0.7° | Minor in; unpaired |
| Cat. 1 | SBS1 (*M* = 5) | 48,354 | +6.5° (−1.8° to +14.5°) | +1.7° | 5.2° / 11.1° | Minor out; WW/SS *R* < 2 |
| Cat. 1 | PFV cells vs. naked (*M* = 12) | 6,497 | +179.2° (+172.5° to −174.0°) | +175.7° | 2.1° / 3.3° | Paired swap *P* ≤ 0.001; naked null; WW/SS *R* < 2 |
| Cat. 1 | MLV K562 (*M* = 12) | 5,606 | −174.8° (+174.4° to −164.1°) | +179.9° | 5.3° / 7.9° | Minor in; unpaired; WW/SS *R* < 2 |
| Cat. 1 | UV CPD A375 vs. naked (*M* = 6) | 214,494 | +3.1° (−1.4° to +7.8°) | +2.5° | 3.3° / 6.3° | Paired swap *P* ≤ 0.001; naked weak opposite phase |
| Cat. 1 | UV CPD GM12878 (*M* = 6) | 99,215 | −7.2° (−20.5° to +6.2°) | +5.6° | 4.5° / 5.7° | Minor out; unpaired |
| Cat. 1 | Plasma cfDNA IH02 (*M* = 6) | 48,532 | +1.2° (−8.8° to +11.7°) | −3.4° | 3.9° / 5.5° | Minor out; donor EE86275 |
| Cat. 2: Secondary (1/1 + Pass) | SBS7c (*M* = 5) | 11,664 | +11.6° (−5.1° to +30.8°) | +1.4° | 4.1° / 5.8° | Minor out; unpaired secondary |
| Cat. 2 | PFV ±36.5-bp docking | 6,497 | — | — | — | Excess +2.22 (+1.86 to +2.60; bootstrap *P* ≤ 0.001) |
| Cat. 3: Sequence-level (1/1) | 1000G rare non-CpG (*M* = 5) | 62,740 (73,919 pairs) | *(HeLa omnibus *R* = 1.21, *P* = 0.333)* | +167.2° | 11.9° / 25.7° | Signed 180° phys. proj. +1.6% (+0.4% to +2.8%); map-free CI +143.1° to −168.3° |
| Cat. 4: Extended cfDNA (2/2) | Plasma cfDNA IH01 (*M* = 6) | 46,233 | +4.7° (−1.8° to +11.5°) | +4.2° | 3.7° / 7.2° | Donor EE86274; WW/SS *R* < 2 |
| Cat. 4 | Plasma cfDNA BH01 (*M* = 6) | 50,514 | +1.7° (−4.0° to +7.2°) | −3.9° | 2.7° / 4.5° | Donor EE86217 |

### 2.3 Paired cellular-versus-naked controls separate chromatin phasing from sequence preference

Causal chromatin attribution requires applying the same integrase or mutagen to living cells and deproteinised naked DNA (Fig. 3a). On test chromosomes, cellular prototype foamy virus (PFV) integration (GSE97973; [14]) shows a strong minor-groove-in wave (amplitude 0.305), whereas paired *in vitro* naked-DNA integration is flat (amplitude 0.008, $R = 0.50$; Fig. 3b; Supplementary Table S4 Part B). Ten-kilobase macro-block swaps confirm cellular specificity in both physical overlay ($A_{\mathrm{rot}} = +1.70$, 95% CI +1.50 to +1.92, $P \le 0.001$) and map-free scan (+0.435, $P \le 0.001$). Unpaired murine leukaemia virus (MLV) in K562 cells [15] shares the same minor-groove-in phase without focal docking spikes (Fig. 3b; Extended Data Fig. 2e).

Cellular PFV overlays also recover twin spikes at ±36.5 bp from the dyad (SHL ±3.5; Fig. 3b), matching the cryo-electron microscopy intasome–nucleosome interface [16]. With the ±36.5-bp window fixed on development chromosomes, cellular-minus-naked docking excess confirmed on the test set (+2.22; Fig. 3c; Table 1), whereas the DNA transposon piggyBat (GSE245531; [17]) showed no SHL ±3.5 spike on development chromosomes (Fig. 3c; Supplementary Table S3 Part C).

Paired ultraviolet cyclobutane pyrimidine dimer (CPD) maps in human A375 cells versus naked DNA (GSE119249; [18]) show the opposite phase (Fig. 3d–e). Cellular CPDs peak on outward-facing minor grooves (amplitude 0.078), replicated in GM12878 HS-Damage-seq (GSE98025; [19]; Table 1). Crucially, naked UV-irradiated DNA is not flat on physical overlay: it carries a weak opposite-phase signal (amplitude 0.012, −176.0°, $R = 3.29$; Fig. 3d–e). Chromatin thus amplifies CPD modulation over sixfold while inverting its sign (paired swap $A_{\mathrm{rot}} = +0.515$, 95% CI +0.462 to +0.570, $P \le 0.001$).

A naked-DNA validation control shows why paired controls remain mandatory. Ultraviolet (6-4) photoproducts on naked DNA (GSE98025) produce a strong physical-overlay wave ($R = 11.25$, amplitude 0.046, −176.1°; Fig. 3f; Extended Data Fig. 3a; Supplementary Table S4 Part A) despite null map-free signal ($R = 0.18$) and flat cellular (6-4) photoproducts on development chromosomes (Supplementary Table S3 Part D). Higher-order sequence interactions beyond 4-mers may correlate with dyad positioning on histone-free DNA. Regardless of mechanism, unpaired overlays can manufacture 10.3-bp waves without histones, so only paired contrasts establish chromatin causality.

### 2.4 Opposite-phase cancer mutagenesis and map-free germline replication

Folding test-set somatic mutations across the 10.3-bp turn separates opposite-phase human cancer mutagenesis cleanly (Fig. 4a; Extended Data Fig. 2a–d; Table 1). Ultraviolet signatures SBS7a, SBS7d and SBS7c plus 5-methylcytosine deamination SBS1 peak on outward-facing minor grooves with cellular UV CPDs, whereas SBS17a and SBS17b peak half a turn away on inward-facing minor grooves (amplitude ~0.38; Supplementary Table S4 Part B). Across 3-, 5- and 7-mer conditioning and masks $M = 5, 10$ and 15 bp on development chromosomes, all eight periodic signatures kept stable phase (≤ 2.2° shift) and amplitude (0.93–1.25×), while flat controls SBS3 and mismatch-repair deficiency failed narrowband selectivity throughout, and rank-12 rescued SBS1 where WW/SS missed it at $M = 5$ and 10 bp (Fig. 4b; Supplementary Table S3 Part B).

In the human germline, Pich et al. [4] previously reported minor-groove-in mutation periodicity using nucleosome maps. Across a 16-cell Bonferroni grid on development chromosomes, only rare (allele count 2–5) non-CpG variants cleared significance and selectivity, exclusively under rank-12 (Fig. 4e; Supplementary Table S3 Part E). On frozen test chromosomes (1000 Genomes chr16 and chr20; [20]), rank-12 replicated this minor-groove-in periodicity without a map ($z = 3.55$, $R = 4.28$, $P \le 0.001$; Fig. 4d; Table 1). Overlaying the same variants onto somatic HeLa dyads showed weak directional evidence at 180° (signed projection +1.6%, 95% block-bootstrap CI +0.4% to +2.8%), whereas the 13-frequency omnibus dyad-shift test was not significant ($R = 1.21$, $P = 0.333$; single-frequency shift $P = 0.183$; Extended Data Fig. 2f)—reflecting both lower power of an omnibus shift test relative to a one-direction projection (~44% joint power at 50,000 events for a 2% signal; Extended Data Fig. 1a) and wider variance under 1-Mb dyad shifts than 10-kb event-block resampling.

### 2.5 Negative results and motif self-periodicity

Motif self-periodicity emerged as a major practical trap. Across 20 human transcription factors from UniBind 2021 (13 pioneers, CTCF and 6 non-pioneers; [21, 22]), raw 10.3-bp periodicity at bound motifs—including CTCF, TP53, ESR1, YY1 and CREB1—was mirrored within 1.0°–4.1° in score-matched unbound motifs and collapsed flat once unbound affinity was divided out (Fig. 2e; Extended Data Fig. 3d; Supplementary Table S5). After unbound correction and ±15-bp masking, 3 of 20 factors passed the physical criterion on development chromosomes, 0 of 20 passed both estimators, and 0 of 5 replicated on validation chromosomes, whereas cellular PFV passed easily through the same code (Fig. 2e). With detectable amplitudes spanning 4.2%–18.9%, we claim no universal negative boundary; bulk ChIP-seq sites simply show no replicating genome-wide rotational excess once motif self-periodicity is controlled.

Other non-replications behaved cleanly as controls or underpowered arms (Extended Data Fig. 3b–c; Supplementary Note 1): topoisomerase II breaks (GSE136943; [23]) showed linker enrichment ($R = 0.28$), mouse meiotic SPO11 breaks (GSE84689; [24]) showed broadband modulation ($R = 0.46$), single-sample NHF1 UV CPD repair (GSE98025) damped physically by 24 h while retaining map-free phasing, and HEK293T HIV-1 (GSE279615; [25]), mononucleosomal cfDNA midpoints and APOBEC SBS2/SBS13 failed validation replication (Supplementary Tables S3 and S4).

### 2.6 Healthy plasma cfDNA population baseline

To replace three Snyder et al. donors [26] with a population baseline, we streamed all 294 open-access healthy human plasma cfDNA libraries in FinaleDB [27]—which distributes de-identified, genotype-stripped fragment coordinates—across Cristiano et al. [28] (262 libraries: 246 unique FinaleDB base sample IDs plus 16 Rep-suffixed repeat libraries; sample-ID reconciliation in Methods 4.5) and Jiang et al. [29] (32 unique samples). Subsampling every library to 50,000 paired thinned short-fragment 5' ends removed $N$-dependent bias, using unbiased signed 0° projected amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$ (Fig. 5a–b; Table 2; Supplementary Table S6).

Every sample showed strong outward-facing cleavage. Across the 278 unique base sample IDs, rank-12 averaged $s_0 = +0.196$ against a matched-50,000 human pseudo-event null near zero (+0.001 ± 0.011), with all 278 phases within ±15° of 0° (Table 2). On identical subsampled events, both templates gave positive $s_0$ and phase within ±30° in every sample, but rank-12 tightened dispersion substantially over WW/SS—narrowing circular phase SD from 5.1° to 3.4° and amplitude SD from 0.024 to 0.017 (Fig. 5b; Supplementary Table S6). Within Cristiano, the 16 Rep-suffixed repeat pairs differed with per-library SD 0.0101 (matching the 0.0112 null SD against Cristiano's 0.0136 total SD), implying within-Cristiano biological SD below 0.01 (≤ 5% of the mean), noting that this variance subtraction rests on 16 repeat-library pairs.

Comparing cohorts reveals an essential clinical design constraint. Whereas phase agreed within 1.2° between Cristiano and Jiang, amplitude shifted 1.18-fold (0.031, $P = 4.3 \times 10^{-18}$)—roughly three times the estimated within-Cristiano biological SD—and correlated with short-fragment length controlling for cohort and GC (partial $r = -0.18$, $P = 0.002$), short-fragment fraction ($r = +0.54$) and weakly with depth ($r = +0.14$; Supplementary Table S6). Map-free plasma phasing is thus present in every library from both cohorts, while cancer-versus-healthy studies will require 1-bp length stratification, end-motif and genomic-bin reweighting, and non-cancer disease controls.

### 2.7 Cross-phylum map-free replication

We tested whether the frozen mouse template transfers across ~700 million years to replicate published nucleosomal ultraviolet damage periodicity in two ecdysozoans without target-species maps (Methods 4.5; Fig. 5c–f; Table 2). Morledge-Hampton et al. [30] (*Drosophila melanogaster* S2 CPD-seq; dm6, GSE267055) previously reported minor-groove-out periodicity on an S2 MNase map, and Kose et al. [31] (*Caenorhabditis elegans* whole-animal L1 *in vivo* Damage-seq; ce11, GSE280347) reported minor-groove-out enrichment after sequence normalisation on ATAC-derived dyad calls (with raw peaks minor-groove-in, consistent with the small minor-groove-in background in our controls below). Here we test map-free replication from sequence alone across two concordant biological replicates per species (bootstrap intervals and swap $P$-values reflect within-library noise).

In *Drosophila* S2 cells, 0 h cellular CPDs minus the shared naked-DNA library replicated minor-groove-out phasing in both replicates under 6-mer controls (+0.175 at −1.9° and +0.114 at +3.5°; concordant at 3- and 4-mer; Table 2; Supplementary Table S7 Part A). The fly No-UV criterion could not be tested because GSM8259005 contains only a 16-row dinucleotide summary without coordinates. Evaluated afterward, the source study's *Drosophila* S2 MNase-derived dyad map [30] confirmed outward orientation across both replicates and pooled data (pooled −8.4°, 95% CI −45.3° to +23.9°; replicate gaps 17° and 15°; dyad WW/SS −170.4°, carried uncorrected at shift 0; Fig. 5d; Table 2).

In *C. elegans*—which has MNase and ATAC-derived maps but no base-pair chemical map—autosomes contain ~10-bp periodic $\text{A}_n/\text{T}_n$ clusters (PATCs; [32, 33]) that can phase dipyrimidines without histones. Strictly outside PATCs (primary PATC < 275 across 148 bp, 6-mer controls), whole-animal *in vivo* 0 h CPD Damage-seq minus paired naked DNA replicated outward-facing phasing in both replicates (+0.096 at −12.7° and +0.086 at −2.6°), matching PATC < 100, whole-genome scans and 3-/4-mer controls (Fig. 5e–f; Table 2; Supplementary Table S7 Part A).

The complete 39-test outside-PATC and whole-genome control matrix clarifies non-chromatin background plainly (Supplementary Table S7 Part B). Control arms show small minor-groove-in signals—opposite in sign to the *in vivo* effect—in a third of tests (13 of 39 intervals below zero: 10 of 36 worm tests and all 3 fly naked-DNA tests; 1 of 39 barely above, +0.011 at 3-mer PATC < 100), with library-to-library spread around 0.02–0.04 and strong artefacts inside PATCs (PATC ≥ 100, 4-mer: naked −0.220, No-UV to −0.218). Per stratum, the chromatin contrast is ~3–4× larger than control variation in worm PATC < 275 and ~5–8× larger than naked bias in fly.

To test whether unique-site saturation or arbitrary worm pairing drives these contrasts, a post-hoc sensitivity analysis equalised valid read depth before collapsing (9.13M fly; 10.01M worm), ran uncollapsed read-weighted thinning, and evaluated all four worm pairings (Methods 4.5; Table 2; Supplementary Table S7 Part D). At primary 6-mer, both modes strengthened the outward-facing chromatin signal across all four worm PATC < 275 pairings (all within ±11° of 0°) and in fly, though fly replicates stayed separated under equal depth (+0.202 versus +0.124) and narrowed only under read weighting (+0.204 versus +0.177); at 4-mer, every 0 h contrast remained positive. Worm No-UV minus naked contrasts were null at 6-mer equal depth, but reached +0.031 (95% CI +0.002 to +0.060) in Rep 1 under read-weighted 6-mer and −0.022 (−0.038 to −0.004) in Rep 2 at 4-mer equal depth. Equal-depth and read-weighted 8–48 h worm repair contrasts also stayed above 0 h (Supplementary Table S7 Part D), indicating that the higher post-UV amplitude is not solely site saturation and may reflect a growing nucleosomal share of surviving lesions due to slower nucleosomal than linker repair rather than rotational repair bias [31]. Exploratory worm (6-4) photoproducts likewise showed positive *in vivo*-minus-naked phasing near 0° [31] (Supplementary Table S7 Part A).

### Table 2 | Healthy plasma cfDNA population baseline and cross-phylum map-free replication using the frozen mouse template.

Map-free analyses use the frozen mouse rank-12 template ($M = 6$ bp) without target tuning. Primary endpoint is signed 0° amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$; descriptive $R$ shows donor IQR or 95% block-bootstrap CI. Full diagnostics, controls and equal-depth tables appear in Supplementary Tables S6 and S7.

| System | Stratum / Design | Sample size | Signed 0° amp $s_0$ (95% CI or SD) | Phase φ (95% CI or SD) | Descriptive *R* (IQR or 95% CI) | Controls / Verification |
| :--- | :--- | ---: | :---: | :---: | :---: | :--- |
| Healthy plasma cfDNA (Cristiano [28] + Jiang [29]) | 100–150 bp 5' ends, equal *N* | *D* = 278 base IDs (294 libs; 50k/lib) | +0.196 (SD 0.017) | +0.7° (SD 3.4°) | 7.82 (IQR 6.68–9.26; 278/278 ≥ 2) | 50k null +0.001 ± 0.011; 16 Rep pairs SD 0.010; Cristiano/Jiang 1.18×; WW/SS SD 5.1° (178/278 ≥ 2) |
| *D. melanogaster* S2 CPD-seq [30] | 0 h Rep 1 & 2 − shared Naked (6-mer) | 70,393 & 71,519 vs. 67,799 | +0.175 (+0.148 to +0.204) / +0.114 (+0.084 to +0.139) | −1.9° / +3.5° | 9.17 (3.79–13.84) / 4.27 (1.68–6.91) | Both swap *P* ≤ 0.001; No-UV has no coords; eq. depth +0.202/+0.124, rw. +0.204/+0.177 |
| *D. melanogaster* S2 MNase dyad bridge [30] | Pooled 0 h − Naked (shift = 0) | 428,003 dyads | +0.015 (+0.005 to +0.023, phys.) | −8.4° (−45.3° to +23.9°) | 3.49 (0.53–6.91, cell) | Source study's MNase map confirms outward orientation; rep gaps 17° & 15°; dyad WW/SS −170.4° |
| *C. elegans* *in vivo* Damage-seq [31] | Primary: PATC < 275, 0 h Rep 1 & 2 − Naked (6-mer) | 73,323 & 75,624 vs. 71,685 & 73,750 | +0.096 (+0.068 to +0.125) / +0.086 (+0.060 to +0.113) | −12.7° / −2.6° | 3.65 (1.54–8.17) / 6.75 (1.57–8.55) | Both swap *P* ≤ 0.001; PATC < 100 concordant (+0.104 / +0.087) |
| *C. elegans* post-hoc equal-depth & read-weighted | PATC < 275, all 4 pairings (6-mer) | 10.01M reads/lib (or uncollapsed) | +0.098 to +0.126 (eq.) / +0.115 to +0.140 (rw.) | −5.4° to +11.0° (eq.) / −4.0° to +10.2° (rw.) | — | All 4 pairings *P* ≤ 0.001; No-UV − Naked null at 6-mer eq. depth (+0.031 rw. R1; −0.022 4-mer eq. R2) |
| Cross-phylum controls & inside-PATC stress | 39-test outside-PATC/WG matrix & PATC ≥ 100 (4-mer) | 12.8k–367k | Fly naked −0.021; worm ctrl spread ~0.02–0.04; inside PATC −0.220 | Minor in (~180°) | — | 13/39 control CIs < 0 (10/36 worm, 3/3 fly; opposite sign), 1/39 barely > 0 (+0.011 at 3-mer) |

---

## 3. Discussion

A single frozen template of 16 complex weights per mask, learned once from mouse embryonic stem cell chemical dyads, recovers rotational chromatin phase across human cancers, retroviral integrations, ultraviolet photolesions, germline variants, 278 healthy plasma samples, *Drosophila melanogaster* and *Caenorhabditis elegans* without target-species nucleosome maps. Transfer across ~700 million years is consistent with conserved histone–DNA bending mechanics across all 16 dinucleotides rather than tissue-specific chromatin states. Exploiting the 12-dimensional Kirchhoff subspace nearly doubles injected-signal power over WW/SS, tightens phase uncertainty across all 14 human test arms, and narrows plasma dispersion across 278 samples. Because the ~2× Fisher-information gain is specific to the mouse chemical-map template (versus 1.33× on mouse MNase and 1.40× on yeast chemical maps), part of that training-set gain may reflect H4S47C cleavage preference.

Our controls define four practical guardrails. First, single-window phase-unknown detectors hit a squaring-loss floor, establishing WEFT-Phase as a pooled estimator needing ~50,000–100,000 events for 10% map-free modulations (Extended Data Fig. 1). Second, the 147-bp DPSS ($NW = 1.0$) main lobe spans ~9.6–11.1 bp, so $R$ cannot distinguish 10.3 bp from 10.0 or 10.8 bp; moreover, because sign-flip $P$-values can reject broadband background at large $N$, $P$ must never be read without narrowband selectivity or a paired control. Third, 1-bp dyad offsets, motif self-periodicity and *C. elegans* PATCs can each fabricate or rotate ~10-bp waves unless audited and masked. Fourth, naked-DNA (6-4) photoproducts show that unpaired physical overlays can generate 10.3-bp waves without histones, making paired controls indispensable for causal claims.

Key limitations frame next steps. Whole-147-bp unique non-repeat masking restricts inference to euchromatin (~33% of human autosomes; ~70% of fly and worm). Human chromosome splits share donors and experiments across splits, guarding against analysis overfitting rather than dataset artefacts, and physical overlays use one HeLa chemical map (whose phases agree with mouse-template predictions and lymphoblastoid MNase dyads on SBS17b [34]). In plasma cfDNA, the roughly threefold excess of inter-cohort batch shift over estimated biological variation (based on 16 repeat-library pairs) shows that cancer-versus-healthy studies require dedicated length stratification, end-motif and genomic-bin reweighting, and non-cancer disease controls. Requiring only a reference genome and pooled coordinates, WEFT-Phase extends rotational chromatin analysis to non-model eukaryotes and potentially archaeal histones across the Tree of Life.

---

## 4. Methods

### 4.1 Study design, chromosome splits, masking and spatial thinning

Chromosome splits, whole-window masks, per-domain exclusion radii ($M$), narrowband selectivity ($R \ge 2$) and the five held-out replication criteria were fixed under the author's direction before evaluating the validation and test chromosomes. Human GRCh38 autosomes were split into 11 development (51.15%), 6 frozen held-out validation (25.34%) and 5 frozen held-out test chromosomes (23.51%), with analogous splits for mouse mm9 and yeast sacCer3 (Supplementary Table S8). Because donors and tumours span chromosomes, these splits guard against analysis overfitting rather than batch effects. For *Drosophila*, *C. elegans* and the multi-donor plasma cohorts, dataset availability was verified before locking the protocol, no target data were analysed beforehand, and the core endpoints (signed 0° projection, ±30° phase rule, paired *in vivo*-minus-naked contrast, PATC < 275 primary stratum and equal-count plasma subsampling) were committed under a timestamped public release tag (v2 denoting the second-stage cross-phylum and multi-donor expansion) prior to downloading target files (Code and data availability); four subsequent adaptations—6-/4-mer cross-phylum controls in place of 5-/7-mer, 320-Mb plasma windows, base-ID deduplication and post-hoc equal-depth checks—were chosen afterwards and are documented in Supplementary Note 1.

Every base in each 147-bp window $[p - 73, p + 73]$ (148 bp for half-integer centres) required unambiguous A/C/G/T sequence, unique 50-mer mappability (Umap $k$50 = 1.0 for human [35]; exact genome-wide unique 50-mers for dm6 and ce11), and exclusion of RepeatMasker and Tandem Repeats Finder intervals [36] (retaining 33.18% of human test autosomes, 69.91% of dm6 and 71.03% of ce11). Events were thinned by deterministic random-priority greedy spacing enforcing ≥ 200 bp separation.

### 4.2 Masked-support weighted GLS and Kirchhoff rank-12 template estimation

For each thinned event $i$ at $p_i$ (or $p_i + 0.5$ for even-width events) and its local $k$-mer-matched control $c_i$ within ±500 bp (distance ≥ 200 bp, whole-window valid; $k = 3$ for human and plasma, $k = 6, 4, 3$ cross-phylum), we extract 16 dinucleotide indicator series $x_{i,d}(t) \in \{0, 1\}$ over 146 steps ($t \in \{-72.5, \dots, +72.5\}$, or 147 steps on $\{-73, \dots, +73\}$). On $|t| > M$ ($M \in \{5, 6, 10, 12, 15\}$ bp) weighted by the zero-order Slepian DPSS taper $w(t)$ ($NW = 1.0$; [37]), let $\mathbf{W} = \mathrm{diag}(w_{\mathrm{norm}})$ and let $\mathbf{Q}$ be an orthonormal basis for weighted quadratic drift $[1, u, u^2]$. Across 63 frequencies—13 ON-band $[10.0, 10.6]$ bp around $f_0 = 1/10.3\text{ bp}^{-1}$ and 50 sideband $[7.5, 9.0] \cup [11.5, 13.5]$ bp—projecting $\mathbf{C}(f) = [\cos(2\pi f t), \sin(2\pi f t)]$ via $\tilde{\mathbf{C}} = (\mathbf{I} - \mathbf{Q}\mathbf{Q}^\top)\mathbf{W}^{1/2}\mathbf{C}$ yields:

$$
\mathbf{P}_{:, f} = \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_0 - i \left[(\tilde{\mathbf{C}}^\top \tilde{\mathbf{C}})^{-1} \tilde{\mathbf{C}}^\top \mathbf{W}^{1/2}\right]_1 .
$$

Applying $\mathbf{P}(M)$ gives event-minus-control spectra $\Delta\mathbf{Z}_i(f) \in \mathbb{C}^{16}$. On mouse embryonic stem cell chemical dyads (GSE82127, mouse development chromosomes), four single-base flow-conservation identities enforce exact rank 12 on the background covariance $\mathbf{\Sigma}(f_0)$, whose Moore–Penrose pseudoinverse $\mathbf{\Sigma}_{12}^{+}$ and mean dyad vector $\boldsymbol{\mu}(f_0)$ define:

$$
\mathbf{w}_{12} = \frac{\mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}}{\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu}} , \qquad \lambda_{12} = \boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu} .
$$

Projecting onto $\mathbf{w}_{12}$ yields $z_i(f) = \mathbf{w}_{12}^\dagger \Delta\mathbf{Z}_i(f)$, power $S_1(f) = |\bar{z}(f)|^2$, selectivity $R = \max_{\mathrm{ON}} S_1 / \max_{\mathrm{SB}} S_1$, phase $\hat{\phi} = \arg(\bar{z}(f_0))$ ($0^\circ$ minor-groove-out, $\pm 180^\circ$ minor-groove-in), and signed 0° amplitude $s_0 = \mathrm{Re}(\bar{z}(f_0))$. Cluster Rademacher sign flips (1,000 draws; by donor when ≥ 20 donors exist, else 10-kb blocks) test $\mathbb{E}[\Delta Z(f)] = 0$ across ON frequencies. Because broadband background differences can reject $\mathbb{E}[\Delta Z] = 0$ at large $N$ even in flat controls, sign-flip $P$ is not a test of 10.3-bp periodicity on its own and is never presented without $R$ or a paired control.

### 4.3 Dyad symmetry audit and expectation-normalised physical overlay

Before overlay, WW/SS palindrome symmetry is audited across shifts $\delta \in \{-2, -1, 0, +1, +2\}$ bp; true dyads sit near ±180°, whereas a 1-bp shift rotates phase by ~35°. On symmetry-verified dyads, thinned events within ±73 bp yield counts $O(d)$ and $k$-mer counts $C(k)$ ($k = 3$ SNVs; $k = 4$ dinucleotides, ends and even-width duplications; $k = 3, 5, 7$ stress tests). With $P(d \mid k) = M(k, d) / \sum_{d'} M(k, d')$, the expectation-normalised rate is:

$$
r(d) = \frac{O(d)}{E(d)} , \qquad E(d) = \sum_k C(k)\, P(d \mid k) .
$$

Quadratic detrending of $r(d) - 1$ and DPSS-0 ($NW = 1.0$) projection yield $Z_{\mathrm{rate}}(f)$, phase $\hat{\phi}_{\mathrm{rate}} = -\arg(Z_{\mathrm{rate}}(f_0))$, $R$, excess power $\Delta_{\mathrm{nb}}$, and relative amplitude dividing $|Z_{\mathrm{rate}}(f_0)|$ (or signed $A_{\mathrm{rot}} = \mathrm{Re}(Z_{\mathrm{rate}}(f_0)\exp(i\phi_{\mathrm{ref}}))$) by the unit-cosine norm (5.7297 for $L = 146$; 5.7485 for $L = 147$). Significance uses 1,000 10-kb block-displacement draws ($\pm[250, 500]$ bp) recomputing $O_{\mathrm{perm}}$ and $E_{\mathrm{perm}}$; intervals use 1,000 cluster bootstraps. Held-out replication required phase within ±30° of development, $R \ge 2$ with lower 95% $\Delta_{\mathrm{nb}}$ CI > 0, $P \le 0.05$, positive lower 95% $A_{\mathrm{rot}}$ CI, and amplitude within 0.5–2.0× of development.

### 4.4 Paired contrasts, single-window benchmarks and transcription factors

Cellular specificity uses 1,000 variance-stabilised 10-kb block label-swap permutations rescaled by $(1/N_c + 1/N_n) / (1/N'_c + 1/N'_n)$. SHL ±3.5 docking compares mean rates in $[\pm 36.0, \pm 37.0]$ bp against flanks $[\pm 32.0, \pm 34.5] \cup [\pm 38.5, \pm 41.0]$ bp (1,000 block bootstraps). Single-window benchmarks (Supplementary Table S1) paired mouse chemical (GSE82127), mouse MNase and yeast chemical (GSE36063) dyads 1:1 with composition-matched off-dyad windows under chromosome-block cross-validation [12]. For the 20 UniBind 2021 factors (201 Robust DAMO BEDs), each factor used its dominant width $W$, strand-oriented windows and score-matched unbound controls within ±2.5 kb (≥ 500 bp from bound peaks; $|\Delta\mathrm{PWM}| \le 2.0$ bits).

### 4.5 Multi-donor plasma cfDNA and cross-phylum protocols

All 294 open-access healthy human GRCh38 plasma cfDNA libraries from Cristiano et al. [28] (262 libraries: 246 unique FinaleDB base sample IDs—244 CGPLH and 2 CGH IDs, compared with 245 healthy individuals reported in the published primary cohort—plus 16 Rep-suffixed repeat libraries) and Jiang et al. [29] (32 unique samples) were streamed from FinaleDB [27] over 16 chosen 20-Mb windows (320 Mb total). Short fragments (100–150 bp, MAPQ ≥ 30) were converted to 5' ends, thinned at 200 bp, matched to local 3-mer controls, subsampled without replacement to $N = 50,000$ pairs/library, and scored with frozen mouse rank-12 and WW/SS templates ($M = 6$ bp). Sample-level summaries ($D = 278$ unique base sample IDs) retained one primary non-Rep library per base ID, using 10,000-draw bootstraps and 200 matched-50,000 human pseudo-event nulls.

*Drosophila* S2 CPD-seq (dm6, GSE267055; [30]; Rep 1 pools two GSM8259006 runs) and *C. elegans* whole-animal *in vivo* Damage-seq (ce11, GSE280347; [31]) used exact unique 50-mer, RepeatMasker and TRF 148-bp masks. Sequence-only centring mapped GSE267055 WIG tracks to 0-based $\mathrm{round}(x - 0.5) - 1$ and GSE280347 10-bp BEDs to start + 4 (100.0% dipyrimidine purity on both strands across all 32 pre-filtered files versus ≤ 69% shifted). *C. elegans* PATC scores used the Frøkjær-Jensen balanced scorer [33] (outside PATC < 275 primary, PATC < 100 sensitivity, inside PATC ≥ 100/275 and whole genome). Primary contrasts scored *in vivo* minus naked under chosen 6-mer controls (also 4- and 3-mer) alongside 200 matched-real-$N$ SE-calibration nulls ($N = 65,464$–$75,526$; < 0.9% overlap; exchangeability guarantees zero mean, so these check block-SE calibration rather than forming an acceptance test). The *Drosophila* S2 MNase dyad bridge [30] (428,003 valid dyads) locked shift = 0 (WW/SS −170.4°, palindrome *r* = 0.977) before overlay. In the post-hoc sensitivity analysis, we (i) downsampled every library without replacement to equal valid read depth before collapsing (9,134,090 reads in dm6; 10,009,147 across 0 h, naked and 8–48 h in ce11), (ii) ran uncollapsed read-weighted 200-bp thinning with priority $\mathrm{Exp}(1)/c_i$, and (iii) evaluated all four worm pairings (Rep 1/2 × Naked 1/2).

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

---

## Extended Data

*(Scientific Extended Data Figures 1–3 are embedded on full-width pages: Extended Data Fig. 1, injected-signal power calibration; Extended Data Fig. 2, frozen held-out test-set dyad-centred phase comparison stack; Extended Data Fig. 3, mechanistic controls, artefacts and negative-control dyad-curve stack.)*

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations and data-processing corrections

1. Single-window cross-spectral negative result. Phase-invariant cross-spectral coherence ($S_{\mathrm{cross}}$) was evaluated as a single-window nucleosome detector on mouse ESC MNase dyads against a lag-autocorrelation comparator in a composition-adjusted model. Cross-spectral coherence scored AUROC 0.5182 versus 0.5270 for lag autocorrelation (difference −0.0088), so single-window detection was stopped and subsequent work focused on pooled estimation.
2. TA–AT channel deviation on chemical dyad maps. On mouse and yeast H4S47C chemical dyads, the single TA–AT difference channel failed narrowband selectivity because of sharp cleavage-proximal spikes at ±3.5 bp, whereas WW/SS and full 16-dinucleotide rank-12 projection passed cleanly.
3. Coordinate and data-processing corrections.
   - *Human HeLa chemical dyads (GSE296340):* In our processing of deposited width-1 bigWig intervals, raw 0-based coordinates yielded WW/SS phase +145.2° on 612,876 test-set dyads, whereas a −1-bp shift restored palindromic symmetry (−179.8°; −2 bp overshot to −144.8°). Unshifted mouse (GSE82127; −179.9°) and yeast (GSE36063; −179.1°) chemical maps served as 0-bp controls in the identical coordinate convention. All HeLa physical overlays apply −1 bp.
   - *Cross-phylum lesion centring:* Sequence-only centring before phase computation mapped *Drosophila* GSE267055 WIG tracks to 0-based $\mathrm{round}(x - 0.5) - 1$ and *C. elegans* GSE280347 10-bp BED intervals to start + 4 (100.0% dipyrimidine purity on both strands across all 32 files, expected because deposited files were pre-filtered to dipyrimidines, versus ≤ 69% at shifted offsets).
   - *Software package review corrections:* Independent code review of the weft-phase package prior to release fixed seven implementation defects, including even-width BED centring and variance stabilisation of imbalanced paired-swap permutations.
4. Protocol adaptations and post-hoc sensitivity checks.
   - *Control context width:* Cross-phylum local controls used 6-mer primary and 4-mer sensitivity matching (alongside 3-mer) rather than the originally planned 5-mer and 7-mer contexts; exact 6-mer matching within ±500 bp retains 18%–26% of thinned sites, and results agree across 3-, 4- and 6-mer controls.
   - *Drosophila bridge map:* An informal early note cited GSE96688 as a candidate fly chemical dyad map, but GSE96688 is a mouse single-cell MNase dataset; the committed protocol therefore used the *Drosophila* S2 MNase dyad map from Morledge-Hampton et al. [30] (WW/SS phase −170.4°, carried uncorrected at shift 0).
   - *Plasma window span and deduplication:* Plasma streaming used 16 fixed 20-Mb windows (320 Mb total) rather than 200 Mb or full autosomes so the shallowest libraries cleared 50,000 matched pairs (~46,000 projected on 200 Mb). In FinaleDB, 262 Cristiano healthy libraries comprise 246 unique base sample IDs (244 CGPLH and 2 CGH IDs, versus 245 healthy individuals in the primary Cristiano cohort) plus 16 libraries suffixed Rep; individual-level summaries retain the single primary non-Rep library per base sample ID ($D = 278$ total), with the 16 Rep-suffixed pairs providing a repeat-variance benchmark.
   - *Fly controls, site saturation and post-hoc equal-depth check:* *Drosophila* No-UV (GSM8259005) deposited only a 16-row dinucleotide summary without genomic coordinates and could not be tested; fly Rep 1 pools two runs of GSM8259006, and both fly replicates share the single naked library. Because primary cross-phylum runs collapsed reads to unique genomic sites—which attenuates $s_0$ with site saturation (pooling the two 0 h worm replicates reduced cell-alone $s_0$ by 16%–42%)—and paired worm Rep 1/2 with Naked 1/2 arbitrarily, a post-hoc sensitivity analysis evaluated equal-read-depth downsampling before collapsing (9.13M reads in fly; 10.01M in worm), uncollapsed read-count-weighted thinning, and all four worm pairings (Supplementary Table S7 Part D). Both equal-depth and read-weighted thinning strengthened the primary 6-mer *in vivo*-minus-naked signal across both species and all four worm pairings (at 4-mer, equal depth slightly lowered fly Rep 1 from 0.175 to 0.170 and worm Rep 2 − Naked 2 from 0.086 to 0.074, though every contrast stayed strongly positive), and showed that 8–48 h worm repair remained elevated above 0 h at equal read depth.
5. Non-replications and narrowed interpretations.
   - *Validation-set non-replications:* HEK293T HIV-1 integration ($R = 1.52$, lower 95% $\Delta_{\mathrm{nb}}$ CI −0.090), mononucleosomal cfDNA midpoints (160–175 bp; lower $\Delta_{\mathrm{nb}}$ CI −0.013), six weaker secondary somatic signatures (SBS18, SBS5, SBS40, SBS12, lung SBS4, liver SBS4), APOBEC signatures SBS2/SBS13 (indeterminate), and all five validation-tested transcription factors (0 of 5) did not replicate on validation chromosomes and were not carried to the test set.
   - *Naked-DNA (6-4) photoproduct artefact:* Because naked-DNA UV (6-4) photoproducts generated recurring physical-overlay periodicity ($R = 14.5$ development, $R = 11.3$ validation) despite null map-free signal ($R = 0.18$), all unpaired arms are interpreted strictly as consistent with nucleosome rotational phasing rather than proof of chromatin causality.
   - *Sign-flip $P$-values and selectivity $R$:* Cluster sign-flip $P$-values test $\mathbb{E}[\Delta Z] = 0$ and can reject broadband background at large $N$ in flat controls (SBS3 $z = 2.02, P \le 0.001, R = 0.80$; HIV-1 HEK293T $z = 29.5, R = 1.33$). Conversely, $R = \max_{\mathrm{ON}} / \max_{\mathrm{SB}}$ has a noisy extreme-value denominator (reaching 3.45 at $P = 0.09$ on one high-$N$ 4-mer null slice and varying between Supplementary Table S3 Parts A and B when 7-mer filtering removes ~6%–9% of events). Continuous metrics ($z$, $s_0$, phase SE) are therefore reported alongside $R$.
   - *Cohort and confounder caveats:* Human chromosome splits share donors and experiments across splits. In the 278-sample plasma cohort, phase agreed within 1.2° between Cristiano and Jiang, but amplitude shifted 1.18-fold (0.031, ~3× the estimated within-Cristiano biological SD from 16 repeat pairs) and correlated with short-fragment length (partial $r = -0.18$, $P = 0.002$). In *C. elegans*, PATCs induce strong minor-groove-in signals on naked and No-UV DNA (to −0.22 inside PATC ≥ 100 at 4-mer), and across the 39-test outside-PATC and whole-genome cross-phylum control matrix (36 worm plus 3 fly naked tests), 13 of 39 intervals lie below zero (opposite sign to chromatin) with ~0.02–0.04 library-to-library spread.

---

### Supplementary Table S1 | Single-window equal-covariance bounds and empirical cross-validation AUROC decomposition.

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

---

### Supplementary Table S2 | Null calibration, high-*N* pooled verification, injected-signal power and dyad symmetry audit.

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
| *Drosophila* S2 MNase dyad map | 0 bp (unshifted) | 428,003 | −170.4° | Palindrome *r* = 0.977 (~10° off ±180°, shift = 0) |
| Human HeLa chemical (GSE296340, test) | 0 bp (raw bigWig) | 612,876 | +145.2° | ~35° (+1 bp) offset |
| Human HeLa chemical (GSE296340, test) | −1 bp (adopted) | 612,876 | −179.8° | Restores ±180° symmetry |
| Human HeLa chemical (GSE296340, test) | −2 bp (check) | 612,876 | −144.8° | Overshoots by ~35° |

---

### Supplementary Table S3 | Development-set pan-cancer, integration, DNA damage, cfDNA and germline catalogue.

#### Part A. All 19 pan-cancer somatic mutational signatures on the development set (*M* = 5 bp, rank-12 channel)

| Signature | Map-free *z* | Map-free *R* | Map-free *P* (1,000 draws) | Map-free φ | Physical *N* (in-win) | Physical amp (*f*₀) | Physical *R* | Physical *P* (1,000 draws) | Physical φ | Disposition |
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

Counts are ~6%–9% smaller than in Part A because 7-mer conditioning requires unambiguous flanking bases across the 7-mer window and independent local control redraws.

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

#### Part C. Retroviral and DNA transposon integration arms (development set, *M* = 12 bp, rank-12 channel)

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

#### Part D. DNA damage, repair, double-strand breaks, plasma cfDNA and germline arms (development set, *M* = 6 bp for UV/DSB/cfDNA and *M* = 5 bp for germline, rank-12 channel)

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

#### Part E. 1000 Genomes development-set 16-cell Bonferroni grid (chr19 + chr22)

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

### Supplementary Table S4 | Frozen held-out validation-set replication matrix and extended test-set rank-12 versus WW/SS comparison.

#### Part A. Validation-set replication and negative-control matrix (6 chromosomes: chr4, chr6, chr12, chr14, chr18, chr21)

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

#### Part B. Extended frozen test-set physical and rank-12 versus WW/SS metrics (companion to Main Table 1)

| Arm (*M*) | Face | Phys. CI width *w* | Phys. amp (*f*₀) / *R* | Map-free *z* (r12 / WW) | Map-free *R* (r12 / WW) | Map-free *P* (r12 / WW) | Additional notes |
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
| 1000G rare non-CpG (*M* = 5) | In | — | +0.016 (signed) / 1.2 | 3.6 / 1.9 | 4.28 / 1.93 | ≤ 0.001 / 0.057 | Map-free CI width 48.6°; *P*\* = 10.44 bp |
| Plasma cfDNA IH01 (*M* = 6) | Out | 13.3° | 0.122 / 10.6 | 10.9 / 5.5 | 4.9 / 0.7 | ≤ 0.001 / ≤ 0.001 | Donor EE86274; WW/SS *R* < 2 |
| Plasma cfDNA BH01 (*M* = 6) | Out | 11.2° | 0.134 / 21.6 | 14.6 / 9.2 | 6.9 / 2.1 | ≤ 0.001 / ≤ 0.001 | Donor EE86217 |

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

### Supplementary Table S6 | Healthy plasma cfDNA population diagnostics (*D* = 278 unique base sample IDs; 294 libraries; equal *N* = 50,000 paired 5' ends/library).

Primary rows retain the single primary non-Rep library per FinaleDB base sample ID; all-294-library totals and the 16 Rep-suffixed repeat pairs are reported alongside. Both rank-12 and WW/SS yield positive $s_0$ and phase within ±30° in every sample and library.

| Cohort / Template | Unit (*D* or *L*) | Mean $s_0$ (SD) | Range $s_0$ (p05–p95) | Circular mean φ (SD) | Descriptive *R* ≥ 2 (median *R*) | Covariate & repeat diagnostics (rank-12 $s_0$) |
| :--- | ---: | :---: | :---: | :---: | :---: | :--- |
| Unique base IDs, rank-12 | 278 samples | +0.196 (0.017) | +0.169 to +0.219 | +0.7° (3.4°) | 278/278 (100.0%; 7.82) | Short len *r* = −0.45 (partial −0.18, *P* = 0.002); short frac *r* = +0.54; depth *r* = +0.14 (*P* = 0.018) |
| Unique base IDs, WW/SS | 278 samples | +0.196 (0.024) | +0.156 to +0.231 | +0.7° (5.1°) | 178/278 (64.0%; 2.28) | 278/278 positive & within ±30°; wider phase & amplitude SD |
| Cristiano unique, rank-12 | 246 base IDs | +0.200 (0.014) | +0.179 to +0.220 | +0.5° (3.3°) | 246/246 (100.0%; 7.90) | 244 CGPLH + 2 CGH IDs; short len *r* = −0.19; GC *r* = +0.03; WW/SS 166/246 ≥ 2 |
| Jiang unique, rank-12 | 32 base IDs | +0.169 (0.012) | +0.150 to +0.185 | +1.7° (4.1°) | 32/32 (100.0%; 7.09) | Cristiano/Jiang ratio 1.18× (*P* = 4.3 × 10⁻¹⁸); WW/SS 12/32 ≥ 2 |
| All streamed libraries (rank-12 / WW/SS) | 294 libraries | +0.197 (0.016) / +0.196 (0.023) | +0.169 to +0.219 | +0.6° (3.4°) / +0.7° (5.2°) | 294/294 (7.84) / 185/294 (2.25) | Includes 16 Cristiano Rep-suffixed libraries |
| Rep-suffixed repeat pairs (Cristiano) | 16 pairs | Diff mean +0.0002 (SD 0.0143) | Per-lib SD 0.0101 (RMS 0.0098) | Median \|Δφ\| 2.5° (SD 4.3°) | — | Implied biological SD within Cristiano < 0.01 (≤ 5% of mean) |
| Matched-50k human null (rank-12 / WW/SS) | 200 reps | +0.001 (0.011) / +0.002 (0.016) | −0.017 to +0.018 | Uniform (17% within ±30°) | — | Variance-calibrated exact *N* = 50,000 paired thinned pseudo-events |

---

### Supplementary Table S7 | Cross-phylum (*Drosophila* and *C. elegans*) sensitivity strata, full control matrix, nulls and post-hoc equal-depth check.

#### Part A. Primary, sensitivity, repair and exploratory contrasts (unique-site collapsed primary run, frozen mouse template, *M* = 6 bp)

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
| Human chromosome splits | 11 dev / 6 val / 5 test autosomes (`splits/human_chrom_splits.tsv`) | GRCh38, whole-147-bp valid (Umap *k*50 = 1.0, rmsk, TRF) |
| Frozen mouse ESC template | Mouse ESC H4S47C dyads (GSE82127; [10]) | mm9, 16 complex weights per mask (`weft_phase/data/mouse_esc_templates_v1.json`) |
| Human physical dyad reference | HeLa H4S47C chemical dyads (GSE296340; [11]) | GRCh38, −1 bp symmetry shift restoring ±180° |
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
| 20-TF pioneer panel | UniBind 2021 Robust DAMO (201 BEDs; [21]) | GRCh38, dominant motif width *W*, *M* = 15 bp |
| *D. melanogaster* UV CPD & S2 MNase bridge | Morledge-Hampton et al. [30] (GSE267055, S2 dyad map) | dm6, half-int WIG (`round(x−0.5)−1`), S2 MNase shift = 0, *M* = 6 bp |
| *C. elegans* UV Damage-seq, repair & (6-4)PP | Kose et al. [31] (GSE280347), PATC scorer [33] | ce11, 10-bp BED (`start + 4`), PATC < 275 primary / < 100, *M* = 6 bp |
