# Manuscript Narrative Outline (`outline.md`) — `WEFT-Phase`

> **Stage:** Mode C `M1` (Gemini Neon).
> **Style & Governance Charter:** Follows [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md) §§2.1–2.2 (Minimap2-style linear prose, explicit two-tier Main + Supplementary Tables, single body typeface, zero bold-for-emphasis in body prose, plain scientific terminology with zero leaked internal split/code tokens, and concise Methods §X.1 procedural governance lead-in cross-referencing `Extended Data Fig. 1`).

---

## Working Title
**Map-Free Nucleosome Rotational Geometry Across Human Cancer, Retroviral Integration, DNA Damage, and Plasma Cell-Free DNA**

*(Short running title: Map-Free Nucleosome Rotational Geometry)*

---

## Structured Abstract (~220–250 words)
- **Motivation:** Rotational positioning of DNA around the histone octamer modulates somatic mutagenesis, retroviral integration, photolesion formation, and apoptotic fragmentation at a ~10.3-bp period. Standard analyses overlay genomic events onto reference nucleosome maps, which are cell-type-specific, sensitive to silent 1-bp export offsets, and unavailable for unmappable compartments such as the human germline or diverse primary tissues.
- **Results:** We first establish why phase-unknown single-window nucleosome detection hits a hard information-theoretic ceiling due to noncoherent squaring loss (and show that prior autocorrelation baselines owe most of their apparent gain on MNase maps to non-periodic poly(dA:dT) lag-5 drift). Turning to set-wise inference, we introduce **WEFT-Phase**, a map-free spectral estimator that projects masked 16-dinucleotide generalized least-squares (GLS) spectra onto a frozen mouse embryonic stem cell chemical-dyad Kirchhoff rank-12 template (`7.6 KB`, zero target-species nucleosome maps required), paired with a symmetry-audited, expectation-normalized physical dyad overlay toolkit. Under a three-split chromosome design (development, validation holdout, and single-shot locked test set), all **10 of 10** Tier-1 physical overlay arms, **1 of 1** replicated Tier-2 somatic arm (`SBS7c`), and structural `SHL ±3.5` retroviral docking (`PFV` cellular minus naked) confirmed on the locked test set (`p_FWER <= 0.001`, 1,000 draws; max phase drift `9.6°`; all 10 Tier-1 arms also passing map-free cross-species prediction). Paired cellular-versus-naked controls establish direct chromatin specificity for `PFV` integration and UV cyclobutane pyrimidine dimers (while revealing a weak opposite-phase signal in naked UV DNA and an intrinsic naked-DNA artifact in `(6-4)` photoproducts). Three healthy plasma cell-free DNA donors independently replicate minor-groove-out 5'-end cleavage phasing (`1.8×` amplitude spread, phases within `4°`), and map-free rank-12 projection detects minor-groove-in periodicity in rare non-CpG human germline variants where somatic HeLa dyad overlays are null. Equally, our falsification protocol retired phase-invariant single-window detection, bulk steady-state transcription factor binding sites (where raw periodicity mirrors unbound motifs), and weak/non-replicating viral and somatic arms.
- **Availability:** Installable pure-Python CLI and API (`weft-phase`) with bundled templates and zero-download verification demo at `https://github.com/ojr-projects/weft-phase` (MIT license).

---

## 1. Introduction (~3–4 crisp paragraphs)
1. **Biological Geometry of the Nucleosome Core:** DNA wraps ~1.65 turns around the histone octamer (`147 bp`), alternating the DNA minor groove inward toward histones and outward toward solvent every ~10.3 bp (Luger 1997; Satchwell 1986; Segal 2006). This helical exposure creates opposite-phase rotational footprints across cancer mutational signatures (Pich 2018; Brown 2018), retroviral intasome docking (Wang 2007; Maskell 2015), UV photolesion formation (Mao 2016; Hu 2017; Elliott 2018), and plasma cell-free DNA fragmentation (Snyder 2016).
2. **Three Unresolved Bottlenecks in Rotational Chromatin Analysis:**
   - *Map dependence & tissue mismatch:* Physical overlays require an external cell-type-matched nucleosome map—impossible in unmappable or mixed compartments (human germline, heterogeneous primary tumors, liquid-biopsy plasma).
   - *Coordinate & context traps:* Public dyad tracks can carry silent 1-bp (`35°`) export shifts; intrinsic motif self-periodicity (e.g., `TP53` or integrase palindromes) and local `k`-mer biases can mimic chromatin phasing unless strictly masked and expectation-normalized inside the null itself; and unpaired physical overlays cannot exclude intrinsic naked-DNA sequence affinity.
   - *Limits of single-locus sequence callers:* Prior work left open whether phase-invariant spectral statistics could outperform standard baselines at the single-nucleosome level.
3. **Overview of Contributions:** (i) Information-theoretic characterization of the single-window rotational ceiling and why set-wise cross-species projection succeeds; (ii) **WEFT-Phase**, combining a masked-GLS 16-dinucleotide Kirchhoff rank-12 map-free estimator (trained solely on mouse embryonic stem cell chemical dyads, Voong 2016) with a symmetry-audited expectation-normalized physical overlay engine; (iii) single-shot locked test-set confirmation across cancer, retroviruses, UV damage, plasma cell-free DNA, and human germline variation—paired with an explicit ledger of falsified and retired hypotheses; and (iv) a zero-friction, open-source Python package (`weft-phase`) requiring no external training downloads.

---

## 2. Results (Linear Minimap2-Style Flow, Anchored to Figures 1–4 & Main Tables 1–2)

### 2.1 Single-Window Rotational Ceilings and the Map-Free Kirchhoff Rank-12 Estimator *(Figure 1; Table 2; Supplementary Table S5)*
- **Why Single-Window Phase-Unknown Detection Fails (Honest Early Falsification):** Explain the closed-form Bayes-optimal single-window rotational ceiling under unknown phase ($\text{AUROC}^*_{\text{rot}} = 1 - \frac{1}{2}e^{-\lambda/4}$) and the empirical 5-fold cross-validation decomposition on mouse chemical (`837,983` pairs), mouse same-cell MNase (`388,674` pairs), and yeast chemical (`3,644` pairs) development sets. Show that phase-invariant cross-spectral coherence (`S_cross`) failed to beat the lag-autocorrelation comparator on mouse MNase (`0.5182` vs. `0.5270`, killing our single-window branch honestly)—and expose the mechanism: asymmetric lag autocorrelation leaked non-periodic lag-5 poly(dA:dT) red noise (pure non-periodic slope `R(30) - R(5)` scored `0.5371`, while slope-balanced autocorrelation collapsed to `0.5058`).
- **Why Set-Wise Map-Free Projection Succeeds:** Pooling $N$ point events converts weak per-locus rotational signal ($\lambda \approx 0.42$–$0.51$) into high set-wise SNR ($\propto N\lambda$). Combining all 16 dinucleotides via the rank-12 Kirchhoff spectral covariance matrix boosts rotational Fisher information by `1.85–2.27×` over single-channel `WW-SS` across central exclusion masks `M = 0–15 bp`, while exact weighted-GLS orthogonal projection removes $2f_0$ mask-edge spectral leakage (`< 10^{-10}` phase error on synthetic oracles).
- **Real-Genome Calibration & Dyad Symmetry Audit:** Confirm calibrated Type-I error across `200` disjoint real-genome pseudo-event replicates (mean `454–694` events/rep; `240` in-window) and high-`N` pooled controls (Supplementary Table S5). Show how our `WW-SS` palindrome symmetry audit caught a silent `+1 bp` (`+35°`) offset in the preprint human HeLa chemical dyad map (`GSE296340`: raw `shift = 0` gave `+145.15°`; adopting `-1 bp` restored `-179.81°` on `612,876` locked test-set dyads).

### 2.2 Cross-Domain Rotational Panorama Across Four Biological Systems *(Figure 2; Table 1; Supplementary Tables S1–S4)*
- Introduce the full discovery-to-confirmation funnel across all four tested human systems on the development set (`19` cancer signatures, `10` retroviral/transposon arms, `17` damage/repair/DSB/cfDNA/germline arms, `20` transcription factors), validation holdout (`10/12` Tier-1, `3/9` Tier-2, plus three falsification tests), and single-shot locked test set.
- Highlight the central cross-species transfer result: a single frozen `7.6 KB` mouse embryonic stem cell template predicts human minor-groove-out (`~0°`) versus minor-groove-in (`~±180°`) phase blindly across all `10/10` Tier-1 locked test-set arms with zero human nucleosome maps, matching independent human HeLa chemical dyads (`max |Δφ vs. development| = 9.56°`, amplitude ratios `0.814×–1.116×`).
- Summarize the four strictly separate locked test-set tallies cleanly (referencing **Table 1**):
  1. Tier-1 physical overlay arms: **10 / 10 PASS** (all `p_FWER <= 0.001`, 1,000 draws; all `10/10` also pass map-free `A1`).
  2. Tier-2 replicated physical overlay & docking arms: `SBS7c` **1 / 1 PASS**; `PFV` `SHL ±3.5` docking **PASS**.
  3. Separate sequence-level (`A1`-only) germline arm (`1000G` rare non-CpG): **PASS**.
  4. Extended healthy plasma `cfDNA` donor replication (`IH01`, `BH01`, total `D = 3` donors): **2 / 2 PASS**.

### 2.3 Paired Causal Chromatin Specificity and Cryo-EM `SHL ±3.5` Intasome Docking *(Figure 3; Table 1; Supplementary Tables S2–S3)*
- **Retroviral Integration (`PFV` Cellular vs. Paired Deproteinized Naked DNA & `MLV`):** On the locked test set, cellular `PFV` (`M = 12 bp` masked) exhibits strong minor-groove-in rotational phasing in both map-free `A1` (`+175.7°`) and physical `A2` (`+179.2°`, amplitude `0.305`, `R_nb = 8.87`, `p_FWER <= 0.001`), whereas paired *in vitro* naked human DNA (`98,256` in-window integrations) is cleanly null (`amp = 0.008`, `R_nb = 0.50`, `p_FWER = 0.254`; direct paired swap `p <= 0.001`, 1,000 draws). `MLV` (`K562`) independently replicates minor-groove-in phasing (`-174.8°`, `amp = 0.216`, `R_nb = 11.55`, `p_FWER <= 0.001`).
- **Blind Rediscovery of the Cryo-EM `SHL ±3.5` Docking Interface:** Cellular `PFV` shows sharp symmetric enrichment spikes at `±36.5 bp` (`SHL ±3.5`) matching the H2A–H2B acidic-patch intasome-nucleosome structure (Maskell 2015), exceeding paired naked DNA by `+2.218` (`95% CI [+1.860, +2.597]`, bootstrap proportion `p <= 0.001`, 1,000 draws; window defined on development set) and absent in the non-retroviral `piggyBat` `TTAA` transposon (development set).
- **Direct UV Photolesions (`CPD` Cellular vs. Paired Naked DNA & `GM12878`) and the Naked-DNA Falsification Warning:** Cellular UV `CPD` (`GSE119249` A375) shows crisp minor-groove-out phasing (`+3.09°`, `amp = 0.078`, `R_nb = 72.71`, `p_FWER <= 0.001`, replicated in lymphoblastoid `GM12878` `GSE98025` at `-7.20°`, `amp = 0.041`, `R_nb = 29.40`). Critically, paired naked UV `CPD` DNA is *not* completely flat—it displays a weak opposite-phase signal (`amp = 0.012`, `R_nb = 3.29`, `p_FWER = 0.039`, `φ = -176.0°`)—yet cellular phasing vastly dominates in the direct paired swap (`A_rot diff = +0.515`, `p_swap <= 0.001`, 1,000 draws). Furthermore, our validation-holdout falsification test (`F3`) confirmed that naked UV `(6-4)` photoproducts (`GSE98025`) generate a strong physical `A2` signal (`amp = 0.046`, `R_nb = 11.25`, `p_FWER <= 0.001`, `φ = -176.1°`) despite failing map-free `A1` (`R_nb = 0.18`), proving empirically why unpaired overlays support *"consistent with"* rather than causal chromatin claims.

### 2.4 Opposite-Phase Cancer Mutagenesis, Healthy Plasma `cfDNA`, and Sequence-Level Germline Periodicity *(Figure 4; Table 1; Supplementary Tables S1–S3)*
- **Pan-Cancer Opposite-Phase Spectrum:** On the locked test set, UV signatures (`SBS7a`, `SBS7d`, and Tier-2 replicated `SBS7c`) and 5-methylcytosine deamination (`SBS1`, `+6.49°`, `amp = 0.086`, `R_nb = 13.87`) peak at outward-facing minor grooves (`~0°`), whereas gastric/oesophageal `SBS17a` (`+178.75°`, `amp = 0.378`) and `SBS17b` (`+179.99°`, `amp = 0.385`, `R_nb = 35.90`) lock onto exact inward-facing antiphase (`~±180°`). Development-set `3/5/7`-mer conditioning and `M = 5/10/15 bp` masking confirm amplitude/phase stability across `SBS1` and focal signatures (Supplementary Table S1)—and illustrate Kirchhoff rank-12's practical advantage: on `SBS1`, 1-channel `WW-SS` fails (`R_nb = 0.44` at `M=5`), whereas rank-12 clears `R_nb = 5.51`, `z = 6.30` (`p_FWER <= 0.001`). Flat controls (`SBS3` `p=0.035, R_nb=1.2` at `k=7`; `MMRd_pool` `p=0.78`) fail narrowband selectivity.
- **Per-Donor Replication in Healthy Plasma Cell-Free DNA (`D = 3`):** Short-fragment (`100–150 bp`) 5' cleavage ends confirm minor-groove-out phasing across all three Snyder et al. healthy donors (`IH02`: `+1.16°`, `amp = 0.076`, `R_nb = 12.23`; `IH01`: `+4.72°`, `amp = 0.122`, `R_nb = 10.64`; `BH01`: `+1.72°`, `amp = 0.134`, `R_nb = 21.62`; all `p_FWER <= 0.001`, 1,000 draws). While phases agree within `4°`, amplitudes span `1.8×`, and with `D = 3` healthy donors we explicitly report per-donor replication without donor-level population inference.
- **Map-Free Discovery Beyond Somatic Dyad Maps (`1000G` Rare Non-CpG Germline):** On locked test-set chromosomes (`chr16 + chr20`, `73,919` pairs), map-free rank-12 (`M = 5 bp`) confirms minor-groove-in periodicity in rare (`AC = 2–5`) non-CpG germline variants (`z = 3.55`, `R_nb = 4.28`, `P* = 10.44 bp`, `p_FWER <= 0.001`, 1,000 draws; `φ = +167.2°`, 95% CI `143.1°` to `-168.3°`, arc width `48.6°`; development `z = 4.88` to test `z = 3.55`). Single-channel `WW-SS` is borderline and fails the joint gate (`R_nb = 1.93`, `p_FWER = 0.057`), and overlaying the exact same variants onto somatic HeLa chemical dyads is null (`R_nb = 1.21`, `p = 0.333`)—demonstrating a biological regime where map-free rotational phasing detects germline chromatin footprints invisible to somatic reference maps.

### 2.5 Honest Negative Results, Motif Self-Periodicity Traps, and Retired Arms *(Supplementary Tables S2–S4; Extended Data Fig. 1)*
- **Bulk Steady-State Transcription Factor Binding Sites (`Track 3`):** Across 20 human TFs (13 pioneers, CTCF, 6 non-pioneers; 201 UniBind BEDs), raw periodicity in bound sites matches local score-matched unbound motifs within `1°–4°` (e.g., `CTCF`, `TP53`, `ESR1`, `YY1`). After controlling for unbound motif affinity (`r_B/U`) and masking `|t| <= 15 bp`, only `3 of 20` TFs (`SPI1`, `MAX`, `NRF1`; `1/13` pioneers vs. `2/6` non-pioneers; `SOX2` `R_nb = 1.961 < 2.0`) pass `A2` on the development set, `0 of 20` pass both `A1` and `A2` (with `FOXA1 [M15/rank12]` and `SOX2 [M15/WW-SS]` clearing `A1` among `80` tested cells), and `0 of 5` tested TFs replicate on the validation holdout (`F2`). No negative boundary is claimed (`analytic p-only MDE_80 = 4.2%–18.9%`), and bulk steady-state ChIP TFBSs were retired before the locked test set.
- **Validation-Holdout Retirements (`AUDIT 2`):** `HIV1_293T_WT` (failed narrowband selectivity `R_nb = 1.52`, `Delta_nb` lower CI `< 0`; pooled HeLa-matched `HIV-1` descriptive arm `-138°` underpowered), `cfDNA` mononucleosomal midpoints (`160–175 bp`, `Delta_nb` lower CI `< 0`), and `6` weak/underpowered Tier-2 somatic signatures (`SBS18`, `SBS5`, `SBS40`, `SBS12`, `SBS4_Lung`, `SBS4_Liver`) were retired strictly by pre-registered rules prior to unsealing the locked test set; `TOP2` DSBs (linker-enriched) and mouse `SPO11` (broadband AT hill) serve as non-rotational mechanistic contrasts.

---

## 3. Discussion (~4–5 paragraphs)
- **Why Mouse-to-Human Transfer Works:** Rotational bending mechanics (`AA/TT/TA` vs. `GG/CC/GC` and full rank-12 dinucleotide geometry) are conserved physical properties of B-DNA wrapped on eukaryotic histones, explaining why a single `7.6 KB` mouse ESC template transfers cleanly to human cancer, viral, UV, plasma, and germline events without human dyad maps.
- **Practical Researcher Workflow (`weft-phase` CLI):** How outside labs can apply `weft-phase demo / scan / overlay / check-dyads` in minutes to any BED/VCF/TSV + FASTA, catch `±1 bp` dyad shifts, and separate chromatin effects from sequence affinity via `--naked`.
- **Limitations & Honest Boundaries:** Population-level pooling requirement (`N >= 5,000` rule of thumb for moderate 5–15% signals; not a single-locus nucleosome caller); unique non-repeat euchromatic scope (`~33%` of human autosomes pass whole-147-bp masking); preprint status of `GSE296340` HeLa chemical dyads (mitigated by independent `A1` map-free agreement and LCL MNase checks); `D = 3` healthy `cfDNA` donor count precluding donor-level population inference; and why `A1` template-norm amplitudes and `A2` relative-rate amplitudes are distinct quantities on different scales.
- **Future Work:** Extending map-free rotational phasing across the Tree of Life (prokaryotic/archaeal histone-like genomes and multi-species mammalian alignments) and scaling plasma `cfDNA` to multi-donor clinical cancer cohorts (`D >= 20` donors) for donor-level biomarker inference.

---

## 4. Methods

### 4.1 Procedural Derivation, Anti-Leakage Splits, and Adversarial Audit Governance *(Mandatory Methods §X.1 Lead-In, ~350–450 words; cross-references `Extended Data Fig. 1`)*
- Concise, non-hype procedural account: PI-initiated scientific direction and prototypes → iterative mathematical/statistical hillclimbing strictly inside the isolated chromosome development set → independent read-only cross-family adversarial audits across three confirmatory gates (development freeze → validation holdout → single-shot locked test set).
- Four numbered concrete structural controls pre-empting AI-slop / Goodharting / sandbagging skepticism:
  1. Physical chromosome-level data seals (`51.15%` development / `25.34%` validation holdout / `23.51%` locked test set for human autosomes) with SHA256-locked scripts/inputs and OS-level single-execution lockfiles (`looked at once, then spent`).
  2. Cross-family read-only adversarial auditing (`13` recorded audit passes, `42` numbered steers including `[BLOCKING]` halts, `[WORDING]` refinements, and `1` PI-authorized scope waiver).
  3. Anti-sandbagging ledger of every killed branch, retired arm, withdrawn claim, and post-unblinding/pre-release provenance disclosure (`Extended Data Fig. 1`).
  4. Real-genome null calibration, oracle-fail checks, and 15-digit deterministic software parity tests.
- Clean handoff sentence into standalone core Methods §§4.2–4.7.

### 4.2 Chromosome Splits, Whole-Window Masking, and Spatial Thinning
### 4.3 Masked-Support Weighted GLS and Kirchhoff Rank-12 Template Estimation (`A1`)
### 4.4 Dyad Symmetry Audit and Expectation-Normalized Physical Overlay (`A2`)
### 4.5 Paired Cellular-versus-Naked Contrasts, `SHL ±3.5` Docking, and Circular Phase Inference
### 4.6 Single-Window Information-Theoretic Decomposition and Null Calibration
### 4.7 Datasets, Coordinate Conventions, and Software Implementation (`weft-phase`)

---

## 5. Tables Plan (Two-Tier Architecture per `docs/MANUSCRIPT_PROTOCOL.md` §2.2)
- **Table 1 (Main):** Locked Test-Set Confirmatory Outcomes Across All Four Pre-Registered Reporting Categories (strictly separate tallies; all `10` Tier-1 arms, Tier-2 `SBS7c` & `SHL ±3.5`, separate `1000G` germline `A1`-only arm with `WW-SS` beside `rank-12`, and `+2` healthy `cfDNA` donors `IH01`/`BH01` with all `3` amplitudes and `p <= 0.001 (1,000 draws)` floor notation).
- **Table 2 (Main):** Single-Window Information-Theoretic Ceilings and Empirical 5-Fold Cross-Validation Decomposition (mouse chemical, mouse MNase, yeast chemical).
- **Supplementary Table S1:** Complete Development-Set Pan-Cancer Atlas (`19` signatures) + `3/5/7`-mer & `M = 5/10/15 bp` Mask Robustness (`8+2` arms).
- **Supplementary Table S2:** Validation Holdout Replication & Falsification Matrix (`12` Tier-1, `9` Tier-2, pooled HeLa `HIV-1`, `F1`–`F3`).
- **Supplementary Table S3:** Complete Development-Set Track 2 (`10` arms) & Track 4 (`17` arms) Catalog + `1000G` 16-Cell Bonferroni Grid.
- **Supplementary Table S4:** Complete Development-Set 20-TF Pioneer vs. Non-Pioneer Atlas (`20` TFs + `PFV` positive control, `80` A1 cells with `P*` & `p_f0`, analytic p-only `MDE_80`).
- **Supplementary Table S5:** Real-Genome Pseudo-Event Null Calibration (`200` disjoint replicates, `per-rep N = 454–694; 240 in-window`), High-`N` Pooled Null Verification, Synthetic Phase/Mask Oracles, and Dyad Symmetry Audits (`-1 bp` HeLa shift).
- **Supplementary Table S6:** Public Datasets, Accessions, Coordinate Conventions, and Plain-Language-to-Repository Artifact Key Mapping.

---

## 6. Code and Data Availability & Acknowledgements
- Installable `weft-phase` package (`pip install git+https://github.com/ojr-projects/weft-phase.git`), frozen mouse ESC templates (`weft_phase/data/mouse_esc_templates_v1.json`), deterministic analysis scripts (`pilot/`), committed JSONs/manifests/raw logs (`results/`), and compact plain-language-to-repository key mapping pointing to Supplementary Table S6.
