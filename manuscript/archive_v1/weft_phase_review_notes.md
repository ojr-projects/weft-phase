# WEFT-Phase manuscript: pre-upload review notes

**Manuscript:** "Map-free nucleosome rotational geometry across human cancer, retroviral integration, DNA damage, and plasma cell-free DNA" (O. J. Rimington, 10 December 2026, 37 pages)

**Reviewer:** Claude (same model family as the study's read-only auditor, so this is not an independent review)

**Basis:** full text of the PDF, visual inspection of Figs 1-4, arithmetic rechecks from the manuscript's own tables, and a few web searches on references. No code, repository or raw data was examined.

**Status of each item:** every item below is a reviewer observation to be verified against the repository and data before acting. Items marked UNVERIFIED could not be confirmed either way.

---

## 1. Overall verdict

- No fatal flaw found. The manuscript is unusually candid about its failures.
- It is a solid, careful methods paper, not a landmark one.
- Several specific issues would draw public criticism. Most are quick to fix (Section 3).
- One additional demonstration would move it up a tier (Section 6).

## 2. Checks that passed (do not need rework)

Recomputed from the manuscript's own tables:

| Claim | Check | Result |
|---|---|---|
| Median map-free vs physical phase difference 4.6°, range 0.2°-12.8° | Table 2, 13 physical-overlay arms | Holds |
| Maximum test-vs-development phase drift 9.56° | MLV: +175.6° (dev) vs -174.8° (test) | Holds |
| Primary-arm amplitude ratios 0.814-1.116x | Table 2 vs Tables S2A / S4 | Holds |
| Plasma donors agree within 3.6°, amplitudes differ 1.8-fold | +1.2°, +4.7°, +1.7°; 0.076 to 0.134 | Holds |
| Phase-unknown ceiling 1 - ½·exp(-λ/4) | λ = 0.5060, 0.0352, 0.9196 give 0.5594, 0.5044, 0.6027 | Holds |
| Phase-known ceiling | Table values match Φ(√(λ/2)) | Holds (make the formula typography unambiguous: it is √(λ/2), not (√λ)/2) |
| Arm counts 66 / 13 / 14; validation 10 of 12 primary, 3 of 9 secondary | Tables 2, S3; Fig. 2d | Holds |
| WW/SS fails 6 of 14 arms | SBS7d, SBS1, PFV, MLV, IH01, germline | Holds |
| Rank-12 covariance | 16 dinucleotide channels minus 4 independent flow/normalisation constraints = 12 | Argument is correct |

Figures 1-4 render cleanly and are professional. One label error is noted in Section 4.

---

## 3. Fix before upload (ranked)

### 3.1 The germline "discovery" is contradicted by the manuscript's own reference 7

- **Problem:** Sections 2.4 and the abstract present rare non-CpG germline periodicity as something "somatic dyad maps miss" and as a "map-free germline discovery". Reference 7 (Pich et al. 2018, Cell) is titled "Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes" and reported germline periodicity using nucleosome maps.
- **Likely explanation of the HeLa null:** low power, not a failure of maps. The overlay had 62,740 in-window events and gave R = 1.21, P = 0.333. Table S1B gives joint power of 0.435 at 50,000 in-window events and 0.855 at 100,000 for a 2% modulation.
- **Action:**
  - Reword "maps miss it" to "this HeLa overlay was underpowered for a modulation of this size".
  - Reword "discovery" / "uncovers" to "replicates the germline periodicity of Pich et al. 2018 without a nucleosome map".
  - Cite Pich 2018 explicitly at that point and compare phase (they report minor-groove-in enrichment for germline).
  - Optional: estimate the germline physical amplitude with a confidence interval and state the power at that amplitude.

### 3.2 The -1 bp HeLa dyad correction is a public claim that someone else's deposited data is wrong

- **Problem:** Sections 2.1 and 4.4 and Fig. 1i state that the published HeLa chemical map (GSE296340) carries a "silent +1-bp export offset". The evidence is that WW/SS phase is +145.2° as published and -179.8° after a -1 bp shift.
- **Risk:** the offset could come from this pipeline's own loader (BED half-open versus 1-based coordinates, or integer versus half-integer centring, which the pipeline uses in several places).
- **Action:**
  - Trace the loader for GSE296340 line by line against the GEO file format description. Confirm the coordinate convention from the deposit's README or the paper's methods.
  - Run the same `dyad-check` on the mouse (GSE82127) and yeast (GSE36063) maps unshifted and report the phases as controls.
  - Consider whether H4S47C cleavage asymmetry or the dyad-calling convention could produce a real 1-bp centring difference.
  - Reword to "in our processing of the deposited track, a -1 bp shift restores palindromic symmetry".
  - Consider emailing the authors of reference 11 before or at upload.

### 3.3 The "14/14 versus 8/14" headline rests on a noisy gate

- **Problem:** the comparison depends on the hard threshold R ≥ 2, and R is unstable.
- **Evidence of instability:** for the same signature, same mask (M = 5 bp), same template and the same development set, map-free R differs between Table S2 Part A and Part B:

| Signature | Part A R (z) | Part B R (z) |
|---|---|---|
| SBS4 (lung) | 3.65 (2.57) | 1.26 (2.83) (flips pass/fail) |
| SBS5 | 5.80 (5.34) | 11.62 (5.94) |
| SBS7a | 16.91 (6.56) | 9.54 (7.29) |
| SBS1 | 3.67 (6.17) | 5.51 (6.30) |
| SBS12 | 27.65 (4.60) | 19.36 (4.34) |
| SBS3 | 0.80 (2.02) | 1.29 (2.36) |

- **Further signs R is heavy-tailed:** SBS7c has the highest map-free R of any test arm (22.08) with a physical amplitude of only 0.078 and physical R of 4.93; SBS12 reaches R = 27.65 at z = 4.60 with 4,156 in-window events; physical R for SBS7a goes 39 → 60 → 166 across 3/5/7-mer conditioning.
- **Threshold fragility:** WW/SS "fails" PFV at R = 1.99 and germline at R = 1.93.
- **Selection effect:** the germline arm was carried forward because rank-12 passed and WW/SS failed on the development set, so counting it as a rank-12 "rescue" is partly circular.
- **Action:**
  - Explain why Parts A and B differ (different event subsets?) and state it in the table caption.
  - Report continuous metrics side by side (z, amplitude, bootstrap interval on R) instead of pass/fail counts alone.
  - Give a bootstrap interval for R on each arm.
  - Lead the rank-12-versus-WW/SS argument with the injected-signal power comparison (10% signal, 100,000 events: 0.96 versus 0.53), which is the cleaner evidence.
  - Report WW/SS P-values for all 14 arms, not only the germline one.
  - Drop or caveat the germline arm in the head-to-head count.

### 3.4 Map-free P-values will raise eyebrows

- **Problem A, flat controls are "significant":** in Table S2A the flat control SBS3 has map-free P ≤ 0.001 (z = 2.02) and the MMR-deficient pool has P = 0.005. HIV-1 HEK293T has z = 29.5 with R = 1.33. All discrimination is therefore done by the R gate (see 3.3).
- **Problem B, z and P do not map consistently:** z = 2.02 gives P ≤ 0.001 in Table S2A, but z = 2.01 gives P = 0.032 and z = 1.97 gives P = 0.019 in the germline grid (Table S4C).
- **Problem C, calibration regime:** the pseudo-event nulls used about 450-700 events per replicate (240 in-window for the overlay), while real arms have 10⁴-10⁶ events. Small systematic biases that are invisible at N ≈ 500 can become significant at N ≈ 10⁵. The "high-N pooled check" is mentioned but no numbers are given.
- **Action:**
  - Put the high-N pooled null results in Table S1 with N and rejection rates.
  - State exactly which statistic z refers to and which P (family-wise across 13 ON-band frequencies versus single-frequency at f0), and why they can diverge.
  - Explain in the text why flat controls reach P ≤ 0.001, or fix the null if that is a calibration failure.

### 3.5 References and provenance to check by hand

- **Ref 4 (Sabarinathan et al. 2016, Nature):** this is the transcription-factor-binding / nucleotide excision repair paper. It is cited in the Introduction for nucleosome rotational UV phasing, which it does not show. Replace with Pich 2018, Brown 2018 and/or Mao 2016 there.
- **Ref 11 (Li et al. 2026, Mol Syst Biol 22(5), 738-765):** a bioRxiv preprint with this title (10.1101/2025.11.11.687715) and GEO record GSE296340 exist. The journal volume, pages and DOI are UNVERIFIED. Confirm the DOI resolves.
- **Ref 27 (Pathak et al. 2026, mBio):** UNVERIFIED. Not found by title. The nearest match is a 2024 bioRxiv preprint from the Levin lab with a different title ("The role of LEDGF in transcription is exploited by HIV-1 to position integration"). Confirm title, journal, volume and DOI.
- **Ref 17 (Hickman et al. 2025, Nat Commun):** not checked. Confirm.
- **All GEO accessions:** confirm each resolves to the dataset described (GSE97973, GSE119249, GSE98025, GSE136943, GSE84689, GSE245531, GSE264152, GSE279615, GSE71378, GSE82127, GSE36063, GSE296340).
- **NHF1 UV CPD time course (Section 2.5, Extended Data Fig. 4b):** no source or accession is listed in Table S6. Add it.
- **GitHub repository (github.com/ojr-projects/weft-phase):** UNVERIFIED. It could not be loaded during review because of a fetch-service rate limit. Confirm it is public, complete and matches the hashes cited before upload.
- **AI model names:** give exact model names and versions for the implementer and auditor.

---

## 4. Smaller fixes

- **Fig. 1c label:** the bottom bar (0.621) is labelled "dinucleotide composition". Table 1 gives stationary composition as 0.5970 on mouse MNase; 0.6209 is the phase-marginalised first-order Markov model. Fix the label or the value.
- **"Ceiling":** the mouse MNase empirical phase-unknown AUROC (0.5247) exceeds the theoretical "ceiling" (0.5044), and the empirical phase-known values slightly exceed theory on chemical maps (0.6962 versus 0.6925; 0.7586 versus 0.7511). The text explains the MNase case, but "ceiling" and "Bayes-optimal" invite a jab. Consider "equal-covariance mean-shift bound".
- **Overprecision:**
  - "SBS17b reaching +179.99°, within 0.01° of exact antiphase" sits beside a confidence interval 4.5° wide. Remove.
  - "0.0000000000°" and "to within 0.00°" for synthetic oracles read as naive. Say "to numerical precision".
  - "15-digit numerical parity" belongs in the repository, not the main text.
- **Overclaiming language:**
  - "Here we resolve all three questions".
  - Section 2.3 title "establish chromatin causality". Only 2 of 13 physical-overlay arms are paired (PFV, UV CPD A375).
  - "immediately demonstrate", "exact", "precisely".
  - The abstract hedges properly; bring section titles and Results prose into line with it.
- **Naked (6-4) photoproduct result:** it shows the expectation-normalised overlay can give R = 11-14 on histone-free DNA. That undercuts the overlay as ground truth for the 11 unpaired arms. The paper says this, but the "10/10" headline comes first. Move the caveat closer to the headline. The explanation ("higher-order sequence context beyond 4-mers") is speculation; either test it (k = 5, 7 conditioning on the naked data) or label it as speculation.
- **Fisher information gain:** the 1.85-2.28x figure is specific to the mouse chemical map on which the template was trained. Gains are 1.33x (mouse MNase) and 1.40x (yeast). Part of the chemical-map gain could reflect H4S47C cleavage sequence bias. "Roughly doubles" should always carry that qualifier.
- **Held-out chromosomes are not independent data:** the same tumours, donors and experiments supply all three splits. The design guards against analysis overfitting, not against dataset-specific artefacts. Say so once, plainly.
- **Narrowband resolution:** with a DPSS taper (NW = 1) on 147 bp, the main lobe at 10.3 bp spans roughly 9.6-11.1 bp, and the sidebands exclude 9.0-10.0 and 10.6-11.5 bp. R cannot distinguish 10.3 bp from 10.0 or 10.8 bp. State this limit.
- **House style:**
  - "7.6-kB template" uses file size as a scientific descriptor. Describe it as 16 complex weights per mask instead.
  - Internal names (VAULT_FINAL, VAL_DEV, SANDBOX, "steers", "kills") appear in Extended Data. Keep them to the traceability table.
  - Extended Data Fig. 1 shows the whole study ran 2-10 December. Expect questions; a sentence acknowledging the timescale would pre-empt them.
- **Split provenance:** SHA256 locks in the author's own repository are not external pre-registration. Do not describe them as preventing p-hacking in a stronger sense than that.

---

## 5. Vibe check: is it a good paper?

**What is good**
- The core idea is clean and real: the rank-12 argument is correct, the template transfers from mouse to human, and blind phase predictions land within about 13° of an independent map.
- The negative results are the most interesting part. The single-window ceiling, the transcription-factor motif trap and the naked (6-4) artefact are each useful to the field.
- The held-out design and the software make the work checkable.

**What holds it back**
- The biology is mostly replication of Pich 2018, Brown 2018 and Maskell 2015. The novelty is the method, and the paper sometimes dresses confirmations as findings.
- The use cases that justify "map-free" (germline, liquid biopsy, non-model genomes) are the thinnest parts: three healthy donors, one borderline germline arm, nothing non-model. Where the method is well validated, a map already exists.
- It is trying to be four papers. The density of numbers per sentence is exhausting and reads as machine-drafted. Skimming readers will miss the good parts.

**Where it sits**
- With the Section 3 fixes: a respectable preprint and a plausible fit for Bioinformatics, NAR or Genome Biology methods.

---

## 6. Specification: the demonstration that would move it up a tier

**Requirement:** add one demonstration that only this method can do, i.e. a result in a setting where no matched nucleosome map exists and the map-free estimator delivers a finding a physical overlay could not.

Two candidate forms were proposed. Either one would do.

### Option A: cancer-versus-healthy cfDNA contrast

- **Aim:** show that map-free rotational phase or amplitude of plasma cfDNA fragment ends differs between cancer patients and healthy donors, or tracks tumour fraction or tissue of origin.
- **Why it qualifies:** plasma is a mixed-tissue sample with no matched map, and the manuscript already names "multi-donor clinical cancer cohorts (D ≥ 20)" as the next step.
- **Minimum design (suggested, to be refined):**
  - At least 20 donors per group, so that inference is at donor level rather than per-donor replication.
  - Same fragment-size window (100-150 bp 5' ends) and mask (M = 6 bp) as the current healthy-donor analysis, frozen before looking.
  - Prespecified contrast (amplitude, phase, or both), with donors as the unit of resampling.
  - Control for fragment-length distribution, coverage and GC content, which differ between cancer and healthy plasma.
  - Report effect size with interval, not only a P-value.
- **Data note:** the current donors came from Snyder et al. 2016 via FinaleDB; that resource also holds cancer plasma samples. Availability and suitability of a cancer cohort are UNVERIFIED and must be checked.

### Option B: a genome with no nucleosome map at all

- **Aim:** apply the frozen mouse template to point events in a species for which no nucleosome map exists, and recover a rotational phase that can be checked some other way.
- **Why it qualifies:** the Discussion claims extension to non-model eukaryotes; nothing in the paper tests it.
- **Minimum design (suggested, to be refined):**
  - Choose a species with a reference genome, a large point-event set (polymorphisms, transposon or viral integrations, or damage maps) and no chemical or high-resolution MNase map.
  - State in advance the expected phase from the human results (for example, minor-groove-in for integration, minor-groove-out for UV lesions).
  - Include a negative-control event class and the pseudo-event null on that genome.
  - Ideally include a "pretend there is no map" species first (one where a map exists but is withheld until the end) as a bridge.
- **Caveat:** sample-size needs are high for the map-free estimator (roughly 50,000-100,000 events for a 10% signal at M = 5 bp, per Table S1B). Choose event sets accordingly.

### Either way

- Freeze the analysis and acceptance criteria before running, as for the existing held-out sets.
- Make this demonstration the last Results section and reflect it in the title/abstract claim about what "map-free" enables.

---

## 7. Suggested order of work

1. Section 3.5 reference and repository checks (cheap, and failures there are the most embarrassing).
2. Section 3.2 loader trace for the HeLa map (a loader bug would change every physical overlay).
3. Section 3.1 germline rewording.
4. Sections 3.3 and 3.4: explain R and P behaviour, add the high-N null numbers, restructure the head-to-head.
5. Section 4 wording and figure fixes.
6. Section 6 demonstration, if aiming above a methods-journal preprint.
7. One human domain reader (nucleosome or mutational-signature specialist) on Sections 3.1 and 3.2 before upload.
