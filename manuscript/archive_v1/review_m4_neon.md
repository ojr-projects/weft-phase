# Mode C `M4` Independent Big-Picture Sense Check & Audit — `weft-phase`

- **Reviewed manuscript:** `manuscript/draft.md`
- **Cross-checked against:** `docs/MANUSCRIPT_PROTOCOL.md`, `manuscript/FIGURE_SPEC.md` (§2, Claude Opus `M2`), `AUDIT_STATE.md`, `docs/audit/AUDIT_LOG.md` (Steers 26, 30, 42), and all committed JSONs in `results/` + `weft_phase/data/mouse_esc_templates_v1.json` + `splits/`
- **Reviewer stance:** Independent fresh-context Gemini Neon audit (read-only on data, code, figures, and draft)

---

## 1. Executive Verdict

**Verdict: Minor Revision (Strong scientific substance; targeted fixes required before `M5`)**

The manuscript tells a coherent, disciplined, and genuinely useful scientific story. Every headline confirmatory statistic on the locked test set (Table 1), every single-window ceiling decomposition (Table 2), and almost every development and validation-holdout cell (Supplementary Tables S1–S3, S5) matches the committed JSONs to full reported precision. Methods §4.1 is an exemplary 120-word procedural lead-in, and the main body (`L1–L206`) has zero leaked split/audit jargon.

However, independent inspection surfaced several concrete defects that will trip a careful referee or break PDF typesetting if left unfixed before `M5`:

### Top 5 Highest-Impact Improvements
1. **Fix Table S4 & Results §2.5 amplitude mismatch and Steer 26 PFV wording (`L74`, `L414–L436`):** Supplementary Table S4 and `L74` (`"amplitude 20.5%"` for PFV) report ON-band-maximum amplitudes (`approx_rel_amp_BU`) rather than fixed-*f*₀ amplitudes (`approx_rel_amp_BU_f0`, e.g., PFV = `19.1%`, YY1 = `1.0%` vs. `2.0%`, KLF4 = `7.0%` vs. `8.5%`), breaking consistency with every other table without disclosure. On `L74`, `"through the identical pipeline"` contradicts Steer 26 (PFV shares only the two statistical functions and skips BED parsing, PWM scoring, score-matched control selection, and bound/unbound imbalance).
2. **Eliminate raw Markdown subscript/superscript/brace collisions and bold vector markup in prose (`L54, 58, 76, 104–136, 186, 317, 414`):** At least 13 lines outside display-math blocks contain raw LaTeX/ASCII tokens such as `*A*_rot`, `Δ_nb`, `*x*_{i,d}(*t*)`, `**Z**_{c_i}(*f*)`, `4^*k*`, `∑_{d'}`, and `1/*N*_c + 1/*N*_n`, which render as literal underscores/braces or trigger broken italics during Markdown/PDF compilation. Methods §4.3 (`L104–L120`) also uses Markdown bold (`**P**`, `**W**`, `**Σ**`, `**w**`) inside body paragraphs; wrapping math symbols in proper inline LaTeX (`$A_{\mathrm{rot}}$`, `$\Delta_{\mathrm{nb}}$`, `$\mathbf{P}$`) resolves both rendering and §2.2 Rule 3 cleanly.
3. **Close remaining Steer 30 and Steer 42 details in tables and prose (`L50`, `L76`, `L160–L176`, `L340`, `L357`):** Add circular 95% CI angular arc widths to Table 1 (Steer 30d; four physical arms span `20.5°–35.9°`), name the pooling of 2 untreated + 6 knockdown (SON, SRRM2, double) libraries wherever HeLa HIV-1 is cited (Steer 30b), state the primary mask radius *M* and channel (`rank-12`) in Table 1 / S1 / S3 (Steer 30e), clarify `73,919 pairs` vs. `62,740 in-window` for 1000G in Table 1, and tighten `L50` `"within a few degrees"` to the exact range `0.2°–12.8°` (median `4.6°`).
4. **Fix 5 uncited references (`L217, 229, 232, 239, 241`) and preempt two referee-trap numerical juxtapositions (`L27–L29`, Table 2):** Five papers in Section 7 (`Gaffney 2012`, `Pathak 2026`, `Sabarinathan 2016`, `Xi 2010`, `Zhu 2018`) are never cited in the manuscript. Separately, explain in one clause (a) why the retired cross-spectral test is `0.518 vs. 0.527` in `L29` (multi-channel + M0 baseline logistic model) but `0.5081 vs. 0.5205` in Table 2 (standalone WW/SS feature), and (b) why empirical mouse MNase phase-unknown AUROC (`0.5247`) slightly exceeds the equal-covariance theoretical ceiling (`0.5044`) in Table 2.
5. **De-densify over-parenthesized sentences in Results §§2.3–2.5 (`L54–L76`) and remove minor code/dev leaks in Supplementary Tables S1–S5 (`L296, L315, L342`):** Several Results sentences pack 3–5 parentheticals and 11–22 numbers (`L70` contains 22 numbers in one sentence) that already live in Table 1 and Supplementary Tables S1–S4. Trimming inline tuples and scrubbing `approx_rel_amp_f0` / `p_FWER_shift_200` (`L296`), `0cce49b` (`L315`), and `Track 3` (`L342`) from S1–S5 brings full §2.2 compliance. Also carry two minor `M5` figure notes to Opus (Fig. 2a legend erroneously says `"one third"` instead of half / `51.15%`, and Fig. 4b was drawn before `sandbox_v06` was re-run with `approx_rel_amp_f0`).

---

## 2. Big-Picture Scientific Sense & Real-World Payoff

- **Narrative arc (Strong):** The structural pivot from Section 2.1 (why single-window phase-unknown detection fails via squaring loss and why prior lag-autocorrelation baselines relied on non-periodic poly(dA:dT) drift) into pooled set-wise Kirchhoff rank-12 projection works very well. It turns what could otherwise look like a failed single-locus project into a clear mathematical principle: rotational sequence inference is fundamentally a pooled statistical regime ($N\lambda$), and once pooled, exploiting all 12 dinucleotide flow-conserved eigenmodes doubles Fisher information (`1.85–2.28×`) and rescues 6 of 14 locked test-set arms where WW/SS fails.
- **Biological & methodological payoff (Clear and appropriately bounded):** A reader downloading `weft-phase` gets an immediately clear mental model of what the package does (`demo`, `scan`, `overlay`, `check-dyads`), when it works (~5,000+ thinned events for weak 5%–15% signals; zero target-species nucleosome map needed), and what traps it guards against (silent 1-bp dyad export shifts, tandem-repeat leakage, motif self-periodicity in bulk TFBS, and naked-DNA physical artifacts).
- **Two subtle conceptual rough edges worth smoothing:**
  1. *Empirical AUROC exceeding the theoretical ceiling on MNase (`L27`, Table 2):* Table 2 lists `Theoretical phase-unknown ceiling (rank-12) = 0.5044` directly above `Rank-12 rotational, phase unknown (empirical) = 0.5247` for Mouse ESC MNase. A mathematical reviewer will immediately ask how an empirical classifier beats a "Bayes-optimal ceiling." Add a one-sentence gloss in Methods §4.6 or the Table 2 caption noting that the closed-form ceiling assumes identical background covariance under nucleosome and control classes, whereas MNase dyads exhibit slight non-rotational covariance/poly(dA:dT) differences that allow a quadratic form to exceed the pure mean-shift ceiling (consistent with the non-periodic drift decomposition in §2.1).
  2. *Two different pairs of numbers for the retired cross-spectral test (`L29` vs. Table 2 `L190–L191`):* `L29` quotes `AUROC 0.518 versus 0.527, difference −0.0088`, while Table 2 gives `0.5081` vs. `0.5205`. Clarify explicitly that `0.518 vs. 0.527` comes from the pre-registered logistic model combining the composition baseline (`M0 = 0.514`) with multi-channel spectral features (`cp1_g1b_claimB.json`), whereas Table 2 isolates standalone single-feature WW/SS AUROCs (`sandbox_v02_single_window_theory.json`).

---

## 3. Methods §4.1 & `Extended Data Note 1` Separation (§2.1)

- **Methods §4.1 (`L92–L94`): PASS.**
  - Word count: **120 words** in **1 tight paragraph** (right at the ~80–120 word target).
  - Clearly states the human-PI direction, AI-assisted hillclimbing strictly inside the isolated development split, read-only independent-family audits, SHA256-locked single-execution splits, and verbatim negative/bug logs.
  - Cross-references both `Extended Data Fig. 1` and `Extended Data Note 1` and closes with the exact clean transition sentence into Sections 4.2–4.7.
- **Core Methods §§4.2–4.7 (`L96–L151`): PASS.** Reads seamlessly like a standard flagship computational biology Methods section with zero governance jargon, zero audit-pass/steer references, and zero dev-tier token leaks.
- **`Extended Data Note 1` (`L245–L263`): PASS.** Houses the full 4-control anti-leakage / anti-sandbagging record (`DEV`/`VAL_DEV`/`VAULT_FINAL`, 13 passes, 42 steers = 29 `[BLOCKING]` + 13 `[WORDING]`, Steer 8 full waiver, Steer 6 partial waiver, 58-hash lock `eab2d7cc...`, 26-test refusal suite, killed `S_cross`, withdrawn claims, validation retirements, and provenance disclosures) cleanly outside main Methods.
  - *Minor note (`L255–L262`):* In `Extended Data Note 1` item 1–4, numbered list lead-ins use bold (`**Physical Single-Shot Data Seals...:**`), which is standard for list-item headers in a standalone Note; verify at `M6.5` that PDF typesetting handles them cleanly without bolding body prose.

---

## 4. Prose, Table, Typography & Plain-Terminology Audit (§2.2)

### 4.1 Linear Prose Rhythm & Parenthetical Density (§2.2 Rule 1)
The Introduction, Section 2.1, Section 2.2, and Discussion generally read cleanly and linearly. However, **Sections 2.3–2.5** regress into heavy number-dump sentences that duplicate Table 1 and Supplementary Tables S1–S4 verbatim:
- **`L54`:** Packs 5 parentheticals and 14 numbers into one sentence (`PFV` accession, mask, phase, amp, *R*, *P*, draws, naked *N*, amp, *R*, *P*) followed by another 13-number sentence. Move exact secondary numbers (`98,256`, exact CIs, secondary *R*s) to Table 1 and keep 1–2 headline contrasts per sentence.
- **`L58`:** Packs 13 numbers into the first cellular/GM12878 sentence (`+3.09°`, `0.078`, `72.71`, `0.001`, `1,000`, `GM12878`, `GSE98025`, `2017`, `−7.20°`, `0.041`, `29.40`, `0.001`, `1,000`). Split into two clean sentences leaning on Table 1.
- **`L64`:** Stacks 4 parentheticals (`SBS7a`, `SBS7d`, `SBS7c`, `SBS1` each carrying phase + amplitude inline) right after introducing Figure 4a and Table 1. Keep the qualitative contrast and 1–2 anchor examples (`SBS7a`/`SBS1` vs. `SBS17b` at `+179.99°`), letting Table 1 carry the full 6-signature tuple.
- **`L68`:** Single sentence carries 4 parentheticals and 17 numbers listing all three cfDNA donors' phases, amplitudes, *R* values, and *P*-values. Keep the three amplitudes inline (`0.076`, `0.122`, `0.134`, required by Steer 42d) and `< 3.6°` phase spread, and let Table 1 carry the individual phases and *R*s.
- **`L70`:** Worst offender — **22 numbers inside one sentence** (`chromosomes 16 and 20; 73,919 variant–control pairs; Byrska-Bishop et al., 2022 ... z = 3.55, R = 4.28, peak period 10.44 bp, P ≤ 0.001, 1,000 draws; phase +167.2°, 95% circular CI +143.1° to −168.3°, arc width 48.6°, spanning 180°; development z = 4.88 to test z = 3.55; Figure 4d; Table 1`). Split cleanly into two crisp sentences (one on locked-test confirmation + dev-to-test *z*, one on phase + 48.6° CI arc width spanning 180°).
- **`L74`:** Second sentence carries 14 numbers and a nested parenthetical (`(among 80 tested map-free cells, ...)`). Break the 80-cell map-free detail into its own short sentence.
- **`L76`:** Packs a nested semicolon parenthetical (`(a pooled cell-matched HeLa HIV-1 descriptive arm ...)`) inside a 3-arm retirement sentence. Split into two sentences.

### 4.2 Two-Tier Table Architecture (§2.2 Rule 1)
- **Main Tables 1–2 and Supplementary Tables S1–S6:** Complete, well-organized, and properly tiered. Nothing is skipped from Supplementary Tables.
- **Specific table fixes needed:**
  1. **Table 1 (`L160–L176`):** Add circular 95% CI angular width (`w`) to the `Physical φ (95% CI)` column (or a dedicated width note for arcs > 15°, e.g., `SBS7c` `35.9°`, `GM12878` `26.7°`, `MLV` `21.5°`, `IH02` `20.5°`, `SBS1` `16.3°`, `SBS7d` `15.8°`) per Steer 30(d); add the primary mask radius *M* (`5, 6, 12 bp`) per Steer 30(e); and in row `Cat. 3` (`L174`), change `73,919 pairs` under `In-window N` to `73,919 pairs (62,740 in-win)` so the column semantics stay exact.
  2. **Table 1 (`L162, 172, 174, 175`) & Table S2 (`L326, 330, 332–337, 342, 343`) & Table S3C (`L396, 398`) & Table S4 (`L420, 430, 435, 436`):** Bold is used inside table body cells (e.g., `**Cat. 1**`, `**Fail (ii) → Retired**`, `**Yes**`). While acceptable in table cells if restrained, confirm uniform styling at `M6.5` (and consider italic or plain text for `Fail`/`Yes` cells so tables match Minimap2 restraint).
  3. **Table S1 Part B (`L296`):** Add a short clause explaining why `N (in-win)` is slightly smaller than Part A (e.g., `SBS1`: `78,183` vs. `85,418`) — because 7-mer context conditioning requires unambiguous flanking bases across the 7-mer window.
  4. **Table S3 Part A (`L351`):** Clarify the `SHL ±3.5 excess` column header as `SHL ±3.5 excess (arm alone)` and add a brief footnote noting that the cellular-minus-naked contrast cited in §2.3 (`+2.673`) equals `PFV WT (+2.578) − PFV naked (−0.095)`.
  5. **Table S4 (`L414–L436`):** Switch the `Physical amp` column to fixed-*f*₀ (`approx_rel_amp_BU_f0`) for consistency with every other table (or explicitly label the column `Physical amp (ON-band max)` if kept — switching to fixed-*f*₀ is strongly preferred so `PFV` is `19.1%` and all tables share one amplitude definition). Also check `PFV WT` `Width = 2` (`L436`): `sandbox_v04_pioneer_tfs.json` stores `is_half_int_center: true` without `dominant_motif_width`; labeling it `2 (TSD)` avoids implying a 2-bp TF motif.

### 4.3 Single Body Typeface, Zero Backtick Spam, Zero Bold-for-Emphasis & Math Rendering (§2.2 Rules 2–3)
- **Backticks in main text (`L1–L206`):** Clean and appropriately restrained! Only literal CLI commands (`weft-phase`, `weft-phase check-dyads`, `--naked`, `--dyad-shift`, `demo`, `scan`, `overlay`, `python -m unittest...`) and repository paths (`weft_phase/data/mouse_esc_templates_v1.json`, `pilot/`, `scripts/`, etc.) are backticked. Zero backticked numbers, accessions, gene names, or motif strings in main text.
  - *Minor fix in Supplementary Tables (`L296, L315`):* Remove backticked JSON field names (`approx_rel_amp_f0`, `p_FWER_shift_200`) on `L296` and commit hash (`0cce49b`) on `L315` (move commit/key references to Supplementary Table S6 / Extended Data Note 1).
- **Bold in body paragraphs (`L1–L206`):** Zero bold-for-emphasis in prose! Structured Abstract labels (`**Motivation:**`, `**Results:**`, `**Availability:**`) are explicitly permitted by §2.2 Rule 3. However, Methods §4.3 (`L104–L120`) uses raw Markdown bold (`**P**`, `**W**`, `**Q**`, `**C**`, `**C̃**`, `**I**`, `**QQ**`, `**Z**`, `**ΔZ**`, `**μ**`, `**Σ**`, `**w**`) for mathematical matrices/vectors in prose — replace with inline LaTeX (`$\mathbf{P}$`, `$\mathbf{\Sigma}$`, etc.).
- **Critical Typography Defect — Raw Underscores, Carets, and Braces Outside Math Delimiters:**
  The following 13 lines mix raw LaTeX/ASCII subscript syntax directly in Markdown prose/tables without `$...$`, which will render literal `_`, `^`, `{`, `}` characters or break italic parsing in Markdown/Pandoc/Typst/LaTeX:
  - `L54`, `L58`: `*A*_rot` → `$A_{\mathrm{rot}}$`
  - `L76`, `L317`: `Δ_nb` → `$\Delta_{\mathrm{nb}}$`
  - `L104`: `*x*_{i,d}(*t*)` → `$x_{i,d}(t)$`
  - `L106`: `diag(*w*_norm)` → `$\mathrm{diag}(w_{\mathrm{norm}})$`
  - `L112`: `**Z**_{c_i}(*f*)` → `$\mathbf{Z}_{c_i}(f)$`
  - `L120`: `max_{ON}`, `max_{SB}`, `argmax_{ON}` → `$\max_{\mathrm{ON}}$`, `$\max_{\mathrm{SB}}$`, `$\arg\max_{\mathrm{ON}}$`
  - `L126`: `4^*k*`, `∑_{d'}` → `$4^k$`, `$\sum_{d'}$`
  - `L132`: `*Z*_rate(*f*)`, `φ̂_rate`, `−arg(*Z*_rate(*f*₀))`, `Δ_nb`, `max_{ON}`, `|*Z*_rate|²`, `max_{SB}`, `*O*_perm`, `*E*_perm`, `*A*_rot`, `Re(*Z*_rate(*f*₀) exp(*i*φ_ref))` → wrap cleanly in inline LaTeX math
  - `L136`: `(1/*N*_c + 1/*N*_n) / (1/*N*'_c + 1/*N*'_n)` → `$(1/N_c + 1/N_n) / (1/N'_c + 1/N'_n)$`
  - `L186`: `λ_WW` → `$\lambda_{\mathrm{WW}}$`
  - `L414`: `*P*_{f0}` → `$P(f_0)$` (matching `L412`)

### 4.4 Plain Scientific Terminology (§2.2 Rule 4)
- **Main Text (`L1–L206`, Abstract through Main Tables 1–2): 100% CLEAN.** Programmatic regex scan confirmed **zero** occurrences of `DEV`, `VAL_DEV`, `VAULT_FINAL`, `A1`, `A2`, `Track 1–4`, `Pass N`, `Steer N`, `CP0–CP3`, `SANDBOX`, `AUDIT 1–3`, `Tier-1/2`, `F1–F3`, `G0/G1`, `v0.x`, `R_nb`, `p_FWER`, or snake_case model keys.
- **Supplementary Tables S1–S5 (`L266–L458`): 3 minor leaks to clean** (keeping repository keys exclusively in `Extended Data Note 1` and `Supplementary Table S6`):
  - `L296`: `` `approx_rel_amp_f0` `` and `` `p_FWER_shift_200` `` → plain English ("fixed-frequency relative amplitude at 10.3 bp" and "200-shift family-wise error-corrected *P*-values").
  - `L315`: ``using frozen code (`0cce49b`)`` → "using the frozen development-set estimator" (commit hash already logged in Extended Data Note 1 & ED Fig. 1).
  - `L342`: `5 Track 3 TFs` → `5 transcription factors`.
  - `L309`: `MMRd pool` vs. `L292` `MMR-deficient pool` → standardize to `MMR-deficient pool`.

### 4.5 Reference List Integrity (Section 7, `L209–L241`)
Programmatic cross-check of all 31 entries in Section 7 found **5 uncited references** (never cited anywhere in main text or Supplementary Tables):
1. `Gaffney, D. J. et al. (2012)` (`L217`) — cite at `L86` ("concordant with human lymphoblastoid MNase dyads; Gaffney et al., 2012") and in Table S6 if retained.
2. `Pathak, R. et al. (2026)` (`L229`) — cite at `L76` / Table S6 (`GSE264152`/`GSE279615` HIV-1 integration datasets).
3. `Sabarinathan, R. et al. (2016)` (`L232`) — cite in Introduction (`L15`) or §2.5 (`L74`) on TF binding and NER/mutagenesis, or remove.
4. `Xi, L. et al. (2010)` (`L239`) — cite in Table 2 (`L199`, `NuPoP-equivalent; Xi et al., 2010`) and Methods §4.6 (`L142`).
5. `Zhu, F. et al. (2018)` (`L241`) — cite in §2.5 (`L74`) on pioneer/TF-nucleosome rotational interactions, or remove.

---

## 5. Figure-Text Alignment (`draft.md` vs. `FIGURE_SPEC.md` §2)

Every panel callout (`Figure 1a–i`, `Figure 2a–e`, `Figure 3a–f`, `Figure 4a–e`, `Extended Data Fig. 1`) in `manuscript/draft.md` was verified against Claude Opus's `M2` specifications in `manuscript/FIGURE_SPEC.md` §2:

- **Figure 1 (`a–i`): ALIGNED.** All 9 panels (`1a` pipeline, `1b` ceilings, `1c` MNase baseline lollipop + `0.518 vs. 0.527`, `1d` 16-eigenvalue collapse, `1e` 4×4 dinucleotide arrows, `1f` Fisher gain `1.85–2.28×`, `1g` 3-arm rank-12 rescues, `1h` 200-rep null calibration, `1i` HeLa dyad symmetry audit) match text callouts (`L27–L35`, `L142`) and numbers exactly. Note that `draft.md` correctly adopted `1.85–2.28×` (`L31`, `L82`) per `FIGURE_SPEC.md` §2.8(1).
- **Figure 2 (`a–e`): ALIGNED IN DRAFT; ONE UPSTREAM FIGURE-LEGEND BUG FLAGGED FOR `M5`.**
  - All five panel callouts (`2a` 66-arm compass, `2b` phase ladder, `2c` physical-only amplitude ratios, `2d` funnel + 4 separate badges, `2e` TF dumbbell + PFV control) match `draft.md` (`L39–L50`, `L74`) accurately.
  - **Flag for Opus at `M5`:** In `scripts/plot_fig2.py` (`L161`) and `FIGURE_SPEC.md` (`L190`), the baked-in Figure 2a legend reads `"Every arm tested on the development set (one third of human chromosomes)"`. The development set is **11 of 22 autosomes = 51.15% (half, not one third)** of human autosomal sequence (`draft.md` `L39` and `L98` have the correct `51.15%`). Opus should fix `"one third"` → `"half"` (`51.15%`) during `M5`.
- **Figure 3 (`a–f`): ALIGNED.** All six panels (`3a` paired design, `3b` PFV/naked/MLV curves + ±36.5 bp spikes + raw `A_rot`, `3c` SHL ±3.5 forest + piggyBat, `3d` UV CPD A375/naked/GM12878 with weak opposite-phase naked annotation, `3e` polar phasors, `3f` log-log map-free vs. physical *R* showing naked `(6-4)PP` artifact) match `draft.md` (`L54–L60`) accurately.
- **Figure 4 (`a–e`): ALIGNED; ONE `M5` SYNC NOTE FOR OPUS.**
  - All five panels (`4a` helical-turn fold heatmap, `4b` 3/5/7-mer & M5/10/15 dot matrix with `SBS3` `P = 0.035, R = 1.17`, `4c` 3 healthy cfDNA donors with `1.8×` amplitude spread & `D = 3` caveat, `4d` 1000G broken spectrum + `48.6°` CI arc + WW/SS & HeLa comparisons, `4e` 16-cell Bonferroni z-grid) match `draft.md` (`L64–L70`).
  - **Note for `M5`:** `draft.md` `L70` cites `Figure 4e` before `Figure 4d` within the same paragraph — trivial, or reorder gently if convenient. More importantly, `results/sandbox_v06_kmer_mask_robustness.json` was re-run on Dec 10 to include `approx_rel_amp_f0` (now populating Table S1 Part B), whereas Fig. 4b's legend (`FIGURE_SPEC.md` §2.4 & §2.8(2)) still notes `"the 10.3-bp amplitude is not shown here"`. Draft `L66` handles this cleanly by citing `(Figure 4b)` for phase shift and `(Supplementary Table S1)` for fixed-*f*₀ amplitude; at `M5`, Opus can either leave Fig. 4b as-is (consistent with Table S1B) or add fixed-*f*₀ amplitude if desired.
- **Extended Data Fig. 1:** Matches `draft.md` (`L29`, `L41`, `L94`, `L247`, `L255`) and `Extended Data Note 1` counts exactly (13 passes, 42 steers = 29 BLOCKING / 13 WORDING, Steer 8 waived, Steer 6 partly waived, 58-hash lock `eab2d7cc...`, 51.15/25.34/23.51% splits).

---

## 6. Numerical Parity & Steer Compliance Audit

### 6.1 Programmatic JSON Cross-Check Summary
Every number in `draft.md` was checked programmatically against all 16 committed JSONs in `results/`, `weft_phase/data/mouse_esc_templates_v1.json`, and `splits/human_chrom_splits.tsv`:

| Artifact / Manuscript Section | Status | Exact Findings |
|---|---|---|
| **Table 1 & §2.2–2.4** (`audit3_vault_summary.json`, `audit3_vault_track1/2/4.json`, `audit3_vault_dyads_qc.json`) | **EXACT MATCH (with 2 wording/column notes)** | All 14 confirmed arms + PFV naked + UV CPD naked + SHL ±3.5 docking + direct swaps match JSONs to full precision (`N`, `φ`, `95% CI`, `amp_f0`, `R_nb`, `P`, `A_rot`, `drifts`, `amp ratios`, `WW/SS` vs `rank-12`, `612,876` dyads, `33.18%` mask, `+145.15° / −179.81° / −144.78°`). **Notes:** (1) `L50` `"within a few degrees"` understates the 3 largest A1–A2 differences (`SBS7c` `10.17°`, `SBS7d` `12.36°`, `GM12878` `12.75°`; full range `0.23°–12.75°`, median `4.58°`); (2) Table 1 `L174` lists `73,919 pairs` under `In-window N` (HeLa in-window *N* is `62,740`). |
| **Table 2 & §2.1** (`sandbox_v02_single_window_theory.json`, `cp1_g1b_claimB.json`, `mouse_esc_templates_v1.json`) | **EXACT MATCH (2 clarifications needed)** | All 42 cells in Table 2 match `sandbox_v02` to 4 decimals. Fisher gain from frozen templates (`7,605` bytes) is `1.8510×` (`M=12`) to `2.2843×` (`M=6`) → `1.85–2.28×` matches. `CP1 G1.B` MNase `0.51816 vs 0.52697` (`Δ = −0.00881`) matches `L29` & `L256`. **Clarifications needed:** `L29` (`0.518 vs 0.527`) vs Table 2 (`0.5081 vs 0.5205`) model difference, and MNase empirical `0.5247` > equal-covariance ceiling `0.5044`. |
| **Table S1 Part A** (`sandbox_v01_pancancer_atlas.json`) | **EXACT MATCH** | All 19 signatures × 9 numeric columns match to reported precision. |
| **Table S1 Part B** (`sandbox_v06_kmer_mask_robustness.json`) | **EXACT MATCH** | All 10 arms × `N`, `k3/5/7` *R* & fixed-*f*₀ `approx_rel_amp_f0`, `7-mer φ/P`, and `M5/10/15` rank-12 *R*(*z*) + `SBS1` WW/SS (`0.44`, `0.52`) match the updated Dec 10 JSON. Max focal 3/5/7-mer phase shifts range `0.07°–2.20°` (`0.1°–2.2°` on `L66`). |
| **Table S2** (`audit2_valdev_summary.json`, `audit2_valdev_track4.json`) | **EXACT MATCH** | All 12 primary, 9 secondary, 1 descriptive HeLa HIV-1, and F1/F2/F3 falsification rows match JSONs exactly. |
| **Table S3 Parts A–C** (`sandbox_v03_retroviral_causal.json`, `sandbox_v05_track4_atlas.json`, `sandbox_v05c_germline_1kgp.json`) | **EXACT MATCH** | All 12 Track 2 arms, 17 Track 4 arms (incl. 2 empty `AC=1`), and all 16 germline Bonferroni cells match JSONs exactly. Clarify S3A `SHL ±3.5 excess` is arm-alone (`+2.578 − (−0.095) = +2.673`). |
| **Table S4 & §2.5** (`sandbox_v04_pioneer_tfs.json`, `sandbox_v04_unibind_manifest.json`) | **MISMATCH ON AMPLITUDE DEFINITION** | **Defect (`L74`, `L416–L436`):** Table S4 `Physical amp` and `L74` (`PFV` `20.5%`) report **ON-band max** `approx_rel_amp_BU` instead of **fixed-*f*₀** `approx_rel_amp_BU_f0`! Mismatches vs. fixed-*f*₀: `FOXA1` `5.1%` vs `5.0%`; `FOXA2` `3.9%` vs `3.5%`; `GATA3` `3.6%` vs `3.0%`; `ESR1` `2.8%` vs `2.4%`; `SPI1` `5.5%` vs `5.4%`; `NR3C1` `6.9%` vs `6.0%`; `CEBPA` `5.1%` vs `4.2%`; `CEBPB` `5.1%` vs `4.9%`; `POU5F1` `5.3%` vs `5.0%`; `KLF4` `8.5%` vs `7.0%`; `TP53` `3.6%` vs `3.5%`; `ASCL1` `5.7%` vs `5.0%`; `CTCF` `3.7%` vs `3.0%`; `YY1` `2.0%` vs `1.0%`; `MYC` `5.5%` vs `5.4%`; `SP1` `3.8%` vs `3.1%`; `PFV` `20.5%` vs `19.1%`. All other S4 columns (`Nb`, `Nu`, `W`, `A1`, `MDE_80`, `R`, `P`, `φ`, 80-cell check `FOXA1`/`SOX2`, `201` BEDs) match JSONs. Also `L74` `"within 1°–4°"` for `CTCF, TP53, ESR1, YY1, CREB1` has exact diffs `3.3°, 1.0°, 3.4°, 3.7°, 4.1°` (change to `~1°–4°` or `1.0°–4.1°`). |
| **Table S5 & Methods §4.4** (`sandbox_v07_null_and_power_audit.json`, `sandbox_v01_mc_null_calibration.json`, `audit3_vault_core.py`) | **EXACT MATCH** | All 8 real-genome 200-rep null rows, synthetic oracle `0.0000000000°`, `DPSS0_COS_NORM` (`5.7297` / `5.7485`), shift-null parameters (`±[250, 500]` bp, 10-kb macro-blocks, 16 banks, 5-Mb super-blocks), and 58-hash lock `eab2d7cc...` / 26 safeguard tests match code & JSONs exactly. |

### 6.2 Open / Pre-Release Steer Compliance Audit (Steers 26, 30, 42)

| Steer & Requirement | Status in `draft.md` | Exact Line(s) & Action Needed |
|---|---|---|
| **Steer 26** (`3/20` A2 on dev, `1/13` vs `2/6`, `SOX2` `1.961 < 2.0`, `SOX2` WW/SS + `FOXA1` rank-12 out of 80 cells w/ `P*` & `P(f0)`, analytic *P*-only `MDE80`, no negative boundary, single run) | **MOSTLY PASS — 1 VIOLATION** | Counts, `SOX2`/`FOXA1` 80-cell details, `P*`/`P(f0)`, analytic *P*-only `MDE80`, single run, and `"no negative boundary"` are all cleanly honored (`L74`, `L144`, `L412–L436`). **Fix `L74`:** `"Running PFV cellular integration through the identical pipeline"` overstates parity — per Steer 26 (`AUDIT_LOG.md` L827), PFV shares only the two statistics functions and bypasses BED parsing, PWM scoring, score-matched control selection, and bound/unbound imbalance. Reword to `"Running PFV cellular integration through the same map-free and physical-overlay statistical functions as a positive control..."` (and use fixed-*f*₀ `19.1%`). |
| **Steer 30(a)** (v0.7 null per-rep *N* `454–694`; `240` in-window + high-*N* pooled check) | **PASS** | Honored at `L35` and `L442–L453`. |
| **Steer 30(b)** (`HIV1_HeLa_All_Matched`: name pooling of 2 untreated + 6 knockdown libraries + phase `−138°`) | **PARTIAL — FIX** | `L76`, `L340`, `L357` say `"pooled"` and give `−138°`, but omit that it pools **2 untreated and 6 knockdown libraries (SON, SRRM2, double)**. Add this detail at `L76` and in Tables S2/S3A. |
| **Steer 30(c)** (SHL ±3.5: window chosen on dev; *P* is bootstrap proportion) | **PASS** | Honored at `L56`, `L138`, `L173`. |
| **Steer 30(d)** (Report circular CI angular width; do not print wide arc only as two endpoints) | **PARTIAL — FIX** | Honored for 1000G (`width 48.6°` at `L70`, `L174`), and mentioned generically in Methods `L132`, **but missing from all 13 physical rows of Table 1 (`L162–L176`)** including wide arcs `SBS7c` (`35.9°`), `UV CPD GM12878` (`26.7°`), `MLV` (`21.5°`), and `IH02` (`20.5°`). Add circular arc widths in Table 1. |
| **Steer 30(e)** (Name primary mask & channel when quoting map-free gate; state cells tested) | **PARTIAL — FIX** | Honored for germline (`16` cells, `L70`/`S3C`) and TFs (`80` cells, `L74`/`S4`), and mask radii listed in Table S6, **but Table 1 (`L160–L176`) and Table S1A (`L272`) do not display the primary mask *M* per arm** (`M=5` cancer/germline, `M=6` UV/cfDNA, `M=12` retroviruses). Add a compact `*M*` column or per-category mask note in Table 1 and S1A. |
| **Steer 30(f)** (v0.6: report fixed-*f*₀ amplitude; state `SBS3` `P = 0.035` at `k = 7`) | **PASS** | Honored at `L66` and `L296–L309` (re-run `v06` fixed-*f*₀ values verified exact). |
| **Steer 30(j)** (Track 4 = 17 arms; `A_rot` raw units vs normalized `amp_f0`) | **PASS** | Honored at `L39` (15 non-empty + 2 empty = 17), `L54`, `L132`, `L366`. |
| **Steer 30(k)** (Never merge map-free & physical amplitudes) | **PASS** | Explicitly stated at `L50` and preserved across Table 1 and Figs. 2c, 3f. |
| **Steer 42(a)** (Naked UV CPD A2 is weak opposite-phase, NOT null; state exact numbers) | **PASS** | Honored at `L7`, `L58`, `L84`, `L169` (`amp 0.012, R = 3.29, P = 0.039, −175.95°`). |
| **Steer 42(b)** (Write permutation-floor *P*-values as *P* ≤ 0.001, 1,000 draws) | **PASS** | Consistently applied across Abstract, Results, Table 1, and Supplementary Tables (`L7, 45–48, 54, 56, 58, 60, 68, 70, 158–176`; `200 draws` properly noted on `L66` / `L296` for `v06`). |
| **Steer 42(c)** (Keep all 4 locked test-set tallies strictly separate; never quote `11/11`) | **PASS** | Strictly separated in Abstract (`L7`), §2.2 (`L43–L48`), and Table 1 (`L158–L176`); zero `11/11` pooling. |
| **Steer 42(d)** (cfDNA: all 3 per-donor amplitudes; no donor-level population inference at *D* = 3) | **PASS** | Honored at `L7`, `L68`, `L86`, `L171`, `L175–L176`. |
| **Steer 42(e)** (1000G: report WW/SS beside rank-12; dev → test *z*; sequence-level only) | **PASS** | Honored at `L70` and `L174` (`WW/SS R = 1.93, P = 0.057`; `z: 4.88 → 3.55`; sequence-level only; HeLa `R = 1.21, P = 0.333`). |
