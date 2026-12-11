# Mode C M4 Independent Review Report (v2) — `weft-phase`

- **Reviewed files:** `manuscript/draft.md` (complete, 605 lines) and `manuscript/FIGURE_SPEC.md` (Section 1 post-review addendum, L158–L201)
- **Standards checked:** `docs/MANUSCRIPT_PROTOCOL.md` (§§2.1–2.4, `af48974` whole-paper process-free & de-peppering standard), `manuscript/weft_phase_review_notes.md` (§§3–4), and direct numerical parity against `results/track5_cross_phylum_uv.json`, `results/track6_healthy_cfdna_population.json`, `results/audit3_vault_track1.json`, `results/audit3_vault_track2.json`, `results/audit3_vault_track4.json`, `results/audit3_vault_dyads_qc.json`, `results/cp1_g10_positive_control.json`, `results/sandbox_v02_single_window_theory.json`, `results/sandbox_v07_null_and_power_audit.json`, and `weft_phase/data/mouse_esc_templates_v1.json`.
- **Overall verdict:** Major upgrade over v1. Almost all scientific, statistical and framing critiques from `weft_phase_review_notes.md` are cleanly closed, and the `D = 294` healthy plasma cfDNA and cross-phylum *Drosophila* / *C. elegans* demonstrations genuinely transform the paper's map-free case. However, **five blocking/accuracy issues** and **five important readability/consistency issues** should be fixed before handing off to Claude Opus 5.5 for M2/M6.5.

---

## 1. Blocking Fixes (Accuracy, Attribution & Table Integrity)

1. **Wrong sample count in Supplementary Table S6 Part A (`77,600` → `78,546`) — `manuscript/draft.md` L556**
   - **Finding:** The row `*C. elegans* whole genome | 6-mer | 0 h Rep 1 / Rep 2 − Naked` lists `75,526 / 77,600`. In `results/track5_cross_phylum_uv.json` (`celegans_GSE280347.primary_0h_CPD_by_PATC_stratum.whole_genome.6mer`), `CPD_0h_Rep1` is `75,526` and `CPD_0h_Rep2` is **`78,546`** (`77,600` does not exist in the JSON; pooled is `77,036`).
   - **Fix:** Replace `75,526 / 77,600` with `75,526 / 78,546`.

2. **Stale Methods section cross-reference (`Methods 4.4` → `Methods 4.3`) — `manuscript/draft.md` L68**
   - **Finding:** Line 68 cites `Methods 4.4` for the five fixed held-out replication criteria (*phase, selectivity, significance, projected amplitude and amplitude stability*). After removing the old provenance §4.1 lead-in, those criteria now live in **Methods 4.3** (L204), while Methods 4.4 covers paired cellular-versus-naked swaps and SHL ±3.5 docking.
   - **Fix:** Change `Methods 4.4` → `Methods 4.3` on L68.

3. **Mixed `Descriptive R` definitions across paired rows of Table 3 — `manuscript/draft.md` L144–L148**
   - **Finding:** In Table 3's `Descriptive R` column, *D. melanogaster* Rep 1 − Naked (L144) reports `9.17 (3.79–13.84)`, which is the paired difference **`R_nb_diff`** (`9.165 [3.789, 13.84]`), unlabelled. By contrast, *D. melanogaster* Rep 2 − Naked (L145) reports `4.74 (2.14–7.56, cell)` (single-arm cellular `R_nb`, whereas `R_nb_diff = 4.265 [1.683, 6.905]`), and *C. elegans* Rep 1 and Rep 2 (L147–L148) likewise report single-arm cellular `R_nb` (`9.02 [2.83–14.38, cell]` and `4.99 [1.98–8.42, cell]`, whereas `R_nb_diff = 5.45 [1.47–6.78]` and `4.25 [1.33–8.52]`).
   - **Fix:** Standardise all four paired cross-phylum rows to the same definition—preferably paired **`R_nb_diff`** (`9.17 [3.79–13.84]`, `4.27 [1.68–6.91]`, `5.45 [1.47–6.78]`, `4.25 [1.33–8.52]`), matching every other column of those paired rows (leaving `, cell` only on the S2 physical bridge where `R_nb_diff` is not stored). Alternatively, switch L144 to cellular `9.36 (4.66–14.91, cell)` so all four rows match.

4. **Sabarinathan et al. 2016 (`[7]`) still misattributed for nucleosome UV chromatin repair — `manuscript/draft.md` L19**
   - **Finding:** `weft_phase_review_notes.md` §3.5 flagged that Sabarinathan et al. (2016, *Nature*) shows impaired NER at **transcription factor binding sites**, not nucleosome rotational UV phasing. Line 19 still cites `[7]` alone for *"modulated jointly by lesion formation and impaired nucleotide excision repair on chromatin [7]"* inside the nucleosome UV sentence.
   - **Fix:** Cite `[4–6, 19]` (or `[4–6]`) for nucleosome-modulated lesion formation and repair on chromatin. Either remove `[7]` (and renumber `[8]`–`[37]` cleanly) or move `[7]` to a clause explicitly about NER impairment at transcription factor binding sites.

5. **Inconsistent `*N*` column header and unlabelled one-sided `Swap P` in Supplementary Table S6 Part A — `manuscript/draft.md` L543–L561**
   - **Finding A:** The column header `*N* (cells / naked)` holds `n_cells / n_naked` on single-replicate rows (L545–L546, L550–L551), but holds **`Rep 1 cells / Rep 2 cells`** on all combined-replicate rows (L547–L548, L552–L556, L558–L561) and `Naked Rep 1 / No-UV Rep 2` on L557.
   - **Finding B:** Row L552 (`No-UV Rep 1 / Rep 2 − Naked`) reports `Swap P = 0.638 / 0.606`, which are **`p_swap_one_sided_gt0`** (`0.63836`, `0.60639`), whereas `p_swap_two_sided` is `0.703 / 0.772` (and Part B right below reports two-sided null rejection rates).
   - **Fix:** Change the column header to `*N*` with a one-sentence table note clarifying `cells / naked` (single-replicate rows) versus `Rep 1 / Rep 2` cells (combined rows), and either switch L552 to two-sided `0.703 / 0.772` or label the column `Swap P (1-sided > 0)`.

---

## 2. Important Fixes (Readability, Governance & Reviewer-Note Completeness)

6. **De-peppering violations in Section 2.6, Section 2.1 (L37), and Abstract (`MANUSCRIPT_PROTOCOL.md` §2.2 Rule 1 & §2.3 item 2)**
   - **Abstract (L7–L13):** 258 words (under the 275 hard ceiling, just above the 200–250 target), **but L11 alone carries 16 numeric tokens** (versus the protocol's `~3–5` headline-number guideline). Trim secondary parentheticals (`maximum drift 9.6°`, `circular SD 3.4°`, `within 8°`, etc.) down to ~225–240 words and ~5–7 load-bearing headline numbers.
   - **Section 2.6 (L129, L131, L133):** Currently the densest prose in the manuscript:
     - **L129 (plasma cfDNA):** 297 words, **64 numeric tokens (5.8/sentence)**, echoing almost every cell of Table 3 and Supplementary Table S6 Part C (CIs, SDs, min/median `R`, within ±10°/±15°, range, Mann–Whitney $P$, partial $r$).
     - **L133 (*C. elegans*):** 272 words, **52 numeric tokens (6.5/sentence)**, echoing individual replicate `s_0`, phases, PATC controls, null sample sizes/rates, repair ranges and exploratory (6-4)PP values already tabulated in Table 3 and Table S6.
     - **L131 (*Drosophila*):** 184 words, **24 numeric tokens (4.8/sentence)**.
   - **Section 2.1 (L37, L39) & Section 2.4 (L117):** L37 has 32 numeric tokens (4.6/sentence); L39 has 17 (4.2/sentence); L117 has 27 (2.5/sentence).
   - **Fix:** Split L129 and L133 into two tighter paragraphs each, retain at most 1–2 headline effect sizes per paragraph, and offload CIs, medians, replicate-by-replicate breakdowns, null $N$ ranges and secondary $P$-values to Table 3 and Supplementary Table S6.

7. **Visual contradiction on PFV `WW/SS R` in Table 2 (`2.0` vs. `< 2`) + note on `R` bootstrap CIs — `manuscript/draft.md` L81, L90, L97**
   - **Finding:** Rounding `1.992` to one decimal place prints `3.7 / 2.0` in Table 2's `Map-free R (r12 / WW)` column for PFV (L90), making WW/SS look like it passed `R ≥ 2` unless the reader checks the Notes column (`WW/SS R = 1.99`). Also, `weft_phase_review_notes.md` §3.3 requested bootstrap intervals on `R`; Table 3 provides them for Tracks 5–6, while `audit3_vault_track*.json` only stored `Delta_nb` CIs for the 14 human arms.
   - **Fix:** Print `Map-free R (r12 / WW)` to two decimals (at least for borderline rows: `3.66 / 1.99` on L90 and `4.28 / 1.93` on L97), and add one clause in Table 2's caption noting that continuous `z` and circular phase SEs quantify precision for the human test arms alongside `R`.

8. **Whole-paper `af48974` linter readiness & Table S7 `audit3_vault_*` file keys — `scripts/build_manuscript_pdf.py` & `draft.md` L590–L602**
   - **Finding:** `draft.md` itself is **clean** of process/vault/SHA256/hillclimbing/audit/Extended Data Note 1 leaks in prose (zero forbidden prose leaks!). All 7 occurrences of `audit3_vault_*.json` in Table S7 (L590, L593–L595, L597–L598, L600, L602) are wrapped in inline backticks (`` `results/audit3_vault_...json` ``), which `unprotected()` strips cleanly.
   - **Action for Opus 5.5 (`M6.5`):** The current `scripts/build_manuscript_pdf.py` has **not yet been upgraded** to `af48974`: running its existing `lint()` fails with `(v) need an 'Extended Data Note 1 | Title' heading`, `MAIN_FIGS` still omits Fig. 5, `ED_FIGS` still points to `edfig1_governance`..`edfig4`, and table columns still use `p{...}` instead of vertically centered `m{...}`. When updating `build_manuscript_pdf.py`, make sure the new whole-paper forbidden-token gate runs on `unprotected()` text (so backticked Table S7 literal filenames are exempt per §2.3 item 6) and targets workflow-audit phrases (`post-audit`, `adversarial audit`, `AUDIT [123]`, `audit pass`, `audit steer`) rather than a naive `\baudit\b` regex that would falsely trip scientific `"dyad symmetry audit"` (L41, L194, L304, L352, L354).

9. **Replicate symmetry in *C. elegans* inside-PATC controls & one leftover `"exact"` overclaim — `draft.md` L131, L133, L150, L557 & `FIGURE_SPEC.md` L190**
   - **Finding A:** Inside PATCs (`≥ 100`, 4-mer), `draft.md` (L133, L150, L557) and `FIGURE_SPEC.md` (L190) report `Naked Rep 1` (`−0.220, R = 11.1`) and `No-UV Rep 2` (`−0.218, R = 8.9`), omitting `Naked Rep 2` (`−0.052, R = 0.82`, CI spans 0; pooled naked `−0.081, R = 2.05`, CI `< 0`) and `No-UV Rep 1` (`−0.110, R = 4.38`, CI `< 0`). Showing only the stronger replicate of each pair invites a cherry-picking objection.
   - **Fix A:** Report both replicates (or pooled naked `−0.081` alongside Rep 1 `−0.220`, and both No-UV reps `−0.110 / −0.218`) in Table S6 Part A and `FIGURE_SPEC.md` L190.
   - **Finding B:** Line 131 writes *"recovered exact minor-groove-out phasing"* for *Drosophila* (`−1.9°` and `+3.5°` with 18°–29° CIs). Replace `"exact"` with `"consistent"` or `"clear"` (retaining `"exact"` solely for mathematical properties like `"exact rank 12"`).

10. **Provenance check for `109.8 Mb` (L218) and Table S1 Part B (`416,317` high-$N$ null, L319–L330)**
    - **Finding:** `109.8 Mb whole-147-bp valid` (L218) is not recorded in `results/track6_healthy_cfdna_population.json` (which records `total_window_mb: 320`). Similarly, Table S1 Part B's high-$N$ pooled null (`416,317` events) comes from `docs/audit/pass8_null_pooled_check.py` (tabulated in `docs/audit/AUDIT_LOG.md`), not from `results/sandbox_v07_null_and_power_audit.json` (the sole file listed in Table S7 L592).
    - **Fix:** Either verify/serialize the valid-base count in `track6` or phrase L218 as `320 Mb total (~34% whole-147-bp valid)` matching GRCh38 euchromatic validity; and list the high-$N$ pooled null script/output cleanly (or save its JSON under `results/` so Table S7 L592 covers Parts A–C completely without naming `pass8` or `audit`).

---

## 3. Minor Polish & `FIGURE_SPEC.md` Sync Notes

- **Bare `Table S6` citation (`draft.md` L149):** Change `(Rep 2 also null; Table S6)` → `(Rep 2 also null; Supplementary Table S6)` for cross-reference uniformity (§2.4 item 5).
- **`FIGURE_SPEC.md` Fisher gain upper bound (`1.85–2.27×` vs `1.85–2.28×`):** `weft_phase/data/mouse_esc_templates_v1.json` gives `M6 = 2.284` (`2.28×`), so `draft.md` (`1.85–2.28×`) is exact while the older Section 1 lines of `FIGURE_SPEC.md` (L21, L84) still say `2.27×`. Note `2.28×` for Opus 5.5 when refreshing `Fig. 1f`.
- **`FIGURE_SPEC.md` L190 (PATC control labels):** Explicitly label `Naked Rep 1` (`−0.220, R = 11.1`), `Naked Pooled` (`−0.081, R = 2.05`), and `No-UV Rep 1 / Rep 2` (`−0.110, R = 4.38` / `−0.218, R = 8.93`) so Opus reads the exact JSON keys cleanly.
- **M6 DOI reminder:** All 37 references `[1]`–`[37]` appear in strict first-appearance order `1..37` with zero uncited entries and `https://doi.org/10.` links; confirm live DOI resolution of the recent 2025–2026 citations (`[11]` Li 2026, `[17]` Hickman 2025, `[25]` Pathak 2026, `[30]` Morledge-Hampton 2025, `[31]` Kose 2025) during M6.

---

## 4. Verification Summary (Items Checked & Passed)

- **Numerical parity:** All 14 arms in Table 2 (`audit3_vault_track1/2/4.json`), Table 1 (`sandbox_v02_single_window_theory.json`), Table S1 Parts A/C/D (`sandbox_v07_null_and_power_audit.json`, `cp1_g10_positive_control.json`, `audit3_vault_dyads_qc.json`), Track 6 population metrics (`D = 294`, `294/294` vs `185/294`, `173/262`, `12/32`, `min R = 3.88`, `−8.5° to +10.8°`, `1.18×`, `P = 2.9 × 10⁻¹⁸`, partial `r = −0.18, P = 0.002`), and all Track 5 metrics other than the three items in §1 above match their committed JSONs.
- **Reviewer critique closure (`weft_phase_review_notes.md` §§3–4):** Closed cleanly for germline Pich 2018 framing + power (§3.1), diplomatic −1 bp HeLa + mouse/yeast unshifted controls (§3.2), continuous rank-12 metrics + all 14 WW/SS $P$-values + germline selection caveat + S2A/S2B explanation (§3.3), Methods sign-flip $P$ disclaimer + high-$N$ pooled null (§3.4), NHF1 accession + exact AI model versions (§3.5), Fig. 1c label brief, equal-covariance bound, overprecision removal, naked (6-4)PP caveat placement & hypothesis labelling, Fisher gain qualifier, shared-donor split caveat, DPSS 9.6–11.1 bp resolution limit, and *C. elegans* `"no base-pair-resolution chemical map"` phrasing (§4). Only Sabarinathan `[7]` (§3.5), Table 2 PFV `2.0` rounding / `R` CI note (§3.3), and `"exact"` on L131 remain.
- **Typography, British English & `af48974` hygiene:** Zero US-spelling leaks in non-reference prose, zero inline backticks in body prose, zero bold-for-emphasis in body paragraphs, zero computer `e`-notation, zero raw underscores outside display math/code, monotonic numbering (`Fig. 1–5`, `Extended Data Fig. 1–3`, `Table 1–3`, `Supplementary Table S1–S7`, `[1]`–`[37]`), Sentence case throughout, plain-prose `Supplementary Note 1` covering all negative results/corrections/caveats, and exact closing AI declaration (`Gemini Neon`, `Claude Fable 5.2`, `Claude Opus 5.5` under `Oliver J. Rimington`).
