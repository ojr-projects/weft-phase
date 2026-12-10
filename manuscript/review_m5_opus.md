# Mode C M5 — Editorial, Rigor & Visual-Alignment Review (Claude Opus) — `weft-phase`

- **Reviewed:** `manuscript/draft.md` at `88be6b0`, under `docs/MANUSCRIPT_PROTOCOL.md` (`02ce662`).
- **Also read:**
  - `manuscript/review_m4_neon.md`, `manuscript/FIGURE_SPEC.md`, `manuscript/MANUSCRIPT_CHECKLIST.md`;
  - `docs/audit/AUDIT_LOG.md` (Steer 26, 30 and 42 definitions and their pass sign-offs), the head of `AUDIT_STATE.md`, and `LAB_NOTEBOOK.md` (withdrawal notes and the Steer 42(f) line);
  - from `results/`: `audit3_vault_summary.json`, `audit3_vault_track1/2/4.json`, `sandbox_v06_kmer_mask_robustness.json` (old and new versions diffed), `sandbox_v07_null_and_power_audit.json`, and key names in `sandbox_v04_pioneer_tfs.json`;
  - the `pilot/sandbox_v06_kmer_and_mask_robustness.py` diff, plus `grep`s of `pilot/sandbox_v0*.py` for the Steer 30(g, h) items;
  - `splits/human_chrom_splits.tsv`.
- **Not read this pass:**
  - `docs/audit/AUDIT_LOG.md` outside the three steers;
  - `KILL_REPORT.md`, `results/audit2_valdev_*.json`, `results/sandbox_v01/02/03/05/05c*.json` (relied on M4's parity check and my M2 script asserts);
  - `weft_phase/` package code and tests, `manuscript/references_seed.md`, `manuscript/outline.md`.
- **Inference:** every literature statement below marked *(inference)* is from memory and has not been checked. M6 should check it.
- **Steer tags:** `[BLOCKING]` = fix before M6; `[WORDING]` = wording or display change. Neon triages these under the salt-grain and scope filter (`manuscript/m5_triage.md`).

---

## 0. Verdict

**Minor revision, with one substantive fix (M5-1).**

The paper makes a real point and makes it honestly:
- rotational sequence inference is a pooled, set-wise problem, not a per-locus one;
- once pooled, a frozen mouse template reads human rotational phase across five unrelated biological processes without a human map;
- paired naked-DNA controls separate chromatin from sequence.

M4's numerical parity check holds up wherever I re-checked it. Specifically:
- the phase concordance of 0.2°–12.8° (median 4.6°) over the 13 physical arms;
- the 14/14 vs 8/14 map-free head-to-head, including the six arms WW/SS misses;
- both paired swap tests and their intervals;
- the refreshed Table S1B.

The one claim that does not survive contact with the committed data is the practical sample-size guidance in the Discussion. That claim is what a reader will act on.

I also made four figure changes (§4).

---

## 1. Big-picture sense, framing and real-world payoff

**M5-1 `[BLOCKING]` — The Discussion's sample-size guidance contradicts the committed power curves.**
- **Where:** `draft.md` L84 says WEFT-Phase "requir[es] roughly 5,000 or more thinned events for weak 5%–15% signals".
- **What the data show:** `results/sandbox_v07_null_and_power_audit.json` (development set, injected 10.3-bp signal, joint criterion) gives:

  | Estimator | Signal | N | Joint power |
  |---|---|---|---|
  | Map-free rank-12, M = 5 bp | 10% | 5,000 | 0.014 |
  | | | 50,000 | 0.63 |
  | | | 100,000 | 0.96 |
  | | 5% | 200,000 | 0.62 |
  | Physical overlay | 10% | 5,000 | 0.85 |
  | | 5% | 5,000 | 0.27 |
  | | | 10,000 | 0.70 |
  | | | 20,000 | 0.89 |

  M = 12 and M = 15 follow the same pattern as M = 5.
- **Why it matters:** the map-free estimator is the paper's headline method, and at the suggested N it has almost no power. A user who follows the current sentence will mostly get nulls.
- **Fix:** replace the sentence with numbers read from the JSON. For example: "in our injected-signal calibration the physical overlay reached ≥ 80% joint power at about 5,000 in-window events for a 10% modulation and about 20,000 for 5%, whereas the map-free estimator needed about 50,000–100,000 events for 10% and more than 200,000 for 5%". Cite the source as a supplementary table, either S5 or a new S7.
- **Related scoping note:** rank-12 roughly doubles the power of WW/SS at fixed N; for example, at 10% and N = 100,000 it is 0.96 vs 0.53 at M = 5. This is also the cleanest inner-mechanism-to-payoff link in the whole study.
- **Optional:** I can build this as Extended Data Fig. 2 (power vs N for rank-12, WW/SS and the physical overlay) if Neon wants it. It is not built yet, pending triage.

**M5-2 `[WORDING]` — "Doubles rotational Fisher information" is template-specific.**
- **Where:** L82 ("doubles rotational Fisher information (1.85–2.28×)") and L31.
- **Problem:** the 1.85–2.28× range is for the frozen mouse chemical-map template across M = 0–15 bp. Table 2 of the same draft shows 1.33× on the mouse MNase map and 1.40× on yeast.
- **Fix:** say "roughly doubles … for the mouse chemical-map template used here (1.85–2.28× across masks)", or cite Table 2 alongside.

**M5-3 `[WORDING]` — The mechanism in the Discussion is asserted, not tested.**
- **Where:** L82: "This cross-species transfer works because rotational DNA bending … reflects conserved histone–DNA mechanics."
- **Problem:** the study shows that the transfer works; it does not test why.
- **Fix:** "… is consistent with conserved histone–DNA bending mechanics."

**M5-4 `[WORDING]` — The Gaffney MNase concordance is overstated.**
- **Where:** L86: "every primary rotational sign and phase was … concordant with human lymphoblastoid MNase dyads (Gaffney et al., 2012)."
- **Problem:** the only committed comparison with GSE36979 is the CP1 development-set diagnostic (`pilot/cp1_g1a_steer19_and_kmer_diag.py`: SBS17b, with the HeLa and MNase curves aligning peak-for-peak). No locked-test arm was overlaid on the MNase map.
- **Fix:** "an early development-set check showed the symmetry-corrected HeLa map aligning peak-for-peak with human lymphoblastoid MNase dyads (Gaffney et al., 2012)".

**M5-5 `[WORDING]` — §2.5 opens with a negative-boundary framing that Steer 26 forbids.**
- **Where:** L74: "identified clear biological and methodological boundaries where rotational phasing does not hold or is confounded."
- **Problem:** the paragraph that follows correctly says no negative boundary is claimed, but the opening sentence asserts one.
- **Fix:** "Our falsification gates also retired several arms and exposed one confound, motif self-periodicity, …".

**M5-6 `[WORDING]` — Explain how "14 of 14" is built.**
- **Where:** the Abstract and §2.1 say the map-free template passed on 14/14 confirmed arms.
- **Problem:** that is 13 physical-overlay confirmations plus the germline arm, which is map-free by design and so passes by its own definition.
- **Fix:** add one clause: "(13 physical-overlay arms, all predicted blindly, plus the sequence-level germline arm)". The new Fig. 1g legend now says "all 14 arms confirmed on the locked test set" and draws the germline row like the others; Neon may want the same clause there, and I can add it.

**M5-7 `[WORDING]` — Literature attributions for M6 to check (inference).**
- **Where:** L15.
- **Retroviral integration phase:** the claim that integrations concentrate where the minor groove faces inward is cited to Wang et al. (2007), which I recall as an HIV integration-site/epigenomics paper, not a rotational-phase paper. Pruss et al. (1994, nucleosomal integration) or Maskell et al. (2015) are, I believe, the more direct support.
- **SBS17 aetiology:** "oxidative or 5-fluorouracil-linked (SBS17a/b)". I recall COSMIC listing SBS17 aetiology as unknown, with 5-FU exposure and oxidative damage proposed. "Proposed" or "associated with" would be safer.
- Both are inference and should go to the M6 reference check. The same caution applies to the "(oxidative/5-FU)" row labels in Fig. 2b, which I will soften if M6 agrees.

**Payoff, overall.** The three things a user gains are concrete and well evidenced:
- the dyad-shift check;
- the naked-control warning;
- map-free reading of compartments without a matched nucleosome map (germline, plasma DNA).

With M5-1 fixed, the CLI paragraph will give users an honest operating envelope.

---

## 2. Methods §4.1, Extended Data Note 1, and §2.2 compliance

- **§4.1:** PASS.
  - 120 words (counted), one paragraph.
  - Points to Extended Data Fig. 1 and Extended Data Note 1, and ends with the required transition into §4.2–4.7.
  - No audit tags or agent names in the main Methods.
- **Separation:** PASS. §4.2–4.7 read as standalone Methods.

**M5-8 `[WORDING]` — Extended Data Note 1 typography (Rule 2).**
- **Problem:** the Note backticks numbers and counts, e.g. "(`0.5182` vs. `0.5270`)" at L256 and "`0/5`" at L259.
- **Fix:** keep monospace only for file paths and repository keys; write numbers in plain text.
- **Optional:** the snake_case arm keys at L259 (`HIV1_293T_WT`, `cfDNA_Mono_160_175_Midpoint`) could become plain names with the keys left in Table S6. This is acceptable as written, because the Note exists for traceability.

**M5-9 `[WORDING]` — Extended Data Note 1 should record how Steers 26, 30 and 42 closed.**
- **Problem:** the Note ends its audit narrative at Pass 13. In `AUDIT_STATE.md` the three release-wording steers are still open, "to be verified jointly during M5 / Pass 14".
- **Fix:** once the Fable pre-release pass verifies them, add one sentence with the pass number and outcome.
- **ED Fig. 1:** it already shows them as "→ next audit". If a Pass 14 is logged, the figure picks it up automatically, because the passes are parsed and asserted.

**M5-10 `[WORDING]` — Small prose and table points.**
- "7.6-KB" (L50, L82) → "7.6-kB" (or "7.6 KB").
- Table 1, Cat. 2 puts the docking excess "+2.218" in the "Physical amp (*f*₀)" column. That column then holds two different quantities, which is a mild Steer 30(k) concern. Move the value to Notes, or rename the cell "excess +2.218 (not an amplitude)".
- L56 still carries three parentheticals in one sentence (the dev/val/test excess triple plus CI plus P). The triple is in Table S2/S3, so the sentence can keep only the locked-test value.

**§2.2 plain terminology:** I spot-checked the Abstract through §6. No `DEV`/`VAL_DEV`/`VAULT_FINAL`/`A1`/`A2`/snake_case tokens appear outside paths and CLI flags, so M4's result holds.

---

## 3. Verification of Steers 26, 30 and 42 against the release text

This is an Opus editorial verification. **Formal closure stays with the Fable auditor** (Pass 14, per `AUDIT_STATE.md`).

### Steer 26 — Track 3 negative boundary

| Requirement | Draft | Status |
|---|---|---|
| NRF1, MAX, SPI1 passing; SOX2 1.961 near-miss; FOXA1 | §2.5 L74; Table S4 | ✓ |
| Per-TF MDE, labelled *P*-criterion-only | L74, §4.6, S4 header | ✓ |
| One positive control through the same code | PFV row, L74 ("same map-free and physical-overlay statistical functions") | ✓ (after M4) |
| Control description (ratio 0.28–0.80×, |ΔPWM| ≤ 2 bits, ±2.5 kb) | §4.6 | ✓ |
| No negative boundary | L74 end; S4 caption; Fig. 2e legend | ✓, but see M5-5 for the opening sentence |
| Fig. 2e legend said "same pipeline" | **fixed this pass** (now: "same two statistical functions … checks the statistics, not the whole pipeline") | ✓ |

### Steer 30 — residual text and display items

| Item | Status |
|---|---|
| (a) null per-replicate N 454–694 / 240; pooled check | ✓ L35, S5, Fig. 1h legend |
| (b) HeLa HIV-1 pooling named; −138° | ✓ L76, S2, S3A |
| (c) SHL window fixed on development set; bootstrap proportion | ✓ L56, §4.5, Table 1, Fig. 3c |
| (d) circular CI widths | ✓ Table 1 *w* column; 1000G 48.6° |
| (e) primary mask and channel; cells tested | ✓ Table 1 *M*; 16 and 80 cells |
| (f) fixed-f0 amplitude; SBS3 P = 0.035 at k = 7 | ✓ see the v06 check below |
| (g) stale docstrings in v0.2/v0.4/v0.5/v0.6 | ✓ `grep` finds none of the quoted strings in `pilot/sandbox_v0*.py` |
| (h) silent `.get(…, 0)` defaults | ✓ one remains (`sandbox_v04` L257), and it is a real counter increment, not a silent plotting default |
| (i) withdrawn notebook lines marked | ✓ `LAB_NOTEBOOK.md` L69, 70, 86, 93, 100, 109 |
| (j) 17 Track 4 arms; *A*_rot raw units | ✓ L39, §4.4, Table S3B |
| (k) map-free and physical amplitudes never merged | ✓ L50, Fig. 2c; minor Table 1 note in M5-10 |

**Refreshed v06 run (Steer 30f):**
- The diff of `results/sandbox_v06_kmer_mask_robustness.json` at `9fc1876` against `88be6b0` shows only two changes: 30 added `approx_rel_amp_f0` fields and the `runtime_sec` value. Every pre-existing value is identical.
- The JSON is tagged `DEV_ONLY (VAL_DEV and VAULT_FINAL sealed)`. The code change is two lines in `pilot/sandbox_v06_kmer_and_mask_robustness.py`: the amplitude is computed at `F0_IDX` and divided by the same DPSS norm.
- All 30 Table S1B amplitude cells match the JSON exactly.
- SBS3 at k = 7: `p_FWER_shift_200` = 0.035, R = 1.174 ✓.
- The rerun is therefore development-set-only and changes no statistic.

**M5-11 `[WORDING]` — "stable" amplitudes needs a range.**
- **Where:** L66 says focal signatures kept "stable fixed-*f*₀ relative amplitudes".
- **What the data show:** the 7-mer/3-mer ratio is 0.93–1.25× across the eight periodic signatures. The largest rises are for SBS5 (1.23×) and SBS40 (1.25×), both later retired.
- **Fix:** quote the range ("within 0.93–1.25× between 3- and 7-mer conditioning; Figure 4b") rather than the bare word.

### Steer 42 — release wording for the locked test set

| Item | Status |
|---|---|
| (a) naked CPD weak opposite-phase, numbers stated | ✓ Abstract, L58, Table 1, Fig. 3d |
| (b) P ≤ 0.001 (1,000 draws) | ✓ throughout; 200-draw v06 values are labelled |
| (c) four separate tallies, never 11/11 | ✓ Abstract, §2.2 list, Table 1, Fig. 2d, ED Fig. 1 |
| (d) three donor amplitudes; D = 3 means no population inference | ✓ Abstract, L68, L86, Table 1, Fig. 4c |
| (e) 1000G WW/SS beside rank-12; development → test z | ✓ L70, Table 1, Fig. 4d |
| (f) notebook line for the provenance snapshot and the `AGENTS.md` edit | ✓ `LAB_NOTEBOOK.md` L222 |
| (g) figure-legibility fixes via committed scripts | not re-verified by me; AUDIT_STATE says closed at `c2cb1d2`/`cceac8a` |

---

## 4. Figure–text alignment (changes made this pass)

All changes are in deterministic scripts. Every value is read from a committed file or asserted against one. Re-rendering is byte-identical, and the main-figure canvases contain no code tokens.

1. **Fig. 2 legend fixes (requested):**
   - (a) "development set (one third of human chromosomes)" → "(11 of 22 human autosomes, 51.15% of autosomal sequence)". The values are recomputed from `splits/human_chrom_splits.tsv` and asserted.
   - (c) "The two additional plasma donors (12–13)" → "IH01 and BH01 (rows 8–9)". The row numbers now come from the panel ordering, with an assert on which arms they are.
   - (e) The PFV positive control now says it shares the two statistical functions, not "the same pipeline" (Steer 26, the same issue M4 found in the draft).
2. **Fig. 1g replaced with a held-out head-to-head plot.** This is the protocol's competitor-plot rule (§1.2, added after M2).
   - All 14 locked-test confirmations are shown, each scored by WW/SS and by rank-12 on identical events and masks, with joint-gate pass/fail.
   - Rank-12 passes 14/14 and WW/SS 8/14; both counts are asserted from the JSONs. Red labels mark SBS7d, SBS1, IH01, PFV, MLV and germline.
   - This replaces the three-arm rescue chart, which mixed a development-set point with locked-test points.
   - **Draft action (M5-12 `[WORDING]`):** L33 cites "Figure 1g" for the development-set SBS1 value R = 0.44 → 5.51. Cite Figure 4b for that value (Fig. 4b shows WW/SS missing SBS1 at M = 5 and 10 bp), and cite Figure 1g for the 14/14 vs 8/14 sentence.
3. **Fig. 4b: optional change made.** I added a column giving the fixed-10.3-bp amplitude at 7-mers divided by that at 3-mers. It is read from the refreshed `approx_rel_amp_f0`: 0.93–1.25× for the eight periodic signatures, 1.78× for SBS3 and 0.53× for MMR-deficient, both of which are noise-level amplitudes with R < 2. The legend no longer says the amplitude is not shown; it cites Table S1 for per-k values. This keeps Fig. 4b consistent with Table S1B and closes Steer 30(f) on the figure as well as in the table.
4. **ED Fig. 1:** the Mode C node now reads its stage label from `manuscript/MANUSCRIPT_CHECKLIST.md`, with contiguous ticks asserted. It currently shows "M1–M4". The pass and steer tallies are unchanged, because `docs/audit/AUDIT_LOG.md` has not changed since M2 (13 passes, 42 steers, 29 blocking / 13 wording).

**Figure–text alignment otherwise:** all other panel callouts in the draft match FIGURE_SPEC §2. Also:
- L70 cites Fig. 4e before Fig. 4d. This is harmless.
- Fig. 2a's "66 arms (two empty germline arms not drawn)" matches L39.

**Inner-mechanism and remaining-biology re-check:**
- *Mechanism:* the suite now shows the projection (Fig. 1d–f), the head-to-head on held-out data (Fig. 1g), calibration (Fig. 1h), the dyad audit (Fig. 1i) and the helical fold (Fig. 4a). The one mechanism result still only in JSON is the injected-power curve (M5-1), which is also the paper's best user-facing number. It is the candidate for Extended Data Fig. 2.
- *Biology still buried:* UV CPD repair damping (NHF1, Table S3B). Physical amplitude falls from 0.0175 at 0 h to 0.0032 at 24 h, and R from 2.66 to 0.51, while the map-free signal persists (R 3.31 → 2.54). This is a single sample per time point on the development set only, so it is too thin for a figure. One cautious sentence in §2.5 would stop it being invisible, worded as consistent with repair erasing the chromatin-coupled modulation and labelled single-sample and descriptive.

---

## 5. Summary of steers for Neon triage

| # | Tag | One line |
|---|---|---|
| M5-1 | `[BLOCKING]` | Replace the "≈5,000 events" guidance with the v07 power-curve numbers (map-free needs ~50–100k for 10%) |
| M5-2 | `[WORDING]` | "Doubles Fisher information" is for the mouse chemical template only (MNase 1.33×, yeast 1.40×) |
| M5-3 | `[WORDING]` | "works because … conserved mechanics" → "consistent with" |
| M5-4 | `[WORDING]` | Gaffney MNase concordance was a CP1 development-set check, not every primary arm |
| M5-5 | `[WORDING]` | §2.5 opening sentence implies a negative boundary |
| M5-6 | `[WORDING]` | Say that 14/14 = 13 blind physical arms + the map-free-by-design germline arm |
| M5-7 | `[WORDING]` | M6: check the Wang 2007 integration-phase citation and the SBS17 aetiology wording (inference) |
| M5-8 | `[WORDING]` | Extended Data Note 1: un-backtick numbers |
| M5-9 | `[WORDING]` | Extended Data Note 1: record how Steers 26/30/42 closed once Pass 14 logs it |
| M5-10 | `[WORDING]` | "7.6-kB"; Table 1 docking value in the amplitude column; trim L56 |
| M5-11 | `[WORDING]` | "stable amplitudes" → quote 0.93–1.25× (Fig. 4b) |
| M5-12 | `[WORDING]` | L33: cite Fig. 4b for the development-set SBS1 rescue; Fig. 1g is now the 14-arm head-to-head |
