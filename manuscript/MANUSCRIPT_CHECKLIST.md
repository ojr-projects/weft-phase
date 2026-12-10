# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`) — `WEFT-Phase`

> Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md). `AUDIT 3` (`VAULT_FINAL` single-shot confirmation) cleared in Claude Fable Pass 13 (`eb6ae29` / `7a33f1a`); zero-friction `weft-phase` CLI/package and Steers 26/30/34/42(g) closed at `c2cb1d2` / `cceac8a`.

---

## Stage Tracker (`M1`–`M7`)

- [x] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered and DOI/accession-verified (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`), synced to `02ce662` with ultra-brief ~1-paragraph **Methods §4.1** lead-in + full **`Extended Data Note 1`** and two-tier Main + Supplementary Table plan (§2.2).
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type/layout/color prescriptions), flagging the mandatory **"shape of the data" panorama panel**, inner statistical/numerical mechanism workings, remaining interesting biology audit, and exact governance/JSON inputs for mandatory `Extended Data Fig. 1` (`edfig1_governance`).
- [x] **M2 — Visual Exploration, Main Figures, Governance ED Fig & Legends (Claude Opus)** — done 2026-12-10: `figures/fig1_mechanism`, `fig2_panorama`, `fig3_paired_causal`, `fig4_cancer_cfdna_germline`, `edfig1_governance` (`.png` + `.pdf`, deterministic); scripts `scripts/plot_fig1–4.py`, `scripts/plot_edfig1_governance.py`, `scripts/figstyle_phase.py`; Section 2 of `FIGURE_SPEC.md` written. Open items for Neon: Fisher gain 1.85–2.28× (not 2.27×); Steer 30(f) f0 amplitude absent from `sandbox_v06` JSON (needs builder rerun) — see FIGURE_SPEC §2.8.
  - Main publication composites designed, built, and visually audited (`figures/`) following the `WEFT v1` composite density, chart-type variety, and CVD-safe semantic color guiderails.
  - **Mandatory "Shape of the Data" Panorama Panel:** At least one major panel displays the full permitted breadth/topography of the underlying dataset or full results-set—not just test summaries—with confirmed findings peppered/contextualized directly onto it.
  - **Inner-Mechanism Exposure & Unrepresented-Biology Audit:** Verify the figure suite exposes enough of the method's **inner statistical/numerical mechanism** (beyond black-box headline scores) and audit verified tables/JSONs so no **remaining interesting verified biology** falls out unrepresented in images.
  - **Mandatory `Extended Data Fig. 1` (`figures/edfig1_governance.pdf` + `.png` via `scripts/plot_edfig1_governance.py`)** built in round 1: swim-lane timeline (`SANDBOX/DEV → AUDIT 1 → VAL_DEV → VAULT_FINAL`), programmatically parsed audit passes & steer waffles (`assert`-verified against `docs/audit/AUDIT_LOG.md`), branching arms & closed-claim comb, pre-registered test dot ledgers, SHA256 padlocks, and data-tier seal lanes.
  - All display labels, axis titles, and legend text on main figures use **plain scientific terminology** (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens per `docs/MANUSCRIPT_PROTOCOL.md` §2.2).
  - Rich, slightly for-dummies legend rendered directly below every image in axis-label font size.
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [x] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)** — done 2026-12-10: `manuscript/draft.md` complete (Abstract, Sections 1–7, ultra-brief 120-word Methods §4.1 + full `Extended Data Note 1`, Main Tables 1–2, Supplementary Tables S1–S6, 31 DOI-verified references); refreshed `DEV`-only `sandbox_v06` run populated fixed-$f_0$ `approx_rel_amp_f0` in Table S1B (closing Steer 30f).
  - Complete draft (`manuscript/draft.md`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Prose, Tables, Typography & Terminology (`docs/MANUSCRIPT_PROTOCOL.md` §2.2):** Linear Minimap2-style prose with explicit **Main Tables + Extended/Supplementary Tables**, single body typeface (zero backtick spam), zero bold-for-emphasis in body paragraphs, and plain scientific terminology (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens in prose or main figures).
  - **Mandatory Real-Data Competitor-Improvement / Head-to-Head Plot (`02ce662`):** Satisfied on real held-out data in `Fig. 1g` (`rank-12` vs. `WW/SS` locked test-set rescues), `Fig. 4b,e`, and `Fig. 1c`.
  - **Methods §4.1 Lead-In + `Extended Data Note 1` (`02ce662`):** Ultra-brief (~1 short paragraph, ~80–120 words) Methods §4.1 lead-in pointing to `Extended Data Fig. 1` and **`Extended Data Note 1`**, with full procedural/anti-leakage/anti-sandbagging text cleanly broken out into `Extended Data Note 1` so core Methods (§4.2+) read like a standard standalone paper.
- [x] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)** — done 2026-12-10: fresh-context review written to `manuscript/review_m4_neon.md` (verdict: Minor Revision; verified all 16 JSONs). All substantive fixes integrated into `manuscript/draft.md`: Table S4 switched to fixed-$f_0$ amplitudes (`PFV = 19.1%`), Steer 26 PFV wording fixed, Steer 30(b,d,e) closed (Table 1 CI arc widths + mask radii + HeLa HIV-1 library pooling), all 13 raw-math collisions converted to inline LaTeX, 5 uncited references integrated, 2 referee-trap glosses added, dense Results §§2.3–2.5 sentences lightened. Two upstream `M5` figure items queued for Claude Opus (`Fig. 2a` legend `"one third"` → half / `51.15%`, `Fig. 2c` legend donor row numbers `12–13` → `8–9`, optional `Fig. 4b` `approx_rel_amp_f0`).
  - Fresh, clean-context Neon subagent reviews `manuscript/draft.md` for big-picture scientific sense, logical coherence, biological/clinical/methodological payoff, clean Methods §X.1 framing-vs-meat boundary, and §2.2 prose/table/terminology compliance (`manuscript/review_m4_neon.md`).
  - Substantive structural fixes integrated.
- [x] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)** — converged 2026-12-10: Opus review (`manuscript/review_m5_opus.md`: 1 `[BLOCKING]` + 11 `[WORDING]`) & figure updates (`038b704`: Fig. 1g 14-arm head-to-head, Fig. 2 legend fixes + Steer 26 wording, Fig. 4b fixed-$f_0$ amplitude ratio, ED Fig. 1 checklist parser); Neon triage (`manuscript/m5_triage.md`) integrated all 12 steers + Supplementary Table S5 Part B power matrix + NHF1 repair damping sentence into `manuscript/draft.md`. Formal Fable Pass 14 closure of Steers 26/30/42 queued alongside Opus `M6`.
  - Fable/Opus audits sense, meaning, rigor, Steers 26/30/42 closure, and visual alignment (`manuscript/review_m5_opus.md`); Opus refines/fixes figures (including `edfig1_governance` if final tallies or wording shift); narrative adjustments integrated if needed.
  - **Neon Salt-Grain & Scope Filter (`manuscript/m5_triage.md`):** Every steer triaged for fussiness/scope creep first — substantive improvements adopted, low-value pedantry pushed back transparently or flagged to O.J.R.
  - Converged draft + finalized figures locked.
- [x] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)** — *complete 2026-12-10:* Both independent reports (`manuscript/refcheck_neon.md`, `manuscript/refcheck_opus.md`) verified 31/31 DOIs, 31/31 one-to-one citations, all GEO/FinaleDB accessions, `Wang et al. (2007)` accuracy, and `0` important paywalled papers needing gathering. All converged M6 citation fixes (`R1` Li et al. 2026 *Mol. Syst. Biol.*, `R2` Maskell 2015 H2A–H2B heterodimer wording, `R3` SBS17 COSMIC precision, `R5`/`R6` Sabarinathan/Snyder placement, `R7` Hickman/Pathak metadata) plus Pass 14 Findings 1 & 3 and `Extended Data Fig. 2` cross-references folded into `manuscript/draft.md`. Ready for **Claude Opus `M6.5`** single-PDF typesetting!
  - [x] Independent Opus reference-check report (`manuscript/refcheck_opus.md`).
  - [x] Independent Neon reference-check report (`manuscript/refcheck_neon.md`).
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `None` (Neon M6 and Opus M6 agree).
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations:* `Luger et al. (1997)`, `Satchwell et al. (1986)`, `Thomson (1982)` (28/31 citations open-access & directly verified).
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus)** — *rebuilt to the §2.3 standard 2026-12-10 (on `5ca17db`); visual page audit still PENDING (not ticked).*
  - **Build:** `scripts/build_manuscript_pdf.py` reads the canonical `docs/templates/MANUSCRIPT_PREAMBLE.tex` verbatim. Fonts: Latin Modern Roman, Math and Mono. Margins are 24 mm, and figure pages use the template's 15-mm `\fullpagefigure` geometry. Leading 1.12, navy links, `pdfauthor` Oliver J. Rimington, `\preprinttitleblock` with author and date, no line numbers.
  - **Lint gate:** the §2.3 pre-typeset gate (i)–(vi), plus section order and a stricter process-token check on Results. It is oracle-tested: 12 mutations, 12 caught.
  - **Output:** `manuscript/weft_phase_manuscript.pdf`, 38 pp., byte-identical on rebuild, zero overfull boxes, zero missing glyphs. No build-provenance line under the title block (removed at O.J.R.'s request).
  - **Tables (O.J.R. polish, 2026-12-10):** column widths come from real Latin Modern glyph advances (`scripts/data/lmroman10_widths.json`, written by `scripts/make_font_widths.py`). The model was checked against LaTeX's own `\settowidth` on all 3,576 table cells: measured/predicted 0.94–1.02, and every cell fits its allotment.
    - Widths minimise table height first. Wrapped rows and wrapped row labels carry a penalty, and so do one-word overruns.
    - Relations such as *M* = 5 and *P* ≤ 0.001 never split across lines.
    - Type is 10 pt or 9 pt; 8 pt is used only if a word cannot fit at 9 pt.
    - Tables with wrapped rows get thin grey row rules.
    - Table 2's row labels and values all sit on one line, at 9 pt.
    - Figs 1–4 sit on full-width pages at the next page break after their first citation. ED Figs 1–4 open the Extended Data section before Extended Data Note 1.
    - Tables 1–2 sit in Results.
    - A per-page content scan (decompressed PDF streams) finds zero blank or orphan pages. This scan caught and fixed four blank pages around the tallest figures, an orphaned "Supplementary Material" heading and an orphaned table note.
  - **Template bugs worked around at build time (template file untouched):**
    - `amssymb` clashes with `unicode-math` (`\eth` already defined), so it is dropped;
    - Tectonic cannot resolve `Latin Modern Roman` by family name, so the same faces are loaded by file;
    - Latin Modern Roman has no Greek or sub/superscript digits, so these are taken from Latin Modern Math.
  - **Still pending:** the per-page *visual* inspection. This machine has no PDF rasterizer (poppler `pdftoppm`, Ghostscript, MuPDF), and fetching one was not permitted. O.J.R. should not start the M7 read until this audit is done.
  - Any M6 citation/wording fixes folded into the converged manuscript source first.
  - Deterministic build script (`scripts/build_manuscript_pdf.py` or `.typ`/`.tex`) compiles converged text + equations + tables + references + embedded main & Extended Data figures into one single PDF (`manuscript/weft_phase_manuscript.pdf`).
  - Claude Opus enforces §2.2 single-typeface typography (plain Roman + italic, sparing monospace, zero bold-for-emphasis in body prose) and visually audits every rendered page.
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Main Figures + `Extended Data Fig. 1` (`edfig1_governance`) (`PNG` + `PDF`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Single Typeset Manuscript PDF (`manuscript/weft_phase_manuscript.pdf`) + source (`manuscript/draft.md`) with Methods §X.1 procedural governance lead-in
    - [ ] Installable `weft-phase` Python package & CLI (already tested at `c2cb1d2`)
    - [ ] Resource Website (`N/A — skipped by default per docs/MANUSCRIPT_PROTOCOL.md §3`)
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
