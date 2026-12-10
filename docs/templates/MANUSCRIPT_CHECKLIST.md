# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Copy to `manuscript/MANUSCRIPT_CHECKLIST.md` once `AUDIT 3` (`VAULT_FINAL` confirmation) clears. Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../MANUSCRIPT_PROTOCOL.md).

---

## Stage Tracker (`M1`–`M7`)

- [ ] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`), including explicit placeholder for the **ultra-brief (~1-paragraph) Methods §X.1 lead-in** plus dedicated **`Extended Data Note 1`** (full procedural AI-hillclimbing & anti-leakage record).
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions), explicitly flagging which **inner statistical/numerical mechanism workings** must be exposed visually and auditing verified results for any **remaining interesting biology** worthy of figure representation, plus source audit logs and confirmatory JSON paths for mandatory `Extended Data Fig. 1` (`edfig1_governance`).
- [ ] **M2 — Visual Exploration, Main Figures, Governance ED Fig & Legends (Claude Opus)**
  - Main publication composites designed, built, and visually audited (`figures/`) following the `WEFT v1` composite density, chart-type variety, and CVD-safe semantic color guiderails.
  - **Mandatory "Shape of the Data" Panorama Panel:** At least one major panel displays the full permitted breadth/topography of the underlying dataset or full results-set—not just test summaries—with confirmed findings peppered/contextualized directly onto it (waived only if it genuinely does not apply, noted in `FIGURE_SPEC.md`).
  - **Mandatory Competitor-Improvement / Real-Data Contrast Plot (Whenever Applicable):** If the work claims to beat competitors/baselines on a task or metric, at least one main panel shows that improvement/contrast directly on the actual held-out data (with honest uncertainty/deltas).
  - **Inner-Mechanism Exposure & Unrepresented-Biology Audit:** Verify the figure suite exposes enough of the method's **inner statistical/numerical mechanism** (beyond black-box headline scores) and audit verified tables/JSONs so no **remaining interesting verified biology** falls out unrepresented in images.
  - **Mandatory `Extended Data Fig. 1` (`figures/edfig1_governance.pdf` + `.png` via `scripts/plot_edfig1_governance.py`)** built in round 1: swim-lane timeline (`SANDBOX/DEV → AUDIT 1 → VAL_DEV → VAULT_FINAL → merge/post-promotion`), programmatically parsed audit passes & steer waffles (`assert`-verified against `AUDIT_LOG*.md`), branching arms & closed-claim comb, pre-registered test dot ledgers, SHA256 padlocks, and data-tier seal lanes.
  - All display labels, axis titles, and legend text on main figures use **plain scientific terminology** (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens per `docs/MANUSCRIPT_PROTOCOL.md` §2.2).
  - Classic baked-in legend rendered directly below every image in axis-label font size (**§2.3–§2.4 `weft-phase` format:** subtle `#BDBDBD` hairline, bold `Fig. N | Title.`, optional overview line, **hanging-indent `a)` `b)` `c)`** with `0.30×lh` spacing, balanced DP anti-runt wrapping, British English, Sentence case, zero `pre-registered`/`locked test` labels, and `a)`/`b)`/`c)` on `Extended Data Fig. 1` too).
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [ ] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md` or `.tex`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Front-Matter, Structured Abstract & Process-Free Narrative (`docs/MANUSCRIPT_PROTOCOL.md` §2.3–§2.4):** Author **`Oliver J. Rimington`** included; **200–250 word (`<= 275` max) `Motivation:` / `Results:` / `Conclusion:` Abstract** (no `Availability:` abstract block); **ZERO process/governance/development-history narration in Abstract or Results** (confined strictly to Methods §4.1, `Extended Data Fig. 1`, `Extended Data Note 1`, and optionally brief Discussion); canonical hanging-indent `[1]` references (`https://doi.org/...`); British English & Sentence case everywhere; `Fig. 1a` & `Methods 4.x` cross-refs; zero `e`-notation or raw underscores; italic stats; explicit `https://github.com/ojr-projects/<repo>` URL; monotonic table order; `Extended Data Note 1 |` pipe header fitting cleanly on 1 page; zero duplicate `Figure Captions` section.
  - **Prose, Tables, Typography & Terminology (`docs/MANUSCRIPT_PROTOCOL.md` §2.2):** Linear Minimap2-style prose with explicit **Main Tables + Extended/Supplementary Tables** (never peppering exhaustive matrices into body paragraphs), single body typeface (zero backtick spam), zero bold-for-emphasis in body paragraphs, and plain scientific terminology (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens in prose or main figures).
  - **Brief Methods §X.1 Lead-In + `Extended Data Note 1`:** Methods opens with ~1 crisp paragraph (~80–120 words) pointing to `Extended Data Fig. 1` and `Extended Data Note 1`, while the full procedural AI-hillclimbing, adversarial audit, and anti-slop/Goodharting/sandbagging record lives cleanly in `Extended Data Note 1` so core Methods (§X.2+) read like a standard standalone paper.
- [ ] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviews `manuscript/draft.md` for big-picture scientific sense, logical coherence, biological/clinical/methodological payoff, ultra-brief Methods §X.1 + complete `Extended Data Note 1` separation, and §2.2 prose/table/terminology compliance (`manuscript/review_m4_neon.md`).
  - Substantive structural fixes integrated.
- [ ] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)**
  - Fable/Opus audits sense, meaning, rigor, and visual alignment (re-checking that no **inner-mechanism nuance or remaining verified biological finding** lacks visual representation); fixes/refines images (including `edfig1_governance` if final tallies or wording shift); proposes narrative adjustments if needed (`manuscript/review_m5_opus.md`).
  - **Neon Salt-Grain & Scope Filter:** Every steer triaged for fussiness/scope creep first (`manuscript/m5_triage.md`) — substantive improvements adopted, low-value pedantry pushed back transparently or flagged to O.J.R.
  - Converged draft + finalized figures locked.
- [ ] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - Independent Opus reference-check report (`manuscript/refcheck_opus.md`).
  - Independent Neon reference-check report (`manuscript/refcheck_neon.md`).
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `<list or NONE>`
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (e.g., standard intro background):* `<list>`
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus)**
  - Any M6 citation/wording fixes folded into the converged manuscript source first.
  - Build script uses canonical **classic-LaTeX `tectonic`/XeLaTeX + Latin Modern preamble** (`docs/templates/MANUSCRIPT_PREAMBLE.tex`, NO `lineno`, `pdfauthor={Oliver J. Rimington}`) and passes the **§2.3–§2.4 pre-typeset lint gate** (automatic `\busyrowsep` thin grey row rules on all multi-line Main & Supp tables, bold table headers, bold `Table N | Title.` captions, anti-runt wrapping & `xurl`/`samepage` references, British English, and clean 1-page `Extended Data Note 1 |`).
  - Deterministic build script (`scripts/build_manuscript_pdf.py` or `.typ`/`.tex`) compiles converged text + equations + tables + `Extended Data Note 1` + references + embedded main & Extended Data figures into one single PDF (`manuscript/weft_phase_manuscript.pdf`).
  - Claude Opus enforces §2.2 single-typeface typography (plain Roman + italic, sparing monospace, zero bold-for-emphasis in body prose) and visually audits every rendered page (zero clipped figures/legends, legible math, clean page breaks, page-height limits respected).
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Main Figures + `Extended Data Fig. 1` (`edfig1_governance`) (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Single Typeset Manuscript PDF (`M6.5`) + source (`Markdown`/`TeX`/`Typst`) with brief Methods §X.1 lead-in + full `Extended Data Note 1`
    - [ ] Tool / Data / Database Packaging (if applicable)
    - [ ] Resource Website *(ONLY if output is a resource requiring one; otherwise `N/A — skipped by default`)*
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
