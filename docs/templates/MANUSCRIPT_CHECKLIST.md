# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Copy to `manuscript/MANUSCRIPT_CHECKLIST.md` once `AUDIT 3` (`VAULT_FINAL` confirmation) clears. Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../MANUSCRIPT_PROTOCOL.md).

---

## Stage Tracker (`M1`–`M7`)

- [ ] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`), planning a clean standalone scientific paper (NO governance/vault/SHA256/AI-hillclimbing Methods lead-in and NO `Extended Data Note 1`) with only the closing **AI-assisted development declaration** at the end of `Code and Data Availability`.
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions), explicitly flagging which **inner statistical/numerical mechanism workings** must be exposed visually and auditing verified results for any **remaining interesting biology** worthy of figure representation, plus source audit logs and confirmatory JSON paths for the **repo-only** process diagram (`process_governance`).
- [ ] **M2 — Visual Exploration, Main Figures, Repo Process Diagram & Legends (Claude Opus 5.5)**
  - Main publication composites (plus any scientific Extended Data figures, starting at `Extended Data Fig. 1`) designed, built, and visually audited (`figures/`) following the `WEFT v1` composite density, chart-type variety, and CVD-safe semantic color guiderails.
  - **Mandatory "Shape of the Data" Panorama Panel:** At least one major panel displays the full permitted breadth/topography of the underlying dataset or full results-set—not just test summaries—with confirmed findings peppered/contextualized directly onto it (waived only if it genuinely does not apply, noted in `FIGURE_SPEC.md`).
  - **Mandatory Competitor-Improvement / Real-Data Contrast Plot (Whenever Applicable):** If the work claims to beat competitors/baselines on a task or metric, at least one main panel shows that improvement/contrast directly on the actual held-out data (with honest uncertainty/deltas).
  - **Inner-Mechanism Exposure & Unrepresented-Biology Audit:** Verify the figure suite exposes enough of the method's **inner statistical/numerical mechanism** (beyond black-box headline scores) and audit verified tables/JSONs so no **remaining interesting verified biology** falls out unrepresented in images.
  - **Mandatory Repository-Only Process Diagram (`figures/process_governance.pdf` + `.png` via `scripts/plot_process_governance.py`)** built in round 1: swim-lane timeline (`SANDBOX/DEV → AUDIT 1 → VAL_DEV → VAULT_FINAL → merge/post-promotion`), programmatically parsed audit passes & steer waffles (`assert`-verified against `AUDIT_LOG*.md`), branching arms & closed-claim comb, pre-registered test dot ledgers, SHA256 padlocks, and data-tier seal lanes. **Kept strictly in the repository** — NEVER embedded in the manuscript PDF, NEVER numbered `Extended Data Fig. 1`, and NEVER cited in manuscript prose.
  - All display labels, axis titles, and legend text on manuscript figures use **plain scientific terminology** (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/vault/SHA256/code tokens per `docs/MANUSCRIPT_PROTOCOL.md` §2.2).
  - Classic baked-in legend rendered directly below every image in axis-label font size (**§2.3–§2.4 `weft-phase` format:** subtle `#BDBDBD` hairline, bold `Fig. N | Title.`, optional overview line, **hanging-indent `a)` `b)` `c)`** with `0.30×lh` spacing, balanced DP anti-runt wrapping, British English, Sentence case, zero `pre-registered`/`locked test` labels, and `a)`/`b)`/`c)` on `process_governance` too).
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [ ] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md` or `.tex`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Front-Matter, Structured Abstract & Whole-Paper Process-Free Narrative (`docs/MANUSCRIPT_PROTOCOL.md` §2.3–§2.4):** Author **`Oliver J. Rimington`** included; **200–250 word (`<= 275` max) `Motivation:` / `Results:` / `Conclusion:` Abstract carrying at most `~3–5` headline numbers** (no `Availability:` abstract block); **ZERO vault, SHA256-seal, AI-hillclimbing, audit-pass/steer, or governance-ritual narration ANYWHERE in the paper** (Abstract, Intro, Results, Discussion, Methods, Code & Data Availability, figures, or tables — refer to held-out splits strictly as **frozen held-out data**, e.g., *frozen held-out validation set* / *frozen held-out test set*); canonical hanging-indent `[1]` references (`https://doi.org/...`); British English & Sentence case everywhere; `Fig. 1a` & `Methods 4.x` cross-refs; zero `e`-notation or raw underscores; italic stats; explicit `https://github.com/ojr-projects/<repo>` URL; monotonic table order; zero `Extended Data Note 1`; zero duplicate `Figure Captions` section.
  - **Prose De-Peppering, Tables, Typography & Terminology (`docs/MANUSCRIPT_PROTOCOL.md` §2.2):** **De-peppered narrative-first prose** (most sentences carry zero numbers; at most **1–2 load-bearing headline effect sizes per paragraph/claim**; zero stacked parentheticals or inline CI/$p$-value triplets; zero over-precision) with explicit **Main Tables + Extended/Supplementary Tables** (offloading CIs, secondary $p$-values, split fractions, counts, and sensitivity matrices out of prose), single body typeface (zero backtick spam), zero bold-for-emphasis in body paragraphs, and plain scientific terminology.
  - **Standalone Methods + Closing AI Declaration (`docs/MANUSCRIPT_PROTOCOL.md` §2.1):** `4. Methods` opens directly into standard scientific methods (`4.1` datasets/splits/models — NO provenance/governance lead-in). Include ONLY the concise **AI-assisted development and author responsibility** paragraph at the end of `Code and Data Availability` naming exact model versions (**Gemini Neon**, **Claude Fable 5.2**, **Claude Opus 5.5**) and **Oliver J. Rimington**.
- [ ] **M4 — Independent Big-Picture Sense & De-Peppering Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviews `manuscript/draft.md` for big-picture scientific sense, logical coherence, biological/clinical/methodological payoff, **de-peppered prose readability** (flagging and stripping any number-dense paragraphs), **zero vault/SHA256/hillclimbing/audit-process leakage anywhere in the paper**, and §2.2 prose/table/terminology compliance (`manuscript/review_m4_neon.md`).
  - Substantive structural fixes integrated.
- [ ] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon)**
  - Audits sense, meaning, rigor, **de-peppered prose readability**, whole-paper process-free hygiene, and visual alignment (re-checking that no **inner-mechanism nuance or remaining verified biological finding** lacks visual representation); Opus 5.5 fixes/refines images (and updates repo-only `process_governance` if needed); proposes narrative adjustments if needed (`manuscript/review_m5_opus.md`).
  - **Neon Salt-Grain & Scope Filter:** Every steer triaged for fussiness/scope creep first (`manuscript/m5_triage.md`) — substantive improvements adopted, low-value pedantry pushed back transparently or flagged to O.J.R.
  - Converged draft + finalized figures locked.
- [ ] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - Independent Opus reference-check report (`manuscript/refcheck_opus.md`).
  - Independent Neon reference-check report (`manuscript/refcheck_neon.md`).
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `<list or NONE>`
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (e.g., standard intro background):* `<list>`
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus 5.5)**
  - Any M6 citation/wording fixes folded into the converged manuscript source first.
  - Build script uses canonical **classic-LaTeX `tectonic`/XeLaTeX + Latin Modern preamble** (`docs/templates/MANUSCRIPT_PREAMBLE.tex`, NO `lineno`, `pdfauthor={Oliver J. Rimington}`, `\renewcommand{\tabularxcolumn}[1]{m{#1}}`) and passes the **§2.3–§2.4 whole-paper pre-typeset lint gate** (**vertical center alignment** on all Main & Supp tables [`m{...}` / `tabularxcolumn`, zero `p{...}` body columns], automatic `\busyrowsep` thin grey row rules on all multi-line Main & Supp tables, bold table headers, bold `Table N | Title.` captions, anti-runt wrapping & `xurl`/`samepage` references, British English, zero vault/SHA256/hillclimbing/audit/ED-Note-1 tokens anywhere in prose, and exact model versions in the closing AI declaration).
  - Deterministic build script (`scripts/build_manuscript_pdf.py` or `.typ`/`.tex`) compiles converged text + equations + tables + references + embedded main & scientific Extended Data figures (NEVER `process_governance`) into one single PDF (`manuscript/weft_phase_manuscript.pdf`).
  - Claude Opus 5.5 enforces §2.2 single-typeface typography (plain Roman + italic, sparing monospace, zero bold-for-emphasis in body prose) and visually audits every rendered page (zero clipped figures/legends, vertically centered table rows, legible math, clean page breaks, page-height limits respected).
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Main Figures + Scientific Extended Data Figures if any (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Repository-Only Process Diagram (`figures/process_governance.pdf` + `.png`, kept in repo, NOT in PDF)
    - [ ] Single Typeset Manuscript PDF (`M6.5`) + source (`Markdown`/`TeX`/`Typst`) with standalone Methods and closing AI declaration (exact model versions)
    - [ ] Tool / Data / Database Packaging (if applicable)
    - [ ] Resource Website *(ONLY if output is a resource requiring one; otherwise `N/A — skipped by default`)*
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
