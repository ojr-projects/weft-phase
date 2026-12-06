# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Copy to `manuscript/MANUSCRIPT_CHECKLIST.md` once `AUDIT 3` (`VAULT_FINAL` confirmation) clears. Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../MANUSCRIPT_PROTOCOL.md).

---

## Stage Tracker (`M1`–`M7`)

- [ ] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`).
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions).
- [ ] **M2 — Visual Exploration, Figures & Legends (Claude Opus)**
  - Opus explores, constructs, and visually audits figures (`figures/`).
  - Rich, slightly for-dummies legend rendered directly below each image in axis-label font size.
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [ ] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md` or `.tex`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
- [ ] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviews `manuscript/draft.md` for big-picture scientific sense, logical coherence, and whether the biological/clinical/methodological target & real-world payoff truly land (`manuscript/review_m4_neon.md`).
  - Substantive structural fixes integrated.
- [ ] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)**
  - Fable/Opus audits sense, meaning, rigor, and visual alignment; fixes/refines images; proposes narrative adjustments if needed (`manuscript/review_m5_opus.md`).
  - **Neon Salt-Grain & Scope Filter:** Every steer triaged for fussiness/scope creep first (`manuscript/m5_triage.md`) — substantive improvements adopted, low-value pedantry pushed back transparently or flagged to O.J.R.
  - Converged draft + finalized figures locked.
- [ ] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - Independent Opus reference-check report (`manuscript/refcheck_opus.md`).
  - Independent Neon reference-check report (`manuscript/refcheck_neon.md`).
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `<list or NONE>`
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (e.g., standard intro background):* `<list>`
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Figures (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Final Manuscript (`PDF` + source) + concise audit/process transparency summary
    - [ ] Tool / Data / Database Packaging (if applicable)
    - [ ] Resource Website *(ONLY if output is a resource requiring one; otherwise `N/A — skipped by default`)*
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
