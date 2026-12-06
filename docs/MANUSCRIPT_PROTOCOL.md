# Mode C — Manuscript Creation, Visual Craft & Release Protocol (`MANUSCRIPT_PROTOCOL.md`) — `WEFT-Phase`

> *Extracted verbatim in spirit and rules from `Multicollis-maximalis` governance template (`GOVERNANCE.md` §§5–7, `MANUSCRIPT_CHECKLIST.md`, `FIGURE_SPEC_TEMPLATE.md`). Governs all plotting, manuscript preparation (Stages `M1`–`M7`), and final release packaging in `WEFT-Phase` from 2026-12-06 onward.*

---

## 1. Visual Evidence & Plotting Charter

1. **Cadence (1–2 Plots per Major Stage):**
   - Generate **1–2 plots per major stage** as crisp evidence of substantial new work done (e.g., end of a major `SANDBOX` milestone, `DEV` freeze, `VAL_DEV`/`VAULT_FINAL` confirmation, and manuscript drafting).
   - **Do NOT generate busywork plots in between audit passes** (unless fixing a specific figure during Mode C manuscript iteration).
2. **Simplicity & Focus:**
   - Keep plots **simple and immediately readable**—show only the **main best findings** and decisive comparisons. Avoid cluttered multi-panel dumps.
3. **Mandatory For-Dummies Legend Below the Image:**
   - Every plot MUST include a **rich, slightly "for-dummies" explanatory legend rendered directly below the image** inside the exported figure canvas itself (not only in external markdown).
   - **Typography Rule:** The legend text MUST be rendered in a **font size equal to the axis labels** (never tiny unreadable footnotes).
   - A busy scientist or clinician glancing only at the image should immediately understand what is plotted, what the comparison/baseline is, and what the takeaway means.
4. **Clear Division of Craft (Gemini Neon vs. Claude Opus):**
   - **Gemini Neon** defines *only* the **abstract messages** the plots should convey (what scientific point must land, what baseline contrast matters, honest caveats, and where the verified data live) using [`docs/templates/FIGURE_SPEC_TEMPLATE.md`](templates/FIGURE_SPEC_TEMPLATE.md) (Section 1 only). **Neon must NOT dictate chart types, layouts, colors, or styling.**
   - **Claude Opus** has **full creative freedom** to explore and choose the best visual representations, builds the deterministic plotting scripts (`scripts/`), writes the figure descriptions + baked-in for-dummies legends, and is **fully responsible for visually auditing and reviewing all rendered plots** (opening/inspecting the exported PNG/PDF directly for zero clipping/overlap, legible axis & legend fonts, honest scales, and exact parity with verified result artifacts) before delivery.

---

## 2. Mode C — Manuscript Creation & Release Pipeline (Stages `M1`–`M7`)

Once a track/project clears `AUDIT 3` (`VAULT_FINAL` confirmation), copy [`docs/templates/MANUSCRIPT_CHECKLIST.md`](templates/MANUSCRIPT_CHECKLIST.md) into `manuscript/MANUSCRIPT_CHECKLIST.md` and execute Stages `M1`–`M7`:

| Stage | Owner(s) | Concrete Deliverable & Rules |
|---|---|---|
| **M1 — Reference Seed, Outline & Abstract Figure Purposes** | **Gemini Neon** | Gather seed reference papers (`manuscript/references_seed.md`); draft the first-draft **narrative outline** (`manuscript/outline.md`); write **abstract figure purposes/messages** (`manuscript/FIGURE_SPEC.md`, Section 1 only — what each figure must mean, NOT how to draw it). |
| **M2 — Visual Exploration, Figures & Legends** | **Claude Opus** | Freely design, build, and visually audit the figures (`figures/`); write clear **figure descriptions + rich for-dummies legends** (rendered directly below each image in axis-label font size; deliver Section 2 of `FIGURE_SPEC.md`). |
| **M3 — Full Manuscript Draft** | **Gemini Neon** | Draft the complete manuscript prose (`manuscript/draft.md` or `.tex`) explicitly anchored to the constructed figures and verified result artifacts (zero hard-coded stale numbers). |
| **M4 — Independent Big-Picture Sense Check** | **Independent Neon Review Subagent** | Spawn a fresh, clean-context Neon subagent to audit **big-picture scientific sense, logical arc, and whether the biological/clinical/methodological optimization target & real-world payoff truly land** (`manuscript/review_m4_neon.md`). Integrate substantive structural fixes. |
| **M5 — Open-Ended Editorial & Visual Back-and-Forth** | **Claude Fable/Opus ↔ Gemini Neon** | Iterative audit of sense, meaning, rigor, and visual alignment (`manuscript/review_m5_opus.md`); Opus refines/fixes figures; narrative/message reconfigured if needed. **Salt-Grain & Scope Filter (`manuscript/m5_triage.md`):** Neon reviews Fable/Opus steers for **fussiness and scope discipline first**—adopting substantive improvements while pushing back transparently on low-value pedantry or scope creep (escalating genuine disagreements to O.J.R.). |
| **M6 — Dual Independent Reference Verification** | **Independent Opus Agent + Independent Neon Agent** | Two independent reference-check agents (one Opus: `refcheck_opus.md`, one Neon: `refcheck_neon.md`) verify all citations (existence, metadata accuracy, attribution). **Paywall Triage:** Report back to O.J.R. **only important paywalled papers** that may need gathering (where exact methods, numbers, or core claims are relied upon). Citations to paywalled, unaccessed papers are **explicitly acceptable** when they are standard, low-consequence, field-obvious background references (e.g., canonical intro citations reviewers expect). |
| **M7 — O.J.R. Deep Read & Release** | **O.J.R.** *(with Neon/Opus support)* | O.J.R. can intervene at any stage, but favors M7 to fully read, understand, and verify the finished work. On O.J.R.'s approval: mint **Zenodo DOI** and release manuscript, figures, and all packaged assets. |

---

## 3. Deliverables & Packaging Policy

- **Default Release Bundle (No Interactive Website by Default):**
  1. **Figures:** Publication-ready simple figures (`PNG` + `PDF`/`SVG`) with rich for-dummies legends rendered directly below each image in axis-label font size, regenerated by committed deterministic scripts.
  2. **Manuscript:** Full technical manuscript (`Markdown`/`TeX` + `PDF`) plus a concise, transparent audit/process summary.
  3. **Tool / Data / Database Packaging:** Clean, reproducible package (`pip`/CLI/container/schema/Zenodo dataset) whenever the project produces reusable software, benchmarks, or curated data.
- **Website Exception:** Do **NOT** build an interactive explainer website by default (supersedes older default-website Release-Trio rules). Build a website (frontend owned by Claude Opus) **ONLY** if the project's core output is itself a resource that genuinely requires a web interface (e.g., an interactive atlas, database browser, or web tool).
- **Killed Tracks:** Tracks dropped during `SANDBOX` do not produce manuscripts or packages—they close cleanly with a crisp post-mortem in `LAB_NOTEBOOK.md` (and `KILL_REPORT.md` if substantial work was done).
