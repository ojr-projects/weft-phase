# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`) — `Corduroy`

> Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md) and Pass 25 `AUDIT 3` clearance (`6852015`, Steers `83–84`).

---

## Stage Tracker (`M1`–`M7`)

- [x] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`, verified DOIs & GEO accessions).
  - First-draft narrative outline completed (`manuscript/outline.md`), planning a clean standalone 3-pillar, 5-figure scientific tool paper (NO governance/vault/SHA256/AI-hillclimbing Methods lead-in and NO procedural `Extended Data Note 1`), planning plain-prose `Supplementary Note 1` for all substantive negative results, analytical deviations, and data-processing corrections, and keeping only the closing **AI-assisted development declaration** at the end of `Code and Data Availability`.
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions beyond O.J.R.'s three explicit `MANUSCRIPT_PROTOCOL.md` visual directives), flagging the real-data `1:1 -> 1:8` and `16-dinuc vs WW/SS` contrasts, inner statistical mechanisms exposed visually, remaining verified biology audit, and full audit-log/confirmatory JSON inputs for the **repo-only** process diagram (`process_governance`).
- [x] **M2 — Visual Exploration, Main Figures, Repo Process Diagram & Legends (Claude Opus 5.5)**
  - Main publication composites (`Figs. 1–5`, full-width `~180 mm` composites, CVD-safe semantic color palette) designed, built, and visually audited (`figures/`) following `WEFT v1` visual craft guiderails.
  - **Mandatory "Shape of the Data" Panorama Panel:** Included in Fig. 2 (paired monochrome `[-73, +73]` bp 19-signature cancer SBS heatmaps + isometric 3D ridged "grill" panorama across systems).
  - **Mandatory Real-Data Competitor/Baseline Contrast Plots:** Included in Fig. 1 (`1:8` K-twins vs `1:1` baseline & Rust speedup) and Fig. 2 (`16-dinuc` Kirchhoff rank-12 vs single-channel `WW-SS` on real held-out arms).
  - **Inner-Mechanism Exposure & Unrepresented-Biology Audit:** K-twins variance shrinkage, masked-GLS Kirchhoff projection, `±250 bp` STFT core-minus-flank, circular-shift & block-Rademacher nulls visually exposed; zero verified biology left unrepresented.
  - **Mandatory Repository-Only Process Diagram (`figures/process_governance.pdf` + `.png` via `scripts/plot_process_governance.py`)** built in round 1 covering all 25 passes, 84 steers, dead-end arms, withdrawals, waivers, and post-unblinding fixes (**kept strictly in repo**, NEVER embedded in PDF).
  - Plain scientific terminology (`Steers 83–84` compliant) & canonical §2.3–§2.4 baked-in for-dummies legends directly below each image.
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [x] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md`) referencing Figs. 1–5 and verified artifacts (zero hard-coded stale numbers).
  - §2.1–§2.4 + Steer 83 & Steer 84 compliance verified (`Motivation / Results / Conclusion` Abstract `<= 250` words with `3–5` held-out numbers; standalone `4. Methods`; plain-prose `Supplementary Note 1`; exact closing AI declaration).
- [x] **M4 — Independent Big-Picture Sense & De-Peppering Check (Independent Neon Review Subagent)**
  - Fresh Neon subagent audit (`manuscript/review_m4_neon.md`) + substantive fixes integrated.
- [x] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon)**
  - Sense, rigor, Steers 83–84 compliance, de-peppering & visual audit (`manuscript/review_m5_opus.md` + `manuscript/m5_triage.md`).
- [x] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - Independent Opus (`manuscript/refcheck_opus.md`) & Neon (`manuscript/refcheck_neon.md`) citation checks + Paywall Triage List.
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus 5.5)**
  - Automated whole-paper pre-typeset lint gate + deterministic compilation into `manuscript/corduroy_manuscript.pdf` (`tectonic`/XeLaTeX + `MANUSCRIPT_PREAMBLE.tex`, vertically centered multi-line table rows, `\busyrowsep`, visual audit of every page).
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final figures + repo-only `process_governance` + typeset manuscript PDF + pruned 3-pillar `corduroy` package/CLI; Zenodo DOI minted on O.J.R. approval *(Resource Website: N/A — skipped by default)*.
