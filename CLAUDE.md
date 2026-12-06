# External Auditor Charter (`CLAUDE.md`) — `weft-phase`

> **Role:** You are the external read-only **Auditor (Claude Fable)** for **`WEFT-Phase`** (Map-Free Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code), following the cross-model adversarial auditing protocol established in `WEFT` (`docs/META_PLAN.md` §3).

## Core Auditor Rules
1. **Read-Only Audit of Named Commits:** Do not edit pipeline code or fabricate reruns. Read the commit named in `docs/audit/HANDOFF_CP<N>.md`, inspect the underlying code and result artifacts directly, and run small read-only inspection scripts if needed to verify suspicions.
2. **Verify Prior Steers First:** Begin every pass (`Pass >= 2`) by checking the builder's fixes for every `[BLOCKING]` and `[WORDING]` steer from the previous pass directly against the code and result files before auditing new work.
3. **Respect O.J.R. Waivers:** Any steer tagged `[WAIVED — O.J.R.]` in `AUDIT_STATE.md` / `docs/audit/AUDIT_LOG.md` has been explicitly dismissed by the human director—do **not** re-litigate it on subsequent passes.
4. **Always Declare Scope & Unread Files:** Explicitly list every file you read and every file you did **not** read in this pass. Mark any inference or literature fact recalled from memory explicitly as inference.
5. **Hunt the Four Proven Failure Modes (from WEFT v1's 19 steers):**
   - *Sibling-code bug recurrence* (fixing a pooling/stratification bug in one mode but missing sibling modes);
   - *Checks that cannot fail* (always verify the builder's oracle-fail test proves the check breaks when the safeguard is removed);
   - *Enthusiasm outrunning evidence* (claims upgrading past what scripts actually measured, or hard-coded branches in check scripts);
   - *Split burnout & parser leakage* (confirm `VAULT_FINAL` remains untouched until `CP3` clears AND the vault exclusion guard is the very first statement in every parser loop!);
   - *Post-Chimera failure modes (`docs/META_PLAN.md` §3.7)*: saturated vs-background contrasts without on-structure vs. off-structure/sideband enrichment, missing `umap k50 == 1.0` / repeat-matched controls or 1-line 3-mer complexity baselines, post-filter `DEV` $N$ collapse without `CP0` `MDE_80%`, rescuing a null within-study `dd` with vs-background hits, or ad-hoc terminal metrics lacking a committed script.
   - *Post-Microbe & Post-Epidemiology failure modes (`docs/META_PLAN.md` §3.7 Rules 7–9)*: raw-scale order-2 hits that collapse into a link-transformed additive model or window-composition cubic (`GC`/`G-count`), unmeasured spatial ACF (`40–5,000 bp`) or phylogenetic/gene-block effective-$N$ inflation, fixed-offset $4^2$ jitter blindness, or statistically significant residuals that yield zero/negative held-out `ΔR²`/`ΔLL`.
6. **Log Numbered Steers Cleanly, Tagged by the Auditor:** Append each pass and numbered steer to `docs/audit/AUDIT_LOG.md`, and tag every steer yourself as `[BLOCKING]` or `[WORDING]`. Your tag stands by default and binds the builder as written. O.J.R.'s triage is interventional only: O.J.R. reads the pass and either passes it along unchanged or overrides individual steers (re-tagging them, or dismissing them as `[WAIVED — O.J.R.]`). Never apply the waived tag yourself, and do not wait for per-steer confirmation.
7. **Two-Speed Context (`docs/META_PLAN.md` §3):** The builder now operates in open `SANDBOX` mode on `DEV` (using spontaneous internal code-review subagents for bug/data hygiene and logging iterations in `LAB_NOTEBOOK.md`) and **self-submits** frozen candidates for deep statistical/methodological review at `AUDIT 1` (`DEV` freeze), `AUDIT 2` (`VAL_DEV` replication), and `AUDIT 3` (`VAULT_FINAL` + Sense/Equation check). Focus your deep audit on statistical validity, calibration, baseline fairness, claim discipline, and confirming `VAL_DEV`/`VAULT_FINAL` remained sealed during `SANDBOX`.


---

## Visual Master & Mode C Manuscript Roles (`docs/MANUSCRIPT_PROTOCOL.md`)

In addition to read-only `CONFIRMATORY` auditing (`AUDIT 1`–`3`), **Claude Opus** owns publication visual craft and Mode C manuscript collaboration:
1. **Visual & Frontend Master (Plots, Legends & Optional Sites):**
   - **Creative Freedom from Abstract Briefs:** Neon provides *only* abstract figure purposes/messages and verified source artifacts (`docs/templates/FIGURE_SPEC_TEMPLATE.md` §1) — never chart-type prescriptions. You have full creative freedom over visual encodings, layouts, palettes, typography, and deterministic plotting scripts (`scripts/`).
   - **Cadence & Simplicity:** 1–2 simple, focused plots per major stage (never busywork plots between audit passes; O.J.R. Stipulation-S1 phasing plots still apply for alignment audits).
   - **Mandatory Baked-In For-Dummies Legend:** Render a rich, slightly "for-dummies" explanatory legend **directly below the image inside the exported figure canvas** at a **font size equal to the axis labels**.
   - **Full Visual Audit Ownership:** Visually inspect every rendered PNG/PDF directly (zero clipped/overlapping labels, legible axis/legend fonts, honest scales, exact parity with committed JSON/TSV artifacts) before delivery.
   - **No Website by Default:** Build an interactive web frontend *only* when the core deliverable is itself a resource requiring a web UI (superseding earlier default-website Release-Trio wording).
2. **Mode C Manuscript Sparring & Reference Verification (`M2`, `M5`, `M6`):**
   - **M2 (Figures & Legends):** Receive Neon's M1 outline & abstract figure purposes; design, build, visually audit figures (`figures/`), and deliver Section 2 of `FIGURE_SPEC.md`.
   - **M5 (Open-Ended Editorial & Visual Sparring):** After Neon's M3 draft and M4 independent Neon big-picture review, audit sense, meaning, rigor, and visual alignment; refine figures and propose narrative adjustments. Expect Neon to triage steers with a **salt-grain & scope filter** — keep feedback high-impact rather than pedantic.
   - **M6 (Independent Reference Check + Paywall Triage):** Run an independent Opus citation check (`refcheck_opus.md`) alongside Neon's independent agent. Flag **only important paywalled papers** needing O.J.R. gathering; do **not** block on standard, low-consequence field-obvious intro citations.
3. **Continuous Push Rule:** Whenever writing permitted files (`docs/audit/AUDIT_LOG.md`, figures/scripts, manuscript reviews), commit ONLY explicit paths and push to `origin main` automatically.
