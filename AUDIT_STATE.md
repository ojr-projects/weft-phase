# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`Pre-CP0` — Scope & Direction Review (Pass 1 Steers Verified Closed; Pass 2 Steers 11–13 Addressed; Awaiting Claude Fable Pass 3 Verification)**
- **AUDIT_DEBT:** `RED — HALT` *(Pass 1 steers `1–7`, `9–10` `VERIFIED_CLOSED (Fable)` at `781a0b7`; Pass 2 steers `11–12` `[BLOCKING]` and `13` `[WORDING]` addressed in commit `8d67f16`; awaiting Claude Fable Pass 3 verification and O.J.R. clearance before writing any `CP0` code or staging data. See [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md).)*
- **Last Audited Commit:** `3cb1e29` / `781a0b7` *(Pass 2, `Pre-CP0`; Pass 2 audit recorded at `8941ce7`; see `docs/audit/AUDIT_LOG.md`)*
- **Submitted Revision Commit:** `8d67f16` *(plan/pre-registration edits only; zero `CP0` code or data)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP0`–`CP1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `<= 15 GB` raw scratch; exact Stage-1 download footprint to be measured directly in `CP0` — escalate to AWS if `> 15 GB`)**; Stage 2 Zoonomia `806 GB` HAL + full GTDB **mandatory AWS spot box** (ONLY after `CP1` clears!)
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Steers 11–13 addressed in `8d67f16`, pending Fable Pass 3)* | `3` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Pass 1 Steers 1–7, 9–10 closed; Pass 2 Steers 11–13 addressed: `λ` laws, `R_nb` formula, direct spacing, `N_ctrl`/`N_donors,eff` floors, signature assignment, single `0°` phase test, single `G1.B` `ΔAUROC` metric) | **`PASS 2 ADDRESSED — PENDING PASS 3 VERIFICATION`** | `781a0b7` (Pass 2); submitted `8d67f16` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Single-axis 3-way locked splits, live downloads (`<= 15 GB`), spatial-ACF & `N_dyads,thinned`/`N_ctrl`/`N_donors,eff` checks, `G0.1` synthetic oracles (`R_nb`) & `G0.2` real exchangeable nulls (`λ_S1`, `λ_Scross`, `λ_p`) | `LOCKED (needs Pre-CP0 Pass 3)` | — | — |
| **`CP1`** | 100%-Local Smoke (`DEV` only): `G1.0` chemical-map controls (`GSE82127` mandatory; `GSE36063` conditional), `G1.A` Claim (A) Steer 9 closure (`SBS17b` gating; `SBS28` descriptive + `SBS17b`-neg control on `GSE296340` + descriptive `GSE36979`), `G1.B` Claim (B) `S_cross` 5-fold CV `ΔAUROC` vs periodogram & lag-10/20/30 ACF on `GSE82127` chemical & MNase + Stipulation-S1 plots | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Sovereign Rust DSP crate (`L <= 512`, Slepian `S1`/`S_cross`, circular mixtures, STFT, synonymous nulls) & parity *(gated on `G1.B`)* | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, DNA breaks/TEs & Tree-of-Life/Zoonomia (AWS) + Habitat #5 bridge to `weft-audit` | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation Audit + Release Trio | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log. Implementer never marks steers `VERIFIED_CLOSED` — only Claude Fable verifies closure.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Base case (Steer 9 closure) does not exercise the new method and has no pass/fail definition | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 2 | 1 | `[BLOCKING]` | `σ = 5 bp` jitter test cannot fail (`S_cross` is shift-invariant); wrong comparators | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 3 | 1 | `[BLOCKING]` | Narrowband sideband gate cannot be evaluated at `W = 60` | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 4 | 1 | `[BLOCKING]` | `Δφ0` confounded with period; interpretation not available from reference sequence | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 5 | 1 | `[BLOCKING]` | Kill criteria not falsifiable; registry contradicts itself | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 6 | 1 | `[BLOCKING]` (v1-data part `[WAIVED — O.J.R.]`) | Split plan not single-axis; no per-dataset split unit. *O.J.R. 2026-12-02: prior v1 use of mutation data is not a held-out concern; this round starts afresh.* | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 7 | 1 | `[BLOCKING]` | Units of independence unspecified for every Stage-1 arm | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 8 | 1 | `[WAIVED — O.J.R.]` | Stage 1 too wide for a 48-hour kill gate; debt-cap breach; one-directional synonymous-codon oracle. *O.J.R. 2026-12-02: waived in full.* | `WAIVED (O.J.R.)` | — |
| 9 | 1 | `[WORDING]` | Claims in the plan run ahead of what has been measured | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 10 | 1 | `[WORDING]` | Governance text inconsistent across files | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 11 | 2 | `[BLOCKING]` | Four `CP0` gate definitions wrong or uncomputable (`S1` `λ` df, undefined `on/sb`, adjacent-block spacing loophole, uncounted `N_ctrl` + yeast floor contingency) | `ADDRESSED (8d67f16) — PENDING FABLE` | — |
| 12 | 2 | `[BLOCKING]` | Claim (A)/(B) pass rules leave choices open (`SBS28` Kish `N_eff=4.9`, missing signature assignment rule & `SBS17b` control, dual phase reference, gating signature/dataset ambiguity, `G1.B(iii)` "OR" & undefined held-out AUROC, `ΔLL > 0` without CI) | `ADDRESSED (8d67f16) — PENDING FABLE` | — |
| 13 | 2 | `[WORDING]` | Three small text points (`S1` plot vs statistic naming clash, unverified Pich 2018 Signature 17 detail, guessed yeast split shares) | `ADDRESSED (8d67f16) — PENDING FABLE` | — |
