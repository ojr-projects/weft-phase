# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`Pre-CP0` — Scope & Direction Review (Claude Fable Pass 1 FIRST!)**
- **AUDIT_DEBT:** `RED — HALT` *(Fable Pass 1 `Pre-CP0` review, 2026-12-02: scope not signed off; steers 1–7 `[BLOCKING]` and 9–10 `[WORDING]` open. All are plan/pre-registration edits; no `CP0` code until Fable verifies them.)*
- **Last Audited Commit:** `25ce32e` *(Pass 1, `Pre-CP0`; see `docs/audit/AUDIT_LOG.md`)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, plot the nucleosome phasing against them; every "aligns / does not align" verdict must name those plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage).
- **Compute Target:** Stage 1 (`CP0`–`CP1`) **100% Local WSL2 (`<= 12T / 1h`, `3–8 GB`)**; Stage 2 Zoonomia `806 GB` HAL + full GTDB **mandatory AWS spot box** (ONLY after `CP1` clears!)
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `9` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Dual role: Credibility Pillar vs Moonshot Hedge; ACF/phylogeny plan; narrowband sideband gates) | **`PASS 1 DONE — NOT SIGNED OFF (steers 1–7, 9–10 open)`** | `25ce32e` | none submitted; reviewed at HEAD |
| **`CP0`** | Single-axis 3-way splits, live downloads, spatial-ACF & clade effective-$N$ checks, 5 synthetic + real exchangeable nulls | `LOCKED (needs Pre-CP0)` | — | — |
| **`CP1`** | 100%-Local Smoke: Chemical dyads (`GSE36063`/`82127`/`296340`), `σ=5 bp` `S_cross` jitter test, Steer-9 closure (`SBS17/28`), 3-pillar comparator smoke | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Sovereign Rust DSP crate (`L <= 512`, Slepian `S1`/`S_cross`, circular mixtures, STFT, synonymous nulls) & parity | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, DNA breaks/TEs & Tree-of-Life/Zoonomia (AWS) + Habitat #5 bridge to `weft-audit` | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation Audit + Release Trio | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Base case (Steer 9 closure) does not exercise the new method and has no pass/fail definition | `OPEN` | — |
| 2 | 1 | `[BLOCKING]` | `σ = 5 bp` jitter test cannot fail (`S_cross` is shift-invariant); wrong comparators | `OPEN` | — |
| 3 | 1 | `[BLOCKING]` | Narrowband sideband gate cannot be evaluated at `W = 60` | `OPEN` | — |
| 4 | 1 | `[BLOCKING]` | `Δφ0` confounded with period; interpretation not available from reference sequence | `OPEN` | — |
| 5 | 1 | `[BLOCKING]` | Kill criteria not falsifiable; registry contradicts itself | `OPEN` | — |
| 6 | 1 | `[BLOCKING]` (v1-data part `[WAIVED — O.J.R.]`) | Split plan not single-axis; no per-dataset split unit. *O.J.R. 2026-12-02: prior v1 use of mutation data is not a held-out concern; this round starts afresh.* | `OPEN` (narrowed) | — |
| 7 | 1 | `[BLOCKING]` | Units of independence unspecified for every Stage-1 arm | `OPEN` | — |
| 8 | 1 | `[WAIVED — O.J.R.]` | Stage 1 too wide for a 48-hour kill gate; debt-cap breach; one-directional synonymous-codon oracle. *O.J.R. 2026-12-02: waived in full.* | `WAIVED (O.J.R.)` | — |
| 9 | 1 | `[WORDING]` | Claims in the plan run ahead of what has been measured | `OPEN` | — |
| 10 | 1 | `[WORDING]` | Governance text inconsistent across files | `OPEN` | — |
