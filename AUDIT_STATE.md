# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase`)
- **Current Checkpoint:** `CP0` — Design, 3-Way Splits & Real-Genome Null-Oracle Lock
- **AUDIT_DEBT:** `GREEN` *(Working toward `CP0`; flip to `RED` immediately upon finishing `CP0` or hitting any debt cap below)*
- **Last Audited Commit:** `NONE` *(Initial scaffold — 2026-12-01)*
- **Compute Target:** Local WSL2 (`<= 12T / 1h` ceiling; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`CP0`** | Design, 3-way splits (`DEV`/`VAL_DEV`/`VAULT_FINAL`) & real-genome null-oracle lock | `IN_PROGRESS` | — | `docs/audit/HANDOFF_CP0.md` *(pending)* |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Go / Pivot / Kill) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| *(none yet)* | — | — | — | — | — |
