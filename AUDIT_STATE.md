# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`CP0` COMPLETE — Awaiting Claude Fable `CP0` Audit (Pass 4) & O.J.R. Sign-Off**
- **AUDIT_DEBT:** **`RED — HALT`** *(Mandatory Checkpoint `CP0` reached at commit `9d17932`! All `CP0` gates `G0.1`, `G0.2`, `G0.3` and baseline Stipulation-S1 plots are complete with ZERO `CP1`/`G1` statistics computed; `VAL_DEV` and `VAULT_FINAL` remain untouched. HALTED pending Claude Fable `CP0` audit and O.J.R. sign-off. See [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md).)*
- **Last Audited Commit:** `7e96b5a` / `8d67f16` *(Pass 3, `Pre-CP0` SIGNED OFF; `CP0` unlocked at `828d6da`)*
- **Submitted `CP0` Snapshot Commit:** `9d17932` *(core DSP prototype `pilot/dsp_core.py` = 284 LOC + `G0.1`/`G0.2`/`G0.3` scripts, manifests, JSON artifacts, and 3 Stipulation-S1 plots)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP0`–`CP1`): `CP0` `G0.1`/`G0.2`/human somatic ran 100% locally (`<= 12T / 1h`); `9.18 GB` GEO/UCSC Stage-1 tracks (`<= 15 GB` ceiling) were staged on an AWS `eu-west-2` `c7i.2xlarge` spot box (~20 min, up to `70.7 MB/s`) after local throughput measured `0.014–0.040 MB/s` (`~44h` locally). Stage 2 Zoonomia `806 GB` HAL + full GTDB **mandatory AWS spot box** (ONLY after `CP1` clears!).
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit (`S1`, `S_cross` in `pilot/dsp_core.py`) | `2` | `2` (**`RED` — `CP0` HALT**) |
| Core statistical / evaluation LOC added since last audit (`pilot/dsp_core.py`) | `284` | `500` |
| Distinct real-data discovery / benchmark tables since last audit (`0` — `CP0` only!) | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Pass 1 Steers 1–7, 9–10 closed; Pass 2 Steers 11–13 closed; Steer 8 waived) | **`SIGNED OFF (Fable Pass 3 + O.J.R.)`** | `8d67f16` / `7e96b5a` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Single-axis 3-way SHA256-locked splits, live downloads (`9.18 GB <= 15 GB`), spatial-ACF (`L_ACF=200 bp`), `N_dyads,thinned`/`N_ctrl`/`N_donors,eff` power lock, `G0.1` (`6/6` synthetic oracles), `G0.2` (`10,000`-draw real exchangeable nulls + oracle-fail), 3 Stipulation-S1 plots | **`COMPLETE — PENDING FABLE CP0 AUDIT (PASS 4)`** | submitted `9d17932` | [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md) |
| **`CP1`** | 100% `DEV`-only Smoke: `G1.0` (`GSE82127` + `GSE36063`), `G1.A` Claim (A) (`SBS17b` gating; `SBS28` descriptive on `GSE296340` + descriptive `GSE36979`), `G1.B` Claim (B) (`S_cross` 5-fold CV `ΔAUROC` vs `M_per`/`M_acf`/`M0` on `GSE82127` chem & MNase + `GSE36063`) + Stipulation-S1 plots | `LOCKED (needs CP0 sign-off)` | — | — |
| **`CP2`** | Sovereign Rust DSP crate (`L <= 512`, Slepian `S1`/`S_cross`, circular mixtures, STFT, synonymous nulls) & parity *(gated on `G1.B`)* | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, DNA breaks/TEs & Tree-of-Life/Zoonomia (AWS) + Habitat #5 bridge to `weft-audit` | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation Audit + Release Trio | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1–7, 9–10 | 1 | `[BLOCKING]` / `[WORDING]` | `Pre-CP0` scope, claims A/B split, `S_cross` comparators, bandwidth, `Δφ0` removal, unified registry, single-axis splits, independence units, wording & governance | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 8 | 1 | `[WAIVED — O.J.R.]` | Stage 1 breadth / debt cap / synonymous-codon power arm (*waived in full by O.J.R. 2026-12-02*) | `WAIVED (O.J.R.)` | — |
| 11–13 | 2 | `[BLOCKING]` / `[WORDING]` | Exact `λ` null laws, `R_nb` formula, direct spacing, `N_ctrl`/`N_donors,eff` floors, signature assignment, `0°` phase test, single `G1.B` `ΔAUROC`, naming/wording | `VERIFIED_CLOSED (Fable)` | `8d67f16` |
