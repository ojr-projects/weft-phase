# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`CP1` COMPLETE (`DEV`-Only Smoke Panel) — Awaiting Claude Fable `CP1` Audit (Pass 6) & O.J.R. Go/Kill Sign-Off**
- **AUDIT_DEBT:** **`RED — HALT`** *(Mandatory Checkpoint `CP1` reached at commit `8d9d39f`! All `CP1` gates — Pass 5 multi-channel null precheck, `G1.0`, `G1.A`, and `G1.B` — plus 4 Stipulation-S1 plots are complete on `DEV` ONLY; `VAL_DEV` and `VAULT_FINAL` remain strictly untouched. Outcome: **Claim (A) (`G1.A`) PASSES all numeric gates (i)–(iv)** (`SBS17b` on `GSE296340`: `R_nb = 25.39`, `p = 0.001`, phase error `-0.93°`, `A_rot = +2.135`, CI `[2.006, 2.244]`); **Claim (B) (`G1.B`) is KILLED on primary gate `G1.B(iii)`** (`GSE82127` real MNase `ΔAUROC(M_scross - max(M_per, M_acf)) = -0.00881`, CI `[-0.01029, -0.00736]` vs. required `>= +0.02`) → pre-registered Stage-2 Rust `S_cross` engine is **KILLED**. HALTED pending Claude Fable Pass 6 audit and O.J.R. sign-off. See [`docs/audit/HANDOFF_CP1.md`](docs/audit/HANDOFF_CP1.md).)*
- **Last Audited Commit:** `6f494e5` / `86e5942` *(Pass 5, `CP0` SIGNED OFF; `CP1` unlocked at `02279c2`)*
- **Submitted `CP1` Snapshot Commit:** `8d9d39f` *(4 `CP1` scripts = `1,955 LOC`, 4 machine-written JSON artifacts, 4 Stipulation-S1 plots; ZERO Rust code; `VAL_DEV` & `VAULT_FINAL` untouched)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP1`) ran **100% locally** (`<= 12T / 1h`, `< 5 GB` RAM, ~25 min total) using local `data/staged/` (`57 MB`), `hg38.fa.gz`, `mm9_dev.fa.gz`, and `sacCer2`. EC2 box no longer needed; all raw + staged Stage-1 assets are backed up in S3.
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until explicitly authorized after full `DEV`/`VAL_DEV` audit!)*

## Quantitative Debt Counters (Triggered `RED` at `CP1` Checkpoint)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since `CP0` sign-off (`0` — reused audited `dsp_core.py`) | `0` | `2` |
| Evaluation / smoke script LOC added since `CP0` sign-off (`pilot/cp1_*.py`, `4` scripts) | `1,955` | `500` (**`RED` — `CP1` HALT**) |
| Distinct real-data discovery / benchmark tables since `CP0` sign-off (`G1.0`, `G1.A`, `G1.B`) | `3` | `3` (**`RED` — `CP1` HALT**) |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` | `1` |
| Unaudited claim upgrades / kill-verdict updates in `ROADMAP.md` (`CP1` Claim A PASS / Claim B KILLED) | `1` | `1` (**`RED` — `CP1` HALT**) |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Pass 1 Steers 1–7, 9–10 closed; Pass 2 Steers 11–13 closed; Steer 8 waived) | **`SIGNED OFF (Fable Pass 3 + O.J.R.)`** | `8d67f16` / `7e96b5a` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Locked splits, live downloads (`9.18 GB`), `G0.1` (`6/6`), `G0.2` (deviations accepted by O.J.R.) + Steer 15 `CP1`-path null calibration + Steer 16 whole-147bp validity, edge-unbiased 1:1 matching, bigWig audit & local `data/staged/` | **`SIGNED OFF (Fable Pass 5 + O.J.R.)`** | `6f494e5` / `86e5942` | [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md) |
| **`CP1`** | 100% `DEV`-only Smoke: Pass 5 multi-channel null precheck (`32/32` PASS), `G1.0`, **`G1.A` Claim (A) NUMERIC PASS** (`SBS17b` `-0.93°`, `R_nb=25.39`, `p=0.001`), **`G1.B` Claim (B) KILLED** on `G1.B(iii)` (`ΔAUROC = -0.00881` vs `M_acf`), + 4 Stipulation-S1 plots | **`COMPLETE — PENDING FABLE PASS 6 & O.J.R. GO/KILL SIGN-OFF`** | submitted `8d9d39f` | [`docs/audit/HANDOFF_CP1.md`](docs/audit/HANDOFF_CP1.md) |
| **`CP2`** | Sovereign Rust DSP `S_cross` crate *(gated on `G1.B`)* | **`KILLED AT CP1 (PENDING PASS 6 / O.J.R. CONFIRMATION)`** | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery / Claim (A) closure path *(awaiting O.J.R. post-`CP1` direction)* | `LOCKED (needs CP1 sign-off)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Release Trio / `KILL_REPORT.md` | `LOCKED` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1–7, 9–10 | 1 | `[BLOCKING]` / `[WORDING]` | `Pre-CP0` scope, claims A/B split, `S_cross` comparators, bandwidth, `Δφ0` removal, unified registry, single-axis splits, independence units, wording & governance | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 8 | 1 | `[WAIVED — O.J.R.]` | Stage 1 breadth / debt cap / synonymous-codon power arm (*waived in full by O.J.R. 2026-12-02*) | `WAIVED (O.J.R.)` | — |
| 11–13 | 2 | `[BLOCKING]` / `[WORDING]` | Exact `λ` null laws, `R_nb` formula, direct spacing, `N_ctrl`/`N_donors,eff` floors, signature assignment, `0°` phase test, single `G1.B` `ΔAUROC`, naming/wording | `VERIFIED_CLOSED (Fable)` | `8d67f16` |
| 14–17 | 4 | `[BLOCKING]` / `[WORDING]` | Honest `G0.2` record & plot, Steer 15 `CP1`-path null calibration, Steer 16 whole-147bp validity + edge-unbiased 1:1 matching + bigWig audit + local `data/staged/`, Steer 17 wording (`a–i`) | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
