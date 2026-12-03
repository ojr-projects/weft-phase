# Audit State & Debt Ledger — `WEFT-Phase`

> **GOVERNANCE UPDATE (2026-12-03 — Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY`):**
> Mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts are **RETIRED** (see `AGENTS.md` §3 & `docs/META_PLAN.md` §3). The builder may now hillclimb freely in **`SANDBOX` mode on `DEV`**, spawning fresh internal code/data integrity review subagents after substantial work, logging iterations in `LAB_NOTEBOOK.md`, pausing for the **"Stone's Throw" check**, and **self-submitting** frozen candidates for deep Claude Fable audit (`AUDIT 1` `DEV` freeze → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`). **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`!**

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`CP1` FIXES SUBMITTED (Pass 7) — Awaiting Claude Fable Verification & O.J.R. Sign-Off**
- **AUDIT_DEBT:** **`RED — HALT`** *(Pass 6 audited `8d9d39f`/`9d76cc6`, confirmed the Claim (A) `DEV`-only numeric pass on `(i)–(iv)` and confirmed the Claim (B) KILL on `G1.B(iii)`, and opened Steers `18` & `19` `[BLOCKING]` plus Steer `20` `[WORDING]`. All three steers are addressed in fix commit `b306b21` — including honest record that `G1.0` was **NOT MET as registered on `TA-AT`** (`G10_mandatory_passed: false`; `G1.A`/`G1.B` continued past registered halt), `GSE296340` `-1 bp` coordinate-offset diagnosis & side-by-side rerun, `k=1,3,5,7`-mer conditioning, 5-shift `E_shift_exact`/mask-share verification, broken-line spectra, 4 vault guards, and `KILL_REPORT.md` for Stage-2 Rust `S_cross`. `VAL_DEV` & `VAULT_FINAL` strictly untouched. See [`docs/audit/HANDOFF_CP1.md`](docs/audit/HANDOFF_CP1.md).)*
- **Last Audited Commit:** `8d9d39f` / `9d76cc6` *(Pass 6 `CP1` audit — NOT signed off; `CP0` Pass 5 signed off at `6f494e5`/`86e5942`)*
- **Submitted `CP1` Fix Commit (Pass 7):** `b306b21` *(Steer 18 `TA-AT` exclusion + Steer 19 dyad-symmetry & `-1 bp` rerun + Steer 20 `k=1..7`/mask diagnostics, broken-line plots, vault guards, `KILL_REPORT.md`)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP1` & Pass 6 fixes) ran **100% locally** (`<= 12T / 1h`, `< 5 GB` RAM) using local `data/staged/`, `hg38.fa.gz`, `mm9_dev.fa.gz`, and `sacCer2`. EC2 box no longer needed; Stage-1 raw & staged assets backed up in S3.
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until explicitly authorized after full `DEV`/`VAL_DEV` audit!)*

## Quantitative Debt Counters (Triggered `RED` at `CP1` Checkpoint)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since `CP0` sign-off (`0` — reused audited `dsp_core.py`) | `0` | `2` |
| Evaluation & diagnostic script LOC added since `CP0` sign-off (`pilot/cp1_*.py`, `6` scripts) | `2,598` | `500` (**`RED` — `CP1` HALT**) |
| Distinct real-data discovery / benchmark tables since `CP0` sign-off (`G1.0`, `G1.A`, `G1.B`) | `3` | `3` (**`RED` — `CP1` HALT**) |
| Unresolved `[BLOCKING]` / `[WORDING]` steers (`18–20` submitted at `b306b21`, awaiting Fable Pass 7) | `3` | `1` (**`RED` — `CP1` HALT**) |
| Unaudited claim / kill-verdict updates in `ROADMAP.md` & `KILL_REPORT.md` | `1` | `1` (**`RED` — `CP1` HALT**) |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Steers `1–7`, `9–13` closed; Steer `8` waived) | **`SIGNED OFF (Fable Pass 3 + O.J.R.)`** | `8d67f16` / `7e96b5a` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Locked splits, `9.18 GB` staging, `G0.1` (`6/6`), `G0.2` (deviations accepted by O.J.R.) + Steer 15 `CP1`-path null + Steer 16 whole-147bp validity, 1:1 matching & bigWig audit | **`SIGNED OFF (Fable Pass 5 + O.J.R.)`** | `6f494e5` / `86e5942` | [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md) |
| **`CP1`** | 100% `DEV`-only Smoke: Pass 5 precheck (`32/32`), **`G1.0` NOT MET on `TA-AT`** (`WW-SS` passes; Steer 18 diag), **`G1.A` Claim (A) `DEV`-only numeric pass `(i)–(iv)`** (confirmed Pass 6; Steer 19 `-1 bp` symmetry fix + `k=1..7`), **`G1.B` Claim (B) KILLED** on `G1.B(iii)` (confirmed Pass 6; `KILL_REPORT.md`), 4 updated Stipulation-S1 plots | **`FIXES SUBMITTED — PENDING FABLE PASS 7 & O.J.R. SIGN-OFF`** | submitted `b306b21` | [`docs/audit/HANDOFF_CP1.md`](docs/audit/HANDOFF_CP1.md) |
| **`CP2`** | Sovereign Rust DSP `S_cross` crate *(gated on `G1.B`)* | **`KILLED AT CP1 (CONFIRMED PASS 6 — SEE KILL_REPORT.md)`** | `8d9d39f` | [`KILL_REPORT.md`](KILL_REPORT.md) |
| **`CP3`** | Claim (A) `VAL_DEV` replication & lightweight Python/WEFT-v1 closure *(awaiting Pass 7 & O.J.R. sign-off)* | `LOCKED (needs CP1 sign-off)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation for Claim (A) *(if authorized by O.J.R.)* | `LOCKED` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1–7, 9–10 | 1 | `[BLOCKING]` / `[WORDING]` | `Pre-CP0` scope, claims A/B split, `S_cross` comparators, bandwidth, `Δφ0` removal, unified registry, single-axis splits, independence units, wording & governance | `VERIFIED_CLOSED (Fable)` | `781a0b7` |
| 8 | 1 | `[WAIVED — O.J.R.]` | Stage 1 breadth / debt cap / synonymous-codon power arm (*waived in full by O.J.R. 2026-12-02*) | `WAIVED (O.J.R.)` | — |
| 11–13 | 2 | `[BLOCKING]` / `[WORDING]` | Exact `λ` null laws, `R_nb` formula, direct spacing, `N_ctrl`/`N_donors,eff` floors, signature assignment, `0°` phase test, single `G1.B` `ΔAUROC`, naming/wording | `VERIFIED_CLOSED (Fable)` | `8d67f16` |
| 14–17 | 4 | `[BLOCKING]` / `[WORDING]` | Honest `G0.2` record & plot, Steer 15 `CP1`-path null calibration, Steer 16 whole-147bp validity + edge-unbiased 1:1 matching + bigWig audit + local `data/staged/`, Steer 17 wording (`a–i`) | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
| 18 | 6 | `[BLOCKING]` | Record `G1.0` NOT MET on `TA-AT` & continued past halt; commit central-exclusion diagnostic script/JSON; restrict `TA-AT` phase wording; put deviation to O.J.R. without altering `cp1_g10_positive_control.json` | `FIXED_PENDING_VERIFY` | submitted `b306b21` |
| 19 | 6 | `[BLOCKING]` | Diagnose `GSE296340` `+1 bp` coordinate offset (1-based R/`NuCMap` bigWig export), produce `-1 bp` corrected staged tables + hashes, rerun `G1.A` side-by-side, add `0°/180°` dyad-symmetry check | `FIXED_PENDING_VERIFY` | submitted `b306b21` |
| 20 | 6 | `[WORDING]` | 64 vs 96 trinuc + committed `k=1..7`-mer script; flat-`E` shift description & 5-shift check; measured `31.2%` shifted masked share; `"off-dyad"` & `φ≈0°` clarity; `DEV`-only pass & cell-type mismatch; `R_nb` floor caveat; broken-line spectra; `KILL_REPORT.md` width; 4 vault guards | `FIXED_PENDING_VERIFY` | submitted `b306b21` |
