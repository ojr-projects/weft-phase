# Audit State & Debt Ledger — `WEFT-Phase`

> **GOVERNANCE UPDATE (2026-12-03 — Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY`):**
> Mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts are **RETIRED** (see `AGENTS.md` §3 & `docs/META_PLAN.md` §3). The builder may now hillclimb freely in **`SANDBOX` mode on `DEV`**, spawning fresh internal code/data integrity review subagents after substantial work, logging iterations in `LAB_NOTEBOOK.md`, pausing for the **"Stone's Throw" check**, and **self-submitting** frozen candidates for deep Claude Fable audit (`AUDIT 1` `DEV` freeze → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`). **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`!**

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Generalized Map-Free Rotational Chromatin Phasing & Information-Theoretic Nucleosome Geometry)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT 1 (Candidate Freeze & DEV Verification)`** *(Frozen `DEV` candidate commit: **`029ea55`**, self-submitted by Implementer Gemini Neon on 2026-12-04 after `SANDBOX` hillclimbing `v0.1 → v0.6b` + 4 independent fresh-subagent code/data integrity reviews + Stone's-Throw pause + O.J.R. sign-off to submit. **FORBIDDEN while awaiting/resolving `AUDIT 1`:** touching `VAL_DEV` or `VAULT_FINAL`, or launching heavy paid Stage-2 AWS sweeps.)*
- **Historical `CP1` Snapshot (Pre-SANDBOX Baseline):** `b306b21`..`d4de9ff` *(Pass 6 audited `8d9d39f`/`9d76cc6`, confirmed Claim (A) `DEV`-only numeric pass on `(i)–(iv)` and Claim (B) `S_cross` kill on `G1.B(iii)`; Pass 6 Steers `18–20` addressed at `b306b21` + plain-language Stipulation-S1 captions at `d4de9ff`. Retained in full as our `v0.0` baseline in `LAB_NOTEBOOK.md` and `KILL_REPORT.md`.)*
- **Frozen Candidate Commit (`AUDIT 1`):** **`029ea55`** (`HANDOFF_AUDIT_1.md` committed immediately on top)
- **Last Audited Commit:** `8d9d39f` / `9d76cc6` *(Pass 6 `CP1` audit; `CP0` Pass 5 signed off at `6f494e5`/`86e5942`)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Local WSL2 ceiling (`<= 12T / 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `<= 15 GB` raw scratch). Primary 4-track `SANDBOX` staging fits locally (`~10.85 GB` total); escalate heavier sweeps (`gnomAD v4.1`, full `NCAP-SELEX`, Zoonomia) to AWS EC2 Spot.
- **Held-Out Seals:** **`VAL_DEV` = SEALED (UNTOUCHED)** | **`VAULT_FINAL` = SEALED (UNTOUCHED)** *(First-line parser guard mandatory in every script; NEVER touch either split during `SANDBOX`!)*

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
| **`AUDIT 1`** | **Frozen `DEV` Candidate Verification (`v0.1`–`v0.6b`)**: `WEFT-Phase-MC` (rank-12 masked GLS + 6/6 `chr22` null), Single-Window Bayes Ceiling (`v0.2`), Track 1 Pan-Cancer 19-Arm + `7-mer`/`M15` (`v0.1`/`v0.6`), Track 2 Retroviral Causal Ablation + `SHL ±3.5` (`v0.3`), Track 3 20-TF Motif-Self-Periodicity Boundary (`v0.4b`), Track 4 UV Causal/Repair + `cfDNA` + `1000G` Germline (`v0.5b`/`v0.5c`), 6 Stipulation-S1 plots | **`CONFIRMATORY — AWAITING FABLE AUDIT 1`** | frozen `029ea55` | [`docs/audit/HANDOFF_AUDIT_1.md`](docs/audit/HANDOFF_AUDIT_1.md) |
| **`AUDIT 2`** | `VAL_DEV` Replication (Pre-Unseal) across all surviving `AUDIT 1` tracks | `LOCKED (needs AUDIT 1 sign-off)` | — | — |
| **`AUDIT 3`** | Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit + 3-Artifact Release Trio | `LOCKED (needs AUDIT 2 sign-off)` | — | — |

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
