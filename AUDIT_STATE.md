# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`CP0` FIXES SUBMITTED (Pass 5) — Awaiting Claude Fable Verification & O.J.R. Sign-Off**
- **AUDIT_DEBT:** **`RED — HALT`** *(Pass 4 audited `9d17932`/`134368e` and opened Steers `14–16` `[BLOCKING]` and `17` `[WORDING]`. All four steers are addressed in fix commit `6f494e5` with ZERO `CP1`/`G1` statistics computed and `VAL_DEV`/`VAULT_FINAL` untouched. Note honest `G0.2` deviations recorded per Steer 14 — registered `G0.2` was not met as registered on `3/22` `λ_p` draws and GC-shift oracle-fail arm (b), and Steer 15 Arm (b) matched 1-sided `S_cross` sits at `0.068` (`34/500`, `+1.85 SE`; 2-sided `0.060`). Accepting `G0.2` with these recorded deviations is O.J.R.'s decision. See [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md).)*
- **Last Audited Commit:** `9d17932` / `134368e` *(Pass 4 `CP0` audit — NOT signed off; `Pre-CP0` Pass 3 signed off at `8d67f16`/`7e96b5a`)*
- **Submitted `CP0` Fix Commit (Pass 5):** `6f494e5` *(core DSP + matching + macro-block engine `pilot/dsp_core.py` = 555 LOC + Steer 15 `CP1`-path null calibration + Steer 16 whole-147bp validity, edge-unbiased controls, 1:1 matching, bigWig format audit, local `data/staged/` tables, and 4 Stipulation-S1 plots)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP0`–`CP1`): `CP0` `G0.1`/`G0.2`/Steer 15 `CP1`-null/human somatic ran 100% locally (`<= 12T / 1h`); `9.18 GB` GEO/UCSC tracks (`<= 15 GB` ceiling) were staged & processed on an AWS `eu-west-2` spot box, backed up to O.J.R.'s S3 bucket, and all 20 compact staged `DEV` coordinate tables (`57 MB`) + `mm9` `DEV` FASTA pulled locally so `CP1` can run 100% locally once `CP0` clears. Stage 2 Zoonomia `806 GB` HAL + full GTDB **mandatory AWS spot box** (ONLY after `CP1` clears!).
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last signed-off audit (`S1`, `S_cross` in `pilot/dsp_core.py`) | `2` | `2` (**`RED` — `CP0` HALT**) |
| Core statistical / evaluation LOC added since last signed-off audit (`pilot/dsp_core.py`) | `555` | `500` (**`RED` — `CP0` HALT**) |
| Distinct real-data discovery / benchmark tables since last signed-off audit (`0` — `CP0` only!) | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers (`14–17` submitted at `6f494e5`, awaiting Fable Pass 5) | `4` | `1` (**`RED` — `CP0` HALT**) |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Pass 1 Steers 1–7, 9–10 closed; Pass 2 Steers 11–13 closed; Steer 8 waived) | **`SIGNED OFF (Fable Pass 3 + O.J.R.)`** | `8d67f16` / `7e96b5a` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Locked splits, live downloads (`9.18 GB`), `G0.1` (`6/6`), `G0.2` (deviations recorded per Steer 14) + Steer 15 `CP1`-path null calibration (`2.24M` human `DEV` controls), Steer 16 whole-147bp validity + edge-unbiased 1:1 matched controls + `GSE296340` bigWig audit + local `data/staged/` tables, 4 Stipulation-S1 plots | **`FIXES SUBMITTED — PENDING FABLE PASS 5 & O.J.R. SIGN-OFF`** | submitted `6f494e5` | [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md) |
| **`CP1`** | 100% `DEV`-only Smoke: `G1.0` (`GSE82127` mandatory; `GSE36063` descriptive only), `G1.A` Claim (A) (`SBS17b` gating; `SBS28` descriptive on `GSE296340` + descriptive `GSE36979`), `G1.B` Claim (B) (`S_cross` 5-fold CV `ΔAUROC` vs `M_per`/`M_acf`/`M0` on `GSE82127` chem & MNase; yeast dropped per `G0.3`) + Stipulation-S1 plots | `LOCKED (needs CP0 sign-off)` | — | — |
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
| 14 | 4 | `[BLOCKING]` | Honest `G0.2` record (`all_passed: false` on `λ_p` & GC-shift arm; no reruns/new seeds) + add `λ_p` and 3 GC-arm rows to `fig_cp0_g02_null_calibration.png` | `FIXED_PENDING_VERIFY` | submitted `6f494e5` |
| 15 | 4 | `[BLOCKING]` | Real-sequence `CP1`-path non-exchangeable null calibration (`>= 500` labelings: Arm a alternating 1-Mb segments, Arm b top vs bottom GC tercile after 1:1 matching, Arm c overlapping oracle-fail, Arm d Claim A block-shift) | `FIXED_PENDING_VERIFY` | submitted `6f494e5` |
| 16 | 4 | `[BLOCKING]` | Unified whole-147bp validity + edge-unbiased controls + real-dataset mask-edge diagnostics; 1:1 composition matching & `N_ctrl_matched >= 5,000` floor (yeast dropped from `G1.B`); `GSE296340` bigWig format audit; local `data/staged/` tables | `FIXED_PENDING_VERIFY` | submitted `6f494e5` |
| 17 | 4 | `[WORDING]` | ACF scope, conservative MDEs, `g=13` base / `12` step gap, `2.0 SE` + AR(1) Markov in `G0.1(3)`, yeast mask wording, train-fold `M0` scaler, MNase tie-break/`>=med` share, Panel C actual simulated `r_obs(d)`, `11` `-US` `SBS28` samples | `FIXED_PENDING_VERIFY` | submitted `6f494e5` |
