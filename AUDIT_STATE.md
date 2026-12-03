# Audit State & Debt Ledger — `WEFT-Phase`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-phase` (`WEFT-Phase` — Biological Credibility Pillar + Moonshot Hedge alongside `weft-audit`)
- **Current Checkpoint:** **`CP1` — IN PROGRESS (`DEV`-Only Smoke Panel: `G1.0`, `G1.A`, `G1.B`)**
- **AUDIT_DEBT:** **`GREEN — CLEARED FOR CP1`** *(Claude Fable signed off `CP0` in Pass 5 at `6f494e5`/`86e5942`, verifying Steers `14–17` `VERIFIED_CLOSED (Fable)`. On 2026-12-03, O.J.R. accepted `G0.2` with the two recorded Steer 14 deviations, reset quantitative debt counters to `0`, and cleared `AUDIT_DEBT` to `GREEN` to commence `CP1`. Five Pass 5 `CP1` conditions are active and will be audited at `HANDOFF_CP1.md`; `VAL_DEV` and `VAULT_FINAL` remain untouched.)*
- **Last Audited Commit:** `6f494e5` / `86e5942` *(Pass 5, `CP0` SIGNED OFF)*
- **O.J.R. Stipulation S1 (2026-12-02):** wherever reference/control data exist, produce a committed-script **Stipulation-S1 phasing plot** against them; every "aligns / does not align" verdict must name those Stipulation-S1 plots for O.J.R. to inspect. Full text in `docs/audit/AUDIT_LOG.md` (Pass 1 triage); embedded in `ROADMAP.md` and `AGENTS.md` §2 Rule 11.
- **Compute Target:** Stage 1 (`CP1`): **100% local WSL2** (`<= 12T / 1h`, `< 12 GB` RAM) using locally staged `data/staged/*.tsv.gz` (`20/20` files, `57 MB`), `hg38.fa.gz`, `mm9_dev.fa.gz` (`412 MB`), and `sacCer2_chromFa.tar.gz` (all raw + staged Stage-1 assets also backed up in S3). Stage 2 Zoonomia `806 GB` HAL + full GTDB **mandatory AWS spot box** (ONLY after `CP1` clears!).
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 at Pass 5 `CP0` Sign-Off)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since `CP0` sign-off | `0` | `2` |
| Core statistical / evaluation LOC added since `CP0` sign-off | `0` | `500` |
| Distinct real-data discovery / benchmark tables since `CP0` sign-off (`G1.0`/`G1.A`/`G1.B` -> will flip `RED` at `CP1` completion) | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | **Claude Fable Scope & Direction Review** (Pass 1 Steers 1–7, 9–10 closed; Pass 2 Steers 11–13 closed; Steer 8 waived) | **`SIGNED OFF (Fable Pass 3 + O.J.R.)`** | `8d67f16` / `7e96b5a` | [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md) |
| **`CP0`** | Locked splits, live downloads (`9.18 GB`), `G0.1` (`6/6`), `G0.2` (deviations accepted by O.J.R.) + Steer 15 `CP1`-path null calibration (`2.24M` human `DEV` controls), Steer 16 whole-147bp validity + edge-unbiased 1:1 matched controls + `GSE296340` bigWig audit + local `data/staged/` tables, 4 Stipulation-S1 plots | **`SIGNED OFF (Fable Pass 5 + O.J.R.)`** | `6f494e5` / `86e5942` | [`docs/audit/HANDOFF_CP0.md`](docs/audit/HANDOFF_CP0.md) |
| **`CP1`** | 100% `DEV`-only Smoke: Pass 5 multi-channel null precheck, `G1.0` (`GSE82127` mandatory; `GSE36063` descriptive only), `G1.A` Claim (A) (`SBS17b` gating; `SBS28` descriptive on `GSE296340` + descriptive `GSE36979`), `G1.B` Claim (B) (`S_cross` 5-fold CV `ΔAUROC` vs `M_per`/`M_acf`/`M0` on `GSE82127` chem & MNase; yeast dropped per `G0.3`) + Stipulation-S1 plots | **`IN PROGRESS`** | — | — |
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
| 14 | 4 | `[BLOCKING]` | Honest `G0.2` record (`all_passed: false` on `λ_p` & GC-shift arm; no reruns/new seeds) + add `λ_p` and 3 GC-arm rows to `fig_cp0_g02_null_calibration.png` *(deviations accepted by O.J.R. 2026-12-03)* | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
| 15 | 4 | `[BLOCKING]` | Real-sequence `CP1`-path non-exchangeable null calibration (`>= 500` labelings: Arm a alternating 1-Mb segments, Arm b top vs bottom GC tercile after 1:1 matching, Arm c overlapping oracle-fail, Arm d Claim A block-shift) | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
| 16 | 4 | `[BLOCKING]` | Unified whole-147bp validity + edge-unbiased controls + real-dataset mask-edge diagnostics; 1:1 composition matching & `N_ctrl_matched >= 5,000` floor (yeast dropped from `G1.B`); `GSE296340` bigWig format audit; local `data/staged/` tables | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
| 17 | 4 | `[WORDING]` | ACF scope, conservative MDEs, `g=13` base / `12` step gap, `2.0 SE` + AR(1) Markov in `G0.1(3)`, yeast mask wording, train-fold `M0` scaler, MNase tie-break/`>=med` share, Panel C actual simulated `r_obs(d)`, `11` `-US` `SBS28` samples | `VERIFIED_CLOSED (Fable)` | `6f494e5` |
