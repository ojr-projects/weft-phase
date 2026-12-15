# Pass 24 Confirmatory Handoff — Single-Shot `VAL_DEV_ADDENDUM` Execution (`AUDIT 2B`, `2026-12-15`)

- **Audit Target:**
  1. Verify **`AUDIT 2B`** (`VAL_DEV_ADDENDUM`) single-shot execution against Pass 23 Run Conditions 1–7 (`80be25f`) and `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md` (`EP3b` + `DLD-1` `EP5a` vs. strand-oriented `7-mer` `TxCtrl` + non-gating descriptive `5b` [`20`-draw floor `p_emp = 0.048`]).
  2. Verify **Steer 80 `[WORDING]`** closed and confirm **`Steer 78a`** satisfaction so **`AUDIT 3` (`VAULT_FINAL`)** is ready for O.J.R.'s separate written unseal authorisation (`Steer 78g`) under `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md`.
- **Governance Status:** **Single-shot `AUDIT 2B` run complete; `splits/CORDUROY_DEV_LOCK.json` immediately re-sealed (`mode: "DEV_ONLY"`, `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`).** Zero commits were made while unlocked. **`VAULT_FINAL` remains sealed and has never been read by any Corduroy script.**

---

## 1. Provenance, Binary & Diff Verification (`Pass 23` Run Conditions 1–7)

| Check | Value / Result |
|---|---|
| **Pass 23 Clearance Commit** | `80be25f` (`docs/audit/AUDIT_LOG.md`, `AUDIT 2B` cleared above `9fc7aac`) |
| **O.J.R. Written Authorisation** | `2026-12-15 11:54 UTC` (single-shot `VAL_DEV_ADDENDUM` only; `vault_final_sealed = true`) |
| **Pre-Run Authorised Commit (`<AUTH_SHA>`)** | `698ffe1e129e789eef07268809da12511a8f9c29` (`LAB_NOTEBOOK.md` & `AUDIT_STATE.md` only) |
| **Condition 1 Diff (`9fc7aac..<AUTH_SHA>`)** | Empty (`0` bytes over `investigations`, `tests`, `rust`, `splits`, `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md`, `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md`) |
| **Single-File Unlock Commit (`<UNLOCK_SHA>`)** | `816b75d94774e05e5f9438b2ae8530d8d8fc9ae9` (`git diff --name-only <AUTH_SHA> HEAD` strictly `["splits/CORDUROY_DEV_LOCK.json"]`; `lock_sha256 = a03b9fd6704523b858fe6cd44787d75b4acd812dbb72546ee326cf97fa5da86c`, `vault_final_sealed = true`) |
| **Commits While Unlocked (`Condition 6`)** | **Zero** (`0` commits between `816b75d` and immediate re-seal) |
| **Frozen Script & Binary SHA256s (`Condition 2`, Pre-Run & Post-Reseal)** | `.so = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`; runner = `a5f23843dc2d4e8f8ce8feda5eed8b449a6c69fdf7f4e8844af6ed8ac5196d32`; stager = `846256f192570969f1db09ef8f1ac17071c8259366f695788258f106c7d3a31a` (unchanged) |
| **Pre-Unlock & Post-Reseal Lock/Safeguard Tests (`-O`)** | `test_corduroy_lock.py` + `test_corduroy_vault_safeguards.py` (`python -O`): **`6/6 OK`** pre-run (`3.008s`) and **`6/6 OK`** post-reseal (`2.767s`) |
| **Only New `VAL_DEV` Data File (`Condition 4`)** | `/home/oliver/data/weft_phase_ext/stage2b_dev_cache/proseq_gse144786_val_dev.npz` (`sha256 = 5b59f2c4b6e4563b951b9ba779558306eb79f09a2eb6bd5771e158ac498d6641`; all 9 existing `VAL_DEV` caches confirmed unchanged) |
| **Untouched Code Diff at Handoff Commit** | Empty vs `9fc7aac` over `investigations/*.py`, `rust/`, `tests/`, `docs/CORDUROY_*_PREREGISTRATION.md` |

---

## 2. Single-Shot `VAL_DEV_ADDENDUM` Results vs. `DEV` Benchmark (Held-Out `VAL_DEV` Chromosomes: `chr4/6/12/14/18/21`)

Sources: `investigations/structural_decomposition/results/corduroy_endpoints_val_dev_addendum.json` (`143.2s`, `VmHWM = 6.19 GB`, `caller_sha256 = a5f23843...`) and `corduroy_final_dev_benchmark.json`.

| Endpoint | Metric | `DEV` Benchmark | `VAL_DEV` (`AUDIT 2B`, Held-Out Chroms) | `VAL_DEV` `pass` |
|---|---|---|---|---|
| **`EP3b`: `SBS17b` Covariate Attribution** *(cautionary diagnostic)* | `Model A1` / **`Model A2`** `R²_het` (`P_perm_1000`) & `Model B` `ΔR²` | `A1 = 0.4294`, **`A2 = 0.8220`** (`P <= 0.001 (floor)`), `B ΔR² = +0.0013 (P_add = 0.641)` (`k = 180`) | `A1 = 0.3328` (`P <= 0.001 (floor)`), **`A2 = 0.7385`** (`dR²_above_A1 = +0.4056`, `P_perm <= 0.001 (floor)`), **`B ΔR² = +0.0497` (`P_add_wald = 0.0051`, `P_add_perm = 0.0030`)** (`k = 156/282, tau²_resid = 0.00645`) | **`true`** |
| **`EP5a`: `DLD1_Parental_0h` (`>=2r`)** (`mr=20` vs. `7-mer` `TxCtrl`) | `q1` / `on-sb` / **`diff_7mer`** (`95% CI`, `P`) | `+0.00687` / `+0.07206` / **`+0.00693`** (`P <= 0.001 (floor)`) | `+0.00631` / `+0.06869` / **`+0.00619`** `[+0.00433, +0.00886]` (`z = 4.82`, **`P <= 0.001 (floor)`**, `n_real = 49,145, n_ctrl = 101,927`); `rep2 = +0.00627 (P <= 0.001 (floor))` | **`true`** |
| *(DLD1_Parental Controls)* | `oracle_7m1-7m2` / `7m_ctrl` / `Paused` (`n=1,502`) | `-0.00003 (P=0.858)` / `P=0.352` | **`+0.00008 (P=0.727)`** / `+0.00012 (P=0.209)` / `Paused +0.01033 (P=0.107)` | — |
| **`EP5a`: `DLD1_NELFC_0h` (`>=2r`)** (`mr=20` vs. `7-mer` `TxCtrl`) | `q1` / `on-sb` / **`diff_7mer`** (`95% CI`, `P`) | `+0.00327` / `+0.03486` / **`+0.00329`** (`P <= 0.001 (floor)`) | `+0.00360` / `+0.03931` / **`+0.00358`** `[+0.00225, +0.00501]` (`z = 4.84`, **`P <= 0.001 (floor)`**, `n_real = 84,800, n_ctrl = 133,602`); `rep2 = +0.00352 (P <= 0.001 (floor))` | **`true`** |
| *(DLD1_NELFC Controls)* | `oracle_7m1-7m2` / `7m_ctrl` / `Paused` (`n=1,757`) | `-0.00006 (P=0.704)` / `P=0.604` | **`-0.00006 (P=0.735)`** / `+0.00002 (P=0.811)` / `Paused -0.00331 (P=0.517)` | — |
| **Non-gating `5b` Descriptive Companion** *(`gating: false`, exact `E_7mer(d)`, `20`-draw floor `p_emp = 0.048`)* | `K562_NHS` / `K562_HS30` / `DLD1_Par` / `DLD1_NELFC` `R_nb` (`max_on`, `P*`, `p_emp`) | `5.64 / 1.42 / 9.61 / 3.88` (all `p_emp = 0.048`, 20-draw floor) | **`1.64 / 3.35 / 4.30 / 5.38`** (`max_on = 0.02403 / 0.04061 / 0.06962 / 0.03246`, `P* = 10.34–10.44 bp`, all `p_emp = 0.048` [20-draw floor], `20p7_pass = 1, 1, 0, 1 / 20`; `prox-dist = +0.00545 [0.022], +0.00418 [0.070], +0.00494 [0.094], +0.00202 [0.194]`) | *(non-gating)* |

*(Note per Steer 80b: All 4 `EP5a` libraries are now promoted to the `AUDIT 3` `VAULT_FINAL` package under strand-oriented `7-mer` `TxCtrl`. On `VAL_DEV`, `K562` was tested against uniform `TxCtrl` [Pass 21] and against `7-mer` on `DEV` only, whereas `DLD-1` was tested directly against `7-mer` `TxCtrl` on `VAL_DEV` here.)*

---

## 3. Claims-to-Artifacts Ledger

- `splits/CORDUROY_DEV_LOCK.json`: immediately re-sealed (`mode: "DEV_ONLY"`, `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`).
- `investigations/structural_decomposition/results/logs/corduroy_audit2b_valdev_stage_20261215.log`: full stdout/stderr of single-shot `stage_corduroy_final_assets.py --split VAL_DEV` (`26.4s`, `caller_sha256 = 846256f1...`).
- `investigations/structural_decomposition/results/logs/corduroy_audit2b_valdev_runner_20261215.log`: full stdout/stderr of single-shot `corduroy_final_runner.py --mode VAL_DEV_ADDENDUM` (`143.2s`, `VmHWM = 6.19 GB`, `caller_sha256 = a5f23843...`).
- `investigations/structural_decomposition/results/corduroy_endpoints_val_dev_addendum.json`: full `VAL_DEV_ADDENDUM` JSON with embedded provenance (`head_sha = 816b75d9...`, `authorized_commit = 698ffe1e...`).
- `LAB_NOTEBOOK.md` (`Entries 22, 23a, 23b`) & `AUDIT_STATE.md` (Steer 80 applied).

---

## 4. Copy-Paste Prompt for Claude Fable (Pass 24 — `AUDIT 2B` Verification & `AUDIT 3` `VAULT_FINAL` Gate Check)

```text
AUDIT (Pass 24 — AUDIT 2B VAL_DEV_ADDENDUM Single-Shot Verification, Steer 80, & AUDIT 3 Pre-Clearance Check): Please audit docs/audit/HANDOFF_AUDIT_24_VAL_DEV_ADDENDUM.md, splits/CORDUROY_DEV_LOCK.json (at 698ffe1, 816b75d, and HEAD), investigations/structural_decomposition/results/corduroy_endpoints_val_dev_addendum.json, investigations/structural_decomposition/results/logs/corduroy_audit2b_valdev_stage_20261215.log, investigations/structural_decomposition/results/logs/corduroy_audit2b_valdev_runner_20261215.log, LAB_NOTEBOOK.md (Entries 22, 23a, 23b), and AUDIT_STATE.md.

Verify Pass 23 Run Conditions 1-7 & Steer 80: (1) AUTH_SHA=698ffe1e129e789eef07268809da12511a8f9c29 has zero diff vs 9fc7aac on investigations/tests/rust/splits/CORDUROY_*_PREREGISTRATION.md; UNLOCK_SHA=816b75d94774e05e5f9438b2ae8530d8d8fc9ae9 changed ONLY splits/CORDUROY_DEV_LOCK.json (keeping vault_final_sealed=true); zero commits while unlocked; (2) .so (68a1a948...), runner (a5f23843...), and stager (846256f1...) SHA256s match before unlock and after re-seal; (3) single-shot staging + runner logs & corduroy_endpoints_val_dev_addendum.json match provenance and show EP3b (A2 R2=0.7385, B dR2=+0.0497 P=0.003) and DLD-1 EP5a (Parental +0.00619, NELFC +0.00358, P<=0.001 (floor), inline 7m1-7m2 oracles null) all pass=true, with non-gating descriptive 5b marked gating=false; (4) VAL_DEV & VAULT_FINAL re-sealed (test_corduroy_lock.py + test_corduroy_vault_safeguards.py -O 6/6 OK) and Steer 80 wording closed.

Please record your Pass 24 AUDIT 2B verdict in docs/audit/AUDIT_LOG.md and confirm whether Steer 78 is now cleared down to Steer 78(g) so single-shot AUDIT 3 (VAULT_FINAL) is cleared for O.J.R.'s separate written unseal order under docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md and Run Conditions 1-6 (keeping val_dev_sealed=true).
```
