# Pass 21 Confirmatory Handoff — Single-Shot `VAL_DEV` Execution (`AUDIT 2`, 2026-12-15)

- **Audit Target:** `AUDIT 2` (`VAL_DEV`) Confirmatory Verification of Corduroy Endpoints 1–4 and Exploratory Endpoint E under `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md` & Pass 20c Run Conditions 1–6 (`154e7b8`).
- **Governance Status:** **Single-shot `VAL_DEV` run complete; `splits/CORDUROY_DEV_LOCK.json` immediately re-sealed (`val_dev_sealed = true`, `vault_final_sealed = true`, `authorized_*_commit = null`).** Zero §6 items were evaluated; `VAULT_FINAL` was never touched or unlocked.

---

## 1. Provenance, Binary & Diff Verification (Pass 20c Run Conditions 1–6)

| Check | Value / Result |
|---|---|
| **Pass 20c Clearance Commit** | `154e7b88211e7f1de52ff331eb0a881b23df92a6` (zero open steers) |
| **O.J.R. Written Authorisation** | `2026-12-15 00:06 UTC` (Endpoints 1–4 and exploratory E only) |
| **Pre-Run Authorised Commit (`<AUTH_SHA>`)** | `676a30668291454ad5e6f399d858f140d88824a9` (`LAB_NOTEBOOK.md` Entry 19a only) |
| **Pre-Run Diffs vs `49118f5` & `2bfe929` (Cond 1)** | Empty (`0` bytes on `rust`, `corduroy_guard.py`, `corduroy_valdev_runner.py`, `data_loaders.py`, `test_corduroy_lock.py` vs `49118f5`, and on `investigations`, `tests`, `rust`, `splits` vs `2bfe929`) |
| **Single-File Unlock Commit (`<UNLOCK_SHA>`)** | `07f7eae5ef4c8f81815dd4fa94cbdf0abe4719cf` (`git diff --name-only <AUTH_SHA> HEAD` strictly `["splits/CORDUROY_DEV_LOCK.json"]`; `lock_sha256 = d84be29cd26b939588bd6722f654ae022cd2964285951dfafc05a16ab2784752`) |
| **Commits While Unlocked (Cond 6)** | **Zero** (`0` commits between `07f7eae` and immediate re-seal) |
| **Extension `.so` SHA256 (Pre-Run & Post-Reseal, Cond 2)** | `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (`rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so`) |
| **Pre-Unlock Tests (`154e7b8`)** | `test_corduroy_lock.py -O`: `3/3 OK`; `test_stage_assets.py` + `test_corduroy_parity.py`: `9/9 OK` |
| **Post-Reseal Lock Test (`-O`)** | `test_corduroy_lock.py -O`: `3/3 OK` (`0.059s`) |
| **Untouched Code Diff at Final Handoff Commit** | Empty vs `49118f5` (engine/guard/runner/loaders/lock-test) & empty vs `2bfe929` (`investigations`, `tests`, `rust`) |

---

## 2. Single-Shot `VAL_DEV` Results vs `DEV` Benchmark (Endpoints 1–4 & Exploratory E)

Sources: `investigations/structural_decomposition/results/corduroy_endpoints_val_dev.json` (`68.1s`, `VmHWM = 6.18 GB`, `caller_sha256 = 72ebeb35c1b7edbf8463ee3679c94a0fc7d3ceb382c8a83fede8d5e7b2233260`) and `corduroy_endpoints_dev_benchmark.json`.

| Endpoint | Metric | `DEV` Benchmark | `VAL_DEV` Confirmatory | `VAL_DEV` `pass` |
|---|---|---|---|---|
| **EP1: `PFV_WT - PFV_Naked`** (`mr=6`) | `p_coh_cmf_diff` (`95% CI`, `P`) | `+0.24823` `[+0.22145, +0.28398]` (`P=0.001`) | **`+0.29368`** `[+0.25155, +0.34362]` (`z=13.36, P=0.001`; `n_wt=9,338, n_nak=112,555`) | **`true`** |
| **EP2: `UV_CPD_Cell - UV_CPD_Naked`** (`mr=1`) | `p_coh_cmf_diff` (`95% CI`, `P`) | `+0.00805` `[+0.00602, +0.01012]` (`P=0.001`) | **`+0.00774`** `[+0.00535, +0.01029]` (`z=6.74, P=0.001`; `n_cell=132,629, n_nak=132,966`) | **`true`** |
| **EP3: `SBS17b` Donor Het** (`mr=6`) | `p_donor_het` / `I²` / `tau²_DL` (`95% CI`) | `P=0.001`, `I²=65.2%`, `tau²=+0.02863` `[+0.01197, +0.05000]` | **`P=0.001`, `I²=53.4%`, `tau²=+0.03045`** `[+0.01215, +0.05195]` (`k=156/282, I²_DL=67.3%, n=41,342, n_donors=281`) | **`true`** |
| **EP4: `Chem - MNase` Compartments** (`mr=1`) | `block_gc` `rho_diff` (`95% CI`, `P_shift`) | `+0.1154` `[+0.1029, +0.1270]` (`P=0.001`) | **`+0.1327`** `[+0.1163, +0.1501]` (`P_shift=0.001`; `rho_chem=+0.0797, rho_mnase=-0.0529`; `38,129` blocks, `144` 5-Mb clusters) | **`true`** |
| *(EP4 Secondary)* | `near_tss` / `exonic` / `ctcf` `diff` (`P_shift`) | `+0.0488 / +0.0400 / +0.0433` (`P=0.001`) | **`+0.0485 / +0.0380 / +0.0527`** (`P_shift=0.001 / 0.001 / 0.001`) | — |
| **EP-E: `PROseq_HS30_Elongating`** (`mr=20`) | `pCoh` / `on_sb` / `phi` / `diff_vs_TxCtrl` | `+0.00413 / +0.04789 / -67.3°->+67.7° / +0.00402` (`P=0.001`) | **`+0.00402 / +0.04340 / -63.2°->+63.6° / +0.00410`** `[+0.00238, +0.00653]` (`P=0.001`; `TxCtrl=-0.00008, P=0.286`) | **`true`** (`exploratory_pass`) |
| **EP-E: `PROseq_NHS_Elongating`** (`mr=20`) | `pCoh` / `on_sb` / `phi` / `diff_vs_TxCtrl` | `+0.00525 / +0.05989 / -60.1°->+60.4° / +0.00536` (`P=0.001`) | **`+0.00501 / +0.05640 / -66.6°->+66.9° / +0.00512`** `[+0.00281, +0.00780]` (`P=0.001`; `TxCtrl=-0.00011, P=0.123`) | **`true`** (`exploratory_pass`) |

---

## 3. Claims-to-Artifacts Ledger

- `splits/CORDUROY_DEV_LOCK.json`: sealed (`mode: "DEV_ONLY"`, `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`).
- `investigations/structural_decomposition/results/logs/corduroy_valdev_stage_20261215.log`: full stdout/stderr of single-shot `stage_corduroy_split_assets.py --split VAL_DEV` (`221.68s`, `caller_sha256 = 020e46903af227dd16c906527d5472a24911e7c5b5ebed50e57c90c44cb9b825`, `436,873` MNase dyads, `PROseq` counts & asset SHA256s).
- `investigations/structural_decomposition/results/logs/corduroy_valdev_runner_20261215.log`: full stdout/stderr of single-shot `corduroy_valdev_runner.py --split VAL_DEV` (`68.10s`, `VmHWM = 6.18 GB`, `caller_sha256 = 72ebeb35c1b7edbf8463ee3679c94a0fc7d3ceb382c8a83fede8d5e7b2233260`).
- `investigations/structural_decomposition/results/corduroy_endpoints_val_dev.json`: complete JSON output of all pre-registered endpoints (1–4) and exploratory Endpoint E with embedded provenance block matching `<AUTH_SHA> = 676a3066...` and `<UNLOCK_SHA> = 07f7eae5...`.
- `LAB_NOTEBOOK.md` (`Entries 19a–19b`) & `AUDIT_STATE.md`: pre-run hash/authorization log and post-reseal verification record.

---

## 4. Copy-Paste Prompt for Claude Fable (Pass 21 — `AUDIT 2` `VAL_DEV` Verification)

```text
AUDIT (Pass 21 — AUDIT 2 VAL_DEV Single-Shot Confirmatory Verification): Please audit docs/audit/HANDOFF_AUDIT_21_VAL_DEV.md, splits/CORDUROY_DEV_LOCK.json, investigations/structural_decomposition/results/corduroy_endpoints_val_dev.json, investigations/structural_decomposition/results/logs/corduroy_valdev_stage_20261215.log, investigations/structural_decomposition/results/logs/corduroy_valdev_runner_20261215.log, LAB_NOTEBOOK.md (Entries 19a-19b), and AUDIT_STATE.md.
Verify Pass 20c Run Conditions 1-6: (1) AUTH_SHA=676a30668291454ad5e6f399d858f140d88824a9 has zero code diff vs 49118f5 (engine/guard/runner/loaders/lock-test) and 2bfe929 (investigations/tests/rust/splits); UNLOCK_SHA=07f7eae5ef4c8f81815dd4fa94cbdf0abe4719cf changed ONLY splits/CORDUROY_DEV_LOCK.json; zero commits while unlocked; (2) .so SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1 logged before run and unchanged after re-seal; (3) single-shot staging + runner logs & corduroy_endpoints_val_dev.json match provenance and show all 4 pre-registered endpoints (EP1-EP4) + Exploratory E pass=true at P=0.001; (4) VAL_DEV & VAULT_FINAL re-sealed (test_corduroy_lock.py -O 3/3 OK) and zero §6 items evaluated.
Please record your Pass 21 AUDIT 2 verdict in docs/audit/AUDIT_LOG.md and note whether any follow-up pre-registration (or VAULT_FINAL confirmation) is cleared.
```
