# Pass 20b Check — Aborted `VAL_DEV` Staging Disclosure, Re-Seal & `greedy_thin_sorted` Fix

- **Date:** 2026-12-14
- **Governance Mode:** **`CONFIRMATORY — AWAITING PASS 20B STAGING FIX CLEARANCE`**
- **Held-Out Seal Status:** **`VAL_DEV` = RE-SEALED** | **`VAULT_FINAL` = SEALED** in [`splits/CORDUROY_DEV_LOCK.json`](../../splits/CORDUROY_DEV_LOCK.json) (`val_dev_sealed: true, vault_final_sealed: true, authorized_val_dev_commit: null`).
- **Pre-Fix Unlock / Aborted Staging Commit:** `16b236e1b8e6f498da4ff1fbf7f424fbe8f5a1a9` (unlock referencing `f6dffa3f5b27e45ce29aa63fd55c1824babc0507`).

---

## 1. Aborted `VAL_DEV` Staging Disclosure (`Steer 75a`: Read Only, Zero Outputs)
1. After Pass 20 cleared (`c5e56ac`), `f6dffa3` applied doc-only Steer 73 and `16b236e` unlocked `VAL_DEV` (`vault_final_sealed: true`).
2. Executing `investigations/stage_corduroy_split_assets.py --split VAL_DEV` passed the Steer 68 lock/provenance check (`caller_sha256 = a1518ad3343ca78f25ce0ce8574ac0b38424bddc48c5ef2680fb58681015dd12`), read held-out `VAL_DEV` sequences, masks, three sets of event caches (`SBS17b`, `PFV`, `UV_CPD`), downloaded raw `GSE36979_mnase_mids_combined_147.wig.gz` (`160.8 MB`), parsed `hg18` `VAL_DEV` chroms into memory, and crashed at line `154` with `TypeError: greedy_thin_positions() got an unexpected keyword argument 'd_min'` because `stage_corduroy_split_assets.py` imported `weft_phase.dsp.greedy_thin_positions` (`(positions, min_dist, seed)`) instead of `pilot.dsp_core.greedy_thin_sorted(positions, scores, d_min)` (`cp0_g03_dyads_and_acf.py:791, 806`). This branch was bypassed on `--split DEV` because `human_gse36979_mnase_dev_dyads.tsv.gz` already existed.
3. **Nothing was computed, summarised, or written:** `human_gse36979_mnase_valdev_dyads.tsv.gz` and `proseq_gse89230_val_dev.npz` do NOT exist, `corduroy_valdev_runner.py --split VAL_DEV` was NEVER run (`0` endpoints evaluated), and the raw crash log is preserved at [`investigations/structural_decomposition/results/logs/corduroy_valdev_stage_aborted_20261214.log`](../../investigations/structural_decomposition/results/logs/corduroy_valdev_stage_aborted_20261214.log). *(Corrected wording per Pass 20b `Steer 75a`; superseded for staging clearance by [`HANDOFF_AUDIT_20C.md`](HANDOFF_AUDIT_20C.md).)*

---

## 2. Minimal Diff & Preserved Binary/Engine Integrity
- **Changed code/test files vs. `49118f5`:** ONLY [`investigations/stage_corduroy_split_assets.py`](../../investigations/stage_corduroy_split_assets.py) (`greedy_thin_positions` -> `pilot.dsp_core.greedy_thin_sorted` + `proc.stdout.close()`) and new synthetic unit test [`tests/test_stage_assets.py`](../../tests/test_stage_assets.py).
- **Untouched since `49118f5` (`git diff --stat 49118f5 -- rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/k_twins_power/data_loaders.py tests/test_corduroy_lock.py` is empty):** Rust engine, compiled `_core.cpython-312-x86_64-linux-gnu.so` (`SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`), guard, cache loaders, and `corduroy_valdev_runner.py`.

---

## 3. Verification Commands & Copy-Paste Prompt for Claude Fable (`Pass 20b`)
- **Verified at commit `b427ff14b4aeb46ddab591462c86efd5b3bf846b` (`b427ff1`):**
  - `sha256sum rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (unchanged vs `49118f5`)
  - `python -O -m unittest tests/test_corduroy_lock.py -v`: **`3/3 OK`** (`0.065s`)
  - `python -m unittest tests/test_stage_assets.py -v`: **`1/1 OK`** (`0.003s`, `0` warnings)
  - `python -m unittest tests/test_corduroy_parity.py -v`: **`8/8 OK`** (`1.441s`)
  - `python -m unittest discover -s tests -v`: **`27/27 OK`** (`16.977s`)
  - `python investigations/stage_corduroy_split_assets.py --split VAL_DEV`: immediate `PermissionError` (`VAL_DEV` re-sealed)
  - `git diff --stat 49118f5 HEAD -- rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/k_twins_power/data_loaders.py tests/test_corduroy_lock.py`: **empty**
- See [`LAB_NOTEBOOK.md`](../../LAB_NOTEBOOK.md) Entry 18b.

```text
AUDIT (Pass 20b — Aborted VAL_DEV Staging Disclosure, Re-Seal & greedy_thin_sorted Fix, commit b427ff1): Please audit docs/audit/HANDOFF_AUDIT_20B.md, investigations/structural_decomposition/results/logs/corduroy_valdev_stage_aborted_20261214.log, git diff 49118f5 b427ff1 -- investigations/stage_corduroy_split_assets.py tests/test_stage_assets.py rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/k_twins_power/data_loaders.py, and splits/CORDUROY_DEV_LOCK.json.
Verify: (1) zero VAL_DEV MNase/PRO-seq caches or corduroy_endpoints_val_dev.json exist and VAL_DEV is re-sealed, (2) stage_corduroy_split_assets.py change is strictly the greedy_thin_sorted + proc.stdout.close() fix with synthetic unit test test_stage_assets.py passing, and (3) compiled .so SHA256 still equals 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1 and python -O test_corduroy_lock.py + test_corduroy_parity.py pass.
Record Pass 20b clearance in docs/audit/AUDIT_LOG.md so O.J.R. can authorize single-file VAL_DEV unlock at the clean HEAD immediately before the lock commit under Pass 20 Run Conditions 2-5.
```
