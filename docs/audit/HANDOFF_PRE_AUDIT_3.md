# Pre-`AUDIT 3` Diff-Only Verification Handoff (Pass 12 — Closure of Pass 11 Steers 39 & 40 / Steers 36 & 31 Procedure)

> **Governance Gate:** `Mode B — CONFIRMATORY — AWAITING PASS 12 DIFF-ONLY VERIFICATION (BEFORE ANY VAULT_FINAL READ)`
> **Locked `AUDIT 3` Code Commit (`Steer 39`, Unamended):** **`48caec5c186b97be0fc73275b13a9a2630551823` (`48caec5`)** — **ZERO statistical, seed, arm-list, or evaluator changes vs. Pass-11-verified `f0fc719`** (`git diff f0fc719..48caec5 -- pilot/` touches only safeguard/preflight/logging/test code; `git diff 48caec5..HEAD -- pilot/` == EMPTY; ZERO Python `assert`s anywhere in `pilot/audit3_*.py`).
> **Machine-Checked Lockfile (`797d948`):** `splits/AUDIT3_LOCK.json` (`AUDIT3_LOCK_v2_STEER39`, `SHA256 = eab2d7cc667fe91aaf0ff104d5e87331a316ebd69d2f76d97b1a5b22dde0d1e5`; hard-bound — `--lock-file` removed) locking `48caec5` + **58 SHA256 hashes** (`15` scripts, `2` bigWigs, `33` pre-hashed track/reference inputs including all 9 Track 4 `cfDNA`/`1000G` files, `3` decompressed masks, `5` `DEV`/`VAL_DEV` ref JSONs).
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — **0 lines modified** across all frozen `pilot/`, `results/`, `splits/`).
> **Pass 11 Verified Closed:** Steers **32, 35, 37, and 38** (Pass 10 verified 33, 34, and Steer 31 `AUDIT 2` `(a)–(f)`).
> **`VAULT_FINAL` Seal Status:** **STRICTLY SEALED & UNTOUCHED** (`0` `*vault*` data/result files; `0` rows read from pre-hashed Track 4 inputs; `26/26` clean-tree `-O` safeguard tests & `9/9` clean-tree `-O` `DEV` parity groups passed).

---

## 1. Steer-by-Steer Closure Matrix (Pass 11 → Pass 12)

| Steer | Tag | Requirement | Closure & Exact Evidence |
|---|---|---|---|
| **39(a)** | `[BLOCKING]` | Replace `assert` at `audit3_vault_runner.py:186` & remove every other `assert` from run path; test `verify_fast_lo_split` on `DEV` & forced mismatch under `-O` | **Closed (`48caec5`, `fef5357`):** Replaced `assert` in `verify_fast_lo_split` (`audit3_vault_runner.py`) AND `audit3_stage_vault.py` with unconditional `RuntimeError`s (`grep -En "^\s*assert\b" pilot/audit3_*.py` = empty). `audit3_safeguard_tests.py` Test #26 runs `verify_fast_lo_split` on `DEV` `chr22` under `python -O` (`optimize=1`): passes `428/428` exact agreement and unconditionally raises `RuntimeError` (`n_agree=0/428`) on forced mismatch. |
| **39(b)** | `[BLOCKING]` | Preflight verifies existence + pre-registered SHA256 of EVERY required input for requested tracks before any vault row is read; pre-hash downloadable inputs without reading rows; verify staged vault dyads against QC record hash | **Closed (`48caec5`, `797d948`, `fef5357`):** Downloaded byte-level & ran `sha256sum` (`0` rows read) on all 9 new Track 4 inputs (`EE86274`, `EE86217`, `EE86275.tbi`, `1000G chr16+chr20` + `.tbi`s) and locked all 33 plain inputs + 2 bigWigs + 3 decompressed masks in `splits/AUDIT3_LOCK.json` (`797d948`). `enforce_preflight_safeguards()` verifies every input needed by `--tracks` (plus decompressed masks & staged `VAULT_FINAL` dyads SHA256 vs `results/audit3_vault_dyads_qc.json`) BEFORE opening any log or reading any vault row. |
| **39(c)** | `[BLOCKING]` | Remove `--lock-file`; log lock SHA256; refuse unless `DEV`/`VAL_DEV` ref JSONs equal their `0cce49b`/`766b81a` git blobs; log interpreter flags everywhere | **Closed (`48caec5`, `fef5357`):** Removed `--lock-file` from `audit3_stage_vault.py` and `audit3_vault_runner.py` (CLI refusal tests #4–#5 verify `rc=2`). Every header & JSON records `LOCK_FILE_SHA256` and `INTERPRETER_FLAGS` (`optimize`, `cwd`, etc.). Preflight checks all 5 `DEV`/`VAL_DEV` ref JSONs against BOTH `splits/AUDIT3_LOCK.json` AND `git show <rev>:<rel>` at `0cce49b`/`766b81a`. |
| **39(d)** | `[BLOCKING]` | Add tests for modified tracked file, missing input under (b), hash mismatch under (b), and real error-path traceback capture | **Closed (`fef5357`):** Executed `python -O -u pilot/audit3_safeguard_tests.py` on clean **`797d948`** (`GIT_CLEAN=True`, `optimize=1`, with committed `splits/AUDIT3_LOCK.json`): **26/26 passed**, covering modified tracked file (`#9`), missing bigWig/input (`#12, #14`), input/mask/dyads-QC/ref-JSON hash & git-blob mismatches (`#15–#19`), and real production `audit3_stage_vault.py` subprocess error-path traceback + header + lock SHA256 + `optimize=1` capture (`#25`). |
| **36 & 31** | `[BLOCKING]` | Close remaining Steer 36 & Steer 31 (procedure) defects | **Closed** jointly by Steer 39 `(a)–(d)` and clean-tree `-O` re-runs of both test suites (`26/26` safeguards on `797d948` + `9/9` `DEV` parity groups on `fef5357`, `473.1s`, exact `SBS17b` `24.981 / 0.3713 / 178.63°`). |
| **40(a–d)** | `[WORDING]` | (a) Disclose `f0fc719` amend history & earlier parity runs; (b) stream test logs line-by-line; (c) O.J.R. names exact `--expected-head` on unseal; (d) never delete material referenced by open steers | **Closed:** (a) Full `2d78b86 → abb7f53 → f0fc719` amend history & edits (`PFV_Naked` test seed `4001→4002`, `A_rot` rounding `5→4`, empty-`"chr2"` key-leak fix in `_load_cfdna_short_split`) disclosed in `LAB_NOTEBOOK.md` Entry 8; all Pass 12 commits are linear & unamended. (b) Both test suites stream logs line-by-line (`buffering=1` + `flush()` + traceback capture). (c) `docs/AUDIT3_PREREGISTRATION.md` §4 requires O.J.R. to name exact 40-char `PREREG_FINAL_COMMIT` as `--expected-head` on unseal. (d) Zero open-steer artifacts deleted. |

*(Steers 26 & 30 remain `OPEN (pre-release)` intentionally so all frozen `0cce49b` files stay 100% unmodified through `AUDIT 3`.)*

---

## 2. Claims-to-Artifacts Ledger (Pass 12 Diff-Only Scope)
- **Linear Commits Since Pass 11 (`ed60759`):** `48caec5` (Steer 39 code, 0 statistical diffs vs `f0fc719`) → `797d948` (58-hash `splits/AUDIT3_LOCK.json` v2) → `fef5357` (clean-tree `-O` `26/26` safeguard proof) → `HEAD` (`PREREG_FINAL_COMMIT`: clean-tree `-O` `9/9` `DEV` parity proof + synced docs).
- [`splits/AUDIT3_LOCK.json`](../../splits/AUDIT3_LOCK.json) (`SHA256 = eab2d7cc...`) — 58 pre-registered SHA256s (`48caec5` + 15 scripts + 2 bigWigs + 33 inputs + 3 decompressed masks + 5 ref JSONs)
- [`results/audit3_safeguard_tests.json`](../../results/audit3_safeguard_tests.json) (`fcf4ec48...`) & [`results/audit3_safeguard_tests_raw_log.txt`](../../results/audit3_safeguard_tests_raw_log.txt) (`0c6c5eff...`) — Clean `797d948` `python -O` `26/26` refusal proof (`git_is_clean: true`, `optimize: 1`)
- [`results/audit3_dev_parity_test.json`](../../results/audit3_dev_parity_test.json) (`402c1547...`) & [`results/audit3_dev_parity_raw_log.txt`](../../results/audit3_dev_parity_raw_log.txt) (`99528cd6...`) — Clean `fef5357` `python -O` `9/9` parity re-run (`git_is_clean: true`, `optimize: 1`, `473.1s`)
- [`docs/AUDIT3_PREREGISTRATION.md`](../AUDIT3_PREREGISTRATION.md), [`AUDIT_STATE.md`](../../AUDIT_STATE.md), [`LAB_NOTEBOOK.md`](../../LAB_NOTEBOOK.md) (Entry 8) — Final pre-unseal state, clean-tree commit chain (`PREREG_FINAL_COMMIT → AUDIT3_STAGE_COMMIT → AUDIT3_TRACKS_COMMIT`), & Steer 40 disclosures

---

## 3. Copy-Paste Prompt for Claude Fable (Pass 12 — Diff-Only Steer 39/40 Verify Before `AUDIT 3` Unseal)

```text
Please run Pass 12 (read-only, diff-only from `f0fc719` per Pass 11 line 1197) to verify closure of Pass 11 Steers 39 & 40 (and with them Steer 36 & Steer 31 procedure) before O.J.R. authorizes `VAULT_FINAL` unseal.
Inspect `git diff f0fc719..48caec5 -- pilot/` (confirming zero statistical edits and zero `assert`s in `pilot/audit3_*.py`), `splits/AUDIT3_LOCK.json` (commit `797d948`, 58 locked hashes), `results/audit3_safeguard_tests.json` + `_raw_log.txt` (clean `797d948` `-O`, 26/26 passed), `results/audit3_dev_parity_test.json` + `_raw_log.txt` (clean `fef5357` `-O`, 9/9 passed), and `docs/audit/HANDOFF_PRE_AUDIT_3.md`, `docs/AUDIT3_PREREGISTRATION.md`, `AUDIT_STATE.md`, and `LAB_NOTEBOOK.md` (Entry 8).
Verify: (1) frozen `0cce49b` files remain untouched, `git diff 48caec5..HEAD -- pilot/` is empty, and `VAULT_FINAL` remains sealed; (2) Steer 39(a)–(d) (zero run-path `assert`s + `verify_fast_lo_split` `-O` test, preflight 58-hash input/mask/dyad-QC locks, `--lock-file` removed + ref-JSON git-blob checks + lock SHA256 & interpreter flags logged, 26/26 tests incl. modified tracked file, missing/mismatched inputs & real production error-path traceback); and (3) Steer 40(a)–(d) disclosures & streamed logs.
Note that upon Pass 12 clearance, O.J.R. will issue explicit unseal authorization naming the exact 40-character HEAD commit SHA to pass as `--expected-head` (Steer 40c).
Append Pass 12 to `docs/audit/AUDIT_LOG.md` with your clearance verdict for single-shot `AUDIT 3` (`VAULT_FINAL` unseal).
```
