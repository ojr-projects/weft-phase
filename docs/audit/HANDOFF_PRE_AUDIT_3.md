# Pre-`AUDIT 3` Verification Handoff (Pass 10 — Steers 31–34 & `AUDIT 3` Pre-Registration)

> **Governance Gate:** `Mode B — CONFIRMATORY — AWAITING PASS 10 VERIFICATION (BEFORE ANY VAULT_FINAL READ)`
> **Locked `AUDIT 3` Code Commit (`Steer 31`):** `9cdd80ce97806a33f01035dc290133d384d25e43` (`9cdd80c`)
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — **0 lines modified** across all frozen `pilot/` and `DEV` `results/` files)
> **Accepted `AUDIT 2` (`VAL_DEV`) Commit:** `766b81a` (zero `VAL_DEV` re-runs performed; Steers 31 & 33 `AUDIT 2` updates are strictly document-only)
> **`VAULT_FINAL` Seal Status:** **STRICTLY SEALED & UNTOUCHED** (`0` `*vault*` data/result files on disk; `--confirm-vault-unseal` refusal verified on every invocation of `audit3_stage_vault.py` and `audit3_vault_runner.py`).

---

## 1. Steer-by-Steer Closure Matrix (Pass 9 → Pass 10)

| Steer | Tag | Requirement | Resolution & Exact Artifact |
|---|---|---|---|
| **31** | `[BLOCKING]` | `AUDIT 2` doc-only provenance `(a)–(f)` + airtight `AUDIT 3` pre-committed raw-log provenance & separate plotter | **Closed:** (1) `HANDOFF_AUDIT_2.md` §1, `AUDIT_STATE.md`, and `LAB_NOTEBOOK.md` Entry 5 now disclose all 6 `AUDIT 2` items `(a)–(f)` verbatim (uncommitted scripts, `15:31` re-plot `--summarize`, EC2 dyad staging + verbatim sanitized stdout, deleted intermediate manifests, post-guard vault counters, manifest omissions + verified local decompressed mask SHA256s). Zero `VAL_DEV` re-runs. (2) All `AUDIT 3` scripts committed at **`9cdd80c`** BEFORE any `VAULT_FINAL` read and named in `docs/AUDIT3_PREREGISTRATION.md` §1. `ProvenanceLedger` tees raw unedited `stdout+stderr` logs with git HEAD, dirty status, script SHA256s, all input SHA256s (incl. decompressed `.gz` masks, bigWigs, mouse DEV inputs, signature tables), and output SHA256s; per-machine manifests are never deleted; plotting lives strictly in separate `pilot/audit3_plot_figures.py` with zero hard-coded result literals. |
| **32** | `[BLOCKING]` | Complete `docs/AUDIT3_PREREGISTRATION.md` fixing every open `AUDIT 2` choice + committed `DEV` parity test vs frozen `0cce49b` | **Closed:** `docs/AUDIT3_PREREGISTRATION.md` locks bigWig accessions/SHA256s, pooled-median within-split dyad rule, exact 5×20 Mb `VAULT_FINAL` `cfDNA` coordinates, complete RNG seed table, `0°`/`180°` `A_rot` axis, frozen `DEV` reference `φ̂_DEV`/`amp_f0_DEV` per arm, separate `1000G chr16+chr20` `A1`-only sequence-level cell, F1 dropped / F2 not re-run / F3 locked, paired arms' naked `A2` reporting rule, and exact 15-arm slate (12 physical `A2`/docking + 1 separate `1000G A1`-only + 2 O.J.R.-authorized Snyder-2016 `cfDNA` donors `IH01`/`BH01` `[EXTENDED — O.J.R. 2026-12-04]` evaluated zero-shot against `IH02` frozen `DEV` reference; zero withdrawn arms return). Committed `DEV` parity test (`pilot/audit3_dev_parity_test.py` → `results/audit3_dev_parity_test.json`) passed **100% bit-for-bit** (`all_checks_passed: true`, `0.0` max abs diff across all 6 check groups). |
| **33** | `[WORDING]` | Correct `HANDOFF_AUDIT_2.md`, `AUDIT_STATE.md`, `LAB_NOTEBOOK.md` `(a)–(g)` | **Closed:** (a) F1 replaced with Pass 9 Finding 3 + JSON `antiphase_falsification_recurs` flag reconciled; (b) PFV/UV naked exact numbers reported (`cellular far exceeds naked`); (c) `1000G` separated as `A1`-only sequence-level claim; (d) `MLV` (`+1.278`) & `cfDNA` (`+0.436`) `A_rot` lo95 corrected; (e) `A1` joint-gate column added for all Tier-2 arms; (f) honest vault-guard & run wording; (g) `|Δφ|` rounding fixed (`2.2° / 6.8° / 0.5°`) & stale docstring disclosed. |
| **34** | `[WORDING]` | Confirm or refute Pass 9 Finding 7 (`SPI1`/`SOX2` `10.6 bp` band-edge peak with null `p_f0`); bundle code fix with Steer 26 pre-release | **Confirmed in docs:** Verified directly from `results/sandbox_v04_pioneer_tfs.json` (`SPI1` `P*=10.6, z=0.50, p_FWER=0.001, p_f0=0.783`; `SOX2` `P*=10.6, z=0.75, p_FWER=0.001, p_f0=0.589`) and `results/audit2_valdev_track3_f2.json`. Documented in `HANDOFF_AUDIT_2.md`, `AUDIT_STATE.md`, and `LAB_NOTEBOOK.md`; Track 3 code update stays bundled with Steer 26 pre-release to preserve `0cce49b` freeze through `AUDIT 3`. |

*(Steers 26 & 30 remain `OPEN (pre-release)` intentionally to keep all frozen `0cce49b` files 100% unmodified through `AUDIT 3`, per Pass 9 line 1005.)*

---

## 2. Independent Internal Review Summary (Fresh Subagent `Pre-AUDIT 3 Code & Governance Integrity Reviewer`)
- Verified `git diff 0cce49b -- pilot/dsp_core.py pilot/cp0_*.py pilot/cp1_*.py pilot/sandbox_*.py` = **0 lines**, `*vault*` files on disk = **0**, zero secrets/hostnames/private S3 paths, and exact recomputation of local decompressed mask SHA256s (`rmsk` `c7935a24...`, `trf` `33cfc4d5...`).
- Caught and fixed directly before Commit `9cdd80c`: (1) moved `--confirm-vault-unseal` guard to top of `audit3_vault_runner.py:main()` covering `--summarize` and no-arg runs; (2) completed imported script SHA256 lists in `audit3_stage_vault.py` and `audit3_vault_runner.py`; (3) tightened `assert fp.exists()` on mouse/signature inputs + symmetric `VAULT_FINAL` chrom assertion in `ProvenanceLedger`; (4) ran an isolated `/tmp` dry-run schema smoke test of `pilot/audit3_plot_figures.py` (0 `KeyError`s, dynamic bounds, added dashed `DEV` `IH02` curve to Panel D); (5) added explicit Steer 31 `(a)–(f)` summary bullet directly in `AUDIT_STATE.md`.

---

## 3. Claims-to-Artifacts Ledger
- [`docs/AUDIT3_PREREGISTRATION.md`](../AUDIT3_PREREGISTRATION.md) — Complete locked `AUDIT 3` pre-registration naming code commit `9cdd80c`
- [`pilot/audit3_vault_core.py`](../../pilot/audit3_vault_core.py), [`audit3_stage_vault.py`](../../pilot/audit3_stage_vault.py), [`audit3_vault_runner.py`](../../pilot/audit3_vault_runner.py), [`audit3_plot_figures.py`](../../pilot/audit3_plot_figures.py), [`audit3_dev_parity_test.py`](../../pilot/audit3_dev_parity_test.py) — Pre-committed `AUDIT 3` suite (`9cdd80c`)
- [`results/audit3_dev_parity_test.json`](../../results/audit3_dev_parity_test.json) — Committed Steer 32 `DEV` parity test output (`all_checks_passed: true`)
- [`docs/audit/HANDOFF_AUDIT_2.md`](HANDOFF_AUDIT_2.md), [`AUDIT_STATE.md`](../../AUDIT_STATE.md), [`LAB_NOTEBOOK.md`](../../LAB_NOTEBOOK.md) — Steers 31, 33, 34 amended `AUDIT 2` record

---

## 4. Copy-Paste Prompt for Claude Fable (Pass 10 — Pre-`AUDIT 3` Verification)

```text
Please run Pass 10 (read-only) to verify closure of Pass 9 Steers 31, 32, 33, and 34 before any VAULT_FINAL read.
Inspect `docs/audit/HANDOFF_PRE_AUDIT_3.md`, `docs/AUDIT3_PREREGISTRATION.md`, `docs/audit/HANDOFF_AUDIT_2.md`, `AUDIT_STATE.md`, `LAB_NOTEBOOK.md`, and `results/audit3_dev_parity_test.json`, plus the pre-committed AUDIT 3 suite at commit `9cdd80c` (`pilot/audit3_{vault_core,stage_vault,vault_runner,plot_figures,dev_parity_test}.py`).
Confirm: (1) frozen `0cce49b` files are untouched and `VAULT_FINAL` remains sealed; (2) Steer 31 (`AUDIT 2` a–f disclosures + `AUDIT 3` pre-committed raw-log provenance & separate plotter), Steer 32 (all pre-registration locks + committed `DEV` parity test + O.J.R.'s 2026-12-04 explicit extension adding +2 Snyder-2016 `cfDNA` donors `IH01` & `BH01` evaluated zero-shot against `IH02` frozen `DEV`), Steer 33 (a–g), and Steer 34 confirmation are closed.
Note O.J.R. visually cleared both `AUDIT 2` Stipulation-S1 plots and authorized the +2 `cfDNA` donor extension; Steers 26 & 30 remain deferred pre-release to preserve `0cce49b` through `AUDIT 3`.
Append Pass 10 to `docs/audit/AUDIT_LOG.md` with your verdict on clearing `AUDIT 3` (`VAULT_FINAL` single-shot unseal).
```
