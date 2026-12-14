# Pass 20 `DEV` Audit Handoff — `Corduroy` Steers 68–72 Resolution & Frozen `VAL_DEV` Runner

- **Date:** 2026-12-14
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT (PASS 20)`** *(Strict `DEV`-only candidate freeze containing frozen `VAL_DEV` staging & endpoint scripts)*
- **Frozen `DEV` Candidate Commit (Code, Rust Engine, Tests, Staging, Runner, JSONs, Plot, Pre-Reg, Notebook):** **`49118f5296d68bddb2e0c7cf49e9edaafc194a0f`** (`49118f5`)
- **Held-Out Split Seal Status (`Steers 50a–c, 68a–d`):** **`VAL_DEV` = SEALED (0 reads / 0 writes)** | **`VAULT_FINAL` = SEALED (0 reads / 0 writes)** in [`splits/CORDUROY_DEV_LOCK.json`](../../splits/CORDUROY_DEV_LOCK.json).
- **Updated Restricted Pre-Registration:** [`docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`](../CORDUROY_VAL_DEV_PREREGISTRATION.md) — **Endpoints `1–4` + Exploratory `E` ONLY**, naming both [`investigations/stage_corduroy_split_assets.py`](../../investigations/stage_corduroy_split_assets.py) and [`investigations/corduroy_valdev_runner.py`](../../investigations/corduroy_valdev_runner.py) (`Steer 70d`).

---

## 1. Steer-by-Steer Resolution Ledger (Pass 19 Steers 68–72)

| Steer | Tag | Resolution Implemented & Verified (`49118f5`, `DEV` Only) | Verified Artifact |
|---|---|---|---|
| **68** | `[BLOCKING]` | **(a)** Replaced `HEAD == authorized_commit` in `corduroy_guard.py` with `_verify_git_unlock`: requires 40-char hex `authorized_commit` to be an ancestor of `HEAD` (`git merge-base --is-ancestor`), `git diff --name-only <authorized> HEAD == ["splits/CORDUROY_DEV_LOCK.json"]`, and clean tracked working tree. **(b)** Added `test_default_path_git_unlock_and_caller_enforcement` in `test_corduroy_lock.py` exercising a real temporary git repo through the default `DEFAULT_LOCK_PATH` path (`1` legitimate two-commit unlock PASS + `4` FAIL cases: untracked caller, dirty tree, post-freeze commit drift, wrong SHA; `3/3 OK` under `python -O`). **(c)** Added `_verify_caller_script` (refusing untracked/dirty/stdin callers and logging tracked caller SHA256 in `_provenance`) plus `guarded_np_load` / `guarded_gzip_open` routed through all 6 split cache loads in `data_loaders.py`. **(d)** Updated §5.2 of `CORDUROY_VAL_DEV_PREREGISTRATION.md` with the exact two-commit unlock workflow. | `investigations/corduroy_guard.py`, `investigations/k_twins_power/data_loaders.py`, `tests/test_corduroy_lock.py`, `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md` |
| **69** | `[BLOCKING]` | **(a)** Recorded `200`-rep twin-null `p_donor_het` pre-fix: `SBS17b` rejected `19/200 = 0.0950` (`0.0150` at `p<=0.01`; `+1` above one-sided 99% bound `0.090` and at exact two-sided ceiling `0.095`), `SBS7a` rejected `15/200 = 0.0750` (`0.0200` at `0.01`). **(b)** Replaced the across-donor cluster shuffle in `decompose.rs` (`donor_summary`) with **in-place `10-kb` block-level Rademacher sign-flips** (`200`-rep post-fix calibration): **`SBS17b = 10/200 = 0.0500` (`1/200 = 0.0050` at `0.01`; real `SBS17b p_donor_het = 0.0010, I^2 = 65.2%`)**, **`SBS7a = 17/200 = 0.0850` (`4/200 = 0.0200` at `0.01`; real `p = 0.1260`)**, **`uniform N=70k, mr=6 = 7/200 = 0.0350` (`1/200 = 0.0050` at `0.01`)** — all inside two-sided (`[0.015, 0.095]`, `[0.000, 0.030]`) and one-sided (`0.090`, `0.030`) 99% bounds. **(c)** Replaced unfalsifiable `tau^2_DL` leg with **`tau2_dl_ci95_lo > 0.0`** via committed `compute_global_donor_tau2_dl` (`n_matched >= 10` & `>= 2` macro-blocks, `ref_phi_deg = -179.97°`, `1,000`-rep bootstrap): `DEV` = **`0.02863 [0.01197, 0.05000]`** (`k = 180 / 283`, `I^2_DL = 74.4%`). **(d)** Disclosed `Q2` interval **`[0.00000, 0.06640]`** (`0.03390`). | `rust/corduroy-core/src/decompose.rs`, `results/pass20_steers69_71_dev.json`, `results/corduroy_endpoints_dev_benchmark.json`, `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md` |
| **70** | `[BLOCKING]` | **(a–d)** Committed single frozen runner [`investigations/corduroy_valdev_runner.py`](../../investigations/corduroy_valdev_runner.py) (Endpoints `1–4` + `E`, guard first, literal params/seeds) and split asset staging script [`investigations/stage_corduroy_split_assets.py`](../../investigations/stage_corduroy_split_assets.py) (both immediately raise `PermissionError` on `--split VAL_DEV`). Verified `--split DEV` reproduces §3.1 benchmarks (`EP1 +0.24823 [0.22145, 0.28398]`, `EP2 +0.00805 [0.00602, 0.01012]`, `EP3 p=0.0010, tau^2_DL=+0.02863 [+0.01197, +0.05000]`, `EP4 diff=+0.1154 [+0.1029, +0.1270] P=0.0010`). Named both paths in pre-reg header & §5.2. | `investigations/corduroy_valdev_runner.py`, `investigations/stage_corduroy_split_assets.py`, `results/corduroy_endpoints_dev_benchmark.json`, `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md` |
| **71** | `[BLOCKING]` | **(a,b)** Reclassified `strands * -1` flip strictly as an **orientation check** and added a 1:1 `(chrom, strand)`-matched elongating gene-body pseudo-event falsifying control (`TxCtrl`, drawn from `62,690,334` `+` and `60,487,140` `-` valid `DEV` gene-body bases, `seed=20262071`, `mr=20`). Both real arms clear `TxCtrl` cleanly in `compare_pair` (`HS30` `diff = +0.00402 [+0.00288, +0.00528], P <= 0.001` [`TxCtrl +0.00010, P=0.157`]; `NHS` `diff = +0.00536 [+0.00422, +0.00670], P <= 0.001` [`TxCtrl -0.00011, P=0.140`]). Pre-registered `Real - TxCtrl` contrast in §3.1 & §4. | `run_pass20_steers69_71_dev.py`, `corduroy_valdev_runner.py`, `pass20_steers69_71_dev.json`, `corduroy_endpoints_dev_benchmark.json` |
| **72** | `[WORDING]` | **(a)** Reclassified `SBS5` -> positive (`11` pos, `7` non-pos; `floor 0.005–0.010` catches `9/11` pos & `0/7` non-pos). **(b)** Noted `G{10}` (`N=368, 1` rep) excluded by low power. **(c)** Disclosed pooled `rot_het = 87/1200 = 0.0725` & conservative `pooled_z SD = 0.77–0.88`. **(d)** Fixed jitter ladder `Q1` rate (`1.00 -> 0.00`, `Q4` identifiable `1.00 -> 0.98 -> 0.00`). **(e)** Removed withdrawn G4 from mask-20 row & noted `PRO-seq` twin-null ran at `mr=1` vs Endpoint E at `mr=20`. **(f)** Rebuilt Panel B1 from single Pass 19 source (`steer64c_slope_diff_5mb_boot`). **(g)** Logged exact forensic cause of `19:01:36Z` atime change (`51a9efc7` `grep -rn 'coh_z'`, step `40/41`). | `LAB_NOTEBOOK.md` (Entry 18), `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`, `plot_pass19_summary.py`, `fig_pass19_biology_and_stage2c.png` |

---

## 2. Verification & Internal Audit (`9288bc98`) Log (`49118f5`)

1. **Internal Code & Data Integrity Reviewer (`9288bc98`):** Audited all Pass 20 Rust, Python, guard, staging, runner, JSON, plot, and doc edits -> **FIXED & PASS** (`0` Rust/guard/runner bugs; fixed Pass 19 `Q4` `tau^2_DL` note `[0.02863 -> 0.02844]` in `CORDUROY_VAL_DEV_PREREGISTRATION.md` line 50 and clarified `1.00 -> 0.98 -> 0.00` jitter phrasing in `LAB_NOTEBOOK.md` line 384; verified zero edits to frozen paths).
2. **All Post-Final-Edit Tests (verified cleanly at commit `49118f5`):**
   - `cargo test --release` (in `rust/`): **`12/12` passed, `0` warnings** (`cluster_tests 2/2 [1.99s]`, `core_tests 7/7 [0.03s]`, `decompose_tests 1/1 [0.51s]`, `translational_tests 2/2 [0.17s]`).
   - `python -m unittest discover -s tests -v`: **`26/26` OK (`16.375s`)** (`15/15` Corduroy + `11/11` `weft_phase` CLI/parity tests).
   - `python -O -m unittest tests/test_corduroy_lock.py -v`: **`3/3` OK (`0.060s`)**.
   - `python -m unittest tests/test_corduroy_parity.py -v`: **`8/8` OK (`1.433s`)**.

---

## 3. Claims-to-Artifacts Ledger & Visual Inspection (`O.J.R. Rule 11`)

| Suite / Claim | Regenerating Script | Output JSON / Artifact (`Peak VmHWM`) | Diagnostic Plot (`O.J.R. Rule 11`) |
|---|---|---|---|
| **Pre- vs Post-Fix Donor `200`-rep Twin & Uniform Nulls, `PRO-seq TxCtrl`, `SBS5` ROC (`Steers 69a/b, 71b, 72a`)** | `investigations/structural_decomposition/run_pass20_steers69_71_dev.py` | `investigations/structural_decomposition/results/pass20_steers69_71_dev.json` (`493.2s` initial / `606.2s` post-fix, `11.98 / 11.97 GB`) | — |
| **Frozen Pre-Registered Endpoints `1–4` + Exploratory `E` (`DEV` Reproduction, `Steers 69c, 70a/b`)** | `investigations/corduroy_valdev_runner.py --split DEV` | `investigations/structural_decomposition/results/corduroy_endpoints_dev_benchmark.json` (`94.5s`, `11.99 GB`) | [`fig_pass19_biology_and_stage2c.png`](../../investigations/structural_decomposition/fig_pass19_biology_and_stage2c.png) (Panel B1 unified, zero overlap) |
| **Split Asset Staging & Guard Refusal (`Steer 70c`)** | `investigations/stage_corduroy_split_assets.py` | CLI verification: `--split DEV` OK (`42.5s`), `--split VAL_DEV` immediate `PermissionError` | — |

---

## 4. Copy-Paste Prompt for Claude Fable (`Pass 20 DEV Audit — VAL_DEV Unlock Gate`)

```text
AUDIT (Pass 20 — Steers 68-72 Resolution & Frozen VAL_DEV Runner, commit 49118f5): Please audit docs/audit/HANDOFF_AUDIT_20.md, docs/CORDUROY_VAL_DEV_PREREGISTRATION.md, AUDIT_STATE.md, LAB_NOTEBOOK.md (Entry 18), investigations/corduroy_guard.py, tests/test_corduroy_lock.py, investigations/stage_corduroy_split_assets.py, investigations/corduroy_valdev_runner.py, rust/corduroy-core/src/decompose.rs (lines 2053-2154), and fig_pass19_biology_and_stage2c.png.
Verify: (1) Steer 68 ancestor/single-lockfile-diff + tracked-caller guard & default-path tests (python -O -m unittest tests/test_corduroy_lock.py -v -> 3/3), (2) Steer 69(a-d) pre- vs post-fix 200-rep donor twin-nulls/uniform null in results/pass20_steers69_71_dev.json & falsifiable global tau^2_DL in results/corduroy_endpoints_dev_benchmark.json, (3) Steer 70-71 frozen runner & PRO-seq TxCtrl DEV verification in corduroy_endpoints_dev_benchmark.json, and (4) Steer 72 wording & Panel B1 plot unification.
Record your Pass 20 verdict and VAL_DEV unlock readiness for commit 49118f5 in docs/audit/AUDIT_LOG.md; splits/CORDUROY_DEV_LOCK.json remains sealed (0 VAL_DEV/VAULT_FINAL reads).
```

---

## 5. Post-Audit `Steer 73(e,g)` Clarifications (Folded in Pre-Unlock Doc Commit)
- **Donor twin-null framing (`Steer 73e`):** Both the earlier donor shuffle (`19/200 = 0.0950` on `SBS17b`, at — not outside — the two-sided 99% bound `[0.015, 0.095]`) and the `10-kb` block sign-flip (`10/200` on `SBS17b`, `17/200` on `SBS7a`, `27/400 = 0.0675` pooled) lie within two-sided 99% binomial bounds.
- **Lock test case 3 (`Steer 73g`):** The `"dirty tracked caller"` test case in `tests/test_corduroy_lock.py` is refused by the clean-tree check (`_verify_git_unlock`) before reaching `_verify_caller_script`.
