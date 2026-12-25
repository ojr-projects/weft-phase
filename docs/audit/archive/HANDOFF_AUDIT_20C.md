# Pass 20c `DEV` Audit Handoff — `Steers 74–75` Exact Staging Parity & Governance Disclosures

- **Date:** 2026-12-14
- **Governance Mode:** **`CONFIRMATORY — AWAITING PASS 20C AUDIT`**
- **Frozen `DEV` Staging-Parity Commit:** **`2bfe929825fb98931319dc093f023595b0f0c978`** (`2bfe929`)
- **Held-Out Split Seal Status:** **`VAL_DEV` = SEALED** | **`VAULT_FINAL` = SEALED** in [`splits/CORDUROY_DEV_LOCK.json`](../../splits/CORDUROY_DEV_LOCK.json) (`val_dev_sealed: true, vault_final_sealed: true, authorized_val_dev_commit: null`).
- **Engine & Runner Untouched Since `49118f5`:** `git diff --stat 49118f5 HEAD -- rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/k_twins_power/data_loaders.py tests/test_corduroy_lock.py splits` is **empty**; `_core.cpython-312-x86_64-linux-gnu.so` SHA256 = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`.

---

## 1. Steer-by-Steer Resolution (`Steers 74–75`)

| Steer | Tag | Resolution Verified (`2bfe929`, `DEV` Only) | Verified Artifact |
|---|---|---|---|
| **74a** | `[BLOCKING]` | Updated `stage_mnase_for_split` in [`investigations/stage_corduroy_split_assets.py`](../../investigations/stage_corduroy_split_assets.py) to load `d_min` dynamically from `results/cp0_g03_dyads_acf.json` (`human_GSE296340.spatial_acf.D_min_bp == 200`, zero literal) and removed the extra `np.argsort(pa)` lines so tie ordering matches `pilot/cp0_g03_dyads_and_acf.py:789–808` verbatim. Re-staging `DEV` reproduces all **`876,926`** rows in identical order (`0` missing, `0` extra, exact decompressed SHA256 match). | `stage_corduroy_split_assets.py`, `results/verify_stage_dev_parity.json` |
| **74b** | `[BLOCKING]` | Committed [`investigations/structural_decomposition/verify_stage_dev_parity.py`](../structural_decomposition/verify_stage_dev_parity.py) + [`results/verify_stage_dev_parity.json`](../structural_decomposition/results/verify_stage_dev_parity.json): `--tag pre_fix` on `b427ff1` exited **`1`** (`1,016,973` vs `876,926` MNase rows; `only_ref = 21,985`, `only_cand = 162,032`); `--tag post_fix` on `2bfe929` exited **`0`** (**`876,926 == 876,926`** MNase rows, exact decompressed SHA256 `c52df9a6c6589c613ba9c349f90992f5298721130829356a3a560e43b5aff16d`; **`132/132`** exact PRO-seq arrays). Also updated [`tests/test_stage_assets.py`](../../tests/test_stage_assets.py) to verify `D_min_bp = 200` on a synthetic peak separated by `160 bp`. | `verify_stage_dev_parity.py`, `verify_stage_dev_parity.json`, `tests/test_stage_assets.py` |
| **74c** | `[BLOCKING]` | Complete branch inventory for first-time `VAL_DEV` execution (below, §2). | `HANDOFF_AUDIT_20C.md` §2, `LAB_NOTEBOOK.md` Entry 18c |
| **74d** | `[BLOCKING]` | Chemical & MNase provenance verified directly from code (below, §3). | `HANDOFF_AUDIT_20C.md` §3, `LAB_NOTEBOOK.md` Entry 18c |
| **75a,b** | `[WORDING]` | Replaced `"Zero Held-Out Exposure"` in `LAB_NOTEBOOK.md` Entry 18b & `HANDOFF_AUDIT_20B.md` with the exact read-only statement (held-out sequences, masks, `SBS17b`/`PFV`/`UV_CPD` caches, and `hg18` MNase signal read into memory before crash; nothing computed, summarised, or written), and recorded in `LAB_NOTEBOOK.md` Entry 18c that no commit other than the single lock commit may be made while a held-out split is unlocked. | `LAB_NOTEBOOK.md` (Entries 18b–c), `HANDOFF_AUDIT_20B.md` |

---

## 2. First-Time `VAL_DEV` Execution Branches (`Steer 74c`)

| Asset / Loader Call | Existing `VAL_DEV` Cache on Disk? | Executes New Code on `VAL_DEV`? | How Exercised on `DEV` |
|---|---|---|---|
| `data_loaders.load_hg38_split_and_masks` (`hg38_val_dev_masks.npz`) | Yes (Dec 13 15:59) | **No** (FASTA + `guarded_np_load` mask load only; matches `DEV`) | Exercised directly on `DEV` in runner & `verify_stage_dev_parity.py` (`test_corduroy_lock.py` guards `-O`). |
| `data_loaders.load_track1_somatic` (`track1_val_dev_win147.npz`) | Yes (Dec 13 16:01) | **No** (`guarded_np_load` only) | Exercised directly on `DEV` via `corduroy_valdev_runner.py --split DEV`. |
| `data_loaders.load_track2_arm` (`PFV_WT`, `PFV_Naked`) | Yes (Dec 13 16:03–16:04) | **No** (`guarded_np_load` only) | Exercised directly on `DEV` via `corduroy_valdev_runner.py --split DEV`. |
| `data_loaders.load_track4_uv_arm` (`UV_CPD_Cell`, `UV_CPD_Naked`) | Yes (Dec 13 16:06–16:08) | **No** (`guarded_np_load` only) | Exercised directly on `DEV` via `corduroy_valdev_runner.py --split DEV`. |
| `human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` | Yes (Dec 4 15:06) | **No** (`_load_staged_tsv_split` TSV reader via `guarded_gzip_open`) | Exercised directly on `DEV` via `corduroy_valdev_runner.py --split DEV`. |
| `stage_corduroy_split_assets.stage_mnase_for_split` (`human_gse36979_mnase_valdev_dyads.tsv.gz`) | **No** | **Yes (1st-time staging branch)** | Exercised end-to-end on `DEV` in temporary scratch via `verify_stage_dev_parity.py` (**`876,926 == 876,926` exact rows**) + `tests/test_stage_assets.py`. |
| `stage_corduroy_split_assets.stage_proseq_for_split` (`proseq_gse89230_val_dev.npz`, incl. `_load_gencode_tss_tes_split` & `FastChainLiftOverSplit`) | **No** | **Yes (1st-time staging branch)** | Exercised end-to-end on `DEV` in temporary scratch via `verify_stage_dev_parity.py` (**`132/132` exact arrays**). |
| `corduroy_valdev_runner._split_chroms_tuple` & `dy_tag` | N/A | Switch `DEV -> VAL_DEV` chrom tuple (`sorted(VAL_DEV_CHROMS["human"])`) | Identical logic (`chr4,6,12,14,18,21`, all lengths `>= 46.7 Mb > 10 Mb`) exercised on `DEV`. |

---

## 3. Chemical & MNase Provenance Verification (`Steer 74d`)
- **`DEV` files read (`corduroy_valdev_runner.py:472–479` & `run_pass18_biology_dev.py:488–489`):**
  1. Chemical dyads: `data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz` — staged by `pilot/cp0_g03_dyads_and_acf.py:678` (`hg38`, `umap k50 == 1.0 & ~rmsk & ~TRF`, whole-147bp valid, `rep1+rep2` pooled median, `greedy_thin_sorted(d_min=200)`) + `pilot/cp1_g1a_steer19_and_kmer_diag.py` `-1 bp` shift + whole-147bp re-filter.
  2. MNase dyads: `data/staged/human_gse36979_mnase_dev_dyads.tsv.gz` — staged by `pilot/cp0_g03_dyads_and_acf.py:739–815` (`val >= 3.0`, 60-bp leftmost max, `greedy_thin_sorted(d_min=200)` in `hg18`, `hg18ToHg38` LiftOver, whole-147bp valid, `greedy_thin_sorted(d_min=200)` in `hg38`).
- **`VAL_DEV` chemical dyad file (`4 Dec`, `627,865` dyads):** `data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` was built by `pilot/audit2_stage_valdev.py` (`results/audit2_valdev_dyads_qc.json`) using the exact same `umap/rmsk/TRF`, whole-147bp, `rep1+rep2` pooled median (`>= 3.03`), `greedy_thin_sorted(d_min=200)`, `-1 bp` symmetry shift (`WW-SS phi = 179.77°`), and whole-147bp re-filter procedure as `DEV`.

---

## 4. Verification at `2bfe929` & Copy-Paste Prompt for Claude Fable (`Pass 20c`)
- `sha256sum rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`
- `python -O -m unittest tests/test_corduroy_lock.py -v`: **`3/3 OK`** (`0.061s`)
- `python -m unittest tests/test_stage_assets.py -v`: **`1/1 OK`** (`0.004s`, `0` warnings)
- `python -m unittest tests/test_corduroy_parity.py -v`: **`8/8 OK`** (`1.429s`)
- `python -m unittest discover -s tests -v`: **`27/27 OK`** (`16.607s`)

```text
AUDIT (Pass 20c — Steers 74-75 DEV Staging Parity & Governance Fixes, commit 2bfe929): Please audit docs/audit/HANDOFF_AUDIT_20C.md, investigations/stage_corduroy_split_assets.py, tests/test_stage_assets.py, investigations/structural_decomposition/verify_stage_dev_parity.py, investigations/structural_decomposition/results/verify_stage_dev_parity.json, LAB_NOTEBOOK.md (Entries 18b-18c), docs/audit/HANDOFF_AUDIT_20B.md, and splits/CORDUROY_DEV_LOCK.json.
Verify: (1) verify_stage_dev_parity.json shows pre_fix FAIL (1,016,973 vs 876,926 rows) and post_fix EXACT PASS (876,926 == 876,926 identical order & decompressed SHA256; 132/132 PRO-seq arrays), (2) Steer 74(c,d) first-time VAL_DEV branch list & chemical/MNase provenance, (3) Steer 75(a,b) wording/governance fixes, and (4) untouched engine/runner/guard vs 49118f5, .so SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1, test_corduroy_lock.py -O (3/3), test_stage_assets.py (1/1), and test_corduroy_parity.py (8/8).
Record your Pass 20c clearance in docs/audit/AUDIT_LOG.md so O.J.R. can authorize single-file VAL_DEV unlock at the clean HEAD immediately preceding the lock commit under Pass 20 Run Conditions 2-5.
```
