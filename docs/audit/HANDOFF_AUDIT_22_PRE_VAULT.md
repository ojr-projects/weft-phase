# Pass 22 Confirmatory Handoff — `VAL_DEV` Addendum (`AUDIT 2B`) & Pre-`VAULT_FINAL` Safeguards / Parity Verification (`2026-12-15`)

- **Audit Target:**
  1. Clear **`docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md`** (`AUDIT 2B` — fresh Path B endpoints only: **`EP3b`** `SBS17b` `A1 -> A2 -> B` confound attribution + **`EP5a`** independent `DLD-1` `GSE144786` `PRO-seq` + **`EP5b`** `4`-library `1,000`-shift physical `GSE296340` dyad overlay; spent Pass 21 `EP1–EP4` & `K562 EP5a` are NOT re-run).
  2. Verify **`docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md`** (`AUDIT 3` lean 5-pillar package + §3 explicit exclusions) plus unified staging/runner `DEV` parity (`100%`), `python -O` oracle-fail refusal suite (`6/6`), and split/vault guards prior to requesting `VAL_DEV` Addendum and later `VAULT_FINAL` unsealing.
- **Governance Status:** **`CONFIRMATORY — AWAITING AUDIT`.** `splits/CORDUROY_DEV_LOCK.json` remains **strictly sealed (`mode: "DEV_ONLY"`, `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`)**. Zero `VAL_DEV` or `VAULT_FINAL` data files were touched or read during Pass 22 prep.

---

## 1. Frozen Script Hashes, Engine & Untouched Baselines

| Artifact | Role | SHA256 |
|---|---|---|
| `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` | Frozen Pass 20 Rust extension | `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` |
| `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md` | `AUDIT 2B` Path B pre-registration | `192e4fa4ddf3d9359e3a3df9088e3c57ed943642b1d382cfac736702639e836f` |
| `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md` | `AUDIT 3` lean 5-pillar pre-registration | `6a5e2b77efe134ab2965a547ccc8692b933d8eb53aab5d4dbd91020550b934ed` |
| `investigations/stage_corduroy_final_assets.py` | Unified `DEV`/`VAL_DEV`/`VAULT_FINAL` asset stager | `68562a42e54d089bad53be79f9f3e8d9781025bb394411ae95be14267f28ffc2` |
| `investigations/corduroy_final_runner.py` | Unified runner (`DEV_FULL`, `VAL_DEV_ADDENDUM`, `VAULT_FINAL`) | `9568a7f506dba8133775c0cb88a7b890e66529fa1e37838ef0201abc1a6ae35a` |
| `investigations/structural_decomposition/verify_final_stage_dev_parity.py` | Re-stage `DEV` parity verifier (`7` asset families) | `f6c29219a522eb7019759da4113745dea50a5088f94d9cb708717ec0f4436d59` |
| `tests/test_corduroy_vault_safeguards.py` | `VAULT_FINAL` oracle-fail + synthetic chr2/chr20 dry-run tests | `a87f21831f0a9b6e2683feaeb4806acaa6afc087ad8a91c0d645170a0909f5ae` |

- **Untouched Frozen Files:** `git diff --stat HEAD -- rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/stage_corduroy_split_assets.py investigations/k_twins_power/data_loaders.py tests/test_corduroy_lock.py tests/test_corduroy_parity.py tests/test_stage_assets.py` is **empty** (`0` bytes changed relative to `12eb81f`).

---

## 2. Safeguard Oracle-Fail Verification, Staging Parity & `DEV_FULL` Benchmark

### A. Unit & Safeguard Oracle-Fail Tests (Post-Final Edit)
- `/home/oliver/micromamba/envs/chimera/bin/python -O -m unittest tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v`: **`6/6 OK`** (`1.957s`), verifying:
  1. **Oracle-fail #1:** Sealed default lock (`DEV_ONLY`) refuses `--split VAULT_FINAL` / `--mode VAULT_FINAL` and `--split VAL_DEV` / `--mode VAL_DEV_ADDENDUM` under `python -O`.
  2. **Oracle-fail #2:** Even an active single-file `VAL_DEV`-only unlock commit (`val_dev_sealed=false, vault_final_sealed=true`) STILL refuses `--split VAULT_FINAL` and `--mode VAULT_FINAL` under `python -O`.
  3. **Synthetic `VAULT_FINAL` Dry-Run (`chr2`/`chr20` synthetic FASTA/WIG/BED):** Exercises real `stage_corduroy_final_assets.py` `VAULT_FINAL` staging paths with zero real `VAULT_FINAL` reads and verifies `_hist_around_dyads_fast` matches a naive O(N×M) reference to `< 1e-12`.
- `/home/oliver/micromamba/envs/chimera/bin/python -m unittest discover -s tests -v`: **`30/30 OK`** (`18.511s`).

### B. 100% `DEV` Staging Parity (`verify_final_stage_dev_parity.json`, `574.0s`)
- Re-staged all 7 `DEV` asset families from raw inputs into `TemporaryDirectory` via `investigations/stage_corduroy_final_assets.py` helpers (`all_exact_parity: true`):
  - `hg38_masks`: **`22/22`** `np.array_equal`
  - `sbs17b` (`track1_dev_win147.npz`): **`22/22`** `np.array_equal`
  - `PFV_Cellular_WT_hg38` (`seed=4000`, `33,702` sites): **`11/11`** `np.array_equal`
  - `PFV_InVitro_NakedDNA_hg38` (`seed=4006`, `542,788` sites): **`11/11`** `np.array_equal`
  - `UV_CPD_Cellular_GSE119249` / `UV_CPD_NakedDNA_GSE119249`: **`11/11`** & **`11/11`** `np.array_equal`
  - `gse36979_mnase`: **`876,927/876,927` lines**, exact gunzipped SHA256 `c52df9a6c6589c613ba9c349f90992f5298721130829356a3a560e43b5aff16d`
  - `proseq_gse89230`: **`132/132`** `np.array_equal`
  - `proseq_gse144786_ge2`: **`44/44`** canonical `(pos, strand)` exact (`lexsort((strand, pos))`; raw `17/44` reflected only unstable `quicksort` tie-ordering at coincidental opposite-strand coordinates, verified zero effect on `idx.scan`)

### C. Unified Runner `DEV_FULL` Benchmark Parity (`corduroy_final_dev_benchmark.json`, `345.3s`, `VmHWM=12.06 GB` on 11 `DEV` chroms)
All endpoints cleared `pass: true` on `DEV` and matched frozen Path B / Pass 20 reference JSONs (`VAULT_FINAL` has `5` chroms so peak RSS on vault will be ~half `DEV_FULL`):

| Endpoint | Metric | `DEV_FULL` (`corduroy_final_runner.py`) | Reference `DEV` Benchmark | `pass` |
|---|---|---:|---:|:---:|
| **`EP1` (`PFV_WT - Naked`, `mr=6`)** *(legacy rot A1 known)* | `p_coh_cmf_diff` | **`+0.24823`** `[+0.22145, +0.28398]` (`P <= 0.001 (floor)`) | `+0.24823` (`diff=0.0`) | **`true`** |
| **`EP2` (`UV_Cell - Naked`, `mr=1`)** *(legacy rot A1 known)* | `p_coh_cmf_diff` | **`+0.00805`** `[+0.00602, +0.01012]` (`P <= 0.001 (floor)`) | `+0.00805` (`diff=0.0`) | **`true`** |
| **`EP3` (`SBS17b` Donor Het)** *(cautionary)* | `tau2_dl` / `I²` / `p_het` | **`+0.02863` / `65.2%` / `P <= 0.001 (floor)`** | `+0.02863` (`diff=0.0`) | **`true`** |
| **`EP3b` (`A1 -> A2 -> B`)** *(cautionary)* | `A1` / `A2` / `B ΔR²` | **`0.4294 / 0.8220 / +0.0013 (P_add=0.6414)`** | `0.4294 / 0.8220 / +0.0013` (`diff=0.0`) | **`true`** |
| **`EP4` (`Chem - MNase`)** | `block_gc rho_diff` | **`+0.11542`** `[+0.10285, +0.12704]` (`P <= 0.001 (floor)`) | `+0.11542` (`diff=0.0`) | **`true`** |
| **`EP5a` (`K562_NHS` `mr=20`)** | `diff_TxCtrl` / `Paused p` | **`+0.00534`** (`P <= 0.001 (floor)` / `0.092`) | `+0.00536` (`rng_tx` draw diff `2e-5`) | **`true`** |
| **`EP5a` (`K562_HS30` `mr=20`)** | `diff_TxCtrl` / `Paused p` | **`+0.00412`** (`P <= 0.001 (floor)` / `0.363`) | `+0.00402` (`rng_tx` draw diff `9e-5`) | **`true`** |
| **`EP5a` (`DLD1_Parental_0h` `>=2r`)** | `q1` / `diff_TxCtrl` / `Paused` | **`+0.00687` / `+0.00682`** (`P <= 0.001 (floor)` / `0.352`) | `q1=+0.00687 (0.0)` / `diff=+0.00691` | **`true`** |
| **`EP5a` (`DLD1_NELFC_0h` `>=2r`)** | `q1` / `diff_TxCtrl` / `Paused` | **`+0.00327` / `+0.00329`** (`P <= 0.001 (floor)` / `0.604`) | `q1=+0.00327 (0.0)` / `diff=+0.00320` | **`true`** |
| **`EP5b` (`4` libraries, `1,000` shifts)** | `R_nb` (`P*`, `p_FWER_1000`) | `K562_NHS` **`4.73`** (`10.24 bp`), `K562_HS30` **`3.70`** (`10.24 bp`), `DLD1_Par` **`11.51`** (`10.29 bp`), `DLD1_NELFC` **`10.11`** (`10.29 bp`), ALL **`P <= 0.001 (floor)`** | Same `P*` & exact `O/E`; `1,000`-shift null median replaces `199`-shift preview | **`true`** |

---

## 3. Fresh Internal Code & Data Integrity Review (`a8f025b2`)

- **Findings & Direct Fixes:**
  1. `investigations/corduroy_final_runner.py:457-490, 992-1017`: Added `include_ep3: bool = True` so `--mode VAL_DEV_ADDENDUM` skips running/printing `compute_global_donor_tau2_dl` & `donor_n_perm=999` (`EP3` spent in Pass 21), running only `donor_n_perm=0` to obtain `ref_phi` for `EP3b`. (`DEV_FULL` & `VAULT_FINAL` unchanged.)
  2. `investigations/corduroy_final_runner.py:282-284`: Added defense-in-depth `if not chrom_allowed(tc, target_set, split): continue` inside `_reconstruct_sbs17b_donor_meta`.
- Re-ran `corduroy_final_runner.py --mode DEV_FULL`, full `30/30` unittest suite, and `6/6` `-O` lock/safeguard tests **after** all review fixes.

---

## 4. Claims-to-Artifacts Ledger

- `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md`: `AUDIT 2B` pre-registration (`EP3b` + `EP5a` DLD-1 `>=2r` + `EP5b` `1,000`-shift dyad overlay).
- `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md`: `AUDIT 3` lean 5-pillar pre-registration + §3 explicit exclusions + Run Conditions 1–6 + Steer 76 compliance.
- `investigations/stage_corduroy_final_assets.py` & `investigations/corduroy_final_runner.py`: unified split-locked staging and execution entrypoints.
- `investigations/structural_decomposition/verify_final_stage_dev_parity.py` -> `results/verify_final_stage_dev_parity.json` (`all_exact_parity: true`).
- `investigations/structural_decomposition/results/corduroy_final_dev_benchmark.json`: post-review `DEV_FULL` parity benchmark (`EP1–EP5` all `pass: true`).
- `tests/test_corduroy_vault_safeguards.py`: oracle-fail (`-O`) + synthetic chr2/chr20 dry-run test suite (`3/3 OK`).
- `splits/CORDUROY_DEV_LOCK.json`: sealed (`DEV_ONLY`, `val_dev_sealed: true, vault_final_sealed: true`).
- `LAB_NOTEBOOK.md` (`Entry 21`) & `AUDIT_STATE.md`.

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 22 — `AUDIT 2B` Clearance & `VAULT_FINAL` Safeguard Verification)

```text
AUDIT (Pass 22 — AUDIT 2B VAL_DEV Addendum Pre-Registration + VAULT_FINAL Safeguards & DEV Parity): Please audit docs/audit/HANDOFF_AUDIT_22_PRE_VAULT.md, docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md, docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md, investigations/stage_corduroy_final_assets.py, investigations/corduroy_final_runner.py, investigations/structural_decomposition/verify_final_stage_dev_parity.py, tests/test_corduroy_vault_safeguards.py, investigations/structural_decomposition/results/verify_final_stage_dev_parity.json, investigations/structural_decomposition/results/corduroy_final_dev_benchmark.json, splits/CORDUROY_DEV_LOCK.json, LAB_NOTEBOOK.md (Entries 20-21), and AUDIT_STATE.md.

Verify: (1) splits/CORDUROY_DEV_LOCK.json remains sealed (val_dev_sealed=true, vault_final_sealed=true), .so SHA256=68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1 is unchanged, and zero frozen files were modified; (2) tests/test_corduroy_vault_safeguards.py under python -O covers both sealed-lock refusal AND VAL_DEV-unlocked-still-refuses-VAULT_FINAL oracle-fail plus synthetic chr2/chr20 staging dry-run; (3) verify_final_stage_dev_parity.json proves 100% DEV staging parity across all 7 asset families and corduroy_final_dev_benchmark.json confirms exact DEV_FULL endpoint parity across EP1-EP5 (with EP3b cautionary framing & EP5b 1,000-shift dyad overlay); (4) --mode VAL_DEV_ADDENDUM strictly evaluates only untested Path B endpoints (EP3b, DLD-1 EP5a, 4-library EP5b) without re-running spent Pass 21 VAL_DEV endpoints.

Please record your Pass 22 verdict in docs/audit/AUDIT_LOG.md confirming whether single-shot VAL_DEV_ADDENDUM execution (AUDIT 2B) is cleared under Run Conditions 1-6 and noting any pre-conditions for AUDIT 3 VAULT_FINAL clearance.
```
