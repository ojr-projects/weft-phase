# Pass 23 Confirmatory Handoff — Steers `77–79` Resolution (`Option 1`: `7-mer` `EP5a` & Pre-`VAULT_FINAL` Raw Parity, `2026-12-15`)

- **Audit Target:**
  1. Verify closure of **Steer 77 `[BLOCKING]`** (`EP5a` upgraded to strand-oriented `7-mer`-matched gene-body `TxCtrl`; `EP5b` dropped as confirmatory gate under O.J.R. **Option 1** and retained only as non-gating descriptive `E_7mer(d)`) and authorize single-shot **`AUDIT 2B`** (`VAL_DEV_ADDENDUM`: `EP3b` + `DLD-1` `EP5a`) under Run Conditions 1–6.
  2. Verify closure of **Steer 78 `(b–f)` `[BLOCKING]`** (`DEV` raw-from-empty end-to-end `main()` staging → runner byte-identical parity exercising `donor_labels_cache`, vault chem dyad SHA256 pinned & enforced pre-read, paired permitted+refused `VAULT_FINAL` safeguard tests, `val_dev_sealed: true` rule, failure policy) and **Steer 79 `(a–h)` `[WORDING]`**.
- **Governance Status:** **`CONFIRMATORY — AWAITING AUDIT`.** `splits/CORDUROY_DEV_LOCK.json` remains **sealed (`mode: "DEV_ONLY"`, `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`)**. No Corduroy script has read `VAULT_FINAL`; zero frozen files were edited (`7be514a..HEAD`).

---

## 1. Post-Edit Script & Pre-Registration Hashes (`DEV_ONLY`, Sealed)

| Artifact | Role | SHA256 |
|---|---|---|
| `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` | Frozen Pass 20 Rust extension | `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` |
| `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md` | `AUDIT 2B` Option 1 (`EP3b` + `7-mer` `EP5a`) | `6fa6744f7120df64350a7ee5b5eefd64894cdad718e21a40d2497bf85736e2dd` |
| `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md` | `AUDIT 3` Option 1 (`EP1–EP4`, `EP3b`, `EP5a`) | `70eb6ec83d6f297a14e0a81e1ae3951a5ce1c788d82546ce3dfe333cb75f8dd8` |
| `investigations/stage_corduroy_final_assets.py` | Split-locked stager (`--dev-scratch-dir`, `78c` SHA256) | `846256f192570969f1db09ef8f1ac17071c8259366f695788258f106c7d3a31a` |
| `investigations/corduroy_final_runner.py` | Unified runner (`7-mer` `EP5a`, `5b_desc`, `78c` SHA256) | `a5f23843dc2d4e8f8ce8feda5eed8b449a6c69fdf7f4e8844af6ed8ac5196d32` |
| `investigations/structural_decomposition/run_pass23_steer77_proseq_seqctrl_dev.py` | `DEV`-only Steer 77 `7-mer` & `9-mer` diagnostic | `48cb3a2039431d65737e541a0dc57fdcfb87d8e0976a91e275c496c9c12b3a01` |
| `investigations/structural_decomposition/verify_dev_raw_end_to_end_parity.py` | Raw `DEV` `main()` -> runner end-to-end parity | `813393cb8299628f0213dd65ea381d9798fd32eb01f94ca762e1ebb5fd7ad899` |
| `tests/test_corduroy_vault_safeguards.py` | Paired permitted+refused & synthetic `VAULT_FINAL` suite | `3baa40b65170de0a6136a671761d33b50019c7f6d41f7bec07c73be688f1a972` |

- **Untouched Frozen Files:** `git diff --stat 7be514a HEAD -- rust investigations/corduroy_guard.py investigations/corduroy_valdev_runner.py investigations/stage_corduroy_split_assets.py investigations/k_twins_power/data_loaders.py tests/test_corduroy_lock.py tests/test_corduroy_parity.py tests/test_stage_assets.py splits` is **empty**.

---

## 2. Steer 77 `[BLOCKING]` Resolution — `7-mer` Controls, Oracle-Fail & Option 1

### A. Standalone Diagnostic (`pass23_steer77_proseq_seqctrl_dev.json`, `DEV`, `267.8s`)
- **`5b` Diagnosis (`E_unif` vs. exact `K -> inf` `E_7mer` & `E_9mer`, `20` `7-mer` pseudo-draws):**
  - Reproduces Fable's catch: **`20/20` pseudo-`7mer` draws passed `R_nb >= 2.0, P* in [10.0, 10.6]` vs `E_unif(d)` in all `4/4` libraries** (`median R_nb = 5.19–7.42`, `median max_on = 0.102–0.147`).
  - Against exact `E_7mer(d)`: **`K562_HS30` failed** (`R_nb = 1.42 < 2.0`, `5x` `200`-shift `p_rnb = 0.134`), and scale-free `R_nb >= 2.0` still permitted `1/20` false passes on `K562_NHS`/`K562_HS30` (`max R_nb = 4.95 / 4.61` on `0.0031` residual noise), whereas observed `max_on` (`0.01584–0.09001`) exceeded `20/20` pseudo-draws (`p_emp_mon = 0.048`). `5` `9-mer` pseudo-draws vs `E_7mer(d)` gave `0/5` passes (`maxR = 1.13–1.87`).
- **`5a` (`Q1` `mr=20`) Survivability (`Steer 77d`):**
  - Standalone strand-oriented `7-mer` (`-0.00007..+0.00006, P = 0.311–0.823`) and `9-mer` (`-0.00010..+0.00019`) controls are null across all 4 libraries.
  - **`Real - 7mer_TxCtrl`** (2 independent draws) AND **`Real - 9mer_TxCtrl`** pass at **`P <= 0.001 (floor)`** in **all `4/4` libraries** (`K562_NHS +0.00527/+0.00522`, `K562_HS30 +0.00420/+0.00394`, `DLD1_Parental_0h +0.00689/+0.00690`, `DLD1_NELFC_0h +0.00321/+0.00337`), with `0/4` `7m_rep1 - 7m_rep2` oracle-fail checks passing (`P = 0.198–0.989`). *(Resolves Pass 21 exploratory `K562` `E` directly.)*

### B. Option 1 Implementation (`corduroy_final_dev_benchmark.json`, `277.1s`, `VmHWM=12.11 GB`)
- **`EP5a` Upgraded to Strand-Oriented `7-mer` Gene-Body `TxCtrl` (`PROSEQ_7MER_SEEDS`):**
  - `K562_NHS`: `diff_7mer = +0.00525 [+0.00402, +0.00656]`, `P <= 0.001 (floor)`; `oracle_7m1-7m2 = -0.00003 (P=0.857)`; `Paused p=0.092`; `PASS=true`
  - `K562_HS30`: `diff_7mer = +0.00414 [+0.00298, +0.00552]`, `P <= 0.001 (floor)`; `oracle_7m1-7m2 = +0.00003 (P=0.836)`; `Paused p=0.363`; `PASS=true`
  - `DLD1_Parental_0h` (`>=2r`): `diff_7mer = +0.00693 [+0.00526, +0.00878]`, `P <= 0.001 (floor)`; `oracle_7m1-7m2 = -0.00003 (P=0.858)`; `Paused p=0.352`; `PASS=true`
  - `DLD1_NELFC_0h` (`>=2r`): `diff_7mer = +0.00329 [+0.00212, +0.00447]`, `P <= 0.001 (floor)`; `oracle_7m1-7m2 = -0.00006 (P=0.704)`; `Paused p=0.604`; `PASS=true`
- **`EP5b` Removed from Confirmatory Package (`Steer 77e/f`):** Renamed to `endpoint_5b_descriptive_non_gating` with `"gating": false` (zero `"pass"` keys) scoring `Obs` against exact analytical `E_7mer(d)` + `20` `7-mer` pseudo-draws (`K562_NHS R=5.64`, `K562_HS30 R=1.42`, `DLD1_Par R=9.61`, `DLD1_NELFC R=3.88`, `p_emp_mon = 0.048` in `4/4`). `"direct physical dyad proof"` removed from both pre-registrations.

---

## 3. Steer 78 `(b–f)` & Steer 79 `(a–h)` Verification (Post-Final-Edit Runs)

- **`Steer 78b` End-to-End Raw `DEV` Parity (`verify_dev_raw_end_to_end_parity.json`, `700.6s`, `raw VmHWM=11.57 GB`):**
  - Executed `stage_corduroy_final_assets.py --split DEV --dev-scratch-dir <tmp>` (`515.2s` from raw into empty dir) followed by `corduroy_final_runner.py --mode DEV_FULL --dev-scratch-dir <tmp>` (`branches.raw_run == "donor_labels_cache"` vs `branches.ref_run == "legacy_reconstructed"`).
  - **`all_exact_parity_ep1_to_4_and_3b: true`**: `EP1`, `EP2`, `EP3`, `EP3b`, and `EP4` JSON blocks are **byte-identical** (`exact_equal: true`) to `corduroy_final_dev_benchmark.json`.
  - **`ep5a_parity_ok: true`**: `K562_NHS`, `K562_HS30`, and `DLD1_Parental_0h` are **exact (`exact_equal: true`)**; `DLD1_NELFC_0h` shows the measured duplicate opposite-strand tie-order delta (`0.0032756` canonical `lexsort` vs `0.0032694` legacy `quicksort`, `6.2e-6`, `Steer 79e`).
- **`Steer 78c` Vault Chem Dyads Pinning & Pre-Read Check:** `23e5fbb23b60d2199eafbafb5728e205be18d1841aae13518e3b65686d84e22b` (`3,668,598` bytes, `612,876` dyads, `audit3_vault_dyads_qc.json`) pinned in `CORDUROY_VAULT_FINAL_PREREGISTRATION.md` and enforced via `verify_vault_chem_dyads_sha256` in both `stage_corduroy_final_assets.py` and `corduroy_final_runner.py`.
- **`Steer 78d` Paired Safeguard Suite (`-O`):** `python -O -m unittest tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` **`6/6 OK`** (`2.887s`) — paired permitted single-file `VAULT_FINAL` unlock vs bad SHA / dirty tracked / extra commit / untracked caller / `VAL_DEV`-refused-under-vault-unlock / `--dev-scratch-dir`-refused-on-held-out / synthetic mask + MNase + PFV + vault dyad SHA256 + `kmer7` revcomp + dyad hist parity; full `python -m unittest discover -s tests -v` **`30/30 OK`** (`19.480s`).
- **`Steer 78e–f` & `Steer 79a–h`:** Explicit `val_dev_sealed: true` vault lock rule and endpoint failure dispositions added in `CORDUROY_VAULT_FINAL_PREREGISTRATION.md`; all `79(a–h)` wording corrections (`"never read by any Corduroy script; legacy rotational results for PFV and UV are known"`, `"statistic has never been computed on these chromosomes"`, non-causal `EP3b` wording + `log10_n_matched_split`, lab-trimming marked as inference, `0.641` cited in §3, fixed test header) applied across pre-regs, runner, `LAB_NOTEBOOK.md`, and `AUDIT_STATE.md`.
- **Internal Integrity Review (`9425f48f`):** Verified all Steers `77–79` clauses; caught/fixed missing `78c` SHA256 code enforcement, refactored `run_pass23` import, and parity docstring. Every test & JSON above was re-run **after** all `9425f48f` fixes.

---

## 4. Claims-to-Artifacts Ledger

- `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md` & `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md`
- `investigations/stage_corduroy_final_assets.py` & `investigations/corduroy_final_runner.py`
- `investigations/structural_decomposition/run_pass23_steer77_proseq_seqctrl_dev.py` → `results/pass23_steer77_proseq_seqctrl_dev.json`
- `investigations/structural_decomposition/verify_dev_raw_end_to_end_parity.py` → `results/verify_dev_raw_end_to_end_parity.json`
- `investigations/structural_decomposition/results/corduroy_final_dev_benchmark.json`
- `tests/test_corduroy_vault_safeguards.py`
- `splits/CORDUROY_DEV_LOCK.json` (`DEV_ONLY`, `val_dev_sealed: true, vault_final_sealed: true`)
- `LAB_NOTEBOOK.md` (`Entries 20–22`) & `AUDIT_STATE.md`

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 23 — Steers `77–79` & `AUDIT 2B` Clearance)

```text
AUDIT (Pass 23 — Steers 77-79 Resolution, Option 1 EP5a 7-mer Upgrade, & AUDIT 2B Clearance): Please audit docs/audit/HANDOFF_AUDIT_23_STEERS_77_79.md, docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md, docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md, investigations/stage_corduroy_final_assets.py, investigations/corduroy_final_runner.py, investigations/structural_decomposition/run_pass23_steer77_proseq_seqctrl_dev.py, investigations/structural_decomposition/verify_dev_raw_end_to_end_parity.py, tests/test_corduroy_vault_safeguards.py, investigations/structural_decomposition/results/pass23_steer77_proseq_seqctrl_dev.json, investigations/structural_decomposition/results/verify_dev_raw_end_to_end_parity.json, investigations/structural_decomposition/results/corduroy_final_dev_benchmark.json, splits/CORDUROY_DEV_LOCK.json, LAB_NOTEBOOK.md (Entries 20-22), and AUDIT_STATE.md.

Verify: (1) Steer 77 [BLOCKING]: Option 1 drops EP5b as a confirmatory gate (retaining exact E_7mer(d) strictly non-gating with gating=false), upgrades EP5a to strand-oriented 7-mer gene-body TxCtrl passing 4/4 libraries on DEV (with 0/4 inline 7m1-7m2 oracle failures, and EP5a also surviving 9-mer controls in pass23_steer77_proseq_seqctrl_dev.json); (2) Steer 78(b-f): verify_dev_raw_end_to_end_parity.json proves fresh DEV raw main() staging -> runner exercised the donor_labels_cache branch and gave byte-identical EP1-EP4 & EP3b, vault dyad SHA256 23e5fbb2... is pinned and enforced pre-read, test_corduroy_vault_safeguards.py (-O) pairs permitted VAULT_FINAL unlock with all refusals + synthetic masks/MNase/PFV/SHA256/kmer7, and val_dev_sealed=true + failure policy are fixed; (3) Steer 79(a-h) wording fixes and zero edits to frozen files since 7be514a.

Please record your Pass 23 verdict in docs/audit/AUDIT_LOG.md confirming whether AUDIT 2B (VAL_DEV_ADDENDUM) is cleared for O.J.R.'s written authorization under Run Conditions 1-6 (and checking readiness of Steers 78b-f prior to post-2B AUDIT 3 gate).
```
