# `AUDIT 3` Pre-Registration (`VAULT_FINAL` Lean Confirmatory Package — Option 1, `Steers 77–79`)

> **GOVERNANCE STATUS:** **`VAULT_FINAL` IS SEALED (`vault_final_sealed = true`; never read by any Corduroy script; legacy rotational results for PFV and UV are known from legacy `AUDIT 3`, and the legacy vault chemical dyad table is reused below).**
> Unlocking `VAULT_FINAL` requires BOTH: (1) Fable clearance of `AUDIT 2B` (`VAL_DEV` Addendum) + `Steer 78` pre-conditions + Pass 23 `DEV` safeguards/raw-parity verification, AND (2) a separate explicit written O.J.R. unseal order naming the exact clean `<AUTH_SHA>` commit immediately preceding the single-file lock commit (**with `val_dev_sealed: true` strictly preserved in that lock commit per `Steer 78e`**).

---

## 1. Held-Out `VAULT_FINAL` Chromosomes, Binary & Legacy Asset Pinning
- **Chromosomes (`5`):** `chr2, chr8, chr10, chr16, chr20` (zero chromosome overlap with `DEV` or `VAL_DEV`).
- **Binary:** Frozen Pass 20 Rust extension `_core.cpython-312-x86_64-linux-gnu.so` (`SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`).
- **Staged Assets & Runner:** `investigations/stage_corduroy_final_assets.py --split VAULT_FINAL` followed by `investigations/corduroy_final_runner.py --mode VAULT_FINAL` -> `corduroy_endpoints_vault_final.json`.
- **Pinned Pre-Existing Legacy Vault Asset (`Steer 78c`):**
  - Path: `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`
  - Size / SHA256: **`3,668,598` bytes** | **`23e5fbb23b60d2199eafbafb5728e205be18d1841aae13518e3b65686d84e22b`**
  - Legacy QC Record (`results/audit3_vault_dyads_qc.json`): `612,876` thinned whole-147bp-valid `hg38` dyads across `chr2 (206,277)`, `chr8 (138,246)`, `chr10 (129,455)`, `chr16 (79,012)`, `chr20 (59,886)` (`d_min_bp = 200`, `-1 bp` shift, `ww_ss_symmetry_phi_deg = -179.81°`). Pre-run runner verification MUST match this exact SHA256 before reading.
- **New `VAULT_FINAL` Assets Staged on Authorized Single-Shot Run:** Newly staged from raw sources into `/home/oliver/data/weft_phase_ext/corduroy_vault_cache/` (`hg38_vault_masks.npz`, `track1_sbs17b_vault_win147.npz` with `donor_labels`, PFV, UV, `GSE89230`, `GSE144786 >=2r`) and `data/staged/human_gse36979_mnase_vault_dyads.tsv.gz`.

---

## 2. Lean 5-Pillar Confirmatory Package (`Option 1`, Frozen Endpoints & Pass Rules)

| Pillar / Role | Endpoint | Frozen Parameters & Comparator | Pre-Registered Pass Rule | Hold-Out Knowledge & Scope (`Steer 79a,b,c`) |
|---|---|---|---|---|
| **Method Benchmark** | **`EP1`: `PFV_WT - PFV_Naked`** | `Q1` `compare_pair` (`mr=6`, `thin_bp=200`, `k_twins=8`, `n_perm=999, n_boot=200`) | `p_coh_cmf_diff.estimate > 0`, `ci95[0] > 0`, `p_two_sided <= 0.01` | **Legacy rotational `A1` known** (`AUDIT 3 v1/v2`); `Q1` translational contrast never computed on vault chroms |
| **Method Benchmark** | **`EP2`: `UV_CPD_Cell - UV_CPD_Naked`** | `Q1` `compare_pair` (`mr=1`, `thin_bp=200`, `k_twins=8`, `n_perm=999, n_boot=200`) | `p_coh_cmf_diff.estimate > 0`, `ci95[0] > 0`, `p_two_sided <= 0.01` | **Legacy rotational `A1` known** (`AUDIT 3 v1/v2`); `Q1` translational contrast never computed on vault chroms |
| **Cautionary Tool Diagnostic** *(1 sentence main text + Extended Data Note)* | **`EP3`: `SBS17b` Donor Het + `EP3b`: `A1 -> A2 -> B` Attribution** | `mr=6` `decompose` + `10-kb` block Rademacher `p_donor_het` (`999` perms) + global `tau²_DL` (`1,000` boot); then 3-tier DL meta-regression (`Model A1` tech/cohort -> `Model A2` + compartment/`CTT`/`log10_n_matched_split` -> `Model B` + harmonized tissue/`sbs17a_ratio`/`sbs18_frac`) | `EP3`: `p_donor_het <= 0.01` AND `tau2_dl_ci95[0] > 0`; **`EP3b`** *(iff cleared on `AUDIT 2B`)*: `Model A2 R²_het >= 0.40` & `p_perm_1000 <= 0.01`, reporting `Model B` `ΔR²` & `p_add_perm` faithfully | Never computed on vault chroms; strictly a cautionary diagnostic (covariates may reflect calling/compartment & biological path; `cancer_type` / `sbs17a` / `sbs18` adds nothing above `A2`; zero tumor-biology claim) |
| **Assay Discovery** | **`EP4`: `GSE296340` Chem − `GSE36979` MNase Compartment Contrast** | `mr=1` `decompose(..., include_macro_blocks=True)`, shared `10-kb` `c_rot` vs `block_gc` (`5-Mb` block bootstrap `500` reps + `999` circular chrom shifts `>= 5 Mb`; secondary: `near_tss`, `exonic`, `ctcf_bound`) | Primary `block_gc`: `rho_diff_ci95_5mb_boot[0] > 0` AND `p_circ_shift_diff <= 0.01` | Statistic has never been computed on these chromosomes (the legacy vault chemical dyad table already exists on disk); empirical divergence between positioning assays vs GC |
| **Flagship Biology** *(gated on `AUDIT 2B` clearance)* | **`EP5a`: `PRO-seq` Elongating Pol II Map-Free Phasing (`K562` + `DLD-1` vs. Strand-Oriented `7-mer` Gene-Body Control)** | `mr=20`, `4` libraries (`K562_NHS`, `K562_HS30`, `DLD1_Parental_0h >=2r`, `DLD1_NELFC_0h >=2r`) at frozen `DEV` `>=2`-read cutoffs (`2.0`, `1.436775`, `0.525851`) vs strand-oriented `7-mer` gene-body `TxCtrl` (`PROSEQ_7MER_SEEDS`); inline `ctrl_7mer_1 - ctrl_7mer_2` oracle & `Paused` null | **ALL `4` libraries** must pass `q1_p_coh_cmf > 0 (P <= 0.01)`, `coh_on_minus_sb > 0 (P <= 0.01)`, and `real_minus_7mer_tx_ctrl_compare_pair` `CI_lo > 0, P <= 0.01`. *(Non-gating descriptive companion: exact `E_7mer(d)` dyad overlay + `proximal/distal Q1`; NOT a pass/fail gate.)* | Statistic has never been computed on these chromosomes (`7-mer`-controlled chromatin/gene-body Pol II rotational phasing across 2 independent labs/cell lines) |

---

## 3. Explicit Exclusions (Mercilessly Cut — NEVER Evaluated as Confirmatory Gates on `VAULT_FINAL`)
1. `eG4/PQS` (failed on `DEV` at `mr = 20`)
2. `XR-seq` (`25-bp`-binned borderline/non-base-resolution artifact)
3. `Q4` phase-mixture discrete subgroup calls (calibrated negative result in tool design; remains documented in Methods/tool tests only)
4. Stage 2C GMM discrete multi-component subgroup calls (`0/35` replicated discrete subgroups on `DEV`; documented honestly in Methods/tool tests)
5. Confirmatory `EP5b` (`GSE296340` dyad overlay pass/fail gate): dropped under Option 1 after Pass 22 Steer 77 (`20/20` pseudo-`7mer` oracle failures vs uniform control and `K562_HS30 R_nb = 1.42 < 2.0` vs exact `E_7mer(d)` on `DEV`); retained only as a non-gating descriptive companion (`gating: false`, no `"pass"` key).
6. Any positive biological tissue/mutation-mechanism claim from `SBS17b` between-donor heterogeneity (`Model B ΔR² = +0.0013`, `P_add_perm = 0.641` in unified runner [`0.630` in earlier exploratory `DEV` script] above `Model A2` on `DEV`).

---

## 4. Reporting, Failure Policy & Single-Shot Run Conditions (`Pass 20c`, `Steer 76`, `Steer 78e–f`)
1. All permutation `P`-values hitting the null resolution floor (`1/1000`, `1/1001`) MUST be written as **`P <= 0.001 (floor)`** (never `"P = 0.001"`).
2. Explicitly label `VAULT_FINAL` as **held-out chromosomes** (note `EP1–EP2` carry the legacy-known rotational `A1` tag while `DLD-1` vs `K562` provides independent-sample/independent-lab replication).
3. **Pre-Registered Failure Disposition (`Steer 78f`):** Every endpoint `pass` boolean written by `corduroy_final_runner.py --mode VAULT_FINAL` MUST be reported verbatim with zero post-hoc threshold edits or rescues:
   - If **`EP5a` fails** any library on `VAULT_FINAL`, withdraw the flagship Pol II transcriptional chromatin phasing claim from the paper's headline and scope the manuscript strictly to a validated methods/benchmark (`EP1–EP2`), assay-comparison (`EP4`), and diagnostic (`EP3/3b`) tool paper on surviving endpoints (reporting the `EP5a` outcome transparently in Results and `Supplementary Note 1`).
   - If **`EP4` fails**, report null assay divergence; if **`EP3` or `EP3b` fails**, report the `DEV`/`VAL_DEV`-specific finding transparently without promoting `EP3b` to the vault headline. If **`EP1` or `EP2` fails**, treat it as a hard translational-scoring failure and withhold manuscript promotion pending investigation.
4. **Lock & Run Conditions 1–6 (`Steer 78e`):** `<AUTH_SHA>` pre-run commit with empty diff vs frozen files; single-file lock commit (`splits/CORDUROY_DEV_LOCK.json` ONLY, keeping **`val_dev_sealed: true`** strictly sealed while `vault_final_sealed: false`); pre- and post-reseal `.so` SHA256 logging; single-shot `stage_corduroy_final_assets.py --split VAULT_FINAL` then `corduroy_final_runner.py --mode VAULT_FINAL` with full committed stdout logs; immediate re-seal to `DEV_ONLY`; and zero commits while unlocked.
