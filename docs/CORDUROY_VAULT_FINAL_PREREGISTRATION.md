# `AUDIT 3` Pre-Registration (`VAULT_FINAL` Lean Confirmatory Package)

> **GOVERNANCE STATUS:** **`VAULT_FINAL` IS SEALED (`vault_final_sealed = true`, NEVER UNLOCKED OR READ).**
> Unlocking `VAULT_FINAL` requires BOTH: (1) Fable Pass 22 verification of the `VAULT_FINAL` safeguard/oracle-fail suite + `DEV` parity + (for new Path B arms `EP3b` / `EP5`) `AUDIT 2B` (`VAL_DEV` Addendum) clearance, AND (2) a separate explicit written O.J.R. unseal order naming the exact clean `<AUTH_SHA>` commit immediately preceding the single-file unlock commit.

---

## 1. Held-Out `VAULT_FINAL` Chromosomes & Environment
- **Chromosomes (`5`):** `chr2, chr8, chr10, chr16, chr20` (zero overlap with `DEV` or `VAL_DEV`).
- **Binary:** Frozen Pass 20 Rust extension `_core.cpython-312-x86_64-linux-gnu.so` (`SHA256 = 68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`).
- **Staged Assets & Runner:** `investigations/stage_corduroy_final_assets.py --split VAULT_FINAL` followed by `investigations/corduroy_final_runner.py --mode VAULT_FINAL` -> `corduroy_endpoints_vault_final.json`.
- **Pre-existing Vault Asset Reused (Untouched):** `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz` (staged in `AUDIT 3 v1` via identical `umap/rmsk/TRF`, whole-147bp, `D_min = 200`, `-1 bp` shift procedure). All other `VAULT_FINAL` assets are newly staged into `/home/oliver/data/weft_phase_ext/corduroy_vault_cache/` and `data/staged/human_gse36979_mnase_vault_dyads.tsv.gz` during the authorized single-shot run.

---

## 2. Lean 5-Pillar Confirmatory Package (Frozen Endpoints & Pass Rules)

| Pillar / Role | Endpoint | Frozen Parameters & Comparator | Pre-Registered Pass Rule | Legacy-Known Tag & Scope |
|---|---|---|---|---|
| **Method Benchmark** | **`EP1`: `PFV_WT - PFV_Naked`** | `Q1` `compare_pair` (`mr=6`, `thin_bp=200`, `k_twins=8`, `n_perm=999, n_boot=200`) | `p_coh_cmf_diff.estimate > 0`, `ci95[0] > 0`, `p_two_sided <= 0.01` | **Legacy rotational `A1` known** (`AUDIT 3 v1/v2`); `Q1` translational contrast blind |
| **Method Benchmark** | **`EP2`: `UV_CPD_Cell - UV_CPD_Naked`** | `Q1` `compare_pair` (`mr=1`, `thin_bp=200`, `k_twins=8`, `n_perm=999, n_boot=200`) | `p_coh_cmf_diff.estimate > 0`, `ci95[0] > 0`, `p_two_sided <= 0.01` | **Legacy rotational `A1` known** (`AUDIT 3 v1/v2`); `Q1` translational contrast blind |
| **Cautionary Tool Diagnostic** *(1 sentence main text + Extended Data Note)* | **`EP3`: `SBS17b` Donor Het + `EP3b`: `A1 → A2 → B` Attribution** | `mr=6` `decompose` + `10-kb` block Rademacher `p_donor_het` (`999` perms) + global `tau²_DL` (`1,000` boot); then 3-tier DL meta-regression (`Model A1` tech/purity -> `Model A2` + compartment/`CTT` -> `Model B` + harmonized tissue/`sbs17a_ratio`/`sbs18_frac`) | `EP3`: `p_donor_het <= 0.01` AND `tau2_dl_ci95[0] > 0`; **`EP3b`** *(iff cleared on `AUDIT 2B`)*: `Model A2 R²_het >= 0.40` & `p_perm_1000 <= 0.01`, reporting `Model B` `ΔR²` & `p_add_perm` faithfully | **Strictly tool cautionary diagnostic** (demonstrates calling + compartment confounding vs tumor tissue; zero tumor-biology claim) |
| **Assay Discovery** | **`EP4`: `GSE296340` Chem − `GSE36979` MNase Compartment Contrast** | `mr=1` `decompose(..., include_macro_blocks=True)`, shared `10-kb` `c_rot` vs `block_gc` (`5-Mb` block bootstrap `500` reps + `999` circular chrom shifts `>= 5 Mb`; secondary: `near_tss`, `exonic`, `ctcf_bound`) | Primary `block_gc`: `rho_diff_ci95_5mb_boot[0] > 0` AND `p_circ_shift_diff <= 0.01` | **Completely blind on `VAULT_FINAL`**; empirical divergence between positioning assays vs GC |
| **Flagship Biology** *(gated on `AUDIT 2B` clearance for DLD-1 + dyad overlay)* | **`EP5`: `PRO-seq` Elongating Pol II Nucleosome Phasing (`K562` + `DLD-1` + `GSE296340` Dyad Overlay)** | **5a (Map-free, `mr=20`, `4` libraries: `K562_NHS`, `K562_HS30`, `DLD1_Parental_0h >=2r`, `DLD1_NELFC_0h >=2r` vs `TxCtrl`, plus `Paused` null):** frozen `DEV` `>= 2`-read cutoffs (`K562 >= 2.0`, `DLD1_Par >= 1.436775`, `DLD1_NELFC >= 0.525851`). **5b (Physical Dyad Overlay):** `r(d) = O(d)/E_txctrl(d)` on unambiguous gene-body `GSE296340` dyads across all `4` libraries (`1,000` dyad shifts) | **5a:** Each active library passes `q1_p_coh_cmf > 0 (P<=0.01)`, `coh_on_minus_sb > 0 (P<=0.01)`, `compare_pair(Real-TxCtrl)` `CI_lo > 0, P<=0.01`. **5b:** All `4` libraries pass `norm_r_s1_r_nb >= 2.0`, `P* in [10.0, 10.6] bp`, `p_FWER_1000 <= 0.01`. *(Secondary: `Paused` negative controls + proximal/distal `Q1`.)* | **Completely blind on `VAULT_FINAL`** (paired across 2 independent labs/cell lines + direct physical dyad proof) |

---

## 3. Explicit Exclusions (Mercilessly Cut — NEVER Evaluated on `VAULT_FINAL`)
1. `eG4/PQS` (failed on `DEV` at `mr = 20`)
2. `XR-seq` (`25-bp`-binned borderline/non-base-resolution artifact)
3. `Q4` phase-mixture discrete subgroup calls (calibrated negative result in tool design; remains documented in Methods/tool tests only)
4. Stage 2C GMM discrete multi-component subgroup calls (`0/35` replicated discrete subgroups on `DEV`; documented honestly in Methods/tool tests)
5. Any positive biological tissue/mutation-mechanism claim from `SBS17b` between-donor heterogeneity (`ΔR² = +0.0013, P = 0.630` above Model A2 on `DEV`).

---

## 4. Reporting, Wording & Single-Shot Run Conditions (`Pass 20c` + `Steer 76`)
1. All permutation `P`-values hitting the null resolution floor (`1/1000`, `1/1001`) MUST be written as **`P <= 0.001 (floor)`** (never `"P = 0.001"`).
2. Explicitly label `VAULT_FINAL` as **held-out chromosomes** (and note where `DLD-1` vs `K562` represents independent-sample/independent-lab replication, while `EP1–EP2` carry the legacy-known rotational `A1` tag).
3. Enforce Run Conditions 1–6 identically (`<AUTH_SHA>` pre-run doc commit with empty diff vs frozen engine/guard, single-file `CORDUROY_DEV_LOCK.json` unlock commit, pre- and post-reseal `.so` SHA256 logging, single-shot staging then runner with full committed stdout logs, immediate re-seal, zero commits while unlocked, and reporting every endpoint `pass` boolean verbatim).
