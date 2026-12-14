# Restricted `VAL_DEV` Pre-Registration — `Corduroy` Stage 1–2C (`AUDIT 2` Freeze Draft)

- **Document Status:** Restricted `DEV`-freeze pre-registration prepared for **Claude Fable Pass 20 Audit** (`Steers 50b/d, 60d, 66c, 68–72`, `docs/audit/AUDIT_LOG.md`).
- **Execution Status:** **`VAL_DEV` AND `VAULT_FINAL` REMAIN PHYSICALLY SEALED AND UNREAD (`val_dev_sealed: true`, `vault_final_sealed: true` in `splits/CORDUROY_DEV_LOCK.json`).** No `VAL_DEV` run is permitted until Pass 20 clears AND O.J.R. issues explicit written commit authorization naming the exact frozen commit hash containing the scripts named below.
- **Frozen Execution & Staging Scripts (`Steer 70d`):**
  - Staging / Asset Verification Script: [`investigations/stage_corduroy_split_assets.py`](../investigations/stage_corduroy_split_assets.py)
  - Confirmatory & Exploratory Endpoint Runner: [`investigations/corduroy_valdev_runner.py`](../investigations/corduroy_valdev_runner.py)
  - Verified `DEV` Benchmark Output: [`investigations/structural_decomposition/results/corduroy_endpoints_dev_benchmark.json`](../investigations/structural_decomposition/results/corduroy_endpoints_dev_benchmark.json)
- **Engine Lock (`Stage 1` Parity & `Steers 66a, 68a–c` Guard):**
  - Stage 1 parity verified between `corduroy` (`Rust`) and legacy `weft_phase` (`python -m unittest tests/test_corduroy_parity.py -v`: `8/8 OK`; `python -O -m unittest tests/test_corduroy_lock.py -v`: `3/3 OK`).
  - Hard lock enforcement in [`investigations/corduroy_guard.py`](../investigations/corduroy_guard.py): unlocking `VAL_DEV` or `VAULT_FINAL` requires (1) default `splits/CORDUROY_DEV_LOCK.json` (no custom lockfile), (2) `authorized_<split>_commit` to be an ancestor of `git HEAD` with `git diff --name-only <authorized> HEAD` equal **strictly** to `["splits/CORDUROY_DEV_LOCK.json"]`, (3) a clean tracked git tree, and (4) a tracked, unmodified calling script inside the repository whose SHA256 is logged in provenance before any data read (`guarded_np_load` / `guarded_gzip_open`). Zero `assert` statements are used (`python -O` safe).

---

## 1. Single-Axis `hg38` Chromosome Splits

All `Corduroy` analyses operate on **disjoint nuclear autosome splits** (`chrX`, `chrY`, `chrM` excluded; `umap k50 == 1.0`, non-RepeatMasker, non-TRF, whole-`501-bp` window validity around center `[-250, +250]`):

| Split | `hg38` Autosomes | Genome Share | Role / Seal Status |
|---|---|---:|---|
| **`DEV`** | `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22` (`11`) | `51.15%` | Active development, Pass 18–19 calibration & candidate freeze |
| **`VAL_DEV`** | `chr4, chr6, chr12, chr14, chr18, chr21` (`6`) | `25.34%` | **Target of this restricted pre-registration (Endpoints 1–4 + E ONLY)** — SEALED until O.J.R. commit-pinned unlock |
| **`VAULT_FINAL`** | `chr2, chr8, chr10, chr16, chr20` (`5`) | `23.51%` | **SEALED — UNREAD.** See §5 Policy below. |

---

## 2. Pre-Registered Per-Class Mask Radius Rule (`Steer 60d`)

Mask radius `mr` (half-width around the central anchor excluded from GLS design matrices) is fixed **in advance by assay coordinate resolution class** rather than tuned per dataset:

| Arm / Assay Class | Pre-Registered `mask_radius` | Justification |
|---|---:|---|
| **Base-exact nucleosome / photolesion / midpoint maps** (`GSE296340` H4S47C dyad, `GSE36979` MNase dyad, `UV_CPD` Cell/Naked, `cfDNA` mononucleosome midpoints) | `mr = 1` (`3-bp` core mask) | Anchor position is base-exact; only immediate center identity / steric cleavage dinucleotide is masked. |
| **Somatic SNVs, retroviral integrase targets, fragment `5'` ends, and sequence-motif nulls** (`PFV`, `HIV1`, `MLV`, `SBS*`, `cfDNA` short `5'`, uniform/motif nulls) | `mr = 6` (`13-bp` core mask) | Excludes the `±6 bp` target-site / integrase / local pentanucleotide context symmetry footprint while preserving flanking `10.5-bp` rotational shoulders. |
| **Chromatin IP summits & multi-base binned assays** (`ENCODE` TF ChIP summits, `XR-seq` `25-bp` lifted bins) | `mr = 12` (`25-bp` core mask) | Covers `~25-bp` positional uncertainty / bin width and core TF binding motif. |
| **Transcriptional elongation (`mr = 20`)** (`PRO-seq` Pol II active-site `3'`) | `mr = 20` (`41-bp` core mask) | Excludes the Pol II core active-site footprint (`<= 32 bp`) to test strictly outside-footprint `10.5-bp` flanking phasing. *(Note [`Steer 72e`]: Pass 19 `PROseq_HS30_All` twin-null calibration ran at `mr = 1`, whereas Exploratory Endpoint E runs strictly at `mr = 20`.)* |

---

## 3. Strictly Restricted `VAL_DEV` Endpoints (`Endpoints 1–4` + Exploratory `E` ONLY)

Matching `docs/audit/AUDIT_LOG.md` Pass 18–19 Sign-Offs (`Steers 50b/d, 66c, 69–71`), **ONLY** the four confirmatory endpoints (`1–4`) and one exploratory continuity endpoint (`E`) below are pre-registered for `VAL_DEV`. All five are executed deterministically by [`investigations/corduroy_valdev_runner.py`](../investigations/corduroy_valdev_runner.py) (`k_twins = 8, d_min = 600, d_max = 2000, thin_bp = 200, max_events = 150_000` per arm where applicable, `n_perm = 999, n_boot = 200` for `compare_pair`, `donor_n_perm = 999` for `decompose`, `n_boot = 1000, boot_seed = 20262003` for `compute_global_donor_tau2_dl`, `n_shifts = 999, n_boot_5mb = 500, seed = 20262004` for `circular_shift_compartments`, `seed = 20262071` for `PRO-seq` `TxCtrl`).

### 3.1 Confirmatory & Exploratory Endpoint Definitions (Synced to `corduroy_endpoints_dev_benchmark.json`)

| # | Endpoint & Arm Pair | Fixed Estimand & Runner Function | Observed `DEV` Benchmark (`corduroy_valdev_runner.py --split DEV`) | Pre-Registered `VAL_DEV` Pass Criterion | Claim Scope Condition |
|---:|---|---|---|---|---|
| **1** | **`PFV_WT` − `PFV_Naked`** (`PFV_Cellular_WT_hg38` vs `PFV_InVitro_NakedDNA_hg38`) | `p_coh_cmf_diff` from `idx.compare_pair(..., mask_radius=6, thin_bp=200, k_twins=8, max_events=150_000, n_perm=999, n_boot=200, seed=42)` (`10-kb` block Rademacher permutation & bootstrap) | `+0.24823` (`CI95 [+0.22145, +0.28398]`, `SE = 0.01569`, `P <= 0.001`; `n = 15,053 / 130,732`) | `p_coh_cmf_diff > 0` with `95% CI` strictly above `0` AND `p_two_sided <= 0.01` | Discloses that both arms' legacy `v1.0.0`/`v1.1.0` rotational `A1` result is known on `VAL_DEV`; tests only the newly defined `Q1` translational core-minus-flank `p_coh` contrast. |
| **2** | **`UV_CPD_Cell` − `UV_CPD_Naked`** (`UV_CPD_Cellular_GSE119249` vs `UV_CPD_NakedDNA_GSE119249`) | `p_coh_cmf_diff` from `idx.compare_pair(..., mask_radius=1, thin_bp=200, k_twins=8, max_events=150_000, n_perm=999, n_boot=200, seed=42)` | `+0.00805` (`CI95 [+0.00602, +0.01012]`, `SE = 0.00112`, `P <= 0.001`; `n = 131,995 / 132,530`) | `p_coh_cmf_diff > 0` with `95% CI` strictly above `0` AND `p_two_sided <= 0.01` | Same as Endpoint 1: legacy `A1` rotational result known on `VAL_DEV`; tests the newly defined paired translational contrast (`mr = 1`). |
| **3** | **`SBS17b` Between-Donor Heterogeneity** (PCAWG + nonPCAWG `SBS17b`) | `donor_summary.p_donor_het` (`idx.decompose(..., groups_by_c=donors, mask_radius=6, thin_bp=200, k_twins=8, max_events=150_000, donor_n_perm=999, seed=42)` using **in-place `10-kb` block-level Rademacher sign-flips** `Steer 69b`) **PLUS** `compute_global_donor_tau2_dl(idx, s17_p, s17_g, ref_phi_deg=coh_phi_deg, chroms, n_boot=1000, seed=20262003)`: 1D DerSimonian–Laird `tau²` across all donors `id >= 0` with `n_matched_pairs >= 10` & `len(macro_blocks) >= 2`, projecting macro-block `(z_rot_re, z_rot_im)` onto global pooled `coh_phi_deg` with `1,000`-rep nonparametric donor bootstrap `95% CI`. *(Note [`Steer 69d`]: Pass 19 `Q2–Q4` `tau²_DL` on `DEV` was `Q2 = 0.03390 [0.00000, 0.06640]` (`k=37`), `Q3 = 0.02661 [0.00343, 0.04783]` (`k=70`), `Q4 = 0.02844 [0.00754, 0.05818]` (`k=73`), `Q1 k=0`.)* | `n_donors = 282`, `I² = 65.2%`, `p_donor_het <= 0.001`; **global `tau²_DL = 0.02863`, `95% CI = [+0.01197, +0.05000]`** (`k = 180 / 283`, `ref_phi_deg = -179.97°`, `I²_DL = 74.4%`, `P = 1.46e-62`) | **`p_donor_het <= 0.01` AND `tau2_dl_ci95_lo > 0.0`** (strictly positive donor-bootstrap 95% CI lower bound on global `tau²_DL` — falsifiable leg, `Steer 69c`) | **Claim restricted strictly to:** *"SBS17b rotational amplitude is heterogeneous between donors."* **ZERO** density-gradient, recurrence, or nucleosome-attribution claims (`Steer 64`). |
| **4** | **`GSE296340` Chem − `GSE36979` MNase Compartment GC Contrast** | `circular_shift_compartments(...)`: Spearman `rho` between `10-kb` macro-block `c_rot` (`mr = 1`, `max_events = 150_000`) and `10-kb` `block_gc`, evaluated by `999` circular chromosome shifts (`>= 5 Mb`, average-rank ties) and paired `5-Mb` block-bootstrap `95% CI` (`500` reps, `seed = 20262004`) | `rho_chem = +0.0642` (`[+0.0552, +0.0724]`), `rho_mnase = -0.0512` (`[-0.0601, -0.0418]`), `diff = +0.1154` (`5-Mb CI95 [+0.1029, +0.1270]`, `p_circ_shift_diff <= 0.001`) | `5-Mb` block-bootstrap `95% CI` of `rho_chem - rho_mnase` strictly `> 0` AND `p_circ_shift_diff <= 0.01` | Explicitly labelled as a **property of the two nucleosome-mapping chemistries** (`H4S47C` vs `MNase`). `near_tss`, `exonic`, and `ctcf_bound` correlations are logged **strictly descriptively** (`AUDIT_LOG.md` line 1927). |
| **E** *(Exploratory)* | **`PROseq_HS30_Elongating` & `PROseq_NHS_Elongating`** (`GSE89230`, `mr = 20`) vs. **`TxCtrl`** | `idx.compare_pair(pro, tx_ctrl, strands_a, strands_b, mask_radius=20)` against 1:1 strand-matched elongating gene-body pseudo-events (`TxCtrl`, `seed=20262071`), single-arm `q1` (`p_coh`, `coh_on_minus_sb_core`), outer-window (`15 <= |x| <= 65 bp`) coherent phase `phi_outer_15_65_deg`, AND algebraic **strand-flip orientation check** (`strands * -1`, `Steer 71a`) | `HS30`: `pCoh=+0.00413 (P<=0.001)`, `on_sb=+0.04789`, `phi=-67.3°` (`+67.7°` orientation-flipped), **`Real − TxCtrl = +0.00402` (`CI95 [+0.00288, +0.00528]`, `P <= 0.001`)**; `NHS`: `pCoh=+0.00525 (P<=0.001)`, `on_sb=+0.05989`, `phi=-60.1°` (`+60.4°`), **`Real − TxCtrl = +0.00536` (`CI95 [+0.00422, +0.00670]`, `P <= 0.001`)** | **Exploratory (`Steer 71b`):** BOTH arms achieve `Real − TxCtrl p_coh_cmf_diff > 0` (`CI95_lo > 0`, `P <= 0.01`), single-arm `p_coh > 0 (P <= 0.01)`, `coh_on_minus_sb_core > 0 (P <= 0.01)`, `phi_outer_15_65_deg in [-90°, -35°]`, and orientation check `[+35°, +90°]` | **NO paused contrast, NO pausing or nucleosome-eviction wording.** Must reproduce on an **independent non-`GSE89230` PRO-seq library** before any biological reading (`AUDIT_LOG.md` line 1928). |

---

## 4. Blind vs. Legacy-Known Status & Per-Endpoint Falsifying Controls (`Steers 50b, 50d, 66c, 69, 71`)

Because chromosome hold-out alone tests finite-sample variance and overfitting rather than systematic sequence-context or mapping artifacts (`AUDIT_LOG.md` line 1932), each endpoint declares its **legacy `VAL_DEV` knowledge status (`f1484c3`/`766b81a`)** and a **specific falsifying control**:

| # | Arm(s) | Legacy `v1.0/v1.1` `VAL_DEV` Status (`f1484c3`) | Corduroy Estimand Blindness | Pre-Registered Falsifying Control (`Steers 50d, 69, 71`) |
|---:|---|---|---|---|
| **1** | `PFV_WT`, `PFV_Naked` | `LEGACY_KNOWN_ROTATIONAL` (`A1` opened in `766b81a`/`f1484c3`) | **Translational `Q1 p_coh_cmf_diff` is freshly blind** (never evaluated on `VAL_DEV`) | Matched local `3-mer` **naked in-vitro integration DNA (`PFV_InVitro_NakedDNA_hg38`)** + `200`-rep unequal-density `compare_pair` null (`DEV FPR = 0.005`); endpoint fails if cellular events do not exceed naked DNA in core-minus-flank `p_coh`. |
| **2** | `UV_CPD_Cell`, `UV_CPD_Naked` | `LEGACY_KNOWN_ROTATIONAL` (`A1` opened in `766b81a`/`f1484c3`) | **Translational `Q1 p_coh_cmf_diff` is freshly blind** | Matched local `3-mer` **naked-DNA UV photoproduct library (`UV_CPD_NakedDNA_GSE119249`)** — directly falsifies DNA-intrinsic CPD sequence susceptibility or repair-independent photochemistry. |
| **3** | `SBS17b` | `LEGACY_KNOWN_ROTATIONAL` (pooled `A1` & `A2` opened in `766b81a`/`f1484c3`) | **Per-donor `p_donor_het` & global `tau²_DL` are freshly blind** on `VAL_DEV` | **In-place `10-kb` block-level Rademacher sign-flips (`donor_n_perm = 999`, `Steer 69b`)** preserving exact per-donor block clustering & sample counts. `200`-rep `DEV` twin-nulls (`alpha = 0.05 / 0.01`): **`SBS17b = 0.0500 (10/200) / 0.0050 (1/200)`** (down from pre-fix `0.0950 / 0.0150`); **`SBS7a = 0.0850 (17/200) / 0.0200 (4/200)`**; **`uniform (N=70k, mr=6) = 0.0350 (7/200) / 0.0050 (1/200)`** (all within exact 99% binomial bounds `[0.015, 0.095]` & `[0.000, 0.030]`). Plus falsifiable bootstrap `tau2_dl_ci95_lo > 0`. |
| **4** | `GSE296340` Chem, `GSE36979` MNase | `LEGACY_KNOWN_ROTATIONAL` (`GSE296340` dyads opened in `766b81a`; `GSE36979` MNase descriptive only) | **10-kb macro-block `c_rot` × `block_gc` compartment contrast is freshly blind** | **Joint `>= 5 Mb` circular chromosome shift (`999` shifts preserving within-map 10-kb autocorrelation and fixed `hg38` GC isochores)** + `5-Mb` block-bootstrap `95% CI` — directly falsifies coincidental chromosome-scale alignment with GC isochores. |
| **E** | `PROseq_HS30_Elongating`, `PROseq_NHS_Elongating` | **COMPLETELY BLIND (`0` prior `VAL_DEV` reads)** | **100% blind** (dataset `GSE89230` never opened on `VAL_DEV`) | **1:1 strand-matched elongating gene-body pseudo-event control (`TxCtrl`, `seed=20262071`, `mr=20`, `Steer 71b`)**: controls for strand-specific nucleotide/transcription-body composition (`DEV TxCtrl p_coh = +0.00010 P=0.157` [`HS30`], `-0.00011 P=0.140` [`NHS`]); real arms must exceed `TxCtrl` in `compare_pair`. Algebraic `strands * -1` flip (`[-90°, -35°]` -> `[+35°, +90°]`) is retained strictly as a sign-convention **orientation check** (`Steer 71a`). |

---

## 5. Policy on `VAULT_FINAL` & Unlock Procedure (`Steers 66a, 66c, 68d, 70d`)

1. **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) Stays Sealed Until Post-`AUDIT 2` Authorization:** `Corduroy` will **never** read `VAULT_FINAL` during `DEV` (`AUDIT 1`) or `VAL_DEV` (`AUDIT 2`) replication. Only after Endpoints `1–4` (and Exploratory `E`, if pursued) clear Claude Fable **`AUDIT 2` (`VAL_DEV`)** AND O.J.R. issues a separate written unseal order naming an exact clean git commit will `VAULT_FINAL` be unlocked solely for those confirmed endpoints, with all legacy-opened `VAULT_FINAL` arms (`PFV`, `UV_CPD`, `SBS17b`, `GSE296340`) explicitly tagged `LEGACY_KNOWN_ROTATIONAL` alongside freshly blind `Corduroy` readouts (`PRO-seq` remaining `FRESHLY_BLIND`).
2. **Two-Commit Ancestor Unlock Checklist (`Steer 68d`, `Steer 70d`):** Before running any `VAL_DEV` staging or endpoint script:
   - **Step A (Freeze commit):** Freeze all code, tests, `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`, [`investigations/stage_corduroy_split_assets.py`](../investigations/stage_corduroy_split_assets.py), and [`investigations/corduroy_valdev_runner.py`](../investigations/corduroy_valdev_runner.py) on `main` with a clean tracked tree, commit & push, and record that exact 40-char commit SHA as `<AUTH_COMMIT>`.
   - **Step B (Written O.J.R. authorization + single-file unlock commit):** Receive written O.J.R. authorization naming `<AUTH_COMMIT>`. Then create a single follow-up commit editing **ONLY** `splits/CORDUROY_DEV_LOCK.json` (`"val_dev_sealed": false, "authorized_val_dev_commit": "<AUTH_COMMIT>"`, keeping `"vault_final_sealed": true`), push to `origin main`, and re-verify `python -O -m unittest tests/test_corduroy_lock.py -v` and `python -m unittest tests/test_corduroy_parity.py -v` on the clean tree before executing:
     - `python investigations/stage_corduroy_split_assets.py --split VAL_DEV`
     - `python investigations/corduroy_valdev_runner.py --split VAL_DEV`
     *(The guard [`investigations/corduroy_guard.py`](../investigations/corduroy_guard.py) enforces `merge-base --is-ancestor <AUTH_COMMIT> HEAD`, `git diff --name-only <AUTH_COMMIT> HEAD == ["splits/CORDUROY_DEV_LOCK.json"]`, clean tracked tree, and tracked unmodified caller script.)*

---

## 6. Explicitly Not Pre-Registered / Deferred (`Pass 18 Sign-Off`)

To prevent scope creep or post-hoc rationalization, all items below are **explicitly excluded** from `VAL_DEV` confirmatory testing until their remaining open methodological blockers clear:
- **`Q1` categorical floor & non-null labels** (20%-jitter/`1:1`-thinned broad cfDNA tradeoff & `17.0%` [`34/200`] Pass 19 / `14–25%` Pass 18 pure-null `MIXED_OR_MODERATE` / `LINKER_NFR_ENRICHED` flags; `Steer 60`, `67d`).
- **`Q4` unoriented `SHL ±s` offset estimation** (`20%` coherent + `80%` jittered mixtures trigger false `IDENTIFIABLE_SHL` with nonzero `s_incoh = 6–12 bp`; `Steer 61`).
- **`Q2` real-arm distance estimates** (`3'SS/5'SS` and `cfDNA` withdrawn).
- **`100-kb` `p_block_het`, `p_lorenz_top10`, `gc_sp` (`0.055–0.110` uniform FPR) & spatial FWER clustering** (kept calibrated on uniform & twin nulls via Steer 62b/e, deferred pending broader real-arm specificity tests; `Steer 62c`).
- **`rot_c_diff` across mismatched phases** (replaced by common-frame `rot_complex_diff_mag`, newly calibrated in Pass 19; deferred from Endpoints 1–4).
- **Incoherent `q` and `q_adj` as nucleosomal readouts on ANY arm** (`SBS17b` `q_adj = +65.7` at `mr=6` -> `+24.8` at `mr=20` remains unexplained relative to chemical dyads, and `XR-seq` `q_adj < 0` at `mr=1..12` reflects central lesion motif asymmetry + `25-bp` bin aliasing; `Steers 63c, 65d`).
- **`SBS17b` density gradient (`within-donor` sparse, `n=0`), `d4_10` recurrence slope diff, and exposure-quartile `I²` monotonic trend** (`Steer 64`).
- **`PRO-seq` elongating-vs-paused contrast**, **`XR-seq` repair polarity/depletion biological claims** (`Steer 65d,e`), **`cfDNA` incoherent power**, **`eG4`** (permanently withdrawn), and **all Stage 2C GMM `K`-selection & homogeneity labels** (`Steer 65a–c`).
