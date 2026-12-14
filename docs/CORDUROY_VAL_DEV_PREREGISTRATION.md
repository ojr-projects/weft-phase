# Restricted `VAL_DEV` Pre-Registration — `Corduroy` Stage 1–2C (`AUDIT 2` Draft)

- **Document Status:** Restricted `DEV`-freeze pre-registration draft prepared for **Claude Fable Pass 19 Audit** (`Steer 66c`, `Steer 50b/d`, `Steer 60d`, and Pass 18 Sign-Off `docs/audit/AUDIT_LOG.md`).
- **Execution Status:** **`VAL_DEV` AND `VAULT_FINAL` REMAIN PHYSICALLY SEALED AND UNREAD (`val_dev_sealed: true`, `vault_final_sealed: true` in `splits/CORDUROY_DEV_LOCK.json`).** No `VAL_DEV` run is permitted until Pass 19 clears AND O.J.R. issues explicit written commit authorization naming the exact frozen commit hash.
- **Engine Lock (`Stage 1` Parity & `Steer 66a` Guard):**
  - Stage 1 parity verified between `corduroy` (`Rust`) and legacy `weft_phase` (`python -m unittest tests/test_corduroy_parity.py -v`: `8/8 OK`; `python -O -m unittest tests/test_corduroy_lock.py -v`: `2/2 OK`).
  - Hard lock enforcement in [`investigations/corduroy_guard.py`](../investigations/corduroy_guard.py): unlocking `VAL_DEV` or `VAULT_FINAL` requires (1) default `splits/CORDUROY_DEV_LOCK.json` (no custom `--lock-file`), (2) `git rev-parse HEAD` matching the exact 40-char authorized commit SHA in `CORDUROY_DEV_LOCK.json`, and (3) zero dirty tracked files (`git status --porcelain --untracked-files=no`). Zero `assert` statements are used in the guard (`python -O` safe).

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
| **Transcriptional elongation & broad-motif sensitivity** (`PRO-seq` Pol II active-site `3'`, canonical G4 motifs) | `mr = 20` (`41-bp` core mask) | Excludes the entire Pol II core footprint / G4 tract (`<= 32 bp`) to test strictly outside-footprint `10.5-bp` flanking phasing. |

---

## 3. Strictly Restricted `VAL_DEV` Endpoints (`Endpoints 1–4` + Exploratory `E` ONLY)

Matching `docs/audit/AUDIT_LOG.md` Pass 18 Sign-Off (`Steer 50b/d`, `66c`), **ONLY** the four confirmatory endpoints (`1–4`) and one exploratory continuity endpoint (`E`) below are pre-registered for `VAL_DEV`. Every parameter (`k_twins = 8, d_min = 600, d_max = 2000, thin_bp = 200, max_events = 150_000` per arm where applicable, `n_perm = 999, n_boot = 200` for `compare_pair`, `donor_n_perm = 999` for `decompose`) is frozen before execution.

### 3.1 Confirmatory & Exploratory Endpoint Definitions

| # | Endpoint & Arm Pair | Fixed Estimand & Parameters | Observed `DEV` Benchmark (`Pass 18/19`) | Pre-Registered `VAL_DEV` Pass Criterion | Claim Scope Condition |
|---:|---|---|---|---|---|
| **1** | **`PFV_WT` − `PFV_Naked`** (`PFV_Cellular_WT_hg38` vs `PFV_InVitro_NakedDNA_hg38`) | `p_coh_cmf_diff` from `idx.compare_pair(..., mask_radius=6, thin_bp=200, k_twins=8, max_events=150_000, n_perm=999, n_boot=200)` (`10-kb` block Rademacher permutation & bootstrap) | `+0.2482` (`CI95 [+0.2215, +0.2840]`, `SE = 0.01569`, `P <= 0.001`) | `p_coh_cmf_diff > 0` with `95% CI` strictly above `0` AND `p_two_sided <= 0.01` | Discloses that both arms' legacy `v1.0.0`/`v1.1.0` rotational `A1` result is known on `VAL_DEV`; tests only the newly defined `Q1` translational core-minus-flank `p_coh` contrast. |
| **2** | **`UV_CPD_Cell` − `UV_CPD_Naked`** (`UV_CPD_Cellular_GSE119249` vs `UV_CPD_NakedDNA_GSE119249`) | `p_coh_cmf_diff` from `idx.compare_pair(..., mask_radius=1, thin_bp=200, k_twins=8, max_events=150_000, n_perm=999, n_boot=200)` | `+0.00805` (`CI95 [+0.00602, +0.01012]`, `SE = 0.001115`, `P <= 0.001`) | `p_coh_cmf_diff > 0` with `95% CI` strictly above `0` AND `p_two_sided <= 0.01` | Same as Endpoint 1: legacy `A1` rotational result known on `VAL_DEV`; tests the newly defined paired translational contrast (`mr = 1`). |
| **3** | **`SBS17b` Between-Donor Heterogeneity** (PCAWG + nonPCAWG `SBS17b`) | `donor_summary.p_donor_het` (`idx.decompose(..., groups_by_c=donors, mask_radius=6, thin_bp=200, k_twins=8, donor_n_perm=999)`, block-respecting donor shuffles) **co-reported with 1D DerSimonian–Laird `tau²` + 500-rep donor-bootstrap 95% CI** | `282` donors, `I² = 65.2%`, `p_donor_het <= 0.001`; `Q2–Q4` `tau²_DL = 0.0266–0.0339` (`Q3 [0.0034, 0.0478]`, `Q4 [0.0075, 0.0582]`) | `p_donor_het <= 0.01` AND global DerSimonian–Laird `tau²_DL > 0` (donor-bootstrap `95% CI` lower bound `>= 0`, `Q4` > `0`) | **Claim restricted strictly to:** *"SBS17b rotational amplitude is heterogeneous between donors."* **ZERO** density-gradient, recurrence, or nucleosome-attribution claims (`Steer 64`). |
| **4** | **`GSE296340` Chem − `GSE36979` MNase Compartment GC Contrast** | Spearman `rho` between `10-kb` macro-block `c_rot` (`mr = 1`, `max_events = 150_000`) and `10-kb` `block_gc`, evaluated by `999` circular chromosome shifts (`>= 5 Mb`, average-rank ties) and paired `5-Mb` block-bootstrap `95% CI` (`500`+ reps) of `rho_chem - rho_mnase` | `rho_chem = +0.0642` (`[+0.0560, +0.0728]`), `rho_mnase = -0.0512` (`[-0.0603, -0.0425]`), `diff = +0.1154` (`5-Mb CI95 [+0.1033, +0.1275]`, `p_circ_shift_diff <= 0.001`) | `5-Mb` block-bootstrap `95% CI` of `rho_chem - rho_mnase` strictly `> 0` AND `p_circ_shift_diff <= 0.01` | Explicitly labelled as a **property of the two nucleosome-mapping chemistries** (`H4S47C` vs `MNase`). `near_tss`, `exonic`, and `ctcf_bound` correlations are logged **strictly descriptively** (`AUDIT_LOG.md` line 1927). |
| **E** *(Exploratory)* | **`PROseq_HS30_Elongating` & `PROseq_NHS_Elongating`** (`GSE89230`, `mr = 20`) | `q1.p_coh_core_minus_flank > 0`, `q1.coh_on_minus_sb_core > 0` (`idx.scan(..., mask_radius=20)`), outer-window (`15 <= |x| <= 65 bp`) coherent phase `phi_outer_15_65_deg`, AND strand-flip control (`strands * -1`) | `HS30`: `pCoh=+0.00413 (P<=0.001)`, `on_sb=+0.04789 (P<=0.001)`, `phi=-67.3°` (`+67.7°` flipped); `NHS`: `pCoh=+0.00525 (P<=0.001)`, `on_sb=+0.05989 (P<=0.001)`, `phi=-60.1°` (`+60.4°` flipped) | **Exploratory:** BOTH arms achieve `p_coh > 0 (P <= 0.01)`, `coh_on_minus_sb_core > 0 (P <= 0.01)`, `phi_outer_15_65_deg in [-90°, -35°]` (and flips into `[+35°, +90°]` under `strands * -1`) | **NO paused contrast, NO pausing or nucleosome-eviction wording.** Must reproduce on an **independent non-`GSE89230` PRO-seq library** before any biological reading (`AUDIT_LOG.md` line 1928). |

---

## 4. Blind vs. Legacy-Known Status & Per-Endpoint Falsifying Controls (`Steers 50b, 50d, 66c`)

Because chromosome hold-out alone tests finite-sample variance and overfitting rather than systematic sequence-context or mapping artifacts (`AUDIT_LOG.md` line 1932), each endpoint declares its **legacy `VAL_DEV` knowledge status (`f1484c3`/`766b81a`)** and a **specific falsifying control**:

| # | Arm(s) | Legacy `v1.0/v1.1` `VAL_DEV` Status (`f1484c3`) | Corduroy Estimand Blindness | Pre-Registered Falsifying Control (`Steer 50d`) |
|---:|---|---|---|---|
| **1** | `PFV_WT`, `PFV_Naked` | `LEGACY_KNOWN_ROTATIONAL` (`A1` opened in `766b81a`/`f1484c3`) | **Translational `Q1 p_coh_cmf_diff` is freshly blind** (never evaluated on `VAL_DEV`) | Matched local `3-mer` **naked in-vitro integration DNA (`PFV_InVitro_NakedDNA_hg38`)** + `200`-rep unequal-density `compare_pair` null (`DEV FPR = 0.005`); endpoint fails if cellular events do not exceed naked DNA in core-minus-flank `p_coh`. |
| **2** | `UV_CPD_Cell`, `UV_CPD_Naked` | `LEGACY_KNOWN_ROTATIONAL` (`A1` opened in `766b81a`/`f1484c3`) | **Translational `Q1 p_coh_cmf_diff` is freshly blind** | Matched local `3-mer` **naked-DNA UV photoproduct library (`UV_CPD_NakedDNA_GSE119249`)** — directly falsifies DNA-intrinsic CPD sequence susceptibility or repair-independent photochemistry. |
| **3** | `SBS17b` | `LEGACY_KNOWN_ROTATIONAL` (pooled `A1` & `A2` opened in `766b81a`/`f1484c3`) | **Per-donor `p_donor_het` & `tau²_DL` are freshly blind** on `VAL_DEV` | **Block-respecting within-10-kb-cluster donor label permutation (`donor_n_perm = 999`)** preserving spatial clustering & exposure distribution + `200`-rep uniform-null `donor_het` calibration (`DEV FPR = 0.065` at `N=70k, mr=6`; `0.025–0.095` across `3×3` grid); falsifies if heterogeneity vanishes (`p_donor_het > 0.01` or `tau²_DL <= 0`). |
| **4** | `GSE296340` Chem, `GSE36979` MNase | `LEGACY_KNOWN_ROTATIONAL` (`GSE296340` dyads opened in `766b81a`; `GSE36979` MNase descriptive only) | **10-kb macro-block `c_rot` × `block_gc` compartment contrast is freshly blind** | **Joint `>= 5 Mb` circular chromosome shift (`999` shifts preserving within-map 10-kb autocorrelation and fixed `hg38` GC isochores)** + `5-Mb` block-bootstrap `95% CI` — directly falsifies coincidental chromosome-scale alignment with GC isochores. |
| **E** | `PROseq_HS30_Elongating`, `PROseq_NHS_Elongating` | **COMPLETELY BLIND (`0` prior `VAL_DEV` reads)** | **100% blind** (dataset `GSE89230` never opened on `VAL_DEV`) | **Exact strand-flip control (`strands * -1`):** true oriented chromatin-boundary phasing must invert `phi_outer_15_65_deg` cleanly (`[-90°, -35°]` ↔ `[+35°, +90°]`) while preserving `p_coh` and `on_minus_sb`; un-oriented sequence composition fails sign-flip invariance. |

---

## 5. Policy on `VAULT_FINAL` & Unlock Procedure (`Steers 66a, 66c`)

1. **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) Stays Sealed Until Post-`AUDIT 2` Authorization:** `Corduroy` will **never** read `VAULT_FINAL` during `DEV` (`AUDIT 1`) or `VAL_DEV` (`AUDIT 2`) replication. Only after Endpoints `1–4` (and Exploratory `E`, if pursued) clear Claude Fable **`AUDIT 2` (`VAL_DEV`)** AND O.J.R. issues a separate written unseal order naming an exact clean git commit will `VAULT_FINAL` be unlocked solely for those confirmed endpoints, with all legacy-opened `VAULT_FINAL` arms (`PFV`, `UV_CPD`, `SBS17b`, `GSE296340`) explicitly tagged `LEGACY_KNOWN_ROTATIONAL` alongside freshly blind `Corduroy` readouts (`PRO-seq` remaining `FRESHLY_BLIND`).
2. **Unlock Checklist (`Steer 66a`):** Before running any `VAL_DEV` script:
   - Freeze the pre-registered code + `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md` on `main` (clean working tree), commit and push, and record the exact 40-char commit SHA.
   - Receive written O.J.R. authorization naming that commit SHA; update `splits/CORDUROY_DEV_LOCK.json` (`"val_dev_sealed": false, "authorized_val_dev_commit": "<exact SHA>"`, keeping `"vault_final_sealed": true`), commit that single lockfile update so the tree is clean at that HEAD, and re-verify `tests/test_corduroy_lock.py` and `tests/test_corduroy_parity.py`.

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
