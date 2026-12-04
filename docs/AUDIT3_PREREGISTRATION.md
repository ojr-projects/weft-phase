# `AUDIT 3` (`VAULT_FINAL`) Single-Shot Confirmatory Pre-Registration — `WEFT-Phase`

> **Governance Gate:** `Mode B — CONFIRMATORY` (Pre-Registered BEFORE Any `VAULT_FINAL` Read — Steers 31 & 32)
> **Locked `AUDIT 3` Code Commit (`Steer 31`):** **`9cdd80ce97806a33f01035dc290133d384d25e43` (`9cdd80c`)** — **ALL** staging, runner, evaluator, plotter, and `DEV` parity code committed cleanly before any `VAULT_FINAL` chromosome is ever read.
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — 0 lines modified across all frozen `pilot/` and `DEV` `results/` files)
> **Accepted `AUDIT 2` (`VAL_DEV`) Commit:** `766b81a` (Claude Fable Pass 9 ACCEPTED; O.J.R. Stipulation-S1 plots cleared 2026-12-04)
> **Held-Out Vault Status:** **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`; `675,912,099 bp` = `0.4596× DEV`) STRICTLY SEALED.** Both `pilot/audit3_stage_vault.py` and `pilot/audit3_vault_runner.py` refuse execution unless `--confirm-vault-unseal` is passed after Claude Fable Pass 10 clears Steers 31 & 32 AND O.J.R. authorizes unsealing.

---

## 1. Pre-Committed Codebase & Steer 32 `DEV` Parity Proof (`9cdd80c`)

All executable `AUDIT 3` code is locked at commit **`9cdd80ce97806a33f01035dc290133d384d25e43`** with exact SHA256 hashes:

| File | Role | SHA256 (`9cdd80c`) |
|---|---|---|
| `pilot/audit3_vault_core.py` | Split-parameterized (`DEV`/`VAULT_FINAL`) core + `ProvenanceLedger` | `c0ab25bde3432fc104a0fe3d9fcdf968b2980ea24d436366d2ca25e9f85e0ec2` |
| `pilot/audit3_stage_vault.py` | Dedicated `VAULT_FINAL` GSE296340 `-1 bp` dyad stager (`--confirm-vault-unseal`) | `76a05d58fdc38126ed5b7d318289aeb12d07a308a104fa2880a94e567070680b` |
| `pilot/audit3_vault_runner.py` | Single-shot `VAULT_FINAL` runner + `--summarize` evaluator (NO plotting; `--confirm-vault-unseal`) | `e9f10e72a7826d4ebdce884b2920cb66555baa1d290d4a3a5711c443c080c832` |
| `pilot/audit3_plot_figures.py` | Strictly separate Stipulation-S1 plotter (0 stats, 0 hard-coded result literals) | `de3491224396c6edc70e91f1fbdd3cd0e5771db110737aa8ae2a3a9cbc6f98af` |
| `pilot/audit3_dev_parity_test.py` | Steer 32 mandatory `DEV`-only parity test vs frozen `0cce49b` | `a0112fea5f8104dee7d827edb5c356576a90b985aa6678eb2d2a066fe755fc05` |
| `results/audit3_dev_parity_test.json` | Committed parity output (`all_checks_passed: true`, `332.7s`, `DEV` only) | `81da37dcf6aeb1f3efc9a24d71f8cac691abe67a06db4f9e7307dd76f4dd8e2d` |

**Parity Verification Summary (`results/audit3_dev_parity_test.json`, `DEV` ONLY):**
Every re-implemented helper and driver matched its frozen `0cce49b` original **bit-for-bit**:
1. `load_hg_split("DEV")`, `build_split_masks("DEV")`, `load_split_dyads("DEV")` (`N = 1,227,165`): exact equality (`np.array_equal`).
2. `FastChainLiftOverSplit("DEV")` vs `sandbox_v01.FastChainLiftOver` (5,000 `chr22` coords; `4,863` lifted): exact equality.
3. `compute_dyad_ww_and_ctx64_split` (`ww_max_abs_diff = 0.0`, `ctx64_max_abs_diff = 0`) & `precompute_dyad_4mer_split` (`m4_exact = true`): exact equality.
4. `ExactOEShiftNullCacheSplit` (`k=3` & `k=4 half`, `B = 286`): exact equality on `M_obs` and `M_blk`.
5. Track 1 `run_a1_track1_split` + `run_a2_track1_split` on real `DEV` `SBS17b`: `a1_rank12_identical = true`, `a2_r_obs_max_abs_diff = 0.0`, exact `R_nb = 25.559`, `amp_f0 = 0.3717`, `phi = 178.5°`, `p_FWER = 0.001`, exact `Delta_nb` donor-bootstrap 95% CI.
6. Track 2 `load_integration_arm_split` + `run_a1_track2_split` + `run_a2_generic_split` on real `DEV` `PFV_Cellular_WT_hg38` (`a1_identical = true`, `a2_r_obs_max_abs_diff = 0.0`, `R_nb = 6.034`, `amp = 0.2782`, `shl35_excess = 2.578`) and Track 4 `filter_and_thin_split` + `run_a1_track4_split` (`n_thinned = 33,702`, `a1_identical = true`).

---

## 2. Locked Staging, Coordinates, Accessions & Seeds (`Steer 32`)

### 2.1 `VAULT_FINAL` Chemical Dyad Staging (`pilot/audit3_stage_vault.py`)
- **Target split:** `VAULT_FINAL` autosomes ONLY (`chr2, chr8, chr10, chr16, chr20`; `675,912,099 bp`).
- **Exact GEO bigWig accessions & SHA256s (GSE296340 interphase HeLa S3, identical to `DEV` & `VAL_DEV`):**
  1. `GSM8968767_Hela-NS-chem-1_umap.bw` (`148,851,675` B, SHA256 `3c20c6e3b8bfa148ad330ccc77ef158536d877a7d13834ae2177e4521df097e3`)
  2. `GSM8968768_Hela-NS-chem-2_umap.bw` (`228,287,740` B, SHA256 `2e1f127a9c45baa79a97d6d2d55c693198e1cd70cf3bb1dbb24f77fac0ae7246`)
- **Threshold & thinning rule:** Pool whole-147bp-valid calls (`umap k50 == 1.0`, `~rmsk`, `~TRF`, `A/C/G/T` across `[p-73 : p+74]`) from both replicates across `VAULT_FINAL`, retain `score >= pooled_median(VAULT_FINAL)` (exact same within-split pooled-median rule as `DEV` and `VAL_DEV`), greedy-thin by descending score with `D_min = 200 bp`, apply the pre-registered `-1 bp` symmetry shift, re-verify whole-147bp validity, and write `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`.
- **QC sanity target:** Verify `WW-SS` `φ(f0)` at `shift = -1 bp` centers near `±180°` (matching `DEV 179.96°` and `VAL_DEV 179.77°`).

### 2.2 Locked `VAULT_FINAL` `cfDNA` Region Rule & Donors
- **Exact `VAULT_FINAL` coordinates (`5 × 20 Mb = 100 Mb`, euchromatic non-centromeric slices):**
  - `chr2:20000000-40000000`
  - `chr8:20000000-40000000`
  - `chr10:20000000-40000000`
  - `chr16:10000000-30000000`
  - `chr20:35000000-55000000`
- **Extraction rule (identical to `DEV` & `VAL_DEV`):** `tabix` query per region, `MAPQ >= 30`, fragment length `100 <= (end - start) <= 150 bp`, deterministic `stride = 3` per region, extract `5′` cleavage end (`start` on `+`, `end - 1` on `-`), `200 bp` greedy thinning + whole-147bp mask, `M = 6 bp` rank-12 `A1` with center 3-mer-matched controls, 4-mer conditioned `A2` on `-1 bp` HeLa dyads.
- **Donors (all Snyder et al. 2016 `GSE71378` deep-WGS healthy plasma dsDNA, native FinaleDB `hg38`):**
  1. **Primary carried donor:** `cfDNA_Short_100_150_5pEnd` (`IH02`, FinaleDB `EE86275`, `2.57 GB`).
  2. **O.J.R.-Authorized Scope Extension (`[EXTENDED — O.J.R. 2026-12-04]`):**
     - `cfDNA_IH01_Short_100_150_5pEnd` (`IH01`, FinaleDB `EE86274`, `4.74 GB`, `https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86274/hg38/EE86274.hg38.frag.tsv.bgz`)
     - `cfDNA_BH01_Short_100_150_5pEnd` (`BH01`, FinaleDB `EE86217`, `5.31 GB`, `https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz`)
     - Evaluated **zero-shot on `VAULT_FINAL`** against `IH02`'s frozen `0cce49b` `DEV` reference (`φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928`, `OUT = 0°`), testing simultaneous cross-donor and cross-chromosome generalization per donor independently (retaining `"consistent with"` wording per locked F3 rule; explicitly NOT a donor-level cluster bootstrap at `D = 3`).

### 2.3 Locked Separate `1000G` Sequence-Level (`A1`-Only) Cell
- **Input VCFs:** 1000 Genomes NYGC 30× high-coverage phased `hg38` VCFs on **`chr16` + `chr20`** (`154.8 Mb`, exact 2-chromosome counterpart to `DEV chr19+chr22` and `VAL_DEV chr18+chr21`):
  - `1kGP_high_coverage_Illumina.chr16.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`
  - `1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`
- **Cell & parameters:** `Rare_AC2_5_nonCpG` (`PASS`/`.`, biallelic SNVs, `2 <= AC <= 5`, non-CpG `C>T`/`G>A` excluded), `200 bp` greedy thinning + whole-147bp mask, `M = 5 bp` mouse-trained Kirchhoff rank-12 `A1` vs local center-3mer-matched controls, cap `max_n_a1 = 80,000`.
- **Claim boundary (`Steer 32` / `Steer 33c`):** Strictly separated from the physical `A2` dyad arms as an **`A1`-only, sequence-level periodicity claim** (`p_FWER <= 0.05 & R_nb >= 2.0 & φ̂_A1` in `IN` half-circle `180°`). Shows sequence-level `10.2 bp` IN-phase periodicity around rare non-CpG variants against matched controls; makes **no** physical dyad-positioning claim (somatic HeLa `A2` is reported descriptively alongside a dedicated Stipulation-S1 spectrum plot `results/fig_audit3_vault_germline_a1.png`).

### 2.4 Locked RNG Seeds Table (All `pilot/audit3_vault_runner.py` Calls)
| Component / Arm | Load / Thin Seed | `A1` Seed(s) | `A2` / Contrast Seed(s) |
|---|---:|---|---|
| Shift cache `k=3` (Track 1, 5-Mb blocks) | — | — | `3201` (`+700` per arm) |
| Shift cache `k=4` int / half (Tracks 2 & 4, 5-Mb blocks) | — | — | `4050` / `4051` (`+700` per arm) |
| Shift cache `k=4` `chr16+chr20` (1000G desc. A2, 1-Mb blocks) | — | — | `6650` (`+700`) |
| `SBS7a` / `SBS7d` / `SBS17a` / `SBS17b` / `SBS1` / `SBS7c` | deterministic | off-dyad `3100..3105`; all-VAULT `3500..3505` | `3200..3205` |
| `PFV_Cellular_WT_hg38` / `PFV_InVitro_NakedDNA_hg38` | `4000` / `4001` | `4100` / `4101` | `4200` / `4201`; paired swap `A1=4301, A2=4302, SHL3.5=4303` |
| `MLV_K562_WT` | `4002` | `4102` | `4202` |
| `UV_CPD_Cellular_GSE119249` / `UV_CPD_NakedDNA_GSE119249` | `6001` / `6002` | `6101` / `6102` | `6201` / `6202`; paired swap `A1=6501, A2=6502` |
| `UV_CPD_GM12878_GSE98025` | `6116` | `6216` | `6316` |
| `cfDNA_Short_100_150_5pEnd` (`IH02`) | `6201` | `6301` | `6401` |
| `cfDNA_IH01_Short_100_150_5pEnd` (`EE86274`) `[EXTENDED]` | `6211` | `6311` | `6411` |
| `cfDNA_BH01_Short_100_150_5pEnd` (`EE86217`) `[EXTENDED]` | `6221` | `6321` | `6421` |
| `Germline_1000G_Rare_AC2_5_nonCpG` (`chr16+chr20`) | `6601` | `6701` | `6801` (descriptive HeLa A2) |

---

## 3. Exact 15-Arm Slate, Locked `A_rot` Axis, Reference Values & Pass Rules (`Steer 32`)

- **Withdrawn / Excluded Arms (ZERO Return):** `HIV1_293T_WT` (failed `(ii)` on `VAL_DEV`), `cfDNA_Mono_160_175_Midpoint` (failed `(ii)` on `VAL_DEV`), bonus `HIV1_HeLa_All_Matched`, the 6 non-replicated Tier-2 somatic arms (`SBS18, SBS5, SBS4_LungNonPCAWG, SBS40, SBS12, SBS4_LiverICGC`), **F1** (`SBS2`/`SBS13` — explicitly dropped as indeterminate on `VAL_DEV`; non-significant `A1` phases cannot trigger a sign-flip test), **F2** (Track 3 TFs — null `0/3`, `0/5` on `VAL_DEV`), and **F3** (naked `6-4PP` already recurred on `VAL_DEV`, permanently locking `"consistent with"` wording for all unpaired `A2` arms).
- **Locked `A_rot` Projection Axis:** Pre-registered binary rotational sign axis **`0.0°` (`OUT`)** or **`180.0°` (`IN`)** per arm (identical to `AUDIT 2`).
- **Locked Reference Values for Criteria `(iii)` (`|Δφ| <= 30°`) and `(v)` (`0.5× <= amp_VAULT / amp_DEV <= 2.0×`):** Evaluated strictly against the **frozen `0cce49b` `DEV` reference** listed below (`VAL_DEV` shown descriptively for cross-split tracking).
- **Standard 5 Criteria (`PASS_ALL_5`) for Unpaired Physical `A2` Arms:**
  - `(i)` `p_FWER_shift_1000 <= 0.05`
  - `(ii)` `R_nb >= 2.0` AND `Delta_nb_boot95_ci[0] > 0.0`
  - `(iii)` `sign(φ̂_A2) == expected_sign` AND `|wrap_deg(φ̂_A2 - φ̂_DEV)| <= 30.0°` AND `sign(φ̂_A1) == sign(φ̂_A2)` *(with `A1` joint-gate pass/fail explicitly reported for every arm)*
  - `(iv)` `A_rot_dev_dir_boot95_ci[0] > 0.0`
  - `(v)` `0.5 <= (amp_f0_VAULT / amp_f0_DEV) <= 2.0`
- **Paired Causal Arms Rule (`PFV_Cellular_WT_vs_NakedDNA`, `UV_CPD_Cellular_vs_NakedDNA_GSE119249` — `Steer 32`):**
  - **Mandatory reporting:** Report naked `A2` `p_FWER`, `R_nb`, `amp_f0`, and `φ` explicitly alongside cellular values; never describe a non-null naked `A2` as `"naked null"`.
  - **Confirmatory claim & `(i)–(v)` gate:** Cellular far exceeds naked — `(i)` BOTH `p_FWER_cell_vs_naked_swap <= 0.05` AND cellular `p_FWER_shift <= 0.05`; `(ii)` cellular `R_nb >= 2.0` AND cellular `Delta_nb_lo95 > 0`; `(iii)` same sign/phase rule on cellular `A2` & `A1`; `(iv)` paired `A_rot_diff_lo95 > 0` AND paired `A1_amp_diff_lo95 > 0` AND naked `A1` fails joint gate (`not (p_FWER <= 0.05 and R_nb >= 2.0)`); `(v)` cellular `amp_f0_VAULT / amp_f0_DEV` in `[0.5, 2.0]`.

### 3.1 Physical-Overlay (`A2` + `A1`) & Docking Arms (12 Carried Arms)
| # | Track | Arm | Group | Locked `A_rot` Axis | Frozen `DEV` Ref `φ̂_DEV` | Frozen `DEV` Ref `amp_f0_DEV` | Desc. `VAL_DEV` `φ̂` / `amp_f0` | Claim Wording Bound |
|---:|:---:|---|---|:---:|---:|---:|---|---|
| 1 | 1 | `SBS7a` | Tier 1 | `0°` (`OUT`) | `-1.13°` | `0.1676` | `+1.03°` / `0.1554` | Consistent w/ nucleosome UV/repair |
| 2 | 1 | `SBS7d` | Tier 1 | `0°` (`OUT`) | `+1.18°` | `0.2114` | `-0.94°` / `0.2058` | Consistent w/ nucleosome UV/repair |
| 3 | 1 | `SBS17a` | Tier 1 | `180°` (`IN`) | `-175.68°` | `0.3592` | `+177.55°` / `0.3330` | Consistent w/ nucleosome oxidation |
| 4 | 1 | `SBS17b` | Tier 1 | `180°` (`IN`) | `+178.63°` | `0.3713` | `+179.15°` / `0.3472` | Consistent w/ nucleosome oxidation |
| 5 | 1 | `SBS1` | Tier 1 | `0°` (`OUT`) | `+10.59°` | `0.0770` | `-2.00°` / `0.0669` | Consistent w/ nucleosome deamination |
| 6 | 1 | `SBS7c` | Tier 2 Repl. | `0°` (`OUT`) | `+7.46°` | `0.0921` | `-7.02°` / `0.0910` | Consistent w/ nucleosome UV/repair |
| 7 | 2 | `PFV_Cellular_WT_vs_NakedDNA` | Tier 1 (Paired) | `180°` (`IN`) | `-176.54°` | `0.2782` | `+174.79°` / `0.2313` | Paired causal: cellular far exceeds naked |
| 8 | 2 | `MLV_K562_WT` | Tier 1 | `180°` (`IN`) | `+175.64°` | `0.2536` | `+179.54°` / `0.2593` | Consistent w/ nucleosome integration |
| 9 | 4 | `UV_CPD_Cellular_vs_NakedDNA_GSE119249` | Tier 1 (Paired) | `0°` (`OUT`) | `-2.15°` | `0.0755` | `+0.26°` / `0.0676` | Paired causal: cellular far exceeds naked |
| 10 | 4 | `UV_CPD_GM12878_GSE98025` | Tier 1 | `0°` (`OUT`) | `-5.56°` | `0.0505` | `-6.78°` / `0.0491` | Consistent w/ nucleosome UV damage |
| 11 | 4 | `cfDNA_Short_100_150_5pEnd` (`IH02`) | Tier 1 | `0°` (`OUT`) | `+5.36°` | `0.0928` | `-7.89°` / `0.0888` | Consistent w/ nucleosome cleavage (`IH02`) |
| 12 | 2 | `SHL35_Docking_PFV_WT_vs_Naked` | Tier 2 Repl. | Docking diff `> 0` | `DEV +2.673` | `[+2.351, +2.973]` | `VAL +2.094 [+1.749, +2.425]` | Pass: `boot95_ci[0] > 0.0` |

### 3.2 Separate Sequence-Level (`A1`-Only) Arm (1 Arm — NOT Grouped With `A2` Arms)
| # | Track | Arm | Chroms / Rule | Frozen `DEV` Ref (`chr19+22`) | Desc. `VAL_DEV` (`chr18+21`) | Pass Rule |
|---:|:---:|---|---|---|---|---|
| 13 | 4 | `1000G_Rare_AC2_5_nonCpG_A1_M5` | `chr16+chr20`, `M=5` rank-12, cap `80k` | `z=4.88, R_nb=9.64, p=0.001, φ=-166.3°` | `z=3.43, R_nb=3.47, p=0.001, φ=+177.3°` | `p_FWER <= 0.05 & R_nb >= 2.0 & IN (180°)` |

### 3.3 O.J.R.-Authorized Deep Healthy `cfDNA` Generalization Donors (`+2` Arms — `[EXTENDED — O.J.R. 2026-12-04]`)
| # | Track | Arm (FinaleDB Entry) | Locked `A_rot` Axis | Zero-Shot `DEV` Ref (`IH02` `0cce49b`) | Pass Rule & Wording Bound |
|---:|:---:|---|:---:|---|---|
| 14 | 4 | `cfDNA_IH01_Short_100_150_5pEnd` (`EE86274`) | `0°` (`OUT`) | `φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928` | Full 5 criteria `(i)–(v)`; per-donor replication, *"consistent with"* |
| 15 | 4 | `cfDNA_BH01_Short_100_150_5pEnd` (`EE86217`) | `0°` (`OUT`) | `φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928` | Full 5 criteria `(i)–(v)`; per-donor replication, *"consistent with"* |

---

## 4. Airtight `AUDIT 3` Runtime Provenance & Stipulation-S1 Protocol (`Steer 31`)

1. **Zero Modifications Between Run and Commit:** Once Pass 10 clears and O.J.R. authorizes unsealing, execute `audit3_stage_vault.py`, `audit3_vault_runner.py --tracks ...`, and `audit3_vault_runner.py --summarize` **ONCE** with `--confirm-vault-unseal` on a clean git checkout (`git_is_clean: true`). No file under `pilot/` or `results/` may be edited between execution and the `AUDIT 3` commit.
2. **Raw Unedited Logs Committed Verbatim:** Every step tees BOTH `stdout` AND `stderr` directly into raw unedited logs committed as-is (containing git HEAD, dirty status, script SHA256s, every input SHA256 + decompressed SHA256 for `.gz` masks, and every output SHA256 via `ProvenanceLedger.print_to_log()`):
   - `results/audit3_vault_staging_raw_log.txt` (+ `results/audit3_vault_dyads_qc.json`)
   - `results/audit3_vault_raw_log_<machine>.txt` (+ `results/audit3_vault_manifest_<machine>.json`, NEVER deleted!)
   - `results/audit3_vault_summary_raw_log.txt` (+ `results/audit3_vault_summary.json`)
3. **Separate Stipulation-S1 Plotting (`pilot/audit3_plot_figures.py`):** Executed strictly after `--summarize`, generating three zero-literal Stipulation-S1 figures for O.J.R. inspection:
   - `results/fig_audit3_vault_replication.png` (phase, amplitude, 3-split scoreboard)
   - `results/fig_audit3_vault_curves.png` (4-panel `r(d)` phasing curves incl. 3-donor `cfDNA` overlay vs `DEV`)
   - `results/fig_audit3_vault_germline_a1.png` (dedicated `1000G` `chr16+chr20` `A1` narrowband spectrum + descriptive HeLa `A2` companion)
