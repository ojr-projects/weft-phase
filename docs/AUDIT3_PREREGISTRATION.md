# `AUDIT 3` (`VAULT_FINAL`) Single-Shot Confirmatory Pre-Registration — `WEFT-Phase` *(Re-Issued Per Pass 10 Steers 35–38)*

> **Governance Gate:** `Mode B — CONFIRMATORY` (Pre-Registered BEFORE Any `VAULT_FINAL` Read — Steers 31, 32, 35, 36, 37, 38)
> **Locked `AUDIT 3` Code Commit (`Steers 31, 36, 37`):** **`f0fc7190647285ed369ba32d372cd18e8b0c81a1` (`f0fc719`)** — ALL staging, runner, evaluator, plotter, safeguard-test, and parity-test code committed cleanly before any `VAULT_FINAL` chromosome is ever read.
> **Machine-Checked Lockfile (`Steer 36`):** `splits/AUDIT3_LOCK.json` (verifies `code_commit = f0fc7190...`, all 15 direct + transitive `pilot/*.py` script SHA256s, and both GSE296340 bigWig SHA256s BEFORE any vault read).
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — 0 lines modified across all frozen `pilot/` and `DEV` `results/` files).
> **Accepted `AUDIT 2` (`VAL_DEV`) Commit:** `766b81a` (Claude Fable Pass 9 ACCEPTED; Steers 33 & 34 `VERIFIED_CLOSED` in Pass 10; O.J.R. Stipulation-S1 plots cleared 2026-12-04).
> **Held-Out Vault Status:** **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`; `675,912,099 bp` = `0.4596× DEV`) STRICTLY SEALED.** Both `pilot/audit3_stage_vault.py` and `pilot/audit3_vault_runner.py` enforce hard-refusal preflight checks (clean git tree, `--confirm-vault-unseal`, exact `--expected-head`, lockfile script & bigWig SHA256s, non-existing outputs) before opening any log or data file.

---

## 1. Pre-Committed Codebase, Expanded `DEV` Parity Proof (`Steer 37`) & Safeguard Refusal Proof (`Steer 36`)

All executable `AUDIT 3` code is locked at commit **`f0fc7190647285ed369ba32d372cd18e8b0c81a1` (`f0fc719`)** with exact SHA256 hashes (all 9 frozen transitive `pilot/*.py` module SHA256s are likewise locked in `splits/AUDIT3_LOCK.json`):

| File | Role | SHA256 (`f0fc719` / clean run) |
|---|---|---|
| `pilot/audit3_vault_core.py` | Split-parameterized (`DEV`/`VAULT_FINAL`) core + hard-refusal preflight + `ProvenanceLedger` | `d872a2a75956dfb2a78dffe3eba1cd6e985d052db989035129bdfc9aea014a09` |
| `pilot/audit3_stage_vault.py` | Dedicated `VAULT_FINAL` GSE296340 `-1 bp` dyad stager (hard-refusal preflight) | `d0fb9d053611e0ec691c559d2a783f0dfe458442612ae6a196ccb57b685e5cec` |
| `pilot/audit3_vault_runner.py` | Single-shot `VAULT_FINAL` runner + `--summarize` evaluator (NO plotting; hard-refusal preflight) | `371d4572501c1b105fd11e897a8cf37c2835772d8f4f3a1cc014f1fe0eceadd0` |
| `pilot/audit3_plot_figures.py` | Strictly separate Stipulation-S1 plotter (0 stats, 0 hard-coded result literals) | `93ffe9bbcfc06d5351d45d091ff7bda8ed0e34703d543a75fe7f1959ca7b4b0c` |
| `pilot/audit3_dev_parity_test.py` | Steer 37 expanded 9-group zero-`assert` `DEV`-only parity test vs frozen `0cce49b` | `6e44988421b51b8a5dae49209b0bd3983378eb011021d7e4746179063d921bf7` |
| `pilot/audit3_safeguard_tests.py` | Steer 36 committed 15-test zero-`assert` refusal verification suite | `f7e6904d8da3856693f90e08f0cf1540e69ddafea96967729392176ab2cf40b7` |
| `results/audit3_dev_parity_test.json` | Clean-checkout `f0fc719` `python -O` parity output (`git_is_clean: true`, `592.1s`) | `6133e44ed601331233df47bdc4528d79abf5fc5417de5caf85fc813acb5ea29a` |
| `results/audit3_dev_parity_raw_log.txt` | Raw unedited log of clean-checkout `f0fc719` parity test | `8134fb71934fa2b0e4f2a7cf639012ece69d8657bb270ada4f79ca8168252be7` |
| `results/audit3_safeguard_tests.json` | Steer 36 `python -O` refusal verification output (`15/15` refusals verified) | `aff46a11b8e1379b1bedc95b566313e6eb231a747ce82b25deae202a57c07e7b` |
| `results/audit3_safeguard_tests_raw_log.txt` | Raw unedited log of Steer 36 refusal suite | `ed20a5760effcd940443e41c932ec1fad4b3dbe23c5a06829fa629ca382ea1e8` |

### 1.1 Expanded Steer 37 `DEV` Parity Summary (`results/audit3_dev_parity_test.json`, Run Under `python -O` on Clean `f0fc719`)
Every check uses explicit `RuntimeError` guards (zero `assert` statements) and records measured numeric differences (`0` / `0.0` across all 9 groups):
1. **FASTA, whole-147bp masks, & `DEV` dyads (`N = 1,227,165`):** `0` sequence/mask/dyad mismatches.
2. **LiftOver (`FastChainLiftOverSplit("DEV")` vs frozen on 5,000 `chr22` coords):** `4,863` lifted, `0` mismatches.
3. **`WW-SS`, `ctx64`, & `4-mer` tables:** `ww_max_abs_diff = 0.0`, `ctx64 = 0`, `phi_dyad = 0.0°`, `m4_int = 0`, `m4_half = 0`.
4. **ALL THREE `ExactOEShiftNullCacheSplit` caches (`k=3`, `k=4 int`, `k=4 half`, `B = 286`):** `M_obs` and `M_blk` max abs diff = `0` for all three.
5. **Track 1 FULL vault-path loader (`parse_track1_mutations_split("DEV", ["SBS17b"])`) + `A1` + `A2` + `A_rot(180°)` vs frozen `results/sandbox_v01_pancancer_atlas.json`:** Reproduces frozen `SBS17b` **bit-for-bit**: `n_mut_diff = 0` (`266,392`), `n_donors_diff = 0` (`283`), `A2 R_nb = 24.981` vs `24.981` (`0.0`), `amp_f0 = 0.3713` vs `0.3713` (`0.0`), `phi = 178.63°` vs `178.63°` (`0.0`), `Delta_nb CI` diff = `0.0`, `A1 R_nb` / `snr_z` / `phi` diffs = `0.0`, analytic `A_rot(180°)` diff = `0.0` (`CI [2.00181, 2.24292]`).
6. **Track 2 `hg38` (`PFV_WT` + `PFV_Naked`) + `hg19→hg38` LiftOver (`MLV_K562_WT`, `N = 31,549`) + Paired Cell-vs-Naked Contrasts:** `0` loader mismatches across all 3 arms, `r_obs` diff = `0.0`, `SHL ±3.5` excess diff vs frozen `sandbox_v03` = `0.0`, paired `A1` CI `[0.3644, 0.4176]`, paired `A2 A_rot(180°)` CI `[1.3880, 1.7065]`, swap `p = 0.001`.
7. **Track 4 LiftOver `filter_and_thin_split` (`N = 31,526`), integer-offset `A1` (`M = 5` & `M = 6`), & integer-offset `A2` (`k = 4` int cache, `0°` axis):** `0` mismatches on LiftOver filter/thin, `0` dict diffs on `M = 5` (with `len=63` spectrum) and `M = 6` integer `A1`, `r_obs` diff = `0.0`, analytic `A_rot(0°)` diff = `0.0`.
8. **Track 4 file loaders (`_load_bed_split`, `_load_cfdna_short_split` with real `bgzip`+`tabix` `.tbi`, `_load_1000g_rare_noncpg_split` on real `hg38` `chr22` CpG/non-CpG sequence):** `0` mismatches, `VAULT` `chr2` excluded cleanly (including zero leaked empty dict keys), `.bgz` and `.tbi` both hashed BEFORE read.
9. **Evaluator (`evaluate_summary_from_dicts`):** Fixed all-PASS fixture (`10/10` Tier-1, `1/1` Tier-2 `SBS7c`, `SHL ±3.5 = True`, `1000G = True`, `2/2` extra `cfDNA`) AND **14 single-criterion FAIL mutations** (every criterion `(i)–(v)` on standard & paired arms, `SHL ±3.5`, and `1000G`) all verified.

### 1.2 Steer 36 Refusal Suite Summary (`results/audit3_safeguard_tests.json`, Run Under `python -O`)
All **15/15** refusal & safeguard checks passed, proving active non-zero exit for: missing `--confirm-vault-unseal` (CLI stage, runner `--tracks`, runner `--summarize`, preflight), dirty git worktree (checked BEFORE opening any file), clean tree passing with `git_is_clean: true`, wrong `--expected-head`, script SHA256 mismatch, bigWig SHA256 mismatch (before `pyBigWig.open`), pre-existing output collision, `pilot/` code drift relative to `code_commit`, missing script in `ProvenanceLedger`, missing local `cfDNA` `.bgz` or `.tbi`, unique exclusive-create (`"x"`) log naming, and crash traceback capture inside the raw log before restoring streams.

---

## 2. Locked Staging, Coordinates, Accessions, Inherited Parameters & Seeds (`Steers 32, 35, 38`)

### 2.1 `VAULT_FINAL` Chemical Dyad Staging (`pilot/audit3_stage_vault.py`)
- **Target split:** `VAULT_FINAL` autosomes ONLY (`chr2, chr8, chr10, chr16, chr20`; `675,912,099 bp`).
- **Exact GEO bigWig accessions & SHA256s (GSE296340 interphase HeLa S3, enforced by `splits/AUDIT3_LOCK.json` before `pyBigWig.open`):**
  1. `GSM8968767_Hela-NS-chem-1_umap.bw` (`148,851,675` B, SHA256 `3c20c6e3b8bfa148ad330ccc77ef158536d877a7d13834ae2177e4521df097e3`)
  2. `GSM8968768_Hela-NS-chem-2_umap.bw` (`228,287,740` B, SHA256 `2e1f127a9c45baa79a97d6d2d55c693198e1cd70cf3bb1dbb24f77fac0ae7246`)
- **Threshold & thinning rule:** Pool whole-147bp-valid calls (`umap k50 == 1.0`, `~rmsk`, `~TRF`, `A/C/G/T` across `[p-73 : p+74]`) from both replicates across `VAULT_FINAL`, retain `score >= pooled_median(VAULT_FINAL)` (identical within-split pooled-median rule to `DEV` & `VAL_DEV`), greedy-thin descending by score (`D_min = 200 bp`), apply the pre-registered `-1 bp` symmetry shift, re-verify whole-147bp validity, and write `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`.

### 2.2 Locked `VAULT_FINAL` `cfDNA` Region Rule, Donors & Steer 35 Disclosure
- **Exact `VAULT_FINAL` coordinates (`5 × 20 Mb = 100 Mb`, euchromatic non-centromeric slices):**
  `chr2:20000000-40000000`, `chr8:20000000-40000000`, `chr10:20000000-40000000`, `chr16:10000000-30000000`, `chr20:35000000-55000000`.
- **Extraction rule (identical to `DEV` & `VAL_DEV`; local pre-downloaded & pre-hashed ONLY per Steer 36):** Local `tabix` query on downloaded `.frag.tsv.bgz` + `.tbi` (BOTH SHA256-hashed BEFORE `tabix` runs), `MAPQ >= 30`, `100 <= (end - start) <= 150 bp`, deterministic `stride = 3` per region, `5′` cleavage end (`start` on `+`, `end - 1` on `-`), `200 bp` greedy thinning + whole-147bp mask, `M = 6 bp` rank-12 `A1` with center-3mer-matched controls, 4-mer conditioned `A2` on `-1 bp` HeLa dyads.
- **Donors (all Snyder et al. 2016 `GSE71378` deep-WGS healthy plasma dsDNA, native FinaleDB `hg38`):**
  1. **Primary carried Tier-1 donor:** `cfDNA_Short_100_150_5pEnd` (`IH02`, FinaleDB `EE86275`, `2.57 GB`).
  2. **O.J.R.-Authorized Scope Extension (`[EXTENDED — O.J.R. 2026-12-04]`, confirmed to Fable Pass 10):**
     - `cfDNA_IH01_Short_100_150_5pEnd` (`IH01`, FinaleDB `EE86274`, `4.74 GB`, `https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86274/hg38/EE86274.hg38.frag.tsv.bgz`)
     - `cfDNA_BH01_Short_100_150_5pEnd` (`BH01`, FinaleDB `EE86217`, `5.31 GB`, `https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz`)
     - Evaluated on `VAULT_FINAL` against `IH02`'s frozen `0cce49b` `DEV` reference (`φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928`, `OUT = 0°`), testing per-donor independent replication across both chromosomes and individuals (retaining `"consistent with"` wording per locked F3 rule; explicitly NOT a donor-level cluster bootstrap at `D = 3`).
- **Steer 35 Full Disclosure (Aborted `DEV` Streaming Attempts for `IH01` & `BH01`, 2026-12-04):**
  - Before writing the initial `AUDIT 3` pre-registration, an uncommitted script (`pilot/audit3_pre_cfdna_dev_donors.py`, never committed, deleted at `16:39 UTC`) was launched twice on `DEV` regions via remote HTTPS `tabix` (`16:06:30–16:20:40 UTC` sequential and `16:33:15–16:39:02 UTC` 6-thread parallel).
  - **What happened & what was seen:** FinaleDB `s3.us-east-2` throttled the local WSL2 link to `~30 KB/s` per `tabix` stream. `EE86274.hg38.frag.tsv.bgz.tbi` (`4.4 MB`) downloaded at `16:11 UTC`, and a `10 kb` speed benchmark (`chr1:20000000-20010000`) at `16:19 UTC` returned a raw line count (`4,026` lines via `wc -l`, zero sequence/phase computation). A `1 kb` schema probe on `EE86217` (`16:39–16:40 UTC`) was cancelled while its `.tbi` was still downloading (`1.0 MB` partial `.tmp` deleted). **Neither `DEV` analysis run ever finished reading `chr1`, `results/audit3_pre_cfdna_dev_donors.json` was NEVER created, and ZERO `A1`, `A2`, phase, amplitude, or `R_nb` values for `IH01` or `BH01` were ever computed or seen.**
  - **Decision timestamp:** At `16:39 UTC` (with zero `IH01`/`BH01` results seen), the aborted script was removed and the `IH02` frozen `0cce49b` `DEV` reference rule was written into `audit3_vault_runner.py` (`16:39 UTC`) and `docs/AUDIT3_PREREGISTRATION.md` (`16:50 UTC`). Neither `IH01` nor `BH01` has been analyzed on `DEV` or `VAL_DEV`; the prior `"zero-shot"` label has been removed everywhere.

### 2.3 Locked Separate `1000G` Sequence-Level (`A1`-Only) Cell (`Steer 38` Typo Fixed)
- **Input VCFs (local pre-downloaded & pre-hashed BEFORE read):** 1000 Genomes NYGC 30× high-coverage phased `hg38` VCFs on **`chr16` + `chr20`** (`154.8 Mb`):
  - `1kGP_high_coverage_Illumina.chr16.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`
  - `1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`
- **Cell & parameters:** `Rare_AC2_5_nonCpG` (`PASS`/`.`, biallelic SNVs, `2 <= AC <= 5`, **CpG `C>T`/`G>A` excluded**), `200 bp` greedy thinning + whole-147bp mask, `M = 5 bp` mouse-trained Kirchhoff rank-12 `A1` vs local center-3mer-matched controls, cap `max_n_a1 = 80,000`.
- **Claim boundary:** Strictly separated from the physical `A2` dyad arms as an **`A1`-only, sequence-level periodicity claim** (`p_FWER <= 0.05 & R_nb >= 2.0 & φ̂_A1` in `IN` half-circle `180°`). Shows sequence-level `10.2 bp` IN-phase periodicity around rare non-CpG variants against matched controls; makes **no** physical dyad-positioning claim (somatic HeLa `A2` reported descriptively alongside dedicated Stipulation-S1 spectrum plot `results/fig_audit3_vault_germline_a1.png`).

### 2.4 Inherited Track 4 Parameters (`Steer 38`)
- **BED file-size stride (`_load_bed_split`, identical to `DEV` & `VAL_DEV`):** `stride = 25` if compressed file size `> 700 MB`, `12` if `> 250 MB`, else `1` (per-chromosome deterministic modular subsampling).
- **Per-chromosome raw cap (`filter_and_thin_split`, identical to `DEV` & `VAL_DEV`):** `max_raw_per_c = 800,000` unique raw positions per chromosome (seeded subsampling before LiftOver/thinning).

### 2.5 Locked RNG Seeds Table (`Steer 38` Shift-Null Offsets Fixed)
*(Shift-null permutation seed inside `run_a2_track1_split` is `A2_seed + 700` for Track 1; inside `run_a2_generic_split` is `A2_seed + 500` for Tracks 2 & 4.)*

| Component / Arm | Load / Thin Seed | `A1` Seed(s) | `A2` / Contrast Seed(s) | Shift-Null Perm Seed |
|---|---:|---|---|---|
| Shift cache `k=3` (Track 1, 5-Mb blocks) | — | — | cache init `3201` | per-arm `A2_seed + 700` |
| Shift cache `k=4` int / half (Tracks 2 & 4, 5-Mb blocks) | — | — | cache init `4050` / `4051` | per-arm `A2_seed + 500` |
| Shift cache `k=4` `chr16+chr20` (1000G desc. A2, 1-Mb blocks) | — | — | cache init `6650` | `6801 + 500 = 7301` |
| `SBS7a` / `SBS7d` / `SBS17a` / `SBS17b` / `SBS1` / `SBS7c` | deterministic | off-dyad `3100..3105`; all-VAULT `3500..3505` | `3200..3205` | `3900..3905` (`+700`) |
| `PFV_Cellular_WT_hg38` / `PFV_InVitro_NakedDNA_hg38` | `4000` / `4001` | `4100` / `4101` | `4200` / `4201`; swap `A1=4301, A2=4302, SHL3.5=4303` | `4700` / `4701` (`+500`) |
| `MLV_K562_WT` | `4002` | `4102` | `4202` | `4702` (`+500`) |
| `UV_CPD_Cellular_GSE119249` / `UV_CPD_NakedDNA_GSE119249` | `6001` / `6002` | `6101` / `6102` | `6201` / `6202`; swap `A1=6501, A2=6502` | `6701` / `6702` (`+500`) |
| `UV_CPD_GM12878_GSE98025` | `6116` | `6216` | `6316` | `6816` (`+500`) |
| `cfDNA_Short_100_150_5pEnd` (`IH02`) | `6201` | `6301` | `6401` | `6901` (`+500`) |
| `cfDNA_IH01_Short_100_150_5pEnd` (`EE86274`) `[EXTENDED]` | `6211` | `6311` | `6411` | `6911` (`+500`) |
| `cfDNA_BH01_Short_100_150_5pEnd` (`EE86217`) `[EXTENDED]` | `6221` | `6321` | `6421` | `6921` (`+500`) |
| `Germline_1000G_Rare_AC2_5_nonCpG` (`chr16+chr20`) | `6601` | `6701` | `6801` (descriptive HeLa A2) | `7301` (`+500`) |

---

## 3. Exact 15-Arm Slate (Strictly Separated Tiers), Reference Values, Failure & Reporting Rules (`Steers 32 & 38`)

- **Withdrawn / Excluded Arms (ZERO Return):** `HIV1_293T_WT`, `cfDNA_Mono_160_175_Midpoint`, bonus `HIV1_HeLa_All_Matched`, the 6 non-replicated Tier-2 somatic arms (`SBS18, SBS5, SBS4_LungNonPCAWG, SBS40, SBS12, SBS4_LiverICGC`), **F1** (`SBS2`/`SBS13` — explicitly dropped as indeterminate on `VAL_DEV`), **F2** (Track 3 TFs — null `0/3`, `0/5`), and **F3** (naked `6-4PP` recurred on `VAL_DEV`, permanently locking `"consistent with"` wording for all unpaired `A2` arms).
- **Failure & No-Rescue Rule (`Steer 38`):** Any arm failing its pre-registered criterion set on `VAULT_FINAL` is **permanently withdrawn with zero post-hoc rescue, re-parameterization, or threshold relaxation**.
- **Separate Reporting & Overall Decision Rule (`Steer 38`):** Results MUST be reported strictly in **four separate tallies** (never pooling Tier 1 and Tier 2 into a single headline fraction):
  1. **Tier 1 Confirmatory Physical `A2` Arms (`k / 10`):**
     - `k = 10/10`: full confirmation of all 10 replicated Tier-1 rotational phasing and paired causal arms across `DEV`, `VAL_DEV`, and `VAULT_FINAL`.
     - `8 <= k <= 9`: confirmation strictly of the `k` passing Tier-1 arms; the `10 - k` failing arms are permanently withdrawn and disclosed in the Release Trio.
     - `k <= 7` or BOTH paired causal arms (`PFV` and `UV_CPD`) fail: major scope contraction / reassessment before any Release Trio claims.
  2. **Tier 2 Replicated Physical `A2` & Docking Arms (`k_2a / 1` for `SBS7c`; `PASS/FAIL` for `SHL ±3.5`):** Reported individually as secondary replicated confirmations (withdrawn if failing).
  3. **Separate Sequence-Level `1000G` `A1`-Only Arm (`PASS/FAIL`):** Reported strictly as a sequence-level periodicity finding (never grouped with physical `A2` dyad claims).
  4. **O.J.R.-Authorized `+2` Healthy `cfDNA` Donors (`k_cf / 2` for `IH01`, `BH01`):** Reported strictly as per-donor independent replication (`D = 3` total healthy Snyder-2016 donors including `IH02`, `"consistent with"` wording).
- **Locked `A_rot` Axis & Criteria `(i)–(v)`:** Identical to `AUDIT 2` (`0°` OUT / `180°` IN; criteria `(iii)` & `(v)` referenced strictly to the frozen `0cce49b` `DEV` table below). Paired arms (`PFV`, `UV_CPD`) MUST report naked `A2` `p_FWER`, `R_nb`, `amp_f0`, and `φ` explicitly alongside cellular values; the confirmatory claim is **"cellular far exceeds naked"** (`p_swap <= 0.05 & p_cell_shift <= 0.05`, `A_rot_diff_lo95 > 0`, `A1_amp_diff_lo95 > 0`, naked `A1` fails joint gate).

### 3.1 Tier 1 Confirmatory Physical `A2` Arms (10 Arms)
| # | Track | Arm | Locked `A_rot` Axis | Frozen `DEV` `φ̂_DEV` | Frozen `DEV` `amp_f0_DEV` | Desc. `VAL_DEV` `φ̂` / `amp_f0` | Claim Wording Bound |
|---:|:---:|---|:---:|---:|---:|---|---|
| 1 | 1 | `SBS7a` | `0°` (`OUT`) | `-1.13°` | `0.1676` | `+1.03°` / `0.1554` | Consistent w/ nucleosome UV/repair |
| 2 | 1 | `SBS7d` | `0°` (`OUT`) | `+1.18°` | `0.2114` | `-0.94°` / `0.2058` | Consistent w/ nucleosome UV/repair |
| 3 | 1 | `SBS17a` | `180°` (`IN`) | `-175.68°` | `0.3592` | `+177.55°` / `0.3330` | Consistent w/ nucleosome oxidation |
| 4 | 1 | `SBS17b` | `180°` (`IN`) | `+178.63°` | `0.3713` | `+179.15°` / `0.3472` | Consistent w/ nucleosome oxidation |
| 5 | 1 | `SBS1` | `0°` (`OUT`) | `+10.59°` | `0.0770` | `-2.00°` / `0.0669` | Consistent w/ nucleosome deamination |
| 6 | 2 | `PFV_Cellular_WT_vs_NakedDNA` *(Paired)* | `180°` (`IN`) | `-176.54°` | `0.2782` | `+174.79°` / `0.2313` | Paired causal: cellular far exceeds naked |
| 7 | 2 | `MLV_K562_WT` | `180°` (`IN`) | `+175.64°` | `0.2536` | `+179.54°` / `0.2593` | Consistent w/ nucleosome integration |
| 8 | 4 | `UV_CPD_Cellular_vs_NakedDNA_GSE119249` *(Paired)* | `0°` (`OUT`) | `-2.15°` | `0.0755` | `+0.26°` / `0.0676` | Paired causal: cellular far exceeds naked |
| 9 | 4 | `UV_CPD_GM12878_GSE98025` | `0°` (`OUT`) | `-5.56°` | `0.0505` | `-6.78°` / `0.0491` | Consistent w/ nucleosome UV damage |
| 10 | 4 | `cfDNA_Short_100_150_5pEnd` (`IH02`) | `0°` (`OUT`) | `+5.36°` | `0.0928` | `-7.89°` / `0.0888` | Consistent w/ nucleosome cleavage (`IH02`) |

### 3.2 Tier 2 Replicated Secondary Physical `A2` / Docking Arms (2 Arms)
| # | Track | Arm | Pass Rule | Frozen `DEV` Ref | Desc. `VAL_DEV` |
|---:|:---:|---|---|---|---|
| 11 | 1 | `SBS7c` | Full 5 criteria `(i)–(v)` (`0°` OUT) | `φ = +7.46°`, `amp = 0.0921` | `φ = -7.02°`, `amp = 0.0910` |
| 12 | 2 | `SHL35_Docking_PFV_WT_vs_Naked` | `boot95_ci[0] > 0.0` | `+2.673 [+2.351, +2.973]` | `+2.094 [+1.749, +2.425]` |

### 3.3 Separate Sequence-Level (`A1`-Only) Arm (1 Arm — NOT Grouped With `A2` Arms)
| # | Track | Arm | Chroms / Rule | Frozen `DEV` (`chr19+22`) | Desc. `VAL_DEV` (`chr18+21`) | Pass Rule |
|---:|:---:|---|---|---|---|---|
| 13 | 4 | `1000G_Rare_AC2_5_nonCpG_A1_M5` | `chr16+chr20`, `M=5` rank-12, cap `80k` | `z=4.88, R_nb=9.64, p=0.001, φ=-166.3°` | `z=3.43, R_nb=3.47, p=0.001, φ=+177.3°` | `p_FWER <= 0.05 & R_nb >= 2.0 & IN (180°)` |

### 3.4 O.J.R.-Authorized Additional Healthy `cfDNA` Donors (`+2` Arms — `[EXTENDED — O.J.R. 2026-12-04]`)
| # | Track | Arm (FinaleDB Entry) | Locked `A_rot` Axis | Reference (`IH02` Frozen `0cce49b` `DEV`) | Pass Rule & Wording Bound |
|---:|:---:|---|:---:|---|---|
| 14 | 4 | `cfDNA_IH01_Short_100_150_5pEnd` (`EE86274`) | `0°` (`OUT`) | `φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928` | Full 5 criteria `(i)–(v)`; per-donor replication, *"consistent with"* |
| 15 | 4 | `cfDNA_BH01_Short_100_150_5pEnd` (`EE86217`) | `0°` (`OUT`) | `φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928` | Full 5 criteria `(i)–(v)`; per-donor replication, *"consistent with"* |

---

## 4. Machine Execution Plan, Download-and-Hash Procedure & Airtight Provenance (`Steers 31, 36, 38`)

1. **Machine Split Plan (Every Invocation Runs on a 100% Clean Git Checkout):**
   - **`aws_ec2` (fresh spot instance, clean clone of locked `PREREG_COMMIT`, `python3-dev` + `pyBigWig` + `tabix`):**
     - **Step 1 (Download & Verify Local Inputs Before Any Vault Run):** Sync shared references (`hg38.fa.gz`, `hg38_k50.umap.bed.gz`, `hg38_rmsk.txt.gz`, `hg38_simpleRepeat.txt.gz`, `hg19ToHg38.over.chain.gz`, `mm9_dev.fa.gz`, mouse DEV dyads/ctrls), GSE296340 bigWigs (`GSM8968767`, `GSM8968768`), Track 4 UV BEDs (`GSE119249` cell/naked, `GSM2585717`), and `EE86275` (`IH02`) `.bgz`+`.tbi`. Download `EE86274` (`IH01`) `.bgz`+`.tbi`, `EE86217` (`BH01`) `.bgz`+`.tbi` (from public FinaleDB HTTPS URLs above), and 1000G NYGC 30× phased `chr16` + `chr20` VCFs (+ `.tbi` if present) locally to `data/tracks/track4/` via `curl -fSL`. Verify decompressed SHA256s of `hg38_rmsk.txt.gz` (`c7935a24...`) and `hg38_simpleRepeat.txt.gz` (`33cfc4d5...`) match local WSL2 bit-for-bit!
     - **Step 2 (Staging — Clean Tree at `PREREG_COMMIT`):** Run `python3 -O -u pilot/audit3_stage_vault.py --confirm-vault-unseal --expected-head <PREREG_COMMIT> --machine aws_ec2` ONCE → verifies both bigWig SHA256s against `splits/AUDIT3_LOCK.json` before `pyBigWig.open`, writes staged `VAULT_FINAL` dyads (`data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`), `results/audit3_vault_dyads_qc.json`, and unique exclusive raw log. Archive `audit3_vault_dyads_qc.json` & raw staging log off `aws_ec2` to local staging buffer and reset `results/` on `aws_ec2` to a clean tree (keeping gitignored `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`).
     - **Step 3 (Track 4 — Clean Tree at `PREREG_COMMIT`):** Run `python3 -O -u pilot/audit3_vault_runner.py --confirm-vault-unseal --expected-head <PREREG_COMMIT> --tracks 4 --machine aws_ec2` ONCE → hashes ALL Track 4 inputs (UV BEDs, all 3 local `cfDNA` `.bgz` + `.tbi` files, `chr16` + `chr20` VCFs, mouse DEV inputs, decompressed masks) BEFORE reading, writes `results/audit3_vault_track4.json` + unique exclusive raw log & manifest.
   - **`local` (WSL2 workstation, clean checkout at `PREREG_COMMIT`, with exact SHA256-verified staged `VAULT_FINAL` dyads copied into gitignored `data/staged/`):**
     - **Step 4 (Tracks 1 & 2 — Clean Tree at `PREREG_COMMIT`):** Run `python -O -u pilot/audit3_vault_runner.py --confirm-vault-unseal --expected-head <PREREG_COMMIT> --tracks 1,2 --machine local` ONCE → hashes ALL Track 1 & 2 inputs (PCAWG, nonPCAWG, signature tables, `hg19`/`hg38`, masks + decompressed masks, PFV/MLV BEDs) BEFORE reading, writes `results/audit3_vault_track1.json`, `results/audit3_vault_track2.json`, and unique exclusive raw log & manifest.
     - **Step 5 (Commit Raw Unedited Track Outputs — ZERO `pilot/` Edits):** Copy `audit3_vault_dyads_qc.json`, `audit3_vault_track4.json`, and all raw logs & manifests from `aws_ec2` into `results/` unmodified, and commit all raw `AUDIT 3` staging + Track 1, 2, 4 outputs as `AUDIT3_TRACKS_COMMIT` (preserving `git diff f0fc719..HEAD -- pilot/` == EMPTY).
     - **Step 6 (Evaluator + Separate Stipulation-S1 Figures — Clean Tree at `AUDIT3_TRACKS_COMMIT`):** Run `python -O -u pilot/audit3_vault_runner.py --confirm-vault-unseal --expected-head <AUDIT3_TRACKS_COMMIT> --summarize --machine local` ONCE → writes `results/audit3_vault_summary.json` + unique exclusive raw log; then run separate `python -O -u pilot/audit3_plot_figures.py` → generates all three Stipulation-S1 plots (`fig_audit3_vault_replication.png`, `fig_audit3_vault_curves.png`, `fig_audit3_vault_germline_a1.png`) for O.J.R. inspection, and commit for Claude Fable `AUDIT 3` verification.
