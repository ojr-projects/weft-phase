# `AUDIT 2` (`VAL_DEV`) Confirmatory Pre-Registration — `WEFT-Phase` (Steer 28 Amended)

> **Governance Lock (Steer 28 `[BLOCKING]` — Amended Per Pass 8 `(a)–(h)`):** Committed **strictly BEFORE any `VAL_DEV` chromosome read, download, or dyad-table staging**, with **`git diff 0cce49b..<this commit> -- pilot results` verified EMPTY**.
> **Authorization Gate:** Authorized by **O.J.R.** on 2026-12-04 after Claude Fable Pass 8 (`docs/audit/AUDIT_LOG.md` lines 741–902) conditionally cleared `0cce49b` for `AUDIT 2` pending this document-only amendment.
> **Single-Run Rule:** Every arm listed below is executed **exactly ONCE** on `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`; `728,422,829 bp`, exact ratio `0.4953 × DEV`) by a dedicated read-only `VAL_DEV` runner calling the frozen `0cce49b` functions, with **zero re-tuning, zero threshold changes, zero control-scheme edits, and zero post-hoc arm promotion**.
> **Vault Seal:** `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) remains physically sealed and untouched throughout `AUDIT 2`.

---

## 1. Frozen Code, Exact Runner Choices (`Steer 28e, h`) & Post-Steer-21–23 Statistic Specification

- **Frozen Code Commit Hash (`DEV` Verified Baseline):** `0cce49b` (`0cce49bb8092f860fb1d359a16c46ffc4e81367d`). Zero files under `pilot/` (existing frozen scripts) or `results/` (`DEV` outputs) are modified between `0cce49b` and `AUDIT 2`.
- **Shared Core & Track Scripts Frozen (`0cce49b`):**
  - `pilot/sandbox_phase_mc.py` (`ExactOEShiftNullCache`, `filter_dyads_whole_window`, `circular_phase_ci_deg`, `compare_paired_cell_vs_naked_a1`, `compare_paired_cell_vs_naked_a2`, derived `DPSS0_COS_NORM_146 = 5.729740` and `DPSS0_COS_NORM_147 = 5.748470`).
  - `pilot/cp1_g1a_claimA_somatic.py` (`run_a2_overlay` using `ExactOEShiftNullCache`).
  - `pilot/sandbox_v01_pancancer_atlas.py`, `pilot/sandbox_v03_retroviral_causal.py`, `pilot/sandbox_v04_pioneer_tfs.py`, `pilot/sandbox_v05_damage_dsb_cfdna_germline.py`, `pilot/sandbox_v05c_germline_1kgp.py`.
- **Null Implementations Across Tracks (`Steer 28d`):**
  - `cp1_g1a`, `v0.1`, `v0.3`, `v0.5`, and `v0.5c` use the **expectation-normalised displacement null** (`ExactOEShiftNullCache`: `5 Mb` super-blocks in `cp1_g1a/v0.1/v0.3/v0.5`, `1 Mb` super-blocks in `v0.5c`; `K = 16` shifts in `±[250, 500] bp`, passing every permuted count vector through shifted-dyad `k`-mer expectation `E_perm[r]`).
  - `v0.4` (`Track 3`) does **not** use `ExactOEShiftNullCache`; it uses its own variance-stabilized 10-kb macro-block `Bound ↔ Unbound` label-swap permutation passing every permuted `Pb / Pu` through the identical ratio normalization.
  - `v0.6` (not part of `AUDIT 2`) uses its own 200-shift `O_perm / E_perm_k` null at `k = 3, 5, 7`.
- **Locked `VAL_DEV` Runner & Staging Choices (`Steer 28e`):**
  1. **Target `VAL_DEV` Chromosomes:** Strictly `{"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"}` (`728,422,829 bp`). Every parser and loop guards with `if is_vault_final("human", c) or c not in VAL_DEV_SETS["human"]: continue` as its first statement.
  2. **`VAL_DEV` Human Chemical Dyads Staging:** `data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` is staged directly from the exact same `GSE296340` interphase bigWig (`GSM8968597` / `cp0_g03_dyads_and_acf.py` peak-calling path), with the identical **`-1 bp` coordinate symmetry correction**, identical **whole-147bp validity mask** (`umap k50 == 1.0`, `~rmsk`, `~TRF`), and identical **`D_min = 200 bp` spacing** as `DEV`. Dyad `0°/180°` WW-SS symmetry and SHA256 hash are logged in `results/audit2_valdev_input_manifest.json`.
  3. **Universal Mouse Template (Zero Human Map in `A1`):** Kirchhoff rank-12 templates (`M = 5, 6, 12, 15 bp`) are fitted **strictly on Mouse `DEV`** (`mm9_dev.fa.gz` + `mouse_gse82127_chem_dev_matched_dyads/ctrls`), never on `VAL_DEV` or human data.
  4. **Track 4 `cfDNA` (`EE86275.hg38.frag.tsv.bgz`):** Queried via `tabix` strictly on the six `VAL_DEV` chromosomes (`chr4, chr6, chr12, chr14, chr18, chr21`), using the identical `100–150 bp` 5′-end and `160–175 bp` center-3mer-matched midpoint rules as `v0.5`.
  5. **Track 4 `1000G` Germline (Tier-2 Arm #8 ONLY):** Uses the two `VAL_DEV` NYGC 30× phased VCFs matching `DEV`'s 2-chromosome (`chr19+chr22`) scope: `1kGP_high_coverage_Illumina.chr18.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` and `1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` (`127.1 Mb`), evaluating ONLY the single pre-registered cell (`Rare_AC2_5_nonCpG`, rank-12 `A1 M5`, frozen cap `max_n_a1 = 80,000`).
  6. **Off-Machine Provenance & Seal Verification (`Steer 28h`):** For any arm run off the local workstation (AWS EC2), we commit **`results/audit2_valdev_input_manifest.json`** (listing every input file, byte size, SHA256 hash, and chromosome audit confirming zero `VAULT_FINAL` chromosomes read) AND **`results/audit2_valdev_run_log.txt`** (complete stdout/stderr run log with timestamps and commit hash).
- **Whole-147bp Validity & Scope:** Unique, non-repeat, non-TRF `hg38` DNA (`~56.2%` of `DEV` autosome bases removed by base mask; `69.2%` removed by whole-147bp mask).
- **Real-Genome Null Calibration (`DEV`):** `sandbox_v07_null_and_power_audit.json` (`200` disjoint replicates of `454–694` `A1` / `240` `A2` events: `A1` joint `0.010–0.035`, `A2` `0.035`) plus Claude Fable's independent high-`N` pooled check (`docs/audit/pass8_null_pooled_check.py`, `N = 104,079–416,317` `A1` pairs / `35,774–144,189` `A2` events: max `A1 z = 1.19`, smallest `p = 0.16`; pooled `A2 p = 0.95`, amp `0.0006–0.0008`).

---

## 2. Binding Pass Rule for Confirmatory Arms (Single Run, Zero Re-Tuning)

Every confirmatory Tier-1 arm (and any Tier-2 arm tested for replication) MUST clear **ALL FOUR** numeric criteria plus the amplitude consistency check on `VAL_DEV` in a single pre-registered run:
1. **(i) Corrected Null Significance:** `A2` expectation-normalised displacement shift `p_FWER <= 0.05` (or paired cellular-vs-naked swap `p_FWER <= 0.05` for paired contrast arms).
2. **(ii) Narrowband Specificity:** `R_nb >= 2.0` AND cluster-bootstrap 95% lower bound of `Δ_nb > 0`.
3. **(iii) Phase Sign & Agreement (`Steer 28f`):** `VAL_DEV` `A2` phase sign (`0°` OUT vs. `180°` IN) matches the pre-registered `DEV` sign, `|φ̂_VAL_DEV - φ̂_DEV| <= 30°`, AND `A1 ↔ A2` sign matches. **Plainly stated:** the `A1` joint gate (`p_FWER ≤ 0.05 & R_nb ≥ 2.0`) is **reported for every arm, not required for criterion (iii)** (noting that on `DEV` all 5 HIV arms fail the `A1` joint gate at `M = 12` bp while passing at `M = 15` bp).
4. **(iv) Directed Rotational Projection:** Cluster-bootstrap 95% lower bound of `A_rot > 0` (in raw `S1` units; `amp_f0` is normalized by `DPSS0_COS_NORM`) in the pre-registered `DEV` direction; for paired cellular-vs-naked arms, 95% lower bound of `A_rot_cell - A_rot_naked > 0` and `A1` `amp_cell - amp_naked > 0`, with naked `A1` non-significant under the joint gate.
5. **(v) Amplitude Consistency (Fable Pass 7 Proposal, Adopted):** `VAL_DEV` relative cosine amplitude `amp_f0` lies within a **factor of 2** of `DEV` `amp_f0` (`0.5 × amp_DEV <= amp_VAL_DEV <= 2.0 × amp_DEV`).

*Important Power Caveat (`Steer 28a`):* Expected `VAL_DEV` sample sizes scale by `VAL_DEV / DEV = 728,422,829 / 1,470,666,594 = 0.4953`. The `v0.7` `A2` power grid (`results/sandbox_v07_null_and_power_audit.json`) is a **synthetic multinomial upper bound** on a smooth baseline that **omits both the `Δ_nb` cluster-bootstrap lower-bound criterion and the factor-of-2 amplitude rule** (and lacks broadband sideband power present in real profiles such as `HIV1_293T_WT`), while the `v0.7` `A1` power grid is an **analytic Gaussian simulation**. Each arm's actual `DEV` `R_nb` and `Δ_nb` bootstrap lower bound are therefore tabulated alongside its upper-bound power below so criterion `(ii)` risk is completely transparent.

---

## 3. Tier 1 — Confirmatory Arms (12 Arms; Failure Withdraws Claim for That Arm)

*(Exact Pass 7 list, `docs/audit/AUDIT_LOG.md` lines 688–706; `SBS7a+7b` excluded because non-independent of `SBS7a`; `cfDNA` explicitly restricted to across-chromosome replication within 1 healthy individual `IH02`.)*

| # | Track | Arm | Expected Sign | `DEV` A2 `N` | `DEV` `amp_f0` / Contrast (`A_rot` raw) | `DEV` `R_nb` (`Δ_nb` lo95) | `E[VAL_DEV A2 N]` | Power / Criterion `(ii)` Risk Assessment (`Steer 28a`) |
|---:|:---:|---|:---:|---:|---|---|---:|---|
| 1 | 1 | `SBS7a` | `0°` (OUT) | `869,345` | `amp_f0 = 0.168` (`A_rot = +0.962`) | `39.3` (`+1.1083`) | `~430,600` | High (`>99%` synth UB; huge `R_nb` & `Δ_nb` margin) |
| 2 | 1 | `SBS7d` | `0°` (OUT) | `13,265` | `amp_f0 = 0.211` (`A_rot = +1.215`) | `28.2` (`+1.1548`) | `~6,570` | High (`>99%` synth UB; large `R_nb` & `Δ_nb` margin) |
| 3 | 1 | `SBS17a` | `180°` (IN) | `24,951` | `amp_f0 = 0.359` (`A_rot = +2.061`) | `34.5` (`+3.5211`) | `~12,360` | High (`>99%` synth UB; large `R_nb` & `Δ_nb` margin) |
| 4 | 1 | `SBS17b` | `180°` (IN) | `73,342` | `amp_f0 = 0.371` (`A_rot = +2.134`) | `25.0` (`+3.8402`) | `~36,330` | High (`>99%` synth UB; large `R_nb` & `Δ_nb` margin) |
| 5 | 1 | `SBS1` | `0°` (OUT) | `85,418` | `amp_f0 = 0.077` (`A_rot = +0.430`) | `12.0` (`+0.1706`) | `~42,310` | High (`>99%` synth UB; clear `R_nb` & `Δ_nb` margin) |
| 6 | 2 | `PFV_Cellular_WT` vs. `PFV_NakedDNA` | `180°` Cell; Naked null | `12,126` / `204,213` | `A1 diff=+0.391`; `A2 amp_f0=0.278 vs 0.009`; `A_rot diff=+1.545` | `6.0` (`+1.7153`) vs `0.2` (`-0.0280`) | `~6,006` / `~101,150` | High (`>99%` synth UB; strong `Δ_nb` margin) |
| 7 | 2 | `MLV_K562_WT` *(cross-cell)* | `180°` (IN) | `13,405` | `amp_f0 = 0.254` (`A_rot = +1.449`) | `45.2` (`+1.6058`) | `~6,640` | High (`>99%` synth UB; huge `R_nb` & `Δ_nb` margin) |
| 8 | 2 | `HIV1_293T_WT` *(cross-cell)* | `180°` (IN) | `41,012` | `amp_f0 = 0.152` (`A_rot = +0.850`) | **`2.63`** (`+0.3172`) | `~20,310` | **Moderate / At risk on `(ii)`:** `DEV R_nb = 2.63` vs. threshold `2.0` (broadband sideband shape; synth UB `>99%` overstates real power — may fail `(ii)` at half `N`, which withdraws claim) |
| 9 | 4 | `UV_CPD_Cellular` vs. `NakedDNA` (`GSE119249`) | `0°` Cell; Naked `A1` null | `480,287` / `455,508` | `A1 diff=+0.122`; `A2 amp_f0=0.0755 vs 0.0086`; `A_rot diff=+0.480` | `112.9` (`+0.1799`) vs `2.4` (`-0.0017`) | `~237,900` / `~225,600` | High (`>99%` synth UB; huge `R_nb` & `Δ_nb` margin) |
| 10 | 4 | `UV_CPD_GM12878` (`GSE98025`) | `0°` (OUT) | `199,770` | `amp_f0 = 0.051` (`A_rot = +0.285`) | `18.9` (`+0.0574`) | `~98,950` | High (`>99%` synth UB; large `R_nb` & `Δ_nb` margin) |
| 11 | 4 | `cfDNA_Short_100_150_5pEnd` *(1 donor `IH02`)* | `0°` (OUT) | `105,232` | `amp_f0 = 0.093` (`A_rot = +0.529`) | `16.8` (`+0.2981`) | `~52,120` | High (`>99%` synth UB; large `R_nb` & `Δ_nb` margin) |
| 12 | 4 | `cfDNA_Mono_160_175_Midpoint` *(1 donor `IH02`, center-matched)* | `180°` (IN) | `84,507` | `amp_f0 = 0.038` (`A_rot = +0.215`) | `9.8` (`+0.0164`) | `~41,860` | High-to-moderate (`~90–95%` synth UB; modest `Δ_nb` lo `+0.0164`) |

*(Arms 7, 8, 10, 11, 12 lack paired naked-DNA controls and are framed strictly as **"consistent with"** nucleosome geometry; `cfDNA` Arms 11–12 test cross-chromosome consistency within 1 individual `IH02`.)*

---

## 4. Tier 2 — Registered Lower-Power / Secondary Arms (9 Arms; Report Either Way, No Upgrade Unless All 4 Criteria Pass)

*(Exact Pass 7 list, lines 708–713. On `DEV`, `9/19` Track 1 arms pass all 4 criteria; `SBS4_LungNonPCAWG`, `SBS40`, `SBS12`, and `SBS4_LiverICGC` fail `(ii)` because donor-bootstrap `Δ_nb` lower 95% CI `≤ 0`.)*

| # | Track | Arm | Expected Sign | `DEV` Metric (`N`, `amp_f0` / Contrast) | `DEV` `R_nb` (`Δ_nb` lo95) | `E[VAL_DEV N]` | Power / Risk Assessment (`Steer 28a, c`) |
|---:|:---:|---|:---:|---|---|---:|---|
| 1 | 1 | `SBS7c` | `0°` (OUT) | `A2 N = 21,758`, `amp_f0 = 0.092`, `p < 0.001` | `8.1` (`+0.1290`) | `~10,780` | High-moderate (`~95%` synth UB) |
| 2 | 1 | `SBS18` | `180°` (IN) | `A2 N = 16,550`, `amp_f0 = 0.081`, `p < 0.001` | `3.6` (`+0.0043`) | `~8,200` | Moderate / marginal `(ii)` (`Δ_nb` lo `+0.0043`; synth UB `~85%`) |
| 3 | 1 | `SBS5` | `180°` (IN) | `A2 N = 308,779`, `amp_f0 = 0.019`, `p < 0.001` | `5.2` (`+0.0037`) | `~152,900` | Moderate / marginal `(ii)` (`Δ_nb` lo `+0.0037`; synth UB `~90%`) |
| 4 | 1 | `SBS4_LungNonPCAWG` | `0°` (OUT) | `A2 N = 36,694`, `amp_f0 = 0.042`, `p < 0.001` | `4.3` (`-0.0082`, fails `(ii)`) | `~18,170` | Underpowered on `(ii)` (synth UB `~70%`) |
| 5 | 1 | `SBS40` | `180°` (IN) | `A2 N = 112,333`, `amp_f0 = 0.022`, `p < 0.001` | `2.1` (`-0.0081`, fails `(ii)`) | `~55,640` | Underpowered on `(ii)` (synth UB `~55–65%`) |
| 6 | 1 | `SBS12` | `180°` (IN) | `A2 N = 4,156`, `amp_f0 = 0.099`, `p = 0.002` | `7.3` (`-0.0633`, fails `(ii)`) | `~2,060` | Underpowered (synth UB `~45%`) |
| 7 | 1 | `SBS4_LiverICGC` | `0°` (OUT) | `A2 N = 2,927`, `amp_f0 = 0.103`, `p = 0.008` | `3.1` (`-0.1878`, fails `(ii)`) | `~1,450` | Underpowered (synth UB `~35%`) |
| 8 | 4 | `1000G Rare AC=2–5 non-CpG` *(1 cell ONLY: rank-12 `A1 M5`, `chr18+chr21` VCFs, cap `max_n_a1=80,000`)* | `180°` (IN) | `DEV chr19+22 A1 N = 73,002`, `z = 4.9`, `p < 0.001`, `p_Bonf = 0.016` | `A1 R_nb = 9.6` (`A2` `1.74` NS) | `<= 80,000` (hard cap in `v0.5c`!) | **Conditional (`Steer 28c`):** `~85–90%` ONLY if true effect equals the `DEV` estimate of the best of 16 cells (winner's-curse attenuation likely; pass = `p_FWER ≤ 0.05 & R_nb ≥ 2.0 & 180°`) |
| 9 | 2 | `SHL ±3.5 Docking Contrast` (`PFV Cellular WT` vs. `PFV Naked`) | `excess_diff > 0` | `DEV excess_diff = +2.673`, `95% CI [2.351, 2.973]` | bootstrap sign prop `p < 0.001` *(window inspected on `DEV`)* | `~6,006` / `~101,150` | High (`SE` scales `~1.4×` → `z ~ 11`; pass = 95% CI lo `> 0`) |

*(Bonus descriptive check on `VAL_DEV`, non-gating — `Steer 28g`: `HIV1_HeLa_All_Matched`, which pools 2 untreated + 6 knockdown HeLa libraries [`SON`, `SRRM2`, double; `DEV A2 N = 864`, `amp_f0 = 0.206`, phase `-138°`, `Δ_nb` lo `-0.130`, `E[VAL_DEV N] ≈ 428`], will be reported descriptively alongside Tier 2 without claim promotion.)*

---

## 5. Pre-Registered Falsification Tests (3 Tests — Binding Interpretation Rules)

*(Exact Pass 7 list, lines 714–717; Track 3 corrected per `Steer 28b`):*

| # | Track | Falsification Arm(s) | `DEV` Observation | `E[VAL_DEV A2 N]` | Binding `VAL_DEV` Decision Rule |
|---:|:---:|---|---|---:|---|
| F1 | 1 | `SBS2` & `SBS13` (APOBEC) | Anti-phase `A_rot` (`-0.124`, `-0.107`; `A1` `p = 0.14/0.33` near `0°`, `A2` near `180°`) | `~19,060` / `~19,730` | If anti-phase `A_rot` (`95% CI < 0` in `A1` direction, or `A2 p <= 0.05` at `180°` opposite `A1`) recurs on `VAL_DEV`, report explicitly as a falsification of universal `A1` sign prediction for APOBEC/replication-fork mutagens. |
| F2 | 3 | `NRF1`, `MAX`, `SPI1` *(plus `SOX2`, `FOXA1` tracked)* | **3 of 20 TFs** pass `A2 B/U` on `DEV` (`SPI1 R=2.10, MAX R=2.26, NRF1 R=2.91`; **`SOX2 R=1.961` FAILS `< 2.0`**; pioneer split `1/13` vs `2/6`). `v0.4` `MDE_80` is analytic, p-criterion only. | `~1,880` / `~12,060` / `~15,120` | **Power note (`Steer 28b`):** Each TF has only `~25%` chance of clearing the joint gate on `VAL_DEV` even if its `DEV` effect is fully real; therefore **non-replication does NOT establish a negative boundary**. If any of `NRF1`, `MAX`, `SPI1` passes the joint `A2 B/U` gate (`R_nb >= 2.0, p_FWER <= 0.05`) at the same phase (`|Δφ| <= 30°`), report it as a replicated TF phasing hit. |
| F3 | 4 | `UV_64PP_NakedDNA` (`GSE98025`) & `UV_CPD_NakedDNA` (`GSE119249`) | `A2` hits on naked DNA (`6-4PP amp_f0 = 0.048, R_nb = 14.5, p < 0.001`; `CPD amp_f0 = 0.009, R_nb = 2.4, p = 0.019`) | `~219,700` / `~225,600` | If naked-DNA `A2` hits (`p <= 0.05, R_nb >= 2`) recur on `VAL_DEV`, permanently lock the wording rule that **`A2` without a paired naked-DNA control is strictly "consistent with" — never standalone proof of — nucleosome mechanics**. |

---

## 6. Explicitly Excluded From `VAL_DEV` as Claims (Withdrawn or Non-Confirmatory)

Per Claude Fable Pass 7 line 719, the following are **NOT** carried into `AUDIT 2` as confirmatory claims:
- **"Opposite-phase germline"** and **CpG germline arms** (`Rare_AC2_5_CpG`, `Common_AF5pct_CpG` fail 16-cell Bonferroni on `DEV`).
- **`TOP2` CC-seq** (`R_nb = 0.3`, anti-phase) and **mouse `SPO11`** (`A1 R_nb = 0.46`, `A2 R_nb = 1.2`, anti-phase).
- **`24 h` UV repair damping** (1 sample per time point; no replicates).
- **`6-4PP` Cell/Naked `23.2` ratio** (withdrawn: cellular `6-4PP` fails `A2` at `R_nb = 0.2, p = 0.052`, while naked `6-4PP` has larger amplitude `0.048`).
- **`v0.2` "Exact Bayes ceiling"** (reworded to model-predicted AUROC for a fixed-template Gaussian detector; Claim B remains killed).
- **Any 1st-order Markov-LLR single-window claim.**
