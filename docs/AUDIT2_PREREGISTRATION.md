# `AUDIT 2` (`VAL_DEV`) Confirmatory Pre-Registration — `WEFT-Phase`

> **Governance Lock (Steer 28 `[BLOCKING]`):** Committed **strictly BEFORE any `VAL_DEV` chromosome read, download, or dyad-table staging**.
> **Authorization Gate:** Staging `VAL_DEV` dyad tables (`human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz`, etc.) is itself a `VAL_DEV` read and **MUST NOT begin** until (1) Claude Fable verifies Pass 8 (Steers 21–29) and (2) **O.J.R. explicitly authorizes opening `VAL_DEV`**.
> **Single-Run Rule:** Every arm listed below is executed **exactly ONCE** on `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`; `728,422,829 bp`, exact ratio `0.4953 × DEV`) using the frozen code commit below, with **zero re-tuning, zero threshold changes, zero control-scheme edits, and zero post-hoc arm promotion**.
> **Vault Seal:** `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) remains physically sealed and untouched throughout `AUDIT 2`.

---

## 1. Frozen Code & Post-Steer-21–23 Statistic Specification

- **Frozen Code Commit Hash (`DEV` Verified Baseline):** `0cce49b` (`0cce49bb8092f860fb1d359a16c46ffc4e81367d`) *(locked in the immediately preceding code/results commit; zero code edits permitted between Pass 8 verification and `VAL_DEV` execution except adding the read-only `VAL_DEV` runner that calls these exact frozen functions).*
- **Shared Core & Track Scripts Frozen:**
  - `pilot/sandbox_phase_mc.py` (`ExactOEShiftNullCache`, `filter_dyads_whole_window`, `circular_phase_ci_deg`, `compare_paired_cell_vs_naked_a1`, `compare_paired_cell_vs_naked_a2`, derived `DPSS0_COS_NORM_146 = 5.729740` and `DPSS0_COS_NORM_147 = 5.748470`)
  - `pilot/cp1_g1a_claimA_somatic.py` (`run_a2_overlay` with exact `O_perm / E_perm` shift null)
  - `pilot/sandbox_v01_pancancer_atlas.py` (Track 1 `A1` with mask-matched local controls + both all-DEV 100% map-free & disjoint off-dyad `A1`, exact `O_perm / E_perm` `A2`)
  - `pilot/sandbox_v03_retroviral_causal.py` (Track 2 exact `O_perm / E_perm` `A2`, direct `PFV WT vs. Naked` macro-block swap & bootstrap, formal `SHL ±3.5` excess metric & bootstrap CI)
  - `pilot/sandbox_v04_pioneer_tfs.py` (Track 3 `Bound/Unbound` macro-block swap, empirical `MDE_80`, `PFV_Cellular_WT_PosCtrl`)
  - `pilot/sandbox_v05_damage_dsb_cfdna_germline.py` & `pilot/sandbox_v05c_germline_1kgp.py` (Track 4 exact `O_perm / E_perm` `A2`, direct `UV_CPD` & `UV_64PP` cellular-vs-naked swap & bootstrap, center-3mer-matched `cfDNA` midpoints, 16-cell Bonferroni germline evaluation)
- **Universal Mouse Template (Zero Human Map in `A1`):** Kirchhoff rank-12 template fitted **strictly on Mouse `DEV`** (`GSE82127` chemical dyads, never re-fitted on `VAL_DEV`) at the track's frozen central mask radius (`M = 5` bp for Track 1 & germline; `M = 6` bp for Track 4 UV & cfDNA; `M = 12` bp for Track 2 integrases; `M = 15` bp for Track 3 TFs).
- **Whole-147bp Validity & Coordinate Scope:** All results apply strictly to unique, non-repeat, non-TRF `hg38` DNA (`umap k50 == 1.0`, `~rmsk`, `~TRF`; ~`56.2%` of `DEV` autosome bases removed by base mask and `69.2%` removed by whole-147bp mask). Both events/controls AND `GSE296340` (`-1 bp` symmetry-corrected) dyads are filtered by the exact same whole-147bp mask (`Steer 22b`).
- **A1 Statistic Version (Post-Steers 21 & 23):**
  - Event-minus-control paired differences on mask-matched local controls (`±500 bp, ≥200 bp` away; unused local `TTAA` for `piggyBat`; `±2.5 kb, ≥500 bp` score-matched for Track 3).
  - Cluster-preserving permutation null (`1,000` donor sign-flips in Track 1; `1,000` 10-kb macro-block flips/swaps in Tracks 2–4).
  - **Joint A1 Gate:** `p_FWER <= 0.05 AND R_nb >= 2.0` (with single-frequency `p_f0`, `snr_z_f0`, `φ̂_A1`, and 1,000-resample circular bootstrap 95% CI reported at the same frequency `f0 = 1/10.3 bp⁻¹`).
  - Real-genome `DEV` pseudo-event calibration (`results/sandbox_v07_null_and_power_audit.json`, 200 disjoint replicates per design): `A1` joint-gate false-positive rate `= 0.010–0.035` across all 7 tested designs.
- **A2 Statistic Version (Post-Steers 21, 22 & 23):**
  - Context-normalized rate `r(d) = O(d) / E(d)` (`3-mer` in Track 1, `4-mer` in Tracks 2 & 4, `Bound/Unbound` ratio in Track 3) on whole-147bp-masked `GSE296340` (`-1 bp`) `VAL_DEV` dyads.
  - **Exact `O_perm / E_perm` Block-Shift Null (`1,000` perms):** Every permuted vector passes through the exact same `k`-mer expectation `E_perm[r]` via `ExactOEShiftNullCache` (`5 Mb` super-blocks × `K = 16` shifts in `±[250, 500] bp`). Real-genome `DEV` pseudo-event calibration (`200` disjoint reps): `p_FWER <= 0.05` rejection rate `= 0.035`, joint rejection `= 0.025`.
  - Phase scoring: **1-bit sign agreement** (`Minor-OUT`: `|φ| < 90°` vs. `Minor-IN`: `|φ| >= 90°`) plus circular bootstrap 95% CIs on both `φ̂_A1` and `φ̂_A2`; `"p < 0.001"` reported whenever the `1,000`-perm floor (`1/1001`) is hit.
- **Direct Paired Cellular vs. Naked Contrast (`Steer 22d`):** Variance-stabilized 10-kb macro-block label-swap permutation (`1,000` perms) + `1,000` macro-block bootstrap 95% CI on `A1` amplitude difference, `A2` relative amplitude difference, and `A2 A_rot` difference.

---

## 2. Binding Pass Rule for Confirmatory Arms (Single Run, Zero Re-Tuning)

Every confirmatory Tier-1 arm (and any Tier-2 arm tested for replication) MUST clear **ALL FOUR** numeric criteria plus the amplitude consistency check on `VAL_DEV` in a single pre-registered run:
1. **(i) Corrected Null Significance:** `A2` exact `O_perm/E_perm` shift `p_FWER <= 0.05` (or paired cellular-vs-naked swap `p_FWER <= 0.05` for paired contrast arms).
2. **(ii) Narrowband Specificity:** `R_nb >= 2.0` AND cluster-bootstrap 95% lower bound of `Δ_nb > 0`.
3. **(iii) Phase Sign & Agreement:** `VAL_DEV` `A2` phase sign (`0°` OUT vs. `180°` IN) matches the pre-registered `DEV` sign AND `|φ̂_VAL_DEV - φ̂_DEV| <= 30°` (and `A1 ↔ A2` sign matches).
4. **(iv) Directed Rotational Projection:** Cluster-bootstrap 95% lower bound of `A_rot > 0` in the pre-registered `DEV` direction (for paired cellular-vs-naked arms, 95% lower bound of `A_rot_cell - A_rot_naked > 0` and `A1` `amp_cell - amp_naked > 0`, with naked `A1` remaining non-significant under the joint gate).
5. **(v) Amplitude Consistency (Fable Pass 7 Proposal, Adopted):** `VAL_DEV` relative cosine amplitude `amp_f0` lies within a **factor of 2** of the `DEV` amplitude (`0.5 × amp_DEV <= amp_VAL_DEV <= 2.0 × amp_DEV`).

*Note on Power Calibration:* Expected `VAL_DEV` sample sizes scale by the exact `hg38` autosome length ratio `VAL_DEV / DEV = 728,422,829 / 1,470,666,594 = 0.4953` (`splits/human_chrom_splits.tsv`). Empirical power per arm is anchored directly to the injected 10.3-bp real-genome power grid in `results/sandbox_v07_null_and_power_audit.json` using the exact registered `R_nb = max_ON / max_SB` formula (`A2` `power_joint_all4`: `amp=0.02`: `N=10k→6.5%, 20k→12.5%, 50k→43.5%, 100k→85.5%, 200k→97.5%`; `amp=0.05`: `N=5k→26.5%, 10k→70.0%, 20k→88.5%, 50k+→100%`; `amp=0.10`: `N=2k→45.5%, 5k→85.0%, 10k+→100%`).

---

## 3. Tier 1 — Confirmatory Arms (12 Arms; Failure Withdraws Claim for That Arm)

*(Exact arm list from Claude Fable Pass 7 Specification, `docs/audit/AUDIT_LOG.md` lines 688–706; `SBS7a+7b` excluded because non-independent of `SBS7a`; `cfDNA` explicitly restricted to across-chromosome replication within 1 healthy individual `IH02`.)*

| # | Track | Arm | Expected Sign | `DEV` A2 `N` | `DEV` Amp / Contrast (`A_rot`) | `E[VAL_DEV A2 N]` (`0.495×`) | Pre-Registered `VAL_DEV` Power |
|---:|:---:|---|:---:|---:|---|---:|:---:|
| 1 | 1 | `SBS7a` | `0°` (OUT) | `869,345` | `amp_f0 = 0.168` (`peak = 0.189`, `A_rot = +0.962`) | `~430,600` | **`>99%`** |
| 2 | 1 | `SBS7d` | `0°` (OUT) | `13,265` | `amp_f0 = 0.211` (`peak = 0.216`, `A_rot = +1.215`) | `~6,570` | **`>99%`** |
| 3 | 1 | `SBS17a` | `180°` (IN) | `24,951` | `amp_f0 = 0.359` (`A_rot = +2.061`) | `~12,360` | **`>99%`** |
| 4 | 1 | `SBS17b` | `180°` (IN) | `73,342` | `amp_f0 = 0.371` (`peak = 0.372`, `A_rot = +2.134`) | `~36,330` | **`>99%`** |
| 5 | 1 | `SBS1` | `0°` (OUT) | `85,418` | `amp_f0 = 0.077` (`peak = 0.088`, `A_rot = +0.430`) | `~42,310` | **`>99%`** |
| 6 | 2 | `PFV_Cellular_WT` vs. `PFV_InVitro_NakedDNA` | `180°` Cell; Naked null | `12,126` / `204,213` | `A1 diff = +0.391`; `A2 amp_f0 = 0.278 vs 0.009`; `A_rot diff = +1.545` (`CI > 0`) | `~6,006` / `~101,150` | **`>99%`** |
| 7 | 2 | `MLV_K562_WT` *(cross-cell overlay)* | `180°` (IN) | `13,405` | `amp_f0 = 0.254` (`A_rot = +1.449`) | `~6,640` | **`>99%`** |
| 8 | 2 | `HIV1_293T_WT` *(cross-cell overlay)* | `180°` (IN) | `41,012` | `amp_f0 = 0.152` (`A_rot = +0.850`) | `~20,310` | **`>99%`** |
| 9 | 4 | `UV_CPD_Cellular` vs. `NakedDNA` (`GSE119249`) | `0°` Cell; Naked `A1` null | `480,287` / `455,508` | `A1 diff = +0.122`; `A2 amp_f0 = 0.0755 vs 0.0086`; `A_rot diff = +0.480` (`p < 0.001`) | `~237,900` / `~225,600` | **`>99%`** |
| 10 | 4 | `UV_CPD_GM12878` (`GSE98025`) | `0°` (OUT) | `199,770` | `amp_f0 = 0.051` (`A_rot = +0.285`) | `~98,950` | **`>99%`** |
| 11 | 4 | `cfDNA_Short_100_150_5pEnd` *(1 donor `IH02`)* | `0°` (OUT) | `105,232` | `amp_f0 = 0.093` (`R_nb = 16.8`, `A_rot = +0.529`) | `~52,120` | **`>99%`** |
| 12 | 4 | `cfDNA_Mono_160_175_Midpoint` *(1 donor `IH02`, center-matched)* | `180°` (IN) | `84,507` | `amp_f0 = 0.038` (`R_nb = 9.8`, `A_rot = +0.215`) | `~41,860` | **`~90–95%`** |

*(Caveat for Arms 7, 8, 10, 11, 12 lacking paired naked-DNA controls: `A2` overlay replication is framed strictly as **"consistent with"** nucleosome rotational geometry unless corroborated by a naked-DNA control; `cfDNA` Arms 11–12 test cross-chromosome consistency within 1 healthy plasma sample `IH02`, not across individuals.)*

---

## 4. Tier 2 — Registered Lower-Power / Secondary Arms (9 Arms; Report Either Way, No Upgrade Unless All 4 Criteria Pass)

*(Exact arm list from Claude Fable Pass 7 lines 708–713. Note: post-Steer-22a exact `O_perm/E_perm` and whole-147bp-masked dyads confirm `9/19` Track 1 arms pass all 4 registered criteria on `DEV`; `SBS4_LungNonPCAWG`, `SBS40`, `SBS12`, and `SBS4_LiverICGC` pass `(i, iii, iv)` and `R_nb ≥ 2` but still fail criterion `(ii)` because donor-bootstrap `Delta_nb` lower 95% CI `≤ 0`, keeping them in Tier 2 per Pass 7!)*

| # | Track | Arm | Expected Sign | `DEV` Metric (`N`, Amp / Contrast) | `E[VAL_DEV N]` | Pre-Registered `VAL_DEV` Power |
|---:|:---:|---|:---:|---|---:|:---:|
| 1 | 1 | `SBS7c` | `0°` (OUT) | `A2 N = 21,758`, `amp_f0 = 0.092` (`peak = 0.096`), `p < 0.001` | `~10,780` | `~95–98%` |
| 2 | 1 | `SBS18` | `180°` (IN) | `A2 N = 16,550`, `amp_f0 = 0.081`, `p < 0.001` | `~8,200` | `~85–92%` |
| 3 | 1 | `SBS5` | `180°` (IN) | `A2 N = 308,779`, `amp_f0 = 0.019` (`peak = 0.022`), `p < 0.001` | `~152,900` | `~90%` |
| 4 | 1 | `SBS4_LungNonPCAWG` | `0°` (OUT) | `A2 N = 36,694`, `amp_f0 = 0.042`, `p < 0.001` *(fails `(ii)` `Δ_nb` lo = `-0.008`)* | `~18,170` | `~70–80%` |
| 5 | 1 | `SBS40` | `180°` (IN) | `A2 N = 112,333`, `amp_f0 = 0.022` (`peak = 0.026`), `p < 0.001` *(fails `(ii)` `Δ_nb` lo = `-0.008`)* | `~55,640` | `~55–65%` *(underpowered)* |
| 6 | 1 | `SBS12` | `180°` (IN) | `A2 N = 4,156`, `amp_f0 = 0.099` (`peak = 0.107`), `p = 0.002` *(fails `(ii)` `Δ_nb` lo = `-0.063`)* | `~2,060` | `~45%` *(underpowered)* |
| 7 | 1 | `SBS4_LiverICGC` | `0°` (OUT) | `A2 N = 2,927`, `amp_f0 = 0.103` (`peak = 0.111`), `p = 0.008` *(fails `(ii)` `Δ_nb` lo = `-0.188`)* | `~1,450` | `~35%` *(underpowered)* |
| 8 | 4 | `1000G Rare AC=2–5 non-CpG` *(1 cell ONLY: rank-12 `A1 M5`, `chr18+chr21` matching `DEV chr19+chr22`)* | `180°` (IN) | `DEV chr19+22 A1 N = 73,002`, `z = 4.9`, `R_nb = 9.6`, `p < 0.001`, `p_Bonf = 0.016` | `~84,000` (`127.1 Mb` = `1.16×` `chr19+22`) | **`>90%`** *(pass = `p_FWER ≤ 0.05` & `R_nb ≥ 2.0` & sign `180°`)* |
| 9 | 2 | `SHL ±3.5 Docking Contrast` (`PFV Cellular WT` vs. `PFV Naked`) | `excess_diff > 0` | `DEV excess_diff = +2.673`, `95% CI [2.351, 2.973]`, `p < 0.001` | `~6,006` / `~101,150` | **`>99%`** *(pass = 95% CI lower bound `> 0` & `p_boot <= 0.05`)* |

*(Bonus descriptive check on `VAL_DEV`, non-gating: `HIV1_HeLa_All_Matched` cell-type-matched overlay (`DEV A2 N = 864`, `amp = 0.206`, `E[VAL_DEV N] ≈ 428`, underpowered) will be reported alongside Tier 2 without claim promotion.)*

---

## 5. Pre-Registered Falsification Tests (3 Tests — Binding Interpretation Rules)

*(Exact tests from Claude Fable Pass 7 lines 714–717):*

| # | Track | Falsification Arm(s) | `DEV` Observation | `E[VAL_DEV A2 N]` | Binding `VAL_DEV` Decision Rule |
|---:|:---:|---|---|---:|---|
| F1 | 1 | `SBS2` & `SBS13` (APOBEC) | Anti-phase `A_rot` (`-0.124`, `-0.107`; `A1` `p = 0.14/0.33` near `0°`, `A2` near `180°`) | `~19,060` / `~19,730` | If anti-phase `A_rot` (`95% CI < 0` in `A1` direction, or `A2 p <= 0.05` at `180°` opposite `A1`) recurs on `VAL_DEV`, report explicitly as a falsification of universal `A1` sign prediction for APOBEC/replication-fork mutagens. |
| F2 | 3 | `NRF1`, `MAX`, `SPI1` *(plus `SOX2`, `FOXA1` tracked)* | `A2 B/U` `R_nb ≥ 2, p ≤ 0.05` on `DEV` (`SPI1 R=2.1, MAX R=2.3, NRF1 R=2.9, SOX2 R=2.0`; `DEV MDE_80 = 5.2%–18.9%`) | `~1,880` / `~12,060` / `~15,120` (`E[MDE_80] ≈ 26.9% / 7.8% / 7.4%`) | If any of `NRF1`, `MAX`, `SPI1` passes the joint `A2 B/U` gate (`R_nb >= 2.0, p_FWER <= 0.05`) with the same phase (`|Δφ| <= 30°`) on `VAL_DEV`, **withdraw the Track 3 negative boundary for that TF** and report it as a replicated TF phasing hit. |
| F3 | 4 | `UV_64PP_NakedDNA` (`GSE98025`) & `UV_CPD_NakedDNA` (`GSE119249`) | `A2` hits on naked DNA (`6-4PP amp = 0.048, R_nb = 14.5, p < 0.001`; `CPD amp = 0.009, R_nb = 2.4, p = 0.019`) | `~219,700` / `~225,600` | If naked-DNA `A2` hits (`p <= 0.05, R_nb >= 2`) recur on `VAL_DEV`, permanently lock the wording rule that **`A2` without a paired naked-DNA control is strictly "consistent with" — never standalone proof of — nucleosome mechanics**. |

---

## 6. Explicitly Excluded From `VAL_DEV` as Claims (Withdrawn or Non-Confirmatory)

Per Claude Fable Pass 7 line 719, the following are **NOT** carried into `AUDIT 2` as confirmatory claims:
- **"Opposite-phase germline"** and **CpG germline arms** (`Rare_AC2_5_CpG`, `Common_AF5pct_CpG` fail 16-cell Bonferroni on `DEV`).
- **`TOP2` CC-seq** (`R_nb = 0.3`, anti-phase) and **mouse `SPO11`** (`A1 R_nb = 0.46`, `A2 R_nb = 1.2`, anti-phase).
- **`24 h` UV repair damping** (1 sample per time point; no replicates).
- **`6-4PP` Cell/Naked `23.2` ratio** (withdrawn: cellular `6-4PP` fails `A2` at `R_nb = 0.2, p = 0.052`, while naked `6-4PP` has larger amplitude `0.048`).
- **`v0.2` "Exact Bayes ceiling"** (reworded to model-predicted AUROC for a fixed-template Gaussian detector; Claim B remains killed).
- **Any 1st-order Markov-LLR single-window claim.**
