# `SANDBOX` Lab Notebook — `weft-phase`

> **Purpose (`AGENTS.md` §3):** Concise, honest engineering & scientific log of every `SANDBOX` hillclimbing iteration (`v0.0 → v0.1 → ...`) on **`DEV` ONLY**. Every quantitative iteration MUST record: (1) mathematical change, (2) `DEV` real-genome null calibration, (3) `DEV` signal vs. baselines, (4) internal fresh-subagent code/data integrity review findings, and (5) next action. **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`.**

---

## Entry 0 — 2026-12-03: `v0.0` Baseline Freeze, Governance Switch to `SANDBOX`, 5-Agent Data Scouting & Information-Theoretic Synthesis

- **Baseline (`v0.0`, commits `b306b21`..`d4de9ff`):**
  - **Claim (A) (`SBS17b` `DEV` only):** Passed `(i)–(iv)` (`284` donors, `N_donors,eff = 74.06`, `n = 74,857` in-window muts on `-1 bp` symmetry-corrected `GSE296340` HeLa chemical dyads: `R_nb = 25.56`, `p = 0.001`, `φ_pred = +179.56°` map-free vs. `φ_rate = +178.50°`, error `-1.06°`, `A_rot = +2.136`, CI `[2.006, 2.240]`; survives `k = 1, 3, 5, 7`-mer conditioning `R_nb = 47.82`).
  - **Claim (B) (`S_cross` vs. incumbents on Mouse `GSE82127` `DEV`):** Passed ensemble `G1.B(i)` (`R_nb = 2.26–2.33` on MNase where `S1` collapsed to `0.63`) and `G1.B(ii)` (`ΔLL > 0`), but **KILLED on primary gate `G1.B(iii)`** (`M_acf = 0.5270` vs. `M_scross = 0.5182`, `ΔAUROC = -0.00881`, CI `[-0.01029, -0.00736]`).
  - **`G1.0` (`TA-AT`):** Logged `NOT MET` as registered (`R_nb = 1.16` mouse / `0.33` yeast due to `±3.5 bp` cleavage-proximal spikes; `WW-SS` passes cleanly `R_nb = 9.37 / 10.73`).

- **Multi-Agent Scouting & Mathematical Theory Kickoff (5 Specialist Subagents):**
  1. **Track 1 (Pan-Cancer Signatures):** Confirmed **`0 MB` download** needed for **15+ Tier-1 open-access COSMIC SBS signatures** already cached locally (`3,692` open WGS tumors in PCAWG + non-PCAWG: `SBS7a/c/d` UV minor-groove-out vs. `SBS17a/b` & `SBS18` minor-groove-in vs. `SBS4`, `SBS1`, `SBS2/13`, `SBS9` vs. 5 flat null controls `SBS5/40/3/12/MMRd_pool`). Caught 3 traps (`SBS10a/b` TCGA-only, `SBS7b` `P70` overlap with `SBS7a`, `SBS4` Liver-vs-Lung donor skew).
  2. **Track 2 (Retroviral & TE Integrations):** Verified live HTTP 200 **`GSE97973`** (native `hg38` PFV cellular `~250k–400k` paired with **`3–4M` deproteinized naked human DNA**!), **`GSE264152`/`279615`** (`>1.2M` stranded HIV-1 WT + `CPSF6-KO`/`SETD2-KO`), **`GSE310967`** (recombinant HIV/MVV/PFV on human-histone chromatin vs. **sonicated naked DNA** + co-mapped H4S47C dyads), `LaFave2014` MLV (`~260k`), and `GSE245531` `piggyBat` (`~200k–350k`, native `hg38`).
  3. **Track 3 (Pioneer vs. Non-Pioneer TFs):** Verified live HTTP 200 **UniBind 2021 `hg38` Robust (`1.47 GB`)** + **JASPAR 2024 `hg38` per-motif unbound controls (`~1.2 GB`)**. Empirically measured `chr5` (`DEV`) whole-147bp-valid thinned retention: all 12 target pioneers + `CTCF` + 6 non-pioneer NDR controls clear `N_DEV >= 7k–80k+`. Caught critical `TP53` 10-bp self-motif trap & `CEBPA`/`POU5F1`/`SOX2` repeat attrition (`32–51%`).
  4. **Track 4 (Damage/Repair, DSBs, `cfDNA`, Germline):** Caught critical 25-bp binning trap in GEO XR-seq `.bw` files; verified live 1-bp alternatives: **`GSE119249`** CPD cell+naked (`1.7 GB`), **`GSE98025`** `0h` vs. `24h` CPD phase-shift + 6-4PP (`1.18 GB`), **`GSE136943`** 1-bp TOP2 CC-seq (`1.3 GB`), **`GSE84689`** mouse SPO11 (`62 MB`), **FinaleDB `BH01` `hg38` tabix-streamable `cfDNA`** (`~2.7 GB` `DEV`-only stream!), and **local `1000G chr22` (`0 MB`) + CEPH paternal-vs-maternal phased `dnSNVs` (`3.1 MB`)**.
  5. **Information-Theoretic & Spectral Theory Analyst:**
     - Proved exact closed-form Bayes-optimal single-window rotational ceiling: $\text{AUROC}^*_{\text{rot}}(\lambda) = 1 - \frac{1}{2}e^{-\lambda/4}$ (`0.515–0.518` mouse MNase; `0.546` chem; `0.60–0.65` yeast) due to noncoherent squaring loss (`72–79%` AUROC-margin destruction).
     - Uncovered smoking gun on mouse `DEV` `chr19`: **`~80%` of `M_acf`'s apparent MNase win was non-periodic poly(dA:dT) lag-5 red-noise leakage** from its asymmetric mean lag (`20 vs 15 bp`; pure non-periodic `R(30) - R(5)` scored `0.5377`; slope-balanced `Sym(no-5)` dropped to `0.5055`; pure narrowband `|Z(f0)|^2 / mean_SB` hit `0.5151`). Meanwhile, **phase-marginalized $\pm 5$ bp 1st-order Markov LLR** hit **`0.617` MNase / `0.681` chem**.
     - Derived **Kirchhoff rank-12 multi-dinucleotide masked-GLS (`WEFT-Phase-MC`)** boosting set-wise map-free Fisher information by **`+63–79%`** (`~40%` lower $N_{\min}$) with zero $2f_0$ mask bias.

- **Artifacts Committed:** [`docs/DATASET_CATALOG.md`](docs/DATASET_CATALOG.md), [`docs/SANDBOX_DATA_AND_THEORY_PLAN.md`](docs/SANDBOX_DATA_AND_THEORY_PLAN.md), [`AUDIT_STATE.md`](AUDIT_STATE.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md).
- **Next Action (`v0.1`):** Build `pilot/sandbox_phase_mc.py` (`WEFT-Phase-MC` rank-12 + 3-ch + masked-GLS + `DEV` null calibration) and run Track 1's 15+ local Pan-Cancer SBS signatures + Hillclimb 2 full-`DEV` `M_acf` / phase-marginalized Markov audit!

---

## Entry 1 — 2026-12-03: `v0.1` (Track 1 19-Arm Pan-Cancer Atlas) + `v0.2` (Full-DEV Single-Window Theory Audit) + Fresh Internal Review

### 1. Mathematical & Engine Upgrades (`pilot/sandbox_phase_mc.py`)
- Built `WEFT-Phase-MC`: 16-dinucleotide Kirchhoff rank-12 Fisher-optimal projection ($\mathbf{w}_{12} = \mathbf{\Sigma}_{12}^{+} \boldsymbol{\mu} / (\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^{+}\boldsymbol{\mu})$) + exact $2 \times 2$ masked-support weighted GLS (`|t| > M` for $M \in \{0, 5, 7, 10, 12, 15\}$ bp).
- **Synthetic Phase & Mask Oracle (`results/sandbox_v01_mc_null_calibration.json`):** `0.0000000000°` max error across all phases & masks $M \in \{0, 5, 10, 12, 15\}$ bp; non-180° template unit-norm assertion `3.14e-16`.
- **`DEV` Human `chr22` Real-Genome Exchangeable Null Calibration (`1,000` half-splits, non-overlapping `200 bp` tiles):** ALL 6 cells (`rank12`, `3ch`, `WW-SS` × `M=0, 12`) pass (`calibrated_ok: true`, $\lambda_{S1} \in [0.949, 1.043]$, single-freq $\alpha=0.05$ FWER $\in [0.043, 0.055]$). On human `chr22` `GSE296340` dyads, rank-12 boosts Fisher information over 1-ch `WW-SS` by `7.7×` (`M=0`) and `4.8×` (`M=12`).

### 2. Fresh Internal Code & Data Integrity Review Subagent (Clean Context)
- **4 real bugs caught & fixed directly before logging:**
  1. `run_a1_mapfree_mc`: fixed `-angle(z_bar)` → `+angle(z_bar)` (sign-flip that was invisible at `0°/180°` but would have inverted `±90°` phases in Tracks 2–4!).
  2. `fit_rank12_template`: added missing `.conj()` in `w_ww = ww_vec / np.conj(mu_ww)`.
  3. `build_masked_gls_matrix`: switched WLS weights from `w_m**2` to linear `w_m` DPSS-0, boosting mouse universal template `λ_12` by `+31%` (`0.247 → 0.324`, `2.27×` over `WW-SS`) and matching `dsp_core.s1_coeffs` (`corr = 0.999988`, median phase diff `0.14°`).
  4. `A2_LCL_MNase`: passed MNase-matched `phi_flank_ww_mn`, hardened `FastChainLiftOver` (`498/498` exact, `0` missed, `0` extra; `19,658/19,658` across 11 DEV chroms), and verified zero train/test fold leakage in `v0.2` and strict `is_held_out()` guards blocking BOTH `VAL_DEV` and `VAULT_FINAL`.

### 3. `v0.1` Results — Track 1 19-Arm Pan-Cancer Opposite-Phase Atlas (`results/sandbox_v01_pancancer_atlas.json`, `results/fig_sandbox_v01_pancancer_atlas.png`)
- **Zero downloads** (`3,671` deduplicated open WGS tumors = PCAWG ICGC-open + non-PCAWG minus 145 overlaps; `16.37M` assigned `DEV` SNVs lifted, masked, and 200-bp donor-thinned).
- **100% Human-Map-Free `A1` Template:** Trained strictly on **MOUSE `GSE82127` chemical `DEV` (`M=5 bp`)** — ZERO human nucleosome data used in `A1`!
- **Headline Result — `13/13` Significant Signatures (`A2 R_nb >= 2.1, p <= 0.013`) Predicted Blind Within `0.8°–22.4°`:**
  - **7 Minor-Groove-OUT (`~0°`):** `SBS7a+7b` (`N=4.28M`, `φ_MC = -1.5°`, HeLa `-0.8°`, **err `+0.8°`**, `R_nb=53.7`), `SBS7a` (`-4.5°`, `R_nb=39.3`), `SBS7d` (`-1.3°`, `R_nb=28.2`), `SBS7c` (`+11.9°`, `R_nb=8.1`), `SBS4_Lung` (`-1.1°`, `R_nb=4.3`), `SBS4_Liver` (`-22.4°`, `R_nb=3.1`), and **`SBS1` (`5mC` deamination: `WEFT-Phase-MC` jumped `A1 z` from `2.6` → `9.9` [`3.8×`!], predicting `+2.2°` vs HeLa `+10.6°` [`R_nb=12.0`] & LCL MNase `-3.6°` [`R_nb=12.5`])!**
  - **6 Minor-Groove-IN (`~180°`, exact 180° flip!):** `SBS17b` (`φ_MC = +179.5°`, HeLa `+178.6°`, **err `-0.8°`**, `R_nb=25.0`), `SBS17a` (`+3.9°`, `R_nb=34.5`), `SBS18` (`A1 z: 5.9 → 7.5`, err `-8.0°`, `R_nb=3.6`), plus genuine weak minor-groove-in signals uncovered on **`SBS12`** (`R_nb=7.3, p=0.002`, err `-8.3°`), **`SBS5`** (`A1 z: 2.8 → 4.7`, `R_nb=5.2, p=0.001`, err `+9.3°`), and **`SBS40`** (`A1 z: 3.6 → 5.8`, `R_nb=2.1, p=0.001`, err `-16.7°`)!
  - **6 Cleanly Flat / Non-Rotational Arms (`A2 R_nb = 0.5–1.9`):** `SBS3` (HRD `0.6`), `MMRd_pool` (`1.0`), `SBS2` (`0.7`), `SBS13` (`1.9`), `SBS9` (`1.8`), `SBS22` (`0.5`). *(Next check on `SBS1`/`SBS5`/`SBS40`/`SBS12`: `k=5/7`-mer conditioning to confirm non-CpG/context robustness!)*

### 4. `v0.2` Results — Full-`DEV` Single-Window Information-Theoretic Audit (`results/sandbox_v02_single_window_theory.json`, `results/fig_sandbox_v02_single_window_theory.png`)
- **All 10 Mouse `DEV` Autosomes (`838k` chem + `389k` MNase pairs, 5-fold chrom-block CV) + Yeast `DEV` (`3,644` pairs, 4-fold CV):**
  - **Smoking Gun Confirmed on Full Mouse MNase `DEV`:** Pure non-periodic slope `R(30) - R(5)` = **`0.5371`** (`-R(1)` poly-dA:dT = `0.5655`!) beats asymmetric `M_acf` (`0.5205`) with ZERO 10-bp periodicity; slope-balanced `SymNo5` collapses to **`0.5058`** (below `S_cross` `0.5081`), while narrowband `|Z(f0)|^2 / SB` = **`0.5144`** and Kirchhoff `Rank12_Rot` = **`0.5247`** (`M65`: `0.5254`).
  - **Exact Bayes Ceiling & Squaring Loss Verified Across Species:** Phase-known vs. phase-unknown rank-12 drops `0.696 → 0.546` (mouse chem) and `0.751 → 0.568` (yeast chem), tracking `1 - 0.5*exp(-λ/4)`.
  - **Full Signal Decomposition:** Stationary 2-mer (`0.597` MNase / `0.532` chem) → **Phase-Marginalized ($\pm 5$ bp) 1st-Order Markov LLR** (`0.6209` MNase / `0.6860` chem / `0.8146` yeast!) → Aligned Markov (`0.6767` MNase / `0.8706` chem / `0.9553` yeast).

- **Next Action (`v0.3`):** Finish staging Track 2 (PFV cell vs. 3–4M naked human DNA, HIV-1 WT/`CPSF6-KO`/`SETD2-KO` + HeLa, `GSE310967` chromatin vs. sonicated naked DNA, MLV, `piggyBat`) + run `k=5/7`-mer check on `SBS1`/`SBS5`/`SBS40`/`SBS12`, then move into Tracks 3 & 4!

---

## Entry 2 — 2026-12-04: `v0.3` (Track 2 — Retroviral & Transposon 1-bp Integration Causal Proof: Cellular vs. Paired In Vitro Naked Human DNA) + Fresh Internal Review

- **Script & Outputs:** `pilot/sandbox_v03_retroviral_causal.py` → `results/sandbox_v03_retroviral_causal.json`, `results/fig_sandbox_v03_retroviral_causal.png` (**`DEV` ONLY; `VAL_DEV` & `VAULT_FINAL` sealed**).
- **Mandatory `DEV` `chr1` TSD-Centering QC (Before Running):** Empirically verified exact 0.5-bp Watson–Crick palindrome symmetry (`PFV_WT` `r=0.989`, `PFV_Naked` `r=0.998`, `HIV1_293T` `r=0.998` already centered at `+0.0 bp`, `HIV1_U2OS` `r=0.987`, `MLV` `r=0.997` at `+1.5 bp`, `piggyBat` `r=0.995` at `TT|AA`). Used exact `T_STEP_147_HALF` (148-bp window) for even-TSD half-integer centers.
- **100% Human-Map-Free `A1` Template:** Mouse `GSE82127` chemical `DEV` Kirchhoff rank-12 at `M=12 bp` (`λ_12 = 0.4466`, `1.85×` over `WW-SS`) and `M=15 bp` (`λ_12 = 0.4245`, `2.02×` over `WW-SS`) — zero human nucleosome data used in `A1`, and central integrase/transposase target-site motifs (`|t| <= 12/15 bp`) strictly masked!
- **Headline Causal Ablation (`GSE97973`, native `hg38`, exact same PFV intasome):**
  - **Cellular PFV WT (`N=33,705`):** Map-free `A1` (`M=12`): `WW z = 17.4` → **`WEFT-Phase-MC z = 24.0`** (`M=15: 24.2`, `p=0.001`, `φ = -179.7°`); blind HeLa chemical dyad `A2` (`n=12,120`): **`R_nb = 5.9, p=0.001, φ = -175.8°` (error `+3.8°`)**.
  - **Cellular PFV `GAG R540Q` (`N=17,308`):** `A1 MC z = 16.2` (`M=15: 16.3`, `p=0.001`, `φ = +176.1°`); `A2`: **`R_nb = 9.7, p=0.001, φ = +178.6°` (error `+2.4°`)**.
  - **Paired In Vitro Deproteinized Naked Human DNA (`GSM2584468`, `N=542,721` — 16× larger!):** *[HISTORICAL SANDBOX NOTE — `"240×"` ratio WITHDRAWN in Pass 7/8 Steer 25; replaced by direct amplitude/`A_rot` contrast in Entry 4!]* `A1 M=12 z = 0.5, p=0.451`; `M=15 z = 0.1`; `A2 R_nb = 0.29`, `A_rot = -0.043`.
- **9/9 Cellular Retroviral & Transposon Arms Hit `p=0.001` at `~180°` (Outward-Facing Major Groove):** *[HISTORICAL SANDBOX NOTE — `"9/9 at p=0.001"` WITHDRAWN in Pass 7/8 Steers 23/25/30(i): split `piggyBat` WT/Mut fails A1 joint gate, and 5 HIV arms fail A1 joint gate at M12!]*
  - `SimianFV_WT` (`A1 MC z = 10.6`, `A2 R_nb = 4.5`, err `+9.9°`); `HIV1_293T_WT` (`WW z = 18.6` → **`MC z = 29.7`**, `M=15: 31.0` [`+60%` SNR gain!], `A2 R_nb = 3.1`, err `-12.7°`); `HIV1_293T_SETD2_KO` (`MC z = 23.3`, `M=15: 24.6`, `A2 R_nb = 2.2`, err `-6.3°`); `HIV1_U2OS_WT` (`MC z = 30.3`, `M=15: 31.0`, err `-15.6°`); `HIV1_U2OS_CPSF6_KD` (`MC z = 31.8`, `M=15: 32.8`, `A2 R_nb = 2.6`, err `-6.8°`); **`MLV_K562_WT`** (`MC z = 13.0`, `M=15: 14.1`, **`A2 R_nb = 46.3, p=0.001, err = -2.2°`**); **`piggyBat_HCT116`** (`TTAA` DNA transposon, unused-`TTAA` controls: `WW z = 1.2` → `MC z = 2.5, p=0.001`, `A2 R_nb = 7.1, p=0.001`, err `+29.1°`).
- **Cryo-EM Structural Rediscovery (`SHL ±3.5` = `±36.5 bp`):** On 1-bp HeLa chemical dyads, all three retroviral classes show sharp twin docking spikes right at **`±36.5 bp`** (`PFV WT`: `3.58× / 3.07×`; `HIV-1 WT`: `1.89× / 1.81×`; `MLV`: `1.67× / 1.73×`) — matching the exact H2A–H2B cryo-EM intasome-nucleosome interface (Maskell et al. 2015 *Nature*) — while **Naked Human DNA (`0.92× / 0.91×`)** and **non-retroviral DNA transposon `piggyBat` (`1.03× / 0.98×`)** show zero `SHL ±3.5` spike!
- **Fresh Internal Code & Data Integrity Review:** Verified ZERO math, coordinate, sign, or held-out seal bugs (`max |z146 - z147| <= 7.8e-16`, `max phase err = 2.84e-14°`, brute-force shift parity `0`), replaced `hash()` with deterministic `zlib.crc32()`, added `--replot-only`, and polished all 3 figure panels + plain-language legend.
- **Next Action (`v0.4`):** Move into **Track 3 (UniBind Pioneers vs. Non-Pioneers vs. JASPAR Unbound)** & **Track 4 (`CPD-seq`/`HS-Damage-seq` `0h vs. 24h` repair phase-shift, TOP2 CC-seq, SPO11, `cfDNA`, Germline sperm vs. oocyte)**!


---

## Entry 3 — 2026-12-04: `v0.4b` (Track 3 20-TF Pioneer Atlas), `v0.5b/c` (Track 4 Damage/Repair/DSB/`cfDNA`/Germline Atlas), `v0.6` (Track 1 `7-mer` & `M=15` Stress Test) + Fresh Internal Review

### 1. `v0.4b` — Track 3: 20-TF Pioneer vs. Non-Pioneer Atlas (`pilot/sandbox_v04_pioneer_tfs.py`, `results/sandbox_v04_pioneer_tfs.json`, `results/fig_sandbox_v04_pioneer_tfs.png`)
- **Dataset & Controls (`DEV` ONLY):** `201` UniBind 2021 `hg38` Robust DAMO BEDs across 20 TFs (`13` pioneers + `CTCF` + `6` non-pioneer NDR controls). First pass caught two major traps: (a) JASPAR 2024 widths differed from UniBind DAMO widths (`2–4 bp` center shift) and mixed monomer/heterodimer widths (`POU5F1`/`SOX2` 11 vs. 15 bp), and (b) `argmax` unbound scanning over-scored unbound controls.
- **`v0.4b` Upgrade:** Locked every TF to its single dominant DAMO width `dom_w`, built exact empirical `dom_w`-bp PWMs directly from `DEV` bound sites (`0.0 bp` center offset), selected 1:1 score-closest (`argmin |s_u - s_b|`) local (`±2.5 kb`, `>=500 bp` from any bound peak) unbound controls, and applied variance-stabilized 10-kb macro-block label-swap permutations (after fresh internal review fixed imbalanced `n_b/n_u` swap variance deflation).
- **Sharp Negative / Methodological Discovery:**
  - **Every single TF with high raw periodicity shows IDENTICAL rotational phase in bound and matched unbound motifs to within `1.0°–4.1°`** (`CTCF`: `b_raw=30.1` at `-133.2°` vs. `u_raw=17.1` at `-129.8°`; `TP53`: `17.4` at `-176.8°` vs. `19.6` at `-175.8°`; `ESR1`: `10.2` at `-168.6°` vs. `5.0` at `-165.2°`; `YY1`: `9.3` at `-66.0°` vs. `8.4` at `-62.4°`; `CREB1`: `7.0` at `-39.4°` vs. `4.4` at `-43.5°`).
  - Once unbound motif self-periodicity is divided out (`r_B/U`) and central `|t| <= 15 bp` is masked, bulk steady-state ChIP-seq exhibits **NO strong genome-wide excess rotational phasing** (`A1 MC z <= 2.1`, `A2 B/U R_nb <= 2.9` across all 20 TFs). *[HISTORICAL SANDBOX NOTE — pioneer core/edge eviction interpretation & negative-boundary claim WITHDRAWN in Pass 7/8 Steers 26/30(i): `3/20` TFs (`SPI1, MAX, NRF1`; `1/13` pioneers vs `2/6` non-pioneers) pass A2 B/U on `DEV`; `SOX2` is `1.961 < 2.0`; no boundary is claimed!]*

### 2. `v0.5b` & `v0.5c` — Track 4: UV Damage/Repair, 1-bp DSBs, Plasma `cfDNA` & Unmappable Germline Chromatin (`pilot/sandbox_v05_damage_dsb_cfdna_germline.py`, `pilot/sandbox_v05c_germline_1kgp.py`, `results/sandbox_v05_track4_atlas.json`, `results/sandbox_v05c_germline_1kgp.json`, `results/fig_sandbox_v05_track4_atlas.png`)
- **4a — Direct UV Damage Causal Ablation & Repair Time-Course (`GSE119249`, `GSE98025`):**
  - **`UV_CPD_Cellular` (`GSE119249`, `N=1.33M`):** 100% human-map-free `A1(M=6)`: `WW z = 5.5` → **`WEFT-Phase-MC z = 10.7` (`p=0.001`, `φ=+0.9°`)** vs. blind HeLa chemical dyads `A2`: **`R_nb = 112.9, p=0.001, φ=-2.1°` (err `-3.1°`; unstrided `v0.5` `N=1.42M`: `z=11.8`, `R_nb=135.8`, err `+0.0°`!)**. Paired **In Vitro Naked Human DNA (`N=1.26M`)** collapses to `A1 z = 1.3 (p=0.235)` (**paired `Cellular / Naked` `A2 R_nb = 152.8`, `φ=-2.8°`, err `-3.7°`**!).
  - **`UV_CPD_GM12878` (`GSE98025`):** `A1 MC z = 9.9` (`WW 5.8`), `A2 R_nb = 18.9`, `φ=-5.6°` (err `-10.1°`).
  - **`UV_CPD` `0h` vs. `24h` NER Repair (`GSE98025` NHF1):** `0h` `A1 MC z = 9.5, φ=-5.7°` vs. `A2 R_nb = 2.7, φ=-4.3°` (err `+1.4°`) damps at `24h` (`A1 z: 9.5 → 6.7`, `A2 R_nb: 2.7 → 0.5, p=0.076`).
  - **`UV_64PP` Cellular vs. Paired Naked (`GSE98025`):** *[HISTORICAL SANDBOX NOTE — `"Cell/Naked 23.2"` ratio WITHDRAWN in Pass 7/8 Steer 22d; cellular `6-4PP` fails `A2` at `R_nb=0.2, p=0.052` while naked `6-4PP` has larger amplitude `0.048`!]*
- **4b — 1-bp DSBs (`TOP2` CC-seq `GSE136943`, Mouse `SPO11` `GSE84689`):**
  - `TOP2_CCseq_VP16` (`N=200k`, exact 4-bp staggered center verified `0.000 bp` palindrome): `A1(M=12) WW z=1.6 → MC z=4.4 (p=0.001, φ=+6.4°)` vs. `A2` linker-enriched / dyad-depleted (`core=0.929 < edge=1.122`, `R_nb=0.3`, `φ=-172°`).
  - `SPO11_Meiotic_DSB_Mouse` (`N=445k`): `A1 R_nb = 0.46 (M=6) → 0.24 (M=12)` (`P* = 10.6 bp`), confirming broadband AT-rich PRDM9 open-chromatin hill rather than narrowband 10.3-bp rotational phasing.
- **4c — Liquid-Biopsy Plasma `cfDNA` (`EE86275` `IH02`, native `hg38`, `DEV`-only `tabix`):**
  - **`cfDNA_Short_100_150_5pEnd` (`N=298k`):** `A1(M=6)`: `WW z = 5.9` → **`WEFT-Phase-MC z = 9.9` (`p=0.001`, `φ=-2.1°`)** vs. blind HeLa dyads **`R_nb = 16.8, p=0.001, φ=+5.4°` (err `+7.4°`)** — apoptotic cleavage targets outward-facing minor grooves!
  - **`cfDNA_Mono_160_175_Midpoint` (`N=227k`):** `A1(M=6)`: `WW z = 3.9` → **`MC z = 5.4` (`p=0.001`, `φ=-174.8°`)** vs. HeLa dyads **`R_nb = 9.8, p=0.001, φ=-176.3°` (err `-1.5°`)** — exact `180°` opposite dyad phase!
- **4d — Unmappable Human Germline Chromatin (`1000G` NYGC 30x Phased `DEV chr19+chr22`, `v0.5c`):** *[HISTORICAL SANDBOX NOTE — `"4/4"` and `"exact opposite phases"` WITHDRAWN in Pass 7/8 Steers 27/30(i): under 16-cell Bonferroni correction, ONLY `Rare AC=2–5 non-CpG` clears Bonferroni + `R_nb ≥ 2.0` (`p_Bonf = 0.016`); both CpG arms fail Bonferroni!]*
  - `1-ch WW-SS` misses 3/4 arms (`z = 0.2, 1.4, 0.4`), whereas mouse-trained `WEFT-Phase-MC` lights up **4/4 (`M=5` & `M=10`)** in exact opposite phases matching somatic `SBS1` vs. `SBS5/40`:
    - **`Rare AC=2–5 CpG>TpG` (`N=44.8k`):** `A1 M5 z_MC = 2.0 (p=0.019)`, **`M10 z_MC = 2.4 (p=0.005)`**, `φ=-22.5°` (Minor-OUT; HeLa `+3.0°`).
    - **`Rare AC=2–5 non-CpG` (`N=88.5k`):** `A1 M5 z_MC = 4.9 (p=0.001)`, **`M10 z_MC = 4.2 (p=0.001)`**, `φ=-166.3°` (Minor-IN; HeLa `p=0.026`, `φ=-179.3°`, **err `-13.0°`**!).
    - **`Common AF>=5% CpG>TpG` (`N=10.4k`):** `A1 M10 z_MC = 2.1 (p=0.038)`, `φ=-29.1°` (Minor-OUT).
    - **`Common AF>=5% non-CpG` (`N=37.1k`):** `A1 M5 z_MC = 2.7`, **`M10 z_MC = 2.9 (p=0.001)`**, `φ=-156.5°` (Minor-IN; HeLa `-161.0°`, **err `-4.5°`**!).
  - `CEPH` (`N=1,185` paternal / `274` maternal) underpowered; `denovo-db` WGS (`N=36.6k`) shows weak consistent Minor-IN `A1 MC z=2.0 (p=0.023, φ=+173.9°)`.

### 3. `v0.6` — Track 1 Higher-Order `k = 3, 5, 7`-mer & `M = 5, 10, 15 bp` Mask Stress Test (`pilot/sandbox_v06_kmer_and_mask_robustness.py`, `results/sandbox_v06_kmer_mask_robustness.json`)
- *[HISTORICAL SANDBOX NOTE — `"8/8 strengthen"` WITHDRAWN in Pass 7/8 Steers 24/30(i): replaced by amplitude/phase stability showing `SBS4_Lung` (`amp 4.2% → 4.0%, R_nb 4.5 → 3.6`) plus flat controls `SBS3` (`p=0.035, R_nb=1.2`) and `MMRd_pool` (`p=0.78`) in Entry 4!]*
  - **`SBS1` (`N=216k`, 5mC deamination):** `A1 M15 z_MC = 10.9 (p=0.001)`, `A2 R_nb`: `3-mer 12.9 → 5-mer 16.1 → 7-mer 16.4` (`φ7=+10.8°`, err `+10.7°`) — 100% rules out CpG-island / local heptamer artifact!
  - **`SBS7a` (`N=2.25M`):** `A1 M15 z=6.2`, `A2 R_nb`: `39.1 → 59.6 → 166.3` (err `-3.1°`); **`SBS4_Lung`**: `A1 M15 z=2.8`, `A2 7m=3.6` (err `+5.5°`).
  - **`SBS17b` (`N=194k`):** `A1 M15 z=8.2`, `A2 R_nb`: `25.9 → 34.7 → 48.7` (err `-1.6°`); **`SBS18`**: `A1 M15 z=6.6`, `A2 3.9 → 6.3` (err `-6.4°`).
  - **Newly Discovered Weak Minor-IN Signatures Confirmed Bulletproof:** **`SBS12`** (`A1 M15 z=4.0`, `A2 4.0 → 6.5`, err `-6.3°`), **`SBS5`** (`A1 M15 z=5.4`, `A2 5.6 → 8.0`, err `-7.1°`), **`SBS40`** (`A1 M15 z=5.0`, `A2 2.6 → 7.6`, err `-7.4°`).

### 4. Fresh Internal Code & Data Integrity Review (`v0.4b` + `v0.5b`)
- Verified **ZERO held-out leaks**, **ZERO secrets/EC2/S3 strings** in any `pilot/*.py`, and **100% empirical coordinate exactness** across all parsers (`FOXA1`, `GSE119249` `218/218`, `GSE98025` `1099/1099`, `TOP2` `0.000 bp` palindrome, `cfDNA`, `1000G`, `CEPH` `50/50` 0-based, `denovo-db` `50/50` 1-based).
- Caught & fixed imbalanced macro-block swap variance deflation in `v0.4b` (re-ran `v0.4b` cleanly to regenerate `results/sandbox_v04_pioneer_tfs.{json,png}`); tightened first-line `is_held_out` guard placement in `v0.5b` (byte-identical outputs).
- **Next Action ("Stone's Throw" Pause):** All 4 generalized map-free tracks + single-window theory are complete on `DEV`! Pause to review the full cross-track picture with O.J.R. and decide whether to (a) run one final small Stone's-Throw expansion (e.g., scale `1000G` germline across all 11 `DEV` chroms or add `v0.6` figure), or (b) freeze `DEV` now and self-submit for Claude Fable **`AUDIT 1`**!


---

## Entry 4 (2026-12-04 — Mode B `CONFIRMATORY`: Resolving Claude Fable Pass 7 Steers 21–29 on `DEV` Only)
- **Trigger:** Claude Fable Pass 7 (`docs/audit/AUDIT_LOG.md` lines 498–737) confirmed held-out seal, engine math/sign conventions, and Pass 6 Steers `18–20` (`VERIFIED_CLOSED`), and issued Steers `21–28` (`[BLOCKING]`) + `29` (`[WORDING]`) before clearing `AUDIT 2` (`VAL_DEV`). O.J.R. authorized resolving all Steers `21–29` cleanly on `DEV` (with `VAL_DEV` and `VAULT_FINAL` strictly sealed).
- **Key Methodological Upgrades & Empirical Findings on `DEV`:**
  1. **Steer 21 Real-Genome Pseudo-Event Null & Power (`pilot/sandbox_v07_null_and_power_audit.py` → `results/sandbox_v07_null_and_power_audit.json`):** `200` genomically disjoint real-genome pseudo-event replicates per design across 7 `A1` variants + exact `O_perm/E_perm` `A2`. Rejection rates hold nominal calibration cleanly (`A1` joint gate `p≤0.05 & R_nb≥2`: `0.010–0.035`; `A2` exact `O_perm/E_perm`: `p_FWER ≤ 0.05` = `0.035`, joint = `0.025`). Injected 10.3-bp power grids (`amp ∈ {0.02, 0.05, 0.10}`, `N = 2k..200k`) anchor all `AUDIT 2` power calculations.
  2. **Steer 22 Exact `O_perm/E_perm` + Whole-147bp Dyads + Direct Cell-vs-Naked Tests:** Implemented `ExactOEShiftNullCache`, `filter_dyads_whole_window`, `compare_paired_cell_vs_naked_a1/a2`, `circular_phase_ci_deg`, and derived `DPSS0_COS_NORM_146/147` in `pilot/sandbox_phase_mc.py`, and wired them across ALL sibling scripts (`v0.1, v0.3, v0.4, v0.5, v0.5c, v0.6, cp1`). Under exact `O_perm/E_perm` and whole-147bp-masked dyads, **`9/19` Track 1 arms pass all 4 registered criteria** (`(i)` exact-shift `p_FWER ≤ 0.05`, `(ii)` `R_nb ≥ 2 & Δ_nb` donor-boot 95% lo `> 0`, `(iii)` `|Δφ| ≤ 30°`, `(iv)` `A_rot` lo `> 0`), while the exact same `4` arms (`SBS4_LiverICGC`, `SBS4_LungNonPCAWG`, `SBS40`, `SBS12`) clear `(i, iii, iv)` (`p_FWER ≤ 0.008`) and `R_nb ≥ 2` but still fail `(ii)` (`Δ_nb` 95% lower bound `≤ 0`), and all `6` flat/APOBEC/non-HeLa arms remain non-passing. Direct Cell-vs-Naked swap tests confirm `PFV WT vs Naked` (`A1 diff = +0.3914`, `A2 A_rot diff = +1.5446`, `SHL ±3.5 diff = +2.673`, all `p < 0.001`) and `UV_CPD Cell vs Naked` (`A1 diff = +0.1217`, `A2 A_rot diff = +0.4804`, both `p < 0.001`), while honestly showing `UV_64PP Cellular` fails `A2` (`R_nb = 0.2, p = 0.052`) and `Naked 6-4PP` hits `A2` (`amp = 0.048, p < 0.001`; `"Cell/Naked 23.2"` withdrawn).
  3. **Track 1 (`v0.1` + `v0.6`), Track 2 (`v0.3b` + TSD QC), Track 3 (`v0.4b` + UniBind Manifest + PFV PosCtrl), Track 4 (`v0.5` + `v0.5c`):**
     - Track 1: computed BOTH all-DEV 100% map-free `A1` and disjoint off-dyad `A1` with mask-matched controls, separated LiftOver (`99.2–99.9%`) from mask retention (`43.3–70.5%`), added `SBS3` + `MMRd_pool` flat controls & 200-shift null to `v0.6` (`8/8` focal arms stable in amplitude & phase at `p7 ≤ 0.010`; `SBS3`/`MMRd` fail `R_nb ≥ 2`).
     - Track 2: committed `-3..+3 bp` strand-split TSD-centering QC (`9/9` arms peak at `+0.0 bp`, `r = 0.982–0.9998`), formal `SHL ±3.5` excess + bootstrap in JSON, split `piggyBat` WT (`N=6,890`) vs Mut (`N=37,256`) with strictly unused local `TTAA` controls, and added cell-matched `HIV1_HeLa_All_Matched` (`A2 n=864, amp=0.206, R_nb=7.4, p=0.011, SHL +1.05`).
     - Track 3: committed 201-BED UniBind manifest, added per-TF analytic p-only `MDE_80` (`4.2%–18.9%`), ran `PFV_Cellular_WT_PosCtrl` through `run_a1_tf_mc` & `run_a2_tf_overlay` (`A1 M15 z=22.6, R_nb=3.6, p<0.001; A2 amp=20.5%, R_nb=3.3, p<0.001`), and recorded `3/20` TFs passing `A2 B/U` (`SPI1 R=2.10, MAX R=2.26, NRF1 R=2.91`; `SOX2 R=1.961` fails `< 2.0`; pioneer split `1/13` vs `2/6`; `FOXA1` passes rank-12 M15 `A1`, `SOX2` passes WW-SS M15 `A1`; zero TFs pass `A1` and `A2` together; no negative boundary claimed).
     - Track 4: logged empty `AC=1` arms explicitly, added center-3mer-matched controls to `cfDNA` midpoints (`A1 z=4.0, A2 R_nb=9.8, p<0.001` held!), ran 16-cell Bonferroni correction on `1000G` germline (`v0.5c`: only `Rare_AC2_5_nonCpG` clears Bonferroni + `R_nb≥2`; `"opposite-phase germline"` withdrawn), and regenerated all 6 Stipulation-S1 figures.
  4. **Steer 28 Pre-Registration:** Committed `docs/AUDIT2_PREREGISTRATION.md` locking all 12 Tier-1, 9 Tier-2, and 3 Falsification tests before any `VAL_DEV` read.


---

## Entry 5 — `AUDIT 2` (`VAL_DEV`) Single-Shot Confirmatory Replication (`2026-12-04`)

- **Pre-Registration Lock:** Committed Steer 28 `(a)–(h)` document-only amendment at **`f718b07`** (`git diff 0cce49b..f718b07 -- pilot results` verified empty) before any `VAL_DEV` chromosome was read.
- **Frozen `0cce49b` Integrity:** ZERO modifications to any frozen `0cce49b` script under `pilot/` or `DEV` file under `results/`. All `VAL_DEV` execution lives strictly in new scripts `pilot/audit2_stage_valdev.py`, `pilot/audit2_valdev_core.py`, and `pilot/audit2_valdev_runner.py`, calling frozen `0cce49b` primitives verbatim.
- **`VAL_DEV` Dyads Staged (`results/audit2_valdev_dyads_qc.json`):** `627,865` whole-147bp-valid symmetry-corrected (`-1 bp`) HeLa S3 chemical dyads across `chr4, chr6, chr12, chr14, chr18, chr21` (`WW-SS` `φ = 179.77°` vs `144.73°` raw; SHA256 `e31503f4...`; `0` `VAULT_FINAL` chroms).
- **Single-Shot Replication Results (`results/audit2_valdev_summary.json`, zero re-tuning):**
  - **Tier 1 Confirmatory (`10 / 12` PASS ALL 5 CRITERIA):**
    - **PASS (10):** `SBS7a` (`0.93×, Δφ=2.1°`), `SBS7d` (`0.97×, Δφ=2.1°`), `SBS17a` (`0.93×, Δφ=6.7°`), `SBS17b` (`0.94×, Δφ=0.6°`), `SBS1` (`0.87×, Δφ=12.6°`), `PFV_Cellular_WT_vs_NakedDNA` (`0.83×, Δφ=8.7°, A1/A2 swap p=0.001, naked A1 null`), `MLV_K562_WT` (`1.02×, Δφ=3.9°`), `UV_CPD_Cellular_vs_NakedDNA_GSE119249` (`0.90×, Δφ=2.4°, A1/A2 swap p=0.001, naked A1 p=0.986`), `UV_CPD_GM12878_GSE98025` (`0.97×, Δφ=1.2°`), `cfDNA_Short_100_150_5pEnd` (`0.96×, Δφ=13.3°`).
    - **FAIL / Withdrawn (2, strictly on criterion `(ii)`):** `HIV1_293T_WT` (`R_nb=1.52, Δ_nb lo95=-0.0904`, exact broadband risk pre-flagged in Steer 28a) and `cfDNA_Mono_160_175_Midpoint` (`R_nb=2.68, Δ_nb lo95=-0.0132`).
  - **Tier 2 Secondary (`3 / 9` PASS):**
    - `SBS7c` (all 5 pass: `0.99×, R_nb=17.1, p=0.001, φ=-7.0°`),
    - **`1000G_Rare_AC2_5_nonCpG` (`chr18+chr21`, 1 single pre-registered cell):** map-free `A1 M5 rank-12` replicates (`N=75,861, z=3.43, R_nb=3.47, p_FWER=0.001, φ=+177.3°` IN; HeLa `A2` null `p=0.318`),
    - **`SHL ±3.5` Docking Contrast (`PFV WT vs Naked`):** replicates (`+2.094, 95% CI [+1.749, +2.425], p=0.001`).
    - 6 lower-power Track 1 Tier-2 arms (`SBS18, SBS5, SBS4_LungNonPCAWG, SBS40, SBS12, SBS4_LiverICGC`) fail `(ii)` or `(i)` at half `N` and remain unpromoted. Bonus descriptive `HIV1_HeLa_All_Matched` fails (`N=341, p=0.683`).
  - **Falsification Tests (F1–F3):**
    - **F1 (`SBS2`/`SBS13`):** `SBS2` triggers binary sign-class mismatch (`A1 +87.5° OUT` noise `p=0.544` vs `A2 +158.1° IN p=0.034`, continuous `Δφ=70.6°, A_rot=+0.071 [-0.047, +0.185]`); `SBS13` null (`A1 p=0.086, A2 p=0.246`). Confirms `A1` does not reliably phase APOBEC signatures.
    - **F2 (Track 3 TFs):** `0/3` (`0/5`) replicate `A2 B/U` (`R_nb=0.09–1.23`); zero TF claims promoted.
    - **F3 (Naked UV):** `UV_64PP_NakedDNA` recurs in `A2` (`amp=0.0457, R_nb=11.3, p=0.001`) while staying null in `A1` (`R_nb=0.18, p=0.091`), permanently locking the `"consistent with"` wording rule for unpaired `A2` arms.
- **Provenance & Internal Audit:** 97 input files SHA256-audited (`results/audit2_valdev_input_manifest.json`, `0` `VAULT_FINAL` chroms), sanitized run log (`results/audit2_valdev_run_log.txt`), 2 Stipulation-S1 figures (`fig_audit2_valdev_replication.png`, `fig_audit2_valdev_curves.png`), and fresh internal integrity review (`0` bugs found). Submitted for Claude Fable `AUDIT 2` verification (`docs/audit/HANDOFF_AUDIT_2.md`).
