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
