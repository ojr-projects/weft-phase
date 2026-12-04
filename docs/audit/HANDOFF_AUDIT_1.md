# `AUDIT 1` Handoff — Frozen `DEV` Candidate Verification (`WEFT-Phase` `v0.1`–`v0.6b`)

- **Date:** 2026-12-04
- **Track:** `weft-phase` (`WEFT-Phase` — Map-Free Generalized Rotational Chromatin Phasing & Information-Theoretic Nucleosome Geometry)
- **Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT 1`** (`AGENTS.md` §3.5)
- **Frozen `DEV` Candidate Commit:** **`029ea55`** *(superseding `v0.0` `CP1` baseline `b306b21`..`d4de9ff`; Pass 6 Steers 18–20 also remain ready for verification at `b306b21`)*
- **Held-Out Seals:** **`VAL_DEV` = SEALED (0 reads / 0 writes)** | **`VAULT_FINAL` = SEALED (0 reads / 0 writes)** | **`/home/oliver/code/WEFT` (`v1.0.0`) = READ-ONLY UNTOUCHED**

---

## 1. Executive Summary & `LAB_NOTEBOOK.md` Trajectory (`v0.0 → v0.6b`)
Following O.J.R.'s Two-Speed `SANDBOX` authorization (`17ec2b0`), we generalized beyond `WEFT v1` / `S_cross` on **`DEV` ONLY** across two fronts:
1. **Engine & Single-Window Theory (`v0.1`, `v0.2`):** Derived **`WEFT-Phase-MC`** (Kirchhoff rank-12 multi-dinucleotide Fisher-optimal projection trained **strictly on mouse `GSE82127` chemical `DEV` dyads** — 100% human-map-free in `A1` — combined with unbiased `2×2` masked-support DPSS-weighted GLS on `|t| > M`), boosting set-wise Fisher information `1.85×–2.28×` (empirical `A1` SNR gains `1.5×–3.8×` over 1-ch `WW-SS`). For single-window detection (`Claim B`), proved the exact closed-form Bayes rotational ceiling $\text{AUROC}^*_{\text{rot}}(\lambda) = 1 - \frac{1}{2}e^{-\lambda/4}$, diagnosed `~80%` of `M_acf`'s mouse MNase win as non-periodic lag-5 poly(dA:dT) slope leakage (`R(30)−R(5) = 0.5371 > M_acf 0.5205`), and demonstrated phase-marginalized `±5 bp` 1st-order Markov LLR (`0.6209` MNase / `0.6860` chem / `0.8146` yeast).
2. **4-Track Generalized Map-Free Rotational Phasing (`v0.1`, `v0.3`, `v0.4b`, `v0.5b/c`, `v0.6/v0.6b`):**
   - **Track 1 (Pan-Cancer 19-Arm Opposite-Phase Atlas + `7-mer`/`M15` Stress Test):** `13/13` significant open-WGS signatures (`3,671` deduplicated donors) predicted blind from mouse-only template within `0.8°–22.4°` (`7` Minor-OUT `~0°` incl. `SBS7`, `SBS4`, `SBS1`; `6` Minor-IN `~180°` incl. `SBS17`, `SBS18`, `SBS12`, `SBS5`, `SBS40`; `6` flat controls clean). In `v0.6`, **8/8** key signatures **strengthen** under exact `16,384`-context **`7-mer` conditioning** and hold `p_FWER = 0.001` even with **`±15 bp` (31 bp!) masked** (`SBS1`: `M15 z = 10.9`, `7m R_nb = 16.4`, `err = +10.7°`; `SBS7a`: `7m R_nb = 166.3`, `err = −3.1°`).
   - **Track 2 (Retroviral & Transposon Causal Ablation + Cryo-EM `SHL ±3.5`):** `9/9` cellular retroviral/TE arms (`PFV`, `SimianFV`, `HIV-1` WT/`SETD2-KO`/`CPSF6-KD`, `MLV`, `piggyBat`) hit `p = 0.001` at `~180°` (`A1 MC z` up to `32.8`; `MLV A2 R_nb = 46.3, err = −2.2°`), while paired **in vitro deproteinized Naked Human DNA (`N = 542,721`) collapses `240×` to zero** (`M15 z = 0.1`, `A2 R_nb = 0.29`). Rediscovered cryo-EM `SHL ±3.5` (`±36.5 bp`) twin docking spikes in `PFV`/`HIV-1`/`MLV`, absent in naked DNA and `piggyBat`.
   - **Track 3 (20-TF Bulk ChIP-seq Boundary Discovery):** Locking UniBind DAMO calls to single dominant widths with exact empirical PWMs + 1:1 score-matched unbound controls proves raw TF 10-bp periodicity (`CTCF 30.1`, `TP53 17.4`, `ESR1 10.2`, `YY1 9.3`, `CREB1 7.0`) is **100% intrinsic motif-sequence positioning (`φ_bound == φ_unbound` within `1.0°–4.1°`)**; after dividing out unbound controls and masking `|t| ≤ 15 bp`, bulk ChIP-seq has no strong excess rotational phasing (`A1 z ≤ 2.1`, `A2 B/U ≤ 2.9`).
   - **Track 4 (UV Damage/Repair, Plasma `cfDNA`, DSBs & Unmappable Human Germline):** Second causal ablation: cellular `UV CPD` (`A1 z = 10.7–11.8`, `A2 R_nb = 112.9–135.8`, `err = 0.0°–3.1°`) vs. paired Naked DNA (`A1 z = 0.6–1.3`; `Cell/Naked R_nb = 152.8, err = −3.7°`), `0h → 24h` NER repair damping, and **`UV 6-4PP` `Cell/Naked R_nb = 23.2` (`err = +6.0°`)**. Liquid-biopsy **plasma `cfDNA`** (`EE86275` `IH02`) nails opposite phases map-free: short `5′` ends (`A1 z = 9.9`, `A2 R_nb = 16.8`, `0° OUT`, `err = +7.4°`) vs. mononucleosome midpoints (`A1 z = 5.4`, `A2 R_nb = 9.8`, `180° IN`, `err = −1.5°`). **Unmappable human germline (`1000G` `DEV chr19+22`)**: opposite-phase germline chromatin detected map-free *only* by `WEFT-Phase-MC` (`Rare AC=2–5 CpG>TpG` `M10 z = 2.4, p = 0.005, φ₁₀ = −1.9° OUT` vs. `Rare non-CpG` `M5 z = 4.9 / M10 z = 4.2, p = 0.001, φ₅ = −166.3° IN, HeLa err = −13.0°`; `Common non-CpG` `M10 z = 2.9, p = 0.001, HeLa err = −4.5°`).

---

## 2. Changed & Untouched Files (Since `CP1` Snapshot `d4de9ff`)
- **Added Scripts (9):** `pilot/sandbox_phase_mc.py`, `pilot/sandbox_v01_pancancer_atlas.py`, `pilot/sandbox_v02_single_window_theory.py`, `pilot/sandbox_v03_retroviral_causal.py`, `pilot/sandbox_v04_pioneer_tfs.py`, `pilot/sandbox_v05_damage_dsb_cfdna_germline.py`, `pilot/sandbox_v05c_germline_1kgp.py`, `pilot/sandbox_v06_kmer_and_mask_robustness.py`, `pilot/sandbox_v06_plot_germline_and_kmer.py`.
- **Added Docs & Results:** `docs/DATASET_CATALOG.md`, `docs/SANDBOX_DATA_AND_THEORY_PLAN.md`, `LAB_NOTEBOOK.md`, `docs/audit/HANDOFF_AUDIT_1.md`, `results/sandbox_v01_mc_null_calibration.json`, `results/sandbox_v01_pancancer_atlas.json`, `results/sandbox_v02_single_window_theory.json`, `results/sandbox_v03_retroviral_causal.json`, `results/sandbox_v04_pioneer_tfs.json`, `results/sandbox_v05_track4_atlas.json`, `results/sandbox_v05c_germline_1kgp.json`, `results/sandbox_v06_kmer_mask_robustness.json`, and 5 new Stipulation-S1 figures below.
- **Strictly Untouched:** All `splits/*` locked split files (`VAL_DEV` & `VAULT_FINAL` sealed), all pre-SANDBOX `pilot/cp0_*.py`, `pilot/cp1_*.py`, `pilot/dsp_core.py`, `KILL_REPORT.md`, and `/home/oliver/code/WEFT` (`git status -s -uno` empty).

---

## 3. Summary of 4 Fresh Internal Code & Data Integrity Reviews (`AGENTS.md` §3.3)
Every substantial script underwent an independent clean-context subagent review before freezing:
1. **`v0.1` + `v0.2` Review (`7b385860`):** Fixed `+angle(z_bar)` sign convention in `run_a1_mapfree_mc` (critical for asymmetric `±90°` phases), added missing `.conj()` in `w_ww`, switched masked GLS weights from `w_m**2` to linear DPSS-0 `w_m` (`+31%` mouse `λ_12`), fixed LCL MNase `phi_flank_ww_mn`, hardened `FastChainLiftOver` (`bisect` score-priority, `19,658/19,658` exact vs `pyliftover`), and re-ran `v0.1` & `v0.2` cleanly.
2. **`v0.3` Review (`6fe3c453`):** Verified `T_STEP_147_HALF` half-integer parity (`max phase err = 2.84e-14°`), empirical palindrome centering (`r = 0.987–0.998`), zero held-out leaks; replaced `hash()` with `zlib.crc32()`.
3. **`v0.4b` + `v0.5b` Review (`d13c9582`):** Verified 100% empirical coordinate exactness across all parsers (`FOXA1`, `GSE119249` `218/218`, `GSE98025` `1099/1099`, `TOP2` `0.000-bp` palindrome, `cfDNA`, `1000G`, `CEPH` `50/50` 0-based, `denovo-db` `50/50` 1-based); caught & fixed imbalanced macro-block swap variance deflation `(1/n1 + 1/n0) / (1/p_n1 + 1/p_n0)` in `v0.4b` (affecting `NRF1` by `1.46×` — re-ran `v0.4b` cleanly); tightened first-line `is_held_out` guard placement in `v0.5b`.
4. **Final Pre-Freeze Sweep (`acab84e0` on `v0.5c`, `v0.6`, `v0.6b` + repo-wide):** Verified `k=3,5,7` rolling base-4 indexing (`max_diff == 0` vs brute-force), zero held-out chroms, zero secrets/AWS keys, read-only `~/code/WEFT`; removed hard-coded numbers & aligned `φ₁₀` phase errors in `v0.6_plot` and regenerated `fig_sandbox_v06`.

---

## 4. Claims-to-Artifacts Ledger & Mandatory Stipulation-S1 Plots (For O.J.R. & Fable Inspection)
| Claim / Track | Committed Script | Committed JSON Artifact | Stipulation-S1 Plot (`O.J.R. Rule 11`) |
|---|---|---|---|
| **Engine Null Calibration (`6/6` `chr22` + `0.0°` oracle)** | `pilot/sandbox_phase_mc.py` | `results/sandbox_v01_mc_null_calibration.json` | *(numerical null & synthetic oracle)* |
| **Track 1 — Pan-Cancer 19-Arm Atlas (`13/13` hits)** | `pilot/sandbox_v01_pancancer_atlas.py` | `results/sandbox_v01_pancancer_atlas.json` | `results/fig_sandbox_v01_pancancer_atlas.png` |
| **Single-Window Bayes Ceiling & `M_acf` Slope Proof** | `pilot/sandbox_v02_single_window_theory.py` | `results/sandbox_v02_single_window_theory.json` | `results/fig_sandbox_v02_single_window_theory.png` |
| **Track 2 — Retroviral Causal Ablation + `SHL ±3.5`** | `pilot/sandbox_v03_retroviral_causal.py` | `results/sandbox_v03_retroviral_causal.json` | `results/fig_sandbox_v03_retroviral_causal.png` |
| **Track 3 — 20-TF Bulk ChIP-seq Motif-Self-Periodicity** | `pilot/sandbox_v04_pioneer_tfs.py` | `results/sandbox_v04_pioneer_tfs.json` | `results/fig_sandbox_v04_pioneer_tfs.png` |
| **Track 4 — UV Causal/Repair, `cfDNA`, TOP2/SPO11** | `pilot/sandbox_v05_damage_dsb_cfdna_germline.py` | `results/sandbox_v05_track4_atlas.json` | `results/fig_sandbox_v05_track4_atlas.png` |
| **Track 4d `1000G` Germline + Track 1 `7-mer`/`M15`** | `pilot/sandbox_v05c_germline_1kgp.py`, `pilot/sandbox_v06_kmer_and_mask_robustness.py`, `pilot/sandbox_v06_plot_germline_and_kmer.py` | `results/sandbox_v05c_germline_1kgp.json`, `results/sandbox_v06_kmer_mask_robustness.json` | `results/fig_sandbox_v06_germline_and_kmer_robustness.png` |

---

## 5. Oracle-Fail Proofs & Honest Caveats (Reported Upfront)
- **Calibration & Oracle-Fail Proofs:**
  1. *Synthetic & Real-Genome Nulls (`v0.1`):* `0.0000000000°` across `M ∈ {0, 5, 10, 12, 15}` bp; `6/6` real-genome `chr22` exchangeable nulls pass (`λ_S1 ∈ [0.949, 1.043]`, `FWER ∈ [0.043, 0.055]`).
  2. *Empirical Chromatin-Ablation Oracles (`v0.3`, `v0.5b`):* Deproteinized **Naked Human DNA** collapses PFV **`240×`** (`M15 z = 24.2 → 0.1`, `A2 R_nb = 5.9 → 0.29`) and UV CPD (`A1 z = 10.7–11.8 → 0.6–1.3`, `A2 R_nb = 112.9–135.8 → 0.2–2.4`).
  3. *Motif Self-Periodicity Oracle (`v0.4b`):* Unmasked/unmatched bulk ChIP-seq produces massive false hits (`CTCF 30.1`, `TP53 17.4`, `ESR1 10.2`), which our empirical score-matched unbound control + `|t| > 15 bp` mask cleanly exposes as intrinsic motif positioning (`φ_b == φ_u` within `1°–4°`, `B/U R_nb = 0.3–0.5`).
  4. *Broadband / Slope-Leakage Oracles (`v0.2`, `v0.5b`):* Pure non-periodic slope `R(30) − R(5) = 0.5371` beats `M_acf` (`0.5205`) on MNase; `SPO11` `A1` has `WW z = 22.5 >> MC z = 5.3` with flat `R_nb = 0.46 → 0.24` (`P* = 10.6 bp`), flagging a broad AT-rich PRDM9 hill rather than narrowband 10.3-bp phasing.
- **Transparent Caveats Logged for Fable:** (a) `v0.5c` `1000G` germline ran on 2 `DEV` chroms (`chr19+chr22`, `N_thin = 44.8k` rare CpG / `88.5k` rare non-CpG) and stores `M=5` `φ_pred` under legacy key `"phi_pred_A1_M12_MC_deg"` (`phase_err_deg` is vs. `M=5`; vs. `M=10` it is `−10.9°` rare / `+3.3°` common); (b) `v0.5b` mouse `SPO11` omits `mm9` RepeatMasker (`umap + ~TRF` only); (c) `v0.5b` `paired_cellular_vs_naked` is descriptive `R_nb` + phase (no separate swap `p`); (d) `v0.4b` `A2` macro-block swap `p` responds to translational `core/edge` differences when `R_nb < 2`, so every Track 3 gate MUST enforce joint `(R_nb >= 2.0 AND p <= 0.05)`.

---

## 6. Copy-Paste Prompt for Claude Fable (`AUDIT 1` — `DEV` Candidate Freeze)
```text
AUDIT 1 (WEFT-Phase DEV Candidate Freeze — commit 029ea55): Please review docs/audit/HANDOFF_AUDIT_1.md, AUDIT_STATE.md, LAB_NOTEBOOK.md, and our frozen DEV scripts/JSONs/Stipulation-S1 plots (pilot/sandbox_*.py, results/sandbox_v01..v06*.json, results/fig_sandbox_v01..v06*.png), plus verify Pass 6 Steers 18–20 at b306b21.
Focus your statistical & methodological audit on: (1) strict VAL_DEV & VAULT_FINAL seal compliance across all scripts, (2) WEFT-Phase-MC rank-12 masked-GLS math, sign conventions, and chr22 exchangeable null calibration, (3) single-window Bayes ceiling & M_acf slope-leakage proof (v0.2), (4) Track 1 (19-arm + 7-mer/M15), Track 2 (PFV/HIV/MLV vs naked DNA + SHL ±3.5), Track 3 (20-TF negative boundary), and Track 4 (UV causal/repair, cfDNA opposite phases, 1000G germline opposite phases).
Log your pass in docs/audit/AUDIT_LOG.md, tagging each steer [BLOCKING] or [WORDING], and state clearly whether we are cleared to advance to AUDIT 2 (VAL_DEV replication) and which exact arms/pre-registered thresholds should replicate on VAL_DEV!
Note: VAL_DEV and VAULT_FINAL have NOT been touched and remain sealed pending your AUDIT 1 sign-off and O.J.R.'s authorization.
```
