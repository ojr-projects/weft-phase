# Masked Local Physical Prediction Benchmark (`DEV`-Only Report)

> **Programmatically generated from committed JSON artefacts** (`0` hand-typed numbers; git `891d9a727d99`; split lock SHA256 `d2a6564ff6945197`; frozen spec SHA256 `b7f2a0c0663a086d`). Strictly `DEV`-only (`hg38` `11` autosomes excluding `chr21`, mitosis excluded from primary; `sacCer3` `8` odd chroms strictly labelled `calibration_and_cross_species_transfer_only`).

> **Mandatory `Stipulation-S1` Visual Inspection Request (`AGENTS.md` Rule 11):** O.J.R., please inspect both newly rendered `Stipulation-S1` PNG plots before closing any alignment or deployment verdict: [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png) and [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png).

## 1. Executive Decisions (`08` §7 Mapping)

| Deployment Geometry / Question | Decision | Key Empirical Evidence (`hg38 DEV` Interphase Distal Noncoding, `Y = [−20, +20]` bp) |
|---|---|---|
| `Full` (`m = 0`) local predictor | **`PASS`** | `G_0 = +50.55 × 10⁻³` (`95%` CI `[+46.43, +55.36]`), `n = 76,426` loci (`7,469` `100-kb` blocks) |
| **`H12` (`m = 12`, Primary) vs strongest nuisance** | **`PASS`** | `G_12 = +44.60 × 10⁻³` (`95%` CI `[+40.81, +48.48]` vs `B_local`; `+47.52 × 10⁻³` vs `B_support`), retention `88.2%` |
| `H12` incremental vs `flex_pos_ws` | **`COMPACT_DESCRIPTION_ONLY`** | `F_R − flex_pos_ws = −99.32 × 10⁻³` (`95%` CI `[−104.44, −94.67]`; `flex_pos_ws` gain `+143.92 × 10⁻³`, rank `74/74`) |
| Local `|ΔR₁|` confidence calibration (`H12`) | **`PASS`** | Continuous slope `0.858`, individual-locus RMS `0.2459` (var `0.011043`), complex MSE reduction `+43.31 × 10⁻³` |

## 2. Stage-1 Outcome-Blind Feasibility, Attrition, ACF & Schur Power

- **Human Primary (`hg38 DEV` Interphase Distal Noncoding `>= 2 kb` from genes):** `2,872,388` raw `512-bp` grid points → `1,068,922` distal NC → `230,595` paired (`Full..H25`) valid geometry → **`76,426` non-empty `Y = [−20, +20]` bp** (`154,169` empty = **`66.86%`** explicit empty fraction; `410,880` dyads) across **`7,469` `100-kb` blocks**. Spatial ACF sum (`>= 512 bp`) = `0.000751`, yielding **`N_eff,dev = 76,311.4`** (**clears `>= 5,000` floor = `True`**).
- **Yeast Calibration & Transfer Panel (`sacCer3 DEV` `GSE97290` `H3Q85C`, `calibration_and_transfer_only`):** `10,419` raw grid → `9,773` paired valid → `9,681` non-empty (`0.94%` empty; `57` `100-kb` blocks; `322,250` dyads).
- **Human Coding Panels (Outcome-Blind):** `Strict CDS` `9,021` non-empty (`3,862` blocks; mean `[c-73,c+73]` CDS overlap `100.0%`); `Exon_replay` (`93 bp`) `9,163` (`3,838` blocks); `Real_holes` `8,220` (`3,477` blocks).
- **Full-Cohort `Real_holes` Schur Choice Information (`§5.2`, `n = 22,574` sets, `4,862` blocks, `df = 2`, `NCP = 9.6347`):** Raw units `λ_min = 192.77`, `cond = 1.008`, `MDE_80 = 0.2236`; training-SD standardized (`SD = 0.1118`) `λ_min = 15418.78`, `MDE_80 = 0.0250`, power at `OR = 1.05` (`log 1.05 = 0.0488`) = `100.0%`.

## 3. Paired Masked Geometry Sweep (`Full` → `H25`, Family `F`)

Visualized in panels `a`–`c` of [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png).

| Arm (`m` bp) | Human Equal-Block `G_m` (`×10⁻³`, `95%` CI) | Human Count-Wt (`×10⁻³`) | Frozen Full-Fit (`×10⁻³`) | Paired Loss `G_0−G_m` (`×10⁻³`) | Retention `G_m/G_0` (`95%` CI) | Abs / Base `ΔLL` vs Full (`×10⁻³`) | Yeast Cal `G_m` (`×10⁻³`, Ret) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Full` | `+50.55 × 10⁻³` `[+46.43, +55.36]` | `+72.41 × 10⁻³` | `+50.55 × 10⁻³` | `+0.00 × 10⁻³` | 100.0% (`[100.0%, 100.0%]`) | `+0.00 × 10⁻³` / `+0.00 × 10⁻³` | `+27.79 × 10⁻³` (`100.0%`) |
| `H5` | `+48.28 × 10⁻³` `[+43.77, +52.23]` | `+69.15 × 10⁻³` | `+46.95 × 10⁻³` | `+2.27 × 10⁻³` | 95.5% (`[92.7%, 98.1%]`) | `−2.11 × 10⁻³` / `+0.16 × 10⁻³` | `+30.36 × 10⁻³` (`109.2%`) |
| `H10` | `+45.95 × 10⁻³` `[+41.71, +50.12]` | `+65.92 × 10⁻³` | `+42.53 × 10⁻³` | `+4.60 × 10⁻³` | 90.9% (`[87.0%, 95.2%]`) | `−4.43 × 10⁻³` / `+0.17 × 10⁻³` | `+31.09 × 10⁻³` (`111.8%`) |
| `H12` | `+44.60 × 10⁻³` `[+40.81, +48.48]` | `+64.23 × 10⁻³` | `+40.13 × 10⁻³` | `+5.95 × 10⁻³` | 88.2% (`[84.1%, 92.6%]`) | `−5.91 × 10⁻³` / `+0.04 × 10⁻³` | `+31.37 × 10⁻³` (`112.9%`) |
| `H15` | `+42.13 × 10⁻³` `[+38.42, +46.03]` | `+60.34 × 10⁻³` | `+35.50 × 10⁻³` | `+8.42 × 10⁻³` | 83.3% (`[78.8%, 87.9%]`) | `−8.74 × 10⁻³` / `−0.32 × 10⁻³` | `+31.33 × 10⁻³` (`112.7%`) |
| `H20` | `+35.70 × 10⁻³` `[+32.16, +39.50]` | `+51.70 × 10⁻³` | `+22.78 × 10⁻³` | `+14.85 × 10⁻³` | 70.6% (`[65.8%, 75.9%]`) | `−15.42 × 10⁻³` / `−0.57 × 10⁻³` | `+29.90 × 10⁻³` (`107.6%`) |
| `H25` | `+32.99 × 10⁻³` `[+29.72, +36.44]` | `+48.14 × 10⁻³` | `+14.89 × 10⁻³` | `+17.56 × 10⁻³` | 65.3% (`[59.8%, 70.5%]`) | `−18.72 × 10⁻³` / `−1.15 × 10⁻³` | `+29.86 × 10⁻³` (`107.4%`) |

## 4. Direct Assay-Leakage Checks (`§4.4`), Family `M`, Replicates & Specificity

| Control / Sensitivity (`hg38 DEV` Interphase Distal Noncoding) | `n` Loci (`Blocks`) | Equal-Block `ΔLL` (`×10⁻³`, `95%` CI) | Count-Weighted (`×10⁻³`) | Notes |
|---|---:|---:|---:|---|
| Inside-hole `Y = [−10, +10]` bp (`Full`) | `41,868` (`6,851`) | `+49.13 × 10⁻³` `[+43.96, +54.58]` | `+75.59 × 10⁻³` | 21-bp strictly inside H12 hole |
| Inside-hole `Y = [−10, +10]` bp (`H12`) | `41,868` (`6,851`) | `+42.27 × 10⁻³` `[+37.80, +47.50]` | `+66.53 × 10⁻³` | Retention 86.0% |
| Wide `Y = [−30, +30]` bp (`H12`) | `107,120` (`7,743`) | `+37.58 × 10⁻³` `[+34.07, +40.67]` | `+56.49 × 10⁻³` | Retention 81.0% |
| Grid-origin `+256 bp` shift (`H12`) | `76,693` (`7,471`) | `+44.92 × 10⁻³` `[+40.90, +48.89]` | `+64.31 × 10⁻³` | Retention 91.2% |
| Cleavage-context union `Y±10` (`±24 bp`, prod floor) | `8,494` (`4,705`) | `+30.10 × 10⁻³` `[+19.81, +37.62]` | `+56.63 × 10⁻³` | Prediction of reported chemical positions |
| Cleavage-context union `Y±20` (`±34 bp`, short-tract) | `15,289` (`6,035`) | `+27.18 × 10⁻³` `[+21.41, +32.91]` | `+42.73 × 10⁻³` | Prod pass 0/15289 |
| Kernel `σ = 0.50 bp` (`H12`) | `76,426` (`7,469`) | `+44.87 × 10⁻³` `[+40.97, +49.56]` | `+64.61 × 10⁻³` | Sharper PSF sensitivity |
| Kernel `σ = 1.50 bp` (`H12`) | `76,426` (`7,469`) | `+43.85 × 10⁻³` `[+40.13, +48.47]` | `+62.93 × 10⁻³` | Broader PSF sensitivity |
| Kernel `+1 bp` export error (`H12`) | `76,426` (`7,469`) | `+30.15 × 10⁻³` `[+26.87, +33.96]` | `+43.48 × 10⁻³` | Deliberate +1 bp shift |
| Family `F` `H12` (paired `F` vs `M` cohort) | `7,571` (`4,973`) | `+37.32 × 10⁻³` `[+29.33, +46.71]` | `+63.22 × 10⁻³` | Fixed evidence on paired M subset |
| Family `M` `H12` nested (`M_R` vs `M_B_env`) | `7,571` (`4,973`) | `+41.67 × 10⁻³` `[+33.50, +52.13]` | `+69.14 × 10⁻³` | Clip-M y20 pass 0/7646 |
| Replicate 1 `GSM8968767` (`H12`) | `48,759` (`7,048`) | `+37.68 × 10⁻³` `[+33.18, +41.52]` | `+50.30 × 10⁻³` | Independent biological replicate 1 |
| Replicate 2 `GSM8968768` (`H12`) | `46,127` (`7,001`) | `+57.49 × 10⁻³` `[+52.54, +62.31]` | `+73.38 × 10⁻³` | Independent biological replicate 2 |
| Clipped-to-`F` Family `M` (`Y±10`, `H12`) | `4,161` (`3,297`) | `+33.75 × 10⁻³` `[+22.46, +45.28]` | `+71.30 × 10⁻³` | Paired `F` = `+32.76 × 10⁻³` |

- **Label Discipline (`§4.4`):** Because no independent naked-DNA `H4S47C` cleavage-bias control is staged, all human gains retain the explicit label **"prediction of reported chemical positions"**.
- **Simultaneous `94`-Frequency Specificity (`H12`):** Target `10.30 bp = +39.88 × 10⁻³`, peak `10.192 bp` (`+41.45 × 10⁻³`), `10.8 bp` rival = `+4.98 × 10⁻³`, best off-band `9.908bp` (`+22.32 × 10⁻³`), simultaneous block-resampled margin = `+17.55 × 10⁻³` (`95%` CI `[+9.24, +24.28]`).
- **Repeated `>= 100 kb` Matched Reassignment Nulls (`n = 5`):** `Full` mean = `−0.02 × 10⁻³` (FP = `0/5`); `H12` mean = `+0.01 × 10⁻³` (FP = `1/5`).
- **Empirical Replicate Overdispersion (`§5.2` bullet 3):** Human `rep1` vs `rep2` overall `φ = 2.2414` (median implied `n_sat = 7.4`); Yeast `rep1` vs `rep2` overall `φ = 1.2386` (`n_sat = 109.7`).

## 5. Local `|ΔR₁|` Calibration & Joint Outer-Fold `T_XY` vs `T_XX` Transport

Visualized in [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png).

| Arm (`hg38 DEV` NC / `sacCer3 DEV` Cal) | Octamer Overlap (`d = 0`) | Human `T_XY` `ΔLL` (`×10⁻³`, `95%` CI) | Human `T_XX` `R²` (`×10⁻³`) | Human `§7` Status | Yeast `T_XY` `ΔLL` (`×10⁻³`) | Yeast `T_XX` `R²` (`×10⁻³`) |
|---|---:|---:|---:|---|---:|---:|
| `L12` | `100.0%` | `+21.05 × 10⁻³` `[+18.08, +23.71]` | `+0.17 × 10⁻³` | `BOTH_POSITIVE` | `+16.44 × 10⁻³` | `+1.29 × 10⁻³` |
| `R12` | `100.0%` | `+23.53 × 10⁻³` `[+21.07, +26.19]` | `+0.17 × 10⁻³` | `BOTH_POSITIVE` | `+15.56 × 10⁻³` | `+1.30 × 10⁻³` |
| `Joint12` | `100.0%` | `+44.28 × 10⁻³` `[+40.41, +48.05]` | — | `JOINT_CHECK` | `+31.18 × 10⁻³` | — |
| `Remote_L_60` | `77.1%` | `+11.63 × 10⁻³` `[+9.74, +13.49]` | `−0.02 × 10⁻³` | `REOPEN_SPECIFIC_CONTEXT` | `+9.02 × 10⁻³` | `+0.29 × 10⁻³` |
| `Remote_R_60` | `77.1%` | `+14.07 × 10⁻³` `[+11.87, +16.08]` | `+0.05 × 10⁻³` | `REOPEN_SPECIFIC_CONTEXT` | `+9.37 × 10⁻³` | `+0.54 × 10⁻³` |
| `Remote_L_73` | `50.0%` | `+4.04 × 10⁻³` `[+2.63, +5.22]` | `−0.02 × 10⁻³` | `REOPEN_SPECIFIC_CONTEXT` | `+3.96 × 10⁻³` | `+0.63 × 10⁻³` |
| `Remote_R_73` | `50.0%` | `+4.91 × 10⁻³` `[+3.57, +6.18]` | `+0.02 × 10⁻³` | `REOPEN_SPECIFIC_CONTEXT` | `+3.07 × 10⁻³` | `+0.73 × 10⁻³` |
| `Remote_L_90` | `14.6%` | `−0.00 × 10⁻³` `[−0.14, +0.12]` | `−0.01 × 10⁻³` | `HOLD` | `+0.31 × 10⁻³` | `+0.52 × 10⁻³` |
| `Remote_R_90` | `14.6%` | `+0.00 × 10⁻³` `[−0.11, +0.12]` | `−0.01 × 10⁻³` | `HOLD` | `+0.06 × 10⁻³` | `+0.88 × 10⁻³` |

### Empirical Individual-Locus `|ΔR₁|` Moments (`H12`, `08` §3 & §5.2)

- **Human `hg38 DEV` Distal NC `H12`:** equal-locus `|ΔR₁|` RMS = `0.24592` (var = `0.0110430`), dyad-weighted RMS = `0.24701`, calibration slope = `0.858`, orthogonal = `−0.00278`, complex MSE reduction = `+43.31 × 10⁻³`, `mean |R₂,obs| = 0.9519`.
- **Human `Strict CDS` `H12`:** equal-locus `|ΔR₁|` RMS = `0.18017` (var = `0.0064275`), dyad-weighted RMS = `0.18124`, calibration slope = `0.857`, orthogonal = `+0.00063`, complex MSE reduction = `+23.21 × 10⁻³`, `mean |R₂,obs| = 0.9573`.
- **Yeast `sacCer3 DEV` Cal `H12`:** equal-locus `|ΔR₁|` RMS = `0.20829` (var = `0.0080318`), dyad-weighted RMS = `0.20982`, calibration slope = `0.861`, orthogonal = `−0.02466`, complex MSE reduction = `+31.30 × 10⁻³`, `mean |R₂,obs| = 0.2940`.

## 6. Human Coding Panels, Cross-Species Transfer & Real-Genome Broken Oracles

- **Human `Strict CDS` `Full`:** `n = 9,021` (`3,862` blocks), equal-block `ΔLL = +24.96 × 10⁻³` (`95%` CI `[+19.19, +30.82]`), count-weighted `+32.66 × 10⁻³`.
- **Human `Strict CDS` `H12`:** `n = 9,021` (`3,862` blocks), equal-block `ΔLL = +25.31 × 10⁻³` (`95%` CI `[+19.09, +31.71]`), count-weighted `+32.86 × 10⁻³`.
- **Human `Strict CDS` `H12 flex_pos_ws`:** `n = 9,021` (`3,862` blocks), equal-block `ΔLL = +147.34 × 10⁻³` (`95%` CI `[+133.39, +160.00]`), count-weighted `+196.90 × 10⁻³`.
- **Human `Exon_replay` (`93 bp`):** `n = 9,163` (`3,838` blocks), equal-block `ΔLL = +5.52 × 10⁻³` (`95%` CI `[+2.19, +8.59]`), count-weighted `+7.04 × 10⁻³`.
- **Human `Real_holes` (outcome-blind union):** `n = 8,220` (`3,477` blocks), equal-block `ΔLL = +28.97 × 10⁻³` (`95%` CI `[+22.07, +35.90]`), count-weighted `+42.47 × 10⁻³`.
- **Transfer `yeast_to_human_Full`:** frozen rotation + target nuisance = `+50.41 × 10⁻³` (`95%` CI `[+47.59, +53.67]`); fully frozen transfer = `+50.38 × 10⁻³` (`95%` CI `[+47.52, +53.68]`).
- **Transfer `yeast_to_human_H12`:** frozen rotation + target nuisance = `+45.99 × 10⁻³` (`95%` CI `[+43.07, +49.16]`); fully frozen transfer = `+45.90 × 10⁻³` (`95%` CI `[+42.90, +49.12]`).

- **Real-Genome Broken-Oracle Receipts (`§6`):** `6/6 PASS` — `1_feature_leakage`=`True`; `2_noise_optimization`=`True`; `3_fold_embargo_leakage`=`True`; `4_export_shift_0bp`=`True`; `5_coding_frame_shuffle`=`True`; `6_shared_vs_moving_mismatch`=`True`.

## 7. Claims-to-Artifacts Ledger (`AGENTS.md` Rule 11)

| Deliverable / Role | Repository Path | SHA256 (`16`-hex) | Size |
|---|---|---|---|
| Masked Local Projector Engine | [`investigations/latent_nucleosome/masked_local_projector.py`](../../investigations/latent_nucleosome/masked_local_projector.py) | `9ed6e7ad6af769a2` | `31.9 KB` |
| Masked Local Models & Moments Engine | [`investigations/latent_nucleosome/masked_local_models.py`](../../investigations/latent_nucleosome/masked_local_models.py) | `c14c224cf47aa59c` | `52.9 KB` |
| WP2 Contract & Adversarial Test Suite | [`tests/test_lnc_masked_local_contracts.py`](../../tests/test_lnc_masked_local_contracts.py) | `3062eca58a8a82dc` | `35.4 KB` |
| Stage-1 & Stage-2 Benchmark Runner | [`investigations/latent_nucleosome/run_masked_local_benchmark.py`](../../investigations/latent_nucleosome/run_masked_local_benchmark.py) | `52b87f139f20a811` | `75.8 KB` |
| Stipulation-S1 Plotter & Report Writer | [`investigations/latent_nucleosome/plot_masked_local_stipulation_s1.py`](../../investigations/latent_nucleosome/plot_masked_local_stipulation_s1.py) | `f4882e23cc9428f1` | `44.8 KB` |
| Stage-1 Frozen Spec & Feasibility JSON | [`results/latent_nucleosome/masked_local/frozen_spec_and_feasibility.json`](../../results/latent_nucleosome/masked_local/frozen_spec_and_feasibility.json) | `b7f2a0c0663a086d` | `9.0 KB` |
| Stage-2 Full-DEV Benchmark JSON | [`results/latent_nucleosome/masked_local/masked_local_dev_benchmark.json`](../../results/latent_nucleosome/masked_local/masked_local_dev_benchmark.json) | `acbc62c42c502fa8` | `424.5 KB` |
| Compact De-Identified OOF Summary JSON | [`results/latent_nucleosome/masked_local/oof_summary_deidentified.json`](../../results/latent_nucleosome/masked_local/oof_summary_deidentified.json) | `8ac5400a27bd7397` | `774.2 KB` |
| **Stipulation-S1 Plot 1:** Masked Physical Prediction | [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_masked_physical_prediction.png) | `b8c70c9511b46c55` | `717.9 KB` |
| **Stipulation-S1 Plot 2:** Local Concentration & T_XY/T_XX Transport | [`results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png`](../../results/latent_nucleosome/masked_local/stipulation_s1_lnc_local_concentration_and_transport.png) | `ce3bc5bc393aec3a` | `641.4 KB` |
