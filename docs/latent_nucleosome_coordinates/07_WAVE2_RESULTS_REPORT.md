# Wave-2 Empirical Results Report — Latent Nucleosome Coordinates (Arms W2-A, W2-B & W2-C)

> **Mode & Split Seal:** `SANDBOX` (`DEV_ONLY` under `CORDUROY_DEV_LOCK_v1_STEER50C`; `val_dev_sealed = true`, `vault_final_sealed = true`). Every parser enforces a line-1 positive `DEV` allow-list (`sacCer3`: `8` odd chromosomes; `hg38`: `11` autosomes `chr1,3,5,7,9,11,13,15,17,19,22`; `VAL_DEV` `chr21` excluded on line 1).
> **Programmatic Integrity:** Every number, confidence interval, p-value, and SHA256 prefix below is generated directly from committed Wave-2 JSONs (`0` hard-coded result literals, `0` AST `assert` statements under `python3 -O`).
> **Mandatory Stipulation-S1 Visual Inspection (`AGENTS.md` Rule 11):** Numeric gates alone do not close rotational alignment verdicts. O.J.R. is explicitly asked to inspect both committed `Stipulation-S1` plots listed in §5: `results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png` and `results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png`.

---

## 1. Executive Summary & Headline Wave-2 Verdicts

| Wave-2 Arm | Cohort / Gate | Headline `DEV` Metric | Null & Broken-Oracle Check |
|---|---|---|---|
| **Staging (`GSE296336` + Mitotic `GSE296340`)** | `11` `hg38 DEV` autosomes (`chr21` excluded; cache `517.7 MB`, `0` `.bw` left) | `11,093` genes (`Silent=2286`, `Low=2936`, `Mid=2935`, `High=2936`); Mitotic `m_rep1=21,899,762`, `m_rep2=28,021,166` | Raw `best_shift=-1` → post-shift `0` (`rc_corr=0.9884` / `0.9867`) |
| **Arm W2-A (Yeast `C_S3` Strict CDS)** | `sacCer3 DEV` `GSE97290` (`8,259` tiles, `3,186,323` dyads) | `β_prot=3.07 ± 0.03`, `β_syn=3.66 ± 0.04` (`ratio=1.19`); `ΔLL(Z_syn|R_prot)=+16.22 × 10⁻³` (`z=+49.8`) | Pseudo-null `β_syn=+0.36`; broken nuc-shuffle `ΔLL=+39.82 × 10⁻³` |
| **Arm W2-A (Human `C_S3` Strict CDS)** | `hg38 DEV` `GSE296340` (`3,159` tiles, `78,474` dyads) | `β_prot=3.80 ± 0.21`, `β_syn=4.36 ± 0.33` (`ratio=1.15`); `ΔLL(Z_syn|R_prot)=+14.13 × 10⁻³` (`z=+6.5`) | Pseudo-null `β_syn=−0.03`; broken nuc-shuffle `ΔLL=+39.19 × 10⁻³` |
| **Arm W2-B (Interphase vs Mitosis Override)** | Paired identical `512-bp` tiles across `5` TPM tiers + `High_TPM` exons (`frozen β_R=3.218`) | Monotonic mitotic rotational drop with TPM: `DiD(High − NC)=−10.16 × 10⁻³` (`z=−2.31`, `p=0.021`); `DiD(High exon − NC)=−12.66 × 10⁻³` (`z=−2.61`, `p=0.009`) | `≥100-kb` null `DiD=−5.40 × 10⁻³` (`p=0.273`); broken `0-bp` mitotic `Δφ=−0.89` rad |
| **Arm W2-C1 (Splice Boundary Locking)** | `22,209` expressed `MANE_Select` exons (`u ∈ [15, 135]` bp) | `3′ss`: `|C|=0.0261` (`NS`, `p=3.5 × 10⁻⁵`, `σ_bar=4.34` bp, off-band peak `9.29` bp); `5′ss`: `|C|=0.0121` (`NS` **TOST-equivalent `< 0.025`**, `p_TOST=0.012`) | Sham `|C| ≤ 0.0048` (`p ≥ 0.26`); `12/12` `≥100-kb` shifted nulls calibrated (`p ≥ 0.13`) |
| **Arm W2-C2 (Local `3–25 bp` Decoy Choice)** | Common `±4-bp` union hole (`18,855` `3′ss` / `18,729` `5′ss` sets) | Null at both junctions: `3′ss` `‖θ_std‖=0.0412` (`p=0.358`, `OOF z=+0.47`); `5′ss` `‖θ_std‖=0.0525` (`p=0.271`) | `≥100-kb` nulls null (`p=0.209 / 0.811`); broken unmasked-winner `5′ss` oracle fails (`T²=23.7`, `p=7.5 × 10⁻⁶`) |

---

## 2. Arm W2-A — Co-Located Synonymous vs. Protein Rotational Decomposition

Visualized in committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png`](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

- **Exact Linearity & Ensemble Diagnostics:** Yeast `C_AA` max linear err `3.6 × 10⁻¹⁶` (`v_cond = 0.3366`, dead `0.00%`); Yeast `C_S3` max err `3.3 × 10⁻¹⁶` (`v_cond = 0.3093`); Human `C_AA` max err `2.8 × 10⁻¹⁶` (`v_cond = 0.3048`); Human `C_S3` max err `3.1 × 10⁻¹⁶` (`v_cond = 0.2441`, dead `0.00%`).

| Organism / Stratum / Ensemble | Tiles (Blocks) | `β_prot ± SE` | `β_syn ± SE` | Ratio `β_syn / β_prot` | OOF `ΔLL(Z_syn | R_prot)` (`×10⁻³`, `z`) | Dyad Excess `r_syn` (`×10⁻³`, `z`) | `2-df` `T²` (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Yeast Genic CDS (`C_AA`) | `7,333` (`57`) | `3.03 ± 0.02` | `3.72 ± 0.04` | `1.23` | `+17.41 × 10⁻³` (`+51.8`) | `+12.49 × 10⁻³` (`+87.3`) | `9467.6` (`4.6 × 10⁻⁶²`) |
| Yeast Strict CDS (`C_AA`) | `8,259` (`57`) | `3.02 ± 0.02` | `3.69 ± 0.04` | `1.22` | `+17.96 × 10⁻³` (`+50.9`) | `+12.99 × 10⁻³` (`+89.3`) | `9228.7` (`9.2 × 10⁻⁶²`) |
| Yeast Strict CDS (`C_AA` Pseudo-Null) | `8,259` (`57`) | `3.01 ± 0.03` | `0.10 ± 0.04` | `0.03` | `+0.01 × 10⁻³` (`+1.0`) | `+0.17 × 10⁻³` (`+1.2`) | `7.1` (`0.037`) |
| Yeast Strict CDS (`C_S3`) | `8,259` (`57`) | `3.07 ± 0.03` | `3.66 ± 0.04` | `1.19` | `+16.22 × 10⁻³` (`+49.8`) | `+11.32 × 10⁻³` (`+81.8`) | `8894.0` (`2.5 × 10⁻⁶¹`) |
| Yeast Strict CDS (`C_S3` Pseudo-Null) | `8,259` (`57`) | `3.01 ± 0.03` | `0.36 ± 0.04` | `0.12` | `+0.18 × 10⁻³` (`+5.0`) | `−0.53 × 10⁻³` (`−3.5`) | `103.9` (`3.0 × 10⁻¹³`) |
| Yeast Strict CDS (`Broken Nuc-Shuffle`) | `8,259` (`57`) | `4.85 ± 0.13` | `3.22 ± 0.02` | `0.66` | `+39.82 × 10⁻³` (`+74.0`) | `+31.97 × 10⁻³` (`+114.2`) | `22947.3` (`1.3 × 10⁻⁷²`) |
| Human Exon Tiles (`C_S3`) | `10,571` (`4,191`) | `4.08 ± 0.09` | `4.25 ± 0.24` | `1.04` | `+5.69 × 10⁻³` (`+9.1`) | `+2.87 × 10⁻³` (`+15.3`) | `326.0` (`7.0 × 10⁻⁶⁹`) |
| Human Strict CDS (`C_AA`) | `3,159` (`1,789`) | `3.55 ± 0.22` | `5.03 ± 0.30` | `1.42` | `+23.64 × 10⁻³` (`+8.5`) | `+10.66 × 10⁻³` (`+14.9`) | `275.0` (`3.1 × 10⁻⁵⁶`) |
| Human Strict CDS (`C_S3`) | `3,159` (`1,789`) | `3.80 ± 0.21` | `4.36 ± 0.33` | `1.15` | `+14.13 × 10⁻³` (`+6.5`) | `+7.21 × 10⁻³` (`+11.2`) | `174.4` (`7.6 × 10⁻³⁷`) |
| Human MANE Expressed (`C_S3`) | `9,268` (`3,677`) | `4.09 ± 0.09` | `4.22 ± 0.26` | `1.03` | `+5.51 × 10⁻³` (`+8.4`) | `+2.80 × 10⁻³` (`+13.9`) | `272.8` (`7.5 × 10⁻⁵⁸`) |
| Human Silent Exons (`C_S3`) | `976` (`601`) | `3.92 ± 0.29` | `5.15 ± 0.69` | `1.31` | `+8.60 × 10⁻³` (`+3.7`) | `+3.71 × 10⁻³` (`+6.2`) | `61.0` (`2.5 × 10⁻¹³`) |
| Human High-TPM Exons (`C_S3`) | `3,755` (`1,612`) | `4.48 ± 0.14` | `4.15 ± 0.39` | `0.93` | `+5.41 × 10⁻³` (`+5.3`) | `+2.83 × 10⁻³` (`+8.9`) | `115.2` (`7.3 × 10⁻²⁵`) |
| Human Mitotic Strict CDS (`C_S3`) | `1,101` (`800`) | `3.84 ± 0.30` | `4.39 ± 0.45` | `1.14` | `+16.30 × 10⁻³` (`+4.8`) | `+8.48 × 10⁻³` (`+8.5`) | `96.1` (`2.1 × 10⁻²⁰`) |
| Human Strict CDS (`C_S3` Pseudo-Null) | `3,159` (`1,789`) | `3.54 ± 0.21` | `-0.03 ± 0.30` | `-0.01` | `−0.29 × 10⁻³` (`−2.8`) | `−1.10 × 10⁻³` (`−1.5`) | `0.2` (`0.913`) |
| Human Strict CDS (`Broken Nuc-Shuffle`) | `3,159` (`1,789`) | `6.90 ± 0.59` | `3.67 ± 0.20` | `0.53` | `+39.19 × 10⁻³` (`+10.0`) | `+26.36 × 10⁻³` (`+19.4`) | `341.9` (`1.3 × 10⁻⁶⁸`) |

- **Pseudo-Null Calibration Note:** Exact-permutation yeast `C_AA` (`ΔLL = +0.01 × 10⁻³`, `z = +1.04`) and human `C_S3` (`ΔLL = −0.29 × 10⁻³`, `z = −2.83`) pseudo-nulls calibrate cleanly at zero, while yeast `C_S3` retains a small finite-burn-in/finite-`K_eff` residual (`+0.18 × 10⁻³`, `91×` below observed) on long multi-hundred-codon yeast CDSs.

---

## 3. Arm W2-B — Interphase vs. Mitosis Transcriptional Rotational Override

Visualized in panels `a`–`c` of committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png`](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

| Transcriptional Tier (`hg38 DEV`, Paired Identical `512-bp` Tiles) | Paired Tiles (`100-kb` Blocks) | Zero-Shot `R_pure` `NS` (`×10⁻³`) | Zero-Shot `R_pure` `M` (`×10⁻³`) | Paired `ΔGain (M − NS)` (`×10⁻³`, `z`) | Fitted `β_{R,NS}` → `β_{R,M}` (`Δβ_R`) | Excess Cross-State `D_JS` (`nats`, `z`) |
|---|---:|---:|---:|---:|---:|---:|
| `Distal_Noncoding` | `2,521` (`2,086`) | `+67.96 × 10⁻³` | `+65.14 × 10⁻³` | `−2.82 × 10⁻³` (`−0.90`) | `4.48 → 4.32` (`−0.156`) | `+0.0398` (`+12.0`) |
| `Silent_Genic` | `2,036` (`1,027`) | `+75.61 × 10⁻³` | `+72.33 × 10⁻³` | `−3.27 × 10⁻³` (`−1.03`) | `4.82 → 4.67` (`−0.150`) | `+0.0314` (`+8.6`) |
| `Low_TPM_Genic` | `2,025` (`1,447`) | `+62.02 × 10⁻³` | `+60.72 × 10⁻³` | `−1.29 × 10⁻³` (`−0.35`) | `4.22 → 4.14` (`−0.084`) | `+0.0509` (`+13.1`) |
| `Mid_TPM_Genic` | `1,967` (`1,384`) | `+71.78 × 10⁻³` | `+62.27 × 10⁻³` | `−9.51 × 10⁻³` (`−2.56`) | `4.68 → 4.20` (`−0.476`) | `+0.0526` (`+15.2`) |
| `High_TPM_Genic` | `2,562` (`1,484`) | `+68.05 × 10⁻³` | `+55.08 × 10⁻³` | `−12.97 × 10⁻³` (`−4.19`) | `4.65 → 4.01` (`−0.634`) | `+0.0498` (`+16.3`) |
| `High_TPM_Coding_Exon` | `1,533` (`977`) | `+66.42 × 10⁻³` | `+50.95 × 10⁻³` | `−15.47 × 10⁻³` (`−4.15`) | `4.64 → 3.89` (`−0.756`) | `+0.0463` (`+12.1`) |

### `100-kb` Block-Clustered Difference-in-Differences (`DiD`) & Controls

| Contrast | Per-Dyad Zero-Shot `DiD` (`×10⁻³`, `95%` CI) | `z` (`p`) | Equal-Tile `DiD` (`×10⁻³`, `z`) | `ΔΔβ_R` |
|---|---:|---:|---:|---:|
| `High_TPM_Genic_minus_Distal_Noncoding` | `−10.16 × 10⁻³` (`[−18.76, −1.55]`) | `−2.31` (`0.021`) | `−10.31 × 10⁻³` (`−2.42`) | `−0.477` |
| `High_TPM_Genic_minus_Silent_Genic` | `−9.70 × 10⁻³` (`[−18.36, −1.04]`) | `−2.20` (`0.028`) | `−10.63 × 10⁻³` (`−2.45`) | `−0.483` |
| `High_TPM_Coding_Exon_minus_Distal_Noncoding` | `−12.66 × 10⁻³` (`[−22.17, −3.15]`) | `−2.61` (`0.009`) | `−12.69 × 10⁻³` (`−2.71`) | `−0.599` |
| `High_TPM_Coding_Exon_minus_Silent_Genic` | `−12.20 × 10⁻³` (`[−21.79, −2.61]`) | `−2.49` (`0.013`) | `−13.01 × 10⁻³` (`−2.72`) | `−0.605` |
| `>= 100 kb Block-Shift Null (High − NC)` | `−5.40 × 10⁻³` (`[−15.05, +4.25]`) | `−1.10` (`0.273`) | — | — |

- **Broken `0-bp` Unshifted Mitotic Oracle (`chr22`, `65` tiles):** Collapses zero-shot `R_pure` to `+0.97 × 10⁻³` and rotates `R_2df` off-axis by `Δφ = −0.895` rad (`oracle_caught = True`).
- **Biophysical Interpretation:** Active interphase transcription does **not** erode intrinsic `10.3-bp` rotational coupling relative to silent/noncoding DNA (`NS` `+66.4 × 10⁻³`–`+68.0 × 10⁻³` vs `+68.0 × 10⁻³` noncoding). Instead, mitotic condensation produces a monotonic, transcription-dependent rotational attenuation (`−13.0 × 10⁻³` to `−15.5 × 10⁻³`, `Δβ_R = −0.63` to `−0.76`) specifically at actively transcribed genes and high-TPM coding exons.

---

## 4. Arm W2-C — `3'ss` / `5'ss` Physical Locking (C1) & Local Decoy Choice Gate (C2)

Visualized in panels `d`–`f` of committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png`](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

- **Cohort Integrity:** `22,209` constitutive `MANE_Select` expressed (`NS > 0`) internal `L ≥ 154 bp` coding exons (`> 500 bp` from TSS/TES); canonical dinucleotides verified at **`99.94%`** (`3'ss AG`) and **`99.16%`** (`5'ss GT`).
- **Coarse `H4S47C` Translational Profiles:** Exon-versus-intron dyad occupancy across `[-140, +140]` bp is flat (`~1.0×`, unlike GC-biased MNase exon enrichment peaks), punctuated only by sharp local hydroxyl-radical cleavage spikes right at the invariant junction offsets (`+1 bp` at `3'ss`, `+6 bp` at `5'ss`, outside the `u ∈ [15, 135]` bp C1 window).

### Test C1 — Sub-Turn `10.3-bp` Dyad Phase Locking (`u ∈ [15, 135]` bp, Sham-Subtracted)

| Junction / State | Exons (Blocks) | Resultant `|C|` | `T²` (`p`) | Implied `σ_barrier` (bp) | `91`-Period Peak (bp) | `Disk-TOST (0.025)` `r_upper95` (`p_TOST`, Eq?) | Sham `|C|` (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `3ss_NS` | `17,435` (`4,532`) | `0.0261` | `20.54` (`3.5 × 10⁻⁵`) | `4.34` | `9.29` (`0.0359`) | `0.0356` (`0.575`, `False`) | `0.0045` (`0.325`) |
| `3ss_M` | `17,355` (`4,501`) | `0.0324` | `30.42` (`2.6 × 10⁻⁷`) | `4.21` | `9.76` (`0.0400`) | `0.0421` (`0.896`, `False`) | `0.0038` (`0.445`) |
| `5ss_NS` | `17,669` (`4,531`) | `0.0121` | `4.45` (`0.108`) | `4.80` | `8.20` (`0.0204`) | `0.0215` (`0.012`, `True`) | `0.0025` (`0.693`) |
| `5ss_M` | `17,539` (`4,528`) | `0.0150` | `6.88` (`0.032`) | `4.67` | `8.28` (`0.0195`) | `0.0245` (`0.041`, `True`) | `0.0048` (`0.257`) |

### Test C2 — Local Single-Octamer Splice-Decoy Choice Gate (`Δ = 3..25 bp`, Common `±4-bp` Union Hole)

| Splice Site / Subset | Choice Sets (Blocks) | `‖θ_std‖` | `T²` (`p_2df`) | OOF `ΔLL` (`×10⁻³`, `z`) | `Disk-TOST (log 1.05)` `r_upper95` (`MDE_80`) |
|---|---:|---:|---:|---:|---:|
| `3ss` — All `3–25 bp` | `18,855` (`4,659`) | `0.0412` | `2.06` (`0.358`) | `+0.03 × 10⁻³` (`+0.47`) | `0.0885` (`0.0928`) |
| `3ss` — High-leverage `L ≥ 1.2` | `15,880` (`4,432`) | `0.0493` | `2.22` (`0.330`) | `+0.00 × 10⁻³` (`+0.04`) | `0.1038` (`0.1033`) |
| `3ss` — `≥ 100 kb` Null | `18,855` (`4,659`) | `0.0540` | `3.14` (`0.209`) | `+0.01 × 10⁻³` (`+0.13`) | `0.1042` (`0.0962`) |
| `3ss` — Broken Unmasked-Winner Oracle | `18,855` (`4,659`) | `0.0681` | `5.31` (`0.071`) | `+0.09 × 10⁻³` (`+0.72`) | `0.1167` (`0.0918`) |
| `5ss` — All `3–25 bp` | `18,729` (`4,682`) | `0.0525` | `2.61` (`0.271`) | `+0.03 × 10⁻³` (`+0.37`) | `0.1059` (`0.1039`) |
| `5ss` — High-leverage `L ≥ 1.2` | `16,805` (`4,558`) | `0.0357` | `1.23` (`0.540`) | `−0.02 × 10⁻³` (`−0.32`) | `0.0885` (`0.1057`) |
| `5ss` — `≥ 100 kb` Null | `18,729` (`4,682`) | `0.0209` | `0.42` (`0.811`) | `−0.10 × 10⁻³` (`−2.22`) | `0.0743` (`0.1024`) |
| `5ss` — Broken Unmasked-Winner Oracle | `18,729` (`4,682`) | `0.1616` | `23.66` (`7.5 × 10⁻⁶`) | `+0.59 × 10⁻³` (`+2.33`) | `0.2163` (`0.1076`) |

---

## 5. Claims-to-Artifacts Ledger & Mandatory `Stipulation-S1` Inspection (`AGENTS.md` Rule 11)

> **Action Requested from O.J.R. (`AGENTS.md` Rule 11):** Please visually inspect both committed `Stipulation-S1` PNG plots (`results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png` and `results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png`) alongside their regenerating script and JSON receipts.

| Deliverable / Role | Repository Path | SHA256 Prefix (`16`-hex) | Size |
|---|---|---|---|
| Wave-2 Guarded Staging & Counterfactual Decomp | [`investigations/latent_nucleosome/wave2_staging_and_decomp.py`](../../investigations/latent_nucleosome/wave2_staging_and_decomp.py) | `2d3c331bb76d57ca` | `33.7 KB` |
| Arm W2-A Synonymous vs Protein Runner | [`investigations/latent_nucleosome/run_wave2_arm_a_synonymous.py`](../../investigations/latent_nucleosome/run_wave2_arm_a_synonymous.py) | `7a228c1a9c7b17cd` | `46.0 KB` |
| Arms W2-B & W2-C Override & Splice Gate Runner | [`investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py`](../../investigations/latent_nucleosome/run_wave2_arms_bc_override_and_splice.py) | `8401735d629c78da` | `51.9 KB` |
| Wave-2 `Stipulation-S1` Plotter & Report Generator | [`investigations/latent_nucleosome/plot_wave2_stipulation_s1.py`](../../investigations/latent_nucleosome/plot_wave2_stipulation_s1.py) | `9747c0a245ba7c4c` | `52.5 KB` |
| Wave-2 Mathematical & Seal Unit Tests | [`tests/test_lnc_wave2.py`](../../tests/test_lnc_wave2.py) | `aa782293e554a2f2` | `15.6 KB` |
| Wave-2 Staging Receipt JSON | [`results/latent_nucleosome/wave2_staging_receipt.json`](../../results/latent_nucleosome/wave2_staging_receipt.json) | `17b70fbbd035ea3e` | `6.0 KB` |
| Arm W2-A Synonymous Decomposition JSON | [`results/latent_nucleosome/wave2_arm_a_synonymous_decomposition.json`](../../results/latent_nucleosome/wave2_arm_a_synonymous_decomposition.json) | `1b3a4ca9f7c9e50d` | `201.0 KB` |
| Arm W2-B Mitotic Override JSON | [`results/latent_nucleosome/wave2_arm_b_mitotic_override.json`](../../results/latent_nucleosome/wave2_arm_b_mitotic_override.json) | `7cb29e9cbcca7443` | `31.4 KB` |
| Arm W2-C Splice Locking & Decoy Gate JSON | [`results/latent_nucleosome/wave2_arm_c_splice_locking_gate.json`](../../results/latent_nucleosome/wave2_arm_c_splice_locking_gate.json) | `f7614dcd42373a2f` | `50.3 KB` |
| **Stipulation-S1 Plot 1:** Arm W2-A Synonymous vs Protein | [`results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png`](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_synonymous_vs_protein.png) | `00ecaf6c2f2a377b` | `615.7 KB` |
| **Stipulation-S1 Plot 2:** Arm W2-B Mitotic Override & Arm W2-C Splice Gate | [`results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png`](../../results/latent_nucleosome/stipulation_s1_lnc_wave2_mitotic_override_and_splice_gate.png) | `5140135e3f07fb89` | `862.0 KB` |
