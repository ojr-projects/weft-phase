# Wave-1 Empirical Benchmark Report — Latent Nucleosome Coordinates (`Increments 1–3`)

> **Mode & Split Seal:** `SANDBOX` (`DEV_ONLY` under `CORDUROY_DEV_LOCK_v1_STEER50C`; `val_dev_sealed = true`, `vault_final_sealed = true`). Every FASTA, GTF/GFF, repeat/mappability mask, and bigWig parser loop enforces a line-1 positive `DEV` chromosome allow-list (`sacCer3 DEV`: `8` odd chromosomes `chrI..chrXV`; `hg38 DEV`: `11` autosomes `chr1,3,5,7,9,11,13,15,17,19,22`, with `VAL_DEV` `chr21` and all `VAULT_FINAL` contigs physically excluded on line 1).
> **Programmatic Integrity:** Every metric, confidence interval, test statistic, and SHA256 digest in this report is formatted directly from committed JSON outputs under `results/latent_nucleosome/*.json` (`0` hard-coded result literals, `0` AST `assert` statements under `python3 -O`).
> **Mandatory Stipulation-S1 Visual Inspection (`AGENTS.md` Rule 11):** Numeric gates alone do not close rotational alignment or transport verdicts. O.J.R. is explicitly asked to inspect all three committed `Stipulation-S1` plots listed in §7 (`results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png`, `results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png`, `results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png`).

---

## 1. Executive Summary & Headline Wave-1 Verdicts

| Wave-1 Gate | Cohort / Test | Headline `DEV` Empirical Metric | Verdict |
|---|---|---|---|
| **Step 1A — Broken Oracles & Adversarial Probe** | `T6a–T6f` broken comparators + `R = 25` worst-case stress probe (`42.1%` hard-mask holes, `10×` depth skew, `σ = 4.0 bp` blur) | **`6/6`** broken oracles caught; probe runtime **`28.19 s`**, null FP **`0/25`**, signal power **`100.0%`**, `σ = 4 bp` `R_pure` FP **`0/25`** vs `R_raw` leak **`25/25`**, round-trip err **`0.0e+00`** | **PASS** |
| **Step 1B — Disjoint-Tract Phase-Transport Horizon** | `W_tract = 48 bp`, `L_cc = 73 bp` (`g = 25 bp`, `~75-bp` exon-pilot lever arm) on `hg38 DEV` noncoding (`22,444` windows) & internal `L >= 154 bp` coding exons (`24,462` exons) | Human noncoding shrunk $R^2$ = **`-0.101 × 10⁻³`** ($z = +0.55$); coding raw `WW-SS` = **`-0.064 × 10⁻³`** ($z = -0.93$); coding syn-residual = **`+0.033 × 10⁻³`** ($z = -1.45$); broken `g = -24` overlap oracle $z = +75.9$ | **FALSIFIED AT `73 bp` (Redesign Wave-2 away from sequence-only `-75 bp` flanking extrapolation)** |
| **Step 1C (Yeast) — Physical `H3Q85C` Field (`GSE97290`)** | `sacCer3 DEV` (`9,950` `512-bp` tiles, `4,055,857` dyads, `57` `100-kb` blocks, `5`-fold `100-kb` buffered CV) | Out-of-block `Model R_pure` ($-\log I_0$) over `12`-term `Model B`: **`+40.699 × 10⁻³` nats/dyad** ($z = +86.15$; equal-block `+40.237 × 10⁻³`, $z = +65.16$); over `Model B_env` ($+|z|^2$): **`+40.604 × 10⁻³`** ($z = +88.17$); block-shift null `-0.004 × 10⁻³`; `91`-period peak at **`10.222 bp`** | **PASS (`>10×` above `+3.0 × 10⁻³` floor)** |
| **Step 1C (Human) — `H4S47C` Coding Exon vs Noncoding (`GSE296340`, `-1 bp`)** | `hg38 DEV` (`16,485` noncoding `>= 2 kb` tiles + `10,599` internal `L >= 154 bp` coding-exon tiles, `5`-fold `100-kb` buffered CV) | Noncoding `R_pure` over `B`: **`+65.474 × 10⁻³` nats/dyad** ($z = +37.83$, $\phi_{\text{eff}} = 3.133\text{ rad}$); Coding exons `R_pure` over `B`: **`+47.275 × 10⁻³` nats/dyad** ($z = +26.97$, $\phi_{\text{eff}} = 3.136\text{ rad}$) | **PASS — Canonical $\phi_0 \approx \pi$ (`WW/SS`) retained in human coding exons (no `anti-WW/SS` flip; attenuated $\beta_R$)** |
| **Step 1C — Cross-Species Phase Transfer** | Yeast `GSE97290` $\leftrightarrow$ Human `GSE296340` (`01_METHOD.md` §4.B.4) | Fully frozen Yeast $(\phi_0=\pi, \beta_R)$ $\to$ Human noncoding: **`+62.873 × 10⁻³`** ($z = +46.54$); $\to$ Human coding exons: **`+46.861 × 10⁻³`** ($z = +30.49$); Human $\to$ Yeast: **`+37.696 × 10⁻³`** ($z = +65.36$) | **PASS — Universal eukaryotic $\phi_0 = \pi$ chemical-dyad register** |

---

## 2. Guarded `DEV` Data Staging & Mandatory `-1 bp` Coordinate Forensics

- **External Binary Cache:** `/home/oliver/data/weft_phase_ext/latent_nucleosome_cache` (`449.51 MB`, manifest SHA256 `1984e65356fde97b...`; strictly `<= 8 GB` budget; zero raw multi-MB `.bw` binaries tracked inside git).
- **Yeast `sacCer3 DEV` (`GSE97290`, `3` biological PE `H3Q85C` replicates):** `8` odd chromosomes (`chrI, chrIII, chrV, chrVII, chrIX, chrXI, chrXIII, chrXV`), `5,337,078 bp` total (`5,075,262 bp` unmasked, `2,651` clean CDS features `L >= 150 bp`, `1,393,658 bp` intergenic). Dividing per-chromosome bigWig weights by their positive quantum `min(w[w > 0])` (`~2.42, 3.81, 6.46` across `rep1..rep3`) recovers integer physical dyad counts (`5,389,039`, `5,451,780`, `5,422,224` dyads). All three replicates peak sharply at `0 bp` coordinate shift under `assay_kernel.check_dyad_symmetry` (`rc_symmetry_corr` = **`0.9214`**, **`0.9199`**, **`0.9334`**).
- **Human `hg38 DEV` (`GSE296340` HeLa S3 Interphase `H4S47C`, `2` PE replicates, `Steer 19` `-1 bp` Shift):** `11` autosomes (`chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22`; `chr21` excluded on line 1), `1,470,666,594 bp` total (`643,523,465 bp` passing hard `rmsk + simpleRepeat + umap k50 == 1.0` mask; `547,261,645 bp` noncoding `>= 2 kb` from genes; `26,740` unique-frame internal `L >= 154 bp` protein-coding exons, `11,414` with `L >= 200 bp`, `25,259` `MANE_Select`).
  - **Dual Verification of Mandatory `-1 bp` 1-Based Shift (`Steer 19`):**
    1. *Direct Parity Against Staged `human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz` (`chr1` top-peak hits):* `rep1` matches **`4,660`** peaks at `-1 bp` vs `177` at `0 bp`; `rep2` matches **`9,753`** peaks at `-1 bp` vs **`0`** at `0 bp`.
    2. *`check_dyad_symmetry` Palindromic RC Correlation:* Raw unshifted `chr1` bigWig peaks at `best_shift_bp = -1` (`rc_symmetry_corr` = **`0.9842`** in `rep1`, **`0.9901`** in `rep2` vs `-0.0509` / `-0.0216` at `0 bp`, `symmetry_pass = false`). After applying `-1 bp` during staging (`24,106,247` + `43,010,433` dyads), `chr1+chr22` peaks at `best_shift_bp = 0` (`rc_symmetry_corr` = **`0.9904`** and **`0.9941`**). Deliberately reverting `chr22` to broken `0 bp` shift in Step 1C rotates the fitted `2-df` phase vector off-axis to $\Delta\phi = -0.614\text{ rad}$ ($\beta_s = -1.685$) and drops `Model R_pure` OOF gain on `chr22` to `+21.251 × 10⁻³` nats/dyad.

---

## 3. Step 1A — Six Mandatory Failing Broken Oracles & `R = 25` Adversarial Probe

| Broken Oracle ID | Failure Mechanism Tested | Broken Comparator Receipt | Valid Control Receipt | Caught? |
|---|---|---|---|---|
| `T6a_off_by_one_dyad_shift` | `+1 bp` / `+2 bp` 1-based dyad shift under fixed $\phi_0=\pi$ gauge | `+1 bp`: `best_shift = -1`, $\Delta\text{LL} = 0.0807$; `+2 bp`: $\Delta\text{LL} = -0.0392$ | Clean `0 bp`: `best_shift = 0`, OOF $\Delta\text{LL} = +0.1194$ | `True` |
| `T6b_overlapping_tract_transport` | Overlapping left/right tracts ($g < 0$) on white-noise DNA | Overlap corr = **`+0.3840`** | Valid disjoint `g = 12 bp` corr = `+0.0399` | `True` |
| `T6c_unmasked_cleavage_cut_spike` | Artificial cleavage preference at $y \pm 67\text{ bp}$ on rotational-null DNA | Unmasked OOF $\Delta\text{LL} = +5.930 \times 10^{-3}$ ($z = +4.90$) | `±73 bp` cut-masked (`13.9%` masked): `-0.512 × 10⁻³` | `True` |
| `T6d_broken_rc_asymmetric_gauge` | Broken $\phi_0 = \pi/2$ ($\operatorname{Im} z_d$) gauge flipping sign under RC | RC asymmetry max err = **`1.5907`**, $\Delta\text{LL} = -0.1296$, rejected = `True` | Canonical $\phi_0 = \pi$ RC max err = `6.11e-16` | `True` |
| `T6e_unbuffered_spatial_split` | Random unbuffered tile CV on spatially duplicated `100-kb` blocks | Unbuffered `flex_ridge` OOF $\Delta\text{LL} = +0.2776$ | `100-kb` buffered block CV $\Delta\text{LL} = -0.7119$ | `True` |
| `T6f_jacobi_anger_coarse_leakage` | Phase-scrambled variable $|z_d|$ envelope at $\sigma = 4.0\text{ bp}$ MNase blur | Unrectified `R_raw` over `B`: **`+0.1878`** ($z = +21.41$) | Rectified `R_pure` over `B_env`: `-0.1883` ($z = -21.71$) | `True` |

---

## 4. Step 1B — Disjoint-Tract Sequence Phase-Transport Horizon (`W_tract = 48 bp`)

Visualized in committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png`](../../results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

| Genomic Stratum (`DEV`) | Windows (`100-kb` blocks) | `L_cc = 60 bp` (`g=12`) $R^2$ ($z$) | `L_cc = 73 bp` (`g=25`, **Exon Lever Arm**) $R^2$ ($z$) | `L_cc = 90 bp` (`g=42`) $R^2$ ($z$) | `L_cc = 108 bp` (`g=60`) $R^2$ ($z$) | `L_cc = 148 bp` (`g=100`) $R^2$ ($z$) | Broken `g = -24` Overlap $R^2$ ($z$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `sacCer3 DEV` noncoding | `4,288` (`57`) | `-0.069×10⁻³` (`+0.78`) | **`-0.024×10⁻³` (`+0.04`)** | `-0.040×10⁻³` (`+0.41`) | `-0.315×10⁻³` (`+0.47`) | `-0.568×10⁻³` (`+0.98`) | `+0.167` (`+33.6`) |
| `sacCer3 DEV` coding CDS (raw `WW-SS`) | `16,392` (`57`) | `+0.126×10⁻³` (`+2.24`) | **`+0.272×10⁻³` (`+3.18`)** | `+0.548×10⁻³` (`+4.19`) | `+0.298×10⁻³` (`+3.33`) | `+0.013×10⁻³` (`+0.97`) | `+0.159` (`+59.8`) |
| `sacCer3 DEV` coding CDS (syn-residual) | `16,392` (`57`) | `-0.202×10⁻³` (`+0.88`) | **`-0.114×10⁻³` (`+0.68`)** | `-0.028×10⁻³` (`+0.45`) | `-0.026×10⁻³` (`-0.39`) | `+0.085×10⁻³` (`+1.66`) | `+0.139` (`+65.9`) |
| `hg38 DEV` noncoding (`>= 2 kb` from genes) | `22,444` (`5,799`) | `-0.109×10⁻³` (`-0.43`) | **`-0.101×10⁻³` (`+0.55`)** | `+0.024×10⁻³` (`+2.28`) | `-0.031×10⁻³` (`+1.67`) | `-0.129×10⁻³` (`-0.61`) | `+0.145` (`+75.9`) |
| `hg38 DEV` exons `L >= 154` (raw `WW-SS`) | `24,462` (`5,452`) | `-0.034×10⁻³` (`-0.86`) | **`-0.064×10⁻³` (`-0.93`)** | `-0.059×10⁻³` (`-1.41`) | *(exon < 196 bp)* | *(exon < 196 bp)* | `+0.144` (`+76.7`) |
| `hg38 DEV` exons `L >= 154` (syn-residual) | `24,462` (`5,452`) | `-0.001×10⁻³` (`-0.67`) | **`+0.033×10⁻³` (`-1.45`)** | `+0.021×10⁻³` (`-1.24`) | *(exon < 196 bp)* | *(exon < 196 bp)* | `+0.146` (`+61.3`) |
| `hg38 DEV` exons `L >= 200` (raw `WW-SS`) | `15,684` (`4,055`) | `+0.042×10⁻³` (`-1.68`) | **`-0.007×10⁻³` (`-1.54`)** | `-0.069×10⁻³` (`-0.62`) | `-0.023×10⁻³` (`+0.84`) | `+0.022×10⁻³` (`+1.54`) | `+0.146` (`+59.6`) |
| `hg38 DEV` exons `L >= 200` (syn-residual) | `15,684` (`4,055`) | `-0.182×10⁻³` (`+1.33`) | **`-0.271×10⁻³` (`+1.12`)** | `-0.277×10⁻³` (`+0.89`) | `-0.096×10⁻³` (`+0.56`) | `-0.021×10⁻³` (`-0.20`) | `+0.147` (`+51.5`) |

### Step 1B Scientific Interpretation (`L_cc = 73 bp` Lever-Arm Answer)
1. **Definitive Negative Horizon in Human Exons at `L_cc = 73 bp`:** Neither raw `WW-SS` ($z = -0.93$ on `L >= 154 bp`; $z = -1.54$ on `L >= 200 bp`) nor amino-acid-preserved synonymous-residual `WW-SS` ($z = -1.45$ on `L >= 154 bp`; $z = +1.12$ on `L >= 200 bp`) transports `10.3-bp` sequence phase across a `25-bp` gap (`73-bp` center-to-center distance). Human noncoding DNA is likewise null at `60–73 bp` ($z = -0.43, +0.55$).
2. **Why Raw Yeast CDS Shows `60–108 bp` Transport That Vanishes After Synonymous Residualization:** In `sacCer3 DEV` coding CDS (`16,392` windows), raw `WW-SS` achieves modest $z = +2.24\text{ to }+4.19$ across `60..108 bp`, **but subtracting the amino-acid synonymous mean (`yeast_coding_syn_resid`) reduces transport to pure noise ($z = +0.88, +0.68, +0.45, -0.39$)**. Multi-turn `~10.3–10.8 bp` correlation in raw yeast coding DNA is driven by amino-acid primary/secondary structure (amphipathic $\alpha$-helix periodicity of `~3.6` residues) rather than synonymous codon chromatin phasing.

---

## 5. Step 1C — Out-of-Block Physical Chemical-Dyad Field Benchmark

### 5.1 Pre-Fit `AssayFeasibilityGate` & Empirical $\sigma$-Blur Jacobi–Anger Sweep (`sacCer3 DEV`)

| Gaussian Blur $\sigma$ (bp) | Pre-Fit Theoretical $D_{\text{KL}}^{\text{rot}}$ (`×10⁻³` nats) | Pre-Fit `MDE_80%` (`×10⁻³` nats) | Pre-Fit Gate Verdict | Empirical `B_env` over `B` (`×10⁻³`) | Empirical `R_pure` over `B_env` (`×10⁻³`, $z$) | Unrectified `R_raw` over `B` (`×10⁻³`, $z$) | Jacobi–Anger Coarse Inflation (`R_raw - R_pure|B_env`, `×10⁻³`) |
|---:|---:|---:|---|---:|---:|---:|---:|
| `0.75` | `10.288` | `0.1198` | `PASS_ROTATIONAL` | `+0.040` | **`+41.703`** (`+47.06`) | `+41.145` (`+40.15`) | `-0.558` |
| `1.50` | `5.484` | `0.1198` | `PASS_ROTATIONAL` | `+0.039` | **`+21.648`** (`+46.45`) | `+21.157` (`+34.72`) | `-0.491` |
| `2.00` | `2.857` | `0.1198` | `PASS_ROTATIONAL` | `+0.039` | **`+11.005`** (`+43.10`) | `+10.618` (`+27.52`) | `-0.387` |
| `3.50` | `0.132` | `0.1198` | `STOP_AT_CEILING` | `+0.036` | **`+0.205`** (`+2.26`) | `+0.278` (`+2.93`) | `+0.073` |
| `5.00` | `0.001` | `0.1198` | `STOP_AT_CEILING` | `+0.033` | **`+0.022`** (`+0.23`) | `+0.106` (`+1.20`) | `+0.084` |

### 5.2 Yeast `sacCer3 DEV` `GSE97290` `H3Q85C` Model Ladder, Controls & Calibration

Visualized in committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png`](../../results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

- **Empirical Cross-Replicate Predictability Ceiling (`Rep1+2 -> Rep3` across `9,946` tiles, `749,144` `Rep3` dyads):** **`+1.3370 ± 0.1647` nats/dyad** over uniform and **`+1.3171 ± 0.1643` nats/dyad** over `Model B` (equal-block `+1.9115` nats/dyad).

| Model / Control (`sacCer3 DEV`, `5`-fold `100-kb` buffered CV) | Baseline | Per-Dyad OOF $\Delta\text{LL}$ (`×10⁻³` nats) | Block SE (`×10⁻³`) | Per-Dyad $z$ | Equal-Block OOF $\Delta\text{LL}$ (`×10⁻³` nats) | Equal-Block $z$ | Fitted Parameter Receipt |
|---|---|---:|---:|---:|---:|---:|---|
| `Model B` (`12`-term cubic + grad + polyAT) | `uniform` | **`+15.359`** | `0.517` | `+29.70` | `+16.632` | `+12.80` | roundtrip err `0.0e+00` |
| `Model B_env` (`B + γ|z_d|²`) | `B` | **`+0.095`** | `0.033` | `+2.90` | `+0.106` | `+3.11` | $\gamma = +0.590$ |
| **`Model R_pure` (`B + β_R r_d - log I₀`, $\phi_0=\pi$)** | `B` | **`+40.699`** | `0.472` | `+86.15` | `+40.237` | `+65.16` | $\beta_R = 3.218$ |
| `Model R_raw` (unrectified `B + β_R r_d`) | `B` | **`+39.923`** | `0.508` | `+78.61` | `+39.539` | `+64.35` | $\beta_R = 3.024$ |
| `Model R_2df` (`2-df` free phase) | `B` | **`+41.653`** | `0.484` | `+86.05` | `+41.132` | `+64.87` | $\beta_R = 3.258, \Delta\phi = -0.151$ rad |
| `flex_ridge` (`14`-feature positional ridge) | `B` | **`+4.440`** | `0.152` | `+29.18` | `+4.318` | `+20.82` | `L2 = 10.0` |
| **Paired `R_pure` over `B_env` (pure rotational gain)** | `B_env` | **`+40.604`** | `0.461` | **`+88.17`** | — | — | Pure phase beyond $|z_d|^2$ |
| `R_pure` (`+256 bp` shifted tile grid origin) | `B` | **`+40.760`** | `0.482` | `+84.57` | `+40.347` | `+65.64` | `9,951` shifted tiles |
| `R_pure` (`±73 bp` `[±66..±80]` cleavage-edge cut-mask) | `B` | **`+35.090`** | `0.483` | `+72.68` | `+34.656` | `+61.42` | Interior core phase survives |
| `R_pure` on Yeast Coding CDS tiles (`>= 50%` genic) | `B` | **`+40.835`** | `0.548` | `+74.47` | `+40.063` | `+52.54` | `7,552` genic tiles |
| `R_pure` on Yeast Intergenic/Noncoding tiles | `B` | **`+40.077`** | `1.014` | `+39.53` | `+39.932` | `+39.43` | `2,398` noncoding tiles |
| **Real-Genome `>= 100 kb` Matched-GC Block-Shift Null** | `B` | **`-0.004`** | `0.003` | `-0.45` | `-0.004` | — | `3` swaps, FP=`0`, pass=`True` |

- **`91`-Period Rotational Specificity Scan (`7.5–14.5 bp`):** Peaks at **`P = 10.222 bp`** (`ΔLL = +39.351 × 10⁻³` nats/dyad; canonical `10.30 bp` `ΔLL = +38.791 × 10⁻³`, $z = +26.40$, rank `2/91`; max off-band `[<9.5 or >11.2 bp]` = `+12.744 × 10⁻³`, `helical_peak_pass` = **`True`**).

#### Yeast `5`-Bin Posterior Rotational Concentration Calibration (`Model R_pure`)

| Quintile Bin | Tiles | Dyads | Mean $|z_d|$ | Predicted $|\Delta R_{1,\text{pred}}|$ | Observed In-Phase $\operatorname{Re}(\Delta R_{1,\text{obs}} \cdot \bar u^*)$ | Orthogonal Residual $\operatorname{Im}(\Delta R_{1,\text{obs}} \cdot \bar u^*)$ | Bin OOF $\Delta\text{LL}$ (`×10⁻³` nats) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1,990` | `823,844` | `0.1282` | `0.0314` | **`0.0289`** | `+0.0070` | `+31.499` |
| `2` | `1,990` | `808,856` | `0.1344` | `0.0600` | **`0.0651`** | `+0.0082` | `+35.339` |
| `3` | `1,990` | `818,441` | `0.1404` | `0.0830` | **`0.0889`** | `+0.0107` | `+37.598` |
| `4` | `1,990` | `806,085` | `0.1506` | `0.1088` | **`0.1223`** | `+0.0213` | `+43.704` |
| `5` | `1,990` | `798,631` | `0.1750` | `0.1566` | **`0.1729`** | `+0.0240` | `+55.765` |

### 5.3 Human `hg38 DEV` `GSE296340` `H4S47C` (`-1 bp`) — Noncoding vs Internal `L >= 154 bp` Coding Exons (`Wright & Cui 2019` Test)

Visualized in committed `Stipulation-S1` plot [`results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png`](../../results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png) (O.J.R. visual inspection requested per `AGENTS.md` Rule 11).

| Human `hg38 DEV` Stratum (`100-kb` buffered `5`-fold CV) | Tiles (`100-kb` blocks) | Total Dyads | Rep1→Rep2 Ceiling vs `B` (nats) | `B_env` vs `B` (`×10⁻³`, $z$) | **`R_pure` ($\phi_0=\pi$) vs `B` (`×10⁻³`, $z$)** | `R_pure` vs `B_env` (`×10⁻³`, $z$) | `R_2df` vs `B` (`×10⁻³`, $z$) | `flex_ridge` vs `B` (`×10⁻³`, $z$) | `>=100 kb` Block-Shift Null (`×10⁻³`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Genome-wide Pooled `DEV` | `27,084` (`8,964`) | `757,250` | `+5.320` | `+1.444` (`+8.77`) | **`+57.173`** (**`+45.77`**) | `+55.729` (`+44.87`) | `+57.173` (`+45.67`) | `+12.300` (`+23.75`) | `-0.032` |
| Noncoding (`>= 2 kb` from any gene) | `16,485` (`6,372`) | `420,759` | `+6.615` | `+1.555` (`+6.87`) | **`+65.474`** (**`+37.83`**) | `+63.919` (`+37.17`) | `+65.453` (`+37.77`) | `+12.580` (`+17.16`) | `-0.042` |
| **Internal `L >= 154 bp` Coding-Exon Tiles** | `10,599` (`4,202`) | `336,491` | `+3.734` | `+1.240` (`+5.24`) | **`+47.275`** (**`+26.97`**) | `+46.035` (`+26.30`) | `+47.272` (`+26.93`) | `+11.024` (`+15.11`) | `-0.112` |
| **Strict Within-CDS Dyads Only** | `3,141` (`1,787`) | `78,345` | — | `+0.505` (`+1.26`) | **`+46.853`** (**`+11.27`**) | `+46.348` (`+11.08`) | `+46.906` (`+11.30`) | `+4.277` (`+2.95`) | — |

#### Fitted `2-df` Rotational Phase Vectors (`WW/SS` $\phi_0 = \pi$ vs `anti-WW/SS` $\phi_0 = 0$)

| Stratum / Control | In-Register $\beta_c$ on $(-\operatorname{Re} z_d)$ $\pm$ SE | Quadrature $\beta_s$ on $(\operatorname{Im} z_d)$ $\pm$ SE | Amplitude $\beta_R$ | Phase Offset $\Delta\phi$ from $\pi$ (rad) | Effective Dyad Phase $\phi_{\text{eff}}$ (rad; $\pi = 3.142$) |
|---|---:|---:|---:|---:|---:|
| Yeast `sacCer3 DEV` (`GSE97290`) | `+3.221 ± 0.019` | `-0.489 ± 0.013` | `3.258` | `-0.151` | **`2.991`** |
| Human `hg38 DEV` Noncoding (`>= 2 kb`) | `+4.178 ± 0.153` | `-0.034 ± 0.071` | `4.178` | `-0.008` | **`3.133`** |
| **Human `hg38 DEV` Internal `L >= 154 bp` Coding Exons** | `+3.686 ± 0.190` | `-0.022 ± 0.031` | `3.686` | `-0.006` | **`3.136`** |
| **Human `hg38 DEV` Strict Within-CDS Dyads** | `+3.840 ± 0.273` | `+0.188 ± 0.111` | `3.844` | `+0.049` | **`3.190`** |
| Broken Human `0-bp` Unshifted `chr22` Control | `+2.393 ± 0.181` | `-1.685 ± 0.311` | `2.927` | `-0.614` | **`2.528`** |

### 5.4 Cross-Species Rotational Phase Transfer (`01_METHOD.md` §4.B.4)

| Source $\to$ Target Arm | Tier 1: Fully Frozen $(\phi_0=\pi, \beta_{\text{src}})$ (`×10⁻³` nats, $z$) | Tier 2: Frozen $\phi_0=\pi$ + Recalibrated $\beta_R$ (`×10⁻³` nats, $z$, $\hat\beta_R$) | Tier 3: Target-Fitted `2-df` Free Phase (`×10⁻³` nats, $z$, $\Delta\hat\phi$) |
|---|---:|---:|---:|
| Yeast `GSE97290` $\to$ Human `GSE296340` Pooled `DEV` | **`+55.754`** (`+54.29`) | **`+57.189`** (`+46.00`, $\hat\beta_R=3.93$) | `+57.173` (`+45.67`, $\Delta\hat\phi=-0.007$) |
| Yeast `GSE97290` $\to$ Human `GSE296340` Noncoding `>= 2 kb` | **`+62.873`** (`+46.54`) | **`+65.516`** (`+38.29`, $\hat\beta_R=4.13$) | `+65.453` (`+37.77`, $\Delta\hat\phi=-0.008$) |
| **Yeast `GSE97290` $\to$ Human `GSE296340` Coding Exons `L >= 154`** | **`+46.861`** (`+30.49`) | **`+47.279`** (`+27.07`, $\hat\beta_R=3.67$) | `+47.272` (`+26.93`, $\Delta\hat\phi=-0.006$) |
| Human Noncoding `GSE296340` $\to$ Yeast `sacCer3 DEV` `GSE97290` | **`+37.696`** (`+65.36`) | **`+40.686`** (`+86.32`, $\hat\beta_R=3.22$) | `+41.653` (`+86.05`, $\Delta\hat\phi=-0.152$) |

---

## 6. Concrete Wave-2 Go / Redesign Implications for `03_SYNONYMOUS_EXON_PILOT` v2

1. **Eliminate Sequence-Only `-75 bp` Flanking-to-Exon Phase Extrapolation (Step 1B Falsification):** Disjoint `48-bp` sequence tracts separated by `25 bp` (`L_cc = 73 bp`, matching the `~75-bp` distance from a `3'ss`/`5'ss` boundary to an internal exon nucleosome dyad) exhibit zero predictive `10.3-bp` phase coherence in `hg38 DEV` (`z = -0.93` raw `WW-SS`, `z = -1.45` synonymous-residual `WW-SS`). Consequently, any Wave-2 analysis that attempts to infer an internal exon's rotational register solely from flanking intronic/boundary DNA sequence `~75 bp` away is physically unpowered due to sequence pitch/phase decoherence.
2. **Anchor Exonic Rotational Queries on Canonical $\phi_0 = \pi$ Physical Coupling (`Step 1C` Resolution of `Wright & Cui 2019`):** Contrary to the concern that mammalian gene-body `anti-WW/SS` enrichment (`Wright & Cui 2019`, derived from MNase maps) might invert physical histone-DNA rotational preference by `180°`, physical `H4S47C` chemical cleavage dyads inside `hg38 DEV` internal `L >= 154 bp` coding exons (`10,599` tiles) and strict within-CDS regions retain the **exact canonical $\phi_0 \approx \pi$ (`WW/SS`) register** ($\beta_c = +3.686$, $\phi_{\text{eff}} = 3.136\text{ rad}$ vs $3.133\text{ rad}$ in noncoding), while attenuating in coupling amplitude $\beta_R$ (`3.69` vs `4.18`) under protein-coding constraints. Zero-shot frozen Yeast $(\phi_0=\pi, \beta_R)$ transfers directly onto human coding exons ($z = +30.49$), allowing Wave 2 to lock $\phi_0 = \pi$ (`1-df` directional/in-register test alongside `2-df` score/Hotelling).
3. **Two-Arm Hardened Architecture for Wave-2 `03_SYNONYMOUS_EXON_PILOT` v2:**
   - **Arm 2A/2B-Physical (Direct `GSE296340` Posterior-Phase Synonymous Alignment on `GSE296336` `PSI >= 0.95` Exons):** Use `Increment 3` circular posterior moments $R_1$ from measured/cross-fitted `GSE296340` `H4S47C` dyads directly overlapping the `93-bp` (`DPSS NW=1.0`) internal exon crop to test whether observed synonymous codon residuals (`MCMC-S3` Shifted-Partition All-27-Slot Reversible Swap MCMC) align with local physical nucleosome rotational phase — completely bypassing `73-bp` sequence-transport decoherence.
   - **Arm 2B-Boundary (Concealed-Acceptor `30`-Choice Conditional Softmax Paired With Physical Barrier Positioning):** Retain the leak-proof `L >= 154 bp` saturated `(h, (k-h) mod 3) × X_nuis` + 12-term cubic + ESE/ESS concealed-acceptor test (`2-df` cross-fitted block-Hotelling + Berger-IUT `Disk-TOST` at $\delta = \log(1.05)$), interpreted strictly as a test of **splice-junction barrier translational positioning** (`3'ss` remodeling/Pol II barrier locking dyad distance, coupled to local exonic rotational `Z_syn`), directly cross-checked against observed `GSE296340` dyad phasing relative to `3'ss`.

---

## 7. Claims-to-Artifacts Ledger & Mandatory `Stipulation-S1` Inspection (`AGENTS.md` Rule 11)

> **Action Requested from O.J.R. (`AGENTS.md` Rule 11):** Please visually inspect all three committed `Stipulation-S1` PNG plots below alongside their generating scripts and JSON receipts before closing any Wave-1 alignment or transport verdict.

| Deliverable / Claim Role | Repository Path | SHA256 Prefix (`16`-hex) | Size |
|---|---|---|---|
| Guarded `DEV` Staging Script | [`wave1_data_staging.py`](../../investigations/latent_nucleosome/wave1_data_staging.py) | `0a48b036c7551376` | `26.9 KB` |
| Wave-1 Benchmark Runner (`Step 1B + 1C + Oracles`) | [`run_wave1_benchmarks.py`](../../investigations/latent_nucleosome/run_wave1_benchmarks.py) | `a8de5795d15873c2` | `51.3 KB` |
| Committed `Stipulation-S1` Plotter | [`investigations/latent_nucleosome/plot_wave1_stipulation_s1.py`](../../investigations/latent_nucleosome/plot_wave1_stipulation_s1.py) | `d18985de112aaa6d` | `34.4 KB` |
| `DEV` Staging & `-1 bp` Symmetry Receipt | [`wave1_staging_receipt.json`](../../results/latent_nucleosome/wave1_staging_receipt.json) | `7f651cdd05811ed9` | `12.4 KB` |
| `6/6` Broken Oracles & `R = 25` Adversarial Probe Receipt | [`wave1_oracles_and_adversarial.json`](../../results/latent_nucleosome/wave1_oracles_and_adversarial.json) | `8a419d3e7ddd933e` | `2.4 KB` |
| Step 1B Disjoint-Tract Transport Horizon JSON | [`wave1_disjoint_transport.json`](../../results/latent_nucleosome/wave1_disjoint_transport.json) | `2906c901a36d48d4` | `36.9 KB` |
| Step 1C Physical Chemical-Dyad Field Benchmark JSON | [`wave1_physical_field_benchmark.json`](../../results/latent_nucleosome/wave1_physical_field_benchmark.json) | `fa001494cb94cb1f` | `200.7 KB` |
| **Stipulation-S1 Plot 1:** Step 1B Disjoint-Tract Phase-Transport Horizon | [`results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png`](../../results/latent_nucleosome/stipulation_s1_lnc_disjoint_transport_horizon.png) | `582073f01f36285c` | `625.9 KB` |
| **Stipulation-S1 Plot 2:** Step 1C Yeast `sacCer3` `GSE97290` `H3Q85C` Physical Field | [`results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png`](../../results/latent_nucleosome/stipulation_s1_lnc_yeast_h3q85c_field.png) | `3ea1a6d1b65ce242` | `728.2 KB` |
| **Stipulation-S1 Plot 3:** Step 1C Human `hg38` `GSE296340` `H4S47C` Coding Exons vs Noncoding | [`results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png`](../../results/latent_nucleosome/stipulation_s1_lnc_human_h4s47c_coding_vs_noncoding.png) | `e82d931255d5cf83` | `732.8 KB` |

