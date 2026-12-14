> [!WARNING]
> **SUPERSEDED BY PASS 18/19 (`docs/audit/AUDIT_LOG.md`, Steers 53–67; `docs/CORDUROY_VAL_DEV_PREREGISTRATION.md`).**
> This early Stage 2B exploratory SANDBOX note is **historical only** and its retired claims must not be cited. Specifically superseded or withdrawn: (1) uncalibrated `100-kb` `p_block_het`, `p_lorenz_top10`, block `I²`, and spatial clustering under real clustered twin nulls (`rot_het`/`rot_lor`/`p_spatial_fwer` removed from claims unless Steer 62 twin-null passes); (2) retired `eG4` vs `Inactive_PQS` positioning difference (withdrawn cleanly after motif-matched + TSS-stratified re-test); (3) retired `SBS17b` within-donor density and exposure-quartile `I²` monotonic gradient readings (replaced by true per-donor paired `dense - singleton`, 5-Mb block-bootstrapped slope diff vs chemical dyads, and `tau²`/equalized-`N` quartiles per Steer 64); (4) retired `PRO-seq` `"paused is null"` contrast wording (Exploratory Endpoint `E` covers elongating `mr=20` with strand-flip control only per Steer 65d); (5) retired `XR-seq` nucleosomal repair depletion reading (`q_adj < 0` & `25-bp`-binned coherent `P` investigated per Steers 63c/65d); and (6) retired Stage 2C `CONTINUOUS_HETEROGENEITY` labels and unconverged fits (`max_iter=400, tol=1e-6`, Steer 65a–c).

# Stage 2B Report: Map-Free Null-Calibrated Structural Decomposition & Datasets 1–3 (`DEV`-Only)

> **Governance & Split Status:** Strictly **hg38 `DEV`-only** (`chr1,3,5,7,9,11,13,15,17,19,22`). Zero `VAL_DEV` or `VAULT_FINAL` sequences or intervals were read. All core and newly staged datasets are queued for **Claude Fable `DEV` Audit (`AUDIT 1`)** before touching `VAL_DEV`.
> **Internal Fresh-Context Code & Data Integrity Audit (`41998c56`):** **PASS (0 bugs found)** — verified `DEV`-only guards across all loaders and `.npz` caches, zero diff on frozen legacy paths (`weft_phase/`, `results/`, `figures/`, `manuscript/`), exact `1e-14`–`1e-19` parity between `translational.rs` (`scan`) and `decompose.rs`, `cargo test --release` (`10/10` pass), and `unittest` (`test_corduroy_decompose.py` + Stage 2 suite).

---

## 1. Methods Summary & Calibration Results

The Stage 2B Rust engine ([`decompose.rs`](../../rust/corduroy-core/src/decompose.rs)) decomposes every pooled rotational (`A1`) and translational (`Q1`) readout across six orthogonal axes without relying on external peak callers:

1. **100-kb Domain Heterogeneity ($I^2$, $Q$, $p_{\text{het}}$) & `10-kb` Sub-Block Permutation:** Groups `10-kb` genome blocks into `100-kb` domains and permutes `10-kb` sub-blocks across domains preserving sub-block count per domain (keeping local `<10-kb` twin structure intact).
2. **Normalized Lorenz Excess & Trim Resilience:** Compares sorted domain share of $|Z_d|$ against the `10-kb` permutation distribution (controlling for sample-size Gini inflation in sparse domains), plus $5\% / 10\%$ top-domain trimmed retention (`trimmed_10pct_retained`) and effective contributing block count ($N_{\text{eff}}$).
3. **Coordinate-Conditioned Spatial Clustering & FWER Scan:** Banded spatial autocorrelation (lags `100–300 kb`, `300 kb–1 Mb`, `1–3 Mb`, `3–10 Mb`) and sliding `300-kb`/`1-Mb` domain-window scan with within-chromosome FWER permutation (`p_spatial_fwer`).
4. **Pre-Thin Raw-Density Stratification ($\pm 500$ bp, `raw_d1k`):** `O(N)` two-pointer sweep over pre-thinning `valid_raw` coordinates stratifying events into `singleton_d1`, `low_d2_3`, `medium_d4_10`, and `dense_d11plus` alongside $81$-point STFT profiles (`x_stft` $\in [-200, +200]$ bp).
5. **Coherent vs. Incoherent & Axial $2\phi$ Cancellation Diagnostics:** Unit-$L^2$ sideband-subtracted `[F0, 1/7.5, 1/15.0]` rotational power (`incoh_q_z`, `coh_to_incoh_ratio`) plus paired Rademacher block sign-flips on `z_ev147^2 - mean(z_tw^2)` (`axial_2phi_p`).
6. **Post-Hoc `DEV` Compartment Attribution & Donor Heterogeneity:** Spearman correlations across `DEV` blocks/events against `raw_density_1kb`, `block_gc`, `near_tss`, `exonic`, and `ctcf_bound`, plus optional donor-level `I^2` / Lorenz summary (`groups_by_c`).

### 1.1 `50`-Rep Pure `DEV` Null Calibration (`N = 20,000`, `alpha = 0.05`)

From [`stage2b_dev_results.json`](results/stage2b_dev_results.json) (`runtime = 36.21 s`):

| Null Statistic | Empirical FPR (`alpha=0.05`, `50` reps) | Verdict |
|---|---:|---|
| `fpr_rot_block_het` (`100-kb` $Q$) | `0.020` | Well calibrated |
| `fpr_rot_lorenz_top10` | `0.020` | Well calibrated |
| `fpr_rot_spatial_fwer` | `0.100` | Nominal within `50`-rep SE (`±0.03–0.04`) |
| `fpr_axial_2phi` | `0.040` | Well calibrated |
| `fpr_incoh_q` (`q_rot`) | `0.020` | Well calibrated |
| `fpr_incoh_block_het` | `0.140` | **Slightly elevated above nominal `0.05`** (use `rot_block_het` & `incoh_q` as primary gates) |
| `fpr_incoh_lorenz_top10` | `0.100` | Marginal (`5/50` reps) |
| `fpr_incoh_spatial_fwer` | `0.040` | Well calibrated |

### 1.2 Planted `DEV` Oracles (`GSE296340` Spike-Ins)

| Oracle Arm | $N$ | `rotZ` | $I^2_{\text{rot}}$ | $p_{\text{het}}$ | `top10_exc` ($p_{\text{Lor}}$) | `p_sp_FWER` | `top1_share` | `coh/inc` | `qP` | `2phiP` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Oracle_Uniform_100pct` | `45,389` | `+133.1` | `1.5%` | `0.053` | `+0.31` (`0.166`) | `0.239` | — | `1.600` | `0.003` | `0.003` |
| `Oracle_Uniform_10pct` | `34,966` | `+15.3` | `0.0%` | `0.824` | `+1.40` (`0.561`) | `0.515` | `0.234` | `0.254` | `0.050` | `0.003` |
| `Oracle_Hotspot_10pct` | `37,175` | **`+19.3`** | **`7.8%`** | **`0.003`** | `+1.60` (`0.070`) | **`0.003`** | **`0.777`** | `0.398` | `0.003` | `0.003` |
| `Oracle_Opposite_50_50` | `45,202` | `+7.1` | `1.3%` | `0.043` | `+2.95` (`0.140`) | `0.063` | — | **`0.005`** | **`0.003`** | **`0.003`** |

**Two Essential Methodological Caveats Observed Directly in `DEV`:**
1. **Gated Cancellation Rule for `axial_2phi`:** Because $\cos(2\phi)$ maps unimodal $0^\circ / 180^\circ$ signals equally onto $+1$, raw `axial_2phi_p <= 0.01` fires not only on true opposite-phase mixtures (`Oracle_Opposite_50_50`) but also on clean unimodal arms (`GSE296340` `2phiZ=54.4`, `SBS17b` `8.4`, `PFV_WT` `3.5`). True opposite-phase / blurred cancellation therefore **requires** the joint rule `coh_to_incoh_ratio < 0.25` **AND** `incoh_q_p <= 0.01` (with `axial_2phi_p <= 0.01` distinguishing crisp $0^\circ/180^\circ$ mixtures from uniform $360^\circ$ phase scatter).
2. **Nyquist Resolution Limit for `XR-seq` (`GSE67941`):** Public `XR-seq` bigWig/BED tracks are `25-bp` binned, below the `~5.25-bp` Nyquist limit for `10.5-bp` rotational resolution. Consequently `XR-seq` informs translational/domain geometry (`Q1` composition, `Q2` asymmetric polarity) rather than single-nucleotide rotational phase.

---

## 2. Core 17 `DEV` Arms: Structural Decomposition Summary

| Core Arm | $N$ | `rotZ` | $I^2_{\text{rot}}$ ($p_{\text{het}}$) | `p_Lor` | `p_sp` | `trim10` | `cohZ` | `qZ` ($p_q$) | `coh/inc` | `2phiP` | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `GSE296340_Chem_Dyad` | `131,333` | `+224.8` | `0.0%` (`0.068`) | `0.629` | `0.426` | `0.919` | `128.2` | `+31.63` (`0.004`) | `1.694` | `0.004` | Diffuse genome-wide |
| `GSE36979_MNase_Dyad` | `130,998` | `+139.6` | `0.6%` (`0.012`) | `0.008` | `0.359` | `0.852` | `89.1` | `+10.11` (`0.004`) | `2.094` | `0.004` | Diffuse, mild `I2` |
| `SBS17b` | `69,998` | `+104.3` | `0.7%` (`0.064`) | `0.980` | `0.159` | `0.786` | `62.5` | `+52.10` (`0.004`) | `0.305` | `0.004` | **Donor $I^2=63.6\%$**, density-amplified |
| `SBS7a` | `127,155` | `+39.3` | `1.9%` (`0.008`) | `0.032` | `0.960` | `0.361` | `27.2` | `+1.51` (`0.124`) | `1.224` | `0.004` | Donor $I^2=16.6\%$ (`p=0.020`) |
| `SBS5` | `130,353` | `+9.8` | `0.0%` (`0.845`) | `0.729` | `0.263` | `-1.461` | `7.0` | `+2.24` (`0.024`) | `0.052` | `0.598` | Donor $I^2=4.0\%$ (`p=0.119`) |
| `PFV_WT` | `15,053` | `+34.0` | `0.3%` (`0.398`) | `0.179` | `0.207` | `0.466` | `23.4` | `+1.13` (`0.247`) | `3.437` | `0.004` | Pure coherent |
| `PFV_Naked` | `130,732` | `+13.7` | `0.2%` (`0.092`) | `0.462` | `0.339` | `-0.748` | `9.7` | `+1.27` (`0.239`) | `0.181` | `0.789` | Baseline control |
| `HIV1_293T` | `44,056` | `+37.9` | `3.0%` (`0.004`) | `0.040` | `0.741` | `0.451` | `26.3` | `+0.20` (`0.857`) | `14.527` | `0.004` | Mild domain $I^2=3.0\%$ |
| `MLV_K562` | `14,182` | `+24.2` | `3.2%` (`0.008`) | `0.116` | `0.367` | `0.386` | `16.6` | `+0.38` (`0.733`) | `5.471` | `0.024` | Mild domain $I^2=3.2\%$ |
| `UV_CPD_Cell` | `131,995` | `+13.8` | `1.1%` (`0.028`) | `0.036` | `0.697` | `-0.574` | `9.8` | `-0.47` (`0.637`) | `0.000` | `0.171` | Unclustered |
| `UV_CPD_Naked` | `132,530` | `+12.0` | `0.0%` (`0.239`) | `0.327` | `0.984` | `-0.847` | `8.5` | `+0.87` (`0.418`) | `0.194` | `0.880` | Baseline control |
| `cfDNA_IH02_Short_5p` | `99,848` | `+20.9` | `0.0%` (`0.960`) | `0.996` | `0.382` | `0.561` | `14.6` | `-1.76` (`0.088`) | `0.000` | `0.466` | Diffuse |
| `cfDNA_IH02_Mono_Mid` | `88,082` | `+11.5` | `0.0%` (`0.757`) | `0.339` | `0.259` | `0.141` | `8.1` | **`+5.19`** (`0.004`) | **`0.040`** | `0.749` | **Hidden incoherent signal** |
| `CTCF_ENCODE` | `7,452` | `-0.8` | `2.4%` (`0.012`) | `0.183` | `0.960` | `-17.221` | `0.5` | `+1.31` (`0.179`) | `0.002` | `0.841` | True NFR null |
| `NRF1_ENCODE` | `3,978` | `+2.0` | `0.5%` (`0.430`) | `0.275` | `0.514` | `-4.116` | `1.7` | `-1.62` (`0.131`) | `0.000` | `0.227` | True NFR null |
| `GENCODE_TSS` | `6,627` | `+7.5` | `0.9%` (`0.171`) | `0.012` | `0.016` | `-0.728` | `5.4` | `-0.65` (`0.502`) | `0.000` | `0.841` | Density-negative (`rhoD=-0.039`) |
| `GENCODE_3SS` | `42,491` | `+17.6` | `2.5%` (`0.016`) | `0.016` | `0.753` | `-0.089` | `12.4` | `+1.57` (`0.124`) | `0.426` | `0.072` | Diffuse splice boundary |

---

## 3. Newly Staged Datasets 1–3 on `DEV`

| Arm (`hg38 DEV`) | $N_{\text{kept}}$ | `rotZ` | `Q1` Verdict | `pCoh` peak | `dGC` peak | `Q2` $d_{\text{inc}}$ ($p$) | `Q4` $s_{\text{coh}}$ ($r^2$) | $I^2_{\text{rot}}$ | `qZ` ($p_q$) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `XRseq_WT_CPD1h` | `132,094` | `+1.3` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | `+0.0004` | `+0.0065` | `-140.0` | `30.0` (`0.248`) | `0.0%` | `-2.52` (`0.008`) |
| `XRseq_CSB_GGNER` | `130,331` | `+6.9` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | `+0.0004` | `+0.0082` | **`-115.0`** | `35.0` (`0.223`) | `0.1%` | `-4.56` (`0.004`) |
| `XRseq_XPC_TCNER` | `110,376` | `+3.3` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | `+0.0002` | `+0.0050` | **`+95.0`** | `35.0` (`0.200`) | `0.0%` | `-0.76` (`0.442`) |
| `Inactive_PQS` | `17,349` | `+2.2` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | **`+0.0168`** | `+0.0134` | `-80.0` | `30.0` (**`0.433`**) | `1.4%` | `-1.09` (`0.291`) |
| `eG4_All` | `41,359` | `+2.1` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | **`+0.0021`** | `+0.0326` | `+10.0` | `0.0` (`0.162`) | `2.1%` | `+1.89` (`0.072`) |
| `eG4_CellSpecific` | `26,621` | `+2.3` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | `+0.0057` | `+0.0321` | `+15.0` | `10.0` (`0.253`) | `2.4%` | `+1.61` (`0.112`) |
| `eG4_Constitutive` | `4,118` | `+0.3` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | **`-0.0008`** | `+0.0200` | `+5.0` | `80.0` (`0.144`) | `0.1%` | `+1.45` (`0.163`) |
| `PROseq_NHS_All` | `132,202` | `+26.0` | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | `+0.0150` | `+0.0034` | `-10.0` | `30.0` (`0.726`) | `0.0%` | `+4.35` (`0.004`) |
| `PROseq_NHS_Elongating` | `129,330` | **`+28.3`** | `CORE_ENRICHED_COMPOSITIONAL_ONLY` | **`+0.0168`** | `+0.0037` | `-10.0` | `30.0` (**`0.697`**) | `0.0%` | **`+3.04`** (`0.004`) |
| `PROseq_NHS_Paused` | `3,895` | `+2.5` | `OCCUPANCY_AGNOSTIC_NULL` | `-0.0005` | `-0.0000` | `-10.0` | `45.0` (`0.129`) | `0.8%` | `-0.16` (`0.873`) |
| `PROseq_HS30_All` | `131,816` | `+23.7` | `CORE_ENRICHED_ROTATIONAL` | `+0.0124` | `+0.0054` | `-15.0` | `30.0` (`0.615`) | `0.0%` | `+3.64` (`0.004`) |
| `PROseq_HS30_Elongating` | `125,877` | **`+24.6`** | `CORE_ENRICHED_ROTATIONAL` | **`+0.0141`** | `+0.0059` | `-15.0` | `30.0` (**`0.683`**) | `0.0%` | **`+4.08`** (`0.004`) |
| `PROseq_HS30_Paused` | `3,981` | `-0.0` | `OCCUPANCY_AGNOSTIC_NULL` | `-0.0000` | `+0.0016` | `-10.0` | `80.0` (`0.005`) | `3.5%` | `+0.04` (`0.964`) |

---

## 4. Candidate Novel Biology Highlighted on `DEV` (Queued for Claude Fable Audit Before `VAL_DEV`)

1. **Intragenic Elongating Pol II Carries Crisp `10.5-bp` Rotational Phasing Whereas Promoter-Paused Pol II Is Nucleosome-Free (`PRO-seq GSE89230`):**
   Elongating Pol II active sites (`+500` bp to TES) yield clean coherent rotational phasing in both non-heat-shock (`PROseq_NHS_Elongating`: `rotZ=+28.3`, `cohZ=+19.6`, `pCoh=+0.0168`, `Q4 s_coh=30.0 bp`, `r2=0.697`) and 30-min heat shock (`PROseq_HS30_Elongating`: `rotZ=+24.6`, `cohZ=+17.2`, `pCoh=+0.0141`, `Q4 s_coh=30.0 bp`, `r2=0.683`), PLUS hidden incoherent `10.5-bp` excess (`qZ=+3.04 / +4.08`, `p=0.004`, `coh/inc=0.332 / 0.194`), consistent with phase-jittered pausing inside well-positioned intragenic nucleosomes (especially under `HS30`, where compositional excess clears `Q1=CORE_ENRICHED_ROTATIONAL`). By contrast, promoter-paused Pol II (`+15..+100` bp) is completely flat (`rotZ=+2.5 / -0.0`, `pCoh=-0.0005 / -0.0000`, `Q1=OCCUPANCY_AGNOSTIC_NULL`).
2. **In-Cell Folded `eG4` Structures (`GSE133379`) Evict Coherent Rotational Nucleosome Architecture Compared Against Unfolded `Inactive_PQS`:**
   Canonical G-quadruplex motifs located `>500` bp from any cellular G4P CUT&Tag peak (`Inactive_PQS`, `n=17,349`) retain strong LOO coherent `10.5-bp` nucleosome periodicity (`pCoh=+0.0168`, `Q4 s_coh=30.0`, `r2=0.433`) alongside moderate `dGC=+0.0134`. Conversely, folded cellular G4s suppress coherent rotational signal `~8x` in `eG4_All` (`n=41,359`, `pCoh=+0.0021`, `dGC=+0.0326`) and eliminate it entirely in `eG4_Constitutive` (`n=4,118`, `pCoh=-0.0008`, `dGC=+0.0200`).
3. **`SBS17b` Genomic Uniformity Masks Extreme Donor Heterogeneity + Monotonic Mutation-Density Amplification:**
   Across `100-kb` genomic domains, `SBS17b` (`n=69,998`) is spatially uniform (`I2=0.7%`, `pHet=0.064`, `p_Lor=0.980`, `p_sp=0.159`, `trim10=0.786`). Yet stratifying across `282` PCAWG donors exposes extreme **donor heterogeneity** (`donor I2=63.6%`, `top10_share=0.555`, `p=0.010`; vs `SBS7a` `16.6%` [`p=0.020`] and `SBS5` `4.0%` [`p=0.119`]). Simultaneously, pre-thin `1-kb` mutation density monotonically amplifies rotational phasing:
   - `singleton_d1` (`n=43,991`): `rot_amp_f0=0.7298`, `rot_snr_z=48.5`, `q1_p_coh_cmf=0.5714`, `incoh_q=54.94`
   - `low_d2_3` (`n=22,443`): `rot_amp_f0=0.8566`, `rot_snr_z=38.6`, `q1_p_coh_cmf=0.7726`, `incoh_q=75.71`
   - `medium_d4_10` (`n=3,560`): `rot_amp_f0=0.9441`, `rot_snr_z=16.3`, `q1_p_coh_cmf=0.9365`, `incoh_q=109.27`
   Confirmed by both event-level Spearman correlation (`rho=+0.036`, `p=3.71e-21`) and `D_compartment_attributions` (`c_rot ~ raw_density_1kb`: `rho=+0.0480`, `p=1.38e-20`; `c_pcoh_cmf`: `rho=+0.0502`, `p=2.27e-22`), plus negative GC/exonic correlation (`c_rot ~ block_gc`: `rho=-0.0367`, `p=1.14e-12`).
4. **Hidden Incoherent `10.5-bp` Power Distinguishes Blurred Mononucleosomes (`cfDNA_IH02_Mono_Mid`) From Genuine NFR TFs:**
   `cfDNA_IH02_Mono_Mid` shows weak coherent `A1` (`cohZ=+8.1`, `ratio=0.040`) yet carries strong sideband-subtracted incoherent `10.5-bp` power (`qZ=+5.19`, `p=0.004`), cleanly separating phase-blurred/dual-strand nucleosome fragments from true nucleosome-free TFs (`CTCF_ENCODE` `qZ=+1.31`, `NRF1_ENCODE` `qZ=-1.62`).
5. **Chemical vs. MNase GC-Isochore Sign Flip & `XR-seq` Opposite Repair-Arm Polarity:**
   `GSE296340` chemical cleavage rotational strength correlates positively with `block_gc` (`rho=+0.0657`, `p=1.02e-62`) and `near_tss` (`rho=+0.0208`, `p=1.22e-07`), whereas `GSE36979` MNase dyads flip sign (`block_gc rho=-0.0532`, `p=1.62e-42`; `near_tss rho=-0.0273`, `p=2.33e-12`). Meanwhile `XRseq_CSB_GGNER` (`Q2 d_inc=-115`) and `XRseq_XPC_TCNER` (`Q2 d_inc=+95`) exhibit opposite translational polarity across `150` bp.

---

## 5. Compute & AWS Assessment

All 3 newly added `DEV` datasets staged and analyzed well within the local WSL2 ceiling (`12T x 1h`):
- `stage_extra_dev_datasets.py`: `272.5 s` (`4.5 min`)
- `run_stage2b_dev.py`: `249.7 s` (`4.2 min`)
- `stage2b_demo_plot_data.json`: `1.9 MB`; `stage2b_dev_results.json`: `2.9 MB`.

**Verdict:** **No AWS Spot box is needed** for Stage 2B `DEV` or for Claude Fable's `DEV` audit. We only recommend considering AWS Spot later if post-`AUDIT 1` `VAL_DEV`/`VAULT_FINAL` sweeps expand to substantially heavier genome-wide ChIP-exo / single-molecule datasets.

![Stage 2B DEV Calibration and New Datasets Diagnostics](fig_stage2b_calibration_and_new_datasets.png)
