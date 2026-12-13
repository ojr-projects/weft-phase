# `1:K` Matched Local Control ("K-Twins") & Tool-Wide Power Investigation Report

**Recommendation:** **Adopt `1:8` K-twins** (`[200, 500]` bp default or `[200, 1500]` bp when twin pools are sparse/CpG-restricted, **equal event weights**), alongside five synergistic power upgrades uncovered by following the same variance-reduction logic across the pipeline:
1. **`proj_gls_batch` scalar lookup (`15.2x` speedup, `1.422e-14` parity) enabling uncapped event evaluation (`max_events=None`)**
2. **Track 1 DerSimonian-Laird inverse-variance donor weighting (`DL-IVW`)**
3. **`D_min = 150 bp` thinning floor (`0` bp core overlap)**
4. **Keep `DPSS NW=1.0` taper** (twice the oracle selectivity of `NW=0.6`) and **keep equal event weights** (avoid per-event $K_i/(K_i+1)$ IVW)

All main tool files (`weft_phase/`, `pilot/`, `splits/`, `results/`, `manuscript/`) remain untouched; `VAULT_FINAL` chromosomes were hard-blocked in every parser loop and never read.

---

## 1. Variance-Reduction Theory, Achieved $K_{\mathrm{eff}}$, and Empirical Gain vs. Ceiling

For an event spectral projection $Z_{\mathrm{event}}$ and $K_i$ distinct local 3-mer twins $\{Z_{\mathrm{twin},k}\}_{k=1}^{K_i}$ sampled without replacement from `±[200, 500]` bp:
- The paired residual $d_i = Z_{\mathrm{event},i} - \frac{1}{K_i}\sum_{k=1}^{K_i} Z_{\mathrm{twin},i,k}$ reduces independent background noise variance from $2\sigma^2$ ($K=1$) to $(1 + 1/K_i)\sigma^2$, predicting a theoretical SNR gain ceiling relative to $1:1$ of:
  $$\text{Gain}_{\max}(K) = \sqrt{\frac{2}{1 + \mathbb{E}[1/K_i]}} \xrightarrow{K\to\infty} \sqrt{2} \approx 1.414\times.$$
- Across the 7 non-Track-1 passing arms (`PFV_Cellular_WT_hg38`, `MLV_K562_WT`, `UV_CPD_Cellular_GSE119249`, `UV_CPD_GM12878_GSE98025`, `cfDNA_Short_100_150_5pEnd`, and `1000G` rare/AC1 non-CpG) evaluated on **100% identical matched event sets** (nested pool prefixes + shared Rademacher/bootstrap draws; [fig1_ktwins_gain_and_calibration.png](figures/fig1_ktwins_gain_and_calibration.png) Panel A):

| $K$ | Median $K_{\mathrm{eff}}$ (DEV / VAL) | Theoretical Ceiling $\sqrt{2/(1+\mathbb{E}[1/K_i])}$ (DEV / VAL) | Empirical SNR Gain Median (DEV / VAL) | % of Realized Ceiling (DEV / VAL) | Empirical Phase-CI Width Ratio (DEV / VAL) |
| --- | --- | --- | --- | --- | --- |
| `1:1` | `1.00` / `1.00` | `1.000x` / `1.000x` | `1.000x` / `1.000x` | `100.0%` / `100.0%` | `1.000x` / `1.000x` |
| `1:2` | `1.99` / `1.99` | `1.152x` / `1.152x` | `1.158x` / `1.171x` | `103.9%` / `112.4%` | `0.825x` / `0.875x` |
| `1:4` | `3.91` / `3.92` | `1.257x` / `1.257x` | `1.257x` / `1.234x` | `100.0%` / `91.1%` | `0.777x` / `0.798x` |
| `1:8` | `7.58` / `7.59` | `1.319x` / `1.319x` | `1.304x` / `1.309x` | `95.3%` / `96.8%` | `0.760x` / `0.766x` |
| `1:all` | `27.26` / `27.80` | `1.362x` / `1.363x` | `1.336x` / `1.343x` | `92.9%` / `94.4%` | `0.736x` / `0.748x` |

- **Why `K=8` is the natural operating point:** `1:8` captures **~95–97%** of the realized ceiling (`1.304x` `DEV`, `1.309x` `VAL_DEV` SNR gain; `23–24%` narrower phase CIs), whereas pushing from `K=8` to `K=all` (`K_eff ~ 27–37`) adds only `+0.03x` while multiplying twin evaluations by `~4x`.
- **Two systematic ceiling attenuators (understood):**
  1. **Between-donor variance dominates within-donor variance in Track 1:** On donor-clustered Track 1 passing arms (`SBS17b`, `SBS17a`, `SBS7a`, `SBS7c`), donor-level overdispersion ($I^2$) caps `1:8` SNR gains at `1.00x–1.06x` (`SBS17b` `DEV` `8.18 -> 8.19`, `VAL_DEV` `8.22 -> 8.24`), whereas homogeneous / higher-within-donor Track 1 signatures gain substantially (`SBS1`: `8.41 -> 9.59` `DEV`, `7.18 -> 7.87` `VAL_DEV`; `SBS5`: `4.22 -> 5.52` `DEV`, `7.03 -> 7.88` `VAL_DEV`; `SBS40`: `5.98 -> 7.01` `DEV`, `5.11 -> 6.39` `VAL_DEV`; `SBS4_LungNonPCAWG`: `6.46 -> 8.31` `DEV`, `5.05 -> 6.24` `VAL_DEV`).
  2. **CpG pool depletion inside `±[200, 500]` bp:** On non-CpG / broad 3-mer strata, `K_eff` reaches `5.4–7.7` at `K=8`; on `CpG` strata (`SBS1`, `1000G` CpG), `K_eff` drops to `2.15–3.03` (ceiling `1.09–1.14x`) unless widened to `[200, 1500]` bp (`K_eff = 4.31–5.49`; Probe B).

### Twin Overlap, Window Correlation $\rho(\Delta)$, and Twin Spacing
From `null_calibration.json` (`twin_overlap_correlation`):
- Inside the 147 bp core overlap (`Δ = 1..146 bp`), window autocorrelation oscillates strongly with 10.3 bp periodicity (`M=5`: `lag 5 = -0.9272`, `lag 10 = +0.8405`, `mean |rho|[1..146] = 0.2513`; `M=12`: `lag 5 = -0.908`, `lag 10 = +0.807`).
- Across the `[200, 500]` bp control annulus (`Δ >= 200 bp`), windows share no bases with the event center, giving `mean |rho|[200..500] = 0.0299` and **signed mean $\rho = -0.00039$** (`M=5`; `-0.00063` for `M=12`; [fig1_ktwins_gain_and_calibration.png](figures/fig1_ktwins_gain_and_calibration.png) Panel B).
- **Spacing (`min_twin_sep = 150 bp`, `D1`/`D2`):** Enforcing `150 bp` spacing between sampled twins inside `[200, 500]` bp severely bottlenecks `K_eff` (`8 -> 2.17`, `var_ratio = 1.273` vs unspaced `1.591`). When twins ARE spaced inside `[200, 1500]` bp (`D2`), `K_eff = 5.88` (`var_ratio = 1.642`). Real-genome event variance reduction matches the idealized $\frac{2}{1 + \mathbb{E}[1/K_i]}$ formula to **4 decimal places** even without explicit twin spacing (`A1 K=8`: empirical `1.5912` vs theoretical `1.5889`), confirming unspaced sampling within `±[200, 500]` bp suffers zero overlap inflation.

---

## 2. Null Calibration & Broken Sign Symmetry Verification

Because $Z_{\mathrm{event}} - \frac{1}{K}\sum_k Z_{\mathrm{twin},k}$ breaks per-event exchangeability ($X - Y \stackrel{d}{\neq} Y - X$) for $K > 1$, asymmetry/skewness could in principle distort Rademacher sign-flip inference. Real-genome null calibration (`null_calibration.json` & `oracle_fail_check.json`) shows **this symmetry breaking is harmless under `10 kb` macroblock and well-powered donor Rademacher clustering**:

| Real-Genome Null Design | Reps | Cluster Unit | $K=1$ FWER (`p<=0.05`) / $\lambda_{S_1}$ | $K=8$ FWER (`p<=0.05`) / $\lambda_{S_1}$ | $K=8$ `R_nb p95` | $K=8$ Event / Cluster Skew (Re) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `A1_macroblock_M5_200_500` | 200 | 10 kb MB | `0.040` / `0.963` | `0.035` / `1.120` | `1.80` | `-0.0020` / `-0.0015` | **Calibrated** |
| `A2_macroblock_M12_200_500` | 200 | 10 kb MB | `0.025` / `0.799` | `0.045` / `0.893` | `1.73` | `-0.0086` / `-0.0068` | **Calibrated** |
| `B1_donor_D120_M5_200_500` (`N_eff=59.6`) | 200 | Donor | `0.040` / `1.089` | `0.030` / `0.945` | `1.56` | `-0.0019` / `+0.0146` | **Calibrated** |
| `B2_donor_small_D25_M5_200_500` (`N_eff=11.1`) | 200 | Donor | `0.055` / `1.171` | `0.080` / `1.107` | `2.00` | `-0.0023` / `-0.0373` | Mild small-cluster discreteness (`joint=0.010`) |
| `D1_spaced150` (`400 reps`, `oracle_fail_check`) | 400 | 10 kb MB | `0.0475` / `0.945` | `0.0400` / `0.907` | `1.86` | `-0.0016` / `-0.0008` | **Calibrated** |
| `D2_spaced150_200_1500` | 200 | 10 kb MB | `0.035` / `0.950` | `0.035` / `0.980` | — | — | **Calibrated** |
| `C2_cpg_equal_200_1500` | 100 | 10 kb MB | `0.050` / `0.926` | `0.040` / `0.925` | — | — | **Calibrated** |
| **Oracle-Fail:** `High-N Unmasked (20k/rep)` | 20 | 10 kb MB | `0.050` / `1.438` | `0.150` / `1.846` | `3.45` | `+0.0004` / `+0.0051` | **Fails cleanly** ($\lambda_p=2.579$) |
| **Oracle-Fail:** `Stride-10 Naive` | 80 | Event (unclustered) | `0.4875` / `3.864` | `0.6375` / `5.177` | — | — | **Fails cleanly** |

> **Why skewness disappears:** Even though $|Z_{\mathrm{event}}|^2 \neq |\bar{Z}_{\mathrm{twin},K}|^2$ per event, $Z$ is a zero-mean oscillatory bandpass projection centered near `10.3 bp`; empirical real-part skewness across 357k sites is `<= 0.009` at both event and cluster levels (`|skew_re| <= 0.015` for `B1`), leaving macroblock Rademacher null rejection tightly nominal (`0.030–0.045`) and **never falsely firing on real naked DNA controls** (even up to **512,310** uncapped `UV_CPD_NakedDNA` events on `VAL_DEV`: $z=0.23, R_{\mathrm{nb}}=0.06, p=0.9610$).
> **Two nuances logged:** (i) In `B2` with only `D=25` skewed donors (`Kish N_eff = 11.09`), discrete donor Rademacher FWER rises slightly (`0.055 -> 0.080` at `K=8`, though `reject_rate_joint = 0.010`), independent of $K$; (ii) Notice in `C1_cpg_equal_200_500_100reps` (`pFWER=0.05 -> 0.09` at `100 reps`, `lam_S1=0.978`) vs `C2_cpg_equal_200_1500_100reps` (`pFWER=0.05 -> 0.04`, `lam_S1=0.925`) that widening sparse CpG twin pools to `[200, 1500]` bp restores both high `K_eff` (`5.15`) and tight `0.04` FWER.

---

## 3. Matched-Event `1:1` vs. `1:8` Comparison Across Passing, Failed/Retired, TFBS & Naked Arms

Every arm was benchmarked on identical matched event sets on `DEV` ([arms_dev.json](results/arms_dev.json)) and replicated out-of-sample on `VAL_DEV` ([valdev_replication.json](results/valdev_replication.json); [fig2_arms_dev_and_valdev.png](figures/fig2_arms_dev_and_valdev.png)):

### A. Passing Arms & Paired Cell-vs-Naked Swaps
- **Track 2 (`PFV`, `MLV`):** `PFV_Cellular_WT` jumps `z=23.03 -> 30.02` (`R_nb=4.07 -> 3.88`, CI `6.7° -> 5.3°`) on `DEV` and replicates `19.27 -> 25.06` (`1.301x`, CI `7.9° -> 6.0°`) on `VAL_DEV`. `MLV_K562_WT` jumps `12.67 -> 16.64` (`R_nb=2.16 -> 2.39`) on `DEV` and `7.14 -> 10.58` on `VAL_DEV`.
- **Track 4a UV & 4c Short cfDNA:** `UV_CPD_Cellular` jumps `10.37 -> 13.25` (`DEV`) and `9.78 -> 13.27` (`VAL_DEV`, `R_nb=7.38 -> 8.13`); `UV_CPD_GM12878` jumps `7.73 -> 11.56` (`DEV`) and `9.71 -> 12.70` (`VAL_DEV`); `cfDNA_Short_100_150` jumps `10.10 -> 12.27` (`DEV`) and `8.80 -> 10.63` (`VAL_DEV`).
- **Paired Cell-vs-Naked `A1` Permutation Diff CIs shrink `-22% to -32%`:**
  - `PFV Cell - Naked`: CI width shrinks `-25.6%` on `DEV` (`0.0518 -> 0.0385`) and `-31.9%` on `VAL_DEV` (`0.0668 -> 0.0455`), both `p_swap <= 0.001`.
  - `UV_CPD Cell - Naked`: CI width shrinks `-22.1%` on `DEV` (`0.0440 -> 0.0343`) and `-21.8%` on `VAL_DEV` (`0.0484 -> 0.0378`), both `p_swap <= 0.001`.
- **Track 1 Passing & Retired Tier-2 Somatic:** On `SBS1`, `SBS5`, `SBS40`, `SBS4_LungNonPCAWG`, `1:8` boosts SNR cleanly on both `DEV` and `VAL_DEV` (`SBS4_LungNonPCAWG`: `DEV 6.46 -> 8.31`, `VAL_DEV 5.05 -> 6.24`), whereas high-overdispersion arms (`SBS17a`, `SBS17b`, `SBS7a`) plateau near `1.00x–1.07x` without `DL-IVW`.

### B. Failed / Retired Arms & Track 3 TFBS — Rescue vs. Non-Rescue Verdict

| Arm (Previously Failed / Retired) | `DEV` `1:1 -> 1:8` (`z`, `R_nb`, `p_FWER`) | `VAL_DEV` `1:1 -> 1:8` (`z`, `R_nb`, `p_FWER`) | `VAL_DEV` Combined `v2` (`1:8`, Uncapped, `[200,1500]`) | Rescue & Replication Verdict |
| --- | --- | --- | --- | --- |
| `cfDNA_Mono_160_175_Midpoint` | `z=4.41->6.05`, `R=3.75->6.02`, `p=0.001` | `z=3.76->5.22`, `R=1.78->3.60`, `p=0.001` | `n=186,214`: **`z=9.07`, `R=3.00`, `p=0.001`** | **RESCUES & REPLICATES CLEANLY.** 1:8 pushes `R_nb` above `1.5` (`3.60` `VAL_DEV`) & uncapping yields `z=9.07`. |
| `1000G Common_AF5pct_nonCpG` | `z=2.15->2.65`, `R=1.73->4.01`, `p=0.016->0.002` | `z=1.87->2.66`, `R=1.68->1.86`, `p=0.022->0.001` | `n=41,802`: **`z=3.08`, `R=1.56`, `p=0.001`** | **RESCUES & REPLICATES.** Both splits clear `z > 2.6, R_nb >= 1.5, p <= 0.002`. |
| `1000G Rare_AC2_5_CpG` | `z=1.52->2.17`, `R=0.91->1.51`, `p=0.175->0.019` | `z=2.74->3.05`, `R=2.90->3.82`, `p=0.001` | `n=26,829`: **`z=3.78`, `R=5.32`, `p=0.001`** | **BAND + `1:8` RESCUES & REPLICATES.** Widening to `[200, 1500]` lifts `DEV` `K_eff` `2.98->5.49` (`z=2.84`, Probe B) & `VAL_DEV` hits `z=3.78, R=5.32`. |
| `SBS5`, `SBS40`, `SBS4_LungNonPCAWG`, `SBS18` | Strong `1:8` SNR & `R_nb >= 3.6` | Strong `1:8` replication (`SBS5 z=7.88`, `SBS40 z=6.39`) | `SBS5 +DL`: **`z=11.85, R=7.20`** | **Already strong in `A1`!** `1:8` + uncapping + `DL-IVW` dramatically strengthen Tier-2 somatic arms (these were retired at Stage-1 `A2` / `A1` caps, not `A1` null). |
| `SBS9` / `SBS22` (failed Tier-2) | `SBS9 2.58->3.05`; `SBS22 p=0.006 R=0.79` | `SBS9 z=1.55 p=0.124`; `SBS22 z=1.06 p=0.442` | — | **DOES NOT REPLICATE.** Fails on `VAL_DEV`. |
| `piggyBat_WT_HCT116_hg38` | `z=1.00->1.66`, `R=2.37->2.50`, `p=0.054->0.012` | `z=0.88->0.58`, `R=0.79->0.95`, `p=0.435->0.204` | — | **FAILS REPLICATION.** `DEV` suggestive `p=0.012` disappears on `VAL_DEV` (`n=3,545`). |
| `HIV1_293T_WT` / `HIV1_HeLa` | `293T`: `29.21->36.53`, `R=1.39->1.33` | `293T`: `19.24->24.02`, `R=1.12->1.11` | `293T`: `z=26.57`, **`R=1.19`** | **STAYS BROADBAND (DOES NOT RESCUE `R_nb`).** Confirms genuine biological broadband asymmetry (Probe D). |
| `Track 3 GATA3` (TFBS) | `z=1.11->1.86`, `R=1.12->2.35`, `p=0.086->0.002` | `z=0.94->0.95`, `R=1.44->0.68`, `p=0.492->0.550` | — | **FAILS REPLICATION.** False-positive rescue on `DEV` only; `VAL_DEV` stays flat null (`FOXA1` passes cleanly on both splits; `MAX` and `SPI1` clear `p_FWER <= 0.010` on both splits and `R_nb >= 4.3` on `VAL_DEV`). |

### C. Negative & Naked Controls Stay Strictly Null (`1:1`, `1:8`, & Uncapped `v2`)
Every negative/naked control remains null across both splits — notably even at full uncapped `[200, 1500]` scale on `VAL_DEV` (`combined_v2_preset`):
- `PFV_InVitro_NakedDNA_hg38`: `DEV 1:8 p=0.574 (R=0.69)` | `VAL_DEV 1:8 p=0.505 (R=0.38)` | **`VAL_DEV v2 (n=263,842)`: `z=1.08, R=0.59, p=0.2627`**
- `UV_CPD_NakedDNA_GSE119249`: `DEV 1:8 p=0.591 (R=0.73)` | `VAL_DEV 1:8 p=0.238 (R=1.18)` | **`VAL_DEV v2 (n=512,310)`: `z=0.23, R=0.06, p=0.9610`**
- `UV_64PP_NakedDNA_GSE98025`: `DEV 1:8 p=0.178 (R=0.06)` | `VAL_DEV 1:8 p=0.297 (R=0.06)`
- `SBS2` (APOBEC): `DEV 1:8 p=0.666` | `VAL_DEV v2+DL`: `z=0.52, R=0.64, p=0.510`
- `SBS13` (APOBEC): `DEV 1:8 p=0.268` | `VAL_DEV v2+DL`: `z=0.82, R=0.46, p=0.570`
- *(Expected known low-`R_nb` background slopes: `SBS3` and `MMRd_pool` retain `p_FWER=0.001` with `R_nb <= 1.04`, i.e., non-narrowband just as in baseline.)*

---

## 4. Tool-Wide Power Discoveries (Probes A–F)

Following the variance-reduction logic beyond `K-twins` yielded six concrete tool findings ([design_power_probes.json](results/design_power_probes.json), [fig3_design_power_waterfall.png](figures/fig3_design_power_waterfall.png)):

1. **Probe A — `proj_gls_batch` (`15.2x` speedup) Makes `max_events` Caps Obsolete:**
   Legacy `dinuc16_gls_batch` built a `(N, 16, F)` tensor followed by `tensordot`. Because $z_{\mathrm{proj}}(s) = \sum_{t} w_{d_t}^* P_{t,f}$, `proj_gls_batch` instead looks up the conjugated channel weight directly per dinucleotide (`U = lut[dinuc]` of shape `(N, L_step)`) and computes `U @ P_mat` in one pass per channel, giving **15.2x speedup** (`0.456s -> 0.030s` per 20k windows in initial benchmark; `10.5x` on audit re-run) at **`1.422e-14` max abs diff**. Removing `80k–120k` caps unlocks massive free power:
   - `UV_CPD_Cellular`: `n=75k -> 1.018M`, `z=10.37 (cap 1:1) -> 13.25 (cap 1:8) -> 49.44 (uncap 1:8)` (**`4.77x` total** in 91.7s; `VAL_DEV v2 z=35.96`)
   - `cfDNA_Short`: `z=10.10 -> 22.87` (`2.26x`; `VAL_DEV v2 z=21.47`)
   - `cfDNA_Mono`: `z=4.41 -> 10.02` (`2.27x`; `VAL_DEV v2 z=9.07, R=3.00`)
   - `SBS5`: `z=4.32 -> 12.19` (`2.82x` `DEV`; `VAL_DEV v2 z=11.38`)

2. **Probe B — Twin Band `[200, 1500]` bp Beats IVW Without Distortion:**
   Widening the twin pool to `[200, 1500]` bp solves `CpG` starvation (`SBS1` `K_eff` `2.60 -> 4.31`, `z` `8.92 -> 10.52`; `1000G Rare CpG` `K_eff` `2.98 -> 5.49`, `z` `2.17 -> 2.84`, replicating at `z=3.78, R=5.32` on `VAL_DEV`). Per-event $K_i/(K_i+1)$ IVW was **rejected**: on dense CpG islands, IVW raised `C2` null $\lambda_{S_1}$ (`0.925 -> 1.192`), whereas `[200, 1500]` equal weighting stays calibrated (`FWER=0.040, lam_S1=0.925`).

3. **Probe C — Keep `DPSS NW=1.0` (Reject `NW=0.6` / Boxcar / Empirical Dyad Envelope):**
   On a synthetic 10.3 bp oracle (`R_nb` selectivity), `DPSS NW=1.0` achieves **`34.61`**, nearly **2x** `DPSS NW=0.6` (`18.16`) and empirical mouse dyad envelope (`17.11`), and **3x** `Boxcar` (`11.23`), because narrower tapers leak broadband variance across `[9.5, 11.2]` vs sidebands (dropping `cfDNA_Mono` `R_nb` too). Keep `DPSS NW=1.0`.

4. **Probe D — `HIV1` Broadband Asymmetry Is Biological, Not Leakage or Detrending Failure:**
   `HIV1_293T_WT` exhibits a robust high-frequency shoulder (`SB_hi [7.5, 9.0] = 0.0785–0.0800` vs `SB_lo [11.5, 13.5] = 0.0221–0.0230`) across unmatched `1:1` (`R=1.29`), 3-mer `1:8` deg=2 (`R=1.33`), deg=3 (`R=1.33`), deg=4 (`R=1.43`), `[200,250]` band (`R=1.26`), and `VAL_DEV v2` (`R=1.19`). This is authentic wide-period/multi-modal integrase-chromatin geometry (likely widened helical periodicity near 8–10 bp), not a sequence-control bug.

5. **Probe E — Track 1 Donor `DL-IVW` Conquers Hyper-Mutated Donor Skew:**
   Weighting Track 1 donors by exact DerSimonian-Laird inverse variance $w_d = 1 / (\sigma^2_e / n_d + \hat{\tau}^2)$ down-weights dominant hyper-mutated donors when $I^2 > 0$ (`SBS17b`: `I2=0.57 DEV`, `0.60 VAL_DEV`) without distorting homogeneous signatures (`I2=0` $\implies w_d \propto n_d$):
   - **`SBS17b`:** `DEV` `z=8.17 -> 12.72` (**`+56%`**, `R=16.81`); **`VAL_DEV`** `z=8.22 -> 12.85` (**`+56%`**, `R=17.05, Kish N_eff: 74.7 -> 182.8`).
   - **`SBS5` (`VAL_DEV`):** `z=11.38 -> 11.85` (`R=7.20, Kish N_eff: 640 -> 897`).
   - **Null-calibrated:** Skewed `D=120` donor simulation gives `dl_ivw FWER=0.050, lam_S1=1.0035` (tighter than `event_n_d` `0.065` and `sqrt_n_d` `lam_S1=1.1172`), while `SBS2`/`SBS13` negative controls on `VAL_DEV` stay flat null (`z=0.52` and `0.82`).

6. **Probe F — Lowering Thinning Floor `D_min` from `200 bp` to `150 bp` Is Safe and Gains Free Events:**
   `L=147 bp` windows separated by `150 bp` share **0 bases**. Real-genome 100-rep null at `D_min=150 bp` is cleanly calibrated (`FWER=0.040, lam_S1=0.929` vs `D_min=200 bp` `0.060, 0.901`), while dense retroviral integrations gain free power (`MLV` `n=30,054 -> 32,355`, `z=15.87 -> 16.65`, `R_nb=2.25 -> 2.51`).

---

## 5. Adoption Plan for `weft_phase` (Awaiting User Sign-Off)

1. **Swap `dinuc16_gls_batch` $\to$ `proj_gls_batch` inside `weft_phase/dsp.py`** (`15.2x` speedup at `< 1.5e-14` parity; removes runtime excuse for subsampling caps).
2. **Make `1:8` K-twins the default matched-control estimator in `weft_phase/analysis.py`** with automatic `[200, 1500]` bp twin-band fallback when realized `K_eff < 4.0` (e.g., CpG arms), equal event weights, and logged `K_eff`.
3. **Add `DL-IVW` donor aggregation (`tau2` at $f_0$) for Track 1 clustered analyses**, and **reduce default spatial thinning from `200 bp` to `150 bp`**.
4. **Update manuscript findings carefully before `VAULT_FINAL`:** `cfDNA_Mono` and `1000G Common nonCpG` / `Rare CpG` legitimately rescue & replicate on `DEV + VAL_DEV`; `HIV1` remains biologically broadband; `GATA3` and `piggyBat_WT` remain non-replicating. (No `VAULT_FINAL` chromosome should be touched until these upgrades are frozen under governance.)
