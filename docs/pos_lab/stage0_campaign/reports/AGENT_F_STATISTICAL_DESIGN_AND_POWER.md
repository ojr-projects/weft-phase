# Exp T-TSS Stage 0 — Statistical Design, Measurement Ceiling, and Power Framework

**Author:** Agent F (`power-design`) — Statistical Design, Power and Measurement Ceiling  
**Track:** `Exp T-TSS` (Tier 1 · Rank 0: Cross-Species Sequence-Encoded TSS `+1/−1` Dyad Positioning Survey & Evolutionary Displacement)  
**Governance Stage:** **STAGE 0 DESIGN ONLY** — Zero biological positioning outcomes computed; zero `VAL_DEV`/`VAULT_FINAL` access; zero production Monte Carlo sweeps launched; zero modifications to `investigations/tree_of_life/pos_lab/` or any existing tracked file. All numerical tables are exact closed-form analytical calculations verified in single-threaded `scipy.stats` (`OMP_NUM_THREADS=1`, zero biological data).  
**Governing Contracts:** [`AGENTS.md`](../../../../AGENTS.md) · [`docs/DEV_INSIGHTS.md`](../../../DEV_INSIGHTS.md) (§9) · [`docs/TOL_AWS_75_25_MASTER_PLAN.md`](../../../TOL_AWS_75_25_MASTER_PLAN.md) (§2 `B1`, `W1`) · [`docs/pos_lab/BLUEPRINT_TIER1_T_TSS.md`](../../BLUEPRINT_TIER1_T_TSS.md) (§§4–6) · [`core_method_synthesis.md`](../../../../core_method_synthesis.md) · Read-only interfaces: [`pos_lab/inference_bounds.py`](../../../../investigations/tree_of_life/pos_lab/inference_bounds.py), [`pos_lab/array_fit.py`](../../../../investigations/tree_of_life/pos_lab/array_fit.py), [`choice_lab/projector.py`](../../../../investigations/tree_of_life/choice_lab/projector.py).

---

## Executive Summary & Non-Negotiable Statistical Conclusions

1. **Two-Regime Physical Resolution Law (§1):** Exact Debye-Waller attenuation $\exp(-2\pi^2 \sigma_D^2 / 10.3^2)$ drops `10.3 bp` harmonic amplitude to **`0.1874`** at $\sigma_D = 3.0\text{ bp}$ (`28.5×` sample-size inflation) and **`0.00955`** at $\sigma_D = 5.0\text{ bp}$ (`10,971×` sample-size inflation). Moreover, an **unblurred** rotational log-score predictor flips to **strictly negative expected log-score gain** whenever $\sigma_D > 1.930\text{ bp}$ (Theorem 1.1). Consequently:
   - **Fine sub-turn rotational register** ($\Delta \phi \bmod 10.3\text{ bp}$) is strictly resolvable **only** on chemical cleavage maps (`H4S47C`/`H3Q85C`, $\sigma_{\text{assay}} \approx 1\text{--}2\text{ bp}$) paired with narrow-initiation TSSs ($\sigma_{\text{TSS}} \lesssim 1.5\text{ bp}$).
   - **Continuous whole-turn / translational evolutionary displacement** ($\Delta d \sim 10\text{--}30\text{ bp}$) survives high-to-typical paired-end MNase ($R_{\Delta,\text{tr}} \approx 0.45\text{--}0.88$), **provided** per-promoter reliability $R_\Delta$ is empirically quantified, predictions are forward-blurred by the measured assay point-spread function (PSF), and systematic AT/exonuclease bias is controlled.
   - **Single-end MNase** ($\sigma_{\text{assay}} \approx 12\text{--}20\text{ bp}$) fails individual-promoter resolution for both regimes ($R_{\Delta,\text{fine}} \le 0.013$, $R_{\Delta,\text{tr}}(12\text{ bp}) \le 0.24$) and is ineligible for individual-promoter Objective 4 testing.
2. **Objective 4 Primary Endpoint & Selection-Bias Proof (§2):** Replace unstable argmax peak-calling on sparse MNase promoters with a **Symmetric Cross-Species Distributional Log-Score Contrast** ($\Delta g_{AB}^{\text{evo}}$ in nats/ortholog-pair) paired with **Continuous Signed Expectation Residual Shift** anchored in a conserved flanking coordinate frame (breaking shared-TSS subtraction) and an exact **Coarse-Turn + Fine-Register Log-Likelihood Decomposition**. Dichotomizing shifts into binary `>= 1`-turn movement wastes **`36%–87%`** of statistical efficiency (`1.57×–7.63×` $N$ penalty). Conditioning on **predictor-only** large shifts ($|\hat{\Delta}| > c$) preserves null Type-I error but **inflates apparent $R^2$ by `2.4×–7.5×`** while **strictly reducing power** under a linear model (`NCP_ratio = 0.528` at top 5%). Therefore, **all-supported-pairs analysis is mandatory as the primary endpoint**.
3. **Full Baseline Hierarchy & Gap-Free 77/91-Rival Specificity Gate (§3):** Any rotational claim must clear the nested sequence baseline hierarchy (`B0` TSS/assay profile $\to$ `B1` link-additive + composition-cubic + broad AT/GC wave $\to$ `B2` poly(dA:dT) + TATA/Inr/breadth + `5'-UTR`/CDS boundary + repeats $\to$ `B3` `nuCpos`/regularized positional $k$-mer incumbent $\to$ `B4` matched-promoter signal exchange swap) **and** beat the complete gap-free `build_competitor_grid()` (`91` frequencies; `77` off-band rivals on half-base grids, `76` live 1-df rivals on integer-base grids). As proven by the ***S. pombe* Hermes `Steer 206` lesson** (where `10.67 bp` beat `10.3 bp` once the `[10.6, 11.5] bp` shoulder was restored), sparse hand-picked sidebands produce false specificity passes.
4. **Compact-Genome `5,000`-Unit Floor & `75/25` `B1`/`W1` Validity (§4):** Single yeast species contain only `~4,800–5,100` genes total (`~2,000–3,000` eligible 1:1 orthologs on `75% DEV`, `~670–1,000` on `25% VAULT_FINAL`) — structurally incapable of meeting the `N_dev >= 5,000` floor on their own. Multi-branch pooling clears `5,000` effective units only if orthogroup reuse and shared-branch/lab correlation are explicitly penalized via two-way clustering (`DEFF = 1 + (K-1)ρ_og + (N_og-1)ρ_br`); even $\rho_{\text{br}} = 0.001$ collapses `15,000` raw pairs to `N_eff = 2,500`. An explicit **pre-outcome O.J.R. floor ruling** is required before locking any compact-genome track. Under `75/25`, disjoint chromosomes alone do **not** guarantee `B1` conditional validity $P_0(p_v \le u \mid \mathcal{F}_{\text{dev}}) \le u$: cross-split library/hybrid/batch coupling of $\rho = 0.20$ inflates conditional Type-I error at $Z_{\text{dev}} = 3.0$ from `2.50%` to **`8.26%`**.
5. **Blinded Stage 1A Ceiling Gate & Prospective Matched-Group Alternative (§5):** Before computing any sequence-to-map outcome, every species pair must pass a **Blinded Stage 1A Measurement-Ceiling Gate** (map split-half reliability, TSS replicate Debye-Waller attenuation, alignment anchor error, and a `< 2 min`, `R = 20–40` adversarial wiring probe) routing each dataset prospectively into Tier 1 (fine + coarse), Tier 2 (coarse-only), Tier 3 (**Matched-Group Aggregate Displacement Alternative**, registered *before* outcome access, never as post-hoc rescue), or Tier 4 (`STOP_AT_CEILING`).

---

## 1. Replicate Reliability, Measurement Error, and Physical Attenuation Ceiling

### 1.1 Exact Per-Promoter Localization Variance Decomposition

For promoter $i$ in species $s \in \{A, B\}$, let $d_{i,s}^{\text{true}}$ denote the true cellular `+1` (or `-1`) nucleosome dyad offset relative to the true primary transcription start site $t_{i,s}^{\text{true}}$ inside the fixed downstream scoring window $W = [+20, +160]\text{ bp}$. When physical nucleosome fragment centres (or chemical cleavage dyads) are accumulated from $M_{i,s}$ independent mapped reads in $W$ and anchored to an experimentally measured TSS $\hat{t}_{i,s}$, the observed promoter centroid (or read-weighted dyad offset) $\bar{y}_{i,s} = \sum_{x \in W} x \, y_{i,s}(x)$ has total localization error variance:
$$\sigma_{\text{meas},i,s}^2 \;=\; \sigma_{\text{map},i,s}^2 + \sigma_{\text{TSS},i,s}^2 + \sigma_{\text{aln},i}^2, \qquad \sigma_{\text{map},i,s}^2 \;=\; \sigma_{\text{assay},s}^2 + \sigma_{\text{bias},i,s}^2 + \frac{\sigma_{\text{fuzz},i,s}^2}{M_{i,s}^{\text{eff}}},$$
where each component is physically distinct and behaves differently under sequencing depth and promoter averaging:

| Error Component | Symbol | Physical Origin & Typical Magnitude | Scales with Read Depth $M_i$? | Scales with Group Size $G$? |
|---|---|---|---|---|
| **Assay localization floor** | $\sigma_{\text{assay},s}$ | H4S47C/H3Q85C chemical cleavage: **`1.0–2.0 bp`** (cleavage geometry & deconvolution); Paired-end MNase (`120–170 bp` fragments): **`5.0–10.0 bp`** (variable linker trimming & over-digestion); Single-end MNase (inferred fragment length): **`12.0–20.0 bp`**. | **No** (irreducible per-locus systematic/chemistry blur) | **Partially** (random component $\propto 1/\sqrt{G}$; sequence-coupled digestion bias does **not** average out) |
| **Sequence/digestion bias** | $\sigma_{\text{bias},i,s}$ | MNase A/T end-cutting preference & exonuclease nibbling (correlated with local `WW-SS` sequence, creating spurious sequence-map covariance!). Zero for true chemical cleavage (`H4S47C`/`H3Q85C`) when properly centered. | **No** | **No** — must be removed by chemical validation, naked-DNA digestion controls, or matched swaps |
| **Sampling fuzziness** | $\sigma_{\text{fuzz},i,s} / \sqrt{M_{i,s}^{\text{eff}}}$ | Biological cell-to-cell dyad dispersion ($\sigma_{\text{fuzz}} \approx 10\text{--}25\text{ bp}$, up to $35\text{ bp}$ for diffuse/array-shifted promoters) divided by effective independent read count $M_{i,s}^{\text{eff}} = M_{i,s} / \text{DEFF}_{\text{PCR/dup}}$ in $W$. | **Yes** ($\propto 1/M_i$) | **Yes** ($\propto 1/\sqrt{G}$) |
| **TSS anchor jitter** | $\sigma_{\text{TSS},i,s}$ | Experimental initiation anchor error + biological initiation breadth (sharp TATA/Inr CAGE/PRO-cap: **`0.5–1.5 bp`**; moderate promoters: **`2.0–4.0 bp`**; dispersed/broad promoters: **`5.0–10.0 bp`**). *Note: a constant shift $\delta_0$ rotates phase without attenuating amplitude; random jitter $\sigma_{\text{TSS}}$ attenuates exponentially.* | Partially (tag sampling only; biological breadth does not shrink) | **Yes** for random jitter; **No** for systematic assay offset (e.g., 1-bp CAGE cap-G shift) |
| **Orthology alignment error** | $\sigma_{\text{aln},i}$ | Objective 4 only: coordinate mapping error across species (`0.0 bp` in indel-free syntenic blocks; **`1.0–3.0 bp`** near small indels; **`> 5 bp`** in gapped/low-identity promoters, which must be masked or excluded). | **No** | **Yes** if unbiased; **No** if systematic indel drift |

### 1.2 Exact Difference-Score Reliability $R_\Delta$ and Debye-Waller `10.3 bp` Attenuation

For **Objective 4** (evolutionary displacement $\Delta d_i = d_{i,A} - d_{i,B}$ between orthologous promoters in species $A$ and $B$), errors in the two independently measured species **add in variance**, while the true signal variance is the **evolutionary difference variance** $\text{Var}(\Delta d_{\text{true}})$ (typically much smaller than the within-species cross-promoter variance because orthologous promoters are conserved!). Assuming conditionally independent measurement errors across species $A$ and $B$ (a best-case assumption violated by shared-lab/shared-hybrid batches, see §4.2), the **difference-score reliability** is:
$$R_\Delta \;=\; \frac{\text{Var}(\Delta d_{\text{true}})}{\text{Var}(\Delta d_{\text{true}}) + \sigma_{\text{meas},A}^2 + \sigma_{\text{meas},B}^2 + \sigma_{\text{aln},AB}^2} \;=\; \frac{\sigma_{\Delta,\text{true}}^2}{\sigma_{\Delta,\text{true}}^2 + \sigma_{\text{diff,noise}}^2},$$
where $\sigma_{\text{diff,noise}} = \sqrt{\sigma_{\text{meas},A}^2 + \sigma_{\text{meas},B}^2 + \sigma_{\text{aln},AB}^2}$. Under classical errors-in-variables attenuation, the maximum observable correlation between even a **perfect** predictor of $\Delta d_{\text{true}}$ and the observed difference $\Delta \bar{y}$ is bounded above by $\sqrt{R_\Delta}$, and any true predictor with latent correlation $r_{\text{true}}$ suffers observed correlation and variance-explained attenuation:
$$r_{\text{obs}} \;=\; r_{\text{true}}\sqrt{R_\Delta}, \qquad R^2_{\text{obs}} \;=\; R^2_{\text{true}} \cdot R_\Delta, \qquad N_{\text{req}} \;=\; \frac{N_{\text{req,ideal}}}{R_\Delta}.$$

For the **`10.3 bp` fine rotational harmonic** ($f_0 = 1/10.3\text{ bp}^{-1}$), Gaussian localization jitter $D \sim \mathcal{N}(0, \sigma_D^2)$ acts as a low-pass filter multiplying the complex Fourier coefficient by its characteristic function — the **Debye-Waller attenuation factor**:
$$A_{\text{DW}}(\sigma_D) \;=\; \bigl|\mathbb{E}\bigl[e^{2\pi i D / 10.3}\bigr]\bigr| \;=\; \exp\!\left(-\frac{2\pi^2 \sigma_D^2}{10.3^2}\right), \qquad A_{\text{DW}}^2(\sigma_D) \;=\; \exp\!\left(-\frac{4\pi^2 \sigma_D^2}{10.3^2}\right).$$
Because spectral SNR scales with $A_{\text{DW}}(\sigma_D)$, required sample size inflates as **$1 / A_{\text{DW}}^2(\sigma_D)$**:

**Table 1.1 — Exact Debye-Waller `10.3 bp` Harmonic Attenuation & Sample-Size Inflation Ceiling:**

| Jitter SD $\sigma_D$ (bp) | Amplitude Retention $A_{\text{DW}}(\sigma_D)$ | Power / $R^2$ Retention $A_{\text{DW}}^2(\sigma_D)$ | Sample-Size Inflation $1 / A_{\text{DW}}^2(\sigma_D)$ | Physical Regime Interpretation |
|---:|---:|---:|---:|---|
| `0.5 bp` | `0.954550` | `0.9112` | `1.10×` | Ideal single-bp chemical cleavage + sharp CAGE |
| `1.0 bp` | `0.830223` | `0.6893` | `1.45×` | High-res H4S47C/H3Q85C + narrow TSS |
| `1.5 bp` | `0.657943` | `0.4329` | `2.31×` | Typical chemical map + sharp TSS (single species) |
| **`1.930 bp`** | **`0.500000`** | **`0.2500`** | **`4.00×`** | **Exact sign-flip threshold for unblurred log-score (Theorem 1.1)** |
| `2.0 bp` | `0.475093` | `0.2257` | `4.43×` | Upper edge of single-species chemical resolution |
| `2.5 bp` | `0.312584` | `0.0977` | `10.2×` | Chemical × Chemical pair difference (high depth $M \ge 200$) |
| **`3.0 bp`** | **`0.187393`** | **`0.0351`** | **`28.5×`** | **Hard practical ceiling for sub-turn rotational register** |
| `3.5 bp` | `0.102361` | `0.0105` | `95.4×` | Rotational phase severely blurred; high-$N$ aggregate only |
| `4.0 bp` | `0.050947` | `0.00260` | `385×` | Unresolvable at per-promoter level |
| **`5.0 bp`** | **`0.009547`** | **`9.11 × 10⁻⁵`** | **`1.10 × 10⁴×`** | **Effective rotational annihilation (best-case single PE-MNase!)** |
| `7.0 bp` | `0.000110` | `1.21 × 10⁻⁸` | `8.30 × 10⁷×` | Typical PE-MNase: zero fine rotational information survives |
| `10.0 bp` | `< 10⁻⁸` | `6.90 × 10⁻¹⁷` | `1.45 × 10¹⁶×` | Complete rotational extinction |
| `15.0 bp` | `< 10⁻¹⁸` | `4.34 × 10⁻³⁷` | `> 10³⁶×` | SE-MNase: strictly translational-envelope regime only |

> **Theorem 1.1 — Forward-Blurring Requirement for Rotational Log-Score Positivity:**  
> Suppose the latent dyad distribution obeys $p_{\text{true}}(x) \propto p_0(x)\exp\{\beta \cos(2\pi(x - \phi)/10.3)\}$ (small $\beta$), while physical observation convolves $x$ with Gaussian assay/TSS jitter $\sigma_D$. Scoring blurred reads $y$ with the **unblurred** latent predictor $p_1(x)$ yields expected log-score gain:
> $$\mathbb{E}\bigl[g_{\text{unblurred}}\bigr] \;\approx\; \frac{\beta^2}{4}\bigl(2 A_{\text{DW}}(\sigma_D) - 1\bigr),$$
> which becomes **strictly negative** whenever $A_{\text{DW}}(\sigma_D) < 1/2$, i.e., **$\sigma_D > \frac{10.3}{\pi}\sqrt{\frac{\ln 2}{2}} = 1.9301\text{ bp}$** (e.g., at $\beta = 0.30$: `+0.0225` nats at $\sigma_D = 0\text{ bp}$ flips to `-0.0084` nats at `2.5 bp` and `-0.0141` nats at `3.0 bp`). Forward-blurring $p_1$ by the calibrated assay PSF ($\tilde{\beta} = \beta A_{\text{DW}}(\sigma_D)$, matching `BLUEPRINT_TIER1_T_TSS.md` §5.1) restores strictly positive expected gain $\mathbb{E}[g_{\text{blurred}}] \approx \frac{\beta^2}{4} A_{\text{DW}}(\sigma_D)^2 > 0$ (`+0.00220` nats at `2.5 bp`; `+0.00079` nats at `3.0 bp`), without double-convolving.

### 1.3 Quantitative Proof of the Two-Regime Resolution Law Across Assay Chemistries

Table 1.2 compares symmetric cross-species pairs ($A$ and $B$ sharing assay chemistry, $\sigma_{\text{aln}} = 0\text{ bp}$ best case) and a mixed pair (`Chem × PE-MNase`, $M = 100$, $\sigma_{\text{aln}} = 1.0\text{ bp}$) for two evolutionary regimes:
- **Fine sub-turn rotational register** ($\Delta \phi \bmod 10.3\text{ bp}$): maximal uniform circular SD is $10.3 / \sqrt{12} = 2.97\text{ bp}$; we evaluate realistic evolutionary register SD $\sigma_{\Delta,\text{fine}} = 2.5\text{ bp}$ alongside $A_{\text{DW}}(\sigma_{\text{diff}})$.
- **Whole-turn / continuous translational displacement**: moderate evolutionary shift SD $\sigma_{\Delta,\text{tr}} = 12.0\text{ bp}$ (~1 turn) and large shift SD $\sigma_{\Delta,\text{tr}} = 20.0\text{ bp}$ (~2 turns).

**Table 1.2 — Exact Per-Promoter Difference-Score Reliability $R_\Delta$ and Rotational Retention Across Assay Regimes:**

| Assay & TSS Regime ($\sigma_{\text{assay}}, \sigma_{\text{TSS}}, \sigma_{\text{fuzz}}$) | Reads $M$ in $W$ | Single-Sp. $\sigma_{\text{meas}}$ (bp) | Diff. Noise $\sigma_{\text{diff}}$ (bp) | Fine Sub-Turn $R_{\Delta,\text{fine}}$ ($\sigma=2.5$) | Diff. Debye-Waller $A_{\text{DW}}(\sigma_{\text{diff}})$ | Whole-Turn $R_{\Delta,\text{tr}}$ ($\sigma=12$) | Large Shift $R_{\Delta,\text{tr}}$ ($\sigma=20$) | Admissible Objective 4 Scope |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Chem (`1.5, 1.0, 10`) + sharp CAGE** | `20` | `2.87` | `4.06` | `0.2747` | `0.0464` | `0.8972` | `0.9604` | Coarse + marginal fine |
| **Chem (`1.5, 1.0, 10`) + sharp CAGE** | `50` | `2.29` | `3.24` | `0.3731` | `0.1418` | `0.9320` | `0.9744` | **Fine + Coarse eligible** |
| **Chem (`1.5, 1.0, 10`) + sharp CAGE** | `200` | `1.94` | `2.74` | **`0.4545`** | **`0.2477`** | **`0.9505`** | **`0.9816`** | **Gold-standard Fine + Coarse** |
| **Chem (`1.5, 2.5, 10`) + mod. CAGE** | `50` | `3.24` | `4.58` | `0.2294` | `0.0201` | `0.8727` | `0.9501` | Coarse strong; fine severely attenuated |
| **Chem (`1.5, 2.5, 10`) + mod. CAGE** | `200` | `3.00` | `4.24` | `0.2577` | `0.0351` | `0.8889` | `0.9569` | Coarse strong; fine requires `>28×` $N$ |
| **PE-MNase high-res (`5.0, 1.0, 15`) + sharp** | `20` | `6.10` | `8.63` | `0.0774` | `9.55 × 10⁻⁷` | `0.6590` | `0.8430` | **Coarse-only** (fine extinct) |
| **PE-MNase high-res (`5.0, 1.0, 15`) + sharp** | `50` | `5.52` | `7.81` | `0.0929` | `1.18 × 10⁻⁵` | `0.7024` | `0.8677` | **Coarse-only** (fine extinct) |
| **PE-MNase high-res (`5.0, 1.0, 15`) + sharp** | `200` | `5.21` | `7.37` | `0.1033` | `4.13 × 10⁻⁵` | `0.7264` | `0.8806` | **Coarse-only** (fine extinct) |
| **PE-MNase typical (`8.0, 2.5, 18`) + mod.** | `20` | `9.30` | `13.15` | `0.0349` | `1.07 × 10⁻¹⁴` | `0.4544` | `0.6982` | Coarse marginal ($2.2×$ $N$ loss) |
| **PE-MNase typical (`8.0, 2.5, 18`) + mod.** | `50` | `8.76` | `12.39` | `0.0391` | `3.98 × 10⁻¹³` | `0.4841` | `0.7227` | **Coarse viable** if $R_\Delta$ verified |
| **PE-MNase typical (`8.0, 2.5, 18`) + mod.** | `200` | `8.48` | `11.99` | `0.0417` | `2.43 × 10⁻¹²` | `0.5005` | `0.7356` | **Coarse viable** (depth saturates!) |
| **PE-MNase typical (`8.0, 6.0, 18`) + broad** | `50` | `10.32` | `14.59` | `0.0285` | `6.19 × 10⁻¹⁸` | `0.4034` | `0.6526` | Borderline; matched-group preferred |
| **SE-MNase (`15.0, 2.5, 22`) + mod.** | `50` | `15.52` | `21.95` | `0.0128` | `1.16 × 10⁻³⁹` | `0.2301` | `0.4536` | **Fails per-promoter** $\to$ Group only |
| **SE-MNase (`15.0, 2.5, 22`) + mod.** | `200` | `15.29` | `21.62` | `0.0132` | `1.72 × 10⁻³⁸` | `0.2355` | `0.4612` | **Fails per-promoter** $\to$ Group only |
| **Mixed: Chem $A$ × PE-MNase $B$ (`M=100, aln=1`)** | `100` | `2.06 / 7.43` | `7.78` | `0.0936` | `1.36 × 10⁻⁵` | `0.7042` | `0.8686` | **Coarse-only** (limited by worse map!) |

**Three Structural Consequences of Table 1.2:**
1. **Diminishing returns of sequencing depth above $M \approx 50$ reads/promoter:** Once $\sigma_{\text{fuzz}}/\sqrt{M} \ll \sigma_{\text{assay}}$, quadrupling read depth from $M = 50$ to $M = 200$ improves typical PE-MNase $R_{\Delta,\text{tr}}(12)$ only from `0.484` to `0.501`. Resolution is governed by **assay chemistry and TSS sharpness**, not sequencing depth.
2. **Weakest-link law for cross-species pairs:** Pairing a gold-standard chemical map in species $A$ ($\sigma = 2.06\text{ bp}$) with PE-MNase in species $B$ ($\sigma = 7.43\text{ bp}$) produces $\sigma_{\text{diff}} = 7.78\text{ bp}$ — destroying fine rotational register ($A_{\text{DW}} = 1.4 \times 10^{-5}$) while preserving coarse translational displacement ($R_{\Delta,\text{tr}} = 0.704$).
3. **Why MNase fine-register claims are mathematically impossible:** Even with high-resolution PE-MNase ($\sigma_{\text{assay}} = 5.0\text{ bp}$) and sharp CAGE ($\sigma_{\text{TSS}} = 1.0\text{ bp}$), the cross-species difference Debye-Waller factor is $\le 4.1 \times 10^{-5}$. Any apparent sub-turn `10.3 bp` agreement on MNase-seq **must** be treated as a prime suspect for **MNase AT-rich end-cutting bias** (`σ_bias`) rather than true nucleosome rotational register until replicated on chemical cleavage or corrected against naked-DNA MNase digestion!

---

## 2. Paired Predictive Scoring, Signed Displacement, and Selection Bias (Objective 4)

### 2.1 Four Objective 4 Estimators Extending `BLUEPRINT_TIER1_T_TSS.md` §5.1

Recall the single-species conditional distributional forecast on $W = [+20, +160]\text{ bp}$ (`BLUEPRINT_TIER1_T_TSS.md` §5.1):
$$p_{0,i}(x) \;\propto\; \exp\bigl\{b(x, \text{TSS class}_i, \text{assay}) + h(\text{baseline seq/arch}_i, x)\bigr\}, \qquad p_{1,i}(x) \;\propto\; p_{0,i}(x)\exp\bigl\{\beta^\top r_i(x)\bigr\},$$
forward-blurred by the calibrated assay PSF $K_{\text{assay}}$ (without double convolution) before evaluating $g_i = \sum_{x \in W} y_i(x)\log\bigl[p_{1,i}(x)/p_{0,i}(x)\bigr]$ in **nats/promoter**.

For an aligned, syntenic 1:1 orthologous promoter pair $i = (A, B)$ mapped onto a common genomic alignment coordinate $u \in W_{AB}$ anchored on **conserved flanking sequence outside $W_{AB}$** (so $u$ does **not** inherit species-specific TSS noise subtraction!), let $\tilde{r}_{i,A}(u)$ and $\tilde{r}_{i,B}(u)$ be the masked `10.3 bp` rotational feature fields of species $A$ and $B$ on $W_{AB}$, let $p_{0,i,A}(u), p_{0,i,B}(u)$ be each species' full nuisance baseline (capturing species-specific TSS position, breadth, GC, poly(dA:dT), TATA/Inr, UTR/CDS boundary, and assay PSF), and let $y_{i,A}(u), y_{i,B}(u)$ be the replicate-averaged empirical physical dyad mass distributions on $W_{AB}$.

#### Estimator (a) — Symmetric Cross-Species Distributional Log-Score Contrast ($\Delta g_{AB}^{\text{evo}}$, Recommended Primary for Distributional/Multimodal Support)
Construct the **cross-species swapped rotational forecasts** that keep every species-specific baseline nuisance $p_{0,i,s}(u)$ and assay PSF strictly fixed, substituting **only** the orthologous sister's rotational channel on common support $W_{AB}$:
$$p_{1,i,A\leftarrow B}(u) \;\propto\; K_{\text{assay},A} * \Bigl(p_{0,i,A}^{\text{lat}}(u)\exp\{\beta^\top \tilde{r}_{i,B}(u)\}\Bigr), \qquad p_{1,i,B\leftarrow A}(u) \;\propto\; K_{\text{assay},B} * \Bigl(p_{0,i,B}^{\text{lat}}(u)\exp\{\beta^\top \tilde{r}_{i,A}(u)\}\Bigr).$$
Define the **Symmetric Cross-Species Evolutionary Log-Score Contrast** (in **nats per orthologous pair**):
$$\Delta g_{i,AB}^{\text{evo}} \;=\; \frac{1}{2}\left[\sum_{u \in W_{AB}} y_{i,A}(u)\log\frac{p_{1,i,A}(u)}{p_{1,i,A\leftarrow B}(u)} \;+\; \sum_{u \in W_{AB}} y_{i,B}(u)\log\frac{p_{1,i,B}(u)}{p_{1,i,B\leftarrow A}(u)}\right].$$
- **Why this dominates argmax peak-calling:** Every read contributes linearly via $y_{i,s}(u)$ with zero peak-calling threshold, zero discontinuous argmax jumps on sparse ($M \approx 20\text{--}50$) or bimodal/diffuse `+1` nucleosomes, and exact symmetry between species $A$ and $B$.
- **Exact null invariance under conserved architecture:** Whenever species $A$ and $B$ have identical rotational sequence ($\tilde{r}_{i,A} = \tilde{r}_{i,B}$), $\Delta g_{i,AB}^{\text{evo}} \equiv 0$ identically — regardless of how huge the species-average TSS or GC profile is! Whenever sequence diverges without causing physical dyad displacement ($y_{i,A} \approx y_{i,B}$ up to baseline shifts $p_{0,A}, p_{0,B}$), the native forecast fails to beat the sister forecast ($\mathbb{E}[\Delta g_{i,AB}^{\text{evo}}] \le 0$).
- **Exact connection to translational shift:** In the unimodal Gaussian special case $p_{1,s}(u) = \mathcal{N}(\mu_s, \tau^2)$, $\log[p_{1,A}(u)/p_{1,A\leftarrow B}(u)] = \frac{\mu_{1,A} - \mu_{1,A\leftarrow B}}{\tau^2}\bigl(u - \bar{\mu}_{AB}\bigr)$, so $\Delta g_{i,AB}^{\text{evo}}$ reduces exactly to the precision-weighted inner product of predicted rotational displacement with observed centroid shift $\bar{y}_{i,A} - \bar{y}_{i,B}$, while generalizing seamlessly to multimodal/split-turn distributions!

#### Estimator (b) — Continuous Signed Expectation Residual Shift ($\Delta \hat{\mu}_{1-0,AB}$ vs. $\Delta \bar{y}_{AB}$, Co-Primary Positional Interpretability Anchor)
From the frozen forward-blurred distributions, compute each species' predicted rotational expectation tilt relative to its own baseline, and the signed cross-species rotational shift forecast:
$$\hat{\delta}_{i,s}^{\text{rot}} \;=\; \hat{\mu}_{1,i,s} - \hat{\mu}_{0,i,s} \;=\; \sum_{u \in W_{AB}} u\bigl[p_{1,i,s}(u) - p_{0,i,s}(u)\bigr], \qquad \Delta \hat{\mu}_{i,AB}^{\text{rot}} \;=\; \hat{\delta}_{i,A}^{\text{rot}} - \hat{\delta}_{i,B}^{\text{rot}}.$$
Test $\Delta \hat{\mu}_{i,AB}^{\text{rot}}$ against the observed signed physical centroid displacement residualized against the baseline forecast:
$$\Delta e_{i,AB}^{\text{obs}} \;=\; (\bar{y}_{i,A} - \bar{y}_{i,B}) - (\hat{\mu}_{0,i,A} - \hat{\mu}_{0,i,B})$$
via clustered slope/covariance $\hat{\gamma} = \frac{\sum_i w_i \Delta\hat{\mu}_{i,AB}^{\text{rot}} \Delta e_{i,AB}^{\text{obs}}}{\sum_i w_i (\Delta\hat{\mu}_{i,AB}^{\text{rot}})^2}$ (plus partial correlation $r_{\text{obs}}$ and paired MAE/RMSE reduction in bp).
- **Mandatory Common-Origin Protection:** Because $\bar{y}_{i,A} - \bar{y}_{i,B}$ is evaluated in the **conserved flanking alignment frame $u$** (NOT by subtracting noisy species-specific TSS coordinates $\hat{t}_A$ and $\hat{t}_B$!), species-specific TSS shift $\Delta t_{AB}$ enters strictly as a baseline covariate inside $\hat{\mu}_{0,i,A} - \hat{\mu}_{0,i,B}$ and is re-checked with independent replicate TSSs.
- **Exact complementarity with (a):** Estimator (a) can gain log-score from sharper predicted variance even without improved center location (`BLUEPRINT_TIER1_T_TSS.md` §5.1); requiring **both** $\Delta g_{AB}^{\text{evo}} > 0$ **and** positive signed displacement slope $\hat{\gamma} > 0$ (with improved absolute location error in bp) eliminates variance-only artefacts.

#### Estimator (c) — Coarse-Turn + Fine-Register Log-Likelihood Decomposition
Partition $W_{AB}$ into contiguous turn-sized coarse bins $B_\theta(u)$ of width `10 bp` (closest integer grid to `10.3 bp`) averaged uniformly across all $10$ phase origins $\theta \in \{0, 1, \dots, 9\}$ (plus a `20 bp` sensitivity scale). Every log-likelihood ratio decomposes **identically**:
$$\log\frac{p_{1,i,s}(u)}{p_{\text{ref},i,s}(u)} \;=\; \underbrace{\log\frac{P_{1,i,s}\bigl(B_\theta(u)\bigr)}{P_{\text{ref},i,s}\bigl(B_\theta(u)\bigr)}}_{\text{Coarse whole-turn relocation } g_{\text{coarse},i,s}(\theta)} \;+\; \underbrace{\log\frac{p_{1,i,s}\bigl(u \mid B_\theta(u)\bigr)}{p_{\text{ref},i,s}\bigl(u \mid B_\theta(u)\bigr)}}_{\text{Fine sub-turn register } g_{\text{fine},i,s}(\theta)}.$$
Averaging over $\theta = 0\dots 9$ and substituting into both single-species $g_i$ and Objective 4 $\Delta g_{i,AB}^{\text{evo}}$ yields exact additive scale attribution: $\Delta g_{AB}^{\text{evo}} = \Delta g_{AB,\text{coarse}}^{\text{evo}} + \Delta g_{AB,\text{fine}}^{\text{evo}}$.
- **Scientific safeguard:** On PE-MNase datasets (Tier 2), $\Delta g_{AB,\text{fine}}^{\text{evo}}$ is analytically zero (Debye-Waller $\le 4\times 10^{-5}$) and must be reported as `UNMEASURABLE` rather than pooled into a rotational-register claim; only $\Delta g_{AB,\text{coarse}}^{\text{evo}}$ is tested. On Chemical × Chemical pairs (Tier 1), both components are separately resolved.

#### Estimator (d) — Binary / Trichotomized Classified `>= 1`-Turn Movement (Secondary Descriptive Readout Only)
Classifying continuous observed displacements into discrete movement events ($|\Delta \bar{y}| \ge 10.3\text{ bp}$, or signed 3-class $\{-1, 0, +1\}$ at threshold $\pm k \sigma$) discards continuous distance information and suffers severe Pitman Asymptotic Relative Efficiency (ARE) loss relative to continuous scoring (b) / distributional log-score (a):

**Table 2.1 — Exact Pitman Relative Efficiency (ARE) of Dichotomized / Trichotomized Shift Classification vs. Continuous Estimator (Under Bivariate Normal Local Alternatives):**

| Movement Threshold $k$ (in SD of $\Delta \bar{y}$) | Tail Event Rate $P(\Delta \bar{y} \ge k)$ | 1-Sided Binary `I(Δy ≥ k)` ARE | Required $N$ Multiplier (1-Sided Binary) | Signed 3-Class `{-1, 0, +1}` ARE | Required $N$ Multiplier (Signed 3-Class) |
|---:|---:|---:|---:|---:|---:|
| `0.00 SD` (median sign) | `50.00%` | `0.6366` (`2/π`) | `1.57×` | `0.6366` | `1.57×` |
| `0.50 SD` (e.g. `10.3 bp` if $\sigma_{\Delta y}=20.6$) | `30.85%` | `0.5810` | `1.72×` | **`0.8035`** | **`1.24×`** |
| `0.75 SD` (e.g. `10.3 bp` if $\sigma_{\Delta y}=13.7$) | `22.66%` | `0.5174` | `1.93×` | `0.8003` | `1.25×` |
| `1.00 SD` (e.g. `10.3 bp` if $\sigma_{\Delta y}=10.3$) | `15.87%` | `0.4386` | `2.28×` | `0.7381` | `1.35×` |
| `1.25 SD` | `10.56%` | `0.3531` | `2.83×` | `0.6315` | `1.58×` |
| `1.50 SD` | `6.68%` | `0.2691` | `3.72×` | `0.5022` | `1.99×` |
| `2.00 SD` | `2.28%` | `0.1311` | `7.63×` | `0.2563` | `3.90×` |

**Analytical Power Ranking of Objective 4 Estimators:** **(a) Symmetric Distributional Log-Score $\Delta g_{AB}^{\text{evo}}$** $\ge$ **(b) Continuous Signed Expectation Shift** $>$ **(c) Coarse-only Component** $\gg$ **(d) Signed 3-Class (`1.24×–3.90×` $N$ penalty)** $\gg$ **(d) Binary `>= 1`-Turn Indicator (`1.57×–7.63×` $N$ penalty)**. Estimator (a) strictly dominates (b) when shifts are multimodal, split across adjacent turns, or sparse ($M < 50$); (a) and (b) coincide asymptotically for unimodal fixed-width shifts. Therefore, **register (a) as primary confirmatory statistic**, require **(b) directional/MAE concordance as a co-gate**, report **(c) coarse/fine decomposition** for scale attribution, and report **(d) `>= 1`-turn directional accuracy** strictly as a secondary interpretable readout.

### 2.2 Exact Quantification of Selection Bias from Restricting to Predicted Large Shifts

Suppose the standardized predictor $\hat{\Delta} \sim \mathcal{N}(0, 1)$ and the observed residual displacement $\Delta e \sim \mathcal{N}(0, 1)$ satisfy $\Delta e = r_{\text{all}} \hat{\Delta} + \sqrt{1 - r_{\text{all}}^2}\,\varepsilon$ with $\varepsilon \perp \hat{\Delta}$. Consider subsetting strictly on the **predictor tail** $|\hat{\Delta}| > c$ (zero peeking at $\Delta e$).
1. **Null Type-I Error Validity (Exact):** Under $H_0: r_{\text{all}} = 0$, $\Delta e \perp \hat{\Delta}$, so conditioning on $\mathcal{S}_c = \{|\hat{\Delta}| > c\}$ leaves the conditional distribution of $\Delta e \mid \hat{\Delta}, \mathcal{S}_c$ unchanged; OLS/score $p$-values maintain exact nominal Type-I error $P_0(p \le \alpha \mid \mathcal{S}_c) = \alpha$. *(Conversely, any subsetting touching observed physical maps — e.g., filtering for "sharply positioned" or "shifted" measured nucleosomes — destroys exchangeability and invalidates Type-I error!)*
2. **Exact Variance, Apparent $R^2$ Inflation, and Power Loss:** Conditioning on $|\hat{\Delta}| > c$ keeps fraction $p_c = 2\bar{\Phi}(c)$ of pairs with truncated predictor variance $V_c = \text{Var}(\hat{\Delta} \mid |\hat{\Delta}| > c) = 1 + \frac{2c\phi(c)}{2\bar{\Phi}(c)}$. The apparent tail $R^2$ and slope-test non-centrality ratio relative to all pairs are:
   $$R^2_{\text{tail}}(c) \;=\; \frac{r_{\text{all}}^2 V_c}{r_{\text{all}}^2 V_c + (1 - r_{\text{all}}^2)}, \qquad \frac{\text{NCP}_{\text{tail}}(c)}{\text{NCP}_{\text{all}}} \;=\; \sqrt{p_c V_c} \;=\; \sqrt{2\bar{\Phi}(c) + 2c\phi(c)}.$$
   Because $\frac{d}{dc}[2\bar{\Phi}(c) + 2c\phi(c)] = -2c^2\phi(c) < 0$ for all $c > 0$, **$\text{NCP}_{\text{tail}}(c) < \text{NCP}_{\text{all}}$ strictly for every $c > 0$!**

**Table 2.2 — Exact Effect of Predictor-Only Tail Subsetting ($|\hat{\Delta}| > c$) Under a Linear Homoscedastic Relationship:**

| Cutoff $c$ (SD) | Retained Pairs $p_c$ | Truncated Var $V_c$ | Power NCP Ratio $\sqrt{p_c V_c}$ | Apparent $R^2$ when $r_{\text{all}}^2 = 0.01$ (`r=0.10`) | Inflation Factor | Apparent $R^2$ when $r_{\text{all}}^2 = 0.04$ (`r=0.20`) | Inflation Factor |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **`0.000`** (All pairs) | **`100.00%`** | `1.000` | **`1.000`** | `0.0100` | `1.00×` | `0.0400` | `1.00×` |
| `0.500` | `61.71%` | `1.571` | `0.984` | `0.0156` | `1.56×` | `0.0614` | `1.54×` |
| `1.000` | `31.73%` | `2.525` | `0.895` | `0.0249` | `2.49×` | `0.0952` | `2.38×` |
| `1.282` (Top 20%) | `20.00%` | `3.249` | `0.806` | `0.0318` | `3.18×` | `0.1192` | `2.98×` |
| `1.500` | `13.36%` | `3.908` | `0.723` | `0.0380` | `3.80×` | `0.1400` | `3.50×` |
| `1.645` (Top 10%) | `10.00%` | `4.393` | `0.663` | `0.0425` | `4.25×` | `0.1547` | `3.87×` |
| `1.960` (Top 5%) | `5.00%` | `5.582` | `0.528` | **`0.0534`** | **`5.34×`** | **`0.1887`** | **`4.72×`** |
| `2.500` (Top 1.2%) | `1.24%` | `8.057` | `0.316` | **`0.0753`** | **`7.53×`** | **`0.2513`** | **`6.28×`** |

**Binding Design Rule:** Restricting to the top 5% of predicted shifts inflates a modest $R^2 = 0.04$ to an impressive-looking **`0.189` (`4.72×`)** while throwing away **`72%`** of effective sample-size power ($0.528^2 = 0.279$). Tail subsetting gains power **only** if the biological response is genuinely thresholded/step-like (zero displacement for $|\hat{\Delta}| < c$) or when physical assays are purchased per-locus (prospective wet-lab targeting). Consequently, **all-supported-pairs analysis MUST be the sole primary confirmatory endpoint**, with pre-registered predictor-only high-disagreement subsets ($|\hat{\Delta}| > 1.28$ and $> 1.645$) reported strictly as secondary explanatory diagnostics alongside exact coverage $p_c$ and all-pair $R^2$.

---

## 3. Strong Sequence Baselines and the Full Gap-Free Competitor Grid

### 3.1 Nested Sequence Baseline Hierarchy (`META_PLAN.md` §3.7 Rules 7–8 & `BLUEPRINT` §5.1)

No gain over a flat or average-profile null qualifies as rotational positioning discovery. Every single-species and Objective 4 forecast must demonstrate strictly positive held-out incremental gain (`Δg > 0`, `ΔLL_OOF > 0`, and reduced bp error) over the following nested ladder, fitted strictly inside training folds (excluding the target clade's maps and homologous promoters):

| Tier | Baseline Model Specification | Confounds Neutralized | Mandatory Implementation Notes |
|---|---|---|---|
| **`B0`** | **Anchor & Assay Prior:** $b(x, \text{TSS class}, \text{breadth}, \text{depth}, \text{assay})$ | Species-average `+1` offset, initiation dispersion, assay resolution differences | Must exclude any feature unavailable at map-free deployment; forward-blurred identically to $p_1$ |
| **`B1`** | **Link-Additive + Composition-Cubic (`Rule 7`) + Broad Wave:** `GC%`, `G-count`, `AT%`, distinct `3-mer` complexity up to degree 3 + smooth low-frequency (`> 30 bp`) A/T & G/C envelope | Broad compositional NFR barriers (`1,117`-genome microeukaryote survey), simple repeat/complexity artefacts, nonlinear monotone link curvature | Enforces `META_PLAN.md` §3.7 Rule 7 before any rotational or pairwise epistasis claim |
| **`B2`** | **Promoter Architecture & Boundary Model:** `poly(dA:dT)` tract length/position, TATA/Inr/promoter-motif classes (`Dreos 2016`; `Mola 2026` Fig. 3), `5'-UTR`/`CDS` boundary distance & codon-frame `0/1/2` masks, mappability (`umap k50 == 1.0`) & RepeatMasker/TRF | Promoter motif-class sorting, coding `3.00 bp` periodicity transitions, short-UTR truncation, repeat-driven positioning | Core promoter `[-35, +10] bp` masked **on bases before projection** (dropping incident steps); never drop CDS mask to rescue power |
| **`B3`** | **Strong Sequence-Affinity Incumbents:** (i) `nuCpos` (or documented leak-free chemical/MNase affinity model checking training-genome exposure) AND (ii) **regularized flexible positional $k$-mer / free-position `WW-SS` additive baseline** (`M3` `8`-bin / penalized spline) on identical support & folds | Generic histone-DNA affinity & unconstrained position-specific base composition (`core_method_synthesis.md` §1.2 notes fixed `WW-SS` is linear in bases!) | If `B3` beats `B2 + r_10.3`, attribute any `r_10.3` advantage honestly to parsimonious compression/transfer, **never** pairwise epistasis |
| **`B4`** | **Matched-Promoter Signal Exchange Swap (`BLUEPRINT` §5.2.1):** Keep each promoter's own $p_{0,i}$ and $y_i$ fixed; substitute $r_j(x)$ from an independent promoter $j$ matched on species, breadth, GC profile, UTR support, mappability, and expression | Proves promoter-specific localization vs. learning a species-average `10.3 bp` wave! | Compute paired block-clustered $\Delta g_{\text{real} - \text{swap}}$; require post-match balance audit and strictly positive lower bound |

### 3.2 Full Gap-Free 77/91-Rival `build_competitor_grid()` Specificity Gate (`Steer 206` Lesson)

Frequency specificity is non-negotiable for any geometric claim (`AGENTS.md` §2.7(e)). Every candidate rotational predictor $r_{f_0}(x)$ ($f_0 = 1/10.3\text{ bp}^{-1}$) MUST be challenged on identical folds and masks by the **complete gap-free `choice_lab.projector.build_competitor_grid()`** (`91` frequencies spanning `2.0–30.0 bp`, read-only reference in `choice_lab/projector.py:438–527`):

- **Target band (`13` frequencies):** `[10.0, 10.6] bp` including exact $f_0 = 1/10.3\text{ bp}^{-1}$.
- **Gap-free off-band rivals (`77` on half-base grids `is_half=True`; `76` live 1-df on integer-base grids `is_half=False`):**
  - Original sidebands: `[7.5, 9.0] bp` (`25` points) and `[11.5, 13.5] bp` (`25` points);
  - **Mandatory shoulder bands:** `[9.0, 10.0] bp` (`13` points) and `[10.6, 11.5] bp` (`13` points);
  - **Coding & repeat harmonics:** `{2.0, 3.0, 6.0, 9.0} bp` — at exact Nyquist `2.0 bp` ($f = 0.5$), use the single identifiable alternating column $(-1)^{\text{step\_idx}}$ alongside `[1, u, u^2]` (avoiding the singular 2-column determinant; note that on half-integer step grids `is_half=False`, `cos(π t) ≡ 0` so `2.0 bp` must be challenged via oriented 2-df `beta_sin`);
  - **Comb harmonics:** `{10.0, 15.0, 30.0} bp`.

> **Why Gap-Free Rivals Are Mandatory — The *S. pombe* Hermes `Steer 206` Lesson:**  
> In the *S. pombe* Hermes calibration benchmark ([`docs/pombe_hermes/tol_pombe_hermes_benchmark_results.md`](../../../pombe_hermes/tol_pombe_hermes_benchmark_results.md)), evaluating only 4 hand-picked distant sidebands `(7.0, 8.5, 12.5, 15.0 bp)` falsely awarded cellular Hermes a `panel_specific` PASS. Restoring the complete 77-rival `build_competitor_grid()` immediately revealed that the true spectral peak sat at `10.6 bp` (`Z = +20.09` vs `10.3 bp Z = +17.06`), so off-band rival **`10.67 bp`** beat `10.3 bp` on buffered OOF log-likelihood (`+0.001951` vs `+0.001431`, margin `-0.000520`, studentized 50-kb block lower bound `-0.000792`), flipping the verdict honestly to **`panel_period_unresolved`** (and likewise at `±10.5 bp` masking: `10.67 bp` `+0.001259` vs `10.3 bp` `+0.000788`).

**Exact Simultaneous Specificity Gate (`DEV` $\to$ `VAULT_FINAL`):**
1. **In `DEV`:** Fit $p_1(x; f)$ with the identical regularization/CV budget across all `91` grid frequencies. For each block-bootstrap replicate $b = 1, \dots, B_{\text{boot}}$ (using **shared cluster resampling draws across all 91 frequencies**!), compute the simultaneous margin against the worst off-band rival re-identified inside each resample:
   $$M^{(b)} \;=\; \bar{g}^{(b)}(f_0) - \max_{f \in \mathcal{F}_{\text{off}}} \bar{g}^{(b)}(f).$$
   Claim `SPECIFIC_10.3BP` **only if** the 95% lower bound (studentized block bootstrap) of $M$ exceeds `0` **and** the prespecified dominant symmetry class holds. If $\bar{g}(f_0) > 0$ beats all baselines `B0–B4` but fails $M_{\text{LB95}} > 0$ against `[9.0, 10.0]` or `[10.6, 11.5] bp` shoulders, classify honestly as **`BROAD_ROTATIONAL_PERIOD_UNRESOLVED`** (never suppressing the rival spectrum).
2. **On `VAULT_FINAL`:** Zero frequency search! Evaluate the single frozen $f_0 = 1/10.3\text{ bp}^{-1}$ predictor alongside a precompiled fixed set of veto contrasts (top `DEV` off-band rival, `3.0 bp`, `2.0 bp`, `9.5 bp`, `10.7 bp`, `11.5 bp`) with frozen `DEV` weights.

---

## 4. Independent Units, the `5,000`-Unit Floor, Phylogeny, and `75/25` Conditional Validity (`B1`, `W1`)

### 4.1 Confronting the Compact-Genome `5,000`-Unit Floor Head-On

Standing rule `AGENTS.md` §2.7(b) enforces a track floor of **$N_{\text{eff,dev}} \ge 5,000$ independent units** on `DEV`. For `Exp T-TSS`, this creates an **irreducible biological ceiling in compact eukaryotic genomes** that must be confronted before any data are opened:

- **Single compact yeast genome arithmetic:** *S. cerevisiae* has `5,117` EPDnew promoters (`~5,800` ORFs total); *S. pombe* has `4,802` EPDnew promoters (`~5,100` ORFs total). After (i) restricting to `75% DEV` chromosomes (`~3,600–3,800` promoters), (ii) requiring unambiguous 1:1 syntenic orthology in a sister species (`~70–85%`), (iii) enforcing mappability (`umap k50 == 1.0`), non-divergent/clustered neighbourhood collapsing (`~15–25%` loss), minimum TSS & map read support, and indel-free alignment (`~70–85%`), **a single yeast sister pair yields only `~1,800–2,800` eligible orthologous promoter neighbourhoods on `75% DEV`** (and **`~600–930` on `25% VAULT_FINAL`**) — structurally `1.8×–2.8×` **below `5,000`** regardless of sequencing depth!
- **Spatial autocorrelation (`ACF`) further reduces $N_{\text{eff}}$:** Measure spatial ACF of baseline-residualized promoter scores across lags `40 bp` to `50 kb` (until block variance stabilizes, `AGENTS.md` §2.9). Because yeast genes are tightly packed (`~1.8–2.2 kb` mean spacing, ~30% divergent pairs sharing an NFR), adjacent promoters share local chromatin domains and overlapping `±550 bp` sequence windows. Collapsing overlapping/divergent neighbourhoods into single cluster units and using `50–100 kb` macro-blocks (typically `B ≈ 120–180` blocks on `DEV`, `40–60` on `VAULT_FINAL`) is mandatory.
- **Multi-branch panel pooling (`K` branches × `N_og` orthogroups) — Exact Two-Way Clustered $N_{\text{eff}}$:** Can pooling $K$ phylogenetic branches (e.g., multiple yeast sister pairs or multi-clade pairs) clear `N_eff,dev >= 5,000`? Under an additive two-way correlation structure where observations $(g, k)$ (orthogroup $g \in \{1,\dots,N_{\text{og}}\}$, branch $k \in \{1,\dots,K\}$) have within-orthogroup correlation $\rho_{\text{og}}$ (same conserved gene tested across branches) and within-branch correlation $\rho_{\text{br}}$ (shared assay/lab/species-level bias across genes on the same branch), the design effect and effective independent sample size are:
  $$\text{DEFF}_{2\text{way}} \;=\; 1 + (K - 1)\rho_{\text{og}} + (N_{\text{og}} - 1)\rho_{\text{br}}, \qquad N_{\text{eff}} \;=\; \frac{K \cdot N_{\text{og}}}{\text{DEFF}_{2\text{way}}}.$$

**Table 4.1 — Exact Two-Way Clustered Effective Sample Size $N_{\text{eff,dev}}$ Under Multi-Branch Panel Pooling:**

| Branches $K$ | Eligible `DEV` Orthogroups $N_{\text{og}}$ | Raw Pairs $K \cdot N_{\text{og}}$ | Ideal ($\rho_{\text{og}}=0, \rho_{\text{br}}=0$) | Orthogroup Reuse Only ($\rho_{\text{og}}=0.3, \rho_{\text{br}}=0$) | Strong Orthogroup Reuse ($\rho_{\text{og}}=0.5, \rho_{\text{br}}=0$) | Modest Branch Coupling ($\rho_{\text{og}}=0.3, \rho_{\text{br}}=0.0005$) | Shared-Lab Branch Coupling ($\rho_{\text{og}}=0.5, \rho_{\text{br}}=0.0010$) | Clears `5,000` Floor? |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1` | `2,000` | `2,000` | `2,000` | `2,000` | `2,000` | `1,000` | `667` | **NO (structurally sub-floor)** |
| `1` | `3,000` | `3,000` | `3,000` | `3,000` | `3,000` | `1,200` | `750` | **NO (structurally sub-floor)** |
| `2` | `3,000` | `6,000` | `6,000` | `4,615` | `4,000` | `2,143` | `1,334` | **NO** (once $\rho_{\text{og}} \ge 0.3$) |
| `3` | `3,000` | `9,000` | `9,000` | **`5,625`** | `4,500` | `2,904` | `1,800` | Only if $\rho_{\text{og}} \le 0.3, \rho_{\text{br}} \approx 0$ |
| `5` | `2,000` | `10,000` | `10,000` | `4,546` | `3,333` | `3,126` | `2,000` | **NO** (orthogroup ceiling!) |
| `5` | `3,000` | `15,000` | `15,000` | **`6,818`** | **`5,000`** | `4,055` | `2,500` | Yes if branch bias removed ($\rho_{\text{br}} \approx 0$) |
| `8` | `2,000` | `16,000` | `16,000` | **`5,161`** | `3,556` | `3,903` | `2,462` | Only if $\rho_{\text{og}} \le 0.3, \rho_{\text{br}} \approx 0$ |
| `8` | `3,000` | `24,000` | `24,000` | **`7,742`** | **`5,333`** | **`5,218`** | `3,200` | **YES** (except high $\rho_{\text{br}}$) |

**Two Crucial Lessons from Table 4.1:**
1. **Branch-level centering is mandatory:** Even an apparently tiny within-branch residual correlation $\rho_{\text{br}} = 0.001$ (arising from a shared species-wide MNase digestion offset or TSS cap-shift) multiplies $\text{DEFF}$ by $+N_{\text{og}} \cdot \rho_{\text{br}} \approx +3.0$, collapsing `15,000` raw pairs to `2,500`! Demeaning/baseline-adjusting each branch via $p_{0,s}$ (so $\rho_{\text{br}} \to 0$) and sampling **phylogenetically disjoint sister contrasts** (independent terminal branches, zero shared internal phylogenetic edges, verified by PGLS / Felsenstein phylogenetically independent contrasts) is essential.
2. **Adding large-genome clades solves the orthogroup ceiling:** Metazoan (*Drosophila* `~13,900` genes; *C. elegans* `~20,000` genes; mammalian `~20,000` genes) and land-plant (*Arabidopsis* `~27,000` genes; rice `~35,000` genes) sister pairs supply **`6,000–14,000` eligible `DEV` orthologous promoters per single sister pair** with zero orthogroup overlap across clades ($\rho_{\text{og}} = 0$ across fungi vs. animals vs. plants!).
3. **Mandatory Pre-Outcome O.J.R. Floor Ruling Required:** Before locking Stage 1 splits, O.J.R. must issue one explicit written ruling choosing between:
   - **Option A (Strict `5,000`-unit panel registration — recommended):** Register `N_eff,dev >= 5,000` at the **multi-clade / multi-branch panel level** (combining `>= 5` independent yeast sister branches OR fungi + metazoan/plant sister pairs so two-way clustered $N_{\text{eff,dev}} \ge 5,000$), treating any single compact yeast pair (`N_eff,dev ~ 1,800–2,800`) strictly as a panel constituent / calibration benchmark (conferring no standalone species-level discovery clearance).
   - **Option B (Explicit compact-genome ceiling waiver):** Grant a written, pre-outcome biological-ceiling waiver for a standalone gold-standard chemical-map yeast flagship (e.g., *S. cerevisiae* × *S. paradoxus* or F1 hybrid) whose genome physically caps eligible `DEV` 1:1 orthologs at `~2,000–2,800`, conditioned on meeting `>= 80%` joint `DEV × VAULT_FINAL` power at the pre-registered practical minimum effect size (Table 4.3).

### 4.2 `75% DEV / 25% VAULT_FINAL` Conditional Validity (`B1`), Cross-Split Coupling & `panel_restricted` Scope

Under Standing Rule 2 (`docs/TOL_AWS_75_25_MASTER_PLAN.md` §2.2), every newly registered `Exp T-TSS` track uses a single-axis **syntenic-orthogroup connected-component `75% DEV / 25% VAULT_FINAL` split** (keeping orthologous chromosomes/syntenic blocks, paralogs, and overlapping/divergent promoter neighbourhoods strictly inside the same partition — **never** splitting an orthologous gene pair or paralog family across `DEV` and `VAULT_FINAL`).

**Conditional Validity Theorem (`B1`) & Forbidden `Z_pool > Z_dev` Rule:**  
Let $\mathcal{F}_{\text{dev}}$ denote all data, nuisance fits ($b, h, \beta$), PSF estimates, and selection events on `75% DEV`, let $A \in \mathcal{F}_{\text{dev}}$ be the `DEV` promotion event, and let $p_v$ be the **single-shot 1-sided fixed-parameter** `VAULT_FINAL` confirmation $p$-value ($\alpha_{\text{conf}} = 0.025$).
- **Forbidden naive pooling:** Checking $Z_{\text{pool}} > Z_{\text{dev}}$ fails catastrophically under $H_0$: conditional on $Z_{\text{dev}} = z_0 \in [1.96, 3.00]$, $P_0(Z_{\text{pool}} > Z_{\text{dev}} \mid Z_{\text{dev}} = z_0) = \bar{\Phi}((2 - \sqrt{3})z_0) \in [\mathbf{21.07\%}, \mathbf{29.97\%}]$ (`8.4×–12.0×` nominal `2.5%`), and $P_0(Z_{\text{pool}} > 1.96 \mid Z_{\text{dev}} = 3.0) = \mathbf{89.90\%}$. Strictly forbidden.
- **Exact sufficiency (`B1`):** If $P_0(p_v \le u \mid \mathcal{F}_{\text{dev}}) \le u$ for all $u \in [0, 1]$, then by the tower property, for the confirmation event $C \subseteq \{p_v \le 0.025\}$:
  $$P_0(C \mid A) \;\le\; \mathbb{E}\bigl[P_0(p_v \le 0.025 \mid \mathcal{F}_{\text{dev}}) \mid A\bigr] \;\le\; 0.025, \qquad P_0(A \cap C) \;\le\; 0.025\,P_0(A).$$

**Why Disjoint Chromosomes Alone Do NOT Satisfy `B1` in `Exp T-TSS`:**  
Even with zero locus/orthogroup overlap between `DEV` and `VAULT_FINAL`, **both partitions are measured in the exact same biological samples, F1 hybrids, MNase/chemical digestion tubes, CAGE libraries, and sequencing lanes**, and both are scored by the same `DEV`-trained predictor. Any shared batch, digestion-bias, or hybrid-parental effect inducing cross-split null correlation $\rho = \text{Corr}_0(Z_{\text{dev}}, Z_v) > 0$ breaks conditional validity severely:

**Table 4.2 — Exact Conditional Type-I Error Inflation $P_0(Z_v > 1.9600 \mid Z_{\text{dev}} = z_0)$ Under Cross-Split Coupling $\rho$ ($\alpha_{\text{conf}} = 0.025$):**

| Cross-Split Null Correlation $\rho$ | $z_0 = 2.0$ | $z_0 = 2.5$ | **$z_0 = 3.0$** | $z_0 = 3.5$ | $z_0 = 4.0$ | Physical Coupling Source in `Exp T-TSS` |
|---:|---:|---:|---:|---:|---:|---|
| `0.00` (Exact `B1`) | `2.50%` | `2.50%` | **`2.50%`** | `2.50%` | `2.50%` | Independent chromosomes + zero residual batch/library coupling |
| `0.05` | `3.13%` | `3.31%` | `3.50%` | `3.70%` | `3.90%` | Mild shared CAGE/MNase normalization drift |
| `0.10` | `3.85%` | `4.28%` | `4.76%` | `5.28%` | `5.85%` | Unmodelled global GC/digestion slope across same library |
| `0.15` | `4.66%` | `5.45%` | `6.34%` | `7.33%` | `8.45%` | Shared F1 hybrid / strain growth-rate chromatin shift |
| **`0.20`** | **`5.57%`** | **`6.81%`** | **`8.26%` (`3.30×`)** | **`9.92%`** | **`11.82%`** | **Shared single-library MNase end-bias (`B1` benchmark)** |
| `0.30` | `7.70%` | `10.23%` | `13.33%` | `17.01%` | `21.28%` | Uncontrolled shared sequence-digestion artefact across genome |
| `0.40` | `10.28%` | `14.75%` | `20.35%` | `27.06%` | `34.73%` | Severe shared library / annotation circularity |

**Mandatory Four-Part `B1` Closure Protocol for `Exp T-TSS`:**
1. **Strictly `DEV`-frozen parameters:** Freeze ALL baseline models ($b, h$), PSF kernels, `A2` FASTA self-calibration weights, rotational vector $\beta$, and sign $s \in \{-1, +1\}$ strictly on `75% DEV` before unsealing `VAULT_FINAL`. Zero target-FASTA re-adaptation on `VAULT_FINAL`.
2. **Paired within-promoter / within-library cancellation + `DEV` pseudo-split coupling test:** Because $\Delta g_{AB}^{\text{evo}}$ contrasts native vs. swapped rotational channels inside the **same** promoter and **same** library (keeping $p_{0,A}, p_{0,B}$ fixed), any additive library-wide offset cancels identically. Before unseal, test residual cross-split coupling directly via **nested `DEV` pseudo-splits** (split `DEV` chromosomes into `75%/25%` sub-partitions while preserving the *same* libraries/hybrids and repeating full `DEV` selection/nuisance fitting!) and verify empirical conditional null rejection $\le 0.025$ stratified by `DEV` score quantile.
3. **Explicit `panel_restricted` scope:** Whenever a track has **`< 20` independent biological map studies / phylogenetic branches** OR relies on shared single-study libraries (e.g., 12 yeasts from one Tsankov 2010 protocol or one F1 hybrid study), **all inference and manuscript claims MUST carry `scope = "panel_restricted"`** — valid conditional on the observed biological libraries/panel, explicitly **not** generalizing to unsampled species/labs. Note explicitly (`BLUEPRINT` §6.2): `panel_restricted` restricts external generalization scope; it **cannot** rescue invalid cross-chromosome conditional Type-I error! If `DEV` pseudo-splits exhibit $\hat{\rho} > 0.05$ after baseline residualization, independent replicate libraries are required before unsealing.
4. **Strict Multiplicity Accounting Across Objectives 1–4 (Zero $\alpha$-Recycling):**
   - **Objective 1 (Physical Benchmark Calibration):** Developmental/calibration benchmark on exposed/DEV material — **does not spend confirmatory $\alpha$**.
   - **Objective 2 (Cross-Clade Single-Species Physical Prediction)** and **Objective 4 (Cross-Species Evolutionary Displacement):** If registered as **separate independent tracks**, each carries its own one-shot $\alpha_{\text{conf}} = 0.025$ on its respective `VAULT_FINAL` with **strictly one frozen primary endpoint** and zero cross-objective rescue. If Objectives 2 and 4 (or `+1` and `-1`, or coarse and fine) are evaluated as a **single joint confirmatory portfolio claim** on overlapping species, apply exact Bonferroni allocation $\alpha_{\text{conf},j} = 0.025 / M_{\text{fam}}$ (e.g., `0.0125` for $M_{\text{fam}} = 2$, `0.00625` for $M_{\text{fam}} = 4$) with **zero $\alpha$-recycling** from failed or skipped arms.
   - **Objective 3 (30–60+ Map-Free Survey):** Descriptive resource gated on Stage 1 physical transfer clearance + O.J.R. Stipulation-S1 visual approval; **zero** confirmatory physical-prediction claims from map-free species.

### 4.3 Practical Minimum Effect Sizes & Joint `75% DEV × 25% VAULT_FINAL` Power Tables (`W1`)

Because `Exp T-TSS` uses continuous predictive log-scores (`nats/promoter`) and signed displacements (`bp`) rather than binary odds ratios, O.J.R. must approve explicit **practical minimum effect sizes** (replacing `OR_min`) before Stage 1 sizing:
- **Objective 2 (Single-Species Cross-Clade Transfer):** Practical minimum incremental gain **$\bar{g}_{\min} = +0.005\text{ nats/promoter}$** over `B0–B3` AND **$\Delta g_{\text{real}-\text{swap}} \ge +0.003\text{ nats/promoter}$** over `B4`, accompanied by strictly positive signed centroid displacement correlation ($r_{\text{obs}} \ge 0.06$) and reduced absolute localization error ($\Delta \text{MAE} \ge 0.5\text{ bp}$).
- **Objective 4 (Evolutionary Displacement — Primary):** Practical minimum symmetric cross-species gain **$\Delta g_{AB,\min}^{\text{evo}} = +0.003\text{ nats/pair}$** (for reference, a `5.0 bp` shift at $\tau = 25\text{ bp}$ yields ideal KL `0.020 nats`; a `10.3 bp` 1-turn shift at $\tau = 18\text{ bp}$ yields ideal KL `0.164 nats`), accompanied by attenuated signed displacement correlation **$r_{\text{obs},\min} = 0.08$** (corresponding to $r_{\text{true}} \approx 0.10\text{--}0.12$ at $R_\Delta = 0.50\text{--}0.70$, or `~1.0–2.0 bp` explained evolutionary shift SD on a `12–20 bp` shift scale) and strictly positive out-of-fold $\Delta \text{MAE} > 0$.

> **Mandatory `W1` Qualification:** Tables 4.3 and 4.4 report **idealized correct-target joint powers** assuming proportional effective information (`75% DEV` = $N_{\text{dev}}$, `25% VAULT_FINAL` = $N_{\text{dev}}/3$) and asymptotic Gaussian score statistics. They omit (i) wrong-sign/wrong-target selection on `DEV`, (ii) secondary veto gates (`B4` swap, specificity lower bound, MAE concordance), (iii) unequal effective information density across chromosomes, and (iv) finite-block $t$-distribution tails (quantified separately in Table 4.5). Every real track MUST re-compute `DEV`/`VAULT` weights on **eligible callable orthologous neighbourhoods** and **empirical block-clustered variance** before locking.

**Table 4.3 — Exact Joint `75% DEV × 25% VAULT_FINAL` `MDE_80%` and Power Across Standardized Effect $d = \mathbb{E}[\Delta g]/\text{SD}(\Delta g)$ (or $r_{\text{obs}}$):**

| Testing Regime (`DEV` $z_d$ / `VAULT` $z_v$) | $N_{\text{eff,dev}}$ (`75%`) | $N_{\text{eff,vault}}$ (`25%`) | `DEV` $\text{MDE}_{80}$ | `VAULT` $\text{MDE}_{80}$ | **Joint $\text{MDE}_{80}$** | Joint Power at $d=0.08$ | Joint Power at $d=0.10$ | Joint Power at $d=0.12$ | Joint Power at $d=0.15$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **A. Frozen 1-Target (`z_d=1.96, z_v=1.96`)** | `1,500` | `500` | `0.0723` | `0.1253` | **`0.1255`** | `37.7%` | `59.2%` | `76.3%` | **`91.8%`** |
| | `2,000` | `666` | `0.0626` | `0.1085` | **`0.1087`** | `51.3%` | `72.9%` | **`87.2%`** | **`97.2%`** |
| | `2,500` | `833` | `0.0560` | `0.0970` | **`0.0972`** | `62.3%` | **`82.2%`** | **`93.4%`** | **`99.1%`** |
| | `3,500` | `1,166` | `0.0474` | `0.0820` | **`0.0822`** | `77.8%` | **`92.7%`** | **`98.4%`** | **`99.9%`** |
| | **`5,000`** | **`1,666`** | `0.0396` | `0.0686` | **`0.0688`** | **`90.4%`** | **`98.3%`** | **`99.8%`** | **`100.0%`** |
| | `7,500` | `2,500` | `0.0323` | `0.0560` | **`0.0561`** | **`97.9%`** | **`99.9%`** | **`100.0%`** | **`100.0%`** |
| **B. 91-Freq `DEV` Scan + 1-Shot `VAULT` (`z_d=3.455, z_v=1.96`)** | `1,500` | `500` | `0.1109` | `0.1253` | **`0.1322`** | `15.6%` | `40.3%` | `67.6%` | **`91.0%`** |
| | `2,000` | `666` | `0.0961` | `0.1085` | **`0.1145`** | `29.7%` | `62.0%` | **`84.8%`** | **`97.2%`** |
| | `2,500` | `833` | `0.0859` | `0.0970` | **`0.1024`** | `45.0%` | `77.3%` | **`92.9%`** | **`99.1%`** |
| | `3,500` | `1,166` | `0.0726` | `0.0820` | **`0.0865`** | `70.2%` | **`92.1%`** | **`98.4%`** | **`99.9%`** |
| | **`5,000`** | **`1,666`** | `0.0608` | `0.0686` | **`0.0724`** | **`89.2%`** | **`98.3%`** | **`99.8%`** | **`100.0%`** |
| | `7,500` | `2,500` | `0.0496` | `0.0560` | **`0.0591`** | **`97.9%`** | **`99.9%`** | **`100.0%`** | **`100.0%`** |
| **C. 91-Freq `DEV` + 4-Obj Family `VAULT` (`z_d=3.813, z_v=2.498`)** | `2,000` | `666` | `0.1041` | `0.1293` | **`0.1316`** | `13.5%` | `39.8%` | `68.2%` | **`91.4%`** |
| | `2,500` | `833` | `0.0931` | `0.1157` | **`0.1177`** | `24.4%` | `57.5%` | **`82.1%`** | **`96.6%`** |
| | `3,500` | `1,166` | `0.0787` | `0.0978` | **`0.0994`** | `48.7%` | **`80.6%`** | **`94.5%`** | **`99.6%`** |
| | **`5,000`** | **`1,666`** | `0.0658` | `0.0818` | **`0.0832`** | `75.3%` | **`94.3%`** | **`99.2%`** | **`100.0%`** |
| | `7,500` | `2,500` | `0.0537` | `0.0668` | **`0.0679`** | **`93.3%`** | **`99.4%`** | **`100.0%`** | **`100.0%`** |

**Table 4.4 — Mapping True Evolutionary Correlation $r_{\text{true}}$ Through Measurement Attenuation $R_\Delta$ to Required $N_{\text{eff,dev}}$ (80% Joint Power, Regime B: 91-Freq `DEV` Scan + 1-Shot `VAULT`):**

| True Latent $r_{\text{true}}$ | Chem×Chem ($R_\Delta = 0.95$) | High PE-MNase ($R_\Delta = 0.70$) | Typical PE-MNase ($R_\Delta = 0.50$) | Noisy PE / Broad ($R_\Delta = 0.30$) | Fine Sub-Turn Mixed ($R_\Delta = 0.10$) | Typical PE Fine ($R_\Delta = 0.04$) |
|---:|---:|---:|---:|---:|---:|---:|
| **`0.10`** | $r_{\text{obs}}=0.097$ (**`N=2,759`**) | $r_{\text{obs}}=0.084$ (**`N=3,744`**) | $r_{\text{obs}}=0.071$ (**`N=5,242`**) | $r_{\text{obs}}=0.055$ (`N=8,736`) | $r_{\text{obs}}=0.032$ (`N=26,209`) | $r_{\text{obs}}=0.020$ (`N=65,523`) |
| **`0.15`** | $r_{\text{obs}}=0.146$ (**`N=1,226`**) | $r_{\text{obs}}=0.125$ (**`N=1,664`**) | $r_{\text{obs}}=0.106$ (**`N=2,330`**) | $r_{\text{obs}}=0.082$ (**`N=3,883`**) | $r_{\text{obs}}=0.047$ (`N=11,649`) | $r_{\text{obs}}=0.030$ (`N=29,121`) |
| **`0.20`** | $r_{\text{obs}}=0.195$ (**`N=690`**) | $r_{\text{obs}}=0.167$ (**`N=936`**) | $r_{\text{obs}}=0.141$ (**`N=1,310`**) | $r_{\text{obs}}=0.110$ (**`N=2,184`**) | $r_{\text{obs}}=0.063$ (`N=6,552`) | $r_{\text{obs}}=0.040$ (`N=16,381`) |
| **`0.30`** | $r_{\text{obs}}=0.292$ (**`N=307`**) | $r_{\text{obs}}=0.251$ (**`N=416`**) | $r_{\text{obs}}=0.212$ (**`N=582`**) | $r_{\text{obs}}=0.164$ (**`N=971`**) | $r_{\text{obs}}=0.095$ (`N=2,912`) | $r_{\text{obs}}=0.060$ (`N=7,280`) |

**Table 4.5 — Exact Finite-Block $t$-Test Power Penalty on `25% VAULT_FINAL` ($\alpha_{\text{conf}} = 0.025$, 1-Sided):**  
*(Crucial when `VAULT_FINAL` has few independent macro-blocks or chromosomes, e.g., fragmented MAC contigs or compact genomes!)*

| Independent `VAULT` Blocks $B$ (`df = B - 1`) | Critical $t_{0.975, B-1}$ | Required NCP for `80%` Power | Effective Sample-Size Penalty vs. Normal |
|---:|---:|---:|---:|
| `6` (`df=5`) | `2.5706` | `3.5139` | **`1.573×`** (severe penalty!) |
| `10` (`df=9`) | `2.2622` | `3.1496` | **`1.264×`** |
| `15` (`df=14`) | `2.1448` | `3.0133` | `1.157×` |
| **`20`** (`df=19`) | **`2.0930`** | **`2.9536`** | **`1.111×`** (recommended minimum $B_{\text{vault}}$) |
| `30` (`df=29`) | `2.0452` | `2.8987` | `1.071×` |
| `50` (`df=49`) | `2.0096` | `2.8580` | `1.041×` |
| `100` (`df=99`) | `1.9842` | `2.8291` | `1.020×` |

**Key Power Takeaway:** At `N_eff,dev = 5,000` (`N_eff,vault = 1,666`) with `B_vault >= 20` blocks, Regime B achieves **`89.2%` joint power** at $d = r_{\text{obs}} = 0.08$ (`MDE_80% = 0.0724`), easily resolving moderate true evolutionary effects ($r_{\text{true}} \ge 0.10\text{--}0.12$) on both Chemical and PE-MNase maps. At a single compact yeast genome (`N_eff,dev ≈ 2,000–2,500`), Regime B reaches 80% joint power **only** for stronger attenuated effects ($r_{\text{obs}} \ge 0.102\text{--}0.115$, i.e., $r_{\text{true}} \ge 0.15$ on PE-MNase or $r_{\text{true}} \ge 0.11$ on Chemical maps), reinforcing why multi-branch pooling or a large-genome anchor is strategically critical. Note also that under `W1`, **every post-confirmation table MUST report `75% DEV`, unbiased disjoint `25% VAULT_FINAL`, and selection-biased gated `100%` pooled estimates side by side**.

---

## 5. Staged Blinded Measurement-Ceiling Gate (Stage 1A) and Prospective Matched-Group Alternative

### 5.1 Stage 1A Blinded Measurement-Ceiling Gate (Zero Sequence-to-Map Peeking)

Following `DEV_INSIGHTS.md` §9.1–§9.3, **no heavy Monte Carlo calibration sweep and no sequence-to-map discovery run may launch** until each candidate species / species pair clears **Stage 1A** on authorized `75% DEV` shards using **map-only, TSS-only, and alignment-only** diagnostics (strictly blinded to sequence rotational scores $r_i(x)$ and predictive gains $g_i$):

1. **Map Split-Half Reliability & Localization Precision:** Split independent biological replicates (or, for single-replicate diagnostics clearly flagged as upper bounds, disjoint read halves) to measure per-promoter centroid correlation $r_{\text{half}}$, Spearman-Brown full-map reliability $R_{\text{full}} = \frac{2 r_{\text{half}}}{1 + r_{\text{half}}}$, empirical replicate localization SD $\hat{\sigma}_{\text{map}} = \text{MAD}(\bar{y}^{(1)} - \bar{y}^{(2)}) / (\sqrt{2} \cdot 0.6745)$, and replicate `10.3 bp` harmonic coherence $|\frac{1}{N}\sum \exp(2\pi i (\bar{y}^{(1)} - \bar{y}^{(2)}) / 10.3)|$.
   *(Reference mapping: $r_{\text{half}} = 0.25 \implies R_{\text{full}} = 0.400$; $r_{\text{half}} = 0.50 \implies R_{\text{full}} = 0.667$; $r_{\text{half}} = 0.70 \implies R_{\text{full}} = 0.824$; $r_{\text{half}} = 0.80 \implies R_{\text{full}} = 0.889$.)*
2. **TSS Replicate Jitter & Empirical Debye-Waller Attenuation:** On independent initiation replicates, compute empirical $\hat{\sigma}_{\text{TSS}}$ and exact characteristic-function attenuation $\hat{A}_{\text{DW,TSS}} = |\frac{1}{N}\sum_i \exp(2\pi i D_i / 10.3)|$ (separating constant assay phase shift $\arg(\cdot)$ from random attenuation $|\cdot|$), downsampling tag depth to separate broad initiation from sparse coverage.
3. **Orthology & Alignment Ceiling (Objective 4):** Compute eligible `DEV` 1:1 syntenic promoter count, indel-free fraction across `[-250, +350] bp`, alignment anchor uncertainty $\hat{\sigma}_{\text{aln}}$, and empirical cross-species $\text{Var}(\Delta \bar{y})$ vs. noise variance $\hat{\sigma}_{\text{diff,noise}}^2$ to yield a **blinded empirical difference-score reliability estimate**:
   $$\widehat{R}_\Delta \;=\; \max\!\left(0,\; 1 - \frac{\hat{\sigma}_{\text{meas},A}^2 + \hat{\sigma}_{\text{meas},B}^2 + \hat{\sigma}_{\text{aln},AB}^2}{\widehat{\text{Var}}(\Delta \bar{y}_{AB})}\right).$$
4. **Blinded Assay-Bias & Naked-DNA Digestion Audit:** Check correlation between map read-end counts and local `WW-SS`/`AT%` on naked-DNA MNase controls (when available) or across digestion-time series, estimating systematic assay shift $\hat{\sigma}_{\text{sys}}$.
5. **Fast `< 2 min` (`R = 20–40`) Adversarial Unit Probe (`DEV_INSIGHTS.md` §9.1):** Before any production `R >= 400` calibration sweep, run the real-data runner skeleton on one small authorized `DEV` shard through the 6 adversarial challenges in `BLUEPRINT_TIER1_T_TSS.md` §6.1 (swapped promoter identities, zero-filled/unmasked coding holes, MNase-sequence bias, asymmetric/missing `-1`, shared-batch coupling, and `10.67 bp` near-period competitor), verifying every deliberately broken oracle fails and every invariance test passes. **Explicit precision limit:** At $R = 20\text{--}40$ draws, Monte Carlo binomial SE is $\pm 0.035\text{--}0.049$ at $p = 0.05$ (`±0.025–0.035` at $p = 0.025$; `±0.063–0.089` at `80%` power), so the probe verifies **wiring, leakage, and oracle failure ONLY** — never tail calibration. Full production calibration ($R = 400\text{--}1,000$, MC SE $\le \pm 0.008$ at $p = 0.025$) runs **once** after Stage 1A and design audit clear.

**Table 5.1 — Explicit Numerical Routing Thresholds for Stage 1A Blinded Measurement-Ceiling Gate:**

| Routing Tier | Blinded Stage 1A Criteria (All Required on `DEV`) | Authorized Stage 1B Confirmatory Scope | Suppressed Endpoints |
|---|---|---|---|
| **Tier 1: Gold-Standard Fine + Coarse** | $\hat{\sigma}_{\text{diff,noise}} \le 3.0\text{ bp}$ **AND** $\hat{A}_{\text{DW,diff}} \ge 0.15$ **AND** $r_{\text{half}} \ge 0.60$ ($R_{\text{full}} \ge 0.75$) **AND** $\widehat{R}_{\Delta,\text{fine}} \ge 0.25$ | Full Objective 4 ($\Delta g_{AB}^{\text{evo}}$, fine register + coarse turn, signed shift) | None |
| **Tier 2: Coarse Whole-Turn Continuous** | $\hat{\sigma}_{\text{diff,noise}} \in (3.0, 14.0]\text{ bp}$ **AND** $r_{\text{half}} \ge 0.33$ ($R_{\text{full}} \ge 0.50$) **AND** $\widehat{R}_{\Delta,\text{tr}} \ge 0.40$ | Objective 4 **coarse-turn & continuous translational shift** ($\Delta g_{AB,\text{coarse}}^{\text{evo}}$, $\Delta\hat{\mu}^{\text{rot}}$) | Fine sub-turn `10.3 bp` register marked **`UNMEASURABLE`** |
| **Tier 3: Matched-Group Aggregate Only** | $\widehat{R}_{\Delta,\text{tr}} \in [0.15, 0.40)$ **OR** $\hat{\sigma}_{\text{diff,noise}} > 14.0\text{ bp}$ **WITH** $r_{\text{half}} \ge 0.15$ and $\hat{\sigma}_{\text{sys,diff}} \le 2.5\text{ bp}$ | **Prospective Matched-Group Aggregate Displacement Alternative (§5.2)** | Individual-promoter prediction marked **`UNMEASURABLE`** |
| **Tier 4: `STOP_AT_CEILING`** | $r_{\text{half}} < 0.15$ ($R_{\text{full}} < 0.26$) **OR** uncancelled systematic bias $\hat{\sigma}_{\text{sys,diff}} > 4.0\text{ bp}$ **OR** `< 500` eligible `DEV` pairs | **Hard stop** — report honest measurement ceiling; zero discovery run | All discovery endpoints **`UNMEASURABLE`** |

### 5.2 Prospectively Registered Matched-Group Aggregate Displacement Alternative (Tier 3)

If Stage 1A reveals that individual-promoter localization variance is too large for single-promoter scoring (e.g., sparse PE-MNase, SE-MNase, or broad TSSs), the pipeline routes **prospectively (before viewing any sequence-to-map outcome)** to the **Matched-Group Aggregate Displacement Design** (`SCOOP_CHECK_T_TSS.md` & `BLUEPRINT_TIER1_T_TSS.md` §6.1):

1. **Outcome-Blind Group Construction:** Using **sequence and `B0–B3` nuisance predictors alone** (zero physical map access!), partition eligible `DEV` promoters (or orthologous pairs) into two equal-sized groups $\mathcal{G}_+$ and $\mathcal{G}_-$ ($G$ promoters per group, e.g., top vs. bottom predicted rotational residual tilt $\hat{\delta}^{\text{rot}}$) **strictly matched 1:1** on initiation breadth, TSS class, GC profile, poly(dA:dT), `5'-UTR` length, expression, and mappability. Verify standardized mean difference `< 0.05 SD` on every nuisance covariate before opening maps.
2. **Difference-in-Differences Cancellation of Systematic Species/Assay Bias:** Define the aggregate physical displacement contrast as the metaprofile centroid (or cross-correlation lag) difference between $\mathcal{G}_+$ and $\mathcal{G}_-$:
   $$\widehat{\Delta}_{\text{grp}} \;=\; \bigl(\bar{Y}_{\mathcal{G}_+, A} - \bar{Y}_{\mathcal{G}_+, B}\bigr) \;-\; \bigl(\bar{Y}_{\mathcal{G}_-, A} - \bar{Y}_{\mathcal{G}_-, B}\bigr).$$
   Because $\mathcal{G}_+$ and $\mathcal{G}_-$ are measured in the **exact same libraries** of species $A$ and $B$ and matched on GC/architecture, any genome-wide systematic assay/digestion offset ($\sigma_{\text{sys},A} - \sigma_{\text{sys},B}$) cancels in the difference-in-differences! Random per-promoter localization noise averages down strictly as $1/\sqrt{G}$:
   $$\text{SE}_{\text{rand}}(\widehat{\Delta}_{\text{grp}}) \;=\; \sqrt{\frac{2(\sigma_{\text{meas},A}^2 + \sigma_{\text{meas},B}^2)}{G}}.$$

**Table 5.2 — Exact Precision and `MDE_80%` of the Matched-Group Aggregate Displacement Contrast ($\alpha_{\text{conf}} = 0.025$, 1-Sided; $M = 50$ reads/promoter):**

| Assay Regime | Group Size $G$ (per arm) | Random Diff-in-Diff SE (bp) | **`MDE_80%` Group Shift (bp, cancelled sys. bias)** | SE if Uncancelled Residual Sys. Bias ($\sigma_{\text{sys}}$) Persists |
|---|---:|---:|---:|---:|
| **Typical PE-MNase ($\sigma_{\text{meas}} = 8.76\text{ bp}$)** | `25` | `3.504 bp` | `9.82 bp` | `3.78 bp` ($\sigma_{\text{sys}}=1\text{ bp}$) / `5.50 bp` ($\sigma_{\text{sys}}=3\text{ bp}$) |
| | **`100`** | **`1.752 bp`** | **`4.91 bp`** | `2.25 bp` / `4.59 bp` |
| | **`250`** | **`1.108 bp`** | **`3.10 bp`** | `1.80 bp` / `4.39 bp` |
| | `500` | `0.783 bp` | `2.19 bp` | `1.62 bp` / `4.31 bp` |
| **SE-MNase ($\sigma_{\text{meas}} = 15.52\text{ bp}$)** | `25` | `6.209 bp` | `17.39 bp` | `6.82 bp` ($\sigma_{\text{sys}}=2\text{ bp}$) / `9.41 bp` ($\sigma_{\text{sys}}=5\text{ bp}$) |
| | `100` | `3.104 bp` | `8.70 bp` | `4.20 bp` / `7.72 bp` |
| | **`250`** | **`1.963 bp`** | **`5.50 bp`** | `3.44 bp` / `7.34 bp` |
| | **`500`** | **`1.388 bp`** | **`3.89 bp`** | `3.15 bp` / `7.21 bp` |

3. **Mandatory Controls & Non-Rescue Rule:**
   - **Matched-donor swap & block-clustered inference:** Compute cluster-robust variance over `50–100 kb` genomic blocks (accounting for spatial correlation across loci in $\mathcal{G}_+$ and $\mathcal{G}_-$) and challenge $\widehat{\Delta}_{\text{grp}}$ against both the `B4` matched-promoter signal swap and the `77`-rival off-band frequency grid.
   - **Stipulation-S1 visual overlay (`AGENTS.md` §2.11):** Overlay the physical aggregate dyad profiles of $\mathcal{G}_+$ and $\mathcal{G}_-$ directly beside their sequence-forecasted profiles and matched off-structure controls for O.J.R. visual inspection.
   - **Strict anti-rescue binding rule:** Tier 3 is admissible **ONLY** when selected prospectively from the blinded Stage 1A measurement-ceiling gate *before* opening any sequence-to-map outcome. It may **NEVER** be invoked as a fallback after a failed Tier 1 or Tier 2 individual-promoter test, and its conclusions are restricted strictly to **group-level aggregate displacement** (never single-promoter positioning).

---

## 6. Pre-Registration Decisions Required from O.J.R. Before Stage 1

1. **Compact-Genome `5,000`-Unit Floor Ruling (§4.1):** Confirm Option A (panel-level `N_eff,dev >= 5,000` across `>= 5` independent branches or fungi + metazoan/plant panels, with single yeast pairs calibration/constituent-only) vs. Option B (explicit biological-ceiling waiver for a standalone chemical-map yeast sister pair at `N_eff,dev ~ 2,000–2,800`).
2. **Practical Minimum Effect Sizes (§4.3):** Sign off on the predictive log-score floors ($\bar{g}_{\min} = +0.005\text{ nats/promoter}$ for Obj. 2; $\Delta g_{AB,\min}^{\text{evo}} = +0.003\text{ nats/pair}$ and $r_{\text{obs},\min} = 0.08$ for Obj. 4) replacing binary `OR_min`.
3. **Confirmatory Family Scope (§4.2):** Confirm whether Objective 2 (cross-clade transfer) and Objective 4 (evolutionary displacement) are registered as separate independent tracks ($\alpha_{\text{conf}} = 0.025$ each, zero cross-rescue) or a single joint confirmatory family ($\alpha_{\text{conf}} = 0.0125$ each, zero $\alpha$-recycling).
4. **Stage 1A Blinded Ceiling Thresholds (§5.1):** Approve Table 5.1 routing cutoffs so Tier 1 / Tier 2 / Tier 3 / Tier 4 assignments lock automatically from blinded replicate metrics before any sequence-to-map outcome is computed.
