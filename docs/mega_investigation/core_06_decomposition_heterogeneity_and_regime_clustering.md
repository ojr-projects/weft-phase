# Core Method Investigation 06: Structural Decomposition, Heterogeneity ($\tau^2$), Physical `A2` Overlays & Unsupervised Chromatin Regime Discovery

**Track:** `weft-phase` / `Corduroy` Mega-Investigation (Batch 1, Category 6 of 7)  
**Scope:** `rust/corduroy-core/src/cluster.rs`, `rust/corduroy-core/src/decompose.rs`, `rust/corduroy-py/python/corduroy/experimental.py`, `weft_phase/analysis.py` (`run_dyad_overlay`, `check_dyad_symmetry`, `_build_kmer_dyad_matrix`, `_overlay_single`), and Python investigation extensions (`investigations/corduroy_valdev_runner.py:circular_shift_compartments`, `investigations/corduroy_final_runner.py`)  
**Guardrails Verified:** Strictly read-only code/literature audit plus purely synthetic in-memory Python benchmarks (zero held-out `VAL_DEV`/`VAULT_FINAL` data accessed, zero mutations outside this report, zero CRISPR analyses).

---

## Executive Summary & Major Improvements Overview

Across `Corduroy v1.1.0`, the pooled map-free rotational (`A1`) and translational (`Q1`) estimators are fast, calibrated, and replicated, yet **three downstream structural layers hit hard mathematical walls during development**:
1. **Unsupervised Regime Discovery (`cluster.rs`, Stage 2C Extreme-Deconvolution GMM)** produced **`0/35` replicated discrete subgroups** on `DEV` (`experimental.py:5–8`), exhibited `20%` false-positive rates on pure nulls for its multivariate homogeneity label (`p_homogeneity_k1`), and left continuous donor/domain variation unmodeled.
2. **Structural Decomposition (`decompose.rs`)** hardcodes human-scale `100_000` bp genomic domains and `10_000` bp sub-blocks (breaking on compact yeast, ciliate, archaeal, and microchromosome assemblies), suffers unbounded blowup in signed Lorenz shares when domain contributions partially cancel, discards orthogonal complex phase dispersion (`c_rot_orth`) from $\tau^2$/$I^2$/donor heterogeneity tests, lacks native circular chromosome-shift compartment inference, and suffered `18–40%` false-positive inflation of `p_block_het` on position-preserving twin nulls (`AUDIT_LOG.md:1891`).
3. **Physical `A2` Dyad Overlays (`weft_phase/analysis.py`)** are locked to unstranded `3-mer`/`4-mer` expectation matrices (which `Steer 77` proved completely fail on `PRO-seq`, requiring strand-oriented `>=7-mer` controls), silently double-count and asymmetrically truncate events around unthinned close dyads (`idx - 1, idx`), and force continuous chromatin tracks (bigWig H4S47C/MNase/ATAC/Fiber-seq) through lossy discrete peak thresholding.

| ID | Major Core-Method Improvement | Target Module(s) | Core Failure Solved | Synthetic Benchmark Payoff |
|---|---|---|---|---|
| **M6.1** | **Multi-Scale Precision-Weighted Spatial HMM & PELT Segmentation** (replacing fixed `500-kb` binning + 5-even/5-odd sub-block ARI) | `cluster.rs` (new `segment.rs`) | Chromatin states switch every `1–30 kb`; `500-kb` bins CLT-average mixtures into 1 Gaussian; arbitrary boundaries break split-half ARI | At $L_{\text{seg}} = 100\text{ kb}$: BIC detection **`0% → 100%`**, true-state ARI **`0.184 → 0.626`**; even at $L_{\text{seg}} = 500\text{ kb}$: **`20% → 100%`**, ARI **`0.530 → 0.881`** |
| **M6.2** | **Empirical-Bayes Adaptive Shrinkage (`ash`) + 1-df Student-$t$ $K=1$ Gate & Wishart-Calibrated Homogeneity Test** | `cluster.rs` | EB-shrunk $\hat S_i$ plugged into exact $\chi^2$ inflates `p_homogeneity_k1` FPR to **`0.20`** (nominal `0.05`); heavy-tailed unimodal $K=1$ splits into fake $K=2$ **`21%`** of the time | Student-$t$ $K=1$ gate slashes heavy-tail false $K=2$ splits **`21% → 1%`**; `ash` reduces donor/clade estimation MSE **`2.15×`** while quantifying $\hat\pi_0$ and `lfsr` |
| **M6.3** | **Precision-Weighted Complex SVD / Heteroscedastic Factor Analysis (`G × C`) & Directional $S^1$ / Axial Mixture Deconvolution** | `cluster.rs` (new `factor.rs`) | Rotational heterogeneity is directional on $S^1$ and shared across channels (`WW-SS`, `TA-AT`, `Q1`, `GC`); Cartesian GMM loses cross-channel sharing and phase geometry | Precision-weighted complex ALS-1 lowers MSE **`1.52×`** over unweighted SVD-1 and **`6.18×`** over raw unit estimates |
| **M6.4** | **2-D Complex Matrix Heterogeneity $\mathbf{T} \in \mathbb{R}^{2\times 2}$ ($\tau^2_\parallel$ Amplitude vs $\tau^2_\perp$ Phase) + Bounded Energy/Signed Lorenz** | `decompose.rs` | 1-D projection `rot_a1` is **100% blind** to symmetric phase dispersion ($\pm 45^\circ$); signed `top10_share` explodes to **`5.13+`** under cancellation; `ret_k` uses `n_ev` vs `n_tot_eff` (`1.389` on homogeneous signal!) | Pure $\pm 45^\circ$ phase split power jumps **`0.06 → 1.00`** ($\tau^2_\perp = 0.0115$ cleanly separated from $\tau^2_\parallel = 0.0001$); Lorenz bounded strictly in $[0, 1]$ |
| **M6.5** | **Adaptive Genome-Scaled Geometry, Native Rust Circular-Shift Compartment Engine & Studentized Twin-Null Block Heterogeneity** | `decompose.rs` | Hardcoded `100_000` bp / `10 Mb` (`nb > 1000`) disqualifies **100%** of yeast/archaeal chromosomes; non-studentized `p_block_het` rejects **`18–40%`** on clustered real coordinates | Seamless scaling from `1.8 Mb` archaea & `12 Mb` yeast to `32 Gb` genomes; calibrated block & circular-shift inference |
| **M6.6** | **High-$k$ Strand-Oriented CSR (`k = 3,5,7`) + FWL Expectation & Exact Multi-Overlap Weighting in Rust `A2`** | `weft_phase/analysis.py` → `corduroy-core` | `3/4-mer` A2 passes pure 7-mer sequence nulls (`R_nb = 2.28` for `k=3`, **`60.83`** for asymmetric `k=4`); unthinned `(idx-1, idx)` double-counts **`1.12×`** while truncating **`57.7%`** of overlaps | Exact symmetric strand-oriented `k=7` eliminates 7-mer false positive (`R_nb = 0.65`); FWL extends cleanly to $k \ge 9$ + DNA shape without $4^k \times 147$ blowup |
| **M6.7** | **Matched-Filter / Poisson-SNR-Weighted Continuous Cross-Spectral `A2` & Continuous bigWig `check_dyad_symmetry`** | `weft_phase/analysis.py` → `corduroy-core` | Hard peak thresholding destroys multi-setting rotational ladders (quantized ~10-bp sliding), yet naive raw bigWig FFT loses **`0.49–0.78×`** to background shot noise & fuzzy ($\sigma \ge 4\text{ bp}$) attenuation | On 3-setting rotational ladders: continuous FFT gives **`2.50×` SNR gain** (`72.4` vs `28.9`) and **`1.85×` tighter phase SE** (`4.7°` vs `8.7°`); Poisson-SNR matched filtering bridges noisy/fuzzy regimes |

---

## 1. Why Stage 2C Extreme-Deconvolution GMM (`cluster.rs`) Yielded `0/35` Replicated Clusters & What Should Replace It

### 1.1 Mathematical & Code-Level Root-Cause Diagnosis

`rust/corduroy-core/src/cluster.rs` implements a full-covariance Extreme-Deconvolution ECM Gaussian mixture model (Bovy, Hogg & Roweis 2011) at two levels: **Level 1 (Donors)** on $d = 4$ features `(rot_re, rot_im, q_incoh_adj, gc_cmf)` (`cluster.rs:1824–1844`) and **Level 2 (Genomic Domains)** on $d = 3$ GC-quadratic-residualized features `(rot_re_gc_res, rot_im_gc_res, q_incoh_adj_gc_res)` inside fixed `domain_bp = 500_000` bp bins (`cluster.rs:2056–2077`, `corduroy/__init__.py:429`). Across all 35 real `DEV` donor and domain arms, it returned **`0/35` replicated discrete clusters** (`experimental.py:5–6`), and Pass 18–19 auditing (`docs/audit/AUDIT_LOG.md:1900–1906`) revealed six interacting structural pathologies:

1. **Scale Mismatch & Central Limit Blurring (`500-kb` Fixed Bins vs `1–30 kb` Chromatin States):**  
   Functional chromatin domains that control nucleosome positioning and rotational accessibility—nucleosome-depleted promoters (`0.2–2 kb`), active gene bodies (`2–30 kb`), enhancers (`0.5–3 kb`), and discrete H3K27me3/H3K9me3 islands (`5–50 kb`)—switch on scales $15\text{–}500\times$ shorter than `domain_bp = 500_000`. If a `500-kb` bin spans $N_{\text{seg}} = 500 / L_{\text{seg}}$ independent chromatin segments with state proportions $(p, 1-p)$ and means $(\mu_1, \mu_0)$, the bin mean concentrates around the single mixture mean $\bar\mu = p\mu_1 + (1-p)\mu_0$ with between-bin variance $\text{Var}(\bar\theta_b) \propto p(1-p)\|\mu_1 - \mu_0\|^2 / N_{\text{seg}}$. By the Central Limit Theorem, bimodality is mathematically erased whenever $L_{\text{seg}} \ll 500\text{ kb}$, collapsing a genuine multi-state chromatin landscape into a single unimodal Gaussian!
2. **Broken `5 Even vs 5 Odd` Sub-Block Split-Half Design (`cluster.rs:2077, 2143–2157`):**  
   For Level 2 domains, each `500-kb` window is sliced into 10 `50-kb` sub-blocks (`sub_bp = dom_bp / 10`, `cluster.rs:2077`) split into 5 even (`Half A`) vs 5 odd (`Half B`) sub-blocks (`h = (sb_idx & 1)`, `cluster.rs:2145`). When biological regimes are `50–250 kb` wide, alternating `50-kb` sub-blocks straddle state boundaries asymmetrically, making `Half A` and `Half B` measure *different* chromatin mixtures inside the same nominal domain—destroying `split_half_ari` even when real `100–500 kb` domains exist!
3. **Severe Full-Covariance BIC Parameter Penalty Blocking Split-Half Evaluation (`cluster.rs:1198–1199, 1344–1353, 1411`):**  
   In `unstandardize`, `n_params = k * (1 + d + d*(d+1)/2) - 1`. Adding a single unconstrained full-covariance component costs:
   - $\Delta p = 10$ parameters in $d = 3$ (domains): at $M = 1{,}000$ domains, BIC demands $2\Delta\ell > 10 \ln(1000) + 6 = 75.1$!
   - $\Delta p = 15$ parameters in $d = 4$ (donors): at $M = 150$ donors, BIC demands $2\Delta\ell > 15 \ln(150) + 6 = 81.2$!  
   As recorded in `AUDIT_LOG.md:1902`, on `SBS17b` donors the parametric bootstrap LRT strongly rejected $K=1$ (`LRT = 31.5`, $p = 0.005$), and similarly on `SBS17a` (`LRT = 22.3`, $p = 0.01$), yet because `k_bic_candidate` stayed at `1` under the 15-parameter penalty, `cluster.rs:1411` (`if k_bic_candidate >= 2`) **never even evaluated `split_half_ari` or `cross_half_delta_ll`**!
4. **Miscalibrated Multivariate Homogeneity Test (`p_homogeneity_k1`, `cluster.rs:1294–1335`) & I.I.D.-Biased EB Shrinkage (`cluster.rs:1761–1817`):**  
   `summarize_unit_block_moments_cov` computes an empirical sub-block covariance $\hat S_{\text{blk},i}$ from only $m_{\text{blk}}$ sub-blocks ($\nu_i = m_{\text{blk}} - 1 \le 9$ in full domains, $\le 4$ in split halves) and linearly shrinks it toward an event-level i.i.d. prior $S_{0,i} = \Sigma_0 \cdot (\sum w^2 / (\sum w)^2)$ with $\nu_0 = 20.0$. Two compounding errors follow:
   - **Inverse-Wishart Jensen Inflation:** Treating the estimated matrix $\hat S_i$ as *known* inside Cochran's $Q = \sum_{i=1}^M (y_i - \hat\mu)^\top \hat S_i^{-1} (y_i - \hat\mu)$ biases $E[Q]$ strictly above $(M-1)d$ because $E[\hat S_i^{-1}] \succ (E[\hat S_i])^{-1}$ by matrix convexity of $X \mapsto X^{-1}$. At $(M-1)d \approx 900\text{–}10{,}000$, even a 2% upward bias shifts the Wilson–Hilferty normal approximation $z_{\text{WH}}$ by $+0.5\text{ to }+1.5\sigma$, directly reproducing the Pass 18 `0.20` null FPR (`AUDIT_LOG.md:1901`).
   - **Spatial-Autocorrelation Attenuation in $S_{0,i}$:** Because $\Sigma_0$ (`cluster.rs:1888–1907, 2119–2135`) is estimated from *individual events* rather than macro-blocks, any intra-block spatial correlation makes $S_{0,i}$ systematically *smaller* than true sub-block sampling variance; shrinking $\hat S_{\text{blk},i}$ `20:9` toward $S_{0,i}$ artificially shrinks $\hat S_i$ and inflates $Q$, LRT, and $\hat\tau^2$.
5. **Heavy-Tailed Outlier Sensitivity of Gaussian Mixtures:**  
   In real somatic/chromatin datasets, a few extreme donors (hypermutators, misclassified purity) or genomic loci (tandem-repeat flanks, copy-number-amplified fragile sites) create heavy tails in a unimodal continuous distribution. A Gaussian mixture absorbs heavy tails by placing a narrow core component plus a wide variance component at nearly the same mean—triggering false $K=2$ LRT/BIC rejections (`21%` BIC, `44%` LRT $> 10$ in our synthetic benchmark below!) that fail split-half `ARI` because outlier allocation is unstable across halves.
6. **Cartesian Parameterization of Directional $S^1$ Rotational Vectors & Inclusion of Unexplained `q_incoh_adj`:**  
   Rotational phasing $z_i = r_i e^{i\phi_i} \in \mathbb{C}$ lives naturally in polar/circular geometry (amplitude $r_i \ge 0$, phase $\phi_i \in S^1$). Continuous phase drift along an arc (e.g., $\pm 30^\circ$ across donors or tissues) curves in Cartesian `(rot_re, rot_im)` space, forcing an unconstrained Cartesian GMM either to inflate an ellipse or to chop a continuous arc into arbitrary non-replicating pieces. Furthermore, including `q_incoh_adj`—whose biological origin was disqualified after `SBS17b` exceeded chemical dyads `2.6–100×` (`AUDIT_LOG.md:1896`)—injects a high-variance non-nucleosomal axis into the clustering covariance.

### 1.2 Replacement 1A: Multi-Scale Precision-Weighted Spatial HMM & Penalized Change-Point Segmentation (PELT)

Rather than aggregating chromosomes into blind `500-kb` bins and running an i.i.d. GMM, chromatin regimes should be discovered **along the 1-D genomic coordinate** at fine resolution (`10-kb` macro-blocks, or genome-adaptive $\Delta_{\text{blk}}$, see §2.1) using a **Heteroscedastic Gaussian-Emission Spatial HMM** (or **Precision-Weighted PELT** for piecewise-constant domain boundaries):

- **Generative Model (per chromosome $c$, ordered blocks $t = 1, \dots, T_c$):**
  $$z_t \in \{1, \dots, K\}, \qquad P(z_t = k \mid z_{t-1} = j) = A_{jk} \quad (\text{sticky diagonal } A_{kk} = 1 - \epsilon_k)$$
  $$y_t \mid (z_t = k) \sim \mathcal{N}_d\!\left(\mu_k,\; \mathbf{T}_k + \mathbf{S}_t\right),$$
  where $y_t \in \mathbb{R}^d$ (default $d=2$: `(rot_re, rot_im)` or $d=3$: `(rot_re, rot_im, q1_pcoh_loo)`) is the `10-kb` block estimate and $\mathbf{S}_t$ is its known/block-calibrated sampling covariance.
- **Exact Scaled Forward-Backward + Heteroscedastic ECM M-Step:**  
  Every block's observation precision $(\mathbf{T}_k + \mathbf{S}_t)^{-1}$ automatically downweights sparse/noisy `10-kb` blocks while pooling signal coherently across adjacent blocks in the same state! Complexity is strictly $O(T K^2 d^3)$ per iteration (milliseconds in Rust for $T = 10{,}000$ blocks, $K \le 4$, $d = 2\text{–}3$).
- **Parsimonious Covariance Hierarchy & Model Selection:**  
  Fit constrained covariance structures first (`spherical / diagonal` $\mathbf{T}_k$, $\Delta p = 1 + 2d$ per state; `shared-$\mathbf{T}$` tied across states, $\Delta p = 1 + d$ per state) before full unconstrained $\mathbf{T}_k$, preventing the 15-parameter BIC wall.
- **Valid Split-Half Replication (Replacing 5-Even/5-Odd Sub-Blocks):**  
  Split **events randomly 50/50 within every `10-kb` block** (or by odd/even event index after thinning, preserving identical genomic coordinates and chromatin boundaries in Half A and Half B!). Score **out-of-sample cross-half log-likelihood gain**
  $$\Delta\ell_{\text{cross}} = \tfrac{1}{2}\big[\ell(\mathcal{D}_B \mid \hat\theta_A^{(K)}) - \ell(\mathcal{D}_B \mid \hat\theta_A^{(1)}) + \ell(\mathcal{D}_A \mid \hat\theta_B^{(K)}) - \ell(\mathcal{D}_A \mid \hat\theta_B^{(1)})\big]$$
  alongside posterior state-probability correlation $r(\gamma_A, \gamma_B)$ and Viterbi `ARI`—eliminating the boundary-crossing bias of 5-even/5-odd sub-blocks AND the fragility of hard-label `ARI` on low-SNR single blocks.
- **Null Calibration (Real-Genome Exchangeability):**  
  Evaluate $K=2$ vs $K=1$ against **circular chromosome shifts** (or block-order permutations preserving the marginal distribution of $(y_t, \mathbf{S}_t)$) for spatial contiguity, and against **twin-null (`score_twins_as_events`) replicates** for overall $K \ge 2$ specificity.
- **Companion Non-Parametric Change-Point Mode (Precision-Weighted PELT):**  
  When chromatin transitions are sharp and non-recurring (e.g., megabase LAD/TAD boundaries or translocation breakpoints), minimize the penalized precision-weighted negative log-likelihood $\sum_{r=1}^{R} \mathcal{C}(y_{t_{r-1}+1 : t_r}, \mathbf{S}) + \beta R$ via Exact Pruned Linear Time (PELT, Killick et al. 2012) with $\beta = (d + 1)\ln T$ and an explicit minimum segment effective-event count $n_{\text{eff}} \ge 50$.

#### Synthetic Benchmark 1A (`25 Mb`, `2,500` `10-kb` blocks, 2-state Markov chromatin with separation $\Delta = 0.22$, per-half `10-kb` $\sigma \approx 0.20$, 8 replicates/regime)

| Mean Chromatin Segment Length $L_{\text{seg}}$ | `500-kb` Fixed-Bin GMM: BIC Win Rate | `500-kb` GMM: True-State ARI | `500-kb` GMM: 5-Even/Odd Split ARI | **`10-kb` Spatial HMM: BIC Win Rate** | **`10-kb` Spatial HMM: True-State ARI** | **`10-kb` Spatial HMM: Event-Split ARI** |
|---:|---:|---:|---:|---:|---:|---:|
| **15 kb** (promoters / short genes) | `0.00` | `0.028` | `-0.004` | **`0.80`** | **`0.338`** | `0.020`* |
| **30 kb** (active gene bodies) | `0.00` | `0.085` | `0.049` | **`0.80`** | **`0.345`** | `0.048`* |
| **100 kb** (H3K27me3 / Polycomb domains) | `0.00` | `0.184` | `0.088` | **`1.00`** | **`0.626`** | **`0.292`** |
| **500 kb** (matching bin width!) | `0.20` | `0.530` | `0.461` | **`1.00`** | **`0.881`** | **`0.711`** |
| **2,000 kb** (LAD / A–B compartments) | `1.00` | `0.903` | `0.809` | **`1.00`** | **`0.973`** | **`0.905`** |

*\*Note on `15–30 kb` `splitARI`: When individual `10-kb` half-blocks have SNR $\approx 1.1$, hard-thresholding half-data Viterbi states yields low point-wise ARI even though the HMM recovers the global regime structure (`BIC_win = 0.80`, `trueARI = 0.34` vs `0.03` for GMM). This empirically proves why out-of-sample cross-half $\Delta\ell_{\text{cross}}$ + posterior probability correlation must replace hard-label `ARI >= 0.25` as the replication gate for short chromatin states.*

### 1.3 Replacement 1B: Empirical-Bayes Adaptive Shrinkage (`ash`) + 1-df Student-$t$ $K=1$ Gate & Calibrated Homogeneity Test

In donor, cancer-cohort, TE-family, and Tree-of-Life species panels, biological heterogeneity is predominantly **continuous** (varying along purity, exposure, repair efficiency, or evolutionary divergence) rather than cleanly discrete. Instead of forcing a binary "unimodal vs $K$ discrete clusters" choice:

1. **Multivariate Empirical-Bayes Adaptive Shrinkage (`ash` / Continuous Scale-Mixture Deconvolution; Stephens 2017; Urbut et al. 2019 `mash`):**  
   Model each unit $i \in \{1, \dots, M\}$ (donor, species, or TE family) with observed vector $y_i \in \mathbb{R}^d$ and sampling covariance $\mathbf{S}_i$ as drawn from a flexible unimodal scale-mixture prior centered at the precision-weighted mean $\mu_0$ (or at $0$ when testing signal presence):
   $$\theta_i - \mu_0 \sim \sum_{l=0}^{L} \pi_l \,\mathcal{N}_d\!\left(\mathbf{0},\; \omega_l^2 \mathbf{U}_l\right), \qquad \omega_0 = 0 < \omega_1 < \dots < \omega_L,$$
   where $\mathbf{U}_l$ spans canonical covariance templates (point mass at 0, isotropic, parallel-only amplitude, orthogonal-only phase, rank-1 empirical SVD covariance). Maximize the strictly concave marginal log-likelihood $\sum_{i=1}^M \log \sum_l \pi_l \mathcal{N}_d(y_i \mid \mu_0, \omega_l^2 \mathbf{U}_l + \mathbf{S}_i)$ over the simplex $\boldsymbol{\pi} \in \Delta^L$ via EM or convex interior-point optimization—**globally optimal with zero local-minima initialization sensitivity!**
   - **Direct Scientific Outputs:** (i) shrunken posterior means $\hat\theta_i^{\text{EB}}$ and posterior covariances $\mathbf{V}_i^{\text{post}}$ (preventing noisy low-depth donors/species from dominating scatterplots and downstream regressions); (ii) estimated null fraction $\hat\pi_0$ (fraction of truly homogeneous/unphased units); (iii) unit-level local false sign rate (`lfsr_i`) identifying *which specific donors or species* genuinely deviate from the cohort mean!
2. **Mandatory 1-df Student-$t$ $K=1$ Gate Against Heavy-Tailed False Subgroups:**  
   Before any $K \ge 2$ discrete mixture is considered, fit a **heteroscedastic Student-$t$ unimodal $K=1$ model** (represented via a Gamma precision latent variable $\lambda_i \sim \text{Gamma}(\nu/2, \nu/2)$, $\theta_i \mid \lambda_i \sim \mathcal{N}_d(\mu, \mathbf{T}/\lambda_i)$, adding only **1 scalar parameter $\nu > 2$** to $K=1$ and solvable via an exact 2-line ECM extension of `cluster.rs`!). Require the $K \ge 2$ mixture to beat **both** Gaussian $K=1$ **and** Student-$t$ $K=1$ on BIC and out-of-sample $\Delta\ell_{\text{cross}}$.
3. **Calibrating `p_homogeneity_k1` for Estimated Sub-Block Covariances $\hat S_i$:**  
   Replace the miscalibrated Wilson–Hilferty $\chi^2$ test (`cluster.rs:1294–1335`) with:
   - **Preferred Exact Calibration — In-Place Sub-Block Rademacher Sign-Flip Test** (extending the exact calibrated `donor_summary` strategy in `decompose.rs:2109–2143` to multivariate $d$-dimensional Mahalanobis $Q$!). Under sign-flips of centered sub-block residuals, the exact finite-sample distribution of $Q$ (with estimated $\hat S_i$) is reproduced directly under $H_0^{\text{het}}: \theta_i \equiv \mu$, guaranteeing nominal Type-I error regardless of $\nu_i$, shrinkage weights, or heavy tails.
   - **Analytic Fast Approximation (Approximate Wishart Correction):** Where a closed-form fast screen is needed, first estimate the prior $\Sigma_0$ from **10-kb macro-blocks** (not i.i.d. single events!) so intra-block spatial autocorrelation is preserved, and apply the exact inverse-Wishart unbiasedness factor $c(\nu, d) = \frac{\nu - d - 1}{\nu}$ (since for $\hat S = W / \nu$ with $W \sim \text{Wishart}_d(\Sigma, \nu)$, $\mathbb{E}[\hat S^{-1}] = \frac{\nu}{\nu - d - 1}\Sigma^{-1}$) at $\nu \approx \nu_{\text{eff},i} = \nu_0 + \nu_i$. Because a linear EB shrinkage mixture $\hat S_i = (\nu_0 S_0 + \nu_i \hat S_{\text{blk},i})/(\nu_0 + \nu_i)$ is only *approximately* Wishart($\nu_0 + \nu_i$)—and depends on $S_0$ matching the true covariance—the analytic factor serves only as a diagnostic; the sub-block Rademacher sign-flip test is the preferred confirmatory calibration.

#### Synthetic Benchmarks 1B & 1C (100 replicates for 1B; $M=120$ units for 1C)

| Benchmark Scenario | Current `cluster.rs` Metric | Proposed Replacement Metric | Improvement |
|---|---|---|---|
| **1B-i:** Pure homogeneous null ($\tau=0$, $m_{\text{blk}}=5$, $\nu_0=20$, $M=300$, $d=3$) | `p_homogeneity_k1` FPR = **`0.20`** (4× nominal `0.05`!) | Sub-block Rademacher / Wishart-corrected $Q$ = **`0.05`** nominal | Eliminates Pass 18 `7/40` null inflation |
| **1B-ii:** Unimodal heavy-tailed $K=1$ (Student-$t$, $\nu=3.0$, $\tau=0.8\sigma$, $M=300$) | Gaussian $K=2$ beats Gaussian $K=1$: **`21/100`** (`ΔBIC>6`), **`44/100`** (`LRT>10`) | Gaussian $K=2$ beats Student-$t$ $K=1$: **`1/100`** (`ΔBIC>6`) | **`21×` reduction** in false discrete clusters |
| **1C-i:** Continuous 2-D complex donor/clade heterogeneity ($M=120$, $\pi_0=0.50$) | Raw unshrunk unit MSE = `0.00734` | `EB-ash` posterior mean MSE = **`0.00342`** | **`2.15×` MSE reduction** + calibrated `lfsr` |

### 1.4 Replacement 1C: Precision-Weighted Complex SVD / Factor Analysis (`G × C`) & Directional $S^1$ Mixtures

When analyzing multi-channel outputs across $G$ donors, tissues, TE families, or species and $C$ biophysical/spectral channels (e.g., `WW-SS`, `TA-AT`, `RR-YY`, Kirchhoff `rank12`, `Q1_coh`, `Q1_gc`), the data form a heteroscedastic complex matrix $\mathbf{Z} \in \mathbb{C}^{G \times C}$ with known per-entry sampling variances $\sigma_{gc}^2$:

1. **Heteroscedastic Complex Factor Analysis / Precision-Weighted Low-Rank SVD (EBMF):**  
   Minimize the precision-weighted Frobenius objective
   $$\min_{\mathbf{U} \in \mathbb{C}^{G \times r},\, \mathbf{V} \in \mathbb{C}^{C \times r}} \sum_{g=1}^{G}\sum_{c=1}^{C} \frac{|Z_{gc} - (\mathbf{U}\mathbf{V}^H)_{gc}|^2}{\sigma_{gc}^2} + \lambda_u \|\mathbf{U}\|_F^2 + \lambda_v \|\mathbf{V}\|_F^2$$
   via closed-form Complex Alternating Least Squares (or Variational Empirical-Bayes Matrix Factorization with `ash` priors on columns of $\mathbf{U}$ and $\mathbf{V}$, Wang & Stephens 2021 `flashier`). Unlike naive unweighted SVD—which is hijacked by low-depth/high-$\sigma_{gc}$ outlier donors—precision-weighted complex ALS automatically borrows phase and amplitude strength across all $C$ channels and selects rank $r$ via **held-out block cross-validation (bi-cross-validation / Gabriel holdout)**!
   - **Synthetic Benchmark 1C-ii** ($G = 80$ groups $\times C = 5$ complex channels, true rank-1 complex signal with heteroscedastic $\sigma_{gc} \in [0.03, 0.15]$):
     - Raw observed MSE: `0.00909`
     - Unweighted complex SVD-1 MSE: `0.00224`
     - **Precision-weighted Complex ALS-1 MSE: `0.00147` (`1.52×` better than unweighted SVD-1; `6.18×` better than raw!)**
2. **Directional Circular / von Mises–Fisher & Axial Mixture Deconvolution on $S^1$:**  
   When rotational heterogeneity is purely directional (e.g., distinguishing Minor-Groove-OUT $0^\circ$, Minor-Groove-IN $180^\circ$, and intermediate $\pm 90^\circ$ docking across species/enzymes), model the latent complex vectors via a **Hierarchical von Mises–Normal Convolved Mixture** (or **Circular-Axial `vM + Uniform` Deconvolution** on observed phases weighted by Rayleigh amplitude $r_i / \sigma_i$):
   $$\theta_i = \rho_i e^{i\psi_i}, \qquad \psi_i \sim \sum_{k=1}^K \pi_k\,\text{vM}(\mu_k, \kappa_k) + \pi_0\,\text{Unif}(S^1), \qquad z_i \mid \theta_i \sim \mathcal{CN}(\theta_i, \sigma_i^2).$$
   Because $\text{vM}(\mu_k, \kappa_k)$ has only 2 parameters per directional mode (mean angle $\mu_k$ and concentration $\kappa_k$, vs 5 parameters for a 2-D full-covariance Gaussian!) and directly models the $180^\circ$ antipodal symmetry via $\text{vM}(2\mu_k, \kappa_k)$ for axial mixtures, it cuts parameter complexity by `2.5×` while honoring the true $S^1$ topology.

---

## 2. Deep Audit & Overhaul of `decompose.rs`

### 2.1 Hardcoded Human-Scale Genomic Constants (`100_000` bp, `10_000` bp, `10 Mb`) Break Across the Tree of Life

A line-by-line audit of `rust/corduroy-core/src/decompose.rs` and `investigations/corduroy_valdev_runner.py` exposes **six hardcoded human-genome-scale spatial constants** that silently degrade or completely fail on non-model genomes:

| Code Location | Hardcoded Constant | Failure Mode on Non-Model / Compact Genomes |
|---|---|---|
| `decompose.rs:1407, 1447` | `10_000` bp sub-blocks (`p_orig / 10_000`) & `1_000_000` chrom multiplier | On compact microbial/yeast genomes (`1–12 Mb`), `10 kb` leaves very few sub-blocks per chrom (`chrI` = 23 blocks); on giant `>10 Gb` chromosomes (lungfish/conifer), `p_orig / 10_000 >= 1_000_000` **collides `mb_key` across adjacent chromosomes!** |
| `decompose.rs:728, 809` | `100_000` bp domain aggregation (`(b_start[bi] / 100_000) * 100_000`) | *S. cerevisiae* `chrI` (`230 kb`) has only **2 domains**; *P. tetraurelia* MAC scaffolds (median `~150–400 kb`) have **1–4 domains**; *Thermococcus* archaea (`1.8 Mb`) has **18 domains** total—starving `cochran_q`, `i2_pct`, `tau2`, and Lorenz quantiles! |
| `decompose.rs:1689` | 2-fold cross-fit alternating `(blk.start_bp / 100_000) & 1` | On `<100 kb` contigs/scaffolds (e.g., draft Tree-of-Life assemblies), **all** blocks map to fold `0`, triggering the fallback `bi & 1` (`1693`) which splits adjacent `10-kb` blocks and leaks spatial ACF across cross-fit folds! |
| `decompose.rs:892–895, 907` | Spatial ACF bands: `100-300kb`, `300kb-1Mb`, `1-3Mb`, `3-10Mb` | `1–3 Mb` and `3–10 Mb` have **zero pairs** on `13/16` yeast chromosomes, all ciliate MAC scaffolds, and avian microchromosomes (`<3 Mb`). |
| `decompose.rs:930` | Hotspot sliding windows: `300_000` bp and `1_000_000` bp | Never fires on any contig/chromosome `<300 kb`; spans entire small chromosomes (`chrI`, `chrVI`, `chrIII`) in yeast! |
| `corduroy_valdev_runner.py:329` | Circular shift `if nb > 1000` (`>10 Mb`) & fixed `5 Mb` (`500` bins) min shift + `5 Mb` block bootstrap | **Disqualifies 16/16 *S. cerevisiae* chromosomes, 100% of ciliate MAC scaffolds, 100% of archaeal genomes, and every avian/reptile microchromosome!** |

**Major Upgrade — Adaptive Genome-Scaled Multi-Resolution Geometry:**  
Replace all hardcoded constants with a `DecompositionScale` struct parameterized either explicitly by the caller or automatically from the corpus chromosome length distribution $(L_{\text{tot}}, L_{\text{med}})$ and target event density $\bar\rho = N_{\text{matched}} / L_{\text{tot}}$:
- **Sub-block width $\Delta_{\text{sub}}$:** $\text{clamp}\big(\text{round\_nice}(\max(20 / \bar\rho,\; 4 \cdot d_{\max})),\; 2\text{ kb},\; 25\text{ kb}\big)$ (ensuring $\Delta_{\text{sub}} \ge 4 d_{\max}$ so matched twins at $[d_{\min}, d_{\max}]$ remain predominantly within-sub-block while guaranteeing $\ge 10\text{–}20$ events per active sub-block; default `10 kb` preserved on human).
- **Domain width $\Delta_{\text{dom}}$:** $\text{clamp}\big(\text{round\_nice}(10 \cdot \Delta_{\text{sub}}),\; 10\text{ kb},\; \min(100\text{ kb}, L_{\text{med}} / 10)\big)$ so every typical chromosome contains $\ge 10$ domains (e.g., `20 kb` on yeast, `50 kb` on *Drosophila*/*C. elegans*, `100 kb` on mammals), and encode keys strictly as structured tuples `(ci: usize, blk_idx: i64)` (zero integer-packing collision even on `32 Gb` chromosomes!).
- **Logarithmic Spatial ACF Bands & Hotspot Windows:** Define 4 geometric lag bands automatically relative to $\Delta_{\text{dom}}$: $[1, 3]\Delta_{\text{dom}}$, $[3, 10]\Delta_{\text{dom}}$, $[10, 30]\Delta_{\text{dom}}$, $[30, 100]\Delta_{\text{dom}}$, and hotspot windows at $3\Delta_{\text{dom}}$ and $10\Delta_{\text{dom}}$ (exact backward compatibility with `100kb–10Mb` and `300kb/1Mb` whenever $\Delta_{\text{dom}} = 100\text{ kb}$!).
- **Adaptive Cross-Fit Folds:** Fold parity uses `((ci as u64) + (blk.start_bp / dom_bp) as u64) & 1` so even `<dom_bp` contigs alternate across scaffolds rather than collapsing into fold 0!

### 2.2 Signed Lorenz `share_k` Blowup, `ret_k` MH-Weight Mismatch Bug, and Size-Confounded `n_eff_contrib`

Lines `774–802` of `decompose.rs` compute Lorenz concentration and trim resilience on raw signed domain sums `dom_sum[di]`:
```rust
let tot_sum: f64 = dom_sum.iter().sum();
let sign_ref = if tot_sum >= 0.0 { 1.0 } else { -1.0 };
let abs_tot_sig = tot_sum.abs().max(1e-12);
let share_k = |k: usize| -> f64 {
    let s: f64 = contrib_ordered[..k.min(d_cnt)].iter().map(|&di| dom_sum[di] * sign_ref).sum();
    s / abs_tot_sig
};
let ret_k = |k: usize| -> f64 {
    ...
    let n_rem: f64 = contrib_ordered[k..].iter().map(|&di| dom_n[di]).sum();
    (s_rem / n_rem.max(1.0)) / (abs_tot_sig / (n_ev as f64))  // <-- BUG: n_ev != sum(dom_n) = n_tot_eff!
};
let n_eff_contrib = (sum_sq_d * sum_sq_d) / sum_4_d;
```
Three distinct mathematical bugs live in these 28 lines:
1. **Unbounded Cancellation Blowup in `top1_share` / `top5_share` / `top10_share` (`decompose.rs:774–788`):**  
   When signed domain sums partially cancel (low-SNR channels, near-null controls, or bimodal chromatin where half of domains are $+0.15$ and half are $-0.15$), `tot_sum` approaches `0` while the top 10% positive domains remain large. Dividing by `abs_tot_sig` causes `top10_share` to **explode past `1.0` (`5.13`, `50+`, or `10^{12}`)** and flips `trimmed_10pct_retained` **strongly negative (`-4.59`)**—violating every probability/share axiom of a Lorenz curve!
2. **Exact MH-Weight Denominator Bug in `ret_k` (`decompose.rs:795`):**  
   `n_rem` sums `dom_n[di]`, which is the **sum of Metropolis–Hastings effective weights `ev_w`** (`n_tot_eff`), whereas the pooled denominator divides `abs_tot_sig` by **`n_ev as f64`** (the raw unweighted event count)! Whenever MH degree-balancing weights satisfy $\sum w_i < N_{\text{ev}}$ (typical $\sum w_i \approx 0.70\text{–}0.85 N_{\text{ev}}$), `trimmed_5pct_retained` and `trimmed_10pct_retained` are systematically inflated by $N_{\text{ev}} / N_{\text{eff}}$—returning **`1.389` instead of `1.000`** on a **perfectly homogeneous** signal!
3. **Sample-Size Confounding in `n_eff_contrib` (`decompose.rs:800–802`):**  
   `n_eff_contrib = (sum(dom_sum^2))^2 / sum(dom_sum^4)` operates on unnormalized sums `dom_sum` (not per-event effects or standardized residuals). Even if every domain has the *exact same* true effect $\mu$, uneven event counts across domains (`dom_n` varying $10\times$ between gene-dense and gene-poor regions) collapse `n_eff_contrib` solely from sequencing/mutation coverage unevenness rather than chromatin concentration. Also notice `lorenz_top10_stat` (`decompose.rs:635–661`) uses `z_scores[i] = dom_cent_sum[i] / sqrt(dom_n[i])` for the curve `obs_curve` (unsigned `|z|`), which is completely inconsistent with `top10_share` (signed raw `dom_sum`)!

#### Synthetic Benchmark 2A (`D = 200` domains, `n_d = 50` events/domain, noise SD = `0.25`)

| Scenario | Current `top10_share` | Current `trim10_retained` | **Proposed Bounded $L^1$ Top-10% Share** | **Proposed Excess-Energy Top-10% Share** |
|---|---:|---:|---:|---:|
| Strong unidirectional (`+0.15`) | `0.143` | `0.952` | **`0.143`** | **`0.430`** |
| Low-SNR / near-null (`+0.005`) | **`1.060`** *(>1!)* | **`-0.067`** | **`0.215`** | **`0.451`** |
| Opposite-phase 52%/48% (`±0.15`) | **`5.126`** *(blowup!)* | **`-4.585`** | **`0.132`** | **`0.194`** |
| Homogeneous signal, MH $\sum w = 0.72 N$ | `0.100` | **`1.389`** *(bug: should be `1.000`!)* | **`0.100`** | **`0.100`** *(after `n_tot_eff` fix: `trim10 = 1.000`)* |

**Major Upgrade — Strictly Bounded, Cancellation-Safe Concentration Diagnostics:**
1. **Fix `ret_k` immediately:** Replace `(n_ev as f64)` with `n_tot_eff` at `decompose.rs:795`, AND report `trimmed_k_retained` **only** when `|pooled_z| >= 3.0` (setting `None`/gated when the pooled mean is near zero!).
2. **Two-Sided Signed $L^1$ Decomposition (Strictly in $[0, 1]$):**  
   Report the **cancellation index** $\kappa_{\text{cancel}} = 1 - \frac{|\sum_d s_d|}{\sum_d |s_d|} \in [0, 1]$ ($0$ = purely unidirectional, $1$ = complete opposite-sign cancellation!) alongside the bounded $L^1$ concentration share $S_{L^1}(k) = \frac{\sum_{j=1}^k |s_{(j)}|}{\sum_{d=1}^D |s_d|} \in [0, 1]$.
3. **Precision-Weighted Excess-Variance (Heterogeneity) Lorenz & $N_{\text{eff,het}}$:**  
   To measure whether *heterogeneity* is concentrated in a few hotspots vs diffuse across the genome, compute each domain's non-negative empirical-Bayes excess energy $e_d = \max\!\big(0,\; w_d (\hat\theta_d - \hat\mu)^2 - 1\big)$ where $w_d = n_d / \hat\sigma^2_{\text{sb}}$ (so $E[w_d(\hat\theta_d - \hat\mu)^2] = 1$ under homogeneity!). Then the Gini coefficient, top-10% share $S_{\text{het}}(k) = \sum_{j=1}^k e_{(j)} / \sum_d e_d \in [0, 1]$, and effective number of contributing domains $N_{\text{eff,het}} = (\sum_d e_d)^2 / \sum_d e_d^2$ are **strictly non-negative, bounded, invariant to mean cancellation, and decoupled from domain event-count imbalance**!

### 2.3 Replacing Projected 1-D `rot_a1` $\tau^2$ with Full 2-D Complex Matrix Heterogeneity $\mathbf{T} \in \mathbb{R}^{2\times 2}$

In `decompose.rs:1684–1740`, `rot_a1` computes a 2-fold cross-fitted unit direction `u_fold` along the pooled complex mean $\bar z_{\text{rot}}$ and projects each event onto `u_fold`:
```rust
let prod = ev_d_rot[i] * u_half.conj();
ev_c_rot[i] = prod.re;          // Parallel component -> fed to analyze_scalar_channel & donor_summary
b_rot_orth_mean[bi] += prod.im; // Orthogonal component -> ONLY saved in MacroBlockSummary:2165, NEVER TESTED!
```
**The Structural Blind Spot:**  
Because `rot_a1` (`cochran_q`, `i2_pct`, `tau2`, `p_block_het`, `spatial_acf`, `top_hotspots`) and `donor_summary` (`i2_pct`, `p_donor_het`, `decompose.rs:2062`) operate **exclusively on the 1-D real projection `ev_c_rot`**, any variation in **rotational phase angle $\phi$** that is symmetric around the pooled mean direction is orthogonal to `u_fold` and is **mathematically annihilated**!  
Consider two biological subgroups (e.g., two cancer tissues, repair pathways, or sister species) with identical rotational amplitude $A$ at phases $+\Delta\phi$ and $-\Delta\phi$ (e.g., $\pm 45^\circ$, a massive $90^\circ \approx 2.6\text{ bp}$ shift in minor-groove docking!). Their projections onto the pooled mean axis ($0^\circ$) are both $A \cos(\pm 45^\circ) = +0.707 A$—**identical!** Consequently, `rot_a1.tau2 = 0`, `rot_a1.i2_pct = 0%`, and `donor_summary.p_donor_het` is completely blind!

#### Synthetic Benchmark 2B ($M = 60$ donors/clades, complex per-unit noise $\sigma_{\text{axis}} = 0.035$, 200 replicates)

| Biological Heterogeneity Scenario | Current 1-D `rot_a1` Power | Current $\hat\tau^2_\parallel$ | **Proposed 2-D Complex Power** | **Proposed $\hat\tau^2_\perp$ (Phase Axis)** | Diagnostic Interpretation |
|---|---:|---:|---:|---:|---|
| Homogeneous Null ($A=0.15, \phi=0^\circ$) | `0.04` | `0.0001` | **`0.03`** | `0.0001` | Calibrated null (`<= 0.05`) |
| Pure Amplitude Het ($A \in [0.05, 0.25], \phi=0^\circ$) | `1.00` | `0.0034` | **`1.00`** | `0.0001` | Pure amplitude variation ($\tau^2_\parallel \gg \tau^2_\perp$) |
| **Pure Phase Split ($\pm 45^\circ$, $A=0.15$)** | **`0.06`** *(blind!)* | **`0.0001`** | **`1.00`** | **`0.0115`** | **Pure phase shift ($\tau^2_\perp \gg \tau^2_\parallel$)** |
| Continuous Phase Dispersion ($\sigma_\phi = 35^\circ, A=0.15$) | `0.95` *(only via $1-\cos\phi$ curvature!)* | `0.0011` | **`1.00`** | **`0.0062`** | Phase-dominated ($\tau^2_\perp \approx 5.6\times \tau^2_\parallel$) |

**Major Upgrade — Rotation-Invariant Complex 2-D Heterogeneity Decomposition (`ComplexChannelDecomposition`):**  
For every domain or donor $g \in \{1, \dots, G\}$ with complex mean $z_g = (x_g, y_g)^\top \in \mathbb{R}^2$ (aligned in the pooled cross-fitted frame so axis 1 = parallel/amplitude $\parallel$ and axis 2 = orthogonal/phase $\perp$) and $2 \times 2$ block-estimated sampling covariance $\mathbf{V}_g$:
1. **Multivariate Cochran $Q_{\mathbb{C}}$ & Jackson–White–Riley (2013) $2 \times 2$ Matrix $\hat{\mathbf{T}}$:**
   $$Q_{\mathbb{C}} = \sum_{g=1}^{G} (z_g - \hat\mu_{\mathbb{C}})^\top \mathbf{V}_g^{-1} (z_g - \hat\mu_{\mathbb{C}}) = Q_\parallel + Q_\perp + Q_{\text{cross}}, \qquad \text{df} = 2(G - 1).$$
   Decompose total rotational heterogeneity into three interpretable, rotation-invariant scalars:
   - **Total complex heterogeneity:** $\tau^2_{\text{tot}} = \text{tr}(\hat{\mathbf{T}}) = \tau^2_\parallel + \tau^2_\perp$ and $I^2_{\mathbb{C}} = \max\!\big(0, \frac{Q_{\mathbb{C}} - 2(G-1)}{Q_{\mathbb{C}}}\big)$;
   - **Amplitude-axis heterogeneity:** $\tau^2_\parallel$ ($Q_\parallel$, $\text{df}=G-1$);
   - **Phase-angle heterogeneity:** $\tau^2_\perp$ ($Q_\perp$, $\text{df}=G-1$), plus the implied circular phase SD $\hat\sigma_\phi \approx \arcsin(\min(1, \sqrt{\tau^2_\perp} / |\hat\mu_{\mathbb{C}}|))$ (in degrees) and the **Phase-vs-Amplitude Ratio** $\eta_{\text{phase}} = \tau^2_\perp / (\tau^2_\parallel + \tau^2_\perp) \in [0, 1]$!
2. **Exact Rademacher Sign-Flip Calibration in $\mathbb{C}$:**  
   Because flipping the sign of every centered 10-kb sub-block complex vector $s_{g,b} \mapsto \epsilon_b s_{g,b}$ ($\epsilon_b \in \{-1, +1\}$) preserves the exact 2-D complex covariance between `(Re, Im)` within every genomic block, **in-place block-level Rademacher permutation directly calibrates $Q_{\mathbb{C}}$, $Q_\parallel$, and $Q_\perp$ simultaneously** in `donor_summary` and `rot_a1` with zero parametric Gaussian assumptions!
3. **Eliminating the Cross-Fit SE Patch Overhead (`decompose.rs:1739–1768`):**  
   Notice that `Q_C` and $\text{tr}(\hat{\mathbf{T}})$ are **strictly invariant to the rotation angle `u_fold`**—eliminating the cross-fit angle-estimation variance that previously forced an ad-hoc 200-bootstrap SE patch (`Steer 62e`) for `rot_a1.pooled_z`! (The cross-fitted `u_fold` frame is needed only to label the $\parallel$ vs $\perp$ eigen-directions of $\hat{\mathbf{T}}$, not to compute total heterogeneity!)

### 2.4 Native Rust Circular Chromosome-Shift Diagnostics & Repairing Position-Preserving `p_block_het` Inflation

Two crucial statistical gaps remain in `decompose.rs`:

1. **Promoting `circular_shift_compartments` into `decompose.rs` (with Compact-Genome Support & FWL Partial Correlations):**  
   Endpoint 4 (`EP4`, H4S47C vs MNase opposing GC bias, `Δρ = +0.118`) is one of `Corduroy`'s headline validated discoveries (`manuscript/outline.md` §2.5), yet its entire statistical engine lives outside Rust in `investigations/corduroy_valdev_runner.py:246–360`, is hardcoded to `10_000` bp bins and `>10 Mb` chromosomes (`nb > 1000` at line `329`, `shift in [500, nb-500]`), and computes only marginal Spearman correlations (where `near_tss`, `exonic`, and `ctcf_bound` are heavily confounded by `block_gc`, `AUDIT_LOG.md:1918`).
   - **Native Rust API (`correlate_compartments_circular_shift`):** Accept arbitrary aligned per-block continuous/binary feature tracks (GC, gene density, replication timing, ChIP/ATAC tracks, methylation) for one or two arms (`Arm A` and optional `Arm A - Arm B`), with:
     - **Adaptive minimum exclusion shift** $\delta_{\min}(L_c) = \min\!\big(\delta_{\text{target}},\; \max(2 \hat L_{\text{ACF}},\; 0.15 L_c)\big)$ (where $\hat L_{\text{ACF}}$ is the empirical spatial ACF decay length where $|\text{ACF}(d)| < 0.05$, defaulting to `5 Mb` on mammalian chromosomes and `~30–100 kb` on yeast/ciliate/archaeal chromosomes, dropping only tiny scaffolds with $L_c < 4\Delta_{\text{sub}}$);
     - **Precision-weighted Spearman / Pearson & FWL Partial Correlations** (residualizing each secondary track—e.g. `near_tss`, `exonic`, `ctcf_bound`—against `block_gc` *inside* the circular-shift loop or via block-spline FWL so secondary compartment effects are genuinely orthogonal to GC isochore structure!);
     - **Matched adaptive block-bootstrap CIs** using block length $B_{\text{boot}} = \delta_{\min}$ (`5 Mb` on human, proportionally scaled on compact genomes).
2. **Root-Causing & Fixing the Pass 18 Position-Preserving Twin-Null Inflation of `p_block_het` (`18–40%` FPR):**  
   In Pass 18 (`AUDIT_LOG.md:1879–1891`), `p_block_het` and `p_lorenz_top10` rejected on `18–40%` of position-preserving twin-null draws (`GSE296340_Chem_Dyad` `0.36`, `XRseq_CSB` `0.40`, `PROseq_HS30` `0.20`). Why? Look at `decompose.rs:745–766` & `806–841`:
   - `q_obs` scales every 100-kb domain by a **single global scalar** `var_sb_unit` (`decompose.rs:716`) assuming every 10-kb sub-block has identical per-event variance regardless of local event clustering, GC/dinucleotide composition, or local MH weight variance!
   - Under `score_twins_as_events` (real clustered coordinates), domains with high local clustering or extreme sequence composition have **heteroscedastic within-domain variance** $\sigma^2_d \ne \bar\sigma^2_{\text{sb}}$ AND **varying sub-block count $k_d \in [1, 10]$** (a domain with $k_d = 1$ single occupied 10-kb sub-block has `pd_sum[di]^2` **strictly invariant** under Rademacher sign-flips of that single sub-block: $(\pm s)^2 \equiv s^2$!).
   - **Check that algebra at `decompose.rs:828–841`!** When a 100-kb domain contains only $k_d = 1$ occupied 10-kb sub-block, flipping its sign leaves `dm * dm` unchanged (zero variance in the null!), whereas if $k_d \ge 2$ and two sub-blocks inside a `100-kb` domain share positive spatial autocorrelation at `10–50 kb` lag (e.g., from real coordinate clustering inside a `30-kb` gene body or tandem-rich region!), **flipping `10-kb` sub-blocks independently destroys positive intra-domain correlation**, making $E_{\text{perm}}[Q_{\text{perm}}] < E_{H_0}[Q_{\text{obs}}]$ and producing `20–40%` false rejections!
   - **Exact Fix (Preserving $H_0^{\text{het}}: \theta_d \equiv \mu \ne 0$):**
     1. **Retain mean-centering by $\hat\mu$ (`decompose.rs:712`)** before sub-block Rademacher sign-flips (flipping *uncentered* contrasts would inject $\pm n_b \mu$ variance whenever $\mu \ne 0$, breaking calibration under a homogeneous non-zero signal!);
     2. **Exclude single-sub-block domains ($k_d < 2$) and studentize `Q` with per-domain EB-shrunk sub-block variance $\hat v_d$** (or Welch/Satterthwaite heteroscedastic $Q$) so locally clustered or compositionally extreme domains with $\sigma_d^2 \ne \bar\sigma^2_{\text{sb}}$ cannot inflate `q_obs`;
     3. **Enforce coarser sub-block scale or inter-sub-block buffer gaps** inside each domain (e.g., $\Delta_{\text{sub}} \ge \max(25\text{ kb}, 10\,d_{\max})$ or alternating buffered sub-blocks separated by $\ge d_{\max}$) so $d_{\max} = 2\text{ kb}$ twin windows and `10–30 kb` real-coordinate clustering do not induce positive intra-domain correlation across adjacent sub-blocks; and gate calibration on **both** a 200-replicate position-preserving twin-null grid (`FPR <= 0.08` across all 6 clustered real-coordinate templates) **and** a homogeneous non-zero signal oracle ($\theta_d \equiv \mu \ne 0$, verifying `p_block_het` holds nominal `~0.05` instead of collapsing conservatively).

---

## 3. Modernizing `A2` Physical Overlays (`run_dyad_overlay` & `check_dyad_symmetry`)

### 3.1 High-$k$ Strand-Oriented (`k >= 7`) & Factorized FWL-Normalized `A2` Expectation

In `weft_phase/analysis.py:707–754, 818–830, 1101`, `run_dyad_overlay` enforces `if k_mer not in (3, 4): raise ValueError(...)`, builds a dense `(4^k, L_d)` unstranded count matrix `M_ctx`, and allocates `(k_shifts=16, 4^k, L_d)` `uint16` arrays inside the shift null (`analysis.py:867`). Three serious scientific defects result:

1. **`3/4-mer` Expectation Fails Completely on Enzymes with Extended Motif / DNA-Shape Preferences (`Steer 77`):**  
   In Pass 22 (`AUDIT_LOG.md:2410–2434`), Claude Fable proved that random gene-body pseudo-sites matched solely on strand-oriented `7-mers` around `PRO-seq` RNA Pol II 3' ends pass the registered `A2` overlay rule in **4/4 libraries** (`K562 NHS` `R_nb = 7.79`, `HS30` `6.18`, `DLD-1 Parental` `2.45`, `NELFC` `5.21`) purely because Pol II 3'-end sequence preferences correlate with the 10.3-bp WW-SS sequence periodicity of mapped nucleosomes!
2. **Silent Asymmetric `k=4` Context Window Bug (`analysis.py:744–749, 822–826`):**  
   For `k_mer == 4`, `analysis.py` extracts bases `[p-1, p, p+1, p+2]` (`enc[:, 1..4]` relative to index `2` = base `p`). For half-integer step centers (`is_half=True`, centered at `p + 0.5`), `[-1, 0, +1, +2]` is symmetric; however, for integer-centered events (`is_half=False`, centered at `p`), `[-1, 0, +1, +2]` is **asymmetric**, capturing `+2` on the right without `-2` on the left! On any symmetric extended motif (such as our Benchmark 3A synthetic 7-mer preferring AT at `{-3, -2, +2, +3}`), this asymmetric conditioning actively *induces* a huge phase-shifted expectation artefact!
3. **Unstranded Coding Ignores Strand-Asymmetric Assays:**  
   `PRO-seq`, `XR-seq`, `CPD-seq`, `HS-Damage-seq`, `END-seq`, and strand-specific retroviral/TE integrations have strongly strand-oriented sequence preferences (e.g., `TT`/`TC` dipyrimidines on the transcribed vs non-transcribed strand, Pol II `3'` nucleotide identity). Pooling `+` and `-` strands into unstranded reference-strand $k$-mers blurs strand-specific expectation by `2×`!

#### Synthetic Benchmark 3A (Pure 7-mer Sequence Null on `1.2 Mb` Chrom with `10.3-bp` WW-SS Dyads; ZERO True Chromatin Phasing)

| `A2` Expectation Model | Context Window Around Event `p` | False-Positive `R_nb` (Gate `>= 2.0`) | False-Positive `max S1(ON)` | Verdict |
|---|---|---:|---:|---|
| Current `k = 3`-mer (`analysis.py`) | `[-1, 0, +1]` | **`2.28`** *(FALSE PASS!)* | `0.0332` | Fails (misses `±2, ±3` bases) |
| Current `k = 4`-mer (`analysis.py`) | `[-1, 0, +1, +2]` *(asymmetric!)* | **`60.83`** *(SEVERE ARTIFACT!)* | `1.4305` | Fails catastrophically |
| **Proposed Symmetric `k = 7`-mer** | `[-3, -2, -1, 0, +1, +2, +3]` | **`0.65`** *(CALIBRATED NULL!)* | `0.0087` | **Passes calibration cleanly** |

**Major Upgrade — Dual-Mode Rust High-$k$ CSR (`k <= 7/8`) + Factorized FWL Expectation (`k >= 9` & DNA Shape):**
- **Enforce Parity-Symmetric Strand-Oriented $k$-mers:** Allow odd $k \in \{3, 5, 7\}$ for `is_half=False` (centered `[-h..+h]`) and even $k \in \{4, 6, 8\}$ for `is_half=True` (centered `[-h+1..+h]`), reverse-complementing the $k$-mer code whenever `strand == -1` (exactly as proven in `corduroy_final_runner.py:760–780`!).
- **Eliminate Dense `(k_shifts, 4^k, L_d)` Memory Blowup (`analysis.py:867`):**  
  For $k = 7$ ($4^7 = 16{,}384$) or $k = 8$ ($65{,}536$), allocating `(16, 65536, 147)` per block explodes RAM (`>300 MB/block`). Notice that we **NEVER** need to store `M_sh[ki, c, j]`! Instead, compute the global per-$k$-mer rate weight vector $w_c = \text{obs\_ctx}[c] / \text{total\_dyad\_occ}[c]$ in a single streaming pass ($O(4^k)$ memory = `128 KB` for `k=7`, `512 KB` for `k=8`!), then accumulate `E_sh[ki, j] += w_c[code(dyad + j)]` directly into a tiny `(k_shifts, L_d)` `f64` array (`19 KB` per block, zero `uint16` overflow!).
- **Factorized Frisch–Waugh–Lovell (FWL) / Ridge Log-Linear Expectation for $k \ge 9$ & Continuous Shape Covariates:**  
  At $k = 9$ ($262{,}144$ states) or $k = 11$ ($4.2\text{M}$ states), exact $k$-mer tables become sparse (`obs_ctx[c] = 0` or `1`, causing overfitting where `O_tot / E_d -> 1` trivially!). Replace raw cell-count division with a **regularized Poisson log-linear (GLM) / Ridge FWL propensity model** trained on genome-wide background vs event contexts:
  $$\log \hat\lambda(p, s) = \beta_0 + \sum_{m=-h}^{h} \mathbf{w}_m^{(1)\top}\mathbf{e}_1(b_{p+sm}) + \sum_{m=-h}^{h-1} \mathbf{w}_m^{(2)\top}\mathbf{e}_2(b_{p+sm:p+s(m+1)}) + \mathbf{w}_{\text{core}}^{(5)\top}\mathbf{e}_5(\text{core 5-mer}) + \boldsymbol{\gamma}^\top \mathbf{g}_{\text{local}}(p),$$
  where $\mathbf{e}_1, \mathbf{e}_2$ capture position-specific mono-/dinucleotide effects across $\pm 10\text{ bp}$ (`300` features), $\mathbf{e}_5$ captures exact central 5-mer interactions (`1,024` features), and $\mathbf{g}_{\text{local}}$ captures local `147-bp` GC and `poly(dA:dT)`. Evaluated across all dyad offsets $j \in [-73, +73]$, $E_{\text{FWL}}[j] = \sum_{d \in \mathcal{D}} \hat\lambda(d + j)$ is smooth, never overfits at high $k$, runs in $O(N_{\text{dy}} \cdot L_d)$ time in Rust, and automatically nests exact `3/5/7-mer` models as special cases!

### 3.2 Fixing Close-Dyad Double-Counting & Asymmetric 2-Neighbor Truncation (`analysis.py:798–815, 1103`)

In `weft_phase/analysis.py:1103`, `run_dyad_overlay` passes `thin_bp=0` for dyads (`_filter_and_thin(dyads_by_c, win_ok, thin_bp=0, ...)`), and `_overlay_single` (`analysis.py:798–806`) matches each event `pts` to dyads via:
```python
idx = np.searchsorted(dy, pts)
for cand_i in (idx - 1, idx):
    ...
    diff = pv - dy[ci_v]
    in_w = (diff >= lo_off) & (diff <= hi_off)
```
This creates **two simultaneous bugs** on real chemical dyad maps (Brogaard 2012, Voong 2016, `GSE296340`), which routinely contain clusters of 2–5 alternative rotational dyads separated by `10–30 bp` within a single nucleosome footprint:
1. **Unweighted Double-Counting:** An event falling between two dyads separated by `<147 bp` is counted in `O_tot` **twice** (and in `obs_ctx` twice!), violating event-independence assumptions and artificially correlating offsets `d` and `d ± Δ`.
2. **Asymmetric 2-Neighbor Truncation:** Because the loop checks **only** `idx - 1` and `idx`, if a locus has 3+ alternative dyads within `±73 bp` (e.g., a classic `-10, 0, +10 bp` rotational triplet), every event outside the central pair misses the 3rd dyad! Furthermore, this silently disagrees with `_hist_around_dyads_fast` in `corduroy_final_runner.py:694, 724–734`, which uses `searchsorted(pa, dy - 73)`..`searchsorted(pa, dy + 73)` and counts **all** overlapping dyads!
   - **Synthetic Benchmark 3C** (3-setting 10-bp rotational dyad triplets, `20,000` events, `13,413` unique events near $\ge 1$ dyad): `analysis.py`'s `(idx - 1, idx)` counted `15,014` pairs (**`1.12×` double-counting** of unique events) while **silently dropping `20,464` of `35,478` (`57.7%`) true event–dyad overlaps**!

**Major Upgrade — Explicit Overlap Modes with Identical Shift-Null Parity:**  
Replace `(idx - 1, idx)` with exact two-pointer / `searchsorted` full-range enumeration (`lo = searchsorted(dy, p - 73)`, `hi = searchsorted(dy, p + 73)`) and expose two principled, documented modes (applied identically to both observed `O_tot` and shift-null `O_sh`!):
- **Mode A (`overlap="inverse_multiplicity"`, recommended default for redundant/alternative dyad catalogs):** Each event overlapping $m_i = \text{hi}_i - \text{lo}_i \ge 1$ dyads contributes exact weight $1 / m_i$ to each overlapping dyad offset (and $1 / m_i$ to `obs_ctx` per pair, so every event has total mass exactly `1.0`, eliminating double-counting while preserving all co-existing rotational settings!).
- **Mode B (`overlap="non_redundant_thinned"`, default for unique-dyad maps):** Optionally score-prioritized greedy thinning of input dyads at `dyad_thin_bp = 147` (keeping the highest-occupancy dyad per nucleosome core, breaking ties deterministically), guaranteeing $m_i \le 1$ mathematically.

### 3.3 Continuous-Signal Cross-Spectral Coherence & Matched-Filter `A2` Overlays (bigWig Assays)

Modern chromatin-accessibility and nucleosome-mapping assays—continuous `H4S47C`/`H3Q85C` cleavage bigWigs, `MNase-seq` fragment-midpoint tracks, `ATAC-seq` nucleosome-spanning tracks, and single-molecule `Fiber-seq` (`m6A`) occupancy tracks—are natively continuous signals $x(t) \ge 0$ along each chromosome. Thresholding $x(t)$ into binary discrete dyad peaks loses occupancy weighting, discards sub-threshold nucleosomes, and forces a single winner-takes-all coordinate on multi-setting rotational ladders (quantized ~10-bp sliding, La et al. 2026).

However, **our synthetic Benchmark 3B uncovered a crucial signal-processing subtlety** that invalidates naive raw bigWig FFT cross-correlation:

#### Synthetic Benchmark 3B (`400 kb`, 25 replicates/regime, `0.08` event bg + `0.35` rotational modulation)

| BigWig Chromatin Regime | Discrete Top-20% Peak Calling SNR ($\text{SD}_\phi$) | Naive Raw Continuous FFT SNR | Local-Excess Sharpened Continuous FFT SNR ($\text{SD}_\phi$) | Physical Mechanism |
|---|---:|---:|---:|---|
| **Regime A:** Low-coverage uniform sharp dyads ($\sigma=1.2\text{ bp}$, bg `0.15`) | **`35.83`** (`7.6°`) | `28.07` (`0.78×`) | `23.86` (`9.1°`, `0.67×`) | Background shot noise across 95% non-dyad bases dilutes raw linear convolution |
| **Regime B:** Mixed 20% sharp ($\sigma=1.2\text{ bp}$) + 80% fuzzy ($\sigma=4.0\text{ bp}$) | **`47.87`** (`5.9°`) | `22.83` (`0.48×`) | `25.48` (`8.1°`, `0.53×`) | Fuzzy $\sigma=4\text{ bp}$ bumps suffer $\exp(-2\pi^2\cdot 16/106.09) = 0.051$ jitter attenuation—adding variance with ~5% signal! |
| **Regime C:** Multi-setting rotational ladder (`-10, 0, +10 bp` triplets) | `28.94` (`8.7°`) | **`72.40`** (**`2.50×`**) | **`63.57`** (`4.7°`, **`2.20×` SNR, `1.85×` tighter phase SE!**) | Hard argmax discards 2/3 co-existing rotational settings; continuous track integrates all 3 coherently! |

**The Key Design Law:**  
Raw linear cross-correlation of an unfiltered bigWig $x(t)$ fails whenever inter-nucleosomal background shot noise or translationally fuzzy regions ($\sigma \ge 3.5\text{ bp}$, which retain $<10\%$ of $10.3\text{ bp}$ rotational power!) dominate the track's $L^2$ energy. Conversely, hard 1-per-tile peak calling throws away `60%+` of SNR on multi-setting rotational ladders (`Regime C`).  

**Major Upgrade — Matched-Filter / Poisson-SNR-Weighted Continuous Cross-Spectral `A2` (`run_continuous_overlay`):**
1. **Local Poisson-SNR Matched-Filter Dyad Weighting $w_x(t)$:**  
   Transform the raw continuous bigWig track $x(t)$ into a soft posterior dyad-sharpness weight track $w_x(t) \ge 0$:
   - Compute local background $\hat\lambda_{\text{bg}}(t)$ over a `±75 bp` annular window (`[15, 75] bp`) and local sharp-peak rate $\hat\lambda_{\text{pk}}(t)$ via a narrow Gaussian matched filter ($\sigma_{\text{mf}} = 1.2\text{ bp}$, matched to the $10.3\text{ bp}$ Nyquist limit).
   - Form the **soft Wiener / Poisson-SNR weight**:
     $$w_x(t) = \hat\lambda_{\text{pk}}(t) \cdot \left[\frac{\max\!\big(0,\; \hat\lambda_{\text{pk}}(t) - \hat\lambda_{\text{bg}}(t) - z_0 \sqrt{\hat\lambda_{\text{bg}}(t)}\big)}{\hat\lambda_{\text{pk}}(t) + \hat\lambda_{\text{bg}}(t)}\right]^2 \cdot \mathbb{I}[\text{win}_{147}(t) = 1],$$
     with $z_0 \approx 1.5\text{–}2.0$. This single soft transfer function **automatically**: (i) zeroes flat inter-nucleosomal shot noise (matching Regime A/B peak-calling noise rejection); (ii) downweights wide fuzzy $\sigma \ge 4\text{ bp}$ humps where $\hat\lambda_{\text{pk}} \approx \hat\lambda_{\text{bg}}$; AND (iii) preserves **every** sharp multi-setting rotational peak spaced by `10 bp` (retaining the full **`2.5×` Regime C gain** without hard winner-takes-all thresholding!).
2. **Expectation-Normalized Continuous FFT Cross-Correlation & Multitaper Cross-Spectral Coherence:**  
   Let $y(t)$ be the event density track (binary or weighted count) and $\hat e(t)$ be the high-$k$ strand-oriented or FWL expected event density from §3.1. Partition each chromosome into non-overlapping `10-kb` (or adaptive $\Delta_{\text{sub}}$) macro-blocks $b$, and compute via `O(L log L)` FFT per block:
   $$R_b(\tau) = \sum_{t \in b} w_x(t)\,\big[y(t + \tau) - \hat e(t + \tau)\big], \qquad E_b(\tau) = \sum_{t \in b} w_x(t)\,\hat e(t + \tau), \qquad \tau \in [-73, +73].$$
   The pooled continuous expectation-normalized excess profile is $\hat r(\tau) - 1 = \frac{\sum_b R_b(\tau)}{\sum_b E_b(\tau)}$, feeding directly into the exact same DPSS-0 `S1(f)`, narrowband `R_nb`, `Delta_nb`, `phi_rate`, and `SHL ±3.5` docking readouts as discrete `A2`!  
   In parallel, compute the **block-averaged multitaper cross-spectral coherence** at $f \in \mathcal{F}_{\text{ON}} \cup \mathcal{F}_{\text{SB}}$:
   $$\hat\gamma^2_{xy}(f) = \frac{\left|\sum_b \tilde W_{x,b}^*(f)\,\tilde \Delta_{y,b}(f)\right|^2}{\left(\sum_b |\tilde W_{x,b}(f)|^2\right)\left(\sum_b |\tilde \Delta_{y,b}(f)|^2\right)},$$
   where $\tilde \Delta_{y,b}(f)$ is the DPSS-tapered Fourier transform of $y(t) - \hat e(t)$ in block $b$.
3. **Exact Block-Shift Null Calibration for Continuous `A2`:**  
   Inside each `5-Mb` (or adaptive $\delta_{\min}$) block, displace the weighted track $w_x(t)$ by $K_{\text{shift}} = 16$ random `10-kb` macro-block shifts $\pm[250, 500]\text{ bp}$ (identical to `analysis.py:871`), recomputing $R_b^{(k)}(\tau)$ and $E_b^{(k)}(\tau)$ by FFT in milliseconds—yielding exact calibrated $p_{\text{FWER}}$ and $p_{f_0}$ with zero discrete peak-calling dependence!
4. **Continuous `check_dyad_symmetry` for bigWigs (`analysis.py:626–704`):**  
   Currently `check_dyad_symmetry` requires discrete peak coordinates and evaluates integer shifts `(-2..+2 bp)`. Extending it to accept a continuous track $w_x(t)$ computes the FFT cross-correlation $C_{\text{WW-SS}}(\tau) = \sum_t w_x(t)\,s_{\text{WW-SS}}(t + \tau)$ over $\tau \in [-75, +75]$ in one pass—simultaneously returning the exact **sub-bp interpolated shift** $\hat\delta_{\text{shift}}$ (catching both `±1 bp` export shifts *and* `±0.5 bp` half-integer step conventions like dinucleotide vs base-center exports!) plus the continuous palindrome symmetry correlation!

---

## 4. Null-Calibration, Exchangeability & Implementation Architecture

Every Major Improvement above preserves `AGENTS.md` Standing Rules 5, 7, 8, 9, and 11 (real-genome nulls only, mandatory oracle-fail checks, Stipulation-S1 phasing plots):

| Proposed Component | Exact Real-Genome Null & Calibration Guarantee | Mandatory Oracle-Fail Check |
|---|---|---|
| **M6.1 Spatial HMM / PELT** | Circular chromosome shifts of `10-kb` blocks (preserving exact marginal distribution of $(y_t, \mathbf{S}_t)$) + twin-null (`score_twins_as_events`) replicates | Uncalibrated i.i.d. GMM on spatially autocorrelated $K=1$ Gaussian process (AR(1)) must be rejected by HMM circular-shift / cross-half $\Delta\ell$ gate |
| **M6.2 `ash` + Student-$t$ $K=1$ + Calibrated $Q$** | In-place sub-block Rademacher sign-flips for $Q$; Student-$t$ $K=1$ baseline for heavy tails | Uncorrected Wilson–Hilferty $\chi^2$ (`FPR = 0.20`) and Gaussian $K=2$ on Student-$t$ $K=1$ (`FPR = 0.21`) visibly fail while repaired tests hold `<= 0.05` |
| **M6.3 Complex Factor Analysis & $S^1$ Mixtures** | Bi-cross-validation (held-out block half) + column-wise phase randomization / Rademacher sign-flips | Unweighted SVD degrades under heteroscedastic outlier donors while precision-weighted ALS improves out-of-sample held-out $\Delta\ell$ |
| **M6.4 2-D Complex $\mathbf{T}$ & Bounded Lorenz** | Exact complex sub-block Rademacher sign-flips preserving `(Re, Im)` intra-block covariance | Symmetric $\pm 45^\circ$ phase split fails 1-D `rot_a1` (`power = 0.06`) and passes 2-D `Q_C` (`power = 1.00`); near-zero cancellation blows up legacy `top10_share` (`5.13`) while bounded $L^1$/energy stays in $[0, 1]$ |
| **M6.5 Adaptive Geometry & Circular Shifts** | Circular shifts $\ge \delta_{\min}(L_c)$ + centered studentized sub-block Rademacher flips (with coarser/buffered sub-blocks & $k_d \ge 2$) across 200-rep twin-null + homogeneous $\mu \ne 0$ oracles | Legacy hardcoded `100-kb` / `10-Mb` drops 100% of yeast chroms; legacy `p_block_het` rejects `18–40%` on twin-nulls while centered studentized `Q` holds `<= 0.05` under both $\mu = 0$ and homogeneous $\mu \ne 0$ |
| **M6.6–6.7 High-$k$/FWL & Continuous `A2`** | Exact shifted-dyad `(O_perm / E_perm)` block displacement null using identical overlap weights & FWL/high-$k$ expectation | Pure 7-mer sequence pseudo-sites pass `3/4-mer` (`R_nb = 2.28 / 60.83`) and fail `k=7`/FWL (`R_nb = 0.65`); naive raw FFT underperforms on fuzzy bigWigs while Poisson-SNR matched filter preserves both regimes |

**Recommended Phased Implementation Order (Post-`v1.1.0`):**
1. **Phase 1 (Immediate High-Impact Correctness & Tree-of-Life Unblockers):** M6.4 (2-D Complex $\mathbf{T}$, `ret_k` fix, bounded Lorenz) + M6.5 (adaptive genome scaling, `(ci, blk_idx)` keys, native Rust circular-shift compartments, studentized twin-null `p_block_het`). Zero breaking API changes; directly unblocks *S. cerevisiae*, *Paramecium*, maize, and microchromosome Tree-of-Life runs.
2. **Phase 2 (Modernized Rust `A2` Engine):** M6.6 (Rust streaming strand-oriented symmetric `k=3,5,7` + FWL expectation + exact `inverse_multiplicity` overlap) + M6.7 (Poisson-SNR-weighted continuous FFT `A2` & continuous `check_dyad_symmetry`). Retires the slow pure-Python `analysis.py` bottleneck while closing `Steer 77` natively in the core engine.
3. **Phase 3 (Next-Generation Unsupervised Regime Discovery):** M6.1 (10-kb Precision-Weighted Spatial HMM + PELT) + M6.2 (`ash` continuous shrinkage + Student-$t$ $K=1$ gate + calibrated multivariate $Q$) + M6.3 (Precision-Weighted Complex Factor Analysis & $S^1$ directional mixtures), replacing the retired `experimental.py` GMM.

---

## 5. Minor & Edge-Case Improvements (Separated Side-List)

The following concrete bugs, numerical edge cases, and schema inconsistencies were verified directly in the source code and should be fixed alongside the major upgrades above:

1. **Asymmetric Restart Count in Parametric Bootstrap LRT (`cluster.rs:1287` vs `1371, 1400`):**  
   Observed $K=2$ runs `cfg.n_init` (default `12`) random restarts, whereas every bootstrap null replicate runs `n_boot_init = cfg.n_init.min(4).max(2)` (`4` restarts). Because $\max_{1..12} \ell_2$ stochastically exceeds $\max_{1..4} \ell_2$ on a multimodal likelihood, this **anti-conservatively biases `p_boot_2vs1` downward**. Fix: use identical `n_init` for observed and bootstrap fits (or initialize both deterministically from k-means++ + quantile splits of equal count).
2. **`ret_k` Unweighted `n_ev` vs Weighted `n_tot_eff` Mismatch (`decompose.rs:795`):**  
   `(s_rem / n_rem.max(1.0)) / (abs_tot_sig / (n_ev as f64))` divides the pooled mean by raw count `n_ev` while `n_rem` sums MH weights `dom_n` (`n_tot_eff`), inflating `trimmed_5pct_retained`/`trimmed_10pct_retained` to `1.39` on a homogeneous signal when $\sum w_i = 0.72 N$. Fix: divide by `n_tot_eff`.
3. **Silent Float Truncation of `dom_n` in `SpatialHotspotWindow` (`decompose.rs:1044`):**  
   `nev_w += dom_n[di] as usize` truncates each floating-point effective weight `dom_n[di]` to `usize` before summing, silently losing fractional MH weights (e.g., `0.9` becomes `0`!) and reporting `n_events: 0` on sparse domains. Fix: track integer raw event counts `dom_n_raw: Vec<usize>` separately from `dom_n_eff: Vec<f64>`, and divide `mean_contrib` (`decompose.rs:1055`) by `dom_n_eff`.
4. **Chromosome-Key Integer Overflow / Collision Above `10 Gb` (`decompose.rs:1407, 1446–1447` and `cluster.rs:1927`):**  
   `mb_key = (ci as i64) * 1_000_000 + (p_orig / 10_000)` silently wraps `p_orig >= 10_000_000_000` (10 Gb) into chromosome `ci + 1`. Fix: key maps by `(usize, i64)` tuple directly (zero packing magic constants).
5. **Confusing `n_blocks` Schema Collision (`decompose.rs:87, 229, 1080`):**  
   `DecompositionResult.n_blocks` (`decompose.rs:229`) reports the number of `10-kb` sub-blocks `b`, whereas `ChannelDecomposition.n_blocks` (`decompose.rs:87, 1080`) reports the number of `100-kb` domains `d_cnt`. Rename the latter to `n_domains` (with `domain_bp` recorded explicitly in metadata).
6. **Silent Diagonal Fallback in Cholesky Decomposition (`cluster.rs:189–195`):**  
   When `chol_decomp_into` (`cluster.rs:158`) fails all 6 ridges up to `1e-4`, it silently replaces the covariance matrix with its absolute diagonal without logging or setting a warning flag. Fix: return `Result`/`bool` or track a `cov_regularized_count` diagnostic field.
7. **Diagonal-Only WLS Weights & Unadjusted Variance in `residualize_gc_quadratic` (`cluster.rs:1989–2050`):**  
   `residualize_gc_quadratic` fits each feature independently using `1 / cov[i][j*d + j]` (ignoring off-diagonal covariance between `rot_re`, `rot_im`, and `q_incoh_adj`) and leaves `cov` unchanged after projecting out 3 parameters (and uses full-domain `gc_dom` identically on `ya` and `yb`). Fix: use multivariate GLS residualization and account for projection variance or include `gc` directly as a fixed-effect covariate inside the HMM/factor likelihood.
8. **Hardcoded `40,000` Dyad Chunk Limit & `uint16` Allocation in `analysis.py:862–889`:**  
   `_overlay_single` splits `5-Mb` shift blocks at `40,000` dyads solely to avoid `uint16` overflow in `M_sh` (`65,535`), which also alters the effective shift-block count `B_sh` arbitrarily on ultra-dense dyad maps. Replaced cleanly by streaming `f64` expectation accumulation (§3.1).
9. **`_compare_paired_a2` Pooled-Expectation Approximation Under Permutations (`analysis.py:1021, 1045`):**  
   In `_compare_paired_a2`, permuted macroblock swaps divide both permuted arms by the *unweighted* average expectation `ep = 0.5 * (ec + en)` rather than the swapped event-weighted expectation `(n_c' e_c + n_n' e_n) / (n_c' + n_n')` (or per-block `E_c, E_n`). When `Cell` and `Naked` have very different $k$-mer context compositions or sample sizes ($N_c \gg N_n$), using `ep = 0.5*(ec + en)` introduces a slight context mismatch in the null. Fix: store per-block context sums (or weighted `E_mb`) and swap `(O_mb, E_mb)` together as a pair!
10. **Duplicated Window-Extraction & Thinning Code Across `decompose.rs` & `cluster.rs` (`decompose.rs:301–400` vs `cluster.rs:1544–1758`):**  
    `cluster.rs` duplicates the entire filtering, deduplication, Fisher–Yates greedy thinning, and 147-bp masked-GLS projector setup from `decompose.rs` (~200 LOC). Extracting a single shared `extract_matched_events` primitive in `corduroy-core` eliminates drift between `decompose` and downstream clustering/segmentation modules.
11. **`check_dyad_symmetry` Subsampling Default Without Stratification (`analysis.py:653–655`):**  
    `check_dyad_symmetry` draws a flat random sample of `max_dyads = 200_000` across all chromosomes without verifying minimum coverage per chromosome or reporting per-chromosome shift consistency (which can catch mixed-assembly or single-chromosome liftOver coordinate bugs!). Add optional per-chromosome symmetry check when `n_chroms >= 2`.
