# Core Investigation 05: Statistical Inference, Multi-Way & Phylogenetic Dependence, Studentized Max-Tests, Circular CIs & Per-Event Likelihood Models

> **Scope:** Batch 1, Category 5 of 7 — Deep audit and core mathematical redesign of `Corduroy`'s statistical inference engine (`rust/corduroy-core/src/inference.rs`, `scan.rs`, `dsp.rs`, `matching.rs`, `rust/corduroy-py/src/lib.rs`, `weft_phase/analysis.py`, `weft_phase/dsp.py`).
> **Compliance:** Read-only code & theoretical audit + purely synthetic Monte Carlo validation (`numpy 2.5.5`, `scipy 1.18.1`; zero held-out data reads, zero `rust/`/`weft_phase/`/`splits/` edits, zero CRISPR).

---

## Executive Summary

`Corduroy v1.1.0`'s A1 rotational inference engine was designed for large single-genome cohorts with hundreds of independent 10-kb genomic macroblocks or large cancer cohorts ($G \ge 50$ donors) with roughly balanced event counts. Across the next-generation non-model and Tree-of-Life workloads (`FINAL_EXPERIMENTS_LEDGER.md` §2–§5: Maize `Mu` with 20 plants and shared open-chromatin hotspots, *Paramecium* `ISWI1` with 2–3 knockdown replicates, 9–201-species comparative panels, and hypermutator/hotspot-skewed somatic cohorts), four structural weaknesses in the current inference layer produce either **severe Type-I error inflation (up to 77%–99.8% at nominal $\alpha = 0.05$)**, **major power collapse (up to 11× loss)**, **broken circular phase coverage (dropping to ~60% near low SNR)**, or **inability to fit covariate-adjusted site-choice / interaction GLMs**:

| # | Core Bottleneck (Verified Code Location) | Failure Mode Under Realistic Regimes | Proposed Core Upgrade | Verified MC Impact ($\alpha = 0.05$) |
|---|---|---|---|---|
| **1** | **Silent `< 20` Group Fallback + One-Way Clustering + No Phylogeny** (`scan.rs:243-249, 380-390`, `matching.rs:116-132`, `inference.rs:147-151, 315-354`) | (a) $G < 20$ silently drops `groups_by_c` to `10kb_macroblocks` (while keeping within-group thinning!), causing **78%–95%** false positives; (b) $G \ge 20$ ignores shared genomic hotspots across donors/plants (**77%–99.8%** FWER inflation); (c) `groups_by_c` treats sister species as independent (**55%–73%** false positives). | (a) Hard-forbid silent fallback; small-$G$ ($5 \le G < 20$) exact $2^{G-1}$ / Webb-6 Studentized $T^2$ + $F_{2, G-2}$ + explicit resolution/power warning; (b) **Two-way CGM (`group × block`) PSD covariance + finite-sample Hotelling-$t$ joint multiplier** across all 13 `ON` bins; (c) **Bivariate PGLS (`V_tree` Pagel-$\lambda$ REML) + $S_{\text{eff}}$ + clade-block check**. | Restores nominal FWER (`0.033–0.065`) across all 4 two-way regimes, small-$G$, and phylogenetic trees (`lambda = 0..0.9`). |
| **2** | **Unstudentized `max_ON |z_bar(f)|^2` & Heavy-Tailed Leverage** (`inference.rs:296-354`, `analysis.py:456-470`) | Event-weighting lets 1 hypermutator/mega-hotspot dominate variance ($B_{\text{eff}} \to 1.2$), collapsing power; maximizing raw $\|\bar{z}(f)\|^2$ lets noisy edge bins & high-variance Re/Im axis drown $f_0$. Also `snr_z_f0` (`inference.rs:312`) is uncentered and mathematically capped at $\sqrt{B_{\text{eff}}}$. | **Studentized Romano-Wolf Hotelling $\max_{f \in \text{ON}} T^2(f)$** via exact $O(B)$ algebraic covariance update + **Empirical-Bayes (DerSimonian-Laird) precision-weighted estimator** alongside event-weighted estimator (with explicit $B_{\text{eff}}$ & estimand separation). | Under 2.5× edge noise + 3:1 Re/Im anisotropy, power at $f_0$ jumps **7.1% → 79.5%** (11×) at exact FWER = `0.052`; under 85% single-cluster leverage, power jumps **67.9% → 93.2%**. |
| **3** | **Wrapped Bootstrap Phase CIs & Missing Equivalence (`TOST`) / `MDE`** (`dsp.rs:65-95`, `inference.rs:359-379`) | `circular_phase_ci_deg` wraps percentiles around `center_deg`, never returning `[-180, 180]` near zero SNR (**60%–85%** coverage at SNR $\le 1$, bogus ~225° arc width); nulls have no rigorous upper bound on rotational amplitude. | **Exact Cholesky-whitened ellipse projection onto $S^1$** (Hotelling $2$-D + minimax half-line $\bar{F}$ Fieller, returning `[-180, 180]` iff $\mathbf{0} \in \mathcal{E}$) + **Berger IUT Disk TOST** ($U_{1-\alpha}^{\text{IUT}}(\|\boldsymbol{\theta}\|)$) + debiased amplitude & `MDE_80%`. | Coverage rises from **59.8% → 95.1%–97.3%** near null (auto-returning full circle); IUT-TOST yields **2.5× higher equivalence power** (**79.1% vs 31.7%**) at exact $\alpha \le 0.05$. |
| **4** | **Discarded Per-Event Features Block Choice & Interaction GLMs** (`inference.rs:166-192`, `lib.rs:311-443`) | `aggregate_macroblocks_from_matched` immediately sums `(ev - twin)` into cluster buckets and discards per-event `(Re d_i, Im d_i)`, blocking Maize `Mu` conditional logit and *Paramecium* `ISWI1` overdispersed binomial interactions. | Expose zero-copy per-event/per-candidate `(Re z_i(f), Im z_i(f))` + stratum/group/block IDs and add a **Fit-Null-Once 63-Frequency Orthogonalized Score Scan** (with two-way CGM / cluster-sandwich variance & Schur residual information $\mathbf{I}_{\text{res}}$). | Motif-confounded Maize `Mu` choice false positives drop **100% → 4.0%** (20.4% under 1-way group) at **1.8 ms/scan**; *Paramecium* beta-binomial false positives drop **59.6% → 7.2%**. |

Section 5 separates **12 Minor & Edge-Case Improvements** (bugs, rounding, RNG synchronization, and API inconsistencies) cleanly from the four major architectural upgrades.

---

## 1. The `< 20` Silent Group Fallback Trap, Two-Way (`group × genomic_block`) Dependence & Phylogenetic Pooling

### 1.1 Exact Diagnosis of Current Code Failures

#### Failure A: The Silent `< 20` Fallback & Thinning Mismatch
In both Rust and Python, `Corduroy` silently discards user-supplied `groups_by_c` whenever fewer than 20 unique group IDs exist—checked *twice* (pre-matching and post-matching) with **no warning emitted**:
- `rust/corduroy-core/src/scan.rs:243-249`:
  ```rust
  let mut use_groups = false;
  if groups_by_c.is_some() {
      let uniq: BTreeSet<i32> = sub_grp.values().flat_map(|v| v.iter().copied()).collect();
      if uniq.len() >= 20 { use_groups = true; }
  }
  ```
- `rust/corduroy-core/src/scan.rs:380-390` (and `weft_phase/analysis.py:279-280, 329-333`): if `surv_uniq.len() < 20` post-matching, `use_groups` is silently flipped to `false`, `cluster_unit` becomes `"10kb_macroblocks"`, and `A1ScanResult.warning` (`scan.rs:490`) remains `None`.
- **Compounding thinning bug (`rust/corduroy-core/src/matching.rs:116-132`, `weft_phase/analysis.py:82-98`):** `filter_and_thin_chroms` runs *before* `run_single_a1_core` and performs **within-group thinning** whenever `groups_by_c.is_some()`, regardless of the number of groups. Thus, if a study passes $G = 12$ plants or $G = 8$ species:
  1. Up to $G$ events at the *identical* genomic coordinate survive thinning (one per group);
  2. `scan.rs:246` then silently discards `groups_by_c` and shatters the $G$ correlated biological replicates into $B \gg G$ `10kb_macroblocks`;
  3. Any group-level random effect (library batch, donor mutational profile, tissue depth, lineage-wide chromatin shift) is treated as $B$ independent observations rather than $G$ replicates.

#### Failure B: One-Way Group Clustering When $G \ge 20$ Ignores Shared Genomic Hotspots
Conversely, when $G \ge 20$ (e.g., Maize `Mu` `GSE279993` with $G = 20$ plants, or PCAWG cohorts with $G \ge 50$ donors), `aggregate_macroblocks_from_matched` (`inference.rs:147-151`) maps every event strictly to `mb_id = gs[st + local_i]` (the group ID), ignoring `gen_mb = (ci as i64) * 1_000_000 + (p / 10_000)`. Although `gmb_acc` is simultaneously accumulated for `rank12` (`inference.rs:192-202`), it is used **only** for `compare_paired_a1` cell-vs-naked swaps—never for single-arm variance estimation or wild-bootstrap inference in `summarize_channel` (`inference.rs:315-354`).

Because `filter_and_thin_chroms` thins within each group independently (`matching.rs:119-128`), all $G$ plants/donors can contribute events inside the **exact same 10-kb open-chromatin hotspots**. Their flanking DNA projections $Z_{g,b}(f)$ share identical or strongly positively correlated local sequence and chromatin contexts across $g \neq g'$. Independent group-level Rademacher signs $s_g \in \{-1, +1\}$ assume $\operatorname{Cov}(Z_{g\cdot}, Z_{g'\cdot}) = \mathbf{0}$, severely underestimating variance and exploding FWER under shared hotspots.

#### Failure C: Phylogenetic Non-Independence Across Species
Passing `species_id` as `groups_by_c` in a multi-genome Tree-of-Life pool (e.g., 9 *Paramecium* species, 201 introner species, 210 Lepidoptera) assumes $\operatorname{Cov}(\bar{z}_i, \bar{z}_j) = \mathbf{0}$ for $i \neq j$. As flagged in `FINAL_EXPERIMENTS_LEDGER.md` §4, closely related sister species share ancestral insertion histories, orthologous chromatin domains, and genomic sequence composition along a phylogenetic tree $\mathbf{V}_{\text{tree}}$, inflating nominal $S$ far above the effective phylogenetic sample size $S_{\text{eff}}$.

---

### 1.2 Mathematical Formulations & Proposed Architecture

#### 1.2(a) Small-$G$ ($5 \le G < 20$) Explicit Inference Without Silent Fallback
**Hard Rule:** If `groups_by_c` is explicitly provided by the caller, **NEVER** silently fall back to `10kb_macroblocks`. Instead, branch transparently on the surviving group count $G$:
1. **$G < 5$:** Refuse group-level inference (`warning = "Insufficient independent groups (G < 5) for valid group-clustered inference; reporting descriptive point estimates only unless caller explicitly sets allow_within_group_block_inference=True."`). Note the exact Rademacher cardinality floor for sign-invariant complex norms $\|\sum_{g=1}^G s_g Z_g\|$: because global negation $\mathbf{s} \mapsto -\mathbf{s}$ leaves the norm invariant, there are exactly $2^{G-1}$ unique equivalence classes of sign vectors:
   - $G = 5 \implies 2^4 = 16 \implies p_{\min}^{\text{Rad}} = 1/16 = 0.0625 > 0.05$ (**mathematically impossible** to reject at $\alpha = 0.05$ via Rademacher flips alone!).
   - $G = 6 \implies 2^5 = 32 \implies p_{\min}^{\text{Rad}} = 1/32 = 0.03125$; $G = 7 \implies p_{\min}^{\text{Rad}} = 0.0156$; $G = 12 \implies 2^{11} = 2048$.
2. **$5 \le G \le 12$:**
   - Emit an explicit `small_group_warning` reporting $G$, $B_{\text{eff}}$, exact Rademacher $p$-floor $2^{-(G-1)}$, and $F_{2, G-2}$ power penalty.
   - For $6 \le G \le 12$, replace Monte Carlo Rademacher sampling with **exact deterministic enumeration** over all $2^{G-1}$ distinct sign patterns (fixing $s_1 \equiv +1$, Phipson-Smyth 2010), avoiding MC variance and duplicate sign draws at negligible cost ($\le 2{,}048$ evaluations).
   - Provide **Webb's 6-point symmetric wild distribution** (Webb 2023, *CJE*):
     $$w_g \sim \text{Uniform}\Bigl\{-\sqrt{\tfrac{3}{2}},\; -1,\; -\sqrt{\tfrac{1}{2}},\; +\sqrt{\tfrac{1}{2}},\; +1,\; +\sqrt{\tfrac{3}{2}}\Bigr\}$$
     which satisfies $\mathbb{E}[w] = 0$, $\mathbb{E}[w^2] = 1$, $\mathbb{E}[w^3] = 0$ and expands the support from $2^{G-1}$ to $6^G / 2$ ($6^5 / 2 = 3{,}888$ at $G = 5$), paired with **Studentized Hotelling $T^2$** and parametric finite-sample $F_{2, G-2}$ reference p-values (see §2 for exact Studentized $T^2$).
3. **$G \ge 13$:** Run full two-way (`group × genomic_block`) inference by default whenever genomic coordinates are present (see §1.2(b)).

#### 1.2(b) Exact Two-Way (`group × genomic_block`) Cluster-Robust Hotelling $T^2$ & Joint-Frequency Multiplier
Retain the sparse two-way cell accumulator `cell_acc: BTreeMap<(i32, i64), (f64, Vec<Complex64>)>` indexed by `(group_id, gen_mb)` (note: `gen_mb` should be `(chrom_idx, pos / block_bp)` to eliminate the `1_000_000` stride hazard in §5.2). Let $g \in \{1, \dots, G\}$ index groups, $b \in \{1, \dots, B\}$ index genomic macroblocks, and $\mathcal{C} = \{(g, b) : n_{gb} > 0\}$ be the active cells with cell-level weighted residual vectors across the $F = N_{\text{ON}} = 13$ frequencies stacked as $\mathbf{e}_{gb} \in \mathbb{R}^{2F}$:
$$\mathbf{e}_{gb} = \tilde{w}_{gb} \bigl(\bar{\mathbf{d}}_{gb} - \hat{\boldsymbol{\theta}}\bigr) \in \mathbb{R}^{2F}, \qquad \mathbf{e}_{g\cdot} = \sum_{b:(g,b)\in\mathcal{C}} \mathbf{e}_{gb}, \qquad \mathbf{e}_{\cdot b} = \sum_{g:(g,b)\in\mathcal{C}} \mathbf{e}_{gb}$$
The **Cameron-Gelbach-Miller (2011) two-way cluster-robust $2F \times 2F$ covariance estimator** is:
$$\widehat{\mathbf{\Sigma}}_{\text{CGM}} = \frac{G}{G-1} \sum_{g=1}^G \mathbf{e}_{g\cdot}\mathbf{e}_{g\cdot}^\top + \frac{B}{B-1} \sum_{b=1}^B \mathbf{e}_{\cdot b}\mathbf{e}_{\cdot b}^\top - \frac{|\mathcal{C}|}{|\mathcal{C}|-1} \sum_{(g,b)\in\mathcal{C}} \mathbf{e}_{gb}\mathbf{e}_{gb}^\top$$
Because subtracting the cell-intersection term can yield non-PSD eigenvalues in finite samples (especially when $2F = 26 \ge \min(G, B)$), apply **CGM spectral projection** via symmetric eigendecomposition $\widehat{\mathbf{\Sigma}}_{\text{CGM}} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$:
$$\widehat{\mathbf{\Sigma}}_{\text{2way}} = \mathbf{Q} \operatorname{diag}\!\bigl(\max(\lambda_k,\, \epsilon_{\text{floor}})\bigr) \mathbf{Q}^\top, \qquad \epsilon_{\text{floor}} = \tfrac{1}{4}\min_j (\widehat{\mathbf{\Sigma}}_{G\cap B})_{jj}$$
(where the $\tfrac{1}{4}$ cell-variance floor prevents near-zero variance deflation under pure cell noise; if $\min(G, B) < 2F$, evaluate per-frequency $2 \times 2$ blocks directly and construct the full $2F \times 2F$ correlation matrix with Ledoit-Wolf shrinkage toward $\widehat{\mathbf{\Sigma}}_G + \widehat{\mathbf{\Sigma}}_B$).

**Critical Two-Way Wild-Bootstrap Subtlety (Verified Mathematically & in MC):**
- Naive **product** wild weights $s_{gb}^* = s_g s_b$ *fail* because $\mathbb{E}[s_g s_{g'} s_b s_{b'}] = \mathbb{I}(g=g', b=b')$, annihilating both marginal covariances and leaving only $\widehat{\mathbf{\Sigma}}_{G\cap B}$!
- Naive **unscaled additive** wild weights $s_{gb}^* = s_g + s_b$ yield conditional covariance $\widehat{\mathbf{\Sigma}}_G + \widehat{\mathbf{\Sigma}}_B$ (double-counting $\widehat{\mathbf{\Sigma}}_{G\cap B}$), which is strictly conservative (`0.004` rejection under pure cell noise in Table 1B).
- Naive **$\max(p_G, p_B)$** of one-way Studentized tests *fails* (`0.151` rejection in Table 1B) when *both* $\sigma_g > 0$ and $\sigma_b > 0$ because neither one-way SE captures $\sigma_g^2 + \sigma_b^2$!
- **Recommended Solution — Two-Way CGM Finite-Sample Hotelling-$t$ Multiplier:**
  1. Compute observed Studentized Hotelling $T_{\text{2way}}^2(f) = \hat{\boldsymbol{\theta}}(f)^\top [\widehat{\mathbf{\Sigma}}_{\text{2way}}^{(ff)}]^{-1} \hat{\boldsymbol{\theta}}(f)$ for each $f \in \text{ON}$ (using the $2\times 2$ diagonal block $\widehat{\mathbf{\Sigma}}_{\text{2way}}^{(ff)}$), and $T_{\max,\text{ON}}^2 = \max_{f \in \text{ON}} T_{\text{2way}}^2(f)$.
  2. Draw $R$ joint null vectors $\mathbf{W}^{(r)} = \mathbf{L}_{\text{2way}} \mathbf{g}^{(r)} \cdot \sqrt{\nu_{\min} / \chi^2_{\nu_{\min} - 1}}$ where $\mathbf{g}^{(r)} \sim \mathcal{N}(\mathbf{0}, \mathbf{I}_{2F})$, $\mathbf{L}_{\text{2way}}\mathbf{L}_{\text{2way}}^\top = \widehat{\mathbf{\Sigma}}_{\text{2way}}$, and $\nu_{\min} = \min(G, B) - 1$ (or effective $\min(G_{\text{eff}}, B_{\text{eff}}) - 1$).
  3. Notice why the $\sqrt{\nu_{\min} / \chi^2_{\nu_{\min}-1}}$ radial scaling is exact: for each individual frequency $f$, the marginal quadratic form $(\mathbf{W}^{(r)}_f)^\top [\widehat{\mathbf{\Sigma}}_{\text{2way}}^{(ff)}]^{-1} \mathbf{W}^{(r)}_f \sim \frac{\chi^2_2}{\chi^2_{\nu_{\min}-1}/\nu_{\min}} = \frac{2\nu_{\min}}{\nu_{\min}-1} F_{2, \nu_{\min}-1}$ — matching the **exact finite-sample Hotelling $T^2$ marginal distribution** while preserving the exact cross-frequency covariance across all 13 `ON` bins!

#### 1.2(c) Phylogenetic Covariance (`V_tree`) Bivariate PGLS & Clade-Block Inference
For multi-genome Tree-of-Life pooling across $S$ species, compute within-species complex means $\mathbf{y}_s = (\operatorname{Re}\bar{z}_s(f_0), \operatorname{Im}\bar{z}_s(f_0))^\top \in \mathbb{R}^2$ and within-species cluster-robust covariances $\widehat{\mathbf{D}}_s \in \mathbb{R}^{2\times 2}$ *first* (identical orientation & template per `FINAL_EXPERIMENTS_LEDGER.md` §4). Given a normalized phylogenetic variance-covariance matrix $\mathbf{V}_{\text{tree}} \in \mathbb{R}^{S\times S}$ derived from an ultrametric or patristic species tree ($\operatorname{diag}(\mathbf{V}_{\text{tree}}) = \mathbf{1}$), fit the **bivariate Pagel-$\lambda$ phylogenetic mixed-effects model**:
$$\mathbf{Y} \in \mathbb{R}^{S\times 2}, \qquad \operatorname{vec}(\mathbf{Y}) \sim \mathcal{N}\!\left(\mathbf{1}_S \otimes \boldsymbol{\mu},\; \boldsymbol{\Omega}(\lambda, \tau^2) \otimes \mathbf{\Sigma}_0 + \operatorname{blkdiag}(\widehat{\mathbf{D}}_1, \dots, \widehat{\mathbf{D}}_S)\right)$$
where $\mathbf{V}(\lambda) = \lambda \mathbf{V}_{\text{tree}} + (1 - \lambda)\mathbf{I}_S$ ($\lambda \in [0, 1]$, or Ornstein-Uhlenbeck $V_{ij}(\alpha) = \exp(-\alpha d_{ij})$). Under common within-species scalar variance $d_s = \frac{1}{2}\operatorname{tr}(\widehat{\mathbf{D}}_s)$ (or full $2S \times 2S$ Kronecker + block-diagonal REML):
1. **Profile REML Estimation** of $(\hat{\lambda}, \hat{\tau}^2)$ minimizes:
   $$\ell_{\text{REML}}(\lambda, \tau^2) = \log|\boldsymbol{\Omega}| + \log(\mathbf{1}^\top \boldsymbol{\Omega}^{-1}\mathbf{1}) + \frac{S - 1}{2}\log\!\left|\frac{\mathbf{E}^\top \boldsymbol{\Omega}^{-1}\mathbf{E}}{S - 1}\right|$$
   yielding the **Phylogenetic GLS estimator** $\hat{\boldsymbol{\mu}}_{\text{PGLS}} = (\mathbf{1}^\top \widehat{\boldsymbol{\Omega}}^{-1}\mathbf{1})^{-1} \mathbf{1}^\top \widehat{\boldsymbol{\Omega}}^{-1}\mathbf{Y}$ and covariance $\widehat{\operatorname{Cov}}(\hat{\boldsymbol{\mu}}_{\text{PGLS}}) = \widehat{\mathbf{\Sigma}}_0 / (\mathbf{1}^\top \widehat{\boldsymbol{\Omega}}^{-1}\mathbf{1})$.
2. **Effective Phylogenetic Sample Size ($S_{\text{eff}}$):** Let $\widehat{\mathbf{R}}$ be the correlation matrix of $\widehat{\boldsymbol{\Omega}}$. Define:
   $$S_{\text{eff}} = \mathbf{1}^\top \widehat{\mathbf{R}}^{-1} \mathbf{1}$$
   When $\lambda = 0$ and species are independent, $S_{\text{eff}} = S$; when $S = 210$ Lepidoptera share one basal origin with $V_{ij} = 0.95$, $S_{\text{eff}} \approx 1.05$ — immediately exposing pseudo-replicated clades!
3. **Conservative Degrees of Freedom & Mandatory Basal-Clade Check:** Because estimating $\hat{\lambda}$ from finite $S$ carries downward bias near $\lambda \in (0.3, 0.7)$ (as confirmed in Table 2 below), calibrate $T^2_{\text{PGLS}}$ against $F_{2, \max(S_{\text{eff}}^{\text{lower}}, 4) - 2}$ using the profile-likelihood 95% upper bound on $\lambda$ (equivalently lower bound on $S_{\text{eff}}$), **and** always report a non-parametric **basal clade-block** Hotelling $F_{2, C-2}$ / sign-flip test + leave-one-clade-out sensitivity. *(Cholesky phylogenetic whitening $\tilde{\mathbf{Y}} = \mathbf{L}_{\Omega}^{-1}\mathbf{Y}$ also enables wild sign-flip inference on whitened contrasts $\tilde{\mathbf{y}}_s$, valid under $\boldsymbol{\mu} = \mathbf{0}$ and known $\boldsymbol{\Omega}$, while flagging sensitivity to $\hat{\lambda}$.)*

---

### 1.3 Synthetic Monte Carlo Verification (Tables 1A, 1B, 1C & 2)

All benchmarks below were executed read-only on pure synthetic draws (`mc_core05.py`, `mc_core05_part2.py`, nominal $\alpha = 0.05$).

**Table 1A — `< 20` Silent Group Fallback Trap ($B_{\text{gen}} = 100$ blocks, $n_{\text{cell}} = 5$ events/cell, $1{,}000$ MC reps, $H_0: \boldsymbol{\mu} = \mathbf{0}$):**

| $G$ Groups | Group SD $\tau_g$ | Current Corduroy (`10kb` Fallback) | Group $F_{2, G-2}$ | Group Rademacher-$T^2$ | Group Webb-6-$T^2$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.00 | 0.053 | 0.040 | 0.036 | 0.045 |
| 8 | 0.15 | **0.776** | 0.054 | 0.049 | 0.052 |
| 8 | 0.35 | **0.954** | 0.049 | 0.045 | 0.051 |
| 12 | 0.15 | **0.790** | 0.056 | 0.057 | 0.063 |
| 12 | 0.35 | **0.937** | 0.040 | 0.043 | 0.042 |
| 15 | 0.15 | **0.776** | 0.052 | 0.050 | 0.053 |
| 15 | 0.35 | **0.943** | 0.048 | 0.052 | 0.051 |

**Table 1B & 1C — Two-Way Dependence ($G = 25$ groups $\times B = 60$ shared genomic blocks, unbalanced Poisson cell counts, $H_0: \boldsymbol{\mu} = \mathbf{0}$):**

| Dependence Regime $(\sigma_g, \sigma_b)$ | Single-$f_0$: Grp-Only (Current) | Single-$f_0$: Blk-Only | Single-$f_0$: $\max(p_G, p_B)$ | Single-$f_0$: CGM-$F$ | Single-$f_0$: AddWild-$T^2$ | **13-Freq FWER: Grp-Only (Current)** | **13-Freq FWER: CGM-Gauss-Mult** | **13-Freq FWER: CGM-Hotelling-$t$-Mult** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pure cell noise $(0, 0)$ | 0.059 | 0.054 | 0.034 | 0.071 | 0.004 | 0.060 | 0.105 | **0.050** |
| Group-dom $(0.35, 0.0)$ | 0.049 | **0.796** | 0.055 | 0.055 | 0.047 | 0.043 | 0.152 | **0.065** |
| Hotspot-dom $(0.0, 0.50)$ | **0.767** | 0.055 | 0.054 | 0.047 | 0.035 | **0.998** | 0.092 | **0.033** |
| Both active $(0.30, 0.45)$ | **0.207** | **0.217** | **0.151** | 0.036 | 0.032 | **0.393** | 0.110 | **0.037** |

**Table 2 — Phylogenetic Dependence ($S = 40$ species = 4 clades $\times$ 10 sister species, within-clade $V_{ij} = 0.85/0.95$, $1{,}000$ MC reps, $H_0$):**

| True Pagel $\lambda$ | True $S_{\text{eff}}$ | Mean $\hat{S}_{\text{eff}}$ | Naive Species-ID (`groups_by_c`) | PGLS-Oracle | PGLS-REML ($df_{\text{eff}}$) | Basal Clade-$F$ ($C = 4$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 40.0 | 35.0 | 0.034 | 0.032 | 0.026 | 0.043 |
| 0.5 | 8.9 | 11.0 | **0.553** | 0.042 | 0.073* | 0.044 |
| 0.9 | 5.5 | 6.0 | **0.732** | 0.068 | 0.035 | 0.058 |

*\*Note: The mild 0.073 at $\lambda = 0.5$ reflects finite-sample downward REML bias in $\hat{\lambda}$ ($\hat{S}_{\text{eff}} = 11.0$ vs true $8.9$), motivating the conservative upper-profile-CI $\lambda$ / Kenward-Roger DOF safeguard and mandatory basal clade-$F$ check.*

---

## 2. Studentized Romano-Wolf Hotelling `max_ON T^2(f)` & Heavy-Tailed Cluster Leverage

### 2.1 Exact Diagnosis of Current Code Failures

In `rust/corduroy-core/src/inference.rs:296-354` (and `weft_phase/analysis.py:456-470`):
1. **Unweighted Event Pooling (`z_bar = z_sum / n_f`):** Every event carries weight $1/N$, so cluster $b$ has weight $\tilde{w}_b = n_b / N$. Under cluster heterogeneity $\tau^2 > 0$, $\operatorname{Var}(Z_b) = n_b \sigma^2 + n_b^2 \tau^2$. If 1 hypermutator tumour or 1 mega-hotspot tile contributes $n_1 = 28{,}000$ events while 49 other clusters contribute $100$ events each ($85.1\%$ in cluster 1), cluster 1 drives $> 99\%$ of $\operatorname{Var}(\bar{z})$ and collapses the Kish effective cluster count $B_{\text{eff}} = (\sum \tilde{w}_b)^2 / \sum \tilde{w}_b^2 \to 1.38$.
2. **Unstudentized `max_{f in ON} |z_bar(f)|^2` (`inference.rs:300-308, 342-352`):**
   - `build_masked_gls_matrix` (`dsp.rs:193-270`) masks $|t| \le M$ and projects out quadratic trends $[1, u, u^2]$ (even for $1, u^2$; odd for $u$), giving frequency-dependent projector norms AND unequal Re (cosine/even) vs Im (sine/odd) sensitivities. Real genomic backgrounds further induce colored $1/f^\alpha$ spectral variance and palindrome/symmetry-driven Re/Im covariance anisotropy ($\Sigma_{\text{Re,Re}}(f) \neq \Sigma_{\text{Im,Im}}(f)$, $\Sigma_{\text{Re,Im}}(f) \neq 0$).
   - Maximizing raw $|\bar{z}(f)|^2$ across the 13 `ON` bins lets the noisiest frequency bin and noisier quadrature axis inflate the FWER null threshold, crushing power at quieter bins (like $f_0 = 1/10.3$) and biasing $\hat{P}^*$ toward noisy edge bins.
3. **Uncentered Isotropic `snr_z_f0` Cap (`inference.rs:312`, `analysis.py:464`):**
   `var_mb` sums `row[f0_i].norm_sqr()` *without* subtracting `z_bar[f0_i] * mb_n[bi]`. Even under zero noise ($\bar{d}_b \equiv \mu \neq 0$, true $\text{SNR} = \infty$), $\text{var\_mb} = |\mu|^2 \sum n_b^2 / N^2 = |\mu|^2 / B_{\text{eff}}$, mathematically **capping `snr_z_f0` at $\sqrt{B_{\text{eff}}}$**! (Confirmed in Exp 3C: with 1 cluster = 92% of events, $B_{\text{eff}} = 1.18$, true centered `snr_z_f0 = 53.36`, current `inference.rs:312` reports `1.086`!)

### 2.2 Mathematical Formulations

#### 2.2(a) Studentized Wild-Rademacher / Webb-6 Hotelling $\max_{f \in \text{ON}} T^2(f)$ in Exact $O(B)$ Time
For any cluster weights $w_b > 0$ ($\tilde{w}_b = w_b / \sum_{b'} w_{b'}$, $W_2 = \sum_b \tilde{w}_b^2$) and cluster mean vectors $\bar{\mathbf{d}}_b(f) = (\operatorname{Re} Z_b(f)/n_b, \operatorname{Im} Z_b(f)/n_b)^\top \in \mathbb{R}^2$, set $\mathbf{u}_b(f) = \tilde{w}_b \bar{\mathbf{d}}_b(f)$ so $\hat{\boldsymbol{\theta}}(f) = \sum_{b=1}^B \mathbf{u}_b(f)$. The CR1 cluster-robust $2 \times 2$ covariance is:
$$\widehat{\mathbf{\Sigma}}(f) = \frac{B}{B-1} \sum_{b=1}^B \bigl(\mathbf{u}_b(f) - \tilde{w}_b \hat{\boldsymbol{\theta}}(f)\bigr)\bigl(\mathbf{u}_b(f) - \tilde{w}_b \hat{\boldsymbol{\theta}}(f)\bigr)^\top$$
with Studentized Hotelling statistic $T^2(f) = \hat{\boldsymbol{\theta}}(f)^\top \widehat{\mathbf{\Sigma}}(f)^{-1} \hat{\boldsymbol{\theta}}(f)$ (falling back to Moore-Penrose 1-df $t^2$ automatically if $\lambda_{\min}(\widehat{\mathbf{\Sigma}}) / \lambda_{\max}(\widehat{\mathbf{\Sigma}}) < 10^{-10}$, e.g. reflection-invariant unoriented landmarks where $\operatorname{Im} \equiv 0$).

**Exact $O(B)$ Algebraic Shortcut for Rademacher Studentization:**
Under each Rademacher sign draw $\mathbf{s}^{(r)} \in \{-1, +1\}^B$, define $\mathbf{a}^{(r)}(f) = \sum_b s_{r,b} \mathbf{u}_b(f)$ and $\mathbf{c}^{(r)}(f) = \sum_b s_{r,b} \tilde{w}_b \mathbf{u}_b(f)$. Because $s_{r,b}^2 \equiv 1$, the exact sign-flipped centered covariance satisfies:
$$\widehat{\mathbf{\Sigma}}^{(r)}(f) = \frac{B}{B-1}\Bigl(\mathbf{S}_0(f) - \mathbf{c}^{(r)}(f)\mathbf{a}^{(r)}(f)^\top - \mathbf{a}^{(r)}(f)\mathbf{c}^{(r)}(f)^\top + W_2\,\mathbf{a}^{(r)}(f)\mathbf{a}^{(r)}(f)^\top\Bigr)$$
where $\mathbf{S}_0(f) = \sum_{b=1}^B \mathbf{u}_b(f)\mathbf{u}_b(f)^\top$ and $W_2 = \sum_b \tilde{w}_b^2$ are **precomputed once**! (For Webb-6 where $s_{r,b}^2 \in \{0.5, 1, 1.5\}$, accumulate $\mathbf{S}_0^{(r)}(f) = \sum_b s_{r,b}^2 \mathbf{u}_b(f)\mathbf{u}_b(f)^\top$ in the same loop—still strictly $O(B)$ with $O(1)$ closed-form $2\times 2$ inversion per frequency!)

**Romano-Wolf (2005) Stepdown Across Frequencies & Channels:**
Using the *same* $R$ synchronized sign draws across all $f \in \text{ON}$ (and across `{WW-SS, rank12}` channels—fixing Minor #10!), sort observed statistics $T^2_{(1)} \ge T^2_{(2)} \ge \dots \ge T^2_{(M)}$. At step $k$, compute the stepdown max over the remaining index set $\mathcal{M}_k = \{(k), \dots, (M)\}$:
$$p_{\text{RW},(k)} = \max\!\left(p_{\text{RW},(k-1)},\; \frac{1 + \sum_{r=1}^R \mathbb{I}\!\left(\max_{m \in \mathcal{M}_k} T^{2,(r)}_m \ge T^2_{(k)}\right)}{R + 1}\right)$$
This preserves strong FWER control for the global `ON` gate ($p_{\text{RW},(1)} \equiv p_{\text{FWER}}$) while strictly increasing power to resolve secondary peaks, multi-channel hits, or multi-arm contrasts.

*Note on Narrowband Specificity ($R_{\text{nb}}$):* Retain physical-scale $R_{\text{nb}} = \max_{\text{ON}} S_1(f) / \max_{\text{SB}} S_1(f)$ (using the **debiased** power $\widehat{S}_1^{\text{deb}}(f) = \max(0, \|\hat{\boldsymbol{\theta}}(f)\|^2 - \operatorname{tr}\widehat{\mathbf{\Sigma}}(f))$ as a diagnostic companion) alongside a Studentized specificity ratio $R_{\text{nb}}^{T^2} = \max_{\text{ON}} T^2(f) / \max_{\text{SB}} T^2(f)$. Using Studentized $T^2$ for `p_FWER` while retaining amplitude-scale $R_{\text{nb}}$ prevents a tiny-variance sideband artifact from artificially inflating $R_{\text{nb}}^{T^2}$ in small $B$.

#### 2.2(b) Empirical-Bayes Precision-Weighted Estimator & Explicit Estimand Separation
To prevent a single hypermutator donor or mega-hotspot tile from hijacking variance, estimate the within-cluster per-event variance $\hat{\sigma}_{\text{ev}}^2(f_0)$ directly from within-cluster event residuals (available inside `aggregate_macroblocks_from_matched` before summing!), and fit the **2-D DerSimonian-Laird (1986) between-cluster heterogeneity variance $\hat{\tau}^2$**:
$$v_b = \frac{\hat{\sigma}_{\text{ev}}^2}{n_b}, \qquad w_b^{(0)} = \frac{1}{v_b}, \qquad Q = \sum_{b=1}^B w_b^{(0)} \|\bar{\mathbf{d}}_b - \hat{\boldsymbol{\theta}}^{(0)}\|^2, \qquad \hat{\tau}^2 = \max\!\left(0,\; \frac{Q - 2(B - 1)}{2\bigl(\sum w_b^{(0)} - \sum (w_b^{(0)})^2 / \sum w_b^{(0)}\bigr)}\right)$$
The resulting **Empirical-Bayes inverse-variance weights**:
$$w_b^{\text{EB}} = \frac{1}{\hat{\sigma}_{\text{ev}}^2 / n_b + \hat{\tau}^2} \;\propto\; \frac{n_b}{1 + (n_b - 1)\hat{\rho}_c}$$
smoothly interpolate between exact event-weighting ($w_b \propto n_b$) when $\hat{\tau}^2 = 0$ and equal-cluster weighting ($w_b \to 1/\hat{\tau}^2$) when cluster heterogeneity dominates ($n_b \hat{\tau}^2 \gg \hat{\sigma}_{\text{ev}}^2$).
- **Non-Negotiable Estimand Separation (`FINAL_EXPERIMENTS_LEDGER.md` §4):** When true rotational amplitude correlates with cluster size $n_b$ (e.g., hypermutator tumours carrying a different mutational signature, or high-density open chromatin having stronger phasing), event-weighted $\boldsymbol{\theta}_{\text{ev}}$ and cluster/EB-weighted $\boldsymbol{\theta}_{\text{EB}}$ target **distinct biological estimands**. `Corduroy` should report **both** (designating one primary per study design), alongside Kish $B_{\text{eff}}$, top-1/top-5 leverage shares, and a size-effect correlation diagnostic $\operatorname{Corr}(\log n_b, \hat{c}_{\text{rot},b})$.
- **Calibration Safeguard:** Because $\hat{\tau}^2$ is estimated from the data, plug-in weights $w_b^{\text{EB}}$ must be frozen via leave-one-cluster-out or split-half / twin-only variance estimation (or recomputed inside each bootstrap replicate) to prevent post-selection variance leakage; under $H_0$ with symmetric residuals, recomputing $Q$ inside sign flips preserves exact null validity because $\hat{\tau}^2$ is an even function of centered residuals when $B$ is moderate (and in Table 3A holds `0.057` directly).

### 2.3 Synthetic Monte Carlo Verification (Tables 3A & 3B)

**Table 3A — Heavy-Tailed Cluster Leverage ($B = 50$, 1 hypermutator = 85.1% of events [$n_1 = 28{,}000$, $n_{2..50} = 100$], $\sigma_{\text{ev}} = 1.0$, $\tau_{\text{cl}} = 0.08$, $1{,}000$ MC reps):**

| True Amplitude $\mu$ | Event-Unstud (Current) | Event-Stud (Webb-6) | **EB-Precision-Stud (Webb-6)** | Equal-Cluster-Stud (Webb-6) |
|---:|---:|---:|---:|---:|
| 0.000 ($H_0$) | 0.048 | 0.057 | **0.057** | 0.049 |
| 0.045 ($H_1$) | 0.389 | 0.396 | **0.573** (+18.4 pp) | 0.565 |
| 0.070 ($H_1$) | 0.679 | 0.700 | **0.932** (+25.3 pp) | 0.926 |

**Table 3B — 13-Frequency FWER & Power Under 2.5× Edge-Bin Noise + 3:1 Re/Im Anisotropy ($B = 60$, $800$ MC reps, correlated DPSS-like `ON` bins):**

| Scenario | Current Unstudentized $\max_{\text{ON}} \|\bar{z}(f)\|^2$ | **Studentized $\max_{\text{ON}} T^2(f)$** | Power Gain |
|---|---:|---:|---:|
| $H_0$ (Global Null) | 0.052 | **0.052** | Exact FWER |
| $H_1$ at $f_0$ along Im (quiet axis) | 0.071 | **0.795** | **11.2×** |
| $H_1$ at $f_0$ along Re (noisy axis) | 0.115 | **0.269** | **2.3×** |
| $H_1$ at $f_0$ isotropic $45^\circ$ | 0.098 | **0.554** | **5.7×** |

---

## 3. Exact Fieller / Hotelling Circular Phase CIs & Formal Equivalence (`TOST`) Bounds

### 3.1 Exact Diagnosis of `circular_phase_ci_deg` Failures

In `rust/corduroy-core/src/dsp.rs:65-95` (and `weft_phase/dsp.py:59-74`), `circular_phase_ci_deg` computes bootstrap angles `boot_degs` around `center_deg`, wraps each difference into $(-180^\circ, +180^\circ]$, and returns the `[2.5, 97.5]` linear percentiles. This suffers three fatal defects:
1. **Never returns full circle `[-180, +180]` near zero SNR:** Under a pure isotropic null ($\boldsymbol{\theta} = \mathbf{0}$), uniform draws on $[-180^\circ, +180^\circ]$ yield percentiles $[-171^\circ, +171^\circ]$ (`width = 342°`, `se = 103.9°`), and under anisotropic covariance (`4:1, rho = 0.6`, Table 4A), bootstrap draws concentrate along the major axis of $\widehat{\mathbf{\Sigma}}$, collapsing coverage to **59.8%–62.7%** with a misleading **221°–228°** arc!
2. **Finite-sample under-coverage even at high SNR:** At $B = 15$ and $\text{SNR} = 8.0$, percentile bootstrap ignores Student-$t$/Hotelling-$F$ degrees of freedom, dropping coverage to **90.7%** (Table 4A).
3. **Zero-sum bootstrap angle artifact (`inference.rs:374`):** If a bootstrap draw has `zs == 0 + 0i`, `Complex64::arg()` returns `0.0°` (`OUT`), injecting a spurious angle instead of handling degeneracy.

### 3.2 Closed-Form Cholesky-Whitened Ellipse Projection onto $S^1$

Let $\hat{\boldsymbol{\theta}} \in \mathbb{R}^2$ have positive-definite $2\times 2$ cluster-robust covariance $\widehat{\mathbf{\Sigma}} = \mathbf{L}\mathbf{L}^\top$ (lower-triangular Cholesky with $L_{11}, L_{22} > 0$, hence orientation-preserving $\det \mathbf{L} > 0$) and degrees of freedom $\nu$ (e.g., $\nu = B - 1$, or $\nu_{\text{eff}}$ for unequal weights / two-way clustering). For any critical radius squared $c_\alpha^2$:
1. Compute whitened vector $\tilde{\boldsymbol{\theta}} = \mathbf{L}^{-1}\hat{\boldsymbol{\theta}}$ and squared Mahalanobis norm $T^2 = \|\tilde{\boldsymbol{\theta}}\|^2 = \hat{\boldsymbol{\theta}}^\top \widehat{\mathbf{\Sigma}}^{-1} \hat{\boldsymbol{\theta}}$.
2. **Exact Identifiability Gate ($\mathbf{0} \in \mathcal{E}_{1-\alpha}$):**
   If $T^2 \le c_\alpha^2$, the origin lies inside the $(1-\alpha)$ confidence ellipse: **every** ray $\phi \in (-180^\circ, +180^\circ]$ intersects $\mathcal{E}_{1-\alpha}$. Return:
   $$\text{CI}_{1-\alpha}(\phi) = [-180^\circ, +180^\circ], \qquad \text{width} = 360^\circ, \qquad \texttt{phase\_identifiable} = \texttt{false}$$
3. **Exact Closed-Form Tangent Arc ($\mathbf{0} \notin \mathcal{E}_{1-\alpha}$, i.e., $T^2 > c_\alpha^2$):**
   In whitened space, $\mathcal{E}_{1-\alpha}$ is a circle of radius $c_\alpha$ at distance $R = \sqrt{T^2} > c_\alpha$ from the origin. Let $\mathbf{e}_1 = \tilde{\boldsymbol{\theta}} / R$ and $\mathbf{e}_2 = (-e_{1,y}, e_{1,x})^\top$. The two tangent points from the origin onto the whitened circle are:
   $$\tilde{\mathbf{p}}_\pm = \frac{T^2 - c_\alpha^2}{R}\,\mathbf{e}_1 \;\pm\; \frac{c_\alpha \sqrt{T^2 - c_\alpha^2}}{R}\,\mathbf{e}_2$$
   Because linear invertible maps preserve rays through $\mathbf{0}$ and tangency, mapping back via $\mathbf{p}_\pm = \mathbf{L}\tilde{\mathbf{p}}_\pm$ gives the **exact, zero-search circular confidence arc**:
   $$\phi_- = \operatorname{atan2}(p_{-,y}, p_{-,x}), \qquad \phi_+ = \operatorname{atan2}(p_{+,y}, p_{+,x}), \qquad \Delta\phi = (\phi_+ - \phi_-) \bmod 360^\circ \in (0^\circ, 180^\circ)$$

**Choice of Critical Constant $c_\alpha^2$ (Three Regimes Compared in Table 4A):**
- **Hotelling 2-D Simultaneous Ellipse:** $c_{\text{Hot}}^2 = \frac{2\nu}{\nu - 1} F_{2, \nu - 1; 1 - \alpha}$ ($\to \chi^2_{2; 1-\alpha} = 5.991$ as $\nu \to \infty$). Guarantees $\ge 1 - \alpha$ simultaneous coverage for $(\|\boldsymbol{\theta}\|, \phi)$ (mildly conservative $\sim 98.6\%$ for $\phi$ alone at high SNR).
- **Exact Half-Line $\bar{F}$ / $\bar{\chi}^2$ Fieller (Recommended Primary for Directed Phase $\phi \in S^1$):** Testing $H_0: \boldsymbol{\theta} = r \mathbf{u}(\phi_0)$ with $r \ge 0$ via squared Mahalanobis distance $D^2(\phi_0) = \min_{r \ge 0} \|\hat{\boldsymbol{\theta}} - r \mathbf{u}(\phi_0)\|_{\widehat{\mathbf{\Sigma}}^{-1}}^2$ is stochastically maximized at $r_0 = 0$, where $D^2(\phi_0)$ follows an exact 50:50 mixture of $F_{1,\nu}$ (when $\mathbf{u}^\top\widehat{\mathbf{\Sigma}}^{-1}\hat{\boldsymbol{\theta}} \ge 0$) and $\frac{2\nu}{\nu-1}F_{2,\nu-1}$ (when $< 0$). Setting $c_{\bar{F}}^2$ to the $(1 - \alpha)$ quantile of $\frac{1}{2} F_{1,\nu} + \frac{1}{2} \frac{2\nu}{\nu-1} F_{2, \nu-1}$ ($\to 5.138$ as $\nu \to \infty$) achieves **exact minimax $95\%$ coverage** at zero SNR, stays strictly $\ge 95\%$ for all SNR $\in [0, \infty)$, and shrinks arc widths by $10^\circ\text{–}20^\circ$ relative to Hotelling 2-D! *(Note: Naive 1-D Fieller $c_{1\text{D}}^2 = t_{\nu; 1-\alpha/2}^2$ drops to ~89% near SNR = 0 when dropping the antipodal ray—only valid for undirected axial $180^\circ$-modulo phase, NOT directed $S^1$ phase!)*
- **Nonparametric Wild Calibration:** For skewed or non-Gaussian cluster distributions, replace $c_{\text{Hot}}^2$ by the $(1 - \alpha)$ empirical quantile of the Studentized wild-bootstrap draws $T^{2,(r)}(f_0)$ (§2.2(a)).

### 3.3 Formal Equivalence (`TOST`), Debiased Amplitude & `MDE_80%` for Informative Nulls

To ensure null biological findings carry rigorous upper bounds (`FINAL_EXPERIMENTS_LEDGER.md` §5: *"An equivalence statement requires an interval inside the prespecified negligible range"*):
1. **Berger Intersection-Union (IUT) Disk Equivalence Test ($H_0: \|\boldsymbol{\theta}\| \ge \delta_{\text{eq}}$ vs $H_1: \|\boldsymbol{\theta}\| < \delta_{\text{eq}}$):**
   Because $\|\boldsymbol{\theta}\| < \delta_{\text{eq}} \iff \forall \|\mathbf{u}\| = 1,\; \mathbf{u}^\top \boldsymbol{\theta} < \delta_{\text{eq}}$, Berger's (1982) IUT rejects $H_0$ at **exact level $\alpha$** using the **one-sided 1-D $t$-quantile $t_{\nu; 1-\alpha}$** (NOT $\sqrt{\chi^2_{2; 1-\alpha}}$!) whenever:
   $$U_{1-\alpha}^{\text{IUT}}(\|\boldsymbol{\theta}\|) \;:=\; \max_{\|\mathbf{u}\| = 1} \left(\mathbf{u}^\top \hat{\boldsymbol{\theta}} + t_{\nu; 1-\alpha} \sqrt{\mathbf{u}^\top \widehat{\mathbf{\Sigma}} \mathbf{u}}\right) \;<\; \delta_{\text{eq}}$$
   - For isotropic $\widehat{\mathbf{\Sigma}} = \sigma^2 \mathbf{I}_2$, this reduces in closed form to $U_{1-\alpha}^{\text{IUT}} = \|\hat{\boldsymbol{\theta}}\| + t_{\nu; 1-\alpha} \sigma$ (using $1.645\sigma$ instead of $2.448\sigma$!).
   - For general anisotropic $2\times 2$ $\widehat{\mathbf{\Sigma}}$, $U_{1-\alpha}^{\text{IUT}}$ is computed to machine precision in $< 5\,\mu\text{s}$ by maximizing the smooth 1-D function over $\phi \in [0, 2\pi)$ (equivalently a 2-D secular equation), yielding the exact equivalence p-value $p_{\text{TOST,disk}}(\delta_{\text{eq}}) = \max_{\|\mathbf{u}\|=1} \left[1 - F_{t_\nu}\!\left(\frac{\delta_{\text{eq}} - \mathbf{u}^\top \hat{\boldsymbol{\theta}}}{\sqrt{\mathbf{u}^\top \widehat{\mathbf{\Sigma}}\mathbf{u}}}\right)\right]$.
2. **Pre-Specified Axis Schuirmann TOST:** Along a registered phase axis $\phi_0$ (e.g., `OUT` $0^\circ$ or `IN` $180^\circ$), test $\theta_\parallel = \mathbf{u}(\phi_0)^\top \boldsymbol{\theta} \in (-\delta_{\text{eq}}, +\delta_{\text{eq}})$ directly with standard two one-sided $t_\nu$ tests using $\text{SE}_\parallel = \sqrt{\mathbf{u}(\phi_0)^\top \widehat{\mathbf{\Sigma}} \mathbf{u}(\phi_0)}$.
3. **Debiased Squared Amplitude & `MDE_80%`:** Report $\widehat{A^2}_{\text{unbiased}} = \max(0, \|\hat{\boldsymbol{\theta}}\|^2 - \operatorname{tr}\widehat{\mathbf{\Sigma}})$ (removing the positive Rayleigh/Rice noise floor) alongside the study's exact 80% Minimum Detectable Amplitude at $f_0$:
   $$\text{MDE}_{80\%}(f_0) = \sqrt{\lambda_{80}(\alpha, \nu) \cdot \lambda_{\max}\!\bigl(\widehat{\mathbf{\Sigma}}(f_0)\bigr)}$$
   where $\lambda_{80}$ is the non-centrality parameter giving $80\%$ power for $F_{2, \nu-1}(\lambda)$ at level $\alpha$ ($\lambda_{80} \approx 9.635$ at $\alpha = 0.05$, $\nu \to \infty$), plus the FWER-calibrated $\text{MDE}_{80\%,\text{ON}}$ obtained by plugging in the effective Bonferroni threshold $\alpha_{\text{eff}} = \alpha / M_{\text{eff,ON}}$ (or inverting the wild-multiplier $95\%$ threshold).

### 3.4 Synthetic Monte Carlo Verification (Tables 4A & 4B)

**Table 4A — Circular Phase 95% CI Coverage & Mean Arc Width Under 4:1 Anisotropy ($\rho = 0.6$, $\phi_{\text{true}} = 35^\circ$, $1{,}200$ MC reps):**

| $B$ | True SNR | Current `WrapBoot` (`dsp.rs:65`) | Hotelling 2-D Ellipse | **$\bar{F}$ Half-Line Fieller** | Naive 1-D Fieller |
|---:|---:|---:|---:|---:|---:|
| 15 | 0.01 | **0.598** (`221.0°`) | 0.964 (`347.0°`, 94% full) | **0.942** (`340.1°`, 91% full) | 0.888 |
| 15 | 1.00 | **0.838** (`191.6°`) | 0.990 (`333.9°`, 89% full) | **0.973** (`320.4°`, 83% full) | 0.952 |
| 15 | 2.50 | **0.910** (`97.3°`) | 0.985 (`236.1°`, 51% full) | **0.971** (`207.1°`, 42% full) | 0.944 |
| 15 | 8.00 | **0.907** (`15.5°`) | 0.988 (`25.9°`, 0% full) | **0.979** (`22.8°`, 0% full) | 0.950 |
| 60 | 0.01 | **0.627** (`227.8°`) | 0.973 (`347.2°`, 94% full) | **0.951** (`339.6°`, 91% full) | 0.892 |
| 60 | 1.80 | **0.917** (`143.6°`) | 0.983 (`275.1°`, 66% full) | **0.970** (`252.8°`, 58% full) | 0.941 |
| 60 | 8.00 | 0.943 (`16.2°`) | 0.988 (`22.3°`, 0% full) | **0.979** (`20.3°`, 0% full) | 0.957 |

**Table 4B — Formal Disk Equivalence (`H0: ||theta|| >= 0.80`, $B = 60$, 4:1 Anisotropy, $1{,}500$ MC reps, nominal $\alpha = 0.05$):**

| True Parameter | **IUT-TOST ($\alpha = 0.05$)** | Naive 2-D Hotelling Upper Bound |
|---|---:|---:|
| Boundary $\|\boldsymbol{\theta}\| = 0.80$ (major axis, worst-case $H_0$) | **0.038** ($\le 0.05$) | 0.003 |
| Boundary $\|\boldsymbol{\theta}\| = 0.80$ (minor axis, $H_0$) | **0.005** ($\le 0.05$) | 0.000 |
| True Null $\|\boldsymbol{\theta}\| = 0.00$ (**Equivalence Power**) | **0.791** (**2.5×**) | 0.317 |
| Small Effect $\|\boldsymbol{\theta}\| = 0.25$ (**Equivalence Power**) | **0.606** (**3.0×**) | 0.205 |

---

## 4. Unlocking Per-Event Regression, Conditional Site-Choice Logit & Overdispersed Interaction GLMs

### 4.1 Why Current `Corduroy` Blocks Tree-of-Life Regression Studies

In `rust/corduroy-core/src/inference.rs:166-192`, `aggregate_macroblocks_from_matched` computes exact per-event GLS complex projections `ev_r12[f]` and twin-subtracted residuals `res_r12 = ev_r12[f] - sum_r12 * inv_len`, immediately adds them into `mb_acc`, and **discards every per-event vector**. Even `run_a1_from_matched_rs` (`rust/corduroy-py/src/lib.rs:311-443`) returns only scalar summaries and `cluster_ids`—not even cluster sums, let alone per-event or per-candidate-site features. Consequently, every research extension requiring covariate adjustment, site-choice denominators, or continuous/condition interactions (Maize `Mu` Exp A, *Paramecium* `ISWI1` Exp B, continuous ATAC/methylation/replication-timing regressions) had to bypass `Corduroy` and re-implement DSP in Python.

### 4.2 Zero-Copy Per-Event Feature Layer + Fit-Null-Once 63-Frequency Orthogonalized Score Scan

#### Layer 1: Native Rust Per-Anchor / Per-Event Projector Export
Expose a lightweight zero-copy Rust primitive `extract_event_features_rs(...)` returning aligned structured NumPy arrays:
- `z_re`, `z_im`: `float64` arrays of shape `(N, n_freqs)` (or `(N, 2)` at $f_0$ when scanning millions of candidate sites) for both **raw anchor projections** $\mathbf{z}_i(f)$ (required for enumerated candidate choice sets and burden/retention GLMs) and **optional matched twin residuals** $\mathbf{d}_i(f) = \mathbf{z}_i(f) - \bar{\mathbf{z}}_{\text{twin},i}(f)$;
- `stratum_id: i64[N]`, `group_id: i32[N]`, `block_id: i64[N]`, `strand: i8[N]`, `k_eff: u32[N]`;
- Support for **asymmetric / dual-interval masking** (`mask_intervals` per anchor—essential for *Paramecium* IESs where the opposite terminal `TA` enters the 147-bp window!) and **strand-oriented projection** (conjugating/reflecting on `-` strand; or emitting 1-D reflection-invariant $\operatorname{Re} z_i(f)$ when unoriented).

#### Layer 2: Universal "Fit-Null-Once, Score-Scan-All-63-Frequencies" GLM Engine
Fitting 63 frequencies $\times$ 1,000 permutations = 63,000 nonlinear conditional-logit or beta-binomial GLMs is computationally prohibitive. Instead, exploit the **exact Neyman-Rao orthogonalized score test**, which requires fitting the nuisance baseline GLM **only ONCE** (under $H_0: \boldsymbol{\beta}(f) = \mathbf{0}$, independent of $f$!):

1. **Application A — Conditional Site-Choice Logit (Maize `Mu` Exp A):**
   Within each predetermined non-overlapping stratum $s = (\text{plant } g, \text{tissue}, \text{tile } b)$ containing callable candidate sites $j \in \mathcal{C}_s$, model the chosen site probability:
   $$p_{sj}(\boldsymbol{\gamma}, \boldsymbol{\beta}) = \frac{\exp\!\bigl(\mathbf{x}_{sj}^\top \boldsymbol{\gamma} + \mathbf{z}_{sj}(f)^\top \boldsymbol{\beta}(f) + \text{offset}_{sj}\bigr)}{\sum_{k \in \mathcal{C}_s} \exp\!\bigl(\mathbf{x}_{sk}^\top \boldsymbol{\gamma} + \mathbf{z}_{sk}(f)^\top \boldsymbol{\beta}(f) + \text{offset}_{sk}\bigr)}$$
   - Fit $\hat{\boldsymbol{\gamma}}_0$ **once** under $\boldsymbol{\beta} = \mathbf{0}$ via Newton-Raphson (5–8 iterations in $O(N p^2)$), obtaining baseline probabilities $\hat{p}_{sj}$, centered nuisance covariates $\tilde{\mathbf{x}}_{sj} = \mathbf{x}_{sj} - \sum_k \hat{p}_{sk} \mathbf{x}_{sk}$, and Fisher information $\mathbf{I}_{xx} = \sum_s n_s \operatorname{Cov}_{\hat{p}_s}(\mathbf{x}_{sj})$.
   - For all $F = 63$ frequencies simultaneously (one BLAS matrix multiply!), center $\tilde{\mathbf{z}}_{sj}(f) = \mathbf{z}_{sj}(f) - \sum_k \hat{p}_{sk} \mathbf{z}_{sk}(f)$ and project out $\mathbf{x}$ in the conditional-logit Fisher metric:
     $$\mathbf{z}^{\perp}_{sj}(f) = \tilde{\mathbf{z}}_{sj}(f) - \mathbf{I}_{zx}(f)\mathbf{I}_{xx}^{-1}\tilde{\mathbf{x}}_{sj}$$
   - **Bonus — Exact Screening Information (`FINAL_EXPERIMENTS_LEDGER.md` §1):** The Schur complement $\mathbf{I}_{\text{res}}(f) = \mathbf{I}_{zz}(f) - \mathbf{I}_{zx}(f)\mathbf{I}_{xx}^{-1}\mathbf{I}_{xz}(f)$ falls out immediately as $\sum_s n_s \operatorname{Cov}_{\hat{p}_s}(\mathbf{z}^{\perp}_{sj}(f))$, exposing residual eigenvalues, single-hotspot leverage, and motif-mask attrition before looking at outcomes!
   - **Two-Way Cluster-Robust Score Inference:** Form per-cell score vectors $\mathbf{U}_{gb}(f) = \sum_{s \in (g,b)} \sum_{j \in \mathcal{C}_s} (Y_{sj} - n_s \hat{p}_{sj})\,\mathbf{z}^{\perp}_{sj}(f) \in \mathbb{R}^2$. Because the nuisance score $\mathbf{U}_x(\hat{\boldsymbol{\gamma}}_0) = \mathbf{0}$ is orthogonalized out via $\mathbf{z}^{\perp}$, the asymptotic score variance of $\mathbf{U}(f) = \sum_{g,b}\mathbf{U}_{gb}(f)$ is **directly** the two-way CGM sandwich covariance of $\mathbf{U}_{gb}(f)$ from §1.2(b)—plugging seamlessly into the exact same Studentized $\max_{f \in \text{ON}} T^2(f)$ and 63-frequency narrowband specificity calibration!

2. **Application B — Overdispersed Binomial `condition × phase` Interaction (*Paramecium* `ISWI1` Exp B):**
   Model retained vs. informative molecules $(k_{icr}, n_{icr})$ for IES locus $i$, condition $c \in \{0, 1\}$, replicate $r$ with nuisance matrix $\mathbf{X}$ containing `condition × (spline(length) + length mod 10.3 + end motif + GC cubic + coding frame + pathway)` plus main effect $z_i(f)$ and target interaction feature $w_{icr}(f) = c \cdot z_i(f)$.
   - Fit the null quasi-binomial / beta-binomial IRLS **once** on $\mathbf{X}$ (estimating intra-locus overdispersion $\hat{\rho}$ via Method-of-Moments / Pearson $\chi^2$ so working weights $W_{icr} = \frac{n_{icr}\hat{\mu}_{icr}(1-\hat{\mu}_{icr})}{1 + (n_{icr}-1)\hat{\rho}}$ are near-optimal), obtaining score residuals $r_{icr} = k_{icr} - n_{icr}\hat{\mu}_{icr}$.
   - Orthogonalize $w_{icr}(f)$ against $\mathbf{X}$ in the working-weight metric $\mathbf{W}$: $w^{\perp}(f) = w(f) - \mathbf{X}(\mathbf{X}^\top \mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top \mathbf{W} w(f)$.
   - Aggregate score contributions $u_{icr}(f) = r_{icr} w^{\perp}_{icr}(f)$ by **locus/paralog/gene-block cluster** (and two-way with replicate/library if $R$ is large) and apply the §1.2(b) / §2.2(a) Studentized score test across all 63 frequencies (`13 ON + 50 SB`), calibrating full-spectrum narrowband specificity of the interaction term itself!

3. **Application C — Continuous Covariate & Multi-Arm Interactions on Twin Residuals:**
   For matched-twin designs, exposing per-event $\mathbf{d}_i(f) \in \mathbb{R}^2$ enables bivariate linear regression $\mathbf{d}_i(f) = \boldsymbol{\beta}_0(f) + \mathbf{x}_i^\top \boldsymbol{\beta}_1(f) + \boldsymbol{\varepsilon}_i(f)$ (testing continuous chromatin accessibility, replication timing, local mutation burden, or tissue $\times$ phase contrasts beyond binary cell-vs-naked swaps), again using the exact two-way CGM sandwich + joint-frequency Hotelling-$t$ multiplier and link-additive + composition-cubic baseline (`AGENTS.md` Rule 8).

### 4.3 Synthetic Monte Carlo Verification (Tables 5A & 5B)

**Table 5A — Conditional Site-Choice Logit (Maize `Mu`: 20 plants $\times$ 50 shared blocks $\times$ 12 callable candidates, strong motif confounding $r = 0.55$ + shared locus accessibility, $250$ MC reps, `1.8 ms/scan`):**

| True Phase Log-OR $\beta_{\text{true}}$ | Unadjusted Naive Choice | Motif-Adjusted 1-Way Group Sandwich | **Fit-Null-Once Orthogonalized Score + 2-Way CGM** |
|---:|---:|---:|---:|
| 0.00 ($H_0$: motif + hotspot only) | **1.000** | **0.204** | **0.040** |
| 0.18 ($H_1$: OR = 1.20/SD) | 1.000 | 0.956 | **0.780** |

**Table 5B — Overdispersed Beta-Binomial `condition × phase` Interaction (*Paramecium* `ISWI1`: 1,200 IESs in 60 gene-blocks $\times$ 2 conditions $\times$ 3 reps, `condition × length/motif` confounding + beta-binomial $\rho_{\text{BB}} \approx 0.12$ + locus/block RE, $250$ MC reps, `2.5 ms/scan`):**

| True Interaction $\beta_{\text{int}}$ | Naive Binomial GLM | **Fit-Null-Once Block-Sandwich Score GLM** |
|---:|---:|---:|
| 0.00 ($H_0$) | **0.596** | **0.072*** |
| 0.22 ($H_1$) | 1.000 | **1.000** |

*\*Note: Adding beta-binomial working weights $W_{icr}^{\text{BB}}$ and CR2/Satterthwaite block DOF further tightens finite-sample size under strong locus-level logistic marginalization.*

---

## 5. Minor & Edge-Case Improvements (Side-List)

The following targeted fixes are cleanly decoupled from the four major architectural upgrades above and can be landed incrementally:

1. **Uncentered `var_mb` in `snr_z_f0` (`inference.rs:312`, `analysis.py:464`):** Replace `row[f0_i].norm_sqr()` with centered `(row[f0_i] - z_bar[f0_i] * mb_n[bi]).norm_sqr()` scaled by $B/(B-1)$ (bringing A1 into parity with `translational.rs:826` and `decompose.rs:1847` "Stats Fix #5" and removing the $\sqrt{B_{\text{eff}}}$ ceiling).
2. **Macroblock ID Integer Packing Collision Risk (`inference.rs:147`, `analysis.py:387`):** Replace packed `gen_mb = (ci as i64) * 1_000_000 + (p / 10_000)` with a composite key `(usize, i64)` (chromosome index, tile index) so chromosomes $> 10\text{ Gb}$ or smaller configurable `block_bp` (e.g., `1_000 bp`) can never collide across chromosomes.
3. **Configurable `block_bp` & Spatial-ACF Diagnostic (`inference.rs:147`, `AGENTS.md` Rule 9):** Expose `block_bp: i64` (default `10_000`) and optionally report lag-1 to lag-10 block spatial autocorrelation (plus automatic warning when lag-1 block ACF $> 0.15$, prompting larger blocks like `50–250 kb`).
4. **Silent `0i32` Default Group ID on Missing Chromosomes (`matching.rs:136-138`, `scan.rs:187`):** Return an explicit `PyValueError` / `Err` if `groups_by_c` is provided but omits a chromosome that has non-empty events, rather than silently assigning group `0` (which can silently merge with a real donor/plant labeled `0`).
5. **Parity Between `run_mapfree_scan_core` (`scan.rs:246, 382`) and `run_a1_from_matched_rs` (`lib.rs:355`):** Unify group-handling policy across both entry points (currently `run_a1_from_matched_rs` never applies the `< 20` check, while `run_mapfree_scan_core` silently falls back).
6. **Homoscedastic `v_scale` & In-Sample Phase Projection Bias in `compare_paired_a1` (`inference.rs:476, 521-523, 568, 603`, `analysis.py:545`):**
   - `v_scale = (1/N_c + 1/N_n)/(1/N_c' + 1/N_n')` assumes equal per-event variance across arms and zero intra-cluster correlation; Studentizing by swapped cluster-robust covariance $\widehat{\mathbf{\Sigma}}_{\text{diff}}^{(r)}(f)$ removes this assumption.
   - `proj_diff_along_cell_phase` uses in-sample `u_c = zc_bar / |zc_bar|` and holds `u_c` fixed during bootstrap (`inference.rs:603`), omitting direction-estimation uncertainty and incurring winner's curse under weak signal; replace with split-half cross-fit `u_fold` (as in `decompose.rs:1705`) or full 2-D Hotelling $T^2_{\text{diff}}$.
   - Extend paired swaps to respect two-way `(donor, block)` clustering when donors are shared between arms, rather than swapping only `10kb_macroblocks`.
7. **Floating-Point Tie Tolerance in `inference.rs:350-351`:** Add `- 1e-15 * max_on.max(1e-18)` tolerance when comparing `max_p_on >= max_on` and `p_f0_val >= obs_f0_pow` (matching `translational.rs:860` and `decompose.rs:1872`), so floating-point summation order never drops the identity/negated permutation.
8. **Synchronized Sign Matrices Across `WW-SS` and `rank12` (`inference.rs:401-428`):** Use identical sign draws across both channels (instead of `seed` vs `seed.wrapping_add(7_919)` at `inference.rs:424`) to enable exact zero-cost joint channel $\times$ frequency Romano-Wolf FWER control.
9. **Zero-Sum Bootstrap Guard (`inference.rs:374`):** If a bootstrap sum `zs` has `zs.norm_sqr() == 0.0`, skip/flag it rather than injecting `0.0°` (`OUT`).
10. **Missing Raw Unrounded `p_FWER_raw` / `p_f0_raw` in `channel_stats_to_dict` (`lib.rs:40-76`):** `swap_to_dict` (`lib.rs:98-99`) exposes `p_swap_raw` and `p_f0_swap_raw`, whereas `channel_stats_to_dict` rounds `p_FWER` and `p_f0` to 5 decimals without `_raw` keys (and `analysis.py:473-491` rounds all fields in place).
11. **Debiased Coherent Power (`S1_deb`) in `A1ChannelStats` (`inference.rs:297`):** Expose leave-one-cluster-out or trace-subtracted $\widehat{S}_1^{\text{deb}}(f) = \max(0, \|\hat{\boldsymbol{\theta}}(f)\|^2 - \operatorname{tr}\widehat{\mathbf{\Sigma}}(f))$ alongside raw `s1_spectrum` (matching the unbiased coherent estimator already implemented in `translational.rs:927`).
12. **Phipson-Smyth Permutation-Floor Warning for Low `n_perm`:** Emit a clear diagnostic if `n_perm < 999` or if $2^{G-1} < 20$ (so users never mistake a discrete permutation floor for lack of power).

---

## 6. Recommended Implementation Roadmap & Null-Calibration Verification Gates

To preserve exact real-genome null calibration (`AGENTS.md` Rules 5, 8, 9) and zero regression on frozen `v1.1.0` results:

1. **Phase 1 (Drop-In Safety & Accuracy — Zero API Breakage):**
   - Eliminate silent `< 20` fallback; add small-$G$ exact enumeration ($6 \le G \le 12$) + Webb-6 + $F_{2, G-2}$ + explicit warnings.
   - Fix Minor #1 (`snr_z_f0` centering), #2 (tuple block keys), #4 (missing-chrom group error), #7 (tie tolerance), #8 (synchronized channel signs), #10 (`_raw` p-values).
   - Replace `circular_phase_ci_deg` with Cholesky-whitened $\bar{F}$ Fieller + Hotelling 2-D ellipse projection, and add `TOST` (`u95_amp_iut`, `p_tost_disk`) + `mde_80_f0` to `A1ChannelStats`.
2. **Phase 2 (Core Inference Engine v2):**
   - Upgrade `aggregate_macroblocks_from_matched` to maintain sparse two-way `(group_id, block_id)` cell sums + within-cell event sums-of-squares (for DerSimonian-Laird $\hat{\tau}^2$).
   - Implement $O(B)$ Studentized Romano-Wolf $\max_{f \in \text{ON}} T^2(f)$ and Two-Way CGM Hotelling-$t$ joint-frequency multiplier, outputting both event-weighted and EB-precision-weighted estimands + $B_{\text{eff}}$.
3. **Phase 3 (Research & Tree-of-Life Unlocks):**
   - Expose zero-copy `extract_event_features_rs` (with strand orientation and dual-interval masking) + Python/Rust **Fit-Null-Once 63-Frequency Orthogonalized Score Scan** supporting conditional site-choice logit (Exp A) and quasi-/beta-binomial interaction GLMs (Exp B).
   - Add standalone `corduroy.phylo_meta` bivariate Pagel-$\lambda$ PGLS module reporting $\hat{\boldsymbol{\mu}}_{\text{PGLS}}$, $S_{\text{eff}}$, profile-conservative $F$-test, and basal clade-block sensitivity.
4. **Mandatory Calibration Gate Before Any Biological Claim (`AGENTS.md` Rule 5):**
   Every upgraded test must pass a **real-genome null panel with an oracle-fail check** (confirming that unstudentized/one-way/unadjusted/naive-species estimators fail on real genomic hotspots, motif-confounded candidates, and sister-species trees while the upgraded two-way/PGLS/orthogonalized-score estimators hold nominal FWER $\le 0.05$ and achieve $> 80\%$ power on injected signals).
