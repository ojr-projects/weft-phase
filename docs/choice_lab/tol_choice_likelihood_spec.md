# Tree-of-Life Conditional Site-Choice Likelihood, W-Metric Score Scanner & Two-Way Clustered CV Specification

> **Modules:** `investigations/tree_of_life/choice_lab/likelihood.py`, `investigations/tree_of_life/choice_lab/clustered_cv.py`
> **Verification suite:** `tests/test_choice_likelihood.py`
> **Governance:** Strictly standalone research layer (`core_method_synthesis.md` §2B, §2C, §3; `docs/mega_investigation/RECOMMENDATIONS.md` §2B–§3). Frozen engine (`rust/`, `weft_phase/`), split locks (`splits/`), and cohort outcomes remain completely untouched. All runtime guards raise explicit exceptions without relying on `assert` and remain active under `python3 -O`.

---

## 1. Exact Conditional Independent Bernoulli Subset Likelihood (`likelihood.py`)

### 1.1 Risk-Set Formulation
Within each risk set $s$ (`plant x tissue x 500-bp tile`) containing $m$ eligible candidate centers indexed $j \in \{0, \dots, m - 1\}$, let $\eta_j = \mathbf{x}_j^\top \boldsymbol{\gamma} + \mathbf{z}_j^\top \boldsymbol{\beta} + \text{offset}_j$ be the candidate linear predictor, $v_j = \exp(\eta_j) > 0$ be baseline odds, and $y \in \{0, 1\}^m$ be the observed binary indicator of distinct used centers $S = \{j : y_j = 1\}$ with cardinality $k = |S| = \sum_{j=0}^{m-1} y_j$.

- **Uninformative sets (`k == 0` or `k == m`):** Exactly $\binom{m}{k} = 1$ subset exists, so `informative = False`, $\log P(S \mid k) = 0.0$, $\pi_j = k / m \in \{0, 1\}$, residual $y_j - \pi_j = 0$, and $W_s \mathbf{Z} = \mathbf{0}$.
- **Informative sets (`0 < k < m`):** Conditioning on the set total $k$ yields the exact conditional independent Bernoulli subset probability:
  $$P(S \mid k) = \frac{\prod_{j \in S} v_j}{[u^k]\prod_{j=0}^{m-1}(1 + u v_j)}, \qquad \log P(S \mid k) = \sum_{j \in S} \eta_j - A_k(\boldsymbol{\eta}),$$
  where $A_k(\boldsymbol{\eta}) = \log e_k(e^{\eta_0}, \dots, e^{\eta_{m-1}})$ is the log elementary symmetric polynomial of degree $k$.

### 1.2 Shift-Invariant Log-Space DP & Complement Folding (`O(m * min(k, m - k))`)
1. **Complement symmetry:** Whenever $k > m - k$, we fold to $k_{\text{eff}} = m - k$ and $\boldsymbol{\eta}_{\text{eff}} = -\boldsymbol{\eta}$, using:
   $$A_k(\boldsymbol{\eta}) = \sum_{j=0}^{m-1} \eta_j + A_{m-k}(-\boldsymbol{\eta}), \qquad \pi_j(\boldsymbol{\eta}, k) = 1 - \pi_j(-\boldsymbol{\eta}, m - k), \qquad W_s(\boldsymbol{\eta}, k) = W_s(-\boldsymbol{\eta}, m - k).$$
2. **Shift-invariant forward recursion:** Shifting $u_j = \eta_{\text{eff},j} - c$ with $c = \max_j \eta_{\text{eff},j}$ prevents overflow while log-space accumulation prevents underflow even across extreme logit ranges ($\eta \in [-300, +300]$):
   $$L_{j+1}[r] = \operatorname{logaddexp}\bigl(L_j[r],\; L_j[r-1] + u_j\bigr), \qquad p_{j,r} = \operatorname{expit}\bigl(L_j[r-1] + u_j - L_j[r]\bigr), \qquad q_{j,r} = \operatorname{expit}\bigl(-(L_j[r-1] + u_j - L_j[r])\bigr),$$
   yielding $A_{k_{\text{eff}}}(\boldsymbol{\eta}_{\text{eff}}) = L_m[k_{\text{eff}}] + k_{\text{eff}} c$.
3. **Exact reverse-mode inclusion probabilities $\pi_j = \frac{\partial A_k}{\partial \eta_j} = P(j \in S \mid k)$:**
   Initializing $\bar{L}_m = [0, \dots, 0, 1]$, the backward recursion for $j = m - 1, \dots, 0$:
   $$\pi_{\text{eff},j} = \sum_{r=1}^{\min(j+1, k_{\text{eff}})} \bar{L}_{j+1}[r]\, p_{j,r}, \qquad \bar{L}_j[r] = \bar{L}_{j+1}[r]\, q_{j,r} + \bar{L}_{j+1}[r+1]\, p_{j,r+1}$$
   sums strictly non-negative probability weights (zero catastrophic cancellation, zero deconvolution instability).
4. **Exact matrix-free covariance-vector products $W_s \mathbf{Z} = \nabla^2 A_k(\boldsymbol{\eta}) \mathbf{Z}$:**
   Forward-over-reverse differentiation through the cached $(p_{j,r}, q_{j,r}, \bar{L}_{j,r})$ tables evaluates $(W_s \mathbf{Z})_j = \dot{\pi}_j$ for any $\mathbf{Z} \in \mathbb{R}^{m \times d}$ in $O(m \cdot k_{\text{eff}} \cdot d)$ operations with **zero `m x m` matrix allocations** and zero `exp`/`log` calls. For $k_{\text{eff}} = 1$, exact softmax simplifies to $(W_s \mathbf{Z})_j = p_j (Z_j - \sum_l p_l Z_l)$ in $O(m d)$ time.

### 1.3 Conditional Multinomial Comparator & Penalized MLE (`fit_conditional_choice`)
- `conditional_multinomial_state` evaluates $k$ i.i.d. softmax draws $p_j = \operatorname{softmax}(\boldsymbol{\eta})_j$ with $\log P(y \mid k) = \log\frac{k!}{\prod_j y_j!} + \sum_j y_j \log p_j$, $\mathbb{E}[y \mid k] = k \mathbf{p}$, and matrix-free $(W_s \mathbf{Z})_j = k p_j (Z_j - \mathbf{p}^\top \mathbf{Z})$. At binary $y$ with $k = 1$, it agrees identically with exact conditional Bernoulli; for $k \ge 2$ on binary subsets, it exposes the with-replacement vs without-replacement difference for ascertainment checks.
- `fit_conditional_choice` maximizes $\sum_{s \in \mathcal{S}_{\text{inf}}} w_s \log P(S_s \mid k_s) - \frac{1}{2}\sum_j \lambda_j \beta_j^2$ via damped Newton-Raphson (rank-checked symmetric SVD solves on matrix-free $\sum_s w_s \mathbf{X}_s^\top W_s \mathbf{X}_s + \operatorname{diag}(\boldsymbol{\lambda})$) or `L-BFGS-B`.

---

## 2. Fast Fit-Null-Once `W`-Metric Score & Information Scanner (`likelihood.py`)

Given a converged null fit $\hat{\boldsymbol{\gamma}}_0$ on nuisance design $\mathbf{X}_0$ with Fisher information $\mathbf{I}_{xx} = \sum_s w_s \mathbf{X}_{0,s}^\top W_s \mathbf{X}_{0,s}$ and rank-checked Moore-Penrose pseudoinverse $\mathbf{I}_{xx}^+$ on identifiable columns:
1. For any candidate frequency feature $\mathbf{Z}_f \in \mathbb{R}^{N \times q}$ (`1-df` reflection-even or `2-df` `[cos, sin]`):
   $$\mathbf{Z}_{s,f}^\perp = \mathbf{Z}_{s,f} - \mathbf{X}_{0,s} (\mathbf{I}_{zx}(f)\mathbf{I}_{xx}^+)^\top, \qquad \mathbf{u}_{s,f} = w_s (\mathbf{Z}_{s,f}^\perp)^\top (y_s - \pi_s), \qquad \mathbf{I}_{\text{res}}(f) = \sum_s w_s (\mathbf{Z}_{s,f}^\perp)^\top W_s \mathbf{Z}_{s,f}^\perp.$$
2. Reports the exact **least retained information fraction** (`core_method_synthesis.md` §1.3):
   $$\lambda_{\min}\!\left(\mathbf{I}_{zz}(f)^{-1/2}\, \mathbf{I}_{\text{res}}(f)\, \mathbf{I}_{zz}(f)^{-1/2}\right)$$
   on the identifiable subspace of $\mathbf{I}_{zz}(f)$, exposing poorly retained directions missed by separate-minima ratios.
3. **Mandatory Astra safeguards enforced at runtime:**
   - **Fixed support/weights/offsets lock:** `FitNullOnceScanner` fingerprints `(set_offsets, y, offsets, support_mask, weights)` and raises `ValueError` if any frequency alters candidate support, offsets, or weights.
   - **Per-frequency interaction main-effect refit (caller-labeled API guard):** `scan_frequency(..., term_type="interaction")` raises `ValueError`; callers testing a tissue/condition $\times$ phase interaction must call `scan_interaction_with_per_freq_main_effect(...)`, which refits `[X_nuisance, Z_main(f)]` at each frequency before orthogonalizing `Z_interaction(f)`. Note: `term_type` is a caller-labeled API guard (unnamed columns are not inspected heuristically).
   - **Boundary full-refit benchmark:** `benchmark_score_vs_refit(...)` compares fast score statistics against exact full-model LRT and Wald refits and flags proximity to decision boundaries (e.g., $p \approx 0.025$).
   - **No score-derived effect sizes:** `FrequencyScoreResult` exposes only orthogonalized scores, residual Fisher information, and score statistics; effect sizes (`beta_target`, conditional OR per within-set SD) and $\Delta\text{LL}$ are produced strictly by actual model fits (`fit_effect_from_model` / `run_three_model_cv`).

---

## 3. 3-Model Buffered-Region Blocked-CV & Multi-Site Gain Metrics (`clustered_cv.py`)

### 3.1 Buffered-Region & LOPO Fold Construction
- `assign_buffered_block_folds` unions all risk sets sharing a `block_id` (holding all plants/tissues in the same genomic block together) or a non-null `linkage_id` (holding paralogs/overlaps/duplicated loci together across contigs), orders atomic units contiguously by `(contig, coord)` into balanced folds, and embargoes every training set on the same contig within `buffer_bp` of any validation set (`|coord_train - coord_val| > buffer_bp`). **Paralog variance note:** `linkage_ids` merges CV folds *only*; downstream two-way variance and cluster-bootstrap functions treat distinct `block_ids` as separate blocks unless the caller merges `block_ids` beforehand.
- `run_three_model_cv` verifies supplied fold separation (`verify_fold_separation=True` by default), rejecting block-splitting folds when `block_ids` are supplied, linkage-splitting folds when `linkage_ids` are supplied, and spatial embargo violations when `contigs` and `coords` are supplied with `buffer_bp > 0`. When inner-CV penalty tuning cannot satisfy `buffer_bp > 0` on a training subset (e.g., when coordinates are omitted or a training fold is too narrow) and falls back to `buffer_bp = 0`, it records `inner_cv_unbuffered_fallback_per_fold: tuple[bool, ...]` explicitly on `ThreeModelCVResult`.
- `assign_leave_one_plant_out_folds` and `run_leave_one_plant_out_stability` evaluate cross-plant generalization separately. `run_leave_one_plant_out_stability` identifies active informative plants (`per_plant_events > 0` and informative sets `> 0`) and excludes empty plants from `fraction_plants_positive`, `min_plant_delta_ll_per_event`, `median_plant_delta_ll_per_event`, and `max_plant_delta_ll_per_event`, while explicitly reporting `n_plants_total`, `n_plants_informative`, `n_plants_empty`, `n_plants_eff` (Kish effective plant count weighted by informative events per plant), and `plant_imbalance_warning`.
- `InFoldStandardizer` and `_select_ridge_in_fold` fit all scaling and inner-CV ridge selection strictly inside each outer training split.

### 3.2 Identical-Support 3-Model Comparison (`run_three_model_cv`)
- **Model 1:** Nuisance baseline (`X_nuisance`: extended motif, complexity/k-mers, composition cubic, gene/promoter context, repeat/mappability, recoverability, available accessibility).
- **Model 2:** `Model 1` + fixed masked `1/10.3` flank score (`1-df` or `2-df`).
- **Model 3:** Strictly regularized free-position additive sequence model over the identical flank span (`l2_pos_grid` strictly `> 0.0`). `run_three_model_cv` structurally separates Model 2 (`[X_nuisance, Z_target]`) and Model 3 (`[X_nuisance, X_pos_flank]`); for separate Model 3, `Z_target` legitimately lies in $\operatorname{span}(X_{\text{pos}})$ because `WW-SS` is linear in flank bases and is not rejected. `validate_model3_design` enforces `l2_pos > 0` and provides the explicit caller-labeled `include_harmonic_jointly` API guard refusing joint fitting of saturated positional bases alongside `WW-SS` harmonics (`core_method_synthesis.md` §1.2).

### 3.3 Out-of-Fold Predictive & Practical-Gain Metrics
- **Paired OOF conditional $\Delta\text{LL}$ per event (sole primary proper score and pass rule):** $\overline{\Delta\text{LL}}_{\text{event}}^{(2-1)} = \frac{\sum_{s \in \mathcal{S}_{\text{inf}}} (\ell_s^{(2)} - \ell_s^{(1)})}{\sum_{s \in \mathcal{S}_{\text{inf}}} k_s}$. `ThreeModelCVResult` exposes `k_informative_per_set` (zeroed on uninformative `k==0`/`k==m` sets) alongside `informative_mask`, and both `paired_oof_two_way_inference` and `simultaneous_specificity_test` subset all arrays to active informative sets `(k_per_set > 0) & informative_mask` upfront so uninformative sets never inflate `tot_k` or group counts.
- **Conditional OR per within-set SD:** $\exp(\hat{\beta}_{\text{target}} \cdot s_{\text{within}})$ for `1-df` (or $\exp(s_{\text{within}}(\mathbf{Z}\hat{\boldsymbol{\beta}}_{\text{target}}))$ for `2-df`), computed strictly from actual Model 2 fits using family-aware `within_set_sd(..., family=family)` (retaining repeated-count multinomial sets where $k_s = m_s$).
- **Multi-site "extra correct choices per 1,000 events" (descriptive secondary translation only; NEVER a proper score or pass rule)** (`compute_multisite_hit_counts`):
  1. *Expected hit probability rule (descriptive linear translation; improper if optimized or gated):* $H_s^{\text{exp}}(M) = \sum_{j \in S_s} \pi_{sj}^{(M)} = \mathbb{E}_{\hat{S} \sim P_M(\cdot \mid k_s)}[|\hat{S} \cap S_s|] \in [0, k_s]$, yielding $\Delta H_{1000}^{\text{exp}} = 1000 \cdot \frac{\sum_s (H_s^{\text{exp}}(M_2) - H_s^{\text{exp}}(M_1))}{\sum_s k_s}$. Because this rule is linear in $\pi$, inflating log-odds can raise expected hits while degrading conditional log-likelihood; it is reported strictly as an interpretable secondary translation alongside conditional $\Delta\text{LL}$.
  2. *Tie-aware top-$k_s$ hit rule (companion descriptive discrete translation):* selects the top $k_s$ candidates by $\hat{\eta}_s^{(M)}$ with proportional tie-splitting at the $k_s$-th rank, scaled per 1,000 events.

---

## 4. Two-Way Clustering, Joint Signed Regions & Honest Simultaneous Specificity (`clustered_cv.py`)

1. **Informative-group counting, Kish effective plant count, & Warning vs. Refusal policy (`enforce_group_count_policy`, `two_way_sandwich_covariance`, `paired_oof_two_way_inference`, `simultaneous_specificity_test`, `run_leave_one_plant_out_stability`):**
   - **Consistent filtering:** Uninformative rows (`informative_mask == False`) and zero-weight rows (`k_per_set == 0`, `event_weights == 0`, or non-negative `center_weights == 0` when `event_weights` is omitted) are filtered out consistently BEFORE counting `n_plants`, `n_blocks`, and `n_cells`, BEFORE computing finite-sample factors `G/(G-1)`, `B/(B-1)`, `C/(C-1)` or `df_eff = min(n_plants, n_blocks) - 1`, and BEFORE forming `P_mat`, `B_mat`, and `C_mat` in `two_way_sandwich_covariance`.
   - **When uneven / few plants trigger a REFUSAL (`ValueError`):**
     1. In `mode="population"`, fewer than `min_groups` (default `20`) distinct informative positive-weight plants (`n_plants < 20`), OR omitting `plant_ids` in `simultaneous_specificity_test(..., mode="population")` — hard-raises `ValueError` (zero silent fallback to genomic blocks).
     2. In *either* mode (`"population"` or `"panel_restricted"`), fewer than `2` informative positive-weight plants (`n_plants < 2`), fewer than `2` informative blocks (`n_blocks < 2`), or zero total positive event weight — hard-raises `ValueError`.
   - **When uneven plants trigger a WARNING (without refusal):**
     1. Once the entry gate on distinct informative plant count clears (`n_plants >= min_groups` in `mode="population"`, or `n_plants >= 2` in `mode="panel_restricted"`), plant-size imbalance is quantified via the Kish effective plant count $n_{\text{plants,eff}} = (\sum_g w_g)^2 / \sum_g w_g^2$ weighted by informative events per plant (`compute_kish_effective_count`).
     2. Whenever `n_plants_eff < 15.0` or `n_plants_eff < 0.5 * n_plants`, `enforce_group_count_policy`, `two_way_sandwich_covariance`, `paired_oof_two_way_inference`, `simultaneous_specificity_test`, and `run_leave_one_plant_out_stability` emit an explicit `plant_imbalance_warning` **rather than refusing**. Specifically, `simultaneous_specificity_test(..., mode="population")` gates entry on `n_plants >= 20` and emits `plant_imbalance_warning` (not `ValueError`) when `n_plants_eff < 15.0` or `< 0.5 * n_plants`, relying on its independent plant-cluster simultaneous bootstrap + two-way CGM bounds to maintain nominal calibration under imbalance (while `paired_oof_two_way_inference(..., mode="population")` additionally withholds `signed_region_2way.direction` unless the independent plant sign-flip test agrees).
     3. In `mode="panel_restricted"`, `n_plants < min_groups` emits an explicit `panel_restricted_warning` recording the exact Rademacher floor $2^{-(G-1)}$ (combined with `plant_imbalance_warning` when both trigger). `enforce_group_count_policy` returns a backward-compatible 2-tuple `GroupCountPolicyResult` `(n_plants, warning)` carrying `.n_plants_eff`, `.panel_restricted_warning`, and `.plant_imbalance_warning`.
2. **Two-way CGM sandwich (`two_way_sandwich_covariance`):**
   $$V_{\text{2way,raw}} = \frac{G}{G-1}\sum_{g=1}^G \mathbf{e}_{g\cdot}\mathbf{e}_{g\cdot}^\top + \frac{B}{B-1}\sum_{b=1}^B \mathbf{e}_{\cdot b}\mathbf{e}_{\cdot b}^\top - \frac{C}{C-1}\sum_{(g,b)\in\mathcal{C}} \mathbf{e}_{gb}\mathbf{e}_{gb}^\top.$$
   Raw eigenvalues `raw_eigenvalues = eigvalsh(V_2way_raw)` and `has_negative_eigenvalues` / `has_unstable_eigenvalues` are reported verbatim without silent clipping (a separate diagnostic `V_2way_psd_diagnostic` and conservative `V_additive_upper_bound = V_plant + V_block` are exposed alongside). Distinct `block_ids` (including paralogs linked only via CV `linkage_ids`) count as separate blocks unless the caller merges `block_ids` beforehand.
3. **Independent two-sided resampling checks (zero product wild weights `s_g * s_b`):** `independent_cluster_sign_flip_test` performs exact $2^{C-1}$ enumeration for $C \le 12$ or independent Rademacher flips along a single cluster axis (blocks or plants), scale-normalizing cluster sums so `p_value >= p_value_floor` holds at all scales and for identical clusters. Because the quadratic test statistic is invariant to global sign flips, `SignFlipTestResult` explicitly marks `two_sided=True` and exposes `observed_sum` and `observed_sign` so negative gains are never misread as positive gains. `independent_block_bootstrap` resamples genomic blocks via multinomial weights. Product weights $s_g s_b$ are strictly excluded because $\mathbb{E}[s_g s_{g'} s_b s_{b'}] = \mathbb{I}(g=g', b=b')$ destroys both marginal cluster correlations.
4. **Joint signed confidence regions & uneven-plant direction gate (`joint_signed_confidence_region`, `paired_oof_two_way_inference`):** Refuses to assign direction (`valid=False, direction=None`) if `cov_matrix` is non-PD; returns `contains_zero=True, direction=None` (and full circle `(-180, 180)` in 2-D) whenever $\mathbf{0}$ lies inside the $(1-\alpha)$ Hotelling/$t$ region; otherwise projects the Cholesky-whitened 2-D ellipse onto $S^1$ in exact closed form (`arc_width_deg in (0, 180)`). In `paired_oof_two_way_inference(..., mode="population")`, a non-None `signed_region_2way.direction` is **never** assigned from the two-way CGM confidence region alone: BOTH the two-way CGM region excluding zero AND the independent plant sign-flip test (`plant_sign_flip.p_value <= alpha` with matching sign `plant_sign_flip.observed_sign == sign(delta_ll_per_event)`) must agree; otherwise `signed_region_2way.direction` is withheld (`None`) and `direction_blocked_by_plant_flip=True` is recorded, preserving nominal false-positive direction control even under extreme `1/rank^3` plant-size imbalance.
5. **Simultaneous specificity lower bound (`simultaneous_specificity_test`):** Re-selects $f^{*(r)} = \arg\max_{f \in \mathcal{R}_{\text{offband}}} \widehat{\text{gain}}^{(r)}(f)$ inside **every** shared resample $r = 1, \dots, R$.
   - In `mode="population"`, `plant_ids` is mandatory (`ValueError` if missing or if $< \text{min\_groups}$ informative plants remain); computes BOTH the genomic-block simultaneous bootstrap AND an independent plant-cluster simultaneous bootstrap (percentile + Studentized on informative plants) PLUS two-way CGM $t$-bounds on target gain and rival margins, requiring all bounds $> 0$ for `passes_specificity=True` (`inference_scope="population"`, verdicts `"specific"`, `"period_unresolved"`, `"no_target_gain"`).
   - In `mode="panel_restricted"`, restricts inference to genomic-block variability within the measured panel (`inference_scope="panel_restricted"`, distinct verdicts `"panel_specific"`, `"panel_period_unresolved"`, `"panel_no_target_gain"`).
   - **Maize *Mu* 1-df rival count note:** On half-integer step coordinates (`is_half=False`), the Nyquist $2.0\text{ bp}$ rival has $\cos(\pi t) \equiv 0$, so `even_1df` yields **76 live 1-df off-band rivals** (+ `2.0 bp` structurally zero in 1-df); challenging `2.0 bp` requires the oriented 2-df feature ($\hat{\beta}_{\sin}$).

---

## 5. Programmatic Verification Results

All results below were generated deterministically by running:
- `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=. python3 -O tests/test_choice_likelihood.py --summary`
- `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -O -m unittest -v tests/test_choice_likelihood.py`

| Verification Check | Observed Value | Gate / Requirement | Status |
|---|---|---|---|
| Exhaustive `comb(m, k)` parity (`10` configs: `m=4..14, k=1..5` + complement `k=7..9`): max $\|\Delta \log P(S \mid k)\|$ | `3.553e-15` | `< 1e-12` | PASS |
| Exhaustive parity: max $\|\Delta \pi_j\|$ | `1.110e-15` | `< 1e-12` | PASS |
| Exhaustive parity: max $\|\Delta (W_s Z)\|$ (matrix-free DP vs exact dense covariance) | `8.882e-16` | `< 1e-11` | PASS |
| Large risk set (`m = 500, k = 5, d = 10`) forward-backward + `W_s @ Z` runtime | `8.55 ms` | Matrix-free $O(mkd)$, no $m \times m$ | PASS |
| Process peak RSS (`1` thread, `OMP_NUM_THREADS=1`) | `100.07 MB` | `< 400 MB` | PASS |
| Boundary score vs full refit (`p ~ 0.044`, `140` sets): score / LRT / Wald stats | `4.0581` / `4.0669` / `4.0451` | Close agreement near boundary | PASS |
| Boundary score vs LRT p-value discrepancy (`p_score = 0.04396`, `p_lrt = 0.04373`) | `abs_p_diff = 0.000229` (`rel_stat_diff = 0.00217`) | Verified against full refit | PASS |
| Actual refit conditional OR per within-set SD (boundary benchmark) | `1.19414` | Computed from actual fit only | PASS |
| `W`-metric orthogonality residual $\max |X_0^\top W Z^\perp|$ & least retained info | `2.409e-14` (`lambda_min = 0.8989`) | `< 1e-11` | PASS |
| Adversarial checkerboard two-way sandwich (`G=20, B=20`): `min_raw_eigenvalue` | `-501.253133` | Reported raw, zero silent clipping | PASS |
| Full `python3 -O` unit suite (`tests/test_choice_projector.py` + `tests/test_choice_likelihood.py`) | `58 / 58` tests OK (`14` projector + `44` likelihood/CV) | `0` failures, `0` AST `assert`s in `choice_lab/` & tests | PASS |
| Pass 36 mutation audit (`docs/audit/pass40_resubmission/a/mut.py`, read-only) | `19 / 19` substantive breaks CAUGHT (`no_complement` mathematically identical) | All substantive breaks caught | PASS |
| Pass 40 mutation audit (`docs/audit/pass40_resubmission/a/mut2.py`, read-only) | `24 / 24` breaks CAUGHT (`0` survivors) | All substantive breaks caught | PASS |
| Uneven-plant OOF direction null (`docs/audit/pass40_resubmission/a/oofimb.py`, `G=24, S=1,000, R=1,000`, `mode="population"`) | False `+` direction: `0.021` (equal, Kish `23.5`), `0.024` (`1/rank`, Kish `9.1`), `0.016` (`1/rank^2`, Kish `2.5`), `0.017` (`1/rank^3`, Kish `1.5`) | Nominal `0.025` (`<= 0.035` across all weights) | PASS |
| LOPO empty-plant exclusion (`docs/audit/pass40_resubmission/a/lopo.py`, `6` informative / `24` total plants) | `fraction_plants_positive = 1.0`, `min = 0.1389`, `median = 0.2685`, `n_plants_eff = 6.0` | Matches informative-only summaries | PASS |
| Plant-heterogeneity specificity null (`docs/audit/pass36_choice_lab/a7.py`, `G=24, S=10,000, R=300`, `mode="population"`) | `P(specific)` = `0.037` (`tau=0`), `0.033` (`tau=0.05`), `0.040` (`tau=0.10`); `P(LB_stud>0)` = `0.040 / 0.033 / 0.040` | Nominal `<= 0.05` across all `tau` | PASS |
