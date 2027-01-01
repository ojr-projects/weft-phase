# Exact Toolkit Capabilities, Feature 1–3 Hole-Mask Contracts & Statistical / Causal-Identifiability Traps

> **Role & Audience:** Technical and mathematical reference manual prepared by `raw-methods-traps` for external experimental-design architect `Astra`. Documents **exact verified primitives** across frozen `Corduroy v1.1.0`, `pos_lab`, and `choice_lab` (every module, symbol, equation, coordinate convention, and limitation checked directly against source code), **mandatory hole-mask & buffer contracts** for Features 1–3 (`3'ss`/`5'ss`, Pol III `tRNA`/`5S`/`U6`, `CTCF`/insulators/GRFs), and the **five non-negotiable statistical, spectral, and causal-identifiability traps** any valid experimental design must solve.
> **Guardrails:** Read-only code/doc audit ONLY. Zero new biological computations executed; zero `VAL_DEV`/`VAULT_FINAL` data accessed; zero experimental designs selected or endorsed.

---

## 1. Exact Toolkit Capabilities (`Corduroy v1.1.0` vs `pos_lab` vs `choice_lab`)

### 1.0 Software Boundary Matrix (Do NOT Conflate Frozen `Corduroy` with `pos_lab`/`choice_lab`)

Every experimental design MUST distinguish what the **frozen compiled Rust foundation (`Corduroy v1.1.0`)** actually exposes from what the **Python research libraries (`pos_lab`, `choice_lab`)** implement. Never assume a flag exists on `run_mapfree_scan` when it lives only in `pos_lab` or `choice_lab`.

| Capability | Frozen `Corduroy v1.1.0` (`rust/corduroy-py/python/corduroy/__init__.py`) | `pos_lab` (`investigations/tree_of_life/pos_lab/`) | `choice_lab` (`investigations/tree_of_life/choice_lab/`) |
|---|---|---|---|
| **Core Purpose** | Frozen Rust `A1` map-free scan & legacy `±250 bp` translational scan | Multi-hole masked GLS/STFT, `KM-8` incoherent power, variable-`NRL` `Q1–Q4`, `A2` self-calibration, `A3` equivalence/Fieller/twins/GLM | Conditional site-choice (`m` candidates, `k` chosen), `91`-freq step-axis GLS, buffered 3-model CV, two-way CGM & simultaneous specificity |
| **Masking Geometry** | **Symmetric central radius ONLY:** `mask_radius ∈ {5, 6, 10, 12, 15}` bp (`|t| > mask_radius`; panics in `scan.rs` for any other radius, e.g. `20` or `45`!) | **Arbitrary asymmetric multi-hole intervals** `holes=[(s_h, e_h), ...]` + `per_event_holes` in exact `O(15H)` time (`masking_gls.py`) | Arbitrary protected base mask (`protected_base_span`, `protected_base_offsets`, `protected_base_mask`, or genomic union across ambiguous offsets) |
| **Frequency Grid** | **63 bins only:** `13` `ON = [10.0, 10.6]` + `50` `SB = [7.5, 9.0] ∪ [11.5, 13.5]` (`constants.rs`). **ZERO `2/3/6/9 bp` bins and ZERO `[9.0, 10.0]` / `[10.6, 11.5]` gap bins!** | Arbitrary `freqs ∈ (0, 0.5]`, plus built-in `KM8_SIDEBANDS`, `CODING_SENTINEL_FREQS` (`2/3/6/9 bp`), and `91`-freq `CompetitorGrid` (via `choice_lab`) | Frozen **`91`-freq `CompetitorGrid`** (`14` target `[10.0, 10.6]` incl. exact `1/10.3` + `77` off-band rivals incl. gaps, coding `2/3/6/9 bp`, comb `10/15/30 bp`) |
| **Strand Orientation** | **`run_mapfree_scan` has NO `strands_by_c`** (unoriented only); `strands_by_c` exists only on `run_translational_scan` / `TranslationalIndex` | `reverse_complement_encoded` / `BothStrandsOriented` conjugation (`StratifiedTwinMatcher`) | Native `strand ∈ {'+', '-'}` RC extraction before oriented masking + `even_1df` vs `oriented_2df` |
| **Twin / Control Matching** | Local `1:k_twins` 3-mer (`is_half=False`) or 2-mer (`is_half=True`) matcher (`matching.rs`), **unstratified by coding frame or region class**: `scan.rs:135` (`run_mapfree_scan`) calls unweighted `sample_k_twins`, whereas `translational.rs:1696`, `decompose.rs:1392`, and `cluster.rs:1689` call `sample_k_twins_mh` (`matching.rs:417`, Metropolis–Hastings reversible weights `min(1, deg(p)/deg(q))`; no `SymmetricHarmonic`) | `StratifiedTwinMatcher`: exact `(chrom, strand, region_class, coding_frame, kmer_code)` strata + `SymmetricHarmonic` reciprocal balance | Explicit local risk-set enumeration (`ChoiceDataset`) with nuisance GLM + offset adjustments (not k-mer twin matching) |
| **Cluster / Group Fallback** | **`scan.rs` SILENTLY falls back** from `groups_by_c` to `10kb_macroblocks` when `< 20` distinct group IDs survive | Explicit block arrays required (`n_blocks >= 4` for `Q1`, `>= dfq + 2` for GLM); no silent group fallback | **Hard `ValueError`** below `20` informative biological groups unless caller explicitly passes `mode="panel_restricted"` (`enforce_group_count_policy`) |
| **Incoherent / Translational Assumptions** | Legacy clipped-Hann `(1/7.5, 1/15.0)` sidebands (`translational.rs`); mouse-calibrated `[105, 195] bp` flank & hardcoded `+GC` core expectation | Unbiased `KM-8` Whittle transfer-kernel-matched power; sign-free `β_GC`; variable `NRL ∈ [145, 220] bp` over `±500 bp` | Fixed-window `147`/`148 bp` conditional choice (no multi-nucleosome array fitting) |
| **Runtime Guard Hygiene** | Compiled Rust (`assert!` inside `dsp.rs` / `scan.rs`) | **0 AST `assert` statements** (strictly `python3 -O` safe) | **0 AST `assert` statements** (strictly `python3 -O` safe) |

---

### 1.1 Coordinate, Parity, Masking-Boundary & Sign Contract

Every coordinate parser and window extractor across `Corduroy`, `pos_lab`, and `choice_lab` obeys the following exact conventions:

1. **Genomic Coordinates:** Strictly **0-based half-open `[start, end)`**. A fragment `[a, b)` has midpoint `(a + b - 1) / 2`. For transcript/feature-oriented coordinates with anchor base `t_0` and strand sign `s ∈ {+1, -1}`, oriented offset is `x = s * (g - t_0)`.
2. **Integer-Base vs Half-Base Bond Anchors (`is_half`):**
   - **Integer-base anchor (`is_half=False`):** Used when the landmark is centered on a single genomic base `center` (e.g., odd-length 9-bp *Mu* TSD, 1-bp dyad, TSS `+1` base, odd-length motif center).
     - Window length: **`2 * hw + 1` bases** (`hw = 73` → `147` bases at `b ∈ {-73, -72, ..., 0, ..., +73}`; genomic slice `[center - hw, center + hw + 1)`).
     - Dinucleotide step axis: **`2 * hw` half-integer steps** at **`t ∈ {-72.5, -71.5, ..., -0.5, +0.5, ..., +72.5}`** (`146` steps for `L = 147`).
   - **Half-base bond anchor (`is_half=True`):** Used when the landmark is an inter-base phosphodiester bond lying at **`center + 0.5`** between 0-based bases `center` (`b = -0.5`) and `center + 1` (`b = +0.5`) — **mandatory for `5'ss` (`exon|GT`) and `3'ss` (`AG|exon`) splice junctions** and even-length TSDs (`4-bp TTAA`, `8-bp Hermes`).
     - Window length: **`2 * hw + 2` bases** (`hw = 73` → `148` bases at `b ∈ {-73.5, -72.5, ..., -0.5, +0.5, ..., +73.5}`; genomic slice `[center - (wb//2 - 1), center + (wb//2) + 1)`, i.e., `[center - 73, center + 75)`).
     - Dinucleotide step axis: **`2 * hw + 1` integer steps** at **`t ∈ {-73, -72, ..., 0, ..., +73}`** (`147` steps for `L = 148`, with step `t = 0` bridging bases `-0.5` and `+0.5` across the bond itself).
   - **Zero base-averaging smoothing:** Dinucleotide channels (`WW-SS`, `TA-AT`, `YR-RY`) are projected natively on the step axis `t` (never `[1, 2, 1]/4` averaged onto bases); mononucleotide `W-S` is projected on the base axis `b` (`choice_lab.projector`; `pos_lab.masking_gls` implements the three dinucleotide step channels plus arbitrary 16-dinucleotide complex templates `w12`).
3. **Complex Projection Sign Convention:**
   - Across `Corduroy` (`dsp.rs:277`), `pos_lab.masking_gls` (`masking_gls.py:393, 427`), and `choice_lab.projector` (`projector.py:848, 928`):
     $$z(f) = \hat{\beta}_{\cos}(f) - i\,\hat{\beta}_{\sin}(f), \qquad \hat{\varphi}(f) = -\operatorname{angle}\bigl(z(f)\bigr)$$
     so a pure cosine wave $y(t) = A\cos(2\pi f t - \varphi)$ yields $\hat{\beta}_{\cos} = A\cos\varphi$, $\hat{\beta}_{\sin} = A\sin\varphi$, $z = A e^{-i\varphi}$, and $\hat{\varphi} = \varphi \pmod{2\pi}$.
   - In `A1`/`A2` phase alignment (`ROADMAP.md` §3 `G0.1` #6), predicted rate phase is $\hat{\varphi}_{\text{pred}} = \hat{\varphi}_{\text{dyad},WW} - \hat{\varphi}_{\text{event-flank},WW} \pmod{2\pi}$ and rotational projection is $A_{\text{rot}} = \operatorname{Re}[\hat{Z}_{\text{rate}}(f_0)\,e^{+i\hat{\varphi}_{\text{pred}}}]$ (unique expected offset `0°`; `180°` fails).
4. **Strand Orientation & RC-Conjugacy:**
   - When `strand == '-'`, extract the genomic window and **reverse-complement it BEFORE applying any oriented asymmetric hole mask** (`choice_lab.projector.project_window`, `extract_window_around_center`).
   - Under any reverse-complement-conjugate 16-dinucleotide weight vector satisfying $w = R \overline{w}$ (where $R$ is the dinucleotide reverse-complement permutation `RC_DINUC_PERM`; canonical real `WW-SS`, `TA-AT`, and `YR-RY` all satisfy $R w = w$ identically—`WW`/`SS` and `YR`/`RY` classes are closed under RC [`CA↔TG, CG↔CG, TA↔TA`; `AC↔GT, AT↔AT, GC↔GC`], while `TA↔TA` and `AT↔AT` are individually palindromic), reverse-complementing a symmetric window conjugates the complex harmonic projection:
     $$z(\text{RC}(x)) = \overline{z(x)} \implies \beta_{\cos} \mapsto +\beta_{\cos}, \quad \beta_{\sin} \mapsto -\beta_{\sin}.$$
5. **Degrees-of-Freedom Polarity Rule (`even_1df` vs `oriented_2df`):**
   - **Unoriented landmarks** (no independent biological polarity): MUST use the **reflection-even 1-df** component `even_1df = beta_cos` (`extract_even_1df`).
   - **Independently polarized landmarks ONLY** (`3'ss`/`5'ss` on transcript strand, Pol III `tRNA`/`5S`/`U6` on transcription sense strand, asymmetric `CTCF`/`Sap1`/`Reb1`/`Abf1` motif strand): may use **`oriented_2df = [beta_cos, beta_sin]`** (`extract_oriented_2df`).
   - **Binding Prohibition:** **NEVER** orient sites by choosing the strand that best fits phase or amplitude; doing so induces Rayleigh selection bias (~`0.886σ`) and breaks null calibration.
6. **CRITICAL Interval-Boundary Convention Differences Across Modules (Zero Off-by-1 Guard):**
   - `pos_lab.masking_gls.holes_to_base_mask(b_coords, holes)`: **half-open `[s_h, e_h)`** (`(b >= s) & (b < e)`).
   - `choice_lab.projector.build_protected_base_mask(..., protected_base_span=(lo, hi))`: **closed inclusive `[lo, hi]`** (`(b >= lo - tol) & (b <= hi + tol)`).
   - `pos_lab.array_fit.build_valid_mask(x_bp, holes=..., closed=True)`: **closed `[a, b]` by default** (`closed=False` switches to half-open).
   - Always verify base inclusion explicitly on a unit-test fixture for both `is_half=False` and `is_half=True` before running any scan.

---

### 1.2 Coherent `A1` & Exact `O(15H)` Multi-Hole Masked GLS (`pos_lab.masking_gls` vs Frozen `Corduroy`)

#### Frozen `Corduroy v1.1.0` (`corduroy.run_mapfree_scan`)
- **Model:** Single-window `L = 147` (`146` steps, `is_half=False`) or `L = 148` (`147` steps, `is_half=True`) DPSS-0 (`NW = 1.0, K = 1`) quadratic-detrended masked GLS (`build_masked_gls_matrix_rs`) on `[1, u, u^2, cos, sin]`, keeping strictly symmetric `|t| > mask_radius` for **`mask_radius ∈ {5, 6, 10, 12, 15}` ONLY**.
- **Channels:** Bundled mouse-ESC H4S47C templates `ww_ss` and `rank12` (`mouse_esc_templates_v1.json`).
- **Matching & Statistics:** Local `1:k_twins` (default `8`) 3-mer/2-mer matching in `[d_min, d_max]` (`[200, 500] bp`, optional fallback to `1500 bp` when `k_eff < 4.0`). Evaluates coherent squared-mean contrast `S1(f)` on `ON = linspace(1/10.6, 1/10.0, 13)` (13 bins) vs `SB = linspace(1/9.0, 1/7.5, 25) ∪ linspace(1/13.5, 1/11.5, 25)` (50 bins), with narrowband selectivity ratio:
  $$R_{\text{nb}}(T) = \frac{\max_{f \in \text{ON}} T(f)}{\max_{f \in \text{SB}} |T(f)|} \ge 2.0, \qquad \Delta_{\text{nb}}(T) = \max_{f \in \text{ON}} T(f) - \max_{f \in \text{SB}} |T(f)| > 0, \qquad p_{\text{FWER}} \le 0.05.$$
- **Hard Limitations for Features 1–3:** Cannot mask asymmetric holes (e.g. `3'ss` Py-tract `[-45.5, +5.5]`), cannot mask wide holes (`tRNA` `[-15, +105]`, `CTCF` `±20`/`±35 bp`), has zero `2/3/6/9 bp` or `[9.0, 10.0]`/`[10.6, 11.5]` competitor bins, has no strand argument on `run_mapfree_scan`, and silently reverts `groups_by_c` to `10kb_macroblocks` when `< 20` groups survive.

#### `pos_lab.masking_gls` (`PrefixSumMultiHoleGLS` & `stft_profile_multi_hole`)
- **Exact `O(15H)` Multi-Hole Solver (`PrefixSumMultiHoleGLS`):**
  - Precomputes cumulative prefix sums of the 15 unique upper-triangular entries of the weighted `5 × 5` Gram matrix $A = \Phi^\top W \Phi$ and noise-covariance matrix $M = \Phi^\top W^2 \Phi$ over basis $\Phi = [1, u, u^2, \cos(2\pi f t), \sin(2\pi f t)]$ with normalized strictly positive taper weights `w` (`taper ∈ {'hann', 'dpss', 'boxcar'}`, default `'hann'` for STFT, `'dpss'` with `nw=1.0` for core windows).
  - For any list of `H` merged disjoint excluded step runs `[(a_h, b_h), ...]`, exact masked $A_u$ and $M_u$ are obtained in **`O(15H)` subtractions** (`_masked_gram_o15h`)—numerically identical (`< 1e-12`) to brute-force `dense_wls_reference`.
  - **Step-Touching Rule (`holes_to_step_mask`):** Drops **every dinucleotide step touching ANY masked base OR any non-ACGT (`N`) base**. Masked steps are completely excluded from $A_u$ and $M_u$, **never zero-filled**.
  - **Exact L2 Gain Normalization (`v_gain`) & Rank/Conditioning Guards:**
    - White-noise output variance of the masked GLS harmonic estimator is $V_{\text{gain}}(f) = \sum_{j \in \{3,4\}} (A_u^{-1} M_u A_u^{-1})_{jj}$ (single row `j=3` at Nyquist `f = 0.5`). Unmasked reference gain is `v_ref`; normalized single-window power is `p_incoh_norm = |z|^2 / v_gain`, with `unbiased_scale = v_gain / v_ref`.
    - Rejects ill-conditioned geometries (`valid_mask = False`, returning `NaN`) whenever: `m_keep < min_steps` (default `15`), retained taper weight `valid_frac < min_valid_frac` (default `0.35`), polynomial block `cond(A[:3,:3]) > 1e10`, or **Schur-complement harmonic Gram condition number `cond_g2 > max_cond_g2` (default `10.0`)** where $G_2 = A_{3:5,3:5} - A_{0:3,3:5}^\top A_{0:3,0:3}^{-1} A_{0:3,3:5}$.
- **Multi-Hole STFT Profiler (`stft_profile_multi_hole`):**
  - Supports `±250 bp` (`half_win=250`) and `±500 bp` (`half_win=550`, `stft_half_w=40.0`, default `5 bp` offset step), global `holes`, and arbitrary **`per_event_holes`** (e.g., per-intron/per-exon opposite splice boundaries or per-gene CDS/tRNA ends), grouping events sharing identical masked step patterns to amortize factorizations.
  - Shifts local window projections back to the shared anchor origin via `z_abs = res.z * exp(-2j * pi * offset * f)`.
  - **Eliminating Self-Noise Bias in Coherent Power:**
    - Event-level debiased coherent power in `stft_profile_multi_hole`: $P_{\text{coh,deb}} = \bigl(|\sum_{i=1}^n z_i|^2 - \sum_{i=1}^n |z_i|^2\bigr) / \bigl(n(n-1)\bigr)$.
    - **Macro-block leave-one-block-out U-statistic** in `pos_lab.array_fit.loo_p_coh_from_blocks(z_blocks, block_weights)`:
      $$\hat{P}_{\text{coh}}^{\text{LOO}}(x) = \frac{\bigl|\sum_b w_b z_b(x)\bigr|^2 - \sum_b |w_b z_b(x)|^2}{\bigl(\sum_b w_b\bigr)^2 - \sum_b w_b^2}$$
      eliminates within-block spatial autocorrelation self-noise bias (crucial whenever events cluster within `10–250 kb` genomic blocks).
  - Optional hole-masked composition channels (`compute_composition=True`, `compute_composition_profiles`): local `gc_profile` and `poly_at_profile` (`poly_run_k = 4` homopolymer `A_4`/`T_4` fraction, `smooth_half_w = 5 bp`), strictly respecting both global `holes` and `per_event_holes`.

---

### 1.3 `KM-8` Whittle Incoherent `10.3 bp` Power & `2/3/6/9 bp` Coding Sentinels (`pos_lab.incoh_power`)

Phase-blind (incoherent) `10.3 bp` power is essential whenever biological anchor jitter (`>= 3–5 bp`) or variable linker spacing decoheres `P_coh`.

- **Why Legacy `(1/7.5, 1/15.0)` Sidebands Fail Catastrophically:**
  - Under colored genomic backgrounds (`1/f`, `1/f^2`, `MA(1)`) combined with central holes (`±20 bp` or wider), different frequencies have different masked transfer kernels $K_k(f) = |H_k(f)|^2$, causing equal-weight subtraction `P(1/10.3) - 0.5*(P(1/7.5) + P(1/15.0))` (`legacy_delta_p_incoh`, tagged `ORACLE_BROKEN_LEGACY`) to leak massive positive bias.
  - **Empirical Real-Genome Proof (`pos_lab_spec_and_calibration.md` §2.4):** On real `DEV` null DNA (`N = 12,000`, `mr = 20 bp` hole `[-19.5, 20.5]`, `stft_half_w = 40 bp`), `ORACLE_BROKEN_LEGACY` blew up to **`+0.03211` (`z = +4.84`, `p = 1.3 × 10^-6`, FAIL)** on Human `DEV` null and **`+0.02185` (`z = +2.96`, FAIL)** on *S. pombe* null, whereas **`KM-8` stayed calibrated** (`+0.00229, z = +0.78` Human; `-0.00012, z = -0.04` *S. pombe*).
- **Exact `KM-8` Transfer-Kernel Matching (`solve_km_sideband_weights`, `solve_km_weights_for_stft`):**
  - Registered sidebands (`get_sideband_freqs("km8")`):
    $$\text{KM8\_SIDEBANDS} = (0.040,\, 0.051,\, 0.062,\, 0.074,\, 0.122,\, 0.140,\, 0.162,\, 0.185)\ \text{bp}^{-1}$$
    (cleanly outside both the `10.3 bp` mainlobe and the `3.0 bp` coding harmonic; `KM6_SIDEBANDS = (0.045, 0.058, 0.073, 0.122, 0.143, 0.170)` also available).
  - Computes exact unit-L2 frequency transfer kernels $K_k(f) = |H_k(f)|^2$ on a 1,024-point midpoint grid $f \in (-0.5, 0.5)$ (`compute_transfer_kernel`), integrates them against the 5-function smooth colored-PSD basis $\phi(f) = \{1,\ \cos(2\pi f),\ \sin(2\pi f),\ |f|^{-1},\ |f|^{-2}\}$ (`white, cos_ma1, sin_ma1, inv_f1, inv_f2`), row-normalizes $B = [b_0, B_{\text{sb}}]$, and solves:
    - **Signed curvature-cancelling weights:** $\alpha_{\text{km}} = B_{\text{sb}}^\top (B_{\text{sb}} B_{\text{sb}}^\top + \lambda I)^{-1} b_0$ (default `ridge = 1e-8`), plus exact unit-sinusoid signal transfer gain `signal_gain_km` $= g_0(f_0) - \alpha_{\text{km}}^\top g_{\text{sb}}(f_0)$.
    - **Nonnegative comparator weights (`alpha_nonneg`):** `nnls` constrained to $\alpha \ge 0$, $\sum_m \alpha_m = 1$ (zero risk of negative denominator, slightly larger curvature mismatch).
- **Conflict C6 Positivity Floor, Jensen Bias & Paired Contrast (`compute_km_incoh_contrast`, `compute_paired_km_log_ratio`, `stft_km_incoh_profile`):**
  - Because signed $\alpha_{\text{km}}$ can contain negative entries, `S_bg_km_raw = sum(alpha_km * P_sb_norm)` is strictly floor-guarded via **Conflict C6**:
    $$S_{\text{bg,km}}^{\text{safe}} = \max\bigl(S_{\text{bg,km}}^{\text{raw}},\ 0.05 \cdot \overline{P}_{\text{sb}},\ \varepsilon\bigr) \quad (\varepsilon = 10^{-30}),$$
    explicitly flagging `bg_floor_triggered` and `p0_invalid_triggered` (`NaN`/`±inf`/`<= 0`).
  - Reports both **unbiased linear excess** `km_linear` (prefer for primary linear aggregation) and **scale-invariant log-ratio** `km_log_ratio = log(P0_norm / S_bg_km_safe)` + paired `q_km_log = km_log_ratio(ev) - km_log_ratio(twin)` (`compute_paired_km_log_ratio`), alongside the 2nd-order **Jensen bias diagnostic** `jensen_log_bias_est` $\approx \tfrac{1}{2}(\operatorname{Var}(S_{\text{bg}})/S_{\text{bg}}^2 - \operatorname{Var}(P_0)/P_0^2)$ or $\tfrac{1}{2}(\|\alpha_{\text{km}}\|_2^2 - 1) / N_{\text{eff}}$.
  - **Operational Limitation with `per_event_holes`:** In `stft_km_incoh_profile`, `solve_km_weights_for_stft` computes weights for the shared `holes` mask only; when `per_event_holes` varies strongly across events (e.g., variable CDS/exon lengths), verify transfer-kernel equivalence or bin events by mask geometry before aggregating (`BLUEPRINT_TIER1_T_TSS.md` §4.2).
- **`2 / 3 / 6 / 9 bp` Coding & Repeat Sentinels (`compute_coding_sentinel`) & Nyquist `2.0 bp` Parity Rule:**
  - Evaluates `CODING_SENTINEL_PERIODS_BP = (2.0, 3.0, 6.0, 9.0)` bp (`CODING_SENTINEL_FREQS = (1/2, 1/3, 1/6, 1/9)`), returning `ratios = p_sentinel / max(p_f0, eps)`, `coding_sentinel_ratio = max(ratios)`, `coding_3bp_ratio`, and `flagged_coding_or_repeat` (`>= 1.5`).
  - **Exact Nyquist `2.0 bp` (`f = 0.5 bp^-1`) Parity Rule:** At `f = 0.5`, $\cos(\pi t)$ and $\sin(\pi t)$ are never simultaneously nonzero on a unit-spaced grid (`(-1)^step_idx` provides **1 identifiable real column**, expected GLS rank `4`, not `5`):
    - On **`is_half=False`** (half-integer step coords `t = ±0.5, ±1.5, ...`): **`cos(π t) ≡ 0`** identically (`nyquist_use_sin = True` in `masking_gls.py`; `nyquist_parity = "odd"` in `choice_lab/projector.py`). Thus `beta_cos` (`even_1df`) is structurally `0` at `2.0 bp`, and ONLY `beta_sin` (`Im(z)`) carries the `2.0 bp` alternating signal!
    - On **`is_half=True`** (integer step coords `t = 0, ±1, ±2, ...`, e.g., `5'ss`/`3'ss` splice bonds): **`sin(π t) ≡ 0`** identically (`nyquist_use_sin = False`; `nyquist_parity = "even"`). Thus `beta_sin` is structurally `0` at `2.0 bp`, and `beta_cos` (`Re(z)`, `even_1df`) carries the full `2.0 bp` signal!

---

### 1.4 Variable-`NRL` (`145–220 bp`) `Q1–Q4` Array Fitting & `C_gyre` Linker Quantization (`pos_lab.array_fit`)

Built to be strictly clade-agnostic across the Tree of Life (solving the mouse-only `[105, 195] bp` flank & hardcoded `+GC = core` bugs demonstrated by `oracle_broken_mouse_legacy`):

1. **`PositioningProfiles` & `profiles_from_stft_km`:** Wraps `stft_km_incoh_profile` (with optional twin subtraction and macro-block aggregation) into `x_bp`, `valid_mask`, `holes`, `p_coh`, `q_incoh`, `z_coh`, `delta_gc`, `delta_poly_at`, plus their `*_blocks` arrays.
2. **`evaluate_q1_adaptive` (NRL-Scaled Core vs Linker Contrast):**
   - Scales bands automatically to target `nrl_bp` (`compute_adaptive_bands`): `core = [-40, +40] bp`, `trough_linker = [0.5*NRL - 15, 0.5*NRL + 15] bp`, `neighbor_core = [NRL - 25, NRL + 25] bp`.
   - Computes macro-block (`n_blocks >= 4`) shared-sign-flip FWER `p_fwer` across all active channels and 95% block-bootstrap CIs; classifies `status ∈ {ROTATIONAL_CORE_ENRICHED, LINKER_NFR_ENRICHED, COMPOSITIONAL_ONLY, NULL_FLAT}` and sign-free `gc_core_sign ∈ {GC_RICH_CORE, AT_RICH_CORE, FLAT, UNAVAILABLE}`.
3. **`evaluate_q2_q3_array` (`±500 bp` Kornberg–Stryer Damped Array Comb):**
   - Fits the template-free damped comb (`kornberg_stryer_comb`):
     $$E(x;\, d, \text{NRL}, \gamma, \sigma_{\text{step}}) = \sum_{k} \gamma^{|k|} \exp\!\left(-\frac{(x - d - k\,\text{NRL})^2}{2(\sigma_0^2 + |k|\,\sigma_{\text{step}}^2)}\right),$$
     with `NRL ∈ [145, 220] bp`, `γ ∈ [0, 1]`, `σ_step ∈ [0, 35] bp`, `σ_0 = 42 bp`. Rotational channels enforce `β >= 0`, while **`delta_gc` and `delta_poly_at` fit unconstrained signed `β`** (handling both `+GC` cores like Human MNase `+3.63%` / *S. cerevisiae* H3Q85C and `-GC` / `AT_RICH_CORE` like *S. pombe* `-6.12%` and Human H4S47C `-0.0276` without anti-alignment!).
   - **Critical Channel & Caller Contract (`array_fit.py:257–272`):** Because neighbor-nucleosome linkers vary by `±5–15 bp`, coherent `p_coh` decoheres rapidly beyond `k = 0` (`γ_coh ≈ 0`), whereas phase-blind `q_incoh`, `delta_gc`, and `delta_poly_at` retain the full array (`γ = 0.62–0.91` on real H4S47C maps). **Important API behavior:** `_collect_fit_channels` inside `evaluate_q2_q3_array` **automatically includes `p_coh` (weight `1.0`) whenever `p_coh`, `p_coh_blocks`, or `z_coh_blocks` is populated on the input `PositioningProfiles`**. Therefore, callers MUST construct a separate phase-blind `PositioningProfiles` (omitting `p_coh`/`p_coh_blocks`/`z_coh`/`z_coh_blocks`, as in `calibrate_physical_dyads.py:275–283`) before calling `evaluate_q2_q3_array`, and invoke `cross_gyre_coherence(z_coh_blocks, x_bp, ...)` separately (since omitting `z_coh_blocks` leaves `ArrayFitResult.cross_gyre = None`).
   - **Strict `RESOLVED` vs `UNRESOLVED` Gates:**
     - `Q2` (`d_hat_bp`): `p_array_perm <= 0.05`, rotational `β > 0` & `r2 >= 0.5*r2_min`, `r2_joint >= 0.20`, `profile_snr >= 3.0`, and `d_ci95` width `<= 40.0 bp`.
     - `Q3` (`nrl_hat_bp`): `Q2` resolved AND `gamma_hat >= 0.15`, `r2_joint - r2_single_peak >= 0.04` (must beat single-peak null!), and `nrl_ci95` width `<= 30.0 bp`.
   - **Real H4S47C Calibration Proof (`pos_lab_spec_and_calibration.md` §2.2–§2.4):** Resolves strictly non-overlapping `NRL` 95% CIs across *S. pombe* (`152.8 [150.4, 154.5] bp`), *S. cerevisiae* (`177.3 [170.0, 184.0] bp`), and Human `GSE296340` (`192.7 [188.1, 201.2] bp`), tracks planted `+25/+50/+75/+95 bp` shifts accurately, returns `UNRESOLVED` on all real-genome `DEV` nulls, and contrasts sharply with `oracle_broken_mouse_legacy` which anti-aligns *S. pombe* by `+86.0 bp` and flips `Q1` to `LINKER_NFR_ENRICHED`.
4. **`fit_tss_dual_barrier` (Two-Sided Asymmetric Barrier Arrays):**
   - Fits independent downstream (`+1, +2, ...` at `d_plus1 + k*NRL`, `d_plus1 ∈ [20, 160] bp`, `γ_+`) and upstream (`-1, -2, ...` at `d_minus1 - k*NRL`, `d_minus1 ∈ [-250, -60] bp`, `γ_-`) arrays with default `promoter_hole = (-35.0, +10.0)` and unconstrained `gc_beta_plus`, `gc_beta_minus`.
   - **Two Caveats for `Astra`:** (a) `nfr_width_bp = (d_plus1 - d_minus1) - 147.0` is a **nominal edge gap** under one 147-bp footprint convention, NOT a direct nucleosome-depletion occupancy measurement; (b) in the current prototype, `RESOLVED` checks `d_plus1` CI width (`<= 35 bp`) and `NRL` CI width (`<= 30 bp`) plus a downstream-only permutation grid—any claim on the upstream `-1` array MUST additionally require a separate `d_minus1` CI stability check and matched upstream null (`BLUEPRINT_TIER1_T_TSS.md` §4.2).
5. **`evaluate_q4_shl_deconvolution` (Unoriented Symmetric `C2` SHL Deconvolution):**
   - Deconvolves symmetric coherent `z_coh` + 2-component NNLS envelope (`q_incoh`, `delta_gc`) over `s ∈ [0, 75] bp` into `{IDENTIFIABLE_SHL, DYAD_CENTERED, UNRESOLVED_JITTER, UNRESOLVED}`.
   - **Biophysical Baseline Caveat (`pos_lab_spec_and_calibration.md` §3 #2):** On true `H4S47C` chemical dyads, `WW-SS` rotational amplitude peaks on the outer histone gyres (`SHL ±2.5 to ±4.5`) and dips at `SHL 0`, causing `Q4` to return **`s_hat ≈ 30–35 bp`** (`32.0 bp` in *S. cerevisiae*, `34.0 bp` in Human `GSE296340`, `27.0 bp` wide CI in *S. pombe*). Treat `s ≈ 30–35 bp` as the **dyad-centered outer-gyre baseline**, NOT an off-dyad binding shift!
6. **`cross_gyre_coherence` (`C_gyre(Δ)` Linker Quantization Test):**
   - Computes leave-one-block-out spatial cross-correlation of `z_blocks` across lag $\Delta \in [\text{NRL}_{\min}, \text{NRL}_{\max}]$:
     $$C_{\text{gyre}}(\Delta) = \frac{\sum_{x} \bigl[\sum_{b \neq b'} z_b(x)\,\overline{z_{b'}(x+\Delta)}\bigr]}{\sum_{x} \bigl[\sum_{b \neq b'} |z_b(x)|\,|z_{b'}(x+\Delta)|\bigr]}.$$
   - Returns `peak_abs_c_gyre`, `peak_delta_bp`, and **`phase_jump_deg`**: **`0°`** corresponds to **`10n` integer-turn linker quantization** (adjacent nucleosomes in rotational register), whereas **`±180°`** corresponds to **`10n + 5` half-turn linker quantization** (adjacent nucleosomes anti-phase).

---

### 1.5 `A2` Split-Flank Complex CCA Self-Calibration (`pos_lab.self_calibrate`)

- **Public API:** `calibrate_template_from_fasta`, `calibrate_template_from_windows`, `evaluate_templates_on_windows`, `apply_rc_gauge_fix`, `rc_conjugacy_error`.
- **Method:** Strictly **event-blind** streaming reservoir (`< 200 MB` RAM, Chan parallel covariance merging) over clean exon/repeat-masked disjoint genomic windows (`window_len = 147`, `stride_bp >= 147`, `gap_bp >= 12` enforced, default **`gap_bp = 30`**). Computes left/right quadratic-detrended DPSS-0 complex GLS projections $(Z_L, Z_R) \in \mathbb{C}^{16}$ at $f_0 = 1/10.3$ and 8 sidebands (`[7.5, 9.0]` & `[11.5, 13.5]`), pools Hermitian cross- and within-flank covariances with exact RC symmetry, whitens to rank `<= 12`, subtracts mean sideband cross-covariance, solves top eigenvector $w_{\text{CCA}}$, applies **exact RC-conjugacy gauge rotation** $\phi_0 = \tfrac{1}{2}\arg(w^\top R w)$ + sign alignment to `V_WW_SS` (**`rc_max_err == 0.0`**), and applies **Marchenko–Pastur / BBP Empirical-Bayes shrinkage** toward canonical `WW-SS`:
  $$\rho_{\text{edge}} = \max\!\left(\sqrt{\frac{r_{\text{eff}}}{N}},\ \gamma_{\text{sb,med}}\right), \qquad \alpha_{\text{EB}} = \frac{\max(\rho_1 - \rho_{\text{edge}}, 0)^2}{\max(\rho_1 - \rho_{\text{edge}}, 0)^2 + (\kappa\,\rho_{\text{edge}})^2} \quad (\kappa = 0.6).$$
  Status thresholds on `bbp_excess_ratio = rho_1 / rho_edge`: `< 1.25` → `NO_GENOME_PERIODICITY`; `[1.25, 1.80)` → `SHRUNK_TO_WW_SS`; `>= 1.80` → `CLADE_CALIBRATED`.
- **Empirical Calibration Fact (`pos_lab_spec_and_calibration.md` §2.5):** On unanchored whole-genome tiles in *S. pombe* (`BBP = 0.84, α_EB = 0.000`), *S. cerevisiae* (`BBP = 1.13, α_EB = 0.044`), and Human (`BBP = 0.92, α_EB = 0.000`), genome-wide `BBP <= 1.13`, so `w_eb` shrinks cleanly onto canonical `WW-SS` and prevents raw-CCA overfitting (`r_cca < r_ww_ss` on disjoint chromosomes in *S. cerevisiae* and Human).
- **Strict Non-Leakage Rule:** Any species-adapted template MUST be trained and frozen strictly on **disjoint non-evaluation `DEV` sequence** (excluding evaluation loci, repeats, and coding exons; **ZERO `VAULT_FINAL` adaptation**).

---

### 1.6 `A3` Equivalence Bounds, Fieller Circular CIs & Stratified Twin Matching (`pos_lab.inference_bounds`)

1. **Equivalence Bounds (`tost_equivalence_1df`, `disk_tost_equivalence`, `tost_equivalence`):**
   - **1-df Schuirmann TOST** (`tost_equivalence_1df`): tests $H_0: |\beta| \ge \delta_{\text{eq}}$ vs $H_1: |\beta| < \delta_{\text{eq}}$, returning `p_tost`, `r_upper_95 = |β| + q_95 * se`, `mde_80`, and `debiased_norm`.
   - **2-df Berger IUT Disk TOST** (`disk_tost_equivalence`): tests $H_0: \|\theta\|_2 \ge \delta_{\text{eq}}$ vs $H_1: \|\theta\|_2 < \delta_{\text{eq}}$ across all angles $\phi \in [0, 2\pi)$ via bounded polishing on the directional projections $u(\phi)^\top \hat{\theta} + q_{95} \sqrt{u(\phi)^\top \hat{\Sigma} u(\phi)}$. Certifies **`BELOW_MARGIN`** (`equivalent_below_delta = True`, `r_upper_95 < delta_eq`, `p_tost < alpha`) cleanly separated from **`UNRESOLVED`** (`r_upper_95 >= delta_eq`).
   - *Real `DEV` null proof:* On *S. pombe*, *S. cerevisiae*, and Human `DEV` nulls, `R_u95 ∈ [0.0035, 0.0082] << δ_eq = 0.015` (`p <= 7.1 × 10^-5`).
   - *Crucial Limitation:* A certified null coherent disk (`||E[z]|| < δ_eq`) does **not** rule out strong incoherent phasing or opposite-phase subpopulations cancelling in the mean; always bound `Q_incoh` and OOF predictive gain separately.
2. **Cholesky-Whitened Fieller Circular Phase CIs (`fieller_phase_ci`, `angle_in_circular_ci`):**
   - Whitens $\hat{\theta}_w = L^{-1}\hat{\theta}$ ($\hat{\Sigma} = L L^\top$) and compares $T^2 = \|\hat{\theta}_w\|_2^2$ against the **50:50 $\bar{F}$ mixture critical value** (`method="fbar"`: $0.5\,P(\chi^2_1 > c) + 0.5\,P(\chi^2_2 > c) = \alpha$, or exact finite-`df` $F$-mixture; `method="hotelling"` also supported).
   - **Automatic Unidentifiability Guard:** Whenever the origin `0` lies inside the confidence ellipse ($T^2 \le c$), returns `phase_identifiable = False` and **`ci = [-180.0°, +180.0°]` (`width_deg = 360.0°`)**—preventing illusory phase CIs on weak/null signals.
3. **Stratified Reciprocal-Balance Twin Matcher (`StratifiedTwinMatcher`):**
   - `match_local_band` and `match_graph`: stratifies exactly on **`(chrom_ids, strand_key, region_class, coding_frame, kmer_code)`** where `region_class ∈ {"5UTR", "CDS", "intron", "intergenic"}` and `coding_frame ∈ {"noncoding", "f0", "f1", "f2"}`.
   - `strand_mode = "both_strands_oriented"` applies `np.conj` to `-`-strand complex features before matching across strands (also supports `"same_strand"` and `"unoriented"`).
   - **Exact Edge Reciprocal Balance (`max_reciprocal_balance_err`):** Uses `edge_weight_mode = "symmetric_harmonic"`, multiplying each directed event-to-twin edge `(i -> j)` by $m_{ij} = \frac{2 d_i \pi_j}{d_i \pi_j + d_j \pi_i}$ (so net edge weight $\frac{\pi_i}{d_i} m_{ij} = \frac{2 \pi_i \pi_j}{d_i \pi_j + d_j \pi_i}$, reducing to $w_{ij} = \frac{2}{d_i + d_j}$ under equal exposures $\pi_i = \pi_j$ — exact detailed balance $\pi_i q_{ij} m_{ij} \equiv \pi_j q_{ji} m_{ji}$ eliminating local-density degree bias; `metropolis_hastings` also supported). Reports `kish_neff` and block-clustered covariance `block_cov`.

---

### 1.7 Conditional Site-Choice, `91`-Rival Frequency Grid & Two-Way CGM Inference (`choice_lab` + `pos_lab.inference_bounds`)

1. **Exact `91`-Frequency `CompetitorGrid` (`choice_lab.projector.build_competitor_grid`):**
   - Eliminates every unsampled gap in frozen `Corduroy` by spanning:
     - **Target band (`14` frequencies, `target_band_mask`):** `linspace(1/10.6, 1/10.0, 13)` (13 bins) **plus exact `F0_TARGET = 1/10.3 bp^-1`** (distinct from bin 6 `0.5*(1/10.6 + 1/10.0) = 0.097170` by `-8.24 × 10^-5 bp^-1`).
     - **Off-band rivals (`77` frequencies, `offband_rival_mask`):** `25` high-SB `[7.5, 9.0]` + `25` low-SB `[11.5, 13.5]` + `11` interior gap `(9.0, 10.0)` + `11` interior gap `(10.6, 11.5)` + `3` additional coding harmonics `{6.0, 3.0, 2.0}` bp (`9.0` already in SB) + `2` additional comb harmonics `{15.0, 30.0}` bp (`10.0` already in target) → **`14 + 77 = 91` total frequencies**.
     - **Parity note:** On `is_half=False` (half-integer step coords), `2.0 bp` is zero in `even_1df`, yielding **`76` live 1-df off-band rivals**; on `is_half=True` (integer step coords, e.g., splice bonds) or with `oriented_2df`, all **`77` off-band rivals** are live.
   - `BatchProjector` caches cropped-DPSS (`NW = 1.0, K = 1`) pseudo-inverses by exact support mask (fast BLAS GEMM on canonical windows; automatic per-mask SVD fallback for `N`/edge-cropped windows). `project_ambiguous_offsets` propagates discrete anchor-offset distributions `{(d_k, p_k)}` while masking the **genomic union of protected bases across all active offsets** so no protected motif base leaks under any shifted window.
2. **Exact Conditional Subset Likelihood & Fit-Null-Once Scanner (`choice_lab.likelihood`):**
   - `ChoiceDataset` + `conditional_bernoulli_state`: exact conditional independent Bernoulli subset log-likelihood for risk sets of `m` callable candidates with `k = |S|` observed events:
     $$\log P(S \mid k) = \sum_{j \in S} \eta_j - \log\!\left([u^k]\prod_{j=1}^m (1 + u\,e^{\eta_j})\right),$$
     evaluated in shift-invariant log-space DP in **`O(m · min(k, m - k))`** time with exact matrix-free Fisher products $W_s Z = \nabla^2 A_k(\eta)\,Z$ via forward-over-reverse DP differentiation (`zero` $m \times m$ allocations; `conditional_multinomial_state` also provided for repeated-count checks).
   - `FitNullOnceScanner`: fits `[X_nuisance]` ONCE (`fit_conditional_choice`), verifies immutable SHA256 `support_fingerprint` (fixed candidates, offsets, weights across all 91 frequencies), orthogonalizes each $Z_f$ in the fitted $W$ metric (`orthogonalize_in_w_metric`), and reports `least_retained_info_fraction` $= \lambda_{\min}(I_{zz}^{-1/2} I_{\text{res}} I_{zz}^{-1/2})$.
   - **Hard Interaction Guard:** `FitNullOnceScanner.scan_frequency(..., term_type="interaction")` **raises `ValueError`** — testing any `condition/tissue × phase` interaction requires calling `scan_interaction_with_per_freq_main_effect` to refit `[X_nuisance, Z_main(f)]` at each frequency. Effect sizes and `ΔLL` MUST come from actual refits (`fit_effect_from_model`, `benchmark_score_vs_refit`), never from score magnitudes.
3. **Overdispersed GLM 91-Freq Score Scanner (`pos_lab.inference_bounds.fit_overdispersed_null_and_scan_91freq`):**
   - Fits a nuisance-only **Quasi-Binomial**, **Beta-Binomial**, or **Negative-Binomial (`NB2`)** GLM once, Neyman–Rao orthogonalizes all 91 `CompetitorGrid` frequencies (1-df or 2-df complex) against `x_nuisance`, and returns model & block-clustered sandwich statistics, studentized wild-sign-flip `p_fwer_on`, optional exact `f0` LRT, `r_nb_ratio`, and exponential-bootstrap simultaneous margin `rival_margin_lower_95` (`simultaneous_beats_offband`).
4. **3-Model `100-kb` Buffered-Block CV, Two-Way CGM & Simultaneous Specificity (`choice_lab.clustered_cv`):**
   - `assign_buffered_block_folds(..., n_folds=5, buffer_bp=100_000.0, linkage_ids=...)`: holds entire blocks and linked paralogs/overlaps together across all samples with strict spatial embargo `|coord_train - coord_val| > buffer_bp` on every contig (`_verify_cv_fold_separation`).
   - `run_three_model_cv` (in-fold `InFoldStandardizer` + inner-CV ridge tuning; **zero validation leakage**):
     - **Model 1 (`X_nuisance`):** Must include **`AGENTS.md` Rule 8 / `ROADMAP.md` §2 mandatory baseline** — link-transformed full-window additive nuisances + exact **12-feature composition-cubic** (`GC_frac`, `G_count`, `A_count`, `distinct_3mer_count`, each expanded to degrees `1, 2, 3`, spanning `GC%`/`AT%`/base counts/3-mer diversity without `GC+AT=1` collinearity).
     - **Model 2 (`[X_nuisance, Z_target]`):** Adds fixed masked `1/10.3 bp^-1` flank score (1-df or 2-df). Primary proper score: paired OOF `ΔLL` per informative event (`delta_ll_per_event_m2_vs_m1`).
     - **Model 3 (`[X_nuisance, X_pos_flank]`):** Strictly regularized (`l2_pos > 0`) free-position additive flank model over the identical unmasked span. **`validate_model3_design` raises `ValueError` for `l2_pos <= 0` OR `include_harmonic_jointly=True` — NEVER fit saturated positional bases jointly with `WW-SS` harmonics** (exact collinearity renders the harmonic unidentified).
   - **Two-Way Cameron–Gelbach–Miller (`CGM`) Variance & `< 20` Group Guard (`two_way_sandwich_covariance`, `enforce_group_count_policy`, `paired_oof_two_way_inference`):**
     - Filters to active informative risk sets **before** counting groups/blocks/cells (`n_plants`, `n_blocks`, `n_cells`) and Kish effective group count `n_plants_eff`.
     - Computes `V_2way_raw = V_plant + V_block - V_cell` and reports raw eigenvalues honestly (NEVER silently PSD-clips; non-PD raw variance refuses to assign a direction in `joint_signed_confidence_region`).
     - **Hard `< 20` Group Guard:** Raises `ValueError` in `mode="population"` when fewer than `20` informative biological groups (species/strains/plants/donors) survive; caller MUST explicitly pass `mode="panel_restricted"` and report restricted scope. Emits an explicit imbalance warning whenever `n_plants_eff < 15` or `< 0.5 * n_plants`. Uses independent block-flip, independent plant-flip, and block-bootstrap checks (NEVER product wild weights `s_g * s_b`).
   - **Honest Simultaneous Specificity (`simultaneous_specificity_test`):** Re-selects $\max_{f \in \text{offband}} \text{gain}(f)$ inside **EVERY** shared cluster-bootstrap resample (percentile + studentized on blocks, plus plant bootstrap & two-way CGM in `mode="population"`), requiring the simultaneous lower bound on $\text{gain}(1/10.3) - \max_{f \in \text{offband}} \text{gain}(f)$ to be **strictly `> 0`**.

---

## 2. Mandatory Hole-Mask Radii & Spatial Buffer Contracts for Features 1–3

### Universal Step-Dropping Contract (Applies to All Three Features)
1. Express every protected genomic motif/feature in **oriented base coordinates** relative to the anchor (`b ∈ {-hw..+hw}` for `is_half=False`; `b ∈ {-hw-0.5..+hw+0.5}` for `is_half=True`).
2. Convert base mask to step mask via **`holes_to_base_mask` → `holes_to_step_mask`** (or `build_protected_base_mask` → `build_step_valid_mask`), which **drops BOTH incident dinucleotide steps touching any masked base or any `N`/ambiguous base**.
3. **NEVER zero-fill masked bases or steps** inside a window without excluding them from the GLS Gram matrix $A_u$ and transfer kernel $K_k(f)$: zero-filling attenuates true signal unevenly across offsets, breaks mask-invariance tests (mutating masked bases MUST change every output by `0.0`), and induces false spectral sideband curvature.
4. Track per-offset `valid_event_counts`, `valid_frac`, and `cond_g2` (`<= 10.0` in `masking_gls`); suppress any offset or `Q3` side where valid unmasked support collapses.

### 2.1 Feature 1 — Splice Junctions (`5'ss` & `3'ss`)
- **Anchor & Parity (`is_half=True`, `oriented_2df` on transcript strand):**
  - Anchor strictly at the exon–intron phosphodiester bond (`b = -0.5` = last base upstream of bond; `b = +0.5` = first base downstream of bond; integer step `t = 0` spans the junction itself).
  - **`5'ss` (`exon|GT`):** `b < 0` is exonic; `b > 0` is intronic (`b = +0.5, +1.5` = canonical `G, T`).
  - **`3'ss` (`AG|exon`):** `b < 0` is intronic (`b = -1.5, -0.5` = canonical `A, G`); `b > 0` is exonic.
- **Mandatory Core Holes (in oriented base coordinates; verify closed vs half-open API!):**
  - **`5'ss` (`exon|GT`):** Mandatory mask **`[-5.5, +15.5] bp`** covering exon end (`-3..-1`), consensus donor (`+1..+6`), and U1 snRNA / U6 interaction halo (`+7..+15`). Mandatory wide sensitivity mask: **`[-10.5, +20.5] bp`**.
  - **`3'ss` (`AG|exon`):** Mandatory asymmetric mask **`[-45.5, +5.5] bp`** covering the **polypyrimidine tract (`Py`-tract, roughly `[-35, -3]` — a massive directional `WW/SS` & `Y/R` step block that otherwise rings catastrophically across `10.3 bp`)**, metazoan/plant branchpoint (`A` at `-18..-40`), and `YAG|` acceptor + immediate exonic splice bases (`+1..+5`). In **budding yeasts (`TACTAAC`, `-20..-65`) and `U12`/long-branchpoint clades**, widen to **`[-65.5, +5.5] bp`** (or mask exact per-intron annotated branchpoint `±10 bp` via `per_event_holes`).
- **Opposite-Junction, Coding & TSS/TES Buffers:**
  - **Opposite splice site protection:** Either restrict primary analysis to **internal exons `>= 300 bp` AND introns `>= 300 bp`** (**`>= 550 bp`** for `±500 bp` `Q2/Q3` array scans) **OR** supply exact **`per_event_holes`** masking every base at and beyond the opposite splice boundary (plus its own `5'ss`/`3'ss` motif halo!). Never let an adjacent `80–150 bp` exon's opposite splice site sit unmasked inside the scoring window (a classic self-confirming boundary artefact).
  - **TSS / TES isolation:** Enforce **`> 500 bp` buffer from any Pol II TSS or TES / poly-A cleavage site** (excluding first/last exons whose boundaries are dominated by TSS `+1` nucleosomes or poly-A `AAUAAA`/U-rich blocks).
  - **Mandatory Split-Flank Stratification:** Evaluate **intronic-only flanks** separately from **exonic-only flanks** (`per_event_holes` masking the opposite side), so exonic `3.00 bp` coding periodicity and ESEs can never contaminate or rescue an intronic claim (Trap 1).

### 2.2 Feature 2 — Pol III Transcribed Genes (`tRNA`, `5S rRNA`, `U6 snRNA`)
- **Anchor & Parity (`oriented_2df` strictly on Pol III sense strand):**
  - **Precursor vs Mature Start Rule:** Standard `tRNAscan-SE` coordinates mark the **mature RNase P-cleaved 5' end**, NOT the true Pol III transcription initiation site (which lies **`5–15 bp` upstream** inside the 5' leader!). Never assume mature `+1` is the Pol III TSS.
- **Mandatory Core Holes (relative to mature 5' start unless promoter-anchored):**
  - **`tRNA` (Type-2 internal Box A/B promoter):** Must mask `5–15 bp` 5' RNase P leader + `~73–90 bp` cloverleaf body (plus variable anticodon intron!) + 3' trailer + `poly-T` terminator → mandatory hole **`[-15, +105] bp`** (or exact per-gene `[5'_leader - 15, polyT_end + 10]` via `per_event_holes` for intron-containing tRNAs). In **TATA-dependent tRNA clades** (*S. pombe*, land plants, *Entamoeba*, etc., with upstream TATA at `-35..-25`), widen upstream bound to **`[-45, +105] bp`**.
  - **`U6 snRNA` (Type-3 external promoter — strictly separate from `tRNA`/`5S`!):** External `PSE`/`USE` (`-65..-45`) + `TATA` (`-30..-25`) + full `~107 bp` `U6` body + `poly-T` terminator → mandatory hole **`[-80, +120] bp`**.
  - **`5S rRNA` (Type-1 internal `ICR` Box A/IE/C):** `~120 bp` conserved body + leader + `poly-T` terminator → mandatory hole **`[-15, +135] bp`**.
- **Isolation & Repeat Exclusions:**
  - Enforce **`>= 1,000 bp` isolation** from any other Pol III gene, rDNA repeat, Pol III-homing TE scar (`Ty1`/`Ty3` in yeasts, `TRE` in *Dictyostelium*, etc.), or Pol II TSS.
  - Exclude SINEs, tRNA-derived pseudogenes (unless explicitly isolated as a Trap-3 knockout arm), and **tandem `5S rDNA` arrays** (`5S` is admissible in **dispersed single-copy clades ONLY**, `>= 1,000 bp` inter-copy spacing — tandem `5S` repeat units directly alias into `Q2/Q3` array peaks).

### 2.3 Feature 3 — Chromatin Insulators & Barrier Factors (`CTCF`, Insect Insulators, Fungal GRFs)
- **Anchor & Parity (`is_half=False`/`True` per motif parity; `oriented_2df` ONLY on asymmetric motif strand):**
  - Use **`oriented_2df`** only for intrinsically asymmetric motifs (`CTCF`, `Sap1`, `Reb1`, `Abf1`, `BEAF-32`, `Su(Hw)`, `M1BP`); fall back to **`even_1df`** for any palindromic or unoriented binding site.
- **Mandatory Core + Cofactor / Methylation-Halo Holes:**
  - Primary mask: **`[-20, +20] bp`** covering the core recognition motif (e.g., `19 bp` core `CTCF` plus flanking `U`/`D` ZF1–ZF11 modules spanning up to `~35–40 bp` total), immediate `mCpG` (`C→T` deamination) hotspot halo, and bound cofactor bases.
  - Mandatory wide sensitivity mask: **`[-35, +35] bp`** to test robustness against extended `U`/`D` modules, wide CpG-island decay gradients, and multi-factor footprints.
- **Promoter & Microsatellite Exclusions:**
  - **Mandatory Pol II TSS Buffer (`> 500–1,000 bp`):** Promoter-proximal `CTCF`, `BEAF-32`, `M1BP`, `Reb1`, and `Abf1` sit directly at Pol II NFR edges; without a strict `> 500–1,000 bp` TSS buffer, Feature 3 merely re-measures `Exp T-TSS` `+1/-1` arrays!
  - **Microsatellite-Motif Ban:** Strictly exclude dinucleotide/trinucleotide microsatellite-binding factors such as **`GAF` / Trl (`(GA)_n` repeats)** whose low-complexity target motif injects extreme `2.0 bp` (`YR-RY`/`W-S`) harmonic leakage across arbitrary flanks.

### 2.4 Feature 1–3 Hole-Mask & Buffer Quick-Reference Table

| Feature & Subtype | Anchor & Parity | Orientation / DoF | Mandatory Primary Hole (`bp` around anchor) | Mandatory Sensitivity / Clade-Specific Hole | Required Spatial Buffers & Exclusions |
|---|---|---|---|---|---|
| **F1 · `5'ss` (`exon\|GT`)** | Bond `center+0.5` (`is_half=True`) | Transcript strand (`oriented_2df`) | **`[-5.5, +15.5]`** | **`[-10.5, +20.5]`** | Exon & intron `>= 300 bp` (`>= 550` for `Q2/Q3`) OR `per_event_holes` past opposite junction; `> 500 bp` from TSS/TES; split intronic vs exonic flanks |
| **F1 · `3'ss` (`AG\|exon`)** | Bond `center+0.5` (`is_half=True`) | Transcript strand (`oriented_2df`) | **`[-45.5, +5.5]`** *(Py-tract + BP + YAG)* | **`[-65.5, +5.5]`** *(yeasts `TACTAAC` / `U12`)* | Same opposite-junction, `> 500 bp` TSS/TES buffer, and intronic-vs-exonic flank split |
| **F2 · `tRNA`** | Mature 5' start (or mapped Pol III `+1`) | Pol III sense (`oriented_2df`) | **`[-15, +105]`** *(or `[5'ldr-15, polyT+10]`)* | **`[-45, +105]`** *(TATA-tRNA clades: *S. pombe*, plants)* | `>= 1,000 bp` from any Pol III gene, rDNA, `Ty1`/`Ty3`/`TRE` homing scar, or Pol II TSS; exclude SINEs & pseudogenes (except Trap-3 KO arm) |
| **F2 · `U6 snRNA`** | Mature/TSS `+1` (separate Type-3 arm) | Pol III sense (`oriented_2df`) | **`[-80, +120]`** *(PSE/USE + TATA + body + poly-T)* | Per-gene `[PSE_start-15, polyT+10]` | `>= 1,000 bp` isolation; never pool with Type-1/Type-2 (`5S`/`tRNA`) |
| **F2 · `5S rRNA`** | Mature `+1` (**dispersed single-copy ONLY**) | Pol III sense (`oriented_2df`) | **`[-15, +135]`** | Per-gene `[-25, polyT+15]` | **`>= 1,000 bp` inter-copy spacing**; **tandem `5S` arrays strictly forbidden** |
| **F3 · `CTCF` / Insulators / GRFs** | Motif center (`is_half` by motif length) | Asymmetric motif (`oriented_2df`; `even_1df` if palindromic) | **`[-20, +20]`** *(core + U/D + CpG halo)* | **`[-35, +35]`** *(CpG-decay / wide cofactor)* | **`> 500–1,000 bp` from any Pol II TSS**; **ban microsatellite factors (`GAF` `(GA)_n`)**; `umap k50 == 1.0` + repeat-matched controls |

---

## 3. The 5 Deadly Statistical, Spectral & Causal-Identifiability Traps

### Trap 1 — Exonic `3.00 bp` Codon Harmonics, ESEs & Exon–Intron `ΔGC` Step Leakage

- **Mechanism:** Protein-coding exons carry an intense **`3.00 bp` (`1/3 bp^-1`)** triplet periodicity (plus `6.0`/`9.0 bp` sub-harmonics and purine-rich exonic splicing enhancer [ESE] `2.0`/`3.0`/`6.0 bp` runs), and exon–intron junctions exhibit sharp step changes in `GC%` (differential exon GC). Under asymmetric masks or unvetted single-frequency regressions, broad `3.00 bp` / compositional structure leaks into `10.3 bp` or dominates predictive log-likelihood while masquerading as a "significant `10.3 bp` hit" (`Col 1`). Furthermore, **`ROADMAP.md` §2** proves that **no window up to `L = 512 bp` spectrally separates `10.8 bp` amphipathic $\alpha$-helix coding periodicity from `10.3 bp`** (`-4.7 dB` only); separation from protein-helix coding signals relies **entirely** on noncoding/intronic strata and synonymous-codon nulls.
- **Live Empirical Lesson from This Repository (`tol_exp_a_order4_real_dev_report.md`):** In Maize *Mu* Order-4 real `DEV` (`150,529` insertions, confirmed Pass 43 with `0` mismatches), fixed `10.3 bp` yielded a nominal `p = 1.23 × 10^-5` (`OR = 1.01245`), yet **`3.00 bp` beat `10.3 bp` by `4.27×`** in OOF `ΔLL/event` at primary `±10 bp` (`+0.0002952` vs `+0.0000691`, ranking `10.3 bp` `13th / 91` frequencies) and beat `10.3 bp` by **`3.03×–5.37×`** across all four masks (`±7, ±8, ±10, ±15 bp`) and `6/7` secondary endpoints. Without the `91`-frequency rival veto, a single-frequency test would have falsely promoted a non-specific coding/local-context tail!
- **Mandatory Remedies:**
  1. Run **`compute_coding_sentinel`** (`{2.0, 3.0, 6.0, 9.0} bp`, flagging `>= 1.5`) on every STFT/incoherent profile.
  2. Enforce the **`91`-frequency simultaneous bootstrap veto** (`simultaneous_specificity_test` / `fit_overdispersed_null_and_scan_91freq`): require lower bound on `gain(1/10.3) - max_{f in offband} gain(f) > 0` re-selecting the strongest rival in every resample.
  3. Split **intronic-only** vs **exonic-only** flanks in Feature 1 (`per_event_holes`); never pool exonic and intronic flanks to claim rotational nucleosome phasing.
  4. Use **frame-locked (`% 3 == 0`) & region-locked matching** (`StratifiedTwinMatcher(stratify_by_frame=True, stratify_by_region=True)`) and a **synonymous-codon permutation null** (`AGENTS.md` §1 / `G0.1` #5) on every coding-adjacent arm.

### Trap 2 — Phylogenetic Pseudoreplication (`N_eff,dev >= 5,000` Independent Units / Contrasts)

- **Mechanism:** Shared evolutionary descent creates catastrophic effective-sample-size inflation:
  - Pooling `300 species × 5,000 conserved orthologous introns/tRNAs/CTCF sites` does **NOT** yield `1,500,000` independent observations — their common ancestral state makes **`N_eff <= 5,000`** (and **`N_eff = 1`** for any single-origin clade trait or single deep split!).
  - Similarly, `12` budding yeasts (`Tsankov 2010`) do **NOT** constitute `12` independent clade tests, and thousands of loci sharing `< 20` independent biological samples/strains/branches cannot support population-level generalization.
- **Mandatory Remedies & Valid Independence Units:**
  1. **Cross-species turnover / evolutionary-gain designs:** Count each **outgroup-polarized branch-origin birth, loss, or relocation event ONCE** (never count descendant copies across a clade), deduplicate flanking homology (**`< 70%` identity across `±250 bp`** plus reciprocal-synteny connected-component grouping, since fixed identity cutoffs alone can miss deep paralogy), and keep paralogs/orthogroups together in resampling and CV folds (`linkage_ids` + merged `block_ids`).
  2. **Within-species designs:** Enforce single-axis `75% DEV / 25% VAULT_FINAL` chromosome (or genuine WGD-ohnolog component) partitions, spatial ACF measurement (`40–5,000 bp` → `D_min = max(200 bp, L_ACF)` greedy thinning), contiguous `10-kb`/`100-kb` macro-blocks, and track floor **`N_eff,dev >= 5,000`** justified independent units (`AGENTS.md` Rule 7 & Rule 9; `ROADMAP.md` §3).
  3. **Comparative cross-species slopes:** Require a prespecified species tree with **PGLS incorporating sampling and assay-lab covariance** OR **`>= 20` phylogenetically independent sister-pair branch contrasts**; whenever `< 20` independent informative biological units exist (species, strains, donors, or independent transitions), strictly enforce **`mode="panel_restricted"`** scope (`choice_lab.clustered_cv.enforce_group_count_policy`).

### Trap 3 — The `Pich et al. 2018` (*Cell* `175:1074–1087`) Mutational-Imprinting vs Positioning-Selection Identifiability Problem

> **Exact Citation:** Pich O, Muiños F, Sabarinathan R, Reyes-Salazar I, Gonzalez-Perez A, Lopez-Bigas N (2018), *"Somatic and Germline Mutation Periodicity Follow the Orientation of the DNA Minor Groove around Nucleosomes"*, *Cell* **175**(4):1074–1087.

Observing a `10.3 bp` flanking DNA wave around a splice site, `tRNA`, or `CTCF` site—**even when perfectly phase-aligned with *in vivo* chemical/MNase nucleosome dyads**—is **causally unidentifiable** between two opposite biological DAGs:

```text
DAG 1 — Causal Positioning Selection (DNA -> Nucleosome):
  [10.3 bp Flanking DNA] ---> [Thermodynamic / Rotational Nucleosome Locking] <--- [Landmark Function]

DAG 2 — Evolutionary Mutational Imprinting (Barrier -> Nucleosome -> Passive DNA Wave):
  [Landmark / Barrier] ---> [Trans Remodeler] ---> [Phased In Vivo Nucleosome Array]
                                                             |
                                                             v
                                 [Minor-Groove-Asymmetric Germline Mutation & Repair (Pich 2018)]
                                                             |
                                                             v
                                             [Passive 10.3 bp Flanking DNA Wave]
```

Under **DAG 2**, DNA sequence does **zero** positioning work: a *trans*-acting barrier/remodeler locks the nucleosome array, and over millions of years minor-groove-periodic germline damage/repair (`Pich et al. 2018`) imprints a `10.3 bp` compositional wave onto passive flanking DNA—producing the exact same static sequence-plus-*in vivo*-dyad correlation as DAG 1!

**The 4 Exact Experimental Identification Strategies Separating DAG 1 from DAG 2:**
1. ***In Vitro* Purified-Histone Reconstitution vs *In Vivo* Dyads (Same Genomic Loci):** Compare salt-dialysis *in vitro* nucleosome reconstitution on purified genomic DNA against *in vivo* cellular dyads at identical masked Feature 1–3 loci. Under DAG 1, flanking DNA encodes intrinsic rotational/translational affinity observable *in vitro* (zero remodelers); under pure DAG 2, barrier-phased *in vivo* arrays collapse or lose barrier-anchored registration *in vitro* (and any residual weak *in vitro* echo from imprinted bases can be tested quantitatively via direct paired gain difference and phase-transfer calibration).
2. **Pre-Arrival Empty Sister Alleles & Biochemically Unbound Motif Instances (`Chen & Pugh 2026`-Style Controls):**
   - **Pre-arrival empty alleles:** Identify young, outgroup-polarized barrier arrivals (relocated `tRNA`s, newly gained introns, young TE-delivered `CTCF` motifs) and score the **unoccupied orthologous empty sister allele** that has never hosted the barrier. A `10.3 bp` wave already present on the empty allele **prior to arrival** cannot be post-arrival mutational imprinting (implicating pre-existing permissive positioning / target selection); conversely, flat empty alleles that acquire `10.3 bp` phasing strictly in proportion to post-arrival branch length expose mutational imprinting (or post-arrival selection, further separable by `dN/dS`/DAF/mutation-spectrum phase).
   - **Unbound canonical motif instances:** Compare bound vs biochemically verified *unbound* genomic instances of the identical `CTCF`/GRF motif (matching chromatin compartment, mappability, and `GC`/composition): sites never bound *in trans* receive zero barrier-phased mutational imprinting.
3. **Evolutionary Loss-of-Binding Natural Knockouts:** Exploit independent loss-of-barrier events—e.g., **`CTCF`-lost Chromadorean nematodes**, **Box-A/B-dead `tRNA` pseudogenes**, or recently inactivated splice junctions—and track whether the `10.3 bp` flanking wave decays at the neutral germline substitution rate following loss of *trans* binding (consistent with loss of DAG-2 mutational maintenance or relaxed DAG-1 selection) versus persists under purifying constraint, paired with germline SNP spectrum polarization (`W→S` vs `S→W` minor-groove phase on the flanking `10.3 bp` wave).
4. **F1 Interspecies Hybrids, Allopolyploids, or Heterologous YAC / Episomal Transfers (*Cis* vs *Trans* Separation):** Place one species' genomic sequence inside a second species' *trans* remodeler and NRL environment (e.g., yeast YACs or F1 hybrids with distinct parental `NRL` or barrier spacing). Under DAG 1, *cis*-encoded rotational/translational positioning travels with the donor DNA sequence; under DAG 2, *trans*-positioned arrays reset to the host's *trans* remodeler geometry, breaking alignment with the donor DNA's historical imprint.

*Reporting Rule:* Any purely observational sequence-only or sequence-plus-*in vivo*-map result without one of these four identification strategies MUST be framed strictly as **sequence-encoded phasing / association**, explicitly acknowledging `Pich et al. 2018` mutational imprinting as an unexcluded alternative.

### Trap 4 — Non-Histone Footprints (`TFIIIB`/`TFIIIC`, `CTCF`, Spliceosome) & MNase `AT|TA` Cleavage Bias

- **Non-Histone Footprints Masquerading as Nucleosomes:** In MNase-seq (especially light digestion or unfiltered fragment sizes), tight non-histone complexes—notably the **`TFIIIB`–`TFIIIC` Pol III transcription complex** (`~150 bp` protected footprint spanning `-45` through the `tRNA` body!), **`CTCF` + cohesin**, and nascent spliceosome/U1/U2 complexes—generate nuclease-resistant fragments indistinguishable from nucleosome cores without histone-specific verification (`FINAL_EXPERIMENTS_LEDGER.md` §2 C1).
- **MNase `AT|TA` End-Cleavage & GC-Bias Distortion:** MNase preferentially cuts `AT`/`TA` dinucleotides, creating sharp `±73 bp` cleavage-boundary spikes around 147-bp midpoints and selectively over-digesting AT-rich nucleosomes:
  - **Empirical Proof in `pos_lab` (`pos_lab_spec_and_calibration.md` §2.2 & §3 #4):** On Human `GSE36979` 147-bp MNase (`DEV`), masking `±73 bp` cut sites (`[-80, -66]` & `[+66, +80]`) suppressed the `±75 bp` `P_coh` MNase cut-site artifact by **`27.2×`** (`6.11 × 10^-3 → 2.24 × 10^-4`). Moreover, Human MNase shows a `+3.63%` `GC_RICH_CORE` dome whereas Human `GSE296340` `H4S47C` chemical dyads show an array-level negative `β_GC = -0.0276`.
  - **1-bp Export Shifts:** Published bigWig/WIG dyad maps routinely carry `±1 bp` R/1-based export shifts (e.g., `GSE296340` `Steer 19`: `shift = -1 bp` snapped `WW-SS` palindrome correlation from `-0.013` to `0.99988` and `φ_dyad` from `+144.92°` to `+179.96°`). Always run `corduroy.check_dyad_symmetry` on every physical dyad map first.
- **Mandatory Remedies:**
  1. Prefer **1-bp chemical cleavage dyad maps (`H4S47C` / `H3Q85C`)** or **naked-DNA-corrected `147 ± 5 bp` paired-end MNase** paired with **histone ChIP-MNase** (confirming H3/H4 occupancy, not `TFIIIB`/`CTCF` footprints), masking `±73 bp` cut halos when scoring sequence around MNase midpoints.
  2. Enforce **`AGENTS.md` Rule 11 (O.J.R. Stipulation S1 — Mandatory Phasing Plots):** Every arm with reference or control data MUST produce a committed-script **Stipulation-S1 phasing plot** overlaid on or panelled beside the independent physical reference and matched off-structure controls, named in the handoff for O.J.R.'s visual inspection. Numeric thresholds alone never close an alignment claim.

### Trap 5 — `75% DEV / 25% VAULT_FINAL` Post-Selection & Cross-Split Coupling (`B1`, `W1`), Broken-Oracle Gate & Anchor-Jitter Attenuation

1. **Theorem 1 — Forbidden `Z_pool > Z_dev` Confirmation Rule (`TOL_AWS_75_25_MASTER_PLAN.md` §2.2):**
   - Under disjoint `75% DEV` ($w = 3/4$) and `25% VAULT_FINAL` ($1 - w = 1/4$) with proportional information, $Z_{\text{pool}} = \frac{\sqrt{3}}{2} Z_{\text{dev}} + \frac{1}{2} Z_v$.
   - Conditional on a `DEV` fluke $Z_{\text{dev}} = z_0$, checking `Z_pool > Z_dev` requires only $Z_v > (2 - \sqrt{3})\,z_0 \approx 0.26795\,z_0$, inflating Type-I error to **`29.97%` at `z_0 = 1.96`** (`12.0×` over $\alpha_{\text{conf}} = 0.025$) and **`21.07%` at `z_0 = 3.00`** (`8.4×`); checking `Z_pool > 1.96` inflates null error up to **`89.90%`** at `z_0 = 3.00`. **Comparing `Z_pool` against `Z_dev` or gating on `Z_pool` is STRICTLY FORBIDDEN.**
2. **Theorem 2 — Disjoint 1-Sided Confirmation & `B1` Cross-Split Coupling Guardrail:**
   - **Single-shot confirmation on `25% VAULT_FINAL`:** Freeze **ONE** signed estimator, mask, and `DEV`-fitted nuisance model before unsealing; execute ONE **1-sided fixed-parameter test at $\alpha_{\text{conf}} = 0.025$** requiring $p_v \le 0.025$ (exact frozen sign), $\Delta\text{LL}_{\text{OOF}} > 0$, and all frozen specificity/off-band controls passed (`0.025 / M_fam` with zero $\alpha$-recycling if multiple tracks share one joint discovery family; zero frequency search, mask retuning, or nuisance refitting on `VAULT_FINAL`).
   - **Exact Sufficient Condition (`B1`):** Valid post-selection error control $P_0(C \mid A) \le 0.025$ requires $P_0(p_v \le u \mid \mathcal{F}_{\text{dev}}) \le u\ \forall u \in [0, 1]$.
   - **Cross-Split Coupling Trap (`B1` Counterexample):** Separate chromosomes prevent **locus overlap ONLY**; shared donors, strains, libraries, or fitted nuisances still couple `DEV` and `VAULT_FINAL`. Under bivariate null correlation **$\rho = 0.2$** at $Z_{\text{dev}} = 3.0$, one-sided confirmation error inflates to **`8.26%` (`3.30×` nominal `2.5%`)**! Every track MUST close all four `B1` requirements before unseal: (a) strictly `DEV`-frozen nuisances/templates, (b) `DEV` null calibration on informative clusters, (c) explicit `panel_restricted` scope whenever `< 20` independent biological units exist or cross-chromosome batch coupling persists, and (d) explicit multiplicity unit with zero recycling.
3. **Mandatory `W1` Side-by-Side Reporting & Information-Weight Verification:**
   - Report **`75% DEV`**, **unbiased disjoint `25% VAULT_FINAL`** (designated effect-size anchor), and **gated `100%` pooled** (explicitly labelled selection-biased due to post-selection winner's curse; computed ONLY after `VAULT_FINAL` clears) side by side.
   - Verify `75/25` partition weights on **eligible callable opportunities and effective independent units**, not raw base-pair proportions (the nominal `2.25×` event / `1.50×` `MDE_80%` gain holds only when effective information scales with partition weight).
4. **Real-Genome Null & Mandatory Broken-Oracle Rule (`AGENTS.md` Rule 5):**
   - Never claim calibration from synthetic or Markov nulls drawn from the method's own model. Every real-genome `DEV` null panel MUST include an **explicitly failing broken comparator** (`ORACLE_BROKEN_LEGACY`, `oracle_broken_mouse_legacy`, unthinned/unstratified sampling, or zero-filled masking) proving the null panel has real discriminative bite.
5. **Anchor-Jitter Attenuation Law (`FINAL_EXPERIMENTS_LEDGER.md` §4 & `BLUEPRINT_TIER1_T_TSS.md` §3.2):**
   - For any independent discrete anchor-offset error distribution $\{(d_k, p_k)\}$ (e.g., microhomology shift, TSS initiation breadth, mature-vs-precursor `tRNA` offset, or motif-center uncertainty), coherent `10.3 bp` amplitude attenuates by $|\sum_k p_k e^{2\pi i d_k / 10.3}|$ (power by its square). For Gaussian jitter $D \sim \mathcal{N}(0, \sigma^2)$:
     $$\text{Amplitude retention} = \exp\!\left(-\frac{2\pi^2 \sigma^2}{10.3^2}\right), \qquad \text{Power retention} = \exp\!\left(-\frac{4\pi^2 \sigma^2}{10.3^2}\right).$$

| Anchor Jitter $\sigma$ (bp) | Coherent `A1` Amplitude Retained | Coherent `A1` Power Retained | Operational Implication for Design |
|---:|---:|---:|---|
| `0.5 bp` | `95.5%` | `91.1%` | Nearly lossless coherent `A1` (1-bp chemical dyads, exact splice bonds) |
| `1.0 bp` | `83.0%` | `68.9%` | High coherent `A1` retention (`CTCF` exact motif center) |
| `2.0 bp` | `47.5%` | `22.6%` | Severe coherent loss (Maize *Mu* Order-3: `OR=1.05` drops to `1.022`, fails Gate 3 `100%`) |
| `3.0 bp` | `18.7%` | `3.5%` | Coherent `A1` near-annihilated; must shift to phase-blind `KM-8` incoherent + `Q1–Q3` |
| `5.0 bp` | `0.955%` | `0.0091%` | Coherent `A1` completely destroyed (`< 10^-4` power); only `KM-8` incoherent / `Q1–Q3` translational arrays remain viable |

   - Whenever discrete anchor ambiguity exists (e.g., `2–4 bp` splice/microhomology micro-shifts or replicate TSS tag distributions), marginalize exact discrete offsets via **`choice_lab.projector.project_ambiguous_offsets`** (with automatic genomic-union protected-base masking) and inject empirical replicate-jitter distributions on real `DEV` loci during calibration rather than assuming zero jitter.
