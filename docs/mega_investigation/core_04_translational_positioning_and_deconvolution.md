# Core Category 4: Translational Positioning (`Q1–Q4`), STFT Spectral-Curvature Bias, Variable-NRL Deconvolution & Arbitrary Masking

> **Author:** `core-translational` (Batch 1 Core-Method Investigation, Category 4 of 7)  
> **Scope:** Deep mathematical, statistical, and algorithmic audit of `Corduroy`'s `±250 bp` translational engine (`rust/corduroy-core/src/translational.rs`, plus shared incoherent power kernels in `decompose.rs`), backed by read-only synthetic DSP simulations (zero held-out `VAL_DEV`/`VAULT_FINAL` data reads; zero CRISPR).  
> **Organization:** Sections 1–4 present **Major Core Improvements** (exact root causes, closed-form derivations, exchangeability proofs, and synthetic benchmarks). Section 5 isolates all **Minor & Edge-Case Improvements** in a dedicated side-list.

---

## Executive Summary

`Corduroy`'s current translational engine (`rust/corduroy-core/src/translational.rs`, 2,923 LOC) cleanly established continuous coherent core-minus-flank scoring (`p_coh_cmf`, `coh_on_minus_sb_core`, and paired `compare_pair`), which replicated across `DEV`, `VAL_DEV`, and `VAULT_FINAL` (`manuscript/outline.md` §2.4). However, four structural bottlenecks forced the retirement of `Q1` categorical labels (`14–25%` null FPR), `Q4` unoriented SHL offset estimation (collapsed under `20%` phased + `80%` jittered mixtures), `delta_p_incoh` / `q_adj` (unexplained `+65.7` excess in `SBS17b` and negative values in `XR-seq`), and cross-species `Q2`/`Q3` transfer (mouse ESC `NRL ≈ 186–190 bp` hardcoding and GC dome sign inversion).

Our investigation identifies the exact mathematical root causes and derives **four major core upgrades**:

1. **Exact Transfer-Kernel-Matched Multi-Sideband & Scale-Invariant `KM-Whittle` Incoherent Power Estimator (§1):** Eliminates all four bias mechanisms in `pin` / `q147` (`translational.rs:370, 660–661, 714`; `decompose.rs:395, 518, 1235`)—frequency-space asymmetry (`0.1000 != 0.0971`), spectral curvature $S''(f_0)$ (including the previously unrecognized exact MA(1) dinucleotide-overlap PSD of `w12_conj` even on pure i.i.d. DNA), multiplicative dinucleotide-variance leakage, and masked Hann transfer-function distortion (which shifts nominal $1/15.0 = 0.0667\,\mathrm{bp}^{-1}$ all the way to **$0.0924\,\mathrm{bp}^{-1}$** at `mask_radius = 20`, blowing up `SBS17b`-like poly-T DNA to $z = +9.0$!). In synthetic benchmarks (`N = 15,000`), `KM-6 LogRatio` reduces colored-noise bias from $z = -43.9$ (`mr = 6`) and $z = +28.9$ (`mr = 20`) to $|z| \le 1.8$ across white, $1/f^{1.0\text{–}2.0}$, AR(1), i.i.d. DNA, `SBS17b`-like poly-T, and `XR-seq`-like 3-bp coding sequences while retaining strong planted-signal SNR ($z = +27.2$ to $+41.7$).
2. **Closed-Form $C_2$-Symmetric Complex-Coherent + 2-Component Phased/Jitter Deconvolution for `Q4` (§2):** Explains mathematically why 1-component `fit_symmetric_shl_*` (`translational.rs:1383–1453`) suffers $O((s/\sigma_T)^4)$ fourth-cumulant degeneracy with Gaussian jitter (causing `100%` false `IDENTIFIABLE_SHL` calls on `20% dyad + 80% jitter`) and why Pass 17's naive `s_coh` failed due to complex interference cross-terms. Exploiting the Debye–Waller immunity of $Z_{\mathrm{coh}}(x)$ to $\sigma_J \ge 5\,\mathrm{bp}$ jitter, we derive an exact closed-form twist-invariant $C_2$-symmetric complex projection,
   $$\max_{\theta_0, u, v} E(\theta_0; s) = \tfrac{1}{2}\Big(|a_e(s)|^2 + |a_o(s)|^2 + \big|a_e(s)^2 + a_o(s)^2\big|\Big),$$
   coupled with nested 2-component phased+jitter NNLS envelope deconvolution (`M_SHL` vs `M_jitter`). On synthetic `N = 25,000` mixtures, it cuts false positives on `20% dyad + 80% jitter(30)` from **`100.0%` → `0.0%`** while achieving **`100.0%` unbiased recovery** of `SHL ±36.5` (`36.2 ± 2.5 bp`) and `SHL ±20.0` (`20.5 ± 2.7 bp`) even under 80% jitter and helical twist mismatch (`10.5 bp` vs `10.3 bp`).
3. **FWER-Controlled `Q1` Hierarchy & Template-Free Variable-NRL Array Engine (`NRL ∈ [145, 220] bp`) for `Q2`/`Q3` (§3):**
   - Fixes `Q1` null FPR (`17.15%` simulated across 4 correlated channels, matching observed `14–25%`) to exact `5.00%` via shared-sign-flip Joint Max-$|T|$ / Holm-Bonferroni permutation and replaces arbitrary `q1_pcoh_floor = 0.02` (`translational.rs:52, 2043`) with scale-free narrowband selectivity ($R_{\mathrm{nb,core}} \ge 2.0$).
   - **Exposes a latent sign-inversion bug in the frozen mouse ESC template** (`mm9_translational_template_dev.json`): mouse H4S47C dyads have a *negative* GC core (`dome_gc_inner = -0.01414`, `trough_gc_linker = +0.00532`, `gc_fwhm_bp = 0.0`!), directly opposite the hardcoded `GC > 0` core sign in `Q1`/`Q3` (`translational.rs:2047–2057, 2253–2257`) and causing signed `best_shift_comp` / `fit_symmetric_shl_comp` (`translational.rs:1323–1416`) to anti-align GC-positive cores onto linkers ($\pm 95\,\mathrm{bp}$ error).
   - Replaces the mouse ESC `~186–190 bp` template and hardcoded `Q3` bands (`[85, 115]`, `[160, 200]`) with a **template-free Kornberg–Stryer damped-comb parametric MLE + envelope demodulation + cross-gyre coherence estimator** (with optional `±550 bp` window enabled by per-locus repeat masking), recovering exact `(d, NRL)` to **`±1.8–2.8 bp` SD** across *Paramecium* (`151 bp`), *S. cerevisiae* (`165 bp`), mouse ESC (`186 bp`), human (`202 bp`), and sea urchin (`220 bp`).
4. **Two-Regime Exact Arbitrary / Asymmetric & Multi-Hole Masking (`[mask_lo, mask_hi]` & $O(H)$ Prefix-Sum $5\times 5$ GLS) (§4):** Replaces single-hole `split_contiguous_ranges` (`translational.rs:246–259`, which panics in debug and silently leaks masked holes in release for $\ge 2$ holes) and unguarded `solve_gls_single_window` (`translational.rs:276–346`) with: (A) fixed anchor-relative `MaskSpec` + recentered detrending + support/conditioning gating (`m >= 15`, `W_keep >= 0.35`, `cond(G2) <= 10.0`), and (B) an **exact $O(15 H)$ prefix-sum $5 \times 5$ normal-equation + analytical L2-norm solver** for variable per-event multi-hole masks (verified to **`< 10⁻¹⁵`** parity with Gram–Schmidt), accompanied by an exact twin-mask exchangeability protocol.

---

## 1. Root-Cause Diagnosis & Exact Fix of `delta_p_incoh` (`pin` / `q147` / `q_adj`) Colored-Noise Bias

### 1.1 Exact Code Audit of the Current Incoherent Power Estimator

In `rust/corduroy-core/src/translational.rs`, the incoherent 10.3 bp excess power is defined across three lines (note: referenced as line `423` in an earlier commit; in current `HEAD` it lives at lines `370`, `660–661`, and `714`):

- **`translational.rs:370`:** `let incoh_freqs = [F0, 1.0 / 7.5, 1.0 / 15.0];` where `F0 = 1.0 / 10.3 = 0.0970873786...` (`constants.rs:4`).
- **`translational.rs:389–397`:** For each of the 81 STFT centers $x_g \in [-200, +200]$ (step 5 bp, `STFT_HALF_W = 40.0` Hann window), `solve_gls_single_window` builds complex projectors $(p_r, p_i)$ orthogonal to $\{1, u, u^2\}$ on the masked support $|t_s| > \text{mask\_radius}$. Sideband projectors $z_1(1/7.5)$ and $z_2(1/15.0)$ are L2-normalized (`normalize_proj`, lines `359–365`), while $z_0(f_0)$ is scaled at evaluation time by `coh_inv_l2[g]`.
- **`translational.rs:660–661`** (in `accumulate_window_into_block`) and **`translational.rs:714`** (in `dot_stft_z0_sb_window`):
  ```rust
  let z0_norm_sq = z0.norm_sqr() * (inv0 * inv0);
  let pin = z0_norm_sq - 0.5 * (z1.norm_sqr() + z2.norm_sqr());
  ```
- **`decompose.rs:395, 518, 1235`:** The identical formula `q147 = p0 - 0.5 * (p1 + p2)` is used on the 147-bp DPSS (`NW=1.0`) window in `extract_rot147_and_comp` and `extract_decomp_window`, and its 7-feature composition adjustment (`x147 = [1, gc147, gc147^2, pat147, pat147^2, gc41, ww147]`, `decompose.rs:412`) forms `q_adj`.

### 1.2 Four Distinct Mathematical Bias Mechanisms

Let $d_s = w_{12}^*[b_s, b_{s+1}] \in \mathbb{C}$ be the complex Kirchhoff rank-12 dinucleotide series (`templates.rs:58–68`; for `M=6`, $\|w_{12}\|_2 = 43.483$, with dominant weights `|AA| = 19.709`, `|TT| = 19.607`, `|AC| = 13.102`, `|GT| = 13.080`, `|GC| = 13.054`). Let $S(f)$ be the power spectral density (PSD) of $d_s$ and let $H_k(f; g) = \sum_{s \in \mathcal{U}_g} p_k(s; g)\,e^{+i 2\pi f t_s}$ be the exact frequency transfer function of L2-normalized projector $k \in \{0, 1, 2\}$ at STFT position $g$. Since $\int_{-1/2}^{1/2} |H_k(f; g)|^2\,df = \sum_s |p_k(s; g)|^2 = 1$, the exact expectation of `pin` on a stationary background with PSD $S(f)$ is:
$$\mathbb{E}[\mathrm{pin}(g)] = \int_{-1/2}^{1/2} \Big(|H_0(f;g)|^2 - \tfrac{1}{2}|H_1(f;g)|^2 - \tfrac{1}{2}|H_2(f;g)|^2\Big)\,S(f)\,df.$$

This expectation is **systematically non-zero** whenever $S(f)$ is non-flat due to four compounding mechanisms:

1. **Mechanism A — Frequency-Space Asymmetry (Linear-Slope Bias):**  
   $f_{\mathrm{lo}} = 1/15.0 = 0.066667\,\mathrm{bp}^{-1}$ ($\Delta f_{\mathrm{lo}} = f_0 - f_{\mathrm{lo}} = 0.030421$) and $f_{\mathrm{hi}} = 1/7.5 = 0.133333\,\mathrm{bp}^{-1}$ ($\Delta f_{\mathrm{hi}} = f_{\mathrm{hi}} - f_0 = 0.036246$). Their arithmetic mean in frequency space is $\bar f = \frac{1}{2}(f_{\mathrm{lo}} + f_{\mathrm{hi}}) = 0.100000 = 1/10.0\,\mathrm{bp}^{-1} \neq f_0 = 0.097087$. Even on a purely linear spectrum $S(f) = a + b(f - f_0)$,
   $$\mathbb{E}[\mathrm{pin}] = -b\,(\bar f - f_0) = -0.002913\,b.$$
   Exact linear-slope cancellation requires unequal weights $w_{\mathrm{lo}} = \frac{f_{\mathrm{hi}}-f_0}{f_{\mathrm{hi}}-f_{\mathrm{lo}}} = 0.54369$ and $w_{\mathrm{hi}} = 0.45631$.

2. **Mechanism B — Spectral Curvature $S''(f_0)$ Under Colored Noise & Exact MA(1) Dinucleotide-Overlap PSD:**  
   Even after correcting linear weights ($w_{\mathrm{lo}}, w_{\mathrm{hi}}$), any 2-point interpolation incurs exact second-order curvature bias:
   $$\mathbb{E}[\mathrm{pin}_{\mathrm{lin}}] = -\tfrac{1}{2}\,\Delta f_{\mathrm{lo}}\,\Delta f_{\mathrm{hi}}\,S''(f_0) + O(\Delta f^3) = -5.513 \times 10^{-4}\,S''(f_0) + O(\Delta f^3).$$
   For power-law $1/f^\alpha$ genomic autocorrelation ($S(f) = C f^{-\alpha}$), $S''(f_0) = \alpha(\alpha+1) f_0^{-2} S(f_0) > 0$, producing a **negative fractional bias of $-5.85\% \cdot \alpha(\alpha+1)$** (`-11.7%` at $\alpha=1$, `-21.9%` at $\alpha=1.5$, `-35.1%` at $\alpha=2$).  
   **Crucial genomic insight — even pure i.i.d. bases produce a curved colored PSD in $d_s$:** Because consecutive dinucleotides $(b_s, b_{s+1})$ and $(b_{s+1}, b_{s+2})$ share base $b_{s+1}$, $d_s = w_{12}^*[b_s, b_{s+1}]$ is a complex **MA(1)** process with exact PSD:
   $$S_{\mathrm{iid}}(f) = R(0) + 2\,\mathrm{Re}(R(1))\cos(2\pi f) + 2\,\mathrm{Im}(R(1))\sin(2\pi f),$$
   where $R(0) = \mathrm{Var}(d_s)$ and $R(1) = \mathrm{Cov}(d_s, d_{s+1})$ depend strongly on GC% (Table 1A). Using the exact `M=6` weights from `weft_phase/data/mouse_esc_templates_v1.json`:

   | Pure i.i.d. DNA GC% | $R(0)$ | $R(1) = \mathrm{Cov}(d_s, d_{s+1})$ | $S(1/15)$ | $S(f_0)$ | $S(1/7.5)$ | $\mathbb{E}[\mathrm{pin}_{\mathrm{curr}}]$ (`%` of $R_0$) | $\mathbb{E}[\mathrm{pin}_{\mathrm{lin}}]$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | `25%` | `126.97` | `+33.38 - 16.79i` | `174.30` | `162.45` | `146.69` | **`+1.958` (`+1.54%`)** | `+0.752` |
   | `40%` | `126.95` | `+31.16 - 19.24i` | `168.24` | `156.00` | `140.07` | **`+1.843` (`+1.45%`)** | `+0.612` |
   | `50%` | `118.18` | `+26.82 - 19.12i` | `151.63` | `140.24` | `125.66` | **`+1.597` (`+1.35%`)** | `+0.462` |
   | `65%` | `100.59` | `+20.67 - 17.55i` | `124.09` | `114.37` | `102.17` | **`+1.242` (`+1.24%`)** | `+0.285` |

   Notice that on i.i.d. DNA, $S_{\mathrm{iid}}(f)$ is *concave* ($S''(f_0) < 0$, positive bias `+1.24` to `+1.96`), whereas on $1/f^\alpha$ or strong positive AR(1) tracts $S(f)$ is *convex* ($S''(f_0) > 0$, negative bias)—creating an unpredictable composition-dependent offset that reverses sign between AT-rich homopolymer domains and GC-rich coding exons.

3. **Mechanism C — Multiplicative Variance Leakage (Explaining `SBS17b` `q_adj = +65.7` & Negative `XR-seq`):**  
   Because `pin` and `q147` are **unnormalized additive differences** of raw squared powers $|z_0|^2 - \frac{1}{2}(|z_1|^2 + |z_2|^2)$, any fractional spectral bias $\epsilon_{\mathrm{bias}}$ scales multiplicatively with local dinucleotide variance $R(0)$ (which jumps by $>25\%$ in `AA`/`TT`-rich `SBS17b` `CTT`/`TTT` poly-T flanks where $|w_{12}[\mathrm{AA}]|^2 \approx |w_{12}[\mathrm{TT}]|^2 \approx 388$ vs average $118$!) and with higher-order Markov persistence $R(1), R(2), \dots$ of 4–10 bp homopolymer runs. Crucially, `decompose.rs:412`'s 7-feature OLS (`[1, gc147, gc147^2, pat147, pat147^2, gc41, ww147]`) does **not** include the window's actual dinucleotide variance $\frac{1}{L}\sum |d_s|^2$ or lag-$k$ autocovariances, explaining why Pass 18 found that `q_adj` barely moved `SBS17b` (`65.726 → 65.709`, 2.6× larger than chemical dyads themselves!) and left `XR-seq` strongly negative (`-2.35`, $z=-4.8$; `AUDIT_LOG.md:1896, 1917`).

4. **Mechanism D — Masked Quadratic-Detrending Transfer-Function Distortion (Severe at `mask_radius >= 12`!):**  
   In `solve_gls_single_window` (`translational.rs:276–346`), orthogonalizing against $\{1, u, u^2\}$ inside an 81-bp Hann window *after* punching out the central hole $|t| \le \text{mask\_radius}$ severely warps the transfer function $|H_k(f; g)|^2$ near $x_g = 0$. Computing the exact spectral centroid $\tilde f_k = \int_0^{0.25} f |H_k(f)|^2 df / \int_0^{0.25} |H_k(f)|^2 df$ across `mask_radius ∈ {1, 6, 12, 20}`:

   | `mask_radius` | `xg` | Kept steps `m` | Effective $\tilde f_{\mathrm{lo}}$ (nom `0.0667`) | Effective $\tilde f_0$ (nom `0.0971`) | Effective $\tilde f_{\mathrm{hi}}$ (nom `0.1333`) | Midpoint shift $\frac{1}{2}(\tilde f_{\mathrm{lo}}+\tilde f_{\mathrm{hi}})-\tilde f_0$ |
   |---:|---:|---:|---:|---:|---:|---:|
   | `1` | `0.0` | `78` | `0.0693` | `0.0985` | `0.1334` | `+0.0028` |
   | `6` | `0.0` | `68` | `0.0677` | `0.1004` | `0.1327` | `-0.0002` |
   | `12` | `0.0` | `56` | `0.0745` | `0.1033` | `0.1355` | `+0.0018` |
   | **`20`** | **`0.0`** | **`40`** | **`0.0924` (`1/10.8 bp`!)** | **`0.0991`** | **`0.1392`** | **`+0.0167` (5.7× worse!)** |
   | Any | `150.0` | `80` | `0.0667` | `0.0971` | `0.1333` | `+0.0029` |

   At `mask_radius = 20` (used for `PRO-seq`), removing `[-20, +20]` deletes **82%** of the 81-bp Hann window's weight; quadratic detrending on the surviving twin tails pushes the nominal `1/15.0` sideband to **$0.0924\,\mathrm{bp}^{-1}$** (`1/10.8 bp`, directly inside the signal band!) and causes `pin` to **flip sign** from `-43.9σ` to `+28.9σ` on brown noise and explode to **`+21.56` ($z = +9.0$)** on pure `SBS17b`-like poly-T DNA with **zero** nucleosome periodicity! Moreover, because the distortion varies with `xg` (`xg = 0` vs `xg = 150`), core-minus-flank `delta_incoh_core_minus_flank` inherits a **purely geometric mask-vs-unmasked bias** whenever event and twin flanking PSDs differ!

### 1.3 Proposed Fix: Exact Transfer-Kernel-Matched Multi-Sideband & Scale-Invariant `KM-Whittle` Estimator

A naive polynomial or log-linear fit evaluated at the *nominal* frequencies $\{f_j\}$ (ignoring window convolution $|H_k(f; g)|^2$) still left $z = -5.5$ to $-18.3$ bias on $1/f^{1.0\text{–}2.0}$ noise in our initial test (`sim_core04.py`) because Fejér/masked-Hann mainlobe convolution over convex $f^{-\alpha}$ inflates low-frequency ordinates unevenly.

**Exact Solution — Kernel-Matched Sideband Weights $\alpha(g)$:**  
Choose $M = 6$ off-band sideband frequencies cleanly outside both the $f_0 = 1/10.3$ Hann mainlobe ($f_0 \pm 0.025$) and the $1/3\,\mathrm{bp}^{-1}$ coding harmonic:
$$\mathcal{F}_{\mathrm{sb}} = \{0.045,\; 0.058,\; 0.073,\; 0.122,\; 0.143,\; 0.170\}\,\mathrm{bp}^{-1} \quad (\text{periods } 22.2, 17.2, 13.7, 8.2, 7.0, 5.9\,\mathrm{bp}).$$
At each STFT grid point $g$ (precomputed **once** in `StftProjectors::build`, zero inner-loop cost!), compute the exact discrete transfer functions $|H_k(f; g)|^2$ on a $2048$-point midpoint frequency grid $f \in (-0.5, 0.5)$ for $k \in \{0, 1, \dots, M\}$, and evaluate their exact inner products against a $R = 5$ smooth background PSD basis spanning white noise, complex MA(1) dinucleotide overlap, pink noise, and brown noise:
$$\Phi(f) = \big[1,\; \cos(2\pi f),\; \sin(2\pi f),\; |f|^{-1},\; |f|^{-2}\big]^\top, \qquad B_{r, k}(g) = \frac{1}{N_{\mathrm{grid}}}\sum_{f} \phi_r(f)\,|H_k(f; g)|^2.$$
*(Note: quadratic detrending forces $|H_k(f; g)|^2 = O(f^6)$ as $f \to 0$, so $|f|^{-1}$ and $|f|^{-2}$ are strictly finite and well-conditioned.)*  
Solve the minimum-variance exact bias-cancellation problem for $\alpha(g) \in \mathbb{R}^M$:
$$\alpha^*(g) = \arg\min_{\alpha \in \mathbb{R}^M} \|\alpha\|_2^2 \quad \text{subject to} \quad B_{\mathrm{sb}}(g)\,\alpha = b_0(g),$$
which has the closed-form $5 \times 5$ solution $\alpha^*(g) = \tilde B_{\mathrm{sb}}^\top (\tilde B_{\mathrm{sb}}\tilde B_{\mathrm{sb}}^\top + \lambda I_5)^{-1}\tilde b_0$ (row-normalized, $\lambda = 10^{-10}$, or mild ridge $\lambda \approx 10^{-3}$ if trading $<0.1\%$ bias for lower $\|\alpha\|_2^2$).

From macro-block sums of the $1+M$ squared powers $P_k^{\mathrm{ev}}(g) = \sum_{i \in b} w_i |z_{k,i}^{\mathrm{ev}}(g)|^2$ and $P_k^{\mathrm{tw}}(g) = \sum_{i,j \in b} w_{ij} |z_{k,ij}^{\mathrm{tw}}(g)|^2$, define TWO complementary readouts:

1. **Additive Kernel-Matched Excess Power (`KM-6 Linear`, linearly aggregable per event/block):**
   $$\mathrm{pin}_{\mathrm{KM}}(g) = |z_0(g)|^2 - \sum_{j=1}^M \alpha_j^*(g)\,|z_j(g)|^2.$$
2. **Scale-Invariant Pooled `KM-Whittle` Log-Ratio (RECOMMENDED PRIMARY INCOHERENT METRIC):**
   $$\hat Q_{\mathrm{KM\text{-}log}}(g) = \log\!\left(\frac{\bar P_0^{\mathrm{ev}}(g)}{\sum_{j=1}^M \alpha_j^*(g)\,\bar P_j^{\mathrm{ev}}(g)}\right) - \log\!\left(\frac{\bar P_0^{\mathrm{tw}}(g)}{\sum_{j=1}^M \alpha_j^*(g)\,\bar P_j^{\mathrm{tw}}(g)}\right).$$

**Statistical & Exchangeability Properties of $\hat Q_{\mathrm{KM\text{-}log}}(g)$:**
- **Exact Zero Bias Across Colored Noise & Arbitrary Masks:** For *any* background PSD $S(f) \in \mathrm{span}(\Phi)$ (white, MA(1) at any GC%, $1/f$, $1/f^2$, and tightly approximating $1/f^{1.5}$ and AR(1)), $\mathbb{E}[\bar P_0] = \sum_j \alpha_j^*(g)\,\mathbb{E}[\bar P_j]$, so the ratio is identically $1$ and $\log(1) = 0$ at **every** `xg` and **every** mask geometry (`mr = 1..20` or asymmetric masks).
- **Exact Scale Invariance:** Multiplying local dinucleotide variance $R(0)$ by any factor $c > 0$ (e.g., `SBS17b` poly-T flanks vs neutral twins) cancels identically inside $\bar P_0^{\mathrm{ev}} / \hat S_{\mathrm{bg}}^{\mathrm{ev}}$, eliminating multiplicative variance leakage without needing fragile post-hoc OLS covariates.
- **Exact Macro-Block Exchangeability & Zero $\log(0)$ Singularity:** Because $\bar P_k^{\mathrm{ev}}$ and $\bar P_k^{\mathrm{tw}}$ are pooled sums over $N$ events (or macro-blocks), homopolymer windows with $|z|=0$ never cause $\log(0) = -\infty$. Under the `1:K` MH-weighted K-twin null, swapping event and twin labels within each macro-block $b$ via Rademacher flips $s_b \in \{\pm 1\}$ swaps $(P_{k,b}^{\mathrm{ev}}, P_{k,b}^{\mathrm{tw}})$ identically—so macro-block Rademacher sign-flips (swapping $P_{k,b}^{\mathrm{ev}} \leftrightarrow P_{k,b}^{\mathrm{tw}}$ when $s_b = -1$, rather than negating a difference) give an **exact finite-sample permutation test** for the nonlinear log-ratio $\hat Q_{\mathrm{KM\text{-}log}}(g)$ and its core-minus-flank contrast!

### 1.4 Synthetic Benchmark Verification (`N = 15,000` Windows, 100 Macro-Blocks, Exact `w12_conj`)

| Synthetic Regime (`xg = 0.0`, 81-bp Hann) | `mr = 6` Curr `pin` (`z`) | `mr = 6` `KM-6 Linear` (`z`) | `mr = 6` `KM-6 LogRatio` (`z`) | `mr = 20` Curr `pin` (`z`) | `mr = 20` `KM-6 LogRatio` (`z`) |
|---|---:|---:|---:|---:|---:|
| White noise ($\alpha = 0$) | `-0.015 (-0.8)` | `+0.022 (+0.5)` | `+0.011 (+0.5)` | `+0.013 (+0.7)` | `+0.004 (+0.6)` |
| $1/f^{1.0}$ pink noise | **`-0.221 (-12.9)`** | `+0.040 (+1.1)` | `+0.023 (+1.1)` | **`+0.254 (+16.8)`** | `-0.010 (-1.7)` |
| $1/f^{1.5}$ colored noise | **`-0.188 (-26.9)`** | `+0.006 (+0.4)` | `+0.009 (+0.4)` | **`+0.148 (+17.7)`** | `-0.006 (-0.8)` |
| $1/f^{2.0}$ brown noise | **`-0.082 (-43.9)`** | `-0.008 (-1.9)` | `-0.053 (-1.8)` | **`+0.054 (+28.9)`** | `-0.009 (-1.4)` |
| AR(1) $\phi = +0.75$ | **`-0.268 (-19.9)`** | `+0.007 (+0.2)` | `+0.005 (+0.2)` | **`+0.266 (+19.4)`** | `+0.001 (+0.2)` |
| DNA i.i.d. `GC=40%` (`w12`) | `+1.858 (+1.2)` | `+6.319 (+1.6)` | `+0.033 (+1.6)` | `+2.087 (+1.3)` | `-0.010 (-1.6)` |
| DNA `SBS17b`-like poly-T (`w12`) | `-0.633 (-0.3)` | `-6.708 (-1.2)` | `-0.026 (-1.2)` | **`+21.556 (+9.0)`** | **`-0.0004 (-0.1)`** |
| DNA `XR-seq`-like 3-bp coding | `-1.122 (-0.9)` | `+1.819 (+0.5)` | `+0.011 (+0.5)` | `+2.603 (+1.8)` | `-0.009 (-1.3)` |
| **SIGNAL:** Pink + `0.20` rand-phase $f_0$ | `+1.269 (+56.5)` | `+1.373 (+32.1)` | **`+0.506 (+27.2)`** | `+1.089 (+46.1)` | **`+0.240 (+41.7)`** |

*Implementation note:* The identical kernel-matched construction applies directly to the 147-bp DPSS `q147` kernel in `decompose.rs:1235` (where the wider 147-bp DPSS window allows an even tighter 6-sideband bracket with $\|\alpha\|_2^2 \approx 0.7\text{–}1.2$, eliminating the `SBS17b`/`XR-seq` anomalies at the source). At `mr = 6`, adding 2 outer sidebands (`M = 8` spanning `[0.040, 0.073] ∪ [0.122, 0.185]`) or dropping `sin(2πf)` when signals are strand-symmetrized reduces $\|\alpha\|_2^2$ from `5.33` to `~1.4`, closing the small SNR gap on unmasked windows.

---

## 2. Rescuing `Q4` (Unoriented SHL Offset) Under Realistic `20% Phased + 80% Jittered` Mixtures

### 2.1 Why Current `Q4` Collapsed in Pass 17–19

In `translational.rs:1383–1453` (`fit_symmetric_shl_comp` and `fit_symmetric_shl_stft`) and `2263–2275`, `Q4` fits a **single-component pure-offset model**,
$$y(x) \approx a + b \cdot \tfrac{1}{2}\big(T(x + s) + T(x - s)\big), \qquad s \in [0, 80]\,\mathrm{bp},$$
to `delta_gc(x)` and `delta_p_incoh(x)`, gated behind `is_rot_core` (`translational.rs:2272`). This architecture has **two fatal mathematical flaws**:

1. **Fourth-Cumulant Degeneracy Between Gaussian Jitter and Symmetric $\pm s$ Splitting:**  
   For a bell-shaped single-nucleosome envelope $T(x) \approx A e^{-x^2/(2\sigma_T^2)}$ ($\sigma_T \approx 42\text{--}50\,\mathrm{bp}$ for GC and 81-bp Hann STFT):
   - A dyad-centered ($s=0$) set with positional jitter $\mathcal{N}(0, \sigma_J^2)$ has second moment $\sigma_T^2 + \sigma_J^2$.
   - A symmetric unoriented $\pm s$ split $\frac{1}{2}(T(x+s) + T(x-s))$ ALSO has second moment $\sigma_T^2 + s^2$!  
   Matching $\sigma_J = s$, their profiles agree to $O((s/\sigma_T)^4)$ (differing only in kurtosis by $-\frac{1}{12}(s/\sigma_T)^4$). For $s \le 35\,\mathrm{bp}$, Pearson $R^2$ between pure jitter and a split template exceeds **`0.95–0.98`** (matching Pass 18's empirical failure: pure jitter $\sigma = 30$ produced `s_incoh = 18.7` at $R^2 = 0.83$, `AUDIT_LOG.md:1871`).
2. **Mixture Gate Leakage (`20% Phased + 80% Jittered`):**  
   Under a mixture of $\pi = 20\%$ phased dyads ($s = 0$) plus $1 - \pi = 80\%$ jittered events ($\sigma_J = 30\,\mathrm{bp}$), the 20% phased minority easily clears `is_rot_core` (coherent power scales as $\pi^2 = 0.04$ of full dyad power, still $p \le 0.001$), while `delta_gc` and `delta_p_incoh` are **80% dominated by the broadened jittered dome**. The 1-component fit therefore outputs $\hat s \approx 21\text{--}30\,\mathrm{bp}$ with $R^2 > 0.90$ and tight bootstrap CIs, producing **`68–100%` false `IDENTIFIABLE_SHL` calls** (`AUDIT_LOG.md:2084`).
3. **Why Pass 17's Naive `s_coh` Failed Its Oracle (`AUDIT_LOG.md:1716`):**  
   Pass 17 tried fitting scalar `p_coh(x) = |Z_coh(x)|^2` with the linear sum $\frac{1}{2}(T_{\mathrm{coh}}(x+s) + T_{\mathrm{coh}}(x-s))$, ignoring the **complex interference cross-term** in $|\frac{1}{2}(A(x+s)e^{i\phi_+} + A(x-s)e^{i\phi_-})|^2$, which adds or subtracts a phase-oscillating central bump/notch that shifts the naive correlation peak away from truth (`0 → 10`, `36.5 → 25`, `70 → 80`).

### 2.2 The Rescue: Exact Closed-Form $C_2$-Symmetric Complex-Coherent + 2-Component Deconvolution

**Key Physical & Statistical Insight:**  
Rotational coherence decays with positional jitter $\sigma_J$ via the Debye–Waller factor $\exp(-2\pi^2 f_0^2 \sigma_J^2)$. At $\sigma_J = 10\,\mathrm{bp}$, attenuation is $1.5 \times 10^{-8}$; at $\sigma_J = 30\,\mathrm{bp}$, it is $10^{-73}$. Consequently:
- The **complex coherent profile $\bar Z_{\mathrm{coh}}(x)$** is **100% immune to any $\sigma_J \ge 5\,\mathrm{bp}$ jittered background**—it isolates **exclusively** the phased subpopulation!
- The **scalar envelopes** (`delta_gc(x)`, `Q_KM-log(x)`) observe the **full 2-component mixture** $\pi\,T_{\pm s}(x) + (1-\pi)(T * \mathcal{N}(0, \sigma_J^2))(x)$.

**Exact Twist-Invariant $C_2$-Symmetric Complex Model for Unoriented Anchors at $\pm s$:**  
For an unoriented event occurring with equal probability at $+s$ and $-s$ relative to a $C_2$-symmetric nucleosome dyad (with arbitrary unknown binding groove orientation $\theta_0$ and arbitrary local helical phase advance $\Delta\phi$—**never** rigidly assuming $\Delta\phi = 2\pi s / 10.3$, which would break under biological twist variation $10.0\text{--}10.7\,\mathrm{bp}$!):
$$\mathbb{E}[\bar Z_{\mathrm{coh}}(x)] = c\,e^{i\theta_0}\!\left(\tfrac{1}{2}A(x+s)\,e^{+i\Delta\phi} + \tfrac{1}{2}A(x-s)\,e^{-i\Delta\phi}\right) = e^{i\theta_0}\Big(u\,B_e(x; s) + i\,v\,B_o(x; s)\Big),$$
where $B_e(x; s) = \frac{1}{2}(A(x+s) + A(x-s))$ is **even**, $B_o(x; s) = \frac{1}{2}(A(x+s) - A(x-s))$ is **odd** (hence $\langle B_e, B_o \rangle = 0$ on any symmetric valid grid!), and $(u, v) = (c\cos\Delta\phi,\; c\sin\Delta\phi) \in \mathbb{R}^2$.

**Theorem (Closed-Form MLE over $(\theta_0, u, v)$):**  
Define the normalized complex projections $a_e(s) = \langle B_e(\cdot;s), \bar Z_{\mathrm{coh}}\rangle / \|B_e(\cdot;s)\|_2$ and $a_o(s) = (-i\,\langle B_o(\cdot;s), \bar Z_{\mathrm{coh}}\rangle) / \|B_o(\cdot;s)\|_2$ (with $a_o(0) \equiv 0$). Minimizing $\|\bar Z_{\mathrm{coh}} - e^{i\theta_0}(u B_e + i v B_o)\|_2^2$ analytically over real $(u, v)$ yields explained squared norm:
$$E(\theta_0; s) = \big[\mathrm{Re}(e^{-i\theta_0} a_e)\big]^2 + \big[\mathrm{Re}(e^{-i\theta_0} a_o)\big]^2 = \tfrac{1}{2}\big(|a_e|^2 + |a_o|^2\big) + \tfrac{1}{2}\mathrm{Re}\!\Big(e^{-i 2\theta_0}\big(a_e^2 + a_o^2\big)\Big),$$
whose exact global maximum over $\theta_0 \in [-\pi, \pi)$ is computed in 5 FLOPs with zero iterative optimization:
$$\max_{\theta_0,\,u,\,v} E(\theta_0; s) = \frac{1}{2}\Big(|a_e(s)|^2 + |a_o(s)|^2 + \big|a_e(s)^2 + a_o(s)^2\big|\Big), \qquad \mathrm{RSS}_Z(s) = \|\bar Z_{\mathrm{coh}}\|_2^2 - \max_{\theta_0,u,v} E(\theta_0; s).$$
*(Crucial property: true $C_2$-symmetric $\pm s$ signals yield identical phase $e^{i 2\theta_0}$ on both $a_e^2$ and $a_o^2$, achieving 100% signal capture at any helical twist, whereas unstructured complex noise has mismatched phases, shrinking $|a_e^2 + a_o^2|$ automatically!)*

**Joint Nested Deconvolution Test (`M_SHL` vs `M_jitter`):**  
Couple $\mathrm{RSS}_Z(s)/\hat\sigma_Z^2$ with a 2-component non-negative least-squares (NNLS) fit to the scalar envelope $Y(x)$ (`Q_KM-log` / `delta_gc`):
$$Y(x) = \beta_0 + \beta_1\,T_{\pm s}(x) + \beta_2\,(T * \mathcal{N}(0, \sigma_J^2))(x), \qquad \beta_1 \ge 0,\; \beta_2 \ge 0,$$
profiling over $\sigma_J \in \{0, 10, 20, 30, 45, 65\}\,\mathrm{bp}$. Compare the full model $M_{\mathrm{SHL}}$ ($\min_{s \ge 0} \mathcal{L}(s)$) directly against the **nested dyad+jitter null $M_{\mathrm{jitter}}$** ($\mathcal{L}(s = 0)$) via autocorrelation-adjusted log-likelihood gain $\Delta\ell = \frac{1}{2} c_{\mathrm{eff}}(\mathcal{L}(0) - \min_s \mathcal{L}(s))$ (where $c_{\mathrm{eff}} \approx 1/6$ accounts for the 81-bp Hann STFT step-5 correlation length, calibrated by macro-block bootstrap / permutation). Require both significant coherent presence, $\Delta\ell > 6.0$ (BIC > 8), and $\hat s \ge 10\,\mathrm{bp}$.

### 2.3 Synthetic Mixture Benchmark (`N = 25,000`, 80 Replicates/Scenario)

| Mixture Scenario (80 replicates each) | Current 1-Comp $\hat s$ (`R²`) | Current False/True Pass% | **Proposed $C_2$-Joint $\hat s$ (`Δℓ`)** | **Proposed `IDENTIFIABLE_SHL`%** |
|---|---:|---:|---:|---:|
| A: `100%` pure dyad (`s = 0`) | `3.8 bp (0.99)` | `22.5%` (FP!) | `3.2 ± 2.4 bp (0.8)` | **`0.0%` (FP eliminated)** |
| B: `100%` pure jitter (`σ = 30`) | `24.9 bp (0.98)` | `1.2%` | `49.4 ± 25.7 bp (1.6)` | **`2.5%` (null calibrated)** |
| **C: `20%` dyad(`s=0`) + `80%` jitter(`30`)** | **`20.9 bp (0.99)`** | **`100.0%` (CATASTROPHIC FP!)** | **`6.6 ± 5.0 bp (0.8)`** | **`0.0%` (RESCUED!)** |
| D: `100%` SHL `±36.5` (PFV-like, twist `10.3`) | `35.9 bp (0.98)` | `100.0%` | **`36.8 ± 1.1 bp (925.2)`** | **`100.0%`** |
| **E: `20%` SHL `±36.5` + `80%` jitter(`30`)** | `27.4 bp (0.98)` (`-9.1` bias!) | `100.0%` | **`36.2 ± 2.5 bp (36.2)`** | **`100.0%` (UNBIASED!)** |
| **E2: `20%` SHL `±36.5` + twist `10.5 bp`!** | `27.4 bp (0.98)` | `100.0%` | **`36.2 ± 2.5 bp (29.3)`** | **`100.0%` (TWIST-INVARIANT!)** |
| F: `30%` SHL `±20.0` + `70%` jitter(`35`) | `25.9 bp (0.98)` (`+5.9` bias!) | `100.0%` | **`20.5 ± 2.7 bp (27.6)`** | **`100.0%` (UNBIASED!)** |

**Boundary of Identifiability (Honest Scope):** When the phased fraction itself is pure jitter ($\pi = 0$), coherent SNR vanishes and the gate cleanly returns `DYAD_OR_JITTER_NULL` (avoiding the fourth-cumulant trap). When $\pi \ge 15\text{--}20\%$ is rotationally phased—precisely the regime that broke `Q4` in Pass 19—$C_2$-Joint deconvolution separates $s=0$ + jitter from $s > 0$ + jitter cleanly and without bias. For **oriented anchors (`Q2`)**, the identical 2-component deconvolution replaces $B_e, B_o$ with a single shifted complex kernel $c e^{i\theta_0} A(x - d)$ plus jittered background $(T * \mathcal{N}(0, \sigma_J^2))(x - d_{\mathrm{bg}})$, cleanly separating oriented phased dyad distance $d$ from broad unphased chromatin domains.

---

## 3. Rescuing `Q1`, `Q2`, and `Q3`: FWER Calibration, GC Sign-Inversion Catch, and Template-Free Variable-NRL (`145–220 bp`) Estimation

### 3.1 Root Causes of `Q1` Null FPR (`14–25%`) and Latent `mm9` GC Sign Inversion

1. **Unadjusted 4-Channel Multiplicity (`translational.rs:2042–2073`):**  
   `is_all_null` (`translational.rs:2058–2061`) requires all four unadjusted two-sided tests (`q1_coh_cmf`, `q1_inc_cmf`, `q1_gc_cmf`, `q1_pat_cmf`) to satisfy $p > 0.05$; any single marginal hit forces `MIXED_OR_MODERATE` or `LINKER_NFR_ENRICHED`. Under realistic inter-channel correlations ($r(\mathrm{GC}, \mathrm{polyAT}) = -0.75$, $r(p_{\mathrm{coh}}, \mathrm{incoh}) = +0.15$), our 2,000-replicate simulation gives **`17.15%` FWER** (matching the `14–25%` empirical null FPR in Pass 18–19!).
   - **Fix:** Compute a **shared-sign-flip Joint Max-$|T|$ / Holm-Bonferroni omnibus gate** across the macro-block Rademacher flips (`eval_linear_contrasts` + `eval_pcoh_contrast` currently use separate seeds `seed + 11..14`, `translational.rs:2034–2037`; sharing ONE Rademacher sign vector per permutation across all channels preserves exact empirical cross-channel correlation and yields exact **`5.00%` FWER**!).
   - Replace the arbitrary, scale-dependent `q1_pcoh_floor = 0.02` (`translational.rs:52, 2043`, which misses `UV_CPD_Cell = +0.0101`!) with a **scale-free narrowband selectivity ratio** $R_{\mathrm{nb,core}} = \bar P_{\mathrm{coh,core}}(f_0) / \max(\hat S_{\mathrm{sb,coh,core}}, \epsilon) \ge 2.0$ paired with `coh_on_minus_sb_core` $p \le \alpha$.
   - Fix the misleading `p_coh` z-score (`null SD = 0.53–0.60`, `AUDIT_LOG.md:1862`): `leave_one_out_pcoh_from_flat` (`translational.rs:927–939`) is a **degenerate U-statistic** (centered quadratic form $\frac{|\sum Z_b|^2 - \sum |Z_b|^2}{N^2 - \sum n_b^2}$) whose multinomial bootstrap (`translational.rs:1034–1095`) inflates null variance $\approx 2\times$ via duplicate-block diagonal terms. Report exact Rademacher permutation $p$ and percentile CI (or use the exact degenerate U-statistic Hoeffding variance $\hat V_{\mathrm{U}} = \frac{4}{D^2}\sum_{b < b'} \big(\mathrm{Re}(Z_b Z_{b'}^*)\big)^2$ where $D = (\sum_b n_b)^2 - \sum_b n_b^2$, rather than `obs_diff / sd_boot`).

2. **Latent GC Dome Sign-Inversion Bug in `mm9_translational_template_dev.json` vs `translational.rs`:**  
   Inspecting the repo's own frozen `investigations/translational_positioning/results/mm9_translational_template_dev.json` reveals a striking internal contradiction:
   - Mouse ESC H4S47C chemical dyads have **`dGC_cmf = -0.00762`**, **`dPAT_cmf = +0.00550`**, **`dome_gc_inner = -0.01414`**, **`trough_gc_linker = +0.00532`**, **`neighbor_gc_core = -0.00797`** (AT-rich dyad core, GC-rich linker!), and **`gc_fwhm_bp = 0.0`** (because `fwhm_center` at `translational.rs:1456` initializes `peak = 0.0` and only searches `v > peak`!).
   - Yet `translational.rs:2047–2057` and `2253–2257` hardcode **`GC > 0, polyAT < 0` as CORE** and **`GC < 0, polyAT > 0` as LINKER**! If rotational coherence is attenuated by slight jitter, mouse ESC chemical dyads themselves are misclassified as `LINKER_NFR_ENRICHED` / `LINKER_DIP_INVERTED`!
   - Worse, `best_shift_comp` (`translational.rs:1323–1351`) and `fit_symmetric_shl_comp` (`translational.rs:1383–1416`) maximize **signed $+r$** against `t.gc_401`! Applying the AT-core mouse template `t.gc_401` to any GC-core organism/assay (human/yeast MNase, mammalian GC-rich exons) yields $r(d=0) \approx -0.9$, actively **anti-aligning the core onto the linker ($\pm 95\,\mathrm{bp}$ shift error)**!
   - **Fix:** Lead `Q1`–`Q4` with **universally positive-on-core rotational channels (`p_coh` and unbiased `Q_KM-log`)**, and treat `delta_gc`/`delta_poly_at` as **sign-unconstrained** compositional channels (fitting free signed amplitude $\beta_{\mathrm{GC}} \in \mathbb{R}$, never hardcoding GC-positive cores across eukaryotic clades/assays).

### 3.2 Hardcoded Mouse NRL (`~186–190 bp`) Failure & Template-Free Variable-NRL Engine (`145–220 bp`)

Current `translational.rs` hardcodes mouse ESC nucleosome spacing in three places:
1. `TranslationalTemplate` (`translational.rs:68–73`, built by `build_mm9_template.py` from `mm9` ESCs: empirical `incoh_81` neighbor peak at `+190 bp`, `gc_401` neighbor trough at `+191 bp`).
2. `Q1` flank mask `|x| in [105, 195]` (`translational.rs:2020, 2428`) and `Q3` bands `trough_linker = [85, 115]`, `neighbor_core = [160, 200]` (`translational.rs:2236–2241`).
3. Fixed `HALF_WIN = 250` (`COMP_HALF = 200`, `translational.rs:13–19`): at $\pm 200\,\mathrm{bp}$, an array with $\mathrm{NRL} \ge 200\,\mathrm{bp}$ (human differentiated cells, erythrocytes, sea urchin) fits $\le 1.0$ repeat per side (Rayleigh frequency resolution $\Delta f = 1/400 = 0.0025\,\mathrm{bp}^{-1}$, corresponding to $\Delta\mathrm{NRL} \approx \pm 85\,\mathrm{bp}$!). Meanwhile, on ***Paramecium* (`NRL = 151 bp`)**, `flank_mask = [105, 195]` averages squarely over the $+1/-1$ neighbor nucleosome cores at $\pm 151\,\mathrm{bp}$, slashing `Q1` core-minus-flank amplitude by **`2.7×` vs mouse ESC and `7.0×` vs sea urchin**!

**Proposed Template-Free Variable-NRL Architecture:**
1. **Configurable Window Radius (`half_win = 250` default fast mode; `half_win = 550` array-NRL mode):**  
   At `±500 bp` usable span ($1001\,\mathrm{bp} \approx 4.5\text{--}6.6$ repeats across `NRL ∈ [145, 220] bp`), Rayleigh resolution tightens $2.5\times$ to $1/1000\,\mathrm{bp}^{-1}$, enabling sub-3-bp NRL precision. Crucially, to prevent mammalian unique-mappability attrition across `1,101 bp` contiguous windows (`expand_win147_to_win501` currently requires 100% repeat-free `501 bp`), the `±550 bp` mode pairs directly with **§4's per-locus multi-hole masking** so isolated flank repeats are masked out rather than discarding events.
2. **Parametric Kornberg–Stryer Damped-Comb Model (Zero Species Template Needed!):**  
   Model the translational array profile (`P_coh`, `Q_KM-log`, and sign-free `delta_gc`) directly from first principles as a damped statistical-positioning nucleosome array:
   $$E_{\mathrm{array}}(x;\, d, \mathrm{NRL}, \gamma, \sigma_0, \sigma_{\mathrm{step}}) = \sum_{k=-K}^{K} \gamma^{|k|}\,\exp\!\left(-\frac{(x - d - k\cdot\mathrm{NRL})^2}{2\big(\sigma_0^2 + |k|\sigma_{\mathrm{step}}^2\big)}\right),$$
   where $\sigma_0$ is anchored by the physical 147-bp core + STFT Hann convolution ($\sigma_0 \approx 42\,\mathrm{bp}$ for GC, $46\,\mathrm{bp}$ for 81-bp STFT), $\sigma_{\mathrm{step}} \in [0, 35]\,\mathrm{bp}$ captures cumulative linker-length variance (Kornberg–Stryer random-walk damping), $\gamma \in [0, 1]$ is array decay, $\mathrm{NRL} \in [145, 220]\,\mathrm{bp}$ is the free array pitch, and $d \in [-\mathrm{NRL}/2, +\mathrm{NRL}/2]$ is the oriented dyad offset (`Q2`, fixed $d=0$ or symmetric $\pm s$ for unoriented `Q3`/`Q4`).
3. **Envelope Demodulation & Cross-Gyre Rotational Coherence:**  
   - *Envelope spectrum:* Compute the multitaper/Hann periodogram of the unbiased `P_coh(x)` and `Q_KM-log(x)` envelopes over $f_{\mathrm{NRL}} \in [1/220, 1/145]\,\mathrm{bp}^{-1}$ to initialize $\widehat{\mathrm{NRL}}$ rapidly before profiling $(d, \mathrm{NRL})$.
   - *Cross-gyre coherence (distinguishing rotationally quantized vs decoupled linkers):* Compute the leave-one-block-out spatial cross-coherence across macro-blocks $b \neq b'$:
     $$C_{\mathrm{gyre}}(\Delta) = \frac{\sum_{x} \sum_{b \neq b'} Z_{\mathrm{coh}}^{(b)}(x)\,Z_{\mathrm{coh}}^{(b')*}(x + \Delta)}{\sum_{x} \sum_{b \neq b'} |Z_{\mathrm{coh}}^{(b)}(x)|\,|Z_{\mathrm{coh}}^{(b')}(x+\Delta)|}, \qquad \Delta \in [145, 220]\,\mathrm{bp}.$$
     $|C_{\mathrm{gyre}}(\widehat{\mathrm{NRL}})|$ directly tests whether adjacent nucleosomes maintain quantized rotational registry ($10n$ vs $10n+5$ linker rule; $\arg C_{\mathrm{gyre}}(\widehat{\mathrm{NRL}})$ measures the inter-nucleosome helical phase jump!), while `Q_KM-log(x)` detects arrays even when variable linker lengths decouple rotational phase across neighbors.
   - *Adaptive `Q1`/`Q3` bands:* Once $\widehat{\mathrm{NRL}}$ is estimated (or user-specified for a known clade), set `trough_linker` to $[\frac{1}{2}\widehat{\mathrm{NRL}} - 15,\; \frac{1}{2}\widehat{\mathrm{NRL}} + 15]$ and `neighbor_core` to $[\widehat{\mathrm{NRL}} - 25,\; \widehat{\mathrm{NRL}} + 25]$, fixing `Q1` flank contamination on short-NRL ciliates and fungi automatically.

### 3.3 Five-Clade Variable-NRL Synthetic Benchmark (30 Replicates/Clade)

| Clade & Ground Truth `(NRL, d)` | Hardcoded Mouse `Q1 cmf` (at $d=0$) | Hardcoded Mouse `Q2` $\hat d$ (bp) | Template-Free `±200 bp` ($\widehat{\mathrm{NRL}}$ / $\hat d$) | **Template-Free `±500 bp` ($\widehat{\mathrm{NRL}}$ / $\hat d$)** |
|---|---:|---:|---:|---:|
| *Paramecium* (`NRL=151, d=+25`) | **`+0.0518` (2.7× attenuated!)** | `+29.3 ± 4.0` (`+4.3` bias) | `152.9 ± 4.9` / `+26` | **`151.5 ± 2.3` / `+25`** |
| *S. cerevisiae* (`NRL=165, d=-35`) | **`+0.0582` (2.4× attenuated!)** | `-36.8 ± 4.0` | `164.9 ± 5.2` / `-35` | **`165.2 ± 2.0` / `-36`** |
| Mouse ESC (`NRL=186, d=+40`) | `+0.1414` (baseline) | `+39.8 ± 2.4` | `186.4 ± 4.1` / `+40` | **`185.7 ± 2.8` / `+41`** |
| Human somatic (`NRL=202, d=-20`) | `+0.2423` | `-19.8 ± 2.7` | `201.8 ± 5.8` / `-20` | **`202.6 ± 2.4` / `-20`** |
| Sea urchin (`NRL=220, d=+55`) | `+0.3628` | `+51.5 ± 3.5` (`-3.5` bias) | `219.6 ± 3.7` / `+55` | **`220.7 ± 1.8` / `+55`** |

---

## 4. Fast Arbitrary / Asymmetric Masking (`[mask_lo, mask_hi]` & Multi-Hole Windows)

### 4.1 Code Audit of Current Masking Limitations

1. **Symmetric Single-Hole Assumption (`translational.rs:367–435`):** `StftProjectors::build(mask_radius: i32)` filters `ts.abs() > m_rad` (`lines 385, 417`), making asymmetric biological anchors impossible without wasting huge flanking regions (e.g., masking a Pol III tRNA `[0, +80]` symmetrically as `[-80, +80]` destroys the entire upstream `-1` nucleosome and TFIIIB footprint!).
2. **Hard Two-Slice Panic / Silent Corruption (`translational.rs:246–259`):** `split_contiguous_ranges` scans `keep.windows(2)` for **at most one** discontinuity (`debug_assert_eq!((r1.end - r1.start) + (r2.end - r2.start), keep.len())`). Any multi-hole mask (e.g., TIR `[-4, +10]` plus a 15-bp indel or adjacent exon `[+45, +60]`) **panics in debug builds and silently includes the second masked hole in release builds!**
3. **Rank Deficiency & Conditioning Blowup Under Wide Asymmetric Masks (`translational.rs:276–346`):** For a Pol III tRNA `[0, +80]`, STFT windows at `xg = +40` have `m = 0` kept steps and windows at `xg = +20, +60` retain only `W_keep = 9.1%` of the Hann window weight (`m = 20` edge-tail steps). Current `solve_gls_single_window` neither flags empty/ill-conditioned grid points nor excludes them from `core_mask`/`flank_mask` or `Q2`/`Q4` fits, producing `det.max(1e-18)` garbage (`~1e18`) or huge variance spikes.

### 4.2 Two-Regime Exact Arbitrary-Mask GLS Architecture

#### Regime A — Fixed Anchor-Relative Multi-Hole Masks (`MaskSpec = Vec<(f64, f64)>`)
Applies when all events share an anchor-relative mask in strand-oriented coordinates (e.g., Pol III tRNAs `[0, +80]`, ciliate TIRs `[-4, +10]`, fixed-width motifs, or multi-hole `[(-4, 10), (45, 60)]`). Because `extract_win_dinuc_and_poly` (`translational.rs:500–524`) already reverse-complements `-` strand windows into canonical `5'→3'` anchor coordinates, **a single precomputed `StftProjectors` serves both strands.**
- **Multi-span contiguous dispatch:** Replace `(Range<usize>, Range<usize>, usize)` with a compact flat span table `spans: SmallVec<[(usize, usize, usize); 4]>` (`(sig_start, len, proj_offset)`), preserving zero-branch SIMD-friendly contiguous dot products for 1, 2, 3, or $H$ holes.
- **Centroid-recentered detrending:** For asymmetric surviving support $\mathcal{U}_g$, replace $u_s = (t_s - x_g)/h$ in `solve_gls_single_window` with $u_s = (t_s - \bar t_g)/h$ where $\bar t_g = \sum_{\mathcal{U}_g} w_s t_s / \sum_{\mathcal{U}_g} w_s$. This spans the **exact same quadratic polynomial subspace** while eliminating collinearity of $\{1, u, u^2\}$ on one-sided windows.
- **Explicit Support & Conditioning Gate (`valid_grid: [bool; STFT_LEN]`):** Mark grid point $g$ as `VALID` iff:
  $$m_g \ge 15, \qquad W_{\mathrm{keep}}(g) = \frac{\sum_{s \in \mathcal{U}_g} w_s}{\sum_{s \in \mathcal{W}_g} w_s} \ge 0.35, \qquad \kappa(G_{2\times 2}(g)) = \frac{\lambda_{\max}(G_2)}{\lambda_{\min}(G_2)} \le 10.0,$$
  where $G_2$ is the $2\times 2$ harmonic Schur-complement Gram matrix. Masked-out grid points emit `NaN` in profiles and are automatically excluded from `core_mask`, `flank_mask`, `Q2`/`Q3`/`Q4` fits, and kernel-matched weight solves (§1.3).

*Verified Conditioning Sweep on Pol III tRNA Asymmetric Mask `[0, +80]` (`STFT_HALF_W = 40`):*

| `xg` | `m_keep` | `W_keep` | `cond(G2)` | `inv_L2` | Gate Status |
|---:|---:|---:|---:|---:|---|
| `-60, -40` | `80` | `1.000` | `1.00` | `3.651` | `VALID` (upstream nucleosome fully intact!) |
| `-20` | `60` | `0.909` | `1.03` | `3.369` | `VALID` |
| `0` | `40` | `0.500` | `1.10` | `2.550` | `VALID` (half-Hann edge well-conditioned) |
| **`+20`** | **`20`** | **`0.091`** | `1.52` | `1.660` | **`MASKED_OUT` (low support)** |
| **`+40`** | **`0`** | **`0.000`** | **`∞`** | **`NaN`** | **`MASKED_OUT` (empty window safely excluded)** |
| **`+60`** | **`20`** | **`0.091`** | `1.52` | `1.660` | **`MASKED_OUT` (low support)** |
| `+80` | `40` | `0.500` | `1.10` | `2.550` | `VALID` |
| `+100, +120` | `60–80` | `0.909–1.000` | `1.00–1.03` | `3.369–3.651` | `VALID` (downstream nucleosome intact!) |

#### Regime B — Fast Per-Event Variable Multi-Hole Masking: Exact $O(15 H)$ Prefix-Sum $5 \times 5$ GLS
When each event $i$ has its **own** variable mask $\mathcal{H}_i = \bigcup_{h=1}^H [a_h, b_h]$ (variable-length exons, variable-length indels/IESs, or per-locus RepeatMasker holes inside `±550 bp` NRL windows), rebuilding `solve_gls_single_window` per event × 81 positions × 7 frequencies is prohibitively slow ($O(m \cdot 567)$ per event).

**Exact $O(15 H)$ Normal-Equation Prefix-Sum Formulation:**  
For each STFT window $g$ and frequency $f$, let $\phi_s = [1, u_s, u_s^2, \cos(2\pi f t_s), \sin(2\pi f t_s)]^\top \in \mathbb{R}^5$. Precompute **once** two symmetric $5\times 5$ prefix-sum tables (15 unique `f64`s per step, total memory $< 2\,\mathrm{MB}$ across all 81 windows × 7 frequencies!):
$$P_A[k] = \sum_{s < k} w_s\,\phi_s\phi_s^\top, \qquad P_M[k] = \sum_{s < k} w_s^2\,\phi_s\phi_s^\top.$$
For an event with $H$ arbitrary holes $[a_h, b_h]$ inside window $g$:
1. Zero the masked entries in $d_s$ ($O(|\mathcal{H}_i|)$).
2. Accumulate the 5-vector $b_{\mathcal{U}} = \sum_{s \in \mathcal{W}_g} w_s \phi_s d_s \in \mathbb{C}^5$ (**note:** the first 3 polynomial moments $\sum w_s u_s^p d_s$, $p \in \{0,1,2\}$, are **shared across all frequencies $f_0, \dots, f_M$**, cutting work further!).
3. Obtain the **exact** masked Gram matrices in $O(15 H)$ subtractions (independent of hole lengths!):
   $$A_{\mathcal{U}} = A_{\mathrm{full}} - \sum_{h=1}^H \big(P_A[b_h] - P_A[a_h]\big), \qquad M_{\mathcal{U}} = M_{\mathrm{full}} - \sum_{h=1}^H \big(P_M[b_h] - P_M[a_h]\big).$$
4. Solve the $5 \times 5$ SPD system $A_{\mathcal{U}} \hat\beta = b_{\mathcal{U}}$ via unrolled Cholesky (~40 FLOPs) to obtain the **exact** masked GLS complex coefficient $z = \hat\beta_3 - i\hat\beta_4$ and the **exact** implied projector L2 norm without ever materializing the length-81 projector vector:
   $$\|p_{\mathcal{U}}\|_2^2 = \sum_{s \in \mathcal{U}} (p_{r,s}^2 + p_{i,s}^2) = \big(A_{\mathcal{U}}^{-1} M_{\mathcal{U}} A_{\mathcal{U}}^{-1}\big)_{3,3} + \big(A_{\mathcal{U}}^{-1} M_{\mathcal{U}} A_{\mathcal{U}}^{-1}\big)_{4,4}.$$

**Exact Machine-Precision Verification (`sim4_arbitrary_mask_prefix_gls`, `xg = 0, F0`):**

| Arbitrary Mask Configuration | Max $|\Delta z|$ vs Gram–Schmidt | Max $|\Delta(\mathrm{inv\_L2})|$ | `cond(A)` | `W_keep` |
|---|---:|---:|---:|---:|
| Symmetric `[-6, +6]` | **`1.24e-16`** | **`0.00e+00`** | `43.1` | `0.705` |
| Ciliate TIR `[-4, +10]` | **`2.29e-16`** | **`4.44e-16`** | `43.8` | `0.663` |
| Asymmetric Pol III `[0, +30]` | **`4.44e-17`** | **`0.00e+00`** | `45.1` | `0.512` |
| 3-Hole `[-20,-12] ∪ [5,15] ∪ [25,30]` | **`1.86e-16`** | **`8.88e-16`** | `34.6` | `0.630` |

**Exact Twin-Mask Exchangeability Requirement (Critical for Null Calibration):**  
Per-event variable masks preserve exact `1:K` K-twin null exchangeability **if and only if** each twin $j$ is evaluated under the **same relative mask** as its paired event $i$:
- *Anchor-defined variable masks* (e.g., tRNA/exon/indel span $[0, L_i]$): apply event $i$'s mask $\mathcal{H}_i$ identically to event $i$ and all $K$ of its twins $j \in \{1,\dots,K\}$ (analogous to twin strand inheritance at `translational.rs:1813`).
- *Per-locus genomic masks* (e.g., RepeatMasker / low-mappability holes in `±550 bp` flanks that differ between loci): evaluate each event–twin pair $(i, j)$ on their **symmetric union mask** $\mathcal{H}_{i,j} = \mathcal{H}_i^{\mathrm{rel}} \cup \mathcal{H}_j^{\mathrm{rel}}$ (discarding pair $(i, j)$ at grid point $g$ if the union fails the `W_keep >= 0.35` gate). Because $\mathcal{H}_{i,j} = \mathcal{H}_{j,i}$, event and twin remain strictly exchangeable under the null!

---

## 5. Minor & Edge-Case Improvements (Separate Side-List)

The following concrete code-level edge cases and minor inefficiencies were identified during our line-by-line audit of `rust/corduroy-core/src/translational.rs` and should be tracked separately from the four major upgrades above:

1. **Hardcoded `100_000 bp` macro-block size breaks compact non-model genomes (`translational.rs:1715, 1899`):**  
   `let mb_id = (ci as i64) * 1_000_000 + (p / 100_000);` combined with `if b < 10` aborts or severely reduces block count $B$ on compact genomes (*S. cerevisiae* `chr1 = 230 kb` → 2 blocks; *Paramecium* MAC scaffolds `50–500 kb`). Make `macro_block_bp` configurable in `TranslationalConfig` (e.g., `10_000` or `25_000` for compact/fungal/ciliate genomes, `100_000` for mammalian genomes), and use a `(ci, block_idx)` tuple key instead of `ci * 1_000_000` to avoid any scaffold-count or chromosome-length overflow.
2. **Unconditional computation of retired `TWIST_ANCHORS` (`translational.rs:21, 408–432, 1844–1870, 2275–2293`):**  
   The 7 twist anchors (`twist_half = 21.0`, Rayleigh resolution $\Delta f = 1/42 = 0.024\,\mathrm{bp}^{-1}$, 4× wider than the entire `on_freqs` span `0.0057`) were retired in Pass 17 (`AUDIT_LOG.md:1726`), yet `scan()` still builds `7 × 13 = 91` GLS projectors and runs `91` dot products per macroblock unconditionally. Gate behind an opt-in config flag (`compute_twist: false` by default) or deprecate.
3. **`fwhm_center` breaks on negative domes, central dips, and noisy single-bp dips (`translational.rs:1455–1486`):**  
   Initializes `peak = 0.0` (so negative domes like `mm9` `delta_gc` return `0.0`!) and stops immediately at the first bin `< half` moving outward from `x = 0` (so any central dip from an SHL offset or mask edge yields `0.0`). Replace with peak-centered linear-interpolated FWHM using `|v|` (or signed peak sign) over smoothed profiles.
4. **Silent `n_boot.min(200)` cap on `Q2`/`Q4` template bootstraps (`translational.rs:2115`):**  
   `let n_b_tmpl = cfg.n_boot.min(200).max(2);` silently ignores `cfg.n_boot > 200` (e.g. `n_boot = 1000`), yielding noisier `Q2`/`Q4` percentile CIs than requested. Respect `cfg.n_boot` directly or expose `n_boot_template`.
5. **Lag-edge variance inflation in `best_shift_*` & `fit_symmetric_shl_*` (`translational.rs:1323–1453`):**  
   Overlap length shrinks from `361` points at `d = 0` to `~200` points at `d = ±175 bp`, inflating sampling variance of Pearson $r$ near boundaries and causing null profiles to pile up at `±175 bp` (`UV_CPD_Naked` $r = 0.80$ at `+175`, `AUDIT_LOG.md:1711`) and `s = 80 bp`. Fix the evaluation overlap to a constant support window (or penalize by effective $n_{\mathrm{eff}}(d)$ via Fisher-$z$ $\sqrt{n_{\mathrm{eff}}(d)-3}\,\mathrm{atanh}(r)$).
6. **One-pass Pearson floating-point cancellation (`translational.rs:1309–1321`):**  
   `finalize_streaming_pearson` uses `cnt * sxx - sx * sx`, which loses precision if a user passes an uncentered template with a large mean offset (e.g., raw GC `~0.50`). Pre-center templates or use two-pass / Welford sums.
7. **Exact $\sqrt{2}$ degenerate-null SE inflation in `compare_pair` (`translational.rs:2507–2544`):**  
   In `compare_pair`, the Hajek linear influence `psi[bi]` (`line 2518`) counts each off-diagonal block pair $(b, b')$ twice when forming $\sum_b \psi_b^2$ under the degenerate null ($\mathbb{E}[Z_b] = 0$), yielding $\mathrm{SE}_{\mathrm{lin}} = \sqrt{2}\,\mathrm{SD}(\hat\theta)$ and explaining the observed null $z$ SD of `0.67–0.69` (`AUDIT_LOG.md:1918, 2107`). Apply the exact Hoeffding second-order U-statistic variance correction (subtracting half of the degenerate pair-sum variance) or report permutation $p$ as the sole test statistic.
8. **Silent strand loss on duplicate coordinates (`translational.rs:1587–1588`):**  
   `valid_pairs.sort_by_key(|&(p, _)| p); valid_pairs.dedup_by_key(|x| x.0);` silently drops one strand if an anchor coordinate `p` appears on both `+` and `-` strands (e.g., palindromic cuts). Deduplicate on `(p, strand)` or explicitly warn/randomize tie-breaking.
9. **Missing sparse-band fallback & wasted twin matching when `use_twins == false` (`translational.rs:1696–1720`):**  
   Unlike `scan.rs`, `TranslationalCorpus::scan_to_macroblocks` lacks a `[d_min, d_max] -> [d_min, d_max_fallback]` band fallback for sparse/repeat-rich non-model genomes, and still runs `sample_k_twins_mh` (dropping unmatched events!) even when `cfg.use_twins == false`.
10. **Extra 2-bp boundary guard in `expand_win147_to_win501` (`translational.rs:196–215, 1578`):**  
    Bounds `252..l-252` require 2 extra bases beyond `HALF_WIN = 250` (consistent with `p >= 252 && p + 252 < l` at `line 1578`, harmless on long chromosomes, minor cleanup to `250..l-250` when parameterizing `half_win`).

---

## Appendix: Reproducibility of Read-Only Synthetic Simulations

All quantitative results in Tables 1–4 were produced by read-only synthetic DSP scripts (`sim_core04.py` and `sim_core04_v2.py`, executed in WSL `chimera` Python 3.12 / NumPy 2.5.5 / SciPy 1.18.1) reading only the bundled static template `weft_phase/data/mouse_esc_templates_v1.json` and the frozen mouse DEV template `investigations/translational_positioning/results/mm9_translational_template_dev.json` (zero reads of any held-out split or `VAL_DEV`/`VAULT_FINAL` data).
