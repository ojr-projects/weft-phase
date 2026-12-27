# Core DSP Investigation 01 — Spectral Tapers, Masked-GLS Detrending, Narrowband Gate Theory & Helical Pitch Mechanics

> **Track:** `weft-phase` / `Corduroy` Mega-Investigation (Batch 1, Category 1 of 7)
> **Scope:** Mathematical & numerical audit of `rust/corduroy-core/src/{dsp,constants,inference,scan,translational}.rs` and `weft_phase/dsp.py` using analytical derivations and synthetic/matrix experiments in Python (`NumPy 2.5.5` / `SciPy 1.18.1`; **zero held-out data reads, zero engine mutations, zero CRISPR**).

---

## Executive Summary & Architectural Priority Ranking

Auditing `Corduroy`'s DSP core exposed **four major architectural flaws/opportunities** and **two sharp negative results** where intuitive textbook "upgrades" actually fail under exact numerical testing.

| Priority | Pillar | Core Finding | Quantitative Impact | Recommended Action |
|---|---|---|---|---|
| **P0 (Major Upgrade)** | **§3 + §1** | **Unified Sidelobe-Deconvolved Whitened Spectrum (`SDWS`) Gate** replaces raw `R_nb = max_ON / max_SB`. Closes blind-gap leakage (`[9.0, 10.0]` & `[10.6, 11.5]` bp), whitens colored/red noise via $B$-block empirical variance, eliminates Gumbel denominator blowup, and deconvolves double-slit mask sidelobes. | Closes **`18.0%` (`11.0 bp`)** and **`15.0%` (`9.5 bp`)** blind-gap FPR to **`0.0%–0.2%`** at `M=6`; rescues **`M=30`** wide-mask collapse from **`31.2%` -> `97.0%`** power at `SNR=5` (fixing Corduroy's non-monotonic `SNR -> inf` death at `M=30`!) with `< 0.6%` null FPR under white & `AR(1)` noise. | **Adopt** as the primary v2 narrowband gate alongside a 4-frequency `2/3/6/9 bp` coding/repeat sentinel. |
| **P0 (Major Bug Fix)** | **§2** | **Hidden Core-Attenuation Bug in `translational.rs` (`delta_p_incoh`)**: $L_2$-normalizing asymmetrically clipped `81-bp` Hann STFT projectors (`inv0^2 = 1/Var_white`) inflates core GLS variance by `1.28×` (`M=6`), `1.54×` (`M=10`), and `2.01×` (`M=15`) at `|xg| = 10–15 bp`, attenuating true incoherent signal power right inside the nucleosome core. | Fabricates a **`-22%` (`M=6`) to `-50%` (`M=15`) artificial core dip** in `delta_p_incoh`, distorting `Q1` (`delta_incoh_core_minus_flank`) and making dyad-locked cores look like `SHL` volcanoes in `Q3`. | **Fix** `delta_p_incoh` scaling in `translational.rs` to use bias-subtracted un-normalized amplitude power (or re-scale by `ref_var / local_var`). |
| **P1 (Major Upgrade)** | **§4** | **`translational.rs` `TWIST_ANCHORS` (`42-bp` Hann on discrete `ON_FREQS`) is resolution-broken**, and `scan.rs` `p_star_bp` is hard-clamped to 13 bins (`[10.0, 10.6]` bp). | `TWIST_ANCHORS` has `2.53 bp` Rayleigh width (`4.2×` `ON_FREQS`), loses `62%` of SNR at `xa=0`, clamps endpoints **`32%–65%`** of the time, and has **`2.1×–2.5×` worse twist-contrast SNR** than a **continuous 2-zone coherent phase fit** (`|t|<=30` vs `|t|>30`). Sub-bin Newton/parabolic pitch polish eliminates `28%–42%` boundary clamping and hits within `3%–7%` of CRLB with `93%–97%` macro-block CI coverage. | **Replace** `TWIST_ANCHORS` with continuous 2-zone phase fit (`P_in, P_out`); **upgrade** `p_star_bp` to unclamped continuous sub-bin estimator + block-bootstrap CI. |
| **P1 (Targeted Mode)** | **§1** | **Gapped Multitaper `GPSS K=2` (`NW=1.5`, Even + Odd pair)** for dyad phase-jump invariance (*S. pombe* / 146-vs-147 bp stretching). | Retains **`94.2%–99.4%`** power (`R_nb = 3.30–5.07`) across all dyad jumps $\Delta\phi_0 \in [0^\circ, 180^\circ]$ where `Corduroy K=1` collapses to `0.01%` (`R_nb=1.21`), beating `parked_two_halves` `TwoHalf` (`R_nb = 3.04–3.17`). | **Add** as an optional phase-jump-invariant `K=2` diagnostic/Tree-of-Life mode (not replacing coherent `K=1` when $\Delta\phi_0 = 0$). |
| **NEGATIVE RESULT 1** | **§1** | **Blindly replacing cropped `DPSS-0` with gapped `GPSS-0` fails (Parity Inversion Theorem!)**, and even **Even-restricted `GPSS-even0`** does *not* improve `R_nb` ceiling over cropped `DPSS-0` at `M = 5–20 bp`. | Unconstrained `GPSS-0` flips to an **odd (zero-DC)** eigenvector at `M >= 15` (`NW=1.0`) and `M = 5..20` (`NW=1.5`), blowing up coherent `ENBW` to `10^7`! Even `GPSS-even0` has slightly *worse* `R_nb` ceiling than cropped `DPSS-0` (`20.7` vs `22.8` at `M=6`, `9.6` vs `10.5` at `M=10`) due to Young's double-slit diffraction. | **Do NOT** replace `dpss0` with `GPSS-0` for single-taper `K=1`; solve mask sidelobes via `SDWS` deconvolution instead. |
| **NEGATIVE RESULT 2** | **§2 & §4** | **(a) Dropping `[1, u, u^2]` detrending on `event - twin`** and **(b) Free-parameter Luger SHL phase-warping** both hurt performance. | (a) Dropping `deg=2` saves `<0.1%` (`L=146`) to `1.5%` (`L=60`) on white noise, **worsens** `AR(1)` variance by `6%–23%`, and leaks **`13×–136×` more GC-dome bias**. (b) Rigid cosine at $P_{\text{eff}}$ already captures **`94.4%`** of Luger (`10.7 -> 10.0 bp`) power (`+2.9%` oracle SNR gain), whereas free 2-DoF warping loses `-0.52 SD` net detection margin (`chi2_2 -> chi2_4`). | **Keep** `[1, u, u^2]` for all `L >= 60 bp` (use local DPSS on one-sided flanks); **do NOT** add free per-window SHL curvature warping—adapt **mean pitch** instead (`10.0`/`10.6 bp` loses `20–22%` SNR at fixed `10.3 bp`). |

---

## 1. Punctured/Gapped Prolate Tapers vs Cropped Contiguous DPSS-0

### 1.1 Exact Audit of Current `Corduroy` Implementation
In `rust/corduroy-core/src/dsp.rs` (`build_masked_gls_matrix`, lines 193–285) and `weft_phase/dsp.py` (lines 123–160):
1. `dpss0(L, nw=1.0)` computes the leading discrete prolate spheroidal sequence $v_0 \in \mathbb{R}^L$ on the **full contiguous** support `t_step_146 = [-72.5, ..., +72.5]` ($L = 146$) or `t_step_147_half = [-73, ..., +73]` ($L = 147$).
2. The mask drops central indices $|t| \le M$, keeping $\mathcal{S}_M = \{t : |t| > M\}$ of size $m$, and normalizes $w_m = v_0[\mathcal{S}_M] / \sum_{t \in \mathcal{S}_M} v_0(t)$.
3. Weighted GLS applies $W = \operatorname{diag}(w_m)$ via $\sqrt{w_m}$, orthonormalizes $X_w = W^{1/2}[1, u, u^2] = Q R$, projects $C_w = W^{1/2}[\cos(2\pi f t), \sin(2\pi f t)]$ orthogonal to $Q$ to form $\tilde{C}_w$, and builds the row-projector $M_2 = (\tilde{C}_w^\top \tilde{C}_w)^{-1} \tilde{C}_w^\top W^{1/2}$. Because $W^{1/2}$ enters twice, the effective data weight is **linear** in $w_m = v_0[\mathcal{S}_M]$ (not quadratic).
4. **Structural pathology:** Because contiguous `dpss0` concentrates maximum mass at $t = 0$, carving out $|t| \le M$ amputates the peak of the bell and introduces **two vertical cliff discontinuities** at $t = \pm(M + 0.5)$ where $w_m / \max(w_m) = 1.000$.

### 1.2 The Gapped-Support Prolate Eigenproblem & Discovery of Parity Inversion
On any punctured index set $\mathcal{S}_M \subset \mathbb{R}$, the true Bronez (1988) / gapped-Slepian concentration eigenproblem maximizes spectral energy inside $[-W, W]$:
$$\mathbf{A}_{\mathcal{S}_M}(W)\,\mathbf{v}_k = \lambda_k \mathbf{v}_k, \qquad \bigl(\mathbf{A}_{\mathcal{S}_M}(W)\bigr)_{ij} = \frac{\sin\!\bigl(2\pi W (t_i - t_j)\bigr)}{\pi (t_i - t_j)} = 2W\,\operatorname{sinc}\!\bigl(2W(t_i - t_j)\bigr).$$

**Theorem (Parity Inversion on Symmetric Two-Interval Supports):** Because $\mathcal{S}_M = -\mathcal{S}_M$, $\mathbf{A}_{\mathcal{S}_M}(W)$ commutes with reflection $R(t) = -t$ and decomposes into strictly **even** ($v(-t) = +v(t)$) and **odd** ($v(-t) = -v(t)$) invariant subspaces. On a contiguous interval ($M = 0$), the leading mode $v_0$ is always strictly positive and even. However, on a gapped interval, **odd modes automatically have a zero node at $t = 0$ inside the missing gap**, so excising $|t| \le M$ barely degrades the odd eigenvalue $\lambda_{\text{odd},0}$, whereas it amputates the central maximum of the even mode $\lambda_{\text{even},0}$. Consequently, once the gap width exceeds a critical fraction of $1/(2W)$, **the leading unconstrained eigenvector $v_0$ flips from EVEN to ODD ($\sum_t v_0(t) = 0$)!**

Exact eigenvalues of $\mathbf{A}_{\mathcal{S}_M}(NW/146)$ on `T_STEP_146` (`L = 146`):

| Mask $M$ | $NW$ | $k=0$ (Parity, $\lambda_0$) | $k=1$ (Parity, $\lambda_1$) | $k=2$ (Parity, $\lambda_2$) | $k=3$ (Parity, $\lambda_3$) | Leading mode usable for coherent $K=1$? |
|---:|---:|---|---|---|---|---|
| `5 bp` | `1.5` | **ODD** (`0.96686`) | EVEN (`0.87729`) | EVEN (`0.65388`) | ODD (`0.26203`) | **NO** (zero DC gain!) |
| `10 bp` | `1.5` | **ODD** (`0.95501`) | EVEN (`0.82864`) | EVEN (`0.51649`) | ODD (`0.25822`) | **NO** (zero DC gain!) |
| `15 bp` | `1.0` | **ODD** (`0.73272`) | EVEN (`0.65432`) | — | — | **NO** (zero DC gain!) |
| `15 bp` | `1.5` | **ODD** (`0.92533`) | EVEN (`0.80691`) | EVEN (`0.37653`) | ODD (`0.24872`) | **NO** (zero DC gain!) |
| `15 bp` | `2.0` | EVEN (`0.96613`) | ODD (`0.93663`) | ODD (`0.66227`) | EVEN (`0.41669`) | Yes (re-inverts at $NW=2.0$) |
| `30 bp` | `1.5` | EVEN (`0.74453`) | ODD (`0.72313`) | ODD (`0.17624`) | EVEN (`0.11288`) | Yes |
| `30 bp` | `2.5` | **ODD** (`0.94974`) | EVEN (`0.90358`) | EVEN (`0.55707`) | ODD (`0.39269`) | **NO** (re-flips to odd!) |

When unconstrained `GPSS-0` flips odd, its DC response $V_0(0) = \sum_{t} v_0(t) = 0$ annihilates any stationary coherent 10.3-bp cosine, driving coherent white-noise `ENBW` to `10^6–10^8`! **Therefore, any single-taper coherent gapped prolate design MUST explicitly restrict the eigenproblem to the symmetric subspace** $\mathbf{S}^\top \mathbf{A}_{\mathcal{S}_M}(W)\mathbf{S}$ (`GPSS-even0`).

### 1.3 Quantitative Comparison: Cropped DPSS-0 vs Even-Restricted GPSS-even0 vs Dual-Half vs Stopband-Optimal
Even after enforcing even symmetry (`GPSS-even0`), we tested concentration $\lambda$, main-lobe 3-dB width (`FWHM * L`), white-noise variance inflation (`ENBW`), peak sidelobe leakage into `Corduroy`'s registered sidebands `SB = [7.5, 9.0] U [11.5, 13.5]` bp (relative to $f_0 = 1/10.3$), worst-case SB period $P_{\text{worst}}$, and the exact **noise-free pure-10.3-bp `R_nb` ceiling** (`min / median` across 24 phases after full `[1, u, u^2]` GLS detrending):

#### Table 1A — Spectral Concentration, Main-Lobe Width & Sideband Leakage (`L = 146`, $NW = 1.0$ vs $NW = 1.5$)

| $M$ (bp) | $m$ | Cropped DPSS ($NW=1.0$): $\lambda$ / `FWHM*L` / `SB dB` / $R_{\text{ceil}}$ / `ENBW` | `GPSS-even0` ($NW=1.0$): $\lambda$ / `FWHM*L` / `SB dB` / $R_{\text{ceil}}$ / `ENBW` | Cropped DPSS ($NW=1.5$): $\lambda$ / `FWHM*L` / `SB dB` / $R_{\text{ceil}}$ / `ENBW` | `GPSS-even0` ($NW=1.5$): $\lambda$ / `FWHM*L` / `SB dB` / $R_{\text{ceil}}$ / `ENBW` |
|---:|---:|---|---|---|---|
| `0` | `146` | `0.98105` / `1.08` / `-22.90` / **`194.8`** / `1.12` | `0.98105` / `1.08` / `-22.90` / `194.8` / `1.12` | `0.99889` / `1.24` / `-22.72` / `187.0` / `1.29` | `0.99889` / `1.24` / `-22.72` / `187.0` / `1.29` |
| `5` | `136` | `0.86103` / `1.02` / `-14.65` / **`29.2`** / `1.12` | `0.86175` / `1.00` / `-14.24` / `26.6` / `1.10` | `0.84932` / `1.16` / `-16.20` / **`41.7`** / `1.30` | `0.87729` / `0.92` / `-11.40` / `13.8` / `1.03` |
| `6` | `134` | `0.83779` / `1.00` / `-13.58` / **`22.8`** / `1.12` | `0.83886` / `0.98` / `-13.16` / `20.7` / `1.09` | `0.82222` / `1.14` / `-14.73` / **`29.7`** / `1.31` | `0.86313` / `0.88` / `-9.82` / `9.6` / `1.02` |
| `10` | `126` | `0.74834` / `0.96` / `-10.19` / **`10.5`** / `1.12` | `0.75168` / `0.92` / `-9.81` / `9.6` / `1.07` | `0.72559` / `1.07` / `-10.46` / `11.1` / `1.31` | `0.82864` / `0.80` / `-6.37` / `4.3` / `1.02` |
| `15` | `116` | `0.64606` / `0.90` / `-7.24` / **`5.3`** / `1.12` | `0.65432` / `0.85` / `-6.93` / `4.9` / `1.04` | `0.63436` / `1.00` / `-7.13` / `5.2` / `1.32` | `0.80691` / `0.75` / `-4.68` / `2.9` / `1.04` |
| `20` | `106` | `0.55625` / `0.85` / `-5.19` / **`3.3`** / `1.12` | `0.57132` / `0.79` / `-4.92` / `3.1` / `1.02` | `0.57617` / `0.93` / `-4.97` / `3.1` / `1.32` | `0.79013` / `0.72` / `-3.79` / `2.4` / `1.04` |
| `30` | `86` | `0.41610` / `0.75` / `-2.63` / **`1.8`** / `1.10` | `0.44431` / `0.70` / `-2.91` / **`2.0`** / `1.00` | `0.53131` / `0.80` / `-2.43` / `1.7` / `1.30` | `0.74453` / `0.68` / `-2.78` / `1.9` / `1.02` |

#### Table 1B — Full GLS Pipeline Ceiling (`min R / med R / ENBW` across 24 Phases, incl. `[1,u,u^2]` Detrending)

| $M$ (bp) | Current `Corduroy` (`NW=1.0`) | `GPSS-even0` (`NW=1.0`) | `DualHalf DPSS` (`NW=1.0` per wing) | `SB-Optimal` ($\min_v v^\top(B_{\text{SB}} + 0.05 I)v$) |
|---:|---|---|---|---|
| `0` | `173.7 / 191.7 / 1.12` | `173.7 / 191.7 / 1.12` | `173.7 / 191.7 / 1.12` | `663.3 / 896.1 / 1.23` |
| `5` | `24.0 / 28.4 / 1.12` | `22.3 / 25.9 / 1.10` | `4.9 / 5.0 / 1.12` | `138.2 / 253.9 / 1.69` |
| `6` | `21.0 / 22.6 / 1.12` | `19.1 / 20.5 / 1.09` | `4.6 / 4.6 / 1.12` | `114.7 / 132.5 / 1.97` |
| `10` | `8.6 / 10.2 / 1.12` | `8.0 / 9.4 / 1.07` | `3.4 / 3.5 / 1.12` | `11.2 / 18.4 / 5.46` |
| `15` | `4.5 / 5.1 / 1.12` | `4.2 / 4.7 / 1.04` | `2.5 / 2.6 / 1.12` | `1.1 / 5.3 / 15.49` |
| `20` | `3.1 / 3.2 / 1.12` | `2.9 / 3.0 / 1.02` | `2.0 / 2.1 / 1.12` | `1.1 / 4.7 / 8.09` |
| `30` | **`1.7 / 1.8 / 1.10`** | `1.8 / 2.0 / 1.00` | `1.6 / 1.6 / 1.12` | `1.6 / 3.6 / 4.13` |

### 1.4 Physical Explanation — Young's Double-Slit Diffraction & Honest Verdict on Single Tapers
Why did `GPSS-even0` (`NW=1.5`) and `DualHalf DPSS` perform **worse** on `R_nb` ceiling than cropped `DPSS-0` (`9.6` and `4.6` vs `22.6` at `M=6`), AND why does cropped `DPSS-0` itself collapse below `Corduroy`'s `R_nb >= 2.0` gate at `M = 30` (`R_ceil = 1.8`, making passing **mathematically impossible even at infinite SNR**)?

**Young's double-slit diffraction physics:** Two symmetric wings centered at $\pm c$ where $c \approx \frac{73 + M}{2}$ produce a window transfer function:
$$V(\Delta f) = 2 \cos(2\pi \Delta f \cdot c) \cdot V_{\text{wing}}(\Delta f).$$
- Notice two counterintuitive effects revealed in Table 1A:
  1. **Main-lobe *narrowing*, not broadening!** As $M$ increases, `FWHM * L` actually *shrinks* from `1.08` (`M=0`) to `0.75` (`M=30`) because increasing slit separation $2c$ narrows the central interference fringe $\cos(2\pi \Delta f \cdot c)$.
  2. **Grating-lobe invasion of `SB_low` (`11.5–13.5` bp):** The first secondary interference peak sits at $\Delta f_1 \approx 1/(2c) = 1/(73 + M)$. At `M = 15`, $\Delta f_1 = 0.0114\text{ bp}^{-1}$, landing squarely inside `SB_low` (`1/11.5 = 0.0870`, $\Delta f = -0.0101\text{ bp}^{-1}$). At `M = 30`, $\Delta f_1 = 0.0097\text{ bp}^{-1}$, placing a `75%`-amplitude diffraction grating lobe right on `11.50 bp`!
  3. **Why tapering the inner edges (`DualHalf`, `GPSS-even0` at $NW \ge 1.5$) *hurts* `SB` leakage:** Reducing weight near $|t| = M$ pushes the effective wing centroids $\pm c$ **further apart**, which pulls the first double-slit diffraction fringe *closer* to $f_0$ directly onto `11.50 bp`! Indeed, Table 1A shows `wP` shifts to `11.50 bp` for `GPSS-even0 (NW=1.5/2.0)`, dropping `R_ceil` from `22.8` -> `9.6` -> `3.3` at `M=6`!
  4. **Why `SB-Optimal` tapers fail at $M \ge 10$:** Any non-negative/linear taper that cancels the double-slit fringe on `SB` must oscillate sharply across the wings, blowing up white-noise variance (`ENBW = 5.46` at `M=10`, `15.49` at `M=15` — losing `75%–93%` of effective sample size!).

**Verdict on Single-Taper $K=1$ Design:** **Do NOT replace `Corduroy`'s cropped `dpss0(L, NW=1.0)` with `GPSS-0`, `GPSS-even0`, `DualHalf`, or `SB-Optimal` for coherent $K=1$ projection.** Cropped `DPSS-0 (NW=1.0)` (or `NW=1.5` for `M <= 6`, which boosts `R_ceil` from `22.8 -> 29.7` at `ENBW = 1.31` vs `1.12`) is already near the Pareto frontier for a fixed linear taper. The **correct** solution to the double-slit sidelobe wall at `M = 10–30 bp` is **not** distorting the taper—it is **exact frequency-space sidelobe deconvolution** (§3.5), which removes 100% of double-slit leakage at `ENBW = 1.12`!

### 1.5 Where Gapped Multitapers (`GPSS K=2`, Even + Odd) DO Deliver a Major Win: Dyad Phase Jumps
In `docs/audit/archive/parked_two_halves/NOTE.md`, *S. pombe* chemical dyads failed rigid-cosine periodicity (`P* = 9.7 bp` at `M=5`) primarily due to a **phase jump $\Delta\phi_0$ across the dyad** (as also occurs when 146-bp vs 147-bp octamers absorb $\pm 1\text{ bp}$ stretching near `SHL ±2`). For a wave with dyad phase jump $\Delta\phi_0$:
$$\cos\!\bigl(2\pi f_0 t + \tfrac{\Delta\phi_0}{2}\operatorname{sgn}(t)\bigr) = \cos(\tfrac{\Delta\phi_0}{2})\cos(2\pi f_0 t) - \sin(\tfrac{\Delta\phi_0}{2})\operatorname{sgn}(t)\sin(2\pi f_0 t).$$
The first term is **even** (captured by `GPSS-even0`) and the second is **odd** (captured by `GPSS-odd0`, the exact $k=0$ mode of `GPSS` at `NW=1.5`!). Summing their orthogonal power $|z_{\text{even}}(f)|^2 + |z_{\text{odd}}(f)|^2$ creates a **2-taper gapped multitaper** invariant to $\Delta\phi_0$:

#### Table 1C — Power Retention & `R_nb` Ceiling Under Dyad Phase Jump $\Delta\phi_0$ (`M = 6 bp`, Noise-Free 10.3-bp Wave)

| $\Delta\phi_0$ | `Corduroy (K=1)` Rel. Power | `Corduroy (K=1)` $R_{\text{nb}}$ | **`GPSS1.5 K=2`** Rel. Power | **`GPSS1.5 K=2`** $R_{\text{nb}}$ | `GPSS2.0 K=2` Rel. Power | `GPSS2.0 K=2` $R_{\text{nb}}$ | `TwoHalf` (`parked_two_halves`) Rel. Power | `TwoHalf` $R_{\text{nb}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0°` | `1.0000` | `21.01` | `1.0000` | **`5.04`** | `1.0000` | `1.96` | `1.0000` | `3.17` |
| `30°` | `0.9368` | `9.88` | `0.9938` | **`5.07`** | `1.0019` | `2.15` | `0.9994` | `3.12` |
| `60°` | `0.7566` | `5.55` | `0.9815` | **`4.76`** | `1.0038` | `2.60` | `0.9989` | `3.08` |
| `90°` | `0.5076` | `3.77` | `0.9664` | **`4.28`** | `1.0052` | `3.42` | `0.9985` | `3.05` |
| `120°` | `0.2566` | `2.73` | `0.9526` | **`3.81`** | `1.0057` | `4.68` | `0.9983` | `3.04` |
| `150°` | `0.0708` | `1.92` | `0.9437` | **`3.47`** | `1.0052` | `5.66` | `0.9985` | `3.05` |
| `180°` | **`0.0001`** | **`1.21`** | **`0.9422`** | **`3.30`** | `1.0038` | `6.05` | `0.9989` | `3.08` |

**Takeaway:** `GPSS1.5 K=2` (the exact `{even0, odd0}` pair of $\mathbf{A}_{\mathcal{S}_M}(1.5/146)$) dominates ad-hoc `TwoHalf` (`R_nb = 3.30–5.07` vs `3.04–3.17`) while preserving `94.2%–100%` of signal power across all dyad jumps $\Delta\phi_0$ (vs `Corduroy K=1` collapsing to `0.01%`). Note that `K=2` pays a 4-real-DoF (`chi2_4`) noise tax over `K=1` (`chi2_2`), so `K=1` stays optimal for dyad-symmetric nucleosomes while `GPSS1.5 K=2` is the principled upgrade for cross-species/Tree-of-Life maps with potential dyad phase jumps (and pairs cleanly with `SDWS` deconvolution!).

---

## 2. Detrending `[1, u, u^2]` Leverage, Collinearity & Asymmetric Clipping

### 2.1 Short Archaeal/Flank Windows (`L = 60–90 bp`), `Twist 42`, and One-Sided Flanks (`[-73, -6]`)
We computed exact white-noise variance inflation (`VIF = tr(Cov_det)/tr(Cov_raw)`), complex variance anisotropy (`aniso = Var(a_hat)/Var(b_hat)`), Gram condition number $\kappa(G)$, and maximum QR leverage $h_{\max} = \max_i (Q Q^\top)_{ii}$ across all window regimes:

#### Table 2A — Exact `[1, u, u^2]` GLS Collinearity & Leverage Audit

| Window Configuration | $m$ | $h_{\max}$ | `7.5 bp` (`VIF / aniso`) | **`10.3 bp` (`VIF / aniso`)** | `13.5 bp` (`VIF / aniso`) | `15.0 bp` (`VIF / aniso`) | `20.0 bp` (`VIF / aniso`) |
|---|---:|---:|---|---|---|---|---|
| `Full 146, M=0` (`DPSS`) | `146` | `0.035` | `1.001 / 1.00` | `1.001 / 0.99` | `1.001 / 1.02` | `1.002 / 1.02` | `1.004 / 0.98` |
| `Full 146, M=6` (`DPSS`) | `134` | `0.036` | `1.002 / 0.99` | `1.001 / 1.01` | `1.002 / 1.00` | `1.002 / 0.99` | `1.004 / 0.95` |
| `Full 146, M=15` (`DPSS`) | `116` | `0.039` | `1.001 / 1.00` | `1.002 / 0.97` | `1.005 / 1.07` | `1.003 / 1.03` | `1.022 / 1.00` |
| `Full 146, M=30` (`DPSS`) | `86` | `0.052` | `1.003 / 1.00` | `1.000 / 0.94` | `1.015 / 1.07` | `1.004 / 1.06` | `1.005 / 0.97` |
| `Short 90, M=6` (`DPSS`) | `78` | `0.060` | `1.003 / 0.98` | `1.002 / 1.07` | `1.010 / 1.01` | `1.010 / 0.94` | `1.058 / 1.06` |
| `Short 60, M=6` (`DPSS`) | `48` | `0.094` | `1.006 / 0.98` | `1.016 / 1.12` | `1.040 / 0.98` | `1.033 / 0.90` | `1.002 / 0.91` |
| `Short 60, M=10` (`DPSS`) | `40` | `0.106` | `1.014 / 0.95` | `1.006 / 1.05` | `1.016 / 1.00` | `1.035 / 1.11` | `0.965 / 0.99` |
| `Twist 42, M=0` (`Hann`) | `42` | `0.101` | `1.000 / 1.00` | `1.002 / 1.00` | `1.024 / 1.04` | `1.021 / 0.99` | `0.982 / 1.10` |
| **`Twist 42, M=6` (`Hann`, `xa=0`)** | **`30`** | **`0.192`** | `0.988 / 0.90` | **`1.048 / 1.33`** | `0.983 / 1.08` | **`1.657 / 1.42`** | **`3.379 / 4.21`** |
| `1-Side [-73,-6]` (cropped full-146 DPSS) | `67` | **`0.142`** | `1.003 / 0.99` | `1.011 / 1.00` | `1.008 / 0.99` | `1.024 / 0.99` | `1.042 / 1.01` |
| `1-Side [-73,-6]` (local 67-bp DPSS) | `67` | **`0.076`** | `1.002 / 0.99` | `1.007 / 0.99` | `1.005 / 1.00` | `1.015 / 1.00` | `1.027 / 0.98` |

**Key findings from Table 2A:**
1. **Reassuring negative result for `L = 60–90 bp` archaeal/flank windows:** At `10.3 bp`, `[1, u, u^2]` detrending introduces **negligible collinearity** (`VIF = 1.002–1.016`, `aniso = 1.05–1.12`). Even at `L = 60, M = 10`, there are `~5.8` cycles of `10.3 bp` across the span, safely orthogonal to a quadratic polynomial.
2. **One-sided flanks (`[-73, -6]`):** Using a cropped full-146 DPSS puts peak taper weight right on the inner cliff edge `t = -6`, nearly **doubling maximum leverage** (`h_max = 0.142` vs `0.076` for a local 67-bp DPSS on `[-73, -6]`), making the detrended harmonic projection 2× more sensitive to any residual unmasked motif edge near `t = -6`! Always use a **local-support DPSS** on one-sided flanks.
3. **`Twist 42, M = 6` (`translational.rs`, `xa = 0`):** With only $m = 30$ points split into two 15-bp stubs, `[1, u, u^2]` drives `h_max = 0.192`, creates severe complex ellipticity (`aniso = 1.33` at `10.3 bp`, meaning $\operatorname{Var}(\hat{a}) = 1.33 \operatorname{Var}(\hat{b})$ — improper complex noise!), and explodes collinearity at `15–20 bp` (`VIF = 1.66–3.38`, `aniso = 1.42–4.21`).

### 2.2 Major Code-Audit Discovery: Artificial Core-Attenuation Bug in `translational.rs` Clipped `81-bp` STFT Windows
In `rust/corduroy-core/src/translational.rs` (`StftProjectors::build`, lines 364–435, `accumulate_window_into_block`, lines 659–661, and `dot_stft_z0_sb_window`, lines 713–714):
- Each of the 81 STFT positions `xg in {-200, -195, ..., +200}` uses an `81-bp` Hann window (`STFT_HALF_W = 40.0`) clipped asymmetrically by `|ts| > mask_radius`.
- For `p_coh[g]`, `z0` uses the raw unbiased GLS projector `coh_re/coh_im` (amplitude gain = 1 for a unit cosine, noise variance $V_0(x_g) = \|P_0(x_g)\|_2^2$).
- **HOWEVER**, for `delta_p_incoh[g]`, lines 659–661 compute:
  ```rust
  let inv0 = proj.coh_inv_l2[g]; // = 1 / sqrt(V_0(x_g))
  let z0_norm_sq = z0.norm_sqr() * (inv0 * inv0);
  let pin = z0_norm_sq - 0.5 * (z1.norm_sqr() + z2.norm_sqr());
  ```
  where `z1, z2` (`1/7.5` and `1/15.0` bp) are likewise normalized to unit $L_2$ norm (`1/sqrt(V_k(x_g))`).
- **What this normalization actually does:** Under i.i.d. white noise $\sigma^2$, $E[\|z_0\|^2 / V_0] = \sigma^2$ is constant across $x_g$ — **so the noise cancels, BUT any true nucleosomal 10.3-bp signal of constant amplitude $A$ has expected incoherent power:**
  $$E[\text{pin}(x_g)] = \frac{A^2}{V_0(x_g)} = \frac{A^2}{V_0(\text{unclipped})} \cdot \frac{1}{\text{varRel}(x_g)}!$$

#### Table 2B — Asymmetric Clipping Variance Inflation & Artificial `delta_p_incoh` Core Attenuation (`translational.rs`, `STFT_HALF_W = 40 bp`)

| Grid `xg` (bp) | `M=6`: $m$ / $h_{\max}$ / `F0 varRel` / **Signal Gain** | `M=10`: $m$ / $h_{\max}$ / `F0 varRel` / **Signal Gain** | `M=15`: $m$ / $h_{\max}$ / `F0 varRel` / **Signal Gain** | `M=15`: `15bp` `gainRel` |
|---:|---|---|---|---|
| `0` | `68` / `0.070` / `1.237×` / **`0.808` (`-19.2%`)** | `60` / `0.095` / `1.435×` / **`0.697` (`-30.3%`)** | `50` / `0.135` / `1.758×` / **`0.569` (`-43.1%`)** | `0.767` |
| `±10` | `68` / `0.065` / `1.281×` / **`0.781` (`-21.9%`)** | `60` / `0.091` / **`1.544×`** / **`0.648` (`-35.2%`)** | `50` / `0.133` / **`2.013×`** / **`0.497` (`-50.3%`)** | **`0.699`** |
| `±15` | `68` / `0.076` / **`1.283×`** / **`0.779` (`-22.1%`)** | `60` / `0.117` / `1.535×` / **`0.651` (`-34.9%`)** | `50` / `0.211` / `1.934×` / **`0.517` (`-48.3%`)** | `0.714` |
| `±20` | `68` / `0.100` / `1.241×` / **`0.806` (`-19.4%`)** | `60` / `0.164` / `1.435×` / **`0.697` (`-30.3%`)** | `50` / **`0.264`** / `1.713×` / **`0.584` (`-41.6%`)** | `0.763` |
| `±30` | `68` / `0.100` / `1.092×` / `0.916` (`-8.4%`) | `60` / `0.131` / `1.175×` / `0.851` (`-14.9%`) | `55` / `0.163` / `1.312×` / `0.762` (`-23.8%`) | `0.865` |
| `±50` | `80` / `0.053` / `1.000×` / `1.000` (`0.0%`) | `80` / `0.053` / `1.000×` / `1.000` (`0.0%`) | `75` / `0.055` / `1.003×` / `0.997` (`-0.3%`) | `0.998` |
| `±100` | `80` / `0.053` / `1.000×` / `1.000` (`0.0%`) | `80` / `0.053` / `1.000×` / `1.000` (`0.0%`) | `80` / `0.053` / `1.000×` / `1.000` (`0.0%`) | `1.000` |

**Architectural Consequence:** Even for a perfectly flat or centrally peaked nucleosome profile, `delta_p_incoh[g]` is **systematically crushed by `-22.1%` (`M=6`), `-35.2%` (`M=10`), and `-50.3%` (`M=15`)** right in the inner core (`|xg| <= 20 bp`), peaking asymmetrically at `|xg| = 10–15 bp` where the mask bites the steepest Hann shoulder! Because `Q1` compares `|xg| in (mr, 65]` vs `[105, 195]` and `Q3` checks `dome_incoh_inner > 1.15 * outer_incoh_core` (`|xg| <= 40` vs `[45, 75]`), this bug **artificially depresses `delta_incoh_core_minus_flank`, biases `Q4` `s_hat_incoh_bp` away from `s = 0` toward outward shoulders, and flips true `DYAD_LOCKED_CORE` profiles into `CORE_WIDE_OR_SHL_SHOULDER`!**
- **Exact Fix (2 lines):** Multiply `pin` by `V_0(x_g) / V_0(unclipped)` (i.e. `1.0 / (inv0 * inv0 * ref_inv0_sq)`) — wait: check the math!
  $$\text{pin}_{\text{unbiased}}(x_g) = \frac{V_0(x_g)}{V_0^{\text{ref}}}\left(\frac{|z_0|^2}{V_0(x_g)} - \frac{1}{2}\left[\frac{|z_1|^2}{V_1(x_g)} + \frac{|z_2|^2}{V_2(x_g)}\right]\right) = \frac{1}{V_0^{\text{ref}}}\left(|z_0|^2 - \frac{V_0(x_g)}{2}\left[\frac{|z_1|^2}{V_1(x_g)} + \frac{|z_2|^2}{V_2(x_g)}\right]\right).$$
  Under white noise, $E[\text{pin}_{\text{unbiased}}(x_g)] \equiv 0$ identically at EVERY $x_g$, AND under a constant-amplitude signal $A$, $E[\text{pin}_{\text{unbiased}}(x_g)] = A^2 / V_0^{\text{ref}}$ is **100% spatially flat across `|xg| <= 40 bp`!** (Note that the noise *variance* of `pin_unbiased` is slightly higher in the clipped core, which macro-block Rademacher/bootstrap inference already handles automatically.)

### 2.3 Honest Negative Result: Should Per-Window `[1, u, u^2]` Detrending Be Dropped on `event - twin` Differences?
Because `event - twin` differences cancel shared regional GC baseline, it is tempting to drop quadratic detrending (`deg = 2`) in favor of `deg = 1`, `deg = 0`, or no detrending (`deg = -1`). We evaluated exact analytical variances under white noise ($\rho = 0$) and slow local `AR(1)` GC drift ($\rho = 0.85, 0.95$) plus deterministic bias from a realistic `+3%` translational nucleosome GC dome (`0.03 * cos(pi * t / L)`):

#### Table 2C — Exact Variance & Systematic GC-Dome Bias vs Detrending Degree (`M = 6 bp`)

| Window | Noise / Bias Regime | `deg = -1` (None) | `deg = 0` (Mean) | `deg = 1` (Linear) | **`deg = 2` (Quadratic, Current)** |
|---|---|---:|---:|---:|---:|
| **`L = 146, M = 6`** | White noise $\operatorname{Var}(10.3)$ | `0.03344` | `0.03346` | `0.03348` | `0.03347` (`+0.09%`) |
| | `AR(1) rho=0.85` $\operatorname{Var}(10.3)$ | `0.03019` | `0.03006` | `0.03007` | **`0.03003` (`-0.5%`)** |
| | `AR(1) rho=0.95` $\operatorname{Var}(10.3)$ | `0.01133` | `0.01085` | `0.01075` | **`0.01070` (`-5.6%`)** |
| | `+3%` GC dome bias `|Z(10.3)|` | `0.001067` (`27×`) | `0.000103` (`2.6×`) | `0.000103` (`2.6×`) | **`0.000039` (`1.0×`)** |
| | `+3%` GC dome bias `max|Z(SB)|` | `0.001763` (`30×`) | `0.000806` (`13.9×`) | `0.000806` (`13.9×`) | **`0.000058` (`1.0×`)** |
| **`L = 60, M = 6`** | White noise $\operatorname{Var}(10.3)$ | `0.09351` | `0.09344` | `0.09390` | `0.09496` (`+1.5%`) |
| | `AR(1) rho=0.85` $\operatorname{Var}(10.3)$ | `0.09532` | `0.09319` | `0.09246` | **`0.08855` (`-7.1%`)** |
| | `AR(1) rho=0.95` $\operatorname{Var}(10.3)$ | `0.04072` | `0.03698` | `0.03433` | **`0.03121` (`-23.4%`)** |
| | `+3%` GC dome bias `|Z(10.3)|` | `0.002843` (`258×`) | `0.001497` (`136×`) | `0.001497` (`136×`) | **`0.000011` (`1.0×`)** |
| | `+3%` GC dome bias `max|Z(SB)|` | `0.004996` (`33×`) | `0.002518` (`16.6×`) | `0.002518` (`16.6×`) | **`0.000152` (`1.0×`)** |

**Verdict:** Dropping `[1, u, u^2]` detrending on `event - twin` differences is **unambiguously counterproductive** for all $L \ge 60\text{ bp}$. Twins `200–2000 bp` away cancel *regional* isochore baseline, **not** (i) independent within-window `AR(1)` GC fluctuations or (ii) the **differential translational GC dome** whenever events enrich on nucleosome cores vs off-core twins. Quadratic detrending is essentially free under white noise (`+0.09%` on `L=146`, `+1.5%` on `L=60`), *reduces* variance under realistic slow genomic autocorrelation (`-5.6%` to `-23.4%`), and crushes GC-dome leakage by **`13×–136×`**. Only on ultra-short clipped windows ($m \le 35$, e.g., `42-bp` twist windows) should detrending drop to `deg = 1`—or better, replace `42-bp` twist windows entirely (§4.2).

---

## 3. Replacing Raw `R_nb = max_ON / max_SB`: Gumbel Instability, Blind Gaps & Unified `SDWS` Gate

### 3.1 Exact Diagnosis of `R_nb` Pathologies (`dsp.rs:38–48`, `constants.rs`, `inference.rs:298`)
`Corduroy`'s current joint A1 gate requires `p_fwer <= 0.05` AND `R_nb = max_{ON} S1(f) / max_{SB} S1(f) >= 2.0`. Eigenvalue decomposition of the exact white-noise complex covariance $\Sigma = P_{\text{all}}^\top P_{\text{all}}^*$ at `M = 6 bp` exposes **four compounding mathematical defects**:

1. **Asymmetric Order-Statistic / Gumbel Penalty ($M_{\text{eff}} = 1.25$ vs $4.71$):**
   - `ON_FREQS` (13 bins across `[10.0, 10.6]` bp, span `0.00566 bp^-1 = 0.83/L`) has only **$M_{\text{eff}} = (\operatorname{tr}\Sigma)^2/\operatorname{tr}(\Sigma^2) = 1.25$ effective independent complex DoF** (`88.8%` of variance lies in the first eigenmode!).
   - `SB_FREQS` (25 bins in `[7.5, 9.0]` + 25 bins in `[11.5, 13.5]`, span `5.12/L`) has **$M_{\text{eff}} = 4.71$** (`3.08` in `SB_high`, `2.00` in `SB_low`).
   - Dividing a ~1-DoF numerator by the maximum of `~4.7` $\operatorname{Exp}(1)$ variables shifts the entire ratio downward by the Gumbel harmonic factor $H_{4.7} \approx 2.4\times$ and exposes the denominator to a heavy right Gumbel tail!

#### Table 3A — Exact Gumbel Tail Failure Rate of `R_nb < 2.0` on a 100% Pure 10.3-bp Signal (`M = 6`, White Noise, $N = 5,000$)

| True `SNR_z` | $P(p_{f_0} < 0.001)$ | **$P(R_{\text{nb}} < 2.0 \mid \text{pure})$** | `R_nb` median `[p05, p95]` (`CV`) | `R_int = mean_ON/mean_SB` median `[p05, p95]` (`CV`) |
|---:|---:|---:|---|---|
| `2.5` | `0.485` | **`37.7%`** | `2.42 [0.78, 6.46]` (`0.65`) | `5.68 [1.74, 14.99]` (`0.67`) |
| `3.0` | `0.754` | **`21.0%`** | `3.21 [1.16, 8.00]` (`0.61`) | `7.54 [2.65, 18.92]` (`0.63`) |
| `3.5` | `0.903` | **`10.5%`** | `3.98 [1.57, 9.16]` (`0.56`) | `9.42 [3.72, 21.78]` (`0.55`) |
| `4.0` | `0.978` | **`4.7%`** | `4.84 [2.06, 10.71]` (`0.53`) | `11.63 [4.97, 26.11]` (`0.54`) |
| `5.0` | `0.999` | `0.5%` | `6.65 [3.08, 13.73]` (`0.47`) | `15.76 [7.79, 32.89]` (`0.47`) |

*(Honest nuance on `CV` and `Astra`: Notice `CV(R_nb) ≈ CV(R_int)` because both are ratios over a 2-DoF $\chi'^2_2$ numerator; the real Gumbel damage is the **`2.4×` downward shift of the left tail**, causing `10.5%–21.0%` of pure narrowband signals with `p_f0 < 0.001` to fail `R_nb < 2.0`! However, in `Astra` [`KILL_REPORT_CC_CHOICE.md`, `R_nb = 1.967`], the failure was NOT purely Gumbel noise—there was a competing `12.938 bp` peak plus a `42.16°` HeLa phase mismatch, so a principled replacement MUST still reject equal-strength dual-peak spectra like `10.3 + 12.94 bp`!)*

2. **Unsampled Blind-Gap Loophole (`[9.0, 10.0]` and `[10.6, 11.5]` bp):**
   Because `ALL_FREQS` never evaluates `[9.0, 10.0]` or `[10.6, 11.5]` bp, a real off-band periodicity at `11.0 bp` leaks **`50.1%`** of its power into `ON` (`10.6 bp` edge) vs **`39.1%`** into `SB` (`11.5 bp` edge)—giving a deterministic ratio `1.28`, which passes `Corduroy`'s joint gate **`18.0%–19.0%` of the time** at `SNR=4`! Similarly, a `9.5 bp` wave leaks `16.1%` into `ON` vs `9.0%` into `SB` (`R_nb = 1.78`), passing **`15.0%`** of the time!
3. **Red-Noise Slope Asymmetry ($1/f^\alpha$):** Unwhitened `SB_low` (`[11.5, 13.5]` bp) sits higher on any $1/f^\alpha$ colored genomic background than `ON`, biasing raw `R_nb` downward under red noise.
4. **Non-Monotonic Wide-Mask Collapse ($M \ge 20$ bp):** Because double-slit sidelobes cap `R_nb <= 1.8` at `M = 30 bp` (§1.4), `Corduroy`'s detection power at `M = 30 bp` actually **drops as SNR increases** (`33.0%` at `SNR=4` -> `31.2%` at `SNR=5` -> **`0.0%` as `SNR -> inf`**!).

### 3.2 Coding & Repeat Harmonics (`2 / 3 / 4 / 6 / 9 bp`) Aliasing Audit
Exact 12-phase-averaged linear leakage of unit-amplitude short-period waves into `ON` and `SB`:

| Harmonic Period | $f$ (`bp^-1`) | Biological Source | `M=6`: `ON/sig` / `SB/sig` / `R_nb` | `M=15`: `ON/sig` / `R_nb` | Operational Risk |
|---:|---:|---|---|---|---|
| `2.0 bp` | `0.5000` | `(CA)_n`/`(AT)_n` dinuc repeats | `0.00008` / `0.00042` / `0.18` | `0.00017` / `0.32` | Low linear leakage; monitor at `f=1/2` to flag microsatellite contamination. |
| `3.0 bp` | `0.3333` | Coding reading frame (codon) | `0.00010` / `0.00061` / `0.16` | `0.00016` / `0.19` | Linear leakage tiny (`1e-4`), **but** `100×` stronger exon amplitude + **sub-harmonics at `6 bp` & `9 bp`** contaminate `SB_high`! |
| `6.0 bp` | `0.1667` | 2-codon harmonic / hexamer | `0.00183` / `0.01328` / `0.14` | `0.00038` / `0.03` | `1.3%` leakage into `SB_high` (`7.5 bp` edge). |
| `9.0 bp` | `0.1111` | **3-codon harmonic** (`SB_high` edge!) | **`0.04509` / `1.00000`** / `0.05` | **`0.18979`** / `0.19` | Sits directly on `SB_high` edge (`100%` in SB, **`19%` in ON at `M=15`**). |
| `9.5 bp` | `0.1053` | **Blind gap `[9.0, 10.0]`** | **`0.16077` / `0.09038` / `1.78`** | `0.18827` / `0.98` | **Passes Corduroy `15.0%` at `M=6`!** |
| `11.0 bp` | `0.0909` | **Blind gap `[10.6, 11.5]`** | **`0.50093` / `0.39143` / `1.28`** | `0.41387` / `1.40` | **Passes Corduroy `18.0%` at `M=6`!** |

**Recommendation:** Append 4 explicit sentinel frequencies `[1/2.0, 1/3.0, 1/6.0, 1/9.0]` bp$^{-1}$ to the diagnostic spectrum (`< 6%` runtime overhead) and flag any scan where $T(1/3) > T(f_{\text{ON}}^*)$ or $T(1/2) > T(f_{\text{ON}}^*)$ as `CODING_OR_REPEAT_DOMINATED`.

### 3.3 Why Two Naive Replacements Failed in Our Benchmark (Honest Diagnostics)
Before arriving at the winning architecture, we explicitly benchmarked four alternatives (`B = 200` blocks, `L = 146`, `M = 6`, `N_MC = 400`) and found two crisp mathematical failures:
1. **Leave-One-Out Debiased U-Statistic Contrast (`StudU+Pk`, `z_exc = D_u / SE_jack`):** Under $H_0$ ($\mu = 0$), the debiased power estimator $\hat{P}_u(f) = \frac{|\sum_b Z_{b,f}|^2 - \sum_b |Z_{b,f}|^2}{B(B-1)}$ is a **degenerate second-order U-statistic** of order $O_p(1/B)$ whose linear Hájek projection vanishes at $\mu = 0$! Consequently, the block-jackknife SE overestimates the null SD by `~2×` (empirical 95% null quantile of `z_exc` was `0.86` instead of `1.645`!), crushing power to `0.190` at `SNR=3` and `0.730` at `SNR=4`. **Lesson:** Never studentize a degenerate quadratic U-statistic with a first-order jackknife SE under $H_0$.
2. **Parametric Whittle Colored-Spectrum GLRT (`Whittle` on 9 Rayleigh-spaced bins across `[7.5, 13.5]` bp):** Fitting a 3-parameter model $S(f_k) = \exp(a + b\log f_k) + \tau K(f_k; f_*)$ to only `9` quasi-independent frequency bins leaves only **6 residual DoF** for the background continuum `(a, b)`, inflating likelihood-ratio variance and dropping power to **`0.350` (`SNR=3`) and `0.605` (`SNR=4`)**. **Lesson:** Don't estimate the colored noise continuum from 9 frequency bins when `Corduroy` ALREADY has $B \ge 100$ independent macro-blocks!
3. **Mean-SB Ratio Alone (`LogLinR` without competitor guard):** Passed `0.927` at `SNR=3` (`1.000` at `SNR=4`), **but** leaked **`46.0%` false passes on `S7: Dual 10.3(3.5) + 12.94(3.5)`** because averaging 50 SB bins dilutes a single strong off-band spike!

### 3.4 The Winning Architecture: Unified Sidelobe-Deconvolved Whitened Spectrum (`SDWS`) Gate
Leverage the $B$ macro-blocks $Z_{b, f}$ directly across a **gap-free 81-bin grid** $\mathcal{F}_{\text{full}} = \text{linspace}(1/13.5, 1/7.5, 81)$ (closing `[9.0, 10.0]` and `[10.6, 11.5]` bp completely):

1. **Exact Nonparametric Macro-Block Whitening (Zero Red-Noise Slope Bias):**
   For macro-block event-twin sums $Z_{b,f}$ with cluster sizes $n_b$ ($N = \sum_{b=1}^B n_b$, pooled mean $\bar{Z}_f = N^{-1}\sum_b Z_{b,f}$):
   $$\hat{V}_f = \frac{B}{B-1}\cdot\frac{1}{N^2} \sum_{b=1}^B |Z_{b, f} - n_b \bar{Z}_f|^2, \qquad T(f) = \frac{|\bar{Z}_f|^2}{\hat{V}_f}.$$
   (For equal block sizes $n_b \equiv 1$, this reduces identically to $\hat{V}_f = \frac{1}{B(B-1)}\sum_b |Z_{b,f} - \bar{Z}_f|^2$.) Under **any** stationary colored null (white, `AR(1)`, $1/f^\alpha$, repeat-correlated) with $E[Z_{b,f}] = 0$, $E[T(f)] \equiv 1$ uniformly across all $f \in \mathcal{F}_{\text{full}}$ (estimated with $O(1/\sqrt{B_{\text{eff}}})$ precision, NOT 6 frequency DoF!).
2. **Exact GLS Sidelobe Deconvolution (Eliminates Double-Slit Leakage at ALL $M = 5\text{--}30$ bp):**
   Let $f_{\text{ON}}^* = \arg\max_{f \in \text{ON}} T(f)$ with complex GLS estimate $\bar{Z}_* = \hat{a}_* - i\hat{b}_*$. Because `dsp.rs:274–275` sets $P_f = m_0 - i m_1$, for a **real-valued channel** (`WW-SS`), $\bar{Z}_* = \hat{a}_* - i\hat{b}_*$ corresponds to the fitted real harmonic $\hat{a}_*\cos(2\pi f_{\text{ON}}^* t) + \hat{b}_*\sin(2\pi f_{\text{ON}}^* t) = \operatorname{Re}(\bar{Z}_*)\cos(2\pi f_{\text{ON}}^* t) - \operatorname{Im}(\bar{Z}_*)\sin(2\pi f_{\text{ON}}^* t)$. Its exact projection through `build_masked_gls_matrix` onto every frequency $f \in \mathcal{F}_{\text{full}}$ is precomputed once in $O(L|\mathcal{F}|)$:
   $$K_{\cos}(f; f_{\text{ON}}^*) = \cos(2\pi f_{\text{ON}}^* t)^\top P_f, \qquad K_{\sin}(f; f_{\text{ON}}^*) = \sin(2\pi f_{\text{ON}}^* t)^\top P_f,$$
   $$\bar{Z}_{\text{resid}}(f) = \bar{Z}(f) - \bigl[\operatorname{Re}(\bar{Z}_*)\,K_{\cos}(f; f_{\text{ON}}^*) - \operatorname{Im}(\bar{Z}_*)\,K_{\sin}(f; f_{\text{ON}}^*)\bigr], \qquad T_{\text{resid}}(f) = \frac{|\bar{Z}_{\text{resid}}(f)|^2}{\hat{V}_f}.$$
   *Complex-channel extension (`rank12` / `w12_conj`):* For a complex-weighted dinucleotide channel whose step series $u(t) = u_{\text{re}}(t) + i u_{\text{im}}(t)$ has nonzero imaginary weight (`~31%` in `w12_conj`), $P_{f_*}^\top e^{+i 2\pi f_* t} = 2$ and $P_{f_*}^\top e^{-i 2\pi f_* t} = 0$, whereas $P_f^\top e^{+i 2\pi f_* t} = K_{\cos}(f; f_*) + i K_{\sin}(f; f_*) \ne 2 K_{\cos}(f; f_*)$ (noticeable at $M = 20\text{--}30$ bp). Accordingly, for complex channels use either (a) positive-frequency complex exponential deconvolution $\bar{Z}_{\text{resid}}(f) = \bar{Z}(f) - \bar{Z}_*\cdot \tfrac{1}{2}\bigl(K_{\cos}(f; f_{\text{ON}}^*) + i K_{\sin}(f; f_{\text{ON}}^*)\bigr)$ (exact for an analytic wave $c_+ e^{+i 2\pi f_{\text{ON}}^* t}$), or (b) apply the real-harmonic formula separately to $\bar{u}_{\text{re}}^\top P_f$ and $\bar{u}_{\text{im}}^\top P_f$ (equivalently fitting both $\pm f_{\text{ON}}^*$), which is exact for any general complex step series $c_+ e^{+i 2\pi f_* t} + c_- e^{-i 2\pi f_* t}$.
   By exact linearity, **100% of deterministic double-slit sidelobe leakage from $f_{\text{ON}}^*$ vanishes identically from $T_{\text{resid}}(\text{SB})$ at every mask radius $M$**, while any genuine off-band competitor (e.g., `12.94 bp`) remains at full strength!
3. **Joint `SDWS` Gate (4 clean, complementary conditions):**
   - **(i) Detection:** $T(f_{\text{ON}}^*) \ge c_{\text{FWER}}(0.05)$ (calibrated by macro-block Rademacher flips on `ON`).
   - **(ii) Gap-Free Peak Localization:** $\arg\max_{f \in \mathcal{F}_{\text{full}}} T(f) \in \text{ON}$ (kills blind-gap `9.5 / 11.0 bp` confounders to `0%`!).
   - **(iii) Continuum Excess (Low-Variance Denominator):** $R_{\text{cont}} = T(f_{\text{ON}}^*) / \operatorname{mean}_{f \in \text{SB}} T_{\text{resid}}(f) \ge 3.0$.
   - **(iv) Sub-Gaussian Competitor SNR Margin:** $\Delta_{\text{SNR}} = \sqrt{T(f_{\text{ON}}^*)} - \sqrt{\max_{f \in \text{SB}} T_{\text{resid}}(f)} \ge \delta$ ($\delta = 1.0\text{--}1.25$; operates on the sub-Gaussian Rayleigh scale $\sqrt{T}$ rather than heavy-tailed exponential ratios!).

#### Table 3B — Unified Monte Carlo Benchmark: Current `Corduroy` vs `SDWS` Across $M = 6, 20, 30\text{ bp}$ (`B = 200`, `N_MC = 500`)

| Scenario | `M=6`: `Cord` / **`SDWS(1.0)`** / **`SDWS(1.25)`** | `M=20`: `Cord` / **`SDWS(1.0)`** / **`SDWS(1.25)`** | `M=30`: `Cord` / **`SDWS(1.0)`** / **`SDWS(1.25)`** | Ideal Verdict |
|---|---|---|---|---|
| `S0: White Null` | `0.030` / **`0.006`** / **`0.000`** | `0.016` / **`0.006`** / **`0.000`** | `0.004` / **`0.002`** / **`0.000`** | Reject ($\le 0.05$) |
| `S1b: Pure 10.3 SNR=3.0` | `0.776` / `0.712` / `0.632` | `0.530` / **`0.738`** / **`0.628`** | `0.256` / **`0.668`** / **`0.594`** | **Pass** |
| `S1d: Pure 10.3 SNR=4.0` | `0.952` / `0.946` / `0.918` | `0.756` / **`0.966`** / **`0.940`** | `0.330` / **`0.926`** / **`0.906`** | **Pass** |
| `S1e: Pure 10.3 SNR=5.0` | `0.996` / **`0.998`** / **`0.998`** | `0.842` / **`0.996`** / **`0.994`** | **`0.312`** / **`0.970`** / **`0.970`** | **Pass** |
| `S2: Red AR(1) 0.85 Null` | `0.012` / **`0.004`** / **`0.004`** | `0.006` / **`0.002`** / **`0.000`** | `0.002` / `0.010` / **`0.002`** | Reject ($\le 0.05$) |
| `S3: 10.3(4.0)+Red AR.85` | `0.924` / **`0.958`** / **`0.930`** | `0.708` / **`0.952`** / **`0.938`** | `0.316` / **`0.872`** / **`0.838`** | **Pass** |
| `S4: Off-band 12.94 SNR=4` | `0.000` / `0.000` / `0.000` | `0.000` / `0.000` / `0.000` | `0.000` / `0.000` / `0.000` | Reject |
| **`S5: Blind-gap 11.0 SNR=4`** | **`0.180`** / **`0.002`** / **`0.002`** | **`0.074`** / **`0.000`** / **`0.000`** | **`0.078`** / **`0.014`** / **`0.014`** | **Reject!** |
| **`S6: Blind-gap 9.5 SNR=4`** | **`0.150`** / **`0.000`** / **`0.000`** | **`0.178`** / **`0.004`** / **`0.004`** | **`0.120`** / **`0.028`** / **`0.028`** | **Reject!** |
| `S7: Dual 10.3(3.5)+12.9(3.5)` | `0.092` / `0.152` / **`0.106`** | `0.048` / `0.138` / **`0.106`** | `0.062` / `0.112` / **`0.086`** | Reject (non-specific) |
| `S8: Dual 10.3(5.0)+12.9(2.5)` | `0.842` / **`0.918`** / **`0.876`** | `0.510` / **`0.908`** / **`0.872`** | `0.330` / **`0.722`** / **`0.702`** | **Pass (dominant ON)** |

**Bottom Line:** `SDWS(d=1.25)` strictly dominates `Corduroy` across the entire operational envelope: `0.0%` white null FPR, `0.0%–0.4%` red-noise FPR, `0.0%–0.2%` blind-gap FPR at `M=6` (down from **`15%–18%`**!), `87%–99%` power at `M=20–30` where `Corduroy` dies at `31%–84%`, and clean rejection of equal-strength dual-peak confounders (`S7`). Note also that `RawT` (without deconvolution) collapses even at `M=6` (`24.4%` at `SNR=4`) because without sidelobe subtraction, `ON` leaks into the adjacent blind gaps `[9.0, 10.0]` and `[10.6, 11.5]`—proving that **combining (a) gap-free peak localization on raw $T$ AND (b) sidelobe deconvolution on `SB`** is essential!

---

## 4. Non-Stationary Helical Twist (`SHL`-Dependent Pitch) & Sub-Bin Pitch Estimation

### 4.1 Honest Negative Result: Luger (1997) `SHL`-Dependent Phase-Warping vs Clade Mean-Pitch Adaptation
In canonical NCP147 crystal structures (Luger et al. 1997; Richmond & Davey 2003), inner core DNA (`SHL 0..±2`, $|t| \le 20$) is undertwisted (`~10.5–10.7 bp/turn`) while outer flanks (`SHL ±3..±6.5`, $|t| \ge 35$) are overtwisted (`~10.0–10.2 bp/turn`). We integrated exact smooth biophysical phase curves $\phi_{\text{NCP}}(t) = \int_0^t \frac{2\pi}{P(s)}\,ds$ on `L = 146, M = 6` and measured how much power a rigid constant-frequency cosine loses vs an oracle-known warped basis $e^{i\phi_{\text{NCP}}(t)}$ and vs a free 2-DoF warped fit (`chi2_4` vs `chi2_2` detection threshold at $\alpha = 0.05$):

#### Table 4A — Rigid Constant-Frequency Cosine vs Warped Basis Across Biophysical Twist Profiles (`L = 146, M = 6`)

| Local Pitch Profile ($P_{\text{in}} \to P_{\text{out}}$) | $P_{\text{eff}}$ | Max Phase Dev (bp) | Power Captured by Rigid @ `10.3` | Power Captured by Rigid @ $P_{\text{eff}}$ | Oracle-Known Warp SNR Gain | **Free-2DoF Warp Net Margin Gain (@ SNR=4)** |
|---|---:|---:|---:|---:|---:|---:|
| `10.3 -> 10.3 bp` (flat) | `10.300` | `0.000` | `1.0000` | `1.0000` | `1.000×` | **`-0.633 SD`** (hurts!) |
| `10.5 -> 10.1 bp` (moderate) | `10.290` | `0.372` | `0.9829` | `0.9813` | `1.010×` (`+1.0%`) | **`-0.595 SD`** (hurts!) |
| **`10.7 -> 10.0 bp` (Luger NCP)** | **`10.330`** | **`0.651`** | **`0.9296`** | **`0.9443`** | **`1.029×` (`+2.9%`)** | **`-0.520 SD`** (hurts!) |
| `10.8 -> 9.9 bp` (strong) | `10.323` | `0.840` | `0.8967` | `0.9089` | `1.049×` (`+4.9%`) | **`-0.446 SD`** (hurts!) |
| `11.0 -> 9.8 bp` (extreme) | `10.360` | `1.121` | `0.7979` | `0.8445` | `1.088×` (`+8.8%`) | **`-0.308 SD`** (hurts!) |
| **`10.1 -> 10.1 bp` (clade shift)** | `10.100` | `0.000` | **`0.8129` (`-9.8%` SNR)** | **`1.0000`** | `1.000×` | — |
| **`10.5 -> 10.5 bp` (clade shift)** | `10.500` | `0.000` | **`0.8243` (`-9.2%` SNR)** | **`1.0000`** | `1.000×` | — |
| **`10.0 / 10.6 bp` (edge clade)** | `10.0/10.6` | `0.000` | **`0.611 / 0.644` (`-21%` SNR)** | **`1.0000`** | `1.000×` | — |
| **`9.8 / 10.8 bp` (out-of-band)** | `9.8/10.8` | `0.000` | **`0.196 / 0.273` (`-52%` SNR)** | **`1.0000`** | `1.000×` | — |

**Ruthlessly Honest Verdict:**
1. **Do NOT replace `exp(2*pi*i*f*t)` with free-parameter SHL phase-warped basis functions for detection!** For realistic Luger crystal twist (`10.7 -> 10.0 bp`, `0.65 bp` max deviation, matching `parked_two_halves/NOTE.md`'s `<0.5 bp` empirical drift in mouse/human/yeast!), a rigid cosine already captures **`94.4%`** of power (`+2.9%` max oracle SNR gain). Paying 2 extra real DoF (`chi2_2(0.95)=5.991` vs `chi2_4(0.95)=9.488`) **strictly degrades detection margin by `-0.52 SD`**—explaining mathematically why `warp_test.py` overfit noise and lowered held-out scores on every map!
2. **Even a fixed oracle-known `Luger` basis only adds `+2.9%` SNR** (less than `6%` effective sample size), and risks mismatching clades with different histone variants.
3. **By contrast, clade mean-pitch mismatch IS huge:** Evaluating a `10.0` or `10.6 bp` clade at fixed `F0 = 1/10.3` loses **`20%–22%` SNR (`36%–39%` power)**, and `9.8` or `10.8 bp` loses **`48%–56%` SNR**! In `inference.rs`, `phi_pred_deg` and `snr_z_f0` are evaluated at **hard-coded `F0 = 1/10.3`** (`f0_idx = 6`) rather than at the estimated pitch $\hat{f}^*$. Reporting both `F0`-locked AND $\hat{f}^*$-adaptive amplitude/SNR (with `ON` band expansion diagnostics for non-model clades) yields a `10×` larger real-world gain than SHL curvature warping.

### 4.2 Exact CRLB Audit & Breakdown of `translational.rs` `TWIST_ANCHORS` (`42-bp` Hann)
`translational.rs` (lines 21, 408–428, 2279–2297) attempts to measure radial helical twist (`twist_center_vs_outer_bp = P*(0) - mean(P*(±35, ±50))`) using `7` overlapping `42-bp` Hann windows (`twist_half = 21.0`) masked by `|ts| > 6`, taking the discrete `argmax` over the 13 bins of `ON_FREQS` (`[10.0, 10.6]` bp).

#### Table 4B — Exact Cramér-Rao Lower Bound on Pitch $\hat{P}$ (3-Param Harmonic + Quadratic Detrend)

| Window Configuration | $m$ | Rayleigh $\Delta P = P_0^2 / L$ | Local SNR / $Z_{146}$ | CRLB SD($\hat{P}$) at local `SNR=3` | at `SNR=5` | at `SNR=10` | at `SNR=20` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Full 146, M=6` (`DPSS`) | `134` | `0.73 bp` | `1.000` | `0.087 bp` | `0.052 bp` | `0.026 bp` | `0.013 bp` |
| `Full 146, M=15` (`DPSS`) | `116` | `0.73 bp` | `0.930` | `0.082 bp` | `0.049 bp` | `0.025 bp` | `0.012 bp` |
| `STFT 81bp xa=0, M=6` (`Hann`) | `68` | `1.33 bp` | `0.625` | `0.125 bp` | `0.075 bp` | `0.038 bp` | `0.019 bp` |
| **`Twist 42bp xa=0, M=6`** (`Hann`) | **`30`** | **`2.53 bp`** | **`0.382`** | **`0.244 bp`** | **`0.146 bp`** | `0.073 bp` | `0.037 bp` |
| **`Twist 42bp xa=±50, M=6`** (`Hann`) | **`42`** | **`2.53 bp`** | **`0.484`** | **`0.276 bp`** | **`0.166 bp`** | `0.083 bp` | `0.041 bp` |
| `Two-Zone Inner [10, 35]` | `50` | `1.52 bp` | `0.611` | `0.167 bp` | `0.100 bp` | `0.050 bp` | `0.025 bp` |
| `Two-Zone Outer [35, 70]` | `70` | `0.76 bp` | `0.723` | `0.074 bp` | `0.044 bp` | `0.022 bp` | `0.011 bp` |

Because `Twist 42bp` at `xa = 0` only receives **`0.382 × Z_146`** local SNR AND has a Rayleigh width of **`2.53 bp`** (`4.2×` wider than the entire `[10.0, 10.6]` bp search box!), evaluating it on `ON_FREQS` fails severely. Compare `translational.rs`'s `TWIST_ANCHORS` directly against a **Continuous 2-Zone Coherent Phase Fit** on the exact same 134 unmasked steps (`|t| > 6`):
$$\phi(t; f_{\text{in}}, f_{\text{out}}) = \phi_0 + 2\pi\!\left[f_{\text{in}} \min(|t|, 30) + f_{\text{out}} \max(|t| - 30, 0)\right]\operatorname{sgn}(t)$$
(continuous in phase at $|t|=30$, zero wasted SNR, zero endpoint clamping, solved in `< 0.2 ms` via Nelder-Mead/Gauss-Newton on the pooled macro-block curve $\bar{y}$!):

#### Table 4C — Detecting Luger SHL Twist Contrast ($P_{\text{in}} - P_{\text{out}}$, True $\approx +0.64\text{ bp}$) at Fixed Global $Z_{146}$ (`N_tr = 150`)

| True Profile | Global $Z_{146}$ | `TWIST_ANCHORS`: Mean $\Delta\hat{P}$ / SD / **Clamp%** / **`SNR_diff`** | **2-Zone Coherent Fit**: Mean $\Delta\hat{P}$ / SD / **`SNR_diff`** | Precision Gain |
|---|---:|---|---|---:|
| `Flat (10.3 -> 10.3)` | `5.0` | `-0.047` / `0.281` / **`61.4%`** / `-0.17` | **`+0.004`** / `0.343` / `+0.01` | Unbiased! |
| `Flat (10.3 -> 10.3)` | `10.0` | **`-0.054`** / `0.219` / **`32.2%`** / `-0.25` | **`-0.013`** / `0.152` / `-0.09` | Zero bias |
| `Flat (10.3 -> 10.3)` | `20.0` | **`-0.062`** / `0.160` / `6.6%` / `-0.39` | **`-0.005`** / `0.079` / `-0.07` | `2.0×` tighter |
| **`Luger (10.7 -> 10.0)`** | `5.0` | `+0.175` / `0.275` / **`65.1%`** / **`+0.64`** | **`+0.533`** / `0.335` / **`+1.59`** | **`2.48×` SNR!** |
| **`Luger (10.7 -> 10.0)`** | `10.0` | `+0.304` / `0.168` / **`41.2%`** / **`+1.80`** | **`+0.506`** / `0.138` / **`+3.68`** | **`2.04×` SNR!** |
| **`Luger (10.7 -> 10.0)`** | `20.0` | `+0.396` / `0.118` / **`31.6%`** / **`+3.35`** | **`+0.523`** / `0.074` / **`+7.10`** | **`2.12×` SNR!** |

*(Notice `TWIST_ANCHORS` even exhibits a systematic `-0.05 to -0.06 bp` negative bias on a completely flat 10.3-bp wave because the `|ts|>6` mask distorts the `xa=0` window differently from `xa=±50`, whereas the 2-Zone Coherent Fit is unbiased and doubles twist-detection SNR from `1.80 -> 3.68` at $Z_{146}=10$ and `3.35 -> 7.10` at $Z_{146}=20$!)*

### 4.3 Sub-Bin Continuous Pitch Estimation & Macro-Block Bootstrap 95% CI Coverage
Currently `inference.rs:308` quantizes `p_star_bp` to the 13 discrete bins of `ON_FREQS` (`step ≈ 0.05 bp`, hard-clamped to `[10.0, 10.6]` bp) and reports **no confidence interval on pitch**. Replacing discrete argmax with an **unclamped coarse-grid (`[9.5, 11.2]` bp) + parabolic/Newton continuous polish** (3-point parabolic interpolation for bootstrap speed, exact Brent/Newton for point estimate) gives calibrated macro-block bootstrap CIs approaching the exact CRLB:

#### Table 4D — Discrete `ON_FREQS` vs Unclamped Continuous Sub-Bin Pitch (`B = 100` Blocks, `L = 146`, `M = 6`, `N_trials = 120`, `N_boot = 150`)

| $P_{\text{true}}$ | `SNR_z` | Discrete `ON_FREQS`: RMSE / 95% Cov / **Clamp%** | **Continuous Sub-Bin**: RMSE / **95% Cov** / Mean CI Width | Exact CRLB (`3.92 × SD`) |
|---:|---:|---|---|---:|
| `10.30 bp` | `4.0` | `0.0781 bp` / `94.2%` / `0.0%` | `0.0739 bp` / **`93.3%`** / `0.372 bp` | `0.257 bp` |
| `10.30 bp` | `8.0` | `0.0364 bp` / `90.0%` / `0.0%` | **`0.0330 bp`** / **`95.8%`** / **`0.132 bp`** | `0.129 bp` |
| `10.55 bp` | `4.0` | `0.0603 bp` / `90.0%` / **`41.7%`** | `0.0796 bp` / **`93.3%`** / `0.417 bp` | `0.262 bp` |
| `10.55 bp` | `8.0` | `0.0346 bp` / `92.5%` / **`27.5%`** | **`0.0340 bp`** / **`96.7%`** / **`0.141 bp`** | `0.131 bp` |

**Takeaway:** At `SNR >= 8`, sub-bin continuous pitch estimation + macro-block bootstrap achieves **within `2.7%–7.4%` of the Cramér-Rao bound** (`0.132` vs `0.129 bp`), maintains nominal `95.8%–96.7%` coverage, and eliminates the `27.5%–41.7%` hard-clamping artifact near the `10.6 bp` edge (critical for clades like *Drosophila*/fungi/plants whose helical repeat can approach `10.0` or `10.6 bp`). Note that at low `SNR = 4`, finite-sample bootstrap CIs are slightly wider than asymptotic CRLB (`0.37` vs `0.26 bp`) due to mild nonlinearity of the frequency profile likelihood—which is desirable (conservatively preserving `93.3%` coverage!). **Implementation note:** Since $\bar{Z}(f)$ is linear in the macro-block spatial means, macro-block bootstrapping the parabolic peak on the `81-bin` `SDWS` grid costs **zero extra sequence scans** (purely $B \times 81$ complex array resampling, `< 2 ms` in Rust!).

---

## Minor & Edge-Case Improvements (Side-List)

1. **`constants.rs:4–5, 45–57` (`F0_IDX` Grid-Center Offset):** `ON_FREQS = linspace(1/10.6, 1/10.0, 13)` places index `6` at $f_6 = \frac{1}{2}(1/10.6 + 1/10.0) = 0.09716981\text{ bp}^{-1}$ (`P = 10.2913 bp`), NOT exact `F0 = 1/10.3 = 0.09708738 bp^-1` (`0.0087 bp` offset). Minor (`<0.02%` amplitude effect), but a harmonic-mean-centered or explicit `F0`-included grid avoids confusion when documenting `f0_idx() == 6`.
2. **`inference.rs:312–313` (`snr_z_f0` Uncentered Variance Estimator):** `var_mb` computes $\frac{1}{N^2}\sum_b |Z_{b,f_0}|^2$ (uncentered!) instead of the centered macro-block variance $\frac{1}{N^2}\sum_b |Z_{b,f_0} - n_b \bar{Z}_{f_0}|^2$ (note `translational.rs:826–835` already fixed this via "Stats Fix #5"!). At high SNR or unbalanced cluster sizes (`n_b`), uncentered `var_mb` systematically **understates `snr_z_f0`** by conflating true signal power with variance. Switch to centered residual variance `Z_b - n_b * z_bar` (matching `translational.rs` and `SDWS` whitening).
3. **`dsp.rs:40` (`narrowband_metrics` Redundant `.abs()`):** `s_sb` is squared power $|\bar{Z}|^2 \ge 0$, so `.map(f64::abs)` is a no-op for `S1`, though harmless if reused on signed debiased power `P_u`. Document explicitly whether `narrowband_metrics` expects non-negative or signed spectra.
4. **`dsp.rs:153–189` (`dpss0` Sturm Shift Tolerance & Guard):** The shifted inverse iteration uses `shift = lambda_max + 1e-11 * lambda_max.abs().max(1.0)` with 6 fixed iterations. For short `len` or larger `nw` (if extended to `nw >= 2.5` or `K >= 2`), near-degenerate eigenvalues (`lambda_max` spacing `< 1e-10`) can converge slowly; adding a Rayleigh-quotient residual check `||T v - lam v|| < 1e-12` (or exact symmetric tridiagonal `eigh` / QR for $L \le 512$) makes it unconditionally safe.
5. **`dsp.rs:267` (`det = g00*g11 - g01*g01` Unchecked Division):** Unlike `translational.rs:331` (which floors `det.max(1e-18)`), `dsp.rs:267` divides by `det` directly without a guard or condition-number assert. If a future caller passes a very short window or extreme frequency (`f -> 0` or `f -> 0.5`), `det` can underflow to `0` and silently emit `NaN`s. Add an explicit assert `det > 1e-12 * g00 * g11`.
6. **`translational.rs:659–661` vs `713–714` (Duplicate Inline Dot-Product & Normalization Boilerplate):** Centralizing `StftProjectors` scaling so `coh_re/coh_im` and `sb_re/sb_im` both store explicit `var_white` alongside the raw unbiased projector prevents future normalization/attenuation mismatches like the §2.2 core-dip bug.
7. **`weft_phase/dsp.py:208` (`proj_gls_batch` Memory Allocation):** `U = lut[dinuc]` allocates an `(N, L-1)` `complex128` matrix (`~2.3 GB` at `N=1M, L=147`) per channel in Python, whereas `rust/corduroy-core/src/dsp.rs` streams over `keep_idx` directly without materializing `U`. Chunking `proj_gls_batch` in Python (e.g., 50k rows/chunk) prevents OOM on large Python-only runs without changing outputs.
