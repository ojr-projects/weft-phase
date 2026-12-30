# Step-Axis Masked GLS Projector Specification (`choice_lab.projector`)

**Module:** `investigations/tree_of_life/choice_lab/projector.py`  
**Verification Suite:** `tests/test_choice_projector.py`  
**Frozen Engine Policy:** Standalone Python/NumPy/SciPy implementation outside `rust/` and `weft_phase/` (zero engine modifications; zero cohort outcome reads).

---

## 1. Coordinate Geometry and Exact Biophysical Channels

The projector eliminates the Stage-1 base-averaging `[1, 2, 1]/4` proxy (`core_method_synthesis.md` §1.2) by evaluating dinucleotide channels natively on the true dinucleotide step axis while supporting both integer-base and half-base anchor midpoints (`corduroy` convention):

| Anchor geometry | Flag | Base window `L_base` | Base coordinates `b_k` (bp) | Step count `L_steps` | Step coordinates `t_s = (b_s + b_{s+1}) / 2` (bp) | Example assays |
|---|---:|---:|---|---:|---|---|
| Integer-base center (odd TSD) | `is_half=False` | `147` (`[c-73, c+74)`) | `{-73, -72, ..., 0, ..., +73}` | `146` | `{-72.5, -71.5, ..., -0.5, +0.5, ..., +72.5}` | 9-bp Maize *Mu* TSD (`c = start + 4`), single-base SNVs |
| Half-base center (even TSD) | `is_half=True` | `148` (`[c-73, c+75)`) | `{-73.5, -72.5, ..., -0.5, +0.5, ..., +73.5}` | `147` | `{-73, -72, ..., 0, ..., +73}` | 8-bp *Hermes* TSD, 4-bp `TTAA` (*piggyBac*) |

### Channels and Native Axes

ASCII DNA sequences are encoded to `uint8` (`A=0, C=1, G=2, T=3, other/out-of-contig=4`).

| Channel | Native axis | Coding on valid coordinates | Invalidity rule | RC parity |
|---|---|---|---|---|
| `WW-SS` (primary) | Dinucleotide steps (`t_s`) | `+1` for `{AA, AT, TA, TT}`; `-1` for `{CC, CG, GC, GG}`; `0` for mixed `W/S` | Invalid if either touching base `b_s` or `b_{s+1}` is protected or non-`ACGT` | Even: $x_{\mathrm{rc}}(t) = +x(-t)$ |
| `TA-AT` | Dinucleotide steps (`t_s`) | `+1` for `TA`; `-1` for `AT`; `0` otherwise | Same step-touching exclusion | Even: $x_{\mathrm{rc}}(t) = +x(-t)$ |
| `YR-RY` | Dinucleotide steps (`t_s`) | `+1` for `{CA, CG, TA, TG}`; `-1` for `{AC, AT, GC, GT}`; `0` otherwise | Same step-touching exclusion | Even: $x_{\mathrm{rc}}(t) = +x(-t)$ |
| `W-S` | Mononucleotide bases (`b_k`) | `+1` for `{A, T}`; `-1` for `{C, G}` | Invalid if base `b_k` is protected or non-`ACGT` | Even: $x_{\mathrm{rc}}(b) = +x(-b)$ |

On unambiguous DNA, `WW-SS` satisfies the exact identity $(\mathrm{WW\text{-}SS})_s = \frac{1}{2}\big((\mathrm{W\text{-}S})_s + (\mathrm{W\text{-}S})_{s+1}\big)$, confirming that a fixed `WW-SS` linear projection is linear in the flank base indicators (`core_method_synthesis.md` §1.2).

---

## 2. Strict Step-Touching Motif Exclusion and Edge Cropping

Let $\mathcal{P} \subset \{b_0, \dots, b_{L_{\mathrm{base}}-1}\}$ be the protected base set (specified via inclusive `protected_base_span=(lo, hi)`, arbitrary `protected_base_offsets`, and/or boolean `protected_base_mask`, always expressed in the oriented frame of the site). A base $k$ is valid iff $b_k \notin \mathcal{P}$ and $\text{enc}_k \in \{0,1,2,3\}$. For dinucleotide step channels, step $s$ is valid iff **both** $k=s$ and $k=s+1$ are valid:

$$
v_s = \mathbf{1}\!\left[b_s \notin \mathcal{P} \land b_{s+1} \notin \mathcal{P} \land \text{enc}_s < 4 \land \text{enc}_{s+1} < 4\right].
$$

Consequences for prespecified Maize *Mu* spans (`is_half=False`, `L_steps=146`):
- **`[-7, +7]` (15-bp primary target motif):** discards 16 touching steps `{-7.5, ..., +7.5}`, retaining **130** valid steps (`|t_s| >= 8.5`).
- **`[-8, +8]` (17-bp sensitivity):** discards 18 touching steps `{-8.5, ..., +8.5}`, retaining **128** valid steps (`|t_s| >= 9.5`).
- **`[-10, +10]` (21-bp sensitivity):** discards 22 touching steps `{-10.5, ..., +10.5}`, retaining **124** valid steps (`|t_s| >= 11.5`).
- **Half-step `[-7.5, +7.5]` (16-bp, `is_half=True`, `L_steps=147`):** discards 17 touching steps `{-8, ..., +8}`, retaining **130** valid steps (`|t_s| >= 9`).

**Mask semantics alignment with frozen `corduroy`:** `corduroy` retains steps with $|t_s| > M$. Thus `corduroy` `M=5` on `T_STEP_146` discards `{-4.5, ..., +4.5}` (matching protected bases `[-4, +4]`), `M=8` matches protected bases `[-7, +7]`, and on `T_STEP_147_HALF` `M=6` matches protected bases `[-5.5, +5.5]`. Near contig ends (`extract_window_around_center`), out-of-contig coordinates are padded with code `4` so edge-cropped steps are excluded automatically without altering the nominal full-window coordinates or taper index.

---

## 3. Cropped Positive DPSS Weighted Least Squares & Nyquist Singularity

### 3.1 Taper Cropping
Compute the full-window principal Slepian taper $w^{\mathrm{full}} = \mathrm{DPSS}_0(L_{\mathrm{axis}}, NW=1.0, K=1)$ (symmetrized to exact theoretical evenness $w_i = w_{L-1-i}$ and unit $\ell_2$ norm; strictly positive everywhere). Crop strictly to the valid support $\mathcal{V} = \{i : v_i = 1\}$ of size $m = |\mathcal{V}|$ without recomputing gapped prolate tapers, and normalize:

$$
\tilde{w}_i = \frac{w^{\mathrm{full}}_i}{\sum_{j \in \mathcal{V}} w^{\mathrm{full}}_j}, \qquad s_i = \sqrt{\tilde{w}_i} > 0 \quad (i \in \mathcal{V}).
$$

### 3.2 Non-Nyquist Weighted Least Squares ($0 < f < 0.5\text{ bp}^{-1}$, $|f - 0.5| \ge 10^{-12}$)
With scaled coordinate $u_i = t_i / \max_j |t_j| \in [-1, 1]$, form the $m \times 5$ weighted design matrix:

$$
A(f) = \operatorname{diag}(s)\,\begin{bmatrix} 1 & u & u^2 & \cos(2\pi f t) & \sin(2\pi f t) \end{bmatrix}_{i \in \mathcal{V}}.
$$

The harmonic estimates $(\hat{\beta}_{\cos}, \hat{\beta}_{\sin})$ solve $\min_{\beta \in \mathbb{R}^5} \|A(f)\beta - \operatorname{diag}(s) y_{\mathcal{V}}\|_2^2$. Full-design numerical rank and condition number $\kappa(A) = \sigma_{\max}(A)/\sigma_{\min}(A)$ are evaluated via thin SVD of $A(f)$. Projection weights are computed via Frisch-Waugh-Lovell QR orthonormalization of the weighted polynomial block $[1, u, u^2]$ with two-pass re-orthogonalization, followed by thin SVD of the residualized harmonic block $C_\perp$:

$$
\begin{bmatrix} w_{\cos}^\top \\ w_{\sin}^\top \end{bmatrix} = C_\perp^+ \operatorname{diag}(s), \qquad
z(f) = \hat{\beta}_{\cos}(f) - i\,\hat{\beta}_{\sin}(f) = \sum_{i \in \mathcal{V}} \big(w_{\cos, i} - i\,w_{\sin, i}\big) y_i.
$$

Under this convention (matching frozen `corduroy` `a - i*b`), a pure sinusoid $y(t) = A\cos(2\pi f t - \phi) + c_0 + c_1 t + c_2 t^2$ recovers $\hat{\beta}_{\cos} = A\cos\phi$, $\hat{\beta}_{\sin} = A\sin\phi$, and $z = A e^{-i\phi}$ to machine precision.

### 3.3 Nyquist $P = 2.0\text{ bp}$ ($f = 0.5\text{ bp}^{-1}$) Singularity Handler
On unit-spaced integer or half-integer coordinates, $\cos(\pi t_i)$ and $\sin(\pi t_i)$ are linearly dependent (rank 4 instead of 5):
- Integer grid (`is_half=True` steps, `is_half=False` bases): $\sin(\pi t_i) \equiv 0$ and $\cos(\pi t_i) = (-1)^{t_0}(-1)^i$ (reflection-**even**).
- Half-integer grid (`is_half=False` steps, `is_half=True` bases): $\cos(\pi t_i) \equiv 0$ and $\sin(\pi t_i) = \sin(\pi t_0)(-1)^i$ (reflection-**odd**).

Whenever $|f - 0.5| < 10^{-12}$, `build_projection_operator` replaces the singular 2-column trig block with the single identifiable alternating column $a_i = (-1)^i$ beside $[1, u, u^2]$ ($m \times 4$ full-rank weighted design, expected rank 4):
- Integer grid (`nyquist_parity="even"`): $\hat{\beta}_{\cos} = (-1)^{t_0}\hat{\beta}_{\mathrm{alt}}$, $\hat{\beta}_{\sin} = 0$.
- Half-integer grid (`nyquist_parity="odd"`): $\hat{\beta}_{\cos} = 0$, $\hat{\beta}_{\sin} = \sin(\pi t_0)\hat{\beta}_{\mathrm{alt}}$.

**2.0 bp limit on half-integer step grids (`is_half=False`):** Because $\cos(\pi t_i) \equiv 0$ on half-integer steps (such as odd-length 9-bp Maize *Mu* TSDs), the reflection-even 1-df feature (`even_1df` / $\hat{\beta}_{\cos}$) at $P = 2.0\text{ bp}$ is identically zero across all windows. Consequently, in 1-df Maize *Mu* specificity analyses, `2.0 bp` is structurally zero (giving **76 live 1-df off-band rivals** out of the 77 off-band grid bins); challenging $2.0\text{ bp}$ on half-integer step grids requires the oriented 2-df feature ($\hat{\beta}_{\sin}$).

### 3.4 Conditioning, Extractors, Strand Conjugacy & Ambiguous Offsets
- **Validity gate:** A frequency is marked `valid=True` iff $m \ge \max(p, \text{min\_valid\_steps})$ (default `min_valid_steps=16`), $\text{rank}(A) = p$ ($p=5$ non-Nyquist, $p=4$ Nyquist), and $\kappa(A) \le \text{max\_cond}$ (default `1e8`). Invalid frequencies yield `NaN` coefficients.
- **Unoriented vs. oriented extractors:** `extract_even_1df(res)` returns the reflection-even `beta_cos` (mandatory when biological polarity is not independently established); `extract_oriented_2df(res)` returns `[beta_cos, beta_sin]`.
- **Reverse-complement strand conjugacy:** Because `WW-SS`, `W-S`, `TA-AT`, and `YR-RY` are RC-even and $w^{\mathrm{full}}$ is exactly even, reversing both the sequence and any asymmetric protected mask ($b \mapsto -b$) leaves $\hat{\beta}_{\cos}$ invariant and negates $\hat{\beta}_{\sin}$, yielding $z_- = \overline{z}_+$.
- **Ambiguous anchor offset propagation (`project_ambiguous_offsets`):** Given discrete anchor offsets $\{(d_k, p_k)\}$ ($\sum_k p_k = 1$, $p_k \ge 0$, integer or half-integer $d_k$ in the oriented frame), computes the **genomic union of protected bases across all active offsets ($p_k > 0$)** and applies that shared union mask inside every offset window before averaging $\bar{z} = \sum_k p_k z_k = \bar{\beta}_{\cos} - i\,\bar{\beta}_{\sin}$, guaranteeing strict `< 1e-15` invariance to mutations anywhere in the union protected motif span (zero motif leakage across shifted windows).

---

## 4. Prespecified Target Frequency and Gap-Free Competitor Grid

- **`F0_TARGET`:** $1 / 10.3 = 0.09708737864077670\text{ bp}^{-1}$ (exact period $10.300000\text{ bp}$).
- **Frozen `corduroy` nearest ON bin (`F0_IDX = 6`):** $\frac{1}{2}(1/10.6 + 1/10.0) = 0.09716981132075472\text{ bp}^{-1}$ (period $10.291262\text{ bp}$).
- **Exact offset (`F0_VS_CORDUROY_DELTA`):** $-8.243268 \times 10^{-5}\text{ bp}^{-1}$ ($+0.008738\text{ bp}$ in period).

`build_competitor_grid()` exports a sorted, deduplicated **91-frequency** grid (`f0_index = 44`) covering all prespecified bands without omitted gaps:

| Grid subset | Period range / values (bp) | Bin count | Mask attribute |
|---|---|---:|---|
| Target band (incl. exact `1/10.3`) | `[10.0, 10.6]` | 14 | `target_band_mask` |
| Off-band rivals (total strictly outside `[10.0, 10.6]`; **76 live in 1-df** for `is_half=False` since `2.0 bp` has $\hat{\beta}_{\cos} \equiv 0$, **77 live in oriented 2-df** or `is_half=True`) | all off-band frequencies | 77 (76 live 1-df for *Mu*) | `offband_rival_mask` |
| Original sidebands | `[7.5, 9.0]` (25) $\cup$ `[11.5, 13.5]` (25) | 50 | `sideband_original_mask` |
| Previously omitted upper gap | `[9.0, 10.0]` | 13 | `gap_9_10_mask` |
| Previously omitted lower gap | `[10.6, 11.5]` | 13 | `gap_10p6_11p5_mask` |
| Coding harmonics | `{2.0, 3.0, 6.0, 9.0}` | 4 | `coding_harmonic_mask` |
| Comb harmonics (`10.0` shared w/ target edge) | `{10.0, 15.0, 30.0}` | 3 | `comb_harmonic_mask` |

---

## 5. Programmatic Verification Results

Regenerated via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=.:rust/corduroy-py/python python3 -O -m unittest -v tests/test_choice_projector.py
PYTHONPATH=.:rust/corduroy-py/python OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -O tests/test_choice_projector.py --summary
```

All **14 / 14** unit tests pass under `python3 -O` (confirming zero reliance on stripped `assert` statements, including union protected-base mutation invariance `< 1e-15` across ambiguous offsets and the `76` live 1-df off-band rival verification at `is_half=False`).

### 5.1 Conditioning Summary (`NW=1.0` DPSS, Full 91-Frequency Grid)

| Geometry & protected base span | Valid steps `m` | `cond(F0)` | `cond(2.0 bp)` | Nyquist rank & parity | `cond(30.0 bp)` | Max `cond` over grid |
|---|---:|---:|---:|---|---:|---:|
| `is_half=False`, `[-7, +7]` (15 bp) | 130 | 4.2905 | 4.2807 | rank 4 (`odd`) | 4.4444 | 4.4444 |
| `is_half=False`, `[-8, +8]` (17 bp) | 128 | 4.3058 | — | rank 4 (`odd`) | — | — |
| `is_half=False`, `[-10, +10]` (21 bp) | 124 | 4.3530 | — | rank 4 (`odd`) | — | — |
| `is_half=True`, `[-7.5, +7.5]` (16 bp) | 130 | 4.2970 | 4.2945 | rank 4 (`even`) | — | 4.4390 |

### 5.2 Numerical Invariance, Phase Recovery, and Frozen `corduroy` Parity

| Check | Max measured error | Gate | Status |
|---|---:|---:|---|
| Protected-base mutation invariance (`[-7,+7]` mutated incl. `N`, 4 ch, 91 freqs) | `0.0` | `< 1e-15` | PASS |
| `+`/`-` strand RC conjugacy (`z_+` vs `conj(z_-)`, 4 ch, int & half, 91 freqs) | `1.76e-16` | `< 1e-14` | PASS |
| Pure `[1, t, t^2]` quadratic null (sym & asym masks, int & half, 91 freqs) | `6.85e-16` | `< 1e-14` | PASS |
| Pure sinusoid + quadratic drift amplitude/phase recovery (masked & cropped) | `5.79e-15` | `< 1e-13` | PASS |
| `dpss0_taper` vs `corduroy.dpss0_rs` (`L in {146, 147, 148}`) | `3.34e-15` | `< 1e-13` | PASS |
| Operator `weights_complex` vs `corduroy.build_masked_gls_matrix_rs` (int `M=5`) | `6.06e-16` | `< 1e-13` | PASS |
| Operator `weights_complex` vs `corduroy.build_masked_gls_matrix_rs` (half `M=6`) | `2.39e-16` | `< 1e-13` | PASS |
| `BatchProjector` unit `WW-SS` vs `corduroy.proj_gls_batch_rs` (32 clean windows) | `4.93e-15` | `< 1e-13` | PASS |
| `BatchProjector` scaled mouse `w_ww` vs `corduroy.proj_gls_batch_rs` | `1.26e-13` | `< 1e-11` | PASS |

### 5.3 Single-Threaded Batch Throughput (`BatchProjector`)
- **Workload:** `5,000` candidate `147-bp` windows projected across all `91` competitor-grid frequencies (`WW-SS`, `[-7, +7]` mask, `OMP_NUM_THREADS=1`).
- **Fast-path hit rate:** `5,000 / 5,000` (`0` fallback masks).
- **Wall time:** `29.89 ms` (~`167,000` windows/s on 1 CPU thread, well within the `1`-thread / `< 300 MB` RAM budget).
