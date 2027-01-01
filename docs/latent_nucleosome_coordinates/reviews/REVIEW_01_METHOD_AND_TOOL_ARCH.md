# Mathematical, Statistical & Tool-Architecture Review of `01_METHOD.md`

**Reviewer:** `lnc-method-dsp` (Mathematical, Statistical & Tool-Architecture Specialist)  
**Target Document:** [`docs/latent_nucleosome_coordinates/01_METHOD.md`](../01_METHOD.md) (cross-checked against [`02_RESEARCH_DIRECTIONS.md`](../02_RESEARCH_DIRECTIONS.md), [`03_SYNONYMOUS_EXON_PILOT.md`](../03_SYNONYMOUS_EXON_PILOT.md), [`KILL_REPORT.md`](../../../KILL_REPORT.md), [`docs/audit/AUDIT_LOG.md`](../../audit/AUDIT_LOG.md) Passes 44–48, and frozen [`investigations/tree_of_life/pos_lab/`](../../../investigations/tree_of_life/pos_lab/))  
**Verification Basis:** All algebraic identities, numerical tolerances, non-convexity eigenvalues, Jacobi–Anger decompositions, reachable $D_{\mathrm{KL}}(q_* \| q_B)$ ceilings, turn-bin Vernier biases, and throughput benchmarks reported below were verified programmatically in memory under `python3 -O` on synthetic sequences with zero access to real biological `10.3 bp` outcomes and zero access to `VAL_DEV` or `VAULT_FINAL`.

---

## Executive Verdict & Readiness Summary

[`01_METHOD.md`](../01_METHOD.md) sets out a disciplined generative separation between (i) an annotation-blind sequence-projected field, (ii) a forward assay observation kernel $q_a(y)$ fitted and scored through a single probability-convolving likelihood, and (iii) downstream circular queries $R_1(j)$ with explicit propagation of uncertainty. In particular, its probability-level convolution and pre-fit $D_{\mathrm{KL}}(q_* \| q_B)$ benchmark directly address the two primary methodological failures identified in Claude Opus 5.6 Pass 48 (`Steers 245` and `246`).

Before any production code is written, however, **six mathematical and architectural subtleties** must be locked into the specification for **Build Increments 1–3**, and **Increments 4–5** must remain strictly gated behind hard quantitative stop rules:

1. **Exact RC-Even Phase Gauge ($\phi_0 \in \{0, \pi\}$ Only) & Complex Caching (`Increment 1`):** On a canonical genomic strand, $\operatorname{Re}(e^{-i\phi_0} z_d)$ is invariant to reverse complementation **if and only if $\sin\phi_0 = 0$** ($\phi_0 \in \{0, \pi\}$). All calibrated physical dyad maps (after `GSE296340`'s `-1 bp` 1-based export fix in Pass 6 `Steer 19`) lock onto $\phi_0 = \pi$ (`SS` at dyad, $r_d = -\operatorname{Re} z_d$). Any deviation of an empirical unoriented map from $\{0, \pi\}$ is an **assay cut-centering offset**, never a free biological phase for the canonical-strand field. Furthermore, Increment 1 **must cache both quadratures** $( \operatorname{Re} z_d, \operatorname{Im} z_d ) \in \mathbb{C}$, not scalar $r_d$ alone, so oriented queries and exact zero-bias half-base reconstructions remain lossless.
2. **Half-Base Assay & Dyad Parity Without `17.48°` Phase Bias (`Increment 1 -> 2`):** Rounding half-integer fragment midpoints $y = (a+b-1)/2 \in \mathbb{Z} + \tfrac{1}{2}$ to integers introduces a deterministic $\pm 0.5\text{ bp}$ ($\pm 17.4757^\circ$ at $P = 10.3\text{ bp}$) phase bias. Evaluating $K_a(y \mid d)$ directly at exact half-integer displacements $y - d \in \mathbb{Z} + \tfrac{1}{2}$ eliminates phase bias completely (`0.0000°`), while the two-point phase-propagated interpolator $z_{d+1/2}^{\mathrm{interp}} = \tfrac{1}{2}(z_d e^{+i\omega/2} + z_{d+1} e^{-i\omega/2})$ reconstructs direct `148 bp` (`is_half=True`) half-base GLS projections to $r = 0.999991$ with exact RC conjugacy (`5.55e-17`) and zero amplitude loss.
3. **Non-Convexity Under Blur ($K_a \neq I$) & PSD Fisher Scoring (`Increment 2`):** Unlike the unblurred softmax ($K_a = I$), the forward-convolved negative log-likelihood $-\sum_y n_y \log q_a(y)$ is a **difference of convex log-sum-exp functions** whose observed Hessian $\nabla^2 \mathcal{L}(\theta)$ can acquire strictly negative eigenvalues when adjacent helical turns compete under blur (verified: $\lambda_{\min} = -2.455$). By the Law of Total Covariance, the expected Fisher information $\mathcal{I}(\theta) = N \operatorname{Cov}_{y \sim q_a}(\mathbb{E}_{\gamma_\theta(\cdot \mid y)}[x_d])$ is **globally positive semidefinite** everywhere; optimization should therefore combine damped Fisher scoring with `L-BFGS-B` warm-started from `Model B`.
4. **Jacobi–Anger Coarse Rectification Inside `Model R` (`Increment 2`):** Exponentiating an oscillatory rotational score $r_d = |z_d|\cos(\omega d + \psi_d)$ inside $\exp(s_B(d) + \beta_R r_d)$ generates a **zeroth-harmonic coarse envelope** $\log I_0(\beta_R |z_d|) \approx \tfrac{1}{4}\beta_R^2 |z_d|^2$ via the Jacobi–Anger expansion. On blurred assays ($\sigma = 3.5\text{–}5.0\text{ bp}$, such as PE-MNase), Debye–Waller attenuation $\exp(-\omega^2\sigma^2)$ extinguishes $99\%\text{–}99.99\%$ of the rotational KL divergence while leaving $\log I_0(\beta_R |z_d|)$ unattenuated—so **`51.7%` ($\sigma = 3.5\text{ bp}$) to `99.0%–99.5%` ($\sigma = 5.0\text{ bp}$) of `Model R`'s raw gain over `Model B` is phase-blind coarse translational power**, directly explaining Pass 48 `Steer 245`'s *Arabidopsis* result (`g_turn = +0.00094, g_reg = 0.00000`). `Model R` must either subtract $-\log I_0(\beta_R |z_d|)$ or clear an explicit envelope-matched `B + log I_0` / `T-only` ablation before claiming rotational prediction.
5. **Pre-Fit $D_{\mathrm{KL}}(q_* \| q_B)$ Reachability Gate (`Increment 2`, Closing `Steer 246`):** Exact numerical evaluation on `512 bp` tiles proves that pure rotational KL drops from `+0.0091–0.0248 nats` at chemical-map blur ($\sigma = 0.75\text{ bp}$, $\alpha = 0.15\text{–}0.25$, matching Pass 48's `+0.0099` to `+0.0278 nats`) to **`0.00012–0.00032 nats`** at $\sigma = 3.5\text{ bp}$ and **`1 \times 10^{-6}\text{–}3 \times 10^{-6}\text{ nats}`** at $\sigma = 5.0\text{ bp}$. Any registered practical floor must satisfy $\Delta\text{LL}_{\mathrm{floor}} \le 0.5\, D_{\mathrm{KL}}^{\mathrm{rot}}(q_* \| q_B)$ and $\mathrm{MDE}_{80\%} \le D_{\mathrm{KL}}^{\mathrm{rot}}(q_* \| q_B)$ prior to fitting; assays failing this inequality for rotational endpoints must be routed to `STOP_AT_CEILING` before seeing outcomes.
6. **Disjoint-Tract Horizon & Turn-Bin Vernier Leakage (`Increments 3–5`):** Disjoint-tract sequence transport (§3) is algebraically equivalent to `CP1` `S_cross(1/10.3)` ([`KILL_REPORT.md`](../../../KILL_REPORT.md)): it is valid as an ensemble sequence-coherence horizon check, cannot establish single-locus dyad classification or physical histone face preference, and decoheres past center-to-center distance $L_{\mathrm{cc}} = g + W_{\mathrm{tract}} \approx 84.4\text{ bp}$ (`1 rad` phase error at pitch uncertainty $|\Delta P| = 0.20\text{ bp}$). In Increment 4, floor bins $\lfloor(y-o)/10.3\rfloor$ alternate `10` (`70%`) and `11` (`30%`) integer bases, creating `+0.00212 nats` of spurious KL if $q_0(b)$ is not summed on the identical discrete lattice and up to `0.00077 nats` of rotational-to-coarse Vernier leakage even when it is.

---

## 1. Increment 1 — Coordinate Contract, RC Symmetry & Origin/Chunk Invariance

### 1.1 Proof of the Exact RC-Even Dyad Score Condition ($\phi_0 \in \{0, \pi\}$)

Let a candidate nucleosome center sit at integer base coordinate $d \in \mathbb{Z}$, spanning the symmetric `147 bp` half-open genomic interval $[d - 73, d + 74)$ with signed base-center offsets $b_k = k - 73 \in \{-73, \dots, +73\}$ ($k = 0, \dots, 146$) and $W = 146$ dinucleotide step midpoints

$$
t_s = s - 72.5 \in \{-72.5, -71.5, \dots, +72.5\}, \qquad s = 0, \dots, 145,
$$

matching `pos_lab.masking_gls.base_coordinates(73, is_half=False)` and `step_coordinates(73, is_half=False)`.

1. **Step transformation under reverse complementation:** For a `147 bp` sequence $X = (x_0, \dots, x_{146})$ and its reverse complement $X^{\mathrm{RC}}$ where $x^{\mathrm{RC}}_k = \overline{x}_{146-k}$, dinucleotide step $s$ of $X^{\mathrm{RC}}$ is $(x^{\mathrm{RC}}_s, x^{\mathrm{RC}}_{s+1}) = (\overline{x}_{146-s}, \overline{x}_{145-s})$, which is the reverse-complement dinucleotide of step $145 - s$ at coordinate $t_{145-s} = -t_s$:
   $$
   \mathrm{dinuc}(X^{\mathrm{RC}})(t_s) = \mathrm{RC}\bigl(\mathrm{dinuc}(X)(-t_s)\bigr).
   $$
2. **Projector reflection conjugacy:** Let `PrefixSumMultiHoleGLS` regress on the 5-column design $\Phi(t) = [1,\, u(t),\, u(t)^2,\, \cos(\omega t),\, \sin(\omega t)]$ with symmetric taper weights $w(-t) = w(t) > 0$, where $u(-t) = -u(t)$ and $\omega = 2\pi / 10.3$. On gap-free support (or any symmetric mask $H = -H$), columns $\{1, u^2, \cos(\omega t)\}$ are strictly even in $t$ while $\{u, \sin(\omega t)\}$ are strictly odd, so the weighted Gram matrix block-diagonalizes between even and odd subspaces. Consequently, the linear GLS functional $z_d = \hat\beta_{\cos} - i\hat\beta_{\sin} = \sum_t P(t) y(t)$ with $P(t) = p_{\cos}(t) - i p_{\sin}(t)$ satisfies $p_{\cos}(-t) = +p_{\cos}(t)$ and $p_{\sin}(-t) = -p_{\sin}(t)$, i.e.:
   $$
   P(-t) = \overline{P(t)}.
   $$
3. **Conjugation of $z_d$ and Necessary/Sufficient Condition for Reflection Invariance:** Let $w \in \mathbb{C}^{16}$ define the step signal $y_w(t) = \overline{w}_{\mathrm{dinuc}(t)}$ (`encode_dinuc_signal(..., conjugate_weights=True)`). Whenever $w$ satisfies **RC conjugacy** $w = R\overline{w}$ (meaning $w_{\mathrm{RC}(a)} = \overline{w_a}$, which reduces to $w_{\mathrm{RC}(a)} = w_a$ for real channels; satisfied identically by all three `pos_lab` real channels `WW-SS`, `TA-AT`, and `YR-RY` since `TA` and `AT`, `CG` and `GC` are self-RC while `AA`$\leftrightarrow$`TT`, `CC`$\leftrightarrow$`GG`, `CA`$\leftrightarrow$`TG`, `AC`$\leftrightarrow$`GT` share equal weights), we have $y_w(X^{\mathrm{RC}})(t) = \overline{y_w(X)(-t)}$, and therefore:
   $$
   z_d(X^{\mathrm{RC}}) = \sum_t P(t)\, \overline{y_w(X)(-t)} = \sum_t P(-t)\, \overline{y_w(X)(t)} = \sum_t \overline{P(t)}\, \overline{y_w(X)(t)} = \overline{z_d(X)}.
   $$
   Now evaluate the candidate scalar rotational score $r_d(X; \phi_0) := \operatorname{Re}\bigl(e^{-i\phi_0} z_d(X)\bigr) = \cos\phi_0 \operatorname{Re} z_d(X) + \sin\phi_0 \operatorname{Im} z_d(X)$ on $X$ versus $X^{\mathrm{RC}}$:
   $$
   r_d(X^{\mathrm{RC}}; \phi_0) - r_d(X; \phi_0) = \operatorname{Re}\bigl(e^{-i\phi_0}\overline{z_d(X)}\bigr) - \operatorname{Re}\bigl(e^{-i\phi_0} z_d(X)\bigr) = -2\sin\phi_0\, \operatorname{Im} z_d(X).
   $$
   Because $\operatorname{Im} z_d(X)$ is non-zero on generic non-palindromic DNA, $r_d(X^{\mathrm{RC}}; \phi_0) = r_d(X; \phi_0)$ holds for all sequences **if and only if $\sin\phi_0 = 0 \iff \phi_0 \in \{0, \pi\} \pmod{2\pi}$**, reducing $r_d$ strictly to $+\operatorname{Re}(z_d)$ ($\phi_0 = 0$) or $-\operatorname{Re}(z_d)$ ($\phi_0 = \pi$).

> **Why this matters physically:** An unoriented nucleosome dyad has two-fold ($C_2$) rotational symmetry around the dyad axis; which of the two DNA strands is printed in the reference FASTA is an arbitrary human coordinate convention. Allowing $\sin\phi_0 \neq 0$ (or fitting unconstrained $\beta_{\cos} \operatorname{Re} z_d + \beta_{\sin} \operatorname{Im} z_d$ on canonical genomic strand coordinates!) assigns different physical scores to the same DNA duplex depending on chromosome orientation (`01_METHOD.md` §2: *"Do not let a free sine term on a canonical chromosome strand invent polarity"*).

### 1.2 Physical Dyad Phase Calibration ($\phi_0 = \pi$), A2 Templates & Asymmetric Holes

| Symmetry Test (Synthetic `147 bp` Verification, `python3 -O`) | Condition Tested | Numerical Result | Architectural Requirement |
|---|---|---|---|
| Real `pos_lab` channels (`WW-SS`, `TA-AT`, `YR-RY`) | $|z_d(X^{\mathrm{RC}}) - \overline{z_d(X)}|$ | `1.39e-17`, `6.94e-18`, `1.43e-17` | Exact RC conjugacy holds to IEEE-754 machine epsilon |
| Scalar score $r_d(X; \phi_0)$ at $\phi_0 = 0$ and $\phi_0 = \pi$ | $|r_d(X^{\mathrm{RC}}) - r_d(X)|$ | `0.00e+00` and `2.78e-17` | **Only valid canonical-strand dyad gauges** |
| Scalar score $r_d(X; \phi_0)$ at $\phi_0 = 0.35\text{ rad}$ (`1 bp` shift) and $\pi/2$ | $|r_d(X^{\mathrm{RC}}) - r_d(X)|$ | `6.47e-02` and `1.89e-01` (`r(X^RC) = -r(X)`) | **Forbidden:** invents strand polarity on unoriented DNA |
| A2 16-dinuc complex template $w_{\mathrm{sym}}$ (`apply_rc_gauge_fix`) | $w = R\overline{w}$, $|z_d(X^{\mathrm{RC}}) - \overline{z_d(X)}|$ | `3.93e-17` (`rc_max_err = 0.0`) | Valid iff `symmetrize_rc_weights` / `apply_rc_gauge_fix` applied |
| Raw / phase-rotated complex A2 template ($e^{0.4i} w_{\mathrm{sym}}$) | $w \neq R\overline{w}$, $|z_d(X^{\mathrm{RC}}) - \overline{z_d(X)}|$ | `1.09e-01` (`1.44e-01` raw random) | **Forbidden:** must hard-reject `rc_conjugacy_error(w) > 1e-12` |
| Asymmetric hole reflected with contig ($[+15, +55) \mapsto [-54, -14)$) | $|z_{-H}(X^{\mathrm{RC}}) - \overline{z_H(X)}|$ | `3.93e-17` | Genomic validity masks (`N`, repeats, `umap`) preserve strand invariance |
| Unreflected canonical-strand asymmetric hole ($[+15, +55)$ fixed) | $|z_H(X^{\mathrm{RC}}) - \overline{z_H(X)}|$ | `8.06e-02` | **Forbidden** for unoriented dyads; strand-orient any feature mask |

- **Physical dyads satisfy $\phi_0 = \pi$ identically once centered:** At the physical dyad (`SHL 0`), the minor groove faces outward (`SS`/GC preferred at $t = 0$; `WW`/AT preferred at $t \approx \pm 5.15\text{ bp}$ where the minor groove faces the histone octamer), giving $\hat y_{\mathrm{WW-SS}}(t) \propto \cos(\omega t + \pi) = -\cos(\omega t)$. In Pass 6 `Steer 19`, raw deposited `GSE296340` HeLa H4S47C dyads gave $+144.9^\circ$ solely because of a `1-based` export offset ($360^\circ / 10.3 = 34.95^\circ/\text{bp}$); applying the `-1 bp` shift moved `GSE296340` to **`179.96°` ($\pi$)**, matching mouse H4S47C `GSE82127` (`-179.9°`), yeast H4S47C `GSE36063` (`-179.1°`), human MNase `GSE36979` (`+179.7°`), and all three Pass 48 non-coding chemical anchor subsets (`spom` `2.81 rad`, `scer` `-3.06 rad`, `hg38` `-3.09 rad`). Any empirical departure of an unoriented dyad map from $\pi$ (such as *S. pombe*'s `2.23 rad` prior to `+1/-1` primary-cut centering in Pass 48) diagnoses a **sub-base or integer assay coordinate offset $\delta_a$ belonging in $K_a(y \mid d)$**, not a non-$\pi$ sequence field parameter.
- **A2 multi-channel template boundary:** In Pass 44/45 (`Steer 234`), `calibrate_template_from_fasta` found `NO_IMPROVEMENT_OVER_WW_SS` across *S. pombe*, *S. cerevisiae*, and human `DEV` ($\alpha_{\mathrm{EB}} \in [0.000, 0.044]$; raw CCA vs `WW-SS` $z \in [-1.29, +0.80]$). Increment 1 should freeze canonical `WW-SS` with $\phi_0 = \pi$ ($r_d = -\operatorname{Re} z_d$) as primary, and enforce `rc_conjugacy_error(w) <= 1e-12` at runtime whenever an event-blind A2 `w_eb` comparator is loaded.
- **Asymmetric holes:** Co-reflected genomic validity masks (`N` runs, `umap k50 < 1`, RepeatMasker/TRF) preserve $z_{-H}(X^{\mathrm{RC}}) = \overline{z_H(X)}$ (`3.93e-17`) because $P_{-H}(t) = \overline{P_H(-t)}$. However, asymmetric holes couple `[1, u, u^2]` to `[cos, sin]`, shifting the effective support centroid and inflating estimator noise variance `v_gain` and `cond_g2`. Increment 1 must carry `(re_z, im_z, v_gain, valid_frac, cond_g2)` forward, enforce `pos_lab`'s frozen thresholds (`min_steps=15`, `min_valid_frac=0.35`, `max_cond_g2=10.0`), and **never** unit-normalize noisy low-amplitude $z_d$.

### 1.3 Integer-Center (`147 bp`, `is_half=False`) vs Half-Base (`148 bp`, `is_half=True`) Caching

Under the 0-based half-open contract (`centre([a, b)) = (a + b - 1)/2`), odd-length fragments ($b - a = 147$) have integer centers $d \in \mathbb{Z}$, whereas even-length PE-MNase fragments ($b - a = 2k$, ~50% of fragments) and inter-base cleavage bonds have half-integer centers $y \in \mathbb{Z} + \tfrac{1}{2}$.

- **The `0.5 bp` (`17.48°`) rounding trap:** Flooring or ceiling $y = m + \tfrac{1}{2}$ to an integer shifts the observation by $\pm 0.5\text{ bp}$, creating a systematic phase bias of $\Delta\phi = \pm \pi / 10.3 = \pm 0.30501\text{ rad} = \mathbf{\pm 17.4757^\circ}$ (verified numerically: `-17.61°` sample mean vs direct `148 bp` `is_half=True` GLS).
- **Two exact zero-bias rules when Increment 1 caches one complex coefficient $z_d \in \mathbb{C}$ per integer center $d \in \mathbb{Z}$:**
  1. **Assay observation kernel $K_a(y \mid d)$ on the half-integer observation lattice $Y \subset \tfrac{1}{2}\mathbb{Z}$:** Store reported fragment/cleavage positions $y$ on their exact half-integer coordinates (e.g., integer `two_y = a + b - 1`) and evaluate $K_a(y \mid d)$ at the exact half-integer displacement $y - d - \delta_a$. For any symmetric kernel $\kappa(\Delta) = \kappa(-\Delta)$ (including the $\sigma \to 0^+$ limit $\tfrac{1}{2}\delta_{d, m} + \tfrac{1}{2}\delta_{d, m+1}$ for $y = m + \tfrac{1}{2}$), $y = m + \tfrac{1}{2}$ weights $d = m$ and $d = m+1$ symmetrically with **`0.0000°` phase bias** and only the exact two-point cosine factor $\cos(\omega / 2) = \cos(\pi / 10.3) = 0.95384$ (`-4.62%` amplitude).
  2. **Exact phase-propagated half-base dyad reconstruction (if half-integer latent centers $d + \tfrac{1}{2}$ are queried):** Propagating the cached complex coefficients at $d$ and $d+1$ by $\pm 0.5\text{ bp}$ to their shared bond midpoint $d + \tfrac{1}{2}$,
     $$
     z_{d+1/2}^{\mathrm{interp}} := \frac{1}{2}\Bigl(z_d e^{+i\omega/2} + z_{d+1} e^{-i\omega/2}\Bigr),
     $$
     is **strictly RC-conjugate** under reflection across bond $d + \tfrac{1}{2}$ (since reflection swaps $d \leftrightarrow d+1$ and conjugates each: $|z_{d+1/2}^{\mathrm{interp}}(X^{\mathrm{RC}}) - \overline{z_{d+1/2}^{\mathrm{interp}}(X)}| = \mathbf{5.55 \times 10^{-17}}$). Across synthetic `500 bp` DNA scans, $-\operatorname{Re} z_{d+1/2}^{\mathrm{interp}}$ correlates with the direct `148 bp` (`is_half=True`) GLS projection at **`r = 0.999991`**, with **`-0.0056°` (`~0°`) phase difference** and **`1.0032` RMS amplitude ratio** (eliminating even the `4.62%` scalar-averaging attenuation because $\operatorname{Im} z_d - \operatorname{Im} z_{d+1}$ restores the quadrature curvature!). **Mandatory schema consequence:** Increment 1 must cache complex `z_d` (`re_z`, `im_z`), never scalar `r_d` alone.

### 1.4 Origin/Chunk Invariance & Exact Reuse Boundaries with Frozen `pos_lab`

- **Origin invariance:** Shifting crop origin $c \mapsto c'$ on fixed weighted support rotates the regression basis $[\cos\omega(t-c), \sin\omega(t-c)]$ by orthogonal angle $\omega(c'-c)$, yielding $z_{c'} = z_c e^{i\omega(c'-c)}$ and leaving propagated predictions $z_{c'} e^{i\omega(j-c')} \equiv z_c e^{i\omega(j-c)}$ invariant to `< 1e-15`.
- **Hybrid `O(N log B)` FFT + `O(15H)` `PrefixSumMultiHoleGLS` parity & chunk invariance:**
  - On gap-free `147 bp` windows (`cs_invalid[d+74] - cs_invalid[d-73] == 0`), `PrefixSumMultiHoleGLS.build_projectors([])` produces a fixed 146-tap complex FIR filter $P_0 \in \mathbb{C}^{F \times 146}$. Evaluating all gap-free centers via `scipy.signal.oaconvolve(sig_step, P0[f, ::-1], mode="valid")` in `float64` while routing only mask-touching centers (`dirty_idx`) in hole-grouped batches through `PrefixSumMultiHoleGLS.solve_batch` achieves **`max |z_hybrid - z_pos_lab| = 2.618e-16` (`<< 1e-12`)** at **`24.2 Mb/s` per thread** for core $f_0$ (`3.2 Mb/s` per thread across all 9 `f0 + KM-8` frequencies).
  - Retaining a sequence halo of $H_{\mathrm{seq}} = \max(73, \mathrm{hw}_{\mathrm{nuis}})\text{ bp}$ across computational chunk boundaries produces **`max |z_chunked - z_monolithic| = 3.511e-16`** concatenation parity.
- **Read-only `pos_lab` reuse contract (zero edits to `pos_lab/`):**
  - *Import directly:* `PrefixSumMultiHoleGLS`, `encode_sequence`, `encode_dinuc_signal`, `mask_to_hole_runs`, `holes_to_step_mask`, `WW_SS_LUT`, `F0_TARGET` (`pos_lab.masking_gls`); `get_sideband_freqs`, `solve_km_sideband_weights`, `compute_km_incoh_contrast`, `compute_coding_sentinel`, `legacy_delta_p_incoh` (`pos_lab.incoh_power`); `SEALED_CHROMS_BY_ASSEMBLY`, `apply_rc_gauge_fix`, `rc_conjugacy_error` (`pos_lab.self_calibrate`); `disk_tost_equivalence`, `tost_equivalence_1df`, `fieller_phase_ci`, `StratifiedTwinMatcher`, `fit_overdispersed_null_and_scan_91freq` (`pos_lab.inference_bounds`).
  - *Guard hardening (`Steer 239`):* Because `pos_lab.self_calibrate.SEALED_CHROMS_BY_ASSEMBLY` matches registered UCSC names + bare aliases only (so RefSeq accessions like `NC_000002.12` or random contigs `chr2_KI270715v1_random` are not auto-blocked unless listed), Increment 1's `SplitGuard` must require **both** (a) explicit rejection against `SEALED_CHROMS_BY_ASSEMBLY` / `SPLIT_PROTOCOL.md` **and** (b) an explicit positive `allowed_chroms` manifest verified first in every FASTA/BED/map parser loop.

---

## 2. Increment 2 — Forward Assay Kernel $q_a(y)$, Optimization & Pre-Fit $D_{\mathrm{KL}}$ Ceiling

### 2.1 Closing Pass 48 `Steer 245`: Probability Convolution vs Logit Blurring

In Pass 48 (`Steer 245`), `Exp T-TSS` applied a Gaussian blur matrix $K$ to the **logit features** (`_apply_logit_psf`), and did so *only* during zero-shot evaluation (`fit_beta=False`). That created two compounding errors:
1. **Fit/score model mismatch:** Scoring a sharp-fitted parameter vector $\hat\theta$ through a blurred-logit evaluation path changed the objective function between training and evaluation, causing HeLa (`+0.0278 nats` fit $\to$ `-0.0009 nats` zero-shot) and *S. cerevisiae* (`+0.0099` $\to$ `-0.0032`) to fail on their own training data.
2. **Jensen violation even if applied symmetrically:** Blurring logits inside the softmax ($\exp(\sum_d K(y \mid d) s_\theta(d))$) models a histone octamer reading spatially blurred DNA, whereas physical cleavage/fragment-length jitter blurs **the reported coordinate $y$ of an already assembled nucleosome at $d$**:

$$
q_a(y; \theta) = \frac{\tilde q_a(y; \theta)}{Z_a(\theta)}, \qquad
\tilde q_a(y; \theta) := \sum_{d \in D_{\mathrm{ext}}} K_a(y \mid d)\, e_a(d) \exp s_\theta(d), \qquad
Z_a(\theta) := \sum_{v \in Y} \tilde q_a(v; \theta).
$$

**Mandatory architectural rule:** `ModelFit` and `ModelScorer` must call **one shared `forward_tile_log_probs(theta, tile_batch, kernel)` function**, verified by a mandatory serialization round-trip test requiring `max |log_q_reloaded - log_q_fitted| < 1e-13` across nonzero blur, masked holes, and tile boundaries.

### 2.2 Non-Convexity Proof & Log-Space Stable Gradient / Louis Hessian / PSD Fisher Scoring

Let $s_\theta(d) = x_d^\top \theta$ on the halo-padded candidate domain $D_{\mathrm{ext}} = [a - H_{\mathrm{psf}}, b + H_{\mathrm{psf}})$, $w_\theta(d) = e_a(d)\exp(x_d^\top \theta)$, $\bar K_a(d) := \sum_{v \in Y} K_a(v \mid d) \in (0, 1]$ be the in-tile retention probability of a dyad at $d$, and $N = \sum_{y \in Y} n_y$ be the tile read count. The negative conditional multinomial log-likelihood is:

$$
\mathcal{L}(\theta) = -\sum_{y \in Y} n_y \log q_a(y; \theta)
= \underbrace{N \log\!\left(\sum_{d \in D_{\mathrm{ext}}} \bar K_a(d) e_a(d) e^{x_d^\top \theta}\right)}_{\text{convex log-sum-exp}}
\;-\; \underbrace{\sum_{y \in Y} n_y \log\!\left(\sum_{d \in D_{\mathrm{ext}}} K_a(y \mid d) e_a(d) e^{x_d^\top \theta}\right)}_{\text{convex log-sum-exp when } K_a \neq I}.
$$

- **Loss of global convexity when $K_a \neq I$:** When $K_a = I$, the second term reduces to $-\sum_y n_y (\log e_a(y) + x_y^\top \theta)$, which is affine in $\theta$, so $\mathcal{L}(\theta)$ is globally convex. Whenever $K_a \neq I$ ($\sigma > 0$), $\mathcal{L}(\theta)$ is a **difference of convex (DC) functions** (an incomplete-data mixture log-likelihood marginalizing latent dyad position $d$).
- **Exact log-space stable responsibilities, gradient, and Louis's observed Hessian:** Subtracting $m = \max_{d \in D_{\mathrm{ext}}}(x_d^\top \theta + \log e_a(d))$ so $\hat w_\theta(d) = \exp(x_d^\top \theta + \log e_a(d) - m) \in (0, 1]$ prevents overflow/underflow at all logit scales. Define the tile-marginal latent distribution $\pi_\theta(d)$ and per-observation posterior responsibility $\gamma_\theta(d \mid y)$:

$$
\pi_\theta(d) := \frac{\bar K_a(d)\, \hat w_\theta(d)}{\sum_{u \in D_{\mathrm{ext}}} \bar K_a(u)\, \hat w_\theta(u)},
\qquad
\gamma_\theta(d \mid y) := \frac{K_a(y \mid d)\, \hat w_\theta(d)}{\sum_{u \in D_{\mathrm{ext}}} K_a(y \mid u)\, \hat w_\theta(u)}.
$$

Let $\bar x_\pi := \mathbb{E}_{\pi_\theta}[x_d]$ and $\bar x(y) := \mathbb{E}_{\gamma_\theta(\cdot \mid y)}[x_d]$. Differentiation yields the exact E/M gradient and **Louis's missing-information Hessian**:

$$
\nabla_\theta \mathcal{L}(\theta) = N\bar x_\pi - \sum_{y \in Y} n_y \bar x(y),
\qquad
\nabla^2_\theta \mathcal{L}(\theta) = N \operatorname{Cov}_{\pi_\theta}(x_d) - \sum_{y \in Y} n_y \operatorname{Cov}_{\gamma_\theta(\cdot \mid y)}(x_d).
$$

- **Synthetic verification & PSD Fisher-scoring guarantee:** Verified against central finite differences on a `512 bp` tile ($\sigma = 3.0\text{ bp}$, `20 bp` halo), the analytical gradient and Louis Hessian match to `9.81e-08` and `4.85e-08`. Under bimodal/misspecified counts (`n_100 = 50, n_105 = 50, n_300 = 40`), $\nabla^2_\theta \mathcal{L}(\theta)$ exhibits eigenvalues **`[-2.455, +5.222, +57.850]`**, proving strict non-convexity when posterior responsibilities split across competing half-turns. However, under the joint law $P_\theta(d, y) = q_a(y; \theta)\gamma_\theta(d \mid y)$ (since $\pi_\theta(d) = \sum_{v \in Y} q_a(v; \theta)\gamma_\theta(d \mid v)$), the **Law of Total Covariance** gives the expected Fisher information matrix:

$$
\mathcal{I}(\theta) = \mathbb{E}_{n \sim \mathrm{Mult}(N, q_a)}\!\bigl[\nabla^2_\theta \mathcal{L}(\theta)\bigr]
= N \sum_{y \in Y} q_a(y; \theta)\bigl(\bar x(y) - \bar x_\pi\bigr)\bigl(\bar x(y) - \bar x_\pi\bigr)^\top \succeq 0,
$$

matching $\nabla^2_\theta \mathcal{L}(\theta)\big|_{n = N q_a}$ to **`8.53e-14`** with strictly positive eigenvalues **`[+0.389, +5.225, +58.647]`** on the exact same adversarial state!
- **Recommended optimizer:** (1) Fit `Model B` first (slow smooth features vary on scales $\gg \sigma$, where $\operatorname{Cov}_{\gamma(\cdot\mid y)}(x_B) \approx 0$ and the objective is quasi-convex); (2) initialize `Model R` / `Model T` at $\theta_B$ with a 3-point grid check $\beta_R \in \{-0.25, 0.0, +0.25\}$; (3) take 3–5 damped **Fisher-scoring** steps $(\mathcal{I}(\theta) + \lambda I)^{-1} \nabla \mathcal{L}(\theta)$ (guaranteed descent direction, immune to negative Hessian curvature), followed by `L-BFGS-B` line-search polishing to $\|\nabla \mathcal{L}\|_\infty < 10^{-7}$.

### 2.3 Three Hidden Identifiability & Boundary Traps in Increment 2

1. **Jacobi–Anger Coarse Rectification Inside `Model R` (Explaining Pass 48 *Arabidopsis* `g_turn`):**  
   Write the `147 bp` sequence register feature as $r_d = |z_d|\cos(\omega d + \psi_d)$, where $|z_d|$ fluctuates slowly across `~147 bp` windows. By the **Jacobi–Anger identity**:
   $$
   \exp\bigl(\beta_R |z_d|\cos(\omega d + \psi_d)\bigr)
   = I_0\bigl(\beta_R |z_d|\bigr) + 2\sum_{m=1}^{\infty} I_m\bigl(\beta_R |z_d|\bigr)\cos\bigl(m(\omega d + \psi_d)\bigr).
   $$
   Even when `Model R` adds *only* the zero-mean signed feature $\beta_R r_d$ to $s_B(d)$, exponentiation automatically multiplies the latent prior by the **phase-blind coarse amplitude envelope $I_0(\beta_R |z_d|) = \exp\bigl(\tfrac{1}{4}\beta_R^2 |z_d|^2 + O(\beta_R^4)\bigr)$**! When Gaussian assay blur $\sigma \in [3.5, 5.0]\text{ bp}$ wipes out the `10.3 bp` first harmonic $I_1$ by $\exp(-\omega^2\sigma^2/2)$, the slow `147 bp` envelope $I_0(\beta_R |z_d|)$ passes through $K_a$ unattenuated. In our 400-tile synthetic check (`§2.4` Table 2B), **at $\alpha = 0.25, \sigma = 3.5\text{ bp}$, `51.7%` of `Model R`'s KL gain over `Model B` comes from $\log I_0(\beta_R |z_d|)$, rising to `99.0%` at $\sigma = 5.0\text{ bp}$ (`99.5%` at $\alpha = 0.35$)**!
   - *Fix:* Define the **pure-register parameterization** $s_R^{\mathrm{pure}}(d) = s_B(d) + \beta_R r_d - \log I_0(\beta_R |z_d|)$ (whose local turn-averaged multiplicative tilt is identically $1$), OR require `Model R` to achieve a strictly positive OOF $\Delta\text{LL}$ above the rectified-envelope baseline $s_{B+I_0}(d) = s_B(d) + \gamma |z_d|^2$ before claiming rotational phase prediction.
2. **Non-Identifiability of Sequence-Dependent Cleavage Bias ($e_a(d)$ vs $s_\theta(d)$):**  
   In factorized form $K_a(y \mid d) e_a(d) \exp s_\theta(d) = K_a(y \mid d) \exp(s_\theta(d) + \log e_a(d))$, any sequence-dependent log-detectability $\log e_a(d)$ lying in the column span of $(X_B, r_d, X_T)$ is **mathematically non-identifiable from $\theta$** on chromatin counts alone. Specifically, MNase `AT|TA` cleavage preference at fragment ends $d \pm L_{\mathrm{frag}}/2$ projects onto the dyad `WW-SS` cosine with transfer multiplier $2\cos(\omega L_{\mathrm{frag}}/2)$: at $L_{\mathrm{frag}} = 147\text{ bp}$ ($73.5\text{ bp}$ half-length), $2\cos(2\pi \cdot 73.5 / 10.3) = +1.314$; at $L_{\mathrm{frag}} = 144\text{ bp}$ ($72.0\text{ bp}$), $2\cos(2\pi \cdot 72 / 10.3) = +1.996$ (nearly maximally in-phase with the dyad!). This caused *Arabidopsis* `142–152 bp` naked gDNA to score `+0.00083 nats` ($t = +2.23$) in Pass 48.
   - *Fix:* (i) Where matched naked-DNA digestion exists, fit a joint cut-end response matrix $K_a^{\mathrm{cut}}(y, L \mid d) \propto \psi_{\mathrm{end}}(y - L/2)\psi_{\mathrm{end}}(y + L/2)\kappa(y - d)$ on naked DNA and freeze it as an offset; (ii) on all `147±5 bp` PE-MNase maps, run the mandatory **`±73 bp` (`[±66, ±80] bp`) core-edge hole challenge** in `PrefixSumMultiHoleGLS` (`01_METHOD.md` §4.B.3); (iii) if signal vanishes under the `±73 bp` cut mask or naked-DNA subtraction, label the fit **`assay-specific cleavage preference`**, never nucleosome positioning.
3. **Tile-Edge Halo Padding ($D_{\mathrm{ext}}$ Before Conditioning):**  
   Row-normalizing a $512 \times 512$ PSF matrix restricted to $d \in [a, b)$ artificially reflects mass back into tile edges. At $\sigma = 5.0\text{ bp}$, omitting the halo produces an **`8.457%` maximum relative error** in $q_a(y)$ near tile boundaries (`KL_bias = 0.000031 nats`).
   - *Fix:* Pad every tile $[a, b)$ to $D_{\mathrm{ext}} = [a - H_{\mathrm{psf}}, b + H_{\mathrm{psf}})$ with **$H_{\mathrm{psf}} = \lceil 4\sigma_{\max} \rceil$** (minimum $\lceil 3\sigma_{\max} \rceil$; e.g., `20 bp` for $\sigma_{\max} = 5.0\text{ bp}$), normalize columns $\sum_{y \in \mathbb{Z}} K_a(y \mid d) = 1$ over the unbounded lattice *first*, and then sum $v \in Y = [a, b)$ in $Z_a(\theta)$ so edge losses $\bar K_a(d) < 1$ are modeled prior to conditioning (`01_METHOD.md` §2).

### 2.4 Pre-Fit Reachable $D_{\mathrm{KL}}(q_* \| q_B)$ Ceiling Tables (Closing Pass 48 `Steer 246`)

For a `512 bp` tile ($H_{\mathrm{psf}} = 25\text{ bp}$ halo) with true rotational modulation scale $\alpha := \beta_R \cdot \mathrm{SD}(r_d) \in \{0.05, 0.10, 0.15, 0.25, 0.35\}$ and Gaussian assay blur $\sigma \in \{0.00, 0.75, 1.50, 2.50, 3.50, 5.00\}\text{ bp}$, a Gaussian error of SD $\sigma$ attenuates the first harmonic at $\omega = 2\pi/10.3 = 0.61002\text{ rad/bp}$ by $A_{\mathrm{DW}}(\sigma) = \exp(-\tfrac{1}{2}\omega^2\sigma^2)$, so the **pure rotational KL divergence** scales as the **square** of the Debye–Waller factor:

$$
D_{\mathrm{KL}}^{\mathrm{rot}}(q_* \| q_B) \approx \frac{1}{2}\alpha^2 A_{\mathrm{DW}}(\sigma)^2 = \frac{1}{2}\bigl(\beta_R \cdot \mathrm{SD}(r_d)\bigr)^2 \exp(-\omega^2 \sigma^2),
\qquad \omega^2 = 0.37212\text{ bp}^{-2}.
$$

#### Table 2A — Exact Pure Rotational Reachable Ceiling $D_{\mathrm{KL}}(q_* \| q_B)$ on a `512 bp` Tile (`nats/dyad` and `[bits/dyad]`)

| $\alpha = \beta_R \mathrm{SD}(r_d)$ | $\sigma = 0.00\text{ bp}$ (Unblurred latent) | $\sigma = 0.75\text{ bp}$ (Sharp H4S47C, `spom`) | $\sigma = 1.50\text{ bp}$ (H3Q85C / H4S47C) | $\sigma = 2.50\text{ bp}$ (Sub-nuc / tight Benzonase) | $\sigma = 3.50\text{ bp}$ (Sharp `147±5` PE-MNase) | $\sigma = 5.00\text{ bp}$ (Standard PE-MNase / Micro-C) |
|---:|---:|---:|---:|---:|---:|---:|
| *Debye–Waller $A_{\mathrm{DW}}^2 = e^{-\omega^2\sigma^2}$* | *`1.0000` (`1.0×`)* | *`0.8112` (`1.23×` loss)* | *`0.4329` (`2.31×` loss)* | *`0.0977` (`10.2×` loss)* | *`0.01048` (`95.4×` loss)* | *`0.000091` (`10,972×` loss)* |
| **`0.05`** (OR `~1.05`/SD) | `0.001252` `[0.001807]` | `0.001016` `[0.001466]` | `0.000542` `[0.000782]` | `0.000122` `[0.000176]` | `0.000013` `[0.000019]` | `< 0.000001` `[< 0.000001]` |
| **`0.10`** (OR `~1.11`/SD) | `0.004996` `[0.007208]` | `0.004052` `[0.005846]` | `0.002161` `[0.003118]` | `0.000488` `[0.000703]` | `0.000052` `[0.000075]` | `< 0.000001` `[0.000001]` |
| **`0.15`** (`spom`/`scer` scale) | `0.011190` `[0.016144]` | **`0.009075`** `[0.013092]` | **`0.004838`** `[0.006980]` | `0.001091` `[0.001573]` | **`0.000117`** `[0.000169]` | `0.000001` `[0.000001]` |
| **`0.25`** (`hg38` HeLa scale) | `0.030635` `[0.044197]` | **`0.024823`** `[0.035812]` | **`0.013216`** `[0.019067]` | `0.002973` `[0.004290]` | **`0.000318`** `[0.000459]` | `0.000003` `[0.000004]` |
| **`0.35`** (Strong upper bound) | `0.058763` `[0.084776]` | `0.047559` `[0.068613]` | `0.025272` `[0.036460]` | `0.005669` `[0.008179]` | `0.000606` `[0.000875]` | `0.000005` `[0.000008]` |

#### Table 2B — Realistic `147 bp` Hann `WW-SS` Field on Smooth Baseline ($\mathrm{SD}(s_B) = 0.5$, 400 Tiles): Total $D_{\mathrm{KL}}(q_R \| q_B)$ vs True Fine-Rotational Share $D_{\mathrm{KL}}(q_R \| q_{B+\log I_0})$

| $\alpha = \beta_R \mathrm{SD}(r_d)$ | $\sigma = 0.00\text{ bp}$ Total (Rot %) | $\sigma = 0.75\text{ bp}$ Total (Rot %) | $\sigma = 1.50\text{ bp}$ Total (Rot %) | $\sigma = 2.50\text{ bp}$ Total (Rot %) | $\sigma = 3.50\text{ bp}$ Total (Rot %) | $\sigma = 5.00\text{ bp}$ Total (Rot %) |
|---:|---:|---:|---:|---:|---:|---:|
| **`0.05`** | `0.001236` (`99.9%`) | `0.001003` (`99.9%`) | `0.000536` (`99.9%`) | `0.000123` (`99.5%`) | `0.000014` (`95.9%`) | `0.000001` (`20.8%`) |
| **`0.10`** | `0.004940` (`99.8%`) | `0.004007` (`99.8%`) | `0.002145` (`99.5%`) | `0.000499` (`98.1%`) | `0.000065` (`85.4%`) | `0.000010` (`6.2%`) |
| **`0.15`** | `0.011096` (`99.6%`) | `0.009003` (`99.5%`) | `0.004828` (`99.0%`) | `0.001143` (`95.8%`) | `0.000172` (`72.2%`) | `0.000049` (`2.8%`) |
| **`0.25`** | `0.030667` (`98.8%`) | `0.024890` (`98.5%`) | `0.013426` (`97.3%`) | `0.003349` (`89.1%`) | `0.000705` (**`48.3%`**) | `0.000366` (**`1.0%`**) |
| **`0.35`** | `0.059662` (`97.7%`) | `0.048445` (`97.2%`) | `0.026356` (`94.8%`) | `0.007054` (`80.7%`) | `0.002016` (**`32.3%`**) | `0.001360` (**`0.5%`**) |

- **Direct reconciliation with Pass 48 (`Steer 246`):**
  1. *Chemical maps ($\sigma \approx 0.75\text{–}1.2\text{ bp}$):* Pass 48 observed `+0.0103 nats` (*S. pombe* H4S48C, $\sigma_{\mathrm{meas}} = 0.82\text{ bp}$), `+0.0099 nats` (*S. cerevisiae* H3Q85C), and `+0.0278 nats` (Human HeLa H4S47C). Table 2A places *S. pombe* / *S. cerevisiae* at $\alpha \approx 0.15\text{–}0.17$ and Human HeLa at $\alpha \approx 0.26\text{–}0.27$, with `>98%` genuine fine-rotational share. On chemical maps, a practical margin of **`+0.003 to +0.005 nats/dyad`** (`~30%–50%` of the yeast ceiling, `~15%–20%` of the human ceiling) is physically reachable and well-powered.
  2. *PE-MNase & Micro-C maps ($\sigma \approx 3.5\text{–}5.0\text{ bp}$):* At $\alpha = 0.15\text{–}0.25$, pure rotational reachability collapses `95×` at $\sigma = 3.5\text{ bp}$ to **`0.00012–0.00032 nats`** (and `11,000×` at $\sigma = 5.0\text{ bp}$ to **`0.000001–0.000003 nats`**), matching Pass 48's observed MNase gains (`+0.00016` to `+0.00094 nats`) and Opus's `Steer 246` best-case model ceilings (`0.00015–0.00039 nats`). Registering a `+0.005` or `+0.003 nats` floor on PE-MNase guarantees failure (`10×–3,000×` above physical reachability!).
  3. **Binding pre-fit feasibility rule for Increment 2:** Before fitting any target assay $a$, estimate $\hat\sigma_a$ from blinded replicate/sub-band phasor attenuation, compute $D_{\mathrm{KL}}^{\mathrm{rot}}(q_* \| q_B)$ on `DEV` support using $\alpha_{\mathrm{ref}} = 0.15$ (conservative yeast chemical benchmark), and enforce:
     - **Rotational forecast (`Model R`) eligibility:** $\hat\sigma_a \le 2.0\text{ bp}$ (`D_KL^rot >= 0.0020 nats` at $\alpha = 0.15$), with predeclared practical floor set to $\le 0.35\, D_{\mathrm{KL}}^{\mathrm{rot}}(\alpha_{\mathrm{ref}}, \hat\sigma_a)$ (e.g., `+0.003 nats` for chemical $\sigma \le 1.0\text{ bp}$; `+0.001 nats` for $\sigma \approx 1.5\text{–}2.0\text{ bp}$).
     - **Hard refusal for rotational claims:** Any map with $\hat\sigma_a \ge 3.0\text{ bp}$ (standard MNase / single-end maps) is **ineligible as a primary rotational validation assay** (`01_METHOD.md` §4.B.3) and may only enter Increment 4 coarse-envelope tests if $D_{\mathrm{KL}}^{\mathrm{coarse}}(q_{T*} \| q_B) \ge 2 \cdot \mathrm{MDE}_{80\%}$.

---

## 3. Increments 3–5 — Circular Queries $R_1(j)$, Disjoint-Tract Transport & Turn Attribution Limits

### 3.1 Circular Moment Queries $R_1(j)$ (`Increment 3`)

For query coordinate $j$, strand $s \in \{+1, -1\}$, and predeclared candidate interval $D_j$:

$$
R_1(j) = \sum_{d \in D_j} p_\theta(d \mid X, D_j)\, e^{i\omega s(j - d)},
\qquad
R_2(j) = \sum_{d \in D_j} p_\theta(d \mid X, D_j)\, e^{2i\omega s(j - d)}.
$$

Three statistical safeguards are mandatory in Increment 3:
1. **Support-induced moment subtraction ($R_1 - R_{1,B}$ and $R_{1,\mathrm{unif}}$):** Unless $|D_j|$ is an exact multiple of $10.3\text{ bp}$ (impossible for integer lengths not divisible by $103\text{ bp}$) and hole-free, even a flat distribution induces $|R_{1,\mathrm{unif}}(j)| = |\sum_{d \in D_j} e^{i\omega s(j-d)}| / |D_j| > 0$ (up to `~0.02` on a `150 bp` window, and `> 0.15` near asymmetric validity holes). Every directional query must test the two-component difference $\Delta R_1(j) = R_1(j) - R_{1,B}(j)$ on identical valid support $D_j$.
2. **Opposed-register vs diffuse-noise discrimination ($R_2$ & Hotelling Fieller CIs):** Two sharply positioned alternatives separated by half a turn ($\pm 5.15\text{ bp}$) cancel in $R_1(j)$ ($|R_1| \approx 0$) while reinforcing in $R_2(j)$ ($|R_2| \gg |R_{2,B}|$). Conversely, when block-clustered covariance $\hat\Sigma_{\Delta R_1}$ yields Hotelling $T^2 \le \chi^2_{2, 1-\alpha}$ (`pos_lab.inference_bounds.fieller_phase_ci(..., method="hotelling")`), `phase_identifiable` must return `False` with full-circle `[-180°, +180°]` bounds—never collapsing an unidentified angle to `0°`.
3. **Link-function non-commutativity:** For any nonlinear downstream link $g(\cdot)$ (e.g., logistic/exponential site choice), $\sum_{d \in D_j} p_\theta(d \mid X, D_j)\, g\bigl(\cos\omega s(j-d)\bigr) \neq g\bigl(\operatorname{Re} R_1(j)\bigr)$. Increment 3's API must expose both `expected_over_posterior(fn)` (integrating over the latent dyad mixture) and `moment_contrast()` as explicitly distinct estimators.

### 3.2 Disjoint-Tract Sequence Transport (`01_METHOD.md` §3) vs `CP1` `S_cross` (`KILL_REPORT.md`)

In `01_METHOD.md` §3, two disjoint tracts $L$ and $R$ of width $W_{\mathrm{tract}}$ separated by an edge-to-edge gap $g \ge 12\text{ bp}$ are projected and transported to a common global origin $c$, and $\hat Z_R = \alpha_{\mathrm{shrink}} Z_L$ is scored by squared-error reduction over baseline:

$$
\Delta\mathrm{MSE}(\alpha_{\mathrm{shrink}}) = \|Z_R\|^2 - \|Z_R - \alpha_{\mathrm{shrink}} Z_L\|^2 = 2\alpha_{\mathrm{shrink}} \operatorname{Re}\bigl(Z_L \overline{Z_R}\bigr) - \alpha_{\mathrm{shrink}}^2 \|Z_L\|^2.
$$

Because $Z_L \overline{Z_R} = (z_{L,\mathrm{loc}} e^{-i\omega c_L})\overline{(z_{R,\mathrm{loc}} e^{-i\omega c_R})} = z_{L,\mathrm{loc}}\overline{z_{R,\mathrm{loc}}} e^{i\omega(c_R - c_L)}$, the cross-term $\operatorname{Re}(Z_L \overline{Z_R})$ is **algebraically identical to `S_cross(1/10.3) = Re[C_m(1/10.3)]` tested and killed for per-window classification in `weft-phase` `CP1` Claim (B)** ([`KILL_REPORT.md`](../../../KILL_REPORT.md)):

- **What disjoint-tract transport CAN prove (and why it passed `G1.B(i)–(ii)` in `CP1`):** Pooled across thousands of genomic windows, it is an unbiased **ensemble falsification and spatial coherence-horizon diagnostic**. In `CP1`, `S_cross` cleanly detected narrowband `~10.3 bp` phase coherence across a `12 bp` gap above the 12-feature composition cubic `M0` ($\Delta\text{LL} = +0.000183$ on mouse MNase, $+0.000353$ on mouse chemical; `WW-SS` $R_{\mathrm{nb}} = 2.33\text{–}3.84$, $z = 14.8\text{–}29.8$). If transport already fails by center-to-center distance $L_{\mathrm{cc}}$ on a target genome or coding cohort, propagating an interior sequence phase across that distance (e.g., from an exon interior to a concealed splice junction in [`03_SYNONYMOUS_EXON_PILOT.md`](../03_SYNONYMOUS_EXON_PILOT.md)) is falsified before touching any physical map or splice label.
- **What disjoint-tract transport CANNOT prove (and why `G1.B(iii)` was killed in `CP1`):**
  1. *Single-locus dyad classification:* In `CP1`, `M_scross` (`0.51816 AUROC`) lost decisively by **`-0.00881 AUROC` (`[-0.01029, -0.00736]`)** to `M_acf` (`0.52697`) on `GSE82127` mouse MNase because enforcing a central gap discards all short-range `10/20/30 bp` step pairs within each half-window (and Pass 7 showed `M_acf` itself leaned heavily on non-periodic correlation slope). Disjoint-tract transport must **never** be used as a dyad-calling feature in `Model R` or `Model T`.
  2. *Physical nucleosome binding or preferred helical face:* Sequence phase transport proves only that **DNA autocorrelation remains phase-coherent across distance $L_{\mathrm{cc}}$** (which coding triplets, cryptic repeats, or historical mutational imprinting can also generate). It carries zero information about whether histones occupy the locus or whether minor-groove-IN sits at `0` vs `π`.
- **Hard Pitch-Dispersion Horizon ($\Delta P$) Across Gap Schedule $g \in \{12, 25, 50, 100\}\text{ bp}$:**  
  Crucially, for two tracts of width $W_{\mathrm{tract}}$ separated by edge-to-edge gap $g$, the **center-to-center transport distance is $L_{\mathrm{cc}} = g + W_{\mathrm{tract}}$**, not $g$! If true local sequence/helical pitch $P + \Delta P$ departs from frozen $P = 10.3\text{ bp}$ (e.g., canonical nucleosomal `10.2 bp` vs solution B-DNA `10.5 bp`, $|\Delta P| \in [0.15, 0.30]\text{ bp}$), phase extrapolation accumulates $\Delta\psi(L_{\mathrm{cc}}) \approx 2\pi L_{\mathrm{cc}} |\Delta P| / P^2\text{ rad}$, and Gaussian locus-to-locus pitch dispersion $\Delta P \sim \mathcal{N}(0, \sigma_P^2)$ attenuates expected transport by $\mathbb{E}[\cos\Delta\psi] = \exp(-2\pi^2 L_{\mathrm{cc}}^2 \sigma_P^2 / P^4)$:

| Tract Width $W_{\mathrm{tract}}$ | Edge-to-Edge Gap $g$ | Center-to-Center $L_{\mathrm{cc}} = g + W_{\mathrm{tract}}$ | Phase Error $\Delta\psi$ at $|\Delta P| = 0.20\text{ bp}$ | Gaussian Attenuation at $\sigma_P = 0.20\text{ bp}$ | Geometric Regime (`147 bp` core) |
|---:|---:|---:|---:|---:|---|
| `50 bp` | `12 bp` | **`62 bp`** | `0.734 rad` (`42.1°`) | `0.764` | Intra-nucleosomal (left vs right gyre) |
| `50 bp` | `25 bp` | **`75 bp`** | `0.888 rad` (`50.9°`) | `0.674` | Near `1 rad` horizon (`84.4 bp` at `0.20 bp`) |
| `50 bp` | `50 bp` | **`100 bp`** | `1.185 rad` (`67.9°`) | `0.496` | Outer wrap edge (`150 bp` total span) |
| `50 bp` | `100 bp` | **`150 bp`** | **`1.777 rad` (`101.8° > 90°`!)** | **`0.206`** | **Inter-nucleosomal (spans variable linker; sign-inverting!)** |
| `67 bp` (`CP1`) | `12 bp` | **`79 bp`** | `0.936 rad` (`53.6°`) | `0.645` | `CP1` `S_cross` geometry (`146 bp` total span) |
| `67 bp` (`CP1`) | `100 bp` | **`167 bp`** | **`1.978 rad` (`113.3° > 90°`!)** | **`0.141`** | **Inter-nucleosomal (decohered by NRL jitter)** |

*(Horizon summary across $|\Delta P|$: `1 rad` error occurs at $L_{\mathrm{cc}} = 168.8, 112.6, \mathbf{84.4}, 67.5, 56.3\text{ bp}$ for $|\Delta P| = 0.10, 0.15, \mathbf{0.20}, 0.25, 0.30\text{ bp}$; complete $\pi/2$ sign-inversion zero-crossing occurs at $L_{\mathrm{cc}} = \mathbf{132.6\text{ bp}}$ for $|\Delta P| = 0.20\text{ bp}$.)*  
**Design rule:** Use $W_{\mathrm{tract}} = 45\text{–}50\text{ bp}$ so $g \in \{12, 25\}\text{ bp}$ (`L_cc = 57–75 bp`) probes genuine intra-core transport while $g \in \{50, 100\}\text{ bp}$ explicitly maps decay into the decoherence regime; never extrapolate a single local sequence phase past $L_{\mathrm{cc}} \approx 85\text{ bp}$ in biological queries.

### 3.3 Increment 4 Turn-Bin Decomposition Audit & Hard Promotion Gates for Increments 4–5

In `01_METHOD.md` §4.C, partitioning $Y$ into floor turn bins $b(y) = \lfloor (y - o)/10.3 \rfloor$ decomposes the per-read log-likelihood ratio as $\log\frac{q_1(y)}{q_0(y)} = \log\frac{q_1(b)}{q_0(b)} + \log\frac{q_1(y \mid b)}{q_0(y \mid b)}$. Because $P = 10.3 = \frac{103}{10}$ is non-integer, two discrete-lattice effects occur on a `512 bp` integer tile:

1. **Alternating `10`-base (`70%`) and `11`-base (`30%`) bin widths + boundary truncation:** At $o = 0$, a `512 bp` tile partitions into `34` bins of `10 bp`, `15` bins of `11 bp`, and `1` right-edge truncated bin of `7 bp` (`50` bins total). If a caller defines $q_0(b) = 1/N_{\mathrm{bins}}$ instead of summing $q_0(y)$ over the exact callable discrete lattice $Y_{\mathrm{valid}} \cap b^{-1}(b)$, then **even when $q_1 \equiv q_0 = \mathrm{Uniform}(Y)$**, the `10%` width alternation injects **`+0.002122 nats`** (`+0.000963 nats` on interior bins alone)—an artifact **3× to 10× larger than Pass 48's entire `4B` signal (`~0.0002–0.0004 nats`)**!
2. **Vernier beat leakage of pure rotational modulation into coarse $\log(q_1(b)/q_0(b))$:** Even when $q_0(b) = \sum_{y \in b} q_0(y)$ **is** summed properly on the exact discrete lattice, summing $\exp(\beta_R \cos(\omega y))$ over `10` integers ($0.971$ turns) versus `11` integers ($1.068$ turns) leaves an uncancelled fractional-turn sample whose phase precesses by $0.3/10.3$ turns per bin (`103 bp` exact Vernier super-period). On a **100% pure rotational sinusoid ($\alpha = 0.35$, zero translational envelope $T \equiv 0$)**, this discrete Vernier beat leaks **`0.000434 nats` mean (`0.000769 nats` max across origins $o \in [0, 10.3)$)** into the "coarse turn" term $\mathbb{E}_{q_1}[\log(q_1(b)/q_0(b))]$!
   - *Fix if Increment 4 is ever entered:* Average the decomposition over all `10` equispaced sub-turn origins $o_m = o_0 + 1.03 m$ ($m = 0, \dots, 9$, spanning one full `10.3 bp` turn on the integer lattice), **and** require the matched decoy contrast (`01_METHOD.md` §4.C): `Model T` must beat **same-face one-turn (`±10 bp`) and two-turn (`±21 bp`) displaced decoys** (not merely half-turn `±5 bp` decoys, which `Model R` already beats!).

#### Hard Promotion Gates Keeping Increments 4 & 5 Strictly Gated Behind Increments 1–3

| Transition | Mandatory Preconditions Before Writing or Running Code | Lesson Enforced |
|---|---|---|
| **Build `Inc 1–3`** *(Authorized first build)* | Pass all algebraic, RC-symmetry, half-base, hybrid-GLS `< 1e-12` parity, round-trip fit/score, pre-fit $D_{\mathrm{KL}}$ feasibility, and broken-oracle unit tests under `python3 -O`. | Closes Pass 48 `Steers 245 & 246`; delivers standalone local rotational forecast (`01_METHOD.md` §6). |
| **Gate `Inc 3 -> Inc 4`** *(Envelope `T` & turn attribution)* | (1) `Inc 1–3` frozen & cleared on `DEV` chemical maps with OOF $\Delta\text{LL}(R^{\mathrm{pure}} - B) > 0$ (95% block LB $> 0$) and simultaneous 91-freq specificity; (2) Pre-fit translational $D_{\mathrm{KL}}(q_{T*} \| q_R) \ge 2 \cdot \mathrm{MDE}_{80\%}$ demonstrated on `DEV` (recalling Pass 48 `4B` failed at `+0.00024–0.00109 nats` even on chemical maps!); (3) Smooth-background shifts (`>= 15 bp` systematic uncertainty under unmodeled dips/humps, Pass 47 `Steer 243`) addressed via explicit `Model B` link-additive + cubic baseline and matched same-face (`±10/±21 bp`) decoy tests. | Prevents repeating `Exp T-TSS` `4B` sub-floor translational sweeps (`Steers 243, 246, 247`). |
| **Gate `Inc 4 -> Inc 5`** *(Multi-particle spacing DP $w(C)$)* | (1) `Inc 4` clears held-out `DEV` same-face turn discrimination (`LB_95 > 0` averaged over 10 sub-turn origins); (2) Independent absolute occupancy dataset (spike-in / naked-ratio calibrated coverage) **and** same-molecule / paired joint-spacing observations (e.g., long-read methyltransferase footprinting or verified di-nucleosome data) staged with `N_eff >= 5,000`; (3) Flat-score prior-only run ($s_d \equiv 0$, same $h(d_k - d_{k-1})$) subtracted as mandatory baseline (`Steer 231`: `Q3` sequence period $\neq$ physical spacing). | Prevents Kornberg–Stryer / hard-rod prior hallucinating arrays from sequence noise (`01_METHOD.md` §4.D). |

---

## 4. Prepared Tool Architecture Blueprint (`Increments 1–3` First Build)

### 4.1 Modular Package Layout (`investigations/latent_nucleosome/`)

All modules obey `AGENTS.md` §2 Rule 12 (`<= 550 LOC/file` target, hard ceiling `<= 650 LOC`), contain **zero AST `assert` statements** (`python3 -O` clean, raising explicit `ValueError`/`RuntimeError`), and treat `pos_lab/`, `choice_lab/`, `weft_phase/`, `rust/`, and `splits/` as strictly read-only.

```text
investigations/latent_nucleosome/
├── __init__.py               (~80 LOC)   Public exports for Increments 1–3 only
├── guard_and_manifest.py     (~320 LOC)  First-line SplitGuard (positive DEV allow-list + SEALED_CHROMS_BY_ASSEMBLY),
│                                         zero-annotation input firewall, SHA256 manifest builder & verifier
├── coordinates.py            (~280 LOC)  0-based half-open base/bond math, is_half parity, RC-even gauge lock
│                                         (phi0 = pi), exact 2-point half-base interpolator z_{d+1/2}^{interp}
├── field_projector.py        (~480 LOC)  Hybrid float64 oaconvolve + PrefixSumMultiHoleGLS masked solver (<1e-15),
│                                         KM-8 incoherent power & coding sentinels, lossless 5x uint8 147bp composition
│                                         prefix sums, 73+bp halo chunk tiler & compressed chunk store I/O
├── assay_kernel.py           (~380 LOC)  Extended-domain column-stochastic K_a(y|d) on Y in (1/2)Z with halo
│                                         H_psf = ceil(4*sigma_max), naked-DNA cut-end adapter, +-73bp cut-mask
│                                         challenge builder, pre-fit D_KL(q_* || q_B) & MDE_80% gate calculator
├── conditional_fit.py        (~520 LOC)  Single shared forward_tile_log_probs(theta) path (closing Steer 245),
│                                         Model B / Model R (with -log I0(beta_R |z_d|) option & B+|z|^2 ablation) /
│                                         flexible ridge comparator, Louis gradient + PSD Fisher scoring + L-BFGS-B,
│                                         100-kb buffered blocked-CV (InFoldStandardizer), round-trip serializer
├── circular_queries.py       (~440 LOC)  R_1(j), R_2(j), support-corrected R_1 - R_{1,B}, posterior vs moment link
│                                         evaluators, common-hole protected-motif recomputation, disjoint-tract
│                                         transport schedule g in {12,25,50,100} bp, pos_lab Fieller/Disk-TOST/91-freq bridges
└── oracles_and_nulls.py      (~420 LOC)  Matched real-genome block-shift / twin / gene-swap nulls + 6 mandatory
                                          failing broken oracles (Rule 5)
tests/
└── test_latent_nucleosome_inc1_to_3.py (~540 LOC)  Deterministic algebraic, parity, round-trip & broken-oracle suite (-O)
```

### 4.2 Exact Frozen Schemas & Data Structures (`Increments 1–3`)

1. **`FieldManifest` (`JSON`, SHA256-locked before any annotation join):**  
   `assembly`, `split_name` (`"DEV"` or `"EXPOSED_CALIBRATION"`—never `"VAL_DEV"`/`"VAULT_FINAL"`), `allowed_chroms: tuple[str, ...]`, `forbidden_chroms_sha256`, `fasta_sha256`, `validity_mask_sha256`, `channel` (`"WW-SS"` or RC-checked `w12_sha256` with `rc_max_err <= 1e-12`), `period_bp = 10.3`, `phi0_rad = math.pi`, `window_bp = 147`, `taper = "hann"`, `chunk_bp = 4_194_304`, `halo_bp = 256`, `annotations_supplied = False`.
2. **`ContigFieldChunk` (Compressed `.npz` / Zarr-style binary tile block, strictly skipping 100%-masked centromere/repeat deserts):**
   - `tile_starts_bp: int32[n_active_tiles]` — fixed `512 bp` non-overlapping grid starts $a = 512 k$ (with shifted-origin $a = 512 k + 256$ sensitivity flag).
   - `re_z: float32[n_active_tiles, 512]`, `im_z: float32[n_active_tiles, 512]` — both quadratures of $z_d$ computed in `float64` and downcast to `float32` (`~1e-7` precision; canonical dyad score $r_d = -\texttt{re\_z}$, half-base $z_{d+1/2}^{\mathrm{interp}}$ reconstructed on demand).
   - `v_gain_ratio: float16[n_active_tiles, 512]` — $v_{\mathrm{gain}}(d) / v_{\mathrm{ref}}$ (`1.0` on gap-free windows; `NaN` when invalid).
   - `q_km8: float16[n_active_tiles, 512]` — `KM-8` floor-guarded log-ratio incoherent power diagnostic.
   - `comp_u8: uint8[n_active_tiles, 512, 6]` — **100% lossless exact integer counts** in `[d-73, d+74)`: `(n_valid_bp, G_cnt, C_cnt, A_cnt, polyAT_cnt, distinct_3mer_cnt)` (all $\in \{0, \dots, 147\} \subset [0, 255]$!). Powers `1–3` of `GC_frac`, `G_cnt`, `A_cnt`, `distinct_3mer_cnt`, and local gradients are expanded in `float64` in RAM per mini-batch without wasting `144 B/bp` on disk.
   - `flags: uint8[n_active_tiles, 512]` — bit 0 `whole_147_valid`, bit 1 `gls_valid`, bit 2 `km8_floor_triggered`, bit 3 `coding_sentinel_ge_1p5`.
3. **`AssayFitArtifact` & `CircularQueryResult` (`dataclass(frozen=True)`):**
   - `AssayFitArtifact`: `model_kind` (`"B"`, `"R_pure"`, `"R_raw"`, `"B_plus_I0"`, `"flex_ridge"`), `theta: float64[P]`, `feature_means: float64[P]`, `feature_sds: float64[P]`, `kernel_spec` (`sigma_bp`, `delta_offset_bp`, `halo_bp`, `cut_end_pwm_sha256`), `prefit_kl_ceiling_nats: float`, `mde_80_nats: float`, `train_roundtrip_max_err: float`, `oof_delta_ll_per_read: float`, `oof_delta_ll_equal_block: float`, `block_se: float`.
   - `CircularQueryResult`: `query_coord_bp: float`, `strand: int`, `n_valid_candidates: int`, `r1: complex128`, `r1_baseline_B: complex128`, `delta_r1: complex128`, `r2: complex128`, `block_cov_2x2: float64[2, 2]`, `fieller_ci: FiellerPhaseCIResult`, `tost_equiv: TOSTEquivalenceResult | None`.

### 4.3 Mandatory Algebraic & Broken-Oracle Unit Tests (`python3 -O`)

| Test ID | Type | Invariant / Failure Condition Enforced |
|---|---|---|
| `T1_split_and_annotation_guard` | Guard | Rejects `chr2`/`chr4`/`NC_000002.12`/unlisted contigs on line 1; rejects any call passing `gene_id`, `tss`, `exon_end`, or `peak_center` into `field_projector`. |
| `T2_rc_origin_and_halfbase_algebra` | Algebraic | Verifies $|z(X^{\mathrm{RC}}) - \overline{z(X)}| < 10^{-14}$ for `WW-SS` and RC-gauged A2; verifies $\phi_0 \notin \{0, \pi\}$ fails RC-evenness; verifies origin shift invariance `< 1e-14`; verifies $z_{d+1/2}^{\mathrm{interp}}$ RC conjugacy `< 1e-14` and $r > 0.9999$ vs `148 bp` `is_half=True`. |
| `T3_hybrid_fft_gls_and_chunk_parity` | DSP Parity | Verifies hybrid `oaconvolve` + `PrefixSumMultiHoleGLS` matches dense `dense_wls_reference` to `< 1e-12` across overlapping/asymmetric/edge holes, and concatenated chunks with `halo >= 73 bp` match monolithic scan to `< 1e-13`. |
| `T4_forward_kernel_fit_score_roundtrip` | Optimization | Verifies analytical Louis gradient & Fisher information vs finite differences (`< 1e-7`); verifies saved-model reload reproduces `q_a(y)` and log-score on nonzero-blur + edge-halo + hole tiles to `< 1e-13` (`Steer 245` regression guard). |
| `T5_jacobi_anger_and_prefit_kl_gate` | Identifiability | Verifies `R_pure` ($-\log I_0(\beta_R |z_d|)$) produces `< 1e-5 nats` coarse gain at $\sigma = 6.0\text{ bp}$ while `R_raw` leaks `> 3e-4 nats` coarse gain; verifies `AssayFeasibilityGate` hard-refuses rotational discovery when $\Delta\text{LL}_{\mathrm{floor}} > 0.5\, D_{\mathrm{KL}}^{\mathrm{rot}}$ (`Steer 246` guard). |
| `T6_broken_oracles_must_fail` | Rule 5 Oracles | Verifies all 6 broken comparators **fail** on synthetic/real-null stress panels while the valid pipeline stays calibrated: (a) per-locus phase maximization before scoring; (b) `Steer 245` fit-unblurred / score-logit-blurred mismatch; (c) unmasked winning landmark motif in choice risk set; (d) unprotected `±73.5 bp` `AT|TA` cleavage bias scored as dyad preference; (e) unclustered per-read multinomial SEs on multi-read blocks; (f) `0 bp`-gap overlapping split-tract transport. |

### 4.4 Verified Local WSL2 Compute, Memory & Disk Footprint (`<= 12T × 1h`, `< 12 GB` RAM, `<= 15 GB` Disk)

Benchmarked directly on `10 Mb` encoded chunks in WSL2 (`/home/oliver/micromamba/envs/bench/bin/python3 -O`, 1 thread):
- **Mode 1 (`Core f0 + 6x uint8 lossless Model B summaries`):** `0.413 s` (`oaconvolve` + hole batches) + `3.620 s` (prefix-sum composition + 64-trimer distinct count) = **`4.03 s / 10 Mb` (`2.48 Mb/s/thread`)**.
- **Mode 2 (`Full 9-freq f0 + KM-8 sidebands + 6x uint8 Model B summaries`):** `3.112 s` + `3.620 s` = **`6.73 s / 10 Mb` (`1.49 Mb/s/thread`)**.

| Deployment Target | Contig Span (`SPLIT_PROTOCOL.md`) | Active Callable `512 bp` Tiles | Wall Time (`12` WSL2 Threads, Mode 1 / Mode 2) | Peak Streaming RSS (`12` workers, `4 Mb` chunks) | Disk Footprint (`19 B/bp` active raw $\to$ `zstd`/`npz` compressed) | Ceiling Margin (`AGENTS.md` §4) |
|---|---|---:|---:|---:|---:|---|
| **`sacCer3 DEV`** *(8 chroms: `chrI,III,V,VII,IX,XI,XIII,XV`; + exposed cal `~9 Mb`)* | `5.34 Mb` (`~9.0 Mb` w/ exposed) | `~8.2 Mb` (`~91%` callable) | **`0.4 s` / `0.7 s`** (`< 5 s` w/ startup) | **`~0.45 GB`** | `156 MB` raw $\to$ **`~85 MB`** compressed | `> 100×` under `12T×1h`, `12 GB` RAM, `15 GB` disk |
| **`hg38 DEV`** *(11 autosomes: `chr1,3,5,7,9,11,13,15,17,19,22`; `chr21` is `VAL_DEV`)* | `1,470.67 Mb` (`~1,250 Mb` non-gap) | `~810 Mb` (`~55%` tiles w/ `>=1` callable `umap==1` non-repeat center) | **`~55 s` / `~92 s`** (`~2–4 min` incl. FASTA/mask I/O & `zstd` write) | **`~3.4 GB`** (`~280 MB`/worker) | `15.39 GB` raw (`10.53 GB` w/o cached `comp_u8`) $\to$ **`~6.4–8.2 GB`** compressed | **`15×` under `1h` CPU, `3.5×` under `12 GB` RAM, `~2×` under `15 GB` disk (ZERO AWS needed!)** |

> **Storage Tip:** If multiple channel variants (`WW-SS` + event-blind `A2`) are compared on `hg38 DEV`, cache `comp_u8` + `flags` **once** (`~2.4 GB` compressed) and store each additional rotational channel as `(re_z, im_z)` only (`~3.5 GB` compressed per channel), keeping multi-template `hg38 DEV` experiments comfortably below `10 GB` total local scratch.
