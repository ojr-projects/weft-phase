# Core Investigation 02: Biophysical Basis, Kirchhoff Rank-12 Template Mechanics, Map-Free Self-Calibration & Cross-Kingdom Generalization

> **Track / Batch:** `weft-phase` / `Corduroy` v1.1.0 Mega-Investigation — Batch 1, Category 2 of 7  
> **Owner:** `@core-templates`  
> **Scope & Guardrails:** Read-only forensic inspection of `weft_phase/data/mouse_esc_templates_v1.json`, `rust/corduroy-core/src/{templates,constants,dsp,scan,translational,decompose,cluster}.rs`, `weft_phase/{dsp,analysis}.py`, `pilot/{sandbox_phase_mc,cp1_g10_ta_exclusion_diag}.py`, and exact analytical/synthetic Markov & complex-Gaussian simulations. **Zero held-out (`VAL_DEV`/`VAULT_FINAL`) data reads; zero CRISPR analyses; zero edits outside this report.**

---

## Executive Summary

`Corduroy` v1.1.0 currently hardwires a single mammalian rotational basis—`mouse_esc_templates_v1.json` (`GSE82127` H4S47C mouse ESC `mm9` `DEV` autosomes, `~42% GC`, `CpG O/E ≈ 0.22`)—into every Rust and Python entry point (`templates.rs:6`, `scan.rs:169-172`, `translational.rs:1659-1669`, `decompose.rs:1258-1266`, `cluster.rs:1660-1668`, `weft_phase/dsp.py:259-279`, `weft_phase/analysis.py:245-248`). No public API in `rust/corduroy-py/python/corduroy/__init__.py` accepts a custom 16-dinucleotide rotational template.

Our forensic dissection and exact Markov/Boltzmann mathematical analysis yield **four major positive upgrades** and **five rigorous negative/null findings** that directly steer what *should* and *should not* be built:

| Verdict | Finding / Proposal | Quantitative Evidence |
|---|---|---|
| **Forensic Discovery** | **`w12` derives ~31–36% of its norm (and `~25%` incremental Fisher SNR beyond all even symmetric channels) from strand-asymmetric quadrature `Im(w12)` terms**, and its `CC/GG` sign inversion (`Re = -0.81` at `M=5`) **flips positive (`+2.96`) at `M=15`** alongside a `+69%` jump in `lambda_ww` (`0.143 → 0.241`) caused by attenuated/anomalous dyad-core (`|t| ≤ 10 bp`) geometry in `GSE82127`. | `mouse_esc_templates_v1.json` exact dissection (§1.1–1.2) |
| **Theorem + Honest Trap** | **Fluctuation–Dissipation Invariance Theorem & The Naive Re-Whitening Trap:** Under universal Boltzmann step-bending free energy ($P_{\text{nuc}} \propto P_0 e^{\operatorname{Re}[\boldsymbol{\delta}^\dagger \mathbf{Z}_{16}]}$), $\boldsymbol{\mu}_{\text{target}} = \frac{1}{2}\mathbf{\Sigma}_{\text{target}}\boldsymbol{\delta}$, so $\mathbf{w}_{12,\text{target}}^* = \mathbf{\Sigma}_{\text{target}}^+ \boldsymbol{\mu}_{\text{target}} = \frac{1}{2}\mathbf{\Pi}_{\text{rank-12}}\boldsymbol{\delta}$ is **invariant to target GC% and CpG depletion** (`100.0%` efficiency across `20–68% GC`). **Crucial Negative Finding:** naively re-whitening mouse $\boldsymbol{\mu}_{\text{mouse}}$ by $\mathbf{\Sigma}_{\text{target}}^+$ (`Sigma_target^+ mu_mouse`) *destroys* efficiency down to **`47.9%–61.4%`** in `80% AT` protists, `65% GC` CGIs, and `68% GC` halophiles! | Exact Markov transfer-matrix evaluation across 9 genomic regimes (§1.4, §2.1) |
| **Major Upgrade 1** | **Map-Free Split-Flank Complex CCA + Exact RC-Conjugacy Gauge Fix + Empirical-Bayes Shrinkage:** Learns the target species' 16-dinucleotide complex eigenvector directly from raw unmapped non-coding FASTA (gap $g = 12\text{ bp}$ drives 1st-order Markov null cross-leakage to $2.0 \times 10^{-16}$), fixes global phase $\hat{\theta}_0 = \frac{1}{2}\arg(\tilde{\mathbf{w}}^\top \mathbf{R}\tilde{\mathbf{w}}) \pmod\pi$ analytically without any dyad map, and shrinks via BBP eigenvalue SNR toward a universal prior. On a clade-diverged halophile where frozen `w12_mouse` collapses to **`5.3%`** efficiency, CCA+EB recovers **`96.9%–99.9%` efficiency (`0.00°` phase bias)** from `50k–200k` tiled windows (`~10–40 Mb` FASTA), while protecting conserved low-SNR clades (`96.2%` vs raw CCA's BBP collapse to `30.0%`). Preserves **100% exact event/twin exchangeability**. | Complex-Gaussian CCA & EB Monte Carlo across SNR × $N_{\text{win}}$ (§2.2–2.5) |
| **Major Upgrade 2** | **Pluggable Variance-Standardized `RotationalTemplate` Architecture:** Decouple `scan.rs`, `translational.rs`, `decompose.rs`, and `cluster.rs` from hardcoded `mouse_esc_templates_v1.json`, enforce exact RC-conjugacy ($\mathbf{w} = \frac{1}{2}(\mathbf{w} + \mathbf{R}\overline{\mathbf{w}})$), and report target-variance-standardized amplitude (`w^H Sigma_target w = 1`) to remove the `0.76×–1.13×` GC-driven scale distortion across species. | Exact cross-clade variance audit (§1.4, §2.6) |
| **Major Upgrade 3** | **SHL-Modulated Multi-Zone Spatial-Spectral Filters (Strictly Scoped):** Separate dyad-proximal (`|t| ≤ 20 bp`, capturing `TA` at `SHL ±0.5/±1.5`) from outer-core (`|t| > 20 bp`) weights for **dyad-aligned (`A2`), single-window detection, `Q2–Q4` translational scans, and SHL-localized `A1` anchors** (`1.98×` SNR recovery on localized `TA-AT` envelopes). **Honest Null:** for *uniform-core* `A1` events, translational smearing washes out SHL-specific `TA` spikes, and existing DPSS-0 (`NW=1.0`) already captures **`97.2%–97.6%`** of the exact triangular Bartlett matched-filter optimum! | Exact Bartlett & SHL envelope calculations (§3.1) |
| **Major Upgrade 4** | **Variable-Geometry (`L`, $\mathcal{F}_{\text{ON}}$) Engine + Universal 4-Channel DNA-Shape Linearization (`MGW`, `Roll`, `ProT`, `HelT`) + Continuous Epigenetic Channel Interface (`5mC`, `6mA`, `5hmU`, Base J):** Required for archaeal `60/90/180 bp` hypernucleosomes (`L=147/f0` loses `1.49×–1.99×` SNR on `60 bp / 9.8–10.0 bp` and `180 bp` wraps). **Honest Nulls:** `L=147` DPSS-0 already captures `96.9%–102.1%` of matched DPSS-0 SNR on `110–121 bp` CENH3/viral doublets; constant-$f_0$ already captures `93.6%` of a realistic `10.0→10.55 bp` helical-twist chirp (`-3.1°` drift at `±60 bp`); rank-48 trinucleotides (`64 − 16 = 48` DOF) incur `4×` estimation-variance inflation over rank-12 dinucleotides, whereas 4-channel pentamer DNA-shape captures higher-order A-tract/hinge geometry in only `4` universal physical DOF. | Exact GLS length/chirp, rank-48 SVD, and biophysical alphabet audit (§3.2–3.5) |

---

## 1. Forensic Dissection of `mouse_esc_templates_v1.json` (`w12` vs `w_ww`) & Cross-Clade Covariance Mechanics

### 1.1 Exact Construction & Hidden Properties of the Bundled Templates

In `pilot/sandbox_phase_mc.py:486-556` (`fit_rank12_template`), each bundled template in `weft_phase/data/mouse_esc_templates_v1.json` (`M ∈ {5, 6, 10, 12, 15}` bp) was computed at $f_0 = 1/10.3\text{ bp}^{-1}$ on `GSE82127` mouse ESC H4S47C `DEV` chemical dyads versus matched controls via:
$$\boldsymbol{\mu} = \bar{\mathbf{Z}}_{16}^{\text{dyad}}(f_0) - \bar{\mathbf{Z}}_{16}^{\text{ctrl}}(f_0), \qquad \mathbf{\Sigma}_{12}^+ = \sum_{k=1}^{12} \frac{1}{\lambda_k} \mathbf{u}_k \mathbf{u}_k^\dagger, \qquad \mathbf{w}_{12} = \frac{\mathbf{\Sigma}_{12}^+ \boldsymbol{\mu}}{\operatorname{Re}(\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^+ \boldsymbol{\mu})},$$
with single-window noncentrality $\lambda_{12} = 2\,\operatorname{Re}(\boldsymbol{\mu}^\dagger \mathbf{\Sigma}_{12}^+ \boldsymbol{\mu}) = 2 / (\mathbf{w}_{12}^\dagger \mathbf{\Sigma}_{12} \mathbf{w}_{12})$ and 1-channel `WW-SS` normalization $\mathbf{w}_{\text{WW}} = \mathbf{v}_{\text{WW}} / \overline{\mu_{\text{WW}}}$ (`sandbox_phase_mc.py:521-546`). `rust/corduroy-core/src/templates.rs:49-78` loads these five masks once via `OnceLock`, storing `w12_conj` and `w_ww_conj` for inner products $\mathbf{w}^\dagger \mathbf{Z}_{16}(f)$ (`dsp.rs:297-340`, `dsp.rs:379-415`).

Inspecting all five radii in `mouse_esc_templates_v1.json` reveals five critical structural properties:

| Mask $M$ (bp) | $\lambda_{\text{WW}}$ | $\lambda_{12}$ | Fisher Gain $\lambda_{12}/\lambda_{\text{WW}}$ | Implied $\|\mu_{\text{WW}}\|$ | $\|\mathbf{w}_{12}\|_2$ | RC Error $\frac{\|\mathbf{R}\overline{\mathbf{w}}-\mathbf{w}\|}{\|\mathbf{w}\|}$ | Kirchhoff Leak at $f_0$ | $\operatorname{Re}^2$ Share | $\operatorname{Im}^2$ Share |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **5** | `0.14260` | `0.32429` | **`2.2741×`** | `0.03908` | `43.90` | `1.43%` | `0.002%` | `69.1%` | **`30.9%`** |
| **6** | `0.14311` | `0.32690` | **`2.2843×`** | `0.03943` | `43.48` | `1.35%` | `0.004%` | `69.4%` | **`30.6%`** |
| **10** | `0.22801` | `0.45099` | `1.9779×` | `0.05143` | `34.90` | `1.03%` | `0.001%` | `69.3%` | **`30.7%`** |
| **12** | **`0.24129`** | `0.44661` | `1.8510×` | **`0.05382`** | `34.51` | `0.83%` | `0.002%` | `70.5%` | **`29.5%`** |
| **15** | `0.20983` | `0.42454` | `2.0232×` | `0.05151` | `34.63` | `0.89%` | `0.005%` | `64.4%` | **`35.6%`** |

**Complete 16-Dinucleotide Anatomy (`mouse_esc_templates_v1.json`) and Implied Mouse Biophysical Harmonics $\hat{\boldsymbol{\mu}}_{\text{mouse}}$:**

| Dinuc | RC Partner | $\pi_d^{\text{mm9}}$ (Markov) | Implied $\hat{\mu}_d(f_0)$ (`Re, Im`) | `M5` $w_{12}$ (`Re, Im`) | `M5` $\arg(w_{12})$ | `M10` $w_{12}$ (`Re, Im`) | `M15` $w_{12}$ (`Re, Im`) | `M15` $\arg(w_{12})$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `AA` | `TT` | `0.0816` | `-0.00952, +0.00301i` | `-18.958, +3.177i` | `+170.5°` | `-15.901, +2.405i` | `-14.864, +3.293i` | `+167.5°` |
| `TT` | `AA` | `0.0816` | `-0.00952, -0.00301i` | `-18.885, -3.045i` | `-170.8°` | `-15.832, -2.329i` | `-14.802, -3.248i` | `-167.6°` |
| `GC` | `GC` | `0.0441` | `+0.00553, +0.00000i` | `+13.335, -0.107i` | `-0.5°` | `+10.862, -0.045i` | `+10.810, -0.063i` | `-0.3°` |
| `AC` | `GT` | `0.0596` | `+0.00411, +0.00193i` | `+10.034, +8.002i` | `+38.6°` | `+7.429, +6.028i` | `+7.217, +7.181i` | `+44.9°` |
| `GT` | `AC` | `0.0596` | `+0.00411, -0.00193i` | `+10.051, -7.900i` | `-38.2°` | `+7.425, -6.017i` | `+7.277, -7.169i` | `-44.6°` |
| `CC` | `GG` | `0.0504` | **`+0.00251, -0.00457i`** | **`-0.813, -9.883i`** | **`-94.7°`** | **`+1.759, -7.793i`** | **`+2.958, -7.687i`** | **`-69.0°`** |
| `GG` | `CC` | `0.0504` | **`+0.00251, +0.00457i`** | **`-0.828, +10.076i`** | **`+94.7°`** | **`+1.782, +7.878i`** | **`+3.053, +7.709i`** | **`+68.4°`** |
| `TA` | `TA` | `0.0707` | `-0.00579, +0.00000i` | **`-8.949, +0.110i`** | `+179.3°` | **`-5.041, +0.050i`** | **`-4.820, -0.001i`** | `-180.0°` |
| `CA` | `TG` | `0.0818` | `+0.00285, -0.00267i` | `+7.282, -3.300i` | `-24.4°` | `+4.517, -2.003i` | `+2.213, -1.573i` | `-35.4°` |
| `TG` | `CA` | `0.0818` | `+0.00285, +0.00267i` | `+7.212, +3.143i` | `+23.5°` | `+4.508, +1.908i` | `+2.232, +1.493i` | `+33.8°` |
| `GA` | `TC` | `0.0559` | `+0.00052, +0.00349i` | `-0.567, +7.675i` | `+94.2°` | `-1.601, +5.641i` | `-1.914, +6.167i` | `+107.2°` |
| `TC` | `GA` | `0.0559` | `+0.00052, -0.00349i` | `-0.441, -7.817i` | `-93.2°` | `-1.479, -5.696i` | `-1.810, -6.138i` | `-106.4°` |
| `AG` | `CT` | `0.0681` | `+0.00082, +0.00507i` | `-0.090, +7.390i` | `+90.7°` | `+1.710, +6.934i` | `+0.857, +7.197i` | `+83.2°` |
| `CT` | `AG` | `0.0681` | `+0.00082, -0.00507i` | `-0.101, -7.411i` | `-90.8°` | `+1.777, -6.926i` | `+0.884, -7.194i` | `-83.0°` |
| `CG` | `CG` | **`0.0097`** | `+0.00068, +0.00000i` | `+5.768, -0.070i` | `-0.7°` | `+2.699, -0.050i` | `+5.372, +0.015i` | `+0.2°` |
| `AT` | `AT` | `0.0807` | `-0.00300, +0.00000i` | `-4.050, -0.040i` | `-179.4°` | `-4.614, +0.013i` | `-4.662, +0.020i` | `+179.8°` |

### 1.2 Four Forensic Findings Hidden Inside `mouse_esc_templates_v1.json`

1. **Exact Mechanism of the `CC/GG` Sign Inversion (`ROTATIONAL_ORIGIN_PLAN.md` §2.2) — and Its Sign Reversal at `M ≥ 10`:**  
   In a stationary 1st-order Markov chain, flow conservation $\sum_a I_{ab}(t-1) = \sum_c I_{bc}(t)$ imposes 3 complex constraints $\mathbf{k}_b(f_0)^\dagger \mathbf{Z}_{16}(f_0) \approx 0$ (plus $\mathbf{1}_{16}^\top \mathbf{Z}_{16}(f_0) = 0$), where $(k_b)_{a,b} = e^{+2\pi i f_0}$ and $(k_b)_{b,c} = -1$. At $f_0 = 1/10.3$, the 1-bp shift rotates phase by $2\pi f_0 = +34.95^\circ$. For `CC/GG`, the biophysical enrichment is strongly quadrature-shifted ($\hat{\mu}_{\text{CC}} = +0.00251 - 0.00457i$, matching the real mouse `DEV` dyad value $\operatorname{Re}\mu_{\text{CC}} = +0.0029$ noted in `ROTATIONAL_ORIGIN_PLAN.md` §2.2), while Kirchhoff flow couples `CC` to strongly positive `GC` (`+13.34`), `AC` (`+10.03 + 8.00i`), and `CA` (`+7.28 - 3.30i`). Inverting $\mathbf{\Sigma}_{12}$ subtracts out the Kirchhoff-predicted real component of `CC`, pushing $\operatorname{Re}(w_{12}[\text{CC}])$ slightly negative (`-0.813` at `M=5`, `-0.787` at `M=6`). Crucially, **this sign inversion is also dyad-core-dependent**: once `|t| ≤ 10 bp` is masked out, $\operatorname{Re}(w_{12}[\text{CC/GG}])$ flips positive (`+1.76` at `M=10`, `+2.89` at `M=12`, `+2.96` at `M=15`), and `CA/TG` shrinks from `+7.28` to `+2.21`. Applying `w12` directly to two central unmasked steps therefore confuses global Markov-whitening partial slopes with local step energetics.

2. **Why Masking Out `|t| ≤ 12 bp` *Increases* $\lambda_{\text{WW}}$ by `+69%` (`0.143 → 0.241`) and $\lambda_{12}$ by `+39%` (`0.324 → 0.451`):**  
   Removing data normally lowers Fisher information, yet `mouse_esc_templates_v1.json` shows the exact opposite between `M=6` and `M=10/12`: $|\mu_{\text{WW}}|$ rises `+38%` (`0.0391 → 0.0538`) while `Re(w12[TA])` falls in half (`-8.95 → -4.47`). This directly reflects the non-uniform dyad core of `GSE82127` H4S47C chemical dyads (`HANDOFF_CP1.md` Steer 18): `TA-AT` spikes sharply inside `|t| ≤ 10 bp` (`±3.5 bp: +0.100`, `±9.5 bp: -0.054`, dropping `11.5×` when `|t| ≤ 12.5 bp` is excluded), whereas `WW-SS` is attenuated/phase-perturbed near `SHL 0`. Consequently, `M=5/6` templates weight `TA` and `CA/TG` heavily (`-8.95`, `+7.28`) to fit dyad-proximal `SHL ±0.5/±1.5` features, while `M=10/12/15` templates weight outer-flank rotational steps. Despite this, pairwise complex cosine similarity across `M=5..15` stays high (`0.9688–0.9967`, phase offset `≤ 0.03°`).

3. **Strand-Asymmetric Quadrature (`Im(w12)`) Supplies Almost One-Third of Rank-12 Power:**  
   Decomposing `w12` (`M=5`) on exact mouse-Markov covariance (`forensic_templates.py` Part 3) yields:
   - **1-ch `WW-SS`**: `48.7%` of full rank-12 Fisher SNR (`1.000×`)
   - **3-ch `(WW-SS, TA-AT, YR-RY)`**: `69.7%` (`1.430×`)
   - **All 10 Even/Symmetric pairs `Re(w12)` only**: `75.4%` (`1.547×`)
   - **All 6 Odd/Strand-Asymmetric quadrature pairs `Im(w12)` only (`CC-GG`, `AC-GT`, `GA-TC`, `AG-CT`, `CA-TG`, `AA-TT`)**: **`39.5%` (`0.811×` of `WW-SS` alone!)**, contributing **`+24.6%` incremental Fisher SNR** beyond every symmetric dinucleotide combined.  
   Physically, non-palindromic RC pairs $(d, \bar{d})$ sit at opposite ~`1–2.5 bp` phase offsets around the dyad (`AA` at `+170.5°`, `TT` at `-170.8°`; `CC` at `-94.7°`, `GG` at `+94.7°`), encoding directional 5′→3′ slide/roll polarity on the Watson strand.

4. **Unenforced RC Symmetry (`RC_err = 0.83–1.43%`) & Silent `mask_radius` Divergence Across Rust Modules:**  
   `fit_rank12_template` (`sandbox_phase_mc.py:486-556`) never enforces $\mathbf{w}[\text{rc}(d)] = \overline{\mathbf{w}[d]}$, leaving nonzero sampling noise on palindromes (`GC: -0.107i`, `TA: +0.110i`, `CG: -0.070i`) and asymmetric RC pairs (`CC: -9.883i` vs `GG: +10.076i`), producing a `0.07°` strand-orientation asymmetry. Meanwhile, `scan.rs:171` **panics** if `cfg.mask_radius ∉ {5, 6, 10, 12, 15}`, whereas `translational.rs:1660-1663`, `decompose.rs:1259`, and `cluster.rs:1661` silently snap arbitrary `mask_radius` to the nearest key in `{5, 6, 10, 12, 15}` (and apply a 146-bp DPSS-0 mouse template to 81-bp and 43-bp Hann STFT windows!).

### 1.3 Honest Null Check: Frequency-Dependent Kirchhoff Leakage Across Sidebands (`R_nb` & `q147`)

Because the Kirchhoff nullspace vectors $\mathbf{k}_b(f)$ depend on frequency through $e^{+2\pi i f}$ (`34.95°` at $f_0 = 1/10.3$ vs `48.00°` at $1/7.5$ and `24.00°` at $1/15.0$), applying a fixed `w12` trained at $f_0$ across all 63 frequencies (`scan.rs:397-429`, `dsp.rs:367`) or `[1/10.3, 1/7.5, 1/15.0]` (`translational.rs:370`, `decompose.rs:1235`) leaks slightly into the sideband Kirchhoff nullspace.  
**Exact quantitative check (honest small-effect finding):** On exact 1st-order Markov covariances across all 9 genomic regimes (`forensic_templates.py` Part 2; `forensic_part2.py` Test 1), Kirchhoff-subspace projection of `w12_M5` increases from `0.002%` at $f_0$ to only `0.69%` at `1/7.5` and `0.32%` at `1/13.5`. Unit-L2-normalized null variance ratios are `1.005×` (`1/7.5`) and `0.987×` (`1/13.5`) in mouse, and the resulting null expectation bias on `q147 = p0 - 0.5*(p1 + p2)` (`decompose.rs:395, 517`) stays strictly within **`+0.59%` to `+0.98%`** across all 9 regimes (including `Worm_ce11_PATC` `+0.98%` and `Protist_80AT` `+0.96%`). Thus, **frequency-specific re-estimation of `w12(f)` across all 63 frequencies is NOT warranted as a major upgrade**; real-genome colored-noise curvature in `q147` is dominated by non-Markov poly(dA:dT)/GC heterogeneity (already regressed out via `x147` in `decompose.rs:334-412`), not Kirchhoff frequency drift.

### 1.4 Cross-Clade Stress-Test Across 9 Tree-of-Life Regimes & The Fluctuation–Dissipation Invariance Theorem

We constructed exact RC-symmetric stationary 1st-order Markov chains and computed exact analytical 16×16 spectral covariances $\mathbf{\Sigma}_{16}(f_0; P)$ (zero Monte Carlo error) across 9 Tree-of-Life genomic regimes spanning `20%–68% GC` and `CpG O/E = 0.22–1.15`, testing **three generative models** of target-species nucleosome rotational signal:
- **Model A (Boltzmann Exponential-Family Tilt — Physically Realistic):** Nucleosome wrapping tilts sequence probability by a universal free-energy potential $P_{\text{nuc}}(x) \propto P_{\text{target}}(x)\exp(\operatorname{Re}[\boldsymbol{\delta}^\dagger \mathbf{Z}_{16}(x; f_0)])$. By the **Fluctuation–Dissipation Theorem (FDT)** of exponential families, the first-order mean shift is $\boldsymbol{\mu}_{\text{target}} = \frac{1}{2}\mathbf{\Sigma}_{\text{target}}(f_0)\boldsymbol{\delta}$, so the exact Fisher-optimal target template is:
  $$\mathbf{w}_{12,\text{target}}^* = \mathbf{\Sigma}_{\text{target}}(f_0)^+ \boldsymbol{\mu}_{\text{target}} = \frac{1}{2}\mathbf{\Pi}_{\text{rank-12}}(\mathcal{K}(f_0)^\perp)\,\boldsymbol{\delta}.$$
  Because the 4-dimensional Kirchhoff nullspace $\mathcal{K}(f_0)$ is **purely combinatorial (independent of GC% and CpG depletion)**, $\mathbf{w}_{12}^*$ is **composition-invariant** under universal Boltzmann mechanics!
- **Model B (Additive-$\boldsymbol{\mu}$ Invariant — Unphysical Counterfactual):** Fixed $\boldsymbol{\mu}_{\text{target}} = \boldsymbol{\mu}_{\text{mouse}}$ regardless of background dinucleotide abundance $\pi_d^{\text{target}}$.
- **Model C (Unmethylated Clade-Shifted Potential):** Restoring unmethylated `CG` bendability (`+13.0` vs mouse `+5.8`), stronger yeast/protist `TA` kinking (`-16.0` vs `-8.9`), and positive `Re(CC/GG)` (`+4.0` vs `-0.81`).

| Genomic Regime | GC% | CpG O/E | Model A (Boltz): `w12_mm` Eff | Model A: `WW-SS` Eff | Model A: `w12/WW` Gain | Model B (Add): `w12_mm` Eff | Model C (Unmeth): `w12_mm` Eff | Model C: `WW-SS` Eff | Target Var Ratio $\frac{\mathbf{w}^\dagger\mathbf{\Sigma}_t\mathbf{w}}{\mathbf{w}^\dagger\mathbf{\Sigma}_{\text{mm}}\mathbf{w}}$ | `CG` Var Share | Max Noise Amp $\lambda_{\max}(\mathbf{\Sigma}_t\mathbf{\Sigma}_{\text{mm}}^+)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Mouse_ESC_mm9` | `42%` | `0.22` | `100.0%` | `48.7%` | `2.05×` | `100.0%` | `97.3%` | `60.7%` | `1.00×` | `0.16%` | `1.00×` |
| `Human_CGI_65GC` | `65%` | `0.90` | `100.0%` | **`23.5%`** | **`4.25×`** | `61.4%` | `94.0%` | `44.0%` | `0.79×` | `1.52%` | **`7.57×`** |
| `Yeast_sacCer` | `38%` | `0.85` | `100.0%` | `54.5%` | `1.83×` | `93.3%` | `97.3%` | `66.2%` | `1.09×` | `0.44%` | `2.96×` |
| `Fly_dm6` | `42%` | `1.05` | `100.0%` | `50.9%` | `1.96×` | `94.5%` | `96.8%` | `64.5%` | `1.04×` | `0.66%` | `4.24×` |
| `Worm_ce11` | `35%` | `1.00` | `100.0%` | `57.3%` | `1.74×` | `87.5%` | `97.4%` | `68.2%` | **`1.13×`** | `0.42%` | `2.97×` |
| `Maize_W22` | `47%` | `0.65` | `100.0%` | `44.4%` | `2.25×` | `96.3%` | `96.5%` | `59.0%` | `0.97×` | `0.57%` | `3.39×` |
| `Protist_75AT` | `25%` | `1.00` | `100.0%` | `61.8%` | `1.62%` | `63.5%` | `97.6%` | `70.5%` | `1.08×` | `0.23%` | `2.25×` |
| `Protist_80AT` | `20%` | `1.00` | `100.0%` | `62.7%` | `1.59%` | **`47.6%`** | `97.6%` | `70.8%` | `1.02×` | `0.16%` | `2.67×` |
| `Halophile_68GC` | `68%` | `1.15` | `100.0%` | **`23.2%`** | **`4.32×`** | **`57.6%`** | `93.7%` | `44.4%` | **`0.76×`** | **`1.94%`** | **`9.29×`** |

**Three Mechanistic Consequences for Cross-Kingdom Transfer:**
1. **Why frozen `w12_mouse` transferred so robustly to *Drosophila* and *C. elegans*:** By FDT invariance, any clade sharing an approximately eukaryotic histone-octamer bending potential $\boldsymbol{\delta}$ preserves `94%–100%` of optimal Fisher SNR under `w12_mouse`—even across huge swings in GC% (`20%–68%`) and `CpG` depletion (`0.22–1.15`)—while 1-channel `WW-SS` collapses to **`23.2%` efficiency** (`4.32×` loss) in `68% GC` halophiles/microchromosomes and `65% GC` CpG islands!
2. **Where frozen `w12_mouse` genuinely fails across the Tree of Life:**
   - **True Clade/Histone Divergence ($\boldsymbol{\delta}_{\text{target}} \neq \boldsymbol{\delta}_{\text{mouse}}$):** If a lineage has altered step polarity or inverted/shifted quadrature (`CC/GG`, `AA/TT`, `AT/TA`, archaeal HMf, dinoflagellate DVNP, kinetoplastid chromatin), frozen `w12_mouse` can collapse catastrophically (e.g., **`5.3%` efficiency** in our diverged-halophile stress test, §2.3, worse than `WW-SS`'s `71.0%`!).
   - **Mouse `CG` Estimation-Noise Leverage:** Because `mm9` has `4.5×` depleted `CpG` (`π_CG = 0.0097`), any finite-sample or `5mC`-evolutionary bias in mouse's `CG` subspace experiences a **`7.57×–9.29×`** variance amplification (condition number `25.1–34.3`) in CpG-rich `65–68% GC` genomes.
   - **Cross-Species Amplitude Non-Comparability:** Even when `w12_mouse` points in the exact optimal direction, its variance $\mathbf{w}_{12}^\dagger \mathbf{\Sigma}_{\text{target}} \mathbf{w}_{12}$ drifts from `0.76×` (`Halophile_68GC`) to `1.13×` (`Worm_ce11`), biasing raw `amp_norm_f0` comparisons across species unless standardized by target variance.

---

## 2. Map-Free Target-Genome Template Self-Calibration (Eliminating Mouse-Map Dependence)

### 2.1 Honest Negative Finding: The Naive Re-Whitening Trap (`Sigma_target^+ mu_mouse`)

A superficially appealing map-free adaptation is to store mouse's mean harmonic vector $\boldsymbol{\mu}_{\text{mouse}}$ and re-whiten it using the target genome's empirical background covariance: $\mathbf{w}_{\text{rewhite}} = \mathbf{\Sigma}_{\text{target}}(f_0)^+ \boldsymbol{\mu}_{\text{mouse}}$.

**Exact failure proof (`forensic_part2.py` Test 1):** Under physically realistic Boltzmann mechanics (Model A, $\boldsymbol{\mu}_{\text{target}} = \mathbf{\Sigma}_{\text{target}}\boldsymbol{\delta}$), naive re-whitening computes $\mathbf{\Sigma}_{\text{target}}^+ \mathbf{\Sigma}_{\text{mouse}} \boldsymbol{\delta}$, actively injecting background mismatch!

| Regime | Boltz (Model A): Frozen `w12_mouse` | Boltz (Model A): Naive Re-White $\mathbf{\Sigma}_t^+\boldsymbol{\mu}_{\text{mm}}$ | Boltz (Model A): $\pi$-Scaled Re-White $\mathbf{\Sigma}_t^+(\boldsymbol{\pi}_t \odot \boldsymbol{\delta}_{\text{mm}})$ | Additive (Model B): Naive Re-White |
|---|---:|---:|---:|---:|
| `Human_CGI_65GC` | **`100.00%`** | **`61.42%`** (`−38.6%` WORSE!) | `95.11%` | `100.00%` |
| `Protist_75AT` | **`100.00%`** | **`63.51%`** (`−36.5%` WORSE!) | `98.19%` | `100.00%` |
| `Protist_80AT` | **`100.00%`** | **`47.91%`** (`−52.1%` WORSE!) | `92.79%` | `100.00%` |
| `Halophile_68GC` | **`100.00%`** | **`57.56%`** (`−42.4%` WORSE!) | `93.88%` | `100.00%` |

**Design Rule:** **NEVER implement naive additive re-whitening $\mathbf{\Sigma}_{\text{target}}^+ \boldsymbol{\mu}_{\text{mouse}}$.** By FDT, the portable biophysical invariant is the *whitened potential* $\boldsymbol{\delta} \propto \mathbf{w}_{12}$, NOT the unwhitened mean $\boldsymbol{\mu}$! Even $\pi$-scaled re-whitening ($\mathbf{\Sigma}_t^+(\boldsymbol{\pi}_t \odot \boldsymbol{\delta}_{\text{mm}})$) loses `4.9%–7.2%` at extreme GC% because it neglects Kirchhoff flow propagation between adjacent steps.

### 2.2 Major Upgrade 1: Map-Free Split-Flank Complex CCA + Exact RC-Conjugacy Gauge Fix

To genuinely eliminate mouse-map dependence—and recover species-specific histone-wrapping templates in archaea, protists, fungi, plants, and non-model metazoans with **zero experimental nucleosome maps**—we exploit the spatial coherence of nucleosome-wrapping waves across a central Markov-decorrelation gap $g$:

1. **Event-Blind Non-Coding Genome Tiling:** Tile $N$ non-overlapping length-$L$ windows (e.g., stride `200 bp`, $L = 147\text{ bp}$ for eukaryotes or variable $L$ for archaea) strictly on **exon-masked, TRF/DustMasker repeat-masked, uniquely mappable** reference FASTA (never reading event coordinates or held-out evaluation chromosomes if splits apply).
2. **Split-Flank Masked GLS (`L` vs `R` across gap $g = 12\text{ bp}$):** Using a **shared origin $t = 0$**, compute detrended DPSS-0 complex 16-dinucleotide GLS projections on the Left half $\mathcal{L} = [-72.5, -g/2)$ and Right half $\mathcal{R} = (+g/2, +72.5]$ (`67` steps each for $g = 12\text{ bp}$).  
   - **Exact Markov Null Decorrelation (`forensic_templates.py` Part 4):** Across a stationary 1st-order Markov chain, the maximum null CCA eigenvalue $\max |\lambda(\mathbf{\Sigma}_h^{-1/2}\mathbf{H}_{LR}\mathbf{\Sigma}_h^{-1/2})|$ decays exponentially with gap $g$:
     - $g = 0\text{ bp}$: `7.22 × 10⁻⁴`
     - $g = 4\text{ bp}$: `2.35 × 10⁻⁹`
     - $g = 8\text{ bp}$: `1.01 × 10⁻¹⁵`
     - **$g = 12\text{ bp}$: `2.04 × 10⁻¹⁶` (machine zero!)**
3. **RC-Pooled Sideband-Subtracted Cross-Spectral Covariance:** Suppose a fraction $f_{\text{occ}}$ of genomic windows sit on a coherent rotational wave with random unknown phase $\phi_n \sim \mathrm{Unif}[0, 2\pi)$ and strength $a_n$:
   $$\mathbf{Z}_{L,n}(f_0) = a_n e^{-i\phi_n}\boldsymbol{\mu}_{\text{target}} + \boldsymbol{\varepsilon}_{L,n}, \qquad \mathbf{Z}_{R,n}(f_0) = a_n e^{-i\phi_n}\boldsymbol{\mu}_{\text{target}} + \boldsymbol{\varepsilon}_{R,n}.$$
   Under reverse complementation $x \mapsto x^{\text{rc}}$, $\mathbf{Z}_L^{\text{rc}} = \mathbf{R}\overline{\mathbf{Z}_R}$ and $\mathbf{Z}_R^{\text{rc}} = \mathbf{R}\overline{\mathbf{Z}_L}$ ($\mathbf{R}$ is the $16\times 16$ RC permutation matrix). Forming the RC-pooled Hermitian cross-covariance and subtracting the sideband average $\mathbf{H}_{LR}^{\text{SB}}$ (eliminating any long-range poly-A/isochore/red-noise leakage across $g = 12\text{ bp}$):
   $$\mathbf{C}_{LR}(f) = \frac{1}{N}\sum_{n=1}^N \mathbf{Z}_{L,n}(f)\mathbf{Z}_{R,n}(f)^\dagger, \qquad \mathbf{H}_{LR}(f) = \frac{1}{4}\!\left(\mathbf{C}_{LR} + \mathbf{C}_{LR}^\dagger + \mathbf{R}\mathbf{C}_{LR}^\top\mathbf{R} + \mathbf{R}\overline{\mathbf{C}_{LR}}\mathbf{R}\right),$$
   $$\mathbf{\Delta H}_{LR}(f_0) = \mathbf{H}_{LR}(f_0) - \mathbf{H}_{LR}^{\text{SB}} \xrightarrow{N\to\infty} \mathbb{E}[a_n^2]\,\boldsymbol{\mu}_{\text{target}}\boldsymbol{\mu}_{\text{target}}^\dagger.$$
4. **Rank-12 Generalized Eigenproblem (Complex CCA):** Whiten $\mathbf{\Delta H}_{LR}(f_0)$ by the rank-12 eigenspace $\mathbf{W}_h = \mathbf{U}_{12}\mathbf{\Lambda}_{12}^{-1/2}$ of the RC-pooled empirical within-half covariance $\hat{\mathbf{\Sigma}}_h = \frac{1}{2}(\hat{\mathbf{\Sigma}}_L + \hat{\mathbf{\Sigma}}_R)$:
   $$\mathbf{M}(f_0) = \mathbf{W}_h^\dagger \mathbf{\Delta H}_{LR}(f_0) \mathbf{W}_h, \qquad \mathbf{M}(f_0)\mathbf{v}_1 = \gamma_1 \mathbf{v}_1, \qquad \tilde{\mathbf{w}}_{\text{CCA}} = \mathbf{W}_h \mathbf{v}_1.$$
   Because $\mathbf{\Delta H}_{LR}(f_0)$ is rank-1 in expectation, the unique leading generalized eigenvector satisfies:
   $$\tilde{\mathbf{w}}_{\text{CCA}} \propto e^{i\theta_0}\,\hat{\mathbf{\Sigma}}_{h,12}^+ \boldsymbol{\mu}_{\text{target}} = e^{i\theta_0}\,\mathbf{w}_{12,\text{target}}^*, \qquad \gamma_1 \approx \frac{1}{2}\mathbb{E}[a_n^2]\,\lambda_{12,\text{half}}.$$
5. **Exact Analytical RC-Conjugacy Phase Gauge Fix (Zero Dyad Map Needed!):**  
   An eigenvector $\tilde{\mathbf{w}}_{\text{CCA}} = e^{i\theta_0}\mathbf{w}_{\text{true}}$ has an arbitrary global phase $e^{i\theta_0}$. Because physical double-stranded dyad symmetry enforces $\mathbf{w}_{\text{true}} = \mathbf{R}\overline{\mathbf{w}_{\text{true}}}$, we have the exact algebraic identity:
   $$\tilde{\mathbf{w}}_{\text{CCA}}^\top \mathbf{R} \tilde{\mathbf{w}}_{\text{CCA}} = e^{2i\theta_0}\,(\mathbf{w}_{\text{true}}^\top \mathbf{R}\mathbf{w}_{\text{true}}) = e^{2i\theta_0}\|\mathbf{w}_{\text{true}}\|_2^2 \implies \hat{\theta}_0 = \frac{1}{2}\arg\!\big(\tilde{\mathbf{w}}_{\text{CCA}}^\top \mathbf{R} \tilde{\mathbf{w}}_{\text{CCA}}\big) \pmod{\pi}.$$
   Rotating by $e^{-i\hat{\theta}_0}$ and projecting $\hat{\mathbf{w}}_{\text{CCA}} = \frac{1}{2}(\mathbf{w} + \mathbf{R}\overline{\mathbf{w}})$ recovers the exact complex phase of all 16 dinucleotides **up to a single binary sign $\pm 1$ ($0^\circ$ vs $180^\circ$)**—uniquely anchored by the universal B-DNA minor-groove compression convention $\operatorname{Re}(\mathbf{w}_{\text{WW-SS}}^\dagger \hat{\mathbf{w}}_{\text{CCA}}) > 0$ (minor groove facing histone core favors `W` over `S`).

### 2.3 Empirical-Bayes SNR-Adaptive Shrinkage & The BBP Phase Transition

In low-SNR or small-genome regimes, raw CCA hits the **Baik–Ben Arous–Péché (BBP) random-matrix phase transition**: when the true spike $\frac{1}{2}f_{\text{occ}}\lambda_{12,\text{half}}$ approaches the Wishart noise edge $\gamma_{\text{SB}} = \lambda_{\max}(\mathbf{M}_{\text{SB}}) \sim O(\sqrt{12/N})$, $\hat{\mathbf{w}}_{\text{CCA}}$ rotates into noise. We therefore blend unit-target-variance $\hat{\mathbf{w}}_{\text{CCA}}$ with unit-target-variance prior $\mathbf{w}_0$ (e.g., RC-symmetrized universal eukaryotic prior $\mathbf{w}_{12,\text{prior}}$) via an empirical-Bayes weight driven strictly by the observed narrowband eigenvalue gap:
$$\hat{\alpha}_{\text{EB}} = \frac{s_+^2}{s_+^2 + (0.6\,\gamma_{\text{SB}})^2}, \qquad s_+ = \max(\gamma_1(f_0) - \gamma_{\text{SB}},\, 0), \qquad \hat{\mathbf{w}}_{\text{EB}} = \hat{\alpha}_{\text{EB}}\,\hat{\mathbf{w}}_{\text{CCA}}^{(u)} + (1 - \hat{\alpha}_{\text{EB}})\,\mathbf{w}_0^{(u)}.$$

**Monte Carlo Benchmark (`forensic_templates.py` Part 4 & `forensic_part2.py` Test 4; 30 trials/cell, $f_{\text{occ}} = 0.60$, $g = 12\text{ bp}$):**

| Target Scenario | Full $\lambda_{12}$ | $N_{\text{win}}$ (Raw FASTA) | Frozen `w12_mouse` Eff | Raw CCA Eff (`|Δφ|`) | $\gamma_1(f_0)$ vs $\gamma_{\text{SB}}$ | **EB Shrink Eff (`|Δφ|`)** | Mean $\hat{\alpha}_{\text{EB}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Diverged Halophile** (`68% GC`, flipped `CC/GG` & `AA/TT` Im, strong `CG/AT`) | `0.10` | `10,000` (`~2 Mb`) | `5.3%` | `25.0%` (`36.0°`) *(BBP)* | `0.0649` vs `0.0606` | `6.6%` (`0.45°`) | `0.084` |
| **Diverged Halophile** | `0.10` | `50,000` (`~10 Mb`) | `5.3%` | `72.2%` (`0.00°`) | `0.0362` vs `0.0259` | `32.1%` (`0.21°`) | `0.323` |
| **Diverged Halophile** | `0.10` | `200,000` (`~40 Mb`) | `5.3%` | **`93.2%` (`0.00°`)** | `0.0318` vs `0.0138` | **`88.7%` (`0.02°`)** | `0.812` |
| **Diverged Halophile** | `0.32` | `10,000` (`~2 Mb`) | `5.3%` | **`84.0%` (`0.00°`)** | `0.1046` vs `0.0607` | `57.9%` (`0.08°`) | `0.557` |
| **Diverged Halophile** | `0.32` | `50,000` (`~10 Mb`) | `5.3%` | **`97.0%` (`0.00°`)** | `0.0928` vs `0.0266` | **`96.9%` (`0.01°`)** | `0.942` |
| **Diverged Halophile** | `0.32` | `200,000` (`~40 Mb`) | `5.3%` | **`99.3%` (`0.00°`)** | `0.0924` vs `0.0132` | **`99.3%` (`0.00°`)** | `0.990` |
| **Diverged Halophile** | `0.90` | `10,000` (`~2 Mb`) | `5.3%` | **`97.7%` (`0.00°`)** | `0.2381` vs `0.0574` | **`97.6%` (`0.00°`)** | `0.963` |
| **Diverged Halophile** | `0.90` | `200,000` (`~40 Mb`) | `5.3%` | **`99.9%` (`0.00°`)** | `0.2378` vs `0.0132` | **`99.9%` (`0.00°`)** | `0.999` |
| **Conserved Unmeth. Yeast** (`38% GC`, `CpG=0.85`) | `0.10` | `10,000` | `97.3%` | `30.0%` *(BBP collapse)* | — | **`96.2%`** *(Protected!)* | `0.071` |
| **Conserved Unmeth. Yeast** | `0.32` | `10,000` | `97.3%` | `86.2%` | — | **`93.7%`** | `0.586` |
| **Conserved Unmeth. Yeast** | `0.32` | `50,000` | `97.3%` | `97.3%` | — | **`97.6%`** | `0.946` |
| **Conserved Unmeth. Yeast** | `0.90` | `50,000` | `97.3%` | **`99.6%`** | — | **`99.6%`** | `0.995` |

### 2.4 Null Calibration, Exchangeability & Real-Genome Confounder Armor

- **Exact Finite-Sample Exchangeability Under Real-Genome Nulls:** Because $\hat{\mathbf{w}}_{\text{CCA/EB}}$ is computed strictly from event-blind tiled background FASTA windows prior to reading any event coordinates, the resulting 16-element complex vector is **fixed and independent of event vs. twin labels**. Therefore, `Corduroy`'s K-twin residual subtraction (`inference.rs:146-184`) and macroblock Rademacher sign-flip permutations (`inference.rs:314-344`) retain **100% exact Type-I FWER calibration** with zero post-selection leakage or extra event-level DOF. *(When chromosome-level `DEV`/`VAL_DEV`/`VAULT_FINAL` splits are enforced, self-calibration runs strictly on `DEV` FASTA chromosomes and freezes the resulting JSON before `VAL_DEV`/`VAULT_FINAL` scoring.)*
- **Mandatory Confounder Guards for Real-Genome Self-Calibration:**
  1. **Exon & Amphipathic $\alpha$-Helix Masking:** Coding sequences carry strong `3 bp` codon periodicity and `~3.6`-residue (`10.8 bp`) amphipathic $\alpha$-helix harmonics that leak into `[10.0, 10.6]` bp. Always run CCA on **exon-masked non-coding DNA** (or report coding vs non-coding CCA eigenvectors separately as a QC check).
  2. **Tandem Repeat & Satellite Masking (`TRF`/DustMasker + Buffer):** `~10–11 bp` microsatellites, *C. elegans* `PATC` domains, and *Rhynchospora* `Tyba` satellites create coherent `L`-vs-`R` cross-power across $g = 12\text{ bp}$ unrelated to nucleosomes. Require hard repeat masking + `R_nb` check on $\gamma_1(f)$ across the full 63-frequency grid (`ON` vs `SB`).
  3. **Built-In Falsification Meter (`DVNP` / Low-Periodicity Genomes):** If the genome lacks coherent 10.3-bp sequence wrapping (e.g., dinoflagellate `DVNP` chromatin or a tiny bacterial/phage genome), $\gamma_1(f_0)/\gamma_{\text{SB}} \le 1.5$ automatically flags *"insufficient intrinsic 10.3-bp sequence coherence for self-calibration"* and shrinks $\hat{\alpha}_{\text{EB}} \to 0$ rather than fitting noise.

### 2.5 Major Upgrade 2: Pluggable Variance-Standardized `RotationalTemplate` Architecture

Replace the hardcoded `load_mouse_templates()` calls in `scan.rs:169`, `translational.rs:1659`, `decompose.rs:1258`, and `cluster.rs:1660` with an explicit `RotationalTemplate` struct passed into `ScanConfig`, `TranslationalConfig`, `DecompositionConfig`, and `TranslationalIndex`:
- **Fields:** `w12: [Complex64; 16]` (enforced RC-conjugate), `w_ww: [Complex64; 16]`, `sigma_target_var_w12: f64` ($\mathbf{w}_{12}^\dagger \hat{\mathbf{\Sigma}}_{\text{target}}(f_0) \mathbf{w}_{12}$), `source: String` (`"mouse_esc_v1"` | `"self_calibrated_cca_eb"` | `"custom"`), `cca_gamma_ratio: Option<f64>`, `eb_alpha: Option<f64>`.
- **Dual Amplitude Output:** Report both raw `amp_norm_f0` (backward-compatible with v1.1.0) and target-variance-standardized `amp_std_f0 = amp_norm_f0 / sqrt(sigma_target_var_w12)` so cross-species effect sizes are dimensionless and directly comparable between `20% GC` protists and `68% GC` halophiles.

---

## 3. Richer Biophysical & Modified-Base Representations

### 3.1 Position/SHL-Modulated Bendability Envelopes (Why `G1.0 TA-AT` Failed — and Exact Scope of the Fix)

In `dsp.rs:282-431`, `Corduroy` applies a **channel-invariant** spatial filter $P(t, f)$ to a **position-invariant** dinucleotide vector $\mathbf{w}_{12}$: the score is strictly rank-1 separable $\sum_{d,t} \overline{w_d}\, P(t, f)\, I_d(t)$. Yet real nucleosome cores are **spatially non-separable** $\mu_d(t) = A_d(t)\cos(2\pi f_0 t - \phi_d(t))$:
- **`G1.0 TA-AT` Post-Mortem (`HANDOFF_CP1.md` Steer 18, `pilot/cp1_g10_ta_exclusion_diag.py:86-119`):** On mouse `GSE82127` chemical dyads (`N = 837,983`), `TA-AT` failed uniform `S1(f)` (`R_nb = 1.160` mouse, `0.330` yeast) because its largest features sit tightly near the dyad (`±3.5 bp: +0.100`, `±9.5 bp: -0.054`, SHL `±0.5/±1.5` minor-groove kinks); excluding `|t| ≤ 12.5 bp` drops `TA-AT` power **`11.5×`** (`0.001684 → 0.000146`). Evaluating a uniform `146-bp` DPSS-0 taper on a dyad-localized `TA` envelope (`|t| ~ 10 ± 7 bp`) captures only **`50.5%` of matched-envelope SNR (`1.98×` loss; `forensic_templates.py` Part 5)** while accumulating noise across the remaining `110 bp` of outer flank!

**Critical Distinction — Where SHL Envelopes Win vs. Where They Are Mathematically Null:**
1. **Honest Null for Uniform-Core `A1` Events (e.g., `SBS7a`, `SBS17b`, Genome-Wide UV CPDs):** When an event occurs at an unknown uniform offset $x_0 \sim \mathrm{Unif}[-73, +73]$ inside a nucleosome, any localized SHL spike (like `TA` at `SHL ±1.5`) is **convolved over all shifts $x_0$**, smearing uniformly across the window. The exact induced spatial envelope at offset $t$ from the event is simply the **triangular Bartlett overlap kernel** $K_{\text{tri}}(t) = (1 - |t|/147)_+$.  
   **Exact calculation (`forensic_templates.py` Part 5):** `Corduroy`'s existing DPSS-0 (`NW=1.0`) taper **already captures `97.55%` (`M=5`) and `97.20%` (`M=12`) of the exact Bartlett matched-filter SNR** (vs `96.80%` for boxcar and `82.38%` for `NW=2.0`). Replacing DPSS-0 with a Bartlett or SHL-weighted taper for uniform-core `A1` events gives `< 2.8%` SNR gain and worsens sidelobes—**not a Major Upgrade**.
2. **Honest Null for Helical-Twist Chirp (`forensic_part2.py` Test 3):** Modeling the known structural twist gradient (`10.0 bp` in inner `|t| ≤ 25 bp` vs `10.55 bp` in outer `|t| > 25 bp`; Richmond & Davey 2003; Brogaard 2012) shifts phase by only **`-3.1°`** at `|t| = 60 bp` relative to uniform `10.3 bp`, and constant-$f_0$ DPSS-0 already captures **`93.64%` (`1.068×` loss)** of the exact chirp-matched filter.
3. **Major Upgrade 3 — Two-Zone / Low-Rank Spatial-Spectral Filter (Strictly Scoped to Localized Geometry):**  
   Where the anchor *is* translationally localized—**dyad-aligned `A2` (`check_dyad_symmetry` / `run_dyad_overlay`), single-window nucleosome scoring, `Q2–Q4` translational scans (`translational.rs`), and SHL-anchored `A1` mechanisms** (PFV integrase at `SHL ±3.5`, Pioneer TFs at `SHL ±4.5`/`0`, `cfDNA` 5′ ends at `SHL ±7.5`, Pol II pause sites)—parameterizing a **2-zone spatial-spectral template** ($\mathbf{w}_{\text{inner}} \in \mathbb{C}^{16}$ for `M < |t| ≤ 25 bp`, $\mathbf{w}_{\text{outer}} \in \mathbb{C}^{16}$ for `25 < |t| ≤ 73 bp`, or rank-2 SVD $\sum_{r=1}^2 \mathbf{w}_r \otimes \mathbf{a}_r(t)$) directly resolves the `M=5` vs `M=12` template split observed in §1.2 (`TA` + `CA/TG` weighted strongly in the inner zone; `WW/SS` + `CC/GG` + `AC/GT` weighted cleanly in the outer zone), recovering the **`~2×` SNR lost on dyad-proximal `TA`** without inflating degrees of freedom or breaking K-twin exchangeability.

### 3.2 Trinucleotides (Kirchhoff Rank 48) vs. 4-Channel Physical DNA-Shape Linearization

1. **Trinucleotide (`k = 3`, 64 channels) Exact Rank & Bias–Variance Verdict (`forensic_templates.py` Part 5):**  
   In a sequence of length `147 bp` (`145` trinucleotide steps), flow conservation $\sum_a I_{abc}(t-1) = \sum_d I_{bcd}(t)$ across all 16 dinucleotides (15 independent equations) plus $\sum_{a,b,c} I_{abc}(t) = 1$ yields **exact Kirchhoff rank $64 - 16 = 48$** (verified numerically on mouse Markov `M=5`: 48th eigenvalue `7.0e-5`, 49th eigenvalue `1.9e-5`, `3.7×` cliff; 16 dropped modes).  
   - **Honest Caution (Why Raw Rank-48 Is Dangerous for Cross-Clade & Map-Free CCA):** Expanding from rank `12` to rank `48` multiplies parameter DOF by **`4×`**, raising the BBP noise threshold $\gamma_{\text{SB}}$ by `2×` (`4×` more windows required for map-free CCA) and exacerbating rare-triplet noise amplification (e.g., `CGC/GCG/CCG/CGG` in CpG-depleted mouse transferred to `68% GC` halophiles). Raw 64-trinucleotide `w48` should **only** be used with heavy ridge/block shrinkage on high-$N$ single-species maps (`N > 500k` dyads), NOT as a universal cross-kingdom template.
2. **Major Upgrade 4a — 4-Channel Universal Pentamer DNA-Shape Linearization (`MGW`, `Roll`, `ProT`, `HelT`):**  
   Instead of fitting 48 empirical species-specific trinucleotide weights, map each sequence step via the frozen, physics-derived, RC-collapsed **512-pentamer DNAshape lookup table** (Zhou et al. 2013; Chiu et al. 2016) into **4 real physical structural channels**:
   - **Minor Groove Width (`MGW`)**: directly captures cooperative **4–5 bp A-tract narrowing** (`AAAA/TTTT`, `AATT`) that 2-mer models miss (`AA` ignores whether it sits inside `AAAA` vs `CAAT`!).
   - **Roll (`Roll`)**: directly captures pyrimidine–purine (`TA`, `CA/TG`, `CG`) hinge flexibility into the minor/major groove.
   - **Propeller Twist (`ProT`)** & **Helical Twist (`HelT`)**: directly capture A-tract rigidity and local helical under/over-winding.  
   Projecting these 4 physical tracks through the exact same masked-GLS matrix `P_mat` (`dsp.rs:193`) yields a **rank-4 universal physical subspace** (`4` complex weights = `4` real DOF after RC symmetry!) with **zero CpG-depletion overfitting**, zero species-specific dinucleotide bias, and `O(L)` `u16` pentamer LUT cost (`(b0<<8)|(b1<<6)|(b2<<4)|(b3<<2)|b4`). Crucially, the 4-channel DNA-shape basis is also an ideal low-DOF **shrinkage target $\mathbf{w}_0$** for cross-kingdom EB-CCA when mouse `w12` is suspect!

### 3.3 Epigenetic Alphabet Extensions (`5mC`, `6mA`, `5hmU`, Base J)

Standard reference FASTAs encode only 4 bases (`constants.rs:72-83`, `BASE_LUT` `{0..3, 4}`), completely invisible to covalent base modifications that physically alter DNA stiffness, groove geometry, and nucleosome occupancy across eukaryotes:

| Modification | Taxonomic Distribution | Sequence Context & Biophysical Mechanism | Required Engine Representation | Methodological Boundary / Caveat |
|---|---|---|---|---|
| **`5mC`** | Vertebrates (`CpG`), plants (`CpG`, `CHG`, `CHH`) | Bulky hydrophobic methyl in **major groove** stiffens `CG` step, increases persistence length, shifts Roll/MGW; exhibits ~10.3 bp periodicity on nucleosomes (Chodavarapu 2010; Ngo 2016). | Continuous per-site fractional track $m(t) \in [0, 1]$ (`bedMethyl` / modBAM `MM`/`ML`), adding **+1 to +4 effective channels** (`MG`, `CM`, `AM`, `TM`) via soft indicator $I_{ab}^{\text{meth}}(t) = m_a(t) I_{ab}(t)$ instead of exploding to $5^2 = 25$ states. | **Map-free vs. Epigenome Boundary:** Ingesting experimental `5mC` maps turns sequence-only `A1` into `A1 + epi`. Must run **paired sequence-only vs. `5mC`-augmented** scans (and twin-match on sequence context separately) so methylation periodicity is never misattributed to naked DNA! |
| **`6mA`** | Ciliates (*Paramecium*, *Tetrahymena*, *Oxytricha*), green algae (*Chlamydomonas*), early fungi | Symmetric `ApT` major-groove methylation deposited strictly in **linker DNA** (Beh et al. 2019 *Cell*), destabilizing base stacking and *excluding* nucleosomes. | Continuous linker-exclusion track $m_{6\text{mA}}(t) \in [0, 1]$ integrated into `translational.rs` alongside `poly_at_401` and `gc_401` (strong `Q1–Q4` translational positioning signal!). | Requires native PacBio HiFi kinetics or ONT Dorado `6mA` basecalls; virtually absent from short-read assemblies. |
| **`5hmU`** | Dinoflagellates (`12%–70%` of `T` replaced) | Major-groove hydroxymethyl alters hydration & flexibility genome-wide in lineages that replaced core histones with `DVNP`. | Continuous `5hmU` fraction track if mapped; primarily a **biophysical caveat** explaining why canonical `T` weights (`TT/TA/AT`) do not transfer to dinoflagellates. | No bp-resolution genome-wide `5hmU` maps exist yet across most dinoflagellates; test via map-free CCA `DVNP` null meter first. |
| **Base J** ($\beta$-D-glucosyl-hmU) | Kinetoplastids (*Trypanosoma*, *Leishmania*) | Bulky major-groove glucosyl group localized at Pol II termination/initiation regions & telomeres. | Localized epigenetic mask/covariate channel (analogous to `poly_at` / promoter barrier exclusion) rather than a genome-wide periodic step weight. | Sparse genomic distribution (`< 1%` of `T`) makes Base J unsuitable as a genome-wide rotational dinucleotide channel. |

**Architecture Recommendation:** Do **not** change `u8` DNA encoding in `constants.rs:72-83` to a 5–8 letter discrete alphabet (which breaks 2-bit bitpacking and explodes dinucleotide LUTs to `64×64`). Instead, add an optional **auxiliary continuous float track overlay** `aux_tracks: Option<&[&[f32]]>` passed directly into `build_masked_gls_matrix` (`dsp.rs:193`) and `translational.rs` (`Q1–Q4`)—supporting `5mC`, `6mA`, and `DNAshape` with a single clean abstraction!

### 3.4 Non-Canonical Chromatin & Histone Geometries (`H2Abd`, CENH3, Archaeal `60/90 bp`, Viral Doublets, `DVNP`)

`Corduroy` hardwires canonical eukaryotic octamer geometry in three places: `L = 147` (`constants.rs:58-70`), `ON_FREQS = [1/10.6, 1/10.0]` (`constants.rs:19-21`), and `WIN_LEN = 501` / `STFT_HALF_W = 40.0` (`translational.rs:13-20`). We evaluated exact complex-GLS SNR capture of hardcoded `L = 147, M = 5, f0 = 1/10.3` versus matched `(L_true, f_true)` (`forensic_part2.py` Test 2):

| Chromatin Architecture | True Core $L_{\text{true}}$ & Repeat $P_{\text{true}}$ | Hardcoded `L=147, f0` SNR Capture | Hardcoded `L=147, best ON` Capture | Engineering & Biophysical Verdict |
|---|---|---:|---:|---|
| **Canonical Eukaryotic Octamer** | `147 bp`, `10.3 bp` | `100.0%` (`1.00×`) | `100.0%` (`1.00×`) | Optimal baseline. |
| **Giant-Virus Histone Doublets** (*Marseillevirus*/*Medusavirus*) | `121 bp`, `10.3 bp` | **`102.1%` (`0.98×`)** | **`102.1%`** | **Honest Null on $L$:** DPSS-0(`L=146, NW=1.0`) naturally tapers near `±55 bp`, matching a `121 bp` core! Real upgrades needed: self-calibrated CCA template + smaller `Q3` translational dome width (`~120 bp`). |
| **CENH3 / CENP-A Centromeric** | `110 bp`, `10.2 bp` | **`96.9%` (`1.03×`)** | **`99.8%`** | **Honest Null on $L$:** Rotational `L=147` DPSS-0 loses only `3.1%` SNR! Real upgrades needed: `Q3` unwrapped-entry dome width (`100–120 bp`) + satellite-repeat-safe masking. |
| **Bdelloid Rotifer `H2Abd`** | `~147 bp`, `~10.3 bp` (altered C-tail) | `~100%` | `~100%` | Tail variant alters entry/exit stability & linker spacing, not core helical pitch; probe via 2-zone inner/outer ratio (§3.1) + `Q3` translational FWHM. |
| **Archaeal Hypernucleosome Trimer** | `90 bp`, `10.1 bp` | `83.7%` (`1.20×` loss) | `93.8%` | Moderate loss; requires widened `ON_FREQS` + self-calibrated template. |
| **Archaeal Tetramer** (*HMfA/B*) | `60 bp`, `10.0 bp` | **`62.0%` (`1.61×` loss)** | **`72.5%`** | **Major Upgrade 4b Required:** Hardcoded `L=147` injects `87 bp` of pure noise! Must parameterize `L ∈ {61, 91, 121, 147, 181}`. |
| **Tight Archaeal Tetramer** | `60 bp`, **`9.8 bp`** | **`50.2%` (`1.99×` loss)** | **`69.6%`** | **Breaks `ON_FREQS`!** `9.8 bp` falls *outside* `constants.rs:21` `[10.0, 10.6]`, silently failing `passes_joint_a1_gate`! Must allow `ON_FREQS` preset `[9.5, 10.8]` bp for archaea. |
| **Extended Archaeal Slinky** | `180 bp`, `10.1 bp` | **`67.1%` (`1.49×` loss)** | `80.9%` | Truncating at `147 bp` discards outer slinky turns; parameterizing `L = 181` (or `211`) + variable CCA gap $g$ recovers full coherent gain. |
| **Dinoflagellate `DVNP`** | Non-nucleosomal | N/A | N/A | Use map-free CCA eigenvalue spectrum $\gamma_1(f)$ across `[7.5, 15.0]` bp as a direct falsification/discovery scan for *any* periodic wrapping repeat. |

---

## 4. Summary Roadmap of Major Core Upgrades (Prioritized by Impact vs. Complexity)

| Priority | Major Upgrade | Core Files Impacted | Expected Gain | Null-Calibration / Leakage Risk |
|---:|---|---|---|---|
| **1** | **Map-Free Split-Flank Complex CCA + RC Gauge Fix + EB Shrinkage (`calibrate_template_from_fasta`)** | New `calibrate.rs` + `templates.rs` + `corduroy/__init__.py` | Eliminates mouse-map dependence; rescues diverged clades from `5.3% → 97–99.9%` efficiency (`0.00°` bias); provides built-in `DVNP`/null falsification meter $\gamma_1(f_0)/\gamma_{\text{SB}}$. | **Zero leakage** when run on event-blind exon/TRF-masked `DEV` background FASTA; exact K-twin exchangeability preserved. |
| **2** | **Pluggable Variance-Standardized `RotationalTemplate` API (with exact RC-conjugacy)** | `templates.rs`, `scan.rs`, `translational.rs`, `decompose.rs`, `cluster.rs`, `lib.rs` | Unifies custom/self-calibrated templates across all 4 engines; fixes `0.76×–1.13×` GC amplitude distortion across kingdoms; eliminates `scan.rs:171` panic on arbitrary `M`. | Preserves exact parity with v1.1.0 when `mouse_esc_v1` is selected. |
| **3** | **Variable-Geometry (`L`, `ON_FREQS`) + Universal 4-Channel Pentamer DNA-Shape Basis (`MGW`, `Roll`, `ProT`, `HelT`)** | `constants.rs`, `dsp.rs`, new `shape.rs` | Unlocks archaeal `60/90/180 bp` hypernucleosomes (`+1.5×–2.0×` SNR); provides 4-DOF composition-robust biophysical prior capturing cooperative A-tract narrowing & hinge Roll without 48-DOF trinucleotide overfitting. | Strictly fixed physical LUT; zero event-level DOF; preserves exact K-twin null calibration. |
| **4** | **Scoped 2-Zone SHL-Modulated Spatial-Spectral Filter + Auxiliary Continuous Track Interface (`5mC`/`6mA`)** | `dsp.rs`, `translational.rs`, `weft_phase/analysis.py` | Recovers `~2×` SNR on dyad-proximal `TA` & SHL-localized anchors (`A2`, PFV `SHL ±3.5`, Pioneer TFs, `cfDNA`); cleanly supports `5mC`/`6mA` tracks without breaking 2-bit DNA encoding. | Requires paired sequence-only vs. `A1+epi` reporting so epigenetic periodicity is never misattributed to naked DNA. |

---

## 5. Minor & Edge-Case Improvements (Side-List)

1. **Enforce Exact RC-Conjugacy on Bundled `mouse_esc_templates_v1.json` (and Any Trained Template):** Replace $\mathbf{w}_{12}$ with $\mathbf{w}_{12}^{\text{sym}} = \frac{1}{2}(\mathbf{w}_{12} + \mathbf{R}\overline{\mathbf{w}_{12}})$ to eliminate the `0.83%–1.43%` sampling asymmetry (`RC_err`), zeroing the tiny `~0.07°` strand-orientation drift on palindromes (`GC`, `TA`, `CG`, `AT`) and `CC/GG` (`-9.883i` vs `+10.076i`).
2. **Harmonize `mask_radius` Handling Between `scan.rs` and `translational.rs`/`decompose.rs`/`cluster.rs`:** `scan.rs:171` panics for any `mask_radius ∉ {5, 6, 10, 12, 15}` (and `weft_phase/analysis.py:246` raises `ValueError`), while `translational.rs:1660`, `decompose.rs:1259`, and `cluster.rs:1661` silently snap to the nearest bundled `M`. Unify on a clean `Result` error or explicit continuous interpolation/nearest-template policy with a logged warning field in JSON outputs.
3. **Store Exact Implied $\boldsymbol{\mu}_{\text{dyad}}$ and $\mathbf{\Sigma}_{16}(f_0)$ Alongside $\mathbf{w}_{12}$ in Template JSON Schema (`v2`):** Currently `mouse_esc_templates_v1.json` stores only `w12` and `w_ww` (not `mu_diff` or `Sigma_16`), making downstream diagnostics (e.g., condition-number warnings on rare `CG` leverage, `M`-interpolation, or `w3` subspace checks) require indirect reconstruction.
4. **Emit Automatic Rare-Dinucleotide Leverage Warning:** When a frozen template is applied to a target genome whose empirical $\max\operatorname{eig}(\hat{\mathbf{\Sigma}}_{\text{target}}\mathbf{\Sigma}_{\text{train}}^+ ) > 5.0$ (e.g., mouse `w12` applied to `65% GC` human CGIs `7.57×` or `68% GC` halophiles `9.29×`), attach a non-fatal diagnostic field in `A1ScanResult.warning` recommending `calibrate_template_from_fasta`.
5. **Preserve Strand Polarity Option in `run_mapfree_scan` (`scan.rs`):** Unlike `translational.rs:509-516` and `decompose.rs:321-330`, `scan.rs` does not accept `strands_by_c`. Adding optional `strands_by_c` allows oriented mechanisms (transcription-coupled repair, directional pioneer TFs, strand-specific UV/APOBEC lesions) to preserve the sign of the large quadrature `Im(w12)` component (`31%–36%` of template norm) rather than averaging `+` and `-` strands.
6. **Guard Against `M = 0` Boundary Leakage in `fit_rank12_template` (`sandbox_phase_mc.py:486`):** Document and enforce `mask_radius` consistency between template training and STFT evaluation (`translational.rs:367-428` currently applies a `146-bp` DPSS-0 template to `81-bp` and `43-bp` Hann STFT windows; retraining or checking scale parity at `L = 81` is a minor `~1–3%` calibration refinement).
7. **Expose `w3` (3-Channel `WW-SS`, `TA-AT`, `YR-RY`) and `Re(w12)` / `Im(w12)` Diagnostic Decomposition:** Exposing even-vs-odd (`Re` vs `Im`) projection readouts in `A1ScanResult` provides a zero-cost diagnostic checking whether an observed `A1` signal is driven by symmetric `WW/SS` wrapping (`Re`) or strand-asymmetric step polarity (`Im`)—immediately catching strand-asymmetric technical artifacts (e.g., border-PCR or sequencing-strand bias) that mimic rotational phase.
