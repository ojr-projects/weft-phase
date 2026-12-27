# Core Method Investigation 03: Local `K`-Twins Matching Theory, Exchangeability, Strand/Frame/Context Conditioning & Causal Estimands

**Track:** `weft-phase` / `Corduroy` v1.1.0 (`Batch 1, Category 3 of 7`)  
**Scope:** Control-matching theory, graph exchangeability, arbitrary-`k`/strand/stratum/frame indexing, high-dimensional motif confounding, shared-twin covariance, and formal separation of causal estimands.  
**Data Governance:** Zero edits to `rust/`, `weft_phase/`, or `splits/`; zero reads of held-out (`VAL_DEV`/`VAULT_FINAL`) data; zero CRISPR analyses. All quantitative proofs below use purely synthetic/Markov sequence simulations executed against frozen `weft_phase.dsp` kernels.

---

## Executive Summary & Major-Upgrade Matrix

`Corduroy`'s map-free power rests on its local `K`-twins control-matching engine (`rust/corduroy-core/src/matching.rs`), which cancels genomic composition and regional nucleosome-occupancy gradients without needing a target-species physical dyad map. A deep theoretical, code-level, and simulation audit reveals **four major structural defects** in the current v1.1.0 matching and estimand layer—each of which either breaks null calibration under realistic genomic geometry or forced every downstream discovery track (`Astra`, `Rotational Origin`, `Tree-of-Life` Exp A/B/C2) to bypass `corduroy.run_mapfree_scan`:

| # | Core Bottleneck (Current v1.1.0 Code) | Verified Failure Mode / Quantitative Evidence | Proposed Major Upgrade |
|---|---|---|---|
| **1** | **Unweighted `sample_k_twins` still used in `A1` (`scan.rs:135`, `analysis.py:133`)** while `translational.rs:1696`, `decompose.rs:1392`, and `cluster.rs:1689` use MH degree-weighted `sample_k_twins_mh` (`matching.rs:417`). | Degree asymmetry at `win_ok` mask boundaries and GC ramps induces exact nonzero expectation $\mathbb{E}[\Delta_{\text{unw}}] \neq 0$: **Sim 1C** on actual 147-bp masked GLS (`M=5` DPSS) near boundary-phased mask edges yields **`FPR = 0.397`** (`8×` inflation) for complex `Re(z_f0)` and **`FPR = 0.817`** for `|z_f0|^2`; **Sim 1A/1B** yield `FPR = 0.227–0.307`. | Replace unweighted `sample_k_twins` in `scan.rs`/`inference.rs` with a unified **Symmetric Edge-Kernel** matcher (`EdgeWeightMode`), defaulting to **Symmetric Harmonic** $e(p,q)=2/(d_p+d_q)$ (exact zero bias, higher `meanW` and Kish $N_{\text{eff}}$ than MH at identical $O(1)$ cost) alongside MH and optional regularized Sinkhorn for smooth dense ramps. |
| **2** | **Hardcoded unoriented `2-mer`/`3-mer` `i16` index (`matching.rs:183-257`)**, zero `strands_by_c` in `scan.rs`, same-strand-only matching in `translational.rs:1810`, zero stratum/frame keys, and silent `n_unmatchable` dropping (`matching.rs:351,555`). | Omitting `-`-strand reverse-complementation conjugates $z_-(f) \mapsto \overline{z_+(f)}$ and collapses a planted `+90°` (`Im z`) signal on mixed `±` `RCCA` from **`SNR = 64.11` to `0.90`** (**Sim 2**). Silent `n_unmatchable` dropping selectively eliminates ~50% of non-CpG-island `CpG` 3-mers in `±[200, 500]` bp. | Build `StratifiedKmerIndex` with `u64` 2-bit rolling encoding (`k <= 24`, asymmetric anchor offsets `(a, b)` unified across integer/half-integer centers), `StrandMode::{Unoriented, SameStrand, BothStrandsOriented}`, composite `(motif_u64, stratum_u16)` keys (compartment + codon reading frame), and a **Symmetric-Union Multi-Radius Ladder** eliminating dropout without breaking reversibility. |
| **3** | **Exact-match curse of dimensionality (`k = 5..9`) & unaccounted shared-twin / cross-donor covariance (`inference.rs:147,312`, `scan.rs:243`, `decompose.rs:1537`).** | Exact `7-mer` matching in `±[200, 1500]` bp loses **`90.9%`** (same-strand) / **`82.6%`** (both-strand) of events (`k=9`: `98.8%–99.4%` loss; collapsed `Pillar 2` to 48 pairs). Under localized/recurrent hotspots, 1-way donor clustering (`scan.rs:243`, `use_groups=true`) inflates `FPR` to **`0.145–0.343`** (**Sim 4B**). | Introduce **Doubly-Robust Rate-Weighted Metropolis-Hastings + Cross-Fitted FWL (`DR-RW-MH`)** on dense core pools (proving exact rate cancellation in $R(p)/R(q)$, exposing the **Bernoulli/Thinning Saturation Trap** where naive `RW-MH` hits `FPR = 0.920`, and showing `DR-RW-MH` holds `FPR = 0.032–0.044` at `100%` retention!). Add sparse linear-operator twin-reuse VIF diagnostics, lag-1 block-boundary covariance, and **two-way CGM `(donor + block)`** inference. |
| **4** | **Conflated estimand API:** `Corduroy` only exposes twin-subtracted rate-preference scans (`d_flank`), lacking native support for conditional choice, intrinsic sequence-order $Q_f(X)$, and allelic order flux $J(\mu)$. | Uniform CpG loss on a periodic genome has **`d_flank = 0.00000`** yet destroys order (**`J_0 = -1.898`**); conversely, phase-protected CpG loss yields **`d_flank = -2.523`** and net restoration **`J_1 = +3.174`** (**Sim 5**). Conflating rate bias with order erosion breaks evolutionary inference (`ROTATIONAL_ORIGIN_PLAN.md` §2.1). | Refactor core outputs around a **4-Estimand Causal Taxonomy** (`ExcessPhaseRate`, `ConditionalChoice`, `SequenceOrderFlux`, `InteractionContrast`) with explicit `CallableDenominator` tracking, built-in `WW-SS` zero-identity guards for conservative transversions, and joint ancestral-haplotype recomputation hooks. |

Minor code and edge-case improvements (8 verified items) are isolated in **Section 5**.

---

## 1. Unweighted `sample_k_twins` vs. MH Degree-Weighted `sample_k_twins_mh` vs. Graph-Balanced Matching

### 1.1 Exact Codebase Audit: Split-Brain Between `scan.rs` (`A1`) and `translational.rs`/`decompose.rs`/`cluster.rs`

`rust/corduroy-core/src/matching.rs` implements **two** distinct local-band matching functions on `LocalKmerIndex`, but the crate applies them inconsistently:

- **Unweighted `sample_k_twins` (`matching.rs:260-372`)** — called by **`scan.rs:135`** (`collect_local_pools` $\to$ `run_single_a1_core` $\to$ `run_mapfree_scan_core`) and mirrored in Python **`weft_phase/analysis.py:133-169`** (`_extract_local_twin_pools`). For each matched event $p_i$, it draws $K_{\text{eff},i} = \min(K, \deg(p_i))$ twins uniformly without replacement from $N(p_i) = \{q \in V_c : d_{\min} \le |p_i - q| \le d_{\max}\}$ and forms the unweighted residual in `inference.rs:155,180-181`:
  $$\Delta_{\text{unw}, i} = z(p_i) - \frac{1}{K_{\text{eff},i}} \sum_{j=1}^{K_{\text{eff},i}} z(q_{ij}).$$
- **Metropolis–Hastings degree-weighted `sample_k_twins_mh` (`matching.rs:417-587`)** — called by **`translational.rs:1696`**, **`decompose.rs:1392`**, and **`cluster.rs:1689`**. It weights each twin by $w_{ij} = \min(1, \deg(p_i)/\deg(q_{ij})) / K_{\text{eff},i}$ and assigns the event total weight $W_i = \text{ev\_weight\_sum}[i] = \sum_j w_{ij} \le 1$, forming:
  $$\Delta_{\text{MH}, i} = W_i \, g(p_i) - \sum_{j=1}^{K_{\text{eff},i}} w_{ij} \, g(q_{ij}), \qquad \hat{\theta}_{\text{MH}} = \frac{\sum_i \Delta_{\text{MH}, i}}{\sum_i W_i}.$$

Thus, **`A1` rotational phasing (`run_mapfree_scan`) has never received the MH boundary/ramp calibration fix already deployed in `translational.rs` and `decompose.rs`.**

### 1.2 Exact Graph-Theoretic Proof of Unweighted Bias at Mask Boundaries & GC Ramps

Fix a motif bucket $c$ on a chromosome and define the undirected local-band graph $G_c = (V_c, E_c)$ where $V_c$ is the set of all valid (`win_ok != 0`) occurrences of motif $c$, $\{p, q\} \in E_c \iff d_{\min} \le |p - q| \le d_{\max}$, and $V_c^+ = \{p \in V_c : \deg(p) \ge 1\}$ is the matchable subset. Consider any deterministic per-position feature $g(p) \in \mathbb{R}$ or $\mathbb{C}$ (e.g., complex GLS projection $z(p, f_0)$, incoherent power $|z(p, f_0)|^2$, or local GC fraction) under a strictly uniform null $P \sim \mathrm{Unif}(V_c^+)$:

1. **Exact Unweighted Bias Identity:** By linearity over uniform without-replacement draws from $N(p)$,
   $$\mathbb{E}[\Delta_{\text{unw}}(P)] = \frac{1}{|V_c^+|} \sum_{p \in V_c^+} \left( g(p) - \frac{1}{\deg(p)} \sum_{q \in N(p)} g(q) \right) = \frac{1}{|V_c^+|} \sum_{q \in V_c^+} g(q) \, \underbrace{\left( 1 - \sum_{p \in N(q)} \frac{1}{\deg(p)} \right)}_{\beta_{\text{unw}}(q)}.$$
   Whenever $\deg(p)$ varies spatially across $G_c$, $\beta_{\text{unw}}(q) \neq 0$:
   - **Mask Boundaries (`win_ok` gaps, RepeatMasker edges, exon/intron borders):** A boundary site $q$ within $d_{\max}$ of a masked gap has neighbors only on the interior side ($\deg(q) \approx \frac{1}{2}\deg_{\text{int}}$), whereas its neighbors $p \in N(q)$ sit in the interior with higher degree ($\deg(p) > \deg(q)$). Hence $\sum_{p \in N(q)} 1/\deg(p) < 1 \implies \beta_{\text{unw}}(q) > 0$ at boundaries and $\beta_{\text{unw}}(q) < 0$ in the adjacent interior. Unweighted `sample_k_twins` systematically **contrasts boundary sites against interior sites**, injecting a nonzero bias whenever $g(q)$ varies with distance to a mask edge (including complex `Re(z)` near boundary-phased nucleosomes or GC cliffs, and $|z|^2$!).
   - **Local GC / Motif-Density Ramps (Isochores & CpG-Island Borders):** Suppose local motif density follows a smooth gradient $\rho(x) = \rho_0 + \alpha x$ and feature $g(x) = g_0 + \gamma x$. Integrating over the symmetric band $u \in [-d_{\max}, -d_{\min}] \cup [d_{\min}, d_{\max}]$ yields a strictly nonzero **uphill twin drift**:
     $$\mathbb{E}[Q - p \mid p] = \frac{\int_{d_{\min}}^{d_{\max}} u[\rho(p+u)-\rho(p-u)]\,du}{\int_{d_{\min}}^{d_{\max}} [\rho(p+u)+\rho(p-u)]\,du} = +\frac{\alpha}{\rho(p)} \cdot \frac{d_{\max}^2 + d_{\min} d_{\max} + d_{\min}^2}{3}.$$
     Hence $\mathbb{E}[g(P) - g(Q)] \approx -\alpha\gamma\,\sigma_d^2 / \rho \neq 0$. Crucially, this bias scales **quadratically** with $d_{\max}$: when `scan.rs:354-376` triggers `band_fallback` from `[200, 500]` bp to `[200, 1500]` bp, $\sigma_d^2 = (d_{\max}^2 + d_{\min}d_{\max} + d_{\min}^2)/3$ jumps by **`6.64×`** ($3.90\times 10^5 \to 2.59\times 10^6\text{ bp}^2$).

2. **General Symmetric Edge-Kernel Theorem (Unifying MH, Harmonic, and Damped Sinkhorn):**
   For **any** symmetric non-negative edge kernel $e(p, q) = e(q, p) \ge 0$ defined on $E_c$, assign sampled twin $q_{ij} \in N(p_i)$ the weight $w_{ij} = \frac{\deg(p_i)}{K_{\text{eff},i}} e(p_i, q_{ij})$ and event weight $W_i = \sum_{j=1}^{K_{\text{eff},i}} w_{ij}$. Then under $P \sim \mathrm{Unif}(V_c^+)$:
   $$\mathbb{E}\!\left[W_P g(P) - \sum_{j=1}^{K_{\text{eff}}(P)} w_{Pj} g(Q_j)\right] = \frac{1}{|V_c^+|} \sum_{\{p, q\} \in E_c} e(p, q) \Big([g(p) - g(q)] + [g(q) - g(p)]\Big) \equiv 0$$
   **to machine precision**, for *any* graph $G_c$, *any* mask geometry, *any* GC ramp, and *any* complex or scalar feature $g$. Moreover, under a spatially varying event intensity $\lambda(p)$,
   $$\mathbb{E}[\Delta_e] = \frac{1}{\sum_r \lambda(r)} \sum_{\{p, q\} \in E_c} e(p, q) [\lambda(p) - \lambda(q)] [g(p) - g(q)],$$
   so any symmetric kernel remains exactly unbiased whenever $\lambda(p)$ is locally constant across $N(p)$—even across hard `win_ok` mask boundaries where $\deg(p)$ drops by $2\times$.

3. **Comparing Four Symmetric Kernels & the Sinkhorn–Knopp Total-Support Caveat:**
   - **Metropolis–Hastings (`MH`):** $e_{\text{MH}}(p, q) = \frac{1}{\max(d_p, d_q)}$, giving $w_{ij} = \min(1, d_p/d_q)/K_{\text{eff}}$ and $W_p \le 1$. By Peskun's optimality theorem, MH maximizes $W_p$ subject to $e(p,q) \le \min(1/d_p, 1/d_q)$, never explodes weights, and requires only local degrees—but downweights low-degree boundary vertices ($W_p < 1$), reducing Kish $N_{\text{eff}}$ and shifting the estimand under heterogeneous treatment effects $\tau(p)$ from $\mathbb{E}[\tau(P)]$ to $\mathbb{E}[W_P \tau(P)]/\mathbb{E}[W_P]$.
   - **Symmetric Harmonic (`Harmonic`):** $e_{\text{harm}}(p, q) = \frac{2}{d_p + d_q}$, giving $w_{ij} = \frac{2 d_p}{d_p + d_q}/K_{\text{eff}}$. Still purely $O(1)$ local (zero graph iterations!), bounded in $(0, 2/K_{\text{eff}})$ (impossible to explode!), and centers $W_p$ much closer to $1.0$ than MH because interior-to-boundary edges receive $2 d_p/(d_p+d_q) > 1$ while boundary-to-interior edges receive $2 d_p/(d_p+d_q) > d_p/d_q$ (always strictly larger than MH!).
   - **Damped / Capped Sinkhorn (`Sinkhorn-t`):** Finds vertex potentials $s_p > 0$ via $t$ passes of $s_p^{(k+1)} = \mathrm{clip}\!\left(1 / \sum_{q \in N(p)} s_q^{(k)},\ s_{\min},\ s_{\max}\right)$ and sets $e_{\text{Sink}}(p,q) = s_p s_q$. Because $e_{\text{Sink}}(p, q) = s_p s_q$ is **identically symmetric after any finite iteration $t$ and under any cap $[s_{\min}, s_{\max}]$**, exact zero bias holds even without convergence! **Crucial mathematical caveat (Brualdi / Sinkhorn–Knopp Theorem):** A symmetric nonnegative adjacency matrix $A$ admits a doubly-stochastic scaling ($\sum_q s_p s_q A_{pq} = 1\ \forall p$) **if and only if $A$ has total support** (every edge lies in a fractional perfect matching). On sparse, fragmented 1D masked genomes containing star subgraphs $K_{1,m}$ (one interior vertex linked to $m \ge 2$ boundary vertices with no edges among themselves), unregularized Sinkhorn diverges ($s_{\text{leaf}} \to \infty$, $s_{\text{hub}} \to 0$), inflating variance and degrading Kish $N_{\text{eff}}$.

### 1.3 Synthetic Simulation Proof (Sim 1A, 1B, 1C)

We verified all five estimators on three synthetic null benchmarks (300 Monte Carlo replicates each, $K = 8$ twins, uniform null draws from $V_c^+$; exact population bias computed over the full edge list $E_c$):
- **Sim 1A (Mask-Boundary Islands):** $L = 1.1\text{ Mb}$ of alternating `600 bp` valid islands and `500 bp` RepeatMasker-like gaps, motif density $0.025/\text{bp}$, band `[200, 500]` bp, edge-decaying feature $g(p) = 0.5 e^{-d_{\text{edge}}/120} + \mathcal{N}(0, 1)$, heterogeneous effect $\tau(p) = 0.3 + 0.7(1 - e^{-d_{\text{edge}}/120})$, $N_{\text{ev}} = 3,000$.
- **Sim 1B (Smooth GC / Motif Ramp):** $L = 1.2\text{ Mb}$ with 6 kb sinusoidal GC wave creating a `5×` motif-density contrast ($\rho(x) = 0.015 e^{0.8\sin(2\pi x/6000)}$), band `[200, 1500]` bp, $g(p) = 0.4\sin + \mathcal{N}(0, 1)$, $\tau(p) = 0.5 + 0.3\sin$, $N_{\text{ev}} = 3,000$.
- **Sim 1C (Actual 147-bp Masked GLS `M=5 DPSS` Complex `z(f0)` on Boundary-Phased Mask Islands):** 3,000 valid `600 bp` islands bordered by `400 bp` masked gaps (`win_ok` valid on inner `454 bp`), with boundary-locked `10.3 bp` WW/SS modulation decaying over `150 bp` from each mask edge (`N_valid_AAA = 16,912`, band `[200, 400]` bp, $N_{\text{ev}} = 2,500$ uniform `AAA` Poisson draws, 10-kb block SE matching `scan.rs`).

| Benchmark & Feature | Method | Exact Pop. Bias | MC Mean | MC SD | `FPR` ($\alpha=0.05$) | Mean $W_i$ | Kish $N_{\text{eff}}/N$ | Het. $\tau$ Rel. Bias |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **1A: Mask Islands** | `unweighted` | `-0.02604` | `-0.02606` | `0.01828` | **`0.227`** | `1.000` | `1.000` | `0.0%` |
| (`[200, 500]` bp) | `mh` | `+0.00000` | `+0.00009` | `0.01901` | `0.033` | `0.759` | `0.907` | `-3.1%` |
| | `harmonic` | `-0.00000` | `+0.00010` | `0.01902` | `0.033` | **`0.910`** | **`0.920`** | `-3.1%` |
| | `sinkhorn3` | `+0.00000` | `+0.00020` | `0.01917` | `0.040` | **`0.997`** | **`0.946`** | **`-1.6%`** |
| | `sinkhorn10` | `+0.00000` | `+0.00019` | `0.01975` | `0.033` | `1.064` | `0.902` | `-1.4%` |
| **1B: GC/Motif Ramp** | `unweighted` | `-0.02920` | `-0.02934` | `0.01908` | **`0.307`** | `1.000` | `1.000` | `0.0%` |
| (`[200, 1500]` bp) | `mh` | `-0.00000` | `-0.00018` | `0.01911` | `0.037` | `0.895` | `0.986` | `+3.1%` |
| | `harmonic` | `+0.00000` | `-0.00020` | `0.01907` | `0.047` | **`0.980`** | **`0.992`** | `+2.1%` |
| | `sinkhorn3` | `+0.00000` | `-0.00033` | `0.01914` | `0.043` | **`1.011`** | **`1.000`** | **`-0.3%`** |
| | `sinkhorn10` | `-0.00000` | `-0.00035` | `0.01911` | `0.043` | `0.989` | `1.000` | `0.0%` |
| **1C: Masked GLS `Re(z_f0)`** | `unweighted` | **`+0.20116`** | `+0.19375` | `0.10884` | **`0.397`** | `1.000` | `1.000` | — |
| (Actual `A1` complex) | `mh` | `-4.16e-18` | `-0.00830` | `0.11825` | **`0.057`** | `0.639` | `0.797` | — |
| | `harmonic` | `-7.18e-18` | `-0.00756` | **`0.11649`** | **`0.040`** | **`0.813`** | **`0.820`** | — |
| **1C: Masked GLS `|z_f0|^2`** | `unweighted` | **`-3.04307`** | `-2.97700` | `0.92093` | **`0.817`** | `1.000` | `1.000` | — |
| (Incoherent power) | `mh` | `-3.33e-17` | `+0.09055` | `1.00322` | **`0.030`** | `0.639` | `0.797` | — |
| | `harmonic` | `+5.84e-17` | `+0.08519` | **`0.98282`** | **`0.027`** | **`0.813`** | **`0.820`** | — |

*(Note: On sparse fragmented graph 1C, unregularized `sinkhorn3`/`sinkhorn10` confirmed the Brualdi star-subgraph degradation—Kish $N_{\text{eff}}/N$ dropped from `0.797` [MH] and `0.820` [Harmonic] down to `0.709` [`sinkhorn3`] and `0.683` [`sinkhorn10`], raising MC SD by `+11%`–`+16%`.)*

### 1.4 Recommendation for Pillar 1
1. **Immediately upgrade `scan.rs` (`A1`) and `weft_phase/analysis.py` from unweighted `sample_k_twins` to weighted symmetric-kernel matching** (passing `ev_weight_sum` and `flat_weights` into `inference.rs:aggregate_macroblocks_from_matched`, normalizing by $\sum_b W_b$ in `summarize_channel`, and replacing `n_events` with `n_eff` exactly as `translational.rs:1719` and `decompose.rs:1555` already do).
2. **Adopt `SymmetricHarmonic` ($w_{ij} = \frac{2 d_p}{d_p + d_q}/K_{\text{eff}}$) as the default edge kernel** (with `MetropolisHastings` retained as a backward-compatible flag and `DampedSinkhorn(n_iter=3, s_clip=[0.2, 5.0])` offered as an opt-in mode for smooth dense-ramp sensitivity checks). `SymmetricHarmonic` achieves **exact machine-zero bias**, **strictly higher `meanW` and Kish $N_{\text{eff}}$** than MH across all three benchmarks, **zero star-subgraph instability**, and **$O(1)$ local computation** using a precomputed two-pointer `deg: Vec<u32>` array.

---

## 2. Breaking Hardcoded Unoriented `2-mer`/`3-mer` Limits in `LocalKmerIndex`

### 2.1 Exact Inventory of Current Limits
1. **Hardcoded `k ∈ {2, 3}` and `i16` overflow:** `LocalKmerIndex::build` (`matching.rs:187-194`) hardcodes `k_mer = if is_half { 2 } else { 3 }`, dense `offsets` of size `4^k + 1`, and `codes: Vec<i16>` (which overflows at $k = 8$ since $4^8 = 65,536 > 32,767$). Python `weft_phase/analysis.py:106-169` mirrors the exact same `k2`/`k3` `int16` hardcoding.
2. **Zero strand orientation in `A1` (`scan.rs` / `dsp.rs`):** `run_mapfree_scan_core` (`scan.rs:498-587`) and `proj_gls_batch_flat` (`dsp.rs:359-431`) accept no `strands_by_c` argument and always read forward `+`-strand windows.
3. **Same-strand-only matching in `translational.rs` / `decompose.rs` / `cluster.rs`:** Although `TranslationalCorpus` accepts `strands_by_c` (`translational.rs:1543`), `LocalKmerIndex::build` (`translational.rs:1519`) still indexes only forward `+`-strand 3-mers, and the twin loop (`translational.rs:1810`, `decompose.rs:1501`, `cluster.rs:1722`) applies the *event's* strand `s_ev` to every twin. Thus a `+`-strand `5'-ATG-3'` event can never match a `-`-strand `5'-CAT-3'` twin (which reverse-complements to `5'-ATG-3'`), **halving the local twin pool** and doubling unmatchable attrition for $k \ge 4$.
4. **Zero compartment/annotation-stratum or reading-frame conditioning:** `LocalKmerIndex::build` only accepts a binary `win_ok: &[u8]`, making it impossible to force twins to stay inside the same annotation stratum (`exon` / `intron` / `intergenic` / `ATAC peak`) or same coding frame (`(q - p) % 3 == 0` within the same transcriptional strand—required by `FINAL_EXPERIMENTS_LEDGER.md` Cal `C2` introners, Exp `B` coding IESs, and `Rotational Origin` coding exons).
5. **Silent `n_unmatchable` selection bias:** Events with `nt == 0` are silently dropped (`matching.rs:305,351,455,555`). In human non-CpG-island DNA where a specific CpG 3-mer (`ACG`/`CCG`/`CGG`/`TCG`) has frequency `~0.002/bp`, a `±[200, 500]` bp band with `60%` `win_ok` callability yields $\lambda \approx 0.72$ twins, **silently dropping $e^{-0.72} \approx 49\%$ of non-CpG-island CpG events while retaining `>99%` of CpG-island events**! Worse, `scan.rs:354-376` only triggers `band_fallback` when the *pooled* `mean_ke < 4.0`, so abundant `AAA`/`TTT` motifs mask severe rare-motif dropout.

### 2.2 Exact Proof & Simulation of `-`-Strand `Im(z)` Cancellation (Sim 2)

Let $P(t, f)$ be the masked DPSS-GLS projection matrix (`dsp.rs:193-290`). Because DPSS-0 is even in $t$, the quadratic detrending subspace $\mathrm{span}\{1, t, t^2\}$ is reflection-invariant, and $\cos(2\pi f(-t)) = \cos(2\pi f t)$, $\sin(2\pi f(-t)) = -\sin(2\pi f t)$, the projection matrix satisfies exact Hermitian reflection symmetry:
$$P(-t, f) = \overline{P(t, f)}.$$
Under reverse-complementation of a window (`147 bp` integer or `148 bp` half-integer), dinucleotide step $d_t = (b_t, b_{t+1})$ at coordinate $t$ maps to $\bar{d}_{-t} = (\bar{b}_{t+1}, \bar{b}_t)$ at coordinate $-t$. Because `WW-SS` weights are strictly palindrome-real ($w_{\text{WW}}(\bar{d}) = w_{\text{WW}}(d) \in \mathbb{R}$) and mouse ESC rank-12 weights are nearly palindrome-conjugate ($w_{12}(\bar{d}) \approx \overline{w_{12}(d)}$), evaluating a `-`-strand event in genomic `+` coordinates maps:
$$z_{\text{unoriented}, -}(f) = \sum_t \overline{w(\bar{d}_{-t})} \, P(t, f) \approx \sum_s w(d_s) \, \overline{P(s, f)} = \overline{z_{\text{oriented}, -}(f)}.$$
Consequently, **`Re(z)` (`0°/180°`) is preserved while `Im(z)` (`±90°` quarter-turn slope) is negated**, cancelling any directional sine signal across a 50/50 `+`/`-` catalog. **Sim 2** (4,000 synthetic `148 bp` `RCCA` windows, `M=6` DPSS `rank12`, planted pure `+90°` modulation $p_W(t) = 0.5 + 0.14\sin(2\pi f_0 t)$) confirms this quantitatively:

- `+`-strand only: $\bar{z} = -0.01625 + 2.53855i$ ($\hat{\phi} = +90.4^\circ$)
- `-`-strand **unoriented (current `scan.rs`)**: $\bar{z} = -0.05959 - 2.50893i$ ($\hat{\phi} = -91.4^\circ$, exact sign flip!)
- `-`-strand **oriented (`revcomp`)**: $\bar{z} = -0.07228 + 2.50903i$ ($\hat{\phi} = +91.7^\circ$)
- **Pooled unoriented (`scan.rs`):** $|\bar{z}| = 0.05063$, **`SNR = 0.90`** (signal completely wiped out!)
- **Pooled oriented (`revcomp`):** $|\bar{z}| = 2.52429$, **`SNR = 64.11`**, $\hat{\phi} = +91.0^\circ$!
- *(Subtle template finding from Sim 2: $\max |z_{-,\text{unori}} - \overline{z_{-,\text{ori}}}| = 8.09\times 10^{-2}$ for `rank12` because the empirical mouse `w12` eigenvector has slight non-zero real/imag asymmetry across reverse-complement dinucleotide pairs, whereas `WW-SS` satisfies exact conjugation to $10^{-15}$. Explicitly reverse-complementing the sequence window eliminates both the `Im(z)` cancellation AND this small `w12` asymmetry.)*

### 2.3 Design of `StratifiedKmerIndex`: Arbitrary-`k`, Strand-Oriented, Asymmetric-Anchor, Stratum- & Frame-Aware

Replace `LocalKmerIndex` with a unified **`StratifiedKmerIndex`** supporting all `A1`, `translational`, `decompose`, and research-API workloads:

1. **Unified Asymmetric Anchor Geometry (`(a, b)` Invariant for Both Integer and Half-Integer Centers):**
   Specify any motif template by `(k_left: usize, k_right: usize, is_half: bool)` of total length $k = k_{\text{left}} + k_{\text{right}} + (2 \text{ if is\_half else } 1) \le 24$. Let $s$ be the 0-based start of a forward genomic $k$-mer `seq[s .. s+k]`:
   - If `seq[s .. s+k] == m`, the `+`-strand anchor coordinate is **`p_+ = s + k_left`** (exact base for integer center; exact left base of `[p, p+1]` for half-integer center).
   - If `seq[s .. s+k] == revcomp(m)`, then `revcomp(seq[s .. s+k]) == m`, so the `-`-strand anchor coordinate is **`p_- = s + k_right`** for **both** integer centers ($s + k - 1 - k_{\text{left}} = s + k_{\text{right}}$) and half-integer centers (left base of reversed pair is $s + k - 2 - k_{\text{left}} = s + k_{\text{right}}$)!
   - This single `p_+ = s + a`, `p_- = s + b` law handles arbitrary asymmetric motifs (e.g., `5'-RCCA-3'` centered on `C1` with `a=1, b=2`, splice donor `G|GTAAG` with `a=1, b=4`, `PRO-seq` 7-mer initiator) with zero off-by-1 `-`-strand bugs.

2. **2-Bit `u64` Rolling Encoding + Composite `(motif, stratum)` Bucket Keys:**
   - Encode forward $k$-mer $c_+(s) \in [0, 4^k)$ in `u64` via $O(1)$ bit-shift `((code << 2) | base) & mask` (invalidating a `k`-base run whenever `base >= 4`). Compute $c_-(s) = \mathrm{revcomp}_k(c_+(s))$ in $O(1)$ via SWAR 2-bit-pair reversal + XOR (`!x`).
   - Attach an optional per-position `stratum: &[u16]` array encoding `(compartment_id << 4) | (tx_strand << 2) | codon_frame` (where `codon_frame ∈ {0, 1, 2, 3=noncoding}` and `tx_strand ∈ {0=unstranded, 1=+, 2=-}`). For coding-frame matching inside exons, twins automatically satisfy `(q - p) % 3 == 0` within the same exon/transcript orientation because `stratum[q] == stratum[p]`.
   - Pack `(key_motif: u64, key_stratum: u16)` into a bucket key:
     - For `k <= 5` (`<= 1,024` motifs) with `stratum == None`: flat CSR `offsets` table (zero hash overhead).
     - For `k >= 6` or stratified runs: sparse `FxHashMap<(u64, u16), Range<usize>>` over a single flat `sorted_pos: Vec<u64>` (eliminating both the `4^k` table explosion and the `u32::MAX` 4.29 Gb chromosome crash at `matching.rs:186`!).
   - **Three Explicit `StrandMode` Policies:**
     - `Unoriented`: backward-compatible `+`-strand matching on `c_+(p)`.
     - `SameStrand`: matches only twins on the same genomic strand (`(p, s)` matches `(q, s)` with same oriented $k$-mer; required for strand-asymmetric sensitivity checks like `Astra` §2.2).
     - `BothStrandsOriented` *(new default for oriented scans)*: canonical bucket `c_can = min(c_+, c_-)` stores `(pos: u64, orient: i8)` pairs sorted by `pos`. Every non-palindromic motif ($m \neq \bar{m}$) maps each valid position to a unique orientation, **doubling twin density** and preserving strict undirected graph symmetry! For **palindromic motifs** ($m = \bar{m}$, e.g. `CG`, `TA`, `AATT`), store one vertex per genomic position and assign each matched twin a deterministic paired orientation (`+1` and `-1` at half-weight `w_ij / 2` each, or random $\pm 1$), guaranteeing exact reflection symmetry without doubling graph vertices.

3. **Eliminating `n_unmatchable` Selection Bias via Symmetric-Union Multi-Radius Ladder:**
   - **Never** expand `d_max` only for an event $p$ that had `deg(p) == 0` while leaving its matched twin $q$ at the narrower `d_max`: that creates directed edges ($p \to q$ without $q \to p$) and destroys MH/Harmonic reversibility!
   - Instead, pre-declare a discrete radius ladder (e.g. $\mathcal{R} = [500, 1500, 5000]$ bp) and define each valid vertex's intrinsic radius $r(p) \in \mathcal{R}$ purely from the reference sequence as the smallest $r \in \mathcal{R}$ achieving $\deg_r(p) \ge K_{\min}$ (e.g., $K_{\min} = 4$). Define the **Symmetric-Union Graph**:
     $$\{p, q\} \in E_{\text{sym}} \iff d_{\min} \le |p - q| \le \max\big(r(p),\, r(q)\big).$$
     Because $\max(r(p), r(q))$ is strictly symmetric in $(p, q)$, $G_{\text{sym}}$ is **undirected**, so `SymmetricHarmonic` and `MH` preserve **exact zero expectation to machine precision**, while rare CpG/low-GC motifs automatically widen locally to `1,500–5,000 bp` instead of suffering 50% silent dropout! Additionally, always emit a per-motif attrition ledger (`kept`, `unmatchable`, `mean_radius`, `K_eff`) rather than only a pooled `n_unmatchable` integer.

---

## 3. Escaping the Exact-Match Curse of Dimensionality & Shared-Twin Variance

### 3.1 Quantifying the Exact-Match Sparsity Wall (Sim 2 Analytical/Poisson Table)

Assuming uniform 4-base DNA with realistic `60%` whole-147/148-bp `win_ok` callability (`umap k50 == 1.0`, non-RepeatMasker, non-TRF) and $K = 8$:

| Motif Length $k$ | Band `±[d_min, d_max]` | Same-Strand $\lambda$ | Same-Strand Drop (`deg=0`) | Same-Strand $E[K_{\text{eff}} \mid \ge 1]$ | Both-Strand $\lambda$ | Both-Strand Drop (`deg=0`) | Both-Strand $E[K_{\text{eff}} \mid \ge 1]$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| **`k = 3`** | `[200, 500]` bp | `5.64` | `0.4%` | `5.43` | `11.29` | `0.0%` | `7.76` |
| **`k = 4`** | `[200, 500]` bp | `1.41` | **`24.4%`** | `1.87` | `2.82` | `5.9%` | `3.00` |
| **`k = 4`** | `[200, 1500]` bp | `6.10` | `0.2%` | `5.77` | `12.20` | **`0.0%`** | **`7.85`** |
| **`k = 5`** | `[200, 1500]` bp | `1.52` | **`21.8%`** | `1.95` | `3.05` | `4.7%` | `3.19` |
| **`k = 7`** | `[200, 1500]` bp | `0.10` | **`90.9%`** | `1.05` | `0.19` | **`82.6%`** | `1.10` |
| **`k = 9`** | `[200, 1500]` bp | `0.006` | **`99.4%`** | `1.00` | `0.012` | **`98.8%`** | `1.01` |

This explains directly why `Astra` locked `4-mer` both-strand twins in `±[200, 1500]` bp (`0.0%` uniform drop, $K_{\text{eff}} \approx 7.85$), why exact `7-mer` matching in `PRO-seq` or `Pillar 2` collapses usable pairs by `>85–99%`, and why exact matching cannot scale to `7-mer`/`9-mer` motifs (`Mu` 9-bp TSD, extended UV hexamers/octamers, or methylation × motif strata).

### 3.2 Major Methodological Upgrade: Doubly-Robust Rate-Weighted Metropolis–Hastings (`DR-RW-MH`) + Cross-Fitted FWL

To cancel arbitrary `5..9`-mer motif preferences, accessibility, or local composition confounding **without** exact-match attrition, combine **Layer 1 (Dense Core Local Matching)** with **Layer 2 (Rate-Weighted MH + Out-of-Block Cross-Fitted FWL Outcome Regression)**:

1. **Rate-Weighted Metropolis–Hastings (`RW-MH`) Theorem:**
   Suppose valid sites $u \in V_{\text{core}}^+$ inside a **dense core bucket** ($k_{\text{core}} \in \{1, 2, 3, 4\}$, where `deg(p) >> 10` and retention is `~100%`) carry an inhomogeneous baseline event-inclusion propensity $r(u) = \hat{\pi}(\mathbf{c}(u)) > 0$ estimated on **held-out blocks/chromosomes** from extended `5..9`-mer PWM/additive+pairwise log-linear features (`164` parameters for a `9-mer` instead of $4^9 = 262,144$!) plus accessibility/methylation/mappability covariates.
   Define the **local rate mass** $R(p) = \sum_{u \in N(p)} r(u)$ (computable in $O(1)$ per vertex via a single prefix sum over the sorted bucket!). For each event $p_i$, draw $K$ twins $q_{i1}, \dots, q_{iK}$ **independently with replacement** from $N(p_i)$ with proposal probability $q(p_i \to q) = r(q) / R(p_i)$ (using $O(\log |N|)$ inverse-CDF binary search on the prefix sum), and weight each twin by:
   $$w_{ij}^{\text{RW-MH}} = \frac{1}{K} \min\!\left(1,\ \frac{R(p_i)}{R(q_{ij})}\right), \qquad W_i^{\text{RW-MH}} = \sum_{j=1}^K w_{ij}^{\text{RW-MH}}.$$
   *(Precision note: drawing with replacement is required so that every draw $j = 1, \dots, K$ has the exact marginal proposal $q(p_i \to q) = r(q)/R(p_i)$; unequal-probability without-replacement draws alter the 2nd..$K$-th marginal inclusion probabilities unless explicitly Horvitz–Thompson/Wallenius-adjusted.)*
   **Exact Cancellation & Unbiasedness Proof:** Under $\Pr(P = p) = r(p) / Z$,
   $$\mathbb{E}\!\left[W_P^{\text{RW-MH}} g(P) - \sum_{j=1}^K w_{Pj}^{\text{RW-MH}} g(Q_j)\right] = \frac{1}{Z} \sum_{p} r(p) \sum_{q \in N(p)} \frac{r(q)}{R(p)} \min\!\left(1, \frac{R(p)}{R(q)}\right)[g(p) - g(q)]$$
   $$= \frac{1}{Z} \sum_{\{p, q\} \in E} \underbrace{\frac{r(p)\,r(q)}{\max(R(p), R(q))}}_{\text{EXACTLY SYMMETRIC in }(p, q)!} \big([g(p) - g(q)] + [g(q) - g(p)]\big) \equiv 0.$$
   **Remarkable property:** Even if the `9-mer` motif rate $r(p)$ spans a $10,000\times$ dynamic range, **$r(p)$ and $r(q)$ cancel completely out of the MH acceptance ratio** $\min(1, R(p)/R(q))$! Because $R(p)$ and $R(q)$ are local sums over `~1,000 bp`, $R(p)/R(q) \approx 1$ everywhere—preventing importance-weight collapse while strictly generalizing `sample_k_twins_mh` (which is the special case $r \equiv 1 \implies R(p) = \deg(p)$)! *(Replacing $\min(1, R(p)/R(q))$ with the Symmetric Harmonic form $\frac{2 R(p)}{R(p) + R(q)}$ likewise preserves exact symmetry $\frac{2 r(p) r(q)}{R(p) + R(q)}$ with higher $W_i$.)*

2. **The Bernoulli/Thinning Saturation Trap (Critical Discovery Caught in Sim 3):**
   In deduplicated/thinned genomic catalogs (`greedy_thin_positions`), a site can appear **at most once**, so its true marginal inclusion probability is **not** proportional to the raw Poisson rate $r(p)$, but rather the concave saturation law $\pi(p) = 1 - \exp(-c\, r(p))$ (further modified by `thin_bp` competition). Plugging raw Poisson $r(p)$ into `RW-MH` when high-rate sites are saturated **over-samples high-$r$ twins relative to realized events**, injecting a systematic negative bias! **Fix:** Always fit the propensity model $\hat{\pi}(\mathbf{c})$ directly as a **binary site-inclusion classifier (logistic / complementary log-log)** on thinned/deduplicated sites vs. callable background on out-of-block folds, **AND** pair `RW-MH` with Cross-Fitted FWL Outcome Regression!

3. **Doubly-Robust `DR-RW-MH` via Cross-Fitted FWL / Kernel-Ridge Residualization:**
   Fit an out-of-block outcome regression $\hat{m}_{(-b)}(\mathbf{c}(p)) \approx \mathbb{E}[z(p) \mid \mathbf{c}(p)]$ on the **control/twin pool** (extending `decompose.rs:1926-1950`'s 7-feature twin-OLS to cross-fitted ridge / kernel-ridge over extended `5..9`-mer indicators + `META_PLAN` §3.7 Rule 7's 12-feature cubic window composition `[GC, G, A, distinct_3mer]^{1,2,3}`), set $\tilde{z}(p) = z(p) - \hat{m}_{(-b)}(\mathbf{c}(p))$, and evaluate `RW-MH` on $\tilde{z}$. This estimator is **Doubly Robust**:
   - If $\hat{\pi}(\mathbf{c})$ is well-calibrated, `RW-MH` cancels arbitrary misspecification of $\hat{m}(\mathbf{c})$ to exact zero bias;
   - If $\hat{m}(\mathbf{c})$ captures the extended-motif confound, FWL cancels misspecification of $\hat{\pi}(\mathbf{c})$ (including Bernoulli/thinning saturation!) while simultaneously reducing residual variance!

4. **Synthetic Simulation Proof (Sim 3 — Strong `~30×` `7-mer` Confounding Inside a Core `3-mer` Pool, 250 Replicates):**

| Regime & Estimator | Retention | Null Bias | MC SD | Null `FPR` ($\alpha=0.05$) | Power ($\tau=0.15$) |
|---|---:|---:|---:|---:|---:|
| **Baseline / Exact-Match Comparison (Sim 3a, `7-mer` confounder):** | | | | | |
| `exact_3mer_mh` (unadjusted for `7-mer`) | `100.0%` | **`+0.55838`** | `0.02332` | **`1.000`** | `1.000` |
| `exact_7mer_mh` (exact `7-mer` inside `[200, 1500]`) | **`39.8%`** | `-0.00549` | **`0.04258`** | `0.012` | `0.860` |
| `fwl_3mer_mh` (`3-mer` MH + cross-fitted FWL) | **`100.0%`** | `-0.00044` | **`0.02148`** | `0.024` | **`1.000`** |
| `dr_rw_mh_miss_m` (correct $r$, misspecified $\hat{m}$ missing 4/8 features) | **`100.0%`** | `+0.00471` | `0.02326` | **`0.036`** | **`1.000`** |
| **Poisson / Low-Rate Regime ($P \propto r_{\text{true}}$, Sim 3b):** | | | | | |
| `rw_mh_raw_r` (exact `RW-MH` with true $r$) | `100.0%` | **`-0.00019`** | `0.02572` | `0.064` | — |
| `dr_raw_r_plus_fwl` (Doubly-Robust `RW-MH` + FWL) | `100.0%` | **`+0.00042`** | `0.02334` | **`0.044`** | — |
| **Bernoulli-Saturated Dedup Regime ($\pi = 1 - e^{-0.2 r_{\text{true}}}$, Sim 3b):** | | | | | |
| `rw_mh_raw_r` (**Saturation Trap**: raw Poisson $r$ on dedup sites!) | `100.0%` | **`-0.07883`** | `0.02235` | **`0.920`** | — |
| `rw_mh_cal_pi` (`RW-MH` with calibrated Bernoulli $\pi$) | `100.0%` | **`+0.00087`** | `0.02197` | **`0.024`** | — |
| `dr_raw_r_plus_fwl` (**DR rescue**: wrong raw $r$ + cross-fitted FWL!) | `100.0%` | **`+0.00301`** | **`0.01966`** | **`0.032`** | — |

*(Note on Hierarchical Motif Backoff `k = 7 -> 5 -> 3`: greedy per-event backoff breaks MH symmetry unless either (a) motifs are assigned to fixed $k$-tiers strictly from reference-genome frequency before viewing events, or (b) the matching graph takes the symmetric coarsest tier $\min(k(p), k(q))$ for each edge. In practice, **`DR-RW-MH` on a single dense core $k_{\text{core}} \in \{3, 4\}$ dominates hierarchical backoff** in both variance and simplicity.)*

### 3.3 Exact Shared-Twin Covariance, Block-Boundary Leakage & Cross-Donor CGM Inference

Every local twin estimator is a **sparse linear functional** of the reference genome's per-site projections $z(v)$:
$$\hat{\theta} = \frac{1}{\sum_i W_i} \sum_{i} \left(W_i z(p_i) - \sum_{j=1}^{K_i} w_{ij} z(q_{ij})\right) = \frac{1}{\sum_i W_i} \sum_{v \in V} c_v \, z(v), \qquad c_v = W_v^{\text{ev}} - M_v,$$
where $W_v^{\text{ev}} = \sum_{i: p_i = v} W_i$ and $M_v = \sum_{i,j: q_{ij}=v} w_{ij}$ is the total control weight placed on site $v$. Under locally uncorrelated $z(v)$ with variance $\sigma^2$, naive per-event independence assumes $V_{\text{naive}} = \sigma^2 (\sum_i W_i^2 + \sum_{i,j} w_{ij}^2)$, whereas the **exact shared-twin variance** is:
$$V_{\text{exact}} = \sigma^2 \sum_v (W_v^{\text{ev}} - M_v)^2 = \sigma^2 \left(\sum_i W_i^2 + \sum_v M_v^2 - 2\sum_v W_v^{\text{ev}} M_v\right).$$

Three concrete consequences—verified in **Sim 4** (`L = 4 Mb`, dense `200 bp`-thinned events) and **Sim 4B** (40 donors × 60 events across 100 shared hotspot 10-kb blocks)—govern how `Corduroy` must compute uncertainty:

1. **Twin-Reuse VIF & Event-as-Twin Cancellation (Sim 4):**
   - On a dense `3-mer` ($\rho = 0.02$, band `[200, 500]` bp, 10-kb blocks): `twin_reuse_VIF` $= \sum_v M_v^2 / \sum w_{ij}^2 = \mathbf{1.67\times}$, while $-2\sum W_v^{\text{ev}} M_v$ (neighboring events appearing in each other's control bands) pulls $V_{\text{exact}}/V_{\text{naive}} = \mathbf{0.776}$.
   - On a sparse `4-mer`/`CpG` ($\rho = 0.004$, band `[200, 1500]` bp): `twin_reuse_VIF` reaches **`2.65×–2.68×`**, while $V_{\text{exact}}/V_{\text{naive}} \approx \mathbf{0.70}$.
   - **Important theoretical clarification (Slivnyak–Mecke):** Unlike `sample_exchangeable_twin_null` (`matching.rs:623-629`), which excludes `sorted_real` to generate a disjoint null, `sample_k_twins`/`sample_k_twins_mh` intentionally **do not** exclude other real events from twin pools. Under a Poisson point process, an arbitrary valid site $q \neq p$ has the true marginal background distribution regardless of whether another event occurred there; excluding real events from $N(p)$ would bias $\mathbb{E}[z(q)]$ away from $\mu_{\text{bg}}$ under $H_1$. However, `decompose.rs:1537-1551` computes per-event `v_rot`/`v_gc` assuming independent events—ignoring both `twin_reuse_VIF` and event-as-twin cross-terms—so `Corduroy` should expose **`twin_reuse_vif`** and exact block-vertex overlap $\sum_v c_{b,v} c_{b',v}$ as standard QC diagnostics!
2. **Adjacent Macro-Block Boundary Leakage (Sim 4):**
   - For `10 kb` blocks with `d_max = 1500` bp (`30%` of each block within $d_{\max}$ of a boundary), exact lag-1 block correlation from shared boundary twins/events is `lag1_blk_corr = -0.0110` (`SE_true/SE_blk = 0.989`), dropping to `-0.0016` at `50 kb` and `-0.0012` at `100 kb` (`translational.rs:1715`). When $d_{\max} \ge 1,500$ bp on `10 kb` blocks (or under positive genomic sequence autocorrelation!), add an automatic **Newey–West / Bartlett lag-1 adjacent-block covariance correction** $\hat{V}_{\text{NW}} = \sum_b Z_b^2 + 2\sum_{b \sim b'} \mathrm{Re}(Z_b \overline{Z_{b'}})$ (or default to `50–100 kb` macro-blocks whenever $d_{\max} \ge 1,500$ bp).
3. **Critical `use_groups = true` Cross-Donor Shared-Locus Vulnerability (Sim 4B):**
   In `scan.rs:243-248` and `inference.rs:146-149`, whenever $\ge 20$ donors (`groups_by_c`) are supplied, `Corduroy` clusters inference **solely by donor ID `g`**, discarding genomic `10 kb` macro-block covariance (retaining `gmb` only for paired cell-vs-naked swaps at `inference.rs:193-201`). When multiple donors share localized recurrent mutations or narrow ATAC/promoter hotspots (so different donors evaluate correlated `147 bp` windows against the **same** local twin pool!), 1-way donor clustering severely underestimates variance (**Sim 4B**, 400 null genomes, 40 donors × 60 events across 100 blocks):

| Hotspot Localization Regime | Empirical SD($\hat{\theta}$) | **1-Way Donor SE** (`scan.rs` `use_groups=true`) `FPR` | **2-Way CGM (`Donor + 10 kb Block`)** `FPR` |
|---|---:|---:|---:|
| Diffuse (uniform within 10 kb block) | `0.02288` | `0.045` | `0.060` |
| Moderately localized (`20%` shared peak/recurrent hits) | `0.02935` | **`0.145`** (`2.9×` inflation) | **`0.045`** |
| Strongly localized (`50%` shared ATAC/promoter peaks) | `0.05073` | **`0.343`** (`6.9×` inflation) | **`0.033`** |

   **Upgrade:** Whenever `groups_by_c` is active, compute **Cameron–Gelbach–Miller (CGM) two-way cluster covariance** $\hat{\boldsymbol{\Sigma}}_{\text{CGM}} = \sum_g \mathbf{U}_{g\cdot}\mathbf{U}_{g\cdot}^\top + \sum_b \mathbf{U}_{\cdot b}\mathbf{U}_{\cdot b}^\top - \sum_{g,b} \mathbf{U}_{gb}\mathbf{U}_{gb}^\top$ (PSD-eigenvalue-clipped and floored at $\max(\hat{\boldsymbol{\Sigma}}_g, \hat{\boldsymbol{\Sigma}}_b)$), and replace 1-way donor Rademacher flips with **CGM-Studentized two-way inference**—specifically joint Hotelling-$t$ Gaussian multiplier tests driven by $\hat{\boldsymbol{\Sigma}}_{\text{CGM}}$ (or pigeonhole bootstrap / CGM-Studentized wild cluster tests; explicitly **avoiding** naive product wild weights $s_g s_b$, since $\mathbb{E}[s_g s_{g'} s_b s_{b'}] = \delta_{gg'}\delta_{bb'}$ annihilates both donor and block covariances and collapses to the anti-conservative cell-diagonal $\sum_{g,b} \mathbf{U}_{gb}\mathbf{U}_{gb}^\top$).

---

## 4. Separating Excess Rate (`d_flank`) from Sequence-Order Flux (`Q_f`, `J`) & First-Class Causal Estimands

### 4.1 Why Conflating `d_flank` and `Q_f`/`J` Breaks Evolutionary Inference (Sim 5 Proof)

As established in `ROTATIONAL_ORIGIN_PLAN.md` §2.1, opportunity-conditioned event-rate preference (`d_flank`) and intrinsic sequence-order evolution ($Q_f(X)$, $J(\mu)$) are **mathematically orthogonal biological questions**:
- **Excess Phase Rate (`d_flank`):** Measures whether per-site event rate $\mu_i$ depends on flanking rotational phase *given* the local ancestral motif opportunity: $\mathbb{E}[z_{\text{ev}} - z_{\text{twin}}]$.
- **Intrinsic Sequence-Order Functional ($Q_f(X)$):** Measures standing `10.3 bp` `WW/SS` rotational order across callable pairs without twin subtraction and without any external template:
  $$Q_f(X) = \frac{1}{Z} \sum_{i < j} W_{ij} \, k_f(j - i) \, x_i x_j, \qquad x_i \in \{+1\ (\mathrm{G/C}),\ -1\ (\mathrm{A/T})\},$$
  where $k_f(d)$ is the detrended, equal-$\ell_2$-normalized cosine kernel on admissible lags $d \in [6, 73]$ bp across Corduroy's 63-frequency grid.
- **Exact Single-Base Allelic Delta ($D_i(b)$) & Decomposed Order Flux ($J_0$, $J_1 - J_0$, $J_1$):**
  $$D_i(a_i \to b) = Q_f(X^{i \to b}) - Q_f(X) = \frac{x_b - x_i}{Z} \sum_{j \neq i} W_{ij} k_f(|j - i|) x_j, \qquad J(\mu) = \sum_{i \in \mathcal{C}} \sum_{b \neq a_i} \mu_i(a_i \to b)\, D_i(b).$$
  Summing over **all callable sites** (including zero-event sites!) decomposes total expected flux $J_1$ into:
  - **$J_0$ (Opportunity/Context Baseline Flux):** order change when every site mutates purely by its context/methylation rate $\mu_0$ with zero phase bias;
  - **$J_1 - J_0$ (Phase-Modulated Rate-Bias Flux):** incremental order flux driven specifically by rotational phase modulating per-site mutation rate (the direct evolutionary impact of `d_flank`!).

**Sim 5** (`L = 50 kb` synthetic periodic `WW/SS` genome, standing $Q_f = +0.24432$, `N_CpG = 3,274` with CpGs enriched on Minor-Groove-OUT $h_i > 0$, $\bar{h}_{\text{CpG}} = +0.9489$, `MH` twin band `[200, 500]` bp) demonstrates the exact separation across three mutational regimes for `CpG -> TpG` (`S -> W`, $D_i = -2 h_i$):

| Mutational Regime | Excess Rate `d_flank` | Opportunity Flux $J_0$ | Phase-Rate Increment $J_1 - J_0$ | Total Flux $J_1$ | Biological Interpretation |
|---|---:|---:|---:|---:|---|
| **A: Uniform CpG rate on periodic DNA** ($\mu_i \equiv 1$) | **`+0.00000`** | **`-1.89773`** | **`+0.00000`** | **`-1.89773`** | Zero phase-rate preference, yet **strong order erosion** purely from ancestral CpG placement! |
| **B: OUT-accelerated CpG loss** ($\mu_i \propto e^{+0.35 h_i}$) | **`+1.97568`** | `-1.89773` | **`-3.91663`** | **`-5.81435`** | Phase-accelerated damage **triples** order erosion above context opportunity. |
| **C: OUT-protected CpG loss** ($\mu_i \propto e^{-0.35 h_i}$) | **`-2.52301`** | `-1.89773` | **`+5.07186`** | **`+3.17413`** | Phase-modulated protection overcomes context erosion ($J_0 < 0$) to yield **net order maintenance/gain** ($J_1 > 0$). |

### 4.2 Four-Estimand Core API Architecture

Every current and planned study in `weft-phase` maps cleanly onto **four first-class typed estimands** in `corduroy-core`, eliminating ad-hoc Python re-implementations:

1. **`ExcessPhaseRate` (`d_flank`):** Local opportunity-conditioned rate preference (`EventSet` vs. `StratifiedKmerIndex` twins with `SymmetricHarmonic` / `DR-RW-MH` weights). Outputs complex spectrum across 63 frequencies, `R_nb`, `Delta_nb`, `twin_reuse_vif`, per-motif attrition ledger, and 2-way CGM `(group + block)` inference when `groups_by_c` is provided.
2. **`ConditionalChoice` (`Delta_choice`):** Within-anchor / within-locus conditional outcome or candidate-site competition (`Astra` `2nd-C` vs. `1st-C`, `Tree-of-Life` Exp A Maize `Mu` site choice inside accessible strata, Exp B *Paramecium* alternative TA choice, `Rotational Origin` Pillar 1 later substitution choice). Takes explicit stratum IDs and competing candidate coordinates $\mathcal{C}_s$ (with optional log-rate offset $\log \mu_{0,sc}$ and outcome-blind FWL covariates), computes Mantel–Haenszel / conditional-logit 2-df `(Re, Im)` score vectors and two-way CGM covariance, and **never** substitutes random distant twins for the true competing choice set $\mathcal{C}_s$.
3. **`SequenceOrderFlux` (`Q_f`, `D_i`, `J_0`, `J_1`):** Twin-free, callable-territory sequence-order and mutational-flux engine requiring an explicit `CallableDenominator` (mask + site-level exposure / transmissions, retaining zero-event sites!). Includes three built-in mathematical guardrails from `ROTATIONAL_ORIGIN_PLAN.md` §2.2 & §5.3:
   - **Conservative-Transversion `WW-SS` Zero-Identity Guard:** Automatically rejects or flags `WW-SS` delta scoring on `W→W` (`A↔T`) and `S→S` (`G↔C`) substitutions (where $\delta g_{\text{WW-SS}} = (x_b - x_a)\cos(\pi f_0) \equiv 0$ identically), routing conservative transversions exclusively to an externally calibrated 16-dinucleotide channel.
   - **Class-Decomposed Flux Ledger:** Always decomposes $J_0$, $J_1 - J_0$, and $J_1$ across `CpG loss`, `CpG birth`, `non-CpG S→W`, and `non-CpG W→S`.
   - **Joint Ancestral-Haplotype Recomputation Hook:** When integrating over ancestral-state posterior draws, recomputes the ancestral central motif, twin pool, and flanking covariates jointly per draw (never naively negating a twin-subtracted score under `anc ↔ der` flips, since changing the ancestral central base changes the matched twin pool!).
4. **`InteractionContrast` (`DeltaDelta_phase`):** Direct between-arm or `condition × phase` interaction inference on common support (`cellular vs naked`, `ISWI1 KD vs WT`, `CMT3 loss vs retained`, `disrupting vs strengthening prior hit`), computing overlap-weighted balance diagnostics (cross-fitted overlap weights $1-e$ / $e$) and paired block-swap / interaction covariance rather than comparing separate arm $p$-values.

---

## 5. Minor & Edge-Case Improvements (Side-List)

The following 8 verified implementation/edge-case defects are lower-severity than the 4 core upgrades above and can be fixed cleanly alongside them:

1. **Missing upper-bound guard in Python `controls_by_c` (`weft_phase/analysis.py:319`):** Checks `ok = cp >= 80` without checking `cp < hi_lim` (unlike `rust/corduroy-core/src/scan.rs:304`, which checks `cp < 80 || cp >= hi_lim`). Direct callers to `_run_single_a1` can slice past chromosome ends if `controls_by_c` was not pre-filtered.
2. **Non-local, un-matched chromosome-wide pairing for custom `controls_by_c` (`scan.rs:260-328`):** Custom controls are paired uniformly across the entire chromosome (`k_req = 1`, zero distance band, zero motif match), yet `inference.rs:147` assigns `z(p) - z(cp)` solely to event `p`'s 10-kb block even when `cp` sits megabases away. Add an option to index custom `controls_by_c` as the candidate universe inside `StratifiedKmerIndex` (preserving local band + motif matching + $K > 1$!).
3. **150-bp pseudo-event thinning inside 501-bp `decompose.rs` windows (`matching.rs:673`):** `sample_exchangeable_twin_null` hardcodes `150 bp` thinning (`p0 - 149`..`p0 + 149`), preventing `147 bp` rotational overlap while leaving `501 bp` translational windows (`±250 bp`) in `decompose.rs:1390` overlapping across pseudo-events `150–499 bp` apart. Parameterize `pseudo_thin_bp` (e.g., `200` for `A1`, `501` for translational/decompose). *(Note: conditional on `p_i`, drawing `K+1` twins exchangeably from `p_i`'s neighborhood without MH reweighting is mathematically exact under the null; only the hardcoded thinning distance needs parameterization.)*
4. **Redundant $O(\text{band})$ linear scans inside `sample_k_twins_mh` (`matching.rs:375-410, 468-472`):** `band_bounds_and_count` uses linear `while` loops and is called once for `p` plus once for *every* sampled twin `tw` (re-scanning the same dense bucket up to $K+1$ times per event). Precomputing a `deg: Vec<u32>` array once per bucket in a single $O(|B|)$ four-pointer sweep makes `deg(q)` an $O(1)$ array lookup (and also serves `SymmetricHarmonic` and `Sinkhorn`).
5. **Arbitrary strand retention on duplicate coordinates (`translational.rs:1588`, `cluster.rs:1582`):** `valid_pairs.sort_by_key(|&(p, _)| p); valid_pairs.dedup_by_key(|x| x.0);` silently keeps whichever strand appeared first in input order when both `+1` and `-1` events hit the same coordinate `p` (e.g., bidirectional transcription or symmetric cut sites). Deduplicate on `(p, strand)` for oriented scans or drop/flag ambiguous same-site strand collisions explicitly.
6. **Un-thinned cross-donor duplicates upon `< 20`-group fallback (`matching.rs:121-125` + `scan.rs:380-385`):** When `groups_by_c` is supplied, `filter_and_thin_chroms` thins strictly *within* each group `gv`. If post-matching surviving unique groups fall below `20`, `scan.rs:383` falls back to `10kb_macroblocks` (`use_groups = false`) without re-thinning identical/adjacent positions across the merged groups.
7. **Redundant `LocalKmerIndex::build` rebuild on `band_fallback` (`scan.rs:134, 354-376`):** When `band_fallback` triggers, `collect_local_pools` is invoked a second time, rebuilding `LocalKmerIndex::build` across every chromosome from scratch even though the index is invariant to `d_max`. Build once per chromosome and reuse across fallback attempts.
8. **Uncentered vs. centered macro-block variance (`inference.rs:312` vs. `decompose.rs:1850, 1972`):** `inference.rs:312` computes `var_mb = sum |Z_mb|^2 / N^2` (uncentered), whereas `decompose.rs:1850, 1972` centers each block (`|Z_mb - z_mean * n_b|^2 / N^2`). Under strong $H_1$, uncentered `var_mb` systematically inflates SE and attenuates `snr_z_f0`; standardize on mean-centered block variance for SE/SNR while keeping Rademacher sign-flips for $H_0$ p-values.
