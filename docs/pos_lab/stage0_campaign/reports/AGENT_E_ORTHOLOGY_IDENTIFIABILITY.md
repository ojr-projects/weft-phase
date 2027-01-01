# Agent E (`orthology-id`) — Comparative-Genomics, Alignment & Evolutionary Identifiability Framework for `Exp T-TSS` Objective 4

> **STAGE 0 DESIGN SPECIFICATION ONLY — ZERO BIOLOGICAL OUTCOMES COMPUTED, ZERO DATASETS DOWNLOADED, ZERO HELD-OUT (`VAL_DEV` / `VAULT_FINAL`) ACCESS.**  
> **Scope:** Mathematical, comparative-genomic, alignment, phylogenetic, and split-governance framework for **Objective 4** of `Exp T-TSS` (predicting evolutionary displacement of `+1` and `-1` nucleosome dyad positions between orthologous promoters across species from DNA sequence beyond TSS movement, bulk GC/AT composition, promoter architecture/breadth, coding/5'-UTR shifts, conventional affinity/barrier models, assay differences, species NRL, and alignment uncertainty).  
> **Governing References:** `AGENTS.md`, `docs/pos_lab/BLUEPRINT_TIER1_T_TSS.md` (§§3, 5, 7.2), `docs/pos_lab/SCOOP_CHECK_T_TSS.md`, `docs/TOL_AWS_75_25_MASTER_PLAN.md` (§2 `B1`, `W1`, `B4`), `docs/aws_plan/BLUEPRINT_TIER1_PARAMECIUM_EXPB.md` (§3), and `docs/archive/rotational_origin/ROTATIONAL_ORIGIN_PLAN.md` (§3).

---

## 1. Executive Summary & Core Identifiability Thesis

### 1.1 The Core Identifiability Problem
Objective 4 asks the highest-upside evolutionary question of `Exp T-TSS`: **when DNA sequence evolves between orthologous promoters across species, does the `10.3 bp` sequence-encoded rotational channel predict where the physical `+1` (and `-1`) nucleosome dyad actually moved**, above and beyond TSS relocation, bulk composition, promoter architecture, coding transitions, conventional affinity/barrier predictors, assay chemistry, species nucleosome repeat length (NRL), and alignment ambiguity?

A naive comparative design that measures dyad positions relative to each species' own TSS ($d_{+1,m} = s_m(g_{\text{dyad},m} - g_{\text{TSS},m})$) and compares $\Delta d_{+1}$ against TSS-anchored sequence predictions is **mathematically unidentifiable**. As proved in §3, subtracting a shared TSS coordinate induces **two independent, massive false-positive artefacts**—both capable of generating spurious log-score gains of $+0.02$ to $+2.00\text{ nats/promoter}$ and near-unit correlations even when **zero nucleosome repositioning and zero DNA sequence evolution occurred**:
1. **Failure Mode A (Biological Passive-TSS-Shift Artefact):** A physical nucleosome stays completely fixed on homologous DNA ($\Delta g_{\text{dyad}}^{\text{hom}} = 0$) while the TSS migrates by $+\delta\text{ bp}$; both observed $\Delta d_{+1}$ and a TSS-anchored sequence predictor automatically shift by $-\delta$ (exact spurious symmetric swap gain $\delta^2 / (2\sigma_r^2)$).
2. **Failure Mode B (Measurement-Noise Common-Origin Artefact):** Noisy CAGE/RAMPAGE/PRO-cap peak estimation ($\hat{g}_{\text{TSS},m} = g_{\text{TSS},m}^{\text{true}} + \epsilon_m$) subtracted from both physical dyads and sequence scoring windows induces positive covariance $+\kappa_A\sigma_{\text{TSS},A}^2 + \kappa_B\sigma_{\text{TSS},B}^2$ and spurious cross-species swap gain $+\sigma_{\text{TSS}}^2/\sigma_r^2$.

### 1.2 Architecture of the Solution (Summary Decision Matrix)

| Framework Layer | Exact Mechanism | Failure Mode A (Passive TSS Shift) | Failure Mode B (TSS Noise Jitter) | Trans / Assay / NRL / Batch Confounds | Admissible Scientific Claim |
|---|---|---|---|---|---|
| **1. `Frame-H` (External Flank-Anchored Syntenic Homology Frame)** | Anchor on conserved ungapped external syntenic block outside `[-550, +550]`; gap-aware native-bp coordinate transport; primary `stable-TSS` ($|\Delta g_{\text{TSS}}^{\text{hom}}| \le 3\text{ bp}$) + secondary `shifted-TSS` residual model; dual-TSS core masking; fixed-dyad/moving-start placebo | **Eliminated** (exact zero on fixed-dyad placebo) | **Eliminated** when paired with `Frame-RepSplit` | Requires paired cross-species assay calibration + species intercept/NRL adjustment | **Cis/homologous evolutionary repositioning:** sequence divergence predicts physical dyad displacement on homologous DNA (cannot alone separate cis-selection vs trans-matched remodeling without `Frame-F1`) |
| **2. `Frame-F1` (Interspecies F1 Hybrid Allele-Resolved Frame)** | Diploid ($A \oplus B$) allele-resolved physical dyads in one shared hybrid nucleus + exact allelic-observability correction $O_{\text{allelic}}(u)$ + DNA-input normalization + `Frame-H` projection | **Eliminated** (on `Frame-H` / `stable-TSS` loci) | **Eliminated** (shared/split F1 TSS) | **Cancelled identically to zero** ($\Delta\tau_{\text{trans}} = \Delta\gamma_{\text{NRL}} = \Delta\eta_{\text{assay}} = \Delta\zeta_{\text{batch}} = 0$) | **Gold-standard cis-causal evolutionary displacement:** cis-acting DNA sequence divergence directly drives evolutionary nucleosome repositioning in an identical trans/assay nucleus |
| **3. `Frame-RepSplit` (Replicate-Split TSS Anchor CV)** | Independent biological TSS Rep 1 anchors sequence forecast ($p_0^{(1)}, p_1^{(1)}$); independent Rep 2 TSS (or `Frame-H`) anchors physical dyad mass ($y^{(2)}$); symmetric 2-fold average | **NOT eliminated alone** (shared true $\delta$ across reps) | **Eliminated identically to zero** ($\operatorname{Cov}(\epsilon^{(1)}, \epsilon^{(2)}) = 0$) | Unchanged | Mandatory anti-noise protocol across all single-species (`Obj 1–2`), `Frame-H`, and alignment-free (`Tier F1`) arms |
| **4. `Tier F2` (Partially Alignment-Dependent N-Terminal `ATG`-Anchored Frame)** | Conserved N-terminal protein alignment (`ATG` anchor, zero spliced 5'-UTR introns); coordinates $x^{\text{ATG}} = d_{+1} - L_{5'\text{UTR}}$ | **Eliminated** up to 5'-UTR indel length $\Delta L_{\text{indel}}^{\text{ATG}\to\text{dyad}}$ | **Eliminated** (no TSS in anchor) | Requires assay/NRL/CDS-frame (`A3`) adjustment | Coarse/medium-divergence homologous repositioning (coding-embedded or short-UTR loci; explicitly conditional on 5'-UTR indel bounds & codon-frame controls) |
| **5. `Tier F1` (Fully Alignment-Free Orthogroup TSS-Relative Fallback)** | 1:1 protein/macro-synteny orthogroups only; $\Delta d_{+1,AB}$ with `Frame-RepSplit`, conditioned on $\Delta\text{UTR}_5, \Delta\text{breadth}, \Delta\text{GC}, \Delta\text{NRL}, \Delta\text{arch}$ | **NOT eliminated** (unobserved $\Delta g_{\text{TSS}}^{\text{hom}}$ & NFR indels) | **Eliminated** via `Frame-RepSplit` | Requires PGLS + assay/NRL covariance | **Strictly weaker claim (§5.3):** sequence predicts co-evolution of *promoter-relative TSS-to-`+1` geometry*, NOT pure homologous nucleosome sliding independent of TSS movement |

---

## 2. Exact Mathematical Decomposition of the Six Evolutionary Quantities

### 2.1 Coordinate Conventions & Gap-Aware Homology Mapping
Adhering strictly to `BLUEPRINT_TIER1_T_TSS.md` §3.2:
- All genomic intervals are **0-based half-open** $[a, b)$; a single base at 0-based index $g$ has base center $g$; a paired-end fragment $[a, b)$ has exact midpoint $(a + b - 1)/2$ (retaining `.5` half-base resolution).
- For an orthologous promoter locus $\ell$ present in species $m \in \{A, B\}$ with transcription strand sign $s_m \in \{+1, -1\}$ and genomic TSS base $g_{\text{TSS}, m}$, the transcript-oriented TSS-relative coordinate of genomic position $g$ is:
  $$x_m(g) = s_m \bigl(g - g_{\text{TSS}, m}\bigr).$$
- Let $(a_A, a_B)$ be an **ungapped, conserved external syntenic anchor** outside the promoter scoring and extraction halo ($\ge 600\text{ bp}$ from both TSSs, e.g., conserved flanking coding block or conserved N-terminal exon boundary), and let $\mathcal{A}_\ell$ be the gap-aware, transcript-oriented pairwise (or local multi-species) DNA alignment spanning from the external anchor through the full promoter window `[-550, +550]`, indexed by alignment columns $c \in \{0, 1, \dots, L_{\text{MSA}} - 1\}$ with anchor column $c_0 = \pi_A(a_A) = \pi_B(a_B)$.

Because the DNA double helix has physical pitch $P_0 = 10.3\text{ bp}$ in **native ungapped physical base pairs**—never in gapped alignment columns—we define for each species $m \in \{A, B\}$ the **signed native physical base-pair path length** $L_m(c_1, c_2)$ between any two alignment columns $c_1, c_2 \in \mathcal{C}$:
$$L_m(c_1, c_2) = \text{signed number of non-gap bases of species } m \text{ traversed from } c_1 \text{ to } c_2,$$
with exact half-base linear interpolation for fragment midpoints falling between consecutive ungapped bases. By construction, $L_m$ satisfies exact path additivity and antisymmetry:
$$L_m(c_1, c_3) = L_m(c_1, c_2) + L_m(c_2, c_3), \qquad L_m(c_2, c_1) = -L_m(c_1, c_2).$$
The **net signed indel length** (insertions in $B$ minus insertions in $A$) strictly between alignment columns $c_1$ and $c_2$ is:
$$\Delta L_{\text{indel}}(c_1, c_2) \equiv L_B(c_1, c_2) - L_A(c_1, c_2).$$

Let $c_{\text{TSS}, m}$ and $c_{\text{dyad}, m}$ denote the alignment columns corresponding to the TSS and physical `+1` (or `-1`) dyad position in species $m \in \{A, B\}$. (When $y_m$ is a continuous/discrete probability distribution over candidate positions rather than a point call, the same identities hold linearly for distributional expectations $\mathbb{E}_{y_m}[\cdot]$ and via exact column-level transport of the probability mass vector $y_m$; see §4.5.)

### 2.2 Formal Definition of All Six Evolutionary Quantities

1. **Quantity (1) — Evolutionary Change in Absolute Homologous Genomic Dyad Position ($\Delta g_{\text{dyad}}^{\text{hom}}$):**
   Measures physical displacement of the nucleosome dyad **relative to homologous DNA nucleotides at the dyad locus**, symmetrized across species order $A \leftrightarrow B$ so $\Delta_{AB} = -\Delta_{BA}$:
   $$\Delta g_{\text{dyad}}^{\text{hom}} \equiv \frac{1}{2}\Bigl[L_A(c_{\text{dyad}, A}, c_{\text{dyad}, B}) + L_B(c_{\text{dyad}, A}, c_{\text{dyad}, B})\Bigr],$$
   with exact **indel-ambiguity bound** at the dyad displacement interval:
   $$\delta_{\text{indel}}^{\text{dyad}} \equiv \bigl|\Delta L_{\text{indel}}(c_{\text{dyad}, A}, c_{\text{dyad}, B})\bigr| = \bigl|L_B(c_{\text{dyad}, A}, c_{\text{dyad}, B}) - L_A(c_{\text{dyad}, A}, c_{\text{dyad}, B})\bigr|.$$
   *Indel-free limit:* When $\Delta L_{\text{indel}} = 0$ across the core window, $L_A = L_B$ everywhere and $\Delta g_{\text{dyad}}^{\text{hom}} = u_B(g_{\text{dyad}, B}) - u_A(g_{\text{dyad}, A}) - \Delta L_{\text{outer}}$ reduces to an exact physical translation in bp relative to the external syntenic anchor $a_m$ (where $u_m(g) = s_m(g - a_m)$ and $\Delta L_{\text{outer}} = \Delta L_{\text{indel}}(c_0, c_{\text{core}})$ is the constant outer-flank indel offset).

2. **Quantity (2) — Evolutionary Change in TSS-Relative Dyad Position ($\Delta d_{+1}$ and $\Delta d_{-1}$):**
   For each species $m \in \{A, B\}$, the native physical distance from TSS to the `+1` (or `-1`) dyad is:
   $$d_{+1, m} = s_m(g_{\text{dyad}, m} - g_{\text{TSS}, m}) = L_m(c_{\text{TSS}, m}, c_{\text{dyad}, m}), \qquad \Delta d_{+1} \equiv d_{+1, B} - d_{+1, A}.$$
   Similarly for `-1`, $d_{-1, m} = s_m(g_{\text{dyad},-1, m} - g_{\text{TSS}, m}) < 0$ and the NFR center-to-center spacing change is $\Delta G = \Delta d_{+1} - \Delta d_{-1}$.

3. **Quantity (3) — Evolutionary Change in Homologous TSS Position ($\Delta g_{\text{TSS}}^{\text{hom}}$):**
   Measures physical displacement of the dominant (or tag-weighted mean) initiation site **relative to homologous DNA nucleotides at the promoter core**:
   $$\Delta g_{\text{TSS}}^{\text{hom}} \equiv \frac{1}{2}\Bigl[L_A(c_{\text{TSS}, A}, c_{\text{TSS}, B}) + L_B(c_{\text{TSS}, A}, c_{\text{TSS}, B})\Bigr],$$
   with indel-ambiguity bound $\delta_{\text{indel}}^{\text{TSS}} = |\Delta L_{\text{indel}}(c_{\text{TSS}, A}, c_{\text{TSS}, B})|$.

   **Theorem 2.1 (Exact Gap-Aware Accounting Identity):** Expanding $L_B(c_{\text{TSS},B}, c_{\text{dyad},B}) - L_A(c_{\text{TSS},A}, c_{\text{dyad},A})$ symmetrically via both $A$-anchored and $B$-anchored path additivity yields the **exact algebraic identity**:
   $$\boxed{\Delta d_{+1} = \Delta g_{\text{dyad}}^{\text{hom}} - \Delta g_{\text{TSS}}^{\text{hom}} + \overline{\Delta L}_{\text{indel}}^{\text{TSS}\to\text{dyad}}}$$
   where $\overline{\Delta L}_{\text{indel}}^{\text{TSS}\to\text{dyad}} = \frac{1}{2}\bigl[\Delta L_{\text{indel}}(c_{\text{TSS},A}, c_{\text{dyad},A}) + \Delta L_{\text{indel}}(c_{\text{TSS},B}, c_{\text{dyad},B})\bigr]$ is the symmetrized net indel length inside the TSS-to-dyad spacer.
   *Proof:* By path additivity:
   (i) $L_B(c_{T_B}, c_{D_B}) - L_A(c_{T_A}, c_{D_A}) = L_B(c_{D_A}, c_{D_B}) - L_B(c_{T_A}, c_{T_B}) + [L_B(c_{T_A}, c_{D_A}) - L_A(c_{T_A}, c_{D_A})]$;
   (ii) $L_B(c_{T_B}, c_{D_B}) - L_A(c_{T_A}, c_{D_A}) = L_A(c_{D_A}, c_{D_B}) - L_A(c_{T_A}, c_{T_B}) + [L_B(c_{T_B}, c_{D_B}) - L_A(c_{T_B}, c_{D_B})]$.
   Averaging (i) and (ii) produces the boxed identity identically. $\blacksquare$

   In the **indel-free core stratum** ($\Delta L_{\text{indel}} = 0$ across $[c_{\text{TSS}}, c_{\text{dyad}}]$), this reduces exactly to:
   $$\Delta d_{+1} = \Delta g_{\text{dyad}}^{\text{hom}} - \Delta g_{\text{TSS}}^{\text{hom}}.$$

4. **Quantity (4) — Evolutionary Change in Helical Register ($\Delta \phi \bmod P_0$, with $P_0 = 10.3\text{ bp}$):**
   Any continuous physical displacement $\Delta \in \mathbb{R}$ (in bp) admits a unique centered modular decomposition into an integer number of whole helical turns and a fractional-turn helical register residual:
   $$\Delta = \Delta k \cdot P_0 + r_\Delta, \qquad \Delta k = \operatorname{round}\!\left(\frac{\Delta}{P_0}\right) \in \mathbb{Z}, \qquad r_\Delta = \Delta - \Delta k \cdot P_0 \in \left[-\frac{P_0}{2}, +\frac{P_0}{2}\right),$$
   with circular helical phase shift $\Delta\phi = \frac{2\pi}{P_0} r_\Delta \in [-\pi, +\pi)$ (equivalently $\Delta\phi \equiv \frac{2\pi}{P_0}\Delta \pmod{2\pi}$).
   Crucially, Objective 4 **MUST explicitly separate two distinct helical registers**:
   - **DNA-fixed (homologous) helical register shift:** $\Delta\phi^{\text{hom}} \equiv \frac{2\pi}{P_0}\,\Delta g_{\text{dyad}}^{\text{hom}} \pmod{2\pi}$. Measures whether the histone octamer rotates onto a different groove face of the *same homologous DNA helix* ($\Delta\phi^{\text{hom}} = 0$ for quantized whole-turn sliding per La et al. 2026; $\Delta\phi^{\text{hom}} = \pi$ for half-turn face inversion).
   - **TSS-coupled helical register shift:** $\Delta\phi^{\text{TSS}} \equiv \frac{2\pi}{P_0}\,\Delta d_{+1} \pmod{2\pi}$. Measures whether the rotational presentation of the initiation site relative to the `+1` dyad changed.
   - By Theorem 2.1, they satisfy the exact circular congruence:
     $$\Delta\phi^{\text{TSS}} \equiv \Delta\phi^{\text{hom}} - \frac{2\pi}{P_0}\,\Delta g_{\text{TSS}}^{\text{hom}} + \frac{2\pi}{P_0}\,\overline{\Delta L}_{\text{indel}}^{\text{TSS}\to\text{dyad}} \pmod{2\pi}.$$
   *Physical consequence:* A $+5\text{ bp}$ insertion inside the NFR between an immobile TSS and an immobile `+1` nucleosome flips $\Delta\phi^{\text{TSS}}$ by $\approx \pi$ (half a helical turn) while leaving $\Delta\phi^{\text{hom}} = 0$. Conversely, if an active remodeler slides the `+1` nucleosome by $+5\text{ bp}$ on DNA to preserve TSS-to-dyad distance ($\Delta d_{+1} = 0$), the octamer must flip onto the opposite DNA face ($\Delta\phi^{\text{hom}} = \pi$) unless cis substitutions rotated the local `WW/SS` register!

5. **Quantity (5) — Whole-Turn Translational Displacement ($\Delta k \cdot P_0$):**
   $$\Delta k^{\text{hom}} = \operatorname{round}\!\left(\frac{\Delta g_{\text{dyad}}^{\text{hom}}}{P_0}\right) \in \mathbb{Z}, \qquad \Delta x_{\text{turn}}^{\text{hom}} = \Delta k^{\text{hom}} \cdot P_0.$$
   For full probability distributions $y_m(u)$ and forecasts $p_{0,m}(u), p_{1,m}(u)$ in the homologous frame, whole-turn versus sub-turn register information separates **without noisy argmax peak-calling** via the exact coarse-bin + within-bin log-score decomposition of `BLUEPRINT_TIER1_T_TSS.md` §5.2 over turn-width bins $B(u)$ of width $\approx 10.3\text{ bp}$ (averaged across all 10 integer bin origins $o \in \{0, \dots, 9\}$):
   $$\log\frac{p_1(u)}{p_0(u)} = \underbrace{\log\frac{p_1(B(u))}{p_0(B(u))}}_{\text{Coarse whole-turn displacement } (\Delta k \cdot P_0)} + \underbrace{\log\frac{p_1(u \mid B(u))}{p_0(u \mid B(u))}}_{\text{Fine sub-turn helical register } (\Delta\phi \bmod P_0)}.$$
   *Measurement-resolution gate (coordinating with Agent F):* Because Debye-Waller attenuation $\exp(-2\pi^2 \sigma_D^2 / 10.3^2)$ collapses 10.3-bp phase coherence to `0.187` at $\sigma_D = 3.0\text{ bp}$ and `0.0095` at $\sigma_D = 5.0\text{ bp}$, **Quantity (4)** ($\Delta\phi \bmod 10.3\text{ bp}$) is identifiable ONLY with chemical cleavage (`H4S47C`/`H3Q85C`, $\sigma_{\text{map}} \approx 1\text{--}2\text{ bp}$) + ultra-narrow TSS anchors ($\sigma_{\text{TSS}} \le 1.5\text{ bp}$), whereas **Quantity (5)** ($\Delta k \cdot 10.3\text{ bp}$ / continuous $\Delta g_{\text{dyad}}^{\text{hom}}$) remains identifiable under moderate-resolution PE-MNase ($\sigma_{\text{map}} \approx 5\text{--}10\text{ bp}$) provided difference-score reliability $R_\Delta$ is verified!

6. **Quantity (6) — Species & Locus Nucleosome Repeat Length Evolution ($\Delta \text{NRL}$):**
   For the $n$-th downstream nucleosome ($n \ge 1$) in a phased promoter array:
   $$d_{+n, m, \ell} = d_{+1, m, \ell} + (n - 1)\,\text{NRL}_{m, \ell} + \varepsilon_{+n, m, \ell}, \qquad \text{NRL}_{m, \ell} = \overline{\text{NRL}}_m + \eta_{\text{NRL}, m, \ell},$$
   where $\overline{\text{NRL}}_m$ is the genome-wide species repeat length (e.g., *S. pombe* `~154 bp`, *S. cerevisiae* `~165 bp`, *K. lactis* `~175 bp`, *D. melanogaster* `~180 bp`, mouse/human `~185–195 bp`) and $\eta_{\text{NRL}, m, \ell}$ is locus-specific spacing variation (driven by transcription rate, `ISW1`/`Chd1`/`INO80` ruler activity, and linker histone H1 occupancy). Taking the evolutionary difference:
   $$\Delta d_{+n, \ell} = \Delta d_{+1, \ell} + (n - 1)\bigl(\Delta\overline{\text{NRL}}_{AB} + \Delta\eta_{\text{NRL}, \ell}\bigr) + \Delta\varepsilon_{+n, \ell}.$$
   - **How $\Delta\text{NRL}$ still confounds `+1` and `-1` even at $n = 1$:** Although $(n-1)\Delta\text{NRL} = 0$ algebraically for `+1`, trans-acting ruler shifts (e.g., `INO80`/`RSC`/`ISWI` remodeling divergence across *Saccharomycetaceae*, Tsankov et al. 2010) shift BOTH $\overline{\text{NRL}}_m$ AND the genome-wide mean `+1` offset $\bar{d}_{+1, m}$ and NFR gap $\bar{G}_m$. Furthermore, at **divergent promoters** with fixed inter-TSS spacing $L_{\text{div}}$, a change in $\overline{\text{NRL}}$ compresses or expands the shared array between the two opposing `+1` nucleosomes.
   - **Required Isolation Rule:** Estimate $\overline{\text{NRL}}_m$ and $\bar{d}_{+1, m}$ from **disjoint training/calibration promoters** (strictly within `DEV`, never from evaluation loci), include species-level intercept $\Delta\bar{d}_{+1, AB}$ and locus-level downstream spacing covariate $\Delta\widehat{\text{NRL}}_{\ell, \text{downstream}}$ (measured from `+2/+3/+4` inter-dyad spacing when support exists) in the baseline $p_0$, and verify `+1` displacement claims strictly on zero-mean centered residuals within species pair.

### 2.3 Exact Coordinate Transformation Summary Table

| Quantity | Native Definition in Species $m \in \{A, B\}$ | Exact Evolutionary Change ($A \to B$) | Behaviour Under Pure Passive TSS Shift ($\Delta g_{\text{dyad}}^{\text{hom}}=0, \Delta g_{\text{TSS}}^{\text{hom}}=+\delta, \Delta L_{\text{indel}}=0$) |
|---|---|---|---|
| **(1) Homologous dyad** | $c_{\text{dyad}, m}$ relative to external syntenic anchor $c_0$ | $\Delta g_{\text{dyad}}^{\text{hom}} = \frac{1}{2}[L_A(c_{D_A}, c_{D_B}) + L_B(c_{D_A}, c_{D_B})]$ | **$0$ (INVARIANT — ZERO ARTEFACT)** |
| **(2) TSS-relative dyad** | $d_{+1, m} = s_m(g_{\text{dyad}, m} - g_{\text{TSS}, m})$ | $\Delta d_{+1} = \Delta g_{\text{dyad}}^{\text{hom}} - \Delta g_{\text{TSS}}^{\text{hom}} + \overline{\Delta L}_{\text{indel}}^{\text{TSS}\to\text{dyad}}$ | **$-\delta$ (CONFOUNDED!)** |
| **(3) Homologous TSS** | $c_{\text{TSS}, m}$ relative to external syntenic anchor $c_0$ | $\Delta g_{\text{TSS}}^{\text{hom}} = \frac{1}{2}[L_A(c_{T_A}, c_{T_B}) + L_B(c_{T_A}, c_{T_B})]$ | $+\delta$ |
| **(4) Helical register** | $\phi_m \equiv \frac{2\pi}{10.3} x_m \pmod{2\pi}$ | $\Delta\phi^{\text{hom}} \equiv \frac{2\pi}{10.3}\Delta g_{\text{dyad}}^{\text{hom}}$ vs $\Delta\phi^{\text{TSS}} \equiv \frac{2\pi}{10.3}\Delta d_{+1}$ | $\Delta\phi^{\text{hom}} = 0$; $\Delta\phi^{\text{TSS}} = -\frac{2\pi}{10.3}\delta$ |
| **(5) Whole-turn shift** | $k_m \cdot 10.3\text{ bp}$ | $\Delta k^{\text{hom}} = \operatorname{round}(\Delta g_{\text{dyad}}^{\text{hom}} / 10.3)$ | $\Delta k^{\text{hom}} = 0$; $\Delta k^{\text{TSS}} = \operatorname{round}(-\delta/10.3)$ |
| **(6) Repeat length** | $\text{NRL}_{m,\ell} = \overline{\text{NRL}}_m + \eta_{\text{NRL}, m,\ell}$ | $\Delta\text{NRL}_\ell = \Delta\overline{\text{NRL}}_{AB} + \Delta\eta_{\text{NRL},\ell}$ | $0$ (invariant to TSS shift) |

---

## 3. Eliminating the Common-Origin TSS-Subtraction Artefact (Formal Proofs & Controls)

### 3.1 Analytical Proof of Both Failure Modes
Adopt the exact `BLUEPRINT_TIER1_T_TSS.md` §5.1 conditional softmax predictor on TSS-relative window $W$:
$$p_{0, m}(x) \propto \exp\{b_m(x) + h_m(x)\}, \qquad p_{1, m}(x) \propto p_{0, m}(x)\exp\{\beta^\top r_m(x)\}, \qquad g_m = \sum_{x \in W} y_m(x)\log\frac{p_{1, m}(x)}{p_{0, m}(x)}.$$
To obtain exact closed-form bias formulas (verified numerically to $10^{-5}$ nats in `python3 -O` on synthetic Gaussian algebra; zero biological data), consider the canonical local Gaussian specialization around a true dyad peak at homologous coordinate $u^*$ (oriented $s_A = s_B = +1$):
- TSS-fixed baseline prior: $p_0(x) = \mathcal{N}(\mu_0, \sigma_0^2)$ with precision $\tau_0 = \sigma_0^{-2}$.
- Sequence-encoded rotational likelihood peak localized on homologous DNA at $u^*$: $\exp\{\beta^\top r_m(x)\} \propto \exp\bigl(-\frac{\tau_r}{2}[x - (u^* - \hat{t}_m)]^2\bigr)$ with precision $\tau_r = \sigma_r^{-2}$, where $\hat{t}_m$ is the TSS coordinate anchoring window $W$.
- By exact Gaussian conjugate updating, the posterior sequence prediction $p_{1, m}(x)$ is $\mathcal{N}(\hat{\mu}_{1, m}, \sigma_1^2)$ with:
  $$\sigma_1^2 = \frac{1}{\tau_0 + \tau_r}, \qquad \kappa \equiv \frac{\tau_r}{\tau_0 + \tau_r} \in (0, 1), \qquad \hat{\mu}_{1, m}(\hat{t}_m) = \mu_0 + \kappa\bigl((u^* - \hat{t}_m) - \mu_0\bigr).$$
  Here $\kappa$ is the **local sequence-tracking sensitivity**: the fraction of any anchor displacement tracked by the sequence model relative to the TSS-fixed prior $p_0$.

#### Theorem 3.1 (Failure Mode A — Biological Passive-TSS-Shift Artefact Under ZERO Nucleosome Evolution)
Suppose species $A$ and $B$ have **100% identical DNA sequence** ($S_A \equiv S_B$) and **100% identical physical nucleosome position** ($g_{\text{dyad}, A}^{\text{hom}} = g_{\text{dyad}, B}^{\text{hom}} = u^*$, so $\Delta g_{\text{dyad}}^{\text{hom}} \equiv 0$), while the TSS evolves by $\delta = g_{\text{TSS}, B}^{\text{hom}} - g_{\text{TSS}, A}^{\text{hom}} \neq 0$ (taking $t_A = 0, t_B = \delta, u^* = \mu_0$ for exact centering):
1. **Observed TSS-relative displacement:** $\Delta d_{+1}^{\text{obs}} = (u^* - \delta) - u^* = -\delta$.
2. **TSS-anchored sequence-model residual displacement:** $\Delta(\hat{\mu}_1 - \hat{\mu}_0) = -\kappa\,\delta$ (even though $\Delta S \equiv 0$!). Across promoters with heterogeneous TSS shifts $\delta_\ell$ and zero nucleosome evolution, $\operatorname{Corr}(\Delta d_{+1}^{\text{obs}}, \Delta(\hat{\mu}_1 - \hat{\mu}_0)) \to +1$!
3. **Spurious Cross-Species Symmetric Log-Score Swap Gain ($\Delta g_{AB}^{\text{TSS-rel}}$):** Comparing each species' own TSS-relative forecast against the other species' TSS-relative forecast on each physical map:
   $$\Delta g_{A} = \mathbb{E}_{y_A}\!\left[\log\frac{p_{1,A}(x)}{p_{1,B}(x)}\right] = \frac{\kappa^2 \delta^2}{2\sigma_1^2}, \qquad \Delta g_{B} = \mathbb{E}_{y_B}\!\left[\log\frac{p_{1,B}(x)}{p_{1,A}(x)}\right] = \frac{(2\kappa - \kappa^2)\delta^2}{2\sigma_1^2}.$$
   Averaging symmetrically yields the **exact spurious evolutionary gain**:
   $$\boxed{\Delta g_{AB,\text{spurious}}^{\text{passive}} = \frac{1}{2}(\Delta g_A + \Delta g_B) = \frac{\kappa\,\delta^2}{2\sigma_1^2} = \frac{\delta^2}{2\sigma_r^2} > 0!}$$
   *(Quantitative catastrophe:* At $\sigma_r = 5\text{ bp}$ and a typical passive TSS shift $\delta = 10\text{ bp}$, $\Delta g_{AB,\text{spurious}}^{\text{passive}} = \mathbf{+2.000\text{ nats/promoter}}$—**40–400× larger** than typical real rotational log-score gains—with **literally zero nucleosome movement and zero sequence evolution**! Furthermore, linearly regressing out $\Delta g_{\text{TSS}}^{\text{hom}}$ does **not** rescue a TSS-anchored model when $p_0(x)$ is non-Gaussian or when shifting $g_{\text{TSS}}$ by $\delta$ moves the hard core-promoter mask $[-35, +10]$ and truncation edges of $W = [+20, +160]$ across different DNA bases, creating a nonlinear interaction between $\delta$ and $r_m(x)$.) $\blacksquare$

#### Theorem 3.2 (Failure Mode B — Measurement-Noise Common-Origin Artefact)
Now suppose **neither the nucleosome NOR the true TSS evolved** ($\Delta g_{\text{dyad}}^{\text{hom}} = 0$, $\Delta g_{\text{TSS}}^{\text{true}} = 0$, $S_A \equiv S_B$), but the observed TSS in species $m$ carries independent estimation/sampling noise $\hat{t}_m = t^{\text{true}} + \epsilon_m$ with $\mathbb{E}[\epsilon_m] = 0, \operatorname{Var}(\epsilon_m) = \sigma_{\text{TSS}, m}^2$, $\epsilon_A \perp \epsilon_B$. Subtracting the *same* noisy $\hat{t}_m$ from both physical dyads and sequence windows yields:
1. **Spurious Evolutionary Point-Displacement Covariance:**
   $$\boxed{\operatorname{Cov}_{\epsilon}\!\Bigl(\Delta \hat{d}_{+1, AB},\, \Delta(\hat{\mu}_{1, AB} - \hat{\mu}_{0, AB})\Bigr) = \operatorname{Cov}\bigl(\epsilon_A - \epsilon_B,\, \kappa_A\epsilon_A - \kappa_B\epsilon_B\bigr) = +\kappa_A \sigma_{\text{TSS}, A}^2 + \kappa_B \sigma_{\text{TSS}, B}^2 > 0.}$$
2. **Spurious Within-Species Log-Score Gain ($g_{\text{spurious}} = \mathbb{E}_\epsilon[\log(p_1/p_0)]$):** Because $y_m$ and $r_m$ shift in lockstep by $-\epsilon_m$ while TSS-fixed $p_0$ degrades by $-\sigma_{\text{TSS}, m}^2 / (2\sigma_0^2)$:
   $$\boxed{\mathbb{E}_{\epsilon}[g_{m,\text{spurious}}] = \frac{\sigma_{\text{TSS}, m}^2}{2\sigma_0^2} - \frac{(1 - \kappa_m)^2 \sigma_{\text{TSS}, m}^2}{2\sigma_{1, m}^2} = \frac{\kappa_m\,\sigma_{\text{TSS}, m}^2}{2\sigma_0^2} > 0.}$$
3. **Spurious Cross-Species Symmetric Log-Score Swap Gain ($\Delta g_{AB,\text{spurious}}^{\text{noise}}$):** Because $p_{1,A}$ shares $\epsilon_A$ with $y_A$ while $p_{1,B}$ carries independent $\epsilon_B$:
   $$\boxed{\mathbb{E}_{\epsilon}\bigl[\Delta g_{AB,\text{spurious}}^{\text{noise}}\bigr] = \frac{(2\kappa - \kappa^2)\sigma_{\text{TSS},A}^2 + \kappa^2\sigma_{\text{TSS},B}^2}{2\sigma_1^2} \;\xrightarrow{\sigma_A = \sigma_B = \sigma_{\text{TSS}}}\; \frac{\sigma_{\text{TSS}}^2}{\sigma_r^2} > 0!}$$

| Parameter Regime ($\sigma_0, \sigma_r, \sigma_{\text{TSS}}$) | Sequence Sensitivity $\kappa$ | Spurious 2-Species Cov ($\text{bp}^2$) | Spurious Within-Species $g$ (nats) | Spurious Cross-Species Swap $\Delta g_{AB}^{\text{noise}}$ (nats) | Spurious Passive Shift ($\delta=10\text{ bp}$) $\Delta g_{AB}^{\text{passive}}$ (nats) |
|---|---:|---:|---:|---:|---:|
| Narrow TSS (`15, 5, 3 bp`) | `0.9000` | `+16.20` | `+0.01800` | **`+0.36000`** | **`+2.00000`** |
| Moderate TSS (`20, 8, 5 bp`) | `0.8621` | `+43.10` | `+0.02694` | **`+0.39063`** | **`+0.78125`** |
| Broad TSS (`15, 5, 10 bp`) | `0.9000` | `+180.00` | **`+0.20000`** | **`+4.00000`** | **`+2.00000`** |

**Conclusion:** Any naive TSS-relative evolutionary displacement test or cross-species log-score swap is **strictly disqualified** from `Exp T-TSS`.

---

### 3.2 Three Concrete Coordinate Systems & Falsification Controls Eliminating the Artefact

#### System (a): External Flank-Anchored Syntenic Homology Frame (`Frame-H`) — Primary Cross-Species Framework
1. **External Anchor Construction:** For every 1:1 syntenic ortholog pair $(\ell_A, \ell_B)$, identify an ungapped conserved homologous anchor block $(a_A, a_B)$ strictly **outside** the full `[-550, +550]` bp extraction halo of both TSSs (specifically $\ge 600\text{ bp}$ from both $g_{\text{TSS},A}$ and $g_{\text{TSS},B}$, e.g., conserved downstream coding exon anchor or conserved upstream flanking syntenic block with $\ge 80\%$ nucleotide identity over $\ge 50\text{ bp}$ and zero gaps).
2. **Symmetric Shared Homologous Domain $W^{\text{hom}}_\ell$:** Define the candidate dyad scoring domain $W^{\text{hom}}_\ell$ in **common homologous coordinates**, strictly **symmetric under $A \leftrightarrow B$**:
   - Compute the aligned midpoint TSS column $\bar{c}_{\text{TSS}} = \operatorname{round}\bigl(\frac{1}{2}(c_{\text{TSS}, A} + c_{\text{TSS}, B})\bigr)$ (or use the conserved `ATG` landmark as a TSS-independent sensitivity frame).
   - Set $W^{\text{hom}}_\ell$ to the common aligned interval corresponding to $[+20, +160]\text{ bp}$ relative to $\bar{c}_{\text{TSS}}$ (intersected with jointly callable, uniquely mappable, non-repeat bases in both species).
3. **Symmetric Dual-TSS Masking (Eliminating Mask-Edge Coupling):** Mask the **union** of the core-promoter intervals $[-35, +10]\text{ bp}$ around **BOTH** $c_{\text{TSS}, A}$ and $c_{\text{TSS}, B}$ (and both species' CDS-transition boundaries in the strict noncoding arm) identically in species $A$ and species $B$ before computing any sequence feature $r_m(u)$ or composition baseline $h_m(u)$. Consequently, moving $g_{\text{TSS}, B}$ can **never** alter the mask geometry of $r_B(u)$ relative to $r_A(u)$.
4. **Decoupled Two-Stratum Confirmatory Analysis:**
   - **Primary Confirmatory Stratum (`H1: stable-TSS`):** Restrict to orthologous pairs satisfying $|\Delta g_{\text{TSS}}^{\text{hom}}| \le 3\text{ bp}$ (verified with Replicate-Split TSS anchors in both species; sensitivity strata at $\le 1\text{ bp}$ and $\le 5\text{ bp}$). In `H1`, $\Delta g_{\text{TSS}}^{\text{hom}} \approx 0$ by design, so $\Delta g_{\text{dyad}}^{\text{hom}}$ directly measures pure evolutionary nucleosome repositioning on homologous DNA with **zero passive-TSS confounding**.
   - **Secondary Mechanistic Contrast Stratum (`H2: shifted-TSS`):** Pairs with $4\text{ bp} \le |\Delta g_{\text{TSS}}^{\text{hom}}| \le 80\text{ bp}$. Score ALL physical dyads and sequence predictors in the shared homologous frame $u \in W^{\text{hom}}_\ell$, explicitly benchmarking three nested models:
     - $M_{\text{passive}}$: physical dyad fixed on homologous DNA ($\Delta g_{\text{dyad}}^{\text{hom}} = 0$);
     - $M_{\text{track}}$: physical dyad tracks TSS shift + baseline covariates ($b(u - c_{\text{TSS}, m}) + h_m(u)$ without rotational channel $r_m$);
     - $M_{\text{rot}}$: adds the homologous rotational sequence channel $\beta^\top r_m(u)$ (whose features depend ONLY on species $m$'s native DNA sequence on $W^{\text{hom}}_\ell$ under the symmetric union mask, NEVER receiving $g_{\text{TSS}, m}$ as an input!).
     Test whether $\Delta r_{\ell}(u) = r_{B,\ell}(u) - r_{A,\ell}(u)$ predicts the **homologous physical distribution difference** $y_{B,\ell}(u) - y_{A,\ell}(u)$ above $M_{\text{track}}$!
5. **Mandatory Falsification Control (`Placebo-1: Fixed-Dyad / Moving-Start Oracle`):**
   - Take species $A$'s exact physical dyad distribution $y_A(u)$ and species $A$'s exact DNA sequence $S_A(u)$ as BOTH "species $A$" and "species $B$" ($\Delta g_{\text{dyad}}^{\text{hom}} \equiv 0$, $\Delta S \equiv 0$), while supplying species $A$'s real TSS $g_{\text{TSS}, A}$ to arm $A$ and species $B$'s homologous-projected TSS $\Phi_{B \to A}(g_{\text{TSS}, B})$ (for real `H2` pairs) or empirical replicate-jitter draws $\epsilon \sim \hat{F}_{\text{rep}}$ to arm $B$.
   - **Mandatory Oracle-Fail Proof (`AGENTS.md` §2 Rule 5):** A deliberately broken naive TSS-relative comparator MUST produce a massive false-positive signal on `Placebo-1`, whereas the `Frame-H` estimator MUST yield **exact zero** (since $r_A(u) \equiv r_B(u)$ on $W^{\text{hom}}_\ell$ under the symmetric union mask, $\Delta g_{AB}^{\text{hom}} \equiv 0$ algebraically!).

#### System (b): F1 Interspecies Hybrid Allele-Resolved Frame (`Frame-F1`) — Gold-Standard Cis-Causal Frame
1. **Exact Cancellation of Non-Cis Confounds:** In an interspecies F1 hybrid (e.g., *S. cerevisiae* $\times$ *S. paradoxus*, *S. cerevisiae* $\times$ *S. uvarum*, *D. melanogaster* $\times$ *D. simulans*, *Mus musculus* B6 $\times$ *M. spretus*/CAST/PWK), decomposing the parental physical dyad landscape at locus $\ell$ gives:
   $$g_{\text{dyad}, m, \ell}^{\text{hom}} = \mu_{\text{cis}}(S_{m,\ell}) + \tau_{\text{trans}, m} + \gamma_{\text{NRL}, m} + \eta_{\text{assay}, m} + \zeta_{\text{batch}, m} + \xi_{\text{cis}\times\text{trans}}(S_{m,\ell}, \mathcal{T}_m) + \varepsilon_{m,\ell}.$$
   Inside the F1 hybrid nucleus, alleles $A$ and $B$ experience identical $\mathcal{T}_{\text{F1}}, \gamma_{\text{F1}}, \eta_{\text{F1}}, \zeta_{\text{F1}}$, so taking the homologous allelic difference cancels all four confounds **identically**:
   $$\Delta g_{\text{dyad}, \text{F1}, \ell}^{\text{hom}} = \bigl[\mu_{\text{cis}}(S_{B,\ell}) - \mu_{\text{cis}}(S_{A,\ell})\bigr] + \bigl[\xi_{\text{cis}\times\text{trans}}(S_{B,\ell}, \mathcal{T}_{\text{F1}}) - \xi_{\text{cis}\times\text{trans}}(S_{A,\ell}, \mathcal{T}_{\text{F1}})\bigr] + \Delta\varepsilon_{\text{F1},\ell}.$$
2. **Built-In Cis-vs-Trans Specificity Control (When Parental + F1 Maps Coexist):**
   - Pure cis displacement: $\Delta_{\text{cis},\ell} = \Delta g_{\text{dyad}, \text{F1}, \ell}^{\text{hom}}$.
   - Pure trans displacement: $\Delta_{\text{trans},\ell} = \Delta g_{\text{dyad}, \text{parental}, \ell}^{\text{hom}} - \Delta g_{\text{dyad}, \text{F1}, \ell}^{\text{hom}}$.
   - A genuine DNA-sequence rotational predictor MUST predict $\Delta_{\text{cis},\ell}$ strongly while showing **null or near-null prediction of $\Delta_{\text{trans},\ell}$** (negative control for trans-remodeler/NRL evolution!).
3. **Mandatory F1 Allelic-Mapping Safeguards (Closing the Allelic-Observability Trap):**
   - **Diploid Concatenated Alignment Only:** Map all F1 paired-end reads simultaneously against the concatenated diploid reference $A \oplus B$ (never to genome $A$ alone!), retaining only concordantly paired fragments with strictly lower edit distance / higher MAPQ to one parental haplotype (margin $\ge 1$ high-base-quality diagnostic SNP, zero indel-alignment ambiguity).
   - **Exact Allelic-Observability Correction $O_{\text{allelic}}(u)$:** A fragment of length $L$ centered at homologous coordinate $u$ is allele-assignable **if and only if** $[u - L/2, u + L/2]$ spans $\ge 1$ diagnostic SNP/variant distinguishing alleles $A$ and $B$ AND passes reciprocal `k50`/`k100` uniqueness in $A \oplus B$. When SNPs are sparse (e.g., `~0.8–1.2%` divergence in *Mus* B6 $\times$ CAST or Human $\times$ Chimp, where $P(\ge 1\text{ SNP in } 147\text{ bp}) = 69.3\text{--}83.0\%$), spatially uneven SNP density creates an artificial coverage envelope $O_{\text{allelic}}(u)$ across $W^{\text{hom}}_\ell$ that mimics a shifted nucleosome peak!
     - *Mandatory Fix:* (i) Compute the exact deterministic $O_{\text{allelic}}(u)$ from the reference $A \oplus B$ genome and empirical fragment-length distribution; (ii) restrict $W^{\text{hom}}_\ell$ to **jointly allele-observable positions** ($O_{\text{allelic}}(u) \ge 0.80$ for both alleles), OR include $\log O_{\text{allelic}}(u)$ identically in both $p_0(u)$ and $p_1(u)$ so it cancels in $\log[p_1/p_0]$; (iii) normalize allelic nucleosome counts by **matched F1 genomic DNA-input / naked-DNA control** $y_m^{\text{norm}}(u) = y_m^{\text{chrom}}(u) / c_m^{\text{input}}(u)$ whenever available; and (iv) verify **zero-bias allele symmetry** on F1 naked DNA (oracle check: no rotational shift predicted on F1 naked gDNA!).
   - **Allelic TSS Matching:** Pair F1 allele-resolved dyads with **F1 allele-resolved CAGE/PRO-cap/TSS-seq** where available; otherwise restrict strictly to `H1: stable-TSS` loci where parental TSSs coincide within $\le 3\text{ bp}$ (eliminating parental trans-TSS shifts).

#### System (c): Replicate-Split TSS Anchor Cross-Validation (`Frame-RepSplit`) — Mandatory Anti-Noise Frame
1. **Protocol:** Require $\ge 2$ independent biological TSS replicates (`Rep 1`, `Rep 2`) per species.
   - Fold 1: Use $\hat{g}_{\text{TSS}, m}^{(1)}$ to extract sequences, masks, and forecasts $(p_{0, m}^{(1)}, p_{1, m}^{(1)})$; use $\hat{g}_{\text{TSS}, m}^{(2)}$ (or `Frame-H` external anchor) to orient the physical dyad distribution $y_m^{(2)}$.
   - Fold 2: Swap `Rep 1` $\leftrightarrow$ `Rep 2` and take the symmetric 2-fold average:
     $$g_\ell^{\text{RepSplit}} = \frac{1}{2}\Bigl[g\bigl(y_\ell^{(2)};\, p_{1,\ell}^{(1)}, p_{0,\ell}^{(1)}\bigr) + g\bigl(y_\ell^{(1)};\, p_{1,\ell}^{(2)}, p_{0,\ell}^{(2)}\bigr)\Bigr].$$
2. **Exact Zero-Bias Proof for Failure Mode B:** Since independent biological replicates satisfy $\epsilon_m^{(1)} \perp \epsilon_m^{(2)}$:
   $$\operatorname{Cov}_\epsilon\bigl(\Delta \hat{d}_{+1, AB}^{(2)},\, \Delta(\hat{\mu}_{1, AB}^{(1)} - \hat{\mu}_{0, AB}^{(1)})\bigr) = 0, \qquad \mathbb{E}_\epsilon\bigl[\Delta g_{AB,\text{spurious}}^{\text{RepSplit}}\bigr] = 0 \quad \text{EXACTLY!}$$
   *(Verified numerically in `python3 -O`: `MC = +0.0023` vs `exact = 0.00000` at $N = 2\times 10^5$, compared to `+0.36000` nats unsplit.)*
3. **Explicit Scope Boundary:** `Frame-RepSplit` completely eliminates Failure Mode B (TSS measurement noise) in single-species (`Obj 1–2`), `Frame-H`, and alignment-free (`Tier F1`) arms, **but CANNOT eliminate Failure Mode A** (real biological TSS migration $\delta$ shared by both replicates). Therefore, `Frame-RepSplit` is always layered **inside** `Frame-H`/`Frame-F1` for causal repositioning claims, and serves as the mandatory anti-noise guard in the weaker alignment-free `Tier F1` endpoint (§5).

---

## 4. Orthology, Synteny, WGD/Paralogy, Divergent Promoters, Indels & Attrition Waterfalls

### 4.1 Clade-Specific 1:1 Syntenic Orthology Standards
Naive sequence-similarity reciprocal best hits (RBH) without synteny verification are **forbidden** for Objective 4 because reciprocal gene loss after whole-genome duplication (WGD) creates "false 1:1" pseudo-orthologs (paralogs/ohnologs that appear single-copy only because opposite copies were lost in each lineage). Required clade-specific pipelines:

| Clade | Primary Orthology & Synteny Standard | Mandatory Synteny Verification Gate | Special Traps Addressed |
|---|---|---|---|
| **Budding Yeasts (*Saccharomycetaceae*)** | **YGOB (Yeast Gene Order Browser)** ancestral pillar tables (`Anc_1.x`–`Anc_8.x`) explicitly separating post-WGD `Track A` vs `Track B` | $\ge 2$ conserved flanking pillar neighbors within $\pm 5$ genes preserving strand orientation; same WGD track (`A↔A` or `B↔B`) | Post-WGD reciprocal gene loss (*S. cer* vs *K. lactis*/*C. glabrata*); telomeric/subtelomeric gene families (`FLO`, `PAU`, `COS`, `MAL`) excluded |
| **Fission Yeasts (*Schizosaccharomyces*)** | PomBase / Rhind et al. 1:1 syntenic orthologs + `MCScanX` collinear blocks | $\ge 2$ conserved flanking genes within $\pm 5$ genes | Large pericentromeric inversions & chromosome fusions (*S. pombe* 3 chr vs *S. japonicus*) |
| **Drosophilids (*Drosophila*)** | **FlyBase `ortholog_one2one`** intersected with **strictly pairwise** `LASTZ`/`minimap2` + `chainNet` syntenic nets (or permitted-taxa-only Cactus subgraph) | Reciprocal unique syntenic chain covering promoter + gene body; **never** extract blind subsets from a joint 298-way HAL whose ancestral states saw held-out tips (`ROTATIONAL_ORIGIN_PLAN.md` §3.1) | Muller-element pericentric/paracentric inversions; nested intronic genes (`~7–10%` of fly genes); high gene turnover |
| **Vertebrates / Mammals** | **Ensembl Compara `ortholog_one2one`** + reciprocal UCSC/Cactus syntenic nets | **Gene Order Conservation (`GOC >= 75`)** AND **Whole Genome Alignment (`WGA >= 50`)** + reciprocal unique liftover of external flank anchor | Primate/rodent segmental duplications; processed pseudogenes; teleost 3R WGD (zebrafish/medaka) |
| **Plants & General Eukaryotes** | **GENESPACE / MCScanX + OrthoFinder** strict 1:1 syntenic collinear blocks | Collinear block length $\ge 5$ anchor genes; single unambiguous syntenic homeolog only | Pervasive paleopolyploidy (*Arabidopsis* $\alpha/\beta/\gamma$, Poaceae $\rho$, maize ancient allotetraploidy, soybean WGD); TE insertion bursts disrupting intergenic collinearity |

### 4.2 WGD Ohnolog Subfunctionalization & Copy-Number Governance
1. **Shared-WGD 2:2 Retained Ohnologs** (e.g., *S. cerevisiae* vs *S. paradoxus* both retaining `Track A` and `Track B`; maize B73 vs W22): Both syntenically matched pairs (`A1↔B1` and `A2↔B2`) are eligible 1:1 orthologs, **provided** (a) both pass reciprocal `umap k50 == 1.0` uniqueness across `[-500, +500]`, AND (b) `A1` and `A2` are merged into the **same orthogroup resampling cluster** and the **same 75/25 split component** (§6.2) to prevent paralogous promoter leakage.
2. **Cross-WGD 2:1 Pairs** (e.g., post-WGD *S. cerevisiae* vs pre-WGD *K. lactis*; teleost vs amniote; maize vs sorghum): **Hard-exclude** all 2:1 ohnologs from the primary 1:1 confirmatory arm. Picking one copy by expression, conservation, or shortest branch introduces severe ascertainment bias (subfunctionalized ohnologs exhibit asymmetric promoter turnover and chromatin remodeling). Analyze 2:1 ohnologs strictly as a separate exploratory subfunctionalization arm.
3. **Tandem & Segmental Duplicates:** Hard-exclude any locus where any base inside `[-500, +500]` fails `umap k50 == 1.0` (or genome-wide canonical 50-mer uniqueness) in **either** species $A$ or species $B$.

### 4.3 Head-to-Head Bidirectional (Divergent) Promoters (`< 1 kb`) & Overlapping Units
In compact genomes (*S. cerevisiae* median intergenic distance `~450 bp`, *S. pombe*, *Drosophila*, *Arabidopsis*, and `~10%` of human protein-coding promoters), divergent gene pairs separated by $< 1,000\text{ bp}$ share a single NFR and nucleosome array: the apparent `-1` nucleosome of Gene 1 **IS physically the `+1` nucleosome of Gene 2**.
- **Mandatory Architectural Stratification (Evaluated Symmetrically in Both Species $A$ and $B$):**
  1. **`Isolated / Tandem Primary Stratum`:** Nearest opposite-strand TSS lies $> 1,000\text{ bp}$ upstream AND nearest same-strand upstream TES lies $> 500\text{ bp}$ upstream in **BOTH** species $A$ and $B$. Primary confirmatory stratum for both `+1` and standalone `-1` claims.
  2. **`Conserved Divergent Stratum` ($100\text{ bp} \le L_{\text{div}} \le 1,000\text{ bp}$ in both species):**
     - **Zero double-counting:** Bundle the opposing pair $(g_1, g_2)$ into a single locus cluster (weight `0.5` per gene for `+1` scoring, or score jointly as one shared two-start physical target per `BLUEPRINT_TIER1_T_TSS.md` §7.2).
     - **Hard prohibition on standalone `-1` claims:** Exclude every divergent pair with $L_{\text{div}} < 600\text{ bp}$ (strict) or overlapping opposing `+1` windows ($L_{\text{div}} < 350\text{ bp}$) from standalone `-1` endpoints.
     - Include inter-TSS spacing change $\Delta L_{\text{div}}$ and opposing expression change $\Delta E_{\text{opp}}$ as mandatory covariates in $p_0$.
  3. **`Architectural Turnover Exclusion`:** Pairs that are divergent in species $A$ ($< 1\text{ kb}$) but isolated/tandem in species $B$ ($> 1\text{ kb}$), or undergo local gene inversion/creation/loss, are **excluded** from primary confirmation and logged explicitly in the attrition table.
  4. **Cryptic Antisense / PROMPT / CUT Control:** Quantify stranded upstream antisense initiation tag density in `[-500, -50]` bp in both species as a baseline covariate in $p_0$ and run a sensitivity check excluding strong bidirectional antisense promoters.

### 4.4 Gene-Tree / Species-Tree Discordance (ILS & Introgression)
Incomplete lineage sorting (ILS) and post-speciation introgression (notable in *D. simulans–D. sechellia–D. mauritiana* `~25–30%` ILS, *D. yakuba–D. santomea–D. teissieri*, *Mus musculus–M. spretus–M. spicilegus*, and *S. cerevisiae–S. paradoxus* introgressed tracts) impact Objective 4 in two distinct ways:
- **Pairwise contrast $(A, B)$:** ILS does not invalidate the physical comparison of $S_A$ vs $S_B$ on `Frame-H`, **except** that recent introgression tracts collapse $\Delta S_{AB} \to 0$ (reducing information without creating false positives) and violate molecular-clock branch-length expectations.
- **Outgroup-polarized 3+ taxon contrasts (`((A, B), O)`):** Local ILS flips the ancestral topology, mis-polarizing shared ancestral variation as derived changes and breaking branch independence across sister lineages.
- **Mandatory Mitigation (Adapting `ROTATIONAL_ORIGIN_PLAN.md` §3.2):** Whenever an internal branch is $< 2 N_e$ coalescent units, compute local gene-tree topology support and divergence ($d_{XY}$) strictly on **external flanking coding exons outside `[-550, +550]` bp** (zero peeking at focal promoter bases!). Exclude loci with local topology discordance (bootstrap $< 70\%$ or conflicting quartet support) or introgression tracts (flanking $d_{XY} < 20\%$ of genome median) from polarized multi-species contrasts, reporting exact exclusion counts.

### 4.5 Exact Indel Handling Inside `[-200, +200]` bp (Never Compressing Indels into Fake Helical Phase!)
**The Indel-Phase Fabrication Bug:** Evaluating a 10.3-bp Fourier/Slepian/STFT transform directly on gapped MSA columns `'-'` advances the phase index across nonexistent bases, fabricating a fake phase jump of $\frac{2\pi g_{\text{gap}}}{10.3}$ radians; conversely, stripping gaps before coordinate projection silently shifts downstream coordinates by $g_{\text{gap}}$ bp without updating physical contour length.

**Three-Part Binding Indel Protocol:**
1. **Native-DNA Feature Extraction Only:** Compute ALL sequence features ($r_m$, masked STFT, GC/AT waves, poly(dA:dT), `nuCpos`, motifs) exclusively on each species' **ungapped native physical DNA sequence** $S_m$. Never pass a gapped alignment string to any DSP or sequence-scoring kernel.
2. **Three Strict Indel Strata (Exact Projection & Accounting):**
   - **Stratum `S_indel0` (Primary Confirmatory Core — Indel-Free):** **Zero indels** inside the scoring window $W^{\text{hom}}_\ell$ AND zero indels inside the TSS-to-dyad spacer $[c_{\text{TSS,min}} - 10, c_{\text{dyad,max}} + 10]$ (equivalently $\Delta L_{\text{indel}} \equiv 0$ inside `[-100, +200]` bp). Here $\Phi_{A \leftrightarrow B}$ is an exact 1:1 physical bp isometry with $\delta_{\text{indel}} \equiv 0$.
   - **Stratum `S_indel_small` (Gap-Aware Bounded-Indel Sensitivity):** Total $|\Delta L_{\text{indel}}| \le 15\text{ bp}$ inside `[-200, +200]` bp, with zero indels $> 5\text{ bp}$ inside $W^{\text{hom}}_\ell$ and zero TRF tandem-repeat overlap. Map probability distributions $y_A, y_B, p_{1,A}, p_{1,B}$ onto aligned base blocks via exact 1:1 column correspondence; any probability mass falling on species-specific inserted bases is **never dropped or compressed into adjacent phase**—it is routed to an explicit tracked `indel_mass` residual bin, and loci with `indel_mass > 0.05` are flagged/excluded. This stratum additionally enables a **mechanistic NFR-indel natural experiment**: testing whether real indels of $\pm 3\text{--}7\text{ bp}$ vs $\pm 9\text{--}11\text{ bp}$ inside the NFR induce predictable fractional-turn vs whole-turn repositioning!
   - **Stratum `S_indel_fail` (Hard Exclusion):** Total gap length $> 20\text{ bp}$ in `[-200, +200]` bp, alignment posterior probability $< 0.90$, or tandem-repeat (`TRF`) indel expansion inside the window.
3. **Dual-Aligner Consistency Gate:** Re-align every surviving promoter window using two mechanistically distinct aligners—e.g., phylogeny-aware `PRANK` (preventing gap over-compression) versus local affine-gap `MAFFT L-INS-i` / `LASTZ`—and require homologous coordinate agreement $|c_{\text{aligner1}} - c_{\text{aligner2}}| \le 1\text{ bp}$ at both $c_{\text{TSS}}$ and across $W^{\text{hom}}_\ell$ (reporting exact discordance attrition).

### 4.6 Quantitative Stage-0 Attrition Waterfalls Across Four Divergence Regimes

> **Stage 0 Projection Disclosure:** All counts below are **analytical blinded design projections** calibrated from published comparative-genomic retention rates (zero real Stage-1 outcomes or dataset payloads accessed). Exact empirical attrition waterfalls MUST be recomputed from metadata/reference-only manifests during Stage 1A before any outcome scoring.

#### Regime Definitions & Core Bottlenecks
- **Regime 1 — Intraspecific / F1 Sister (`< 5%` neutral promoter divergence):** e.g., *S. cer* strains, *D. mel* DGRP, *Mus* B6 $\times$ CAST/PWK (`~0.8%`), Human $\times$ Chimp (`~1.2%`), *D. mel* $\times$ *D. sim* (`~4%`). **Bottleneck = low sequence divergence (`0.7–5.9` substitutions per `147 bp` window)** and F1 allelic SNP sparsity ($P(\ge 1\text{ SNP in } 147\text{ bp}) = 52\text{--}83\%$ at `0.5–1.2%` divergence), NOT alignment.
- **Regime 2 — Close Sister Species (`8–20%` neutral promoter divergence — OBJECTIVE 4 SWEET SPOT):** e.g., *S. cerevisiae* $\times$ *S. paradoxus* (`~12–15%`), *D. mel* $\times$ *D. yakuba*/*D. erecta* (`~10–15%`), *A. thaliana* $\times$ *A. lyrata* (`~12–15%`), *M. musculus* $\times$ *Rattus* (`~18–20%`). **Optimal balance:** `12–30` substitutions per `147 bp` window (rich cis rotational variation!) alongside `55–75%` promoter alignability and `30–50%` indel-free core retention.
- **Regime 3 — Genus Congeners (`20–40%` neutral promoter divergence — HIGH SELECTION-BIAS RISK):** e.g., *S. cerevisiae* $\times$ *S. mikatae*/*S. uvarum* (`~25–35%`), *D. mel* $\times$ *D. pseudoobscura* (`~35–40%`), *S. pombe* $\times$ *S. octosporus* (`~35–40%`), Maize $\times$ Sorghum (`~20–30%` noncoding). **SEVERE ASCERTAINMENT SELECTION BIAS:** Promoter alignment survives in only `15–35%` of orthologs (`5–15%` indel-free), **heavily biased toward purifying-selected TFBS islands, TATA/Inr boxes, ultra-conserved enhancers, and short-UTR coding overlaps** where nucleosomes are pinned by rigid TF barriers rather than free rotational landscapes, and aligners artificially anchor onto conserved motifs across flanking indels!
- **Regime 4 — Deep Clades (`> 45%` neutral promoter divergence):** e.g., *S. cerevisiae* $\times$ *K. lactis*/*C. albicans*, *D. mel* $\times$ *D. virilis*, Human $\times$ Mouse/Zebrafish noncoding, *Arabidopsis* $\times$ Rice. **Promoter DNA alignment FAILS (`< 3–8%` alignable, `< 1–3%` indel-free); `Frame-H` is unidentifiable** outside ultra-conserved/coding anchors → must use `Tier F2` (conserved `ATG`) or `Tier F1` (alignment-free fallback, §5).

#### Projected Attrition Waterfall Table (Raw Genes → Independent Informative `75% DEV` Promoter Pairs)

| Funnel Stage (Sequential Retention) | **Yeast (`~5,500` genes)** R1 / **R2** / R3 / R4 | **Fly (`~14,000` genes)** R1 / **R2** / R3 / R4 | **Plant / Vertebrate (`~25,000` genes)** R1 / **R2** / R3 / R4 |
|---|---|---|---|
| **0. Raw annotated protein-coding genes** | `5,500` | `14,000` | `25,000` |
| **1. Strict 1:1 syntenic orthologs** (excl. 2:1 WGD, rearrangements) | `5,000` / **`4,600`** / `4,200` / `2,800` | `12,600` / **`11,200`** / `9,800` / `7,500` | `21,500` / **`17,500`** / `14,000` / `11,000` |
| **2. Matched-context active TSS + physical map support in BOTH** (depth, rep agreement, `umap k50==1.0`, non-repeat) | `3,800` / **`3,400`** / `3,000` / `2,000` | `7,500` / **`6,500`** / `5,500` / `4,000` | `11,500` / **`9,500`** / `7,500` / `5,500` |
| **3. Unambiguous promoter alignment + dual-aligner parity** (`[-200,+200]`, bounded gaps $\le 15\text{ bp}$) | `3,400` / **`2,400`** / `900`\* / `<150` (FAIL) | `6,600` / **`4,300`** / `1,500`\* / `<300` (FAIL) | `9,800` / **`6,200`** / `2,100`\* / `<400` (FAIL) |
| **4. Primary `S_indel0` indel-free core** (`0` gaps in `[-100,+200]`) | `2,900` / **`1,550`** / `380`\* / `<50` | `5,500` / **`2,600`** / `650`\* / `<100` | `8,000` / **`3,700`** / `950`\* / `<150` |
| **5. Locus deduplication** (bundle divergent `<1 kb` pairs & WGD2:2 clusters into independent locus units) | `2,300` / **`1,250`** / `310`\* / — | `4,800` / **`2,250`** / `560`\* / — | `7,300` / **`3,350`** / `860`\* / — |
| **6. Locked `75% DEV` partition** (`25% VAULT_FINAL` sealed) | `1,725` / **`940`** / `235`\* / — | `3,600` / **`1,690`** / `420`\* / — | `5,475` / **`2,510`** / `645`\* / — |
| **7a. `H1: stable-TSS` stratum** ($|\Delta g_{\text{TSS}}^{\text{hom}}| \le 3\text{ bp}$, `DEV`) | `1,450` / **`560`** / `110`\* / — | `2,800` / **`1,010`** / `200`\* / — | `4,100` / **`1,450`** / `300`\* / — |
| **7b. Informative sequence-divergence subset** ($|\Delta\hat{\mu}_1 - \Delta\hat{\mu}_0| \ge 3\text{ bp}$ from predictors alone, `DEV`, all `S_indel0`) | **`170–350`**† / **`450–650`** / `140`\* / — | **`360–720`**† / **`850–1,200`** / `250`\* / — | **`550–1,100`**† / **`1,250–1,750`** / `380`\* / — |
| *Sensitivity: Gap-aware `S_indel_small` on `75% DEV` (Stage 3 × dedup × 0.75)* | `2,040` / **`1,440`** / `540`\* / — | `4,290` / **`2,790`** / `975`\* / — | `6,620` / **`4,180`** / `1,420`\* / — |

*\*`R3` Selection-Bias Flag:* Surviving `R3` aligned sets are heavily enriched for conserved TFBS islands and require a mandatory **Conservation-Ascertainment Diagnostic** comparing aligned vs unaligned 1:1 orthologs on phyloP/phastCons, TATA/motif density, TSS breadth, 5'-UTR length, and GC%, paired with `Tier F1` alignment-free comparison on all Stage-2 orthologs.  
*†`R1` Divergence-Floor Flag:* In `R1` (`<5%`), most promoters have `0–2` substitutions in `147 bp` (plus `17–48%` F1 allelic-SNP loss below `1.2%` divergence), so **all-pair primary scoring** is diluted by invariant loci unless variance is explicitly weighted by predictor variance $\operatorname{Var}(\Delta r_\ell)$ or evaluated across the full continuous predictor gradient (Agent F §2).

**Strategic Takeaway on the `N_dev >= 5,000` Track Floor:**
- **No single yeast species pair** (`~940` indel-free / `~1,440` bounded-indel `DEV` locus units in `R2`) and **no single fly pair** (`~1,690` / `~2,790`) clears `N_dev >= 5,000` alone!
- Even a single mammalian/plant `R2` pair reaches `~2,510` (`S_indel0`) to `~4,180` (`S_indel_small`) independent `DEV` loci.
- Therefore, Objective 4 MUST either (i) register a **multi-clade pooled panel** combining $\ge 3\text{--}5$ edge-disjoint `R1/R2` sister pairs (reaching `N_dev >= 5,000` independent locus-branch units, evaluated under two-way `orthogroup × branch` clustering), OR (ii) seek an explicit pre-outcome **O.J.R. floor waiver/ruling** (matching `Exp A`'s `2026-12-28` precedent) for single-pair compact-genome flagships (such as *S. cerevisiae* $\times$ *S. paradoxus* F1 hybrid) backed by demonstrated Stage-1A `MDE_80%` power!

---

## 5. Alignment-Free & Partially Alignment-Dependent Fallback Endpoints

When non-coding promoter DNA alignment fails (`Regime 4`, $>45\%$ divergence, or fast-evolving/TE-remodeled promoters in `Regime 3`), `Frame-H` collapses. We formalize two tiered fallbacks with exact algebraic bounds on what remains identifiable.

### 5.1 Tier F2 — Partially Alignment-Dependent Conserved-`ATG` Frame (Bridging Regimes 3 & 4)
Protein-coding N-termini remain unambiguously alignable far into Regime 4 (`>50–70%` neutral divergence). Restricting to 1:1 syntenic orthologs with (i) **conserved translation start codon `ATG`** ($c_{\text{ATG}, A} = c_{\text{ATG}, B}$ verified by $\ge 70\%$ N-terminal amino-acid identity over the first 20 codons with zero N-terminal gaps) and (ii) **zero annotated spliced 5'-UTR introns** between TSS and `ATG`:
- Let $L_{5'\text{UTR}, m} = s_m(g_{\text{ATG}, m} - g_{\text{TSS}, m}) > 0$ be the unspliced genomic 5'-UTR length, and $\Delta\text{UTR}_5 = L_{5'\text{UTR}, B} - L_{5'\text{UTR}, A}$.
- Measure `+1` dyad coordinate relative to the conserved `ATG`:
  $$x_{+1, m}^{\text{ATG}} \equiv s_m(g_{\text{dyad}, m} - g_{\text{ATG}, m}) = d_{+1, m} - L_{5'\text{UTR}, m}.$$
- **Exact Identity (Verified Algebraically):**
  $$\boxed{\Delta x_{+1}^{\text{ATG}} = \Delta d_{+1} - \Delta\text{UTR}_5 = \Delta g_{\text{dyad}}^{\text{hom}} + \Delta L_{\text{indel}}^{\text{ATG}\to\text{dyad}}}$$
  *(Sanity check: if `ATG=1000`, `dyad=960` fixed, and `TSS` shifts from `900` to `910`, then $\Delta d_{+1} = -10$, $\Delta\text{UTR}_5 = -10$, and $\Delta d_{+1} - \Delta\text{UTR}_5 = 0 = \Delta g_{\text{dyad}}^{\text{hom}}$!)*
- **What `Tier F2` Solves & Its Exact Residual Limitation:** `Tier F2` eliminates Failure Mode A (passive TSS shift) **and** Failure Mode B (TSS noise) **without requiring non-coding promoter alignment**. Two strict caveats apply:
  1. When the `+1` dyad lies *upstream* of `ATG` (long 5'-UTR), unobserved 5'-UTR indels ($\Delta L_{\text{indel}}^{\text{ATG}\to\text{dyad}}$) act as unaligned length noise (though zero-mean if unbiased, they blur 10.3-bp register $\Delta\phi$ and require `|\Delta\text{UTR}_5|` sensitivity stratification).
  2. When the `+1` dyad lies *inside* the N-terminal CDS (short-UTR yeasts/protists), $\Delta L_{\text{indel}}^{\text{ATG}\to\text{dyad}} = 0$ (exact ungapped homology!), **BUT** mandatory `A3` coding-frame / synonymous-codon / `3.00 bp` sentinel controls (`BLUEPRINT_TIER1_T_TSS.md` §3.2) are required before claiming non-coding rotational positioning rather than codon-context association!

### 5.2 Tier F1 — Fully Alignment-Free Orthogroup TSS-Relative Contrast
When neither promoter alignment nor conserved unspliced `ATG` anchoring holds (e.g., spliced 5'-UTR introns, N-terminal evolution, or deep eukaryotic comparisons like yeast vs fly vs plant):
- **Unit:** 1:1 protein/macro-synteny orthogroup $(\ell_A, \ell_B)$.
- **Target:** Evolution of TSS-relative `+1` dyad position $\Delta d_{+1, AB}^{\text{orth}} = d_{+1, B} - d_{+1, A}$ (and `Frame-RepSplit` TSS-relative distributional log-score contrast $\Delta g_{AB}^{\text{RepSplit}}$ — **NEVER unsplit TSS anchors!**).
- **Mandatory Conditioning Vector $\mathbf{Z}_{AB}$:**
  $$\mathbf{Z}_{AB} = \bigl(\Delta\text{UTR}_5,\; \Delta\text{breadth},\; \Delta\text{TATA/Inr},\; \Delta\text{expr},\; \Delta\text{GC}_{W},\; \Delta\text{AT-wave},\; \Delta\text{poly(dA:dT)},\; \Delta\text{NRL}_{\text{sp}},\; \Delta\text{arch}_{\text{div}},\; \Delta\text{assay}\bigr).$$
- **Exact Unidentified Remainder:** By Theorem 2.1, even after conditioning linearly/nonlinearly on $\mathbf{Z}_{AB}$, the residual still sums three unaligned terms:
  $$\Delta d_{+1, AB}^{\text{orth}} \mid \mathbf{Z}_{AB} = \bigl(\Delta g_{\text{dyad}}^{\text{hom}} - \Delta g_{\text{TSS}}^{\text{hom}} + \overline{\Delta L}_{\text{indel}}^{\text{TSS}\to\text{dyad}}\bigr) \;\Big|\; \mathbf{Z}_{AB}.$$
  Because $\Delta\text{UTR}_5$ is decoupled from $-\Delta g_{\text{TSS}}^{\text{hom}}$ by 5'-UTR introns, indels, and N-terminal divergence, conditioning on $\Delta\text{UTR}_5$ **reduces** but **does NOT eliminate** passive TSS migration.

### 5.3 Exact Statement of the Weaker Biological Claim Supported by `Tier F1`
- **STRICTLY PROHIBITED CLAIM under `Tier F1`:** *"Sequence-encoded 10.3-bp rotational signals predict evolutionary sliding of the `+1` nucleosome on homologous DNA independently of TSS relocation."*
- **PRECISE ADMISSIBLE CLAIM under `Tier F1` (conditional on passing `Frame-RepSplit`, matched-promoter signal exchange swap, and 77/91-rival frequency specificity):**
  > *"Across diverged eukaryotic orthologs lacking alignable promoter DNA, sequence-encoded 10.3-bp rotational signals predict evolutionary divergence in **promoter-relative TSS-to-`+1` dyad geometry** ($\Delta d_{+1, AB}$) beyond changes in 5'-UTR length, initiation breadth, core-promoter motif class, bulk GC/AT composition, poly(dA:dT) barriers, and species NRL. This reflects the **joint evolutionary co-alignment of initiation-site placement and `+1` chromatin phasing**—a composite of physical nucleosome repositioning, TSS migration onto pre-existing or co-evolved rotational registers, and spacer indel remodeling—without decomposing those three mechanisms individually."*

---

## 6. Phylogenetic Independence & Cross-Species `75% DEV / 25% VAULT_FINAL` Connected-Component Split

### 6.1 Eliminating Phylogenetic Pseudoreplication
With $S$ species in a clade (e.g., $S = 12$ budding yeasts), evaluating all $\binom{S}{2} = 66$ pairwise species contrasts catastrophically pseudoreplicates shared internal branches. An unrooted bifurcating tree of $S$ taxa contains only $2S - 3$ branches, at most $S - 1$ phylogenetically independent contrasts (PICs), and at most $\lfloor S/2 \rfloor$ strictly branch-disjoint terminal sister pairs.

**Three-Tier Phylogenetic Design Rule:**
1. **Primary Confirmatory Unit for `Frame-H` (`Obj 4`) — Strictly Edge-Disjoint Sister Pairs (Cherries):**
   - Select pairs $\mathcal{P} = \{(A_1, B_1), \dots, (A_K, B_K)\}$ whose paths on the fixed pre-registered species phylogeny are **strictly edge-disjoint** (zero shared internal branches; e.g., `(S.cer, S.par)`, `(K.lac, K.mar)`, `(S.pom, S.oct)`, `(D.mel, D.yak)`, `(A.tha, A.lyr)`, `(H.sap, M.mul)`).
   - **Mandatory Two-Way Variance Structure (`Orthogroup × Branch`):** Even when evolutionary branches are edge-disjoint, **the exact same conserved orthologous gene family** (e.g., ribosomal/histone/housekeeping genes) recurs across multiple clades! Treating $K \times N_{\text{orth}}$ pair-loci as independent inflates Type-I error if conserved gene classes share chromatin architecture across clades. Every multi-clade pooled test MUST use **two-way clustered variance / mixed effects** on `(orthogroup_family, independent_branch_study)` and report **leave-one-clade-out** and **leave-one-branch-out** stability.
   - **Scope Discipline (`B1`):** Because $K < 20$ independent evolutionary branches/studies in Stage 1, every multi-branch panel claim carries the explicit **`panel_restricted`** label (`TOL_AWS_75_25_MASTER_PLAN.md` §2.2 `B1(c)`): inference applies to the fixed pre-registered branch panel, never as an unrestricted universal Tree-of-Life slope.
2. **Outgroup-Polarized Terminal Contrasts (`((A, B), O)`):**
   - Using an external outgroup $O$ (on ILS-concordant loci only, §4.4) allows polarizing derived changes onto branch $P \to A$ vs $P \to B$ to test **evolutionary asymmetry** (e.g., lineage-specific remodeler/methylation loss).
   - **Anti-Double-Counting Rule:** Because $(A - \hat{P})$ and $(B - \hat{P})$ share estimation error in the inferred ancestor $\hat{P}$ (exact correlation $-1/2$ under $\hat{P} = \frac{1}{2}(A+B)$), the two daughter branches of one sister node do **NOT** constitute two independent branches; they supply **one** independent sister contrast $B - A$ (plus a separate directional polarization diagnostic only when $O$ has its own physical map).
3. **PICs / Measurement-Error-Corrected PGLS (Reserved for Multi-Species Alignment-Free Slopes):**
   - Standard unweighted Brownian PICs fail for Objective 4 sequence predictors because DNA sequences and circular phases are non-Euclidean, deep internal nodes fail promoter alignment (`R3/R4`), and physical map error $\sigma_{\text{meas}, m}^2$ varies `>10×` between chemical cleavage and MNase-seq.
   - For multi-species (`10–60+` species) comparative slopes on scalar summaries ($\bar{d}_{+1}$, `Q2`, `Q3`, or `Tier F1` traits), use **measurement-error-corrected PGLS** on a fixed pre-registered time/substitution tree with explicit variance-covariance matrix:
     $$\mathbf{\Sigma}_{\text{PGLS}} = \sigma_{\text{BM}}^2 \mathbf{C}_{\text{tree}} + \operatorname{diag}\bigl(\sigma_{\text{meas}, m}^2\bigr) + \sigma_{\text{study}}^2 \mathbf{J}_{\text{study}} + \sigma_{\text{assay}}^2 \mathbf{J}_{\text{assay}},$$
     marking any comparative slope **`UNIDENTIFIED`** whenever clade and assay/study blocks are collinear (`BLUEPRINT_TIER1_T_TSS.md` §6).

### 6.2 Cross-Species Syntenic-Orthogroup Connected-Component `75% DEV / 25% VAULT_FINAL` Min-Cut Split

#### Why Independent Per-Species Chromosome Splits Are Mathematically Broken
If species $A$ and species $B$ independently partition chromosomes `75% DEV / 25% VAULT_FINAL` across chromosomal translocations/fissions/fusions (e.g., Human vs Mouse, *S. cerevisiae* vs *K. lactis*, *D. melanogaster* vs *D. pseudoobscura*), then for a randomly rearranged orthologous pair $(\ell_A, \ell_B)$:
- $P(\text{both in DEV}) = 0.75^2 = \mathbf{56.25\%}$;
- $P(\text{both in VAULT\_FINAL}) = 0.25^2 = \mathbf{6.25\%}$ (**`4.0×` catastrophic collapse of confirmation sample size!**);
- $P(\text{straddling DEV} \leftrightarrow \text{VAULT\_FINAL}) = 2(0.75)(0.25) = \mathbf{37.50\%}$ (**catastrophic cross-species orthology leakage** if retained, or massive power destruction if dropped!).

#### The Multi-Species Syntenic-Orthogroup Connected-Component Min-Cut Protocol (Generalizing Locked *Paramecium* `B4`)
Construct the partition strictly from **reference genome assemblies, gene annotations, and sequence-only orthology/paralogy tables**—with **ZERO TSS data, ZERO nucleosome maps, and ZERO outcome peeking**—prior to any Stage-1 data decoding:

1. **Step 1 — Atomic Vertex Construction (Synteny-Bounded Macro-Blocks):**
   - For collinear sister pairs (e.g., *S. cerevisiae* $\times$ *S. paradoxus*, *D. melanogaster* $\times$ *D. simulans*), whole collinear chromosomes (or chromosome arms separated by rare translocations) serve directly as vertices.
   - For translocated clades (e.g., Human $\times$ Mouse, *S. cerevisiae* $\times$ *K. lactis*, Maize $\times$ Sorghum), where `~100–300` reciprocal translocations would collapse whole chromosomes into a single **100% giant component** (identical to the `93.5%` WGD1+WGD2 giant-component collapse discovered in `BLUEPRINT_TIER1_PARAMECIUM_EXPB.md` §3.1), partition each genome strictly at **conserved reciprocal translocation breakpoints** into synteny-bounded macro-blocks (merging micro-blocks $< 200\text{ kb}$ in yeasts or $< 2\text{ Mb}$ in metazoans/plants with their collinear syntenic partner).
2. **Step 2 — Hard (Atomic) vs Soft (Min-Cut) Dependency Graph $G = (V, E_{\text{hard}} \cup E_{\text{soft}})$:**
   - **Hard atomic edges $E_{\text{hard}}$ (NEVER cut — exact `0.000%` leakage):**
     1. Every **1:1 syntenic ortholog pair** $(\ell_A \leftrightarrow \ell_B)$ (guaranteeing both orthologs land together in `DEV` or together in `VAULT_FINAL`).
     2. Every **physical-proximity / spatial-ACF link** (promoters within $\le \max(10\text{ kb}, 2 L_{\text{ACF}})$ on the same chromosome, automatically keeping all divergent `< 1 kb` pairs and overlapping halos indivisible).
     3. Every **recent WGD1 ohnolog syntenic block** (`RBH >= 50%` identity, $\ge 3$ collinear anchors within $\le 15$-gene gap, per locked `B4`).
   - **Soft edges $E_{\text{soft}}$ (minimized by min-cut, residual cuts masked):**
     1. Ancient paralog / WGD2–WGD3 / multi-gene family homology links (`35–80%` protein identity across distinct syntenic blocks),
     2. Physical adjacency across translocation breakpoints (minimizing total breakpoint cuts).
3. **Step 3 — Giant-Component Check & Deterministic Constrained Kernighan-Lin Min-Cut:**
   - Compute connected components $\{C_1, \dots, C_M\}$ of $(V, E_{\text{hard}})$.
   - **Mandatory Giant-Component Gate:** Require largest component weight $w_{\max} < 0.15$ (strictly $< 0.25$) of total annotated 1:1 orthologs and bp, and **Kish effective independent component count** $N_{\text{eff}} = (\sum_k n_k)^2 / \sum_k n_k^2 \ge 20$ in `DEV` and $\ge 8$ in `VAULT_FINAL`. If a rare complex rearrangement fuses blocks above `15%`, move ONLY the translocation-breakpoint edges (never an ortholog pair or divergent locus!) to $E_{\text{soft}}$.
   - Run **deterministic greedy + Kernighan-Lin 1-flip / 2-swap min-cut refinement** (lexicographic tie-breaking on component IDs; zero nondeterminism) minimizing $\sum_{(u,v)\in E_{\text{soft}}, P(u)\neq P(v)} w_{uv}$ subject to simultaneous balance constraints across every participating species $m$:
     - `VAULT_FINAL` share of 1:1 syntenic ortholog pairs $\in [24.0\%, 26.0\%]$ (`DEV` $\in [74.0\%, 76.0\%]$),
     - `VAULT_FINAL` share of assembled nuclear bp $\in [23.0\%, 27.0\%]$ per species,
     - `DEV` vs `VAULT_FINAL` GC% and coding-fraction difference within $\pm 1.5\%$ per species.
4. **Step 4 — Three-Layer Hard Seal & Pre-Decoding Guard:**
   - **Exact `0.000%` 1:1 ortholog straddling:** Recovers the full **`25.0%` `VAULT_FINAL`** confirmation sample (`4.0×` higher than naive independent splits' `6.25%`!) with zero cross-split orthology leakage.
   - **Pre-Registered `VAULT_FINAL` Paralogy-Exclusion Mask:** Any `VAULT_FINAL` ortholog pair whose gene has a residual cut `E_soft` paralog (`>= 50%` protein identity or ancient WGD ohnolog) in `DEV` is recorded in an immutable SHA256-hashed `VAULT_FINAL` exclusion list **before** any outcome access (exact generalization of *Paramecium* `B4`).
   - **Breakpoint Boundary Halo Mask:** Hard-mask every promoter within $\pm \max(10\text{ kb}, 2 L_{\text{ACF}})$ of any cut translocation breakpoint from BOTH `DEV` and `VAULT_FINAL`.
   - **First-Line Parser Allow-List Guard (`0` AST `assert`s, `python3 -O` clean):** Enforce `check_partition_allowlist(species, chrom, pos)` as the very first statement in every parser loop **before** decoding sequence bases, TSS tags, or physical map counts. Lock the full component manifest + paralogy exclusion list + SHA256 digest in `splits/` prior to Stage-1 access.
5. **Step 5 — Non-Retroactivity & Inheritance Law for Previously Locked or Exposed Genomes:**
   - **Case 1 (Both species fresh):** Build a fresh `75% DEV / 25% VAULT_FINAL` syntenic-orthogroup min-cut split from scratch.
   - **Case 2 (One species carries an existing locked 3-way split — e.g., `sacCer2/3`, `hg38`, `mm9`, `W22 v2`):** **NEVER modify or overwrite the existing split (`TOL_AWS_75_25_MASTER_PLAN.md` §2.1)!** Instead, **project the locked split onto the fresh sister species $B$ via the syntenic orthology graph**: syntenic blocks in $B$ orthologous to `DEV_A` are constrained to `DEV_B`; blocks orthologous to `VAULT_A` are constrained to `VAULT_B` (if unspent for Objective 4) or excluded (if spent!); any block in $B$ straddling `DEV_A` and `VAL_DEV_A`/`VAULT_A` across a translocation is **hard-excluded** from cross-species scoring.
   - **Case 3 (One species is whole-genome exposed — e.g., `dm6`, `ce11`, *S. pombe* `ASM294v2`):** Any single-species arm on the exposed genome stays strictly `CALIBRATION_ONLY`. A cross-species Objective 4 contrast pairing an exposed genome with a genuinely untouched sister (e.g., *S. pombe* $\times$ *S. octosporus*, *D. melanogaster* $\times$ *D. yakuba*) MUST receive an **explicit pre-outcome O.J.R. eligibility ruling** before any confirmation claim (default: `DEV_CALIBRATION_AND_EXPLORATORY` unless a fresh sister pair without exposed members is used for confirmation!).
6. **Step 6 — Residual `B1` Cross-Split Batch / Library Coupling Closure:**
   - Syntenic-orthogroup min-cut eliminates **locus, spatial, ortholog, and paralog leakage** (`0.000%`), **NOT** shared experimental batch/library/F1-hybrid coupling ($\rho > 0$) between `DEV` and `VAULT_FINAL` chromosomes (`TOL_AWS_75_25_MASTER_PLAN.md` §2.2 `B1`: at $\rho = 0.2$, `VAULT_FINAL` null error inflates `3.30×` from `2.5%` to `8.26%` conditional on $Z_{\text{dev}} = 3.0$).
   - Therefore, every Objective 4 track MUST enforce ALL four `B1` requirements before unsealing `VAULT_FINAL`: (a) strictly `DEV`-frozen predictor, sign, mask, and nuisance parameters (zero refitting on `VAULT_FINAL`); (b) calibrated `DEV` null error under biological-replicate/component clustering; (c) single-shot 1-sided fixed-parameter confirmation at $\alpha_{\text{conf}} = 0.025$ (dividing by family size $M_{\text{fam}}$ if joined with Objectives 1–3; **zero** `Z_pool > Z_dev` testing); and (d) explicit `panel_restricted` scope whenever $< 20$ independent evolutionary branches/studies exist.

---

## 7. Stage-1 Verification & Stipulation-S1 Visual Audit Checklist for Objective 4

Before any Stage-1 Objective 4 alignment or evolutionary displacement verdict is issued, committed regenerating scripts MUST produce and verify:
1. **Unit & Coordinate Parity Suite (`python3 -O`, `0` AST `assert`s):** Reverse-complement, strand-sign flip (`+1` vs `-1`), 0-based half-open fragment midpoint `(a+b-1)/2`, exact Theorem 2.1 gap-aware accounting identity ($\Delta d_{+1} \equiv \Delta g_{\text{dyad}}^{\text{hom}} - \Delta g_{\text{TSS}}^{\text{hom}} + \overline{\Delta L}_{\text{indel}}$ to machine precision), dual-TSS mask invariance (mutating masked core bases leaves all sequence features bitwise identical), and `0.000%` cross-split orthology leakage check.
2. **Mandatory Oracle-Fail Suite:**
   - `Oracle 1 (Fixed-Dyad / Moving-Start Placebo)`: Naive TSS-relative pipeline MUST falsely pass; `Frame-H` MUST return exact zero.
   - `Oracle 2 (TSS-Jitter Injection)`: Unsplit TSS-relative pipeline MUST show spurious positive gain matching Theorem 3.2; `Frame-RepSplit` MUST return calibrated null.
   - `Oracle 3 (Indel-Compression Probe)`: Evaluating 10.3-bp phase on gapped MSA columns MUST fail; native-DNA `S_indel0` / gap-aware projection MUST remain calibrated.
   - `Oracle 4 (F1 Allelic-SNP-Sparsity Probe)`: Uncorrected F1 counts on naked gDNA with uneven SNP density MUST show spurious shift; $O_{\text{allelic}}(u)$ + DNA-input normalization MUST return null.
3. **Mandatory Stipulation-S1 Plots (`AGENTS.md` §2 Rule 11, for O.J.R. visual inspection):**
   - `fig_s1_obj4_<pair>_homologous_overlay.png`: Physical dyad profiles of species $A$ and $B$ overlaid in **`Frame-H` homologous coordinates** alongside sequence-predicted shifts for `H1: stable-TSS` vs `H2: shifted-TSS` and the `Placebo-1` fixed-dyad/moving-start control.
   - `fig_s1_obj4_<pair>_attrition_and_ascertainment.png`: Empirical attrition waterfall + `R3` conservation-ascertainment balance (aligned vs unaligned orthologs) + dual-aligner coordinate discordance distribution.
   - `fig_s1_obj4_<pair>_f1_cis_trans.png` *(for F1 hybrid pairs)*: Allele-resolved F1 displacement ($\Delta_{\text{cis}}$) vs parental-minus-F1 ($\Delta_{\text{trans}}$) and allelic-observability $O_{\text{allelic}}(u)$ diagnostic.
