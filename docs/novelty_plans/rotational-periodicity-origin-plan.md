# Why does the genome have a 10 bp periodicity? A map-free cross-eukaryote mutation–drift–selection decomposition

Project plan, drafted 24 Dec 2026; critically reviewed and revised 24 Dec 2026. Built on the Corduroy engine (`weft-phase` v1.1.0).

## Second review and recommended next experiment

**Read [Does evolution preserve the face of DNA presented to histones?](rotational-periodicity-second-review.md) before implementing §§3–8.** This is a proposed change in scientific direction. The first review is retained below as a record. No new split or analysis is authorised here.

My priority is to predict where a later substitution will restore a disrupted rotational setting, then test that prediction directly on ancestral and descendant DNA. Two changes can restore the GC count equally well yet differ in their effect on the exposed DNA face. The decisive control is whether the preferred spacing reverses with the direction of the second change. In parallel, use independent losses of plant gene-body methylation to ask whether reduced CpG turnover preserves rotational order.

Three issues change the earlier feasibility verdict.

- The proposed WW/SS step score is exactly zero for every A↔T and G↔C change. Its conservative-class power forecasts and four-phase sign test need replacement.
- Ancestral-twin subtraction estimates a preference relative to available sites. Estimating net creation or erosion requires the change in the sequence itself across all mutation opportunities.
- The proposed fly final arm 3L has prior DEV exposure. Reconcile the split history and the existing human and yeast seals before any new outcome access.

The [second review](rotational-periodicity-second-review.md) gives the estimands, physical validation, competing explanations, primary literature, evidence requirements and decision sequence. The numerical forecasts and proposed go/no-go rules below remain historical proposals pending a new registration.

---

## Review Status & Changelog (24 Dec 2026)

**Overall Verdict for Flagship (*Nature* / *Science* / *Cell*) Submission:** **`HOLDS WITH MAJOR REVISIONS`**

The core strategic insight—using Corduroy's map-free rotational phase axis to put mutational input, standing polymorphism, and lineage divergence onto a single coordinate frame across mapped and unmapped species—is genuinely novel and unavailable to map-based tools (`mutperiod`, physical dyad overlays). However, **the original draft would have failed in Week 1** due to a zeroed-out DSP estimator, a population-genetic sign/confounding flaw in the gBGC hypothesis, `>100×` underpowering of a single human chromosome for weak rotational selection, a `VAULT_FINAL` split-governance violation (`chr20`), and two garbled primary citations.

### Summary of What Held, What Was Revised, and What Was Explicitly Rejected

| Component | Verdict | Technical Reason & Action Taken |
|---|---|---|
| **Core comparative $N_e$ decomposition (§1, §3, §6)** | **HOLDS (UPGRADED)** | Reconciling selection in high-$N_e$ species (Langley et al. 2014), minor-groove mutation asymmetry (Pich et al. 2018), and mammalian WW/SS depletion (Wright & Cui 2019) under one unified Li–Bulmer law across an $N_e \times \text{5mC}$ species gradient is flagship-grade biology enabled uniquely by map-freeness. |
| **Linear `Δ_template = proj(alt, W12) − proj(ref, W12)` (§3)** | **REJECTED → REPLACED** | **Identically zero** under Corduroy's masked GLS (`|t| > M`, $M \ge 5$ bp in `weft_phase/dsp.py` and `rust/corduroy-core/src/dsp.rs`) because an SNV at $x = 0$ modifies only steps $t = \pm 0.5$. Even unmasked ($M = 0$), linear differencing cancels all flanking bases $|t| \ge 1.5$ (ignoring local nucleosome phase), and applying Kirchhoff-whitened $\mathbf{w}_{12} = \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}$ to a 2-step delta flips `CC`/`GG` real weights (`+0.0029` in $\boldsymbol{\mu}$ vs. `−0.81` in $\mathbf{w}_{12}$). Replaced with the **Leave-Center-Out Split-Support Cross-Spectrum ($S_i$)** pairing masked flanking phase ($|t| > 5$ bp, $\mathbf{w}_{12}$) with Boltzmann frequency-normalised central step change ($t = \pm 0.5$, $\mathbf{g}_{16} = \operatorname{diag}(\bar{\mathbf{p}})^{-1}\boldsymbol{\mu}_{16}$ and parameter-free `WW−SS`). |
| **Twin matching on `hg38 REF` & Rademacher sign-flips (§3, §4)** | **REJECTED → REPLACED** | Matching local twins on `REF` matches ancestral 3-mers at low DAF (`AC = 1`) but derived 3-mers at high DAF, manufacturing a fake DAF slope under pure neutrality. Macro-block Rademacher flips test $\mathbb{E}[S_i] = 0$ (which already rejects at `DAF → 0` when mutation input is periodic), not flatness across DAF. Replaced with **ancestral-3-mer twin matching** and **within-192-ancestral-context DAF regression slopes ($\beta_{\mathrm{DAF}}$)** tested via `100 kb` (human LD) / `10 kb` (fly/yeast) block bootstrap and within-context DAF permutation. |
| **§4 `chr20` phase "non-monotonicity" (`+169° → +157° → −160°`)** | **REJECTED AS ARTEFACT** | Inspection of `results/v2_vault_final_ktwins.json`, `arms_dev.json` (`chr22`), and `valdev_replication.json` (`chr18`) shows `+157.1° → −159.6°` (`+200.4°`) is merely `(-180°, +180°]` branch-cut wrapping across `180°` (a `31.2°` arc inside `45°–57°` 95% CIs; `chr22` and `chr18` also sit at `180°`), `R_nb` bounce (`4.86 → 11.81 → 2.50`) is extreme-value noise in `max_SB`, and the underlying VCF scan was unpolarised `REF`-only location periodicity. |
| **"gBGC writes the 10 bp periodicity" (§1, §3, §9)** | **REJECTED AS GENERATOR → KEPT AS CONFOUND/TEST** | By exact Li–Bulmer equilibrium, $\operatorname{logit} p_S^*(t) = \ln[\mu_{W\to S}(t)/\mu_{S\to W}(t)] + B(t) + 4N_e s_{\mathrm{rot}}(t)$. Phase-blind meiotic gBGC ($B(t) = B_0$) has **zero 10.3 bp Fourier component** (`W→S` reinforces `SS` at `0°` but destroys `WW` at `180°`, where more ancestral `W` bases sit; moreover meiotic SPO11 DSBs lack 10.3 bp periodicity and RAD51/DMC1 filaments erase nucleosome twist). However, uniform gBGC shifts the `W→S` / `S→W` ratio across DAF, creating a **Simpson's-paradox DAF trend** if `W↔S` is pooled without conditioning on exact 192 mutation classes. |
| **Human single-chromosome (`chr20`) Week-1 pilot (§4, §8)** | **REJECTED (GOVERNANCE + POWER)** | **(1) Split violation:** `chr20` is a permanently spent `VAULT_FINAL` chromosome (`splits/human_chrom_splits.tsv`, `AGENTS.md` §2 Rule 4). Relocated strictly to the 11 human `DEV` autosomes. **(2) Power failure:** Using Corduroy's measured single-window $\lambda_{12} = 0.3243$, human `W→W + S→S` common SNPs have $\gamma_{\mathrm{MDE},80\%} \approx 5.8$ on one chromosome and $\approx 0.41$ across all 11 `DEV` autosomes, whereas realistic human $\gamma = 4N_e s \approx 4\times 10^{-4}\text{--}4\times 10^{-3}$ ($N_e \approx 10^4$) lies in the neutral-drift regime. **Fix:** Co-lead the Week-1 pilot with ***Drosophila melanogaster* (`dm6` `DEV`, $N_e \approx 10^6$, $\gamma \approx 0.2\text{--}0.4$, $Z \approx 3.3\text{--}6.5$ in `W→W + S→S` alone)** alongside **all 11 Human `DEV` autosomes** (testing 5mC `CpG → TpG` minor-groove-out mutational erosion + maternal-histone vs. paternal-protamine phased DNMs). |
| **§7 Histone–DNA rank-12 eigenvector conservation** | **HOLDS WITH FIX** | Confirmed unrun in `manuscript/draft.md`. Must compare frequency-normalised $\mathbf{g}_{16} = \operatorname{diag}(\bar{\mathbf{p}})^{-1}\boldsymbol{\mu}_{16}(f_0)$ (or common-covariance-whitened vectors) rather than raw $\mathbf{w}_{12} = \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}_{16}$, which is distorted `3–4×` at `CG` by mammalian CpG depletion, and must separate H4S47C chemical maps from MNase maps (`manuscript/draft.md` §2.5 GC-bias divergence). |
| **§10 Backup 1 (XR-seq + Damage-seq phase prediction of unknown signatures) & Backup 2 (Ancient DNA)** | **BOTH REJECTED → REPLACED** | **§10.1:** NER XR-seq excises variable 24–30 nt oligomers (requiring a known lesion motif for 1 bp centering; 25 bp binned tracks alias at ~10.3 bp per Corduroy Supplementary Note 1 §4), and 1 observed mutation phase cannot solve 2 unknowns ($\phi_{\mathrm{damage}}, \phi_{\mathrm{repair}}$). **§10.2:** Ancient DNA ~10 bp nucleosomal fragmentation and deamination periodicity was published over a decade ago (Pedersen et al. *Genome Res* 2014; Sawyer et al. 2012; Hanghøj et al. 2016, 2019). **Replacement co-headline / backup:** **Maternal Oocyte (100% Histone) vs. Paternal Sperm (~90% Protamine) Phased Human *De Novo* Mutation Geometry**, integrated directly into Stage 1. |
| **Primary citations (§1, References)** | **CORRECTED** | `"Babbitt & Langley 2014"` corrected to **Langley, Karpen & Langley (2014)** (*Babbitt is not an author*). `"Chen X et al. 2015"` untangled into **Chen et al. (2012, *Science*)** and **Xing & He (2015, *GBE*)**, noting both studied 147 bp core-vs-linker occupancy GC%, not 10.3 bp rotational periodicity. Added verified DOIs and missing prior art (Kenigsberg et al. 2010; Prendergast & Semple 2011; Warnecke et al. 2013; Glémin et al. 2015; Halldorsson et al. 2019). |

---

## 1. The biological puzzle and unified hypothesis

Nucleosomal DNA carries an ~10.3 bp rotational periodicity—AT-rich (`WW`: `AA/TT/AT/TA`) dinucleotides enriched where the minor groove bends inward toward the histone octamer (`180°`) and GC-rich (`SS`: `GG/CC/GC/CG`) dinucleotides enriched where the minor groove faces outward (`0°`)—known since Satchwell, Drew & Travers (1986). Four decades later, three major empirical results remain unreconciled:

| Empirical observation | Primary evidence | Scope & unresolved gap |
|---|---|---|
| **Natural selection maintains rotational alleles in flies** | Periodic divergence and site-frequency spectra (SFS) shifted toward nucleosome-preferred alleles across *D. melanogaster* introns and intergenic DNA | Langley, Karpen & Langley (*PLOS Genet* 2014); single high-$N_e$ species (`~10^6`) using an S2 MNase map (see also yeast compensatory selection in Kenigsberg et al. *PLOS Comput Biol* 2010 and human mapped-dyad DAF skews in Prendergast & Semple *Genome Res* 2011) |
| **Damage/repair asymmetry creates 10 bp mutation periodicity** | Somatic and germline mutation rates oscillate at ~10 bp with minor-groove orientation in humans and *Arabidopsis*; simulations proposed mutation bias writes eukaryotic `AT/CG` periodicity | Pich et al. (*Cell* 2018); relied on physical nucleosome maps and did not test whether human germline `CpG → TpG` vs. non-CpG directional fluxes actually *reinforce* or *erode* standing `SS`-out / `WW`-in amplitude (note: Chen et al. *Science* 2012 and Xing & He *GBE* 2015 established mutation-driven GC% only at the **147 bp core-vs-linker occupancy scale**, not 10.3 bp rotational phase, while Warnecke et al. *PLOS Comput Biol* 2013 argued neither static mutation nor static selection fits without nucleosome repositioning) |
| **Mammalian genomes are depleted of 10.3 bp WW/SS periodicity** | Coding and intronic 10.3 bp `WW/SS` power is systematically weaker in mammals than in flies, worms, fungi, and plants | Wright & Cui (*NAR* 2019); descriptive sequence observation with no population-genetic mechanism |

### The exact Li–Bulmer chromatin periodicity law

At rotational coordinate $t \in [-73, +73]$ bp relative to a nucleosome dyad, let $\mu_{W\to S}(t)$ and $\mu_{S\to W}(t)$ denote directional mutation rates, $B(t) = 4 N_e b(t)$ scaled GC-biased gene conversion (gBGC), and $4 N_e s_{\mathrm{rot}}(t)$ weak selection for rotational wrapping affinity. Under weak-mutation / weak-selection stationary equilibrium (Li 1987; Bulmer 1991; Glémin et al. 2015), equilibrium GC log-odds satisfies:

$$\operatorname{logit} p_S^*(t) = \underbrace{\ln \frac{\mu_{W\to S}(t)}{\mu_{S\to W,\mathrm{non\text{-}CpG}}(t) + m_{\mathrm{5mC}}\,\mu_{\mathrm{CpG}\to\mathrm{TpG}}(t)}}_{\text{1. Net directional mutation/repair input}} + \underbrace{B(t)}_{\text{2. Meiotic gBGC}} + \underbrace{4 N_e s_{\mathrm{rot}}(t)}_{\text{3. Drift-gated rotational selection}}$$

Taking the 10.3 bp Fourier projection ($f_0 = 1/10.3\ \mathrm{bp}^{-1}$) exposes three sharp, falsifiable predictions that define this project:

1. **Canonical phase-blind gBGC ($B(t) = B_0$) cannot generate 10.3 bp periodicity ($\mathcal{F}[B_0](f_0) = 0$).** Uniform `W → S` transmission advantage pushes `W → S` alleles toward fixation *both* at minor-groove-out (`0°`, where `SS` is favoured) and at minor-groove-in (`180°`, where `WW` is favoured and more ancestral `W` bases sit). Because meiotic SPO11 double-strand breaks show no 10.3 bp rotational periodicity (Corduroy Supplementary Note 1 §4) and resection wraps single-stranded DNA into RAD51/DMC1 nucleoprotein filaments (~18.6 bp/turn) prior to heteroduplex mismatch repair, gBGC acts primarily as a **macro-scale composition-shift confound** across allele frequency rather than a 10.3 bp writer—unless chromatinised mismatch repair itself exhibits a recombination-linked 10.3 bp phase $B_{10.3} \neq 0$, which our design tests explicitly.
2. **5mC CpG hypermutability actively *erodes* 10.3 bp periodicity in methylated genomes.** In Corduroy's human benchmarks, `CpG → TpG` (`S → W`) mutations peak at **minor-groove-out (`0°`)** (`SBS1`: `+4.1°`; `1000G` rare CpG: `−6.4°`), destroying `CG`/`SS` precisely where nucleosomes prefer `SS`, whereas non-CpG mutations (`S → W` and `W → S` together) peak at **minor-groove-in (`180°`)** and partially cancel in the ratio $\mu_{W\to S}(t)/\mu_{S\to W}(t)$. Heavy germline 5mC methylation + small $N_e$ directly predicts the mammalian `WW/SS` depletion of Wright & Cui (2019).
3. **Purifying/stabilising rotational selection scales linearly with $N_e$ across eukaryotes.** For a realistic single-base mechanical wrapping cost $s \sim 10^{-8}\text{--}10^{-7}$, scaled selection $\gamma = 4 N_e s$ is effectively neutral in humans ($\gamma \sim 4\times 10^{-4}\text{--}4\times 10^{-3}$ at $N_e \approx 10^4$) but selectively active in *Arabidopsis* ($N_e \approx 2.5\times 10^5$, $\gamma \sim 0.01\text{--}0.1$), *Drosophila* / *Anopheles* ($N_e \approx 10^6$, $\gamma \sim 0.04\text{--}0.4$), and yeast ($N_e \approx 10^7$, $\gamma \sim 0.4\text{--}4$).

---

## 2. Why Corduroy is uniquely positioned to solve this

1. **Map-free comparative reach.** Only a handful of model organisms possess base-pair chemical dyad maps (`H4S47C`), and somatic maps fail in the germline (human HeLa H4S47C dyad overlay is null on `1000G` non-CpG variants, $p = 0.33$, whereas Corduroy map-free projection detects them cleanly at $p \le 0.001$; `manuscript/draft.md` Table 1). Map-freeness unlocks polymorphism panels across arbitrary $N_e$ and methylation regimes (*Anopheles*, *Capsella*, *Heliconius*, great apes, maize, outbred flies).
2. **Exact separation of flanking phase from central mutation context.** Corduroy's masked weighted-GLS projector (`|t| > M` bp) estimates the surrounding 10.3 bp rotational phase of each variant from flanking sequence completely free of the mutated nucleotide itself, while `1:8` ancestral-trinucleotide-matched local twins (`200–500` bp, adaptive `200–1,500` bp fallback) cancel local GC isochores and $k$-mer background.
3. **Fast, audited Rust/Python engine.** `corduroy-core` scores millions of 147 bp windows and `1:8` twin pools in minutes on 12 threads (`<7 GB` RAM), making multi-species whole-genome SFS decompositions computationally trivial.

---

## 3. Corrected mathematical formulation: the Leave-Center-Out Split-Support Estimator

### 3.1 Why naive `proj(alt, W12) − proj(ref, W12)` fails

In `weft_phase/dsp.py` (`build_masked_gls_matrix`, `proj_gls_batch`) and `rust/corduroy-core/src/dsp.rs`, the projection matrix $\mathbf{P}^{(M)} \in \mathbb{C}^{146 \times F}$ sets $P^{(M)}_{t, f} \equiv 0$ for all masked steps $|t| \le M$ (with bundled templates defined at $M \in \{5, 6, 10, 12, 15\}$ bp). Because a point mutation at $x = 0$ alters only the two central dinucleotide steps $t \in \{-0.5, +0.5\}$, linear masked differencing gives $\text{proj}(\text{alt}, \mathbf{w}_{12}) - \text{proj}(\text{ref}, \mathbf{w}_{12}) \equiv 0$ identically. Conversely, setting $M = 0$ cancels every unchanged flanking step $|t| \ge 1.5$ by linearity, yielding a static 3-mer lookup table independent of local nucleosome phase. Finally, applying the 146-step inverse-covariance filter $\mathbf{w}_{12} = \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}$ to a 2-step point change introduces Kirchhoff boundary sign inversions (`CC` and `GG` have positive harmonic enrichment $\operatorname{Re}\mu = +0.0029$ at dyad centres on mouse `DEV`, yet $\operatorname{Re} w_{12} = -0.81$, mis-scoring `CCC → CTC` as $+1.16 > 0$).

### 3.2 Exact non-circular per-variant statistic ($S_i$)

Whether a derived mutation $a_i \to b_i$ at $x = 0$ moves sequence $i$ *toward* ($S_i > 0$) or *away from* ($S_i < 0$) local nucleosome rotational alignment is governed by the **quadratic cross-term** between the **unmasked flanking rotational field** ($|t| > M$, default $M = 5$ bp) and the **central dinucleotide free-energy step change** ($t \in \{-0.5, +0.5\}$):

1. **Ancestral-matched flanking rotational field ($|t| > 5$ bp):**
   Using the bundled mouse ESC rank-12 filter $\mathbf{w}_{12}^{(M=5)}$ (normalised so $\mathbf{w}_{12}^H (\boldsymbol{\mu}_{\mathrm{dyad}} - \boldsymbol{\mu}_{\mathrm{ctrl}}) = +1 + 0i$, where phase $0^\circ$ corresponds to minor groove **OUT** at $x = 0$ and $180^\circ$ to minor groove **IN**), compute the complex flanking projection at $f_0 = 1/10.3\ \mathrm{bp}^{-1}$ and subtract up to $K = 8$ local valid-147-bp twins $\{p_{i,k}\}_{k=1}^{K_i}$ in $\pm[200, 500]$ bp (fallback $\pm[200, 1500]$ bp if $\bar{K}_{\mathrm{eff}} < 4$) matched strictly on the **ancestral central trinucleotide** $(x_{i,-1}, a_i, x_{i,+1})$:

   $$d_{\mathrm{flank}, i}(f_0) = Z_{\mathrm{flank}, i}^{(M=5)}(f_0) - \frac{1}{K_i} \sum_{k=1}^{K_i} Z_{\mathrm{flank}, p_{i,k}}^{(M=5)}(f_0) \in \mathbb{C}$$

   *(Never match twins on the reference allele `REF`: because $P(\text{REF} = \text{derived}) = \text{DAF}$, `REF`-matched twins drift systematically from ancestral-matched to derived-matched with increasing DAF, manufacturing a spurious linear DAF slope under strict neutrality.)*

2. **Boltzmann frequency-normalised central step change ($t \in \{-0.5, +0.5\}$):**
   Let $\boldsymbol{\mu}_{16}(f_0) = \mathbb{E}_{\mathrm{dyad}}[Z_{16}^{(M=0)}(f_0)] - \mathbb{E}_{\mathrm{ctrl}}[Z_{16}^{(M=0)}(f_0)]$ and $\bar{p}_d$ be the background dinucleotide frequencies on mouse `DEV` controls. The per-dinucleotide rotational log-enrichment harmonic weight is $g_d = \mu_d(f_0) / \bar{p}_d \in \mathbb{C}$ (satisfying exact $\mathrm{C}_2$ reverse-complement conjugate symmetry $g_{\mathrm{revcomp}(d)} = g_d^*$ and preserving positive minor-groove-out real parts for `GC`, `CG`, `CC`, and `GG` and negative real parts for `AA`, `TT`, `TA`, and `AT`). For mutation $(x_{i,-1}, a_i, x_{i,+1}) \to (x_{i,-1}, b_i, x_{i,+1})$, define:

   $$\delta g_{\mathrm{center}, i}(f_0) = \sum_{t \in \{-0.5, +0.5\}} \left[ g^*\!\left(d_{i,t}^{\mathrm{der}}\right) - g^*\!\left(d_{i,t}^{\mathrm{anc}}\right) \right] e^{-2\pi i f_0 t} \in \mathbb{C}$$

   Alongside $\mathbf{g}_{16}$, always report the **zero-parameter biophysical `WW−SS` central weight** $g_d^{\mathrm{WW\text{-}SS}} \in \{-1\text{ (WW)},\ 0,\ +1\text{ (SS)}\}$ to prove results do not depend on any trained weight vector at the focal site.

3. **Signed rotational alignment change:**

   $$S_i = \operatorname{Re}\!\left[ \delta g_{\mathrm{center}, i}(f_0) \cdot \overline{d_{\mathrm{flank}, i}(f_0)} \right] \in \mathbb{R}$$

   **Sign check across all phases:**
   - Dyad at $\delta = 0$ ($x = 0$ is minor-groove-OUT, $\mathbb{E}[d_{\mathrm{flank}}] = +1$): `AA → GC` gives $\delta g_{\mathrm{center}} > 0 \implies S_i > 0$ (reinforces `SS`-out); `CG → TG` gives $\delta g_{\mathrm{center}} < 0 \implies S_i < 0$ (erodes `SS`-out).
   - Dyad at $\delta = \pm 5.15$ bp ($x = 0$ is minor-groove-IN, $\mathbb{E}[d_{\mathrm{flank}}] = -1$): `GC → AA` gives $\delta g_{\mathrm{center}} < 0 \implies (-)\cdot(-) = S_i > 0$ (reinforces `WW`-in); `AA → GC` gives $S_i < 0$ (erodes `WW`-in).
   - Dyad at $\delta = -2.575$ bp ($+90^\circ$ strand-asymmetric `CC`/`GG` flank, $\mathbb{E}[d_{\mathrm{flank}}] = +i$): creating a dinucleotide with $g_d^* = +i$ gives $\operatorname{Re}[(+i)(-i)] = +1 > 0$.

### 3.3 Three-stage life-history decomposition & Simpson-proof inference

| Life-history stage | Data | Target estimand |
|---|---|---|
| **1. Mutational input** | Phased human *de novo* mutations (`Halldorsson 2019` + `Jónsson 2017` + `CEPH`, stratified maternal oocyte vs. paternal sperm) and `AC = 1` singletons | Net mutational flux $\bar{S}_{\mathrm{input}} = \sum_c w_c^{\mathrm{mut}} \bar{S}_{c,\mathrm{input}}$ and equilibrium Fourier prediction $\widehat{\operatorname{logit} p_S^{\mathrm{mut}}}(f_0)$: does mutation alone write or erode standing periodicity? |
| **2. Standing polymorphism** | Unfolded SFS (`DAF ≤ 0.50` primary cut via `est-sfs` multi-outgroup posteriors + outgroup-free folded `MAF` check) across *Drosophila*, human `DEV`, *Arabidopsis*, yeast, *Anopheles* | **Within-192-context DAF slope** $\beta_{\mathrm{DAF}}$: post-mutation evolutionary filtering by selection vs. phase-modulated gBGC |
| **3. Lineage fixation** | Lineage-specific substitutions via 3-species outgroup parsimony / ML (`D. mel` vs. `D. sim`/`D. yak`; human vs. chimp/gorilla/orangutan EPO) | Excess $\bar{S}_{\mathrm{fixed}} - \bar{S}_{\mathrm{input}}$ conditioned on identical 192 ancestral contexts |

**Eliminating gBGC Simpson's paradox:** Never regress $S_i$ on DAF across a pooled `W ↔ S` mixture. Because $\bar{S}_{W\to S} \neq \bar{S}_{S\to W}$ whenever mutation rates are phase-biased, even completely phase-blind uniform gBGC ($B_0 > 0$) alters the `W→S : S→W` mixture proportion across DAF and manufactures a spurious pooled DAF slope. Instead, fit all DAF regressions **strictly within each of the 192 oriented ancestral trinucleotide mutation classes** $c = (x_{-1} a x_{+1} \to b)$ (plus macro-block GC/composition covariates `M0`):

$$S_i = \alpha_{c(i)} + \boldsymbol{\theta}^\top \mathbf{M}_{0,i} + \beta_{G(c(i))} \, \mathrm{DAF}_i + \varepsilon_i$$

aggregating slopes $\beta_G$ separately across four disjoint mechanistic groups $G$:
1. **`W → W` + `S → S` (`A↔T`, `G↔C` GC-conservative transversions):** **100% immune to uniform and phase-modulated gBGC** — pure test of rotational natural selection.
2. **`W → S` (non-CpG):** tests selection $+ B_{10.3}$.
3. **`S → W` (non-CpG):** tests selection $- B_{10.3}$.
4. **`CpG → TpG` (`CG → TG/CA`):** isolated hypermutable methylation stratum.

**Null calibration (replacing Rademacher flips for DAF tests):** Rademacher block flips test $\mathbb{E}[S_i] = 0$ (appropriate only for Stage-1 mutational input). For Stage-2/3 DAF slopes, compute CIs via **LD-safe genomic macro-block bootstrap** (`100 kb` blocks in human to respect genealogical LD across common SNPs; `10 kb` blocks in *Drosophila* and yeast) and $p$-values via **within-(192-context × recombination-tercile × macro-block-GC) permutation of DAF labels** (`1,000` draws).

### 3.4 Exact discriminating predictions (2×2 factorial controlling for background selection)

Because background selection (BGS) reduces local $N_e(r)$ in low-recombination regions, true weak selection ($\gamma(r) = 4 N_e(r) s$) *also* correlates positively with recombination rate $r$ unless local $N_e$ is controlled! Every recombination model must therefore control simultaneously for the BGS *B*-statistic (`Murphy et al. 2022` in human; `Elyashiv et al. 2016` in *Drosophila*), local `GC%` (`M0` cubic), and exclude $\pm 5$ kb around mapped crossover hotspots (`Halldorsson 2019` crossover mutagenesis):

| Force | $\bar{S}_{\mathrm{input}}$ (DNMs / `AC=1`) | Within-context $\beta_{\mathrm{DAF}}$ in `W→W / S→S` | Within-context $\beta_{\mathrm{DAF}}$ in `W→S` vs. `S→W` | Partial slope with recomb. $r$ (at fixed $B_{\mathrm{BGS}}$) | Scaling with species $N_e$ |
|---|---|---|---|---|---|
| **Pure mutation/repair bias** | $> 0$ (unmethylated) or $< 0$ (5mC CpG erosion) | $0$ | $0$ in both | $0$ | Invariant to $N_e$; tracks 5mC & repair repertoire |
| **Uniform phase-blind gBGC ($B_0$)** | — | $0$ | **$0$ within each of the 192 contexts** *(nonzero only in unconditioned `W↔S` pools!)* | $0$ within context | Tracks $4 N_e b_0$ on macro-GC%, zero 10.3 bp writing |
| **Phase-modulated gBGC ($B_{10.3}$)** | — | **$0$** | Opposite-sign shift if asymmetric, or confined strictly to `W↔S` | Positive with $r$ at fixed $B_{\mathrm{BGS}}$ | Tracks recombination × mismatch repair |
| **Rotational natural selection** | Any | **$> 0$** | **$> 0$ in BOTH `W→S` and `S→W`** | Scales with $B_{\mathrm{BGS}}$ (local $N_e$), **not** $r \mid B_{\mathrm{BGS}}$ | **Monotonic increase across $N_e$ ($10^4 \to 10^7$)** |

---

## 4. Analytical power audit & why the pilot MUST co-lead with *Drosophila* + Human `DEV`

### 4.1 Re-evaluating the `chr20` motivating table (governance & circular-wrap audit)

The original draft motivated a `chr20` pilot from `manuscript/draft.md` Supplementary Table S3 (`1000G` on `chr20`). Two immediate corrections apply:
1. **`chr20` is a permanently spent `VAULT_FINAL` chromosome** (`splits/human_chrom_splits.tsv`: `VAULT_FINAL = {chr2, chr8, chr10, chr16, chr20}`). Per `AGENTS.md` §2 Rules 4 & 6, zero exploratory or pilot work may touch `chr20` (or `chr18` in `VAL_DEV`, both present in `/home/oliver/code/WEFT/data/germline/`). All human development must use the **11 `DEV` autosomes** (`chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`) with `is_held_out("human", chrom)` as line 1 of every parser loop.
2. **The `chr20` phase table shows constant `180°` minor-groove-in location periodicity, not an allele-frequency phase jump.** Comparing `DEV` (`chr22`), `VAL_DEV` (`chr18`), and `VAULT_FINAL` (`chr20`) from `investigations/k_twins_power/results/` and `results/v2_vault_final_ktwins.json`:

| Split / chrom | `AC = 1` non-CpG ($\phi$, 95% CI, `amp`) | `AC = 2–5` non-CpG ($\phi$, 95% CI, `amp`) | `AF ≥ 5%` non-CpG ($\phi$, 95% CI, `amp`) | Interpretation |
|---|---|---|---|---|
| `DEV` (`chr22`) | $+180.0^\circ$ `[+149°, −151°]`, `0.040` | $-177.8^\circ$ `[+163°, −158°]`, `0.065` | $+175.3^\circ$ `[+141°, −154°]`, `0.060` | All 3 within $5^\circ$ of $180^\circ$ |
| `VAL_DEV` (`chr18`) | $-170.1^\circ$ `[+173°, −153°]`, `0.051` | $+174.5^\circ$ `[+156°, −165°]`, `0.045` | $+170.2^\circ$ `[+139°, −157°]`, `0.039` | All 3 within $10^\circ$ of $180^\circ$ |
| `VAULT` (`chr20`) | $+169.2^\circ$ `[+145°, −165°]`, `0.036` | $+157.1^\circ$ `[+134°, +179°]`, `0.044` | $-159.6^\circ$ `[+171°, −132°]`, `0.052` | Branch-cut wrap across $\pm 180^\circ$ (`31°` arc inside `45°–57°` CIs) |

Moreover, the existing `1000G` scan used unpolarised `ALT` frequencies (the cached VCF contains no `AA` ancestral tag) and scored `REF` sequence around variant *coordinates* without evaluating `ALT` alleles.

### 4.2 Exact Poisson-Random-Field (PRF) power calculation for `W→W + S→S`

Under weak selection $|\gamma_i| = |4 N_e s_i| \ll 1$, the unfolded PRF site-frequency density satisfies $f(x; \gamma_i) \propto x^{-1}[1 + \frac{1}{2}\gamma_i x + O(\gamma_i^2)]$. Between common (`DAF ∈ [5%, 50%]`, $\bar{x} \approx 0.18$) and rare (`AC = 1–5`, $\bar{x} \approx 0$) variants, the standardized shift in $S_i$ is:

$$d_{\mathrm{Cohen}} = \frac{\mathbb{E}[S_i \mid \mathrm{common}] - \mathbb{E}[S_i \mid \mathrm{rare}]}{\mathrm{SD}(S_i)} \approx \frac{\gamma_0 \Delta\bar{x}}{2} \cdot \operatorname{Corr}(S_i, u_i)$$

From Corduroy's measured mouse template noncentrality $\lambda_{12}^{(M=5)} = 0.3243$ (`weft_phase/data/mouse_esc_templates_v1.json`), single-window 1D flanking noise variance with $1:8$ twins is $\sigma_{\mathrm{flank}}^2 = (1 + \frac{1}{8})\frac{1}{\lambda_{12}} = 3.47$. With germline phased-nucleosome occupancy fraction $f_{\mathrm{occ}} \approx 0.25$ in human ($\operatorname{Var}(u_i) \approx 0.125 \implies \operatorname{Corr}(S_i, u_i) \approx 0.186$) and $f_{\mathrm{occ}} \approx 0.45$ in *Drosophila* ($\operatorname{Corr}(S_i, u_i) \approx 0.25$), 80% power ($Z = 2.8$, two-sided $\alpha = 0.05$) requires $N_{\mathrm{eff,comm}} \approx 27,100 / \gamma_0^2$ (human) and $15,000 / \gamma_0^2$ (fly):

| Pilot arm | Masked neutral common `W→W + S→S` SNPs (`DAF ∈ [5%, 50%]`) | `MDE_80%` on $\gamma_0 = 4 N_e s$ | Realistic biological $\gamma_0$ ($s \sim 5\times 10^{-8}$) | Expected $Z$ (`W→W + S→S` alone) | Power verdict |
|---|---:|---:|---:|---:|---|
| Human single chrom (e.g. `chr22`, low-$r$ tercile) | `~700` | **`6.2`** | `0.002` | `~0.001` | **DEAD (`>1,000×` underpowered)** |
| Human **all 11 `DEV` autosomes** (`51.15%` `hg38`) | `~160,000` (`~53k` low-$r$) | **`0.41`** (`0.71` low-$r$) | `0.002` (ceiling `≤0.08`) | `< 0.5` | **Expected drift-null control for selection; well-powered (`Z > 8`) for Stage-1 mutational erosion!** |
| ***D. melanogaster* `DEV` (`chr2L + chr3R`, DPGP3 `ZI`)** | `~200,000` (`~380k` full autosomes; ~0 gBGC allows `~1.5M` all-SNP check) | **`0.27`** (`0.14` all SNPs) | **`0.20–0.40`** | **`2.1–4.1` (`DEV` `W→W+S→S`); `4.1–8.2` (all `DEV` SNPs)** | **WELL-POWERED POSITIVE SELECTION ARM** |
| ***S. cerevisiae* `DEV` (`8 chroms`, 1,011 Yeast Genomes, 4D sites)** | `~65,000` 4D synonymous SNPs | **`0.35`** | **`0.50–1.50`** | **`4.0–12.0`** | **HIGH-POWER HIGH-$N_e$ ANCHOR** *(requires synonymous-codon null)* |

**Strategic conclusion:** Do **not** gate the project on detecting selection in human `W→W / S→S`—population genetics predicts human `W→W / S→S` *should* be flat! Instead, run a **Week-1 Dual-Species Pilot** pairing **Human `DEV` (11 autosomes: mutational input erosion + maternal/paternal phased DNMs + drift baseline)** with ***D. melanogaster* `DEV` (`chr2L + chr3R`: high-$N_e$, 5mC-free, gBGC-minimal selection positive control)**.

---

## 5. Confounds & mandatory defences (ranked by false-positive risk)

1. **Ancestral-allele misidentification (highest false-positive risk).**
   - *Exact bias direction:* Under neutral SFS $f(x) \propto 1/x$, an outgroup homoplasy rate $\varepsilon$ produces high-DAF mispolarisation probability $P(\text{err} \mid \text{DAF} = x) = \frac{\varepsilon x}{(1-\varepsilon)(1-x) + \varepsilon x}$ (`15.5%` at $x = 0.90$ for $\varepsilon = 2\%$; **`55%` at CpG** for $\varepsilon = 12\%$). Because swapping `anc ↔ der` negates $\delta g_{\mathrm{center}, i}$ ($S_i^{\mathrm{obs}} = -S_i^{\mathrm{true}}$), **if mutational input erodes periodicity ($\bar{S}_{\mathrm{rare}} < 0$), mispolarised rare variants at $\text{DAF} > 0.50$ flip positive ($+ |\bar{S}_{\mathrm{rare}}|$), manufacturing a fake selection-like rise with DAF!**
   - *Three mandatory defences:* (a) Infer probabilistic ancestral states with **`est-sfs`** (Keightley & Jackson 2018; 3 primate outgroups for human, *D. simulans* + *D. yakuba* for fly) accounting explicitly for CpG/rate heterogeneity; (b) **restrict the primary linear DAF slope test to $\text{DAF} \le 0.50$** (capping non-CpG mispolarisation below $2\%$ while retaining $>85\%$ of segregating sites); and (c) verify with an **outgroup-free folded-MAF test** ($\text{MAF} = q \in (0, 0.5)$, scaling major-minus-minor alignment $S_i^{\mathrm{maj-min}}$ by the demographic neutral expectation $\frac{f_0(1-q) - f_0(q)}{f_0(1-q) + f_0(q)}$).
2. **Reference-allele twin bias & gBGC Simpson's paradox.**
   - Solved structurally in §3.2–§3.3: match all local twins strictly on **ancestral central 3-mers** (never `REF`) and estimate DAF slopes **strictly within the 192 ancestral trinucleotide mutation classes** alongside `M0` window-composition cubics (`GC_frac`, `G_count`, `A_count`, `distinct_3mer_count`; `AGENTS.md` §2 Rule 8).
3. **Background selection (BGS), LD clustering, and mutagenic crossovers.**
   - Recombination rate $r$ co-varies with local $N_e$ (via BGS), GC isochores, open chromatin, and crossover-proximal DNMs (`Halldorsson et al. 2019` showed elevated `S↔W`/CpG mutagenesis within `1–40 kb` of crossovers). Exclude $\pm 5$ kb (`±40 kb` sensitivity) around mapped crossovers/hotspots, control explicitly for BGS *B*-maps in all recombination models, and resample `100 kb` LD-safe blocks in human (`10 kb` in fly/yeast).
4. **5mC CpG deamination & germline chromatin remodelling (protamine replacement).**
   - Keep `CpG → TpG` in a dedicated stratum throughout, stratify methylated vs. unmethylated CpGs (sperm/oocyte WGBS), and use phased human DNMs (`Halldorsson 2019`, `Jónsson 2017`, `CEPH`) to contrast **maternal oocyte DNMs (100% histone-packaged arrest)** against **paternal DNMs (spermatogonial histone mitosis vs. late spermiogenesis ~90% protamine replacement)**.
5. **Purifying selection on coding/regulatory function & coding 3-bp / 10.8-bp $\alpha$-helix periodicity.**
   - In large genomes (human, fly, *Arabidopsis*, *Anopheles*, maize), restrict primary analyses to putatively neutral non-coding sequence (`Umap k50 == 1.0`, outside exons, splice sites, RepeatMasker, TRF, and Zoonomia/phastCons conserved elements; note intronic vs. intergenic stratification per Langley et al. 2014). In compact coding-dense *S. cerevisiae* (`~73%` coding), restrict to 4-fold degenerate synonymous sites and enforce Corduroy's **synonymous-codon permutation null** to eliminate 3-bp reading-frame and 10.8-bp amphipathic $\alpha$-helix signals (`ROADMAP.md` §2).
6. **Variant calling error in singletons.**
   - Separate `AC = 1` from `AC = 2–5` and trio-validated DNMs; verify that excluding `AC = 1` (`DAF ∈ [AC=2, 50%]`) leaves $\beta_{\mathrm{DAF}}$ unchanged.

---

## 6. The comparative $N_e \times \text{5mC}$ panel (where this becomes a flagship paper)

Lock fresh single-axis chromosome splits (`~50% DEV / ~25% VAL_DEV / ~25% VAULT_FINAL`, SHA256-hashed in `splits/SPLIT_PROTOCOL.md` before `CP1`) across six core species spanning three orders of magnitude in $N_e$ and both 5mC regimes:

| Species & cohort | Approx. $N_e$ | Germline 5mC CpG? | Physical map status | Proposed single-axis `DEV` / `VAL_DEV` / `VAULT_FINAL` split | Primary role |
|---|---:|---|---|---|---|
| **Human** (`1000G` 30× `DEV` → `gnomAD v4.1` AWS; deCODE/CEPH phased DNMs; Ensembl 10-primate EPO) | `~10^4` | **Heavy (~70–80%)** | HeLa somatic H4S47C (`GSE296340`, null in germline) | Existing locked `splits/human_chrom_splits.tsv` (`11 / 6 / 5` autosomes) | Low-$N_e$ drift anchor + 5mC minor-groove-out erosion + maternal vs. paternal DNM chromatin test |
| **Great apes** (Primate / Great Ape Genome Project: chimp, gorilla, orangutan) | `1–4 × 10^4` | **Heavy** | **None** (100% map-free) | Orthologous human-synteny autosome split | Independent low-$N_e$ mammalian replication |
| ***Arabidopsis thaliana*** (1001 Genomes + *A. lyrata* / *B. stricta* outgroups) | `~2.5 × 10^5` | **Moderate (CG/CHG/CHH, TE-focused)** | Leaf MNase comparator | `DEV: Chr1,3` (`45.2%`) / `VAL: Chr2,4` (`32.1%`) / `VAULT: Chr5` (`22.7%`) | Intermediate-$N_e$ plant bridge (re-testing Pich 2018 with signed $S_i$) |
| ***Zea mays*** (Maize HapMap3 + *Tripsacum* / *Sorghum* outgroup) | `~5 × 10^5` | **Very heavy** | Shoot MNase comparator | Odd/even syntenic autosome split (`Chr1,3,5,7,9` `DEV` vs. `2,6,10` `VAL` vs. `4,8` `VAULT`) | Critical factorial test: **high 5mC + moderate-high $N_e$**! |
| ***Drosophila melanogaster*** (DPGP3 Zambian `ZI` `n=197` + *D. sim* / *D. yak*) | `~1.5 × 10^6` | **Absent (~0%)** | S2 MNase (`S2_nucleosome_map.bed` local!) | `DEV: chr2L,3R` (`51.6%`) / `VAL: chr2R` (`23.5%`) / `VAULT: chr3L` (`24.9%`) *(autosomes only; `chrX` separate)* | **Co-lead positive selection anchor** (~0 gBGC, 0 5mC, recovers & generalizes Langley 2014 map-freely) |
| ***Anopheles gambiae*** (Ag1000G Phase 3 + *A. christyi* / *A. epiroticus*) | `~2 × 10^6` | **Absent (~0%)** | **None** (100% map-free) | `DEV: 2L,3R` / `VAL: 2R` / `VAULT: 3L` | **Unmapped high-$N_e$ insect discovery arm** |
| ***Saccharomyces cerevisiae*** (1,011 Yeast Genomes + *S. paradoxus* / *S. mikatae*, 4D sites) | `~10^7` | **Absent (~0%)** | H4S47C (`GSE36063` local / `GSE97290`) | Existing locked `splits/yeast_chrom_splits.tsv` (`8 / 4 / 4` chroms) | Extreme high-$N_e$ ceiling |

**The headline figure:** Plot within-context `W→W + S→S` selection slope $\beta_{\mathrm{DAF}}$ against $\log_{10} N_e$ across all 7 clades alongside mutational-input net alignment $\bar{S}_{\mathrm{input}}$ against germline 5mC CpG methylation level. That 2D phase diagram separates drift-dominated methylated mammals (mutational erosion, flat DAF slope) from selection-maintained high-$N_e$ unmethylated eukaryotes (positive DAF slope scaling with $N_e$, plus maize testing whether high $N_e$ rescues heavy 5mC erosion).

---

## 7. Supporting panel: universal conservation of the intrinsic histone–DNA bending vector

Confirmed **unrun** in `manuscript/draft.md` (which trained $\mathbf{w}_{12}$ solely on mouse ESC H4S47C dyads and transferred it frozen). Training species-specific 16-dinucleotide harmonic vectors across ~1 Gyr of evolution makes an ideal Figure 1 / Extended Data anchor—**provided two confounds uncovered in our code audit are controlled**:

1. **Separate Boltzmann binding preference $\mathbf{g}_{16}$ from host background covariance $\boldsymbol{\Sigma}_{12}^{-1}$.** In `sandbox_phase_mc.py`, $\mathbf{w}_{12} = \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}_{16} / (\boldsymbol{\mu}_{16}^H \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}_{16})$ divides by background dinucleotide variance. Because mammals are 4-fold CpG-depleted ($\bar{p}_{\mathrm{CG}} \approx 0.01$ vs. `0.035–0.045` in yeast/fly/worm), raw $\mathbf{w}_{12}[\mathrm{CG}]$ is artificially inflated `3–4×` in mouse/human even if physical histone–`CG` free energy is identical. Compare **frequency-normalised harmonic enrichment $\mathbf{g}_{16}^{(s)} = \operatorname{diag}(\bar{\mathbf{p}}^{(s)})^{-1}\boldsymbol{\mu}_{16}^{(s)}(f_0)$** (and common-covariance $\boldsymbol{\Sigma}_{\mathrm{mouse},12}^+ \boldsymbol{\mu}_{16}^{(s)}$).
2. **Do not mix H4S47C chemical cleavage with MNase cleavage.** Corduroy Pillar 3 (`manuscript/draft.md` §2.5, Fig. 5a–d) proved opposite GC-isochore biases between chemical cleavage and MNase ($\Delta\rho = +0.118$). Compare **chemical-vs-chemical** (`human GSE296340`, `mouse GSE82127`, `S. cerevisiae GSE36063/GSE97290`, *S. pombe* `GSE57179` — all 4 have base-pair H4S47C maps!) separately from **MNase-vs-MNase** (`human GSE36979`, `mouse GSE82127 MNase`, `fly S2`, `worm`, `Arabidopsis`), using paired same-cell mouse `GSE82127` chemical vs. MNase to bound assay shift.

---

## 8. Data sources, local cache reuse, compute sizing & staged kill gates

### 8.1 Local assets already cached (`0 MB` download; `AGENTS.md` §2 Rule 3)

- **Human (`hg38`):** `/home/oliver/data/weft_shared/hg38.fa.gz`, `data/ref/hg38_k50.umap.bed.gz`, `data/ref/hg38_simpleRepeat.txt.gz`, `/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz`, `data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz` (`1.23M` `DEV` dyads), and `/home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz` (`345 MB` `DEV` `chr22` unit-test file — **hard-block `chr18` and `chr20` in that directory!**).
- ***Drosophila* (`dm6`) & *C. elegans* (`ce11`):** `/home/oliver/data/weft_phase_ext/dm6/` (`dm6.fa.gz`, `dm6_whole147_mask.npz` exact 100-bit 50-mer mask, `S2_nucleosome_map.bed`, `rmsk.txt.gz`, `simpleRepeat.txt.gz`) and `/home/oliver/data/weft_phase_ext/ce11/` — **already staged**.
- **Mouse (`mm9`) & Yeast (`sacCer2`):** `data/ref/mm9_dev.fa.gz`, `data/staged/mouse_gse82127_{chem,mnase}_dev_*`, `data/ref/sacCer2_chromFa.tar.gz`, `data/staged/yeast_gse36063_dev_*` — **already staged for §7**.

### 8.2 New downloads for Stage-1 Dual-Species Pilot (`~7.5 GB` total, strictly `≤ 15 GB` WSL2 ceiling)

1. ***Drosophila* `DEV` (`~2.0 GB`):** DPGP3 Zambian (`ZI`, `n=197`) VCFs from Drosophila Genome Nexus (`http://www.johnpool.net/genomes.html`), UCSC `dm6` aligned *D. simulans* (`droSim2`) + *D. yakuba* (`droYak3`) chains/nets for `est-sfs`, Comeron et al. (2012) recombination map, Elyashiv et al. (2016) BGS *B*-map, FlyBase `dm6` GFF3.
2. **Human `DEV` 11 autosomes (`~5.5 GB`):** Stream sites-only `(chrom, pos, ref, alt, ac, an)` from EBI 1000G NYGC 30× FTP (`ftp.1000genomes.ebi.ac.uk/.../20201028_3202_raw_GT_with_annot/`, writing `<1.2 GB` `DEV`-only compressed TSVs), Ensembl GRCh38 10-primate EPO ancestral FASTA (`homo_sapiens_ancestor_GRCh38.tar.gz`, `0.9 GB`) + UCSC `panTro6`/`gorGor6`/`ponAbe3` outgroup bases (`~1.5 GB`), `Halldorsson 2019` (`Science eaau1043`, `200.4k` `hg38` DNMs + genetic map) + `Jónsson 2017` + `CEPH` phased DNMs (`<60 MB`), `Murphy et al. 2022` `hg38` BGS *B*-map (`20 MB`), GENCODE v44 + Zoonomia `phyloP` / `phastCons` neutral masks (`~1.5 GB`).

### 8.3 Compute sizing (`AGENTS.md` §4 compliance)

- **Stage-1 Pilot (`CP0`–`CP1` on `DEV` — Local WSL2 12T):** `~1.5M` fly `DEV` SNPs + `~6M` human `DEV` SNPs + `230k` human DNMs scored via vectorised Python / `corduroy-core` Rayon threads in **`~8–15 min` wall time**, **`<8 GB` RAM**, **`~7.5 GB` scratch** (well inside `12T × 1h`, `<12 GB` RAM, `<15 GB` scratch).
- **Stage-2 Scale-Up (Post-`AUDIT 1` — AWS EC2 Spot `c6i.8xlarge`):** Mandatory AWS Spot escalation (`~2–4 spot hours`, `<$5`) when streaming `gnomAD v4.1` (`~250 GB` human sites VCFs) and staging the full 7-clade comparative VCF/outgroup panel (`>40 GB` raw).

### 8.4 Staged execution plan & hard Go / No-Go kill gates

1. **`CP0` (Days 1–3, `DEV` only — Governance, Splits, Oracles & Power Lock):**
   - Lock new species chromosome splits in `splits/SPLIT_PROTOCOL.md`; enforce line-1 `VAULT_FINAL`/`VAL_DEV` guards.
   - Measure spatial ACF of $S_i$ and `DAF_i` (`40 bp – 200 kb`) to verify `100 kb` (human) and `10 kb` (fly/yeast) block independence.
   - **Pass 4 synthetic & real-genome oracle checks (`Kill/Fix Gate`):**
     - *(O1)* Planted phase-aligned vs. anti-aligned mutations recover exact $+1 / -1$ signs across all phases $0^\circ, \pm 90^\circ, 180^\circ$ under both $\mathbf{g}_{16}$ and `WW−SS`.
     - *(O2)* Within-192-context DAF-permutation null holds empirical FPR $\le 0.065$ on real human `DEV` and fly `DEV` sequences.
     - *(O3 — Oracle-fail #1)* Unconditioned `REF`-twin matching and unconditioned `W↔S` pooling under injected uniform gBGC ($B_0 = 0.5$) **fail** (`FPR > 0.50`), while ancestral-3-mer matching + within-192-context regression stay calibrated (`FPR ≤ 0.065`).
     - *(O4 — Oracle-fail #2)* Injected `2%` non-CpG / `12%` CpG outgroup mispolarisation manufactures a false DAF slope on naive `DAF ∈ (0, 1)`, which is eliminated by `est-sfs` + `DAF ≤ 0.50` and the folded-MAF check.
2. **`CP1` (Days 4–8, `DEV` only — Dual-Species Smoke & Kill Gate):**
   - Run §7 chemical-dyad $\mathbf{g}_{16}$ conservation (`mouse`, `human`, `S. cerevisiae`, `S. pombe`) + Stipulation-S1 plots.
   - Run Stage 1–3 decomposition on **Human `DEV`** (deCODE/CEPH phased DNMs + `1000G` + EPO) and ***D. melanogaster* `DEV`** (DPGP3 `ZI` + `est-sfs`).
   - **Hard `CP1` Go / No-Go Rules:**
     - **Flagship GO (*Nature* / *Science* / *Nature Genetics*):** (a) *Drosophila* `DEV` shows $\beta_{\mathrm{DAF}} > 0$ ($p \le 0.01$, robust in `W→W + S→S`, `DAF ≤ 0.50`, folded-MAF, and `M0` composition-cubic controls, confirmed on S2 dyad Stipulation-S1 overlay), **AND** (b) Human `DEV` shows minor-groove-out 5mC `CpG → TpG` mutational erosion ($\bar{S}_{\mathrm{CpG,DNM}} < 0$, $p \le 0.001$) with drift-attenuated `W→W + S→S` $\beta_{\mathrm{DAF}} \approx 0$. Proceed to `AUDIT 1` freeze and 7-clade comparative AWS sweep.
     - **Mid-Tier Pivot (*Genome Res* / *NAR* / *MBE*):** *Drosophila* `W→W + S→S` is flat ($\beta_{\mathrm{DAF}} \approx 0$ despite 80% power for $\gamma \ge 0.27$), proving even high-$N_e$ rotational periodicity is mutation/repositioning-driven rather than selectively maintained (refuting Langley et al. 2014 with superior local-twin controls!). Publish focused fly + human + yeast falsification without full 7-clade expansion.
     - **Hard KILL (`KILL_REPORT.md`):** Apparent signals in *both* species collapse under `est-sfs` / `DAF ≤ 0.50` polarisation controls or `M0` composition baselines. Stop cleanly at Week 2.
3. **Stage 2 & Confirmatory Audits (Weeks 3–8):**
   - Clear `AUDIT 1` (`DEV` freeze), run 7-clade comparative panel + `gnomAD v4.1` on AWS Spot, replicate once on `VAL_DEV` (`AUDIT 2`), and unseal `VAULT_FINAL` once (`AUDIT 3`) before Mode C manuscript preparation.

---

## 9. Assessment of §10 backup ideas (explicit rejections & replacement)

1. **Original Backup 1 — Damage-seq vs. XR-seq phase decomposition to predict unknown mutational signatures: `REJECTED`.**
   - *Why:* First, human NER XR-seq excises variable **24–30 nt oligomers**; locating the damaged base to 1 bp requires filtering reads for a *known* lesion motif (e.g. dipyrimidines for UV), whereas 25 bp binned XR-seq tracks (`GSE67941`) create aliasing artefacts inside the ~10.3 bp band (`manuscript/draft.md` Supplementary Note 1 §4). Second, rotational phase is 1D circular (`OUT ~0°` vs. `IN ~180°`, already mapped across 14 COSMIC signatures in Corduroy Fig. 2a): one observed signature phase cannot algebraically identify two unknown components ($\phi_{\mathrm{damage}}, \phi_{\mathrm{repair}}$) for an unknown mutagen lacking paired Damage-seq. Third, UV/tobacco/BER rotational damage-vs-repair interplay is already well covered (Hu et al. 2017; Pich et al. 2018; Brown et al. 2018; Morledge-Hampton & Wyrick 2021).
2. **Original Backup 2 — Ancient DNA fragmentation & terminal deamination rotational phase: `REJECTED FOR FLAGSHIP`.**
   - *Why:* ~10 bp nucleosomal fragmentation periodicity and post-mortem cytosine deamination nucleosome/methylation mapping in ancient genomes were established over a decade ago (Sawyer et al. *PLOS ONE* 2012; Pedersen et al. *Genome Res* 2014; Hanghøj et al. *GigaScience* 2019). Map-free scoring of extinct species lacking reference maps is at most a brief methods vignette, not a standalone high-impact paper.
3. **Recommended Integrated Co-Headline / Standalone Backup — Phased Maternal Oocyte (Histone) vs. Paternal Sperm (Protamine) Human *De Novo* Mutagenesis:**
   - *Why it works:* Human oocytes sit for decades packaged 100% on histones, whereas ~90% of sperm chromatin replaces histones with toroidal protamines during late spermiogenesis (retaining ~4–10% nucleosomes at developmental loci), while pre-meiotic spermatogonial stem cells divide mitotically on histones with paternal age. Scoring `~230,000` parentally phased human WGS DNMs (`Halldorsson 2019` + `Jónsson 2017` + `CEPH`) by parental origin, paternal age slope, and sperm-histone-retained vs. protamine domains requires `<60 MB` of open tables, runs locally in `<2 min`, directly supplies Stage 1 ("Mutational Input") of the main plan, and stands on its own if the comparative leg narrows.

---

## References (verified & corrected)

- Brown AJ, Mao P, Smerdon MJ, Wyrick JJ, Roberts SA (2018) Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* 14(11):e1007823. https://doi.org/10.1371/journal.pgen.1007823
- Bulmer M (1991) The selection-mutation-drift theory of synonymous codon usage. *Genetics* 129(3):897–907. https://doi.org/10.1093/genetics/129.3.897
- Chen X, Chen Z, Chen H, Su Z, Yang J, Lin F, Shi S, He X (2012) Nucleosomes suppress spontaneous mutations base-specifically in eukaryotes. *Science* 335(6073):1235–1238. https://doi.org/10.1126/science.1217580
- Comeron JM, Ratnappan R, Bailin S (2012) The many landscapes of recombination in *Drosophila melanogaster*. *PLOS Genetics* 8(10):e1002905. https://doi.org/10.1371/journal.pgen.1002905
- Cui F, Chen L, LoVerso PR, Zhurkin VB (2014) Prediction of nucleosome rotational positioning in yeast and human genomes based on sequence-dependent DNA anisotropy. *BMC Bioinformatics* 15:313. https://doi.org/10.1186/1471-2105-15-313
- Elyashiv E, Sattath S, Hu TT, Strutsovsky A, McVicker G, Andolfatto P, Coop G, Sella G (2016) A genomic map of the effects of linked selection in *Drosophila*. *PLOS Genetics* 12(8):e1006130. https://doi.org/10.1371/journal.pgen.1006130
- Glémin S, Arndt PF, Messer PW, Petrov D, Galtier N, Duret L (2015) Quantification of GC-biased gene conversion in the human genome. *Genome Research* 25(8):1215–1228. https://doi.org/10.1101/gr.185488.114
- Halldorsson BV, Palsson G, Stefansson OA, Jonsson H, Hardarson MT, Eggertsson HP et al. (2019) Characterizing mutagenic effects of recombination through a sequence-level genetic map. *Science* 363(6425):eaau1043. https://doi.org/10.1126/science.aau1043
- Hanghøj K, Renaud G, Albrechtsen A, Orlando L (2019) DamMet: ancient methylome mapping accounting for errors, true variants, and post-mortem DNA damage. *GigaScience* 8(4):giz025. https://doi.org/10.1093/gigascience/giz025
- Hu J, Adebali O, Adar S, Sancar A (2017) Dynamic maps of UV damage formation and repair for the human genome. *Proceedings of the National Academy of Sciences* 114(26):6758–6763. https://doi.org/10.1073/pnas.1706522114
- Jónsson H, Sulem P, Kehr B, Kristmundsdottir S, Zink F, Hjartarson E et al. (2017) Parental influence on human germline de novo mutations in 1,548 trios from Iceland. *Nature* 549:519–522. https://doi.org/10.1038/nature24018
- Keightley PD, Jackson BC (2018) Inferring the probability of the derived vs. the ancestral allelic state at a polymorphic site. *Genetics* 209(3):897–906. https://doi.org/10.1534/genetics.118.301120
- Kenigsberg E, Bar A, Segal E, Tanay A (2010) Widespread compensatory evolution conserves DNA-encoded nucleosome organization in yeast. *PLOS Computational Biology* 6(12):e1001039. https://doi.org/10.1371/journal.pcbi.1001039
- Langley SA, Karpen GH, Langley CH (2014) Nucleosomes shape DNA polymorphism and divergence. *PLOS Genetics* 10(7):e1004457. https://doi.org/10.1371/journal.pgen.1004457
- Li WH (1987) Models of nearly neutral mutations with particular implications for nonrandom usage of synonymous codons. *Journal of Molecular Evolution* 24:337–345. https://doi.org/10.1007/BF02134132
- Morledge-Hampton B, Wyrick JJ (2021) mutperiod: analysis of periodic mutation rates in nucleosomes. *Bioinformatics* 37(20):3657–3658. https://doi.org/10.1093/bioinformatics/btab355
- Murphy DA, Elyashiv E, Amster G, Sella G (2022) Broad-scale variation in human genetic diversity levels is predicted by purifying selection on coding and non-coding elements. *eLife* 11:e76065. https://doi.org/10.7554/eLife.76065
- Pedersen JS, Valen E, Velazquez AMV, Parker BJ, Rasmussen M, Lindgreen S et al. (2014) Genome-wide nucleosome map and cytosine methylation levels of an ancient human genome. *Genome Research* 24(3):454–466. https://doi.org/10.1101/gr.163592.113
- Pich O, Muiños F, Sabarinathan R, Reyes-Salazar I, Gonzalez-Perez A, López-Bigas N (2018) Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* 175(4):1074–1087.e18. https://doi.org/10.1016/j.cell.2018.10.004
- Prendergast JGD, Semple CAM (2011) Widespread signatures of recent selection linked to nucleosome positioning in the human lineage. *Genome Research* 21(11):1777–1787. https://doi.org/10.1101/gr.122275.111
- Sasaki S, Mello CC, Shimada A, Nakatani Y, Hashimoto S, Ogawa M et al. (2009) Chromatin-associated periodicity in genetic variation downstream of transcriptional start sites. *Science* 323(5912):401–404. https://doi.org/10.1126/science.1163183
- Satchwell SC, Drew HR, Travers AA (1986) Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* 191(4):659–675. https://doi.org/10.1016/0022-2836(86)90452-3
- Sawyer S, Krause J, Guschanski K, Savolainen V, Pääbo S (2012) Temporal patterns of nucleotide misincorporations and DNA fragmentation in ancient DNA. *PLOS ONE* 7(3):e34131. https://doi.org/10.1371/journal.pone.0034131
- Warnecke T, Becker EA, Facciotti MT, Nislow C, Lehner B (2013) Conserved substitution patterns around nucleosome footprints in eukaryotes and archaea derive from frequent nucleosome repositioning through evolution. *PLOS Computational Biology* 9(11):e1003373. https://doi.org/10.1371/journal.pcbi.1003373
- Wright GM, Cui F (2019) The nucleosome position-encoding WW/SS sequence pattern is depleted in mammalian genes relative to other eukaryotes. *Nucleic Acids Research* 47(15):7942–7954. https://doi.org/10.1093/nar/gkz544
- Xing K, He X (2015) Mutation bias, rather than binding preference, underlies the nucleosome-associated G+C% variation in eukaryotes. *Genome Biology and Evolution* 7(4):1033–1038. https://doi.org/10.1093/gbe/evv053
