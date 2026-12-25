# Does evolution preserve the face of DNA presented to histones?

Unified map-free evolutionary research programme built on the Corduroy engine (`weft-phase` v1.1.0), 24 December 2026.

> **Provenance & Governance Note:** This standalone plan integrates the initial 24 Dec 2026 rotational-periodicity origin draft, the first DSP/population-genetics review (`54cc0bc`), and Astra's second scientific review ([`archive/novelty_plans/rotational-periodicity-second-review.md`](archive/novelty_plans/rotational-periodicity-second-review.md), preserved verbatim). It changes no locked split, unseals no held-out partition (`splits/CORDUROY_DEV_LOCK.json` remains `DEV_ONLY`), and authorises no outcome access prior to Stage-0 exposure auditing and registration.

---

## Executive summary

Rather than ranking species by noisy effective-population-size ($N_e$) regressions or adding another map-based mutation-periodicity survey, this programme tests a **blind, mechanistic evolutionary prediction**: when an earlier substitution disrupts the ~10.3 bp rotational face of DNA presented to histones, does subsequent evolution preferentially select later substitutions that **restore the ancestral rotational register**—even when total GC content and mutation opportunity are held constant? In parallel, it exploits **independent natural losses of plant gene-body CG methylation (*CMT3*)** to test whether removing outward-biased `CpG → TpG` turnover preserves sequence-level rotational order beyond uniform rate sparing.

| Core question | Decisive computational / physical test | Falsifying or interpretable negative outcome |
|---|---|---|
| **1. Does germline mutation create, sustain, or erode 10.3 bp order?** | Estimate expected per-generation change $J(\mu)$ in a fixed sequence-order metric $Q_f(X)$ across all callable ancestral opportunities, comparing context-only rates ($J_0$) against phase-informed rates ($J_1$) across all substitution classes and initial-order strata. | Apparent erosion or creation is fully explained by phase-blind context mutability ($J_1 - J_0 \approx 0$) acting on pre-existing periodic DNA. |
| **2. Does DNA methylation alter that evolutionary balance?** | In Brassicaceae lineages that independently lost *CMT3* and gene-body CG methylation (`gbM`), separate uniform CpG opportunity sparing from the three-way `loss_lineage × ancestral_gbM × ancestral_phase` interaction on `CG → TG/CA` per ancestral CpG, reserving an entire loss transition for blind prediction. | Known genic `CG → TG` rate reduction replicates, but there is zero excess phase interaction (or baseline phase opposes outward erosion); if opportunity sparing alone predicts $\Delta Q_f$, report uniform sparing without differential phase relief. |
| **3. Does subsequent evolution actively restore a disrupted helical face?** | On rooted *Saccharomyces* and drosophilid phylogenies with ordered internal-branch disruptions, test whether observed later substitutions choose higher ancestral-register restoration $R$ among all callable opportunities (with log mutation rate offset and both focal sites masked in flanks), requiring **spacing sign reversal** when second-change GC direction reverses. | Temporal ordering, sign reversal (~10.3 bp vs. ~5.15 bp), narrowband selectivity, or sister-branch specificity fails; or a lag-only / context-turnover null matches the masked ancestral-register predictor. |
| **4. What physical property is conserved (Stage 4 extension)?** | Blinded four-state (`00 / 10 / 01 / 11`) nucleosome chemical-cleavage reconstitution crossover comparing restoration of rotational complex moment $H$ vs. bulk occupancy against wrong-phase GC-restoring controls. | Bulk nucleosome occupancy or GC content recovers while rotational register $\arg(H)$ remains displaced. |

Each row yields a self-contained, publishable mechanistic conclusion—including clean falsifications—without relying on survival of the other arms.

---

## 1. Scientific context and where the flagship novelty boundary sits

1. **Event-location periodicity is established territory.** Somatic and germline ~10.3 bp mutation-rate oscillations tracking minor-groove orientation around mapped nucleosomes are well established (Pich et al., *Cell* 2018; Li & Luscombe, *Nat. Commun.* 2020), while earlier yeast and *E. coli* reconstitution experiments addressed ~147 bp core-versus-linker GC% occupancy rather than 10.3 bp rotational phase (Chen et al., *Science* 2012; Xing & He, *Genome Biol. Evol.* 2015). Another observational catalogue of where SNPs fall around nucleosome maps will not clear a flagship bar.
2. **Compensatory evolution must separate rotational register from bulk GC and occupancy.** Kenigsberg et al. (*PLOS Comput. Biol.* 2010) observed spatially coupled A/T gains and losses conserving yeast nucleosome occupancy, Prendergast & Semple (*Genome Res.* 2011) noted human mapped-dyad DAF skews, and Langley, Karpen & Langley (*PLOS Genet.* 2014) demonstrated ~10 bp periodic polymorphism and divergence across *Drosophila melanogaster* nucleosomes. None tested **temporally ordered, sign-reversing compensation of a specific ancestral rotational face** holding GC change count and mutation opportunity fixed.
3. **Why rotational face—not a single static dyad—is the conserved physical target.** Chromatin regulators slide nucleosomes in quantised ~10 bp rotational increments that shift the translational dyad while preserving the exposed helical face (La, Trouth, Ramani & Ramachandran, *Cell Reports* 2026). Together with evidence that evolutionary nucleosome repositioning shapes substitution footprints across eukaryotes and archaea (Warnecke et al., *PLOS Comput. Biol.* 2013), this makes a single static contemporary dyad a poor ancestral assumption and motivates Corduroy's **phase-coherent flanking register** as the natural evolutionary coordinate.
4. **Natural gene-body methylation knockouts test the mammalian/vertebrate erosion hypothesis.** Nucleosome-bound DNA exhibits ~10 bp periodic cytosine methylation (Chodavarapu et al., *Nature* 2010), and mammalian genes show depleted `WW/SS` rotational periodicity relative to unmethylated eukaryotes (Wright & Cui, *Nucleic Acids Res.* 2019). Independent losses of *CHROMOMETHYLASE 3* (*CMT3*) and gene-body CG methylation (`gbM`) in Brassicaceae (*Eutrema salsugineum* and *Conringia planisiliqua*; Bewick et al., *PNAS* 2016) already link `gbM` loss to reduced genic `CG → TG` substitution across 47 species (Kiefer et al., *Nat. Plants* 2019; `PRJNA548481`). Predicting and isolating the **rotational-phase component** of that evolutionary shift—using marginal `CG → TG` reduction as a built-in positive control—provides an independent second route to flagship discovery.

---

## 2. Measurement architecture and mathematical corrections

### 2.1 Separating excess phase preference from sequence-level order ($Q_f$) and mutational flux ($J$)

Corduroy's local twin subtraction and whole-sequence order answer different biological questions and must never be conflated:
- If methylated CpGs sit preferentially on the minor-groove-out face and every CpG mutates at an identical per-site rate, an **ancestral-context-twin-subtracted score has expectation zero**, even though the resulting `CG → TG` mutations systematically destroy sequence periodicity.
- Conversely, observing that realised mutations lower periodicity does not prove that rotational phase modulated per-site mutation rates rather than context opportunity.

We therefore define two distinct, independently specified quantities on fixed ancestral, callable, gap-free intervals:

1. **Excess phase preference (Corduroy masked flanking score $d_{\mathrm{flank}, i}$):** Preserves Corduroy's masked weighted-GLS complex projection (`|t| > M` bp, default $M = 5$ bp; `weft_phase/dsp.py`) minus up to $K = 8$ local valid-window twins in $\pm[200, 500]$ bp (adaptive $\pm[200, 1500]$ bp fallback) matched strictly on the **ancestral central context** to test whether events occur at a preferred rotational phase *above local sequence opportunity*.
2. **Sequence-level rotational order ($Q_f(X)$):** Measures the intrinsic 10.3 bp GC/AT rotational order of an ancestral or descendant sequence $X$ without twin subtraction and without any built-in histone-surface assumption:

   $$Q_f(X) = \frac{1}{Z} \sum_{i < j} M_{ij} \, k_f(j - i) \, x_i x_j, \qquad x_i = \begin{cases} +1 & \text{if } X_i \in \{\mathrm{G, C}\} \\ -1 & \text{if } X_i \in \{\mathrm{A, T}\}. \end{cases}$$

   - $M_{ij} = M_{ji} \in \{0, 1\}$ is a fixed symmetric callable-pair mask and $Z$ is a fixed normalisation constant shared across all compared allele states.
   - $k_f(d)$ evaluates $\cos(2\pi f d)$ at $f = 1/10.3\ \mathrm{bp}^{-1}$ across admissible lags $d = |j - i| \in [6, 73]$ bp (excluding direct local $k$-mer neighbours $d \le 5$ bp), after projecting out a weighted constant and smooth distance trend on the admissible lags and scaling $k_f$ to equal $\ell_2$ norm at every frequency across Corduroy's predeclared 63-frequency on-band (`[10.0, 10.6]` bp) and sideband (`[7.5, 9.0] \cup [11.5, 13.5]` bp) grid.
   - Validation reports peak symmetry, 63-point narrowband selectivity ($R_{\mathrm{nb}}$), distance-matched off-structure controls, and both raw $Q_f(X)$ and excess over composition-matched background, verifying empirically that $Q_f(X)$ tracks standing `WW/SS` rotational structure.

3. **Exact single-substitution effect ($D_i(b)$) and per-generation mutational flux ($J(\mu)$):**
   For any single-base substitution $a_i \to b$ at callable ancestral site $i$ ($b \neq a_i$), the exact change in $Q_f$ is

   $$D_i(b) = Q_f(X^{i \to b}) - Q_f(X) = \frac{x_b - x_i}{Z} \sum_{j \neq i} M_{ij} \, k_f(|j - i|) \, x_j.$$

   A complementary 16-dinucleotide sequence-order change uses exact before/after recomputation with frozen weights, compared directly against masked Corduroy predictions and physical maps (never interpreting a statistical template score as physical $\Delta\Delta G$ without external physical calibration). Summing over **all callable ancestral sites and all three alternative alleles** (retaining zero-event sites via callable transmissions or duplex molecule counts as exposure, or inverse-inclusion-weighted territory sampling) defines expected per-generation order flux:

   $$J(\mu) = \sum_i \sum_{b \neq a_i} \mu_i(a_i \to b) \, D_i(b).$$

   Every mutational-input analysis reports three quantities on held-out `DEV` families or regions:
   - **$J_0$:** context, methylation, local rate, and ascertainment model *without* any rotational phase predictor;
   - **$J_1 - J_0$:** net increment from adding independently estimated masked flanking phase (refitted *with* and *without* methylation conditioning to isolate methylation-mediated phase mutability);
   - **Total $J_1$ across all substitution classes:** decomposed separately into **CpG losses, CpG births, non-CpG GC losses, and non-CpG GC gains** (negative CpG flux alone cannot establish net erosion).

4. **Distinguishing origin, maintenance, and equilibrium without regression to the mean:**
   To test whether mutation + drift/selection *generates* or merely *maintains* periodicity, stratify $J$ across ancestrally weak-order versus strong-order intervals using **independent** initial-order information (e.g., held-out outgroup/sister estimates or physical maps) while integrating over ancestral-state uncertainty so regression to the mean cannot masquerade as restoration. Forward-simulate evolution along withheld branches from inferred ancestors—updating sequence context, flanking phase, and potential nucleosome repositioning after each mutation—with and without phase feedback:
   - Positive excess over context baseline in **initially weak** regions $\implies$ **de novo generation**;
   - Deficit of order-destroying changes confined to **initially strong** regions $\implies$ **maintenance**;
   - Claiming **stationary equilibrium** requires both a stable zero of total realised change and independent evidence of trajectory convergence.

### 2.2 Three mathematical corrections to prior drafts

1. **Exact `WW−SS` zero identities and single-base leave-center-out scoring (retiring `WW−SS` on `W→W / S→S`):**
   - Naive linear differencing $\mathrm{proj}(\mathrm{alt}, \mathbf{w}_{12}) - \mathrm{proj}(\mathrm{ref}, \mathbf{w}_{12})$ is identically zero under central masking ($|t| \le M$, $M \ge 5$ bp in `weft_phase/dsp.py` and `rust/corduroy-core/src/dsp.rs`), independent of flanking phase if unmasked ($M = 0$), and subject to Kirchhoff inverse-covariance boundary sign inversions if 146-step whitened $\mathbf{w}_{12} = \boldsymbol{\Sigma}_{12}^+ \boldsymbol{\mu}$ is applied directly to two central steps (`CC`/`GG` have $\operatorname{Re}\mu = +0.0029$ on mouse `DEV` dyads but $\operatorname{Re} w_{12} = -0.81$).
   - In the split-support cross-term $S_i = \operatorname{Re}[\delta g_{\mathrm{center}, i}(f_0) \, \overline{d_{\mathrm{flank}, i}(f_0)}]$, evaluating the two central steps $t \in \{-0.5, +0.5\}$ under `WW−SS` weights $g_{\mathrm{WW\text{-}SS}}(u, v) = (x_u + x_v)/2$ collapses to

     $$\delta g_{\mathrm{WW\text{-}SS}, i}(f_0) = \sum_{t \in \{-0.5, +0.5\}} \frac{x_b - x_a}{2} e^{2\pi i f_0 t} = (x_b - x_a) \cos(\pi f_0),$$

     which is **purely real**, **independent of neighbouring bases $x_{-1}, x_{+1}$**, **identically zero for every GC-conservative transversion (`A↔T`, `G↔C`)**, and **identically zero against any purely imaginary flanking projection**.
   - Consequently: (a) `WW−SS` is **dropped** from all `W→W / S→S` tests (and two-base illustrations like `AA → GC` are replaced by true single-base changes such as `AAA → AGA` and its reciprocal `AGA → AAA`); (b) unit verification replaces impossible 4-phase `WW−SS` sign checks with exact zero-identity tests plus exhaustive enumeration of all **192 oriented single-base trinucleotide changes, their reverse complements, and forward/reverse alleles** on a fixed background; and (c) full 16-dinucleotide unmasked enrichment $\mathbf{g}_{16}$ is reserved for a *separate* conservative-transversion sub-test only if externally calibrated physical allele effects support it (noting `A↔T`/`G↔C` changes leave $Q_f(X)$ unchanged).

2. **Selection versus phase-modulated transmission bias cannot be separated by `W→S` vs. `S→W` SFS slopes alone:**
   - Write $h_i$ for local rotational preference for GC at site $i$ and $d_i \in \{+1, -1\}$ for substitution direction (`W→S` vs. `S→W`). Both weak directional selection $\propto d_i h_i$ and a phase-dependent GC transmission advantage (chromatin-modulated conversion/repair) $\propto d_i h_i$ favour positive alignment scores $d_i h_i > 0$ in **both** `W→S` ($d_i = +1$ where $h_i > 0$) and `S→W` ($d_i = -1$ where $h_i < 0$).
   - Thus concordant positive DAF slopes in `W→S` and `S→W` do **not** identify selection over phase-modulated transmission bias. Mechanistic separation requires either (i) Pillar 1's ordered sign-reversing phylogenetic choice test against neutral turnover, (ii) pedigree/gamete transmitted-versus-untransmitted distortion with conversion-tract-aware ascertainment (guided by human crossover and non-crossover maps, Pálsson et al., *Nature* 2025—noting rate maps alone do not measure transmission bias), or (iii) physically calibrated GC-conservative (`A↔T`, `G↔C`) effects.
   - The two-state Li–Bulmer expression $\operatorname{logit} p_S^*(t) = \ln[\mu_{W\to S}(t)/\mu_{S\to W}(t)] + B(t) + 4N_e s(t)$ is retained strictly as a **limiting stationary illustration**: a spatially constant $B_0$ cancels in a harmonic GLS regression *with an intercept* (though raw finite-window Fourier sums without an intercept need not cancel a constant), whereas context-coupled CpG turnover, nucleosome sliding, and demographic history require explicit forward dynamic models.

3. **Retirement of analytical PRF power/MDE forecasts:**
   - In the first-order weak-selection expansion ($\gamma_i = \gamma_0 u_i$), the standardised common-minus-rare shift scales with $\operatorname{Cov}(S, u)/\operatorname{SD}(S) = \operatorname{Corr}(S, u)\,\operatorname{SD}(u)$, where $\operatorname{SD}(u) < 1$ whenever only a fraction of windows carry phased nucleosomes. Moreover, mouse ESC dyad noncentrality ($\lambda_{12} = 0.3243$) cannot predict *Drosophila* or yeast power without empirical rare-and-common sampling variance, class-specific phase reliability, LD correlation, and ancestral-state uncertainty. **All numerical `MDE_80%` and `Z` forecasts from earlier drafts are retired**; power and equivalence bounds will be computed empirically on outcome-blinded Stage-0 opportunity sets.

---

## 3. Pillar 1 — Ordered, sign-reversing compensatory evolution on rooted phylogenies

### 3.1 Clades, whole-window synteny, and strict branch-ordering rules

We pair **budding-yeast relatives** (*Saccharomyces* genus phylogenomic resource; Peris et al., *Nat. Commun.* 2023) for physically calibrated development—evaluating intergenic windows (with explicit promoter/NDR stratification) alongside a separate 4-fold degenerate coding arm equipped with synonymous-codon permutation controls—with **closely related drosophilids** selected from the 101-species long-read drosophilid assemblies (Kim et al., *eLife* 2021) for independent evolutionary transfer.

- **Whole-window syntenic alignments:** Coding-only alignments cannot supply 147 bp flanking windows for intergenic or exon-adjacent sites. Build gap-verified local syntenic alignments across rooted multi-species subtrees, exclude introgressed or gene-tree-discordant blocks, and verify 1-bp coordinate parity on every assembly.
- **Temporal ordering requirement:** Two substitutions observed on a single terminal branch have **no observable temporal order** and support co-occurrence claims only. Eligible Pillar-1 histories require an **earlier disruption on an internal branch** (inherited by **both** daughter lineages and bracketed by outgroups and sister relatives) followed by **candidate second-step opportunities on a designated descendant test branch** whose terminal sequence is withheld during ancestral reconstruction.
- **Clean negative-control lineages:** Because both daughters of the disrupted internal branch inherit the disruption, negative-control branches must diverge **prior to** the disruptive branch (uncle/outgroup sister branches) or come from matched undisrupted syntenic subtrees. Count each ancestral disruption strictly once in cluster variance estimation, and flag order-ambiguous histories rather than forcing parsimony calls.

### 3.2 Why positive pair cross-terms ($I_{ij} > 0$) are forbidden as rescue, and the ancestral restoration target ($R$)

For two substitutions at positions $i$ and $j$ on the same ancestral background (`00 = ancestral`, `10 = first change only`, `01 = second change only`, `11 = double change`), the exact non-additive interaction in $Q_f$ is

$$I_{ij} = Q_{11} - Q_{10} - Q_{01} + Q_{00} = \frac{M_{ij}}{Z} \, k_f(|j - i|) \, \Delta x_i \, \Delta x_j.$$

**Critical algebraic trap:** Suppose the earlier mutation is a GC loss ($\Delta x_i = -2$) and the later candidate is a compensatory GC gain ($\Delta x_j = +2$). One full helical turn (~10.3 bp) away ($k_f \approx +1$), $\Delta x_i \Delta x_j = -4 < 0$, making **$I_{ij} < 0$ at full turns and $I_{ij} > 0$ at half turns (~5.15 bp)**—even though placing the GC gain one full turn away **cancels the complex harmonic perturbation** to the ancestral sequence while placing it half a turn away **compounds** the disruption! Defining rescue by $I_{ij} > 0$ confuses *increasing the pairwise product of the two deltas* with *restoring the pre-existing ancestral harmonic*.

**Do not use $I_{ij} > 0$ as the definition of rescue.** Instead:
1. Define the untwinned complex harmonic on the fixed ancestral window $A_{uv} = \sum_k w_k \, x_{k, uv} \exp(2\pi i f_0 k)$ for $uv \in \{00, 10, 01, 11\}$ (frozen origin, taper, and support; zero twin subtraction in $A_{uv}$) and score **ancestral-register restoration**:

   $$R_{ij}(b_j) = |A_{10} - A_{00}|^2 - |A_{11} - A_{00}|^2,$$

   evaluated continuously in exact genomic lag (never rounding $|j - i|$ to discrete `5` vs. `10` bp bins), alongside actual whole-window recovery $Q_{11} - Q_{10}$ and the second mutation's standalone effect $Q_{01} - Q_{00}$.
2. **Exploit the spacing sign reversal:** When an initial GC loss is followed by a **GC gain** (holding total GC count unchanged!), $R_{ij}$ peaks at full helical turns (~10.3, ~20.6 bp) and is negative at half turns (~5.15, ~15.4 bp). When followed by a **second GC loss**, the phase relationship **inverts by half a turn**. Generic ~10 bp mutation clustering fails this sign-reversal test.
3. **Mask both sites to beat a lag-only kernel:** With uniform weights, $|A_{10} - A_{00}|^2 - |A_{11} - A_{00}|^2$ can collapse to a function of $|j - i|$ and $\Delta x_i \Delta x_j$ alone (which cannot distinguish temporal order or pre-existing chromatin register). We therefore require predictive gain from an **independently supported pre-existing ancestral register**, estimating local flanking phase with **both candidate sites $i, j$ and their affected steps masked** identically across all competing opportunities, stratifying by flanking phase confidence, and contrasting phased regions against weakly phased regions. If a lag-only kernel performs equally well, we report periodic co-substitution only and withdraw any claim of histone-face conservation.

### 3.3 Conditional opportunity-choice model and adversarial controls

Before exposing outcomes on the designated test branch, call disruptions ($D_i < -\tau$ on `DEV` sequence order, plus agreement with a separately calibrated physical predictor for the high-confidence mechanistic subset) and enumerate **every callable second-step site and allele opportunity** within $\pm 73$ bp. Tabulate the **disagreement subset** where optimal ancestral-face restoration ($R_{ij}$) disagrees with neutral context mutability, bulk GC restoration, and current-sequence alignment—freezing both the full opportunity set and the disagreement subset prior to unblinding later-branch substitutions.

Within each matched stratum `(branch, syntenic interval/gene, ancestral context class, callable opportunity set)`, fit a **conditional multinomial/clogit choice model** over the realised substitution versus all callable local alternatives:

$$\log P(\text{choice } (j, b_j) \mid \text{set } s) = \underbrace{\log \mu_0(a_j \to b_j \mid X_{10})}_{\text{exact post-disruption rate offset}} + \beta_{\mathrm{restore}} \, R_{ij}(b_j) + \boldsymbol{\eta}^\top \mathbf{C}_{ij}(b_j) - \log Z_s,$$

where:
- $\log \mu_0(a_j \to b_j \mid X_{10})$ is the neutral log-mutation-rate offset **evaluated on the post-disruption sequence $X_{10}$** (so purely mutational compensation induced by altered neighbour context sits inside the null);
- $\mathbf{C}_{ij}(b_j)$ controls for smooth distance $|j - i|$, standalone marginal effects of both mutations, GC count and full-window link-additive + `M0` composition cubics (`AGENTS.md` §2 Rule 8), functional conservation, local recombination/genealogy, strand, and codon phase;
- $\beta_{\mathrm{restore}}$ is contrasted directly against undisrupted sister branches, first-branch order gains, and non-disruptive index substitutions, and tested against an expanded model adding current alignment (checking rank and common support first, reporting the identifiable combined contrast if collinear).

Passing Pillar 1 requires: (i) held-out log-likelihood gain (`ΔLL > 0`) above link-additive + `M0` composition cubics, $k$-mer/dinucleotide neutral turnover, and occupancy; (ii) opposite- vs. same-sign spacing reversal; (iii) localised distance envelope and 63-point narrowband (`10.3 bp` vs. sideband) selectivity; (iv) attenuation outside phased regions; and (v) null behaviour on pre-disruption sister branches and branch-order-reversal diagnostics.

---

## 4. Pillar 2 — The Brassicaceae natural gene-body methylation (*CMT3*) loss experiment

Run in parallel with Pillar 1, providing an independent evolutionary discovery path even if weak rotational selection is undetectable:

1. **Comparative panel and transition holdout (`PRJNA548481`):** Start from the 47-species Brassicaceae Diversity Panel (Kiefer et al., *Nat. Plants* 2019; BioProject `PRJNA548481`), anchoring on the independent losses of *CMT3* and gene-body CG methylation (`gbM`) in *Eutrema salsugineum* and *Conringia planisiliqua* (Bewick et al., *PNAS* 2016). Audit assembly contiguity, whole-window orthologous synteny, bisulfite methylome tissue provenance, verified `CG` demethylation (distinct from *CMT3* pseudogenisation alone and from TE-associated `CHG`/`CHH` methylation), and loss-branch timing before counting substitutions.
   - **Unit of inference:** Thousands of genes inside one `gbM`-loss species share a single evolutionary loss history. **Reserve one entire independent `gbM`-loss transition for frozen blind out-of-sample prediction** (if Stage-0 opportunity counts clear power; otherwise stage an additional independent plant `gbM`-loss lineage), and report each transition with its own confidence interval—**never fit a clade-wide regression across $n = 2$ transitions**.
2. **Outcome-blind ancestral `gbM` exposure:** Reconstruct ancestral `gbM` status exclusively from multiple `gbM`-retained sister/outgroup methylomes *without* reading focal-branch substitution counts. Match formerly `gbM` orthologues to ancestrally unmethylated genes on expression level, gene length, codon usage, recombination proxy, transposon proximity, and ancestral base composition. Keep **introns strictly separate from 4-fold synonymous coding sites**, verifying directly in retained relatives that the analysed compartment carries `gbM`.
3. **Three-step mechanistic decomposition (opportunity sparing vs. phase-specific relief):**
   Model `CG → TG/CA` substitutions per ancestral callable CpG opportunity with a branch-length offset, all lower-order terms, and a **predeclared outward minor-groove phase direction** fixed from independent data (Chodavarapu et al., *Nature* 2010 and retained-lineage calibration; if baseline retained-lineage direction is opposite, the outward-erosion hypothesis is falsified rather than reversed post hoc):
   - **Step A (Uniform opportunity-sparing prediction):** Even a *phase-independent* drop in `CG → TG` mutability after `gbM` loss preserves rotational order if ancestral methylated CpGs are enriched on one helical face. Predict this consequence first from the observed ancestral CpG phase distribution alone.
   - **Step B (Primary excess phase interaction):** Test the three-way **`loss_lineage × ancestral_gbM × ancestral_phase`** interaction on `CG → TG/CA` rate per ancestral CpG above uniform sparing (predicting reduced outward `CG → TG` excess after `gbM` loss).
   - **Step C (Total order accounting):** Predict net whole-window $\Delta Q_f$ summing all substitution classes and compare against observed descendant $Q_f$, challenging against matched non-CpG substitutions, CpG births, flanking unmethylated regions, sham loss branches, synonymous-codon permutations, species-specific MNase maps, and direct *Arabidopsis* mutation-accumulation spectra (Weng et al., *Genetics* 2019). *(If Step B is null while Step A quantitatively predicts descendant $\Delta Q_f$, report opportunity sparing as the resolved evolutionary mechanism.)*

---

## 5. Reframed Human and *Drosophila* mutational-input and calibration arms

Rather than serving as two points on a seven-species $\log_{10} N_e$ line, Human and *D. melanogaster* provide rigorous **direct mutational-input ($J_0, J_1$) and mapped-versus-map-free calibration arms**:

### 5.1 Human germline mutational input (non-overlapping pedigrees & duplex sperm)

- **Pedigree & exposure discipline:** Estimate $J_0$, $J_1 - J_0$, and all-class $J_1$ on parental haplotypes across verified **non-overlapping** pedigrees with **site-level callable territory**. Never equate `AC = 1` population singletons with raw mutational input, never attribute a parent-of-origin trio label directly to histone versus protamine chromatin without developmental timing evidence, and separate transmitted germline DNMs, post-zygotic embryonic mosaics, and multi-nucleotide clusters. Model read-backed phasing ascertainment (distance to informative heterozygous SNPs), **both** maternal and paternal ages jointly, and family-level random effects.
- **Data access & overlap audit (Stage 0):**
  - *Immediate open public tables:* Three-generation phased `CEPH` pedigrees (`third_gen.dnms.txt`, local catalog) and published Icelandic deCODE tables (Jónsson et al., *Nature* 2017; Halldorsson et al., *Science* 2019; CO/NCO maps in Pálsson et al., *Nature* 2025—**never pooled without verifying family overlap and callable denominators**).
  - *Managed-access large-scale validation resources (verify DAC/TRE permissions and site-level callability masks in Stage 0):* ~10,000 Genomics England WGS trios (Garcia-Salinas et al., *Nat. Commun.* 2025; GEL Research Environment), the >24,000-genome infant family WGS cohort (Qin et al., *Nat. Med.* 2026), and direct bulk-sperm whole-genome **NanoSeq** duplex sequencing from 81 donors aged 24–75 yr (Neville et al., *Nature* 2025; EGA `EGAD00001015590` WGS + `EGAD00001015592` matched normals, providing an earlier pre-transmission observation window while accounting for spermatogonial clonal selection). Sex comparisons remain strictly secondary.

### 5.2 *Drosophila melanogaster* mapped-to-masked bridge and polymorphism audit

- **Map-first calibration:** Reproduce Langley, Karpen & Langley (2014) on S2-mapped nucleosomal intervals first, compare against masked Corduroy flanking predictions at those identical sites, and only then extend outside physical map coverage.
- **Population-genomic hygiene:** On Zambian ancestral-range DPGP3 genomes (`ZI`, $n = 197$; Lack et al., *Genetics* 2015), audit `dm3 → dm6` coordinate conversion, chromosomal inversion haplotypes (`In(2L)t`, `In(2R)NS`, `In(3L)P`, `In(3R)K/P/Mo`), cosmopolitan admixture tracts, IBD relatedness, local missingness, and exact per-site sample-size denominators (masking requirements illustrated by Fraïsse, Puixeu Sala & Vicoso, *Mol. Biol. Evol.* 2019).
- **Agnostic GC-bias treatment & direct mutation input:** Treat GC-favouring transmission/selection forces in *Drosophila* as **uncertain** given conflicting genome-wide negative gBGC tests (Robinson et al., *Mol. Biol. Evol.* 2014) versus short-intron GC-favouring evidence (Jackson & Charlesworth, *G3* 2021). Anchor mutational input to direct *Drosophila* mutation measurements (Wang et al., *Genome Res.* 2023), and note that a flat conservative (`W→W / S→S`) slope cannot refute a mechanism restricted to `W↔S` changes.

### 5.3 Joint ancestral-haplotype integration and forward folded likelihoods (both species)

1. **Full-pipeline recomputation across ancestral hypotheses:** Integrate over joint posterior uncertainty in both the focal ancestral allele and linked flanking polymorphic sites. For **every** candidate ancestral haplotype draw, recompute the central change, the **ancestral-context twin pool**, the masked flanking projection, and all full-window `M0` nuisance features. *(Because swapping the central ancestral base alters which nearby windows share the ancestral 3-mer, flipping `anc ↔ der` changes the twin set and does **not** simply negate a twin-subtracted score.)* Compare outgroup-only parsimony/ML against SFS-informed posteriors (`est-sfs`; Keightley & Jackson, *Genetics* 2018) via end-to-end simulation on real sequence backgrounds.
2. **Forward folded SFS likelihood (never divide near $\mathrm{MAF} = 0.5$):** At folded frequency $q = 0.5$, derived direction is unidentifiable. Polarisation-free checks must evaluate a **forward folded likelihood** summing both ancestral orientations under the fitted demographic baseline—never dividing empirical major-minus-minor scores by $(1 - 2q)$ or any weight approaching zero near $q = 0.5$.
3. **Extended-context common support:** Audit loss of matched twin / stratum support when conditioning on extended $5$-mer/$7$-mer mutability contexts (dropping untestable sparse strata prospectively), and benchmark population spectra, reliable allele-age estimates, and lineage substitutions against matched intraspecific mutational input rather than subtracting cross-species means.

---

## 6. Split governance, frozen engine, assay hygiene & real-genome oracles (`AGENTS.md`)

1. **Mandatory Stage-0 exposure audit (retiring the invalid `dm6 chr3L` holdout):**
   - Prior repository runs already designated `dm6` **`chr2L` and `chr3L` as `DEV`** (`investigations/translational_positioning/run_stage2_dev.py`) and evaluated all five major `dm6` chromosomes (`chr2L, chr2R, chr3L, chr3R, chrX`) plus `S2_nucleosome_map.bed` in cross-phylum UV analyses (`pilot/run_v2_track5_cross_phylum.py`). Calling `chr3L` a fresh `VAULT_FINAL` holdout is **invalid and withdrawn**.
   - Preserve `splits/CORDUROY_DEV_LOCK.json` (`VAL_DEV` and `VAULT_FINAL` sealed) and all spent human (`splits/human_chrom_splits.tsv`: `DEV = {chr1,3,5,7,9,11,13,15,17,19,22}`, `VAL_DEV = {chr4,6,12,14,18,21}`, `VAULT_FINAL = {chr2,8,10,16,20}`) and yeast (`splits/yeast_chrom_splits.tsv`: `8 DEV / 4 VAL_DEV / 4 VAULT_FINAL`) chromosome partitions. Hard-block `1000g_30x_chr18*` (`VAL_DEV`) and `1000g_30x_chr20*` (`VAULT_FINAL`) in `/home/oliver/code/WEFT/data/germline/` at line 1 of every parser.
   - Before locking any new species or phylogenetic split in `splits/SPLIT_PROTOCOL.md`, complete a **Stage-0 Exposure Audit by data type and endpoint**, enforce a single split axis per analysis, **assign entire orthologous synteny blocks across related species to the same partition** to prevent homologous-window leakage, and acquire genuinely unexposed clades/lineages wherever legacy sequence was previously opened.
2. **Unchanged Corduroy binary & frozen frequency convention:**
   - Do not modify `weft_phase/` or `rust/` (`_core.cpython-312-x86_64-linux-gnu.so`, SHA256 `68a1a948...`).
   - In `weft_phase/dsp.py`, exact `F0 = 1.0 / 10.3` (`0.09708738 bp⁻¹`) differs slightly from the nearest 13-point `ON_FREQS` grid bin `ALL_FREQS[F0_IDX]` (`0.09716981 bp⁻¹`, period `10.2913 bp`). **Freeze one explicit frequency convention** across $Q_f$, $A_{uv}$, central step deltas, and masked flanking projections in Stage 0. Train any auxiliary unmasked 16-dinucleotide vector strictly on authorised `DEV` dyads and verify $\mathrm{C}_2$ reverse-complement conjugate symmetry.
3. **Strict separation of cleavage chemistries (`H4S47C` vs. `H3Q85C` vs. `MNase`) & Stipulation-S1 plots:**
   - Never pool distinct physical mapping chemistries: keep **`H4S47C`** chemical maps (`mouse GSE82127`, `human GSE296340 -1 bp`, `S. cerevisiae GSE36063`, `S. pombe GSE46975` Moyle-Heyrman et al., *PNAS* 2013), **`H3Q85C`** chemical maps (`S. cerevisiae GSE97290`, Chereji et al., *Genome Biol.* 2018—tethered to histone H3 residue 85 rather than H4 residue 47!), and **`MNase`** maps (`human GSE36979`, `mouse GSE82127 MNase`, `fly S2`) strictly separate, documenting coordinate shifts and low-concentration exclusions.
   - Produce committed-script **Stipulation-S1 phasing plots** overlaid on or panelled beside every physical reference map and submit for O.J.R. visual inspection (`AGENTS.md` §2 Rule 11).
4. **Genealogy-respecting inference & four prospective real-genome oracle-fail checks:**
   - Resample independent phylogenetic branches, pedigrees/families, and LD-safe genomic blocks (`≥100 kb` in human; empirically ACF-verified block widths across all species), checking spatial autocorrelation of variant density, turnover, and scores beyond block boundaries. Context-stratified shuffles that break shared genealogy do not establish null calibration.
   - Every real-genome null panel (`AGENTS.md` §2 Rules 5 & 7; track floor $N_{\mathrm{eff}} \ge 5,000$ independent units where applicable) must prospectively demonstrate failure on **four deliberately broken analyses** while the registered estimator remains calibrated:
     1. **Reference-matched twins** (manufactures DAF trends via reference-allele bias);
     2. **Conditioning on CpG motif survival into descendants** (manufactures survivorship bias);
     3. **Unconditioned pooling of `W→S` and `S→W` substitutions** (manufactures Simpson's-paradox trends under uniform GC shifts);
     4. **Opportunity-blind ~10 bp pair counting** (counts nearby co-substitutions without conditioning on callable site opportunities and post-disruption context mutability).

---

## 7. Staged execution ladder, compute budget & optional wet-lab validation

### 7.1 Pre-registered statistical allocation and equivalence rules

- **Split-alpha co-primary familywise control ($\alpha = 0.05$ two-sided):** Allocate **$\alpha = 0.025$** (two-sided, predeclared positive sign + separately audited out-of-sample replication required) to **Pillar 1's post-disruption restoration coefficient $\beta_{\mathrm{restore}}$** and **$\alpha = 0.025$** (two-sided, predeclared sign + separately audited out-of-sample replication required) to **Pillar 2's `loss_lineage × ancestral_gbM × ancestral_phase` interaction**.
- **Smallest consequential effect & equivalence bounds:** Before opening Stage-2 outcomes, freeze a minimum biologically consequential effect size (in units of physical register recovery or fraction of $\Delta Q_f$ explained) and compute 80%-power equivalence bounds from Stage-0 empirical opportunity counts, nuisance overlap, reliability, and block dependence. An imprecise null is reported as **unresolved**, never **no effect**, and **each pillar advances or halts independently** (`AGENTS.md` §2 Rule 7f).

### 7.2 Computational decision sequence (Stages 0–3) & compute sizing (`AGENTS.md` §4)

- **Local reuse first (`0 MB` download):** Reuse `/home/oliver/data/weft_shared/hg38.fa.gz`, `data/ref/`, `data/staged/` (`human_gse296340_*_shiftm1`, `mouse_gse82127_*`, `yeast_gse36063_*`), `/home/oliver/data/weft_phase_ext/dm6/` (`dm6.fa.gz`, `dm6_whole147_mask.npz`, `S2_nucleosome_map.bed`), and open `CEPH` DNMs.
- **Compute ceiling:** Stages 0–2 (`DEV` opportunity audits, *Saccharomyces* synteny/choice pilot, initial Brassicaceae transition, and open human/fly calibration) fit comfortably within the **local WSL2 ceiling (`≤12 threads × 1 h`, `<12 GB` RAM, `≤15 GB` raw scratch)**. Escalate to an **AWS EC2 Spot instance** (`c6i.8xlarge` / `r6i.4xlarge`, post-`AUDIT 1` or for `>15 GB` multi-species whole-genome alignments such as 101-drosophilid / 47-Brassicaceae raw assemblies) only after timing one small syntenic unit locally.

| Stage | Scope & deliverables (zero held-out outcome reads in Stages 0–2) | External audit gate & Go / No-Go decision |
|---|---|---|
| **Stage 0 — Inventory, Exposure Audit & Blinded Opportunity Power** | Audit all prior repo chromosome/map exposures; verify open vs. EGA/GEL DAC permissions and Icelandic pedigree overlaps; register orthology-safe single-axis splits; build syntenic ancestral alignments (`DEV` only) and tabulate eligible early disruptions, matched second-step opportunities, **model-disagreement counts**, independent transitions, spatial ACF, and empirical 80% power / equivalence bounds. | **`AUDIT 0` (external gate before Stage 1).** Halt / re-scope any arm where restorative and control opportunities do not coexist with common support in matched strata before looking at outcomes. |
| **Stage 1 — Measurement Identities, Oracles & Physical Calibration** | Pass 192-change + `WW−SS` zero-identity unit tests; demonstrate prospective discrimination on all **4 real-genome oracle-fail checks**; benchmark $Q_f(X)$, $D_i(b)$, and masked Corduroy flanking phase against separated `H4S47C`, `H3Q85C`, and `MNase` maps on `DEV` with **Stipulation-S1 plots**. | **`AUDIT 1a` (external gate before Stage 2).** If masked flanking scores fail to predict physical register direction on unseen `DEV` backgrounds, **drop mechanical histone-face claims** and restrict downstream tests strictly to sequence-order $Q_f(X)$. |
| **Stage 2 — Blind `DEV` Pilots (`AUDIT 1b` Candidate Freeze)** | Run Pillar 1 ordered-pair conditional choice pilot on *Saccharomyces* `DEV` subtrees, Pillar 2 methylation-loss decomposition on one eligible Brassicaceae `DEV` transition, and §5 Human/Fly mutational-input $J(\mu)$ decompositions (`DEV` only; spontaneous fresh internal code/data review subagent before freeze). | **`AUDIT 1b` (external gate before Stage 3).** Advance **each pillar independently** iff real-genome nulls calibrate, held-out `ΔLL > 0` beats link-additive + `M0` cubic + context-turnover baselines, and prespecified sign/sideband/sister-branch controls pass. Write a clean `KILL_REPORT.md` for any falsified pillar. |
| **Stage 3 — Out-of-Sample Replication (`AUDIT 2` → `AUDIT 3`)** | With frozen code, projected effect sizes, and uncertainty intervals locked prior to access, evaluate withheld drosophilid branches, the reserved independent Brassicaceae `gbM`-loss lineage, and sealed `VAL_DEV` (`AUDIT 2`) $\to$ single-shot `VAULT_FINAL` (`AUDIT 3`) partitions. *(Optional computational expansion across additional $N_e$ / methylation clades estimates phylogenetic heterogeneity and predicts an omitted clade, treating $N_e$ as an uncertain modifier.)* | Require quantitative out-of-sample agreement and sign-reversal replication at split-alpha `0.025`. If only one pillar replicates, publish its focused discovery cleanly. |

### 7.3 Stage 4 — Optional wet-lab and collaborative validation extension (post-Stage 2/3)

Once Stages 0–3 confirm that informative natural histories and model-disagreement sets exist, two high-impact experimental collaborations convert the computational findings into definitive physical and evolutionary proof:

1. **Blinded Four-State Physical Reconstitution Crossover Panel (`00 / 10 / 01 / 11`):**
   - *Library design:* Commission a blinded synthetic library of natural ancestral backgrounds sampled across the full Stage-0 opportunity distribution (spanning neutral predictions and high-leverage disagreements among face-restoration, GC-count, and context models), reserving entire sequence families and a distinct taxonomic clade for independent testing. For each locus, synthesise **ancestral (`00`), disruption-only (`10`), second-only (`01`), and double-change (`11`)** constructs alongside **equally GC-restoring wrong-phase controls**, stratified by placing the **identical focal substitution on opposite flanking phases** (a **blind crossover** where the same allele restores rotational register in one flanking context and disrupts it half a turn away with minimal occupancy change).
   - *Readout & complex-moment metric:* Include independent reconstitution replicates, sequence-balanced readout controls, and cross-histone-background calibration. Measure base-pair dyad positioning probabilities $p(d \mid \mathrm{bound})$ (via site-specific chemical cleavage) **separately** from bulk binding affinity/occupancy. In a single homologous coordinate frame, evaluate the first harmonic complex moment

     $$H = \sum_d p(d \mid \mathrm{bound}) \exp(2\pi i f_0 d),$$

     where $|H|$ quantifies rotational concentration and $\arg(H)$ is interpreted only above a predeclared concentration precision floor. Quantify physical rescue by the noise-corrected / cross-replicate reduction in complex distance $|H_{11} - H_{00}|$ relative to $|H_{10} - H_{00}|$ and wrong-phase GC-matched controls, reporting translational ~10 bp (one-turn) slides in parallel. *(Physical rescue establishes the molecular mechanism; attributing its phylogenetic enrichment to fitness still relies on Stage-3 transmission and linked-function controls.)*
2. **Commissioned Matched Plant Methylome, Chromatin & Pedigree Extension:**
   - Generate tissue-matched methylomes, germline-relevant chromatin maps, direct mutation-accumulation pedigrees, and polymorphism panels across additional independent `gbM`-loss lineages and their closest `gbM`-retained sister taxa. Fit exclusively on retained branches and deliver a **sealed quantitative prediction** (sign, magnitude, and CI) for the loss branches to an independent collaborating team.

---

## 8. Integration & disposition summary across reviews

| Review item / source | Disposition in unified plan |
|---|---|
| **17 citations/accessions in Astra's second review** | **100% verified and retained** with full authors, titles, journals, and DOIs in §9: La et al. (*Cell Rep.* 2026, PMID `42862719`), Qin et al. (*Nat. Med.* 2026), Neville et al. (*Nature* 2025, EGA `EGAD00001015590` managed access flagged), Garcia-Salinas et al. (*Nat. Commun.* 2025, GEL TRE managed access flagged), Pálsson et al. (*Nature* 2025), Peris et al. (*Nat. Commun.* 2023), Kim et al. (*eLife* 2021, `PMC8337076`), Kiefer et al. (*Nat. Plants* 2019, `PRJNA548481`), Bewick et al. (*PNAS* 2016), Weng et al. (*Genetics* 2019), Chodavarapu et al. (*Nature* 2010), Li & Luscombe (*Nat. Commun.* 2020), Chereji et al. (*Genome Biol.* 2018, `GSE97290` `H3Q85C` separated from `H4S47C`), Fraïsse et al. (*MBE* 2019, paired with primary DPGP3 resource Lack et al. *Genetics* 2015), Robinson et al. (*MBE* 2014), Jackson & Charlesworth (*G3* 2021), and Wang et al. (*Genome Res.* 2023, `PMC10234296`). Also corrected first-review *S. pombe* H4S47C accession typo `GSE57179` $\to$ **`GSE46975`** (Moyle-Heyrman et al., *PNAS* 2013). |
| **First-review items superseded by second review** | **Retired cleanly:** (1) `WW−SS` on `W→W / S→S` and two-base `AA → GC` sign examples (§2.2); (2) claim that `W→S` vs. `S→W` DAF slopes separate selection from phase-modulated transmission bias (§2.2); (3) all heuristic §4 `MDE_80%` / `Z` forecasts missing $\operatorname{SD}(u)$ and empirical LD/ancestral noise (§2.2, §7); (4) `dm6 chr3L` fresh `VAULT_FINAL` split proposal (§6); and (5) 7-tip $\log_{10} N_e$ headline correlation (replaced by Pillars 1 & 2, with multi-clade $N_e$ heterogeneity kept strictly as Stage-3/4 descriptive leave-one-clade-out modelling). |
| **First-review rejections retained** | Linear `proj(alt, W12) − proj(ref, W12)`, `REF`-allele twin matching, Rademacher sign-flips for DAF slopes, human `chr20` (`VAULT_FINAL`) piloting, unconditioned `W↔S` pooling, XR-seq unknown-signature phase decomposition, and ancient-DNA 10 bp periodicity remain **permanently rejected**. |
| **Wet-lab reconstitution & new plant sequencing** | **Retained in full technical detail** (four-state `00/10/01/11` blind crossover, complex moment $H$, sealed loss-branch plant predictions) and scoped as **Stage 4** triggered once computational Stages 0–3 confirm informative natural histories exist. |

---

## 9. References (all verified)

- Bewick AJ, Ji L, Niederhuth CE, Willing E-M, Hofmeister BT, Shi X et al. (2016) On the origin and evolutionary consequences of gene body DNA methylation. *Proceedings of the National Academy of Sciences* 113(32):9111–9116. https://doi.org/10.1073/pnas.1604666113
- Bulmer M (1991) The selection-mutation-drift theory of synonymous codon usage. *Genetics* 129(3):897–907. https://doi.org/10.1093/genetics/129.3.897
- Chen X, Chen Z, Chen H, Su Z, Yang J, Lin F, Shi S, He X (2012) Nucleosomes suppress spontaneous mutations base-specifically in eukaryotes. *Science* 335(6073):1235–1238. https://doi.org/10.1126/science.1217580
- Chereji RV, Ramachandran S, Bryson TD, Henikoff S (2018) Precise genome-wide mapping of single nucleosomes and linkers in vivo. *Genome Biology* 19:19. https://doi.org/10.1186/s13059-018-1398-0
- Chodavarapu RK, Feng S, Bernatavichute YV, Chen P-Y, Stroud H, Yu Y et al. (2010) Relationship between nucleosome positioning and DNA methylation. *Nature* 466:388–392. https://doi.org/10.1038/nature09147
- Comeron JM, Ratnappan R, Bailin S (2012) The many landscapes of recombination in *Drosophila melanogaster*. *PLOS Genetics* 8(10):e1002905. https://doi.org/10.1371/journal.pgen.1002905
- Cui F, Chen L, LoVerso PR, Zhurkin VB (2014) Prediction of nucleosome rotational positioning in yeast and human genomes based on sequence-dependent DNA anisotropy. *BMC Bioinformatics* 15:313. https://doi.org/10.1186/1471-2105-15-313
- Elyashiv E, Sattath S, Hu TT, Strutsovsky A, McVicker G, Andolfatto P, Coop G, Sella G (2016) A genomic map of the effects of linked selection in *Drosophila*. *PLOS Genetics* 12(8):e1006130. https://doi.org/10.1371/journal.pgen.1006130
- Fraïsse C, Puixeu Sala G, Vicoso B (2019) Pleiotropy modulates the efficacy of selection in *Drosophila melanogaster*. *Molecular Biology and Evolution* 36(3):500–515. https://doi.org/10.1093/molbev/msy246
- Garcia-Salinas OI, Hwang S, Huang QQ et al. (2025) The impact of ancestral, genetic, and environmental influences on germline de novo mutation rates and spectra. *Nature Communications* 16:4552. https://doi.org/10.1038/s41467-025-59750-x
- Glémin S, Arndt PF, Messer PW, Petrov D, Galtier N, Duret L (2015) Quantification of GC-biased gene conversion in the human genome. *Genome Research* 25(8):1215–1228. https://doi.org/10.1101/gr.185488.114
- Halldorsson BV, Palsson G, Stefansson OA, Jonsson H, Hardarson MT, Eggertsson HP et al. (2019) Characterizing mutagenic effects of recombination through a sequence-level genetic map. *Science* 363(6425):eaau1043. https://doi.org/10.1126/science.aau1043
- Jackson B, Charlesworth B (2021) Evidence for a force favoring GC over AT at short intronic sites in *Drosophila simulans* and *Drosophila melanogaster*. *G3: Genes, Genomes, Genetics* 11(9):jkab240. https://doi.org/10.1093/g3journal/jkab240
- Jónsson H, Sulem P, Kehr B, Kristmundsdottir S, Zink F, Hjartarson E et al. (2017) Parental influence on human germline de novo mutations in 1,548 trios from Iceland. *Nature* 549:519–522. https://doi.org/10.1038/nature24018
- Keightley PD, Jackson BC (2018) Inferring the probability of the derived vs. the ancestral allelic state at a polymorphic site. *Genetics* 209(3):897–906. https://doi.org/10.1534/genetics.118.301120
- Kenigsberg E, Bar A, Segal E, Tanay A (2010) Widespread compensatory evolution conserves DNA-encoded nucleosome organization in yeast. *PLOS Computational Biology* 6(12):e1001039. https://doi.org/10.1371/journal.pcbi.1001039
- Kiefer C, Willing E-M, Jiao W-B, Sun H, Piednoël M, Hümann U, Hartwig B, Koch MA, Schneeberger K (2019) Interspecies association mapping links reduced CG to TG substitution rates to the loss of gene-body methylation. *Nature Plants* 5:846–855. https://doi.org/10.1038/s41477-019-0486-9
- Kim BY, Wang JR, Miller DE, Barmina O, Delaney E, Thompson A et al. (2021) Highly contiguous assemblies of 101 drosophilid genomes. *eLife* 10:e66405. https://doi.org/10.7554/eLife.66405
- La V, Trouth A, Ramani V, Ramachandran S (2026) Rotational settings quantize nucleosome movement by chromatin regulators. *Cell Reports* 45(10):118077. https://doi.org/10.1016/j.celrep.2026.118077
- Lack JB, Cardeno CM, Crepeau MW, Taylor W, Corbett-Detig RB, Stevens KA, Langley CH, Pool JE (2015) The *Drosophila* Genome Nexus: a population genomic resource of 623 *Drosophila melanogaster* genomes, including 197 from a single ancestral range population. *Genetics* 199(4):1229–1241. https://doi.org/10.1534/genetics.115.174664
- Langley SA, Karpen GH, Langley CH (2014) Nucleosomes shape DNA polymorphism and divergence. *PLOS Genetics* 10(7):e1004457. https://doi.org/10.1371/journal.pgen.1004457
- Li C, Luscombe NM (2020) Nucleosome positioning stability is a modulator of germline mutation rate variation across the human genome. *Nature Communications* 11:1363. https://doi.org/10.1038/s41467-020-15185-0
- Li WH (1987) Models of nearly neutral mutations with particular implications for nonrandom usage of synonymous codons. *Journal of Molecular Evolution* 24:337–345. https://doi.org/10.1007/BF02134132
- Moyle-Heyrman G, Zaichuk TA, Xi L, Zhang Q, Uhlenbeck OC, Holmgren RA, Widom J, Wang J-PZ (2013) Chemical map of *Schizosaccharomyces pombe* reveals species-specific features in nucleosome positioning. *Proceedings of the National Academy of Sciences* 110(50):20158–20163. https://doi.org/10.1073/pnas.1315809110
- Murphy DA, Elyashiv E, Amster G, Sella G (2022) Broad-scale variation in human genetic diversity levels is predicted by purifying selection on coding and non-coding elements. *eLife* 11:e76065. https://doi.org/10.7554/eLife.76065
- Neville MDC, Lawson ARJ, Sanghvi R, Bekis T, Nunes PA, Raj K et al. (2025) Sperm sequencing reveals extensive positive selection in the male germline. *Nature* 647:421–428. https://doi.org/10.1038/s41586-025-09448-3
- Pálsson G, Hardarson MT, Jonsson H, Steinthorsdottir V, Stefansson OA, Eggertsson HP et al. (2025) Complete human recombination maps. *Nature* 637:904–912. https://doi.org/10.1038/s41586-024-08450-5
- Peris D, Ubbelohde EJ, Kuang MC, Kominek J, Langdon QK, Adams M et al. (2023) Macroevolutionary diversity of traits and genomes in the model yeast genus *Saccharomyces*. *Nature Communications* 14:690. https://doi.org/10.1038/s41467-023-36139-2
- Pich O, Muiños F, Sabarinathan R, Reyes-Salazar I, Gonzalez-Perez A, López-Bigas N (2018) Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* 175(4):1074–1087.e18. https://doi.org/10.1016/j.cell.2018.10.004
- Prendergast JGD, Semple CAM (2011) Widespread signatures of recent selection linked to nucleosome positioning in the human lineage. *Genome Research* 21(11):1777–1787. https://doi.org/10.1101/gr.122275.111
- Qin N, Dai J, Jiang Y, Xie Y, Lv H, Zhou J et al. (2026) Large-scale whole-genome sequencing reveals the landscape and health implications of de novo mutations. *Nature Medicine* 32:3842–3852. https://doi.org/10.1038/s41591-026-04585-2
- Robinson MC, Stone EA, Singh ND (2014) Population genomic analysis reveals no evidence for GC-biased gene conversion in *Drosophila melanogaster*. *Molecular Biology and Evolution* 31(2):425–433. https://doi.org/10.1093/molbev/mst220
- Satchwell SC, Drew HR, Travers AA (1986) Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* 191(4):659–675. https://doi.org/10.1016/0022-2836(86)90452-3
- Wang Y, McNeil P, Abdulazeez R, Pascual M, Johnston SE, Keightley PD, Obbard DJ (2023) Variation in mutation, recombination, and transposition rates in *Drosophila melanogaster* and *Drosophila simulans*. *Genome Research* 33(4):587–598. https://doi.org/10.1101/gr.277383.122
- Warnecke T, Becker EA, Facciotti MT, Nislow C, Lehner B (2013) Conserved substitution patterns around nucleosome footprints in eukaryotes and archaea derive from frequent nucleosome repositioning through evolution. *PLOS Computational Biology* 9(11):e1003373. https://doi.org/10.1371/journal.pcbi.1003373
- Weng M-L, Becker C, Hildebrandt J, Neumann M, Rutter MT, Shaw RG, Weigel D, Fenster CB (2019) Fine-grained analysis of spontaneous mutation spectrum and frequency in *Arabidopsis thaliana*. *Genetics* 211(2):703–714. https://doi.org/10.1534/genetics.118.301721
- Wright GM, Cui F (2019) The nucleosome position-encoding WW/SS sequence pattern is depleted in mammalian genes relative to other eukaryotes. *Nucleic Acids Research* 47(15):7942–7954. https://doi.org/10.1093/nar/gkz544
- Xing K, He X (2015) Mutation bias, rather than binding preference, underlies the nucleosome-associated G+C% variation in eukaryotes. *Genome Biology and Evolution* 7(4):1033–1038. https://doi.org/10.1093/gbe/evv053
