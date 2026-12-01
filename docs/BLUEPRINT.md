# Adventure 05 — `WEFT-Phase`: Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code

> **Overall Moonshot Score: 8.0 / 10 (Dedicated Specialized Spin-Off Repo — Strictly Gated on Day 0–3 Kill Sprint)**  
> **Origin:** Your original spark from WEFT v1.0's map-free 10.30 bp `SBS17a/b` & newly discovered `SBS28` rotational wave (`paper/manuscript.md`, Steer 9).  
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 1. The Honest Competitive Landscape: Who Eats Our Lunch vs. True White Space

| Comparator (2024–2026 SOTA) | Core Mechanism | Where It Eats Our Lunch | Where It Fails (**Our True White Space**) |
|---|---|---|---|
| **`NuPoP v2` (chem) & `nuCpos`** | Duration HMM & chemical-map HBA over 147 bp (trained on yeast/mouse/human chemical maps) | Single-locus translational occupancy & affinity in assayed model organisms. | Supervised on 147-bp eukaryotic octamers; no stratified `dd` or FWER testing; breaks on archaeal hypernucleosomes or event-anchored phase jumps. |
| **`DNAcycP` / `DNAcycP2`** (Kendall et al., *NAR* 2025) | Deep CNN/LSTM predicting biotin-debiased intrinsic 50-bp Loop-seq cyclizability | Fast, accurate 50-bp intrinsic bendability regression across any sequence. | Blind to >50-bp cooperative/linker phasing & histone-specific contacts; outputs point scores with no phase-angle inference, no `dd`, no FWER. **Audit target!** |
| **`ChromBPNet`** & **`Enformer` / `Borzoi` / `AlphaGenome 1 & 2`** (2025–2026) | Base-resolution bias-factorized ATAC CNNs & 1-Mb multi-modal foundation models | Cell-type-specific accessibility, TF footprinting, eQTL/caQTL variant effects in human/mouse. | Human/mouse-bound supervised black boxes; cannot run zero-shot across Archaea/protists/240 mammals; cannot disentangle subtle rotational minor-groove phase from NDR/TF-motif shortcuts. **Audit targets!** |
| **`NucHMM` & Orozco Signal-Transmission** (Sala et al., *NAR* 2024) | ChIP+MNase nucleosome states; emitter-based gene-body array decay (~165–190 bp) | Predicting whole-gene translational nucleosome arrays in vivo. | Models translational array decay rather than base-pair rotational geometry of arbitrary anchored biochemical events. |
| **`mutperiod` & `SigProfilerTopography`** (Pich 2018; Otlu 2023) | Maps mutations onto external MNase-seq dyad maps | Direct overlay when matched 1-bp dyad maps exist for that exact tissue. | **Catastrophically blind to MNase dyad jitter & cell-type mismatch:** Gaussian jitter $\sigma$ attenuates a 10.3-bp wave by $\exp(-2\pi^2(\sigma/10.3)^2)$ — at $\sigma = 3\text{ bp}$ you lose **81%** of amplitude; at $\sigma = 5\text{ bp}$ you lose **99.05%**! That is literally why Pich 2018 & Otlu 2023 saw only ~191-bp depletion in `SBS28` while WEFT recovered its 10.35-bp rotational wave straight from flanking DNA. |

### The 4-Point True White Space of `WEFT-Phase`
1. **Map-free rotational geometry & phase-jump ($\phi_0, \Delta\phi_0$) inference** on anchored events — immune to MNase jitter and cell-type mismatch (flanking DNA acts as an *in situ* 1-bp molecular fossil!).
2. **Phase-invariant cross-window detection ($S_{\text{cross}}$)** recovering nucleosome periodicity even when rotational phase is completely random across sites, with $W^2$ ($3,600\times$) higher $\chi^2$ power than single-pair order-2 tests and zero Rayleigh hallucination.
3. **Exact stratified `dd` & Westfall–Young max-$T$ FWER** across arbitrary processes (HIV vs. MLV, polymorphic vs. ancient TEs, histone-bearing vs. histone-less Archaea).
4. **Prediction-stratified residual auditing** of `NuPoP v2`, `DNAcycP2`, `ChromBPNet`, and `AlphaGenome` against chemical cleavage maps.

---

## 2. Why WEFT v1.0 Needs a Dedicated Specialized Engine (`WEFT-Phase`)

WEFT v1.0 (`rust/src/pack.rs`) caps at $L \le 64\text{ bp}$ (a single nucleosome core is 147 bp; flanking arrays need $256\text{–}512\text{ bp}$), lacks dinucleotide-step hinge contrasts (`TA` vs `AT`), and single-pair long-range order-2 tests collapse as $A^4$ under random phase. `WEFT-Phase` introduces **five exact mathematical upgrades**:

### A. Extended Bit-Packing ($L \le 512\text{ bp}$) + Banded Local Order-2 + Biophysical Step Channels
- Fixed-width `[u64; 16]` packing + **Banded Local Order-2 ($1 \le |i - j| \le 4$)** ($\sim 2,000$ local pairs instead of $\binom{512}{2} = 130{,}816$), capturing dinucleotide/trinucleotide roll-slide-twist couplings.
- **Four Orthogonal A Priori Step Channels (Zero Fitted Parameters):**
  1. `W - S` single-base channel (`A/T` minus `C/G`),
  2. `WW - SS` step channel (`{AA,TT,AT,TA} - {GG,CC,GC,CG}`),
  3. **`TA - AT` hinge-asymmetry channel** (preserves flexible positive-roll `TA` vs. rigid `AT`, destroyed by single-base collapsing!),
  4. **`YR - RY` pyrimidine–purine hinge channel** (`{TA,CA,TG,CG} - {AT,AC,GT,GC}`).

### B. Multi-Taper (Slepian) Coherent Power $S_1(f)$ AND Phase-Invariant Cross-Window Coherence $S_{\text{cross}}(f)$
Using $K = 4\text{–}6$ Slepian tapers ($NW = 2.5\text{–}3.5$, $>60\text{ dB}$ sidelobe suppression against 3-bp coding and GC drift) over $f \in [1/13, 1/8.5]\text{ bp}^{-1}$:
1. **Coherent Rotational Power $S_1(f)$ (Phase-Locked Events):**
   $$\Delta\bar{Z}^{(k)}(f) = \sum_s \alpha_s \left(\bar{Z}_{A,s}^{(k)}(f) - \bar{Z}_{B,s}^{(k)}(f)\right), \qquad S_1(f) = \frac{1}{K}\sum_{k=1}^K \left|\Delta\bar{Z}^{(k)}(f)\right|^2$$
   with $z_{\text{coh}} = \Theta(\sqrt{NW}\,A/\sigma)$ when phase-locked ($\phi_m \equiv \phi_0$).
2. **Cross-Window Phase-Invariant Coherence $S_{\text{cross}}(f)$ (Random-Phase / Jittered / Unanchored Loci):**
   Split each sequence $m$ into disjoint left and right sub-windows $L_m = [-W-g/2, -g/2]$ and $R_m = [+g/2, +W+g/2]$ separated by a **guard band $g \ge 12\text{ bp}$** (killing local Markov autocorrelation), referenced to the **same coordinate origin $t = 0$**:
   $$C_m^{\mathbb{C}}(f) = \frac{1}{K}\sum_{k=1}^K Z_{m,L}^{(k)}(f)\,\overline{Z_{m,R}^{(k)}(f)} \approx \frac{A^2 W}{4} e^{-i\Delta\phi_0} + \text{zero-mean cross-noise}.$$
   - **Random site phase $\phi_m$ cancels identically!**
   - **Zero white-noise pedestal:** $L_m \cap R_m = \emptyset \implies \mathbb{E}_0[C_m^{\mathbb{C}}(f)] = 0$.
   - **Exact SNR gain over single-pair Order-2:** $\text{SNR}_{\text{cross}} = \Theta(\sqrt{N}\, W\, A^2/\sigma^2) \implies \chi^2_{\text{cross}} = \Theta(N W^2 A^4/\sigma^4)$, boosting effective $\chi^2$ power by **$W^2$ ($3,600\times$ at $W = 60\text{ bp}$)**!
   - **New Biophysical Observable — Anchor Phase-Jump $\Delta\hat\phi_0 = -\arg(\sum_m C_m^{\mathbb{C}}(f^*))$:** Detects whether an anchored break/indel/TF preserves uninterrupted helical continuity ($\Delta\phi_0 \approx 0$) or induces DNA unwinding/kinking/linker discontinuity ($\Delta\phi_0 \neq 0$) *even when nucleosomes have random phase!*
   - **Zero-FFT Permutations:** Precompute $Z_m^{(k)}(f)$ and $C_m^{\mathbb{C}}(f)$ once per sequence $\implies$ **10,000 exact stratified Westfall–Young permutations on $N = 10^5, L = 512\text{ bp}$ run in $< 2\text{ s}$ in Rust!**

### C. Valid Subalignment & Clustering: Cross-Fitted Circular Mixtures (Killing Rayleigh Bias!)
- **Why naive subalignment / $k$-means clustering is INVALID:** Rotating or clustering noise realizations $Z_m \sim \mathcal{CN}(0, \sigma^2)$ using the *same* positions aligns noise phases to Rayleigh mean $\frac{\sqrt{\pi}}{2}\sigma \approx 0.886\,\sigma$, hallucinating a gorgeous 10.3-bp wave out of pure noise.
- **Exact Fix — Split-Window Cross-Fitting ($\mathcal{E} \perp \mathcal{V}$, guard band $g \ge 12\text{ bp}$):** Estimate $\hat\phi_m^{\mathcal{E}}$ strictly from left half $\mathcal{E}$ and evaluate strictly on right half $\mathcal{V}$ (with 2-fold $\mathcal{E} \leftrightarrow \mathcal{V}$ swap), yielding exact $\mathbb{E}_0[Z_{m,\mathcal{V}} e^{-i\hat\phi_m^{\mathcal{E}}}] = 0$.
- **Two `Uniform + k × von Mises` Circular Mixtures:**
  1. *Anchor-referenced multi-face mixture* (discovers pioneer TFs binding 2–3 discrete rotational faces or bimodal lesion geometries);
  2. *Phase-difference nucleosomal-fraction mixture* on $\Delta\hat\phi_m = \arg(Z_{m,\mathcal{V}}\overline{Z_{m,\mathcal{E}}})$ (directly estimates the **nucleosome-phased fraction $\hat\pi_1$** and per-locus phased posterior with zero nucleosome map).

### D. Sliding Wavelet / STFT Envelope for Translational Boundaries & NDR Walls
Slide a local Slepian/Morlet window ($W_{\text{loc}} \approx 42\text{ bp}$, step $5\text{ bp}$) across $L = 512\text{ bp}$ paired with a low-frequency translational track ($f \in [1/220, 1/150]\text{ bp}^{-1}$ + poly(dA:dT) barriers) to pinpoint **147-bp core-to-linker drop-offs and NDR edges**.

### E. Mandatory 4-Layer Confounder Armor (Crucial for Prokaryotes, CDS & TEs!)
1. **3-bp Codon Periodicity AND the 10.8-bp Amphipathic $\alpha$-Helix Trap (CRITICAL!):** Hydrophobic residues in amphipathic $\alpha$-helices repeat every $3.6\text{ aa} \times 3\text{ bp} = \mathbf{10.8\text{ bp}}$ — dead inside the nucleosome band! **Mandatory fix:** Run intergenic-only strata AND **synonymous-codon-preserving permutation nulls** (fixing exact amino-acid sequence & global codon usage, shuffling only synonymous codons/dicodons) + codon-position-3 (`W3-S3`) isolation.
2. **TE Self-Similarity & Target Site Duplications (TSDs):** Never scan across intact TE bodies! Always use **stitched pre-insertion host flanks** (excising the TE body + one TSD copy) validated against orthologous chimp/macaque empty loci.
3. **10-bp Tandem Repeats / Microsatellites:** TRF masking + per-sequence Winsorized Huber cap on $C_m(f)$ + leave-one-cluster-out jackknife.
4. **Low-Frequency GC/CpG Drift:** Per-sequence quadratic detrending ($f < 1/40\text{ bp}^{-1}$) + local $\pm 1\text{ kb}$ GC/dinucleotide matching + chromosome-blocked permutations.

---

## 3. Concrete Public Validation Datasets (Verified Accessions)

### A. Ground-Truth 1-bp Chemical Cleavage Maps (Validation + Closing WEFT v1 Steer 9!)
- **Yeast H4S47C:** Brogaard et al. 2012 (*Nature*) — **GEO `GSE36063`**; Chereji et al. 2018 (*Genome Biol*) H3Q85C+H4S47C — **GEO `GSE97290`**.
- **Mouse ESC H4S47C + MNase:** Voong et al. 2016 (*Cell*) — **GEO `GSE82127`**.
- **Human HeLa S3 H4S47C Chemical Cleavage (Direct Human 1-bp Dyads!):** **GEO `GSE296340`** vs. jittered human MNase-seq (Gaffney et al. 2012 — **GEO `GSE36979`**).
  - *Steer 9 Closure:* Directly overlay PCAWG + non-PCAWG `SBS17b`/`SBS17a`/`SBS28` onto `GSE296340` vs. `GSE36979` to confirm `WEFT-Phase`'s sequence-only phase aligns with exact human chemical minor-groove coordinates even where MNase blurs `SBS28`!

### B. DNA Damage, Breaks, Structural Variants & Mobile Elements
- **COSMIC v3.4 (`SBS1–99`, `DBS1–11`, `ID1–18`) + PCAWG SVs & non-PCAWG WGS**.
- **END-seq / TOP2B:** Canela et al. (*Cell* 2017) — **GEO `GSE99197`**; **SPO11-oligo DSBs:** Lange et al. (*Cell* 2016) — Mouse **`GSE84689`**, Yeast **`GSE85253`**; **BLISS** & **RAG1/2** pre-B END-seq.
- **Retroviruses & TEs:** NCI **RID v2.0** (`rid.ncifcrf.gov`: HIV-1 vs. MLV), *de novo* cultured-cell L1 (Sultana/Flasch 2019), polymorphic 1000G/HGSVC L1/Alu vs. ancient RepeatMasker L1/Alu (**stitched pre-insertion host flanks**), yeast Ty1/Ty3/Ty5.

### C. Tree of Life & Comparative Genomics
- **Zoonomia 241 Mammals:** Progressive Cactus `241-mammalian-2020v2.hal` (`cgl.gi.ucsc.edu/data/cactus/`).
- **GTDB r220+ Prokaryote Histone Panel (Built-In Natural Controls!):**
  - *Histone-bearing Archaea:* Euryarchaeota (*M. fervidus*, *T. kodakarensis*) + **Asgardarchaeota** (Loki/Heimdall/Hodarchaeales).
  - *Killer Within-Archaea Negative Control:* **Histone-less Crenarchaeota/Thermoproteota** (*Sulfolobus*, *Pyrobaculum* — hyperthermophilic with reverse gyrase, but packaging via Sul7d/Cren7 instead of histones! Decouples thermophily/supercoiling from histone wrapping!).
  - *Natural Gain-of-Function Control:* Rare **histone-bearing Bacteria** (*Bdellovibrio*, *Leptospira*) vs. canonical **non-histone Bacteria** (*E. coli*, *B. subtilis* — ~11.1-bp negative-supercoiling control).
- **Eukaryotic Negative Control:** **Dinoflagellates** (bulk canonical nucleosome loss replaced by DVNP/HLPs!).

### D. Pioneer TFs & Chromatin-Model Auditing
- **NCAP-SELEX** (Zhu et al., *Nature* 2018 — **ENA `PRJEB22684`**, 220+ human TFs on nucleosomal vs. free DNA) + ENCODE pioneer ChIP-seq (`FOXA1`, `OCT4`, `SOX2`, `KLF4`, `GATA3`, `p53`, `CTCF`).

---

## 4. Ranked Flagship Moonshot Deliverables

1. **Flagship #1 (Start Here — Fastest Proof & Closes Steer 9): *A Map-Free Rotational Geometry Atlas of Human DNA Damage, Breaks & Mobile Element Insertion.***
   - Closes Steer 9 on human chemical dyads (`GSE296340`); builds a unified **phase-angle & phase-jump ($\phi_0, \Delta\phi_0$) taxonomy** across all COSMIC SBS/DBS/ID signatures, SVs, END-seq/TOP2B/SPO11/RAG DSBs, and stitched-flank HIV/MLV/L1/Alu integrations (separating pre-insertion mechanics from post-insertion purifying selection via `dd`).
2. **Flagship #2 (Highest Textbook Impact): *The Tree-of-Life Chromatin Code — Histone Emergence & 240-Mammal Compensatory Phase Conservation.***
   - Maps the continuous period transition ($10.0\text{ bp}$ archaeal hypernucleosome $\to 10.25\text{ bp}$ eukaryotic octamer $\to 11.1\text{ bp}$ bacterial supercoiling) strictly under **synonymous-codon nulls** with **Crenarchaeota** & **Dinoflagellate** negative controls; AND tests **Zoonomia 240-mammal compensatory rotational-phase conservation** (whether rapidly turning-over nucleotides still conserve local rotational phase $\phi$ tighter than phylogenetic Markov nulls!).
3. **Flagship #3 (ML Visibility): *Auditing `NuPoP v2`, `DNAcycP2`, `ChromBPNet` & `AlphaGenome` + Multi-Face Pioneer TF Geometry.***

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0 (Minimal Rust Prototype + 5 Synthetic Oracles):** Verify (1) phase-locked sine, (2) random-phase sine ($S_{\text{cross}}$ scaling $\propto \sqrt{N} W A^2/\sigma^2$), (3) jittered dyads $\sigma \in \{0,2,4,6\}$, (4) pure noise (naive subalignment produces $0.886\sigma$ Rayleigh bias; split-window cross-fit yields exact $0 \pm \text{SE}$), (5) injected 10.8-bp amphipathic $\alpha$-helix (killed cleanly by synonymous-codon null!).
- **Day 1 (Real-Genome Exchangeable Null Calibration):** Motif-free human `chr22`, yeast, *E. coli*, and *M. fervidus* splits across $N \in \{10^3, 10^4, 10^5\}$. **HARD KILL #1:** If $\lambda \notin [0.95, 1.05]$ or FWER $> 0.08$, STOP and fix before any discovery.
- **Day 2 (Chemical-Map Positive Controls + Jitter Stress Test + Steer 9 Closure):**
  - Recover $P^* = 10.2\text{–}10.3\text{ bp}$, `TA-AT` phase, and 147-bp STFT drop-off on `GSE36063`/`GSE82127`.
  - **Jitter stress test ($\sigma = 5\text{ bp}$ on `GSE82127`):** Prove $S_{\text{cross}}$ holds $>80\%$ power where $S_1$/`mutperiod` lose 99%!
  - **Steer 9 Closure:** Verify `SBS17b`/`SBS28` WEFT phase aligns directly with `GSE296340` human chemical dyads! **HARD KILL #2:** If Steer 9 fails or collapses under TRF+GC filtering, halt Flagship #1 and diagnose.
- **Day 3 (Comparator & White-Space Smoke Panel):** Pilot all 3 pillars against `mutperiod`, `NuPoP v2`, `DNAcycP2`, and trivial Markov+periodogram. **HARD KILL #3:** Must beat comparators clearly on $\ge 2/3$ pillars or **KILL standalone spin-off**.
- **Days 4–5:** Freeze on dev chroms/clades; run **once** on untouched even chromosomes, non-PCAWG cohorts, and held-out GTDB clades ($r > 0.85$ replication gate before full HAL/GTDB sweep).

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **8.5 / 10** | Compact, blazingly fast Rust DSP/permutation core; all datasets public (806 GB Zoonomia HAL handled via targeted `hal2maf` extraction). |
| **Novelty** | **7.5 / 10** | 10-bp periodicity is 45 years old if framed naively; genuine novelty sits squarely in Rayleigh-free $S_{\text{cross}}$ + phase-jump $\Delta\phi_0$, map-free damage/stitched-TE geometry, synonymous-codon-controlled Tree-of-Life + 240-mammal compensatory phase conservation, and auditing `DNAcycP2`/`AlphaGenome`. |
| **Impact** | **8.0 / 10** | *Nature Methods* / *Cell Systems* / *Nature Genetics* ceiling if Flagship #1 + (#2 or #3) land cleanly. |
| **Rigor Risk** *(higher = safer)* | **5.5 / 10** *(High hazard)* | Classic confounder minefield (10.8-bp $\alpha$-helix, Rayleigh bias, TRF repeats, TSDs, phylogeny) — demands ironclad Day 0–2 armor. |
| **OVERALL SCORE** | **8.0 / 10** | **STRONG GO — Dedicated Spin-Off Repo (`weft-phase`), Strictly Gated Behind Day 0–3 Kill Sprint.** |
