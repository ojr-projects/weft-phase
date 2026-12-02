# Adventure 05 — `WEFT-Phase`: Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code

> **Pre-CP0 Governance Notice (2026-12-02):** This file is the historical design brief. Active Stage-1 parameters, split definitions, independence units, and falsifiable kill gates are governed exclusively by [`ROADMAP.md`](../ROADMAP.md) (§2–§3) and [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md). Superseded design lines below (Day-0 Rust prototype, Days 4–5 pre-`CP3` vault access, old §5 kill criteria, `Δφ0` in Stage 1, and pre-data opinion scores) are explicitly marked.
> **Origin:** Sparked by WEFT v1.0's mutation-anchored `10.29 bp` (`R² = 0.75–0.77`) `SBS17a/b` & `10.32 bp` (`R² = 0.48`) `SBS28` flanking periodicity (`paper/manuscript.md`, Steer 9, where the nucleosome link remained an untested hypothesis). Per O.J.R. Pass 1 triage, this repository takes zero statistical inference from v1 and re-measures `SBS17b`/`SBS28` afresh.
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates and `docs/META_PLAN.md` §3.7 Rules 1–9 enforced.

---

## 1. The Honest Competitive Landscape: Who Eats Our Lunch vs. True White Space

| Comparator (2024–2026 SOTA) | Core Mechanism | Where It Eats Our Lunch | Where It Fails (**Candidate White Space to Test**) |
|---|---|---|---|
| **`NuPoP v2` (chem) & `nuCpos`** | Duration HMM & chemical-map HBA over 147 bp (trained on yeast/mouse/human chemical maps) | Single-locus translational occupancy & affinity in assayed model organisms. | Supervised on 147-bp eukaryotic octamers; no stratified `dd` or FWER testing; answers occupancy/affinity regression rather than phase-invariant periodicity testing (Stage-2 Habitat #5 audit target). |
| **`DNAcycP` / `DNAcycP2`** (Kendall et al., *NAR* 2025) | Deep CNN/LSTM predicting biotin-debiased intrinsic 50-bp Loop-seq cyclizability | Fast, accurate 50-bp intrinsic bendability regression across any sequence. | Blind to >50-bp cooperative/linker phasing & histone-specific contacts; outputs point scores with no phase-angle inference, no `dd`, no FWER (Stage-2 Habitat #5 audit target). |
| **`ChromBPNet`** & **`Enformer` / `Borzoi` / `AlphaGenome 1 & 2`** (2025–2026) | Base-resolution bias-factorized ATAC CNNs & 1-Mb multi-modal foundation models | Cell-type-specific accessibility, TF footprinting, eQTL/caQTL variant effects in human/mouse. | Human/mouse-bound supervised black boxes; cannot run zero-shot across Archaea/protists/240 mammals; cannot disentangle subtle rotational minor-groove phase from NDR/TF-motif shortcuts (Stage-2 audit targets). |
| **`NucHMM` & Orozco Signal-Transmission** (Sala et al., *NAR* 2024) | ChIP+MNase nucleosome states; emitter-based gene-body array decay (~165–190 bp) | Predicting whole-gene translational nucleosome arrays in vivo. | Models translational array decay rather than base-pair rotational geometry of arbitrary anchored biochemical events. |
| **`mutperiod` & `SigProfilerTopography`** (Pich 2018; Otlu 2023) | Maps mutations onto external MNase-seq dyad maps | Direct overlay when matched 1-bp dyad maps exist for that exact tissue (Pich et al. 2018, *Cell* 175:1074–1087, reported 10-bp nucleosome mutation-rate periodicity across tumour cohorts; exact per-signature findings for Signature 17 and `SBS28` in Pich 2018 and Otlu 2023 to be verified directly from full-text tables). | **Vulnerable to MNase dyad jitter & cell-type mismatch:** Gaussian jitter $\sigma$ attenuates a 10.3-bp coherent wave by $\exp(-2\pi^2(\sigma/10.3)^2)$ — at $\sigma = 3\text{ bp}$ you lose **81%** of amplitude; at $\sigma = 5\text{ bp}$ you lose **99.05%**. *Hypothesis to test (not yet demonstrated):* MNase jitter and/or cell-type mismatch could attenuate rotational waves in external-map overlays relative to 1-bp chemical maps or flanking-DNA sequence profiles. |
| **Phase-Invariant Detection Incumbents (`CP1` Claim B Comparators)** | **Control-subtracted averaged multitaper periodogram** (`L=147`) and **dinucleotide autocorrelation at lags 10/20/30** (minus off-phase lags `5/15/25` & control ACF) | Standard phase-invariant spectral and lag-domain baselines that require no anchor phase-locking. | **Primary `CP1` hurdle:** `S_cross` must beat BOTH of these phase-invariant incumbents plus the `META_PLAN.md` §3.7 Rule 7 Composition-Cubic + 3-mer baseline by a pre-registered margin on real mouse ESC chemical/MNase dyads (`ROADMAP.md` §3 `G1.B`). |

### Candidate White Space of `WEFT-Phase` (Design Intentions — To Be Tested in `CP0`–`CP1`)
1. **Map-free rotational geometry inference** on anchored events — designed to be robust to external-map jitter where flanking reference DNA preserves intrinsic rotational sequence periodicity. *(Anchor phase-jump $\Delta\phi_0$ is removed from Stage 1; see §2B below.)*
2. **Phase-invariant cross-window detection ($S_{\text{cross}}$)** designed to detect nucleosome periodicity when rotational phase is random across sites, with cross-fitted Rayleigh-bias control (verified by `CP0` oracles and benchmarked directly against control-subtracted averaged periodograms and lag-10/20/30 dinucleotide ACF in `CP1`).
3. **Exact stratified `dd` & Westfall–Young max-$T$ FWER** across arbitrary processes (Stage-2 targets: HIV vs. MLV, polymorphic vs. ancient TEs, clade-blocked Tree-of-Life comparisons).
4. **Prediction-stratified residual auditing** of `NuPoP v2`, `DNAcycP2`, `ChromBPNet`, and `AlphaGenome` against chemical cleavage maps (Stage-2 / `weft-audit` Habitat #5).

---

## 2. Why WEFT v1.0 Needs a Dedicated Specialized Engine (`WEFT-Phase`, Stage 2 Only After `CP1` Clears)

WEFT v1.0 (`rust/src/pack.rs`) caps at $L \le 64\text{ bp}$ (a single nucleosome core is 147 bp; flanking arrays need $256\text{–}512\text{ bp}$), lacks dinucleotide-step hinge contrasts (`TA` vs `AT`), and single-pair long-range order-2 tests lose power as $A^4$ under random phase. Stage 1 tests the core spectral statistics in Python/NumPy/SciPy (ZERO Rust forks); only if Claim (B) clears `CP1` does Stage 2 implement the sovereign Rust engine below:

### A. Extended Bit-Packing ($L \le 512\text{ bp}$) + Banded Local Order-2 + Biophysical Step Channels
- Fixed-width `[u64; 16]` packing + **Banded Local Order-2 ($1 \le |i - j| \le 4$)** ($\sim 2,000$ local pairs instead of $\binom{512}{2} = 130{,}816$), capturing dinucleotide/trinucleotide roll-slide-twist couplings (Stage 2).
- **Four Orthogonal A Priori Step Channels (Zero Fitted Parameters):**
  1. `W - S` single-base channel (`A/T` minus `C/G`),
  2. `WW - SS` step channel (`{AA,TT,AT,TA} - {GG,CC,GC,CG}`),
  3. **`TA - AT` hinge-asymmetry channel** (preserves flexible positive-roll `TA` vs. rigid `AT`, destroyed by single-base collapsing),
  4. **`YR - RY` pyrimidine–purine hinge channel** (`{TA,CA,TG,CG} - {AT,AC,GT,GC}`).

### B. Tapered Coherent Power $S_1(f)$ AND Phase-Invariant Cross-Window Coherence $S_{\text{cross}}(f)$
Exact pre-registered window lengths and Slepian parameters are locked in [`ROADMAP.md` §2](../ROADMAP.md) (`S_cross`: `W = 67 bp, g = 12 bp, NW = 1.0, K = 1`, half-bandwidth `0.0149 bp⁻¹`; `S1` core: `L = 147 bp, NW = 1.0, K = 1`, half-bandwidth `0.0068 bp⁻¹`; Stage-2 extended `S1`: `L = 512 bp, NW = 2.5, K = 4`, half-bandwidth `0.0049 bp⁻¹`). Note that Slepian far-field sidelobe suppression (`>60 dB`) suppresses 3-bp coding periodicity and low-frequency GC drift, **NOT** the `10.8-bp` amphipathic $\alpha$-helix period (which remains inside the passband at `W = 67`, `L = 147`, and `L = 512` and is separated solely by intergenic strata and synonymous-codon nulls):
1. **Coherent Rotational Power $S_1(f)$ (Phase-Locked Events):**
   $$\Delta\bar{Z}^{(k)}(f) = \sum_s \alpha_s \left(\bar{Z}_{A,s}^{(k)}(f) - \bar{Z}_{B,s}^{(k)}(f)\right), \qquad S_1(f) = \frac{1}{K}\sum_{k=1}^K \left|\Delta\bar{Z}^{(k)}(f)\right|^2$$
   with $z_{\text{coh}} = \Theta(\sqrt{NW}\,A/\sigma)$ when phase-locked ($\phi_m \equiv \phi_0$).
2. **Cross-Window Phase-Invariant Coherence $S_{\text{cross}}(f)$ (Random-Phase / Jittered / Unanchored Loci):**
   Split each sequence $m$ into disjoint left and right sub-windows $L_m = [-W-g/2, -g/2]$ and $R_m = [+g/2, +W+g/2]$ (`W = 67 bp, g = 12 bp` in Stage 1, span `146 bp` inside one 147-bp core, `NW = 1.0, K = 1`), referenced to the **same coordinate origin $t = 0$**:
   $$C_m^{\mathbb{C}}(f) = \frac{1}{K}\sum_{k=1}^K Z_{m,L}^{(k)}(f)\,\overline{Z_{m,R}^{(k)}(f)} \approx \frac{A^2 W}{4} e^{-i\Delta\phi_0} + \text{cross-noise}.$$
   - **Ideal random-phase cancellation & localization trade-off:** For an ideal constant-period sinusoid with uniform random site phase $\phi_m$, the common phase cancels in $C_m^{\mathbb{C}}(f)$. By the same symmetry, $S_{\text{cross}}$ is shift-invariant over roughly $\pm 40\text{ bp}$, making it a **phase-invariant periodicity detector** rather than a fine positional localizer.
   - **Null expectation on real DNA:** Under i.i.d. white noise, $L_m \cap R_m = \emptyset \implies \mathbb{E}_0[C_m^{\mathbb{C}}(f)] = 0$ (removing the zero-lag white-noise pedestal). Because real genomic sequence contains repeats and long-range composition structure, the null expectation of $C_m^{\mathbb{C}}(f)$ is calibrated empirically against composition- and repeat-matched real-genome controls (not assumed zero analytically).
   - **Theoretical asymptotic scaling vs. single-pair Order-2:** $\text{SNR}_{\text{cross}} = \Theta(\sqrt{N}\, W\, A^2/\sigma^2)$ under ideal sinusoids in white noise. Because no practitioner runs a single-pair order-2 baseline, `CP1` benchmarks $S_{\text{cross}}$ directly against actual phase-invariant incumbents (control-subtracted averaged periodogram and lag-10/20/30 dinucleotide ACF).
   - **Anchor Phase-Jump $\Delta\hat\phi_0$ — `[REMOVED FROM STAGE 1 / DEFERRED TO STAGE 2 ONLY]`:** Evaluating $-\arg(\sum_m C_m^{\mathbb{C}}(f^*))$ at a fixed $f^*$ is confounded with period mismatch ($360^\circ(W+g)(1/P - 1/10.3)$, spanning $\pm 75^\circ$ across $[10.0, 10.6]\text{ bp}$). Moreover, reference flanking DNA **cannot** record unwinding or kinking *induced by* a break/indel/TE event; a genuine discontinuity in reference flanks can only mean events prefer sites where the **pre-existing host sequence pattern is already discontinuous** (and for stitched TEs, a $d$-bp TSD excision error injects $360^\circ d/10.3$). Any Stage-2 revisit requires pre-registered joint $(f, \Delta\phi_0)$ estimation across multiple gaps $g \in \{12, 30, 60\}\text{ bp}$ (distinguishing constant offset from linear period-mismatch drift) plus a continuous-sinusoid oracle returning $\Delta\hat\phi_0 = 0 \pm \text{SE}$.
   - **Zero-FFT Permutations:** Precompute $Z_m^{(k)}(f)$ and $C_m^{\mathbb{C}}(f)$ once per sequence for fast block-level stratified Westfall–Young permutations.

### C. Valid Subalignment & Clustering: Cross-Fitted Circular Mixtures (Targeting Zero Rayleigh Bias)
- **Why naive subalignment / $k$-means clustering is INVALID:** Rotating or clustering noise realizations $Z_m \sim \mathcal{CN}(0, \sigma^2)$ using the *same* positions aligns noise phases to Rayleigh mean $\frac{\sqrt{\pi}}{2}\sigma \approx 0.886\,\sigma$, creating a spurious 10.3-bp wave out of pure noise.
- **Cross-Fitted Design ($\mathcal{E} \perp \mathcal{V}$, guard band $g \ge 12\text{ bp}$):** Estimate $\hat\phi_m^{\mathcal{E}}$ strictly from left half $\mathcal{E}$ and evaluate strictly on right half $\mathcal{V}$ (with 2-fold $\mathcal{E} \leftrightarrow \mathcal{V}$ swap), targeting $\mathbb{E}_0[Z_{m,\mathcal{V}} e^{-i\hat\phi_m^{\mathcal{E}}}] = 0$ under independent noise (tested in `CP0` synthetic and real-genome null oracles).
- **Two `Uniform + k × von Mises` Circular Mixtures (Stage 2):**
  1. *Anchor-referenced multi-face mixture* (pioneer TFs binding 2–3 discrete rotational faces or bimodal lesion geometries);
  2. *Phase-difference nucleosomal-fraction mixture* on $\Delta\hat\phi_m = \arg(Z_{m,\mathcal{V}}\overline{Z_{m,\mathcal{E}}})$.

### D. Sliding Wavelet / STFT Envelope for Translational Boundaries & NDR Walls (Stage 2)
Slide a local window ($W_{\text{loc}} \approx 42\text{ bp}$, step $5\text{ bp}$) across $L = 512\text{ bp}$ paired with a low-frequency translational track ($f \in [1/220, 1/150]\text{ bp}^{-1}$ + poly(dA:dT) barriers) to examine 147-bp core-to-linker drop-offs and NDR edges.

### E. Mandatory 4-Layer Confounder Armor (Crucial for Prokaryotes, CDS & TEs!)
1. **3-bp Codon Periodicity AND the 10.8-bp Amphipathic $\alpha$-Helix Trap (CRITICAL!):** Hydrophobic residues in amphipathic $\alpha$-helices repeat every $3.6\text{ aa} \times 3\text{ bp} = \mathbf{10.8\text{ bp}}$ — inside the nucleosome spectral passband at every window length up to `L = 512 bp`. **Mandatory fix:** Intergenic-only strata AND **synonymous-codon-preserving permutation nulls** (fixing exact amino-acid sequence & global codon usage, shuffling only synonymous codons/dicodons) + codon-position-3 (`W3-S3`) isolation.
2. **TE Self-Similarity & Target Site Duplications (TSDs) (Stage 2):** Never scan across intact TE bodies! Use **stitched pre-insertion host flanks** (excising the TE body + one exact TSD copy) validated against orthologous chimp/macaque empty loci.
3. **10-bp Tandem Repeats / Microsatellites:** `umap k50 == 1.0` + TRF/RepeatMasker masking + per-sequence Winsorized Huber cap on $C_m(f)$ + leave-one-cluster-out jackknife.
4. **Low-Frequency GC/CpG Drift:** Per-sequence quadratic detrending ($f < 1/40\text{ bp}^{-1}$) + local GC/AT/3-mer matching + non-overlapping block/chromosome-blocked permutations.

---

## 3. Concrete Public Validation Datasets

### A. Stage-1 Ground-Truth Chemical & MNase Maps (Validation + Claim A / Claim B)
- **Yeast H4S47C:** Brogaard et al. 2012 (*Nature*) — **GEO `GSE36063`** (`CP1` positive control + Claim B). *(Chereji et al. 2018 `GSE97290` deferred to Stage 2.)*
- **Mouse ESC H4S47C + Same-Cell MNase:** Voong et al. 2016 (*Cell*) — **GEO `GSE82127`** (`CP1` positive control + Claim B real-jitter benchmark comparing chemical vs. same-cell MNase dyads).
- **Human HeLa S3 Interphase/Metaphase Chemical Map (Preprint-Stage):** **GEO `GSE296340`** (bioRxiv `10.1101/2025.11.11.687715`; exact cleavage mutant, genome build, file formats, and download sizes verified directly from GEO in `CP0`) vs. human lymphoblastoid MNase-seq (Gaffney et al. 2012 — **GEO `GSE36979`**).
  - *Claim (A) — Steer 9 Closure:* Re-measure PCAWG + non-PCAWG `SBS17b`/`SBS28` sequence periodicity afresh on `DEV` and overlay context-normalized mutation rates $r(d) = O(d)/E(d)$ directly onto `GSE296340` interphase dyads (sensitivity: metaphase and shared) alongside descriptive `GSE36979` MNase, noting tumour-vs-HeLa cell-type mismatch plainly and noting Pich et al. 2018's broader cancer-cohort nucleosome periodicity results (per-signature details to be verified from full text).
- **`CP0` Prokaryote Null-Calibration Genomes:** *E. coli* K-12 MG1655 and *M. fervidus* DSM 2088 (exchangeable real-genome null calibration only in Stage 1).

### B. Stage-2 Deferred Datasets (DNA Damage, Breaks, Structural Variants & Mobile Elements)
- **COSMIC v3.4 (`SBS1–99`, `DBS1–11`, `ID1–18`) + PCAWG SVs & non-PCAWG WGS** (beyond Stage-1 `SBS17b`/`SBS28`).
- **END-seq / TOP2B:** Canela et al. (*Cell* 2017) — **GEO `GSE99197`**; **SPO11-oligo DSBs:** Lange et al. (*Cell* 2016) — Mouse **`GSE84689`**, Yeast **`GSE85253`**; **BLISS** & **RAG1/2** pre-B END-seq.
- **Retroviruses & TEs:** NCI **RID v2.0** (`rid.ncifcrf.gov`: HIV-1 vs. MLV), *de novo* cultured-cell L1 (Sultana/Flasch 2019), polymorphic 1000G/HGSVC L1/Alu vs. ancient RepeatMasker L1/Alu (**stitched pre-insertion host flanks**), yeast Ty1/Ty3/Ty5.

### C. Stage-2 Deferred Datasets (Tree of Life & Comparative Genomics)
- **Zoonomia 241 Mammals:** Progressive Cactus `241-mammalian-2020v2.hal` (`cgl.gi.ucsc.edu/data/cactus/` — mandatory AWS spot).
- **GTDB r220+ Prokaryote Histone Panel (Clade-Transition Blocked in Stage 2; 20-Genome Panel Is Descriptive Only):**
  - *Prior literature:* Herzel, Weiss & Trifonov (1999, *Bioinformatics* 15:187–193) already documented ~10-bp archaeal vs. ~11-bp bacterial genome-wide periodicities and the amphipathic $\alpha$-helix confound. Any Stage-2 novelty rests strictly on clade-blocked phylogenetic and synonymous-codon controls across newly available clades:
  - *Histone-bearing Archaea:* Euryarchaeota (*M. fervidus*, *T. kodakarensis*) + **Asgardarchaeota** (Loki/Heimdall/Hodarchaeales).
  - *Within-Archaea Negative Control:* **Histone-less Crenarchaeota/Thermoproteota** (*Sulfolobus*, *Pyrobaculum* — hyperthermophilic with reverse gyrase, packaging via Sul7d/Cren7 instead of histones).
  - *Natural Gain-of-Function Control:* Rare **histone-bearing Bacteria** (*Bdellovibrio*, *Leptospira*) vs. canonical **non-histone Bacteria** (*E. coli*, *B. subtilis*).
- **Eukaryotic Negative Control:** **Dinoflagellates** (bulk canonical nucleosome loss replaced by DVNP/HLPs).

### D. Stage-2 Deferred Datasets (Pioneer TFs & Chromatin-Model Auditing — Habitat #5)
- **NCAP-SELEX** (Zhu et al., *Nature* 2018 — **ENA `PRJEB22684`**, 220+ human TFs on nucleosomal vs. free DNA) + ENCODE pioneer ChIP-seq (`FOXA1`, `OCT4`, `SOX2`, `KLF4`, `GATA3`, `p53`, `CTCF`) + `NuPoP v2`, `DNAcycP2`, `ChromBPNet`, `AlphaGenome`.

---

## 4. Ranked Flagship Moonshot Deliverables (Stage 2 — Strictly Gated on `CP1` Survival)

1. **Flagship #1 (Starts with Stage-1 Claim A — Steer 9 Closure): *A Map-Free Rotational Geometry Atlas of Human DNA Damage, Breaks & Mobile Element Insertion.***
   - Closes Steer 9 on human chemical dyads (`GSE296340`, `SBS28` + `SBS17b`); in Stage 2, expands to COSMIC SBS/DBS/ID signatures, SVs, END-seq/TOP2B/SPO11/RAG DSBs, and stitched-flank HIV/MLV/L1/Alu integrations (any `Δφ0` analysis strictly gated on joint `(f, Δφ0)` multi-gap validation and interpreted as preference for pre-existing host-sequence discontinuities).
2. **Flagship #2 (Stage 2): *The Tree-of-Life Chromatin Code — Clade-Blocked Histone Emergence & 240-Mammal Compensatory Phase Conservation.***
   - Building explicitly on Herzel, Weiss & Trifonov (1999), tests whether archaeal (~10 bp) vs. eukaryotic (~10.25 bp) vs. bacterial (~11.1 bp) periodicities survive **synonymous-codon nulls** and **clade-transition blocking** across Asgardarchaeota, Crenarchaeota, histone-bearing Bacteria, and Dinoflagellates; AND tests **Zoonomia 240-mammal compensatory rotational-phase conservation** (AWS spot).
3. **Flagship #3 (Stage 2 / `weft-audit` Habitat #5): *Auditing `NuPoP v2`, `DNAcycP2`, `ChromBPNet` & `AlphaGenome` + Multi-Face Pioneer TF Geometry.***

---

## 5. `[SUPERSEDED]` Original Day-0 to Day-5 Validation Sketch

> **[SUPERSEDED — 2026-12-02]:** Every line of the original Day-0 to Day-5 sketch below is **RETIRED** and superseded by the single authoritative **Prediction & Kill-Gate Registry in [`ROADMAP.md` §3](../ROADMAP.md)** and the locked single-axis splits in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md). Specifically:
> - *"Day 0 Minimal Rust Prototype"* is **SUPERSEDED** by the Zero-Rust Stage-1 rule (Python/NumPy/SciPy + frozen `WEFT v1.0.0`).
> - *"HARD KILL #1 (FWER > 0.08)"*, *"σ = 5 bp jitter test >80% retention"*, *"HARD KILL #2 (halt and diagnose)"*, and *"HARD KILL #3 (≥ 2/3 pillars)"* are **SUPERSEDED** by `G0.1`–`G0.3`, `G1.0`, `G1.A`, and `G1.B` in `ROADMAP.md` §3.
> - *"Days 4–5 run once on untouched even chromosomes … held-out GTDB clades"* is **SUPERSEDED** by the Two-Vault Split Law (`VAULT_FINAL` remains sealed until `CP3` clears).

---

## 6. Pre-Data Prior Assessment (Unmeasured Opinion — Not a Gate)

*Note: The scores below reflect initial pre-data design intuition from 2026-12-01 prior to any calibration or measurement; actual Go/Kill decisions are governed solely by empirical `CP0`–`CP1` outcomes in [`ROADMAP.md` §3](../ROADMAP.md).*

| Dimension | Pre-Data Prior | Rationale |
|---|---:|---|
| **Feasibility** | *(Prior opinion)* | Compact DSP/permutation core; public datasets (exact Stage-1 footprint verified in `CP0`; 806 GB Zoonomia HAL stays Stage 2 on AWS). |
| **Novelty** | *(Prior opinion)* | 10-bp periodicity (and Herzel 1999's archaeal/bacterial contrast; Pich 2018's 10-bp nucleosome mutation-rate periodicity across tumour cohorts) are established in literature; candidate novelty sits in 1-bp chemical-resolution alignment, whether `S_cross` beats phase-invariant periodogram/ACF incumbents, clade-blocked synonymous-codon Tree-of-Life + 240-mammal compensatory conservation, and auditing `DNAcycP2`/`AlphaGenome`. |
| **Rigor Risk** | **High hazard** | Classic confounder minefield (10.8-bp $\alpha$-helix, Rayleigh bias, TRF repeats, TSDs, overlapping windows, cell-type mismatch, phylogenetic clade `N_eff`) — strictly gated by `Pre-CP0`, `CP0`, and `CP1`. |
