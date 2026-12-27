# Map-Free Nucleosome Geometry from Mobile-Element Scars Across Contrasting Chromatin Architectures

> **Lens:** Reference-genome-only transposable element (TE) & mobile-element integration scars across eukaryotic and archaeal chromatin architectures (zero VCFs, zero pop-gen cohorts, zero MNase-seq required for discovery).
> **Engine:** `Corduroy` / `weft-phase` (`run_mapfree_scan`, `compare_paired_a1`, `run_translational_scan`, `compare_translational_pair`, `TranslationalIndex`, `run_structural_decomposition`, `compare_decomposition_pair`, `cluster_donors`, `cluster_domains`, `fit_heteroscedastic_gmm`, `run_dyad_overlay`, `check_dyad_symmetry`, and per-genome `k-twins` Cross-Genome Pooling).

---

## Top-3 Ranked Summary Table

| Rank | Idea | Clade(s) | MNase Map Status | Est. $N$ (young, non-nested, TSD-verified) | Key `Corduroy` Modules | Primary Risk | Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1** | **Cross-Kingdom TE Superfamily Attack-Class & Helical-Pitch Atlas** (unsupervised discovery of rotational/translational attack guilds & *in vivo* helical repeat length across TE superfamilies) | Angiosperms (*Zea mays*, *Oryza*, *Arabidopsis*), Holocentric/Monocentric Insects (DToL Lepidoptera, *Drosophila*, *Tribolium*), Squamates (*Anolis*, *Podarcis*), Fungi | Mapped in 4 calibration models (*Z. mays*, *A. thaliana*, *D. melanogaster*, *S. cerevisiae*); **unmapped** across >99% of non-model clades & germline transposition windows | `25,000–60,000+` in *Z. mays* B73 alone; `5,000–30,000+` per non-model genome (`>200,000` pooled across 15+ clades) | `run_mapfree_scan`, `compare_paired_a1`, `run_translational_scan` (`Q1–Q4` w/ `strands_by_c`), `cluster_donors`, `run_dyad_overlay` (calibration) | Nested TE contamination, RepeatMasker terminus jitter (`±2–5 bp`), and TSD-motif leakage outside `±5–6 bp` mask | **GO — Flagship** (NAR / *Genome Research* / *MBE* / *PLOS Biology*) |
| **2** | **Loss of Nucleosome-Phased TE Integration Across the Dinoflagellate DVNP Chromatin Revolution** (core dinoflagellates vs. histone-bearing Alveolate sister lineages) | Core Dinoflagellates (*Symbiodinium*, *Breviolum*, *Polarella*) vs. Alveolate sister controls (*Perkinsus*, *Chromera*, Ciliates/Apicomplexa) | **No canonical nucleosomal MNase ladder** in core dinoflagellates (DVNP/HLP liquid-crystalline chromatin yields atypical MNRPs; Marinov et al. 2021) | `10,000–40,000+` per dinoflagellate genome (28–68% TE content); `3,000–15,000` in sister Alveolates (est. after non-nested filter) | `compare_paired_a1`, `run_mapfree_scan` (full `63`-freq spectrum), `run_structural_decomposition`, `cluster_domains` | Genomic `10.3 bp` `WW–SS` bending code may itself be eroded in dinoflagellates (must decouple from integration mechanics via background periodicity audit) + heavy repeat nesting | **GO — High-Impact Natural Experiment** (*PLOS Biology* / *MBE*) |
| **3** | **Macro- vs. Micro-Chromosomes & Holocentric vs. Monocentric Chromatin Compartments via TE Scars** (testing whether karyotype architecture rewires rotational/translational nucleosome geometry) | Squamates (*Anolis*, *Podarcis*) + cross-genome pooled VGP Birds (macro vs. micro); DToL Holocentric Lepidoptera (210 spp.) & *Rhynchospora* sedges vs. Monocentric insects/Poales | **Unmapped** in squamates, *Rhynchospora* sedges, & ~99% of 210 DToL Lepidoptera; sparse somatic MNase in *Gallus*/*Bombyx* | `10,000–40,000` per squamate/Lepidoptera/sedge genome; `8,000–25,000` pooled avian microchromosomes (est.) | `cluster_domains` (`500 kb` GC-residualized bins), `run_structural_decomposition`, `compare_decomposition_pair`, `compare_paired_a1`, `Q1–Q3` | Strong GC% & recombination contrast between macro- and micro-chromosomes (must verify local `k-twins` & GC-residualization eliminate compositional drift); avian young-TE scarcity on microchromosomes | **GO — Strong Companion / Standalone** (*Genome Research* / *MBE*) |

*Also evaluated below:* **Proposal 4 (Rank #4 — High-Risk/High-Reward Deep-Time Origin):** Archaeal Hypernucleosome IS/MITE Scars via Cross-Genome Pooling across GTDB (`Euryarchaeota`/`Asgard` vs. histone-free `Crenarchaeota` & `Bacteria`); **Proposal 5 (Rank #5 — Targeted Mechanistic Contrast):** Linker Histone H1 Loss & Fungal Chromodomain/Two-Speed Genomes (with explicit RIP-leakage audit); plus **Rejected/Deprioritized Ideas**.

---

## Shared Technical Foundation: Reference-Only Pre-Insertion Host Sequence Reconstruction (TSD Excision Rule)

Every reference-genome TE scar analysis requires exact **pre-insertion host DNA reconstruction** before passing coordinates to `Corduroy`. Measuring directly across the left or right TE junction without excision contaminates half of the `147 bp` / `501 bp` window with TE sequence (which carries its own internal repeats and positioning signals, e.g., *Alu* or LTR tandem motifs).

For a single non-nested TE insertion on chromosome $C$ with 0-based half-open TE body coordinates $[s_{\text{TE}}, e_{\text{TE}})$ and verified flanking Target Site Duplication (TSD) of length $d$ (`d ∈ [2, 15]` bp depending on superfamily: e.g., `5 bp` for `LTR/Copia` & `LTR/Gypsy`, `8 bp` for `DNA/hAT`, `9 bp` for `DNA/Mutator`, `3 bp` for `DNA/CACTA`, `2 bp` for `DNA/TcMar`):
1. **Left and right TSD intervals:** $\text{TSD}_L = [s_{\text{TE}} - d,\; s_{\text{TE}})$ and $\text{TSD}_R = [e_{\text{TE}},\; e_{\text{TE}} + d)$. Require **exact identity** ($\text{seq}(\text{TSD}_L) = \text{seq}(\text{TSD}_R)$) for young insertions (or Hamming distance $\le 1$ only for $d \ge 8$ bp, logged as a sensitivity stratum).
2. **Exact pre-insertion host window (keeping ONE copy of the TSD):**
   $$S_{\text{pre}} = C[s_{\text{TE}} - d - L_{\text{left}} : s_{\text{TE}}] \;\Vert\; C[e_{\text{TE}} + d : e_{\text{TE}} + d + L_{\text{right}}]$$
   where $\Vert$ denotes concatenation. This removes the TE body *and* the duplicated right TSD copy, restoring the exact ancestral pre-insertion host duplex containing the single original $d$-bp target site.
3. **Coordinate anchor ($x = 0$):** Center $x = 0$ at the **midpoint of the retained single TSD** (specifically $\lfloor d/2 \rfloor$ nt downstream of $s_{\text{TE}} - d$, i.e., `pos = s_TE - d + d // 2` in pre-insertion coordinates; for even $d$, keep a consistent half-integer convention across all elements of that superfamily and test the `+1 bp` shift sensitivity, which shifts $\varphi$ by a deterministic $2\pi / 10.3 \approx 35^\circ$).
4. **Strand orientation (`strands_by_c`):** For asymmetric elements (`LTR/Copia`, `LTR/Gypsy`, `LINE`, oriented `IS` elements), orient $S_{\text{pre}}$ to the **5′→3′ strand of the inserted TE** (reverse-complementing $S_{\text{pre}}$ for `−`-strand insertions). Because integrase/endonuclease complexes (e.g., Ty1, PFV, L1) make staggered cuts with defined polarity relative to the TE 5′→3′ axis, strand orientation preserves asymmetric dyad-relative cleavage geometry (critical for `Q4` and asymmetric `Q2`/`Q3` profiles).
5. **Local `k-twins` extraction:** Extract local `1:K` `7-mer`-matched control windows from the **unmasked, non-TE host genome** within `200–500 bp` (fallback `1500 bp`) of `[s_TE - d, e_TE + d)` for `A1` (`600–2000 bp` for `Q1–Q4`), anchored on the exact same `7-mer` centered on $x=0$ of $S_{\text{pre}}$ — requiring both the reconstructed host window *and* its matched `k-twins` to be 100% free of other annotated repeats (`EDTA`/RepeatMasker mask) and assembly gaps (`N`).

---

## Proposal 1 (Rank #1 — Flagship): A Reference-Only, Cross-Kingdom Atlas of Transposable Element Rotational & Translational Nucleosome Attack Geometry

### 1. Biological Question & Why Map-Free Enables It
Structural cryo-EM and experimental *de novo* insertion studies in a few model organisms have revealed that mobile elements interact with nucleosomes in strikingly divergent ways:
- **Nucleosome-core outward-groove attackers:** Retroviral intasomes (`HIV-1`, `PFV`) capture nucleosomal DNA over naked DNA and integrate with `~10 bp` rotational phasing (cryo-EM places the PFV intasome at `SHL ±3.5` on the H2A–H2B interface; Maskell et al. 2015 *Nature*; Pryciak & Varmus 1992). Yeast `Ty1` (`LTR/Copia`) targets nucleosomes upstream of Pol III genes with `~10–11 bp` rotational periodicity and asymmetric `~70–74 bp` hotspots on the H2A–H2B surface (Baller et al. 2012 *Genome Res.*). Plant `LTR/Copia` (`ONSEN`/Evade) targets H2A.Z-enriched nucleosomes in *Arabidopsis* (Quadrana et al. 2019 *Nature Communications*).
- **Linker / NDR opportunists:** *Hermes* (`DNA/hAT`) strongly avoids nucleosome-bound DNA in yeast, targeting nucleosome-free regions (Gangadharan et al. 2010 *PNAS*), and human `LINE-1` endonuclease cleavage is enriched in AT-rich nucleosome-depleted/linker chromatin (Sultana et al. 2019 *Molecular Cell*).
- **Factor-tethered / heterochromatin specialists:** Yeast `Ty3` (`LTR/Gypsy`) integrates directly via TFIIIB with minimal nucleosome rotational phasing, whereas chromovirus `LTR/Gypsy` integrases carry C-terminal chromodomains tethering them to H3K9me3 heterochromatin (Gao et al. 2008; Majumdar et al. / *S. pombe* Tf1 studies).

**The open biological questions:**
1. **Superfamily face-partitioning & discrete attack classes:** Across the major eukaryotic TE superfamilies (`LTR/Copia`, chromodomain vs. non-chromodomain `LTR/Gypsy`, `LINE/L1/CR1/RTE`, `DNA/hAT`, `DNA/Mutator`, `DNA/CACTA [CMC-EnSpm]`, `DNA/PIF-Harbinger`, `DNA/TcMar`), do subfamilies within a single genome partition into **discrete multimodal rotational/translational nucleosome-attack guilds** — and are those guilds conserved across kingdoms (plants, insects, vertebrates, fungi), or do they invert when a superfamily jumps between clades?
2. **Map-free *in vivo* helical repeat length (`10.0–10.6 bp`):** Classical sequence studies (Trifonov & Sussman 1980; Bettecken & Trifonov 2009; Brogaard et al. 2012) showed that nucleosomal DNA has a species- and context-dependent helical repeat length (`~10.2–10.5 bp`). Can young germline TE scars measure the **true *in vivo* nucleosomal helical pitch** directly from the `63`-frequency `A1` narrowband peak $1/f^*$ across unmapped eukaryotic kingdoms without a single MNase experiment?

**Why map-free enables it:** Most TE superfamilies are epigenetically silenced in somatic tissues and transpose exclusively in germline, meiotic, gametophytic, or stress-activated cells whose nucleosome maps do not exist. Measuring somatic MNase-seq in 50 non-model species would miss the germline chromatin state at the moment of transposition anyway. By contrast, **every young, intact, TSD-bounded TE in a reference genome is a fossilized germline integration assay** — requiring *only* a reference FASTA and structural TE annotation (zero VCFs, zero chromatin wet-lab assays).

### 2. Exact Genomic Event Definition, TSD Excision Rule, Anchor & Strand Orientation
- **Events:** Structurally intact, non-nested, young TE insertions filtered strictly by age:
  - **LTR retrotransposons (`LTR/Copia`, `LTR/Gypsy`):** `EDTA`/`LTR_retriever` structural calls (`Method=structural`) with verified `5 bp` TSD (`tsd=` exact match), canonical termini (`TG...CA`), and `ltr_identity >= 0.985` (corresponding to very recent transposition with minimal post-insertion host-flank drift).
  - **TIR DNA transposons (`DNA/Mutator` `9 bp` TSD, `DNA/hAT` `8 bp` TSD, `DNA/CACTA` `3 bp` TSD, `DNA/PIF-Harbinger` `3 bp` TSD, `DNA/TcMar` `2 bp` TSD):** `EDTA` structural TIR calls (`tsd=` exact match) or RepeatMasker full-length calls (`%div <= 3.0%`, both 5′ and 3′ consensus truncations `<= 5 bp`, exact TSD programmatically recovered within `±3 bp` of annotated termini).
  - **Non-LTR retrotransposons (`LINE/L1/CR1/RTE`):** Full-length or 5′-truncated young insertions (`%div <= 2.5%`) with exact 3′ poly(A) junction + programmatic `7–20 bp` TSD verification (excluding copies without verified TSDs to prevent boundary jitter).
- **TSD excision & anchor:** Apply the Shared Protocol above to reconstruct the exact pre-insertion host `147 bp` (`A1`) and `501 bp` (`Q1–Q4`) windows, centered at the TSD midpoint ($x = 0$). Exclude any insertion whose reconstructed `±250 bp` flank overlaps *any* annotated TE, tandem repeat, or low-complexity region (`non-nested` guard).
- **Strand orientation:** Orient all `LTR/Copia`, `LTR/Gypsy`, and `LINE` windows to the TE 5′→3′ strand (`strands_by_c`) to test asymmetric dyad-relative cleavage (`Q4` & signed `Q2`); run both unoriented and TIR-oriented modes for symmetric Class II DNA transposons.

### 3. Specific `Corduroy` Modules Used & Extensions Needed
- **`run_mapfree_scan` & `compare_paired_a1`:** Primary rotational phasing (`147 bp`, masked GLS `±6 bp` — widened to `±(ceil(d/2)+4) bp` for `8–9 bp` TSDs like `hAT`/`Mutator` — across `WW–SS` and all 16 dinucleotide channels), narrowband specificity `R_nb` (`10.0–10.6 bp` vs sidebands `7.5–9.0` & `11.5–13.5 bp`), circular phase `φ` + block-bootstrap CI, and local `1:K` `k-twins` (`200–500 bp`, fallback `1500 bp`). Paired contrasts directly test `LTR/Copia` vs `LTR/Gypsy`, `DNA/Mutator` vs `DNA/hAT`, and chromodomain vs non-chromodomain `Gypsy` *within the same genome*.
- **`run_translational_scan` & `compare_translational_pair` (`TranslationalIndex`):** `±250 bp` (`501 bp`) windows with `k-twins` (`600–2000 bp`) and `strands_by_c` for `Q1` (dyad coherence `p_coh`), `Q2` (nearest dyad distance: core vs linker), `Q3` (phased nucleosome-array envelope), and **`Q4` (strand-oriented SHL offset & `R²`)** — explicitly testing whether oriented TE integrases break the unoriented Q4 ambiguity observed in human somatic mutations!
- **`cluster_donors` (`fit_heteroscedastic_gmm`):** Treat individual **TE subfamilies** (every subfamily with $N \ge 200$ young intact non-nested copies) as `groups_by_c`. Fit Extreme-Deconvolution ECM heteroscedastic GMM on subfamily `(A1_cos, A1_sin, Q1/Q2)` feature vectors with `K=1` parametric bootstrap LRT and split-half validation to test formally whether the mobilome clusters into $K \ge 2$ discrete rotational/translational attack guilds without using superfamily labels!
- **`run_structural_decomposition`:** Verify whether each superfamily's `A1`/`Q1–Q3` signal is uniform across chromosomes or concentrated in specific genomic macroblocks (e.g., pericentromeric heterochromatin vs gene-rich arms).
- **`run_dyad_overlay` & `check_dyad_symmetry` (Calibration Arm Only):** Ground-truth the map-free `A1`/`φ`/`Q2` readouts against published MNase-seq / chemical dyad maps in *Zea mays* B73, *Arabidopsis thaliana*, *Drosophila melanogaster*, and *S. cerevisiae* (confirming that map-free `φ` and `Q2` recover the true physical nucleosome face and core-vs-linker preference!).
- **Small tool extension needed:**
  1. Variable central GLS mask half-width `mask_half_width = max(6, ceil(tsd_len / 2) + 4)` passed per-superfamily so `8–9 bp` TSDs (`hAT`, `Mutator`) are cleanly masked out of the GLS regression.
  2. Sub-bin parabolic/sinc peak interpolation on the `63`-frequency `A1` spectrum to extract continuous helical-pitch point estimates $\hat{P} = 1/\hat{f}^*$ with block-bootstrap CIs (`±0.05 bp` target precision).

### 4. Verified Public Data Sources & Estimated $N$
- **Primary Calibration + High-Power Plant Anchor — *Zea mays* B73 v5 (`GCF_902167145.1` / `Zm-B73-REFERENCE-NAM-5.0`):**
  - Pre-annotated `EDTA` GFF3 with `ltr_identity=`, `tsd=`, `motif=` attributes at MaizeGDB (`https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.TE.gff3.gz`; Hufford et al. 2021 *Science*; Stitzer et al. 2021 *PLOS Genetics*).
  - **Verified total counts (Stitzer et al. 2021):** **143,067** LTR retrotransposons (`RLC` Copia, `RLG` Gypsy, `RLX`) and **171,570** TIR DNA transposons (`DTA` hAT, `DTC` CACTA, `DTH` PIF-Harbinger, `DTM` Mutator, `DTT` TcMar). **Estimated young (`ltr_identity >= 0.985`) non-nested TSD-verified $N$:** `~25,000–60,000` in B73 alone, scaling to `>250,000` across the 26 maize NAM founder `EDTA` annotations (Hufford et al. 2021; MaizeGDB).
- **Cross-Kingdom Reference Genomes (Reference-Only, Pre-Annotated):**
  - **Insects (UCSC GenArk `hgdownload.soe.ucsc.edu/hubs/` + DToL / Earl Grey):** *Drosophila melanogaster* (`GCF_000001215.4`, FlyBase/UCSC `rmsk`), *Bombyx mori* (`GCF_030269925.1`), *Danaus plexippus* (`GCF_009731565.1`), *Tribolium castaneum* (`GCF_031307605.1`), plus Baril et al. (2024 *MBE*) Earl Grey pipeline & Zenodo arthropod TE annotations (`10.5281/zenodo.5675911` / `5654615`). Est. young TSD-verified $N$: `5,000–25,000` per species `[estimate]`.
  - **Vertebrates / Squamates (UCSC GenArk `.repeatMasker.out.gz` / `rmsk.bb`):** *Anolis carolinensis* (`GCF_035594765.1`, `rAnoCar3.1.pri`), *Podarcis muralis* (`GCF_004329235.1`). Est. young TSD-verified $N$: `15,000–40,000` per species `[estimate]`.
  - **Fungi:** `MycoMobilome` consensus library (Zenodo) applied to RIP-free fungal reference genomes (e.g., Basidiomycota / Saccharomycotina). Est. $N$: `3,000–15,000` pooled `[estimate]`.
- **Optional Calibration Maps:** Published MNase-seq in *Z. mays* B73 (Vera et al. 2014 *Plant Cell* `[exact GEO accession unverified]`), *A. thaliana*, *D. melanogaster*, and *S. cerevisiae* (Brogaard et al. 2012 *Nature*).

### 5. Ruthless Confounder & Failure-Mode Checklist
1. **Strong TSD sequence motifs (`TA` in TcMar, `TTAA` in piggyBac, `TAA` in PIF-Harbinger, `5 bp` AT-rich target preference in LTRs):** Can create a local `WW–SS` spike near $x = 0$ that leaks into GLS harmonics if under-masked or starves local `k-twins`. **Mitigation:** Mask `±(ceil(d/2)+4) bp` around $x = 0$; enforce exact `7-mer` local `k-twin` matching; require `>= 90%` twin match rate within `500 bp`; run mask-width ablation (`±6, ±9, ±12 bp`).
2. **Nested / degraded old TEs:** In TE-dense genomes like maize (~80% TE), most LTRs insert *into other LTRs*. Reconstructing flanks across nested TEs samples another TE's internal sequence rather than host chromatin! **Mitigation:** Strictly reject any TE whose reconstructed `±250 bp` pre-insertion flank overlaps *any* annotated repeat or simple tandem repeat; report survival fraction transparently.
3. **Post-insertion mutation drift & GC erosion (e.g., methylated `5mC→T` deamination in plants/vertebrates):** Older insertions accumulate CpG/CHG transitions in silenced TE flanks, shifting `WW–SS` amplitude relative to unmethylated `k-twins`. **Mitigation:** Restrict strictly to ultra-young insertions (`ltr_identity >= 0.99` vs `0.985–0.99` age-decay titration) — true pre-insertion chromatin phasing **must be strongest in the youngest (`ltr_identity = 1.00`) bin and decay monotonically with age**, whereas post-insertion mutational artifacts *grow* with age! (This age-monotonicity test is a killer built-in falsifier.)
4. **Purifying selection near genes / exons:** DNA transposons (`Mutator`, `hAT`, `P-element`) preferentially insert near 5′ UTRs/promoters, where gene-proximal NDRs and exon-border `3 bp` codon periodicity could confound `k-twins`. **Mitigation:** Stratify strictly into **intergenic (>2 kb from genes)** vs **gene-proximal** arms; require `k-twins` to match exon/intron/intergenic annotation class; check `63`-period spectrum for `3.0 bp` / `6.0 bp` / `9.0 bp` coding harmonics leaking into sidebands.
5. **RepeatMasker boundary error (`±2–5 bp`):** In genomes without `EDTA` structural GFF3s, raw RepeatMasker start/end coordinates jitter by `1–5 bp`, which washes out `10.3 bp` rotational phase (`φ`). **Mitigation:** Never use raw RepeatMasker edges directly; require exact programmatic flanking TSD recovery within `±3 bp` of annotated termini (`TSD_L == TSD_R`), dropping all unverified boundaries.
6. **`63`-period sideband artifacts & weak genome-wide `10.3 bp` code:** Verify `R_nb` against sidebands (`7.5–9.0` & `11.5–13.5 bp`) and confirm background non-TE genome windows exhibit detectable `10.3 bp` autocorrelation.

### 6. Concrete 1-Day Smoke Test (Explicit Pass/Kill Criterion)
- **Target:** *Zea mays* B73 v5 (`GCF_902167145.1` + `Zm-B73-REFERENCE-NAM-5.0.TE.gff3.gz`, single genome, 100% pre-annotated with `EDTA` `tsd=` and `ltr_identity=`).
- **Execution (<4 hours on 12 local CPU threads):**
  1. Parse `Zm-B73-REFERENCE-NAM-5.0.TE.gff3.gz`, retain non-nested, TSD-verified young insertions across 4 contrasting superfamilies: `LTR/Copia` (`ltr_identity >= 0.99`), `LTR/Gypsy` (`ltr_identity >= 0.99`), `DNA/Mutator` (`DTM`), and `DNA/hAT` (`DTA`), separating intergenic vs. gene-proximal strata.
  2. Run `run_mapfree_scan` (`A1`, `R_nb`, `φ`), `compare_paired_a1` (`Copia` vs `Gypsy`; `LTR` vs `Mutator`/`hAT`), `run_translational_scan` (`Q1–Q3`), and `cluster_donors` across all subfamilies with $N \ge 200$.
  3. Run the **age-decay falsifier** comparing `ltr_identity >= 0.995` vs `0.95–0.97` vs `<0.90`.
- **Pass Criterion:**
  - At least `>= 2` superfamilies retain $N \ge 2,000$ clean non-nested TSD-verified intergenic insertions with `>= 90%` local `k-twin` pairing;
  - At least one superfamily clears narrowband rotational significance (`A1` permutation $p < 0.001$, `R_nb >= 1.5`, stable across `±6` and `±9 bp` masks) **AND** shows either (a) a statistically significant phase/amplitude/core-vs-linker contrast between two superfamilies (`compare_paired_a1` or `compare_translational_pair` $p < 0.001$), OR (b) `cluster_donors` rejects `K=1` (`bootstrap LRT p < 0.01`, replicated across split-halves);
  - Signal is **stronger or equal in youngest (`ltr_identity >= 0.995`) than degraded (`<0.95`) insertions**.
- **Kill Criterion:** If young non-nested intergenic TEs show `R_nb < 1.15` (indistinguishable from sidebands / `k-twins`) across all 4 superfamilies *despite* confirmed background genome `10.3 bp` periodicity, OR if signal *increases* with TE age (proving post-insertion methylation/deamination artifact rather than integration geometry), **KILL** the reference-only TE rotational atlas.

---

## Proposal 2 (Rank #2): Loss of Nucleosome-Phased TE Integration Across the Dinoflagellate DVNP Chromatin Revolution

### 1. Biological Question & Why Map-Free Enables It
Core dinoflagellates (*Symbiodinium*, *Breviolum*, *Polarella*) underwent the most radical chromatin transformation in eukaryotic history: they replaced canonical histone octamers as the primary DNA-packaging unit with **DVNP** (Dinoflagellate Viral Nuclear Protein, acquired via horizontal gene transfer from a giant virus) and bacterial-derived **HLPs**, producing permanently condensed liquid-crystalline chromosomes organized into transcription-driven `dinoTADs` (Marinov et al. 2021 *Nature Genetics*; Nand et al. 2021 *Nature Genetics*). Yet dinoflagellate genomes retain transcriptionally active core histone genes at low abundance, raising an unsolved question: **do trace canonical nucleosomes still package specific genomic compartments (such as TE silencing zones or transcription boundaries), or has chromatin-guided transposition lost its `10.3 bp` nucleosomal signature entirely?**

**Why map-free enables it:** Standard MNase-seq fails to recover canonical `147 bp` nucleosomal ladders in dinoflagellates (producing atypical micrococcal nuclease-resistant profiles, MNRPs), and most dinoflagellates are intractable for chemical dyad mapping. Meanwhile, dinoflagellate genomes are massive TE ecosystems (**28–68%** repetitive DNA, rich in `LTR/Copia`, `LTR/Gypsy`, `LINE`, and DNA transposons). Comparing TE insertion scars in **core dinoflagellates** directly against their **canonical-nucleosome-bearing Alveolate sister lineages** (*Perkinsus marinus* [Perkinsozoa, immediate sister group!], *Chromera velia* [Chromerida], plus Apicomplexa/Ciliates) yields a clean evolutionary natural experiment with **three mutually exclusive, all-publishable outcomes**:
1. **Clean Negative Control / Global Loss:** Canonical `10.3 bp` TE phasing is present in nucleosome-bearing sister Alveolates (`Perkinsus`/`Chromera`) and collapses globally (`A1 ≈ 0`, `R_nb ≈ 1`) in core dinoflagellates — proving *both* that dinoflagellate TEs transpose in non-nucleosomal chromatin *and* that `Corduroy`'s TE `10.3 bp` signal in other eukaryotes is a true histone-octamer signature (not an intrinsic integrase artifact).
2. **Residual Nucleosome Compartments:** Global `A1 ≈ 0`, but `cluster_domains` / `run_structural_decomposition` uncovers focal domains with intact `10.3 bp` phasing (e.g., at unidirectional gene-block boundaries or `5hmU`-depleted regions), mapping *in vivo* where residual canonical nucleosomes live in the dinokaryon!
3. **Novel DVNP/HLP Periodicity:** The `63`-frequency narrowband scan detects a *shifted* non-octamer periodicity outside `10.0–10.6 bp` unique to dinoflagellate TE scars, providing the first *in vivo* sequence-periodicity readout of DVNP/HLP DNA wrapping.

### 2. Exact Genomic Event Definition, TSD Excision Rule, Anchor & Strand Orientation
- **Events:** Young, full-length, non-nested `LTR/Copia`, `LTR/Gypsy`, and `LINE` / `DNA/hAT` / `DNA/TcMar` insertions identified via unified `EDTA` + `RepeatModeler`/`RepeatMasker` annotation run identically across both core dinoflagellates and Alveolate sister genomes (critical: identical annotation pipeline across arms prevents pipeline-artifact contrasts!).
- **Strict filtering:** `LTR` `ltr_identity >= 0.98` (or RepeatMasker `%div <= 3.0%` with full-length consensus coverage), exact verified flanking TSD (`TSD_L == TSD_R`), and zero overlap of reconstructed `±250 bp` pre-insertion flanks with any other TE or simple repeat.
- **TSD excision, anchor, & orientation:** Exact Shared Protocol (keep one TSD copy, anchor $x = 0$ at TSD midpoint, strand-orient LTR/LINE insertions 5′→3′).
- **Mandatory Baseline Arm (Genome-Wide Bending Code Audit):** Alongside TE scars, draw `50,000` random non-TE, non-coding windows per genome to measure each genome's *background* `WW–SS` `10.3 bp` autocorrelation — essential to distinguish *"no nucleosome-phased integration"* from *"complete loss of genomic `10.3 bp` sequence code"*.

### 3. Specific `Corduroy` Modules Used & Extensions Needed
- **`compare_paired_a1` & `run_mapfree_scan`:** Direct paired contrast of homologous TE superfamilies (`LTR/Copia`, `LTR/Gypsy`) between core dinoflagellates and nucleosome-bearing sister Alveolates across the full `63`-frequency spectrum (scanning not only `10.0–10.6 bp` but also checking all other frequency bands for shifted DVNP/HLP periodicities, with FWER control across all 63 frequencies).
- **`run_translational_scan` (`Q1–Q3`):** Compare translational dyad coherence (`Q1`) and phased nucleosome-array envelopes (`Q3`) — testing whether the `~180–200 bp` eukaryotic nucleosome-array signature disappears completely in core dinoflagellates.
- **`run_structural_decomposition` & `cluster_domains`:** Partition dinoflagellate chromosomes into GC-residualized `500 kb` bins (or unidirectional transcription-block boundary vs. interior macroblocks; Marinov et al. 2021) to test via Extreme-Deconvolution ECM GMM (`K=1` LRT) whether any focal genomic compartment retains canonical `10.3 bp` rotational phasing.
- **Small tool extension needed:** Add a 63-frequency max-statistic permutation scan (reporting the top non-`10.3 bp` narrowband peak with multiple-testing-corrected $p$-value across all tested frequencies) so shifted DVNP/HLP periodicities can be tested rigorously without cherry-picking.

### 4. Verified Public Data Sources & Estimated $N$
- **Core Dinoflagellates (DVNP/HLP chromatin):**
  - *Polarella glacialis* (`GCA_905237085.1`, CCMP1383, ~2.7–3.0 Gb, **45.9–68% repetitive**, abundant LTR retrotransposons).
  - *Symbiodinium microadriaticum* (`GCA_001939145.1`, CCMP2467, **27.9% TEs**, LTR + LINEs).
  - *Breviolum minutum* (`symbB.v1.0`; Hi-C/dinoTAD tracks in GEO `GSE153950`, BioProject `PRJNA591730`; Marinov et al. 2021 *Nature Genetics* — allows optional `dinoTAD` boundary overlay!).
  - **Est. young non-nested TSD-verified $N$:** `10,000–40,000+` per dinoflagellate genome `[estimate; exact non-nested intact LTR/DNA counts require running EDTA/TSD filter on assemblies]`.
- **Canonical-Nucleosome Alveolate Sister Controls:**
  - *Perkinsus marinus* (`GCA_000006405.1`, Perkinsozoa — immediate sister phylum to dinoflagellates, canonical histones).
  - *Chromera velia* (`GCA_018398765.1`, Chromerida — photosynthetic alveolate sister, documented chromodomain-fused TEs).
  - Optional outer Alveolate controls with published MNase-seq: *Tetrahymena thermophila* / *Toxoplasma gondii* `[exact accessions to verify at CP0]`.
  - **Est. young non-nested TSD-verified $N$:** `3,000–15,000` pooled across sister Alveolates `[estimate — compact genomes may require pooling 4–6 sister alveolate assemblies via Cross-Genome Pooling]`.

### 5. Ruthless Confounder & Failure-Mode Checklist
1. **Loss of genomic `10.3 bp` `WW–SS` bending code itself (THE #1 CONFOUNDER):** If dinoflagellates lost histones hundreds of millions of years ago, selection maintaining a genome-wide `10.3 bp` `WW–SS` sequence code may also have eroded. If the background genome has zero `10.3 bp` periodicity, `A1 = 0` at TE sites cannot separate *"TEs ignore nucleosomes"* from *"there is no sequence code for Corduroy to read"*. **Mitigation:** Measure background genomic `10.3 bp` `WW–SS` spectral power in both dinoflagellates and sister Alveolates first! Even if the genomic code itself vanished, demonstrating *co-extinction of the genomic `10.3 bp` code AND TE phasing* across the Perkinsozoa→Dinoflagellata transition is itself a landmark finding — as long as it is framed honestly and not over-claimed as an active-exclusion mechanism.
2. **Base modification (`5hmU` replacing up to ~70% of thymine in dinoflagellates):** Heavy `5hmU` substitution alters DNA flexibility and mutational spectra (especially inside LINEs/TEs). **Mitigation:** Test all 16 dinucleotide channels separately (not just `WW–SS`), and check GC/AT-matched `k-twins` locally within `200–500 bp` where `5hmU` domain density is locally matched.
3. **Heavy repeat nesting & short-read scaffolding gaps:** *Symbiodinium* (`GCA_001939145.1`) is more fragmented than long-read *Polarella* (`GCA_905237085.1`), and high repeat fractions (`46–68%`) cause rampant TE-in-TE nesting. **Mitigation:** Prioritize long-read *Polarella glacialis* (`GCA_905237085.1`) as the primary discovery arm; strictly enforce `±250 bp` repeat-free, `N`-free reconstructed flanks.
4. **Ancient TE burst bias:** *S. microadriaticum* shows an ancient Kimura divergence peak; ancient TEs lose phase via indels/drift. **Mitigation:** Filter strictly to the young tail (`ltr_identity >= 0.98` / `%div <= 3%`); verify age-decay curve.
5. **Compact Alveolate sister `N`:** *Perkinsus* and *Chromera* have much smaller genomes than dinoflagellates, so a single sister genome may have fewer than `5,000` young non-nested TEs. **Mitigation:** Use **Cross-Genome Pooling** across `4–8` nucleosome-bearing Alveolate sister assemblies (Perkinsozoa + Chromerida + Ciliates) with per-genome local `k-twins`.

### 6. Concrete 1-Day Smoke Test (Explicit Pass/Kill Criterion)
- **Target:** Long-read *Polarella glacialis* (`GCA_905237085.1`) vs. nucleosome-bearing sister *Chromera velia* (`GCA_018398765.1`) + *Perkinsus marinus* (`GCA_000006405.1`).
- **Execution (<6 hours on 12 local CPU threads):**
  1. Run fast structural `LTR_retriever` / `LTRharvest` (`ltr_identity >= 0.98`, exact `5 bp` TSD) on *P. glacialis*, *C. velia*, and *P. marinus*.
  2. Run (a) background non-TE genome `WW–SS` `63`-frequency spectrum audit (`50,000` windows/species), and (b) `run_mapfree_scan` + `compare_paired_a1` on non-nested young LTR scars (`147 bp`, local `k-twins`).
- **Pass Criterion:**
  - *P. glacialis* yields `N >= 3,000` clean non-nested TSD-verified young LTRs AND sister Alveolates yield `N >= 1,500` combined (with `>= 85%` `k-twin` pairing);
  - Nucleosome-bearing Alveolate sisters display significant `10.0–10.6 bp` rotational phasing (`A1` $p < 0.01$, `R_nb >= 1.35`), **AND** *P. glacialis* shows a statistically significant contrast (`compare_paired_a1` $p < 0.01$: either collapse to `R_nb < 1.15`, focal `cluster_domains` heterogeneity, or a reproducible shifted frequency peak).
- **Kill Criterion:** If the nucleosome-bearing Alveolate sister controls *also* fail to yield clean `N >= 1,000` young TSD-verified TEs or show `A1 ≈ 0` (`R_nb < 1.15`, meaning the positive-control clade lacks power or active phased TEs), **KILL** the Alveolate sister comparison (or pivot positive control to a broader SAR supergroup sister, e.g., Stramenopiles/diatoms, before committing).

---

## Proposal 3 (Rank #3): Macro- vs. Micro-Chromosomes & Holocentric vs. Monocentric Chromatin Compartments via TE Scars

### 1. Biological Question & Why Map-Free Enables It
Two major transitions in chromosome-scale chromatin architecture remain virtually unexamined at base-pair nucleosome resolution:
- **Arm A — Amniote Macro- vs. Micro-Chromosomes:** Avian and squamate reptile genomes split sharply into gene-poor, AT-rich, peripheral **macrochromosomes** and tiny, hyper-gene-dense, GC-rich, high-recombination, centrally localized **microchromosomes** (resolved end-to-end only recently by VGP HiFi + Hi-C assemblies). Does the extreme nuclear compaction, GC bias, and hyper-methylation of microchromosomes alter **nucleosome rotational phasing (`A1`, `φ`, pitch)** or **core-vs-linker translational accessibility (`Q1–Q3`)** for the *exact same TE superfamily* inserting on macro- vs. micro-chromosomes?
- **Arm B — Holocentric vs. Monocentric Chromosomes (Two Independent Origins!):** Holocentric chromosomes — where CENH3/kinetochore attachment is distributed chromosome-wide rather than confined to one centromere — evolved independently in **Lepidoptera** (210 chromosomally complete DToL genomes sharing 32 ancestral "Merian elements", where small holocentric chromosomes counterintuitively accumulate *higher* TE densities; Wright et al. 2024 *Nature Ecology & Evolution*) and in **Cyperaceae sedges** (*Rhynchospora pubera*, where thousands of interspersed `Tyba` satellite arrays act as repeat-based holocentromeres with distinct nucleosome-bendability; Hofstatter et al. 2022 *Cell*). Does chromosome-wide kinetochore chromatin flatten the classical monocentric **pericentromere-vs-arm dichotomy** in TE nucleosome geometry — and do TE scars adjacent to `Tyba` holocentromeric units in *Rhynchospora* show distinct rotational/translational geometry compared to non-`Tyba` intervals?

**Why map-free enables it:** Neither squamate microchromosomes, nor *Rhynchospora* holocentromeres, nor ~99% of the 210 DToL Lepidoptera species have MNase-seq or chemical dyad maps — and standard ChIP/Hi-C maps cannot resolve `10.3 bp` rotational phase `φ` or germline integration geometry. `Corduroy`'s `cluster_domains` (`500 kb` GC-residualized bins) and `run_structural_decomposition` are purpose-built to test whether large-scale chromosome architecture partitions a genome into discrete nucleosome-geometry compartments using **reference genomes only**.

### 2. Exact Genomic Event Definition, TSD Excision Rule, Anchor & Strand Orientation
- **Arm A (Squamate + Pooled VGP Bird Macro vs. Micro):**
  - *Primary single-species power:* Squamate reptiles (*Anolis carolinensis* `GCF_035594765.1`, *Podarcis muralis* `GCF_004329235.1`) — which retain diverse, active young `LINE` (`L2`/`CR1`/`R4`), `LTR` (`Gypsy`/`ERV`), and `DNA` (`hAT`/`TcMar`) superfamilies on *both* macro- and micro-chromosomes!
  - *Cross-amniote replication (Cross-Genome Pooling):* Because individual bird genomes (*Gallus gallus* `GCF_016699485.2`, *Taeniopygia guttata* `GCF_003957565.2`) are TE-sparse (~7–10% TEs) and dominated by ancient CR1s, **pool young (`%div <= 3.0%`) TSD-verified `ERV/LTR` and `CR1` insertions across 15–30 VGP bird assemblies** from UCSC GenArk, using each bird's own local `k-twins` (canceling species-level GC shifts) to build high-powered avian macro- vs. micro-chromosome arms.
- **Arm B (Holocentric vs. Monocentric — Animals & Plants):**
  - *Animals:* Young TSD-verified `LTR/Copia`, `LTR/Gypsy`, `LINE/RTE`, and `DNA/hAT` insertions in holocentric Lepidoptera (*Bombyx mori* `GCF_030269925.1`, *Danaus plexippus* `GCF_009731565.1`, plus 10–20 DToL Lepidoptera from Wright et al. 2024) vs. monocentric insect sister orders (*Drosophila melanogaster* `GCF_000001215.4`, *Tribolium castaneum* `GCF_031307605.1`).
  - *Plants:* Young `EDTA`-annotated `LTR/Copia` & `LTR/Gypsy` (`ltr_identity >= 0.985`, exact `5 bp` TSD) in holocentric *Rhynchospora pubera* (`GCA_028095005.1`), stratified into `Tyba`-proximal (`<2 kb` from holocentromere array, excluding overlap with `Tyba` itself!) vs. euchromatic non-`Tyba` bins, contrasted against monocentric Poales (*Zea mays* B73, *Oryza sativa*).
- **TSD excision, anchor, & orientation:** Exact Shared Protocol; non-nested `±250 bp` flank guard; 5′→3′ strand orientation for LTR/LINEs.

### 3. Specific `Corduroy` Modules Used & Extensions Needed
- **`cluster_domains` (`fit_heteroscedastic_gmm`):** Partition each genome into `500 kb` GC-residualized bins (or whole-chromosome units for small microchromosomes `<5 Mb`) and run Extreme-Deconvolution ECM GMM (`K=1` bootstrap LRT + split-half validation) to test **unsupervised** whether microchromosomes vs. macrochromosomes (or monocentric pericentromeres vs. arms, vs. holocentric chromosomes) emerge as statistically separable rotational/translational chromatin compartments!
- **`run_structural_decomposition` & `compare_decomposition_pair`:** Directly contrast the *same* TE superfamily between macro- and micro-chromosomes (Arm A) and between chromosome-center vs. chromosome-end / holocentric vs. monocentric macroblocks (Arm B), quantifying the fraction of variance in `A1` and `Q1–Q3` explained by chromosomal compartment.
- **`compare_paired_a1` & `compare_translational_pair`:** Formal paired test of rotational amplitude, phase `φ`, narrowband specificity `R_nb`, and dyad-vs-linker distance (`Q2`) between compartments.
- **Cross-Genome Pooling:** Aggregate avian microchromosome young ERVs/CR1s across 15–30 VGP birds with per-species, per-chromosome-class local `k-twins`.
- **Small tool extension needed:** Ensure `cluster_domains` supports **variable-size chromosome-respecting bins** (since avian/squamate microchromosomes are often `1–10 Mb` — smaller than a standard macroblock — so each microchromosome should be cleanly binned without cross-chromosome concatenation, and residualized jointly on `GC%` + `gene density` + `recombination/CpG-O/E proxy`).

### 4. Verified Public Data Sources & Estimated $N$
- **Squamates & VGP Birds (UCSC GenArk `hgdownload.soe.ucsc.edu/hubs/` `.repeatMasker.out.gz` / `rmsk.bb`):**
  - *Anolis carolinensis* (`GCF_035594765.1`, `rAnoCar3.1.pri`), *Podarcis muralis* (`GCF_004329235.1`, `PodMur_1.0`). Est. young TSD-verified $N$: `10,000–35,000` (macro) and `3,000–10,000` (micro) per species `[estimate]`.
  - VGP Birds: *Gallus gallus* (`GCF_016699485.2`, `bGalGal1.mat.broiler.GRCg7b`), *Taeniopygia guttata* (`GCF_003957565.2`), plus 15–30 additional VGP chromosome-level avian assemblies on GenArk (`genomeark.org` / `hgdownload.soe.ucsc.edu/hubs/`). Est. pooled avian microchromosome young TSD-verified $N$: `8,000–25,000` `[estimate]`.
- **Holocentric vs. Monocentric Clades:**
  - *Lepidoptera:* *Bombyx mori* (`GCF_030269925.1`), *Danaus plexippus* (`GCF_009731565.1`), plus DToL Lepidoptera chromosome-level assemblies from Wright et al. (2024 *Nature Ecology & Evolution*, 210 genomes) & Baril et al. (2024 *MBE* Earl Grey / Zenodo `10.5281/zenodo.5675911`). Est. $N$: `10,000–30,000` per genome `[estimate]`.
  - *Monocentric insects:* *Drosophila melanogaster* (`GCF_000001215.4`), *Tribolium castaneum* (`GCF_031307605.1`).
  - *Holocentric sedge:* *Rhynchospora pubera* (`GCA_028095005.1`, Hofstatter et al. 2022 *Cell*). Est. young non-nested LTR $N$: `8,000–25,000` `[estimate]`.

### 5. Ruthless Confounder & Failure-Mode Checklist
1. **Extreme GC% & CpG-island contrast (Macro ~40% GC vs. Micro ~50–55%+ GC):** Higher GC% changes baseline `WW–SS` variance and `WW` vs `SS` dinucleotide frequencies, which could mimic a nucleosome-amplitude difference if not rigorously controlled! **Mitigation:** Local `k-twins` drawn from the *same microchromosome* (`200–500 bp`) already cancel local GC%; additionally verify on **GC-matched macro- vs. micro-chromosome subsets** (`45–50%` GC overlap bins) AND check `SS`-dominant channels (`GC`/`CG`/`CC`/`GG` in the 16-dinucleotide basis) alongside `WW–SS`!
2. **Gene-density & purifying-selection bias on microchromosomes:** Microchromosomes are hyper-gene-dense, so surviving TEs are strongly biased toward introns and short intergenic spacers with higher recombination/purifying selection. **Mitigation:** Stratify strictly into **intronic-only** vs. **intergenic-only** TE scars matched for distance-to-nearest-exon across macro and micro chromosomes!
3. **Avian microchromosome sample-size starvation:** Single bird species have few young microchromosome TEs. **Mitigation:** Anchor Arm A on TE-active squamates (*Anolis*/*Podarcis*) and use Cross-Genome Pooling across 15–30 VGP birds rather than relying on *Gallus* alone.
4. **`Tyba` satellite contamination in *Rhynchospora*:** `Tyba` satellite arrays carry strong intrinsic repeat periodicity (`~172 bp` monomer / nucleosome-positioning sequence). **Mitigation:** Mask all `Tyba` satellites and tandem repeats strictly (`>= 300 bp` buffer from any `Tyba` monomer) before extracting reconstructed TE flanks or `k-twins`.
5. **RepeatMasker boundary jitter & TSD verification:** Enforce exact TSD recovery (`TSD_L == TSD_R`) in GenArk RepeatMasker `.out` files; reject unverified edges.

### 6. Concrete 1-Day Smoke Test (Explicit Pass/Kill Criterion)
- **Target:** *Anolis carolinensis* (`GCF_035594765.1`, GenArk RepeatMasker `.out.gz`) — single vertebrate genome with well-defined macro- (`chr1–6`) and micro-chromosomes (`chr7+`) and abundant active TEs.
- **Execution (<5 hours on 12 local CPU threads):**
  1. Extract young (`%div <= 3.0%`), full-length, TSD-verified, non-nested `LINE` and `LTR` insertions; split into macrochromosomes vs. microchromosomes and check GC-matched (`44–50%` GC) intergenic/intronic strata.
  2. Run `compare_paired_a1` (macro vs. micro within the *same* TE superfamily), `run_translational_scan` (`Q1–Q3`), and `cluster_domains` (`500 kb` GC-residualized bins).
- **Pass Criterion:**
  - Microchromosomes retain `N >= 2,000` clean non-nested TSD-verified young insertions (with `>= 90%` local `k-twin` pairing);
  - Both macro- and micro-chromosomes pass `10.0–10.6 bp` narrowband calibration (`R_nb >= 1.35`, $p < 0.01$ in at least one superfamily), **AND** either (a) `compare_paired_a1` / `compare_translational_pair` detects a reproducible macro-vs-micro shift (`p < 0.01`) that **survives GC-matched & exon-distance-matched stratification**, OR (b) `cluster_domains` rejects `K=1` (`bootstrap LRT p < 0.01`, split-half validated) with bins correlating with chromosomal compartment.
- **Kill Criterion:** If microchromosomes yield `< 500` clean non-nested TSD-verified young insertions in *Anolis*, OR if any macro-vs-micro difference completely vanishes once matched for `GC%` and intronic/intergenic class (indicating pure compositional/genomic-context confounding rather than chromatin geometry), **KILL** Arm A and focus exclusively on Arm B (holocentric vs. monocentric *Rhynchospora* & Lepidoptera).

---

## Proposal 4 (Rank #4 — High-Risk / High-Reward Deep-Time Origin): Archaeal Hypernucleosome IS/MITE Scars via Cross-Genome Pooling

### 1. Biological Question & Why Map-Free + Cross-Genome Pooling Enables It
Histone-bearing Archaea (Euryarchaeota / Methanobacteriota / Halobacteriota / Thermococcales, plus Asgardarchaeota) wrap DNA into continuous superhelical **hypernucleosome** polymers protecting DNA in `30 bp` dimer multiples (`60, 90, 120–300+ bp`; Maruyama et al. 2013 *PNAS*; Mattiroli et al. 2017 *Science*), guided by an ancient **`~10.0–10.4 bp` A/T dinucleotide bending code** (Nalabothula et al. 2013; Ammar et al. 2012 *Genome Res.*). In contrast, **Crenarchaeota / Thermoproteota** (e.g., *Saccharolobus solfataricus*) **lack histones** (packaging DNA with Alba/Sul7d/Cren7), and **Bacteria** use NAPs (`HU`/`IHF`/`H-NS`) with `~11.0–11.3 bp` negative-supercoiling sequence periodicity (Herzel et al.).

**The biological question:** Did mobile-element transposases evolve sensitivity to histone-wrapped DNA geometry (`~10.0–10.4 bp` rotational groove phasing or hypernucleosome-core exclusion) **before eukaryogenesis** inside archaeal hypernucleosomes — and does that signature vanish in histone-free Crenarchaeota and shift/vanish in Bacteria?

**Why Cross-Genome Pooling is essential:** Individual archaeal genomes are tiny (`1.5–5 Mb`) and carry only `5–130` intact IS/MITE insertions — far below single-genome statistical power. **Cross-Genome Pooling** across **GTDB Release 220 (12,477 archaeal genomes / 5,869 species clusters)** aggregates **`15,000–40,000+` independent IS/MITE scars** per chromatin clade while **each genome's own local `k-twins` cancels genome-specific GC% and dinucleotide bias**, testing an evolutionary question that MNase-seq (performed in only ~3–4 cultured archaeal strains) could never scale to across uncultured Asgard/Euryarchaeota clades.

### 2. Exact Genomic Event Definition, TSD Excision Rule, Anchor & Strand Orientation
- **Events:** Complete, autonomous **IS elements** (`ISEScan`; Xie & Tang 2017 *Bioinformatics*, paired with `ISfinder` family classification) and non-autonomous **MITEs** across dereplicated GTDB r220 species representatives (one highest-quality complete/near-complete genome per species cluster to prevent clonal/strain duplication!).
- **Strict TSD & boundary verification:** Because `ISEScan` calls transposase HMMs + TIR edges, require **exact flanking TSD recovery** (`TSD_L == TSD_R`, `d ∈ [2, 12] bp` matching the known IS family signature, e.g., `IS4`, `IS5`, `IS630`, `IS256`, `IS110`) within `±3 bp` of TIR edges. Exclude tandem/composite IS clusters (`±250 bp` flanks must be free of other IS/MITEs and CRISPR arrays).
- **TSD excision, anchor, & orientation:** Exact Shared Protocol; orient autonomous IS windows 5′→3′ by transposase ORF strand (`strands_by_c`).
- **Four-way evolutionary contrast:**
  1. **Histone-bearing Euryarchaeota** (stratified into *Thermococcales*/*Methanobacteriales*/*Methanosarcinales* [moderate GC, canonical hypernucleosomes] vs. *Halobacteria* [high GC, atypical HpyA/HstA]);
  2. **Histone-bearing Asgardarchaeota** (closest prokaryotic relatives of eukaryotes; requires strict assembly-contiguity filter `N50 >= 50 kb`);
  3. **Negative Control 1 — Histone-free Crenarchaeota/Thermoproteota** (*Sulfolobales*/*Saccharolobus*, Alba/Cren7/Sul7d chromatin);
  4. **Negative Control 2 — Bacteria** (phylogenetically matched GC distribution, NAP-packaged, `~11 bp` supercoiling).

### 3. Specific `Corduroy` Modules Used & Extensions Needed
- **Cross-Genome Pooling + `run_mapfree_scan` & `compare_paired_a1`:** Pool per-genome local-`k-twin`-subtracted `WW–SS` and 16-dinucleotide profiles across dereplicated species clusters (`groups_by_c = archaeal_clade` and `IS_family`), using **clade/genome-block bootstrap** so phylogenetic relatedness never inflates significance!
- **`cluster_donors`:** Test whether archaeal IS families (`groups_by_c = IS_family`) partition into distinct chromatin-targeting modes (e.g., hypernucleosome-core vs. chromatin-free promoter regions).
- **`run_dyad_overlay` (Calibration):** Ground-truth directly against published archaeal MNase-seq in *Thermococcus kodakarensis* KOD1 (`GCF_000009965.1`; Maruyama et al. 2013) and *Haloferax volcanii* DS2 (`GCF_000025685.1`; Ammar et al. 2012).
- **Small tool extensions needed (CRITICAL for prokaryotes):**
  1. **Multi-window length option (`L = 61, 91, 147 bp`):** Archaeal hypernucleosome minimal tetramers wrap `~60 bp` and step in `30 bp` increments; scanning `L = 61` and `91 bp` alongside `147 bp` avoids diluting short hypernucleosome signals across adjacent linker/coding regions.
  2. **Coding-frame / intergenic-matched `k-twins`:** Because prokaryotes are `85–90%` coding, intergenic IS scars must be matched strictly to **intergenic** local `k-twins` (and intragenic IS scars matched in **identical codon reading-frame phase**), preventing strong `3.0 bp` coding periodicity from leaking into `k-twin` residuals.
  3. **Extended upper period band (`10.8–11.6 bp`):** Add a bacterial negative-supercoiling comparison band alongside the canonical `10.0–10.6 bp` histone band.

### 4. Verified Public Data Sources & Estimated $N$
- **GTDB Release 220 (`https://gtdb.ecogenomic.org/downloads`):** Verified **12,477 archaeal genomes** organized into **5,869 species clusters** (plus matched bacterial species clusters).
- **Flagship Reference & Calibration Strains (NCBI RefSeq):**
  - *Thermococcus kodakarensis* KOD1 (`GCF_000009965.1`, histone-bearing, MNase-seq mapped);
  - *Haloferax volcanii* DS2 (`GCF_000025685.1`, histone-bearing halophile, MNase-seq mapped);
  - *Methanosarcina acetivorans* C2A (`GCF_000007345.1`, histone-bearing, active IS + MITEs);
  - *Saccharolobus solfataricus* P2 (`GCF_000007005.1`, histone-free Crenarchaeota negative control, verified **~350 mobile element copies / ~130 full-length IS + MITEs** >10% of genome).
- **Tools:** `ISEScan` (Xie & Tang 2017 *Bioinformatics*) + `ISfinder`.
- **Estimated Pooled $N$ (after species dereplication + exact TSD verification):** `10,000–35,000` in histone-bearing Euryarchaeota; `5,000–15,000` in histone-free Thermoproteota/Crenarchaeota; `1,000–4,000` in complete/high-contiguity Asgardarchaeota `[estimates; exact post-TSD survival per GTDB phylum unverified until smoke test]`.

### 5. Ruthless Confounder & Failure-Mode Checklist
1. **Extreme coding density (`85–90%` coding) & intergenic promoter bias:** IS insertions surviving selection pile up in short AT-rich intergenic promoters/chromatin-free regions (CFRs) — which are simultaneously depleted of hypernucleosomes *and* starved of local intergenic `k-twins` within `500 bp`. **Mitigation:** Separate intergenic vs. pseudogene/intragenic insertions; widen prokaryotic `k-twin` search radius to `5 kb` while enforcing exact intergenic/coding-frame matching; test `Q2` exclusion from hypernucleosomes (a linker/CFR preference is still a real signal!).
2. **High-GC halophile signal washout:** *Halobacteria* (the most IS-rich Euryarchaeota!) have `60–68%` GC genomes where classical `WW–SS` A/T `10 bp` amplitude is weak (Ammar et al. 2012). **Mitigation:** Stratify *Halobacteria* separately from moderate-GC *Methanobacteriota*/*Thermococcales*/*Methanosarcinales*, and evaluate all 16 dinucleotide channels (especially `SS`/purine-pyrimidine steps).
3. **Strong IS target-site motifs (`TA` for `IS630`, `TTAA`, palindromic stem-loops for `IS200/IS605`):** Can dominate local `WW–SS` structure. **Mitigation:** Exclude `IS200/IS605` (no TSD, ssDNA hairpin target); mask `±(ceil(d/2)+4) bp`; verify `k-twin` match rate per IS family.
4. **Megaplasmid vs. chromosome chromatin differences:** Halophilic/methanogenic IS elements concentrate heavily on megaplasmids, which may have lower histone occupancy than main chromosomes. **Mitigation:** Restrict primary arm strictly to **main chromosomes** (`contig >= 500 kb`), holding plasmids as an explicit contrast arm!
5. **Prokaryotic `3 bp` coding periodicity harmonics:** Can alias into sidebands if reading-frame phase isn't matched. **Mitigation:** Inspect full `63`-period spectrum for `3.0`/`6.0`/`9.0 bp` spikes; enforce frame-matched twins.

### 6. Concrete 1-Day Smoke Test (Explicit Pass/Kill Criterion)
- **Target:** `200` complete NCBI RefSeq chromosomes spanning moderate-GC histone-bearing Euryarchaeota (`100` species clusters, e.g., *Methanosarcinales*/*Methanobacteriales*/*Thermococcales*) vs. `100` histone-free Crenarchaeota/Thermoproteota species clusters (including *S. solfataricus* `GCF_000007005.1`).
- **Execution (<6 hours on 12 local CPU threads):**
  1. Run `ISEScan` + strict programmatic TSD verifier (`TSD_L == TSD_R`) on the 200 main chromosomes.
  2. Run background non-IS `63`-frequency spectrum audit (`L = 61, 91, 147 bp`) to confirm the canonical `~10.0–10.4 bp` histone periodicity is present in moderate-GC Euryarchaeota and absent/shifted in Crenarchaeota.
  3. Run Cross-Genome Pooled `run_mapfree_scan` & `compare_paired_a1` (intergenic-matched & frame-matched `k-twins`).
- **Pass Criterion:**
  - `>= 2,000` TSD-verified chromosomal IS insertions survive in each arm with `>= 85%` feature-matched `k-twin` pairing;
  - Histone-bearing Euryarchaeota show a statistically significant `10.0–10.5 bp` rotational signal (`A1` clade-bootstrap $p < 0.01$, `R_nb >= 1.35`, surviving `±8 bp` mask) **that is significantly stronger than histone-free Crenarchaeota (`compare_paired_a1` $p < 0.01$)** and free of `3.0`/`9.0 bp` coding-harmonic leakage.
- **Kill Criterion:** If moderate-GC histone-bearing Euryarchaeota yield `< 1,000` TSD-verified main-chromosome IS insertions across 100 species, OR if `A1` is indistinguishable between histone-bearing Euryarchaeota and histone-free Crenarchaeota (`p > 0.10`, `R_nb < 1.15` across `L = 61, 91, 147 bp`), **KILL** the archaeal TE arm.

---

## Proposal 5 (Rank #5 — Targeted Mechanistic Contrast): Linker Histone H1 Loss & Fungal Two-Speed Chromatin Compartments

### 1. Biological Question & Why Map-Free Enables It
Two compact, high-mechanistic-clarity contrasts in Fungi and Protists test specific chromatin proteins and host-defense regimes:
- **Sub-arm 5A — Linker Histone H1 Loss (`Q3` Array Envelope & Linker Targeting):** Canonical linker histone H1 binds the nucleosome entry/exit dyad, stabilizing linker DNA and regulating nucleosome repeat length (NRL). Several eukaryotes naturally lack canonical H1 — famously fission yeast *Schizosaccharomyces pombe* (where the chromovirus `Tf1` targets Pol II promoters) and certain protists/fungi. Comparing TE translational array envelopes (`Q3`) and dyad-vs-linker distances (`Q2`) across **H1-lacking vs. H1-bearing sister fungal lineages** (pooled across MycoCosm/NCBI fungal assemblies) tests whether H1 loss measurably broadens linker accessibility or relaxes nucleosome-array phasing at integration sites.
- **Sub-arm 5B — Chromodomain-Tethered `LTR/Gypsy` vs. Non-Chromodomain `LTR/Copia` in Fungal "Two-Speed" Genomes (with Explicit RIP-Leakage Audit):** Chromoviruses carry integrase chromodomains that recognize `H3K9me3` heterochromatin. In RIP-free fungi (Basidiomycota, Saccharomycotina, Taphrinomycotina), comparing chromodomain `LTR/Gypsy` vs. `LTR/Copia` tests whether heterochromatic H3K9me3 tethering preserves or alters rotational phase `φ` relative to euchromatic integration — while **RIP-active Ascomycetes** (*Neurospora*, Dothideomycetes like *Leptosphaeria maculans*, where RIP hypermutation `CpA→TpA` leaks `1–4 kb` into single-copy TE flanks!) serve as a crucial **cautionary control** demonstrating how host post-insertion mutators corrupt pre-insertion host `147 bp` windows!

**Why map-free enables it:** Only a handful of model fungi (*S. cerevisiae*, *S. pombe*, *N. crassa*) have MNase-seq, whereas thousands of fungal reference genomes (`MycoCosm` + `MycoMobilome`) span multiple independent losses of H1, diverse chromodomain lineages, and both RIP-active and RIP-free sister clades.

### 2. Exact Genomic Event Definition, TSD Excision Rule, Anchor & Strand Orientation
- **Events:** Structurally intact, young (`ltr_identity >= 0.99`, exact `5 bp` TSD), non-nested `LTR/Gypsy` (annotated for integrase chromodomain presence/absence via `TEsorter`/HMM) and `LTR/Copia` insertions pooled across **20–50 RIP-free fungal reference genomes** (H1-present vs. H1-absent clades) plus a matched **RIP-active Ascomycete control panel** (`RIP index` computed directly on flanking `±500 bp` windows!).
- **TSD excision, anchor, & orientation:** Exact Shared Protocol; 5′→3′ LTR orientation (`strands_by_c`).

### 3. Specific `Corduroy` Modules Used & Extensions Needed
- **`compare_translational_pair` (`Q1–Q3`) & Cross-Genome Pooling:** Compare `Q2` (dyad distance) and `Q3` (array envelope / NRL spacing) between H1-lacking and H1-bearing fungal lineages.
- **`compare_paired_a1` & `cluster_donors`:** Contrast chromodomain-positive `Gypsy` vs. chromodomain-negative `Gypsy` and `Copia` within RIP-free fungi.
- **`run_structural_decomposition`:** Partition "two-speed" plant-pathogenic fungal genomes into AT-rich TE-dense accessory compartments vs. GC-equilibrated core chromosomes.
- **Small tool extension needed:** Add a flanking-window **RIP-leakage diagnostic** (`TpA/ApT` and `(CpA+TpG)/(ApC+GpT)` ratio inside reconstructed `±250 bp` flanks vs. matched `k-twins`) as an automatic QC exclusion flag for fungal arms.

### 4. Verified Public Data Sources & Estimated $N$
- **`MycoMobilome` (Zenodo, non-redundant fungal TE library)** + NCBI/JGI **MycoCosm** reference assemblies (`S. pombe`, Basidiomycota, Dothideomycetes, Sordariomycetes) `[exact fungal species list & MycoMobilome Zenodo record ID to verify at CP0]`.
- **Estimated $N$:** Single compact yeast genomes have too few endogenous young LTRs (`N = 10–100` in *S. pombe*/*S. cerevisiae*), so **Cross-Genome Pooling** across `30–60` TE-rich fungal genomes (e.g., Basidiomycota / rusts / ectomycorrhizal fungi / Dothideomycetes) is mandatory to reach `N = 5,000–20,000` `[estimate]`.

### 5. Ruthless Confounder & Failure-Mode Checklist
1. **RIP leakage (`C→T` hypermutation bleeding `1–4 kb` into single-copy flanks):** Directly rewrites `WW–SS` dinucleotides around TEs *after* insertion, creating massive false `A1`/`Q1–Q3` differences relative to un-RIPped `k-twins`! **Mitigation:** Exclude all RIP-active lineages from primary chromatin claims (keep strictly as a negative/artifact demonstration); verify flanking `TpA/ApT` equals local `k-twins`.
2. **Tiny single-genome $N$ in H1-lacking yeasts:** *S. pombe* has too few endogenous `Tf1`/`Tf2` copies for standalone reference-only power (unlike published experimental `Tf1` insertion libraries). **Mitigation:** Must pool across multiple independently H1-lacking fungal/protist reference genomes, or fold `Tf1` experimental insertion datasets strictly as a separate calibration arm.
3. **High gene density in compact fungi:** Same promoter/coding-frame `k-twin` hazard as Proposal 4; enforce intergenic-matched `k-twins`.

### 6. Concrete 1-Day Smoke Test (Explicit Pass/Kill Criterion)
- **Target:** `10` RIP-free Basidiomycete genomes (rich in both chromodomain `LTR/Gypsy` and `LTR/Copia`) vs. `5` RIP-active Ascomycete controls, annotated with `LTR_retriever` (`ltr_identity >= 0.99`, exact `5 bp` TSD).
- **Pass Criterion:** Pooled RIP-free genomes yield `N >= 3,000` non-nested young LTRs with zero flanking RIP-index excess over local `k-twins` (`|Δ(TpA/ApT)| < 0.05`), AND chromodomain `Gypsy` vs. `Copia` shows a reproducible `A1` or `Q2` contrast (`p < 0.01`, `R_nb >= 1.35`).
- **Kill Criterion:** If RIP-free fungal reference genomes lack sufficient non-nested young intact LTRs (`N < 1,500` across 10 genomes) OR flanking composition drift cannot be cleanly separated from `k-twins`, **KILL** Proposal 5 (retaining only the RIP-leakage QC warning for fungal rows in Proposal 1).

---

## Rejected & Deprioritized Ideas (and Why They Lost)

1. **Old, degraded, or fragmented RepeatMasker TEs (`%div > 5%`, truncated edges):**
   - *Why rejected:* Post-insertion small indels (`±1–5 bp`) randomize the `10.3 bp` rotational phase (`φ`) completely, while CpG/CHG deamination inside silenced TE neighborhoods systematically biases `WW–SS` amplitude relative to unmethylated `k-twins`. Reference-only TE scars are only trustworthy in the **young, TSD-verified** tail.
2. **Rolling-circle `Helitrons` (`DHH` superfamily) & TSD-less elements (`IS200/IS605`):**
   - *Why rejected:* `Helitrons` insert between `5′-A` and `T-3′` **without generating a TSD**, and automated structural callers (`HelitronScanner`, `EDTA` Helitron module) suffer high false-positive rates and `±5–50 bp` boundary error — completely fatal to `10.3 bp` rotational phasing (even `±2 bp` coordinate jitter collapses `A1` amplitude by `~50%`).
3. **Standalone single-species avian macro- vs. micro-chromosome analysis (*Gallus gallus* alone):**
   - *Why rejected:* Verified avian genomics shows compact bird genomes (~7–10% TEs) are dominated by *ancient, degraded* CR1 LINEs with very scarce young intact insertions on microchromosomes (`N` too small for single-species power). Upgraded instead to **TE-active squamates (*Anolis*/*Podarcis*) + Cross-Genome Pooled VGP birds** in Proposal 3.
4. **Ultra-rigid palindromic TSD transposons (`piggyBac` `TTAA`, `TcMar` `TA`, `PIF-Harbinger` `TAA`) as *primary* rotational-phasing anchors without twin-survival gates:**
   - *Why deprioritized:* Strict `AT`-only target motifs create strong central `WW` spikes that can bleed past a `±5 bp` mask or starve exact `7-mer` `k-twins` inside GC-rich domains. Retained only as **secondary arms** in Proposal 1 subject to `>= 90%` local `k-twin` match rate and `±9–12 bp` mask-width ablation.
5. **Scanning *inside* TE bodies (e.g., *Alu*, L1, LTR internal `10 bp` periodicities):**
   - *Why rejected:* Well-established in prior literature (Tanaka et al., Cui & Zhurkin, Bettecken & Trifonov), and measures internal TE sequence evolution/homogenization rather than *in vivo* host chromatin geometry at the moment of integration.
6. **Whole-genome TE density overlaps with ChIP-seq/ATAC-seq without TSD excision:**
   - *Why rejected:* Low-resolution, already heavily published, and wastes `Corduroy`'s unique single-base rotational (`A1`, `φ`, helical pitch) and dyad-centered translational (`Q1–Q4`) capabilities.

---

## Recommended Execution Order
1. **Immediate Day-1 Smoke Test (Proposal 1 on *Zea mays* B73 v5):** Highest probability of immediate, massive-$N$, zero-pipeline-friction success (`EDTA` `tsd=` + `ltr_identity=` already pre-computed on MaizeGDB, plus published MNase-seq for `run_dyad_overlay` sanity check). Proves the entire reference-only TSD-excision → `Corduroy` (`A1`, `Q1–Q4`, `cluster_donors`) workflow in <4 hours.
2. **Immediate Day-2 Natural-Experiment Test (Proposal 2 on *Polarella glacialis* vs. *Chromera velia*/*Perkinsus marinus*):** If Proposal 1's TSD-excision workflow works cleanly, testing the dinoflagellate DVNP loss-of-nucleosome transition provides an extraordinary *PLOS Biology*/*MBE*-caliber companion or standalone paper AND doubles as the ultimate eukaryotic negative control for `Corduroy`.
3. **Scale-Out (Proposal 3 → Proposal 4):** Expand to squamate/VGP macro-vs-micro and DToL Lepidoptera/*Rhynchospora* holocentric `cluster_domains` compartments (Proposal 3), and test the high-upside GTDB archaeal Cross-Genome Pooling smoke test (Proposal 4) once prokaryotic coding-frame `k-twins` are wired.
