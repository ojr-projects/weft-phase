# Feature 3 Empirical Raw Dossier — Architectural Insulator & Chromatin-Barrier Motifs

> **Role & Scope:** Verified empirical raw materials compiled by `raw-insulator` for `Astra` (external experimental-design architect). This dossier provides source-verified evolutionary phylogenies, motif PWM information-content callability audits, realistic post-filter locus/turnover yields, and the exact 2008–2026 scoop wall. **No final experiments are designed or selected here.**
> **Governance & Boundary Constraints:**
> - **Active tracks untouched:** Does not overlap `Exp T-TSS` (mapped TSS `+1/-1` positioning; `docs/pos_lab/BLUEPRINT_TIER1_T_TSS.md`), `Exp A` (Maize *Mu*), `Exp B` (*Paramecium* `ISWI1`/`ICOP`), `Cal C2` (introners), or `Exp D–F` (`docs/tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md`). Any insulator motif heavily concentrated within `±500–1,000 bp` of annotated TSSs collapses into `Exp T-TSS` and is flagged explicitly below.
> - **Tier-X Permanent Closure Boundary (`docs/TOL_AWS_75_25_MASTER_PLAN.md` §3.4):** The single-species ***Schizosaccharomyces pombe* NFR/`Sap1` wave** (`Gangadharan et al. 2010`, *PNAS*, DOI `10.1073/pnas.1010641107`; `Guo et al. 2013`, *Genetics*, DOI `10.1534/genetics.113.155820`; `Chatterjee et al. 2014`, *NAR*, DOI `10.1093/nar/gku541`; `Hickey et al. 2015`, *Genetics*, DOI `10.1534/genetics.115.181602`) is **permanently closed as a standalone headline** and must not be re-pitched.
> - **Power & Split Floor:** Any candidate track must respect the track-level `N_eff,dev >= 5,000` independent-unit floor under `75% DEV / 25% VAULT_FINAL` (`docs/TOL_AWS_75_25_MASTER_PLAN.md` §2; `AGENTS.md` Rule 7). Any yield not directly enumerated in a published table is explicitly tagged `[unverified estimate]`.
> - **Citation Verification Notes:** Three bibliographic corrections discovered during primary-source verification are flagged inline: (1) `Heger, Marin & Schierenberg 2009` was published in ***BMC Molecular Biology*** (`10:84`), not *Mol. Biol. Evol.*; (2) `Ni et al. 2012` was published in ***PLoS Biology*** (`e1001420`), not *PLoS Genetics*; (3) `Clarkson et al. 2019` (*NAR* `47:11181`) has PMCID **`PMC6868436`** (`PMC6868369` is an unrelated 2019 *NAR* paper).

---

## 1. `CTCF` Evolutionary Lifecycle, Turnover, Cohesin Asymmetry & Nematode Secondary Loss

### 1.1 Deep Metazoan Origin & Non-Bilaterian Presence/Absence

**Verdict:** Canonical `CTCF` (11-zinc-finger `CCCTC`-binding factor) is **strictly Bilateria-specific**. No sponge (Porifera), ctenophore (Ctenophora), placozoan (Placozoa), or cnidarian (Cnidaria) possesses a true `CTCF` ortholog or genome-wide `CTCF` motif enrichment—yet high-resolution Micro-C/Hi-C (2021–2025) proves that non-bilaterians *do* form promoter–enhancer chromatin loops and topological structures entirely without `CTCF`.

| Clade / Taxon | Representative Species | Canonical `CTCF` | 3D Chromatin Architecture (Hi-C / Micro-C) | Verified Primary Source(s) |
|---|---|---|---|---|
| **Porifera** (Sponges) | *Amphimedon queenslandica*, *Ephydatia* | **Absent** | Chromatin loops & compartmental folding without CTCF/loop-extrusion TAD corners | Heger et al. 2012 (*PNAS*, DOI `10.1073/pnas.1111941109`, PMID `23045651`, `PMC3491479`); Kim et al. 2025 (*Nature* `642:1097–1105`, DOI `10.1038/s41586-025-08960-w`) |
| **Ctenophora** | *Mnemiopsis leidyi* | **Absent** | Fine-scale promoter–enhancer & promoter–promoter chromatin loops (Micro-C) without canonical CTCF | Heger et al. 2012; Kim et al. 2025 (*Nature*, DOI `10.1038/s41586-025-08960-w`) |
| **Placozoa** | *Trichoplax adhaerens* | **Absent** | Ancestral chromatin looping & interaction hubs without CTCF-anchored TADs | Heger et al. 2012; Kim et al. 2025 (*Nature*, DOI `10.1038/s41586-025-08960-w`) |
| **Cnidaria** | *Nematostella vectensis*, *Hydra vulgaris* | **Absent** | Lack canonical sharp vertebrate-style CTCF loop-extrusion TADs; rely on A/B compartments, epigenetic states, fine-scale Micro-C loops, and (*Hydra*) Rabl-like / condensin-II-modulated chromosome folding | Heger et al. 2012; Hoencamp et al. 2021 (*Science*, DOI `10.1126/science.abe2218`); Zimmermann et al. 2023 (*Nat. Commun.*, DOI `10.1038/s41467-023-44080-7`); Cazet et al. 2023 (*Genome Res.*, DOI `10.1101/gr.277040.122`); Kim et al. 2025 (*Nature*, DOI `10.1038/s41586-025-08960-w`) |
| **Bilateria** (Deuterostomia + Protostomia) | Vertebrates, cephalochordates, echinoderms, molluscs, annelids, arthropods, basal nematodes | **Present** (ancestral bilaterian gain; Hox–CTCF kernel) | Convergent CTCF/cohesin loop-extrusion TADs in vertebrates (and deep deuterostome divergent-CTCF TAD borders); **non-loop-extrusion** compartmental/insulator use in *Drosophila*; secondary complete loss in Chromadorean nematodes | Heger et al. 2012 (*PNAS*, `PMC3491479`); Gómez-Marín et al. 2015 (*PNAS*, DOI `10.1073/pnas.1505463112`) |

*Key negative-control implication for map-free scanning:* Because Cnidaria, Placozoa, Ctenophora, and Porifera lack `CTCF` completely, any canonical `19 bp` `CTCF`-PWM matches detected in non-bilaterian genomes serve as a **phylogenetic `CTCF`-absent negative control** (pure sequence-background occurrences that have never experienced `CTCF` binding).

---

### 1.2 Secondary Loss of `CTCF` in Derived Nematodes vs. Retention in Basal Nematodes

- **Foundational Proof of Secondary Loss:** **Heger, Marin & Schierenberg (2009)**, *"Loss of the insulator protein CTCF during nematode evolution"*, ***BMC Molecular Biology*** `10:84` (DOI `10.1186/1471-2199-10-84`, PMID `19712444`, PMCID `PMC2749850`) — *note journal correction from M.B.E.* Cloned a full-length 11-ZF `CTCF` ortholog from *Trichinella spiralis* (gene structure matching *Drosophila* `dCTCF`) and identified `CTCF` orthologs in *Trichuris muris* and *Xiphinema index*, proving `CTCF` was ancestral to Nematoda and **secondarily lost** on the stem leading to derived Chromadorea (coinciding with widespread adoption of trans-spliced polycistronic operons).
- **Exact Presence/Absence Split Across Nematoda:**
  - **Retained — Basal Class Enoplea (Clade I / Dorylaimia & Enoplia):** *Trichinella spiralis*, *Trichuris muris*, *Trichuris trichiura*, *Xiphinema index*, *Romanomermis culicivorax*, *Soboliphyme baturini*.
  - **Completely Lost — Derived Class Chromadorea (Clades III, IV, V / Rhabditida):**
    - Clade V (Rhabditina): *Caenorhabditis elegans* (**absent**), *Pristionchus pacificus* (**absent**), *Diploscapter* spp. (**absent**).
    - Clade IV (Tylenchina / Panagrolaimomorpha): *Strongyloides* spp. (**absent**; chromosome synteny without CTCF: `10.1098/rstb.2022.0446`).
    - Clade III (Spirurina / Ascaridida & Filarioidea): ***Ascaris suum*** (**absent** — explicitly confirmed in Heger et al. 2009/2012) and ***Brugia malayi*** (**absent** — explicitly confirmed in Heger et al. 2009/2012).
- **3D Chromatin Architecture After Nematode `CTCF` Loss (Hi-C / Tracing):**
  - **Bian et al. (2020)**, *PNAS* `117(21):11459–11470` (DOI `10.1073/pnas.2002068117`): *C. elegans* autosomes form H3K9me-driven A/B compartments and peripheral nuclear-lamina anchoring **in the complete absence of CTCF/cohesin loop-anchored TADs**. (Only the hermaphrodite X chromosome forms dosage-compensation-complex `rex`-site TADs via condensin I^DC, unrelated to CTCF.)
  - **Sawh et al. (2020)**, *Molecular Cell* `78(1):96–111.e6` (DOI `10.1016/j.molcel.2020.02.018`): Early *C. elegans* embryos exhibit lamina-dependent chromosome stretching ("barbell" conformation) lacking canonical A/B compartments prior to gastrulation.
  - **Chung et al. (2026)**, *Genome Research* (DOI `10.1101/gr.281318.125`; Darwin Tree of Life / Blaxter & Gunsalus labs): Hi-C chromosome-scale assemblies across parthenogenetic *Diploscapter* ($2n=2$) and broader Chromadorea confirm global chromosome folding proceeds via condensin scaffolds, operons, and lamina tethers without CTCF loop-extrusion borders.

#### Available Enoplea (`CTCF`-Retaining) Genome Assemblies

| Species | Order (Subgroup) | Verified NCBI Assembly / BioProject | Assembly Level | Genome Size / Notes |
|---|---|---|---|---|
| *Trichinella spiralis* | Trichinellida | `GCF_000181795.1` (RefSeq `Trichinella_spiralis-3.7.1`) / `GCA_001447595.1` | **Scaffold** (major linkage-group pseudomolecules also reported in literature) | `~63.5–64 Mb`; `CTCF` cloned & verified (Heger 2009) |
| *Trichuris muris* | Trichinellida | `GCA_000612645.2` (`TMUE3.0` / `T_muris_v2`; `PRJEB126`) | **Scaffold** (organized into chromosomal linkage groups) | `~85 Mb`; `CTCF` verified (Heger 2009) |
| *Trichuris trichiura* | Trichinellida | `GCA_900061125.1` (`TTRE3.0`, `PRJEB535`); chromosome-scale population genomics in **Doyle et al. 2022** (*Nat. Commun.*, DOI `10.1038/s41467-022-31487-x`) | **Scaffold** (public `TTRE3.0`) / **Chromosome-scale** (Doyle 2022) | Human whipworm; closest chromosome-anchored Enoplean resource |
| *Romanomermis culicivorax* | Mermithida | `GCA_001039655.1` (`nRc.2.0`; `PRJEB1358`) | **Scaffold** | Expanded non-mammalian-parasitic Enoplean genome |
| *Soboliphyme baturini* | Dioctophymatida | `GCA_900618415.1` (`S_baturini_Dall_Island_0011_upd`; `PRJEB516`) | **Scaffold** | International Helminth Genomes Consortium |
| *Xiphinema index* | Dorylaimida | T2T 10-chromosome assembly (`XiphiGeno` preprint; public NCBI `GCA` accession pending at verification) | **Chromosome (T2T, 10 pseudomolecules)** | Plant-parasitic Enoplean; `CTCF` ortholog verified (Heger 2009) |

*Limitation note for Enoplea:* No public `CTCF` ChIP-seq or H4S47C chemical dyad map exists for any Enoplean nematode. Moreover, because Enoplean genomes are relatively compact (`~64–85 Mb` in *Trichinella*/*Trichuris*), single-genome stringent `CTCF` motif counts (`p < 1e-6`) are likely only `~1,000–3,000` `[unverified estimate]`, below `N_eff,dev >= 5,000` unless pooled across multiple Enoplean genomes or relaxed carefully.

---

### 1.3 Polarized `CTCF` Motif Birth/Loss Turnover Across Vertebrates & Flies

#### A. Mammals (SINE-Driven Expansion & Point-Mutation Turnover)
- **Schmidt et al. (2012)**, *Cell* `148(1–2):335–348` (DOI `10.1016/j.cell.2011.11.058`, PMID `22244452`, PMCID `PMC3368268`):
  - ChIP-seq across 6 mammals (human, macaque, mouse, rat, dog, opossum).
  - Identified **`~5,000–6,900` deeply conserved** (5–6-way shared) tissue-invariant `CTCF` binding sites alongside tens of thousands of lineage-specific sites per genome.
  - **SINE-driven birth:** Rodent **`B2` SINE** retrotransposon expansions (and distinct repeat waves in dogs, opossums, and primates—e.g. `MIR`/lineage-specific SINE/LINE/LTR subfamilies) seeded **thousands** of species-specific functional `CTCF` sites (mouse carries thousands of `B2`-derived `CTCF` peaks), creating massive, phylogenetically polarizable *de novo* `CTCF` motif births.
  - *Crucial sequence-context caution for `WEFT-Phase`:* Young `B2` SINE insertions carry **identical ancestral repeat-body sequence** immediately flanking the `CTCF` motif (`~180–200 bp` SINE body)! Any `10.3 bp` rotational analysis around SINE-borne `CTCF` motifs would measure the *SINE consensus periodicity* unless the entire TE body is masked or analysis is restricted strictly to **point-mutation `CTCF` births/losses in unique non-repetitive DNA** (or pre-insertion empty orthologous alleles!).
- **Vietri Rudan et al. (2015)**, *Cell Reports* `10(8):1297–1309` (DOI `10.1016/j.celrep.2015.02.004`): Comparative Hi-C across 4 mammals (mouse, dog, macaque, rabbit) shows conserved TAD borders track conserved convergent/divergent `CTCF` sites while divergent `CTCF` binding drives internal domain reorganization.
- **Kentepozidou et al. (2020)**, *Genome Biology* `21:5` (DOI `10.1186/s13059-019-1894-x`):
  - Liver `CTCF` ChIP-seq across **5 closely related *Mus* species** (*M. musculus domesticus* C57BL/6J, *M. m. castaneus*, *M. spretus*, *M. caroli*, *M. pahari*).
  - **`~11,000` 5-way conserved sites** (`~27%` of total C57BL/6J `CTCF` sites), with **`92.3%` maintaining conserved motif orientation**; remaining ~73% partition across 4-, 3-, 2-, and 1-way (species-specific) turnover tiers.
  - TAD boundaries are buffered against individual motif turnover via **clustered `CTCF` binding sites**.
- **Zoonomia `241`-Mammal & `447`-Mammal Whole-Genome Alignments:**
  - **Christmas et al. (2023)**, *Science* `380(6643):eabn3943` (DOI `10.1126/science.abn3943`); **Kuderna et al. (2024)**, *Nature* `625:735–742` (DOI `10.1038/s41586-023-06798-8`, 447-mammal/primate extension).
  - **Andrews et al. (2023)**, *Science* `380(6643):eabn7930` (DOI `10.1126/science.abn7930`): Analyzed `0.92 million` human ENCODE cCREs across `241` eutherian genomes. A two-component Gaussian mixture model on *phyloP* revealed **`14.8%` of human `CTCF` binding sites are evolutionarily constrained** across mammals (and `~20%` of analyzed TFBSs are TE-derived), leaving **`~85.2%`** as lineage-specific/turning-over sites—meaning polarized multi-mammal Cactus WGAs provide **tens of thousands** of non-repeat point-mutation `CTCF` birth and loss events (`[unverified estimate]`: `~15,000–40,000+` distal non-TE polarized birth/loss branches across `241` mammals, easily clearing `N_eff,dev >= 5,000`).

#### B. Non-Mammalian Vertebrates (Teleosts, Amphibians, Reptiles, Birds)
- **Gómez-Marín et al. (2015)**, *PNAS* `112(24):7501–7506` (DOI `10.1073/pnas.1505463112`): Ancestral TAD borders (e.g., *Six* clusters) across **teleost fish (zebrafish) and tetrapods** are demarcated by **diverging `CTCF` pairs** (outward-facing at borders, inward-facing convergent at loop anchors), proving conserved vertebrate `CTCF` motif grammar predating the jawed-vertebrate radiation.
- **Early Vertebrate `CTCF` Conservation:** Lamprey/early vertebrate `CTCF` binding conservation (`Sci. Rep.` 2017, DOI `10.1038/s41598-017-04506-x`).
- **Vertebrate Genomes Project (VGP) Phase I (2026):** **Formenti et al. (2026)**, *bioRxiv* (DOI `10.64898/2026.06.24.732306`) — **`816` species** (high-contiguity chromosome-level assemblies covering `~95%` of extant vertebrate orders across teleost fish, amphibians, reptiles, birds, and mammals). Provides massive map-free clade breadth for vertebrate `CTCF` turnover without mouse/human ascertainment bias.

#### C. *Drosophila* `dCTCF` Turnover & Crucial Non-Loop-Extrusion Mechanistic Contrast
- **Comparative `dCTCF` Binding Turnover — Ni et al. (2012)**, ***PLoS Biology*** `10(11):e1001420` (DOI `10.1371/journal.pbio.1001420`, PMID `23139640` — *note journal correction from PLoS Genet.*):
  - Mapped `dCTCF` binding across **4 *Drosophila* species** (*D. melanogaster*, *D. simulans*, *D. yakuba*, *D. erecta*).
  - Quantitative 3-way turnover breakdown (*mel, sim, yak*):
    - **All peak regions:** `1,149` conserved `(1,1,1)`; `372` `(1,1,0)`; `158` `(1,0,1)`; `26` `(0,1,1)`; `288` *mel*-unique `(1,0,0)`; `137` *sim*-unique `(0,1,0)`; `222` *yak*-unique `(0,0,1)` (total `2,352` assessed sites).
    - **Strict 4-way orthologous binding (FWOB) subset:** `708` `(1,1,1)`; `165` `(1,1,0)`; `51` `(1,0,1)`; `15` `(0,1,1)`; `106` `(1,0,0)`; `86` `(0,1,0)`; `115` `(0,0,1)`.
  - Demonstrated adaptive positive selection driving *de novo* birth of `dCTCF` sites, yet note the small single-species site count (`~2,000–5,500` peaks total in *D. melanogaster*; `<3,000` distal).
- **Drosophilid Comparative Genome Resources:** **Kim et al. (2021)** (*eLife*, DOI `10.7554/eLife.66405`, `101` drosophilid assemblies) and **Kim et al. (2024)** (*PLoS Biology*, DOI `10.1371/journal.pbio.3002697`, expanded single-fly assemblies across Drosophilidae).
- **CRITICAL MECHANISTIC CONTRAST — Fly `dCTCF` Does NOT Mediate Mammalian Convergent Cohesin Loop-Extrusion TAD Corners:**
  - **Rowley et al. (2017)**, *Molecular Cell* `67(5):837–852.e7` (DOI `10.1016/j.molcel.2017.07.022`, PMID `28823559`): *Drosophila* topological domains are primarily **compartmental domains** driven by alternating active/inactive chromatin states rather than convergent CTCF/cohesin loop domains.
  - **Matthews & White (2019)**, *BioEssays* `41(9):e1900048` (DOI `10.1002/bies.201900048`, PMID `31264253`): *Drosophila* lacks canonical convergent CTCF–cohesin loop-extrusion hallmarks; boundaries rely on alternating epigenetic states and multi-ZF complexes (`dCTCF`, `Su(Hw)`, `Pita`, `CP190`).
  - **Chathoth & Zabet (2019)**, *Genome Research* `29(4):613–625` (DOI `10.1101/gr.246710.118`): Domain boundaries in *Drosophila* are enriched for promoter-associated factors (`BEAF-32`, `CP190`, `Chromator`) with distinct architectural mechanics from mammalian CTCF loops.
  - **Kaushal et al. (2021)**, *Nature Communications* `12:1049` (DOI `10.1038/s41467-021-21366-2`, PMID `33583955`): Genetic loss of `dCTCF` in *Drosophila* causes **limited global 3D TAD disruption**, affecting only localized boundaries and target gene regulation.
  - **Cavalheiro et al. (2023)**, *Science Advances* `9(7):eade1085` (DOI `10.1126/sciadv.ade1085`): Architectural proteins including `dCTCF` and `BEAF-32` are largely dispensable for initial embryonic TAD establishment, pointing to transcription/chromatin-state partitioning and locus-specific boundary pairing rather than universal cohesin loop extrusion.

---

### 1.4 `CTCF` Motif Architecture, Cohesin Asymmetry & Map-Free Callability Reality Check

#### A. Four-Module Motif Grammar & N-Terminal Cohesin Arrest Asymmetry
- **Core Motif (`JASPAR MA0139.1` / `MA0139.2`):**
  - `MA0139.1` spans **`19 bp`** with cumulative total information content **`~18–19 bits`** (uniform background; `MA0139.2` trims to the **`15 bp`** invariant core bound by **ZFs 3–7**, present at `~80%` of ChIP-seq peaks).
  - **4-Module Multivalent Architecture** (**Rhee & Pugh 2011**, *Cell* `147:1408–1419`, DOI `10.1016/j.cell.2011.11.013`, PMID `22153082`, `PMC3243364`; **Schmidt et al. 2012**, *Cell*, 33/34-mer compound motif; **Nakahashi et al. 2013**, *Cell Reports* `3(5):1678–1689`, DOI `10.1016/j.celrep.2013.04.024`):
    1. **Module 1 (Upstream `U-motif`):** Recognized by **ZFs 9–11**, separated from the core by a variable spacer absorbed by **ZF8** (typically `~10–11 bp` center-to-core spacing); present at **`~13–15%`** of genome-wide sites, strongly boosting binding affinity, residence time, and ChIP occupancy.
    2. **Modules 2 & 3 (Core `C-motif`):** Central `15–20 bp` anchor recognized by **ZFs 3–7**.
    3. **Module 4 (Downstream `D-motif`):** Auxiliary downstream contact (N-terminal ZFs `1–2`/`3`) modulating occupancy.
- **Directional N-Terminal Cohesin Arrest & Flanking Nucleosome Asymmetry:**
  - **Li et al. (2020)**, *Nature* `578:472–476` (DOI `10.1038/s41586-019-1910-z`): Structural crystal/biochemical proof that a conserved **`YDF` motif in the `CTCF` N-terminus** (which sits on the **3′-downstream side** of the core motif because ZFs bind DNA antiparallel: N-term → 3′ DNA, C-term → 5′ DNA) directly engages the **SA2–SCC1** cohesin interface, arresting cohesin extrusion asymmetrically from the N-terminal direction.
  - **Clarkson et al. (2019)**, *NAR* `47(21):11181–11196` (DOI `10.1093/nar/gkz908`, PMID `31665434`, `PMC6868436`): When `CTCF` motifs are oriented 5′→3′, the flanking nucleosome-depleted region (NDR) in mESCs is **asymmetrically displaced `>40 nt` 5′-upstream** of the motif center (matching a local AT-rich / low-GC dip), while the downstream `+1` nucleosome peak sits at `~+165 bp` (`Chd4`-sensitive).

#### B. Map-Free PWM False-Positive Trap & `mCpG` Mutational Decay Trap
- **Map-Free Occupancy Attrition (`FIMO` in Human `hg38` / Mouse `mm10`):**
  - **`FIMO p < 1e-5`:** Yields **`~250,000–1,000,000+`** putative matches genome-wide (PWM-variant dependent), of which only **`~5–15%`** are occupied by `CTCF` ChIP-seq in any single cell line (massive unbound false-positive dilution!).
  - **`FIMO p < 1e-6`:** Yields **`~40,000–100,000`** stringent matches, raising single-cell-type ChIP occupancy to **`~30–50%+`** (and `>80–90%` when additionally requiring the `U-motif` or open chromatin; `U-motif` alone cuts total sites to `~6,000–15,000` `[unverified estimate]`).
  - **Distal Intergenic Fraction (`>1 kb` from TSS):** **`~70–80%+`** of `CTCF` motif matches and peaks lie distally (`>1 kb` from annotated TSSs, split between intergenic and deep intronic space), cleanly avoiding `Exp T-TSS` overlap!
  - **Consequence for Map-Free Sequence-Only Analysis:** As proven by **Chen & Pugh (2026)** (`PMC13336310`, §3 below), **unbound** human `CTCF` motifs carry *stronger* classical `~10.3 bp` WW/SS dinucleotide rotational phasing than many TF-bound sites! Therefore, mixing `50–90%` unbound `FIMO` hits into a map-free human `CTCF` scan does **not** merely add zero-signal noise—it mixes *cis*-encoded unbound-nucleosome sites with *trans*-displaced occupied sites!
- **The `mCpG` Methylation & `C→T` Hypermutation Trap:**
  - **Wang et al. (2012)**, *Genome Research* `22(9):1680–1688` (DOI `10.1101/gr.136101.111`): **`~41%`** of cell-type-variable `CTCF` occupancy is tightly linked to differential DNA methylation specifically at **CpG positions `2` and `12`** of the core motif.
  - **Hashimoto et al. (2017)**, *Molecular Cell* `66(5):711–720.e3` (DOI `10.1016/j.molcel.2017.05.004`): Structural basis showing 5mC at **position `2`** sterically clashes with **ZF7** (abolishing binding), whereas 5mC at **position `12`** is tolerated by ZF3/4—creating differential methylation sensitivity across motif positions.
  - **Mutational Decay & NER Occlusion:** Methylated CpGs at positions `2`/`12` undergo accelerated germline `C→T` deamination (mutational loss of motifs in methylated/unbound contexts), while **bound** `CTCF`–cohesin complexes physically block Nucleotide Excision Repair (NER), causing elevated somatic/evolutionary substitution hotspots directly inside occupied `CTCF` motifs (**Katainen et al. 2015**, *Nat. Genet.*, DOI `10.1038/ng.3335`; **Kaiser et al. 2016**, *PLoS Genet.*, DOI `10.1371/journal.pgen.1006207`; **Poulos et al. 2016**, *Cell Rep.*, DOI `10.1016/j.celrep.2016.11.055`).

#### C. Realistic Post-Filter Distal `CTCF` Yield Audit vs. `N_eff,dev >= 5,000` Floor

| Taxon / Contrast | Raw Stringent Distal (`>1 kb` TSS) `CTCF` Sites (`FIMO p < 1e-6`) | After RepeatMasker + Unique `k50` + `75% DEV` Split | Clears `N_eff,dev >= 5,000`? | Primary Hazard |
|---|---|---|---|---|
| **Single Mammal** (human/mouse) | `~30,000–70,000` `[unverified estimate]` | `~18,000–40,000` `[unverified estimate]` | **Yes** | `50–70%` unbound dilution in map-free mode; `B2` SINE flanks in mouse |
| **Zoonomia `241`-Mammal Polarized Point-Mutation Births/Losses** (non-TE) | `~15,000–40,000+` independent lineage events `[unverified estimate]` | `~11,000–30,000` `DEV` events `[unverified estimate]` | **Yes** | Requires phylogenetic clade-block covariance & strict TE exclusion |
| **VGP Vertebrate Clades** (single bird/teleost/reptile genome, `0.4–1.5 Gb`) | `~10,000–30,000` `[unverified estimate]` | `~7,000–20,000` `[unverified estimate]` | **Yes** (single genome or pooled) | Unvalidated map-free bound fraction in non-mammals |
| **Single *Drosophila* Genome** (`~140 Mb`) | `~2,000–3,500` distal `[unverified estimate]` (`3,500–5,500` total ChIP peaks) | `~1,200–2,200` `DEV` `[unverified estimate]` | **NO (single species)**; **Yes only if pooled across `100+` drosophilid birth/loss events** | Non-loop-extrusion mechanism (`Rowley 2017`; `Kaushal 2021`) |
| **Single Enoplean Nematode** (*T. spiralis* / *T. muris*, `~64–85 Mb`) | `~800–2,500` `[unverified estimate]` | `~600–1,800` `DEV` `[unverified estimate]` | **NO (single species)** | Compact genome; zero physical chromatin maps; scaffold assemblies |

---

## 2. Non-`CTCF` Chromatin-Barrier Handovers Across Insects, Fungi, Plants & Protists

### Map-Free `0–1 bp` Sequence-Anchor Callability Criteria
To function as a map-free, non-TSS chromatin-barrier anchor without ChIP-seq, a candidate motif must simultaneously clear **four hard filters**:
1. **High Information Content (`IC >= 13–18 bits`):** Necessary to keep genome-wide random background false positives below the biological signal.
2. **Distal Non-Promoter Enrichment (`>500–1,000 bp` from any annotated TSS/ORF start):** Mandatory so the feature does not collapse into `Exp T-TSS` promoter `+1/-1` positioning.
3. **Zero Self-Periodic Microsatellite/Dinucleotide Repeats:** Motifs containing `(GA)_n`, `(GT)_n`, or poly(dA:dT) tracts inject lethal `2.0 bp` Nyquist spectral leakage or composition-edge artefacts.
4. **Sufficient Post-Filter Yield (`N_eff,dev >= 5,000`):** After unique mappability (`umap k50 == 1.0`), repeat masking, TSS exclusion, and `75% DEV` partitioning.

---

### 2.1 Insect Insulator Radiation (Phylogeny & Bit-Score Callability Audit)

**Phylogenetic Emergence Literature:** **Heger, George & Wiehe (2013)**, *Evolution* `67(10):2957–2968` (DOI `10.1111/evo.12155`) and **Pauli et al. (2016)**, *BMC Genomics* `17:861` (DOI `10.1186/s12864-016-3205-1`) demonstrated **stepwise, lineage-specific accumulation** of insect insulator proteins rather than a single ancient toolkit. **Genome-wide binding distributions:** **Nègre et al. (2010)**, *PLoS Genetics* `6(1):e1000814` (DOI `10.1371/journal.pgen.1000814`); **Maksimenko et al. (2015)**, *Genome Research* `25(1):89–99` (DOI `10.1101/gr.174169.114`); **Zolotarev et al. (2016)**, *NAR* `44(15):7228–7241` (DOI `10.1093/nar/gkw388`); **Zolotarev et al. (2017)**, *NAR* `45(21):12285–12300` (DOI `10.1093/nar/gkx840`).

| Factor | Domain / Family | Motif Consensus, Length & JASPAR ID | Est. IC (bits) | Taxonomic Presence (Dip / Lep / Col / Hym) | *D. mel.* ChIP Peaks | Distal (`>1 kb` TSS) Fraction | Repeat / TSS Hazard | Map-Free Distal Usability |
|---|---|---|---|---|---:|---:|---|---|
| **`Su(Hw)`** | 12-ZF C2H2 | `~21 bp` (`TGCATATTT` core; `MA0533.1`) | **`~15–19 bits`** | **All 4** (ancestral Arthropoda; Pauli 2016) | `~2,500–5,000` (`~2,900` core) | **`>70–80%`** (intergenic/intronic; `<10–15%` TSS) | Gypsy TE copies must be RepeatMasked | **STRONGEST non-CTCF insect candidate** (requires multi-species/large-genome pooling to clear `N_dev >= 5,000`) |
| **`dCTCF`** | 11-ZF C2H2 | `~15–19 bp` (orthologous to vertebrate core) | **`~16–19 bits`** | **All 4** (Bilateria) | `~3,500–5,500` | **`~50–60%`** (`~30–40%` TSS) | Non-loop-extrusion mechanics (`Kaushal 2021`) | **Usable** (multi-drosophilid / pan-insect pooling) |
| **`Pita`** | ZAD-C2H2 | Long multi-ZF G/C-rich motif (`~15–18 bp`) | **`~15–18 bits`** | **All 4** (Holometabola) | `~2,000–3,500` | `~35–50%` (`50–65%` TSS) | Moderate TSS bias; low single-genome distal N (`~800–1,500` `[unverified estimate]`) | **Marginal** (heavy promoter attrition) |
| **`ZIPIC`** | ZAD-C2H2 | `~10–12 bp` (`CAGGGCTG` / `gCAGCCCTGg`; `MA2322.1`) | `~13–15 bits` | **Diptera only** (absent Lep/Col/Hym) | `~1,500–3,000` | `~35–50%` (`50–65%` TSS) | Diptera-restricted + promoter bias | **Marginal / Clade-narrow** |
| **`Zw5`** | ZAD-C2H2 | Complex multi-ZF motif (`scs` boundary) | `~14–16 bits` | **Higher Diptera only** (absent Lep/Col/Hym) | `~800–1,500` | `~50–60%` | Very low peak count (`<1,000` distal); Diptera-only | **FAIL (sub-floor single-species N)** |
| **`Opbp`** | ZAD-C2H2 | `21 bp` conserved motif (Zolotarev 2017) | `~18–22 bits` | **Diptera** (narrow) | **`~45` peaks** (Zolotarev 2017) | **`<15–20%`** (`>75–85%` RPG bidirectional TSS) | **Catastrophically low N (`~45` loci genome-wide!) + promoter-locked** | **HARD FAIL** |
| **`M1BP`** | ZAD-C2H2 | Motif 1 (`YGGTCACACTR` / `DTAWCGDW`, `~10–12 bp`) | `~13–15 bits` | **All 4** (Holometabola) | `~3,000–5,000` | **`<10%`** (`>80–85%` housekeeping core TSS) | **Collapses directly into `Exp T-TSS`** | **HARD FAIL (TSS duplicate)** |
| **`BEAF-32`** | BED-ZF | Clustered dual `CGATA` (`15 bp` `MA0529.3`, low single-site IC) | **`~8–11 bits`** (single `CGATA` = `~10 bits` max) | **Diptera** (patchy/absent in Lep/Col/Hym) | `~3,000–4,800` | **`<20%`** (`60–75%` housekeeping TSS) | Low single-site IC + variable dual-site spacing + promoter-locked | **HARD FAIL** |
| **`GAF` (`Trl`)** | BTB/POZ-ZF | `(GA)_n` (`GAGAGA`, `10 bp` `MA0205`) | High per-column, **repetitive** | **All 4** (Hexapoda/Pancrustacea) | `~5,000–10,000+` | `~30–45%` (`55–70%` TSS/PRE) | **DEADLY `2.0 bp` Nyquist dinucleotide-repeat spectral hazard** | **HARD FAIL (`2.0 bp` repeat trap)** |

*Key empirical takeaway for insects:* Only **`Su(Hw)`** (pan-arthropod, `>70–80%` distal intergenic/intronic, high-IC `21 bp` motif) and **`dCTCF`** survive the distal-insulator + bit-score + non-repeat filter. Because single-species *D. melanogaster* (`~140 Mb`) yields `<3,000` distal sites per factor, clearing `N_eff,dev >= 5,000` in insects requires either (a) larger non-dipteran insect genomes (`0.5–2+ Gb` Coleoptera/Lepidoptera/Orthoptera, where `Su(Hw)`/`CTCF` PWM occupancy has **not** been ChIP-validated) or (b) polarized multi-species turnover across `100+` drosophilid genomes (`Kim et al. 2021`, `2024`).

---

### 2.2 Fungal GRF Evolutionary Handovers & Distal-Yield Reality Check

#### A. Genome Resources & Primary Handover Literature
- **Phylogenomic Genome Scale:**
  - **Saccharomycotina:** **`1,154` genomes** (**Opulente et al. 2024**, *Science* `384(6694):eadj4503`, DOI `10.1126/science.adj4503`).
  - **Taphrinomycotina (*Schizosaccharomyces*):** **`5` species** — *S. pombe*, *S. japonicus*, *S. octosporus*, *S. cryophilus* (**Rhind et al. 2011**, *Science* `332:930–936`, DOI `10.1126/science.1203357`, PMID `21511999`, `PMC3131103`) + *S. osmophilus* (**Jia et al. 2023**, *G3: Genes|Genomes|Genetics* `13(4):jkad028`, DOI `10.1093/g3journal/jkad028`).
  - **Pezizomycotina & Basidiomycota:** Hundreds of public assemblies (`30–60+ Mb`), larger intergenic spaces (`~1–3 kb`), but minimal ChIP-verified GRF chromatin-barrier PWMs.
- **Primary Handover & Rewiring Papers (Already Published!):**
  - **Tsankov et al. (2010)**, *PLoS Biology* `8(7):e1000414` (DOI `10.1371/journal.pbio.1000414`, PMID `20625553`, `PMC2897762`): Mapped nucleosome occupancy across **12 budding yeasts**, documenting evolutionary divergence of NFR barriers and promoter architectures.
  - **Tsankov et al. (2011)**, *Genome Research* `21(11):1851–1862` (DOI `10.1101/gr.122267.111`, PMID `21914852`): Proved the **pre-WGD `Cbf1` → post-WGD `Reb1` global GRF handover** across Saccharomycotina and identified **`Sap1`** as the major trans-acting GRF in *S. pombe*.
  - **Lavoie et al. (2010)**, *PLoS Biology* `8(3):e1000329` (DOI `10.1371/journal.pbio.1000329`, PMID `20224574`, `PMC2835706`): Mapped the **`Tbf1`/`Cbf1` → `Rap1` ribosomal-protein (RP) promoter handover** between *C. albicans*/ancestral fungi and *S. cerevisiae* (Saccharomycetaceae).
  - **Sorrells et al. (2015)**, *Nature* `523:361–365` (DOI `10.1038/nature14613`, PMID `26153861`, `PMC4531262`) & **Sorrells et al. (2018)**, *eLife* `7:e37563` (DOI `10.7554/eLife.37563`): Combinatorial rewiring of `Mcm1`/`Rap1` circuits across Saccharomycotina.
  - **Yan et al. (2018)**, *Molecular Cell* `71(2):294–305.e4` (DOI `10.1016/j.molcel.2018.06.017`): Systematic screen of nucleosome-displacing factors (`Reb1`, `Abf1`, `Rap1`, `Cbf1`, etc.) in *S. cerevisiae*.

#### B. Phylogenetic Handover Matrix & Motif Callability Audit

| GRF Factor | Consensus Motif & Length | Est. IC (bits) | Saccharomycetaceae | CTG Clade (*Candida*) | *Yarrowia* | *Schizosaccharomyces* (5 spp.) | Pezizomycotina / Basidiomycota | Functional Handover & Map-Free Hazard |
|---|---|---|---|---|---|---|---|---|
| **`Cbf1`** | `RTCACRTG` (`8 bp`, E-box core) | `~11–13 bits` | Present (reduced GRF role post-WGD) | **Major global GRF** (pre-WGD) | Present | Present (bHLH homolog) | Present (bHLH metabolic) | **Low IC (`~11–12 bits`)**; collides with generic `CACGTG` E-box TFs (`Pho4`, `Tye7`); promoter-concentrated |
| **`Reb1`** | `TTACCCG` / `CGGGTAA` (`7–9 bp`) | `~12–14 bits` | **Major global GRF** (post-WGD expansion) | Present | Present | **Present (`SpReb1` — Pol I terminator / RFB)** | Divergent Myb homologs (GRF unvalidated) | Short core (`7–8 bp` → moderate false-positive rate in large genomes); overwhelmingly promoter/NDR-localized in yeasts |
| **`Abf1`** | `RTCRYNNNNNACG` (bipartite `13 bp`) | **`~15–18 bits`** | **Major GRF + ARS** | Present (rewired targets) | Present | **Absent** | **Absent** | High IC, clean Saccharomycotina innovation, but heavily promoter/ARS-localized in compact yeasts |
| **`Rap1`** | `ACACCCATACATTT` (`13–15 bp`) | **`~16–20 bits`** | **Major GRF (RP/glycolytic) + telomeres** | Present (limited RP role) | Present | **Present as shelterin partner ONLY** (recruited via `Taz1`; lacks direct DNA-binding Myb!) | **Absent** (canonical DNA-binding Rap1) | High IC; telomeric repeat masking required; non-telomeric sites are almost exclusively RP/glycolytic promoters! |
| **`Tbf1`** | `TTAGGG` / `YATTAGGT` (`6–8 bp`) | `~10–12 bits` | Subtelomeric + minor GRF | **Major ancestral RP regulator** | Present | `Taz1` (TRF1/2 ortholog) | Ancestral RP/telomere | **Low IC (`~10–12 bits`)** + telomeric repeat hazard |
| **`Mcm1`** | `CCWWWWWWGG` (`10–12 bp` CArG) | `~12–15 bits` | Present | Present | Present | Present | Present | Palindromic AT-rich core (`W6`) — direct `WW` phase-channel bias! |
| **`Sap1`** | `~17–21 bp` dimer (`TTCA...GAA`) | **`~15–19 bits`** | **Absent** | **Absent** | **Absent** | **Present (all 5 spp.; major GRF + RFB)** | **Absent** | **TIER-X PERMANENTLY CLOSED** as single-species *S. pombe* NFR/wave headline (`Gangadharan 2010`; `Guo 2013`; `Chatterjee 2014`; `Hickey 2015`); comparative 5-species *Schizosaccharomyces* yield still promoter-entangled |

#### C. Crucial Distal Intergenic (`>500 bp` from TSS/ORF) Yield Audit in Fungi
- **The Compact-Yeast Geometry Wall:** In *Saccharomyces cerevisiae* (`12.1 Mb`, `~6,000` genes), the **median inter-CDS intergenic length is only `~350–373 bp`** (mean promoter region `~300 bp`). Virtually all functional ChIP-exo `Reb1`, `Abf1`, `Rap1`, and `Cbf1` sites reside within `-50 to -300 bp` of a TSS/ORF start!
- **Distal Sites Outside Promoters Are Occluded / Non-Functional:** **Rhee & Pugh (2011)** (*Cell*, `PMC3243364`) and **Rossi et al. (2018)** demonstrated via high-resolution ChIP-exo that consensus `Reb1`/`Abf1`/`Rap1` motifs located outside promoter NDRs (e.g., within gene bodies or rare distal spacers) generally **lack flanking DNA-shape cues and remain unbound/occluded in vivo**.
- **Realistic Distal Yield (`>500 bp` from any TSS/ORF):**
  - *Single Saccharomycotina yeast (`12 Mb`):* `<100–400` distal intergenic motif sites per GRF `[unverified estimate]` — **more than `10×` below `N_eff,dev >= 5,000`**, and functionally depleted of true in vivo barriers.
  - *Pooled across `1,154` Saccharomycotina (`Opulente 2024`):* If TSS-proximal (`<500 bp`), any GRF-anchored phasing analysis directly duplicates **`Exp T-TSS`** and **`Tsankov 2010/2011`**. If strictly restricted to `>500 bp` distal intergenic loci (e.g., long divergent/silenced regions or ARS origins), effective independent lineage-level units remain heavily constrained by phylogenetic correlation and low distal occupancy `[unverified estimate]`.
  - *Larger Pezizomycotina (`30–50 Mb`, e.g., Neurospora, Aspergillus) & Basidiomycota (`20–60 Mb`):* Intergenic lengths expand to `~1–3 kb`, solving the geometric `>500 bp` TSS-buffer problem in principle—**however**, `Abf1`, direct-DNA-binding `Rap1`, and `Sap1` are **all absent**, `Reb1`'s genome-wide GRF activity is largely unvalidated outside Saccharomycotina, and `Cbf1` (`CACGTG`) has insufficient IC (`~11–12 bits`).

---

### 2.3 Plants & Protists — Explicit Clade Callability Audit

#### A. Land Plants (Viridiplantae)
- **No `CTCF` Ortholog:** Plants completely lack `CTCF` and vertebrate-style convergent loop-extrusion TADs (*Arabidopsis* lacks prominent megabase TADs, organizing instead into gene-level loops/Micro-C borders; larger genomes like rice, maize, and liverwort *Marchantia* display TAD-like compartments demarcated by active gene/epigenetic boundaries).
- **Published Candidate Plant Boundary Motifs — All Fail Map-Free Distal Criteria:**
  1. **`TCP` (`GGNCCCAC` / Class I & II):** Enriched at rice TAD borders (**Liu et al. 2017**, *Nature Plants* `3:742–748`, DOI `10.1038/s41477-017-0005-9`) and *Marchantia polymorpha* TAD borders (**Karaaslan et al. 2020**, *Nature Plants* `6:1250–1261`, DOI `10.1038/s41477-020-00766-0`). **Failures:** (i) Low IC (`~10–12 bits`, 8–10 bp), (ii) strongly enriched at active promoters/TSSs, and (iii) genetic `tcp` knockout in *Marchantia* (`Karaaslan 2020`) proved TCP activity correlates with, rather than strictly causes, baseline TAD boundary formation.
  2. **`BPC` / `GAGA`-binding motifs (`(GA/TC)_n`):** Enriched at plant open chromatin/borders (`Karaaslan 2020`). **Hard Failure:** **DEADLY `2.0 bp` Nyquist dinucleotide-repeat hazard** (identical spectral failure mode to fly `GAF`).
  3. **`Trihelix` (GT-factors), `bZIP`, `AP2-EREBP`:** Short (`8–10 bp`, `IC ~10–13 bits`), generic developmental/light-responsive promoter TFs with low map-free specificity.
  4. **`poly(dA:dT)` tracts:** Nucleosome-excluding homopolymers; lack a `0–1 bp` point anchor and directly inject low-frequency A/T composition ramps.

#### B. Protists (Apicomplexa, Ciliates, Green Algae)
- **Apicomplexa (*Plasmodium falciparum*, *Toxoplasma gondii*):** Lack `CTCF`. 3D genome architecture (**Bunnik et al. 2018**, *Nature Communications* `9:1966`, DOI `10.1038/s41467-018-04295-5`) features subtelomeric heterochromatin clustering of virulence genes (*var*). Specific **`ApiAP2`** factors (**`PfAP2-HC`**, *iScience* 2021, DOI `10.1016/j.isci.2021.102444`; **`PfSIP2`**; **`PfAP2-P`**) and the chromatin remodeler **`PfMORC`** (*eLife* 2024, DOI `10.7554/eLife.92499`) localize to heterochromatin boundaries/subtelomeric repeats. **Failures:** Subtelomeric virulence hubs are highly repetitive (eliminated by `umap k50 == 1.0` + RepeatMasker) and comprise **only dozens to a few hundred** boundary loci per genome (`<< 5,000`), while euchromatic `ApiAP2` motifs (`6–10 bp`, `IC ~9–13 bits`) are promoter-proximal stage-specific TFs in extreme `~80.6% AT` (*P. falciparum*) sequence.
- **Ciliates (*Tetrahymena*, *Paramecium*) & Green Algae (*Chlamydomonas*):** Zero characterized high-IC, non-promoter, sequence-callable chromatin-barrier/insulator motifs.

#### Plain-Spoken Clade Callability Summary

| Eukaryotic Clade | High-IC (`>=13–18 bits`), Non-Promoter, Non-Repeat Barrier Motif Available? | Verdict for Map-Free Feature 3 |
|---|---|---|
| **Vertebrates** (Mammals, Birds, Reptiles, Amphibians, Teleosts) | **YES** — `CTCF` (`19 bp`, `~18–19 bits`, `>70–80%` distal, polarizable across Zoonomia `241`/`447` & VGP `816`) | **Callable** (must solve map-free unbound dilution & `B2` SINE/CpG traps) |
| **Insects / Arthropods** | **YES (2 factors only)** — **`Su(Hw)`** (`21 bp`, `>70–80%` distal, pan-arthropod) and **`dCTCF`** (`~50–60%` distal; non-loop-extrusion); all other fly factors fail IC, TSS, N, or `2 bp` repeat gates | **Callable** (requires multi-species/large-genome pooling to clear `N_dev >= 5,000`) |
| **Enoplean Nematodes** (*Trichinella*, *Trichuris*, *Xiphinema*) | **YES (biologically)** — canonical `CTCF` retained (vs **ZERO** in Chromadorea/*C. elegans*) | **Phylogenetic presence/absence contrast only** (single-genome N sub-floor; no ChIP maps) |
| **Non-Bilaterian Metazoans** (Cnidaria, Placozoa, Ctenophora, Porifera) | **NO** — `CTCF` absent; loops use non-CTCF mechanisms without a high-IC distal barrier motif | **Negative-control clade only** (for `CTCF` PWM background) |
| **Fungi** (Saccharomycotina, Taphrinomycotina, Pezizomycotina, Basidiomycota) | **NO (for distal non-TSS barriers)** — High-IC `Abf1`/`Rap1`/`Sap1` are promoter-locked in compact `12 Mb` yeasts (and *S. pombe* `Sap1` is Tier-X closed); absent in Pezizomycotina/Basidiomycota | **FAIL as distal non-TSS Feature 3** (collapses into `Exp T-TSS` & `Tsankov 2010/2011`) |
| **Land Plants** (*Arabidopsis*, Rice, Maize, *Marchantia*) | **NO** — No `CTCF`; `TCP` is low-IC/promoter/non-causal; `BPC`/`GAGA` is a `2 bp` Nyquist repeat | **HARD FAIL** |
| **Protists** (Apicomplexa, Ciliates, Algae) | **NO** — No `CTCF`; `ApiAP2`/`MORC` borders are subtelomeric/repetitive and `<< 5,000` loci | **HARD FAIL** |

---

## 3. Exact 2008–2026 Scoop Map (Critical Priority Audit)

### 3.1 Verified Primary-Literature Audit (Chronological, 2008–2026)

1. **Fu, Sinha, Peterson & Weng (2008)** — *"The Insulator Binding Protein CTCF Positions 20 Nucleosomes around Its Binding Sites across the Human Genome"*, ***PLoS Genetics*** `4(7):e1000138` (DOI `10.1371/journal.pgen.1000138`, PMID `18654629`, PMCID `PMC2453330`).
   - **Species & Assays:** Human CD4+ T cells; MNase-seq nucleosome positioning + `CTCF` ChIP-seq + *in vitro* nucleosome reconstitution + thermodynamic positioning prediction.
   - **Exact Findings:** Bound `CTCF` sits in a linker and organizes a remarkably regular array of **`~20` phased nucleosomes** (`~185 bp` NRL) symmetrically flanking its site—sharper than TSS arrays. Crucial comparison: intrinsic positioning models predicted nucleosomes *over* `CTCF` motifs rather than phased flanking arrays, and *in vitro* reconstitution on naked DNA failed to reproduce the sharp *in vivo* flanking array, establishing `CTCF` occupancy as an active *trans* barrier.

2. **Cuddapah et al. (2009)** — *"Global analysis of the insulator binding protein CTCF in chromatin barrier regions reveals demarcation of active and repressive domains"*, ***Genome Research*** `19(1):24–32` (DOI `10.1101/gr.082800.108`, PMID `19056695`, PMCID `PMC2612964`).
   - **Species & Assays:** Human CD4+ T cells, HeLa, Jurkat; ChIP-seq (`CTCF`, `H3K27me3`, `H2A.Z`, Pol II).
   - **Exact Findings:** Defined cell-type-invariant vs variable `CTCF` sites (~40–60% shared across cell types) and showed `CTCF` marks boundaries separating active euchromatin (`H2A.Z`) from repressive `H3K27me3` domains.

3. **Tsankov et al. (2010)** — *"The role of nucleosome positioning in the evolution of gene regulation"*, ***PLoS Biology*** `8(7):e1000414` (DOI `10.1371/journal.pbio.1000414`, PMID `20625553`, PMCID `PMC2897762`) **& Tsankov et al. (2011)** — *"Evolutionary divergence of intrinsic and trans-regulated nucleosome positioning sequences reveals plastic rules for chromatin organization"*, ***Genome Research*** `21(11):1851–1862` (DOI `10.1101/gr.122267.111`, PMID `21914852`).
   - **Species & Assays:** 12 budding yeasts (`GSE21960`) + *S. pombe*; comparative MNase-seq + motif-based trans-GRF inference.
   - **Exact Findings:** Already demonstrated evolutionary handovers of NFR-establishing GRFs across Ascomycota (`Cbf1` in pre-WGD → `Reb1` in post-WGD; `Rap1`/`Tbf1` RP rewiring; `Sap1` in *S. pombe*) and quantified *cis* (poly(dA:dT)) vs *trans* (GRF) NFR divergence.

4. **Wang et al. (2012)** — *"Widespread plasticity in CTCF occupancy linked to DNA methylation"*, ***Genome Research*** `22(9):1680–1688` (DOI `10.1101/gr.136101.111`).
   - **Species & Assays:** 19 diverse human cell types; `CTCF` ChIP-seq + RRBS DNA methylation + DNase-seq.
   - **Exact Findings:** `~41%` of variable `CTCF` binding is linked to differential methylation concentrated at core **CpG positions `2` and `12`**, directly coupling allelic/cell-type methylation loss to occupancy and local chromatin/nucleosome accessibility shifts.

5. **Krietenstein et al. (2016)** — *"Genomic Nucleosome Organization Reconstituted with Pure Proteins"*, ***Cell*** `167(3):709–721.e12` (DOI `10.1016/j.cell.2016.09.045`, PMID `27768719`).
   - **Species & Assays:** *S. cerevisiae* genomic DNA; cell-free *in vitro* chromatin reconstitution with purified histones, GRFs (`Reb1`, `Abf1`), and purified ATP-dependent remodelers (`RSC`, `INO80`, `ISW2`, `ISW1a`, `Chd1`).
   - **Exact Findings:** Directly proved that `Reb1`/`Abf1` alone do not generate regular phased arrays on naked DNA; combining barrier GRFs with `INO80`/`ISW2`/`RSC`/`ISW1a` faithfully reconstitutes native yeast NFRs and phased `+1/+2/+3` arrays *in vitro*.

6. **Voong et al. (2016)** — *"Insights into Nucleosome Organization in Mouse Embryonic Stem Cells through Chemical Mapping"*, ***Cell*** `167(6):1555–1570.e15` (`GSE82127`; DOI `10.1016/j.cell.2016.10.049`, PMID `27889238`, PMCID `PMC5135608`).
   - **Species & Assays:** Mouse ESCs; single-bp **H4S47C hydroxyl-radical chemical cleavage** dyad mapping (`GSE82127`).
   - **Exact Findings:** Bypassed MNase sequence bias to prove genome-wide mouse ESC linker lengths are quantized at **`10n + 5 bp`** (out-of-phase two-start fiber topology) and mapped single-bp dyad phasing arrays directly around `CTCF` motifs in mESCs.

7. **Barisic, Stadler, Iurlaro & Schübeler (2019)** — *"Mammalian ISWI and SWI/SNF selectively mediate binding of distinct transcription factors"*, ***Nature*** `569(7754):136–140` (DOI `10.1038/s41586-019-1115-5`, PMID `30994784`); **Iurlaro et al. (2024)** — *"Systematic assessment of ISWI subunits shows that NURF creates local accessibility for CTCF"*, ***Nature Genetics*** `56(6):1203–1212` (DOI `10.1038/s41588-024-01767-x`, PMID `38816647`); **Brahma & Henikoff (2024)** — *"The BAF chromatin remodeler synergizes with RNA polymerase II and transcription factors to evict nucleosomes"*, ***Nature Genetics*** `56(1):100–111` (DOI `10.1038/s41588-023-01603-8`, PMID `38049673`).
   - **Species & Assays:** Mouse ESCs; `Snf2h` (`Smarca5`) vs `Brg1` (`Smarca4`) KO/degron + MNase-seq + ATAC-seq + `CTCF` ChIP-seq + CUT&Tag.
   - **Exact Findings:** `CTCF` binding and flanking nucleosome spacing critically depend on **`SNF2H` / `ISWI`** (specifically the **`NURF`/`BPTF`** subcomplex creating local accessibility for `CTCF`, `Iurlaro 2024`), whereas `BRG1`/`BAF` selectively mediates other TFs (`REST`, Pol II synergy, `Brahma & Henikoff 2024`) and is dispensable for `CTCF` NRL compression.

8. **Clarkson et al. (2019)** — *"CTCF-dependent chromatin boundaries formed by asymmetric nucleosome arrays with decreased linker length"*, ***Nucleic Acids Research*** `47(21):11181–11196` (DOI `10.1093/nar/gkz908`, PMID `31665434`, PMCID **`PMC6868436`** — *corrected from `PMC6868369`*).
   - **Species & Assays:** Mouse ESCs; integrative MNase-seq + `CTCF`/cohesin/remodeler ChIP-seq (`Snf2h`, `Brg1`, `Chd1/2/4/6/8`, `EP400`).
   - **Exact Findings:** (i) Local **NRL compresses by `~10 bp`** near strong `CTCF` sites (`~180 bp` vs `~190 bp` genome average—a one-helical-turn shift interacting with `10n`/`10n+5` fiber geometry); (ii) oriented 5′→3′ `CTCF` arrays are **asymmetric**, with the NDR displaced `>40 nt` 5′-upstream (matching an intrinsic AT-rich / low-GC dip) and downstream `+1` at `~+165 bp` (`Chd4`-dependent); (iii) remodeler hierarchy for NRL compression is `BRG1 <= Chd4 < Chd6 < Chd1 <= Chd2 <= EP400 <= Chd8 < SNF2H` (`BRG1` has zero detectable effect; `SNF2H` is dominant).

9. **Chen, Krebs, Lang, Hu, Mellini, Hyle, Li, Lai & Pugh (July 2026)** — *"Genome-wide rotational and translational phasing of nucleosomes with human transcription factors"*, ***Molecular Cell*** `86(14):2722–2738.e28` (DOI `10.1016/j.molcel.2026.06.019`, PMCID **`PMC13336310`**). **CRITICAL RECENT SCOOP WALL:**
   - **Species & Assays:** Human **K562** cells; newly developed **Benzonase-seq** (immunoprecipitation-free genome-wide rotational & translational nucleosome mapping, resolving even CpG islands) + **ChIP-exo v6** (measuring rotational phasing on the exact same single DNA molecule bound by a TF) across **`40` human TF classes** + WW/SS `~10 bp` dinucleotide periodicity analysis.
   - **Exact Findings:**
     1. **Unbound `CTCF` motifs** reside natively on nucleosomes in a **rotationally accessible orientation governed by classical `~10 bp` WW/SS dinucleotide periodicity**.
     2. **Bound `CTCF`** actively **displaces the nucleosome onto adjacent DNA phasing sequences** (observed directly on single molecules via ChIP-exo v6).
     3. **40-TF Comparison:** Across the `40` TF classes examined, unbound sites sort into inward-phased, outward-phased, or unphased categories; unlike `CTCF` (which displaces the nucleosome onto adjacent DNA phasing sequences), binding by TFs such as **`NFIA` and `FoxA`** directs adjacent rotational and translational nucleosome phasing that is **not** encoded by underlying dinucleotides (*trans*-imposed protein-barrier phasing).
   - **Scoop Impact:** Completely closes any static single-genome human/K562 headline claiming *"unbound `CTCF` motifs carry intrinsic `10.3 bp` WW/SS rotational phasing while bound `CTCF` displaces nucleosomes onto adjacent phasing sequences and bound TFs like `NFIA`/`FoxA` impose non-dinucleotide trans phasing"*!

10. **La, Trouth, Ramani & Ramachandran (Oct 2026)** — *"Rotational settings quantize nucleosome movement by chromatin regulators"*, ***Cell Reports*** `45(10):118077` (DOI `10.1016/j.celrep.2026.118077`, **`PMID 42862719`**). **CRITICAL RECENT SCOOP WALL:**
    - **Species & Assays:** Budding yeast (*S. cerevisiae*, including causal **heterologous foreign-DNA insertion** experiments), mammalian cells, and *in vitro* chromatin systems; high-resolution nucleosome mapping + dinucleotide periodicity profiling across ATP-dependent chromatin remodelers and transcription elongation.
    - **Exact Findings:** Nucleosomes with weak translational positioning maintain robust **`10 bp` rotational positioning** (inward-facing A/T, outward-facing G/C dinucleotides). Heterologous DNA insertions prove DNA sequence is causal. Rather than overriding intrinsic sequence preferences, **chromatin remodelers and transcription elongation slide nucleosomes in quantized `~10 bp` ("detent" / "ratchet") steps** that preserve the underlying DNA rotational setting.
    - **Scoop Impact:** Closes the general conceptual claim that rotational setting separates from translational sliding or that remodelers navigate `10 bp` sequence detents in yeast/mammals.

---

### 3.2 Scoop Wall vs. Genuinely Unresolved Questions (Summary for `Astra`)

| Published / Scooped Claims (**DO NOT RE-PITCH**) | Genuinely Unresolved Evolutionary & Mechanistic Questions (Potential Open Space) |
|---|---|
| **`CTCF` positions `~20` phased nucleosomes** in human/mouse with compressed `~180 bp` NRL, `5′`-upstream NDR asymmetry, and `SNF2H`/`NURF` dependence (`Fu 2008`; `Voong 2016`; `Barisic 2019`; `Clarkson 2019`; `Iurlaro 2024`). | **1. Pre-Birth *Cis* Pre-Phasing vs. Post-Birth Mutational Imprinting Across Polarized `CTCF` Birth/Loss Branches:** Using `241`/`447`-mammal Zoonomia or `816`-species VGP WGAs, do **empty pre-birth ancestral/sister alleles** of non-TE point-mutation `CTCF` births *already* carry the `~10.3 bp` WW/SS rotational phasing seen at human unbound `CTCF` motifs (`Chen & Pugh 2026`), or does `10.3 bp` flanking/core phasing accumulate *after* motif birth (and decay after polarized motif loss)? *(Tests evolutionary origin of the `PMC13336310` unbound-motif signal!)* |
| **Static human `CTCF` unbound vs. bound rotational contrast:** Unbound human `CTCF` sites carry classical `~10.3 bp` WW/SS rotational phasing while bound `CTCF` displaces nucleosomes onto adjacent phasing sequences and TFs such as `NFIA`/`FoxA` direct non-dinucleotide *trans* phasing (`Chen & Pugh 2026`, `PMC13336310`). | **2. Fate of Intrinsic `10.3 bp` Motif Phasing After Complete Gene Loss of `CTCF` (Enoplea vs. Chromadorea) & Before `CTCF` Origin (Bilateria vs. Non-Bilaterians):** Do basal `CTCF`-retaining Enoplean nematodes (*Trichinella*/*Trichuris*/*Xiphinema*) exhibit flanking/core `10.3 bp` sequence phasing around `CTCF` motifs that is completely absent around chance `CTCF`-PWM matches in `CTCF`-less Chromadorea (*C. elegans*, *Ascaris*, *Brugia*) and non-bilaterians (*Nematostella*, *Hydra*, *Trichoplax*)? *(Caveat: Enoplean single-genome N is small; requires careful multi-species pooling & power sizing.)* |
| **DNA sequence encodes `10 bp` rotational detents** navigated by chromatin remodelers in yeast/mammals (`La et al. Oct 2026`, `PMID 42862719`) and mouse ESC linkers are quantized at `10n + 5 bp` (`Voong 2016`). | **3. Non-Mammalian Linker/Gyre Quantization & Asymmetric Cohesin-Arrest Test (`dCTCF` vs. Vertebrate `CTCF` vs. `Su(Hw)`):** Does the `5′`-vs-`3′` flanking sequence asymmetry around vertebrate `CTCF` (`Clarkson 2019`; `Li 2020` N-terminal cohesin arrest) vanish or invert around insect **`dCTCF`** (which lacks mammalian convergent cohesin loop extrusion: `Rowley 2017`; `Kaushal 2021`) and pan-arthropod **`Su(Hw)`** across non-dipteran insects and `100+` drosophilids? |
| **Budding-yeast & *S. pombe* GRF NFR handovers (`Cbf1`→`Reb1`, `Tbf1`→`Rap1`, *S. pombe* `Sap1` wave)** and *in vitro* `Reb1`/`Abf1` + remodeler reconstitution (`Tsankov 2010`, `2011`; `Lavoie 2010`; `Krietenstein 2016`; Tier-X `Sap1` closure). | **4. Direct Mutational-Signature Disentanglement Around Bound `CTCF` (`mCpG` / NER Occlusion vs. Nucleosome Selection):** Because bound `CTCF` blocks NER (`Katainen 2015`; `Poulos 2016`) and methylated positions `2`/`12` decay via `C→T` (`Wang 2012`), does the `10.3 bp` flanking sequence periodicity around deeply conserved (`14.8%` Zoonomia) vs. young mammalian `CTCF` sites track evolutionary age (supporting mutation/repair imprinting) or remain constant from birth (supporting *cis* selection)? |
| **Static `CTCF` methylation plasticity (`CpG` pos. 2 & 12)** and *Mus*/drosophilid binding-site turnover counts (`Wang 2012`; `Schmidt 2012`; `Ni 2012`; `Kentepozidou 2020`; `Andrews 2023`). | **5. Non-TE Polarized Gain/Loss Separation from `B2` SINE Clonal Artefacts:** Quantifying how much of previously reported mammalian `CTCF` sequence periodicity (`mm10`/rodents) is driven by clonal `B2` SINE repeat bodies vs. genuine unique-sequence flanking phasing across `241`/`447` mammals and `816` VGP vertebrates. |
