# Seed Reference Library (`references_seed.md`) — `WEFT-Phase`

> **Stage:** Mode C `M1` (Gemini Neon). All DOIs, publication venues, and GEO/repository accessions below were directly verified via web search during `M1` (to be independently double-checked in Stage `M6` by dual Opus + Neon reference agents).

---

## 1. Nucleosome Structure, Rotational DNA Mechanics & Chemical Mapping

1. **Luger et al. (1997)** — Luger, K., Mäder, A. W., Richmond, R. K., Sargent, D. F., & Richmond, T. J. Crystal structure of the nucleosome core particle at 2.8 Å resolution. *Nature* **389**, 251–260 (1997). DOI: `10.1038/38444`.
   - *Role in paper:* Foundational structural reference for the 147-bp nucleosome core particle, minor-groove inward/outward facing every ~10.3 bp, and superhelical locations (`SHL ±0.5` to `±6.5`).
2. **Satchwell, Drew & Travers (1986)** — Satchwell, S. C., Drew, H. R., & Travers, A. A. Sequence periodicities in chicken nucleosome core DNA. *Journal of Molecular Biology* **191**(4), 659–675 (1986). DOI: `10.1016/0022-2836(86)90452-3`.
   - *Role in paper:* Classic discovery of ~10.2–10.3 bp `AA/TT/TA` (`WW`) vs. `GG/CC/GC` (`SS`) rotational dinucleotide periodicity in nucleosome core DNA.
3. **Segal et al. (2006)** — Segal, E., Fondufe-Mittendorf, Y., Chen, L., Thåström, A., Field, Y., Moore, I. K., Wang, J.-P. Z., & Widom, J. A genomic code for nucleosome positioning. *Nature* **442**, 772–778 (2006). DOI: `10.1038/nature04979`.
   - *Role in paper:* Probabilistic sequence-positioning framework and motivation for analyzing single-window vs. set-wise rotational information limits.
4. **Xi et al. (2010)** — Xi, L., Fondufe-Mittendorf, Y., Xia, L., Flatow, J., Widom, J., & Wang, J.-P. Predicting nucleosome positioning using a duration Hidden Markov Model (`NuPoP`). *BMC Bioinformatics* **11**, 346 (2010). DOI: `10.1186/1471-2105-11-346`.
   - *Role in paper:* Benchmark reference for aligned 1st-order Markov nucleosome sequence modeling in our single-window information-theoretic decomposition.
5. **Brogaard et al. (2012)** — Brogaard, K., Xi, L., Wang, J.-P., & Widom, J. A map of nucleosome positions in yeast at base-pair resolution. *Nature* **486**, 496–501 (2012). DOI: `10.1038/nature11142`. Accession: `GSE36063`.
   - *Role in paper:* Base-pair-resolution yeast H4S47C chemical dyad benchmark used in our single-window rotational ceiling and cross-species checks.
6. **Gaffney et al. (2012)** — Gaffney, D. J., McVicker, G., Pai, A. A., Fondufe-Mittendorf, Y. N., Lewellen, N., Michelini, K., Widom, J., Gilad, Y., & Pritchard, J. K. Controls of nucleosome positioning in the human genome. *PLOS Genetics* **8**(11), e1003036 (2012). DOI: `10.1371/journal.pgen.1003036`. Accession: `GSE36979`.
   - *Role in paper:* Human lymphoblastoid (LCL) paired-end MNase comparator alongside chemical cleavage dyads.
7. **Voong et al. (2016)** — Voong, L. N., Xi, L., Sebeson, A. C., Xiong, B., Wang, J.-P., & Wang, X. Insights into nucleosome organization in mouse embryonic stem cells through chemical mapping. *Cell* **167**(6), 1555–1570.e15 (2016). DOI: `10.1016/j.cell.2016.10.049`. Accession: `GSE82127`.
   - *Role in paper:* **Primary training source** for our frozen mouse embryonic stem cell H4S47C chemical Kirchhoff rank-12 and `WW-SS` templates (and same-cell MNase comparator in the single-window theory audit).
8. **Li et al. (2025, preprint)** — Li, K., Ünlü, İ., Tu, Y., Voong, L. N., Lu, Y., Kendall, B., Ma, X., Pui, S. L., Tao, M., Wang, J.-P., & Wang, X. Differential nucleosome organization in human interphase and metaphase chromosomes. *bioRxiv* (2025). DOI: `10.1101/2025.11.11.687715`. Accession: `GSE296340`.
   - *Role in paper:* Human HeLa S3 interphase H4S47C 1-bp chemical nucleosome dyad map used for physical overlay validation (after our WW-SS symmetry audit detected and corrected a silent `-1 bp` / `35°` coordinate offset). Explicitly cited as a preprint-stage resource.

---

## 2. Somatic Mutational Signatures & Nucleosome Mutational Periodicity

9. **Sabarinathan et al. (2016)** — Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A., & López-Bigas, N. Nucleotide excision repair is impaired by binding of transcription factors to DNA. *Nature* **532**, 264–267 (2016). DOI: `10.1038/nature17661`.
   - *Role in paper:* Landmark demonstration that chromatin-bound proteins modulate DNA damage and repair rates in human cancer.
10. **Pich et al. (2018)** — Pich, O., Muiños, F., Sabarinathan, R., Reyes-Salazar, I., Gonzalez-Perez, A., & López-Bigas, N. Somatic and germline mutation periodicity follow the orientation of the DNA minor groove around nucleosomes. *Cell* **175**(4), 1074–1087.e18 (2018). DOI: `10.1016/j.cell.2018.10.004`.
    - *Role in paper:* Foundational study establishing opposite-phase (`~0°` minor-groove-out vs. `~180°` minor-groove-in) rotational periodicity across cancer mutational signatures using physical MNase nucleosome maps; primary benchmark for our map-free cross-species template predictions.
11. **Brown et al. (2018)** — Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J., & Roberts, S. A. Nucleosome positions establish an extended mutation signature in melanoma. *PLOS Genetics* **14**(11), e1007823 (2018). DOI: `10.1371/journal.pgen.1007823`.
    - *Role in paper:* Mechanistic link between UV cyclobutane pyrimidine dimer formation on outward-facing minor grooves and melanoma mutational periodicity (`SBS7`).
12. **Alexandrov et al. (2020)** — Alexandrov, L. B., Kim, J., Haradhvala, N. J., Huang, M. N., Tian Ng, A. W., Wu, Y., Boot, A., Covington, K. R., Gordenin, D. A., Bergstrom, E. N., Islam, S. M. A., Lopez-Bigas, N., Klimczak, L. J., McPherson, J. R., Morganella, S., Sabarinathan, R., Wheeler, D. A., Mustonen, V., PCAWG Mutational Signatures Working Group, Getz, G., Rozen, S. G., Stratton, M. R., & PCAWG Consortium. The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101 (2020). DOI: `10.1038/s41586-020-1943-3`.
    - *Role in paper:* Source of the deduplicated open-access PCAWG and non-PCAWG whole-genome somatic mutation cohorts (`3,671` tumors) and COSMIC SigProfiler signature attributions.

---

## 3. Retroviral & Transposable Element Integration

13. **Wang et al. (2007)** — Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C., & Bushman, F. D. HIV integration site selection: analysis by massively parallel pyrosequencing reveals association with epigenetic modifications. *Genome Research* **17**(8), 1186–1194 (2007). DOI: `10.1101/gr.6286907`.
    - *Role in paper:* Classic observation of ~10-bp retroviral integration periodicity on nucleosomal DNA (outward-facing major groove / inward-facing minor groove).
14. **LaFave et al. (2014)** — LaFave, M. C., Varshney, G. K., Gildea, D. E., Wolfsberg, T. G., Baxevanis, A. D., & Burgess, S. M. MLV integration site selection is driven by strong enhancers and active promoters. *Nucleic Acids Research* **42**(7), 4257–4269 (2014). DOI: `10.1093/nar/gkt1399`.
    - *Role in paper:* Source of K562 murine leukemia virus (`MLV`) 4-bp TSD integration dataset (`MLV_K562_WT`).
15. **Maskell et al. (2015)** — Maskell, D. P., Renault, L., Serrao, E., Lesbats, P., Matadeen, R., Hare, S., Lindemann, D., Engelman, A. N., Costa, A., & Cherepanov, P. Structural basis for retroviral integration into nucleosomes. *Nature* **523**, 366–369 (2015). DOI: `10.1038/nature14495`.
    - *Role in paper:* Cryo-EM structure of the PFV intasome engaging nucleosomal DNA at superhelical location `SHL ±3.5` (`±36.5 bp` from the dyad) through the H2A–H2B acidic patch — directly matched by our blind `SHL ±3.5` docking spikes.
16. **Lesbats et al. (2017)** — Lesbats, P., Serrao, E., Maskell, D. P., Pye, V. E., O'Reilly, N., Lindemann, D., Engelman, A. N., & Cherepanov, P. Structural basis for spumavirus GAG tethering to chromatin. *Proceedings of the National Academy of Sciences (PNAS)* **114**(21), 5509–5514 (2017). DOI: `10.1073/pnas.1621159114`. Accession: `GSE97973`.
    - *Role in paper:* Primary paired causal dataset for PFV cellular wild-type (`WT`) and `GAG R540Q` integrations vs. deproteinized *in vitro* naked human DNA (`GSM2584468`).
17. **Hickman et al. (2025)** — Hickman, A. B., Lannes, L., Furman, C. M., Hong, C., Franklin, L., Ghirlando, R., Ghosh, A., Luo, W., Konstantinidou, P., Lorenzi, H. A., Grove, A., Haase, A. D., Wilson, M. H., & Dyda, F. Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* **16**, (2025). DOI: `10.1038/s41467-024-55784-9`. Accession: `GSE245531`.
    - *Role in paper:* Non-retroviral `TTAA` DNA transposon comparator (`piggyBat` WT vs. mutant, unused-`TTAA` controls, confirming absence of retroviral `SHL ±3.5` docking spikes).
18. **Pathak et al. (2026)** — Pathak, R., Esnault, C., Radhakrishnan, R., Singh, P. K., Zhang, H., Dale, R., Anand, A., Mitra, A., Bedwell, G. J., Engelman, A. N., Rabi, A., Hormoz, S., Singh, P., John, R., & Levin, H. L. Relationship between the distribution of LEDGF along genes and positions of HIV-1 DNA integration. *mBio* (2026). DOI: `10.1128/mbio.00090-26`. Accessions: `GSE279615` (and companion series `GSE264152`).
    - *Role in paper:* Source of stranded HIV-1 integration datasets (`HIV1_293T_WT` and perturbations; retired on the validation holdout after failing narrowband replication criterion).

---

## 4. Direct UV Photolesions, DNA Double-Strand Breaks, Plasma cfDNA & Germline Variation

19. **Mao et al. (2016)** — Mao, P., Smerdon, M. J., Roberts, S. A., & Wyrick, J. J. Chromosomal landscape of UV damage formation and repair at single-nucleotide resolution. *Proceedings of the National Academy of Sciences (PNAS)* **113**(32), 9057–9062 (2016). DOI: `10.1073/pnas.1606667113`.
    - *Role in paper:* Foundational CPD-seq demonstration of ~10-bp rotational modulation of UV cyclobutane pyrimidine dimer formation on nucleosomes.
20. **Hu et al. (2017)** — Hu, J., Adebali, O., Adar, S., & Sancar, A. Dynamic maps of UV damage formation and repair for the human genome. *Proceedings of the National Academy of Sciences (PNAS)* **114**(26), 6758–6763 (2017). DOI: `10.1073/pnas.1706522114`. Accession: `GSE98025`.
    - *Role in paper:* HS-Damage-seq source for independent lymphoblastoid (`GM12878`) UV CPD replication, NHF1 `0 h` vs. `24 h` repair time-course, and the crucial paired cellular vs. naked `(6-4)` photoproduct falsification control.
21. **Elliott et al. (2018)** — Elliott, K., Boström, M., Filges, S., Lindberg, M., Van den Eynden, J., Ståhlberg, A., & Larsson, E. Elevated pyrimidine dimer formation at distinct genomic bases underlies promoter mutation hotspots in UV-exposed cancers. *PLOS Genetics* **14**(12), e1007849 (2018). DOI: `10.1371/journal.pgen.1007849`. Accession: `GSE119249`.
    - *Role in paper:* Primary paired cellular vs. *in vitro* naked-DNA UV CPD-seq dataset in human A375 cells confirming causal cellular minor-groove-out dominance over a weak opposite-phase naked-DNA baseline.
22. **Gittens et al. (2019)** — Gittens, W. H., Johnson, D. J., Allison, R. M., Cooper, T. J., Thomas, H., & Neale, M. J. A nucleotide resolution map of Top2-linked DNA breaks in the yeast and human genome. *Nature Communications* **10**, 4846 (2019). DOI: `10.1038/s41467-019-12802-5`. Accession: `GSE136943`.
    - *Role in paper:* Human RPE-1 TOP2 CC-seq 1-bp double-strand break comparator (exhibiting linker enrichment rather than intra-core rotational phasing).
23. **Lange et al. (2016)** — Lange, J., Yamada, S., Tischfield, S. E., Pan, J., Kim, S., Zhu, X., Socci, N. D., Jasin, M., & Keeney, S. The landscape of mouse meiotic double-strand break formation, processing, and repair. *Cell* **167**(3), 695–708.e16 (2016). DOI: `10.1016/j.cell.2016.09.035`. Accession: `GSE84689`.
    - *Role in paper:* Mouse meiotic SPO11-oligo DSB comparator (broadband AT-rich hotspot hill rather than narrowband 10.3-bp rotational phasing).
24. **Snyder et al. (2016)** — Snyder, M. W., Kircher, M., Hill, A. J., Daza, R. M., & Shendure, J. Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell* **164**(1–2), 57–68 (2016). DOI: `10.1016/j.cell.2015.11.050`. Accession: `GSE71378`.
    - *Role in paper:* Origin of the three deep healthy human plasma cell-free DNA datasets (`IH02` / `EE86275`, `IH01` / `EE86274`, `BH01` / `EE86217`) demonstrating per-donor short-fragment 5'-end minor-groove-out cleavage phasing.
25. **Zheng, Zhu & Liu (2021)** — Zheng, H., Zhu, M. S., & Liu, Y. FinaleDB: a browser and database of cell-free DNA fragmentation patterns. *Bioinformatics* **37**(16), 2502–2503 (2021). DOI: `10.1093/bioinformatics/btaa999`.
    - *Role in paper:* Standardized GRCh38 fragment-coordinate repository from which the three Snyder et al. healthy donor `cfDNA` tracks were streamed strictly by chromosome split.
26. **Byrska-Bishop et al. (2022)** — Byrska-Bishop, M., Evani, U. S., Zhao, X., Basile, A. O., Abel, H. J., Regier, A. A., Corvelo, A., Clarke, W. E., Musunuri, R., Nagulapalli, K., Fairley, S., Runnels, A., Winterkorn, L., Lowy, E., Human Genome Structural Variation Consortium, Flicek, P., Germer, S., Brand, H., Hall, I. M., Talkowski, M. E., Narzisi, G., & Zody, M. C. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**(18), 3426–3440.e19 (2022). DOI: `10.1016/j.cell.2022.08.004`.
    - *Role in paper:* Source of the 30× phased human germline variants (`Rare AC=2–5 non-CpG`) revealing a sequence-level minor-groove-in rotational signal via map-free `A1` where somatic HeLa dyads are null.

---

## 5. Transcription Factor Binding & Nucleosomes

27. **Zhu et al. (2018)** — Zhu, F., Farnung, L., Kaasinen, E., Sahu, B., Yin, Y., Wei, B., Dodonova, S. O., Nitta, K. R., Morgunova, E., Taipale, M., Cramer, P., & Taipale, J. The interaction landscape between transcription factors and the nucleosome. *Nature* **562**, 76–81 (2018). DOI: `10.1038/s41586-018-0549-5`.
    - *Role in paper:* *In vitro* NCAP-SELEX motivation for testing whether pioneer transcription factors display genome-wide rotational periodicity in steady-state *in vivo* ChIP-seq.
28. **Riudavets Puig et al. (2021)** — Riudavets Puig, R., Boddie, P., Khan, A., Castro-Mondragon, J. A., & Mathelier, A. UniBind: maps of high-confidence direct TF-DNA interactions across nine species. *BMC Genomics* **22**, 482 (2021). DOI: `10.1186/s12864-021-07760-6`.
    - *Role in paper:* Source of the 20-TF (201 BED files) human DAMO-refined ChIP-seq binding site panel used to test pioneer vs. non-pioneer rotational phasing (and demonstrating the bound-vs-unbound motif self-periodicity trap).

---

## 6. Spectral Estimation, Genomic Masking & Statistical Methodology

29. **Thomson (1982)** — Thomson, D. J. Spectrum estimation and harmonic analysis. *Proceedings of the IEEE* **70**(9), 1055–1096 (1982). DOI: `10.1109/PROC.1982.12433`.
    - *Role in paper:* Foundation of Slepian discrete prolate spheroidal sequence (`DPSS-0`, `NW = 1.0`) tapering for minimal sidelobe spectral leakage in finite 147-bp windows.
30. **Karimzadeh et al. (2018)** — Karimzadeh, M., Ernst, C., Kundaje, A., & Hoffman, M. M. Umap and Bismap: quantifying genome and methylome mappability. *Nucleic Acids Research* **46**(20), e120 (2018). DOI: `10.1093/nar/gky677`.
    - *Role in paper:* Source of `k = 50` single-read unique mappability tracks enforced across every base of every 147-bp analysis window.
31. **Benson (1999)** — Benson, G. Tandem repeats finder: a program to analyze DNA sequences. *Nucleic Acids Research* **27**(2), 573–580 (1999). DOI: `10.1093/nar/27.2.573`.
    - *Role in paper:* Source of Tandem Repeats Finder (`TRF`) annotations excluded across full 147-bp windows to prevent spurious ~10-bp satellite/minisatellite spectral artifacts.
32. **Li (2018)** *(style reference only; not cited unless relevant)* — Note: Manuscript prose and table architecture follow the linear readability charter in `docs/MANUSCRIPT_PROTOCOL.md` §2.2.
