# M6 independent reference check (Claude half): `manuscript/draft.md`

- **Date:** 2026-12-17
- **Run by:** Claude Fable 5.2 (filed under the protocol's `refcheck_opus.md` name)
- **Target:** `manuscript/draft.md` at commit `b1f9bdb` (references `[1]`–`[51]`, all inline citation contexts, Supplementary Table S7)
- **Independence:** `manuscript/refcheck_neon.md` and `manuscript/archive_v1/` were not opened. `manuscript/draft.md` was not edited.

## 1. Summary

| Check | Result |
|---|---|
| DOIs resolving live (Crossref) | 51 / 51 |
| Retractions or corrections flagged (Crossref, OpenAlex) | 0 |
| Reference entries correct as written | 44 / 51 |
| Reference entries needing an edit | 7: `[15]`, `[23]`, `[32]`, `[38]`, `[39]`, `[40]`, `[41]` |
| Inline attribution problems | 4 must-fix, 5 should-fix (Section 3) |
| GEO accessions in Table S7 that exist and match the cited paper | 16 / 16 |
| Table S7 rows needing an edit | 4 (Section 4) |
| Paywalled papers needing gathering by O.J.R. | 0 (Section 5) |

The four findings that matter most:

1. **`[41]` is not a Pol II stalling paper.** The DOI resolves to Chen, H. et al. (Pugh laboratory), *Genome-wide rotational and translational phasing of nucleosomes with human transcription factors*. It is a Benzonase-seq and ChIP-exo study of transcription factors and nucleosomes. Its only Pol II content is one subsection on promoter-proximal pausing at the +1 nucleosome, which is the class of site the manuscript excludes as underpowered.
2. **`[40]` argues the opposite of what it is cited for.** Gajos et al. (2021) report sequence-induced Pol II pausing; the word "nucleosome" does not occur anywhere in its full text. It supports the manuscript's caveat about intrinsic polymerase sequence preference, not the nucleosome-stalling claim.
3. **`[23]` is no longer a preprint.** It was published as *Molecular Systems Biology* 22(5), 738–765 (2026). The Discussion sentence "currently in preprint" and the Table S7 "(preprint)" label are stale.
4. **The *Drosophila* UV data are from cultured S2 cells.** Section 2.3 calls them "whole-organism" maps from "irradiated embryos". Both the paper `[15]` and GEO `GSE267055` state S2 cells. Only the *C. elegans* data (`[33]`, L1 larvae) are whole-organism.

## 2. Reference verification table

Sources per row: Crossref record (authors, title, journal, volume, issue, pages), PubMed record (volume, issue, pages, PMC ID) and OpenAlex (open-access status, retraction flag). "OK" means every field in the draft entry matches those records. Access column: PMC ID where one exists; otherwise the OpenAlex status.

| Ref | Draft entry | Metadata | Access | Note |
|---|---|---|---|---|
| [1] | Luger 1997, *Nature* 389, 251–260 | OK | Closed | Canonical; cleared |
| [2] | Satchwell 1986, *J Mol Biol* 191(4), 659–675 | OK | Closed | Canonical; cleared |
| [3] | Lowary & Widom 1998, *J Mol Biol* 276(1), 19–42 | OK | Closed | Canonical; cleared |
| [4] | Segal 2006, *Nature* 442, 772–778 | OK | PMC2623244 | See A6 |
| [5] | Kaplan 2009, *Nature* 458, 362–366 | OK | PMC2658732 | |
| [6] | Snyder 2016, *Cell* 164(1–2), 57–68 | OK | PMC4715266 | |
| [7] | Pich 2018, *Cell* 175(4), 1074–1087.e18 | OK | Free at publisher (no PMC) | Abstract supports somatic and germline 10 bp periodicity |
| [8] | Alexandrov 2020, *Nature* 578, 94–101 | OK | PMC7054213 | |
| [9] | Pryciak & Varmus 1992, *Cell* 69(5), 769–780 | OK | Closed | Historical; cleared |
| [10] | Maskell 2015, *Nature* 523, 366–369 | OK | PMC4530500 | Abstract supports integration at SHL ±3.5 |
| [11] | Lesbats 2017, *PNAS* 114(21), 5509–5514 | OK | PMC5448199 | GSE97973 includes cellular and deproteinised-DNA arms |
| [12] | LaFave 2014, *NAR* 42(7), 4257–4269 | OK | PMC3985626 | K562 and HepG2; data under SRA `SRS392021` (see S7-1) |
| [13] | Hu 2017, *PNAS* 114(26), 6758–6763 | OK | PMC5495279 | GM12878 cell versus naked DNA, CPD and (6-4)PP |
| [14] | Elliott 2018, *PLOS Genet* 14(12), e1007849 | OK | PMC6329521 | A375 cellular and naked CPD |
| [15] | Morledge-Hampton 2025, *Genome Res* 35(2), 257–267 | **Edit** | PMC11874968 | Crossref and PubMed give the first author as "Benjamin Morledge-Hampton" with no middle initial; "B. S." is unsupported. Data are S2 cells (A3) |
| [16] | Zheng 2021, *Bioinformatics* 37(16), 2502–2503 | OK | PMC8388032 | |
| [17] | Cristiano 2019, *Nature* 570(7761), 385–389 | OK | PMC6774252 | See A9 on donor count |
| [18] | Jiang 2015, *PNAS* 112(11), E1317–E1325 | OK | PMC4372002 | Abstract confirms 32 healthy controls |
| [19] | Byrska-Bishop 2022, *Cell* 185(18), 3426–3440.e19 | OK | PMC9439720 | |
| [20] | Gaffney 2012, *PLOS Genet* 8(11), e1003036 | OK | PMC3499251 | |
| [21] | Brogaard 2012, *Nature* 486, 496–501 | OK | PMC3786739 | |
| [22] | Voong 2016, *Cell* 167(6), 1555–1570.e15 | OK | PMC5135608 | |
| [23] | Li 2025, *bioRxiv* preprint | **Edit** | Published version is CC BY | Superseded by the journal article (A4) |
| [24] | Zhang 2009, *NSMB* 16(8), 847–852 | OK | PMC2823114 | Loose fit to the sentence; low consequence |
| [25] | Struhl & Segal 2013, *NSMB* 20(3), 267–273 | OK | PMC3740156 | Review; loose fit; low consequence |
| [26] | Xi 2010, *BMC Bioinformatics* 11, 346 | OK | PMC2900280 | See A6 |
| [27] | Sabarinathan 2016, *Nature* 532, 264–267 | OK | Repository copy (no PMC) | Abstract covers nucleosome-embedded DNA; acceptable |
| [28] | Brown 2018, *PLOS Genet* 14(11), e1007823 | OK | PMC6287878 | |
| [29] | Mao 2016, *PNAS* 113(32), 9057–9062 | OK | PMC4987812 | |
| [30] | Pathak 2026, *mBio* 17(4), e00090-26 | OK | PMC13059771 | Europe PMC links GSE279615 to this paper |
| [31] | Wang 2007, *Genome Res* 17(8), 1186–1194 | OK | PMC1933515 | See A7 |
| [32] | Hickman 2025, *Nat Commun* 16, 1219 | **Edit** | PMC11707139 | Article number is 458, not 1219 |
| [33] | Kose 2025, *NAR* 53(20), gkaf1080 | OK | PMC12585911 | L1 larvae; cites GSE280347 |
| [34] | Fire 2006, *Genetics* 173(3), 1259–1273 | OK | PMC1526662 | |
| [35] | Frøkjær-Jensen 2016, *Cell* 166(2), 343–357 | OK | PMC4947018 | |
| [36] | Vihervaara 2017, *Nat Commun* 8, 255 | OK | PMC5557961 | |
| [37] | Aoi 2020, *Mol Cell* 78(2), 261–274.e5 | OK | PMC7402197 | Full text confirms DLD-1 and GSE144786 |
| [38] | Churchman & Weissman 2011, *Nature* 469, 368–373 | **Edit** | PMC3880149 | Title missing. Yeast NET-seq; abstract supports nucleosome-induced pausing |
| [39] | Weber 2014, *Mol Cell* | **Edit** | Free at publisher (no PMC) | Title, volume, pages missing. *Drosophila*; abstract supports gene-body stalling at entry site and dyad |
| [40] | Gajos 2021, *NAR* | **Edit** | PMC8096220 | Title, authors, volume, pages missing. Misattributed (A2) |
| [41] | Chen 2026, *Mol Cell* | **Edit** | PMC13336310 | Title, authors, volume, pages missing. Misattributed (A1) |
| [42] | Karimzadeh 2018, *NAR* 46(20), e120 | OK | PMC6237805 | |
| [43] | Benson 1999, *NAR* 27(2), 573–580 | OK | PMC148217 | |
| [44] | Thomson 1982, *Proc IEEE* 70(9), 1055–1096 | OK | Closed | Standard methods citation; cleared |
| [45] | DerSimonian & Laird 1986, *Control Clin Trials* 7(3), 177–188 | OK | Closed | Standard methods citation; cleared |
| [46] | Riudavets Puig 2021, *BMC Genomics* 22, 482 | OK | PMC8236138 | |
| [47] | Zhu 2018, *Nature* 562, 76–81 | OK | PMC6173309 | See A8 |
| [48] | Zheng 2020, *NAR* 48(20), 11706–11720 | OK | PMC7672459 | |
| [49] | Hu 2015, *Genes Dev* 29(9), 948–960 | OK | PMC4421983 | |
| [50] | Gittens 2019, *Nat Commun* 10, 4846 | OK | PMC6813358 | |
| [51] | Lange 2016, *Cell* 167(3), 695–708.e16 | OK | PMC5117687 | |

### Corrected entries in house format

```
[15] Morledge-Hampton, B., Selvam, K., Chauhan, M., Goodman, A. G., & Wyrick, J. J. (2025). Ultraviolet damage and repair maps in *Drosophila* reveal the impact of domain-specific changes in nucleosome repeat length on repair efficiency. *Genome Research* **35**(2), 257–267. https://doi.org/10.1101/gr.279605.124

[23] Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* **22**(5), 738–765. https://doi.org/10.1038/s44320-026-00192-y

[32] Hickman, A. B. et al. (2025). Activity of the mammalian DNA transposon piggyBat from *Myotis lucifugus* is restricted by its own transposon ends. *Nature Communications* **16**, 458. https://doi.org/10.1038/s41467-024-55784-9

[38] Churchman, L. S., & Weissman, J. S. (2011). Nascent transcript sequencing visualizes transcription at nucleotide resolution. *Nature* **469**, 368–373. https://doi.org/10.1038/nature09652

[39] Weber, C. M., Ramachandran, S., & Henikoff, S. (2014). Nucleosomes are context-specific, H2A.Z-modulated barriers to RNA polymerase. *Molecular Cell* **53**(5), 819–830. https://doi.org/10.1016/j.molcel.2014.02.014

[40] Gajos, M., Jasnovidova, O., van Bömmel, A., Freier, S., Vingron, M., & Mayer, A. (2021). Conserved DNA sequence features underlie pervasive RNA polymerase pausing. *Nucleic Acids Research* **49**(8), 4402–4420. https://doi.org/10.1093/nar/gkab208

[41] Chen, H. et al. (2026). Genome-wide rotational and translational phasing of nucleosomes with human transcription factors. *Molecular Cell* **86**(14), 2722–2738.e28. https://doi.org/10.1016/j.molcel.2026.06.019
```

Published-version details for `[23]`: 11 authors (Li, Unlu, Tu, Voong, Lu, Kendall, Ma, Pui, Tao, J.-P. Wang, X. Wang), PMID 41629637, Crossref publication date 2 February 2026, CC BY licence. GEO `GSE296340` now lists both the preprint and the journal PMID.

Style consistency (optional): *Nature* entries omit the issue number except `[17]`, which gives `570(7761)`. Either add issues throughout or drop it from `[17]`.

## 3. Inline attribution findings

### Must-fix

**A1. `[41]` in "prior map-based reports of nucleosome-associated RNA polymerase II stalling [38–41]" (Section 2.4).**
Chen et al. (2026) introduces Benzonase-seq and an enhanced ChIP-exo to measure rotational and translational nucleosome phasing around transcription factor sites (CTCF, NFIA, FoxA, 40 factor classes). The full text has no PRO-seq or NET-seq analysis of gene-body elongation. It has one subsection, "Subnucleosomal structures associated with Pol II pausing", on promoter-proximal pausing at the +1 nucleosome. That does not support a gene-body elongation claim, and the manuscript itself excludes paused promoter-proximal subsets.
Fix: remove `[41]` from this bracket. The paper is highly relevant elsewhere: it is a 2026 experimental method for human rotational phasing and reports that rotational accessibility at unbound CTCF sites is "encoded by classical dinucleotide periodicities". It belongs in the Introduction or Discussion as recent experimental rotational mapping, and arguably next to the excluded transcription-factor comparators in Supplementary Note 1 §4. If a different Chen et al. 2026 paper was intended, the DOI in the draft is wrong.

**A2. `[40]` in the same bracket.**
Gajos et al. (2021) use nested NET-seq and a pause-detection algorithm and conclude that pausing in human gene bodies is sequence-induced, with determinants conserved from bacteria. "Nucleosome" does not appear in the full text (PMC8096220, 0 matches). It is neither map-based nor a nucleosome-stalling report.
Fix: move `[40]` to the caveat in the same paragraph ("…or excluding intrinsic polymerase DNA-shape preferences extending beyond 7–9 bp [40]"), where it is exactly on point. After A1 and A2 the supporting bracket is `[38, 39]`, which are yeast and *Drosophila* studies. The Abstract phrase "consistent with prior map-based nucleosome-stalling reports" remains supported, but the main-text sentence should say the prior reports are from yeast and *Drosophila*, since no cited study shows it in human cells.

**A3. *Drosophila* data described as whole-organism and embryonic (Section 2.3).**
"transfers directly without retraining to whole-organism UV CPD maps in *Drosophila melanogaster* and *Caenorhabditis elegans*" and "After pairing irradiated embryos or worms against matched naked DNA". `[15]` and all four `GSE267055` samples are *Drosophila* S2 cultured cells (two UV 0 h replicates, one no-UV control, one naked DNA).
Fix: "UV CPD maps in *Drosophila* S2 cells and whole *C. elegans* larvae"; "irradiated S2 cells or L1 larvae". The same error is in the baked-in Fig. 3a legend text recorded in `manuscript/FIGURE_SPEC.md` line 232 ("UV damage in living *D. melanogaster* and *C. elegans*"), so Fig. 3 needs its legend corrected and re-rendered.

**A4. `[23]` is published (Discussion, Table S7, reference list).**
Discussion: "All human physical dyad validations rely on interphase H4S47C cleavage data currently in preprint [23]". This limitation no longer holds. Table S7 labels `GSE296340` "(preprint)".
Fix: replace the reference with the journal version, delete or reword the limitation, and drop "(preprint)" from S7.
Related point for O.J.R., not a citation error: Section 2.1 and Supplementary Note 1 §3 state that the published HeLa dyads carry a silent 1 bp offset. The GEO supplementary files are unchanged since 18 December 2025, so the finding still describes the current deposit. I did not read the journal full text to see whether the coordinate convention is documented there; that is worth one look before the claim is printed against a peer-reviewed paper.

### Should-fix

**A5. `[32]` article number.** *Nature Communications* 16, **458**, not 1219 (Crossref and PubMed agree).

**A6. `[26]` and `[4]` carry the manuscript's own finding (Introduction, "Fourth…").**
"phase-unknown single-window nucleosome calling encounters a narrowband statistical ceiling near random chance once flanking drift is removed [26], meaning informative geometric inference requires pooled multi-locus evidence with calibrated controls [4]". Xi et al. (2010) present NuPoP, a duration hidden Markov model predictor, and report improved sensitivity; they report no such ceiling. Segal et al. (2006) make no claim about pooling or calibrated controls. The ceiling is this manuscript's result (Supplementary Note 1 §2).
Fix: cite `[26]` and `[4]` as examples of single-locus sequence predictors, and attribute the ceiling to this work with a pointer to Supplementary Note 1.

**A7. `[31]` after "HIV-1 remains broadband beneath the narrowband selectivity threshold [30, 31]" (Section 2.2).**
Wang et al. (2007) reported the opposite emphasis: HIV integration sites "periodically distributed on the nucleosome surface, consistent with favored integration into outward-facing DNA major grooves", using computationally predicted nucleosome positions. Table 1 also shows HIV-1 with a significant phase (+179.4°, $p \leq 0.001$) but $R_{\mathrm{nb}} = 1.33$.
Fix: say so directly, for example "HIV-1 shows the previously reported periodic orientation preference [31] but stays below the narrowband selectivity threshold in the HEK293T data of [30]".

**A8. `[47]` cited as a UniBind source (Supplementary Note 1 §4).**
"Twenty direct transcription factor binding maps from UniBind [46, 47]". Zhu et al. (2018) is a nucleosome SELEX study of factor–nucleosome interactions, not a UniBind data source; Table S7 correctly cites only `[46]`.
Fix: cite `[46]` for the maps and use `[47]` for the rationale (factors with reported nucleosome positional preferences).

**A9. Cristiano donor count (Section 2.3, Table S5).**
The draft uses 246 Cristiano donors plus 32 Jiang donors. Jiang's 32 healthy controls are confirmed. Cristiano et al. report 245 healthy individuals (30 pilot plus 215). The extra donor may be a FinaleDB metadata difference, which would be fine; this needs a one-line check against the FinaleDB manifest rather than a citation change.

### Checked and sound

`[1–4]` helical repeat; `[6, 16–18]` cell-free DNA; `[7, 19]` inherited variation; `[9–12]` retroviral integration; `[10]` SHL ±3.5 docking; `[11]` paired naked-DNA PFV; `[13, 14]` human CPD with naked controls; `[20]`, `[21–23]` MNase and H4S47C mapping; `[27–29]` mutation and damage periodicity; `[33]` whole-organism *C. elegans* with unirradiated and naked controls; `[34, 35]` PATC; `[36, 37]` four PRO-seq libraries from two laboratories; `[42]`, `[43]`, `[45]` methods; `[48–51]` excluded comparators.

## 4. Supplementary Table S7 accession check

All 16 GEO series exist, are public, and match the cited paper (GEO series record; PubMed link on the record, or Europe PMC accession search where GEO has no link).

| Accession | GEO title (abridged) | Organism | Linked paper | Matches |
|---|---|---|---|---|
| GSE82127 | Chemical mapping, mouse ES cells | Mouse | PMID 27889238 | [22] yes |
| GSE296340 | Interphase and metaphase chromosomes [ChemMap], HeLa S3 | Human | PMID 41292707 and 41629637 | [23] yes; now published |
| GSE36979 | MNase-seq, 7 lymphoblastoid lines | Human | PMID 23166509 | [20] yes |
| GSE97973 | Spumavirus GAG tethering; cellular and deproteinised DNA | Human | PMID 28490494 | [11] yes |
| GSE245531 | piggyBat transposition, HCT116 | Human | PMID 39774116 | [32] yes |
| GSE279615 | HIV-1 integration, HEK293T WT, SET2D KO, MLL1 KO | Human | none on GEO; Europe PMC links to mBio 2026 | [30] yes |
| GSE119249 | A375 CPD-seq, cellular, naked, control | Human | PMID 30586386 | [14] yes |
| GSE98025 | HS-Damage-seq, NHF1 time course; GM12878 cell versus naked | Human | PMID 28607063 | [13] yes |
| GSE267055 | CPD-seq, **S2 cells** and naked DNA | *Drosophila* | none on GEO; Europe PMC links to Genome Res 2025 | [15] yes |
| GSE280347 | Damage-seq, L1 larvae, naked and no-UV | *C. elegans* | PMID 41189058 | [33] yes |
| GSE89230 | PRO-seq K562, NHS and HS30 | Human | PMID 28811569 | [36] yes |
| GSE144786 | NELF degron, DLD-1 PRO-seq | Human | PMID 32155413 | [37] yes |
| GSE133379 | G4P ChIP-seq | Human, mouse, chicken | PMID 33045726 | [48] yes |
| GSE67941 | XR-seq | Human | PMID 25934506 | [49] yes |
| GSE136943 | CC-seq Top2, RPE-1 | Human | PMID 31649282 | [50] yes |
| GSE84689 | SPO11-oligo maps | Mouse | PMID 27745971 | [51] yes |

Row edits:

- **S7-1. MLV has no accession.** The retroviral row lists `GSE97973 / K562 / GSE245531 / GSE279615`; "K562" is a cell line. LaFave et al. give SRA accession `SRS392021`. `docs/DATASET_CATALOG.md` records that the BED actually used came from the `retrogenomics/Sultana2019` GitHub mirror, lifted from hg19 to hg38. S7 should give `SRS392021` and state that provenance.
- **S7-2. `GSE296340` "(preprint)"** should be removed (A4).
- **S7-3. Human UV row.** "Cellular CPD passes; naked (6-4) flat" combines two sources. `GSE119249` `[14]` is CPD only (A375). The naked (6-4)PP data can only come from `GSE98025` `[13]` (GM12878). Table 1 likewise places "naked (6-4)PP flat" in the A375 row. State the cell line for the (6-4)PP arm.
- **S7-4. HIV-1 accession completeness.** Repository notes (`LAB_NOTEBOOK.md`, `docs/DATASET_CATALOG.md`) stage both `GSE264152` and `GSE279615` for HIV-1. I did not trace which the reported "HIV-1 293T WT" arm used. If any reported number came from `GSE264152`, it needs its own accession and reference.

Non-GEO sources (PCAWG/ICGC, FinaleDB, 1000 Genomes, UniBind) carry no accession identifier in S7. This is acceptable, though a release identifier or URL for each would make the table self-sufficient.

## 5. Paywall triage list

**No paper needs gathering by O.J.R.**

Six references are closed access with no free full text: `[1]`, `[2]`, `[3]`, `[9]`, `[44]`, `[45]`. All are cleared as standard, field-obvious background or standard methods citations; no exact number or method in the manuscript depends on an unread passage of any of them.

Three have no PMC copy but are free to read: `[7]` and `[39]` (publisher open archive) and `[27]` (repository copy). The four Pol II references and all 2025–2026 references have PMC full text, which is what A1 and A2 are based on.

## 6. Post-M6 convergence fix list

Must-fix before M6.5:

1. Remove `[41]` from the Pol II stalling bracket; re-home it as recent experimental rotational-phasing work or drop it (A1).
2. Move `[40]` to the intrinsic-sequence-preference caveat; state that prior nucleosome-stalling reports `[38, 39]` are from yeast and *Drosophila* (A2).
3. Correct "whole-organism" and "embryos" for *Drosophila* to S2 cells in Section 2.3, and correct and re-render the Fig. 3a baked-in legend (A3).
4. Replace `[23]` with the *Molecular Systems Biology* article; reword the Discussion limitation; remove "(preprint)" from S7 (A4, S7-2).
5. Complete `[38]`–`[41]` and remove the four "Verify … in Stage M6" placeholders from the reference list (Section 2).
6. Correct `[32]` to article number 458 (A5).

Should-fix:

7. Reword the Introduction "Fourth" sentence so the ceiling is attributed to this work (A6).
8. Reword the HIV-1 sentence to acknowledge the periodicity reported in `[31]` (A7).
9. Separate `[47]` from the UniBind source citation (A8).
10. Give MLV its SRA accession and mirror provenance in S7 (S7-1).
11. Name the cell line for the naked (6-4)PP arm in Table 1 and S7 (S7-3).
12. Drop the unsupported middle initial in `[15]`.

Optional checks:

13. Confirm 246 versus 245 Cristiano healthy donors against the FinaleDB manifest (A9).
14. Confirm which HIV-1 accession the reported arm used (S7-4).
15. Make *Nature* issue numbers consistent.
16. Look at the journal version of `[23]` for any stated dyad coordinate convention before printing the 1 bp offset claim (A4).

## 7. Scope and limits

Read: `manuscript/draft.md` in full; the M6 row and §2.4 Rule 4 of `docs/MANUSCRIPT_PROTOCOL.md` (not the rest of that file); keyword-search hits only in `manuscript/FIGURE_SPEC.md`, `manuscript/outline.md`, `manuscript/references_seed.md`, `LAB_NOTEBOOK.md`, `docs/DATASET_CATALOG.md` and `docs/SANDBOX_DATA_AND_THEORY_PLAN.md`.

Not read: `manuscript/refcheck_neon.md`, `manuscript/archive_v1/`, pipeline code, result JSONs, figures.

External evidence: Crossref and PubMed records for all 51; OpenAlex access status for all 51 (not individually click-tested); PubMed abstracts for 20 references; PMC full-text keyword searches for `[12]`, `[15]`, `[17]`, `[18]`, `[33]`, `[37]`, `[40]`, `[41]`; GEO series records for all 16 accessions and sample lists for three. Full texts were searched for specific terms, not read end to end. The PMC record for `[30]` returned only the abstract, so its link to `GSE279615` rests on the Europe PMC accession index and matching authors. The journal version of `[23]` was verified by metadata only.
