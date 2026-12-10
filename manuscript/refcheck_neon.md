# Mode C `M6` Independent Reference Verification Report — Gemini Neon (`refcheck_neon.md`)

**Target Manuscript:** `manuscript/draft.md` (Section 7 References: 31 entries; 14 GEO accessions + 3 FinaleDB sample IDs)  
**Verifier:** Independent Gemini Neon Verification Subagent (clean context)  
**Verification Sources:** Direct CrossRef REST API (`api.crossref.org`), NCBI PubMed E-utilities (`esearch`/`esummary`/`efetch`), NCBI PMC ID Converter API (`pmc.ncbi.nlm.nih.gov/tools/idconv`), NCBI GEO SOFT API (`ncbi.nlm.nih.gov/geo/query/acc.cgi`), OpenAlex OA API (`api.openalex.org`), and independent web search (`search_web`).  
**Scope Rule:** Read-only verification; `manuscript/draft.md`, `figures/`, and all code/results files were left untouched.

---

## 1. Executive Summary

| Audit Dimension | Result |
| :--- | :--- |
| **Existence & DOI resolution** | **31 / 31** references exist and resolve cleanly on CrossRef (0 fabricated, 0 broken DOIs). |
| **In-text ↔ Bibliography parity** | **31 / 31** exact 1-to-1 bidirectional match (every Section 7 entry is cited in text/tables; every in-text citation appears in Section 7). |
| **Exact bibliographic metadata** | **28 / 31** clean as written; **3 updates required** (1 peer-reviewed journal upgrade for `Li et al., 2025 → 2026`, 2 missing volume/article numbers for `Hickman et al., 2025` and `Pathak et al., 2026`). |
| **GEO & database accessions** | **14 / 14** GEO accessions verified active and matched directly on NCBI GEO (`GSE82127`, `GSE296340`, `GSE97973`, `GSM2584468`, `GSE119249`, `GSE98025`, `GSE136943`, `GSE84689`, `GSE71378`, `GSE245531`, `GSE264152`, `GSE279615`, `GSE36063`, `GSE36979`). |
| **In-text attribution accuracy** | **`Wang et al. (2007)` VERIFIED ACCURATE** (verbatim PMC confirmation); **`SBS17a/b` wording VERIFIED ACCURATE**; **1 dangling citation caught** (`Snyder et al., 2016` at Intro L15 where cfDNA is not mentioned in that sentence) + 2 minor precision notes. |
| **Paywall Triage (`M6`)** | **28 / 31** Open Access (26 in PMC + 2 Open Archive/Green OA); **3 / 31** paywalled low-consequence canonical background citations (`Luger 1997`, `Satchwell 1986`, `Thomson 1982`); **0 (`None`)** important paywalled papers requiring O.J.R. gathering. |

---

## 2. Actionable Fixes & Recommendations (Prioritized)

### 2.1 Bibliographic Metadata Fixes (3 Entries)

1. **[HIGH — Upgrade Preprint to Published Peer-Reviewed Article] Ref #15 — `Li, K. et al. (2025)` → `Li, K. et al. (2026)` (`draft.md` L17, L35, L86, L225, L492):**
   - **Finding:** GEO `GSE296340` now links **two** PubMed records: the November 2025 *bioRxiv* preprint (`PMID 41292707`, `PMC12642524`, `doi:10.1101/2025.11.11.687715`) **and** the peer-reviewed journal publication in ***Molecular Systems Biology*** (May 2026; `PMID 41629637`, Open Access `PMC13144420`, verified on CrossRef).
   - **Exact replacement entry (L225):**
     > `Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* 22(5), 738–765. doi:10.1038/s44320-026-00192-y`
   - **In-text & table updates:** Update `Li et al., 2025` → `Li et al., 2026` at L17 and L35, and remove the now-outdated "preprint" / "preprint-stage" caveats at L35 ("preprint human HeLa chemical dyad map"), L86 ("Our human physical reference (GSE296340) is currently a preprint-stage HeLa chemical map"), and Table S6 L492 (`preprint`). *(Note: the −1 bp export-offset finding on the public `GSE296340` file remains completely unaffected, as the GEO accession is unchanged.)*

2. **[MEDIUM — Missing Article Number] Ref #9 — `Hickman, A. B. et al. (2025)` (`draft.md` L219):**
   - **Current:** `*Nature Communications* 16. doi:10.1038/s41467-024-55784-9`
   - **Exact verified metadata (CrossRef / PubMed `PMID 39774116`):** Volume `16`, Article number **`458`**.
   - **Fix:** `*Nature Communications* 16, 458. doi:10.1038/s41467-024-55784-9`

3. **[MEDIUM — Missing Volume, Issue & Article Number] Ref #19 — `Pathak, R. et al. (2026)` (`draft.md` L229):**
   - **Current:** `*mBio*. doi:10.1128/mbio.00090-26`
   - **Exact verified metadata (CrossRef / PubMed `PMID 41778782`, April 2026):** Volume **`17`**, Issue **`4`**, Article number **`e00090-26`**.
   - **Fix:** `*mBio* 17(4), e00090-26. doi:10.1128/mbio.00090-26`

### 2.2 In-Text Attribution Verdicts (including `M5-7` Priority Flags)

1. **[NEW CATCH — MEDIUM] Dangling `Snyder et al., 2016` citation at Introduction L15:**
   - **Text (`draft.md` L15):** *"That periodic accessibility leaves opposite-phase footprints across diverse biological processes: ultraviolet photolesions and melanoma mutations concentrate where the minor groove faces outward—modulated jointly by lesion formation and nucleotide excision repair accessibility—whereas proposed oxidative or 5-fluorouracil-associated mutations (SBS17a/b) and retroviral integrations concentrate half a turn away where the minor groove faces inward (Wang et al., 2007; Mao et al., 2016; Sabarinathan et al., 2016; Pich et al., 2018; Brown et al., 2018; Snyder et al., 2016)."*
   - **Problem:** `Snyder et al. (2016)` (*Cell* 164, 57–68) establishes nucleosome footprints and ~10.4-bp periodicity in **plasma cell-free DNA (cfDNA) fragmentation**, which is mentioned in the Abstract (L5) and Results (§2.4), but **is omitted from this sentence in L15**, leaving `Snyder et al., 2016` unsupported by the preceding clauses.
   - **Fix:** Either add *"and apoptotic plasma cell-free DNA cleavage"* to the outward-facing clause of L15 (making the sentence cleanly cover all four biological systems studied), or drop `Snyder et al., 2016` from L15 (it remains cited at §2.2 L48, §2.4 L68, Methods §4.7 L148, and Table S6 L500).

2. **[`M5-7` PRIORITY CHECK 1 — VERIFIED ACCURATE] `Wang et al. (2007)` at Introduction L15:**
   - **Verdict:** **ACCURATE — keep `Wang et al. (2007)`.** Contrary to the concern that Wang et al. (2007) was solely a genomic-feature / chromatin-accessibility study, direct inspection of the PMC full text (`PMC1933515`, *Genome Research* 17(8):1186–1194) confirms that Wang et al. (2007) explicitly analyzed 40,569 HIV-1 integration sites against nucleosome positions and reported:
     > *"Computational prediction of nucleosome positions in target DNA indicated that integration sites are periodically distributed on the nucleosome surface, consistent with favored integration into outward-facing DNA major grooves in chromatin."*
   - Because on nucleosome-wrapped B-DNA an **outward-facing major groove** lies at the exact same rotational coordinate as an **inward-facing minor groove** (half a ~10.3-bp helical turn from the outward-facing minor groove), `Wang et al. (2007)` directly supports genome-wide ~10-bp rotational phasing of retroviral integration at the minor-groove-in phase.
   - **Optional enhancement (non-blocking):** To make the groove-phase equivalence explicit for structural-biology readers, optionally phrase the clause as *"where the minor groove faces inward (and the major groove faces outward)"* and optionally pair `Wang et al., 2007` with `Maskell et al., 2015` (already in the bibliography at Ref #18) or `Pruss et al., 1994` (*PNAS* 91(13), 5913–5917, `doi:10.1073/pnas.91.13.5913`, which established outward-facing major-groove integration on nucleosome cores *in vitro*). Replacing `Wang et al. (2007)` is **not** necessary.

3. **[`M5-7` PRIORITY CHECK 2 — VERIFIED ACCURATE] `SBS17a/b` etiology (`Alexandrov et al., 2020`; `Pich et al., 2018`) at Introduction L15:**
   - **Verdict:** **100% ACCURATE.** In `Alexandrov et al. (2020)` (*Nature* 578, 94–101, `PMC7054213`) and COSMIC v3, SBS17a and SBS17b have unknown/cryptic official etiology, with proposed associations to endogenous oxidative DNA damage (e.g., oxidized nucleotide pools / gastric acid reflux in Barrett's esophagus and gastroesophageal adenocarcinoma) and 5-fluorouracil (5-FU) chemotherapy (especially SBS17b). `Pich et al. (2018)` (*Cell* 175(4), 1074–1087.e18) directly showed strong ~10-bp rotational periodicity for SBS17 peaking where the DNA minor groove faces inward, antiphase to UV melanoma mutations. The updated wording *"proposed oxidative or 5-fluorouracil-associated mutations (SBS17a/b)"* is accurate and appropriately hedged.

4. **[LOW — Optional Precision Notes (Non-Blocking)]:**
   - **`Sabarinathan et al. (2016)` at Intro L15:** Verified that Sabarinathan et al. (2016) (*Nature* 532, 264–267) established impaired NER at transcription factor binding sites and nucleosome-embedded DNA (supporting the clause *"modulated jointly by lesion formation and nucleotide excision repair accessibility"*), while 10-bp minor-groove rotational phasing of UV lesions/melanoma mutations was established by `Mao et al. (2016)`, `Brown et al. (2018)`, and `Pich et al. (2018)`. Acceptable as cited in the combined cluster; optionally place `(Sabarinathan et al., 2016)` directly inside the NER-accessibility parenthetical if tightening attributions.
   - **`Luger et al. (1997)` at Intro L15:** Canonical textbook citation for the nucleosome core particle (~1.65 superhelical turns). Strictly, the 1997 crystal structure resolved 146 bp (with the 147-bp core resolved later by Richmond & Davey 2003); citing `Luger et al., 1997` for the standard 147-bp nucleosome core particle is universal practice and completely acceptable.
   - **`Gaffney et al. (2012)` at Discussion L86:** Confirmed exact match for the human lymphoblastoid MNase-seq nucleosome map (`GSE36979`). Optionally add the accession (`GSE36979; Gaffney et al., 2012`) for uniformity with other datasets.
   - **Exploratory negative-control rows in Table S3 Part B (L384–386):** `CEPH paternal/maternal DNMs` and `denovo-db WGS DNMs` appear only as exploratory null rows in Supplementary Table S3 Part B without formal references or Table S6 entries; optionally add a brief source note in Table S3 if full provenance for exploratory nulls is desired.

---

## 3. Reference-by-Reference Verification Ledger (All 31 Entries)

| # | Citation in `draft.md` | Verified CrossRef / PubMed Metadata | PMID / PMCID | OA / Access | In-Text Attribution & Verdict |
| :-: | :--- | :--- | :--- | :---: | :--- |
| 1 | Alexandrov, L. B. et al. (2020). *Nature* 578, 94–101. `10.1038/s41586-020-1943-3` | Exact match (Vol. 578, Issue 7793, pp. 94–101, 2020; 1,385 authors). | `32025018` / `PMC7054213` | **OA (PMC)** | **PASS.** Accurately cited for PCAWG + non-PCAWG somatic WGS cohorts & COSMIC mutational signatures (§2.2, §4.7, Table S6). |
| 2 | Benson, G. (1999). *Nucleic Acids Research* 27(2), 573–580. `10.1093/nar/27.2.573` | Exact match (Vol. 27, Issue 2, pp. 573–580, 1999). | `9862982` / `PMC148217` | **OA (PMC)** | **PASS.** Accurately cited for Tandem Repeats Finder (§4.2). |
| 3 | Brogaard, K., Xi, L., Wang, J.-P. & Widom, J. (2012). *Nature* 486, 496–501. `10.1038/nature11142` | Exact match (Vol. 486, Issue 7404, pp. 496–501, 2012; 4 authors exact). | `22722846` / `PMC3786739` | **OA (PMC)** | **PASS.** Accurately cited for yeast H4S47C chemical dyad mapping (`GSE36063`, §1, §4.6). |
| 4 | Brown, A. J., Mao, P., Smerdon, M. J., Wyrick, J. J. & Roberts, S. A. (2018). *PLOS Genetics* 14(11), e1007823. `10.1371/journal.pgen.1007823` | Exact match (Vol. 14, Issue 11, e1007823, 2018; 5 authors exact). | `30485262` / `PMC6287878` | **OA (PMC)** | **PASS.** Accurately cited for ~10-bp outward-facing minor-groove melanoma UV mutation periodicity & CPD/NER modulation (§1). |
| 5 | Byrska-Bishop, M. et al. (2022). *Cell* 185(18), 3426–3440.e19. `10.1016/j.cell.2022.08.004` | Exact match (Vol. 185, Issue 18, pp. 3426–3440.e19, 2022). | `36055201` / `PMC9439720` | **OA (PMC)** | **PASS.** Accurately cited for NYGC 30× high-coverage phased 1000 Genomes Project cohort (§2.4, Table S6). |
| 6 | Elliott, K. et al. (2018). *PLOS Genetics* 14(12), e1007849. `10.1371/journal.pgen.1007849` | Exact match (Vol. 14, Issue 12, e1007849, 2018; 8 authors). | `30586386` / `PMC6329521` | **OA (PMC)** | **PASS.** Accurately cited for A375 cellular & naked DNA UV CPD-seq (`GSE119249`, §2.3, Table S6). |
| 7 | Gaffney, D. J. et al. (2012). *PLOS Genetics* 8(11), e1003036. `10.1371/journal.pgen.1003036` | Exact match (Vol. 8, Issue 11, e1003036, 2012; 9 authors). | `23166509` / `PMC3499251` | **OA (PMC)** | **PASS.** Confirmed human lymphoblastoid MNase-seq nucleosome map (`GSE36979`, §3). |
| 8 | Gittens, W. H. et al. (2019). *Nature Communications* 10, 4846. `10.1038/s41467-019-12802-5` | Exact match (Vol. 10, Article 4846, 2019; 6 authors). | `31649282` / `PMC6813358` | **OA (PMC)** | **PASS.** Accurately cited for RPE-1 etoposide TOP2 CC-seq (`GSE136943`, §2.5). |
| 9 | Hickman, A. B. et al. (2025). *Nature Communications* 16. `10.1038/s41467-024-55784-9` | **FIX NEEDED:** Title/year/DOI exact, but **missing article number `458`** (Vol. 16, Issue 1, Article 458, Jan 2025; 14 authors). | `39774116` / `PMC11707139` | **OA (PMC)** | **METADATA FIX.** Attribution accurate for mammalian piggyBat transposon in HCT116 (`GSE245531`, §2.3). |
| 10 | Hu, J., Adebali, O., Adar, S. & Sancar, A. (2017). *PNAS* 114(26), 6758–6763. `10.1073/pnas.1706522114` | Exact match (Vol. 114, Issue 26, pp. 6758–6763, 2017; 4 authors exact). | `28607063` / `PMC5495279` | **OA (PMC)** | **PASS.** Accurately cited for GM12878 & NHF1 HS-Damage-seq UV CPDs and (6-4)PPs (`GSE98025`, §2.3, Table S6). |
| 11 | Karimzadeh, M., Ernst, C., Kundaje, A. & Hoffman, M. M. (2018). *Nucleic Acids Research* 46(20), e120. `10.1093/nar/gky677` | Exact match (verified on PubMed `PMID 30169659` & OUP: Vol. 46, Issue 20, e120, Nov 2018; 4 authors exact). | `30169659` / `PMC6237805` | **OA (PMC)** | **PASS.** Accurately cited for Umap *k*50 mappability (§4.2). |
| 12 | LaFave, M. C. et al. (2014). *Nucleic Acids Research* 42(7), 4257–4269. `10.1093/nar/gkt1399` | Exact match (Vol. 42, Issue 7, pp. 4257–4269, 2014; 6 authors). | `24464997` / `PMC3985626` | **OA (PMC)** | **PASS.** Accurately cited for MLV integration sites in K562 cells (§2.3, Table S6). |
| 13 | Lange, J. et al. (2016). *Cell* 167(3), 695–708.e16. `10.1016/j.cell.2016.09.035` | Exact match (Vol. 167, Issue 3, pp. 695–708.e16, 2016; 9 authors). | `27745971` / `PMC5117687` | **OA (PMC)** | **PASS.** Accurately cited for mouse meiotic SPO11 DSB maps (`GSE84689`, §2.5). |
| 14 | Lesbats, P. et al. (2017). *PNAS* 114(21), 5509–5514. `10.1073/pnas.1621159114` | Exact match (Vol. 114, Issue 21, pp. 5509–5514, 2017; 8 authors). | `28490494` / `PMC5448199` | **OA (PMC)** | **PASS.** Accurately cited for cellular PFV integration & naked *in vitro* control (`GSE97973`, `GSM2584468`, §2.3, Table S6). |
| 15 | Li, K. et al. (2025). *bioRxiv* preprint. `10.1101/2025.11.11.687715` | **UPGRADE NEEDED:** Preprint is real (`PMID 41292707`), **now published peer-reviewed in *Molecular Systems Biology* 22(5), 738–765 (May 2026), `doi:10.1038/s44320-026-00192-y`** (`PMID 41629637`, `PMC13144420`; 11 authors). | `41292707` / `PMC12642524` → **`41629637` / `PMC13144420`** | **OA (PMC)** | **UPGRADE TO 2026 JOURNAL.** Attribution for HeLa H4S47C chemical dyads (`GSE296340`) accurate; remove "preprint-stage" caveats at L35, L86, L492. |
| 16 | Luger, K., Mäder, A. W., Richmond, R. K., Sargent, D. F. & Richmond, T. J. (1997). *Nature* 389, 251–260. `10.1038/38444` | Exact match (Vol. 389, Issue 6648, pp. 251–260, 1997; 5 authors exact). | `9305837` / — | Paywalled (Low-consequence) | **PASS.** Canonical textbook nucleosome core particle citation (§1; minor FYI: 1997 structure used 146 bp). |
| 17 | Mao, P., Smerdon, M. J., Roberts, S. A. & Wyrick, J. J. (2016). *PNAS* 113(32), 9057–9062. `10.1073/pnas.1606667113` | Exact match (Vol. 113, Issue 32, pp. 9057–9062, 2016; 4 authors exact). | `27457959` / `PMC4987812` | **OA (PMC)** | **PASS.** Accurately cited for ~10-bp rotational UV CPD formation & NER modulation on nucleosomes (§1). |
| 18 | Maskell, D. P. et al. (2015). *Nature* 523, 366–369. `10.1038/nature14495` | Exact match (Vol. 523, Issue 7560, pp. 366–369, 2015; 10 authors). | `26061770` / `PMC4530500` | **OA (PMC)** | **PASS.** Accurately cited for cryo-EM PFV intasome docking at H2A–H2B acidic patch & SHL ±3.5 (§2.3). |
| 19 | Pathak, R. et al. (2026). *mBio*. `10.1128/mbio.00090-26` | **FIX NEEDED:** Published peer-reviewed in *mBio* (April 2026); **missing `17(4), e00090-26`** (15 authors). | `41778782` / `PMC13059771` | **OA (PMC)** | **METADATA FIX.** Attribution accurate for HEK293T WT & SETD2-KO HIV-1 integration (`GSE279615`, §2.5). |
| 20 | Pich, O. et al. (2018). *Cell* 175(4), 1074–1087.e18. `10.1016/j.cell.2018.10.004` | Exact match (Vol. 175, Issue 4, pp. 1074–1087.e18, 2018; 6 authors). | `30388444` / — | **OA (Cell Open Archive)** | **PASS.** Accurately cited for opposite-phase minor-groove somatic (UV vs. SBS17) & germline mutation periodicity (§1). |
| 21 | Riudavets Puig, R. et al. (2021). *BMC Genomics* 22, 482. `10.1186/s12864-021-07760-6` | Exact match (Vol. 22, Article 482, 2021; 5 authors; PubMed indexes `Riudavets Puig R`). | `34174819` / `PMC8236138` | **OA (PMC)** | **PASS.** Accurately cited for UniBind 2021 direct TF–DNA Robust DAMO binding maps (§2.5). |
| 22 | Sabarinathan, R., Mularoni, L., Deu-Pons, J., Gonzalez-Perez, A. & López-Bigas, N. (2016). *Nature* 532, 264–267. `10.1038/nature17661` | Exact match (Vol. 532, Issue 7598, pp. 264–267, 2016; 5 authors exact). | `27075101` / — | **OA (Green, UPF repo)** | **PASS (minor nuance).** Accurately supports NER impairment on nucleosome/TF-bound DNA (§1); note rotational 10-bp phasing itself is from Mao 2016/Brown 2018/Pich 2018. |
| 23 | Satchwell, S. C., Drew, H. R. & Travers, A. A. (1986). *J. Mol. Biol.* 191(4), 659–675. `10.1016/0022-2836(86)90452-3` | Exact match (Vol. 191, Issue 4, pp. 659–675, 1986; 3 authors exact). | `3795296` / — | Paywalled (Low-consequence) | **PASS.** Canonical textbook citation for ~10-bp AA/TT/TA (WW) vs. GC (SS) nucleosome periodicities (§1). |
| 24 | Segal, E. et al. (2006). *Nature* 442, 772–778. `10.1038/nature04979` | Exact match (Vol. 442, Issue 7104, pp. 772–778, 2006; 8 authors). | `16862119` / `PMC2623244` | **OA (PMC)** | **PASS.** Accurately cited for ~10-bp rotational sequence oscillation / nucleosome positioning code (§1). |
| 25 | Snyder, M. W., Kircher, M., Hill, A. J., Daza, R. M. & Shendure, J. (2016). *Cell* 164(1–2), 57–68. `10.1016/j.cell.2015.11.050` | Exact match (Vol. 164, Issue 1–2, pp. 57–68, 2016; title word `informs` verified exact on CrossRef & PubMed; 5 authors exact). | `26771485` / `PMC4715266` | **OA (PMC)** | **ATTRIBUTION FIX AT L15.** Accurate at §2.2, §2.4, §4.7, Table S6 (`GSE71378`, IH02/IH01/BH01), **but dangling at Intro L15** where cfDNA/fragmentation is not mentioned in that sentence. |
| 26 | Thomson, D. J. (1982). *Proceedings of the IEEE* 70(9), 1055–1096. `10.1109/PROC.1982.12433` | Exact match (Vol. 70, Issue 9, pp. 1055–1096, 1982). | — / — | Paywalled (Low-consequence) | **PASS.** Canonical multitaper Slepian DPSS spectral estimation citation (§4.3). |
| 27 | Voong, L. N. et al. (2016). *Cell* 167(6), 1555–1570.e15. `10.1016/j.cell.2016.10.049` | Exact match (Vol. 167, Issue 6, pp. 1555–1570.e15, 2016; 6 authors). | `27889238` / `PMC5135608` | **OA (PMC)** | **PASS.** Accurately cited for mouse ESC H4S47C chemical dyad mapping (`GSE82127`, §1, §2.1, §4.3). |
| 28 | Wang, G. P., Ciuffi, A., Leipzig, J., Berry, C. C. & Bushman, F. D. (2007). *Genome Research* 17(8), 1186–1194. `10.1101/gr.6286907` | Exact match (Vol. 17, Issue 8, pp. 1186–1194, 2007; 5 authors exact). | `17545577` / `PMC1933515` | **OA (PMC)** | **PASS (`M5-7` RESOLVED).** Verbatim PMC text confirms periodic nucleosome-surface HIV integration favoring outward-facing major grooves (= inward-facing minor grooves). |
| 29 | Xi, L. et al. (2010). *BMC Bioinformatics* 11, 346. `10.1186/1471-2105-11-346` | Exact match (Vol. 11, Article 346, 2010; 6 authors). | `20576140` / `PMC2900280` | **OA (PMC)** | **PASS.** Accurately cited for NuPoP duration HMM / aligned first-order Markov nucleosome baseline (§4.6, Table 2). |
| 30 | Zheng, H., Zhu, M. S. & Liu, Y. (2021). *Bioinformatics* 37(16), 2502–2503. `10.1093/bioinformatics/btaa999` | Exact match (Vol. 37, Issue 16, pp. 2502–2503, 2021; 3 authors exact). | `33258919` / `PMC8388032` | **OA (PMC)** | **PASS.** Accurately cited for FinaleDB cfDNA database (§2.4, §4.7). |
| 31 | Zhu, F. et al. (2018). *Nature* 562, 76–81. `10.1038/s41586-018-0549-5` | Exact match (Vol. 562, Issue 7725, pp. 76–81, 2018; 12 authors). | `30250250` / `PMC6173309` | **OA (PMC)** | **PASS.** Accurately cited for NCAP-SELEX transcription factor–nucleosome interaction landscape motivating the 20-TF pioneer panel (§2.5). |

---

## 4. Dataset & Accession Verification Ledger (14 / 14 Verified on NCBI GEO)

All 14 GEO accessions were queried directly via NCBI GEO SOFT (`acc.cgi?targ=self&view=brief&form=text`):

| Accession | Official NCBI GEO Title / Status | Linked PMID(s) on GEO | Match to `draft.md` |
| :--- | :--- | :--- | :--- |
| `GSE82127` | *Chemical Mapping Reveals Novel Features of The Nucleosome Landscape in Mouse Embryonic Stem Cells* (Public Nov 23, 2016) | `27889238` (Voong et al., 2016) | **Exact match** (mouse ESC H4S47C dyads). |
| `GSE296340` | *Differential nucleosome organization in human interphase and metaphase chromosomes [ChemMap]* (Public Dec 17, 2025) | `41292707` (bioRxiv 2025) & **`41629637`** (*Mol Syst Biol* 2026) | **Exact match** (HeLa H4S47C dyads; update status from preprint → peer-reviewed). |
| `GSE97973` | *Structural basis for spumavirus GAG tethering to chromatin* (Public May 10, 2017) | `28490494` (Lesbats et al., 2017) | **Exact match** (PFV/SFV cellular & *in vitro* integration). |
| `GSM2584468` | Sample in `GSE97973`: **`PFV intasome in vitro control`** (`Homo sapiens`, Public May 10, 2017) | (Series `GSE97973`) | **Exact match** (PFV naked human DNA control). |
| `GSE119249` | *Elevated pyrimidine dimer formation at distinct genomic bases underlies promoter mutation hotspots in UV-exposed cancers* (Public Dec 3, 2018) | `30586386` (Elliott et al., 2018) | **Exact match** (A375 cellular & naked UV CPD-seq). |
| `GSE98025` | *Dynamic Maps of UV Damage Formation and Repair for the Human Genome* (Public Jun 27, 2017) | `28607063` (Hu et al., 2017) | **Exact match** (GM12878 & NHF1 UV CPD and (6-4)PP HS-Damage-seq). |
| `GSE136943` | *Nucleotide resolution mapping of Top2-linked DNA breaks in the human genome* (Public Sep 28, 2019) | `31649282` (Gittens et al., 2019) | **Exact match** (RPE-1 TOP2 CC-seq). |
| `GSE84689` | *The landscape of mouse meiotic double-strand break formation, processing and repair* (Public Aug 13, 2016) | `27745971` (Lange et al., 2016) | **Exact match** (mouse meiotic SPO11 DSBs). |
| `GSE71378` | *Cell-free DNA comprises an in vivo, genome-wide nucleosome footprint that informs its tissue(s)-of-origin* (Public Nov 4, 2015) | `26771485` (Snyder et al., 2016) | **Exact match** (human plasma cfDNA IH02/IH01/BH01; streamed via FinaleDB `EE86275`/`EE86274`/`EE86217`). |
| `GSE245531` | *The activity of the mammalian DNA transposon piggyBat from Myotis lucifugus is restricted by its own terminal inverted repeat* (Public Nov 25, 2024) | `39774116` (Hickman et al., 2025) | **Exact match** (piggyBat WT & mutant in HCT116). |
| `GSE264152` | *HIV-1 integration sites in the cells depleted for host facors SON, SRRM2; HIV-1 integration sites infected wild type HEK293T cells and HEK293T cells lacking CPSF6 but complemented for CPSF6 mutants. [CPSF6]* (Public Apr 1, 2025; Parmit K. Singh / Alan N. Engelman, DFCI) | None attached on GEO *(CPSF6 MCD samples correspond to Jang et al., 2024, NAR `10.1093/nar/gkae769`)* | **Exact match** (HeLa SON/SRRM2 KD & U2OS HIV-1 comparators in Table S3/S6). |
| `GSE279615` | *HIV-1 integration sites in the absence of host factors SET2D and MLL1.* (Public Feb 25, 2026; Radhakrishnan / Singh / Engelman / Levin) | None attached on GEO yet *(Pathak et al., 2026, mBio `10.1128/mbio.00090-26`, `PMID 41778782`)* | **Exact match** (HEK293T WT & SETD2-KO HIV-1 integration; samples `GSM8576907`–`GSM8576914`). |
| `GSE36063` | *A map of nucleosome positions in yeast at base-pair resolution* (Public May 17, 2012) | `22722846` (Brogaard et al., 2012) | **Exact match** (*S. cerevisiae* H4S47C chemical dyads). |
| `GSE36979` | *Genome-wide maps of nucleosome occupancy in human lymphoblastoid cell lines* (Public Aug 1, 2012) | `23166509` (Gaffney et al., 2012) | **Exact match** (human lymphoblastoid MNase dyads). |

---

## 5. Mandatory Paywall Triage (`docs/MANUSCRIPT_PROTOCOL.md` §2 `M6`)

### Bucket 1 — Open-Access / Directly Verified (28 of 31 References)

- **PubMed Central (PMC) Full-Text Open Access (26 references):**
  1. Alexandrov et al. (2020) — `PMC7054213`
  2. Benson (1999) — `PMC148217`
  3. Brogaard et al. (2012) — `PMC3786739`
  4. Brown et al. (2018) — `PMC6287878`
  5. Byrska-Bishop et al. (2022) — `PMC9439720`
  6. Elliott et al. (2018) — `PMC6329521`
  7. Gaffney et al. (2012) — `PMC3499251`
  8. Gittens et al. (2019) — `PMC6813358`
  9. Hickman et al. (2025) — `PMC11707139`
  10. Hu et al. (2017) — `PMC5495279`
  11. Karimzadeh et al. (2018) — `PMC6237805`
  12. LaFave et al. (2014) — `PMC3985626`
  13. Lange et al. (2016) — `PMC5117687`
  14. Lesbats et al. (2017) — `PMC5448199`
  15. Li et al. (2025 bioRxiv / **2026 *Mol Syst Biol***) — `PMC12642524` / **`PMC13144420`**
  16. Mao et al. (2016) — `PMC4987812`
  17. Maskell et al. (2015) — `PMC4530500`
  18. Pathak et al. (2026) — `PMC13059771`
  19. Riudavets Puig et al. (2021) — `PMC8236138`
  20. Segal et al. (2006) — `PMC2623244`
  21. Snyder et al. (2016) — `PMC4715266`
  22. Voong et al. (2016) — `PMC5135608`
  23. Wang et al. (2007) — `PMC1933515`
  24. Xi et al. (2010) — `PMC2900280`
  25. Zheng et al. (2021) — `PMC8388032`
  26. Zhu et al. (2018) — `PMC6173309`
- **Publisher Open Archive / Green Open Access Outside PMC (2 references, verified via OpenAlex + PubMed abstract):**
  27. Pich et al. (2018) — *Cell* Open Archive (Bronze OA free PDF on `cell.com`; `PMID 30388444`)
  28. Sabarinathan et al. (2016) — *Nature* Green OA via UPF institutional repository (`PMID 27075101`)

### Bucket 2 — Paywalled, LOW-CONSEQUENCE Field-Obvious Background Citations (3 of 31 References — Explicitly Acceptable Unaccessed)

1. **Luger et al. (1997)** (*Nature* 389, 251–260; `doi:10.1038/38444`) — Canonical textbook crystal structure of the nucleosome core particle (~1.65 left-handed superhelical turns); cited once in Introduction L15 solely for standard structural background.
2. **Satchwell et al. (1986)** (*J. Mol. Biol.* 191(4), 659–675; `doi:10.1016/0022-2836(86)90452-3`) — Canonical discovery of ~10-bp AT-rich (WW) vs. GC-rich (SS) rotational sequence periodicities in nucleosome core DNA; cited once in Introduction L15 solely for textbook background.
3. **Thomson (1982)** (*Proceedings of the IEEE* 70(9), 1055–1096; `doi:10.1109/PROC.1982.12433`) — Canonical origin of Slepian DPSS multitaper spectral estimation; cited once in Methods §4.3 L104 solely for the standard DPSS taper definition (computed numerically via SciPy).

### Bucket 3 — Paywalled, IMPORTANT Papers Needing O.J.R. Gathering

**`None.`** Every single core empirical, methodological, and dataset-source reference in `manuscript/draft.md` is Open Access (28/31) and verified directly against CrossRef, PubMed/PMC, and NCBI GEO. No paywalled paper needs to be gathered by O.J.R.
