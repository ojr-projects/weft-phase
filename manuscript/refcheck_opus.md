# Mode C M6 — Independent Reference Check (Claude Opus) — `weft-phase`

- **Checked:** `manuscript/draft.md` at `7b17c82`: the 31 entries in §7 References, every in-text citation, and every GEO/GSM/FinaleDB accession in the text and in Supplementary Table S6.
- **Independence:** written without opening `manuscript/refcheck_neon.md`. The two reports should be compared only after both exist.
- **How I checked:**
  - Bibliographic metadata: the Crossref record of every DOI (title, journal, volume, issue, pages or article number, year, author list, and preprint relations).
  - Content claims: the published abstract of every claim-bearing paper (Europe PMC).
  - Accessions: NCBI GEO series and sample records (title, status, linked PubMed IDs, sample titles and characteristics).
  - Signature causes: the COSMIC SBS17a/SBS17b pages.
  - FinaleDB: HTTP HEAD on the three FinaleDB fragment files.
  - Full texts were not read. Anything I state about a paper beyond its abstract is marked *(inference)*.
- **Not read:** full texts of any cited paper; `manuscript/refcheck_neon.md`; `manuscript/references_seed.md`.

---

## 1. Summary

| Result | Count |
|---|---|
| DOIs resolving to the cited paper (title, journal, year, volume and pages agree) | 31 / 31 |
| In-text citations with a reference entry, and entries cited in the text | 31 / 31, one to one |
| GEO accessions public, with titles matching the cited study | 12 / 12 series + 1 / 1 sample |
| **Important fixes** | **2** (R1 publication status; R2 attribution of the acidic-patch contact) |
| Minor fixes | 5 (R3–R7) |
| Important paywalled papers O.J.R. needs to gather | **0** |

---

## 2. Important fixes

**R1 — The HeLa chemical dyad map is no longer a preprint.**
- Li, K. et al. (2026). Differential nucleosome organization in human interphase and metaphase chromosomes. *Molecular Systems Biology* 22(5), 738–765. doi:10.1038/s44320-026-00192-y.
- Crossref links the bioRxiv DOI (10.1101/2025.11.11.687715) to this published version.
- GEO GSE296340 lists both PubMed IDs: 41292707 (the preprint) and 41629637 (*Mol Syst Biol*, 2026).
- Why it matters: the draft presents the human physical reference as preprint-stage in four places, one of them a stated **limitation** that is no longer true:
  - L35: "on the preprint human HeLa chemical dyad map (GSE296340; Li et al., 2025)" → "on the human HeLa chemical dyad map (GSE296340; Li et al., 2026)".
  - L86 (Discussion limitations): "Our human physical reference (GSE296340) is currently a preprint-stage HeLa chemical map, although …". Delete the preprint clause. Keep the sentence about independent map-free confirmation and the Gaffney development-set check if wanted. Suggested wording: "Our human physical reference (GSE296340) is a single HeLa chemical map; every primary rotational sign and phase was independently confirmed by the mouse-trained map-free estimator, and …".
  - Supplementary Table S6: "(`GSE296340`, preprint)" → "(`GSE296340`; Li et al., 2026)".
  - §7 entry: replace with the published citation above, and update every in-text "Li et al., 2025" to 2026.
- The study used the GEO data deposit, which is the same series in both versions. No analysis is affected.

**R2 — The acidic-patch contact belongs to PFV GAG (Lesbats 2017), not to the intasome (Maskell 2015).**
- Where: L56: "…where the PFV intasome docks against the H2A–H2B acidic patch to engage sharply bent DNA at SHL ±3.5 (Maskell et al., 2015)".
- What the Maskell 2015 abstract says: a "multivalent intasome–nucleosome interface involving both gyres of nucleosomal DNA and one H2A–H2B heterodimer". The DNA "is lifted from the surface of the H2A–H2B heterodimer to allow integration at strongly preferred superhelix location ±3.5".
- What the Lesbats 2017 abstract says: the PFV **GAG** chromatin-binding sequence engages "the H2A-H2B acidic patch".
- Fix: "…where the PFV intasome engages both DNA gyres and one H2A–H2B heterodimer, lifting the DNA to integrate at SHL ±3.5 (Maskell et al., 2015)".
- *(Inference)* The full text may describe contacts near the acidic patch. The abstract does not, and the safe wording above needs no full text.

---

## 3. Minor fixes

**R3 — SBS17 cause (M5-7): partly supported. Fixed in the figures; make one clause in the text more precise.**
- COSMIC, SBS17b: "In the vast majority of tumours the aetiology is unknown. However, in some cases, previous studies have associated SBS17b to fluorouracil (5FU) chemotherapy treatment and to damage inflicted by reactive oxygen species."
- COSMIC, SBS17a: the evidence table lists reactive oxygen species damage only (statistical association). 5-FU is listed for SBS17b only.
- The draft's L15 and Table 1 wording, "proposed oxidative or 5-fluorouracil-associated mutations (SBS17a/b)", is acceptable because of "proposed".
- More precise wording: "SBS17a/b mutations (cause unknown in most tumours; oxidative damage proposed, and 5-fluorouracil exposure for SBS17b)".
- Figures 2b and 4a now read "SBS17a (proposed oxidative)" and "SBS17b (proposed 5-FU/ROS)", with one legend sentence giving the COSMIC wording.

**R4 — Wang et al. (2007) (M5-7): verified, with one nuance.**
- What the abstract says: "Computational prediction of nucleosome positions in target DNA indicated that integration sites are periodically distributed on the nucleosome surface, consistent with favored integration into outward-facing DNA major grooves in chromatin."
- A major groove facing out is the same as a minor groove facing in, so the paper supports the draft's direction for retroviral integration.
- Nuance: the nucleosome positions were predicted, not mapped. That is fine for an introductory citation.
- *(Inference, optional)* The classic in vitro demonstration is Pruss et al. (1994) *PNAS*. Maskell 2015 (already cited) is the structural confirmation. No change is required.

**R5 — Sabarinathan et al. (2016) is cited for a claim it does not make.**
- Where: L15 cites it at the end of a sentence about minor-groove-out UV photolesions and minor-groove-in integration.
- What the abstract says: the paper shows higher melanoma mutation rates at active TF binding sites and in nucleosome-embedded DNA, caused by reduced nucleotide excision repair. It does not report rotational periodicity.
- It does support the clause "modulated jointly by lesion formation and nucleotide excision repair accessibility".
- Fix: move the citation to that clause.

**R6 — Snyder et al. (2016) at the end of the same sentence.**
- The abstract supports in vivo nucleosome footprints in plasma cfDNA, not the opposite-phase claim.
- *(Inference)* The 10-bp periodicity of cfDNA fragment ends is in the paper body.
- Fix: cite Snyder at the first mention of plasma cfDNA rather than at the end of the opposite-phase sentence.

**R7 — Bibliographic completeness (no errors, only missing fields):**
- Hickman et al. 2025: add article number **458** (*Nat Commun* 16, 458).
- Pathak et al. 2026: add volume and article number, ***mBio* 17(4), e00090-26** (published 8 April 2026).
- Riudavets Puig et al. 2021: Crossref stores the family name as "Puig" with given names "Rafael Riudavets". "Riudavets Puig, R." is the correct Spanish two-surname form. Keep it, but expect reference managers to render it "Puig, R. R.".
- Every other entry matches Crossref exactly: title, journal, volume, issue, pages and year. Several cited papers have bioRxiv preprints linked in Crossref; all are correctly cited as their published versions.

---

## 4. Accessions

| Accession | GEO title (abridged) / record | Status | Linked publication | Draft use | Result |
|---|---|---|---|---|---|
| GSE296340 | Differential nucleosome organization… [ChemMap] | public 2025-12-17 | PMID 41292707 (bioRxiv) + 41629637 (*Mol Syst Biol* 2026) | HeLa dyads | ✓ (see R1) |
| GSE82127 | Chemical mapping… mouse ES cells | public 2016 | 27889238 (Voong 2016) | mouse template | ✓ |
| GSE36063 | A map of nucleosome positions in yeast… | public 2012 | 22722846 (Brogaard 2012) | yeast benchmark | ✓ |
| GSE97973 | Structural basis for spumavirus GAG tethering… | public 2017 | 28490494 (Lesbats 2017) | PFV cells | ✓ |
| GSM2584468 | "PFV intasome in vitro control": deproteinized human genomic DNA + recombinant PFV intasome | public 2017 | — | PFV naked | ✓ |
| GSE119249 | Elevated pyrimidine dimer formation… | public 2018 | 30586386 (Elliott 2018) | UV CPD cells vs naked | ✓ samples: A375 UV+ cellular ×2, UV+ naked |
| GSE98025 | Dynamic maps of UV damage formation and repair… | public 2017 | 28607063 (Hu 2017) | GM12878 CPD & (6-4)PP, NHF1 time course | ✓ (note below) |
| GSE136943 | Nucleotide resolution mapping of Top2-linked DNA breaks… human | public 2019 | 31649282 (Gittens 2019) | etoposide DSBs | ✓ samples include VP16 (etoposide) |
| GSE84689 | Landscape of mouse meiotic DSB formation… | public 2016 | 27745971 (Lange 2016) | SPO11 DSBs | ✓ |
| GSE245531 | piggyBat… restricted by its own terminal inverted repeat | public 2024 | 39774116 (Hickman 2025) | piggyBat | ✓ |
| GSE279615 | HIV-1 integration sites in the absence of SETD2 and MLL1 | public 2026-02-25 | cited by Pathak 2026 *mBio* (Europe PMC full-text match) | HEK293T HIV-1 | ✓ |
| GSE264152 | HIV-1 integration sites in cells depleted for SON, SRRM2… | public 2025 | none linked | HeLa SON/SRRM2 pooled arm (S2/S3, S6) | ✓ accession; the arm has no paper to cite, so cite the GEO series alone (as S6 does) |
| GSE71378 | Cell-free DNA comprises an in vivo… nucleosome footprint | public 2015 | 26771485 (Snyder 2016) | cfDNA source | ✓ |
| FinaleDB EE86275 / EE86274 / EE86217 | `…/entries/<id>/hg38/<id>.hg38.frag.tsv.bgz` | HTTP 200; 2,570,392,725 / 4,735,978,487 / 5,309,574,453 bytes | Zheng 2021 (FinaleDB) | IH02 / IH01 / BH01 | ✓ files exist and sizes equal the pre-registered 2.57 / 4.74 / 5.31 GB. *(Inference)* The donor-name mapping comes from the FinaleDB web interface, which I could not query by script. |

Notes on GSE98025:
- **NHF1 replicates.** GEO has two replicates (A, B) at every NHF1 CPD time point, including 0 h and 24 h. The draft labels the repair time course "1 sample", which is accurate if one replicate was used. If O.J.R. wants the descriptive damping sentence firmer, the second replicate is a development-set-only rerun that would not touch any sealed split.
- **Two GM12878 naked replicates.** The (6-4)PP and CPD naked-DNA samples each have two replicates (A, C). Nothing to fix.

---

## 5. Paywall triage

No paper needs gathering by O.J.R. for this manuscript to be correct. All 31 entries resolve and are open or have open abstracts sufficient for the claims made.

Optional, only if O.J.R. wants to keep the stronger acidic-patch sentence in §2.3: Maskell et al. 2015 *Nature* full text (paywalled; PMC copy may exist). With the R2 wording, it is not needed.

---

## 6. Hand-off

- R1 and R2 should be folded into `draft.md` before M6.5 typesetting. R3–R7 are optional polish.
- These are reference facts, not audit steers. Pass 14 (`docs/audit/AUDIT_LOG.md`) records R1 and R2 as M6 fold-ins and cleared the release on that basis.
