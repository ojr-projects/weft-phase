# Hostile Domain, Attrition & Data-Reality Audit: `EXP-2` & `EXP-4`

> **Role & Scope:** Independent hostile domain, attrition, coordinate-anatomy, and SRA/ENA data-reality audit by `redteam-exp24` targeting **`EXP-2` (Prospective Exon-Seam Rotational Compatibility `J = z_L * conj(z_R)` Predicting Precise Intron Loss)** and **`EXP-4` (Shared-Nucleus Allopolyploid Wheat/Cotton `4–6 bp` Intronic Indel Physical Dyad Tracking)** from [`ASTRA_STAGE_B_INVESTIGATIONS.md`](../ASTRA_STAGE_B_INVESTIGATIONS.md).
>
> **Audit Provenance & Guardrails:**
> - **Live Primary Verification:** All GEO/SRA/ENA run tables, read layouts (`PAIRED` vs `SINGLE`), exact read/base counts, species-level RNA-seq + assembly intersections, and primary-paper Methods/Tables were verified live against the ENA Portal API, NCBI GEO SOFT records, and NCBI PMC full-text JATS XML (`PMC7368981`, `PMC4872108`, `PMC11140268`, `PMC9169325`).
> - **Epistemic Discipline:** Zero biological sequence/phase outcomes computed; zero `VAL_DEV`/`VAULT_FINAL` assets touched; zero repository code modified. Every unmeasured post-filter attrition factor or yield projection is explicitly tagged **`[unverified projection]`**.

---

## Executive Verdicts & Summary Matrix

| Experiment | Verdict | Headline Fatal / Blocking Findings (Primary-Source Verified) | Realistic `N_eff,dev` vs `5,000` Floor | Disposition |
|---|---|---|---|---|
| **`EXP-2`** *(Prospective Exon-Seam Compatibility `J = z_L \overline{z}_R`)* | **`FAIL_AS_SPECIFIED` → `RESCUABLE_WITH_MAJOR_REDESIGN`** | 1. **Anatomical Coordinate-Inversion Bug:** Astra projects intronic splice-signal masks (`[-45.5, -0.5]` `3'ss` PPT/branchpoint & `[+0.5, +15.5]` `5'ss` intron consensus) onto the stitched exons (`[-72.5, -6.5]` / `[+6.5, +72.5]`), destroying `60.6%` of `Exon_L` (`max 26/66` steps; fails `valid_frac >= 0.35` for `L_L < 77 bp`).<br>2. **RNA-Seq Replicate Bottleneck:** Only **`18` non-`ce11` *Caenorhabditis*** + **`5` *Pristionchus*** (`23` total) have BOTH an ENA genome assembly AND `>= 2` RNA-Seq runs (`60–69%` of transcriptomic species have `n = 1` run).<br>3. **Compound Attrition & Germline `PATC` Coupling:** Collapsing multi-intron cDNA co-losses (`36.3%` loss in `Ma 2022`), stripping `500 bp` from both TSS and 3′-biased TES in compact `~2.5–3.0 kb` genes, and masking germline-enriched `PATC` collapse nematode-only `N_eff,dev` to **`~350–1,800` `[unverified projection]`** (`79.3%` concentrated on 2 basal branches in `Ma 2022`).<br>4. **Missing Loss-Supply Comparator:** No high-`N` segregating precise deletion set exists (`Daphnia` `< 200` events, `87.5%` gains), preventing clean separation of fixation from cDNA-recombination supply. | **Nematodes as specified:** `~350–1,800` `[unverified projection]` (**FAILS `5,000`**)<br>**Rescued multi-clade pool** (fixed exonic masks + relaxed `>= 1` deep PE RNA-seq tier + Pezizomycotina + non-`melanogaster` Drosophilidae + Y1000+): **`~5,100–11,300` `[unverified projection]`** (must pass Stage-0 empirical count) | **HOLD → REDESIGN & STAGE-0 COUNT** (Do NOT advance nematode-only spec; apply 5-point rescue in §1.5 and downgrade causal fixation claim unless supply comparator is secured) |
| **`EXP-4`** *(Allopolyploid Wheat/Cotton `4–6 bp` Indel Dyad Tracking)* | **`HARD_KILL` (UNRESCUABLE)** | 1. **Zero Naked-DNA Controls & Broken Layouts Across EVERY Cited Dataset:** Wheat `GSE153289` (`PMC7368981`), Cotton `PRJNA266265` (`PMC4872108`), and Cotton `PRJNA529909` (`PMC11140268`) ALL contain **`0` naked-DNA MNase runs** (`kw="naked": 0 hits`). `PRJNA266265` is **`Gossypium barbadense`** (NOT *G. hirsutum* `TM-1`!), has **`n = 1` replicate per developmental stage** (`0/10/20/30 DPA`), and cannot run split-replicate EIV. *Xenopus* `GSE75164` (`PRJNA302662`) is **`6/6` `50 bp SINGLE`-end** in transcriptionally silent sperm/spermatids. *B. napus* has **`0` MNase-Seq runs** in ENA.<br>2. **Catastrophic Shot Noise & Split-Replicate EIV Collapse:** Wheat `GSE153289` heavy digest (`100 U/mL`) averages **`0.59–1.08` strict `147 ± 5 bp` core dyads per `145 bp` window per replicate** (`0.43–0.79` per stage in Cotton `PRJNA266265`). At `1–2` dyads/rep and realistic `142–152 bp` PE-MNase rotational amplitude `S = 0.10`, OLS attenuation is **`98.0–99.0%`** and split-replicate IV requires **`N = 169,096–676,386`** independent `4–6 bp` indel loci just to clear Berger-IUT Disk TOST (`δ = 0.10`) at `θ_hat = 0` — and **`N = 739,160–2,956,639`** (`146,007–584,028` even at `S = 0.15`) for **`80%` Disk-TOST power**.<br>3. **`N_eff,dev` Indel Collapse:** Strictly-one non-repetitive `4–6 bp` indel inside `40 bp` `[-110.5, -70.5]` + gapless `115–185 bp` conserved tract survives in only **`0.15%–1.11%`** of eligible long introns, collapsing `N_eff,dev` to **`~30–250` in wheat** and **`~20–180` in cotton `[unverified projection]`** (`20×–250×` below `5,000`).<br>4. **Zero Viable F1/Polyploid Rescue:** Yeast F1 has `< 300` introns + SE-MNase + exposed; Mouse F1 (`B6×CAST`) is `n = 1` testis/shallow + exposed + low divergence; *Drosophila* F1 has `0` MNase runs in ENA. | **Wheat:** `~30–250` `[unverified projection]`<br>**Cotton:** `~20–180` `[unverified projection]`<br>**Pooled all non-`10n` indels:** `< 1,000` `[unverified projection]` (still killed by shot noise + zero naked DNA) | **`HARD_KILL` IMMEDIATELY** (Reallocate zero Stage-0/AWS budget to `EXP-4`) |

---

## 1. Hostile Audit of `EXP-2`: Prospective Exon-Seam Compatibility (`J = z_L \overline{z}_R`)

### 1.1 The Anatomical Coordinate-Inversion Bug in Astra's Masking Spec (CRITICAL)

In [`ASTRA_STAGE_B_INVESTIGATIONS.md`](../ASTRA_STAGE_B_INVESTIGATIONS.md) (§Shared Rules & §EXP-2), Astra specifies:
- **Shared Splicing Rule:** *"Mask donor `[-5.5,+15.5]` (sensitivity `[-10.5,+20.5]`) and acceptor `[-45.5,+5.5]` (`[-65.5,+5.5]` for yeast branch tracts or minor-class diagnostics)."*
- **`EXP-2` Estimand & Anchor:** *"Compute the same prospective seam for every ancestral intron by placing the two actual exonic segments in mature transcript coordinates... Estimate `z_L` and `z_R` separately on `[-72.5,-6.5]` and `[+6.5,+72.5]` relative to the future bond... Both donor `exon|GT` and acceptor `AG|exon` are transcript-oriented bonds. Apply both shared splice masks in the original coordinates, project to the seam and remove `[-5.5,+5.5]` there, widening to the union for sensitivity."*

**Exact Anatomical Dissection (Catching the Inversion Bug):**
Consider an occupied internal intron flanked by upstream `Exon_L` and downstream `Exon_R` on the sense strand:
```text
   <--------- Exon_L ---------> | GT ... (DELETED INTRON) ... [PPT/BP] AG | <--------- Exon_R --------->
   ... -72.5 ... -6.5 -5.5..-0.5 | +0.5 .. +15.5      -45.5 .. -0.5       | +0.5..+5.5 +6.5 ... +72.5 ...
   [  scored z_L   ] [5'ss ex]  | [5'ss INTRONIC]    [3'ss INTRONIC]     | [3'ss ex] [  scored z_R   ]
```
1. **What sits inside the DELETED INTRON (absent from the stitched seam!):**
   - Donor `[+0.5, +15.5]` (`|GTRAGT...`) lies **100% inside the deleted intron** downstream of `Exon_L`.
   - Acceptor `[-45.5, -0.5]` (the branchpoint `A`, polypyrimidine tract, and `AG|`) lies **100% inside the deleted intron** upstream of `Exon_R`.
2. **What actually sits on `Exon_L` and `Exon_R` after stitching at virtual bond `x = 0` (`is_half=True`):**
   - On `Exon_L`: ONLY `[-5.5, -0.5]` (the `MAG|` exonic donor consensus; `[-10.5, -0.5]` sensitivity) plus any proximal exonic splicing enhancers (ESEs, `~15–20 bp` from the junction).
   - On `Exon_R`: ONLY `[+0.5, +5.5]` (the `|G` exonic acceptor consensus; `[+0.5, +10.5]` sensitivity) plus proximal ESEs (`~15–20 bp`).
3. **Why Astra's *"widening to the union for sensitivity"* sentence is a landmine:**
   - Taking the coordinate union of the two full splice masks `[-5.5, +15.5] ∪ [-45.5, +5.5] = [-45.5, +15.5]` and applying it to the stitched seam **wrongly masks `45.5 bp` of `Exon_L`** (with an intronic PPT mask!) and **`15.5 bp` of `Exon_R`** (with an intronic `5'ss` mask!).
   - Exact step-axis calculation (`is_half=True`, base centers `..., -72.5, ..., -6.5`, integer step midpoints `t ∈ {-72, ..., -7}` = `66` total steps per half-window; `pos_lab` requires `m_keep >= 15` AND `valid_frac >= 0.35`, i.e., `>= ceil(0.35 * 66) = 24` clean steps, dropping both steps incident on every masked base):

| Masking Regime on `Exon_L` (`[-72.5, -6.5]`, `66` steps) + Neighbor Upstream `3'ss` Exonic Mask (`m_up`) | Max Clean Steps (`L_L = 200 bp`) | Min `L_L` for `m_keep >= 15` | Min `L_L` for `valid_frac >= 35%` (`>= 24` steps) | Min `L_L` for Full Uncontaminated Half-Window |
|---|---:|---:|---:|---:|
| **BUGGY Union-Mask on Stitched Seam** (`m_seam_L = 45.5`, `m_up = 5.5`) | **`26 / 66` (`39.4%`)** | `68 bp` | **`77 bp`** | Impossible (`40/66` steps destroyed!) |
| **FIXED Exonic Core Mask** (`m_seam = 5.5`, `m_up = 5.5`) | `66 / 66` (`100.0%`) | `28 bp` | `37 bp` | `78 bp` |
| **FIXED Exonic Sensitivity** (`m_seam = 10.5`, `m_up = 10.5`) | `61 / 66` (`92.4%`) | `38 bp` | `47 bp` | `83 bp` |
| **FIXED ESE-Buffered Mask** (`m_seam = 15.5`, `m_up = 15.5`) | `56 / 66` (`84.8%`) | `48 bp` | **`57 bp`** | `88 bp` |

- **Double-Ended Exon-Length Crunch:** In *C. elegans*, median unique protein-coding exon length is **`123 bp`** (mean `200–218 bp`; WormBook/WormBase). Crucially, **`EXP-2` requires BOTH `Exon_L` AND `Exon_R` to pass simultaneously** after truncating at the next upstream/downstream splice junctions and masking those neighbor junctions' exonic motifs/ESEs!
  - Under the **buggy** `[-45.5, +15.5]` union mask, `Exon_L` alone fails whenever `L_L < 77 bp` (`~25–30%` of exons `[unverified projection]`), and joint survival of `(Exon_L, Exon_R)` drops to **`~50–60%`** (with `z_L` restricted to a `26`-step stub whose Schur condition and spectral width degrade drastically — `26 bp` is only `2.5` helical turns, barely wider than `10.3 bp` itself, inflating bandwidth `Δf ≈ 1/26 ≈ 0.038 bp⁻¹` so `10.3 bp` overlaps `[7.5, 13.5] bp` sidebands!).
  - Even under the **fixed** ESE-buffered mask (`±15.5 bp` at both seam and neighbor junctions), requiring `min(L_L, L_R) >= 57 bp` removes **`~25–30%`** of pairs `[unverified projection]`, and requiring full uncontaminated `66`-step half-windows (`min(L_L, L_R) >= 88 bp`) removes **`~55–60%`** `[unverified projection]`.

---

### 1.2 Live ENA/SRA RNA-Seq Bottleneck Audit (*Caenorhabditis* & *Pristionchus*)

Astra's shared splicing contract **rejects all *ab initio* (`AUGUSTUS`/`BRAKER`) and homology-only gene models**, requiring **`>= 5` unique split junction reads (`>= 8 bp` overhang) in `>= 2` biological replicates** in the intron-retaining species AND **contiguous RNA-seq reads across the lost seam** in the intron-lost species.

We queried the **ENA Portal API** live (`2026-12-30`) for ALL `library_strategy="RNA-Seq"` runs and ALL genome assemblies under `tax_tree(6237)` (*Caenorhabditis*, excluding exposed `ce11` `tax_eq(6239)`) and `tax_tree(54125)` (*Pristionchus*):

| Genus | Distinct Taxa with ENA Genome Assembly | Distinct Taxa with `>= 1` ENA RNA-Seq Run | Taxa with **ONLY `1` RNA-Seq Run** (Fails `>= 2` Reps!) | Taxa with `>= 2` ENA RNA-Seq Runs | **Taxa with BOTH ENA Assembly AND `>= 2` RNA-Seq Runs** | Taxa with BOTH Assembly AND `>= 3` RNA-Seq Runs |
|---|---:|---:|---:|---:|---:|---:|
| **Non-`ce11` *Caenorhabditis*** (`tax_tree(6237) \ {6239}`) | `44` (`45` incl. `ce11`) | `50` *(excl. 2 F1 hybrids & 1 generic)* | **`30 / 50` (`60.0%`)** | `20` | **`18`** *(only `13` with `>= 2` PE runs; `C. zanzibari` has just `5.7M` spots total!)* | `12` |
| ***Pristionchus*** (`tax_tree(54125)`) | **`9`** | `52` | **`36 / 52` (`69.2%`)** | `16` | **`5`** (`P. pacificus`, `P. exspectatus`, `P. arcanus`, `P. fissidentatus`, `P. mayeri`) | `4` |
| **Combined Clean Nematodes** | `53` | `102` | **`66 / 102` (`64.7%`)** | `36` | **`23`** | `16` |

**Verified Species List Passing BOTH ENA Assembly & `>= 2` RNA-Seq Runs (`23` total):**
- ***Caenorhabditis* (`18`):** *C. remanei* (`219` runs), *C. briggsae* (`215`), *C. nigoni* (`71`), *C. angaria* (`51`), *C. latens* (`43`), *C. tropicalis* (`43`), *C. inopinata* (`38`), *C. brenneri* (`35`), *C. plicata* (`21`), *C. kamaaina* (`19`), *C. japonica* (`7`, only `1` PE), *C. macrosperma* (`3`), *C. becei* (`3`, only `1` PE), *C. drosophilae* (`2`), *C. zanzibari* (`2`, `5.7M` spots, `1` PE), *C. doughertyi* (`2`, `1` PE), *C. guadeloupensis* (`2`), *C. virilis* (`2`, `1` PE).
  - **Notable casualties of the `>= 2`-replicate gate:** *C. sinica* (`1` run, `41.1M` spots), *C. afra* (`1` run), *C. nouraguensis* (`1` run), *C. monodelphis* (`1` run), *C. wallacei* (`1` run), *C. sulstoni* (`1` run), *C. uteleia* (`1` run, SE), and `20+` recently sequenced `MR-2024/2025` species (`1` run each). Furthermore, `Stevens et al. (2019)` (*Evolution Letters*) sequenced `9` new *Caenorhabditis* draft genomes alongside only `1` new transcriptome assembly; most CGP genomes still lack multi-replicate poly-A RNA-seq.
- ***Pristionchus* (`5`):** `11` of the `16` `>= 2`-run *Pristionchus* RNA-seq species have **no ENA genome assembly** (only `9` *Pristionchus* taxa have assemblies in ENA, and `1,096 / 1,197` RNA-Seq runs belong to *P. pacificus* alone!).

---

### 1.3 Empirical Intron-Loss Baseline (`Ma et al. 2022`) & Step-by-Step `N_eff,dev` Attrition Cascade

From **Ma, Xia, Shu & Niu (2022)** (*Biology Direct* `17:13`, [`PMC9169325`](https://pmc.ncbi.nlm.nih.gov/articles/PMC9169325/)), Tables 2–5 across `10` *Caenorhabditis* species (`4,892` 1:1 orthogroups):
- **Total raw losses:** **`5,047`** across `3,199` genes (`4,844` precise = `96.0%`).
- **Excluding exposed `ce11` (`329` losses / `274` genes) & `1`-run *C. sinica* (`166` losses / `142` genes):** **`4,552` raw losses → `4,372` precise losses → `2,783` unique gene/branch events** after collapsing multi-intron cDNA co-losses (**`36.3%` immediate collapse!** Ma 2022 Table 4 documents `828` adjacent lost-intron pairs across `1,045` multi-loss genes; e.g., `757` genes in *C. angaria* and `166` in *C. japonica* lost `>= 2` introns, with `643` and `119` adjacent pairs, `p < 10⁻⁵`).
- **Severe Phylogenetic Branch Concentration:** **`79.3%` (`2,206 / 2,783`)** of all non-`ce11` `>= 2`-RNA-seq intron-lost genes in Ma 2022 occur on **just TWO basal branches** (*C. angaria* `1,534` genes; *C. japonica* `672` genes), while the remaining `6` species combined contribute only `577` genes (*C. tropicalis* `246`, *C. brenneri* `225`, *C. latens* `38`, *C. nigoni* `35`, *C. remanei* `27`, *C. briggsae* `6`)! Relying on `~2` deep branches violates Astra's own **`>= 20` independent branch contrasts** generalization rule AND maximizes ancestral sequence reconstruction (ASR) divergence error (`C. angaria` diverged deep at the base of the genus).
- **Two Hidden Biological Traps Compounding Attrition:**
  1. **Compact Gene Span vs `> 500 bp` TSS AND `> 500 bp` TES Buffer:** Ma 2022 Table 3 reports median unspliced gene lengths for intron-lost genes of **`2,480 bp`** (*C. tropicalis*), **`2,785 bp`** (*C. angaria*), and **`3,031 bp`** (*C. brenneri*) (and `1,586–1,956 bp` for conserved control genes!). Removing `500 bp` from the TSS AND `500 bp` from the TES deletes **`1,000 bp` (`33%–40%` of the entire gene span)** — AND because cDNA-mediated intron loss is **strongly 3′-end biased** (`Ma 2022`, `Roy & Gilbert 2005`), the `500 bp` TES buffer selectively eliminates **`~40–50%`** of all precise losses `[unverified projection]`!
  2. **The Germline-`PATC` Coupling Trap:** Heritable cDNA-mediated intron losses **must occur in the germline** (`Ma 2022`). Yet `Fire et al. (2006)` and `Frøkjær-Jensen et al. (2016)` established that `PATC` (`~5–11%` of the *C. elegans* genome, concentrated on autosomal arms spanning `~40–50%` of autosomes) is specifically enriched in **germline-expressed autosomal genes**! Excluding `PATC` regions therefore disproportionately amputates the exact germline-expressed genes that experience precise intron loss (`~20–30%` attrition `[unverified projection]`).

#### Step-by-Step `EXP-2` `N_eff,dev` Attrition Table (Nematodes Only, As Specified by Astra)

| Filter Stage | `Ma 2022` `8` Non-`ce11` *Caenorhabditis* (`>= 2` RNA-Seq Runs, Empirical Anchor) | Scaled `18` Non-`ce11` *Caenorhabditis* + `5` *Pristionchus* (Fixed ESE Mask `±15.5`, Pessimistic–Optimistic) `[unverified projection]` | Scaled `23` Nematodes Under **BUGGY** Astra Union Mask `[-45.5, +15.5]` (Midpoint) `[unverified projection]` | Notes & Source |
|---|---:|---:|---:|---|
| 0. Raw polarized losses (excl. `ce11` & `1`-run taxa) | `4,552` *(empirical)* | `~8,600–14,900` | `~11,800` | `Ma 2022` Table 2 (`PMC9169325`); scaled for `+10` *Caenorhabditis* + `5` *Pristionchus* |
| 1. Precise losses only (`96.0%`) | `4,372` *(empirical)* | `~8,250–14,300` | `~11,300` | `Ma 2022` Table 4 |
| 2. Collapse multi-intron cDNA co-losses to `1` event/gene/branch (`×0.637`) | **`2,783`** *(empirical)* | **`~5,500–9,500`** | **`~7,500`** | `Ma 2022` Table 2 (`2,783 / 4,372 = 0.637`) |
| 3. Direct RNA-seq in BOTH states (`>= 5` split reads, `>= 8 bp` overhang, `>= 2` reps; `×0.65–0.78`) `[unverified projection]` | `~2,004` | `~3,575–7,410` | `~5,400` | Whole-worm bulk RNA-seq misses low/stage-specific transcripts in 2-run species |
| 4. `> 500 bp` from Pol II TSS AND `> 500 bp` from TES (`×0.50–0.60`, 3′-loss bias) `[unverified projection]` | `~1,102` | `~1,788–4,446` | `~2,970` | `1,000 bp` removed from `2.5–3.0 kb` genes (`Ma 2022` Table 3) |
| 5. Dual-exon length & `valid_frac >= 35%` on **BOTH** `Exon_L` & `Exon_R` (`×0.71–0.80` fixed; `×0.55` buggy) `[unverified projection]` | `~783` | `~1,269–3,557` | `~1,634` | `L >= 57 bp` (fixed ESE) vs `L_L >= 77 bp` (buggy `45.5 bp` mask) |
| 6. Non-`PATC` autosomal/germline filter (`×0.70–0.80`) `[unverified projection]` | `~587` | `~888–2,845` | `~1,225` | Germline-loss × germline-`PATC` overlap (`Fire 2006`; `Frøkjær-Jensen 2016`) |
| 7. `umap k50 == 1.0`, repeat-free, gapless `1:1` flanking codons, matched phase/expression risk set (`×0.75–0.85`) `[unverified projection]` | `~469` | `~666–2,419` | `~980` | Matched within-gene/same-phase risk set attrition |
| **8. `75% DEV` Split (`×0.75`) → Effective `N_eff,dev`** | **`~352`** *(14× below `5,000`)* | **`~500–1,814`** *(2.8×–10× below `5,000`)* | **`~735`** *(6.8× below `5,000`)* | **HARD FAIL against `N_eff,dev >= 5,000` floor** (plus Kish `N_eff` drops further under `C. angaria` branch concentration!) |

---

### 1.4 Physical Anchor & Causal-Comparator Audit for `EXP-2`

| Physical Anchor Cited by Astra | Live ENA / GEO Verification | Suitability Verdict for `EXP-2` |
|---|---|---|
| ***C. elegans* `GSE20136` (`SRP002047`, Ercan 2011) + `GSM590215` naked DNA** | **Verified `22` `PAIRED`-end runs** (`2×36 bp` GAIIx): `GSM514735` embryo (`113.2M` pairs), `GSM514736` germlineless (`115.4M`), `GSM590213` germline-containing (`116.9M`), `GSM590214` XO L3 (`36.8M`), **`GSM590215` naked-DNA MNase (`SRR065100–102`, `72.0M` pairs)**. `100 Mb` genome → `~30–50` core `147 ± 5 bp` dyads per `145 bp` window! | **VALID** as an `EXPOSED_DEV_CALIBRATION_ONLY` anchor for observed vs virtual joined seams (`ce11` Track-5/Tier-1 #3b disclosure mandatory; keep stages separate & control `PATC`). |
| ***Chlamydomonas* `GSE62690` (`GSM1666100`, `SRX1008144`) + `SRR28069067` (Mondo 2025)** | `SRX1008144` (`SRR1994849` `16.0M` + `SRR1994850` `2.85M` = **`18.85M` `PAIRED` `2×100 bp` pairs**, **`n = 1` biological replicate, `0` naked-DNA MNase control**). `SRR28069067` = **`15.00M` `PAIRED` `2×151 bp` MiSeq pairs** (*in vitro* Nuc-seq, **`n = 1` replicate**). In a `111 Mb` `64% GC` genome, strict `147 ± 5 bp` depth is only **`~4–7` dyads per `145 bp` window**. | **AGGREGATE / METAPLOT CALIBRATION ONLY** (`n = 1`, no naked-DNA control for `GSE62690`, extreme `64% GC` composition distant from `36% GC` *Caenorhabditis*). |
| **Mouse mESC `GSE82127` (Voong 2016, `mm9`)** | Gold-standard `H4S47C` chemical cleavage + matched MNase (`EXPOSED_DEV_CALIBRATION_ONLY` on `10` `DEV` chroms). | **VALID** for coding-tract chemical dyad calibration, with mandatory caveat that mammalian gene bodies show `WW/SS` rotational depletion/inversion (`Wright & Cui 2019`). |

**Causal-Identifiability Gap:** Astra's own Red-Team Test #4 warns: *"Find a credible loss-supply comparator, such as segregating precise deletions. Without one do not attribute the association specifically to fixation."* In reality, no clade has `>= 5,000` (or even `>= 500`) segregating precise intron deletions (`Daphnia pulex` `Li 2009` has `21` gains and only `3` losses; *C. elegans*/*Drosophila* natural isolates have only dozens of polymorphic intron losses `[unverified projection]`). Moreover, cDNA-mediated homologous recombination (reverse-transcribed mRNA invading genomic DNA) depends on local chromatin accessibility and DNA-duplex homology across the splice junction — meaning a positive `J` association could partly reflect chromatin-modulated **recombination supply** rather than post-loss purifying **selection**.

---

### 1.5 Concrete Constructive Rescue for `EXP-2`

`EXP-2` asks a genuinely novel, unscooped biophysical question (prospective compatibility of a future DNA seam before intron excision) and **should be rescued rather than killed**, strictly contingent on passing a Stage-0 empirical count after five mandatory engineering fixes:

1. **Fix the Intronic-vs-Exonic Mask Coordinates (Mandatory):**
   - Apply `[-5.5, -0.5]` to `Exon_L` and `[+0.5, +5.5]` to `Exon_R` at the prospective seam (`[-5.5, +5.5]` total on the stitched transcript), **NEVER** projecting intronic `[-45.5, -0.5]` or `[+0.5, +15.5]` onto the stitched exons.
   - Add an explicit **ESE sensitivity buffer** of `[-15.5, +15.5]` at the prospective seam AND `±15.5 bp` at the upstream/downstream neighboring splice junctions, enforcing **`min(L_Exon_L, L_Exon_R) >= 60 bp`** (primary; sensitivity `>= 90 bp` for full uncontaminated `66`-step half-windows) so both `z_L` and `z_R` always carry `>= 27–56` clean steps (`>= 41%–85%` valid weight) and tight spectral bandwidth.
2. **Replace Nematode-Only Sampling with a Stratified 4-Clade Clean RNA-Seq Pool:**
   - **Clade 1 (Nematodes, clean):** `18` `>= 2`-rep + `~15–20` single-run deep PE (`>= 20M` spots) non-`ce11` *Caenorhabditis* and *Pristionchus* species with public assemblies (tiering `>= 2`-rep junctions as Tier 1A and `1`-run deep PE `>= 10` split-read + `100%` 1:1 codon-aligned junctions as Tier 1B sensitivity, recovering `~1,500–3,000` `DEV` gene events `[unverified projection]`).
   - **Clade 2 (Pezizomycotina — MycoCosm):** Transcriptome-backed congeneric clusters across *Aspergillus*, *Fusarium*, *Trichoderma*, *Neurospora*, and *Magnaporthe* (strictly stripping multi-copy fungal introners per `Cal C2` boundary; `~2,000–4,500` `DEV` gene events `[unverified projection]`, with longer fungal exons reducing dual-exon attrition!).
   - **Clade 3 (Non-`melanogaster` Drosophilidae — `Kim 2021/2024` RNA-Seq Subset):** Strictly excluding the `8` exposed `melanogaster`-group assemblies (`droSim1`–`droTak2`) and restricting to the `~30–50+` non-`melanogaster` species (`virilis`, `obscura`, `montium`, `repleta` groups) backed by public SRA RNA-Seq (`~800–1,800` `DEV` gene events `[unverified projection]`).
   - **Clade 4 (Non-*sensu stricto* Saccharomycotina Y1000+ RNA-Seq Subset):** Early-diverging intron-rich vs parallel-loss lineages backed by public RNA-Seq (`~800–2,000` `DEV` gene events `[unverified projection]`).
   - **Combined Multi-Clade Pool:** **`~5,100–11,300` `DEV` independent gene/branch loss events `[unverified projection]`** across **`>= 40–80` independent evolutionary branches** (clearing both `N_eff,dev >= 5,000` AND the `>= 20` independent branch generalization floor, while allowing within-clade + leave-one-clade-out meta-analysis!).
3. **Separate 5′ TSS vs 3′ TES Buffer Physics:**
   - Keep strict **`> 500 bp` from Pol II TSS** (preventing `+1` barrier spillover and `Exp T-TSS` overlap), but test **`> 250 bp` from TES/PAS** as a pre-registered primary or sensitivity threshold (PAS chromatin depletion spans `~100–200 bp` around the cleavage site per `Spies et al. 2009`, recovering `~25–35%` of 3′-biased losses without TSS contamination).
4. **Tighten the Coding/ESE Null & Pre-Register the Interaction Baseline:**
   - Require the **di-codon / codon-pair + ESE-preserving synonymous shuffle** across the stitched seam (`Exon_L | Exon_R`), explicit `3.00 / 6.00 / 9.00 bp` sentinels, `91`-freq simultaneous bootstrap veto (`scan_interaction_with_per_freq_main_effect`), and Rule-8 link-additive + 12-feature composition-cubic baseline on BOTH `Exon_L` and `Exon_R`.
5. **Honest Framing Downgrade (Until a Supply Comparator Exists):**
   - Frame `EXP-2` strictly as testing whether **prospective exon-seam rotational compatibility predicts precise intron loss beyond individual flanks, coding/ESE structure, and cDNA-bias covariates**, explicitly disclosing that separating purifying fixation from chromatin-biased cDNA homologous recombination supply remains open unless a segregating precise-deletion control set is obtained.

---

## 2. Hostile Audit of `EXP-4`: Allopolyploid `4–6 bp` Intronic Indel Physical Dyad Tracking

### 2.1 Primary GEO/SRA Metadata Audit: Zero Naked-DNA Controls, Misidentified Species & Broken Layouts

Every single public polyploid and F1-hybrid MNase-Seq dataset cited by Astra (plus every alternative discovered in an exhaustive ENA `library_strategy="MNase-Seq"` sweep) was verified live against ENA run metadata and PMC full-text XML (`2026-12-30`):

| Dataset / Accession (Paper & PMCID) | Verified Species & Genome Size | Exact Layout & Read Length | Exact Run Count, Digestion Titers & Replicates | Total Raw Reads / Pairs (Uniquely Mapped) | **Naked-DNA MNase Control?** | Fatal Defect(s) for `EXP-4` |
|---|---|---|---|---|---|---|
| **Wheat `GSE153289` / `PRJNA564769`** (`Jordan et al. 2020`, *Genome Biol.*, `PMC7368981`) | *Triticum aestivum* cv. Chinese Spring (`AABBDD`, **`14.58 Gb`** `IWGSC v2.1`) | **`PAIRED`**, **`2 × 51 bp`** (HiSeq 2500; `100–200 bp` Pippin prep) | **`4` runs total** (`SRR10098331–34`, `GSM4639858–61`): `2` bio reps × `2` digests (`10 U/mL` light: `416.5M`, `429.1M`; `100 U/mL` heavy: `434.2M`, `469.9M`) | **`1,749,823,029`** raw pairs (`~1.20B` unique across all 4 runs = `68.6%`; `~620.3M` unique in heavy digest) | **`NO` (`0` runs; `kw="naked": 0 hits` in `PMC7368981`)** | **1.** `0` naked-DNA control (violates Astra's own MNase rotation gate!).<br>**2.** **`0.59–1.08` core `147 ± 5 bp` dyads / `145 bp` window / rep** (`99%` shot noise!).<br>**3.** Only `5,378` `1:1:1` triads expressed in leaf (`Ramírez-González 2018`). |
| **Cotton `PRJNA266265`** (`Wang et al. 2016`, *NAR*, `PMC4872108`) | **`Gossypium barbadense`** *(NOT *G. hirsutum* `TM-1` as cited in packet!!)* (`AADD`, **`~2.25 Gb`**) | **`PAIRED`**, **`~2 × 135–142 bp`** (`HiSeq 3000`, `150 bp` nominal; `100–200 bp` Pippin HT) | **`4` runs total** (`SRR3098079–82`): **`4` DIFFERENT stages (`0, 10, 20, 30 DPA` ovule/fiber)**, **`n = 1` replicate per stage!** (`53.8M`, `48.5M`, `39.6M`, `50.4M`) | **`192,324,181`** raw pairs across all 4 stages (`~48.1M`/stage; `~35.1M` unique/stage at `73%`) | **`NO` (`0` runs; `kw="naked": 0 hits` in `PMC4872108`; "control" was undigested nuclei on agarose gel!)** | **1.** Wrong species in packet (*G. barbadense*, not *G. hirsutum*).<br>**2.** **`n = 1` replicate per stage** (split-replicate EIV impossible!).<br>**3.** `0` naked-DNA control.<br>**4.** **`0.43–0.79` core dyads / `145 bp` window / stage**! |
| **Alternative Cotton `PRJNA529909`** (`Hu et al. 2024`, *MBE*, `PMC11140268`, `PMID: 38758089`, surfaced by ENA sweep) | *Gossypium hirsutum* adult leaf (`AADD`, **`~2.30 Gb`**) | **`PAIRED`**, **`2 × 150 bp`** (HiSeq 2500) | **`4` runs** (`SRR8837439/40/45/46`: light + heavy DNS-seq × `2` reps: `184.7M`, `111.4M`, `164.3M`, `224.9M`) | **`685,316,300`** raw pairs total (`~343M` heavy pairs; `~250M` unique heavy pairs) | **`NO` (`0` runs; `kw="naked": 0 hits` in `PMC11140268`)** | **1.** `0` naked-DNA control.<br>**2.** Still only **`~1.5–3.6` core dyads / `145 bp` window / rep** in heavy digest (`~20–180` qualifying indel loci). |
| **Alternative Wheat `PRJNA893232` (`Aikang 58`) / `PRJEB40620` / `PRJNA575739`** (ENA sweep) | *Triticum aestivum* (`14.58 Gb`) | `PRJNA893232`: `PE 2×150`; `PRJEB40620`: `PE ~2×38`; `PRJNA575739`: **`SINGLE`** | `PRJNA893232`: `2` heavy leaf reps (`268.9M`, `255.2M`); `PRJEB40620`: `n = 1` anther run (`1.62B`); `PRJNA575739`: `4` SE runs | `PRJNA893232` leaf heavy = `524.1M` pairs (shallower than `GSE153289`!) | **`NO` (`0` naked-DNA runs across all 20 wheat ENA runs)** | Shallower (`0.35–0.64` core dyads/rep), `n = 1` meiotic run, or `SINGLE`-end; `0` naked-DNA controls. |
| ***Xenopus laevis* `GSE75164` / `PRJNA302662`** (`Teperek et al. 2016`, *Genome Res.*) | *Xenopus laevis* (`L`/`S` allotetraploid, `~2.7 Gb`) | **`SINGLE` (`50 bp SE` across `6/6` MNase runs!!)** | `6` runs (`SRR2924663–68`, `GSM1944455–460`): `3` sperm reps (`178.8–202.0M`), `3` spermatid reps (`199.0–214.8M`) | `1,187.7M` **SE** reads total | **`NO` (`0` runs)** | **1.** **`50 bp SINGLE`-end** destroys `10.3 bp` rotational phase ($\exp(-4\pi^2\sigma^2/10.3^2) < 10^{-4}$).<br>**2.** Protamine-remodeled, transcriptionally silent sperm/spermatids (`0` active splicing!). |
| ***Brassica napus* (`AACC`)** (ENA sweep) | *B. napus* (`~1.1 Gb`) | N/A | **`0` MNase-Seq runs in ENA** | `0` | N/A | **No public MNase-Seq dataset exists** (plus diploid *B. oleracea* `bole` is `EXPOSED_DEV_CALIBRATION_ONLY`). |

---

### 2.2 Per-Locus Core-Dyad Depth, Homeolog SNP Assignment & Split-Replicate EIV Shot-Noise Proof

Even setting aside the fatal absence of naked-DNA controls, **basic sequencing-depth physics kills `EXP-4`**.

1. **Exact Per-Locus Core-Dyad Count Inside `[-260.5, -115.5]` (`W = 145 bp`):**
   - For rotational phase (`10.3 bp`) on PE-MNase, Astra's shared rules and `SCOOP_REVIEW.md` (`#23` §1.2) require strict **`147 ± 5 bp` (`142–152 bp`) core-length filtering** (`~19.1%` retention in general PE-MNase up to `~35.0%` in heavy mononucleosome-enriched digests; pooling `10 U/mL` light + `100 U/mL` heavy mixes sub-nucleosomal open-chromatin fragments with mononucleosomes!).
   - With `2 × 51 bp` PE reads (`102 bp` sequenced per `147 bp` fragment) at `~5%` intronic divergence between wheat A/B/D subgenomes (`2.5–4.5 MYA`), the probability of `>= 1` homeolog-diagnostic SNP in sequenced bases is `1 - 0.95^{102} = 99.5%` (in cotton at `~2.5%` divergence and `2 × 150 bp` overlapping the full `147 bp` core, `1 - 0.975^{147} = 97.6%`), and unique-alignment rate (`68.6%` wheat, `~73%` cotton) already absorbs multi-mapping losses across repetitive DNA.
   - **Resulting mean strict `147 ± 5 bp` core dyads per `145 bp` intronic window:**

| Dataset & Digest Slice | Unique PE Pairs | Mean Raw PE Frags / `145 bp` (Per Rep) | **Strict `147 ± 5 bp` Core Dyads / `145 bp` Total** | **Strict `147 ± 5 bp` Core Dyads / `145 bp` Per Replicate** | With `1.3×` Genic Enrichment (Per Rep) |
|---|---:|---:|---:|---:|---:|
| **Wheat `GSE153289` (Heavy `100 U/mL` ONLY, `2` reps)** | `620.3M` | `6.17` (`3.08`) | **`1.18 – 2.16`** | **`0.59 – 1.08`** | `0.77 – 1.40` |
| **Wheat `GSE153289` (Illegally pooling Light + Heavy, `2` reps)** | `1,200.4M` | `11.94` (`5.97`) | `2.28 – 4.18` | `1.14 – 2.09` | `1.48 – 2.72` |
| **Wheat `PRJNA893232` `Aikang 58` (Leaf Heavy, `2` reps)** | `366.8M` | `3.65` (`1.82`) | `0.70 – 1.28` | `0.35 – 0.64` | `0.45 – 0.83` |
| **Cotton `PRJNA266265` *G. barbadense* (`1` stage, `n = 1` rep)** | `35.1M` | `2.26` (`2.26`) | **`0.43 – 0.79`** | **`0.43 – 0.79`** *(no 2nd rep!)* | `0.56 – 1.03` |
| **Cotton `PRJNA266265` (Illegally pooling `4` DPA stages, `n = 1`)** | `140.4M` | `9.05` (`9.05`) | `1.73 – 3.17` | `1.73 – 3.17` *(no 2nd rep!)* | `2.25 – 4.12` |
| **Cotton `PRJNA529909` *G. hirsutum* (Leaf Heavy, `2` reps)** | `~250.2M` | `15.77` (`7.89`) | `3.01 – 5.52` | `1.51 – 2.76` | `1.96 – 3.59` |

2. **Exact Split-Replicate Errors-in-Variables (EIV) Variance Theorem:**
   - Astra's estimator fits $M_{\text{shift},i} - M_{\text{ref2},i} = \theta\,X_i + \varepsilon_i$, where $X_i = (e^{-i\omega d_i} - 1) M_{\text{ref1},i}$ uses an independent reference replicate `ref1` so measurement noise in `M_ref1` does not correlate with `-M_ref2`.
   - Let $m_i$ be the true physical `10.3 bp` complex Fourier moment at locus $i$, with RMS amplitude $S = \sqrt{\mathbb{E}[|m_i|^2]}$. On `142–152 bp` PE-MNase, `SCOOP_REVIEW.md` (`#23` §1.2) proved steric-end Debye–Waller attenuation caps rotational survival at $A_{\text{DW}} \approx 0.056\text{--}0.158$, so $S \in [0.05, 0.15]$ (with `S = 0.10` already optimistic for intronic DNA!).
   - With $n_{\text{rep}}$ core dyads in the `145 bp` window per replicate, the empirical moment $\hat{M} = n^{-1}\sum_{j=1}^n e^{-i\omega x_j}$ has Poisson shot-noise variance $\operatorname{Var}(\hat{M}\mid m_i) \approx 1/n_{\text{rep}}$ (and is undefined whenever $n_{\text{rep}} = 0$, which occurs at $e^{-1} = 36.8\%$ of wheat loci!).
   - **Naive OLS Attenuation:** $\kappa = S^2 / (S^2 + 1/n_{\text{rep}})$. At $n_{\text{rep}} = 1\text{--}2$ and $S = 0.10$, **OLS attenuates $\theta$ by `98.0%–99.0%`** ($\kappa = 0.0099\text{--}0.0196$)!
   - **Split-Replicate IV / EIV Standard Error:** Using `ref1` and `ref2` to de-attenuate by $\widehat{\operatorname{Cov}}(M_{\text{ref1}}, M_{\text{ref2}}) \approx S^2$, even in the best-case regime where **100%** of loci are exact half-turn shifts ($d = 5.15\text{ bp}$, $|e^{-i\omega d} - 1|^2 = 4$), the 1-df complex IV standard error is bounded below by:
     $$\operatorname{SE}(\operatorname{Re}\hat{\theta}_{\text{IV}}) \;\ge\; \frac{1}{2\, n_{\text{rep}}\, S^2\, \sqrt{N}}.$$
   - Under `pos_lab.inference_bounds.disk_tost_equivalence` (Berger's IUT one-sided directional quantile $z_{0.95} = 1.64485$, $r_{\text{upper},95} = \max_{\|u\|=1}[u^\top \hat{\theta} + 1.64485\sqrt{u^\top \Sigma u}]$), clearing Astra's proposed equivalence margin $\delta = 0.10$ at $\hat{\theta} = (0,0)$ requires $\operatorname{SE} < 0.10 / 1.64485 = 0.06080$, while achieving **`80%` Disk-TOST power** at $\theta = (0,0)$ (Rayleigh 80th percentile $\sqrt{-2\ln 0.20} = 1.79412$, requiring $(1.79412 + 1.64485)\operatorname{SE} \le 0.10$) demands $\operatorname{SE} \le 0.02908$:

| True Physical Rotational Amplitude $S$ | Core Dyads / Locus / Rep ($n_{\text{rep}}$) | Naive OLS Attenuation ($\kappa$) | Split-Rep IV $\operatorname{SE}(\operatorname{Re}\hat{\theta})$ at $N = 500$ | Split-Rep IV $\operatorname{SE}(\operatorname{Re}\hat{\theta})$ at $N = 5,000$ | **Min $N$ for Disk TOST at $\hat{\theta}=0$ ($\operatorname{SE} < 0.0608$)** | **$N$ Required for `80%` Disk-TOST Power ($\operatorname{SE} \le 0.0291$)** |
|---:|---:|---:|---:|---:|---:|---:|
| `0.05` (weak intronic) | `1.0` (Wheat `GSE153289`) | `0.0025` (`99.75%` loss) | `8.94` | `2.83` | **`10,822,174`** | **`47,306,229`** |
| `0.05` | `2.0` (Wheat pooled / Cotton leaf) | `0.0050` (`99.50%` loss) | `4.47` | `1.41` | **`2,705,543`** | **`11,826,557`** |
| **`0.10` (realistic PE-MNase)** | **`1.0` (Wheat `GSE153289`)** | **`0.0099` (`99.01%` loss)** | **`2.24`** | **`0.71`** | **`676,386`** | **`2,956,639`** |
| **`0.10`** | **`2.0`** | **`0.0196` (`98.04%` loss)** | **`1.12`** | **`0.35`** | **`169,096`** | **`739,160`** |
| `0.10` | `5.0` (deep leaf) | `0.0476` (`95.24%` loss) | `0.45` | `0.14` | **`27,055`** | **`118,266`** |
| `0.15` (upper ceiling) | `1.0` (Wheat `GSE153289`) | `0.0220` (`97.80%` loss) | `0.99` | `0.31` | **`133,607`** | **`584,028`** |
| `0.15` | `2.0` | `0.0431` (`95.69%` loss) | `0.50` | `0.16` | **`33,402`** | **`146,007`** |
| `0.15` | `20.0` *(requires `~10–20×` deeper new sequencing!)* | `0.3103` | `0.05` | `0.02` | `334` | `1,460` *(still exceeds surviving wheat/cotton `N_eff,dev`!)* |

**Takeaway:** At actual public wheat/cotton sequencing depths (`0.4–2.8` core dyads/locus/rep), **`EXP-4` is `98%–99.8%` Poisson shot noise** — its split-replicate IV confidence interval on $\theta$ spans **`±2.2 to ±4.4`** (completely unable to distinguish $\theta = 0$ from $\theta = 1$, let alone clear a `0.10` TOST disk!).

---

### 2.3 Exact `EXP-4` `N_eff,dev` Indel Attrition Cascade (Wheat & Cotton)

Even if someone spent `$100,000+` sequencing `20×` deeper PE-MNase + naked-DNA controls in wheat or cotton, **the genome simply does not contain `5,000` qualifying `4–6 bp` intronic indels**:

1. **Poisson Indel-Spacing Bottleneck:** Wheat diploid progenitors diverged `~2.5–4.5 MYA` (cotton diploid A/D progenitors `~5–10 MYA`). At angiosperm intronic indel rates of $\lambda_{\text{indel}} \approx 0.005\text{--}0.015\text{ indels/bp}$ (`5–15` indels/kb), where `~15%–20%` of indels are `4–6 bp` and `~40%–60%` of those are repetitive tandem/homopolymer tracts (leaving $f_{4\text{--}6,\text{nonrep}} \approx 0.075\text{--}0.120$ `[unverified projection]`):
   - Probability of **strictly ONE** non-repetitive `4–6 bp` indel inside the `40 bp` window `[-110.5, -70.5]`, **AND ZERO** indels across the `115 bp` conserved scoring tract `[-245.5, -130.5]` (`P(0 in 115 bp) = 0.178–0.563`): **`0.44%–1.11%`** per homeolog pair!
   - Enforcing **ZERO** length-perturbing indels in the `70 bp` acceptor/branchpoint zone `[-70.5, 0]` as well (`185 bp` total gapless span, `P(0 in 185 bp) = 0.062–0.397`): **`0.15%–0.78%`** per homeolog pair!

| Attrition Step | Hexaploid Wheat (`IWGSC`, `GSE153289` Leaf) | Allotetraploid Cotton (`PRJNA266265` *G. barbadense* / `PRJNA529909` *G. hirsutum*) | Basis / Citation |
|---|---:|---:|---|
| 1. Structural `1:1:1` triads / `1:1` homeolog pairs | `18,474` triads (`17,400` syntenic) | `~28,768` pairs | `Ramírez-González 2018` (*Science*); cotton TM-1/Gb synteny |
| 2. Expressed in assayed MNase tissue (`> 0.5 TPM` + shared RNA-seq splicing) | **`5,378`** (leaf network; up to `~11,000` broad 2-wk shoot `[unverified projection]`) | `~14,000–18,000` `[unverified projection]` | `Ramírez-González 2018` (`5,378` leaf triads; `17,753` all tissues) |
| 3. Internal RNA-seq-verified introns (`~3.5–4.0` internal introns/gene) | `~19,000–44,000` `[unverified projection]` | `~56,000–72,000` `[unverified projection]` | `~4.5–5.2` exons/gene (`IWGSC`; `G. barbadense` ref) |
| 4. Intron length `>= 300 bp` AND `> 500 bp` from TSS (`×0.25–0.40`) `[unverified projection]` | `~6,000–17,500` | `~14,000–25,000` | Median wheat intron `~130–140 bp` (mean `~500–630 bp`); cotton mean `~423–434 bp` |
| 5. Strictly ONE polarized non-rep `4–6 bp` indel in `[-110.5, -70.5]` + gapless `[-245.5, -130.5]` (& `[-70.5, 0]`) (`×0.004–0.025` triad / `×0.0015–0.011` pair) `[unverified projection]` | **`~50–440`** | **`~35–275`** | Exact Poisson calculation (`λ = 5–15` indels/kb, `f = 0.075–0.12`) |
| 6. `umap == 1`, reciprocal-mapping & allele-swap invariant, matched TE/methylation/expression, `1` locus/orthogroup (`×0.60–0.75`) `[unverified projection]` | `~40–330` | `~25–205` | `Jia 2025` (`PMC12177504`): `78.9%` wheat genes carry TEs within `2 kb`! |
| **7. `75% DEV` Split (`×0.75`) → Effective `N_eff,dev`** | **`~30–250`** *(20×–160× below `5,000`!)* | **`~20–180`** *(28×–250× below `5,000`!)* | **CATASTROPHIC SUB-FLOOR COLLAPSE** |

---

### 2.4 Exhaustive Rescue Audit for `EXP-4` (Why No Rescue Exists)

We checked every conceivable alternative shared-nucleus rescue and found **every single one dead**:
1. **Yeast F1 Hybrid (*S. cerevisiae × S. paradoxus*, `GSE22211` / `GSE18939`):** Entire yeast genome contains only `~283–296` introns (mostly `5'`-proximal ribosomal protein genes `< 200 bp` from TSS), `GSE18939`/`GSE22211` are `34–40 bp` SE-MNase (`SD = 25–30 bp` smoothing), AND both species are `EXPOSED_DEV_CALIBRATION_ONLY`.
2. **Mouse F1 Hybrid (`B6 × CAST`, `PRJNA514744` / `PRJNA292552`):** `PRJNA514744` (`SRR8842330`, `GSM3703848`) is `n = 1` testis run (`169.0M` PE pairs in `2.7 Gb` diploid genome → `~4.5` raw frags / `~0.9–1.5` core dyads per allele per `145 bp` window, of which only `~40–60%` overlap a B6/CAST SNP at `~1 SNP/130 bp`!), `0` naked-DNA control, `PRJNA292552` is `4.4×` shallower (`38M` pairs/rep), `mm9/mm10` `DEV` is `EXPOSED_DEV_CALIBRATION_ONLY`, and `~0.5 MYA` divergence (`~0.5–1` indel/kb) produces `< 0.1%` qualifying `4–6 bp` intronic indels (`N_eff,dev < 200` `[unverified projection]`).
3. ***Drosophila* F1 Hybrids (*D. mel × D. sim*):** **`0` public MNase-Seq runs in ENA**; `dm6`/`droSim1` are `EXPOSED_DEV_CALIBRATION_ONLY`; modal fly intron length is `~60–70 bp` (far below `300 bp`).
4. **Pooling All Non-`10n` Indels (`2–8 bp`, `12–18 bp`) Across Wheat + Cotton:** Multiplies qualifying indel yield by at most `~3×–4×` (leaving `N_eff,dev < 1,000` combined — still `> 5×` below `5,000`), while failing to fix either the **`0.4–2.8` core-dyads/locus shot-noise wall** or the **`0` naked-DNA control wall** (plus wheat + cotton provide only `2` independent polyploid origins!).

**Final Disposition for `EXP-4`:** **`HARD_KILL`.** Do not allocate Stage-0 engineering, AWS reprocessing, or calibration compute to `EXP-4`. The only physically viable route to test whether nucleosomes track displaced DNA vs a fixed landmark is a **within-genome *in vitro* SGD / chemical-cleavage or high-depth `> 50×` targeted synthetic/natural-indel assay** — none of which exists in public polyploid/F1 genome-wide MNase-Seq archives.
