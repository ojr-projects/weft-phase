# `Exp T-TSS` Stage 1 (`P0`) — Pre-Outcome Governance & Split-Lock Registration

> **GOVERNANCE STATUS:** **OUTCOME-BLIND `P0` PRE-REGISTRATION & SPLIT LOCK — COMPLETE (`2026-12-30`).**  
> **Strict Epistemic Receipt:** `outcome_blind = true` · `biological_outcomes_read = false` · `val_dev_sealed = true` · `vault_final_sealed = true` · **ZERO** TSS or physical nucleosome outcome files staged or read.  
> **Programmatic Generator:** [`investigations/tree_of_life/t_tss/build_p0_split_lock.py`](../../../investigations/tree_of_life/t_tss/build_p0_split_lock.py) (`590` LOC `<= 650`, `0` AST `assert`s, deterministic under `OMP_NUM_THREADS=1 /home/oliver/mamba/envs/analysis/bin/python3 -O`).  
> **Master Lock Artifact:** [`splits/T_TSS_STAGE1_SPLIT_LOCK.json`](../../../splits/T_TSS_STAGE1_SPLIT_LOCK.json) (`1,710,390` bytes, SHA256 `26130f94684e59fe2527d289ecf711c6e948fcd9afe1affe7e8a93daa73c205c`).  
> **Straddling-Orthogroup Exclusion Manifest:** `/home/oliver/data/weft_phase_ext/t_tss_stage1/refs/excluded_straddling_orthogroups.json` (SHA256 `655c7f6fcc0a5bc35791b93ca6f6abc6fd4c30ef595c74b5e3d78245c77bc221`).  
> **Staged Reference Footprint:** `7.5 GB` total in `/home/oliver/data/weft_phase_ext/t_tss_stage1/refs/` (reference FASTAs + GFF3 annotations + assembly reports + orthogroup manifest ONLY; well within the `15 GB` local scratch ceiling).

---

## 1. O.J.R. `2026-12-30` Pre-Outcome `P0` Governance Sign-Off

Every binding statistical, methodological, and vault-integrity contract for `Exp T-TSS` Stage 1 is frozen below strictly prior to reading any biological TSS or physical nucleosome positioning outcomes:

1. **Multi-Kingdom `5,000`-Unit Panel Registration & Compact-Genome Fallback Policy:**
   - Objective 4 evolutionary displacement confirmation registers a **multi-kingdom panel** pooling phylogenetically disjoint branches across **Metazoa** (`PAIR_MET_01` Macaque ↔ Baboon or CAGE-anchored `PAIR_MET_03` Macaque ↔ Dog ↔ Cow `CD4+`, gated on `< $1.50` `S1A-1` Micro-C/PRO-seq probe), **Archaeplastida / Plants** (`P_C01` Hexaploid Wheat `Chinese Spring` `A:B:D` rank-2 Helmert homeolog triads, gated on `S1A-2`), and **Fungi** (`PAIR_YEA_02_PE` *S. paradoxus* ↔ *S. mikatae* constitutive PE-MNase). Because cross-kingdom orthogroup overlap is identically zero ($\rho_{\text{og}} = 0$) and mandatory within-branch baseline centering drives $\rho_{\text{br}} \to 0$, the pooled panel clears the `N_eff,dev >= 5,000` track floor (`N_eff,dev = 7,252–8,644`).
   - **Compact-Genome Fallback Policy:** No single yeast branch (`~235–1,440` `DEV` units) or wheat triad set (`~1,000–3,500` `DEV` units) clears `5,000` standalone. Any arm or panel with $K_{\text{br}} < 20$ independent branches/studies carries mandatory **`scope = "panel_restricted"`**. If Mammalian `CD4+` fails its blinded `S1A-1` Micro-C reliability gate ($R_{\Delta,\text{tr}}(12\text{ bp}) < 0.40$), Wheat + Yeast alone (`N_eff,dev = 2,035–3,426`) **shall NOT** silently proceed under a `5,000`-unit claim — advancing requires either adding a replacement fresh large-genome PE-MNase sister pair or an explicit written pre-outcome O.J.R. floor waiver.
2. **Pre-Registered Practical Effect-Size Minimums (`P0` Floors):**
   - **Objective 2 (Zero-Shot Clade-Blind Physical Transfer):** Minimum practical mean log-score gain above nested `B0–B3` baselines **$\bar{g}_{\min} = +0.005\text{ nats/promoter}$** (plus paired `B4` matched-donor swap $> 0$ and `77/91`-rival off-band specificity pass).
   - **Objective 4 (Dual-Scale Evolutionary Displacement, `Frame-H` Swapped Estimators `(a)` & `(b')`):** Minimum practical cross-species swapped log-score contrast **$\Delta g_{AB,\min}^{\text{evo}} = +0.003\text{ nats/pair}$** AND minimum practical observed correlation **$r_{\text{obs},\min} = 0.08$** (evaluating all supported pairs as the sole primary test; zero filtering by $|\Delta\hat{\mu}|$ or observed shift magnitude; Wave-1 broken Estimator `(b)` permanently banned).
3. **Confirmatory Multiplicity Control (Holm-Bonferroni, Zero $\alpha$-Recycling):**
   - Primary confirmatory one-sided significance level **$\alpha = 0.025$** controlled via **Holm-Bonferroni step-down** across the registered multi-objective confirmatory family of size $M_{\text{fam}}$ (`M_fam = 2` for primary Obj 2 Transfer + Obj 4 Evolutionary Displacement; `M_fam = 4` if coarse/fine or `+1`/`-1` enter one joint confirmatory family), with **zero $\alpha$-recycling** from skipped or `UNMEASURABLE` (`Tier 3/4`) arms.
   - Objective 1 (`EXPOSED_CALIBRATION_ONLY` anchors) and Objective 3 (Stage-2 calibrated map-free resource) spend **zero confirmatory $\alpha$**.
4. **Frozen `pos_lab` (`102d0fc`), `Steer 243 Option (b)`, and `Steer 239` Enforcement:**
   - `investigations/tree_of_life/pos_lab/` is **strictly frozen and read-only at commit `102d0fc`** (Pass 47 `9aaedc6` clearance; all 8 `.py` file SHA256s pinned in `splits/T_TSS_STAGE1_SPLIT_LOCK.json`).
   - **`Steer 243 Option (b)` (O.J.R. `2026-12-30`):** All `fit_tss_dual_barrier` 95% confidence intervals are explicitly labeled **statistical-only** with a binding **`>= 15 bp` systematic model uncertainty** under unmodeled smooth background features (taller features could shift more). **Zero `<= 15 bp` exact-position or NFR-width difference claims** are permitted anywhere in `Exp T-TSS`.
   - **`Steer 239` (Pass 45):** Every parser loop enforces strict exact-string chromosome allow-listing (`SplitGuard.is_dev_chrom` as the very first statement inside every record loop; never case-folding, never stripping `chr`, rejecting any unlisted/random/alt/organellar/sex/sealed contig).
5. **Legacy Vault Non-Retroactivity & Standing Hard Refusals:**
   - Existing locks are inherited verbatim and never mutated: `splits/human_chrom_splits.tsv` (`ca1cb6c2...`, `11 DEV` autosomes only; `VAL_DEV`/`VAULT_FINAL` permanently spent), `splits/mouse_chrom_splits.tsv` (`f6c37789...`, `10 DEV` autosomes only; `VAL_DEV`/`VAULT_FINAL` sealed), `splits/yeast_chrom_splits.tsv` (`cfe12e12...`), and `investigations/tree_of_life/TOL_STAGE0_LOCK.json` (`e31a54e2...`, Maize `W22 v2` `DEV = chr1,4,7,10` inherited across all *Zea mays* builds `W22`/`B73`/`NAM`).
   - *S. cerevisiae* (`scer_R64`) is permanently **`WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY`** (due to `cal_c1_yeast_trna.py` reading `chrI–XVI`), and all `82` (`41` tRNA + `41` Pol II) `cal_c1` loci are registered in `scer_R64` and orthologous-masked out of fresh *Saccharomyces* `VAULT_FINAL` splits.
   - Permanent hard refusals remain active in `t_tss/guard.py` for *Conringia planisiliqua*, Rice `IRGSP-1.0` (`B2` `STOP_AT_INVENTORY`), `PRJNA893232` (`Aikang 58` cultivar mismatch), `GSE274066` (`FLC`-only targeted MNase), and all six banned circular/coarse TSS files.

---

## 2. Frozen Upstream Lock & `pos_lab` (`102d0fc`) Checksum Registry

| Pinned Asset | Exact SHA256 | Role |
|---|---|---|
| `splits/T_TSS_STAGE1_SPLIT_LOCK.json` | `26130f94684e59fe2527d289ecf711c6e948fcd9afe1affe7e8a93daa73c205c` | Master `P0` outcome-blind split lock (`18` organisms) |
| `/home/oliver/data/weft_phase_ext/t_tss_stage1/refs/excluded_straddling_orthogroups.json` | `655c7f6fcc0a5bc35791b93ca6f6abc6fd4c30ef595c74b5e3d78245c77bc221` | Pre-outcome straddling-orthogroup exclusion manifest |
| `splits/human_chrom_splits.tsv` | `ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338` | Immutable legacy Human 3-way split |
| `splits/mouse_chrom_splits.tsv` | `f6c3778967478020582f89b8be4047d74d55cdb88af9cf3ec939fd716cab1bad` | Immutable legacy Mouse 3-way split |
| `splits/yeast_chrom_splits.tsv` | `cfe12e12f8dea2c97e231829af65a233a0abd662e351ed43f32fd48a6ad7f3ab` | Immutable legacy Yeast 3-way split |
| `investigations/tree_of_life/TOL_STAGE0_LOCK.json` | `e31a54e296e971d7a0b4b087e7ef7a0471776a8086b510a770649d80ff44d48d` | Immutable Maize `W22 v2` & ToL Stage-0 lock |
| `pos_lab/__init__.py` (`102d0fc`) | `8b5f4b1e23fdaafba240cbeb2131ee010cb02092b573dc91e55e41cf2f44d0ef` | Frozen `pos_lab` read-only library |
| `pos_lab/array_fit.py` (`102d0fc`) | `4a1b16b89abae0b95c7f363a0eadc3dc91792bca75e19cbcbbfcd3f7fb6bc094` | Frozen `pos_lab` read-only library |
| `pos_lab/calibrate_physical_dyads.py` (`102d0fc`) | `d52ef53f3204e3c3a4a7595e844a1396e9ae2c4a8e9d8ade326e89ac89d94d4c` | Frozen `pos_lab` read-only library (never imported by `t_tss/`) |
| `pos_lab/incoh_power.py` (`102d0fc`) | `55d89da6d443185c3e1beeb330d279ca60eb56fdff30ba5f70b91aab4df6337d` | Frozen `pos_lab` read-only library |
| `pos_lab/inference_bounds.py` (`102d0fc`) | `81e6d06e2926c391de097ed5fdb3252a46513d259f404416ee1283a082cb47ff` | Frozen `pos_lab` read-only library |
| `pos_lab/masking_gls.py` (`102d0fc`) | `3523311722dda60b4db5391308d705c84ed42fb30b5b4d19350add747f18f8c0` | Frozen `pos_lab` read-only library |
| `pos_lab/profiles.py` (`102d0fc`) | `9abae50c12d4ba14ac1d6289add716889fc0403c7f7a5d3e49508ca4dc489b44` | Frozen `pos_lab` read-only library |
| `pos_lab/self_calibrate.py` (`102d0fc`) | `e8135263a15b87109b2f2d67d11bd73e8275a57fe1d28b6aebdac815048ed107` | Frozen `pos_lab` read-only library |

---

## 3. Master 18-Organism Split-Lock & Reference FASTA/GFF3 Registry

All chromosome lengths, bp fractions, macro-block counts, and SHA256 hashes below were computed directly from the actual compressed `.fa.gz`/`.fna.gz` and `.gff.gz`/`.gtf.gz` files by `build_p0_split_lock.py` (`straddling_ortholog_rate = 0.000`, `val_dev_sealed = true`, and `vault_final_sealed = true` across every row):

| `species_key` | TaxID | Assembly | Exposure Role | Chrs (`DEV/VAL/VLT`) | `DEV` bp (%) | `VAULT` bp (%) | `VAULT` Blocks | FASTA SHA256 (16 hex) | GFF3/GTF SHA256 (16 hex) |
|---|---:|---|---|---|---:|---:|---:|---|---|
| **`spar`** | `27291` | `GCF_002079055.1` (`ASM207905v1`) | `FRESH_75_25_ELIGIBLE` | `12 / 0 / 4` | `9,366,713` (`77.92%`) | `2,654,615` (`22.08%`) | `28` (`100 kb`) | `e0be773e187be52c` | `a406137ddc4252c9` |
| **`smik`** | `114525` | `GCF_947241705.1` (`IFO1815`) | `FRESH_75_25_ELIGIBLE` | `12 / 0 / 4` | `8,957,970` (`74.00%`) | `3,146,901` (`26.00%`) | `34` (`100 kb`) | `1860243a89381be7` | `4ed56f0b8becf674` |
| **`skud`** | `114524` | `GCF_947243785.1` (`IFO1802`) | `FRESH_75_25_ELIGIBLE` | `12 / 0 / 4` | `9,301,422` (`78.07%`) | `2,612,354` (`21.93%`) | `28` (`100 kb`) | `3c16e282e1b5f307` | `486f543d1c5fb5aa` |
| **`suva`** | `230603` | `GCA_947243795.1` (`ZP964`) | `FRESH_75_25_ELIGIBLE` | `12 / 0 / 4` | `8,960,265` (`76.48%`) | `2,755,015` (`23.52%`) | `29` (`100 kb`) | `f00f513b2f40c304` | `6a2483f057d82ca5` |
| **`crei`** | `3055` | `GCF_000002595.2` (`v5.5`) | `FRESH_75_25_ELIGIBLE` | `14 / 0 / 3` | `81,908,208` (`75.22%`) | `26,987,995` (`24.78%`) | `272` (`100 kb`) | `b82e27092efdea97` | `354e4a27413f368f` |
| **`taes_cs`** | `4565` | `GCF_018294505.1` (`IWGSC v2.1`) | `FRESH_75_25_ELIGIBLE` | `15 / 0 / 6` | `10,378,465,379` (`72.96%`) | `3,847,247,564` (`27.04%`) | `3,850` (`1 Mb`) | `1dcc10aff3687802` | `b0269672ce0af2b0` |
| **`mmul`** | `9544` | `GCF_003339765.1` (`Mmul_10`) | `FRESH_75_25_ELIGIBLE` | `15 / 0 / 5` | `2,035,857,953` (`75.72%`) | `652,975,782` (`24.28%`) | `1,308` (`500 kb`) | `24598acaa632972b` | `ea0bdd44aa4556b7` |
| **`panu`** | `9555` | `GCF_000264685.3` (`Panu_3.0`) | `FRESH_75_25_ELIGIBLE` | `15 / 0 / 5` | `1,963,685,635` (`75.71%`) | `630,105,057` (`24.29%`) | `1,262` (`500 kb`) | `2fd19a90ab0fbc38` | `b361fe3e8f4c63b2` |
| **`cfam`** | `9615` | `GCF_000002285.3` (`CanFam3.1`) | `FRESH_75_25_ELIGIBLE` | `28 / 0 / 10` | `1,651,851,609` (`74.96%`) | `551,913,233` (`25.04%`) | `1,108` (`500 kb`) | `00e17505ae262826` | `29c8da947aadfc8e` |
| `hg38` | `9606` | `GCF_000001405.40` (`hg38`) | `EXPOSED_CALIBRATION_ONLY` | `11 / 6 / 5` | `1,470,666,594` (`51.15%`) | `675,912,099` (`23.51%`) | `1,349` (`500 kb`) | `c1dd87068c254eb5` | `d620d548ad23dad6` |
| `mm10` | `10090` | `GCF_000001635.26` (`GRCm38.p6`) | `EXPOSED_CALIBRATION_ONLY` | `10 / 5 / 4` | `1,280,349,608` (`51.99%`) | `540,417,198` (`21.94%`) | `1,079` (`500 kb`) | `1c03e17fcff1b6c8` | `acfc6497c3e3c140` |
| `mm9` | `10090` | `GCF_000001635.18` (`mm9 DEV`) | `EXPOSED_CALIBRATION_ONLY` | `10 / 5 / 4` | `1,288,171,422` (`52.10%`) | `541,799,363` (`21.91%`) | `1,083` (`500 kb`) | `37daa3438e45d560` | `null` |
| `scer_R64` | `559292` | `GCF_000146045.2` (`R64`) | `WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY` | `8 / 4 / 4` | `5,337,078` (`44.21%`) | `2,613,429` (`21.65%`) | `24` (`100 kb`) | `1ec41f951b35f275` | `bbcb56dec2d2a001` |
| `spom` | `284812` | `GCF_000002945.1` (`ASM294v2`) | `EXPOSED_CALIBRATION_ONLY` | `3 / 0 / 0` | `12,571,820` (`100.00%`) | `0` (`0.00%`) | `0` | `ded51f0ece734316` | `c67d6cddc753f4f6` |
| `atha_TAIR10` | `3702` | `GCF_000001735.4` (`TAIR10.1`) | `EXPOSED_CALIBRATION_ONLY` | `5 / 0 / 0` | `119,146,348` (`100.00%`) | `0` (`0.00%`) | `0` | `a182f3c71662973d` | `d6a3aa3c00df97cf` |
| `dm6` | `7227` | `GCF_000001215.4` (`dm6`) | `EXPOSED_CALIBRATION_ONLY` | `5 / 0 / 0` | `110,338,337` (`100.00%`) | `0` (`0.00%`) | `0` | `2fcace3b24c50300` | `null` |
| `ce11` | `6239` | `GCF_000002985.6` (`WBcel235`) | `EXPOSED_CALIBRATION_ONLY` | `5 / 0 / 0` | `82,553,665` (`100.00%`) | `0` (`0.00%`) | `0` | `b5f80e37d22eb8f1` | `null` |
| `zmays` | `4577` | `GCA_001644905.2` (`W22 v2`) | `PARTIAL_DEV_LOCKED` | `4 / 3 / 3` | `896,068,345` (`42.24%`) | `575,947,693` (`27.15%`) | `575` (`1 Mb`) | `ee7c5bd95103c9d7` | `null` |

---

## 4. Fresh `75/25` Exact `VAULT_FINAL` Assignments & Zero-Straddling Exclusion Accounting

1. **Four Fresh *Saccharomyces* Sisters (`spar`, `smik`, `skud`, `suva`, Synteny-Locked to `sacCer3` `VAULT_FINAL = chrII, chrVI, chrX, chrXIV`):**
   - `spar` `VAULT_FINAL`: `NC_047488.1` (`chrII`), `NC_047492.1` (`chrVI`), `NC_047496.1` (`chrX`), `NC_047500.1` (`chrXIV`) — `4,872` matched CDSs, `26` pre-mask straddling orthologs + `23` `cal_c1` `VAULT` orthologs masked $\implies$ **`0.000%` straddling**.
   - `smik` `VAULT_FINAL`: `NC_079257.1` (`chr2/II`), `NC_079261.1` (`chr6/VI`), `NC_079265.1` (`chr10/X`), `NC_079269.1` (`chr14/XIV`) — `4,562` matched CDSs, `318` pre-mask `chrVI/VII/XVI`-translocation straddling orthologs + `33` `cal_c1` `VAULT` orthologs masked $\implies$ **`0.000%` straddling**.
   - `skud` `VAULT_FINAL`: `NC_079273.1` (`chrII`), `NC_079277.1` (`chrVI`), `NC_079281.1` (`chrX`), `NC_079285.1` (`chrXIV`) — `4,393` matched CDSs, `27` pre-mask straddling orthologs + `23` `cal_c1` `VAULT` orthologs masked $\implies$ **`0.000%` straddling**.
   - `suva` `VAULT_FINAL`: `OX365931.1` (`chr4/scerII`), `OX365933.1` (`chr6/VI`), `OX365937.1` (`chr10/X`), `OX365941.1` (`chr14/XIV`) — `4,221` matched CDSs, `309` pre-mask `chrII/IV`-translocation straddling orthologs + `12` `cal_c1` `VAULT` orthologs masked $\implies$ **`0.000%` straddling**. Note: cached `suva.genomic.gff.gz` (`GCA_947243795.1`) was verified to carry `5,891` genes / `5,776` CDSs / `292` tRNAs natively (no secondary YGOB download required).
   - Exact `82` (`41` isolated tRNA + `41` GC-matched Pol II) `cal_c1_yeast_trna.py` loci are recorded in `scer_R64.cal_c1_yeast_trna_loci` and masked with `±2,000 bp` halos via orthologous CDS/flanking-CDS anchors across all four sisters.
2. ***Chlamydomonas reinhardtii* (`crei`, `GCF_000002595.2` `v5.5`):**
   - Greedy size-balanced `75/25` partition across the `17` nuclear chromosomes (`36` unplaced scaffolds + organellar sequences excluded): `VAULT_FINAL` = `NC_057004.1` (`chromosome_1`), `NC_057005.1` (`chromosome_2`), `NC_057015.1` (`chromosome_12`) = `24.78%` bp (`272` `100-kb` macro-blocks).
3. **Hexaploid Wheat `Chinese Spring` (`taes_cs`, `GCF_018294505.1` `IWGSC CS RefSeq v2.1`):**
   - Canonical public NCBI RefSeq `IWGSC CS RefSeq v2.1` assembly (`21` nuclear chromosomes `1A..7D` + `103,793` protein-coding genes; note `GCA_903993795.1` is cultivar `Jagger`, NOT Chinese Spring, and was excluded).
   - Homoeologous-group lock: `DEV` = Groups `1, 2, 3, 4, 7` (`15` chroms `NC_057794.1–NC_057805.1, NC_057812.1–NC_057814.1`, `72.96%` bp); `VAULT_FINAL` = Groups `5, 6` (`6` chroms `NC_057806.1–NC_057811.1` = `5A, 5B, 5D, 6A, 6B, 6D`, `27.04%` bp, `3,850` `1-Mb` macro-blocks); `NC_036024.1` (`MT`) + `91,567` unplaced scaffolds excluded by strict allow-list; **`0.000%` `1:1:1 A:B:D` triad straddling**.
4. **Mammalian Trio (`mmul` `Mmul_10`, `panu` `Panu_3.0`, `cfam` `CanFam3.1` — Joint Syntenic-Orthogroup `75/25` Min-Cut):**
   - Global exact search over `1:1` named autosomal protein-coding orthologs (`15,634` shared `mmul ↔ panu`; `14,992` shared `mmul ↔ cfam`), preserving the `mmul chr2 ↔ panu chr11` translocation inside the same split:
     - `mmul` `VAULT_FINAL` (`5` autosomes, `chr2, 4, 11, 17, 19`): `NC_041755.1, NC_041757.1, NC_041764.1, NC_041770.1, NC_041772.1` (`24.28%` bp, `1,308` `500-kb` blocks).
     - `panu` `VAULT_FINAL` (`5` autosomes, `chr2, 4, 11, 17, 19`): `NC_018153.2, NC_018155.2, NC_018162.2, NC_018168.2, NC_018170.2` (`24.29%` bp, `1,262` `500-kb` blocks).
     - `cfam` `VAULT_FINAL` (`10` autosomes, `chr1, 12, 20, 22, 23, 26, 27, 33, 34, 35`): `NC_006583.3, NC_006594.3, NC_006602.3, NC_006604.3, NC_006605.3, NC_006608.3, NC_006609.3, NC_006615.3, NC_006616.3, NC_006617.3` (`25.04%` bp, `1,108` `500-kb` blocks).
   - Pre-outcome exclusion of `7` `PAIR_MET_01` (`0.045%`) and `827` `PAIR_MET_03` (`5.52%`) translocation-straddling orthogroups (`834` unique symbols in `excluded_straddling_orthogroups.json`) yields **`straddling_ortholog_rate = 0.000`** across both pairs while retaining **`15,627`** `PAIR_MET_01` orthologs and **`14,165`** `PAIR_MET_03` orthologs (`10,706` `DEV` / `3,459` `VAULT_FINAL` = `24.42%` `VAULT` gene share).

---

## 5. Verification & Deterministic Regeneration Receipt

- **Command:** `OMP_NUM_THREADS=1 /home/oliver/mamba/envs/analysis/bin/python3 -O investigations/tree_of_life/t_tss/build_p0_split_lock.py`
- **Code Hygiene:** `590` LOC (`<= 650` cap), `0` AST `assert` statements, zero mutations to `pos_lab/`, `splits/{human,mouse,yeast}_chrom_splits.tsv`, or `TOL_STAGE0_LOCK.json`.
- **Live Integration Verification:**
  - `SplitGuard()` loaded all `18` registered genomes directly from `splits/T_TSS_STAGE1_SPLIT_LOCK.json` (`53/53` strict `Steer 239` allow-list checks PASS; mammal straddling symbol & `spar` `cal_c1` locus exclusion checks PASS).
  - `OMP_NUM_THREADS=1 /home/oliver/mamba/envs/analysis/bin/python3 -O -m unittest -v tests/test_t_tss_p1_adversarial.py`: **`9/9` PASS (`1.844 s`)** against the live lock file.
