# Experiment A (Maize *Mu*, `GSE279993` + W22 v2) — Order 1 Blind Provenance, Ascertainment, Steer 155/158/159/160/173 Audit & Exact Genome-Wide `E4_gw` Opportunity Contract

**Regenerating script:** [`investigations/tree_of_life/exp_a_blind_opportunity.py`](../investigations/tree_of_life/exp_a_blind_opportunity.py)  
**Verified JSON artifact:** [`results/tol_exp_a_blind_opportunity.json`](../results/tol_exp_a_blind_opportunity.json) (`TOL_EXP_A_BLIND_OPPORTUNITY_v3_E4_GW`)  
**Lock & guard status:** `TOL_STAGE0_LOCK_v1` enforced under `python3 -O` (`0` AST `assert` statements). **Hard seal on events & outcomes:** `VAL_DEV` (`chr2,5,8`) and `VAULT_FINAL` (`chr3,6,9`) event rows are skipped at CSV parser entry (`1,316,184` sealed rows skipped, **`0` held-out event rows read**; `0` non-`DEV` candidate features stored; `0` non-`DEV` outcomes computed).  
**O.J.R. FASTA-only genome-wide 31-mer authorization (`2026-12-28 16:39 UTC`, Steers 158 & 189):** W22 v2 reference FASTA sequence **ONLY** was streamed across all `191` contigs (`chr1–10` + `181` unplaced scaffolds; `187` non-`DEV` contigs = `1,237,811,883 bp`) purely to compute an exact genome-wide canonical `31-mer` uniqueness mask (`E4_gw`) for `DEV` (`chr1, chr4, chr7, chr10`) positions, independently verified with **`0 / 1,000` mismatches** (`39,826` distinct `31-mers`) by a whole-genome shift-loop brute-force check (`Pass E`). **Temporary scratch-file disclosure (Steer 189):** during this build, temporary non-`DEV` `31-mer` partition/scratch files (`_tmp_nondev_kmer_p00.bin`..`_tmp_nondev_kmer_p63.bin`) were written to temporary storage and deleted immediately after filtering `DEV` uniqueness; **zero non-`DEV` sequence, feature, or outcome is retained in `dev_opportunity_v2/`**.  
**Frozen Corduroy binary:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`, untouched).  
**Phase-outcome blindness & Steer 159 disclosure:** `real_10_3bp_phase_outcomes_computed = false`. Zero `10.3 bp` or nucleosome-band flanking harmonic calculations were imported, defined, computed, or cached anywhere. **Explicit disclosure (Steer 159):** local per-offset base composition (`per_offset_pm15`, offsets `[-15, +15]` around `center = start + 4`) was inspected on `DEV` observed events to map the target motif boundary; under the O.J.R.-authorized **`±10` primary mask** (`21 bp`, `124` of `146` dinucleotide steps retained), the entire `±8..±10` palindromic shoulder is masked out, `10` retained steps (`±11..±15`, flat background) lie inside the inspected `±15` window, and **`±15`** (`31 bp`, `114` of `146` steps retained) is the zero-inspected outer boundary check.  
**Compute profile:** `OMP_NUM_THREADS=4`, `python3 -O`, elapsed **`708.34 s`** (including `213.41 s` independent whole-genome brute-force verification), peak RSS **`1.8364 GB` decimal** (`< 2.5 GB` ceiling).

---

## Executive Verdict (Order 1 · Blind · Upgraded to `E4_gw`)

1. **Stage-1 cross-sample border aggregation failed outside `1p/1t`:** Across all `890,236` active non-`MI` canonical `9-bp` `DEV` rows, **`70,631 / 245,533` (`28.77%`)** of Stage 1's global `concordant_both_borders` rows had left and right borders exclusively in **different biological samples** (including `52.85%` of `1_plant_multi_tissue` and `55.67%` of `multi_plant_2` rows). Inside `1_plant_1_tissue` (`83,614`), `0` rows paired across different biological samples, though **`2,433` (`2.91%`)** paired a left border in a parent library (`L74`, `L75`, or `P79`) with a right border in its verified technical replicate (`L74T`, `L75T`, or `P79T`).
2. **Sample identities (`L75T`, `P99`) reconciled like-for-like (Steer 160):** On the like-for-like all-`>= 20`-read Jaccard metric, `L75T` (`GSM8585307`, GEO title `ND58-76`) matches **`L75` (`ND58-75`)** at **`0.75340`** (`498` shared) vs `0.01068` (`8` shared) with `L76`, and `P99` (`GSM8585334`, GEO title `ND58-85`) matches **`E99` (`ND58-99`)** at **`0.05677`** (`26` shared) vs **`0.01862`** (`21` shared) with `E85` and **`0.01926`** (`14` shared) with `P85` (`~3.0x` higher on the identical denominator); on the separate private-germline (`2..6` non-`T` cols `>= 20` reads) metric, `P99` and `E99` are reciprocal #1 partners (`9` shared sites, `Jaccard = 0.1579`). Both GEO SOFT plant-ID mismatches are therefore **probable typos**.
3. **Steer 155 (`bound_B` hotspot loss, non-family sharing, read-depth breakdown & same-coordinate weighting):**
   - Against **all-concordant (`bound_C`) `500-bp` tile burden** (`1 -> 2–5 -> 6–10 -> 11–25 -> 26–50 -> 51+` events/tile), `bound_B_primary` retention falls monotonically from **`99.06%`** to **`33.16%`** (`98.97% -> 32.55%` on `E4_gw`), while `singleton_1p1t` falls much more steeply from **`84.35%`** to **`8.29%`** (`82.76% -> 8.02%` on `E4_gw`).
   - Of the `74,590` raw (`66,653` `E4_gw`) events excluded from `bound_B` (`bound_C - bound_B`), **`52,494 / 74,590` (`70.38%`; `46,892 / 66,653 = 70.35%` `E4_gw`)** occur at multi-tissue sites where max single-tissue read depth is `< 20` reads, whereas the `n50 >= 2` clause accounts for only **`1,293` (`1.73%`; `1,140 = 1.71%` `E4_gw`)** events. Moreover, excluded events are shared almost identically across families (`ND58 x ND67 = 64.634` vs `ND58 x ND58 = 68.019` per `10^6`, ratio `0.9502`; `E4_gw`: `72.094` vs `76.045`, ratio `0.9480`), proving the excluded set is NOT purely inherited family lines. The excluded category is therefore renamed **`"possible inherited or recurrent"`**.
   - Within `E4_gw`-eligible `bound_B_primary_ts` (`150,529` events across `134,066` unique coordinates), **`19.49%`** (`29,344`) of events share an exact coordinate with another plant, yielding a worst-case variance multiplier **`sum(c^2)/sum(c) = 1.28371`** (`1.28217` for `bound_B_primary_all`; `2.62665` for `bound_C_all`; `1.00000` for `singleton_1p1t`). We freeze **`bound_B_primary_ts` equal plant-event weight (`1.0`, `100-kb` block clustering)** alongside mandatory co-reported sensitivities: **`1/m_coord` unique-coordinate weighting**, **`singleton_1p1t`**, **`bound_B_strict`**, and **`bound_C`**.
4. **Extended target motif footprint & O.J.R.-authorized `±10` primary mask (Steers 156 & 159):** Local `[-15, +15]` profiling on `E4_gw` events confirms the `~15-bp` palindrome peaks outside the `9-bp` TSD at **`±6`** (`KL_tile = 0.20486 / 0.20055` `singleton`, `0.30265 / 0.30027` `bound_B`) and **`±7`** (`0.12352 / 0.12235` `singleton`, `0.16583 / 0.16917` `bound_B`), followed by a symmetric **`±8..±10`** shoulder (`0.00584–0.00806 bits` `singleton`, **`0.00791–0.01108 bits` `bound_B`**) that drops to flat background (`<= 0.00200` `singleton`, `<= 0.00380` `bound_B`) by `±11`. Under the **O.J.R.-authorized `±10` primary mask** (`124/146` steps), the shoulder is fully excluded; `±7`, `±8`, and the zero-inspected outer boundary **`±15`** (`114/146` steps) are retained as sensitivities.
5. **Exact genome-wide `E4_gw` opportunity contract (Steer 158) & Steer 173 border-stratum cache:** Upgrading from `DEV`-only to exact genome-wide (`191` contigs) `31-mer` uniqueness removes **`37,093,687 / 323,994,609` (`11.45%`)** cross-split duplicate `31-mers`, trimming `DEV` `E4` candidate space from `169,775,553 bp` (`18.95%`, `E4_dev`) to **`157,919,122 bp` (`17.62%`, `E4_gw`, `-6.98%`; `560,505` tiles with `m >= 2`)**, and trimming observed events by `~1.9%`: `bound_B_primary_ts` `153,424 -> 150,529` (`-1.89%`, `133,077` informative risk sets), `bound_B_primary_all` `154,255 -> 151,346`, `singleton_1p1t` `75,742 -> 74,209` (`-2.02%`, `71,173` informative risk sets). All 5 core `dev_opportunity_v2/` caches are rebuilt under `E4_gw`, plus the new blinded Steer 173 cache **`dev_border_strata.npz`** (`1,219,603` `E4_gw` rows: `500,809` `left_only`, `500,795` `right_only`, `217,999` `concordant`, matching `dev_events_common_contract.npz` 1:1).

---

## 1. Border Concordance, CSV Integrity & Sample Reconciliation

### 1.1 CSV Schema & `Combined` vs `Left + Right` Integrity (`DEV` = `chr1, chr4, chr7, chr10`)
- All three `GSE279993` CSVs (`Combined`, `Left_Border`, `Right_Border`) share identical 57-column headers (`56` sample columns: `46` active [`43` parent biological samples + `3` active technical replicates `L74T, L75T, P79T`], `4` `MuInactive` leaf controls [`MI1, MI2, MI3, MI3T`], `6` `L79`/`L83` dilution series mixed with `MI3`).
- `DEV` row accounting: `936,585` raw `DEV` rows (`1,316,184` sealed `VAL_DEV`/`VAULT_FINAL` rows skipped at parser entry by `tol_guard`; `1,081` unplaced scaffold rows skipped; **`0` held-out event rows read**) -> `2` scientific-notation coordinate rows excluded (`chr1:20000008,2e+07`, `chr1:236000008,2.36e+08`) -> `936,531` canonical `9-bp` TSD rows (`c1 - c2 == 8`; `52` non-canonical) -> `46,175` zero-active rows (`40,459` dilution-only non-`MI`) and `120` `MuInactive` (`MI`) background overlaps -> **`890,236` active non-`MI` canonical `9-bp` rows**.
- Across all `936,583` numeric `DEV` rows, `Combined == Left + Right` holds on **`936,518`** rows; on all **`65 / 65` (`100%`)** discrepant rows (`0.0069%`), `Combined == 2 * max(Left, Right)` exactly. Border concordance reads `Left_Border` and `Right_Border` directly per biological sample.

### 1.2 Stage-1 Global Border Pairing vs Exact Same-Biological-Sample Concordance

| Stage-1 lineage category (`890,236` active non-`MI` rows) | Total rows | Stage-1 global `any_L & any_R` | Same bio sample `L_b>0 & R_b>0` | Same single CSV col `L_j>0 & R_j>0` | Cross-tech-rep only (`T`-pair) | **Cross-bio-sample false pair** | False-pair % of Stage-1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1_plant_1_tissue` | `672,422` | `83,614` | `83,614` | `81,181` | `2,433` | **`0`** | `0.00%` |
| `1_plant_multi_tissue` | `3,447` | `1,981` | `934` | `907` | `27` | **`1,047`** | **`52.85%`** |
| `multi_plant_2` | `110,932` | `67,739` | `30,029` | `29,192` | `837` | **`37,710`** | **`55.67%`** |
| `multi_plant_3plus` | `103,435` | `92,199` | `60,325` | `59,167` | `1,158` | **`31,874`** | **`34.57%`** |
| **ALL active non-`MI`** | **`890,236`** | **`245,533`** | **`174,902`** | **`170,447`** | **`4,455`** | **`70,631`** | **`28.77%`** |

### 1.3 Empirical Reconciliation of `L75T`, `P99`, Technical Replicates & Dilutions (Steer 160 Like-for-Like Comparison)

| Sample / Pair | GEO SOFT metadata | All-sites overlap (`inter`, `Jaccard`) | **All `>= 20`-read overlap (`inter`, `Jaccard` — like-for-like)** | Separate private-germline (`>= 20`, `2..6` non-`T` cols) / Exclusive-2-col evidence | Reconciliation Verdict |
|---|---|---:|---:|---|---|
| **`L75T` vs `L75`** (`ND58-75`) | `GSM8585307`: `"Leaf 75 Technical Replicate, MuActive Plant ND58-76"` | `18,218` (`0.17595`) | **`498` (`0.75340`)** | `5,381` exclusive 2-col (`463` `>=20`-read `2..4`-col) vs `<= 8` any other | **Technical replicate of `L75` (`ND58-75`)**; collapse into `L75`. GEO `ND58-76` is a **probable typo**. |
| `L75T` vs `L76` (`ND58-76`) | *(GEO-implied plant)* | `4,842` (`0.05564`) | `8` (`0.01068`) | Matches unrelated `L75` vs `L76` (`0.05497` all, `0.00885` `>=20`) | Rules out `ND58-76`. |
| **`P99` vs `E99`** (`ND58-99`) | `GSM8585334`: `"Pollen 99, MuActive Plant ND58-85"` | `2,448` (`0.04375`) | **`26` (`0.05677`)** *(`3.05x` vs `E85`, `2.95x` vs `P85`)* | **Separate private-germline metric:** reciprocal #1 match (`9` shared, `Jaccard = 0.1579`, vs `#2` `L74` `0.0508`) | **Pollen from `ND58-99`**; GEO `ND58-85` is a **probable typo**. |
| `P99` vs `E85` / `P85` (`ND58-85`) | *(GEO-implied plant)* | `3,978` (`0.04806`) / `1,837` (`0.04355`) | **`21` (`0.01862`)** / **`14` (`0.01926`)** | Neither `E85` nor `P85` in top-5 private-germline partners (`P85` matches `E85`) | Rules out `ND58-85`. |
| `L74T` vs `L74` (`ND58-74`) | `GSM8585305` tech rep | `11,152` (`0.14700`) | **`306` (`0.68610`)** | `3,215` exclusive 2-col (`282` `>=20`-read) | Verified tech rep; collapse into `L74`. |
| `P79T` vs `P79` (`ND58-79`) | `GSM8585331` tech rep | `127` (`0.07669`) | **`20` (`0.95238`)** | `35` exclusive 2-col (`20/21` `>=20`-read) | Verified tech rep; collapse into `P79`. |
| `MI3T` vs `MI3` (`ND59-3`) | `GSM8585319` tech rep | `11` (`0.01423`) | **`3` (`1.00000`)** | Retained in `MuInactive` background exclusion | Verified inactive tech rep. |
| `L79` / `L83` `3x/10x/30x` dilutions | `GSM8955368–73` mixed w/ `MI3` | `17,932` (`3x L79`), `14,846` (`3x L83`) | `339/342` (`3x L79`), `203/203` (`3x L83`) | `40,459` dilution-only non-`MI` rows excluded from active primary | Technical dilutions mixed with `MI3`; excluded from active bio samples. |

---

## 2. Endpoint Ladder, Steer 155 Audit (`bound_B` Hotspot Loss, Non-Family Sharing & Weighting)

Every active concordant plant-level event (`L_b > 0 & R_b > 0` within at least one biological sample of that plant) is collapsed to **1 event per plant per coordinate** (`multi_tissue_shared` within a plant is tracked explicitly with `bio_idx = -1` and never arbitrarily assigned to a single tissue). Because the Steer 155 audit below proves that events excluded from `bound_B` mix strong insertion hotspots with potential shared/pre-existing copies rather than purely family-inherited lines, the excluded `bound_C - bound_B` stratum is labeled **`"possible inherited or recurrent"`**:

- **Registered Stage-1 Screen (`singleton_1p1t`):** `n_plants_any == 1` and `n_tissues_any == 1`, same-bio concordant both borders.
- **Bound A (`bound_A_1p_collapsed`):** `n_plants_any == 1`, collapsing within-plant multi-tissue detections (`934`) to 1 plant event.
- **Bound B Primary (`bound_B_primary`, primary tissue-specific endpoint `bound_B_primary_ts`):** Excludes `"possible inherited or recurrent"` coordinates (`n_plants_any >= 2` AND `[any_plant_multitissue_any OR n_plants_with_ge50_reads >= 2]`), retaining `1` concordant event per plant at remaining loci.
- **Bound B Strict (`bound_B_strict`):** Additionally excludes `n_plants_any >= 6`, any multi-tissue site, or `>= 2` plants with `>= 20` reads.
- **Bound C (`bound_C_all_concordant_plant` / `bound_C_all_ts`):** Upper bound retaining `1` concordant event per plant across all non-`MI` coordinates regardless of cross-plant sharing.

### 2.1 Exact Event Counts & Sensitivity Exclusions (`DEV` = `chr1, chr4, chr7, chr10`, raw concordant)

| Endpoint / Regime | Total concordant plant events | `tissue_specific` (enters `bio x tile`) | `multi_tissue_shared` (plant-level only) | Excl. `E61/E74` (`MuKiller`) | Excl. disputed (`L75T`-dep + `P99`) | Excl. BOTH `MuKiller` & disputed | Parent libs only (no `T`-rep merge) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Registered Singleton (`1p/1t`)** | `83,614` | `83,614` | `0` | `77,510` | `78,563` | `72,459` | `78,958` |
| **Bound A (`1p` lineage-collapsed)** | `84,548` | `83,614` | `934` | — | — | — | — |
| **Bound B Strict** | `152,470` | `152,470` | `0` | — | — | — | — |
| **Bound B Primary (`bound_B_primary`)** | **`169,553`** | **`168,619`** | **`934`** | **`157,261`** | **`158,669`** | **`146,377`** | **`159,387`** |
| **Bound C Upper (all concordant plants)** | `244,143` | `212,609` | `31,534` | `225,018` | — | `208,971` | — |

### 2.2 Steer 155: All-Concordant (`bound_C`) Tile Burden Retention Curve (`bound_B` vs `singleton_1p1t`)

Evaluating retention against **all concordant plant events (`bound_C`)** in each `500-bp` tile shows that `bound_B_primary` also loses events steeply in high-burden hotspot tiles (though far less severely than `singleton_1p1t`):

| All-concordant `500-bp` tile burden (`bound_C`) | Raw tiles | Raw `bound_C` events | Raw `bound_B_primary` kept (`%`) | Raw `bound_B_strict` kept (`%`) | Raw `singleton_1p1t` kept (`%`) | `E4_gw` `bound_B_primary` kept (`%`) | `E4_gw` `singleton_1p1t` kept (`%`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1` event | `22,031` | `22,031` | `21,825` (**`99.06%`**) | `21,682` (`98.42%`) | `18,584` (**`84.35%`**) | `19,539 / 19,742` (`98.97%`) | `16,339 / 19,742` (`82.76%`) |
| `2–5` events | `15,679` | `46,550` | `43,630` (**`93.73%`**) | `41,989` (`90.20%`) | `26,612` (**`57.17%`**) | `41,207 / 44,146` (`93.34%`) | `24,733 / 44,146` (`56.03%`) |
| `6–10` events | `4,969` | `37,819` | `30,615` (**`80.95%`**) | `27,662` (`73.14%`) | `13,785` (**`36.45%`**) | `28,070 / 35,209` (`79.72%`) | `12,444 / 35,209` (`35.34%`) |
| `11–25` events | `4,487` | `72,451` | `45,794` (**`63.21%`**) | `39,016` (`53.85%`) | `16,627` (**`22.95%`**) | `40,307 / 65,230` (`61.79%`) | `14,284 / 65,230` (`21.90%`) |
| `26–50` events | `1,448` | `49,133` | `22,331` (**`45.45%`**) | `18,051` (`36.74%`) | `6,667` (**`13.57%`**) | `18,313 / 41,659` (`43.96%`) | `5,445 / 41,659` (`13.07%`) |
| `51+` events | `239` | `16,159` | `5,358` (**`33.16%`**) | `4,070` (`25.19%`) | `1,339` (**`8.29%`**) | `3,910 / 12,013` (`32.55%`) | `964 / 12,013` (`8.02%`) |
| **Total** | **`48,853`** | **`244,143`** | **`169,553` (`69.45%`)** | **`152,470` (`62.45%`)** | **`83,614` (`34.25%`)** | **`151,346 / 217,999` (`69.43%`)** | **`74,209 / 217,999` (`34.04%`)** |

*(Fine `2` vs `3–5` raw split in JSON: `2` events = `96.94%` `bound_B` / `67.70%` `singleton`; `3–5` events = `92.33%` `bound_B` / `52.58%` `singleton`.)*

### 2.3 Steer 155: Read-Depth Breakdown & Cross-Family vs Within-Family Sharing of Excluded (`"possible inherited or recurrent"`) Events

1. **Read-depth clause breakdown of excluded `bound_C - bound_B` events (`74,590` raw events / `23,639` coords; `66,653` `E4_gw` events / `21,128` coords):**
   - **Multi-tissue trigger only, max tissue depth `< 20` reads:** **`52,494` (`70.38%`)** raw events (`19,639` coords) | **`46,892` (`70.35%`)** `E4_gw` events (`17,554` coords).
   - **Multi-tissue trigger only, max tissue depth `>= 20` reads:** **`20,803` (`27.89%`)** raw events (`3,862` coords) | **`18,621` (`27.94%`)** `E4_gw` events (`3,452` coords).
   - **`n50 >= 2` (`>= 2` plants with `>= 50` reads):** **`1,293` (`1.73%`)** raw events (`138` coords) | **`1,140` (`1.71%`)** `E4_gw` events (`122` coords).
   - **Per-stratum read-depth profile (`left_reads + right_reads` `p10/p50/p90` and `min(L,R) == 1` fraction, `E4_gw`):** `singleton_1p1t` (`74,209`): `2/4/13`, `min==1` `63.78%`; `bound_B (2–5 plants)` (`61,935`): `2/3/13`, `64.95%`; `bound_B (>=6 plants)` (`14,385`): `2/4/12`, `65.39%`; `excluded (possible inherited or recurrent)` (`66,653`): `2/4/16`, `54.62%`.
2. **Cross-family vs within-family exact-coordinate sharing (`15` `ND58` plants, `2` `ND67` plants: `105` `ND58xND58`, `30` `ND58xND67`, `1` `ND67xND67` plant pairs):**

| Stratum & Eligibility Scope | Total shared plant-coord pairs | `ND58 x ND58` rate (per `10^6` `n_i n_j`) | `ND58 x ND67` rate (per `10^6` `n_i n_j`) | `ND67 x ND67` rate (per `10^6` `n_i n_j`) | Cross/Within `ND58` ratio |
|---|---:|---:|---:|---:|---:|
| `bound_B_primary` (raw) | `23,784` | `1.801` (`17,492`) | `1.676` (`6,058`) | `1.694` (`234`) | `0.9306` |
| `excluded (possible inherited or recurrent)` (raw) | `174,778` | **`68.019`** (`132,452`) | **`64.634`** (`40,900`) | `64.752` (`1,426`) | **`0.9502`** |
| `bound_B_primary` (`E4_gw`) | `21,353` | `2.032` (`15,728`) | `1.883` (`5,423`) | `1.836` (`202`) | `0.9267` |
| `excluded (possible inherited or recurrent)` (`E4_gw`) | `155,951` | **`76.045`** (`118,240`) | **`72.094`** (`36,438`) | `72.311` (`1,273`) | **`0.9480`** |

Because `ND58 x ND67` sharing (`64.63` raw / `72.09` `E4_gw`) is virtually identical to within-family `ND58 x ND58` sharing (`68.02` raw / `76.05` `E4_gw`), the excluded events cannot be interpreted as purely inherited family-specific lines; they mix extreme insertion hotspots and/or pre-split copies, hence the binding label **`"possible inherited or recurrent"`**.

### 2.4 Steer 155: Same-Coordinate Recurrence, Variance Multiplier `sum(c^2)/sum(c)` & Frozen Weighting Contract

| Endpoint (`E4_gw`-eligible) | Events `N` | Unique coords `U` | Mean `N / U` | Events at shared coords (`%`) | **Variance multiplier `sum(c^2)/sum(c)`** | Effective unique-coord Kish | Max plants at 1 coord |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`bound_B_primary_ts`** *(Primary)* | **`150,529`** | **`134,066`** | **`1.1228`** | **`29,344` (`19.49%`)** | **`1.28371`** | `117,261.26` | `8` |
| `bound_B_primary_all` | `151,346` | `134,883` | `1.1221` | `29,344` (`19.39%`) | `1.28217` | `118,038.52` | `8` |
| `bound_B_strict` | `136,074` | `126,632` | `1.0746` | `17,998` (`13.23%`) | `1.15274` | `118,043.92` | `5` |
| `bound_C_ts` | `189,901` | `151,657` | `1.2522` | `61,282` (`32.27%`) | `1.68211` | `112,894.30` | `10` |
| `bound_C_all` | `217,999` | `156,011` | `1.3973` | `88,833` (`40.75%`) | `2.62665` | `82,995.08` | `17` |
| `singleton_1p1t` | `74,209` | `74,209` | `1.0000` | `0` (`0.00%`) | `1.00000` | `74,209.00` | `1` |

*(Raw concordant & old `E4_dev_only` exact tables are also logged in `results/tol_exp_a_blind_opportunity.json` under `steer155_bound_B_audit.same_coordinate_recurrence`.)*

- **Frozen weighting & sensitivity contract:** Primary Order-4 endpoint is **`bound_B_primary_ts`** with **equal plant-event weight (`w = 1.0`)** under **`100-kb` genomic block clustering** (capturing exact-coordinate and spatial dependence). Four sensitivities are mandatory and co-reported on the identical `E4_gw` candidate set: **(1) `1/m_coord` unique-coordinate weighting** (`w = 1 / m_coord` so every unique coordinate sums to `1.0`), **(2) `singleton_1p1t`**, **(3) `bound_B_strict`**, and **(4) `bound_C_all_ts`**.

---

## 3. Extended Target Motif Footprint (`[-15, +15]` on `E4_gw`, NO `10.3-bp` Flank Transform) & Steer 159 Disclosure

Anchor convention: 0-based half-open `9-bp` W22 TSD `[coord2 - 1, coord1)`, exact integer midpoint `center = start + 4 = (coord2 - 1) + 4`. Local base composition (`A, C, G, T`), information content (`IC`, bits), KL divergence vs local `500-bp` tile ACGT background (`tile_bg = [0.22677, 0.27294, 0.27330, 0.22699]`, vs `DEV` genome `[0.26650, 0.23337, 0.23341, 0.26672]`), and reverse-complement palindrome RMSE were profiled across `[-15, +15]` on `74,209` `E4_gw`-eligible `singleton_1p1t` events and `134,883` `E4_gw`-eligible `bound_B` unique coordinates:

| Mask (`[-r, +r]`) | Protected span | Steps dropped / retained (`146`-step axis) | `singleton_1p1t` (`n=74,209`) `KL_tile` inside / outside (`to ±15`) | `singleton_1p1t` max single-pos `KL_tile` outside | `bound_B` unique coords (`n=134,883`) `IC` inside / `KL_tile` inside | `bound_B` max single-pos `KL_tile` outside (`to ±15`) |
|---|---:|---:|---:|---:|---:|---:|
| `±4` (`9-bp` TSD only) | `9 bp` | `10 / 136` | `0.35023` / **`0.79503`** | **`0.20486`** (`-6`) | `0.72796` / `0.51311` | **`0.30265`** (`-6`) |
| `±6` (Stage 1 screen) | `13 bp` | `14 / 132` | `0.84204` / **`0.30322`** | **`0.12352`** (`-7`) | `1.53451` / `1.23728` | **`0.16917`** (`+7`) |
| `±7` (`15-bp` sens.) | `15 bp` | `16 / 130` | `1.08790` / `0.05736` | `0.00806` (`+8`) | `1.89225` / `1.57228` | **`0.01108`** (`+10`) |
| `±8` (`17-bp` sens.) | `17 bp` | `18 / 128` | `1.10311` / `0.04215` | `0.00764` (`+9`) | `1.92670` / `1.58872` | **`0.01108`** (`+10`) |
| **`±10` (`21-bp` PRIMARY — O.J.R. auth.)** | **`21 bp`** | **`22 / 124`** | **`1.13060` / `0.01466`** | **`0.00200`** (`+11`) | **`2.03708` / `1.63002`** | **`0.00380`** (`-11`) |
| **`±15` (`31-bp` zero-inspected check)** | **`31 bp`** | **`32 / 114`** | **`1.14526` / `0.00000`** | `0.00000` | **`2.20591` / `1.65987`** | `0.00000` |

- **Steer 159 explicit blindness & inspection disclosure:** Zero `10.3 bp` or flanking harmonic outcomes were computed (`real_10_3bp_phase_outcomes_computed = false`). However, `per_offset_pm15` (`[-15, +15]` local base composition) was inspected on `DEV` observed events to establish the target motif boundary (`±6/±7` core peaks + `±8..±10` symmetric shoulder of `0.00791–0.01108 bits` in `bound_B`). Under the **O.J.R.-authorized primary mask `±10`** (`124/146` retained steps), the entire `±8..±10` shoulder is masked out and `10` retained steps (`±11..±15`, flat background `KL_tile <= 0.00380 bits`) lie inside the inspected `±15` region; **`±15`** (`114/146` retained steps) is the zero-inspected outer boundary sensitivity check.
- **Stage 1 `±2 bp` shift check wording:** Stage 1 (`stage1_exp_a_maize_mu_feasibility.py:386-404`) evaluated palindrome RMSE across shifts `{-2, -1, 0, +1, +2}` around `[coord2 - 1, coord1)`. At `shift = 0`, zero flanking bases outside the `9-bp` TSD were read; the `±1` and `±2` shifts read up to `2` immediately adjacent bases (`-6, -5` and `+5, +6`) solely for local base-composition palindrome RMSE, without computing any event-linked flanking `10.3 bp` or nucleosome-band harmonic.

---

## 4. Exact Genome-Wide `E4_gw` Common-Contract Opportunity Table (Steer 158)

### 4.1 Exact Genome-Wide Canonical `31-mer` Uniqueness Index & Independent Brute-Force Verification

Under O.J.R.'s explicit `2026-12-28 16:39 UTC` **FASTA sequence-only** authorization, all `191` contigs of `Zm-W22-REFERENCE-NRGENE-2.0` (`2,133,880,228 bp`: `4` `DEV` chroms `896,068,345 bp` + `187` non-`DEV` contigs `1,237,811,883 bp` [`6` sealed chroms + `181` unplaced scaffolds]) were scanned purely for canonical `31-mer` multiplicity (`0` held-out event rows read; `0` non-`DEV` candidate features or outcomes computed):

- **Temporary non-`DEV` `31-mer` scratch-file disclosure (Steer 189):** During Pass A2/B2 of this W22 v2 FASTA-only build across all `191` contigs, temporary non-`DEV` canonical `31-mer` partition/scratch files (`_tmp_nondev_kmer_p00.bin`..`_tmp_nondev_kmer_p63.bin`) were written to temporary storage and deleted immediately after filtering `DEV` uniqueness (`zero` non-`DEV` sequence, feature, or outcome is retained in `dev_opportunity_v2/`).
- **`DEV` (`chr1,4,7,10`) valid canonical `31-mer` occurrences:** `878,728,145`
- **Old `DEV`-only unique `31-mers`:** `323,994,609` (`36.8709%`; `61,958,118` distinct `DEV`-duplicated `31-mers`, `495.66 MB`)
- **Exact cross-split duplicated `31-mers` removed (`count_DEV == 1` & `count_nonDEV >= 1`):** **`37,093,687`** (**`11.4489%`** of `DEV`-unique `31-mers`; `296.75 MB`)
- **New exact genome-wide unique `31-mers` on `DEV`:** **`286,900,922`** (**`32.6496%`**; combined duplicate index `792.41 MB`, peak RSS `1.8364 GB`)
- **Independent whole-genome brute-force verification (`Pass E`, `seed = 20261228`):** `1,000` random clean `DEV` positions (`250` per chrom; `39,826` distinct flank `31-mers`) re-encoded via an independent 31-step shift loop and counted across all `191` contigs of `W22_FNA` (`183` passed `E4_dev`, `172` passed `E4_gw`, `11` cross-split removed) -> **`0 / 1,000` mismatches** against `dev_eligibility_{c}.npz` on BOTH `E4_gw` and `E4_imm31_gw`!

### 4.2 Symmetric Insertion-Blind Eligibility Cascade (`E0 -> E4_gw`) vs Old `DEV`-Only (`E4_dev`)

| Eligibility Step | ALL `DEV` candidate bases (`%` of `896.1 Mb`) | `singleton_1p1t` (`%` of `83,614`) | `singleton_1p1t_clean` (`%` of `72,459`) | `bound_B_primary_ts` (`%` of `168,619`) | `bound_B_primary_ts_clean` (`%` of `145,601`) | `bound_C_ts` (`%` of `212,609`) |
|---|---:|---:|---:|---:|---:|---:|
| Raw / `E0` (`147-bp` in-bounds) | `896,067,761` (`100.00%`) | `83,614` (`100.00%`) | `72,459` (`100.00%`) | `168,619` (`100.00%`) | `145,601` (`100.00%`) | `212,609` (`100.00%`) |
| `E1` (`0` `N` in `147 bp`) | `875,467,153` (`97.70%`) | `83,532` (`99.90%`) | `72,386` (`99.90%`) | `168,451` (`99.90%`) | `145,451` (`99.90%`) | `212,415` (`99.91%`) |
| `E2_gw` (both `50-bp` flanks GW-`31mer` unique) | `265,837,763` (`29.67%`) | `78,785` (`94.22%`) | `68,283` (`94.24%`) | `160,364` (`95.10%`) | `138,456` (`95.09%`) | `203,082` (`95.52%`) |
| `E3_gw` (`+ softmask_147 <= 20%`) | `158,719,049` (`17.71%`) | `74,934` (`89.62%`) | `64,925` (`89.60%`) | `152,141` (`90.23%`) | `131,346` (`90.21%`) | `191,976` (`90.30%`) |
| **`E4_gw` (`+ flank complexity`, PRIMARY)** | **`157,919,122` (`17.62%`)** | **`74,209` (`88.75%`)** | **`64,305` (`88.75%`)** | **`150,529` (`89.27%`)** | **`129,955` (`89.25%`)** | **`189,901` (`89.32%`)** |
| *Old comparison:* `E4_dev_only` | `169,775,553` (`18.95%`) | `75,742` (`90.59%`) | `65,628` (`90.57%`) | `153,424` (`90.99%`) | `132,452` (`90.97%`) | `193,267` (`90.90%`) |
| **Cross-split delta (`E4_gw - E4_dev`)** | **`-11,856,431` (`-6.98%`)** | **`-1,533` (`-2.02%`)** | **`-1,323` (`-2.02%`)** | **`-2,895` (`-1.89%`)** | **`-2,497` (`-1.89%`)** | **`-3,366` (`-1.74%`)** |
| *Sens:* `E2_imm31_gw` (immediate `31-bp` GW unique) | `188,258,743` (`21.01%`) | `74,656` (`89.29%`) | `64,749` (`89.36%`) | `152,680` (`90.55%`) | `131,841` (`90.55%`) | `193,836` (`91.17%`) |
| *Sens:* `E4_imm31_gw` (`E2_imm31_gw + E3 + E4`) | `136,192,799` (`15.20%`) | `70,509` (`84.33%`) | `61,135` (`84.37%`) | `143,595` (`85.16%`) | `123,974` (`85.15%`) | `181,621` (`85.42%`) |

*(All-event totals incl. `multi_tissue_shared`: `bound_B_primary_all` `154,255 -> 151,346` [`-1.89%`]; `bound_B_strict_all` `138,716 -> 136,074` [`-1.90%`]; `bound_C_all` `221,679 -> 217,999` [`-1.66%`]. Per-chrom `E4_dev -> E4_gw`: `chr1` `60,780,383 -> 56,705,229` [`-6.70%`, `194,282` tiles `m>=2`]; `chr4` `46,723,324 -> 43,354,814` [`-7.21%`, `159,108`]; `chr7` `34,005,101 -> 31,627,001` [`-6.99%`, `113,099`]; `chr10` `28,266,745 -> 26,232,078` [`-7.20%`, `94,016`].)*

### 4.3 Risk-Set Accounting (`bio_sample x 500-bp tile`, `E4_gw`)

Across `DEV`, **`560,505 / 1,792,138` (`31.28%`)** non-overlapping `500-bp` tiles have `m_E4_gw >= 2` eligible candidates (down from `575,207` under `E4_dev_only`; `1,299` have `m_E4_gw = 1`; `1,230,334` have `m_E4_gw = 0`).

| Regime (`bio_sample x 500-bp tile`) | Occupied sets (raw) | **Informative sets (`0 < k_E4 < m_E4`)** | **Informative events (`k_E4`)** | Sets: `m_E4 >= 2` cands survive, ALL obs fail `E4_gw` | Events lost in all-obs-fail sets | Partial obs-fail sets | Both cands & obs fail (`m=0` / `m=1`) | Zero-event sets retained (`m_E4 >= 2`) | `m_E4` median (`p10–p90`) / `k=1` vs `>=2` sets |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`bound_B_primary_ts`** (`43` bio) | `147,923` | **`133,077`** | **`150,529`** | **`13,732`** | `14,580` | `2,118` | `1,104` / `10` | `23,954,906` | `498` (`331–500`) / `118,537` vs `14,540` |
| `bound_B_primary_ts_clean` (`40` bio) | `128,822` | `115,868` | `129,955` | `12,004` | `12,716` | `1,756` | `941` / `9` | `22,292,328` | `498` (`331–500`) / `103,986` vs `11,882` |
| **`singleton_1p1t`** (`43` bio) | `80,029` | **`71,173`** | **`74,209`** | **`7,824`** | `7,983` | `373` | `1,026` / `6` | `24,022,718` | `500` (`336–500`) / `68,419` vs `2,754` |
| `singleton_1p1t_clean` (`40` bio) | `69,494` | `61,799` | `64,305` | `6,815` | `6,949` | `309` | `874` / `6` | `22,351,586` | `500` (`335–500`) / `59,526` vs `2,273` |
| `bound_C_all_ts` (`43` bio) | `173,241` | `156,552` | `189,901` | `15,546` | `17,191` | `3,572` | `1,132` / `11` | `23,929,617` | `496` (`327–500`) / `131,718` vs `24,834` |

- **Unique genomic `500-bp` tile discordance (`E4_gw`):** Under `bound_B_primary_ts`, `48,416` raw occupied tiles yield **`44,311`** informative `E4_gw` tiles, `3,067` all-obs-fail discordant tiles, `4,969` partial-loss tiles, and `513,127` zero-event eligible tiles. Under `singleton_1p1t`, `42,967` raw occupied tiles yield **`38,831`** informative `E4_gw` tiles, `3,127` all-obs-fail discordant tiles, `3,117` partial-loss tiles, and `518,547` zero-event eligible tiles.

---

## 5. Steer 173 Blinded Border-Stratum Cache (`dev_border_strata.npz`, `E4_gw`)

To enable Wave B (`exp_a_order4_pipeline.py`) to calibrate and run the **Steer 173 Border-Recovery Gate** (`left_only`, `right_only`, `concordant`) without re-reading raw CSVs or touching held-out splits, all `E4_gw`-eligible `DEV` active non-`MI` canonical `9-bp` plant-level detections are cached in `dev_border_strata.npz` (`1,219,603` rows total, **`real_10_3bp_phase_stored = false`**; `14,889` rare raw within-plant cross-tissue L/R detections excluded from pure strata):

| Border Stratum (`dev_border_strata.npz`) | Raw all plant events | **`E4_gw` all plant events** | **`E4_gw` `bound_B_primary_ts`** | `E4_gw` `bound_B_ts` unique coords | Informative tiles (`m_E4_gw >= 2`) | Informative `bio x tile` risk sets | Pure same-border `bound_B_ts` (no opp. border in any plant) | `E4_gw` `singleton_1p1t_any` | Read depth `p10/p50/p90` (`bound_B_ts`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`left_only`** (`stratum = 0`) | `578,485` | **`500,809`** | **`442,375`** | `369,104` | `77,422` | `332,389` | `300,985` | `250,419` | `1.0 / 1.0 / 2.0` |
| **`right_only`** (`stratum = 1`) | `579,711` | **`500,795`** | **`442,786`** | `370,011` | `77,703` | `333,020` | `301,678` | `251,138` | `1.0 / 1.0 / 2.0` |
| **`concordant`** (`stratum = 2`) | `244,143` | **`217,999`** | **`150,529`** | `134,066` | `44,311` | `133,077` | `150,529` | `74,209` | `2.0 / 4.0 / 13.0` |
| **Total cached (`E4_gw`)** | `1,402,339` | **`1,219,603`** | **`1,035,690`** | — | — | — | `753,192` | `575,766` | — |

Programmatic parity check verified: the `concordant` (`stratum = 2`) subset in `dev_border_strata.npz` matches `dev_events_common_contract.npz` (`E4_gw`) identically on all events (`217,999`), `bound_B_primary_ts` (`150,529`), and `singleton_1p1t` (`74,209`).

---

## 6. Untracked `DEV`-Only Opportunity Cache (`dev_opportunity_v2/`, Rebuilt Under Exact Genome-Wide `E4_gw`, Zero `10.3-bp` Phase Data)

Stored at `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` (`24.12 MB` total across 6 files):

| Cache File | JSON Manifest Location | Bytes | SHA256 |
|---|---|---:|---|
| `dev_eligibility_chr10.npz` | `dev_opportunity_v2_cache.files` | `2,707,704` | `992e0d5feec3646141a1937e30c627130387fa9e1f978748d82a055a4c54b6a5` |
| `dev_eligibility_chr7.npz` | `dev_opportunity_v2_cache.files` | `3,211,904` | `fc8ee188b9c8aba0aeccbd26fe9bfd9ca34b92c3efd2b16347b400d5a911d1d1` |
| `dev_eligibility_chr4.npz` | `dev_opportunity_v2_cache.files` | `4,657,273` | `f2f8a370754e61768dbdced9911b6507d39a207247b38cdea0f9e9f6f04271f2` |
| `dev_eligibility_chr1.npz` | `dev_opportunity_v2_cache.files` | `5,393,789` | `4d80362bed0d39775a169435f77268d2bbe35f85c306d769fa149853bffe8833` |
| `dev_events_common_contract.npz` | `dev_opportunity_v2_cache.files` | `2,373,509` | `fe421c1f3c484e8407a6e234e62a5d7487e832f24cc7d170f58b1f48ac06c736` |
| **`dev_border_strata.npz`** *(Steer 173)* | `dev_opportunity_v2_cache.border_strata_file` | `5,772,986` | `3ad7c3c33b7b454a2b832167391c428bb32b6b1598bdc843baad5133911db9a4` |
