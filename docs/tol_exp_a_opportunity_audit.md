# Experiment A (Maize *Mu*, `GSE279993` + W22 v2) — Order 1 Blind Provenance, Ascertainment & Common-Contract Opportunity Audit

**Regenerating script:** [`investigations/tree_of_life/exp_a_blind_opportunity.py`](../investigations/tree_of_life/exp_a_blind_opportunity.py)  
**Verified JSON artifact:** [`results/tol_exp_a_blind_opportunity.json`](../results/tol_exp_a_blind_opportunity.json)  
**Lock & guard status:** `TOL_STAGE0_LOCK_v1` enforced under `python3 -O` (`0` `assert` statements; `VAL_DEV` `chr2,5,8` and `VAULT_FINAL` `chr3,6,9` skipped at parser entry: `1,316,184` sealed rows skipped, `0` sealed bases read).  
**Frozen Corduroy binary:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`, untouched).  
**Phase-outcome blindness:** `real_10_3bp_phase_outcomes_computed = false`. Zero `10.3 bp` or nucleosome-band flanking harmonic calculations were imported, defined, computed, or cached anywhere.  
**Compute profile:** `OMP_NUM_THREADS=1`, streaming one `DEV` chromosome at a time (`chr10, chr7, chr4, chr1`, `2 Mb` chunks), elapsed **`323.02 s`**, peak RSS **`1.0345 GB` decimal** (`< 1.5 GB` ceiling).

---

## Executive Verdict (Order 1 · Blind)

1. **Stage-1 cross-sample border aggregation failed outside `1p/1t`:** Across all `890,236` active non-`MI` canonical `9-bp` `DEV` rows, **`70,631 / 245,533` (`28.77%`)** of Stage 1's global `concordant_both_borders` rows had left and right borders exclusively in **different biological samples** (including `52.85%` of `1_plant_multi_tissue` and `55.67%` of `multi_plant_2` rows). Inside `1_plant_1_tissue` (`83,614`), `0` rows paired across different biological samples, though **`2,433` (`2.91%`)** paired a left border in a parent library (`L74`, `L75`, or `P79`) with a right border in its verified technical replicate (`L74T`, `L75T`, or `P79T`).
2. **Sample identities (`L75T`, `P99`) empirically reconciled:** Germline/private high-read (`>= 20`) sharing on `DEV` resolves both GEO SOFT title mismatches as submitter copy-paste typos: `L75T` (`GSM8585307`, GEO title `ND58-76`) is a technical replicate of **`L75` (`ND58-75`)** (`498 / 661` shared `>= 20`-read sites, `Jaccard = 0.7534`, vs `0.01068` with `L76`), and `P99` (`GSM8585334`, GEO title `ND58-85`) is pollen from **`ND58-99`** (reciprocal #1 private germline match with `E99`, `9` shared, `Jaccard = 0.1579`, vs `0.01862` / `0.01926` with `E85` / `P85` across all `>= 20`-read sites).
3. **Singleton (`1p/1t`) censoring removes half of non-parental events and up to `75%` in hotspots:** Relative to the non-parental Lineage Primary (`bound_B_primary_total = 169,553` plant-level concordant events: `168,619` `tissue_specific` + `934` `multi_tissue_shared`), the registered `1p/1t` singleton screen (`83,614`) censors **`85,939` (`50.69%`)** events, with tile-level retention dropping monotonically from **`84.47%`** (`1`-event tiles) to **`25.32%`** (`26–50`-event hotspot tiles), and attenuating the empirical `15-bp` target motif IC from **`1.89788 bits`** (`bound_B` unique coordinates) down to **`1.35693 bits`** (`singleton_1p1t`).
4. **Extended target motif invalidates Stage 1's `±6 bp` mask:** Local `[-15, +15]` profiling around `center = start + 4` confirms the `~15-bp` palindrome (`PMC13228492` Fig. S1) peaks **outside** the `9-bp` TSD at **`±6`** (`KL_tile = 0.20554 / 0.20061 bits`, `C/G = 52.44% / 52.14%`) and **`±7`** (`KL_tile = 0.12388 / 0.12309 bits`, `C/G = 42.85% / 42.79%`). A small palindromic shoulder persists across **`±8..±10`** (`KL_tile = 0.00578–0.00804 bits`) and drops to flat background (`KL_tile <= 0.00197 bits`) by `±11`. Minimum admissible primary mask is **`±7` (`15 bp`, `130` of `146` steps retained)** with mandatory **`±8` (`128` steps)** and **`±10` (`124` steps)** sensitivity masks.
5. **Symmetric insertion-blind opportunity contract is viable (`~91%` observed survival vs `18.95%` genome):** Applying the identical 5-step cascade (`E0 -> E4`, including exact `DEV`-wide `31-mer` both-flank uniqueness) retains **`169,775,553 / 896,068,345` (`18.95%`)** `DEV` candidate bases (`575,207` `500-bp` tiles with `m >= 2`) and **`75,742 / 83,614` (`90.59%`)** `singleton_1p1t` events (`72,597` informative `bio_sample x tile` risk sets) or **`153,424 / 168,619` (`90.99%`)** `bound_B` tissue-specific events (`135,458` informative risk sets). Crucially, **`6,452`** `singleton_1p1t` risk sets (`2,662` unique genomic tiles; `11,436` `bound_B` risk sets) have `m_E4 >= 2` surviving unused candidates while **all** observed events fail `E4`—confirming that Stage 1's uncoupled tile weighting silently included disqualified events.

---

## 1. Border Concordance, CSV Integrity & Sample Reconciliation

### 1.1 CSV Schema & `Combined` vs `Left + Right` Integrity (`DEV` = `chr1, chr4, chr7, chr10`)
- All three `GSE279993` CSVs (`Combined`, `Left_Border`, `Right_Border`) share identical 57-column headers (`56` sample columns: `46` active [`43` parent biological samples + `3` active technical replicates `L74T, L75T, P79T`], `4` `MuInactive` leaf controls [`MI1, MI2, MI3, MI3T`], `6` `L79`/`L83` dilution series mixed with `MI3`).
- `DEV` row accounting: `936,585` raw `DEV` rows (`1,316,184` sealed `VAL_DEV`/`VAULT_FINAL` rows skipped by first-line guard; `1,081` unplaced scaffold rows skipped) -> `2` scientific-notation coordinate rows excluded (`chr1:20000008,2e+07`, `chr1:236000008,2.36e+08`) -> `936,531` canonical `9-bp` TSD rows (`c1 - c2 == 8`; `52` non-canonical) -> `46,175` zero-active rows (of which `40,459` appear only in non-`MI` dilution columns) and `120` `MuInactive` (`MI`) background overlaps -> **`890,236` active non-`MI` canonical `9-bp` rows**.
- Across all `936,583` numeric `DEV` rows, `Combined == Left + Right` holds on **`936,518`** rows; on all **`65 / 65` (`100%`)** discrepant rows (`0.0069%`), `Combined == 2 * max(Left, Right)` exactly (an upstream MuSeq2 table normalization quirk at 65 high-depth loci). Border concordance below therefore reads `Left_Border` and `Right_Border` directly per biological sample.

### 1.2 Stage-1 Global Border Pairing vs Exact Same-Biological-Sample Concordance

| Stage-1 lineage category (`890,236` active non-`MI` rows) | Total rows | Stage-1 global `any_L & any_R` | Same bio sample `L_b>0 & R_b>0` | Same single CSV col `L_j>0 & R_j>0` | Cross-tech-rep only (`T`-pair) | **Cross-bio-sample false pair** | False-pair % of Stage-1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1_plant_1_tissue` | `672,422` | `83,614` | `83,614` | `81,181` | `2,433` | **`0`** | `0.00%` |
| `1_plant_multi_tissue` | `3,447` | `1,981` | `934` | `907` | `27` | **`1,047`** | **`52.85%`** |
| `multi_plant_2` | `110,932` | `67,739` | `30,029` | `29,192` | `837` | **`37,710`** | **`55.67%`** |
| `multi_plant_3plus` | `103,435` | `92,199` | `60,325` | `59,167` | `1,158` | **`31,874`** | **`34.57%`** |
| **ALL active non-`MI`** | **`890,236`** | **`245,533`** | **`174,902`** | **`170,447`** | **`4,455`** | **`70,631`** | **`28.77%`** |

### 1.3 Empirical Reconciliation of `L75T`, `P99`, Technical Replicates & Dilutions

| Sample / Pair | GEO SOFT metadata | All-sites overlap (`inter`, `Jaccard`) | High-read (`>= 20`) overlap (`inter`, `Jaccard`) | Private germline (`>= 20`, `2..6` non-`T` cols) / Exclusive-2-col evidence | Reconciliation Verdict |
|---|---|---:|---:|---|---|
| **`L75T` vs `L75`** (`ND58-75`) | `GSM8585307`: `"Leaf 75 Technical Replicate, MuActive Plant ND58-76"` | `18,218` (`0.17595`) | **`498` (`0.75340`)** | `5,381` exclusive 2-col (`463` `>=20`-read `2..4`-col) vs `<= 8` any other | **Technical replicate of `L75` (`ND58-75`)**; collapse into `L75`. GEO `ND58-76` is a typo. |
| `L75T` vs `L76` (`ND58-76`) | *(GEO-implied plant)* | `4,842` (`0.05564`) | `8` (`0.01068`) | Matches unrelated `L75` vs `L76` (`0.05497` all, `0.00885` `>=20`) | Rules out `ND58-76`. |
| **`P99` vs `E99`** (`ND58-99`) | `GSM8585334`: `"Pollen 99, MuActive Plant ND58-85"` | `2,448` (`0.04375`) | **`26` (`0.05677`)** | **Reciprocal #1 private germline match:** `9` shared (`Jaccard = 0.1579`) | **Pollen from `ND58-99`**; GEO `ND58-85` is a typo. |
| `P99` vs `E85` / `P85` (`ND58-85`) | *(GEO-implied plant)* | `3,978` (`0.04806`) / `1,837` (`0.04355`) | `21` (`0.01862`) / `14` (`0.01926`) | Neither `E85` nor `P85` in top-3 private germline partners (`P85` matches `E85`, `8` shared) | Rules out `ND58-85`. |
| `L74T` vs `L74` (`ND58-74`) | `GSM8585305` tech rep | `11,152` (`0.14700`) | **`306` (`0.68610`)** | `3,215` exclusive 2-col (`282` `>=20`-read) | Verified tech rep; collapse into `L74`. |
| `P79T` vs `P79` (`ND58-79`) | `GSM8585331` tech rep | `127` (`0.07669`) | **`20` (`0.95238`)** | `35` exclusive 2-col (`20/21` `>=20`-read) | Verified tech rep; collapse into `P79`. |
| `MI3T` vs `MI3` (`ND59-3`) | `GSM8585319` tech rep | `11` (`0.01423`) | **`3` (`1.00000`)** | Retained in `MuInactive` background exclusion | Verified inactive tech rep. |
| `L79` / `L83` `3x/10x/30x` dilutions | `GSM8955368–73` mixed w/ `MI3` | `17,932` (`3x L79`), `14,846` (`3x L83`) | `339/342` (`3x L79`), `203/203` (`3x L83`) | `40,459` dilution-only non-`MI` rows excluded from active primary | Technical dilutions mixed with `MI3`; excluded from active bio samples. |

---

## 2. Lineage Primary (`one_event_per_lineage`) vs Registered Singleton (`1p/1t`) & Recurrence Censoring

Every active concordant plant-level event (`L_b > 0 & R_b > 0` within at least one biological sample of that plant) is collapsed to **1 event per plant per coordinate**. When a coordinate is detected in `>= 2` tissues of the same plant (`n_tissues_in_plant_any >= 2`), it is tracked explicitly as **`multi_tissue_shared`** and is **never** arbitrarily assigned to a single tissue. To bound cross-plant recurrence against segregating parental germline copies in sibling `ND58` plants, we report a nested 4-tier ladder:

- **Registered Stage-1 Screen (`singleton_1p1t`):** `n_plants_any == 1` and `n_tissues_any == 1`, same-bio concordant both borders.
- **Bound A (`bound_A_1p_collapsed`):** `n_plants_any == 1`, collapsing within-plant multi-tissue detections (`934`) to 1 plant event (`tissue_specific` vs `multi_tissue_shared` tracked separately).
- **Bound B (`bound_B_primary`, Ledger Primary `one_event_per_lineage`):** Excludes likely inherited parental germline coordinates (`n_plants_any >= 2` AND `[any_plant_multitissue_any OR n_plants_with_ge50_reads >= 2]`), retaining `1` concordant event per plant at identifiable independent cross-plant recurrences. *(Also shown: `bound_B_strict`, additionally excluding `n_plants_any >= 6`, any multi-tissue site, or `>= 2` plants with `>= 20` reads.)*
- **Bound C (`bound_C_all_concordant_plant`):** Upper bound retaining `1` concordant event per plant across all non-`MI` coordinates regardless of cross-plant sharing.

### 2.1 Exact Event Counts & Sensitivity Exclusions (`DEV` = `chr1, chr4, chr7, chr10`)

| Endpoint / Regime | Total concordant plant events | `tissue_specific` (enters `bio x tile`) | `multi_tissue_shared` (plant-level only) | Excl. `E61/E74` (`MuKiller`) | Excl. disputed (`L75T`-dep + `P99`) | Excl. BOTH `MuKiller` & disputed | Parent libs only (no `T`-rep merge) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Registered Singleton (`1p/1t`)** | `83,614` | `83,614` | `0` | `77,510` | `78,563` | `72,459` | `78,958` |
| **Bound A (`1p` lineage-collapsed)** | `84,548` | `83,614` | `934` | — | — | — | — |
| **Bound B Strict (tight non-parental)** | `152,470` | `152,470` | `0` | — | — | — | — |
| **Bound B Primary (`one_event_per_lineage`)** | **`169,553`** | **`168,619`** | **`934`** | **`157,261`** | **`158,669`** | **`146,377`** | **`159,387`** |
| **Bound C Upper (all concordant plants)** | `244,143` | `212,609` | `31,534` | `225,018` | — | `208,971` | — |

- **Singleton `1p/1t` component counts:** `E61` (`MuKiller`) = `3,933`; `E74` (`MuKiller`) = `2,171` (total `MuKiller` = `6,104`); `P99` = `2,024`; `L75T`-dependent = `3,027` (total disputed = `5,051`). Under the literal GEO-title plant reassignment stress test (`L75T -> ND58-76`, `P99 -> ND58-85`), `singleton_1p1t` shifts from `83,614` to `79,961` (`-4.37%`) and `bound_C` shifts from `244,143` to `243,262` (`-0.36%`).
- **Exact loss of multi-tissue and cross-plant recurrent events under `1p/1t`:** Relative to `bound_B_primary` (`169,553`), `singleton_1p1t` (`83,614`) discards **`85,939` (`50.69%`)** concordant non-parental events (`934` within-plant `multi_tissue_shared` + `85,005` cross-plant recurrent / partially-detected hotspot events).

### 2.2 Empirical Recurrence & Hotspot Censoring vs Theoretical Singleton Suppression `p_s prod_{r!=s}(1 - p_r)`

Across all `890,236` active non-`MI` canonical `9-bp` coordinates on `DEV`, `675,869` appear in `1` plant, `110,932` in `2`, `41,895` in `3`, `20,954` in `4`, `12,073` in `5`, and `28,513` in `6–17` plants (`560` in all `17` plants). By concordant plant count: `145,001` coordinates have `1` concordant plant (of which `61,387` are discarded by `1p/1t` due to single-border or multi-tissue hits in other samples!), `16,736` have `2`, `5,379` have `3`, `2,639` have `4`, and `5,147` have `5–17` concordant plants.

| `500-bp` Tile Burden Bin (`bound_B_primary` events) | Occupied `500-bp` tiles | `bound_B` non-parental events | Surviving `singleton_1p1t` events | **Empirical `1p/1t` retention** | Events censored by `1p/1t` |
|---|---:|---:|---:|---:|---:|
| `1` event | `22,414` | `22,414` | `18,932` | **`84.47%`** | `3,482` |
| `2` events | `7,424` | `14,848` | `10,195` | **`68.66%`** | `4,653` |
| `3–5` events | `9,519` | `35,898` | `19,499` | **`54.32%`** | `16,399` |
| `6–10` events | `5,632` | `42,767` | `17,858` | **`41.76%`** | `24,909` |
| `11–25` events | `3,337` | `48,772` | `15,896` | **`32.59%`** | `32,876` |
| `26–50` events | `161` | `4,798` | `1,215` | **`25.32%`** | `3,583` |
| `51+` events | `1` | `56` | `19` | **`33.93%`** | `37` |
| **Total** | **`48,488`** | **`169,553`** | **`83,614`** | **`49.31%`** | **`85,939`** |

Theoretical singleton suppression `P(singleton) = sum_s p_s prod_{r != s}(1 - p_r)` across expected total detections `lambda = sum_s p_s` (using equal `H = 43` bio samples, equal `H = 17` plants, and empirical `GSE279993` unequal sample-depth weights `p_s = 1 - exp(-lambda * w_s)` across the `43` biological samples, where per-sample `singleton_retention_frac` spans `0.3301` in `L78` [`0.3392` in `L83`] to `0.5944` in `P75` [`0.5806` in lowest-depth `P79`]):

| Expected total detections `lambda` | Equal `H = 43` bio (`P(sing)` / `ret|det`) | Equal `H = 17` plants (`P(sing)` / `ret|det`) | Empirical depth-weighted `43` bio (`P(sing)` / `ret|det`) |
|---:|---:|---:|---:|
| `0.10` | `0.0907` / `95.19%` | `0.0910` / `95.35%` | `0.0907` / `95.26%` |
| `0.50` | `0.3059` / `77.40%` | `0.3101` / `77.92%` | `0.3062` / `77.81%` |
| `1.00` *(peak)* | **`0.3722`** / `58.48%` | **`0.3791`** / `58.94%` | **`0.3750`** / `59.32%` |
| `2.00` | `0.2706` / `31.06%` | `0.2700` / `30.65%` | `0.2813` / `32.53%` |
| `4.00` | `0.0662` / `6.73%` | `0.0547` / `5.53%` | `0.0792` / `8.06%` |
| `6.00` | `0.0109` / `1.09%` | `0.0057` / `0.57%` | `0.0167` / `1.68%` |
| `10.00` | `0.0001` / `0.01%` | `0.0000` / `0.00%` | `0.0006` / `0.06%` |

---

## 3. Extended `~15-bp` Target Motif Footprint (`[-15, +15]` around `center = start + 4`, NO `10.3-bp` Flank Transform)

Anchor convention: 0-based half-open `9-bp` W22 TSD `[coord2 - 1, coord1)`, exact integer midpoint `center = start + 4 = (coord2 - 1) + 4`. Local base composition (`A, C, G, T`), information content (`IC`, bits), KL divergence vs local `500-bp` tile ACGT background (`tile_bg = [0.22653, 0.27317, 0.27356, 0.22674]`, vs `DEV` genome `[0.26650, 0.23337, 0.23341, 0.26672]`), and reverse-complement palindrome RMSE were computed across `[-15, +15]` on `75,742` `E4`-eligible `singleton_1p1t` events and `137,521` `E4`-eligible `bound_B` unique non-parental coordinates:

| Mask (`[-r, +r]`) | Protected span | Steps dropped / retained (`146`-step axis) | `singleton_1p1t` (`n=75,742`) `KL_tile` inside / outside (`to ±15`) | `singleton_1p1t` max single-pos `KL_tile` outside | `bound_B` unique coords (`n=137,521`) `IC` inside / `KL_tile` inside | `bound_B` max single-pos `KL_tile` outside (`to ±15`) |
|---|---:|---:|---:|---:|---:|---:|
| `±4` (`9-bp` TSD only) | `9 bp` | `10 / 136` | `0.35005` / **`0.79662`** | **`0.20554`** (`-6`) | `0.73017` / `0.51279` | **`0.30294`** |
| `±6` (Stage 1 screen) | `13 bp` | `14 / 132` | `0.84256` / **`0.30412`** | **`0.12388`** (`-7`) | `1.53872` / `1.23806` | **`0.16999`** |
| **`±7` (`15-bp` core)** | **`15 bp`** | **`16 / 130`** | **`1.08953` / `0.05715`** | **`0.00804`** (`+8`) | **`1.89788` / `1.57410`** | **`0.01098`** |
| **`±8` (`17-bp` sens.)** | **`17 bp`** | **`18 / 128`** | **`1.10475` / `0.04192`** | **`0.00767`** (`+9`) | **`1.93269` / `1.59053`** | **`0.01098`** |
| **`±10` (`21-bp` sens.)** | **`21 bp`** | **`22 / 124`** | **`1.13216` / `0.01452`** | **`0.00197`** (`+11`) | **`2.04355` / `1.63172`** | **`0.00371`** |

- **Exact motif boundary profile (`singleton_1p1t_E4_eligible`, symmetric palindrome `RMSE = 0.00218` inside `±7`):**
  - **Outside core (`±11..±15`):** flat local background (`KL_tile = 0.00087–0.00197 bits`, `max_dev = 0.0092–0.0211`).
  - **Minor palindromic shoulder (`±8, ±9, ±10`):** weak but symmetric enrichment (`KL_tile = 0.00578–0.00804 bits`, `max_dev = 0.0319–0.0387`, `pal_rmse = 0.00193–0.00368`).
  - **Core `15-bp` palindrome peaks (`±7` & `±6`):** `-7` (`C = 42.85%`, `G = 12.82%`, `KL_tile = 0.12388`), `-6` (`C = 52.44%`, `KL_tile = 0.20554`), `-5` (`T = 32.90%`, `KL_tile = 0.04169`), mirrored at `+5` (`A = 33.27%`, `KL_tile = 0.04467`), `+6` (`G = 52.14%`, `KL_tile = 0.20061`), `+7` (`G = 42.79%`, `C = 12.80%`, `KL_tile = 0.12309`).
  - **Consequence:** Stage 1's `±6` mask leaked `0.24697 bits` (`21.5%` of total `[-15, +15]` `KL_tile`) from `±7` directly into the unmasked flanks. Every Wave-2 predictor must drop all dinucleotide steps touching `[-7, +7]` (`16` steps dropped -> **`130` interior steps** on the `146`-step axis) as the minimum primary mask, and check **`±8` (`128` steps)** and **`±10` (`124` steps)** on identical candidates to rule out the `±8..±10` shoulder.
- **Accurate wording for Stage 1's `±2 bp` coordinate shift check:** Stage 1 (`stage1_exp_a_maize_mu_feasibility.py:386-404`) evaluated palindrome RMSE across shifts `{-2, -1, 0, +1, +2}` around `[coord2 - 1, coord1)`. At `shift = 0`, zero flanking bases outside the `9-bp` TSD were read; however, the `±1` and `±2` shifts read up to `2` immediately adjacent bases (`-6, -5` and `+5, +6`) solely for local base-composition palindrome RMSE, without computing any event-linked flanking `10.3 bp` or nucleosome-band harmonic.

---

## 4. Common-Contract `plant x tissue x non-overlapping 500-bp tile` Opportunity Table

### 4.1 Symmetric Insertion-Blind Eligibility Cascade (`E0 -> E4`)

Every candidate base `c` on `DEV` (`chr1, chr4, chr7, chr10`; `896,068,345 bp`, `1,792,138` non-overlapping `500-bp` tiles) and every observed event center `c_obs` is filtered through the **exact same** insertion-blind rules:

- **`E0`:** In-bounds `147-bp` window (`[c - 73, c + 74)` within chrom).
- **`E1`:** Clean `147-bp` `ACGT` (`0` `N` bases in `[c - 73, c + 74)`).
- **`E2` (Primary both-junction recoverability proxy):** Using an exact `DEV`-wide canonical `31-mer` uniqueness index (`878,728,145` valid occurrences, `323,994,609` unique [`36.87%`], `61,958,118` distinct duplicated `31-mers` across all 4 `DEV` chromosomes, both strands), require `>= 1` exact unique `DEV` `31-mer` in the left `50-bp` junction flank `[c - 54, c - 4)` **AND** `>= 1` in the right `50-bp` junction flank `[c + 5, c + 55)`. *(Strict sensitivity `E2_imm31`: exact immediate `[c - 35, c - 4)` AND `[c + 5, c + 36)` `31-mers` both uniquely present once on `DEV`.)*
- **`E3` (Repeat/softmask cap):** `<= 29 / 147` (`<= 20%`) W22 WindowMasker/RepeatMasker softmasked bases in `[c - 73, c + 74)`.
- **`E4` (Flank complexity):** No homopolymer run `>= 10 bp` in either `50-bp` junction flank AND `>= 10` distinct `3-mers` in each immediate `31-bp` junction flank.

| Eligibility Step | ALL `DEV` candidate bases (`%` of `896.1 Mb`) | `singleton_1p1t` observed (`%` of `83,614`) | `singleton_1p1t_clean` (`%` of `72,459`) | `bound_B` tissue-specific (`%` of `168,619`) | `bound_B_clean` tissue-specific (`%` of `145,601`) | `bound_C` tissue-specific (`%` of `212,609`) |
|---|---:|---:|---:|---:|---:|---:|
| Raw / `E0` (`147-bp` in-bounds) | `896,067,761` (`100.00%`) | `83,614` (`100.00%`) | `72,459` (`100.00%`) | `168,619` (`100.00%`) | `145,601` (`100.00%`) | `212,609` (`100.00%`) |
| `E1` (`0` `N` in `147 bp`) | `875,467,153` (`97.70%`) | `83,532` (`99.90%`) | `72,386` (`99.90%`) | `168,451` (`99.90%`) | `145,451` (`99.90%`) | `212,415` (`99.91%`) |
| `E2` (both `50-bp` flanks `DEV-31mer` unique) | `303,555,462` (`33.88%`) | `80,456` (`96.22%`) | `69,716` (`96.21%`) | `163,468` (`96.95%`) | `141,128` (`96.93%`) | `206,692` (`97.22%`) |
| `E3` (`+ softmask_147 <= 20%`) | `170,592,865` (`19.04%`) | `76,474` (`91.46%`) | `66,254` (`91.44%`) | `155,049` (`91.95%`) | `133,855` (`91.93%`) | `195,368` (`91.89%`) |
| **`E4` (`+ flank complexity`, Primary)** | **`169,775,553` (`18.95%`)** | **`75,742` (`90.59%`)** | **`65,628` (`90.57%`)** | **`153,424` (`90.99%`)** | **`132,452` (`90.97%`)** | **`193,267` (`90.90%`)** |
| *Sens:* `E2_imm31` (immediate `31-bp` unique) | `217,933,802` (`24.32%`) | `78,065` (`93.36%`) | `67,671` (`93.39%`) | `159,013` (`94.30%`) | `137,299` (`94.30%`) | `201,306` (`94.68%`) |
| *Sens:* `E4_imm31` (`E2_imm31 + E3 + E4`) | `150,490,689` (`16.79%`) | `73,736` (`88.19%`) | `63,903` (`88.19%`) | `149,609` (`88.73%`) | `129,159` (`88.71%`) | `188,673` (`88.74%`) |

### 4.2 Risk-Set Accounting (`bio_sample x 500-bp tile`), Discordant Tiles & Retained Zero-Event Tiles

Across `DEV`, `575,207 / 1,792,138` (`32.10%`) non-overlapping `500-bp` tiles have `m_E4 >= 2` eligible candidates (`1,105` have `m_E4 = 1`; `1,215,826` have `m_E4 = 0`, predominantly retrotransposon space). Per chromosome: `chr1` (`199,275` tiles `m_E4 >= 2`), `chr4` (`163,299`), `chr7` (`116,210`), `chr10` (`96,423`).

| Regime (`bio_sample x 500-bp tile`) | Occupied sets (raw) | **Informative sets (`0 < k_E4 < m_E4`)** | Informative events (`k_E4`) | **Sets: `m_E4 >= 2` cands survive, ALL obs fail `E4`** | Events lost in all-obs-fail sets | Partial obs-fail sets (`0 < k_E4 < k_raw`) | Both cands & obs fail (`m_E4=0` / `m=1,k=0`) | Zero-event sets retained (`m_E4 >= 2`) | `m_E4` median (`p10–p90`) / `k_E4 = 1` vs `>= 2` sets |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`singleton_1p1t`** (`43` bio) | `80,029` | **`72,597`** | **`75,742`** | **`6,452`** | `6,584` | `300` | `977` / `3` | `24,654,852` | `500` (`351–500`) / `69,745` vs `2,852` |
| `singleton_1p1t_clean` (`40` bio) | `69,494` | `63,033` | `65,628` | `5,627` | `5,740` | `249` | `831` / `3` | `22,939,620` | `500` (`351–500`) / `60,680` vs `2,353` |
| **`bound_B_primary_ts`** (`43` bio) | `147,923` | **`135,458`** | **`153,424`** | **`11,436`** | `12,153` | `1,783` | `1,024` / `5` | `24,587,007` | `500` (`347–500`) / `120,519` vs `14,939` |
| `bound_B_primary_ts_clean` (`40` bio) | `128,822` | `117,928` | `132,452` | `10,017` | `10,626` | `1,467` | `872` / `5` | `22,880,335` | `500` (`347–500`) / `105,702` vs `12,226` |
| `bound_C_all_ts` (`43` bio) | `173,241` | `159,137` | `193,267` | `13,056` | `14,500` | `3,095` | `1,043` / `5` | `24,561,708` | `500` (`344–500`) / `133,763` vs `25,374` |

- **Unique genomic `500-bp` tile discordance (direct comparison to Stage 1's `42,967` tiles):** Under `singleton_1p1t`, `42,967` raw occupied tiles split into **`39,336`** informative `E4` tiles, **`2,662`** discordant tiles where `m_E4 >= 2` unused candidates survive while **all** observed events fail `E4`, and `969` tiles where `m_E4 <= 1` (`2,548` informative tiles have partial observed-event loss; **`533,209`** zero-event tiles with `m_E4 >= 2` are retained for rate diagnostics). Under `bound_B_primary_ts`, `48,416` raw occupied tiles yield **`44,821`** informative `E4` tiles, **`2,603`** all-obs-fail discordant tiles, `4,135` partial-loss tiles, and **`527,783`** zero-event eligible tiles.
- **Strict immediate-31mer (`E4_imm31`) sensitivity:** Retains `70,690` informative risk sets (`73,736` events; `97.35%` of `E4`) under `singleton_1p1t` and `132,223` informative risk sets (`149,609` events; `97.51%` of `E4`) under `bound_B_primary_ts`.

---

## 5. Untracked `DEV`-Only Opportunity Cache (`dev_opportunity_v2/`, Zero `10.3-bp` Phase Data)

Stored at `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` (`17.15 MB` total; reusable by Wave 2 without recomputing `DEV`-wide `31-mer` uniqueness):

| Cache File | Bytes | SHA256 |
|---|---:|---|
| `dev_eligibility_chr10.npz` | `2,505,781` | `313bf440fd6b694783d840c65d410e9a2831a05e12352bc7fd6fe972b08a922d` |
| `dev_eligibility_chr7.npz` | `2,979,799` | `4b74c6bff324169781c6d80249ca2a092fae2c8d5bbc133459f10047cd1a4518` |
| `dev_eligibility_chr4.npz` | `4,318,944` | `27e345fb8c8e318ac6808dcddacdd87a06909ccea929c0dcc93143df4dde7379` |
| `dev_eligibility_chr1.npz` | `4,981,470` | `1cc86aa57ded02f75fe08af1dd2f43f63c75ba05f4fdec4cb745e79e0d3d2ff4` |
| `dev_events_common_contract.npz` | `2,359,523` | `56236c717672bc02ff427eae76cff5702f7bc6c0b16e000101235bb163babe9b` |
