# External Audit Handoff — `AUDIT 36`: Tree-of-Life Track 1B (Blinded Maize *Mu* Order 1 Audits)

> **Scope: Blinded Order-1 Maize *Mu* (`GSE279993` + `Zm-W22-REFERENCE-NRGENE-2.0`) opportunity, residual Fisher information / `5,000`-unit governance, and W22 physical map inventory — ZERO real `10.3 bp` observed-event phase outcomes computed, ZERO `VAL_DEV`/`VAULT_FINAL` reads, ZERO edits to frozen code/splits.**
> *Read-only external audit & governance rulings by **Claude Opus 5.6** requested before Wave 2 / Order 4 unblinding.*

- **Frozen Track 1B Code Commit (`TRACK1B_CODE_COMMIT`):** **`a38671047f50ae1a9fb61cf9da417a877ac03126`** (`a386710`, parent `44272df`; pushed to `origin/main`)
- **Untouched Frozen Assets & Seals:** `git diff --stat 44272df..a386710 -- rust weft_phase splits investigations/tree_of_life/stage1_exp_a_maize_mu_feasibility.py` is **empty** (`rust/`, `weft_phase/`, `splits/`, `splits/TOL_STAGE0_LOCK.json`, `stage1_exp_a_maize_mu_feasibility.py`, and all pre-existing tracked/untracked files untouched). Frozen Corduroy binary `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` SHA256 = **`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`** (byte-identical).
- **100% Structural Phase-Outcome Blindness & Split Seal (`python3 -O`):** All 3 scripts contain **`0` AST `assert` nodes** and enforce `tol_guard` first at startup and in every FASTA/CSV loop under `python3 -O`, blocking **`1,316,184`** sealed `VAL_DEV` (`chr2,5,8`) / `VAULT_FINAL` (`chr3,6,9`) rows (`0` sealed bases read). **`0`** real `10.3 bp` observed-event outcomes were computed (`exp_a_blind_opportunity.py` + all 5 `.npz` caches contain zero `10.3 bp`/spectral code or fields; `exp_a_blind_neff_info.py` deletes `events_by_chrom` prior to Pass B/C and never passes `j_obs` to `compute_tile_blind_design` or score evaluation; `exp_a_w22_map_inventory.py` reads zero *Mu* outcomes).

---

## 1. Track 1B Verified Order-1 Findings (9 Committed Files)

1. **Opportunity, Ascertainment & Common-Contract Audit (`mu-opportunity`: `exp_a_blind_opportunity.py`, `results/tol_exp_a_blind_opportunity.json`, `docs/tol_exp_a_opportunity_audit.md`):**
   - **Cross-sample border defect:** Across `890,236` active non-`MI` canonical `9-bp` `DEV` rows, **`70,631 / 245,533` (`28.77%`)** of Stage 1's global `concordant_both_borders` rows paired left and right borders exclusively across **different biological samples** (`52.85%` of `1p/multi-tissue`, `55.67%` of `multi_plant_2`, `34.57%` of `multi_plant_3plus`). Inside `1p/1t` (`83,614`), **`0`** paired across biological samples while **`2,433` (`2.91%`)** paired a parent library with its verified technical replicate (`L74/L74T`, `L75/L75T`, `P79/P79T`; `81,181` same single column). On all `65/65` rows where `Combined != Left + Right` (`0.0069%`), `Combined == 2 * max(Left, Right)`.
   - **Empirical sample reconciliation:** High-read (`>= 20`) sharing resolves both GEO SOFT mismatches as submitter typos: **`L75T -> L75`** (`ND58-75`, `Jaccard = 0.7534`, `498` shared `>= 20` vs `0.01068` w/ `L76`) and **`P99 -> ND58-99`** (reciprocal #1 private germline match w/ `E99`, `9` shared, `Jaccard = 0.1579`, vs `0.01862`/`0.01926` w/ `E85`/`P85`).
   - **Nested endpoint ladder & singleton hotspot censoring:** `singleton_1p1t = 83,614` (`72,459` excl. `MuKiller` + disputed) `<= bound_A (1p collapsed) = 84,548` (`934` `multi_tissue_shared`) `<= bound_B_strict = 152,470` `<=` **`bound_B_primary (one_event_per_lineage non-parental) = 169,553`** (`168,619` `ts` + `934` `mt`; `146,377` clean) `<= bound_C (all concordant plants) = 244,143`. Thus `1p/1t` censors **`50.69%`** (`85,939 / 169,553`) of non-parental events, dropping monotonically from **`84.47%`** (`1`-event tiles) to **`25.32%`** (`26–50`-event hotspot tiles), matching `p_s prod_{r!=s}(1 - p_r)` and attenuating `15-bp` target motif IC from `1.89788` to `1.35693 bits`.
   - **Extended `[-15, +15]` motif invalidates Stage 1's `±6` mask:** Local base profiling around `center = start + 4` peaks *outside* the `9-bp` TSD at **`±6`** (`KL_tile = 0.20554 / 0.20061 bits`) and **`±7`** (`0.12388 / 0.12309 bits`), proving Stage 1's `±6` mask leaked `21.5%` of motif KL into the flanks; a minor palindromic shoulder spans **`±8..±10`** (`0.00578–0.00804 bits`) before flattening by `±11` (`<= 0.00197`). Minimum admissible primary mask is **`±7` (`130/146` steps)** with mandatory **`±8` (`128`)** and **`±10` (`124`)** sensitivity masks.
   - **Symmetric insertion-blind `E0 -> E4` opportunity cascade:** Exact `DEV`-wide `31-mer` both-flank uniqueness + `<= 20%` softmask + complexity retains **`18.95%`** of `DEV` bases (`169,775,553 bp`, `575,207` tiles `m_E4 >= 2`), **`75,742`** (`90.59%`, `72,597` informative sets) `1p/1t` events, and **`153,424`** (`90.99%`, `135,458` informative sets) `bound_B_ts` events, while exposing **`6,452`** `1p/1t` (`2,662` genomic tiles) and **`11,436`** `bound_B` all-obs-fail risk sets (`m_E4 >= 2` surviving candidates, `0` surviving observed events).
2. **Residual Fisher Information & `5,000`-Unit Governance (`mu-neff-info`: `exp_a_blind_neff_info.py`, `results/tol_exp_a_blind_neff_info.json`, `docs/tol_exp_a_neff_governance.md`):**
   - **Full-DEV exact step-axis residual information (no subsampling):** Exact `146`-step cropped-DPSS filters (`±7/±8/±10`: `130/128/124` steps; `weft_phase.dsp` parity `<= 1.47e-17`, mutation error `0.0`) under full `60`-col nuisance projection on `strict_1p1t_all` (`69,814` `25-mer`-eligible events; `lineage_all = 202,672`) yield `1-df cos` `I_res` = **`837.43`** (`gamma=0`, `m_eff=430.0`) `->` **`820.35`** (`gamma=1.0`, `m_eff=103.8`, `98.0%`) `->` **`801.26`** (`gamma=1.5, delta=0.5`, `m_eff=33.4`, `95.7%`, `66,646.9` uniform-SD equiv. events; `lineage_all`: `2,382.32 -> 2,322.51`). Exact `2-df` least retained fraction `lambda_min(I_0^{-1/2} I_res I_0^{-1/2})` = **`99.76%`** (`±7`), **`99.73%`** (`±8`), **`99.50%`** (`±10`).
   - **Multi-chrom `chr1,4,7,10` ACF & `200`-draw blinded null `DEFF`:** Event-count ACF decays `0.394` (`500 bp`) `-> 0.0225` (`10 kb`) `-> 0.0045` (`25 kb`); squared null scores `u_s^2` decay **`+0.1162`** (`500 bp`) `->` **`+0.0065`** (`10 kb`) `->` **`+0.0012`** (`25 kb`); blinded null `u_s` ACF is `~0.000` and **`DEFF ~ 1.000`** (`[0.96, 1.04]` at `100 kb`) under both well-specified and `60`-col-orthogonalized stress nulls.
   - **Honest `5,000`-unit governance & `< 20` active plants:** Unthinned `100-kb` Kish `N_eff` **FAILS `5,000`** (`strict`: **`3,237.9`** count / `3,176.1` info on `6,592` occupied; `lineage`: **`2,602.3`** / `2,490.4` on `6,731`); `50-kb` **FAILS** (`4,403.6` / `3,433.5`); **`25-kb` PASSES strict** (`5,610.4` / `5,374.2`); **`5-kb` PASSES lineage** (`6,176.2` / `5,568.1`); greedy thinning at **`D_min = 10 kb`** clears `100-kb` block `N_eff` (**`5,120.5`** strict / **`5,238.2`** lineage, retaining `17.0%` / `6.1%` events). `GSE279993` has only **`17 < 20` active plants** (`+ 3` `MI` controls; **`N_eff_plant = 15.79`**, `15.11` excl. `E61/E74`, `13.80` excl. plants `ND58-61/74`, max plant `ND67-52 = 10.38%`), requiring small-cluster / panel-restricted plant calibration alongside `>= 50–100 kb` block clustering.
3. **W22 Physical Chromatin & Accessibility Map Bridge (`mu-w22-maps`: `exp_a_w22_map_inventory.py`, `results/tol_exp_a_w22_maps.json`, `docs/tol_exp_a_w22_map_bridge.md`):**
   - **Forensic accession correction:** Live ENA/NCBI queries prove `PRJNA412120` is *Burkholderia pseudomallei* (`17` clinical WGS runs); Springer et al. (2018) W22 DNS-seq `SRP118121` belongs to **`PRJNA407954`** (`4` `PAIRED` `2 x 50 bp` runs, `100%` W22 `SAMN07664462` 9-day shoots, **`56.768 GB`** total / `31.144 GB` Heavy-only -> AWS EC2 Spot required; `0` processed tracks; `0.1728` raw frags/bp -> **broad occupancy/DNS + DEV aggregate leaf/shoot Stipulation-S1 metaplot ONLY, NOT single-site dyad anchor**).
   - **Zero single-site dyad-resolved W22 reference & tissue gaps:** Confirmed **zero** public single-site dyad-resolved W22 mononucleosome maps, **zero** W22 pollen chromatin maps, and **zero** W22 endosperm/root MNase-seq exist.
   - **Immediate local covariate & secondary exclusions:** **`GSE254486`** (`PRJNA1070661`, MaizeCODE W22 ChIP-seq: `32` `W22 v2`-native PE GSMs; `24` live HTTP `200` peak files = **`41.61 MB`**) is the **only** immediately local `W22 v2` broad-chromatin covariate matching `GSE279993` **Endosperm** and **Root**. `PRJNA709664` (`16.854 GB`, `0` processed BED/bw) is leaf-only broad ATAC; `PRJNA1174408` (`10.727 GB`, `n=1`) is leaf backup; `GSE294039` (`B73xW22` F1) and `PRJNA384363` (`0.0052` reads/bp SE) are excluded; **`PRJEB69301`** (B73 ONT SAM-seq: **`1,130.96 GB`** raw, `0` processed tracks, NAR DOI points to bioRxiv preprint) is intractable/do-not-stage; Rice `GSE53027` (`240.77 MB` `TIGR5` / `17.997 GB` PE) is cross-species comparator only.

---

## 2. Clean-Context Internal Review Fixes (`verify-maize`, `#78`, `#85` -> Closed `#86`, `#90`, `#92`)

Independent clean-context Neon audit (`verify-maize`) cleared `mu-neff-info` with **`0` bugs** (byte-for-byte MD regeneration, exact integer cross-parity with `mu-opportunity`, independent anisotropic `2x2` `lambda_min` check) and caught **2 small integrity/backing fixes**, both resolved and re-verified (`#92`):
1. **`mu-opportunity` (`#85 -> #86`):** Updated `docs/tol_exp_a_opportunity_audit.md` `singleton_retention_frac` range from 2nd-extremes (`L83` `0.3392` / `P79` `0.5806`) to exact JSON min/max (`0.3301` in `L78` to `0.5944` in `P75`, retaining `L83`/`P79` parenthetically).
2. **`mu-w22-maps` (`#78 -> #90`):** Replaced two hard-coded metadata statements in `exp_a_w22_map_inventory.py` with live NCBI queries — `_ncbi_esearch("gds", "PRJNA1174408 OR SRP539299")` (`count = 0`) and `GSE294039` GSM brief scan (`6/150` W22 F1 samples) + GDS `esummary` (`PRJNA1101486`) — and regenerated `results/tol_exp_a_w22_maps.json` cleanly under `python3 -O`.

---

## 3. Claims-to-Artifacts Ledger & Manifests

| Claim / Verified Metric | Artifact Path(s) | Exact Backing Key / Section |
|---|---|---|
| Blindness (`0` `10.3 bp` outcomes), `0` AST `assert`s, `1,316,184` sealed rows blocked | All 3 scripts & 3 JSONs | `real_10_3bp_phase_outcomes_computed=false`, `metadata.real_10p3bp_phase_outcomes_read=false`, `split_lock.mu_outcomes_accessed=false` |
| `70,631` cross-bio-sample false border pairs (`0` in `1p/1t`, `2,433` tech-rep); `L75T->L75` (`0.7534`), `P99->ND58-99` (`0.1579`) | `results/tol_exp_a_blind_opportunity.json`; `docs/tol_exp_a_opportunity_audit.md` §1 | `gse279993_provenance_and_reconciliation.{border_concordance_audit,sample_reconciliation}` |
| Nested ladder (`83,614` vs `169,553` `bound_B_primary`; `50.69%` censoring, `25.32%` hotspots); `±6`/`±7` motif (`0.205`/`0.123 bits`), `±8..±10` shoulder; `E4` (`75,742`/`153,424`, `6,452`/`11,436` all-obs-fail) | `results/tol_exp_a_blind_opportunity.json`; `docs/tol_exp_a_opportunity_audit.md` §2–4 | `lineage_vs_singleton_and_sensitivity`, `common_contract_opportunity_and_motif.{hotspot_burden_vs_singleton_retention,extended_motif_footprint_pm15,risk_set_table_bio_sample_x_500bp_tile}` |
| Full-DEV `I_res` (`837.43 -> 820.35 -> 801.26`, `m_eff` `430.0 -> 33.4`), `2-df` `lambda_min` (`99.76%`/`99.73%`/`99.50%`), multi-chrom ACF (`u_s^2` `+0.1162 -> +0.0065 -> +0.0012`, `DEFF ~ 1.000`) | `results/tol_exp_a_blind_neff_info.json`; `docs/tol_exp_a_neff_governance.md` §2–3 | `residual_fisher_information`, `spatial_dependence_and_neff.{spatial_acf_short_40_to_5000bp,spatial_acf_long_500bp_to_500kb,block_stabilization}` |
| `5,000`-unit governance (`100-kb` fail `3,237.9`/`2,602.3`; `50-kb` fail; `25-kb` strict `5,610.4`; `5-kb` lineage `6,176.2`; `D_min=10 kb` `5,120.5`/`5,238.2`); `17 < 20` active plants (`N_eff_plant=15.79`) | `results/tol_exp_a_blind_neff_info.json`; `docs/tol_exp_a_neff_governance.md` §4–6 | `spatial_dependence_and_neff.{block_stabilization,greedy_thinning}`, `plant_level_concentration` |
| `PRJNA412120` = *B. pseudomallei* vs `PRJNA407954` (`56.768 GB` AWS-only broad/metaplot); zero single-site dyad W22 map; `GSE254486` (`41.61 MB` local Endosperm/Root); `PRJEB69301` (`1,130.96 GB`, 0 processed) | `results/tol_exp_a_w22_maps.json`; `docs/tol_exp_a_w22_map_bridge.md` §1–4 | `primary_same_genotype_w22.{srp118121_w22_dns_mnase,gse254486_maizecode_w22_chip}`, `secondary_cross_genotype_and_monocot_comparators.b73_samseq_prjeb69301` |

### Committed Track 1B File Manifest (`a38671047f50ae1a9fb61cf9da417a877ac03126`, 9 new files, `27,798` lines, `1.02 MB`)

| SHA256 (verified programmatically) | Lines | Bytes | Path |
|---|---:|---:|---|
| `87c7ec90eff134131cc59c74298ebeb34765106ea0b0bd4422c2e66dc83e744e` | `2,115` | `97,049` | `investigations/tree_of_life/exp_a_blind_opportunity.py` |
| `24554fb7cafbc9343e3baeae5d67dab28ad874d76ff97472bc6da112f7b9e4bd` | `5,477` | `166,064` | `results/tol_exp_a_blind_opportunity.json` |
| `01dc0238583d56b8e9ec4ab21a9557afbdf7ca939f8ea58918695c63952427d9` | `175` | `25,665` | `docs/tol_exp_a_opportunity_audit.md` |
| `cc17b4427ef12bbc3dbeb84092c97c440581391cfa780241d39dbd60f8b609c6` | `2,599` | `130,682` | `investigations/tree_of_life/exp_a_blind_neff_info.py` |
| `679586aa6f779551c6d43fa349dc1923872da439183c79cd4f9875053cb014bd` | `14,526` | `437,724` | `results/tol_exp_a_blind_neff_info.json` |
| `38cb0c3d92c4298c12a5039e54735e12e86a0bdfd2c52a643a66475d9f033335` | `198` | `21,380` | `docs/tol_exp_a_neff_governance.md` |
| `a324642e2c4fb80dc544e0c6bcbeeda19320efdb7949f3c961e5bbb2ff24a83c` | `990` | `52,208` | `investigations/tree_of_life/exp_a_w22_map_inventory.py` |
| `bc53296dc5d70aae59f4f5b1a6fb117153f9302f407e303a560000ad3696c0b0` | `1,620` | `72,912` | `results/tol_exp_a_w22_maps.json` |
| `e579cfbe2f27e84146612ea477faec2e33ced8543a47f7e6362736bbdac8609d` | `98` | `18,921` | `docs/tol_exp_a_w22_map_bridge.md` |

### Untracked `DEV`-Only Opportunity Cache (Local Only — Never Committed to Git)

Located at `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` (`17.15 MB` total; `0` `10.3-bp` phase fields):
- `dev_eligibility_chr1.npz` (`4,981,470 B`): `1cc86aa57ded02f75fe08af1dd2f43f63c75ba05f4fdec4cb745e79e0d3d2ff4`
- `dev_eligibility_chr4.npz` (`4,318,944 B`): `27e345fb8c8e318ac6808dcddacdd87a06909ccea929c0dcc93143df4dde7379`
- `dev_eligibility_chr7.npz` (`2,979,799 B`): `4b74c6bff324169781c6d80249ca2a092fae2c8d5bbc133459f10047cd1a4518`
- `dev_eligibility_chr10.npz` (`2,505,781 B`): `313bf440fd6b694783d840c65d410e9a2831a05e12352bc7fd6fe972b08a922d`
- `dev_events_common_contract.npz` (`2,359,523 B`): `56236c717672bc02ff427eae76cff5702f7bc6c0b16e000101235bb163babe9b`

---

## 4. Copy-Paste Audit Prompt for Claude Opus 5.6

```text
Please perform a read-only external audit of Track 1B (Blinded Maize Mu Order 1) at frozen commit a38671047f50ae1a9fb61cf9da417a877ac03126 (docs/audit/HANDOFF_AUDIT_36_TRACK1B_MAIZE_ORDER1.md) prior to Wave 2 / Order 4.
Confirm rust/, weft_phase/, splits/, stage1_exp_a_maize_mu_feasibility.py, and corduroy _core...so (SHA256 68a1a948...) are untouched, and verify 100% phase-outcome blindness (0 real 10.3 bp outcomes, 1,316,184 sealed rows blocked under -O).
Audit the 3 suites (exp_a_blind_opportunity.py, exp_a_blind_neff_info.py, exp_a_w22_map_inventory.py + JSON/MD reports) and the two closed #78/#85 internal review fixes, tagging any issues [BLOCKING] or [WORDING].
Please provide explicit governance rulings before Wave 2 on: (1) the 5,000-unit floor (unthinned 100-kb Kish N_eff fails at 3,237.9/2,602.3 vs 25-kb strict 5,610.4 / 5-kb lineage 6,176.2 / D_min=10 kb thinning 5,120.5/5,238.2, while keeping >=50-100 kb clustered inference);
(2) 17 < 20 active plants (N_eff_plant=15.79, panel-restricted / small-cluster calibration); (3) primary mask ±7 (130 steps) + ±8/±10 sensitivity; and (4) primary endpoint bound_B_primary (169,553) vs singleton_1p1t (83,614) + W22 map bridge (local GSE254486 vs AWS-deferred PRJNA407954).
```
