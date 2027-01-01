# External Audit Handoff — `AUDIT 48` (Pass 48): `EXP T-TSS` Stage 0 + Stage 1 (`P0 → P4` Frozen `Model M2 v0.4`, `DEV` + Exposed Calibration Anchors)

> **STATUS: `CONFIRMATORY — AWAITING AUDIT (CLAUDE OPUS 5.6 PASS 48)`**
> **Parent Commit (`HEAD`):** `5c6a3bcdcbbb6b116aa4985ed715a9640cbfdd6f` (`5c6a3bc`, latest `main` including parallel `paramecium_exp_b`), anchored on Pass-47 `pos_lab` closure baseline `102d0fc` (`git diff HEAD` = **empty** across all frozen assets: `pos_lab/` read-only SHA256 `83279c277258d5154b55a6c748817c39bda21add71f1f6b96a62bb3e27e260c0`, `rust/`, `weft_phase/`, `choice_lab/`, `splits/CORDUROY_DEV_LOCK.json`, `investigations/tree_of_life/TOL_STAGE0_LOCK.json`, `results/tol_exp_a_order4_real_dev.json`).
> **Held-Out Vault Seal & `Steer 236` / `Steer 243 Option (b)` Scope:**
> - **Strictly `DEV` ONLY** for *S. cerevisiae* (`R64` `DEV`, 8 odd chroms), Human (`hg38` `DEV`, 11 odd chroms), Mouse (`mm10` `DEV`, 10 odd chroms), and all newly locked `75/25` `Exp T-TSS` genomes (`spar`, `smik`, `skud`, `suva`, `crei`, `cfam`, `mmul`, `taes_cs`); **`VAL_DEV` & `VAULT_FINAL` remain 100% SEALED** in `splits/T_TSS_STAGE1_SPLIT_LOCK.json` (`26130f94...`, `val_dev_sealed = true`, `vault_final_sealed = true`).
> - ***S. pombe* (`chrI+II`) and *A. thaliana* (`TAIR10`) are labeled strictly as `exposed calibration data` (never `DEV`)** per `Steer 236`.
> - **Programmatic Seal Proof:** `0` `VAL_DEV`, `0` `VAULT_FINAL`, and `0` *Conringia planisiliqua* chromosomes across all `20/20` staged `.npz` files under `/home/oliver/data/weft_phase_ext/t_tss_stage1/staged/`; `SplitGuard` executes first in every parser loop (`guard.py` + `11` staging/adapter/runner modules); all `5` temporary `scratch_*` directories verified **`0` bytes** (`0` leftover FASTQ/SAM scratch); `tests/test_t_tss_p1_adversarial.py` **`12/12` PASS** (`7.47s`, `OMP_NUM_THREADS=1 python3 -O`); all `24` `.py` files **`<= 650 LOC`**, **`0` AST `assert`s**, `py_compile` clean.
> - **`Steer 243 Option (b)` Scope:** Any `fit_tss_dual_barrier` 95% CIs are statistical-only with an explicit **`>= 15 bp` systematic model uncertainty** under unmodeled smooth background features; zero `<= 15 bp` exact-position or NFR-width difference claims are made anywhere in `Exp T-TSS`.
>
> **O.J.R. & Claude Opus 5.6 Stipulation-S1 Visual Inspection Request (`AGENTS.md` §2 Rule 11):** Please visually inspect all **`13` Stipulation-S1 phasing overlays** in `results/t_tss/` (every alignment and sub-floor/null verdict below is gated on visual inspection of these plots):
> 1. `results/t_tss/stipulation_s1_m2_spom_sharp.png` (`3230abf68395d87900f8dafaf008bb59d3f40fa94819cf4833831896b3721f07`, `379,774 B`) — *S. pombe* H4S48C (`exposed calibration data`, `10.30 bp` Panel-C peak `chi2 = 1537.49`, canonical `pi` register)
> 2. `results/t_tss/stipulation_s1_m2_scer_sharp.png` (`74e7002737328a5b00fdab912e35c1c73a62918c1cfb5c15390b7a5d5b500783`, `381,732 B`) — *S. cerevisiae* H3Q85C (`R64 DEV`, `10.30 bp` peak `chi2 = 315.25`)
> 3. `results/t_tss/stipulation_s1_m2_hg38_hela_k562.png` (`142f6e38bc2a3df55fb0e1733b60de7758d75ff4b4ea0ce22b9f2dac4a86a601`, `399,917 B`) — Human HeLa H4S47C (`hg38 DEV`, `r77 = #4/78`, `phase = 3.1182 rad`)
> 4. `results/t_tss/stipulation_s1_m2_atha_leaf_mono.png` (`bf4a2d006454ddbfb5a5166a9ce41666f33b1c058c5a5b914be62c14e8bde4f4`, `407,349 B`) — *A. thaliana* Leaf `mono` (`TAIR10 exposed calibration data`, `TIER_3`)
> 5. `results/t_tss/stipulation_s1_m2_atha_leaf_core_bias_demo.png` (`95502d6d262300335e50de4db731b4aea6f28302bae8822ac95ef780a83c0c10`, `412,561 B`) — *A. thaliana* `core_142_152` MNase AT-cut bias demo (`exposed calibration data`)
> 6. `results/t_tss/stipulation_s1_m2_spar_pe_mono.png` (`19e49455e0831fafbea61eb6cca22a813e43b2a87410625f697233e0463b8015`, `369,102 B`) — *S. paradoxus* PE-MNase (`DEV`, `TIER_2`, zero-shot `4B`)
> 7. `results/t_tss/stipulation_s1_m2_smik_pe_mono.png` (`13ea90bb411cf80bec80822d49f396483ab7041888144098ea11e4f6c083b625`, `383,977 B`) — *S. mikatae* PE-MNase (`DEV`, `TIER_2`, zero-shot `4B`)
> 8. `results/t_tss/stipulation_s1_m2_crei_invivo_mono.png` (`dd8e24a4309d400e1869cd8be5bf2e19be9d8f8a5926bb3b847e1729281c3ef9`, `391,528 B`) — *C. reinhardtii* *in vivo* PE-MNase (`DEV`, `TIER_3`)
> 9. `results/t_tss/stipulation_s1_m2_mmul_cd4_cut73.png` (`f37eb79e1d802bb6f518272e061f2c06ef380bfe48baeff06c96814f63b57315`, `450,036 B`) — Rhesus Macaque `CD4+` Micro-C `cut73` (`DEV`, `TIER_3`)
> 10. `results/t_tss/stipulation_s1_m2_cfam_cd4_cut73.png` (`40d7fc5aacdee21a5afd5cd5dc95d6994a5695a916936a93c16f035f178f7fc3`, `434,328 B`) — Dog `CD4+` Micro-C `cut73` (`DEV`, `TIER_3`)
> 11. `results/t_tss/stipulation_s1_m2_frame_h_yeast.png` (`dce2e57dd84ac84a6bd1834c0fbd8c169d5ef8bd9e950317c19415d54e1f7309`, `291,832 B`) — Frame-H `PAIR_YEA_02_PE` (`spar <-> smik` constitutive `N = 729`, `TIER_2`)
> 12. `results/t_tss/stipulation_s1_m2_frame_h_yeast_skud_suva.png` (`b2974dd07c74d510048dece26bcf8372cad187c62ed652f1b16235f0667aa70f`, `280,195 B`) — Frame-H `PAIR_YEA_03_SKUD_SUVA` (`N = 807`, `TIER_3`)
> 13. `results/t_tss/stipulation_s1_m2_frame_h_mammal_03_cut73.png` (`9276e92873fc3d75fddb0923b794683a9bf2bddf528c4eaf44d4d85352005198`, `309,472 B`) — Frame-H `PAIR_MET_03_MMUL_CFAM_CD4` `cut73` (`N = 166`, `TIER_3`)

---

## 1. Summary of Clean-Context Internal Reviews (`SANDBOX → CONFIRMATORY`)

Four independent clean-context reviews were executed prior to submission (full chronology in `LAB_NOTEBOOK.md` Entries `46–48`):

1. **`P1` 14-Bug Engine & Adapter Audit (`#52`):** Caught and fixed 14 defects across all 7 engine modules — including odd `delta_tss` half-integer crash in `forecast_softmax.py`, L-BFGS-B `valid_mask` gradient bug (`8.5e-2 → < 1e-6`), per-pattern `'N'`-base `v_gain` in `pos_lab_bridge.py`, `mm9 -> mm10` alias collision in `guard.py`, `-`-strand `three_prime` 1-bp shift in `starts_adapter.py`, QNAME monotonicity & mate-pair guards in `map_adapter.py`, and `NaN` resilience in `ceiling_and_gates.py`/`stipulation_s1_plots.py` — adding regression tests (`11/11 -O` PASS).
2. **`lookahead-auditor` 6-Item Pre-Confirmatory `v0.4` Audit (`#83`, re-verified `#89`):** Caught and fixed before the `R = 500` run: (i) yeast gapped-`hist` vs ungapped-`seq` misalignment (`col_to_phys` homologous projection restored identity `0.3546 → 0.8582`, `0.0 bp` drift); (ii) *S. pombe* `H4S48C` `±2.5 bp` `pi`-inverting shift replaced by exact `+1/-1` primary-cut centering (locking `spom` onto canonical `pi = 2.8469 rad`, `A_DW,diff = 0.899`); (iii) Mammals `cut73` `TIER_3` wiring & refusal of un-ceilinged `.npz`s; (iv) Wheat `u50 >= 0.80` filter, `TIER_3` suppression, `Placebo-1`, `B4`, and Stipulation-S1 wiring; (v) `use_logit_psf=True`, `utr5 > 160 bp` non-coding sensitivity, dual `panel_restricted` vs `cgm_two_way` SEs, and separate `TIER_2`/`TIER_3` Holm families; and (vi) vectorized `_fast_p1_obs` (`<= 1e-13` parity), bringing tests to **`12/12 -O` PASS**.
3. **Visual Stipulation-S1 Panel-C `chi2` & Subtitle Audit (`#106`):** Wired `scan_rival_periods_local` `score_stats` directly into Panel C (`Block-clustered score chi2`, matching `r77 = #1/78` at `10.30 bp` visually), wrapped/shortened Frame-H subtitles with `bbox_inches="tight"`, and re-ran deterministic `--mode confirmatory-dev --model m2 --n-perm 500 --seed 20261231` (`687.49s`, **`ALL_STATS_BIT_IDENTICAL = True`** across all 8 statistical sections).
4. **Final Clean-Context Seal, Integrity & Claims-to-JSON Audit (`p4-final-auditor`, this handoff):** Programmatically verified `0` held-out leaks across all `20/20` staged `.npz`s, `0` frozen-asset diffs, `0` bytes scratch, `0` AST `assert`s across `24` `.py` files (`<= 650 LOC`), `12/12 -O` PASS, and caught & corrected three Entry-48 doc precision items (zero frozen code or JSON changes): exact `687.49s` post-`#106` runtime, exact `20/22` (`15/15` `DEV` + `10/10` Obj-2 PASS; `2/22` exposed-calibration sub-arms fail) pseudosplit counts, `Steer 236` `exposed calibration data` wording for `spom`/`atha`, and distinguishing strictly negative `atha_leaf_mono_4a` naked gDNA (`-0.000274`) from positive `atha_leaf_core_bias_demo` (`+0.000830`) cut-bias demo.

---

## 2. Programmatic Headline Results (All Numbers Read Directly from Committed JSON/TSV Artifacts)

### 2.1 Stage 0 Metadata Reconciliation & `P0` `75/25` Syntenic Split Locks (Zero Outcomes Read)
- **Stage 0 (`results/t_tss_stage0_inventory_summary.json` `3c528e0f...`, `results/t_tss_stage0_provenance_probe.json` `ec09e613...`):** `135` reconciled species rows (`docs/pos_lab/stage0_campaign/SPECIES_INVENTORY.tsv`, `27` cols, `336dd792...`, from `185` raw rows minus `52` duplicates plus `2` Wave-2 additions, `11` taxid normalizations) and `51` evolutionary pairs (`EVOLUTIONARY_PAIRS.tsv`, `17` cols, `9f452b14...`), with `biological_outcomes_read = false` and `sealed_vault_payloads_read = false`.
- **`P0` Split Locks (`splits/T_TSS_STAGE1_SPLIT_LOCK.json` `26130f94...`):** `18` genomes locked (`9` `FRESH_75_25_ELIGIBLE`: `cfam` `75.0%`, `crei` `75.2%`, `mmul` `75.7%`, `panu` `75.7%`, `skud` `78.1%`, `smik` `74.0%`, `spar` `77.9%`, `suva` `76.5%`, `taes_cs` `73.0%` [Groups `1,2,3,4,7` vs sealed `5,6`]; `8` calibration/legacy-locked: `atha_TAIR10`, `ce11`, `dm6`, `spom`, `scer_R64` [`44.2%` DEV], `hg38` [`51.2%` DEV], `mm10` [`52.0%` DEV], `mm9` [`52.1%` DEV]; `1` `PARTIAL_DEV_LOCKED`: `zmays` [`42.2%` DEV]). `834` straddling orthogroups excluded -> **`0.0000` post-mask orthogroup straddling rate across `18/18` organisms**.

### 2.2 Blinded Stage-1A Physical Measurement-Ceiling Routing (Zero Sequence Features)

| Assigned Tier | Staged Arms (`results/t_tss/stage1a_ceiling_*.json`) | Key Blinded Physical Ceiling Metrics |
|---|---|---|
| **`TIER_1A`** (`4A + 4B`) | `spom_sharp` (`exposed calibration data`, `H4S48C`, `N = 3,767`, `94.6%` sharp) | `sigma_meas = 0.82 bp`, `A_DW,emp = 0.899`, `r_half_mean = 0.993`, `r_half_phasor = 0.951`, `r_delta_tr = 0.991` (`+1/-1` primary-cut centered) |
| **`TIER_2`** (`4B` indiv.) | `scer_sharp` (`R64 DEV` `H3Q85C`), `spar_pe` (`GSE71929` `DEV`), `smik_pe` (`GSE71929` `DEV`), `mm10_e14_mnase_sharp_tss` (`mm10 DEV`) | `scer`: `r_half = 0.852, r_phasor = 0.771, r_delta_tr = 0.664`; `spar_pe`: `r_half = 0.965, r_delta_tr = 0.670`; `smik_pe`: `r_half = 0.947, r_delta_tr = 0.567`; `mm10_sharp`: `r_half = 0.791, r_delta_tr = 0.647` |
| **`TIER_3`** (`AGGREGATE_ONLY`) | `atha_TAIR10` (`exposed calibration data`), `C01_crei_invivo`, yeast `SE`/`F1` maps, `hg38_hela_chem`, `cfam`/`mmul` `CD4+` Micro-C `cut73` (`452` `PAIR_MET_03` pairs) | `atha`: `2 cos(pi*L/10.3) = +0.8551` in `core_142_152`, **`51.51%`** unbiased per-promoter (`211.7%` aggregate) naked-DNA phasor projection -> `naked_dna_bias_pass = false`; `crei_invivo`: `q50 = 7.0, r_half = 0.836, r_delta_tr = 0.342`; `hg38_hela`: `r_half = 0.791, r_phasor = 0.646`; `cfam`/`mmul` `cut73`: `r_half = 0.616 / 0.359`, `r_delta_tr = 0.293 / 0.348` (Gate 1 `PRO-seq` failed both mammals: `med = +6.0/+7.0 bp, IQR = 22.0 bp` -> Baboon skipped) |
| **`TIER_4_STOP_AT_CEILING`** (`7/7` hard-refused in `P4`) | `wheat_u50_ge080_dev_promoters`, `wheat_triad_u50_ge080_genes`, `mmul_microc_mono_cd4_active`, `cfam_microc_mono_cd4_active`, `hg38_k562_benzonase_dev`, `mm10_f1_129xcast_diploid_dev`, `C02_crei_invitro` | **Wheat `14.55 Gb` `2×51 bp` DNS-seq:** `9/9` slices `q50 = 0.0` (`mono_120_170` mean `0.25`; `11×` AWS scaling projects `~2.7` reads vs `>= 25` needed -> **saved `$81.29` Spot / `169.36 h` AWS spend**); **Mammals `mono`:** `0.19%–0.55%` across `4` donors (`74–80%` dinuc); **K562 Benzonase:** `84.0%/63.6%` in `50–119 bp`, `amp = 0.515/0.466` vs naked `0.034` (**`14.6×`** chromatin ladder, `mono q50 = 0.0`); **Mouse F1 `129×CAST`:** `50.53%` allelic balance (`597.0 vs 597.5`), **`67.04% < 120 bp`** (`q50 = 2.0`); **`crei_invitro`:** `q50 = 3.0` (`metaplot r = 0.7609` vs *in vivo*) |

### 2.3 Single-Shot Frozen `Model M2 v0.4` (`R = 500`, `seed = 20261231`, `687.49s`, `0` Warnings) — `DEV` Verdicts (`results/t_tss/p4_dev_calibration_and_discovery.json` `32f68d74...`)

#### Objective 1 — Chemical Calibration Anchors (Universal Canonical `pi` [`SS`-at-dyad] Register Across `1.5 Gyr`)
| Arm (Split Status) | Regime | `N` (`100-kb` Blks) | `mean g` (`cv5`) [nats] | `g_reg` / `g_turn` | `t` (`p_1s`) | `B4 swap p` / `sf p` | `r77` Rank (`chi2`) | Phase [rad] | `utr5 > 160` (`n`, `g`, `t`) | Pseudosplit `rho` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `spom_sharp` (`exposed cal`) | `4A` | `3,767` (`127`) | **`+0.01032`** (`+0.01022`) | `+0.00920` / `+0.00113` | `+20.26` (`9.5e-42`) | `0.0020` / `0.0020` | **`#1/78`** (`1537.5`) | **`2.8469`** | `1,286`, `+0.01054`, **`+11.70`** | `-0.0267` (PASS) |
| `scer_sharp` (`R64 DEV`) | `4A` | `1,592` (`57`) | **`+0.00987`** (`+0.00953`) | `+0.01054` / `-0.00067` | `+8.48` (`6.4e-12`) | `0.0020` / `0.0020` | **`#1/78`** (`315.2`) | **`3.0853`** | `233`, `+0.01264`, **`+4.61`** | `-0.0033` (PASS) |
| `hg38_hela_k562` (`hg38 DEV`) | `4A` | `3,062` (`2,060`) | **`+0.02784`** (`+0.02717`) | `+0.02932` / `-0.00148` | `+8.21` (`1.9e-16`) | `0.0020` / `0.0020` | **`#4/78`** (`233.7`) | **`3.1182`** | `1,074`, `+0.01980`, **`+3.39`** | `-0.0122` (PASS) |
| `spom_sharp_4b` (`exposed cal`) | `4B` | `3,767` (`127`) | `+0.00109` (`+0.00100`) | `-0.00008` / `+0.00117` | `+3.18` (`0.00094`) | `0.0020` / `0.0020` | — | — | `1,286`, `+0.00110`, `+1.72` | `-0.0792` (**FAIL**) |
| `scer_sharp_4b` (`R64 DEV`) | `4B` | `1,592` (`57`) | `+0.00036` (`+0.00033`) | `+0.00002` / `+0.00035` | `+1.08` (`0.1424`) | `0.0220` / `0.1038` | — | — | `233`, `-0.00004`, `-0.04` | `+0.0040` (PASS) |
| `hg38_hela_k562_4b` (`hg38 DEV`) | `4B` | `3,062` (`2,060`) | `+0.00024` (`-0.00019`) | `+0.00002` / `+0.00022` | `+0.73` (`0.2331`) | `0.0858` / `0.2236` | — | — | `1,074`, `-0.00028`, `-0.47` | `-0.0039` (PASS) |
| `mm10_e14_mnase` (`mm10 DEV`) | `4B` | `4,309` (`2,709`) | `+0.00002` (`-0.000003`) | `-0.000002` / `+0.000017` | `+0.39` (`0.3472`) | `0.3393` / `0.3473` | `#47/78` (`23.0`) | — | `1,512`, `+0.00005`, `+0.80` | `-0.0416` (PASS) |
| `atha_leaf_mono` (`exposed cal`) | `4B` | `8,594` (`1,083`) | `+0.00040` (`+0.00037`) | `-0.000003` / `+0.00040` | `+2.75` (`0.0030`) | `0.0020` / `0.0020` | `#63/78` (`46.0`) | — | `3,364`, `+0.00017`, `+0.73` | `-0.0194` (PASS) |
| `atha_leaf_mono_4a` (`exposed cal`) | `4A` | `8,594` (`1,083`) | `+0.00094` (`+0.00087`) | `0.00000` / `+0.00094` | `+4.49` (`4.0e-06`) | `0.0020` / `0.0020` | — | — | `3,364`, `+0.00131`, `+3.77` | `+0.0456` (PASS) |
| ↳ `atha_mono_4a` naked gDNA ctrl | `4A` | `7,672` (`1,078`) | **`-0.00027`** (zero-shot) | `-0.000004` / `-0.00027` | **`-1.99`** (`0.9765`) | `0.4371` / `0.9641` | — | — | `3,056`, `-0.00031`, `-1.45` | `+0.0909` (**FAIL**) |
| `atha_core_bias_demo` (`142–152`) | `4A` | `5,251` (`1,055`) | `+0.00114` (`+0.00101`) | `+0.00001` / `+0.00114` | `+3.46` (`0.00028`) | `0.0020` / `0.0020` | `#70/78` (`20.2`) | — | `2,133`, `+0.00139`, `+2.67` | `-0.0091` (PASS) |
| ↳ `atha_core` naked gDNA demo | `4A` | `679` (`485`) | **`+0.00083`** (cut-bias!) | `+0.00009` / `+0.00074` | **`+2.23`** (`0.0132`) | `0.0240` / `0.0299` | — | — | `309`, `+0.00086`, `+1.50` | `+0.0015` (PASS) |

*Key Obj-1 Takeaways:* (a) All `3` chemical maps lock onto universal canonical **`pi` (`SS`-at-dyad)** across `1.5 Gyr` (`2.85–3.12 rad`), remain `100%` intact outside coding sequence (`utr5 > 160 bp`: `t = +11.70, +4.61, +3.39`), and clear the `+0.005 nats` practical floor (`+0.00987` to `+0.02784`); (b) *Arabidopsis* `120–170 bp` chromatin (`+0.00094`) is strictly negative on matched naked gDNA (`-0.00027`, `t = -1.99`), whereas narrow `142–152 bp` `core` reproduces `+0.00083` (`t = +2.23`) on naked DNA, confirming why Stage-1A blocked `atha` from `TIER_1B/2`; (c) `75/25` pseudosplit coupling passes **`20/22`** total checks (**`15/15` `DEV` arms + `10/10` Obj-2 arms PASS with `|rho_cross_mean| <= 0.0470 <= 0.05`**; `2/22` failures occur solely on `exposed calibration data` sub-arms `spom_sharp_4b` `-0.0792` and `atha_leaf_mono_4a` naked ctrl `+0.0909`).

#### Objective 2 (Zero-Shot Out-of-Clade `4B` Transfer) & Objective 4 (`Frame-H` Evolutionary Displacement) — Calibrated Negative / Sub-Floor Verdict
- **Objective 2 (Zero-Shot Out-of-Clade `4B`, strictly frozen out-of-clade betas, `0/5` clear `+0.005 nats` practical floor, `0` Holm rejections):**
  - `smik_pe_mono` (`TIER_2`, `N = 3,672`, `non_fungi_4b`): `g = +0.000343`, `t = +2.02`, `p = 0.0233`, `b4_p = 0.0060`, `sf_p = 0.0180`, `r77 = #63/78`, `pseudosplit rho = +0.0470` (PASS) — **`14.6×` below `+0.005 nats` floor**; **Holm-adj `p = 0.0699` (NOT REJECTED)**.
  - `spar_pe_mono` (`TIER_2`, `N = 3,669`, `non_fungi_4b`): `g = +0.000156`, `t = +0.86`, `p = 0.1969`, `b4_p = 0.0699`, `r77 = #6/78`, `rho = +0.0222` (PASS) — **Holm-adj `p = 0.3938` (NOT REJECTED)**.
  - `crei_invivo_mono` (`TIER_3`, `N = 1,360`, `opisthokonta_4b`): `g = -0.000182`, `t = -0.49`, `p = 0.6883`, `b4_p = 0.4671`, `rho = +0.0394` (PASS).
  - `mmul_cd4_cut73` (`TIER_3`, `N = 1,226`, `non_mammal_4b`): `g = -0.000202`, `t = -0.58`, `p = 0.7190`, `b4_p = 0.2814`, `rho = +0.0348` (PASS).
  - `cfam_cd4_cut73` (`TIER_3`, `N = 1,141`, `non_mammal_4b`): `g = -0.000087`, `t = -0.31`, `p = 0.6227`, `b4_p = 0.1816`, `rho = -0.0446` (PASS).
  - *(All 5 diagnostic `4A` transfers on non-chemical maps are negative, `-0.00163` to `-0.00033 nats`, confirming Theorem 2.1 `4A` extinction on non-chemical `sigma_meas >= 6 bp` maps.)*
- **Objective 4 (`Frame-H` Evolutionary Displacement — `Placebo-1 == 0.000e+00` EXACT on `11/11` Arms; Broken-Oracle `(b)` Fails Proven; `0` Arms Clear Floors):**
  - **Sole `TIER_2` branch `PAIR_YEA_02_PE` (`spar <-> smik` `mono`, `homologous_col_to_phys`):**
    - `constitutive` (`N = 729`, pooled primary `obj4_pooled_tier2`): `dg = +0.000065`, `se_og = 0.000149` (`df = 728`), `t = +0.43`, `p = 0.3320`, `b4_p = 0.2635`, `r_b' = +0.0119`, `DiD = +0.60 bp` (`p = 0.3366`) — **`46×` below `+0.003 nats` floor**, **Holm-adj `p = 0.3938` (NOT REJECTED)**.
    - `h1` (`N = 828`): `dg = +0.000160`, `t = +1.17`, `b4_p = 0.0758`; `s_indel_small` (`N = 1,125`): `dg = +0.000128`, `t = +1.13`, `b4_p = 0.1437`; `all` (`N = 2,293`): `dg = +0.000029`, `t = +0.32`, `b4_p = 0.3673` (`broken_b_t = +3.451`).
  - **`TIER_3` Matched-Group Arms (`per_promoter_suppressed_by_tier3_routing = true`, `0/4` discovery positive):** `PAIR_MET_03_MMUL_CFAM_CD4__cut73__all` (`N = 166, G = 41, DiD = -1.92 bp, p = 0.6793, t3_b4p = 0.6687, broken_b_t = +2.333`), `PAIR_YEA_03_SKUD_SUVA` (`N = 807, DiD = -3.33 bp, p = 0.9686`), `PAIR_YEA_02_SE` (`N = 926, DiD = +1.21 bp, p = 0.1403, broken_b_t = -2.105`), `PAIR_YEA_04_SPAR_SUVA` (`N = 87, DiD = +1.24 bp, p = 0.4058`), plus calibration-only `PAIR_YEA_01_SCER_SPAR_HYBRID` (`N = 1,087, DiD = +0.81 bp, p = 0.2422`).
  - **Holm-Bonferroni Families (`alpha_one_sided = 0.025`, `zero_alpha_recycling = true`):** `holm_bonferroni_tier2_family` (`m = 3`: **`0/3` rejected**); `holm_bonferroni_tier3_family` (`m = 7`: **`0/7` rejected**).
- **Rule-5 Oracle-Fail Proof:** `Placebo-1` gives exact `0.000e+00` (`max |delta_g_evo| = 0.0`, `max |delta_mu_swap_rot| = 0.0`) on `11/11` real arms; broken-oracle `(b)` fails on real `DEV` data (`PAIR_YEA_02_PE__mono__all` `r = +0.0719, t = +3.451`; `PAIR_MET_03` `r = +0.1792, t = +2.333`; `PAIR_YEA_02_SE` `r = -0.0691, t = -2.105`) and hits `|t| > 5` on synthetic benchmarks (`test_01`).
- **Empirical Mechanistic Boundary (`PAIR_YEA_02_PE` Variance Decomposition, Recomputed Directly on `v0.4` `N = 2,293`):**
  - Cross-species `+1` nucleosome positions genuinely evolve (`Var(mu_A - mu_B) = 282.37 bp²`, `SD = 16.80 bp`, `r(A,B) = 0.7819` vs combined replicate noise `27.60 bp²` [`spar` `12.05` + `smik` `15.55`] -> **`true_evo_SD = 15.96 bp`**).
  - Yet frozen `Model M2 v0.4` `4B` envelope forecasts yield **`SD(delta_mu_swap_rot) = 0.47 bp`** (`max = 1.83 bp`, theoretical upper bound `r_max = 0.0278` — `36×` smaller than observed shifts), mirroring Obj 1 where `4B` is `10×–117×` weaker than `4A` even on chemical maps (`+0.00024..+0.00109` vs `+0.00987..+0.02784`).
  - **Scientific Verdict:** Conserved `10.3 bp` sequence periodicity governs **fine rotational register (`4A`, `~1–5 bp`, universal `pi` phase lock across `1.5 Gyr`)**, whereas **coarse multi-turn `+1` translational shifts (`4B`, `±15 bp`)** across species are dominated by non-rotational promoter architecture, TFs, and remodelers. **No unsealing of `VAL_DEV` or `VAULT_FINAL` is warranted for `4B` discovery unless explicitly directed by O.J.R./Opus.**

---

## 3. Claims-to-Artifacts Ledger

| Claim / Deliverable | Regenerating Script(s) & Docs | Machine-Readable / Test Artifact | Stipulation-S1 Figure(s) |
|---|---|---|---|
| Stage 0 metadata reconciliation (`135` species / `51` pairs) & provenance (`0` outcomes) | `compile_stage0_inventories.py`, `inventory_reconcile_rules.py`, `stage0_provenance_probe.py`; `docs/pos_lab/stage0_campaign/*.{md,tsv}` | `results/t_tss_stage0_inventory_summary.json` (`3c528e0f...`), `results/t_tss_stage0_provenance_probe.json` (`ec09e613...`) | — |
| `P0` `75/25` syntenic split locks (`18` organisms, `0.000` straddling) & `P1` engine/tests (`12/12 -O`, `0` asserts, `<= 650 LOC`) | `build_p0_split_lock.py`, `guard.py`, `pos_lab_bridge.py`, `forecast_softmax.py`, `ceiling_and_gates.py`, `starts_adapter.py`, `map_adapter.py` | `splits/T_TSS_STAGE1_SPLIT_LOCK.json` (`26130f94...`), `tests/test_t_tss_p1_adversarial.py` (`a8cbf568...`, **`12/12 -O` PASS**) | — |
| Blinded Stage-1A physical ceilings (`TIER_1A/2/3`, `7/7` `TIER_4` hard-refusals, Wheat `$81.29` saved, Mammals Gate-1/2, Benzonase `14.6×`) | `stage_p2_{calib_anchors,chlamy_and_yeast,mouse_and_human_dev}.py`, `stage_p3_{mammals_s1a1,wheat_s1a2}.py`, `{yeast,mammal}_frame_h_aligner.py`, `wheat_triad_aligner.py` | `results/t_tss/stage1a_ceiling_{calib_anchors,chlamy_and_yeast,mouse_and_human_dev,mammals_s1a1,wheat_s1a2}.json` | — |
| Frozen `Model M2 v0.4` (`R = 500`) Obj 1 (`pi` lock, `utr5 > 160`, `atha` naked ctrl) + Obj 2/4 (`0/3` T2, `0/7` T3 Holm; `11/11` `Placebo-1 == 0.0`; broken `(b)` fails) | `run_p4_dev_calibration_and_discovery.py` (`19a4023e...`), `p4_nulls_and_diagnostics.py` (`c079d063...`), `stipulation_s1_plots.py` (`af6f103d...`) | `results/t_tss/p4_dev_calibration_and_discovery.json` (`32f68d74...`), `results/t_tss/p4_sandbox_p2_smoke.json` (`d2b1dbbe...`) | **All `13` `results/t_tss/stipulation_s1_m2_*.png`** listed in header — **O.J.R. & Opus visual inspection requested** |
| `2025–2026` forward-citation & scoop recheck (OpenAlex, CrossRef, EuropePMC across `6` seeds + `5` queries -> **zero direct scoop**) | `run_p4_scoop_recheck.py` (`49030a23...`) | `results/t_tss/p4_scoop_recheck.json` (`9091c820...`, `42,457 B`) | — |

---

## 4. Exact SHA256 Manifest (`Exp T-TSS` Code, Locks & Primary Outputs) & Untouched Frozen Assets

| SHA256 (verified programmatically) | Lines | Bytes | AST `assert` | Path |
|---|---:|---:|---:|---|
| `20e8a8cbc47b0995593ada04b822865efbbb9ded5453cde59ab7273c9d5d1a96` | `8` | `322` | `0` | `investigations/tree_of_life/t_tss/__init__.py` |
| `93e84af3f5cb791b473b99c668157035eb24f4a23f0e9cd73fe6b53851ea0d4e` | `590` | `36,523` | `0` | `investigations/tree_of_life/t_tss/build_p0_split_lock.py` |
| `c8bbd85ad3350be88877d4a10495144bb95b56fe1ccac44d801b2a793eb6bac2` | `610` | `23,450` | `0` | `investigations/tree_of_life/t_tss/ceiling_and_gates.py` |
| `fe9c8d71f76e0061d3176b7302f02503b303f4fc14cb4f09b9f853fa2af24ffa` | `447` | `19,464` | `0` | `investigations/tree_of_life/t_tss/compile_stage0_inventories.py` |
| `8b96d62c5481b6d7e776c9a24e5282a9eca46ca5b44364a09e851c9b72de3d61` | `649` | `38,443` | `0` | `investigations/tree_of_life/t_tss/forecast_softmax.py` |
| `d98789bbd72937ee5856cd99bd45c622dae2793ebb4beb9b444162a5c88bcdd0` | `353` | `18,149` | `0` | `investigations/tree_of_life/t_tss/guard.py` |
| `26339ab6d38fd7e7b85a39fdd87ccb7a6a2256a630d8609f456b20478a2226d5` | `590` | `53,642` | `0` | `investigations/tree_of_life/t_tss/inventory_reconcile_rules.py` |
| `738780f95607335fb269013bb1361c4c2641bd5271ad54b1844db9537f33a463` | `482` | `27,401` | `0` | `investigations/tree_of_life/t_tss/mammal_frame_h_aligner.py` |
| `1d9bb116341c712e184f89ce88c3fed650fa4dd79cf0ada47b72de415d62755e` | `539` | `21,856` | `0` | `investigations/tree_of_life/t_tss/map_adapter.py` |
| `c079d0634cde3a0178139de51782efd564dfc369dc0693f4e738e8f4fb1bbd17` | `573` | `54,276` | `0` | `investigations/tree_of_life/t_tss/p4_nulls_and_diagnostics.py` |
| `bbbd108a04fefbbab0bc4785741d5949d356117392e91415785c24f320d3ef37` | `437` | `25,067` | `0` | `investigations/tree_of_life/t_tss/pos_lab_bridge.py` |
| `19a4023e2d263f6795c7aeb2e95dbfb011815168c907772ab55d9fa73c663c1f` | `495` | `33,603` | `0` | `investigations/tree_of_life/t_tss/run_p4_dev_calibration_and_discovery.py` |
| `49030a2392114e11fcad7dbad86d9fb4b9d67d293f656fb2aa18e7423c99de5d` | `154` | `9,188` | `0` | `investigations/tree_of_life/t_tss/run_p4_scoop_recheck.py` |
| `f19b08f3800339a0321ed85b8b9b16cafa6aaae31b62182770960076a12097bc` | `601` | `25,999` | `0` | `investigations/tree_of_life/t_tss/stage0_provenance_probe.py` |
| `c0a28be3fe0f037b692b5175f335cbdda64a1cce6e190794064586c1c4da4f12` | `645` | `42,959` | `0` | `investigations/tree_of_life/t_tss/stage_p2_calib_anchors.py` |
| `4b44c7b6ab282c7916552d7db2868fbbd7fc47c5b786ea6ccd8035ab6166f6e3` | `648` | `39,453` | `0` | `investigations/tree_of_life/t_tss/stage_p2_chlamy_and_yeast.py` |
| `e32b330617cb364471c0f2e849d6794408631678d91969a228ce4f5ead25ee82` | `646` | `50,101` | `0` | `investigations/tree_of_life/t_tss/stage_p2_mouse_and_human_dev.py` |
| `4b097726c794e00154aeccab4d7b90b5e24e1a6badff2e152ca898c3204561d4` | `650` | `45,082` | `0` | `investigations/tree_of_life/t_tss/stage_p3_mammals_s1a1.py` |
| `b551cb740d20137575d32f6963d745e370c4ec5f7c00c475c10f72e9e96fe487` | `638` | `45,416` | `0` | `investigations/tree_of_life/t_tss/stage_p3_wheat_s1a2.py` |
| `7fa7c7da646eb05e30daaa549e8803e1ef4aa4d9c3d8152fcd3293c48c5c25d3` | `586` | `25,097` | `0` | `investigations/tree_of_life/t_tss/starts_adapter.py` |
| `af6f103da38b584e20b4794c37f89088a1e00eda6b93481eb79c6146d8148b4f` | `337` | `15,714` | `0` | `investigations/tree_of_life/t_tss/stipulation_s1_plots.py` |
| `1906fb8ecb27ba1cd948108ea66cdf9c8dc4f125608d6d71dc5f3da970afd564` | `554` | `36,317` | `0` | `investigations/tree_of_life/t_tss/wheat_triad_aligner.py` |
| `f9157f3d50c65d1c29903d4e405e9d332145de94ba168a45beef0edee346a4f1` | `643` | `31,770` | `0` | `investigations/tree_of_life/t_tss/yeast_frame_h_aligner.py` |
| `a8cbf56833885c6897532e632fabd0f0d8c0797a9ec496b6466d377dfbf31978` | `645` | `45,586` | `0` | `tests/test_t_tss_p1_adversarial.py` (`12/12 -O` PASS) |
| `26130f94684e59fe2527d289ecf711c6e948fcd9afe1affe7e8a93daa73c205c` | `59,300` | `1,710,390` | — | `splits/T_TSS_STAGE1_SPLIT_LOCK.json` |
| `336dd792c77acddb1a3180d4503d2ec5d7934d6ca4b11dbbc9e0630e41b5cbb2` | `136` | `186,487` | — | `docs/pos_lab/stage0_campaign/SPECIES_INVENTORY.tsv` (`135` rows) |
| `9f452b148c3c0ed1dbabe2d27d83f7fcbddea2b864ea536745543fa379a8d4ae` | `52` | `91,666` | — | `docs/pos_lab/stage0_campaign/EVOLUTIONARY_PAIRS.tsv` (`51` pairs) |
| `3c528e0f2a0433ae0bcf7f4d0f443ae6ca1346a165da601c02e84bd72de52d43` | `267` | `8,079` | — | `results/t_tss_stage0_inventory_summary.json` |
| `ec09e613d7b2c7e86aa5e6e8e3b070f4fd25caf2954095619e11a15f892fdbb9` | `1,860` | `65,872` | — | `results/t_tss_stage0_provenance_probe.json` |
| `d4a5b5268b94d49bc7021e6428f5edc9a950edc3c2f90958e646e05c2aa4c634` | `494` | `16,822` | — | `results/t_tss/stage1a_ceiling_calib_anchors.json` |
| `ef38536b46ee8dc19dc6424557ec8873a18533a3579bf034d9267ef43bdd2f6f` | `737` | `24,329` | — | `results/t_tss/stage1a_ceiling_chlamy_and_yeast.json` |
| `14afefdc2924ac210a351dd8efce8f06412e559c6cf66c29ab6bd5c942dd256d` | `674` | `19,202` | — | `results/t_tss/stage1a_ceiling_mouse_and_human_dev.json` |
| `d4db6993fb358231dbf0ed7ecfaff98cf69430d58b0cce6f565082cf0e319bdf` | `865` | `27,167` | — | `results/t_tss/stage1a_ceiling_mammals_s1a1.json` |
| `c360da4d7ca1b3a7e3ed46f47381d83e11230796f250970ef85d5f820574857e` | `815` | `22,362` | — | `results/t_tss/stage1a_ceiling_wheat_s1a2.json` |
| `32f68d7474ad29350a1485aaf336237913f94648ac60b54b92d2f503eb2fbf4b` | `3,843` | `139,323` | — | `results/t_tss/p4_dev_calibration_and_discovery.json` (`R = 500` frozen `M2 v0.4`) |
| `d2b1dbbe4398ced3676b109ea236720af90b2d9565f0ea58bb06647e1698cfa9` | `6,308` | `227,921` | — | `results/t_tss/p4_sandbox_p2_smoke.json` (`R = 30` `M1` vs `M2` smoke) |
| `9091c8209bac5da64043047a63f8e343c64ae7f36cb95659216b49b1e8795dec` | `1,113` | `42,457` | — | `results/t_tss/p4_scoop_recheck.json` (`2025–2026` scoop recheck) |

*(All `13` Stipulation-S1 PNG SHA256s are listed in the header; all `27` Stage-0 campaign docs/reports/TSVs under `docs/pos_lab/stage0_campaign/` are committed alongside.)*

**Untouched Frozen Assets (`git diff HEAD` = empty):** `pos_lab/*.py` (`8` files, combined SHA256 `83279c277258d5154b55a6c748817c39bda21add71f1f6b96a62bb3e27e260c0`, `0` asserts), `splits/CORDUROY_DEV_LOCK.json` (`d2a6564f...`), `investigations/tree_of_life/TOL_STAGE0_LOCK.json` (`e31a54e2...`), `results/tol_exp_a_order4_real_dev.json` (`11c16580...`), `investigations/tree_of_life/choice_lab/__init__.py` (`c8551b41...`), `weft_phase/__init__.py` (`fd81e94f...`), and `rust/`.

---

## 5. Copy-Paste Audit Prompt for Claude Opus 5.6 / Fable (Pass 48)

```text
Please perform a read-only external audit (Pass 48, AUDIT 1 DEV Freeze) of EXP T-TSS Stage 0 + Stage 1 (P0-P4) via docs/audit/HANDOFF_AUDIT_48_EXP_T_TSS_DEV.md, LAB_NOTEBOOK.md (Entries 46-48), splits/T_TSS_STAGE1_SPLIT_LOCK.json (26130f94...), results/t_tss/stage1a_ceiling_*.json, and results/t_tss/p4_dev_calibration_and_discovery.json (32f68d74...).
Verify zero VAL_DEV/VAULT_FINAL/Conringia leaks across investigations/tree_of_life/t_tss/*.py and staged .npz archives, zero frozen-asset drift (pos_lab/ 83279c27..., rust/, weft_phase/, choice_lab/, CORDUROY_DEV_LOCK.json, TOL_STAGE0_LOCK.json, tol_exp_a_order4_real_dev.json), <=650 LOC / 0 AST asserts across all 24 .py files, and 12/12 PASS under OMP_NUM_THREADS=1 python3 -O -m unittest tests/test_t_tss_p1_adversarial.py.
Audit blinded Stage-1A ceiling routing (TIER_1A spom_sharp, 51.5% atha naked-DNA cut bias -> TIER_3, 7/7 TIER_4 hard-refusals incl. Wheat DNS-seq and Mammal microc_mono) and frozen Model M2 v0.4 (R=500) DEV verdicts: Obj 1 universal pi register intact in utr5>160bp and negative on atha 120-170bp naked gDNA, vs honest sub-floor/null Obj 2 & Obj 4 (0/3 TIER_2 & 0/7 TIER_3 Holm rejections, 11/11 Placebo-1 == 0.0, broken-oracle (b) fails, PAIR_YEA_02_PE true_evo_SD 15.96 bp vs 4B forecast SD 0.47 bp).
Visually inspect the 13 Stipulation-S1 phasing overlays in results/t_tss/stipulation_s1_m2_*.png (confirming Panel-C chi2 10.30 bp peaks on spom/scer and zero clipped labels) and verify Steer 236 (spom/atha labeled exposed calibration data) & Steer 243 Option (b) (>=15 bp systematic uncertainty) compliance.
Record your verdict and any [BLOCKING] or [WORDING] steers in docs/audit/AUDIT_LOG.md, and advise explicitly whether EXP T-TSS Stage 1 DEV closes cleanly on this mechanistic 4A-vs-4B boundary without unsealing VAL_DEV/VAULT_FINAL.
```
