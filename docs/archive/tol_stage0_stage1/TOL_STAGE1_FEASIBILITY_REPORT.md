# Tree-of-Life Stage-1 Blinded Feasibility & Shared Calibration Report

**Governed by:** [`docs/tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md`](tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md) §1, §2A, §2C, §5  
**Lock:** [`investigations/tree_of_life/TOL_STAGE0_LOCK.json`](../investigations/tree_of_life/TOL_STAGE0_LOCK.json) (`val_dev_sealed: true`, `vault_final_sealed: true`)  
**Frozen Corduroy binary:** `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`)  
**Internal clean-context audit:** `4f5a4b2c` (fixed `L74T`/`L75T` tissue label, exact `100-kb` block `n_eff`, `B73 MuKiller` & GEO mismatch flags, true Bayes-optimal `E[max p_j] - 1/M`, C1 `mean_gc` / `rel < len` / plot layout). All modified scripts re-run cleanly under `python -O`.

---

## 1. Unified Stage-1 Feasibility & Calibration Summary (`Ledger §1`)

| Track | Source & Version | Split / Scope | Replication Unit | Key Attrition & Final `N` | Residual Info / Key Calibration Result | Limiting Factor & Caveats | Verdict |
|---|---|---|---|---|---|---|---|
| **Exp A · Maize `Mu`** (`DEV` only, **ZERO real flanking-phase outcomes**) | `GSE279993` (`56` GSMs, `20` plants) + W22 v2 `GCA_001644905.2` (`633.87 MB`) | Single-axis W22 chroms: **`DEV` = `chr1,4,7,10`** (`VAL_DEV` = `2,5,8`, `VAULT` = `3,6,9` sealed) | `1` plant / `1` tissue concordant event; `100-kb` genomic blocks (`7,022` occupied, **`n_eff = 3,365.9`**) | `936,585` raw `DEV` → `936,531` canon `9-bp` (`2` sci-coord excl.) → `890,236` active non-`MI` → **`83,614` strict `1p/1t` both-border** (`77,510` excl. `E61`/`E74` `MuKiller`) in **`42,967` active `500-bp` tiles** | Palindrome check `shift_+0`: **`RMSE = 0.00257`, `ic_diff = 0.0001`** (`0` flanks read). `I_resid` full-`DEV` = **`[83,378, 83,442]`** (**`99.72%`** retained after `37` nuisances); top `1%` tiles = `5.65%`. Blinded worst-dir power at `α=0.025, φ=1.5`: **`100%` at `β=0.05`**, **`98.55%` at `β=0.02`** | Exact `100-kb` block `n_eff = 3,366 < 5,000` track floor; `E61`/`E74` `MuKiller` & `L75T`/`P99` GEO title mismatches; cross-sample border check; `φ=1.5` illustrative | **STRONG GO → Stage 2 Pre-Reg & Calibration** *(resolve `n_eff` block-vs-event unit & `MuKiller`/mismatch sensitivity before unblinding)* |
| **Exp B · *Paramecium* IES + `ISWI1`/`ICOP`** | `Zenodo 4836464`, `PRJEB21344`, `PRJEB64685` | Deferred | — | — | Deferred to AWS EC2 Spot run per O.J.R. (`2026-12-27`) | Edmond `403`; raw FASTQs `122.1 GB` + `146.0 GB` > `15 GB` local scratch | **DEFERRED (AWS EC2)** |
| **Cal C1 · Yeast Nuclear tRNAs** (exposed ref only) | *S. cerevisiae* R64 + Chereji 2018 H3 Q85C (`GSE97290`, 3 reps) | Calibration only (`chrI–chrXVI`, MT excl.) | Isolated nuclear tRNA (`n = 41` strict; `98` non-tandem/non-repeat) | `275` nuclear (`60` intron, `215` intronless) → `263` tandem `>500 bp` → `98` repeat/Ty `>500 bp` → **`41` strict** (`>500 bp` Pol II TSS) | **Physical H3 Q85C:** textbook NFR (`0.144×` in `0–80 bp`), sharp `-1` dyad peak **`3.40×` at `-147 bp`**, `+1` at `+69 bp` (`2.03×`). **Sequence `S1(f)`:** unmasked `TSS 0` has massive broadband leak (`pwr=0.283`, `R_bar=0.46`, `R_nb=0.744`); removing body (`-140 bp` pure flank) drops power **`20×`** (`0.014`, `R_nb=0.656`, `p=0.74`). Profile `r(WW–SS, H3 Q85C)` = `+0.19` (`-140`) / `+0.22` (`-180`), locus `r(S1_amp, dyad_cmf) = -0.02` (`p=0.90`) | Tiny `n = 41` strict isolated yeast tRNAs; zero-fill at `0 (mask)` induces step-edge artifact (`R_nb = 0.971`); asymptotic Rayleigh `p` at `n=41` | **CALIBRATION INFORMATIVE** *(confirms gene-body leakage massively inflates unmasked scores; pure-flank yeast tRNA sequence rotational signal is weak at `n=41`)* |
| **Cal C2 · Introners Schema** (`ZERO` phase) | `lgozasht/Introner-elements` `all_introners_2024.tar.gz` (`4.81 MB`) | Schema / empty-allele audit only | `1,093` introner families (`201` species) | `1,094` files (`1,093` `.fa` + `metadata.tsv`), **`69,802` seqs** (`69,796` mixed-case exon-UPPER/intron-lower); **`0` explicit empty-allele files** | Headers encode `:20-intron-20:` → **only `20 bp` flanking exon per side** (`40 bp` spliced total); only **`43.5%` (`30,364 / 69,796`)** canonical `gt..ag` (`gc..ag`: `9,408`; `ga..ag`: `6,077`) | Archive lacks both `147 bp` flanks and validated pre-insertion empty alleles | **REQUIRES EXTERNAL GENOME STAGING** *(cannot run `A1`/`Q1–Q4` directly from the GitHub archive alone)* |

---

## 2. Experiment A Details (`results/tol_stage1_exp_a_maize_mu_feasibility.json`)

- **Runtime & memory:** `31.01s`, peak RSS **`2.6376 GB` decimal** (`<< 12 GB` ceiling).
- **W22 v2 `DEV` chromosome stats:** `chr1` (`310.9 Mb`, `66.79%` softmask, `1.85%` `N`), `chr4` (`254.3 Mb`, `66.93%`, `1.81%`), `chr7` (`181.4 Mb`, `66.88%`, `1.89%`), `chr10` (`149.5 Mb`, `66.55%`, `1.82%`). Total `DEV` = `896.1 Mb`; `1,316,184` sealed rows (`chr2,5,8` & `chr3,6,9`) skipped by first-line guard; `1,081` unplaced scaffold rows skipped.
- **Lineage & border breakdown (`890,236` active non-`MI` canonical `9-bp` rows; `120` overlap `MuInactive`):**
  - `1_plant_1_tissue_strict_denovo`: **`672,422`**
  - `1_plant_multi_tissue_shared`: `3,447`
  - `multi_plant_2`: `110,932` | `multi_plant_3plus`: `103,435`
  - Borders: **`245,533` concordant both borders**, `321,687` left-only, `323,016` right-only.
  - Strict primary (`1p/1t` + concordant both borders): **`83,614`** (`chr1: 33,742`, `chr4: 21,428`, `chr7: 15,551`, `chr10: 12,893`); **`77,510`** excluding `B73 MuKiller` samples `E61` (`3,933`) and `E74` (`2,171`).
- **Coordinate parity (`0` flanking bases read):**
  - `shift_-1`: `RMSE = 0.06027`, `outer_ic_diff = 0.0122`
  - **`shift_+0` (`[coord2 - 1, coord1)`): `RMSE = 0.00257`, `outer_ic_diff = 0.0001`**
  - `shift_+1`: `RMSE = 0.05990`, `outer_ic_diff = 0.0117`
- **Sensitivity grid (`I_resid` retained, exact `100-kb` block `n_eff`, blinded `α=0.025, φ=1.5` power & Bayes-optimal top-1 accuracy gain per `1,000` events):**

| Setting | Active tiles | `I_resid` full-`DEV` eigenvalues | Retained | Top `1%` share | Exact `100-kb` blocks (`n_eff`) | Power `β=0.02` | Power `β=0.05` | Extra top-1 / `1,000` (`β=0.05 / 0.10 / 0.20`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`tile500_mask6`** | `42,967` | `[83,378, 83,442]` | `99.72%` | `5.65%` | `7,022` (`3,365.9`) | `0.9855` | `1.000` | `0.33 / 0.70 / 1.61` |
| `tile500_mask8` | `42,967` | `[83,442, 83,614]` | `99.82%` | `5.10%` | `7,022` (`3,365.9`) | `0.9880` | `1.000` | `0.33 / 0.70 / 1.61` |
| `tile500_mask10` | `42,967` | `[83,399, 83,609]` | `99.76%` | `5.05%` | `7,022` (`3,365.9`) | `0.9880` | `1.000` | `0.33 / 0.70 / 1.61` |
| `tile250_mask6` | `53,251` | `[83,348, 83,407]` | `99.68%` | `7.02%` | `7,022` (`3,365.9`) | `0.9820` | `1.000` | `0.60 / 1.28 / 2.91` |
| `tile1000_mask6` | `33,946` | `[83,356, 83,456]` | `99.70%` | `4.77%` | `7,022` (`3,365.9`) | `0.9830` | `1.000` | `0.18 / 0.38 / 0.88` |

- **Clean host-window rates (`tile500_mask6` sampled events):** `99.87%` clean `147 bp` (no `N`), `94.43%` clean `147 bp` (`<=20%` softmasked), `98.90%` clean `501 bp` (no `N`).
- **Spatial ACF (`chr1`):** event count decays from `~0.10` (`40 bp`) → `~0.05` (`500 bp`) → `~0.005` (`5,000 bp`); sequence-only flanking `Re(x)` ACF is `+0.48` at `40 bp` (expected from overlapping `147-bp` DPSS `10.3-bp` bandpass kernels, *not* chromatin clustering) and near zero by `100 bp` (`-0.04`).

---

## 3. Methodological Disclosures (`4f5a4b2c` Audit)
1. **Exp A `100-kb` block `n_eff` vs. `5,000` floor:** Exact `n_eff` in `100-kb` blocks on `DEV` is **`3,365.9`** (`7,022` occupied blocks) — below `5,000` if independence is defined at `100-kb` resolution, though event-count ACF drops near zero by `2–5 kb` and active `500-bp` tiles number `42,967`. Confirm the registered independence unit (`10-kb`/`50-kb` vs `100-kb` block vs plant cluster) explicitly before Stage 2.
2. **Exp A `B73 MuKiller` & GEO title mismatches:** Exclude or stratify `E61` (`3,933`) and `E74` (`2,171`) `B73 MuKiller` samples plus `L75T` (`4,601`, GEO title `ND58-76`) and `P99` (`2,024`, GEO title `ND58-85`) as mandatory sensitivity arms in Stage 2.
3. **Exp A cross-sample border concordance & illustrative overdispersion:** Current `l_pos`/`r_pos` test whether *any* active column holds each border; Stage 2 should enforce **same-plant/same-tissue** border concordance and estimate overdispersion empirically from real-genome block resampling (replacing illustrative `φ = 1.0, 1.5`).
4. **Exp A W22 accessibility / annotation:** Add W22 gene/promoter covariates (`genomic.gbff.gz` or `Zm00004b` GFF3) and verify whether matched W22 tissue ATAC-seq exists before claiming effect survives inside accessible peaks (`Ledger §2 A.3`).
5. **Cal C1 zero-fill caveat:** Zero-filling `[0, len)` in `trna_strict_tss0_body_masked` introduces a step-edge discontinuity (explaining `R_nb = 0.971 > 0.744`); use true masked GLS if C1 is ever promoted beyond calibration.

---

## 4. Stipulation-S1 Plots (Inspection Requested — `AGENTS.md` §2 Rule 11)
- **Exp A blinded feasibility:** [`results/fig_tol_stage1_exp_a_feasibility.png`](../results/fig_tol_stage1_exp_a_feasibility.png) (attrition, internal `9-bp` palindrome check, `chr1` ACF, blinded power curve — **zero real phase outcomes**).
- **Cal C1 yeast tRNA transfer:** [`results/fig_tol_c1_yeast_trna_calibration.png`](../results/fig_tol_c1_yeast_trna_calibration.png) (Chereji H3 Q85C dyad profile, `S1(f)` body-leak collapse, offset/control profile correlation).
