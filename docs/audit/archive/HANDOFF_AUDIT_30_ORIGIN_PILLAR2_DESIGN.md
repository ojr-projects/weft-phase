# External Audit Handoff — `AUDIT 1a-P2`: Rotational Origin Pillar 2 Blinded Design Freeze & Pillar 1 Blind `Δβ_M` Power

- **Frozen Code / Results / Figures Commit:** **`c5cca62720b3ee611f539c677e1550ad8c43a12c`** (`c5cca62`, pushed to `origin/main`)
- **Governance Mode:** `CONFIRMATORY — AWAITING AUDIT 1a-P2` (`splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY`, `val_dev_sealed = true`, `vault_final_sealed = true`)
- **Prior External Audit:** Pass 29 `AUDIT 1a` (`ff3a7a2`, Claude Opus 5.6) kept `stage1_histone_face_gate_passed = false` (`Steers 109–110`), closed `Steer 104` (*B. oleracea* accepted), held Stage 2 outcomes in both pillars (`Steers 111–113`), and cleared blinded preparation.
- **Outcome Blindness Verified:** **Zero `esal` or `scer` DNA bases were compared to any ancestor/relative and zero `esal` or `scer` substitutions were computed.** `Conringia planisiliqua` / `Iljinskaea planisiliqua` accessions, `VAL_DEV`, `VAULT_FINAL`, `1000g_30x_chr18*`, and `1000g_30x_chr20*` are hard-blocked (`origin_guard.py`).
- **Protected Paths & Binary Lock:** `git diff --stat a56c945 -- weft_phase/ rust/ splits/ manuscript/` is **empty** (`rc=0`). Frozen `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` SHA256 = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (exact match). `python -O -m unittest tests/test_origin_safeguards.py tests/test_origin_identities.py tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` → **`15/15 OK`**. Zero `assert`s in `origin_guard.py` or `tests/test_origin_*.py`. Peak decimal RSS across all runs: **`1.9951 GB`** (`<< 12.0 GB` ceiling).

---

## 1. Pillar 2 Blinded Design Freeze (`Steer 113 i–vi` — Rulings Requested Before `esal` Outcomes)

All outputs written programmatically by [`stage2_prep_pillar2_design.py`](../../investigations/rotational_origin/stage2_prep_pillar2_design.py) (`543.86s`, `1.9951 GB` decimal RSS) to [`results/origin_stage2_prep_pillar2_design.json`](../../results/origin_stage2_prep_pillar2_design.json). **Two major blinded findings require external ruling before reading any `esal` substitution:**

| Steer 113 item | Status & verified blinded metrics | Honest caveat / ruling needed |
|---|---|---|
| **(vi) Species-specific `p_nc` & Bewick sensitivity** | `CHH`-trimmed (`tot>=20, mc/tot<=0.05`, clamped `[0.002, 0.030]`): **`atha 0.006508`** (`11,148 gbM / 13,061 UM / 2,529 teM`, `28,612` `1-kb` `teM` tiles), **`alyr 0.004485`** (`15,379 / 6,973 / 5,512`), **`bole 0.008020`** (`16,155 / 11,497 / 11,011`), **`esal 0.006939`** (`354 gbM / 20,986 UM / 4,839 teM`). `col7==0` & unmethylated-gene `p_nc` plus `min_te ∈ {0.01, 0.02, 0.05}` (frozen `0.02`) and `col7` site fractions reported in JSON. | Ready to freeze `min_te = 0.02`. |
| **(i) Orthology, WGT & synteny** | PAF-only `minimap2` RBH (zero sequence mismatches read!): `a–al` `21,810` (`syn 21,488`), `a–es` `18,283` (`syn 17,620`), `a–bo` WGT (up to 3 copies, unanimous status primary) `20,490` (`strict 1:1 = 9,440`). **`4`-species WGT+syn = `16,272`** (`7,813` 1-copy, `5,686` 2-copy, `2,773` 3-copy; **`strict 1:1 = 7,611`**). `147 bp` gap-free callable mask enforced on `atha` windows. | Note: `syn_a_bo_1` (`14,900`) is reported separately and **not** intersected into `16,272`; `_rbh_wgt_up_to_3` omits `mapq >= 10` intentionally because WGT triplicates lower forward `mapq`. |
| **(ii) 3-species ancestral `gbM`** | Unanimous `atha == alyr == bole` (`min_te = 0.02`, WGT+syn): **`3,992 anc_gbM / 1,295 anc_UM / 10,985 uncertain`** (`strict 1:1`: `2,565 / 683 / 4,363`). `esal` loss exposure only: **`3,510 / 3,992` (`87.9%`) `anc_gbM` are `UM` in `esal`; only `17` (`0.43%`) remain `gbM`**. | Disagreements kept strictly `uncertain`. Single-loss disclaimer: *E. salsugineum* is **one** evolutionary loss (*Conringia* stays sealed). |
| **(iii) Covariate matching & common support** | Complete cases: `2,140 anc_gbM`, `761 anc_UM` (`1,852 gbM` and `534 UM` missing `atha_FPKM`; `33,602` rows loaded; `alyr` FPKM uses JGI v1.07 IDs without RefSeq crosswalk). Massive pre-match imbalance on **`log10(gene_len)` (`|SMD| = +2.2246`, `p05–p95` support `0.287/0.218`)**, post-treatment **`gene_cpg_oe` (`|SMD| = -1.6093`, support `0.911/0.285`)**, and **`cds_gc3` (`|SMD| = -1.2200`)**. Strict **6-cov `1:1` caliper matching** (`iii_5cov_...` key holds 6 cols; `log10_dist_pseudo` unused) **collapses**: `0.25 SD = 2` pairs, `0.35 SD = 13`, **`0.50 SD = 48` pairs (`max |SMD| = 0.5493`, failing `< 0.10`)**; callable CpGs `CDS (1,834 / 1,818)`, `true_intron (409 / 173)`. **5-cov sensitivity (excluding post-treatment `gene_cpg_oe`):** `0.25 SD = 23` pairs (`max |SMD| = 0.0674 < 0.10`), `0.50 SD = 157` (`max |SMD| = 0.5098`). | **RULING NEEDED (a):** `1:1` strict caliper matching destroys 98% of orthologues and leaves `max |SMD| = 0.55`. Should Stage 2 use (i) **full-sample regression/IPW within-gene DiD** (`2,140 gbM / 761 UM`, adjusting for length/`GC3`/`FPKM`/`GC`/`dist_teM` without post-treatment `CpG O/E`), (ii) recover missing `atha_FPKM` (e.g., `FPKM = 0` check), or (iii) keep `48`-pair matching as underpowered stop? |
| **(iv) Independent outward phase direction** | Retained-lineage standing `mCG >= 0.50` minus `mCG == 0` `delta_ReA` is **negative in 6/6 species × masks**, non-significant at `±5 bp` (`atha -0.000231, p=0.784`; `alyr -0.000489, p=0.454`; `bole -0.000476, p=0.426`) and stronger at `±10 bp` (`atha -0.001363, p=0.121`; `alyr -0.001107, p=0.105`; **`bole -0.001767, p=0.0050`**), while `mean_ReA_meth > 0` (`+0.00072..+0.00129`). Verified-offset *Chodavarapu 2010* `GSM543295` **`chr4 [0–1 Mb]` only** (count-weighted, `N`-masked, `164,119+` / `162,233−` reads; remainder retired after discovering TAIR7/8 `+5 bp` drift by `5 Mb`) gives the **opposite sign: `Re = +0.002308, φ = +15.2°`**. Native TAIR10 `GSE141705` (10-bp binned, occupancy only) confirms core enrichment (`72.7%` vs `64.5%`). | **RULING NEEDED (b):** Standing `mCG` caps (`2,500/3,500` per chrom) filled sequentially from **5' starts**, and `−` strand `GSM543295` cut-edge is shifted ~1–2 bp (`h_minus φ=+44.6°`). Because `±5 bp` standing `mCG` is null (`p=0.43–0.78`) and opposes `Chodavarapu chr4`, please rule on freezing **two-sided outward phase sign** (or arm-uniform sampling of standing `mCG` first) before `esal`. |
| **(v) Blinded 3-way power (`α = 0.025` two-sided)** | Analytical overdispersed Fisher-info SE (`phi = 1.25`) + Wald MC draws with **cell-specific CpG counts**: **6-cov `48` pairs:** `CDS SE = 0.2514, MDE_80% = 0.7751 (2.17×)`; **`true_intron SE = 0.7145, MDE_80% = 2.2028 (9.05×)`** (`8.52` vs `3.60` CpG/gene). **5-cov no-`CpG O/E` `23` pairs:** `CDS MDE_80% = 1.0307 (2.80×)`; `true_intron MDE_80% = 3.3457 (28.38×)`. **Full complete-case unmatched regression ceiling (`2,140 / 761`):** **`CDS SE = 0.0527, MDE_80% = 0.1625 (1.18×)`**; `true_intron SE = 0.1934, MDE_80% = 0.5961 (1.82×)`. | Matches Ruling (a): `48` pairs is sharply underpowered; full-sample regression-adjusted design clears realistic `0.16–0.20` CDS MDE (still ignoring residual length/`GC3` correlation). |

---

## 2. Pillar 1 Blind `Δβ_M` Power & Realised-`N` Feasibility (`Steers 110–112(iv)`)

Written by [`stage2_prep_pillar1_blind_power.py`](../../investigations/rotational_origin/stage2_prep_pillar1_blind_power.py) (`97.45s`, `0.5082 GB` decimal RSS) → [`results/origin_stage2_prep_pillar1_blind_power.json`](../../results/origin_stage2_prep_pillar1_blind_power.json). *(Broader Pillar 1 concept / `±10 bp` mask redesign remains deferred per O.J.R.)*

- **Sets & `±5 bp` mask (`Steers 110, 112(v)`):** `2,156` disrupted anc-4D sets (`1,093` genes, `median 5` sites/set) vs `2,400` sampled undisrupted (`spar == anc`; `6,589` raw eligible). Masked-harmonic sign agreement at focal site `i`: **`1,800 / 2,156 = 0.8349`**. `corr(M_±5, M_single_base) = 0.8025`. Neutral 3-mer log-rate offset from `spar != anc`: global rate `0.01835`.
- **Equal-Maintenance Oracle (`Steer 111`, `100` reps, `N = 500/500`, `β_M = +0.40` both, `Δβ_M = 0`):** `β_M` alone fires **`1.000`** (`median z = 6.23`), **`Δβ_M` FPR = `0.040`** (`mean -0.0039, SD 0.0909`, `oracle_passed = true`).
- **Blind realised-`N` projection (`Steer 112(iv)`):** `p_4d_site_spar_diff = 0.1494`, `P(>=1 change/set) = 0.5547` → projected `N_disr = 299 / 478 / 658` for stem fractions `0.25 / 0.40 / 0.55` (all `>= 200` stopping rule).
- **Gene-clustered `Δβ_M` power (`α = 0.025` two-sided, `40` reps):** `N=200, Δβ_M=0.40 → 0.800`; `N=500, Δβ_M=0.30 → 0.900`, `0.40 → 1.000`; `N=1000, Δβ_M=0.20 → 0.850`. Null `Δβ_M=0` FPR `0.000–0.050`. Median cluster SE inflation at `N=500`: `0.9884`.
- **Full 63-period `M_ij(f)` scan with frequency-matched 8-col nuisance fits (`Steer 112(ii)`, `800` sets, `Δβ_M = 0.50`):** Peaks cleanly at **`10.3415 bp` (`z² = 61.285`; `10.2913 bp = 61.257`)** vs sideband max **`14.682` at `9.0 bp`** (high-period sideband max `3.075` at `11.64 bp`), **`R_nb_63 = 4.174`**.

---

## 3. `Steers 114–115` Cleanup & Internal Integrity Audit Summary

- **`Steer 114` (`stage1_oracles.py`, `13.21s`, `1.0539 GB`):** Renamed to discrimination checks; 50-replicate empirical rejection rates (`α = 0.05`): O1 broken **`0.86`** vs intact **`0.02`** (`120k` pool), O2 **`1.00`** vs **`0.04`**, O3 **`1.00`** vs **`0.04`**. *(Note: JSON `rep_rates["note"]` says "50-draw check is in single-draw record" — imprecise; O4 record is single-draw plus Pass 29's external 300-draw null.)*
- **`Steer 115(i, vi)`:** [`stage0_annotate_steer115.py`](../../investigations/rotational_origin/stage0_annotate_steer115.py) programmatically updated `origin_stage0_opportunity_audit.json` (`126/341 → 0/86`, plus `_superseded_note_steer115i` inside both superseded blocks; `stage0_opportunity_audit.py` source updated identically). [`stage0_replot_fig.py`](../../investigations/rotational_origin/stage0_replot_fig.py) moved Panel c legend to `upper right` (visually verified zero overlap). Staging manifest updated to **53 files, `3.895 GiB` (`4.182 GB` decimal)** including `GSM543295` (`TAIR8_chr4_0_1Mb_aux_only`) + `GSE141705`.
- **Fresh Clean-Context Internal Auditor (`eaf016ca-f6a6-4967-9102-559edda5e317`):** Passed all hard gates and caught & fixed **3 genuine bugs** prior to freeze (`stage2_prep_pillar1_blind_power.py` broken fixed-`f0` 63-period scan `0.637 → 4.174`; `stage2_prep_pillar2_design.py` AM-HM CpG pooling underestimating `true_intron` SE by `13.5–15.2%` + unweighted/unmasked `Chodavarapu chr4 [0–1 Mb]`; `stage2_prep_plot_design_freeze.py` hardcoded `"5-covariate" → "6-covariate"`). All 3 scripts were re-run cleanly for `c5cca62`.

---

## 4. Stipulation-S1 Inspection & Claims-to-Artifacts Ledger

**O.J.R. & Auditor visual inspection requested (`AGENTS.md` §2 Rule 11):**
- [`results/fig_origin_stage0_opportunities.png`](../../results/fig_origin_stage0_opportunities.png) — updated Panel c legend (`upper right`, zero bar overlap).
- [`results/fig_origin_stage2_prep_pillar2_design.png`](../../results/fig_origin_stage2_prep_pillar2_design.png) — 4-panel blinded design freeze (`anc_gbM` sensitivity, 6-covariate Love plot, outward phase discordance, Pillar 2 vs Pillar 1 power).

| SHA256 (verified programmatically against disk) | Path |
|---|---|
| `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` | `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` |
| `3c1fc1b1e49ea7c052ef1d4f0dfc31ddcdec203d86154c829c4923dd3d839d94` | `investigations/rotational_origin/stage0_opportunity_audit.py` |
| `7617e3549d42c95e6fc7c11934715140fa743625320bd0a7a92379773f785a64` | `investigations/rotational_origin/stage0_replot_fig.py` |
| `f9c344c550c91725e708e1efae0ae5bf547c8201df288c40dbe97303ba1abf19` | `investigations/rotational_origin/stage0_stage_dev_refs.py` |
| `e7f5185a40005f52bf8b4fcb713dc821cff9b6e43c218122ff35c87fecc9cb4d` | `investigations/rotational_origin/stage0_annotate_steer115.py` |
| `31d82f77ca73d41c123c0181e3e6554411bbc0b35c1b4d7d34d62ac97a6f98b0` | `investigations/rotational_origin/stage1_oracles.py` |
| `c54c0b9f642aff869cda02cf83ddf126aca6ac02012431b98d64a0d7220fda08` | `investigations/rotational_origin/stage2_prep_pillar1_blind_power.py` |
| `1d725b90beb3eb0ea03795ceb04603d05e889149c83a722a1901c598caaca8ca` | `investigations/rotational_origin/stage2_prep_pillar2_design.py` |
| `29caf0abda4e3a9ef7a502079f10b6769036674ad32d63b7dda6e0c1811e4d5a` | `investigations/rotational_origin/stage2_prep_plot_design_freeze.py` |
| `9e1c85e700d5724f2a570cb20b44e341de6821ff8680ded472c43febbcd210b6` | `results/origin_stage0_opportunity_audit.json` |
| `ef82f43f6b856f2981fb379fd0abe3e113a99698548f3e78a49b6ff2cbc8e42d` | `results/origin_stage0_staging_manifest.json` |
| `46d2040579fd54aec33eaee42e34dbf7d7d8b0e417eca8de3282c9a58fbead41` | `results/origin_stage1_oracles.json` |
| `493084e375568ef23e1ad3ba8d42d18ec3224a596d44461dc3e969776c03d1e2` | `results/origin_stage2_prep_pillar1_blind_power.json` |
| `343a36fa49559d66ae0060b1b9c2db05ec6ad91f957841b0177481756488c4ce` | `results/origin_stage2_prep_pillar2_design.json` |
| `26fb7497704a4407b5e82157031371b34f21cc5f74f83897a2598df69c7a8f51` | `results/fig_origin_stage0_opportunities.png` |
| `8685bd0aef75463e0ee9f8089cad53a42bf1202ec8f07503e9ca151aed37902b` | `results/fig_origin_stage2_prep_pillar2_design.png` |

---

## 5. Copy-Paste Prompt for External `AUDIT 1a-P2`

```
Please perform external AUDIT 1a-P2 (blinded design freeze) on weft-phase commit c5cca62720b3ee611f539c677e1550ad8c43a12c
using docs/audit/HANDOFF_AUDIT_30_ORIGIN_PILLAR2_DESIGN.md (zero esal or scer outcomes computed; VAL_DEV/VAULT_FINAL/Conringia sealed).
Check Steer 113(i-vi), Steers 110-112(iv) blind Δβ_M power, Steers 114-115 cleanup, and both Stipulation-S1 plots.
Rule specifically on Pillar 2's two blinded findings before esal access: (a) 6-col 1:1 matching collapse (48 pairs, max|SMD|=0.5493, MDE 0.78/2.20)
vs full-sample regression-adjusted within-gene DiD (2,140/761, ceiling MDE 0.16/0.60), and (b) negative retained-lineage mCG delta_ReA vs positive Chodavarapu chr4 [0-1 Mb].
```
