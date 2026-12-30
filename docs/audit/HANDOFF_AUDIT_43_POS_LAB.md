# External Audit Handoff — `AUDIT 43` (Pass 44): Clade-Agnostic `pos_lab` (`A1–A3`) Upgrade Leg & 3-Clade Real Physical Dyad Calibration

> **STATUS: `CONFIRMATORY — AWAITING AUDIT (CLAUDE OPUS 5.6 PASS 44)`**
> **Frozen Candidate Commit:** **`a987337de4a5e2a19da447147f1c8a20d6635fc5`** (`a987337`: **`14` new files, `10,944` insertions, `0` modifications** to any existing or frozen file; preceded by non-breaking repo tidy **`2ebc100d806a0c37fa7e16883b061eed45d44577`** [`2ebc100`] organizing top-level `pilot/`, `results/`, and `docs/` subdirectories with zero broken locked paths or tests).
> **Held-Out Vault Seal:** Strictly **`DEV` ONLY** — `splits/CORDUROY_DEV_LOCK.json` (`d2a6564f...`, `mode = DEV_ONLY`, `val_dev_sealed = true`, `vault_final_sealed = true`) verified programmatically; `VAL_DEV`/`VAULT_FINAL` exclusion guard executes as the **very first statement** in every FASTA and dyad parser loop (`_load_fasta_guarded`, `_load_spombe_dyads`, `_load_yeast_gse36063_dev`, `_load_yeast_h3q85c_dev`, `_load_human_dev_tsv`); `0` held-out chromosomes read.
> **O.J.R. & Claude Opus 5.6 Stipulation-S1 Visual Inspection Request (Standing Rule 11):** Please visually inspect **`results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png`** (`SHA256: b06f25c8b5d699a9e5cbac3db78c15dd3e196427870ed0d982a0418a83cb2ce2`, `855,500 B`) to confirm multi-clade rotational array alignment (`152.8` vs `177.3` vs `192.7 bp`), sign-free `ΔGC` polarity, planted shift recovery, real-null Disk TOST certification, and broken-oracle separation.

---

## 1. Scope, Hygiene & Internal Review Fixes (`#386–#391`)

`investigations/tree_of_life/pos_lab/` implements the clade-agnostic **A1–A3** positioning toolkit for downstream Tree-of-Life tracks (including `Exp T-TSS` and Tier-1 organisms) while leaving frozen `rust/`, `weft_phase/`, `choice_lab/`, `splits/`, and Experiment A assets byte-identical:
- **A1 (DSP, Incoherent Power & Variable-NRL Array):** `masking_gls.py` ($O(15H)$ prefix-sum multi-hole quadratic-detrended GLS), `incoh_power.py` (kernel-matched 6/8-sideband `KM-Whittle` incoherent power + 2/3/6/9 bp coding/repeat sentinels + `ORACLE_BROKEN_LEGACY`), `array_fit.py` (clade-adaptive `Q1`, `±500 bp` template-free Kornberg–Stryer `Q2`/`Q3` `NRL ∈ [145, 220] bp` with sign-free `β_GC`, dual-barrier `fit_tss_dual_barrier`, `Q4` SHL deconvolution, `oracle_broken_mouse_legacy`).
- **A2 (Event-Blind Self-Calibration):** `self_calibrate.py` (split-flank complex CCA `gap_bp >= 12`, exact RC conjugacy gauge fix `rc_max_err = 0.0`, Marchenko–Pastur/BBP Empirical-Bayes shrinkage toward canonical `WW-SS`).
- **A3 (Inference Bounds):** `inference_bounds.py` (1-df & 2-df Disk TOST equivalence + `MDE_80%`, Cholesky-whitened Fieller circular phase CIs, `SymmetricHarmonic` reciprocal-balance twin matching, fit-null-once overdispersed 91-freq GLM score scan importing `choice_lab.projector.build_competitor_grid` strictly read-only).
- **Hygiene & Unit Verification:** All `7` `pos_lab/*.py` modules are `<= 680 LOC` (`271–680 LOC`); `116` `__all__` exports in `__init__.py`; **`0` AST `assert` statements** across all `11` `.py` files; **`37/37` PASS** (`26.64 s`, `0` warnings) under `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 python3 -O -m unittest` (`12` DSP + `8` array fit + `6` self-calibrate + `11` inference bounds).

### Pre-Freeze Internal Review Fixes (`verify-poslab` & `poslab-dyad-calib`, `#386–#391`)
1. **`masking_gls.py` (`_masked_gram_o15h`, `#386 -> #388`):** Direct overlapping `step_holes` (e.g. `[(10, 25), (15, 30)]`) double-subtracted `[15, 25)` (`m_keep = 70` vs `80`, `max |dz| = 0.0129`). Fixed by clamping, sorting, and merging overlapping/adjacent intervals before $O(15H)$ prefix subtractions (`0.0` diff vs merged span; regression-tested in `tests/test_pos_lab_dsp.py`).
2. **`incoh_power.py` (`compute_km_incoh_contrast`, `#386 -> #388`):** `NaN`/`±inf` in `p_sb_norm` on a valid geometry fired `bg_floor_triggered = True` but leaked `NaN` into `mean_sb`, `floor_val`, and `km_log_ratio`. Fixed via `np.where(np.isfinite(psb) & (psb > 0.0), psb, 0.0)` so finite floor-guarded outputs return with zero `RuntimeWarning` (regression-tested in `tests/test_pos_lab_dsp.py`).
3. **`array_fit.py` (`profiles_from_stft_km` + `_debiased_p_coh_rows`, `#387 -> #389`):** When both `twin_seqs_or_signals` and `block_ids` were passed, per-block `z_coh_blocks`/`q_incoh_blocks` aggregated only `stft_ev` and ignored `stft_tw` (making `ev == tw` nulls yield `mean(q_incoh_blocks) = 6.37`). Fixed to compute paired per-block `z_coh_blocks`, `p_coh_blocks`, and `q_incoh_blocks` via `compute_paired_km_log_ratio` (with optional `twin_block_ids`; regression-tested in `tests/test_pos_lab_array_fit.py` confirming `<= 1e-12` and `NULL_FLAT` on `ev == tw`).
4. **`array_fit.py` (`_fit_damped_array_point` & `_fit_tss_point`, `#390 -> #391`):** Bounded Powell polishing over wide `d` bounds (`[-121, +121] > 1.5 * NRL`) jumped off an exact noiseless start (`d = 0, R² = 1.0`) into the anti-phase periodic basin (`+77.19 bp, R² = 0.4833`) during real *S. pombe* calibration. Fixed with a monotonic start-loss guard (`st_loss` checked before/against `minimize`) plus strictly local basin bounds (`d ± 0.30*nrl`, `nrl ± 18` in `_fit_damped_array_point`; `d_±1 ± 25 bp`, `nrl ± 18 bp` in `_fit_tss_point`; regression-tested in `test_powell_local_basin_guard_noiseless_spombe_at_core`).

---

## 2. Real 3-Clade Physical Dyad Calibration Summary & Claims-to-Artifacts Ledger

All metrics read programmatically from **`results/pos_lab/multiclade_dyad_calibration.json`** (`972e5f58...`, schema `pos_lab_multiclade_dyad_calibration_v3`, generated in `133.11 s` by `calibrate_physical_dyads.py` `8b3f2484...`; full writeup in [`docs/pos_lab/pos_lab_spec_and_calibration.md`](../pos_lab/pos_lab_spec_and_calibration.md) `a882fe1c...`):

| Clade / Assay (`DEV` Only) | `N` (`B` blocks) | `Q1` (`p_FWER`) | `Q2` `d_hat` (`95%` CI, bp) | `Q3` `NRL` (`95%` CI, bp) / `R²` (`1-pk`) | `β_GC` (`GC` sign) / Fieller CI | Planted Shifts (`d_hat`, `Q1` flip) | Real-Genome `DEV` Null (`Q1`, `Q2/Q3`, Disk TOST `δ = 0.015`) |
|---|---:|---|---|---|---|---|---|
| ***S. pombe* H4S47C** (`GSE46975` `GSM1142337`, `ASM294v2` `chrI+II`) | `10,000` (`42`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-1.23`** (`[-4.08, +2.62]`, `RESOLVED`) | **`152.80`** (`[150.42, 154.53]`) / `0.506` (`0.142`) | `-0.0612` (`AT_RICH_CORE`) / `16.5°` (`True`) | `+25/+50/+75` → `-26.7/-51.7/+76.6` (`≡ -76.2 mod NRL`); **`Q1` `LINKER_NFR_ENRICHED` at `+50/+75`** | `NULL_FLAT` (`p = 0.980`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00526` (`p = 4.91e-09`); Fieller `False` |
| ***S. cerevisiae* H4S47C** (`GSE36063` `sacCer3` DEV 8 chrs) | `8,125` (`40`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-2.77`** (`[-11.05, +3.91]`, `RESOLVED`) | **`177.33`** (`[169.99, 184.01]`) / `0.528` (`0.303`) | `+0.0076` (`FLAT`) / `11.1°` (`True`) | `+25/+50/+75/+80` → `-27.5/-52.6/-77.2/-82.2`; **`Q1` `LINKER_NFR_ENRICHED` at `+75/+80`** | `NULL_FLAT` (`p = 0.641`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00816` (`p = 7.10e-05`); Fieller `False` |
| ***Human* H4S47C** (`GSE296340` `hg38` DEV 11 autosomes) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`0.0020`) | **`-4.97`** (`[-9.00, +0.02]`, `RESOLVED`) | **`192.70`** (`[188.08, 201.20]`) / `0.489` (`0.092`) | `-0.0276` (`AT_RICH_CORE`) / `8.2°` (`True`) | `+25/+50/+75/+95` → `-30.2/-54.9/-79.6/+88.7` (`≡ -104.0 mod NRL`); **`Q1` `LINKER_NFR_ENRICHED` at `+95`** (`Q2/Q3 UNRES` near `NRL/2`) | `NULL_FLAT` (`p = 0.238`), `UNRES`; **TOST EQUIV** `R_u95 = 0.00345` (`p = 8.19e-13`); Fieller `False` |
| *Cross-assay:* ***S. cerevisiae* H3Q85C** (`GSE97290` DEV 8 chrs) | `25,000` (`40`) | `ROTATIONAL_CORE_ENRICHED` | **`+0.34`** (`[-13.11, +5.32]`, `RESOLVED`) | **`184.20`** (`[178.83, 194.32]`) / `0.407` | **`+0.0090` (`GC_RICH_CORE`)** | — | — |
| *Comparator:* ***Human* `147-bp` MNase** (`GSE36979` `hg18→hg38` DEV) | `15,000` (`48`) | `ROTATIONAL_CORE_ENRICHED` (`GC_RICH_CORE`) | — | — | **`ΔGC(0) = +3.63%`** (`cmf = +3.40%`), `Δpoly-AT(0) = -2.39%` | Multi-hole `[-80,-66]/[+66,+80]` cuts `±75 bp` MNase cut-site `P_coh` **`27.2×`** (`6.11e-03 → 2.24e-04`) | — |

- **Non-Overlapping Multi-Clade NRLs:** Primary H4S47C 95% CIs are strictly disjoint across all three clades (`[150.42, 154.53]` vs `[169.99, 184.01]` vs `[188.08, 201.20] bp`).
- **Both `AGENTS.md` Rule 5 Broken-Oracle Proofs (Real DNA):**
  1. **`oracle_broken_mouse_legacy` (`[105, 195] bp` flank + hardcoded `+GC = core`):** Anti-aligns real *S. pombe* by **`+86.0 bp`** and flips `Q1` to **`LINKER_NFR_ENRICHED`** (`legacy_gc_cmf = -0.0040`; also anti-aligns *S. cerevisiae* `+93.0 bp` and Human H4S47C `-93.0 bp`, `LINKER_NFR_ENRICHED`), whereas `pos_lab` resolves `-1.23 / -2.77 / -4.97 bp`.
  2. **`ORACLE_BROKEN_LEGACY` (`legacy_delta_p_incoh`, `mr = 20` hole `[-19.5, 20.5]`, `N = 12,000` real DEV nulls):** Fails on Human `DEV` null with **`z = +4.84`** (`+0.03211`, `legacy_failed_and_km8_calibrated = true`) and elevates *S. pombe* null to **`z = +2.96`** (`+0.02185`), vs **`pos_lab KM-8` `z = +0.78`** (`+0.00229`, Human) and **`z = -0.04`** (`-0.00012`, *S. pombe*).
- **Honest A2 Self-Calibration (`gap_bp = 12`, disjoint DEV chroms):** All three whole genomes return **`NO_GENOME_PERIODICITY`** (`BBP = 0.84 / 1.13 / 0.92 <= 1.13`, `α_EB = 0.000 / 0.044 / 0.000`, `rc_max_err = 0.0`), cleanly shrinking onto canonical `WW-SS` (`Δ(EB − WW-SS) z = 0.00 / -0.45 / 0.00`) and preventing raw-CCA overfitting (`r_cca < r_ww_ss` in *S. cerevisiae* & Human).
- **Honest Caveats Disclosed (`pos_lab_spec_and_calibration.md` §3):** `Q2/Q3` fits phase-blind array channels (`q_incoh`, `delta_gc`, `delta_poly_at`) because `P_coh` decoheres beyond `k = 0`; `Q4` calls `IDENTIFIABLE_SHL` (`s = 32.0 / 34.0 bp`) on true yeast/human H4S47C dyads due to real outer-gyre (`SHL ±2.5..±4.5`) `WW-SS` amplitude peaks; Panel C's `+95 bp` Human lower CI whisker touches the `-112` bottom spine (cosmetic only).

### Claims-to-Artifacts Ledger

| Claim / Deliverable | Regenerating Script & Spec | Machine-Readable / Test Artifact | Stipulation-S1 Figure |
|---|---|---|---|
| A1–A3 `pos_lab` core library (`<= 680 LOC`, `0` AST asserts, `37/37 -O` PASS, 4 pre-freeze fixes) | `investigations/tree_of_life/pos_lab/{__init__,masking_gls,incoh_power,array_fit,self_calibrate,inference_bounds}.py`; `docs/pos_lab/pos_lab_spec_and_calibration.md` (`a882fe1c...`) | `tests/test_pos_lab_{dsp,array_fit,self_calibrate,inference_bounds}.py` (`12 + 8 + 6 + 11 = 37/37 -O` PASS) | — |
| 3-clade real physical dyad calibration, planted shifts, real-null Disk TOST, both broken oracles, & honest A2 shrinkage (`DEV` only) | `investigations/tree_of_life/pos_lab/calibrate_physical_dyads.py` (`8b3f2484...`); `docs/pos_lab/pos_lab_spec_and_calibration.md` (`a882fe1c...`) | `results/pos_lab/multiclade_dyad_calibration.json` (`972e5f58...`, `4,841` lines, `137,670 B`) | **[`results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png`](../../results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png)** (`b06f25c8...`, `855,500 B`) — **O.J.R. & Opus inspection requested** |

---

## 3. Exact 14-File SHA256 Manifest (`a987337`) & Untouched Frozen Assets Ledger

### 14 New Files Committed at `a987337de4a5e2a19da447147f1c8a20d6635fc5` (`0` Existing Files Modified; `0` AST `assert`s)

| SHA256 (verified programmatically) | Lines | Bytes | AST `assert` | Path / Role |
|---|---:|---:|---:|---|
| `70b616641a3ace2cb08128965b1ff99d331e667d75eaa4505ec5f325d7f03d58` | `271` | `7,265` | `0` | `investigations/tree_of_life/pos_lab/__init__.py` (`116` `__all__` exports) |
| `ea028b091d6525cb42189763877a4bc73ba6b1c9d72544ba83049a8d7d2f483d` | `650` | `32,396` | `0` | `investigations/tree_of_life/pos_lab/masking_gls.py` (A1 multi-hole GLS) |
| `9a0604bf39e18a61b3bfd872c43cd83c3c1ba671e591b4519f0342e0b3da97bd` | `639` | `26,225` | `0` | `investigations/tree_of_life/pos_lab/incoh_power.py` (A1 KM-6/8 & sentinels) |
| `74d61a07b2222074a71e565f382989ff1c6bd6f339eceb23fc13869b09219b92` | `680` | `50,637` | `0` | `investigations/tree_of_life/pos_lab/array_fit.py` (A1 Q1–Q4 v2 & TSS) |
| `d81663f83391a818bc029eaa01cdbbcc0b4c8e485830639554903d0a5d43845d` | `643` | `31,029` | `0` | `investigations/tree_of_life/pos_lab/self_calibrate.py` (A2 FASTA CCA/BBP) |
| `4815bb5671df7b824fe1b7a4169bd03b6307410d6845b0977d7275c07d8bdc21` | `675` | `39,998` | `0` | `investigations/tree_of_life/pos_lab/inference_bounds.py` (A3 TOST/Fieller/OD-GLM) |
| `8b3f248481f543119424b09f475919caf21d91f6c6d88a7160be4d2fced93659` | `655` | `38,633` | `0` | `investigations/tree_of_life/pos_lab/calibrate_physical_dyads.py` (3-clade runner) |
| `da18948ee6c43c2e5a844db416936677a806cb0c4b1cf732c6aaa4d5d2f38713` | `473` | `25,324` | `0` | `tests/test_pos_lab_dsp.py` (`12/12 -O` PASS) |
| `c884b9692a3896c708c5e2462947dc9c50b1b3d62ea858876acb192926df4eee` | `402` | `22,145` | `0` | `tests/test_pos_lab_array_fit.py` (`8/8 -O` PASS) |
| `2939eeef7e4ffc70ca6dc6227c3180bcb41786d3cfd96a2899040ec09ecb9f16` | `409` | `18,476` | `0` | `tests/test_pos_lab_self_calibrate.py` (`6/6 -O` PASS) |
| `12bef8fb4aaf963c42a11fc417a3f9caf930f5e970f73fab7e5ce0ffd71b58af` | `521` | `26,874` | `0` | `tests/test_pos_lab_inference_bounds.py` (`11/11 -O` PASS) |
| `972e5f58a47fd72190f129156db9f834600f10a7e82874a08815267a8b7606f0` | `4,841` | `137,670` | — | `results/pos_lab/multiclade_dyad_calibration.json` |
| `b06f25c8b5d699a9e5cbac3db78c15dd3e196427870ed0d982a0418a83cb2ce2` | — | `855,500` | — | `results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png` (Stipulation-S1) |
| `a882fe1cdc6260824866c78eb36f22f8b2f9085ae5a537e19835d85035670666` | `85` | `14,502` | — | `docs/pos_lab/pos_lab_spec_and_calibration.md` |

### Untouched Frozen Assets Ledger (`git diff --name-status 8d77581..HEAD` = `CLEAN (0 changes)` on All Frozen Dirs)

| SHA256 (verified programmatically) | Path |
|---|---|
| `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` | `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` (`rust/` clean) |
| `fd81e94fa497f6cb61fa0b4f3cee2cd50bf7ea4fc78723adfc3ab5cc188ca473` | `weft_phase/__init__.py` (`dsp.py` `59d610df...`, `analysis.py` `3b93bbb4...` — `weft_phase/` clean) |
| `c8551b4182587f8672ae24cceb30e1d76a75752e149eefe8ada5a13e884f7ae6` | `investigations/tree_of_life/choice_lab/__init__.py` (`projector.py` `9c2dc892...`, `likelihood.py` `5579f5ef...`, `clustered_cv.py` `875cd157...` — clean) |
| `d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd` | `splits/CORDUROY_DEV_LOCK.json` (`SPLIT_PROTOCOL.md` `f1a5db09...`, `EXP_A_ORDER4_EXECUTION_LOCK.json` `ac3a4b09...` — `splits/` clean) |
| `e31a54e296e971d7a0b4b087e7ef7a0471776a8086b510a770649d80ff44d48d` | `investigations/tree_of_life/TOL_STAGE0_LOCK.json` (`tol_guard.py` `a796e803...` — clean) |
| `11c1658043cea16ffe85feef85a9e5c997b7135d309e62976c5a346f84927573` | `results/tol_exp_a_order4_real_dev.json` (`receipt` `071c774e...`, `spec` `b6209d3e...`, `log` `0aaa8817...`, `fig` `results/exp_a_maize_mu/fig_tol_exp_a_order4_stipulation_s1.png` `372bb573...` — Maize *Mu* `9469830`/`8d77581`/`7fbd1c5` bytes untouched) |

---

## 4. Copy-Paste Audit Prompt for Claude Opus 5.6 (Pass 44)

```text
Please perform a read-only external audit (Pass 44) of the clade-agnostic pos_lab (A1-A3) upgrade leg at commit a987337de4a5e2a19da447147f1c8a20d6635fc5 (plus non-breaking repo tidy 2ebc100) via docs/audit/HANDOFF_AUDIT_43_POS_LAB.md, docs/pos_lab/pos_lab_spec_and_calibration.md, and results/pos_lab/multiclade_dyad_calibration.json.
Adversarially test math, edge cases, mutants, and null calibration across investigations/tree_of_life/pos_lab/{masking_gls,incoh_power,array_fit,self_calibrate,inference_bounds,calibrate_physical_dyads}.py and tests/test_pos_lab_{dsp,array_fit,self_calibrate,inference_bounds}.py (37/37 -O PASS, 0 AST asserts, all <=680 LOC), including the four pre-freeze fixes (#386-#391) and both real-DNA broken-oracle proofs.
Visually inspect Stipulation-S1 figure results/pos_lab/fig_pos_lab_multiclade_dyad_calibration.png (b06f25c8...) against results/pos_lab/multiclade_dyad_calibration.json (972e5f58...), verifying 3-clade non-overlapping NRL CIs, planted shifts/linker flips, real-null Disk TOST equivalence, honest A2 NO_GENOME_PERIODICITY shrinkage, and MNase/H3Q85C comparators.
Verify VAL_DEV/VAULT_FINAL exclusion guards are first in every parser loop, splits/CORDUROY_DEV_LOCK.json remains DEV_ONLY sealed, and all frozen assets (rust/, weft_phase/, choice_lab/, splits/, TOL_STAGE0_LOCK.json, _core...so 68a1a948..., Maize Mu 9469830/8d77581 outputs) have zero drift.
Tag every finding [BLOCKING] or [WORDING] in docs/audit/AUDIT_LOG.md, and state explicitly whether pos_lab (a987337) is cleared for downstream tracks including Exp T-TSS and Tier-1 organisms.
```
