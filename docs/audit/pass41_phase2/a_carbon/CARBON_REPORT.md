# External Audit Pass 41 — Track A (`choice_lab` Steers 182, 189, 190, 191 & *S. pombe* `Hermes` Benchmark)

**Repository:** `/home/oliver/code/weft-phase` (audited target `aa91bbe38fb3ff53c2540330b989b3c2e48a234b`; Phase 1 `94440f0`; Parallel Prep `f5f3fb5`; note external Pass-41 Tracks C/D/E commit `67b8571dac5cb663653076b9e9c2bc812f283018` landed `Steers 192–205` while leaving Steers `182, 189–191` and *S. pombe* Hermes to Track A — so `N1–N5` below map cleanly to `Steers 206–210` if appended)  
**Scratchpad:** `/tmp/claude-1000/s/540458332330/scratchpad/audit41a` (zero writes, edits, caches, or locks inside `/home/oliver/code/weft-phase`; zero real Maize periodicity outcomes or short-range event distances computed; `VAL_DEV` and `VAULT_FINAL` untouched)

---

## 1. Verdict

- **Maize *Mu* `Order 4` (`exp_a_order4_pipeline.py` `f3a64c12...`, `exp_a_order4_runner.py` `41de7178...`):** **CLEARED on Track A scope.** Nothing in Track A blocks, alters, or invalidates the single blinded Maize *Mu* `Order 4` run. `choice_lab` `projector.py` and `likelihood.py` are byte-for-byte unchanged from `1721ae8`, and `clustered_cv.py` produces **bit-for-bit identical** numerical outputs (`max |Δ| = 0.0` across all 26 shared fields, including `panel_restricted_warning`) to `1721ae8` on the exact `panel_restricted` call pattern used by `Order 4` (`assign_buffered_block_folds`, `assign_leave_one_plant_out_folds`, and `simultaneous_specificity_test(..., plant_ids=None, mode="panel_restricted")`). Unlike the *S. pombe* Hermes script, `exp_a_order4_pipeline.py:3099-3130` evaluates OOF specificity against the full 91-frequency `choice_lab.projector.build_competitor_grid()` (`76` live 1-df off-band rivals, with no `[9.0, 10.0]` or `[10.6, 11.5]` gaps).
- **Pass-40 Prior Steers (`182, 189, 190, 191`):** **ALL CLOSED** (`182` `[BLOCKING — population mode]`, `189` `[WORDING]`, `190` `[WORDING]`, `191` `[WORDING]`).
- ***S. pombe* `Hermes` Calibration Benchmark (`f5f3fb5`, `CALIBRATION_BENCHMARK_ONLY`):** **NOT CLEARED as reported on its simultaneous-specificity claim (`Steer N1 [BLOCKING — S. pombe Hermes specificity claim only; does NOT block Maize Order 4]`)**, plus four `[WORDING]` steers (`N2`–`N5`). While the cellular-over-naked `10.3 bp` contrast itself is genuine and survives `50-kb` block clustering (`Z_blk50k = +5.65` at `±7.5 bp`, `+6.62` at `±10.5 bp`, library `df = 0`) and `k_cell`-matched naked-DNA subsampling, `pombe_hermes_choice_benchmark.py:64` tested buffered OOF simultaneous specificity against only **4 hand-picked rival periods `(7.0, 8.5, 12.5, 15.0)`** — omitting `11.0 bp`, which its own score scan (`results/tol_pombe_hermes_choice_benchmark.json:380-385`) identified as Cellular's strongest off-band rival (`Z = +15.54`). Including `11.0 bp` flips Cellular *in vivo* from `panel_specific` (`PASS`, margin `+0.001041`) to **`panel_period_unresolved` (`FAIL`, margin `+0.000255`, studentized block lower bound `-0.000107` at `±7.5 bp` and `-0.000156` at `±10.5 bp`)**.

---

## 2. Status of Prior Steers

| Steer | Severity | Status | Basis |
|---|---|---|---|
| **182** | `[BLOCKING]` (`mode="population"` only) | **CLOSED** | `clustered_cv.py:1230-1275` adds `compute_kish_effective_count` and `_build_plant_imbalance_warning` (`n_plants_eff < 15.0` or `< 0.5 * n_plants`) across group policy, two-way sandwich, paired OOF, simultaneous specificity, and LOPO results. `paired_oof_two_way_inference` (`:2155-2185`) withholds `signed_region_2way.direction` in `mode="population"` unless `plant_sign_flip.p_value <= alpha` with matching sign. Across fresh-seed Monte Carlo nulls (`R = 1,000` across 10 imbalance shapes + block correlation; end-to-end 5-fold CV `a7g` `R = 300` across 8 shapes), signed `+` false gain drops from `0.208–0.509` (old CGM) to `0.010–0.030` (`paired_oof_two_way_inference`, nominal `0.025`) and `0.003–0.037` (`a7g` `SE <= 0.011`). Power cost is tiny under balanced (`<= 0.024` at `tau = 0.1`, `0.000` in `a7g`) and `1/rank` (`0.028` at `mu = 0.15, tau = 0.1`) shapes, and appropriately large when 1–2 mega-plants dominate (`Kish = 1.15–2.48`). |
| **189** | `[WORDING]` | **CLOSED** | `docs/tol_exp_a_neff_governance.md:9,246` accurately states that raw parsed arrays are freed after Pass A while `elig_positions` retains observed `E4_gw`-eligible coordinates in memory for Pass B/count indexing and spatial thinning (`exp_a_blind_neff_info.py:1830,1936,1981,2606`) without entering `compute_tile_blind_design` or any `10.3 bp` calculation. `docs/tol_exp_a_opportunity_audit.md:6,153` (and `docs/TOL_EXP_A_STAGE2_BLIND_DECISION.md:52`) accurately discloses that temporary non-DEV 31-mer scratch files `_tmp_nondev_kmer_p00.bin`..`_tmp_nondev_kmer_p63.bin` (`exp_a_blind_opportunity.py:537`) were written to temporary storage and deleted immediately after filtering DEV uniqueness. *(Note: frozen `1721ae8` Python docstring `exp_a_blind_opportunity.py:533` was intentionally left untouched so the frozen Order-1 script SHA256 did not change.)* |
| **190** | `[WORDING]` | **CLOSED** | All `55/55` unit tests in `tests.test_choice_projector` and `tests.test_choice_likelihood` pass without `-O` (`104.8 s`) and with `python3 -O` (`100.3 s`), with `0` AST `assert` statements across all test and production files. All **24 / 24** mutations in `docs/audit/pass40_resubmission/a/mut2.py` match the `HEAD` source (`match_count == 1`, or `2` with `.rindex` targeting `_verify_cv_fold_separation`), parse cleanly, import cleanly, and are **CAUGHT** (`0` survivors). `10 / 12` additional new mutations of the Pass-40 additions were also caught (see `Steer N5` for the 2 benign test-coverage gaps). |
| **191** | `[WORDING]` | **CLOSED** | `run_leave_one_plant_out_stability` (`clustered_cv.py:1186-1222`) filters `inf_plant_mask = (ev_vec > 0) & (inf_sets_vec > 0)` before computing `fraction_plants_positive`, `min`, `median`, `max`, and `n_plants_eff`, exposes `per_plant_informative`, `n_plants_total`, `n_plants_informative`, `n_plants_empty`, `n_plants_eff`, and `plant_imbalance_warning`, and returns `NaN` summary statistics (`n_plants_eff = 0.0`) when all plants are empty. |
| **167** *(Pass-38 carry-over in Hermes)* | `[WORDING]` | **PARTLY CLOSED** | `pombe_hermes_align_extract.py` enforces matched `5'` TIR (`TTCTCTG`), `40-nt` cap, `>= 25 nt` (`>= 31 nt` sensitivity), `bowtie2 --end-to-end --rdg 20,20 --rfg 20,20 -k 2`, `NM <= 1` unique nuclear sites, and `MseI` (`TTAA`) log-distance nuisance terms (`pombe_hermes_adapter.py:173-185,319-321`). However, capping to `40 nt` *before* searching `5+ nt` linker prefixes (`pombe_hermes_align_extract.py:108-120`) leaves `1–4 nt` untrimmed `3'` linker tails on `0.665%` (`1,054 / 158,536`) of `SRR836165` naked TIR-matched reads (`0.0%` in `SRR327340`), and `msei_nearest_distances` measures from `tsd_start` (`-3.5 bp`) to `TTAA` start (`-2.0 bp`); sensitivity `>= 31 nt` (`OR = 1.0650` vs `1.0392`) confirms neither drives the benchmark contrast (see `Steer N3`). |

---

## 3. New Steers (`N1`–`N5`)

### Steer N1 `[BLOCKING — S. pombe Hermes specificity claim only; does NOT block Maize Order 4]`: Evaluate *S. pombe* Hermes OOF simultaneous specificity on a gap-free off-band rival grid (including `11.0 bp` and `9.5 bp`) and retract the Cellular `panel_specific` PASS claim if `11.0 bp` remains unresolved

- **Where:** `investigations/tree_of_life/pombe_hermes_choice_benchmark.py:64,230-237,261,341-379`; `docs/tol_pombe_hermes_benchmark_results.md:20-25,55-56`; `docs/TOL_EXP_A_STAGE2_BLIND_DECISION.md:19,56`; `docs/audit/HANDOFF_AUDIT_40.md:20,62`; `AUDIT_STATE.md:12`; `LAB_NOTEBOOK.md` (Pass-40 entry).
- **Reproduced failure:**
  1. In the script's own 16-period score scan (`results/tol_pombe_hermes_choice_benchmark.json:380-385,547-554`), Cellular's strongest off-band rival (outside `[1/10.6, 1/10.0]`) is **`11.0 bp`** (`score_stat = 241.51`, `Z = +15.54`, `p = 1.85e-54`, followed by `16.0 bp` `score_stat = 239.51`, `Z = -15.48`), and Naked DNA's strongest off-band rival is **`9.5 bp`** (`score_stat = 286.85`, `Z = +16.94`, `p = 2.41e-64`).
  2. Despite `choice_lab.projector.build_competitor_grid()` (`projector.py:139-229`) having been built in Pass 36 specifically to forbid `[9.0, 10.0]` and `[10.6, 11.5]` rival gaps, `pombe_hermes_choice_benchmark.py:64` hardcoded `RIVAL_OOF_PERIODS_BP = (7.0, 8.5, 12.5, 15.0)` — omitting `9.0, 9.5, 11.0, 11.5, 16.0 bp`.
  3. Re-running the exact same 5-fold `50-kb`-buffered OOF CV (`SEED = 20261229`, `cv_{cellular,naked}_f{0..4}.npz` verified to `max |Δη| = 0.0`) with the omitted `7–15 bp` rivals (`[7.0, 8.5, 9.0, 9.5, 11.0, 11.5, 12.5, 15.0]`) added to `simultaneous_specificity_test(..., mode="panel_restricted", alpha=0.05, n_boot=2000, seed=20261229)`:
     - **Cellular (`±7.5 bp` mask) FLIPS from `panel_specific` (`PASS`) to `panel_period_unresolved` (`FAIL`, `passes_specificity = False`):** `11.0 bp` achieves buffered OOF `ΔLL/event = +0.001181` against `10.3 bp` `+0.001436` (`observed_margin = +0.000255`, **`lower_bound_percentile_block = -0.000044`**, **`lower_bound_studentized_block = -0.000107`**; adding `16.0 bp` [`+0.001160`] gives `-0.000104` / `-0.000159`).
     - **Cellular (`±10.5 bp` mask) ALSO FAILS (`panel_period_unresolved`, `passes_specificity = False`):** `10.3 bp` OOF `ΔLL/event = +0.000789` vs `11.0 bp` `+0.000667` (`observed_margin = +0.000123`, **`lower_bound_percentile_block = -0.000112`**, **`lower_bound_studentized_block = -0.000156`**; our full `6–16 bp` score scan at `±10.5 bp` likewise peaks at `10.6 bp Z = +16.16` [`score_stat = 261.06`] with `10.3 bp Z = +12.72` [`161.87`] and off-band `11.0 bp Z = +11.75` [`138.12`]).
     - **Naked DNA (`±7.5 bp` mask) fails even more decisively** once `9.5 bp` is included (`9.5 bp` OOF `+0.000545` > `10.3 bp` `+0.000276`, `observed_margin = -0.000269`, studentized LB `-0.000428`).
- **Why Maize Order 4 is unaffected:** `exp_a_order4_pipeline.py:3099-3130` passes `build_competitor_grid()` (`76` live off-band rivals spanning `[1/15, 1/7] \ [1/10.6, 1/10.0]`, step `0.001 cyc/bp`), so `11.0 bp` and `9.5 bp` are already mandatory rivals in Maize.
- **Concrete fix:** Replace `RIVAL_OOF_PERIODS_BP = (7.0, 8.5, 12.5, 15.0)` in `pombe_hermes_choice_benchmark.py:64` with `choice_lab.projector.build_competitor_grid()` (or, at minimum, dense rivals covering both `[9.0, 9.9]` and `[10.7, 11.5]` shoulder bands), regenerate `results/tol_pombe_hermes_choice_benchmark.json`, and update `docs/tol_pombe_hermes_benchmark_results.md`, `docs/TOL_EXP_A_STAGE2_BLIND_DECISION.md`, `AUDIT_STATE.md`, and `LAB_NOTEBOOK.md` to state honestly that *S. pombe* cellular `Hermes` peaks at `10.6 bp` with a broad `10.3–11.0 bp` shoulder that yields `panel_period_unresolved` for single-point `10.3 bp` vs `11.0 bp`, while still showing a clear cellular-over-naked excess at `10.3–10.6 bp` and absence of the `9.5 bp` naked-DNA transposase peak.

### Steer N2 `[WORDING]`: Correct four misleading or under-disclosed numbers/labels in the *S. pombe* Hermes benchmark report

- **Where:** `investigations/tree_of_life/pombe_hermes_choice_benchmark.py:63,292,318,567-590`; `docs/tol_pombe_hermes_benchmark_results.md:26-38,55-68`.
- **Verified discrepancies:**
  1. *Unweighted per-tile mean of ratios mislabelled as paired OOF `ΔLL/event` difference (`pombe_hermes_choice_benchmark.py:567-569`, `docs/tol_pombe_hermes_benchmark_results.md:33,57`):* Reports `+0.001660` (`[+0.001158, +0.002144]`), which exceeds Cellular's entire OOF `ΔLL/event` (`+0.001436`) minus Naked's (`+0.000276`) because `:567` computed `mean_t(d_cell/k_cell - d_naked/k_naked)` with `denom = np.ones(n_t)`. The true event-weighted paired OOF `ΔLL/event` difference is **`+0.001160`** (`95%` `50-kb` block-bootstrap CI **`[+0.000855, +0.001494]`**).
  2. *Unclustered interaction `Z = +7.06` / `Z = +5.86` (`pombe_hermes_choice_benchmark.py:89-101,318`, `docs/tol_pombe_hermes_benchmark_results.md:31-32,57,59`):* Computed from unclustered model Fisher information on `30,260` stacked `(tile, library)` sets (two rows per physical tile). Report alongside the `50-kb` block-clustered score `Z_blk50k = +6.62` (`DEFF = 1.135`, paired-tile `Z_tile = +7.47`) at `±10.5 bp` and `Z_blk50k = +5.65` (`DEFF = 1.076`, `Z_tile = +6.21`) at `±7.5 bp`, and note at the point of citation that between-library `df = 0` (`n = 1` vs `n = 1`).
  3. *Post-hoc `±10.5 bp` mask provenance, missing `±10.5 bp` off-band scan, mixed table column, and `3.44×` rounding (`docs/tol_pombe_hermes_benchmark_results.md:26-29,58-59`):* `docs/tol_pombe_hermes_benchmark.md:139` pre-specified `±6–8 bp`; `±10.5 bp` (`ALT_PROTECTED_SPAN`) was added post-hoc after seeing the `±9 bp` naked spike (`bench_ckpt` timestamps: primary arms `12:57Z`, `arm_mask10_*` `13:02–13:03Z`, `inter_mask10_10p3` `14:00Z`), ran with `do_scan=False` (omitting the `±10.5 bp` `6–16 bp` scan, where Naked `9.5 bp` still peaks at `Z = +9.41` vs `10.3 bp Z = +4.65`), placed **in-sample** `ΔLL/ev` (`+0.000798` / `+0.000041`) inside Table §3's `"Buffered OOF ΔLL/ev"` column, and rounded `log(1.05234)/log(1.01496) = 3.436×` to `3.5×`. Also note `INTERACTION_PERIODS_BP` (`:63`) requested `13.0 bp`, which silently snapped via `argmin` (`:292`) to `12.5 bp`, and omitted `9.5` and `11.0 bp`.
  4. *`"Held-Out chrIII"` qualification (`docs/tol_pombe_hermes_benchmark_results.md:37,64-65`):* State explicitly in §1 and Table §3 that all three `ASM294v2` chromosomes (`I, II, III`) and `GSM1142337` were previously exposed in Pass 29 (`docs/tol_pombe_hermes_benchmark.md:45,75`), and that `chrIII` `OR = 1.0760, p = 6.40e-19` / `OR = 1.0264, p = 6.65e-05` are **in-sample refits** on `chrIII` (only `Frozen-DEV OOS ΔLL/ev = +0.001683` vs `+0.000101` uses frozen `DEV` coefficients, with `gc_c` in `build_nuisance_matrix` at `pombe_hermes_adapter.py:309` centred on the target chromosome).
- **Concrete fix:** Report both event-weighted (`+0.001160`) and tile-equal (`+0.001660`) OOF differences (or replace with event-weighted), add `50-kb` block-clustered `Z_blk50k` (`+5.65` / `+6.62`) + `df_library = 0`, label `±10.5 bp` explicitly as a post-hoc diagnostic sensitivity arm with its full `6–16 bp` scan and separate in-sample vs OOF columns (`3.44×` log-OR ratio), fix the `13.0 -> 12.5 bp` grid snap (adding `9.5` and `11.0 bp`), and qualify `chrIII` as a within-benchmark split of a Pass-29-exposed genome distinguishing in-sample `chrIII` OR from frozen-DEV OOS `ΔLL/ev`.

### Steer N3 `[WORDING]`: Trim `3'` linker on the full post-TIR read before applying the `40-nt` cap in `pombe_hermes_align_extract.py` (Steer 167 completion) and symmetricise `MseI` distance anchoring

- **Where:** `investigations/tree_of_life/pombe_hermes_align_extract.py:108-120`; `investigations/tree_of_life/pombe_hermes_adapter.py:173-185,468-469`; `docs/tol_pombe_hermes_benchmark_results.md:45-48`.
- **Verified details:** `pombe_hermes_align_extract.py:108` slices `g = seq_b[tir_end_offset : tir_end_offset + 40]` *before* searching `GTCCCTTA` or `5–7 nt` prefixes (`LINKER_TAIL_PREFIXES` stops at `"GTCCC"`). In `50-nt` `SRR327340` (`10-nt` TIR + `40-nt` post-TIR), `40 nt` is the entire post-TIR read (`0` leaks). In `100-nt` `SRR836165` (`44-nt` TIR + `56-nt` post-TIR), reads with true genomic insert `36–39 nt` have their `GTCCCTTA` linker truncated to `1–4 nt` at position `40` and go untrimmed (`1,054 / 158,536 = 0.665%` of TIR-matched reads in a `200,000`-read `vdb-dump` probe: `GTC=320`, `GTCC=262`, `GT=228`, `G=213`), where `1-nt` `"G"` tails can still pass `NM <= 1`. This cap-first order also explains why Table §2 reports `15.42%` naked linker inside the `40-nt` window (`17.28%` vs `20.31%` full-read in the first `200k` reads) compared with Pass 38's `~44%` across the full read. Separately, `msei_nearest_distances` (`pombe_hermes_adapter.py:173-185`) computes `d_up`/`d_dn` from `tsd_start` (`midpoint - 3.5`) to `TTAA` start (`TTAA_midpoint - 2.0`), introducing a `1.5-bp` left-right asymmetry.
- **Concrete fix:** Strip `GTCCCTTA` on the full post-TIR read first (retaining `>= 5 nt` tail-prefix matching at the read's true `3'` end), then cap the trimmed genomic insert at `40 nt`, and compute `MseI` distances between `(tsd_start + 3.5)` and `(ttaa_start + 2.0)` (or note in `docs/tol_pombe_hermes_benchmark_results.md` §2 why the `>= 31 nt` sensitivity arm [`OR = 1.0650` vs `1.0392`] bounds any `36–39 nt` partial-linker effect).

### Steer N4 `[WORDING]`: Fix or re-label Panel D's `GSE46975` H4S47C dyad curve (`pombe_hermes_align_extract.py:290-316`), which smears out `10.3 bp` rotational phasing

- **Where:** `investigations/tree_of_life/pombe_hermes_align_extract.py:290-316`; `investigations/tree_of_life/pombe_hermes_choice_benchmark.py:595-597,662-674`; `results/fig_tol_pombe_hermes_stipulation_s1.png` (Panel D).
- **Verified details:** `GSM1142337_Spombe_Exp1_alignment.txt.gz` is read-pair consecutive and unsorted across `chrI–III` (`200,000` sampled pairs: `I = 88,890`, `II = 72,168`, `III = 38,942`), but `_extract_gse46975_dyads` neither verifies matching read IDs / opposite strands nor calls deduplicated `142–148 bp` chemical dyad peaks (`-1 bp` shift + `100-bp` NMS as in archived `investigations/archive/rotational_origin/stage1_physical_calibration.py:185-225`). Instead, it pools raw un-deduplicated `125–175 bp` (`50-bp` span) fragment midpoints `(st + en) // 2` on the `is_half=True` (`cs + 0.5`) axis. Across the `200,000` windows, its `10.3 bp` `WW-SS` amplitude is **`0.000682`** — `4.5×` weaker than even raw `5'` cleavage ends (`0.003082`) and visually flat across lags `±15..±65 bp` in Panel D (showing only the broad `±60 bp` nucleosomal AT bowl).
- **Concrete fix:** Either extract proper H4S47C dyad centres (with read-ID/strand assertion and integer vs half-base coordinate parity) so Panel D displays a genuine rotational phase reference, or label the purple curve in Panel D and `docs/tol_pombe_hermes_benchmark_results.md` honestly as a *broad translational nucleosome `WW-SS` envelope (`125–175 bp` fragment midpoints, non-rotational)*.

### Steer N5 `[WORDING]`: Minor `choice_lab` hygiene & unit-test completeness (non-blocking for Maize Order 4)

- **Where:** `investigations/tree_of_life/choice_lab/clustered_cv.py:1453-1528,2430-2505`; `docs/tol_choice_likelihood_spec.md` §4; `tests/test_choice_likelihood.py`.
- **Verified details:**
  1. If `two_way_sandwich_covariance` (`:1453-1528`) is called directly with `event_weights` (or non-negative `center_weights`) equal to `0` across all sets of one plant *without* passing `informative_mask`, `enforce_group_count_policy(..., weights=ew_arr)` drops that plant from `n_plants` (`19`), while `P_mat` (`:1502-1523`) still sums residuals over all `20` plants (`paired_oof_two_way_inference` already filters `k_arr > 0` upfront, so unaffected).
  2. Two of our 12 new mutations of Pass-40 code survived the existing unit suite (though the production code is right in both places): `new_oof_gate_applies_to_panel_mode_too` (`mode == "population"` at `:2155`) and `new_lopo_max_includes_empty` (`np.max(dll_active)` at `:1197`, because `test_lopo_excludes_empty_plants_from_summaries` has at least one positive active plant `> 0.0`).
  3. Document explicitly in `docs/tol_choice_likelihood_spec.md` §4 that `simultaneous_specificity_test(..., mode="population")` gates entry on `n_plants >= 20` and emits `plant_imbalance_warning` (rather than refusing) when `n_plants_eff < 15.0` or `< 0.5 * n_plants`.
- **Concrete fix:** Filter `(ew_arr > 0)` consistently inside `two_way_sandwich_covariance` when `ew_arr is not None`, add two unit assertions in `tests/test_choice_likelihood.py` (a `G = 4` `mode="panel_restricted"` positive-direction check and an all-negative active-plant LOPO `max < 0` check with empty plants present), and note the `n_plants` vs `n_plants_eff` warning semantics in `docs/tol_choice_likelihood_spec.md` §4.

---

## 4. Quantitative Verification Evidence

### 4.1 Exact Commands Run (All Outside Repo, `PYTHONDONTWRITEBYTECODE=1`)

```bash
# 1. Unit tests without and with python3 -O (55/55 OK in both modes)
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONPATH=/home/oliver/code/weft-phase:/home/oliver/code/weft-phase/rust/corduroy-py/python \
  /home/oliver/mamba/envs/analysis/bin/python3 -m unittest -v \
  tests.test_choice_projector tests.test_choice_likelihood
# -> Ran 55 tests in 104.769s — OK

PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONPATH=/home/oliver/code/weft-phase:/home/oliver/code/weft-phase/rust/corduroy-py/python \
  /home/oliver/mamba/envs/analysis/bin/python3 -O -m unittest -v \
  tests.test_choice_projector tests.test_choice_likelihood
# -> Ran 55 tests in 100.289s — OK

# 2. SHA256s, AST assert check, 1721ae8 vs HEAD panel_restricted parity & Steer 189 sweep
PYTHONDONTWRITEBYTECODE=1 /home/oliver/mamba/envs/analysis/bin/python3 \
  /tmp/claude-1000/s/540458332330/scratchpad/audit41a/check_hashes_and_parity_1721ae8.py

# 3. Scratch-copy mutation audit (24/24 mut2.py + 12 new Pass-40 mutants; syntax+import verified)
PYTHONDONTWRITEBYTECODE=1 /home/oliver/mamba/envs/analysis/bin/python3 \
  /tmp/claude-1000/s/540458332330/scratchpad/audit41a/run_mutations_audit.py

# 4. Fresh-seed uneven-plant null & power sweeps + LOPO empty-plant checks
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/oliver/mamba/envs/analysis/bin/python3 \
  /tmp/claude-1000/s/540458332330/scratchpad/audit41a/run_uneven_plants_and_power.py

# 5. S. pombe Hermes JSON recomputation, 200k-read SRA linker probe, TSD/dyad checks,
#    ±10.5 bp 6-16 bp scan, 50-kb block-clustered interaction Z, depth subsampling & omitted-rival OOF CV
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/oliver/mamba/envs/analysis/bin/python3 \
  /tmp/claude-1000/s/540458332330/scratchpad/audit41a/audit_pombe_hermes.py
```

### 4.2 Part A — `1721ae8` vs `HEAD` (`aa91bbe`) Parity for Maize `Order 4` (`panel_restricted`)

- `choice_lab/__init__.py` (`c8551b41...`), `choice_lab/projector.py` (`9c2dc892...`), and `choice_lab/likelihood.py` (`5579f5ef...`) are **byte-identical** between `1721ae8` and `HEAD`. `0` AST `assert`s exist across all 13 inspected `.py` files, and zero forbidden Order-4 lock/result files (`splits/EXP_A_ORDER4_EXECUTION_LOCK.json`, `results/*order4*`) exist.
- Side-by-side execution of `1721ae8` vs `HEAD` `clustered_cv.py` on identical synthetic data (`part_a_parity_and_b_report.json`):
  - `assign_buffered_block_folds` and `assign_leave_one_plant_out_folds` (`17` plants): **exact match (`True`)**.
  - `run_three_model_buffered_cv`: **38 / 38 shared fields bit-identical**.
  - `simultaneous_specificity_test(..., plant_ids=None, mode="panel_restricted")` (the exact call signature at `exp_a_order4_pipeline.py:1107-1117, 3143-3153`): **26 / 26 shared fields bit-identical (`0` changed fields, including `panel_restricted_warning`)** across positive-signal, rival-beats-target, and no-gain scenarios (`n_plants_eff = None`, `plant_imbalance_warning = None` appended).
  - When `plant_ids` (`G = 17`) are supplied in `mode="panel_restricted"`, all **25 / 25 numerical and verdict fields** (`passes_specificity`, `verdict`, `lower_bound_*`, `signed_region_2way.direction`, `se_2way_raw`, `df_eff`, `plant_sign_flip`, `block_bootstrap`, etc.) are **bit-identical**; only the human-readable `panel_restricted_warning` string appends `"(Kish n_plants_eff=...)"`.
  - `run_leave_one_plant_out_stability` on `17` non-empty plants: **10 / 10 shared fields bit-identical**.

### 4.3 Part A — Mutation Testing (`mut2.py` + 12 New Mutants on `HEAD`)

- **All 24 / 24 `mut2.py` mutants** matched `HEAD` (`match_count = 1` for 22 mutants; `match_count = 2` for `LAST_verify_no_right` and `LAST_verify_no_left`, where `.rindex` mutates `_verify_cv_fold_separation`), passed `ast.parse` and clean subprocess `import`, and were **CAUGHT (`24 / 24`, `0` survivors)**, including the two Pass-40 target mutants `oof_cgm_center_mean` and `oof_plant_flip_uses_blocks`.
- **12 new mutants (`NEW_M`) targeting Pass-40 additions in `clustered_cv.py` (`10 / 12` caught):**
  - *Caught (`10`):* `new_oof_disable_plant_flip_gate`, `new_oof_gate_uses_block_flip_p`, `new_oof_gate_keeps_direction_on_block`, `new_kish_formula_max_instead_of_sumsq`, `new_oof_kish_drops_event_weights`, `new_spec_kish_drops_event_weights`, `new_imbalance_warn_drops_ratio_clause`, `new_imbalance_warn_drops_abs15_clause`, `new_lopo_frac_pos_includes_empty`, `new_lopo_median_includes_empty`.
  - *Survived (`2`, test-coverage gaps only — production code verified accurate; `Steer N5`):* `new_oof_gate_applies_to_panel_mode_too` and `new_lopo_max_includes_empty`.

### 4.4 Part A — Fresh-Seed Uneven-Plant Null Calibration, Power Cost & Empty-Plant LOPO (Steers 182 & 191)

1. **`paired_oof_two_way_inference(..., mode="population", alpha=0.05)` Null (`R = 1,000` fresh seeds per shape, nominal `0.025` per sign / `0.05` two-sided):**

| Plant-Size Shape (`G` plants, `B = 80` blocks, `S = 960`) | Mean Kish `N_eff` | Imbalance Warn | `HEAD` False `+` | `HEAD` False `-` | `HEAD` False Any | Old CGM-Only False `+` | Blocked by Plant Flip |
|---|---:|---:|---:|---:|---:|---:|---:|
| `equal` (`G = 24`) | `23.47` | `0.0%` | **`0.010`** | `0.026` | `0.036` | `0.011` | `0.4%` |
| `1/rank` (`G = 24`) | `9.12` | `100.0%` | **`0.019`** | `0.031` | `0.050` | `0.047` | `6.1%` |
| `1/rank^2` (`G = 24`) | `2.48` | `100.0%` | **`0.023`** | `0.022` | `0.045` | `0.208` | `34.2%` |
| `1/rank^3` (`G = 24`) | `1.49` | `100.0%` | **`0.014`** | `0.021` | `0.035` | `0.363` | `66.7%` |
| `1_mega_rest_tiny` (`[954]+[2]*23`) | `1.15` | `100.0%` | **`0.026`** | `0.018` | `0.044` | `0.485` | `89.7%` |
| `2_mega_rest_tiny` (`[478,478]+[2]*22`) | `2.28` | `100.0%` | **`0.020`** | `0.019` | `0.039` | `0.175` | `32.9%` |
| `3_mega_rest_tiny` (`[320]*3+[2]*21`) | `3.40` | `100.0%` | **`0.015`** | `0.018` | `0.033` | `0.101` | `17.9%` |
| `6_large_14_singletons` (`G = 20`) | `6.28` | `100.0%` | **`0.023`** | `0.029` | `0.052` | `0.060` | `7.5%` |
| `1/rank^2 + block_corr` (`σ_blk = 0.5`) | `2.49` | `100.0%` | **`0.030`** | `0.030` | `0.060` | `0.186` | `34.0%` |
| `1_mega + block_corr` (`σ_blk = 0.5`) | `1.15` | `100.0%` | **`0.022`** | `0.025` | `0.047` | `0.509` | `88.3%` |

2. **End-to-End 5-Fold Buffered CV `a7g` (`G = 24, B = 60, S = 6,000`, fresh seeds `77,000,000+`):**
   - **Equal-rival null (`ma = mc = 0.12`, `ta = tc = 0.1`, `R = 300`):**
     - `P(specific, mode="population")` (nominal `0.05`): `0.043` (`equal`), `0.067` (`1/rank`, `20/300`, `SE = 0.013`, warning emitted `100%`), `0.040` (`1/rank^2`), `0.043` (`1/rank^3`), `0.003` (`1_mega`), `0.043` (`2_mega`) — whereas `block_only` (`panel_restricted`) ranges `0.150–0.467` under plant random effects, confirming why `panel_restricted` forbids population extrapolation.
     - `P(paired OOF margin direction == +1)` (nominal `0.025`): **`0.013`** (`equal`), **`0.023`** (`1/rank`), **`0.020`** (`1/rank^2`, old CGM `0.147`), **`0.027`** (`1/rank^3`, old CGM `0.373`), **`0.023`** (`2_mega`, old CGM `0.170`), **`0.037`** (`1_mega`, `11/300`, `SE = 0.011`, old CGM `0.480`).
   - **Pure zero-signal null (`ma = mc = 0.0`, `ta = tc = 0.1`, `R = 300`):** `P(specific) = 0.000`, `P(OOF signed +) = 0.0033` (`1/rank^2`, old CGM `0.073`) and `0.0033` (`1_mega`, old CGM `0.707`).
   - **Power cost (`R = 500` on `paired_oof_two_way_inference`; `R = 200` on `a7g` with `ma = 0.15, mc = 0.05, ta = tc = 0.05`):**
     - `equal` (`Kish = 23.5`): `0.528 -> 0.504` (`mu = 0.08, tau = 0.1`), `0.972 -> 0.966` (`mu = 0.15, tau = 0.1`), `1.000 -> 1.000` (`mu = 0.25`); `a7g`: `P(OOF +) 1.000 -> 1.000`, `P(specific) = 0.970`.
     - `1/rank` (`Kish = 9.1`): `0.500 -> 0.388` (`mu = 0.08`), `0.898 -> 0.870` (`mu = 0.15`), `1.000 -> 1.000` (`mu = 0.25`); `a7g`: `P(OOF +) 0.980 -> 0.955`, `P(specific) = 0.925`.
     - `1/rank^2` (`Kish = 2.48`): `0.844 -> 0.582` (`mu = 0.15`), `0.966 -> 0.916` (`mu = 0.25`); `a7g`: `P(OOF +) 0.925 -> 0.605`, `P(specific) = 0.455` (reflecting true `~2.4`-plant effective sample size once the `20.8%` false-positive inflation is removed).
3. **LOPO with empty plants:** Verified `6` active + `18` empty (`n_plants_informative = 6`, `n_plants_empty = 18`, `n_plants_eff = 6.0`, `fraction_positive = 4/6`), `1` active + `23` empty (`n_plants_informative = 1`, `n_plants_eff = 1.0`, empty-train fold `delta_ll = 0.0`, warning emitted), and `0` active + `24` empty (`n_plants_informative = 0`, `n_plants_eff = 0.0`, `frac_pos/min/median/max = NaN`).

### 4.5 Part C — *S. pombe* `Hermes` Verification Summary

1. **Headline & Cached-Fold Parity:** Every JSON ratio recomputes (`5.203×` OOF `±7.5 bp`; `70.74%` naked log-OR drop vs unmasked [`71.26%` on `OR - 1`, `61.02%` vs `±7.5 bp`]; `3.436×` log-OR ratio at `±10.5 bp` [rounded to `3.5×` in prose]; `19.463×` in-sample `ΔLL/ev` ratio at `±10.5 bp`; `16.663×` `chrIII` frozen-DEV OOS `ΔLL/ev` ratio; `3.644×` pure-IGR and `6.942×` dispensable-ORF in-sample `ΔLL/ev` ratios). Fresh 5-fold buffered CV refits match cached `cv_{cellular,naked}_f{0..4}.npz` `eta1`/`eta2` to **`0.0` (`< 1e-15`)**.
2. **Half-Base `8-bp` `nTnnnnAn` TSD Geometry:** `+` (`[p0, p0+8)`) and `-` (`[p0-7, p0+1)`) TSD windows centre at `tsd_start + 3.5` (`148-bp` window `[tsd_start - 70, tsd_start + 78)`), peaking sharply at offset `0` on both strands (`52.81% / 52.69%` cellular, `47.22% / 47.21%` naked vs `4.25%–7.72%` at `±1`), with `+`/`-` complex-conjugate error `3.47e-17` and `[-7.5, +7.5]` (`cols 66..81`) base-mutation error `0.0`.
3. **Omitted Off-Band Rivals (`Steer N1`) — Exact `simultaneous_specificity_test` Comparison:**

| Arm & Mask | Rival Grid Tested (`period_bp`) | Target `10.3 bp` OOF `ΔLL/ev` | Strongest Rival (`OOF ΔLL/ev`) | Observed Margin | Block Percentile LB | Block Studentized LB | Verdict |
|---|---|---:|---|---:|---:|---:|---|
| **Cellular (`±7.5 bp`, repo)** | `7.0, 8.5, 12.5, 15.0` *(4 hand-picked)* | `+0.001436` | `15.0 bp` (`+0.000395`) | `+0.001041` | `+0.000769` | `+0.000739` | `panel_specific` *(artefact of omitting `11.0 bp`)* |
| **Cellular (`±7.5 bp`, `7–15 bp`)** | `7.0, 8.5, 9.0, 9.5, 11.0, 11.5, 12.5, 15.0` | `+0.001436` | **`11.0 bp` (`+0.001181`)** | `+0.000255` | **`-0.000044`** | **`-0.000107`** | **`panel_period_unresolved` (FAIL)** |
| **Cellular (`±7.5 bp`, incl. `16 bp`)** | `7.0, 8.5, 9.0, 9.5, 11.0, 11.5, 12.5, 15.0, 16.0` | `+0.001436` | **`11.0 bp` (`+0.001181`; `16 bp = +0.001160`)** | `+0.000255` | **`-0.000104`** | **`-0.000159`** | **`panel_period_unresolved` (FAIL)** |
| **Cellular (`±10.5 bp`, `7–15 bp`)** | `9.5, 11.0, 15.0` | `+0.000789` | **`11.0 bp` (`+0.000667`)** | `+0.000123` | **`-0.000112`** | **`-0.000156`** | **`panel_period_unresolved` (FAIL)** |
| **Naked (`±7.5 bp`, incl. `9.5 bp`)** | `7.0, 8.5, 9.5, 12.5, 15.0` | `+0.000276` | **`9.5 bp` (`+0.000545`)** | **`-0.000269`** | `-0.000396` | `-0.000428` | **`panel_period_unresolved` (FAIL)** |

4. **Interaction Dependence & Depth Confounding Checks:**
   - **`50-kb` block clustering (`203` blocks, `15,130` paired tiles):** At `±7.5 bp`, `Z_model = +5.86`, `Z_tile = +6.21` (`DEFF = 0.891`, positive cross-library tile covariance reduces difference variance), **`Z_blk50k = +5.65`** (`DEFF = 1.076`, block sign-flip `p = 0.0005`). At `±10.5 bp`, `Z_model = +7.06`, `Z_tile = +7.47` (`DEFF = 0.893`), **`Z_blk50k = +6.62`** (`DEFF = 1.135`, block sign-flip `p = 0.0005`). Between-library `df = 0` (`n = 1` vs `n = 1`).
   - **Per-tile naked-DNA subsampling to `k_cell` (`263,092 -> 100,207` events):** Subsampled naked-DNA `10.3 bp` conditional `OR` **decreases** from `1.03883` to **`1.02237`** (`±7.5 bp`) and from `1.01496` to **`1.00911`** (`±10.5 bp`), ruling out binary occupancy saturation as an explanation for the smaller naked-DNA `10.3 bp` effect.

---

## 5. Files Read, Partially Read, and Not Read / Not Run

- **Read in Full:**
  - `/tmp/claude-1000/s/540458332330/scratchpad/BRIEF41.md`
  - `CLAUDE.md`, `AGENTS.md`, `ROADMAP.md`
  - `docs/audit/HANDOFF_AUDIT_40.md`, `docs/TOL_EXP_A_STAGE2_BLIND_DECISION.md`
  - `docs/tol_choice_likelihood_spec.md`, `docs/tol_choice_projector_spec.md`
  - `docs/tol_exp_a_neff_governance.md`, `docs/tol_exp_a_opportunity_audit.md`
  - `docs/tol_pombe_hermes_benchmark.md`, `docs/tol_pombe_hermes_benchmark_results.md`
  - `investigations/tree_of_life/choice_lab/{__init__.py, projector.py, likelihood.py, clustered_cv.py}` (plus full `git diff 1721ae8..HEAD -- investigations/tree_of_life/choice_lab/`)
  - `investigations/tree_of_life/{pombe_hermes_adapter.py, pombe_hermes_align_extract.py, pombe_hermes_choice_benchmark.py}`
  - `results/tol_pombe_hermes_choice_benchmark.json`, `results/fig_tol_pombe_hermes_stipulation_s1.png`
  - `docs/audit/pass40_resubmission/a/{mut.py, mut2.py, a5b.py, a7g.py, oofimb.py, lopo.py}`
- **Read in Part:**
  - `AUDIT_STATE.md` (lines 1–126)
  - `docs/audit/AUDIT_LOG.md` (Pass 38 lines 3746–3850; Pass 40 lines 3981–4383)
  - `LAB_NOTEBOOK.md` (Entry 28 `GSE46975` exposure lines & latest Pass-40 entry)
  - `tests/test_choice_likelihood.py` (lines 1450–2006 read directly; full 2,006-line suite executed with and without `-O`) and `tests/test_choice_projector.py` (lines 500–865 read directly; full 865-line suite executed with and without `-O`)
  - `investigations/tree_of_life/exp_a_order4_pipeline.py` (lines 1075–1130, 3085–3170 + all `choice_lab` call sites) and `exp_a_order4_runner.py` (`choice_lab` call-site grep + SHA256/AST-assert check)
  - `investigations/tree_of_life/exp_a_blind_neff_info.py` (lines 1920–1995 + `elig_positions` grep) and `exp_a_blind_opportunity.py` (lines 525–620 + `_tmp_nondev_kmer` grep)
  - `investigations/archive/rotational_origin/stage1_physical_calibration.py` (lines 1–33, 134–245 for Pass-29 `GSE46975` dyad comparison)
- **Not Read / Not Run (Unverified in Track A):**
  - Maize Orders 2–3 calibration/power scripts (`exp_a_order2_null_calibration.py`, `exp_a_order3_power_mde.py`), their AWS JSON summaries, and non-`choice_lab` internals of `exp_a_order4_{pipeline,runner}.py` (assigned to sibling Pass-41 tracks; full 3.6 h calibration sweep prohibited by `BRIEF41.md`).
  - Full `45.9M` (`SRR327340`) and `28.5M` (`SRR836165`) raw SRA-to-`bowtie2` realignment was **not** rerun end-to-end; instead, we verified raw SRA SHA256s, ran a `200,000`-read `vdb-dump` probe per library (`audit_pombe_hermes.py`) to test the `40-nt` cap vs `3'`-linker trim order directly on raw reads, and verified TSD motif alignment + exact `cv_*.npz` fold parity from `hermes_asm294v2_sites.npz`. *(Inference: extrapolating the `0.665%` `1–4 nt` partial-linker rate in `SRR836165` beyond the first `200,000` reads assumes uniform library composition across spots.)*
  - On *S. pombe* Hermes OOF CV, we fitted the informative omitted off-band rivals (`9.0, 9.5, 11.0, 11.5, 16.0 bp` on `±7.5 bp`; `9.5, 11.0, 15.0, 16.0 bp` on `±10.5 bp`) rather than all `76` live frequencies of `build_competitor_grid()`; because adding a rival can only *increase* `max_{f in rivals} gain(f)` and *decrease* the simultaneous lower bound, `11.0 bp` alone already suffices mathematically to prove `passes_specificity == False` (`panel_period_unresolved`) on the full 76-rival grid.
  - Zero Maize observed/held-out event files (`DEV`, `VAL_DEV`, `VAULT_FINAL`) were opened (`BRIEF41.md` blinding rule).
