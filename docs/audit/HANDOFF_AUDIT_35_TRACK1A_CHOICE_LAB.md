# External Audit Handoff — `AUDIT 35`: Tree-of-Life Track 1A (`choice_lab` Core Method Lab)

> **Scope: Standalone mathematical & statistical library (`choice_lab`) only — ZERO cohort outcome reads, ZERO real-data fits, ZERO engine/split modifications.**
> *Read-only external audit by **Claude Opus 5.6** requested prior to Wave 2 confirmatory sizing depending on `choice_lab`.*

- **Frozen Track 1A Code Commit (`TRACK1A_CODE_COMMIT`):** **`d5e3218b767ced15efce744cbd134de79935eeab`** (`d5e3218`, parent `28ef624`; pushed to `origin/main`)
- **Untouched Frozen Assets & Seals:** `git diff --stat 28ef624..d5e3218 -- rust weft_phase splits` is **empty** (`rust/`, `weft_phase/`, `splits/`, `splits/TOL_STAGE0_LOCK.json`, Track 1B/1C files, and all existing tracked files untouched). Frozen binary `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` SHA256 = **`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`** (byte-identical).
- **Reproducible Verification Command (`36/36 OK`, `python3 -O`, `0` AST `assert`s in library code):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=rust/corduroy-py/python:. \
    /home/oliver/mamba/envs/analysis/bin/python3 -O -m unittest tests/test_choice_projector.py tests/test_choice_likelihood.py
  ```

---

## 1. Track 1A Deliverables (`core_method_synthesis.md` §2A–§2C, §3)

1. **Step-Axis Masked GLS Projector (`investigations/tree_of_life/choice_lab/projector.py`, `docs/tol_choice_projector_spec.md` — §2A):**
   - Native dinucleotide step axis (`is_half=False`: `147 bp -> 146` half-integer steps `[-72.5..+72.5]`; `is_half=True`: `148 bp -> 147` integer steps `[-73..+73]`), eliminating the Stage-1 `[1,2,1]/4` base-averaging proxy across `WW-SS`, `TA-AT`, `YR-RY`, and mononucleotide `W-S`.
   - Strict step-touching motif exclusion (`[-7,+7] -> 130`, `[-8,+8] -> 128`, `[-10,+10] -> 124` valid steps) and out-of-contig/non-`ACGT` edge cropping; cropped positive principal Slepian taper (`NW=1.0, K=1`, symmetrized to exact even parity); FWL QR (2-pass re-orthogonalization) + full-design thin SVD rank/condition check (`cond <= 4.44` across all 91 frequencies).
   - Dedicated Nyquist `P = 2.0 bp` (`f = 0.5 bp^-1`) 1-column `(-1)^i` handler (`rank = 4`, `cond = 4.28` odd on half-integer steps / `4.29` even on integer steps).
   - Prespecified `F0_TARGET = 1/10.3` (`-8.243e-5 bp^-1` vs frozen `corduroy` bin 6) + **91-frequency** gap-free competitor grid (`[10.0,10.6]`, `[7.5,9.0]`, `[11.5,13.5]`, previously omitted gaps `[9.0,10.0]` & `[10.6,11.5]`, coding `{2,3,6,9}`, comb `{10,15,30}`), unoriented `1-df` vs oriented `2-df` extractors, ambiguous-offset expectation propagation, and vectorized `BatchProjector` (`5,000 x 91` in `26.93 ms` on 1 thread).
2. **Exact Conditional Site-Choice Likelihood & Fit-Null-Once `W`-Metric Scanner (`investigations/tree_of_life/choice_lab/likelihood.py`, `docs/tol_choice_likelihood_spec.md` — §2B):**
   - Shift-invariant log-space DP with complement folding (`O(m * min(k, m-k))`) for exact conditional independent Bernoulli subset likelihood; skips uninformative `k=0`/`k=m` (`informative=False`, `loglik=0.0`); exact reverse-mode inclusion probabilities `pi_j` and forward-over-reverse matrix-free `W_s @ Z` (zero `m x m` allocation; `m=500, k=5, d=10` in `~8–9 ms`, `~100 MB` peak RSS), plus conditional multinomial comparator and damped Newton/L-BFGS penalized MLE.
   - `FitNullOnceScanner`: rank-checked `W`-metric SVD orthogonalization, exact multivariate least retained information fraction `lambda_min(I_zz^{-1/2} I_res I_zz^{-1/2})`, hard `ValueError` on altered support/weights/offsets or `term_type="interaction"` (requiring per-frequency main-effect refit via `scan_interaction_with_per_freq_main_effect`), boundary score-vs-refit check, and actual-fit-only OR/`Delta_LL` reporting.
3. **3-Model Buffered-Region Blocked-CV, Two-Way Clustering & Honest Simultaneous Specificity (`investigations/tree_of_life/choice_lab/clustered_cv.py` — §2C, §3):**
   - Contiguous buffered block folds holding shared `block_id` across plants and `linkage_id` paralogs together with `|coord_train - coord_val| > buffer_bp`, plus LOPO stability; strictly in-fold standardization & inner-CV ridge selection; `Model 3` hard-forbids `l2_pos <= 0` and joint saturated positional + harmonic fits; reports paired OOF `Delta_LL`/event, conditional OR per within-set SD, and multi-site expected & tie-aware top-`k` extra hits per `1,000` events.
   - Hard `ValueError` for `< 20` groups unless `mode="panel_restricted"` (zero silent fallback); two-way CGM sandwich `V_2way_raw = V_plant + V_block - V_cell` reports raw eigenvalues verbatim without silent clipping; independent single-axis block/plant sign-flip (exact `2^(C-1)` for `C <= 12`) & block bootstrap (zero `s_g * s_b` product wild flips); joint signed confidence regions refuse direction (`direction=None`) whenever `0` is inside or covariance is non-PD; `simultaneous_specificity_test` re-selects the strongest off-band rival inside **every** shared resample.

---

## 2. Clean-Context Internal Review Fixes (`verify-core` -> `choice-lik`)

Independent clean-context Neon audit (`verify-core`, board `#63`, `#68`) verified `choice-proj` (`0` bugs, independent brute-force `lstsq` parity `<= 6.11e-16` across all 91 frequencies) and caught **2 edge-case bugs** in `choice-lik`, both fixed (`#67`) and regression-tested (`21 -> 23` likelihood tests; `36/36` total):
1. **Multinomial `k_s == m_s` wrongly dropped in `within_set_sd`:** `within_set_sd` previously skipped `k_s == m_s` unconditionally, dropping informative repeated-count multinomial sets (e.g., `y = [2, 1, 0]`) and causing `InFoldStandardizer`/`fit_effect_from_model` to zero features (`OR = 1.0`). Fixed by adding `family: str = "bernoulli"` to `within_set_sd` (skipping `k_s == m_s` only when `family == "bernoulli"`) and propagating `family` across all callers (`test_multinomial_k_equals_m_within_set_sd_and_standardizer`).
2. **Uninformative `k == m` sets leaking into `tot_k` in OOF inference & specificity:** `ThreeModelCVResult.k_per_set` retained raw `k_all` (`k_all[s] == m > 0` on uninformative Bernoulli sets), which could inflate `tot_k` when passed to `paired_oof_two_way_inference` or `simultaneous_specificity_test`. Fixed by exposing `k_informative_per_set = np.where(inf1, k_all, 0)` on `ThreeModelCVResult` and adding `informative_mask: Optional[np.ndarray] = None` to zero uninformative sets in numerator and `tot_k` (`< 1e-14` parity with `cv.delta_ll_per_event_m2_vs_m1`, verified by `test_uninformative_km_set_excluded_from_tot_k_in_oof_and_specificity`).

---

## 3. Claims-to-Artifacts Ledger

| Claim / Verified Metric | Artifact Path(s) | Exact Test(s) |
|---|---|---|
| Full `-O` suite (`36/36 OK`) & `0` AST `assert`s in `choice_lab/` | `investigations/tree_of_life/choice_lab/*.py`; `tests/test_choice_*.py` | `test_runtime_guards_active_under_python_dash_O` + full `unittest -O` run |
| Step-axis geometry, channels, step-touching exclusion (`130`/`128`/`124`) | `choice_lab/projector.py`; `docs/tol_choice_projector_spec.md` §1–2 | `test_integer_and_half_step_indexing`, `test_step_touching_mask_counts_and_channel_identities` |
| Protected-base mutation invariance (`0.0`), RC conjugacy (`1.76e-16`), edge crop | `choice_lab/projector.py`; `docs/tol_choice_projector_spec.md` §5.2 | `test_protected_base_mutation_invariance_under_1e15`, `test_strand_reverse_complement_conjugacy`, `test_reversed_asymmetric_masks_and_edge_cropping` |
| Quadratic null (`6.85e-16`), sinusoid recovery (`5.79e-15`), Nyquist `P=2.0 bp` (`rank=4`, `cond=4.28/4.29`) | `choice_lab/projector.py`; `docs/tol_choice_projector_spec.md` §3.3, §5.1–5.2 | `test_pure_quadratic_null_under_1e14`, `test_pure_sinusoid_and_impulse_phase_recovery`, `test_nyquist_2bp_non_singularity_and_parity` |
| Frozen `corduroy` operator parity (`6.06e-16` int `M=5`, `2.39e-16` half `M=6`, `4.93e-15` batch), 91-freq grid, `BatchProjector` (`26.93 ms`) | `choice_lab/projector.py`; `docs/tol_choice_projector_spec.md` §4, §5.2–5.3 | `test_corduroy_numerical_parity_where_masks_coincide`, `test_competitor_grid_coverage_and_categories`, `test_batch_projector_parity_and_extractors`, `test_ambiguous_offsets_linearity_and_strand_symmetry` |
| Exact DP vs exhaustive `comb(m,k)` (`loglik 3.55e-15`, `pi 1.11e-15`, `W_s@Z 8.88e-16`), `k=0/m` skip, `k=1` softmax, matrix-free `m=500,k=5,d=10` | `choice_lab/likelihood.py`; `docs/tol_choice_likelihood_spec.md` §1, §5 | `test_exhaustive_parity_small_and_complement_sets`, `test_uninformative_sets_k0_and_km`, `test_k1_exact_softmax_and_multinomial_parity`, `test_shift_invariance_and_extreme_dynamic_range`, `test_large_set_matrix_free_operator`, `test_multinomial_repeated_counts_and_bernoulli_divergence_at_k_gt_1` |
| `W`-metric orthogonality (`2.41e-14`, `lambda_min=0.8989`), safeguards, boundary score-vs-refit (`score=4.0581` vs `LRT=4.0669`, `abs_p_diff=0.000229`, fit OR `1.19414`) | `choice_lab/likelihood.py`; `docs/tol_choice_likelihood_spec.md` §2, §5 | `test_w_orthogonalization_retained_info_and_safeguards`, `test_score_vs_refit_benchmark_near_decision_boundary`, `test_newton_vs_lbfgs_and_finite_diff_gradient_hessian`, `test_rank_deficient_and_constant_within_set_columns` |
| Buffered block+paralog CV, `Model 3` guards, LOPO, multi-site hits, `<20` group hard error, raw `V_2way` (`-501.253` checkerboard), joint regions, in-resample rival re-selection | `choice_lab/clustered_cv.py`; `docs/tol_choice_likelihood_spec.md` §3–5 | `test_buffered_block_fold_invariants_and_zero_leakage`, `test_model3_guards_forbid_unpenalized_or_joint_harmonic_pos_basis`, `test_three_model_cv_signal_vs_null_and_lopo_stability`, `test_scan_grid_and_2df_three_model_cv`, `test_multisite_hit_counts_tie_handling`, `test_less_than_20_groups_hard_error_and_panel_restricted_mode`, `test_two_way_sandwich_raw_eigenvalues_no_silent_clipping`, `test_independent_sign_flip_exact_enumeration_and_hotspot_calibration`, `test_joint_signed_confidence_regions_1d_and_2d`, `test_paired_oof_two_way_inference_end_to_end`, `test_simultaneous_specificity_reselects_rival_in_every_resample` |
| Clean-context `#63` bug fixes (multinomial `k==m`; uninformative `k==m` excluded from `tot_k`) | `choice_lab/likelihood.py`, `choice_lab/clustered_cv.py` | `test_multinomial_k_equals_m_within_set_sd_and_standardizer`, `test_uninformative_km_set_excluded_from_tot_k_in_oof_and_specificity` |

### Committed Track 1A File Manifest (`d5e3218b767ced15efce744cbd134de79935eeab`, 8 new files, `7,026` LOC)

| SHA256 (verified programmatically) | Lines | Path |
|---|---:|---|
| `c8551b4182587f8672ae24cceb30e1d76a75752e149eefe8ada5a13e884f7ae6` | `1` | `investigations/tree_of_life/choice_lab/__init__.py` |
| `1e7eb605fb82c8f4f71a4561d1a64c8179327fdacbe4467ef3f24834def19f79` | `1,399` | `investigations/tree_of_life/choice_lab/projector.py` |
| `154f7fe1533b055b0b504f9bc2b1f85d6927b7ed971467222bab9cebd8ec7d6a` | `1,590` | `investigations/tree_of_life/choice_lab/likelihood.py` |
| `cd961140b161395470900581907971283b004dc35779bd6e5180178247791cbd` | `1,903` | `investigations/tree_of_life/choice_lab/clustered_cv.py` |
| `d758b6f4328609fd0bec4782d04affd895768d3abb6461b2fc56a5d905d5a04f` | `756` | `tests/test_choice_projector.py` |
| `848bba1b54296fe6aa25c44681d242d2e530ede478c465d99c25f74c4a27716f` | `1,123` | `tests/test_choice_likelihood.py` |
| `eb5bd68f606e110dc61941fb9cd1092769064f245dce61d3a49abcc0334f66c5` | `149` | `docs/tol_choice_projector_spec.md` |
| `4f1a15ccfad39879bdf561010ac9415b4e512c01094e789c6d4c4a91bdc37e65` | `105` | `docs/tol_choice_likelihood_spec.md` |

---

## 4. Copy-Paste Audit Prompt for Claude Opus 5.6

```text
Please perform a read-only external audit of Track 1A (choice_lab) at frozen commit d5e3218b767ced15efce744cbd134de79935eeab (docs/audit/HANDOFF_AUDIT_35_TRACK1A_CHOICE_LAB.md) before Wave 2 uses it for confirmatory sizing.
Inspect the 8 committed files (projector.py, likelihood.py, clustered_cv.py, __init__.py, tests/test_choice_*.py, docs/tol_choice_*_spec.md) and confirm rust/, weft_phase/, splits/, and corduroy _core...so (SHA256 68a1a948...) are untouched.
Audit against core_method_synthesis.md §§2A-2C & §3: exact step-axis WLS/Nyquist/corduroy parity (0.0 motif invariance, 6.06e-16/2.39e-16 parity), shift-invariant conditional Bernoulli DP & matrix-free W_s@Z (3.55e-15 exhaustive parity),
Fit-Null-Once W-metric scanner safeguards (2.41e-14 orth, per-freq interaction refit, boundary abs_p_diff=0.000229), buffered 3-model CV & Model 3 guards, and two-way/specificity inference (raw V_2way -501.253, <20 group error, in-resample rival re-selection).
Verify the two #63 edge-case fixes (multinomial k==m within_set_sd; uninformative k==m excluded from tot_k), confirm 36/36 -O tests pass with 0 AST asserts, and tag any findings [BLOCKING] or [WORDING].
```
