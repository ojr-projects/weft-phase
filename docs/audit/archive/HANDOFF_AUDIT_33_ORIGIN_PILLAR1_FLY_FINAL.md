# External Audit Handoff — `AUDIT 33`: Pillar 1 Blinded *Drosophila* Feasibility — Final Run (`WORTH DESIGNING`)

> **Verdict: `WORTH DESIGNING` (`failed_limits = []`, zero real tip outcomes read).**
> *All four pre-registered feasibility rules passed on Tree C (`tip=droSim1`). This says **nothing** about whether the biological effect exists.*
> *(Prior Early Close `55650f9` / Handoff 32 is **withdrawn and superseded** under Pass 33 Steer 129; its files are preserved verbatim on disk and Handoff 32 carries a `SUPERSEDED` banner retracting `"not a parser bug"`.)*

- **`FREEZE_V3` Commit (Steers 129–130 + C solver review fixes; ZERO counts run):** **`d0457b805b1edb75387c8a199c05a3bc4e30875f`** (`d0457b8`, pushed to `origin/main` before `--mode count-and-simulate`)
- **`RESULT` Commit (single final run on `d0457b8` + regenerated plot + report):** **`655a06370269b4e8d965a81b9e7eeec342c4f71f`** (`655a063`, pushed to `origin/main`; zero code changes between `d0457b8` and `655a063`)
- **Governance & Seals:** `splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY` (`val_dev_sealed = true`, `vault_final_sealed = true`). Same 8 authorised species only; zero multi-species archives, forbidden fly clades, `esal`, `scer`, `Conringia`, `Iljinskaea`, `VAL_DEV`, `VAULT_FINAL`, `chr18`, or `chr20`. `git diff --stat 9a10ada..HEAD -- weft_phase rust splits manuscript` is **empty**.

---

## 1. Pass 33 Corrections Applied (`d0457b8`) & Pre-Freeze Review (`2aeec0fb`)

- **Steer 129 (base-level overlap fix):** Two-pass `parse_axt_project_to_dm6` reads ALL blocks across ALL target chromosomes (incl. `chr4/chrY/chrUn_*`), derives exact minus-strand `qChromSize` from `.net` bounds (`0` missing, `0` conflicts across all 7 species), converts both strands to 0-based forward coordinates, and removes **only** target bases aligned to multi-covered query bases.
- **Steer 130 (inversion rule — decided by O.J.R. after seeing Pass 33 counts):** Keeps uniquely matched interiors of nested `inv` and top-level `-` fills; masks `±1 kb` around every inversion breakpoint in a separate `inv_bp_excl` array so nested fills cannot unmask breakpoints; still excludes `nonSyn` and `dup`.
- **Clean-Context Internal Review (`2aeec0fb-2324-4ac3-8cbd-d1dccf7b2ffd`, incl. C solver):**
  - **[MEDIUM-HIGH — FIXED]** Removed damping loop from final post-convergence covariance Cholesky in `_fly_clogit_fast.c` (singular/unidentifiable fits now fail explicitly with `rc = -7` instead of silently shrinking `b0`/`b1`) + added explicit `G == 0 -> rc = -7` guard.
  - **[LOW — FIXED]** Tracked `prev_damp` in Newton loop so LM attempts apply exact `1e-4, 1e-3, ..., 10.0`.
  - Also logged pre-widening `sum_a`/`sum_b` inside `cal_info` (widening did not trigger).
  - Verified clean: Steer 129/130 exact coordinate math, `QuarantinedTipSeq`/`SimulatedChoices` blinding (zero `assert`s), CoW `fork` sharing, widening & 4 verdict rules. `gcc -Wall -Wextra` **0 warnings**; `python -O --mode self-test` **10/10 PASS** (incl. new Test 8 base-level overlap + `chr4` `-` strand and Test 9 inv interior / 1 kb buffer / 64-freq RC `M_sj` invariance `max_err = 5.00e-16`).

---

## 2. Claims-to-Artifacts Ledger

| Check / Claim | Old (`55650f9`, Superseded) | New (`655a063`, Final) | Notes / Evidence |
| --- | --- | --- | --- |
| **Blinding, Parity & Compute** | `tip_outcomes_read = false`; `mm = 0`; `41.0s` | `tip_outcomes_read = false`; `mm = 0`, `t_ov = 0` on all 7 species; `2,494.0s` (`41m34s`), peak RSS `4.543 GB` | `results/origin_p1_fly_feasibility.json` (`25` data hashes inside) |
| **Tree A (`dm6`, auto)** | `130/113` (`51.97/47.44`) | `320/315` (`147.18/142.06`, `261` blocks) | `< 400`; `chrX` separate: intron `0.98/0.27`, ig `0.17/0.00` |
| **Tree B (`droEre2`, auto)** | `145/126` (`75.77/68.56`) | `286/281` (`151.03/150.60`, `258` blocks) | `< 400`; `chrX` separate: intron `2.01/0.39`, ig `0.00/0.25` |
| **Tree C (`droSim1`, auto — primary)** | `1,437/1,377` (`333.09/326.64`) | **`3,622/3,616` (`904.73/919.58`, `878` blocks, `max\|post_smd\| = 0.0065`)** | **`≥ 400` PASS** (`win147 = 0.1023`, `exp_hits = 2,262.68`, `935,514` opts, `0` dropped; Pass 33 ~`912/927` w/o 1 kb buffer); `chrX` separate: intron `19.80/24.25`, ig `5.95/6.42` |
| **Rule 1a: `a_null` (`1,000` draws, `nc=0`)** | skipped | interval FPR **`0.057`** `[0.0435, 0.0732]` (det `0.012`) | **PASS** (`lo 0.0435 <= 0.05`; `z_crit = 1.96`, not widened) |
| **Rule 1b: `b_eq_maint_040` (`1,000`, `nc=0`)** | skipped | interval FPR **`0.053`** `[0.0399, 0.0688]` (det `0.018`) | **PASS** (`lo 0.0399 <= 0.05`) |
| **Rule 2: `c_true_020` (`400`, `nc=0`)** | skipped | det **`0.850`** `[0.8112, 0.8835]` (`med R_nb = 4.365`) | **PASS** (`lo 0.8112 >= 0.80`; info: `0.10 → 0.330`, `0.40 → 1.000`) |
| **Rule 3: `e_blockvar_020` (`200`, `nc=0`)** | skipped | det **`0.855`** `[0.7984, 0.9007]` (`med R_nb = 4.190`) | **PASS** (`0.855 >= 0.70`) |
| **Rule 4: `d_false_8p0 / 11p5` (`200` ea, `nc=0`)** | skipped | det **`0.000`** `[0.0000, 0.0183]` both (`R_nb = 0.029 / 0.077`) | **PASS** (`hi 0.0183 <= 0.05` both) |

---

## 3. Required Limits (Steer 132) & Next Prerequisites (NOT Started)

1. **Inversion rule timing:** Decided by O.J.R. **after** seeing the Pass 33 counts.
2. **Parser-bug correction:** Handoff 32's *"not a parser bug"* statement is retracted (whole-block query-overlap bug fixed under Steer 129).
3. **`droSim1` assembly & polymorphism (Steer 132(i)):** Older, lower-quality assembly; sequencing errors can mimic tip substitutions, and a single genome cannot separate fixed substitutions from polymorphism.
4. **Polarization mismatch (Steer 132(ii)):** Pooled tip rates require outside species agreement (`W1 == W2 == out1 == out2`), whereas scored later options require only `W1 == W2`.
5. **Exposure & scope:** All 8 species are now `DEV`; `dm6` reference bias affects Tree A; claim is strictly sequence order `Q_f` (not histone-facing direction); NCBI Release 6 GFF had `n_gff_regulatory = 0`.
6. **Prerequisites for a real test (NOT started):** Frozen pre-registered design addressing `droSim1` errors/polymorphism and polarization mismatch; external audit of that design; untouched *Drosophila* group for replication.

---

## 4. Verified SHA256 Ledger & Figure Inspection

- **Figure (`Steer 132(iv)` fixed — legend below Panel B, clear of `400` line):** [`results/fig_origin_p1_fly_feasibility.png`](../../results/fig_origin_p1_fly_feasibility.png)

| SHA256 (verified programmatically) | Path |
| --- | --- |
| `d7e0f89c98f1de4d33ae597d66dcdcc0e254bc433dfa0ad90b69d1014e4b7631` | `investigations/rotational_origin/stage2_p1_fly_feasibility.py` |
| `4eec6c9a8bd8b28953a7579b07b44c5cc72069d9c5f4b949844175d944a74c1d` | `investigations/rotational_origin/_fly_clogit_fast.c` |
| `958b67d151397af2cb70ce879e1d30bb09b44be3970a3420a10bc94101a66c2d` | `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md` |
| `9e57a2af9a2ee52b5d4c35deb3b22c7ba95f4e2d9b9434a1702d78508685dd00` | `results/origin_p1_fly_feasibility.json` |
| `0044258d80eabac4bbc70931d161dca9f658ff4ac2cb6c11387107e99ee82f28` | `results/fig_origin_p1_fly_feasibility.png` |
| `5b0c379bc713e201fa73c6320d3f03cdb132244201d3f32fcf73f18a00a5e1c6` | `results/origin_p1_fly_feasibility_superseded_55650f9.json` |
| `e8ae77fb0d2ef8c4150c6fbabeb9eed9960a29ac2578f26d11467f1505357403` | `results/fig_origin_p1_fly_feasibility_superseded_55650f9.png` |

---

## 5. Copy-Paste Prompt for Claude Fable

```text
Please audit the final Pillar 1 blinded Drosophila feasibility run (docs/audit/HANDOFF_AUDIT_33_ORIGIN_PILLAR1_FLY_FINAL.md):
FREEZE_V3 = d0457b805b1edb75387c8a199c05a3bc4e30875f (Steers 129-130 + C solver review fixes; 10/10 -O self-tests; ZERO counts run),
RESULT = 655a06370269b4e8d965a81b9e7eeec342c4f71f (WORTH DESIGNING: Tree C N_eff_hit 904.73/919.58, all 4 rules pass, nc=0, widening off).
Verify Steers 129-132 (base-level both-strand overlap, inv interiors w/ 1 kb buffer, post-count disclosure, droSim1 & polarization limits,
retracted "not a parser bug", figure legend clear), _fly_clogit_fast.c fixes, blinding/seals, and preserved 55650f9 files.
```
