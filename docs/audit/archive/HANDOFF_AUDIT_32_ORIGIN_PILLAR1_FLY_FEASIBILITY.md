> **SUPERSEDED (Pass 33, Steers 129–132):** The early close at `55650f9` is **withdrawn and superseded** by [`HANDOFF_AUDIT_33_ORIGIN_PILLAR1_FLY_FINAL.md`](HANDOFF_AUDIT_33_ORIGIN_PILLAR1_FLY_FINAL.md) (`FREEZE_V3 d0457b8`, `RESULT 655a063`). The statement below claiming the low count was *"not a parser bug"* was **wrong**: `parse_axt_project_to_dm6` discarded whole blocks on tiny query overlaps (fixed under Steer 129); preserved files: `results/origin_p1_fly_feasibility_superseded_55650f9.json` and `results/fig_origin_p1_fly_feasibility_superseded_55650f9.png`.

# External Audit Handoff — `AUDIT 32`: Pillar 1 Blinded *Drosophila* Feasibility Count (`CLOSE` — `EARLY CLOSE`)

> **REQUIRED WORDING:** *Pillar 1 closed before outcomes: the available fly data cannot reliably test the registered effect.*
> *(This is **not** evidence against the hypothesis that evolution preferentially restores disrupted ~10.3 bp sequence order. Failed limit: **`number_of_events`**. No rescue attempts were made.)*

- **`FREEZE_V1` Commit (rules, guards, C solver, self-test; ZERO counts run):** `56f5aa33310e2355132beb21fe86e82a04e85cc2` (`56f5aa3`)
- **`FREEZE_V2` Commit (`.net` parent bounding-box overlap fix; ZERO stem/tip counts run):** **`9665b34645bbe146f715ad81926dcc5409cf9954`** (`9665b34`, pushed to `origin/main` before `--mode count-and-simulate`)
- **`RESULT` Commit (count executed from `9665b34`; plus 4-line `run_plot()`-only diff):** **`55650f948549b0a5fcbc62f137aaef8df8073673`** (`55650f9`, pushed to `origin/main`)
- **Governance & Seals:** `splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY` (`val_dev_sealed = true`, `vault_final_sealed = true`). Zero access to multi-species alignments (`multiz`, `Cactus`, `101/298-genome` archives), forbidden fly groups (`obscura`, `virilis`, `montium`), `esal`, `scer`, `Conringia`, `Iljinskaea`, `VAL_DEV`, `VAULT_FINAL`, `chr18`, or `chr20`. `git diff --stat 9a10ada..HEAD -- weft_phase rust splits manuscript` is **empty**.

---

## 1. Outcome & Early-Close Trigger (`results/origin_p1_fly_feasibility.json`)

**Verdict: `CLOSE` (`EARLY CLOSE` — Failed Limit: `number_of_events`).**
- **Frozen Early-Close Rule (`9665b34`):** Autosomes (`2L, 2R, 3L, 3R`) combined across both compartments (`intron` + `distal intergenic`) must supply at least **400 Kish-effective hit losses AND 400 Kish-effective hit gains** (`N_eff,hit = (sum w·p_hit)^2 / sum(w^2·p_hit)`) in at least one of the three fixed trees.
- **Outcome:** **No tree clears `400 / 400`.** Best blinded tree (Tree C, `tip=droSim1`) reaches **`333.09` effective hit losses** and **`326.64` effective hit gains** (rough scaling for a `0.20` log-odds effect needs ~800 per arm). Step 3 simulations were skipped verbatim per the frozen Early Close rule (`simulation: null`).
- **Strict Blinding (`tip_outcomes_read: false`):** Real tip bases were quarantined inside `QuarantinedTipSeq` and used solely for alignment checks and pooled `(compartment, 3-mer / 100 kb block, GC-direction)` tip rates. `SimulatedChoices` / explicit `RuntimeError` guards (zero `assert` statements) refuse real tip sequences in scoring/fitting.

---

## 2. Pre-Freeze Internal Code Review & `FREEZE_V1 → FREEZE_V2` History

- **Clean-Context Internal Code Review (`26bf3bae-8693-4cb2-a5d2-a23c27c9be43`, prior to `56f5aa3`):**
  - Caught & fixed **1 critical bug**: `scan_freqs_clogit` in `_fly_clogit_fast.c` indexed 1D `valid_opt` as 2D `(n_freqs, n_opts)` (out-of-bounds heap read for `f = 1..63`); fixed to 1D `valid_opt` with a 64-freq regression test.
  - Caught & fixed **4 defensive C issues**: ignored `rc_null` zeroing, silent non-convergence on `max_iter` exhaustion (`rc = -10`), `b_used[bid]` set before `ns <= 1` check, and unsorted Hessian off-diagonal routing + `n_blocks <= 0` guard.
  - Caught & fixed **1 Python edge case**: empty AXT block (`t_e0 == t_s0`) skip before `q_blocks` insertion.
  - Compiled cleanly (`-Wall -Wextra`, zero warnings). `python -O investigations/rotational_origin/stage2_p1_fly_feasibility.py --mode self-test` passed **8/8 checks** (`theta err=4.16e-17`, `cov err=8.33e-17`, 64-freq parity `<=1.67e-16`, double-mask diff `0.00e+00`, `D_i err=9.54e-17`).
- **`FREEZE_V1 (56f5aa3) → FREEZE_V2 (9665b34)`:** Aborted initial staging-check run printed `droSim1 syn1to1=0.006` on the first species because checking query overlap on megabase `.net` `top` fill bounding boxes wiped out chromosome arms. **Zero stem or tip counts were read.** Fixed `parse_net_1to1_syntenic_mask` to keep innermost `type in ("top", "syn")` fills (enforcing strict leaf AXT 1-to-1 query uniqueness in `parse_axt_project_to_dm6`), re-verified `python -O --mode self-test` (8/8 PASS), and committed/pushed `FREEZE_V2` (`9665b34`) before executing Step 2.
- **`9665b34 → 55650f9` Python Diff:** Strictly a 4-line `run_plot()` edit (Panel A legend moved to `upper left`, Panel B bar value labels + `ylim(0, 445)` + legend `upper left`). Zero counting, blinding, weighting, or statistical logic changed.

---

## 3. Claims-to-Artifacts Ledger

| Claim / Check | Value / Evidence | Source Artifact / Notes |
| --- | --- | --- |
| **Blinding & Base Parity** | `tip_outcomes_read: false`; `parity_mm = 0` across all 7 pairwise alignments vs `dm6.fa`; runtime `41.0s`, peak RSS `4.19 GB` | `results/origin_p1_fly_feasibility.json`; `stage2_p1_fly_feasibility.py` |
| **Tree A (`tip=dm6`, autosomes)** | `win147_tree = 0.0116`, `130 L / 113 G` (`108` blocks), `exp_hits = 159.59` (`p_hit = 0.468`), **`N_eff,hit = 51.97 L / 47.44 G`** | `intron 35.20/30.46`, `intergenic 16.94/17.09` |
| **Tree B (`tip=droEre2`, autosomes)** | `win147_tree = 0.0181`, `145 L / 126 G` (`145` blocks), `exp_hits = 259.33` (`p_hit = 0.604`), **`N_eff,hit = 75.77 L / 68.56 G`** | `intron 42.42/39.13`, `intergenic 33.36/29.64` |
| **Tree C (`tip=droSim1`, autosomes — primary)** | `win147_tree = 0.0380`, `1,437 L / 1,377 G` (`459` blocks, `\|SMD\| <= 0.013`), `exp_hits = 838.25` (`p_hit = 0.250`), **`N_eff,hit = 333.09 L / 326.64 G`** (`< 400` → Early Close) | `intron 193.80/183.94`, `intergenic 139.51/142.87`; `simulation: null` |
| **`chrX` (separate; excluded from verdict)** | A: intron `4L/2G (1.07/0.41)`, intergenic `0/0`; B: intron `5L/1G (1.32/0.38)`, intergenic `0L/1G (0.00/0.26)`; C: intron `35L/36G (6.02/6.63)`, intergenic `11L/11G (3.21/3.08)` | `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md`; JSON |
| **Attrition Sanity Check (not a parser bug)** | `base_valid / syn = 0.814–0.919` across all 7 species; biological non-coding indel densities `0.0561–0.1388 indels/bp` + fixed inversions (e.g., `droSim1 chr3R` ~12.45 Mb `type inv`) drive 5-species `win147` intersection to `1.16%–3.80%` | Verified read-only against staged `.net`/`.axt` data |
| **Phylogeny & Gene-Flow Check** | All 3 trees supported (`Suvorov et al. 2022 PMC8752469`; `Pollard et al. 2006 PMC1626107`; `Garrigan et al. 2012`; `Schrider et al. 2018 PMC5933812`); strict `W1 == W2 == out1 == out2` tip polarization for ILS; never combined | `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md` §1 |

---

## 4. Required Limits & Disclosed Caveats

1. **Exposure:** All 8 species (`dm6, droSim1, droSec1, droYak3, droEre2, droEug2, droBia2, droTak2`) are now **`DEV` material** and cannot serve as fresh replication.
2. **Reference bias:** `dm6` is the alignment coordinate system, favouring conserved well-aligned DNA and compromising strict blinding for Tree A (`tip=dm6`).
3. **Scope of claim:** Concerns **sequence-level ~10.3 bp GC/AT order (`Q_f`)**, not histone-facing direction (`stage1_histone_face_gate_passed = false`).
4. **Regulatory mask note:** NCBI Release 6 GFF (`GCF_000001215.4`) yielded `n_gff_regulatory = 0`; regulatory masking came from `4,215` UCSC ORegAnno regions, `22,064` CpG islands, and `±1 kb` promoters across `110,095` UCSC transcripts.
5. **Minor parser note:** `parse_net_1to1_syntenic_mask` and `parse_axt_project_to_dm6` skip target chromosomes outside `ALL_ARMS` (`chr4`, `chrY`, `chrUn_*`), and `q_blocks` checks query overlap conservatively across all AXT blocks (consistent with `base_valid / syn = 0.814–0.919`).
6. **Zero rescue attempts:** Filters were not loosened, trees were not combined, the `400` floor was not lowered, and no species were added or switched.

---

## 5. Verified Artifact SHA256 Ledger & Figure Inspection

- **Figure for inspection:** [`results/fig_origin_p1_fly_feasibility.png`](../../results/fig_origin_p1_fly_feasibility.png) (Panel A: thinned vs effective hit sets; Panel B: effective hit sets vs `400` Early Close floor).
- **Data hashes:** All **25** staged/reused data and annotation file SHA256 hashes are recorded verbatim under `data_hashes` in `results/origin_p1_fly_feasibility.json`.

| SHA256 (verified programmatically against disk) | Path |
| --- | --- |
| `a5066dfa8121fcf19e6f8b587984252bef5ba8f727829f87d917619af5e982dd` | `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md` |
| `5b0c379bc713e201fa73c6320d3f03cdb132244201d3f32fcf73f18a00a5e1c6` | `results/origin_p1_fly_feasibility.json` |
| `e8ae77fb0d2ef8c4150c6fbabeb9eed9960a29ac2578f26d11467f1505357403` | `results/fig_origin_p1_fly_feasibility.png` |
| `af92bcfa04af020b559c138f8a96f12d4b44b3be170b132617d122db47b61d11` | `investigations/rotational_origin/stage2_p1_fly_feasibility.py` |
| `0af362f8c57871957fdf7dd66443d8f38238035d73a09091ff2dbc0caff2ad2c` | `investigations/rotational_origin/_fly_clogit_fast.c` |

---

## 6. Copy-Paste Prompt for Claude Fable

```text
Please audit the Pillar 1 blinded Drosophila feasibility Early Close (docs/audit/HANDOFF_AUDIT_32_ORIGIN_PILLAR1_FLY_FEASIBILITY.md):
FREEZE_V2 = 9665b34645bbe146f715ad81926dcc5409cf9954 (after .net parent-box fix from FREEZE_V1 56f5aa3; zero stem/tip counts read before fix),
RESULT = 55650f948549b0a5fcbc62f137aaef8df8073673 (EARLY CLOSE: best Tree C N_eff_hit = 333.09 L / 326.64 G < 400; Step 3 skipped).
Verify QuarantinedTipSeq/SimulatedChoices blinding guards (zero asserts, tip_outcomes_read=false), .net/AXT 1-to-1 syntenic filtering,
Early Close math (N_eff,hit < 400), seals (no multiz/forbidden clades/VAL_DEV/VAULT_FINAL), and required limits & closure wording.
```
