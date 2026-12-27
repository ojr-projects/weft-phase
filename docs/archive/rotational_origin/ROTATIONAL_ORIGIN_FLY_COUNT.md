# Pillar 1 Blinded *Drosophila* Feasibility Count — Final Run (Steers 129–132)

## Verdict: **WORTH DESIGNING — feasibility on simulated outcomes** (`failed_limits = []`; confirmed by Pass 34, `655a063` untouched)

**All four pre-registered feasibility rules passed on Tree C (`tip=droSim1`) under the corrected overlap and inversion rules (feasibility on simulated outcomes only).** Note that the **power rule passed narrowly: `340` of `400` draws against a minimum of `336` of `400`** (smallest count whose exact 95% Clopper–Pearson lower bound is `≥ 0.80`). This says **nothing** about whether the biological effect exists: zero real tip changes were scored or split by loss/gain, distance, period, or restoration (`tip_outcomes_read = false`). It does not authorise reading any real tip change; see [`docs/ROTATIONAL_ORIGIN_P1_FLY_DESIGN.md`](ROTATIONAL_ORIGIN_P1_FLY_DESIGN.md).

> **SUPERSEDED EARLY CLOSE (`55650f9`, withdrawn under Pass 33 Steer 129):** The prior `CLOSE` verdict at `55650f9` (`Tree C N_eff,hit = 333.1 / 326.6 < 400`) is **withdrawn and superseded** because `parse_axt_project_to_dm6` discarded whole alignment blocks on tiny query overlaps (a parser bug, correcting Handoff 32's erroneous *"not a parser bug"* statement). Preserved untouched on disk: [`results/origin_p1_fly_feasibility_superseded_55650f9.json`](../results/origin_p1_fly_feasibility_superseded_55650f9.json) and [`results/fig_origin_p1_fly_feasibility_superseded_55650f9.png`](../results/fig_origin_p1_fly_feasibility_superseded_55650f9.png).

---

## 1. Corrections Applied (Pass 33 Steers 129–130; Nothing Else Changed)

1. **Base-level query-overlap removal (Steer 129):** `parse_axt_project_to_dm6` now performs two passes over all aligned blocks (including `chr4`, `chrY`, `chrUn_*`), derives exact minus-strand query chromosome sizes from `.net` fill bounds (`0` missing, `0` conflicts across all 7 species), converts both strands to 0-based forward coordinates, and removes **only** target bases aligned to multi-covered forward query bases — never discarding entire blocks.
2. **Inversion interiors + 1 kb breakpoint buffer (Steer 130 — decided post-counts):** **O.J.R. decided this rule after seeing the Pass 33 counts.** Uniquely matched interiors of both nested `inv` fills and top-level minus-strand fills are kept (plan §3.2); any 147 bp window within `1 kb` of an inversion breakpoint is dropped (`inv_bp_excl`); `nonSyn` and `dup` remain excluded.
3. **Unchanged:** Same 8 species, 3 fixed trees (never combined), compartments, masks, thinning (`200 bp`), overlap weights, strict outgroup-polarized tip rates, `400` early-close floor, `0.20` effect, `63` grid periods, draw counts, seeds, widening rule, and 4 verdict rules.

---

## 2. Old (`55650f9`, Superseded) vs New (`FREEZE_V3 d0457b8`) Blinded Counts

**Autosomes (`2L, 2R, 3L, 3R`) combined across `intron` + `distal intergenic`:**

| Tree (Tip) | `win147` Auto (Old → New) | Thinned `L / G` (Old → New) | Exp. Hits (Old → New) | **`N_eff,hit` `L / G` (Old → New)** | 100 kb Blocks (Old → New) | `≥ 400` Floor |
| --- | ---: | ---: | ---: | ---: | ---: | :---: |
| **A (`dm6`)** | `0.0116 → 0.0320` | `130/113 → 320/315` | `159.59 → 464.44` | `51.97/47.44 → 147.18/142.06` | `108 → 261` | No |
| **B (`droEre2`)** | `0.0181 → 0.0366` | `145/126 → 286/281` | `259.33 → 548.22` | `75.77/68.56 → 151.03/150.60` | `145 → 258` | No |
| **C (`droSim1`, primary)** | `0.0380 → 0.1023` | `1,437/1,377 → 3,622/3,616` | `838.25 → 2,262.68` | **`333.09/326.64 → 904.73/919.58`** | `459 → 878` | **Yes** |

**Tree C compartment breakdown (new):** `intron` `696,726` valid windows, `6,848` stem cands (`0` helper), `4,107` thinned (`2,043 L / 2,064 G`, `N_eff = 1,980.8 / 1,993.3`, `N_eff,hit = 525.8 / 540.9`, `769` blocks); `intergenic` `576,507` valid windows, `5,085` stem cands (`0` helper), `3,131` thinned (`1,579 L / 1,552 G`, `N_eff = 1,525.0 / 1,499.8`, `N_eff,hit = 379.0 / 378.8`, `573` blocks). Zero ties excluded; `100%` of thinned sets retained `≥ 2` options (`935,514` total options, `0` dropped at `n_ok >= 60`). Post-weighting balance across all 4 strata: **`max|post_smd| = 0.0065`**. Per-species `win147_ok_auto` (parity `0` mismatches, `t_ov = 0` on all 7): `droSim1 0.3022`, `droSec1 0.3158`, `droYak3 0.1838`, `droEre2 0.1939`, `droEug2 0.0865`, `droBia2 0.0634`, `droTak2 0.0895`.

*(Orientation check: Pass 33 noted ~`912 / 927` on Tree C with no 1 kb breakpoint buffer; the 1 kb buffer here yields `904.73 / 919.58`.)*

**`chrX` (strictly separate; excluded from verdict, Old → New `N_eff,hit L/G`):**
- Tree A: intron `1.07/0.41 → 0.98/0.27` (`5L/2G`), intergenic `0.00/0.00 → 0.17/0.00` (`1L/0G`).
- Tree B: intron `1.32/0.38 → 2.01/0.39` (`7L/1G`), intergenic `0.00/0.26 → 0.00/0.25` (`0L/1G`).
- Tree C: intron `6.02/6.63 → 19.80/24.25` (`102L/124G`), intergenic `3.21/3.08 → 5.95/6.42` (`30L/35G`).

**Pooled Tree C autosomal tip GC-changing rates (`W→S / S→W`, strict outgroup-polarized vs unpolarized diagnostic):** `intron` `0.00213/0.00315` (unpol. `0.00253/0.00355`), `intergenic` `0.00169/0.00306` (unpol. `0.00211/0.00341`).

---

## 3. Step 3 Full Simulations on Tree C (`z_crit = 1.96`, Widening Not Triggered, `0` Non-Converged Fits)

`7,238` sets, `935,514` options, `878` 100 kb blocks, `p_nuis = 268`, runtime `2,494.0s` (`41m34s`), peak RSS `4.543 GB`. Detection requires positive `Δβ_M` with two-sided 95% CI excluding `0` AND 63-period `R_nb >= 2.0`.

| Scenario | Draws (`nc`) | Mean Hits (Sets / Total) | Mean `Δβ_M` (Emp SD / `SE_cl`) | Med `R_nb` | Interval Rate (`95%` CP CI) | Detection Rate (`95%` CP CI) | Rule |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`a` Null** | `1,000` (`0`) | `1,886.1 / 2,261.5` | `+0.0013` (`0.0487 / 0.0474`) | `0.359` | **`0.057`** `[0.0435, 0.0732]` | `0.012` `[0.0062, 0.0209]` | **PASS** (`lo <= 0.05`) |
| **`b` Eq. maint. `0.40`** | `1,000` (`0`) | `1,888.5 / 2,263.4` | `+0.0015` (`0.0447 / 0.0441`) | `0.322` | **`0.053`** `[0.0399, 0.0688]` | `0.018` `[0.0107, 0.0283]` | **PASS** (`lo <= 0.05`) |
| **`c` True `0.20` at `10.3 bp`** | `400` (`0`) | `1,887.7 / 2,263.1` | `+0.1976` (`0.0515 / 0.0468`) | `4.365` | `0.985` `[0.9676, 0.9945]` | **`0.850`** `[0.8112, 0.8835]` | **PASS narrowly** (`340/400`, min `336`) |
| `c` Info `0.10` | `100` (`0`) | `1,886.1 / 2,263.8` | `+0.1009` (`0.0431 / 0.0472`) | `1.647` | `0.580` `[0.4771, 0.6780]` | `0.330` `[0.2392, 0.4312]` | info |
| `c` Info `0.40` | `100` (`0`) | `1,884.8 / 2,261.3` | `+0.4029` (`0.0462 / 0.0469`) | `10.927` | `1.000` `[0.9638, 1.0000]` | `1.000` `[0.9638, 1.0000]` | info |
| **`d` False `0.40` at `8.0 bp`** | `200` (`0`) | `1,884.0 / 2,257.8` | `-0.0544` (`0.0448 / 0.0465`) | `0.029` | `0.225` `[0.1691, 0.2892]` | **`0.000`** `[0.0000, 0.0183]` | **PASS** (`hi <= 0.05`) |
| **`d` False `0.40` at `11.5 bp`** | `200` (`0`) | `1,887.1 / 2,264.6` | `-0.0418` (`0.0474 / 0.0463`) | `0.077` | `0.125` `[0.0826, 0.1790]` | **`0.000`** `[0.0000, 0.0183]` | **PASS** (`hi <= 0.05`) |
| **`e` BlockVar `0.20 ± 0.20`** | `200` (`0`) | `1,884.1 / 2,260.1` | `+0.2062` (`0.0484 / 0.0484`) | `4.190` | `0.985` `[0.9568, 0.9969]` | **`0.855`** `[0.7984, 0.9007]` | **PASS** (`>= 0.70`) |

---

## 4. Required Limits (Incl. Steer 132) & What a Real Test Still Needs

1. **Inversion rule timing:** The Steer 130 inversion rule (keeping interiors of nested `inv` and top-level `-` with a `1 kb` breakpoint buffer) was decided by O.J.R. **after** seeing the Pass 33 counts.
2. **Correction of Handoff 32:** The earlier *"not a parser bug"* claim was **wrong**. Whole-block query-overlap deletion was a parser bug (`droSim1` `38,442` overlapping pairs), now fixed under Steer 129.
3. **`droSim1` assembly quality & polymorphism (Steer 132(i)):** `droSim1` is an older, lower-quality assembly. Tip sequencing errors can mimic later substitutions, and a single genome cannot distinguish fixed substitutions from segregating polymorphism.
4. **Polarization mismatch (Steer 132(ii)):** Strict pooled tip rates require both outside species (`droYak3`, `droEre2`) to agree with the witnesses (`W1 == W2 == out1 == out2`), whereas scored later options require only witness agreement (`W1 == W2`).
5. **Exposure, reference bias & claim scope:** All 8 species are now **`DEV` material** and cannot serve as fresh replication. `dm6` is the alignment reference (compromising strict blinding for Tree A). Any claim concerns **sequence-level ~10.3 bp GC/AT order (`Q_f`)**, not histone-facing direction (`stage1_histone_face_gate_passed = false`). *(Also note: the original NCBI Release 6 GFF contained `0` regulatory features; regulatory masking came from `4,215` UCSC ORegAnno, `22,064` CpG islands, and `±1 kb` promoters.)*
6. **What a real test still needs (NOT started):**
   - A **frozen pre-registered design** addressing `droSim1` assembly error / polymorphism (e.g., modern high-quality *D. simulans* / population polymorphism filtering) and aligning option/tip-rate polarization rules;
   - An **external audit** of that frozen design before reading any real tip outcomes;
   - An **untouched *Drosophila* group** (outside the 8 `DEV` species above) for fresh replication.

## 5. Artifacts

- **Freeze (`FREEZE_V3`):** `d0457b8` (`d0457b805b1edb75387c8a199c05a3bc4e30875f`)
- **Results JSON:** `results/origin_p1_fly_feasibility.json` (`25` data file SHA256 hashes inside)
- **Figure:** `results/fig_origin_p1_fly_feasibility.png` (Panel A: thinned vs effective hit sets; Panel B: Tree C simulations — feasibility on simulated outcomes — with exact 95% CIs, legend placed below x-axis clear of the `400` line, and `"0.000"` labels moved clear of the `5%` dashed line per Steer 135(iii))
- **External audit handoff:** `docs/audit/HANDOFF_AUDIT_33_ORIGIN_PILLAR1_FLY_FINAL.md`
