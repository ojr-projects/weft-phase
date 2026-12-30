# Track #2 Benchmark Results: *S. pombe* `Hermes` Cellular vs. Naked-DNA `choice_lab` Calibration (`CALIBRATION_BENCHMARK_ONLY`)

**Owner:** `@p42-hermes-fix` (Pass 41 remediation of Steers `206` [BLOCKING for Hermes specificity claim], `207`, `208`, `209`)  
**Disposition:** **`CALIBRATION_BENCHMARK_ONLY`** *(Whole-genome `ASM294v2` [`chrI–III`] and `GSE46975` were previously exposed in Pass 29; `n = 1` cellular vs. `n = 1` naked unreplicated contrast [`df_library = 0`]; `mode="panel_restricted"` inference scope — strictly governed by [`docs/tol_pombe_hermes_benchmark.md`](tol_pombe_hermes_benchmark.md) and Pass 38/41 Steers `167`, `206`–`209`).*  
**Scripts (`<= 700 LOC`, `0` AST `assert`s, `python3 -O`):**
- [`investigations/tree_of_life/pombe_hermes_choice_benchmark.py`](../investigations/tree_of_life/pombe_hermes_choice_benchmark.py) (`678` LOC, SHA256 `609a8fcb5cb33cf216d9bf3ebfc4561439a82ff510e1a669c55c0cdedc4e93f3`)
- [`investigations/tree_of_life/pombe_hermes_adapter.py`](../investigations/tree_of_life/pombe_hermes_adapter.py) (`685` LOC, SHA256 `424f3c86cc103e0d8546130748cc3896f14c82e19f84d835d83c7e5bfe28edcc`)
- [`investigations/tree_of_life/pombe_hermes_align_extract.py`](../investigations/tree_of_life/pombe_hermes_align_extract.py) (`446` LOC, SHA256 `c70fd2490a962b68543b5a398703af3432e12c2663904c5d28a6210ae085c897`)

**Machine-Readable Results JSON:** [`results/tol_pombe_hermes_choice_benchmark.json`](../results/tol_pombe_hermes_choice_benchmark.json) (`8e5768ebcc9f060dcd8e97211bdf743738c7a1f33511dfa31853964e08e37797`)  
**Mandatory O.J.R. Stipulation-S1 Phasing & 77-Rival Specificity Plot:** [`results/fig_tol_pombe_hermes_stipulation_s1.png`](../results/fig_tol_pombe_hermes_stipulation_s1.png) (`1ade0503b88ede6bec1f6f0d2f0710d68ce9ee0cea9d120a79fc1aaf1bfcaaef`) — **O.J.R. visual inspection requested per `AGENTS.md` §2.11.**  
**Frozen Engine Integrity:** `investigations/tree_of_life/choice_lab/` (`projector.py`, `likelihood.py`, `clustered_cv.py`), `tol_guard.py`, `TOL_STAGE0_LOCK.json`, and frozen Corduroy `.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`) imported **100% READ-ONLY** (`0` lines edited by this benchmark).

---

## 1. Executive Calibration Verdict (Pass-41 Steers 206–209 Remediated)

Using frozen `choice_lab` completely unmodified on a second eukaryote (*Schizosaccharomyces pombe*, `ASM294v2`, `12.57 Mb`, `8-bp` `nTnnnnAn` `Hermes` TSD) with paired *in vivo* cellular (`SRR327340`) vs. *in vitro* naked-DNA (`SRR836165`) insertion libraries (Guo et al. 2013, `PMC3781984` / `SRP007662`) yields **four sharp, honest calibration findings**:

1. **Full 77-Rival `build_competitor_grid()` Specificity (`Steer 206`): BOTH Cellular (*in vivo*) and Naked DNA (*in vitro*) FAIL simultaneous off-band specificity (`panel_period_unresolved`) — prior cellular `panel_specific` PASS claim WITHDRAWN:**
   - Across **`15,130` shared-support `500-bp` `DEV` (`chrI + chrII`) tiles** (`743,014` symmetrically `31-mer`-unique non-essential `nTnnnnAn` candidates; `101,414` cellular hits; `264,713` naked hits after Steer-208 clean linker-before-cap trimming) evaluated against the **complete `choice_lab.projector.build_competitor_grid()`** (`77` live off-band rivals on `is_half=True` spanning `2.0–30.0 bp`, including the `[9.0, 10.0]` and `[10.6, 11.5]` shoulder bands omitted in Pass 40):
     - **Cellular (*in vivo*, primary `±7.5 bp` mask):** Strong positive `10.3 bp` effect (`OR = 1.0701`, `95% CI [1.0618, 1.0784]`, `p_LRT = 2.62e-65`; buffered `50-kb` 5-fold CV **OOF `ΔLL/ev = +0.001431`**, `95%` block-boot CI `[+0.001127, +0.001727]`, block sign-flip `p = 0.0005` across `203` blocks), **FAILING simultaneous off-band specificity (`verdict = "panel_period_unresolved"`, `passes_specificity = False`)**. Its spectral peak sits at `10.6 bp` (`Z = +20.09` vs. `10.3 bp Z = +17.06`) with a broad `10.3–11.0 bp` shoulder (`11.0 bp Z = +15.57`), so off-band rivals in `[10.67, 11.03] bp` match or exceed single-point `10.3 bp` OOF gain (strongest rival **`10.67 bp`** at OOF `ΔLL/ev = +0.001951`, margin **`-0.000520`**, percentile block LB **`-0.000720`**, studentized block LB **`-0.000792`**; `11.03 bp` = `+0.001088`; Panel B of [`fig_tol_pombe_hermes_stipulation_s1.png`](../results/fig_tol_pombe_hermes_stipulation_s1.png)).
     - **Naked DNA (*in vitro*, primary `±7.5 bp` mask):** Smaller `10.3 bp` effect (`OR = 1.0419`, `[1.0355, 1.0484]`, `p_LRT = 1.55e-38`; buffered OOF `ΔLL/ev = +0.000319`, `4.49×` smaller than cellular), also **FAILING simultaneous specificity (`verdict = "panel_period_unresolved"`, `passes_specificity = False`)** — strongest off-band rival is Nyquist **`2.00 bp`** (`+0.000520`, margin `-0.000201`, studentized block LB `-0.000374`), closely followed by the off-band **`9.47–9.64 bp`** transposase-flank peak (`9.64 bp` OOF `+0.000481`, `9.56 bp` `+0.000480`, `9.5 bp` score `Z = +15.90`, driven by the `±9 bp` flank spikes visible in Panel F).
   - **Cellular (*in vivo*) also FAILS simultaneous specificity at the post-hoc `±10.5 bp` mask (`verdict = "panel_period_unresolved"`, `passes_specificity = False`):** `10.3 bp` OOF `ΔLL/ev = +0.000788` (`[+0.000558, +0.001007]`) vs. strongest rival **`10.67 bp`** (`+0.001259`, margin **`-0.000470`**, studentized block LB **`-0.000702`**; `11.03 bp` = `+0.000600`; Panel C). Naked DNA at `±10.5 bp` likewise FAILS (`10.3 bp` OOF `+0.000064` vs. **`9.56 bp`** `+0.000135`, margin `-0.000071`, studentized block LB `-0.000168`).
2. **Post-Hoc `±10.5 bp` Diagnostic Sensitivity (`Steer 207` — chosen after inspecting the `±7.5 bp` naked-DNA `±9 bp` flank spike):**
   - Pre-specified primary masking in [`docs/tol_pombe_hermes_benchmark.md`](tol_pombe_hermes_benchmark.md) was `±6–8 bp` (`±7.5 bp`). Widening post-hoc to `±10.5 bp` (`22-bp` protected core, excising the `±9 bp` flank spikes in Panel F) reduces the naked-DNA `10.3 bp` log-OR by **`67.1%`** relative to unmasked (`OR = 1.0583` $\to$ `1.0419` [`±7.5 bp`] $\to$ **`1.0188`** `[1.0124, 1.0252]`, `p_LRT = 5.63e-09`, in-sample `ΔLL/ev = +0.000064`, buffered OOF `ΔLL/ev = +0.000064`), while Cellular retains **`OR = 1.0523`** (`[1.0441, 1.0606]`, `p_LRT = 4.91e-37`, in-sample `ΔLL/ev = +0.000797`, buffered OOF `ΔLL/ev = +0.000788` — a **`2.74×`** log-OR ratio and **`12.3×`** buffered OOF `ΔLL/ev` ratio). Full `6–16 bp` score scanning at `±10.5 bp` confirms Naked DNA still peaks off-band at `9.5 bp` (`Z = +8.42` vs. `10.3 bp Z = +5.83`), while Cellular peaks at `10.6 bp` (`Z = +16.16` vs. `10.3 bp Z = +12.71`, `11.0 bp Z = +11.80`).
3. **Matched Shared-Support Cellular-minus-Naked Excess Holds Under `50-kb` Block Clustering (`n = 1` library vs. `n = 1` library, `df_library = 0`) & Within-Benchmark `chrIII` Split (`Steer 207`):**
   - Using `choice_lab.likelihood.scan_interaction_with_per_freq_main_effect` on `30,260` stacked `(tile, library)` strata (`203` `50-kb` blocks, **`n = 1` cellular vs. `n = 1` naked library, `df_library = 0`**):
     - **`10.3 bp` (`±7.5 bp` primary):** `OR_diff = 1.0270` (`[1.0168, 1.0373]`, `p_LRT = 1.55e-07`), **`50-kb` block-clustered `Z_blk50k = +5.48`** (`DEFF = 0.916`, block sign-flip `p = 0.0005`; paired-tile `Z_tile = +5.56`; unclustered `Z_model = +5.25`). Across the exact interaction scan (`7.0–15.0 bp`, zero grid snapping): cellular excess peaks across `10.6 bp` (`Z_blk50k = +10.06`, `Z_model = +9.53`) and `11.0 bp` (`Z_blk50k = +10.76`, `Z_model = +9.17`), whereas Naked DNA strongly exceeds Cellular off-band at **`9.5 bp` (`Z_blk50k = -11.84`, `Z_model = -10.79`)** and **`9.0 bp` (`Z_blk50k = -8.58`, `Z_model = -8.58`)**.
     - **`10.3 bp` (`±10.5 bp` post-hoc):** `OR_diff = 1.0329` (`[1.0226, 1.0433]`, `p_LRT = 2.79e-10`), **`Z_blk50k = +6.66`** (`DEFF = 0.897`, `p_flip = 0.0005`; `Z_tile = +6.68`; unclustered `Z_model = +6.31`; `df_library = 0`).
     - **Matched-tile paired OOF `ΔLL/ev` difference (`Cell - Naked`, `15,130` shared tiles, `203` `50-kb` blocks, `df_library = 0`):**
       - Primary **`±7.5 bp`** **event-weighted** paired OOF diff = **`+0.001112`** (`95%` `50-kb` block-boot CI **`[+0.000799, +0.001438]`**, `p_flip = 0.0005`); secondary equal-tile unweighted mean = `+0.001608` (`[+0.001103, +0.002097]`).
       - Post-hoc **`±10.5 bp`** **event-weighted** paired OOF diff = **`+0.000724`** (`95%` CI **`[+0.000482, +0.000954]`**, `p_flip = 0.0005`); secondary equal-tile unweighted mean = `+0.001206` (`[+0.000858, +0.001531]`).
       - Paired mean `z_10.3` difference (`Cell - Naked`) = `+0.003968` (`[+0.003102, +0.004787]`, `p_flip = 0.0005`, `df_library = 0`).
   - **Regional strata & within-benchmark `chrIII` split (note: `chrIII` and `ASM294v2` were previously exposed in Pass 29):**
     - **Pure Intergenic (`6,383` `DEV` tiles, `0%` coding):** Cellular `OR = 1.0593` (`p = 2.97e-19`) vs. Naked `OR = 1.0388` (`p = 8.50e-11`).
     - **Dispensable ORFs (`11,457` `DEV` tiles, codon-frame `0/1/2` controlled):** Cellular `OR = 1.0755` (`p = 1.52e-44`) vs. Naked `OR = 1.0414` (`p = 3.75e-26`).
     - **Within-benchmark `chrIII` split (`3,617` shared tiles; `chrIII` previously exposed in Pass 29):** Applying **frozen `DEV` coefficients** yields **OOS `ΔLL/ev = +0.001679`** (Cellular) vs. **`+0.000172`** (Naked) — a **`9.76×`** frozen-`DEV` predictive contrast. Separately, **in-sample refits on `chrIII`** give `OR = 1.0759` (`p = 6.75e-19`) vs. `OR = 1.0322` (`p = 1.24e-06`).
4. **All Broken-Oracle, Invariance & Stipulation-S1 Checks Behave Honestly:**
   - **Protected-span invariance (`500` real windows, all `16` bases inside `[-7.5, +7.5]` randomized):** `max |Δβ_cos| = 0.0`, `max |Δz| = 0.0` (`PASS`).
   - **Broken-oracle #1 (Unmasked motif `protected_base_span=None`):** Inflates Naked DNA to `OR = 1.0583` (`[1.0514, 1.0653]`, `p_LRT = 5.92e-64`, `9.5 bp Z = +21.06`) and Cellular to `OR = 1.1013` (`p = 2.08e-116`, `10.6 bp Z = +25.01`; Panel D).
   - **Broken-oracle #2 (Uncentered raw-`p0` strand pooling without `±3.5 bp` half-base centering):** Inverts the sign of cellular `10.3 bp` mean `β_cos` from `+0.005925 ± 0.000560` to **`-0.006598 ± 0.000561`** (`cos(2π × 3.5 / 10.3) = -0.5348`).
   - **Stipulation-S1 visual reference (`Steer 209`):** Panels B–C plot the complete 77-rival OOF specificity spectra (`10.67 bp` / `11.0 bp` and `9.56 bp`), and Panel F honestly labels pooled `GSE46975` `125–175 bp` fragment midpoints as a **broad translational nucleosome occupancy envelope (non-rotational)** rather than a single-bp rotational phase reference.

> **Mandatory `CALIBRATION_BENCHMARK_ONLY` Caveats (`Steer 207` & Opus Pass 38/39):** Guo et al. (2013) comprises **`n = 1` cellular run (`SRR327340`, `50 nt` GAII)** vs. **`n = 1` naked-DNA run (`SRR836165`, `100 nt` HiSeq 2500)** (`df_library = 0`), with `~74–80` generations of cellular outgrowth selection and prior whole-genome `ASM294v2` (`chrI–III`) / `GSE46975` exposure in Pass 29. Consequently, all `choice_lab` specificity checks are strictly `mode="panel_restricted"` (`203` genomic blocks), `n = 1` vs. `n = 1` library/growth/depth/platform confounding cannot be eliminated, and *S. pombe* `Hermes` serves solely as a methodological calibration benchmark.

---

## 2. Pass-38 / Pass-41 (`Steer 208`) Alignment Parity, Linker-Before-Cap Fix & Input SHA256s

Raw SRA archives were staged from NCBI SRA Open Data S3 into `/home/oliver/data/weft_phase_ext/tol_stage0/pombe_hermes/` (never committed to git) and aligned onto `ASM294v2` (`bowtie2 --end-to-end --rdg 20,20 --rfg 20,20 -k 2`, unique nuclear best hit `NM <= 1`, zero indels). Per **Steer 208** (completing Pass-38 `Steer 167`), `pombe_hermes_align_extract.py` now **trims the `3'` linker (`GTCCCTTA...` and `>= 5 nt` tail prefixes) on the full post-TIR read BEFORE applying the `40-nt` genomic cap**, eliminating the `0.665%` `1–4 nt` partial-linker tails that survived cap-first truncation in `100-nt` `SRR836165` (recovering `+13,007` unique nuclear naked sites and lifting `NM = 0` from `74.9%` to `75.2%`), while `pombe_hermes_adapter.py:msei_nearest_distances` computes reverse-complement-symmetric distances between TSD midpoint `(tsd_start + 3.5)` and `MseI` `TTAA` midpoint `(ttaa_start + 1.5)` (`0.0 bp` asymmetry):

| Library | SRA Accession | SHA256 (first 16 hex) | Raw Reads | TIR Matched | `3'` Linker Trimmed (Full Post-TIR / Within `40 nt`) | Unique Nuclear `(chr, strand, p0)` Sites | `+` Strand `nTnnnnAn` @ `0` (`-1 / +1`) | `-` Strand `nTnnnnAn` @ `0` (`-1 / +1`) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **Cellular (*in vivo*)** | `SRR327340` | `f4a9e15e5779ba9d` | `45,918,527` | `97.82%` | `22.27% / 22.27%` | **`342,197`** (`82.8%` `NM=0`) | **`52.81%`** (`5.80% / 4.61%`) | **`52.69%`** (`5.76% / 4.71%`) |
| **Naked DNA (*in vitro*)** | `SRR836165` | `a16b7dd90d427a72` | `28,504,491` | `78.21%` | **`17.96% / 16.01%`** | **`1,272,433`** (`75.2%` `NM=0`) | **`47.18%`** (`4.23% / 7.73%`) | **`47.17%`** (`4.29% / 7.73%`) |

- Exact `31-mer` canonical mappability across all 4 contigs (`I, II, III, MT`) computed in **`4.721 s`**.
- **Within-benchmark chromosome split (note: `ASM294v2` `chrI–III` previously exposed in Pass 29):** `DEV = chrI + chrII` (`10.12 Mb`, `15,130` shared-support `500-bp` tiles, `203` `50-kb` blocks); within-benchmark held-out `chrIII` (`2.45 Mb`, `3,617` shared-support tiles).
- **Cross-chromosome leak-free `16-bp` Hermes motif PWM (`[-7.5, +7.5]`):** `chrI` scored using `chrII` naked DNA, `chrII` using `chrI` naked DNA, `chrIII` using `DEV` (`chrI+II`) naked DNA.

---

## 3. Complete Quantitative Benchmark Table (`choice_lab` Read-Only; Full 77-Rival Specificity)

*(In-sample `ΔLL/ev` and Buffered OOF / Frozen-DEV OOS `ΔLL/ev` are separated strictly into distinct columns per `Steer 207`.)*

| Arm / Stratum / Check | Tiles (`N_sets`) | Events (`k`) | Cond. OR / SD (`95% CI`) | `p_LRT` | In-Sample `ΔLL/ev` | Buffered OOF / Frozen-DEV OOS `ΔLL/ev` (`95%` Block CI) | Specificity (`panel_restricted`, `77` Rivals) / Notes |
|---|---:|---:|---|---:|---:|---|---|
| **Cellular (`DEV`, `±7.5 bp` primary)** | `15,130` | `101,414` | **`1.0701`** `[1.0618, 1.0784]` | **`2.62e-65`** | `+0.001436` | **OOF `+0.001431`** `[+0.001127, +0.001727]` (`p_flip=0.0005`) | **`panel_period_unresolved` (FAIL)**: max rival `10.67 bp` (`+0.001951`, stud LB `-0.000792`; `11.03 bp` `+0.001088`) |
| **Naked DNA (`DEV`, `±7.5 bp` primary)** | `15,130` | `264,713` | `1.0419` `[1.0355, 1.0484]` | `1.55e-38` | `+0.000318` | **OOF `+0.000319`** `[+0.000226, +0.000414]` (`p_flip=0.0005`) | **`panel_period_unresolved` (FAIL)**: max rival `2.00 bp` (`+0.000520`, stud LB `-0.000374`; `9.64 bp` `+0.000481`) |
| **Cell $-$ Naked Interaction (`±7.5 bp`, `n=1` vs `n=1`, `df_lib=0`)** | `30,260` | `366,127` | **`1.0270`** `[1.0168, 1.0373]` | **`1.55e-07`** | `+0.000038` | **Event-weighted paired OOF `+0.001112`** `[+0.000799, +0.001438]` *(equal-tile secondary `+0.001608`)* | **`Z_blk50k = +5.48`** (`DEFF=0.916`, `p_flip=0.0005`; unclustered `Z_model=+5.25`); `10.6 bp +10.06`, `11.0 bp +10.76`, `9.5 bp -11.84` |
| **Cellular (`DEV`, `±10.5 bp` post-hoc)** | `15,130` | `101,414` | **`1.0523`** `[1.0441, 1.0606]` | **`4.91e-37`** | `+0.000797` | **OOF `+0.000788`** `[+0.000558, +0.001007]` (`p_flip=0.0005`) | **`panel_period_unresolved` (FAIL)**: max rival `10.67 bp` (`+0.001259`, stud LB `-0.000702`; `11.03 bp` `+0.000600`) |
| **Naked DNA (`DEV`, `±10.5 bp` post-hoc)** | `15,130` | `264,713` | `1.0188` `[1.0124, 1.0252]` | `5.63e-09` | `+0.000064` | **OOF `+0.000064`** `[+0.000022, +0.000106]` (`p_flip=0.0040`) | **`panel_period_unresolved` (FAIL)**: max rival `9.56 bp` (`+0.000135`, stud LB `-0.000168`; `9.5 bp Z=+8.42`) |
| **Cell $-$ Naked Interaction (`±10.5 bp` post-hoc, `df_lib=0`)** | `30,260` | `366,127` | **`1.0329`** `[1.0226, 1.0433]` | **`2.79e-10`** | `+0.000054` | **Event-weighted paired OOF `+0.000724`** `[+0.000482, +0.000954]` *(equal-tile secondary `+0.001206`)* | **`Z_blk50k = +6.66`** (`DEFF=0.897`, `p_flip=0.0005`; unclustered `Z_model=+6.31`); `2.74×` log-OR ratio; `12.3×` OOF ratio |
| **Cellular: Pure Intergenic (`DEV`)** | `6,383` | `45,019` | `1.0593` `[1.0460, 1.0727]` | `2.97e-19` | `+0.000894` | — | Zero coding `3-bp` / ORF fitness confound |
| **Naked: Pure Intergenic (`DEV`)** | `6,383` | `75,428` | `1.0388` `[1.0269, 1.0508]` | `8.50e-11` | `+0.000279` | — | `3.20×` smaller in-sample `ΔLL/ev` than cellular IGR |
| **Cellular: Dispensable ORF (`DEV`)** | `11,457` | `55,017` | `1.0755` `[1.0646, 1.0865]` | `1.52e-44` | `+0.001782` | — | Explicit codon-frame `0/1/2` control |
| **Naked: Dispensable ORF (`DEV`)** | `11,457` | `184,612` | `1.0414` `[1.0336, 1.0493]` | `3.75e-26` | `+0.000303` | — | `5.88×` smaller in-sample `ΔLL/ev` than cellular ORF |
| **Sensitivity: `>= 31 nt` Insert (Cell / Nak)** | `15,097` | `97,583 / 263,611` | `1.0648` / `1.0423` | `5.26e-55` / `4.46e-39` | `+0.001250` / `+0.000324` | — | Confirms `>= 25 nt` result unaffected by short inserts |
| **`chrIII` Cellular *(Pass-29 exposed; in-sample refit OR vs. frozen-DEV OOS)*** | `3,617` | `23,305` | `1.0759` `[1.0587, 1.0935]` *(refit)* | `6.75e-19` | `+0.001691` *(refit)* | **Frozen-DEV OOS `+0.001679`** | Within-benchmark split (`ASM294v2` exposed in Pass 29) |
| **`chrIII` Naked DNA *(Pass-29 exposed; in-sample refit OR vs. frozen-DEV OOS)*** | `3,617` | `62,436` | `1.0322` `[1.0190, 1.0455]` *(refit)* | `1.24e-06` | `+0.000188` *(refit)* | **Frozen-DEV OOS `+0.000172`** | `9.76×` smaller frozen-DEV OOS gain than cellular |
| **Broken Oracle: Unmasked Naked (`None`)** | `15,130` | `264,713` | `1.0583` `[1.0514, 1.0653]` | `5.92e-64` | `+0.000538` | — | `9.5 bp Z = +21.06`; **LEAK CONFIRMED** when unmasked |
| **Broken Oracle: Unmasked Cellular (`None`)** | `15,130` | `101,414` | `1.1013` `[1.0922, 1.1104]` | `2.08e-116` | `+0.002593` | — | `10.6 bp Z = +25.01`; inflated by unmasked `nTnnnnAn` core |

- **Model 3 (`8`-bin regularized free-position additive `WW-SS` flank) comparison (`DEV` buffered CV, `±7.5 bp`):** Cellular `M3 vs M1` OOF `ΔLL/ev = +0.004434` (`M2 vs M3 = -0.003003`), Naked `M3 vs M1 = +0.000622` (`M2 vs M3 = -0.000303`), reflecting the broad `±60 bp` nucleosome AT envelope alongside the `10.3–10.6 bp` rotational wave.

---

## 4. `choice_lab` Cross-Organism Reusability & Methodological Takeaway

1. **Zero engine edits required:** `choice_lab.projector.{BatchProjector, build_competitor_grid}`, `choice_lab.likelihood`, and `choice_lab.clustered_cv` ported unmodified from Maize `Mu` (`9-bp` integer-base TSD) to *S. pombe* `Hermes` (`8-bp` half-base TSD).
2. **Why `build_competitor_grid()` is non-negotiable (`Steer 206` lesson):** Testing only 4 hand-picked rivals `(7.0, 8.5, 12.5, 15.0)` falsely awarded Cellular a `panel_specific` PASS by stepping over the `10.67–11.03 bp` shoulder of its `10.6 bp` peak. Evaluating the full 77-rival `build_competitor_grid()` immediately catches the unresolved shoulder (`panel_period_unresolved`) at both `±7.5 bp` and `±10.5 bp`, proving why Maize `Order 4` (`exp_a_order4_pipeline.py`) enforces the gap-free competitor grid by construction.

---

## 5. Claims-to-Artifacts Ledger & Stipulation-S1 Inspection

| Claim | Source Artifact (Committed Script / Data) | SHA256 (first 16 hex) |
|---|---|---|
| Pass 38/41 Steer-208 linker-before-cap trim & `ASM294v2` alignment (`342,197` cell / `1,272,433` naked sites) | `investigations/tree_of_life/pombe_hermes_align_extract.py` $\to$ `results/tol_pombe_hermes_choice_benchmark.json` | `c70fd2490a962b68` / `8e5768ebcc9f060d` |
| Full 77-rival `build_competitor_grid()` OOF specificity (`panel_period_unresolved`), block-clustered interaction `Z_blk50k`, event-weighted paired OOF, post-hoc `±10.5 bp` scan/CV, & broken oracles | `investigations/tree_of_life/pombe_hermes_choice_benchmark.py` + `pombe_hermes_adapter.py` $\to$ `results/tol_pombe_hermes_choice_benchmark.json` | `609a8fcb5cb33cf2` / `424f3c86cc103e0d` |
| **Mandatory O.J.R. Stipulation-S1 6-panel plot** (`±7.5 bp` scan, full 77-rival OOF specificity at `±7.5` & `±10.5 bp`, broken-oracle audit, forest ORs, & `WW-SS` profile with honest non-rotational `GSE46975` label) | `results/fig_tol_pombe_hermes_stipulation_s1.png` (**O.J.R. inspection requested!**) | `1ade0503b88ede6b` |
| Input provenance (`ASM294v2`, GFF3, FYPOviability, `SRR327340`, `SRR836165`, `GSM1142337`) | `results/tol_pombe_hermes_choice_benchmark.json` (`input_sha256s`) | `ded51f0ece734316` / `f4a9e15e5779ba9d` / `a16b7dd90d427a72` |
