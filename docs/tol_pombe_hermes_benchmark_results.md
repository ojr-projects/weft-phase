# Track #2 Benchmark Results: *S. pombe* `Hermes` Cellular vs. Naked-DNA `choice_lab` Calibration (`CALIBRATION_BENCHMARK_ONLY`)

**Owner:** `@bench-pombe-hermes`  
**Disposition:** **`CALIBRATION_BENCHMARK_ONLY`** *(Exposed calibration genome `ASM294v2`; `n = 1` cellular vs. `n = 1` naked unreplicated contrast; `mode="panel_restricted"` inference scope — strictly governed by [`docs/tol_pombe_hermes_benchmark.md`](tol_pombe_hermes_benchmark.md) and Pass 38 `Steer 167`).*  
**Scripts (0 AST `assert`s, `python3 -O`):**
- [`investigations/tree_of_life/pombe_hermes_choice_benchmark.py`](../investigations/tree_of_life/pombe_hermes_choice_benchmark.py) (`695` LOC, SHA256 `cdb5de4fcdfb379878ca2f68947daaefce3e437d8520041d025cbfa44b0af3bd`)
- [`investigations/tree_of_life/pombe_hermes_adapter.py`](../investigations/tree_of_life/pombe_hermes_adapter.py) (`509` LOC, SHA256 `9ae8985e18649e4230e9c8cc4c6dd599114bbd14017e015b0564ee65406004c8`)
- [`investigations/tree_of_life/pombe_hermes_align_extract.py`](../investigations/tree_of_life/pombe_hermes_align_extract.py) (`427` LOC, SHA256 `6dca506d4b6a4780b982859285efab0ad516edaceda58ff57789fafa056b8570`)

**Machine-Readable Results JSON:** [`results/tol_pombe_hermes_choice_benchmark.json`](../results/tol_pombe_hermes_choice_benchmark.json) (`0fe7461b48df34fbec46a43cfcd4b57a7c740b2b865bd16efbb29fb310412be1`)  
**Mandatory O.J.R. Stipulation-S1 Phasing Plot:** [`results/fig_tol_pombe_hermes_stipulation_s1.png`](../results/fig_tol_pombe_hermes_stipulation_s1.png) (`097b51bbcaa4f60872f29bb81efd21b1d298e654f4989912daf0d5b1e3db97a9`) — **O.J.R. visual inspection requested per `AGENTS.md` §2.11.**  
**Frozen Engine Integrity:** `investigations/tree_of_life/choice_lab/` (`projector.py`, `likelihood.py`, `clustered_cv.py`), `tol_guard.py`, `TOL_STAGE0_LOCK.json`, and frozen Corduroy `.so` (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`) imported **100% READ-ONLY** (`0` lines edited in any frozen `94440f0` file).

---

## 1. Executive Calibration Verdict

Using frozen `choice_lab` completely unmodified on a second eukaryote (*Schizosaccharomyces pombe*, `ASM294v2`, `12.57 Mb`, `8-bp` `nTnnnnAn` `Hermes` TSD) with paired *in vivo* cellular (`SRR327340`) vs. *in vitro* naked-DNA (`SRR836165`) insertion libraries (Guo et al. 2013, `PMC3781984` / `SRP007662`) yields **four sharp methodological and biological calibration findings**:

1. **Cellular (*in vivo*) Hermes insertions pass masked `10.3 bp` rotational choice AND `panel_restricted` simultaneous specificity, whereas Naked DNA (*in vitro*) FAILS simultaneous specificity:**
   - Across **`15,130` shared-support `500-bp` `DEV` (`chrI + chrII`) tiles** (`743,014` symmetrically `31-mer`-unique non-essential `nTnnnnAn` candidates; `101,414` cellular hits; `263,092` naked hits) under the primary `[-7.5, +7.5]` (`16-bp`) protected core mask:
     - **Cellular (*in vivo*):** `OR = 1.0702` (`95% CI [1.0619, 1.0786]`, `p_LRT = 1.55e-65`), buffered `50-kb` 5-fold CV **OOF `ΔLL/event = +0.001436`** (`95%` block-boot CI `[+0.001130, +0.001733]`, block sign-flip `p = 0.0005` across `203` blocks), **PASSING** simultaneous specificity (`verdict = "panel_specific"`, margin `+0.001041` over strongest rival `15.0 bp`, studentized block lower bound `+0.000739 > 0`). Spectral peak sits cleanly in the **`10.0–10.6 bp` nucleosomal target band** (`10.3 bp Z = +17.10`, `10.6 bp Z = +20.10`, while `8.5–9.5 bp` is flat/negative `Z = -0.51` to `-3.10`).
     - **Naked DNA (*in vitro*):** `OR = 1.0388` (`95% CI [1.0324, 1.0453]`, `p_LRT = 1.88e-33`), buffered OOF `ΔLL/event = +0.000276` (`5.2×` smaller than cellular), **FAILING** simultaneous specificity (`verdict = "panel_period_unresolved"`, margin `-0.000060` vs `15.0 bp`, studentized lower bound `-0.000184 < 0`). Its spectral peak sits **OFF-BAND at `9.5 bp`** (`Z = +16.94`, `p = 2.41e-64`; `9.0 bp Z = +14.40`), driven by outer Hermes transposase contact spikes right at `±9 bp` (clearly visible in Panel D of [`fig_tol_pombe_hermes_stipulation_s1.png`](../results/fig_tol_pombe_hermes_stipulation_s1.png)!).
2. **Widening the protected core from `±7.5 bp` (`16 bp`) to `±10.5 bp` (`22 bp`) eliminates `71%` of the naked-DNA residual while preserving a strong cellular signal (`3.5×` log-OR ratio):**
   - At `±10.5 bp` (`22-bp` protected core, cleanly excising the `±9 bp` Hermes dimer flank spike seen in Panel D):
     - **Naked DNA** drops from `OR = 1.0521` (unmasked) $\to$ `1.0388` (`±7.5 bp`) $\to$ **`1.0150`** (`[1.0086, 1.0213]`, `p_LRT = 3.28e-06`, `ΔLL/event = +0.000041`).
     - **Cellular** remains strongly positive at **`OR = 1.0523`** (`[1.0441, 1.0607]`, `p_LRT = 4.36e-37`, `ΔLL/event = +0.000798` — **`19.5×`** naked `ΔLL/event`!).
   - *Direct cross-track takeaway for Maize `Mu` (`Order 4`):* Confirms why checking a wider mask ladder (`±7, ±8, ±10, ±15 bp`) and off-band rivals (`6–16 bp`) is essential—transposase contact footprints can extend `1–3 bp` outside the nominal TSD+4 flank and show up as off-band (`9.0–9.5 bp`) peaks on naked DNA!
3. **Matched Shared-Support Cellular-minus-Naked Interaction & Held-Out `chrIII` Replication Confirm a Clean Chromatin-Band Contrast:**
   - Using `choice_lab.likelihood.scan_interaction_with_per_freq_main_effect` (refitting the shared main effect at every frequency on `30,260` stacked `(tile, library)` strata with library-specific nuisance slopes):
     - **`10.3 bp` (`±7.5 bp` mask):** `OR_diff = 1.0302` (`[1.0200, 1.0405]`, `Z = +5.86`, `p_LRT = 4.63e-09`); **`10.6 bp`:** `Z = +10.36`, `p = 3.65e-25`; whereas **`9.0 bp` is strongly NEGATIVE** (`Z = -9.40`, `p = 5.55e-21`, confirming naked-DNA excess off-band!).
     - **`10.3 bp` (`±10.5 bp` mask):** `OR_diff = 1.0368` (`[1.0265, 1.0473]`, `Z = +7.06`, `p_LRT = 1.71e-12`).
     - **Matched-tile paired tests (`15,130` shared tiles, `203` `50-kb` blocks):** Paired mean `z_10.3` difference (`Cell - Naked`) = `+0.004082` (`95%` block-boot CI `[+0.003211, +0.004897]`, block sign-flip `p = 0.0005`); paired OOF `ΔLL/event` difference = `+0.001660` (`95% CI [+0.001158, +0.002144]`, `p = 0.0005`).
   - **Regional strata & held-out `chrIII` (`3,616` shared tiles, zero refitting):**
     - **Pure Intergenic (`6,381` `DEV` tiles, `0%` coding):** Cellular `OR = 1.0594` (`p = 2.20e-19`) vs. Naked `OR = 1.0363` (`p = 1.14e-09`).
     - **Dispensable ORFs (`11,456` `DEV` tiles, codon-frame `0/1/2` controlled):** Cellular `OR = 1.0756` (`p = 1.34e-44`) vs. Naked `OR = 1.0379` (`p = 2.67e-22`).
     - **Held-Out `chrIII` (`3,616` tiles, frozen `DEV` coefficients):** Cellular **OOS `ΔLL/event = +0.001683`** (`OR = 1.0760`, `p = 6.40e-19`) vs. Naked **OOS `ΔLL/event = +0.000101`** (`OR = 1.0264`, `p = 6.65e-05`) — a **`16.7×`** held-out predictive contrast!
4. **All Three Broken-Oracle & Invariance Checks Behave Exactly as Predicted:**
   - **Protected-span invariance (`500` real windows, all `16` bases inside `[-7.5, +7.5]` randomized):** `max |Δβ_cos| = 0.0`, `max |Δz| = 0.0` (`PASS`).
   - **Broken-oracle #1 (Unmasked motif `protected_base_span=None`):** Inflates Naked DNA to `OR = 1.0521` (`[1.0452, 1.0590]`, `p_LRT = 8.10e-52`, `9.5 bp Z = +21.16`) and injects massive broadband leakage across `7.5–10.6 bp` (Panel B).
   - **Broken-oracle #2 (Uncentered raw-`p0` strand pooling without `±3.5 bp` half-base centering):** Completely **inverts the sign** of cellular `10.3 bp` mean `β_cos` from `+0.005925 ± 0.000560` (`is_half=True` centered) to **`-0.006598 ± 0.000561`** (uncentered raw `p0`), confirming the `7-bp` opposite-strand parity trap (`cos(2π × 3.5 / 10.3) = -0.5348`).

> **Mandatory `CALIBRATION_BENCHMARK_ONLY` Caveats (Opus Pass 38/39):** Because Guo et al. (2013) has **`n = 1` cellular run (`SRR327340`, `50 nt` GAII)** vs. **`n = 1` naked run (`SRR836165`, `100 nt` HiSeq 2500)** with `~74–80` generations of cellular outgrowth selection and prior whole-genome `ASM294v2` / `GSE46975` exposure, all `choice_lab` specificity verdicts are strictly `mode="panel_restricted"` (`203` genomic blocks) and `C06` serves solely as a biological/methodological calibration benchmark—never a replicated population-level discovery claim. Even after matched Pass 38 `5'` TIR trimming, `40-nt` cap, `3'` linker trimming, `>= 25 nt` / `>= 31 nt` insert parity, and non-essential / pure-intergenic stratification, platform (`GAII` vs `HiSeq 2500`), *in vivo* vs cell-free strand-transfer chemistry, and unreplicated batch variance remain confounded with cellular chromatin.

---

## 2. Pass-38 Alignment Parity, `nTnnnnAn` TSD Verification & Input SHA256s

Raw SRA archives were staged from NCBI SRA Open Data S3 into `/home/oliver/data/weft_phase_ext/tol_stage0/pombe_hermes/` (never committed to git) and aligned directly onto `ASM294v2` (`bowtie2 --end-to-end --rdg 20,20 --rfg 20,20 -k 2`, unique nuclear best hit `NM <= 1`, zero indels), enforcing identical Pass 38 `Steer 167` `5'` TIR (`TTCTCTG`), `40-nt` genomic cap, `3'` linker (`GTCCCTTA...`) stripping, and `>= 25 nt` minimum insert length (`>= 31 nt` sensitivity verified):

| Library | SRA Accession | SHA256 (first 16 hex) | Raw Reads | TIR Matched | `3'` Linker Trimmed (in `40-nt` cap) | Unique Nuclear `(chr, strand, p0)` Sites | `+` Strand `nTnnnnAn` @ offset `0` (`-1 / +1`) | `-` Strand `nTnnnnAn` @ offset `0` (`-1 / +1`) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **Cellular (*in vivo*)** | `SRR327340` | `f4a9e15e5779ba9d` | `45,918,527` | `97.82%` | `22.27%` | **`342,197`** (`82.8%` `NM=0`) | **`52.81%`** (`5.80% / 4.61%`) | **`52.69%`** (`5.76% / 4.71%`) |
| **Naked DNA (*in vitro*)** | `SRR836165` | `a16b7dd90d427a72` | `28,504,491` | `78.21%` | `15.42%` | **`1,259,426`** (`74.9%` `NM=0`) | **`47.22%`** (`4.25% / 7.72%`) | **`47.21%`** (`4.31% / 7.72%`) |

- Exact `31-mer` canonical mappability across all 4 contigs (`I, II, III, MT`) computed in **`2.73 s` (`2.727 s`)**.
- **Deterministic chromosome split:** `DEV = chrI + chrII` (`10.12 Mb`, `15,130` shared-support `500-bp` tiles, `203` `50-kb` blocks); `HELD_OUT = chrIII` (`2.45 Mb`, `3,616` shared-support tiles).
- **Cross-chromosome leak-free `16-bp` Hermes motif PWM (`[-7.5, +7.5]`):** `chrI` scored using `chrII` naked DNA, `chrII` using `chrI` naked DNA, `chrIII` using `DEV` (`chrI+II`) naked DNA.

---

## 3. Complete Quantitative Benchmark Table (`choice_lab` Read-Only)

| Arm / Stratum / Check | Tiles (`N_sets`) | Events (`k`) | Cond. OR / SD (`95% CI`) | `p_LRT` | Buffered OOF `ΔLL/ev` (`95%` Block CI) | Block Sign-Flip `p` | Specificity (`panel_restricted`) |
|---|---:|---:|---|---:|---|---:|---|
| **Cellular (`DEV`, `±7.5 bp` mask)** | `15,130` | `101,414` | **`1.0702`** `[1.0619, 1.0786]` | **`1.55e-65`** | **`+0.001436`** `[+0.001130, +0.001733]` | `0.0005` | **`panel_specific` (PASS)**, margin `+0.001041` |
| **Naked DNA (`DEV`, `±7.5 bp` mask)** | `15,130` | `263,092` | `1.0388` `[1.0324, 1.0453]` | `1.88e-33` | `+0.000276` `[+0.000189, +0.000363]` | `0.0005` | **`panel_period_unresolved` (FAIL)**, margin `-0.000060` |
| **Cell $-$ Naked Interaction (`±7.5 bp`)** | `30,260` | `364,506` | **`1.0302`** `[1.0200, 1.0405]` | **`4.63e-09`** | Paired `Δz = +0.004082`; `ΔOOF = +0.001660` | `0.0005` | `10.6 bp Z = +10.36`; `9.0 bp Z = -9.40` |
| **Cellular (`DEV`, `±10.5 bp` mask)** | `15,130` | `101,414` | **`1.0523`** `[1.0441, 1.0607]` | **`4.36e-37`** | In-sample `ΔLL/ev = +0.000798` | — | `19.5×` naked `ΔLL/ev` |
| **Naked DNA (`DEV`, `±10.5 bp` mask)** | `15,130` | `263,092` | **`1.0150`** `[1.0086, 1.0213]` | `3.28e-06` | In-sample `ΔLL/ev = +0.000041` | — | `71%` log-OR drop vs unmasked |
| **Cell $-$ Naked Interaction (`±10.5 bp`)** | `30,260` | `364,506` | **`1.0368`** `[1.0265, 1.0473]` | **`1.71e-12`** | `Z = +7.06` (`LRT = 49.79`) | — | Stronger contrast after removing `±9 bp` spike |
| **Cellular: Pure Intergenic (`DEV`)** | `6,381` | `45,016` | **`1.0594`** `[1.0462, 1.0728]` | `2.20e-19` | `ΔLL/ev = +0.000900` | — | Zero coding `3-bp` / ORF fitness confound |
| **Naked: Pure Intergenic (`DEV`)** | `6,381` | `74,997` | `1.0363` `[1.0245, 1.0483]` | `1.14e-09` | `ΔLL/ev = +0.000247` | — | `3.6×` smaller `ΔLL/ev` than cellular IGR |
| **Cellular: Dispensable ORF (`DEV`)** | `11,456` | `55,016` | **`1.0756`** `[1.0647, 1.0866]` | `1.34e-44` | `ΔLL/ev = +0.001784` | — | Explicit codon-frame `0/1/2` control |
| **Naked: Dispensable ORF (`DEV`)** | `11,456` | `183,451` | `1.0379` `[1.0302, 1.0458]` | `2.67e-22` | `ΔLL/ev = +0.000257` | — | `6.9×` smaller `ΔLL/ev` than cellular ORF |
| **Sensitivity: `>= 31 nt` Insert (Cell / Nak)** | `15,097` | `97,583 / 261,985` | `1.0650` / `1.0392` | `2.62e-55` / `6.32e-34` | `ΔLL/ev = +0.001257 / +0.000281` | — | Matches primary `>= 25 nt` result |
| **Held-Out `chrIII` (Cellular)** | `3,616` | `23,304` | **`1.0760`** `[1.0587, 1.0935]` | **`6.40e-19`** | **Frozen-DEV OOS `ΔLL/ev = +0.001683`** | — | Replicates `DEV` cleanly |
| **Held-Out `chrIII` (Naked DNA)** | `3,616` | `62,040` | `1.0264` `[1.0133, 1.0396]` | `6.65e-05` | **Frozen-DEV OOS `ΔLL/ev = +0.000101`** | — | `16.7×` smaller OOS gain than cellular |
| **Broken Oracle: Unmasked Naked (`None`)** | `15,130` | `263,092` | **`1.0521`** `[1.0452, 1.0590]` | **`8.10e-52`** | `9.5 bp Z = +21.16` | — | **LEAK CONFIRMED** when unmasked |
| **Broken Oracle: Unmasked Cellular (`None`)** | `15,130` | `101,414` | `1.0979` `[1.0889, 1.1071]` | `2.28e-109` | `10.6 bp Z = +24.29` | — | Inflated by unmasked `nTnnnnAn` core |

- **Model 3 (`8`-bin regularized free-position additive `WW-SS` flank) comparison (`DEV` buffered CV):** Cellular `M3 vs M1` OOF `ΔLL/ev = +0.004534` (`M2 vs M3 = -0.003098`), Naked `M3 vs M1 = +0.000787` (`M2 vs M3 = -0.000511`). Consistent with Panel D's visible `±60 bp` broad nucleosome AT-rich envelope alongside the `10.3 bp` rotational wave, the free radial flank basis captures both the broad translational bowl and the `10.3 bp` oscillation, whereas `M2` isolates the single `1-df` rotational harmonic cleanly.

---

## 4. `choice_lab` Cross-Organism Reusability Notes

1. **Zero engine edits required:** `choice_lab.projector.BatchProjector` (`is_half=True`, `win_bases=148`), `choice_lab.likelihood.{build_choice_dataset, fit_conditional_choice, fit_effect_from_model, FitNullOnceScanner, scan_interaction_with_per_freq_main_effect}`, and `choice_lab.clustered_cv.{assign_buffered_block_folds, InFoldStandardizer, compute_multisite_hit_counts, independent_cluster_sign_flip_test, independent_block_bootstrap, simultaneous_specificity_test}` ported seamlessly from Maize `Mu` (`9-bp` integer-base TSD) to *S. pombe* `Hermes` (`8-bp` half-base TSD) via a thin ~500-LOC organism adapter.
2. **Governance guards worked out of the box:** `simultaneous_specificity_test(..., mode="panel_restricted")` explicitly enforced `panel_restricted` verdicts (`panel_specific` vs `panel_period_unresolved`) for unreplicated `n = 1` libraries without silent population extrapolation; `scan_interaction_with_per_freq_main_effect` cleanly separated the `10.3–10.6 bp` cellular chromatin excess (`Z = +5.86` / `+10.36`) from the `9.0–9.5 bp` naked-DNA transposase peak (`Z = -9.40`).
3. **Practical scaling note for Stage-2 Rust port (`AGENTS.md` §2.12):** On dense risk sets (`15,130` tiles, mean `m = 49`, `k = 17.4` in naked DNA), pure-Python DP `w_matvec` inside `choice_lab/likelihood.py` takes ~`3–8 min` per full Newton fit and ~`1.5 GiB` RAM per forked worker on stacked `30,260`-set interaction scans (`4` arm/CV workers + `2` interaction workers kept peak RAM `< 7 GiB`). Porting just `_dp_bernoulli_forward_backward` + `_dp_bernoulli_w_matvec` to PyO3/Rust after CP1/Order 4 will accelerate dense cross-organism benchmarks by `> 30×`.

---

## 5. Claims-to-Artifacts Ledger & Stipulation-S1 Inspection

| Claim | Source Artifact (Committed Script / Data) | SHA256 (first 16 hex) |
|---|---|---|
| Pass 38 trim & ASM294v2 alignment (`342,197` cell / `1,259,426` naked sites) | `investigations/tree_of_life/pombe_hermes_align_extract.py` $\to$ `results/tol_pombe_hermes_choice_benchmark.json` | `6dca506d4b6a4780` / `0fe7461b48df34fb` |
| All `choice_lab` ORs, LRT `p`, buffered CV OOF `ΔLL`, specificity, interaction & oracles | `investigations/tree_of_life/pombe_hermes_choice_benchmark.py` + `pombe_hermes_adapter.py` $\to$ `results/tol_pombe_hermes_choice_benchmark.json` | `cdb5de4fcdfb3798` / `9ae8985e18649e42` |
| **Mandatory O.J.R. Stipulation-S1 phasing plot** (`6–16 bp` scans, masked vs unmasked, forest OR/OOF, `WW-SS` overlay vs `GSE46975` H4S47C dyads) | `results/fig_tol_pombe_hermes_stipulation_s1.png` (**O.J.R. inspection requested!**) | `097b51bbcaa4f608` |
| Input provenance (`ASM294v2`, GFF3, FYPOviability, `SRR327340`, `SRR836165`, `GSM1142337`) | `results/tol_pombe_hermes_choice_benchmark.json` (`input_sha256s`) | `ded51f0ece734316` / `f4a9e15e5779ba9d` / `a16b7dd90d427a72` |
