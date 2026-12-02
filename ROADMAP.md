# Master Roadmap & Prediction / Kill-Gate Registry — `WEFT-Phase`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Phase:** **`Pre-CP0` — Scope & Direction Review** (Pass 1 steers `1–7` [Steer 6 narrowed] and `9–10` addressed; **`CP0` stays LOCKED** until Claude Fable Pass 2 verifies fixes and O.J.R. clears `AUDIT_DEBT`).
> - **AUDIT_DEBT:** **`RED — HALT`** (see [`AUDIT_STATE.md`](AUDIT_STATE.md) and [`docs/audit/HANDOFF_PRE_CP0.md`](docs/audit/HANDOFF_PRE_CP0.md)).
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` & `/home/oliver/code/WEFT/data/` (verified present: `pcawg/` 2.0 GB incl. `hg19.fa.gz`, `nonpcawg/` 345 MB, `hg19`/`hg38` RepeatMasker tables; `umap k50`, TRF, chemical/MNase maps, and yeast/mouse/prokaryote genomes not yet cached — exact Stage-1 download size to be measured in `CP0`, local ceiling `<= 15 GB`).
> - **Standing Rules:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `<= 15 GB` raw scratch (escalate larger jobs to AWS EC2 spot). All rule references below use **`docs/META_PLAN.md` §3.7 Rules 1–9**.
> - **Binding O.J.R. Stipulation S1 (from `CP0` onward):** Wherever reference or control data exist for an arm (chemical dyad maps, MNase maps, matched off-structure controls, published positioning profiles), produce a committed-script plot of the nucleosome phasing for that arm overlaid on or panelled beside the reference data. Every alignment verdict in a handoff, kill report, or roadmap entry MUST name the plot file(s) and ask O.J.R. to inspect them; numeric criteria alone do not close an alignment claim.

---

## 1. Dual Portfolio Role & Independently Gated Stage-1 Claims

`WEFT-Phase` serves two distinct roles that are **gated independently** so that success on the biological Steer 9 question cannot mask failure of the new phase-invariant estimator (and vice versa):

1. **Claim (A) — Direct Closure of WEFT v1 Steer 9 (Biological Alignment Claim):**
   - Because this round starts afresh and takes no statistical inference from WEFT v1 (O.J.R. Pass 1 triage #2–#3), we re-measure `SBS17b`/`SBS28` mutation-anchored sequence periodicity afresh on our locked `DEV` split (**A1**) and directly test whether `SBS17b` and `SBS28` somatic mutation rates exhibit 10.3-bp minor-groove periodicity aligned with human 1-bp chemical nucleosome dyads (**A2**, `GSE296340`, preprint-stage HeLa S3 interphase/metaphase chemical map, bioRxiv `10.1101/2025.11.11.687715`) versus human MNase dyads (`GSE36979`).
   - *Literature boundary:* Pich et al. (2018, *Cell*) already reported 10-bp minor-groove periodicity for Signature 17 against MNase dyads. Claim (A) therefore tests (i) 1-bp chemical-cleavage dyad resolution on `SBS17b` (benchmark) and (ii) whether **`SBS28`**—where prior MNase studies did not report a 10-bp rotational wave—shows direct minor-groove alignment against chemical dyads.
   - *Explicit cell-type mismatch caveat:* Tumor `SBS17b`/`SBS28` mutations (primarily GI/adenocarcinoma cohorts) are overlaid onto HeLa S3 chemical dyads (`GSE296340`) and lymphoblastoid MNase dyads (`GSE36979`). Cell-type mismatch is an explicit attenuation risk for Claim (A): Claim (A) tests only whether sequence-intrinsic / ubiquitously positioned HeLa interphase dyads retain sufficient shared rotational phasing with tumor chromatin.
   - *Method independence:* Claim (A) uses coherent profile / `S1(f)` and context-normalized mutation-rate overlays; it does **not** exercise `S_cross(f)` and does **not** by itself justify building a Stage-2 sovereign Rust `S_cross` engine.

2. **Claim (B) — Validation of Phase-Invariant `S_cross(f)` Over Real Incumbents (Methodological Claim):**
   - Tests whether disjoint-window cross-spectral coherence `S_cross(f)` (`Re[mean C_m(f)]`) detects nucleosome rotational periodicity on real chemical dyads (`GSE36063` yeast, `GSE82127` mouse ESC) and **real jittered MNase dyads from the same mouse ESC cells** (`GSE82127` MNase vs. `GSE82127` chemical) above composition- and repeat-matched off-structure controls, AND beats pre-registered phase-invariant incumbents (**control-subtracted averaged multitaper periodogram**, **lag-10/20/30 dinucleotide autocorrelation**, and the **`META_PLAN.md` §3.7 Rule 7 composition-cubic + distinct 3-mer baseline**) on held-out / cross-validated performance.
   - *Localization boundary:* Because `S_cross` multiplies left and right sub-windows (`W = 67`, guard `g = 12`) referenced to a common origin, a uniform anchor shift cancels in phase and retains substantial amplitude out to ~`±40 bp`. Accordingly, `S_cross` is a **phase-invariant nucleosome-periodicity detector**, NOT a sub-10-bp positional localizer; simulated `σ = 5 bp` Gaussian jitter retention is an algebraic identity and is NOT used as a gate.

3. **Stage-2 Upside Arms (Strictly Deferred Until `CP1` Clears):**
   - DNA double-strand breaks (`GSE99197` END-seq, `GSE84689`/`GSE85253` SPO11), retroviruses/stitched-flank TEs (RID v2.0, L1/Alu), Tree-of-Life histone prokaryotes (20-genome / full GTDB panel), Zoonomia 241-mammal HAL compensatory phase conservation (mandatory AWS spot), NCAP-SELEX (`PRJEB22684`), and Habitat #5 chromatin-model auditing (`NuPoP v2`, `DNAcycP2`, `ChromBPNet`, `AlphaGenome` bridge to `weft-audit`).
   - **Anchor phase-jump `Δφ0` is REMOVED from Stage 1 (`CP0`–`CP1`).** Any Stage-2 revisit of `Δφ0` requires pre-registered joint `(f, Δφ0)` estimation across multiple gaps `g ∈ {12, 30, 60}` bp (proving constant offset vs. linear period-mismatch drift `360°(W+g)(1/P - 1/P0)`), an off-period continuous-sinusoid `CP2` oracle returning `Δφ̂0 = 0 ± SE`, and exact TSD-excision validation for stitched TEs.

---

## 2. Pre-Registered Spectral Parameters & Resolution Table (`Steer 3`)

Every periodic claim in Stage 1 uses the exact fixed Slepian (`dpss`) parameters below. No window length up to `L = 512 bp` spectrally separates the `10.8 bp` amphipathic $\alpha$-helix period from `10.3 bp`; Slepian sidelobe rejection (`>60 dB` at far frequencies) suppresses 3-bp coding periodicity and low-frequency GC drift, **NOT** `10.8 bp`. Separation from `10.8 bp` protein-helix signals rests **entirely** on intergenic-only strata and the synonymous-codon permutation null.

| Statistic | Target Scale | Window / Guard | `NW` | `K` | Half-Bandwidth `Δf = NW / L_eff` | Target On-Band (`P`) | Sidebands (`P`) | Nominal Main-Lobe Span around `1/10.3` (`0.0971 bp⁻¹`) & Verification | Role |
|---|---|---|---:|---:|---:|---|---|---|---|
| **`S_cross(f)`** (`Re[mean C_m(f)]`) | Single nucleosome core (147 bp) | `W = 67 bp`, `g = 12 bp` (`[-73,-7]` & `[+6,+72]`, span `146 bp`) | `1.0` | `1` | `0.0149 bp⁻¹` | `[10.0, 10.6] bp` | `[7.5, 9.0]` & `[11.5, 13.5] bp` | Main lobe `[8.9, 12.2] bp` (`±Δf`); cross-gap `Re[C_m]` cosine sharpens selectivity; exact `8.25`/`12.5` vs `10.3 bp` rejection verified by committed `CP0` `G0.1` oracle | Claim (B) primary phase-invariant detector |
| **`S1(f)` (core)** | Single nucleosome core (147 bp) | `L = 147 bp` (`[-73, +73]`) | `1.0` | `1` | `0.0068 bp⁻¹` | `[10.0, 10.6] bp` | `[7.5, 9.0]` & `[11.5, 13.5] bp` | Main lobe `[9.6, 11.1] bp` (`±Δf`, strictly inside sideband gap); exact `8.25`/`12.5` vs `10.3 bp` rejection verified by committed `CP0` `G0.1` oracle | Claim (A1/A2) coherent periodicity & chemical-map control |
| **`S1(f)` (extended)** | Multi-nucleosome array / genomic scan (Stage 2) | `L = 512 bp` (`[-256, +255]`) | `2.5` | `4` | `0.0049 bp⁻¹` | `[10.0, 10.6] bp` | `[7.5, 9.0]` & `[11.5, 13.5] bp` | Main lobe `[9.8, 10.8] bp` (`±Δf`); per `docs/audit/pass1_precp0_check.py`, sidebands rejected (`-22` to `-47 dB`), while `10.8 bp` sits at `-4.7 dB` (NOT spectrally separated) | Stage-2 array/translational scans only |

*Biophysical step channels (zero fitted parameters):* `W-S` (`A/T - C/G`), `WW-SS` (`{AA,TT,AT,TA} - {GG,CC,GC,CG}`), `TA-AT`, and `YR-RY`. All sequences undergo per-window quadratic detrending (removing low-frequency GC drift, `f < 1/40 bp⁻¹`) before tapering.

---

## 3. Authoritative Prediction & Kill-Gate Registry (Single Source of Truth — Supersedes `docs/BLUEPRINT.md` §5)

All `CP0` and `CP1` gates are defined exclusively in this table. **Every arm with reference or control data requires O.J.R. Stipulation S1 phasing plots named in the handoff.**

| Gate ID & Role | Arm / Dataset (`DEV` Split Only in `CP0`–`CP1`) | Statistic & Params | Comparator / Null & Independence Unit | Metric & Pass Threshold | Replicates | Exact Failure Outcome |
|---|---|---|---|---|---|---|
| **`G0.1` — `CP0` Synthetic Oracles (Kill / Fix Gate)** | Synthetic sequences (no real data) | `S1` (`L=147, NW=1.0, K=1`), `S_cross` (`W=67, g=12, NW=1.0, K=1`), split-window cross-fit | (1) Phase-locked `10.3 bp`; (2) Random-phase `10.3 bp`; (3) Pure Gaussian/Markov noise (naive alignment yields `~0.886σ` Rayleigh bias; cross-fit yields `0 ± 2 SE`); (4) **Narrowband sideband oracle:** `10.3 bp` passes (`on/sb >= 2.0`), while pure `8.25 bp` and `12.5 bp` sinusoids FAIL (`on/sb < 0.5`) for BOTH `S_cross` and `S1`; (5) Injected `10.8 bp` coding $\alpha$-helix killed (`p > 0.05`) by synonymous-codon null | All 5 synthetic oracles pass exact pre-registered sign/ratio bounds | `1,000` sims per noise/null oracle | **HALT `CP0`** — fix estimator/windowing before touching any real data |
| **`G0.2` — `CP0` Real-Genome Exchangeable Null & Oracle-Fail Gate (Hard Kill #1)** | `DEV` motif-free tiled windows: Human `chr22`, Yeast `DEV` chroms, *E. coli* K-12, *M. fervidus* (`N ∈ {10^3, 5×10^3, 10^4}` blocks, capped by genome size) | `S1` (`L=147, NW=1.0, K=1`) & `S_cross` (`W=67, g=12, NW=1.0, K=1`) | Strictly non-overlapping tiled blocks (`stride >= max(L, L_ACF)`), randomly split into disjoint exchangeable halves; **Oracle-fail arm:** (a) unthinned overlapping sampling AND (b) unstratified GC-shifted halves MUST fail (`FWER > 0.15`) while tiled stratified stats hold calibration | Empirical `FWER <= 0.065` (target `0.05`, binomial `SE = 0.0069` at `1,000` draws) AND genomic control `λ ∈ [0.95, 1.05]` (`λ = median(T_obs) / 0.4549` for `χ²_1`-scaled `S1` and `z²(Re[C_m])` at `1/10.3` and grid max) | `1,000` exchangeable null draws per genome × `N` tier | **HALT `CP0` (HARD KILL #1)** — do NOT advance to `CP1` until real-genome null calibration holds across all 4 genomes |
| **`G0.3` — `CP0` Spatial-ACF, Independence, Throughput & Power Lock** | Stage-1 datasets: `GSE36063`, `GSE82127` (chem + MNase), `GSE296340`, `GSE36979`, PCAWG+nonPCAWG `SBS17b`/`SBS28` | Spatial ACF (`40–5,000 bp`), Kish donor `N_eff`, post-filter `N_dev`, analytical `MDE_80%` | Pre-registered independence units (`splits/SPLIT_PROTOCOL.md`); live download URLs & sizes (`<= 15 GB` local ceiling); `umap k50 == 1.0` + TRF masking verified | Live downloads complete `<= 15 GB`; post-thinning `N_blocks >= 5,000` for dyad arms (`N_mut,thinned >= 5,000` for `SBS17b`/`SBS28`, else drop low-`N` signature); `MDE_80%` finite & achievable | Exact full-`DEV` inventory | **DROP** any underpowered arm (`N < 5,000`) or **ESCALATE** to AWS if `> 15 GB`; **HALT `CP0`** if primary datasets unavailable |
| **`G1.0` — `CP1` Positive Control (Sanity Check — NOT a Win Claim)** | `GSE36063` (yeast chemical), `GSE82127` (mouse ESC chemical) `DEV` chroms | `S1(f)` (`L=147, NW=1.0, K=1`) on `WW-SS` and `TA-AT` | Non-overlapping dyad blocks (`>= 1,000 bp` or `L_ACF`) vs. matched off-structure controls (`>= 300 bp` from any dyad) | Recover `P* ∈ [10.0, 10.6] bp`, `on/sb >= 2.0`, `p_FWER <= 0.05`, canonical `TA-AT` phase; **S1 plot** of `WW-SS`/`TA-AT` dyad profile generated & inspected | `1,000` block permutations | **HALT & DIAGNOSE BUG** — failing a textbook chemical-map positive control invalidates the pipeline (passing proves sanity only) |
| **`G1.A` — `CP1` Claim (A): Steer 9 Closure (Hard Kill for Flagship #1)** | Human `DEV` autosomes: PCAWG+nonPCAWG `SBS17b` (benchmark) & `SBS28` (target) overlaid on `GSE296340` interphase chemical dyads (sensitivity: metaphase & shared `±2 bp`; top-50% positioning score; `hg19→hg38` exact `liftOver -minMatch=1.0`) vs. `GSE36979` MNase | **(A1)** Fresh mutation-anchored `S1(f)` (`L=147, NW=1.0, K=1`); **(A2)** Context-normalized mutation rate `r(d) = O(d)/E(d)` (`d ∈ [-73,+73]`, 96-trinucleotide expected `E(d)`), `S1^mut(f)` & minor-groove cosine projection `A_rot` | **(A1)** Spatially thinned (`>= 200 bp` within donor) vs. trinucleotide-matched local controls; **(A2)** Non-overlapping dyad blocks shifted `250–500 bp` within chromosome + donor-cluster bootstrap `95%` CI; `umap k50 == 1.0` + TRF masked | For `SBS28` (and benchmark `SBS17b`) on `GSE296340`: (i) `p_FWER <= 0.05` on `[10.0, 10.6] bp`, (ii) `on/sb >= 2.0`, (iii) phase consistency `|Δφ| <= 30°` between `r(d)` and `WW-SS` minor-groove / fresh `φ̂_seq`, (iv) donor-bootstrap `95%` CI of `A_rot > 0`, AND (v) **S1 overlay plot** (`r(d)` vs. `GSE296340` `WW-SS` & `GSE36979` MNase) confirmed by O.J.R. | `1,000` block-shift permutations + `1,000` donor bootstraps | **KILL Claim (A) / Flagship #1** (write honest negative finding on Steer 9 chemical-dyad closure; note cell-type mismatch plainly; do NOT rescue with vs-background hits) |
| **`G1.B` — `CP1` Claim (B): `S_cross` Validation vs. Phase-Invariant Incumbents (Hard Kill for Stage-2 Rust Engine)** | `GSE36063` (yeast chem), `GSE82127` (mouse ESC **chemical AND same-cell MNase** — real biological jitter!) `DEV` chroms | `S_cross(f)` (`Re[mean C_m(f)]`, `W=67, g=12, NW=1.0, K=1`) across 4 step channels | **Matched off-structure controls** (`>= 300 bp` from any dyad, `umap k50 == 1.0`, TRF-masked, GC/AT/3-mer matched) & **3 real incumbents:** (1) control-subtracted averaged periodogram (`L=147, NW=1.0, K=1`), (2) dinucleotide ACF at lags `10/20/30` minus off-phase `5/15/25` & control ACF, (3) `META_PLAN` §3.7 Rule 7 Composition-Cubic + 3-mer baseline (`S1` shown as coherent reference) | On `GSE82127` **real MNase** (and `GSE36063`/`GSE82127` chem): (i) on- vs. off-structure `p_FWER <= 0.05` & `on/sb >= 2.0`, (ii) strictly positive 5-fold chrom-block CV `ΔLL > 0` above Composition-Cubic + 3-mer baseline, (iii) beats BOTH periodogram and lag-10/20/30 ACF by **`>= +0.02` held-out AUROC OR `>= +15%` relative block-standardized `z`-score** at matched `FWER <= 0.05` (`95%` block-bootstrap CI `> 0`), AND (iv) **S1 phasing & spectrum plots** (`S_cross`, `S1`, periodogram, ACF on chem vs. MNase vs. off-structure) inspected by O.J.R. | `1,000` block permutations + `1,000` block bootstraps + 5-fold chrom-block CV | **KILL Stage-2 Sovereign Rust `S_cross` Engine** (write `KILL_REPORT.md` for `S_cross` spin-off; if Claim (A) passed, close Steer 9 cleanly in Python/WEFT-v1 without Stage-2 Rust engineering) |

*Rule-of-thumb `N_dev` floors reconciled (`Steer 10`):*
- `N_dev >= 10,000` (`META_PLAN.md` §3.7 Rule 1): required only before allowing double-axis splits — never triggered here because all splits are single-axis (`splits/SPLIT_PROTOCOL.md`).
- `N_dev >= 2,000` (`META_PLAN.md` §3.7 Rule 1): general floor for blind `9-df` whole-matrix scans.
- **`N_dev >= 5,000` (`weft-phase` Stage-1 floor):** track-specific minimum post-filter independent blocks (`N_blocks`) for dyad arms and post-thinning mutations (`N_mut,thinned`) for `SBS17b`/`SBS28` on `DEV`.

---

## 4. Stage 1 — Zero-Rust Fast-Kill Funnel (`Pre-CP0` → `CP0` → `CP1`)

### Checkpoint `Pre-CP0` — Scope & Direction Review (ACTIVE — `AUDIT_DEBT = RED`)
- [x] Claude Fable Pass 1 scope & direction audit (`25ce32e`) + O.J.R. triage (`fbb11d2`).
- [x] Address Pass 1 steers `1–7` (Steer 6 narrowed) and `9–10`, embed O.J.R. Stipulation S1, and submit `docs/audit/HANDOFF_PRE_CP0.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Wait for Claude Fable Pass 2 verification + O.J.R. sign-off before staging data or writing `CP0` code.

### Checkpoint `CP0` — Locked Splits, Live Downloads, Spatial-ACF / Effective-$N$ & Null-Oracle Lock
- [ ] Verify live downloads, exact genome builds, cleavage mutant / file formats (including `GSE296340` GEO series page), and disk sizes (`<= 15 GB` local ceiling; escalate to AWS if exceeded).
- [ ] Deterministically generate and SHA256-hash `DEV` / `VAL_DEV` / `VAULT_FINAL` manifests in `splits/SPLIT_PROTOCOL.md` (`VAULT_FINAL` exclusion guard as first statement in every parser loop) **before inspecting any positive discovery readouts**.
- [ ] Measure genomic spatial ACF (`40–5,000 bp`), Kish donor `N_eff`, post-filter `N_blocks` / `N_mut,thinned`, and analytical `MDE_80%` for every Stage-1 arm (`G0.3`).
- [ ] Run `G0.1` (5 synthetic oracles incl. Rayleigh bias proof and narrowband `8.25`/`12.5` vs `10.3 bp` sideband oracle) and `G0.2` (real-genome exchangeable nulls on human `chr22`, yeast `DEV`, *E. coli*, *M. fervidus* across `1,000` draws + overlapping/GC-unstratified oracle-fail checks).
- [ ] Produce baseline reference-control plots (O.J.R. Stipulation S1) for null/synthetic checks.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. sign-off before running `CP1`.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only)
- [ ] Execute Stage-1 smoke tests using **Fast Python/NumPy/SciPy DSP prototype (`L <= 147`, Slepian `S1(f)` + `S_cross(f)`, 4 step channels, split-window cross-fit) + frozen `WEFT v1.0.0` (ZERO Rust forks in Stage 1)**:
  1. **`G1.0` Positive Control:** Chemical maps (`GSE36063`, `GSE82127`) `P*`, `TA-AT` phase, and S1 reference plots.
  2. **`G1.A` Claim (A) — Steer 9 Closure:** Fresh `SBS17b`/`SBS28` sequence periodicity (`A1`) + context-normalized chemical-dyad overlay on `GSE296340` vs. MNase `GSE36979` (`A2`) + S1 overlay plots.
  3. **`G1.B` Claim (B) — `S_cross` vs. Phase-Invariant Incumbents:** On- vs. matched off-structure controls on `GSE36063`, `GSE82127` chemical, and `GSE82127` same-cell MNase against averaged periodogram, lag-10/20/30 dinucleotide ACF, and Composition-Cubic + 3-mer baseline + S1 plots.
- [ ] Evaluate `G1.A` and `G1.B` honestly against the registry above (zero moving goalposts; O.J.R. visual inspection of all S1 plots).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If BOTH `G1.A` and `G1.B` KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If `G1.A` PASSES but `G1.B` KILLED:* Close Steer 9 cleanly as a lightweight Python/WEFT-v1 addendum; do NOT build Stage-2 Rust `S_cross` engine.
  - *If `G1.B` PASSES (with or without `G1.A`):* Unlock Stage 2 below.

---

## 5. Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement Stage-2 engine: Sovereign specialized Rust DSP crate inside `weft-phase` (`[u64; 16]` `L <= 512`, banded local Order-2 `|i-j| <= 4`, Slepian `S1` & `S_cross`, split-window circular mixtures, STFT envelopes, TRF/synonymous-codon armor; optional joint `(f, Δφ0)` multi-gap estimator only if pre-registered with continuous-sinusoid oracle).
- [ ] Lock Stage-2 dataset splits in `splits/SPLIT_PROTOCOL.md` (breaks/TEs, GTDB clades, Zoonomia loci, NCAP-SELEX) before any Stage-2 discovery.
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full `DEV` + `VAL_DEV` discovery, Habitat #5 chromatin-model auditing (`NuPoP v2`, `DNAcycP2`, `ChromBPNet`, `AlphaGenome`), DNA breaks/stitched-TEs, and Tree-of-Life/Zoonomia sweeps (mandatory AWS spot for `> 12T × 1h`, `> 10 GB` VRAM, or `> 15 GB` data). Note: any prokaryote histone vs. histone-less analysis must respect phylogenetic clade effective `N` (20-genome panel is descriptive only; full GTDB requires clade-transition blocking).
- [ ] Generate Fisher power / `MDE_80%` certificates, confounder ablations, and O.J.R. Stipulation S1 reference plots; verify zero hard-coded branches and purge stale claims.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## 6. Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL`.
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_phase_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_phase_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, S1 plot verification, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub.

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md`.
- **2026-12-01 (Post-Chimera Update):** Added `META_PLAN.md` §3.7 Rules 1–6 (`CP0` `N`/`MDE_80%`, mappability/repeat/3-mer baselines, anti-saturation geometric gate, live download check, first-line vault guard).
- **2026-12-02 (Post-Microbe/Epidemiology Update):** Added `Pre-CP0` Fable Scope & Direction Review gate, `META_PLAN.md` §3.7 Rules 7–9 (composition-cubic baseline, spatial-ACF thinning, clade effective-$N$, held-out `ΔLL`), and dual Credibility-Pillar / Moonshot-Hedge role.
- **2026-12-02 (Pre-CP0 Pass 1 Steer Closure):** Addressed Claude Fable Pass 1 Steers `1–7` (Steer 6 narrowed) and `9–10` plus O.J.R. Stipulation S1: split base case into independently gated Claim (A) (Steer 9 closure, fresh re-measurement + `GSE296340` chemical dyad overlay with full pre-registration) and Claim (B) (`S_cross` vs. control-subtracted periodogram & lag-10/20/30 ACF on real chemical/MNase maps); fixed `S_cross` (`W=67, g=12, NW=1.0, K=1`) and `S1` (`L=147, NW=1.0, K=1`) bandwidths + added `8.25`/`12.5` vs `10.3 bp` sideband oracle; removed `Δφ0` from Stage 1; consolidated all gates into one authoritative Prediction & Kill-Gate Registry; deferred non-gating Stage-2 arms and reconciled rule numbering, `N_dev` floors, and literature/wording boundaries.
