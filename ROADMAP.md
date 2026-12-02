# Master Roadmap & Kill-Gate Registry — `WEFT-Phase`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** Initial repository scaffold complete (`CP0` not yet started).
> - **AUDIT_DEBT:** `GREEN` (see `AUDIT_STATE.md`).
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` & `/home/oliver/code/WEFT/data/` (check before downloading anything!).
> - **Standing Rule:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

### Strategic Role & `Pre-CP0` Scope Review Gate (Updated 2026-12-02)
- **Dual Portfolio Role (Asymmetric Hedge):**
  1. **Base Case (High Probability — Feeds Main Published Paper):** Close WEFT v1 Steer 9 directly on human chemical dyads (`GSE296340`), prove jitter-invariant `S_cross(f)` recovery on chemical-map positive controls (`GSE36063`/`82127`/`296340`) + `SBS17/28` + selected break/TE controls, and feed Habitat #5 (`NuPoP v2`/`DNAcycP2` chromatin auditing) straight into `weft-audit`.
  2. **Upside Moonshot Case:** If Stage-1/2 nails DNA breaks/stitched-TEs and/or synonymous-codon-controlled Tree-of-Life + Zoonomia 240-mammal compensatory phase conservation, elevate `weft-phase` into a co-headline or standalone flagship biology paper!
- **MANDATORY FIRST STEP — `Pre-CP0` Scope & Direction Review (Claude Fable):** Before coding `CP0`, submit a concise `Pre-CP0` scope review to Claude Fable (mirroring `weft-epidemiology`'s high-leverage Pass 1 pre-`CP0` audit!) specifically stress-testing:
  1. **Spatial-ACF Thinning & Phylogenetic Effective-$N$ (`META_PLAN.md` §3.7 Rule 8):** Measure genomic spatial ACF across neighboring nucleosomes (`40–5,000 bp`) and phylogenetic clade independence across the 20-genome prokaryote panel / Zoonomia BEFORE `CP1` so effective $N$ and null calibration cannot collapse like `weft-microbe` 3B / `weft-epidemiology`!
  2. **Link-Additive + Composition-Cubic Baseline (`Rule 7`):** Verify that narrowband 10.3-bp spectral peaks vs. adjacent sidebands (`7.5–9.0` & `11.5–13.5 bp`) strictly outperform a window-composition cubic + 3-mer baseline and add strictly positive held-out signal (`Rule 9`).

---

### Post-Chimera `CP0` / `CP1` Restructure (2026-12-01)
- **Single-Axis Splitting Only + `N >= 5,000` Floor for `CP1`:** Never double-split chromosomes × donors (which caused a 100× collapse in `weft-chimera`!). Drop any rare somatic DBS/ID/SV signature with `< 5,000` post-filter `DEV` events from `CP1` — focus `CP1` squarely on high-$N$ anchors: chemical dyads (`GSE36063`, `GSE82127`, human `GSE296340`), major SBS17b/28, END-seq/SPO11 DSBs, stitched L1/Alu, and the 20-genome prokaryote panel.
- **Anti-Saturation Narrowband Sideband Gate:** Never accept broadband spectral significance vs. genome background! Every 10.3-bp rotational claim MUST demonstrate a **narrowband peak at $P \in [10.0, 10.6]$ bp strictly elevated above adjacent sidebands ($P \in [7.5, 9.0]$ and $[11.5, 13.5]$ bp)** after `umap k50 == 1.0` + TRF/RepeatMasker + 1-line distinct-3-mer complexity matching in `CP0`.
- **`CP0` Throughput Lock:** Verify live downloads for `GSE36063`, `GSE82127`, `GSE296340`, `GSE36979`, `GSE99197`, and the 20 GTDB prokaryotes during `CP0` (keeping Stage 1 `100%` local; Zoonomia 806 GB HAL stays strictly Stage 2 on AWS!).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [ ] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL`) **before inspecting any positive discovery data**.
- [ ] Verify shared local references (`/home/oliver/data/weft_shared/`) and stage minimal Stage-1 datasets (`<= 15 GB` local scratch; escalate larger downloads to AWS).
- [ ] Build & run the **real-genome exchangeable null panel + oracle-fail tests**:
  - 5 synthetic oracles (incl. Rayleigh bias proof: naive alignment `~0.886σ` vs split-window `0 ± SE`, and 10.8-bp amphipathic `α`-helix killed by synonymous-codon null!) + real exchangeable genomic nulls (`chr22`, yeast, *E. coli*, *M. fervidus* at `N = 10^3..10^5`: `FWER <= 0.05`, `λ ∈ [0.95, 1.05]`).
- [ ] Benchmark trivial baseline + comparator positive control (`docs/DEV_INSIGHTS.md` §3.5).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. triage before touching real positive data.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only)
- [ ] Execute Stage-1 smoke tests using **Fast Python/NumPy/SciPy DSP prototype (`L <= 512`, Slepian `S1(f)` + `S_cross(f)`, `TA-AT` hinge, split-window cross-fit, synonymous-codon null) + frozen `WEFT v1.0.0` (ZERO Rust forks in Stage 1)**:
1. Chemical maps (`GSE36063`/`GSE82127`): recover `P* = 10.2–10.3 bp`, `TA-AT` phase, 147-bp STFT edge.
2. **Jitter Stress Test (`σ = 5 bp` on `GSE82127`):** `S_cross` retains `> 80%` power where `S1`/`mutperiod` lose 99%!
3. **Steer 9 Closure:** Overlay `SBS17b`/`SBS28` onto human chemical dyads `GSE296340` vs MNase `GSE36979`.
4. 3-Pillar comparator smoke vs `mutperiod` + `DNAcycP2` + `NuPoP` + Markov-periodogram (must win clearly on `>= 2/3` pillars).
- [ ] Evaluate every pre-registered Hard Kill Criterion in `docs/BLUEPRINT.md` honestly (zero moving goalposts!).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO:* Unlock Stage 2 below.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine: **Sovereign specialized Rust DSP crate inside `weft-phase`: `[u64; 16]` `L <= 512`, banded local Order-2 (`|i-j| <= 4`), multi-taper `S1` & `W^2`-boosted `S_cross` + anchor phase-jump `Δφ0`, split-window circular von Mises + uniform mixtures, STFT envelopes, TRF/synonymous-codon armor**.
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; verify zero hard-coded branches and purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL`.
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_phase_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_phase_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md` (`CP0` ready).
- **2026-12-01 (Post-Chimera Update):** Added 6 universal `META_PLAN.md` §3.7 safeguards (`CP0` `N`/`MDE_80%`, mappability/repeat/3-mer baselines, anti-saturation geometric gate, live download check, first-line vault guard) + track-specific `CP0`/`CP1` restructures.
- **2026-12-02 (Post-Microbe/Epidemiology Update):** Added `Pre-CP0` Fable Scope & Direction Review gate, `META_PLAN.md` §3.7 Rules 7–9 (spatial-ACF thinning, clade effective-$N$, composition-cubic baseline), and dual Credibility-Pillar / Moonshot-Hedge role alongside `weft-audit`.
