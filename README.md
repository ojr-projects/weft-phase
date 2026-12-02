# WEFT-Phase

**Map-Free Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 under the cross-model adversarial auditing Meta-Plan (`docs/META_PLAN.md`).*

---

## Overview
- **Authoritative Stage-1 Plan & Kill Gates:** [`ROADMAP.md`](ROADMAP.md) (supersedes historical design estimates in [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md))
- **Independently Gated Stage-1 Claims:**
  - **Claim (A) — Steer 9 Closure:** Fresh re-measurement of `SBS17b` (gating signature, clearing `N_donors,eff >= 15`) and `SBS28` (per-donor descriptive secondary arm + `SBS17b`-negative contamination control) sequence periodicity and direct context-normalized overlay onto human H4S47C chemical nucleosome dyads (`GSE296340`, preprint-stage HeLa S3 interphase/metaphase chemical map, bioRxiv `10.1101/2025.11.11.687715`, verified `GRCh38`/`H4S47C` directly from GEO) alongside descriptive MNase (`GSE36979`).
  - **Claim (B) — Phase-Invariant `S_cross(f)` Validation:** Benchmarking disjoint-window cross-spectral coherence (`W = 67, g = 12, NW = 1.0, K = 1`) on yeast (`GSE36063`) and mouse ESC chemical + same-cell MNase (`GSE82127`) dyads against composition-matched off-structure controls and real phase-invariant incumbents (control-subtracted averaged periodogram, lag-10/20/30 dinucleotide autocorrelation, and composition-cubic + 3-mer baseline).
- **Stage-1 Engine (`CP0`–`CP1`):** Fast Python/NumPy/SciPy DSP prototype (`L = 147` core Slepian `S1(f)` + `W = 67, g = 12` `S_cross(f)`, 4 biophysical step channels incl. `TA-AT`, split-window cross-fit, synonymous-codon null; `Δφ0` removed from Stage 1) + frozen `WEFT v1.0.0` (ZERO Rust forks in Stage 1).
- **Stage-2 Engine (`CP2+`, strictly gated on `CP1` Claim B survival):** Sovereign specialized Rust DSP crate inside `weft-phase`: `[u64; 16]` `L <= 512`, banded local Order-2 (`|i-j| <= 4`), multi-taper `S1` & `S_cross`, optional joint `(f, Δφ0)` multi-gap estimator for pre-existing host-sequence phase discontinuities (only after a Stage-2 continuous-sinusoid oracle), split-window circular von Mises + uniform mixtures, STFT envelopes, TRF/synonymous-codon armor.
- **Stage-1 Datasets:** Yeast chemical dyads `GSE36063`; Mouse ESC chemical + same-cell MNase `GSE82127`; Human preprint-stage HeLa S3 interphase/metaphase chemical dyads `GSE296340` vs. MNase `GSE36979`; PCAWG + non-PCAWG `SBS17b`/`SBS28` (already cached locally); *E. coli* K-12 & *M. fervidus* (`CP0` exchangeable null-calibration genomes only).
- **Deferred Stage-2 Datasets (`CP2+`, gated on `CP1`):** `GSE97290`, END-seq `GSE99197`, SPO11 `GSE84689`/`GSE85253`, RID v2.0 HIV/MLV, stitched-flank L1/Alu, GTDB prokaryotes, Zoonomia 241-mammal HAL, NCAP-SELEX `PRJEB22684`, and `NuPoP v2`/`DNAcycP2`/`ChromBPNet`/`AlphaGenome` Habitat #5 audits.
- **Compute Policy:** Stage 1 runs locally within the hard ceiling (`<= 12T / 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `<= 15 GB` raw scratch; exact Stage-1 download footprint measured directly in `CP0` and escalated to AWS if `> 15 GB`). Stage-2 Zoonomia `806 GB` HAL `hal2maf` extraction, full GTDB Tree-of-Life, or `AlphaGenome`/`ChromBPNet` GPU audits: **mandatory AWS spot box**.

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md)
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Running Audit Log:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (If Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_phase_technical_report.pdf`)
2. Development & Process Report (`paper/weft_phase_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP1`, closes cleanly with an honest 1-page `KILL_REPORT.md`.)*

## License
MIT (see [`LICENSE`](LICENSE)).
