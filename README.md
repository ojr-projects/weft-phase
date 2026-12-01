# WEFT-Phase

**Map-Free Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 under the cross-model adversarial auditing Meta-Plan (`docs/META_PLAN.md`).*

---

## Overview
- **Portfolio Blueprint Score:** `8.0 / 10` (see [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md))
- **Stage-1 Engine (`CP0`–`CP1`):** Fast Python/NumPy/SciPy DSP prototype (`L <= 512`, Slepian `S1(f)` + `S_cross(f)`, `TA-AT` hinge, split-window cross-fit, synonymous-codon null) + frozen `WEFT v1.0.0` (ZERO Rust forks in Stage 1)
- **Stage-2 Engine (`CP2+`, gated on `CP1` survival):** Sovereign specialized Rust DSP crate inside `weft-phase`: `[u64; 16]` `L <= 512`, banded local Order-2 (`|i-j| <= 4`), multi-taper `S1` & `W^2`-boosted `S_cross` + anchor phase-jump `Δφ0`, split-window circular von Mises + uniform mixtures, STFT envelopes, TRF/synonymous-codon armor
- **Primary Public Datasets:** Chemical dyads: Yeast `GSE36063`/`GSE97290`, Mouse `GSE82127`, **Human HeLa `GSE296340`** vs MNase `GSE36979`; PCAWG/nonPCAWG (already cached!) + END-seq `GSE99197` + SPO11 `GSE84689` + RID v2.0 HIV/MLV + stitched-flank L1/Alu; Zoonomia 241-mammal HAL + GTDB Histone-Archaea/Asgard vs Crenarchaeota/Dinoflagellate/Bacteria; NCAP-SELEX `PRJEB22684` + `DNAcycP2`/`NuPoP`
- **Compute Policy:** Stage 1: Local (`<= 12T / 1h` on chemical maps, PCAWG, 20-genome prokaryote pilot). Stage 2 Zoonomia 806 GB HAL `hal2maf` extraction, full GTDB Tree-of-Life, or `AlphaGenome`/`ChromBPNet` GPU audits: **mandatory AWS spot box**!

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
