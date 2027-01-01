# NOTICE: CURRENT MANUSCRIPT RETIRED — PIVOT TO `Corduroy` TOOL MANUSCRIPT

> **STATUS:** **RETIRED / ARCHIVED FOR REFERENCE (2026-12-13, O.J.R. Directive)**
> **DO NOT** continue editing `draft.md`, `weft_phase_manuscript.tex`, `weft_phase_manuscript.pdf`, `outline.md`, or `FIGURE_SPEC.md` under the old biological-survey framing.
> All existing files in `manuscript/` are preserved intact strictly as historical archive and fallback (if the next development phase does not pan out, we will park the expansion and revisit cleanly).

---

## 1. New Paper Identity & Framing: `Corduroy`

- **New Paper Type:** **TOOL MANUSCRIPT** — the entire paper is about the tool itself, its statistical/signal-processing engine, validation, calibration, performance, and biological demonstrations.
- **New Tool Name:** **`Corduroy`** — named after the ridged fabric: *many small grooves all lined up to average over*, directly capturing how the tool pools thousands of genomic events aligned across the periodic 10.3 bp DNA grooves / nucleosome ridges.
- **Park / Fallback Condition:** If the upcoming Rust translational-positioning expansion does not produce strong, clean, well-calibrated results, we will **park** that feature rather than force it.

---

## 2. New Execution Plan

### Stage 1 — Byte-Identical, Cleanly Optimised Rust Core (`Corduroy`)
1. Translate the **core CPU-bound engine** of `weft_phase v1.1.0` (`1:K` K-twins matching, `[200, 1500]` sparse fallback, `proj_gls_batch`, Slepian narrowband spectra, and macro-block sign-flip / bootstrap inference) into a **sovereign Rust crate** inside this repository (never mutating frozen `~/code/WEFT`), packaged as a **Python extension package (e.g. PyO3/maturin) and/or standalone Rust CLI**.
2. Enforce **byte-identical / strict numerical parity** against the validated Python `v1.1.0` implementation.
3. Make it **generally well optimised** (clean parallelism, memory layout, zero wasteful allocations), **without spending excessive time over-optimising** micro-kernels before moving into the new scientific features.

### Stage 2 — Rust-Native Translational Nucleosome Positioning Investigation (All 4 Categorical Questions)
Build and test the new translational positioning features directly in Rust (widened windows e.g. `±250 bp`, non-overlapping twin bands e.g. `±[600, 2000]` bp, coherent 10.3 bp STFT envelope + incoherent `|Z|²` 10.3 bp power excess + concordant twin-subtracted GC / poly(dA:dT) profile + `AA`/`TT` strand polarity, validated against physical `GSE296340` human interphase dyads, fly `S2` dyads, naked controls, and real-genome nulls) to systematically test **all four categorical positioning questions**:

1. **Core vs. Linker:** Is a pooled set of genomic regions/events predominantly on nucleosome cores, in linker regions between adjacent nucleosomes, or occupancy-agnostic?
2. **Oriented distance to the dyad:** For directional / strand-oriented events (e.g., cfDNA 5′ ends, strand-specific cuts, TSSs, directional motifs), where is the nearest nucleosome core/dyad along `[-200, +200]` bp?
3. **Unoriented translational footprint shape (Dyad-centered vs. Core-wide vs. Linker):** Can the pooled envelope width and central-vs-flanking morphology distinguish dyad-locked, core-wide, and linker-enriched distributions?
4. **Exact unoriented coil / SHL position:** Test empirically whether any subtle internal sequence signal (e.g., twist-frequency gradient or dinucleotide profile) resolves average position around the 147 bp coil on unoriented events—or cleanly establish and quantify its identifiability limit.

### Stage 3 — Unified `Corduroy` Tool Manuscript
- **Combine** the validated **`1:8` K-twins rotational phasing results** (`v1.1.0` across `VAULT_FINAL`, Track 5 cross-phylum, and Track 6 healthy cfDNA) with the **Rust `Corduroy` engine** and any **validated translational positioning capabilities** from Stage 2 into a single cohesive tool manuscript.
- **Scope Pruning Permitted:** Lower-priority secondary analyses or arms from the retired manuscript may be dropped as needed to keep the `Corduroy` tool paper focused, cohesive, and cleanly scoped.
- **`Corduroy` Visual Plotting Directives (see `docs/MANUSCRIPT_PROTOCOL.md` §1):** Scale the number of overlaid phase curves by visual consistency/clutter rather than a fixed cap (e.g., ~99 tight low-noise strands are encouraged), and feature signature isometric 3D ridged "grill" comparisons of `+/-` signals across varied comparisons/descriptors with a restrained, subtle corduroy-like ridge texture.
- **Cancer Mutational Signature Paired Square Heatmaps:** Include a top-down monochrome (black–white) local `[-73, +73]` bp phasing matrix of all cancer SBS signatures (`Corduroy` map-free `A1`, template-oriented so bright/dark 10.3 bp stripes align in phase, row-sorted by hierarchical clustering) placed side-by-side in the exact same row order next to the matching monochrome experimental physical nucleosome dyad mutation-rate matrix (`A2`, `GSE296340` human interphase H4S47C chemical dyads).
