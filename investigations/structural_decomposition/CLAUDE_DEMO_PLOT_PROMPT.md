# Prompt for Claude Opus 5.5 — `Corduroy` Stage 2B Demo Figures (`DEV`-Only)

> **Usage Note:** Copy everything inside the block below directly to **Claude Opus 5.5**. Per `docs/MANUSCRIPT_PROTOCOL.md` §1 (Division of Craft), this prompt gives you full creative authority over visual design, palette, typography, and layout while strictly anchoring every panel to verified `DEV`-only JSON outputs.

---

```markdown
You are designing **two (or three) exploratory demo composite figures** for the `Corduroy` map-free nucleosome geometry & structural-decomposition pipeline (`weft-phase` repo).

## Scope & Governance Guardrail (CRITICAL)
- All data below come **strictly from `hg38 DEV` (`chr1,3,5,7,9,11,13,15,17,19,22`)**. Zero `VAL_DEV` or `VAULT_FINAL` data exist in these files, and this Stage 2B biological slate is currently queued for external Claude Fable `DEV` audit prior to replication.
- Label figures clearly as **Exploratory Demo (`hg38 DEV` only)** and follow all visual-craft principles in `docs/MANUSCRIPT_PROTOCOL.md` §1 (especially the **"Shape of the Data"** panorama, **signature `Corduroy` isometric 3D ridgeline / "grill" motif** with subtle fabric/ridge texture, **inner-mechanism exposure**, chart-type variety, CVD-safe semantic color, and **baked-in for-dummies legends directly beneath each composite image at axis-label font size**).
- You have **complete creative freedom** over layout geometry, color palette, viewing angle, ridge elevation/spacing, typography, and matplotlib/Cairo craftsmanship. Read the actual JSON files first and inspect every rendered image visually before finalizing.

---

## Verified Source Data Artifacts (Repo Paths & Exact Keys)

1. **`investigations/structural_decomposition/results/stage2b_demo_plot_data.json`** (primary Stage 2B structural-decomposition + new `DEV` biology export):
   - `oracles_and_null`:
     - `pure_dev_null_50rep`: 50-replicate `hg38 DEV` pure null calibration (`fpr_rot_block_het=0.02`, `fpr_rot_lorenz_top10=0.02`, `fpr_rot_spatial_fwer=0.10`, `fpr_axial_2phi=0.04`, `fpr_incoh_q=0.02`, `fpr_incoh_block_het=0.14`, `fpr_incoh_lorenz_top10=0.10`, `fpr_incoh_spatial_fwer=0.04`).
     - `Oracle_Uniform_100pct`, `Oracle_Uniform_10pct`, `Oracle_Hotspot_10pct`, `Oracle_Opposite_50_50`: planted `GSE296340` spike-ins cleanly separating diffuse vs. hotspot vs. phase-cancelling signals (`rot_a1`, `q1_incoh`, `q1_gc`, `rot_cancellation`, `density_tiers`).
   - `isometric_ridgeline_arms` (**30 arms**: `17` core `DEV` tracks + `13` Datasets 1–3 tracks):
     - Each arm provides:
       - `rot_block_z_centers` (`41` bin centers over `[-5.0, +5.0]`), `rot_block_z_density`, `incoh_block_z_density`: domain/block standardized Z distributions (`100-kb` domains / `10-kb` sub-blocks) ready for isometric stacked ridgeline ("corduroy grill") plotting.
       - `rot_i2_pct`, `rot_p_het`, `rot_p_spatial`, `rot_pooled_z`
       - `lorenz_curve`: `21` quantiles (`block_frac`, `obs_cum_share`, `null_mean_share`, `null_p95_share`) showing deviation above `10-kb` sub-block shuffle expectation.
       - `spatial_acf`: `4` coordinate distance bands (`100–300 kb`, `300 kb–1 Mb`, `1–3 Mb`, `3–10 Mb`).
       - `density_tiers`: `4` pre-thinning `±500 bp` raw event density strata (`singleton_d1`, `low_d2_3`, `medium_d4_10`, `dense_d11plus`), each carrying scalar readouts (`n_events`, `rot_amp_f0`, `rot_phi_deg`, `rot_snr_z`, `rot_incoh_q_mean`, `q1_p_coh_cmf`) plus `81`-point STFT profiles (`x_stft` across `[-200, +200]` bp, `p_coh_81`, `delta_p_incoh_81`, `delta_gc_smooth15_81`).
       - `rot_cancellation`: `coh_z`, `incoh_q_z`, `incoh_q_p`, `coh_to_incoh_ratio`, `axial_2phi_z`, `axial_2phi_p` *(note: raw `axial_2phi_p` also triggers on strong unimodal `0°/180°` tracks, so opposite-phase cancellation is defined by `coh_to_incoh_ratio < 0.25` + `incoh_q_p <= 0.01`, with `axial_2phi_p <= 0.01` distinguishing antipodal bimodal mixtures from uniform phase scatter)*.
   - `new_datasets_scan` (**13 arms** from Datasets 1–3 on `DEV`: `XRseq_*`, `eG4_*`, `Inactive_PQS`, `PROseq_*`):
     - `Q1`–`Q4` metrics plus `x_stft`, `p_coh`, `delta_p_incoh`, `delta_gc_smooth15_81`.
   - `compartment_attributions` (**30 arms**):
     - Spearman correlations (`c_rot`, `c_incoh`, `c_gc`, `c_pcoh_cmf`) vs `raw_density_1kb`, `block_gc`, `near_tss`, `exonic`, `ctcf_bound`, plus `stratum_means`.
   - `novel_biology_candidates`: automated summary flags.

2. **`investigations/structural_decomposition/results/stage2b_dev_results.json`**:
   - Contains full metadata (`meta`), plus `donor_summary` on somatic tracks (`SBS17b`: `282` donors, `i2_pct=63.6%`, `p_donor_het=0.010`; `SBS7a`: `174` donors, `i2_pct=16.6%`, `p=0.020`; `SBS5`: `2,170` donors, `i2_pct=4.0%`, `p=0.119`).

3. **`investigations/translational_positioning/results/stage2_dev_results.json`** (for Stage 2 translational context in the "Shape of the Data" panorama):
   - Keys: `B_q1_q3_arms` (`26` unoriented arms), `C_q2_oriented` (`19` strand-oriented arms), `D_q4_shl_ladder` (`10` arms).

---

## Abstract Scientific Messages to Convey (Select the Sharpest Structure Yourself)

1. **Demo Composite 1 — "Shape of the Data" Panorama & Inner-Mechanism Structural Decomposition (Signature `Corduroy` Isometric Ridgeline / "Grill" Showcase):**
   - Give the reader a panoramic empirical map of what pooled genomic tracks actually look like underneath a single aggregate Z-score: diffuse genome-wide nucleosome signals (`GSE296340`, `GSE36979`) vs. true `100-kb` spatial/domain hotspots (`Oracle_Hotspot_10pct`, mild `HIV-1`/`MLV` domain structure) vs. `SBS17b`'s striking paradox (genomically uniform at `100-kb` `I2=0.7%` yet driven by `donor I2=63.6%` AND monotonic `±500 bp` pre-thin density amplification from `singleton_d1` to `low_d2_3` to `medium_d4_10`) vs. phase cancellation (`Oracle_Opposite_50_50`, hidden incoherent `cfDNA_IH02_Mono_Mid` separating blurred nucleosomes from `CTCF`/`NRF1` nulls).
   - Anchor this composite around an **isometric 3D ridgeline / "corduroy grill" representation** of block-Z distributions and/or density-tier STFT landscapes, revealing how `Corduroy`'s decomposition separates genuine biology from hotspot illusions and destructive interference.

2. **Demo Composite 2 — Candidate Novel `DEV` Biology Highlights & Inner Geometry Contrasts:**
   - Tell the biological story emerging from the Datasets 1–3 scan alongside `DEV` compartment flips:
     - **Elongating vs. Paused Pol II (`PRO-seq GSE89230`):** Intragenic elongating Pol II carries crisp `10.5-bp` rotational nucleosome periodicity plus significant hidden incoherent power (`NHS` & `HS30`), whereas promoter-paused Pol II is completely nucleosome-free (`OCCUPANCY_AGNOSTIC_NULL`).
     - **Folded `eG4` vs. Unfolded `Inactive_PQS` (`GSE133379`):** Canonical G4 motifs away from cellular G4P peaks preserve `10.5-bp` rotational phasing (`pCoh=+0.0168`, `Q4 r2=0.433`), whereas in-cell folded `eG4` peaks collapse rotational phasing `~8x` (`eG4_Constitutive` `pCoh=-0.0008`) alongside GC core elevation (`dGC=+0.0326`).
     - **Compartment & Polarity Contrasts:** Chemical (`GSE296340`) vs. MNase (`GSE36979`) GC-isochore rotational sign flip (`block_gc rho=+0.0657` vs `rho=-0.0532`), and `XR-seq` (`25-bp` binned, below rotational Nyquist) opposite `Q2` repair-arm polarity (`CSB GG-NER` vs `XPC TC-NER`).

## Output Location
- Place demo plotting script(s) and high-res PNG/PDF outputs inside `investigations/structural_decomposition/demo_figures/` (create directory if needed) so they remain cleanly separated from Stage 1 frozen `figures/` until post-`VAULT_FINAL` Mode C (`M2`).
```
