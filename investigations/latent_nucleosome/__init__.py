"""Latent Nucleosome Coordinates — Increments 1–3 Public Package API.

Unifies Increment 1 (split guard, FieldManifest, 0-based half-open coordinates,
RC-even canonical gauge, half-base complex interpolation, annotation-blind Slepian
DPSS field projection, lossless 147-bp composition tracks, and 256-bp halo chunk
tiler), Increment 2 (column-stochastic assay PSF kernel, feasibility gate, single-path
probability-convolved conditional multinomial fitter, buffered 100-kb block CV,
real-genome nulls, 91-period scan, and 6 broken oracles), and Increment 3 (support-
corrected posterior circular moments, posterior-vs-moment links, common-hole motif
exclusion, MCMC-S3 synonymous residual, and disjoint-tract phase transport).
"""
from __future__ import annotations

from investigations.latent_nucleosome import (
    assay_kernel,
    circular_queries,
    conditional_fit,
    coordinates,
    field_projector,
    guard_and_manifest,
    oracles_and_nulls,
)
from investigations.latent_nucleosome.assay_kernel import (
    AssayKernel, PSFComponent, ShiftScoreMap, build_core_edge_cut_mask,
    check_dyad_symmetry, default_psf_halo_bp, evaluate_assay_feasibility_gate, fit_cut_end_log_bias,
)
from investigations.latent_nucleosome.circular_queries import (
    CircularMomentsResult, CommonHoleFieldResult, PosteriorLinkComparisonResult,
    berger_iut_disk_tost, block_hotelling_t2_test, compute_block_mean_and_cov_2d,
    evaluate_posterior_vs_moment_link, measure_disjoint_tract_transport,
    posterior_circular_moments, recompute_common_hole_field, synonymous_residual_ww_ss,
)
from investigations.latent_nucleosome.conditional_fit import (
    BlockedCVResult, FittedConditionalModel, ForwardScoreResult, MODEL_KINDS,
    TileBatch, TileRecord, build_buffered_block_folds, build_tiles_from_chrom_field,
    ensure_tile_batch, evaluate_cross_species_transfer, extract_flex_dinuc_features,
    fit_conditional_model, fit_model_ladder_cv, forward_tile_log_probs, log_i0, run_buffered_block_cv,
)
from investigations.latent_nucleosome.coordinates import (
    CANONICAL_PHI0, CORE_BONDS, CORE_FOOTPRINT_BP, CORE_HALF_SPAN_BP, F0_10P3, OMEGA_10P3, PERIOD_10P3_BP,
    assert_rc_conjugate, bond_midpoint_bp, canonical_register, dinuc16_rc_conjugacy_error,
    encode_dna_sequence, footprint_base_offsets, footprint_bond_bounds, footprint_bond_offsets,
    footprint_bounds, interpolate_half_base_complex, interval_center_bp, is_half_base_coord,
    orient_complex_to_strand, propagate_complex_phase, rc_conjugacy_error,
)
from investigations.latent_nucleosome.field_projector import (
    ChromFieldTrack, PrefixSum3x3TrigGLS, centered_dpss_taper, direct_wls_3x3_reference,
    extract_12term_baseline_features, iter_halo_chunks, load_field_track_npz,
    project_sequence_field, project_sequence_field_chunked, save_field_track_npz,
)
from investigations.latent_nucleosome.guard_and_manifest import (
    DEV_CHROMS_BY_SPECIES, FieldManifest, HUMAN_DEV_CHROMS, HUMAN_DEV_SET,
    MOUSE_DEV_CHROMS, MOUSE_DEV_SET, SEALED_CHROMS_BY_SPECIES, SplitGuard,
    YEAST_DEV_CHROMS, YEAST_DEV_SET, assert_annotation_free_inputs, assert_dev_chrom,
    canonicalize_chrom, check_path_allowed, is_dev_chrom, normalize_species, sha256_file,
)
from investigations.latent_nucleosome.oracles_and_nulls import (
    DEFAULT_91_PERIODS_BP, evaluate_block_shift_null,
    run_all_six_broken_oracles, run_fast_adversarial_probe, scan_period_specificity_91freq,
)

__all__: tuple[str, ...] = (
    "assay_kernel", "circular_queries", "conditional_fit", "coordinates",
    "field_projector", "guard_and_manifest", "oracles_and_nulls",
    "AssayKernel", "PSFComponent", "ShiftScoreMap", "build_core_edge_cut_mask",
    "check_dyad_symmetry", "default_psf_halo_bp", "evaluate_assay_feasibility_gate", "fit_cut_end_log_bias",
    "CircularMomentsResult", "CommonHoleFieldResult", "PosteriorLinkComparisonResult",
    "berger_iut_disk_tost", "block_hotelling_t2_test", "compute_block_mean_and_cov_2d",
    "evaluate_posterior_vs_moment_link", "measure_disjoint_tract_transport",
    "posterior_circular_moments", "recompute_common_hole_field", "synonymous_residual_ww_ss",
    "BlockedCVResult", "FittedConditionalModel", "ForwardScoreResult", "MODEL_KINDS",
    "TileBatch", "TileRecord", "build_buffered_block_folds", "build_tiles_from_chrom_field",
    "ensure_tile_batch", "evaluate_cross_species_transfer", "extract_flex_dinuc_features",
    "fit_conditional_model", "fit_model_ladder_cv", "forward_tile_log_probs", "log_i0", "run_buffered_block_cv",
    "CANONICAL_PHI0", "CORE_BONDS", "CORE_FOOTPRINT_BP", "CORE_HALF_SPAN_BP", "F0_10P3", "OMEGA_10P3", "PERIOD_10P3_BP",
    "assert_rc_conjugate", "bond_midpoint_bp", "canonical_register", "dinuc16_rc_conjugacy_error",
    "encode_dna_sequence", "footprint_base_offsets", "footprint_bond_bounds", "footprint_bond_offsets",
    "footprint_bounds", "interpolate_half_base_complex", "interval_center_bp", "is_half_base_coord",
    "orient_complex_to_strand", "propagate_complex_phase", "rc_conjugacy_error",
    "ChromFieldTrack", "PrefixSum3x3TrigGLS", "centered_dpss_taper", "direct_wls_3x3_reference",
    "extract_12term_baseline_features", "iter_halo_chunks", "load_field_track_npz",
    "project_sequence_field", "project_sequence_field_chunked", "save_field_track_npz",
    "DEV_CHROMS_BY_SPECIES", "FieldManifest", "HUMAN_DEV_CHROMS", "HUMAN_DEV_SET",
    "MOUSE_DEV_CHROMS", "MOUSE_DEV_SET", "SEALED_CHROMS_BY_SPECIES", "SplitGuard",
    "YEAST_DEV_CHROMS", "YEAST_DEV_SET", "assert_annotation_free_inputs", "assert_dev_chrom",
    "canonicalize_chrom", "check_path_allowed", "is_dev_chrom", "normalize_species", "sha256_file",
    "DEFAULT_91_PERIODS_BP", "evaluate_block_shift_null",
    "run_all_six_broken_oracles", "run_fast_adversarial_probe", "scan_period_specificity_91freq",
)
