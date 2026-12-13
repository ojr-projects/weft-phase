"""Corduroy: High-speed Rust + Python engine for map-free rotational & translational nucleosome geometry."""
from __future__ import annotations

from corduroy._core import (
    build_masked_gls_matrix_rs,
    compare_paired_a1_rs,
    dpss0_rs,
    greedy_thin_rs,
    match_local_ktwins_rs,
    proj_gls_batch_rs,
    run_a1_from_matched_rs,
    run_mapfree_scan_rs,
)

__version__ = "1.1.0"
__all__ = [
    "__version__",
    "build_masked_gls_matrix_rs",
    "compare_paired_a1_rs",
    "dpss0_rs",
    "greedy_thin_rs",
    "match_local_ktwins_rs",
    "proj_gls_batch_rs",
    "run_a1_from_matched_rs",
    "run_mapfree_scan",
    "run_mapfree_scan_rs",
]


def run_mapfree_scan(
    seqs,
    events_by_c,
    win_ok,
    mask_radius: int = 5,
    is_half: bool = False,
    thin_bp: int = 200,
    max_events: int | None = None,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 500,
    band_fallback: bool = True,
    d_max_fallback: int = 1500,
    keff_fallback_thresh: float = 4.0,
    groups_by_c=None,
    controls_by_c=None,
    naked_events_by_c=None,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict:
    """Run Rust-accelerated map-free A1 rotational phasing scan with 1:K K-twins."""
    return run_mapfree_scan_rs(
        seqs=seqs,
        events_by_c=events_by_c,
        win_ok=win_ok,
        mask_radius=mask_radius,
        is_half=is_half,
        thin_bp=thin_bp,
        max_events=max_events,
        k_twins=k_twins,
        d_min=d_min,
        d_max=d_max,
        band_fallback=band_fallback,
        d_max_fallback=d_max_fallback,
        keff_fallback_thresh=keff_fallback_thresh,
        groups_by_c=groups_by_c,
        controls_by_c=controls_by_c,
        naked_events_by_c=naked_events_by_c,
        n_perm=n_perm,
        n_boot=n_boot,
        seed=seed,
    )
