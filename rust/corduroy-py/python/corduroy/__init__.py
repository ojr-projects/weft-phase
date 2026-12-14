"""Corduroy: High-speed Rust + Python engine for map-free rotational & translational nucleosome geometry."""
from __future__ import annotations

import json
import numpy as np

from corduroy._core import (
    TranslationalIndex as _TranslationalIndexRs,
    build_masked_gls_matrix_rs,
    compare_paired_a1_rs,
    dpss0_rs,
    expand_win147_to_win501_rs,
    greedy_thin_rs,
    match_local_ktwins_rs,
    proj_gls_batch_rs,
    run_a1_from_matched_rs,
    run_mapfree_scan_rs,
    run_structural_decomposition_json_rs,
    run_translational_scan_json_rs,
)

__version__ = "1.1.0"
__all__ = [
    "__version__",
    "TranslationalIndex",
    "build_masked_gls_matrix_rs",
    "compare_paired_a1_rs",
    "dpss0_rs",
    "expand_win147_to_win501",
    "expand_win147_to_win501_rs",
    "greedy_thin_rs",
    "match_local_ktwins_rs",
    "proj_gls_batch_rs",
    "run_a1_from_matched_rs",
    "run_mapfree_scan",
    "run_mapfree_scan_rs",
    "run_structural_decomposition",
    "run_structural_decomposition_json_rs",
    "run_translational_scan",
    "run_translational_scan_json_rs",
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


def expand_win147_to_win501(win147: np.ndarray) -> np.ndarray:
    """Convert whole-147-bp boolean validity mask to exact whole-501-bp validity mask in O(L)."""
    return expand_win147_to_win501_rs(np.asarray(win147, dtype=bool))


def run_translational_scan(
    seqs,
    events_by_c,
    win501_ok,
    strands_by_c=None,
    template: dict | None = None,
    mask_radius: int = 6,
    thin_bp: int = 200,
    max_events: int | None = None,
    k_twins: int = 8,
    d_min: int = 600,
    d_max: int = 2000,
    use_twins: bool = True,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict:
    """Run Rust-accelerated Corduroy translational positioning scan (Q1-Q4 across +/-250 bp)."""
    str_norm = (
        {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
        if strands_by_c is not None
        else None
    )
    tmpl_js = json.dumps(template) if template is not None else None
    raw_js = run_translational_scan_json_rs(
        seqs=seqs,
        events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
        win501_ok={c: np.asarray(v, dtype=bool) for c, v in win501_ok.items()},
        strands_by_c=str_norm,
        template_json=tmpl_js,
        mask_radius=mask_radius,
        thin_bp=thin_bp,
        max_events=max_events,
        k_twins=k_twins,
        d_min=d_min,
        d_max=d_max,
        use_twins=use_twins,
        n_perm=n_perm,
        n_boot=n_boot,
        seed=seed,
    )
    return json.loads(raw_js)


class TranslationalIndex:
    """Reusable compiled genome/mask/3-mer index for fast batch translational scans."""

    def __init__(self, seqs: dict[str, str], win501_ok: dict[str, np.ndarray]) -> None:
        self._inner = _TranslationalIndexRs(
            seqs=seqs,
            win501_ok={c: np.asarray(v, dtype=bool) for c, v in win501_ok.items()},
        )

    def scan(
        self,
        events_by_c: dict[str, np.ndarray],
        strands_by_c: dict[str, np.ndarray] | None = None,
        template: dict | None = None,
        mask_radius: int = 6,
        thin_bp: int = 200,
        max_events: int | None = None,
        k_twins: int = 8,
        d_min: int = 600,
        d_max: int = 2000,
        use_twins: bool = True,
        n_perm: int = 1000,
        n_boot: int = 1000,
        seed: int = 42,
    ) -> dict:
        str_norm = (
            {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
            if strands_by_c is not None
            else None
        )
        tmpl_js = json.dumps(template) if template is not None else None
        raw_js = self._inner.scan_json(
            events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
            strands_by_c=str_norm,
            template_json=tmpl_js,
            mask_radius=mask_radius,
            thin_bp=thin_bp,
            max_events=max_events,
            k_twins=k_twins,
            d_min=d_min,
            d_max=d_max,
            use_twins=use_twins,
            n_perm=n_perm,
            n_boot=n_boot,
            seed=seed,
        )
        return json.loads(raw_js)

    def decompose(
        self,
        events_by_c: dict[str, np.ndarray],
        strands_by_c: dict[str, np.ndarray] | None = None,
        groups_by_c: dict[str, np.ndarray] | None = None,
        mask_radius: int = 6,
        thin_bp: int = 200,
        max_events: int | None = None,
        k_twins: int = 8,
        d_min: int = 600,
        d_max: int = 2000,
        n_perm: int = 300,
        n_perm_spatial: int = 300,
        seed: int = 42,
    ) -> dict:
        """Run map-free null-calibrated structural decomposition across pooled A1 & Q1-Q4."""
        str_norm = (
            {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
            if strands_by_c is not None
            else None
        )
        grp_norm = (
            {c: np.asarray(v, dtype=np.int32) for c, v in groups_by_c.items()}
            if groups_by_c is not None
            else None
        )
        raw_js = self._inner.decompose_json(
            events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
            strands_by_c=str_norm,
            groups_by_c=grp_norm,
            mask_radius=mask_radius,
            thin_bp=thin_bp,
            max_events=max_events,
            k_twins=k_twins,
            d_min=d_min,
            d_max=d_max,
            n_perm=n_perm,
            n_perm_spatial=n_perm_spatial,
            seed=seed,
        )
        return json.loads(raw_js)


def run_structural_decomposition(
    seqs: dict[str, str],
    events_by_c: dict[str, np.ndarray],
    win501_ok: dict[str, np.ndarray],
    strands_by_c: dict[str, np.ndarray] | None = None,
    groups_by_c: dict[str, np.ndarray] | None = None,
    mask_radius: int = 6,
    thin_bp: int = 200,
    max_events: int | None = None,
    k_twins: int = 8,
    d_min: int = 600,
    d_max: int = 2000,
    n_perm: int = 300,
    n_perm_spatial: int = 300,
    seed: int = 42,
) -> dict:
    """Single-call structural decomposition of pooled Corduroy signals."""
    str_norm = (
        {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
        if strands_by_c is not None
        else None
    )
    grp_norm = (
        {c: np.asarray(v, dtype=np.int32) for c, v in groups_by_c.items()}
        if groups_by_c is not None
        else None
    )
    raw_js = run_structural_decomposition_json_rs(
        seqs=seqs,
        events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
        win501_ok={c: np.asarray(v, dtype=bool) for c, v in win501_ok.items()},
        strands_by_c=str_norm,
        groups_by_c=grp_norm,
        mask_radius=mask_radius,
        thin_bp=thin_bp,
        max_events=max_events,
        k_twins=k_twins,
        d_min=d_min,
        d_max=d_max,
        n_perm=n_perm,
        n_perm_spatial=n_perm_spatial,
        seed=seed,
    )
    return json.loads(raw_js)
