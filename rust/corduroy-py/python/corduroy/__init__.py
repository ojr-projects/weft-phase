"""Corduroy: High-speed Rust + Python engine for map-free rotational & translational nucleosome geometry."""
from __future__ import annotations

import json
import numpy as np

from corduroy._core import (
    TranslationalIndex as _TranslationalIndexRs,
    build_masked_gls_matrix_rs,
    compare_decomposition_macroblocks_json_rs,
    compare_paired_a1_rs,
    compare_translational_pair_json_rs,
    dpss0_rs,
    expand_win147_to_win501_rs,
    fit_heteroscedastic_gmm_json_rs,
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
    "compare_decomposition_macroblocks_json_rs",
    "compare_decomposition_pair",
    "compare_paired_a1_rs",
    "compare_translational_pair",
    "compare_translational_pair_json_rs",
    "dpss0_rs",
    "expand_win147_to_win501",
    "expand_win147_to_win501_rs",
    "fit_heteroscedastic_gmm",
    "fit_heteroscedastic_gmm_json_rs",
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
    q1_pcoh_floor: float = 0.02,
    q2_max_ci_width_bp: float = 40.0,
    q4_r2_min: float = 0.60,
    q4_max_ci_width_bp: float = 25.0,
    q4_max_s_upper_bp: float = 79.0,
    n_perm: int = 999,
    n_boot: int = 200,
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
        q1_pcoh_floor=q1_pcoh_floor,
        q2_max_ci_width_bp=q2_max_ci_width_bp,
        q4_r2_min=q4_r2_min,
        q4_max_ci_width_bp=q4_max_ci_width_bp,
        q4_max_s_upper_bp=q4_max_s_upper_bp,
        n_perm=n_perm,
        n_boot=n_boot,
        seed=seed,
    )
    return json.loads(raw_js)


def compare_translational_pair(
    seqs: dict[str, str],
    events_a: dict[str, np.ndarray],
    events_b: dict[str, np.ndarray],
    win501_ok: dict[str, np.ndarray],
    strands_a: dict[str, np.ndarray] | None = None,
    strands_b: dict[str, np.ndarray] | None = None,
    template: dict | None = None,
    mask_radius: int = 6,
    thin_bp: int = 200,
    max_events: int | None = None,
    k_twins: int = 8,
    d_min: int = 600,
    d_max: int = 2000,
    use_twins: bool = True,
    q1_pcoh_floor: float = 0.02,
    q2_max_ci_width_bp: float = 40.0,
    q4_r2_min: float = 0.60,
    q4_max_ci_width_bp: float = 25.0,
    q4_max_s_upper_bp: float = 79.0,
    n_perm: int = 999,
    n_boot: int = 200,
    seed: int = 42,
) -> dict:
    """Block-level two-arm comparison (Arm A - Arm B) across Q1 & Q4 metrics."""
    str_a = {c: np.asarray(v, dtype=np.int8) for c, v in strands_a.items()} if strands_a is not None else None
    str_b = {c: np.asarray(v, dtype=np.int8) for c, v in strands_b.items()} if strands_b is not None else None
    tmpl_js = json.dumps(template) if template is not None else None
    raw_js = compare_translational_pair_json_rs(
        seqs=seqs,
        events_a={c: np.asarray(v, dtype=np.int64) for c, v in events_a.items()},
        events_b={c: np.asarray(v, dtype=np.int64) for c, v in events_b.items()},
        win501_ok={c: np.asarray(v, dtype=bool) for c, v in win501_ok.items()},
        strands_a=str_a,
        strands_b=str_b,
        template_json=tmpl_js,
        mask_radius=mask_radius,
        thin_bp=thin_bp,
        max_events=max_events,
        k_twins=k_twins,
        d_min=d_min,
        d_max=d_max,
        use_twins=use_twins,
        q1_pcoh_floor=q1_pcoh_floor,
        q2_max_ci_width_bp=q2_max_ci_width_bp,
        q4_r2_min=q4_r2_min,
        q4_max_ci_width_bp=q4_max_ci_width_bp,
        q4_max_s_upper_bp=q4_max_s_upper_bp,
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
        q1_pcoh_floor: float = 0.02,
        q2_max_ci_width_bp: float = 40.0,
        q4_r2_min: float = 0.60,
        q4_max_ci_width_bp: float = 25.0,
        q4_max_s_upper_bp: float = 79.0,
        n_perm: int = 999,
        n_boot: int = 200,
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
            q1_pcoh_floor=q1_pcoh_floor,
            q2_max_ci_width_bp=q2_max_ci_width_bp,
            q4_r2_min=q4_r2_min,
            q4_max_ci_width_bp=q4_max_ci_width_bp,
            q4_max_s_upper_bp=q4_max_s_upper_bp,
            n_perm=n_perm,
            n_boot=n_boot,
            seed=seed,
        )
        return json.loads(raw_js)

    def compare_pair(
        self,
        events_a: dict[str, np.ndarray],
        events_b: dict[str, np.ndarray],
        strands_a: dict[str, np.ndarray] | None = None,
        strands_b: dict[str, np.ndarray] | None = None,
        template: dict | None = None,
        mask_radius: int = 6,
        thin_bp: int = 200,
        max_events: int | None = None,
        k_twins: int = 8,
        d_min: int = 600,
        d_max: int = 2000,
        use_twins: bool = True,
        q1_pcoh_floor: float = 0.02,
        q2_max_ci_width_bp: float = 40.0,
        q4_r2_min: float = 0.60,
        q4_max_ci_width_bp: float = 25.0,
        q4_max_s_upper_bp: float = 79.0,
        n_perm: int = 999,
        n_boot: int = 200,
        seed: int = 42,
    ) -> dict:
        str_a = {c: np.asarray(v, dtype=np.int8) for c, v in strands_a.items()} if strands_a is not None else None
        str_b = {c: np.asarray(v, dtype=np.int8) for c, v in strands_b.items()} if strands_b is not None else None
        tmpl_js = json.dumps(template) if template is not None else None
        raw_js = self._inner.compare_pair_json(
            events_a={c: np.asarray(v, dtype=np.int64) for c, v in events_a.items()},
            events_b={c: np.asarray(v, dtype=np.int64) for c, v in events_b.items()},
            strands_a=str_a,
            strands_b=str_b,
            template_json=tmpl_js,
            mask_radius=mask_radius,
            thin_bp=thin_bp,
            max_events=max_events,
            k_twins=k_twins,
            d_min=d_min,
            d_max=d_max,
            use_twins=use_twins,
            q1_pcoh_floor=q1_pcoh_floor,
            q2_max_ci_width_bp=q2_max_ci_width_bp,
            q4_r2_min=q4_r2_min,
            q4_max_ci_width_bp=q4_max_ci_width_bp,
            q4_max_s_upper_bp=q4_max_s_upper_bp,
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
        n_perm: int = 299,
        n_perm_spatial: int = 299,
        donor_n_perm: int = 999,
        score_twins_as_events: bool = False,
        include_macro_blocks: bool = True,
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
            donor_n_perm=donor_n_perm,
            score_twins_as_events=score_twins_as_events,
            include_macro_blocks=include_macro_blocks,
            seed=seed,
        )
        return json.loads(raw_js)

    def cluster_donors(
        self,
        events_by_c: dict[str, np.ndarray],
        groups_by_c: dict[str, np.ndarray],
        strands_by_c: dict[str, np.ndarray] | None = None,
        mask_radius: int = 6,
        thin_bp: int = 200,
        max_events: int | None = None,
        k_twins: int = 8,
        d_min: int = 600,
        d_max: int = 2000,
        min_events_per_half: int = 15,
        k_max: int = 4,
        n_init: int = 12,
        max_iter: int = 400,
        tol: float = 1e-6,
        n_boot: int = 199,
        min_cluster_frac: float = 0.05,
        seed: int = 42,
    ) -> dict:
        """Stage 2C Level 1: Unsupervised heteroscedastic GMM clustering across donors with split-half chrom validation."""
        str_norm = (
            {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
            if strands_by_c is not None
            else None
        )
        raw_js = self._inner.cluster_donors_json(
            events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
            groups_by_c={c: np.asarray(v, dtype=np.int32) for c, v in groups_by_c.items()},
            strands_by_c=str_norm,
            mask_radius=mask_radius,
            thin_bp=thin_bp,
            max_events=max_events,
            k_twins=k_twins,
            d_min=d_min,
            d_max=d_max,
            min_events_per_half=min_events_per_half,
            k_max=k_max,
            n_init=n_init,
            max_iter=max_iter,
            tol=tol,
            n_boot=n_boot,
            min_cluster_frac=min_cluster_frac,
            seed=seed,
        )
        return json.loads(raw_js)

    def cluster_domains(
        self,
        events_by_c: dict[str, np.ndarray],
        strands_by_c: dict[str, np.ndarray] | None = None,
        mask_radius: int = 6,
        thin_bp: int = 200,
        max_events: int | None = None,
        k_twins: int = 8,
        d_min: int = 600,
        d_max: int = 2000,
        domain_bp: int = 500_000,
        min_events_per_half: int = 5,
        k_max: int = 4,
        n_init: int = 12,
        max_iter: int = 400,
        tol: float = 1e-6,
        n_boot: int = 199,
        min_cluster_frac: float = 0.05,
        seed: int = 42,
    ) -> dict:
        """Stage 2C Level 2: GC-residualized genomic domain clustering (default 500-kb) with 5-even vs 5-odd split-half replication."""
        str_norm = (
            {c: np.asarray(v, dtype=np.int8) for c, v in strands_by_c.items()}
            if strands_by_c is not None
            else None
        )
        raw_js = self._inner.cluster_domains_json(
            events_by_c={c: np.asarray(v, dtype=np.int64) for c, v in events_by_c.items()},
            strands_by_c=str_norm,
            mask_radius=mask_radius,
            thin_bp=thin_bp,
            max_events=max_events,
            k_twins=k_twins,
            d_min=d_min,
            d_max=d_max,
            domain_bp=domain_bp,
            min_events_per_half=min_events_per_half,
            k_max=k_max,
            n_init=n_init,
            max_iter=max_iter,
            tol=tol,
            n_boot=n_boot,
            min_cluster_frac=min_cluster_frac,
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
    n_perm: int = 299,
    n_perm_spatial: int = 299,
    donor_n_perm: int = 999,
    score_twins_as_events: bool = False,
    include_macro_blocks: bool = True,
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
        donor_n_perm=donor_n_perm,
        score_twins_as_events=score_twins_as_events,
        include_macro_blocks=include_macro_blocks,
        seed=seed,
    )
    return json.loads(raw_js)


def compare_decomposition_pair(
    dec_a: dict | list[dict],
    dec_b: dict | list[dict],
    n_perm: int = 999,
    n_boot: int = 200,
    seed: int = 42,
) -> dict:
    """Paired genomic macroblock comparison between two decomposition results (Arm A - Arm B)."""
    blocks_a = dec_a["macro_blocks"] if isinstance(dec_a, dict) else dec_a
    blocks_b = dec_b["macro_blocks"] if isinstance(dec_b, dict) else dec_b
    raw_js = compare_decomposition_macroblocks_json_rs(
        blocks_a_json=json.dumps(blocks_a),
        blocks_b_json=json.dumps(blocks_b),
        n_perm=n_perm,
        n_boot=n_boot,
        seed=seed,
    )
    return json.loads(raw_js)


def fit_heteroscedastic_gmm(
    y: np.ndarray,
    se: np.ndarray,
    k_max: int = 4,
    n_init: int = 12,
    max_iter: int = 400,
    tol: float = 1e-6,
    n_boot: int = 199,
    min_cluster_frac: float = 0.05,
    feature_names: list[str] | None = None,
    unit_ids: list[str] | None = None,
    half_a_y: np.ndarray | None = None,
    half_a_se: np.ndarray | None = None,
    half_b_y: np.ndarray | None = None,
    half_b_se: np.ndarray | None = None,
    seed: int = 42,
) -> dict:
    """Fit Extreme-Deconvolution ECM heteroscedastic GMM with K=1 parametric bootstrap LRT and split-half gating."""
    y_l = np.asarray(y, dtype=np.float64).tolist()
    se_l = np.asarray(se, dtype=np.float64).tolist()
    raw_js = fit_heteroscedastic_gmm_json_rs(
        y_json=json.dumps(y_l),
        se_json=json.dumps(se_l),
        k_max=k_max,
        n_init=n_init,
        max_iter=max_iter,
        tol=tol,
        n_boot=n_boot,
        min_cluster_frac=min_cluster_frac,
        feature_names_json=json.dumps(feature_names) if feature_names is not None else None,
        unit_ids_json=json.dumps(unit_ids) if unit_ids is not None else None,
        half_a_y_json=json.dumps(np.asarray(half_a_y, dtype=np.float64).tolist()) if half_a_y is not None else None,
        half_a_se_json=json.dumps(np.asarray(half_a_se, dtype=np.float64).tolist()) if half_a_se is not None else None,
        half_b_y_json=json.dumps(np.asarray(half_b_y, dtype=np.float64).tolist()) if half_b_y is not None else None,
        half_b_se_json=json.dumps(np.asarray(half_b_se, dtype=np.float64).tolist()) if half_b_se is not None else None,
        seed=seed,
    )
    return json.loads(raw_js)
