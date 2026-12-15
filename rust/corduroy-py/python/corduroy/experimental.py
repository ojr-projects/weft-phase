"""Experimental unvalidated Corduroy helpers retained solely for research reproducibility.

These components (Stage 2C heteroscedastic GMM donor/domain clustering and Q2/Q3/Q4
unoriented SHL/footprint diagnostics) were evaluated during development and excluded
from the core three-pillar Corduroy toolkit claims because:
- Stage 2C GMM found 0/35 replicated discrete subgroups on development chromosomes
  (pooled heterogeneity is continuous across donors/domains).
- Q4 unoriented SHL offset fitting is confounded by heterogeneous 20%/80% signal+jitter
  mixtures, and Q2/Q3 real-arm distance/footprint labels were not carried forward.
"""
from __future__ import annotations

import json
import numpy as np

from corduroy._core import fit_heteroscedastic_gmm_json_rs

__all__ = ["fit_heteroscedastic_gmm"]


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
    """Fit Extreme-Deconvolution ECM heteroscedastic GMM with K=1 parametric bootstrap LRT (experimental)."""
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
