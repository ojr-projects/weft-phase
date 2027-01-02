"""Reusable paired overdispersed binomial retention model for Paramecium Exp B.

Pre-registered paired within-IES overdispersed beta-binomial / quasi-binomial
`condition x flank_score` interaction model (`ISWI1-KD` vs paired `ND7-KD`
baseline, `n = 2` biological reps), vectorized 91-freq FWL projection, WGD1
CR2 sandwich + Bell-McCaffrey `df_eff`, studentized Rademacher wild-cluster
bootstrap (`B=499`), 5-fold WGD1-grouped OOF `Delta LL`, Rep 1/2 concordance,
1-df Schuirmann TOST bounds, and `ORACLE_BROKEN_IID_BINOMIAL`.

Enforces `exp_b_guard.load_paramecium_lock()` and `assert_dev_scaffold_only()` at
line 1 of every parser loop (`0` VAULT_FINAL records). Zero AST `assert`s (`python3 -O`).
"""
from __future__ import annotations

from dataclasses import dataclass
import gzip
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit, logit
from scipy.stats import norm, t as t_dist

from investigations.tree_of_life.choice_lab.projector import CompetitorGrid, build_competitor_grid
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    DEFAULT_LOCK_PATH, assert_dev_scaffold_only, extract_scaffold_from_ies_id, load_paramecium_lock, sha256_file,
)
from investigations.tree_of_life.paramecium_exp_b.stage1_flank_projector import _build_nuisance_design
from investigations.tree_of_life.pos_lab.inference_bounds import tost_equivalence_1df

DEFAULT_WGS_DIR = Path("/home/oliver/data/weft_shared/paramecium/b1_core_wgs")
DEFAULT_COVARIATES_TSV = DEFAULT_WGS_DIR / "dev_ies_covariates.tsv.gz"
DEFAULT_FLANK_NPZ = DEFAULT_WGS_DIR / "dev_ies_flank_features.npz"
PRIMARY_RUNS: tuple[str, ...] = ("ERR2010816", "ERR2010819", "ERR2010817", "ERR2010820")
F0_TARGET, BASELINE_IRS_REF, DEFAULT_DELTA_EQ_IRS = 1.0 / 10.3, 0.15, 0.015
_FORBIDDEN_COVAR = ("miret", "milord", "iswi", "icop", "delta_irs", "support_ies", "support_mac")


@dataclass(frozen=True)
class RetentionDataset:
    """Locked DEV paired retention dataset (zero VAULT_FINAL records)."""
    ies_id: np.ndarray; scaffold: np.ndarray; wgd1_component_id: np.ndarray
    is_long_isolated_300: np.ndarray; complete_case_mask: np.ndarray
    k_iswi1_rep1: np.ndarray; m_iswi1_rep1: np.ndarray; k_nd7_rep1: np.ndarray; m_nd7_rep1: np.ndarray
    k_iswi1_rep2: np.ndarray; m_iswi1_rep2: np.ndarray; k_nd7_rep2: np.ndarray; m_nd7_rep2: np.ndarray
    z_nuis_raw: np.ndarray; z_nuis_names: tuple[str, ...]; primary_re_z_91: np.ndarray; flank_re_z_91: np.ndarray
    grid: CompetitorGrid; lock_manifest_sha256: str; input_sha256s: dict[str, str]; vault_final_records_read: int = 0


@dataclass(frozen=True)
class FoldNullSlice:
    """Cached training-fold null fit for exact 5-fold WGD1-grouped OOF Delta LL."""
    tr_idx: np.ndarray; te_idx: np.ndarray; gamma_tr: np.ndarray; rho_tr: float
    mu0_te1: np.ndarray; mu0_te2: np.ndarray; inv_d_te1: np.ndarray; inv_d_te2: np.ndarray
    w1_tr: np.ndarray; w2_tr: np.ndarray; r1_tr: np.ndarray; r2_tr: np.ndarray; h_tr_inv: np.ndarray


@dataclass(frozen=True)
class NullFitCache:
    """Converged overdispersed beta-binomial null model + Cholesky-FWL & Rep1/2 caches."""
    gamma: np.ndarray; mu1: np.ndarray; mu2: np.ndarray; w1: np.ndarray; w2: np.ndarray
    r1: np.ndarray; r2: np.ndarray; inv_d1: np.ndarray; inv_d2: np.ndarray
    rho_bb: float; phi_bb_resid: float; phi_rep_iswi1: float; rep2_shift: float; ridge: float
    z_orth: np.ndarray; z_w_t: np.ndarray; g_inv: np.ndarray; r1_adj: np.ndarray; r2_adj: np.ndarray
    g1_inv: np.ndarray; g2_inv: np.ndarray; r1_rep_adj: np.ndarray; r2_rep_adj: np.ndarray
    sort_idx: np.ndarray | None; comp_starts: np.ndarray; n_components: int; kish_neff_components: float
    fold_ids: np.ndarray; fold_slices: tuple[FoldNullSlice, ...] | None = None


def delta_irs_to_logit(delta_irs: float, baseline: float = BASELINE_IRS_REF) -> float:
    p0, p1 = float(baseline), float(baseline) + float(delta_irs)
    if not (0.0 < p0 < 1.0 and 0.0 < p1 < 1.0): raise ValueError(f"Invalid baseline={baseline} or baseline+delta={p1}")
    return float(logit(p1) - logit(p0))

def logit_to_delta_irs(beta_logit: float, baseline: float = BASELINE_IRS_REF) -> float:
    p0 = float(baseline)
    if not (0.0 < p0 < 1.0): raise ValueError(f"Invalid baseline={baseline}")
    return float(expit(logit(p0) + float(beta_logit)) - p0)

def _open_text_maybe_gz(path: Path) -> Any:
    with path.open("rb") as fh:
        return gzip.open(path, mode="rt", encoding="utf-8") if fh.read(2) == b"\x1f\x8b" else path.open("r", encoding="utf-8")

def _std_vec(arr: np.ndarray) -> np.ndarray:
    sd = float(np.std(arr))
    return (arr - float(np.mean(arr))) / sd if sd > 1e-12 else np.zeros_like(arr)

def compute_kish_neff(group_ids: Sequence[Any] | np.ndarray) -> tuple[int, float]:
    _, counts = np.unique(np.asarray(group_ids), return_counts=True)
    if counts.size == 0: return 0, 0.0
    c = counts.astype(np.float64)
    return int(counts.size), float((np.sum(c) ** 2) / np.sum(c * c))


def compute_between_replicate_phi(
    k1: np.ndarray, m1: np.ndarray, k2: np.ndarray, m2: np.ndarray, *, min_depth: int = 10,
) -> tuple[float, float]:
    """Compute between-replicate Pearson overdispersion (logit-shift adjusted) & global shift."""
    a1, n1, a2, n2 = (np.asarray(x, dtype=np.float64) for x in (k1, m1, k2, m2))
    ks, ns = a1 + a2, n1 + n2
    ok = (n1 >= min_depth) & (n2 >= min_depth) & (ks > 0.0) & (ks < ns)
    if int(np.sum(ok)) < 5:
        return 1.0, 0.0
    a1, n1, a2, n2, ks = a1[ok], n1[ok], a2[ok], n2[ok], ks[ok]
    def _sp(d: float) -> tuple[np.ndarray, np.ndarray]:
        r, rm1 = math.exp(d), math.exp(d) - 1.0; qb = n1 + n2 * r - ks * rm1
        p1 = np.clip((2.0 * ks) / np.maximum(qb + np.sqrt(np.maximum(0.0, qb * qb + 4.0 * n1 * rm1 * ks)), 1e-15), 1e-12, 1.0 - 1e-12)
        return p1, np.clip((r * p1) / (1.0 + rm1 * p1), 1e-12, 1.0 - 1e-12)
    def _ll(d: float) -> float:
        p1, p2 = _sp(d)
        return float(np.sum(a1 * np.log(p1) + (n1 - a1) * np.log(1.0 - p1) + a2 * np.log(p2) + (n2 - a2) * np.log(1.0 - p2)))
    lo, hi, ig = -3.0, 3.0, (math.sqrt(5.0) - 1.0) / 2.0
    c, d = hi - ig * (hi - lo), lo + ig * (hi - lo); fc, fd = _ll(c), _ll(d)
    for _ in range(28):
        if fc < fd: lo, c, fc = c, d, fd; d = lo + ig * (hi - lo); fd = _ll(d)
        else: hi, d, fd = d, c, fc; c = hi - ig * (hi - lo); fc = _ll(c)
    dh = 0.5 * (lo + hi); p1, p2 = _sp(dh)
    x2 = ((a1 - n1 * p1) ** 2) / np.maximum(n1 * p1 * (1.0 - p1), 1e-12) + ((a2 - n2 * p2) ** 2) / np.maximum(n2 * p2 * (1.0 - p2), 1e-12)
    return max(1.0, float(np.sum(x2) / max(1, a1.size - 1))), float(dh)


def assign_wgd1_folds(comp_ids: Sequence[Any] | np.ndarray, n_folds: int = 5) -> np.ndarray:
    """Deterministically assign WGD1 components to balanced folds (0 cross-fold component leakage)."""
    uniq, inv, cnts = np.unique(np.asarray(comp_ids), return_inverse=True, return_counts=True)
    if uniq.size < int(n_folds):
        raise ValueError(f"Need >= n_folds={n_folds} distinct components, got {uniq.size}")
    loads, cfold = [0] * int(n_folds), np.empty(uniq.size, dtype=np.int64)
    for ci in sorted(range(uniq.size), key=lambda i: (-int(cnts[i]), str(uniq[i]))):
        bf = min(range(int(n_folds)), key=lambda f: (loads[f], f))
        cfold[ci] = bf; loads[bf] += int(cnts[ci])
    return cfold[inv]


def build_nuisance_matrix(
    rows_aligned: Sequence[Mapping[str, str]], headers: Sequence[str],
    k_nd7_rep1: np.ndarray, m_nd7_rep1: np.ndarray, k_nd7_rep2: np.ndarray, m_nd7_rep2: np.ndarray,
) -> tuple[np.ndarray, tuple[str, ...], np.ndarray]:
    """Build pre-registered Z_nuis (shared Order-1 contract) + paired ND7 baseline controls."""
    for h in headers:
        if any(tok in h.lower() for tok in _FORBIDDEN_COVAR):
            raise PermissionError(f"BLINDING VIOLATION: forbidden outcome column {h!r} in covariates.")
    z_base, base_names, complete = _build_nuisance_design(rows_aligned, headers)
    kn, mn = k_nd7_rep1 + k_nd7_rep2, m_nd7_rep1 + m_nd7_rep2
    p_nd7, el_nd7 = kn / np.maximum(mn, 1.0), np.log((kn + 0.5) / np.maximum(mn - kn + 0.5, 0.5))
    nd7_cols = [_std_vec(p_nd7), _std_vec(p_nd7 ** 2), _std_vec(el_nd7), _std_vec(el_nd7 ** 2)]
    nd7_names = ["paired_nd7_irs_d1", "paired_nd7_irs_d2", "paired_nd7_el_d1", "paired_nd7_el_d2"]
    return np.column_stack([z_base, *nd7_cols]), tuple([*base_names, *nd7_names]), complete


def orthonormalize_nuisance(z_raw: np.ndarray, *, tol: float = 1e-10) -> np.ndarray:
    z = np.asarray(z_raw, dtype=np.float64)
    if z.ndim != 2 or z.shape[0] < 4 or not np.all(np.isfinite(z)):
        raise ValueError(f"z_raw must be finite 2-D with >= 4 rows, got {z.shape}")
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    if s.size == 0 or float(s[0]) <= 0.0:
        raise ValueError("Degenerate zero nuisance matrix")
    return u[:, s > tol * float(s[0])].copy()


def _parse_miret_dev_only(miret_path: Path, lock: Mapping[str, Any]) -> dict[str, tuple[int, int]]:
    out: dict[str, tuple[int, int]] = {}
    with _open_text_maybe_gz(miret_path) as fin:
        hdr = {c.strip(): i for i, c in enumerate(fin.readline().rstrip("\r\n").split("\t"))}
        if not {"ID", "SEQ_ID", "SUPPORT_IES", "SUPPORT_MAC"}.issubset(hdr):
            raise ValueError(f"MIRET missing required columns in {miret_path}")
        i_id, i_sc, i_ies, i_mac = hdr["ID"], hdr["SEQ_ID"], hdr["SUPPORT_IES"], hdr["SUPPORT_MAC"]
        for raw in fin:
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            # LINE-1 PARSER GUARD: refuse any VAULT_FINAL or unknown scaffold immediately.
            canon = assert_dev_scaffold_only(cols[i_sc], lock)
            iid = cols[i_id].strip()
            id_sc = extract_scaffold_from_ies_id(iid)
            if id_sc is None or assert_dev_scaffold_only(id_sc, lock) != canon:
                raise PermissionError(f"MIRET ID/scaffold violation: {iid!r} on {cols[i_sc]!r}")
            kv = int(cols[i_ies])
            out[iid] = (kv, kv + int(cols[i_mac]))
    return out


def load_dev_retention_dataset(
    *, wgs_dir: Path = DEFAULT_WGS_DIR, covariates_tsv: Path = DEFAULT_COVARIATES_TSV,
    flank_npz: Path = DEFAULT_FLANK_NPZ, lock_path: Path = DEFAULT_LOCK_PATH, min_depth: int = 10,
) -> RetentionDataset:
    """Load strictly DEV-only aligned covariates, 91-freq flank features, and 4 primary MIRET runs."""
    lock = load_paramecium_lock(lock_path)
    cov_by_id, headers = {}, []
    with _open_text_maybe_gz(Path(covariates_tsv)) as fin:
        for raw in fin:
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"): continue
            cols = line.split("\t")
            if not headers:
                headers = [c.strip() for c in cols]; i_sc, i_id = headers.index("scaffold"), headers.index("ies_id"); continue
            # LINE-1 PARSER GUARD: refuse any VAULT_FINAL or unknown scaffold immediately.
            canon = assert_dev_scaffold_only(cols[i_sc], lock); iid = cols[i_id].strip()
            id_sc = extract_scaffold_from_ies_id(iid)
            if id_sc is None or assert_dev_scaffold_only(id_sc, lock) != canon:
                raise PermissionError(f"Covariate ID/scaffold violation: {iid!r} on {cols[i_sc]!r}")
            cov_by_id[iid] = dict(zip(headers, cols))
    input_shas = {"covariates_tsv": sha256_file(covariates_tsv), "flank_npz": sha256_file(flank_npz)}
    miret = {}
    for acc in PRIMARY_RUNS:
        mp = Path(wgs_dir) / acc / f"{acc}.MIRET.tab.gz"
        miret[acc] = _parse_miret_dev_only(mp, lock); input_shas[f"miret_{acc}"] = sha256_file(mp)
    with np.load(flank_npz, allow_pickle=False) as zf:
        for sc in np.unique(zf["scaffold"]): assert_dev_scaffold_only(str(sc), lock)
        npz_idx = {str(x): idx for idx, x in enumerate(zf["ies_id"].tolist())}
        npz_prim, npz_flk = np.asarray(zf["primary_re_z_91"], dtype=np.float64), np.asarray(zf["flank_re_z_91"], dtype=np.float64)
        npz_freqs, npz_f0 = np.asarray(zf["freqs"], dtype=np.float64), int(zf["f0_index"])
    grid = build_competitor_grid()
    if npz_f0 != int(grid.f0_index) or not np.allclose(npz_freqs, grid.freqs, atol=1e-12):
        raise RuntimeError("NPZ frequency grid mismatch against canonical 91-freq CompetitorGrid")
    common_ids = sorted(cov_by_id.keys())
    if any(set(miret[a].keys()) != set(common_ids) for a in PRIMARY_RUNS) or set(npz_idx.keys()) != set(common_ids):
        raise RuntimeError("IES ID mismatch across covariates, MIRET runs, and flank NPZ")
    k_all = np.array([[miret[a][i][0] for a in PRIMARY_RUNS] for i in common_ids], dtype=np.float64)
    m_all = np.array([[miret[a][i][1] for a in PRIMARY_RUNS] for i in common_ids], dtype=np.float64)
    elig_idx = np.flatnonzero(np.all(m_all >= float(min_depth), axis=1))
    ids_e = sorted([common_ids[int(i)] for i in elig_idx], key=lambda iid: (cov_by_id[iid]["wgd1_component_id"], iid))
    id_pos = {iid: idx for idx, iid in enumerate(common_ids)}
    ord_idx = np.array([id_pos[i] for i in ids_e], dtype=np.int64)
    rows_e, k_e, m_e = [cov_by_id[i] for i in ids_e], k_all[ord_idx], m_all[ord_idx]
    z_raw, z_names, comp_case = build_nuisance_matrix(rows_e, headers, k_e[:, 1], m_e[:, 1], k_e[:, 3], m_e[:, 3])
    p_map = np.array([npz_idx[i] for i in ids_e], dtype=np.int64)
    return RetentionDataset(
        np.asarray(ids_e, dtype="U48"), np.asarray([r["scaffold"] for r in rows_e], dtype="U24"),
        np.asarray([r["wgd1_component_id"] for r in rows_e], dtype="U32"),
        np.asarray([int(r["is_long_isolated_300"]) == 1 for r in rows_e], dtype=bool), comp_case,
        k_e[:, 0], m_e[:, 0], k_e[:, 1], m_e[:, 1], k_e[:, 2], m_e[:, 2], k_e[:, 3], m_e[:, 3],
        z_raw, z_names, npz_prim[p_map], npz_flk[p_map], grid, str(lock["manifest_sha256"]), input_shas, 0,
    )


def _gram_inv_spd(mat: np.ndarray) -> np.ndarray:
    eye = np.eye(mat.shape[0], dtype=np.float64)
    for eps in (0.0, 1e-12, 1e-9, 1e-6):
        try:
            return cho_solve(cho_factor(mat + eps * eye, lower=True, check_finite=False), eye, check_finite=False)
        except np.linalg.LinAlgError:
            continue
    return np.linalg.pinv(mat, rcond=1e-10)


def _build_joint_gram(z_orth: np.ndarray, w1: np.ndarray, w2: np.ndarray) -> np.ndarray:
    p = z_orth.shape[1]
    h = np.empty((p + 1, p + 1), dtype=np.float64)
    h[:p, :p] = (z_orth.T * (w1 + w2)) @ z_orth
    hc = z_orth.T @ w2
    h[:p, p], h[p, :p], h[p, p] = hc, hc, float(np.sum(w2))
    return h


def _collapsed_irls_solve(
    z_orth: np.ndarray, k1: np.ndarray, m1: np.ndarray, k2: np.ndarray, m2: np.ndarray,
    inv_d1: np.ndarray, inv_d2: np.ndarray, *, ridge: float, warm_gamma: np.ndarray | None = None, max_iter: int = 20,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n, p = z_orth.shape; p1 = p + 1
    if warm_gamma is not None and warm_gamma.shape == (p1,):
        g = warm_gamma.astype(np.float64, copy=True)
    else:
        g = np.zeros(p1, dtype=np.float64)
        p0 = float(np.clip((np.sum(k1) + np.sum(k2) + 0.5) / (np.sum(m1) + np.sum(m2) + 1.0), 1e-4, 1.0 - 1e-4))
        g[:p] = z_orth.T @ np.full(n, math.log(p0 / (1.0 - p0)), dtype=np.float64)
    eye, grad = ridge * np.eye(p1, dtype=np.float64), np.empty(p1, dtype=np.float64)
    def _eval(gv: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        base = z_orth @ gv[:p]; mu1, mu2 = expit(np.clip(base, -15.0, 15.0)), expit(np.clip(base + gv[p], -15.0, 15.0))
        ll = float(np.sum(inv_d1 * (k1 * np.log(np.maximum(mu1, 1e-15)) + (m1 - k1) * np.log(np.maximum(1.0 - mu1, 1e-15))) + inv_d2 * (k2 * np.log(np.maximum(mu2, 1e-15)) + (m2 - k2) * np.log(np.maximum(1.0 - mu2, 1e-15))))) - 0.5 * ridge * float(gv @ gv)
        return ll, mu1, mu2
    cur_ll, mu1, mu2 = _eval(g)
    for _ in range(max_iter):
        w1, w2 = np.maximum(inv_d1 * m1 * mu1 * (1.0 - mu1), 1e-9), np.maximum(inv_d2 * m2 * mu2 * (1.0 - mu2), 1e-9)
        r1, r2 = inv_d1 * (k1 - m1 * mu1), inv_d2 * (k2 - m2 * mu2)
        grad[:p], grad[p] = z_orth.T @ (r1 + r2) - ridge * g[:p], float(np.sum(r2)) - ridge * g[p]
        step = cho_solve(cho_factor(_build_joint_gram(z_orth, w1, w2) + eye, lower=True, check_finite=False), grad, check_finite=False)
        if float(np.max(np.abs(step))) < 1e-6: break
        a_s = 1.0
        for _ in range(8):
            cand = g + a_s * step; cll, cm1, cm2 = _eval(cand)
            if cll >= cur_ll - 1e-9: g, cur_ll, mu1, mu2 = cand, cll, cm1, cm2; break
            a_s *= 0.5
        else:
            g = g + a_s * step; cur_ll, mu1, mu2 = _eval(g)
    w1, w2 = np.maximum(inv_d1 * m1 * mu1 * (1.0 - mu1), 1e-9), np.maximum(inv_d2 * m2 * mu2 * (1.0 - mu2), 1e-9)
    return g, mu1, mu2, w1, w2, inv_d1 * (k1 - m1 * mu1), inv_d2 * (k2 - m2 * mu2), _build_joint_gram(z_orth, w1, w2)


def _make_fold_slices(
    z_orth: np.ndarray, k1: np.ndarray, m1: np.ndarray, k2: np.ndarray, m2: np.ndarray,
    inv_d1: np.ndarray, inv_d2: np.ndarray, fold_ids: np.ndarray, gamma: np.ndarray,
    rho_bb: float, ridge: float, n_folds: int,
) -> tuple[FoldNullSlice, ...]:
    p, eye_p1, slices = z_orth.shape[1], ridge * np.eye(z_orth.shape[1] + 1, dtype=np.float64), []
    for f_k in range(n_folds):
        tr, te = np.flatnonzero(fold_ids != f_k), np.flatnonzero(fold_ids == f_k)
        g_tr, _, _, w1_tr, w2_tr, r1_tr, r2_tr, h_tr_u = _collapsed_irls_solve(
            z_orth[tr], k1[tr], m1[tr], k2[tr], m2[tr], inv_d1[tr], inv_d2[tr], ridge=ridge, warm_gamma=gamma, max_iter=10,
        )
        b_te = z_orth[te] @ g_tr[:p]
        slices.append(FoldNullSlice(
            tr, te, g_tr, rho_bb, expit(np.clip(b_te, -15.0, 15.0)), expit(np.clip(b_te + g_tr[p], -15.0, 15.0)),
            inv_d1[te], inv_d2[te], w1_tr, w2_tr, r1_tr, r2_tr, _gram_inv_spd(h_tr_u + eye_p1),
        ))
    return tuple(slices)


def fit_paired_null_model(
    k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray,
    z_orth: np.ndarray, comp_ids: np.ndarray, *,
    ridge: float | None = None, warm_gamma: np.ndarray | None = None, fixed_rho: float | None = None,
    build_fold_cache: bool = False, compute_phi_rep: bool = True, phi_rep_override: float = 2.04,
    n_folds: int = 5, reuse_hz_from: NullFitCache | None = None,
) -> NullFitCache:
    """Fit overdispersed beta-binomial null model + Cholesky-FWL & Rep1/2 caches."""
    k1, m1, k2, m2 = (np.asarray(x, dtype=np.float64) for x in (k_i1, m_i1, k_i2, m_i2))
    n, p = z_orth.shape
    eff_ridge = (1e-2 if n < 2000 else 1e-4) if ridge is None else float(ridge)
    phi_rep = compute_between_replicate_phi(k1, m1, k2, m2, min_depth=10)[0] if compute_phi_rep else float(phi_rep_override)
    if fixed_rho is None:
        g0, mu1_0, mu2_0, _, _, _, _, _ = _collapsed_irls_solve(z_orth, k1, m1, k2, m2, np.ones(n), np.ones(n), ridge=eff_ridge, warm_gamma=warm_gamma)
        pearson = float(
            np.sum(((k1 - m1 * mu1_0) ** 2) / np.maximum(m1 * mu1_0 * (1.0 - mu1_0), 1e-9))
            + np.sum(((k2 - m2 * mu2_0) ** 2) / np.maximum(m2 * mu2_0 * (1.0 - mu2_0), 1e-9))
        )
        rho_bb, warm2 = float(np.clip((pearson - max(1, 2 * n - p - 1)) / max(float(np.sum(m1 - 1.0) + np.sum(m2 - 1.0)), 1.0), 0.0, 0.95)), g0
    else:
        rho_bb, warm2 = float(np.clip(fixed_rho, 0.0, 0.95)), warm_gamma
    inv_d1, inv_d2 = 1.0 / (1.0 + np.maximum(m1 - 1.0, 0.0) * rho_bb), 1.0 / (1.0 + np.maximum(m2 - 1.0, 0.0) * rho_bb)
    g, mu1, mu2, w1, w2, r1, r2, g_unreg = _collapsed_irls_solve(
        z_orth, k1, m1, k2, m2, inv_d1, inv_d2, ridge=eff_ridge, warm_gamma=warm2, max_iter=(6 if warm2 is not None else 20),
    )
    phi_bb_resid = float((np.sum((r1 ** 2) / w1) + np.sum((r2 ** 2) / w2)) / max(1, 2 * n - p - 1))
    g_inv, g1_inv, g2_inv = _gram_inv_spd(g_unreg), _gram_inv_spd((z_orth.T * w1) @ z_orth), _gram_inv_spd((z_orth.T * w2) @ z_orth)
    if reuse_hz_from is not None and n >= 5000 and reuse_hz_from.r1.size == n:
        d1, d2 = np.where(np.abs(reuse_hz_from.r1) > 1e-12, reuse_hz_from.r1, 1.0), np.where(np.abs(reuse_hz_from.r2) > 1e-12, reuse_hz_from.r2, 1.0)
        m1_ok, m2_ok = np.abs(reuse_hz_from.r1) > 1e-12, np.abs(reuse_hz_from.r2) > 1e-12
        r1_adj = r1 * np.clip(np.where(m1_ok, reuse_hz_from.r1_adj / d1, 1.0), 1.0, 4.0)
        r2_adj = r2 * np.clip(np.where(m2_ok, reuse_hz_from.r2_adj / d2, 1.0), 1.0, 4.0)
        r1_radj = r1 * np.clip(np.where(m1_ok, reuse_hz_from.r1_rep_adj / d1, 1.0), 1.0, 4.0)
        r2_radj = r2 * np.clip(np.where(m2_ok, reuse_hz_from.r2_rep_adj / d2, 1.0), 1.0, 4.0)
        sort_idx, comp_starts, n_comp, kish_neff, fold_ids = reuse_hz_from.sort_idx, reuse_hz_from.comp_starts, reuse_hz_from.n_components, reuse_hz_from.kish_neff_components, reuse_hz_from.fold_ids
    else:
        z_quad = np.sum((z_orth @ g_inv[:p, :p]) * z_orth, axis=1)
        hz1, hz2 = np.clip(w1 * z_quad, 0.0, 0.90), np.clip(w2 * (z_quad + 2.0 * (z_orth @ g_inv[:p, p]) + float(g_inv[p, p])), 0.0, 0.90)
        hz_r1, hz_r2 = np.clip(w1 * np.sum((z_orth @ g1_inv) * z_orth, axis=1), 0.0, 0.90), np.clip(w2 * np.sum((z_orth @ g2_inv) * z_orth, axis=1), 0.0, 0.90)
        r1_adj, r2_adj, r1_radj, r2_radj = r1 / np.sqrt(1.0 - hz1), r2 / np.sqrt(1.0 - hz2), r1 / np.sqrt(1.0 - hz_r1), r2 / np.sqrt(1.0 - hz_r2)
        _, inv_c = np.unique(np.asarray(comp_ids), return_inverse=True)
        if np.all(inv_c[:-1] <= inv_c[1:]):
            sort_idx = None; comp_starts = np.concatenate(([0], np.flatnonzero(inv_c[1:] != inv_c[:-1]) + 1))
        else:
            sort_idx = np.argsort(inv_c, kind="mergesort"); sc = inv_c[sort_idx]; comp_starts = np.concatenate(([0], np.flatnonzero(sc[1:] != sc[:-1]) + 1))
        n_comp, kish_neff = compute_kish_neff(comp_ids)
        fold_ids = assign_wgd1_folds(comp_ids, n_folds=n_folds)
    f_slices = _make_fold_slices(z_orth, k1, m1, k2, m2, inv_d1, inv_d2, fold_ids, g, rho_bb, eff_ridge, n_folds) if build_fold_cache else None
    return NullFitCache(
        g, mu1, mu2, w1, w2, r1, r2, inv_d1, inv_d2, rho_bb, phi_bb_resid, phi_rep, float(g[p]), eff_ridge,
        z_orth, (z_orth * (w1 + w2)[:, None]).T.copy(), g_inv, r1_adj, r2_adj, g1_inv, g2_inv, r1_radj, r2_radj,
        sort_idx, comp_starts, n_comp, kish_neff, fold_ids, f_slices,
    )


def scan_91freq_fwl_cr2(
    x_91: np.ndarray, null_cache: NullFitCache, grid: CompetitorGrid, *,
    n_boot: int = 499, seed: int = 0, alpha_tost: float = 0.05, delta_eq_irs: float = DEFAULT_DELTA_EQ_IRS,
) -> dict[str, Any]:
    """Vectorized 91-freq FWL projection + WGD1 CR2 + BM df_eff + wild-cluster bootstrap + TOST."""
    x_raw = np.asarray(x_91, dtype=np.float64)
    n, nf = x_raw.shape
    if n != null_cache.mu1.size or nf != grid.n_freqs or not np.all(np.isfinite(x_raw)):
        raise ValueError(f"x_91 shape {x_raw.shape} invalid or non-finite for N={null_cache.mu1.size}, F={grid.n_freqs}")
    sd_x = np.std(x_raw, axis=0)
    x_std = (x_raw - np.mean(x_raw, axis=0)[None, :]) / np.where(sd_x > 1e-12, sd_x, 1.0)[None, :]

    p = null_cache.z_orth.shape[1]
    b_mat = np.empty((p + 1, nf), dtype=np.float64)
    b_mat[:p, :], b_mat[p, :] = null_cache.z_w_t @ x_std, null_cache.w2 @ x_std
    coef = null_cache.g_inv @ b_mat
    xp1 = x_std - (null_cache.z_orth @ coef[:p, :])
    cp = coef[p, :]
    w_sum = null_cache.w1 + null_cache.w2
    info_i = xp1 * xp1; info_i *= w_sum[:, None]
    info_i -= (2.0 * null_cache.w2)[:, None] * xp1 * cp[None, :]
    info_i += null_cache.w2[:, None] * (cp * cp)[None, :]
    i_g = np.add.reduceat(info_i if null_cache.sort_idx is None else info_i[null_cache.sort_idx], null_cache.comp_starts, axis=0)
    info_tot = np.maximum(np.sum(i_g, axis=0), 1e-18)
    beta_hat = (((null_cache.r1 + null_cache.r2) @ xp1) - float(np.sum(null_cache.r2)) * cp) / info_tot
    xp1 *= (null_cache.r1_adj + null_cache.r2_adj)[:, None]
    xp1 -= null_cache.r2_adj[:, None] * cp[None, :]
    info_i *= beta_hat[None, :]
    xp1 -= info_i
    e_g = np.add.reduceat(xp1 if null_cache.sort_idx is None else xp1[null_cache.sort_idx], null_cache.comp_starts, axis=0)
    v_g = np.clip(i_g / info_tot[None, :], 0.0, 0.99); inv_1mv = 1.0 / (1.0 - v_g)
    s0 = np.maximum(np.sum((e_g * e_g) * inv_1mv, axis=0), 1e-24)
    se_cr2 = np.sqrt(s0) / info_tot; z_cr2 = beta_hat / se_cr2
    d_g = v_g * inv_1mv
    tr_m = np.sum(d_g * (1.0 - v_g), axis=0)
    tr_m2 = np.sum((d_g * d_g) * (1.0 - 2.0 * v_g), axis=0) + (np.sum(d_g * v_g, axis=0) ** 2)
    df_bm = np.maximum(2.0, (tr_m * tr_m) / np.maximum(tr_m2, 1e-12))
    p_cr2_t = 2.0 * t_dist.sf(np.abs(z_cr2), df=df_bm)
    f0 = int(grid.f0_index)
    signs = np.random.default_rng(int(seed)).choice(np.array([-1.0, 1.0]), size=(max(49, int(n_boot)), null_cache.n_components))
    e0, v0, iv0 = e_g[:, f0], v_g[:, f0], inv_1mv[:, f0]; u_star = signs @ e0
    var_star = np.maximum(float(s0[f0]) - 2.0 * u_star * (signs @ (e0 * v0 * iv0)) + (u_star * u_star) * float(np.sum((v0 * v0) * iv0)), 1e-24)
    p_wild_f0 = float((1 + int(np.sum(np.abs(u_star / np.sqrt(var_star)) >= abs(float(z_cr2[f0])) - 1e-12))) / (signs.shape[0] + 1))
    off_i = grid.offband_indices
    best_off_idx = int(off_i[int(np.argmax(np.abs(z_cr2[off_i])))]); best_off_abs_z = float(abs(z_cr2[best_off_idx]))
    coding_3bp_idx = int(np.argmin(np.abs(grid.periods_bp - 3.0)))
    margin_abs, margin_signed = float(abs(z_cr2[f0]) - best_off_abs_z), float(z_cr2[f0] - best_off_abs_z)

    delta_eq_logit = delta_irs_to_logit(delta_eq_irs, BASELINE_IRS_REF)
    tost = tost_equivalence_1df(float(beta_hat[f0]), float(se_cr2[f0]), delta_eq_logit, df=float(df_bm[f0]), alpha=alpha_tost, power=0.80)
    mde_eq_l = float((t_dist.ppf(1.0 - alpha_tost, df=float(df_bm[f0])) + t_dist.ppf(0.90, df=float(df_bm[f0]))) * float(se_cr2[f0]))
    return {
        "f0_index": f0, "beta_91": beta_hat, "se_cr2_91": se_cr2, "z_cr2_91": z_cr2, "df_bm_91": df_bm, "p_cr2_t_91": p_cr2_t,
        "beta_f0": float(beta_hat[f0]), "se_cr2_f0": float(se_cr2[f0]), "z_cr2_f0": float(z_cr2[f0]), "df_bm_f0": float(df_bm[f0]),
        "p_cr2_t_f0": float(p_cr2_t[f0]), "p_wild_f0": p_wild_f0, "p_primary_f0": float(max(float(p_cr2_t[f0]), p_wild_f0)),
        "best_offband_idx": best_off_idx, "best_offband_period_bp": float(grid.periods_bp[best_off_idx]),
        "best_offband_abs_z": best_off_abs_z, "z_coding_3bp": float(z_cr2[coding_3bp_idx]),
        "studentized_margin_offband_abs": margin_abs, "studentized_margin_offband_signed": margin_signed,
        "beats_all_77_offband": bool(margin_abs > 0.0), "tost_delta_eq_irs": float(delta_eq_irs),
        "tost_delta_eq_logit": float(delta_eq_logit), "tost_p": float(tost.p_tost), "tost_equivalent": bool(tost.equivalent_below_delta),
        "tost_r_upper_95_logit": float(tost.r_upper_95), "tost_r_upper_95_dirs": logit_to_delta_irs(float(tost.r_upper_95)),
        "analytical_mde_80_logit": float(tost.mde_80), "analytical_mde_80_dirs": logit_to_delta_irs(float(tost.mde_80)),
        "mde_equiv_80_logit": mde_eq_l, "mde_equiv_80_dirs": logit_to_delta_irs(mde_eq_l),
    }


def _oof_fold_step(
    z_orth: np.ndarray, x_s: np.ndarray, k1: np.ndarray, m1: np.ndarray, k2: np.ndarray, m2: np.ndarray,
    tr: np.ndarray, te: np.ndarray, g_tr: np.ndarray, w1_tr: np.ndarray, w2_tr: np.ndarray,
    r1_tr: np.ndarray, r2_tr: np.ndarray, h_tr_inv: np.ndarray,
    id1_tr: np.ndarray, id2_tr: np.ndarray, id1_te: np.ndarray, id2_te: np.ndarray,
    mu0_te1: np.ndarray, mu0_te2: np.ndarray, ridge: float,
) -> float:
    p = z_orth.shape[1]
    z_tr, z_te, x_tr, x_te = z_orth[tr], z_orth[te], x_s[tr], x_s[te]
    h_zx = np.empty(p + 1, dtype=np.float64)
    h_zx[:p], h_zx[p] = z_tr.T @ ((w1_tr + w2_tr) * x_tr), float(np.sum(w2_tr * x_tr))
    v_zx = h_tr_inv @ h_zx
    schur = max(float(np.sum((w1_tr + w2_tr) * (x_tr * x_tr)) + ridge - float(h_zx @ v_zx)), 1e-12)
    beta_tr = float(np.sum((r1_tr + r2_tr) * x_tr)) / schur
    g_alt = g_tr - v_zx * beta_tr
    base_tr = z_tr @ g_alt[:p] + beta_tr * x_tr
    r1_a = id1_tr * (k1[tr] - m1[tr] * expit(np.clip(base_tr, -15.0, 15.0)))
    r2_a = id2_tr * (k2[tr] - m2[tr] * expit(np.clip(base_tr + g_alt[p], -15.0, 15.0)))
    grad_g = np.empty(p + 1, dtype=np.float64)
    grad_g[:p], grad_g[p] = z_tr.T @ (r1_a + r2_a) - ridge * g_alt[:p], float(np.sum(r2_a)) - ridge * g_alt[p]
    grad_b = float(np.sum((r1_a + r2_a) * x_tr)) - ridge * beta_tr
    db = (grad_b - float(v_zx @ grad_g)) / schur
    g_alt, beta_tr = g_alt + (h_tr_inv @ grad_g - v_zx * db), beta_tr + db
    b_te = z_te @ g_alt[:p] + beta_tr * x_te
    m1_1, m1_2 = np.clip(expit(np.clip(b_te, -15.0, 15.0)), 1e-12, 1.0 - 1e-12), np.clip(expit(np.clip(b_te + g_alt[p], -15.0, 15.0)), 1e-12, 1.0 - 1e-12)
    m0_1, m0_2 = np.clip(mu0_te1, 1e-12, 1.0 - 1e-12), np.clip(mu0_te2, 1e-12, 1.0 - 1e-12)
    return float(np.sum(
        id1_te * (k1[te] * np.log(m1_1 / m0_1) + (m1[te] - k1[te]) * np.log((1.0 - m1_1) / (1.0 - m0_1)))
        + id2_te * (k2[te] * np.log(m1_2 / m0_2) + (m2[te] - k2[te]) * np.log((1.0 - m1_2) / (1.0 - m0_2)))
    ))


def compute_oof_delta_ll_wgd1(
    x_f0: np.ndarray, k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray,
    null_cache: NullFitCache, *, n_folds: int = 5,
) -> dict[str, Any]:
    """Exact 5-fold WGD1-component-grouped out-of-fold beta-binomial Delta LL above Z_nuis."""
    k1, m1, k2, m2 = (np.asarray(v, dtype=np.float64) for v in (k_i1, m_i1, k_i2, m_i2))
    x_s, z_orth, p, ridge = _std_vec(np.asarray(x_f0, dtype=np.float64)), null_cache.z_orth, null_cache.z_orth.shape[1], null_cache.ridge
    fold_deltas: list[float] = []
    if null_cache.fold_slices is not None or z_orth.shape[0] < 2000:
        slices = null_cache.fold_slices if null_cache.fold_slices is not None else _make_fold_slices(
            z_orth, k1, m1, k2, m2, null_cache.inv_d1, null_cache.inv_d2, null_cache.fold_ids, null_cache.gamma, null_cache.rho_bb, ridge, n_folds,
        )
        fold_deltas = [
            _oof_fold_step(
                z_orth, x_s, k1, m1, k2, m2, sl.tr_idx, sl.te_idx, sl.gamma_tr, sl.w1_tr, sl.w2_tr,
                sl.r1_tr, sl.r2_tr, sl.h_tr_inv, null_cache.inv_d1[sl.tr_idx], null_cache.inv_d2[sl.tr_idx],
                sl.inv_d_te1, sl.inv_d_te2, sl.mu0_te1, sl.mu0_te2, ridge,
            )
            for sl in slices
        ]
    else:
        te_list = [np.flatnonzero(null_cache.fold_ids == f_k) for f_k in range(n_folds)]
        h_folds = [_build_joint_gram(z_orth[te], null_cache.w1[te], null_cache.w2[te]) for te in te_list]
        h_all = sum(h_folds) + ridge * np.eye(p + 1, dtype=np.float64)
        g_all = np.empty(p + 1, dtype=np.float64)
        g_all[:p], g_all[p] = z_orth.T @ (null_cache.r1 + null_cache.r2) - ridge * null_cache.gamma[:p], float(np.sum(null_cache.r2)) - ridge * null_cache.gamma[p]
        for f_k, te in enumerate(te_list):
            tr = np.flatnonzero(null_cache.fold_ids != f_k)
            h_tr_inv = _gram_inv_spd(h_all - h_folds[f_k])
            g_te = np.empty(p + 1, dtype=np.float64)
            g_te[:p], g_te[p] = z_orth[te].T @ (null_cache.r1[te] + null_cache.r2[te]), float(np.sum(null_cache.r2[te]))
            g_tr = null_cache.gamma + h_tr_inv @ (g_all - g_te)
            base_tr, b_te = z_orth[tr] @ g_tr[:p], z_orth[te] @ g_tr[:p]
            mu1_tr, mu2_tr = expit(np.clip(base_tr, -15.0, 15.0)), expit(np.clip(base_tr + g_tr[p], -15.0, 15.0))
            w1_tr, w2_tr = np.maximum(null_cache.inv_d1[tr] * m1[tr] * mu1_tr * (1.0 - mu1_tr), 1e-9), np.maximum(null_cache.inv_d2[tr] * m2[tr] * mu2_tr * (1.0 - mu2_tr), 1e-9)
            r1_tr, r2_tr = null_cache.inv_d1[tr] * (k1[tr] - m1[tr] * mu1_tr), null_cache.inv_d2[tr] * (k2[tr] - m2[tr] * mu2_tr)
            fold_deltas.append(_oof_fold_step(
                z_orth, x_s, k1, m1, k2, m2, tr, te, g_tr, w1_tr, w2_tr, r1_tr, r2_tr, h_tr_inv,
                null_cache.inv_d1[tr], null_cache.inv_d2[tr], null_cache.inv_d1[te], null_cache.inv_d2[te],
                expit(np.clip(b_te, -15.0, 15.0)), expit(np.clip(b_te + g_tr[p], -15.0, 15.0)), ridge,
            ))
    tot = float(sum(fold_deltas))
    return {"oof_delta_ll": tot, "oof_delta_deviance": 2.0 * tot, "oof_positive": bool(tot > 0.0), "fold_delta_lls": fold_deltas}


def fit_rep_separate_slopes(x_f0: np.ndarray, null_cache: NullFitCache) -> dict[str, Any]:
    """Fast Rep 1 and Rep 2 separate FWL slopes, CR2 SEs, and sign concordance."""
    x_s, z_orth = _std_vec(np.asarray(x_f0, dtype=np.float64)), null_cache.z_orth
    out = []
    for w_r, r_r, r_adj, g_inv_r in (
        (null_cache.w1, null_cache.r1, null_cache.r1_rep_adj, null_cache.g1_inv),
        (null_cache.w2, null_cache.r2, null_cache.r2_rep_adj, null_cache.g2_inv),
    ):
        xp = x_s - z_orth @ (g_inv_r @ (z_orth.T @ (w_r * x_s)))
        info_i = w_r * (xp * xp); info_t = max(float(np.sum(info_i)), 1e-18)
        beta_r = float(np.sum(r_r * xp)) / info_t
        e_i = r_adj * xp - info_i * beta_r
        e_g = np.add.reduceat(e_i if null_cache.sort_idx is None else e_i[null_cache.sort_idx], null_cache.comp_starts)
        i_g = np.add.reduceat(info_i if null_cache.sort_idx is None else info_i[null_cache.sort_idx], null_cache.comp_starts)
        se_r = math.sqrt(max(float(np.sum((e_g * e_g) / (1.0 - np.clip(i_g / info_t, 0.0, 0.99)))), 1e-24)) / info_t
        out.append((beta_r, se_r, beta_r / se_r))
    (b1, se1, z1), (b2, se2, z2) = out[0], out[1]
    return {"beta_rep1": float(b1), "se_cr2_rep1": float(se1), "z_cr2_rep1": float(z1), "beta_rep2": float(b2), "se_cr2_rep2": float(se2), "z_cr2_rep2": float(z2), "rep_sign_concordant": bool(b1 * b2 > 0.0)}


def build_iid_oracle_cache(
    k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray, z_orth: np.ndarray, *, ridge: float = 1e-4,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = z_orth.shape[0]
    _, _, _, w1, w2, r1, r2, g_u = _collapsed_irls_solve(
        z_orth, np.asarray(k_i1, dtype=np.float64), np.asarray(m_i1, dtype=np.float64),
        np.asarray(k_i2, dtype=np.float64), np.asarray(m_i2, dtype=np.float64), np.ones(n), np.ones(n), ridge=ridge,
    )
    return w1, w2, r1, r2, _gram_inv_spd(g_u)


def fit_oracle_broken_iid_binomial(
    x_f0: np.ndarray, k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray,
    z_orth: np.ndarray, *, ridge: float = 1e-4, cached_iid_null: tuple[np.ndarray, ...] | None = None,
) -> dict[str, Any]:
    """Naive i.i.d. binomial GLM (phi=1, unclustered Fisher SE) proving broken stats fail loudly."""
    w1, w2, r1, r2, g_inv = build_iid_oracle_cache(k_i1, m_i1, k_i2, m_i2, z_orth, ridge=ridge) if cached_iid_null is None else cached_iid_null
    x_s, p = _std_vec(np.asarray(x_f0, dtype=np.float64)), z_orth.shape[1]
    b_v = np.empty(p + 1, dtype=np.float64); b_v[:p], b_v[p] = z_orth.T @ ((w1 + w2) * x_s), float(np.sum(w2 * x_s))
    c_v = g_inv @ b_v; xp1 = x_s - z_orth @ c_v[:p]; xp2 = xp1 - float(c_v[p])
    info_iid = max(float(np.sum(w1 * xp1 * xp1 + w2 * xp2 * xp2)), 1e-18)
    beta_iid = float(np.sum(r1 * xp1 + r2 * xp2)) / info_iid
    se_iid = math.sqrt(1.0 / info_iid); z_iid = beta_iid / se_iid
    return {"beta_iid": float(beta_iid), "se_iid": float(se_iid), "z_iid": float(z_iid), "p_iid": float(2.0 * norm.sf(abs(z_iid)))}


def evaluate_full_retention_model(
    x_91: np.ndarray, k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray,
    z_orth: np.ndarray, comp_ids: np.ndarray, grid: CompetitorGrid, *,
    null_cache: NullFitCache | None = None, iid_cache: tuple[Any, ...] | None = None,
    n_boot: int = 499, seed: int = 0, alpha_gate: float = 0.025,
    delta_eq_irs: float = DEFAULT_DELTA_EQ_IRS, include_oracle: bool = True,
) -> dict[str, Any]:
    """Run full paired retention inference: 91-freq CR2 + wild + 5-fold OOF Delta LL + Rep1/2 + TOST."""
    nc = null_cache if null_cache is not None else fit_paired_null_model(k_i1, m_i1, k_i2, m_i2, z_orth, comp_ids, build_fold_cache=True)
    scan = scan_91freq_fwl_cr2(x_91, nc, grid, n_boot=n_boot, seed=seed, delta_eq_irs=delta_eq_irs)
    x_f0 = x_91[:, int(grid.f0_index)]
    oof = compute_oof_delta_ll_wgd1(x_f0, k_i1, m_i1, k_i2, m_i2, nc)
    reps = fit_rep_separate_slopes(x_f0, nc)
    rep_agree = bool(reps["rep_sign_concordant"] and (reps["beta_rep1"] * scan["beta_f0"] > 0.0))
    oracle = fit_oracle_broken_iid_binomial(x_f0, k_i1, m_i1, k_i2, m_i2, z_orth, ridge=nc.ridge, cached_iid_null=iid_cache) if include_oracle else None
    full_pass = bool(scan["p_primary_f0"] < alpha_gate and scan["beats_all_77_offband"] and oof["oof_positive"] and rep_agree)
    return {
        "n_loci": int(x_91.shape[0]), "n_wgd1_components": int(nc.n_components),
        "kish_neff_components": float(nc.kish_neff_components), "rho_bb": float(nc.rho_bb),
        "phi_bb_resid": float(nc.phi_bb_resid), "phi_rep_iswi1": float(nc.phi_rep_iswi1),
        "scan": scan, "oof": oof, "reps": {**reps, "rep_sign_concordant_with_pooled": rep_agree},
        "oracle_broken_iid_binomial": oracle, "full_gate_promoted": full_pass,
    }


def inject_beta_binomial_signal(
    k_i1: np.ndarray, m_i1: np.ndarray, k_i2: np.ndarray, m_i2: np.ndarray,
    x_signal: np.ndarray, beta_logit: float, *,
    phi_rep: float = 2.04, rep2_shift: float = 0.370, rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """Inject known log-odds effect beta_logit into ISWI1-KD counts preserving real phi_rep & depths."""
    k1, m1, k2, m2 = (np.asarray(v, dtype=np.float64) for v in (k_i1, m_i1, k_i2, m_i2))
    x_s = _std_vec(np.asarray(x_signal, dtype=np.float64))
    eta0 = logit(np.clip((k1 + k2 + 0.25) / (m1 + m2 + 0.5), 1e-4, 1.0 - 1e-4))
    out: list[np.ndarray] = []
    for m_v, shift in ((m1, -0.5 * rep2_shift), (m2, +0.5 * rep2_shift)):
        p_new = expit(np.clip(eta0 + shift + float(beta_logit) * x_s, -12.0, 12.0))
        rho = np.clip((float(phi_rep) - 1.0) / np.maximum(m_v - 1.0, 1.0), 1e-6, 0.95)
        conc = (1.0 - rho) / rho
        p_draw = rng.beta(np.maximum(p_new * conc, 1e-4), np.maximum((1.0 - p_new) * conc, 1e-4))
        out.append(rng.binomial(m_v.astype(np.int64), np.clip(p_draw, 0.0, 1.0)).astype(np.float64))
    return out[0], out[1]
