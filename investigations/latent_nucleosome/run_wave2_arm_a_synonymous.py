"""Wave-2 Arm W2-A: Co-located counterfactual synonymous vs. protein rotational
decomposition against physical chemical dyads (Yeast H3Q85C & Human HeLa H4S47C).

Enforces ``CORDUROY_DEV_LOCK.json`` and line-1 positive ``DEV`` allow-lists in every
loader. Zero bare ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

import argparse, concurrent.futures as cf, gc, json, math, multiprocessing as mp, os, sys, time
from pathlib import Path
from typing import Any
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"

import numpy as np
from scipy.special import i0e, i1e, logsumexp
from scipy.stats import chi2, f as f_dist, norm

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.conditional_fit import TileBatch, build_buffered_block_folds, log_i0
from investigations.latent_nucleosome.field_projector import extract_12term_baseline_features, project_sequence_field
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, YEAST_DEV_CHROMS, YEAST_DEV_SET, check_path_allowed
from investigations.latent_nucleosome.wave2_staging_and_decomp import CACHE_DIR, RESULTS_DIR, TIER_NAMES, decompose_chrom_coding_field, select_nonoverlapping_intervals
from investigations.tree_of_life.pos_lab.inference_bounds import disk_tost_equivalence, fieller_phase_ci

TILE_BP, HALO_BP, _FORK_FIT_CTX = 512, 28, {}


class DecompTileBatch:
    """Vectorized tile batch carrying exact additive ``z_prot`` and ``Z_syn`` fields."""

    def __init__(self, *, chroms: Any, starts_bp: np.ndarray, tile_bp: int, halo_bp: int, counts_y: np.ndarray, X_B_ext: np.ndarray, re_prot_ext: np.ndarray, im_prot_ext: np.ndarray, re_syn_ext: np.ndarray, im_syn_ext: np.ndarray, exposure_ext: np.ndarray, block_ids: Any, strata: Any = None, re_null_ext: np.ndarray | None = None, im_null_ext: np.ndarray | None = None) -> None:
        self.chroms, self.starts_bp = np.asarray(chroms, dtype=object), np.asarray(starts_bp, dtype=np.int64)
        self.ends_bp, self.tile_bp, self.halo_bp = self.starts_bp + int(tile_bp), int(tile_bp), int(halo_bp)
        self.counts_y = np.ascontiguousarray(counts_y, dtype=np.float64)
        self.tile_totals, self.total_dyads = np.sum(self.counts_y, axis=1), float(np.sum(self.counts_y))
        self.X_B_ext = np.ascontiguousarray(X_B_ext, dtype=np.float64)
        self.re_prot_ext, self.im_prot_ext = np.ascontiguousarray(re_prot_ext, dtype=np.float64), np.ascontiguousarray(im_prot_ext, dtype=np.float64)
        self.re_syn_ext, self.im_syn_ext = np.ascontiguousarray(re_syn_ext, dtype=np.float64), np.ascontiguousarray(im_syn_ext, dtype=np.float64)
        self.exposure_ext = np.ascontiguousarray(exposure_ext, dtype=np.float64)
        self.block_ids = np.asarray([str(b) for b in block_ids], dtype=object)
        self.strata = np.full(self.counts_y.shape[0], "all", dtype=object) if strata is None else np.asarray(strata, dtype=object)
        self.re_null_ext = None if re_null_ext is None else np.ascontiguousarray(re_null_ext, dtype=np.float64)
        self.im_null_ext = None if im_null_ext is None else np.ascontiguousarray(im_null_ext, dtype=np.float64)
        self.n_tiles, self.n_obs, self.l_ext, self.p_B = int(self.counts_y.shape[0]), int(self.counts_y.shape[1]), int(self.X_B_ext.shape[1]), int(self.X_B_ext.shape[2])

    def subset(self, s: np.ndarray) -> DecompTileBatch:
        a = np.asarray(s)
        return DecompTileBatch(chroms=self.chroms[a], starts_bp=self.starts_bp[a], tile_bp=self.tile_bp, halo_bp=self.halo_bp, counts_y=self.counts_y[a], X_B_ext=self.X_B_ext[a], re_prot_ext=self.re_prot_ext[a], im_prot_ext=self.im_prot_ext[a], re_syn_ext=self.re_syn_ext[a], im_syn_ext=self.im_syn_ext[a], exposure_ext=self.exposure_ext[a], block_ids=self.block_ids[a], strata=self.strata[a], re_null_ext=None if self.re_null_ext is None else self.re_null_ext[a], im_null_ext=None if self.im_null_ext is None else self.im_null_ext[a])

    def with_null_syn(self) -> DecompTileBatch:
        if self.re_null_ext is None or self.im_null_ext is None: raise ValueError("Missing null Z_syn arrays")
        return DecompTileBatch(chroms=self.chroms, starts_bp=self.starts_bp, tile_bp=self.tile_bp, halo_bp=self.halo_bp, counts_y=self.counts_y, X_B_ext=self.X_B_ext, re_prot_ext=self.re_prot_ext, im_prot_ext=self.im_prot_ext, re_syn_ext=self.re_null_ext, im_syn_ext=self.im_null_ext, exposure_ext=self.exposure_ext, block_ids=self.block_ids, strata=self.strata)

    def to_tile_batch_for_folds(self) -> TileBatch:
        return TileBatch(chroms=self.chroms, starts_bp=self.starts_bp, ends_bp=self.ends_bp, tile_bp=self.tile_bp, halo_bp=self.halo_bp, counts_y=self.counts_y, X_B_ext=self.X_B_ext, re_z_ext=self.re_prot_ext + self.re_syn_ext, im_z_ext=self.im_prot_ext + self.im_syn_ext, exposure_ext=self.exposure_ext, block_ids=self.block_ids, strata=self.strata)

    @classmethod
    def concat(cls, batches: list[DecompTileBatch]) -> DecompTileBatch:
        b0, has_n = batches[0], all(b.re_null_ext is not None for b in batches)
        return cls(chroms=np.concatenate([b.chroms for b in batches]), starts_bp=np.concatenate([b.starts_bp for b in batches]), tile_bp=b0.tile_bp, halo_bp=b0.halo_bp, counts_y=np.concatenate([b.counts_y for b in batches]), X_B_ext=np.concatenate([b.X_B_ext for b in batches]), re_prot_ext=np.concatenate([b.re_prot_ext for b in batches]), im_prot_ext=np.concatenate([b.im_prot_ext for b in batches]), re_syn_ext=np.concatenate([b.re_syn_ext for b in batches]), im_syn_ext=np.concatenate([b.im_syn_ext for b in batches]), exposure_ext=np.concatenate([b.exposure_ext for b in batches]), block_ids=np.concatenate([b.block_ids for b in batches]), strata=np.concatenate([b.strata for b in batches]), re_null_ext=np.concatenate([b.re_null_ext for b in batches]) if has_n else None, im_null_ext=np.concatenate([b.im_null_ext for b in batches]) if has_n else None)  # type: ignore[arg-type]


def _banded_psf_offsets(kernel: AssayKernel, tile_bp: int, halo_bp: int) -> tuple[list[tuple[int, float]], np.ndarray, np.ndarray]:
    k_mat, k_bar = kernel.matrix_for_tile(tile_bp, halo_bp)
    row0 = k_mat[0, : 2 * halo_bp + 1]
    return [(int(j), float(row0[j])) for j in range(row0.size) if row0[j] > 1e-12], k_mat, k_bar


def _h_bessel_ratio(rho: np.ndarray) -> np.ndarray:
    small = rho < 1e-5; safe = np.where(small, 1.0, rho)
    return np.where(small, 0.5 - (rho * rho) / 16.0, (i1e(safe) / i0e(safe)) / safe)


def _compute_s_b_fixed(batch: DecompTileBatch, theta_b: np.ndarray, mean_b: np.ndarray, sd_b: np.ndarray) -> np.ndarray:
    w_eff = theta_b / sd_b
    c_off = -float(np.dot(mean_b, w_eff))
    return np.einsum("blp,p->bl", batch.X_B_ext, w_eff) + c_off


def _decomp_score_jac_chunk(theta: np.ndarray, mk: str, xb_s: np.ndarray | None, s_b_fixed: np.ndarray | None, rp: np.ndarray, ip: np.ndarray, rs: np.ndarray, is_: np.ndarray, need_jac: bool) -> tuple[np.ndarray, np.ndarray | None]:
    if s_b_fixed is not None:
        s, off = s_b_fixed, 0
    else:
        if xb_s is None: raise RuntimeError("Need xb_s or s_b_fixed")
        off = xb_s.shape[2]; s = np.einsum("blp,p->bl", xb_s, theta[:off])
    if mk == "B":
        return s, (xb_s if need_jac else None)
    if mk == "R_prot":
        bp, ap = float(theta[off]), np.hypot(rp, ip); b_ap = bp * ap; s = s + bp * (-rp) - log_i0(b_ap)
        if not need_jac: return s, None
        j_rot = ((-rp) - ap * (i1e(b_ap) / i0e(b_ap)))[:, :, None]
        return s, (j_rot if s_b_fixed is not None else np.concatenate([xb_s, j_rot], axis=2))  # type: ignore[list-item]
    if mk == "R_prot_syn_1df":
        bp, bs = float(theta[off]), float(theta[off + 1]); u, v = bp * rp + bs * rs, bp * ip + bs * is_; rho = np.hypot(u, v); s = s - u - log_i0(rho)
        if not need_jac: return s, None
        h = _h_bessel_ratio(rho); j_rot = np.stack([(-rp) - h * (u * rp + v * ip), (-rs) - h * (u * rs + v * is_)], axis=2)
        return s, (j_rot if s_b_fixed is not None else np.concatenate([xb_s, j_rot], axis=2))  # type: ignore[list-item]
    if mk == "R_prot_syn_2df":
        bp, bsc, bss = float(theta[off]), float(theta[off + 1]), float(theta[off + 2])
        u, v = bp * rp + bsc * rs - bss * is_, bp * ip + bsc * is_ + bss * rs; rho = np.hypot(u, v); s = s - u - log_i0(rho)
        if not need_jac: return s, None
        h = _h_bessel_ratio(rho); j_rot = np.stack([(-rp) - h * (u * rp + v * ip), (-rs) - h * (u * rs + v * is_), is_ - h * (v * rs - u * is_)], axis=2)
        return s, (j_rot if s_b_fixed is not None else np.concatenate([xb_s, j_rot], axis=2))  # type: ignore[list-item]
    raise ValueError(f"Unknown decomp model_kind {mk!r}")


def forward_decomp_tile_log_probs(theta: np.ndarray, batch: DecompTileBatch, mk: str, kernel: AssayKernel, mean_b: np.ndarray, sd_b: np.ndarray, *, s_b_fixed: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    offs, k_mat, _ = _banded_psf_offsets(kernel, batch.tile_bp, batch.halo_bp)
    probs, tile_ll, log_k = np.empty((batch.n_tiles, batch.n_obs)), np.empty(batch.n_tiles), None
    for s0 in range(0, batch.n_tiles, 1024):
        s1 = min(batch.n_tiles, s0 + 1024); ex, cy = batch.exposure_ext[s0:s1], batch.counts_y[s0:s1]
        xb_s = None if s_b_fixed is not None else (batch.X_B_ext[s0:s1] - mean_b) / sd_b
        s_lat, _ = _decomp_score_jac_chunk(theta, mk, xb_s, None if s_b_fixed is None else s_b_fixed[s0:s1], batch.re_prot_ext[s0:s1], batch.im_prot_ext[s0:s1], batch.re_syn_ext[s0:s1], batch.im_syn_ext[s0:s1], False)
        with np.errstate(divide="ignore"): log_w = np.where(ex > 0.0, s_lat + np.log(np.maximum(ex, 1e-300)), -np.inf)
        w_hat = np.where(ex > 0.0, np.exp(log_w - np.max(log_w, axis=1, keepdims=True)), 0.0)
        q_tilde = np.zeros((s1 - s0, batch.n_obs), dtype=np.float64)
        for j, w in offs: q_tilde += w * w_hat[:, j : j + batch.n_obs]
        z_norm = np.sum(q_tilde, axis=1, keepdims=True); p_b = np.divide(q_tilde, np.maximum(z_norm, 1e-300))
        with np.errstate(divide="ignore"): lp_b = np.where(q_tilde > 0.0, np.log(np.maximum(q_tilde, 1e-300)) - np.log(np.maximum(z_norm, 1e-300)), -np.inf)
        if np.any(under := np.any((cy > 0.0) & (q_tilde <= 1e-260), axis=1) | (z_norm[:, 0] <= 1e-260)):
            if log_k is None:
                with np.errstate(divide="ignore"): log_k = np.where(k_mat > 0.0, np.log(np.maximum(k_mat, 1e-300)), -np.inf)
            for ui in np.flatnonzero(under):
                lse_y = logsumexp(log_w[ui][None, :] + log_k, axis=1); lp_b[ui] = lse_y - float(logsumexp(lse_y)); p_b[ui] = np.exp(lp_b[ui])
        probs[s0:s1], tile_ll[s0:s1] = p_b, np.sum(cy * np.where(cy > 0.0, lp_b, 0.0), axis=1)
    return probs, tile_ll, float(np.sum(tile_ll))


def _decomp_nll_grad_fisher(theta: np.ndarray, batch: DecompTileBatch, mk: str, kernel: AssayKernel, mean_b: np.ndarray, sd_b: np.ndarray, ridge_l2: float, need_fisher: bool, return_tile_grads: bool = False, *, s_b_fixed: np.ndarray | None = None) -> tuple[Any, ...]:
    offs, k_mat, k_bar = _banded_psf_offsets(kernel, batch.tile_bp, batch.halo_bp)
    p_dim, n_obs, l_ext, tot_ll, log_k = theta.size, batch.n_obs, batch.l_ext, 0.0, None
    grad = np.zeros(p_dim, dtype=np.float64)
    fisher = np.zeros((p_dim, p_dim), dtype=np.float64) if need_fisher else None
    tile_grads = np.zeros((batch.n_tiles, p_dim), dtype=np.float64) if return_tile_grads else None
    for s0 in range(0, batch.n_tiles, 512):
        s1 = min(batch.n_tiles, s0 + 512); b_sz = s1 - s0
        ex, cy, nt = batch.exposure_ext[s0:s1], batch.counts_y[s0:s1], batch.tile_totals[s0:s1]
        xb_s = None if s_b_fixed is not None else (batch.X_B_ext[s0:s1] - mean_b) / sd_b
        s_lat, j_chunk = _decomp_score_jac_chunk(theta, mk, xb_s, None if s_b_fixed is None else s_b_fixed[s0:s1], batch.re_prot_ext[s0:s1], batch.im_prot_ext[s0:s1], batch.re_syn_ext[s0:s1], batch.im_syn_ext[s0:s1], True)
        if j_chunk is None: raise RuntimeError("Missing Jacobian chunk")
        with np.errstate(divide="ignore"): log_w = np.where(ex > 0.0, s_lat + np.log(np.maximum(ex, 1e-300)), -np.inf)
        w_hat = np.where(ex > 0.0, np.exp(log_w - np.max(log_w, axis=1, keepdims=True)), 0.0)
        q_tilde = np.zeros((b_sz, n_obs), dtype=np.float64)
        for j, w in offs: q_tilde += w * w_hat[:, j : j + n_obs]
        z_norm = np.maximum(np.sum(q_tilde, axis=1), 1e-300); p_b = q_tilde / z_norm[:, None]
        with np.errstate(divide="ignore"): lp_b = np.where(q_tilde > 0.0, np.log(np.maximum(q_tilde, 1e-300)) - np.log(z_norm[:, None]), -np.inf)
        if np.any(under := np.any((cy > 0.0) & (q_tilde <= 1e-260), axis=1) | (z_norm <= 1e-260)):
            if log_k is None:
                with np.errstate(divide="ignore"): log_k = np.where(k_mat > 0.0, np.log(np.maximum(k_mat, 1e-300)), -np.inf)
            for ui in np.flatnonzero(under):
                lse_y = logsumexp(log_w[ui][None, :] + log_k, axis=1); lp_b[ui] = lse_y - float(logsumexp(lse_y)); p_b[ui] = np.exp(lp_b[ui])
        tot_ll += float(np.sum(cy * np.where(cy > 0.0, lp_b, 0.0)))
        r_y = np.where(cy > 0.0, cy / np.maximum(q_tilde, 1e-300), 0.0)
        rk = np.zeros((b_sz, l_ext), dtype=np.float64)
        for j, w in offs: rk[:, j : j + n_obs] += w * r_y
        wt_d = w_hat * ((nt / z_norm)[:, None] * k_bar[None, :] - rk)
        if tile_grads is not None:
            tile_grads[s0:s1] = -np.einsum("bl,blp->bp", wt_d, j_chunk); grad -= np.sum(tile_grads[s0:s1], axis=0)
        else: grad += np.einsum("bl,blp->p", wt_d, j_chunk)
        if fisher is not None:
            wj = w_hat[:, :, None] * j_chunk; kj = np.zeros((b_sz, n_obs, p_dim), dtype=np.float64)
            for j, w in offs: kj += w * wj[:, j : j + n_obs, :]
            j_bar = np.where(q_tilde[:, :, None] > 0.0, kj / np.maximum(q_tilde[:, :, None], 1e-300), 0.0)
            flat_d = (j_bar - np.sum(p_b[:, :, None] * j_bar, axis=1, keepdims=True)).reshape(-1, p_dim)
            fisher += (flat_d * (nt[:, None] * p_b).reshape(-1, 1)).T @ flat_d
    nll = -tot_ll
    if ridge_l2 > 0.0:
        nll += 0.5 * ridge_l2 * float(np.sum(theta * theta)); grad += ridge_l2 * theta
        if fisher is not None: fisher[np.diag_indices(p_dim)] += ridge_l2
    return (nll, grad, fisher, tile_grads) if return_tile_grads else (nll, grad, fisher)


def _fisher_newton_loop(theta0: np.ndarray, batch: DecompTileBatch, mk: str, kernel: AssayKernel, mean_b: np.ndarray, sd_b: np.ndarray, ridge_l2: float, n_steps: int, s_b_fixed: np.ndarray | None = None) -> np.ndarray:
    theta, damp = theta0.copy(), 1.0
    for _ in range(max(0, int(n_steps))):
        nll0, g0, f0 = _decomp_nll_grad_fisher(theta, batch, mk, kernel, mean_b, sd_b, ridge_l2, True, s_b_fixed=s_b_fixed)
        if f0 is None or float(np.max(np.abs(g0))) < 1e-5: break
        f_sym = 0.5 * (f0 + f0.T); d_sc = max(1e-3, 1e-4 * float(np.mean(np.diag(f_sym))))
        step = np.linalg.solve(f_sym + (damp * d_sc) * np.eye(theta.size), -g0)
        if (sn := float(np.linalg.norm(step))) > 3.0: step *= 3.0 / sn
        accepted = False
        for alpha in (1.0, 0.5, 0.25, 0.1):
            cand = theta + alpha * step
            _, _, ll_c = forward_decomp_tile_log_probs(cand, batch, mk, kernel, mean_b, sd_b, s_b_fixed=s_b_fixed)
            if (-ll_c + 0.5 * ridge_l2 * float(np.sum(cand * cand))) <= nll0 - 1e-12:
                theta, damp, accepted = cand, max(0.25, 0.5 * damp), True; break
        if not accepted: damp *= 4.0
    return theta


def fit_decomp_model(batch: DecompTileBatch, kernel: AssayKernel, mk: str, *, warm_theta_b: np.ndarray | None = None, mean_b: np.ndarray | None = None, sd_b: np.ndarray | None = None, s_b_fixed: np.ndarray | None = None, warm_beta_prot: float | None = None, ridge_l2: float = 1e-4, n_rot_steps: int = 4, n_joint_steps: int = 0, compute_sandwich: bool = False) -> dict[str, Any]:
    p_b = batch.p_B
    if mean_b is None or sd_b is None:
        vr = batch.X_B_ext[batch.exposure_ext > 0.0]; mean_b, sd_raw = np.mean(vr, axis=0), np.std(vr, axis=0); sd_b = np.where(sd_raw > 1e-8, sd_raw, 1.0)
    if mk == "B":
        th_b = _fisher_newton_loop(np.zeros(p_b) if warm_theta_b is None else warm_theta_b, batch, "B", kernel, mean_b, sd_b, ridge_l2, max(3, n_joint_steps))
        return {"theta": th_b, "mean_b": mean_b, "sd_b": sd_b, "p_B": p_b}
    th_b0 = np.zeros(p_b) if warm_theta_b is None else warm_theta_b.copy()
    sbf = _compute_s_b_fixed(batch, th_b0, mean_b, sd_b) if s_b_fixed is None else s_b_fixed
    n_rot = {"R_prot": 1, "R_prot_syn_1df": 2, "R_prot_syn_2df": 3}[mk]
    th_r0 = np.zeros(n_rot, dtype=np.float64)
    bp0 = 2.0 if warm_beta_prot is None else float(warm_beta_prot)
    th_r0[0] = bp0
    if n_rot >= 2:
        best_ll, best_bs = -math.inf, 0.0
        for bs_try in (0.0, bp0):
            cand = th_r0.copy(); cand[1] = bs_try
            _, _, ll_t = forward_decomp_tile_log_probs(cand, batch, mk, kernel, mean_b, sd_b, s_b_fixed=sbf)
            if ll_t > best_ll: best_ll, best_bs = ll_t, bs_try
        th_r0[1] = best_bs
    th_r = _fisher_newton_loop(th_r0, batch, mk, kernel, mean_b, sd_b, ridge_l2, n_rot_steps, s_b_fixed=sbf)
    theta = np.concatenate([th_b0, th_r])
    if n_joint_steps > 0:
        theta = _fisher_newton_loop(theta, batch, mk, kernel, mean_b, sd_b, ridge_l2, n_joint_steps, s_b_fixed=None)
    out: dict[str, Any] = {"theta": theta, "mean_b": mean_b, "sd_b": sd_b, "p_B": p_b}
    if compute_sandwich:
        _, _, fish, tg = _decomp_nll_grad_fisher(theta, batch, mk, kernel, mean_b, sd_b, ridge_l2, True, True)
        if fish is not None:
            uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True); nb = int(uniq_b.size)
            g_blk = np.zeros((nb, theta.size), dtype=np.float64); np.add.at(g_blk, inv_b, tg)
            f_inv = np.linalg.pinv(0.5 * (fish + fish.T), rcond=1e-12)
            out["sandwich_cov"], out["n_blocks"] = f_inv @ ((nb / max(1.0, nb - 1.0)) * (g_blk.T @ g_blk)) @ f_inv, nb
    return out


def _block_oof_stats(batch: DecompTileBatch, ll_num: np.ndarray, ll_den: np.ndarray) -> dict[str, Any]:
    diff = ll_num - ll_den; uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True); nb = int(uniq_b.size)
    bd, bdy = np.bincount(inv_b, weights=diff, minlength=nb), np.bincount(inv_b, weights=batch.tile_totals, minlength=nb)
    tot = float(np.sum(bdy)); pd = float(np.sum(bd) / max(tot, 1e-15))
    if nb >= 2:
        res = bd - pd * bdy; se = float(math.sqrt((nb / (nb - 1.0)) * float(np.sum(res * res)) / max(tot * tot, 1e-30)))
        bm = bd / np.maximum(bdy, 1e-15); eq_b, se_b = float(np.mean(bm)), float(np.std(bm, ddof=1) / math.sqrt(nb))
    else: se, eq_b, se_b = 0.0, pd, 0.0
    return {"n_blocks": nb, "per_dyad_delta_ll_nats": pd, "per_dyad_block_se": se, "per_dyad_z": float(pd / se) if se > 1e-15 else 0.0, "per_dyad_ci95": [pd - 1.959964 * se, pd + 1.959964 * se], "equal_block_delta_ll_nats": eq_b, "equal_block_se": se_b, "equal_block_z": float(eq_b / se_b) if se_b > 1e-15 else 0.0}


def _direct_dyad_syn_alignment(batch: DecompTileBatch, oof_probs_b: np.ndarray, *, delta_eq_align: float = 0.015) -> dict[str, Any]:
    h, t, nt = batch.halo_bp, batch.tile_bp, batch.tile_totals
    r_in, q_in = -batch.re_syn_ext[:, h : h + t], batch.im_syn_ext[:, h : h + t]
    dyad_r, dyad_q, base_r, base_q = np.sum(batch.counts_y * r_in, axis=1) / nt, np.sum(batch.counts_y * q_in, axis=1) / nt, np.sum(oof_probs_b * r_in, axis=1), np.sum(oof_probs_b * q_in, axis=1)

    def _blk_vec(v_r: np.ndarray, v_q: np.ndarray) -> dict[str, Any]:
        uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True); nb = int(uniq_b.size)
        b_wt = np.bincount(inv_b, weights=nt, minlength=nb); tot = float(np.sum(b_wt))
        m_r, m_q, w_f = float(np.sum(nt * v_r) / tot), float(np.sum(nt * v_q) / tot), b_wt / tot
        em = np.column_stack(((np.bincount(inv_b, weights=nt * v_r, minlength=nb) / tot) - w_f * m_r, (np.bincount(inv_b, weights=nt * v_q, minlength=nb) / tot) - w_f * m_q))
        cov = (nb / max(1.0, nb - 1.0)) * (em.T @ em) if nb >= 2 else np.eye(2) * 1e-12
        se_r, mv, t2, p2 = float(math.sqrt(max(cov[0, 0], 1e-30))), np.array([m_r, m_q]), 0.0, 1.0
        tost_d: dict[str, Any] = {"delta_eq": delta_eq_align, "r_upper_95": float("nan"), "p_tost": 1.0, "equivalent_below_delta": False, "mde_80": float("nan")}
        if nb >= 3 and float(np.linalg.det(cov)) > 1e-30:
            t2 = float(fieller_phase_ci(mv, cov, df=float(nb - 1), alpha=0.05, method="hotelling").t2_stat)
            p2 = float(f_dist.sf(((nb - 2.0) / (2.0 * (nb - 1.0))) * t2, 2.0, float(nb - 2)))
            tost = disk_tost_equivalence(mv, cov, delta_eq=delta_eq_align, df=float(nb - 1))
            tost_d = {"delta_eq": delta_eq_align, "r_upper_95": float(tost.r_upper_95), "p_tost": float(tost.p_tost), "equivalent_below_delta": bool(tost.equivalent_below_delta), "mde_80": float(tost.mde_80)}
        return {"mean_in_register_r_syn": m_r, "se_in_register_r_syn": se_r, "z_in_register_1df": float(m_r / se_r) if se_r > 1e-15 else 0.0, "p_in_register_two_sided": float(2.0 * norm.sf(abs(m_r / se_r))) if se_r > 1e-15 else 1.0, "mean_quadrature_q_syn": m_q, "n_blocks": nb, "hotelling_t2_2df": t2, "hotelling_p_2df": p2, "disk_tost": tost_d}

    return {"excess_dyad_minus_model_B": _blk_vec(dyad_r - base_r, dyad_q - base_q), "unconditional_dyad_vs_zero": _blk_vec(dyad_r, dyad_q), "mean_r_syn_dyad": float(np.sum(nt * dyad_r) / np.sum(nt)), "mean_r_syn_model_B": float(np.sum(nt * base_r) / np.sum(nt))}


def _fold_worker_base_and_syn(slot: int) -> dict[str, Any]:
    batch, kern, folds, do_null = _FORK_FIT_CTX["batch"], _FORK_FIT_CTX["kernel"], _FORK_FIT_CTX["folds"], _FORK_FIT_CTX["do_null"]
    tr_idx, te_idx = folds[slot]; tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
    fb = fit_decomp_model(tr_b, kern, "B", n_joint_steps=3)
    sb_tr, sb_te = _compute_s_b_fixed(tr_b, fb["theta"], fb["mean_b"], fb["sd_b"]), _compute_s_b_fixed(te_b, fb["theta"], fb["mean_b"], fb["sd_b"])
    pr_b, ll_b, _ = forward_decomp_tile_log_probs(fb["theta"], te_b, "B", kern, fb["mean_b"], fb["sd_b"])
    fp = fit_decomp_model(tr_b, kern, "R_prot", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, n_rot_steps=4)
    _, ll_p, _ = forward_decomp_tile_log_probs(fp["theta"][batch.p_B :], te_b, "R_prot", kern, fp["mean_b"], fp["sd_b"], s_b_fixed=sb_te)
    bp_init = float(fp["theta"][batch.p_B])
    f1 = fit_decomp_model(tr_b, kern, "R_prot_syn_1df", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, warm_beta_prot=bp_init, n_rot_steps=4)
    _, ll_1, _ = forward_decomp_tile_log_probs(f1["theta"][batch.p_B :], te_b, "R_prot_syn_1df", kern, f1["mean_b"], f1["sd_b"], s_b_fixed=sb_te)
    f2 = fit_decomp_model(tr_b, kern, "R_prot_syn_2df", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, warm_beta_prot=bp_init, n_rot_steps=4)
    _, ll_2, _ = forward_decomp_tile_log_probs(f2["theta"][batch.p_B :], te_b, "R_prot_syn_2df", kern, f2["mean_b"], f2["sd_b"], s_b_fixed=sb_te)
    ll_1n = ll_2n = None
    if do_null:
        tr_n, te_n = tr_b.with_null_syn(), te_b.with_null_syn()
        f1n = fit_decomp_model(tr_n, kern, "R_prot_syn_1df", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, warm_beta_prot=bp_init, n_rot_steps=4)
        _, ll_1n, _ = forward_decomp_tile_log_probs(f1n["theta"][batch.p_B :], te_n, "R_prot_syn_1df", kern, f1n["mean_b"], f1n["sd_b"], s_b_fixed=sb_te)
        f2n = fit_decomp_model(tr_n, kern, "R_prot_syn_2df", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, warm_beta_prot=bp_init, n_rot_steps=4)
        _, ll_2n, _ = forward_decomp_tile_log_probs(f2n["theta"][batch.p_B :], te_n, "R_prot_syn_2df", kern, f2n["mean_b"], f2n["sd_b"], s_b_fixed=sb_te)
    return {"slot": slot, "pr_b": pr_b, "ll_b": ll_b, "ll_p": ll_p, "ll_1": ll_1, "ll_2": ll_2, "ll_1n": ll_1n, "ll_2n": ll_2n}


def _pack_stratum_summary(batch: DecompTileBatch, kernel: AssayKernel, oof_b: np.ndarray, oof_p: np.ndarray, oof_1: np.ndarray, oof_2: np.ndarray, oof_pr_b: np.ndarray, fb_full: dict[str, Any], fp_full: dict[str, Any], sbf_full: np.ndarray, delta_eq_beta: float) -> dict[str, Any]:
    p_b, bp_init = batch.p_B, float(fp_full["theta"][batch.p_B])
    f1 = fit_decomp_model(batch, kernel, "R_prot_syn_1df", warm_theta_b=fb_full["theta"], mean_b=fb_full["mean_b"], sd_b=fb_full["sd_b"], s_b_fixed=sbf_full, warm_beta_prot=bp_init, n_rot_steps=4, n_joint_steps=1, compute_sandwich=True)
    f2 = fit_decomp_model(batch, kernel, "R_prot_syn_2df", warm_theta_b=fb_full["theta"], mean_b=fb_full["mean_b"], sd_b=fb_full["sd_b"], s_b_fixed=sbf_full, warm_beta_prot=bp_init, n_rot_steps=4, n_joint_steps=1, compute_sandwich=True)
    bp, bs = float(f1["theta"][p_b]), float(f1["theta"][p_b + 1]); c1 = f1["sandwich_cov"][p_b : p_b + 2, p_b : p_b + 2]
    se_p, se_s, c_ps = float(math.sqrt(max(c1[0, 0], 1e-30))), float(math.sqrt(max(c1[1, 1], 1e-30))), float(c1[0, 1])
    rat = float(bs / bp) if abs(bp) > 1e-8 else float("nan")
    se_rat = float(math.sqrt(max((c1[1, 1] / (bp * bp) - 2.0 * bs * c_ps / (bp ** 3) + (bs * bs) * c1[0, 0] / (bp ** 4)) if abs(bp) > 1e-8 else 0.0, 0.0)))
    se_diff = float(math.sqrt(max(c1[0, 0] + c1[1, 1] - 2.0 * c_ps, 1e-30)))
    bsc, bss = float(f2["theta"][p_b + 1]), float(f2["theta"][p_b + 2]); c2, nb = f2["sandwich_cov"][p_b + 1 : p_b + 3, p_b + 1 : p_b + 3], int(f2["n_blocks"])
    th2 = np.array([bsc, bss], dtype=np.float64)
    t2_2df = float(fieller_phase_ci(th2, c2, df=float(nb - 1), alpha=0.05, method="hotelling").t2_stat)
    p_2df = float(f_dist.sf(((nb - 2.0) / (2.0 * (nb - 1.0))) * t2_2df, 2.0, float(nb - 2))) if nb > 2 else float(chi2.sf(t2_2df, 2))
    tost2 = disk_tost_equivalence(th2, c2, delta_eq=delta_eq_beta, df=float(nb - 1))
    return {
        "n_tiles": batch.n_tiles, "total_dyads": batch.total_dyads, "n_blocks": nb,
        "oof_delta_ll": {"R_prot_over_B": _block_oof_stats(batch, oof_p, oof_b), "R_prot_syn_1df_over_R_prot": _block_oof_stats(batch, oof_1, oof_p), "R_prot_syn_2df_over_R_prot": _block_oof_stats(batch, oof_2, oof_p), "R_prot_syn_1df_over_B": _block_oof_stats(batch, oof_1, oof_b)},
        "couplings_1df_sandwich": {"beta_prot_alone": float(fp_full["theta"][p_b]), "beta_prot": bp, "se_prot": se_p, "z_prot": float(bp / se_p), "beta_syn": bs, "se_syn": se_s, "z_syn": float(bs / se_s), "p_syn_two_sided": float(2.0 * norm.sf(abs(bs / se_s))), "ratio_beta_syn_over_prot": rat, "se_ratio": se_rat, "ratio_ci95": [rat - 1.959964 * se_rat, rat + 1.959964 * se_rat], "z_beta_syn_minus_prot": float((bs - bp) / se_diff)},
        "couplings_2df_sandwich": {"beta_prot": float(f2["theta"][p_b]), "beta_syn_c": bsc, "beta_syn_s": bss, "se_syn_c": float(math.sqrt(max(c2[0, 0], 1e-30))), "se_syn_s": float(math.sqrt(max(c2[1, 1], 1e-30))), "amplitude_syn": float(math.hypot(bsc, bss)), "phase_offset_from_pi_rad": float(math.atan2(bss, bsc)), "hotelling_t2_2df": t2_2df, "hotelling_p_2df": p_2df, "disk_tost_beta": {"delta_eq": delta_eq_beta, "r_upper_95": float(tost2.r_upper_95), "p_tost": float(tost2.p_tost), "equivalent_below_delta": bool(tost2.equivalent_below_delta), "mde_80": float(tost2.mde_80)}},
        "direct_dyad_syn_alignment": _direct_dyad_syn_alignment(batch, oof_pr_b),
    }


def evaluate_arm_a_stratum(batch: DecompTileBatch, kernel: AssayKernel, *, n_folds: int = 5, buffer_bp: int = 100_000, delta_eq_beta: float = 0.50, run_pseudo_null: bool = True, max_workers: int = 4) -> dict[str, Any]:
    folds = build_buffered_block_folds(batch.to_tile_batch_for_folds(), n_folds=n_folds, buffer_bp=buffer_bp)
    do_null = bool(run_pseudo_null and batch.re_null_ext is not None)
    oof_b, oof_p, oof_1, oof_2, oof_1n, oof_2n = (np.zeros(batch.n_tiles) for _ in range(6))
    oof_pr_b = np.zeros((batch.n_tiles, batch.n_obs))
    _FORK_FIT_CTX.update({"batch": batch, "kernel": kernel, "folds": folds, "do_null": do_null})
    mw = min(max_workers, len(folds), 3 if batch.n_tiles > 8_000 else 4)
    if mw > 1 and batch.n_tiles >= 120:
        with cf.ProcessPoolExecutor(max_workers=mw, mp_context=mp.get_context("fork")) as pool:
            f_res = list(pool.map(_fold_worker_base_and_syn, range(len(folds))))
    else: f_res = [_fold_worker_base_and_syn(sl) for sl in range(len(folds))]
    _FORK_FIT_CTX.clear()
    for fr in f_res:
        te = folds[fr["slot"]][1]
        oof_pr_b[te], oof_b[te], oof_p[te], oof_1[te], oof_2[te] = fr["pr_b"], fr["ll_b"], fr["ll_p"], fr["ll_1"], fr["ll_2"]
        if do_null and fr["ll_1n"] is not None and fr["ll_2n"] is not None: oof_1n[te], oof_2n[te] = fr["ll_1n"], fr["ll_2n"]
    fb_full = fit_decomp_model(batch, kernel, "B", n_joint_steps=3)
    sbf_full = _compute_s_b_fixed(batch, fb_full["theta"], fb_full["mean_b"], fb_full["sd_b"])
    fp_full = fit_decomp_model(batch, kernel, "R_prot", warm_theta_b=fb_full["theta"], mean_b=fb_full["mean_b"], sd_b=fb_full["sd_b"], s_b_fixed=sbf_full, n_rot_steps=4, n_joint_steps=1)
    out = _pack_stratum_summary(batch, kernel, oof_b, oof_p, oof_1, oof_2, oof_pr_b, fb_full, fp_full, sbf_full, delta_eq_beta)
    if do_null: out["pseudo_observed_syn_null"] = _pack_stratum_summary(batch.with_null_syn(), kernel, oof_b, oof_p, oof_1n, oof_2n, oof_pr_b, fb_full, fp_full, sbf_full, delta_eq_beta)
    return out


def _build_yeast_decomp_worker(args: tuple[str, str, int, int]) -> dict[str, Any]:
    ch, ensemble, n_draws, blk_bp = args
    if ch not in YEAST_DEV_SET: raise PermissionError(f"Non-DEV yeast chrom {ch}")
    y_annot = np.load(CACHE_DIR / "yeast_dev_eval_annot.npz", allow_pickle=False)
    with np.load(CACHE_DIR / f"yeast_dev_{ch}.npz", allow_pickle=False) as z:
        n, seq = int(z["chrom_len"]), z["seq_ascii"].copy()
        hm, d_pool = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool), np.zeros(n, dtype=np.float64)
        for rk in ("rep1", "rep2", "rep3"):
            pr, wr = z[f"{rk}_pos0"], z[f"{rk}_weight"]
            np.add.at(d_pool, pr, np.rint(wr.astype(np.float64) / (float(np.min(wr[wr > 0])) if wr.size else 1.0)))
    sel = y_annot["cds_chrom"] == ch
    ivs = [(int(s), int(e), int(st), int(ph)) for s, e, st, ph in zip(y_annot["cds_start0"][sel], y_annot["cds_end0"][sel], y_annot["cds_strand"][sel], y_annot["cds_phase"][sel])]
    dec = decompose_chrom_coding_field(seq, hm, ivs, ensemble=ensemble, n_draws=n_draws, seed=20270300 + (abs(hash((ch, ensemble))) % 100_000), include_null_draw=(ensemble != "C_broken_nuc"))
    fld = project_sequence_field(seq, hard_mask=hm)
    km, _ = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP).matrix_for_tile(TILE_BP, HALO_BP)
    starts = np.arange(max(HALO_BP, 74), n - 74 - HALO_BP - TILE_BP + 1, TILE_BP, dtype=np.int64)
    ext_idx, obs_idx = starts[:, None] + np.arange(-HALO_BP, TILE_BP + HALO_BP, dtype=np.int64)[None, :], starts[:, None] + np.arange(TILE_BP, dtype=np.int64)[None, :]
    exp_f = fld.valid_center[ext_idx].astype(np.float64); cy_f = np.where((exp_f @ km.T) >= 1e-6, d_pool[obs_idx], 0.0)
    cds_m = dec["coding_base_mask"]; cs_cds = np.concatenate(([0], np.cumsum(cds_m, dtype=np.int32)))
    keep_g = ((cs_cds[starts + TILE_BP] - cs_cds[starts]) >= 256) & (np.sum(cy_f, axis=1) >= 20.0) & (np.sum(exp_f[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 128)
    exp_s = exp_f * cds_m[ext_idx].astype(np.float64); cy_s = np.where(cds_m[obs_idx] & ((exp_s @ km.T) >= 1e-6), d_pool[obs_idx], 0.0)
    keep_s = (np.sum(cy_s, axis=1) >= 20.0) & (np.sum(exp_s[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 128)

    def _pack(mk_t: np.ndarray, ea: np.ndarray, ca: np.ndarray, lbl: str) -> DecompTileBatch | None:
        if not np.any(mk_t): return None
        st_k, ex_k = starts[mk_t], ext_idx[mk_t]; fu, inv = np.unique(ex_k.ravel(), return_inverse=True)
        xb = extract_12term_baseline_features(fld, fu)[inv].reshape(st_k.size, TILE_BP + 2 * HALO_BP, 12)
        return DecompTileBatch(chroms=np.full(st_k.size, ch, dtype=object), starts_bp=st_k, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=ca[mk_t], X_B_ext=xb, re_prot_ext=dec["re_prot"][ex_k], im_prot_ext=dec["im_prot"][ex_k], re_syn_ext=dec["re_syn"][ex_k], im_syn_ext=dec["im_syn"][ex_k], exposure_ext=ea[mk_t], block_ids=[f"{ch}:{int(a) // blk_bp}" for a in st_k], strata=np.full(st_k.size, lbl, dtype=object), re_null_ext=dec["re_syn_null"][ex_k] if ensemble != "C_broken_nuc" else None, im_null_ext=dec["im_syn_null"][ex_k] if ensemble != "C_broken_nuc" else None)

    return {"tb_genic": _pack(keep_g, exp_f, cy_f, "genic_cds"), "tb_strict": _pack(keep_s, exp_s, cy_s, "strict_within_cds"), "decomp_diag": {k: dec[k] for k in ("max_linear_decomp_err", "v_cond_coding", "n_intervals", "n_dead_intervals")}}


def _build_human_chrom_decomp_worker(args: tuple[str, str, int, bool]) -> dict[str, Any]:
    ch, ensemble, n_draws, smoke = args
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Non-DEV human chrom {ch}")
    ha, he = np.load(CACHE_DIR / "human_dev_eval_annot.npz", allow_pickle=False), np.load(CACHE_DIR / "human_dev_gse296336_expr.npz", allow_pickle=False)
    with np.load(CACHE_DIR / f"human_dev_{ch}.npz", allow_pickle=False) as z:
        n, seq, hm = int(z["chrom_len"]), z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool)
        p1, w1, p2, w2 = z["rep1_pos0"], z["rep1_weight"], z["rep2_pos0"], z["rep2_weight"]
    with np.load(CACHE_DIR / f"human_dev_mitotic_{ch}.npz", allow_pickle=False) as zm:
        mp1, mw1, mp2, mw2 = zm["m_rep1_pos0"], zm["m_rep1_weight"], zm["m_rep2_pos0"], zm["m_rep2_weight"]

    sel_ex = np.flatnonzero(ha["exon_chrom"] == ch)
    idx_ex = sel_ex[select_nonoverlapping_intervals(ha["exon_start0"][sel_ex], ha["exon_end0"][sel_ex], priorities=ha["exon_is_mane"][sel_ex].astype(np.float64))]
    ex_s, ex_e, ex_st, ex_fr, ex_mane, ex_tier, ex_nsc = ha["exon_start0"][idx_ex], ha["exon_end0"][idx_ex], ha["exon_strand"][idx_ex], ha["exon_frame"][idx_ex], ha["exon_is_mane"][idx_ex], he["exon_expr_tier"][idx_ex], he["exon_ns_count"][idx_ex]
    ex_m = np.zeros(n, dtype=bool)
    for k_i in range(ex_s.size): ex_m[int(ex_s[k_i]) : int(ex_e[k_i])] = True

    s0_grid = max(HALO_BP, 74); starts_all = np.arange(s0_grid, n - 74 - HALO_BP - TILE_BP + 1, TILE_BP, dtype=np.int64)
    n_st = starts_all.size; s_end = s0_grid + n_st * TILE_BP
    def _tile_bin_sums(pos: np.ndarray, wt: np.ndarray) -> np.ndarray:
        m = (pos >= s0_grid) & (pos < s_end)
        return np.bincount((pos[m] - s0_grid) // TILE_BP, weights=wt[m].astype(np.float64), minlength=n_st)
    td1, td2 = _tile_bin_sums(p1, w1), _tile_bin_sums(p2, w2)
    tval, tex = (~hm[s0_grid:s_end]).reshape(n_st, TILE_BP).sum(axis=1), ex_m[s0_grid:s_end].reshape(n_st, TILE_BP).sum(axis=1)
    del ex_m
    cod_all = starts_all[(tex > 0) & (tval >= 128) & ((td1 + td2) >= 20.0) & (td2 >= 5.0)]
    cod_s = cod_all[::3] if smoke else (cod_all[np.unique(np.linspace(0, cod_all.size - 1, max(1, int(math.ceil(0.365 * cod_all.size))), dtype=np.int64))] if cod_all.size > 0 else cod_all)
    if cod_s.size == 0: return {"tb_all": None, "tb_strict": None, "tb_mito_strict": None, "tile_meta": None, "decomp_diag": {}}

    islands: list[list[int]] = []
    for a in cod_s.tolist():
        lo, hi = max(0, a - 1536), min(n, a + TILE_BP + 1536)
        if islands and lo <= islands[-1][1]: islands[-1][1] = max(islands[-1][1], hi)
        else: islands.append([lo, hi])
    def _slice_dense(lo_i: int, hi_i: int, pa: np.ndarray, wa: np.ndarray, pb: np.ndarray, wb: np.ndarray) -> np.ndarray:
        out = np.zeros(hi_i - lo_i, dtype=np.float64)
        for p_arr, w_arr in ((pa, wa), (pb, wb)):
            i0, i1 = int(np.searchsorted(p_arr, lo_i, "left")), int(np.searchsorted(p_arr, hi_i, "left"))
            if i1 > i0: np.add.at(out, p_arr[i0:i1] - lo_i, w_arr[i0:i1].astype(np.float64))
        return out
    km, _ = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP).matrix_for_tile(TILE_BP, HALO_BP)
    parts_all, parts_str, parts_mito, meta_mane, meta_tier, meta_expr = [], [], [], [], [], []
    max_err, sum_o2, sum_s2, n_iv, n_dead = 0.0, 0.0, 0.0, 0, 0
    obs_offs, ext_offs, base_seed = np.arange(TILE_BP, dtype=np.int64), np.arange(-HALO_BP, TILE_BP + HALO_BP, dtype=np.int64), 20270500 + (abs(hash((ch, ensemble))) % 100_000)

    for isl_i, (lo, hi) in enumerate(islands):
        sub_t = cod_s[(cod_s >= lo) & (cod_s + TILE_BP <= hi)]
        if sub_t.size == 0: continue
        ov = np.flatnonzero((ex_e > lo) & (ex_s < hi))
        if ov.size: lo, hi = min(lo, int(np.min(ex_s[ov]))), max(hi, int(np.max(ex_e[ov]))); ov = np.flatnonzero((ex_e > lo) & (ex_s < hi))
        sub_seq, sub_hm = seq[lo:hi], hm[lo:hi]
        dec = decompose_chrom_coding_field(sub_seq, sub_hm, [(int(ex_s[i]) - lo, int(ex_e[i]) - lo, int(ex_st[i]), int(ex_fr[i])) for i in ov.tolist()], ensemble=ensemble, n_draws=n_draws, seed=base_seed + isl_i, include_null_draw=(ensemble != "C_broken_nuc"))
        fld = project_sequence_field(sub_seq, hard_mask=sub_hm); max_err = max(max_err, dec["max_linear_decomp_err"])
        in_c = dec["valid_center"] & dec["coding_base_mask"]; sum_o2 += float(np.sum(dec["re_obs"][in_c] ** 2 + dec["im_obs"][in_c] ** 2)); sum_s2 += float(np.sum(dec["re_syn"][in_c] ** 2 + dec["im_syn"][in_c] ** 2))
        n_iv += int(dec["n_intervals"]); n_dead += int(dec["n_dead_intervals"])
        d_ns_loc, d_m_loc = _slice_dense(lo, hi, p1, w1, p2, w2), _slice_dense(lo, hi, mp1, mw1, mp2, mw2)
        rel_s = sub_t - lo; ext_k, obs_k = rel_s[:, None] + ext_offs[None, :], rel_s[:, None] + obs_offs[None, :]
        exp_f = fld.valid_center[ext_k].astype(np.float64); cy_f = np.where((exp_f @ km.T) >= 1e-6, d_ns_loc[obs_k], 0.0)
        keep_a = (np.sum(cy_f, axis=1) >= 1.0) & (np.sum(exp_f[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 32)
        if not np.any(keep_a): continue
        st_a, ek_a, ok_a = sub_t[keep_a], ext_k[keep_a], obs_k[keep_a]; fu, inv = np.unique(ek_a.ravel(), return_inverse=True)
        xb_a = extract_12term_baseline_features(fld, fu)[inv].reshape(st_a.size, TILE_BP + 2 * HALO_BP, 12)
        for a_bp in st_a.tolist():
            ov_t = ov[(ex_e[ov] > a_bp) & (ex_s[ov] < a_bp + TILE_BP)]
            if ov_t.size:
                ov_len = np.minimum(ex_e[ov_t], a_bp + TILE_BP) - np.maximum(ex_s[ov_t], a_bp)
                dom = int(ov_t[int(np.argmax(ov_len))])
                meta_mane.append(int(ex_mane[dom])); meta_tier.append(int(ex_tier[dom])); meta_expr.append(int(ex_nsc[dom] > 0))
            else: meta_mane.append(0); meta_tier.append(-1); meta_expr.append(0)
        tb_a = DecompTileBatch(chroms=np.full(st_a.size, ch, dtype=object), starts_bp=st_a, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cy_f[keep_a], X_B_ext=xb_a, re_prot_ext=dec["re_prot"][ek_a], im_prot_ext=dec["im_prot"][ek_a], re_syn_ext=dec["re_syn"][ek_a], im_syn_ext=dec["im_syn"][ek_a], exposure_ext=exp_f[keep_a], block_ids=[f"{ch}:{int(a) // 100_000}" for a in st_a], re_null_ext=dec["re_syn_null"][ek_a] if ensemble != "C_broken_nuc" else None, im_null_ext=dec["im_syn_null"][ek_a] if ensemble != "C_broken_nuc" else None)
        parts_all.append(tb_a)
        ex_sub = dec["coding_base_mask"]; exp_s = exp_f[keep_a] * ex_sub[ek_a].astype(np.float64); reach_s = ex_sub[ok_a] & ((exp_s @ km.T) >= 1e-6)
        for cy_raw, dst in ((cy_f[keep_a], parts_str), (d_m_loc[ok_a], parts_mito)):
            cy_s = np.where(reach_s, cy_raw, 0.0); ks = (np.sum(cy_s, axis=1) >= 15.0) & (np.sum(exp_s[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 64)
            if np.any(ks):
                ss = tb_a.subset(ks)
                dst.append(DecompTileBatch(chroms=ss.chroms, starts_bp=ss.starts_bp, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cy_s[ks], X_B_ext=ss.X_B_ext, re_prot_ext=ss.re_prot_ext, im_prot_ext=ss.im_prot_ext, re_syn_ext=ss.re_syn_ext, im_syn_ext=ss.im_syn_ext, exposure_ext=exp_s[ks], block_ids=ss.block_ids, re_null_ext=ss.re_null_ext, im_null_ext=ss.im_null_ext))
    return {"tb_all": DecompTileBatch.concat(parts_all) if parts_all else None, "tb_strict": DecompTileBatch.concat(parts_str) if parts_str else None, "tb_mito_strict": DecompTileBatch.concat(parts_mito) if parts_mito else None, "tile_meta": {"is_mane": np.asarray(meta_mane, dtype=np.uint8), "expr_tier": np.asarray(meta_tier, dtype=np.int8), "is_expressed": np.asarray(meta_expr, dtype=np.uint8)}, "decomp_diag": {"max_linear_decomp_err": max_err, "v_cond_coding": (sum_s2 / sum_o2) if sum_o2 > 1e-18 else 0.0, "n_intervals": n_iv, "n_dead_intervals": n_dead}}


def _aggregate_diag(diags: list[dict[str, Any]]) -> dict[str, Any]:
    d_ok = [d for d in diags if d]
    n_iv, n_dead = sum(int(d.get("n_intervals", 0)) for d in d_ok), sum(int(d.get("n_dead_intervals", 0)) for d in d_ok)
    v_w = sum(float(d.get("v_cond_coding", 0.0)) * int(d.get("n_intervals", 0)) for d in d_ok)
    return {"max_linear_decomp_err": max((float(d.get("max_linear_decomp_err", 0.0)) for d in d_ok), default=0.0), "v_cond_coding_weighted": float(v_w / max(1, n_iv)), "n_intervals": n_iv, "n_dead_intervals": n_dead, "dead_exon_fraction": float(n_dead / max(1, n_iv))}


def run_arm_a(smoke: bool = False, max_workers: int = 4, n_draws: int = 80) -> dict[str, Any]:
    t0, guard = time.time(), SplitGuard(); guard.check_path_allowed(CACHE_DIR); guard.check_path_allowed(RESULTS_DIR)
    y_chs, h_chs = (("chrI",) if smoke else YEAST_DEV_CHROMS), (("chr22",) if smoke else HUMAN_DEV_CHROMS)
    for c in y_chs: guard.assert_dev_chrom("sacCer3", c)
    for c in h_chs: guard.assert_dev_chrom("hg38", c)
    mw, y_buf, h_buf = min(4, max(1, int(max_workers))), (20_000 if smoke else 100_000), (50_000 if smoke else 100_000)
    kern_y, kern_h = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP), AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP)

    yeast_out: dict[str, Any] = {}
    for ens in ("C_AA", "C_S3", "C_broken_nuc"):
        te = time.time()
        with cf.ProcessPoolExecutor(max_workers=mw, mp_context=mp.get_context("fork")) as pool:
            parts = list(pool.map(_build_yeast_decomp_worker, [(ch, ens, n_draws, y_buf) for ch in y_chs]))
        tb_g = DecompTileBatch.concat([p["tb_genic"] for p in parts if p["tb_genic"] is not None])
        tb_s = DecompTileBatch.concat([p["tb_strict"] for p in parts if p["tb_strict"] is not None])
        diag = _aggregate_diag([p["decomp_diag"] for p in parts]); del parts; gc.collect()
        yeast_out[ens] = {"decomp_diagnostics": diag, "strict_within_cds": evaluate_arm_a_stratum(tb_s, kern_y, buffer_bp=y_buf, run_pseudo_null=False, max_workers=mw)} if ens == "C_broken_nuc" else {"decomp_diagnostics": diag, "genic_cds_tiles": evaluate_arm_a_stratum(tb_g, kern_y, buffer_bp=y_buf, run_pseudo_null=True, max_workers=mw), "strict_within_cds": evaluate_arm_a_stratum(tb_s, kern_y, buffer_bp=y_buf, run_pseudo_null=True, max_workers=mw)}
        del tb_g, tb_s; gc.collect(); print(f"[arm-a yeast {ens}] done in {round(time.time() - te, 1)}s", flush=True)

    human_out: dict[str, Any] = {}
    for ens in ("C_AA", "C_S3", "C_broken_nuc"):
        te = time.time()
        with cf.ProcessPoolExecutor(max_workers=mw, mp_context=mp.get_context("fork")) as pool:
            parts = list(pool.map(_build_human_chrom_decomp_worker, [(ch, ens, n_draws, smoke) for ch in h_chs]))
        tb_all = DecompTileBatch.concat([p["tb_all"] for p in parts if p["tb_all"] is not None])
        tb_str = DecompTileBatch.concat([p["tb_strict"] for p in parts if p["tb_strict"] is not None])
        mparts = [p["tb_mito_strict"] for p in parts if p["tb_mito_strict"] is not None]
        tb_mito = DecompTileBatch.concat(mparts) if mparts else None
        is_mane, ex_tier, is_expr = np.concatenate([p["tile_meta"]["is_mane"] for p in parts if p["tile_meta"] is not None]), np.concatenate([p["tile_meta"]["expr_tier"] for p in parts if p["tile_meta"] is not None]), np.concatenate([p["tile_meta"]["is_expressed"] for p in parts if p["tile_meta"] is not None])
        diag = _aggregate_diag([p["decomp_diag"] for p in parts]); del parts, mparts; gc.collect()
        if ens == "C_broken_nuc":
            human_out[ens] = {"decomp_diagnostics": diag, "strict_within_cds": evaluate_arm_a_stratum(tb_str, kern_h, buffer_bp=h_buf, run_pseudo_null=False, max_workers=mw)}
        else:
            e_res: dict[str, Any] = {"decomp_diagnostics": diag, "interphase_coding_exon_tiles": evaluate_arm_a_stratum(tb_all, kern_h, buffer_bp=h_buf, run_pseudo_null=True, max_workers=mw), "interphase_strict_within_cds": evaluate_arm_a_stratum(tb_str, kern_h, buffer_bp=h_buf, run_pseudo_null=True, max_workers=mw)}
            if int(np.sum((is_mane == 1) & (is_expr == 1))) >= 40: e_res["interphase_mane_expressed"] = evaluate_arm_a_stratum(tb_all.subset((is_mane == 1) & (is_expr == 1)), kern_h, buffer_bp=h_buf, run_pseudo_null=True, max_workers=mw)
            for ti, tn in enumerate(TIER_NAMES):
                if int(np.sum(ex_tier == ti)) >= 40: e_res[f"interphase_{tn.lower()}"] = evaluate_arm_a_stratum(tb_all.subset(ex_tier == ti), kern_h, buffer_bp=h_buf, run_pseudo_null=(tn in ("Silent", "High_TPM")), max_workers=mw)
            if tb_mito is not None and tb_mito.n_tiles >= 40: e_res["mitotic_strict_within_cds"] = evaluate_arm_a_stratum(tb_mito, kern_h, buffer_bp=h_buf, run_pseudo_null=True, max_workers=mw)
            human_out[ens] = e_res
        del tb_all, tb_str, tb_mito; gc.collect(); print(f"[arm-a human {ens}] done in {round(time.time() - te, 1)}s", flush=True)

    return {"benchmark": "Wave2_Arm_A_Synonymous_vs_Protein_Rotational_Decomposition", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "split_lock": guard.lock_payload, "n_draws": int(n_draws), "yeast_saccer3_gse97290": yeast_out, "human_hg38_gse296340": human_out, "elapsed_s": round(time.time() - t0, 2)}


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Wave-2 Arm W2-A Synonymous vs Protein Decomposition.")
    ap.add_argument("--smoke", action="store_true"); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--n-draws", type=int, default=80); ap.add_argument("--out-suffix", type=str, default="")
    args = ap.parse_args(); res = run_arm_a(smoke=args.smoke, max_workers=args.workers, n_draws=args.n_draws)
    suf = args.out_suffix or ("_smoke" if args.smoke else ""); RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_p = check_path_allowed(RESULTS_DIR / f"wave2_arm_a_synonymous_decomposition{suf}.json")
    out_p.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8"); print(f"[arm-a] WROTE {out_p} in {res['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
