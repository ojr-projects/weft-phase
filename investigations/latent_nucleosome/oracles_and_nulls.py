"""Real-genome block-shift nulls, 91-period specificity scan, 6 broken oracles & adversarial probe.

Implements ``01_METHOD.md`` (§3, §4.B, §6), ``reviews/REVIEW_01_METHOD_AND_TOOL_ARCH.md``
(§2.3, §4.3 T6(a)-(f)), and ``AGENTS.md`` (§2 Rules 5 & 12).
Zero ``assert`` statements so ``python3 -O`` enforces every runtime invariant.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import math
import time
from typing import Any

import numpy as np
from scipy.signal import oaconvolve
from scipy.signal.windows import dpss
from scipy.special import i0e, i1e

from investigations.latent_nucleosome.assay_kernel import (
    AssayKernel, OMEGA_10P3, _encode_base_array, build_core_edge_cut_mask,
    check_dyad_symmetry, evaluate_assay_feasibility_gate,
)
from investigations.latent_nucleosome.conditional_fit import (
    TileBatch, TileRecord, build_buffered_block_folds, build_tiles_from_chrom_field,
    ensure_tile_batch, fit_conditional_model, forward_tile_log_probs, log_i0, run_buffered_block_cv,
)
from investigations.latent_nucleosome.coordinates import CANONICAL_PHI0, canonical_register
from investigations.latent_nucleosome.field_projector import project_sequence_field

DEFAULT_91_PERIODS_BP: np.ndarray = np.linspace(7.5, 14.5, 91, dtype=np.float64)
_WW_SS_17: np.ndarray = np.zeros(17, dtype=np.float64)
_WW_SS_17[[0, 3, 12, 15]], _WW_SS_17[[5, 6, 9, 10]] = 1.0, -1.0
_COMP_BASE: np.ndarray = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
_CODE_ASCII: np.ndarray = np.frombuffer(b"ACGTN", dtype=np.uint8)


def _distant_gc_derangement(
    chroms: np.ndarray, starts_bp: np.ndarray, gc_vals: np.ndarray,
    min_sep_bp: int, n_gc_bins: int, rng: np.random.Generator,
) -> np.ndarray:
    n, perm = chroms.size, np.full(chroms.size, -1, dtype=np.int64)
    for bin_idx in np.array_split(np.argsort(gc_vals, kind="mergesort"), max(1, min(int(n_gc_bins), n // 4))):
        m = bin_idx.size
        if m < 2:
            raise ValueError("Insufficient tiles in GC bin to construct distant derangement")
        sub_ord = bin_idx[np.lexsort((starts_bp[bin_idx], chroms[bin_idx].astype(str)))]
        donors = np.roll(sub_ord, max(1, m // 2) + int(rng.integers(0, max(1, m // 6 + 1))))
        for i_loc in range(m):
            ti, di = int(sub_ord[i_loc]), int(donors[i_loc])
            if chroms[ti] == chroms[di] and abs(int(starts_bp[ti]) - int(starts_bp[di])) < min_sep_bp:
                swapped = False
                for j_loc in range(m):
                    dj, tj = int(donors[j_loc]), int(sub_ord[j_loc])
                    ok_i = (chroms[ti] != chroms[dj]) or (abs(int(starts_bp[ti]) - int(starts_bp[dj])) >= min_sep_bp)
                    ok_j = (chroms[tj] != chroms[di]) or (abs(int(starts_bp[tj]) - int(starts_bp[di])) >= min_sep_bp)
                    if ok_i and ok_j:
                        donors[i_loc], donors[j_loc], swapped = dj, di, True
                        break
                if not swapped:
                    raise ValueError(f"Unable to find >= {min_sep_bp} bp separated matched-GC tile swap")
        perm[sub_ord] = donors
    return perm


def evaluate_block_shift_null(
    tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel,
    model_kind: str = "R_pure", baseline_kind: str = "B",
    *, min_separation_bp: int = 100_000, n_gc_bins: int = 5, n_realizations: int = 5,
    n_folds: int = 5, buffer_bp: int = 100_000, seed: int = 20270101,
) -> dict[str, Any]:
    """Matched-GC ``>= 100 kb`` tile-swap real-genome null preserving spectrum & clumping."""
    batch, n_rep = ensure_tile_batch(tiles), int(n_realizations)
    if n_rep < 1:
        raise ValueError("n_realizations must be >= 1")
    rng, h_bp = np.random.default_rng(seed), batch.halo_bp
    gc_tile = np.mean(batch.X_B_ext[:, h_bp : h_bp + batch.tile_bp, 0], axis=1)
    reach = (batch.exposure_ext @ kernel.matrix_for_tile(batch.tile_bp, h_bp)[0].T) > 0.0
    dyad_deltas, dyad_zs, blk_deltas = [], [], []
    for _ in range(n_rep):
        donors = _distant_gc_derangement(batch.chroms, batch.starts_bp, gc_tile, int(min_separation_bp), n_gc_bins, rng)
        cy_swap = np.where(reach, batch.counts_y[donors], 0.0)
        keep = np.sum(cy_swap, axis=1) > 0.0
        nb = TileBatch(chroms=batch.chroms[keep], starts_bp=batch.starts_bp[keep], ends_bp=batch.ends_bp[keep], tile_bp=batch.tile_bp, halo_bp=batch.halo_bp, counts_y=cy_swap[keep], X_B_ext=batch.X_B_ext[keep], re_z_ext=batch.re_z_ext[keep], im_z_ext=batch.im_z_ext[keep], exposure_ext=batch.exposure_ext[keep], block_ids=batch.block_ids[keep], strata=batch.strata[keep], X_flex_ext=None if batch.X_flex_ext is None else batch.X_flex_ext[keep])
        cv = run_buffered_block_cv(nb, kernel, model_kind=model_kind, baseline_kind=baseline_kind, n_folds=n_folds, buffer_bp=buffer_bp, fit_full_model=False)
        dyad_deltas.append(cv.per_dyad_delta_ll_nats)
        dyad_zs.append(cv.per_dyad_z)
        blk_deltas.append(cv.equal_block_delta_ll_nats)
    fp_cnt, mean_d = sum(1 for z in dyad_zs if z > 1.644854), float(np.mean(dyad_deltas))
    return {"model_kind": model_kind, "baseline_kind": baseline_kind, "n_realizations": n_rep, "min_separation_bp": int(min_separation_bp), "n_gc_bins": int(n_gc_bins), "realization_per_dyad_delta_ll": dyad_deltas, "realization_per_dyad_z": dyad_zs, "realization_equal_block_delta_ll": blk_deltas, "mean_null_delta_ll_nats": mean_d, "max_null_delta_ll_nats": float(np.max(dyad_deltas)), "mean_null_z": float(np.mean(dyad_zs)), "false_positive_count_alpha_0p05": fp_cnt, "null_calibrated_pass": bool(mean_d <= 6e-4 and fp_cnt <= max(1, int(math.ceil(0.20 * n_rep))))}


def _project_91freq_tile_quadratures(seqs_by_chrom: Mapping[str, np.ndarray], batch: TileBatch, periods_bp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u = np.arange(-73, 73, dtype=np.float64) + 0.5
    w = np.asarray(dpss(146, 1.0, Kmax=1)[0], dtype=np.float64)
    w = 0.5 * (np.abs(w) + np.abs(w[::-1]))
    w /= float(np.sum(w))
    n_p = periods_bp.size
    f_cos, f_sin = np.empty((n_p, 146), dtype=np.float64), np.empty((n_p, 146), dtype=np.float64)
    for k, per in enumerate(periods_bp):
        om = 2.0 * math.pi / float(per)
        cu, su = np.cos(om * u), np.sin(om * u)
        mc, mcc, mss = float(np.sum(w * cu)), float(np.sum(w * cu * cu)), float(np.sum(w * su * su))
        f_cos[k], f_sin[k] = -(w * (cu - mc)) / max(mcc - mc * mc, 1e-15), (w * su) / max(mss, 1e-15)
    reg_all, abs_all = np.zeros((n_p, batch.n_tiles, batch.l_ext), dtype=np.float64), np.zeros((n_p, batch.n_tiles, batch.l_ext), dtype=np.float64)
    ext_offs = np.arange(-batch.halo_bp, batch.tile_bp + batch.halo_bp, dtype=np.int64)
    for ch in np.unique(batch.chroms):
        enc = seqs_by_chrom[str(ch)]
        sig = _WW_SS_17[np.where((enc[:-1] < 4) & (enc[1:] < 4), enc[:-1].astype(np.int64) * 4 + enc[1:].astype(np.int64), 16)]
        ch_rows = np.flatnonzero(batch.chroms == ch)
        centers = batch.starts_bp[ch_rows][:, None] + ext_offs[None, :]
        c_min, c_max = max(73, int(np.min(centers))), min(enc.size - 74, int(np.max(centers)))
        sub_sig = sig[c_min - 73 : c_max + 73]
        rel_idx = np.clip(centers - c_min, 0, max(0, sub_sig.size - 146))
        for k in range(n_p):
            rc_v, is_v = oaconvolve(sub_sig, f_cos[k, ::-1], mode="valid")[rel_idx], oaconvolve(sub_sig, f_sin[k, ::-1], mode="valid")[rel_idx]
            reg_all[k, ch_rows], abs_all[k, ch_rows] = rc_v, np.hypot(rc_v, is_v)
    return reg_all, abs_all


def scan_period_specificity_91freq(
    seq_or_chrom_seqs: Mapping[str, str | bytes | np.ndarray] | str | bytes | np.ndarray,
    tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel,
    *, periods_bp: Sequence[float] | np.ndarray = DEFAULT_91_PERIODS_BP,
    n_folds: int = 5, buffer_bp: int = 100_000,
) -> dict[str, Any]:
    """Evaluate out-of-block ``Model R_pure(P) - Model B`` across ``91`` periods (``7.5..14.5 bp``)."""
    batch, p_grid = ensure_tile_batch(tiles), np.asarray(periods_bp, dtype=np.float64)
    if p_grid.ndim != 1 or p_grid.size < 5:
        raise ValueError("periods_bp must be a 1D sequence of >= 5 candidate periods")
    seqs = {str(k): _encode_base_array(v) for k, v in seq_or_chrom_seqs.items()} if isinstance(seq_or_chrom_seqs, Mapping) else {str(batch.chroms[0]): _encode_base_array(seq_or_chrom_seqs)}
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    k_mat, k_bar = kernel.matrix_for_tile(batch.tile_bp, batch.halo_bp)
    b_w_hat, oof_ll_b, fold_wh_tr = np.zeros((batch.n_tiles, batch.l_ext), dtype=np.float64), np.zeros(batch.n_tiles, dtype=np.float64), []
    for tr_idx, te_idx in folds:
        fb = fit_conditional_model(batch.subset(tr_idx), kernel, "B", ridge_l2=1e-4)
        for sub_idx, is_te in ((tr_idx, False), (te_idx, True)):
            sub = batch.subset(sub_idx)
            s_b = np.einsum("blp,p->bl", (sub.X_B_ext - fb.feature_mean_B) / fb.feature_sd_B, fb.theta_B)
            with np.errstate(divide="ignore"):
                lw = np.where(sub.exposure_ext > 0.0, s_b + np.log(np.maximum(sub.exposure_ext, 1e-300)), -np.inf)
            wh = np.where(sub.exposure_ext > 0.0, np.exp(lw - np.max(lw, axis=1, keepdims=True)), 0.0)
            if not is_te:
                fold_wh_tr.append(wh)
            else:
                b_w_hat[sub_idx] = wh
                qt = wh @ k_mat.T
                zn = np.sum(qt, axis=1, keepdims=True)
                with np.errstate(divide="ignore"):
                    lp = np.where(qt > 0.0, np.log(np.maximum(qt, 1e-300)) - np.log(np.maximum(zn, 1e-300)), -np.inf)
                oof_ll_b[sub_idx] = np.sum(np.where(sub.counts_y > 0.0, sub.counts_y * lp, 0.0), axis=1)

    reg_all, abs_all = _project_91freq_tile_quadratures(seqs, batch, p_grid)
    uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True)
    n_blk = uniq_b.size
    blk_dyads = np.bincount(inv_b, weights=batch.tile_totals, minlength=n_blk)
    tot_dy, oof_deltas, block_zs = float(np.sum(blk_dyads)), [], []
    for k in range(p_grid.size):
        rk, ak, oof_ll_k = reg_all[k], abs_all[k], np.zeros(batch.n_tiles, dtype=np.float64)
        for f_i, (tr_idx, te_idx) in enumerate(folds):
            wh0, cy_tr, nt_tr, r_tr, a_tr, beta = fold_wh_tr[f_i], batch.counts_y[tr_idx], batch.tile_totals[tr_idx], rk[tr_idx], ak[tr_idx], 0.0
            for _ in range(2):
                wh = wh0 * np.exp(np.clip(beta * r_tr - log_i0(beta * a_tr), -40.0, 40.0))
                qt = wh @ k_mat.T
                zn = np.maximum(np.sum(qt, axis=1), 1e-300)
                qa, ry = qt / zn[:, None], np.where(cy_tr > 0.0, cy_tr / np.maximum(qt, 1e-300), 0.0)
                ds = r_tr - a_tr * (i1e(beta * a_tr) / i0e(beta * a_tr))
                grad = float(np.sum(wh * ((nt_tr / zn)[:, None] * k_bar[None, :] - (ry @ k_mat)) * ds))
                j_bar = np.where(qt > 0.0, ((wh * ds) @ k_mat.T) / np.maximum(qt, 1e-300), 0.0)
                diff = j_bar - np.sum(qa * j_bar, axis=1, keepdims=True)
                beta = float(np.clip(beta - grad / (float(np.sum(nt_tr[:, None] * qa * diff * diff)) + 1.0), -2.5, 2.5))
            qt_te = (b_w_hat[te_idx] * np.exp(np.clip(beta * rk[te_idx] - log_i0(beta * ak[te_idx]), -40.0, 40.0))) @ k_mat.T
            zn_te = np.maximum(np.sum(qt_te, axis=1, keepdims=True), 1e-300)
            with np.errstate(divide="ignore"):
                lp_te = np.where(qt_te > 0.0, np.log(np.maximum(qt_te, 1e-300)) - np.log(zn_te), -np.inf)
            cy_te = batch.counts_y[te_idx]
            oof_ll_k[te_idx] = np.sum(np.where(cy_te > 0.0, cy_te * lp_te, 0.0), axis=1)
        blk_d = np.bincount(inv_b, weights=(oof_ll_k - oof_ll_b), minlength=n_blk)
        d_mean = float(np.sum(blk_d) / tot_dy)
        resid = blk_d - d_mean * blk_dyads
        se = float(math.sqrt((n_blk / max(1.0, n_blk - 1.0)) * float(np.sum(resid * resid)) / (tot_dy * tot_dy)))
        oof_deltas.append(d_mean)
        block_zs.append(float(d_mean / se) if se > 1e-15 else 0.0)

    arr_d, arr_z = np.asarray(oof_deltas), np.asarray(block_zs)
    idx_10p3, peak_idx = int(np.argmin(np.abs(p_grid - 10.3))), int(np.argmax(arr_d))
    offband = (p_grid < 9.5) | (p_grid > 11.2)
    max_off_d, max_off_z = (float(np.max(arr_d[offband])) if np.any(offband) else 0.0), (float(np.max(arr_z[offband])) if np.any(offband) else 0.0)
    peak_p = float(p_grid[peak_idx])
    return {"periods_bp": [round(float(x), 6) for x in p_grid], "target_period_bp": float(p_grid[idx_10p3]), "peak_period_bp": peak_p, "peak_index": peak_idx, "peak_oof_delta_ll_nats": float(arr_d[peak_idx]), "target_10p3_delta_ll_nats": float(arr_d[idx_10p3]), "target_10p3_z": float(arr_z[idx_10p3]), "rank_10p3_of_91": int(1 + np.sum(arr_d > arr_d[idx_10p3] + 1e-15)), "max_offband_delta_ll_nats": max_off_d, "max_offband_z": max_off_z, "oof_delta_ll_by_period": [float(x) for x in arr_d], "block_z_by_period": [float(x) for x in arr_z], "helical_peak_pass": bool(9.9 <= peak_p <= 10.7 and float(arr_d[peak_idx]) > max_off_d and float(arr_z[idx_10p3]) > 2.0)}


def _synth_rotational_contig(rng: np.random.Generator, length_bp: int = 16_384, osc_prob: float = 0.28) -> str:
    p_at = np.clip(0.50 - osc_prob * np.cos(OMEGA_10P3 * np.arange(length_bp, dtype=np.float64)), 0.08, 0.92)
    is_at, sub = rng.random(length_bp) < p_at, rng.random(length_bp) < 0.5
    return _CODE_ASCII[np.where(is_at, np.where(sub, 0, 3), np.where(sub, 1, 2)).astype(np.uint8)].tobytes().decode("ascii")


def _sample_blurred_dyads(
    rng: np.random.Generator, latent_scores: np.ndarray, valid_mask: np.ndarray,
    kernel: AssayKernel, tile_bp: int = 512, reads_per_tile: np.ndarray | float = 40.0,
    chrom_name: str = "chrI", block_bp: int = 2_048, field: Any = None,
) -> tuple[TileBatch, np.ndarray, np.ndarray]:
    h_bp = kernel.halo_bp
    starts = np.arange(max(h_bp, 80), latent_scores.size - 80 - h_bp - tile_bp + 1, tile_bp, dtype=np.int64)
    k_mat, ext_offs = kernel.matrix_for_tile(tile_bp, h_bp)[0], np.arange(-h_bp, tile_bp + h_bp, dtype=np.int64)
    rpt = np.full(starts.size, float(reads_per_tile)) if np.ndim(reads_per_tile) == 0 else np.asarray(reads_per_tile, dtype=np.float64)[: starts.size]
    pos_list, cnt_list = [], []
    for i, a in enumerate(starts):
        vm = valid_mask[a + ext_offs]
        if np.sum(vm) < 40:
            continue
        s_i = latent_scores[a + ext_offs]
        q_i = np.where(vm, np.exp(s_i - float(np.max(s_i[vm]))), 0.0) @ k_mat.T
        if (qs := float(np.sum(q_i))) <= 0.0:
            continue
        draws = rng.multinomial(max(1, int(round(rpt[i]))), q_i / qs)
        nz = np.flatnonzero(draws > 0)
        pos_list.append(a + nz)
        cnt_list.append(draws[nz].astype(np.float64))
    all_p, all_c = np.concatenate(pos_list), np.concatenate(cnt_list)
    tb = build_tiles_from_chrom_field(chrom_name, field, all_p, all_c, tile_bp=tile_bp, halo_bp=h_bp, block_bp=block_bp, kernel=kernel)
    if tb is None:
        raise RuntimeError("Synthetic rotational contig yielded empty TileBatch")
    return tb, all_p, all_c


def run_all_six_broken_oracles(seed: int = 20270101) -> dict[str, Any]:
    """Execute all 6 mandatory failing broken oracles ``T6(a)-(f)`` with valid controls."""
    rng = np.random.default_rng(seed)
    # (a) 1-based +1 bp dyad shift caught by check_dyad_symmetry & collapses fixed-gauge score
    seq_a = _synth_rotational_contig(rng, length_bp=28_000, osc_prob=0.25)
    fld_a, kern_a = project_sequence_field(seq_a), AssayKernel.gaussian(sigma_bp=0.75, tile_bp=512)
    s_true_a = 1.6 * canonical_register(fld_a.re_z, fld_a.im_z) - log_i0(1.6 * np.hypot(fld_a.re_z, fld_a.im_z))
    tb_clean, pos_a, cnt_a = _sample_blurred_dyads(rng, s_true_a, fld_a.valid_center, kern_a, reads_per_tile=60.0, block_bp=2_500, field=fld_a)
    tb_sh1 = build_tiles_from_chrom_field("chrI", fld_a, pos_a + 1, cnt_a, tile_bp=512, halo_bp=kern_a.halo_bp, block_bp=2_500, kernel=kern_a)
    tb_sh2 = build_tiles_from_chrom_field("chrI", fld_a, pos_a + 2, cnt_a, tile_bp=512, halo_bp=kern_a.halo_bp, block_bp=2_500, kernel=kern_a)
    if tb_sh1 is None or tb_sh2 is None:
        raise RuntimeError("Failed constructing shifted oracle A tiles")
    sym_clean, sym_p1 = check_dyad_symmetry(seq_a, (pos_a, cnt_a)), check_dyad_symmetry(seq_a, (pos_a + 1, cnt_a))
    cv_clean = run_buffered_block_cv(tb_clean, kern_a, "R_pure", "B", n_folds=4, buffer_bp=2_500)
    ll_r_sh1 = forward_tile_log_probs(cv_clean.full_fit, tb_sh1, "R_pure", kern_a).mean_ll_nats_per_dyad - forward_tile_log_probs(np.zeros(tb_sh1.p_B), tb_sh1, "B", kern_a).mean_ll_nats_per_dyad
    ll_r_sh2 = forward_tile_log_probs(cv_clean.full_fit, tb_sh2, "R_pure", kern_a).mean_ll_nats_per_dyad - forward_tile_log_probs(np.zeros(tb_sh2.p_B), tb_sh2, "B", kern_a).mean_ll_nats_per_dyad
    ora_a = {"clean_best_shift_bp": sym_clean["best_shift_bp"], "clean_symmetry_pass": sym_clean["symmetry_pass"], "broken_plus1_best_shift_bp": sym_p1["best_shift_bp"], "broken_plus1_symmetry_pass": sym_p1["symmetry_pass"], "clean_oof_delta_ll": cv_clean.per_dyad_delta_ll_nats, "broken_plus1_fixed_gauge_delta_ll": ll_r_sh1, "broken_plus2_fixed_gauge_delta_ll": ll_r_sh2, "oracle_caught": bool(sym_clean["symmetry_pass"] and sym_p1["best_shift_bp"] == -1 and (not sym_p1["symmetry_pass"]) and ll_r_sh1 < 0.72 * cv_clean.per_dyad_delta_ll_nats and ll_r_sh2 < 0.0)}

    # (b) Overlapping right/left footprints in disjoint-tract transport on white-noise DNA
    white_enc = rng.integers(0, 4, size=(400, 180), dtype=np.uint8)
    w47 = np.asarray(dpss(47, 1.0, Kmax=1)[0], dtype=np.float64)
    w47 = 0.5 * (np.abs(w47) + np.abs(w47[::-1]))
    ker_47 = (w47 / float(np.sum(w47))) * np.exp(-1j * OMEGA_10P3 * (np.arange(47, dtype=np.float64) - 23.0))
    step_w = _WW_SS_17[white_enc[:, :-1].astype(np.int64) * 4 + white_enc[:, 1:].astype(np.int64)]
    z_left, z_ov, z_dj = step_w[:, 10:57] @ ker_47, (step_w[:, 34:81] @ ker_47) * np.exp(-1j * OMEGA_10P3 * 24.0), (step_w[:, 70:117] @ ker_47) * np.exp(-1j * OMEGA_10P3 * 60.0)
    c_ov = float(np.real(np.vdot(z_left, z_ov)) / math.sqrt(float(np.vdot(z_left, z_left).real * np.vdot(z_ov, z_ov).real)))
    c_dj = float(np.real(np.vdot(z_left, z_dj)) / math.sqrt(float(np.vdot(z_left, z_left).real * np.vdot(z_dj, z_dj).real)))
    ora_b = {"broken_overlap_corr": c_ov, "valid_disjoint_12bp_corr": c_dj, "oracle_caught": bool(c_ov > 0.25 and abs(c_dj) < 0.12)}

    # (c) Unmasked cleavage spike at y +- 67..73 bp on rotational-null DNA caught by cut-edge challenge
    white_c = _CODE_ASCII[rng.integers(0, 4, size=48_000, dtype=np.uint8)].tobytes().decode("ascii")
    enc_c = _encode_base_array(white_c)
    ww_step_c = _WW_SS_17[enc_c[:-1].astype(np.int64) * 4 + enc_c[1:].astype(np.int64)]
    d_cand, cut_score = np.arange(80, 47_920, dtype=np.int64), np.zeros(48_000, dtype=np.float64)
    cut_score[d_cand] = 1.65 * (ww_step_c[d_cand - 67] + ww_step_c[d_cand + 66])
    fld_c_raw, kern_c = project_sequence_field(white_c), AssayKernel.gaussian(0.5)
    tb_c_raw, pos_c, cnt_c = _sample_blurred_dyads(rng, cut_score, fld_c_raw.valid_center, kern_c, reads_per_tile=80.0, block_bp=3_000, field=fld_c_raw)
    cv_c_raw = run_buffered_block_cv(tb_c_raw, kern_c, "R_pure", "B", n_folds=4, buffer_bp=3_000, fit_full_model=False)
    cmask_c = build_core_edge_cut_mask(len(white_c), pos_c, 73, 7, weights=cnt_c)
    u_int = np.arange(-73, 73, dtype=np.float64) + 0.5
    w_int = np.where(np.abs(u_int) < 65.5, np.abs(np.asarray(dpss(146, 1.0, Kmax=1)[0], dtype=np.float64)), 0.0)
    w_int = 0.5 * (w_int + w_int[::-1]); w_int /= float(np.sum(w_int))
    cu_i, su_i = np.cos(OMEGA_10P3 * u_int), np.sin(OMEGA_10P3 * u_int)
    mc_i, mcc_i, mss_i = float(np.sum(w_int * cu_i)), float(np.sum(w_int * cu_i * cu_i)), float(np.sum(w_int * su_i * su_i))
    re_int = np.zeros(len(white_c), dtype=np.float64); im_int = np.zeros(len(white_c), dtype=np.float64)
    re_int[73 : len(white_c) - 73] = oaconvolve(ww_step_c, ((w_int * (cu_i - mc_i)) / (mcc_i - mc_i * mc_i))[::-1], mode="valid")
    im_int[73 : len(white_c) - 73] = -oaconvolve(ww_step_c, ((w_int * su_i) / mss_i)[::-1], mode="valid")
    ext_c = tb_c_raw.starts_bp[:, None] + np.arange(-tb_c_raw.halo_bp, tb_c_raw.tile_bp + tb_c_raw.halo_bp, dtype=np.int64)[None, :]
    tb_c_m = TileBatch(chroms=tb_c_raw.chroms, starts_bp=tb_c_raw.starts_bp, ends_bp=tb_c_raw.ends_bp, tile_bp=tb_c_raw.tile_bp, halo_bp=tb_c_raw.halo_bp, counts_y=tb_c_raw.counts_y, X_B_ext=tb_c_raw.X_B_ext, re_z_ext=re_int[ext_c], im_z_ext=im_int[ext_c], exposure_ext=tb_c_raw.exposure_ext, block_ids=tb_c_raw.block_ids)
    cv_c_m = run_buffered_block_cv(tb_c_m, kern_c, "R_pure", "B", n_folds=4, buffer_bp=3_000, fit_full_model=False)
    ora_c = {"broken_unmasked_cut_delta_ll": cv_c_raw.per_dyad_delta_ll_nats, "broken_unmasked_z": cv_c_raw.per_dyad_z, "valid_cut_masked_delta_ll": cv_c_m.per_dyad_delta_ll_nats, "cut_mask_fraction": round(float(np.mean(cmask_c)), 4), "oracle_caught": bool(cv_c_raw.per_dyad_delta_ll_nats > 0.002 and cv_c_raw.per_dyad_z > 2.5 and cv_c_m.per_dyad_delta_ll_nats < 0.20 * cv_c_raw.per_dyad_delta_ll_nats and np.any(cmask_c))}

    # (d) Deliberately broken RC-asymmetric gauge (phi0 = pi/2, Im z_d) flips sign under RC & fails centered dyads
    rc_seq_a = _CODE_ASCII[_COMP_BASE[_encode_base_array(seq_a)[::-1]]].tobytes().decode("ascii")
    fld_a_rc, vmid = project_sequence_field(rc_seq_a), slice(200, len(seq_a) - 200)
    canon_rc_err = float(np.max(np.abs(canonical_register(fld_a.re_z[vmid], fld_a.im_z[vmid], phi0=CANONICAL_PHI0) - canonical_register(fld_a_rc.re_z[::-1][vmid], fld_a_rc.im_z[::-1][vmid], phi0=CANONICAL_PHI0))))
    broken_rc_err, gauge_guard_raised = float(np.max(np.abs(fld_a.im_z[vmid] - fld_a_rc.im_z[::-1][vmid]))), False
    try:
        canonical_register(fld_a.re_z[:10], fld_a.im_z[:10], phi0=0.5 * math.pi)
    except ValueError:
        gauge_guard_raised = True
    f_fit = cv_clean.full_fit
    ll_pi2 = forward_tile_log_probs(np.concatenate([f_fit.theta_B, [abs(f_fit.beta_R)]]), tb_clean, "R_pure", kern_a, feature_mean_B=f_fit.feature_mean_B, feature_sd_B=f_fit.feature_sd_B, fixed_phase_unit=(0.0, 1.0)).mean_ll_nats_per_dyad - forward_tile_log_probs(f_fit.theta_B, tb_clean, "B", kern_a, feature_mean_B=f_fit.feature_mean_B, feature_sd_B=f_fit.feature_sd_B).mean_ll_nats_per_dyad
    ora_d = {"valid_canonical_rc_max_err": canon_rc_err, "broken_pi2_rc_max_err": broken_rc_err, "canonical_register_rejected_pi2": gauge_guard_raised, "broken_pi2_dyad_delta_ll": ll_pi2, "oracle_caught": bool(canon_rc_err < 1e-13 and broken_rc_err > 0.05 and gauge_guard_raised and ll_pi2 < 0.0)}

    # (e) Unbuffered random-tile split on spatially duplicated tiles vs 100-kb buffered block CV
    n_u, l_e = 16, 528
    xb_e, xf_e, cy_e = rng.normal(0.0, 1.0, size=(n_u, l_e, 12)), rng.normal(0.0, 1.0, size=(n_u, l_e, 48)), np.zeros((n_u, 512), dtype=np.float64)
    for ti in range(n_u):
        hot = int(rng.integers(24, 488))
        cy_e[ti] = rng.multinomial(90, np.where(np.arange(512) == hot, 0.45, 0.55 / 511.0))
    rep_i, starts_e = np.repeat(np.arange(n_u), 4), np.array([b_i * 250_000 + k_i * 1_024 for b_i in range(n_u) for k_i in range(4)], dtype=np.int64)
    tb_dup = TileBatch(chroms=np.full(rep_i.size, "chr1", dtype=object), starts_bp=starts_e, ends_bp=starts_e + 512, tile_bp=512, halo_bp=8, counts_y=cy_e[rep_i], X_B_ext=xb_e[rep_i], re_z_ext=rng.normal(0.0, 0.1, size=(rep_i.size, l_e)), im_z_ext=rng.normal(0.0, 0.1, size=(rep_i.size, l_e)), exposure_ext=np.ones((rep_i.size, l_e), dtype=np.float64), block_ids=[f"chr1:{int(s) // 100_000}" for s in starts_e], X_flex_ext=xf_e[rep_i])
    kern_e = AssayKernel.gaussian(0.75, tile_bp=512, halo_bp=8)
    cv_unbuf = run_buffered_block_cv(tb_dup, kern_e, "flex_ridge", "B", n_folds=4, buffer_bp=0, ridge_l2=0.1, allow_unbuffered_random=True, seed=seed, fit_full_model=False)
    cv_buf = run_buffered_block_cv(tb_dup, kern_e, "flex_ridge", "B", n_folds=4, buffer_bp=100_000, ridge_l2=0.1, fit_full_model=False)
    ora_e = {"broken_unbuffered_random_oof_delta_ll": cv_unbuf.per_dyad_delta_ll_nats, "valid_100kb_buffered_oof_delta_ll": cv_buf.per_dyad_delta_ll_nats, "oracle_caught": bool(cv_unbuf.per_dyad_delta_ll_nats > 0.02 and cv_buf.per_dyad_delta_ll_nats <= 0.002)}

    # (f) Jacobi-Anger coarse-leakage trap: phase-scrambled variable |z_d| at sigma = 4.0 bp MNase blur
    kern_f = AssayKernel.gaussian(sigma_bp=4.0, tile_bp=512)
    h_f, n_tf = kern_f.halo_bp, 48
    l_f, d_grid = 512 + 2 * h_f, np.arange(512 + 2 * kern_f.halo_bp, dtype=np.float64)
    rz_f, iz_f, cy_f, k_mat_f = np.empty((n_tf, l_f)), np.empty((n_tf, l_f)), np.empty((n_tf, 512)), kern_f.matrix_for_tile(512, h_f)[0]
    for ti in range(n_tf):
        amp_env, phi = 0.05 + 0.55 * np.exp(-0.5 * ((d_grid - rng.uniform(120.0, 420.0)) / 55.0) ** 2), rng.uniform(0.0, 2.0 * math.pi)
        rz_f[ti], iz_f[ti] = amp_env * np.cos(OMEGA_10P3 * d_grid + phi), amp_env * np.sin(OMEGA_10P3 * d_grid + phi)
        q_true = np.exp(4.5 * (amp_env ** 2)) @ k_mat_f.T
        cy_f[ti] = rng.multinomial(120, q_true / float(np.sum(q_true)))
    starts_f = np.arange(n_tf, dtype=np.int64) * 250_000
    tb_f = TileBatch(chroms=np.full(n_tf, "chr1", dtype=object), starts_bp=starts_f, ends_bp=starts_f + 512, tile_bp=512, halo_bp=h_f, counts_y=cy_f, X_B_ext=rng.normal(0.0, 0.2, size=(n_tf, l_f, 12)), re_z_ext=rz_f, im_z_ext=iz_f, exposure_ext=np.ones((n_tf, l_f)), block_ids=[f"chr1:{int(s) // 100_000}" for s in starts_f])
    cv_raw = run_buffered_block_cv(tb_f, kern_f, "R_raw", "B", n_folds=4, buffer_bp=100_000, fit_full_model=False)
    cv_pure = run_buffered_block_cv(tb_f, kern_f, "R_pure", "B_env", n_folds=4, buffer_bp=100_000, fit_full_model=False)
    ora_f = {"broken_R_raw_over_B_delta_ll": cv_raw.per_dyad_delta_ll_nats, "broken_R_raw_z": cv_raw.per_dyad_z, "valid_R_pure_over_B_env_delta_ll": cv_pure.per_dyad_delta_ll_nats, "valid_R_pure_z": cv_pure.per_dyad_z, "oracle_caught": bool(cv_raw.per_dyad_delta_ll_nats > 0.002 and cv_raw.per_dyad_z > 2.5 and cv_pure.per_dyad_delta_ll_nats <= 5e-4)}

    oracles = {"T6a_off_by_one_dyad_shift": ora_a, "T6b_overlapping_tract_transport": ora_b, "T6c_unmasked_cleavage_cut_spike": ora_c, "T6d_broken_rc_asymmetric_gauge": ora_d, "T6e_unbuffered_spatial_split": ora_e, "T6f_jacobi_anger_coarse_leakage": ora_f}
    return {"seed": int(seed), "n_oracles_total": 6, "n_oracles_caught": sum(int(v["oracle_caught"]) for v in oracles.values()), "all_six_oracles_caught": all(bool(v["oracle_caught"]) for v in oracles.values()), "oracles": oracles}


def run_fast_adversarial_probe(n_replicates: int = 25, seed: int = 20270101) -> dict[str, Any]:
    """Fast (``< 45 s``, ``R = 25``) worst-case adversarial unit probe (``AGENTS.md`` Rule 12)."""
    t0, n_rep = time.time(), int(n_replicates)
    if n_rep < 5:
        raise ValueError("n_replicates must be >= 5")
    rng = np.random.default_rng(seed)
    kern_chem, kern_heavy = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=512), AssayKernel.gaussian(sigma_bp=4.0, tile_bp=512)
    h_c, h_h = kern_chem.halo_bp, kern_heavy.halo_bp
    l_c, l_h, k_mat_c, k_mat_h = 512 + 2 * h_c, 512 + 2 * h_h, kern_chem.matrix_for_tile(512, h_c)[0], kern_heavy.matrix_for_tile(512, h_h)[0]
    null_zs, sig_zs, heavy_pure_zs, heavy_raw_zs, shift_caught_count, max_rt_err, actual_hole_fracs = [], [], [], [], 0, 0.0, []
    n_tiles, starts = 24, np.arange(24, dtype=np.int64) * 250_000
    b_ids, depths = [f"chr1:{int(s) // 100_000}" for s in starts], np.where(np.arange(n_tiles) % 2 == 0, 8, 80)

    base_seq = _synth_rotational_contig(rng, length_bp=16_000, osc_prob=0.26)
    fld_sym = project_sequence_field(base_seq)
    s_sym, valid_idx = 1.5 * canonical_register(fld_sym.re_z, fld_sym.im_z), np.flatnonzero(fld_sym.valid_center)
    p_sym = np.exp(s_sym[valid_idx] - float(np.max(s_sym[valid_idx])))
    p_sym /= float(np.sum(p_sym))

    for r_i in range(n_rep):
        exp_c = np.ones((n_tiles, l_c), dtype=np.float64)
        for ti in range(n_tiles):
            for _ in range(5):
                hs = int(rng.integers(0, l_c - 56))
                exp_c[ti, hs : hs + 55] = 0.0
        actual_hole_fracs.append(float(1.0 - np.mean(exp_c)))
        xb, d_ax = np.cumsum(rng.normal(0.0, 0.08, size=(n_tiles, l_c, 12)), axis=1), np.arange(l_c, dtype=np.float64)[None, :]
        phis, amps = rng.uniform(0.0, 2.0 * math.pi, size=(n_tiles, 1)), rng.uniform(0.18, 0.42, size=(n_tiles, 1))
        rz, iz = amps * np.cos(OMEGA_10P3 * d_ax + phis), amps * np.sin(OMEGA_10P3 * d_ax + phis)
        s_b_true = 0.45 * xb[:, :, 0] - 0.35 * xb[:, :, 1]
        s_r_true = s_b_true + 1.35 * (-rz) - log_i0(1.35 * np.hypot(rz, iz))
        cy_null, cy_sig = np.zeros((n_tiles, 512)), np.zeros((n_tiles, 512))
        for ti in range(n_tiles):
            q0 = np.where(exp_c[ti] > 0.0, np.exp(s_b_true[ti] - float(np.max(s_b_true[ti]))), 0.0) @ k_mat_c.T
            cy_null[ti] = rng.multinomial(int(depths[ti]), q0 / float(np.sum(q0)))
            q1 = np.where(exp_c[ti] > 0.0, np.exp(s_r_true[ti] - float(np.max(s_r_true[ti]))), 0.0) @ k_mat_c.T
            cy_sig[ti] = rng.multinomial(int(depths[ti]), q1 / float(np.sum(q1)))
        tb_null = TileBatch(chroms=np.full(n_tiles, "chr1", dtype=object), starts_bp=starts, ends_bp=starts + 512, tile_bp=512, halo_bp=h_c, counts_y=cy_null, X_B_ext=xb, re_z_ext=rz, im_z_ext=iz, exposure_ext=exp_c, block_ids=b_ids)
        tb_sig = TileBatch(chroms=np.full(n_tiles, "chr1", dtype=object), starts_bp=starts, ends_bp=starts + 512, tile_bp=512, halo_bp=h_c, counts_y=cy_sig, X_B_ext=xb, re_z_ext=rz, im_z_ext=iz, exposure_ext=exp_c, block_ids=b_ids)
        cv_n = run_buffered_block_cv(tb_null, kern_chem, "R_pure", "B", n_folds=4, buffer_bp=100_000, fit_full_model=(r_i == 0))
        cv_s = run_buffered_block_cv(tb_sig, kern_chem, "R_pure", "B", n_folds=4, buffer_bp=100_000, fit_full_model=(r_i == 0))
        null_zs.append(cv_n.per_dyad_z)
        sig_zs.append(cv_s.per_dyad_z)
        max_rt_err = max(max_rt_err, cv_n.roundtrip_reload_max_err, cv_s.roundtrip_reload_max_err)

        d_h = np.arange(l_h, dtype=np.float64)[None, :]
        env_h, phi_h = 0.06 + 0.52 * np.exp(-0.5 * ((d_h - rng.uniform(110.0, 410.0, size=(n_tiles, 1))) / 55.0) ** 2), rng.uniform(0.0, 2.0 * math.pi, size=(n_tiles, 1))
        rz_h, iz_h, cy_h = env_h * np.cos(OMEGA_10P3 * d_h + phi_h), env_h * np.sin(OMEGA_10P3 * d_h + phi_h), np.zeros((n_tiles, 512))
        for ti in range(n_tiles):
            qh = np.exp(4.2 * (env_h[ti] ** 2)) @ k_mat_h.T
            cy_h[ti] = rng.multinomial(int(depths[ti]) + 30, qh / float(np.sum(qh)))
        tb_h = TileBatch(chroms=np.full(n_tiles, "chr1", dtype=object), starts_bp=starts, ends_bp=starts + 512, tile_bp=512, halo_bp=h_h, counts_y=cy_h, X_B_ext=rng.normal(0.0, 0.2, size=(n_tiles, l_h, 12)), re_z_ext=rz_h, im_z_ext=iz_h, exposure_ext=np.ones((n_tiles, l_h)), block_ids=b_ids)
        heavy_pure_zs.append(run_buffered_block_cv(tb_h, kern_heavy, "R_pure", "B_env", n_folds=3, buffer_bp=100_000, fit_full_model=False).per_dyad_z)
        heavy_raw_zs.append(run_buffered_block_cv(tb_h, kern_heavy, "R_raw", "B", n_folds=3, buffer_bp=100_000, fit_full_model=False).per_dyad_z)

        sym_sh = check_dyad_symmetry(base_seq, rng.choice(valid_idx, size=900, replace=True, p=p_sym) + 1)
        if sym_sh["best_shift_bp"] == -1 and not sym_sh["symmetry_pass"]:
            shift_caught_count += 1

    gate_heavy = evaluate_assay_feasibility_gate(sigma_bp=4.0, total_dyads=25_000, n_blocks=n_tiles)
    null_fp, sig_pow = sum(1 for z in null_zs if z > 1.644854), sum(1 for z in sig_zs if z > 1.959964) / float(n_rep)
    heavy_pure_fp, heavy_raw_leak, elapsed = sum(1 for z in heavy_pure_zs if z > 1.959964), sum(1 for z in heavy_raw_zs if z > 1.959964), time.time() - t0
    passed = bool(elapsed < 45.0 and max_rt_err < 1e-13 and null_fp <= max(3, int(math.ceil(0.16 * n_rep))) and sig_pow >= 0.84 and gate_heavy["verdict"] == "STOP_AT_CEILING" and heavy_pure_fp <= max(3, int(math.ceil(0.16 * n_rep))) and heavy_raw_leak >= int(0.50 * n_rep) and shift_caught_count == n_rep)
    return {"n_replicates": n_rep, "elapsed_seconds": round(elapsed, 3), "mean_hard_mask_fraction": round(float(np.mean(actual_hole_fracs)), 4), "depth_ratio_strata": 10.0, "max_roundtrip_reload_err": max_rt_err, "null_false_positives_1sided_0p05": null_fp, "null_mean_z": round(float(np.mean(null_zs)), 4), "signal_empirical_power_2sided_0p05": round(sig_pow, 4), "signal_mean_z": round(float(np.mean(sig_zs)), 4), "heavy_sigma4_feasibility_verdict": gate_heavy["verdict"], "heavy_sigma4_R_pure_over_B_env_fp": heavy_pure_fp, "heavy_sigma4_R_raw_over_B_leaks": heavy_raw_leak, "plus1_shift_caught_replicates": shift_caught_count, "probe_pass": passed}
