"""Wave-1 real-DEV benchmark runner: Step 1B Transport, Step 1C Physical Field & Oracles."""
from __future__ import annotations

import argparse, concurrent.futures as cf, gc, json, math, multiprocessing as mp, os, sys, time
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "4"
from collections.abc import Sequence
from pathlib import Path
from typing import Any
import numpy as np
from scipy.ndimage import gaussian_filter1d

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel, build_core_edge_cut_mask, check_dyad_symmetry, evaluate_assay_feasibility_gate
from investigations.latent_nucleosome.circular_queries import measure_disjoint_tract_transport, synonymous_residual_ww_ss
from investigations.latent_nucleosome.conditional_fit import BlockedCVResult, FittedConditionalModel, MODEL_KINDS, TileBatch, _pack_cv_result, _summarize_block_oof, build_buffered_block_folds, build_tiles_from_chrom_field, fit_conditional_model, forward_tile_log_probs
from investigations.latent_nucleosome.field_projector import project_sequence_field, project_sequence_field_chunked
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, YEAST_DEV_CHROMS, YEAST_DEV_SET, check_path_allowed
from investigations.latent_nucleosome.oracles_and_nulls import _distant_gc_derangement, run_all_six_broken_oracles, run_fast_adversarial_probe, scan_period_specificity_91freq

CACHE_DIR, RESULTS_DIR = Path("/home/oliver/data/weft_phase_ext/latent_nucleosome_cache"), REPO_ROOT / "results" / "latent_nucleosome"
HALO_BP, TILE_BP, SEG_BP, SEG_HALO_BP, _FORK_CTX = 28, 512, 8_388_608, 1_024, {}
_RC_ASCII, _WW_LUT = np.arange(256, dtype=np.uint8), np.zeros(256, dtype=np.float64)
for _a, _b in ((ord("A"), ord("T")), (ord("C"), ord("G")), (ord("G"), ord("C")), (ord("T"), ord("A"))): _RC_ASCII[_a] = _b
_WW_LUT[[ord("A"), ord("T")]], _WW_LUT[[ord("C"), ord("G")]] = 1.0, -1.0

def _revcomp_ascii(arr: np.ndarray) -> np.ndarray: return _RC_ASCII[arr[::-1]]
def _seq_gc_frac(arr: np.ndarray) -> float:
    gc, at = int(np.sum((arr == ord("C")) | (arr == ord("G")))), int(np.sum((arr == ord("A")) | (arr == ord("T"))))
    return float(gc) / float(max(1, gc + at))
def _syn_resid_worker(args: tuple[np.ndarray, int, int]) -> np.ndarray: return synonymous_residual_ww_ss(args[0], frame_offset=0, n_swaps=args[1], rng=args[2])

def _clone_tb(tb: TileBatch, *, counts_y: np.ndarray | None = None, starts_bp: np.ndarray | None = None, exposure_ext: np.ndarray | None = None, block_ids: Any = None, strata: Any = None, keep_flex: bool = True) -> TileBatch:
    st = tb.starts_bp if starts_bp is None else starts_bp
    return TileBatch(chroms=tb.chroms, starts_bp=st, ends_bp=st + tb.tile_bp, tile_bp=tb.tile_bp, halo_bp=tb.halo_bp, counts_y=(tb.counts_y if counts_y is None else counts_y), X_B_ext=tb.X_B_ext, re_z_ext=tb.re_z_ext, im_z_ext=tb.im_z_ext, exposure_ext=(tb.exposure_ext if exposure_ext is None else exposure_ext), block_ids=(tb.block_ids if block_ids is None else block_ids), strata=(tb.strata if strata is None else strata), X_flex_ext=(tb.X_flex_ext if keep_flex else None))

def _fork_fit_b_worker(slot: int) -> tuple[int, FittedConditionalModel, np.ndarray | None, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    batch, kern, folds = _FORK_CTX["batch"], _FORK_CTX["kernel"], _FORK_CTX["folds"]
    if slot < 0: return -1, fit_conditional_model(batch, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1), None, None, None, None
    tr_idx, te_idx = folds[slot]
    fb = fit_conditional_model(batch.subset(tr_idx), kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
    te_b = batch.subset(te_idx)
    su, sb = forward_tile_log_probs(np.zeros(batch.p_B, dtype=np.float64), te_b, "B", kern), forward_tile_log_probs(fb, te_b, "B", kern)
    return slot, fb, su.tile_ll_nats, su.probs_y, sb.tile_ll_nats, sb.probs_y

def _fork_fit_m_worker(args: tuple[int, str, FittedConditionalModel, float]) -> tuple[int, str, FittedConditionalModel, np.ndarray | None, np.ndarray | None]:
    slot, mk, fb, rl2 = args
    batch, kern, folds = _FORK_CTX["batch"], _FORK_CTX["kernel"], _FORK_CTX["folds"]
    eff_l2, nf, nl = (rl2 if mk == "flex_ridge" else 1e-4), 2, (2 if mk == "flex_ridge" else 1)
    if slot < 0:
        bf = _clone_tb(batch, keep_flex=False)
        if mk == "flex_ridge": bf.X_flex_ext = bf.get_flex_features()
        return -1, mk, fit_conditional_model(bf, kern, mk, warm_start_B=fb, ridge_l2=eff_l2, n_fisher_steps=nf, max_lbfgs_iter=nl), None, None
    tr_idx, te_idx = folds[slot]
    tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
    if mk == "flex_ridge": tr_b.X_flex_ext, te_b.X_flex_ext = tr_b.get_flex_features(), te_b.get_flex_features()
    fm = fit_conditional_model(tr_b, kern, mk, warm_start_B=fb, ridge_l2=eff_l2, n_fisher_steps=nf, max_lbfgs_iter=nl)
    sm = forward_tile_log_probs(fm, te_b, mk, kern)
    return slot, mk, fm, sm.tile_ll_nats, sm.probs_y

def _par_ladder_cv(batch: TileBatch, kernel: AssayKernel, model_kinds: Sequence[str], *, n_folds: int = 5, buffer_bp: int = 100_000, max_workers: int = 3, fit_full: bool = True, ridge_l2: float = 10.0) -> dict[str, BlockedCVResult]:
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    kf, mw_base = len(folds), min(max_workers, 2 if batch.n_tiles > 14_000 else 3)
    slots_b = ([-1] if fit_full else []) + list(range(kf))
    _FORK_CTX["batch"], _FORK_CTX["kernel"], _FORK_CTX["folds"] = batch, kernel, folds
    oof_u, pr_u, oof_b, pr_b = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs)), np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs))
    b_map: dict[int, FittedConditionalModel] = {}
    non_b = [mk for mk in model_kinds if mk not in ("B", "uniform")]
    m_res: dict[str, dict[int, tuple[FittedConditionalModel, np.ndarray | None, np.ndarray | None]]] = {mk: {} for mk in non_b}
    with cf.ProcessPoolExecutor(max_workers=mw_base, mp_context=mp.get_context("fork")) as pool:
        for sl, fb, lu, pu, lb, pb in pool.map(_fork_fit_b_worker, slots_b):
            b_map[sl] = fb
            if sl >= 0 and lu is not None and pu is not None and lb is not None and pb is not None:
                te_idx = folds[sl][1]; oof_u[te_idx], pr_u[te_idx], oof_b[te_idx], pr_b[te_idx] = lu, pu, lb, pb
        fast_mks = [mk for mk in non_b if mk != "flex_ridge"]
        if fast_mks:
            f_tasks = [(sl, mk, b_map[sl], ridge_l2) for mk in fast_mks for sl in ((slots_b if mk in ("R_pure", "R_2df") else list(range(kf))))]
            for sl, mk, fm, lm, pm in pool.map(_fork_fit_m_worker, f_tasks):
                m_res[mk][sl] = (fm, lm, pm)
    _FORK_CTX.clear(); gc.collect()
    if "flex_ridge" in non_b:
        for sl in range(kf):
            tr_idx, te_idx = folds[sl]; tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
            tr_b.X_flex_ext, te_b.X_flex_ext = tr_b.get_flex_features(), te_b.get_flex_features()
            fm = fit_conditional_model(tr_b, kernel, "flex_ridge", warm_start_B=b_map[sl], ridge_l2=ridge_l2, n_fisher_steps=2, max_lbfgs_iter=2)
            sm = forward_tile_log_probs(fm, te_b, "flex_ridge", kernel)
            m_res["flex_ridge"][sl] = (fm, sm.tile_ll_nats, sm.probs_y); del tr_b, te_b, sm; gc.collect()
    b_folds, b_full = [b_map[i] for i in range(kf)], (b_map[-1] if fit_full else b_map[0])
    ev: dict[str, tuple[np.ndarray, np.ndarray, FittedConditionalModel, list[FittedConditionalModel]]] = {"uniform": (oof_u, pr_u, b_full, b_folds), "B": (oof_b, pr_b, b_full, b_folds)}
    for mk in non_b:
        om, pm, ffs = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs)), []
        for i in range(kf):
            fm, l_arr, p_arr = m_res[mk][i]; ffs.append(fm)
            if l_arr is not None and p_arr is not None: om[folds[i][1]], pm[folds[i][1]] = l_arr, p_arr
        ev[mk] = (om, pm, (m_res[mk][-1][0] if (-1 in m_res[mk]) else ffs[0]), ffs)
    out: dict[str, BlockedCVResult] = {}
    for mk in model_kinds:
        bk = "uniform" if mk == "B" else "B"
        om, pm, fm, ffs = ev[mk]
        o0, p0, _, _ = ev[bk]
        out[mk] = _pack_cv_result(mk, bk, batch, kf, buffer_bp, om, o0, pm, p0, fm, ffs, kernel)
    return out

def _par_single_cv(batch: TileBatch, kernel: AssayKernel, mk: str, bk: str = "B", *, n_folds: int = 5, buffer_bp: int = 100_000, max_workers: int = 8, fit_full: bool = True) -> BlockedCVResult:
    needed = (mk,) if bk in ("B", "uniform") else (bk, mk)
    res = _par_ladder_cv(batch, kernel, needed, n_folds=n_folds, buffer_bp=buffer_bp, max_workers=max_workers, fit_full=fit_full)
    if bk in ("B", "uniform"): return res[mk]
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    pr_m, pr_0 = np.zeros((batch.n_tiles, batch.n_obs)), np.zeros((batch.n_tiles, batch.n_obs))
    for i, (_, te_idx) in enumerate(folds):
        te_b = batch.subset(te_idx)
        pr_m[te_idx], pr_0[te_idx] = forward_tile_log_probs(res[mk].fold_fits[i], te_b, mk, kernel).probs_y, forward_tile_log_probs(res[bk].fold_fits[i], te_b, bk, kernel).probs_y
    return _pack_cv_result(mk, bk, batch, len(folds), buffer_bp, res[mk].oof_tile_ll_model, res[bk].oof_tile_ll_model, pr_m, pr_0, res[mk].full_fit, res[mk].fold_fits, kernel)

def _par_block_shift_null(batch: TileBatch, kernel: AssayKernel, *, min_separation_bp: int, n_gc_bins: int, n_realizations: int, buffer_bp: int, max_workers: int, seed: int = 20270101) -> dict[str, Any]:
    rng, h_bp = np.random.default_rng(seed), batch.halo_bp
    gc_tile = np.mean(batch.X_B_ext[:, h_bp : h_bp + batch.tile_bp, 0], axis=1)
    reach = (batch.exposure_ext @ kernel.matrix_for_tile(batch.tile_bp, h_bp)[0].T) > 0.0
    dyad_deltas, dyad_zs, blk_deltas = [], [], []
    for _ in range(n_realizations):
        donors = _distant_gc_derangement(batch.chroms, batch.starts_bp, gc_tile, int(min_separation_bp), n_gc_bins, rng)
        cy_swap = np.where(reach, batch.counts_y[donors], 0.0)
        keep = np.sum(cy_swap, axis=1) > 0.0
        cv = _par_single_cv(_clone_tb(batch.subset(keep), counts_y=cy_swap[keep], keep_flex=False), kernel, "R_pure", "B", n_folds=5, buffer_bp=buffer_bp, max_workers=max_workers, fit_full=False)
        dyad_deltas.append(cv.per_dyad_delta_ll_nats); dyad_zs.append(cv.per_dyad_z); blk_deltas.append(cv.equal_block_delta_ll_nats)
    fp_cnt, mean_d = sum(1 for z in dyad_zs if z > 1.644854), float(np.mean(dyad_deltas))
    nse = float(np.std(dyad_deltas, ddof=1) / math.sqrt(len(dyad_deltas))) if len(dyad_deltas) >= 2 else 0.0
    return {"model_kind": "R_pure", "baseline_kind": "B", "n_realizations": n_realizations, "min_separation_bp": int(min_separation_bp), "n_gc_bins": n_gc_bins, "realization_per_dyad_delta_ll": dyad_deltas, "realization_per_dyad_z": dyad_zs, "realization_equal_block_delta_ll": blk_deltas, "mean_null_delta_ll_nats": mean_d, "null_mean_delta_ll_nats": mean_d, "null_se_delta_ll_nats": nse, "max_null_delta_ll_nats": float(np.max(dyad_deltas)), "mean_null_z": float(np.mean(dyad_zs)), "false_positive_count_alpha_0p05": fp_cnt, "null_calibrated_pass": bool(mean_d <= 6e-4 and fp_cnt <= max(1, int(math.ceil(0.20 * n_realizations))))}

def _par_cross_species_reuse(source_fit: FittedConditionalModel, batch: TileBatch, kernel: AssayKernel, target_lo: dict[str, BlockedCVResult], *, n_folds: int = 5, buffer_bp: int = 100_000) -> dict[str, Any]:
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    src_amp, src_phi = abs(source_fit.beta_R), source_fit.phase_delta_from_pi_rad
    u_src = (math.cos(src_phi), math.sin(src_phi))
    oof_b, pr_b = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs))
    oof_1, pr_1, oof_2, pr_2, oof_3, pr_3 = np.zeros_like(oof_b), np.zeros_like(pr_b), np.zeros_like(oof_b), np.zeros_like(pr_b), np.zeros_like(oof_b), np.zeros_like(pr_b)
    t2_betas, t3_phases = [], []
    for sl, (tr_idx, te_idx) in enumerate(folds):
        tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
        fb, ft3 = target_lo["B"].fold_fits[sl], target_lo["R_2df"].fold_fits[sl]
        sb, s3 = forward_tile_log_probs(fb, te_b, "B", kernel), forward_tile_log_probs(ft3, te_b, "R_2df", kernel)
        s1 = forward_tile_log_probs(np.concatenate([fb.theta_B, [src_amp]]), te_b, "R_pure", kernel, feature_mean_B=fb.feature_mean_B, feature_sd_B=fb.feature_sd_B, fixed_phase_unit=u_src)
        ft2 = fit_conditional_model(tr_b, kernel, "R_pure", warm_start_B=fb, freeze_theta_B=True, fixed_phase_unit=u_src, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
        s2 = forward_tile_log_probs(ft2, te_b, "R_pure", kernel)
        oof_b[te_idx], pr_b[te_idx], oof_1[te_idx], pr_1[te_idx], oof_2[te_idx], pr_2[te_idx], oof_3[te_idx], pr_3[te_idx] = sb.tile_ll_nats, sb.probs_y, s1.tile_ll_nats, s1.probs_y, s2.tile_ll_nats, s2.probs_y, s3.tile_ll_nats, s3.probs_y
        t2_betas.append(ft2.beta_R); t3_phases.append(ft3.phase_delta_from_pi_rad)
    return {"source_model_kind": source_fit.model_kind, "source_beta_R": src_amp, "source_phase_delta_from_pi_rad": src_phi, "target_n_tiles": batch.n_tiles, "target_total_dyads": batch.total_dyads, "transfer_1_frozen_rotational": _summarize_block_oof(batch, oof_1, oof_b, pr_1, pr_b, kernel), "transfer_2_recalibrated_amplitude": {**_summarize_block_oof(batch, oof_2, oof_b, pr_2, pr_b, kernel), "mean_recalibrated_beta_R": float(np.mean(t2_betas))}, "transfer_3_target_free_phase_2df": {**_summarize_block_oof(batch, oof_3, oof_b, pr_3, pr_b, kernel), "mean_target_phase_delta_from_pi_rad": float(np.mean(t3_phases))}}

def _format_transport_result(raw_res: dict[str, Any], g0_res: dict[str, Any] | None = None) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    for e in raw_res["schedule"]:
        bm, ne = max(float(e.get("baseline_mse", 1.0)), 1e-15), e.get("unrelated_right_half_null", {})
        nbm = max(float(ne.get("baseline_mse", 1.0)), 1e-15)
        rows.append({"gap_bp": int(e["gap_bp"]), "l_cc_bp": int(round(float(e["l_cc_bp"]))), "n_windows": int(e["n_windows"]), "n_blocks": int(e.get("n_blocks", 0)), "mean_shrinkage_alpha": float(e.get("mean_shrinkage_alpha", 0.0)), "delta_mse": float(e.get("delta_mse", 0.0)), "baseline_mse": bm, "shrunk_r2_gain": float(e.get("r2_gain", 0.0)), "block_se_r2": float(e.get("delta_mse_block_se", 0.0)) / bm, "block_z": float(e.get("z_score", 0.0)), "p_value_one_sided": float(e.get("p_value_one_sided", 1.0)), "phase_aligned_cos_corr": float(e.get("phase_aligned_cos_corr", 0.0)), "phase_error_rad": float(e.get("phase_error_rad", 0.0)), "null_unrelated_r2_gain": float(ne.get("r2_gain", 0.0)), "null_block_se_r2": float(ne.get("delta_mse_block_se", 0.0)) / nbm, "null_block_z": float(ne.get("z_score", 0.0))})
    out: dict[str, Any] = {"w_tract_bp": int(raw_res["w_tract_bp"]), "by_gap": rows, "overlap_gm24_oracle": raw_res.get("overlap_oracle")}
    if g0_res is not None and g0_res["schedule"]:
        e0 = g0_res["schedule"][0]
        out["zero_gap_g0_control"] = {"gap_bp": 0, "l_cc_bp": int(round(float(e0["l_cc_bp"]))), "n_windows": int(e0["n_windows"]), "shrunk_r2_gain": float(e0.get("r2_gain", 0.0)), "block_z": float(e0.get("z_score", 0.0)), "phase_aligned_cos_corr": float(e0.get("phase_aligned_cos_corr", 0.0))}
    return out


def run_step_1b_transport(yeast_chroms: tuple[str, ...], human_chroms: tuple[str, ...], max_workers: int, smoke: bool) -> dict[str, Any]:
    t0 = time.time()
    y_annot, h_annot = np.load(CACHE_DIR / "yeast_dev_eval_annot.npz", allow_pickle=False), np.load(CACHE_DIR / "human_dev_eval_annot.npz", allow_pickle=False)
    y_blk_bp = 20_000 if smoke else 100_000
    y_nc_seqs, y_nc_blks, y_nc_gc, y_cds_seqs, y_cds_blks, y_cds_gc = ([] for _ in range(6))
    y_seqs_map: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for ch in yeast_chroms:
        if ch not in YEAST_DEV_SET: continue
        with np.load(CACHE_DIR / f"yeast_dev_{ch}.npz", allow_pickle=False) as z:
            n = int(z["chrom_len"])
            seq, hm = z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[:n].astype(bool)
        y_seqs_map[ch] = (seq, hm)
        cs_bad = np.concatenate(([0], np.cumsum(hm | np.unpackbits(y_annot[f"genic_mask_packed_{ch}"])[:n].astype(bool), dtype=np.int32)))
        for s0 in range(0, n - 200 + 1, 200):
            if (cs_bad[s0 + 200] - cs_bad[s0]) <= 10:
                sub = seq[s0 : s0 + 200]
                y_nc_seqs.append(sub); y_nc_blks.append(f"{ch}:{s0 // y_blk_bp}"); y_nc_gc.append(_seq_gc_frac(sub))
    for i in range(y_annot["cds_chrom"].size):
        ch = str(y_annot["cds_chrom"][i])
        if ch not in YEAST_DEV_SET or ch not in y_seqs_map: continue
        s0, e0, st, ph = int(y_annot["cds_start0"][i]), int(y_annot["cds_end0"][i]), int(y_annot["cds_strand"][i]), int(y_annot["cds_phase"][i])
        seq, hm = y_seqs_map[ch]
        if int(np.sum(hm[s0:e0])) > int(0.10 * (e0 - s0)): continue
        tx = seq[s0:e0] if st == 1 else _revcomp_ascii(seq[s0:e0])
        tx_in = tx[ph : ph + 3 * ((tx.size - ph) // 3)]
        for w0 in range(0, tx_in.size - 204 + 1, 204):
            sub = tx_in[w0 : w0 + 204]
            y_cds_seqs.append(sub); y_cds_blks.append(f"{ch}:{s0 // y_blk_bp}"); y_cds_gc.append(_seq_gc_frac(sub))

    h_nc_seqs, h_nc_blks, h_nc_gc, ex154_seqs, ex154_blks, ex154_gc, ex200_seqs, ex200_blks, ex200_gc = ([] for _ in range(9))
    ex_ch_all, ex_s_all, ex_e_all, ex_st_all, ex_fr_all = h_annot["exon_chrom"], h_annot["exon_start0"], h_annot["exon_end0"], h_annot["exon_strand"], h_annot["exon_frame"]
    per_chr_nc_cap = max(400, (1_200 if smoke else 20_000) // max(1, len(human_chroms)) + 350)
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET: continue
        with np.load(CACHE_DIR / f"human_dev_{ch}.npz", allow_pickle=False) as z:
            n, seq = int(z["chrom_len"]), z["seq_ascii"]
            hm = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool)
            cs_bad = np.concatenate(([0], np.cumsum(hm | np.unpackbits(h_annot[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool), dtype=np.int32)))
            cand_s = np.arange(0, n - 204 + 1, 1_024, dtype=np.int64)
            good_s = cand_s[(cs_bad[cand_s + 204] - cs_bad[cand_s]) == 0]
            if good_s.size > per_chr_nc_cap: good_s = good_s[:: max(1, good_s.size // per_chr_nc_cap)][:per_chr_nc_cap]
            for s0 in good_s.tolist():
                sub = seq[s0 : s0 + 204].copy()
                h_nc_seqs.append(sub); h_nc_blks.append(f"{ch}:{s0 // 100_000}"); h_nc_gc.append(_seq_gc_frac(sub))
            cs_hm = np.concatenate(([0], np.cumsum(hm, dtype=np.int32)))
            for idx in np.flatnonzero(ex_ch_all == ch).tolist():
                if str(ex_ch_all[idx]) not in HUMAN_DEV_SET: continue
                s0, e0, st, fr = int(ex_s_all[idx]), int(ex_e_all[idx]), int(ex_st_all[idx]), int(ex_fr_all[idx])
                if (cs_hm[e0] - cs_hm[s0]) > int(0.10 * (e0 - s0)): continue
                raw_sub = seq[s0:e0].copy()
                tx = raw_sub if st == 1 else _revcomp_ascii(raw_sub)
                tx_in = tx[fr : fr + 3 * ((tx.size - fr) // 3)]
                if tx_in.size >= 150:
                    ex154_seqs.append(tx_in); ex154_blks.append(f"{ch}:{s0 // 100_000}"); ex154_gc.append(_seq_gc_frac(tx_in))
                if tx_in.size >= 198:
                    if tx_in.size < 402:
                        ex200_seqs.append(tx_in); ex200_blks.append(f"{ch}:{s0 // 100_000}"); ex200_gc.append(_seq_gc_frac(tx_in))
                    else:
                        for w0 in range(0, tx_in.size - 204 + 1, 204):
                            w_sub = tx_in[w0 : w0 + 204]
                            ex200_seqs.append(w_sub); ex200_blks.append(f"{ch}:{(s0 + w0) // 100_000}"); ex200_gc.append(_seq_gc_frac(w_sub))

    n_sw = 80 if smoke else 120
    with cf.ProcessPoolExecutor(max_workers=min(6, max_workers), mp_context=mp.get_context("fork")) as pool:
        y_cds_syn = list(pool.map(_syn_resid_worker, [(s, n_sw, 100000 + i) for i, s in enumerate(y_cds_seqs)], chunksize=64))
        ex154_syn = list(pool.map(_syn_resid_worker, [(s, n_sw, 300000 + i) for i, s in enumerate(ex154_seqs)], chunksize=64))
        ex200_syn = list(pool.map(_syn_resid_worker, [(s, n_sw, 700000 + i) for i, s in enumerate(ex200_seqs)], chunksize=64))

    full_g, short_g = (12, 25, 42, 60, 100), (12, 25, 42)
    strata_out: dict[str, Any] = {}
    for name, items, blks, gcs, gaps in (("yeast_noncoding", y_nc_seqs, y_nc_blks, y_nc_gc, full_g), ("yeast_coding_cds", y_cds_seqs, y_cds_blks, y_cds_gc, full_g), ("yeast_coding_syn_resid", y_cds_syn, y_cds_blks, y_cds_gc, full_g), ("human_noncoding", h_nc_seqs, h_nc_blks, h_nc_gc, full_g), ("human_coding_ge154_raw", ex154_seqs, ex154_blks, ex154_gc, short_g), ("human_coding_ge154_syn", ex154_syn, ex154_blks, ex154_gc, short_g), ("human_coding_ge200_raw", ex200_seqs, ex200_blks, ex200_gc, full_g), ("human_coding_ge200_syn", ex200_syn, ex200_blks, ex200_gc, full_g)):
        rm = measure_disjoint_tract_transport(items, block_ids=blks, gc_bins_or_values=gcs, w_tract_bp=48, gaps_bp=gaps, seed=20270101)
        rg0 = measure_disjoint_tract_transport(items, block_ids=blks, gc_bins_or_values=gcs, w_tract_bp=48, gaps_bp=(0,), include_overlap_oracle=False, include_unrelated_null=False)
        strata_out[name] = _format_transport_result(rm, rg0)
    ov, g0c = strata_out["human_noncoding"]["overlap_gm24_oracle"], strata_out["human_noncoding"]["zero_gap_g0_control"]
    r73_raw = next(r for r in strata_out["human_coding_ge154_raw"]["by_gap"] if r["l_cc_bp"] == 73)
    r73_syn = next(r for r in strata_out["human_coding_ge154_syn"]["by_gap"] if r["l_cc_bp"] == 73)
    r73_hnc = next(r for r in strata_out["human_noncoding"]["by_gap"] if r["l_cc_bp"] == 73)
    return {"benchmark": "Step_1B_Disjoint_Tract_Phase_Transport_Horizon", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "w_tract_bp": 48, "gap_schedule_bp": list(full_g), "l_cc_schedule_bp": [48 + g for g in full_g], "strata": strata_out, "broken_overlap_oracle": {"stratum": "human_noncoding", "overlap_gap_bp": -24, "shared_bases_bp": int(ov["shared_bases_bp"]), "overlap_r2_gain": float(ov["r2_gain"]), "overlap_block_z": float(ov["z_score"]), "overlap_block_z_capped_display": min(float(ov["z_score"]), 35.0), "zero_gap_g0_r2_gain": float(g0c["shrunk_r2_gain"]), "zero_gap_g0_block_z": float(g0c["block_z"])}, "lever_arm_73bp_verdict": {"lever_arm_l_cc_bp": 73, "human_noncoding_r2_gain": r73_hnc["shrunk_r2_gain"], "human_noncoding_block_z": r73_hnc["block_z"], "human_coding_ge154_raw_r2_gain": r73_raw["shrunk_r2_gain"], "human_coding_ge154_raw_block_z": r73_raw["block_z"], "human_coding_ge154_syn_r2_gain": r73_syn["shrunk_r2_gain"], "human_coding_ge154_syn_block_z": r73_syn["block_z"], "raw_coherence_survives_73bp": bool(r73_raw["block_z"] > 1.96 and r73_raw["shrunk_r2_gain"] > 0.0), "synonymous_coherence_survives_73bp": bool(r73_syn["block_z"] > 1.96 and r73_syn["shrunk_r2_gain"] > 0.0)}, "elapsed_s": round(time.time() - t0, 2)}


def _dyad_ww_ss_profile(seqs: dict[str, np.ndarray], dyads: dict[str, tuple[np.ndarray, np.ndarray]], half_win: int = 65) -> dict[str, Any]:
    offs, b_offs, prof, w_tot = np.arange(-half_win, half_win, dtype=np.int64), np.arange(-half_win, half_win + 1, dtype=np.int64), np.zeros(2 * half_win, dtype=np.float64), 0.0
    for ch, (pos0, wt) in dyads.items():
        if ch not in YEAST_DEV_SET and ch not in HUMAN_DEV_SET: continue
        seq = seqs.get(ch)
        if seq is None or pos0.size == 0: continue
        if pos0.size > 100_000:
            ti = np.argpartition(wt, -100_000)[-100_000:]
            ps, wts = pos0[ti].astype(np.int64), wt[ti].astype(np.float64)
        else: ps, wts = pos0.astype(np.int64), wt.astype(np.float64)
        ok = (ps >= half_win) & (ps + half_win + 1 < seq.size)
        ps, wts = ps[ok], wts[ok]
        for s0 in range(0, ps.size, 25_000):
            wb = _WW_LUT[seq[ps[s0 : s0 + 25_000, None] + b_offs[None, :]]]
            prof += (wts[s0 : s0 + 25_000, None] * (0.5 * (wb[:, :-1] + wb[:, 1:]))).sum(axis=0)
        w_tot += float(np.sum(wts))
    if w_tot > 0.0: prof /= w_tot
    return {"offsets_bp": [float(x) + 0.5 for x in offs], "mean_ww_ss": [round(float(v), 6) for v in prof]}

def _cross_rep_ceiling_oof(batch_eval: TileBatch, counts_train_rep: np.ndarray, kernel: AssayKernel, n_folds: int = 5, buffer_bp: int = 100_000, max_workers: int = 8) -> dict[str, Any]:
    folds = build_buffered_block_folds(batch_eval, n_folds=n_folds, buffer_bp=buffer_bp)
    k_mat, _ = kernel.matrix_for_tile(batch_eval.tile_bp, batch_eval.halo_bp)
    reach = (batch_eval.exposure_ext @ k_mat.T) > 0.0
    ca, cb = np.where(reach, counts_train_rep, 0.0), batch_eval.counts_y
    _FORK_CTX["batch"], _FORK_CTX["kernel"], _FORK_CTX["folds"] = batch_eval, kernel, folds
    b_map: dict[int, FittedConditionalModel] = {}
    oof_u, oof_b, oof_r = (np.zeros(batch_eval.n_tiles, dtype=np.float64) for _ in range(3))
    with cf.ProcessPoolExecutor(max_workers=min(max_workers, 2 if batch_eval.n_tiles > 18_000 else len(folds)), mp_context=mp.get_context("fork")) as pool:
        for sl, fb, lu, _, lb, _ in pool.map(_fork_fit_b_worker, range(len(folds))):
            b_map[sl], te_idx = fb, folds[sl][1]
            if lu is not None and lb is not None: oof_u[te_idx], oof_b[te_idx] = lu, lb
    _FORK_CTX.clear()
    for sl, (tr_idx, te_idx) in enumerate(folds):
        fb = b_map[sl]
        sb_tr, sb_te = forward_tile_log_probs(fb, batch_eval.subset(tr_idx), "B", kernel), forward_tile_log_probs(fb, batch_eval.subset(te_idx), "B", kernel)
        best_ll, best_cfg = -math.inf, (0.75, 2.0)
        for sig_r in (0.5, 1.0, 1.5):
            sm_tr = np.where(reach[tr_idx], gaussian_filter1d(ca[tr_idx], sigma=sig_r, axis=1, mode="nearest"), 0.0)
            for tau in (0.5, 2.0, 6.0):
                qc = sm_tr + tau * sb_tr.probs_y; qc /= np.maximum(np.sum(qc, axis=1, keepdims=True), 1e-300)
                llc = float(np.sum(np.where(cb[tr_idx] > 0.0, cb[tr_idx] * np.log(np.maximum(qc, 1e-300)), 0.0)))
                if llc > best_ll: best_ll, best_cfg = llc, (sig_r, tau)
        sm_te = np.where(reach[te_idx], gaussian_filter1d(ca[te_idx], sigma=best_cfg[0], axis=1, mode="nearest"), 0.0)
        qt = sm_te + best_cfg[1] * sb_te.probs_y; qt /= np.maximum(np.sum(qt, axis=1, keepdims=True), 1e-300)
        oof_r[te_idx] = np.sum(np.where(cb[te_idx] > 0.0, cb[te_idx] * np.log(np.maximum(qt, 1e-300)), 0.0), axis=1)
    uniq_b, inv_b = np.unique(batch_eval.block_ids, return_inverse=True)
    nb = uniq_b.size; blk_dy = np.bincount(inv_b, weights=batch_eval.tile_totals, minlength=nb); tot_dy = float(np.sum(blk_dy))
    def _st(diff: np.ndarray) -> tuple[float, float, float]:
        bd = np.bincount(inv_b, weights=diff, minlength=nb); pd = float(np.sum(bd) / tot_dy); res = bd - pd * blk_dy
        return pd, float(math.sqrt((nb / max(1.0, nb - 1.0)) * float(np.sum(res * res)) / (tot_dy * tot_dy))), float(np.mean(bd / np.maximum(blk_dy, 1e-15)))
    gu, seu, equ = _st(oof_r - oof_u); gb, seb, eqb = _st(oof_r - oof_b)
    return {"n_eval_tiles": batch_eval.n_tiles, "eval_total_dyads": tot_dy, "gain_over_uniform_nats": gu, "gain_over_uniform_block_se": seu, "gain_over_uniform_equal_block_nats": equ, "gain_over_B_nats": gb, "gain_over_B_block_se": seb, "gain_over_B_equal_block_nats": eqb, "rep12_to_rep3_gain_over_B_nats": gb}

def _paired_oof_contrast(res_num: Any, res_den: Any, batch: TileBatch) -> dict[str, Any]:
    diff = res_num.oof_tile_ll_model - res_den.oof_tile_ll_model
    uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True); nb = uniq_b.size
    blk_d, blk_dy = np.bincount(inv_b, weights=diff, minlength=nb), np.bincount(inv_b, weights=batch.tile_totals, minlength=nb)
    tot_dy = float(np.sum(blk_dy)); pd = float(np.sum(blk_d) / tot_dy); resid = blk_d - pd * blk_dy
    se = float(math.sqrt((nb / max(1.0, nb - 1.0)) * float(np.sum(resid * resid)) / (tot_dy * tot_dy)))
    return {"per_dyad_delta_ll_nats": pd, "per_dyad_block_se": se, "per_dyad_z": float(pd / se) if se > 1e-15 else 0.0}

def _phase_2df_summary(cv_2df: Any) -> dict[str, Any]:
    bcs, bss = [f.beta_c for f in cv_2df.fold_fits], [f.beta_s for f in cv_2df.fold_fits]
    k = max(2, len(bcs))
    se_c = float(np.std(bcs, ddof=1) * math.sqrt(k - 1)) if len(bcs) >= 2 else 0.0
    se_s = float(np.std(bss, ddof=1) * math.sqrt(k - 1)) if len(bss) >= 2 else 0.0
    fc, fs = cv_2df.full_fit.beta_c, cv_2df.full_fit.beta_s
    return {"beta_c": fc, "beta_s": fs, "se_c": se_c, "se_s": se_s, "amplitude_beta_R": float(math.hypot(fc, fs)), "phase_delta_from_pi_rad": float(math.atan2(fs, fc)), "effective_dyad_phase_rad": float(math.pi + math.atan2(fs, fc))}

def _human_seg_worker(args: tuple[str, int, int, np.ndarray, list[str]]) -> dict[str, Any] | None:
    ch, seg_lo, seg_hi, seg_starts, seg_strata = args
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV chromosome {ch}")
    if seg_starts.size == 0: return None
    h_annot = np.load(CACHE_DIR / "human_dev_eval_annot.npz", allow_pickle=False)
    with np.load(CACHE_DIR / f"human_dev_{ch}.npz", allow_pickle=False) as z:
        n = int(z["chrom_len"]); e0, e1 = max(0, seg_lo - SEG_HALO_BP), min(n, seg_hi + SEG_HALO_BP)
        sub_seq, sub_hm = z["seq_ascii"][e0:e1].copy(), np.unpackbits(z["hard_mask_packed"])[e0:e1].astype(bool).copy()
        p1, w1, p2, w2 = z["rep1_pos0"], z["rep1_weight"], z["rep2_pos0"], z["rep2_weight"]
        m1, m2 = (p1 >= e0) & (p1 < e1), (p2 >= e0) & (p2 < e1)
        p1s, w1s, p2s, w2s = (p1[m1] - e0).astype(np.int64), w1[m1].astype(np.float64), (p2[m2] - e0).astype(np.int64), w2[m2].astype(np.float64)
    fld = project_sequence_field(sub_seq, hard_mask=sub_hm)
    kern = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP)
    p_pool, w_pool = np.concatenate([p1s, p2s]), np.concatenate([w1s, w2s])
    tb_rel = build_tiles_from_chrom_field(ch, fld, p_pool, w_pool, tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=1.0, min_callable_centers=32, tile_starts_override=(seg_starts - e0), stratum=seg_strata, kernel=kern)
    if tb_rel is None: return None
    abs_s = tb_rel.starts_bp + e0
    tb_pool = _clone_tb(tb_rel, starts_bp=abs_s, block_ids=[f"{ch}:{int(a) // 100_000}" for a in abs_s])
    sub_len = sub_seq.size; d1, d2 = np.zeros(sub_len, dtype=np.float64), np.zeros(sub_len, dtype=np.float64)
    np.add.at(d1, p1s, w1s); np.add.at(d2, p2s, w2s); obs_offs = np.arange(TILE_BP, dtype=np.int64)
    c1_mat, c2_mat = d1[tb_rel.starts_bp[:, None] + obs_offs[None, :]], d2[tb_rel.starts_bp[:, None] + obs_offs[None, :]]
    ex_sub = np.zeros(sub_len, dtype=bool)
    sel = (h_annot["exon_chrom"] == ch) & (h_annot["exon_end0"] > e0) & (h_annot["exon_start0"] < e1)
    for s0, en0 in zip(h_annot["exon_start0"][sel], h_annot["exon_end0"][sel]): ex_sub[max(0, int(s0) - e0) : min(sub_len, int(en0) - e0)] = True
    tb_strict, cod_rows = None, (tb_pool.strata == "coding_exon")
    if np.any(cod_rows):
        sc, sr = tb_pool.subset(cod_rows), tb_rel.subset(cod_rows)
        ex_ext = ex_sub[sr.starts_bp[:, None] + np.arange(-HALO_BP, TILE_BP + HALO_BP, dtype=np.int64)[None, :]].astype(np.float64) * sc.exposure_ext
        km, _ = kern.matrix_for_tile(TILE_BP, HALO_BP)
        cy_s = np.where(ex_sub[sr.starts_bp[:, None] + obs_offs[None, :]] & ((ex_ext @ km.T) > 0.0), sc.counts_y, 0.0)
        ks = (np.sum(cy_s, axis=1) >= 15.0) & (np.sum(ex_ext[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 64)
        if np.any(ks):
            sck = sc.subset(ks)
            tb_strict = _clone_tb(sck, counts_y=cy_s[ks], exposure_ext=ex_ext[ks], strata=np.full(sck.n_tiles, "strict_within_cds", dtype=object))
    tb_sh0 = None
    if ch == "chr22":
        r0 = build_tiles_from_chrom_field(ch, fld, p_pool + 1, w_pool, tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=1.0, min_callable_centers=32, tile_starts_override=(seg_starts - e0), stratum=seg_strata, kernel=kern)
        if r0 is not None:
            a0 = r0.starts_bp + e0
            tb_sh0 = _clone_tb(r0, starts_bp=a0, block_ids=[f"{ch}:{int(a) // 100_000}" for a in a0])
    return {"tb_pool": tb_pool, "c1_mat": c1_mat, "c2_mat": c2_mat, "tb_strict": tb_strict, "tb_sh0": tb_sh0}

def _plan_human_segments_and_profiles(human_chroms: tuple[str, ...], smoke: bool) -> tuple[list[tuple[str, int, int, np.ndarray, list[str]]], dict[str, Any]]:
    h_annot, nc_stride = np.load(CACHE_DIR / "human_dev_eval_annot.npz", allow_pickle=False), (6 if smoke else 11)
    tasks: list[tuple[str, int, int, np.ndarray, list[str]]] = []
    acc_nc, acc_ex, acc_sh0, w_nc_tot, w_ex_tot, offs_bp = np.zeros(130), np.zeros(130), np.zeros(130), 0.0, 0.0, []
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET: continue
        with np.load(CACHE_DIR / f"human_dev_{ch}.npz", allow_pickle=False) as z:
            n, seq = int(z["chrom_len"]), z["seq_ascii"]
            hm, gpad = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool), np.unpackbits(h_annot[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool)
            p1, w1, p2, w2 = z["rep1_pos0"], z["rep1_weight"], z["rep2_pos0"], z["rep2_weight"]
            ex_m, sel = np.zeros(n, dtype=bool), (h_annot["exon_chrom"] == ch)
            for s0, e0 in zip(h_annot["exon_start0"][sel], h_annot["exon_end0"][sel]): ex_m[int(s0) : int(e0)] = True
            d1, d2 = np.zeros(n, dtype=np.float32), np.zeros(n, dtype=np.float32)
            np.add.at(d1, p1, w1); np.add.at(d2, p2, w2)
            starts = np.arange(max(HALO_BP, 74), n - 74 - HALO_BP - TILE_BP + 1, TILE_BP, dtype=np.int64)
            n_st = starts.size; s_end = starts[0] + n_st * TILE_BP
            td1, td2 = d1[starts[0] : s_end].reshape(n_st, TILE_BP).sum(axis=1, dtype=np.float64), d2[starts[0] : s_end].reshape(n_st, TILE_BP).sum(axis=1, dtype=np.float64)
            del d1, d2; tdp = td1 + td2
            tval, tgp, tex = (~hm[starts[0] : s_end]).reshape(n_st, TILE_BP).sum(axis=1), gpad[starts[0] : s_end].reshape(n_st, TILE_BP).sum(axis=1), ex_m[starts[0] : s_end].reshape(n_st, TILE_BP).sum(axis=1)
            cod_all = starts[(tex > 0) & (tval >= 128) & (tdp >= 20.0) & (td2 >= 5.0)]
            cod_s = cod_all[::3] if smoke else (cod_all[np.unique(np.linspace(0, cod_all.size - 1, max(1, int(math.ceil(0.365 * cod_all.size))), dtype=np.int64))] if cod_all.size > 0 else cod_all)
            nc_s = starts[(tgp == 0) & (tval >= 256) & (tdp >= 20.0) & (td2 >= 5.0)][::nc_stride]
            sel_s, cod_set = np.unique(np.concatenate([cod_s, nc_s])), set(cod_s.tolist())
            for seg_lo in range(0, n, SEG_BP):
                seg_hi = min(n, seg_lo + SEG_BP); sub_s = sel_s[(sel_s >= seg_lo) & (sel_s < seg_hi)]
                if sub_s.size > 0: tasks.append((ch, seg_lo, seg_hi, sub_s, ["coding_exon" if int(a) in cod_set else "noncoding" for a in sub_s.tolist()]))
            pp, wp = np.concatenate([p1, p2]), np.concatenate([w1, w2])
            ok_p = (pp >= 0) & (pp + 1 < n); pp, wp = pp[ok_p], wp[ok_p]
            in_nc, in_ex = ~gpad[pp], ex_m[pp]; wnc, wex = float(np.sum(wp[in_nc])), float(np.sum(wp[in_ex]))
            pnc, pex, psh0 = _dyad_ww_ss_profile({ch: seq}, {ch: (pp[in_nc], wp[in_nc])}), _dyad_ww_ss_profile({ch: seq}, {ch: (pp[in_ex], wp[in_ex])}), _dyad_ww_ss_profile({ch: seq}, {ch: (pp[in_nc] + 1, wp[in_nc])})
            offs_bp = pnc["offsets_bp"]
            acc_nc += np.asarray(pnc["mean_ww_ss"]) * wnc; acc_ex += np.asarray(pex["mean_ww_ss"]) * wex; acc_sh0 += np.asarray(psh0["mean_ww_ss"]) * wnc
            w_nc_tot, w_ex_tot = w_nc_tot + wnc, w_ex_tot + wex
    return tasks, {"offsets_bp": offs_bp, "noncoding_ww_ss": [round(float(x), 6) for x in (acc_nc / max(w_nc_tot, 1e-12))], "coding_exon_ww_ss": [round(float(x), 6) for x in (acc_ex / max(w_ex_tot, 1e-12))], "broken_shift0_ww_ss": [round(float(x), 6) for x in (acc_sh0 / max(w_nc_tot, 1e-12))]}


def run_step_1c_physical_field(yeast_chroms: tuple[str, ...], human_chroms: tuple[str, ...], max_workers: int, smoke: bool) -> dict[str, Any]:
    t0 = time.time()
    y_annot = np.load(CACHE_DIR / "yeast_dev_eval_annot.npz", allow_pickle=False)
    y_seqs, y_dyads_pool, y_b_pool, y_b_rep3, y_c12_mats, y_b_sh256, y_b_cut = {}, {}, [], [], [], [], []
    kern_yeast = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP)
    y_blk_bp = y_buf = (20_000 if smoke else 100_000)
    for ch in yeast_chroms:
        if ch not in YEAST_DEV_SET: continue
        with np.load(CACHE_DIR / f"yeast_dev_{ch}.npz", allow_pickle=False) as z:
            n = int(z["chrom_len"]); seq, hm = z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[:n].astype(bool)
            d_reps = [np.zeros(n, dtype=np.float64) for _ in range(3)]
            for ri, rk in enumerate(("rep1", "rep2", "rep3")):
                pr, wr = z[f"{rk}_pos0"], z[f"{rk}_weight"]
                np.add.at(d_reps[ri], pr, np.rint(wr.astype(np.float64) / (float(np.min(wr[wr > 0])) if wr.size else 1.0)))
        y_seqs[ch] = seq; gm = np.unpackbits(y_annot[f"genic_mask_packed_{ch}"])[:n].astype(bool)
        d_pool, d_12 = d_reps[0] + d_reps[1] + d_reps[2], d_reps[0] + d_reps[1]
        nz_p = np.flatnonzero(d_pool > 0.0); y_dyads_pool[ch] = (nz_p, d_pool[nz_p])
        fld = project_sequence_field_chunked(seq, hard_mask=hm, chunk_bp=1_048_576, halo_bp=256)
        tb_c = build_tiles_from_chrom_field(ch, fld, nz_p, d_pool[nz_p], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=20.0, min_callable_centers=128, block_bp=y_blk_bp, kernel=kern_yeast)
        if tb_c is not None:
            cs_gm = np.concatenate(([0], np.cumsum(gm, dtype=np.int32)))
            tb_c.strata[:] = np.where((cs_gm[tb_c.starts_bp + TILE_BP] - cs_gm[tb_c.starts_bp]) >= 256, "coding_cds", "noncoding")
            y_b_pool.append(tb_c); obs_offs = np.arange(TILE_BP, dtype=np.int64)
            c3_m, c12_m = d_reps[2][tb_c.starts_bp[:, None] + obs_offs[None, :]], d_12[tb_c.starts_bp[:, None] + obs_offs[None, :]]
            km_y, _ = kern_yeast.matrix_for_tile(TILE_BP, HALO_BP); c3_ok = np.where((tb_c.exposure_ext @ km_y.T) > 0.0, c3_m, 0.0)
            if np.any(ok3 := np.sum(c3_ok, axis=1) >= 5.0):
                y_b_rep3.append(_clone_tb(tb_c.subset(ok3), counts_y=c3_ok[ok3], keep_flex=False)); y_c12_mats.append(c12_m[ok3])
        if (tb_sh := build_tiles_from_chrom_field(ch, fld, nz_p, d_pool[nz_p], tile_bp=TILE_BP, halo_bp=HALO_BP, grid_origin_offset=256, min_tile_dyads=20.0, min_callable_centers=128, block_bp=y_blk_bp, kernel=kern_yeast)) is not None: y_b_sh256.append(tb_sh)
        top_p = nz_p[d_pool[nz_p] >= np.quantile(d_pool[nz_p], 0.80)] if nz_p.size else nz_p
        fld_cut = project_sequence_field_chunked(seq, hard_mask=(hm | build_core_edge_cut_mask(n, top_p, 73, 7, weights=d_pool[top_p])), chunk_bp=1_048_576, halo_bp=256, min_unmasked_bonds=72)
        if (tb_cut := build_tiles_from_chrom_field(ch, fld_cut, nz_p, d_pool[nz_p], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=20.0, min_callable_centers=64, block_bp=y_blk_bp, kernel=kern_yeast)) is not None: y_b_cut.append(tb_cut)

    tb_yeast, tb_y_rep3, c12_y = TileBatch.concat(y_b_pool), TileBatch.concat(y_b_rep3), np.concatenate(y_c12_mats, axis=0)
    tb_y_sh256, tb_y_cut = TileBatch.concat(y_b_sh256), TileBatch.concat(y_b_cut)
    del y_b_pool, y_b_rep3, y_c12_mats, y_b_sh256, y_b_cut; gc.collect()
    y_sym, y_prof = check_dyad_symmetry(y_seqs, y_dyads_pool), _dyad_ww_ss_profile(y_seqs, y_dyads_pool)
    del y_dyads_pool; gc.collect()
    y_ceil = _cross_rep_ceiling_oof(tb_y_rep3, c12_y, kern_yeast, n_folds=5, buffer_bp=y_buf, max_workers=max_workers)
    del tb_y_rep3, c12_y; gc.collect()
    y_lad_o = _par_ladder_cv(tb_yeast, kern_yeast, MODEL_KINDS, n_folds=5, buffer_bp=y_buf, max_workers=max_workers)
    y_lad = {mk: r.to_summary_dict() for mk, r in y_lad_o.items()}
    y_lad["R_pure_over_B_env"] = _paired_oof_contrast(y_lad_o["R_pure"], y_lad_o["B_env"], tb_yeast)
    y_sh_cv = _par_single_cv(tb_y_sh256, kern_yeast, "R_pure", "B", n_folds=5, buffer_bp=y_buf, max_workers=max_workers, fit_full=False).to_summary_dict(); del tb_y_sh256; gc.collect()
    y_cut_cv = _par_single_cv(tb_y_cut, kern_yeast, "R_pure", "B", n_folds=5, buffer_bp=y_buf, max_workers=max_workers, fit_full=False).to_summary_dict(); del tb_y_cut; gc.collect()
    y_null = _par_block_shift_null(tb_yeast if smoke else tb_yeast.subset(np.arange(0, tb_yeast.n_tiles, 2)), kern_yeast, min_separation_bp=y_buf, n_gc_bins=(2 if smoke else 5), n_realizations=3, buffer_bp=y_buf, max_workers=max_workers)
    tb_y_ps = tb_yeast if smoke else tb_yeast.subset(np.arange(0, tb_yeast.n_tiles, 12))
    y_ps_raw = scan_period_specificity_91freq(y_seqs, tb_y_ps, kern_yeast, n_folds=5, buffer_bp=y_buf)
    y_pscan = {**y_ps_raw, "oof_delta_ll_nats": y_ps_raw["oof_delta_ll_by_period"]}
    y_cod_cv = _par_single_cv(tb_yeast.subset(tb_yeast.strata == "coding_cds"), kern_yeast, "R_pure", "B", n_folds=5, buffer_bp=y_buf, max_workers=max_workers, fit_full=False).to_summary_dict()
    y_nc_cv = _par_single_cv(tb_yeast.subset(tb_yeast.strata == "noncoding"), kern_yeast, "R_pure", "B", n_folds=5, buffer_bp=y_buf, max_workers=max_workers, fit_full=False).to_summary_dict()

    blur_sigmas = (0.75, 1.5, 2.0, 3.5, 5.0)
    prefit_table = [evaluate_assay_feasibility_gate(sig, int(tb_yeast.total_dyads), y_lad_o["R_pure"].n_blocks, alpha_rot=0.16) for sig in blur_sigmas]
    emp_blur_rows: list[dict[str, Any]] = []
    tb_y_blur = tb_yeast if smoke else tb_yeast.subset(np.arange(0, tb_yeast.n_tiles, 4))
    for sig in blur_sigmas:
        ex_sig = math.sqrt(max(0.0, sig * sig - 0.75 * 0.75))
        cy_b = gaussian_filter1d(tb_y_blur.counts_y, sigma=ex_sig, axis=1, mode="nearest") if ex_sig > 0.0 else tb_y_blur.counts_y.copy()
        k_sig = AssayKernel.gaussian(sigma_bp=sig, tile_bp=TILE_BP, halo_bp=HALO_BP)
        km_s, _ = k_sig.matrix_for_tile(TILE_BP, HALO_BP)
        tb_b = _clone_tb(tb_y_blur, counts_y=np.where((tb_y_blur.exposure_ext @ km_s.T) > 0.0, cy_b, 0.0), keep_flex=False)
        ls = _par_ladder_cv(tb_b, k_sig, ("B", "B_env", "R_pure", "R_raw"), n_folds=5, buffer_bp=y_buf, max_workers=max_workers, fit_full=False)
        poe = _paired_oof_contrast(ls["R_pure"], ls["B_env"], tb_b)
        gs = evaluate_assay_feasibility_gate(sig, int(tb_yeast.total_dyads), y_lad_o["R_pure"].n_blocks, alpha_rot=0.16)
        emp_blur_rows.append({"sigma_bp": sig, "gate_d_kl_rot_nats": gs["d_kl_rot_nats_per_dyad"], "gate_mde_80_nats": gs["mde_80_nats_per_dyad"], "gate_verdict": gs["verdict"], "b_env_over_b_nats": ls["B_env"].per_dyad_delta_ll_nats, "r_pure_over_b_nats": ls["R_pure"].per_dyad_delta_ll_nats, "r_pure_over_b_env_nats": poe["per_dyad_delta_ll_nats"], "r_pure_over_b_env_z": poe["per_dyad_z"], "r_raw_over_b_nats": ls["R_raw"].per_dyad_delta_ll_nats, "r_raw_over_b_z": ls["R_raw"].per_dyad_z, "jacobi_anger_coarse_inflation_nats": ls["R_raw"].per_dyad_delta_ll_nats - poe["per_dyad_delta_ll_nats"]})
    del y_seqs, tb_y_blur; gc.collect()
    print(f"[step1c-yeast] done in {round(time.time() - t0, 1)}s ({tb_yeast.n_tiles} tiles)", flush=True)

    h_tasks, h_profs = _plan_human_segments_and_profiles(human_chroms, smoke)
    with cf.ProcessPoolExecutor(max_workers=min(4, max_workers), mp_context=mp.get_context("fork")) as pool:
        h_parts = [r for r in pool.map(_human_seg_worker, h_tasks) if r is not None]
    tb_h_pool = TileBatch.concat([p["tb_pool"] for p in h_parts])
    c1_h, c2_h = np.concatenate([p["c1_mat"] for p in h_parts], axis=0), np.concatenate([p["c2_mat"] for p in h_parts], axis=0)
    sparts, sh0_parts = [p["tb_strict"] for p in h_parts if p["tb_strict"] is not None], [p["tb_sh0"] for p in h_parts if p["tb_sh0"] is not None]
    tb_h_strict = TileBatch.concat(sparts) if sparts else None
    tb_sh0_chr22 = TileBatch.concat(sh0_parts) if sh0_parts else None
    del h_parts, sparts, sh0_parts; gc.collect()
    kern_human, h_buf = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP), (50_000 if smoke else 100_000)

    def _eval_h(tb_s: TileBatch, c1_s: np.ndarray | None, c2_s: np.ndarray | None, do_null: bool) -> tuple[dict[str, Any], dict[str, BlockedCVResult]]:
        lo = _par_ladder_cv(tb_s, kern_human, MODEL_KINDS, n_folds=5, buffer_bp=h_buf, max_workers=max_workers)
        ld = {mk: r.to_summary_dict() for mk, r in lo.items()}
        ld["R_pure_over_B_env"] = _paired_oof_contrast(lo["R_pure"], lo["B_env"], tb_s)
        cd = None
        if c1_s is not None and c2_s is not None:
            km_h, _ = kern_human.matrix_for_tile(TILE_BP, HALO_BP); c2_ok = np.where((tb_s.exposure_ext @ km_h.T) > 0.0, c2_s, 0.0)
            ok2 = np.sum(c2_ok, axis=1) >= 5.0
            cd = _cross_rep_ceiling_oof(_clone_tb(tb_s.subset(ok2), counts_y=c2_ok[ok2], keep_flex=False), c1_s[ok2], kern_human, n_folds=5, buffer_bp=h_buf, max_workers=max_workers)
        tb_null_s = tb_s if (smoke or tb_s.n_tiles <= 9_000) else tb_s.subset(np.arange(0, tb_s.n_tiles, 2))
        nd = _par_block_shift_null(tb_null_s, kern_human, min_separation_bp=h_buf, n_gc_bins=(3 if smoke else 5), n_realizations=2, buffer_bp=h_buf, max_workers=max_workers) if do_null else None
        gd = evaluate_assay_feasibility_gate(kern_human.effective_sigma_bp, int(tb_s.total_dyads), lo["R_pure"].n_blocks, alpha_rot=0.25)
        return {"n_tiles": tb_s.n_tiles, "total_dyads": float(np.sum(tb_s.tile_totals)), "n_blocks": lo["R_pure"].n_blocks, "prefit_gate": gd, "cross_replicate_ceiling": cd, "model_ladder_oof": ld, "phase_2df_vector": _phase_2df_summary(lo["R_2df"]), "block_shift_null": nd}, lo

    y_fit_rp = y_lad_o["R_pure"].full_fit
    nc_m, ex_m = (tb_h_pool.strata == "noncoding"), (tb_h_pool.strata == "coding_exon")
    print(f"[step1c-human-tiles] pooled={tb_h_pool.n_tiles} noncoding={int(np.sum(nc_m))} coding_exon={int(np.sum(ex_m))}", flush=True)
    h_strata, xf_out = {}, {}
    h_strata["pooled"], h_p_o = _eval_h(tb_h_pool, c1_h, c2_h, True)
    xf_out["yeast_to_human_pooled"] = _par_cross_species_reuse(y_fit_rp, tb_h_pool, kern_human, h_p_o, n_folds=5, buffer_bp=h_buf); del h_p_o; gc.collect()
    print(f"[step1c-human-pooled] done at {round(time.time() - t0, 1)}s", flush=True)
    tb_h_nc = tb_h_pool.subset(nc_m); h_strata["noncoding"], h_nc_o = _eval_h(tb_h_nc, c1_h[nc_m], c2_h[nc_m], True)
    h_nc_fit = h_nc_o["R_pure"].full_fit
    xf_out["yeast_to_human_noncoding"] = _par_cross_species_reuse(y_fit_rp, tb_h_nc, kern_human, h_nc_o, n_folds=5, buffer_bp=h_buf); del h_nc_o; gc.collect()
    print(f"[step1c-human-noncoding] done at {round(time.time() - t0, 1)}s", flush=True)
    tb_h_ex = tb_h_pool.subset(ex_m); del tb_h_pool; gc.collect()
    h_strata["coding_exon"], h_ex_o = _eval_h(tb_h_ex, c1_h[ex_m], c2_h[ex_m], True)
    xf_out["yeast_to_human_coding_exon"] = _par_cross_species_reuse(y_fit_rp, tb_h_ex, kern_human, h_ex_o, n_folds=5, buffer_bp=h_buf); del h_ex_o, c1_h, c2_h; gc.collect()
    print(f"[step1c-human-coding] done at {round(time.time() - t0, 1)}s", flush=True)
    if tb_h_strict is not None: h_strata["strict_within_cds"], _ = _eval_h(tb_h_strict, None, None, False); del tb_h_strict; gc.collect()
    with np.load(CACHE_DIR / "human_dev_chr22.npz", allow_pickle=False) as z22: seq22 = {"chr22": z22["seq_ascii"].copy()}
    m22_nc = (tb_h_nc.chroms == "chr22") & (tb_h_nc.starts_bp >= 20_000_000) & (tb_h_nc.starts_bp < 25_000_000)
    m22_ex = (tb_h_ex.chroms == "chr22") & (tb_h_ex.starts_bp >= 20_000_000) & (tb_h_ex.starts_bp < 25_000_000)
    h_strata["noncoding"]["period_scan_91_chr22"] = scan_period_specificity_91freq(seq22, tb_h_nc.subset(m22_nc), kern_human, n_folds=5, buffer_bp=50_000)
    h_strata["coding_exon"]["period_scan_91_chr22"] = scan_period_specificity_91freq(seq22, tb_h_ex.subset(m22_ex), kern_human, n_folds=5, buffer_bp=50_000)
    del seq22, tb_h_nc, tb_h_ex; gc.collect()
    stg = json.loads((RESULTS_DIR / "wave1_staging_receipt.json").read_text(encoding="utf-8")); rep1_h = stg["human"]["replicates"]["rep1"]
    sh0_rp = _par_single_cv(tb_sh0_chr22, kern_human, "R_pure", "B", n_folds=5, buffer_bp=50_000, max_workers=max_workers, fit_full=False).to_summary_dict() if tb_sh0_chr22 is not None else {}
    sh0_r2 = _par_single_cv(tb_sh0_chr22, kern_human, "R_2df", "B", n_folds=5, buffer_bp=50_000, max_workers=max_workers) if tb_sh0_chr22 is not None else None
    del tb_sh0_chr22; gc.collect()
    xf_out["human_to_yeast"] = _par_cross_species_reuse(h_nc_fit, tb_yeast, kern_yeast, y_lad_o, n_folds=5, buffer_bp=y_buf)
    return {"benchmark": "Step_1C_Physical_Chemical_Dyad_Field_Benchmark", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "assay_feasibility_and_blur_sweep": {"prefit_feasibility_table": prefit_table, "empirical_blur_sweep": emp_blur_rows}, "yeast_saccer3_gse97290": {"n_tiles": tb_yeast.n_tiles, "total_dyads": float(np.sum(tb_yeast.tile_totals)), "n_blocks": y_lad_o["R_pure"].n_blocks, "prefit_gate": evaluate_assay_feasibility_gate(kern_yeast.effective_sigma_bp, int(tb_yeast.total_dyads), y_lad_o["R_pure"].n_blocks, alpha_rot=0.16), "symmetry_check": y_sym, "dyad_ww_ss_profile": y_prof, "cross_replicate_ceiling": y_ceil, "model_ladder_oof": y_lad, "phase_2df_vector": _phase_2df_summary(y_lad_o["R_2df"]), "coding_vs_noncoding_oof": {"coding_cds_R_pure_vs_B": y_cod_cv, "noncoding_R_pure_vs_B": y_nc_cv}, "shifted_origin_256bp": y_sh_cv, "cut_mask_73bp_challenge": y_cut_cv, "block_shift_null": y_null, "period_scan_91": y_pscan}, "human_hg38_gse296340": {"shift_verification": {"rep1_shiftm1_tsv_parity": rep1_h["shiftm1_tsv_parity"], "rep2_shiftm1_tsv_parity": stg["human"]["replicates"]["rep2"]["shiftm1_tsv_parity"], "raw_unshifted_rc_corr": rep1_h["raw_unshifted_symmetry_chr1"]["assay_kernel_receipt"]["rc_symmetry_corr"], "post_shiftm1_rc_corr": rep1_h["post_shiftm1_symmetry_chr1_chr22"]["assay_kernel_receipt"]["rc_symmetry_corr"], "broken_shift0_chr22_R_pure_vs_B": sh0_rp, "broken_shift0_phase_2df_vector": _phase_2df_summary(sh0_r2) if sh0_r2 is not None else {"beta_c": 0.0, "beta_s": 0.0, "se_c": 0.0, "se_s": 0.0}}, "profiles": h_profs, "strata": h_strata}, "cross_species_transfer": xf_out, "elapsed_s": round(time.time() - t0, 2)}


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Wave-1 real-DEV benchmarks.")
    ap.add_argument("--smoke", action="store_true"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--step1c-only", action="store_true"); ap.add_argument("--out-suffix", type=str, default="")
    args = ap.parse_args()
    guard = SplitGuard(); guard.check_path_allowed(CACHE_DIR); guard.check_path_allowed(RESULTS_DIR)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    y_chs, h_chs = (("chrI",) if args.smoke else YEAST_DEV_CHROMS), (("chr22",) if args.smoke else HUMAN_DEV_CHROMS)
    for c in y_chs: guard.assert_dev_chrom("sacCer3", c)
    for c in h_chs: guard.assert_dev_chrom("hg38", c)
    suf, t_all, mw = (args.out_suffix or ("_smoke" if args.smoke else "")), time.time(), min(4, max(1, int(args.workers)))
    if not args.step1c_only:
        ora_res = {"broken_oracles": run_all_six_broken_oracles(seed=20270101), "fast_adversarial_probe": run_fast_adversarial_probe(n_replicates=25, seed=20270101)}
        check_path_allowed(RESULTS_DIR / f"wave1_oracles_and_adversarial{suf}.json").write_text(json.dumps(ora_res, indent=2), encoding="utf-8")
        print(f"[oracles] 6/6={ora_res['broken_oracles']['all_six_oracles_caught']} probe={ora_res['fast_adversarial_probe']['probe_pass']}", flush=True)
        tr_res = run_step_1b_transport(y_chs, h_chs, max_workers=mw, smoke=args.smoke)
        check_path_allowed(RESULTS_DIR / f"wave1_disjoint_transport{suf}.json").write_text(json.dumps(tr_res, indent=2), encoding="utf-8")
        print(f"[step1b] {tr_res['elapsed_s']}s verdict_73bp={tr_res['lever_arm_73bp_verdict']}", flush=True); del tr_res; gc.collect()

    fd_res = run_step_1c_physical_field(y_chs, h_chs, max_workers=mw, smoke=args.smoke)
    check_path_allowed(RESULTS_DIR / f"wave1_physical_field_benchmark{suf}.json").write_text(json.dumps(fd_res, indent=2), encoding="utf-8")
    print(f"[step1c] {fd_res['elapsed_s']}s total={round(time.time() - t_all, 2)}s", flush=True)


if __name__ == "__main__":
    main()
