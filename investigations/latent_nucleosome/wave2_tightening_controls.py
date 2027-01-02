"""Wave-3 WP1: Wave-2 tightening controls & additive WW-SS parity (§§2.2-2.6).
Preserves original ``wave2_*.json``; writes ``masked_local/w2_tightening_v2.json``.
"""
from __future__ import annotations
import argparse, concurrent.futures as cf, gc, hashlib, itertools, json, math, multiprocessing as mp, os, sys, time
from collections import defaultdict, deque
from pathlib import Path
from typing import Any
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np
from scipy.stats import chi2, f as f_dist, norm
REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.circular_queries import _CODON_BASES, _CODON_TO_AA, _SHIFTS_MCMC_S3, berger_iut_disk_tost, block_hotelling_t2_test, recompute_common_hole_field
from investigations.latent_nucleosome.conditional_fit import TileBatch, build_buffered_block_folds, build_tiles_from_chrom_field, fit_conditional_model, forward_tile_log_probs
from investigations.latent_nucleosome.coordinates import CORE_BONDS, CORE_FOOTPRINT_BP, CORE_HALF_SPAN_BP, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import PrefixSum3x3TrigGLS, _solve_single_freq_hybrid, extract_12term_baseline_features, project_sequence_field
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, YEAST_DEV_CHROMS, YEAST_DEV_SET, check_path_allowed
from investigations.latent_nucleosome.oracles_and_nulls import DEFAULT_91_PERIODS_BP, _distant_gc_derangement
from investigations.latent_nucleosome.run_wave2_arm_a_synonymous import DecompTileBatch, HALO_BP, TILE_BP, _block_oof_stats, _build_human_chrom_decomp_worker, _compute_s_b_fixed, fit_decomp_model, forward_decomp_tile_log_probs
from investigations.latent_nucleosome.run_wave2_arms_bc_override_and_splice import TIER_NAMES as B_TIERS, _arm_b_chrom_worker, _block_diff_from_influences, _block_ratio_influence, _fit_cond_logit_core, _load_dev_gene_spans_and_mane_exons, _load_frozen_yeast_beta_r, _load_mitotic_chrom, _plan_arm_b_chrom_tasks, _revcomp, _score_pwm
from investigations.latent_nucleosome.wave2_staging_and_decomp import CACHE_DIR, RESULTS_DIR, _CODON_GC, _extract_codons_and_groups, _span_cpg_pur6_list, sample_synonymous_expectation_interval, select_nonoverlapping_intervals
from investigations.tree_of_life.pos_lab.inference_bounds import fieller_phase_ci
from investigations.tree_of_life.pos_lab.masking_gls import RC_DINUC_PERM, TA_AT_LUT, WW_SS_LUT

OUT_DIR, OUT_JSON = RESULTS_DIR / "masked_local", RESULTS_DIR / "masked_local" / "w2_tightening_v2.json"
_BASE_WS_LUT, _BASE_RY_LUT, _BASE_MK_LUT = np.array([1., -1., -1., 1., 0.]), np.array([1., -1., 1., -1., 0.]), np.array([1., 1., -1., -1., 0.])
_CODON_BASE_WS = _BASE_WS_LUT[_CODON_BASES]
_KNOWN_ESE_ESS_HEX = frozenset({"GAAGAA", "AAGAAG", "AGAAGA", "GAAGAT", "GAAGAG", "GACGAC", "AAGGAA", "GAAGGA", "TGGATG", "TTAGGG", "TAGGTA", "GGGGTT", "GTAGGT", "TTAGGT", "GGTTGG", "GTTGGG"})
_W2B_CTX: dict[str, Any] = {}
def _load_yeast_dev_chrom(ch: str) -> tuple[int, np.ndarray, np.ndarray, np.ndarray]:
    if ch not in YEAST_DEV_SET: raise PermissionError(f"Non-DEV yeast chrom {ch}")
    with np.load(check_path_allowed(CACHE_DIR / f"yeast_dev_{ch}.npz"), allow_pickle=False) as z:
        n, seq, hm, dp = int(z["chrom_len"]), z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool), np.zeros(int(z["chrom_len"]))
        for rk in ("rep1", "rep2", "rep3"): pr, wr = z[f"{rk}_pos0"], z[f"{rk}_weight"]; np.add.at(dp, pr, np.rint(wr.astype(np.float64) / (float(np.min(wr[wr > 0])) if wr.size else 1.0)))
    return n, seq, hm, dp

def _proj10(sig: np.ndarray, bv: np.ndarray, nvw: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    return _solve_single_freq_hybrid(np.where(bv, sig, 0.0), bv, nvw, OMEGA_10P3, min_unmasked_bonds=96, detrend_degree=0, need_v_gain=False)

def additive_ww_ss_signal(enc: np.ndarray, bond_valid: np.ndarray | None = None) -> np.ndarray:
    x = _BASE_WS_LUT[np.minimum(np.asarray(enc, dtype=np.uint8), np.uint8(4))]
    return np.where(((enc[:-1] < 4) & (enc[1:] < 4)) if bond_valid is None else np.asarray(bond_valid, dtype=bool), 0.5 * (x[:-1] + x[1:]), 0.0)

def orthogonalize_16state_template(template_16: np.ndarray, freq_16: np.ndarray, *, symmetrize_rc_freq: bool = True) -> dict[str, Any]:
    t, p = np.asarray(template_16, dtype=np.float64).reshape(16), np.maximum(np.asarray(freq_16, dtype=np.float64).reshape(16), 0.0)
    if symmetrize_rc_freq: p = 0.5 * (p + p[RC_DINUC_PERM])
    p /= max(float(np.sum(p)), 1e-15); m = np.zeros((16, 7)); m[:, 0] = 1.0
    for d in range(16):
        if d // 4 < 3: m[d, 1 + d // 4] = 1.0
        if d % 4 < 3: m[d, 4 + d % 4] = 1.0
    sw = np.sqrt(p); r = t - m @ np.linalg.lstsq(m * sw[:, None], t * sw, rcond=None)[0]
    return {"residual_16": r, "max_abs_residual": float(np.max(np.abs(r))), "l2_norm": float(np.linalg.norm(r)), "training_orthogonality_max_err": float(np.max(np.abs(m.T @ (p * r)))), "rc_symmetry_max_err": float(np.max(np.abs(r - r[RC_DINUC_PERM]))), "design_rank": int(np.linalg.matrix_rank(m * sw[:, None]))}
def run_s22_additive_and_pairwise(yeast_chroms: tuple[str, ...]) -> dict[str, Any]:
    t0, d_idx = time.time(), np.arange(16, dtype=np.int16)
    lut16_err = float(np.max(np.abs(WW_SS_LUT[:16] - 0.5 * (_BASE_WS_LUT[d_idx // 4] + _BASE_WS_LUT[d_idx % 4]))))
    n_f, seq_f, hm_f, dp_f = _load_yeast_dev_chrom(yeast_chroms[0]); sl = slice(10_000, min(n_f, 42_000)); enc, hm = encode_dna_sequence(seq_f[sl]), hm_f[sl].copy(); hm[500:515] = hm[1_400:1_412] = True
    bi = (enc >= 4) | hm; bv = ~(bi[:-1] | bi[1:]); din = np.where(bv, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)
    w_lut, w_add = WW_SS_LUT[din], additive_ww_ss_signal(enc, bv); step_err = float(np.max(np.abs(w_lut - w_add)))
    csv = np.concatenate(([0], np.cumsum(bv, dtype=np.int32))); nvw = csv[CORE_BONDS:] - csv[:-CORE_BONDS]
    re_l, im_l, vc_l, _ = _proj10(w_lut, bv, nvw); re_a, im_a, _, _ = _proj10(w_add, bv, nvw); fld_l = project_sequence_field(seq_f[sl], hard_mask=hm)
    gls_err, proj_err = float(max(np.max(np.abs(re_l[vc_l] - re_a[vc_l])), np.max(np.abs(im_l[vc_l] - im_a[vc_l])))), float(max(np.max(np.abs(fld_l.re_z[vc_l] - re_a[vc_l])), np.max(np.abs(fld_l.im_z[vc_l] - im_a[vc_l]))))
    zs_m, zb_m = PrefixSum3x3TrigGLS(omega=OMEGA_10P3).solve_window(w_lut[464:610], bv[464:610])[0], PrefixSum3x3TrigGLS(np.arange(-73, 74, dtype=np.float64), omega=OMEGA_10P3).solve_window(_BASE_WS_LUT[enc[464:611]], ~bi[464:611])[0]
    kern = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP); nz0 = np.flatnonzero(dp_f[sl] > 0.0)
    tb_l = build_tiles_from_chrom_field(yeast_chroms[0], fld_l, nz0, dp_f[sl][nz0], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=10.0, kernel=kern); ek0 = tb_l.starts_bp[:, None] + np.arange(-HALO_BP, TILE_BP + HALO_BP)[None, :]
    tb_a = TileBatch(chroms=tb_l.chroms, starts_bp=tb_l.starts_bp, ends_bp=tb_l.ends_bp, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=tb_l.counts_y, X_B_ext=tb_l.X_B_ext, re_z_ext=re_a[ek0], im_z_ext=im_a[ek0], exposure_ext=tb_l.exposure_ext, block_ids=tb_l.block_ids)
    fr0 = fit_conditional_model(tb_l, kern, "R_pure", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1); pr_l, pr_a = forward_tile_log_probs(fr0, tb_l, "R_pure", kern), forward_tile_log_probs(fr0, tb_a, "R_pure", kern)
    prob_err, ll_err = float(np.max(np.abs(pr_l.probs_y - pr_a.probs_y))), float(np.max(np.abs(pr_l.tile_ll_nats - pr_a.tile_ll_nats)))
    eval_chs, tbs_b, tbs_la, din_t = yeast_chroms[: min(3, len(yeast_chroms))], [], [], []
    for ch in eval_chs:
        nc, sc, hmc, dp = _load_yeast_dev_chrom(ch); ec = encode_dna_sequence(sc); bic = (ec >= 4) | hmc; bvc = ~(bic[:-1] | bic[1:])
        dc = np.where(bvc, ec[:-1].astype(np.int16) * 4 + ec[1:].astype(np.int16), 16); csvc = np.concatenate(([0], np.cumsum(bvc, dtype=np.int32))); nvwc = csvc[CORE_BONDS:] - csvc[:-CORE_BONDS]
        tb0 = build_tiles_from_chrom_field(ch, project_sequence_field(sc, hard_mask=hmc), np.flatnonzero(dp > 0.0), dp[dp > 0.0], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=20.0, kernel=kern)
        if tb0 is None: continue
        if tb0.n_tiles > 300: tb0 = tb0.subset(np.linspace(0, tb0.n_tiles - 1, 300, dtype=np.int64))
        ek = tb0.starts_bp[:, None] + np.arange(-HALO_BP, TILE_BP + HALO_BP)[None, :]; _, im_ry, _, _ = _proj10(0.5 * (_BASE_RY_LUT[ec][:-1] + _BASE_RY_LUT[ec][1:]), bvc, nvwc); _, im_mk, _, _ = _proj10(0.5 * (_BASE_MK_LUT[ec][:-1] + _BASE_MK_LUT[ec][1:]), bvc, nvwc)
        re16, im16 = np.empty((16, tb0.n_tiles, tb0.l_ext)), np.empty((16, tb0.n_tiles, tb0.l_ext))
        for d in range(16): rd, id_, _, _ = _proj10((dc == d).astype(np.float64), bvc, nvwc); re16[d], im16[d] = rd[ek], id_[ek]
        tbs_b.append((tb0, re16, im16)); tbs_la.append(np.concatenate([tb0.X_B_ext, (-tb0.re_z_ext)[:, :, None], im_ry[ek][:, :, None], im_mk[ek][:, :, None], np.hypot(tb0.re_z_ext, tb0.im_z_ext)[:, :, None]], axis=2)); din_t.append(np.vstack([np.bincount(dc[s : s + TILE_BP][bvc[s : s + TILE_BP]], minlength=16) for s in tb0.starts_bp.tolist()]).astype(np.float64))
    tb_all, xb_la, re16_a, im16_a, cnt16_a = TileBatch.concat([x[0] for x in tbs_b]), np.concatenate(tbs_la, axis=0), np.concatenate([x[1] for x in tbs_b], axis=1), np.concatenate([x[2] for x in tbs_b], axis=1), np.vstack(din_t)
    ll_b0, ll_p0, ll_la0, ll_pla = (np.zeros(tb_all.n_tiles) for _ in range(4)); foe, frc = [], []
    for tr_i, te_i in build_buffered_block_folds(tb_all, n_folds=5, buffer_bp=(20_000 if len(yeast_chroms) == 1 else 100_000)):
        ota = orthogonalize_16state_template(TA_AT_LUT[:16], np.sum(cnt16_a[tr_i], axis=0)); r16 = ota["residual_16"]; foe.append(ota["training_orthogonality_max_err"]); frc.append(ota["rc_symmetry_max_err"]); rpa, ipa = np.tensordot(r16, re16_a, axes=(0, 0)), np.tensordot(r16, im16_a, axes=(0, 0))
        for xbm, ob, or_ in ((tb_all.X_B_ext, ll_b0, ll_p0), (xb_la, ll_la0, ll_pla)):
            tc = TileBatch(chroms=tb_all.chroms, starts_bp=tb_all.starts_bp, ends_bp=tb_all.ends_bp, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=tb_all.counts_y, X_B_ext=xbm, re_z_ext=rpa, im_z_ext=ipa, exposure_ext=tb_all.exposure_ext, block_ids=tb_all.block_ids)
            fb = fit_conditional_model(tc.subset(tr_i), kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1); fr = fit_conditional_model(tc.subset(tr_i), kern, "R_2df", warm_start_B=fb, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1); ob[te_i], or_[te_i] = forward_tile_log_probs(fb, tc.subset(te_i), "B", kern).tile_ll_nats, forward_tile_log_probs(fr, tc.subset(te_i), "R_2df", kern).tile_ll_nats
    oww, ota_a = orthogonalize_16state_template(WW_SS_LUT[:16], np.sum(cnt16_a, axis=0)), orthogonalize_16state_template(TA_AT_LUT[:16], np.sum(cnt16_a, axis=0)); mb, seb, _ = _block_ratio_influence(ll_p0 - ll_b0, tb_all.tile_totals, tb_all.block_ids); mla, sela, _ = _block_ratio_influence(ll_pla - ll_la0, tb_all.tile_totals, tb_all.block_ids)
    return {"additive_ww_ss_parity": {"lut16_max_err": lut16_err, "real_dev_step_max_err": step_err, "masked_gls_max_err": gls_err, "field_projector_max_err": proj_err, "forward_probs_max_err": prob_err, "forward_tile_ll_max_err": ll_err, "all_below_1e_13": bool(max(lut16_err, step_err, gls_err, proj_err, prob_err, ll_err) < 1e-13), "ideal_cos_pi_f0_vs_masked_step_gap": float(abs(zs_m - math.cos(math.pi / 10.3) * zb_m))}, "pairwise_16state_orthogonality": {"ww_ss_pairwise_residual_max_abs": oww["max_abs_residual"], "ww_ss_is_purely_additive": bool(oww["max_abs_residual"] < 1e-13), "ta_at_template": {"max_abs_residual": ota_a["max_abs_residual"], "l2_norm": ota_a["l2_norm"], "max_fold_training_orth_err": float(max(foe)), "max_fold_rc_sym_err": float(max(frc)), "design_rank": ota_a["design_rank"], "residual_16": [round(float(v), 6) for v in ota_a["residual_16"]]}, "yeast_dev_oof_ta_at_residual": {"chroms": list(eval_chs), "n_tiles": tb_all.n_tiles, "over_12term_cubic_B": {"per_dyad_delta_ll": mb, "block_se": seb, "z": mb / max(seb, 1e-15)}, "over_link_additive_plus_12term_cubic": {"per_dyad_delta_ll": mla, "block_se": sela, "z": mla / max(sela, 1e-15)}}}, "elapsed_s": round(time.time() - t0, 2)}
# ---------------- §2.5 Like-for-Like Wave-2 C1 Spectrum & Quadrature Parity ----------------
def compute_like_for_like_c1_spectrum(w_obs: np.ndarray, v_obs: np.ndarray, d_sham_mean: np.ndarray, blks: np.ndarray, u_grid: np.ndarray, *, periods_bp: np.ndarray = DEFAULT_91_PERIODS_BP, target_period_bp: float = 10.30, fixed_c_net_10p3: np.ndarray | None = None, n_boot: int = 200, seed: int = 20270501, junction_kind: str = "3ss", null_envelope_by_period: dict[str, Any] | None = None) -> dict[str, Any]:
    p_obs, q_obs = w_obs / np.maximum(np.sum(w_obs, axis=1, keepdims=True), 1e-12), v_obs / np.maximum(np.sum(v_obs, axis=1, keepdims=True), 1.0)
    d_obs, d_net = p_obs - q_obs, (p_obs - q_obs) - d_sham_mean
    eg, et = np.exp(1j * (2.0 * math.pi / periods_bp)[:, None] * u_grid[None, :]), np.exp(1j * (2.0 * math.pi / float(target_period_bp)) * u_grid)
    c_raw_m, c_adj_m, c_sh_m, c_net_m = p_obs @ eg.T, d_obs @ eg.T, d_sham_mean @ eg.T, d_net @ eg.T
    m_raw, m_adj, m_sh, m_net = np.mean(c_raw_m, axis=0), np.mean(c_adj_m, axis=0), np.mean(c_sh_m, axis=0), np.mean(c_net_m, axis=0)
    amp_raw, amp_adj, amp_sh, amp_net = np.abs(m_raw), np.abs(m_adj), np.abs(m_sh), np.abs(m_net)
    ht_net, ht_adj, ht_sh = block_hotelling_t2_test(d_net @ et, block_ids=blks), block_hotelling_t2_test(d_obs @ et, block_ids=blks), block_hotelling_t2_test(d_sham_mean @ et, block_ids=blks)
    tost = berger_iut_disk_tost(ht_net["mean_re_im"], ht_net["block_cov_2x2"], delta_eq=0.025, df=float(ht_net["n_blocks"] - 1))
    mt = complex(float(ht_net["mean_re_im"][0]), float(ht_net["mean_re_im"][1])); amp_t = float(abs(mt))
    eq_sig = float(math.sqrt(max(0.0, -2.0 * math.log(max(min(amp_t, 1.0), 1e-12)))) / (2.0 * math.pi / float(target_period_bp)))
    cb_in = mt * complex(math.cos(OMEGA_10P3 * 0.5), math.sin(OMEGA_10P3 * 0.5)); cb_tx = cb_in.conjugate() if junction_kind == "5ss" else cb_in
    idx10 = int(np.argmin(np.abs(periods_bp - float(target_period_bp))))
    g_re, g_im = float(abs(m_net[idx10].real - mt.real)), float(abs(m_net[idx10].imag - mt.imag))
    m_fix = complex(np.mean(fixed_c_net_10p3)) if fixed_c_net_10p3 is not None else mt
    f_re, f_im = float(abs(m_fix.real - mt.real)), float(abs(m_fix.imag - mt.imag))
    ub, ib = np.unique(blks, return_inverse=True); nb = int(ub.size); bc = np.bincount(ib, minlength=nb).astype(np.float64)
    bre, bim = np.zeros((nb, periods_bp.size)), np.zeros((nb, periods_bp.size)); np.add.at(bre, ib, c_net_m.real); np.add.at(bim, ib, c_net_m.imag)
    wts = np.random.default_rng(int(seed)).multinomial(nb, np.full(nb, 1.0 / nb), size=int(n_boot)).astype(np.float64)
    ab = np.hypot((wts @ bre) / np.maximum(wts @ bc, 1.0)[:, None], (wts @ bim) / np.maximum(wts @ bc, 1.0)[:, None])
    rm = (periods_bp < 9.5) | (periods_bp > 11.2); rd = ab[:, idx10] - np.max(ab[:, rm], axis=1); pkp, pki = periods_bp[np.argmax(ab, axis=1)], int(np.argmax(amp_net))
    return {"n_exons": int(w_obs.shape[0]), "n_blocks": nb, "target_period_bp": float(target_period_bp), "target_10p3_net": {"mean_re": mt.real, "mean_im": mt.imag, "resultant_C": amp_t, "phase_u_base_rad": float(math.atan2(mt.imag, mt.real)), "phase_u_bond_inward_rad": float(math.atan2(cb_in.imag, cb_in.real)), "phase_u_bond_tx_rad": float(math.atan2(cb_tx.imag, cb_tx.real)), "hotelling_t2": float(ht_net["t2_stat"]), "p_value": float(ht_net["p_value"]), "equivalent_gaussian_attenuation_scale_bp": eq_sig, "disk_tost_0p025": {"delta_eq": tost.delta_eq, "p_tost": tost.p_tost, "equivalent_below_0p025": tost.equivalent_below_delta, "r_upper_95": tost.r_upper_95, "mde_80": tost.mde_80}}, "target_10p3_support_adjusted": {"mean_re": float(ht_adj["mean_re_im"][0]), "mean_im": float(ht_adj["mean_re_im"][1]), "resultant_C": float(np.linalg.norm(ht_adj["mean_re_im"])), "p_value": float(ht_adj["p_value"])}, "target_10p3_sham": {"mean_re": float(ht_sh["mean_re_im"][0]), "mean_im": float(ht_sh["mean_re_im"][1]), "resultant_C": float(np.linalg.norm(ht_sh["mean_re_im"])), "p_value": float(ht_sh["p_value"])}, "fixed_vs_scan_quadrature_parity": {"fixed_vs_explicit_target_re_err": f_re, "fixed_vs_explicit_target_im_err": f_im, "grid_10p3_re_err": g_re, "grid_10p3_im_err": g_im, "parity_pass_1e_12": bool(max(f_re, f_im, g_re, g_im) < 1e-12)}, "period_scan_91": {"periods_bp": [round(float(p), 4) for p in periods_bp], "raw_resultant_by_period": [round(float(a), 6) for a in amp_raw], "support_adjusted_resultant_by_period": [round(float(a), 6) for a in amp_adj], "sham_resultant_by_period": [round(float(a), 6) for a in amp_sh], "sham_subtracted_resultant_by_period": [round(float(a), 6) for a in amp_net], "sham_subtracted_re_by_period": [round(float(v), 6) for v in m_net.real], "sham_subtracted_im_by_period": [round(float(v), 6) for v in m_net.imag], "boot_ci95_lo": [round(float(v), 6) for v in np.quantile(ab, 0.025, axis=0)], "boot_ci95_hi": [round(float(v), 6) for v in np.quantile(ab, 0.975, axis=0)], "peak_period_bp": float(periods_bp[pki]), "peak_resultant": float(amp_net[pki]), "simultaneous_rival_contrast_10p3_minus_max_offband": {"point": float(amp_net[idx10] - np.max(amp_net[rm])), "boot_mean": float(np.mean(rd)), "boot_ci95": [float(np.quantile(rd, 0.025)), float(np.quantile(rd, 0.975))], "prob_positive": float(np.mean(rd > 0.0)), "prob_peak_in_10p0_10p6": float(np.mean((pkp >= 10.0) & (pkp <= 10.6)))}, "multi_shift_null_envelope": null_envelope_by_period}}
def run_s25_c1_like_for_like(human_chroms: tuple[str, ...], mane_rows: list[tuple[str, int, int, int, int]], smoke: bool) -> dict[str, Any]:
    t0, by_ch = time.time(), defaultdict(list)
    for ch, s0, e0, ss, fr in mane_rows:
        if ch in HUMAN_DEV_SET: by_ch[ch].append((s0, e0, ss, fr))
    u_g = np.arange(15, 136, dtype=np.float64); u_i = u_g.astype(np.int64); e10 = np.exp(1j * OMEGA_10P3 * u_g)
    n_sh = 10 if smoke else 20; sh_bps = [100_000 + 50_000 * s for s in range(n_sh)]; eg = np.exp(1j * (2.0 * math.pi / DEFAULT_91_PERIODS_BP)[:, None] * u_g[None, :])
    keys = ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M"); st: dict[str, dict[str, list[Any]]] = {k: {fk: [] for fk in ("w", "v", "d_nc", "d_co", "f_nc", "f_co", "b")} for k in keys}
    sh_s, sh_c = {k: np.zeros((n_sh, DEFAULT_91_PERIODS_BP.size), dtype=np.complex128) for k in keys}, {k: np.zeros(n_sh, dtype=np.int64) for k in keys}
    rng, ha = np.random.default_rng(20270401), np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False)
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET or ch not in by_ch: continue
        with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
            n, seq, hm = int(z["chrom_len"]), z["seq_ascii"], np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool)
            gpad = np.unpackbits(ha[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool); d_ns = np.zeros(n, dtype=np.float32); np.add.at(d_ns, z["rep1_pos0"], z["rep1_weight"]); np.add.at(d_ns, z["rep2_pos0"], z["rep2_weight"])
        m1p, m1w, m2p, m2w = _load_mitotic_chrom(ch); d_m = np.zeros(n, dtype=np.float32); np.add.at(d_m, m1p, m1w); np.add.at(d_m, m2p, m2w)
        sp = np.flatnonzero((~hm) & (~gpad)); sp = sp[(sp >= 300) & (sp < n - 300)]; spool = sp[:: max(1, sp.size // 40_000)] if sp.size > 40_000 else sp
        is_gc = (seq == ord("C")) | (seq == ord("G")); cpool: list[dict[str, Any]] = []; cfr: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for s0, e0, ss, fr in by_ch[ch]:
            if s0 < 200 or e0 + 200 >= n or (e0 - s0) < 160: continue
            o0 = max(s0 + 15, min(e0 - 136, (s0 + e0) // 2 - 60)); cu = (o0 + u_i - 15) if ss == 1 else ((o0 + 120) - (u_i - 15)); cv = (~hm[cu]).astype(np.float64); svc = float(np.sum(cv))
            if svc < 60.0: continue
            cwn, cwm = d_ns[cu].astype(np.float64) * cv, d_m[cu].astype(np.float64) * cv
            rec = {"pos": s0, "gc": float(np.mean(is_gc[cu])), "sup": svc, "NS": float(np.sum(cwn)), "M": float(np.sum(cwm)), "d_NS": (cwn / max(float(np.sum(cwn)), 1e-12)) - (cv / svc), "d_M": (cwm / max(float(np.sum(cwm)), 1e-12)) - (cv / svc)}
            cpool.append(rec); cfr[int(fr)].append(rec)
        for s0, e0, ss, fr in by_ch[ch]:
            if s0 < 200 or e0 + 200 >= n: continue
            u3i, u5i = (s0 + u_i, (e0 - 1) - u_i) if ss == 1 else ((e0 - 1) - u_i, s0 + u_i); sh_a = spool[rng.integers(0, max(1, spool.size), size=5)] if spool.size >= 5 else np.array([max(200, s0 - 10_000)]); cc = cfr.get(fr, cpool)
            for bl, ui in (("3ss", u3i), ("5ss", u5i)):
                vr = (~hm[ui]).astype(np.float64); svr = float(np.sum(vr))
                if svr < 60.0: continue
                gce, csup = float(np.mean(is_gc[ui])), complex(np.dot(vr, e10) / svr)
                for sl, da in (("NS", d_ns), ("M", d_m)):
                    wr = da[ui].astype(np.float64) * vr; swr = float(np.sum(wr))
                    if swr < 1.0: continue
                    cadj = complex(np.dot(wr, e10) / swr) - csup
                    dncl = [(sw / ssw) - (sv / ssv) for sha in sh_a.tolist() for su in (sha + u_i,) for sv in ((~hm[su]).astype(np.float64),) for ssv in (float(np.sum(sv)),) if ssv >= 60.0 for sw in (da[su].astype(np.float64) * sv,) for ssw in (float(np.sum(sw)),) if ssw >= 1.0]
                    dnc, cnc = (np.mean(dncl, axis=0) if dncl else np.zeros(u_g.size)), (complex(np.mean([complex(np.dot(x, e10)) for x in dncl])) if dncl else 0.0j)
                    fc = [r for r in cc if abs(r["pos"] - s0) >= 100_000 and r[sl] >= 1.0]
                    if len(fc) > 32: fc = [fc[int(j)] for j in rng.integers(0, len(fc), size=32)]
                    tc = sorted(fc, key=lambda r: abs(r["gc"] - gce) / 0.10 + abs(math.log1p(r[sl]) - math.log1p(swr)) / 0.7 + abs(r["sup"] - svr) / 20.0)[:5]
                    dco, cco = (np.mean([r[f"d_{sl}"] for r in tc], axis=0) if tc else np.zeros(u_g.size)), (complex(np.mean([complex(np.dot(r[f"d_{sl}"], e10)) for r in tc])) if tc else 0.0j)
                    sd = st[f"{bl}_{sl}"]; sd["w"].append(wr); sd["v"].append(vr); sd["d_nc"].append(dnc); sd["d_co"].append(dco); sd["f_nc"].append(cadj - cnc); sd["f_co"].append(cadj - cco); sd["b"].append(f"{ch}:{s0 // 100_000}")
                    for si, sb in enumerate(sh_bps):
                        nu = (ui + sb) % (n - 400) + 200; nv = (~hm[nu]).astype(np.float64); snv = float(np.sum(nv))
                        if snv >= 60.0 and (snw := float(np.sum(nw := da[nu].astype(np.float64) * nv))) >= 1.0: sh_s[f"{bl}_{sl}"][si] += ((nw / snw) - (nv / snv)) @ eg.T; sh_c[f"{bl}_{sl}"][si] += 1
    onc, oco = {}, {}
    for k in keys:
        sd = st[k]
        if len(sd["w"]) < 20: continue
        wm, vm, blks, na = np.asarray(sd["w"]), np.asarray(sd["v"]), np.asarray(sd["b"], dtype=object), np.abs(sh_s[k] / np.maximum(sh_c[k][:, None], 1))
        nenv = {"n_shifts": n_sh, "shift_bps": sh_bps, "null_median_by_period": [round(float(v), 6) for v in np.median(na, axis=0)], "null_p95_by_period": [round(float(v), 6) for v in np.quantile(na, 0.95, axis=0)], "null_max_by_period": [round(float(v), 6) for v in np.max(na, axis=0)]}
        onc[k] = compute_like_for_like_c1_spectrum(wm, vm, np.asarray(sd["d_nc"]), blks, u_g, fixed_c_net_10p3=np.asarray(sd["f_nc"]), junction_kind=k[:3], null_envelope_by_period=nenv)
        oco[k] = compute_like_for_like_c1_spectrum(wm, vm, np.asarray(sd["d_co"]), blks, u_g, fixed_c_net_10p3=np.asarray(sd["f_co"]), junction_kind=k[:3], null_envelope_by_period=nenv)
    return {"coordinate_convention": {"u_base_grid_bp": [15, 135], "u_bond_conversion": "u_bond = u_base + 0.5 (+0.5*omega = +0.305 rad at P=10.30 bp; modulus invariant)", "donor_5ss_orientation": "inward u_base at 5'ss reverses 5'->3' transcription direction (conjugates phase in tx orientation)", "attenuation_scale_note": "sqrt(-2 ln |C|)/omega is an equivalent Gaussian attenuation scale; locked fraction, intrinsic concentration, and jitter cannot be separated from one modulus"}, "distal_noncoding_shams": onc, "matched_coding_shams": oco, "elapsed_s": round(time.time() - t0, 2)}
# ---------------- §2.3 Wave-2A Intact-Sequence Fit & C_AA / C_S3 Mixing & Null Audit ----------------
def analytical_caa_ww_ss_expectation(cds_enc: np.ndarray, frame_offset: int = 0) -> np.ndarray:
    enc = np.asarray(cds_enc, dtype=np.uint8); n = int(enc.size)
    if n < 2: return np.zeros(0, dtype=np.float64)
    bv, ex = (enc[:-1] < 4) & (enc[1:] < 4), _BASE_WS_LUT[np.minimum(enc, np.uint8(4))].copy()
    cods, by_aa, _ = _extract_codons_and_groups(enc, int(frame_offset), edge=0)
    for sl in by_aa.values():
        if len(sl) >= 2:
            m3 = np.mean(_CODON_BASE_WS[cods[sl]], axis=0)
            for s in sl: b = int(frame_offset) + 3 * s; ex[b], ex[b + 1], ex[b + 2] = m3[0], m3[1], m3[2]
    return np.where(bv, 0.5 * (ex[:-1] + ex[1:]), 0.0)
def _exhaustive_caa_and_s3_check(cds_enc: np.ndarray, fo: int = 0, max_st: int = 2_500) -> dict[str, Any]:
    enc = np.asarray(cds_enc, dtype=np.uint8); cods, _, n_cod = _extract_codons_and_groups(enc, fo, edge=0); use_c = 4
    for k in range(4, min(n_cod, 18) + 1):
        grp: dict[int, list[int]] = defaultdict(list)
        for s in range(k):
            if cods[s] >= 0 and int(_CODON_TO_AA[cods[s]]) < 20: grp[int(_CODON_TO_AA[cods[s]])].append(int(cods[s]))
        tot = math.prod(math.factorial(len(vs)) // math.prod(math.factorial(vs.count(u)) for u in set(vs)) for vs in grp.values())
        if tot <= max_st: use_c = k
        else: break
    sub = enc[: fo + 3 * use_c].copy(); scods, by_aa, _ = _extract_codons_and_groups(sub, fo, edge=0)
    act = [(sl, sorted(set(itertools.permutations(scods[sl].tolist())))) for sl in by_aa.values() if len(sl) >= 2 and len(set(scods[sl].tolist())) >= 2]
    bv = (sub[:-1] < 4) & (sub[1:] < 4); acc, n_st, buf = np.zeros(sub.size - 1), 0, sub.copy()
    for combo in (itertools.product(*(p for _, p in act)) if act else [()]):
        for (sl, _), perm in zip(act, combo):
            for s, cv in zip(sl, perm): buf[fo + 3 * s : fo + 3 * s + 3] = _CODON_BASES[cv]
        acc += WW_SS_LUT[np.where(bv, buf[:-1].astype(np.int16) * 4 + buf[1:].astype(np.int16), 16)]; n_st += 1
    mu_ex = np.where(bv, acc / float(max(n_st, 1)), 0.0)
    mu_ana, mc = analytical_caa_ww_ss_expectation(sub, fo), sample_synonymous_expectation_interval(sub, fo, ensemble="C_AA", n_draws=80, rng=202703)
    _, by_s3, _ = _extract_codons_and_groups(sub, fo, edge=(2 if use_c >= 8 else 1))
    pairs = [(sl[i], sl[j]) for sl in by_s3.values() for i in range(len(sl)) for j in range(i + 1, len(sl))]
    hs = fo + 3 * (use_c // 2); tbin = (int(np.sum((sub[fo:hs] == 1) | (sub[fo:hs] == 2))) // 3, *tuple(v // 2 for v in _span_cpg_pur6_list(sub.tolist(), 0, sub.size)))
    vis, q, s3_acc = {tuple(scods.tolist())}, deque([scods.tolist()]), np.zeros(sub.size - 1)
    while q and len(vis) < max_st:
        cur = q.popleft(); bc = sub.copy()
        for s, cv in enumerate(cur):
            if cv >= 0: bc[fo + 3 * s : fo + 3 * s + 3] = _CODON_BASES[cv]
        s3_acc += WW_SS_LUT[np.where(bv, bc[:-1].astype(np.int16) * 4 + bc[1:].astype(np.int16), 16)]
        for p, r in pairs:
            if cur[p] == cur[r]: continue
            nxt = cur.copy(); nxt[p], nxt[r] = cur[r], cur[p]; nt = tuple(nxt)
            if nt in vis: continue
            bn = bc.copy(); bn[fo + 3 * p : fo + 3 * p + 3], bn[fo + 3 * r : fo + 3 * r + 3] = _CODON_BASES[nxt[p]], _CODON_BASES[nxt[r]]
            if (int(np.sum((bn[fo:hs] == 1) | (bn[fo:hs] == 2))) // 3, *tuple(v // 2 for v in _span_cpg_pur6_list(bn.tolist(), 0, sub.size))) == tbin: vis.add(nt); q.append(nxt)
    s3_ex, (s3_mc, *_) = np.where(bv, s3_acc / float(len(vis)), 0.0), _run_s3_seq_chain(sub, fo, 200, 120, 4, (0, 0, 0), np.random.default_rng(202703))
    return {"n_codons": int(use_c), "n_caa_states": n_st, "caa_max_err_analytical_vs_exact": float(np.max(np.abs(mu_ana - mu_ex))), "caa_mc80_rmse_vs_exact": float(math.sqrt(float(np.mean((mc["mu_prot"] - mu_ex) ** 2)))), "n_s3_bfs_states": len(vis), "s3_mcmc_rmse_vs_exact_bfs": float(math.sqrt(float(np.mean((s3_mc - s3_ex) ** 2))))}
def _eval_three_way_arm_a(batch: DecompTileBatch, kern: AssayKernel, buf_bp: int) -> dict[str, Any]:
    folds = build_buffered_block_folds(batch.to_tile_batch_for_folds(), n_folds=5, buffer_bp=buf_bp)
    ll_b, ll_c, ll_i, ll_f = (np.zeros(batch.n_tiles) for _ in range(4)); bi_l, bc_l, bs_l = [], [], []
    b_int = DecompTileBatch(chroms=batch.chroms, starts_bp=batch.starts_bp, tile_bp=batch.tile_bp, halo_bp=batch.halo_bp, counts_y=batch.counts_y, X_B_ext=batch.X_B_ext, re_prot_ext=batch.re_prot_ext + batch.re_syn_ext, im_prot_ext=batch.im_prot_ext + batch.im_syn_ext, re_syn_ext=np.zeros_like(batch.re_syn_ext), im_syn_ext=np.zeros_like(batch.im_syn_ext), exposure_ext=batch.exposure_ext, block_ids=batch.block_ids, strata=batch.strata)
    for tr_i, te_i in folds:
        tr_b, te_b, tr_in, te_in = batch.subset(tr_i), batch.subset(te_i), b_int.subset(tr_i), b_int.subset(te_i)
        fb = fit_decomp_model(tr_b, kern, "B", n_joint_steps=3); sb_tr, sb_te = _compute_s_b_fixed(tr_b, fb["theta"], fb["mean_b"], fb["sd_b"]), _compute_s_b_fixed(te_b, fb["theta"], fb["mean_b"], fb["sd_b"])
        _, ll_b[te_i], _ = forward_decomp_tile_log_probs(fb["theta"], te_b, "B", kern, fb["mean_b"], fb["sd_b"])
        fc = fit_decomp_model(tr_b, kern, "R_prot", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, n_rot_steps=4); _, ll_c[te_i], _ = forward_decomp_tile_log_probs(fc["theta"][batch.p_B :], te_b, "R_prot", kern, fc["mean_b"], fc["sd_b"], s_b_fixed=sb_te)
        fi = fit_decomp_model(tr_in, kern, "R_prot", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, n_rot_steps=4); _, ll_i[te_i], _ = forward_decomp_tile_log_probs(fi["theta"][batch.p_B :], te_in, "R_prot", kern, fi["mean_b"], fi["sd_b"], s_b_fixed=sb_te)
        ff = fit_decomp_model(tr_b, kern, "R_prot_syn_1df", warm_theta_b=fb["theta"], mean_b=fb["mean_b"], sd_b=fb["sd_b"], s_b_fixed=sb_tr, warm_beta_prot=float(fc["theta"][batch.p_B]), n_rot_steps=4); _, ll_f[te_i], _ = forward_decomp_tile_log_probs(ff["theta"][batch.p_B :], te_b, "R_prot_syn_1df", kern, ff["mean_b"], ff["sd_b"], s_b_fixed=sb_te)
        bi_l.append(float(fi["theta"][batch.p_B])); bc_l.append(float(ff["theta"][batch.p_B])); bs_l.append(float(ff["theta"][batch.p_B + 1]))
    return {"n_tiles": batch.n_tiles, "total_dyads": batch.total_dyads, "mean_fold_beta_intact": float(np.mean(bi_l)), "mean_fold_beta_constraint": float(np.mean(bc_l)), "mean_fold_beta_syn": float(np.mean(bs_l)), "oof_constraint_over_B": _block_oof_stats(batch, ll_c, ll_b), "oof_intact_over_B": _block_oof_stats(batch, ll_i, ll_b), "oof_free_over_B": _block_oof_stats(batch, ll_f, ll_b), "oof_intact_over_constraint": _block_oof_stats(batch, ll_i, ll_c), "oof_free_over_intact": _block_oof_stats(batch, ll_f, ll_i), "oof_free_over_constraint": _block_oof_stats(batch, ll_f, ll_c)}
def _run_s3_seq_chain(enc0: np.ndarray, fo: int, n_burn: int, n_save: int, thin: int, shift: tuple[int, int, int], rng: np.random.Generator, frozen_codons: set[int] | None = None, init_enc: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int]:
    enc_cur, n = (enc0.copy() if init_enc is None else init_enc.copy()), int(enc0.size)
    bv = (enc0[:-1] < 4) & (enc0[1:] < 4); w_cur = WW_SS_LUT[np.where(bv, enc_cur[:-1].astype(np.int16) * 4 + enc_cur[1:].astype(np.int16), 16)]
    cods0, by_aa, n_cod = _extract_codons_and_groups(enc_cur, fo, edge=(2 if ((n - fo) // 3) >= 8 else 1))
    if frozen_codons: by_aa = {aa: [s for s in sl if s not in frozen_codons] for aa, sl in by_aa.items()}
    act_aa = [sl for sl in by_aa.values() if len(sl) >= 2 and len({int(cods0[s]) for s in sl}) >= 2]
    pairs = [(sl[i], sl[j]) for sl in act_aa for i in range(len(sl)) for j in range(i + 1, len(sl))]
    if not pairs: return w_cur.copy(), enc_cur, np.zeros((max(1, n_save), 2)), 0, 0
    hs, (s_gc, s_cpg, s_pur), n_mob = fo + 3 * (n_cod // 2), shift, sum(len(sl) for sl in act_aa)
    gc_h, (cpg_c, pur_c) = int(np.sum(((enc_cur[fo:hs] == 1) | (enc_cur[fo:hs] == 2)) & (enc_cur[fo:hs] < 4))), _span_cpg_pur6_list(enc_cur.tolist(), 0, n)
    t_bin, bl, cods, vs_l, c_gc_l, c_b_l, ww_l = ((gc_h + s_gc) // 3, (cpg_c + s_cpg) // 2, (pur_c + s_pur) // 2), enc_cur.tolist(), cods0.tolist(), bv.tolist(), _CODON_GC.tolist(), _CODON_BASES.tolist(), WW_SS_LUT.tolist()
    acc_w, n_acc, n_sv, mid, p0, tr_z = np.zeros(n - 1), 0, 0, max(CORE_HALF_SPAN_BP, min(n - CORE_HALF_SPAN_BP - 1, n // 2)), PrefixSum3x3TrigGLS(omega=OMEGA_10P3).p0_unmasked, np.zeros((max(1, n_save), 2))
    for step_i, pi in enumerate(rng.integers(0, len(pairs), size=n_burn + n_save * thin).tolist(), start=1):
        ps, qs = pairs[pi]; cp, cq = cods[ps], cods[qs]
        if cp != cq:
            bp, bq = fo + 3 * ps, fo + 3 * qs; d_gc = 0 if ((bp < hs) == (bq < hs)) else ((c_gc_l[cq] - c_gc_l[cp]) if bp < hs else (c_gc_l[cp] - c_gc_l[cq]))
            spans = ((max(0, bp - 5), min(n, bp + 8)), (max(0, bq - 5), min(n, bq + 8))) if (bq - bp >= 9) else ((max(0, bp - 5), min(n, bq + 8)),)
            old = [_span_cpg_pur6_list(bl, l0, h0) for l0, h0 in spans]; bl[bp : bp + 3], bl[bq : bq + 3] = c_b_l[cq], c_b_l[cp]; new = [_span_cpg_pur6_list(bl, l0, h0) for l0, h0 in spans]
            ncpg, npur, ngc = cpg_c + sum(a - b for (b, _), (a, _) in zip(old, new)), pur_c + sum(a - b for (_, b), (_, a) in zip(old, new)), gc_h + d_gc
            if ((ngc + s_gc) // 3, (ncpg + s_cpg) // 2, (npur + s_pur) // 2) == t_bin:
                cods[ps], cods[qs], gc_h, cpg_c, pur_c, n_acc = cq, cp, ngc, ncpg, npur, n_acc + 1
                for bloc in (bp, bq):
                    for st in range(max(0, bloc - 1), min(n - 1, bloc + 3)):
                        if vs_l[st]: w_cur[st] = ww_l[bl[st] * 4 + bl[st + 1]]
            else: bl[bp : bp + 3], bl[bq : bq + 3] = c_b_l[cp], c_b_l[cq]
        if step_i > n_burn and ((step_i - n_burn) % thin == 0) and n_sv < n_save:
            acc_w += w_cur
            if n >= CORE_FOOTPRINT_BP: sl_w = w_cur[mid - CORE_HALF_SPAN_BP : mid + CORE_HALF_SPAN_BP]; tr_z[n_sv, 0], tr_z[n_sv, 1] = float(sl_w @ p0.real), float(sl_w @ p0.imag)
            n_sv += 1
    return acc_w / float(max(n_sv, 1)), np.asarray(bl, dtype=np.uint8), tr_z[: max(1, n_sv)], n_acc, n_mob

def _ess_1d(x: np.ndarray) -> float:
    xc = np.asarray(x, dtype=np.float64) - float(np.mean(x)); v, n = float(np.dot(xc, xc)), xc.size
    if n < 6 or v < 1e-18: return float(n)
    tau = 0.0
    for lag in range(1, min(n // 2, 25)):
        rho = float(np.dot(xc[:-lag], xc[lag:]) / v)
        if rho <= 0.0: break
        tau += 2.0 * rho
    return float(n / (1.0 + tau))

def _ese_ess_frozen_codons(enc: np.ndarray, fo: int) -> set[int]:
    txt = np.frombuffer(b"ACGTN", dtype=np.uint8)[np.minimum(enc, np.uint8(4))].tobytes().decode("ascii")
    return {(b - fo) // 3 for i in range(max(0, len(txt) - 5)) if txt[i : i + 6] in _KNOWN_ESE_ESS_HEX for b in range(i, i + 6) if b >= fo}
def _yeast_indep_null_worker(args: tuple[str, int, int]) -> dict[str, Any]:
    ch, blk_bp, burn_mult = args; n, seq, hm, dp = _load_yeast_dev_chrom(ch); ya = np.load(check_path_allowed(CACHE_DIR / "yeast_dev_eval_annot.npz"), allow_pickle=False)
    enc = encode_dna_sequence(seq); bv = ~(((enc >= 4) | hm)[:-1] | ((enc >= 4) | hm)[1:])
    w_obs = WW_SS_LUT[np.where(bv, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)]
    mu_ana, mu_c1, mu_c3, w_ps, seq_ps, cds_m = w_obs.copy(), w_obs.copy(), w_obs.copy(), w_obs.copy(), enc.copy(), np.zeros(n, dtype=bool)
    sel = ya["cds_chrom"] == ch; ivs = [(int(s), int(e), int(st), int(ph)) for s, e, st, ph in zip(ya["cds_start0"][sel], ya["cds_end0"][sel], ya["cds_strand"][sel], ya["cds_phase"][sel])]
    rng = np.random.default_rng(20270800 + (abs(hash(ch)) % 10_000))
    for ii in select_nonoverlapping_intervals(np.asarray([x[0] for x in ivs], dtype=np.int64), np.asarray([x[1] for x in ivs], dtype=np.int64)).tolist():
        s0, e0, st, ph = ivs[ii]
        if e0 - s0 < 18 or st not in (1, -1) or ph not in (0, 1, 2): continue
        cds_m[s0:e0] = True; sub = enc[s0:e0]; tx = sub if st == 1 else np.where(sub < 4, 3 - sub, 4).astype(np.uint8)[::-1]; bvs = bv[s0 : e0 - 1]
        ma = analytical_caa_ww_ss_expectation(tx, ph); mu_ana[s0 : e0 - 1] = np.where(bvs, ma if st == 1 else ma[::-1], 0.0)
        nc = (tx.size - ph) // 3; eb, eth = max(120, burn_mult * nc), max(4, min(20, nc // 16))
        m1 = np.mean([_run_s3_seq_chain(tx, ph, eb, 10, eth, sh, rng)[0] for sh in _SHIFTS_MCMC_S3], axis=0)
        m3 = np.mean([_run_s3_seq_chain(tx, ph, eb, 10, eth, sh, rng)[0] for sh in _SHIFTS_MCMC_S3], axis=0)
        _, ep, _, _, _ = _run_s3_seq_chain(tx, ph, eb + 10 * eth, 1, 1, _SHIFTS_MCMC_S3[int(rng.integers(0, len(_SHIFTS_MCMC_S3)))], rng)
        seq_ps[s0:e0] = ep if st == 1 else np.where(ep < 4, 3 - ep, 4).astype(np.uint8)[::-1]
        wp = WW_SS_LUT[np.where((ep[:-1] < 4) & (ep[1:] < 4), ep[:-1].astype(np.int16) * 4 + ep[1:].astype(np.int16), 16)]
        for dst, arr in ((mu_c1, m1), (mu_c3, m3), (w_ps, wp)): dst[s0 : e0 - 1] = np.where(bvs, arr if st == 1 else arr[::-1], 0.0)
    csv = np.concatenate(([0], np.cumsum(bv, dtype=np.int32))); nvw = csv[CORE_BONDS:] - csv[:-CORE_BONDS]
    ro, io, vc, _ = _proj10(w_obs, bv, nvw); ra, ia, _, _ = _proj10(mu_ana, bv, nvw); rsa, isa, _, _ = _proj10(w_obs - mu_ana, bv, nvw)
    r1, i1, _, _ = _proj10(mu_c1, bv, nvw); r3, i3, _, _ = _proj10(mu_c3, bv, nvw); rso, iso, _, _ = _proj10(w_obs - mu_c1, bv, nvw); rsh, ish, _, _ = _proj10(w_ps - mu_c1, bv, nvw); rin, iin, _, _ = _proj10(w_ps - mu_c3, bv, nvw)
    fld_o, fld_p = project_sequence_field(seq, hard_mask=hm), project_sequence_field(seq_ps, hard_mask=hm)
    km, _ = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP).matrix_for_tile(TILE_BP, HALO_BP)
    starts = np.arange(max(HALO_BP, 74), n - 74 - HALO_BP - TILE_BP + 1, TILE_BP, dtype=np.int64); ek, ok = starts[:, None] + np.arange(-HALO_BP, TILE_BP + HALO_BP)[None, :], starts[:, None] + np.arange(TILE_BP)[None, :]
    exp_s = (fld_o.valid_center[ek] & cds_m[ek]).astype(np.float64); cy_s = np.where(cds_m[ok] & ((exp_s @ km.T) >= 1e-6), dp[ok], 0.0)
    kp = (np.sum(cy_s, axis=1) >= 20.0) & (np.sum(exp_s[:, HALO_BP : HALO_BP + TILE_BP] > 0.0, axis=1) >= 128)
    if not np.any(kp): return {}
    stk, ekk = starts[kp], ek[kp]; fu, inv = np.unique(ekk.ravel(), return_inverse=True)
    xb_o, xb_p = extract_12term_baseline_features(fld_o, fu)[inv].reshape(stk.size, TILE_BP + 2 * HALO_BP, 12), extract_12term_baseline_features(fld_p, fu)[inv].reshape(stk.size, TILE_BP + 2 * HALO_BP, 12)
    blks, ic = [f"{ch}:{int(a) // blk_bp}" for a in stk], vc & cds_m
    mk = lambda xb, rp, ip, rs, is_: DecompTileBatch(chroms=np.full(stk.size, ch, dtype=object), starts_bp=stk, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cy_s[kp], X_B_ext=xb, re_prot_ext=rp[ekk], im_prot_ext=ip[ekk], re_syn_ext=rs[ekk], im_syn_ext=is_[ekk], exposure_ext=exp_s[kp], block_ids=blks)
    vs = {"so2": float(np.sum(ro[ic] ** 2 + io[ic] ** 2)), "saa2": float(np.sum(rsa[ic] ** 2 + isa[ic] ** 2)), "ss32": float(np.sum(rso[ic] ** 2 + iso[ic] ** 2)), "ss3_deb": float(np.sum((ro[ic] - r1[ic]) * (ro[ic] - r3[ic]) + (io[ic] - i1[ic]) * (io[ic] - i3[ic]))), "ss3_mc": float(0.5 * np.sum((r1[ic] - r3[ic]) ** 2 + (i1[ic] - i3[ic]) ** 2)), "nc": int(np.sum(ic)), "sro": float(np.sum(ro[ic])), "sio": float(np.sum(io[ic])), "srs": float(np.sum(rso[ic])), "sis": float(np.sum(iso[ic]))}
    return {"aa": mk(xb_o, ra, ia, rsa, isa), "s3": mk(xb_o, r1, i1, rso, iso), "nsh": mk(xb_o, r1, i1, rsh, ish), "nin": mk(xb_o, r1, i1, rin, iin), "nfr": mk(xb_p, r1, i1, rin, iin), "vs": vs}
def run_s23_wave2a_tightening(yeast_chroms: tuple[str, ...], human_chroms: tuple[str, ...], smoke: bool, max_workers: int) -> dict[str, Any]:
    t0, mw, y_buf, h_buf = time.time(), min(6, max(1, int(max_workers))), (20_000 if smoke else 100_000), (50_000 if smoke else 100_000)
    kern_y, kern_h = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=TILE_BP, halo_bp=HALO_BP), AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP)
    ya = np.load(check_path_allowed(CACHE_DIR / "yeast_dev_eval_annot.npz"), allow_pickle=False); _, seq0_a, _, _ = _load_yeast_dev_chrom(yeast_chroms[0]); seq0 = encode_dna_sequence(seq0_a); sel0 = ya["cds_chrom"] == yeast_chroms[0]
    cds_l = [(seq0[int(s):int(e)] if int(st) == 1 else np.where(seq0[int(s):int(e)] < 4, 3 - seq0[int(s):int(e)], 4).astype(np.uint8)[::-1], int(ph), (int(e) - int(s)) // 3) for s, e, st, ph in zip(ya["cds_start0"][sel0], ya["cds_end0"][sel0], ya["cds_strand"][sel0], ya["cds_phase"][sel0]) if int(e) - int(s) >= 180]
    exh, mix_audit, rng_m = [_exhaustive_caa_and_s3_check(tx, ph) for tx, ph, _ in cds_l[:5]], {}, np.random.default_rng(20270901)
    for b_lbl, pred in (("short_lt150", lambda c: c < 150), ("med_150_400", lambda c: 150 <= c < 400), ("long_ge400", lambda c: c >= 400)):
        sub_c = [x for x in cds_l if pred(x[2])][: (4 if smoke else 8)]; mix_audit[b_lbl] = {}
        for cfg, uncap, mult in (("wave2_capped_1x", False, 3), ("uncapped_4x", True, 12), ("uncapped_12x", True, 36)):
            er, ei, rh, rms, cor, mf, ar, dc = [], [], [], [], [], [], [], 0
            for tx, ph, nc in sub_c:
                eb, eth, sh = (max(120, mult * nc) if uncap else max(24, min(1200, mult * nc))), max(4, min(20, nc // 16)), _SHIFTS_MCMC_S3[0]
                mA, eA, trA, aA, nm = _run_s3_seq_chain(tx, ph, eb, 24, eth, sh, rng_m); _, initB, _, _, _ = _run_s3_seq_chain(tx, ph, max(400, 12 * nc), 1, 1, sh, rng_m); mB, _, trB, _, _ = _run_s3_seq_chain(tx, ph, eb, 24, eth, sh, rng_m, init_enc=initB)
                dc += int(aA == 0); mf.append(nm / max(1, nc)); ar.append(aA / float(eb + 24 * eth)); er.append(_ess_1d(trA[:, 0])); ei.append(_ess_1d(trA[:, 1])); rms.append(float(math.sqrt(float(np.mean((mA - mB) ** 2)))))
                wv, bv2 = 0.5 * (float(np.var(trA[:, 0], ddof=1)) + float(np.var(trB[:, 0], ddof=1))), float(trA.shape[0]) * 0.5 * ((float(np.mean(trA[:, 0])) - float(np.mean(trB[:, 0]))) ** 2); rh.append(math.sqrt(((trA.shape[0] - 1.0) / trA.shape[0] * wv + bv2 / trA.shape[0]) / max(wv, 1e-18)))
                bv = (tx[:-1] < 4) & (tx[1:] < 4); d0, dA = WW_SS_LUT[np.where(bv, tx[:-1].astype(np.int16) * 4 + tx[1:].astype(np.int16), 16)] - mB, WW_SS_LUT[np.where(bv, eA[:-1].astype(np.int16) * 4 + eA[1:].astype(np.int16), 16)] - mB; cor.append(float(np.dot(d0, dA) / math.sqrt(max(float(np.dot(d0, d0) * np.dot(dA, dA)), 1e-18))))
            mix_audit[b_lbl][cfg] = {"n_cds": len(sub_c), "median_ess_re": float(np.median(er)) if er else 0.0, "median_ess_im": float(np.median(ei)) if ei else 0.0, "median_rhat_re": float(np.median(rh)) if rh else 1.0, "mean_between_chain_rms": float(np.mean(rms)) if rms else 0.0, "mean_corr_pseudo_vs_obs": float(np.mean(cor)) if cor else 0.0, "mean_mobile_codon_frac": float(np.mean(mf)) if mf else 0.0, "mean_acceptance_rate": float(np.mean(ar)) if ar else 0.0, "disconnected_count": dc}
    with cf.ProcessPoolExecutor(max_workers=mw, mp_context=mp.get_context("fork")) as pool: yp = [p for p in pool.map(_yeast_indep_null_worker, [(ch, y_buf, 12) for ch in yeast_chroms]) if p]
    yv = {k: sum(p["vs"][k] for p in yp) for k in yp[0]["vs"]}
    y3 = {"C_AA_analytical": _eval_three_way_arm_a(DecompTileBatch.concat([p["aa"] for p in yp]), kern_y, y_buf), "C_S3_long_uncapped": _eval_three_way_arm_a(DecompTileBatch.concat([p["s3"] for p in yp]), kern_y, y_buf)}
    ynull = {lbl: _eval_three_way_arm_a(DecompTileBatch.concat([p[k] for p in yp]), kern_y, y_buf)["oof_free_over_constraint"] for lbl, k in (("long_shared_mu_fixed_B", "nsh"), ("long_indep_mu_fixed_B", "nin"), ("long_indep_mu_full_recoding_B", "nfr"))}; del yp; gc.collect()
    with cf.ProcessPoolExecutor(max_workers=mw, mp_context=mp.get_context("fork")) as pool: hp_aa, hp_s3 = list(pool.map(_build_human_chrom_decomp_worker, [(ch, "C_AA", 80, smoke) for ch in human_chroms])), list(pool.map(_build_human_chrom_decomp_worker, [(ch, "C_S3", 80, smoke) for ch in human_chroms]))
    tb_haa, tb_hs3 = DecompTileBatch.concat([p["tb_strict"] for p in hp_aa if p["tb_strict"] is not None]), DecompTileBatch.concat([p["tb_strict"] for p in hp_s3 if p["tb_strict"] is not None])
    h_vaa, h_vs3 = float(np.sum(tb_haa.re_syn_ext ** 2 + tb_haa.im_syn_ext ** 2) / max(float(np.sum((tb_haa.re_prot_ext + tb_haa.re_syn_ext) ** 2 + (tb_haa.im_prot_ext + tb_haa.im_syn_ext) ** 2)), 1e-18)), float(np.sum(tb_hs3.re_syn_ext ** 2 + tb_hs3.im_syn_ext ** 2) / max(float(np.sum((tb_hs3.re_prot_ext + tb_hs3.re_syn_ext) ** 2 + (tb_hs3.im_prot_ext + tb_hs3.im_syn_ext) ** 2)), 1e-18))
    h3 = {"C_AA": _eval_three_way_arm_a(tb_haa, kern_h, h_buf), "C_S3": _eval_three_way_arm_a(tb_hs3, kern_h, h_buf)}; del hp_aa, hp_s3, tb_haa, tb_hs3; gc.collect()
    ese_chs, ha = (human_chroms[:1] if smoke else tuple(c for c in ("chr1", "chr19", "chr22") if c in human_chroms)), np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False)
    tot_ce, frz_ce, so2_e, ss2_e, ss2_b, ese_bs, rng_e, km_h = 0, 0, 0.0, 0.0, 0.0, [], np.random.default_rng(20270955), kern_h.matrix_for_tile(TILE_BP, HALO_BP)[0]
    for ch in ese_chs:
        if ch not in HUMAN_DEV_SET: raise PermissionError(f"Non-DEV human chrom {ch}")
        with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
            nc, sc, hmc = int(z["chrom_len"]), z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool); d_ns = np.zeros(nc, dtype=np.float32); np.add.at(d_ns, z["rep1_pos0"], z["rep1_weight"]); np.add.at(d_ns, z["rep2_pos0"], z["rep2_weight"])
        sel = np.flatnonzero((ha["exon_chrom"] == ch) & ((ha["exon_end0"] - ha["exon_start0"]) >= 160))
        for ei in sel[select_nonoverlapping_intervals(ha["exon_start0"][sel], ha["exon_end0"][sel])][: (80 if smoke else 260)].tolist():
            s0, e0, st, fr = int(ha["exon_start0"][ei]), int(ha["exon_end0"][ei]), int(ha["exon_strand"][ei]), int(ha["exon_frame"][ei]); lo, hi = max(0, s0 - 256), min(nc, e0 + 256); sub_s, sub_h = sc[lo:hi], hmc[lo:hi]; enc_s = encode_dna_sequence(sub_s)
            bvs = ~(((enc_s >= 4) | sub_h)[:-1] | ((enc_s >= 4) | sub_h)[1:]); w_o = WW_SS_LUT[np.where(bvs, enc_s[:-1].astype(np.int16) * 4 + enc_s[1:].astype(np.int16), 16)]; rs0, re0 = s0 - lo, e0 - lo; sub_ex = enc_s[rs0:re0]; tx = sub_ex if st == 1 else np.where(sub_ex < 4, 3 - sub_ex, 4).astype(np.uint8)[::-1]
            frz, n_c = _ese_ess_frozen_codons(tx, fr), (tx.size - fr) // 3; tot_ce += n_c; frz_ce += len(frz)
            m_f, m_s = np.mean([_run_s3_seq_chain(tx, fr, max(120, 6 * n_c), 10, 4, sh, rng_e, frozen_codons=frz)[0] for sh in _SHIFTS_MCMC_S3], axis=0), np.mean([_run_s3_seq_chain(tx, fr, max(120, 6 * n_c), 10, 4, sh, rng_e)[0] for sh in _SHIFTS_MCMC_S3], axis=0)
            mu_e, mu_s = w_o.copy(), w_o.copy(); mu_e[rs0 : re0 - 1], mu_s[rs0 : re0 - 1] = np.where(bvs[rs0 : re0 - 1], m_f if st == 1 else m_f[::-1], 0.0), np.where(bvs[rs0 : re0 - 1], m_s if st == 1 else m_s[::-1], 0.0)
            csv = np.concatenate(([0], np.cumsum(bvs, dtype=np.int32))); nvw = csv[CORE_BONDS:] - csv[:-CORE_BONDS]; ro, io, vc, _ = _proj10(w_o, bvs, nvw); re_e, im_e, _, _ = _proj10(w_o - mu_e, bvs, nvw); re_s, im_s, _, _ = _proj10(w_o - mu_s, bvs, nvw)
            cm = np.zeros(enc_s.size, dtype=bool); cm[rs0:re0] = True; ic = vc & cm; so2_e += float(np.sum(ro[ic] ** 2 + io[ic] ** 2)); ss2_e += float(np.sum(re_e[ic] ** 2 + im_e[ic] ** 2)); ss2_b += float(np.sum(re_s[ic] ** 2 + im_s[ic] ** 2))
            if (hi - lo) >= TILE_BP + 2 * HALO_BP + 150:
                a_r = max(HALO_BP + 74, min((hi - lo) - HALO_BP - TILE_BP - 74, (rs0 + re0) // 2 - TILE_BP // 2)); ek1, ok1 = a_r + np.arange(-HALO_BP, TILE_BP + HALO_BP), a_r + np.arange(TILE_BP); ex1 = (vc[ek1] & cm[ek1]).astype(np.float64); cy1 = np.where(cm[ok1] & ((ex1 @ km_h.T) >= 1e-6), d_ns[lo + ok1], 0.0)
                if float(np.sum(cy1)) >= 10.0 and float(np.sum(ex1[HALO_BP : HALO_BP + TILE_BP])) >= 64.0:
                    ese_bs.append(DecompTileBatch(chroms=[ch], starts_bp=np.array([lo + a_r]), tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cy1[None, :], X_B_ext=extract_12term_baseline_features(project_sequence_field(sub_s, hard_mask=sub_h), ek1)[None, :, :], re_prot_ext=(ro - re_e)[ek1][None, :], im_prot_ext=(io - im_e)[ek1][None, :], re_syn_ext=re_e[ek1][None, :], im_syn_ext=im_e[ek1][None, :], exposure_ext=ex1[None, :], block_ids=[f"{ch}:{(lo + a_r) // 100_000}"]))
    nc_y = max(1, int(yv["nc"])); vo_c, vs_c = (yv["so2"] / nc_y) - (yv["sro"] / nc_y) ** 2 - (yv["sio"] / nc_y) ** 2, (yv["ss32"] / nc_y) - (yv["srs"] / nc_y) ** 2 - (yv["sis"] / nc_y) ** 2
    vtab = [{"metric": "v_cond_coding_uncentered", "numerator": "sum_{d in CDS&valid} |Z_syn(d)|^2", "denominator": "sum_{d in CDS&valid} |z_obs(d)|^2", "support": "valid CDS centers", "centering": "none", "yeast_C_AA_exact": yv["saa2"] / max(yv["so2"], 1e-18), "yeast_C_S3_raw": yv["ss32"] / max(yv["so2"], 1e-18), "yeast_C_S3_mc_debiased": yv["ss3_deb"] / max(yv["so2"], 1e-18), "yeast_C_S3_mc_var_share": yv["ss3_mc"] / max(yv["so2"], 1e-18), "human_C_AA_tile": h_vaa, "human_C_S3_tile": h_vs3}, {"metric": "v_cond_coding_centered", "numerator": "Var(Re Z_syn)+Var(Im Z_syn)", "denominator": "Var(Re z_obs)+Var(Im z_obs)", "support": "valid CDS centers", "centering": "sample mean", "yeast_C_S3_raw": vs_c / max(vo_c, 1e-18)}, {"metric": "s3_share_of_unconstrained_aa", "numerator": "sum |Z_syn,S3|^2", "denominator": "sum |Z_syn,AA|^2", "support": "valid CDS centers", "centering": "none", "yeast_S3_debiased_over_AA": yv["ss3_deb"] / max(yv["saa2"], 1e-18), "yeast_S3_raw_over_AA": yv["ss32"] / max(yv["saa2"], 1e-18), "human_S3_over_AA": h_vs3 / max(h_vaa, 1e-18), "human_ESE_frozen_over_S3": ss2_e / max(ss2_b, 1e-18)}]
    return {"exhaustive_caa_and_s3_checks": exh, "yeast_3way_strict_cds": y3, "human_3way_strict_cds": h3, "yeast_c_s3_mixing_by_cds_length": mix_audit, "yeast_c_s3_pseudo_null_diagnosis": ynull, "human_ese_ess_motif_preserving_sensitivity": {"hexamers_frozen": sorted(_KNOWN_ESE_ESS_HEX), "chroms": list(ese_chs), "frozen_codon_fraction": float(frz_ce / max(1, tot_ce)), "v_cond_ese_frozen": ss2_e / max(so2_e, 1e-18), "v_cond_standard_s3": ss2_b / max(so2_e, 1e-18), "retained_syn_share_vs_s3": ss2_e / max(ss2_b, 1e-18), "three_way_fit": _eval_three_way_arm_a(DecompTileBatch.concat(ese_bs), kern_h, h_buf) if len(ese_bs) >= 20 else {"n_tiles": len(ese_bs), "status": "INSUFFICIENT_TILES"}}, "variance_definitions_table": vtab, "elapsed_s": round(time.time() - t0, 2)}
# ---------------- §2.4 Wave-2B Exon-Mix Standardization & 50-Draw Shift Null ----------------
def _fast_zs_oof_tile_gains(tb: TileBatch, kern: AssayKernel, yeast_beta_r: float, buf_bp: int, *, n_fisher_b: int = 2, fit_beta_r_full: bool = True) -> tuple[np.ndarray, float]:
    folds = build_buffered_block_folds(tb, n_folds=5, buffer_bp=buf_bp); d_tile = np.zeros(tb.n_tiles)
    for tr_i, te_i in folds:
        tr_b, te_b = tb.subset(tr_i), tb.subset(te_i); fb = fit_conditional_model(tr_b, kern, "B", ridge_l2=1e-4, n_fisher_steps=n_fisher_b, max_lbfgs_iter=1)
        d_tile[te_i] = forward_tile_log_probs(np.concatenate([fb.theta_B, [yeast_beta_r]]), te_b, "R_pure", kern, feature_mean_B=fb.feature_mean_B, feature_sd_B=fb.feature_sd_B).tile_ll_nats - forward_tile_log_probs(fb, te_b, "B", kern).tile_ll_nats
    b_full = float(fit_conditional_model(tb, kern, "R_pure", warm_start_B=fit_conditional_model(tb, kern, "B", ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1), ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1).beta_R) if fit_beta_r_full else float("nan")
    return d_tile, b_full
def _w2b_tier_worker(tn: str) -> tuple[str, dict[str, Any], dict[str, float], dict[str, float], dict[str, float], dict[str, float]]:
    tb_ns, tb_m, isex, reps, kern, k_mat, ybr, buf_bp, p_tgt = (_W2B_CTX[k] for k in ("ns", "m", "isex", "reps", "kern", "k_mat", "ybr", "buf_bp", "p_tgt"))
    m = tb_ns.strata == tn; sns, sm, ix = tb_ns.subset(m), tb_m.subset(m), isex[m]; p_ex = float(np.mean(ix == 1))
    d_ns, b_ns = _fast_zs_oof_tile_gains(sns, kern, ybr, buf_bp, n_fisher_b=3); d_m, b_m = _fast_zs_oof_tile_gains(sm, kern, ybr, buf_bp, n_fisher_b=3)
    m_ns, s_ns, i_ns = _block_ratio_influence(d_ns, sns.tile_totals, sns.block_ids); m_mm, s_mm, i_mm = _block_ratio_influence(d_m, sm.tile_totals, sm.block_ids)
    eq_mu, eq_se, _ = _block_ratio_influence((d_m / sm.tile_totals) - (d_ns / sns.tile_totals), np.ones(sns.n_tiles), sns.block_ids)
    w_ps = np.where(ix == 1, p_tgt / p_ex, (1.0 - p_tgt) / (1.0 - p_ex)) if (tn != "Distal_Noncoding" and 0.01 < p_ex < 0.99) else np.ones(sns.n_tiles)
    ms_ns, ss_ns, is_ns = _block_ratio_influence(d_ns * w_ps, sns.tile_totals * w_ps, sns.block_ids); ms_m, ss_m, is_m = _block_ratio_influence(d_m * w_ps, sm.tile_totals * w_ps, sm.block_ids)
    ne = ix == 0; mne_ns, _, ine_ns = _block_ratio_influence(d_ns[ne], sns.tile_totals[ne], sns.block_ids[ne]); mne_m, _, ine_m = _block_ratio_influence(d_m[ne], sm.tile_totals[ne], sm.block_ids[ne])
    reach_m, rep_s = (sns.exposure_ext @ k_mat.T) > 0.0, {}
    for rk, rlbl in (("c_n1", "NS1"), ("c_n2", "NS2"), ("c_m1", "M1"), ("c_m2", "M2")):
        cr = np.where(reach_m, reps[rk][m], 0.0); kr = np.sum(cr, axis=1) >= 8.0
        if int(np.sum(kr)) < 20: continue
        tbr = TileBatch(chroms=sns.chroms[kr], starts_bp=sns.starts_bp[kr], ends_bp=sns.ends_bp[kr], tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cr[kr], X_B_ext=sns.X_B_ext[kr], re_z_ext=sns.re_z_ext[kr], im_z_ext=sns.im_z_ext[kr], exposure_ext=sns.exposure_ext[kr], block_ids=sns.block_ids[kr])
        dr, br = _fast_zs_oof_tile_gains(tbr, kern, ybr, buf_bp, n_fisher_b=2); mr, sr, _ = _block_ratio_influence(dr, tbr.tile_totals, tbr.block_ids)
        rep_s[rlbl] = {"n_tiles": tbr.n_tiles, "zero_shot_delta_ll": mr, "block_se": sr, "fitted_beta_R": br}
    ab = sorted(set(i_mm) | set(i_ns))
    rec = {"n_tiles": sns.n_tiles, "exon_overlap_fraction": p_ex, "raw": {"NS_zs": m_ns, "NS_se": s_ns, "M_zs": m_mm, "M_se": s_mm, "delta_M_minus_NS": _block_diff_from_influences(m_mm, i_mm, m_ns, i_ns), "equal_tile_delta": {"est": eq_mu, "se": eq_se}, "fitted_beta_R_NS": b_ns, "fitted_beta_R_M": b_m, "delta_beta_R": b_m - b_ns}, "exon_mix_standardized": {"target_exon_frac": p_tgt, "NS_zs": ms_ns, "NS_se": ss_ns, "M_zs": ms_m, "M_se": ss_m, "delta_M_minus_NS": _block_diff_from_influences(ms_m, is_m, ms_ns, is_ns)}, "pure_non_exonic_isex0": {"n_tiles": int(np.sum(ne)), "delta_M_minus_NS": _block_diff_from_influences(mne_m, ine_m, mne_ns, ine_ns)}, "per_replicate": rep_s}
    return tn, rec, {b: i_mm.get(b, 0.0) - i_ns.get(b, 0.0) for b in ab}, {b: is_m.get(b, 0.0) - is_ns.get(b, 0.0) for b in ab}, i_ns, is_ns
def run_s24_w2b_tightening(human_chroms: tuple[str, ...], gene_spans: dict[str, list[tuple[int, int, int]]], yeast_beta_r: float, smoke: bool, max_workers: int) -> dict[str, Any]:
    t0, kern, buf_bp = time.time(), AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP), (50_000 if smoke else 100_000); k_mat = kern.matrix_for_tile(TILE_BP, HALO_BP)[0]; tasks, _ = _plan_arm_b_chrom_tasks(human_chroms, gene_spans, smoke)
    with cf.ProcessPoolExecutor(max_workers=min(4, max_workers), mp_context=mp.get_context("fork")) as pool: parts = [r for r in pool.map(_arm_b_chrom_worker, tasks) if r is not None]
    tb_ns, tb_m, isex, reps = TileBatch.concat([p["tb_ns"] for p in parts]), TileBatch.concat([p["tb_m"] for p in parts]), np.concatenate([p["isex"] for p in parts]), {k: np.concatenate([p[k] for p in parts], axis=0) for k in ("c_n1", "c_n2", "c_m1", "c_m2")}; del parts; gc.collect()
    p_tgt, act_t = (float(np.mean(isex[tb_ns.strata != "Distal_Noncoding"] == 1)) if np.any(tb_ns.strata != "Distal_Noncoding") else 0.15), [tn for tn in B_TIERS if int(np.sum(tb_ns.strata == tn)) >= 30]
    _W2B_CTX.clear(); _W2B_CTX.update({"ns": tb_ns, "m": tb_m, "isex": isex, "reps": reps, "kern": kern, "k_mat": k_mat, "ybr": yeast_beta_r, "buf_bp": buf_bp, "p_tgt": p_tgt})
    with cf.ProcessPoolExecutor(max_workers=min(5, max_workers), mp_context=mp.get_context("fork")) as pool: w_out = list(pool.map(_w2b_tier_worker, act_t))
    _W2B_CTX.clear(); tier_out, inf_rd, inf_sd, inf_ns_r, inf_ns_s = {r[0]: r[1] for r in w_out}, {r[0]: r[2] for r in w_out}, {r[0]: r[3] for r in w_out}, {r[0]: r[4] for r in w_out}, {r[0]: r[5] for r in w_out}
    did_std = _block_diff_from_influences(tier_out["High_TPM_Genic"]["exon_mix_standardized"]["delta_M_minus_NS"]["estimate"], inf_sd["High_TPM_Genic"], tier_out["Silent_Genic"]["exon_mix_standardized"]["delta_M_minus_NS"]["estimate"], inf_sd["Silent_Genic"])
    did_nc = _block_diff_from_influences(tier_out["High_TPM_Genic"]["exon_mix_standardized"]["delta_M_minus_NS"]["estimate"], inf_sd["High_TPM_Genic"], tier_out["Distal_Noncoding"]["raw"]["delta_M_minus_NS"]["estimate"], inf_rd["Distal_Noncoding"])
    obs_slope, eq_m, interp_eq = float(np.polyfit(np.arange(4.0), [tier_out[k]["exon_mix_standardized"]["delta_M_minus_NS"]["estimate"] for k in ("Silent_Genic", "Low_TPM_Genic", "Mid_TPM_Genic", "High_TPM_Genic")], 1)[0]), 0.010, {}
    for rk, rim in (("Silent_Genic", inf_ns_s["Silent_Genic"]), ("Distal_Noncoding", inf_ns_r["Distal_Noncoding"])):
        df = _block_diff_from_influences(tier_out["High_TPM_Genic"]["exon_mix_standardized"]["NS_zs"], inf_ns_s["High_TPM_Genic"], tier_out[rk]["exon_mix_standardized"]["NS_zs"] if rk == "Silent_Genic" else tier_out[rk]["raw"]["NS_zs"], rim)
        ci90 = [df["estimate"] - 1.644854 * df["block_se"], df["estimate"] + 1.644854 * df["block_se"]]; pt = float(max(norm.sf((df["estimate"] + eq_m) / max(df["block_se"], 1e-15)), norm.sf((eq_m - df["estimate"]) / max(df["block_se"], 1e-15))))
        interp_eq[f"NS_High_std_minus_{rk}"] = {**df, "ci90": ci90, "tost_margin_nats": eq_m, "p_tost": pt, "equivalent_within_margin": bool(pt < 0.05), "smallest_cleared_margin_90pct": float(max(abs(ci90[0]), abs(ci90[1])))}
    rng_n, sub_c, n_hs, n_hn, n_sl = np.random.default_rng(20270601), {}, [], [], []
    for tn in B_TIERS:
        m = tb_ns.strata == tn; sns, sm = tb_ns.subset(m), tb_m.subset(m)
        if sns.n_tiles > 1_200: si = np.linspace(0, sns.n_tiles - 1, 1_200, dtype=np.int64); sns, sm = sns.subset(si), sm.subset(si)
        fbn, fbm = fit_conditional_model(sns, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1), fit_conditional_model(sm, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
        with np.errstate(invalid="ignore"):
            ln_n = forward_tile_log_probs(np.concatenate([fbn.theta_B, [yeast_beta_r]]), sns, "R_pure", kern, feature_mean_B=fbn.feature_mean_B, feature_sd_B=fbn.feature_sd_B).log_probs_y - forward_tile_log_probs(fbn, sns, "B", kern).log_probs_y
            ln_m = forward_tile_log_probs(np.concatenate([fbm.theta_B, [yeast_beta_r]]), sm, "R_pure", kern, feature_mean_B=fbm.feature_mean_B, feature_sd_B=fbm.feature_sd_B).log_probs_y - forward_tile_log_probs(fbm, sm, "B", kern).log_probs_y
        sub_c[tn] = (sns, sm, np.where(np.isfinite(ln_n), ln_n, 0.0), np.where(np.isfinite(ln_m), ln_m, 0.0), (sns.exposure_ext @ k_mat.T) > 0.0, np.mean(sns.X_B_ext[:, HALO_BP : HALO_BP + TILE_BP, 0], axis=1))
    for _ in range(50):
        dg = {tn: (lambda cn, cm: float(np.sum(cm * lnm) / max(float(np.sum(cm)), 1.0)) - float(np.sum(cn * lnn) / max(float(np.sum(cn)), 1.0)))(np.where(rch, sns.counts_y[don], 0.0), np.where(rch, sm.counts_y[don], 0.0)) for tn, (sns, sm, lnn, lnm, rch, gct) in sub_c.items() for don in (_distant_gc_derangement(sns.chroms, sns.starts_bp, gct, buf_bp, 3 if smoke else 5, rng_n),)}
        n_hs.append(dg["High_TPM_Genic"] - dg["Silent_Genic"]); n_hn.append(dg["High_TPM_Genic"] - dg["Distal_Noncoding"]); n_sl.append(float(np.polyfit(np.arange(4.0), [dg[k] for k in ("Silent_Genic", "Low_TPM_Genic", "Mid_TPM_Genic", "High_TPM_Genic")], 1)[0]))
    _nsum = lambda ov, arr: {"n_draws": len(arr), "observed": ov, "null_mean": float(np.mean(arr)), "null_sd": float(np.std(arr, ddof=1)), "null_ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))], "empirical_p_two_sided": float((1 + int(np.sum(np.abs(arr) >= abs(ov)))) / (len(arr) + 1)), "z_vs_null_sd": float((ov - float(np.mean(arr))) / max(float(np.std(arr, ddof=1)), 1e-12))}
    shp = [r for r in (_arm_b_chrom_worker((ch, st + 256, tr, ix)) for ch, st, tr, ix in tasks if ch in (("chr22",) if smoke else ("chr19", "chr22"))) if r is not None]
    tsh_n, tsh_m, orig256 = TileBatch.concat([p["tb_ns"] for p in shp]), TileBatch.concat([p["tb_m"] for p in shp]), {}
    for tn in ("Distal_Noncoding", "Silent_Genic", "High_TPM_Genic"):
        ms = tsh_n.strata == tn
        if int(np.sum(ms)) < 25: continue
        d1, _ = _fast_zs_oof_tile_gains(tsh_n.subset(ms), kern, yeast_beta_r, 50_000, fit_beta_r_full=False); d2, _ = _fast_zs_oof_tile_gains(tsh_m.subset(ms), kern, yeast_beta_r, 50_000, fit_beta_r_full=False)
        m1, _, i1 = _block_ratio_influence(d1, tsh_n.tile_totals[ms], tsh_n.block_ids[ms]); m2, _, i2 = _block_ratio_influence(d2, tsh_m.tile_totals[ms], tsh_m.block_ids[ms]); orig256[tn] = {"n_tiles": int(np.sum(ms)), "NS_zs": m1, "M_zs": m2, "delta_M_minus_NS": _block_diff_from_influences(m2, i2, m1, i1)}
    w2r = json.loads(check_path_allowed(RESULTS_DIR / "wave2_staging_receipt.json").read_text(encoding="utf-8"))
    return {"target_exon_overlap_frac": p_tgt, "high_tpm_coding_exon_note": "Overlapping subset of High_TPM_Genic (not independent replication)", "mitotic_post_shift_rc_symmetry": {rk: w2r["gse296340_mitotic_h4s47c"]["replicates"][rk]["post_shiftm1_symmetry_chr1_chr22"]["zero_shift_corr"] for rk in ("m_rep1", "m_rep2")}, "tiers": tier_out, "standardized_DiD_High_minus_Silent": did_std, "standardized_DiD_High_minus_Noncoding": did_nc, "standardized_tier_linear_slope": obs_slope, "interphase_equivalence_tests": interp_eq, "shift_50draw_interaction_null": {"High_minus_Silent": _nsum(did_std["estimate"], n_hs), "High_minus_Noncoding": _nsum(did_nc["estimate"], n_hn), "linear_tier_slope": _nsum(obs_slope, n_sl)}, "grid_origin_plus256bp_sensitivity": orig256, "causal_interpretation_note": "Observational expression-stratified state association; causal attribution requires perturbation", "elapsed_s": round(time.time() - t0, 2)}
# ---------------- §2.6 Wave-2C2 Outcome-Blind Risk Sets, >=96 Bonds & Sensitive 3'ss Oracle ----------------
def build_outcome_blind_motif_bin_sets(seq_w: np.ndarray, hard_mask_w: np.ndarray, center_idx: int, bin_offset: int, splice_kind: str) -> tuple[list[int], int]:
    lo = center_idx - bin_offset; hi = lo + 25
    cands = [p for p in range(max(46, lo), min(seq_w.size - 20, hi)) if (splice_kind == "3ss" and seq_w[p - 2] == ord("A") and seq_w[p - 1] == ord("G")) or (splice_kind == "5ss" and seq_w[p] == ord("G") and seq_w[p + 1] == ord("T"))]
    return cands, (cands.index(center_idx) if center_idx in cands else -1)
def _eval_c2_risk_sets(sets: list[dict[str, Any]], *, splice_kind: str, field_key: str = "z_clean", high_sym_lev: bool = False, buf_bp: int = 100_000, omit_ppt_pwm: bool = False) -> dict[str, Any]:
    filt = [s for s in sets if (not high_sym_lev or s["sym_lever_arm"] >= 1.2) and field_key in s]; n_s = len(filt)
    if n_s < 20: return {"n_choice_sets": n_s, "status": "INSUFFICIENT_SETS"}
    chroms, pos_a, blks = np.asarray([s["chrom"] for s in filt], dtype=object), np.asarray([s["pos"] for s in filt], dtype=np.int64), np.asarray([s["block_id"] for s in filt], dtype=object)
    counts = np.asarray([len(s["coords"]) for s in filt], dtype=np.int64); starts = np.concatenate(([0], np.cumsum(counts)[:-1])); set_of_c = np.repeat(np.arange(n_s, dtype=np.int64), counts)
    ords = [[int(s["win_idx"])] + [k for k in range(len(s["coords"])) if k != int(s["win_idx"])] for s in filt]
    cas = [np.asarray([s["coords"][k] for k in ok], dtype=np.float64) for s, ok in zip(filt, ords)]
    pos_rel, up_m, dn_m = np.concatenate([(ca - float(np.mean(ca))) / 25.0 for ca in cas]), np.concatenate([(ca == float(np.min(ca))).astype(np.float64) for ca in cas]), np.concatenate([(ca == float(np.max(ca))).astype(np.float64) for ca in cas])
    gcs, motifs, z_all = np.concatenate([np.asarray([s["gc"][k] for k in ok]) for s, ok in zip(filt, ords)]), np.concatenate([s["motifs"][ok] for s, ok in zip(filt, ords)], axis=0), np.concatenate([s[field_key][ok] for s, ok in zip(filt, ords)])
    is_win = np.zeros(pos_rel.size, dtype=bool); is_win[starts] = True
    bm = {str(b): (str(chroms[i]), int(pos_a[i])) for i, b in enumerate(blks)}
    sb = [b for b, _ in sorted(bm.items(), key=lambda kv: kv[1])]; kf = min(5, max(2, len(sb))); f_sets = [set(sb[j] for chnk in np.array_split(np.arange(len(sb)), min(len(sb), 2 * kf))[f::kf] for j in chnk) for f in range(kf)]
    use_ppt = (splice_kind == "3ss") and (not omit_ppt_pwm)
    _xb = lambda tw, td: np.column_stack(([_score_pwm(motifs[:, -6:], tw, td), _score_pwm(motifs[:, :-6], tw, td)] if use_ppt else [_score_pwm(motifs[:, -6:] if splice_kind == "3ss" else motifs, tw, td)]) + [pos_rel, up_m, dn_m, gcs])
    oof_b, oof_r, xb_oof = np.zeros(n_s), np.zeros(n_s), np.zeros((pos_rel.size, 6 if use_ppt else 5))
    for fs in f_sets:
        te_s = np.array([str(b) in fs for b in blks], dtype=bool); tr_s = ~te_s
        for ch in np.unique(chroms[te_s]):
            tp, ci = pos_a[te_s & (chroms == ch)], np.flatnonzero(tr_s & (chroms == ch))
            if ci.size: tr_s[ci[np.any(np.abs(pos_a[ci][:, None] - tp[None, :]) < buf_bp, axis=1)]] = False
        tr_c, te_c = tr_s[set_of_c], te_s[set_of_c]; rb = _xb(tr_c & is_win, tr_c & (~is_win))
        xb = (rb - np.mean(rb[tr_c], axis=0)) / np.maximum(np.std(rb[tr_c], axis=0), 1e-6); xb_oof[te_c] = rb[te_c]
        sz = math.sqrt(max(float(np.mean(z_all[tr_c].real ** 2 + z_all[tr_c].imag ** 2)) * 0.5, 1e-12)); xr = np.column_stack((xb, z_all.real / sz, z_all.imag / sz))
        tri, tei = np.flatnonzero(tr_s), np.flatnonzero(te_s); trc, tec = counts[tri], counts[tei]; trs, tes = np.concatenate(([0], np.cumsum(trc)[:-1])), np.concatenate(([0], np.cumsum(tec)[:-1]))
        trw, tew = np.concatenate([np.arange(starts[i], starts[i] + counts[i]) for i in tri.tolist()]), np.concatenate([np.arange(starts[i], starts[i] + counts[i]) for i in tei.tolist()])
        bb, _, _ = _fit_cond_logit_core(xb[trw], trs, trc, blks[tri], l2=1e-2); br, _, _ = _fit_cond_logit_core(xr[trw], trs, trc, blks[tri], l2=1e-2)
        for dst, xm, bv in ((oof_b, xb[tew], bb), (oof_r, xr[tew], br)): et = xm @ bv; mm = np.maximum.reduceat(et, tes); dst[tei] = et[tes] - (mm + np.log(np.add.reduceat(np.exp(et - np.repeat(mm, tec)), tes)))
    xbf = (xb_oof - np.mean(xb_oof, axis=0)) / np.maximum(np.std(xb_oof, axis=0), 1e-6); szf = math.sqrt(max(float(np.mean(z_all.real ** 2 + z_all.imag ** 2)) * 0.5, 1e-12))
    bf, cfm, _ = _fit_cond_logit_core(np.column_stack((xbf, z_all.real / szf, z_all.imag / szf)), starts, counts, blks, l2=1e-2)
    th2, c2, nb = bf[-2:], cfm[-2:, -2:], int(np.unique(blks).size); t2 = float(fieller_phase_ci(th2, c2, df=float(nb - 1), alpha=0.05, method="hotelling").t2_stat)
    p2 = float(f_dist.sf(((nb - 2.0) / (2.0 * (nb - 1.0))) * t2, 2.0, float(nb - 2))) if nb > 2 else float(chi2.sf(t2, 2))
    tost = berger_iut_disk_tost(th2, c2, delta_eq=math.log(1.05), df=float(nb - 1)); dmu, dse, _ = _block_ratio_influence(oof_r - oof_b, np.ones(n_s), blks)
    return {"n_choice_sets": n_s, "n_blocks": nb, "theta_norm_std": float(np.linalg.norm(th2)), "hotelling_t2": t2, "p_value_2df": p2, "oof_delta_ll": dmu, "oof_delta_ll_se": dse, "oof_delta_ll_z": dmu / dse if dse > 1e-15 else 0.0, "disk_tost_log1p05": {"delta_eq": tost.delta_eq, "r_upper_95": tost.r_upper_95, "p_tost": tost.p_tost, "equivalent_below_5pct_odds": tost.equivalent_below_delta, "mde_80": tost.mde_80}, "effect_below_log1p05_unresolved": bool(tost.r_upper_95 > math.log(1.05))}
def run_s26_c2_tightening(human_chroms: tuple[str, ...], mane_rows: list[tuple[str, int, int, int, int]], smoke: bool) -> dict[str, Any]:
    t0, by_ch = time.time(), defaultdict(list)
    for ch, s0, e0, ss, fr in mane_rows:
        if ch in HUMAN_DEV_SET: by_ch[ch].append((s0, e0, ss, fr))
    nar_s, ful_s, bstat, rng = {"3ss": [], "5ss": []}, {"3ss": [], "5ss": []}, {k: {"n": [], "f": []} for k in ("3ss", "5ss")}, np.random.default_rng(20270701)
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET or ch not in by_ch: continue
        with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
            n, seq, hm = int(z["chrom_len"]), z["seq_ascii"], np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool)
        dc = np.flatnonzero(~hm); dc = dc[(dc >= 300) & (dc < n - 300)]; dpool = dc[:: max(1, dc.size // 20_000)] if dc.size > 20_000 else dc
        for s0, e0, ss, _ in by_ch[ch]:
            if s0 < 240 or e0 + 240 >= n: continue
            (w3s, w3h, p3, w5s, w5h, p5) = (seq[s0 - 180 : s0 + 181].copy(), hm[s0 - 180 : s0 + 181].copy(), s0, seq[e0 - 180 : e0 + 181].copy(), hm[e0 - 180 : e0 + 181].copy(), e0) if ss == 1 else (_revcomp(seq[e0 - 181 : e0 + 180]), hm[e0 - 181 : e0 + 180][::-1].copy(), e0 - 1, _revcomp(seq[s0 - 181 : s0 + 180]), hm[s0 - 181 : s0 + 180][::-1].copy(), s0 - 1)
            for kind, ws, wh, pg in (("3ss", w3s, w3h, p3), ("5ss", w5s, w5h, p5)):
                cands, wi = build_outcome_blind_motif_bin_sets(ws, wh, 180, (pg % 25) if ss == 1 else (24 - (pg % 25)), kind)
                if wi < 0 or len(cands) < 2: continue
                ca, ew = np.asarray(cands, dtype=np.int64), encode_dna_sequence(ws); sym_l = max(2.0 * abs(math.sin(math.pi * abs(cands[a] - cands[b]) / 10.3)) for a in range(len(cands)) for b in range(a + 1, len(cands)))
                mots = np.stack([ew[c - 18 : c + 3] if kind == "3ss" else ew[c - 3 : c + 6] for c in cands]); h_n, h_f = [(int(c - 4), int(c + 5)) for c in cands], ([(max(0, int(c - 46)), min(ws.size, int(c + 6))) for c in cands] if kind == "3ss" else [(max(0, int(c - 6)), min(ws.size, int(c + 16))) for c in cands])
                cf_n, cf_f = recompute_common_hole_field(ws, h_n, candidate_centers=ca, hard_mask=wh, min_unmasked_bonds=96), recompute_common_hole_field(ws, h_f, candidate_centers=ca, hard_mask=wh, min_unmasked_bonds=(64 if kind == "3ss" else 96))
                bstat[kind]["n"].append(min(int(cf_n.field.n_valid_bonds[c]) for c in cands)); bstat[kind]["f"].append(min(int(cf_f.field.n_valid_bonds[c]) for c in cands))
                dp0 = next((p for p in (int(dpool[int(rng.integers(0, max(1, dpool.size)))]) for _ in range(9)) if abs(p - pg) >= 100_000), int(dpool[0]))
                cf_dm = recompute_common_hole_field(seq[dp0 - 180 : dp0 + 181], h_n, candidate_centers=ca, hard_mask=hm[dp0 - 180 : dp0 + 181], min_unmasked_bonds=96)
                if kind == "3ss":
                    flb_l = [recompute_common_hole_field(ws, [] if k == wi else [(max(0, c - 18), min(ws.size, c + 3))], candidate_centers=np.array([c]), hard_mask=wh, min_unmasked_bonds=96) for k, c in enumerate(cands)]
                    zb_ok = all(bool(x.valid[0]) for x in flb_l); zb_arr = np.asarray([complex(float(x.re_z[0]), float(x.im_z[0])) for x in flb_l], dtype=np.complex128) if zb_ok else np.zeros(len(cands), dtype=np.complex128)
                else:
                    bhm = wh.copy()
                    for k, c in enumerate(cands):
                        if k != wi: bhm[max(0, c - 4) : min(ws.size, c + 5)] = True
                    bhm[max(0, cands[wi] - 4) : min(ws.size, cands[wi] + 5)] = wh[max(0, cands[wi] - 4) : min(ws.size, cands[wi] + 5)]
                    flb = project_sequence_field(ws, hard_mask=bhm, min_unmasked_bonds=72); zb_ok = bool(np.all(flb.valid_center[ca])); zb_arr = np.asarray([complex(float(flb.re_z[c]), float(flb.im_z[c])) for c in cands], dtype=np.complex128) if zb_ok else np.zeros(len(cands), dtype=np.complex128)
                if bool(np.all(cf_n.valid)):
                    rec: dict[str, Any] = {"chrom": ch, "pos": int(pg), "block_id": f"{ch}:{int(pg) // 100_000}", "coords": cands, "win_idx": wi, "sym_lever_arm": sym_l, "gc": [float(cf_n.X_B[k, 0]) for k in range(len(cands))], "motifs": mots, "z_clean": np.asarray([complex(float(cf_n.re_z[k]), float(cf_n.im_z[k])) for k in range(len(cands))], dtype=np.complex128)}
                    if bool(np.all(cf_dm.valid)): zm = np.asarray([complex(float(cf_dm.re_z[k]), float(cf_dm.im_z[k])) for k in range(len(cands))], dtype=np.complex128); rec["z_donor_moving"], rec["z_donor_rotated"] = zm, zm[0] * np.exp(1j * OMEGA_10P3 * (ca - ca[0]))
                    if zb_ok: rec["z_broken"] = zb_arr
                    nar_s[kind].append(rec)
                if bool(np.all(cf_f.valid)): ful_s[kind].append({"chrom": ch, "pos": int(pg), "block_id": f"{ch}:{int(pg) // 100_000}", "coords": cands, "win_idx": wi, "sym_lever_arm": sym_l, "gc": [float(cf_f.X_B[k, 0]) for k in range(len(cands))], "motifs": mots, "z_full": np.asarray([complex(float(cf_f.re_z[k]), float(cf_f.im_z[k])) for k in range(len(cands))], dtype=np.complex128)})
    buf_c, out = (50_000 if smoke else 100_000), {}
    for kind in ("3ss", "5ss"):
        ns, fs = nar_s[kind], ful_s[kind]; bn, bf = np.asarray(bstat[kind]["n"], dtype=np.int64), np.asarray(bstat[kind]["f"], dtype=np.int64)
        rms = [float(np.sqrt(np.mean(np.abs(s["z_donor_moving"] - s["z_donor_rotated"]) ** 2))) for s in ns if "z_donor_moving" in s]
        out[kind] = {"bond_support_diagnostics": {"narrow_union_median_min_bonds": float(np.median(bn)) if bn.size else 0.0, "narrow_union_frac_ge96": float(np.mean(bn >= 96)) if bn.size else 0.0, "full_tract_union_median_min_bonds": float(np.median(bf)) if bf.size else 0.0, "full_tract_union_frac_ge96": float(np.mean(bf >= 96)) if bf.size else 0.0, "full_tract_union_frac_ge64": float(np.mean(bf >= 64)) if bf.size else 0.0, "full_tract_eval_min_bonds": 64 if kind == "3ss" else 96}, "narrow_union_ge96_all": _eval_c2_risk_sets(ns, splice_kind=kind, field_key="z_clean", buf_bp=buf_c), "narrow_union_ge96_high_sym_lever_ge1p2": _eval_c2_risk_sets(ns, splice_kind=kind, field_key="z_clean", high_sym_lev=True, buf_bp=buf_c), "full_splice_tract_union": _eval_c2_risk_sets(fs, splice_kind=kind, field_key="z_full", buf_bp=buf_c), "moving_window_donor_null": _eval_c2_risk_sets(ns, splice_kind=kind, field_key="z_donor_moving", buf_bp=buf_c), "rotated_donor_copy_comparison": {**_eval_c2_risk_sets(ns, splice_kind=kind, field_key="z_donor_rotated", buf_bp=buf_c), "mean_rms_departure_moving_vs_rotated": float(np.mean(rms)) if rms else 0.0}, "sensitive_broken_oracle": {**_eval_c2_risk_sets(ns, splice_kind=kind, field_key="z_broken", buf_bp=buf_c), "oracle_mechanism": ("asymmetric_unmasked_winner_18bp_ppt_ag_gls" if kind == "3ss" else "asymmetric_unmasked_winner_4bp_donor")}}
    return {"cohort_scope_note": "Annotated MANE_Select exons in genes with positive GSE296336 gene-level counts (not junction-read PSI); outcome-blind fixed 25-bp genomic bins; nuisance PWM intentionally sees [-18,+3) for 3'ss and [-3,+6) for 5'ss", "results": out, "elapsed_s": round(time.time() - t0, 2)}

def run_all_w2_tightening(smoke: bool = False, max_workers: int = 4) -> dict[str, Any]:
    t0, guard = time.time(), SplitGuard(); guard.check_path_allowed(CACHE_DIR); guard.check_path_allowed(OUT_DIR)
    y_chs, h_chs = (("chrI",) if smoke else YEAST_DEV_CHROMS), (("chr22",) if smoke else HUMAN_DEV_CHROMS)
    for c in y_chs: guard.assert_dev_chrom("sacCer3", c)
    for c in h_chs: guard.assert_dev_chrom("hg38", c)
    yeast_beta_r = _load_frozen_yeast_beta_r(); gene_spans, mane_rows, _ = _load_dev_gene_spans_and_mane_exons(h_chs)
    s22 = run_s22_additive_and_pairwise(y_chs); print(f"[s2.2] done in {s22['elapsed_s']}s", flush=True)
    s25 = run_s25_c1_like_for_like(h_chs, mane_rows, smoke); print(f"[s2.5] done in {s25['elapsed_s']}s", flush=True)
    s23 = run_s23_wave2a_tightening(y_chs, h_chs, smoke, max_workers); print(f"[s2.3] done in {s23['elapsed_s']}s", flush=True)
    s24 = run_s24_w2b_tightening(h_chs, gene_spans, yeast_beta_r, smoke, max_workers); print(f"[s2.4] done in {s24['elapsed_s']}s", flush=True)
    s26 = run_s26_c2_tightening(h_chs, mane_rows, smoke); print(f"[s2.6] done in {s26['elapsed_s']}s", flush=True)
    orig = {fn: hashlib.sha256(check_path_allowed(RESULTS_DIR / fn).read_bytes()).hexdigest()[:16] for fn in ("wave2_staging_receipt.json", "wave2_arm_a_synonymous_decomposition.json", "wave2_arm_b_mitotic_override.json", "wave2_arm_c_splice_locking_gate.json") if (RESULTS_DIR / fn).is_file()}
    return {"benchmark": "Wave3_WP1_Wave2_Tightening_Controls_v2", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "split_lock": guard.lock_payload, "chr21_excluded_val_dev": ("chr21" not in HUMAN_DEV_SET), "preserved_original_wave2_sha256_prefix16": orig, "s22_additive_ww_ss_and_pairwise": s22, "s23_wave2a_intact_and_s3_audit": s23, "s24_wave2b_exon_mix_and_shift_null": s24, "s25_wave2c1_like_for_like_spectrum": s25, "s26_wave2c2_outcome_blind_risk_sets": s26, "elapsed_s": round(time.time() - t0, 2)}

def main() -> None:
    ap = argparse.ArgumentParser(description="Run Wave-3 WP1 tightening controls (§§2.2-2.6)."); ap.add_argument("--smoke", action="store_true"); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--out-json", type=Path, default=OUT_JSON); ap.add_argument("--update-s26", action="store_true")
    args = ap.parse_args(); out_p = check_path_allowed(args.out_json)
    if args.update_s26 and out_p.is_file():
        res = json.loads(out_p.read_text(encoding="utf-8")); h_chs = (("chr22",) if args.smoke else HUMAN_DEV_CHROMS); guard = SplitGuard()
        for c in h_chs: guard.assert_dev_chrom("hg38", c)
        _, mane_rows, _ = _load_dev_gene_spans_and_mane_exons(h_chs); res["s26_wave2c2_outcome_blind_risk_sets"] = run_s26_c2_tightening(h_chs, mane_rows, args.smoke)
    else: res = run_all_w2_tightening(smoke=args.smoke, max_workers=args.workers)
    out_p.parent.mkdir(parents=True, exist_ok=True); out_p.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8"); print(f"[w2_tightening_v2] WROTE {out_p} in {res['elapsed_s']}s", flush=True)

if __name__ == "__main__": main()
