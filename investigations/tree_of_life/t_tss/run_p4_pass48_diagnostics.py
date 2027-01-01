"""EXP T-TSS Stage 1 (Pass-48 Closure): Committed Diagnostics & Variance Decomposition.

Generates ``results/t_tss/p4_pass48_diagnostics.json`` programmatically (zero hardcoded
metrics, zero AST ``assert`` statements, first-line ``SplitGuard`` + ``check_path_allowed``
in every loader, ``pos_lab`` read-only verification) closing Steers 245, 246, 248, and 249:
  (0) Steer 245 fit-vs-zero-shot self-consistency across all 5 Objective-1 4A maps;
  (a) Steer 248 ``utr5 > 234 bp`` (100% non-coding window up to +233 bp) Objective-1 table;
  (b) Steer 248 fine ``0.1-bp`` period grid (``9.0..12.0 bp`` + ``10.67 bp``) on 3 chemical maps;
  (c) Steer 248 S. pombe H4S48C shifted (+1/-1) vs raw unshifted (0/0) cuts;
  (d) Steer 245/248 A. thaliana mono 4A & core 4A chromatin vs naked-DNA own-fit/zero-shot;
  (e) Steer 245 cross-map 1-parameter amplitude + fixed-phase transfer (0/90/180/270 deg);
  (f) Steer 246 model-implied best-case KL(q1||q0) & swap-KL vs practical floors;
  (g) Steer 249 committed ``PAIR_YEA_02_PE`` window-mean position variance decomposition
      for BOTH constitutive (N=729) and all pairs (N=2,293) using matched half-replicates.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse, gc, json, math, sys, time
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.pos_lab.masking_gls import stft_profile_multi_hole
from investigations.tree_of_life.t_tss.forecast_softmax import (
    fit_rotational_beta, predict_rotational_p1, score_frame_h_evolutionary_swap,
)
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.pos_lab_bridge import verify_pos_lab_readonly

DEFAULT_P4_JSON = P.RESULTS_DIR / "p4_dev_calibration_and_discovery.json"
DEFAULT_OUT_JSON = P.RESULTS_DIR / "p4_pass48_diagnostics.json"

ARM_CFG: dict[str, tuple[str, bool, bool, float]] = {
    "spom_sharp": ("spom_sharp", True, True, 10.0),
    "scer_sharp": ("scer_sharp", True, True, 10.0),
    "hg38_hela_k562": ("hg38_hela_chem_k562_anchors_dev", True, False, 5.0),
    "atha_leaf_mono": ("atha_leaf", False, False, 15.0),
    "atha_leaf_core": ("atha_leaf", False, False, 10.0),
    "spar_pe_mono": ("YEA_SPAR_GSE71929_PE", False, False, 25.0),
    "smik_pe_mono": ("YEA_SMIK_GSE71929_PE", False, False, 25.0),
    "crei_invivo_mono": ("C01_crei_invivo", False, False, 15.0),
    "mm10_e14_mnase": ("mm10_e14_mnase_sharp_tss_dev", False, False, 15.0),
}
OBJ1_JSON_KEY = {"atha_leaf_mono": "atha_leaf_mono_4a", "atha_leaf_core": "atha_leaf_core_bias_demo"}


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _subset_cohort(coh: Mapping[str, Any], mask: np.ndarray) -> dict[str, Any]:
    ix = np.flatnonzero(mask)
    n = int(mask.size)
    return {
        k: ([v[i] for i in ix] if isinstance(v, list) else (v[ix] if isinstance(v, np.ndarray) and v.shape[0] == n else v))
        for k, v in coh.items()
    }


def _phase_rad(beta: Sequence[float], scales: Sequence[float] | None = None) -> float:
    b = np.asarray(beta, dtype=np.float64)
    if scales is not None:
        b = b / np.maximum(np.asarray(scales, dtype=np.float64), 1e-12)
    return round(float(math.atan2(b[-1], b[-2])), 4)


def _eval_4a(arm: str, coh: Mapping[str, Any], ceilings: Mapping[str, Any], **kw: Any) -> dict[str, Any]:
    ck, is_chem, _, _ = ARM_CFG[arm]
    rt = P.route_from_ceiling(ceilings[ck], is_chemical_calib=is_chem)
    core = "core" in arm
    opts = {"model_variant": "m2", "regime": "4A", "n_perm": 5, "seed": 20261231, "run_rival_scan": False, **kw}
    return P.evaluate_single_species_arm(
        coh, sigma_meas_bp=rt["sigma_meas_core_bp" if core else "sigma_meas_mono_bp"],
        a_dw_emp=rt["a_dw_emp_core" if core else "a_dw_emp_mono"], is_chemical_calib=is_chem, **opts,
    )


def _summarize_arm(res: Mapping[str, Any]) -> dict[str, Any]:
    r77 = res.get("rival_77_scan")
    return {
        "n_promoters": int(res["n_promoters"]), "mean_g_nats": float(res["mean_g_nats"]),
        "mean_g_turn_nats": float(res["mean_g_turn_nats"]), "mean_g_reg_nats": float(res["mean_g_reg_nats"]),
        "block_cv5_oof_g_nats": res.get("block_cv5_oof_g_nats"),
        "t_stat": round(float(res["cluster_se"]["t_stat"]), 3), "p_one_sided": float(res["cluster_se"]["p_one_sided"]),
        "b4_swap_p_one_sided": float(res["nulls"]["b4_swap_p_one_sided"]),
        "phase_rad_raw": _phase_rad(res["beta"], res["feature_scales"]), "use_logit_psf": bool(res["use_logit_psf"]),
        "rival_77_scan": None if r77 is None else {k: r77[k] for k in ("f0_rank_of_all", "f0_score_stat", "best_rival_period_bp", "best_rival_score_stat")},
    }


def _scan_fine_period_grid(coh: Mapping[str, Any], ceilings: Mapping[str, Any], arm: str) -> dict[str, Any]:
    """Scan fine 0.1-bp period grid (9.0..12.0 bp + 10.67 bp) with dyad-local z_loc."""
    ck, is_chem, _, _ = ARM_CFG[arm]
    rt = P.route_from_ceiling(ceilings[ck], is_chemical_calib=is_chem)
    offs_w, seqs, holes, counts_w, blocks = coh["offsets_w"], coh["seqs"], coh["core_holes"], coh["counts_w"], coh["block_ids"]
    rf = P.build_rotational_features(seqs, holes, model_variant="m2", regime="4A", offsets_bp=offs_w)
    psf = P.resolve_psf_kernel(offs_w, model_variant="m2", regime="4A", sigma_meas_bp=rt["sigma_meas_mono_bp"], a_dw_emp=rt["a_dw_emp_mono"], is_chemical_calib=is_chem)
    p0_obs = P.fit_nested_baselines(seqs, holes, counts_w, offs_w, tss_breadth_bp=coh["tss_breadth_bp"], utr5_len_bp=coh["utr5_len_bp"], psf_kernel=psf, valid_mask=rf["valid_mask"])["b3_fit"]["p0_obs"]
    periods = np.unique(np.round(np.r_[np.arange(9.0, 12.01, 0.1), 10.67, 10.3], 3))
    freqs = 1.0 / periods
    n_ev, n_f = len(seqs), int(freqs.size)
    y_sum = np.sum(counts_w, axis=1, keepdims=True)
    ok_ev = (y_sum[:, 0] > 0.0) & np.all(np.isfinite(p0_obs), axis=1) & (np.sum(p0_obs, axis=1) > 0.0)
    resid = np.where(y_sum > 0.0, counts_w / np.maximum(y_sum, 1e-30), 0.0) - p0_obs / np.maximum(np.sum(p0_obs, axis=1, keepdims=True), 1e-30)
    rot_f = np.exp(+2j * np.pi * offs_w[None, :, None] * freqs[None, None, :])
    u_all = np.zeros((n_ev, n_f, 2), dtype=np.float64)
    for lo in range(0, n_ev, 1000):
        hi = min(n_ev, lo + 1000)
        st = stft_profile_multi_hole(seqs[lo:hi], half_win=550, per_event_holes=holes[lo:hi], channel="WW-SS", freqs=freqs, offsets=offs_w, stft_half_w=73.0, taper="dpss", nw=1.0, return_per_event=True, compute_composition=False)
        z_loc = np.nan_to_num(st.z_per_event, 0.0) * rot_f
        rx, ix = z_loc.real, z_loc.imag
        if psf is not None:
            rx, ix = np.einsum("uv,nvf->nuf", psf, rx), np.einsum("uv,nvf->nuf", psf, ix)
        u_all[lo:hi, :, 0], u_all[lo:hi, :, 1] = np.einsum("ng,ngf->nf", resid[lo:hi], rx), np.einsum("ng,ngf->nf", resid[lo:hi], ix)
    u_ok = u_all[ok_ev]
    uniq_b, inv_b = np.unique(blocks[ok_ev], return_inverse=True)
    n_cl = int(uniq_b.size)
    u_cl = np.zeros((n_cl, n_f, 2), dtype=np.float64)
    np.add.at(u_cl, inv_b, u_ok)
    u_bar = np.mean(u_cl, axis=0)
    cov_m = np.einsum("nfi,nfj->fij", u_cl - u_bar[None, :, :], u_cl - u_bar[None, :, :]) / float(max(1, n_cl * (n_cl - 1)))
    sc = np.zeros(n_f, dtype=np.float64)
    for fi in range(n_f):
        cm = 0.5 * (cov_m[fi] + cov_m[fi].T)
        eigs, vecs = np.linalg.eigh(cm)
        if float(eigs[-1]) <= 1e-24:
            continue
        keep = eigs > 1e-10 * float(eigs[-1])
        proj = vecs[:, keep].T @ u_bar[fi]
        sc[fi] = float(np.sum((proj * proj) / eigs[keep]))
    ord_i, i103 = np.argsort(-sc), int(np.argmin(np.abs(periods - 10.3)))
    return {
        "n_grid_points": n_f, "peak_period_bp": float(periods[ord_i[0]]),
        "peak_score_stat": round(float(sc[ord_i[0]]), 2), "score_stat_at_10p3_bp": round(float(sc[i103]), 2),
        "top5": [{"period_bp": float(periods[i]), "score_stat": round(float(sc[i]), 2)} for i in ord_i[:5]],
        "grid_periods_bp": [float(x) for x in periods], "grid_score_stats": [round(float(x), 2) for x in sc],
    }


def _phase_transfer_1param(src_arm: str, tgt_arm: str, obj1_json: Mapping[str, Any], ceilings: Mapping[str, Any], guard: SplitGuard) -> dict[str, Any]:
    """Transfer ONLY fitted source phase (0/90/180/270 deg) with 1 free non-negative amplitude."""
    ck, _, sharp_f, min_r = ARM_CFG[tgt_arm]
    coh = P.load_single_species_cohort(tgt_arm, guard, min_window_reads=min_r, sharp_tss_only=sharp_f)
    if coh is None:
        return {"status": "MISSING_COHORT"}
    offs = coh["offsets_w"]
    rf = P.build_rotational_features(coh["seqs"], coh["core_holes"], model_variant="m2", regime="4A", offsets_bp=offs, feature_scales=[1.0] * 5)
    vm = rf["valid_mask"]
    rt = P.route_from_ceiling(ceilings[ck], is_chemical_calib=ARM_CFG[tgt_arm][1])
    psf = P.resolve_psf_kernel(offs, model_variant="m2", regime="4A", sigma_meas_bp=rt["sigma_meas_mono_bp"], a_dw_emp=rt["a_dw_emp_mono"], is_chemical_calib=True)
    p0 = P.fit_nested_baselines(coh["seqs"], coh["core_holes"], coh["counts_w"], offs, tss_breadth_bp=coh["tss_breadth_bp"], utr5_len_bp=coh["utr5_len_bp"], psf_kernel=psf, valid_mask=vm)["b3_fit"]["p0_lat"]
    src_rec = obj1_json[src_arm]
    b_src = np.asarray(src_rec["beta"], dtype=np.float64) / np.maximum(np.asarray(src_rec["feature_scales"], dtype=np.float64), 1e-12)
    src_ph = float(math.atan2(b_src[-1], b_src[-2]))
    z = rf["rot_features"][:, :, -2:]
    z = z / max(float(np.std(z[vm])), 1e-6)
    angles: dict[str, dict[str, float]] = {}
    for dphi in (0, 90, 180, 270):
        ang = src_ph + math.radians(dphi)
        feat = (z[:, :, 0] * math.cos(ang) + z[:, :, 1] * math.sin(ang))[:, :, None]
        ft = fit_rotational_beta(p0, feat, coh["counts_w"], psf_kernel=psf, valid_mask=vm, nonneg_env=True)
        cv = P._block_cv_gain(p0, feat, coh["counts_w"], coh["block_ids"], psf_kernel=psf, valid_mask=vm, nonneg_env=True)
        angles[f"{dphi}deg"] = {"cv5_oof_g_nats": round(float(cv), 6), "fitted_amp": round(float(ft["beta"][0]), 4), "in_sample_g_nats": round(float(ft["mean_g_nats"]), 6)}
    own = fit_rotational_beta(p0, z, coh["counts_w"], psf_kernel=psf, valid_mask=vm, nonneg_env=False)
    cv_own = P._block_cv_gain(p0, z, coh["counts_w"], coh["block_ids"], psf_kernel=psf, valid_mask=vm, nonneg_env=False)
    return {
        "source_arm": src_arm, "target_arm": tgt_arm, "n_promoters": len(coh["seqs"]),
        "source_phase_rad": round(src_ph, 4), "angles": angles,
        "target_own_2param_cv5_g_nats": round(float(cv_own), 6),
        "target_own_2param_phase_rad": round(float(math.atan2(own["beta"][1], own["beta"][0])), 4),
    }


def _compute_best_case_kl_and_variance(p4_var: Mapping[str, Any], ceilings: Mapping[str, Any], guard: SplitGuard) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compute Steer 246 best-case KL table AND Steer 249 PAIR_YEA_02_PE variance decomposition."""
    packs = p4_var["frozen_out_of_clade_betas"]
    obj2_j, obj4_j = p4_var["objective_2_zero_shot_transfer"], p4_var["objective_4_frame_h_evolutionary"]
    kl_obj2: dict[str, Any] = {}
    for arm, ck, pk, mr in (
        ("spar_pe_mono", "YEA_SPAR_GSE71929_PE", "non_fungi_4b", 25.0),
        ("smik_pe_mono", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", 25.0),
        ("crei_invivo_mono", "C01_crei_invivo", "opisthokonta_4b", 15.0),
        ("mmul_cd4_cut73", "mmul_microc_cut73_cd4_active", "non_mammal_4b", 10.0),
        ("cfam_cd4_cut73", "cfam_microc_cut73_cd4_active", "non_mammal_4b", 10.0),
    ):
        coh = P.load_single_species_cohort(arm, guard, min_window_reads=mr)
        if coh is None or arm not in obj2_j:
            continue
        offs = coh["offsets_w"]
        sig = P.route_from_ceiling(ceilings[ck])["sigma_meas_mono_bp"]
        rf = P.build_rotational_features(coh["seqs"], coh["core_holes"], model_variant="m2", regime="4B", offsets_bp=offs, feature_scales=packs[pk]["feature_scales"])
        vm = rf["valid_mask"]
        psf = P.resolve_psf_kernel(offs, model_variant="m2", regime="4B", sigma_meas_bp=sig)
        p0 = P.fit_nested_baselines(coh["seqs"], coh["core_holes"], coh["counts_w"], offs, tss_breadth_bp=coh["tss_breadth_bp"], utr5_len_bp=coh["utr5_len_bp"], psf_kernel=psf, valid_mask=vm)["b3_fit"]["p0_lat"]
        b = np.asarray(packs[pk]["beta_raw"], dtype=np.float64)
        q0 = predict_rotational_p1(p0, rf["rot_features"], np.zeros_like(b), psf_kernel=psf, valid_mask=vm)[1]
        q1 = predict_rotational_p1(p0, rf["rot_features"], b, psf_kernel=psf, valid_mask=vm)[1]
        best = float(np.mean(P._kl_rows(q1, q0)))
        se = float(obj2_j[arm]["cluster_se"]["se_2way"])
        kl_obj2[arm] = {
            "n_promoters": int(obj2_j[arm]["n_promoters"]), "observed_g_nats": float(obj2_j[arm]["mean_g_nats"]),
            "se_2way": round(se, 6), "best_case_gain_if_model_true_nats": round(best, 6),
            "practical_floor_nats": 0.005, "floor_over_best_case_ratio": round(0.005 / best, 2),
            "best_case_in_se_units": round(best / se, 3), "mde80_nats": round(2.80 * se, 6),
        }

    # Load matched half-replicate mono profiles from spar_dev.npz & smik_dev.npz with SplitGuard
    sp_a_p = check_path_allowed(P.STAGED_ROOT / "chlamy_yeast" / "spar_dev.npz")
    sp_b_p = check_path_allowed(P.STAGED_ROOT / "chlamy_yeast" / "smik_dev.npz")
    fh_p = check_path_allowed(P.STAGED_ROOT / "chlamy_yeast" / "frame_h_yeast_pairs_dev.npz")
    da_np, db_np, fh_np = np.load(sp_a_p, allow_pickle=False), np.load(sp_b_p, allow_pickle=False), np.load(fh_p, allow_pickle=False)
    for sp, arr in (("spar", da_np["chrom"]), ("smik", db_np["chrom"]), ("spar", fh_np["PAIR_YEA_02_PE__chrom_a"]), ("smik", fh_np["PAIR_YEA_02_PE__chrom_b"])):
        for ch in np.unique(arr.astype(str)):
            guard.require_dev_chrom(sp, str(ch))

    def _row_mean_pos(h: np.ndarray, offs: np.ndarray) -> np.ndarray:
        s = np.sum(h, axis=1)
        out = np.full(h.shape[0], np.nan, dtype=np.float64)
        ok = s > 0.0
        out[ok] = (h[ok] / s[ok, None]) @ offs
        return out

    offs_a, h1a = P._window_slice(da_np["offsets_bp"], da_np["pe_mono_h1"])
    _, h2a = P._window_slice(da_np["offsets_bp"], da_np["pe_mono_h2"])
    offs_b, h1b = P._window_slice(db_np["offsets_bp"], db_np["pe_mono_h1"])
    _, h2b = P._window_slice(db_np["offsets_bp"], db_np["pe_mono_h2"])
    diff_h_a, diff_h_b = _row_mean_pos(h1a, offs_a) - _row_mean_pos(h2a, offs_a), _row_mean_pos(h1b, offs_b) - _row_mean_pos(h2b, offs_b)
    ga_idx = {str(g): i for i, g in enumerate(da_np["gene_id"].astype(str))}
    gb_idx = {str(g): i for i, g in enumerate(db_np["gene_id"].astype(str))}

    pfx = "PAIR_YEA_02_PE__"
    fh_ya_all = P._window_slice(fh_np[f"{pfx}offsets_bp"], fh_np[f"{pfx}hist_a_pe_mono"])[1]
    fh_yb_all = P._window_slice(fh_np[f"{pfx}offsets_bp"], fh_np[f"{pfx}hist_b_pe_mono"])[1]
    sa_all, sb_all = fh_np[f"{pfx}seq_a"].astype(str), fh_np[f"{pfx}seq_b"].astype(str)
    dtss_all = fh_np[f"{pfx}delta_tss_bp"].astype(np.float64)
    const_all = fh_np[f"{pfx}constitutive_scer_dev"] == 1
    gids_a_all, gids_b_all = fh_np[f"{pfx}gene_id_a"].astype(str), fh_np[f"{pfx}gene_id_b"].astype(str)

    kl_obj4: dict[str, Any] = {}
    var_decomp: dict[str, Any] = {}
    for trk, strat, mr, reg, pk in (
        ("mono", "constitutive", 25.0, "4B", "non_fungi_4b"),
        ("mono", "all", 25.0, "4B", "non_fungi_4b"),
        ("core", "constitutive", 15.0, "4A", "non_fungi_4a"),
    ):
        d = P.load_frame_h_pair_cohort("PAIR_YEA_02_PE", guard, track=trk, stratum=strat, min_reads_each=mr)
        if d is None:
            continue
        offs = d["offsets_w"]
        sig_a = P.route_from_ceiling(ceilings["YEA_SPAR_GSE71929_PE"])["sigma_meas_mono_bp" if trk == "mono" else "sigma_meas_core_bp"]
        sig_b = P.route_from_ceiling(ceilings["YEA_SMIK_GSE71929_PE"])["sigma_meas_mono_bp" if trk == "mono" else "sigma_meas_core_bp"]
        rfa = P.build_homologous_rotational_features(d["seq_a"], d["union_core_holes"], d["col_to_phys_a_w20_160"], model_variant="m2", regime=reg, offsets_w=offs, feature_scales=packs[pk]["feature_scales"])
        rfb = P.build_homologous_rotational_features(d["seq_b"], d["union_core_holes"], d["col_to_phys_b_w20_160"], model_variant="m2", regime=reg, offsets_w=offs, feature_scales=packs[pk]["feature_scales"])
        ka = P.resolve_psf_kernel(offs, model_variant="m2", regime=reg, sigma_meas_bp=sig_a)
        kb = P.resolve_psf_kernel(offs, model_variant="m2", regime=reg, sigma_meas_bp=sig_b)
        vm = rfa["valid_mask"] & rfb["valid_mask"]
        ya_m, yb_m = np.where(vm, d["y_a"], 0.0), np.where(vm, d["y_b"], 0.0)
        p0a = P.fit_nested_baselines(d["seq_a"], d["union_core_holes"], ya_m, offs, tss_offsets_bp=d["c_tss_a"], psf_kernel=ka, valid_mask=vm)["b3_fit"]["p0_lat"]
        p0b = P.fit_nested_baselines(d["seq_b"], d["union_core_holes"], yb_m, offs, tss_offsets_bp=d["c_tss_b"], psf_kernel=kb, valid_mask=vm)["b3_fit"]["p0_lat"]
        sw = score_frame_h_evolutionary_swap(offsets_bp=offs, y_counts_a=ya_m, y_counts_b=yb_m, p0_lat_a=p0a, p0_lat_b=p0b, rot_features_a=rfa["rot_features"], rot_features_b=rfb["rot_features"], beta=np.asarray(packs[pk]["beta_raw"], dtype=np.float64), psf_kernel_a=ka, psf_kernel_b=kb, valid_mask=vm)
        fin = np.isfinite(sw["delta_g_evo"])
        best = float(np.nanmean(0.5 * (P._kl_rows(sw["p1_a"][fin], sw["p1_a_from_b"][fin]) + P._kl_rows(sw["p1_b"][fin], sw["p1_b_from_a"][fin]))))
        out_k = f"PAIR_YEA_02_PE__{trk}__{strat}"
        se = float(obj4_j[out_k]["cluster_se_delta_g"]["se_2way"]) if out_k in obj4_j else float("nan")
        sd_pred = float(np.nanstd(sw["delta_mu_swap_rot"][fin], ddof=1))
        max_pred = float(np.nanmax(np.abs(sw["delta_mu_swap_rot"][fin])))
        kl_obj4[out_k] = {
            "n_pairs": int(sw["n_valid_pairs"]), "regime": reg,
            "observed_delta_g_evo_nats": round(float(sw["mean_delta_g_evo"]), 6), "se_2way": round(se, 6),
            "best_case_gain_if_model_true_nats": round(best, 6), "practical_floor_nats": 0.003,
            "floor_over_best_case_ratio": round(0.003 / best, 2) if best > 1e-12 else None,
            "best_case_in_se_units": round(best / se, 3) if (math.isfinite(se) and se > 1e-12) else None,
            "sd_delta_mu_swap_rot_bp": round(sd_pred, 4), "max_abs_delta_mu_swap_rot_bp": round(max_pred, 3),
        }
        if trk == "mono":
            keep = (np.sum(fh_ya_all, axis=1) >= mr) & (np.sum(fh_yb_all, axis=1) >= mr) & (np.char.str_len(sa_all) == 1101) & (np.char.str_len(sb_all) == 1101) & (np.abs(dtss_all) <= 30.0)
            if strat == "constitutive":
                keep &= const_all
            ix = np.flatnonzero(keep)
            ia = [ga_idx[g] for g in gids_a_all[ix] if g in ga_idx]
            ib = [gb_idx[g] for g in gids_b_all[ix] if g in gb_idx]
            dy_obs = sw["delta_y_obs"][fin]
            var_obs = float(np.nanvar(dy_obs, ddof=1))
            var_na = 0.25 * float(np.nanvar(diff_h_a[ia], ddof=1))
            var_nb = 0.25 * float(np.nanvar(diff_h_b[ib], ddof=1))
            var_noise = var_na + var_nb
            var_sig = max(0.0, var_obs - var_noise)
            sd_sig = math.sqrt(var_sig)
            var_decomp[strat] = {
                "quantity_label": "difference in window-mean position (includes occupancy changes within [+20,+160] bp)",
                "n_pairs": int(sw["n_valid_pairs"]),
                "n_matched_half_rep_spar": len(ia), "n_matched_half_rep_smik": len(ib),
                "mean_delta_mu_obs_bp": round(float(np.nanmean(dy_obs)), 3),
                "var_delta_mu_obs_bp2": round(var_obs, 3), "sd_delta_mu_obs_bp": round(math.sqrt(var_obs), 3),
                "spar_half_split_noise_var_bp2": round(var_na, 3), "smik_half_split_noise_var_bp2": round(var_nb, 3),
                "total_replicate_noise_var_bp2": round(var_noise, 3),
                "noise_subtracted_var_bp2": round(var_sig, 3), "noise_subtracted_sd_bp": round(sd_sig, 3),
                "sd_delta_mu_swap_rot_bp": round(sd_pred, 4), "max_abs_delta_mu_swap_rot_bp": round(max_pred, 3),
                "implied_r_if_model_exact_vs_noise_sub_sd": round(sd_pred / sd_sig, 4) if sd_sig > 1e-12 else None,
            }
    return {"objective_2": kl_obj2, "objective_4": kl_obj4}, var_decomp


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS Pass-48 Closure Diagnostics (Steers 245-249)")
    parser.add_argument("--p4-json", type=Path, default=DEFAULT_P4_JSON)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT_JSON)
    args = parser.parse_args(argv)

    t0 = time.time()
    check_path_allowed(args.p4_json)
    check_path_allowed(args.out)
    guard = SplitGuard()
    pos_lab_ro = verify_pos_lab_readonly(strict=True)
    ceilings = P.load_stage1a_ceilings()
    p4_var = json.loads(args.p4_json.read_text(encoding="utf-8"))["variants"]["m2"]
    obj1_j = p4_var["objective_1_calibration"]

    # (0) Steer 245: Fit vs Zero-Shot Self-Consistency across all 5 Objective-1 4A maps
    _log("Running (0) Steer-245 fit-vs-zero-shot self-consistency check...")
    self_cons: dict[str, Any] = {}
    for arm in ("spom_sharp", "scer_sharp", "hg38_hela_k562", "atha_leaf_mono", "atha_leaf_core"):
        _, _, sharp_f, min_r = ARM_CFG[arm]
        coh = P.load_single_species_cohort(arm, guard, min_window_reads=min_r, sharp_tss_only=sharp_f)
        if coh is None:
            continue
        fit_r = _eval_4a(arm, coh, ceilings, fit_beta=True, n_perm=5)
        zs_r = _eval_4a(arm, coh, ceilings, fit_beta=False, beta_frozen=fit_r["beta"], feature_scales=fit_r["feature_scales"], n_perm=5)
        j_key = OBJ1_JSON_KEY.get(arm, arm)
        diff = abs(float(fit_r["mean_g_nats"]) - float(zs_r["mean_g_nats"]))
        self_cons[j_key] = {
            "fit_mean_g_nats": float(fit_r["mean_g_nats"]), "self_zeroshot_mean_g_nats": float(zs_r["mean_g_nats"]),
            "abs_diff_nats": diff, "passed_le_1e_12": bool(diff <= 1e-12),
            "fit_use_logit_psf": bool(fit_r["use_logit_psf"]), "zeroshot_use_logit_psf": bool(zs_r["use_logit_psf"]),
        }
        del coh; gc.collect()

    # (a) Steer 248: utr5 > 234 bp Objective-1 table + (b) fine 0.1-bp period grid
    _log("Running (a) utr5 > 234 bp Objective-1 table & (b) fine 0.1-bp period grid...")
    utr_tbl, fine_tbl = {}, {}
    for arm in ("spom_sharp", "scer_sharp", "hg38_hela_k562"):
        _, _, sharp_f, min_r = ARM_CFG[arm]
        coh = P.load_single_species_cohort(arm, guard, min_window_reads=min_r, sharp_tss_only=sharp_f)
        if coh is None:
            continue
        full = _eval_4a(arm, coh, ceilings, fit_beta=True, run_rival_scan=True, n_perm=5)
        u = coh["utr5_len_bp"]
        rec: dict[str, Any] = {"all": _summarize_arm(full)}
        for tag, mask in (("utr5_161_to_234_cds_overlap", (u > 160.0) & (u <= 234.0)), ("utr5_gt_234_noncoding_window", u > 234.0)):
            if int(np.sum(mask)) < 30:
                rec[tag] = {"n_promoters": int(np.sum(mask)), "status": "INSUFFICIENT_N"}
                continue
            sub = _subset_cohort(coh, mask)
            frz = _eval_4a(arm, sub, ceilings, fit_beta=False, beta_frozen=full["beta"], feature_scales=full["feature_scales"], n_perm=5)
            refit = _eval_4a(arm, sub, ceilings, fit_beta=True, run_rival_scan=True, n_perm=5)
            rec[tag] = {"frozen_beta_score": _summarize_arm(frz), "refitted": _summarize_arm(refit)}
        utr_tbl[arm] = rec
        fine_tbl[arm] = _scan_fine_period_grid(coh, ceilings, arm)
        del coh; gc.collect()

    # (c) Steer 248: S. pombe H4S48C shifted (+1/-1) vs raw unshifted (0/0) cuts
    _log("Running (c) S. pombe shifted vs raw unshifted cuts...")
    spom_coh = P.load_single_species_cohort("spom_sharp", guard, min_window_reads=10.0, sharp_tss_only=True)
    spom_npz_p = check_path_allowed(P.STAGED_ROOT / "calib" / "spom_calib.npz")
    spom_d = np.load(spom_npz_p, allow_pickle=False)
    for ch in np.unique(spom_d["chrom"].astype(str)):
        guard.require_dev_chrom("spom", str(ch))
    keep_idx = {str(g): i for i, g in enumerate(spom_d["gene_id"].astype(str))}
    ix_sp = [keep_idx[str(g)] for g in spom_coh["gene_ids"]]
    raw_w = P._window_slice(spom_d["offsets_bp"], spom_d["chem_raw_cut_half1"])[1] + P._window_slice(spom_d["offsets_bp"], spom_d["chem_raw_cut_half2"])[1]
    spom_raw_diag = {
        "shifted_plus1_minus1": _summarize_arm(_eval_4a("spom_sharp", spom_coh, ceilings, fit_beta=True, n_perm=5)),
        "raw_unshifted_0_0": _summarize_arm(_eval_4a("spom_sharp", dict(spom_coh, counts_w=raw_w[ix_sp]), ceilings, fit_beta=True, n_perm=5)),
    }
    del spom_coh; gc.collect()

    # (d) Steer 245/248: Arabidopsis mono 4A & core 4A diagnostic (chromatin, naked zero-shot, naked own-fit)
    _log("Running (d) Arabidopsis mono & core diagnostic...")
    atha_diag: dict[str, Any] = {}
    for arm in ("atha_leaf_mono", "atha_leaf_core"):
        _, _, sharp_f, min_r = ARM_CFG[arm]
        coh = P.load_single_species_cohort(arm, guard, min_window_reads=min_r, sharp_tss_only=sharp_f)
        if coh is None:
            continue
        chrom_r = _eval_4a(arm, coh, ceilings, fit_beta=True, n_perm=5)
        nk_w = coh["extra"]["naked_counts_w"]
        nk_sub = _subset_cohort(dict(coh, counts_w=nk_w, extra={}), np.sum(nk_w, axis=1) >= 5.0)
        nk_zs = _eval_4a(arm, nk_sub, ceilings, fit_beta=False, beta_frozen=chrom_r["beta"], feature_scales=chrom_r["feature_scales"], n_perm=5)
        nk_own = _eval_4a(arm, nk_sub, ceilings, fit_beta=True, n_perm=5)
        atha_diag[OBJ1_JSON_KEY[arm]] = {
            "chromatin_fit": _summarize_arm(chrom_r),
            "naked_dna_with_chromatin_beta": _summarize_arm(nk_zs),
            "naked_dna_own_fit": _summarize_arm(nk_own),
        }
        del coh; gc.collect()

    # (e) Steer 245: Cross-map 1-param amplitude + fixed-phase transfer
    _log("Running (e) Cross-map 1-parameter amplitude + fixed-phase transfer...")
    xfer_pairs = [
        ("hg38_hela_k562", "scer_sharp"), ("hg38_hela_k562", "spom_sharp"),
        ("scer_sharp", "hg38_hela_k562"), ("scer_sharp", "spom_sharp"),
        ("spom_sharp", "scer_sharp"), ("spom_sharp", "hg38_hela_k562"),
        ("hg38_hela_k562", "spar_pe_mono"), ("hg38_hela_k562", "smik_pe_mono"),
        ("hg38_hela_k562", "atha_leaf_mono"), ("hg38_hela_k562", "crei_invivo_mono"),
        ("hg38_hela_k562", "mm10_e14_mnase"),
    ]
    phase_xfer = {f"{s}__to__{t}": _phase_transfer_1param(s, t, obj1_j, ceilings, guard) for s, t in xfer_pairs}

    # (f) Steer 246 best-case KL table + (g) Steer 249 variance decomposition
    _log("Running (f) Steer-246 best-case KL & (g) Steer-249 PAIR_YEA_02_PE variance decomposition...")
    kl_tbl, var_decomp = _compute_best_case_kl_and_variance(p4_var, ceilings, guard)

    payload = {
        "stage": "EXP_T_TSS_STAGE1_P4_PASS48_DIAGNOSTICS", "vault_final_sealed": True,
        "pos_lab_readonly_receipt": {k: pos_lab_ro[k] for k in ("n_files", "all_zero_asserts", "combined_sha256")},
        "steer245_fit_vs_zeroshot_self_consistency": self_cons, "utr5_gt_234_objective1": utr_tbl,
        "fine_period_grid_0p1bp": fine_tbl, "spom_shifted_vs_raw_unshifted_cuts": spom_raw_diag,
        "arabidopsis_mono_and_core_diagnostic": atha_diag, "cross_map_phase_transfer_1param": phase_xfer,
        "steer246_best_case_kl_vs_floors": kl_tbl, "steer249_window_mean_position_variance_decomposition": var_decomp,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "total_elapsed_sec": round(time.time() - t0, 2),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _log(f"DONE in {payload['total_elapsed_sec']}s -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
