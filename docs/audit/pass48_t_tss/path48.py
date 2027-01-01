"""Pass 48: fit path vs zero-shot path. `_apply_logit_psf` adds a blur of width sigma_meas only when fit_beta=False.
self <arm>   : score a map with its OWN beta through each path
naked <arm>  : Arabidopsis naked DNA with the chromatin beta through each path
dir <src> <arm>: take only the fitted PHASE of a chemical map, one free amplitude >=0 (block CV), same kernel rule as the chemical maps"""
import json, math, sys
from pathlib import Path
import numpy as np
REPO = Path("/home/oliver/code/weft-phase"); sys.path.insert(0, str(REPO))
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.forecast_softmax import fit_rotational_beta
from investigations.tree_of_life.t_tss.ceiling_and_gates import _stratified_donor_permutation
from investigations.tree_of_life.t_tss.guard import SplitGuard
G = SplitGuard(); C = P.load_stage1a_ceilings(); V = json.load(open(REPO/"results/t_tss/p4_dev_calibration_and_discovery.json"))["variants"]["m2"]["objective_1_calibration"]
CFG = {"spom_sharp": ("spom_sharp", True, True, 10.), "scer_sharp": ("scer_sharp", True, True, 10.), "hg38_hela_k562": ("hg38_hela_chem_k562_anchors_dev", True, False, 5.), "atha_leaf_mono": ("atha_leaf", False, False, 15.), "atha_leaf_core": ("atha_leaf", False, False, 10.), "spar_pe_mono": ("YEA_SPAR_GSE71929_PE", False, False, 25.), "smik_pe_mono": ("YEA_SMIK_GSE71929_PE", False, False, 25.), "crei_invivo_mono": ("C01_crei_invivo", False, False, 15.), "mm10_e14_mnase": ("mm10_e14_mnase_sharp_tss_dev", False, False, 15.)}
KEY = {"atha_leaf_mono": "atha_leaf_mono_4a", "atha_leaf_core": "atha_leaf_core_bias_demo"}
orig = P._apply_logit_psf
def setp(builder): P._apply_logit_psf = orig if builder else (lambda o, r, **k: (r, False))
case = sys.argv[1]
def rt(a): return P.route_from_ceiling(C[CFG[a][0]], is_chemical_calib=CFG[a][1])
def score(a, c, b, sc):
    r = rt(a); s = "core" if "core" in a else "mono"
    x = P.evaluate_single_species_arm(c, model_variant="m2", regime="4A", sigma_meas_bp=r[f"sigma_meas_{s}_bp"], a_dw_emp=r[f"a_dw_emp_{s}"], is_chemical_calib=CFG[a][1], beta_frozen=b, feature_scales=sc, n_perm=49, run_rival_scan=False)
    return f"g={x['mean_g_nats']:+.6f} t={x['cluster_se']['t_stat']:+.2f} turn={x['mean_g_turn_nats']:+.6f} reg={x['mean_g_reg_nats']:+.6f} b4p={x['nulls']['b4_swap_p_one_sided']:.2f} extra_blur={x['use_logit_psf']}"
if case in ("self", "naked"):
    a = sys.argv[2]; c = P.load_single_species_cohort(a, G, min_window_reads=CFG[a][3], sharp_tss_only=CFG[a][2]); rec = V[KEY.get(a, a)]
    if case == "naked":
        nk = c["extra"]["naked_counts_w"]; ix = np.flatnonzero(nk.sum(1) >= 5); n = nk.shape[0]
        c = {k: ([v[i] for i in ix] if isinstance(v, list) else v[ix] if isinstance(v, np.ndarray) and v.shape[0] == n else v) for k, v in dict(c, counts_w=nk, extra={}).items()}
    for nm, bd in (("builder zero-shot path", True), ("same path as the fit  ", False)):
        setp(bd); print(f"{case} {a:16s} {nm}: {score(a, c, rec['beta'], rec['feature_scales'])}   [committed fit g={rec['mean_g_nats']:+.6f}]", flush=True)
else:
    src, a = sys.argv[2], sys.argv[3]; c = P.load_single_species_cohort(a, G, min_window_reads=CFG[a][3], sharp_tss_only=CFG[a][2]); o = c["offsets_w"]
    rf = P.build_rotational_features(c["seqs"], c["core_holes"], model_variant="m2", regime="4A", offsets_bp=o, feature_scales=[1.] * 5); vm = rf["valid_mask"]; r = rt(a)
    psf = P.resolve_psf_kernel(o, model_variant="m2", regime="4A", sigma_meas_bp=r["sigma_meas_mono_bp"], a_dw_emp=r["a_dw_emp_mono"], is_chemical_calib=True)
    p0 = P.fit_nested_baselines(c["seqs"], c["core_holes"], c["counts_w"], o, tss_breadth_bp=c["tss_breadth_bp"], utr5_len_bp=c["utr5_len_bp"], psf_kernel=psf, valid_mask=vm)["b3_fit"]["p0_lat"]
    b = np.asarray(V[src]["beta"]) / np.asarray(V[src]["feature_scales"]); ph = math.atan2(b[-1], b[-2]); z = rf["rot_features"][:, :, -2:]; z = z / z[vm].std()
    res = []
    for dphi in (0, 90, 180, 270):
        f = (z[:, :, 0] * math.cos(ph + math.radians(dphi)) + z[:, :, 1] * math.sin(ph + math.radians(dphi)))[:, :, None]
        ft = fit_rotational_beta(p0, f, c["counts_w"], psf_kernel=psf, valid_mask=vm, nonneg_env=True)
        cv = P._block_cv_gain(p0, f, c["counts_w"], c["block_ids"], psf_kernel=psf, valid_mask=vm, nonneg_env=True); res.append(f"{dphi}deg cv={cv:+.6f}(amp {ft['beta'][0]:.3f})")
        if dphi == 0: f0, b0, obs = f, ft["beta"][0], ft["mean_g_nats"]
    own = fit_rotational_beta(p0, z, c["counts_w"], psf_kernel=psf, valid_mask=vm); cvo = P._block_cv_gain(p0, z, c["counts_w"], c["block_ids"], psf_kernel=psf, valid_mask=vm, nonneg_env=False)
    print(f"phase of {src} ({ph:+.2f}) on {a} N={len(c['seqs'])}: " + " | ".join(res) + f" || own 2-par fit cv={cvo:+.6f} phase={math.atan2(own['beta'][1], own['beta'][0]):+.2f}", flush=True)
