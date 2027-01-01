"""Pass 48, Objectives 2/4: what gain could the frozen 4B model reach if it were exactly right? plus variance split."""
import json, sys
from pathlib import Path
import numpy as np
REPO = Path("/home/oliver/code/weft-phase"); sys.path.insert(0, str(REPO))
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.forecast_softmax import score_frame_h_evolutionary_swap, predict_rotational_p1
from investigations.tree_of_life.t_tss.guard import SplitGuard
P._apply_logit_psf = lambda o, r, **k: (r, False)
G = SplitGuard(); C = P.load_stage1a_ceilings(); V = json.load(open(REPO/"results/t_tss/p4_dev_calibration_and_discovery.json"))["variants"]["m2"]; PK = V["frozen_out_of_clade_betas"]
kl = lambda p, q: np.sum(p * (np.log(np.maximum(p, 1e-300)) - np.log(np.maximum(q, 1e-300))), axis=1)
case = sys.argv[1]
if case == "obj2":
    arm, ck, pk, mr = {"spar": ("spar_pe_mono", "YEA_SPAR_GSE71929_PE", "non_fungi_4b", 25.), "smik": ("smik_pe_mono", "YEA_SMIK_GSE71929_PE", "non_fungi_4b", 25.), "crei": ("crei_invivo_mono", "C01_crei_invivo", "opisthokonta_4b", 15.), "cfam": ("cfam_cd4_cut73", "cfam_microc_cut73_cd4_active", "non_mammal_4b", 10.), "mmul": ("mmul_cd4_cut73", "mmul_microc_cut73_cd4_active", "non_mammal_4b", 10.)}[sys.argv[2]]
    c = P.load_single_species_cohort(arm, G, min_window_reads=mr); sg = P.route_from_ceiling(C[ck])["sigma_meas_mono_bp"]; o = c["offsets_w"]
    rf = P.build_rotational_features(c["seqs"], c["core_holes"], model_variant="m2", regime="4B", offsets_bp=o, feature_scales=PK[pk]["feature_scales"]); vm = rf["valid_mask"]; psf = P.resolve_psf_kernel(o, model_variant="m2", regime="4B", sigma_meas_bp=sg)
    p0 = P.fit_nested_baselines(c["seqs"], c["core_holes"], c["counts_w"], o, tss_breadth_bp=c["tss_breadth_bp"], utr5_len_bp=c["utr5_len_bp"], psf_kernel=psf, valid_mask=vm)["b3_fit"]["p0_lat"]
    b = np.asarray(PK[pk]["beta_raw"]); q0 = predict_rotational_p1(p0, rf["rot_features"], 0 * b, psf_kernel=psf, valid_mask=vm)[1]; q1 = predict_rotational_p1(p0, rf["rot_features"], b, psf_kernel=psf, valid_mask=vm)[1]
    a = V["objective_2_zero_shot_transfer"][arm]; m = float(np.mean(kl(q1, q0))); se = a["cluster_se"]["se_2way"]
    print(f"{arm}: observed g={a['mean_g_nats']:+.6f} se={se:.6f} | gain if model exactly true={m:.6f} floor=0.005 ({0.005/m:.0f}x above the best case) | MDE80={2.80*se:.6f}")
else:
    strat, trk, mr = sys.argv[2], sys.argv[3], float(sys.argv[4]); reg, pk = ("4B", "non_fungi_4b") if trk == "mono" else ("4A", "non_fungi_4a")
    d = P.load_frame_h_pair_cohort("PAIR_YEA_02_PE", G, track=trk, stratum=strat, min_reads_each=mr); o = d["offsets_w"]
    s = [P.route_from_ceiling(C[k])["sigma_meas_mono_bp" if trk == "mono" else "sigma_meas_core_bp"] for k in ("YEA_SPAR_GSE71929_PE", "YEA_SMIK_GSE71929_PE")]
    F = []; K = []
    for x, sg in zip("ab", s):
        r = P.build_homologous_rotational_features(d[f"seq_{x}"], d["union_core_holes"], d[f"col_to_phys_{x}_w20_160"], model_variant="m2", regime=reg, offsets_w=o, feature_scales=PK[pk]["feature_scales"])
        f, lp = P._apply_logit_psf(o, r["rot_features"], model_variant="m2", regime=reg, sigma_meas_bp=sg); F.append((f, r["valid_mask"])); K.append(P.resolve_psf_kernel(o, model_variant="m2", regime="4B" if lp else reg, sigma_meas_bp=sg))
    vm = F[0][1] & F[1][1]; y = [np.where(vm, d[k], 0.) for k in ("y_a", "y_b")]
    p0 = [P.fit_nested_baselines(d[f"seq_{x}"], d["union_core_holes"], y[i], o, tss_offsets_bp=d[f"c_tss_{x}"], psf_kernel=K[i], valid_mask=vm)["b3_fit"]["p0_lat"] for i, x in enumerate("ab")]
    sw = score_frame_h_evolutionary_swap(offsets_bp=o, y_counts_a=y[0], y_counts_b=y[1], p0_lat_a=p0[0], p0_lat_b=p0[1], rot_features_a=F[0][0], rot_features_b=F[1][0], beta=np.asarray(PK[pk]["beta_raw"]), psf_kernel_a=K[0], psf_kernel_b=K[1], valid_mask=vm)
    best = float(np.nanmean(.5 * (kl(sw["p1_a"], sw["p1_a_from_b"]) + kl(sw["p1_b"], sw["p1_b_from_a"])))); dy = sw["delta_y_obs"]; n = sw["n_valid_pairs"]
    se = V["objective_4_frame_h_evolutionary"][f"PAIR_YEA_02_PE__{trk}__{strat}"]["cluster_se_delta_g"]["se_2way"]
    print(f"PAIR_YEA_02_PE {trk} {strat} N={n}: observed dg={sw['mean_delta_g_evo']:+.6f} se={se:.6f} | dg if model exactly true={best:.6f} (power {best/se:.2f} SE) floor=0.003 ({0.003/best:.0f}x best case)")
    print(f"   SD(pred shift)={np.nanstd(sw['delta_mu_swap_rot'],ddof=1):.3f} max={np.nanmax(abs(sw['delta_mu_swap_rot'])):.2f} | var(muA-muB)={np.nanvar(dy,ddof=1):.1f} sd={np.nanstd(dy,ddof=1):.2f} mean={np.nanmean(dy):+.2f}")
