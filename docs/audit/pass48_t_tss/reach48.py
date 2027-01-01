"""Pass 48: Objective 2 and 4 with and without the extra zero-shot blur (everything else the builder's code)."""
import json, sys
from pathlib import Path
REPO = Path("/home/oliver/code/weft-phase"); sys.path.insert(0, str(REPO))
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.guard import SplitGuard
G = SplitGuard(); C = P.load_stage1a_ceilings(); V = json.load(open(REPO/"results/t_tss/p4_dev_calibration_and_discovery.json"))["variants"]["m2"]; PK = V["frozen_out_of_clade_betas"]
orig = P._apply_logit_psf; MODE = {"builder blur": orig, "no extra blur": lambda o, r, **k: (r, False)}
if sys.argv[1] == "obj2":
    a, ck, clade, mr = {"spar": ("spar_pe_mono", "YEA_SPAR_GSE71929_PE", "non_fungi", 25.), "smik": ("smik_pe_mono", "YEA_SMIK_GSE71929_PE", "non_fungi", 25.), "crei": ("crei_invivo_mono", "C01_crei_invivo", "opisthokonta", 15.)}[sys.argv[2]]
    c = P.load_single_species_cohort(a, G, min_window_reads=mr); rt = P.route_from_ceiling(C[ck])
    for reg in ("4B", "4A"):
        pk = PK[f"{clade}_{reg.lower()}"]; rec = V["objective_2_zero_shot_transfer"][a if reg == "4B" else f"{a}__4a_diag"]
        for nm, f in MODE.items():
            P._apply_logit_psf = f
            r = P.evaluate_single_species_arm(c, model_variant="m2", regime=reg, sigma_meas_bp=rt["sigma_meas_mono_bp"], a_dw_emp=rt["a_dw_emp_mono"], is_chemical_calib=False, beta_frozen=pk["beta_raw"], feature_scales=pk["feature_scales"], n_perm=199, run_rival_scan=False, seed=20261231)
            print(f"{a:17s}{reg} {nm:14s} g={r['mean_g_nats']:+.6f} t={r['cluster_se']['t_stat']:+.2f} b4p={r['nulls']['b4_swap_p_one_sided']:.3f} [committed {rec['mean_g_nats']:+.6f}]", flush=True)
else:
    import inspect; print(inspect.signature(P.evaluate_frame_h_pair_arm))
