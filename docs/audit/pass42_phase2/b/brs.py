import sys;sys.dont_write_bytecode=True
R="/home/oliver/code/weft-phase";sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import exp_a_border_range_sim as X
X._SIM_CTX=X._build_synthetic_tile_universe(seed=777)
qh=.253796;A=X._build_scenario_specs(qh);by={a["name"]:a for a in A}
J=[by[k] for k in("true_1p05_false_0pct_equal_q","true_1p05_false_0pct_uneven_qC_0p55","pure_artefact_uneven_qC_0p50","pure_artefact_uneven_qC_0p55","mixture_1p02_plus_0p030_uneven_qC_0p50","true_1p05_false_25pct_matched_obs_ratio","true_1p05_false_30pct_matched_obs_ratio")]
for f in(.05,.08,.10,.12,.15):
    q=1/(1+(1-qh)/qh*(1-f));J.append(dict(by["true_1p05_false_25pct_matched_obs_ratio"],name=f"true_1p05_false_{f}",qs=[q],qC_true=q,false_sb_frac=f))
for qc,q1 in((.58,.06),(.60,.05)):
    qs,ws=X._two_class_mixture_for_qC(qh,qc,q1);J.append(dict(by["pure_artefact_uneven_qC_0p55"],name=f"pure_artefact_qC_{qc}",qs=list(qs),ws=list(ws),qC_true=qc,g_L=.065,g_R=.065))
qs,ws=X._two_class_mixture_for_qC(qh,.55,.06);J.append(dict(by["pure_artefact_uneven_qC_0p55"],name="mix_1.03+.03_qC.55",or_true=1.03,qs=list(qs),ws=list(ws),g_L=.03,g_R=.03))
for k,j in enumerate(J):
    o=X._run_one_scenario((j,60,555_000+k*1000));print(o["name"],o["ruling_a_counts"],"old PASS",o["pre_ruling_a_equal_q_fractions"]["PASS"],"q",o["means"]["q_hat_obs"],"ORc",o["means"]["or_concordant"],o["elapsed_sec"],flush=True)
