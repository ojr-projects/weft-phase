# Recompute every Order 2 / Order 3 summary from per-draw records.
import json,math,numpy as np
from collections import Counter
from scipy.stats import binomtest
R="/home/oliver/code/weft-phase/results/"
A=json.load(open(R+"tol_exp_a_null_calibration.json"));B=json.load(open(R+"tol_exp_a_power_waterfall.json"))
def W(k,n,z=1.959963984540054):
    p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z/d*math.sqrt(p*(1-p)/n+z*z/4/n/n);return max(0,c-h),min(1,c+h)
bad=[];chk=0
def eq(a,b,t,l):
    global chk;chk+=1
    if (a!=b) if t==0 else abs(a-b)>t: bad.append((l,a,b))
sb=A["step_b_full_scale_calibration"];nrec=0;conv=0;tab={};seeds=Counter()
for n,v in sb.items():
    for m,e in v["by_mask"].items():
        r=e["per_draw_records"];nrec+=len(r);conv+=sum(not x["converged"] for x in r);L=n+"/"+m
        eq([x["seed"] for x in r],v["draw_seeds"],0,L+" seeds")
        if m=="pm10": seeds.update(x["seed"] for x in r)
        eq([x["p_col1"] for x in r],e["p_col1_values_for_qq"],0,L+" qq")
        ks=[sum(x[f"col{i}"] for x in r) for i in range(1,6)];tab[L]=ks
        for i,(k,c) in enumerate(zip(ks,e["columns"].values())):
            eq(k,c["k"],0,L+f" col{i+1}");eq(k/len(r),c["rate"],1e-5,L+"rate")
            for a,b in zip(W(k,len(r)),c["wilson_ci95_approx"]):eq(a,b,2e-5,L+"ci")
        eq(sum(x["p_col1"]<=.025 for x in r),ks[0],0,L+" p->col1")
        for x in r:
            if not(x["col1"]>=x["col2"]>=x["col3"]>=x["col4"]>=x["col5"]):bad.append((L,"not cumulative",x["draw_idx"]))
        cc=e["calibration_checks"];eq(cc["col1_binom_two_sided_p"],binomtest(ks[0],len(r),.025).pvalue,1e-6,L+"binom")
        eq(cc["col1_binom_p_ge_0p01"],binomtest(ks[0],len(r),.025).pvalue>=.01,0,L);eq(cc["col5_upper_ci_le_0p025"],W(ks[4],len(r))[1]<=.025,0,L)
        d=e["diagnostics"];eq(d["col1_mean_or_hat"],np.mean([x["or_hat"] for x in r]),2e-5,L+"or");eq(d["col1_mean_deff_100kb"],np.mean([x["deff_col1"] for x in r]),2e-4,L+"deff");eq(d["col1_median_abs_z_block"],np.median([abs(x["z_col1"]) for x in r]),2e-4,L+"z")
        if "border_gate_diagnostics" in e:
            g=e["border_gate_diagnostics"];st=Counter(x["border_status"] for x in r);eq(dict(st),g["status_counts"],0,L+"status")
            for a,b in(("q_hat","mean_q_hat"),("or_L","mean_or_left_only"),("or_R","mean_or_right_only"),("or_C","mean_or_concordant"),("or_corr","mean_or_corrected"),("art_share_corr","mean_artefact_share_corr")):eq(np.mean([x[a] for x in r]),g[b],1e-4,L+b)
            asy=sum(x["p_LR"]<=.025 for x in r);eq(asy,g["fail_a_asym_count"],0,L+"asym")
            # independently recompute share and corr from stored ORs and the b rule
            for x in r:
                bl,br,bc=[math.log(x[k]) for k in("or_L","or_R","or_C")];q=x["q_hat"];av=(bl+br)/2
                sh=2*(1-q)*(bc-av)/bc;eq(sh,x["art_share_corr"],6e-3,L+"share");eq(math.exp(2*(1-q)*av-(1-2*q)*bc),x["or_corr"],5e-5,L+"corr")
                bf=(x["art_share_corr"]>=.5 and x["p_cd"]<=.025)
                if x["border_status"]=="FAIL_BORDER_ARTEFACT" and not(bf or x["p_LR"]<=.025):bad.append((L,"unexplained FAIL",x["draw_idx"]))
print("ORDER2 records",nrec,"nonconverged",conv,"cells",len(tab),"Col5 all 0:",all(k[4]==0 for k in tab.values()),"dup seeds",[s for s,c in seeds.items() if c>1][:3])
for k,v in tab.items():print("  ",k,v,"binom %.4f"%binomtest(v[0],160,.025).pvalue if "S1" in k or "S2" in k or "E31" in k else "",min([x["art_share_corr"] for x in sb[k.split("/")[0]]["by_mask"][k.split("/")[1]]["per_draw_records"]]) if "art_share_corr" in sb[k.split("/")[0]]["by_mask"][k.split("/")[1]]["per_draw_records"][0] else "")
bo=A["broken_oracles_full_scale"];o3=bo["oracle3_unclustered_se"];eq(sum(p<=.025 for p in o3["sigma2p0_p_values"]),o3["sigma2p0_stress_f0"]["k"],0,"o3")
print("oracles",{k:v for k,v in o3.items() if k!="sigma2p0_p_values"},bo["oracle2_pm4_mask"]["frozen_pm10_same_draws_blk100k"])
from scipy.stats import norm
print("O3 rate exact lower CI 6/100:",binomtest(6,100,.025).pvalue,"one-sided",binomtest(6,100,.025,alternative="greater").pvalue,"8/100",binomtest(8,100,.025).pvalue,"McNemar-ish frozen 1 vs 6")
V=A["calibration_verdicts"];sa=A["step_a_population_bias_audit"]["models"]["X_order4_20col"]
mxb=max(abs(sa[t][m]["or_bias"]-1) for t in("S1_motif_shoulder_plus_recov","S2_nonlin_epistatic_plus_recov","E31_published_pm15_only") for m in("pm10","pm7","pm8","pm15"))
nn=("Null_S1","Null_S2","Null_E31","Null_Border_Sym","Null_Border_Asym","Mix_1p02_0p03")
ag=all(W(tab[n+"/"+m][4],160)[1]<=.025 for n in nn for m in("pm10","pm7","pm8","pm15")) and mxb<=.005 and all(binomtest(tab[n+"/"+m][0],160,.025).pvalue>=.01 for n in nn[:3] for m in("pm10","pm7","pm8","pm15")) and o3["sigma2p0_stress_f0"]["wilson_ci95_approx"][0]>.025 and .06>2*max(o3["sigma2p0_frozen_blk100k_same_draws"]["rate"],.005)
print("max |bias|",mxb,"recomputed all-gates",ag,"stored",V["all_order2_calibration_gates_pass"])
nd=sum(W(tab[n+"/"+m][0],160)[1]<=.06 for n in nn[:3] for m in("pm10","pm7","pm8","pm15"));print("cells meeting OLD 0.060 upper-CI bar:",nd,"of 12")
pts=A["boundary_score_vs_refit_parity"]["points"];print("refit pts",len(pts),list(pts[0]));nat=[p for p in pts if p["stored_p_col1"] is not None]
print("natural",len(nat),"max replay",max(p["abs_replay_p_diff"] for p in nat));idx={(n,x["seed"]):x["p_col1"] for n in sb for x in sb[n]["by_mask"]["pm10"]["per_draw_records"]}
print("label p matches stored rec",sum(abs(idx[(p["source"].split("_draw")[0],p["seed"])]-p["stored_p_col1"])<2e-6 for p in nat),"expected natural in window",sum(.005<=x["p_col1"]<=.1 for n in("Null_S1","Null_S2") for x in sb[n]["by_mask"]["pm10"]["per_draw_records"]))
print("agree blk",sum(p["decision_agrees_blk100k_0p025"] for p in pts),"model",sum(p["decision_agrees_model_0p025"] for p in pts),"max db",max(p["abs_beta_diff"] for p in pts))
# ORDER 3
n3=0;cf=0;P={}
for t,sc in B["waterfall_by_tail"].items():
    for s,v in sc.items():
        for m,e in v["by_mask"].items():
            r=e["per_draw_records"];n3+=len(r);cf+=sum(not x["converged"] for x in r);ks=[sum(x[f"col{i}"] for x in r) for i in range(1,6)];P[t,s,m]=(ks,r)
            for i,(k,c) in enumerate(zip(ks,e["waterfall"].values())):
                eq(k,c["pass_count"],0,(t,s,m,i+1));[eq(a,b,2e-3,(t,s,m,"ci")) for a,b in zip(W(k,len(r)),c["wilson_ci95_approx"])]
            eq(sum(x["p_col1"]<=.025 for x in r),ks[0],0,(t,s,m,"p1"));eq(e["step_diagnostics"]["col1_mean_or_hat"],np.mean([x["or_hat"] for x in r]),2e-5,(t,s,m,"or"))
            if "border_status" in r[0]: eq(dict(Counter(x["border_status"] for x in r)),{k:v for k,v in e["step_diagnostics"]["col5_border_gate"]["status_counts"].items() if v},0,(t,s,m,"st"))
print("ORDER3 per-mask records",n3,"nonconv",cf,"units",len({k[:2] for k in P}))
for t in("tail_0p0","tail_0p5","tail_1p0"):print(t,{m:P[t,"B_target_10p3_OR1p05",m][0][4] for m in("pm10","pm7","pm8","pm15")})
for k,v in P.items():
    if k[2]=="pm10":
        r=v[1];br=Counter(x.get("border_status") for x in r);sh=[x["art_share_corr"] for x in r if x.get("art_share_corr") is not None];print("  ",k[0],k[1],v[0],dict(br),"q%.3f L%.4f C%.4f share %.3f sd %.3f max %.2f asym %d"%(np.mean([x["q_hat"] for x in r]),np.mean([(x["or_L"]+x["or_R"])/2 for x in r]),np.mean([x["or_C"] for x in r]),np.mean(sh),np.std(sh),max(sh),sum(x["p_LR"]<=.025 for x in r)))
def mde(xs,ys):
    for a,b,c,d in zip(xs,xs[1:],ys,ys[1:]):
        if c<.8<=d:return a+(b-a)*(.8-c)/(d-c)
for tk in("tail_0p0","tail_0p5","tail_1p0"):
    print("MDE",tk,{m:round(mde([1,1.03,1.04,1.05,1.08],[P[tk,s,m][0][4]/100 for s in("S_null_OR1p00","B_target_10p3_OR1p03","B_target_10p3_OR1p04","B_target_10p3_OR1p05","B_target_10p3_OR1p08")]),4) for m in("pm10","pm7","pm8","pm15")})
print({m:B["mde80_summary"]["by_mask_bound_B_primary_ts"][m]["mde80_col5_joint_or_pre"] for m in("pm10","pm7","pm8","pm15")},B["mde80_summary"]["power_range_across_tails_OR1p05"]["pm10"])
eq(B["archive_integrity_steer187"]["total_per_draw_mask_records_archived"],n3,0,"n3")
tot=[v[1] for k,v in P.items() if k[2]=="pm10" and k[1].startswith("B_target")];a=[x for r in tot for x in r if x["col4"]];print("true-signal draws past Col4:",len(a),"blocked at Col5:",sum(not x["col5"] for x in a),"by asym",sum((not x["col5"]) and x["p_LR"]<=.025 for x in a),Counter(x["border_status"] for x in a))
a5=[x for t in("tail_0p0","tail_0p5","tail_1p0") for x in P[t,"B_target_10p3_OR1p05","pm10"][1]]
cl=B["waterfall_by_tail"]["tail_0p0"]["B_target_10p3_OR1p05"]["generator_diagnostics"];print({k:cl[k] for k in cl if k.startswith("mean")})
print("checks",chk,"mismatches",len(bad),bad[:12])
