import json,math,numpy as np
from scipy.stats import binomtest,norm
S="/tmp/claude-1000/s/540458332330/scratchpad/audit40c/src/results/"
A=json.load(open(S+"tol_exp_a_null_calibration.json"));B=json.load(open(S+"tol_exp_a_power_waterfall.json"))
def W(k,n,z=1.959963984540054):
    p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z/d*math.sqrt(p*(1-p)/n+z*z/4/n/n);return round(max(0,c-h),5),round(min(1,c+h),5)
cnt=bad=0
def walk(x,pa):
    global cnt,bad
    if isinstance(x,dict):
        n=x.get("n_reps",x.get("n",x.get("n_draws")));k=x.get("pass_count",x.get("k",x.get("k_pass",x.get("count"))))
        ci=x.get("wilson_ci95_approx")
        if ci and k is not None and n:
            cnt+=1
            if max(abs(a-b) for a,b in zip(ci,W(k,n)))>2e-5:bad+=1;print("CI",pa,k,n,ci,W(k,n))
        elif ci:print("unparsed",pa,list(x))
        for q,v in x.items():walk(v,pa+"/"+q)
    elif isinstance(x,list):
        for i,v in enumerate(x):walk(v,pa+f"[{i}]")
walk(A,"cal");walk(B,"pow");print("intervals",cnt,"bad",bad)
sb=A["step_b_full_scale_calibration"]
for n,v in sb.items():
    for m,e in v["by_mask"].items():
        p=np.array(e["p_col1_values_for_qq"]);c=e["columns"];k=[list(x.values())[0] for x in c.values()]
        k1=int((p<=.025).sum());print(n,m,"from p:",k1,"stored:",[ (x.get("pass_count",x.get("k"))) for x in c.values()],e["steer174_checks"],e["diagnostics"]["col1_mean_or_hat"],e["diagnostics"]["col3_strongest_rival_period_median_bp"],e["diagnostics"]["col3_verdict_counts"])
print("binom 7/160",binomtest(7,160,.025).pvalue,"P(hi<=.06)",sum(math.comb(160,j)*.025**j*.975**(160-j) for j in range(161) if W(j,160)[1]<=.06),"8/160",binomtest(8,160,.025).pvalue)
print("0/n",W(0,160),2*norm.sf(2.2414/math.sqrt(1.681)));o=A["broken_oracles_full_scale"]
print(json.dumps(o["oracle3_unclustered_se"])[:1500]);print(json.dumps(A["calibration_verdicts"])[:3000]);print(json.dumps(A["metadata"]["compute_profile"]))
