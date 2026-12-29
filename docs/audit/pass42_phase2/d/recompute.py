"""Auditor's own recomputation of all five gates from the saved .npz only (no import from the repo)."""
import numpy as np, json, sys, hashlib, math
from pathlib import Path
from scipy.stats import norm
from scipy.optimize import brentq
A=.025; Z95=norm.ppf(.975)
def border(z):
    g=lambda k: z["border_"+k]
    bL,bR,bC=[float(g("beta_"+x)) for x in "LRC"]; nL,nR,nC=[float(g("n_"+x)) for x in "LRC"]
    act={k:g("active_"+n) for k,n in zip("LRC",("left","right","conc"))}; psi={k:g("psi_"+n) for k,n in zip("LRC",("left","right","conc"))}
    def se(p,a): p=p[a]; return math.sqrt(a.sum()/(a.sum()-1)*((p-p.mean())**2).sum())
    chk=max(abs(se(psi[k],act[k])-float(g("se_"+k)))/float(g("se_"+k)) for k in "LRC")
    pv=lambda b,s:2*norm.sf(abs(b/s))
    q=2*nC/(2*nC+nL+nR); q=min(max(q,.01),.99); s=(bL+bR)/2; d=bC-s; bc=bC-2*(1-q)*d
    aLR=act["L"]|act["R"]; seLR=se(psi["L"]-psi["R"],aLR); pLR=pv(bL-bR,seLR)
    aa=aLR|act["C"]; sec=se((1-q)*(psi["L"]+psi["R"])-(1-2*q)*psi["C"],aa); lo,hi=bc-Z95*sec,bc+Z95*sec
    share=2*(1-q)*d/bC; sg=np.sign(bC); cd=float(g("log_delta")); pcd=float(g("log_p"))
    conv=all(bool(g("conv_"+x)) for x in "LRC") and bool(g("log_conv"))
    grid=[]
    for qc in g("uneven_qc_grid"):
        qc=max(qc,q); ql=q*(1-qc)/(1-q); den=1-2*qc+2*ql; grid.append(2*(1-qc)/den*d/bC if den>1e-9 else np.inf)
    opp=any(np.sign(b)==-sg and pv(b,float(g("se_"+k)))<=A for b,k in((bL,"L"),(bR,"R")))
    fail=pLR<=A or opp or (pcd<=A and np.sign(cd)==sg and share>=.5) or (bc*sg<=0 and not(lo<=bC<=hi))
    if not conv: st="NUMERICAL_FAILURE"
    elif fail: st="FAIL_BORDER_ARTEFACT"
    elif lo<=0<=hi or share>=.5 or np.sign(bL)!=sg or np.sign(bR)!=sg: st="AMBIGUOUS_BORDER_NOISE"
    elif max(grid)>=.5: st="AMBIGUOUS_BORDER_UNEVEN_RECOVERY"
    else: st="PASS_BORDER"
    sd=float(g("sd_within_f0")); e=lambda b:math.exp(b*sd)
    return dict(status=st,orc=e(bc),ci=[e(lo),e(hi)],mx=max(grid),pLR=pLR,share=share,seerr=chk,grid=list(map(float,g("uneven_qc_grid"))))
def gates(z,seed=None):
    f0=int(z["f0_idx"]); per=z["periods_bp"]; U,V,K3,K4=[z[k][0][:,f0] for k in("U_blk_full","V_blk_full","K3_blk_full","K4_blk_full")]; k=z["block_k"][0]; a=k>0
    Ut,Vt=U.sum(),V.sum(); f=lambda b:Ut-Vt*b-K3.sum()*b*b/2-K4.sum()*b**3/6
    b0=Ut/Vt; b=brentq(f,b0-abs(b0)*.5-1e-9,b0+abs(b0)*.5+1e-9,xtol=1e-15); sd=float(z["sd_within"][f0])
    e=U[a]-Ut*V[a]/Vt; n=a.sum(); se=math.sqrt(n/(n-1)*(e**2).sum()); zz=Ut/se; p=2*norm.sf(abs(zz))
    c1=abs(zz)>=norm.ppf(1-A/2)
    O=z["oof_dll_blk"][0]; live=z["live_offband_1df_indices"]; 
    ordr=np.argsort(np.array(z["blk_ids"])[a].astype(str)); G=O[a][ordr]; kk=k[a][ordr]
    rng=np.random.default_rng(int(z["seed"]) if seed is None else seed); nb=int(z["n_boot_spec"])
    w=rng.multinomial(n,np.full(n,1/n),size=nb).astype(float); den=w@kk
    tb=(w@G[:,f0])/den; rb=(w@G[:,live])/den[:,None]; t=G[:,f0].sum()/kk.sum(); r=G[:,live].sum(0)/kk.sum()
    m=tb-rb.max(1); lp=np.quantile(m,A); D=tb[:,None]-rb; sdD=D.std(0,ddof=1); d=t-r; ls=(d-np.quantile(((D-d)/sdD).max(1),1-A)*sdD).min()
    ctl=np.quantile(tb,A/2); c2=ctl>0; c3=lp>0 and ls>0 and c2
    g=O[a].sum(0)/k.sum(); at=lambda P:g[np.argmin(abs(per-P))]
    c4a=t>0 and max(at(x) for x in(3,6,9,15,30))<.5*t and not(at(30)>.25*t and at(10)>t)
    Up,Vp=z["U_plant_full"][0],z["V_plant_full"][0]; bl=(Up.sum()-Up)/(Vp.sum()-Vp); held=(bl*Up-.5*bl*bl*Vp>0).sum(); c4b=np.all(np.sign(bl)==np.sign(b)) and held>=14
    conv=bool(np.all(z["all_converged"]))
    c=[c1 and conv]; [c.append(c[-1] and x) for x in(c2,c3,c4a and c4b)]
    out=dict(or_=math.exp(b*sd),z=zz,p=p,gain=t,margin=t-r.max(),riv=per[live[r.argmax()]],lp=lp,ls=ls,held=int(held),cols=[int(x) for x in c],plant_vs_block=abs(Up.sum()-Ut)/abs(Ut))
    if bool(z["has_border"]): B=border(z); out["B"]=B; out["cols"].append(int(c[-1] and B["status"]=="PASS_BORDER"))
    return out
if __name__=="__main__":
    base=Path(sys.argv[1]); J=json.load(open(base/"out.json")); rec=json.load(open(base/"receipt.json")); H=J["evidence_archive"]["files_sha256"]; bad=0; N=0
    files=sorted((base/"evidence").glob("*.npz"))
    okh=all(hashlib.sha256(f.read_bytes()).hexdigest()==H.get(f.name)==rec["evidence_files_sha256"].get(f.name) for f in files) and len(files)==len(H)
    print(base.parent.name,"files",len(files),"hash ok in json+receipt",okh)
    def close(a,b,t=1e-6): return (a is None and b is None) or abs(a-b)<=t*max(1,abs(b))
    todo=[(f"mask_{k}.npz",v) for k,v in J["primary_results_by_mask"].items()]+[(f"endpoint_{k}_pm10.npz",v["gate_results"]) for k,v in J["secondary_endpoints"].items()]
    for fn,g in todo:
        z=np.load(base/"evidence"/fn); r=gates(z); d=g["step_diagnostics"]; w=[v["pass_count"] for v in g["waterfall"].values() if v]
        T=dict(cols=r["cols"]==w,or_=close(r["or_"],d["col1_or_hat"]),p=close(r["p"],d["col1_p_block"],1e-9),z=close(r["z"],d["col1_z_block"],1e-4),gain=close(r["gain"],d["col2_oof_delta_ll_per_event_mean"],1e-7),margin=close(r["margin"],d["col3_observed_margin_mean"],1e-7),lp=close(r["lp"],d["col3_lb_percentile_mean"],1e-7),ls=close(r["ls"],d["col3_lb_studentized_mean"],1e-7),riv=close(r["riv"],d["col3_strongest_rival_period_median_bp"],1e-3),held=r["held"]==d["col4_lopo_mean_positive_plants"])
        if "B" in r: B=r["B"]; T.update(st=B["status"]==d["col5_border_status"],orc=close(B["orc"],d["col5_or_corrected"],1e-9),ci=all(close(x,y,1e-6) for x,y in zip(B["ci"],d["col5_or_corrected_ci95"])),mx=close(B["mx"],d["col5_max_artefact_share_uneven"],1e-9),se=B["seerr"]<1e-9)
        s2=gates(z,seed=99)["cols"]; shp=[z["U_blk_full"].shape,z["oof_dll_blk"].shape,z["per_rival_gains"].shape,z["beta_fold"].shape,z["U_plant_full"].shape]
        x=[k for k,v in T.items() if not v]; bad+=len(x); N+=len(T); print("  ",fn,r["cols"],"other-seed",s2,"MISMATCH "+str(x) if x else "all match",r.get("B",{}).get("status"),f"{r['plant_vs_block']:.1e}",shp if fn=="mask_pm10.npz" else "")
    bd=J["border_breakdowns_pm10"]; 
    for nm,g in [("concordant_tile_restricted",bd["concordant_tile_restricted_sensitivity"])]+[("read_depth_"+k,v) for k,v in bd["by_read_depth"].items()]+[("tissue_"+k,v) for k,v in bd["by_tissue"].items()]:
        g=g.get("border_gate",g); f=base/"evidence"/f"border_pm10_{nm}.npz"
        if not f.exists(): print("   no npz",nm,g.get("mode")); continue
        z=np.load(f)
        if not bool(z["has_border"]): print("  ",nm,"per-stratum",sorted(z.files)[:20]); continue
        B=border(z); ok=B["status"]==g["border_status"] and close(B["orc"],g["or_corrected"],1e-9); bad+=not ok; N+=1
    print("  mismatches",bad,"of",N,"bytes",sum(f.stat().st_size for f in files))
