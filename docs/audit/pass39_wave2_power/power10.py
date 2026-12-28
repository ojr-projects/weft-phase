# Builder's own Order-3 gates (evaluate_waterfall_from_scores), same code, but events share a per-site propensity across plants.
from common import *
import types
sig=float(sys.argv[1]);ORS=[float(x) for x in sys.argv[2].split(",")];NR=int(sys.argv[3]);MODE=sys.argv[4] if len(sys.argv)>4 else "x11"
def geneta(ft,t):
    if MODE=="x11": return ft["X_nuis"]@TG
    c=73+ft["idx_cand"];pp=pw31[np.arange(31)[None],(seq[t]&7)[c[:,None]+np.arange(-15,16)]]
    return pp.sum(1)      # published 15-bp motif + published +-8..10 shoulder (Order 2 S1 generator)
TG=W.TRUE_NUIS_BETA.copy()
seq,e4,tid=tiles();n=len(seq);rng=np.random.default_rng(2);K=burdens(n,rng);PL=[rng.choice(17,k,p=PWt) for k in K]
ub,bi=np.unique(tid//200,return_inverse=True)
grid,pi=W.build_choice_lab_projectors();f0=grid.f0_index
def reg(on):
    off=[0];rp=[];rk=[]
    for t in range(n):
        if on:
            u,c=np.unique(PL[t],return_counts=True);rp.extend(u);rk.extend(c)
        off.append(len(rk))
    k=K if on else np.zeros(n,int)
    return dict(n_events=max(1,int(k.sum())),n_sets=len(rk),rs_tile_idx=np.repeat(np.arange(n),np.diff(off)),rs_plant_idx=np.array(rp,int),rs_k=np.array(rk,int),tile_rs_offsets=np.array(off),tile_k=k,block_k=np.bincount(bi,weights=k,minlength=len(ub)))
meta=dict(n_tiles=n,n_blocks=len(ub),plant_names=PN,tile_block_idx=bi,uniq_blocks=ub,chrom_names=["chr1"],regimes={"bound_B_primary":reg(1),"singleton_1p1t":reg(0)})
# nuisance pseudo-truth under the site-propensity generator: refit the 11 coefficients on simulated draws (3000 tiles)
rs=np.random.default_rng(77);T0=W.TRUE_NUIS_BETA.copy()
if sig>0 or MODE!="x11":
    Xs=[];C=[];sz=[];ks=[]
    for t in rs.choice(n,3000,False):
        ft=W.compute_tile_features(seq[t],e4[t],pwm15,{});m=ft["m"];q=np.exp(geneta(ft,t)[None]+sig*rs.standard_normal((200,m)));q/=q.sum(1,keepdims=True)
        Xs.append(ft["X_nuis"]);C.append(q.mean(0));sz.append(m);ks.append(K[t])
    X=np.vstack(Xs);C=np.concatenate(C);sz=np.array(sz);ks=np.array(ks,float);st=np.r_[0,np.cumsum(sz)[:-1]];tl=np.repeat(np.arange(3000),sz);w=ks[tl]
    m0,s0=X.mean(0),X.std(0);A=(X-m0)/s0;th=T0*s0
    def sm(e): mx=np.maximum.reduceat(e,st);q=np.exp(e-mx[tl]);return q/np.add.reduceat(q,st)[tl]
    ob=lambda t:float((w*C)@np.log(np.maximum(sm(A@t),1e-300)))
    for it in range(40):
        p=sm(A@th);g=A.T@(w*(C-p));mu=np.add.reduceat(p[:,None]*A,st,axis=0);H=(A*(w*p)[:,None]).T@A-(mu*ks[:,None]).T@mu
        d=np.linalg.solve(H+1e-9*np.eye(11),g);a=1.;o=ob(th)
        while a>1e-6 and ob(th+a*d)<o-1e-9*abs(o):a/=2
        th=th+a*d
        if abs(a*d).max()<1e-7:break
    W.TRUE_NUIS_BETA=th/s0
Tfit=W.TRUE_NUIS_BETA.copy();print("sigma",sig,"fitted nuisance",Tfit.round(3),flush=True)
cv=W.build_buffered_block_folds(meta);d3L,d3R=W.precompute_tile_d3_cache(seq)
pre=W.precompute_dev_fisher_and_cumulants(meta,cv,seq,e4,d3L,d3R,pwm15,pi,grid)
rn="bound_B_primary";sd=pre["sd_within"][(rn,10)][f0];print("sd",sd,pre["retained_summary"]["bound_B_primary_pm10"],flush=True)
we={10:pi[10]["w_eff"]};out=[];spec=W.build_scenario_specs(grid)
P=pre["P_fold_train"][(rn,10)];fb=cv["fold_of_block"]
Us=[np.zeros((NR,len(ub),91),np.float32) for _ in ORS];Up=[np.zeros((NR,17)) for _ in ORS];rngs=[np.random.default_rng(1000+i) for i in range(len(ORS))]
nu=[np.zeros(NR) for _ in ORS];ne=[np.zeros(NR) for _ in ORS];n2=[np.zeros(NR) for _ in ORS];R_=np.arange(NR)
t0=time.time()
for t in range(n):
    ft=W.compute_tile_features(seq[t],e4[t],pwm15,we,d3_L_tile=d3L[t],d3_R_tile=d3R[t]);X=ft["X_nuis"];p0=ft["p0"];Zr=ft["Z_by_mask"][10]
    Zp=Zr-X@P[fb[bi[t]]].T;Zc=(Zp-p0@Zp).astype(np.float32);m=ft["m"];k=K[t];pl_=PL[t]
    eg=geneta(ft,t);zz=Zr[:,f0]-Zr[:,f0].mean()
    for i,o in enumerate(ORS):
        r=rngs[i];e=eg+math.log(o)/sd*zz
        if sig>0:
            q=np.exp(e-e.max()+sig*r.standard_normal((NR,m),np.float32));cs=np.cumsum(q,1);cs/=cs[:,-1:]
            pk=np.stack([(cs<r.random((NR,1))).sum(1) for _ in range(k)],1) if k<8 else np.stack([np.searchsorted(cs[a],r.random(k)) for a in R_])
        else:
            c=np.cumsum(np.exp(e-e.max()));pk=np.searchsorted(c/c[-1],r.random((NR,k)))
        pk=np.minimum(pk,m-1)
        wt=np.ones((NR,k),np.float32)
        for a in range(1,k):
            for b in np.flatnonzero(pl_[:a]==pl_[a]): wt[:,a]*=(pk[:,a]!=pk[:,b])   # collapse same plant + same site
        sc=Zc[pk]*wt[:,:,None];Us[i][:,bi[t]]+=sc.sum(1)
        for a in range(k):Up[i][:,pl_[a]]+=sc[:,a,f0]
        srt=np.where(wt>0,pk,-1-np.arange(k)[None]);mult=(srt[:,:,None]==srt[:,None,:]).sum(2)*(wt>0)
        ne[i]+=wt.sum(1);n2[i]+=mult.sum(1);nu[i]+=np.where(mult>0,1/np.maximum(mult,1),0).sum(1)
print("sim",round(time.time()-t0),"s",flush=True)
for i,o in enumerate(ORS):
    sc=dict(spec[0] if o==1 else spec[2]);sc["or_injected"]=o
    e=W.evaluate_waterfall_from_scores(Us[i],Up[i],np.zeros(NR),np.zeros(NR),None,rn,10,sc,meta,cv,pre,grid,200,4242+i*100000)
    U=Us[i][:,:,f0].astype(float);V=pre["V_blk"][(rn,10)][:,f0].sum();vb=((U-U.sum(1,keepdims=True)*pre["V_blk"][(rn,10)][:,f0]/V)**2).sum(1).mean()
    w=e["waterfall"];sdg=e["step_diagnostics"]
    rec=dict(mode=MODE,sigma=sig,OR=o,events=ne[i].mean(),ev_per_unique_site=(ne[i]/nu[i]).mean(),sum_n2_over_n=(n2[i]/ne[i]).mean(),DEFF_f0=vb/V,cols=[w[c]["pass_count"] for c in w],nrep=NR,OR_hat=sdg["col1_mean_or_hat"],OR_sd=sdg["col1_sd_or_hat"],lopo=sdg["col4_lopo_pass_given_col3"],rival=sdg['col3_strongest_rival_period_median_bp'],verd=sdg['col3_verdict_counts'],cc=float(sdg['col4_coding_comb_pass_given_col3']),medz=sdg["col1_median_abs_z_block"])
    print(json.dumps(rec),flush=True);out.append(rec)
json.dump(out,open(S+f"power_{MODE}_s{sig}_{len(ORS)}.json","w"),indent=1)
import resource;print("rss",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
