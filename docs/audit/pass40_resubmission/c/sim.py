# usage: sim.py TRUTH SIGMA OR NREP DESIGN(18|20) SEED [TAILSCALE]   own simulator + frozen gates (evaluate_order4_gates)
from lib import *
truth,sig,OR,NR,DES,seed=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6])
TS=float(sys.argv[7]) if len(sys.argv)>7 else 1.0
MASKS=(10,7,8,15);t0=time.time()
seq,e4,imm,d3,tid=tiles();n=len(seq);ub,bi=np.unique(tid//200,return_inverse=True);B=len(ub)
grid,pi=pipe.build_order4_projectors();f0=grid.f0_index
src=C.VectorizedPackedTileSource(seq,e4,pwm,bi,pi,tile_imm31_mask=imm,d3mer_147_cache=d3,include_outer_pm15_comp=(DES==20))
K=burdens(n,np.random.default_rng(2))
sm=pl["bound_B_primary_ts_17_active_plants"]["per_plant_eligible_events"];PN=list(sm);PW=np.array([sm[p] for p in PN],float);PW/=PW.sum()
wc=np.stack([pi[m]["w_cos_1df"] for m in MASKS])
rng=np.random.default_rng(seed);CH=400;p=DES
# within-tile SD of the +-10 predictor
def chunks(sw=True):
    for i in range(0,n,CH):
        t=np.arange(i,min(n,i+CH));yield (t,)+src.compute_chunk_x_and_sw(t,need_sw=sw)
ss=np.zeros((4,91));dof=0
for t,X,sz,st,tl,ix,sw in chunks():
    dof+=(sz-1).sum()
    for a in range(4):
        Z=sw@wc[a];mu=np.add.reduceat(Z,st)/sz[:,None];ss[a]+=(Z*Z).sum(0)-(sz[:,None]*mu*mu).sum(0)
sd=np.sqrt(ss/dof)
b=math.log(OR)/sd[0,f0]
ev=[[] for _ in range(4)];SX=np.zeros(p);KR=np.zeros((NR,n));uq=np.zeros(NR);c2=np.zeros(NR)
for t,X,sz,st,tl,ix,sw in chunks():
    cp=C.compute_chunk_null_components(seq[t],tl,ix,pwm,X[:,16],X[:,14],X[:,15]);rec=cp["recov"]-.35
    e=cp["m15"]+cp["m_sh"];lr=2*np.log(expit(1.25+.65*rec))
    if truth=="S2": e=e+.8*cp["m_nonlin"];lr=2*np.log(expit(1.25+.8125*rec))
    if truth=="E31": e=e+TS*cp["m_out"]
    e=(e+lr+b*(sw@wc[0][:,f0])).astype(np.float32)
    for li,ti in enumerate(t):
        a0=st[li];m=sz[li];k=K[ti];q=e[a0:a0+m];q=q-q.max()
        if sig>0: q=q[None]+np.float32(sig)*rng.standard_normal((NR,m),np.float32)
        else: q=np.broadcast_to(q,(NR,m))
        cs=np.cumsum(np.exp(q),1,dtype=np.float64);cs/=cs[:,-1:]
        u=rng.random((NR,k));off=np.arange(NR)[:,None]*2.
        j=np.searchsorted((cs+off).ravel(),(u+off).ravel())-np.repeat(np.arange(NR),k)*m;j=np.clip(j,0,m-1)
        pp=np.minimum(np.searchsorted(np.cumsum(PW),rng.random(NR*k)),16);r=np.repeat(np.arange(NR),k)
        key=np.unique((r*m+j)*17+pp);pp=key%17;s=key//17;r=s//m;j=s%m         # one event per plant and site
        us,cn=np.unique(s,return_counts=True);uq+=np.bincount(us//m,minlength=NR);c2+=np.bincount(us//m,weights=cn*cn,minlength=NR)
        KR[:,ti]=np.bincount(r,minlength=NR);SX+=X[a0+j].sum(0)
        for L,v in zip(ev,(r.astype(np.int16),np.full(r.size,ti,np.int32),j.astype(np.int16),pp.astype(np.int8))):L.append(v)
ev=[np.concatenate(x) for x in ev];tsim=time.time()-t0
eo=np.searchsorted(ev[1],np.arange(n+1))
if os.environ.get("SAVE"): np.savez(S+os.environ["SAVE"],r=ev[0],t=ev[1],j=ev[2],p=ev[3])
KP=KR.sum(0);ws=np.zeros(p);ws[:11]=1
fit=pipe.fit_order4_null_batch(src,SX[None],KP[None],warm_start=ws[None],r_batch=1,chunk_tiles=CH,grad_tol=1e-4)
th=fit.theta[0];assert fit.converged[0]
# pass 2: cross-information
I=np.zeros((146,p))
def prob(X,st,tl):
    e=X@th;mx=np.maximum.reduceat(e,st);q=np.exp(e-mx[tl]);return q/np.add.reduceat(q,st)[tl]
for t,X,sz,st,tl,ix,sw in chunks():
    q=prob(X,st,tl);w=q*KP[t][tl];mx=np.add.reduceat(q[:,None]*X,st);ms=np.add.reduceat(q[:,None]*sw,st);I+=(sw*w[:,None]).T@X-(ms*KP[t][:,None]).T@mx
Pr=I@pipe._pinv_sym(fit.fisher_xx[0]+1e-6*np.eye(p))      # 146 x p
Us=np.zeros((NR,B,146),np.float32);VT=np.zeros((4,n,91),np.float32);UP=np.zeros((4,NR,17));VP=np.zeros((4,NR,17))
for t,X,sz,st,tl,ix,sw in chunks():
    q=prob(X,st,tl);R_=sw-X@Pr.T;R_-=np.add.reduceat(q[:,None]*R_,st)[tl]
    for a in range(4): Z=R_@wc[a];VT[a,t]=np.add.reduceat(q[:,None]*Z*Z,st)
    lo,hi=eo[t[0]],eo[t[-1]+1];r=ev[0][lo:hi];tt=ev[1][lo:hi];rows=st[tt-t[0]]+ev[2][lo:hi];pp=ev[3][lo:hi];g=R_[rows]
    bb=bi[tt];kk=r.astype(int)*B+bb;o=np.argsort(kk,kind="stable");ks=kk[o];s0=np.r_[0,np.flatnonzero(np.diff(ks))+1]
    Us.reshape(-1,146)[ks[s0]]+=np.add.reduceat(g[o],s0).astype(np.float32)
    for a in range(4):
        np.add.at(UP[a],(r,pp),g@wc[a][:,f0]);np.add.at(VP[a],(r,pp),VT[a][tt,f0])
KB=np.stack([np.bincount(bi,weights=KR[r],minlength=B) for r in range(NR)])
cv=pipe.build_buffered_block_folds(ub,["chr1"],KB.mean(0));tr=cv["train_mask_by_fold"];va=cv["val_mask_by_fold"]
def Vb(a,r):
    o=np.zeros((B,91));np.add.at(o,bi,KR[r][:,None]*VT[a]);return o
bst=np.r_[0,np.flatnonzero(np.diff(bi))+1];assert (np.diff(bi)>=0).all()
out=dict(truth=truth,sigma=sig,OR=OR,design=DES,tail=TS,nrep=NR,events=float(KR.sum(1).mean()),ev_site=float((KR.sum(1)/uq).mean()),c2=float((c2/KR.sum(1)).mean()),theta=th.round(3).tolist())
for a,mr in enumerate(MASKS):
    acc=np.zeros(4,int);ors=[];df=[];riv=[];zz=[];pdr=[];tg=[];mg=[]
    for r in range(NR):
        U=(Us[r].astype(float)@wc[a]);V=np.add.reduceat(KR[r][:,None]*VT[a],bst,axis=0)
        oof=np.zeros((B,91))
        for f in range(5):
            be=U[tr[f]].sum(0)/np.maximum(V[tr[f]].sum(0),1e-12);oof[va[f]]=be*U[va[f]]-.5*be*be*V[va[f]]
        z=np.zeros((1,B,91))
        g=pipe.evaluate_order4_gates(dict(mask_radius=mr,sd_within=sd[a],block_k=KB[r:r+1],U_blk_full=U[None],V_blk_full=V[None],K3_blk_full=z,K4_blk_full=z,U_plant_full=UP[a][r:r+1],V_plant_full=VP[a][r:r+1],oof_dll_blk=oof[None],model3_inputs=None),cv,grid,pi,PN,n_boot_spec=200,seed=seed*1000+r)
        c=[int(g["per_draw_passes"][f"col{i}"][0]) for i in (1,2,3,4)];acc+=c;pdr.append(c);sdg=g["step_diagnostics"]
        ors.append(sdg["col1_mean_or_hat"]);df.append(sdg["col1_mean_deff_100kb"]);riv.append(sdg["col3_strongest_rival_period_median_bp"]);zz.append(sdg["col1_median_abs_z_block"])
        tg.append(oof[:,f0].sum()/KR[r].sum());mg.append(sdg["col3_observed_margin_mean"])
    out[f"pm{mr}"]=dict(cols=acc.tolist(),OR_hat=float(np.mean(ors)),OR_sd=float(np.std(ors)),DEFF=float(np.mean(df)),absz=float(np.mean(zz)),rival=float(np.median(riv)),dll=float(np.mean(tg)),margin=float(np.mean(mg)))
    if a==0: out["pm10_per_draw"]=pdr;out["pm10_or"]=ors
import resource;out["sec"]=round(time.time()-t0);out["simsec"]=round(tsim);out["rss"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
fn=f"sim_{truth}_s{sig}_or{OR}_d{DES}_t{TS}_n{NR}_{seed}.json";json.dump(out,open(S+fn,"w"),indent=1)
print({k:v for k,v in out.items() if not k.startswith("pm10_") })
