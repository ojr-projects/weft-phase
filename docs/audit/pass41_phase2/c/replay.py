# Order 2: replay draws by archived seed with committed code; compare every archived per-draw field
from replay_setup import *
import multiprocessing as mp
B=lambda **k:dict(truth_mode="Border_Sym",sigma_site_hotspot=1.1,simulate_borders=True,gamma_L_std=0.,gamma_R_std=0.,border_base_logit=-1.08)|k
class Seed:
    def __init__(s,l):s.l=l
    def __add__(s,x):return s.l[x] if x<len(s.l) else s.l[0]+x
def job(a):
    n,idx,seeds,cfg,pm,keep=a;bg=cfg["simulate_borders"];rec=[];O=pipe.SparseDrawEvents
    def cap(*x,**k):
        d=O(*x,**k);rec.append(d);return d
    pipe.SparseDrawEvents=cap;LR={}
    if bg:
        f=C._evaluate_batched_border_gate_exact
        def g(**k):LR.update({q:k[q] for q in("L_t","L_c","R_t","R_c")});return f(**k)
        C._evaluate_batched_border_gate_exact=g
    t=time.time();o=C._simulate_null_draws_batch_worker((n,1,0,len(idx),Seed(seeds),cfg,C.ALL_MASK_RADII,pm["theta_full"],pm["H_full_inv"],pm["theta_fold"],pm["H_fold_inv"],pm["E_bar_X_full"],pm["E_bar_X_fold_tile"],pm["ortho"],bg,False,False,200))
    pipe.SparseDrawEvents=O;s=C.aggregate_scenario_worker_outputs([o],C.ALL_MASK_RADII,has_border_stress=bg)
    ev=[(d.tile_idx,d.local_cand_idx,d.plant_idx) for d in rec[:len(idx)]] if keep else None
    lr=[tuple(np.concatenate(LR[q][j]) for q in("L_t","L_c","R_t","R_c")) for j in range(len(idx))] if keep and bg else None
    return dict(n=n,idx=idx,recs={m:e["per_draw_records"] for m,e in s["by_mask"].items()},ev=ev,lr=lr,sec=time.time()-t)
if __name__=="__main__":
    t0=time.time();J=json.load(open(R+"/results/tol_exp_a_null_calibration.json"));sb=J["step_b_full_scale_calibration"]
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);pools=pickle.load(open(S+"pools.pkl","rb"));pools["Border_Asym"]=pools["Border_Sym"]
    rng=np.random.default_rng(20261241);NN={"Null_S1":8,"Null_S2":8,"Null_E31":8,"Mix_1p02_0p03":2,"Noisy_SingleBorder_60pct":2,"Null_Border_Asym":1};T=[]
    for n,k in NN.items():
        idx=sorted(int(i) for i in rng.choice(160,k,False));v=sb[n];print(n,idx,flush=True)
        for c in([idx[:4],idx[4:]] if k==8 else [idx]):T.append((n,c,[v["draw_seeds"][i] for i in c],v["generative_config"],pools[v["generative_config"]["truth_mode"]],True))
    bad=[];nr=nf=0;mx=0;outs=[]
    with mp.get_context("fork").Pool(int(os.environ.get("NW","5")),maxtasksperchild=1) as p:
        for o in p.imap_unordered(job,T,chunksize=1):
            outs.append(o)
            for m,rs in o["recs"].items():
                for i,r in zip(o["idx"],rs):
                    q=sb[o["n"]]["by_mask"][m]["per_draw_records"][i];nr+=1
                    for k,vv in q.items():
                        if k=="draw_idx":continue
                        nf+=1
                        if r[k]!=vv:
                            bad.append((o["n"],i,m,k,vv,r[k]))
                            if isinstance(vv,float):mx=max(mx,abs(vv-r[k]))
            print(o["n"],o["idx"],round(o["sec"]),"records",nr,"fields",nf,"differ",len(bad),"max",mx,round(time.time()-t0),flush=True)
    print("DONE",bad[:20]);pickle.dump(outs,open(S+"replay_out.pkl","wb"),4)
