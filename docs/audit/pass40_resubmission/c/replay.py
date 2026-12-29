# usage: replay.py; replays chosen draws with committed seeds and compares with the stored JSON
from replay_setup import *
import multiprocessing as mp
class Seed:                       # seed_base stand-in: seed_base+r -> committed seed of the r-th chosen draw
    def __init__(s,l,base):s.l=l;s.b=base
    def __add__(s,x):return s.l[x] if x<len(s.l) else s.b+x
CFG={"Null_S1":(100000,dict(truth_mode="S1",sigma_site_hotspot=1.1,simulate_borders=False),0,1,1),"Null_S2":(200000,dict(truth_mode="S2",sigma_site_hotspot=1.1,simulate_borders=False),0,0,0),
"Null_E31":(300000,dict(truth_mode="E31",sigma_site_hotspot=1.1,simulate_borders=False),0,0,0),
"Null_Border_Sym":(400000,dict(truth_mode="Border_Sym",sigma_site_hotspot=1.1,simulate_borders=True,gamma_L_std=.16,gamma_R_std=.16,border_base_logit=-1.08),1,0,0),
"Null_Border_Asym":(500000,dict(truth_mode="Border_Asym",sigma_site_hotspot=1.1,simulate_borders=True,gamma_L_std=.28,gamma_R_std=0.,border_base_logit=-1.08),1,0,0)}
def job(a):
    name,idx,pm,extra=a;off,cfg,bg,o1,o3=CFG[name];rec=[];O=pipe.SparseDrawEvents
    def cap(*x,**k):
        d=O(*x,**k);rec.append(d);return d
    pipe.SparseDrawEvents=cap;LR={}
    if bg:
        f=C._evaluate_batched_border_gate_exact
        def g(**k):LR.update({q:k[q] for q in("L_t","L_c","R_t","R_c")});return f(**k)
        C._evaluate_batched_border_gate_exact=g
    seeds=[20261228+off+i for i in idx];t=time.time()
    o=C._simulate_null_draws_batch_worker((name,1,0,len(idx),Seed(seeds,20261228+off),cfg,C.ALL_MASK_RADII,pm["theta_full"],pm["H_full_inv"],pm["theta_fold"],pm["H_fold_inv"],pm["E_bar_X_full"],pm["E_bar_X_fold_tile"],pm["ortho"],bool(bg),bool(o1),bool(o3),200))
    ev={i:(d.tile_idx,d.local_cand_idx,d.plant_idx) for i,d in zip(idx,rec[:len(idx)])}
    lr={i:tuple(np.concatenate(LR[q][j]) for q in("L_t","L_c","R_t","R_c")) for j,i in enumerate(idx)} if bg else None
    o["seed_base"]=None;o["idx"]=idx;o["events"]=ev;o["LR"]=lr;o["sec"]=time.time()-t;return o
if __name__=="__main__":
    t0=time.time();J=json.load(open(R+"/results/tol_exp_a_null_calibration.json"));sb=J["step_b_full_scale_calibration"]
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);pools=pickle.load(open(S+"pools.pkl","rb"));pools["Border_Asym"]=pools["Border_Sym"]
    rng=np.random.default_rng(40);T=[];pick={}
    for n in CFG:
        p=np.array(sb[n]["by_mask"]["pm10"]["p_col1_values_for_qq"]);rnd=sorted(rng.choice(160,4 if "Border" in n else 6,False).tolist())
        hand=[int(i) for i in np.flatnonzero(p<.025)] if n in("Null_S1","Null_S2") else ([int(i) for i in np.argsort(p)[:2]] if n=="Null_E31" else [])
        hand=[i for i in hand if i not in rnd];pick[n]=dict(random=rnd,hand=hand);l=rnd+hand
        for c in ([l[:7],l[7:]] if len(l)>8 else [l]): T.append((n,c,pools[CFG[n][1]["truth_mode"]],None))
    print(pick,flush=True)
    with mp.get_context("fork").Pool(3,maxtasksperchild=1) as p: outs=p.map(job,T,chunksize=1)
    pickle.dump((pick,outs),open(S+"replay_out.pkl","wb"),4);bad=0;tot=0;mx=0
    for o in outs:
        n=o["scenario"]
        for j,i in enumerate(o["idx"]):
            row=[]
            for mr in C.ALL_MASK_RADII:
                a=round(o["diag_by_m"][mr]["p_col1"][j],6);b=sb[n]["by_mask"][f"pm{mr}"]["p_col1_values_for_qq"][i];tot+=1;bad+=a!=b;mx=max(mx,abs(a-b));row.append((a,b))
            print(n,i,"R" if i in pick[n]["random"] else "H",row[0],"allmasks",all(x==y for x,y in row),[[int(o["gate_results_by_m"][m]["per_draw_passes"][f"col{c}"][j]) for c in(1,2,3,4)]+[int(o["col5_passes_by_m"][m][j])] for m in C.ALL_MASK_RADII],
              "o3p",round(o["oracle3"]["p_uncl_f0"][j],6) if o["oracle3"] else "",{k:o["border_summary_by_m"][10][j][k] for k in("or_L","or_R","or_C","p_LR","exp_frac")} if o["border_summary_by_m"] else "")
    print("compared",tot,"mismatch",bad,"max abs diff",mx,"sec",[round(o["sec"]) for o in outs],"wall",round(time.time()-t0))
