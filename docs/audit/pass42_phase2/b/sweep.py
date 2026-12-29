from ctx import *
from collections import Counter
NR=int(os.environ.get("NR","60"));T=json.load(open(S+"tails.json"))
ORD=os.environ.get("ORD","obs_flat,farA_flat,farB_flat,farC_flat,obs_inner,obs_outer,farB_inner,farA_outer,farD_flat,marA_flat,marB_flat,farB_outer").split(",")
G=pipe.BORDER_GATE_UNEVEN_QC_GRID
def ra(r):
    # rule A from archived per-draw fields: share_eq=2(1-q)*delta/bC
    b=np.log([r["or_L"],r["or_R"],r["or_C"]]);return pipe.evaluate_border_uneven_recovery_grid(beta_single_avg=(b[0]+b[1])/2,beta_C=b[2],q_hat=r["q_hat"],sd_within_f0=1.)["uneven_recovery_all_below_limit"]
def one(a):
    i,nm=a;t0=time.time();sh=nm.split("_")[1]
    W._compute_chunk_m_out=tail(sh,np.array(T[nm]["b"]))
    base=W.fit_pooled_baseline_compact(src,meta,cv,grid,pi,tail_strength=1.,masks_geom=(10,),warm_start_theta=None,seed=420+i*13)
    sp=W.build_scenario_specs(grid,tail_strength=1.);o={}
    for k in(3,0):
        sc=dict(sp[k],masks=(10,),run_sensitivities=False,run_3stage=False)
        res,_=W.run_scenario_batch_shared_sweep([(k,sc)],src,base,meta,cv,grid,pi,n_reps=NR,n_boot_spec=200,tail_strength=1.,seed_tail_offset=77_000_000+i*10000)
        r=res[sc["id"]]["by_mask"]["pm10"]["per_draw_records"]
        o[sc["id"]]=dict(cols=[sum(x[f"col{c}"] for x in r) for c in range(1,6)],ruleA=sum(bool(x["col5"] and ra(x)) for x in r),bdr=dict(Counter(x["border_status"] for x in r)),or_=round(float(np.mean([x["or_hat"] for x in r])),4),rival=res[sc["id"]]["by_mask"]["pm10"]["step_diagnostics"]["col3_strongest_rival_period_median_bp"],recs=r)
        print("RES",nm,sc["id"],{a:b for a,b in o[sc["id"]].items() if a!="recs"},round(time.time()-t0),flush=True)
        json.dump(o,open(S+f"sw_{nm}.json","w"))
if __name__=="__main__":
    src,meta,cv,grid,pi=load();PWM[0]=src.pwm_pm15;print("ctx",flush=True)
    with mp.get_context("fork").Pool(int(os.environ.get("NW","4")),maxtasksperchild=1) as p:
        for _ in p.imap_unordered(one,list(enumerate(ORD)),chunksize=1):pass
    print("ALLDONE")
