# Ruling A at real size through all five gates. L/C held near the real 2.94: border intercept and cohort size set per false-call fraction.
from ctx import *
from sweep import ra,Counter
NR=int(os.environ.get("NR","60"));orig=W._compute_tile_border_probs
SC=[(0.,-.355,1.05,0.)]
def one(a):
    i,(f,db,o,g)=a;t0=time.time();b=W.GEN_BORDER_INTERCEPT+db
    W._compute_tile_border_probs=lambda s,l,c,b_int=None:orig(s,l,c,b)
    q=1/(1+np.exp(-(np.log(.325/.675)+db)));sc=(.325/q)**2
    m2=dict(meta);m2["tile_k_bb"]=meta["tile_k_bb"]                       # cohort size restored through cohort_scale
    base=W.fit_pooled_baseline_compact(src,m2,cv,grid,pi,tail_strength=0.,masks_geom=(10,),warm_start_theta=None,seed=920+i*13)
    s=[x for x in W.build_scenario_specs(grid,tail_strength=0.) if x["id"]=="D_noisy_sb_25pct_OR1p05"][0]
    s=dict(s,id=f"f{f}_OR{o}_g{g}",or_pre=o,border_tilt_L=g,border_tilt_R=g,noise_single_border_frac=f,cohort_scale=sc)
    if o==1.:s.update(kind="null")
    res,_=W.run_scenario_batch_shared_sweep([(0,s)],src,base,m2,cv,grid,pi,n_reps=NR,n_boot_spec=200,tail_strength=0.,seed_tail_offset=88_000_000+i*10000)
    r=res[s["id"]]["by_mask"]["pm10"]["per_draw_records"];json.dump(r,open(S+f"ra_{s['id']}.json","w"))
    A=sum(bool(x["col5"]) and bool(ra(x)) for x in r);amb=sum(bool(x["col4"]) and (("AMBIG" in x["border_status"]) or (x["border_status"]=="PASS_BORDER" and not ra(x))) for x in r)
    print("RA",s["id"],"cols",[sum(x[f"col{c}"] for x in r) for c in range(1,6)],"PASS",A,"AMBIG",amb,"of",NR,dict(Counter(x["border_status"] for x in r)),"q",round(np.mean([x["q_hat"] for x in r]),4),"LC",res[s["id"]]["generator_diagnostics"].get("mean_left_to_conc_ratio"),{k:v for k,v in res[s["id"]]["generator_diagnostics"].items() if "conc" in k or "bb" in k},"OR",round(np.mean([x["or_hat"] for x in r]),4),round(time.time()-t0),flush=True)
if __name__=="__main__":
    import sweep
    src,meta,cv,grid,pi=load();PWM[0]=src.pwm_pm15;print("ctx",flush=True)
    with mp.get_context("fork").Pool(int(os.environ.get("NW","3")),maxtasksperchild=1) as p:
        for _ in p.imap_unordered(one,list(enumerate(SC)),chunksize=1):pass
    print("ALLDONE")
