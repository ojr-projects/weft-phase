# Order 3: (a) exact replay of whole archived units by committed code+seeds; (b) same code, tails the 2 outer columns cannot represent
import sys,os,json,time,pickle
sys.argv=["x","--workers","4"];sys.dont_write_bytecode=True
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
S="/tmp/claude-1000/s/540458332330/scratchpad/audit41c/";R="/home/oliver/code/weft-phase";sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import numpy as np,multiprocessing as mp
import exp_a_blind_power_waterfall as W
pipe=W.pipe;t0=time.time();MODE=os.environ["MODE"]
_,pwm,_,_=W.verify_all_6_cache_hashes_and_load_motif();meta=W.load_blind_risk_set_structures()
seq,e4,imm,d3=W.extract_active_dev_tile_cache(meta);grid,pi=pipe.build_order4_projectors(mask_radii=W.ALL_MASKS)
z=W.precompute_fft_z_f0_flat(seq,e4,pi[10]["w_cos_1df"][:,grid.f0_index]);cv=pipe.build_buffered_block_folds(meta["uniq_blocks"],meta["chrom_names"],meta["block_k_bb"],n_folds=5,buffer_bp=pipe.BUFFER_BP)
src=W.FastPackedTileSource(seq,e4,pwm,meta["tile_block_idx"],pi,tile_imm31_mask=imm,d3mer_147_cache=d3,z_f0_flat=z)
print("ctx",round(time.time()-t0),flush=True);orig=W._compute_chunk_m_out
def custom(offs,wt):                       # wt[(off)] = per-base logit at that offset (A,C,G,T,N)
    def f(segs,lt,cp,p5):
        code=segs&np.uint8(7);o=np.zeros(cp.size)
        for a in offs:o+=wt[a][code[lt,pipe.HALF_L+cp+a]]
        return o
    return f
p5=src.pwm_pm15;out5=np.array([-15,-14,-13,-12,-11,11,12,13,14,15])
gc=np.array([-.5,.5,.5,-.5,0.])
def tail(name):
    if name=="published":return orig
    if name=="altGC":      # symmetric under reverse complement, zero mean GC weight: +-.35 logit, alternating by position
        s={11:1,12:-1,13:0,14:1,15:-1};return custom(out5,{o:.35*s[abs(o)]*gc*2*.5*2 for o in out5})
    if name=="ctrl":return custom(list(out5),{o:.5*p5[15+o] for o in out5})
    if name in("half25","half20","altGC.1"):
        if name=="altGC.1":f=tail("altGC");return lambda *a:.1/.35*f(*a)
        H=25 if name=="half25" else 20;d={o:.5*p5[15+o] for o in out5};m=p5[[15+o for o in(-15,-14,-13,-12,-11)]].mean(0);m2=p5[[15+o for o in(11,12,13,14,15)]].mean(0)
        d.update({-o:.5*m for o in range(16,H+1)});d.update({o:.5*m2 for o in range(16,H+1)});return custom(list(d),d)
    if name=="broad25":    # published mean outer profile carried on to +-25
        m=p5[[15+o for o in(-15,-14,-13,-12,-11)]].mean(0);m2=p5[[15+o for o in(11,12,13,14,15)]].mean(0)
        d={o:p5[15+o] for o in out5};d.update({-o:m for o in range(16,26)});d.update({o:m2 for o in range(16,26)});return custom(list(d),d)
    if name=="CpGstep":    # purine/pyrimidine position-specific, no GC and no WW-SS content
        ry=np.array([.35,-.35,.35,-.35,0.]);return custom(out5,{o:(1 if o<0 else -1)*(1 if abs(o)%2 else -1)*ry for o in out5})
if __name__=="__main__":
    J=json.load(open(R+"/results/tol_exp_a_power_waterfall.json"))["waterfall_by_tail"]
    if os.environ.get("SHOW"):
        print("outer PWM\n",p5[[15+o for o in out5]].round(3));sys.exit()
    W._PWR_CTX.update(src_20=src,meta=meta,cv_info=cv,grid=grid,proj_info=pi)
    if MODE=="replay":
        rng=np.random.default_rng(4141);U=[(t,s) for t in J for s in J[t] if "jitter" not in s];pick=[U[i] for i in rng.choice(len(U),3,False)]
        if ("tail_1p0","B_target_10p3_OR1p05") not in pick:pick.append(("tail_1p0","B_target_10p3_OR1p05"))
        print("units",pick,flush=True);B={};w=None
        for i,ts in enumerate((0.,.5,1.)):          # warm start comes from tail 0, as in main()
            B["tail_%.1f"%ts if 0 else ("tail_%.1f"%ts).replace(".","p")]=b=W.fit_pooled_baseline_compact(src,meta,cv,grid,pi,tail_strength=ts,masks_geom=W.ALL_MASKS,warm_start_theta=w,seed=202601+i*17)
            if w is None:w=b["th0_full"].copy()
        W._PWR_CTX["bases"]=B;T=[]
        for t,s in pick:
            i=list(J).index(t);sc=W.build_scenario_specs(grid,tail_strength=(0.,.5,1.)[i]);k=[x["id"] for x in sc].index(s);T.append((t,(0.,.5,1.)[i],i*500000,k,sc[k],t,100,200))
        print("bases",round(time.time()-t0),flush=True);tot=bad=0;mx=0
        with mp.get_context("fork").Pool(int(os.environ.get("NW","4"))) as p:
            for t,s,o in p.imap_unordered(W._pwr_worker_run_unit,T):
                n=b_=0;u=0
                for m,e in o["by_mask"].items():
                    for a,b in zip(e["per_draw_records"],J[t][s]["by_mask"][m]["per_draw_records"]):
                        for q in b:
                            n+=1;d=a[q]!=b[q];b_+=d
                            if d and isinstance(b[q],float):u=max(u,abs(a[q]-b[q]))
                print(t,s,"records",sum(len(e["per_draw_records"]) for e in o["by_mask"].values()),"fields",n,"differ",b_,"max abs",u,round(time.time()-t0),flush=True)
    elif MODE=="extra":     # noisy single borders at the real L:C ratio, and mixtures between the failing and clean cases
        b=W.fit_pooled_baseline_compact(src,meta,cv,grid,pi,tail_strength=0.,masks_geom=(10,),seed=202601)
        W._PWR_CTX["bases"]={"x":b};b0=[x for x in W.build_scenario_specs(grid,tail_strength=0.) if x["id"]=="D_mix_1p02_tilt_0p03"][0];T=[]
        for k,(o,g,f) in enumerate([(1.05,0,.30),(1.03,.0135,0),(1.04,.01,0),(1.02,.015,0),(1.01,.02,.0),(1.05,0,.35)]):
            c=dict(b0,id=f"OR{o}_tilt{g}_noise{f}",or_pre=o,border_tilt_L=g,border_tilt_R=g,noise_single_border_frac=f);T.append(("x",0.,9_500_000,40+k,c,"x",60,200))
        with mp.get_context("fork").Pool(int(os.environ.get("NW","3"))) as p:
            for t,s,o in p.imap_unordered(W._pwr_worker_run_unit,T):
                r=o["by_mask"]["pm10"]["per_draw_records"];from collections import Counter
                print(s,[sum(x[f"col{c}"] for x in r) for c in range(1,6)],dict(Counter(x["border_status"] for x in r)),"OR_C %.4f L %.4f corr %.4f share %.3f sd %.3f q %.3f"%tuple(np.mean([x[k] for x in r]) if k!="sd" else np.std([x["art_share_corr"] for x in r]) for k in("or_C","or_L","or_corr","art_share_corr","sd","q_hat")),"ratio",o["generator_diagnostics"]["mean_left_to_conc_ratio"],"n>=1.05",sum(x["or_hat"]>=1.05 and x["col5"] for x in r),round(time.time()-t0),flush=True)
    else:
        for nm in MODE.split(","):
            W._compute_chunk_m_out=tail(nm);b=W.fit_pooled_baseline_compact(src,meta,cv,grid,pi,tail_strength=1.,masks_geom=(10,),seed=77)
            W._PWR_CTX["bases"]={"x":b};sc=[dict(x,masks=(10,)) for x in W.build_scenario_specs(grid,tail_strength=1.)];T=[("x",1.,9_000_000,k,sc[k],"x",int(os.environ.get("NR","60")),200) for k in(0,3)]
            with mp.get_context("fork").Pool(2) as p:
                for t,s,o in p.imap_unordered(W._pwr_worker_run_unit,T):
                    print(nm,s,{m:([sum(r[f"col{c}"] for r in e["per_draw_records"]) for c in range(1,6)],round(float(np.mean([r["or_hat"] for r in e["per_draw_records"]])),4),e["step_diagnostics"]["col3_strongest_rival_period_median_bp"]) for m,e in o["by_mask"].items()},round(time.time()-t0),flush=True)
