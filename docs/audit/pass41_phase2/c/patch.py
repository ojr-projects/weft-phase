s=open("o3.py").read();h,_=s.split("    else:\n        for nm in MODE")
s=h+'''    elif MODE=="extra":     # noisy single borders at the real L:C ratio, and mixtures between the failing and clean cases
        b=W.fit_pooled_baseline_compact(src,meta,cv,grid,pi,tail_strength=0.,masks_geom=W.ALL_MASKS,seed=202601)
        W._PWR_CTX["bases"]={"x":b};b0=[x for x in W.build_scenario_specs(grid,tail_strength=0.) if x["id"]=="D_mix_1p02_tilt_0p03"][0];T=[]
        for k,(o,g,f) in enumerate([(1.05,0,.30),(1.03,.0135,0),(1.04,.01,0),(1.02,.015,0),(1.01,.02,.0),(1.05,0,.35)]):
            c=dict(b0,id=f"OR{o}_tilt{g}_noise{f}",or_pre=o,border_tilt_L=g,border_tilt_R=g,noise_single_border_frac=f);T.append(("x",0.,9_500_000,40+k,c,"x",60,200))
        with mp.get_context("fork").Pool(int(os.environ.get("NW","3"))) as p:
            for t,s,o in p.imap_unordered(W._pwr_worker_run_unit,T):
                r=o["by_mask"]["pm10"]["per_draw_records"];from collections import Counter
                print(s,[sum(x[f"col{c}"] for x in r) for c in range(1,6)],dict(Counter(x["border_status"] for x in r)),"OR_C %.4f L %.4f corr %.4f share %.3f sd %.3f q %.3f"%tuple(np.mean([x[k] for x in r]) if k!="sd" else np.std([x["art_share_corr"] for x in r]) for k in("or_C","or_L","or_corr","art_share_corr","sd","q_hat")),"ratio",o["generator_diagnostics"]["mean_left_to_conc_ratio"],"n>=1.05",sum(x["or_hat"]>=1.05 and x["col5"] for x in r),round(time.time()-t0),flush=True)
    else:
        for nm in MODE'''+_
open("o3b.py","w").write(s)
