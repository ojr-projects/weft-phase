# ~6,500 real DEV tiles (every 7th 100-kb block): batched calibration worker vs frozen pipeline functions, same draws, 20 columns, +-10
from replay import *
import math
def V(a):
    o,j,sc=a;t0=time.time();W=C._WORKER_CTX;grid,pi,cv,g0=W["grid"],W["proj_info"],W["cv_info"],W["tile_source_20"];e=o["ev"][j];f=lambda x,y,p=None:pipe.SparseDrawEvents(x,y,np.ones(len(x)),p) if p is not None else pipe.SparseDrawEvents(x,y,np.ones(len(x)))
    src=pipe.PackedTileSource(g0.tile_seq_packed,g0.tile_e4_mask,g0.pwm_pm15,g0.tile_block_idx,pi,tile_imm31_mask=g0.tile_imm31_mask,d3mer_147_cache=g0.d3mer_147_cache);d=f(e[0],e[1],e[2])
    s=pipe.fit_order4_cv_and_scores_batch(src,[d],cv,grid,mask_radius=10,include_model3=False,exact_oof_f0=True,exact_oof_all_freqs=True,r_batch=1,chunk_tiles=200);bg=None
    if o["lr"]:
        L=o["lr"][j];bg=pipe.evaluate_border_recovery_gate(src,f(L[0],L[1]),f(L[2],L[3]),d,n_blocks=len(cv["fold_of_block"]),sd_within_f0=float(s["sd_within"][grid.f0_index]),chunk_tiles=200)
    g=pipe.evaluate_order4_gates(s,cv,grid,pi,W["plant_names"],border_gate_results=bg,n_boot_spec=2000,seed=5);sd=g["step_diagnostics"];r=o["recs"]["pm10"][j]
    return dict(sc=sc,margin=sd.get("col3_observed_margin_mean"),p=(sd["col1_p_block"],r["p_col1"]),z=(sd["col1_z_block"],r["z_col1"]),or_=(sd["col1_or_hat"],r["or_hat"]),oof=(sd["col2_oof_delta_ll_per_event_mean"],r["oof_dll_per_ev"]),gates=([(g["per_draw_passes"].get(f"col{c}") or [-1])[0]*1 for c in(1,2,3,4,5)],[int(r[f"col{c}"]) for c in(1,2,3,4,5)]),
     border=None if bg is None else ([bg[k] for k in("border_status","or_left_only","or_right_only","or_concordant","border_corrected_or","p_left_minus_right","artefact_share_corr")],[r[k] for k in("border_status","or_L","or_R","or_C","or_corr","p_LR","art_share_corr")]),sec=round(time.time()-t0))
if __name__=="__main__":
    t0=time.time();meta,pwm,grid,pi,cv,cache=base();keep=np.flatnonzero(meta["tile_block_idx"]%18==3);n=len(keep)
    m=dict(meta);ub,bi=np.unique(meta["tile_block_idx"][keep],return_inverse=True);m.update(tile_k=meta["tile_k"][keep]*8,tile_block_idx=bi.astype(np.int64),uniq_blocks=meta["uniq_blocks"][ub]);m["block_k"]=np.bincount(bi,weights=m["tile_k"],minlength=len(ub)).astype(float)
    ca=dict(cache);[ca.__setitem__(k,cache[k][keep]) for k in("tile_seq_packed","tile_e4_mask","tile_imm31_mask","d3mer_147_cache")];cv=pipe.build_buffered_block_folds(m["uniq_blocks"],m["chrom_names"],m["block_k"]);a=ctx(m,pwm,grid,pi,cv,ca);print("tiles",n,"events",m["tile_k"].sum(),flush=True)
    sa=C.run_step_a_population_bias_audit(a[0],a[1],m["tile_k"],grid,pi,workers=3,chunk_tiles=200);P={}
    for f in("S1","E31","Border_Sym"):P[f]=C._precompute_one_family_pool_worker((f,sa["theta_pop_20"][C._TRUTH_TO_STEPA[f]],sa["fisher_pop_20"][C._TRUTH_TO_STEPA[f]],sa["S_fold_pop"][f],200))[1]
    print("pools",round(time.time()-t0),flush=True);T=[]
    for nm,cf,nd in(("S1",dict(truth_mode="S1",sigma_site_hotspot=1.1,simulate_borders=False),2),("E31",dict(truth_mode="E31",sigma_site_hotspot=1.1,simulate_borders=False),2),("mix",B(true_or=1.05,gamma_L_std=.03,gamma_R_std=.03),1)):
        o=job((nm,list(range(nd)),[4100+i for i in range(nd)],cf,P[cf["truth_mode"]],True));T+=[(o,j,nm) for j in range(nd)]
    print("batched",round(time.time()-t0),flush=True)
    with mp.get_context("fork").Pool(3,maxtasksperchild=1) as p:
        for r in p.imap_unordered(V,T,chunksize=1):print(json.dumps(r,default=float),flush=True)
