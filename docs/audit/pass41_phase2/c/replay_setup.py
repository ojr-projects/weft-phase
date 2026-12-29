# Rebuild the builder's pre-draw state from committed functions, then replay chosen draws by committed seed.
import sys,os,time,json,pickle
S="/tmp/claude-1000/s/540458332330/scratchpad/audit41c/";R="/home/oliver/code/weft-phase"
sys.dont_write_bytecode=True;sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import exp_a_blind_null_calibration as C          # sets 1 BLAS thread
import numpy as np
pipe=C.pipe
def structure():
    # tile bins, plants and flags are separate members of dev_border_strata.npz; center_0based and the events array are never opened
    z=np.load(C.CACHE_DIR/"dev_border_strata.npz",allow_pickle=False)
    m=((z["flags_bitmask"]&32)==0)&((z["flags_bitmask"]&128)!=0)&((z["elig_bitmask"]&16)!=0)&(z["border_stratum"]==2)
    c=z["chrom_idx"][m].astype(np.int64);t=z["tile_500_id"][m].astype(np.int64);p=z["plant_idx"][m]
    u,inv=np.unique(c*10_000_000+t,return_inverse=True);n=len(u);k=np.bincount(inv,minlength=n).astype(np.int32)
    ci=(u//10_000_000).astype(np.int16);ti=(u%10_000_000).astype(np.int32)
    ub,bi=np.unique(ci.astype(np.int64)*100_000+ti//C.TILES_PER_BLOCK,return_inverse=True)
    names=[str(x) for x in z["plant_names"]];pk=np.bincount(p,minlength=len(names)).astype(float)
    return dict(chrom_names=[str(x) for x in z["chrom_names"]],plant_names=names,plant_weights=pk/pk.sum(),n_tiles=n,n_blocks=len(ub),tile_chrom_idx=ci,tile_tid=ti,tile_k=k,tile_block_idx=bi.astype(np.int64),uniq_blocks=ub,block_k=np.bincount(bi,weights=k,minlength=len(ub)).astype(float))
def ctx(meta,pwm,grid,pi,cv,cache):
    a=[C.VectorizedPackedTileSource(cache["tile_seq_packed"],cache["tile_e4_mask"],pwm,meta["tile_block_idx"],pi,tile_imm31_mask=cache["tile_imm31_mask"],d3mer_147_cache=cache["d3mer_147_cache"],include_outer_pm15_comp=o) for o in(False,True)]
    a[0].precompute_z_f0_4_cache(int(grid.f0_index),mask_radii=C.ALL_MASK_RADII,chunk_tiles=200);a[1].z_f0_4_cache=a[0].z_f0_4_cache;a[1].z_f0_4_masks=a[0].z_f0_4_masks
    C._WORKER_CTX.update(tile_source_18=a[0],tile_source_20=a[1],tile_k=meta["tile_k"],plant_weights=meta["plant_weights"],cv_info=cv,grid=grid,proj_info=pi,plant_names=meta["plant_names"],unres_bg=cache["unres_bg"])
    return a
def base():
    pipe.enforce_dev_only_guards(C.DEV_CHROMS_ORDER,track="exp_a_maize_mu",check_corduroy_so=True)
    _,pwm,_,emp=C.verify_all_6_opportunity_caches_and_load_motif();meta=structure()
    grid,pi=pipe.build_order4_projectors(mask_radii=C.ALL_MASK_RADII);cv=pipe.build_buffered_block_folds(meta["uniq_blocks"],meta["chrom_names"],meta["block_k"])
    f=S+"devcache.pkl"
    if os.path.exists(f): cache=pickle.load(open(f,"rb"))
    else: cache=C.extract_full_dev_tile_cache_and_unres_bg(meta,pi,grid,n_unres_bg_total=40_000,seed=20261228+1);pickle.dump(cache,open(f,"wb"),4)
    return meta,pwm,grid,pi,cv,cache
if __name__=="__main__":
    t0=time.time();meta,pwm,grid,pi,cv,cache=base();print("structure",int(meta["tile_k"].sum()),meta["n_tiles"],meta["n_blocks"],cache["total_candidates"],round(time.time()-t0),flush=True)
    a=ctx(meta,pwm,grid,pi,cv,cache);W=5
    sa=C.run_step_a_population_bias_audit(a[0],a[1],meta["tile_k"],grid,pi,workers=W,chunk_tiles=200);print("stepA",round(time.time()-t0),flush=True)
    json.dump({k:v for k,v in sa.items() if k not in("theta_pop_20","fisher_pop_20","theta_pop_18","fisher_pop_18","S_fold_pop")},open(S+"stepA_replay.json","w"),indent=1)
    import multiprocessing as mp
    T=[(f,sa["theta_pop_20"][C._TRUTH_TO_STEPA[f]],sa["fisher_pop_20"][C._TRUTH_TO_STEPA[f]],sa["S_fold_pop"][f],200) for f in C._POOL_FAMILIES]
    with mp.get_context("fork").Pool(W) as p: pm=dict(p.map(C._precompute_one_family_pool_worker,T))
    pickle.dump(pm,open(S+"pools.pkl","wb"),4);print("pools",round(time.time()-t0),flush=True)
