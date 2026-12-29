# real DEV tiles, SYNTHETIC events: per-tile stratum counts kept, positions drawn from motif model + planted a*z. No observed position used.
import sys,time,math,json,numpy as np,resource
sys.path.insert(0,"/home/oliver/code/weft-phase")
from investigations.tree_of_life import exp_a_order4_runner as r
pipe=r.pipe; mode=sys.argv[1]; a=float(sys.argv[2]); d=np.load("tiles.npz")
grid,pi=pipe.build_order4_projectors(mask_radii=(10,)); f0=grid.f0_index
keep=(d["tblk"]%10==0); d={k:(d[k][keep] if k in("seq","e4","imm","d3","tblk","cL","cR","cC") else d[k]) for k in d.files}; d["P"]=np.flatnonzero(d["cC"]>0)
mk=lambda ix,blk:r.VectorizedPackedTileSource(d["seq"][ix],d["e4"][ix],d["pwm"],blk,pi,tile_imm31_mask=d["imm"][ix],d3mer_147_cache=d["d3"][ix])
n=d["tblk"].size; us=mk(slice(None),d["tblk"]); rng=np.random.default_rng(41)
cnt=[d["cL"],d["cR"],d["cC"]]; ev=[[],[],[]]; t0=time.time(); sd=None
for ch in us.iter_chunks(mask_radius=10):
    if sd is None: z=ch.Z_chunk[:,f0]; sd=float(np.std(z))
    base=ch.X_chunk[:,:11].sum(1)+a*ch.Z_chunk[:,f0]/sd
    for li,t in enumerate(ch.tile_indices):
        s=ch.tile_starts[li]; m=ch.tile_sizes[li]; e=base[s:s+m]; p=np.exp(e-e.max()); cp=np.cumsum(p); 
        for k in range(3):
            c=int(cnt[k][t])
            if c: ev[k].append((np.full(c,t),np.minimum(np.searchsorted(cp,rng.random(c)*cp[-1]),m-1)))
print("one full pass over union (X, 91 Z) + sampling s",round(time.time()-t0,1),flush=True)
E=[pipe.SparseDrawEvents(np.concatenate([x[0] for x in q]),np.concatenate([x[1] for x in q]),np.ones(sum(x[0].size for x in q)),rng.integers(0,17,sum(x[0].size for x in q))) for q in ev]
if mode=="border":
    t=time.time(); g=pipe.evaluate_border_recovery_gate(us,*E,n_blocks=d["ublk"].size,sd_within_f0=sd)
    print("UNION BORDER GATE s",round(time.time()-t,1),g["border_status"],g["convergence"],[round(g[k],4) for k in("or_left_only","or_right_only","or_concordant","border_corrected_or","q_hat","artefact_share_corr")],g["fail_reasons"])
else:
    P=d["P"]; key=d["ublk"][d["tblk"][P]]; ub,blk=np.unique(key,return_inverse=True); ps=mk(P,blk); C=E[2]; C=pipe.SparseDrawEvents(np.searchsorted(P,C.tile_idx),C.local_cand_idx,C.weight,C.plant_idx)
    cv=pipe.build_buffered_block_folds(ub,pipe.DEV_CHROMS_ORDER,np.bincount(blk[C.tile_idx],minlength=ub.size))
    t=time.time(); s=pipe.fit_order4_cv_and_scores_batch(ps,[C],cv,grid,mask_radius=10,warm_start=None,r_batch=1,include_model3=True,exact_oof_all_freqs=True); print("CV + model3, one mask s",round(time.time()-t,1),"converged",s["all_converged"],flush=True)
    t=time.time(); g=pipe.evaluate_order4_gates(s,cv,grid,pi,[f"P{i}" for i in range(17)],n_boot_spec=2000); print("gates s",round(time.time()-t,1),{k:(v or {}).get("pass_count") for k,v in g["waterfall"].items()},g["step_diagnostics"]["col1_or_hat"],g["step_diagnostics"]["col1_mean_deff_100kb"])
print("maxrss GB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
