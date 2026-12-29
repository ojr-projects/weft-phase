# FROZEN pipeline functions verbatim on replayed full-size draws vs batched shortcut (+-10, 20 columns)
from replay_setup import *
import math,multiprocessing as mp
def V(a):
    o,j=a;i=o["idx"][j];n=o["n"];t0=time.time();e=o["ev"][j];d=pipe.SparseDrawEvents(e[0],e[1],np.ones(len(e[0])),e[2]);W=C._WORKER_CTX;grid,pi,cv=W["grid"],W["proj_info"],W["cv_info"];g0=W["tile_source_20"]
    if os.environ.get("PACKED")=="1":src=pipe.PackedTileSource(g0.tile_seq_packed,g0.tile_e4_mask,g0.pwm_pm15,g0.tile_block_idx,pi,tile_imm31_mask=g0.tile_imm31_mask,d3mer_147_cache=g0.d3mer_147_cache)
    else:src=g0
    s=pipe.fit_order4_cv_and_scores_batch(src,[d],cv,grid,mask_radius=10,include_model3=False,exact_oof_f0=True,r_batch=1,chunk_tiles=200);print(n,i,"cv done",round(time.time()-t0),flush=True);bg=None
    if o["lr"]:
        L=o["lr"][j];one=C.VectorizedPackedTileSource(g0.tile_seq_packed,g0.tile_e4_mask,g0.pwm_pm15,g0.tile_block_idx,pi,tile_imm31_mask=g0.tile_imm31_mask,d3mer_147_cache=g0.d3mer_147_cache,single_freq_idx=int(grid.f0_index),include_outer_pm15_comp=True)
        f=lambda x,y:pipe.SparseDrawEvents(x,y,np.ones(len(x)));bg=pipe.evaluate_border_recovery_gate(one,f(L[0],L[1]),f(L[2],L[3]),d,n_blocks=len(cv["fold_of_block"]),sd_within_f0=float(s["sd_within"][grid.f0_index]),chunk_tiles=200)
    g=pipe.evaluate_order4_gates(s,cv,grid,pi,W["plant_names"],border_gate_results=bg,n_boot_spec=2000,seed=5);sd=g["step_diagnostics"];r=o["recs"]["pm10"][j]
    return dict(null=n,draw=i,p_frozen=sd["col1_p_block"],p_cal=r["p_col1"],z_frozen=sd["col1_z_block"],z_cal=r["z_col1"],or_frozen=sd["col1_or_hat"],or_cal=r["or_hat"],oof_frozen=sd["col2_oof_delta_ll_per_event_mean"],oof_cal=r["oof_dll_per_ev"],
     gates_frozen=[bool(g["per_draw_passes"][f"col{c}"][0]) for c in(1,2,3,4,5)],gates_cal=[r[f"col{c}"] for c in(1,2,3,4,5)],border_frozen=bg and [bg[k] for k in("border_status","or_left_only","or_right_only","or_concordant","border_corrected_or","p_left_minus_right","artefact_share_corr")],border_cal=[r.get(k) for k in("border_status","or_L","or_R","or_C","or_corr","p_LR","art_share_corr")],sec=round(time.time()-t0))
if __name__=="__main__":
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);outs=pickle.load(open(S+"replay_out.pkl","rb"))
    def pick(n,key):
        return max(((o,j) for o in outs if o["n"]==n for j in range(len(o["idx"]))),key=lambda a:key(a[0]["recs"]["pm10"][a[1]]))
    T=[pick("Null_S1",lambda r:-r["p_col1"]),pick("Mix_1p02_0p03",lambda r:-r["art_share_corr"]),pick("Null_E31",lambda r:-r["p_col1"])]
    with mp.get_context("fork").Pool(3,maxtasksperchild=1) as p:
        for r in p.imap_unordered(V,T,chunksize=1):print(json.dumps(r,default=float),flush=True)
