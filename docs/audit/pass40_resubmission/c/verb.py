# frozen pipeline verbatim (fit_order4_cv_and_scores_batch + gates + border gate) on replayed full-size draws, +-10 mask
from replay_setup import *
import math
import multiprocessing as mp
def V(a):
    o,j=a;i=o["idx"][j];n=o["scenario"];t0=time.time();d=pipe.SparseDrawEvents(o["events"][i][0],o["events"][i][1],np.ones(len(o["events"][i][0])),o["events"][i][2])
    src=C._WORKER_CTX["tile_source_18"];cv=C._WORKER_CTX["cv_info"];grid=C._WORKER_CTX["grid"];pi=C._WORKER_CTX["proj_info"]
    s=pipe.fit_order4_cv_and_scores_batch(src,[d],cv,grid,mask_radius=10,include_model3=False,exact_oof_f0=True,r_batch=1,chunk_tiles=150);bg=None
    if o["LR"]:
        L=o["LR"][i];one=C.VectorizedPackedTileSource(src.tile_seq_packed,src.tile_e4_mask,src.pwm_pm15,src.tile_block_idx,pi,tile_imm31_mask=src.tile_imm31_mask,d3mer_147_cache=src.d3mer_147_cache,single_freq_idx=int(grid.f0_index))
        bg=pipe.evaluate_border_recovery_gate(one,pipe.SparseDrawEvents(L[0],L[1],np.ones(len(L[0]))),pipe.SparseDrawEvents(L[2],L[3],np.ones(len(L[2]))),d,n_blocks=len(cv["fold_of_block"]),sd_within_f0=float(s["sd_within"][grid.f0_index]),chunk_tiles=150)
    g=pipe.evaluate_order4_gates(s,cv,grid,pi,C._WORKER_CTX["plant_names"],border_gate_results=bg,n_boot_spec=400,seed=5)
    sd=g["step_diagnostics"];f=grid.f0_index;U=s["U_blk_full"][0,:,f];k=s["block_k"][0]>0;Vv=s["V_blk_full"][0,:,f];e=U[k]-U.sum()*Vv[k]/Vv.sum();z=U.sum()/math.sqrt(k.sum()/(k.sum()-1)*(e@e))
    b=o["border_summary_by_m"][10][j] if o["border_summary_by_m"] else None
    return dict(null=n,i=i,p_verb=2*C.norm.sf(abs(z)),p_batch=o["diag_by_m"][10]["p_col1"][j],or_verb=sd["col1_mean_or_hat"],or_batch=o["diag_by_m"][10]["or_hat"][j],oof_verb=sd["col2_oof_delta_ll_per_event_mean"],oof_batch=o["diag_by_m"][10]["oof_dll_per_ev"][j],
      gates_verb=[int(g["per_draw_passes"][f"col{c}"][0]) for c in(1,2,3,4)],gates_batch=[int(o["gate_results_by_m"][10]["per_draw_passes"][f"col{c}"][j]) for c in(1,2,3,4)],margin=sd["col3_observed_margin_mean"],rival=sd["col3_strongest_rival_period_median_bp"],
      border_verb=None if bg is None else (bg["passes_border_gate"],bg["or_left_only"],bg["or_right_only"],bg["or_concordant"],bg["p_left_minus_right"],bg["explained_frac"]),border_batch=None if b is None else (b["passes"],b["or_L"],b["or_R"],b["or_C"],b["p_LR"],b["exp_frac"]),sec=round(time.time()-t0))

if __name__=="__main__":
    t0=time.time();meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);pick,outs=pickle.load(open(S+"replay_out.pkl","rb"));T=[];seen={}
    for o in outs:
        n=o["scenario"]
        if n in seen: continue
        if n=="Null_E31": js=[j for j in range(len(o["idx"])) if o["gate_results_by_m"][10]["per_draw_passes"]["col2"][j]][:1] or [0]
        else: js=[0]
        if n=="Null_S1": js=[j for j in range(len(o["idx"])) if o["diag_by_m"][10]["p_col1"][j]<.025][:1]
        seen[n]=1
        if n!="Null_Border_Asym": T+=[(o,j) for j in dict.fromkeys(js)]
    with mp.get_context("fork").Pool(4,maxtasksperchild=1) as p:
        for r in p.imap_unordered(V,T,chunksize=1): print(json.dumps(r,default=float),flush=True)
    print("wall",round(time.time()-t0))
