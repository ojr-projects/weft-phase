# Border artefact mixed with a small real effect, builder's own Border_Sym generator at full size; real part added through the sequence score
from replay import *
import sys
def mjob(a):
    ortru,g,idx,pm=a;src=C._WORKER_CTX["tile_source_18"];grid=C._WORKER_CTX["grid"];f0=int(grid.f0_index)
    w=C._WORKER_CTX["proj_info"][10]["w_cos_1df"][:,f0];sd=float(pm["ortho"]["sd_within"][10][f0]);b=np.log(ortru)/sd;f=C.compute_chunk_null_components
    def h(seg,tl,ix,*r):
        c=f(seg,tl,ix,*r);code=seg&7;W=(code==0)|(code==3);G=(code==1)|(code==2);st=(W[:,:-1]&W[:,1:]).astype(np.float32)-(G[:,:-1]&G[:,1:]).astype(np.float32)
        sw=np.lib.stride_tricks.sliding_window_view(st,146,axis=1)[tl,ix];c["m15"]=c["m15"]+b*(sw@w.astype(np.float32));return c
    C.compute_chunk_null_components=h
    CFG["Null_Border_Sym"]=(400000,dict(truth_mode="Border_Sym",sigma_site_hotspot=1.1,simulate_borders=True,gamma_L_std=g,gamma_R_std=g,border_base_logit=-1.08),1,0,0)
    o=job(("Null_Border_Sym",idx,pm,None));B=o["border_summary_by_m"][10]
    return dict(OR_real=ortru,gamma=g,n=len(idx),OR_C=float(np.mean([x["or_C"] for x in B])),OR_LR=float(np.mean([(x["or_L"]+x["or_R"])/2 for x in B])),explained=float(np.mean([x["exp_frac"] for x in B])),border_pass=sum(x["passes"] for x in B),cols=[sum(o["gate_results_by_m"][10]["per_draw_passes"][f"col{c}"]) for c in(1,2,3,4,5)],sec=round(o["sec"]))
if __name__=="__main__":
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);pm=pickle.load(open(S+"pools.pkl","rb"))["Border_Sym"]
    T=[(1.0,.035,list(range(1000,1008)),pm),(1.02,.02,list(range(1010,1018)),pm)]
    with mp.get_context("fork").Pool(2,maxtasksperchild=1) as p:
        for r in p.imap_unordered(mjob,T,chunksize=1):print(json.dumps(r),flush=True)
