# Frozen pipe.evaluate_border_recovery_gate on synthetic PURE artefacts (no real signal), ~2,500 real DEV tiles, event totals near the real ones
from het import *
def J(a):
    nm,ortrue,g,qs,ws,seed=a;G=C._WORKER_CTX;src=G["tile_source_20"];grid=G["grid"];k=G["tile_k"];f0=int(grid.f0_index);sd=.111817;rng=np.random.default_rng(seed);ev={s:[[],[]] for s in(0,1,2)};n=src.n_tiles
    for i in range(0,n,200):
        t=np.arange(i,min(n,i+200));X,sz,st,tl,ix,sw=src.compute_chunk_x_and_sw(t,need_sw=True);cp=C.compute_chunk_null_components(src.tile_seq_packed[t],tl,ix,src.pwm_pm15,X[:,16],X[:,14],X[:,15]);z=(sw@G["proj_info"][10]["w_cos_1df"][:,f0])/sd;eta=cp["m15"]+cp["m_sh"]+math.log(ortrue)*z
        for li,ti in enumerate(t):
            a0,m=st[li],sz[li];zz=z[a0:a0+m]-z[a0:a0+m].mean();e=eta[a0:a0+m]+rng.normal(0,.3,m);p=np.exp(e-e.max());c=np.cumsum(p/p.sum());N=rng.poisson(k[ti]/float(ws@qs**2));j=np.minimum(np.searchsorted(c,rng.random(N)),m-1)
            q=expit(logit(qs[rng.choice(len(qs),N,p=ws)])+g*zz[j]);L=rng.random(N)<q;Rr=rng.random(N)<q
            for s,mk in((0,L&~Rr),(1,Rr&~L),(2,L&Rr)):ev[s][0].append(np.full(mk.sum(),ti));ev[s][1].append(j[mk])
    E=[pipe.SparseDrawEvents(np.concatenate(ev[s][0]).astype(np.int32),np.concatenate(ev[s][1]).astype(np.int64),np.ones(sum(map(len,ev[s][0])))) for s in(0,1,2)]
    P=pipe.PackedTileSource(src.tile_seq_packed,src.tile_e4_mask,src.pwm_pm15,src.tile_block_idx,G["proj_info"],tile_imm31_mask=src.tile_imm31_mask,d3mer_147_cache=src.d3mer_147_cache)
    b=pipe.evaluate_border_recovery_gate(P,E[0],E[1],E[2],n_blocks=int(src.tile_block_idx.max())+1,sd_within_f0=sd,chunk_tiles=200);qC=float(ws@qs**3/(ws@qs**2))
    return dict(case=nm,seed=seed,qC=round(qC,3),n=[len(x.tile_idx) for x in E],status=b["border_status"],share=round(b["artefact_share_corr"],3),q_hat=round(b["q_hat"],4),L=round(b["or_left_only"],4),R=round(b["or_right_only"],4),C=round(b["or_concordant"],4),corr=round(b["border_corrected_or"],4),p_LR=round(b["p_left_minus_right"],3))
if __name__=="__main__":
    meta,pwm,grid,pi,cv,cache=base();keep=np.flatnonzero(meta["tile_block_idx"]%18==3);m=dict(meta);ub,bi=np.unique(meta["tile_block_idx"][keep],return_inverse=True);m.update(tile_k=meta["tile_k"][keep]*18,tile_block_idx=bi.astype(np.int64));ca=dict(cache);[ca.__setitem__(k,cache[k][keep]) for k in("tile_seq_packed","tile_e4_mask","tile_imm31_mask","d3mer_147_cache")]
    ctx(m,pwm,grid,pi,cv,ca);q=.2538;H=(np.array([q]),np.array([1.]));A=two(q,.094,.10);B_=two(q,.127,.08);D=two(q,.140,.06)
    T=[("uniform",1.,.036,*H,1),("data lower bound",1.,.045,*A,2),("qC .50",1.,.055,*B_,3),("qC .50",1.,.055,*B_,4),("qC .50",1.,.055,*B_,5),("qC .55",1.,.06,*D,6)]
    with mp.get_context("fork").Pool(4,maxtasksperchild=1) as p:
        for r in p.imap_unordered(J,T,chunksize=1):print(json.dumps(r,default=float),flush=True)
