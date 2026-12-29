# Border gate under recovery that varies between events. Synthetic events only; frozen pipe.evaluate_border_recovery_gate at full DEV size.
from replay_setup import *
import math,multiprocessing as mp
from scipy.special import expit,logit
def two(qm,T,q1):    # classes q1<q2, weights of true events so that E[q2]/E[q]=qm, E[q3]/E[q]=T
    # detection-weighted (weight ~ w q): mean qm, second moment T
    q2=(T-qm*q1)/(qm-q1);a=(qm-q1)/(q2-q1);w=np.array([(1-a)/q1,a/q2]);return np.array([q1,q2]),w/w.sum()
def V(a):
    nm,ortrue,g,qs,ws,seed=a;t0=time.time();src=C._WORKER_CTX["tile_source_20"];grid=C._WORKER_CTX["grid"];pi=C._WORKER_CTX["proj_info"];cv=C._WORKER_CTX["cv_info"];k=C._WORKER_CTX["tile_k"]
    f0=int(grid.f0_index);sd=0.111817;rng=np.random.default_rng(seed);ev={0:[[],[]],1:[[],[]],2:[[],[]]};n=src.n_tiles
    for i in range(0,n,200):
        t=np.arange(i,min(n,i+200));X,sz,st,tl,ix,_=src.compute_chunk_x_and_sw(t,need_sw=False);cp=C.compute_chunk_null_components(src.tile_seq_packed[t],tl,ix,src.pwm_pm15,X[:,16],X[:,14],X[:,15])
        z=src.get_chunk_z_f0_4(t,f0_idx=f0,mask_radii=(10,))[:,0]/sd;eta=cp["m15"]+cp["m_sh"]+math.log(ortrue)*z
        for li,ti in enumerate(t):
            a0,m=st[li],sz[li];zz=z[a0:a0+m]-z[a0:a0+m].mean();e=eta[a0:a0+m]+rng.normal(0,1.1,m);p=np.exp(e-e.max());c=np.cumsum(p/p.sum())
            N=rng.poisson(k[ti]/float(ws@qs**2));j=np.minimum(np.searchsorted(c,rng.random(N)),m-1);q=expit(logit(qs[rng.choice(len(qs),N,p=ws)])+g*zz[j]);L=rng.random(N)<q;Rr=rng.random(N)<q
            for s,mk in((0,L&~Rr),(1,Rr&~L),(2,L&Rr)):
                if mk.any():ev[s][0].append(np.full(mk.sum(),ti,np.int32));ev[s][1].append(j[mk])
    E=[pipe.SparseDrawEvents(np.concatenate(ev[s][0]),np.concatenate(ev[s][1]).astype(np.int64),np.ones(sum(map(len,ev[s][0])))) for s in(0,1,2)];ts=time.time()-t0
    one=C.VectorizedPackedTileSource(src.tile_seq_packed,src.tile_e4_mask,src.pwm_pm15,src.tile_block_idx,pi,tile_imm31_mask=src.tile_imm31_mask,d3mer_147_cache=src.d3mer_147_cache,single_freq_idx=f0,include_outer_pm15_comp=True)
    b=pipe.evaluate_border_recovery_gate(one,E[0],E[1],E[2],n_blocks=len(cv["fold_of_block"]),sd_within_f0=sd,chunk_tiles=200)
    qC=float(ws@qs**3/(ws@qs**2));tru=2*(1-qC)*g/(2*(1-qC)*g+math.log(ortrue))
    return dict(case=nm,seed=seed,true_OR=ortrue,g=g,q=[round(float(x),3) for x in qs],qC=round(qC,3),status=b["border_status"],reasons=b["fail_reasons"],true_art_share=round(tru,3),est_share=round(b["artefact_share_corr"],3),q_hat=round(b["q_hat"],4),L=round(b["or_left_only"],4),R=round(b["or_right_only"],4),C=round(b["or_concordant"],4),corr=round(b["border_corrected_or"],4),p_cd=b["p_conc_given_det"],n=[len(x.tile_idx) for x in E],sim=round(ts),sec=round(time.time()-t0))
if __name__=="__main__":
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);q=.2538;H=(np.array([q]),np.array([1.]))
    A=two(q,.094,.10);B=two(q,.127,.08);print("classes",A,B,flush=True)
    ALL=[("hom pure",1.0,.036,*H,1),("lowerbound pure",1.0,.045,*A,2),("qC=.5 pure",1.0,.055,*B,3),("lowerbound mix",1.02,.026,*A,4),("qC=.5 mix",1.01,.045,*B,5),("hom clean1.05",1.05,0.,*H,6),("hom mix 1.03+.0135",1.03,.0135,*H,7),("qC=.5 pure",1.0,.055,*B,8)]
    T=[ALL[i] for i in (2,4,1,3,0)]
    with mp.get_context("fork").Pool(int(os.environ.get("NW","4")),maxtasksperchild=1) as p:
        for r in p.imap_unordered(V,T,chunksize=1):print(json.dumps(r,default=float),flush=True)
