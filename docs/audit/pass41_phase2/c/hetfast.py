# Fast cross-check of het.py: same generator; own 21-parameter Newton fit per stratum on a tile subset, shares from betas with event counts of that subset
from het import *
def fit(src,t_all,ev,f0,sd):
    th=np.zeros(21);K=np.bincount(ev[0],minlength=src.n_tiles)
    CH=[]
    for i in range(0,len(t_all),400):
        t=t_all[i:i+400];X,sz,st,tl,ix,_=src.compute_chunk_x_and_sw(t,need_sw=False);z=src.get_chunk_z_f0_4(t,f0_idx=f0,mask_radii=(10,))[:,0]/sd;CH.append((t,np.column_stack([X,z]).astype(np.float32),st,tl))
    o=np.argsort(ev[0],kind="stable");et,ec=ev[0][o],ev[1][o];off=np.searchsorted(et,np.arange(src.n_tiles+1));S=np.zeros(21)
    for t,A,st,tl in CH:
        for li,ti in enumerate(t):
            a,b=off[ti],off[ti+1]
            if b>a:S+=A[st[li]+ec[a:b]].sum(0,dtype=float)
    for it in range(12):
        g=S.copy();H=np.eye(21)*1e-6
        for t,A,st,tl in CH:
            e=A@th.astype(np.float32);e-=np.maximum.reduceat(e,st)[tl];q=np.exp(e);q/=np.add.reduceat(q,st)[tl];k=K[t];w=q*k[tl];g-=w@A;m=np.add.reduceat(q[:,None]*A,st);H+=(A*w[:,None]).T@A-(m*k[:,None]).T@m
        d=np.linalg.solve(H,g);th+=d
        if abs(d).max()<1e-5:break
    return th[20],1/math.sqrt(np.linalg.inv(H)[20,20]**-1)
def J(a):
    nm,ortrue,g,qs,ws,seed=a;src=C._WORKER_CTX["tile_source_20"];grid=C._WORKER_CTX["grid"];k=C._WORKER_CTX["tile_k"];f0=int(grid.f0_index);sd=.111817;rng=np.random.default_rng(seed)
    t_all=np.sort(rng.choice(src.n_tiles,6000,False));boost=6;ev={s:[[],[]] for s in(0,1,2)}
    for i in range(0,len(t_all),200):
        t=t_all[i:i+200];X,sz,st,tl,ix,_=src.compute_chunk_x_and_sw(t,need_sw=False);cp=C.compute_chunk_null_components(src.tile_seq_packed[t],tl,ix,src.pwm_pm15,X[:,16],X[:,14],X[:,15]);z=src.get_chunk_z_f0_4(t,f0_idx=f0,mask_radii=(10,))[:,0]/sd;eta=cp["m15"]+cp["m_sh"]+math.log(ortrue)*z
        for li,ti in enumerate(t):
            a0,m=st[li],sz[li];zz=z[a0:a0+m]-z[a0:a0+m].mean();e=eta[a0:a0+m];p=np.exp(e-e.max());c=np.cumsum(p/p.sum());N=rng.poisson(boost*k[ti]/float(ws@qs**2));j=np.minimum(np.searchsorted(c,rng.random(N)),m-1)
            q=expit(logit(qs[rng.choice(len(qs),N,p=ws)])+g*zz[j]);L=rng.random(N)<q;Rr=rng.random(N)<q
            for s,mk in((0,L&~Rr),(1,Rr&~L),(2,L&Rr)):ev[s][0].append(np.full(mk.sum(),ti));ev[s][1].append(j[mk])
    E=[(np.concatenate(ev[s][0]),np.concatenate(ev[s][1])) for s in(0,1,2)];n=[len(e[0]) for e in E];b=[fit(src,t_all,e,f0,sd) for e in E];qh=2*n[2]/(2*n[2]+n[0]+n[1]);av=(b[0][0]+b[1][0])/2;bc=b[2][0];qC=float(ws@qs**3/(ws@qs**2))
    return dict(case=nm,OR=[round(math.exp(x[0]),4) for x in b],se=[round(x[1],4) for x in b],n=n,q_hat=round(qh,4),est_share=round(2*(1-qh)*(bc-av)/bc,3),true_share=round(2*(1-qC)*g/(2*(1-qC)*g+math.log(ortrue)),3),raw=round((bc-av)/bc,3),OR_corr=round(math.exp(2*(1-qh)*av-(1-2*qh)*bc),4))
if __name__=="__main__":
    meta,pwm,grid,pi,cv,cache=base();ctx(meta,pwm,grid,pi,cv,cache);q=.2538;H=(np.array([q]),np.array([1.]));A=two(q,.094,.10);B=two(q,.127,.08)
    T=[("hom pure",1.0,.036,*H,1),("lowerbound pure",1.0,.045,*A,2),("qC=.5 pure",1.0,.055,*B,3),("lowerbound mix 1.02",1.02,.026,*A,4),("hom mix",1.02,.026,*H,6)]
    with mp.get_context("fork").Pool(2,maxtasksperchild=1) as p:
        for r in p.imap_unordered(J,T,chunksize=1):print(json.dumps(r,default=float),flush=True)
