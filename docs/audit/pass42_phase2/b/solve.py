from ctx import *
import pickle
t0=time.time();src,meta,cv,grid,pi=load();PWM[0]=src.pwm_pm15;print("ctx",time.time()-t0,flush=True)
rng=np.random.default_rng(1);sel=np.sort(rng.choice(np.flatnonzero(meta["tile_k_bb"]>0),4000,False));am=np.zeros(src.n_tiles,bool);am[sel]=True
K=np.asarray(meta["tile_k_bb"],float)
CH=[]
for ch in src.iter_chunks(chunk_tiles=200,active_tile_mask=am):
    segs=src.tile_seq_packed[ch.tile_indices];qL,qR=W._compute_tile_border_probs(segs,ch.cand_to_local_tile,ch.cand_local_pos)
    CH.append((segs,ch.cand_to_local_tile,ch.cand_local_pos,ch.X_chunk.astype(np.float32),ch.tile_starts,K[ch.tile_indices],B.compute_pooled_4band_features(segs,ch.cand_to_local_tile,ch.cand_local_pos),ch.X_chunk@W._GEN_THETA_NUIS+np.log(qL*qR)))
def sm(e,st,c2t):
    x=np.exp(e-np.maximum.reduceat(e,st)[c2t]);return x/np.add.reduceat(x,st)[c2t]
def diff(tf,full=False,th=None):
    # expected concordant composition minus 20-col MLE prediction, no sampling noise; hotspots enter as 6 lognormal replicates
    P=[];r=np.random.default_rng(5)
    for segs,c2t,cp,X,st,k,F,e in CH:
        ee=e+tf(segs,c2t,cp,None);P.append(sum(sm(ee+1.55*r.standard_normal(ee.size),st,c2t) for _ in range(6))/6)
    th=np.zeros(20) if th is None else th.copy();SX=sum(((p*c[5][c[1]])@c[3]) for p,c in zip(P,CH))
    for it in range(8):
        g=SX.copy();H=np.eye(20)*1e-6
        for c in CH:
            q=sm(c[3]@th,c[4],c[1]);w=q*c[5][c[1]];mu=np.add.reduceat(q[:,None]*c[3],c[4],axis=0);D=c[3]-mu[c[1]];g-=w@c[3];H+=(D*w[:,None]).T@D
        d=np.linalg.solve(H,g);th+=d
        if np.abs(d).max()<1e-7:break
    n=sum(c[5].sum() for c in CH);o=np.zeros(4)
    for p,c in zip(P,CH):o+=((p-sm(c[3]@th,c[4],c[1]))*c[5][c[1]])@c[6]
    return (o/n,th)
J=json.load(open(R+"/results/tol_exp_a_outer_band_margins.json"));k0=B.BAND_FEATURE_NAMES
d0,th0=diff(B._make_outer_tail_fn("ctrl",0.,PWM[0]));print("ctrl",d0.round(6),flush=True)
for r in J["sweep_records"]:
    d,_=diff(B._make_outer_tail_fn(r["kind"],r["amplitude"],PWM[0]),th=th0);print("builder",r["kind"],r["amplitude"],"mine",d.round(5),"theirs",[round(r["obs_minus_pred_4band"][k],5) for k in k0],round(time.time()-t0),flush=True)
O=np.array([.0004519,-.0001236,-.0012115,.0027312]);lo=np.array([-.0001447,-.0012945,-.001734,.0016398]);hi=np.array([.0010483,.0011251,-.0006605,.0038106]);M=np.array([.007737,.012498,.002399,.004792])
T={"obs":O,"farA":np.array([hi[0],lo[1],lo[2],hi[3]]),"farB":np.array([lo[0],hi[1],lo[2],hi[3]]),"farC":np.array([hi[0],hi[1],hi[2],hi[3]]),"farD":np.array([lo[0],lo[1],lo[2],lo[3]]),"marA":M*[1,-1,-1,1],"marB":M*[-1,1,-1,1]}
out={}
for sh in("flat","inner","outer"):
    J4=np.zeros((4,4))
    for i in range(4):
        b=np.zeros(4);b[i]=.2;J4[:,i]=(diff(tail(sh,b),th=th0)[0]-d0)/.2
    for nm,t in T.items():
        if nm.startswith("mar") and sh!="flat":continue
        b=np.linalg.solve(J4,t-d0);d=diff(tail(sh,b),th=th0)[0];b=b+np.linalg.solve(J4,t-d);d=diff(tail(sh,b),th=th0)[0]
        out[nm+"_"+sh]=dict(b=b.tolist(),target=list(map(float,t)),got=d.tolist());print(nm,sh,"b",b.round(3),"target",t.round(5),"got",d.round(5),round(time.time()-t0),flush=True)
json.dump(out,open(S+"tails.json","w"),indent=1)
