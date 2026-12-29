"""Operating characteristics of the pipeline's OWN evaluate_border_recovery_gate. Synthetic only.
Counts per candidate are Poisson; events at one site are collapsed into a weight (identical likelihood).
Sizes: real L/R/C = 442k/442k/150.5k divided by 1.2 (design effect of shared sites)."""
import sys,time,numpy as np,json
import synth as S; pipe=S.pipe
import multiprocessing as mp
rng=np.random.default_rng(3)
tiles,seq,e4,imm=S.make_genome(rng,n_blk=75,tpb=2,p_e4=.2); pwm=S.pwm_syn(rng)
grid,pi=pipe.build_order4_projectors((10,)); f0=grid.f0_index
key=np.array([c*100000+t//200 for c,t in tiles]); ub,blk=np.unique(key,return_inverse=True)
ps=pipe.PackedTileSource(seq,e4,pwm,blk,pi,tile_imm31_mask=imm)
Xs,Zs,sz=[],[],[]
for ch in ps.iter_chunks(mask_radius=10): Xs.append(ch.X_chunk);Zs.append(ch.Z_chunk);sz+=ch.tile_sizes.tolist()
X=np.vstack(Xs);Z=np.vstack(Zs); src=pipe.StackedTileSource(X,sz,blk,Z_by_mask={10:Z})
sz=np.array(sz);ti=np.repeat(np.arange(sz.size),sz);lc=np.concatenate([np.arange(k) for k in sz]);off=src.tile_offsets[:-1]
z=Z[:,f0];zc=z-(np.add.reduceat(z,off)/sz)[ti];sd=(zc@zc/(sz-1).sum())**.5;zs=zc/sd
base=X[:,:11].sum(1)
def soft(eta):
    e=np.exp(eta); return e/np.add.reduceat(e,off)[ti]/sz.size
sig=lambda x:1/(1+np.exp(-x))
NC=150529/1.2; NL=442500/1.2
def draw(r,b=0.,gL=0.,gR=0.,vis=0.,q=.254,noise=0.,scale=1.):
    lo=np.log(q/(1-q)); qL=sig(lo+gL*zs); qR=sig(lo+gR*zs)
    p=soft(base+(b+vis)*zs)          # vis: recovery common to both borders; same algebra as insertion
    N=NC*scale/(p@(qL*qR))
    p0=soft(base)                    # noise single-border calls: same motif, no 10.3 bp term
    c=r.poisson(N*p*qL*qR)
    if noise>0:                      # noise = share of single-border calls that are not real insertions
        n1=N*(p@(qL*(1-qR))); add=noise/(1-noise)*n1
    else: add=0.
    l=r.poisson(N*p*qL*(1-qR)+add*p0); rr=r.poisson(N*p*qR*(1-qL)+add*p0)
    def ev(c): k=c>0; return pipe.SparseDrawEvents(ti[k],lc[k],c[k].astype(float))
    return ev(l),ev(rr),ev(c)
def one(a):
    kw,seed=a; L,R,C=draw(np.random.default_rng(seed),**kw)
    g=pipe.evaluate_border_recovery_gate(src,L,R,C,n_blocks=ub.size,sd_within_f0=sd)
    zC=g["beta_concordant"]/g["se_concordant_block"]
    return g["passes_border_gate"],abs(zC)>pipe.Z_CRIT_TWO_SIDED,g["or_left_only"],g["or_right_only"],g["or_concordant"],g["explained_frac"],g["fail_a_sign"],g["fail_a_asym"],g["fail_b_recovery"],zC,(g["n_events_by_stratum"]["left_only"],g["n_events_by_stratum"]["concordant"])
l=np.log
SC=[]
for o in (1.02,1.034,1.05,1.08): SC.append((f"true OR {o}",dict(b=l(o))))
SC.append(("true OR 0.952",dict(b=-l(1.05))))
for g in (.02,.03,.04,.05,.08,.16,.25): SC.append((f"NULL, both borders tilt {g}",dict(gL=g,gR=g)))
for q in (.05,.10,.15,.35,.5): SC.append((f"NULL, both tilt .04, q={q}",dict(gL=.04,gR=.04,q=q)))
for o,g in ((1.01,.03),(1.01,.02),(1.02,.03),(1.02,.05),(1.03,.05)): SC.append((f"true {o} + both tilt {g}",dict(b=l(o),gL=g,gR=g)))
for g in (.03,.05,.08): SC.append((f"NULL, left tilt only {g}",dict(gL=g)))
for n in (.25,.4,.5,.6,.75): SC.append((f"true OR 1.05, {n:.0%} of single-border calls are noise",dict(b=l(1.05),noise=n)))
SC.append(("NULL, recovery common to both borders .05",dict(vis=.05)))
for s,nm in ((74209/150529,"1p1t size"),(.1,"0.1x"),(12555/150529,"10kb-thin size")): SC.append((f"true OR 1.05, {nm}",dict(b=l(1.05),scale=s))); 
for s in (12555/150529,): SC.append((f"NULL both tilt .16, 10kb-thin size",dict(gL=.16,gR=.16,scale=s)))
if __name__=="__main__":
    R=int(sys.argv[1]); np.set_printoptions(precision=3)
    print("cands",X.shape,"tiles",sz.size,"blocks",ub.size,"expected-frac formula 1/(2(1-q)) at q=.254:",1/(2*(1-.254)))
    print(f"{'scenario':58s} gate_pass  fixed&gate  OR_L OR_R OR_C  expl  signF asymF recF  medz")
    with mp.Pool(3) as p:
        for i,(n,kw) in enumerate(SC):
            o=p.map(one,[(kw,1000*i+k) for k in range(R)]); a=np.array([x[:10] for x in o],float)
            print(f"{n:58s} {a[:,0].mean():.2f}  {(a[:,0]*a[:,1]).mean():.2f}   {a[:,2].mean():.3f} {a[:,3].mean():.3f} {a[:,4].mean():.3f}  {np.median(a[:,5]):.2f}  {a[:,6].mean():.2f} {a[:,7].mean():.2f} {a[:,8].mean():.2f}  {np.median(a[:,9]):.1f} n(L,C)={o[0][10]}",flush=True)
