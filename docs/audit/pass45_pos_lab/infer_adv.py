"""Pass 45: Monte-Carlo calibration of disk TOST, Fieller, twin matcher, 91-frequency score scan."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import inference_bounds as ib
which=sys.argv[1]; rng=np.random.default_rng(7)
if which=='bounds':
    R=2500; B=42
    L=np.linalg.cholesky(np.array([[1.,.5],[.5,2.]]))
    for nm,r in (('edge',.015),('zero',0.),('strong',.05)):
        eq=cov=ident=cr=0; w=[]
        for i in range(R):
            a=rng.uniform(0,2*np.pi); th=r*np.array([np.cos(a),np.sin(a)])
            x=th+(rng.normal(size=(B,2))@L.T)*.02
            m,c=x.mean(0),np.cov(x.T)/B
            t=ib.disk_tost_equivalence(m,c,.015,df=B-1,n_grid=72); f=ib.fieller_phase_ci(m,c,df=B-1)
            eq+=t.equivalent_below_delta; cr+=(t.r_upper_95>=r); ident+=f.phase_identifiable; cov+=ib.angle_in_circular_ci(np.degrees(a),f)
        print(f"|theta|={r}: TOST equivalent rate={eq/R:.4f} Ru95 coverage={cr/R:.4f} Fieller identifiable={ident/R:.4f} coverage={cov/R:.4f}")
elif which=='twin':
    N=600; pos=np.sort(rng.choice(20000,N,replace=False)); feat=rng.normal(size=N)
    m=ib.StratifiedTwinMatcher(k_twins=None,stratify_by_kmer=False,stratify_by_frame=False,stratify_by_region=False)
    blk=pos//2000; ident=np.arange(N); perm=rng.permutation(N)
    a=m.match_local_band(pos,feat,ident,node_block_ids=blk); b=m.match_local_band(pos,feat,perm,node_block_ids=blk)
    print('all nodes as events, sorted vs permuted event order: est',a.estimate,b.estimate,'block var',a.block_cov.ravel(),b.block_cov.ravel(),'expected equal')
    # all-nodes symmetric estimate must vanish
    print('symmetric all-event estimate (should be 0):',a.estimate)
else:
    fam=which; seed=int(sys.argv[2]); rng=np.random.default_rng(seed); g=ib.build_competitor_grid(); rej=np.zeros(4); R=60
    ps=[]
    for i in range(R):
        nb=40; n=1200; b=rng.integers(0,nb,n); be=rng.normal(size=nb)*.4
        t=np.arange(n)*0+rng.uniform(0,5000,n); ph=2*np.pi*t[:,None]*g.freqs[None]; z=np.exp(1j*ph)
        x=rng.normal(size=(n,2)); eta=-1+.4*x[:,0]+be[b]
        if fam=='negbin':
            mu=np.exp(eta+1.5); y=rng.negative_binomial(2,2/(2+mu)); r=ib.fit_overdispersed_null_and_scan_91freq(y,z,family=fam,x_nuisance=x,block_ids=b,seed=i)
        else:
            nt=rng.integers(1,12,n); p=1/(1+np.exp(-eta)); p=rng.beta(4*p,4*(1-p)); y=rng.binomial(nt,p); r=ib.fit_overdispersed_null_and_scan_91freq(y,z,family=fam,n_trials=nt,x_nuisance=x,block_ids=b,seed=i)
        rej+=[r.p_f0_sandwich<.05,r.p_fwer_on<.05,r.p_f0_lrt_unclustered_diagnostic<.05,r.simultaneous_beats_offband]
    print(fam,seed,'R=%d null rejections: sandwich f0 %d, FWER on-band %d, LRT %d, beats-offband %d'%(R,*rej))
