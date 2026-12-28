# end-to-end: mean slope zero, plant-specific slopes; block CV folds; k=1, own vectorised fit
import numpy as np,sys
from investigations.tree_of_life.choice_lab.clustered_cv import simultaneous_specificity_test as T, paired_oof_two_way_inference as Q
rng=np.random.default_rng(int(sys.argv[2]))
def ll(b,Z,o):
    e=b*Z; M=e.max(1,keepdims=True); return e[np.arange(len(o)),o]-M[:,0]-np.log(np.exp(e-M).sum(1))
def fit(Z,o):
    b=0.
    for _ in range(4):
        p=np.exp(b*Z); p/=p.sum(1,keepdims=True); mu=(p*Z).sum(1); b+=(Z[np.arange(len(o)),o]-mu).sum()/((p*Z*Z).sum(1)-mu**2).sum()
    return b
def one(S,G,tau,mean=0.,m=15,nr=2):
    B=S//5; b=np.repeat(np.arange(B),5); p=rng.integers(0,G,S); sl=mean+rng.normal(0,tau,G)
    Z=rng.normal(size=(1+nr,S,m)); o=np.argmax(sl[p][:,None]*Z[0]+rng.gumbel(size=(S,m)),1); fd=b*5//B; g=np.zeros((1+nr,S))
    for j in range(1+nr):
        for f in range(5):
            v=fd==f; g[j,v]=ll(fit(Z[j][~v],o[~v]),Z[j][v],o[v])+np.log(m)
    return g,p,b
S=int(sys.argv[2]);G=int(sys.argv[1]);tau=float(sys.argv[3])
if 1:
    R=200; h=np.zeros(3)
    for r in range(R):
        g,p,b=one(S,G,tau); k=np.ones(S)
        t=T(g[0],{i:g[i] for i in range(1,len(g))},k,b,plant_ids=p,n_boot=400,seed=r); q=Q(g[0],k,p,b,n_resamples=200,seed=r)
        h+=[t.passes_specificity,q.signed_region_2way.direction==1,q.delta_ll_per_event>0 and q.plant_sign_flip.p_value<=.05]
    print("events",S,"plants",G,"plant slope sd (OR per SD ~",round(np.exp(tau),3),") P(specific), P(CGM+), P(plant flip+):",(h/R).round(3),flush=True)
