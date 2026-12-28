from common import *
seq,e4,tid=tiles();rng=np.random.default_rng(3);K=burdens(len(seq),np.random.default_rng(2))
T=rng.choice(len(seq),4000,False)
F=[W.compute_tile_features(seq[t],e4[t],pwm15,{})["eta0"] for t in T]
for sg in(0,.5,1,1.25,1.5,1.75,2,2.6):
    N=U=Q=0;big=0
    for t,e in zip(T,F):
        k=K[t]
        for _ in range(3):
            q=np.exp(e+sg*rng.standard_normal(len(e)));q/=q.sum();p=rng.choice(len(e),k,p=q);a=rng.choice(17,k,p=PWt);s=np.unique(p*17+a)//17
            _,c=np.unique(s,return_counts=True);N+=c.sum();U+=len(c);Q+=(c*c).sum();big+=(c>1).sum()
    print(sg,"events/site",round(N/U,4),"sum n2/n",round(Q/N,3),"recurrent coord frac",round(big/U,4))
