# sibling path: paired_oof_two_way_inference under unequal plant sizes, true mean gain 0
import numpy as np
from investigations.tree_of_life.choice_lab.clustered_cv import paired_oof_two_way_inference as Q
rng=np.random.default_rng(21)
for u in (0.,1.,2.,3.):
    G,S,B,R=24,1000,200,1000; w=(np.arange(G)+1.)**-u; w/=w.sum(); h=np.zeros(3); K=0
    for r in range(R):
        p=rng.choice(G,S,p=w); p[:G]=np.arange(G); x=rng.normal(0,.5,G)[p]+rng.normal(0,1,S); K+=S*S/(np.bincount(p)**2).sum()
        q=Q(x,np.ones(S),p,np.arange(S)%B,n_resamples=200,seed=r); g=q.delta_ll_per_event>0; pf=g and q.plant_sign_flip.p_value<=.05
        c=q.signed_region_2way.direction==1; h+=[c,pf,c and pf]
    print("imbalance",u,"Kish plants",round(K/R,1),"false + direction: CGM, plant flip, both (nominal .025):",h/R,flush=True)
