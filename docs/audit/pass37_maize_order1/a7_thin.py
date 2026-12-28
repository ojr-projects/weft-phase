import numpy as np, bisect
C='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(C+'dev_events_common_contract.npz'); A=z['events'].astype(np.int64)
ci,cen,tid,pi,bio,npa,npc,nta,fl,eb,lr,rr=A.T
e=(eb&16)>0; kish=lambda w:w.sum()**2/(w**2).sum()
sets={'single':((fl&1)>0)&e,'single clean':((fl&1)>0)&e&((fl&28)==0),'B':((fl&32)==0)&e,'B clean':((fl&32)==0)&e&((fl&28)==0)}
for nm,m in sets.items():
  for D in (5000,10000):
    out=[]
    for sd in range(5):
        rng=np.random.default_rng(sd); tot=0; bl=[]
        for c in range(4):
            p=np.unique(cen[m&(ci==c)]); kept=[]
            for x in rng.permutation(p):
                i=bisect.bisect_left(kept,x)
                if (i==0 or x-kept[i-1]>=D) and (i==len(kept) or kept[i]-x>=D): kept.insert(i,int(x))
            k=np.array(kept); tot+=len(k); bl.append(np.unique(k//100000,return_counts=True)[1])
        out.append((tot,kish(np.concatenate(bl).astype(float))))
    print(nm,D,'n %d-%d'%(min(o[0] for o in out),max(o[0] for o in out)),'kish100k %.0f-%.0f'%(min(o[1] for o in out),max(o[1] for o in out)))
