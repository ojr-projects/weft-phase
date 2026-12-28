import numpy as np
C='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(C+'dev_events_common_contract.npz'); A=z['events'].astype(np.int64)
ci,cen,tid,pi,bio,npa,npc,nta,fl,eb,lr,rr=A.T
key=ci*10**9+cen; tk=ci*10**7+tid; b=(fl&32)==0; s=(fl&1)>0; e=(eb&16)>0
u,inv,n=np.unique(tk,return_inverse=True,return_counts=True)
nb=np.bincount(inv,b.astype(float)); ns=np.bincount(inv,s.astype(float))
for lo,hi in ((1,1),(2,2),(3,5),(6,10),(11,25),(26,50),(51,10**6)):
    m=(n>=lo)&(n<=hi); print('all-concordant tile burden',lo,hi,'tiles',m.sum(),'events',n[m].sum(),'kept B %.3f'%(nb[m].sum()/n[m].sum()),'kept singleton %.3f'%(ns[m].sum()/n[m].sum()))
for nm,mm in (('B',b&e),('C',e),('single',s&e)):
    _,c=np.unique(key[mm],return_counts=True); print(nm,'events',c.sum(),'coords',len(c),'sum n^2/sum n %.3f'%((c**2).sum()/c.sum()),'events at shared coords %.3f'%(c[c>1].sum()/c.sum()))
# Kish per block, bound B, block offset robustness at 25 kb and 100 kb
kish=lambda w:w.sum()**2/(w**2).sum()
for nm,mm in (('B',b&e),('single',s&e)):
  for B in (25000,100000):
    v=[kish(np.unique(ci[mm]*10**9+(cen[mm]+o)//B,return_counts=True)[1].astype(float)) for o in range(0,B,B//5)]
    print(nm,B,'offset range %.0f-%.0f'%(min(v),max(v)))
