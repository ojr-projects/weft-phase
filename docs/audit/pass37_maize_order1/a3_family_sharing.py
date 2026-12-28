# DEV-only cache. Exact-coordinate sharing between plants and read depth only.
# No inter-event distances, no sequence, no phase quantity.
import numpy as np
C='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(C+'dev_events_common_contract.npz'); A=z['events'].astype(np.int64); pn=z['plant_names']
ci,cen,tid,pi,bio,npa,npc,nta,fl,eb,lr,rr=A.T
key=ci*10**9+cen; b=(fl&32)==0; par=~b
fam=np.array([str(p).startswith('ND67') for p in pn])
iu=np.triu_indices(17,1)
s58=(~fam[iu[0]])&(~fam[iu[1]]); cross=fam[iu[0]]^fam[iu[1]]; s67=fam[iu[0]]&fam[iu[1]]
for nm,mm in (('bound_B',b),('excluded parental',par)):
    n=np.bincount(pi[mm],minlength=17).astype(float); M=np.zeros((17,17))
    o=np.argsort(key[mm],kind='stable'); k=key[mm][o]; p=pi[mm][o]
    s=np.flatnonzero(np.r_[True,k[1:]!=k[:-1]]); e=np.r_[s[1:],len(k)]
    for a,c in zip(s,e):
        if c-a>1: M[np.ix_(p[a:c],p[a:c])]+=1
    E=np.outer(n,n)[iu]; m=M[iu]
    print(nm,'shared pairs',int(m.sum()),*['%s %.2f'%(t,m[q].sum()/E[q].sum()*1e6) for t,q in (('58x58',s58),('58x67',cross),('67x67',s67))])
rd=lr+rr
for nm,mm in (('singleton',(fl&1)>0),('B, 2-5 plants',b&(npa>=2)&(npa<=5)),('B, >=6 plants',b&(npa>=6)),('excluded parental',par)):
    print(nm,int(mm.sum()),'reads p10/50/90',np.percentile(rd[mm],[10,50,90]),'min border = 1 read: %.3f'%(np.minimum(lr,rr)[mm]==1).mean())
