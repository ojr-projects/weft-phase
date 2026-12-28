import numpy as np
from collections import Counter
C='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(C+'dev_events_common_contract.npz',allow_pickle=True)
A=z[[k for k in z.files if z[k].ndim==2][0]].astype(np.int64)
ci,cen,tid,pi,bio,npa,npc,nta,fl,eb,lr,rr=A.T
print(set(ci.tolist()))
m={'single':(fl&1)>0,'boundB':(fl&32)==0,'boundBstrict':(fl&64)==0,'boundC':np.ones(len(A),bool)}
m['parentalcand(C-B)']=~m['boundB']
kish=lambda w:w.sum()**2/(w**2).sum()
def bl(mask,B):
    _,n=np.unique(ci[mask]*10**9+cen[mask]//B,return_counts=True); return len(n),kish(n.astype(float))
for n,mm in m.items():
    e=mm&((eb&16)>0)
    key=ci[e]*10**9+cen[e]; u=len(np.unique(key))
    pc=np.bincount(pi[e]).astype(float)
    print(n,'raw',mm.sum(),'ts',(mm&((fl&128)>0)).sum(),'E4',e.sum(),'uniqcoordE4',u,'plantKish',round(kish(pc),2))
    for B in (500,5000,10000,25000,50000,100000): 
        o,k=bl(e,B); 
        # unique-coord
        uu=np.unique(key); _,n2=np.unique((uu//10**9)*10**9+(uu%10**9)//B,return_counts=True)
        print('   B',B,'occ',o,'kish %.1f'%k,'uniq-coord kish %.1f'%kish(n2.astype(float)))
# recurrences in bound B
b=m['boundB']; 
print('boundB n_plants_any hist',sorted(Counter(npa[b].tolist()).items()))
print('boundB n_plants_conc hist',sorted(Counter(npc[b].tolist()).items()))
print('events in B with npa>=2',(b&(npa>=2)).sum(), 'npa>=6',(b&(npa>=6)).sum())
