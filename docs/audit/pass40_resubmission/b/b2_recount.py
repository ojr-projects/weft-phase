import numpy as np, bisect
O='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/'
z=np.load(O+'dev_events_common_contract.npz'); A=z['events'].astype(np.int64)
ci,cen,tid,pi,bio,npa,npc,nta,fl,eb,lr,rr=A.T; key=ci*10**9+cen; e=(eb&16)>0
kish=lambda w:w.sum()**2/(w**2).sum()
S={'B_ts':((fl&32)==0)&((fl&128)>0),'B_all':(fl&32)==0,'Bstrict':(fl&64)==0,'single':(fl&1)>0,'C':fl>=0}
for n,m in S.items():
    m=m&e; c=np.unique(key[m],return_counts=True)[1]
    ks=[kish(np.unique(ci[m]*10**9+cen[m]//B,return_counts=True)[1].astype(float)) for B in (25000,50000,100000)]
    off=[kish(np.unique(ci[m]*10**9+(cen[m]+o)//25000,return_counts=True)[1].astype(float)) for o in range(0,25000,5000)]
    print(n,m.sum(),'Kish25/50/100 '+'/'.join('%.1f'%x for x in ks),'25kb offs %.0f-%.0f'%(min(off),max(off)),'shared %.4f'%(c[c>1].sum()/c.sum()),'n2/n %.5f'%((c**2).sum()/c.sum()),'plantKish %.2f'%kish(np.bincount(pi[m]).astype(float)))
for n in ('dev_eligibility_chr1','dev_eligibility_chr4','dev_eligibility_chr7','dev_eligibility_chr10'):
    q=np.load(O+n+'.npz'); print(n,int(np.unpackbits(q['elig_e4_packed']).sum()),int(q['tile_m_e4'].sum(dtype=np.int64)),int(q['tile_m_e4_dev_only'].sum(dtype=np.int64)),q['uniqueness_scope'])
