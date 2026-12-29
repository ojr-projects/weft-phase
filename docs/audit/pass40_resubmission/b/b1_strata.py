# Own recount. DEV rows only, filtered on the raw line before any split.
import gzip, numpy as np
from collections import Counter, defaultdict
D='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/'
N=D+'GSE279993_MuSeq2_data_for_maize_tissues'
DEV=tuple(q+c+b':' for c in (b'chr1',b'chr4',b'chr7',b'chr10') for q in (b'"',b''))
f=[gzip.open(N+s+'.csv.gz','rb') for s in ('','_Left_Border','_Right_Border')]
cols=[x.readline().rstrip(b'\r\n').decode().replace('"','').split(',') for x in f][0][-56:]
def info(c):
    if 'Dilution' in c: return None
    if c.startswith('MI'): return 'MI'
    b=c.rstrip('T'); return b[1:],b
I=[info(c) for c in cols]; E={}
O=D+'dev_opportunity_v2/'
for c in ('chr1','chr4','chr7','chr10'):
    z=np.load(O+f'dev_eligibility_{c}.npz'); E[c]=np.unpackbits(z['elig_e4_packed']).astype(bool)
S=Counter()
for lc,ll,lr in zip(*f):
    if not lc.startswith(DEV): continue
    a=lc.rstrip(b'\r\n').decode().replace('"','').split(','); k,v=a[:-56],a[-56:]
    ch,p=k[0].split(':'); q=k[1]
    if not(p.isdigit() and q.isdigit()) or int(p)-int(q)!=8: continue
    L=ll.rstrip(b'\r\n').decode().replace('"','').split(',')[-56:]; R=lr.rstrip(b'\r\n').decode().replace('"','').split(',')[-56:]
    cb=defaultdict(int); lb=Counter(); rb=Counter(); mi=False
    for i,x in enumerate(v):
        t=I[i]
        if t is None: continue
        if t=='MI': mi|=x not in('','0'); continue
        if x not in('','0'): cb[t]+=int(x)
        if L[i] not in('','0'): lb[t]+=int(L[i])
        if R[i] not in('','0'): rb[t]+=int(R[i])
    if not cb or mi: continue
    pl=defaultdict(list)
    for t in cb: pl[t[0]].append(t)
    mt=any(len(x)>1 for x in pl.values()); n50=sum(max(cb[t] for t in x)>=50 for x in pl.values())
    par=len(pl)>=2 and (mt or n50>=2); e=E[ch][int(q)-1+4]
    for n,ts in pl.items():
        l=any(lb[t]>0 for t in ts); r=any(rb[t]>0 for t in ts); c=any(lb[t]>0 and rb[t]>0 for t in ts)
        s='conc' if c else 'left' if l and not r else 'right' if r and not l else 'crosstissue' if l and r else 'none'
        S[s,'raw']+=1
        if e: S[s,'E4']+=1
        if e and not par: S[s,'E4 B']+=1
        if e and not par and len(ts)==1: S[s,'E4 B ts']+=1
        if e and len(pl)==1 and len(ts)==1: S[s,'E4 1p1t']+=1
for k in sorted(S): print(k,S[k])
z=np.load(O+'dev_border_strata.npz')
print({k:(z[k].shape,str(z[k].dtype)) for k in z.files})
st=z['border_stratum']; fl=z['flags_bitmask']; rd=z['left_reads']+z['right_reads']; ci=z['chrom_idx'].astype(np.int64); cen=z['center_0based'].astype(np.int64)
print('chroms',z['chrom_names'],set(ci.tolist())); key=ci*10**9+cen
kish=lambda w:w.sum()**2/(w**2).sum()
B=((fl&32)==0)&((fl&128)>0); conc=np.unique(key[(st==2)&B])
for s,n in ((0,'left'),(1,'right'),(2,'conc')):
    m=(st==s)&B; w=np.unique(ci[m]*10**9+cen[m]//100000,return_counts=True)[1].astype(float)
    print(n,m.sum(),'coords',len(np.unique(key[m])),'100kb Kish %.0f'%kish(w),'reads p50/90',np.percentile(rd[m],[50,90]),'1 read %.3f'%(rd[m]==1).mean(),'at coord also concordant in another plant %.3f'%np.isin(key[m],conc).mean(),'n_plants_any>=2 %.3f'%(z['n_plants_any'][m]>=2).mean(), 'tissue',np.bincount(z['bio_tissue_idx'][z['bio_idx_or_neg1'][m]],minlength=4)/m.sum())
print(z['tissue_names'])
