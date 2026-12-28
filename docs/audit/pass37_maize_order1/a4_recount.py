# Independent recount. Keeps only lines whose first field starts with a DEV chromosome, before any split.
import gzip, itertools
from collections import Counter, defaultdict
D='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GSE279993_MuSeq2_data_for_maize_tissues'
DEV=tuple(q+c+b':' for c in (b'chr1',b'chr4',b'chr7',b'chr10') for q in (b'"',b''))
f=[gzip.open(D+s+'.csv.gz','rb') for s in ('','_Left_Border','_Right_Border')]
hd=[x.readline().rstrip(b'\r\n').decode().replace('"','').split(',') for x in f]
assert hd[0]==hd[1]==hd[2]; cols=hd[0][-56:]
def info(c):
    if 'Dilution' in c: return None
    if c.startswith('MI'): return 'MI'
    b=c.rstrip('T'); return b[1:]+'', b   # plant number, biological sample
I=[info(c) for c in cols]
S=Counter(); hist=Counter(); exc=Counter(); red=Counter()
for lc,ll,lr in zip(*f):
    if not lc.startswith(DEV): S['nonDEV']+=1; continue
    S['dev']+=1
    a=lc.rstrip(b'\r\n').decode().replace('"','').split(',')
    k,v=a[:-56],a[-56:]
    p,q=k[0].split(':')[1],k[1]
    if not(p.isdigit() and q.isdigit()): S['sci']+=1; continue
    if int(p)-int(q)!=8: S['noncanon']+=1; continue
    L=ll.rstrip(b'\r\n').decode().replace('"','').split(',')[-56:]; R=lr.rstrip(b'\r\n').decode().replace('"','').split(',')[-56:]
    cb=defaultdict(int); lb=defaultdict(int); rb=defaultdict(int); mi=False
    for i,x in enumerate(v):
        t=I[i]
        if t is None: continue
        if t=='MI': mi|= x not in('','0'); continue
        if x not in('','0'): cb[t]+=int(x)
        if L[i] not in('','0'): lb[t]+=int(L[i])
        if R[i] not in('','0'): rb[t]+=int(R[i])
    if not cb: S['zero']+=1; continue
    if mi: S['mi']+=1; continue
    S['active']+=1
    both={t for t in lb if t in rb}
    if lb and rb:
        S['anyboth']+=1
        if not both: S['crossfalse']+=1
    if not both: continue
    pl=defaultdict(int); nt=Counter(); 
    for (n,b),x in cb.items(): pl[n]=max(pl[n],x); nt[n]+=1
    conc={n for n,b in both}
    mt=max(nt.values())>=2; n50=sum(x>=50 for x in pl.values()); n20=sum(x>=20 for x in pl.values())
    par=len(pl)>=2 and (mt or n50>=2)
    S['C']+=len(conc)
    if len(cb)==1: S['single']+=1
    if par:
        exc['coords']+=1; exc['events']+=len(conc)
        mx=max(pl.values()); key='n50>=2' if n50>=2 else ('mt only, max<20' if mx<20 else 'mt only, max>=20')
        exc['ev '+key]+=len(conc); exc['co '+key]+=1
    else: S['B']+=len(conc)
    if not (len(pl)>=6 or mt or n20>=2): S['Bstrict']+=len(conc)
print(dict(S)); print(dict(exc))
