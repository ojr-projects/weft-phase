import numpy as np
from investigations.tree_of_life.choice_lab.projector import *
rng=np.random.default_rng(9); g=build_competitor_grid(); print("grid",g.n_freqs,"rivals",int(g.offband_rival_mask.sum()))
mx={};sens={}
for trial in range(60):
    c="".join(rng.choice(list("ACGT"),600)); ctr=int(rng.integers(150,450)); half=bool(rng.integers(2)); st="+-"[rng.integers(2)]
    k=int(rng.integers(1,6)); off=np.sort(rng.choice(np.arange(-8,9)/2. if trial%2 else np.arange(-6,7),k,replace=False)).astype(float); pr=rng.dirichlet(np.ones(k))
    hw=float(rng.choice([7,8,10])); hw=hw+.5 if half else hw; 
    kind="half-shifts" if trial%2 else "integer shifts"
    # independent union: a base b is protected by offset d if |b - anchor_d| <= hw (anchor in contig coordinates)
    a0=ctr+(.5 if half else 0); s=1 if st=="+" else -1; b=np.arange(600)
    prot=np.zeros(600,bool)
    for d in off: prot|=np.abs(b-(a0+s*d))<=hw+1e-9
    kw=dict(channel=CHANNELS[rng.integers(len(CHANNELS))],is_half=half,strand=st,protected_base_span=(-hw,hw))
    r1=project_ambiguous_offsets(c,ctr,list(zip(off,pr)),g.freqs,**kw); m=np.array(list(c)); m[prot]=rng.choice(list("ACGTN"),prot.sum()); r2=project_ambiguous_offsets("".join(m),ctr,list(zip(off,pr)),g.freqs,**kw)
    if not r1.all_valid: print("invalid",trial,off,hw); continue
    mx[kind]=max(mx.get(kind,0),np.abs(r1.z-r2.z).max()); 
    m2=np.array(list(c)); e=np.flatnonzero(prot); 
    for q in (e[0]-1,e[-1]+1): m2[q]="A" if m2[q] in "CG" else "G"
    r3=project_ambiguous_offsets("".join(m2),ctr,list(zip(off,pr)),g.freqs,**kw); sens.setdefault(kind,[]).append(np.abs(r1.z-r3.z).max()>1e-6)
print("max change after scrambling the union:",mx,"| fraction of trials where the bases just outside the union matter:",{a:float(np.mean(v)) for a,v in sens.items()})
from collections import Counter
for H,L,W in((True,148,7.5),(False,147,7.)):
    e=np.asarray(project_window("".join(rng.choice(list("ACGT"),L)),g.freqs,is_half=H,protected_base_span=(-W,W)).even_1df()).ravel(); z=np.abs(e)<1e-14; print("is_half",H,"zero 1-df at",g.freqs[z],"live rivals",int((g.offband_rival_mask&~z).sum()))
