"""Pass 47: does the Steer-241 change alter Q2/Q3 on the real maps? Reruns the builder's calibration legs in memory (no writes),
comparing every array fit with the f45aa0f code and the rebuilt payload with the committed JSON. usage: parity47.py <spombe|sc|human|comp>"""
import sys, json, subprocess, types, dataclasses, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import calibrate_physical_dyads as c, array_fit as af
G=lambda f:subprocess.check_output(["git","show","f45aa0f:investigations/tree_of_life/pos_lab/"+f],text=True)
opf=types.ModuleType("old_pf"); sys.modules["old_pf"]=opf; exec(compile(G("profiles.py"),"old_pf","exec"),opf.__dict__)
old=types.ModuleType("old_af"); sys.modules["old_af"]=old
exec(compile(G("array_fit.py").replace("investigations.tree_of_life.pos_lab.profiles","old_pf"),"old_af","exec"),old.__dict__)
new=af.evaluate_q2_q3_array; n=[0,0]; log=[]
def both(*a,**k):
    N,O=new(*a,**k),old.evaluate_q2_q3_array(*a,**k); d,o=dataclasses.asdict(N),dataclasses.asdict(O); bad=[f for f in o if repr(o[f])!=repr(d[f])]
    n[0]+=1; n[1]+=bool(bad); log.append(f"  d={N.d_hat_bp:+.1f} P={N.nrl_hat_bp:.1f} Q2 {O.status_q2}->{N.status_q2} Q3 {O.status_q3}->{N.status_q3} dR2_smooth {N.delta_r2_vs_smooth_rival:+.3f} differs:{bad}"); return N
c.evaluate_q2_q3_array=both; c._verify_dev_lock(); J=json.load(open(c.OUT_JSON)); E,S=c.EXT_DIR,c.SHARED_DIR; w=sys.argv[1]
sc=lambda:c._load_fasta_guarded(E/"tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz",frozenset(c.YEAST_DEV_CHROMS),c.YEAST_FORBIDDEN)
hg=lambda:c._load_fasta_guarded(S/"hg38.fa.gz",frozenset(c.HUMAN_DEV_CHROMS),c.HUMAN_FORBIDDEN)
if w=='spombe':
    f=c._load_fasta_guarded(E/"tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz",frozenset(c.SPOMBE_CHROMS),frozenset({"chrIII"}),rename=c.SPOMBE_RENAME)
    P=c._run_clade("S. pombe H4S47C","exposed_calibration_data",f,c._load_spombe_dyads(f,max_n=10_000),sigma0=32.,block_bp=250_000,shifts=(25,50,75),linker_shift=75,seed=46975); R=J['clades']['spombe']
elif w=='sc':
    f=sc(); P=c._run_clade("S. cerevisiae GSE36063 H4S47C","dev_chroms",f,c._load_yeast_gse36063_dev(f),sigma0=40.,block_bp=150_000,shifts=(25,50,75,80),linker_shift=80,seed=36063); R=J['clades']['scerevisiae']
elif w=='human':
    f=hg(); P=c._run_clade("Human GSE296340 H4S47C","dev_chroms",f,c._load_human_dev_tsv(c.STAGED_DIR/"human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz",f,max_n=15_000,seed=296340),sigma0=42.,block_bp=5_000_000,shifts=(25,50,75,95),linker_shift=95,seed=296340); R=J['clades']['human_chem']
else: P=list(c._run_comparators(sc(),hg())); R=[J['human_mnase_comparator'],J['yeast_h3q85c_comparator']]
P=json.loads(json.dumps(P)); D=[]
def cmp(a,b,p=''):
    if isinstance(a,dict) and isinstance(b,dict):
        for k in a.keys()|b.keys(): cmp(a.get(k,'MISSING'),b.get(k,'MISSING'),p+'/'+k)
    elif isinstance(a,list) and isinstance(b,list) and len(a)==len(b): [cmp(u,v,p+f'[{i}]') for i,(u,v) in enumerate(zip(a,b))]
    elif repr(a)!=repr(b): D.append((p,a,b))
cmp(P,R); print(f"PARITY {w}: {n[0]} array fits, {n[1]} differ from f45aa0f; payload fields differing from committed JSON: {len(D)} {D[:6]}"); print('\n'.join(log))
