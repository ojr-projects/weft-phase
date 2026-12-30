"""Pass 44: real DEV DNA checks. Reuses the builder's guarded loaders; opens no held-out chromosome."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import calibrate_physical_dyads as c, array_fit as af, masking_gls as mg
import math
which,arg=sys.argv[1],(sys.argv[2] if len(sys.argv)>2 else '')
def fa(sp):
    if sp=='spombe': return c._load_fasta_guarded(c.EXT_DIR/"tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz",frozenset(c.SPOMBE_CHROMS),frozenset({"chrIII"}),rename=c.SPOMBE_RENAME)
    if sp.startswith('sc'): return c._load_fasta_guarded(c.EXT_DIR/"tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz",frozenset(c.YEAST_DEV_CHROMS),c.YEAST_FORBIDDEN)
    keep=frozenset({'chr1','chr9','chr22'}) if sp=='human3' else frozenset(c.HUMAN_DEV_CHROMS)
    return c._load_fasta_guarded(c.SHARED_DIR/"hg38.fa.gz",keep,c.HUMAN_FORBIDDEN)
def dy(sp,f,mx=15000):
    if sp=='spombe': return c._load_spombe_dyads(f)
    if sp=='sc': return c._load_yeast_gse36063_dev(f)
    if sp=='sc_h3': return c._load_yeast_h3q85c_dev(f)
    return c._load_human_dev_tsv(c.STAGED_DIR/"human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz",f,max_n=mx,seed=296340)
P=dict(spombe=(32.,250000),sc=(40.,150000),sc_h3=(36.,150000),human=(42.,5000000))
if which=='acf':       # physical spacing of the same dyads, no sequence used
    f=fa(arg); d=dy(arg,f,10**9); h=np.zeros(700)
    for ch in f:
        p=np.sort(np.array([q for a,q in d if a==ch]))
        for j in range(1,8):
            g=p[j:]-p[:-j]; g=g[g<700]; h+=np.bincount(g,minlength=700)
    s=np.convolve(h,np.ones(15)/15,'same'); pk=130+int(np.argmax(s[130:230])); p2=int(2*pk-40+np.argmax(s[2*pk-40:2*pk+41]))
    print(f"{arg}: n dyads {len(d)}; dyad-dyad spacing 1st peak {pk} bp, 2nd peak {p2} bp (per-nucleosome {p2/2:.1f})")
elif which=='rc':      # orientation control: reverse-complement windows; unoriented dyads should give d -> -d only if coordinates are off centre
    f=fa(arg); e,b=c._extract_windows(f,dy(arg,f),block_bp=P[arg][1])
    for nm,w in (('forward',e),('revcomp',mg.reverse_complement_encoded(e)),):
        _,a,_,_=c._build_profiles(w,b); r=af.evaluate_q2_q3_array(a,sigma0_bp=P[arg][0],n_perm=100,n_boot=30,seed=5)
        print(f"{arg} {nm}: d={r.d_hat_bp:+.1f} [{r.d_ci95_bp[0]:+.1f},{r.d_ci95_bp[1]:+.1f}] NRL={r.nrl_hat_bp:.1f} [{r.nrl_ci95_bp[0]:.1f},{r.nrl_ci95_bp[1]:.1f}]",flush=True)
elif which=='api':     # public constructor vs the script's private profile builder, same windows
    f=fa(arg); e,b=c._extract_windows(f,dy(arg,f),block_bp=P[arg][1]); s0=P[arg][0]
    def show(nm,a):
        r=af.evaluate_q2_q3_array(a,sigma0_bp=s0,n_perm=100,n_boot=30,seed=5)
        print(f"{arg} {nm}: Q2={r.status_q2} d={r.d_hat_bp:+.1f} [{r.d_ci95_bp[0]:+.1f},{r.d_ci95_bp[1]:+.1f}] Q3={r.status_q3} NRL={r.nrl_hat_bp:.1f} [{r.nrl_ci95_bp[0]:.1f},{r.nrl_ci95_bp[1]:.1f}] R2={r.r2_joint:.2f} p={r.p_array_perm:.3f}",flush=True)
    show('calibration script',c._build_profiles(e,b)[1])
    pub,_=af.profiles_from_stft_km(e,block_ids=b,half_win=c.HALF_WIN,offsets=c.OFFSETS); show('public, block_ids',pub)
    print('   blocks present:',{k:getattr(pub,k+'_blocks') is not None for k in('p_coh','q_incoh','z_coh','delta_gc','delta_poly_at')})
    show('public, no block_ids',af.profiles_from_stft_km(e,half_win=c.HALF_WIN,offsets=c.OFFSETS)[0])
    n,nb=c._extract_windows(f,c._make_matched_null(f,dy(arg,f),seed=1),block_bp=P[arg][1])
    show('NULL public, no block_ids',af.profiles_from_stft_km(n,half_win=c.HALF_WIN,offsets=c.OFFSETS)[0])
    g=e.copy(); g[0,400:560]=4   # one event with a 160-bp assembly gap
    pg,_=af.profiles_from_stft_km(g,block_ids=b,half_win=c.HALF_WIN,offsets=c.OFFSETS)
    print('   one gapped event: NaN grid cells in q blocks',int(np.isnan(pg.q_incoh_blocks).sum()),'min q block',np.nanmin(pg.q_incoh_blocks),'z NaN',int(np.isnan(pg.z_coh_blocks).sum()))
    try: show('public, one gapped event',pg)
    except Exception as x: print('   gapped event ->',type(x).__name__,x)
elif which=='null':    # repeated real-genome nulls
    f=fa(arg); d=dy(arg,f); s0,bb=P[arg]; k=int(sys.argv[3]); cnt=np.zeros(5,int); R=9; nrl=dict(spombe=152.8,sc=177.3,human=192.7)[arg]; ps=[]
    for i in range(R):
        e,b=c._extract_windows(f,c._make_matched_null(f,d,seed=1000*k+i),block_bp=bb); pf,pa,z,_=c._build_profiles(e,b)
        q=af.evaluate_q1_adaptive(pf,nrl_bp=nrl,n_perm=300,n_boot=10,seed=i); r=af.evaluate_q2_q3_array(pa,sigma0_bp=s0,n_perm=100,n_boot=6,seed=i)
        t,v,df=c._z0_stats(z); T=c.disk_tost_equivalence(t,v,.015,df=df); F=c.fieller_phase_ci(t,v,df=df); ps.append(q.p_omnibus_fwer)
        cnt+=[q.status!='NULL_FLAT',r.status_q2=='RESOLVED',r.status_q3=='RESOLVED',T.equivalent_below_delta,F.phase_identifiable]
    print(f"{arg} null k={k} R={R}: Q1!=NULL {cnt[0]}, Q2 RES {cnt[1]}, Q3 RES {cnt[2]}, TOST equiv {cnt[3]}, Fieller ident {cnt[4]}; Q1 p {np.round(sorted(ps),2)}")
elif which=='mr20':
    f=fa(arg); o=[c._run_mr20_oracle({arg:f},seed=s)[arg] for s in range(1,13)]
    print(arg,'legacy z',np.round([v['legacy_z'] for v in o],1),'\n KM z',np.round([v['km8_z'] for v in o],1),'joint criterion met',sum(v['legacy_failed_and_km8_calibrated'] for v in o),'/12')
