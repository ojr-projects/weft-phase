"""Pass 45: real permitted DNA through the public builder. usage: real45.py null <sp> <k> | gaps <frac> | rc <sp> | mr20 <sp> <first seed>"""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import calibrate_physical_dyads as c, array_fit as af, masking_gls as mg, incoh_power as ip
A=sys.argv[1:]; src=open('docs/audit/pass44_pos_lab/real_dna.py').read(); exec('def fa'+src.split('def fa')[1].split("if which=='acf'")[0])
B=lambda e,b:af.profiles_from_stft_km(e,block_ids=b,half_win=c.HALF_WIN,offsets=c.OFFSETS)
if A[0]=='null':
    sp,k=A[1],int(A[2]); f=fa(sp); d=dy(sp,f); s0,bb=P[sp]; n=np.zeros(6,int); R=8; nrl=dict(spombe=152.8,sc=177.4,human=192.3)[sp]
    for i in range(R):
        e,b=c._extract_windows(f,c._make_matched_null(f,d,seed=5000*(k+1)+i),block_bp=bb); p,_=B(e,b); q=af.evaluate_q1_adaptive(p,nrl_bp=nrl,n_perm=300,n_boot=10,seed=i); r=af.evaluate_q2_q3_array(p,sigma0_bp=s0,n_perm=100,n_boot=6,seed=i); t=af.fit_tss_dual_barrier(p,n_perm=100,n_boot=8,seed=i)
        u,v,df=c._z0_stats(p.z_coh_blocks); n+=[q.status!='NULL_FLAT',r.status_q2=='RESOLVED',r.status_q3=='RESOLVED',t.status!='UNRESOLVED',c.disk_tost_equivalence(u,v,.015,df=df).equivalent_below_delta,c.fieller_phase_ci(u,v,df=df).phase_identifiable]
    print(f"{sp} real null k={k} R={R}: Q1!=NULL {n[0]} Q2 {n[1]} Q3 {n[2]} TSS any {n[3]} TOST {n[4]} Fieller {n[5]}")
elif A[0]=='gaps':
    fr=float(A[1]); f=fa('spombe'); e,b=c._extract_windows(f,dy('spombe',f),block_bp=250000); w=e.copy(); g=np.random.default_rng(0)
    for i in g.choice(len(w),int(fr*len(w)),replace=False): s=int(g.integers(0,800)); w[i,s:s+160]=4
    p,m=B(w,b); r=af.evaluate_q2_q3_array(p,sigma0_bp=32.,n_perm=99,n_boot=30,seed=1); q=af.evaluate_q1_adaptive(p,nrl_bp=152.8,n_perm=200,n_boot=20); st=m['stft_ev']
    z=st.z_per_event[:,:,0]; print(f"{fr:.0%} gapped: zero cells z/q {int((p.z_coh_blocks==0).sum())}/{int((p.q_incoh_blocks==0).sum())} of {p.q_incoh_blocks.size}; NaN q cells {int(np.isnan(p.q_incoh_blocks).sum())}; min q {np.nanmin(p.q_incoh_blocks):.2f}; per-event exact zeros {int((z==0).sum())}; min events/offset {st.valid_event_counts.min()}; Q1 {q.status} Q2 {r.status_q2} d={r.d_hat_bp:+.1f} Q3 {r.status_q3} {r.nrl_hat_bp:.1f} [{r.nrl_ci95_bp[0]:.1f},{r.nrl_ci95_bp[1]:.1f}]")
elif A[0]=='rc':
    sp=A[1]; f=fa(sp); e,b=c._extract_windows(f,dy(sp,f),block_bp=P[sp][1])
    for nm,w in (('fwd',e),('rc',mg.reverse_complement_encoded(e))):
        r=af.evaluate_q2_q3_array(B(w,b)[0],sigma0_bp=P[sp][0],n_perm=99,n_boot=30,seed=5); print(sp,nm,f"d={r.d_hat_bp:+.1f} [{r.d_ci95_bp[0]:+.1f},{r.d_ci95_bp[1]:+.1f}] {r.status_q2} period {r.nrl_hat_bp:.1f} [{r.nrl_ci95_bp[0]:.1f},{r.nrl_ci95_bp[1]:.1f}] {r.status_q3} R2 {r.r2_joint:.2f}")
elif A[0]=='mr20':
    s=int(A[2]); c.MR20_SEEDS=tuple(range(s,s+12)); f=fa(A[1]); o=c._run_mr20_oracle([(A[1],'x',f)])[A[1]]; print(A[1],'other 12 seeds: legacy>3',o['legacy_abs_z_gt3_count'],'mean|z| %.2f'%o['legacy_mean_abs_z'],'KM>3',o['km8_abs_z_gt3_count'],'KM>2',o['km8_abs_z_gt2_count'],'mean|z| %.2f mean z %+.2f ratio %.1f'%(o['km8_mean_abs_z'],o['km8_mean_z'],o['mean_abs_z_reduction_factor']))
