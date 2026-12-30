"""Pass 45: array fit. usage: array45.py noblk <seed> | null <seed> | nrl <NRL> | shape <hump|step|dip|single>"""
import sys, numpy as np
from collections import Counter
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
m,a=sys.argv[1:3]; x=np.arange(-500.,501.,5.); C=Counter(); bad=0
PP=af.PositioningProfiles
if m=='noblk':
    for i in range(25):
        g=np.random.default_rng(100*int(a)+i); q,gc=sn(g,40,x.size,1.,kernel_len=15).mean(0),sn(g,40,x.size,1.,kernel_len=15).mean(0); z=(q+1j*gc)
        P=PP(x,q_incoh=q,delta_gc=gc,z_coh=z); A=af.evaluate_q2_q3_array(P,seed=i); T=af.fit_tss_dual_barrier(P,seed=i); Q=af.evaluate_q1_adaptive(P); W=af.evaluate_q4_shl_deconvolution(P); E=af.evaluate_q4_shl_deconvolution(P,allow_unvalidated_experimental=True)
        C.update(['Q1:'+Q.status,'Q2:'+A.status_q2,'Q3:'+A.status_q3,'TSS:'+T.status,'Q4:'+W.status,'Q4exp:'+E.status])
        bad+=sum(np.isfinite(v) for v in (Q.p_omnibus_fwer,A.p_array_perm,T.p_perm,T.p_plus1,T.p_minus1,W.p_coh_present,E.p_coh_present,*A.d_ci95_bp,*T.d_plus1_ci95_bp))
    print('no blocks',a,dict(C),'finite p/CI values:',bad)
elif m=='null':
    for i in range(25):
        g=np.random.default_rng(900+100*int(a)+i); P=PP(x,q_incoh_blocks=sn(g,40,x.size,1.,kernel_len=15),delta_gc_blocks=sn(g,40,x.size,1.,kernel_len=15))
        A=af.evaluate_q2_q3_array(P,n_perm=99,n_boot=6,seed=i); T=af.fit_tss_dual_barrier(P,n_perm=99,n_boot=6,seed=i); Q=af.evaluate_q1_adaptive(P,n_perm=199,n_boot=9,seed=i)
        C.update(['Q1:'+Q.status,'Q2:'+A.status_q2,'Q3:'+A.status_q3,'TSS:'+T.status]); C['p_array<=.05']+=A.p_array_perm<=.05; C['p+<=.05']+=T.p_plus1<=.05; C['p-<=.05']+=T.p_minus1<=.05
    print('null with blocks',a,dict(C))
elif m=='nrl':
    n=float(a); v=[]
    for r in range(10):
        q=af.kornberg_stryer_comb(x,0,n,.85,8.,40.)+sn(np.random.default_rng(r),32,x.size,.3,kernel_len=15); R=af.evaluate_q2_q3_array(PP(x,q_incoh_blocks=q),sigma0_bp=40.,n_perm=99,n_boot=40,seed=r); C[R.status_q3]+=1; v.append((R.nrl_hat_bp,*R.nrl_ci95_bp))
    v=np.array(v); print(f"true NRL {n}: {dict(C)} median {np.median(v[:,0]):.1f}, CI covers {int(((v[:,1]<=n)&(v[:,2]>=n)).sum())}/10, median CI [{np.median(v[:,1]):.1f},{np.median(v[:,2]):.1f}]")
else:
    G=lambda m_,s:np.exp(-.5*((x-m_)/s)**2); s={'hump':G(0,200),'step':1/(1+np.exp(-x/60)),'dip':-G(-60,60),'single':G(0,42)}[a]
    for r in range(10):
        R=af.evaluate_q2_q3_array(PP(x,q_incoh_blocks=s+sn(np.random.default_rng(r),32,x.size,.3,kernel_len=15)),n_perm=99,n_boot=20,seed=r); C.update(['Q2:'+R.status_q2,'Q3:'+R.status_q3])
    print('array shape',a,dict(C),f'last d={R.d_hat_bp:.0f} NRL={R.nrl_hat_bp:.0f}')
