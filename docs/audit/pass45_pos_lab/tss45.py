"""Pass 45: TSS dual-barrier statuses on planted shapes (32 blocks). usage: tss45.py <case> <sd> <kernel pts> [first seed]"""
import sys, numpy as np
from collections import Counter
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
case,sd,kern=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); s0=int(sys.argv[4]) if len(sys.argv)>4 else 0
x=np.arange(-500.,501.,5.); ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2)
S={'plus_only':ep,'minus_only':em,'half':ep+.5*em,'equal':ep+em,'minus125':ep+1.25*em,'null':0*x,
 'nfr_dip':-g(-60,60),              # depleted promoter on a flat background: no positioned nucleosome at all
 'gc_hump':g(0,200),                # broad promoter-wide hump (CpG-island-like)
 'step':1/(1+np.exp(-x/60)),        # upstream/downstream composition step
 'plus1_single':g(55,42),           # one +1 nucleosome and no array: NRL undefined
}
s=S[case]; T=Counter(); P=[]; R=10
for r in range(s0,s0+R):
    q=s+sn(np.random.default_rng(1000+r),32,x.size,sd,kernel_len=kern)
    f=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=q),n_perm=199,n_boot=20,seed=r)
    T.update([f.status,'m1:'+f.status_minus1,'nfr:'+f.status_nfr_width,'nrl:'+f.status_nrl]); P.append((f.p_plus1,f.p_minus1,f.d_plus1_bp,f.d_minus1_bp,f.nrl_bp,f.r2_joint))
P=np.median(P,0); print(f"{case} sd={sd} k={kern}: {dict(sorted(T.items()))} median p+ {P[0]:.3f} p- {P[1]:.3f} d+ {P[2]:.0f} d- {P[3]:.0f} NRL {P[4]:.0f} R2 {P[5]:.2f}",flush=True)
