"""Pass 45: does the opposite-barrier projection in the -1/+1 p-values matter? +1-only signal, projection on vs off."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
dp,nrl,sd=map(float,sys.argv[1:4]); x=np.arange(-500.,501.,5.); ep,_=af.tss_dual_barrier_bases(x,dp,-180.,nrl,.78,.55,9.,42.); o=af._perm_proj_stats; out={}
for nm in ('on','off'):
    af._perm_proj_stats=o if nm=='on' else (lambda *a,nuis_basis=None,**k:o(*a,**k)); v=[]
    for r in range(10):
        f=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=ep+sn(np.random.default_rng(r),32,x.size,sd,kernel_len=15)),n_perm=199,n_boot=15,seed=r); v.append((f.p_minus1<=.05,f.status_minus1=='RESOLVED'))
    out[nm]=np.sum(v,0)
print(f"+1 only d={dp} NRL={nrl} sd={sd}: false p-<=.05 / status_minus1 RESOLVED of 10: projection on {out['on']}, off {out['off']}")
