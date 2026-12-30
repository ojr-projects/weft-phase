"""Pass 44: how often Q3 says RESOLVED with the interval on a search bound (10 seeds per true NRL)."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
x=np.arange(-500.,501.,5.)
for nrl in map(float,sys.argv[1:]):
    v=[]
    for r in range(10):
        q=af.kornberg_stryer_comb(x,0,nrl,.85,8.,40.)+sn(np.random.default_rng(r),32,x.size,.3,kernel_len=15)
        R=af.evaluate_q2_q3_array(af.PositioningProfiles(x,q_incoh_blocks=q),sigma0_bp=40.,n_perm=99,n_boot=20,seed=r); v.append((R.status_q3=='RESOLVED',R.nrl_hat_bp,*R.nrl_ci95_bp))
    v=np.array(v,float); k=v[:,0]>0; print(f"true NRL {nrl}: Q3 RESOLVED {int(k.sum())}/10; median estimate {np.median(v[:,1]):.1f}; CI covers truth {int(((v[:,2]<=nrl)&(v[:,3]>=nrl)).sum())}/10",flush=True)
