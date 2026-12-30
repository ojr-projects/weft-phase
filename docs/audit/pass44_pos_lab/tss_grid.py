"""Pass 44: TSS p-value versus -1 amplitude and noise smoothness (32 blocks, q channel, builder's yeast geometry)."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
x=np.arange(-500.,501.,5.); ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.); kern,sd=int(sys.argv[1]),float(sys.argv[2])
for up in (.5,.75,1.,1.25,1.5):
    v=[]
    for r in range(10):
        q=ep+up*em+sn(np.random.default_rng(r),32,x.size,sd,kernel_len=kern)
        R=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=q),n_perm=199,n_boot=5,seed=r); v.append((R.status=='RESOLVED',R.p_perm,abs(R.d_plus1_bp-55),abs(R.d_minus1_bp+180),R.r2_joint))
    v=np.array(v); print(f"noise kernel {kern} pts, sd {sd}, -1/+1 amplitude {up}: RESOLVED {int(v[:,0].sum())}/10, median p={np.median(v[:,1]):.3f}, median |err| d+1 {np.median(v[:,2]):.1f} d-1 {np.median(v[:,3]):.1f} bp, R2 {np.median(v[:,4]):.2f}",flush=True)
