"""Pass 44: does the TSS/array sign-flip p-value gain power as the planted signal strengthens?"""
import sys, numpy as np
sys.path.insert(0,'.'); sys.path.insert(0,'docs/audit/pass44_pos_lab')
from investigations.tree_of_life.pos_lab import array_fit as af
which=sys.argv[1]; x=np.arange(-500,501,5.)
k=np.exp(-.5*(np.arange(-60,61,5.)/17)**2); k/=np.sqrt((k**2).sum())
def sm(rng,B=40): return np.apply_along_axis(lambda v:np.convolve(v,k,'valid'),1,rng.normal(size=(B,x.size+k.size-1)))
ep,em=af.tss_dual_barrier_bases(x,55,-190,165,.8,.6,8.); e=af.kornberg_stryer_comb(x,0,165,.8,8.)
vm=af.build_valid_mask(x,holes=[(-35.,10.)])
for sd in (10,5,3,2,1,.5,.2,.05):
    out=[]
    for r in range(12):
        rng=np.random.default_rng(100+r); n=sm(rng)*sd
        if which=='tss':
            q=af.PositioningProfiles(x,q_incoh_blocks=ep+em+n); R=af.fit_tss_dual_barrier(q,n_perm=199,n_boot=6,seed=r); out.append((R.p_perm,R.status=='RESOLVED'))
        else:
            R=af.evaluate_q2_q3_array(af.PositioningProfiles(x,q_incoh_blocks=e+n),n_perm=199,n_boot=6,seed=r); out.append((R.p_array_perm,R.status_q2=='RESOLVED'))
    p=[o[0] for o in out]; print(f"{which} per-block noise sd={sd}: median p={np.median(p):.3f} range[{min(p):.3f},{max(p):.3f}] p<=.05 {sum(v<=.05 for v in p)}/12 RESOLVED {sum(o[1] for o in out)}/12",flush=True)
