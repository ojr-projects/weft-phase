"""Pass 44: builder's own test_exp_t_tss scenario, by channel set. 'q only' is what profiles_from_stft_km supplies."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
x=np.arange(-500.,501.,5.); lab,dp,dm,nrl,gcb=[('yeast',55.,-180.,165.,-.5),('human',115.,-145.,195.,.5)][int(sys.argv[1])]
ep,em=af.tss_dual_barrier_bases(x,dp,dm,nrl,.78,.55,9.,42.)
for up in (.75,0.):
    s=ep+up*em; T={}
    for r in range(10):
        g=np.random.default_rng(500+r); pb=s+sn(g,32,x.size,.18); qb=.85*s+sn(g,32,x.size,.18); gb=gcb*s+sn(g,32,x.size,.12)
        for nm,kw in (('p+q+gc',dict(p_coh_blocks=pb,q_incoh_blocks=qb,delta_gc_blocks=gb)),('q+gc',dict(q_incoh_blocks=qb,delta_gc_blocks=gb)),('q only',dict(q_incoh_blocks=qb)),('q blocks, gc mean only',dict(q_incoh_blocks=qb,delta_gc=gb.mean(0)))):
            R=af.fit_tss_dual_barrier(af.PositioningProfiles(x,**kw),n_perm=120,n_boot=12,seed=r); T.setdefault(nm,[]).append((R.status=='RESOLVED',R.p_perm,R.nfr_width_bp,R.d_minus1_ci95_bp[1]-R.d_minus1_ci95_bp[0]))
    for nm,v in T.items(): v=np.array(v,float); print(f"{lab} true -1 amplitude {up}: {nm}: RESOLVED {int(v[:,0].sum())}/10 median p={np.median(v[:,1]):.3f} range [{v[:,1].min():.3f},{v[:,1].max():.3f}] NFR median {np.median(v[:,2]):.0f} (true {dp-dm-147:.0f}) median d-1 CI width {np.median(v[:,3]):.0f}",flush=True)
