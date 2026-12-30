"""Pass 47 (same valid points as the builder, promoter gap left out): the builder's per-side rival against plain least squares on the same fits (array pair plus 150-bp hump, and array pair alone)."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af, profiles as pf
from tests.test_pos_lab_array_fit import _smooth_noise as sn
x=np.arange(-500.,501.,5.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2); ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.)
for nm,S in (('both+hump150',ep+em+g(0,150)),('both',ep+em)):
    for r in range(10):
        G=np.random.default_rng(9000+r); P=af.PositioningProfiles(x,q_incoh_blocks=S+sn(G,32,x.size,.3,kernel_len=15),delta_gc_blocks=.5*S+sn(G,32,x.size,.21,kernel_len=15))
        f=af.fit_tss_dual_barrier(P,n_perm=19,n_boot=4,seed=r); C,_=af._collect_fit_channels(P,af.build_valid_mask(x,holes=[(-35.,10.)],valid_mask=P.valid_mask)); W=sum(h['weight'] for h in C)
        e=af.tss_dual_barrier_bases(x,f.d_plus1_bp,f.d_minus1_bp,f.nrl_bp,f.gamma_plus,f.gamma_minus,f.sigma_step_bp,f.sigma0_bp); out=[]
        for keep in (e[1],e[0]):
            best=(-9,)
            for s in pf.SMOOTH_RIVAL_SIGMAS_BP:
                for m in np.linspace(-375,375,41):
                    A0=np.c_[np.ones(x.size),keep,g(m,s)]; t=0.; b=[]
                    for h in C: k=h['mask']; A,y=A0[k],h['y'][k]; c=np.linalg.lstsq(A,y,rcond=None)[0]; t+=h['weight']/W*(1-((y-A@c)**2).sum()/((y-y.mean())**2).sum()); b.append(c[1])
                    if t>best[0]: best=(t,s,m,*np.round(b,2))
            out.append(best)
        print(nm,r,f"joint {f.r2_joint:.4f} rival+ {f.r2_smooth_rival_plus1:.4f} lstsq {out[0][0]:.4f} dome s={out[0][1]} c={out[0][2]:.0f} kept-array betas {out[0][3:]} | rival- {f.r2_smooth_rival_minus1:.4f} lstsq {out[1][0]:.4f}",f.status_plus1)
