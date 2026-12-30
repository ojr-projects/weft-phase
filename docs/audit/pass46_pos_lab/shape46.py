"""Pass 46: TSS and Q2 statuses on smooth shapes after the Steer-237 fix. 32 blocks, q + delta_gc channels.
usage: shape46.py <shape> <width bp> <sd> <first seed> [reps]. First seed 2000 repeats the Pass 45 draws; others are new."""
import sys, numpy as np
from collections import Counter
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
shp,w,sd,s0=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); R=int(sys.argv[5]) if len(sys.argv)>5 else 10
x=np.arange(-500.,501.,5.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2); L=lambda m,s:1/(1+np.exp(-(x-m)/s))
ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.)
S={'hump':lambda:g(0,w),'hump60':lambda:g(60,w),'dip':lambda:-g(-60,w),
 # smooth, no nucleosomes, not a single symmetric Gaussian
 'skew':lambda:np.where(x<0,g(0,w),g(0,2.5*w)),'flat':lambda:np.exp(-.5*(x/w)**4),'step':lambda:L(0,w),
 'island_ndr':lambda:g(0,250)-.8*g(-60,w),'step_ndr':lambda:.7*L(0,100)-g(-60,w),'two_hump':lambda:g(-200,w)+.7*g(200,w),
 # real +1 array, no -1 nucleosome, plus a smooth feature
 'plus+hump':lambda:ep+g(0,w),'plus+hump-60':lambda:ep+g(-60,w),'plus+dip':lambda:ep-g(-60,w),'plus+halfdip':lambda:ep-.5*g(-60,w),
 # true +1 and -1 arrays: power
 'both':lambda:ep+em,'both+hump':lambda:ep+em+g(0,w),'both+dip':lambda:ep+em-g(-60,w)}[shp]()
T=Counter(); V=[]
for r in range(R):
    G=np.random.default_rng(s0+r); P=af.PositioningProfiles(x,q_incoh_blocks=S+sn(G,32,x.size,sd,kernel_len=15),delta_gc_blocks=.5*S+sn(G,32,x.size,sd*.7,kernel_len=15))
    f=af.fit_tss_dual_barrier(P,n_perm=199,n_boot=20,seed=r); a=af.evaluate_q2_q3_array(P,n_perm=99,n_boot=20,seed=r)
    T.update([f.status,'nrl:'+f.status_nrl,'Q2:'+a.status_q2,'Q3:'+a.status_q3]); T['+1 RES']+=f.status_plus1=='RESOLVED'; T['-1 RES']+=f.status_minus1=='RESOLVED'; T['NFR RES']+=f.status_nfr_width=='RESOLVED'
    V.append((f.d_plus1_bp,f.d_minus1_bp,f.nrl_bp,f.r2_joint,f.delta_r2_vs_smooth_rival))
m=np.median(V,0); print(f"{shp} w={w:.0f} sd={sd} seed0={s0} n={R}: +1 {T.pop('+1 RES')} -1 {T.pop('-1 RES')} NFR {T.pop('NFR RES')} | {dict(sorted(T.items()))} | d+ {m[0]:.0f} d- {m[1]:.0f} NRL {m[2]:.0f} R2 {m[3]:.2f} dR2 {m[4]:+.3f}")
