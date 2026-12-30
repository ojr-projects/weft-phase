"""Pass 45: do smooth non-nucleosomal promoter shapes get RESOLVED +1/-1 positions? 32 blocks, builder-style channels.
usage: shape45.py <shape> <width bp> <mode q|qgc> <sd>. Also reports a simple rival: one broad Gaussian/logistic vs the dual-barrier fit (R2)."""
import sys, numpy as np
from collections import Counter
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
shp,w,mode,sd=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(sys.argv[4]); x=np.arange(-500.,501.,5.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2)
ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.)
S={'hump':g(0,w),'hump60':g(60,w),'dip':-g(-60,w),'array+hump':ep+em+g(0,w),'array+dip':ep+em-g(-60,w),'plus_only+hump':ep+g(0,w),'plus175':af.tss_dual_barrier_bases(x,175.,-180.,165.,.78,.55,9.,42.)[0]+em,'minus290':ep+af.tss_dual_barrier_bases(x,55.,-290.,165.,.78,.55,9.,42.)[1]}[shp]
T=Counter(); P=[]
for r in range(10):
    G=np.random.default_rng(2000+r); kw=dict(q_incoh_blocks=S+sn(G,32,x.size,sd,kernel_len=15))
    if mode=='qgc': kw['delta_gc_blocks']=.5*S+sn(G,32,x.size,sd*.7,kernel_len=15)
    f=af.fit_tss_dual_barrier(af.PositioningProfiles(x,**kw),n_perm=199,n_boot=20,seed=r); T.update([f.status,'+1:'+f.status_plus1,'-1:'+f.status_minus1,'nfr:'+f.status_nfr_width,'nrl:'+f.status_nrl]); T['position given while NRL at bound']+=f.status.startswith('RESOLVED') and f.status_nrl=='UNRESOLVED_BOUNDARY'
    P.append((f.d_plus1_bp,f.d_minus1_bp,f.r2_joint))
P=np.median(P,0); print(f"{shp} w={w:.0f} {mode} sd={sd}: {dict(sorted(T.items()))} median d+ {P[0]:.0f} d- {P[1]:.0f} R2 {P[2]:.2f}")
