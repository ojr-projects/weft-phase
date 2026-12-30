"""Pass 47: do +1/-1/NFR intervals still cover the planted values (55, -180, 88 bp) when a smooth feature is added? RESOLVED runs only. usage: bias47.py <plus|both> <hump|dip|none> <centre> <width> <sd>"""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
b,k=sys.argv[1:3]; c,w,sd=map(float,sys.argv[3:]); x=np.arange(-500.,501.,5.); ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.)
S=ep+(em if b=='both' else 0)+{'hump':1,'dip':-1,'none':0}[k]*np.exp(-.5*((x-c)/w)**2); R=[[],[],[]]
for r in range(20):
    G=np.random.default_rng(15000+r); f=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=S+sn(G,32,x.size,sd,kernel_len=15),delta_gc_blocks=.5*S+sn(G,32,x.size,sd*.7,kernel_len=15)),n_perm=99,n_boot=80,seed=r)
    for L,st,v,ci,t in zip(R,(f.status_plus1,f.status_minus1,f.status_nfr_width),(f.d_plus1_bp,f.d_minus1_bp,f.nfr_width_bp),(f.d_plus1_ci95_bp,f.d_minus1_ci95_bp,f.nfr_width_ci95_bp),(55,-180,88)):
        if st=='RESOLVED': L.append((v-t,ci[0]<=t<=ci[1],ci[1]-ci[0]))
print(b,k,f"c={c:.0f} w={w:.0f} sd={sd}: "+' | '.join(f"{n} resolved {len(L)}/20"+(f" bias {np.mean([a[0] for a in L]):+.1f} covers {sum(a[1] for a in L)}/{len(L)} CI width {np.median([a[2] for a in L]):.0f}" if L else '') for n,L in zip(('+1','-1','NFR'),R)))
