"""Pass 46: is a -1 (or +1) call supported by nucleosome structure on that side, or only by a smooth hump next to a real opposite array?
usage: side46.py <case> <centre bp> <width bp> <sd> <first seed>. Two candidate gates are scored on the builder's own fits:
 A  fitted gap d+ - d- below 147 bp (the two nucleosomes would overlap; NFR width negative)
 B  dR2 < 0.03 against a rival that keeps the opposite fitted array and swaps this side for one smooth dome (sigma 60-250 bp)"""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af, profiles as pf
from tests.test_pos_lab_array_fit import _smooth_noise as sn
case,c,w,sd,s0=sys.argv[1],*map(float,sys.argv[2:5]),int(sys.argv[5]); x=np.arange(-500.,501.,5.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2)
ep,em=af.tss_dual_barrier_bases(x,55.,-180.,165.,.78,.55,9.,42.)
S={'plus+smooth':ep+g(c,w),'minus+smooth':em+g(c,w),'both':ep+em,'both+smooth':ep+em+g(c,w),'both_weak':ep+.5*em,'plus+single':ep+g(c,42.),'two_smooth':g(c,w)+.7*g(200,w)}[case]
domes=[g(m,s) for s in pf.SMOOTH_RIVAL_SIGMAS_BP for m in np.linspace(-375,375,41)]
def rival(chs,keep):
    best=0.
    for q in domes:
        A=np.c_[np.ones(x.size),keep,q]; t=0.
        for y,wt in chs: b=np.linalg.lstsq(A,y,rcond=None)[0]; t+=wt*(1-((y-A@b)**2).sum()/((y-y.mean())**2).sum())
        best=max(best,t)
    return best
n=np.zeros(8,int); V=[]
for r in range(10):
    G=np.random.default_rng(s0+r); P=af.PositioningProfiles(x,q_incoh_blocks=S+sn(G,32,x.size,sd,kernel_len=15),delta_gc_blocks=.5*S+sn(G,32,x.size,sd*.7,kernel_len=15))
    f=af.fit_tss_dual_barrier(P,n_perm=199,n_boot=20,seed=r); C,_=af._collect_fit_channels(P,P.resolved_valid_mask()); W=sum(h['weight'] for h in C); chs=[(h['y'],h['weight']/W) for h in C]
    nrl=f.nrl_bp; e1,e2=af.tss_dual_barrier_bases(x,f.d_plus1_bp,f.d_minus1_bp,nrl,f.gamma_plus,f.gamma_minus,f.sigma_step_bp,f.sigma0_bp)
    dm,dp=f.r2_joint-rival(chs,e1),f.r2_joint-rival(chs,e2); gap=f.d_plus1_bp-f.d_minus1_bp; p,m,k=[s=='RESOLVED' for s in (f.status_plus1,f.status_minus1,f.status_nfr_width)]
    n+=[p,m,k,k and gap>=147,m and dm>=.03,k and dm>=.03 and dp>=.03,p and dp>=.03,p and gap>=147]; V.append((f.d_plus1_bp,f.d_minus1_bp,gap-147,dm,dp))
v=np.median(V,0); print(f"{case} c={c:.0f} w={w:.0f} sd={sd} seed0={s0}: RESOLVED +1 {n[0]} -1 {n[1]} NFR {n[2]} | gate A: NFR {n[3]} +1 {n[7]} | gate B: -1 {n[4]} NFR {n[5]} +1 {n[6]} | median d+ {v[0]:.0f} d- {v[1]:.0f} NFR {v[2]:.0f} dR2(-1) {v[3]:+.3f} dR2(+1) {v[4]:+.3f}")
