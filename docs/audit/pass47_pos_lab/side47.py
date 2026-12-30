"""Pass 47: one-sided smooth features the Steer-241 gate was not tuned on, plus power on other true arrays. Builder statuses only.
usage: side47.py <case> <centre> <width> <height> <sd> <first seed>"""
import sys, numpy as np
from collections import Counter
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
from tests.test_pos_lab_array_fit import _smooth_noise as sn
case,c,w,h,sd,s0=sys.argv[1],*map(float,sys.argv[2:6]),int(sys.argv[6]); x=np.arange(-500.,501.,5.); g=lambda m,s:np.exp(-.5*((x-m)/s)**2)
B=lambda dp=55.,dm=-180.,n=165.,gp=.78,gm=.55:af.tss_dual_barrier_bases(x,dp,dm,n,gp,gm,9.,42.)
ep,em=B(); side,_,kind=case.partition('+')
F={'gauss':lambda:g(c,w),'flat':lambda:np.exp(-.5*((x-c)/w)**4),'skew':lambda:np.where(x<c,g(c,w),g(c,2*w)),'skewL':lambda:np.where(x<c,g(c,2*w),g(c,w)),
 'tri':lambda:np.clip(1-abs(x-c)/(2*w),0,1),'step':lambda:1/(1+np.exp((x-c)/w)),'two':lambda:g(c,w)+g(c-250,w),'dip':lambda:-g(c,w),'none':lambda:0*x,
 'n195':lambda:0*x,'n150':lambda:0*x,'decay':lambda:0*x,'near':lambda:0*x}[kind]()
base={'plus':ep,'minus':em,'both':ep+em,'no':0*x}[side]
if kind=='n195': base=sum(B(n=195.))
if kind=='n150': base=sum(B(n=150.))
if kind=='decay': base=sum(B(gp=.45,gm=.35))
if kind=='near': base=sum(B(dp=50.,dm=-110.))
T=Counter(); n=np.zeros(4,int); V=[]
for r in range(10):
    G=np.random.default_rng(s0+r); s=base+h*F
    f=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=s+sn(G,32,x.size,sd,kernel_len=15),delta_gc_blocks=.5*s+sn(G,32,x.size,sd*.7,kernel_len=15)),n_perm=199,n_boot=20,seed=r)
    n+=[q=='RESOLVED' for q in (f.status_plus1,f.status_minus1,f.status_nfr_width,f.status_nrl)]; T[f.status]+=1; V.append((f.d_plus1_bp,f.d_minus1_bp,f.nfr_width_bp,f.delta_r2_vs_smooth_plus1,f.delta_r2_vs_smooth_minus1))
v=np.median(V,0); print(f"{case} c={c:.0f} w={w:.0f} h={h} sd={sd} seed0={s0}: RESOLVED +1 {n[0]} -1 {n[1]} NFR {n[2]} NRL {n[3]} | {dict(T)} | d+ {v[0]:.0f} d- {v[1]:.0f} NFR {v[2]:.0f} dR2+ {v[3]:+.3f} dR2- {v[4]:+.3f}")
