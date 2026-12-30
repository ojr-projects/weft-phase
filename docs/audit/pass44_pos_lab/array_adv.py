"""Pass 44: null false-positive rate and out-of-range behaviour of Q1/Q2/Q3/Q4/TSS fits (synthetic)."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import array_fit as af
mode=sys.argv[1]; seed=int(sys.argv[2]) if len(sys.argv)>2 else 0; rng=np.random.default_rng(seed)
x=np.arange(-500,501,5.)
def smooth(shape,cx=False,L=17.):   # kernel matched to a +/-40 bp Hann STFT window
    k=np.exp(-.5*(np.arange(-60,61,5.)/L)**2); k/=np.sqrt((k**2).sum())
    def one(): return np.apply_along_axis(lambda v:np.convolve(v,k,'valid'),1,rng.normal(size=(shape[0],shape[1]+k.size-1)))
    return one()+1j*one() if cx else one()
if mode=='null':
    R=25; c=dict(q1=0,q2=0,q3=0,tss=0,q2_noblk=0,tss_noblk=0,q4=0,q4_noblk=0); pz=0
    for i in range(R):
        qb,gb,zb=smooth((40,x.size)),smooth((40,x.size)),smooth((40,x.size),True)
        P=af.PositioningProfiles(x,q_incoh_blocks=qb,delta_gc_blocks=gb,z_coh_blocks=zb)
        A=af.PositioningProfiles(x,q_incoh_blocks=qb,delta_gc_blocks=gb)
        M=af.PositioningProfiles(x,q_incoh=qb.mean(0),delta_gc=gb.mean(0)); MZ=af.PositioningProfiles(x,q_incoh=qb.mean(0),z_coh=zb.mean(0))
        c['q1']+=af.evaluate_q1_adaptive(P,n_perm=200,n_boot=20,seed=i).status!='NULL_FLAT'
        r=af.evaluate_q2_q3_array(A,n_perm=100,n_boot=8,seed=i); c['q2']+=r.status_q2=='RESOLVED'; c['q3']+=r.status_q3=='RESOLVED'
        c['tss']+=af.fit_tss_dual_barrier(A,n_perm=100,n_boot=6,seed=i).status=='RESOLVED'
        r=af.evaluate_q2_q3_array(M,seed=i); c['q2_noblk']+=r.status_q2=='RESOLVED'; pz+=r.p_array_perm==0.0
        c['tss_noblk']+=af.fit_tss_dual_barrier(M,seed=i).status=='RESOLVED'
        c['q4']+=af.evaluate_q4_shl_deconvolution(P,n_perm=60,n_boot=10,seed=i).status in('IDENTIFIABLE_SHL','DYAD_CENTERED')
        c['q4_noblk']+=af.evaluate_q4_shl_deconvolution(MZ,seed=i).status in('IDENTIFIABLE_SHL','DYAD_CENTERED')
    print('NULL seed',seed,'R',R,c,'p==0.0 reported',pz)
elif mode=='nrl':
    for nrl in (120.,135.,150.,185.,225.,240.):
        e=af.kornberg_stryer_comb(x,0,nrl,.85,8.,42. if nrl>150 else 32.)
        qb=e+smooth((40,x.size))*.35
        r=af.evaluate_q2_q3_array(af.PositioningProfiles(x,q_incoh_blocks=qb),sigma0_bp=42. if nrl>150 else 32.,n_perm=100,n_boot=25,seed=1)
        print(f"true NRL={nrl}: Q2={r.status_q2} d={r.d_hat_bp:+.1f} Q3={r.status_q3} NRL={r.nrl_hat_bp:.1f} CI=[{r.nrl_ci95_bp[0]:.1f},{r.nrl_ci95_bp[1]:.1f}] R2={r.r2_joint:.2f}")
elif mode=='tss':
    for nm,dp,dm,up,nrl in (('both',55,-190,1,165),('+1 only',55,-190,0,165),('+1 only b',70,-150,0,185),('-1 only',55,-190,None,165),('+1 at 175 (out of bounds)',175,-190,1,165),('-1 at -290 (wide NFR)',55,-290,1,165),('NRL 230',55,-190,1,230)):
        ep,em=af.tss_dual_barrier_bases(x,dp,dm,nrl,.8,.6,8.)
        sg=(0*ep if up is None else ep)+(em if up is None else up*em)
        qb=sg+smooth((40,x.size))*.35
        r=af.fit_tss_dual_barrier(af.PositioningProfiles(x,q_incoh_blocks=qb),n_perm=100,n_boot=25,seed=2)
        f=r.channel_fits['q_incoh']
        print(f"{nm}: {r.status} d+1={r.d_plus1_bp:.1f} {np.round(r.d_plus1_ci95_bp,1)} d-1={r.d_minus1_bp:.1f} {np.round(r.d_minus1_ci95_bp,1)} beta+={f['beta_plus']:.2f} beta-={f['beta_minus']:.2f} NFR={r.nfr_width_bp:.1f} {np.round(r.nfr_width_ci95_bp,1)} NRL={r.nrl_bp:.1f} {np.round(r.nrl_ci95_bp,1)} R2={r.r2_joint:.2f}")
