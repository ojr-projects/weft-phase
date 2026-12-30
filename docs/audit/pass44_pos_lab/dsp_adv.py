"""Pass 44: masked-GLS parity vs dense WLS, KM-8 edge cases and coloured-noise calibration."""
import sys, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import masking_gls as mg, incoh_power as ip
rng=np.random.default_rng(1); worst=[0,0]; n=0; mism=0
for rep in range(1500):
    half=bool(rng.integers(2)); hw=int(rng.integers(20,75))
    tau=mg._local_stft_tau(half,hw); W=tau.size
    fr=np.r_[rng.uniform(.03,.45,3),0.5]; g=mg.PrefixSumMultiHoleGLS(tau,fr,taper=['hann','dpss','boxcar'][rep%3])
    holes=[(int(a),int(a+b)) for a,b in zip(rng.integers(-10,W+5,4),rng.integers(-3,W//4,4))]  # unsorted/overlap/out of range/empty
    keep=np.ones(W,bool)
    for a,b in holes:
        if b>a: keep[max(0,a):max(0,min(W,b))]=False
    sig=rng.normal(size=(2,W))+1j*rng.normal(size=(2,W)) if rep%2 else rng.normal(size=(2,W))
    r=g.solve_batch(sig,holes); P,vg,vm,_=g.build_projectors(holes)
    if r.m_keep!=keep.sum(): mism+=1
    if not r.valid_mask.any(): continue
    n+=1
    for k in range(2):
        z,v=mg.dense_wls_reference(sig[k],tau,g.w,fr,keep); ok=r.valid_mask
        worst[0]=max(worst[0],np.max(np.abs(z-r.z[k])[ok])); worst[1]=max(worst[1],np.max(np.abs(v/r.v_gain-1)[ok]),np.max(np.abs((P@sig[k])-r.z[k])[ok]))
print(f"GLS parity n={n} max|dz|={worst[0]:.2e} max rel dV/projector={worst[1]:.2e} m_keep mismatches={mism}")
w=ip.solve_km_weights_for_stft(half_win=40,offsets=np.array([0.]))
psb=np.ones((1,8))
for nm,p0 in (('nan',np.nan),('inf',np.inf),('zero',0.)):
    c=ip.compute_km_incoh_contrast(np.array([p0]),psb,w); print('p0=',nm,'km_log=',c.km_log_ratio,'floor flag=',c.bg_floor_triggered)
# coloured noise calibration, mean-power contrast, several geometries; signal frequency absent
for holes in (None,[(-19.5,20.5)],[(-35,-10)],[(5,30)]):
    o=ip.solve_km_weights_for_stft(half_win=40,offsets=np.array([0.]),holes=holes,min_valid_frac=.1)
    f=np.r_[ip.F0_TARGET,ip.KM8_SIDEBANDS,ip.LEGACY_SIDEBANDS]
    out=[]
    for col in ('white','ar.6','1/f'):
        N=40000; L=80
        if col=='white': x=rng.normal(size=(N,L))
        elif col=='ar.6':
            x=rng.normal(size=(N,L+100))
            for t in range(1,L+100): x[:,t]+=.6*x[:,t-1]
            x=x[:,100:]
        else:
            M=1024; ff=np.fft.rfftfreq(M); ff[0]=ff[1]
            x=np.fft.irfft(np.fft.rfft(rng.normal(size=(N,M)))/np.sqrt(ff)[None],M)[:,:L]
        s=mg.stft_profile_multi_hole(x,half_win=40,offsets=np.array([0.]),holes=holes,freqs=f,min_valid_frac=.1,return_per_event=True)
        p=s.p_per_event_norm[:,0]; km=p[:,0]-p[:,1:9]@o.alpha_km[0]; lg=p[:,0]-p[:,9:].mean(1)
        out.append(f"{col}: KM z={km.mean()/km.std()*N**.5:+.2f} rel={km.mean()/p[:,0].mean():+.4f} legacy z={lg.mean()/lg.std()*N**.5:+.2f}")
    print(holes,'|l2|=%.1f gain=%.2f mism=%.1e'%(o.alpha_km_l2_sq[0],o.signal_gain_km[0],o.kernel_mismatch_km[0]),' ; '.join(out))
