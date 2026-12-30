"""Pass 44: effect of assembly gaps (N runs) on the public profile builder (real S. pombe DEV windows)."""
import sys, numpy as np
sys.path.insert(0,'.'); sys.argv=['x','none']
exec(open('docs/audit/pass44_pos_lab/real_dna.py').read().split("if which=='acf'")[0])
f=fa('spombe'); e,b=c._extract_windows(f,dy('spombe',f),block_bp=250000)
def fit(w,nm):
    p,_=af.profiles_from_stft_km(w,block_ids=b,half_win=c.HALF_WIN,offsets=c.OFFSETS); r=af.evaluate_q2_q3_array(p,sigma0_bp=32.,n_perm=99,n_boot=15,seed=1)
    print(f"{nm}: q-block cells exactly 0: {int((p.q_incoh_blocks==0).sum())} of {p.q_incoh_blocks.size}; blocks with any NaN z: {int(np.isnan(p.z_coh_blocks).any(1).sum())}/{len(p.z_coh_blocks)}; Q2={r.status_q2} d={r.d_hat_bp:+.1f} [{r.d_ci95_bp[0]:+.1f},{r.d_ci95_bp[1]:+.1f}] NRL={r.nrl_hat_bp:.1f} p={r.p_array_perm:.3f}",flush=True)
    return p
fit(e,'no gaps'); g=np.random.default_rng(0)
for frac in (.0001,.005,.02):
    w=e.copy()
    for i in g.choice(len(w),max(1,int(frac*len(w))),replace=False): s=int(g.integers(0,800)); w[i,s:s+160]=4
    p=fit(w,f'{frac:.2%} of windows with a 160-bp gap')
    try: print('   Q1:',af.evaluate_q1_adaptive(p,nrl_bp=152.8,n_perm=200,n_boot=20).status)
    except Exception as x: print('   Q1 ->',type(x).__name__,x)
