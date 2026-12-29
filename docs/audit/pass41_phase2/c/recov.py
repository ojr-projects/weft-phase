# Read counts and border strata only. center_0based never opened; no positions, no phase.
import numpy as np
z=np.load("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/dev_border_strata.npz")
m=((z["flags_bitmask"]&32)==0)&((z["flags_bitmask"]&128)!=0)&((z["elig_bitmask"]&16)!=0)
s=z["border_stratum"][m];L=z["left_reads"][m];R=z["right_reads"][m];pl=z["plant_idx"][m];tid=z["tile_500_id"][m]
print("counts",np.bincount(s));qh=2*(s==2).sum()/(2*(s==2).sum()+(s<2).sum());print("q_hat",qh)
print("sanity L-only has right reads:",(R[s==0]>0).sum(),(L[s==1]>0).sum(),"conc both>0",((L>0)&(R>0))[s==2].mean())
bins=[1,2,3,4,6,10,20,50,1e9]
for nm,a,o in(("P(R|left reads)",L,0),("P(L|right reads)",R,1)):
    d=(s==o)|(s==2);b=np.digitize(a[d],bins)-1
    print(nm,[(int(bins[i]),int((b==i).sum()),round(float((s[d][b==i]==2).mean()),3)) for i in range(len(bins)-1)])
def pred(T,q):                      # T=E[q^3]/E[q]; pure artefact, equal logit tilt g on both borders
    qC=T/q;qL=(q-T)/(1-q);bC=2*(1-qC);bL=1-2*qL;return qC,qL,bL/bC,2*(1-q)*(bC-bL)/bC
print("homogeneous",pred(qh*qh,qh))
for nm,groups in(("depth only",[np.zeros_like(pl)]),("plant only",None),("depth x plant",[pl])):
    T=0;W=0
    for a,o in((L,0),(R,1)):
        d=(s==o)|(s==2);b=np.minimum(a[d],60) if nm!="plant only" else np.zeros(d.sum(),int)
        g=(pl[d] if nm!="depth only" else 0)*100+b;n=np.bincount(g);k=np.bincount(g,weights=(s[d]==2).astype(float));ok=n>1
        # unbiased h^2 = k(k-1)/(n(n-1))
        T+=(n[ok]*k[ok]*(k[ok]-1)/(n[ok]*(n[ok]-1.))).sum();W+=n[ok].sum()
    T/=W;print(nm,"E[h^2] lower bound for E[q^2|det]=%.4f"%T,"qC %.3f qL %.3f L/C slope %.3f est.share(pure artefact) %.3f"%pred(T,qh))
