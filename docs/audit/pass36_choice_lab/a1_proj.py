import numpy as np
from investigations.tree_of_life.choice_lab import projector as P
print(P.__file__)
from scipy.linalg import eigh_tridiagonal
rng=np.random.default_rng(1)
g=P.build_competitor_grid(); f=g.freqs
print("nf",f.size,"f0idx",g.f0_index,"offband",g.offband_rival_mask.sum())
# independent dpss: tridiagonal
def dp(L,NW=1.0):
    W=NW/L; n=np.arange(L)
    d=((L-1-2*n)/2)**2*np.cos(2*np.pi*W); e=n[1:]*(L-n[1:])/2
    w,v=eigh_tridiagonal(d,e,select='i',select_range=(L-1,L-1)); v=v[:,0]; return v*np.sign(v.sum())
cod={'A':1,'T':1,'C':-1,'G':-1}
def ref(seq,half,lo,hi,fs):
    L=len(seq); b=np.arange(L)-(L-1)/2; t=(b[1:]+b[:-1])/2
    ok=np.array([(c in cod) and not (lo<=x<=hi) for c,x in zip(seq,b)])
    v=ok[1:]&ok[:-1]
    y=np.array([(cod.get(p,0)+cod.get(q,0))/2 for p,q in zip(seq[:-1],seq[1:])])
    w=dp(L-1)[v]; s=np.sqrt(w); T=t[v]; out=[]
    for fr in fs:
        if abs(fr-.5)<1e-12:
            c=np.sin(np.pi*T) if not half else np.cos(np.pi*T)
            A=np.c_[np.ones_like(T),T/73,(T/73)**2,c]
            be=np.linalg.lstsq(A*s[:,None],y[v]*s,rcond=None)[0][3]
            out.append((0,be) if not half else (be,0))
        else:
            A=np.c_[np.ones_like(T),T/73,(T/73)**2,np.cos(2*np.pi*fr*T),np.sin(2*np.pi*fr*T)]
            be=np.linalg.lstsq(A*s[:,None],y[v]*s,rcond=None)[0]; out.append((be[3],be[4]))
    return np.array(out)
mx=0
for half,L,sp in((False,147,(-7,7)),(True,148,(-7.5,7.5)),(False,147,(-10,10))):
    for r in range(6):
        s=list(rng.choice(list('ACGT'),L))
        if r>2:
            for i in rng.choice(L,3): s[i]='N'
        s=''.join(s); a=P.project_window(s,f,is_half=half,protected_base_span=sp); e=ref(s,half,*sp,f)
        mx=max(mx,abs(a.beta_cos-e[:,0]).max(),abs(a.beta_sin-e[:,1]).max())
print("projector vs independent lstsq max diff",mx)
# Nyquist 1df zero on Mu geometry
B=P.BatchProjector(f); n=20000
W=rng.integers(0,4,(n,147)).astype(np.uint8); r=B.project_windows(W)
iN=np.argmin(abs(f-.5)); print("Mu even 1df at 2bp: max|beta_cos|",abs(r.beta_cos[:,iN]).max(),"beta_sin sd",r.beta_sin[:,iN].std())
C=np.corrcoef(np.delete(r.beta_cos,iN,1).T); ff=np.delete(f,iN); i0=np.argmin(abs(ff-P.F0_TARGET))
print("corr of even feature with f0 by period:")
per=1/ff
for j in np.argsort(per):
    if 9<per[j]<12: print(f"  {per[j]:.3f} {C[i0,j]:.4f}", "off" if not(10-1e-9<=per[j]<=10.6+1e-9) else "on")
# edge cropping noise gain
t=P.step_coordinates(); 
print("edge cropping: valid steps / cond / sd of even feature (iid WW-SS var .5)/valid")
for miss in (0,20,40,60,66,70,80,90,100,110):
    b=P.base_coordinates(); bv=(abs(b)>7)&(b>=-73+miss); vm=bv[1:]&bv[:-1]
    op=P.build_projection_operator(t,P.F0_TARGET,valid_mask=vm)
    print(miss,vm.sum(),round(op.cond[0],1),np.sqrt((op.weights_cos**2).sum()),bool(op.valid[0]))
# ambiguous offsets: mutate protected bases
con=''.join(rng.choice(list('ACGT'),500)); 
dist=[(-2,.15),(-1,.25),(0,.30),(1,.20),(2,.10)]
z=P.project_ambiguous_offsets(con,250,dist).beta_cos[0]; d=[]
for _ in range(300):
    c=list(con)
    c[243:258]=list(rng.choice(list('ACGT'),15)); d.append(P.project_ambiguous_offsets(''.join(c),250,dist).beta_cos[0])
print("ambiguous: sd of beta_cos over mutations of the 15 nominal protected bases",np.std(d),"overall sd",r.beta_cos[:,g.f0_index].std())
z0=P.project_ambiguous_offsets(con,250,[(0,1.)]).beta_cos[0]; print("delta-offset invariance", z0-P.project_ambiguous_offsets(''.join(c),250,[(0,1.)]).beta_cos[0])
