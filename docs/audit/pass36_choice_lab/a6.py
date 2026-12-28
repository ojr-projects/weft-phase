import numpy as np
from scipy.linalg import eigh
from investigations.tree_of_life.choice_lab.likelihood import *
from investigations.tree_of_life.choice_lab import clustered_cv as V
rng=np.random.default_rng(9); n=80;m=9
X=rng.normal(size=(n*m,2)); Zm=rng.normal(size=(n*m,1))+.4*X[:,:1]; t=np.repeat(np.arange(n)%2,m)[:,None]; Zi=Zm*t
eta=X@[.6,-.3]+.5*Zm[:,0]; y=np.zeros(n*m,int)
for s in range(n):
    k=1+s%3; sl=slice(s*m,s*m+m)  # successive draw sampler, only used to create data
    y[sl][np.argsort(-(eta[sl]+rng.gumbel(size=m)))[:k]]=1
w=rng.uniform(.5,2,n); ds=build_choice_dataset(y,[m]*n,weights=w)
r,nf=scan_interaction_with_per_freq_main_effect(ds,X,.097,Zm,Zi)
# dense reference by brute-force covariance
import itertools
X0=np.c_[X,Zm]; A=np.zeros((4,4)); U=np.zeros(4); XX=np.c_[X0,Zi]
b=nf.coef
for s in range(n):
    sl=slice(s*m,s*m+m); k=y[sl].sum(); S=np.array([[i in c for i in range(m)] for c in itertools.combinations(range(m),k)],float); p=np.exp(S@(X0[sl]@b)); p/=p.sum(); pi=p@S; C=(S-pi).T@((S-pi)*p[:,None])
    A+=w[s]*XX[sl].T@C@XX[sl]; U+=w[s]*XX[sl].T@(y[sl]-pi)
res=A[3,3]-A[3,:3]@np.linalg.solve(A[:3,:3],A[:3,3]); print("interaction: score stat lib/ref",r.score_stat_model,U[3]**2/res,"retained",r.least_retained_info_fraction,res/A[3,3])
u=fit_conditional_choice(ds,XX); print("LRT",2*(u.loglik-nf.loglik))
nf=fit_conditional_choice(ds,X); Z2=np.c_[Zm,Zi]; q=FitNullOnceScanner(nf).scan_frequency(.1,Z2); print("2df retained lib/generalised eig",q.least_retained_info_fraction,eigh(q.residual_info,q.raw_info,eigvals_only=True)[0])
