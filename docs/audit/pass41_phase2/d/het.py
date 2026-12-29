# Blind: only stratum x read-depth COUNTS (loader output). Fit per-insertion read rate lambda~Gamma(k,th), both borders Poisson(lambda).
import numpy as np
from scipy.optimize import minimize
from scipy.stats import nbinom,poisson
obs=np.array([344405+344440,84693+85011,13277+13335,74658,75871],float) # single 1,2-3,>=4 ; conc 2-3,>=4
def cells(lam,w):
    p=lambda n:poisson.pmf(n,lam)
    p0=p(0); s1=2*p0*p(1); s23=2*p0*(p(2)+p(3)); s4=2*p0*(1-p0-p(1)-p(2)-p(3))
    c23=p(1)**2+2*p(1)*p(2); c4=(1-p0)**2-c23
    v=np.array([(w*x).sum() for x in(s1,s23,s4,c23,c4)]); return v
x,wx=np.polynomial.legendre.leggauss(400)
from scipy.stats import gamma
def quad(k,th):
    u=(x+1)/2; lam=gamma.ppf(u,k,scale=th); return lam,wx/2
def nll(t):
    v=cells(*quad(*np.exp(t))); return -(obs*np.log(v/v.sum())).sum()
o=min((minimize(nll,t0,method="Nelder-Mead",options=dict(maxiter=4000)) for t0 in([0,-1],[-2,1],[-3,2])),key=lambda r:r.fun); k,th=np.exp(o.x)
v=cells(*quad(k,th)); print("gamma shape",k,"scale",th,"fit",(v/v.sum()).round(4),"obs",(obs/obs.sum()).round(4))
hom=min((minimize(lambda t:-(obs*np.log(cells(np.array([np.exp(t[0])]),np.ones(1))/cells(np.array([np.exp(t[0])]),np.ones(1)).sum())).sum(),[a],method="Nelder-Mead") for a in(-1,0)),key=lambda r:r.fun); h=cells(np.exp(hom.x),np.ones(1)); print("homogeneous best",np.exp(hom.x),(h/h.sum()).round(4))
h=cells(np.array([-np.log(1-.254)]),np.ones(1)); print("homogeneous q=.254 (rule's model)",(h/h.sum()).round(4),"share of concordant with >=4 reads",h[4]/(h[3]+h[4]),"obs",obs[4]/(obs[3]+obs[4]))
# first-order algebra: tilt lam->lam*exp(g z). slopes per unit g
lam,w=quad(k,th); q=1-np.exp(-lam); a=lam*np.exp(-lam)/q; b_=-lam
C=(w*q*q*2*a).sum()/(w*q*q).sum(); S=(w*q*(1-q)*(a+b_)).sum()/(w*q*(1-q)).sum(); qh=(w*q*q).sum()/(w*q).sum()
print("q_hat",qh,"slope conc",C,"slope single",S,"=> measured share of a PURE artefact",2*(1-qh)*(C-S)/C,"; rule's 0.50 limit admits true artefact share up to",.5/(2*(1-qh)*(C-S)/C))
np.savez("gam.npz",k=k,th=th)
