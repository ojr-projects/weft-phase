# algebra + rule behaviour, and qC fits from read counts only
import sys;sys.dont_write_bytecode=True
R="/home/oliver/code/weft-phase";sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import numpy as np,itertools
from scipy.stats import nbinom
from scipy.optimize import minimize
from scipy.special import expit,logit
import exp_a_order4_pipeline as pipe
r=np.random.default_rng(0);E=pipe.evaluate_border_uneven_recovery_grid
mx=0
for _ in range(2000):                # exact numerical slopes for random recovery mixtures
    q=r.uniform(.02,.98,4);w=r.dirichlet(np.ones(4));h=1e-5
    f=lambda z:(np.sum(w*expit(logit(q)+z)**2),np.sum(w*expit(logit(q)+z)*(1-expit(logit(q)+z))))
    a,b=f(h),f(-h);bC=(np.log(a[0])-np.log(b[0]))/(2*h);bS=(np.log(a[1])-np.log(b[1]))/(2*h)
    C,L=f(0);qh=C/(C+L);qC=np.sum(w*q**3)/C;qL=qh*(1-qC)/(1-qh);d=1-2*qC+2*qL
    mx=max(mx,abs(bC-2*(1-qC)),abs(bS-(1-2*qL)),abs((bC-bS)-d))
print("max slope error vs formulas",mx)
q=.253796;M=lambda c:2*(1-q)*(1-c)/(1+q-2*c);print("M(.55)",M(.55),"max allowed 1-bS/bC",.5/M(.55))
from scipy.optimize import brentq
print("pure artefact share at .55 hits .5 at true qC",brentq(lambda c:M(.55)/M(c)-.5,.55,.62))
for bio in(.0,.01,.02,.03):          # true OR 1+bio plus artefact making observed OR_C 1.05
    bb=np.log(1+bio);t=np.log(1.05);print("bio",1+bio,"observed 1.05: passes on average if true qC >",round(brentq(lambda c:M(.55)*(1/M(c))*(t-bb)/t-.5,.2,.6268),3))
print("monotone",all(np.diff([M(c) for c in np.linspace(q,.62,500)])>0))
for nm,a in dict(neg=(-.04,-.05),negart=(-.02,-.05),pos_neg_delta=(.08,.05),huge_single=(.3,.05),opp=(-.02,.05),tinyC=(1e-14,1e-13),zeroC=(0.,0.),smallC=(2e-6,1e-6),nan=(np.nan,.05)).items():
    e=E(beta_single_avg=a[0],beta_C=a[1],q_hat=q,sd_within_f0=1.);print(nm,a,"max share",e["max_artefact_share_uneven"],"all<",e["uneven_recovery_all_below_limit"])
for qh in(.1,.35,.45,.6,.9,.01):
    e=E(beta_single_avg=.045,beta_C=.05,q_hat=qh,sd_within_f0=1.);print("qhat",qh,[(g["qC_effective"],round(g["multiplier"],2),g["identifiable"]) for g in e["uneven_recovery_grid"]],e["uneven_recovery_all_below_limit"])
z=np.load("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/dev_border_strata.npz")
f=z["flags_bitmask"];m=((f&32)==0)&((f&128)!=0)&((z["elig_bitmask"]&16)!=0);s=z["border_stratum"][m];L=z["left_reads"][m].astype(int);Rr=z["right_reads"][m].astype(int)
print("counts",np.bincount(s),"qhat",2*(s==2).sum()/(2*(s==2).sum()+(s!=2).sum()),"reads zero on missing side",(Rr[s==0]).max(),(L[s==1]).max(),"min reads",L[s!=1].min(),Rr[s!=0].min())
lo=[0,1,2,3,4,6,10,20,50];hi=[0,1,2,3,5,9,19,49,10**7];bi=lambda x:np.digitize(x,lo)-1
L2=np.where(s==1,0,L);R2=np.where(s==0,0,Rr);O=np.zeros((9,9));np.add.at(O,(bi(L2),bi(R2)),1);O=(O+O.T)/2;msk=np.ones((9,9),bool);msk[0,0]=False;N=O.sum()
def ev(x,K,per,fc):
    mu=np.exp(np.clip(x[:K],-9,8));w=np.r_[0,x[K:2*K-1]];w=np.exp(w-w.max());w/=w.sum();rr=np.exp(np.clip(x[2*K-1:2*K-1+(K if per else 1)],-5,5));rr=np.broadcast_to(rr,K)
    p=rr/(rr+mu);P=np.array([nbinom.cdf(h,rr,p)-(nbinom.cdf(l-1,rr,p) if l else 0) for l,h in zip(lo,hi)])   # 9xK
    J=np.einsum("ik,jk,k->ij",P,P,w);qk=1-P[0]
    phi=expit(x[-1]) if fc else 0.          # fraction of single-border calls that are false: extra mass, count shape = 1st component
    T=J*msk
    if fc:
        sgl=T[0].sum();c=P[1:,0]/P[1:,0].sum();T=T.copy();T[0,1:]+=phi/(1-phi)*sgl*c;T[1:,0]+=phi/(1-phi)*sgl*c
    return T/T.sum(),(w*qk**3).sum()/(w*qk**2).sum(),(w*qk*qk).sum()/(w*qk).sum(),phi
sat=np.sum(O[msk]*np.log(np.maximum(O[msk],.5)/N))
for K,per,fc in((2,0,0),(3,0,0),(4,0,0),(3,1,0),(4,1,0),(3,0,1),(3,1,1)):
    best=None
    for t in range(6):
        g=np.random.default_rng(t);x0=np.r_[np.sort(g.normal(0,2,K)),g.normal(-1,1,K-1),g.normal(0,.5,K if per else 1),([-2] if fc else [])]
        o=minimize(lambda x:-np.sum(O[msk]*np.log(np.maximum(ev(x,K,per,fc)[0][msk],1e-300)))/N,x0,method="L-BFGS-B",options=dict(maxiter=400))
        if best is None or o.fun<best.fun:best=o
    T,qc,qh,phi=ev(best.x,K,per,fc);c=2*T[1:,1:].sum();print("joint NB K",K,"perdisp",per,"false",fc,"G2/N",round(2*(best.fun+sat/N),5),"qC %.3f fitted true-qhat %.3f total qhat %.3f false frac %.3f"%(qc,qh,c/(c+T[0].sum()+T[:,0].sum()),phi),flush=True)
