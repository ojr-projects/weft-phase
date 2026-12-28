import numpy as np, itertools
from decimal import Decimal
from investigations.tree_of_life.choice_lab import likelihood as K
rng=np.random.default_rng(2)
mx=[0,0,0];n=0
for m in range(2,12):
  for k in range(1,m):
    for sd in (.5,3.,15.):
      eta=rng.normal(0,sd,m); y=np.zeros(m,int); y[rng.choice(m,k,replace=False)]=1
      S=np.array([[i in c for i in range(m)] for c in itertools.combinations(range(m),k)],float)
      lw=S@eta; M=lw.max(); p=np.exp(lw-M); Z=p.sum(); p/=Z; pi=p@S; cov=(S-pi).T@((S-pi)*p[:,None])
      ll=y@eta-M-np.log(Z); st=K.conditional_bernoulli_state(eta,y); X=rng.normal(size=(m,3))
      mx=[max(mx[0],abs(st.loglik-ll)),max(mx[1],abs(st.pi-pi).max()),max(mx[2],abs(st.w_matvec(X)-cov@X).max())]; n+=1
print("brute force n",n,"max err ll,pi,WZ",mx)
# expected hits is linear score: improper
from investigations.tree_of_life.choice_lab import clustered_cv as V
p=np.array([.4,.3,.2,.1]); e=np.log(p); N=1000
def score(eta):
    tot=0;ll=0
    for j in range(4):
        ds=K.build_choice_dataset(np.eye(4,dtype=int)[j],[4]); tot+=p[j]*V.compute_multisite_hit_counts(ds,eta)[0][0]; ll+=p[j]*K.conditional_bernoulli_state(eta,np.eye(4,dtype=int)[j]).loglik
    return tot,ll
for c in (1,2,4,8): print("inflate true eta x",c,"expected-hit score, LL:",score(c*e))
# separation
rng=np.random.default_rng(3); sizes=[6]*30; X=rng.normal(size=(180,1)); y=np.zeros(180,int)
for s in range(30): y[s*6+np.argmax(X[s*6:s*6+6,0])]=1
f=K.fit_conditional_choice(K.build_choice_dataset(y,sizes),X); print("separated data: converged",f.converged,"coef",f.coef,"rank",f.rank,"ll",f.loglik)
# interaction passed as main accepted
ds=K.build_choice_dataset(rng.multinomial(1,np.ones(6)/6,30).ravel(),sizes); nf=K.fit_conditional_choice(ds,np.zeros((180,0)))
Z=X*np.repeat(np.arange(30)%2,6)[:,None]; r=K.FitNullOnceScanner(nf).scan_frequency(.1,Z); print("interaction feature labelled main accepted, p",r.p_value_model)
# joint harmonic + positional in Model 3 / nuisance undetected
from investigations.tree_of_life.choice_lab.clustered_cv import *
import inspect; print("collinearity_tol used:", inspect.getsource(validate_model3_design).count("collinearity_tol"))
pos=rng.normal(size=(180,8)); h=pos@np.cos(2*np.pi*np.arange(8)/10.3)
print("validate accepts harmonic column inside pos basis, Z exactly in its span:",validate_model3_design(np.c_[pos,h],[1.],Z_target=h))
# score calibration unclustered null and score-vs-LRT
ps=[]; dec=0
for r in range(400):
    X0=rng.normal(size=(1200,2)); Z=.5*X0[:,:1]+rng.normal(size=(1200,1)); eta=X0@[.7,-.5]; y=np.zeros(1200,int)
    for s in range(100):
        g=eta[s*12:s*12+12]+rng.gumbel(size=12); y[s*12+g.argmax()]=1
    ds=K.build_choice_dataset(y,[12]*100); nf=K.fit_conditional_choice(ds,X0); b=K.benchmark_score_vs_refit(K.FitNullOnceScanner(nf),.1,Z); ps.append((b.p_score,b.p_lrt)); 
ps=np.array(ps); print("score null size .05/.025",(ps<.05).mean(0),(ps<.025).mean(0),"decision disagreements at .025:",((ps[:,0]<.025)!=(ps[:,1]<.025)).sum())
