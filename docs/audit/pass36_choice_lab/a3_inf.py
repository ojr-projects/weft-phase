import numpy as np, sys
from investigations.tree_of_life.choice_lab.clustered_cv import *
from scipy.stats import f as F
rng=np.random.default_rng(5)
# 1 plants ignored by specificity
B=200
def panel(G,B,tau_p,tau_b,sd,mu,rng,per=2):
    # per sets per block, random plants
    b=np.repeat(np.arange(B),per); p=rng.integers(0,G,B*per)
    p[:G]=np.arange(G)
    x=mu+rng.normal(0,tau_p,G)[p]+rng.normal(0,tau_b,B)[b]+rng.normal(0,sd,B*per)
    return x,p,b
x,p,b=panel(24,B,.3,.1,1,.3,rng); riv={i:rng.normal(0,.2,x.size) for i in range(3)}; k=np.ones(x.size)
a=simultaneous_specificity_test(x,riv,k,b,plant_ids=p,seed=1); c=simultaneous_specificity_test(x,riv,k,b,plant_ids=rng.permutation(p),seed=1)
print("specificity unchanged by permuting plants:",a.lower_bound_studentized==c.lower_bound_studentized,a.verdict)
def rate(G,B,tau,R=1000,mode="population",mu=0.):
    spec=pct=tci=cgm=plt=blk=0
    for r in range(R):
        x,p,b=panel(G,B,tau,.0,1,mu,rng); k=np.ones(x.size)
        # rival with zero gain, target gain true mean 0: boundary null for both claims
        s=simultaneous_specificity_test(x,{0:np.zeros(x.size)},k,b,plant_ids=p,mode=mode,n_boot=400,seed=r)
        spec+=s.passes_specificity; tci+=s.target_gain_ci_two_sided[0]>0
        q=paired_oof_two_way_inference(x,k,p,b,mode=mode,n_resamples=200,seed=r)
        cgm+=q.signed_region_2way.direction==1.0; plt+=(q.plant_sign_flip.p_value<=.05)and q.delta_ll_per_event>0; blk+=(q.block_sign_flip.p_value<=.05)and q.delta_ll_per_event>0
    return [round(v/R,3) for v in (spec,tci,cgm,plt,blk)]
print("false positive rate at true gain 0 (nominal .025 each): [specific, target block-CI>0, CGM dir+, plant flip+, block flip+]")
for G,B,t in((24,400,0.),(24,400,.1),(24,400,.2),(24,400,.4),(24,2000,.1),(24,2000,.2)):
    print("G",G,"B",B,"plant sd/set sd",t,rate(G,B,t,R=400 if B<1000 else 200),flush=True)
print("G=17 panel_restricted",rate(17,400,.2,400,"panel_restricted"))
# group count policy counts uninformative plants
x,p,b=panel(24,100,0,.0,1,.3,rng); mask=p<6
q=paired_oof_two_way_inference(x,np.ones(x.size),p,b,informative_mask=mask); print("6 informative plants of 24: accepted, n_plants",q.sandwich.n_plants,"warning",q.sandwich.panel_restricted_warning,"plant flip floor/p",q.plant_sign_flip.p_value_floor,q.plant_sign_flip.p_value, q.plant_sign_flip.exact_enumeration)
def r2(R=2000):
    h=0;h2=0
    for r in range(R):
        x,p,b=panel(24,200,.3,0,1,0.,rng); m=p<4
        s=two_way_sandwich_covariance((np.where(m,x,0)-np.where(m,x,0).sum()/m.sum()*m)/m.sum(),p,b,center=False)
        th=x[m].mean(); h+=joint_signed_confidence_region(th,s.V_2way_raw,df=min(s.n_plants,s.n_blocks)-1).direction is not None
        g=4; s=two_way_sandwich_covariance((x[m]-th)/m.sum(),p[m],b[m],mode="panel_restricted",center=False)
        h2+=joint_signed_confidence_region(th,s.V_2way_raw,df=3).direction is not None
    return h/R,h2/R
print("two-sided 5% test, 4 informative plants hidden among 24: size, vs counted correctly",r2())
# negative gain: small two-sided p
x=rng.normal(-.5,1,400); q=paired_oof_two_way_inference(x,np.ones(400),np.arange(400)%24,np.arange(400)//4); print("harmful model: delta",q.delta_ll_per_event,"block p",q.block_sign_flip.p_value,"plant p",q.plant_sign_flip.p_value)
# identical clusters
r=independent_cluster_sign_flip_test(np.ones(10),list(range(10))); print("identical cluster sums exact p",r.p_value,"floor",r.p_value_floor)
v=rng.normal(.3,1,10); print("scale dependence p: ",[independent_cluster_sign_flip_test(v*s,list(range(10))).p_value for s in (1,1e-6,1e-9,1e-10)])
# sign flip exact brute
import itertools
def st(u): 
    n=len(u); t=u.sum(); c=u-u.mean(); return t*t/(n/(n-1)*(c@c))
o=st(v); print("exact brute",np.mean([st(v*np.array(s))>=o-1e-12 for s in itertools.product([1,-1],repeat=10)]),independent_cluster_sign_flip_test(v,list(range(10))).p_value)
# joint region arc vs brute
mxe=0
for _ in range(200):
    A=rng.normal(size=(2,2)); cov=A@A.T+.05*np.eye(2); th=rng.normal(size=2)*6
    r=joint_signed_confidence_region(th,cov,df=20)
    crit=2*20/19*F.ppf(.95,2,19); 
    assert r.contains_zero==(th@np.linalg.solve(cov,th)<=crit)
    if r.contains_zero: continue
    a=np.linspace(0,2*np.pi,200001); L=np.linalg.cholesky(cov); E=th[:,None]+np.sqrt(crit)*L@np.array([np.cos(a),np.sin(a)])
    d=np.degrees(np.arctan2(E[1],E[0]))-r.direction_deg; d=(d+180)%360-180
    lo=(r.phase_ci_deg[0]-r.direction_deg+180)%360-180; hi=(r.phase_ci_deg[1]-r.direction_deg+180)%360-180
    mxe=max(mxe,abs(d.min()-lo),abs(d.max()-hi))
print("arc max err deg",mxe)
# sandwich brute
x,p,b=panel(24,60,.3,.3,1,0,rng); X=np.c_[x,x**2]; s=two_way_sandwich_covariance(X,p,b,center=False)
same=lambda a:(a[:,None]==a[None]).astype(float)
nc=len(set(zip(p,b))); V=24/23*X.T@same(p)@X+60/59*X.T@same(b)@X-nc/(nc-1)*X.T@(same(p)*same(b))@X
print("CGM brute diff",abs(V-s.V_2way_raw).max())
