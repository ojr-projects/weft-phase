# vector-level calibration/power of the specificity test: S sets, B blocks, G plants, nr rivals
import numpy as np,sys,time
from investigations.tree_of_life.choice_lab.clustered_cv import simultaneous_specificity_test as T
rng=np.random.default_rng(int(sys.argv[1]))
def run(G,tau,mu,nr=3,S=2000,unb=0.,R=300,B=400,where="both"):
    w=(np.arange(G)+1.)**-unb; w/=w.sum(); blk=np.arange(S)%B; k=np.ones(S); h=np.zeros(4); n=0;ref=0
    for r in range(R):
        p=rng.choice(G,S,p=w); p[:G]=np.arange(G)
        ct=rng.normal(0,tau,G) if where in("both","target") else np.zeros(G)
        t=1.+mu+ct[p]+rng.normal(0,1,S)
        rv={j:1.+(rng.normal(0,tau,G)[p] if where in("both","rival") else 0)+rng.normal(0,1,S) for j in range(nr)}
        try: s=T(t,rv,k,blk,plant_ids=p,n_boot=300,seed=r)
        except ValueError: ref+=1; continue
        n+=1
        blkpass=s.lower_bound_percentile_block>0 and s.lower_bound_studentized_block>0
        pl=s.lower_bound_percentile_plant>0 and s.lower_bound_studentized_plant>0
        h+=[s.passes_specificity,blkpass,pl,s.lower_bound_cgm_margin>0]
    return (h/max(n,1)).round(3)
print("columns: population verdict | block only (old/panel) | plant boot | CGM")
if sys.argv[2]=="null":
    for a in [dict(G=20,tau=.2),dict(G=24,tau=0.),dict(G=24,tau=.1),dict(G=24,tau=.2),dict(G=24,tau=.5),dict(G=24,tau=.2,nr=1),dict(G=24,tau=.5,nr=1),dict(G=24,tau=.5,nr=1,where="target"),dict(G=24,tau=.5,nr=1,where="rival"),dict(G=24,tau=.5,nr=1,unb=1.),dict(G=24,tau=.5,nr=1,unb=2.),dict(G=20,tau=.5,nr=1,unb=1.5),dict(G=60,tau=.5,nr=1),dict(G=24,tau=.2,nr=20)]:
        print("NULL",a,run(mu=0,**a),flush=True)
else:
    for tau in (0.,.1,.2):
        for mu in (.1,.15,.2,.3): print("POWER tau",tau,"margin",mu,run(24,tau,mu),flush=True)
