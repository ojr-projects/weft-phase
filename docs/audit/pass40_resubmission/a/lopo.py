import numpy as np
from investigations.tree_of_life.choice_lab.clustered_cv import *
from investigations.tree_of_life.choice_lab.likelihood import *
import investigations.tree_of_life.choice_lab.clustered_cv as V
rng=np.random.default_rng(3)
S,m=360,8; z=rng.normal(size=S*m); eta=1.0*z; y=np.zeros(S*m,int); p=np.arange(S)%24
for s in range(S):
    if p[s]<6: y[s*m+np.argmax(eta[s*m:s*m+m]+rng.gumbel(size=m))]=1
    else: y[s*m:s*m+m]=1     # k==m: uninformative
ds=build_choice_dataset(y,[m]*S)
r=run_leave_one_plant_out_stability(ds,rng.normal(size=(S*m,1)),z[:,None],[f"P{i:02d}" for i in p])
print("LOPO: plants",len(r.plant_labels),"with events",int((r.per_plant_events>0).sum()),"events",r.per_plant_events.tolist())
print("fraction positive",r.fraction_plants_positive,"over informative only",np.mean(r.per_plant_delta_ll_per_event[r.per_plant_events>0]>0),"min",r.min_plant_delta_ll_per_event,"median",r.median_plant_delta_ll_per_event, "median informative",np.median(r.per_plant_delta_ll_per_event[r.per_plant_events>0]))
# specificity mask without passing k==m info: k_per_set (raw) and no mask
b=np.arange(S)//3; g=rng.normal(.1,.2,S)*(p<6); kraw=ds.set_k()
for nm,k in(("raw k_per_set, no mask",kraw),("informative k",np.where(p<6,1,0))):
    for f,c in(("paired",lambda:paired_oof_two_way_inference(g,k,p,b).sandwich.n_plants),("spec",lambda:simultaneous_specificity_test(g,{0:g*0},k,b,plant_ids=p).n_plants)):
        try: print(nm,f,"accepted population n_plants",c())
        except ValueError as e: print(nm,f,"refused:",str(e)[:80])
# sandwich / sign flip direct
x=np.where(p<6,g,0); s=two_way_sandwich_covariance(x,p,b); print("sandwich direct, no mask, 18 plants all-zero: n_plants",s.n_plants,"warning",s.panel_restricted_warning)
f=independent_cluster_sign_flip_test(x,p); print("sign flip direct: n_clusters",f.n_clusters,"exact",f.exact_enumeration,"floor",f.p_value_floor,"p",f.p_value, "| informative only:",independent_cluster_sign_flip_test(x[p<6],p[p<6]).p_value)
# tiny-weight plants: 20 plants, 14 with a single set
w=np.r_[np.repeat(np.arange(6),100),np.arange(6,20)]; n=w.size
q=simultaneous_specificity_test(rng.normal(.1,.2,n),{0:np.zeros(n)},np.ones(n),np.arange(n)//2,plant_ids=w); print("14 of 20 plants have one event each: accepted n_plants",q.n_plants,q.verdict, "Kish plants",n**2/ (np.bincount(w)**2).sum())
# permuted plants alter bounds; panel mode wording
g2=rng.normal(.1,.2,340); pp=np.arange(340)%17
for kw in(dict(plant_ids=pp),dict()):
    q=simultaneous_specificity_test(g2,{0:np.zeros(340)},np.ones(340),np.arange(340)//2,mode="panel_restricted",**kw); print(q.inference_scope,q.verdict,q.n_plants,q.panel_restricted_warning,"plant bounds",q.lower_bound_studentized_plant,q.lower_bound_cgm_margin)
q=simultaneous_specificity_test(rng.normal(.1,.2,480),{0:np.zeros(480)},np.ones(480),np.arange(480)//2,plant_ids=np.arange(480)%24,mode="panel_restricted"); print("24 plants, panel mode:",q.verdict,"warning:",q.panel_restricted_warning)
try: simultaneous_specificity_test(g2,{0:np.zeros(340)},np.ones(340),np.arange(340)//2,plant_ids=pp)
except ValueError as e: print("17 plants population refused")
q=paired_oof_two_way_inference(g2,np.ones(340),pp,np.arange(340)//2,mode="panel_restricted"); print("paired OOF panel: fields",[a for a in q.__dataclass_fields__],"warning:",q.sandwich.panel_restricted_warning)
# paired OOF harmful, identical, scale
x=rng.normal(-.5,1,400); q=paired_oof_two_way_inference(x,np.ones(400),np.arange(400)%24,np.arange(400)//4); print("harmful:",q.delta_ll_per_event,q.block_sign_flip.p_value,q.block_sign_flip.two_sided,q.block_sign_flip.observed_sign,q.plant_sign_flip.observed_sign)
r=independent_cluster_sign_flip_test(np.ones(10),list(range(10))); print("identical p",r.p_value,"floor",r.p_value_floor)
v=rng.normal(.3,1,10); print("scale:",[independent_cluster_sign_flip_test(v*s,list(range(10))).p_value for s in(1,1e-6,1e-10,1e-150,1e6)])
V2=np.c_[v,rng.normal(size=10)]; print("2-D scale:",[independent_cluster_sign_flip_test(V2*s,list(range(10))).p_value for s in(1,1e-10)])
# fold guards: what is unverified when metadata omitted
bb=np.repeat(np.arange(40),5); S=200; z=rng.normal(size=S*m); y=np.zeros(S*m,int)
for s in range(S): y[s*m+rng.integers(m)]=1
D=build_choice_dataset(y,[m]*S,plant_ids=list(range(S)),block_ids=list(bb)); idx=rng.permutation(S)
lf=[CVFold(i,'r',np.sort(np.setdiff1d(idx,idx[i::5])),np.sort(idx[i::5]),0) for i in range(5)]
X=rng.normal(size=(S*m,1)); P=rng.normal(size=(S*m,3)); kw=dict(l2_nuisance_grid=(.1,),l2_pos_grid=(5.,))
for nm,k in(("block_ids only on dataset, nothing passed",{}),("block_ids passed",dict(block_ids=list(bb))),("contigs+coords passed, no blocks",dict(contigs=['c']*S,coords=bb*1e6+np.arange(S))),("coords without contigs",dict(coords=np.arange(S)*10.))):
    try: run_three_model_cv(D,X,z[:,None],P,lf,**kw,**k); print("leaky folds ACCEPTED:",nm)
    except ValueError as e: print("rejected:",nm,"|",str(e)[:70])
