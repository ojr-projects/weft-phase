import numpy as np,time
from investigations.tree_of_life.choice_lab.clustered_cv import *
from investigations.tree_of_life.choice_lab.likelihood import *
rng=np.random.default_rng(7)
def mk(S=200,m=10,beta=0.,G=24,B=50):
    n=S*m; pos=rng.normal(size=(n,8)); w=np.cos(2*np.pi*np.arange(8)/10.3); w-=w.mean(); w/=np.linalg.norm(w)
    z=pos@w; x=np.c_[rng.normal(size=n)+.35*z,rng.normal(size=n)]; eta=x@[.8,-.4]+beta*z
    y=np.zeros(n,int)
    for s in range(S): y[s*m+np.argmax(eta[s*m:s*m+m]+rng.gumbel(size=m))]=1
    b=np.repeat(np.arange(B),S//B); return y,[m]*S,x,z[:,None],pos,b,rng.permutation(np.arange(S)%G)
# leakage: scramble everything in validation + embargoed sets of fold 0
y,sz,x,z,pos,b,p=mk(beta=.4); crd=b*150000.; c=['c']*200
fo=assign_buffered_block_folds(c,crd,list(b),n_folds=5,buffer_bp=2e5)
kw=dict(contigs=c,coords=crd,block_ids=list(b),buffer_bp=2e5,l2_nuisance_grid=(.05,.5,5),l2_pos_grid=(1,10,50))
r=run_three_model_cv(build_choice_dataset(y,sz),x,z,pos,fo,**kw)
out=np.setdiff1d(np.arange(200),fo[0].train_idx); y2=y.copy();x2=x.copy();z2=z.copy();q2=pos.copy()
for s in out:
    sl=slice(s*10,s*10+10); y2[sl]=np.roll(y[sl],3); x2[sl]*=1e3; z2[sl]+=rng.normal(size=(10,1))*50; q2[sl]*=-7
r2=run_three_model_cv(build_choice_dataset(y2,sz),x2,z2,q2,fo,**kw)
print("fold0 beta/l2 identical after scrambling held-out+embargoed:",np.array_equal(r.fold_beta_target_m2[0],r2.fold_beta_target_m2[0]),r.selected_l2_nuisance_per_fold[0]==r2.selected_l2_nuisance_per_fold[0],r.selected_l2_pos_per_fold[0]==r2.selected_l2_pos_per_fold[0],"others changed:",not np.array_equal(r.fold_beta_target_m2[1:],r2.fold_beta_target_m2[1:]))
# leaky folds accepted?
idx=rng.permutation(200); lf=[CVFold(i,'rand',np.sort(np.setdiff1d(idx,idx[i::5])),np.sort(idx[i::5]),0) for i in range(5)]
r3=run_three_model_cv(build_choice_dataset(y,sz),x,z,pos,lf,**kw); print("random folds splitting blocks accepted with contigs/coords/blocks/buffer supplied:",r3.n_folds)
# omit coords: silent inner fallback
import investigations.tree_of_life.choice_lab.clustered_cv as V
o=V.assign_buffered_block_folds; log=[]
V.assign_buffered_block_folds=lambda *a,**k:(log.append(k['buffer_bp']),o(*a,**k))[1]
run_three_model_cv(build_choice_dataset(y,sz),x,z,pos,fo,l2_nuisance_grid=(.05,.5),l2_pos_grid=(1,10)); print("inner fold buffers tried when coords omitted (default 100 kb):",log)
log.clear(); run_three_model_cv(build_choice_dataset(y,sz),x,z,pos,fo,**{**kw,'buffer_bp':4e6}); print("inner buffers, coords given, wide buffer:",log); V.assign_buffered_block_folds=o
# end-to-end null and small-signal
for beta in (0.,.3):
    t=time.time(); R=120; h=np.zeros(4); d=[]
    for i in range(R):
        y,sz,x,z,pos,b,p=mk(beta=beta); crd=b*150000.
        fo=assign_buffered_block_folds(c,crd,list(b),n_folds=5,buffer_bp=1e5)
        r=run_three_model_cv(build_choice_dataset(y,sz),x,z,pos,fo,l2_nuisance_grid=(.1,),l2_pos_grid=(5.,))
        q=paired_oof_two_way_inference(r.oof_delta_ll_m2_vs_m1,r.k_informative_per_set,p,b,n_resamples=400,seed=i); d.append(q.delta_ll_per_event)
        g=q.delta_ll_per_event>0
        h+=[q.signed_region_2way.direction==1,g and q.block_sign_flip.p_value<=.05,g and q.plant_sign_flip.p_value<=.05,q.block_bootstrap.ci_two_sided[0]>0]
    print("beta",beta,"rate declared gain [CGM,block flip,plant flip,block boot]",h/R,"mean dLL",np.mean(d),round(time.time()-t),'s',flush=True)
