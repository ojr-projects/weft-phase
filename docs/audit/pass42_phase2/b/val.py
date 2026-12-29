# Validate the outer-band estimator on synthetic events drawn at real DEV tile sequences (positions synthetic)
from ctx import *
src,meta,cv,grid,pi=load();PWM[0]=src.pwm_pm15
r=np.random.default_rng(9);NT_=int(os.environ.get("NTILE","2500"));NC=int(os.environ.get("NC","120"))
ub=np.unique(src.tile_block_idx);bl=r.choice(ub,int(NT_/6.5),False);sel=np.flatnonzero(np.isin(src.tile_block_idx,bl));K=np.asarray(meta["tile_k_bb"])[sel]
_,blk=np.unique(src.tile_block_idx[sel],return_inverse=True)
s2=B.NuisanceOnlyTileSource(src.tile_seq_packed[sel],src.tile_e4_mask[sel],src.pwm_pm15,blk,tile_imm31_mask=src.tile_imm31_mask[sel],d3mer_147_cache=src.d3mer_147_cache[sel])
print("tiles",len(sel),"ev",K.sum(),"blocks",blk.max()+1,flush=True)
bc=np.cumsum(meta["bio_weights"]);bc[-1]=1.;M={k:1. for k in B.BAND_FEATURE_NAMES}
T=json.load(open(S+"tails.json"));NM={"ctrl":B._make_outer_tail_fn("ctrl",0.,PWM[0]),"obs":tail("flat",np.array(T["obs_flat"]["b"])),"gc35":B._make_outer_tail_fn("gc_to35",.15,PWM[0])}
def cohorts(nm):
    g=np.random.default_rng(5);ti=[[] for _ in range(NC)];lc=[[] for _ in range(NC)];F=[];P=[]
    ex=np.zeros(4);n=0.;SXt=np.zeros(20)
    for ch in s2.iter_chunks(chunk_tiles=200):
        segs=s2.tile_seq_packed[ch.tile_indices];q=W._compute_tile_border_probs(segs,ch.cand_to_local_tile,ch.cand_local_pos);e=ch.X_chunk@W._GEN_THETA_NUIS+NM[nm](segs,ch.cand_to_local_tile,ch.cand_local_pos,None)
        for li,t in enumerate(ch.tile_indices):
            a=ch.tile_starts[li];m=ch.tile_sizes[li];s=W.simulate_tile_draws_unified(g,NC,int(m),int(K[t]),e[a:a+m],q[0][a:a+m],q[1][a:a+m],W.GEN_SIGMA_HOT,W.GEN_LAMBDA_DIV,bc,meta["bio_plant_idx"])
            for c in np.unique(s[4]):
                j=s[5][s[4]==c];ti[c].append(np.full(j.size,t));lc[c].append(j)
    return [pipe.SparseDrawEvents(np.concatenate(a),np.concatenate(b),np.ones(sum(map(len,a))),None) for a,b in zip(ti,lc)]
def run(a):
    nm,i=a;o=B.evaluate_blind_outer_bands(s2,EV[nm][i],M,mode="synthetic-test",real_dev_events_read=False,n_boot=400,seed=i)["bands"]
    return nm,[[o[k][q] for q in("obs_minus_pred","ci95_low","ci95_high","se_block_boot")] for k in B.BAND_FEATURE_NAMES]
EV={nm:cohorts(nm) for nm in("obs","gc35")};print("sim",{k:np.mean([e.tile_idx.size for e in v]) for k,v in EV.items()},flush=True)
with mp.get_context("fork").Pool(int(os.environ.get("NW","2"))) as p:R_=p.map(run,[(nm,i) for nm in EV for i in range(NC)],chunksize=4)
for nm in EV:
    A=np.array([x for n,x in R_ if n==nm]);mu=A[:,:,0].mean(0)
    print(nm,"mean",mu.round(5),"empirical sd",A[:,:,0].std(0,ddof=1).round(5),"mean boot se",A[:,:,3].mean(0).round(5),"coverage of mean",((A[:,:,1]<=mu)&(A[:,:,2]>=mu)).mean(0).round(3),"n",len(A),"corr",np.corrcoef(A[:,:,0].T).round(2).tolist(),flush=True)
