from ctx import *
import sweep
r=json.load(open(S+"ra_f0.0_OR1.05_g0.0.json"));M=pipe.BORDER_GATE_UNEVEN_QC_GRID
def info(r):
    b=np.log([[x["or_L"],x["or_R"],x["or_C"]] for x in r]);q=np.mean([x["q_hat"] for x in r]);d=1-(b[:,0]+b[:,1])/2/b[:,2];m=2*(1-q)*.45/(1+q-1.1)
    return dict(q=round(q,3),M55=round(m,2),single_deficit_mean=round(d.mean(),4),sd=round(d.std(ddof=1),4),limit=round(.5/m,4),z1=round(np.mean([x["z_col1"] for x in r]),2),sdlogC=round(b[:,2].std(ddof=1),5))
print("real ratio",info(r))
J=json.load(open(R+"/results/tol_exp_a_power_waterfall.json"))["waterfall_by_tail"]
for t in J:print(t,info(J[t]["B_target_10p3_OR1p05"]["by_mask"]["pm10"]["per_draw_records"]))
# concordant count in my design versus 150,529: 2,000 tiles, 4 draws
src,meta,cv,grid,pi=load();g=np.random.default_rng(0);bc=np.cumsum(meta["bio_weights"]);bc[-1]=1.;sel=np.zeros(src.n_tiles,bool);sel[g.choice(src.n_tiles,2000,False)]=True
q=1/(1+np.exp(-(np.log(.325/.675)-.355)))
for db,sc in((0.,1.),(-.355,(.325/q)**2)):
    n=k=0
    for ch in src.iter_chunks(chunk_tiles=200,active_tile_mask=sel):
        sg=src.tile_seq_packed[ch.tile_indices];a,b=W._compute_tile_border_probs(sg,ch.cand_to_local_tile,ch.cand_local_pos,b_int=W.GEN_BORDER_INTERCEPT+db);e=ch.X_chunk@W._GEN_THETA_NUIS
        for li,t in enumerate(ch.tile_indices):
            s=slice(ch.tile_starts[li],ch.tile_starts[li]+ch.tile_sizes[li]);K=int(meta["tile_k_bb"][t]);k+=K
            n+=W.simulate_tile_draws_unified(g,4,int(ch.tile_sizes[li]),K,e[s],a[s],b[s],W.GEN_SIGMA_HOT,W.GEN_LAMBDA_DIV,bc,meta["bio_plant_idx"],cohort_scale=sc)[5].size/4
    print("db",db,"simulated concordant / real",round(n/k,3))
