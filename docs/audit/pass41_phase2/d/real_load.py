# blind: loads real inputs, validates, saves tiles + per-tile stratum counts only (no positions, no fit)
import sys,time,numpy as np,json,resource
sys.path.insert(0,"/home/oliver/code/weft-phase")
from investigations.tree_of_life import exp_a_order4_runner as r
pipe=r.pipe
t=time.time(); ds=r.load_order4_dataset(verbose=True); print("load_s",time.time()-t)
d=ds.loader_diagnostics; print(json.dumps({k:v for k,v in d.items() if k not in("plant_event_counts_primary",)},indent=1)); print("plants>0",sum(v>0 for v in d["plant_event_counts_primary"].values()))
print({k:(v["n_events"],v["n_tiles"],v["sum_weights"]) for k,v in ds.endpoint_metadata.items()})
print("bio idx",ds.border_bio_idx.min(),ds.border_bio_idx.max(),ds.bio_tissue_idx.shape,ds.tissue_names)
grid,pi=pipe.build_order4_projectors(mask_radii=r.CANONICAL_MASKS)
utc=[ds.chrom_names[int(c)] for c in ds.union_tile_chrom_idx]; P=ds.primary_tile_indices_in_union
us=r.VectorizedPackedTileSource(ds.union_tile_seq_packed,ds.union_tile_e4_mask,ds.pwm_pm15,ds.union_tile_block_idx,pi,tile_imm31_mask=ds.union_tile_imm31_mask,d3mer_147_cache=ds.union_tile_d3mer_cache,tile_chroms=utc)
ps=r.VectorizedPackedTileSource(ds.union_tile_seq_packed[P],ds.union_tile_e4_mask[P],ds.pwm_pm15,ds.primary_tile_block_idx,pi,tile_imm31_mask=ds.union_tile_imm31_mask[P],d3mer_147_cache=ds.union_tile_d3mer_cache[P],tile_chroms=[utc[i] for i in P])
v=r._validate_inputs_via_pipeline(ps,us,ds,masks=r.CANONICAL_MASKS,n_boot=2000,expected_counts=r.CANONICAL_REAL_EXPECTED_COUNTS,expected_n_plants=17,require_real_defaults=True); print("VALIDATED",json.dumps(v))
n=ds.union_tile_keys.size
cnt=lambda e:np.bincount(e.tile_idx,minlength=n)
bb=((ds.border_flags_bitmask&32)==0)&((ds.border_flags_bitmask&128)!=0); tot=ds.border_left_reads+ds.border_right_reads
for nm,lo,hi in r.READ_DEPTH_BINS:
    m=bb&(tot>=lo)&(tot<=(hi or 10**9)); print(nm,[int((m&(ds.border_stratum_code==s)).sum()) for s in(0,1,2)])
ti=np.where(ds.border_bio_idx>=0,ds.bio_tissue_idx[np.maximum(ds.border_bio_idx,0)],-1)
for i,nm in enumerate(ds.tissue_names): print(nm,[int((bb&(ti==i)&(ds.border_stratum_code==s)).sum()) for s in(0,1,2)])
print("bb rows no tissue",int((bb&(ti<0)).sum()))
np.savez("tiles.npz",seq=ds.union_tile_seq_packed,e4=ds.union_tile_e4_mask,imm=ds.union_tile_imm31_mask,d3=ds.union_tile_d3mer_cache,ublk=ds.union_uniq_blocks,tblk=ds.union_tile_block_idx,pwm=ds.pwm_pm15,P=P,cL=cnt(ds.left_only_union),cR=cnt(ds.right_only_union),cC=cnt(ds.concordant_union))
print("cands union",int(us.tile_sizes.sum()),"prim",int(ps.tile_sizes.sum()),"maxrss GB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
