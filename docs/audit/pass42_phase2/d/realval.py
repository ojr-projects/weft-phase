import sys,time; sys.path.insert(0,"/tmp/claude-1000/s/540458332330/scratchpad/audit42d/new")
from investigations.tree_of_life import exp_a_order4_runner as r
pipe=r.pipe
def refuse(*a,**k): raise SystemExit("OUTCOME FIT REFUSED BY AUDITOR")
for n in("fit_order4_cv_and_scores_batch","evaluate_border_recovery_gate","_fit_multinomial_with_block_influence","evaluate_order4_gates"): setattr(pipe,n,refuse)
t=time.time(); ds=r.load_order4_dataset(verbose=False); g,pi=pipe.build_order4_projectors(mask_radii=r.CANONICAL_MASKS); ch=[ds.chrom_names[int(c)] for c in ds.union_tile_chrom_idx]
P=ds.primary_tile_indices_in_union
u=r.VectorizedPackedTileSource(ds.union_tile_seq_packed,ds.union_tile_e4_mask,ds.pwm_pm15,ds.union_tile_block_idx,pi,tile_imm31_mask=ds.union_tile_imm31_mask,d3mer_147_cache=ds.union_tile_d3mer_cache,tile_chroms=ch)
p=r.VectorizedPackedTileSource(ds.union_tile_seq_packed[P],ds.union_tile_e4_mask[P],ds.pwm_pm15,ds.primary_tile_block_idx,pi,tile_imm31_mask=ds.union_tile_imm31_mask[P],d3mer_147_cache=ds.union_tile_d3mer_cache[P],tile_chroms=[ch[i] for i in P])
v=r._validate_inputs_via_pipeline(p,u,ds,masks=r.CANONICAL_MASKS,n_boot=2000,expected_counts=r.CANONICAL_REAL_EXPECTED_COUNTS,expected_n_plants=17,require_real_defaults=True)
print(v); print(ds.loader_diagnostics["observed_counts"],ds.loader_diagnostics["left_only_outer_tile_frac"],ds.loader_diagnostics["left_only_outer_event_frac"]); print("s",time.time()-t,"RSS",r._rss_gb_decimal())
code,inp=r.compute_code_and_input_hashes(); print(len(code),len(inp))
