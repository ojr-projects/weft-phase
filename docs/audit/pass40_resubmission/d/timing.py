import sys,time,resource,numpy as np,json
import synth as S,e2e; pipe=S.pipe
rng=np.random.default_rng(5); T=300
tiles,seq,e4,imm=S.make_genome(rng,n_blk=75,tpb=1,p_e4=.877); pwm=S.pwm_syn(rng); S.set_sd(seq,e4)   # 438 candidates/tile as in the real design
S.write_files("synfiles",rng,tiles,seq,e4,pwm,a=.1,per_tile=int(3.4/.0645),tag="_time")
prim,(L,R,C),_=S.loader("synfiles",tiles,e4,"_time")
grid,pi=pipe.build_order4_projectors(); key=np.array([c*100000+t//200 for c,t in tiles]); ub,blk=np.unique(key,return_inverse=True)
src=pipe.PackedTileSource(seq,e4,pwm,blk,pi,tile_imm31_mask=imm)
cv=pipe.build_buffered_block_folds(ub,S.CH,np.bincount(blk[prim.tile_idx],minlength=ub.size))
t=time.time(); c=time.process_time()
pipe.run_order4_real_dev(src,prim,L,R,C,cv,[f"P{i:02d}" for i in range(17)],mask_radii=(10,),lock_path="synfiles/scratch_synthetic_lock.json")
w=time.time()-t
print(f"{e4.sum()} candidates, {T} tiles, {prim.tile_idx.size} events: {w:.1f}s wall, {time.process_time()-c:.1f}s cpu; x{44311/T:.0f} tiles x4 masks = {w*44311/T*4/3600:.1f} h wall; RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB")
