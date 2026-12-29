from replay_setup import *
meta,pwm,grid,pi,cv,cache=base();src=C.VectorizedPackedTileSource(cache["tile_seq_packed"],cache["tile_e4_mask"],pwm,meta["tile_block_idx"],pi,tile_imm31_mask=cache["tile_imm31_mask"],d3mer_147_cache=cache["d3mer_147_cache"],include_outer_pm15_comp=True)
t=np.sort(np.random.default_rng(1).choice(44311,600,False));X,sz,st,tl,ix,sw=src.compute_chunk_x_and_sw(t,need_sw=True);p5=src.pwm_pm15;code=src.tile_seq_packed[t]&7
dm=lambda a:a-(np.add.reduceat(a,st)/(sz if a.ndim==1 else sz[:,None]))[tl]
def tl_(offs,f):
    o=np.zeros(len(ix))
    for a in offs:o+=f(a)[code[tl,73+ix+a]]
    return o
O=[o for o in range(-15,16) if abs(o)>10];m=p5[[0,1,2,3,4]].mean(0);m2=p5[[26,27,28,29,30]].mean(0)
F={"published":tl_(O,lambda a:p5[15+a]),"only16-25":tl_([o for o in range(-25,26) if abs(o)>15],lambda a:m if a<0 else m2),"altGC":tl_(O,lambda a:.35*{11:1,12:-1,13:0,14:1,15:-1}[abs(a)]*np.array([-1,1,1,-1,0]))}
Xd=dm(X);z=dm(sw@pi[10]["w_cos_1df"][:,grid.f0_index])
for k,v in F.items():
    v=dm(v);r=lambda A:1-((v-A@np.linalg.lstsq(A,v,rcond=None)[0])**2).sum()/(v**2).sum()
    print(k,"sd %.3f R2 two outer cols %.3f  18 cols %.3f  20 cols %.3f"%(v.std(),r(Xd[:,18:]),r(Xd[:,:18]),r(Xd)))
print("GC-AT logit diff by offset",[(o,round(float(p5[15+o][1:3].mean()-p5[15+o][[0,3]].mean()),3)) for o in range(0,16)])
