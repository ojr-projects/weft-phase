# expected composition at +-11..+-15 under each truth, relative to tile background; compared with the published blind profile
from lib import *
seq,e4,imm,d3,tid=tiles();n=len(seq);grid,pi=pipe.build_order4_projectors()
src=C.VectorizedPackedTileSource(seq,e4,pwm,np.unique(tid//200,return_inverse=True)[1],pi,tile_imm31_mask=imm,d3mer_147_cache=d3)
K=burdens(n,np.random.default_rng(2));O=[-15,-14,-13,-12,-11,11,12,13,14,15]
names=[("S1",0,0),("S1",.25,0),("S1",.5,0),("E31",1,0),("GC1",0,1),("GC2",0,2),("GC3",0,3)]
g={k:np.zeros(10) for k in names};gb=np.zeros(10);tot=0
for i in range(0,n,1600):
    t=np.arange(i,min(n,i+300));X,sz,st,tl,ix,_=src.compute_chunk_x_and_sw(t);cp=C.compute_chunk_null_components(seq[t],tl,ix,pwm,X[:,16],X[:,14],X[:,15])
    c=seq[t]&7;G=np.stack([((c[tl,73+ix+o]==1)|(c[tl,73+ix+o]==2)) for o in O],1).astype(float);w=K[t][tl]/sz[tl];gb+=w@G;tot+=K[t].sum()
    for k in names:
        q=C.expit(1.25+.65*(cp["recov"]-.35))**2;e=cp["m15"]+cp["m_sh"]+k[1]*cp["m_out"]+k[2]*X[:,11]
        q=q*np.exp(e-np.maximum.reduceat(e,st)[tl]);q/=np.add.reduceat(q,st)[tl];g[k]+=(q*K[t][tl])@G
real=np.array([pwm*0]).size;r={int(x["offset_bp"]):x["C"]+x["G"] for x in mb["per_offset_pm15"]};bgc=bg[1]+bg[2]
rl=lambda a,b:np.log(a/(1-a))-np.log(b/(1-b))
print("published GC logit excess",rl(np.array([r[o] for o in O]),bgc).round(3),rl(np.array([r[o] for o in O]),bgc).mean().round(3))
for k in names:print(k,rl(g[k]/tot,gb/tot).round(3),rl(g[k]/tot,gb/tot).mean().round(3))
