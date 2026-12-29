import gate as G,time,numpy as np
for g in (.0,.16,.25):
  for sc in (1.,1.2,4.):
    t=time.time(); L,R,C=G.draw(np.random.default_rng(5),gL=g,gR=g,scale=sc)
    f=G.pipe._fit_multinomial_with_block_influence(G.src,L,None,n_blocks=G.ub.size,f0_idx=G.f0)
    print(g,sc,"n",f["n_events"],"conv",f["converged"],"grad",f["grad_max"],f"{time.time()-t:.1f}s",flush=True)
