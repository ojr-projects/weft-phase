import gate as G,numpy as np,collections
for sc in (1.2,2.4):
  gm=[];cv=[]; cap=collections.Counter()
  for s in range(40):
    L,R,C=G.draw(np.random.default_rng(900+s),b=np.log(1.05),scale=sc)
    # one fit capped at 12 iterations: enough for quadratic convergence, avoids 40x25 line-search stalls
    for e in (L,R,C):
      f=G.pipe._fit_multinomial_with_block_influence(G.src,e,None,n_blocks=G.ub.size,f0_idx=G.f0,max_iter=12)
      gm.append(f["grad_max"]); cv.append(f["converged"])
  gm=np.array(gm); cv=np.array(cv).reshape(-1,3)
  print("scale",sc,"nonconverged by stratum L,R,C",(~cv).sum(0),"of 40; draws with any failure",(~cv.all(1)).sum(),"grad_max quantiles",np.quantile(gm,[.5,.9,1.]),flush=True)
