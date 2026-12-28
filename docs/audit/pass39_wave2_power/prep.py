from common import *
t=time.time();s,e,tid=tiles();print(s.shape,e.sum(1).mean(),np.percentile(e.sum(1),[10,50,90]),time.time()-t)
k=burdens(len(s),np.random.default_rng(2));print("events",k.sum(),"mean",k.mean())
