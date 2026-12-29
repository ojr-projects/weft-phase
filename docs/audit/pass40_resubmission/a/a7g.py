# a7 generalised: own fits, block CV, choice of G, plant-size imbalance, which slope varies, margin
import sys; src=open('a5b.py').read().split("S=int(")[0]; a=sys.argv[:]; sys.argv=['','24',a[1],'0']
exec(src)
def two(S,G,ta,tc,ma,mc,unb,m=15):
    w=(np.arange(G)+1.)**-unb; w/=w.sum()
    B=S//5; b=np.repeat(np.arange(B),5); p=rng.choice(G,S,p=w); p[:G]=np.arange(G); a=ma+rng.normal(0,ta,G); c=mc+rng.normal(0,tc,G)
    Z=rng.normal(size=(2,S,m)); o=np.argmax(a[p][:,None]*Z[0]+c[p][:,None]*Z[1]+rng.gumbel(size=(S,m)),1); fd=b*5//B; g=np.zeros((2,S))
    for j in range(2):
        for f in range(5):
            v=fd==f; g[j,v]=ll(fit(Z[j][~v],o[~v]),Z[j][v],o[v])+np.log(m)
    return g,p,b
def go(G,ta,tc,ma,mc,unb=0.,S=10000,R=300,mode="population"):
    h=np.zeros(3)
    for r in range(R):
        g,p,b=two(S,G,ta,tc,ma,mc,unb); t=T(g[0],{1:g[1]},np.ones(S),b,plant_ids=p,mode=mode,n_boot=400,seed=r)
        h+=[t.passes_specificity,t.lower_bound_studentized_block>0 and t.lower_bound_percentile_block>0 and t.target_gain_obs>0,(t.lower_bound_cgm_margin or 0)>0]
    print(dict(G=G,sd_target=ta,sd_rival=tc,mean_target=ma,mean_rival=mc,imbalance=unb,mode=mode),"P(specific), P(block margin>0), P(CGM margin>0):",(h/R).round(3),flush=True)
exec(a[2])
