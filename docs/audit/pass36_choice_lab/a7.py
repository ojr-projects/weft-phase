import sys; src=open('a5b.py').read().split("S=int(")[0]; sys.argv=['',sys.argv[1],sys.argv[2],sys.argv[3]]
exec(src)
# target (0) and rival (1) equally predictive on average; plants differ in which works better => true population margin 0
def two(S,G,tau,mean,m=15):
    B=S//5; b=np.repeat(np.arange(B),5); p=rng.integers(0,G,S); a=mean+rng.normal(0,tau,G); c=mean+rng.normal(0,tau,G)
    Z=rng.normal(size=(2,S,m)); o=np.argmax(a[p][:,None]*Z[0]+c[p][:,None]*Z[1]+rng.gumbel(size=(S,m)),1); fd=b*5//B; g=np.zeros((2,S))
    for j in range(2):
        for f in range(5):
            v=fd==f; g[j,v]=ll(fit(Z[j][~v],o[~v]),Z[j][v],o[v])+np.log(m)
    return g,p,b
G=24;S=10000;tau=float(sys.argv[3]);R=300;h=np.zeros(3)
for r in range(R):
    g,p,b=two(S,G,tau,.15); k=np.ones(S); t=T(g[0],{1:g[1]},k,b,plant_ids=p,n_boot=400,seed=r); q=Q(g[0]-g[1],k,p,b,n_resamples=100,seed=r)
    h+=[t.lower_bound_studentized>0,t.passes_specificity,q.signed_region_2way.direction==1]
print("equal mean slope .15, plant sd",tau,"P(LBstud>0),P(specific) nominal .05; P(two-way CGM margin>0) nominal .025",(h/R).round(3),flush=True)
