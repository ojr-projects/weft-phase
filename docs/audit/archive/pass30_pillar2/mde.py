import sys,pickle,numpy as np; S=sys.argv[1]
rows,al,wgt,one,syno,anc=pickle.load(open(S+'/rows.pkl','rb')); cov=('log1p_fpkm','log10_len','cds_gc3','gene_gc'); zc=2.2414+.8416
rs=[r for r in rows if r['a'] in syno]; y=np.array([r['anc_cls']=='gbM' for r in rs]); X=np.array([[r[v] for v in cov] for r in rs]); X=(X-X.mean(0))/X.std(0); X=np.column_stack([np.ones(len(X)),X,X**2]); b=np.zeros(9)
for _ in range(50): e=1/(1+np.exp(-X@b)); b+=np.linalg.solve(X.T@(X*(e*(1-e))[:,None])+1e-6*np.eye(9),X.T@(y-e))
w=np.where(y,1-e,e); nc=np.array([r['ncds'] for r in rs],float)
for nm,cg,cu,pg,pu,ph in(('all CDS CpG',43.6/57.1,34.7/41.5,.150,.104,(1.56,2.25)),('4D synonymous',20.3/57.1,19.1/41.5,.160,.092,(1.44,1.84))):
    for drop in(.55,1.):
        v=0
        for c,k,ps,f in((y,cg,(pg,pg*drop),ph[0]),(~y,cu,(pu,pu),ph[1])):
            for p in ps: v+=f*(w[c]**2*nc[c]*k).sum()/(w[c]*nc[c]*k).sum()**2/(p*(1-p))
        print(f'plan-rule genes, overlap weights, measured conserved CpGs/rates/overdispersion, {nm}, loss-branch gbM rate x{drop}: MDE80={zc*np.sqrt(v):.3f} (rate ratio {np.exp(zc*np.sqrt(v)):.2f})')
