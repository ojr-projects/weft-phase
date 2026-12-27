import sys; S=sys.argv[1]; sys.path[:0]=['.','investigations/rotational_origin']
import numpy as np, re, gzip, collections
import stage2_prep_pillar2_design as D, stage0_opportunity_audit as S0
from concurrent.futures import ThreadPoolExecutor
from phase import cls
B=D.B_DIR; C=D.CACHE_DIR
def fa(p):
    o={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0]; o[n]=[]
        else: o[n].append(l.strip())
    return {k:''.join(v) for k,v in o.items()}
sps=('atha','alyr','bole','esal'); G={s:S0._parse_gff_genes_with_exons(B/f'{s}.genomic.gff.gz') for s in sps}
# gene order among coding genes with CDS; esal used for names/coordinates and PAF only (no base compared)
ids={s:{l[1:].strip() for l in open(C/f'{s}_cds.fa') if l[0]=='>'} for s in sps}; meta={}
for s in sps:
    by=collections.defaultdict(list); meta[s]={}
    for g in ids[s]: by[G[s][g]['chrom']].append((G[s][g]['start'],g))
    for c,l in by.items():
        for r,(_,g) in enumerate(sorted(l)): meta[s][g]={'chrom':c,'gene_rank':r}
with ThreadPoolExecutor(2) as ex:
    r=dict(zip(sps[1:],ex.map(lambda s:(D._run_minimap2_paf(C/f'{s}_cds.fa',C/'atha_cds.fa'),D._run_minimap2_paf(C/'atha_cds.fa',C/f'{s}_cds.fa')),sps[1:])))
al,es=(D._rbh_1to1(*r[s]) for s in('alyr','esal')); sal,ses=(D._filter_syntenic_pairs(m,meta['atha'],meta[s]) for m,s in((al,'alyr'),(es,'esal')))
wgt,one=D._rbh_wgt_up_to_3(r['bole'][1],r['bole'][0]); 
syn={a for i in range(3) for a in D._filter_syntenic_pairs({a:b[i] for a,b in wgt.items() if len(b)>i},meta['atha'],meta['bole'],12)}
syn1=D._filter_syntenic_pairs({a:b[0] for a,b in wgt.items()},meta['atha'],meta['bole'],12); syno=D._filter_syntenic_pairs(one,meta['atha'],meta['bole'],12)
K={}
for s in sps[:3]: Z=np.load(f'{S}/m_{s}.npz'); K[s]=dict(zip(Z['gid'],cls(Z['cnt'],float(Z['pnc']))))
O=sorted(sal&ses&set(wgt)); anc={}
for a in O:
    t={K['atha'].get(a),K['alyr'].get(al[a])}|{K['bole'].get(b) for b in wgt[a]}; anc[a]=t.pop() if len(t)==1 else 'unc'
A=lambda c,q=None:[a for a in O if anc[a]==c and (q is None or a in q)]
print('orthologues',len(O),'| anc gbM/UM:',len(A('gbM')),len(A('UM')),'| top bole copy syntenic:',len(A('gbM',syn1)),len(A('UM',syn1)),'| strict 1:1:',len(A('gbM',one)),len(A('UM',one)),'| strict 1:1 + syntenic (plan rule):',len(A('gbM',syno)),len(A('UM',syno)))
F=D._load_fpkm_map(D.G_DIR/'GSM1942134_A_thaliana_Col_0_fpkm_rep1.tsv.gz'); nm=lambda a:G['atha'][a]['name']; loc=lambda a:a.replace('gene-','')
for c in('gbM','UM'):
    q=A(c); m=[a for a in q if nm(a) not in F]; print(c,'missing FPKM by name',len(m),'of which have an AT locus ID in the table',sum(loc(a) in F for a in m),'| still missing by locus ID',sum(loc(a) not in F for a in q))
fx=fa(C/'atha_cds.fa'); ex=np.array([[np.log1p(F[loc(a)]),nm(a) in F] for a in A('gbM')+A('UM') if loc(a) in F]); print('mean log1p FPKM: kept by script %.2f, dropped by script %.2f'%(ex[ex[:,1]==1,0].mean(),ex[ex[:,1]==0,0].mean()))
raw=S0._load_fasta_gz(B/'atha.genomic.fna.gz'); T=None
# teM tiles are not rebuilt: SMD for that covariate was only 0.12
rows=[]
for c in('gbM','UM'):
    for a in A(c):
        if loc(a) not in F: continue
        g=G['atha'][a]; q=raw[g['chrom']][g['start']:g['end']].upper(); s=fx[a]; cc=q.count('C')/len(q); gg=q.count('G')/len(q)
        rows.append(dict(a=a,anc_cls=c,log1p_fpkm=np.log1p(F[loc(a)]),log10_len=np.log10(g['len']),cds_gc3=sum(x in 'GC' for x in s[2::3])/len(s[2::3]),gene_gc=cc+gg,gene_cpg_oe=q.count('CG')/len(q)/(cc*gg),ncds=s.count('CG')))
import pickle; pickle.dump((rows,al,wgt,one,syno,anc),open(S+'/rows.pkl','wb'))
cov=('log1p_fpkm','log10_len','cds_gc3','gene_gc'); zc=2.2414+.8416
def rep(tag,rs,w,p=(.04,.08,.036,.044)):
    y=np.array([r['anc_cls']=='gbM' for r in rs]); n=np.array([r['ncds'] for r in rs],float); w=np.asarray(w,float); var=0
    for k,(cl,pp) in enumerate(((~y,p[0]),(y,p[1]),(~y,p[2]),(y,p[3]))): var+=(w[cl]**2*n[cl]).sum()/(w[cl]*n[cl]).sum()**2/(pp*(1-pp))
    ess=[w[c].sum()**2/(w[c]**2).sum() for c in(y,~y)]; sm=[]
    for v in cov:
        x=np.array([r[v] for r in rs]); mu=[np.average(x[c],weights=w[c]) for c in(y,~y)]; sm.append((mu[0]-mu[1])/np.sqrt((x[y].var()+x[~y].var())/2))
    print(f'{tag:46s} genes {y.sum()}/{(~y).sum()} effective {ess[0]:.0f}/{ess[1]:.0f} max|SMD|={max(map(abs,sm)):.3f} CDS MDE80={zc*np.sqrt(1.25*var):.3f}')
def ov(rs):
    X=np.array([[r[v] for v in cov] for r in rs]); X=(X-X.mean(0))/X.std(0); X=np.column_stack([np.ones(len(X)),X,X**2]); y=np.array([r['anc_cls']=='gbM' for r in rs],float); b=np.zeros(X.shape[1])
    for _ in range(50): e=1/(1+np.exp(-X@b)); b+=np.linalg.solve(X.T@(X*(e*(1-e))[:,None])+1e-6*np.eye(len(b)),X.T@(y-e))
    e=1/(1+np.exp(-X@b)); print('   propensity AUC %.3f'%((np.argsort(np.argsort(e))[y==1].sum()-y.sum()*(y.sum()-1)/2)/(y.sum()*(1-y).sum()))); return np.where(y==1,1-e,e)
rep('script subset, unweighted',[r for r in rows if nm(r['a']) in F],np.ones(sum(nm(r['a']) in F for r in rows)))
rep('locus-ID fix, unweighted',rows,np.ones(len(rows))); rep('locus-ID fix, overlap-weighted (length, GC3..)',rows,ov(rows))
q=[r for r in rows if r['a'] in syno]; rep('strict 1:1 + syntenic, overlap-weighted',q,ov(q))
for r_ in rows: r_['log10_dist_tem']=0.
for cv in(cov,cov+('gene_cpg_oe',)):
    p,d=D._match_5cov_and_balance(rows,cov_keys=cv); print('1:1 matching after fix',len(cv),'covariates (teM distance omitted):',{k:(v['n_pairs'],v['max_abs_smd']) for k,v in d['caliper_sweep'].items()})
