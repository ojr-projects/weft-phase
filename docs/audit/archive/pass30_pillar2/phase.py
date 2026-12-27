import sys; sys.path[:0]=['.','investigations/rotational_origin']
import numpy as np, gzip, time
import stage0_opportunity_audit as S0, origin_metrics as om
B=S0.EXT_DIR/'brassicaceae_dev'; sp,S=(sys.argv+['',''])[1:3]
O=np.arange(-73,74.); F0=1/10.3
def cls(c,p,mt=.02):
    from scipy.stats import binom
    r=lambda i:np.divide(c[:,2*i],c[:,2*i+1],out=np.zeros(len(c)),where=c[:,2*i+1]>0); pv=lambda i:binom.sf(c[:,2*i]-1,c[:,2*i+1],p)
    cv=c[:,1::2]; r0,r1,r2=r(0),np.where(cv[:,1]>=30,r(1),0),np.where(cv[:,2]>=30,r(2),0)
    te=((pv(1)<1e-4)&(r1>=mt)&(cv[:,1]>=30))|((pv(2)<1e-4)&(r2>=mt)&(cv[:,2]>=30)); o=np.full(len(c),'int',object)
    o[(pv(0)>=.01)&(r0<=.01)]='UM'; o[(pv(0)<1e-4)&(r0>=.05)]='gbM'; o[te]='teM'; o[cv[:,0]<50]='low'; return o
if __name__=="__main__":
    Z=np.load(f'{S}/m_{sp}.npz'); k=cls(Z['cnt'],min(max(float(Z['pnc']),.002),.03)); u,n=np.unique(k,return_counts=True); print(sp,'classes',dict(zip(u,n)))
    G=S0._parse_gff_genes_with_exons(B/f'{sp}.genomic.gff.gz'); ch=np.array([G[g]['chrom'] for g in Z['gid']]); cg=Z['cg']; cg=cg[(k[cg[:,0]]=='gbM')|(k[cg[:,0]]=='UM')]
    if sp=='bole': cg=cg[np.char.startswith(ch,'NC_0277')[cg[:,0]]]  # nine assembled chromosomes
    uc,ci=np.unique(ch,return_inverse=True); cc=ci[cg[:,0]]; od=np.argsort(cc,kind='stable'); IX={uc[cc[q[0]]]:q for q in np.split(od,np.nonzero(np.diff(cc[od]))[0]+1)}
    lv=cg[:,3]/cg[:,4]; hi,lo=lv>=.5,cg[:,3]==0; seq=S0._load_fasta_gz(B/f'{sp}.genomic.fna.gz')
    PER=[F0]+list(1/np.array([7.5,8,8.5,9,9.5,10,10.3,10.6,11,11.5,12,12.5,13,13.5])); MEMO={}
    def allA():  # every CpG, every period, both masks, one pass over the 147 bp windows
        K=[]
        for m in (5,10):
            for f in PER:
                w=np.sin(np.pi*(O+73)/146)**2; w[abs(O)<=m]=0; w/=w.sum(); q=(w*np.exp(2j*np.pi*f*O)); K.append((q-w*q.sum()).real)
        K=np.array(K,np.float32).T; out=np.full((len(cg),K.shape[1]),np.nan,np.float32); o=O.astype(int)
        for c,i in IX.items():
            e=enc[c]
            if len(e)<200000: continue
            lut=np.r_[om.BASE_X_GC[:4],np.nan].astype(np.float32); x=lut[np.minimum(e,4)]
            i=i[(cg[i,1]>=73)&(cg[i,1]<len(e)-73)]
            for j in range(0,len(i),100000): out[i[j:j+100000]]=x[cg[i[j:j+100000],1][:,None]+o]@K
        return {(f,m):out[:,z*len(PER)+q].astype(float) for z,m in enumerate((5,10)) for q,f in enumerate(PER)}
    A=lambda f,m:MEMO[(f,m)]
    enc={c:om.encode_ascii_seq(s) for c,s in seq.items() if c in IX and len(s)>=200000}; [enc.setdefault(c,np.zeros(1,np.uint8)) for c in IX]
    isg=k[cg[:,0]]=='gbM'; MEMO.update(allA())
    def test(a,within):
        ok=np.isfinite(a)&(hi|lo)&(isg if within else True); g=cg[ok,0]; h=hi[ok].astype(float); y=a[ok]; N=k.size
        if within:
            n=np.bincount(g,minlength=N); mh=np.bincount(g,h,N)/np.maximum(n,1); my=np.bincount(g,y,N)/np.maximum(n,1); h=h-mh[g]; y=y-my[g]
        else: h=h-h.mean(); y=y-y.mean()
        b=(h@y)/(h@h); s=np.bincount(g,h*(y-b*h),N); return b,b/(np.sqrt(s@s)/(h@h)),ok.sum()
    for m in(5,10):
        a=A(F0,m); sd=np.nanstd(a)
        for w in(0,1):
            b,z,n=test(a,w); print(f'{sp} mask{m} {"within gbM genes" if w else "all gbM+UM genes, every site"}: delta ReA={b:+.6f} ({b/sd:+.4f} SD) gene-clustered z={z:+.2f} n={n}')
        sc=[(1/f,test(A(f,m),1)[1]) for f in 1/np.array([7.5,8,8.5,9,9.5,10,10.3,10.6,11,11.5,12,12.5,13,13.5])]; print(sp,'mask',m,'within-gene z by period:',' '.join(f'{p:.1f}:{z:+.1f}' for p,z in sc))
    if sp=='atha':
        c='NC_003075.7'; e=enc[c][:1000000]; x=np.where(e<4,om.BASE_X_GC[np.minimum(e,3)],0.).astype(float); ap=[[],[]]; 
        with gzip.open(B/'chodavarapu2010/GSM543295_ArabidopsisMNase1.txt.gz','rt') as fh:
            fh.readline()
            for l in fh:
                q=l.split('\t')
                if q[0]=='4':
                    i=int(q[2])-1
                    if 200<=i<999800: ap[q[1]!='+'].append((i,int(q[3])))
        d=np.concatenate([np.array(ap[0])+[73,0],np.array(ap[1])-[73,0]]); sg=np.r_[np.ones(len(ap[0])),-np.ones(len(ap[1]))]
        o=O.astype(int); idx=d[:,0][:,None]+sg[:,None].astype(int)*o[None]
        M=np.zeros(1000000); V=np.zeros(1000000); s=cg[(ch[cg[:,0]]==c)&isg&(cg[:,1]<1000000)]; M[s[:,1]]=s[:,3]/s[:,4]; V[s[:,1]]=1
        blk=d[:,0]//10000; rng=np.random.default_rng(1)
        def P(val,ok):
            nb=100; num=np.zeros((nb,147)); den=np.zeros((nb,147))
            for j in range(147): w=d[:,1]*ok[idx[:,j]]; num[:,j]=np.bincount(blk,w*val[idx[:,j]],nb); den[:,j]=np.bincount(blk,w,nb)
            return num,den
        for nm,(num,den) in {'GC-AT sequence (what the script computes)':P(x,np.ones(10**6)),'CpG methylation level in gbM genes (not computed by the script)':P(M,V)}.items():
            m5=(abs(O)>5)&(abs(O)<=65)
            def H(r,f): p=num[r].sum(0)/np.maximum(den[r].sum(0),1); t=O[m5]; y=p[m5]; y=y-np.polyval(np.polyfit(t,y,2),t); return (y*np.exp(2j*np.pi*f*t)).mean()
            z=H(np.arange(100),F0); bs=np.array([H(rng.integers(0,100,100),F0) for _ in range(500)]); print(f'chr4 0-1Mb {nm}: Re={z.real:+.5f} 95% [{np.percentile(bs.real,2.5):+.5f},{np.percentile(bs.real,97.5):+.5f}] phase={np.degrees(np.angle(z)):+.0f}; |H| by period',' '.join(f'{p}:{abs(H(np.arange(100),1/p)):.5f}' for p in(8,9,9.5,10,10.3,10.6,11,12,13)))
