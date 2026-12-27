# retained species only (atha, alyr, bole). esal never opened here.
import sys; sys.path[:0]=['.','investigations/rotational_origin']
import numpy as np, pandas as pd, pickle, time
import stage0_opportunity_audit as S0
sp=sys.argv[1]; out=sys.argv[2]; assert sp in('atha','alyr','bole')
B=S0.EXT_DIR/'brassicaceae_dev'; t=time.time()
f={'atha':'GSM1942117_A_thaliana','alyr':'GSM1942118_A_lyrata','bole':'GSM1942116_B_oleracea'}[sp]
G=S0._parse_gff_genes_with_exons(B/f'{sp}.genomic.gff.gz')
import gzip
L={};n=None
with gzip.open(B/f'{sp}.genomic.fna.gz','rt') as fh:
    for l in fh:
        if l[0]=='>': n=l[1:].split()[0]; L[n]=0
        else: L[n]+=len(l)-1
al=S0._load_assembly_report_aliases(None if sp=='atha' else B/f'{sp}.assembly_report.txt')
if sp=='atha': al.update({"1":"NC_003070.9","2":"NC_003071.7","3":"NC_003074.8","4":"NC_003075.7","5":"NC_003076.8"})
gid=[];S={}
for c in L:
    l=sorted((g['start'],g['end'],k) for k,g in G.items() if g['chrom']==c)
    if l: S[c]=(np.array([x[0] for x in l]),np.array([x[1] for x in l]),len(gid)); gid+= [x[2] for x in l]
cnt=np.zeros((len(gid),6)); cg=[]; trim=np.zeros(2)
for d in pd.read_csv(B/'gse75071'/f'{f}_allc_total.tsv.gz',sep='\t',usecols=[0,1,2,3,4,5],dtype={'chr':'category','pos':np.int64,'strand':'category','mc_class':'category','mc_count':np.int32,'total':np.int32},chunksize=8_000_000):
    d=d[d.total>0]; cl=d.mc_class.cat.categories; mp=np.array([0 if x.startswith('CG') else 1 if len(x)>2 and x[2]=='G' else 2 for x in cl]); cx=mp[d.mc_class.cat.codes.to_numpy()]
    m=d.mc_count.to_numpy(); T=d.total.to_numpy(); p=d.pos.to_numpy(); st=(d.strand=='+').to_numpy(); q=(cx==2)&(T>=20)&(m<=.05*T); trim+=[m[q].sum(),T[q].sum()]
    for i,c in enumerate(d.chr.cat.categories):
        c=str(c); ch=c if c in L else al.get(c)
        if ch not in S: continue
        k=np.nonzero(d.chr.cat.codes.to_numpy()==i)[0]; pp=L[ch]-p[k] if ch=="NC_027753.1" else p[k]-1; s_=st[k]^(ch=="NC_027753.1")
        a,b,o=S[ch]; j=np.searchsorted(a,pp,side='right')-1; ok=(j>=0)&(T[k]>=3); ok&=pp<b[np.maximum(j,0)]
        for z in(0,1,2):
            w=ok&(cx[k]==z); cnt[:,2*z]+=np.bincount(j[w]+o,m[k][w],len(gid)); cnt[:,2*z+1]+=np.bincount(j[w]+o,T[k][w],len(gid))
        w=ok&(cx[k]==0)&(T[k]>=10); cg.append(np.column_stack([j[w]+o,pp[w],s_[w],m[k][w],T[k][w]]).astype(np.int32))
np.savez(out,gid=np.array(gid),cnt=cnt,cg=np.concatenate(cg),pnc=trim[0]/trim[1]); print(sp,trim[0]/trim[1],len(gid),round(time.time()-t),'s')
