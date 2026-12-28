# Sequence only (no event data). chr1,4,7,10 only.
import gzip,sys,numpy as np
D='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/'
FN=D+'GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz'
acc={}
for l in open(D+'GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt'):
    p=l.split('\t')
    if not l.startswith('#') and p[1]=='assembled-molecule': acc[p[4]]=p[0]
DEV={'chr1','chr4','chr7','chr10'}; seq={}; cur=None
with gzip.open(FN,'rb') as f:
    for l in f:
        if l[:1]==b'>':
            n=acc.get(l[1:].split()[0].decode()); cur=n if n in DEV else None
            if cur: seq[cur]=bytearray()
        elif cur: seq[cur]+=l.rstrip()
L=np.full(256,4,np.uint8)
for i,(a,b) in enumerate(zip(b'ACGT',b'acgt')): L[a]=L[b]=i
code={}; soft10=None
for c in list(seq):
    a=np.frombuffer(seq[c],np.uint8); code[c]=L[a]
    if c=='chr10': soft10=(a>=97)
    del a; del seq[c]
print({c:len(v) for c,v in code.items()},flush=True)
g=code['chr10']; rng=np.random.default_rng(36)
cb=np.r_[0,np.cumsum(g==4,dtype=np.int64)]; cs=np.r_[0,np.cumsum(soft10,dtype=np.int64)]
pos=np.sort(rng.choice(np.arange(1000,len(g)-1000),600000,replace=False))
ok=((cb[pos+74]-cb[pos-73])==0)&((cs[pos+74]-cs[pos-73])<=29); pos=pos[ok]; print('softmask/N-pass sample',len(pos))
def km(x):
    x64=x.astype(np.uint64); m=len(x)-30; f=np.zeros(m,np.uint64); r=np.zeros(m,np.uint64)
    for o in range(31):
        f=(f<<np.uint64(2))|(x64[o:o+m]&np.uint64(3)); r=(r<<np.uint64(2))|(np.uint64(3)-(x64[30-o:30-o+m]&np.uint64(3)))
    bad=np.r_[0,np.cumsum(x==4)]; return np.minimum(f,r),(bad[31:]-bad[:-31])==0
def at(st):
    w=g[st[:,None]+np.arange(31)].astype(np.uint64); f=np.zeros(len(st),np.uint64); r=f.copy()
    for o in range(31): f=(f<<np.uint64(2))|w[:,o]; r=(r<<np.uint64(2))|(np.uint64(3)-w[:,30-o])
    return np.minimum(f,r)
kl,kr=at(pos-35),at(pos+5); T=np.unique(np.r_[kl,kr]); cnt=np.zeros(len(T),np.int64); mb=0
for c in ('chr10','chr7','chr4','chr1'):
    x=code[c]
    for s in range(0,len(x)-30,4_000_000):
        k,v=km(x[s:s+4_000_030]); k=k[v]; i=np.searchsorted(T,k); i[i==len(T)]=0; h=T[i]==k; cnt+=np.bincount(i[h],minlength=len(T))
    mb+=len(x)/1e6; U=(cnt[np.searchsorted(T,kl)]==1)&(cnt[np.searchsorted(T,kr)]==1)
    print('both flank 31-mers unique against %s cumulative %.0f Mb: %.4f'%(c,mb,U.mean()),flush=True)
# mask efficiency: within-tile correlation of template scores on eligible candidates in random eligible tiles
from scipy.signal.windows import dpss
t=np.arange(146)-72.5; w=dpss(146,1.0,Kmax=1)[0]; w=abs(w)
def F(M):
    k=abs(t)>M+.5 if M>0 else np.ones(146,bool); u=t[k]/72.5
    X=np.c_[np.ones(k.sum()),u,u*u,np.cos(2*np.pi*t[k]/10.3),np.sin(2*np.pi*t[k]/10.3)]; W=w[k]
    B=np.linalg.solve(X.T@(W[:,None]*X),X.T*W); o=np.zeros((2,146)); o[:,k]=B[3:]; return o,k.sum()
z=np.load(D+'dev_opportunity_v2/dev_eligibility_chr10.npz'); E=np.unpackbits(z['elig_e4_packed'])[:len(g)].astype(bool)
ti=np.flatnonzero(z['tile_m_e4']>=100); ti=rng.choice(ti[(ti>0)&(ti<len(z['tile_m_e4'])-2)],8000,replace=False)
Ms=(0,7,8,10,12,15); Fs=[F(M) for M in Ms]; S=np.zeros((2,len(Ms),len(Ms)))
for q in ti:
    a=q*500; x=g[a-73:a+573]; at_=((x==0)|(x==3)).astype(float); gc=((x==1)|(x==2)).astype(float)
    y=at_[:-1]*at_[1:]-gc[:-1]*gc[1:]; e=E[a:a+500]
    for h in (0,1):
        V=np.array([np.convolve(y,f[h][::-1],'valid')[e] for f,_ in Fs]); V-=V.mean(1,keepdims=True); S[h]+=V@V.T/e.sum()
for h,nm in ((0,'cos'),(1,'sin')):
    for i,M in enumerate(Ms): print(nm,'mask',M,'steps',Fs[i][1],'var %.5f'%(S[h,i,i]/len(ti)),'r2 vs mask7 %.4f'%(S[h,1,i]**2/S[h,1,1]/S[h,i,i]),'r2 vs unmasked %.4f'%(S[h,0,i]**2/S[h,0,0]/S[h,i,i]))
