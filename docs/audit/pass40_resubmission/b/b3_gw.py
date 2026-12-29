# Own check of the genome-wide mask. FASTA only (all contigs, as authorised). Tests only DEV query 31-mers;
# nothing about non-DEV contigs is kept beyond a hit count per DEV query. Hash-free sorted lookup, own encoder.
import gzip, numpy as np, time
D='/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/'; O=D+'dev_opportunity_v2/'
FN=D+'GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz'
acc={}
for l in open(D+'GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt'):
    p=l.split('\t')
    if not l.startswith('#') and p[1]=='assembled-molecule': acc[p[4]]=p[0]
DEV=('chr1','chr4','chr7','chr10'); rng=np.random.default_rng(4040); want={}
for c in DEV:
    z=np.load(O+f'dev_eligibility_{c}.npz'); n=int(z['chr_len']); e=np.unpackbits(z['elig_e4_packed'])[:n]; ei=np.unpackbits(z['elig_e4_imm31_packed'])[:n]
    mm=z['tile_m_e4']; md=z['tile_m_e4_dev_only']
    on=rng.choice(np.flatnonzero(e),1500,replace=False)
    lost=np.flatnonzero(md>mm); t=rng.choice(lost,400,replace=False); near=t*500+rng.integers(0,500,400)   # tiles where gw removed something
    any_=rng.integers(200,n-200,400)
    pos=np.unique(np.r_[on,near,any_]); want[c]=(pos,e[pos].astype(bool),ei[pos].astype(bool)); del e,ei
L=np.full(256,4,np.uint8)
for i,(a,b) in enumerate(zip(b'ACGT',b'acgt')): L[a]=L[b]=i
def enc(x):
    m=len(x)-30; y=(x&3).astype(np.uint64); F=y.copy(); R=(3-(x&3)).astype(np.uint64); w=1; 
    # doubling for lengths 2,4,8,16 then 31 = 16+15 overlap
    for w in (1,2,4,8):
        F=(F[:-w]<<np.uint64(2*w))|F[w:]; R=(R[w:]<<np.uint64(2*w))|R[:-w]
    f=(F[:m]<<np.uint64(30))|(F[15:15+m]&np.uint64(2**30-1)); r=((R[15:15+m]>>np.uint64(2))<<np.uint64(32))|R[:m]
    b=np.r_[0,np.cumsum(x==4)]; return np.minimum(f,r),(b[31:]-b[:-31])==0
def naive(s):
    m={'A':0,'C':1,'G':2,'T':3}; f=0; r=0
    for ch in s: f=f*4+m[ch]
    for ch in reversed(s): r=r*4+3-m[ch]
    return min(f,r)
s=''.join(rng.choice(list('ACGT'),200)); k,_=enc(L[np.frombuffer(s.encode(),np.uint8)]); assert [int(a) for a in k]==[naive(s[i:i+31]) for i in range(170)]; print('encoder ok')
seq={}; cur=None
def contigs():
    name=None; buf=bytearray()
    with gzip.open(FN,'rb') as f:
        for l in f:
            if l[:1]==b'>':
                if name is not None: yield name,buf
                a=l[1:].split()[0].decode(); name=acc.get(a,a); buf=bytearray()
            else:
                buf+=l.rstrip()
        yield name,buf
rec=[]; t0=time.time()
for nm,b in contigs():             # pass 1: DEV sequence at sampled positions only
    if nm not in want: continue
    a=np.frombuffer(b,np.uint8); pos,e,ei=want[nm]
    for p,x,y in zip(pos,e,ei):
        w=a[p-73:p+74]; cd=L[w]
        if len(w)<147: continue
        rec.append((cd.copy(),int((w>=97).sum()),bool(x),bool(y)))
    del a
Q=[]; info=[]
for cd,sf,x,y in rec:
    if (cd==4).any(): info.append((None,x,y)); continue
    kl,_=enc(cd[19:69]); kr,_=enc(cd[78:128]); Q+= [kl,kr]
    s=lambda u:len({tuple(u[i:i+3]) for i in range(29)}); st=cd.tobytes()
    hp=any(bytes([q])*10 in cd[19:69].tobytes() or bytes([q])*10 in cd[78:128].tobytes() for q in range(4))
    info.append(((kl,kr,sf<=29,(not hp) and s(cd[38:69])>=10 and s(cd[78:109])>=10),x,y))
T=np.unique(np.concatenate(Q)); cd_=np.zeros(len(T),np.int64); cn=np.zeros(len(T),np.int64); nc=0; bpN=0
for nm,b in contigs():
    nc+=1; tgt=cd_ if nm in want else cn
    if nm not in want: bpN+=len(b)
    a=np.frombuffer(b,np.uint8)
    for s in range(0,max(1,len(a)-30),4_000_000):
        x=L[a[s:s+4_000_030]]
        if len(x)<31: continue
        k,v=enc(x); k=k[v]; i=np.searchsorted(T,k); i[i==len(T)]=0; h=T[i]==k; tgt+=np.bincount(i[h],minlength=len(T))
    del a
print('contigs',nc,'non-DEV bp',bpN,'queries',len(T),'sec %.0f'%(time.time()-t0)); g=cd_+cn; bad=badi=0; tab={}
for q,x,y in info:
    if q is None: r=ri=rd=False
    else:
        kl,kr,so,co=q; il,ir=np.searchsorted(T,kl),np.searchsorted(T,kr)
        r=bool((g[il]==1).any() and (g[ir]==1).any() and so and co); rd=bool((cd_[il]==1).any() and (cd_[ir]==1).any() and so and co)
        ri=bool(g[il[-1]]==1 and g[ir[0]]==1 and so and co)
    bad+=r!=x; badi+=ri!=y; tab[(rd,r)]=tab.get((rd,r),0)+1
print('positions',len(info),'mismatch E4_gw',bad,'E4_imm31',badi,'(DEV-unique, genome-unique):',tab)
