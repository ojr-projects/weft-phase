import sys,zlib,re,collections
import numpy as np
D=sys.argv[1]
def gz(p): return zlib.decompressobj(31).decompress(open(p,'rb').read())
def tar0(raw):
    n=raw[:100].split(b'\0')[0].decode(); s=int(raw[124:136].split(b'\0')[0].strip(),8); return n,s,raw[512:512+s]
def fa(b):
    out=[];ls=b.decode().split('\n');
    for l in ls[1:]:
        if l[:1]=='>':break
        out.append(l.strip().upper())
    return ls[0],''.join(out)
h,irg=fa(gz(D+'/irgsp.prefix')); n,s,p=tar0(gz(D+'/chromosome_level.tar.gz.prefix')); h2,ol=fa(p); print(h,len(irg),n,s,h2,len(ol))
n,s,p=tar0(gz(D+'/149genomes_SyRI.vcf.tar.gz.prefix'));print(n,s,len(p))
syn=[];bad=[];mx=0
for l in p.decode('utf8','replace').split('\n')[:-1]:
    if l[:1]=='#' or not l: continue
    c=l.split('\t')
    if len(c)<8 or c[0].lower() not in('chr01','chr1','1'): continue
    pos=int(c[1]);mx=max(mx,pos);e=re.search(r'END=(\d+)',c[7]);e=int(e[1]) if e else pos
    if c[4]=='<SYN>':
        m=re.search(r'ChrB=([^;]+);StartB=(\d+);EndB=(\d+)',c[7]); syn.append((pos,e,m[1],int(m[2]),int(m[3]),c[2]))
    elif c[4] in('<INV>','<TRANS>','<INVTR>','<DUP>','<INVDP>','<HDR>','<NOTAL>'): bad.append((pos,e,c[4]))
n,s,p=tar0(gz(D+'/SVIMasm.vcf.tar.gz.prefix'));print(n,s,len(p))
sv=[]
for l in p.decode('utf8','replace').split('\n')[:-1]:
    if l[:1]=='#' or not l: continue
    c=l.split('\t')
    if len(c)<8 or c[0].lower() not in('chr01','chr1','1'): continue
    r,a=c[3].upper(),c[4].upper()
    if not re.fullmatch('[ACGTN]+',r) or not re.fullmatch('[ACGTN]+',a) or abs(len(a)-len(r))<50: continue
    pos=int(c[1])
    if pos-1+len(r)+300<=len(irg): sv.append((pos,c[2],r,a))
lim=min(len(irg)-500,mx-500); sv=[x for x in sv if x[0]<=lim]; print('n',len(sv),'span',lim)
clean=[]
for x in sv:
    pos,i,r,a=x;e=pos+len(r)-1
    sh=[t for t in syn if t[0]<=pos-250 and t[1]>=e+250]
    if not sh or any(not(b[1]<pos-250 or b[0]>e+250) for b in bad): continue
    clean.append((x,sh[0]))
print('clean',len(clean),'INS',sum(len(x[0][3])>len(x[0][2]) for x in clean),'DEL',sum(len(x[0][3])<len(x[0][2]) for x in clean))
def mh(ins,right):
    m=0
    while m<len(ins) and m<len(right) and ins[m]==right[m]: m+=1
    return m
def nw(a,b,band=80):
    INF=10**6;prev=[j if j<=band else INF for j in range(len(b)+1)]
    # returns edit distance
    for i in range(1,len(a)+1):
        cur=[INF]*(len(b)+1); lo=max(0,i-band);hi=min(len(b),i+band)
        if lo==0:cur[0]=i;lo=1
        for j in range(lo,hi+1):
            cur[j]=min(prev[j-1]+(a[i-1]!=b[j-1]),prev[j]+1,cur[j-1]+1)
        prev=cur
    return prev[-1]
ids=[];n=0;tot=0
for (pos,i,r,a),b in clean:
    if len(a)<=len(r): continue
    ins=a[1:]; m=mh(ins,irg[pos:pos+5000])
    if m<3: continue
    tot+=1
    q=ol[max(0,b[3]-1):b[4]]
    occ=[x.start() for x in re.finditer('(?='+re.escape(ins)+')',q)]
    # nearest to projected coord
    proj=pos-b[0]
    if not occ: print(pos,'ins not verbatim in OL block',len(ins));continue
    s=min(occ,key=lambda x:abs(x-proj))
    v=q[s-250:s]+q[s+len(ins):s+len(ins)+251]
    e=irg[pos-250:pos+251]
    d=nw(v,e);hd=sum(x!=y for x,y in zip(v,e))
    # exact junction base check: 10 bp each side
    j=q[s-10:s]==irg[pos-10:pos] and q[s+len(ins):s+len(ins)+10]==irg[pos:pos+10]
    ids.append(1-d/501);print(pos,'L',len(ins),'mh',m,'nocc',len(occ),'edit',d,'id',round(1-d/501,3),'junction±10 exact',j)
print('excised',len(ids),'of',tot,'mean id',np.mean(ids),'median',np.median(ids),'min',min(ids),'>=.99',sum(x>=.99 for x in ids),'perfect',sum(x==1 for x in ids))
