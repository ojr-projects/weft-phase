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
rows=[]
for (pos,i,r,a),b in clean:
    if len(a)<=len(r): continue
    ins=a[1:]; m=mh(ins,irg[pos:pos+5000])
    rows.append((pos,i,len(ins),m,b,ins))
print('INS full homology lengths',sorted(x[3] for x in rows))
c=[x for x in rows if x[3]>=3];print('>=3',len(c),' >15:',sum(x[3]>15 for x in c))
# is the MH<=4 filter compatible
print('boundary dup candidates failing MH<=4:',sum(x[3]>4 for x in c),'/',len(c))
cat=collections.Counter()
for pos,i,L,m,b,ins in c:
    # builder procedure
    left=irg[pos-250:pos-235];right=irg[pos+236:pos+251];q=ol[max(0,b[3]-1):b[4]]
    jl=q.find(left);jr=q.find(right,jl+15) if jl>=0 else -1
    d=min(m,15);res='seed_missing'
    extra=''
    if jl>=0 and jr>jl:
        sp=q[jl:jr+15]
        a1=sp.find(ins[:15],200);a2=sp.find(ins[-15:],a1+15) if a1>=0 else -1
        if a1<0 or a2<0: res='ins_ends_missing'
        else:
            v=sp[:a1+d]+sp[a2+15+d:]
            occ=len(sp);true=occ-L
            # last occurrence alternative
            a3=sp.rfind(ins[-15:]); v3=sp[:a1+d]+sp[a3+15+d:]
            res='len501' if len(v)==501 else 'len_other'
            extra=f'virt={len(v)} span={occ} span-inslen={true} excised={a2+15-a1} L={L} lastocc_virt={len(v3)}'
    cat[res]+=1
    print(pos,i,'L',L,'mh',m,ins[:min(m,12)],res,extra)
print(cat)
