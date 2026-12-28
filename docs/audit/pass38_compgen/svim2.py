import sys,zlib,re
D=sys.argv[1]
raw=zlib.decompressobj(31).decompress(open(D+'/svim60.prefix','rb').read())
g=zlib.decompressobj(31).decompress(open(D+'/irgsp.prefix','rb').read()).decode().split('\n');irg=''.join(x.strip() for x in g[1:]).upper()
p=0;A={}
while p+512<=len(raw):
    h=raw[p:p+512]
    if h==b'\0'*512:break
    n=h[:100].split(b'\0')[0].decode()[:6];s=int(h[124:136].split(b'\0')[0].strip(),8)
    E=[]
    for l in raw[p+512:p+512+s].split(b'\n'):
        if not l.startswith((b'chr01\t',b'Chr01\t',b'chr1\t',b'Chr1\t')): continue
        c=l.split(b'\t')
        if len(c)<8: continue
        r,a=c[3].decode().upper(),c[4].decode().upper();q=int(c[1])
        if q>4941591 or abs(len(a)-len(r))<50 or not re.fullmatch('[ACGTN]+',r+a):continue
        d=len(a)-len(r);x=a[1:] if d>0 else r[1:]
        f=irg[q:] [:3000] if d>0 else irg[q+len(x):q+len(x)+3000]
        m=0
        while m<min(len(x),len(f)) and x[m]==f[m]:m+=1
        E.append((q,d,m,len(set(x[:m]))>1))
    A[n]=E;p+=512+((s+511)//512)*512
def uni(L):
    out=[]
    for E in L:
        for e in E:
            if not any(abs(e[0]-o[0])<=20 and (e[1]>0)==(o[1]>0) and abs(e[1]-o[1])<=.1*abs(e[1]) for o in out): out.append(e)
    return out
out=uni([A[k] for k in A if k[0]=='O'])
tsd=lambda e:e[1]>0 and 3<=e[2]<=15 and e[3]
for k,E in A.items(): print(k,len(E),'INS',sum(e[1]>0 for e in E),'INS bdup3-15 nonhomo',sum(map(tsd,E)),'bdup>15',sum(e[1]>0 and e[2]>15 for e in E),'MH<=4 all',sum(e[2]<=4 for e in E))
W=[A[k] for k in A if k[0]=='W'];U=uni(W)
one=sum(len(x) for x in W)/3
print('W union',len(U),'mean single',one,'ratio',len(U)/one); 
t=[sum(map(tsd,x)) for x in W];print('tsd-like union',sum(map(tsd,U)),'per',t,'ratio',sum(map(tsd,U))/(sum(t)/3))
o=[e for e in U if any(abs(e[0]-q[0])<=20 and (e[1]>0)==(q[1]>0) and abs(e[1]-q[1])<=.1*abs(e[1]) for q in out)];print('W union events also in any of 4 outgroups',len(o),len(o)/len(U))
