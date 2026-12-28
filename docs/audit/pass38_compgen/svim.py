import sys,zlib,re,collections
raw=zlib.decompressobj(31).decompress(open(sys.argv[1]+'/svim60.prefix','rb').read()); p=0;G=[]
print('decomp MB',len(raw)/1e6,'ratio',len(raw)/62.914560e6)
sizes=[]
while p+512<=len(raw):
    h=raw[p:p+512]
    if h==b'\0'*512:break
    n=h[:100].split(b'\0')[0].decode();s=int(h[124:136].split(b'\0')[0].strip(),8);full=p+512+s<=len(raw)
    pl=raw[p+512:p+512+s];ev={}
    for l in pl.split(b'\n'):
        if not l.startswith((b'chr01\t',b'Chr01\t',b'chr1\t',b'Chr1\t',b'1\t')): continue   # DEV chr01 only
        c=l.split(b'\t')
        if len(c)<8: continue
        r,a=c[3],c[4]
        if not re.fullmatch(b'[ACGTNacgtn]+',r) or not re.fullmatch(b'[ACGTNacgtn]+',a):continue
        d=len(a)-len(r)
        if abs(d)>=50 and int(c[1])<=4941591: ev[(int(c[1]))]=d
    sizes.append((n,s,full));G.append((n,ev,full));print(n,round(s/1e6,2),'complete' if full else 'partial','chr01 0-4.94Mb SV>=50:',len(ev))
    p+=512+((s+511)//512)*512
seen={};cum=[]
def new(ev,seen):
    k=0
    for q,d in ev.items():
        if not any((q+o) in seen and abs(seen[q+o]-d)<=max(5,.1*abs(d)) and (seen[q+o]>0)==(d>0) for o in range(-20,21)): k+=1
    return k
base=None
for n,ev,full in G:
    if not ev: continue
    k=new(ev,seen); seen.update(ev); 
    base=base or len(ev); cum.append(k);print(n,len(ev),'new vs previous',k,'cumulative/first',round(sum(cum)/base,2))
