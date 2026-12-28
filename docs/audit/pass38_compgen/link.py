import zlib,sys,time,re,urllib.request
D=sys.argv[1]
for r,o in(('SRR327340',10),('SRR836165',44)):
    t=zlib.decompressobj(31).decompress(open(f'{D}/{r}.prefix','rb').read()).decode('latin1').split('\n');rd=[t[i] for i in range(1,len(t)-3,4)]
    cl=[x for x in rd if x.find('TTCTCTG')+7==o]
    L='GTCCCTTAAGCGGAG'
    ins=[x[o:] for x in cl]
    print(r,len(cl),'linker anywhere',sum(L in x for x in ins)/len(ins),'any 12mer of linker/T7',sum(any(k in x for k in('CTTAAGCGGAGC','CCCTATAGTGAG','GTGAGTCGTATT')) for x in ins)/len(ins),'TTAAGTCCC',sum('TTAAGTCCC' in x for x in ins),'preceded by TTA', [x for x in ins if L in x and x.find(L)>12][:3])
raw=open(D+'/149genomes_SyRI.vcf.tar.gz.prefix','rb').read(); R=[]
for _ in range(8):
    a=time.perf_counter();b=zlib.decompressobj(31).decompress(raw);k=sum(1 for l in b.splitlines() if l.startswith((b'chr01\t',b'chr04\t',b'chr07\t',b'chr10\t')) and b'\t<' in l);R.append(len(b)/1e6/(time.perf_counter()-a))
print('SyRI MB/s runs',[round(x) for x in R],k)
for p in('PRJCA011659','PRJCA004295','PRJCA024131'):
    try:
        h=urllib.request.urlopen(urllib.request.Request('https://ngdc.cncb.ac.cn/bioproject/browse/'+p,headers={'User-Agent':'python-metadata-check/1.0'}),timeout=60).read().decode('utf8','replace');h=re.sub(r'<script.*?</script>|<[^>]+>',' ',h,flags=re.S);h=re.sub(r'\s+',' ',h)
        print(p,sorted(set(re.findall(r'Oryza [a-z]+',h))),re.findall(r'.{0,60}(?:angenome|eedy).{0,80}',h)[:2])
    except Exception as e:print(p,e)
