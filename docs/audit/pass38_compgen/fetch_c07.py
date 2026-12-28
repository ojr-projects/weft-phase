import sys,json,urllib.request,re
D=sys.argv[1]
UA={'User-Agent':'python-metadata-check/1.0'}
def get(u,n=None):
    h=dict(UA)
    if n: h['Range']=f'bytes=0-{n-1}'
    return urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=90).read(n) if n else urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=90).read()
art=json.loads(get('https://api.figshare.com/v2/articles/25697817'))
json.dump(art,open(D+'/figshare.json','w'))
f={x['name']:x for x in art['files']}
for k,v in f.items(): print(k,v['size'])
print('total',sum(x['size'] for x in art['files']))
for n,b in (('SVIMasm.vcf.tar.gz',1572864),('149genomes_SyRI.vcf.tar.gz',2097152),('chromosome_level.tar.gz',1572864)):
    d=get(f[n]['download_url'],b); open(D+'/'+n+'.prefix','wb').write(d); print(n,len(d))
u='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_genomic.fna.gz'
open(D+'/irgsp.prefix','wb').write(get(u,1572864))
