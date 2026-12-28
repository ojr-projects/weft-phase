import csv,sys,re,collections,statistics as st
R=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
g=collections.defaultdict(list)
for r in R:
    r['b']=sum(int(x) for x in r['fastq_bytes'].split(';') if x)
    r['n']=int(re.search(r'NIM\s*(\d+)',r['sample_title']).group(1)); g[r['submission_accession']].append(r)
for k,v in sorted(g.items()):
    print(k,len(v),round(sum(r['b'] for r in v)/1e9,2),min(r['n'] for r in v),max(r['n'] for r in v),collections.Counter(r['instrument_model'] for r in v),collections.Counter(re.sub(r'\d+','#',r['sample_title']) for r in v).most_common(3),{r['first_public'] for r in v}, round(st.median(int(r['base_count'])/373245519 for r in v),2))
print(len(R),len({r['n'] for r in R}),sum(r['b'] for r in R)/1e9)
x=[r['b']/1e9 for r in g['DRA014011']];print('per-run GB DRA014011 median/max',st.median(x),max(x)); y=[r['b']/1e9 for r in R];print('all max per run',max(y))
xt=[r['b']/1e9 for r in g['DRA014011'] if r['instrument_model']=='HiSeq X Ten'];print('X Ten',len(xt),sum(xt))
