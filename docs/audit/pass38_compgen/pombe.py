import sys,gzip,re,time,zlib,collections
sys.path.insert(0,sys.argv[1]);sys.dont_write_bytecode=True
import numpy as np, stage0_pombe_hermes_inventory as M
from pathlib import Path
B=Path('/home/oliver/data/weft_phase_ext')
seqs=M._load_asm294v2_fasta(B/'tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz')
print({k:len(v) for k,v in seqs.items()})
# own TIR + motif offset scan
nuc=''; 
for r in('SRR327340','SRR836165'):
    t=zlib.decompressobj(31).decompress(open(f'{sys.argv[2]}/{r}.prefix','rb').read()).decode('latin1').split('\n');rd=[t[i] for i in range(1,len(t)-3,4)]
    c=collections.Counter(x.find('TTCTCTG')+7 for x in rd);print(r,len(rd),set(map(len,rd)),c.most_common(4))
    off=c.most_common(1)[0][0];g=[x[off:off+25] for x in rd if x.find('TTCTCTG')+7==off and 'N' not in x[off:off+25]]
    hits=[];n=0;multi=0;top=collections.Counter(g)
    for q in list(g)[:3000]:
        n+=1;H=[]
        for ch,s in seqs.items():
            for st,qq in(('+',q),('-',M._revcomp(q))):
                j=s.find(qq)
                while j>=0 and len(H)<2:
                    H.append((ch,st,j if st=='+' else j+24));j=s.find(qq,j+1)
        if len(H)==1:hits.append(H[0])
        elif H:multi+=1
    print(' reads',n,'unique',len(hits),round(len(hits)/n,3),'multi',multi,'nohit',n-len(hits)-multi,'distinct 25mers',len(set(g)),'top',top.most_common(3), 'distinct unique sites',len(set(hits)))
    for lab,H in(('all',hits),('distinct',sorted(set(hits)))):
        res={}
        for o in range(-4,5):
            k=0
            for ch,st,p0 in H:
                s=seqs[ch]; a=(p0+o) if st=='+' else (p0-7-o); w=s[a:a+8]; k+= len(w)==8 and w[1]=='T' and w[6]=='A'
            res[o]=round(k/max(1,len(H)),3)
        print(' motif rate by offset',lab,res)
t=time.time();u50=M._compute_exact_canonical_kmer_uniqueness(seqs,50);u40=M._compute_exact_canonical_kmer_uniqueness(seqs,40)
an=M._parse_gff_and_viability(B/'tol_stage0/pombe_hermes/GCF_000002945.1_ASM294v2_genomic.gff.gz',B/'tol_stage0/pombe_hermes/FYPOviability.tsv',seqs)
r=M._compute_tile_and_split_support(seqs,an['masks'],u50,u40)
import json
j=json.load(open(sys.argv[3]))['effective_dev_support_asm294v2']
def find(o):
    if isinstance(o,dict):
        if 'genome_wide_500bp_tile_counts' in o:return o
        for v in o.values():
            f=find(v)
            if f:return f
f=find(j);print('tile block identical to JSON',all(json.loads(json.dumps(r[k]))==f[k] for k in r),time.time()-t)
print(r['genome_wide_500bp_tile_counts']['pure_intergenic_100pct_u40_ge80_ge2nt'],r['split_scheme_250kb_block_50kb_buffer']['strata']['pure_intergenic_100pct_u40_ge80_ge2nt'])
