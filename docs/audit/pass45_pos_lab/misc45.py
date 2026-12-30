"""Pass 45: FASTA split guard, NaN/inf p0, twin matcher blocks, restored receipt."""
import sys, tempfile, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life import pos_lab as pl
from investigations.tree_of_life.pos_lab import inference_bounds as ib, incoh_power as ip
g=np.random.default_rng(0)
def t(nm,fn):
    try: r=fn(); print(f"{nm}: ACCEPTED -> {getattr(r,'train_chroms',r)}")
    except Exception as e: print(f"{nm}: {type(e).__name__}: {str(e)[:110]}")
with tempfile.TemporaryDirectory() as d:
    names=('chr1','chr3','chr4','chr2','CHR2','2','NC_000002.12','chr2_KI270715v1_random'); p=d+'/x.fa'
    open(p,'w').write(''.join(f">{c}\n{''.join(g.choice(list('ACGT'),20000))}\n" for c in names)); f=pl.calibrate_template_from_fasta
    t('no args',lambda:f(p)); t('dev only, no assembly',lambda:f(p,dev_chroms=['chr1']))
    for a in ('hg38','hg19','GRCh38','W22_v2','mm10'):
        t(f'{a} chr2',lambda:f(p,dev_chroms=['chr1','chr2'],assembly=a))
    t('hg38 chr1',lambda:f(p,dev_chroms=['chr1'],assembly='hg38')); t('hg38 eval chr4',lambda:f(p,dev_chroms=['chr1'],eval_chroms=['chr4'],assembly='hg38'))
    for c in ('CHR2','2','NC_000002.12','chr2_KI270715v1_random'): t(f'hg38 alias {c}',lambda:f(p,dev_chroms=['chr1',c],assembly='hg38'))
    t('unregistered assembly',lambda:f(p,dev_chroms=['chr2'],assembly='GRCh38.p14')); t('unregistered assembly + empty forbidden',lambda:f(p,dev_chroms=['chr2'],assembly='GRCh38.p14',forbidden_chroms=()))
    t('no assembly + empty forbidden',lambda:f(p,dev_chroms=['chr2'],forbidden_chroms=()))
N=600; pos=np.sort(g.choice(20000,N,replace=False)); ft=g.normal(size=N); m=ib.StratifiedTwinMatcher(k_twins=None,stratify_by_kmer=False,stratify_by_frame=False,stratify_by_region=False)
blk=pos//2000; pm=g.permutation(N); a=m.match_local_band(pos,ft,np.arange(N),node_block_ids=blk); b=m.match_local_band(pos,ft,pm,node_block_ids=blk); e=m.match_local_band(pos,ft,pm,event_block_ids=blk[pm])
print('twin block var sorted/permuted/event ids',*[v.block_cov.ravel() for v in (a,b,e)]); t('legacy block_ids',lambda:m.match_local_band(pos,ft,pm,block_ids=blk))
