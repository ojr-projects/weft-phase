"""Pass 44: public FASTA calibrator with no chromosome list reads every contig (synthetic file)."""
import sys, tempfile, numpy as np
sys.path.insert(0,'.')
from investigations.tree_of_life.pos_lab import calibrate_template_from_fasta
g=np.random.default_rng(0)
with tempfile.TemporaryDirectory() as d:
    p=d+'/x.fa'; open(p,'w').write(''.join(f">{c}\n{''.join(g.choice(list('ACGT'),20000))}\n" for c in('chr1','chr4','chr2')))
    print('default args, contigs used:',calibrate_template_from_fasta(p).train_chroms)
    print('dev_chroms=[chr2] (VAULT):',calibrate_template_from_fasta(p,dev_chroms=['chr2']).train_chroms)
