# mapping check only: does (tile, candidate) decode back to the stored centre, and do packed bases equal an independent FASTA read? No spectral/phase quantity.
import sys,gzip,numpy as np
sys.path.insert(0,"/home/oliver/code/weft-phase")
from investigations.tree_of_life import exp_a_order4_runner as r
ds=r.load_order4_dataset(verbose=False); e4=ds.union_tile_e4_mask
with np.load(r.CANONICAL_CACHE_DIR/"dev_border_strata.npz") as b: names=list(b["chrom_names"]); ci=b["chrom_idx"].astype(int); cen=b["center_0based"].astype(int); pl=b["plant_idx"].astype(int); el=b["elig_bitmask"]
k=(el&16)!=0; csum=np.cumsum(e4,1)
t=ds.border_union_tile_idx; off=np.array([0]); 
# decode candidate rank -> offset
order=np.argsort(t,kind="stable"); dec=np.empty(t.size,int); u,s=np.unique(t[order],return_index=True)
for i,x in enumerate(u):
    j=order[s[i]:(s[i+1] if i+1<u.size else t.size)]; dec[j]=ds.union_tile_tid[x]*500+np.flatnonzero(e4[x])[ds.border_local_cand_idx[j]]
remap=np.array([r.DEV_CHROMS_ORDER.index(str(n)) for n in names])
print("file chrom order",names,"rows",t.size,"centre mismatches",int((dec!=cen[k]).sum()),"chrom mismatches",int((ds.union_tile_chrom_idx[t]!=remap[ci[k]]).sum()),"plant mismatches",int((ds.border_plant_idx!=pl[k]).sum()))
# independent chr10 read (last-listed accession CM004357.2)
seq=[];on=False
with gzip.open(r.CANONICAL_W22_FNA,"rt") as f:
    for l in f:
        if l[0]==">":
            if on: break
            on=l.startswith(">CM004357.2")
        elif on: seq.append(l.strip())
seq="".join(seq); L=dict(zip("ACGTN",range(5))); rng=np.random.default_rng(0); bad=0; T=rng.choice(np.flatnonzero(ds.union_tile_chrom_idx==0),2000,replace=False)
for x in T:
    lo=int(ds.union_tile_tid[x])*500-73; w=seq[lo:lo+646]; bad+= [L[c.upper()] for c in w]!=(ds.union_tile_seq_packed[x]&7).tolist() or [c.islower() for c in w]!=((ds.union_tile_seq_packed[x]>>3)&1).astype(bool).tolist()
print("chr10 len",len(seq),"tiles checked",len(T),"sequence mismatches",bad)
