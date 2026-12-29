import numpy as np,warnings,dataclasses; warnings.filterwarnings("ignore")
import e2e; from e2e import *
for tag,a in(("_pos",.10),("_neg",-.10)): S.write_files(D,np.random.default_rng(7),tiles,seq,e4,pwm,a=a,per_tile=600,tag=tag)
prim,(L,R,C),_=S.loader(D,tiles,e4,"_pos"); P=[f"P{i:02d}" for i in range(17)]; tc=[S.CH[c] for c,_ in tiles]
w=np.bincount(blk[prim.tile_idx],minlength=ub.size); cv=pipe.build_buffered_block_folds(ub,S.CH,w); Ev=pipe.SparseDrawEvents
n={"primary":prim.weight.size,"left_only":L.weight.size,"right_only":R.weight.size,"concordant":C.weight.size}
def go(nm,p=prim,l=L,r=R,c=C,plants=P,cv=cv,masks=(10,7,8,15),src=src,nb=2000,ec=n,**k):
    o=[]
    for e in(ec,None):
        try: pipe.validate_order4_inputs(src,p,l,r,c,cv,plants,mask_radii=masks,n_boot_spec=nb,expected_counts=e,**k); o.append("ACCEPTED")
        except Exception as x: o.append(f"{type(x).__name__}: {str(x)[:70]}")
    print(f"{nm:52s} counts given: {o[0]:85s}| no counts: {o[1]}",flush=True)
sub=lambda e,k:Ev(e.tile_idx[k],e.local_cand_idx[k],e.weight[k],e.plant_idx[k])
go("baseline"); m=src.tile_sizes; bad=(np.arange(prim.weight.size)%3==0)&(prim.tile_idx<600)
i2=prim.local_cand_idx.copy(); i2[bad]=m[prim.tile_idx[bad]]+5; go("index past end of tile",p=Ev(prim.tile_idx,i2,prim.weight,prim.plant_idx))
i3=prim.local_cand_idx.copy(); i3[bad]=-3; go("index -3",p=Ev(prim.tile_idx,i3,prim.weight,prim.plant_idx))
half=np.arange(prim.weight.size)%2==0; go("half primary missing",p=sub(prim,half)); go("half missing from primary AND concordant",p=sub(prim,half),c=sub(C,np.lexsort((C.plant_idx,C.local_cand_idx,C.tile_idx))[::2]))
ng=S.loader(D,tiles,e4,"_neg")[1]; go("all border strata from opposite-sign file",l=ng[0],r=ng[1],c=ng[2]); go("only left/right from opposite-sign file",l=ng[0],r=ng[1])
go("left==right",r=L); go("left empty",l=sub(L,np.zeros(L.weight.size,bool))); go("left/right 300 each",l=sub(L,slice(0,300)),r=sub(R,slice(0,300)))
ww=prim.weight.copy(); ww[5]=np.nan; go("NaN weight",p=Ev(prim.tile_idx,prim.local_cand_idx,ww,prim.plant_idx))
go("negative weights 5%",p=Ev(prim.tile_idx,prim.local_cand_idx,np.where(np.arange(ww.size)%20==0,-1.,1.),prim.plant_idx))
go("plant_idx None",p=Ev(prim.tile_idx,prim.local_cand_idx,prim.weight,None)); go("plant 16 -> -1",p=Ev(prim.tile_idx,prim.local_cand_idx,prim.weight,np.where(prim.plant_idx==16,-1,prim.plant_idx)))
go("20 plant names",plants=[f"P{i:02d}" for i in range(20)]); go("only +-7",masks=(7,)); go("n_boot 5",nb=5)
go("zero motif",src=pipe.PackedTileSource(seq,e4,np.zeros((31,4)),blk,pi,tile_imm31_mask=imm))
go("folds no buffer",cv=pipe.build_buffered_block_folds(ub,S.CH,w,buffer_bp=0.)); go("fold labels chr2/3/5/6",cv=pipe.build_buffered_block_folds(ub,["chr2","chr3","chr5","chr6"],w))
for sh,co in((1,None),(5,None),(0,sorted(S.CH))):
    q,(l,r,c),d=S.loader(D,tiles,e4,"_pos",shift=sh,chrom_order=co); go(f"loader mistake shift={sh} chrom_order={bool(co)}",p=q,l=l,r=r,c=c)
print("--- new faults")
go("masks only (10,) in real mode",masks=(10,)); go("18-col nuisance",src=pipe.PackedTileSource(seq,e4,pwm,blk,pi,tile_imm31_mask=imm,include_outer_pm15_comp=False))
go("motif matrix reversed strand order (random other PWM)",src=pipe.PackedTileSource(seq,e4,S.pwm_syn(np.random.default_rng(99)),blk,pi,tile_imm31_mask=imm))
go("tile sequences shuffled between tiles",src=pipe.PackedTileSource(seq[::-1],e4,pwm,blk,pi,tile_imm31_mask=imm))
dup=np.r_[np.arange(ww.size),np.arange(ww.size)]; go("every primary+concordant event duplicated",p=sub(prim,dup),c=sub(C,np.r_[np.arange(C.weight.size),np.arange(C.weight.size)]))
go("all weights 5 (primary+concordant)",p=Ev(prim.tile_idx,prim.local_cand_idx,prim.weight*5,prim.plant_idx),c=Ev(C.tile_idx,C.local_cand_idx,C.weight*5,C.plant_idx))
go("concordant events also in left stratum",l=C,ec=None); R2=Ev(L.tile_idx.copy(),L.local_cand_idx.copy(),L.weight.copy(),L.plant_idx); R2.local_cand_idx[0]=(R2.local_cand_idx[0]+1)%m[R2.tile_idx[0]]; go("right = left except 1 row",r=R2,ec=None)
cv2=dict(cv); v=cv["val_mask_by_fold"].copy(); v[0]=False; v[0,np.flatnonzero(cv["val_mask_by_fold"][0])[:1]]=True; cv2["val_mask_by_fold"]=v; go("fold 0 validates 1 block only",cv=cv2)
f1=dict(cv); f1["fold_of_block"]=np.zeros_like(cv["fold_of_block"]); go("fold_of_block inconsistent with masks",cv=f1)
