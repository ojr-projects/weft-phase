import json,numpy as np,time,warnings; warnings.filterwarnings("ignore")
import e2e; from e2e import *
prim,(L,R,C),_=S.loader(D,tiles,e4,"_pos"); P=[f"P{i:02d}" for i in range(17)]
w=np.bincount(blk[prim.tile_idx],minlength=ub.size); cv=pipe.build_buffered_block_folds(ub,S.CH,w)
Ev=pipe.SparseDrawEvents
def go(nm,p=prim,l=L,r=R,c=C,plants=P,cv=cv,masks=(10,),src=src,**k):
    try:
        x=pipe.run_order4_real_dev(src,p,l,r,c,cv,plants,mask_radii=masks,lock_path=f"{D}/scratch_synthetic_lock.json",**k)
        g=x["results_by_mask"][f"pm{masks[0]}"]; b=g["step_diagnostics"]["col5_border_gate"]["per_draw"][0]
        print(f"{nm:60s} ACCEPTED n={g['n_events_mean']} cols={[int(v['pass_count']) for v in g['waterfall'].values()]} OR={g['step_diagnostics']['col1_mean_or_hat']} plants+={g['step_diagnostics']['col4_lopo_mean_positive_plants']} border={b['fail_reasons']} primary_in_results={'pm10' in x['results_by_mask']}",flush=True)
    except Exception as e: print(f"{nm:60s} RAISED {type(e).__name__}: {str(e)[:110]}",flush=True)
sub=lambda e,k:Ev(e.tile_idx[k],e.local_cand_idx[k],e.weight[k],e.plant_idx[k])
go("baseline")
m=src.tile_sizes; k=prim.tile_idx<600; i2=prim.local_cand_idx.copy(); bad=k&(np.arange(i2.size)%3==0); i2[bad]=m[prim.tile_idx[bad]]+5
go("1/3 of events index past end of own tile",p=Ev(prim.tile_idx,i2,prim.weight,prim.plant_idx))
i3=prim.local_cand_idx.copy(); i3[bad]=-3; go("1/3 of events index -3",p=Ev(prim.tile_idx,i3,prim.weight,prim.plant_idx))
half=np.arange(prim.tile_idx.size)%2==0; go("half of the primary events missing",p=sub(prim,half))
go("border strata unrelated to primary (primary=_pos, strata=_neg)",**dict(zip("lrc",S.loader(D,tiles,e4,"_neg")[1])))
go("left and right strata = same array",r=L)
go("left_only empty",l=sub(L,np.zeros(L.weight.size,bool)))
go("tiny left/right strata (300 each)",l=sub(L,slice(0,None,L.weight.size//300)),r=sub(R,slice(0,None,R.weight.size//300)))
ww=prim.weight.copy(); ww[5]=np.nan; go("NaN weight",p=Ev(prim.tile_idx,prim.local_cand_idx,ww,prim.plant_idx))
go("negative weights on 5%",p=Ev(prim.tile_idx,prim.local_cand_idx,np.where(np.arange(ww.size)%20==0,-1.,1.),prim.plant_idx))
go("plant_idx missing",p=Ev(prim.tile_idx,prim.local_cand_idx,prim.weight,None))
go("16 plants, last id -1",p=Ev(prim.tile_idx,prim.local_cand_idx,prim.weight,np.where(prim.plant_idx==16,-1,prim.plant_idx)))
go("20 plant names",plants=[f"P{i:02d}" for i in range(20)])
go("only +-7 requested, n_boot=5",masks=(7,),n_boot_spec=5)
go("wrong motif matrix",src=pipe.PackedTileSource(seq,e4,np.zeros((31,4)),blk,pi,tile_imm31_mask=imm))
cv1=pipe.build_buffered_block_folds(ub,S.CH,w,buffer_bp=0.); go("CV folds with no buffer",cv=cv1)
go("chr labels chr2/3/5/6 in folds",cv=pipe.build_buffered_block_folds(ub,["chr2","chr3","chr5","chr6"],w))
