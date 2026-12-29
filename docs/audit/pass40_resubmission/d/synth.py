"""Synthetic files in the real schema + an auditor-written loader (the pipeline ships none)."""
import numpy as np, sys
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
CH=["chr10","chr7","chr4","chr1"]
def z_indep(seg_code, mr=10):
    """independent of the projector: plain cosine sum of WW-SS on steps outside +-mr"""
    w=(seg_code==0)|(seg_code==3); s=(seg_code==1)|(seg_code==2)
    st=(w[:-1]&w[1:]).astype(float)-(s[:-1]&s[1:]).astype(float)
    t=np.arange(146)-73+0.5
    k=np.cos(2*np.pi*t/10.3)*(np.abs(t)>mr)
    return np.convolve(st,k[::-1],mode="valid")   # length 500, index = centre - tile start
def make_genome(rng,n_blk=40,tpb=4,p_e4=.4):
    tiles=[]
    for ci in range(4):
        for b in range(n_blk):
            for t in sorted(rng.choice(200,tpb,replace=False)): tiles.append((ci,b*200+t+1))
    T=len(tiles); gc=rng.uniform(.35,.6,T)
    seq=np.empty((T,646),np.uint8)
    for i in range(T):
        g=gc[i]; seq[i]=rng.choice(4,646,p=[(1-g)/2,g/2,g/2,(1-g)/2])
    seq|= (rng.random((T,646))<.2).astype(np.uint8)<<3
    e4=rng.random((T,500))<p_e4; imm=e4&(rng.random((T,500))<.8)
    return tiles,seq,e4,imm
def pwm_syn(rng):
    p=rng.normal(0,.25,(31,4)); p*=np.exp(-np.abs(np.arange(-15,16))/5.)[:,None]
    return .5*(p+p[::-1,::-1])
def write_files(d,rng,tiles,seq,e4,pwm,a=0.,per_tile=600,q=.254,gL=0.,gR=0.,noise=0.,tag=""):
    """raw insertions ~ exp(motif + a*std z_indep); borders detected independently"""
    ev=[]; bs=[]
    for i,(ci,tid) in enumerate(tiles):
        code=seq[i]&7; idx=np.flatnonzero(e4[i])
        z=z_indep(code)[idx]; z=(z-z.mean())/SDZ
        X=pipe.build_order4_nuisance({"packed_seg":seq[i],"idx_cand":idx,"pwm_pm15":pwm})
        base=X[:,:11].sum(1)
        eta=base+a*z; p=np.exp(eta-eta.max()); p/=p.sum()
        n=rng.poisson(per_tile); j=rng.choice(idx.size,n,p=p); pl=rng.integers(0,17,n)
        lo=np.log(q/(1-q)); L=rng.random(n)<1/(1+np.exp(-(lo+gL*z[j]))); R=rng.random(n)<1/(1+np.exp(-(lo+gR*z[j])))
        c=tid*500+idx[j]
        st=np.where(L&R,2,np.where(L,0,1)); k=L|R
        for cc,pp,ss in zip(c[k],pl[k],st[k]):
            bs.append((ci,cc,tid,pp,ss))
            if ss==2: ev.append((ci,cc,tid,pp,pp,1,1,1,128|1,31,3,3))
    bs=np.array(bs)
    np.savez_compressed(f"{d}/dev_events_common_contract{tag}.npz",chrom_names=np.array(CH),plant_names=np.array([f"P{i:02d}" for i in range(17)]),
      columns=np.array("chrom_idx center_0based tile_500_id plant_idx bio_idx_or_neg1 n_plants_any n_plants_conc n_tissues_in_plant_any flags_bitmask elig_bitmask left_reads right_reads".split()),events=np.array(ev,np.int64))
    np.savez_compressed(f"{d}/dev_border_strata{tag}.npz",chrom_names=np.array(CH),plant_names=np.array([f"P{i:02d}" for i in range(17)]),
      chrom_idx=bs[:,0].astype(np.uint8),center_0based=bs[:,1].astype(np.int32),tile_500_id=bs[:,2].astype(np.int32),plant_idx=bs[:,3].astype(np.int16),
      border_stratum=bs[:,4].astype(np.uint8),flags_bitmask=np.full(len(bs),128,np.uint16),elig_bitmask=np.full(len(bs),31,np.uint8))
SDZ=1.
def set_sd(seq,e4):
    global SDZ
    v=[];
    for i in range(len(seq)):
        z=z_indep(seq[i]&7)[e4[i]]; v.append(((z-z.mean())**2).sum())
    SDZ=(sum(v)/(e4.sum()-len(seq)))**.5
def loader(d,tiles,e4,tag="",shift=0,chrom_order=None,raw_offset=False):
    """correct loader by default; the options are plausible mistakes"""
    key={(c,t):i for i,(c,t) in enumerate(tiles)}
    rank=np.cumsum(e4,1)-1
    e=np.load(f"{d}/dev_events_common_contract{tag}.npz"); E=e["events"]
    b=np.load(f"{d}/dev_border_strata{tag}.npz")
    if chrom_order is not None: # assumes sorted names instead of the file's chrom_names
        rm=np.array([CH.index(x) for x in chrom_order])
    else: rm=np.arange(4)
    dropped={}
    def conv(ci,cen,pl,nm):
        cen=cen+shift; ti=np.array([key.get((int(rm[c]),int(x)//500),-1) for c,x in zip(ci,cen)]); off=cen%500
        ok=ti>=0
        if not raw_offset: ok&=e4[np.maximum(ti,0),off]
        dropped[nm]=round(1-ok.mean(),4)
        lc=off if raw_offset else rank[np.maximum(ti,0),off]
        return pipe.SparseDrawEvents(ti[ok],lc[ok],np.ones(ok.sum()),pl[ok])
    m=((E[:,8]&32)==0)&((E[:,8]&128)!=0)&((E[:,9]&16)!=0)
    prim=conv(E[m,0],E[m,1],E[m,3],"primary")
    out=[conv(b["chrom_idx"][s],b["center_0based"][s],b["plant_idx"][s].astype(int),str(k)) for k in range(3) for s in [b["border_stratum"]==k]]
    return prim,out,dropped
