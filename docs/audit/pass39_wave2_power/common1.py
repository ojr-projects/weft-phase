import os,sys,gzip,json,math,time
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
sys.dont_write_bytecode=True
R="/home/oliver/code/weft-phase"; sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import numpy as np
import exp_a_blind_power_waterfall as W
from scipy.special import logsumexp
S="/tmp/claude-1000/s/540458332330/scratchpad/audit38/"
CD="/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/"
# motif PWM from the published Order-1 JSON only (no event file)
opp=json.load(open(R+"/results/tol_exp_a_blind_opportunity.json"))
mb=opp["common_contract_opportunity_and_motif"]["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
bg=np.array(mb["tile_bg_acgt"]);bg/=bg.sum()
pw31=np.zeros((31,5))
for r in mb["per_offset_pm15"]:
    p=np.clip([r[c] for c in "ACGT"],1e-6,1);p=p/p.sum();pw31[int(r["offset_bp"])+15,:4]=np.log(p/bg)
pw31=.5*(pw31+pw31[::-1][:,[3,2,1,0,4]])
pwm15=pw31[8:23]
def tiles(n=44821,seed=1):
    f=S+"tiles_chr1.npz"
    if os.path.exists(f):
        d=np.load(f);return d["seq"],d["e4"],d["tid"]
    W.tg.guard_split_assignment("chr1",W.DEV_CHROMS,W.SEALED_CHROMS)
    e=np.load(CD+"dev_opportunity_v2/dev_eligibility_chr1.npz");L=int(e["chr_len"]);me=e["tile_m_e4"];bits=np.unpackbits(e["elig_e4_packed"])[:L].astype(bool)
    acc=W._load_chr_accession_map();parts=[]
    with gzip.open(CD+"GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz","rb") as fh:
        h=fh.readline();assert acc[h[1:].split()[0].decode()]=="chr1"
        for l in fh:
            if l[:1]==b">":break      # stops at end of chr1; no other chromosome read
            parts.append(l.rstrip())
    a=W._PACKED_LUT[np.frombuffer(b"".join(parts),np.uint8)];assert a.size==L
    rng=np.random.default_rng(seed);T=np.arange(me.size);inn=(T>0)&(T<me.size-2)
    hi=T[inn&(me>=347)];lo=T[inn&(me>=2)&(me<347)];nh=int(.9*n)
    t=np.sort(np.r_[rng.choice(hi,nh,False),rng.choice(lo,n-nh,False)])
    seq=np.stack([a[x*500-73:x*500+573] for x in t]);e4=np.stack([bits[x*500:x*500+500] for x in t])
    np.savez(f,seq=seq,e4=e4,tid=t);return seq,e4,t
def burdens(n,rng):
    b=[(22414,1,1),(7424,2,2),(9519,3,5),(5632,6,10),(3337,11,25),(161,26,50)]
    w=np.array([x[0] for x in b],float);i=rng.choice(6,n,p=w/w.sum())
    lo=np.array([x[1] for x in b])[i];hi=np.array([x[2] for x in b])[i];u=rng.random(n)
    return np.minimum(hi,(lo+(hi-lo+1)*u**2.2).astype(int))   # mildly skewed inside bins
pl=opp and json.load(open(R+"/results/tol_exp_a_blind_neff_info.json"))["plant_level_concentration"]["summaries"]["strict_1p1t_all_17_active_plants"]["per_plant_eligible_events"]
PN=list(pl);PWt=np.array([pl[p] for p in PN],float);PWt/=PWt.sum()
