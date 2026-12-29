# Pass 40 auditor's own simulator. Reads DEV chr1 sequence/eligibility only; no observed event file is opened.
import os,sys,gzip,json,math,time
NT=os.environ.get("NT","1")
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]=NT
sys.dont_write_bytecode=True
S="/tmp/claude-1000/s/540458332330/scratchpad/audit40c/"
R="/home/oliver/code/weft-phase"; sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import numpy as np
from scipy.special import expit
import exp_a_order4_pipeline as pipe
import exp_a_blind_null_calibration as C
MD="/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/"
opp=json.load(open(R+"/results/tol_exp_a_blind_opportunity.json"))
mb=opp["common_contract_opportunity_and_motif"]["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
bg=np.array(mb["tile_bg_acgt"]);bg/=bg.sum();pw=np.zeros((31,4))
for r in mb["per_offset_pm15"]:
    p=np.clip([r[c] for c in "ACGT"],1e-6,1);p=p/p.sum();pw[int(r["offset_bp"])+15]=np.log(p/bg)
pw=.5*(pw+pw[::-1,::-1]);pwm=pipe._normalize_pwm_pm15(pw)
def tiles(n=44311,seed=1):
    f=S+"tiles_v2_chr1.npz"
    if os.path.exists(f): d=np.load(f);return d["seq"],d["e4"],d["imm"],d["d3"],d["tid"]
    e=np.load(MD+"dev_opportunity_v2/dev_eligibility_chr1.npz");L=int(e["chr_len"]);me=e["tile_m_e4"]
    b=np.unpackbits(e["elig_e4_packed"])[:L].astype(bool);im=np.unpackbits(e["elig_e4_imm31_packed"])[:L].astype(bool)
    acc=C._load_chr_accession_map();parts=[]
    with gzip.open(MD+"GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz","rb") as fh:
        h=fh.readline();assert acc[h[1:].split()[0].decode()]=="chr1"
        for l in fh:
            if l[:1]==b">":break
            parts.append(l.rstrip())
    a=C._PACKED_LUT[np.frombuffer(b"".join(parts),np.uint8)];assert a.size==L
    rng=np.random.default_rng(seed);T=np.arange(me.size);inn=(T>0)&(T<me.size-2)
    ok=T[inn&(me>=20)];w=me[ok].astype(float)      # favour well-covered tiles so mean m is near 438
    t=np.sort(rng.choice(ok,n,False,p=w/w.sum()))
    seq=np.stack([a[x*500-73:x*500+573] for x in t]);e4=np.stack([b[x*500:x*500+500] for x in t]);imm=np.stack([im[x*500:x*500+500] for x in t])
    d3=np.stack([pipe.distinct_3mers_in_147bp_fast(s&7) for s in seq])
    np.savez(f,seq=seq,e4=e4,imm=imm,d3=d3,tid=t);return seq,e4,imm,d3,t
def burdens(n,rng):
    b=[(22414,1,1),(7424,2,2),(9519,3,5),(5632,6,10),(3337,11,25),(161,26,50)]
    w=np.array([x[0] for x in b],float);i=rng.choice(6,n,p=w/w.sum());lo=np.array([x[1] for x in b])[i];hi=np.array([x[2] for x in b])[i]
    return np.minimum(hi,(lo+(hi-lo+1)*rng.random(n)**2.2).astype(int))
pl=json.load(open(R+"/results/tol_exp_a_blind_neff_info.json"))["plant_level_concentration"]["summaries"]
