import sys,os,time,json
_a=sys.argv;sys.argv=["x","--workers","4"];sys.dont_write_bytecode=True
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]=os.environ.get("NT","1")
S="/tmp/claude-1000/s/540458332330/scratchpad/audit42b/";R="/home/oliver/code/weft-phase";sys.path[:0]=[R,R+"/investigations/tree_of_life"]
import numpy as np,multiprocessing as mp
import exp_a_blind_power_waterfall as W
import exp_a_blind_outer_band_check as B
sys.argv=_a
pipe=W.pipe;HL=pipe.HALF_L
def load():
    _,pwm,_,_=W.verify_all_6_cache_hashes_and_load_motif();meta=W.load_blind_risk_set_structures()
    seq,e4,imm,d3=W.extract_active_dev_tile_cache(meta);grid,pi=pipe.build_order4_projectors(mask_radii=(10,))
    z=W.precompute_fft_z_f0_flat(seq,e4,pi[10]["w_cos_1df"][:,grid.f0_index]);cv=pipe.build_buffered_block_folds(meta["uniq_blocks"],meta["chrom_names"],meta["block_k_bb"],n_folds=5,buffer_bp=pipe.BUFFER_BP)
    src=W.FastPackedTileSource(seq,e4,pwm,meta["tile_block_idx"],pi,tile_imm31_mask=imm,d3mer_147_cache=d3,z_f0_flat=z)
    return src,meta,cv,grid,pi
def shape(nm,a):              # weight on the 10 offsets |o|=a..a+9, mean 1
    x=np.arange(10)
    if nm=="flat":return np.ones(10)
    if nm=="inner":return 1.9-x*0.2      # strongest nearest the motif
    if nm=="outer":return 0.1+x*0.2
    raise ValueError(nm)
def tail(sh,b):               # base half PWM +-11..15 plus GC and WW-SS weights in the two bands; b per unit pooled band mean
    base=B._make_outer_tail_fn("ctrl",0.,PWM[0]);s=[shape(sh,16),shape(sh,26)]
    def f(segs,lt,cp,_):
        v=base(segs,lt,cp,_);code=segs&np.uint8(7);c=HL+cp
        gc=((code==1)|(code==2)).astype(float);w=((code==0)|(code==3))
        st=(w[:,:-1]&w[:,1:]).astype(float)-((gc[:,:-1]>0)&(gc[:,1:]>0))
        for k,a in enumerate((16,26)):
            if b[2*k]:
                for i in range(10):v+=b[2*k]*s[k][i]/20*(gc[lt,c-a-i]+gc[lt,c+a+i])
            if b[2*k+1]:
                for i in range(9):v+=b[2*k+1]*.5*(s[k][i]+s[k][i+1])/18*(st[lt,c-a-i-1]+st[lt,c+a+i])
        return v
    return f
PWM=[None]
