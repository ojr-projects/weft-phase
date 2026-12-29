import json,hashlib,time,sys,os,resource,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import synth as S; pipe=S.pipe
D="synfiles"; os.makedirs(D,exist_ok=True)
sha=hashlib.sha256(open(pipe.__file__,"rb").read()).hexdigest()
# lock lives in scratch and authorises only this scratch exercise
json.dump(dict(authorized_by="O.J.R.",allow_real_dev_order4=True,track="exp_a_maize_mu",val_dev_sealed=True,vault_final_sealed=True,
 pre_registration_pass="AUDIT40D_SYNTHETIC_SCRATCH_ONLY",frozen_pipeline_sha256=sha),open(f"{D}/scratch_synthetic_lock.json","w"))
rng=np.random.default_rng(1); tiles,seq,e4,imm=S.make_genome(rng); pwm=S.pwm_syn(rng); S.set_sd(seq,e4)
grid,pi=pipe.build_order4_projectors()
key=np.array([c*100000+t//200 for c,t in tiles]); ub,blk=np.unique(key,return_inverse=True)
src=pipe.PackedTileSource(seq,e4,pwm,blk,pi,tile_imm31_mask=imm)
# projector sign / centre / reverse-complement checks
f0=grid.f0_index; w=pi[10]["w_cos_1df"][:,f0]; t=np.arange(146)-72.5
print("corr(w_cos,cos)=",np.corrcoef(w[np.abs(t)>10.5],np.cos(2*np.pi*t/10.3)[np.abs(t)>10.5])[0,1],"even err",np.abs(w-w[::-1]).max())
c0=seq[0]&7; rc=(3-c0)[::-1]; full=np.ones(500,bool)
za=pipe.build_order4_tile_features(c0,full,pwm,pi,mask_radii=(10,))["Z_by_mask"][10][:,f0]
zb=pipe.build_order4_tile_features(rc.astype(np.uint8),full,pwm,pi,mask_radii=(10,))["Z_by_mask"][10][:,f0][::-1]
print("RC invariance err",np.abs(za-zb).max(),"corr(z_pipe,z_indep)",np.corrcoef(za,S.z_indep(c0))[0,1])
def run(tag,masks=(10,),**lk):
    prim,(L,R,C),dr=S.loader(D,tiles,e4,tag,**lk)
    w=np.bincount(blk[prim.tile_idx],minlength=ub.size)
    cv=pipe.build_buffered_block_folds(ub,S.CH,w)
    t0=time.time()
    r=pipe.run_order4_real_dev(src,prim,L,R,C,cv,[f"P{i:02d}" for i in range(17)],mask_radii=masks,lock_path=f"{D}/scratch_synthetic_lock.json")
    for k,g in r["results_by_mask"].items():
        bg=g["step_diagnostics"]["col5_border_gate"]["per_draw"][0]
        print(tag,lk,k,"n",g["n_events_mean"],"cols",[int(v["pass_count"]) for v in g["waterfall"].values()],"OR",g["step_diagnostics"]["col1_mean_or_hat"],
          "z",g["step_diagnostics"]["col1_median_abs_z_block"],"rival",g["step_diagnostics"]["col3_strongest_rival_period_median_bp"],"LRC",[round(bg[x],3) for x in("or_left_only","or_right_only","or_concordant")],bg["fail_reasons"],"dropped",dr,f"{time.time()-t0:.0f}s",flush=True)
    return r
if __name__=="__main__":
    for tag,a in (("_pos",.10),("_neg",-.10),("_null",0.)):
        S.write_files(D,np.random.default_rng(7),tiles,seq,e4,pwm,a=a,per_tile=1500,tag=tag)
        r=run(tag,masks=(10,7,8,15) if tag=="_pos" else (10,))
    print("top-level keys",list(r)); print("any verdict key:",[k for k in json.dumps(r).split('"') if "verdict" in k][:5])
    print("---- plausible loader mistakes on the +signal file")
    run("_pos",shift=1); run("_pos",shift=5); run("_pos",chrom_order=sorted(S.CH)); run("_pos",raw_offset=True)

    print("RSS GB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
