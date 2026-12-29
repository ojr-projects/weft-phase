import sys,json,errno,shutil; from pathlib import Path
W=Path("/tmp/claude-1000/s/540458332330/scratchpad/audit42d"); sys.path.insert(0,str(W/"new"))
from investigations.tree_of_life import exp_a_order4_runner as r
import numpy as np
pipe=r.pipe; which=sys.argv[1]; d=W/"syn/neg"; o=W/"crash"/which; shutil.rmtree(o,ignore_errors=True); o.mkdir(parents=True)
def boom(*a,**k): raise RuntimeError("AUDIT_BOOM")
if which=="gate": pipe.evaluate_order4_gates=boom
if which=="border": pipe.evaluate_border_recovery_gate=boom
if which=="verdict": pipe.compute_order4_verdict=boom
if which=="enospc":
    def sv(fh,**k): fh.write(b"x"*1000); raise OSError(errno.ENOSPC,"No space left on device")
    r.np.savez_compressed=sv
if which=="stale":
    (o/"evidence").mkdir(); (o/"ck").mkdir(); (o/"evidence/mask_pm10.npz").write_bytes(b"old"); (o/"evidence/mask_pm99.npz").write_bytes(b"old"); (o/"out.json").write_text("{}"); (o/"ck/mask_pm15.json").write_text('{"stale":1}')
    pipe.evaluate_order4_gates=boom
if which in("nonconv","nan"):
    f=pipe._fit_multinomial_with_block_influence
    def g(*a,**k):
        x=dict(f(*a,**k)); x["converged"]=False
        if which=="nan": x["beta_f0"]=float("nan"); x["se_block"]=float("nan"); x["p_block"]=float("nan"); x["psi_block"]=x["psi_block"]*np.nan
        return x
    pipe._fit_multinomial_with_block_influence=g
g=json.load(open(W/"syn/g.json"))
try:
    R=r.execute_order4_run(synthetic_test_mode=True,lock_path=d/"lock_new.json",receipt_path=o/"r.json",checkpoint_dir=o/"ck",out_json_path=o/"out.json",cache_dir=d/"cache",fasta_path=Path(g["fasta_path"]),opp_json_path=Path(g["opp_json_path"]),masks=(10,15),n_boot=2000,verbose=False)
    print(which,"completed",R["verdict"]["verdict"],R["verdict"]["sub_label"],R["verdict"]["summary_text"][:300])
except BaseException as e: print(which,"raised",type(e).__name__,e)
print("   receipt",json.loads((o/"r.json").read_text())["status"],"files",sorted((str(p.relative_to(o)),p.stat().st_size) for p in o.rglob("*") if p.is_file())[:14],"crashlog evidence",json.loads((o/"ck/crash_log.json").read_text())["completed_evidence_before_crash"].keys() if (o/"ck/crash_log.json").exists() else None)
