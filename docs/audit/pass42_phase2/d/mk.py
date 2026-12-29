import sys,json
from pathlib import Path
W=Path("/tmp/claude-1000/s/540458332330/scratchpad/audit42d"); side=sys.argv[1]; root=W/side
sys.path.insert(0,str(root/"tests")); sys.path.insert(0,str(root)); 
import test_exp_a_order4_runner as t
if side=="new":
    b=W/"syn"; b.mkdir()
    g=t._build_synthetic_genome_fixture(b,n_blocks_per_chr=20,conc_tpb=4,outer_tpb=3,seed=42001)
    S=dict(pos=dict(a_bio=.08),neg=dict(a_bio=-.08),null=dict(),sym=dict(g_left=.12,g_right=.12),mix=dict(a_bio=.0296,g_left=.0447,g_right=.0447),mixA=dict(a_bio=.07,g_left=.022,g_right=.022),pos2=dict(a_bio=.055),neg2=dict(a_bio=-.05,g_left=-.03,g_right=-.03))
    for i,(k,kw) in enumerate(S.items()):
        t._write_scenario_events(g,b/k,per_tile_raw=1400,seed=900+i,masks=(10,7,8,15) if k=="pos" else (10,15),n_boot=2000,**kw)
        (b/k/"synthetic_execution_lock.json").rename(b/k/"lock_new.json")
    json.dump({k:str(v) for k,v in g.items() if k.endswith("path")},open(b/"g.json","w"))
else:
    r=t.runner; b=W/"syn"; g=json.load(open(b/"g.json"))
    for d in sorted(p for p in b.iterdir() if (p/"cache").is_dir() and (p/"lock_new.json").exists()):
        m=r.build_execution_lock_manifest(pre_registration_pass="AUDIT42_SYNTHETIC",cache_dir=d/"cache",fasta_path=Path(g["fasta_path"]),opp_json_path=Path(g["opp_json_path"]),w22_report_path=None,masks=(10,7,8,15) if d.name=="pos" else (10,15),n_boot=2000)
        json.dump(m,open(d/"lock_old.json","w"))
