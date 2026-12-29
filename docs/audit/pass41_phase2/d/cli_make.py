import sys,json,importlib.util as iu
from pathlib import Path
sp=iu.spec_from_file_location("tr","/home/oliver/code/weft-phase/tests/test_exp_a_order4_runner.py"); t=iu.module_from_spec(sp); sp.loader.exec_module(t)
b=Path("cli"); b.mkdir(exist_ok=True); g=t._build_synthetic_genome_fixture(b.resolve(),n_blocks_per_chr=12,conc_tpb=4,outer_tpb=3,seed=41001)
for nm,kw in dict(pos=dict(a_bio=.08),neg=dict(a_bio=-.08),null=dict(),sym=dict(g_left=.12,g_right=.12),mix=dict(a_bio=.0296,g_left=.0447,g_right=.0447)).items():
    t._write_scenario_events(g,(b/nm).resolve(),per_tile_raw=1800,seed=500+len(nm)+ord(nm[0]),masks=(10,15),n_boot=2000,**kw)
