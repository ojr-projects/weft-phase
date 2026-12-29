import sys,copy,json;sys.path.insert(0,'/home/oliver/code/weft-phase')
from pathlib import Path
import tests.test_plot_exp_a_order4_stipulation_s1 as t
s=t.s1plot
for k in ("PASS","AMBIGUOUS"):
    s.render_order4_stipulation_s1_plot(t._make_synthetic_order4_payload(k),Path(f'me/{k}.png'),dpi=100)
# inconsistent payload: verdict PASS yet primary gates all fail
p=t._make_synthetic_order4_payload("FAIL"); q=t._make_synthetic_order4_payload("PASS"); p["verdict"]=q["verdict"]
try: s.validate_order4_payload(p); print("contradictory verdict/gates accepted")
except Exception as e: print("rejected",e)
del q["loader_diagnostics"]
try: s.validate_order4_payload(q); print("missing loader diagnostics accepted")
except Exception as e: print("rej",e)
