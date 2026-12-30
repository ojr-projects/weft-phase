"""Pass 46: does the committed suite notice each new safeguard being removed? Scratch copies only. usage: mut46.py <new scratch dir>"""
import sys,shutil,subprocess,pathlib
from concurrent.futures import ThreadPoolExecutor
root=pathlib.Path('.').resolve(); out=pathlib.Path(sys.argv[1]); K='investigations/tree_of_life/pos_lab/array_fit.py'; T='tests.test_pos_lab_array_fit.TestPosLabArrayFit.'
A,B=T+'test_steer237_smooth_rival_and_nrl_boundary_withholding',T+'test_steer238_tss_opposite_barrier_projection_p_minus1_calibrated'
M=[('CONTROL','from __future__ import annotations','from __future__ import annotations'),
('TSS NRL-boundary withholding removed','    if status_nrl == "UNRESOLVED_BOUNDARY":\n        status = ','    if False:\n        status = '),
('TSS smooth-rival gate removed','elif any_side and delta_r2_smooth < float(min_delta_r2_smooth):','elif False:'),
('Q2 boundary withholding removed','"UNRESOLVED_NRL_BOUNDARY" if status_q3 == "UNRESOLVED_BOUNDARY" else (','"X" if False else ('),
('Q2 smooth-rival gate removed','if (q2_ok and status_q3 != "RESOLVED" and delta_r2_smooth < float(min_delta_r2_smooth))','if False'),
('opposite-barrier projection removed (-1)','side_mask=(x <= 0.0), nuis_basis=ep)','side_mask=(x <= 0.0))')]
def run(i):
    nm,a,b=M[i]; d=out/f'm{i}'; d.mkdir(parents=True)
    for k in ('pos_lab','choice_lab'): shutil.copytree(root/'investigations/tree_of_life'/k,d/'investigations/tree_of_life'/k,ignore=shutil.ignore_patterns('__pycache__','*.npz','*.tsv*'))
    shutil.copytree(root/'tests',d/'tests')
    for p in ('investigations','investigations/tree_of_life'):
        q=root/p/'__init__.py'
        if q.exists(): shutil.copy(q,d/p/'__init__.py')
    s=(d/K).read_text()
    if s.count(a)!=1: return f'{nm}: PATTERN COUNT {s.count(a)}'
    (d/K).write_text(s.replace(a,b,1)); r=[]
    for t in (A,B):
        p=subprocess.run([sys.executable,'-O','-c',"import sys,unittest,investigations.tree_of_life.pos_lab as m; print(m.__file__,file=sys.stderr); unittest.main(module=None,argv=['x',sys.argv[1]])",t],cwd=d,capture_output=True,text=True)
        r.append(('pass' if p.returncode==0 else 'FAIL')+('' if str(d) in p.stderr else ' WRONG-PATH'))
    return f'{nm}: steer237 test {r[0]}, steer238 test {r[1]}'
with ThreadPoolExecutor(6) as e: print('\n'.join(e.map(run,range(len(M)))))
