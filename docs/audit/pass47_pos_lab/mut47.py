"""Pass 47: do the committed tests notice each per-side, negative-NFR and Steer-237/238 safeguard being removed? Scratch copies only. usage: mut47.py <new scratch dir>"""
import sys,shutil,subprocess,pathlib
from concurrent.futures import ThreadPoolExecutor
root=pathlib.Path('.').resolve(); out=pathlib.Path(sys.argv[1]); K='investigations/tree_of_life/pos_lab/'; T='tests.test_pos_lab_array_fit.TestPosLabArrayFit.'
TS=dict(s237=T+'test_steer237_smooth_rival_and_nrl_boundary_withholding',s238=T+'test_steer238_tss_opposite_barrier_projection_p_minus1_calibrated',s241=T+'test_steer241_per_side_smooth_rival_and_negative_nfr_guard')
A='array_fit.py'; R='profiles.py'
M=[('CONTROL',A,'from __future__ import annotations','from __future__ import annotations'),
('TSS NRL-boundary withholding removed',A,'    if status_nrl == "UNRESOLVED_BOUNDARY":\n        status = ','    if False:\n        status = '),
('TSS global smooth-rival gate removed',A,'elif any_side and delta_r2_smooth < float(min_delta_r2_smooth):','elif False:'),
('Q2 boundary withholding removed',A,'"UNRESOLVED_NRL_BOUNDARY" if status_q3 == "UNRESOLVED_BOUNDARY" else (','"X" if False else ('),
('Q2 smooth-rival gate removed',A,'if (q2_ok and status_q3 != "RESOLVED" and delta_r2_smooth < float(min_delta_r2_smooth))','if False'),
('opposite-barrier projection removed (-1)',A,'side_mask=(x <= 0.0), nuis_basis=ep)','side_mask=(x <= 0.0))'),
('per-side +1 gate removed',A,'if status_p1 == "RESOLVED" and delta_r2_smooth_p1 < float(min_delta_r2_smooth_side):','if False:'),
('per-side -1 gate removed',A,'if status_m1 == "RESOLVED" and delta_r2_smooth_m1 < float(min_delta_r2_smooth_side):','if False:'),
('kept array ignored for +1',A,'channels, keep_basis=em)','channels)'),
('kept array ignored for -1',A,'channels, keep_basis=ep)','channels)'),
('wrong array kept for +1',A,'channels, keep_basis=em)','channels, keep_basis=ep)'),
('wrong array kept for -1',A,'channels, keep_basis=ep)','channels, keep_basis=em)'),
('negative-NFR refusal removed',A,'"UNRESOLVED_NEGATIVE_NFR" if nfr_est < 0.0 else ','"X" if False else '),
('NRL withdrawal after side failure removed',A,'if status_nrl == "RESOLVED" and ((status_p1','if False and ((status_p1'),
('dome not made orthogonal to kept array',R,'ec = ec - (ec @ uk)[:, None] * uk[None, :]','ec = ec')]
def run(i):
    nm,fn,a,b=M[i]; d=out/f'm{i}'; d.mkdir(parents=True)
    for k in ('pos_lab','choice_lab'): shutil.copytree(root/'investigations/tree_of_life'/k,d/'investigations/tree_of_life'/k,ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copytree(root/'tests',d/'tests',ignore=shutil.ignore_patterns('__pycache__'))
    for p in ('investigations','investigations/tree_of_life'):
        q=root/p/'__init__.py'
        if q.exists(): shutil.copy(q,d/p/'__init__.py')
    s=(d/K/fn).read_text()
    if s.count(a)!=1: return f'{nm}: PATTERN COUNT {s.count(a)}'
    (d/K/fn).write_text(s.replace(a,b,1)); r=[]
    for n,t in TS.items():
        p=subprocess.run([sys.executable,'-O','-c',"import sys,unittest,investigations.tree_of_life.pos_lab as m; print(m.__file__,file=sys.stderr); unittest.main(module=None,argv=['x',sys.argv[1]])",t],cwd=d,capture_output=True,text=True)
        r.append(n+(' pass' if p.returncode==0 else ' FAIL')+('' if str(d) in p.stderr else ' WRONG-PATH')+(' ERROR' if 'errors=' in p.stderr else ''))
    return f'{nm}: '+', '.join(r)
with ThreadPoolExecutor(15) as e: print('\n'.join(e.map(run,range(len(M)))))
