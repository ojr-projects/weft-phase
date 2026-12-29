import subprocess,shutil,os,sys
from concurrent.futures import ThreadPoolExecutor
S=os.environ['S']; R=os.environ['R']
C='clustered_cv.py';L='likelihood.py';P='projector.py'
M=[
('full_leak_train_on_all',C,"        tr_ds, tr_rows = dataset.subset_sets(fld.train_idx)\n        va_ds, va_rows = dataset.subset_sets(fld.val_idx)\n\n        need_inner","        tr_ds, tr_rows = dataset.subset_sets(np.arange(n_sets))\n        va_ds, va_rows = dataset.subset_sets(fld.val_idx)\n\n        need_inner"),
('standardise_on_all',C,"        std_n = InFoldStandardizer().fit(tr_ds, X0[tr_rows], family=family)\n        std_z = InFoldStandardizer().fit(tr_ds, Zt[tr_rows], family=family)\n        std_p","        std_n = InFoldStandardizer().fit(dataset, X0, family=family)\n        std_z = InFoldStandardizer().fit(dataset, Zt, family=family)\n        std_p"),
('frozen_rival',C,"    win_idx_boot = np.argmax(riv_boot, axis=1)","    win_idx_boot = np.full(n_boot, best_riv_idx)"),
('no_embargo',C,"        if buffer_bp > 0.0:\n            val_coords","        if False:\n            val_coords"),
('no_linkage',C,"    if linkage_ids is not None:\n        link_first","    if False:\n        link_first"),
('studentized_wrong_tail',C,"q_stud = float(np.quantile(t_max_boot, 1.0 - alpha))","q_stud = float(np.quantile(t_max_boot, alpha))"),
('no_simultaneity',C,"        t_max_boot = np.max(z_mat, axis=1)","        t_max_boot = z_mat[:, 0]"),
('cgm_drop_cell',C,"v_raw = 0.5 * ((v_plant + v_block - v_cell) + (v_plant + v_block - v_cell).T)","v_raw = 0.5 * ((v_plant + v_block) + (v_plant + v_block).T)"),
('hotelling_to_t',C,"    contains_zero = t2 <= crit_sq\n","    crit_sq = float(chi2.ppf(1.0 - alpha, df=1))\n    contains_zero = t2 <= crit_sq\n"),
('oof_flip_unclustered',C,"        d_arr,\n        block_ids,\n        axis_name=\"block\"","        d_arr,\n        list(range(d_arr.size)),\n        axis_name=\"block\""),
('model3_penalty_ignored',C,"np.full(Xp_tr.shape[1], l2_p, dtype=np.float64)","np.full(Xp_tr.shape[1], 1e-9, dtype=np.float64)"),
('interaction_no_main_refit',L,"X_null_f = np.hstack([X0, Zm]) if X0.shape[1] > 0 else Zm","X_null_f = X0"),
('separate_minima_ratio',L,"    lam_min = float(np.min(np.linalg.eigvalsh(scaled)))","    lam_min = float(np.linalg.eigvalsh(symr)[0] / ev0[0])"),
('identity_metric_orth',L,"            proj_coef = i_zx @ self.info_xx_pinv  # (q, p)","            proj_coef = (z_arr.T @ self.X0) @ np.linalg.pinv(self.X0.T @ self.X0)"),
('score_raw_info',L,"        res_rank, _, _, i_res_pinv = _symmetric_rank_and_pinv(i_res, rcond=self.rcond)","        res_rank, _, _, i_res_pinv = _symmetric_rank_and_pinv(i_zz, rcond=self.rcond)"),
('no_complement',L,"    complement = k > (m - k)","    complement = False"),
('one_sided_step_mask',P,"return base_ok[..., :-1] & base_ok[..., 1:]","return base_ok[..., :-1]"),
('no_nyquist',P,"    is_nyquist = np.abs(fr - 0.5) < nyquist_tol","    is_nyquist = np.zeros(nf, dtype=bool)"),
('no_quadratic',P,"np.ones(m, dtype=np.float64), u_m, u_m * u_m]","np.ones(m, dtype=np.float64), u_m, u_m**3]"),
('boxcar_taper',P,"        w_full = dpss0_taper(l_axis, nw=nw)","        w_full = np.ones(l_axis)"),
]
def run(x):
    n,f,a,b=x; d=f"{S}/mut/{n}"; shutil.rmtree(d,ignore_errors=True); shutil.copytree(f"{S}/new",d)
    p=f"{d}/investigations/tree_of_life/choice_lab/{f}"; s=open(p).read(); 
    if s.count(a)!=1 and not n.startswith('LAST_'): return n,'NOMATCH',[s.count(a)]
    q=s.rindex(a); s=s[:q]+b+s[q+len(a):]
    open(p,'w').write(s)
    e=dict(os.environ,PYTHONPATH=f"{d}:{R}/rust/corduroy-py/python:{R}")
    t="tests/test_choice_projector.py" if f==P else "tests/test_choice_likelihood.py"
    r=subprocess.run([os.environ['PY'],'-O','-m','unittest',t],cwd=d,env=e,capture_output=True,text=True).stderr
    fails=[l.split()[1] for l in r.splitlines() if l.startswith(('FAIL:','ERROR:'))]
    return n,"CAUGHT" if fails else "SURVIVED",fails
with ThreadPoolExecutor(3) as ex:
    for r in ex.map(run,M): print(*r,flush=True)
