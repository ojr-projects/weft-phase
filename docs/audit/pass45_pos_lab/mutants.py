"""Pass 45: mutation test. Each mutant is applied to a scratch copy of the package, never the repo."""
import sys, os, shutil, subprocess, pathlib
from concurrent.futures import ThreadPoolExecutor
root=pathlib.Path('.').resolve(); out=pathlib.Path(sys.argv[1]); K='investigations/tree_of_life/pos_lab/'
M=[
('CONTROL unmutated dsp','__init__.py','from __future__ import annotations','from __future__ import annotations','dsp'),
('CONTROL unmutated array_fit','__init__.py','from __future__ import annotations','from __future__ import annotations','array_fit'),
('CONTROL unmutated self_calibrate','__init__.py','from __future__ import annotations','from __future__ import annotations','self_calibrate'),
('CONTROL unmutated inference_bounds','__init__.py','from __future__ import annotations','from __future__ import annotations','inference_bounds'),
('F1 overlap merge removed','masking_gls.py','if merged and lo <= merged[-1][1]:\n                    merged[-1]','if False:\n                    merged[-1]','dsp'),
('F2 finite guard removed','incoh_power.py','np.where(np.isfinite(psb) & (psb > 0.0), psb, 0.0)','np.maximum(psb, 0.0)','dsp'),
('F3 twin blocks ignored','profiles.py','if stft_tw is not None and stft_tw.z_per_event is not None and stft_tw.p_per_event_norm is not None:','if False:','array_fit'),
('F4a array start-loss guard removed','array_fit.py','if st_l < best_loss:\n            best_loss, best_p = st_l, (_wrap','if False:\n            best_loss, best_p = st_l, (_wrap','array_fit'),
('F4b array local d basin removed','array_fit.py','(st[0] - 0.30 * st[1], st[0] + 0.30 * st[1])','(-0.55 * nrl_bounds[1], 0.55 * nrl_bounds[1])','array_fit'),
('F4c TSS start-loss guard removed','array_fit.py','if st_l < best_loss:\n            best_loss, best_p = st_l, st\n','if False:\n            best_loss, best_p = st_l, st\n','array_fit'),
('F4d TSS local basin removed','array_fit.py','(max(d_plus1_bounds[0], st[0] - 25.0), min(d_plus1_bounds[1], st[0] + 25.0))','d_plus1_bounds','array_fit'),
('quadratic detrend ignored','masking_gls.py','self.w * (self.u ** 2)','self.w * 0.0','dsp'),
('STFT phase rotation sign','masking_gls.py','np.exp(-2j * np.pi * offs','np.exp(2j * np.pi * offs','dsp'),
('KM 1/f^2 row dropped','incoh_power.py','rows.append(1.0 / (abs_f * abs_f))','rows.append(1.0 / abs_f)','dsp'),
('KM floor removed','incoh_power.py','triggered = (~np.isfinite(s_bg_km_raw)) | (s_bg_km_raw <= floor_val) | (mean_sb <= float(eps))','triggered = np.zeros_like(floor_val, dtype=bool)','dsp'),
('Q1 linker sign','profiles.py','cb = c_b - l_b','cb = l_b - c_b','array_fit'),
('Q2 permutation p always 0','array_fit.py','return float((1 + int(np.sum(perm >= obs))) / (int(perm.size) + 1))','return 0.0','array_fit'),
('Q2 CI-width gate removed','array_fit.py','profile_snr >= snr_min and (d_ci[1] - d_ci[0]) <= max_d_ci_width_bp','profile_snr >= snr_min','array_fit'),
('Q3 gamma and dR2 gate removed','array_fit.py','q3_core_ok = q2_ok and g_hat >= gamma_min and (r2_joint - r2_single) >= 0.04','q3_core_ok = q2_ok','array_fit'),
('TSS +1 p gate removed','array_fit.py','p1_sig = p_plus1 <= alpha and rot_p_ok','p1_sig = rot_p_ok','array_fit'),
('TSS -1 p gate removed','array_fit.py','m1_sig = p_minus1 <= alpha and rot_m_ok','m1_sig = rot_m_ok','array_fit'),
('TSS -1 all gates removed','array_fit.py','m1_sig = p_minus1 <= alpha and','m1_sig = True or','array_fit'),
('TSS cross-side projection removed','array_fit.py','side_mask=(x <= 0.0), nuis_basis=ep)','side_mask=(x <= 0.0))','array_fit'),
('TSS -1 boundary gate removed','array_fit.py','if (m1_sig and _is_near_bounds(dm, dm_ci, d_minus1_bounds, boundary_tol_bp))','if False','array_fit'),
('TSS +1 boundary gate removed','array_fit.py','if (p1_sig and _is_near_bounds(dp, dp_ci, d_plus1_bounds, boundary_tol_bp))','if False','array_fit'),
('TSS NRL boundary gate removed','array_fit.py','if (nrl_sig_present and _is_near_bounds(nrl, nrl_ci, nrl_bounds, boundary_tol_bp))','if False','array_fit'),
('Q3 boundary gate removed','array_fit.py','if (nrl_sig_present and nrl_at_bound)','if False','array_fit'),
('no-block guard removed (array)','array_fit.py','    if n_b < 2:\n        nan_ci = (float("nan"), float("nan"))\n        return ArrayFitResult','    if False:\n        nan_ci = (float("nan"), float("nan"))\n        return ArrayFitResult','array_fit'),
('per-event mask ignored','profiles.py','if vm is not None:','if False:','array_fit'),
('p0 invalid guard removed','incoh_power.py','ok_p0 = geom_valid & (~p0_invalid)','ok_p0 = geom_valid','dsp'),
('GC blocks dropped','profiles.py','gc_blk = np.asarray([_center_finite_1d','gc_blk = None if True else np.asarray([_center_finite_1d','array_fit'),
('FASTA entry check removed','self_calibrate.py','if sealed_hits:','if False:','self_calibrate'),
('Fieller identifiability uses F-bar','inference_bounds.py','if t2 <= crit_2df:','if t2 <= _fbar_crit_sq(a, nu):','inference_bounds'),
('Q4 withdrawal default off','array_fit.py','if not allow_unvalidated_experimental:','if False:','array_fit'),
('TSS beta_minus forced','array_fit.py','"beta_minus": bm, "r2"','"beta_minus": 0.0, "r2"','array_fit'),
('Q4 p gate removed','array_fit.py','if p_coh > alpha or coh_snr < coh_snr_min:','if coh_snr < coh_snr_min:','array_fit'),
('RC gauge skipped','self_calibrate.py','w_sym = 0.5 * (w_rot + RC_MATRIX @ np.conj(w_rot))','w_sym = w_rot','self_calibrate'),
('EB weight always 1','self_calibrate.py','alpha_eb = (excess * excess / denom_eb) if (excess > 0.0 and denom_eb > 0.0) else 0.0','alpha_eb = 1.0','self_calibrate'),
('train/eval overlap check removed','self_calibrate.py','eval_set is not None and (dev_set & eval_set)','False and (dev_set & eval_set)','self_calibrate'),
('FASTA chromosome filter removed','self_calibrate.py','if raw_chrom in forbidden_chroms or raw_chrom.lower() in forb_lc or raw_chrom not in allowed_chroms:','if False:','self_calibrate'),
('disk TOST uses one direction','inference_bounds.py','min_s, wp_a = _polish_min(np.argsort(gs)[:3], _mstat)','min_s, wp_a = float(gs[0]), 0.0','inference_bounds'),
('Fieller skips origin check','inference_bounds.py','if t2 <= crit_2df:','if False:','inference_bounds'),
('strand conjugation removed','inference_bounds.py','out[strands == -1] = np.conj(out[strands == -1])','pass','inference_bounds'),
('nuisance projection removed','inference_bounds.py','zp_m = zm - isw[:, None] * (qx @ (qx.T @ (zm * sw[:, None])))','zp_m = zm','inference_bounds'),
('sandwich blocks ignored centring','inference_bounds.py','e_blk = u_blk - w_blk[:, None, None] * u_tot[None, :, :]','e_blk = u_blk','inference_bounds'),
('dispersion fixed at 1','inference_bounds.py','phi = max(1.0, pearson / max(n - r0, 1))','phi = 1.0','inference_bounds'),
]
def go(i):
    nm,f,a,b,t=M[i]; d=out/f'm{i}'; shutil.rmtree(d,ignore_errors=True); (d/K).parent.mkdir(parents=True)
    shutil.copytree(root/K,d/K); shutil.copytree(root/'investigations/tree_of_life/choice_lab',d/'investigations/tree_of_life/choice_lab')
    for p in ('investigations/__init__.py','investigations/tree_of_life/__init__.py'):
        if (root/p).exists(): shutil.copy(root/p,d/p)
    [(d/q).symlink_to(root/q) for q in ('weft_phase','rust','docs','splits','results','data') if (root/q).exists()]
    (d/'tests').mkdir(); [shutil.copy(p,d/'tests') for p in (root/'tests').glob('test_pos_lab*.py')]
    if (root/'tests/__init__.py').exists(): shutil.copy(root/'tests/__init__.py',d/'tests')
    p=d/K/f; s=p.read_text(); n=s.count(a)
    if n<1: return nm,'PATTERN NOT FOUND'
    p.write_text(s.replace(a,b))
    r=subprocess.run([sys.executable,'-O','-m','unittest',f'tests.test_pos_lab_{t}'],cwd=d,capture_output=True,text=True,timeout=240)
    here=[l.split(' ')[1] for l in r.stderr.splitlines() if l.startswith(('FAIL:','ERROR:'))]; (d/'log').write_text(r.stderr)
    return nm,('killed by '+','.join(here)[:110]) if r.returncode else 'SURVIVED'
with ThreadPoolExecutor(12) as ex:
    R=list(ex.map(go,range(len(M))))
for r in R: print(*r,sep=': ')
bad=[r for r in R if r[0].startswith('CONTROL') and r[1]!='SURVIVED']; print('controls failing (must be none):',bad); R=[r for r in R if not r[0].startswith('CONTROL')]
print('killed',sum(r[1].startswith('killed') for r in R),'survived',sum(r[1]=='SURVIVED' for r in R),'of',len(R))
