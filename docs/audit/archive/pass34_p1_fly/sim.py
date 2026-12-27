"""Pass 34: fresh-seed simulations on the auditor's Tree C design, builder's scorer, SIMULATED outcomes only. Usage: python -B sim.py WORKDIR JOB WORKERS"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, pickle, json, time, multiprocessing
from pathlib import Path
import numpy as np
sys.path[:0] = [".", "investigations/rotational_origin"]
import stage2_p1_fly_feasibility as S
KEEP = ("label", "n_draws", "n_nonconv", "mean_delta_f0", "emp_sd_delta_f0", "mean_se_cl_f0", "interval_fpr_or_reject", "interval_ci95", "positive_ci_rate", "median_r_nb", "detection_k", "detection_rate", "detection_ci95")
def own_fit(p, m, k, y):
    """Independent weighted conditional logit (sparse matrices, plain Newton, block sandwich)."""
    import scipy.sparse as sp
    n, q = p["n_opts"], p["p_nuis"]; st = np.repeat(np.arange(p["n_sets"]), np.diff(p["set_ptr"])); r = np.arange(n); t = p["t_set"][st]
    X = sum(sp.csr_matrix((np.ones((c >= 0).sum()), (r[c >= 0], c[c >= 0])), (n, q)) for c in (p["cat1"], p["cat2"], p["cat3"]))
    X = sp.hstack([X, sp.csr_matrix(np.c_[m, t * m])]).tocsr(); A = sp.csr_matrix((np.ones(n), (st, r)), (p["n_sets"], n)); th = np.zeros(q + 2); R = np.r_[np.full(q, S.RIDGE_NUIS), 0, 0]; w = p["w_set"]
    for _ in range(40):
        e = X @ th + p["off"]; mx = np.maximum.reduceat(e, p["set_ptr"][:-1]); pr = np.exp(e - mx[st]); pr /= (A @ pr)[st]
        res = w[st] * (y - k[st] * pr); mu = (A @ X.multiply(pr[:, None]).tocsr()).toarray(); H = (X.T @ X.multiply((w[st] * k[st] * pr)[:, None]).tocsr()).toarray() - mu.T @ (mu * (w * k)[:, None]) + np.diag(R)
        step = np.linalg.solve(H, X.T @ res - R * th); th += step
        if abs(step).max() < 1e-10: break
    e = X @ th + p["off"]; mx = np.maximum.reduceat(e, p["set_ptr"][:-1]); pr = np.exp(e - mx[st]); pr /= (A @ pr)[st]; U = (A @ X.multiply((w[st] * (y - k[st] * pr))[:, None]).tocsr()).toarray()
    G = np.zeros((p["n_blocks"], q + 2)); np.add.at(G, p["block_id"], U); used = np.unique(p["block_id"][k > 0]).size; Hi = np.linalg.inv(H); V = Hi @ (G.T @ G) @ Hi * used / (used - 1); return th[-1], V[-1, -1] ** .5
if __name__ == "__main__":
    W, job, nw = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]); S.C_SO = W / f"sim_{job}.so"; lib = S.build_and_load_c_solver(); p, M, ok, r = pickle.load(open(W / "design.pkl", "rb")); t = time.time()
    if job == "solver":
        for f, seed in ((0, 9001), (S.IDX_GRID_8P0, 9002)):
            sc = S.simulate_choices_pooled(p, r, ok, M[0], 0., .2, 0., np.random.default_rng(seed), seed, "check"); mm = M[[0, f]].copy(order="C"); S.ON_BAND_MASK = S.SIDE_BAND_MASK = np.array([True])
            b = [np.zeros(2) for _ in range(4)]; rc = np.zeros(2, np.int32); I, D = S.ctypes.POINTER(S.ctypes.c_int), S.ctypes.POINTER(S.ctypes.c_double); a = lambda z, T: z.ctypes.data_as(T)
            lib.scan_freqs_clogit(2, p["n_sets"], p["n_blocks"], p["p_nuis"], S.MAX_NEWTON_ITER, S.NEWTON_TOL, S.RIDGE_NUIS, a(p["set_ptr"], I), a(p["block_id"], I), a(p["w_set"], D), a(sc.k_set, D), a(sc.y_opt, D), a(p["off"], D), a(p["cat1"], I), a(p["cat2"], I), a(p["cat3"], I), a(p["t_set"], D), a(mm, D), a(ok.astype(np.int32), I), *[a(z, D) for z in b], a(rc, I))
            print("freq", f, "C delta, se", b[1][1], b[2][1], "| own", *own_fit(p, M[f] * (ok > 0), sc.k_set, sc.y_opt), "rc", rc, flush=True)
        sys.exit()
    if job == "calib": M = np.ascontiguousarray(M[[0, 0]]); S.ON_BAND_MASK = S.SIDE_BAND_MASK = np.array([True])  # interval only, no period scan
    S._WORKER_STATE.update(packed=p, m_std=np.ascontiguousarray(M, float), valid_opt=np.ascontiguousarray(ok, np.int32), opt_r_all=r)
    J = {"calib": (("null, interval only", 3000, 3401, -1, 0., 0., 0.), ("equal maintenance 0.40, interval only", 3000, 3402, 0, .4, 0., 0.)), "power": (("true 0.20", 400, 3403, 0, 0., .2, 0.),), "dilute": (("true 0.16", 200, 3404, 0, 0., .16, 0.),)}[job]
    with S.ProcessPoolExecutor(nw, mp_context=multiprocessing.get_context("fork"), initializer=S._init_sim_worker_cdll) as ex:
        for a in J: q = S._summarize_scenario(a[0], S._run_scenario_parallel(ex, *a), 1.96); print(json.dumps({k: q[k] for k in KEEP}), round(time.time() - t), "s", flush=True)
