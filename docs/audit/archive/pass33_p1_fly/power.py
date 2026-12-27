"""Pass 33: the skipped detection simulation, using the builder's scorer on SIMULATED tip changes. Usage: python -B power.py WORKDIR DESIGN DRAWS WORKERS"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, pickle, time, json
from pathlib import Path
sys.path[:0] = [".", "investigations/rotational_origin"]
import stage2_p1_fly_feasibility as S
if __name__ == "__main__":
    W, d, n = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]); S.C_SO = W / "clogit.so"; S.build_and_load_c_solver(); p, M, ok, r = pickle.load(open(W / "designs.pkl", "rb"))[d]; t = time.time()
    with S.ProcessPoolExecutor(int(sys.argv[4]), initializer=S._init_sim_worker, initargs=(p, M, ok, r)) as ex:
        for name, seed, f, delta, sd in (("true 0.20", 331, 0, .2, 0.), ("no effect", 333, -1, 0., 0.), ("false 11.5 bp 0.40", 334, S.IDX_GRID_11P5, .4, 0.), ("false 8 bp 0.40", 335, S.IDX_GRID_8P0, .4, 0.), ("true 0.20 varying by block", 336, 0, .2, .2)):
            q = S._summarize_scenario(name, S._run_scenario_parallel(ex, name, n, seed, f, 0., delta, sd), 1.96); print(d, json.dumps({k: q[k] for k in ("label", "n_draws", "n_nonconv", "mean_hit_sets", "mean_delta_f0", "emp_sd_delta_f0", "mean_se_cl_f0", "interval_fpr_or_reject", "positive_ci_rate", "median_r_nb", "detection_rate", "detection_ci95")}), flush=True)
    print("seconds", round(time.time() - t))
