"""Pass 35: SIMULATED outcomes only, builder's scorer, strict-option Tree C design. Error law is the design's section 4 (genuine OR zero-effect hit).
Usage: python -B sim.py WORKDIR WORKERS [FIRST_JOB]"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, pickle, json, time, multiprocessing
from pathlib import Path
import numpy as np
sys.path[:0] = [".", "investigations/rotational_origin"]
import stage2_p1_fly_feasibility as S
G = {}
def neff(p, r, w):
    ph = 1 - np.exp(np.add.reduceat(np.log1p(-r), p["set_ptr"][:-1])); t = p["t_set"] == 1
    return [round(float((w[k] * ph[k]).sum() ** 2 / (w[k] ** 2 * ph[k]).sum()), 1) for k in (t, ~t)]
def task(a):
    seed, scale, fi, delta, e, mis, arm = a; p, M, ok, r0, gd, w = G["d"]; rng = np.random.default_rng(seed); st = G["st"]; sp = p["set_ptr"][:-1]
    r = np.clip(r0 * scale, 0, .5) * ok; t = p["t_set"].copy(); d = np.where(rng.random(t.size) < mis, 0., delta) * t
    wt = r * np.exp(d[st] * M[fi]) * np.where((t[st] == 1) & (gd == 0), arm, 1.); eb = np.add.reduceat(wt, sp) / np.maximum(np.add.reduceat(r, sp), 1e-300)
    pg = np.clip((1 - e) * wt / eb[st], 0, .99); y = ((rng.random(r.size) < pg) | (rng.random(r.size) < e * r)).astype(float)
    return S.score_simulated_draw_c(G["lib"], p, M[:64], ok, S.SimulatedChoices(np.add.reduceat(y, sp), y, seed, "p35"))
def init(): G["lib"] = S.build_and_load_c_solver()
if __name__ == "__main__":
    W = Path(sys.argv[1]); S.C_SO = W / "sim35.so"; S.build_and_load_c_solver(); p, M, ok, r, gd, w = pickle.load(open(W / "design35.pkl", "rb"))
    M = np.ascontiguousarray(M, float); ok = np.ascontiguousarray(ok, np.int32); G.update(d=(p, M, ok, r, gd, w), st=np.repeat(np.arange(p["n_sets"]), np.diff(p["set_ptr"])))
    tgt = lambda n: min(np.linspace(.2, 2.5, 231), key=lambda s: abs(np.mean(neff(p, np.clip(r * s, 0, .5), w)) - n))
    s650, s300, s1100, s1300 = map(tgt, (650, 300, 1100, 1300))
    J = [("true 0.20, 10% errors, legacy information", 400, 1, 0, .2, .1, 0, 1), ("true 0.20, 10% errors, N_eff 650 (top of design's range)", 200, s650, 0, .2, .1, 0, 1), ("true 0.20, 10% errors, N_eff 300 (bottom)", 200, s300, 0, .2, .1, 0, 1),
         ("true 0.20, 10% errors, N_eff 1100", 200, s1100, 0, .2, .1, 0, 1), ("true 0.20, 10% errors, N_eff 1300", 200, s1300, 0, .2, .1, 0, 1),
         ("true 0.20, no errors, 40% of stem changes misplaced", 200, 1, 0, .2, 0, .4, 1)] + [(f"false 0.40 at {P} bp (gap in the grid)", 200, 1, i, .4, 0, 0, 1) for i, P in ((64, 9.5), (65, 11.0))] + [("no period effect, losses favour AT->GC 1.3x", 200, 1, 0, 0, 0, 0, 1.3)]
    print("grid periods 9-12:", sorted(round(float(x), 2) for x in S.GRID_PERIODS if 9 <= x <= 12)); t0 = time.time(); ctx = multiprocessing.get_context("fork")
    with S.ProcessPoolExecutor(int(sys.argv[2]), mp_context=ctx, initializer=init) as ex:
        for i, (lab, n, sc, *a) in enumerate(J):
            if i < int((sys.argv + [0])[3]): continue
            seeds = [int(z.generate_state(1)[0]) for z in np.random.SeedSequence(35000 + i).spawn(n)]; q = S._summarize_scenario(lab, list(ex.map(task, [(z, sc, *a) for z in seeds], chunksize=2)), 1.96)
            print(json.dumps({"n_eff_hit": neff(p, np.clip(r * sc, 0, .5), w), **{k: q[k] for k in ("label", "n_draws", "n_nonconv", "mean_delta_f0", "mean_se_cl_f0", "positive_ci_rate", "median_r_nb", "detection_k", "detection_rate", "detection_ci95")}}), round(time.time() - t0), "s", flush=True)
