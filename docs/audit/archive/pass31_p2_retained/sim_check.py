"""Pass 31 auditor check of the P2 retained-species FREEZE (490ae21). SIMULATED events only.

Real events are used only as gene-by-branch totals and trinucleotide rates, through the builder's own phase-blind baseline.
They are never paired with phase. Usage (repo root): python -B docs/audit/pass31_p2_retained/sim_check.py {null|scan} N_DRAWS OUT.json
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import json, sys, time
sys.path[:0] = [".", "investigations/rotational_origin"]
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import stage2_p2_retained_feasibility as B


def state():
    d = B._build_or_load_data(); g, c = d["gene_is_gbm"], d["gene_cov_raw"]; w, _ = B._fit_overlap_weights(c, g)
    a, gs, gam = B._estimate_phase_blind_baseline(d, w); gi = d["site_gene_idx"]
    return dict(n_sites=gi.size, gene_idx=gi, branch=d["site_branch"], tri=d["site_tri"], z_f0=d["phase_f0_pm5"], z_grid=d["phase_grid_pm5"],
                gene_is_gbm=g, site_gbm=g[gi].astype(float), gene_cov_std=(c - c.mean(0)) / c.std(0), gene_cov_raw=c, gene_weights=w,
                alpha_site=a, gamma_site=gs, b_warm=np.array([0, 0, *gam[1:], 0, 0, 0, 0], float))


if __name__ == "__main__":
    mode, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; t = time.time(); st = state()
    jobs = [(910000 + i, 0., 0., False, None) for i in range(n)] if mode == "null" else [(920000 + i, 0., b, True, None) for b in (.26, .40) for i in range(n)]
    with ProcessPoolExecutor(9, initializer=B._init_sim_worker, initargs=(st,)) as ex: r = list(ex.map(B._sim_one_draw, jobs))
    json.dump([dict(x, beta=j[2]) for x, j in zip(r, jobs)], open(out, "w")); print(mode, "seconds", round(time.time() - t))
    for b in sorted({j[2] for j in jobs}):
        q = [x for x, j in zip(r, jobs) if j[2] == b]; z = np.array([abs(x["beta_diff"] - b) / x["se_diff"] for x in q]); bd = np.array([x["beta_diff"] for x in q]); se = np.array([x["se_diff"] for x in q])
        print(f"beta {b}: draws {len(q)}, outside own 95% interval {np.mean(z >= 1.96):.3f} {B._clopper_pearson(int((z >= 1.96).sum()), len(q))}, 95th percentile of |z| {np.quantile(z, .95):.3f}, SD {bd.std():.4f}, median SE {np.median(se):.4f}, rule A pass {np.mean((abs(bd) + 1.96 * se) < .26):.3f}")
        if "r_nb" in q[0]: k = sum(x["pass_rule_b"] for x in q); print("  rule B passes", k, "of", len(q), B._clopper_pearson(k, len(q)), "median R_nb", round(float(np.median([x["r_nb"] for x in q])), 2))
