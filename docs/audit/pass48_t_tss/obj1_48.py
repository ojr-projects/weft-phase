"""Pass 48, Objective 1 probes. usage: obj1_48.py <case>. Builder modules are imported unchanged."""
import json, math, sys
from pathlib import Path
import numpy as np
REPO = Path("/home/oliver/code/weft-phase"); sys.path.insert(0, str(REPO))
import investigations.tree_of_life.t_tss.p4_nulls_and_diagnostics as P
from investigations.tree_of_life.t_tss.guard import SplitGuard
G = SplitGuard(); C = P.load_stage1a_ceilings(); CH = ("spom_sharp", "scer_sharp", "hg38_hela_k562")
CFG = {"spom_sharp": ("spom_sharp", True, True, 10.), "scer_sharp": ("scer_sharp", True, True, 10.), "hg38_hela_k562": ("hg38_hela_chem_k562_anchors_dev", True, False, 5.), "atha_leaf_mono": ("atha_leaf", False, False, 15.), "atha_leaf_core": ("atha_leaf", False, False, 10.)}
def load(a): return P.load_single_species_cohort(a, G, min_window_reads=CFG[a][3], sharp_tss_only=CFG[a][2])
def sub(c, m):
    ix = np.flatnonzero(m); n = m.size
    return {k: ([v[i] for i in ix] if isinstance(v, list) else v[ix] if isinstance(v, np.ndarray) and v.shape[0] == n else v) for k, v in c.items()}
def run(a, c, **kw):
    rt = P.route_from_ceiling(C[CFG[a][0]], is_chemical_calib=CFG[a][1]); core = "core" in a
    kw = {"n_perm": 99, "fit_beta": "beta_frozen" not in kw, "run_rival_scan": False, "regime": "4A", **kw}
    return P.evaluate_single_species_arm(c, model_variant="m2", sigma_meas_bp=rt["sigma_meas_core_bp" if core else "sigma_meas_mono_bp"], a_dw_emp=rt["a_dw_emp_core" if core else "a_dw_emp_mono"], is_chemical_calib=CFG[a][1], **kw)
def show(tag, r):
    ph = math.atan2(r["beta"][-1], r["beta"][-2]); s = r["rival_77_scan"]
    print(f"{tag:46s} N={r['n_promoters']:5d} g={r['mean_g_nats']:+.5f} cv5={r['block_cv5_oof_g_nats']} turn={r['mean_g_turn_nats']:+.5f} reg={r['mean_g_reg_nats']:+.5f} t={r['cluster_se']['t_stat']:+.2f} b4p={r['nulls']['b4_swap_p_one_sided']:.3f} phase={ph:+.3f}" + (f" rank={s['f0_rank_of_all']} f0={s['f0_score_stat']} best={s['best_rival_period_bp']}({s['best_rival_score_stat']})" if s else ""), flush=True)
case, a = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else None)
if case == "utr":                       # features reach dyad+73 => +160+73 = +233
    c = load(a); u = c["utr5_len_bp"]; full = run(a, c)
    show(f"{a} all", full)
    for nm, m in (("utr 161-234 (features reach CDS)", (u > 160) & (u <= 234)), ("utr > 234 (truly non-coding)", u > 234)):
        if m.sum() < 30: print(a, nm, "N", int(m.sum())); continue
        s = sub(c, m); show(f"{a} {nm} frozen", run(a, s, beta_frozen=full["beta"], feature_scales=full["feature_scales"]))
        show(f"{a} {nm} refit", run(a, s, run_rival_scan=True))
elif case == "xfer":                    # fit on one chemical map, score on the other
    fits = {k: run(k, load(k), n_perm=5) for k in CH}; c = load(a)
    for k in CH:
        raw = np.asarray(fits[k]["beta"]) / np.asarray(fits[k]["feature_scales"])
        show(f"{k} -> {a}", run(a, c, beta_frozen=raw, feature_scales=[1.] * raw.size))
elif case == "rawcut":                  # is spom phase a product of the +1/-1 shift chosen after v0.3?
    c = load(a); d = np.load(P.STAGED_ROOT / "calib/spom_calib.npz"); sh = d["tss_rep_shift_bp"]
    keep = {g: i for i, g in enumerate(d["gene_id"].astype(str))}; ix = [keep[g] for g in c["gene_ids"]]
    raw = P._window_slice(d["offsets_bp"], d["chem_raw_cut_half1"])[1] + P._window_slice(d["offsets_bp"], d["chem_raw_cut_half2"])[1]
    show("spom shifted +1/-1", run(a, c)); show("spom RAW unshifted cuts", run(a, dict(c, counts_w=raw[ix])))
elif case == "naked":                   # let naked DNA fit its own beta
    c = load(a); show(f"{a} chromatin", run(a, c)); nk = c["extra"]["naked_counts_w"]; m = nk.sum(1) >= 5
    s = sub(dict(c, counts_w=nk, extra={}), m); show(f"{a} NAKED own fit", run(a, s))
elif case == "fine":                    # the 77-rival grid has no point between 9.6 and 11.1 except 10.3
    per = np.r_[np.arange(9.0, 12.01, .1), 10.67]; per = np.unique(np.round(np.r_[per, 10.3], 3)); f = 1 / per; i0 = int(np.argmin(abs(per - 10.3)))
    t = np.zeros(f.size, bool); t[i0] = True
    P.build_rival_period_grid = lambda **k: {"freqs": f, "periods_bp": per, "f0_index": i0, "rival_mask": ~t, "coding_harmonic_mask": np.zeros(f.size, bool)}
    r = run(a, load(a), run_rival_scan=True); sc = r["_plot_payload"]["rival_gains_nats"]; o = np.argsort(-sc)[:5]
    print(a, "fine grid peak:", [(float(per[i]), round(float(sc[i]), 1)) for i in o], "10.3:", round(float(sc[i0]), 1))
