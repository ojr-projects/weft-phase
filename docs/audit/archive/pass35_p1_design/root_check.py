"""Pass 35: are Tree C 'stem' changes really on the stem? D. yakuba and D. erecta are sisters, so W1==W2 != out1==out2 has two explanations:
a change on the (sim,sec,mel) stem, or a change on the (yak,ere) stem. Three staged species outside the whole subgroup (eug, bia, tak) separate them.
The droSim1 alignment is used only for window validity, as the builder does. No tip base is read. Usage: python -B root_check.py WORKDIR"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, json, pickle
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0] = [".", "investigations/rotational_origin"]
import stage2_p1_fly_feasibility as S
A = S.AUTOSOMES; IN = ("droSim1", "droSec1", "droYak3", "droEre2"); FAR = ("droEug2", "droBia2", "droTak2")
def one(a):
    sp, dm = a; full = {x: v.size for x, v in dm.items()}
    syn, mb, _ = S.parse_net_1to1_syntenic_mask(S.STAGE_DIR / f"dm6.{sp}.net.gz", full)
    seq, win, _ = S.parse_axt_project_to_dm6(S.STAGE_DIR / f"dm6.{sp}.net.axt.gz", dm, syn, mb)
    if sp == "droSim1": seq = None  # tip bases dropped here
    else: seq = {x: np.where(syn[x], seq[x], 4).astype(np.uint8) for x in A} if sp in FAR else {x: seq[x] for x in A}
    return sp, seq, {x: win[x] for x in A}
if __name__ == "__main__":
    W = Path(sys.argv[1]); dm = S.load_dm6_seqs(S.EXISTING_DM6_DIR / "dm6.fa.gz"); m = np.load(S.EXISTING_DM6_DIR / "dm6_whole147_mask.npz")
    _, _, wi, wg, _ = S.build_dm6_compartments(S.STAGE_DIR, {x: v.size for x, v in dm.items()})
    with ProcessPoolExecutor(3) as ex: R = {r[0]: r[1:] for r in ex.map(one, [(s, dm) for s in IN + FAR])}
    win = {x: m[x].astype(bool) & np.logical_and.reduce([R[s][1][x] for s in IN]) for x in A}; sets = []
    for c, w in (("intron", wi), ("intergenic", wg)):
        s, _ = S.call_blinded_stem_sets("C", c, A, R["droSec1"][0], dm, R["droYak3"][0], R["droEre2"][0], None, win, w); S.compute_overlap_weights(s); sets += s
    far = np.array([[R[f][0][q["arm"]][q["pos"]] for f in FAR] for q in sets]); old = np.array([q["old_b"] for q in sets]); new = np.array([q["new_b"] for q in sets]); loss = np.array([q["t_s"] for q in sets]) == 1; wt = np.array([q["weight"] for q in sets])
    out = {"n_sets": len(sets), "per_species": {}}
    for j, f in enumerate(FAR):
        b = far[:, j]; k = b < 4; out["per_species"][f] = {"aligned": int(k.sum()), "matches_yak_ere(old)": round(float((b == old)[k].mean()), 4), "matches_sec_mel(new)": round(float((b == new)[k].mean()), 4)}
    n = (far < 4).sum(1); allold = ((far == old[:, None]) | (far == 4)).all(1) & (n >= 2); allnew = ((far == new[:, None]) | (far == 4)).all(1) & (n >= 2)
    for lab, sel in (("all", np.ones(len(sets), bool)), ("losses", loss), ("gains", ~loss)):
        o, w = allold & sel, allnew & sel; out[lab] = {"ge2_far_aligned": int((n >= 2)[sel].sum()), "unanimous_old": int(o.sum()), "unanimous_new": int(w.sum()), "share_new_of_unanimous": round(w.sum() / (o.sum() + w.sum()), 4), "weighted_share_new": round(float(wt[w].sum() / wt[o | w].sum()), 4)}
    # homoplasy yardstick: where sec==mel==yak==ere, how often do >=2 far species unanimously show a GC-changed base?
    nn = dd = 0
    for x in A:
        a, b, c = (R[s][0][x] for s in ("droSec1", "droYak3", "droEre2")); ok = win[x] & (wi[x] | wg[x]) & (a < 4) & (a == dm[x]) & (a == b) & (a == c)
        F = np.array([R[f][0][x][ok] for f in FAR]); z = a[ok]; k = (F < 4).sum(0) >= 2; F = F[:, k]; z = z[k]; mx = np.where(F < 4, F, 0).max(0)
        un = ((F == mx) | (F == 4)).all(0) & (S.om.BASE_X_GC[mx] != S.om.BASE_X_GC[z]); nn += int(un.sum()); dd += int(z.size)
    out["four_agree_sites"] = {"n": dd, "far_unanimous_gc_changed": round(nn / dd, 4)}
    print(json.dumps(out, indent=1)); json.dump(out, open(W / "root.json", "w"), indent=1)
    pickle.dump([(q["block_key"], q["opt_strict_out"]) for q in sets], open(W / "strict.pkl", "wb"))
