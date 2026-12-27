"""Pass 34: rebuild final Tree C with the auditor's own parser (Pass 33) plus the 1 kb inversion buffer; compare every window with the builder's.
Tip bases enter only pooled rates, via the builder's quarantined counter. Usage: python -B check.py WORKDIR"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, gzip, json, time, pickle
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0] = [".", "investigations/rotational_origin", "docs/audit/pass33_p1_fly"]
import check as K, importlib.util
S = K.S; W = Path(sys.argv[1]); S.C_SO = W / "clogit.so"; ARMS = S.AUTOSOMES; SP = ("droSim1", "droSec1", "droYak3", "droEre2")
def buffer_and_stack(sp, size):
    """1 kb exclusion from strand changes between a fill and its parent (tracked by indentation), not from the net's 'inv' label."""
    ex = {x: np.zeros(size[x], bool) for x in ARMS}; cur = None; st = []; odd = 0
    for l in gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.gz", "rt"):
        f = l.split()
        if not f or l[0] == "#": continue
        if f[0] == "net": cur = ex.get(f[1]); st = []; continue
        if cur is None: continue
        d = len(l) - len(l.lstrip()); st = [z for z in st if z[0] < d]
        if f[0] != "fill": continue
        t = f[f.index("type") + 1]; par = st[-1] if st else None; bad = bool(par and par[2]) or t in ("nonSyn", "dup")
        if t in ("syn", "inv") and par and par[2]: odd += int(f[2])
        st.append((d, f[4], bad))
        if t == "inv" or (t == "top" and f[4] == "-"):
            for p in (int(f[1]), int(f[1]) + int(f[2])): cur[max(p - 1000, 0):p + 1000] = True
    return ex, odd
def one(a):
    sp, size, dm = a; _, B, v = K.species(a[:2]); ex, odd = buffer_and_stack(sp, size)
    pad = lambda e: S.rolling_all_true_147(~e)
    mine = {x: v["plus_inversions_base_level_strict"][x] & pad(ex[x]) for x in ARMS}
    n = {q: S.STAGE_DIR / f"dm6.{sp}.{q}.gz" for q in ("net", "net.axt")}
    full = {x: dm[x].size for x in S.ALL_ARMS}; syn, mb, nm = S.parse_net_1to1_syntenic_mask(n["net"], full); _, theirs, am = S.parse_axt_project_to_dm6(n["net.axt"], dm, syn, mb)
    cmp = {k: sum(int(g(mine[x], theirs[x]).sum()) for x in ARMS) for k, g in (("both", np.logical_and), ("mine_only", lambda p, q: p & ~q), ("theirs_only", lambda p, q: q & ~p))}
    return sp, B, mine, cmp, odd, theirs
if __name__ == "__main__":
    t0 = time.time(); dm = S.load_dm6_seqs(S.EXISTING_DM6_DIR / "dm6.fa.gz"); size = {x: v.size for x, v in dm.items()}; m = np.load(S.EXISTING_DM6_DIR / "dm6_whole147_mask.npz"); ib, gb, wi, wg, _ = S.build_dm6_compartments(S.STAGE_DIR, size)
    with ProcessPoolExecutor(2) as ex: R = {r[0]: r[1:] for r in ex.map(one, [(s, size, dm) for s in SP])}
    for s in SP: print(s, R[s][2], "syn/inv fill bp under a nonSyn/dup parent:", R[s][3], flush=True)
    sec, yak, ere = (R[s][0] for s in SP[1:]); tip = S.QuarantinedTipSeq("droSim1", R["droSim1"][0]); res = {}
    for lab, ix in (("auditor", 1), ("builder_parser", 4)):
        win = {x: m[x].astype(bool) & np.logical_and.reduce([R[s][ix][x] for s in SP]) for x in ARMS}; sets, rate = [], {}
        for c, w, b in (("intron", wi, ib), ("intergenic", wg, gb)):
            s, f = S.call_blinded_stem_sets("C", c, ARMS, sec, dm, yak, ere, None, win, w); S.compute_overlap_weights(s); sets += s
            rate[c] = S.compute_pooled_tip_rates_blind(tip, ARMS, sec, dm, yak, ere, win, b, require_outgroup_agree=True)
        h = S.assign_pooled_rates_and_hit_probs(sets, rate); res[lab] = {k: h[k] for k in ("n_losses", "n_gains", "n_eff_hit_loss", "n_eff_hit_gain", "exp_hits_total")}; print(lab, res[lab], round(time.time() - t0), "s", flush=True)
        if lab == "auditor":
            M, ok, _ = S.build_double_masked_m_all_freqs(sets); pickle.dump((S.pack_design_arrays(sets, ok), M, ok, np.concatenate([q["opt_r"] for q in sets]).astype(float)), open(W / "design.pkl", "wb"), 4)
    json.dump(res, open(W / "counts.json", "w"), indent=1)
