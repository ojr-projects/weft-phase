"""Pass 34: does Tree C change if syntenic-looking fills nested inside nonSyn/dup fills are also dropped? Counts only. Usage: python -B nest.py WORKDIR"""
import sys, os
sys.path[:0] = [".", "investigations/rotational_origin", "docs/audit/pass33_p1_fly", sys.argv[1]]
import gzip, numpy as np, stage2_p1_fly_feasibility as S
from concurrent.futures import ProcessPoolExecutor
SP = ("droSim1", "droSec1", "droYak3", "droEre2")
def one(a):
    sp, dm = a; full = {x: v.size for x, v in dm.items()}; syn, mb, _ = S.parse_net_1to1_syntenic_mask(S.STAGE_DIR / f"dm6.{sp}.net.gz", full); bad = {x: np.zeros(full[x], bool) for x in full}; cur = None
    for l in gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.gz", "rt"):
        f = l.split()
        if not f or l[0] == "#": continue
        if f[0] == "net": cur = bad.get(f[1]); continue
        if cur is not None and f[0] == "fill" and f[f.index("type") + 1] in ("nonSyn", "dup"): cur[int(f[1]):int(f[1]) + int(f[2])] = True
    for x in syn: syn[x] &= ~bad[x]
    s, w, _ = S.parse_axt_project_to_dm6(S.STAGE_DIR / f"dm6.{sp}.net.axt.gz", dm, syn, mb); return sp, s, w
if __name__ == "__main__":
    dm = S.load_dm6_seqs(S.EXISTING_DM6_DIR / "dm6.fa.gz"); m = np.load(S.EXISTING_DM6_DIR / "dm6_whole147_mask.npz"); ib, gb, wi, wg, _ = S.build_dm6_compartments(S.STAGE_DIR, {x: v.size for x, v in dm.items()}); A = S.AUTOSOMES
    with ProcessPoolExecutor(2) as ex: R = {r[0]: r[1:] for r in ex.map(one, [(s, dm) for s in SP])}
    win = {x: m[x].astype(bool) & np.logical_and.reduce([R[s][1][x] for s in SP]) for x in A}; q = [R[s][0] for s in SP[1:]]; tip = S.QuarantinedTipSeq("droSim1", R["droSim1"][0]); sets, rate = [], {}
    for c, w, b in (("intron", wi, ib), ("intergenic", wg, gb)):
        s, _ = S.call_blinded_stem_sets("C", c, A, q[0], dm, q[1], q[2], None, win, w); S.compute_overlap_weights(s); sets += s; rate[c] = S.compute_pooled_tip_rates_blind(tip, A, q[0], dm, q[1], q[2], win, b, require_outgroup_agree=True)
    h = S.assign_pooled_rates_and_hit_probs(sets, rate); print("strict nesting", {k: h[k] for k in ("n_losses", "n_gains", "n_eff_hit_loss", "n_eff_hit_gain")})
