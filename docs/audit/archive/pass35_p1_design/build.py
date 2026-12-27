"""Pass 35: rebuild Tree C on the staged droSim1 data with the design's strict four-species option rule. Counts only, plus the effect of rooting.
Tip bases enter only the builder's quarantined pooled-rate counter. Usage: python -B build.py WORKDIR"""
import sys; sys.path[:0] = ["docs/audit/pass35_p1_design"]
from root_check import *
def tip(dm):
    full = {x: v.size for x, v in dm.items()}; syn, mb, _ = S.parse_net_1to1_syntenic_mask(S.STAGE_DIR / "dm6.droSim1.net.gz", full)
    return S.QuarantinedTipSeq("droSim1", {x: v for x, v in S.parse_axt_project_to_dm6(S.STAGE_DIR / "dm6.droSim1.net.axt.gz", dm, syn, mb)[0].items() if x in A})
if __name__ == "__main__":
    W = Path(sys.argv[1]); dm = S.load_dm6_seqs(S.EXISTING_DM6_DIR / "dm6.fa.gz"); m = np.load(S.EXISTING_DM6_DIR / "dm6_whole147_mask.npz")
    ib, gb, wi, wg, _ = S.build_dm6_compartments(S.STAGE_DIR, {x: v.size for x, v in dm.items()})
    with ProcessPoolExecutor(3) as ex: R = {r[0]: r[1:] for r in ex.map(one, [(s, dm) for s in IN + FAR])}
    win = {x: m[x].astype(bool) & np.logical_and.reduce([R[s][1][x] for s in IN]) for x in A}; q = [R[s][0] for s in IN[1:]]; T = tip(dm); sets, rate = [], {}
    for c, w, b in (("intron", wi, ib), ("intergenic", wg, gb)):
        s, _ = S.call_blinded_stem_sets("C", c, A, q[0], dm, q[1], q[2], None, win, w); S.compute_overlap_weights(s); sets += s; rate[c] = S.compute_pooled_tip_rates_blind(T, A, q[0], dm, q[1], q[2], win, b, require_outgroup_agree=True)
    del T; keys = ("n_losses", "n_gains", "n_eff_hit_loss", "n_eff_hit_gain", "exp_hits_total"); out = {}
    def rep(lab, ss): h = S.assign_pooled_rates_and_hit_probs(ss, rate); out[lab] = {k: h[k] for k in keys}; print(lab, out[lab], flush=True)
    rep("legacy (sec==mel options)", sets); n0 = sum(s["n_opts"] for s in sets)
    for s in sets:
        k = s["opt_strict_out"]
        for f in ("opt_lags", "opt_3mer", "opt_gc_dir2", "opt_b_anc", "opt_strict_out"): s[f] = s[f][k]
        s["n_opts"] = int(k.sum())
    sets = [s for s in sets if s["n_opts"] >= 2]; out["strict_option_share"] = round(sum(s["n_opts"] for s in sets) / n0, 4); rep("strict four-species options", sets)
    far = np.array([[R[f][0][s["arm"]][s["pos"]] for f in FAR] for s in sets]); old = np.array([s["old_b"] for s in sets])[:, None]; n = (far < 4).sum(1); agree = ((far == old) | (far == 4)).all(1); maj = (far == old).sum(1) * 2 > n
    for lab, k in (("rooted: >=1 far species, all match yak/ere", agree & (n >= 1)), ("rooted: >=2 far species, all match", agree & (n >= 2)), ("rooted: >=1 far species, majority match (loosest)", maj)): rep(lab, [s for s, z in zip(sets, k) if z])
    rep("strict four-species options", sets); print("strict option share", out["strict_option_share"]); json.dump(out, open(W / "counts35.json", "w"), indent=1)
    # the last two periods sit in gaps the 63-period grid never looks at
    M, ok, _ = S.build_double_masked_m_all_freqs(sets, np.r_[S.SCAN_FREQS, 1 / 9.5, 1 / 11.0]); pickle.dump((S.pack_design_arrays(sets, ok), M, ok, np.concatenate([s["opt_r"] for s in sets]).astype(float), np.concatenate([s["opt_gc_dir2"] for s in sets]), np.array([s["weight"] for s in sets])), open(W / "design35.pkl", "wb"), 4)
