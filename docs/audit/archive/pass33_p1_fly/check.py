"""Pass 33: rebuild Tree C with own alignment parsing, test how filter choices move the count, and run the skipped power simulation.
Tip bases enter only pooled rates, via the builder's quarantined counter. All scored outcomes are simulated.
The relaxed variants are sensitivity checks on the CLOSE verdict, not a replacement count. Usage: python -B check.py WORKDIR"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, gzip, json, time, pickle
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0] = [".", "investigations/rotational_origin"]
import stage2_p1_fly_feasibility as S
W = Path(sys.argv[1]); S.C_SO = W / "clogit.so"; ARMS = S.AUTOSOMES; SP = ("droSim1", "droSec1", "droYak3", "droEre2")
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b"ACGT"): LUT[c] = LUT[c + 32] = i
def roll(m): c = np.r_[0, np.cumsum(m)]; o = np.zeros(m.size, bool); o[73:m.size - 73] = c[147:] - c[:-147] == 147; return o
def sizes(sp):
    """Query chromosome sizes inferred from coordinates: on minus-strand fills, size = AXT start (reverse frame) + net fill end (forward frame)."""
    F, cur = {}, None
    for l in gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.gz", "rt"):
        f = l.split()
        if f and f[0] == "net": cur = f[1]
        elif f and f[0] == "fill" and f[4] == "-": F[cur, int(f[1]), f[3]] = int(f[5]) + int(f[6])
    V, top = {}, {}
    with gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.axt.gz", "rt") as h:
        for l in h:
            f = l.split()
            if len(f) != 9 or l[0] == "#": continue
            top[f[4]] = max(top.get(f[4], 0), int(f[6]))
            if f[7] == "-" and (f[1], int(f[2]) - 1, f[4]) in F: V.setdefault(f[4], []).append(int(f[5]) - 1 + F[f[1], int(f[2]) - 1, f[4]])
    return {c: max(max(V[c], key=V[c].count) if c in V else 0, top[c]) for c in top}
def species(a):
    """Own net and AXT parser. Returns bases and window masks under four filter settings."""
    sp, size = a; net = {x: np.zeros(size[x], np.uint8) for x in ARMS}; cur = None
    for l in gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.gz", "rt"):
        f = l.split()
        if not f: continue
        if f[0] == "net": cur = net.get(f[1]); continue
        if cur is None: continue
        s, e = int(f[1]), int(f[1]) + int(f[2]); t = f[f.index("type") + 1] if f[0] == "fill" else "gap"; cur[s:e] = {"top": 1, "syn": 1, "inv": 2}.get(t, 0)
    B = {x: np.full(size[x], 4, np.uint8) for x in ARMS}; ins = {x: np.zeros(size[x], bool) for x in ARMS}; blk, qp = [], []
    with gzip.open(S.STAGE_DIR / f"dm6.{sp}.net.axt.gz", "rb") as h:
        for l in h:
            if l[:1] in b"#\n" or not l.strip(): continue
            f = l.split(); t = np.frombuffer(next(h).strip(), np.uint8); q = np.frombuffer(next(h).strip(), np.uint8); x = f[1].decode()
            if x not in S.ALL_ARMS: continue
            blk.append((f[4] + f[7], int(f[5]), int(f[6]), x, int(f[2]) - 1, int(f[3])))
            g = t != 45; s, e = blk[-1][4:]; pos = int(f[5]) + np.cumsum(q != 45) - 1
            if x not in B: qp.append((f[4] + f[7], None, s, np.where(q[g] == 45, -1, pos[g]).astype(np.int32))); continue
            B[x][s:e] = LUT[q[g]]; j = np.cumsum(g)[~g] + s; ins[x][j - 1] = True; ins[x][np.minimum(j, size[x] - 1)] = True
            qp.append((f[4] + f[7], x, s, np.where(q[g] == 45, -1, pos[g]).astype(np.int32)))
    o = sorted(range(len(blk)), key=lambda i: blk[i][:3]); dup = {x: np.zeros(size[x], bool) for x in ARMS}; hit = [False] * len(blk); last = None
    for i in o:
        k, s, e = blk[i][:3]
        if last and last[0] == k and s <= last[1]: hit[i] = hit[last[2]] = True
        last = (k, e, i) if not last or last[0] != k or e > last[1] else last
    for i, z in enumerate(hit):
        if z and blk[i][3] in dup: dup[blk[i][3]][blk[i][4]:blk[i][5]] = True
    # base-level: drop only the query bases used twice, counting only syntenic or inverted orthologous fills
    by = {}
    for r in qp:
        if r[1]: by.setdefault(r[0], []).append(r)
    bdup = {x: np.zeros(size[x], bool) for x in ARMS}
    for rs in by.values():
        P = [np.where(net[x][s:s + p.size] > 0, p, -1) for _, x, s, p in rs]; A = np.concatenate(P); A = A[A >= 0]
        if not A.size: continue
        n = np.bincount(A)
        for (_, x, s, p), p2 in zip(rs, P): bdup[x][s:s + p.size] = (p2 >= 0) & (n[np.maximum(p2, 0)] > 1)
    # strictest base-level rule: every aligned block on any arm counts, both strands in one coordinate system
    Z = sizes(sp); by = {}; sdup = {x: np.zeros(size[x], bool) for x in ARMS}
    for (k, x, s, p) in qp: c = k[:-1].decode(); by.setdefault(c, []).append((x, s, np.where(p < 0, -1, Z[c] + 1 - p if k[-1:] == b"-" else p)))
    for c, rs in by.items():
        n = np.zeros(Z[c] + 2, np.uint16)
        for _, _, p in rs: n[p[p >= 0]] += 1
        for x, s, p in (z for z in rs if z[0]): sdup[x][s:s + p.size] = (p >= 0) & (n[np.maximum(p, 0)] > 1)
    ok = {x: (B[x] < 4) & ~ins[x] for x in ARMS}
    return sp, B, {"baseline": {x: roll(ok[x] & (net[x] == 1) & ~dup[x]) for x in ARMS}, "plus_inversions": {x: roll(ok[x] & (net[x] > 0) & ~dup[x]) for x in ARMS}, "plus_inversions_base_level_overlap": {x: roll(ok[x] & (net[x] > 0) & ~bdup[x]) for x in ARMS},
                   "base_level_strict_only": {x: roll(ok[x] & (net[x] == 1) & ~sdup[x]) for x in ARMS}, "plus_inversions_base_level_strict": {x: roll(ok[x] & (net[x] > 0) & ~sdup[x]) for x in ARMS}}
if __name__ == "__main__":
    t0 = time.time(); dm = S.load_dm6_seqs(S.EXISTING_DM6_DIR / "dm6.fa.gz"); size = {x: v.size for x, v in dm.items()}; m = np.load(S.EXISTING_DM6_DIR / "dm6_whole147_mask.npz"); ib, gb, wi, wg, _ = S.build_dm6_compartments(S.STAGE_DIR, size)
    with ProcessPoolExecutor(4) as ex: R = {r[0]: r[1:] for r in ex.map(species, [(s, size) for s in SP])}
    print("parsed", round(time.time() - t0), "s", flush=True); sec, yak, ere = (R[s][0] for s in SP[1:]); tip = S.QuarantinedTipSeq("droSim1", R["droSim1"][0]); res, designs = {}, {}
    base = None
    for v in R["droSim1"][1]:
        win = {x: m[x].astype(bool) & np.logical_and.reduce([R[s][1][v][x] for s in SP]) for x in ARMS}
        base = base or win; new = {x: win[x] & ~base[x] if v != "baseline" else win[x] for x in ARMS}; tot = max(sum(int(a.sum()) for a in new.values()), 1)
        print(v, "added windows", tot, "; differences at window centres (no tip): sec-mel %.4f yak-mel %.4f ere-mel %.4f" % tuple(sum(int((new[x] & (q[x] != dm[x])).sum()) for x in ARMS) / tot for q in (sec, yak, ere)), flush=True)
        sets, rate = [], {"strict": {}, "unpolarised": {}}; n = dict(valid=0, cand=0, thin=0)
        for c, w, b in (("intron", wi, ib), ("intergenic", wg, gb)):
            for x in ARMS:  # own candidate count, no builder code
                k = win[x] & w[x]; n["valid"] += int(k.sum()); gc = lambda a: (a == 1) | (a == 2); n["cand"] += int((k & (sec[x] == dm[x]) & (yak[x] == ere[x]) & (gc(sec[x]) != gc(yak[x]))).sum())
            s, f = S.call_blinded_stem_sets("C", c, ARMS, sec, dm, yak, ere, None, win, w); S.compute_overlap_weights(s); sets += s; n["thin"] += f["stem_thinned_200bp"]
            for r, o in (("strict", True), ("unpolarised", False)): rate[r][c] = S.compute_pooled_tip_rates_blind(tip, ARMS, sec, dm, yak, ere, win, b, require_outgroup_agree=o)
        for r in rate:
            h = S.assign_pooled_rates_and_hit_probs(sets, rate[r]); res[f"{v}|{r}"] = {**n, "loss": h["n_losses"], "gain": h["n_gains"], "eff_loss": h["n_eff_hit_loss"], "eff_gain": h["n_eff_hit_gain"], "raw_hit_loss": h["exp_hit_sets_loss"], "raw_hit_gain": h["exp_hit_sets_gain"]}; print(v, r, res[f"{v}|{r}"], flush=True)
            if (v, r) in (("baseline", "strict"), ("plus_inversions", "strict"), ("plus_inversions_base_level_strict", "strict")):
                M, ok, _ = S.build_double_masked_m_all_freqs(sets); designs[v] = (S.pack_design_arrays(sets, ok), M, ok, np.concatenate([q["opt_r"] for q in sets]).astype(float))
    pickle.dump(designs, open(W / "designs.pkl", "wb"), 4); json.dump(res, open(W / "counts.json", "w"), indent=1); print("seconds", round(time.time() - t0), flush=True)
