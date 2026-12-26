"""Pass 32: rebuild the retained-species sites with a different aligner and own code, refit the primary model and the 63-period scan.
Reads only atha/alyr/bole loci written by the builder, the atha annotation, and the builder's cache (for comparison and gene covariates).
Never tabulates a bole-branch change. Usage: python -B rebuild.py WORKDIR"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[v] = "1"
import sys, gzip, re, json, ctypes as C, subprocess, collections, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
W = Path(sys.argv[1]); H = Path(__file__).resolve().parent; B = Path("/home/oliver/data/weft_phase_ext/rotational_origin_dev/brassicaceae_dev"); T = B / "_tmp_p2_retained"
subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(H / "audit.c"), "-o", str(W / "audit.so"), "-lm"]); L = C.CDLL(str(W / "audit.so")); pt = lambda a: a.ctypes.data_as(C.c_void_p)
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate("ACGT"): LUT[ord(c)] = LUT[ord(c.lower())] = i
enc = lambda s: LUT[np.frombuffer(s.encode(), np.uint8)].copy()
off = np.arange(-73, 74)
SIDE = np.r_[np.linspace(1/9, 1/7.5, 25), np.linspace(1/13.5, 1/11.5, 25)]; ON = np.linspace(1/10.6, 1/10, 13); FR = np.r_[1/10.3, ON, SIDE]
def basis(mask):
    w = np.sin(np.pi * (off + 73) / 146) ** 2; w[abs(off) <= mask] = 0; w /= w.sum(); K = np.cos(2 * np.pi * FR[:, None] * off) * w; return K - K.sum(1, keepdims=True) * w
K5, K10 = basis(5), basis(10)[:1]
def fasta(p): 
    d = {}
    for r in open(p).read().split(">")[1:]: h, s = r.split("\n", 1); d[h.split()[0]] = s.replace("\n", "")
    return d
def one(a):
    gi, s, qs, cds = a; r = enc(s); n = r.size; al = []; bad = np.zeros(n, bool)
    for q in qs:
        q = enc(q)
        if n * q.size > 1.2e9: return gi, None
        o = np.empty(n, np.uint8); ins = np.empty(n, np.uint8); assert L.align(pt(r), n, pt(q), q.size, pt(o), pt(ins)) == 0; al.append(o); bad |= ins > 0
    ly, bo = al; ok = (r < 4) & (ly < 4) & (bo < 4) & ~bad; cs = np.r_[0, np.cumsum(ok)]; out = []; cnt = collections.Counter()
    for p in np.nonzero((bo[:-1] == 1) & (bo[1:] == 2) & (cds[:-1] | cds[1:]))[0]:
        if p < 73 or p + 74 >= n: continue
        for br, t, z in ((0, r, ly), (1, ly, r)):
            if z[p] != 1 or z[p + 1] != 2: continue
            if cs[p + 75] - cs[p - 73] != 148: cnt[br, "gap"] += 1; continue
            d = (t[p], t[p + 1])
            if d not in ((1, 2), (3, 2), (1, 0)): cnt[br, "other"] += 1; continue
            cnt[br, "CG" if d == (1, 2) else "ev"] += 1
            for neg, c, ev in ((0, p, d == (3, 2)), (1, p + 1, d == (1, 0))):
                if d != (1, 2) and not ev: continue
                w = z[c - 73:c + 74]; x = np.where((w == 1) | (w == 2), 1., -1.)
                if neg: x = x[::-1]
                out.append((gi, br, int(ev), 3 - z[c + 1] if neg else z[c - 1], *(K5 @ x), *(K10 @ x)))
    return gi, (np.array(out, float).reshape(-1, 4 + len(FR) + 1), cnt)
def weights(c, g):
    z = (c - c.mean(0)) / c.std(0); X = np.c_[z, z ** 2]; e = LogisticRegression(C=1e8, max_iter=5000, tol=1e-9).fit(X, g).predict_proba(X)[:, 1]; return np.where(g == 1, 1 - e, e)
def fit(gi, br, ev, tri, z, g, cz, w, se=True, b=None):
    X = np.c_[z, z * g[gi], tri == 1, tri == 2, tri == 3, z[:, None] * cz[gi]].astype(float); key = 2 * gi + br; o = np.argsort(key, kind="stable"); u, st, n = np.unique(key[o], return_index=True, return_counts=True)
    k = np.add.reduceat(ev[o], st); good = (k > 0) & (k < n) & (w[u // 2] > 0); keep = np.repeat(good, n); X = np.ascontiguousarray(X[o][keep]); y = ev[o][keep].astype(float); n = n[good]; k = k[good].astype(np.int32); G = u[good] // 2; ww = w[G]
    s0 = np.r_[0, np.cumsum(n)].astype(np.int32); p = X.shape[1]; S = len(n); b = np.zeros(p) if b is None else b.copy(); ll, gr, I = np.empty(S), np.empty((S, p)), np.empty((S, p, p))
    for _ in range(40):
        L.clogit(S, pt(s0), pt(k), pt(X), pt(y), p, pt(b), pt(ll), pt(gr), pt(I)); A = (ww[:, None, None] * I).sum(0); d = np.linalg.solve(A, ww @ gr); b += d
        if abs(d).max() < 1e-9: break
    if not se: return b
    u, j = np.unique(G, return_inverse=True); U = np.zeros((u.size, p)); np.add.at(U, j, ww[:, None] * gr); V = np.linalg.solve(A, np.linalg.solve(A, U.T @ U).T) * u.size / (u.size - 1); return b, np.sqrt(np.diag(V))
def job(a):
    kind, v = a; S = ST; ar = (S["gi"], S["br"], S["ev"], S["tri"])
    if kind == "scan": b, s = fit(*ar, S["Z"][:, v], S["g"], S["cz"], S["w"]); return b[1], s[1]
    r = np.random.default_rng(320000 + v); g = S["g"]; pick = np.r_[r.choice(np.nonzero(g == 1)[0], (g == 1).sum()), r.choice(np.nonzero(g == 0)[0], (g == 0).sum())]
    w = np.zeros(g.size); np.add.at(w, pick, weights(S["c"][pick], g[pick])); return fit(*ar, S["Z"][:, 0], g, S["cz"], w, False, S["b"])[1]
def setst(s): global ST; ST = s
def analyse(name, gi, br, ev, tri, Z, g, c):
    w = weights(c, g); cz = (c - c.mean(0)) / c.std(0); S = dict(gi=gi, br=br, ev=ev, tri=tri, Z=Z, g=g, c=c, cz=cz, w=w); b, s = fit(gi, br, ev, tri, Z[:, 0], g, cz, w); S["b"] = b
    with ProcessPoolExecutor(10, initializer=setst, initargs=(S,)) as ex: sc = np.array(list(ex.map(job, [("scan", i) for i in range(1, 64)]))); bt = np.array(list(ex.map(job, [("boot", i) for i in range(1000)], chunksize=10)))
    z2 = (sc[:, 0] / sc[:, 1]) ** 2; q = np.quantile(bt, [.025, .975]); out = dict(rows=int(gi.size), events=int(ev.sum()), beta=b[1], se=s[1], boot=q.tolist(), wald213=[b[1] - 2.13 * s[1], b[1] + 2.13 * s[1]], on=z2[:13].max(), side=z2[13:].max(), R=z2[:13].max() / z2[13:].max(), beta_um=b[0], beta_pm10=fit(gi, br, ev, tri, Z[:, 64], g, cz, w)[0][1])
    print(name, json.dumps(out, default=float), flush=True); return out
if __name__ == "__main__":
    t = time.time(); d = np.load(B / "_cache_p2_retained_data.npz"); g = d["gene_is_gbm"].astype(int); c = d["gene_cov_raw"]; A, Y, O = (fasta(T / f"loci_{x}.fa") for x in ("atha", "alyr", "bole")); ids = list(A)
    print("genes", len(ids), g.size, "max length mismatch", max(abs(10 ** c[i, 0] - (len(A[x]) - 300)) for i, x in enumerate(ids)))
    want = set(ids); gene, par, seg = {}, {}, collections.defaultdict(list)
    for l in gzip.open(B / "atha.genomic.gff.gz", "rt"):
        f = l.split("\t")
        if len(f) < 9 or f[2] not in ("gene", "mRNA", "CDS"): continue
        P = re.search(r"Parent=([^;\n]+)", f[8]); I = re.search(r"ID=([^;\n]+)", f[8])
        if f[2] == "gene" and I[1] in want: gene[I[1]] = (int(f[3]) - 1, int(f[4]))
        elif f[2] == "mRNA": par[I[1]] = P[1]
        elif f[2] == "CDS": seg[P[1]].append((int(f[3]) - 1, int(f[4])))
    best = {}
    for tx, s in seg.items():
        x = par.get(tx, tx)
        if x in want: best[x] = min(best.get(x, (0, "~", [])), (-sum(e - a for a, e in s), tx, s))
    J = []
    for i, x in enumerate(ids):
        m = np.zeros(len(A[x]), bool); o = max(0, gene[x][0] - 150)
        for a, e in best[x][2]: m[a - o:e - o] = True
        J.append((i, A[x], (Y[x], O[x]), m))
    J.sort(key=lambda a: -len(a[1]))
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(one, J))
    skip = [ids[i] for i, r in R if r is None]; R = sorted([(i, r) for i, r in R if r], key=lambda a: a[0]); D = np.vstack([r[0] for _, r in R]); N = collections.Counter()
    for i, r in R:
        for (b, s), v in r[1].items(): N["gbM" if g[i] else "UM", ("atha", "alyr")[b], s] += v
    print("aligned in", round(time.time() - t), "s; skipped", len(skip)); print({"/".join(k): v for k, v in sorted(N.items())})
    gi, br, ev, tri = D[:, :4].astype(int).T; Z = D[:, 4:]; Z = Z / Z.std(0); np.savez(W / "rebuilt.npz", D=D)
    bg, bb, be = (d[k].astype(int) for k in ("site_gene_idx", "site_branch", "site_event")); bz = d["phase_f0_pm5"]
    key = lambda G, R_, E, T_, z: collections.Counter(zip(G.tolist(), R_.tolist(), E.tolist(), T_.tolist(), np.round(z, 3).tolist())); sd = d["phase_f0_pm5"].std()
    raw = json.loads(str(d["meta_json"]))["pooled_sd_ReA_f0_pm5"]; a1 = key(gi, br, ev, tri, D[:, 4]); a2 = key(bg, bb, be, d["site_tri"].astype(int), bz * raw)
    print("rows mine", gi.size, "builder", bg.size, "identical (gene, branch, event, context, phase to 0.001)", sum((a1 & a2).values()))
    order = np.r_[np.arange(25, 38), np.arange(25), np.arange(38, 63)]; Zb = np.c_[bz, d["phase_grid_pm5"][order].T, d["phase_f0_pm10"]].astype(float)
    res = {"builder_table_my_fit": analyse("BUILDER TABLE, MY FIT", bg, bb, be, d["site_tri"].astype(int), Zb, g, c), "my_table_my_fit": analyse("MY TABLE, MY FIT", gi, br, ev, tri, Z, g, c), "counts": {"/".join(k): int(v) for k, v in N.items()}, "skipped": len(skip)}
    json.dump(res, open(W / "rebuild.json", "w"), indent=1, default=float); print("seconds", round(time.time() - t))
