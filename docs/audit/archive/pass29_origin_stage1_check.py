"""Pass 29 (AUDIT 1a) auditor check. DEV only, read-only, prints to stdout.

Usage: python -B docs/audit/pass29_origin_stage1_check.py {calib:<human|mouse|pombe|yH4|yH3r1|yH3r2|yH3r3>|null|liftover|bole}
`scer` is only the alignment frame. No scer or esal substitution is read. Choices in `null` are simulated.
"""
import collections, gzip, subprocess, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "investigations/rotational_origin")]
import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S
import stage1_physical_calibration as P

HW, F0, X = 73, om.ORIGIN_F0_INV_BP, om.BASE_X_GC
O = np.arange(-HW, HW + 1.0)
HANN = np.sin(np.pi * (O + HW) / (2 * HW)) ** 2


def load_map(k):
    D, E = ROOT / "data/staged", P.EXT_DIR
    if k == "human":
        s = P._load_fasta_gz(Path("/home/oliver/data/weft_shared/hg38.fa.gz"), chrom_allow=set(og.HUMAN_DEV_CHROMS))
        d = P._load_dyad_tsv(D / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", is_human=True)
        return s, d, P._make_off_structure_controls(s, d, seed=296340)
    if k == "mouse":
        s = P._load_fasta_gz(ROOT / "data/ref/mm9_dev.fa.gz")
        return s, *(P._load_dyad_tsv(D / f"mouse_gse82127_chem_dev_matched_{x}.tsv.gz") for x in ("dyads", "ctrls"))
    if k == "pombe":
        s = P._load_fasta_gz(E / "spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz")
        return s, *P._load_spombe_gse46975(s)[:2]
    s = P._load_fasta_gz(E / "saccharomyces/sacCer3_dev.fa.gz", chrom_allow=set(og.YEAST_DEV_CHROMS))
    if k == "yH4":
        L = E / "saccharomyces/lifted_saccer3"
        return s, *(P._load_dyad_tsv(L / f"yeast_gse36063_dev_{x}_sacCer3_lifted.tsv.gz", is_yeast=True) for x in ("dyads", "ctrls"))
    return s, *P._load_h3q85c_rep_peaks(f"GSM256105{6 + int(k[-1])}_Dyads_H3_CC_rep_{k[-1]}.bw", s)


def calib(k):
    s, d, c = load_map(k)
    W, ch = P._extract_windows(s, d); C, _ = P._extract_windows(s, c)
    A = np.isin(np.array(ch), sorted(set(ch))[::2])

    def cv(m, f):  # builder's 2-fold direction test, with the builder's spectral detrending applied per window
        w = np.where(np.abs(O) <= m, 0, HANN); w = w / w.sum()
        B = np.column_stack([np.ones_like(O), O / HW, (O / HW) ** 2])
        k_ = w * np.exp(2j * np.pi * f * O); k_ = k_ - (k_ @ B) @ np.linalg.solve(B.T @ (w[:, None] * B), B.T * w)
        a = W @ k_; da, db = a[A].mean(), a[~A].mean()
        p = np.r_[(a[~A] * np.conj(da / abs(da))).real, (a[A] * np.conj(db / abs(db))).real]
        return p.mean() / (p.std() / np.sqrt(p.size)), (p > 0).mean(), abs(a.mean())
    for m in (5, 10, 20):
        r = [cv(m, f) for f in P.ALL_FREQS]; z = cv(m, F0)
        side = [(r[i][0], r[i][1], round(1 / P.ALL_FREQS[i], 2)) for i in (*range(25), *range(38, 63))]
        amp = max(x[2] for x in r[25:38]) / max(x[2] for x in r[:25] + r[38:])
        print(f"{k} n={len(W)} mask +/-{m}: 10.3 bp t={z[0]:.1f} acc={z[1]:.3f}; best sideband t={max(side)[0]:.1f} acc={max(side)[1]:.3f} "
              f"at {max(side)[2]} bp; R_nb amplitude={amp:.2f}, power={amp**2:.2f}")
    _, k0 = om.build_detrended_lag_kernel(taper_mode="outer_cos")
    q = lambda M: sum(v * (M[:, :-l] * M[:, l:]).mean(1) for l, v in zip(range(6, 74), k0))
    a, b = q(W), q(C)
    print(f"{k} Q_f delta={a.mean()-b.mean():+.5f}, z={(a.mean()-b.mean())/np.sqrt(a.var()/len(a)+b.var()/len(b)):+.2f}")


def null():
    Y = S.EXT_DIR / "saccharomyces"; ref = Y / "sacCer3_dev.fa.gz"
    raw = S._load_fasta_gz(ref, chrom_filter=og.norm_yeast_chrom)
    rs = {c: om.encode_ascii_seq(raw[c]) for c in og.YEAST_DEV_CHROMS}
    _, _, cod = S._parse_yeast_cds_structure(Y / "scer_R64.genomic.gff.gz", rs)
    sp = ("spar", "smik", "sjur", "skud", "suva"); al = {s: S._align_species_to_dev_ref(ref, Y / f"{s}.genomic.fna.gz", rs)[:2] for s in sp}
    sym = om.build_symmetric_window_kernel(half_width=HW, taper_mode="outer_cos")
    T, sets, genes = collections.Counter(), [], []
    for c in rs:
        A = [al[s][0][c] for s in sp]; ok = np.all([a < 4 for a in A], 0)
        win_ok = S._whole_window_mask(ok, HW) & S._whole_window_mask(~np.any([al[s][1][c] for s in sp], 0), HW)
        un = ok & (A[1] == A[2]) & (A[1] == A[3]) & (A[1] == A[4]); anc = np.where(un, A[1], 4).astype(np.uint8)
        d4, p2g = S._compute_anc_4d_mask(anc, cod[c])
        for p in np.nonzero(d4 & un)[0]:  # S. paradoxus 4D turnover by ancestral 3-mer: a neutral-context proxy blind to scer
            k = (anc[p - 1], anc[p], anc[p + 1]); T[k] += 1
            if A[0][p] != anc[p]:
                T[(*k, A[0][p])] += 1
        last = -9999
        for i in np.nonzero(win_ok & un & d4 & (A[0] != anc))[0]:
            dx = X[A[0][i]] - X[anc[i]]
            if i - last < 200 or dx == 0 or om.exact_single_sub_delta_q(anc, i, int(A[0][i]), sym, half_width=HW, z_norm=1.) >= 0:
                continue
            w = anc[i - HW:i + HW + 1]
            if (w < 4).sum() - 1 < S.FROZEN_NOK_MIN:
                continue
            last = i
            L = [l for l in range(-HW, HW + 1) if abs(l) >= 6 and d4[i + l] and A[0][i + l] == anc[i + l]]
            if len(L) >= 2:
                sets.append((w.copy(), dx, L, (anc[i - HW - 1], anc[i + HW + 1]))); genes.append(p2g.get(i, str(i)))
    n, K = len(sets), 2 * max(len(s[2]) for s in sets)
    print(f"frozen sets {n}, genes {len(set(genes))}, sets sharing a gene {sum(v for v in collections.Counter(genes).values() if v > 1)}")
    val = np.zeros((n, K), bool); D = {m: np.zeros((n, K, 5)) for m in (0, 5)}; lr = np.zeros((n, K))
    for a, (w, dx, L, edge) in enumerate(sets):
        ew = np.r_[edge[0], w, edge[1]]; k = 0
        for l in L:
            b = int(w[HW + l]); dj = -2 * X[b]; wj = HANN[HW + l]; th = 2 * np.pi * F0 * l; gc = float(dj > 0)
            r = -(wj * dj) ** 2 - 2 * wj * dx * dj * np.cos(th)
            M = {}
            for m in (0, 5):  # m=0 is the builder's mask (i and j only); m=5 also masks +/-5 bp around j
                g = w < 4; g[HW] = False; g[np.abs(O - l) <= m] = False
                ww = HANN * g; x = X[w]; M[m] = 2 * (wj * dj * np.exp(1j * th) * np.conj((ww * (x - (ww * x).sum() / ww.sum()) * np.exp(2j * np.pi * F0 * O)).sum() / ww.sum())).real
            ctx = (ew[HW + l], b, ew[HW + l + 2])
            for alt in range(4):
                if X[alt] - X[b] != dj or alt == b:
                    continue
                val[a, k] = True
                lr[a, k] = np.log((T[(*ctx, alt)] + .5) / (T[ctx] + 1.5))
                for m in (0, 5):
                    D[m][a, k] = (M[m], r, np.cos(th) * gc, np.sin(th) * gc, gc)
                k += 1
    for m in (0, 5):
        D[m][..., 0] /= D[m][..., 0][val].std()
    r = np.corrcoef(D[0][..., 0][val], D[5][..., 0][val])[0, 1]
    print(f"corr(M as submitted, M with +/-5 bp around j masked) = {r:.3f}; variance not shared = {1-r*r:.3f}")

    def fit(Z, ch):
        b = np.zeros(Z.shape[2]); I = np.arange(len(Z))
        for _ in range(12):
            e = np.where(V, Z @ b, -np.inf); p = np.exp(e - e.max(1, keepdims=True)); p /= p.sum(1, keepdims=True)
            mu = np.einsum("nk,nkp->np", p, Z); H = np.einsum("nk,nkp,nkq->pq", p, Z, Z) - mu.T @ mu
            st = np.linalg.solve(H + 1e-8 * np.eye(len(b)), (Z[I, ch] - mu).sum(0)); b += st
            if abs(st).max() < 1e-6:
                break
        return b[0] / np.sqrt(np.linalg.inv(H)[0, 0])
    rng = np.random.default_rng(29); reps = 300
    print(f"simulated NEUTRAL choices, {reps} replicates; target one-sided rate 0.0125 at z>=2.2414")
    for N in (n, 500):
        zs = collections.defaultdict(list)
        for _ in range(reps):
            q = rng.choice(n, N, replace=False); V = val[q]; g = rng.gumbel(size=V.shape)
            uni = np.where(V, g, -np.inf).argmax(1); ctx = np.where(V, lr[q] + g, -np.inf).argmax(1)
            off = np.concatenate([D[0][q], lr[q][..., None]], 2)
            zs["uniform rates, submitted model"].append(fit(D[0][q], uni))
            zs["context rates, submitted model"].append(fit(D[0][q], ctx))
            zs["context rates, +/-5 mask at j"].append(fit(D[5][q], ctx))
            zs["context rates, submitted + context term"].append(fit(off, ctx))
        for k, z in zs.items():
            z = np.array(z); print(f"  N={N:5d} {k:42s} mean z={z.mean():+.2f} sd={z.std():.2f}  z>=2.24: {(z >= 2.2414).mean():.3f}  z<=-2.24: {(z <= -2.2414).mean():.3f}")


def liftover():
    s3 = P._load_fasta_gz(P.EXT_DIR / "saccharomyces/sacCer3_dev.fa.gz", chrom_allow=set(og.YEAST_DEV_CHROMS)); s2 = P._load_saccer2_dev()
    for f in sorted((P.EXT_DIR / "saccharomyces/lifted_saccer3").glob("*.gz")):
        n = bad = 0; src = {tuple(l.split("\t")[:2]) for l in gzip.open(ROOT / "data/staged" / f.name.replace("_sacCer3_lifted", ""), "rt")}
        for l in gzip.open(f, "rt"):
            c, a, b = l.split("\t")[:3]
            if c in s3:
                n += 1; bad += (c, b) not in src or s3[c][int(a) - HW:int(a) + HW + 1].tobytes() != s2[c][int(b) - HW:int(b) + HW + 1].tobytes()
        print(f.name, "rows", n, "source missing or 147 bp mismatch", bad)


def bole():
    B = S.EXT_DIR / "brassicaceae_dev"; fa = S._load_fasta_gz(B / "bole.genomic.fna.gz")
    n = collections.Counter(); comp = str.maketrans("ACGT", "TGCA")
    p = subprocess.Popen(f"zcat {B}/gse75071/GSM1942116_B_oleracea_allc_total.tsv.gz | awk 'NR>1 && NR%997==0{{print $1,$2,$3,$4}}'", shell=True, stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        c, q, st, tri = l.split()
        if not c.isdigit():
            continue
        s = fa[f"NC_0277{47 + int(c)}.1"]; q = int(q)
        for rc in (False, True):  # test BOTH orientations on every chromosome, using the full trinucleotide
            z = len(s) - q if rc else q - 1; t = ("-" if st == "+" else "+") if rc else st
            g = s[z:z + 3] if t == "+" else s[max(z - 2, 0):z + 1].translate(comp)[::-1]
            n[c, rc, "n"] += 1; n[c, rc, "ok"] += g == tri
    for c in map(str, range(1, 10)):
        print(f"C{c}: n={n[c, False, 'n']} trinucleotide match forward {n[c, False, 'ok']/n[c, False, 'n']:.4f}, reverse-complement {n[c, True, 'ok']/n[c, True, 'n']:.4f}")


if __name__ == "__main__":
    og.enforce_origin_dev_lock(); a = sys.argv[1]
    calib(a[6:]) if a.startswith("calib:") else {"null": null, "liftover": liftover, "bole": bole}[a]()
