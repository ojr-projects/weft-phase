"""PARKED, exploratory, not a gate result. See NOTE.md. DEV only, read-only, prints to stdout.

Usage (repo root): python -B docs/audit/parked_two_halves/period_test.py {ceiling|human|mouse|pombe|yH4|yH3r1|yH3r2|yH3r3|fM|hM|mM}
fM, hM, mM are the fly, human and mouse MNase maps. Phases are learned on half the chromosomes and scored on the other half.
R is the 10.3 bp / sideband POWER ratio. `ceiling` scores a noise-free synthetic wave.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pass29_origin_stage1_check as A

O = np.arange(-73, 74.0); F0 = 1 / 10.3; HANN = np.sin(np.pi * (O + 73) / 146) ** 2
GRID = np.concatenate([np.linspace(1/9, 1/7.5, 25), np.linspace(1/10.6, 1/10.0, 13), np.linspace(1/13.5, 1/11.5, 25)])
SCAN = np.linspace(1/13.5, 1/7.5, 121)  # full scan, including the gaps that R skips
on, off = np.arange(25, 38), np.r_[0:25, 38:63]
rng = np.random.default_rng(1)


def windows(k):
    P, og, D = A.P, A.og, A.ROOT / "data/staged"
    if k == "fM":
        s = P._load_fasta_gz(P.DM6_DIR / "dm6.fa.gz", chrom_allow={"chr2L", "chr2R", "chr3L", "chr3R", "chrX"}); d, c = P._load_dm6_s2(s)
    elif k == "hM":
        s = P._load_fasta_gz(Path("/home/oliver/data/weft_shared/hg38.fa.gz"), chrom_allow=set(og.HUMAN_DEV_CHROMS))
        d = P._load_dyad_tsv(D / "human_gse36979_mnase_dev_dyads.tsv.gz", is_human=True); c = P._make_off_structure_controls(s, d, seed=36979)
    elif k == "mM":
        s = P._load_fasta_gz(A.ROOT / "data/ref/mm9_dev.fa.gz")
        d, c = (P._load_dyad_tsv(D / f"mouse_gse82127_mnase_dev_{x}.tsv.gz") for x in ("dyads", "ctrls"))
    else:
        s, d, c = A.load_map(k)
    W, ch = P._extract_windows(s, d); C, cc = P._extract_windows(s, c); h = sorted(set(ch))[::2]
    return W.astype(np.float32), C.astype(np.float32), np.isin(ch, h), np.isin(cc, h)


def kern(w, f, g=0, deg=2):
    w = w / w.sum(); B = np.column_stack([(O / 73) ** i for i in range(deg + 1)])
    q = w * np.exp(1j * (2 * np.pi * f * O + np.sign(O) * g))
    return q - (q @ B) @ np.linalg.solve(B.T @ (w[:, None] * B), B.T * w)


class Curve:
    """One phase curve per period: dyad jump J plus curvature Cv. Curvature is orthogonal to a slope, so it cannot change the period."""
    def __init__(s, m, J, Cv, F):
        w = np.where(abs(O) <= m, 0, HANN); a = abs(O) / 73; X = np.column_stack([a ** 0, a]); r = np.sqrt(w)
        h = a ** 2 - X @ np.linalg.lstsq(X * r[:, None], a ** 2 * r, rcond=None)[0]; h /= np.ptp(h[w > 0])
        s.K = np.array([[kern(w, f, j + 2 * np.pi * F0 * c * h) for j in J for c in Cv] for f in F])

    def amp(s, a_, b_):
        out = 0
        for a, b in ((a_, b_), (b_, a_)):
            za, zb = (np.einsum("fgo,bo->bfg", s.K, x, optimize=True) for x in (a, b))
            i = abs(za).argmax(2)[..., None]; za, zb = (np.take_along_axis(z, i, 2)[..., 0] for z in (za, zb))
            out = out + (zb * np.conj(za / abs(za))).real / 2
        return out


class Seg:
    """Independent phase per segment of length L; cross-chromosome power summed over segments. L=72-m gives the two halves."""
    def __init__(s, m, L, F):
        h = L // 2; cs = np.arange(m + 1 + h, 73 - h + 1, max(1, h // 2)); cs = cs if len(cs) else np.array([m + 1 + h])
        s.K = np.array([[kern(np.where(abs(O - c) <= h, np.cos(np.pi * (O - c) / (2 * h + 2)) ** 2, 0), f, deg=1) for f in F] for c in np.r_[-cs[::-1], cs]])

    def amp(s, a, b):
        p = (np.einsum("sfo,bo->bsf", s.K, a) * np.conj(np.einsum("sfo,bo->bsf", s.K, b))).real.sum(1)
        return np.sign(p) * np.sqrt(abs(p))


def R(a):
    u, v = a[:, on].max(1), a[:, off].max(1)
    return np.where(u <= 0, 0, (np.maximum(u, 0) / np.maximum(v, 1e-9)) ** 2)


def methods(m, F=GRID):
    J, Cv = np.arange(-12, 12) * np.pi / 12, np.linspace(-1.5, 1.5, 7)
    return {"rigid": Curve(m, [0], [0], F), "curve,smooth": Curve(m, [0], Cv, F), "curve,jump": Curve(m, J, [0], F), "curve,both": Curve(m, J, Cv, F),
            "seg35": Seg(m, 35, F), "seg51": Seg(m, 51, F), "halves": Seg(m, 72 - m, F)}


def boots(X, n=200, size=None):  # row 0 is the observed mean; the rest resample single sequences, not chromosome blocks
    N = size or len(X)
    return np.vstack([X.mean(0), rng.multinomial(N, np.ones(len(X)) / len(X), n).astype(np.float32) @ X / N]).astype(float)


if __name__ == "__main__":
    k = sys.argv[1]
    if k == "ceiling":
        c = np.array([np.cos(2 * np.pi * F0 * O + p) for p in np.arange(24) * np.pi / 12])
        for m in (5, 10):
            for nm, M in methods(m).items():
                r = R(M.amp(c, c)); print(f"mask{m:3d} {nm:13s} perfect 10.3 bp wave: R median {np.median(r):.2f}, min {r.min():.2f}")
        sys.exit()
    W, C, fw, fc = windows(k)
    a, b, c1, c2 = boots(W[fw]), boots(W[~fw]), boots(C[fc], size=800), boots(C[~fc], size=800)
    pc = lambda x: "[{:.2f},{:.2f}]".format(*np.percentile(x, [2.5, 97.5]))
    for m in (5, 10):
        for nm, M in methods(m).items():
            r = R(M.amp(a, b)); print(f"{k:6s} mask{m:3d} {nm:13s} R={r[0]:5.2f} {pc(r[1:])} controls with R>=2: {np.mean(R(M.amp(c1, c2)) >= 2):.2f}")
        for nm, M in {"rigid": Curve(m, [0], [0], SCAN), "halves": Seg(m, 72 - m, SCAN)}.items():
            p, q = (1 / SCAN[M.amp(*x).argmax(1)] for x in ((a, b), (c1, c2))); ib = lambda x: np.mean((x >= 10) & (x <= 10.6))
            print(f"{k:6s} mask{m:3d} {nm:13s} strongest period {p[0]:.2f} bp {pc(p[1:])}; inside 10.0-10.6: resamples {ib(p[1:]):.2f}, controls {ib(q):.2f}")
