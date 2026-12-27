"""PARKED, exploratory. Phase drift by distance from the dyad, and per-sequence shift/stretch scored on held-out blocks. See NOTE.md.

Usage (repo root): python -B docs/audit/parked_two_halves/warp_test.py {human|mouse|pombe|yH4|yH3r1|yH3r2|yH3r3}
"""
import sys
import numpy as np
from period_test import O, F0, kern, windows

k = sys.argv[1]; W, C, fw, _ = windows(k); W, C = W.astype(float), C.astype(float)
hann = lambda c, h: np.where(abs(O - c) < h, np.cos(np.pi * (O - c) / (2 * h)) ** 2, 0)
cs = [-56, -46, -36, -26, 26, 36, 46, 56]
z = np.array([W.mean(0) @ kern(hann(c, 17), F0, deg=1) for c in cs]); r = z.sum() / abs(z.sum())
print(f"{k} offset from a strict 10.3 bp cosine (bp):", " ".join(f"{c}:{x:+.2f}" for c, x in zip(cs, np.angle(z * np.conj(r)) / (2 * np.pi * F0))))
print(f"{k} wave amplitude:", " ".join(f"{c}:{x:.3f}" for c, x in zip(cs, abs(z))))
blk = ((O + 73) // 21).astype(int) % 2; keep = abs(O) > 10


def score(M, T, m):
    m = m & keep; t = np.where(m, T - T[m].mean(), 0); return M @ t / np.linalg.norm(t)


for mode in ("shift", "stretch"):
    for nm, M in (("dyads", W), ("controls", C)):
        f = fw if nm == "dyads" else np.arange(len(M)) % 2 == 0; v = [[], [], [], []]
        for tr, te in ((W[fw], M[~f]), (W[~fw], M[f])):  # template from the other chromosome half
            t = tr.mean(0) - tr.mean()
            T = [np.interp(O + x if mode == "shift" else O * (1 + x / 73), O, t) for x in range(-5, 6)]
            for a in (0, 1):  # choose the warp on alternating 21 bp blocks, score the others
                X, Y = (np.array([score(te, t_, blk == b) for t_ in T]) for b in (a, 1 - a)); b, i = X.argmax(0), np.arange(X.shape[1])
                for q, x in zip(v, (X[5], X[b, i], Y[5], Y[b, i])): q.append(x)
        q = [np.concatenate(x).mean() for x in v]
        print(f"{k} {mode:7s} {nm:8s} fitted blocks {q[0]:+.3f} -> {q[1]:+.3f}; held-out blocks {q[2]:+.3f} -> {q[3]:+.3f}")
