"""Pass 35: published-figure calculation of how many derived D. simulans changes are fixed in the two panels.
Split 0.242 My (Garrigan 2012 abstract), 10 generations/yr, pi 4Nmu = 0.032 short introns (Jackson 2017), constant-size neutral population, panmictic sample of n lines.
Assumption-heavy (real history has growth, structure and linked selection). No fly sequence data used."""
import numpy as np
rng = np.random.default_rng(35)
def run(n, T, reps=4000):
    """Times in units of 2N generations. One genome's private branch: from tip to split, then until sechellia's lineage joins the first shared node.
    Returns mean branch lengths: carried by genome 1 at all; carried by every one of n lines ('fixed'), sechellia not carrying it."""
    one = fix = near = 0.
    for _ in range(reps):
        L = [frozenset([i]) for i in range(n)]; t = 0.; sec = False
        while True:
            k = len(L); 
            if k == 1 and sec is False and t < T: fix_add = T - t; fix += fix_add; one += fix_add; t = T; continue
            r = k * (k - 1) / 2 if k > 1 else 0
            dt = rng.exponential(1 / r) if r else np.inf
            if not sec and t + dt > T: d = T - t; new = True
            else: d = dt; new = False
            g = next(x for x in L if 0 in x and 'S' not in x)
            one += d; s = len(g)
            if s == n: fix += d
            elif s >= n - 1: near += d
            t += d
            if new: L.append(frozenset(['S'])); sec = True; continue
            i, j = rng.choice(k, 2, replace=False); a = L[i] | L[j]; L = [x for q, x in enumerate(L) if q not in (i, j)] + [a]
            if any('S' in x and 0 in x for x in L): break
    return one / reps, fix / reps, near / reps
for ne_lab, pi in (("pi 0.032", .032), ("pi 0.020", .020), ("pi 0.010", .010)):
    mu = 2.8e-9; N = pi / 4 / mu; T = 0.242e6 * 10 / (2 * N)
    a = run(1 + 40, T, 1500)
    print(f"{ne_lab}: Ne={N/1e6:.2f}M split={T:.2f} x2N | fixed in 41 lines / all derived in one genome = {a[1]/a[0]:.3f}")
a = run(41, 1.21, 1500); print(f"split 1.21 x2N (Garrigan's own fitted value, N=1M): fixed in 41 lines / all derived in one genome = {a[1]/a[0]:.3f}")
