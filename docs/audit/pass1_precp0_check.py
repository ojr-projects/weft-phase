"""Auditor (Claude Fable) Pass 1 / Pre-CP0 arithmetic checks for docs/BLUEPRINT.md section 2B.

Synthetic signals only; reads no project data and no split. Regenerates the three tables quoted in
docs/audit/AUDIT_LOG.md Pass 1 (Steers 2, 3, 4). Needs numpy + scipy. Runtime about 1 minute.

    python docs/audit/pass1_precp0_check.py
"""
import numpy as np
from scipy.signal.windows import dpss

rng = np.random.default_rng([2026, 12, 2])
F0 = 1 / 10.3
W, G, HALF = 60, 12, 400
TT = np.arange(-HALF, HALF)


def mt(x, t, f, tapers):
    """Multitaper complex coefficients at frequency f. x: (n, len); t: coordinates of the columns."""
    e = np.exp(-2j * np.pi * f * t)
    return np.stack([(x * (h * e)).sum(axis=1) for h in tapers])


def scross(x, centre, f, tapers, w=W, g=G):
    """Per-sequence C_m(f) as defined in BLUEPRINT 2B: disjoint left/right windows, guard g, shared origin."""
    tl = np.arange(centre - g // 2 - w, centre - g // 2)
    tr = np.arange(centre + g // 2, centre + g // 2 + w)
    zl = mt(x[:, tl + HALF], tl - centre, f, tapers)
    zr = mt(x[:, tr + HALF], tr - centre, f, tapers)
    return (zl * np.conj(zr)).mean(axis=0)


print("== 1. Leakage: power at f=1/10.3 from a unit sinusoid of another period (dB relative to a 10.3-bp sinusoid)")
for n, nw, k in [(60, 2.5, 4), (60, 3.5, 6), (147, 2.5, 4), (512, 2.5, 4), (512, 3.5, 6)]:
    tap = dpss(n, nw, k)
    t = np.arange(n)
    out = []
    for p in [10.3, 10.0, 10.6, 10.8, 11.5, 12.5, 9.0, 8.25, 7.5]:
        ph = rng.uniform(0, 2 * np.pi, 400)[:, None]
        out.append((p, (np.abs(mt(np.cos(2 * np.pi * t / p + ph), t, F0, tap)) ** 2).mean()))
    ref = out[0][1]
    print(f" len={n:3d} NW={nw} K={k} half-bandwidth={nw / n:.4f}/bp :",
          " ".join(f"{p}:{10 * np.log10(s / ref):+.1f}" for p, s in out[1:]))

print("\n== 2. S_cross vs anchor offset (one 147-bp 'nucleosome' at 0, random per-site phase, A=0.3, sigma=1, N=20000)")
N, A = 20000, 0.3
tap = dpss(W, 2.5, 4)
phi = rng.uniform(0, 2 * np.pi, N)[:, None]
x = A * (np.abs(TT) <= 73) * np.cos(2 * np.pi * F0 * TT + phi) + rng.standard_normal((N, TT.size))
c0 = scross(x, 0, F0, tap)
for off in [0, 5, 10, 20, 40, 73, 147, 300]:
    c = scross(x, off, F0, tap)
    print(f" anchor offset {off:3d} bp: mean Re C = {c.mean().real:+.3f}  z = {c.mean().real / (c.real.std() / np.sqrt(N)):+6.1f}"
          f"  retained = {c.mean().real / c0.mean().real:+.2f}")

print("\n== 3. Apparent 'phase jump' from period mismatch alone (continuous sinusoid, no discontinuity), analysed at 1/10.3")
for g_ in [12, 30, 60]:
    row = []
    for p in [10.0, 10.2, 10.3, 10.4, 10.6, 10.8, 11.1]:
        ph = rng.uniform(0, 2 * np.pi, 4000)[:, None]
        xs = np.cos(2 * np.pi * TT / p + ph) + 0.5 * rng.standard_normal((4000, TT.size))
        row.append(f"{p}:{np.degrees(-np.angle(scross(xs, 0, F0, tap, g=g_).sum())):+6.1f}")
    print(f" g={g_:2d}: dphi_hat (deg) by true period  " + "  ".join(row))
print(" expected: 360 * (W + g) * (1/p - 1/10.3) degrees, i.e. linear in g; a real jump would be constant in g")
