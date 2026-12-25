"""Auditor (Claude Fable) Pass 2 / Pre-CP0 checks of the registry in ROADMAP.md sections 2-3 at 781a0b7.

Part 1-3: synthetic sinusoids only. Part 4: sample-level signature exposure tables from the WEFT v1 cache
(metadata: no mutation coordinates, no chromosome, no split is read). Needs numpy + scipy.

    python docs/audit/pass2_precp0_check.py
"""
import csv
import os
import numpy as np
from scipy.signal.windows import dpss

rng = np.random.default_rng([2026, 12, 2, 2])
ON = np.linspace(1 / 10.6, 1 / 10.0, 13)
SB = np.concatenate([np.linspace(1 / 9.0, 1 / 7.5, 25), np.linspace(1 / 13.5, 1 / 11.5, 25)])
SB_CENTRE = np.array([1 / 8.25, 1 / 12.5])


def coef(x, t, f, taper):
    return (x * (taper * np.exp(-2j * np.pi * f * t))).sum(axis=1)


def scross_re(x, tt, f, w=67):
    """Re[mean C_m(f)] with the registered windows [-73,-7] and [+6,+72], NW=1, K=1."""
    tap = dpss(w, 1.0, 1)[0]
    tl, tr = np.arange(-73, -6), np.arange(6, 73)
    il, ir = tl - tt[0], tr - tt[0]
    return (coef(x[:, il], tl, f, tap) * np.conj(coef(x[:, ir], tr, f, tap))).mean().real


def s1_power(x, tt, f):
    """|mean Z(f)|^2 over the registered L=147 window, NW=1, K=1 (phase-locked sites)."""
    tap = dpss(147, 1.0, 1)[0]
    return abs(coef(x, tt, f, tap).mean()) ** 2


tt = np.arange(-73, 74)
print("== 1. Noise-free pure sinusoids: statistic across the registered bands (S_cross random phase; S1 phase-locked)")
print("   on = [10.0,10.6] grid; sb = [7.5,9.0] U [11.5,13.5] grid. Several candidate readings of 'on/sb'.")
for p in [10.3, 8.25, 12.5, 9.0, 11.5, 10.8, 11.1]:
    ph = rng.uniform(0, 2 * np.pi, 2000)[:, None]
    xr = np.cos(2 * np.pi * tt / p + ph)
    xl = np.cos(2 * np.pi * tt / p + 0.7) * np.ones((1, 1))
    c_on = np.array([scross_re(xr, tt, f) for f in ON])
    c_sb = np.array([scross_re(xr, tt, f) for f in SB])
    c_ct = np.array([scross_re(xr, tt, f) for f in SB_CENTRE])
    s_on = np.array([s1_power(xl, tt, f) for f in ON])
    s_sb = np.array([s1_power(xl, tt, f) for f in SB])
    print(f" P={p:5}: S_cross on(max)={c_on.max():+8.1f} sb(max)={c_sb.max():+8.1f} sb(min)={c_sb.min():+8.1f} sb(mean)={c_sb.mean():+8.1f}"
          f" | max/max={c_on.max() / c_sb.max():+6.2f} max/mean={c_on.max() / c_sb.mean():+7.2f} on/centres={c_on.max() / c_ct.max():+7.2f}"
          f" || S1 max/max={s_on.max() / s_sb.max():6.2f} max/mean={s_on.max() / s_sb.mean():7.2f}")

print("\n== 2. Ratio stability on noise only (no signal): S_cross on(max)/sb(mean) over 200 null draws of N=5000 windows")
r = []
for _ in range(200):
    x = rng.standard_normal((5000, tt.size))
    on = max(scross_re(x, tt, f) for f in ON[::4])
    sb = np.mean([scross_re(x, tt, f) for f in SB[::6]])
    r.append(on / sb)
r = np.array(r)
print(f" fraction of pure-noise draws with on/sb >= 2.0: {np.mean(r >= 2.0):.2f}; with on/sb < 0: {np.mean(r < 0):.2f};"
      f" 5th/50th/95th pct: {np.percentile(r, 5):+.1f} / {np.percentile(r, 50):+.1f} / {np.percentile(r, 95):+.1f}")

print("\n== 3. Null law of S1 = |Z|^2 with K=1 (complex Gaussian): median of the variance-normalised statistic")
z = (rng.standard_normal(200000) + 1j * rng.standard_normal(200000)) / np.sqrt(2)
print(f" median |Z|^2 / E|Z|^2 = {np.median(abs(z) ** 2):.4f} (chi2_2/2 median = ln 2 = 0.6931; chi2_1 median = 0.4549;"
      f" lambda computed against 0.4549 would read {np.median(abs(z) ** 2) / 0.4549:.2f} on a perfectly calibrated null)")

print("\n== 4. Donor concentration of SBS17b / SBS28 in the cached exposure tables (sample-level counts only)")
base = "/home/oliver/code/WEFT/data"
tables = {
    "PCAWG WGS": f"{base}/pcawg/PCAWG_sigProfiler_SBS_signatures_in_samples.csv",
    "nonPCAWG WGS": f"{base}/nonpcawg/nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv",
}
pooled = {"SBS17b": [], "SBS28": []}
both = 0
for name, path in tables.items():
    if not os.path.exists(path):
        print(f" {name}: table not found, skipped")
        continue
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    for sig in ["SBS17b", "SBS28"]:
        n = np.array([float(r_[sig]) for r_ in rows])
        nz = n[n > 0]
        kish = nz.sum() ** 2 / (nz ** 2).sum() if nz.size else 0.0
        top = np.sort(nz)[::-1]
        pooled[sig].extend(nz.tolist())
        print(f" {name:13s} {sig:6s}: samples={len(rows)} with>0={nz.size:4d} total={int(nz.sum()):8d} Kish N_eff={kish:6.1f}"
              f" top3 share={top[:3].sum() / max(nz.sum(), 1):.2f}")
    a = np.array([float(r_["SBS17b"]) for r_ in rows])
    b = np.array([float(r_["SBS28"]) for r_ in rows])
    both += int(((a > 0) & (b > 0)).sum())
    print(f" {name:13s} SBS28-positive samples also SBS17b-positive: {int(((a > 0) & (b > 0)).sum())}/{int((b > 0).sum())};"
          f" median SBS17b/SBS28 ratio in those = {np.median(a[(a > 0) & (b > 0)] / b[(a > 0) & (b > 0)]) if ((a > 0) & (b > 0)).any() else float('nan'):.1f}")
for sig, v in pooled.items():
    v = np.array(v)
    print(f" pooled {sig}: genome-wide total={int(v.sum())}, Kish N_eff={v.sum() ** 2 / (v ** 2).sum():.1f};"
          f" x0.51 DEV share before masking/thinning ~ {int(0.51 * v.sum())}")
