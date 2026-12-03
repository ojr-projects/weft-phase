"""Auditor (Claude Fable) Pass 6 / CP1 read-only checks at 8d9d39f. Writes nothing.

    python docs/audit/pass6_cp1_check.py human
    python docs/audit/pass6_cp1_check.py mouse

human
  A1. Rebuild the G1.A overlay r(d) = O(d)/E(d) for SBS17b with the expectation conditioned on the
      reference-strand k-mer centred on the mutated base, k = 1, 3, 5, 7 (k = 3 is the builder's
      registered normalisation and must reproduce the committed numbers). Does the 10-bp oscillation
      survive longer sequence context?
  A2. In-window mutation count vs the count expected from DEV-wide per-trinucleotide rates, at the
      called dyads and at dyads shifted by +375 bp (is the 1.56x obs/shift ratio composition?).
  A3. phi_mut-flank: phase of the mean WW-SS profile around off-dyad SBS17b mutations, with and
      without the central steps, and at sideband frequencies (is ~0 deg a central-spike artefact?).
  A4. phi_dyad,WW for each human dyad set with the dyad coordinate shifted by -2..+2 bp
      (a symmetric population profile must sit at 0 or 180 deg).
mouse
  B1. Subsampled rerun of the G1.B 5-fold chromosome-block CV with the builder's own feature functions.
  B2. G1.0 TA-AT: where the mean dyad-minus-control TA-AT profile carries its weight, and R_nb of the
      mean-profile spectrum with the central steps zeroed.
"""
import gzip
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pilot"))

from cp0_g03_dyads_and_acf import load_fasta_with_lens  # noqa: E402
from dsp_core import (  # noqa: E402
    ALL_FREQS, DEV_SETS, F0, N_ON, ON_FREQS, _basis, channel_signals, detrend_quad, encode_seqs,
    incumbent_per_and_acf_features, narrowband_metrics, raw_composition_4d, s1_coeffs,
)

STAGED = ROOT / "data" / "staged"
F0I = int(np.argmin(np.abs(ON_FREQS - F0)))
D = np.arange(-73, 74, dtype=np.float64)
LUT = np.full(256, 4, dtype=np.int8)
for ch, v in zip("ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    LUT[ord(ch)] = v


def load_staged_tsv(path, organism):
    by = {c: [] for c in DEV_SETS[organism]}
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            if p[0] in by:
                by[p[0]].append(int(p[1]))
    return {c: np.array(sorted(v), dtype=np.int64) for c, v in by.items()}


def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


def kmer_codes(b, k):
    n, h = b.size, k // 2
    code = np.zeros(n, dtype=np.int32)
    bad = np.zeros(n, dtype=bool)
    m = n - k + 1
    for j in range(k):
        seg = b[j:j + m]
        code[h:h + m] = code[h:h + m] * 4 + (seg & 3)
        bad[h:h + m] |= seg == 4
    code[bad] = -1
    code[:h] = -1
    code[n - h:] = -1
    return code


def spec(y):
    z = s1_coeffs(y[None, :], D, ALL_FREQS, detrend=True)[0]
    s = np.abs(z) ** 2
    r, dn = narrowband_metrics(s[:N_ON], s[N_ON:])
    yd = detrend_quad(y[None, :], D)[0]
    X = np.vstack([np.cos(2 * np.pi * F0 * D), np.sin(2 * np.pi * F0 * D)]).T
    a, b_ = np.linalg.lstsq(X, yd, rcond=None)[0]
    return dict(max_on=s[:N_ON].max(), R_nb=r, P=1.0 / ON_FREQS[int(np.argmax(s[:N_ON]))],
                phi=wrap(np.degrees(-np.angle(z[F0I]))), z=z[F0I], amp=float(np.hypot(a, b_)))


def load_muts():
    out = {}
    with gzip.open(STAGED / "human_dev_somatic.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t", 4)
            if p[0] != "SBS17b":
                continue
            out.setdefault(p[1], []).append(int(p[2]))
    return {c: np.array(sorted(v), dtype=np.int64) for c, v in out.items()}


def in_window(pos, dy):
    i = np.searchsorted(dy, pos)
    le = np.where(i > 0, pos - dy[np.maximum(i - 1, 0)], 10**9)
    ri = np.where(i < dy.size, dy[np.minimum(i, dy.size - 1)] - pos, 10**9)
    d = np.where(le <= ri, le, -ri)
    return d, np.minimum(le, ri)


def human():
    chroms = sorted(DEV_SETS["human"])
    seqs, _ = load_fasta_with_lens(ROOT / "data" / "shared" / "hg38.fa.gz", "human", set(chroms))
    muts = load_muts()
    sets = {n: load_staged_tsv(STAGED / f"{n}_dev_dyads.tsv.gz", "human")
            for n in ("human_gse296340_interphase", "human_gse36979_mnase")}
    KS = (1, 3, 5, 7)
    M = {n: {k: np.zeros((4 ** k, 147), dtype=np.int64) for k in KS} for n in sets}
    O = {n: {k: np.zeros((4 ** k, 147), dtype=np.int64) for k in KS} for n in sets}
    g3 = np.zeros(64)
    m3 = np.zeros(64)
    M3s = np.zeros(64)
    obs_shift = 0
    obs_true = 0
    ww_off = np.zeros(146)
    n_off = 0
    rng = np.random.default_rng(606)
    for c in chroms:
        s = seqs[c]
        b = LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        pos = muts.get(c, np.empty(0, dtype=np.int64))
        for k in KS:
            code = kmer_codes(b, k)
            if k == 3:
                g3 += np.bincount(code[code >= 0], minlength=64)
                cm = code[pos]
                m3 += np.bincount(cm[cm >= 0], minlength=64)
            for n, dys in sets.items():
                dy = dys[c]
                dy = dy[(dy >= 80) & (dy < b.size - 80)]
                for di in range(147):
                    col = code[dy + di - 73]
                    M[n][k][:, di] += np.bincount(col[col >= 0], minlength=4 ** k)
                d, near = in_window(pos, dy)
                ok = (near <= 73) & (code[pos] >= 0)
                np.add.at(O[n][k], (code[pos][ok], d[ok] + 73), 1)
                if k == 3 and n == "human_gse296340_interphase":
                    obs_true += int((near <= 73).sum())
                    dsh = np.clip(dy + 375, 80, b.size - 81)
                    for di in range(147):
                        col = code[dsh + di - 73]
                        M3s += np.bincount(col[col >= 0], minlength=64)
                    obs_shift += int((in_window(pos, np.sort(dsh))[1] <= 73).sum())
                    off = pos[(near > 73) & (pos > 600) & (pos < b.size - 600)]
                    if off.size > 12000:
                        off = rng.choice(off, 12000, replace=False)
                    sub = [s[int(p) - 73:int(p) + 74] for p in off]
                    sub = [x for x in sub if "N" not in x]
                    ww, _ = channel_signals(encode_seqs(sub))["WW-SS"]
                    ww_off += ww.sum(0)
                    n_off += len(sub)
            del code
        print(f"   done {c}", flush=True)

    print("\n== A1. r(d) for SBS17b with k-mer expectation (k=3 is the registered normalisation)")
    for n in sets:
        print(f"  {n}")
        ref = None
        for k in KS:
            Ok, Mk = O[n][k].astype(float), M[n][k].astype(float)
            C = Ok.sum(1)
            P = Mk / np.maximum(Mk.sum(1, keepdims=True), 1.0)
            E = C @ P
            r = Ok.sum(0) / E
            sp = spec(r - 1.0)
            if k == 3:
                ref = E
            print(f"    k={k}: n_in={int(Ok.sum())} contexts used={int((C > 0).sum())}  r min/max={r.min():.3f}/{r.max():.3f}  "
                  f"fit amp at f0={sp['amp']:.4f}  S1 max_ON={sp['max_on']:.4f}  R_nb={sp['R_nb']:.2f}  P*={sp['P']:.2f}  phi_rate={sp['phi']:+.2f}")
        for k in (5, 7):
            Ok, Mk = O[n][k].astype(float), M[n][k].astype(float)
            E = Ok.sum(1) @ (Mk / np.maximum(Mk.sum(1, keepdims=True), 1.0))
            sp = spec(E / ref - 1.0)
            print(f"    sequence-only prediction E_k{k}(d)/E_k3(d): min/max={(E / ref).min():.3f}/{(E / ref).max():.3f}  "
                  f"fit amp={sp['amp']:.4f}  R_nb={sp['R_nb']:.2f}  phi={sp['phi']:+.2f}")
        # mutated-base composition of the in-window mutations
        C1 = O[n][1].sum(1)
        print(f"    in-window reference base at mutated site A/C/G/T = {C1.tolist()}")
        # half-split of k=7 expectation noise: leave-one-out style check using only contexts with >= 2000 dyad-window occurrences
        Ok, Mk = O[n][7].astype(float), M[n][7].astype(float)
        big = Mk.sum(1) >= 20000
        E = Ok[big].sum(1) @ (Mk[big] / Mk[big].sum(1, keepdims=True))
        r = Ok[big].sum(0) / E
        sp = spec(r - 1.0)
        print(f"    k=7, contexts with >=20,000 window occurrences only: n_in={int(Ok[big].sum())}  r min/max={r.min():.3f}/{r.max():.3f}  "
              f"fit amp={sp['amp']:.4f}  R_nb={sp['R_nb']:.2f}  phi_rate={sp['phi']:+.2f}")

    print("\n== A2. In-window count vs DEV-wide per-trinucleotide rate expectation (interphase dyads)")
    rate = m3 / np.maximum(g3, 1.0)
    e_true = float(M["human_gse296340_interphase"][3].sum(1) @ rate)
    e_sh = float(M3s @ rate)
    print(f"    called dyads : obs={obs_true} exp={e_true:.0f} obs/exp={obs_true / e_true:.3f}")
    print(f"    +375 bp shift: obs={obs_shift} exp={e_sh:.0f} obs/exp={obs_shift / e_sh:.3f}   obs ratio true/shift={obs_true / obs_shift:.3f}  exp ratio={e_true / e_sh:.3f}")

    print("\n== A3. phi_mut-flank from the mean WW-SS profile around off-dyad SBS17b mutations")
    prof = ww_off / n_off
    t = np.arange(-72.5, 73.0, 1.0)
    print(f"    n={n_off}; central profile t=-3.5..+3.5: {np.round(prof[69:77], 3).tolist()}; mean elsewhere={prof[np.abs(t) > 6].mean():.3f}")
    for tag, cut in (("full", 0), ("|t|<=3.5 set to flank mean", 3.5), ("|t|<=6.5 set to flank mean", 6.5)):
        p2 = prof.copy()
        if cut:
            p2[np.abs(t) <= cut] = prof[np.abs(t) > cut].mean()
        z = s1_coeffs(p2[None, :], t, ALL_FREQS, detrend=True)[0]
        s = np.abs(z) ** 2
        r, _ = narrowband_metrics(s[:N_ON], s[N_ON:])
        sbi = [N_ON + 0, N_ON + 12, N_ON + 24, N_ON + 25, N_ON + 49]
        print(f"    {tag:28s} |Z(f0)|={abs(z[F0I]):.4f} phi(f0)={wrap(np.degrees(-np.angle(z[F0I]))):+.2f}  R_nb={r:.2f}  "
              f"sideband |Z|,phi: " + ", ".join(f"{1 / ALL_FREQS[i]:.1f}bp {abs(z[i]):.3f} {wrap(np.degrees(-np.angle(z[i]))):+.0f}" for i in sbi))

    print("\n== A4. phi_dyad,WW with the dyad coordinate shifted (chr22 + chr13)")
    for n in ("human_gse296340_interphase", "human_gse296340_metaphase", "human_gse36979_mnase"):
        dys = load_staged_tsv(STAGED / f"{n}_dev_dyads.tsv.gz", "human")
        row = []
        for sh in (-2, -1, 0, 1, 2):
            zs, nn = 0, 0
            for c in ("chr22", "chr13"):
                s = seqs[c]
                ww, tt = channel_signals(encode_seqs([s[int(p) + sh - 73:int(p) + sh + 74] for p in dys[c]]))["WW-SS"]
                zs = zs + s1_coeffs(ww, tt, ALL_FREQS, detrend=True).sum(0)
                nn += ww.shape[0]
            row.append(f"{sh:+d}:{wrap(np.degrees(-np.angle(zs[F0I]))):+.1f}")
        print(f"    {n:28s} n={nn}  " + "  ".join(row))


def mouse():
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    folds = {"chr1": 0, "chr19": 0, "chr3": 1, "chr17": 1, "chr5": 2, "chr15": 2, "chr7": 3, "chr13": 3, "chr9": 4, "chr11": 4}
    seqs, _ = load_fasta_with_lens(ROOT / "data" / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))
    rng = np.random.default_rng(607)
    for name in ("mouse_gse82127_mnase", "mouse_gse82127_chem"):
        d = load_staged_tsv(STAGED / f"{name}_dev_matched_dyads.tsv.gz", "mouse")
        ct = load_staged_tsv(STAGED / f"{name}_dev_matched_ctrls.tsv.gz", "mouse")
        y, fo, raw, fs, fp, fa = [], [], [], [], [], []
        ta = {(q, l): np.zeros(146) for q in ("TA-AT", "WW-SS") for l in (0, 1)}
        nta = {1: 0, 0: 0}
        for c in sorted(folds):
            for lab, pos in ((1, d[c]), (0, ct[c])):
                take = rng.choice(pos, min(pos.size, 20000), replace=False)
                codes = encode_seqs([seqs[c][int(p) - 73:int(p) + 74] for p in take])
                a, b_, c_ = incumbent_per_and_acf_features(codes)
                fs.append(a); fp.append(b_); fa.append(c_)
                raw.append(raw_composition_4d(codes))
                y.append(np.full(take.size, lab)); fo.append(np.full(take.size, folds[c]))
                sg = channel_signals(codes)
                for q in ("TA-AT", "WW-SS"):
                    ta[(q, lab)] += sg[q][0].sum(0)
                nta[lab] += take.size
        y, fo = np.concatenate(y), np.concatenate(fo)
        raw, ext = np.vstack(raw), {"M0": None, "M_per": np.vstack(fp), "M_acf": np.vstack(fa), "M_scross": np.vstack(fs)}
        oof = {m: np.empty(y.size) for m in ext}
        for k in range(5):
            tr, te = fo != k, fo == k
            mu, sd = raw[tr].mean(0), raw[tr].std(0)
            z_tr, z_te = (raw[tr] - mu) / sd, (raw[te] - mu) / sd
            X0tr, X0te = np.hstack([z_tr, z_tr ** 2, z_tr ** 3]), np.hstack([z_te, z_te ** 2, z_te ** 3])
            for m, e in ext.items():
                if e is None:
                    Xtr, Xte = X0tr, X0te
                else:
                    me, se = e[tr].mean(0), e[tr].std(0)
                    Xtr, Xte = np.hstack([X0tr, (e[tr] - me) / se]), np.hstack([X0te, (e[te] - me) / se])
                oof[m][te] = LogisticRegression(C=1.0, max_iter=1000).fit(Xtr, y[tr]).predict_proba(Xte)[:, 1]
        au = {m: roc_auc_score(y, oof[m]) for m in ext}
        print(f"== B1. {name}: n={y.size}  AUROC " + "  ".join(f"{m}={v:.4f}" for m, v in au.items())
              + f"  dAUROC(M_scross - max inc)={au['M_scross'] - max(au['M_per'], au['M_acf']):+.4f}")
        for j, chn in enumerate(("W-S", "WW-SS", "TA-AT", "YR-RY")):
            print(f"      single-feature AUROC {chn:6s}: S_cross={roc_auc_score(y, ext['M_scross'][:, j]):.4f}  per={roc_auc_score(y, ext['M_per'][:, j]):.4f}  acf={roc_auc_score(y, ext['M_acf'][:, j]):.4f}")
        for q in ("TA-AT", "WW-SS"):
            t = np.arange(-72.5, 73.0, 1.0)
            pd_, pc = ta[(q, 1)] / nta[1], ta[(q, 0)] / nta[0]
            top = np.argsort(-np.abs(pd_ - pc))[:6]
            print(f"== B2. {name} {q} mean profile (dyad, ctrl) at the six largest |difference| steps: "
                  + ", ".join(f"t={t[i]:+.1f}: {pd_[i]:.3f}/{pc[i]:.3f}" for i in sorted(top)))
            print(f"      flank mean dyad/ctrl (|t|>6.5): {pd_[np.abs(t) > 6.5].mean():.4f}/{pc[np.abs(t) > 6.5].mean():.4f}")
            for cut in (0, 3.5, 6.5, 12.5, 22.5):
                a, b_ = pd_.copy(), pc.copy()
                if cut:
                    a[np.abs(t) <= cut] = pd_[np.abs(t) > cut].mean()
                    b_[np.abs(t) <= cut] = pc[np.abs(t) > cut].mean()
                B = _basis(t, ALL_FREQS, nw=1.0)
                sd_ = np.abs(detrend_quad(a[None, :], t) @ B)[0] ** 2 - np.abs(detrend_quad(b_[None, :], t) @ B)[0] ** 2
                r, dn = narrowband_metrics(sd_[:N_ON], sd_[N_ON:])
                print(f"      central |t|<={cut}: zeroed -> T_diff max_ON={sd_[:N_ON].max():.6f} P*={1 / ON_FREQS[int(np.argmax(sd_[:N_ON]))]:.2f} R_nb={r:.2f} Delta_nb={dn:+.6f}")


if __name__ == "__main__":
    {"human": human, "mouse": mouse}[sys.argv[1]]()
