"""Read-only reproduction and stress checks for Astra 071e263, from frozen DEV products.

Run from repository root, with OPENBLAS_NUM_THREADS=1. No raw or external inputs.
The cache fingerprints pin this audit, not the provenance of the builder's run.
"""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from investigations.cc_rotational_choice import dsp_cc as cc


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    with (ROOT / path).open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def groups(key):
    return np.unique(key, return_inverse=True)[1]


def aggregate(group, matrix):
    out = np.zeros((group.max() + 1, matrix.shape[1]), dtype=np.result_type(matrix, np.float64))
    np.add.at(out, group, matrix)
    return out


def centre(group, matrix):
    return matrix - (aggregate(group, matrix) / np.bincount(group)[:, None])[group]


def contrast(donor, motif, y, z):
    s = groups(10 * donor + motif)
    residual = centre(s, y[:, None])[:, 0]
    return aggregate(groups(donor), residual[:, None] * z), np.bincount(
        groups(donor), weights=residual**2)


def band(estimate):
    power = abs(estimate)**2
    return power[..., :cc.N_ON].max(-1) - power[..., cc.N_ON:].max(-1)


def interval(values):
    return np.round(np.quantile(values, [.025, .975]), 8).tolist()


def spectra(donor, motif, y, raw, cov, frozen, draws=20000):
    # Match the builder's fixed-design residualisation, keeping the same random
    # donor multiplicities for both spectra. These are conditional diagnostics.
    adjusted = (cc.residualize_matrix(raw.real, cov)
                + 1j * cc.residualize_matrix(raw.imag, cov))
    u, w = contrast(donor, motif, y, np.hstack([raw, adjusted]))
    point = (u.sum(0) / w.sum()).reshape(2, -1)
    rng = np.random.default_rng(2601)
    weights = rng.multinomial(len(w), np.full(len(w), 1 / len(w)), size=draws)
    boot = ((weights @ u) / (weights @ w)[:, None]).reshape(draws, 2, -1)
    delta = band(boot)
    for j, kind in enumerate(("raw", "resid")):
        spec = frozen["spectrum_63freq_" + kind]
        require(abs(band(point[j]) - spec["delta_nb"]) < 1e-9, "spectrum mismatch")
        # Reproduce both original 500-draw intervals before comparing matched draws.
        old = np.random.default_rng(42+j).multinomial(len(w), np.full(len(w), 1/len(w)), size=500)
        old_boot = (old @ u.reshape(len(w), 2, -1)[:, j]) / (old @ w)[:, None]
        np.testing.assert_allclose(np.quantile(band(old_boot), [.025, .975]),
                                   spec["delta_nb_ci95"], atol=1e-9)
        if not j:
            np.testing.assert_allclose(abs(point[j])**2, spec["power_63"], atol=1e-10)
        p = abs(point[j])**2
        side = cc.N_ON + np.argmax(p[cc.N_ON:])
        print(kind, "ON/SB maximum periods", 1 / cc.ALL_FREQS[p[:cc.N_ON].argmax()],
              1 / cc.ALL_FREQS[side], "fixed f0 / best SB power", p[cc.F0_IDX]/p[side],
              "paired donor bootstrap delta CI", interval(delta[:, j]))
    print("change in excess (adjusted minus raw) CI", interval(delta[:, 1] - delta[:, 0]))


def sideband_check(donor, motif, y, raw, cov, blocks, on_index):
    # Exploratory score check for *additional* spectral structure after fitting
    # the fixed A1 pair of axes. Preserve covariance across all 50 control bins
    # with one wild multiplier per donor. This is not a two-way calibrated gate.
    s = groups(10*donor+motif)
    f0 = raw[:, on_index]
    nuisance = centre(s, np.column_stack([cov, f0.real, f0.imag]))
    target = centre(s, y[:, None])
    side = centre(s, raw[:, cc.N_ON:])
    resid = cc.residualize_matrix(target, nuisance)
    contributions = resid * cc.residualize_matrix(side, nuisance)
    scores = aggregate(groups(donor), contributions)
    observed = abs(scores.sum(0)).max()
    rng = np.random.default_rng(2603)
    signs = rng.choice([-1., 1.], size=(20000, len(scores)))
    maxima = abs(signs @ scores).max(1)
    j = abs(scores.sum(0)).argmax()
    print("adjusted for period", 1/cc.ALL_FREQS[on_index],
          "conditional sideband max period", 1/cc.ALL_FREQS[cc.N_ON:][j],
          "donor wild max p", (1+(maxima >= observed).sum())/(1+len(maxima)))
    # Additional diagnostic at the selected frequency, Bonferroni over all SB bins.
    v = contributions[:, j]
    u = np.column_stack([v.real, v.imag])
    def meat(key):
        a = aggregate(groups(key), u)
        return a.T @ a
    sandwich = meat(donor) + meat(blocks) - meat(donor.astype(np.int64)*(blocks.max()+1)+blocks)
    require(np.linalg.eigvalsh(sandwich).min() > 0, "nonpositive sideband covariance")
    t2 = u.sum(0) @ np.linalg.solve(sandwich, u.sum(0))
    print("two-way asymptotic p x 50", min(1., side.shape[1]*np.exp(-t2/2)))


def physical(chrom, pos, strand):
    path = Path("data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    require(digest(path) == "55d934ab64b0018737c00056deaa7db46eb1d730d4a4f5b05a82eb6e1b8f43f0",
            "DEV dyad identity changed")
    by_chrom = {c: [] for c in cc.DEV_CHROMS}
    with gzip.open(ROOT / path, "rt") as handle:
        next(handle)
        for row in handle:
            name = cc.assert_dev_only(row.partition("\t")[0])
            by_chrom[name].append(int(row.split("\t")[1]))
    offset = np.full(len(chrom), np.nan)
    for j, name in enumerate(cc.DEV_CHROMS):
        cc.assert_dev_only(name)
        d = np.sort(by_chrom[name])
        ix = np.flatnonzero(chrom == j)
        centre_pos = pos[ix] + .5
        direction = 1. - 2. * strand[ix]
        a = np.searchsorted(d, centre_pos - 73.5)
        b = np.searchsorted(d, centre_pos + 73.5, side="right")
        require(np.all(b-a <= 1), "expected disjoint dyads")
        mask = b > a
        offset[ix[mask]] = direction[mask] * (centre_pos[mask] - d[a[mask]])
    return offset


def compare(hit, offset, donor, motif, y, a1, blocks, cov):
    # Use common informative events, common orientation and common MH weights.
    dyad = np.exp(2j*np.pi*cc.F0*offset[hit])
    d, m, label, b = donor[hit], motif[hit], y[hit], blocks[hit]
    x = np.column_stack([dyad, a1[hit]])
    u, w = contrast(d, m, label, x)
    rng = np.random.default_rng(2602)
    draws = rng.multinomial(len(w), np.full(len(w), 1/len(w)), size=20000)
    theta = u.sum(0)/w.sum()
    phase = np.angle(theta, deg=True)
    gap = np.angle(theta[1]*theta[0].conjugate(), deg=True)
    sample = draws @ u
    gaps = np.angle(sample[:, 1]*sample[:, 0].conj(), deg=True)
    print("hits", len(d), "A2+, A1 MH angles", phase, "gap", gap,
          "donor-only gap CI", interval(gap + (gaps-gap+180) % 360 - 180))
    # Linear probability diagnostic. Absorb donor x motif, control for covariates,
    # use the full sandwich with both donor and block clustering (no df scaling).
    s = groups(10*d+m)
    cols = np.column_stack([dyad.real, dyad.imag, a1[hit].real, a1[hit].imag])
    design = centre(s, np.column_stack([cols/cols.std(0), cov[hit]]))
    target = centre(s, label[:, None])[:, 0]
    inverse = np.linalg.pinv(design)
    fit = inverse @ target
    influence = (inverse[:4] * (target - design @ fit)).T
    def meat(key):
        z = aggregate(groups(key), influence)
        return z.T @ z
    v = meat(d) + meat(b) - meat(d.astype(np.int64)*(b.max()+1)+b)
    require(np.linalg.eigvalsh(v).min() > 0, "nonpositive sandwich")
    print("adjusted joint CGM z [A2 cos, A2 sin, A1 Re, A1 Im]", fit[:4]/np.sqrt(v.diagonal()))


def main():
    require(digest("splits/CORDUROY_DEV_LOCK.json") ==
            "d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd", "not frozen DEV lock")
    split = (ROOT/"splits/human_chrom_splits.tsv").read_text().splitlines()[1:]
    require(tuple(x.split()[2] for x in split if x.split()[-1]=="DEV") == cc.DEV_CHROMS,
            "DEV mapping changed")
    ledger = (ROOT/"docs/audit/HANDOFF_AUDIT_26_ASTRA_DEV.md").read_text()
    files = re.findall(r"^\| `((?:investigations/cc_rotational_choice|results)/[\w.]+)` \| `([\da-f]+)`", ledger, re.M)
    require(len(files) == 9, "ledger format changed")
    for path, claimed in files:
        actual = digest(path)
        if actual != claimed:
            print("ledger mismatch", path, "claimed length", len(claimed), "actual", actual)
    frozen = json.loads((ROOT/"results/cc_choice_dev_primary.json").read_text())
    cache = Path("investigations/cc_rotational_choice/cache_dev/rcca_dev.npz")
    require(digest(cache) == "ec3faeb2b331f6e16eb46d3203abb9491f20606358092bd1091a8b9144e22be5",
            "DEV cache identity changed")
    with np.load(ROOT/cache, allow_pickle=False) as r:
        ci = r["chrom_i"]
        require(np.all((ci >= 0) & (ci < len(cc.DEV_CHROMS))), "unknown DEV code")
        keep = r["kept_m6"]
        c = ci[keep]
        p, strand, donor, motif, y, block, z = (r[k][keep] for k in
            ("p0", "strand", "donor_id", "motif", "y", "block_id", "d_r12_m6"))
        cov = cc.build_covariate_design(*(r[k][keep] for k in
            ("sixmer_id", "tx_strand", "comp12", "cohort")))
    require(np.all((block == c*1_000_000+p//10000) & (y <= 1) & (motif <= 1)), "cache schema")
    idx = np.lexsort((p, c, donor))
    require(np.all((np.diff(donor[idx]) != 0) | (np.diff(c[idx]) != 0) |
                   (np.diff(p[idx]) >= 200)), "donor spacing")
    spectra(donor, motif, y, z, cov, frozen)
    for j in (cc.F0_IDX, int(np.argmax(frozen["spectrum_63freq_raw"]["power_63"][:cc.N_ON]))):
        sideband_check(donor, motif, y, z, cov, block, j)
    offset = physical(c, p, strand)
    for upper in (73.5, 72.5):
        hit = (offset >= -72.5) & (offset <= upper)
        if upper == 73.5:
            require(hit.sum() == frozen["physical_a2_hela_overlay"]["n_events_hitting_dyad_pm73"],
                    "geometry mismatch")
        compare(hit, offset, donor, motif, y, z[:, cc.F0_IDX], block, cov)


if __name__ == "__main__":
    main()
