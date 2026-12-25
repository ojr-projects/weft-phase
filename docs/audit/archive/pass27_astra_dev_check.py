"""Read-only Pass 27 checks at 2416af5. Run in the project environment on human DEV only."""
from pathlib import Path
import gzip
import json
import re
import subprocess
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from investigations.cc_rotational_choice import session2_dev_primary as g2

ag = g2.ag


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def compare(a, b, path):
    if isinstance(a, dict):
        require(a.keys() == b.keys(), path)
        for key in a:
            compare(a[key], b[key], path + "/" + key)
    elif isinstance(a, float) or (
            isinstance(a, list) and all(isinstance(v, (int, float)) for v in a)):
        np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-12, err_msg=path)
    else:
        require(a == b, path)


def check_inputs():
    ag.enforce_astra_lock("DEV")
    handoff = (ROOT / "docs/audit/HANDOFF_AUDIT_27_ASTRA_DEV.md").read_text()
    ledger = re.findall(r"^\| `([\w./]+)` \| `([a-f0-9]+)`", handoff, re.M)
    require(len(ledger) == 13, "incomplete ledger")
    for name, digest in ledger:
        subprocess.run(["git", "diff", "--exit-code", "--quiet", "2416af5", "--", name],
                       cwd=ROOT, check=True)
        actual = ag.sha256_file(ROOT / name)
        if actual != digest:
            print("ledger mismatch", name, len(digest), "actual", actual)
    print("matched freeze", len(ledger))
    require(ag.sha256_file(g2.MANIFEST_PATH) ==
            "559570bc22ad5ee648b7da1fd2a7a6cd586f371698c7e16a08ddffc5847812d4", "manifest")
    require(ag.sha256_file(g2.HELA_DYADS_DEV) ==
            "55d934ab64b0018737c00056deaa7db46eb1d730d4a4f5b05a82eb6e1b8f43f0", "DEV dyads")
    cp = g2.CACHE_DIR / "rcca_dev.npz"
    for amended in (False, True):
        try:
            ag.load_validated_astra_cache(cp, g2.MANIFEST_PATH, "rcca", allow_amended_g1=amended)
        except RuntimeError as exc:
            require("Upstream Gate G1" in str(exc), str(exc))
        else:
            raise RuntimeError("G1 did not stop")
    # Explicit exploratory audit of the already submitted DEV outputs after both G1 stops.
    for key in ("accg", "pcawg_tandem", "rcca"):
        cache, manifest = ag.load_validated_astra_cache(
            g2.CACHE_DIR / f"{key}_dev.npz", g2.MANIFEST_PATH, key,
            require_g1_pass=False, expected_max_motif=2 if key == "accg" else 1)
        require(np.isin(cache["y"], [0, 1, 2] if key == "pcawg_tandem" else [0, 1]).all(), key)
        print(key, len(cache["y"]))
    for key, rec in manifest["scripts"].items():
        print("producer hash", key, ag.sha256_file(rec["path"]) == rec["sha256"])
    for rec in manifest["sources"]:
        if "sha256" in rec:
            require(ag.sha256_file(rec["path"]) == rec["sha256"], rec["role"])
    return cache


def centre(x, groups):
    _, inv, count = np.unique(groups, return_inverse=True, return_counts=True)
    sums = np.zeros((count.size,) + x.shape[1:], dtype=x.dtype)
    np.add.at(sums, inv, x)
    return x - (sums / count.reshape((-1,) + (1,) * (x.ndim - 1)))[inv]


def check_spectra(d, m, y, z, cov, result):
    group = d * 10 + m
    ry = centre(y, group)
    x = centre(cov, group)
    # Project complex spectra directly. Stratum means cancel under centred labels.
    z_adj = z - x @ (np.linalg.pinv(x) @ z)
    nd, inv = np.unique(d, return_inverse=True)
    reduce = csr_matrix((ry, (inv, np.arange(len(y)))), shape=(nd.size, len(y)))
    w = reduce @ ry
    mult = np.random.default_rng(2601).multinomial(nd.size, np.ones(nd.size) / nd.size, 20000)
    n = g2.N_ON
    for key, score in (("raw", z), ("resid_fwl", z_adj)):
        u = reduce @ score
        point = abs(u.sum(0) / w.sum()) ** 2
        power = abs((mult @ u) / (mult @ w)[:, None]) ** 2
        ci = np.quantile(power[:, :n].max(1) - power[:, n:].max(1), [.025, .975])
        ref = result["paired_spectrum_20k"][key]
        np.testing.assert_allclose(point, ref["power_63"], atol=1e-11)
        np.testing.assert_allclose(ci, ref["delta_nb_ci95"], atol=1e-11)
        ratio = point[:n].max() / point[n:].max()
        require(round(ratio, 4) == ref["r_nb"], "ratio")
        print(key, "R", ratio, "delta CI", ci, "peaks",
              1/g2.ALL_FREQS[point[:n].argmax()], 1/g2.ALL_FREQS[n + point[n:].argmax()])
    # Compare simulation scale with the observed amplitude on the SAME frozen score.
    f = z[:, g2.F0_IDX]
    prob = .54 + .08 * np.cos(np.angle(f) - np.deg2rad(-34.))
    pr = centre(prob, group)
    _, counts = np.unique(group, return_counts=True)
    inv_s = np.unique(group, return_inverse=True)[1]
    expected_w = pr @ pr + np.sum(prob * (1-prob) * (1 - 1/counts[inv_s]))
    print("injection ratio of expectations at f0 vs observed", abs(pr @ f)/expected_w,
          abs(ry @ f)/(ry @ ry))
    # Post hoc sensitivity only. Same sites, twin scores, denominators and registered grid
    # throughout. This isolates the effect of injection strength on a noisy power ratio.
    wave = (prob - .54) / .08
    centred = pr / .08
    def expected_amp(a):
        p = .54 + a * wave
        w = a*a * (centred @ centred) + np.sum(p*(1-p)*(1-1/counts[inv_s]))
        return a * abs(centred @ f) / w

    a = brentq(lambda v: expected_amp(v) - abs(ry @ f)/(ry @ ry), 0, .08)
    idx = np.argmin(abs(1/g2.ALL_FREQS - 13.028))
    zc = centre(z, group)
    def ratios(numer):
        pw = abs(numer)**2
        on = pw[..., :n].max(axis=-1)
        return np.stack((pw[..., idx]/on, pw[..., n:].max(axis=-1)/on), axis=-1)

    observed = ratios(ry @ zc)
    print("observed fixed competitor / on, max side / on", observed)
    for scale in (.08, a):
        rng = np.random.default_rng(2701)
        rates = .54 + scale * wave
        simulated = []
        for _ in range(40):
            labels = rng.random((50, len(y))) < rates
            simulated.append(ratios(labels @ zc))
        draws = np.vstack(simulated)
        print("scale", scale, "median ratios", np.median(draws, axis=0),
              "at least observed out of", len(draws), (draws >= observed).sum(0))
    dense = result["dense_continuous_spectrum"]
    periods = np.array(dense["periods"])
    pw = np.array(dense["power_raw_norm"])
    at13 = pw[np.argmin(abs(periods - 13.028))]
    print("dense competitor grid", periods[np.argmin(abs(periods - 13.028))],
          "over peak", at13/pw.max(), "over 10.3", at13/pw[np.argmin(abs(periods - 10.3))])
    print("registered nearest f0 period", 1/g2.ALL_FREQS[g2.F0_IDX])

def check_signs(chrom, pos, strand, d, m, y, block, f):
    dyads = {k: [] for k in ag.EXPECTED_DEV_CHROMS}
    with gzip.open(g2.HELA_DYADS_DEV, "rt") as src:
        next(src)
        for row in src:
            if (name := ag.extract_dev_chrom_from_line(row, 0)) is None:
                raise RuntimeError("unexpected chromosome in DEV dyads")
            dyads[name].append(int(row.split("\t", 2)[1]))
    off = np.full(len(y), np.nan)
    for j, name in enumerate(ag.EXPECTED_DEV_CHROMS):
        idx = chrom == j
        mid = pos[idx] + .5
        dy = np.sort(dyads[name])
        k = np.searchsorted(dy, mid - 73.5).clip(max=len(dy)-1)
        off[idx] = (mid - dy[k]) * (1 - 2. * strand[idx])
    hit = (off >= -72.5) & (off <= 73.5)
    ry = centre(y[hit], d[hit]*10 + m[hit])
    score = ry * np.exp(2j * np.pi * g2.F0 * off[hit])
    print("hits, gap", hit.sum(), np.angle((ry @ f[hit]) / score.sum(), deg=True))
    blocks, bi = np.unique(block[hit], return_inverse=True)
    by_strand = np.zeros((2, blocks.size), complex)
    np.add.at(by_strand, (strand[hit], bi), score)
    rng = np.random.default_rng(2605)
    rotation = np.exp(2j * np.pi * g2.F0 * np.arange(-5, 6))
    ge = np.zeros(2, dtype=int)
    for _ in range(1000):
        rot = rotation[rng.integers(11, size=blocks.size)]
        plus = by_strand[0] @ rot
        ge += np.abs([plus + by_strand[1] @ rot, plus + by_strand[1] @ rot.conj()]) >= abs(score.sum()) - 1e-12
    print("fixed hit shift exceedances, submitted / opposite signs", ge)


def main():
    r = check_inputs()
    result = json.loads(g2.OUT_JSON.read_text())
    _, inv, cnt = np.unique(r["chrom_i"].astype(np.int64) * 1_000_000_000_000 + r["p0"],
                            return_inverse=True, return_counts=True)
    np.testing.assert_array_equal(r["locus_recurrence"], cnt[inv])
    keep = r["kept_m6"] & ~r["is_cds"].astype(bool) & (cnt[inv] == 1)
    ch, pos, strand, d, m, y, b, z, c4, six, tx, coh, simple = (
        r[k][keep] for k in ("chrom_i", "p0", "strand", "donor_id", "motif", "y", "block_id",
                            "d_r12_m6", "comp4", "sixmer_id", "tx_strand", "cohort", "simple2"))
    y = y.astype(float)
    print("primary", y.size, "donors by cohort", [np.unique(d[coh == i]).size for i in (0, 1)])
    c12 = g2._make_comp12_from_raw(c4, c4)[0]
    cov = g2.build_covariate_design(six, tx, c12, cohort_id=coh)[:, 1:]
    check_spectra(d, m, y, z, cov, result)
    if "--spectra-only" in sys.argv:
        return
    f = z[:, g2.F0_IDX]
    check_signs(ch, pos, strand, d, m, y, b, f)
    a2 = g2._physical_a2_and_like_for_like(ch, pos, strand, y, d, m, b, f, cov)
    compare(a2, result["physical_a2_hela_overlay"], "physical overlay")
    print("matched physical overlay, including paired residual test")
    for mode, ref, seed in (("dual_donor_and_chrom", "dual_donor_chrom", 44),
                            ("chrom", "chrom", 43), ("donor", "donor", 42)):
        if mode == "donor" and "--donor-refits" not in sys.argv:
            continue
        cv = g2._grouped_cv_leak_free(np.c_[f.real, f.imag], y.astype(np.uint8),
                                      d, ch, six, tx, coh, c4, simple, mode=mode, seed=seed)
        target = result[f"cv_{ref}_leak_free"]
        print(mode, "replay vs frozen")
        for k in ("dp_half_obs_pp", "mean_delta_ll_per_event", "delta_ll_ci95_fixed_oof_donor_boot"):
            print(k, cv[k], target[k])
        if mode == "donor":
            print("OOB replay vs frozen", cv["refit_oob_bootstrap_100"], target["refit_oob_bootstrap_100"])


if __name__ == "__main__":
    main()
