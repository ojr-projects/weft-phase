#!/usr/bin/env python3
"""CP0 Gate G0.2: Real-Genome Exchangeable Null Calibration & Oracle-Fail Checks (Hard Kill #1).

Runs on strictly non-overlapping tiled windows from DEV/null-calibration genomes ONLY:
  - Human chr22 (strictly inside DEV, umap k50 == 1.0 & RepeatMasker-masked; VAULT_FINAL guard first!)
  - Yeast DEV chromosomes (sacCer2: chrI, chrIII, chrV, chrVII, chrIX, chrXI, chrXIII, chrXV)
  - E. coli K-12 MG1655 (RefSeq NC_000913.3)
  - M. fervidus DSM 2088 (RefSeq NC_014658.1)

Uses n_draws = 10,000 evaluation draws (against n_ref = 20,000 independent calibration draws)
so Monte Carlo SE(lambda) ~ 0.023 and SE(FWER) ~ 0.0022 (strictly sharper than 1,000 draws):
  - Empirical FWER <= 0.065 (target 0.05)
  - Genomic inflation lambda in [0.95, 1.05] under exact null laws (Steer 11a):
      (i)  lambda_S1     = median(|Z|^2 / sigma2_hat) / ln(2)         (2-df complex Gaussian)
      (ii) lambda_Scross = median(z^2(Re C)) / 0.4549                 (1-df chi2_1)
      (iii) lambda_p     = median(chi2_1.isf(p_perm)) / 0.4549        (grid-max permutation p)
  - Mandatory Oracle-Fail checks (must FAIL with FWER > 0.15):
      (a) Unthinned overlapping window sampling (stride = 10 bp)
      (b) Unstratified GC-shifted halves (top-GC vs bottom-GC without detrending/matching)

Writes results/cp0_g02_real_nulls.json.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import json
import tarfile
from pathlib import Path
import numpy as np
from scipy.stats import chi2

from dsp_core import (
    DEV_SETS,
    F0,
    ON_FREQS,
    channel_signals,
    encode_seqs,
    is_vault_final,
    s1_coeffs,
    scross_per_seq,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_g02_real_nulls.json"
LN2 = float(np.log(2.0))
CHI2_1_MED = float(chi2.ppf(0.5, df=1))


def load_fasta_seqs(path: Path, organism: str | None = None, keep_chroms: set[str] | None = None) -> dict[str, str]:
    """Read FASTA (plain, .gz, or .tar.gz) with VAULT_FINAL exclusion guard as VERY FIRST statement."""
    seqs: dict[str, list[str]] = {}

    def _parse_lines(lines):
        cur = None
        for raw in lines:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if organism is not None and is_vault_final(organism, name):
                    cur = None
                    continue
                if keep_chroms is not None and name not in keep_chroms:
                    cur = None
                    continue
                cur = name
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.upper())

    if path.name.endswith(".tar.gz"):
        with tarfile.open(path, "r:gz") as tf:
            for member in tf.getmembers():
                if not member.isfile() or not member.name.endswith(".fa"):
                    continue
                f = tf.extractfile(member)
                if f is not None:
                    _parse_lines(line.decode("ascii", errors="ignore") for line in f)
    elif path.name.endswith(".gz"):
        with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
            _parse_lines(fh)
    else:
        with open(path, "r", encoding="ascii", errors="ignore") as fh:
            _parse_lines(fh)
    return {k: "".join(v) for k, v in seqs.items()}


def build_chr22_valid_mask(chr_len: int) -> np.ndarray:
    """Build umap k50 == 1.0 minus RepeatMasker (and TRF if present) valid mask on chr22."""
    umap = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
    rmsk = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    trf = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    mask = np.zeros(chr_len, dtype=np.bool_)
    with gzip.open(umap, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) >= 3 and p[0] == "chr22":
                mask[max(0, int(p[1])) : min(chr_len, int(p[2]))] = True
    with gzip.open(rmsk, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) >= 8 and p[5] == "chr22":
                mask[max(0, int(p[6])) : min(chr_len, int(p[7]))] = False
    if trf.exists() and trf.stat().st_size > 0:
        with gzip.open(trf, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) >= 4 and p[1] == "chr22":
                    mask[max(0, int(p[2])) : min(chr_len, int(p[3]))] = False
    return mask


def extract_tiled_windows(
    seqs: dict[str, str], win_len: int = 147, stride: int = 200, valid_masks: dict[str, np.ndarray] | None = None
) -> np.ndarray:
    """Extract strictly non-overlapping (when stride >= win_len) ACGT-only windows as (N, win_len) uint8."""
    chunks = []
    half = win_len // 2
    for chrom, s in seqs.items():
        n = len(s)
        vm = valid_masks.get(chrom) if valid_masks else None
        valid_seqs = []
        for start in range(0, n - win_len + 1, stride):
            if vm is not None and not vm[start + half]:
                continue
            sub = s[start : start + win_len]
            if "N" in sub:
                continue
            valid_seqs.append(sub)
        if valid_seqs:
            chunks.append(encode_seqs(valid_seqs))
    return np.vstack(chunks) if chunks else np.empty((0, win_len), dtype=np.uint8)


def _perm_pvals(ref_vals: np.ndarray, obs_vals: np.ndarray) -> np.ndarray:
    """Exact empirical right-tail permutation p-values using sorted reference array (O(M log M))."""
    sref = np.sort(ref_vals)
    # Count elements in sref >= obs
    idx = np.searchsorted(sref, obs_vals, side="left")
    ge = sref.size - idx
    return (ge + 1.0) / (sref.size + 1.0)


def _run_draws_chunk(args) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    z_r, z_i, z_sq, c_on, c_sq, n_use, f0_idx, m, seed = args
    rng = np.random.default_rng(seed)
    n_avail = c_on.shape[0]
    a1 = np.empty(m, dtype=np.float64)
    a2 = np.empty(m, dtype=np.float64)
    a3 = np.empty(m, dtype=np.float64)
    a4 = np.empty(m, dtype=np.float64)
    inv_n = 1.0 / n_use
    denom_var = n_use / (n_use - 1.0)
    for d in range(m):
        idx = rng.choice(n_avail, size=2 * n_use, replace=False)
        ia, ib = idx[:n_use], idx[n_use:]
        mr_a, mi_a = z_r[ia].mean(axis=0), z_i[ia].mean(axis=0)
        mr_b, mi_b = z_r[ib].mean(axis=0), z_i[ib].mean(axis=0)
        va = (z_sq[ia].mean(axis=0) - (mr_a * mr_a + mi_a * mi_a)) * denom_var
        vb = (z_sq[ib].mean(axis=0) - (mr_b * mr_b + mi_b * mi_b)) * denom_var
        dz2 = (mr_a - mr_b) ** 2 + (mi_a - mi_b) ** 2
        stat_s1 = dz2 / np.maximum((va + vb) * inv_n, 1e-12)
        a1[d] = stat_s1[f0_idx]
        a3[d] = stat_s1.max()
        mc_a, mc_b = c_on[ia].mean(axis=0), c_on[ib].mean(axis=0)
        vca = (c_sq[ia].mean(axis=0) - mc_a * mc_a) * denom_var
        vcb = (c_sq[ib].mean(axis=0) - mc_b * mc_b) * denom_var
        z2_c = ((mc_a - mc_b) ** 2) / np.maximum((vca + vcb) * inv_n, 1e-12)
        a2[d] = z2_c[f0_idx]
        a4[d] = z2_c.max()
    return a1, a2, a3, a4


def evaluate_null_panel(
    codes: np.ndarray, n_draws: int, n_ref: int, n_blocks_target: int, seed_base: list[int]
) -> dict:
    """Run n_draws exchangeable split-half null tests against n_ref reference draws across 6 workers."""
    n_avail = codes.shape[0]
    n_use = min(n_blocks_target, n_avail // 2)
    if n_use < 50:
        return {"skipped": True, "n_avail": int(n_avail), "n_use": int(n_use)}

    sigs = channel_signals(codes)
    x_ws, t_ws = sigs["W-S"]
    z_on = s1_coeffs(x_ws, t_ws, ON_FREQS)
    c_on = scross_per_seq(x_ws, t_ws, ON_FREQS).real
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))
    z_r, z_i = np.ascontiguousarray(z_on.real), np.ascontiguousarray(z_on.imag)
    z_sq = z_r * z_r + z_i * z_i
    c_sq = c_on * c_on

    n_workers = 6
    def _run_parallel(total_m: int, tag: int):
        per = total_m // n_workers
        rem = total_m - per * n_workers
        tasks = [
            (z_r, z_i, z_sq, c_on, c_sq, n_use, f0_idx, per + (1 if w < rem else 0), seed_base + [tag, w])
            for w in range(n_workers)
        ]
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            parts = list(ex.map(_run_draws_chunk, tasks))
        return tuple(np.concatenate([p[k] for p in parts]) for k in range(4))

    ref_s1_f0, ref_sc_f0, ref_s1_max, ref_sc_max = _run_parallel(n_ref, 0)
    s1_f0_norm, sc_f0_z2, s1_max_on, sc_max_on = _run_parallel(n_draws, 1)

    p_s1_max = _perm_pvals(ref_s1_max, s1_max_on)
    p_sc_max = _perm_pvals(ref_sc_max, sc_max_on)

    lam_s1 = float(np.median(s1_f0_norm) / LN2)
    lam_sc = float(np.median(sc_f0_z2) / CHI2_1_MED)
    lam_p_s1 = float(np.median(chi2.isf(p_s1_max, df=1)) / CHI2_1_MED)
    lam_p_sc = float(np.median(chi2.isf(p_sc_max, df=1)) / CHI2_1_MED)
    fwer_s1 = float(np.mean(p_s1_max <= 0.05))
    fwer_sc = float(np.mean(p_sc_max <= 0.05))

    passed = (
        0.95 <= lam_s1 <= 1.05
        and 0.95 <= lam_sc <= 1.05
        and 0.95 <= lam_p_s1 <= 1.05
        and 0.95 <= lam_p_sc <= 1.05
        and fwer_s1 <= 0.065
        and fwer_sc <= 0.065
    )
    return {
        "n_avail_tiles": int(n_avail),
        "n_per_arm": int(n_use),
        "n_draws": int(n_draws),
        "n_ref": int(n_ref),
        "lambda_S1_2df": round(lam_s1, 4),
        "lambda_Scross_1df": round(lam_sc, 4),
        "lambda_p_S1_maxON": round(lam_p_s1, 4),
        "lambda_p_Scross_maxON": round(lam_p_sc, 4),
        "fwer_S1_maxON": round(fwer_s1, 4),
        "fwer_Scross_maxON": round(fwer_sc, 4),
        "pass": bool(passed),
    }


def oracle_fail_checks(seqs: dict[str, str], valid_masks: dict[str, np.ndarray] | None, rng: np.random.Generator) -> dict:
    """Prove broken/unstratified statistics FAIL on this exact genome (FWER > 0.15):
    (a) Overlapping sampling (stride = 10 bp, contiguous clumps treated as independent)
    (b) Unstratified GC-shifted halves (top-GC vs bottom-GC without detrending/matching)
    """
    ov_codes = extract_tiled_windows(seqs, win_len=147, stride=10, valid_masks=valid_masks)
    if ov_codes.shape[0] > 40000:
        ov_codes = ov_codes[:40000]
    sigs = channel_signals(ov_codes)
    x_ws, t_ws = sigs["W-S"]
    z_f0 = s1_coeffs(x_ws, t_ws, np.array([F0]))[:, 0]
    c_f0 = scross_per_seq(x_ws, t_ws, np.array([F0]))[:, 0].real
    n_clumps = ov_codes.shape[0] // 20
    fail_ov_s1, fail_ov_sc = 0, 0
    n_rep = 500
    for _ in range(n_rep):
        cl = rng.choice(n_clumps, size=100, replace=False)
        ia = np.concatenate([np.arange(c * 20, c * 20 + 20) for c in cl[:50]])
        ib = np.concatenate([np.arange(c * 20, c * 20 + 20) for c in cl[50:]])
        za, zb = z_f0[ia], z_f0[ib]
        dz = za.mean() - zb.mean()
        v_z = (np.mean(np.abs(za - za.mean()) ** 2) + np.mean(np.abs(zb - zb.mean()) ** 2)) / ia.size
        if (abs(dz) ** 2) / v_z > -np.log(0.05):
            fail_ov_s1 += 1
        ca, cb = c_f0[ia], c_f0[ib]
        v_c = (ca.var(ddof=1) + cb.var(ddof=1)) / ia.size
        if ((ca.mean() - cb.mean()) ** 2) / v_c > chi2.ppf(0.95, df=1):
            fail_ov_sc += 1

    tiled = extract_tiled_windows(seqs, win_len=147, stride=200, valid_masks=valid_masks)
    gc = ((tiled == 1) | (tiled == 2)).mean(axis=1)
    q_hi = np.flatnonzero(gc >= np.quantile(gc, 0.70))
    q_lo = np.flatnonzero(gc <= np.quantile(gc, 0.30))
    xt, tt = channel_signals(tiled)["W-S"]
    c_raw = scross_per_seq(xt, tt, np.array([F0]), detrend=False)[:, 0].real
    fail_gc = 0
    n_use = min(1000, q_hi.size, q_lo.size)
    for _ in range(n_rep):
        ia = rng.choice(q_hi, size=n_use, replace=False)
        ib = rng.choice(q_lo, size=n_use, replace=False)
        ca, cb = c_raw[ia], c_raw[ib]
        v_c = (ca.var(ddof=1) + cb.var(ddof=1)) / n_use
        if ((ca.mean() - cb.mean()) ** 2) / v_c > chi2.ppf(0.95, df=1):
            fail_gc += 1

    fwer_ov_s1 = fail_ov_s1 / n_rep
    fwer_ov_sc = fail_ov_sc / n_rep
    fwer_gc = fail_gc / n_rep
    return {
        "n_reps": n_rep,
        "overlapping_naive_FWER_S1": round(fwer_ov_s1, 4),
        "overlapping_naive_FWER_Scross": round(fwer_ov_sc, 4),
        "unstratified_GC_raw_FWER_Scross": round(fwer_gc, 4),
        "pass": bool((fwer_ov_s1 > 0.15 or fwer_ov_sc > 0.15) and fwer_gc > 0.15),
    }


def main() -> None:
    rng = np.random.default_rng([2026, 12, 2, 203])
    genomes = [
        ("human_chr22_DEV", DATA_DIR / "shared" / "hg38.fa.gz", "human", {"chr22"}, [1000, 5000, 10000]),
        ("yeast_DEV", DATA_DIR / "ref" / "sacCer2_chromFa.tar.gz", "yeast", set(DEV_SETS["yeast"]), [1000, 5000, 10000]),
        ("ecoli_k12", DATA_DIR / "ref" / "ecoli_k12.fna.gz", None, None, [1000, 5000, 10000]),
        ("mfervidus", DATA_DIR / "ref" / "mfervidus.fna.gz", None, None, [1000, 5000]),
    ]
    out: dict = {"genomes": {}, "oracle_fail": {}}
    for label, path, org, keep, tiers in genomes:
        if not path.exists():
            print(f"[MISSING] {label}: {path}")
            out["genomes"][label] = {"missing": str(path)}
            continue
        print(f"Loading {label} from {path} ...", flush=True)
        seqs = load_fasta_seqs(path, organism=org, keep_chroms=keep)
        vm = {"chr22": build_chr22_valid_mask(len(seqs["chr22"]))} if label == "human_chr22_DEV" else None
        codes = extract_tiled_windows(seqs, win_len=147, stride=200, valid_masks=vm)
        print(f"  {label}: {codes.shape[0]} non-overlapping 147-bp tiles (stride=200)", flush=True)
        g_res = {}
        seen_n = set()
        for t_idx, n_target in enumerate(tiers):
            n_eff = min(n_target, codes.shape[0] // 2)
            if n_eff in seen_n:
                continue
            seen_n.add(n_eff)
            res = evaluate_null_panel(codes, n_draws=10000, n_ref=20000, n_blocks_target=n_target, seed_base=[2026, 12, 2, 203, len(out["genomes"]), t_idx])
            g_res[f"N_{n_eff}"] = res
            print(f"    N={n_eff}: {res}", flush=True)
        out["genomes"][label] = g_res
        if label == "human_chr22_DEV":
            of = oracle_fail_checks(seqs, vm, rng)
            out["oracle_fail"][label] = of
            print(f"  Oracle-fail ({label}): {of}", flush=True)

    all_g = all(
        all(t.get("pass", False) for t in g.values())
        for g in out["genomes"].values()
        if isinstance(g, dict) and "missing" not in g
    )
    all_of = all(v.get("pass", False) for v in out["oracle_fail"].values())
    out["all_passed"] = bool(all_g and all_of and len(out["oracle_fail"]) > 0)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} (all_passed={out['all_passed']})", flush=True)


if __name__ == "__main__":
    main()
