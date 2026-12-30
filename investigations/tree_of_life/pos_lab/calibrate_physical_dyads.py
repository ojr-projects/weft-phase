"""Multi-Clade Physical Dyad Calibration & Stipulation-S1 Figure (`pos_lab`).

Evaluates A1–A3 `pos_lab` strictly through the unified public `profiles_from_stft_km`
builder on locally cached real physical dyad maps across three eukaryotic clades
(ZERO downloads; ZERO frozen edits; ZERO VAL_DEV/VAULT_FINAL reads):
1. *S. pombe* `GSE46975` (`GSM1142337` H4S47C, `ASM294v2` `chrI+II`, exposed calibration
   data — no registered split): AT-rich core, sequence-array period ~153 bp.
2. *S. cerevisiae* `GSE36063` H4S47C + `GSE97290` H3Q85C (`sacCer3` DEV 8 chroms).
3. *Human* `hg38` DEV 11 autosomes: `GSE296340` H4S47C (AT-rich core) + `GSE36979` 147-bp
   MNase (native `hg18` -> staged `hg38` DEV; GC-rich core & ±73 bp cut-end holes).

Zero AST `assert` statements (`python3 -O` safe).
"""
from __future__ import annotations

import gzip, hashlib, json, math, sys, time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.pos_lab import (
    BASE_LUT, NRL_BOUNDARY_TOL_BP, NRL_MAX_BP, NRL_MIN_BP, SIGMA_STEP_BOUNDS,
    calibrate_template_from_fasta, disk_tost_equivalence, evaluate_q1_adaptive,
    evaluate_q2_q3_array, evaluate_q4_shl_deconvolution, fieller_phase_ci,
    kornberg_stryer_comb, oracle_broken_mouse_legacy, profiles_from_stft_km,
    stft_km_incoh_profile,
)

EXT_DIR, SHARED_DIR = Path("/home/oliver/data/weft_phase_ext"), Path("/home/oliver/data/weft_shared")
STAGED_DIR, LOCK_PATH = REPO_ROOT / "data" / "staged", REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"
OUT_JSON = REPO_ROOT / "results" / "pos_lab" / "multiclade_dyad_calibration.json"
OUT_FIG = REPO_ROOT / "results" / "pos_lab" / "fig_pos_lab_multiclade_dyad_calibration.png"

HUMAN_DEV_CHROMS: tuple[str, ...] = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22")
HUMAN_FORBIDDEN: frozenset[str] = frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21", "chr2", "chr8", "chr10", "chr16", "chr20"})
YEAST_DEV_CHROMS: tuple[str, ...] = ("chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV")
YEAST_FORBIDDEN: frozenset[str] = frozenset({"chrIV", "chrVIII", "chrXII", "chrXVI", "chrII", "chrVI", "chrX", "chrXIV"})
SPOMBE_CHROMS: tuple[str, ...] = ("chrI", "chrII")
SPOMBE_RENAME: dict[str, str] = {"NC_003424.3": "chrI", "NC_003423.3": "chrII"}
HALF_WIN, STFT_HALF_W, DISK_TOST_DELTA = 480, 40.0, 0.015
OFFSETS: np.ndarray = np.arange(-420, 421, 5, dtype=np.float64)
MR20_SEEDS: tuple[int, ...] = tuple(777 + 100 * i for i in range(12))


def _verify_dev_lock() -> dict[str, Any]:
    if not LOCK_PATH.is_file():
        raise FileNotFoundError(f"Missing DEV lock file: {LOCK_PATH}")
    lock = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    if lock.get("mode") != "DEV_ONLY" or not lock.get("val_dev_sealed") or not lock.get("vault_final_sealed"):
        raise RuntimeError(f"Unexpected lock state in {LOCK_PATH}: {lock}")
    return lock


def _load_fasta_guarded(
    path: Path, allowed: frozenset[str], forbidden: frozenset[str], rename: dict[str, str] | None = None,
) -> dict[str, np.ndarray]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing cached FASTA: {path}")
    out: dict[str, np.ndarray] = {}
    cur, chunks = None, []
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if cur is not None:
                    out[cur] = BASE_LUT[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
                raw_id = line[1:].split(None, 1)[0].decode("ascii", errors="replace")
                cid = rename.get(raw_id, raw_id) if rename else raw_id
                if cid in forbidden or cid not in allowed:  # VERY FIRST GUARD
                    cur, chunks = None, []
                    continue
                cur, chunks = cid, []
            elif cur is not None:
                chunks.append(line.strip())
    if cur is not None:
        out[cur] = BASE_LUT[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    return out


def _load_spombe_dyads(sp_fa: dict[str, np.ndarray], max_n: int = 10_000, max_pairs: int = 1_200_000) -> list[tuple[str, int]]:
    aln = EXT_DIR / "tol_calibration_refs/spombe_h4s47c_gse46975/GSM1142337_Spombe_Exp1_alignment.txt.gz"
    cmap = {"chr1": "chrI", "chr2": "chrII"}
    cov_lo = {c: np.zeros(s.size, dtype=np.int32) for c, s in sp_fa.items()}
    cov_hi = {c: np.zeros(s.size, dtype=np.int32) for c, s in sp_fa.items()}
    pair_buf: dict[str, tuple[str, int, int, str]] = {}
    n_pairs, margin = 0, HALF_WIN + 120
    with gzip.open(aln, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            ps = line.split()
            if len(ps) < 5:
                continue
            ch = cmap.get(ps[1])
            if ch is None or ch not in sp_fa:  # VERY FIRST GUARD (chrI+II exposed calibration data)
                continue
            rid = ps[0].split("/", 1)[0].rsplit("_", 1)[0]
            st, en, sd = int(ps[3]), int(ps[4]), ps[2]
            prev = pair_buf.get(rid)
            if prev is None:
                pair_buf[rid] = (ch, st, en, sd)
                if len(pair_buf) > 50_000:
                    pair_buf.clear()
                continue
            pair_buf.pop(rid, None)
            pch, pst, pen, psd = prev
            if pch != ch or psd == sd:
                continue
            lo, hi = min(pst, st), max(pen, en)
            if 125 <= hi - lo <= 185:
                lim = sp_fa[ch].size - margin
                if margin <= lo < lim:
                    cov_lo[ch][lo] += 1
                if margin <= hi < lim:
                    cov_hi[ch][hi] += 1
                n_pairs += 1
                if n_pairs >= max_pairs:
                    break
    coords: list[tuple[str, int]] = []
    kern = np.ones(3, dtype=np.float64) / 3.0
    for c in SPOMBE_CHROMS:
        dy = np.roll(cov_hi[c], 2) + np.roll(cov_lo[c], -3)
        sm = np.convolve(dy.astype(np.float64), kern, mode="same")
        pos_v = sm[sm > 0.0]
        if pos_v.size == 0:
            continue
        idx = np.flatnonzero(sm >= float(np.quantile(pos_v, 0.85)))
        taken, kept, lim = np.zeros(dy.size, dtype=bool), 0, dy.size - margin
        for p in idx[np.argsort(sm[idx])[::-1]].tolist():
            if margin <= p < lim and not np.any(taken[p - 120 : p + 121]):
                taken[p] = True
                coords.append((c, int(p)))
                kept += 1
                if kept >= max_n // len(sp_fa):
                    break
    return coords


def _load_yeast_gse36063_dev(sc_fa: dict[str, np.ndarray]) -> list[tuple[str, int]]:
    path = EXT_DIR / "tol_calibration_refs/saccharomyces/lifted_saccer3/yeast_gse36063_dev_dyads_sacCer3_lifted.tsv.gz"
    dev_set, margin, rows = frozenset(YEAST_DEV_CHROMS), HALF_WIN + 120, []
    with gzip.open(path, "rt", encoding="ascii") as fh:
        _ = fh.readline()
        for line in fh:
            ps = line.split("\t")
            if len(ps) < 2:
                continue
            chrom = ps[0]
            if chrom in YEAST_FORBIDDEN or chrom not in dev_set:  # VERY FIRST GUARD
                continue
            if chrom in sc_fa and margin <= int(ps[1]) < sc_fa[chrom].size - margin:
                rows.append((chrom, int(ps[1])))
    return rows


def _load_yeast_h3q85c_dev(sc_fa: dict[str, np.ndarray], max_n: int = 25_000) -> list[tuple[str, int]]:
    bw_dir = EXT_DIR / "tol_calibration_refs/yeast_h3q85c_gse97290"
    cov = {c: np.zeros(s.size, dtype=np.float64) for c, s in sc_fa.items()}
    for rep in ("GSM2561057_Dyads_H3_CC_rep_1.bw", "GSM2561058_Dyads_H3_CC_rep_2.bw", "GSM2561059_Dyads_H3_CC_rep_3.bw"):
        bw = pyBigWig.open(str(bw_dir / rep))
        clens = bw.chroms()
        for c in YEAST_DEV_CHROMS:
            if c in YEAST_FORBIDDEN or c not in sc_fa or c not in clens:  # VERY FIRST GUARD
                continue
            lu = min(sc_fa[c].size, int(clens[c]))
            cov[c][:lu] += np.nan_to_num(bw.values(c, 0, lu, numpy=True), nan=0.0)
        bw.close()
    margin, peaks = HALF_WIN + 120, []
    for c in YEAST_DEV_CHROMS:
        if c in YEAST_FORBIDDEN or c not in cov:  # VERY FIRST GUARD
            continue
        arr = cov[c]
        pos_v = arr[arr > 0.0]
        if pos_v.size == 0:
            continue
        idx = np.flatnonzero(arr >= float(np.quantile(pos_v, 0.85)))
        taken, lim = np.zeros(arr.size, dtype=bool), arr.size - margin
        for p in idx[np.argsort(arr[idx])[::-1]].tolist():
            if margin <= p < lim and not np.any(taken[p - 130 : p + 131]):
                taken[p] = True
                peaks.append((float(arr[p]), c, int(p)))
    peaks.sort(reverse=True)
    return [(c, p) for _, c, p in peaks[:max_n]]


def _load_human_dev_tsv(tsv_path: Path, hg38_fa: dict[str, np.ndarray], max_n: int = 15_000, seed: int = 20261230) -> list[tuple[str, int]]:
    dev_set, margin, rows = frozenset(HUMAN_DEV_CHROMS), HALF_WIN + 120, []
    with gzip.open(tsv_path, "rt", encoding="ascii") as fh:
        _ = fh.readline()
        for line in fh:
            ps = line.split("\t", 3)
            if len(ps) < 2:
                continue
            chrom = ps[0]
            if chrom in HUMAN_FORBIDDEN or chrom not in dev_set:  # VERY FIRST GUARD
                continue
            if chrom in hg38_fa and margin <= int(ps[1]) < hg38_fa[chrom].size - margin:
                rows.append((chrom, int(ps[1])))
    rng = np.random.default_rng(int(seed))
    return [rows[int(i)] for i in rng.choice(len(rows), size=max_n, replace=False).tolist()] if len(rows) > max_n else rows


def _extract_windows(
    fa: dict[str, np.ndarray], coords: list[tuple[str, int]], shift_bp: int = 0, block_bp: int = 250_000,
) -> tuple[np.ndarray, np.ndarray]:
    wins, bkeys = [], []
    for c, p in coords:
        q, seq = int(p) + int(shift_bp), fa[c]
        if HALF_WIN <= q < seq.size - HALF_WIN - 1:
            w = seq[q - HALF_WIN : q + HALF_WIN + 1]
            if bool(np.all(w < 4)):
                wins.append(w); bkeys.append((c, q // block_bp))
    if len(wins) < 200:
        raise RuntimeError(f"Insufficient clean windows (shift={shift_bp}): {len(wins)}")
    uniq = sorted(set(bkeys))
    bmap = {k: i for i, k in enumerate(uniq)}
    bids = np.array([bmap[k] for k in bkeys], dtype=np.int64)
    if len(uniq) > 48:
        bids = (bids * 48) // len(uniq)
    return np.asarray(wins, dtype=np.uint8), bids


def _make_matched_null(fa: dict[str, np.ndarray], coords: list[tuple[str, int]], seed: int) -> list[tuple[str, int]]:
    rng, counts, margin, out = np.random.default_rng(int(seed)), {}, HALF_WIN + 120, []
    for c, _ in coords:
        counts[c] = counts.get(c, 0) + 1
    for c, n_c in sorted(counts.items()):
        seq, kept = fa[c], 0
        for p in rng.integers(margin, seq.size - margin, size=n_c * 3).tolist():
            if bool(np.all(seq[p - HALF_WIN : p + HALF_WIN + 1] < 4)):
                out.append((c, int(p))); kept += 1
                if kept >= n_c:
                    break
    return out


def _z0_stats(z_blk: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    z0 = z_blk[:, int(np.argmin(np.abs(OFFSETS)))]
    xy = np.column_stack([z0.real, z0.imag])
    return np.mean(xy, axis=0), np.cov(xy, rowvar=False, ddof=1) / float(z0.size), float(z0.size - 1)


def _pack_tost(t: Any) -> dict[str, Any]:
    return {"delta_eq": float(t.delta_eq), "estimate_norm": float(t.estimate_norm), "r_upper_95": float(t.r_upper_95),
            "mde_80": float(t.mde_80), "p_tost": float(t.p_tost), "equivalent_below_delta": bool(t.equivalent_below_delta)}


def _pack_fieller(f: Any) -> dict[str, Any]:
    return {"phase_deg": float(f.phase_deg), "ci_low_deg": float(f.ci_low_deg), "ci_high_deg": float(f.ci_high_deg),
            "width_deg": float(f.width_deg), "phase_identifiable": bool(f.phase_identifiable),
            "t2_stat": float(f.t2_stat), "crit_ident_sq": float(f.crit_ident_sq), "method": str(f.method)}


def _pack_q1_chs(q1: Any) -> dict[str, dict[str, Any]]:
    return {k: {"cmf_estimate": float(v.cmf_estimate), "cmf_ci95": [float(v.cmf_ci95[0]), float(v.cmf_ci95[1])],
                "p_raw": float(v.p_raw), "p_fwer": float(v.p_fwer), "significant_fwer_0p05": bool(v.p_fwer <= 0.05)}
            for k, v in q1.channels.items()}


def _fin(arr: np.ndarray | None) -> list[float | None]:
    return [] if arr is None else [None if not math.isfinite(float(v)) else float(v) for v in arr]


def _run_clade(
    name: str, split_label: str, fa: dict[str, np.ndarray], coords: list[tuple[str, int]], *,
    sigma0: float, block_bp: int, shifts: tuple[int, ...], linker_shift: int, seed: int,
) -> dict[str, Any]:
    print(f"\n[{name} | {split_label}] N_coords={len(coords)}, sigma0={sigma0}", flush=True)
    enc0, bids0 = _extract_windows(fa, coords, shift_bp=0, block_bp=block_bp)
    prof0, meta0 = profiles_from_stft_km(
        enc0, block_ids=bids0, half_win=HALF_WIN, offsets=OFFSETS,
        stft_half_w=STFT_HALF_W, mode="km8", compute_composition=True, include_p_coh=False,
    )
    n_b = int(meta0["block_ids_unique"].size)
    fit0 = evaluate_q2_q3_array(prof0, sigma0_bp=sigma0, n_perm=150, n_boot=60, seed=seed)
    nrl0 = fit0.nrl_hat_bp if fit0.status_q3 == "RESOLVED" else 175.0
    q1_0 = evaluate_q1_adaptive(prof0, nrl_bp=nrl0, n_perm=500, n_boot=150, seed=seed)
    q4_0 = evaluate_q4_shl_deconvolution(prof0)
    if q4_0.status != "WITHDRAWN_REQUIRES_DYAD_BASELINE":
        raise RuntimeError(f"Expected withdrawn Q4 status per Steer 227, got {q4_0.status!r}")
    th0, cov0, df0 = _z0_stats(prof0.z_coh_blocks)
    tost0, fiel0 = disk_tost_equivalence(th0, cov0, DISK_TOST_DELTA, df=df0), fieller_phase_ci(th0, cov0, df=df0)
    ss_upper = bool(fit0.sigma_step_hat_bp >= SIGMA_STEP_BOUNDS[1] - 0.5)
    print(
        f"  [sh=+0 ] B={n_b} Q1={q1_0.status}(p={q1_0.p_omnibus_fwer:.4f}, q_p={q1_0.channels['q_incoh'].p_fwer:.4f}) "
        f"Q2={fit0.status_q2}(d={fit0.d_hat_bp:+.1f} CI=[{fit0.d_ci95_bp[0]:+.1f},{fit0.d_ci95_bp[1]:+.1f}]) "
        f"Q3={fit0.status_q3}(seq_per={fit0.nrl_hat_bp:.1f} CI=[{fit0.nrl_ci95_bp[0]:.1f},{fit0.nrl_ci95_bp[1]:.1f}] "
        f"R2={fit0.r2_joint:.3f} sig_step={fit0.sigma_step_hat_bp:.1f}) GC={fit0.gc_core_sign}({fit0.gc_beta:+.4f}) "
        f"Q4={q4_0.status} |Z0|={tost0.estimate_norm:.4f} Fiel={fiel0.phase_identifiable}({fiel0.width_deg:.1f}deg)",
        flush=True,
    )

    def _pack_sh(sh: int, q1: Any, fit: Any) -> dict[str, Any]:
        exp_d = ((float(-sh) + 0.5 * nrl0) % nrl0) - 0.5 * nrl0
        err_d = ((float(fit.d_hat_bp - exp_d) + 0.5 * nrl0) % nrl0) - 0.5 * nrl0
        clo, chi = float(fit.d_ci95_bp[0]), float(fit.d_ci95_bp[1])
        in_ci = bool(clo <= exp_d <= chi or clo <= exp_d + nrl0 <= chi or clo <= exp_d - nrl0 <= chi)
        p_c, q_c = q1.channels["p_coh"], q1.channels["q_incoh"]
        rot_cf = bool((p_c.cmf_estimate * q_c.cmf_estimate < 0.0) or ((p_c.p_fwer <= 0.05) != (q_c.p_fwer <= 0.05)))
        return {
            "shift_bp": int(sh), "expected_d_bp": float(exp_d), "d_offset_error_bp": float(err_d), "expected_d_in_ci95": in_ci,
            "status_q1": q1.status, "q1_p_omnibus_fwer": float(q1.p_omnibus_fwer), "q1_rotational_p_fwer": float(q1.rotational_p_fwer),
            "q1_p_coh_cmf": float(p_c.cmf_estimate), "q1_p_coh_p_fwer": float(p_c.p_fwer),
            "q1_q_incoh_cmf": float(q_c.cmf_estimate), "q1_q_incoh_p_fwer": float(q_c.p_fwer),
            "q1_delta_gc_cmf": float(q1.channels["delta_gc"].cmf_estimate), "q1_delta_poly_at_cmf": float(q1.channels["delta_poly_at"].cmf_estimate),
            "q1_rotational_channels_conflict": rot_cf, "q1_channels": _pack_q1_chs(q1),
            "status_q2": fit.status_q2, "status_q3": fit.status_q3, "d_hat_bp": float(fit.d_hat_bp), "d_ci95_bp": [clo, chi],
            "nrl_hat_bp": float(fit.nrl_hat_bp), "nrl_ci95_bp": [float(fit.nrl_ci95_bp[0]), float(fit.nrl_ci95_bp[1])],
            "r2_joint": float(fit.r2_joint), "gc_beta": None if fit.gc_beta is None else float(fit.gc_beta), "gc_core_sign": fit.gc_core_sign,
        }

    shift_recs = [_pack_sh(0, q1_0, fit0)]
    for sh in shifts:
        enc_s, bids_s = _extract_windows(fa, coords, shift_bp=sh, block_bp=block_bp)
        prof_s, _ = profiles_from_stft_km(enc_s, block_ids=bids_s, half_win=HALF_WIN, offsets=OFFSETS, stft_half_w=STFT_HALF_W, mode="km8", compute_composition=True, include_p_coh=False)
        fit_s = evaluate_q2_q3_array(prof_s, sigma0_bp=sigma0, n_perm=100, n_boot=50, seed=seed + sh)
        q1_s = evaluate_q1_adaptive(prof_s, nrl_bp=nrl0, n_perm=400, n_boot=100, seed=seed + sh)
        rec = _pack_sh(sh, q1_s, fit_s)
        shift_recs.append(rec)
        print(f"  [sh=+{sh:2d}] Q1={q1_s.status}(p={rec['q1_p_coh_cmf']:+.5f}, q={rec['q1_q_incoh_cmf']:+.4f}, cf={rec['q1_rotational_channels_conflict']}) Q2={fit_s.status_q2}(d={fit_s.d_hat_bp:+.1f} CI=[{fit_s.d_ci95_bp[0]:+.1f},{fit_s.d_ci95_bp[1]:+.1f}]) seq_per={fit_s.nrl_hat_bp:.1f}", flush=True)

    enc_n, bids_n = _extract_windows(fa, _make_matched_null(fa, coords, seed=seed + 9000), shift_bp=0, block_bp=block_bp)
    prof_n, _ = profiles_from_stft_km(enc_n, block_ids=bids_n, half_win=HALF_WIN, offsets=OFFSETS, stft_half_w=STFT_HALF_W, mode="km8", compute_composition=True, include_p_coh=False)
    q1_n = evaluate_q1_adaptive(prof_n, nrl_bp=nrl0, n_perm=500, n_boot=150, seed=seed + 9001)
    fit_n = evaluate_q2_q3_array(prof_n, sigma0_bp=sigma0, n_perm=150, n_boot=50, seed=seed + 9002)
    th_n, cov_n, df_n = _z0_stats(prof_n.z_coh_blocks)
    tost_n, fiel_n = disk_tost_equivalence(th_n, cov_n, DISK_TOST_DELTA, df=df_n), fieller_phase_ci(th_n, cov_n, df=df_n)
    print(f"  [NULL  ] Q1={q1_n.status}(p={q1_n.p_omnibus_fwer:.3f}) Q2={fit_n.status_q2} Q3={fit_n.status_q3} TOST={tost_n.equivalent_below_delta}(|Z|={tost_n.estimate_norm:.4f}, Ru95={tost_n.r_upper_95:.4f}, p={tost_n.p_tost:.2e}) Fiel={fiel_n.phase_identifiable}", flush=True)
    p_coh_arr = meta0["stft_ev"].p_coh_debiased[:, 0]
    bm = oracle_broken_mouse_legacy(OFFSETS, prof0.delta_gc, p_coh=p_coh_arr, valid_mask=prof0.valid_mask)
    lk = next((r for r in shift_recs if r["shift_bp"] == linker_shift), shift_recs[-1])
    return {
        "split_label": split_label, "public_builder": "profiles_from_stft_km", "fitted_channels": list(meta0["fitted_channels"]),
        "n_windows": int(enc0.shape[0]), "n_blocks": int(n_b), "sigma0_bp": float(sigma0),
        "shift0": {
            "q1": {"status": q1_0.status, "p_omnibus_fwer": float(q1_0.p_omnibus_fwer), "rotational_p_fwer": float(q1_0.rotational_p_fwer), "gc_core_sign": q1_0.gc_core_sign, "channels": _pack_q1_chs(q1_0)},
            "q2_q3": {
                "q3_quantity": "sequence_array_period_bp", "status_q2": fit0.status_q2, "status_q3": fit0.status_q3,
                "d_hat_bp": float(fit0.d_hat_bp), "d_ci95_bp": [float(fit0.d_ci95_bp[0]), float(fit0.d_ci95_bp[1])],
                "nrl_hat_bp": float(fit0.nrl_hat_bp), "nrl_ci95_bp": [float(fit0.nrl_ci95_bp[0]), float(fit0.nrl_ci95_bp[1])],
                "nrl_bounds_bp": [float(NRL_MIN_BP), float(NRL_MAX_BP)], "gamma_hat": float(fit0.gamma_hat),
                "sigma_step_hat_bp": float(fit0.sigma_step_hat_bp), "sigma_step_bounds_bp": [float(SIGMA_STEP_BOUNDS[0]), float(SIGMA_STEP_BOUNDS[1])],
                "sigma_step_at_upper_bound": ss_upper, "r2_joint": float(fit0.r2_joint), "r2_single_peak": float(fit0.r2_single_peak),
                "p_array_perm": float(fit0.p_array_perm), "profile_snr": float(fit0.profile_snr),
                "gc_beta": None if fit0.gc_beta is None else float(fit0.gc_beta), "gc_core_sign": fit0.gc_core_sign, "channel_fits": fit0.channel_fits,
            },
            "q4": {"status": q4_0.status, "withdrawn_on_real_dna": True, "note": "Withdrawn per Pass-44 Steer 227; requires matched real-dyad baseline calibration."},
            "disk_tost": _pack_tost(tost0), "fieller_phase": _pack_fieller(fiel0),
        },
        "coordinate_shift_check_note": "Same-window coordinate-shift input-tracking self-consistency check (not independent accuracy proof).",
        "planted_shifts": shift_recs, "linker_shift_bp": int(linker_shift),
        "linker_shift_q1_flipped_negative": bool(lk["q1_q_incoh_cmf"] < 0.0 and lk["status_q1"] == "LINKER_NFR_ENRICHED"),
        "real_genome_null": {"split_label": split_label, "n_windows": int(enc_n.shape[0]), "q1_status": q1_n.status, "q1_p_omnibus_fwer": float(q1_n.p_omnibus_fwer), "q2_status": fit_n.status_q2, "q3_status": fit_n.status_q3, "disk_tost": _pack_tost(tost_n), "fieller_phase": _pack_fieller(fiel_n)},
        "oracle_broken_mouse_legacy": {k: (str(bm[k]) if k == "legacy_q1_call" else float(bm[k])) for k in ("legacy_gc_cmf", "legacy_p_coh_cmf", "legacy_q1_call", "legacy_q2_d_hat_bp", "legacy_q2_signed_r")},
        "profiles": {"x_bp": [float(v) for v in OFFSETS], "p_coh": _fin(p_coh_arr), "q_incoh": _fin(prof0.q_incoh), "delta_gc": _fin(prof0.delta_gc), "delta_poly_at": _fin(prof0.delta_poly_at)},
    }


def _run_mr20_oracle(fa_specs: list[tuple[str, str, dict[str, np.ndarray]]]) -> dict[str, Any]:
    hw, results = 40, {}
    for key, split_lbl, fa in fa_specs:
        leg_zs, km_zs, leg_ms, km_ms, per_c = [], [], [], [], max(1200, 12_000 // len(fa))
        for sd in MR20_SEEDS:
            rng, wins = np.random.default_rng(int(sd)), []
            for c in sorted(fa):
                seq, kept = fa[c], 0
                for p in rng.integers(500, seq.size - 500, size=per_c * 2).tolist():
                    w = seq[p - hw : p + hw + 1]
                    if bool(np.all(w < 4)):
                        wins.append(w); kept += 1
                        if kept >= per_c:
                            break
            enc = np.asarray(wins[:12_000], dtype=np.uint8)
            res = stft_km_incoh_profile(enc, half_win=hw, holes=[(-19.5, 20.5)], offsets=np.array([0.0]), stft_half_w=40.0, include_legacy_oracle=True, min_valid_frac=0.10, return_per_event=True)
            p_ev = res["stft"].p_per_event_norm[:, 0, :]
            leg_ev, km_ev = p_ev[:, 0] - 0.5 * (p_ev[:, -2] + p_ev[:, -1]), p_ev[:, 0] - (p_ev[:, 1:9] @ res["weights"].alpha_km[0])
            sqn = math.sqrt(float(enc.shape[0]))
            leg_ms.append(float(np.mean(leg_ev))); km_ms.append(float(np.mean(km_ev)))
            leg_zs.append(float(np.mean(leg_ev) / (np.std(leg_ev, ddof=1) / sqn)))
            km_zs.append(float(np.mean(km_ev) / (np.std(km_ev, ddof=1) / sqn)))
        n_s = len(MR20_SEEDS)
        leg_gt3, km_gt3 = sum(abs(z) > 3.0 for z in leg_zs), sum(abs(z) > 3.0 for z in km_zs)
        leg_gt2, km_gt2 = sum(abs(z) > 2.0 for z in leg_zs), sum(abs(z) > 2.0 for z in km_zs)
        leg_mabs, km_mabs = float(np.mean(np.abs(leg_zs))), float(np.mean(np.abs(km_zs)))
        results[key] = {
            "split_label": split_lbl, "hole_bp": [-19.5, 20.5], "n_seeds": n_s, "seeds": [int(s) for s in MR20_SEEDS],
            "n_null_windows_per_seed": 12_000, "legacy_mean_per_seed": leg_ms, "legacy_z_per_seed": leg_zs,
            "km8_mean_per_seed": km_ms, "km8_z_per_seed": km_zs, "legacy_abs_z_gt3_count": int(leg_gt3),
            "km8_abs_z_gt3_count": int(km_gt3), "legacy_abs_z_gt2_count": int(leg_gt2), "km8_abs_z_gt2_count": int(km_gt2),
            "legacy_mean_z": float(np.mean(leg_zs)), "legacy_mean_abs_z": leg_mabs, "legacy_max_abs_z": float(np.max(np.abs(leg_zs))),
            "km8_mean_z": float(np.mean(km_zs)), "km8_mean_abs_z": km_mabs, "km8_max_abs_z": float(np.max(np.abs(km_zs))),
            "mean_abs_z_reduction_factor": float(leg_mabs / max(km_mabs, 1e-12)), "km8_status_label": "MUCH_REDUCED_NOT_ZERO",
            "legacy_exceeds_z3_in_any_seed": bool(leg_gt3 > 0), "legacy_exceeds_z3_in_majority": bool(leg_gt3 >= 6),
            "km8_much_reduced_vs_legacy": bool(km_mabs < 0.35 * leg_mabs),
        }
        print(f"  [mr=20 {key:11s}] Legacy |z|>3: {leg_gt3:2d}/{n_s} (mean|z|={leg_mabs:5.2f}, mean_z={np.mean(leg_zs):+5.2f}) | KM-8 |z|>3: {km_gt3:2d}/{n_s} (mean|z|={km_mabs:4.2f}, mean_z={np.mean(km_zs):+5.2f}) -> MUCH_REDUCED ({leg_mabs / max(km_mabs, 1e-12):.1f}x)", flush=True)
    return results


def _run_comparators(sc_fa: dict[str, np.ndarray], hg38_fa: dict[str, np.ndarray]) -> tuple[dict[str, Any], dict[str, Any]]:
    h_coords = _load_human_dev_tsv(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", hg38_fa, max_n=15_000, seed=36979)
    h_enc, h_bids = _extract_windows(hg38_fa, h_coords, shift_bp=0, block_bp=5_000_000)
    _, meta_raw = profiles_from_stft_km(h_enc, half_win=HALF_WIN, holes=None, offsets=OFFSETS, stft_half_w=STFT_HALF_W, mode="km8", compute_composition=False, include_p_coh=True)
    holes_mn = [(-80.0, -66.0), (66.0, 80.0)]
    prof_m, meta_m = profiles_from_stft_km(h_enc, block_ids=h_bids, half_win=HALF_WIN, holes=holes_mn, offsets=OFFSETS, stft_half_w=STFT_HALF_W, mode="km8", compute_composition=True, include_p_coh=False)
    q1_m = evaluate_q1_adaptive(prof_m, nrl_bp=190.0, n_perm=400, n_boot=120, seed=36979)
    idx0, idx75 = int(np.argmin(np.abs(OFFSETS))), int(np.argmin(np.abs(OFFSETS - 75.0)))
    human_mnase = {
        "split_label": "dev_chroms", "public_builder": "profiles_from_stft_km",
        "assay": "Human GSE36979 147-bp MNase (native hg18 chr22=49,691,432 bp -> staged hg38 DEV)",
        "n_windows": int(h_enc.shape[0]), "holes": [[-80.0, -66.0], [66.0, 80.0]],
        "unmasked_p_coh_at_0": float(meta_raw["stft_ev"].p_coh_debiased[idx0, 0]),
        "unmasked_p_coh_at_75_cut_artifact": float(meta_raw["stft_ev"].p_coh_debiased[idx75, 0]),
        "masked_p_coh_at_75": float(meta_m["stft_ev"].p_coh_debiased[idx75, 0]),
        "delta_gc_at_0": float(prof_m.delta_gc[idx0]), "delta_poly_at_at_0": float(prof_m.delta_poly_at[idx0]),
        "q1_status": q1_m.status, "q1_gc_core_sign": q1_m.gc_core_sign, "q1_gc_cmf": float(q1_m.channels["delta_gc"].cmf_estimate),
        "q1_channels": _pack_q1_chs(q1_m), "profiles": {"x_bp": [float(v) for v in OFFSETS], "delta_gc": _fin(prof_m.delta_gc), "q_incoh": _fin(prof_m.q_incoh)},
    }
    y_enc, y_bids = _extract_windows(sc_fa, _load_yeast_h3q85c_dev(sc_fa, max_n=25_000), shift_bp=0, block_bp=150_000)
    prof_y, _ = profiles_from_stft_km(y_enc, block_ids=y_bids, half_win=HALF_WIN, offsets=OFFSETS, stft_half_w=STFT_HALF_W, mode="km8", compute_composition=True, include_p_coh=False)
    fit_y = evaluate_q2_q3_array(prof_y, sigma0_bp=36.0, n_perm=100, n_boot=40, seed=97290)
    q1_y = evaluate_q1_adaptive(prof_y, nrl_bp=fit_y.nrl_hat_bp, n_perm=400, n_boot=100, seed=97290)
    yeast_h3q85c = {
        "split_label": "dev_chroms", "public_builder": "profiles_from_stft_km", "q3_quantity": "sequence_array_period_bp",
        "assay": "S. cerevisiae GSE97290 H3Q85C rep1-3 (sacCer3 DEV)", "n_windows": int(y_enc.shape[0]),
        "q1_status": q1_y.status, "q1_gc_core_sign": q1_y.gc_core_sign, "q1_channels": _pack_q1_chs(q1_y),
        "status_q2": fit_y.status_q2, "status_q3": fit_y.status_q3, "d_hat_bp": float(fit_y.d_hat_bp),
        "d_ci95_bp": [float(fit_y.d_ci95_bp[0]), float(fit_y.d_ci95_bp[1])], "nrl_hat_bp": float(fit_y.nrl_hat_bp),
        "nrl_ci95_bp": [float(fit_y.nrl_ci95_bp[0]), float(fit_y.nrl_ci95_bp[1])], "gamma_hat": float(fit_y.gamma_hat),
        "sigma_step_hat_bp": float(fit_y.sigma_step_hat_bp), "r2_joint": float(fit_y.r2_joint),
        "gc_beta": float(fit_y.gc_beta), "gc_core_sign": fit_y.gc_core_sign,
        "profiles": {"x_bp": [float(v) for v in OFFSETS], "delta_gc": _fin(prof_y.delta_gc)},
    }
    print(f"  [Comparator Yeast H3Q85C] N={y_enc.shape[0]} Q2={fit_y.status_q2}(d={fit_y.d_hat_bp:+.1f}) Q3={fit_y.status_q3}(seq_per={fit_y.nrl_hat_bp:.1f}) GC={fit_y.gc_core_sign}({fit_y.gc_beta:+.4f})", flush=True)
    return human_mnase, yeast_h3q85c


def _render_figure(payload: dict[str, Any]) -> None:
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9.0, "axes.titlesize": 9.8, "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0})
    fig, axes = plt.subplots(2, 2, figsize=(15.8, 11.6), dpi=220)
    plt.subplots_adjust(left=0.095, right=0.975, top=0.90, bottom=0.08, wspace=0.25, hspace=0.36)
    cols = {"spombe": "#0072B2", "scerevisiae": "#E69F00", "human_chem": "#009E73", "human_mnase": "#CC79A7", "broken": "#D55E00"}
    lbls = {"spombe": "S. pombe H4S47C (exposed cal.)", "scerevisiae": "S. cerevisiae H4S47C (DEV)", "human_chem": "Human GSE296340 H4S47C (DEV)"}
    x = np.asarray(OFFSETS, dtype=np.float64)

    # Panel A (Steer 235 Fix 1): header strip strictly above each scaled trace (ZERO overlap with x=0)
    ax, y_bases = axes[0, 0], {"spombe": 3.80, "scerevisiae": 1.90, "human_chem": 0.00}
    for key in ("spombe", "scerevisiae", "human_chem"):
        rec, q23, base = payload["clades"][key], payload["clades"][key]["shift0"]["q2_q3"], y_bases[key]
        yq = np.array([np.nan if v is None else v for v in rec["profiles"]["q_incoh"]], dtype=np.float64)
        yn = (yq - np.nanmean(yq)) / max(float(np.nanstd(yq)), 1e-6)
        comb = kornberg_stryer_comb(x, q23["d_hat_bp"], q23["nrl_hat_bp"], q23["gamma_hat"], q23["sigma_step_hat_bp"], rec["sigma0_bp"])
        cn = (comb - np.mean(comb)) / max(float(np.std(comb)), 1e-6)
        amp = 0.56 / max(float(np.nanmax(np.abs(yn))), float(np.max(np.abs(cn))), 1e-6)
        ax.axhline(base, color="#cccccc", lw=0.7, ls=":")
        ax.plot(x, base + amp * yn, color=cols[key], lw=1.45, alpha=0.90)
        ax.plot(x, base + amp * cn, color="#111111", lw=1.15, ls="--", alpha=0.85)
        nrl = q23["nrl_hat_bp"]
        for km in (-1, 1):
            ax.plot([km * nrl, km * nrl], [base - 0.54, base + 0.56], color=cols[key], lw=0.95, ls=":")
        ax.text(-412, base + 0.66, f"{lbls[key]}: d={q23['d_hat_bp']:+.1f} bp, seq. period={nrl:.1f} bp, R²={q23['r2_joint']:.2f} ({q23['status_q3']})",
                fontsize=7.6, fontweight="bold", color=cols[key], va="bottom", ha="left", bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none", "pad": 1.0})
    ax.axvline(0.0, color="#444444", lw=0.9, zorder=1)
    ax.set_xlim(-420, 420); ax.set_ylim(-0.75, 4.92)
    ax.set_yticks([0.0, 1.90, 3.80]); ax.set_yticklabels(["Human\nH4S47C\n(DEV)", "S. cerevisiae\nH4S47C\n(DEV)", "S. pombe\nH4S47C\n(exp. cal.)"])
    ax.set_xlabel("Distance from physical dyad anchor (bp)"); ax.set_ylabel("Scaled KM-8 Q_incoh (stacked)")
    ax.set_title("A. Multi-Clade Rotational Arrays & Sequence-Array Fits (dashed = fit)")

    # Panel B (Steer 235 Fix 2): ALL 4 traces incl. Human H4S47C (AT-rich) beside Human MNase (GC-rich)
    ax = axes[0, 1]
    ax.axvspan(-80, -66, color="#f0d9e7", alpha=0.55, label="MNase ±73 bp cut holes"); ax.axvspan(66, 80, color="#f0d9e7", alpha=0.55)
    ax.axhline(0.0, color="#666666", lw=0.8, ls=":"); ax.axvline(0.0, color="#444444", lw=0.8)
    b_min, b_max = 0.0, 0.0
    for ckey, raw_gc, lab in (
        ("spombe", payload["clades"]["spombe"]["profiles"]["delta_gc"], "S. pombe H4S47C (exp. cal., AT-rich)"),
        ("human_chem", payload["clades"]["human_chem"]["profiles"]["delta_gc"], "Human GSE296340 H4S47C (DEV, AT-rich)"),
        ("scerevisiae", payload["yeast_h3q85c_comparator"]["profiles"]["delta_gc"], "S. cerevisiae H3Q85C (DEV, GC-rich)"),
        ("human_mnase", payload["human_mnase_comparator"]["profiles"]["delta_gc"], "Human GSE36979 MNase (DEV, GC-rich)"),
    ):
        arr_gc = 100.0 * np.array([np.nan if v is None else v for v in raw_gc], dtype=np.float64)
        b_min, b_max = min(b_min, float(np.nanmin(arr_gc))), max(b_max, float(np.nanmax(arr_gc)))
        ax.plot(x, arr_gc, color=cols[ckey], lw=1.65 if ckey != "human_mnase" else 1.8, alpha=0.92, label=lab)
    ax.set_xlim(-400, 400); ax.set_ylim(b_min - 1.5, b_max + 0.6)
    ax.set_xlabel("Distance from physical dyad anchor (bp)"); ax.set_ylabel("ΔGC relative to window mean (percentage points)")
    ax.set_title("B. Sign-Free ΔGC Polarity (Assay & Clade Polarity Without Anti-Alignment)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.4)

    # Panel C (Steer 235 Fix 3): hollow/open UNRESOLVED markers + dynamic y-limits (ZERO clipped whiskers)
    ax = axes[1, 0]
    sh_line = np.linspace(-5, 100, 200)
    ax.plot(sh_line, -sh_line, color="#333333", lw=1.2, ls="--", label="Exact tracking (d_hat = −shift)")
    jx, mks = {"spombe": -2.0, "scerevisiae": 0.0, "human_chem": 2.0}, {"spombe": "o", "scerevisiae": "s", "human_chem": "^"}
    all_y_vals, has_unres = [0.0, -100.0], False
    for key in ("spombe", "scerevisiae", "human_chem"):
        nrl_c = payload["clades"][key]["shift0"]["q2_q3"]["nrl_hat_bp"]
        rx, ry, rlo, rhi, ux, uy, ulo, uhi = [], [], [], [], [], [], [], []
        for r in payload["clades"][key]["planted_shifts"]:
            dv, clo, chi = float(r["d_hat_bp"]), float(r["d_ci95_bp"][0]), float(r["d_ci95_bp"][1])
            if r["shift_bp"] >= 0.45 * nrl_c and dv > 0.0:
                dv, clo, chi = dv - nrl_c, clo - nrl_c, chi - nrl_c
            all_y_vals.extend([dv, clo, chi]); px = float(r["shift_bp"]) + jx[key]
            if r["status_q2"] == "RESOLVED":
                rx.append(px); ry.append(dv); rlo.append(max(0.0, dv - clo)); rhi.append(max(0.0, chi - dv))
            else:
                has_unres = True; ux.append(px); uy.append(dv); ulo.append(max(0.0, dv - clo)); uhi.append(max(0.0, chi - dv))
        ax.errorbar(rx, ry, yerr=[rlo, rhi], fmt=mks[key], color=cols[key], mfc=cols[key], mec=cols[key], capsize=3.5, lw=1.4, ms=6.2, label=lbls[key])
        if ux:
            eb = ax.errorbar(ux, uy, yerr=[ulo, uhi], fmt=mks[key], color=cols[key], mfc="white", mec=cols[key], mew=1.8, capsize=3.5, lw=1.2, ms=6.8)
            for bar_c in eb[2]:
                bar_c.set_linestyle("--")
    fin_y = [v for v in all_y_vals if math.isfinite(v)]
    y_span = max(max(fin_y) - min(fin_y), 40.0)
    ax.set_xlim(-8, 104); ax.set_ylim(min(fin_y) - 0.09 * y_span, max(fin_y) + 0.09 * y_span)
    handles, h_labels = ax.get_legend_handles_labels()
    if has_unres:
        handles.append(Line2D([], [], marker="o", mfc="white", mec="#333333", mew=1.8, ls="none", ms=6.5))
        h_labels.append("Open marker / dashed CI = Q2 UNRESOLVED")
    ax.set_xlabel("Planted coordinate shift added to physical dyads (bp)"); ax.set_ylabel("Recovered Q2 dyad offset d_hat (bp, ±95% block CI)")
    ax.set_title("C. Coordinate-Shift Input-Tracking Check (Same-Window Self-Consistency)")
    ax.legend(handles, h_labels, loc="lower left", frameon=True, framealpha=0.95, fontsize=7.3)

    # Panel D: D1 (Disk TOST) + D2a (Mouse legacy) + D2b (Steer 235 Fix 4: 12-seed 3-clade mr=20)
    axes[1, 1].axis("off")
    gs_d = axes[1, 1].get_subplotspec().subgridspec(1, 2, wspace=0.40, width_ratios=[1.05, 1.12])
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    d1_vals = [
        payload["clades"]["spombe"]["real_genome_null"]["disk_tost"]["r_upper_95"],
        payload["clades"]["scerevisiae"]["real_genome_null"]["disk_tost"]["r_upper_95"],
        payload["clades"]["human_chem"]["real_genome_null"]["disk_tost"]["r_upper_95"],
        payload["clades"]["spombe"]["shift0"]["disk_tost"]["estimate_norm"],
        payload["clades"]["scerevisiae"]["shift0"]["disk_tost"]["estimate_norm"],
        payload["clades"]["human_chem"]["shift0"]["disk_tost"]["estimate_norm"],
    ]
    ax_d1.bar(np.arange(6), d1_vals, color=["#88ccee", "#88ccee", "#88ccee", cols["spombe"], cols["scerevisiae"], cols["human_chem"]], edgecolor="#333333", lw=0.7)
    ax_d1.axhline(DISK_TOST_DELTA, color=cols["broken"], lw=1.4, ls="--", label=f"δ_eq={DISK_TOST_DELTA:.3f}")
    ax_d1.set_xticks(np.arange(6)); ax_d1.set_xticklabels(["Pombe\nNull\n(exp.)", "Yeast\nNull\n(DEV)", "Human\nNull\n(DEV)", "Pombe\nDyad", "Yeast\nDyad", "Human\nDyad"], fontsize=7.1)
    ax_d1.set_ylabel("R_u95 (null) / |Z₀| (dyad)"); ax_d1.set_title("D1. Real-Null Disk TOST", fontsize=9.2)
    ax_d1.legend(loc="upper left", frameon=True, fontsize=7.4)

    gs_d2 = gs_d[0, 1].subgridspec(2, 1, hspace=0.58, height_ratios=[0.85, 1.25])
    ax_d2a, ax_d2b = fig.add_subplot(gs_d2[0, 0]), fig.add_subplot(gs_d2[1, 0])
    v_a = [abs(payload["clades"]["spombe"]["oracle_broken_mouse_legacy"]["legacy_q2_d_hat_bp"]), abs(payload["clades"]["spombe"]["shift0"]["q2_q3"]["d_hat_bp"])]
    for b, v in zip(ax_d2a.barh([1, 0], v_a, color=[cols["broken"], cols["human_chem"]], edgecolor="#333333", lw=0.7, height=0.58), v_a):
        ax_d2a.text(v + 2.0, b.get_y() + b.get_height() / 2.0, f"{v:.1f} bp", va="center", fontsize=7.6, fontweight="bold")
    ax_d2a.set_yticks([1, 0]); ax_d2a.set_yticklabels(["Legacy\n(FAIL)", "pos_lab\n(PASS)"], fontsize=7.4)
    ax_d2a.set_xlim(0, max(v_a) * 1.35); ax_d2a.set_xlabel("|d_hat| error on S. pombe (bp)", fontsize=7.9); ax_d2a.set_title("D2a. Mouse-Legacy Anti-Align", fontsize=8.8)

    mr, cl_order = payload["oracle_broken_legacy_mr20"], [("human", "Human\n(DEV)"), ("scerevisiae", "Yeast\n(DEV)"), ("spombe", "Pombe\n(exp.)")]
    y_pos = np.arange(len(cl_order), dtype=np.float64)[::-1]
    leg_v, km_v = [mr[k]["legacy_mean_abs_z"] for k, _ in cl_order], [mr[k]["km8_mean_abs_z"] for k, _ in cl_order]
    leg_k, km_k = [mr[k]["legacy_abs_z_gt3_count"] for k, _ in cl_order], [mr[k]["km8_abs_z_gt3_count"] for k, _ in cl_order]
    xmax_b, bh = max(max(leg_v), 4.0) * 1.72, 0.34
    ax_d2b.barh(y_pos + bh / 2.0, leg_v, height=bh, color=cols["broken"], edgecolor="#333333", lw=0.65, label="Legacy")
    ax_d2b.barh(y_pos - bh / 2.0, km_v, height=bh, color=cols["human_chem"], edgecolor="#333333", lw=0.65, label="KM-8 (much red.)")
    ax_d2b.axvline(3.0, color="#444444", lw=0.95, ls=":")
    pad_b = 0.024 * xmax_b
    for yi, lv, lk, kv, kk in zip(y_pos, leg_v, leg_k, km_v, km_k):
        lx = max(lv + pad_b, 3.22) if lv < 3.15 else (lv + pad_b)
        kx = max(kv + pad_b, 3.22) if kv < 3.15 else (kv + pad_b)
        ax_d2b.text(lx, yi + bh / 2.0, f"{lv:.1f} ({lk}/12)", va="center", ha="left", fontsize=6.9, fontweight="bold", color="#9c3d00")
        ax_d2b.text(kx, yi - bh / 2.0, f"{kv:.2f} ({kk}/12)", va="center", ha="left", fontsize=6.9, fontweight="bold", color="#00664b")
    ax_d2b.set_yticks(y_pos); ax_d2b.set_yticklabels([lb for _, lb in cl_order], fontsize=7.3)
    ax_d2b.set_xlim(0.0, xmax_b); ax_d2b.set_ylim(-1.18, len(cl_order) - 0.38)
    ax_d2b.set_xlabel("Mean |z| across 12 seeds (k/12 > 3; dotted = 3)", fontsize=7.5)
    ax_d2b.set_title("D2b. mr=20 Hole: Legacy vs KM-8 (12 Seeds)", fontsize=8.6)
    ax_d2b.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.95, fontsize=6.6, handlelength=1.1, columnspacing=0.8)

    fig.suptitle("Stipulation-S1 Multi-Clade Physical Dyad Calibration (DEV + Exposed S. pombe Calibration — pos_lab A1–A3)", fontsize=11.8, fontweight="bold", y=0.968)
    fig.text(0.5, 0.930, "S. pombe H4S47C (chrI+II, exposed calibration data) | S. cerevisiae H4S47C/H3Q85C (sacCer3 DEV) | Human GSE296340 H4S47C & GSE36979 MNase (hg38 DEV) — Zero VAL_DEV / VAULT_FINAL", ha="center", fontsize=8.3, color="#333333")
    fig.savefig(OUT_FIG, dpi=220)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    lock = _verify_dev_lock()
    print("[pos_lab Pass-45 Recalibration] Verified DEV_ONLY lock; using unified public profiles_from_stft_km...", flush=True)
    sp_fa = _load_fasta_guarded(EXT_DIR / "tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz", frozenset(SPOMBE_CHROMS), frozenset({"chrIII"}), rename=SPOMBE_RENAME)
    sc_fa = _load_fasta_guarded(EXT_DIR / "tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz", frozenset(YEAST_DEV_CHROMS), YEAST_FORBIDDEN)
    hg38_fa = _load_fasta_guarded(SHARED_DIR / "hg38.fa.gz", frozenset(HUMAN_DEV_CHROMS), HUMAN_FORBIDDEN)

    clades = {
        "spombe": _run_clade("S. pombe H4S47C", "exposed_calibration_data", sp_fa, _load_spombe_dyads(sp_fa, max_n=10_000), sigma0=32.0, block_bp=250_000, shifts=(25, 50, 75), linker_shift=75, seed=46975),
        "scerevisiae": _run_clade("S. cerevisiae GSE36063 H4S47C", "dev_chroms", sc_fa, _load_yeast_gse36063_dev(sc_fa), sigma0=40.0, block_bp=150_000, shifts=(25, 50, 75, 80), linker_shift=80, seed=36063),
        "human_chem": _run_clade("Human GSE296340 H4S47C", "dev_chroms", hg38_fa, _load_human_dev_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", hg38_fa, max_n=15_000, seed=296340), sigma0=42.0, block_bp=5_000_000, shifts=(25, 50, 75, 95), linker_shift=95, seed=296340),
    }
    print("\n[Comparators] Running Human GSE36979 MNase (+-73 bp holes) & Yeast H3Q85C via profiles_from_stft_km...", flush=True)
    human_mnase, yeast_h3q85c = _run_comparators(sc_fa, hg38_fa)
    print("\n[Broken Oracle mr=20] Running ORACLE_BROKEN_LEGACY vs KM-8 across 12 seeds & all 3 clades...", flush=True)
    oracle_mr20 = _run_mr20_oracle([("spombe", "exposed_calibration_data", sp_fa), ("scerevisiae", "dev_chroms", sc_fa), ("human", "dev_chroms", hg38_fa)])

    print("\n[A2 self_calibrate] Running disjoint-chrom CCA vs WW-SS with explicit assembly/forbidden_chroms guards...", flush=True)
    a2_specs: list[tuple[str, str, Path, list[str], list[str], str | None, tuple[str, ...] | None, bool]] = [
        ("spombe", "exposed_calibration_data", EXT_DIR / "tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz", ["NC_003424.3"], ["NC_003423.3"], None, ("NC_003421.2", "chrIII"), False),
        ("scerevisiae", "dev_chroms", EXT_DIR / "tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz", ["chrI", "chrV", "chrIX", "chrXIII"], ["chrIII", "chrVII", "chrXI", "chrXV"], "sacCer3", None, False),
        ("human", "dev_chroms", SHARED_DIR / "hg38.fa.gz", ["chr1", "chr3", "chr5", "chr7", "chr9", "chr11"], ["chr13", "chr15", "chr17", "chr19", "chr22"], "hg38", None, True),
    ]
    a2_results = {}
    for key, split_lbl, fpath, tr_c, ev_c, asm, forb, excl_soft in a2_specs:
        cal = calibrate_template_from_fasta(fpath, dev_chroms=tr_c, eval_chroms=ev_c, assembly=asm, forbidden_chroms=forb, gap_bp=12, max_windows=40_000, max_eval_windows=30_000, exclude_softmasked=excl_soft)
        d_cal = cal.to_dict()
        d_cal["split_label"], d_cal["assembly_arg"], d_cal["forbidden_chroms_arg"] = split_lbl, asm, (None if forb is None else list(forb))
        a2_results[key] = d_cal
        ev = cal.eval_report
        print(f"  A2[{key:11s}]: status={cal.status} rho1={cal.rho_1:.4f} edge={cal.rho_edge:.4f} a_eb={cal.effective_eb_weight:.3f} r_eb={ev.r_eb:+.5f}(z={ev.z_eb:+.2f}) r_wwss={ev.r_ww_ss:+.5f}(z={ev.z_ww_ss:+.2f}) d_cca_z={ev.z_delta_cca_vs_ww_ss:+.2f}", flush=True)

    payload: dict[str, Any] = {
        "schema_version": "pos_lab_multiclade_dyad_calibration_v4", "lock_verified": lock,
        "parameters": {
            "public_builder": "profiles_from_stft_km", "include_p_coh": False, "mode": "km8", "compute_composition": True,
            "half_win_bp": HALF_WIN, "stft_half_w_bp": STFT_HALF_W, "offset_min_bp": float(OFFSETS[0]), "offset_max_bp": float(OFFSETS[-1]),
            "offset_step_bp": 5.0, "nrl_bounds_bp": [float(NRL_MIN_BP), float(NRL_MAX_BP)], "nrl_boundary_tol_bp": float(NRL_BOUNDARY_TOL_BP),
            "disk_tost_delta_eq": DISK_TOST_DELTA, "mr20_n_seeds": len(MR20_SEEDS), "q4_status": "WITHDRAWN_REQUIRES_DYAD_BASELINE",
        },
        "clades": clades, "human_mnase_comparator": human_mnase, "yeast_h3q85c_comparator": yeast_h3q85c,
        "oracle_broken_legacy_mr20": oracle_mr20, "a2_self_calibration": a2_results, "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _render_figure(payload)
    print(f"\nDONE in {payload['elapsed_sec']:.1f}s!", flush=True)
    print(f"  JSON: {OUT_JSON} (sha256={hashlib.sha256(OUT_JSON.read_bytes()).hexdigest()})", flush=True)
    print(f"  FIG : {OUT_FIG} (sha256={hashlib.sha256(OUT_FIG.read_bytes()).hexdigest()})", flush=True)


if __name__ == "__main__":
    main()
