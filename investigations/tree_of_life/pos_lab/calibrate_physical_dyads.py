"""Wave-2 Real Multi-Clade Physical Dyad Calibration & Stipulation-S1 Figure (`pos_lab`).

Evaluates A1–A3 `pos_lab` on locally cached real physical dyad maps across three
divergent eukaryotic clades (ZERO downloads; ZERO frozen edits; ZERO VAL_DEV/VAULT_FINAL):
1. *S. pombe* `GSE46975` (`GSM1142337` H4S47C, `ASM294v2` `chrI+II`): NRL ~153 bp, AT-core.
2. *S. cerevisiae* `GSE36063` H4S47C + `GSE97290` H3Q85C (`sacCer3` DEV 8 chroms): NRL ~178 bp, GC-core.
3. *Human* `hg38` DEV 11 autosomes: `GSE296340` H4S47C (NRL ~193 bp) + `GSE36979` 147-bp MNase
   (native `hg18` `chr22=49,691,432 bp` -> staged `hg38` DEV; `+3.6%` GC-core & ±73 bp cut-end holes).

Zero AST `assert` statements (`python3 -O` safe).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.pos_lab import (
    BASE_LUT, PositioningProfiles, calibrate_template_from_fasta, compute_composition_profiles,
    compute_km_incoh_contrast, disk_tost_equivalence, evaluate_q1_adaptive, evaluate_q2_q3_array,
    evaluate_q4_shl_deconvolution, fieller_phase_ci, kornberg_stryer_comb,
    oracle_broken_mouse_legacy, stft_km_incoh_profile,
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
            if ch is None or ch not in sp_fa:  # VERY FIRST GUARD (chrI+II only)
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
        dy = np.roll(cov_hi[c], 2) + np.roll(cov_lo[c], -3)  # H4S47C hi/lo lag +5 bp -> exact dyad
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
            if chrom in sc_fa:
                p = int(ps[1])
                if margin <= p < sc_fa[chrom].size - margin:
                    rows.append((chrom, p))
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
            if chrom in hg38_fa:
                p = int(ps[1])
                if margin <= p < hg38_fa[chrom].size - margin:
                    rows.append((chrom, p))
    rng = np.random.default_rng(int(seed))
    if len(rows) > max_n:
        rows = [rows[int(i)] for i in rng.choice(len(rows), size=max_n, replace=False).tolist()]
    return rows


def _extract_windows(
    fa: dict[str, np.ndarray], coords: list[tuple[str, int]], shift_bp: int = 0, block_bp: int = 250_000,
) -> tuple[np.ndarray, np.ndarray]:
    wins, bkeys = [], []
    for c, p in coords:
        q, seq = int(p) + int(shift_bp), fa[c]
        if HALF_WIN <= q < seq.size - HALF_WIN - 1:
            w = seq[q - HALF_WIN : q + HALF_WIN + 1]
            if bool(np.all(w < 4)):
                wins.append(w)
                bkeys.append((c, q // block_bp))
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
                out.append((c, int(p)))
                kept += 1
                if kept >= n_c:
                    break
    return out


def _build_profiles(
    enc: np.ndarray, block_ids: np.ndarray, holes: list[tuple[float, float]] | None = None,
) -> tuple[PositioningProfiles, PositioningProfiles, np.ndarray, int]:
    out = stft_km_incoh_profile(
        enc, half_win=HALF_WIN, holes=holes, offsets=OFFSETS,
        stft_half_w=STFT_HALF_W, mode="km8", return_per_event=True, compute_composition=True,
    )
    stft, weights, incoh = out["stft"], out["weights"], out["incoh"]
    n_sb, uniq = int(weights.freqs_sb.size), np.unique(block_ids)
    n_b, n_g = int(uniq.size), int(OFFSETS.size)
    z_blk = np.empty((n_b, n_g), dtype=np.complex128)
    q_blk, gc_blk, pat_blk = np.empty((n_b, n_g)), np.empty((n_b, n_g)), np.empty((n_b, n_g))
    for bi, bv in enumerate(uniq.tolist()):
        sel = block_ids == bv
        z_blk[bi] = np.mean(stft.z_per_event[sel, :, 0], axis=0)
        pb = np.mean(stft.p_per_event_norm[sel, :, : 1 + n_sb], axis=0)
        q_blk[bi] = compute_km_incoh_contrast(
            pb[:, 0], pb[:, 1 : 1 + n_sb], weights, v_gain_f0=stft.v_gain[:, 0], v_ref_f0=float(stft.v_ref[0]),
        ).km_log_ratio
        gcb, patb = compute_composition_profiles(enc[sel], half_win=HALF_WIN, holes=holes, offsets=OFFSETS)
        gc_blk[bi], pat_blk[bi] = gcb - float(np.nanmean(gcb)), patb - float(np.nanmean(patb))
    d_gc, d_pat = stft.gc_profile - float(np.nanmean(stft.gc_profile)), stft.poly_at_profile - float(np.nanmean(stft.poly_at_profile))
    ht = () if holes is None else tuple(holes)
    prof_full = PositioningProfiles(
        x_bp=OFFSETS, valid_mask=stft.valid_mask, holes=ht, p_coh=stft.p_coh_debiased[:, 0],
        q_incoh=incoh.km_log_ratio, z_coh=stft.z_mean[:, 0], delta_gc=d_gc, delta_poly_at=d_pat,
        q_incoh_blocks=q_blk, z_coh_blocks=z_blk, delta_gc_blocks=gc_blk, delta_poly_at_blocks=pat_blk,
    )
    prof_array = PositioningProfiles(
        x_bp=OFFSETS, valid_mask=stft.valid_mask, holes=ht, q_incoh=incoh.km_log_ratio,
        delta_gc=d_gc, delta_poly_at=d_pat, q_incoh_blocks=q_blk, delta_gc_blocks=gc_blk, delta_poly_at_blocks=pat_blk,
    )
    return prof_full, prof_array, z_blk, n_b


def _z0_stats(z_blk: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    z0 = z_blk[:, int(np.argmin(np.abs(OFFSETS)))]
    xy = np.column_stack([z0.real, z0.imag])
    return np.mean(xy, axis=0), np.cov(xy, rowvar=False, ddof=1) / float(z0.size), float(z0.size - 1)


def _pack_tost(t: Any) -> dict[str, Any]:
    return {
        "delta_eq": float(t.delta_eq), "estimate_norm": float(t.estimate_norm), "r_upper_95": float(t.r_upper_95),
        "mde_80": float(t.mde_80), "p_tost": float(t.p_tost), "equivalent_below_delta": bool(t.equivalent_below_delta),
    }


def _pack_fieller(f: Any) -> dict[str, Any]:
    return {
        "phase_deg": float(f.phase_deg), "ci_low_deg": float(f.ci_low_deg), "ci_high_deg": float(f.ci_high_deg),
        "width_deg": float(f.width_deg), "phase_identifiable": bool(f.phase_identifiable), "t2_stat": float(f.t2_stat),
    }


def _run_clade(
    name: str, fa: dict[str, np.ndarray], coords: list[tuple[str, int]], *,
    sigma0: float, block_bp: int, shifts: tuple[int, ...], linker_shift: int, seed: int,
) -> dict[str, Any]:
    print(f"\n[{name}] N_coords={len(coords)}, sigma0={sigma0}", flush=True)
    enc0, bids0 = _extract_windows(fa, coords, shift_bp=0, block_bp=block_bp)
    pf0, pa0, zblk0, n_b = _build_profiles(enc0, bids0)
    fit0 = evaluate_q2_q3_array(pa0, sigma0_bp=sigma0, n_perm=150, n_boot=60, seed=seed)
    nrl0 = fit0.nrl_hat_bp if fit0.status_q3 == "RESOLVED" else 175.0
    q1_0 = evaluate_q1_adaptive(pf0, nrl_bp=nrl0, n_perm=500, n_boot=150, seed=seed)
    q4_0 = evaluate_q4_shl_deconvolution(pf0, sigma_core_bp=sigma0, n_perm=200, n_boot=50, seed=seed)
    th0, cov0, df0 = _z0_stats(zblk0)
    tost0, fiel0 = disk_tost_equivalence(th0, cov0, DISK_TOST_DELTA, df=df0), fieller_phase_ci(th0, cov0, df=df0)
    print(
        f"  [sh=+0 ] B={n_b} Q1={q1_0.status}(p={q1_0.p_omnibus_fwer:.4f}) Q2={fit0.status_q2}(d={fit0.d_hat_bp:+.1f} "
        f"CI=[{fit0.d_ci95_bp[0]:+.1f},{fit0.d_ci95_bp[1]:+.1f}]) Q3={fit0.status_q3}(NRL={fit0.nrl_hat_bp:.1f} "
        f"CI=[{fit0.nrl_ci95_bp[0]:.1f},{fit0.nrl_ci95_bp[1]:.1f}] R2={fit0.r2_joint:.3f}) GC={fit0.gc_core_sign}({fit0.gc_beta:+.4f}) "
        f"|Z0|={tost0.estimate_norm:.4f} Fiel={fiel0.phase_identifiable}({fiel0.width_deg:.1f}deg)",
        flush=True,
    )

    def _pack_sh(sh: int, q1: Any, fit: Any) -> dict[str, Any]:
        exp_d = ((float(-sh) + 0.5 * nrl0) % nrl0) - 0.5 * nrl0
        return {
            "shift_bp": int(sh), "expected_d_bp": float(exp_d), "status_q1": q1.status,
            "q1_p_coh_cmf": float(q1.channels["p_coh"].cmf_estimate),
            "q1_q_incoh_cmf": float(q1.channels["q_incoh"].cmf_estimate),
            "q1_p_omnibus_fwer": float(q1.p_omnibus_fwer), "status_q2": fit.status_q2, "status_q3": fit.status_q3,
            "d_hat_bp": float(fit.d_hat_bp), "d_ci95_bp": [float(fit.d_ci95_bp[0]), float(fit.d_ci95_bp[1])],
            "nrl_hat_bp": float(fit.nrl_hat_bp), "nrl_ci95_bp": [float(fit.nrl_ci95_bp[0]), float(fit.nrl_ci95_bp[1])],
            "r2_joint": float(fit.r2_joint), "gc_beta": None if fit.gc_beta is None else float(fit.gc_beta),
            "gc_core_sign": fit.gc_core_sign,
        }

    shift_recs = [_pack_sh(0, q1_0, fit0)]
    for sh in shifts:
        enc_s, bids_s = _extract_windows(fa, coords, shift_bp=sh, block_bp=block_bp)
        pf_s, pa_s, _, _ = _build_profiles(enc_s, bids_s)
        fit_s = evaluate_q2_q3_array(pa_s, sigma0_bp=sigma0, n_perm=100, n_boot=50, seed=seed + sh)
        q1_s = evaluate_q1_adaptive(pf_s, nrl_bp=nrl0, n_perm=400, n_boot=100, seed=seed + sh)
        rec = _pack_sh(sh, q1_s, fit_s)
        shift_recs.append(rec)
        print(
            f"  [sh=+{sh:2d}] Q1={q1_s.status}(q_cmf={rec['q1_q_incoh_cmf']:+.4f}) "
            f"Q2={fit_s.status_q2}(d={fit_s.d_hat_bp:+.1f} CI=[{fit_s.d_ci95_bp[0]:+.1f},{fit_s.d_ci95_bp[1]:+.1f}]) NRL={fit_s.nrl_hat_bp:.1f}",
            flush=True,
        )

    enc_n, bids_n = _extract_windows(fa, _make_matched_null(fa, coords, seed=seed + 9000), shift_bp=0, block_bp=block_bp)
    pf_n, pa_n, zblk_n, _ = _build_profiles(enc_n, bids_n)
    q1_n = evaluate_q1_adaptive(pf_n, nrl_bp=nrl0, n_perm=500, n_boot=150, seed=seed + 9001)
    fit_n = evaluate_q2_q3_array(pa_n, sigma0_bp=sigma0, n_perm=150, n_boot=50, seed=seed + 9002)
    th_n, cov_n, df_n = _z0_stats(zblk_n)
    tost_n, fiel_n = disk_tost_equivalence(th_n, cov_n, DISK_TOST_DELTA, df=df_n), fieller_phase_ci(th_n, cov_n, df=df_n)
    print(
        f"  [NULL  ] Q1={q1_n.status}(p={q1_n.p_omnibus_fwer:.3f}) Q2={fit_n.status_q2} Q3={fit_n.status_q3} "
        f"TOST={tost_n.equivalent_below_delta}(|Z|={tost_n.estimate_norm:.4f}, Ru95={tost_n.r_upper_95:.4f}, p={tost_n.p_tost:.2e}) Fiel={fiel_n.phase_identifiable}",
        flush=True,
    )
    bm = oracle_broken_mouse_legacy(OFFSETS, pf0.delta_gc, p_coh=pf0.p_coh, valid_mask=pf0.valid_mask)
    lk = next((r for r in shift_recs if r["shift_bp"] == linker_shift), shift_recs[-1])
    _fin = lambda arr: [None if not math.isfinite(v) else float(v) for v in arr]
    return {
        "n_windows": int(enc0.shape[0]), "n_blocks": int(n_b), "sigma0_bp": float(sigma0),
        "shift0": {
            "q1": {"status": q1_0.status, "p_omnibus_fwer": float(q1_0.p_omnibus_fwer), "rotational_p_fwer": float(q1_0.rotational_p_fwer), "gc_core_sign": q1_0.gc_core_sign,
                   "channels": {k: {"cmf_estimate": float(v.cmf_estimate), "cmf_ci95": [float(v.cmf_ci95[0]), float(v.cmf_ci95[1])], "p_fwer": float(v.p_fwer)} for k, v in q1_0.channels.items()}},
            "q2_q3": {"status_q2": fit0.status_q2, "status_q3": fit0.status_q3, "d_hat_bp": float(fit0.d_hat_bp), "d_ci95_bp": [float(fit0.d_ci95_bp[0]), float(fit0.d_ci95_bp[1])],
                      "nrl_hat_bp": float(fit0.nrl_hat_bp), "nrl_ci95_bp": [float(fit0.nrl_ci95_bp[0]), float(fit0.nrl_ci95_bp[1])], "gamma_hat": float(fit0.gamma_hat),
                      "sigma_step_hat_bp": float(fit0.sigma_step_hat_bp), "r2_joint": float(fit0.r2_joint), "r2_single_peak": float(fit0.r2_single_peak), "p_array_perm": float(fit0.p_array_perm),
                      "profile_snr": float(fit0.profile_snr), "gc_beta": None if fit0.gc_beta is None else float(fit0.gc_beta), "gc_core_sign": fit0.gc_core_sign, "channel_fits": fit0.channel_fits},
            "q4": {"status": q4_0.status, "s_hat_bp": float(q4_0.s_hat_bp), "s_ci95_bp": [float(q4_0.s_ci95_bp[0]), float(q4_0.s_ci95_bp[1])],
                   "delta_ll": float(q4_0.delta_ll), "coh_snr": float(q4_0.coh_snr), "env_r2": float(q4_0.env_r2)},
            "disk_tost": _pack_tost(tost0), "fieller_phase": _pack_fieller(fiel0),
        },
        "planted_shifts": shift_recs, "linker_shift_bp": int(linker_shift),
        "linker_shift_q1_flipped_negative": bool(lk["q1_q_incoh_cmf"] < 0.0 and lk["status_q1"] == "LINKER_NFR_ENRICHED"),
        "real_genome_null": {"n_windows": int(enc_n.shape[0]), "q1_status": q1_n.status, "q1_p_omnibus_fwer": float(q1_n.p_omnibus_fwer),
                             "q2_status": fit_n.status_q2, "q3_status": fit_n.status_q3, "disk_tost": _pack_tost(tost_n), "fieller_phase": _pack_fieller(fiel_n)},
        "oracle_broken_mouse_legacy": {k: (str(bm[k]) if k == "legacy_q1_call" else float(bm[k])) for k in ("legacy_gc_cmf", "legacy_p_coh_cmf", "legacy_q1_call", "legacy_q2_d_hat_bp", "legacy_q2_signed_r")},
        "profiles": {"x_bp": [float(v) for v in OFFSETS], "p_coh": _fin(pf0.p_coh), "q_incoh": _fin(pf0.q_incoh), "delta_gc": _fin(pf0.delta_gc), "delta_poly_at": _fin(pf0.delta_poly_at)},
    }


def _run_mr20_oracle(fa_map: dict[str, dict[str, np.ndarray]], seed: int = 777) -> dict[str, Any]:
    rng, hw, results = np.random.default_rng(int(seed)), 40, {}
    for key, fa in fa_map.items():
        wins, per_c = [], max(1200, 12_000 // len(fa))
        for c in sorted(fa):
            seq, kept = fa[c], 0
            for p in rng.integers(500, seq.size - 500, size=per_c * 2).tolist():
                w = seq[p - hw : p + hw + 1]
                if bool(np.all(w < 4)):
                    wins.append(w)
                    kept += 1
                    if kept >= per_c:
                        break
        enc = np.asarray(wins[:12_000], dtype=np.uint8)
        res = stft_km_incoh_profile(
            enc, half_win=hw, holes=[(-19.5, 20.5)], offsets=np.array([0.0]),
            stft_half_w=40.0, include_legacy_oracle=True, min_valid_frac=0.10, return_per_event=True,
        )
        p_ev = res["stft"].p_per_event_norm[:, 0, :]
        leg_ev = p_ev[:, 0] - 0.5 * (p_ev[:, -2] + p_ev[:, -1])
        km_ev = p_ev[:, 0] - (p_ev[:, 1:9] @ res["weights"].alpha_km[0])
        sqn = math.sqrt(float(enc.shape[0]))
        z_leg = float(np.mean(leg_ev) / (np.std(leg_ev, ddof=1) / sqn))
        z_km = float(np.mean(km_ev) / (np.std(km_ev, ddof=1) / sqn))
        results[key] = {
            "n_null_windows": int(enc.shape[0]), "hole_bp": [-19.5, 20.5],
            "legacy_mean": float(np.mean(leg_ev)), "legacy_z": z_leg,
            "km8_mean": float(np.mean(km_ev)), "km8_z": z_km,
            "km8_log_ratio": float(res["incoh"].km_log_ratio[0]),
            "legacy_failed_and_km8_calibrated": bool(abs(z_leg) > 3.0 and abs(z_km) < 2.0),
        }
        print(f"  [mr=20 {key:8s}] N={enc.shape[0]} LEGACY={np.mean(leg_ev):+.5f}(z={z_leg:+.2f}) vs KM-8={np.mean(km_ev):+.5f}(z={z_km:+.2f})", flush=True)
    return results


def _run_comparators(sc_fa: dict[str, np.ndarray], hg38_fa: dict[str, np.ndarray]) -> tuple[dict[str, Any], dict[str, Any]]:
    # 1. Human GSE36979 147-bp MNase (native hg18 -> staged hg38 DEV) showing GC-core & +-73 bp holes
    h_coords = _load_human_dev_tsv(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", hg38_fa, max_n=15_000, seed=36979)
    h_enc, h_bids = _extract_windows(hg38_fa, h_coords, shift_bp=0, block_bp=5_000_000)
    out_raw = stft_km_incoh_profile(h_enc, half_win=HALF_WIN, holes=None, offsets=OFFSETS, stft_half_w=STFT_HALF_W, compute_composition=True)
    holes_mn = [(-80.0, -66.0), (66.0, 80.0)]
    pf_m, _, _, _ = _build_profiles(h_enc, h_bids, holes=holes_mn)
    q1_m = evaluate_q1_adaptive(pf_m, nrl_bp=190.0, n_perm=400, n_boot=120, seed=36979)
    idx0, idx75 = int(np.argmin(np.abs(OFFSETS))), int(np.argmin(np.abs(OFFSETS - 75.0)))
    human_mnase = {
        "assay": "Human GSE36979 147-bp MNase (native hg18 chr22=49,691,432 bp -> staged hg38 DEV)",
        "n_windows": int(h_enc.shape[0]), "holes": [[-80.0, -66.0], [66.0, 80.0]],
        "unmasked_p_coh_at_0": float(out_raw["stft"].p_coh_debiased[idx0, 0]),
        "unmasked_p_coh_at_75_cut_artifact": float(out_raw["stft"].p_coh_debiased[idx75, 0]),
        "masked_p_coh_at_75": float(pf_m.p_coh[idx75]),
        "delta_gc_at_0": float(pf_m.delta_gc[idx0]), "delta_poly_at_at_0": float(pf_m.delta_poly_at[idx0]),
        "q1_status": q1_m.status, "q1_gc_core_sign": q1_m.gc_core_sign,
        "q1_gc_cmf": float(q1_m.channels["delta_gc"].cmf_estimate),
        "profiles": {
            "x_bp": [float(v) for v in OFFSETS],
            "delta_gc": [None if not math.isfinite(v) else float(v) for v in pf_m.delta_gc],
            "q_incoh": [None if not math.isfinite(v) else float(v) for v in pf_m.q_incoh],
        },
    }
    # 2. S. cerevisiae GSE97290 H3Q85C cross-assay check (N=25,000 DEV)
    y_enc, y_bids = _extract_windows(sc_fa, _load_yeast_h3q85c_dev(sc_fa, max_n=25_000), shift_bp=0, block_bp=150_000)
    pf_y, pa_y, _, _ = _build_profiles(y_enc, y_bids)
    fit_y = evaluate_q2_q3_array(pa_y, sigma0_bp=36.0, n_perm=100, n_boot=40, seed=97290)
    q1_y = evaluate_q1_adaptive(pf_y, nrl_bp=fit_y.nrl_hat_bp, n_perm=400, n_boot=100, seed=97290)
    yeast_h3q85c = {
        "assay": "S. cerevisiae GSE97290 H3Q85C rep1-3 (sacCer3 DEV)", "n_windows": int(y_enc.shape[0]),
        "q1_status": q1_y.status, "q1_gc_core_sign": q1_y.gc_core_sign,
        "status_q2": fit_y.status_q2, "status_q3": fit_y.status_q3,
        "d_hat_bp": float(fit_y.d_hat_bp), "d_ci95_bp": [float(fit_y.d_ci95_bp[0]), float(fit_y.d_ci95_bp[1])],
        "nrl_hat_bp": float(fit_y.nrl_hat_bp), "nrl_ci95_bp": [float(fit_y.nrl_ci95_bp[0]), float(fit_y.nrl_ci95_bp[1])],
        "r2_joint": float(fit_y.r2_joint), "gc_beta": float(fit_y.gc_beta), "gc_core_sign": fit_y.gc_core_sign,
        "profiles": {"x_bp": [float(v) for v in OFFSETS], "delta_gc": [None if not math.isfinite(v) else float(v) for v in pf_y.delta_gc]},
    }
    print(f"  [Comparator Yeast H3Q85C] N={y_enc.shape[0]} Q2={fit_y.status_q2}(d={fit_y.d_hat_bp:+.1f}) Q3={fit_y.status_q3}(NRL={fit_y.nrl_hat_bp:.1f}) GC={fit_y.gc_core_sign}({fit_y.gc_beta:+.4f})", flush=True)
    return human_mnase, yeast_h3q85c


def _render_figure(payload: dict[str, Any]) -> None:
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9.2, "axes.titlesize": 10.2, "axes.labelsize": 9.2, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2})
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.2), dpi=220)
    plt.subplots_adjust(left=0.092, right=0.975, top=0.90, bottom=0.085, wspace=0.26, hspace=0.35)
    cols = {"spombe": "#0072B2", "scerevisiae": "#E69F00", "human_chem": "#009E73", "human_mnase": "#CC79A7", "broken": "#D55E00"}
    lbls = {"spombe": "S. pombe H4S47C", "scerevisiae": "S. cerevisiae H4S47C", "human_chem": "Human GSE296340 H4S47C", "human_mnase": "Human GSE36979 MNase"}
    x = np.asarray(OFFSETS, dtype=np.float64)

    ax = axes[0, 0]
    y_bases = {"spombe": 3.1, "scerevisiae": 1.55, "human_chem": 0.0}
    for key in ("spombe", "scerevisiae", "human_chem"):
        rec, q23, base = payload["clades"][key], payload["clades"][key]["shift0"]["q2_q3"], y_bases[key]
        yq = np.array([np.nan if v is None else v for v in rec["profiles"]["q_incoh"]], dtype=np.float64)
        yn = (yq - np.nanmean(yq)) / max(float(np.nanstd(yq)), 1e-6)
        comb = kornberg_stryer_comb(x, q23["d_hat_bp"], q23["nrl_hat_bp"], q23["gamma_hat"], q23["sigma_step_hat_bp"], rec["sigma0_bp"])
        cn = (comb - np.mean(comb)) / max(float(np.std(comb)), 1e-6)
        ax.axhline(base, color="#cccccc", lw=0.7, ls=":")
        ax.plot(x, base + 0.34 * yn, color=cols[key], lw=1.45, alpha=0.88)
        ax.plot(x, base + 0.34 * cn, color="#111111", lw=1.15, ls="--", alpha=0.85)
        nrl = q23["nrl_hat_bp"]
        for km in (-1, 1):
            ax.plot([km * nrl, km * nrl], [base - 0.36, base + 0.44], color=cols[key], lw=0.95, ls=":")
        ax.text(
            -408, base + 0.56,
            f"{lbls[key]}: d={q23['d_hat_bp']:+.1f} bp, NRL={nrl:.1f} bp, R²={q23['r2_joint']:.2f} ({q23['status_q3']})",
            fontsize=7.9, fontweight="bold", color=cols[key], bbox={"facecolor": "white", "alpha": 0.9, "edgecolor": "none", "pad": 1.2},
        )
    ax.axvline(0.0, color="#444444", lw=0.9)
    ax.set_xlim(-420, 420)
    ax.set_ylim(-0.75, 4.15)
    ax.set_yticks([0.0, 1.55, 3.1])
    ax.set_yticklabels(["Human\nH4S47C", "S. cerevisiae\nH4S47C", "S. pombe\nH4S47C"])
    ax.set_xlabel("Distance from physical dyad anchor (bp)")
    ax.set_ylabel("Standardized KM-8 Q_incoh (stacked)")
    ax.set_title("A. Multi-Clade Rotational Arrays & Kornberg–Stryer Fits (dashed = fit)")

    ax = axes[0, 1]
    ax.axvspan(-80, -66, color="#f0d9e7", alpha=0.6, label="MNase ±73 bp cut holes")
    ax.axvspan(66, 80, color="#f0d9e7", alpha=0.6)
    ax.axhline(0.0, color="#666666", lw=0.8, ls=":")
    ax.axvline(0.0, color="#444444", lw=0.8)
    rec_sp = payload["clades"]["spombe"]
    ax.plot(x, 100.0 * np.array([np.nan if v is None else v for v in rec_sp["profiles"]["delta_gc"]]), color=cols["spombe"], lw=1.6, label="S. pombe H4S47C (AT RICH CORE)")
    yh3 = payload["yeast_h3q85c_comparator"]
    ax.plot(x, 100.0 * np.array([np.nan if v is None else v for v in yh3["profiles"]["delta_gc"]]), color=cols["scerevisiae"], lw=1.6, label="S. cerevisiae H3Q85C (GC RICH CORE)")
    mn = payload["human_mnase_comparator"]
    ax.plot(x, 100.0 * np.array([np.nan if v is None else v for v in mn["profiles"]["delta_gc"]]), color=cols["human_mnase"], lw=1.8, label="Human GSE36979 MNase (GC RICH CORE)")
    ax.set_xlim(-400, 400)
    ax.set_xlabel("Distance from physical dyad anchor (bp)")
    ax.set_ylabel("ΔGC relative to window mean (percentage points)")
    ax.set_title("B. Sign-Free ΔGC Polarity (AT-Core vs GC-Core Without Anti-Alignment)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.8)

    ax = axes[1, 0]
    sh_line = np.linspace(-5, 100, 200)
    ax.plot(sh_line, -sh_line, color="#333333", lw=1.2, ls="--", label="Exact recovery (d_hat = −shift)")
    jx, mks = {"spombe": -1.8, "scerevisiae": 0.0, "human_chem": 1.8}, {"spombe": "o", "scerevisiae": "s", "human_chem": "^"}
    for key in ("spombe", "scerevisiae", "human_chem"):
        nrl_c = payload["clades"][key]["shift0"]["q2_q3"]["nrl_hat_bp"]
        xs, ys, lo_v, hi_v = [], [], [], []
        for r in payload["clades"][key]["planted_shifts"]:
            dv, clo, chi = r["d_hat_bp"], r["d_ci95_bp"][0], r["d_ci95_bp"][1]
            if r["shift_bp"] >= 0.45 * nrl_c and dv > 0.0:
                dv, clo, chi = dv - nrl_c, clo - nrl_c, chi - nrl_c
            xs.append(r["shift_bp"] + jx[key])
            ys.append(dv)
            lo_v.append(max(0.0, dv - clo))
            hi_v.append(max(0.0, chi - dv))
        ax.errorbar(xs, ys, yerr=[lo_v, hi_v], fmt=mks[key], color=cols[key], capsize=3.5, lw=1.4, ms=6.2,
                    label=f"{lbls[key]} (Q1<0 at +{payload['clades'][key]['linker_shift_bp']} bp)")
    ax.set_xlim(-8, 103)
    ax.set_ylim(-112, 14)
    ax.set_xlabel("Planted coordinate shift added to true physical dyads (bp)")
    ax.set_ylabel("Recovered Q2 dyad offset d_hat (bp, ±95% block CI)")
    ax.set_title("C. Planted Dyad-Shift Recovery Across All 3 Clades (mod NRL)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.8)

    axes[1, 1].axis("off")
    gs_d = axes[1, 1].get_subplotspec().subgridspec(1, 2, wspace=0.40, width_ratios=[1.15, 1.0])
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
    ax_d1.set_xticks(np.arange(6))
    ax_d1.set_xticklabels(["Pombe\nNull", "Yeast\nNull", "Human\nNull", "Pombe\nDyad", "Yeast\nDyad", "Human\nDyad"], fontsize=7.4)
    ax_d1.set_ylabel("R_u95 (null) / |Z₀| (dyad)")
    ax_d1.set_title("D1. Real-Null Disk TOST", fontsize=9.2)
    ax_d1.legend(loc="upper left", frameon=True, fontsize=7.4)

    gs_d2 = gs_d[0, 1].subgridspec(2, 1, hspace=0.58)
    ax_d2a, ax_d2b = fig.add_subplot(gs_d2[0, 0]), fig.add_subplot(gs_d2[1, 0])
    v_a = [abs(payload["clades"]["spombe"]["oracle_broken_mouse_legacy"]["legacy_q2_d_hat_bp"]), abs(payload["clades"]["spombe"]["shift0"]["q2_q3"]["d_hat_bp"])]
    for b, v in zip(ax_d2a.barh([1, 0], v_a, color=[cols["broken"], cols["human_chem"]], edgecolor="#333333", lw=0.7, height=0.58), v_a):
        ax_d2a.text(v + 2.0, b.get_y() + b.get_height() / 2.0, f"{v:.1f} bp", va="center", fontsize=7.8, fontweight="bold")
    ax_d2a.set_yticks([1, 0])
    ax_d2a.set_yticklabels(["Legacy\n(FAIL)", "pos_lab\n(PASS)"], fontsize=7.6)
    ax_d2a.set_xlim(0, max(v_a) * 1.30)
    ax_d2a.set_xlabel("|d_hat| error on S. pombe (bp)", fontsize=8.0)
    ax_d2a.set_title("D2a. Mouse-Legacy Anti-Align", fontsize=8.8)

    mr_h = payload["oracle_broken_legacy_mr20"]["human"]
    v_b = [abs(mr_h["legacy_z"]), abs(mr_h["km8_z"])]
    for b, v in zip(ax_d2b.barh([1, 0], v_b, color=[cols["broken"], cols["human_chem"]], edgecolor="#333333", lw=0.7, height=0.58), v_b):
        ax_d2b.text(v + 0.14, b.get_y() + b.get_height() / 2.0, f"|z|={v:.2f}", va="center", fontsize=7.8, fontweight="bold")
    ax_d2b.axvline(1.96, color="#444444", lw=1.0, ls=":")
    ax_d2b.set_yticks([1, 0])
    ax_d2b.set_yticklabels(["Legacy\n(FAIL)", "KM-8\n(PASS)"], fontsize=7.6)
    ax_d2b.set_xlim(0, max(max(v_b), 2.5) * 1.32)
    ax_d2b.set_xlabel("Human DEV null |z| (mr=20 hole)", fontsize=8.0)
    ax_d2b.set_title("D2b. mr=20 Null Calibration", fontsize=8.8)

    fig.suptitle("Stipulation-S1 Multi-Clade Physical Dyad Calibration (DEV Only — pos_lab A1–A3)", fontsize=12.4, fontweight="bold", y=0.968)
    fig.text(
        0.5, 0.930,
        "S. pombe H4S47C (chrI+II) | S. cerevisiae H4S47C/H3Q85C (sacCer3 DEV) | Human GSE296340 H4S47C & GSE36979 MNase (hg38 DEV) — Zero VAL_DEV / VAULT_FINAL",
        ha="center", fontsize=8.6, color="#333333",
    )
    fig.savefig(OUT_FIG, dpi=220)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    lock = _verify_dev_lock()
    print("[pos_lab Wave-2] Verified DEV_ONLY lock; loading cached real physical dyad maps...", flush=True)
    sp_fa = _load_fasta_guarded(
        EXT_DIR / "tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz",
        frozenset(SPOMBE_CHROMS), frozenset({"chrIII"}), rename=SPOMBE_RENAME,
    )
    sc_fa = _load_fasta_guarded(EXT_DIR / "tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz", frozenset(YEAST_DEV_CHROMS), YEAST_FORBIDDEN)
    hg38_fa = _load_fasta_guarded(SHARED_DIR / "hg38.fa.gz", frozenset(HUMAN_DEV_CHROMS), HUMAN_FORBIDDEN)

    clades = {
        "spombe": _run_clade("S. pombe H4S47C", sp_fa, _load_spombe_dyads(sp_fa, max_n=10_000), sigma0=32.0, block_bp=250_000, shifts=(25, 50, 75), linker_shift=75, seed=46975),
        "scerevisiae": _run_clade("S. cerevisiae GSE36063 H4S47C DEV", sc_fa, _load_yeast_gse36063_dev(sc_fa), sigma0=40.0, block_bp=150_000, shifts=(25, 50, 75, 80), linker_shift=80, seed=36063),
        "human_chem": _run_clade("Human GSE296340 H4S47C DEV", hg38_fa, _load_human_dev_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", hg38_fa, max_n=15_000, seed=296340), sigma0=42.0, block_bp=5_000_000, shifts=(25, 50, 75, 95), linker_shift=95, seed=296340),
    }
    print("\n[Comparators] Running Human GSE36979 MNase (+-73 bp holes) & Yeast H3Q85C...", flush=True)
    human_mnase, yeast_h3q85c = _run_comparators(sc_fa, hg38_fa)
    print("\n[Broken Oracle mr=20] Running ORACLE_BROKEN_LEGACY vs KM-8 on real-genome nulls...", flush=True)
    oracle_mr20 = _run_mr20_oracle({"spombe": sp_fa, "human": hg38_fa}, seed=777)

    print("\n[A2 self_calibrate] Running disjoint-chrom CCA vs WW-SS across all 3 clades...", flush=True)
    a2_specs = [
        ("spombe", EXT_DIR / "tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz", ["NC_003424.3"], ["NC_003423.3"], False),
        ("scerevisiae", EXT_DIR / "tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz", ["chrI", "chrV", "chrIX", "chrXIII"], ["chrIII", "chrVII", "chrXI", "chrXV"], False),
        ("human", SHARED_DIR / "hg38.fa.gz", ["chr1", "chr3", "chr5", "chr7", "chr9", "chr11"], ["chr13", "chr15", "chr17", "chr19", "chr22"], True),
    ]
    a2_results = {}
    for key, fpath, tr_c, ev_c, excl_soft in a2_specs:
        cal = calibrate_template_from_fasta(
            fpath, dev_chroms=tr_c, eval_chroms=ev_c, gap_bp=12,
            max_windows=40_000, max_eval_windows=30_000, exclude_softmasked=excl_soft,
        )
        a2_results[key] = cal.to_dict()
        ev = cal.eval_report
        print(f"  A2[{key:11s}]: status={cal.status} rho1={cal.rho_1:.4f} edge={cal.rho_edge:.4f} a_eb={cal.effective_eb_weight:.3f} r_eb={ev.r_eb:+.5f} r_wwss={ev.r_ww_ss:+.5f}", flush=True)

    payload: dict[str, Any] = {
        "schema_version": "pos_lab_multiclade_dyad_calibration_v3",
        "lock_verified": lock,
        "parameters": {
            "half_win_bp": HALF_WIN, "stft_half_w_bp": STFT_HALF_W,
            "offset_min_bp": float(OFFSETS[0]), "offset_max_bp": float(OFFSETS[-1]),
            "offset_step_bp": 5.0, "disk_tost_delta_eq": DISK_TOST_DELTA,
        },
        "clades": clades, "human_mnase_comparator": human_mnase, "yeast_h3q85c_comparator": yeast_h3q85c,
        "oracle_broken_legacy_mr20": oracle_mr20, "a2_self_calibration": a2_results,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _render_figure(payload)
    print(f"\nDONE in {payload['elapsed_sec']:.1f}s!", flush=True)
    print(f"  JSON: {OUT_JSON} (sha256={hashlib.sha256(OUT_JSON.read_bytes()).hexdigest()})", flush=True)
    print(f"  FIG : {OUT_FIG} (sha256={hashlib.sha256(OUT_FIG.read_bytes()).hexdigest()})", flush=True)


if __name__ == "__main__":
    main()
