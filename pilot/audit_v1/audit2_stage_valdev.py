#!/usr/bin/env python3
"""AUDIT 2 (VAL_DEV) Dedicated Staging Script — GSE296340 Interphase Human Chemical Dyads (-1 bp).

Stages `data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` strictly on
`VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`) using the EXACT same peak-calling,
whole-147bp validity mask (`umap k50 == 1.0`, `~rmsk`, `~TRF`), pooled-median filter,
`D_min = 200 bp` greedy thinning, and `-1 bp` symmetry correction used on `DEV`
(`cp0_g03_dyads_and_acf.py` + `cp1_g1a_steer19_and_kmer_diag.py`, frozen commit `0cce49b`).

STRICT INVARIANTS:
- `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) is strictly blocked on LINE 1 of every loop.
- `DEV` chromosomes are excluded; ONLY `VAL_DEV` chromosomes are read or written.
- Zero modifications to any frozen `0cce49b` file under `pilot/` or `results/`.

Writes:
  - data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz
  - results/audit2_valdev_dyads_qc.json
"""
from __future__ import annotations

import gzip
import hashlib
import json
import time
from pathlib import Path
import numpy as np

from cp0_g03_dyads_and_acf import write_staged_coords
from dsp_core import (
    ALL_FREQS,
    F0,
    VAL_DEV_SETS,
    channel_signals,
    encode_seqs,
    greedy_thin_sorted,
    is_vault_final,
    s1_coeffs,
    whole_window_valid_mask,
)
from sandbox_phase_mc import F0_IDX, wrap_deg

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"
VAL_DEV_H = set(VAL_DEV_SETS["human"])


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_hg38_valdev(fa_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    lens: dict[str, int] = {}
    cur = None
    keep_cur = False
    with gzip.open(fa_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for raw in fh:
            if raw.startswith(">"):
                name = raw[1:].split()[0]
                cur = name
                lens[cur] = 0
                if is_vault_final("human", name) or name not in VAL_DEV_H:  # VERY FIRST GUARD
                    keep_cur = False
                else:
                    keep_cur = True
                    seqs[cur] = []
            elif cur is not None:
                s = raw.strip()
                lens[cur] += len(s)
                if keep_cur:
                    seqs[cur].append(s.upper())
    return {k: "".join(v) for k, v in seqs.items()}, lens


def build_valdev_base_masks(
    val_lens: dict[str, int],
    umap_bed_gz: Path,
    rmsk_gz: Path,
    trf_gz: Path,
) -> dict[str, np.ndarray]:
    masks = {c: np.zeros(val_lens[c], dtype=np.bool_) for c in sorted(VAL_DEV_H)}
    with gzip.open(umap_bed_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            masks[c][max(0, int(p[1])) : min(val_lens[c], int(p[2]))] = True

    with gzip.open(rmsk_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8:
                continue
            c = p[5]
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            masks[c][max(0, int(p[6])) : min(val_lens[c], int(p[7]))] = False

    with gzip.open(trf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 4:
                continue
            c = p[1]
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            masks[c][max(0, int(p[2])) : min(val_lens[c], int(p[3]))] = False
    return masks


def load_bw_rep_valdev(
    bw_path: Path,
    win_ok: dict[str, np.ndarray],
    lens: dict[str, int],
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray]], dict]:
    """Exact mirror of cp0_g03_dyads_and_acf._inspect_and_load_bw_rep strictly on VAL_DEV."""
    import pyBigWig

    bw = pyBigWig.open(str(bw_path))
    bw_chroms = bw.chroms()
    res: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    n_int_tot = 0
    widths_samp, gaps_samp = [], []
    for c in sorted(VAL_DEV_H):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        bw_c = c if c in bw_chroms else c.replace("chr", "")
        if bw_c not in bw_chroms:
            res[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.float64))
            continue
        ints = bw.intervals(bw_c) or []
        n_int_tot += len(ints)
        if len(ints) > 1 and len(widths_samp) < 100000:
            arr_st = np.fromiter((x[0] for x in ints), dtype=np.int64, count=len(ints))
            arr_en = np.fromiter((x[1] for x in ints), dtype=np.int64, count=len(ints))
            w = arr_en - arr_st
            mids = (arr_st + arr_en) // 2
            g = np.diff(mids)
            take = min(50000, w.size)
            widths_samp.append(w[:take])
            if g.size:
                gaps_samp.append(g[: min(50000, g.size)])
        ok = win_ok[c]
        L_c = lens[c]
        pl, sl = [], []
        for st, en, val in ints:
            p = (st + en) // 2
            if 73 <= p < L_c - 74 and ok[p]:
                pl.append(p)
                sl.append(val)
        res[c] = (np.array(pl, dtype=np.int64), np.array(sl, dtype=np.float64))
    bw.close()

    w_all = np.concatenate(widths_samp) if widths_samp else np.array([0])
    g_all = np.concatenate(gaps_samp) if gaps_samp else np.array([0])
    frac_w1 = float(np.mean(w_all == 1))
    gap_p50 = float(np.median(g_all))
    assert frac_w1 >= 0.95 and gap_p50 >= 100.0, f"Unexpected non-sparse bigWig format in {bw_path.name}"
    stats = {
        "file": bw_path.name,
        "sha256": sha256_file(bw_path),
        "size_bytes": bw_path.stat().st_size,
        "total_valdev_intervals": int(n_int_tot),
        "frac_width_eq_1": round(frac_w1, 4),
        "nn_spacing_p50": gap_p50,
        "n_valdev_whole147bp_valid_calls": int(sum(v[0].size for v in res.values())),
    }
    return res, stats


def measure_ww_phase(seqs: dict[str, str], dyads_by_c: dict[str, np.ndarray], shift: int = 0) -> float:
    ww_sum = np.zeros(146, dtype=np.float64)
    n_tot = 0
    bs = 40000
    for c in sorted(VAL_DEV_H):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c] + shift
        s = seqs[c]
        L_c = len(s)
        dy = dy[(dy >= 74) & (dy < L_c - 75)]
        for st in range(0, dy.size, bs):
            sub = dy[st : min(st + bs, dy.size)]
            codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in sub])
            ww, t_ww = channel_signals(codes)["WW-SS"]
            ww_sum += ww.sum(axis=0)
            n_tot += sub.size
    ww_mean = ww_sum / max(n_tot, 1)
    t_ww = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
    z = s1_coeffs(ww_mean[None, :], t_ww, ALL_FREQS, detrend=True)[0]
    return round(wrap_deg(float(np.degrees(-np.angle(z[F0_IDX])))), 2)


def main() -> None:
    t0 = time.time()
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    if not hg38_fa.exists():
        hg38_fa = DATA_DIR / "ref" / "hg38.fa.gz"
    rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk_gz.exists():
        rmsk_gz = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
    umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    bw1 = DATA_DIR / "tracks" / "GSM8968767_Hela-NS-chem-1_umap.bw"
    bw2 = DATA_DIR / "tracks" / "GSM8968768_Hela-NS-chem-2_umap.bw"
    for fp in (hg38_fa, rmsk_gz, umap_gz, trf_gz, bw1, bw2):
        assert fp.exists(), f"Missing required input: {fp}"

    print("1. Loading hg38 VAL_DEV sequences & building whole-147bp validity masks...", flush=True)
    val_seqs, lens = load_hg38_valdev(hg38_fa)
    assert set(val_seqs.keys()) == VAL_DEV_H, f"Unexpected chroms loaded: {sorted(val_seqs.keys())}"
    val_lens = {c: lens[c] for c in sorted(VAL_DEV_H)}
    base_masks = build_valdev_base_masks(val_lens, umap_gz, rmsk_gz, trf_gz)
    win_ok = {c: whole_window_valid_mask(val_seqs[c], base_masks[c], half_w=73) for c in sorted(VAL_DEV_H)}

    tot_bp = sum(val_lens.values())
    base_bp = sum(int(base_masks[c].sum()) for c in sorted(VAL_DEV_H))
    win_bp = sum(int(win_ok[c].sum()) for c in sorted(VAL_DEV_H))
    print(f"   VAL_DEV bp={tot_bp:,} | base_valid={base_bp/tot_bp:.4f} | whole147_valid={win_bp/tot_bp:.4f}", flush=True)

    print("2. Loading GSE296340 interphase rep1 & rep2 bigWigs strictly on VAL_DEV...", flush=True)
    rep1, st1 = load_bw_rep_valdev(bw1, win_ok, val_lens)
    rep2, st2 = load_bw_rep_valdev(bw2, win_ok, val_lens)

    # Exact _merge_two_reps pooling + >= median + greedy_thin_sorted(d_min=200)
    all_sc = []
    pooled = {}
    for c in sorted(VAL_DEV_H):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        p = np.concatenate([rep1[c][0], rep2[c][0]])
        s = np.concatenate([rep1[c][1], rep2[c][1]])
        pooled[c] = (p, s)
        if s.size:
            all_sc.append(s)
    cat_sc = np.concatenate(all_sc)
    med = float(np.median(cat_sc))
    frac_ge_med = float(np.mean(cat_sc >= med))

    thinned_0: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    thinned_m1: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    n_thin_0 = n_thin_m1 = 0
    per_chrom_counts = {}
    for c in sorted(VAL_DEV_H):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        p, s = pooled[c]
        k50 = s >= med
        p50, s50 = p[k50], s[k50]
        acc = greedy_thin_sorted(p50, s50, d_min=200)
        p0, s0 = p50[acc], s50[acc]
        thinned_0[c] = (p0, s0)
        n_thin_0 += int(p0.size)

        # Steer 19 exact -1 bp symmetry correction + whole-147bp re-enforcement
        pm1 = p0 - 1
        ok_m1 = (pm1 >= 73) & (pm1 < val_lens[c] - 74) & win_ok[c][np.clip(pm1, 0, val_lens[c] - 1)]
        thinned_m1[c] = (pm1[ok_m1], s0[ok_m1])
        n_thin_m1 += int(ok_m1.sum())
        per_chrom_counts[c] = int(ok_m1.sum())

    out_tsv = STAGED_DIR / "human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz"
    sha_out = write_staged_coords(out_tsv, thinned_m1)

    # Audit written file: confirm ONLY VAL_DEV chroms, ZERO DEV or VAULT_FINAL chroms
    chroms_written = set()
    n_lines = 0
    with gzip.open(out_tsv, "rt", encoding="ascii") as fh:
        next(fh)
        for line in fh:
            c_w = line.split("\t", 1)[0]
            assert not is_vault_final("human", c_w), f"VAULT_FINAL LEAK: {c_w}"
            assert c_w in VAL_DEV_H, f"NON-VAL_DEV CHROM: {c_w}"
            chroms_written.add(c_w)
            n_lines += 1
    assert chroms_written == VAL_DEV_H and n_lines == n_thin_m1

    # Verify WW-SS 0°/180° dyad symmetry before and after -1 bp shift
    pos_0 = {c: thinned_0[c][0] for c in sorted(VAL_DEV_H)}
    pos_m1 = {c: thinned_m1[c][0] for c in sorted(VAL_DEV_H)}
    phi_shift0 = measure_ww_phase(val_seqs, pos_0, shift=0)
    phi_shiftm1 = measure_ww_phase(val_seqs, pos_m1, shift=0)
    phi_shiftm2 = measure_ww_phase(val_seqs, pos_m1, shift=-1)
    print(f"   Staged {n_thin_m1:,} VAL_DEV (-1 bp) dyads -> {out_tsv.name} (sha256={sha_out[:16]}...)", flush=True)
    print(f"   WW-SS symmetry check: shift=0 -> {phi_shift0}°, shift=-1 (ADOPTED) -> {phi_shiftm1}°, shift=-2 -> {phi_shiftm2}°", flush=True)

    qc = {
        "stage": "AUDIT_2_VAL_DEV_DYAD_STAGING",
        "split": "VAL_DEV_ONLY (chr4, chr6, chr12, chr14, chr18, chr21; VAULT_FINAL sealed)",
        "chroms_written": sorted(chroms_written),
        "vault_final_chroms_seen": 0,
        "val_dev_autosome_bp": tot_bp,
        "base_mask_pass_frac": round(base_bp / tot_bp, 4),
        "whole147_mask_pass_frac": round(win_bp / tot_bp, 4),
        "bigwig_reps": [st1, st2],
        "pooled_median_score": round(med, 4),
        "frac_ge_median": round(frac_ge_med, 4),
        "d_min_bp": 200,
        "n_thinned_shift0": n_thin_0,
        "n_thinned_shiftm1_whole147_valid": n_thin_m1,
        "per_chrom_counts": per_chrom_counts,
        "ww_ss_symmetry_phi_deg": {
            "shift_0_raw": phi_shift0,
            "shift_m1_adopted": phi_shiftm1,
            "shift_m2_check": phi_shiftm2,
        },
        "output_file": str(out_tsv.relative_to(REPO_ROOT)),
        "output_size_bytes": out_tsv.stat().st_size,
        "output_sha256": sha_out,
        "runtime_sec": round(time.time() - t0, 1),
    }
    out_json = RES_DIR / "audit2_valdev_dyads_qc.json"
    out_json.write_text(json.dumps(qc, indent=2) + "\n")
    print(f"Wrote {out_json} (runtime {qc['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
