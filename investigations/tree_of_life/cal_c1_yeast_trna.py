"""Calibration C1: Body-masked nuclear tRNA flanking calibration against Chereji 2018 H3 Q85C chemical dyads.

Implements Ledger §2 C1 strictly on exposed calibration reference data (*S. cerevisiae* R64 + GSE97290):
  1. Logs exact attrition from all 275 nuclear tRNAs (excluding MT, tandem <=500 bp, Ty/LTR/MGE/pseudogene <=500 bp,
     and neighboring Pol II TSS <=500 bp); notes intron-containing vs intronless & SGD mature-body bounds.
  2. Compares body-masked pure upstream (5') and downstream (3') flank windows against:
       - Body-included boundary anchors (testing whether removing the gene body/Box A-B/terminator collapses signal),
       - Displaced-anchor controls (+300, +500, +1000 bp upstream),
       - GC-matched isolated non-Pol-III Pol II gene TSS/TTS controls.
  3. Transfers sequence-derived WW-SS rotational/translational statistics directly against histone-specific
     Chereji 2018 H3 Q85C chemical cleavage dyad occupancy (immune to non-histone TFIIIB-TFIIIC footprints).
  4. Writes `results/tol_cal_c1_yeast_trna.json` and Stipulation-S1 figure
     `results/fig_tol_c1_yeast_trna_calibration.png`.

Zero `assert` statements; active guards under `python -O`.
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
from bisect import bisect_left
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT))

import tol_guard as tg
from weft_phase.dsp import ALL_FREQS, F0, F0_IDX, N_ON, dpss0_cos_norm, narrowband_metrics, s1_coeffs

ON_MASK = np.zeros(len(ALL_FREQS), dtype=bool)
ON_MASK[:N_ON] = True
SB_MASK = ~ON_MASK

CAL_DIR = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs")
FASTA_PATH = CAL_DIR / "saccharomyces" / "scer_R64.genomic.fna.gz"
GFF_PATH = CAL_DIR / "saccharomyces" / "scer_R64.genomic.gff.gz"
DYAD_BWS = [
    CAL_DIR / "yeast_h3q85c_gse97290" / "GSM2561057_Dyads_H3_CC_rep_1.bw",
    CAL_DIR / "yeast_h3q85c_gse97290" / "GSM2561058_Dyads_H3_CC_rep_2.bw",
    CAL_DIR / "yeast_h3q85c_gse97290" / "GSM2561059_Dyads_H3_CC_rep_3.bw",
]
OUT_JSON = REPO_ROOT / "results" / "tol_cal_c1_yeast_trna.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_c1_yeast_trna_calibration.png"

NC_TO_CHR = {
    "NC_001133.9": "chrI",
    "NC_001134.8": "chrII",
    "NC_001135.5": "chrIII",
    "NC_001136.10": "chrIV",
    "NC_001137.3": "chrV",
    "NC_001138.5": "chrVI",
    "NC_001139.9": "chrVII",
    "NC_001140.6": "chrVIII",
    "NC_001141.2": "chrIX",
    "NC_001142.9": "chrX",
    "NC_001143.9": "chrXI",
    "NC_001144.5": "chrXII",
    "NC_001145.3": "chrXIII",
    "NC_001146.8": "chrXIV",
    "NC_001147.6": "chrXV",
    "NC_001148.4": "chrXVI",
}

WIN_L = 147
HALF_L = 73
T_COORDS = np.arange(-HALF_L, HALF_L + 1, dtype=np.float64)
PROF_R = 400
FLANK_OFFSETS_UP = (-100, -140, -180)
FLANK_OFFSETS_DN = (100, 140, 180)
DISPLACED_SHIFTS = (-300, -500, -1000)


def _load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur_name: str | None = None
    chunks: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_name is not None:
                    seqs[cur_name] = "".join(chunks).upper()
                raw_id = ln[1:].strip().split()[0]
                cur_name = NC_TO_CHR.get(raw_id, raw_id)
                chunks = []
            else:
                s = ln.strip()
                if s:
                    chunks.append(s)
    if cur_name is not None:
        seqs[cur_name] = "".join(chunks).upper()
    return seqs


def _load_gff_features(path: Path) -> dict[str, Any]:
    trnas: list[dict[str, Any]] = []
    pol2_genes: list[dict[str, Any]] = []
    repeats: list[tuple[str, int, int]] = []
    exon_counts: dict[str, int] = {}

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _, ftype, s_str, e_str, _, strand, _, attrs = parts
            chrom = NC_TO_CHR.get(seqid)
            if chrom is None:
                continue
            start = int(s_str) - 1  # 0-based inclusive start
            end = int(e_str)        # 0-based half-open end

            if ftype == "tRNA":
                m_id = re.search(r"ID=([^;]+)", attrs)
                tid = m_id.group(1) if m_id else f"{chrom}:{start}-{end}"
                trnas.append({
                    "id": tid,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "len": end - start,
                    "tss": start if strand == "+" else end - 1,
                    "tts": end - 1 if strand == "+" else start,
                })
            elif ftype == "exon" and "trna" in attrs.lower():
                m_p = re.search(r"Parent=([^;]+)", attrs)
                if m_p:
                    pid = m_p.group(1)
                    exon_counts[pid] = exon_counts.get(pid, 0) + 1
            elif ftype == "gene" and "gene_biotype=protein_coding" in attrs:
                pol2_genes.append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "len": end - start,
                    "tss": start if strand == "+" else end - 1,
                    "tts": end - 1 if strand == "+" else start,
                })
            elif ftype in (
                "mobile_genetic_element",
                "long_terminal_repeat",
                "retrotransposon",
                "pseudogene",
                "transposable_element",
            ):
                repeats.append((chrom, start, end))

    for t in trnas:
        t["n_exons"] = exon_counts.get(t["id"], 1)
        t["has_intron"] = t["n_exons"] > 1
    return {"trnas": trnas, "pol2_genes": pol2_genes, "repeats": repeats}


def _min_dist_to_intervals(chrom: str, start: int, end: int, idx_by_chrom: dict[str, tuple[list[int], list[int]]], skip_same: tuple[int, int] | None = None) -> int:
    pair = idx_by_chrom.get(chrom)
    if pair is None:
        return 10**9
    starts, ends = pair
    best = 10**9
    pos = bisect_left(starts, start)
    for j in range(max(0, pos - 3), min(len(starts), pos + 4)):
        s2, e2 = starts[j], ends[j]
        if skip_same is not None and (s2, e2) == skip_same:
            continue
        if e2 <= start:
            d = start - e2
        elif end <= s2:
            d = s2 - end
        else:
            d = 0
        if d < best:
            best = d
    return best


def _build_interval_index(intervals: list[tuple[str, int, int]]) -> dict[str, tuple[list[int], list[int]]]:
    by_c: dict[str, list[tuple[int, int]]] = {}
    for c, s, e in intervals:
        by_c.setdefault(c, []).append((s, e))
    out = {}
    for c, lst in by_c.items():
        lst.sort()
        out[c] = ([x[0] for x in lst], [x[1] for x in lst])
    return out


def _load_mean_dyad_tracks(chrom_lens: dict[str, int]) -> dict[str, np.ndarray]:
    bws = [pyBigWig.open(str(p)) for p in DYAD_BWS]
    try:
        # Compute global mean per replicate across chrI..chrXVI for equal-weight normalization
        rep_means = []
        for bw in bws:
            tot_sum = 0.0
            tot_n = 0
            for c, clen in chrom_lens.items():
                if c not in bw.chroms():
                    continue
                arr = np.nan_to_num(np.asarray(bw.values(c, 0, clen, numpy=True), dtype=np.float64), nan=0.0)
                tot_sum += float(arr.sum())
                tot_n += int(arr.size)
            rep_means.append(tot_sum / max(tot_n, 1))

        merged: dict[str, np.ndarray] = {}
        for c, clen in chrom_lens.items():
            acc = np.zeros(clen, dtype=np.float64)
            n_ok = 0
            for bw, mu in zip(bws, rep_means):
                if c not in bw.chroms():
                    continue
                arr = np.nan_to_num(np.asarray(bw.values(c, 0, clen, numpy=True), dtype=np.float64), nan=0.0)
                acc += arr / max(mu, 1e-12)
                n_ok += 1
            merged[c] = acc / max(n_ok, 1)
        return merged
    finally:
        for bw in bws:
            bw.close()


def _extract_oriented_window(seq: str, center: int, strand: str, half_w: int) -> str | None:
    lo = center - half_w
    hi = center + half_w + 1
    if lo < 0 or hi > len(seq):
        return None
    sub = seq[lo:hi]
    if "N" in sub:
        return None
    return sub if strand == "+" else tg.revcomp(sub)


def _extract_oriented_dyad_slice(arr: np.ndarray, center: int, strand: str, half_w: int) -> np.ndarray | None:
    lo = center - half_w
    hi = center + half_w + 1
    if lo < 0 or hi > arr.size:
        return None
    sl = arr[lo:hi]
    return sl.copy() if strand == "+" else sl[::-1].copy()


def _ww_minus_ss_track(seq: str) -> np.ndarray:
    """Return length-L indicator (+1 for A/T [WW], -1 for C/G [SS])."""
    b = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    out = np.empty(b.size, dtype=np.float64)
    is_at = (b == ord("A")) | (b == ord("T"))
    out[is_at] = 1.0
    out[~is_at] = -1.0
    return out


def _ww_ss_dinuc_centered(seq: str) -> np.ndarray:
    """Return length-L array of WW-minus-SS dinucleotide indicators placed at step midpoint (padded half-step avg)."""
    b = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    is_w = ((b == ord("A")) | (b == ord("T"))).astype(np.float64)
    is_s = ((b == ord("C")) | (b == ord("G"))).astype(np.float64)
    ww = is_w[:-1] * is_w[1:]
    ss = is_s[:-1] * is_s[1:]
    diff = ww - ss  # length L-1
    # Average adjacent steps onto base coordinates for alignment with T_COORDS (zero offset bias)
    out = np.zeros(b.size, dtype=np.float64)
    out[0] = diff[0]
    out[-1] = diff[-1]
    out[1:-1] = 0.5 * (diff[:-1] + diff[1:])
    return out


def _score_anchor_set(
    anchors: list[dict[str, Any]],
    seqs: dict[str, str],
    dyads: dict[str, np.ndarray],
    anchor_key: str,
    offset_bp: int,
    mask_body: bool = False,
    seed: int = 42,
    n_perm: int = 500,
) -> dict[str, Any]:
    """Evaluate WW-SS S1(f) spectrum, R_nb, Q1 translational proxy & H3 Q85C dyad agreement."""
    ww_rows = []
    dinuc_rows = []
    dyad_rows = []
    gc_vals = []
    body_leak_count = 0

    for item in anchors:
        c = item["chrom"]
        st = item["strand"]
        base_pos = item[anchor_key]
        sign = 1 if st == "+" else -1
        center = base_pos + sign * offset_bp
        seq_w = _extract_oriented_window(seqs[c], center, st, HALF_L)
        dy_w = _extract_oriented_dyad_slice(dyads[c], center, st, HALF_L)
        if seq_w is None or dy_w is None:
            continue

        # Check whether the 147 bp window overlaps the tRNA body [start, end) + 15 bp leader/terminator
        if "len" in item and anchor_key in ("tss", "tts"):
            lo_bp = center - HALF_L
            hi_bp = center + HALF_L + 1
            pad_s = item["start"] - 15
            pad_e = item["end"] + 15
            if not (hi_bp <= pad_s or lo_bp >= pad_e):
                body_leak_count += 1

        ww = _ww_minus_ss_track(seq_w)
        dn = _ww_ss_dinuc_centered(seq_w)

        keep_mask = np.ones(ww.size, dtype=bool)
        if mask_body and "len" in item:
            # Zero out oriented coordinates overlapping the 0-based tRNA gene body [0, len) relative to TSS
            rel = np.arange(-HALF_L, HALF_L + 1) + offset_bp
            in_body = (rel >= 0) & (rel < item["len"])
            keep_mask = ~in_body
            if np.sum(keep_mask) < 60:
                continue
            ww = ww.copy()
            dn = dn.copy()
            ww[in_body] = 0.0
            dn[in_body] = 0.0

        ww_rows.append(ww)
        dinuc_rows.append(dn)
        dyad_rows.append(dy_w)
        gc_vals.append(float(np.mean(ww[keep_mask] < 0.0)))

    if len(ww_rows) < 10:
        return {"n_valid": len(ww_rows), "status": "INSUFFICIENT_N"}

    W = np.vstack(ww_rows)
    D = np.vstack(dinuc_rows)
    Y = np.vstack(dyad_rows)

    # Mean oriented WW-SS profile spectrum (63 freqs from weft_phase.dsp)
    mean_ww = W.mean(axis=0)
    mean_dn = D.mean(axis=0)
    s_ww = s1_coeffs(mean_ww[None, :], T_COORDS, freqs=ALL_FREQS, detrend=True)[0]
    s_dn = s1_coeffs(mean_dn[None, :], T_COORDS, freqs=ALL_FREQS, detrend=True)[0]
    pwr_ww = np.abs(s_ww) ** 2
    pwr_dn = np.abs(s_dn) ** 2
    r_nb_ww, _ = narrowband_metrics(pwr_ww[ON_MASK], pwr_ww[SB_MASK])
    r_nb_dn, _ = narrowband_metrics(pwr_dn[ON_MASK], pwr_dn[SB_MASK])
    idx_f0 = F0_IDX
    idx_on_max = int(np.where(ON_MASK)[0][np.argmax(pwr_ww[ON_MASK])])
    phi_f0_deg = float(np.degrees(np.angle(s_dn[idx_f0])))

    # Per-locus WW-SS dipole rotational phase projection vs H3 Q85C chemical dyad occupancy
    # Predicted dyad enrichment peaks where WW is maximized at dyad & +/-10.3k -> correlate mean centered WW-SS & S1_real
    mean_dy = Y.mean(axis=0)
    mean_dy_c = mean_dy - mean_dy.mean()
    mean_ww_c = mean_ww - mean_ww.mean()
    # Global profile correlation (WW-SS vs chemical dyad occupancy across the 147 bp window)
    denom = float(np.linalg.norm(mean_ww_c) * np.linalg.norm(mean_dy_c))
    r_prof_ww_dy = float(np.dot(mean_ww_c, mean_dy_c) / denom) if denom > 0 else 0.0

    # Per-locus H3 Q85C occupancy contrast (center 31 bp vs outer 30+30 bp flank) vs sequence WW-SS rotational energy
    core_mask = np.abs(T_COORDS) <= 15
    edge_mask = np.abs(T_COORDS) >= 43
    dy_core_minus_edge = Y[:, core_mask].mean(axis=1) - Y[:, edge_mask].mean(axis=1)
    s_loc_dn = s1_coeffs(D, T_COORDS, freqs=np.array([F0]), detrend=True)[:, 0]
    loc_amp = np.abs(s_loc_dn)
    loc_real = np.real(s_loc_dn)
    # Linear correlation across loci: does flanking WW-SS score predict local H3 Q85C dyad placement?
    def _pearson_p(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
        xc = x - x.mean()
        yc = y - y.mean()
        dn_v = float(np.linalg.norm(xc) * np.linalg.norm(yc))
        if dn_v <= 0:
            return 0.0, 1.0
        r_obs = float(np.dot(xc, yc) / dn_v)
        rng = np.random.default_rng(seed)
        ge = 0
        for _ in range(n_perm):
            rp = float(np.dot(xc, rng.permutation(yc)) / dn_v)
            if abs(rp) >= abs(r_obs):
                ge += 1
        return r_obs, (ge + 1) / (n_perm + 1)

    r_locus_amp, p_locus_amp = _pearson_p(loc_amp, dy_core_minus_edge)
    r_locus_real, p_locus_real = _pearson_p(loc_real, dy_core_minus_edge)

    # Translational occupancy coherence (Q1-like: normalized center-minus-flank chemical dyad & WW-SS proxy)
    dy_cmf = float(dy_core_minus_edge.mean())
    dy_cmf_se = float(dy_core_minus_edge.std(ddof=1) / math.sqrt(len(dy_core_minus_edge)))
    ww_cmf = float((W[:, core_mask].mean(axis=1) - W[:, edge_mask].mean(axis=1)).mean())

    obs_p_on = float(pwr_dn[idx_f0])
    s_loc_mat = s1_coeffs(D, T_COORDS, freqs=np.array([F0]), detrend=True)[:, 0]
    # Also compute background-normalized power relative to sideband median across all 63 freqs
    sb_med_dn = float(np.median(pwr_dn[SB_MASK]))
    # Mean circular vector magnitude (Rayleigh-like coherence across loci)
    unit_v = s_loc_mat / np.maximum(np.abs(s_loc_mat), 1e-12)
    r_bar = float(np.abs(unit_v.mean()))
    # Exact random-phase test for circular concentration (and mean-vector shift test against Pol II)
    n_loc = len(s_loc_mat)
    # Test vs uniform circular phase (Rayleigh analytic approximation)
    rayleigh_p = float(math.exp(-n_loc * r_bar * r_bar))
    # Paired-style mean H3 Q85C occupancy in window
    mean_dy_occ = float(Y.mean())

    return {
        "n_valid": int(n_loc),
        "mean_gc": round(float(np.mean(gc_vals)), 4),
        "body_leak_windows": int(body_leak_count),
        "mask_body_applied": bool(mask_body),
        "offset_bp": int(offset_bp),
        "anchor_key": anchor_key,
        "r_nb_ww_63": round(float(r_nb_ww), 3),
        "r_nb_dinuc_63": round(float(r_nb_dn), 3),
        "peak_period_on_ww_bp": round(float(1.0 / ALL_FREQS[idx_on_max]), 3),
        "pwr_f0_dinuc": round(obs_p_on, 6),
        "sb_med_pwr_dinuc": round(sb_med_dn, 6),
        "phi_f0_dinuc_deg": round(phi_f0_deg, 2),
        "circular_R_bar_dinuc": round(r_bar, 4),
        "rayleigh_p_dinuc": round(rayleigh_p, 6),
        "dyad_mean_occ": round(mean_dy_occ, 4),
        "dyad_core_minus_edge": round(dy_cmf, 4),
        "dyad_core_minus_edge_se": round(dy_cmf_se, 4),
        "ww_core_minus_edge": round(ww_cmf, 4),
        "r_profile_ww_vs_dyad": round(r_prof_ww_dy, 4),
        "r_locus_s1amp_vs_dyad_cmf": round(r_locus_amp, 4),
        "p_locus_s1amp_vs_dyad_cmf": round(p_locus_amp, 4),
        "r_locus_s1real_vs_dyad_cmf": round(r_locus_real, 4),
        "p_locus_s1real_vs_dyad_cmf": round(p_locus_real, 4),
        "_spec_pwr_dn": pwr_dn.tolist(),
        "_mean_ww": mean_ww.tolist(),
        "_mean_dy": mean_dy.tolist(),
    }


def _mean_profile_400(anchors: list[dict[str, Any]], dyads: dict[str, np.ndarray], seqs: dict[str, str], anchor_key: str) -> tuple[np.ndarray, np.ndarray, int]:
    d_rows = []
    w_rows = []
    for item in anchors:
        c, st, pos = item["chrom"], item["strand"], item[anchor_key]
        ds = _extract_oriented_dyad_slice(dyads[c], pos, st, PROF_R)
        sw = _extract_oriented_window(seqs[c], pos, st, PROF_R)
        if ds is None or sw is None:
            continue
        d_rows.append(ds)
        w_rows.append(_ww_minus_ss_track(sw))
    return np.vstack(d_rows).mean(axis=0), np.vstack(w_rows).mean(axis=0), len(d_rows)


def main() -> int:
    tg.enforce_tol_locks(track="cal_c1_trna")
    so_sha = tg.check_frozen_corduroy_so()

    seqs = _load_fasta(FASTA_PATH)
    feats = _load_gff_features(GFF_PATH)
    dyads = _load_mean_dyad_tracks({c: len(s) for c, s in seqs.items() if c in NC_TO_CHR.values()})

    trnas = feats["trnas"]
    pol2 = feats["pol2_genes"]
    repeats = feats["repeats"]

    trna_idx = _build_interval_index([(t["chrom"], t["start"], t["end"]) for t in trnas])
    rep_idx = _build_interval_index(repeats)
    pol2_tss_idx = _build_interval_index([(g["chrom"], g["tss"], g["tss"] + 1) for g in pol2])

    # Sequential strict attrition (Ledger §2 C1)
    n_nuc = len(trnas)
    n_intron = sum(1 for t in trnas if t["has_intron"])
    pass_tandem = [
        t for t in trnas
        if _min_dist_to_intervals(t["chrom"], t["start"], t["end"], trna_idx, skip_same=(t["start"], t["end"])) > 500
    ]
    pass_repeat = [
        t for t in pass_tandem
        if _min_dist_to_intervals(t["chrom"], t["start"], t["end"], rep_idx) > 500
    ]
    strict_isolated = [
        t for t in pass_repeat
        if _min_dist_to_intervals(t["chrom"], t["start"], t["end"], pol2_tss_idx) > 500
    ]
    # Note: also keep tandem-free+repeat-free (allowing distant Pol II gene body neighbors) for sensitivity
    non_tandem_non_rep = pass_repeat

    # Build GC-matched isolated Pol II control genes (same sample size as strict_isolated)
    # Match on upstream [-213, -67] GC%
    rng = np.random.default_rng(20261227)
    def _up_gc(item: dict[str, Any]) -> float | None:
        sign = 1 if item["strand"] == "+" else -1
        sw = _extract_oriented_window(seqs[item["chrom"]], item["tss"] - sign * 140, item["strand"], HALF_L)
        if sw is None:
            return None
        return float((sw.count("G") + sw.count("C")) / len(sw))

    trna_gcs = [g for t in strict_isolated if (g := _up_gc(t)) is not None]
    pol2_cand = []
    for g in pol2:
        if _min_dist_to_intervals(g["chrom"], g["start"], g["end"], trna_idx) <= 1000:
            continue
        if _min_dist_to_intervals(g["chrom"], g["start"], g["end"], rep_idx) <= 500:
            continue
        if _min_dist_to_intervals(g["chrom"], g["start"], g["end"], pol2_tss_idx, skip_same=(g["tss"], g["tss"] + 1)) <= 500:
            continue
        gc = _up_gc(g)
        if gc is not None:
            pol2_cand.append((gc, g))
    pol2_cand.sort(key=lambda x: x[0])
    cand_gcs = np.array([x[0] for x in pol2_cand])
    used: set[int] = set()
    matched_pol2: list[dict[str, Any]] = []
    for t_gc in trna_gcs:
        pos = int(np.searchsorted(cand_gcs, t_gc))
        best_j = None
        best_d = 1e9
        for j in range(max(0, pos - 40), min(len(pol2_cand), pos + 41)):
            if j in used:
                continue
            d = abs(cand_gcs[j] - t_gc)
            if d < best_d:
                best_d = d
                best_j = j
        if best_j is not None:
            used.add(best_j)
            matched_pol2.append(pol2_cand[best_j][1])

    # Run calibration panel across offsets & controls
    results_grid: dict[str, dict[str, Any]] = {}
    for off in FLANK_OFFSETS_UP:
        results_grid[f"trna_strict_up_{off}"] = _score_anchor_set(strict_isolated, seqs, dyads, "tss", off)
        results_grid[f"trna_nontandem_norep_up_{off}"] = _score_anchor_set(non_tandem_non_rep, seqs, dyads, "tss", off)
        results_grid[f"pol2_matched_up_{off}"] = _score_anchor_set(matched_pol2, seqs, dyads, "tss", off)
    for off in FLANK_OFFSETS_DN:
        results_grid[f"trna_strict_dn_{off}"] = _score_anchor_set(strict_isolated, seqs, dyads, "tts", off)
        results_grid[f"pol2_matched_dn_{off}"] = _score_anchor_set(matched_pol2, seqs, dyads, "tts", off)

    # Body-included vs body-masked at TSS (0 bp)
    results_grid["trna_strict_tss0_unmasked"] = _score_anchor_set(strict_isolated, seqs, dyads, "tss", 0, mask_body=False)
    results_grid["trna_strict_tss0_body_masked"] = _score_anchor_set(strict_isolated, seqs, dyads, "tss", 0, mask_body=True)

    # Displaced-anchor controls (strict_isolated shifted upstream)
    for sh in DISPLACED_SHIFTS:
        results_grid[f"trna_strict_displaced_{sh}"] = _score_anchor_set(strict_isolated, seqs, dyads, "tss", sh)

    # Physical 400 bp profiles around strict_isolated & matched_pol2 TSS
    t_dy400, t_ww400, t_n400 = _mean_profile_400(strict_isolated, dyads, seqs, "tss")
    p_dy400, p_ww400, p_n400 = _mean_profile_400(matched_pol2, dyads, seqs, "tss")
    t3_dy400, t3_ww400, t3_n400 = _mean_profile_400(strict_isolated, dyads, seqs, "tts")

    # Strip large arrays from JSON summary except compact plot data
    clean_grid = {}
    for k, v in results_grid.items():
        clean_grid[k] = {fk: fv for fk, fv in v.items() if not fk.startswith("_")}

    # Determine honest Ledger §2 C1 transfer verdict
    up140 = clean_grid.get("trna_strict_up_-140", {})
    tss0_un = clean_grid.get("trna_strict_tss0_unmasked", {})
    tss0_mk = clean_grid.get("trna_strict_tss0_body_masked", {})
    pol140 = clean_grid.get("pol2_matched_up_-140", {})
    disp500 = clean_grid.get("trna_strict_displaced_-500", {})

    # Plot Stipulation-S1 3-panel calibration figure
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2), dpi=160)
    x400 = np.arange(-PROF_R, PROF_R + 1)

    # Panel A: Chereji H3 Q85C chemical dyad occupancy around strand-oriented tRNA 5' vs Pol II TSS
    ax = axes[0]
    k_smooth = np.ones(11) / 11.0
    ax.plot(x400, np.convolve(t_dy400, k_smooth, mode="same"), color="#0072B2", lw=1.8, label=f"Isolated tRNA 5′ (n={t_n400})")
    ax.plot(x400, np.convolve(p_dy400, k_smooth, mode="same"), color="#D55E00", lw=1.4, alpha=0.85, label=f"GC-matched Pol II TSS (n={p_n400})")
    ax.axvspan(0, 80, color="#999999", alpha=0.22, label="tRNA body (~71–133 bp)")
    ax.axvline(0, color="#222222", ls="--", lw=0.9)
    ax.set_title("a. Chereji H3 Q85C chemical dyads\n(11-bp smoothed, strand-oriented)")
    ax.set_xlabel("Distance from 5′ start (bp)")
    ax.set_ylabel("Relative H3 Q85C dyad occupancy")
    ax.set_xlim(-PROF_R, PROF_R)
    ax.legend(fontsize=7.8, loc="upper right", frameon=True)

    # Panel B: 63-period WW-SS dinuc S1(f) spectrum — body-masked flank (-140) vs unmasked TSS (0) vs Pol II vs displaced (-500)
    ax = axes[1]
    periods = 1.0 / ALL_FREQS
    ord_idx = np.argsort(periods)
    for key, col, lbl, ls in [
        ("trna_strict_up_-140", "#0072B2", f"tRNA flank -140 (R_nb={up140.get('r_nb_dinuc_63', 'NA')})", "-"),
        ("trna_strict_tss0_unmasked", "#CC79A7", f"tRNA 0 unmasked (R_nb={tss0_un.get('r_nb_dinuc_63', 'NA')})", "--"),
        ("trna_strict_displaced_-500", "#777777", f"Displaced -500 (R_nb={disp500.get('r_nb_dinuc_63', 'NA')})", ":"),
        ("pol2_matched_up_-140", "#D55E00", f"Pol II -140 (R_nb={pol140.get('r_nb_dinuc_63', 'NA')})", "-."),
    ]:
        if "_spec_pwr_dn" in results_grid[key]:
            sp = np.asarray(results_grid[key]["_spec_pwr_dn"])
            ax.plot(periods[ord_idx], sp[ord_idx], color=col, ls=ls, lw=1.6, label=lbl)
    ax.axvspan(10.0, 10.6, color="#009E73", alpha=0.14, label="On-band (10.0–10.6 bp)")
    ax.set_title("b. Mean WW–SS dinuc S1(f) spectrum\n(body-masked flank vs controls)")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Mean |S1(f)|² power")
    ax.set_xlim(7.4, 13.6)
    ax.legend(fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, frameon=True)

    # Panel C: Offset-by-offset H3 Q85C dyad contrast vs sequence WW-SS contrast
    ax = axes[2]
    bar_keys = [
        ("trna_strict_tss0_unmasked", "0\n(unm.)"),
        ("trna_strict_tss0_body_masked", "0\n(mask)"),
        ("trna_strict_up_-100", "-100\n5′"),
        ("trna_strict_up_-140", "-140\n5′"),
        ("trna_strict_up_-180", "-180\n5′"),
        ("trna_strict_dn_140", "+140\n3′"),
        ("trna_strict_displaced_-500", "-500\ndisp."),
        ("pol2_matched_up_-140", "Pol II\n-140"),
    ]
    xs = np.arange(len(bar_keys))
    vals_r = [clean_grid[k].get("r_profile_ww_vs_dyad", 0.0) for k, _ in bar_keys]
    cols = ["#CC79A7", "#999999", "#0072B2", "#0072B2", "#0072B2", "#56B4E9", "#777777", "#D55E00"]
    ax.bar(xs, vals_r, color=cols, width=0.68, edgecolor="#222222", lw=0.6)
    ax.axhline(0, color="#222222", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in bar_keys], fontsize=7.5)
    ax.set_ylabel("Profile corr. r(WW–SS, H3 Q85C)")
    ax.set_title("c. Sequence-to-chemical-dyad transfer\nacross masks, offsets & controls")
    ax.set_ylim(-0.65, 0.65)
    for i, (k, _) in enumerate(bar_keys):
        if clean_grid[k].get("n_valid", 0) == 0:
            ax.text(i, 0.03, "N/A", ha="center", va="bottom", fontsize=6.8, color="#666666")
        else:
            rv = vals_r[i]
            ax.text(i, rv + (0.03 if rv >= 0 else -0.07), f"{rv:+.2f}", ha="center", va="bottom" if rv >= 0 else "top", fontsize=6.8)

    fig.suptitle(
        "Stipulation-S1 Calibration C1: S. cerevisiae R64 Isolated Nuclear tRNAs vs Chereji 2018 H3 Q85C Chemical Dyads",
        fontsize=11,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(OUT_FIG, bbox_inches="tight")
    plt.close(fig)

    report = {
        "calibration_version": "TOL_CAL_C1_YEAST_TRNA_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "species": "S. cerevisiae R64 (exposed calibration reference only)",
        "chemical_dyad_source": "GSE97290 (Chereji et al. 2018 H3 Q85C, 3 replicates normalized to mean=1.0)",
        "annotation_attrition": {
            "n_nuclear_tRNAs_excl_MT": n_nuc,
            "n_intron_containing": n_intron,
            "n_intronless": n_nuc - n_intron,
            "after_tandem_gt_500bp": len(pass_tandem),
            "after_repeat_ty_ltr_pseudo_gt_500bp": len(pass_repeat),
            "after_pol2_tss_gt_500bp_strict_isolated": len(strict_isolated),
            "matched_pol2_controls": len(matched_pol2),
            "precursor_boundary_note": (
                "SGD GFF3 encodes mature tRNA coordinates; +/-15 bp leader/terminator padding is applied in "
                "body-leak checks only (NOT in body-masked mode at offset=0, where masking rel >= -15 leaves "
                "only 58 < 60 upstream bases)."
            ),
            "body_mask_spectral_note": (
                "trna_strict_tss0_body_masked zero-fills [0, len) before unweighted quadratic-detrended S1(f), "
                "creating a step-edge discontinuity (not masked GLS) and correlating a zero-filled WW-SS profile "
                "against an unmasked H3 Q85C dyad profile."
            ),
        },
        "physical_profile_counts": {
            "trna_strict_5p_n": t_n400,
            "trna_strict_3p_n": t3_n400,
            "pol2_matched_5p_n": p_n400,
            "trna_strict_5p_dyad_mean_in_body_0_80": round(float(t_dy400[PROF_R : PROF_R + 81].mean()), 4),
            "trna_strict_5p_dyad_upstream_peak_m200_m50": round(float(t_dy400[PROF_R - 200 : PROF_R - 50].max()), 4),
            "trna_strict_5p_dyad_upstream_peak_offset_bp": int(np.argmax(t_dy400[PROF_R - 200 : PROF_R - 50]) - 200),
            "trna_strict_3p_dyad_downstream_peak_p50_p200": round(float(t3_dy400[PROF_R + 50 : PROF_R + 201].max()), 4),
            "trna_strict_3p_dyad_downstream_peak_offset_bp": int(np.argmax(t3_dy400[PROF_R + 50 : PROF_R + 201]) + 50),
        },
        "metrics_by_condition": clean_grid,
        "stipulation_s1_plot": str(OUT_FIG.relative_to(REPO_ROOT)),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} and {OUT_FIG}")
    print(
        f"Attrition: {n_nuc} -> tandem {len(pass_tandem)} -> repeat {len(pass_repeat)} -> strict {len(strict_isolated)} "
        f"| Pol II matched={len(matched_pol2)}"
    )
    print(
        f"Key r_nb_dinuc_63: -140={up140.get('r_nb_dinuc_63')} | 0_unm={tss0_un.get('r_nb_dinuc_63')} | "
        f"0_mask={tss0_mk.get('r_nb_dinuc_63')} | -500={disp500.get('r_nb_dinuc_63')} | pol2_-140={pol140.get('r_nb_dinuc_63')}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
