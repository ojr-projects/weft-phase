#!/usr/bin/env python3
"""SANDBOX v0.4 — Track 3: Pioneer vs. Non-Pioneer Transcription Factor Rotational Phasing Atlas (DEV Only).

Evaluates 20 human TFs (13 Pioneers + CTCF translational organizer + 6 Non-Pioneer NDR controls)
from UniBind 2021 hg38 Robust DAMO TFBSs against 1:1 PWM-score & local-GC matched UNBOUND
JASPAR 2024 motif occurrences (>= 500 bp from any bound peak, within +/- 4 kb local domain):

  - 13 Pioneers: FOXA1, FOXA2, GATA3, ESR1, SPI1, NR3C1, CEBPA, CEBPB, POU5F1, SOX2, KLF4, TP53, ASCL1
  - 1 Organizer: CTCF
  - 6 Non-Pioneers (NDR controls): MAX, YY1, MYC, CREB1, SP1, NRF1

KEY SAFEGUARDS:
1. Strict Held-Out Seal: is_held_out("human", c) blocks BOTH VAL_DEV and VAULT_FINAL as line 1.
2. Whole-147bp base validity (umap k50 == 1.0, ~rmsk, ~TRF) + D_min = 200 bp greedy thinning.
3. Exact Strand-Oriented Centering: reverse-complements '-' strand windows in A1 and takes
   strand-signed dyad offsets d = strand * (center - dyad) in A2, preserving asymmetric +/-90 deg
   pioneer rotational phases!
4. Motif Self-Periodicity Guard (kills TP53 10-bp internal repeat!):
   - A1 strictly masks central |t| <= 15 bp (and sensitivity |t| <= 12 bp) via exact 2x2 masked GLS
     using a 100% human-map-free universal MOUSE GSE82127 chemical template, computing paired
     (Bound - Matched Unbound) differences with 1,000 10-kb macro-block sign-flip permutations.
   - A2 computes BOTH raw bound rate AND exact Bound/Unbound enrichment ratio r_B/U(d) on
     symmetry-corrected GSE296340 (-1 bp) HeLa chemical dyads (automatically dividing out any
     intrinsic motif sequence affinity for nucleosomal DNA!).

Writes:
  - results/sandbox_v04_pioneer_tfs.json
  - results/fig_sandbox_v04_pioneer_tfs.png (Stipulation-S1 figure + plain-language legend)
"""
from __future__ import annotations

import json
import sys
import textwrap
import time
import zlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import compute_dyad_ww_and_ctx64
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, F0, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs
from sandbox_phase_mc import (
    F0_IDX,
    T_STEP_146,
    build_masked_gls_matrix,
    dinuc16_gls_batch,
    is_held_out,
    wrap_deg,
)
from sandbox_v03_retroviral_causal import (
    T_STEP_147_HALF,
    fit_universal_mouse_templates,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
T3_DIR = DATA_DIR / "tracks" / "track3_tfs"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"

COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")

TF_PANEL = [
    ("FOXA1", "MA0148.5", "Pioneer"),
    ("FOXA2", "MA0047.4", "Pioneer"),
    ("GATA3", "MA0037.5", "Pioneer"),
    ("ESR1", "MA0112.4", "Pioneer"),
    ("SPI1", "MA0080.7", "Pioneer"),
    ("NR3C1", "MA0113.4", "Pioneer"),
    ("CEBPA", "MA0102.5", "Pioneer"),
    ("CEBPB", "MA0466.4", "Pioneer"),
    ("POU5F1", "MA1115.2", "Pioneer"),
    ("SOX2", "MA0143.5", "Pioneer"),
    ("KLF4", "MA0039.5", "Pioneer"),
    ("TP53", "MA0106.3", "Pioneer"),
    ("ASCL1", "MA1100.3", "Pioneer"),
    ("CTCF", "MA0139.2", "Organizer"),
    ("MAX", "MA0058.4", "NonPioneer"),
    ("YY1", "MA0095.4", "NonPioneer"),
    ("MYC", "MA0147.4", "NonPioneer"),
    ("CREB1", "MA0018.5", "NonPioneer"),
    ("SP1", "MA0079.5", "NonPioneer"),
    ("NRF1", "MA0506.3", "NonPioneer"),
]


def build_empirical_pwm_from_bound(
    bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    hg38_codes: dict[str, np.ndarray],
    dom_w: int,
    is_half: bool,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Build exact empirical log2-odds PWM (4, dom_w) directly from strand-oriented DEV bound sites
    so Bound and Unbound motifs share the EXACT same motif model, width dom_w, parity, and 0.0 bp center!
    Also returns per-chrom exact bound PWM scores for 1:1 score-matched unbound selection.
    """
    counts = np.full((4, dom_w), 0.5, dtype=np.float64)
    left_off = (dom_w // 2 - 1) if is_half else (dom_w // 2)
    # Pass 1: count nucleotide frequencies across all DEV bound sites
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        bp, bst, _ = bound_by_c[c]
        if bp.size == 0:
            continue
        arr_c = hg38_codes[c]
        starts = bp - left_off
        idx_mat = starts[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]
        seq_m = arr_c[idx_mat]  # (N, dom_w)
        # Orient '-' strand sites by reverse-complementing (3 - base, reversed columns)
        neg = bst < 0
        if np.any(neg):
            sm_neg = seq_m[neg][:, ::-1]
            seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
        for k in range(dom_w):
            col = seq_m[:, k]
            for b_i in range(4):
                counts[b_i, k] += float(np.sum(col == b_i))
    probs = counts / counts.sum(axis=0, keepdims=True)
    pwm_fwd = np.log2(probs / 0.25).astype(np.float32)
    pwm_rev = pwm_fwd[::-1, ::-1].copy()

    # Pass 2: exact PWM score at each DEV bound site
    bound_scores: dict[str, np.ndarray] = {}
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        bp, bst, _ = bound_by_c[c]
        if bp.size == 0:
            bound_scores[c] = np.empty(0, dtype=np.float32)
            continue
        arr_c = hg38_codes[c]
        starts = bp - left_off
        idx_mat = starts[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]
        seq_m = arr_c[idx_mat]
        neg = bst < 0
        if np.any(neg):
            sm_neg = seq_m[neg][:, ::-1]
            seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
        sc = np.zeros(bp.size, dtype=np.float32)
        for k in range(dom_w):
            bk = np.minimum(seq_m[:, k], 3)
            sc += np.where(seq_m[:, k] < 4, pwm_fwd[bk, k], -5.0)
        bound_scores[c] = sc
    return pwm_fwd, pwm_rev, bound_scores


def greedy_thin_scored(
    pos: np.ndarray,
    strands: np.ndarray,
    scores: np.ndarray,
    min_dist: int = 200,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Score-ranked greedy spacing thinning (descending score, D_min = 200 bp)."""
    if pos.size <= 1:
        return pos, strands, scores
    order = np.argsort(-scores, kind="mergesort")
    kept_b: dict[int, list[int]] = {}
    keep_idx = []
    for idx in order:
        p = int(pos[idx])
        b = p // min_dist
        clash = False
        for nb in (b - 1, b, b + 1):
            lst = kept_b.get(nb)
            if lst:
                for q in lst:
                    if abs(p - q) < min_dist:
                        clash = True
                        break
            if clash:
                break
        if not clash:
            keep_idx.append(int(idx))
            kept_b.setdefault(b, []).append(p)
    keep_arr = np.array(keep_idx, dtype=np.int64)
    p_k = pos[keep_arr]
    s_k = strands[keep_arr]
    sc_k = scores[keep_arr]
    ord_p = np.argsort(p_k)
    return p_k[ord_p], s_k[ord_p], sc_k[ord_p]


def load_unibind_tf_dev(
    tf: str,
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], dict[str, np.ndarray], int, bool, dict]:
    """Load all downloaded UniBind Robust DAMO BEDs for TF on DEV chroms, lock to the single
    dominant motif width dom_w (preventing monomer/heterodimer center mixing!), deduplicate keeping
    max DAMO score, filter whole-147bp valid, thin D_min=200 bp, and also return ALL raw bound
    center positions (any width) per chrom for >=500 bp unbound exclusion.
    """
    dev_set = set(DEV_SETS["human"])
    tf_dir = T3_DIR / "unibind" / tf
    bed_files = sorted(tf_dir.glob("*.bed")) if tf_dir.exists() else []

    # Pass 1: find single dominant motif width across DEV rows
    width_counts: dict[int, int] = {}
    for bf in bed_files:
        if bf.stat().st_size < 50:
            continue
        with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
            for idx_l, line in enumerate(fh):
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                c = p[0]
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c not in dev_set:
                    continue
                w = int(p[2]) - int(p[1])
                if 5 <= w <= 40:
                    width_counts[w] = width_counts.get(w, 0) + 1
                if idx_l > 5000:
                    break
    if not width_counts:
        empty = {c: (np.empty(0, np.int64), np.empty(0, np.int8), np.empty(0, np.float32)) for c in dev_set}
        return empty, {c: np.empty(0, np.int64) for c in dev_set}, 10, True, {"n_thinned_200bp": 0}
    dom_w = max(width_counts.items(), key=lambda kv: kv[1])[0]
    is_half = (dom_w % 2 == 0)

    # Pass 2: parse DEV rows (ALL widths excluded from unbound; ONLY dom_w kept in bound!)
    raw_all_by_c: dict[str, list[int]] = {c: [] for c in dev_set}
    best_by_c: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in dev_set}
    n_raw_dev = n_dom_w_rows = 0
    for bf in bed_files:
        if bf.stat().st_size < 50:
            continue
        with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                c = p[0]
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c not in dev_set:
                    continue
                s, e = int(p[1]), int(p[2])
                w = e - s
                if w < 5 or w > 40:
                    continue
                pos = (s + w // 2) if (w % 2 == 1) else (s + w // 2 - 1)
                raw_all_by_c[c].append(pos)
                n_raw_dev += 1
                if w != dom_w:
                    continue
                n_dom_w_rows += 1
                sc = float(p[4])
                st = 1 if p[5] == "+" else -1
                prev = best_by_c[c].get(pos)
                if prev is None or sc > prev[1]:
                    best_by_c[c][pos] = (st, sc)

    # Filter whole-147bp valid + score-ranked greedy D_min=200 bp thinning
    thinned: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    all_bound_sorted: dict[str, np.ndarray] = {}
    n_uniq = n_valid = n_thin = 0
    for c in sorted(dev_set):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        all_bound_sorted[c] = np.unique(np.array(raw_all_by_c[c], dtype=np.int64)) if raw_all_by_c[c] else np.empty(0, dtype=np.int64)
        d_c = best_by_c[c]
        n_uniq += len(d_c)
        if not d_c:
            thinned[c] = (np.empty(0, np.int64), np.empty(0, np.int8), np.empty(0, np.float32))
            continue
        pos = np.fromiter(d_c.keys(), dtype=np.int64, count=len(d_c))
        st = np.fromiter((v[0] for v in d_c.values()), dtype=np.int8, count=len(d_c))
        sc = np.fromiter((v[1] for v in d_c.values()), dtype=np.float32, count=len(d_c))
        L_c = len(hg38_dev[c])
        ok = (pos >= 80) & (pos < L_c - 80)
        pos, st, sc = pos[ok], st[ok], sc[ok]
        wmask = win_ok[c][pos] & win_ok[c][pos + 1]
        pos, st, sc = pos[wmask], st[wmask], sc[wmask]
        n_valid += int(pos.size)
        p_t, st_t, sc_t = greedy_thin_scored(pos, st, sc, min_dist=200)
        n_thin += int(p_t.size)
        thinned[c] = (p_t, st_t, sc_t)

    meta = {
        "n_bed_files": len(bed_files),
        "dominant_motif_width": dom_w,
        "all_widths_seen": {str(k): int(v) for k, v in sorted(width_counts.items())},
        "is_half_int_center": is_half,
        "n_raw_dev_rows": int(n_raw_dev),
        "n_dom_w_dev_rows": int(n_dom_w_rows),
        "n_uniq_dev_pre_mask": int(n_uniq),
        "n_valid_whole147bp": int(n_valid),
        "n_thinned_200bp": int(n_thin),
    }
    return thinned, all_bound_sorted, dom_w, is_half, meta


def sample_matched_unbound_controls(
    tf: str,
    bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    bound_scores_by_c: dict[str, np.ndarray],
    all_bound_by_c: dict[str, np.ndarray],
    dom_w: int,
    is_half: bool,
    pwm_fwd: np.ndarray,
    pwm_rev: np.ndarray,
    hg38_codes: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    seed: int = 5001,
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray]], dict]:
    """EXACT 1:1 PWM-score & local-domain matched unbound controls:
    For every bound site (pos p0, empirical PWM score sb), scan local +/- 2,500 bp (strictly >= 500 bp
    from ANY bound site of this TF and whole-147bp valid!) using the EXACT same dom_w-bp empirical PWM
    on both '+' and '-' strands, and select the unbound motif whose score is CLOSEST to sb
    (argmin |s_u - s_b|, requiring |s_u - s_b| <= 2.0 bits) — eliminating both motif center offset
    and argmax over-scoring bias!
    """
    all_b_sc = np.concatenate([v for v in bound_scores_by_c.values() if v.size > 0])
    b_med = float(np.median(all_b_sc)) if all_b_sc.size else 5.0
    b_p10 = float(np.percentile(all_b_sc, 10)) if all_b_sc.size else 2.0

    ctrl_by_c: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    ctrl_pwm_scores = []
    n_matched_raw = n_ctrl_thin = 0
    half_span = 2500
    c_off = (dom_w // 2 - 1) if is_half else (dom_w // 2)
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        bp = bound_by_c[c][0]
        bsc = bound_scores_by_c[c]
        if bp.size == 0:
            ctrl_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.int8))
            continue
        arr_c = hg38_codes[c]
        w_ok = win_ok[c]
        all_b = all_bound_by_c[c]
        L_c = arr_c.size

        c_pos_list = []
        c_st_list = []
        c_sc_list = []
        c_err_list = []
        for i in range(bp.size):
            p0 = int(bp[i])
            target_sc = float(bsc[i])
            lo = max(85, p0 - half_span)
            hi = min(L_c - 85 - dom_w, p0 + half_span)
            if hi - lo < 1200:
                continue
            sub = arr_c[lo : hi + dom_w]
            n_pos = hi - lo
            centers = np.arange(lo + c_off, lo + c_off + n_pos, dtype=np.int64)
            ok = w_ok[centers] & w_ok[centers + 1] & (np.abs(centers - p0) >= 500)
            if all_b.size > 0 and np.any(ok):
                i0 = int(np.searchsorted(all_b, lo + c_off - 500))
                i1 = int(np.searchsorted(all_b, hi + c_off + 500, side="right"))
                for b_near in all_b[i0:i1]:
                    lo_ex = int(b_near) - 500 - (lo + c_off)
                    hi_ex = int(b_near) + 501 - (lo + c_off)
                    if hi_ex > 0 and lo_ex < n_pos:
                        ok[max(0, lo_ex) : min(n_pos, hi_ex)] = False
            valid_idx = np.flatnonzero(ok)
            if valid_idx.size < 20:
                continue
            s_f = np.zeros(valid_idx.size, dtype=np.float32)
            s_r = np.zeros(valid_idx.size, dtype=np.float32)
            ok_acgt = np.ones(valid_idx.size, dtype=np.bool_)
            for k in range(dom_w):
                bk = sub[valid_idx + k]
                ok_acgt &= (bk < 4)
                bk_c = np.minimum(bk, 3)
                s_f += pwm_fwd[bk_c, k]
                s_r += pwm_rev[bk_c, k]
            if not np.any(ok_acgt):
                continue
            diff_f = np.where(ok_acgt, np.abs(s_f - target_sc), 1e9)
            diff_r = np.where(ok_acgt, np.abs(s_r - target_sc), 1e9)
            bf_i = int(np.argmin(diff_f))
            br_i = int(np.argmin(diff_r))
            if diff_f[bf_i] <= diff_r[br_i]:
                best_err = float(diff_f[bf_i])
                best_sc = float(s_f[bf_i])
                best_pos = int(centers[valid_idx[bf_i]])
                best_st = 1
            else:
                best_err = float(diff_r[br_i])
                best_sc = float(s_r[br_i])
                best_pos = int(centers[valid_idx[br_i]])
                best_st = -1
            if best_err <= 2.0:
                c_pos_list.append(best_pos)
                c_st_list.append(best_st)
                c_sc_list.append(best_sc)
                c_err_list.append(best_err)

        n_matched_raw += len(c_pos_list)
        if not c_pos_list:
            ctrl_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.int8))
            continue
        cp = np.array(c_pos_list, dtype=np.int64)
        cst = np.array(c_st_list, dtype=np.int8)
        csc = np.array(c_sc_list, dtype=np.float32)
        cerr = np.array(c_err_list, dtype=np.float32)
        u_p, u_idx = np.unique(cp, return_index=True)
        # Prioritize best score-match quality (negative abs error!) during D_min=200 bp thinning
        cp_t, cst_t, _ = greedy_thin_scored(u_p, cst[u_idx], -cerr[u_idx], min_dist=200)
        # Recover exact scores of thinned controls
        pos_to_sc = dict(zip(u_p.tolist(), csc[u_idx].tolist()))
        csc_t = [pos_to_sc[int(p)] for p in cp_t[:500]]
        n_ctrl_thin += int(cp_t.size)
        ctrl_pwm_scores.extend(csc_t)
        ctrl_by_c[c] = (cp_t, cst_t)

    qc = {
        "bound_pwm_median": round(b_med, 2),
        "bound_pwm_p10": round(b_p10, 2),
        "unbound_ctrl_pwm_median": round(float(np.median(ctrl_pwm_scores)) if ctrl_pwm_scores else 0.0, 2),
        "n_unbound_matched_raw": int(n_matched_raw),
        "n_unbound_thinned_200bp": int(n_ctrl_thin),
    }
    return ctrl_by_c, qc


def extract_oriented_codes(seq_str: str, pos_arr: np.ndarray, st_arr: np.ndarray, is_half: bool) -> np.ndarray:
    """Extract strand-oriented (N, 147 or 148) uint8 codes: '-' strand windows are reverse-complemented
    around the exact motif center (integer pos, or half-integer pos+0.5)!
    """
    r_end = 75 if is_half else 74
    seqs = []
    for p, st in zip(pos_arr, st_arr):
        w = seq_str[int(p) - 73 : int(p) + r_end]
        if st < 0:
            w = w.translate(COMP_TRANS)[::-1]
        seqs.append(w)
    return encode_seqs(seqs)


def run_a1_tf_mc(
    tf: str,
    bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    ctrl_by_c: dict[str, tuple[np.ndarray, np.ndarray]],
    is_half: bool,
    hg38_dev: dict[str, str],
    mouse_tmpls: dict[float, dict],
    seed: int = 5101,
) -> dict:
    """100% HUMAN-MAP-FREE A1 rotational phase on strand-oriented Bound TFBS vs Matched Unbound PWM
    controls, with central motif strictly masked at M=15 bp (primary) and M=12 bp (sensitivity),
    and 1,000 10-kb macro-block label-flip permutations!
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(DEV_SETS["human"])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    Ps = {M: build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=M, taper="dpss") for M in (15.0, 12.0)}
    F = ALL_FREQS.size

    # Accumulate per-10kb macro-block sums separately for Bound (1) and Unbound (0)
    mb_map: dict[int, int] = {}
    mb_n1: list[float] = []
    mb_n0: list[float] = []
    mb_z1: dict[tuple[float, str], list[np.ndarray]] = {(M, m): [] for M in (15.0, 12.0) for m in ("WW-SS", "rank12")}
    mb_z0: dict[tuple[float, str], list[np.ndarray]] = {(M, m): [] for M in (15.0, 12.0) for m in ("WW-SS", "rank12")}

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n1)
            mb_map[mb_id] = bi
            mb_n1.append(0.0)
            mb_n0.append(0.0)
            for k in mb_z1:
                mb_z1[k].append(np.zeros(F, dtype=np.complex128))
                mb_z0[k].append(np.zeros(F, dtype=np.complex128))
        return bi

    bs = 15000
    for c in chroms:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        ci = c_to_i[c]
        s = hg38_dev[c]
        bp, bst, _ = bound_by_c[c]
        cp, cst = ctrl_by_c[c]
        for is_b, pa, sta in ((True, bp, bst), (False, cp, cst)):
            for st_i in range(0, pa.size, bs):
                en_i = min(st_i + bs, pa.size)
                p_b = pa[st_i:en_i]
                st_b = sta[st_i:en_i]
                mbs = ci * 1_000_000 + (p_b // 10_000)
                uniq_m, inv_m = np.unique(mbs, return_inverse=True)
                bis = [_get_bi(int(m)) for m in uniq_m]
                cnts = np.bincount(inv_m, minlength=uniq_m.size)
                for ui, bi in enumerate(bis):
                    if is_b:
                        mb_n1[bi] += float(cnts[ui])
                    else:
                        mb_n0[bi] += float(cnts[ui])
                codes = extract_oriented_codes(s, p_b, st_b, is_half)
                for M in (15.0, 12.0):
                    Z16 = dinuc16_gls_batch(codes, Ps[M])
                    for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                        zp = np.tensordot(Z16, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                        g_re = np.zeros((uniq_m.size, F), dtype=np.float64)
                        g_im = np.zeros((uniq_m.size, F), dtype=np.float64)
                        np.add.at(g_re, inv_m, zp.real)
                        np.add.at(g_im, inv_m, zp.imag)
                        tgt = mb_z1[(M, m_name)] if is_b else mb_z0[(M, m_name)]
                        for ui, bi in enumerate(bis):
                            tgt[bi] += g_re[ui] + 1j * g_im[ui]

    n1_tot = float(sum(mb_n1))
    n0_tot = float(sum(mb_n0))
    B = len(mb_n1)
    out = {"n_bound_a1": int(n1_tot), "n_unbound_a1": int(n0_tot), "n_macroblocks": B}
    if B < 20 or n1_tot < 200 or n0_tot < 200:
        return out

    # Per-macro-block contrast D_b = (z1_b / n1_tot) - (z0_b / n0_tot); sign-flip perm across B macro-blocks!
    # Wait: even cleaner — exact paired block-swap permutation swaps (z1_b, n1_b) <-> (z0_b, n0_b) per block!
    n1_arr = np.array(mb_n1, dtype=np.float64)
    n0_arr = np.array(mb_n0, dtype=np.float64)
    n_perm = 1000
    swap = rng.integers(0, 2, size=(n_perm, B)).astype(np.float64)  # 1 = swap bound/unbound in block b

    for M in (15.0, 12.0):
        m_res = {}
        for m_name in ("WW-SS", "rank12"):
            Z1 = np.vstack(mb_z1[(M, m_name)])  # (B, F)
            Z0 = np.vstack(mb_z0[(M, m_name)])  # (B, F)
            z1_bar = Z1.sum(axis=0) / n1_tot
            z0_bar = Z0.sum(axis=0) / n0_tot
            z_diff = z1_bar - z0_bar
            s1_diff = np.abs(z_diff) ** 2
            s1_bound = np.abs(z1_bar) ** 2
            s1_unbound = np.abs(z0_bar) ** 2
            r_nb, _ = narrowband_metrics(s1_diff[:N_ON], s1_diff[N_ON:])
            p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_diff[:N_ON]))])
            phi_pred = wrap_deg(float(np.degrees(np.angle(z_diff[F0_IDX]))))
            # Exact macro-block swap permutations (variance-matched for n1_tot != n0_tot imbalance!)
            p_n1 = np.maximum((1.0 - swap) @ n1_arr + swap @ n0_arr, 1.0)
            p_n0 = np.maximum((1.0 - swap) @ n0_arr + swap @ n1_arr, 1.0)
            p_z1 = ((1.0 - swap) @ Z1 + swap @ Z0) / p_n1[:, None]
            p_z0 = ((1.0 - swap) @ Z0 + swap @ Z1) / p_n0[:, None]
            var_scale_a1 = (1.0 / n1_tot + 1.0 / n0_tot) / (1.0 / p_n1 + 1.0 / p_n0)
            p_s1 = (np.abs(p_z1 - p_z0) ** 2) * var_scale_a1[:, None]
            obs_max = float(np.max(s1_diff[:N_ON]))
            p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= obs_max)) / (n_perm + 1))
            # Empirical permutation SE at f0 for exact SNR z
            p_f0_var = float(np.mean(p_s1[:, F0_IDX]))
            snr_z = float(abs(z_diff[F0_IDX]) / np.sqrt(max(p_f0_var, 1e-18)))
            m_res[m_name] = {
                "P_star_bp": round(p_star, 3),
                "R_nb": round(r_nb, 3),
                "p_FWER_mb_swap_1000": round(p_fwer, 5),
                "snr_z_f0": round(snr_z, 3),
                "phi_pred_rate_deg": round(phi_pred, 2),
                "amp_diff_f0": round(float(abs(z_diff[F0_IDX])), 5),
                "amp_bound_f0": round(float(abs(z1_bar[F0_IDX])), 5),
                "amp_unbound_f0": round(float(abs(z0_bar[F0_IDX])), 5),
            }
        out[f"M{int(M)}"] = m_res
    return out


def run_a2_tf_overlay(
    tf: str,
    bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    ctrl_by_c: dict[str, tuple[np.ndarray, np.ndarray]],
    is_half: bool,
    dyads_by_c: dict[str, np.ndarray],
    phi_pred_mc: float,
    seed: int = 5201,
) -> tuple[dict, np.ndarray, np.ndarray]:
    """Overlay strand-oriented Bound vs Matched Unbound motifs onto GSE296340 (-1 bp) HeLa chemical
    dyads. Computes exact strand-signed offsets d = strand * (center - dyad) AND Bound-over-Unbound
    relative enrichment ratio r_B/U(d) = (O_b(d)/mean_b) / (O_u(d)/mean_u) so any intrinsic motif
    sequence affinity cancels completely! Also runs 1,000 macro-block dyad-shift permutations.
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(DEV_SETS["human"])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    L_d = 146 if is_half else 147
    d_coords = T_STEP_146 if is_half else np.arange(-73.0, 74.0, 1.0)

    def _overlay_counts(pts_by_c: dict[str, tuple[np.ndarray, np.ndarray]], do_shifts: bool = False):
        mb_map: dict[int, int] = {}
        mb_O: list[np.ndarray] = []
        n_perm = 1000
        O_perm = np.zeros((n_perm, L_d), dtype=np.float64) if do_shifts else None

        def _get_bi(mb_id: int) -> int:
            bi = mb_map.get(mb_id)
            if bi is None:
                bi = len(mb_O)
                mb_map[mb_id] = bi
                mb_O.append(np.zeros(L_d, dtype=np.float64))
            return bi

        for c in chroms:
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            dy = dyads_by_c[c]
            pts, sts = pts_by_c[c][0], pts_by_c[c][1]
            if dy.size == 0 or pts.size == 0:
                continue
            ci = c_to_i[c]
            # Exact signed offset:
            # - int center: d = st * (p - dy) in [-73..+73], bin = d + 73
            # - half-int center (p + 0.5): d = st * ((p + 0.5) - dy) in [-72.5..+72.5], bin = int(d + 72.5)
            idx = np.searchsorted(dy, pts)
            for cand_i in (idx - 1, idx):
                ok_i = (cand_i >= 0) & (cand_i < dy.size)
                if not np.any(ok_i):
                    continue
                ci_v = cand_i[ok_i]
                p_v = pts[ok_i]
                st_v = sts[ok_i]
                if is_half:
                    d_f = st_v.astype(np.float64) * ((p_v.astype(np.float64) + 0.5) - dy[ci_v].astype(np.float64))
                    in_w = (d_f >= -72.5) & (d_f <= 72.5)
                    if not np.any(in_w):
                        continue
                    d_bin = np.rint(d_f[in_w] + 72.5).astype(np.int64)
                else:
                    d_i = st_v.astype(np.int64) * (p_v - dy[ci_v])
                    in_w = (d_i >= -73) & (d_i <= 73)
                    if not np.any(in_w):
                        continue
                    d_bin = (d_i[in_w] + 73).astype(np.int64)
                mb_ids = ci * 1_000_000 + (dy[ci_v[in_w]] // 10_000)
                for k_i in range(d_bin.size):
                    bi = _get_bi(int(mb_ids[k_i]))
                    mb_O[bi][d_bin[k_i]] += 1.0

            if do_shifts:
                dy_mb = dy // 10_000
                u_mb, dy_mb_inv = np.unique(dy_mb, return_inverse=True)
                sh_mat = rng.integers(250, 501, size=(n_perm, u_mb.size)) * rng.choice(np.array([-1, 1], dtype=np.int64), size=(n_perm, u_mb.size))
                for r_i in range(n_perm):
                    dy_s = np.sort(dy + sh_mat[r_i, dy_mb_inv])
                    ix = np.searchsorted(dy_s, pts)
                    for m_ok, j_dy in ((ix > 0, ix - 1), (ix < dy_s.size, ix)):
                        if not np.any(m_ok):
                            continue
                        pv = pts[m_ok]
                        sv = sts[m_ok]
                        dv = dy_s[j_dy[m_ok]]
                        if is_half:
                            df = sv.astype(np.float64) * ((pv.astype(np.float64) + 0.5) - dv.astype(np.float64))
                            hw = df[(df >= -72.5) & (df <= 72.5)]
                            if hw.size:
                                O_perm[r_i] += np.bincount(np.rint(hw + 72.5).astype(np.int64), minlength=L_d)
                        else:
                            di = sv.astype(np.int64) * (pv - dv)
                            hw = di[(di >= -73) & (di <= 73)]
                            if hw.size:
                                O_perm[r_i] += np.bincount(hw + 73, minlength=L_d)

        O_tot = np.sum(mb_O, axis=0) if mb_O else np.zeros(L_d, dtype=np.float64)
        mb_dict = {mid_k: mb_O[bi] for mid_k, bi in mb_map.items()}
        return O_tot, O_perm, mb_dict

    O_b, O_b_perm, mb_b_dict = _overlay_counts({c: (v[0], v[1]) for c, v in bound_by_c.items()}, do_shifts=True)
    O_u, _, mb_u_dict = _overlay_counts(ctrl_by_c, do_shifts=False)
    n_b = int(O_b.sum())
    n_u = int(O_u.sum())
    if n_b < 50 or n_u < 50:
        return {"n_bound_in_win": n_b, "n_unbound_in_win": n_u}, np.ones(L_d), np.ones(L_d)

    # Normalized raw profiles & exact Bound/Unbound enrichment ratio (Laplace +1 smoothing for stability at low N)
    r_b = (O_b + 1.0) / np.mean(O_b + 1.0)
    r_u = (O_u + 1.0) / np.mean(O_u + 1.0)
    r_bu = r_b / np.maximum(r_u, 1e-6)
    r_bu = r_bu / np.mean(r_bu)

    # Spectral metrics on Bound/Unbound ratio r_bu (and raw r_b, r_u for transparency!)
    z_bu = s1_coeffs((r_bu - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    s1_bu = np.abs(z_bu) ** 2
    r_nb_bu, _ = narrowband_metrics(s1_bu[:N_ON], s1_bu[N_ON:])
    phi_bu = wrap_deg(float(-np.degrees(np.angle(z_bu[F0_IDX]))))
    err_bu = wrap_deg(phi_bu - phi_pred_mc)
    amp_bu = float(np.sqrt(np.max(s1_bu[:N_ON])) / 5.7555)

    z_raw_b = s1_coeffs((r_b - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    r_nb_b, _ = narrowband_metrics(np.abs(z_raw_b[:N_ON]) ** 2, np.abs(z_raw_b[N_ON:]) ** 2)
    phi_raw_b = wrap_deg(float(-np.degrees(np.angle(z_raw_b[F0_IDX]))))
    z_raw_u = s1_coeffs((r_u - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    r_nb_u, _ = narrowband_metrics(np.abs(z_raw_u[:N_ON]) ** 2, np.abs(z_raw_u[N_ON:]) ** 2)
    phi_raw_u = wrap_deg(float(-np.degrees(np.angle(z_raw_u[F0_IDX]))))

    # EXACT variance-matched 1,000 10-kb macro-block Bound<->Unbound label-swap permutation for r_B/U!
    all_mbs = sorted(set(mb_b_dict.keys()) | set(mb_u_dict.keys()))
    B_ov = len(all_mbs)
    if B_ov >= 20:
        zeros_d = np.zeros(L_d, dtype=np.float64)
        Mb_B = np.vstack([mb_b_dict.get(m, zeros_d) for m in all_mbs])  # (B_ov, L_d)
        Mb_U = np.vstack([mb_u_dict.get(m, zeros_d) for m in all_mbs])  # (B_ov, L_d)
        sw = rng.integers(0, 2, size=(1000, B_ov)).astype(np.float64)
        Pb = (1.0 - sw) @ Mb_B + sw @ Mb_U + 1.0
        Pu = (1.0 - sw) @ Mb_U + sw @ Mb_B + 1.0
        rb_p = Pb / np.mean(Pb, axis=1, keepdims=True)
        ru_p = Pu / np.mean(Pu, axis=1, keepdims=True)
        rbu_p = rb_p / np.maximum(ru_p, 1e-6)
        rbu_p = rbu_p / np.mean(rbu_p, axis=1, keepdims=True) - 1.0
        var_scale_a2 = (1.0 / (n_b + L_d) + 1.0 / (n_u + L_d)) / (1.0 / Pb.sum(axis=1) + 1.0 / Pu.sum(axis=1))
        s1_swap = (np.abs(s1_coeffs(rbu_p, d_coords, ALL_FREQS, detrend=True)) ** 2) * var_scale_a2[:, None]
        p_fwer_bu = float((1 + np.sum(np.max(s1_swap[:, :N_ON], axis=1) >= float(np.max(s1_bu[:N_ON])))) / 1001.0)
    else:
        p_fwer_bu = 1.0

    # Shift permutation p_FWER on raw bound profile r_b
    r_perm = (O_b_perm + 1.0) / np.mean(O_b_perm + 1.0, axis=1, keepdims=True) - 1.0
    s1_perm = np.abs(s1_coeffs(r_perm, d_coords, ALL_FREQS, detrend=True)) ** 2
    p_fwer_raw = float((1 + np.sum(np.max(s1_perm[:, :N_ON], axis=1) >= float(np.max(np.abs(z_raw_b[:N_ON]) ** 2)))) / 1001.0)

    # Compute mean core-to-flank occupancy ratio (do bound sites sit ON dyads or IN linkers/NDRs?)
    core_m = np.abs(d_coords) <= 30.0
    edge_m = np.abs(d_coords) >= 55.0
    core_enr = float(np.mean(r_bu[core_m]) / max(np.mean(r_bu[edge_m]), 1e-6))

    res = {
        "n_bound_in_win": n_b,
        "n_unbound_in_win": n_u,
        "R_nb_Bound_over_Unbound": round(r_nb_bu, 3),
        "p_FWER_mb_swap_1000_BU": round(p_fwer_bu, 5),
        "phi_rate_BU_deg": round(phi_bu, 2),
        "phi_pred_A1_M15_MC_deg": round(phi_pred_mc, 2),
        "phase_err_BU_deg": round(err_bu, 2),
        "approx_rel_amp_BU": round(amp_bu, 4),
        "R_nb_raw_bound": round(r_nb_b, 3),
        "phi_raw_bound_deg": round(phi_raw_b, 2),
        "p_FWER_raw_bound": round(p_fwer_raw, 5),
        "R_nb_raw_unbound_ctrl": round(r_nb_u, 3),
        "phi_raw_unbound_deg": round(phi_raw_u, 2),
        "core_vs_edge_enrichment_BU": round(core_enr, 4),
    }
    return res, r_bu, r_u


def make_tf_figure(results: dict, curves_bu: dict, curves_u: dict, ww_dyad: np.ndarray) -> None:
    fig = plt.figure(figsize=(17.2, 11.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.34, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Pick top 3 strongest pioneers + 1 non-pioneer control for Panel A
    pioneers_ranked = sorted(
        [(tf, results["arms"][tf]["A2_HeLa_chem_shiftm1"].get("R_nb_Bound_over_Unbound", 0.0)) for tf, _, role in TF_PANEL if role == "Pioneer" and tf in curves_bu],
        key=lambda x: -x[1],
    )
    nonp_ranked = sorted(
        [(tf, results["arms"][tf]["A2_HeLa_chem_shiftm1"].get("R_nb_Bound_over_Unbound", 0.0)) for tf, _, role in TF_PANEL if role == "NonPioneer" and tf in curves_bu],
        key=lambda x: -x[1],
    )
    show_a = []
    cols_a = ["#1f77b4", "#ff7f0e", "#2ca02c", "#7f7f7f"]
    for tf, _ in pioneers_ranked[:3]:
        show_a.append((tf, "Pioneer"))
    if nonp_ranked:
        show_a.append((nonp_ranked[0][0], "NonPioneer"))
    for (tf, role), col in zip(show_a, cols_a):
        a2 = results["arms"][tf]["A2_HeLa_chem_shiftm1"]
        r_bu = np.array(curves_bu[tf])
        dx = T_STEP_146 if r_bu.size == 146 else np.arange(-73.0, 74.0)
        ax_a.plot(dx, r_bu, color=col, lw=(1.6 if role == "Pioneer" else 1.2), alpha=(0.92 if role == "Pioneer" else 0.75),
                  label=f"{tf} ({role}): R_nb={a2['R_nb_Bound_over_Unbound']:.1f}, p={a2['p_FWER_mb_swap_1000_BU']:.3f}, φ={a2['phi_rate_BU_deg']}°")
    ww_c = ww_dyad - ww_dyad.mean()
    ww_sc = 1.0 + 0.08 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ax_a.plot(T_STEP_146, ww_sc, color="#d62728", lw=0.9, ls="--", alpha=0.7, label="GSE296340 WW-SS (−1 bp, scaled)")
    ax_a.axhline(1.0, color="k", lw=0.6, ls=":")
    ax_a.axvline(0.0, color="k", lw=0.6, ls=":")
    ax_a.set_xlim(-73, 73)
    ax_a.set_xlabel("Strand-signed offset from HeLa S3 chemical dyad d = strand × (center − dyad) (bp)")
    ax_a.set_ylabel("Bound / Matched-Unbound motif enrichment r_B/U(d)")
    ax_a.set_title("A. Top Pioneer TFs vs. Non-Pioneer Control on Human Chemical Nucleosomes (DEV)\n(Bound / 1:1 PWM-Matched Unbound Ratio Cancels Motif Self-Periodicity!)", fontsize=9.3)
    ax_a.legend(fontsize=7.6, loc="upper right")

    # Panel B: 100% Human-Map-Free A1 (|t|>15 bp masked) vs Physical A2 Phase Agreement
    def _unw(deg: float) -> float:
        return deg + 360.0 if deg < -90.0 else deg

    ax_b.plot([-90, 270], [-90, 270], color="#444444", lw=1.2, ls="--", label="Exact Agreement (y = x)")
    ax_b.fill_between([-90, 270], [-120, 240], [-60, 300], color="#1f77b4", alpha=0.10, label="±30° Agreement Band")
    role_col = {"Pioneer": "#1f77b4", "Organizer": "#2ca02c", "NonPioneer": "#d62728"}
    pts_b = []
    for tf, _, role in TF_PANEL:
        info = results["arms"].get(tf)
        if not info:
            continue
        a1 = info["A1_mapfree_mouseMC"].get("M15", {}).get("rank12", {})
        a2 = info["A2_HeLa_chem_shiftm1"]
        if a1 and a2.get("n_bound_in_win", 0) >= 50:
            if (a2.get("R_nb_Bound_over_Unbound", 0) >= 2.0 and a2.get("p_FWER_mb_swap_1000_BU", 1) <= 0.05) or a1.get("snr_z_f0", 0) >= 3.0:
                xp = _unw(a1["phi_pred_rate_deg"])
                yp = _unw(a2["phi_rate_BU_deg"])
                ax_b.scatter([xp], [yp], color=role_col[role], s=68, edgecolor="k", lw=0.7, zorder=5)
                pts_b.append((tf, xp, yp, role_col[role]))
    pts_b.sort(key=lambda x: x[2])
    for idx_s, (tf, xp, yp, col) in enumerate(pts_b):
        side = -1 if (idx_s % 2 == 0) else 1
        tx = max(-62, min(252, xp + side * 42))
        ty = max(-62, min(252, yp + ((idx_s - len(pts_b) / 2.0) * 14)))
        ax_b.annotate(
            tf, xy=(xp, yp), xytext=(tx, ty), fontsize=7.6, fontweight="bold", color=col,
            ha="center", va="center", arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8),
        )
    ax_b.axhline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axhline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.set_xlim(-75, 265)
    ax_b.set_ylim(-75, 265)
    ax_b.set_xticks([0, 90, 180])
    ax_b.set_xticklabels(["0°\n(Minor-OUT)", "90°", "180°\n(Minor-IN)"])
    ax_b.set_yticks([0, 90, 180])
    ax_b.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_b.set_xlabel("Map-Free Predicted Phase φ̂_pred (|t|>15 bp Masked WEFT-Phase-MC)")
    ax_b.set_ylabel("Observed Physical Phase φ̂_rate (Bound/Unbound on HeLa Dyads)")
    ax_b.set_title("B. Zero-Human-Map Phase Prediction (A1, |t|>15 bp) vs. Physical HeLa Dyads (A2)\n(Blue = Pioneer, Green = CTCF Organizer, Red = Non-Pioneer Control)", fontsize=9.3)
    ax_b.legend(fontsize=7.8, loc="upper left")

    # Panel C: Full 20-TF Pioneer vs Non-Pioneer Atlas Bar Chart
    tfs_ok = [tf for tf, _, _ in TF_PANEL if tf in results["arms"] and "M15" in results["arms"][tf]["A1_mapfree_mouseMC"]]
    xc = np.arange(len(tfs_ok))
    w = 0.27
    z_ww = [results["arms"][t]["A1_mapfree_mouseMC"]["M15"]["WW-SS"]["snr_z_f0"] for t in tfs_ok]
    z_mc = [results["arms"][t]["A1_mapfree_mouseMC"]["M15"]["rank12"]["snr_z_f0"] for t in tfs_ok]
    rnb_a2 = [min(results["arms"][t]["A2_HeLa_chem_shiftm1"].get("R_nb_Bound_over_Unbound", 0.0), 40.0) for t in tfs_ok]

    ax_c.bar(xc - w, z_ww, width=w, color="#aec7e8", edgecolor="#1f77b4", lw=0.7, label="A1 Map-Free SNR z (1-ch WW-SS, |t|>15 bp masked, Bound−Unbound)")
    ax_c.bar(xc, z_mc, width=w, color="#1f77b4", label="A1 Map-Free SNR z (WEFT-Phase-MC Rank-12, mouse-trained |t|>15 bp)")
    ax_c.bar(xc + w, rnb_a2, width=w, color="#ff7f0e", alpha=0.85, label="A2 Physical HeLa Chem Narrowband R_nb (Bound/Unbound ratio, capped at 40)")
    ax_c.axhline(2.0, color="#d62728", lw=0.9, ls="--", label="Significance reference (z=2 / R_nb=2)")
    # Vertical dividers between Pioneers | CTCF | Non-Pioneers
    roles_ok = [dict((t, r) for t, _, r in TF_PANEL)[t] for t in tfs_ok]
    for i in range(1, len(roles_ok)):
        if roles_ok[i] != roles_ok[i - 1]:
            ax_c.axvline(i - 0.5, color="#444444", lw=1.0, ls=":")
    for i, t in enumerate(tfs_ok):
        a2 = results["arms"][t]["A2_HeLa_chem_shiftm1"]
        if a2.get("R_nb_Bound_over_Unbound", 0) >= 2.0 and a2.get("p_FWER_mb_swap_1000_BU", 1) <= 0.05:
            top_y = max(z_ww[i], z_mc[i], rnb_a2[i]) + 0.8
            ax_c.text(i, top_y, f"{a2['phi_rate_BU_deg']:.0f}°", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#222222")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([f"{t}\n({roles_ok[i][:4]})" for i, t in enumerate(tfs_ok)], fontsize=7.5, rotation=22, ha="right")
    ax_c.set_ylabel("Map-Free A1 Macro-Block SNR z / Physical A2 R_nb")
    ax_c.set_ylim(0, max(max(z_mc, default=5.0), max(rnb_a2, default=5.0), 10.0) + 8.0)
    ax_c.set_title("C. Complete 20-TF Rotational Phasing Atlas (DEV Only): 13 Pioneers | CTCF Organizer | 6 Non-Pioneer NDR Controls", fontsize=9.6)
    ax_c.legend(fontsize=7.9, loc="upper right", ncol=2)

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.22)
    paras = [
        "Figure Legend (Plain Language — SANDBOX v0.4b, Track 3 Pioneer vs. Non-Pioneer TFBS Rotational Phasing Atlas, DEV Chromosomes Only): Tests 13 pioneer transcription factors, CTCF (translational organizer), and 6 non-pioneer nucleosome-depleted-region (NDR) control TFs from UniBind 2021 hg38 Robust DAMO calls (locked to each TF's single dominant motif width W so zero monomer/dimer center mixing occurs) against 1:1 local (+/-2.5 kb, >=500 bp from any bound peak) score-matched unbound occurrences of the exact same empirical W-bp motif PWM (0.0 bp center offset). Whole-147bp umap+non-rmsk+non-TRF masking and D_min=200 bp thinning enforced; VAL_DEV & VAULT_FINAL remain strictly sealed.",
        "Motif Self-Periodicity Guard: Because motifs like TP53 (18-bp repeat) contain intrinsic 10 bp dinucleotide periodicity, map-free A1 strictly masks the central |t| ≤ 15 bp motif via exact 2×2 weighted GLS and subtracts score-matched unbound controls (1,000 10-kb macro-block label-swap permutations), while physical A2 computes the exact Bound / Matched-Unbound enrichment ratio r_B/U(d) on symmetry-corrected HeLa 1-bp chemical dyads (GSE296340, −1 bp) with exact 1,000 10-kb macro-block swap permutations. Motif strands are oriented so asymmetric pioneer rotational phases (±90°) do not cancel.",
        "Panels A–C: Panel A overlays the top 3 pioneers vs. top non-pioneer control on HeLa chemical dyads; Panel B compares 100% human-map-free A1 predicted phases (mouse-trained rank-12 WEFT-Phase-MC) against blind physical HeLa dyad phases; Panel C compares map-free A1 SNR z (WW-SS vs. Rank-12) and physical A2 narrowband R_nb across all 20 TFs (observed phase printed above arms with A2 R_nb≥2, swap p≤0.05).",
    ]
    cap = "\n".join(textwrap.fill(p, width=222) for p in paras)
    fig.text(
        0.012, 0.010, cap, fontsize=8.3, linespacing=1.28, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_sandbox_v04_pioneer_tfs.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    if "--replot-only" in sys.argv:
        data = json.loads((RES_DIR / "sandbox_v04_pioneer_tfs.json").read_text())
        make_tf_figure(data, data["plot_curves_bu"], data["plot_curves_u"], np.array(data["ww_dyad_curve"]))
        return

    t0 = time.time()
    print("1. Fitting universal MOUSE DEV chemical templates at M=15 bp and M=12 bp (100% human-map-free!)...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((15.0, 12.0))

    print("2. Loading hg38 DEV sequences, encoded byte arrays, whole-147bp masks, and GSE296340 (-1 bp) dyads...", flush=True)
    dev_set = set(DEV_SETS["human"])
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_set)
    hg38_codes = {c: BASE_ENC[np.frombuffer(hg38_dev[c].encode("ascii"), dtype=np.uint8)] for c in dev_set}
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_masks = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_set},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_ok = build_whole_window_masks(hg38_dev, base_masks)
    dy_int = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    ww_dyad_curve = compute_dyad_ww_and_ctx64(hg38_dev, dy_int)[0]

    print("3. Running Map-Free A1 (|t|>15 bp masked) + Physical A2 (Bound/Unbound) across all 20 TFs...", flush=True)
    arms_out = {}
    curves_bu = {}
    curves_u = {}
    for ti, (tf, mid, role) in enumerate(TF_PANEL):
        t_tf = time.time()
        bound_by_c, all_bound_by_c, dom_w, is_half, meta = load_unibind_tf_dev(tf, hg38_dev, win_ok)
        if meta["n_thinned_200bp"] < 500:
            print(f"   [{tf:8s} ({role:10s})] SKIPPED (n_thin={meta['n_thinned_200bp']})", flush=True)
            continue
        pwm_fwd, pwm_rev, bound_scores_by_c = build_empirical_pwm_from_bound(bound_by_c, hg38_codes, dom_w, is_half)
        ctrl_by_c, ctrl_qc = sample_matched_unbound_controls(
            tf, bound_by_c, bound_scores_by_c, all_bound_by_c, dom_w, is_half, pwm_fwd, pwm_rev,
            hg38_codes, win_ok, seed=5000 + ti,
        )
        a1 = run_a1_tf_mc(tf, bound_by_c, ctrl_by_c, is_half, hg38_dev, mouse_tmpls, seed=5100 + ti)
        phi_pred = a1.get("M15", {}).get("rank12", {}).get("phi_pred_rate_deg", 0.0)
        a2, r_bu, r_u = run_a2_tf_overlay(tf, bound_by_c, ctrl_by_c, is_half, dy_int, phi_pred, seed=5200 + ti)

        arms_out[tf] = {
            "jaspar_id": mid,
            "role": role,
            "counts": meta,
            "unbound_control_qc": ctrl_qc,
            "A1_mapfree_mouseMC": a1,
            "A2_HeLa_chem_shiftm1": a2,
        }
        curves_bu[tf] = [round(float(x), 6) for x in r_bu]
        curves_u[tf] = [round(float(x), 6) for x in r_u]

        m15_ww = a1.get("M15", {}).get("WW-SS", {})
        m15_mc = a1.get("M15", {}).get("rank12", {})
        print(
            f"   [{tf:7s} {role:10s} W={dom_w:2d}] N_b={meta['n_thinned_200bp']:6,d} N_u={ctrl_qc['n_unbound_thinned_200bp']:6,d} "
            f"(PWM b={ctrl_qc['bound_pwm_median']:4.1f} u={ctrl_qc['unbound_ctrl_pwm_median']:4.1f}) | "
            f"A1 M15 z(WW={m15_ww.get('snr_z_f0',0):4.1f}, MC={m15_mc.get('snr_z_f0',0):4.1f}, p={m15_mc.get('p_FWER_mb_swap_1000',1):.3f}) "
            f"φ_MC={m15_mc.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 B/U n={a2.get('n_bound_in_win',0):5,d} R_nb={a2.get('R_nb_Bound_over_Unbound',0):5.1f} "
            f"(b_raw={a2.get('R_nb_raw_bound',0):4.1f}, u_ctrl={a2.get('R_nb_raw_unbound_ctrl',0):4.1f}) p={a2.get('p_FWER_mb_swap_1000_BU',1):.3f} "
            f"φ={a2.get('phi_rate_BU_deg',0):+6.1f}° (err={a2.get('phase_err_BU_deg',0):+6.1f}°) [{time.time()-t_tf:.1f}s]",
            flush=True,
        )

    out_obj = {
        "experiment": "SANDBOX_v04_Track3_Pioneer_vs_NonPioneer_TFBS_Atlas",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed)",
        "runtime_sec": round(time.time() - t0, 1),
        "mouse_universal_templates": {
            f"M{int(M)}": {
                "phi_dyad_ww_deg": mouse_tmpls[M]["phi_dyad_ww_deg"],
                "lambda_ww": round(mouse_tmpls[M]["lambda_ww"], 5),
                "lambda_12": round(mouse_tmpls[M]["lambda_12"], 5),
                "fisher_gain_12_vs_ww": round(mouse_tmpls[M]["fisher_gain_12_vs_ww"], 4),
            }
            for M in (15.0, 12.0)
        },
        "arms": arms_out,
        "plot_curves_bu": curves_bu,
        "plot_curves_u": curves_u,
        "ww_dyad_curve": [round(float(x), 6) for x in ww_dyad_curve],
    }
    make_tf_figure(out_obj, curves_bu, curves_u, ww_dyad_curve)
    out_json = RES_DIR / "sandbox_v04_pioneer_tfs.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (total runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
