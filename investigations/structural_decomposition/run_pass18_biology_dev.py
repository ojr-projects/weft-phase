#!/usr/bin/env python3
"""Pass 18 Milestone 2C: DEV-Only Honest Biology Re-Tests (Steers 51c, 53d, 54a-b, 55, 56, 57)."""
from __future__ import annotations

import gc
import gzip
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
DATA_DIR = REPO_ROOT / "data"
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass18_biology_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def strip_mb(dec: dict) -> dict:
    return {k: v for k, v in dec.items() if k != "macro_blocks"}


def save_ckpt(data: dict) -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")


def _load_tsv_dev(path: Path, col: int = 1, skip: int = 1) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for _ in range(skip):
            fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[col]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_encode_summits_dev(path: Path) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]) + int(p[9]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_gencode_bins_and_tss_dev() -> tuple[dict[str, np.ndarray], dict[str, set[int]], dict[str, set[int]]]:
    tss: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    exon_bins: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    tss_bins: dict[str, set[int]] = {c: set() for c in HG38_DEV_CHROMS}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            if feat == "transcript":
                pos = s0 if st > 0 else e0
                tss[c].add(pos)
                blk = pos // 10_000
                tss_bins[c].add(blk)
                tss_bins[c].add(max(0, blk - 1))
                tss_bins[c].add(blk + 1)
            else:
                for b in range(s0 // 10_000, e0 // 10_000 + 1):
                    exon_bins[c].add(b)
    tss_sorted = {c: np.sort(np.asarray(list(tss[c]), dtype=np.int64)) for c in HG38_DEV_CHROMS}
    return tss_sorted, tss_bins, exon_bins


def _load_npz_arms(path: Path) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    z = np.load(path)
    arms = sorted({k.split("__")[0] for k in z.files})
    out = {}
    for arm in arms:
        pd, sd = {}, {}
        for c in HG38_DEV_CHROMS:
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            pd[c] = z[f"{arm}__{c}__p"]
            sd[c] = z[f"{arm}__{c}__s"]
        out[arm] = (pd, sd)
    return out


def _nearest_dist(pos: np.ndarray, ref: np.ndarray) -> np.ndarray:
    if pos.size == 0 or ref.size == 0:
        return np.full(pos.size, 10**9, dtype=np.int64)
    ix = np.searchsorted(ref, pos)
    d1 = np.where(ix < ref.size, np.abs(ref[np.minimum(ix, ref.size - 1)] - pos), 10**9)
    d2 = np.where(ix > 0, np.abs(pos - ref[np.maximum(ix - 1, 0)]), 10**9)
    return np.minimum(d1, d2)


def _match_eg4_vs_pqs(
    hg38_seqs: dict[str, str],
    win501: dict[str, np.ndarray],
    eg4_p: dict[str, np.ndarray],
    pqs_p: dict[str, np.ndarray],
    pqs_s: dict[str, np.ndarray],
    tss_sorted: dict[str, np.ndarray],
    rng: np.random.Generator,
) -> dict[str, dict]:
    """Steer 56: Canonical PQS <= 32 bp, greedy thin BEFORE 1:1 local-GC matching, + TSS >2kb stratum."""
    pat_g = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")
    pat_c = re.compile(r"C{3,}[ACGT]{1,7}C{3,}[ACGT]{1,7}C{3,}[ACGT]{1,7}C{3,}")

    # Filter Inactive_PQS strictly to canonical PQS <= 32 bp around stored midpoints
    pqs32_p, pqs32_s = {}, {}
    n_pqs_all, n_pqs_le32 = 0, 0
    for c in HG38_DEV_CHROMS:
        seq = hg38_seqs[c]
        arr_p, arr_s = pqs_p[c], pqs_s[c]
        n_pqs_all += arr_p.size
        keep_idx = []
        for i, (m, st) in enumerate(zip(arr_p, arr_s)):
            lo = max(0, int(m) - 30)
            hi = min(len(seq), int(m) + 30)
            sub = seq[lo:hi]
            pat = pat_g if st > 0 else pat_c
            ok = False
            for mt in pat.finditer(sub):
                mid_local = lo + (mt.start() + mt.end()) // 2
                if abs(mid_local - int(m)) <= 2 and (mt.end() - mt.start()) <= 32:
                    ok = True
                    break
            if ok:
                keep_idx.append(i)
        ki = np.asarray(keep_idx, dtype=np.int64)
        pqs32_p[c] = arr_p[ki]
        pqs32_s[c] = arr_s[ki]
        n_pqs_le32 += ki.size

    def build_matched_stratum(tss_gt_2kb: bool) -> dict:
        th_e_p, th_q_p, th_q_s = {}, {}, {}
        gc_bins_e = defaultdict(list)
        gc_bins_q = defaultdict(list)
        n_e_th, n_q_th = 0, 0
        for ci, c in enumerate(HG38_DEV_CHROMS):
            seq = hg38_seqs[c]
            w = win501[c]
            arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
            is_gc = ((arr == ord("G")) | (arr == ord("C"))).astype(np.float32)
            cs_gc = np.concatenate(([0.0], np.cumsum(is_gc, dtype=np.float64)))

            # Filter valid & optional >2kb TSS BEFORE thinning
            ep = eg4_p[c]
            ep = ep[(ep >= 252) & (ep < len(seq) - 252)]
            ep = ep[w[ep] != 0]
            if tss_gt_2kb:
                ep = ep[_nearest_dist(ep, tss_sorted[c]) > 2000]
            ep_th = corduroy.greedy_thin_rs(np.sort(ep).astype(np.int64), 200, 42 + ci)

            qp, qs = pqs32_p[c], pqs32_s[c]
            m_ok = (qp >= 252) & (qp < len(seq) - 252)
            qp, qs = qp[m_ok], qs[m_ok]
            m_w = w[qp] != 0
            qp, qs = qp[m_w], qs[m_w]
            if tss_gt_2kb:
                m_t = _nearest_dist(qp, tss_sorted[c]) > 2000
                qp, qs = qp[m_t], qs[m_t]
            # Sort by pos before thinning, keeping strand lookup
            s_map = dict(zip(qp.tolist(), qs.tolist()))
            qp_th = corduroy.greedy_thin_rs(np.sort(qp).astype(np.int64), 200, 142 + ci)
            qs_th = np.asarray([s_map[int(p)] for p in qp_th], dtype=np.int8)

            th_e_p[c] = ep_th
            th_q_p[c] = qp_th
            th_q_s[c] = qs_th
            n_e_th += ep_th.size
            n_q_th += qp_th.size

            for arr_pos, dest in [(ep_th, gc_bins_e), (qp_th, gc_bins_q)]:
                if arr_pos.size == 0:
                    continue
                g33 = (cs_gc[arr_pos + 17] - cs_gc[arr_pos - 16]) / 33.0
                g147 = (cs_gc[arr_pos + 74] - cs_gc[arr_pos - 73]) / 147.0
                for idx_i, (p_val, v33, v147) in enumerate(zip(arr_pos.tolist(), g33.tolist(), g147.tolist())):
                    bk = (int(round(v33 * 20.0)), int(round(v147 * 40.0)))
                    dest[bk].append((c, p_val, idx_i))

        # 1:1 GC/length matching on already-thinned pools
        m_e = {c: [] for c in HG38_DEV_CHROMS}
        m_q = {c: [] for c in HG38_DEV_CHROMS}
        m_qs = {c: [] for c in HG38_DEV_CHROMS}
        n_matched = 0
        for bk, e_items in gc_bins_e.items():
            q_items = gc_bins_q.get(bk)
            if not q_items:
                continue
            k_m = min(len(e_items), len(q_items))
            ei_p = rng.choice(len(e_items), size=k_m, replace=False)
            qi_p = rng.choice(len(q_items), size=k_m, replace=False)
            for ix in ei_p:
                c, pv, _ = e_items[int(ix)]
                m_e[c].append(pv)
            for ix in qi_p:
                c, pv, orig_i = q_items[int(ix)]
                m_q[c].append(pv)
                m_qs[c].append(int(th_q_s[c][orig_i]))
            n_matched += k_m

        out_e, out_q, out_qs = {}, {}, {}
        for c in HG38_DEV_CHROMS:
            out_e[c] = np.sort(np.asarray(m_e[c], dtype=np.int64))
            ord_q = np.argsort(np.asarray(m_q[c], dtype=np.int64))
            out_q[c] = np.asarray(m_q[c], dtype=np.int64)[ord_q]
            out_qs[c] = np.asarray(m_qs[c], dtype=np.int8)[ord_q]
        return {
            "n_eg4_thinned": int(n_e_th),
            "n_pqs32_thinned": int(n_q_th),
            "n_matched_1to1": int(n_matched),
            "eg4_p": out_e,
            "pqs_p": out_q,
            "pqs_s": out_qs,
        }

    return {
        "n_pqs_raw": int(n_pqs_all),
        "n_pqs_le32": int(n_pqs_le32),
        "all_sites": build_matched_stratum(False),
        "tss_gt_2kb": build_matched_stratum(True),
    }


def _compute_raw_1kb_density(pos_by_c: dict[str, np.ndarray], half_w: int = 500) -> dict[str, np.ndarray]:
    out = {}
    for c, pos in pos_by_c.items():
        if pos.size == 0:
            out[c] = np.empty(0, dtype=np.int64)
            continue
        sp = np.sort(pos)
        lo = np.searchsorted(sp, pos - half_w, side="left")
        hi = np.searchsorted(sp, pos + half_w, side="right")
        out[c] = (hi - lo).astype(np.int64)
    return out


def _circular_shift_compartments(
    dec_chem: dict,
    dec_mnase: dict,
    seq_lens: dict[str, int],
    gc_by_blk: dict[tuple[str, int], float],
    tss_bins: dict[str, set[int]],
    exon_bins: dict[str, set[int]],
    ctcf_bins: dict[str, set[int]],
    rng: np.random.Generator,
    n_shifts: int = 999,
) -> dict:
    """Steer 57: circular chromosome-shift >=5Mb p-values & paired 5-Mb block bootstrap CIs for rho_chem - rho_mnase."""
    # Map 10-kb blocks on shared grid per chrom
    nb_by_c = {c: seq_lens[c] // 10_000 for c in HG38_DEV_CHROMS}
    offsets = {}
    tot_bins = 0
    for c in HG38_DEV_CHROMS:
        offsets[c] = tot_bins
        tot_bins += nb_by_c[c]

    def build_vec(blocks: list[dict]) -> tuple[np.ndarray, np.ndarray]:
        vals = np.zeros(tot_bins, dtype=np.float64)
        mask = np.zeros(tot_bins, dtype=bool)
        for b in blocks:
            c = b["chrom"]
            bi = b["block_start_bp"] // 10_000
            if 0 <= bi < nb_by_c[c]:
                vals[offsets[c] + bi] = b["c_rot"]
                mask[offsets[c] + bi] = True
        return vals, mask

    yc, mc = build_vec(dec_chem["macro_blocks"])
    ym, mm = build_vec(dec_mnase["macro_blocks"])
    shared = mc & mm
    idx_s = np.flatnonzero(shared)

    # Feature vectors & 5-Mb cluster IDs on shared bins
    feats = {}
    f_tss = np.zeros(tot_bins, dtype=np.float64)
    f_exon = np.zeros(tot_bins, dtype=np.float64)
    f_ctcf = np.zeros(tot_bins, dtype=np.float64)
    f_gc = np.zeros(tot_bins, dtype=np.float64)
    mb5_id = np.zeros(tot_bins, dtype=np.int64)
    for ci, c in enumerate(HG38_DEV_CHROMS):
        o = offsets[c]
        nb = nb_by_c[c]
        for bi in range(nb):
            g = o + bi
            mb5_id[g] = ci * 1000 + (bi // 500)  # 5 Mb = 500 x 10-kb
            f_gc[g] = gc_by_blk.get((c, bi * 10_000), 0.41)
            if bi in tss_bins[c]:
                f_tss[g] = 1.0
            if bi in exon_bins[c]:
                f_exon[g] = 1.0
            if bi in ctcf_bins[c]:
                f_ctcf[g] = 1.0
    feats = {"block_gc": f_gc, "near_tss": f_tss, "exonic": f_exon, "ctcf_bound": f_ctcf}

    def fast_spearman_preranked(x_vals: np.ndarray, ry_centered: np.ndarray, ry_norm: float, is_binary: bool) -> float:
        # Exact tie-averaged Spearman: binary features are already affine to average ranks; continuous use rankdata.
        rx = x_vals if is_binary else rankdata(x_vals, method="average")
        rx_c = rx - rx.mean()
        den = float(np.sqrt(np.sum(rx_c * rx_c)) * ry_norm)
        return float(np.sum(rx_c * ry_centered) / den) if den > 1e-12 else 0.0

    # Unique 5-Mb chunks among shared bins
    u_mb5 = np.unique(mb5_id[idx_s])
    chunk_bins = [idx_s[mb5_id[idx_s] == u] for u in u_mb5]
    n_c5 = len(chunk_bins)

    res = {}
    yc_s, ym_s = yc[idx_s], ym[idx_s]
    ry_c = rankdata(yc_s, method="average")
    ry_c -= ry_c.mean()
    ry_c_norm = float(np.sqrt(np.sum(ry_c * ry_c)))
    ry_m = rankdata(ym_s, method="average")
    ry_m -= ry_m.mean()
    ry_m_norm = float(np.sqrt(np.sum(ry_m * ry_m)))

    for fname, f_full in feats.items():
        x_s = f_full[idx_s]
        is_bin = fname != "block_gc"
        rc, _ = spearmanr(x_s, yc_s)
        rm, _ = spearmanr(x_s, ym_s)
        rc, rm = float(rc), float(rm)
        obs_diff = rc - rm

        # Circular chromosome shifts (>= 5 Mb = >= 500 bins)
        ge_c, ge_m, ge_d = 0, 0, 0
        # Pre-index per-chrom shared offsets in idx_s
        c_slices = []
        for c in HG38_DEV_CHROMS:
            o = offsets[c]
            nb = nb_by_c[c]
            loc_pos = np.flatnonzero(shared[o : o + nb])
            if nb > 1000 and loc_pos.size > 0:
                c_slices.append((o, nb, loc_pos))

        for _ in range(n_shifts):
            x_sh_parts = []
            for o, nb, loc_pos in c_slices:
                sh = int(rng.integers(500, nb - 500))
                shifted_idx = o + ((loc_pos + sh) % nb)
                x_sh_parts.append(f_full[shifted_idx])
            x_sh = np.concatenate(x_sh_parts)
            rc_s = fast_spearman_preranked(x_sh, ry_c, ry_c_norm, is_bin)
            rm_s = fast_spearman_preranked(x_sh, ry_m, ry_m_norm, is_bin)
            if abs(rc_s) >= abs(rc) - 1e-12:
                ge_c += 1
            if abs(rm_s) >= abs(rm) - 1e-12:
                ge_m += 1
            if abs(rc_s - rm_s) >= abs(obs_diff) - 1e-12:
                ge_d += 1

        # 5-Mb block bootstrap (999 resamples)
        b_rc, b_rm, b_diff = np.empty(999), np.empty(999), np.empty(999)
        for bi in range(999):
            picks = rng.integers(0, n_c5, size=n_c5)
            ix_b = np.concatenate([chunk_bins[p] for p in picks])
            xb, ycb, ymb = f_full[ix_b], yc[ix_b], ym[ix_b]
            r1 = float(spearmanr(xb, ycb)[0])
            r2 = float(spearmanr(xb, ymb)[0])
            b_rc[bi] = 0.0 if np.isnan(r1) else r1
            b_rm[bi] = 0.0 if np.isnan(r2) else r2
            b_diff[bi] = b_rc[bi] - b_rm[bi]

        res[fname] = {
            "n_shared_bins": int(idx_s.size),
            "rho_chem": rc,
            "p_circ_shift_chem": float((1 + ge_c) / (n_shifts + 1)),
            "ci95_5mb_chem": [float(np.percentile(b_rc, 2.5)), float(np.percentile(b_rc, 97.5))],
            "rho_mnase": rm,
            "p_circ_shift_mnase": float((1 + ge_m) / (n_shifts + 1)),
            "ci95_5mb_mnase": [float(np.percentile(b_rm, 2.5)), float(np.percentile(b_rm, 97.5))],
            "rho_diff_chem_minus_mnase": obs_diff,
            "p_circ_shift_diff": float((1 + ge_d) / (n_shifts + 1)),
            "ci95_5mb_diff": [float(np.percentile(b_diff, 2.5)), float(np.percentile(b_diff, 97.5))],
        }
    return res


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[2C] Loading hg38 DEV sequences, masks, annotations, and core/new arms...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    seq_lens = {c: len(hg38_seqs[c]) for c in HG38_DEV_CHROMS}

    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    tss_sorted, tss_bins, exon_bins = _load_gencode_bins_and_tss_dev()
    gc_by_blk: dict[tuple[str, int], float] = {}
    for c in HG38_DEV_CHROMS:
        sb = hg38_seqs[c].encode("ascii")
        for b0 in range(0, len(sb) - 10_000 + 1, 10_000):
            sl = sb[b0 : b0 + 10_000]
            gc_by_blk[(c, b0)] = float(sl.count(b"G") + sl.count(b"C")) / 10_000.0
        del sb

    # Pre-match eG4 vs Inactive_PQS while hg38_seqs is in memory
    eg4_npz = _load_npz_arms(STAGE2B_CACHE / "eg4_pqs_gse133379_dev.npz")
    rng = np.random.default_rng(20261803)
    eg4_matched = _match_eg4_vs_pqs(
        hg38_seqs, win501, eg4_npz["eG4_All"][0], eg4_npz["Inactive_PQS"][0], eg4_npz["Inactive_PQS"][1], tss_sorted, rng
    )
    del eg4_npz, tss_sorted

    # Load Track 1/2/4/cfDNA/dyads
    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    s17_p, s17_g = t1_all["SBS17b"]
    s7a_p, s7a_g = t1_all["SBS7a"]
    s5_p, s5_g = t1_all["SBS5"]
    del t1_all
    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    mlv_k562, _, _ = load_track2_arm("MLV_K562_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)
    del win147_ok
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    ctcf_peaks = _load_encode_summits_dev(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz")
    ctcf_bins = {c: {int(p) // 10_000 for p in ctcf_peaks[c]} for c in HG38_DEV_CHROMS}

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    xr_arms = _load_npz_arms(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    pro_arms = _load_npz_arms(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    gse29 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    gse36 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz")
    print(f"  Ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)

    out: dict = {"meta": {"split": "DEV"}}

    # === 1. eG4 vs Inactive_PQS (Steer 56) ===
    print("\n=== [1] eG4 vs Inactive_PQS (Steer 56: pre-thinned, <=32bp, mask 18/20, TSS>2kb) ===", flush=True)
    eg4_res = {"n_pqs_raw": eg4_matched["n_pqs_raw"], "n_pqs_le32": eg4_matched["n_pqs_le32"]}
    dec_eg4_mr18_for_cmp, dec_pqs_mr18_for_cmp = None, None
    for strat_key in ("all_sites", "tss_gt_2kb"):
        st = eg4_matched[strat_key]
        strat_d = {
            "n_eg4_thinned": st["n_eg4_thinned"],
            "n_pqs32_thinned": st["n_pqs32_thinned"],
            "n_matched_1to1": st["n_matched_1to1"],
            "by_mask": {},
        }
        for mr in [18, 20]:
            cmp_tr = idx.compare_pair(
                st["eg4_p"], st["pqs_p"], strands_b=st["pqs_s"], template=tmpl,
                mask_radius=mr, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=42,
            )
            dec_e = idx.decompose(st["eg4_p"], mask_radius=mr, thin_bp=200, k_twins=8, include_macro_blocks=True, seed=42)
            dec_q = idx.decompose(st["pqs_p"], strands_by_c=st["pqs_s"], mask_radius=mr, thin_bp=200, k_twins=8, include_macro_blocks=True, seed=42)
            cmp_dec = corduroy.compare_decomposition_pair(dec_e, dec_q, n_perm=999, n_boot=200, seed=42)
            strat_d["by_mask"][f"mr{mr}"] = {
                "compare_pair": cmp_tr,
                "eg4_decomp": strip_mb(dec_e),
                "pqs_decomp": strip_mb(dec_q),
                "compare_decomp_pair": cmp_dec,
            }
            if strat_key == "all_sites" and mr == 18:
                dec_eg4_mr18_for_cmp, dec_pqs_mr18_for_cmp = dec_e, dec_q
            print(
                f"  eG4 vs PQS [{strat_key} mr={mr} n={st['n_matched_1to1']}]: "
                f"pair_dInc_z={cmp_tr['delta_incoh_cmf_diff']['z_score']:+.2f} "
                f"pair_pCoh_z={cmp_tr['p_coh_cmf_diff']['z_score']:+.2f} "
                f"dec_rot_z={cmp_dec['rot_c_diff']['z_score']:+.2f} dec_qAdj_z={cmp_dec['incoh_q_comp_adj_diff']['z_score']:+.2f}",
                flush=True,
            )
        eg4_res[strat_key] = strat_d
    out["eg4_vs_pqs"] = eg4_res
    save_ckpt(out)

    # === 2. PRO-seq (Steers 51c, 55, 57) ===
    print("\n=== [2] PRO-seq Mask & Downsampling Sweep (Steers 51c, 55, 57) ===", flush=True)
    pro_res = {"arms": {}, "downsampled_matched_n_200rep": {}}
    x_stft_arr = np.arange(-200, 201, 5)
    m_50_65 = (np.abs(x_stft_arr) >= 50) & (np.abs(x_stft_arr) <= 65)
    m_60_75 = (np.abs(x_stft_arr) >= 60) & (np.abs(x_stft_arr) <= 75)
    m_flank = (np.abs(x_stft_arr) >= 105) & (np.abs(x_stft_arr) <= 195)

    for arm in sorted(pro_arms.keys()):
        pd, sd = pro_arms[arm]
        arm_d = {}
        for mr in [1, 6, 12, 20]:
            sc = idx.scan(pd, strands_by_c=sd, template=tmpl, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
            dp_i = np.asarray(sc["delta_p_incoh"], dtype=np.float64)
            pc_v = np.asarray(sc["p_coh"], dtype=np.float64)
            amp_v = np.asarray(sc["coh_amp"], dtype=np.float64)
            phi_v = np.asarray(sc["coh_phi_deg"], dtype=np.float64)
            # Check center (|x|<=10) vs outer (15<=|x|<=65) phase for -45 deg dinuc signature check
            c_m = np.abs(x_stft_arr) <= 10
            o_m = (np.abs(x_stft_arr) >= 15) & (np.abs(x_stft_arr) <= 65)
            z_center = np.mean(amp_v[c_m] * np.exp(1j * np.deg2rad(phi_v[c_m])))
            z_outer = np.mean(amp_v[o_m] * np.exp(1j * np.deg2rad(phi_v[o_m])))
            arm_d[f"mr{mr}"] = {
                "n_thinned": sc["n_thinned"],
                "n_matched": sc["n_matched_pairs"],
                "q1": sc["q1"],
                "q2_identifiable": sc["q2"]["q2_identifiable"],
                "q4_verdict": sc["q4"]["q4_verdict"],
                "outer_50_65_incoh_cmf": float(dp_i[m_50_65].mean() - dp_i[m_flank].mean()),
                "outer_60_75_incoh_cmf": float(dp_i[m_60_75].mean() - dp_i[m_flank].mean()),
                "outer_50_65_pcoh_cmf": float(pc_v[m_50_65].mean() - pc_v[m_flank].mean()),
                "outer_60_75_pcoh_cmf": float(pc_v[m_60_75].mean() - pc_v[m_flank].mean()),
                "phi_center_deg": float(np.rad2deg(np.angle(z_center))),
                "phi_outer_15_65_deg": float(np.rad2deg(np.angle(z_outer))),
            }
            if mr in (1, 20):
                print(
                    f"  PRO-seq {arm:20s} mr={mr:2d} (n={sc['n_matched_pairs']:6d}): Q1={sc['q1']['call']:28s} "
                    f"pCoh_z={sc['q1']['p_coh_core_minus_flank']['z_score']:+.2f} dGC_z={sc['q1']['delta_gc_core_minus_flank']['z_score']:+.2f} "
                    f"phi_out={arm_d[f'mr{mr}']['phi_outer_15_65_deg']:+.1f}deg inc50_65={arm_d[f'mr{mr}']['outer_50_65_incoh_cmf']:+.3f}",
                    flush=True,
                )
        pro_res["arms"][arm] = arm_d

    # 200-draw matched-N downsampling of Elongating -> Paused per-chrom thinned counts
    for cond in ("HS30", "NHS"):
        p_el, s_el = pro_arms[f"PROseq_{cond}_Elongating"]
        p_pa, s_pa = pro_arms[f"PROseq_{cond}_Paused"]
        # Pre-thin Elongating & Paused per chrom so draws match exact thinned N of Paused
        th_el_p, th_el_s = {}, {}
        th_pa_cnt = {}
        for ci, c in enumerate(HG38_DEV_CHROMS):
            pe = corduroy.greedy_thin_rs(np.sort(p_el[c]).astype(np.int64), 200, 10 + ci)
            se_map = dict(zip(p_el[c].tolist(), s_el[c].tolist()))
            th_el_p[c] = pe
            th_el_s[c] = np.asarray([se_map[int(x)] for x in pe], dtype=np.int8)
            pp = corduroy.greedy_thin_rs(np.sort(p_pa[c]).astype(np.int64), 200, 10 + ci)
            th_pa_cnt[c] = pp.size

        pcoh_zs, dinc_zs, dgc_zs = [], [], []
        for r in range(200):
            dp, ds = {}, {}
            for c in HG38_DEV_CHROMS:
                k_t = min(th_pa_cnt[c], th_el_p[c].size)
                if k_t <= 0:
                    dp[c] = np.empty(0, dtype=np.int64)
                    ds[c] = np.empty(0, dtype=np.int8)
                else:
                    pick = np.sort(rng.choice(th_el_p[c].size, size=k_t, replace=False))
                    dp[c] = th_el_p[c][pick]
                    ds[c] = th_el_s[c][pick]
            sc_d = idx.scan(dp, strands_by_c=ds, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=199, n_boot=50, seed=90_000 + r)
            pcoh_zs.append(sc_d["q1"]["p_coh_core_minus_flank"]["z_score"])
            dinc_zs.append(sc_d["q1"]["delta_incoh_core_minus_flank"]["z_score"])
            dgc_zs.append(sc_d["q1"]["delta_gc_core_minus_flank"]["z_score"])
        pro_res["downsampled_matched_n_200rep"][cond] = {
            "target_paused_n": int(sum(th_pa_cnt.values())),
            "pcoh_z_mean": float(np.mean(pcoh_zs)),
            "pcoh_z_sd": float(np.std(pcoh_zs, ddof=1)),
            "pcoh_hit_z196_rate": float(np.mean(np.asarray(pcoh_zs) > 1.96)),
            "dinc_z_mean": float(np.mean(dinc_zs)),
            "dgc_z_mean": float(np.mean(dgc_zs)),
        }
        print(f"  Downsampled {cond}_Elongating -> Paused N={sum(th_pa_cnt.values())}: pcoh_z={np.mean(pcoh_zs):+.2f}±{np.std(pcoh_zs,ddof=1):.2f} (hit={np.mean(np.asarray(pcoh_zs)>1.96):.2f})", flush=True)
    out["proseq_analysis"] = pro_res
    save_ckpt(out)

    # === 3. SBS17b Honest Re-Tests (Steers 53d, 55) ===
    print("\n=== [3] SBS17b Donor-Quartiled, Within-Donor Density, & Tier Bootstrap (Steer 53d/55) ===", flush=True)
    sbs17b_res = {}
    # Compute raw 1kb density per mutation and per-donor raw counts
    s17_d1k = _compute_raw_1kb_density(s17_p, 500)
    donor_counts = defaultdict(int)
    for c in HG38_DEV_CHROMS:
        u, cnt = np.unique(s17_g[c], return_counts=True)
        for uu, cc in zip(u.tolist(), cnt.tolist()):
            if uu >= 0:
                donor_counts[uu] += cc
    d_items = sorted(donor_counts.items(), key=lambda x: x[1])
    n_d = len(d_items)
    q_size = max(1, n_d // 4)
    q_res = {}
    for qi in range(4):
        lo_i = qi * q_size
        hi_i = n_d if qi == 3 else (qi + 1) * q_size
        d_set = {d for d, _ in d_items[lo_i:hi_i]}
        qp, qg = {}, {}
        for c in HG38_DEV_CHROMS:
            mask = np.isin(s17_g[c], list(d_set))
            qp[c] = s17_p[c][mask]
            qg[c] = s17_g[c][mask]
        dec_q = idx.decompose(qp, groups_by_c=qg, mask_radius=6, thin_bp=200, k_twins=8, include_macro_blocks=False, seed=42 + qi)
        q_res[f"Q{qi+1}"] = {
            "n_donors": len(d_set),
            "raw_range": [d_items[lo_i][1], d_items[hi_i - 1][1]],
            "n_events": dec_q["n_matched_pairs"],
            "rot_z": dec_q["rot_a1"]["pooled_z"],
            "donor_i2_pct": dec_q["donor_summary"]["i2_pct"] if dec_q["donor_summary"] else None,
            "p_donor_het": dec_q["donor_summary"]["p_donor_het"] if dec_q["donor_summary"] else None,
        }
        print(f"  SBS17b exposure quartile Q{qi+1}: n={dec_q['n_matched_pairs']} rotZ={dec_q['rot_a1']['pooled_z']:+.2f} donorI2={q_res[f'Q{qi+1}']['donor_i2_pct']} pD={q_res[f'Q{qi+1}']['p_donor_het']}", flush=True)
    sbs17b_res["exposure_quartiles"] = q_res

    # Within-donor paired dense (>=4/kb) vs singleton (==1/kb) across shared donors
    sing_cnt_d, dense_cnt_d = defaultdict(int), defaultdict(int)
    for c in HG38_DEV_CHROMS:
        for g_v, d_v in zip(s17_g[c].tolist(), s17_d1k[c].tolist()):
            if g_v < 0:
                continue
            if d_v <= 1:
                sing_cnt_d[g_v] += 1
            elif d_v >= 4:
                dense_cnt_d[g_v] += 1
    shared_donors = {d for d in sing_cnt_d if sing_cnt_d[d] >= 25 and dense_cnt_d[d] >= 25}
    p_sing, g_sing, p_dens, g_dens = {}, {}, {}, {}
    for c in HG38_DEV_CHROMS:
        ms = np.isin(s17_g[c], list(shared_donors)) & (s17_d1k[c] <= 1)
        md = np.isin(s17_g[c], list(shared_donors)) & (s17_d1k[c] >= 4)
        p_sing[c], g_sing[c] = s17_p[c][ms], s17_g[c][ms]
        p_dens[c], g_dens[c] = s17_p[c][md], s17_g[c][md]
    dec_sing = idx.decompose(p_sing, groups_by_c=g_sing, mask_radius=6, thin_bp=200, k_twins=8, include_macro_blocks=True, seed=42)
    dec_dens = idx.decompose(p_dens, groups_by_c=g_dens, mask_radius=6, thin_bp=200, k_twins=8, include_macro_blocks=True, seed=42)
    cmp_sd_tr = idx.compare_pair(p_dens, p_sing, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, seed=42)
    cmp_sd_dec = corduroy.compare_decomposition_pair(dec_dens, dec_sing, n_perm=999, n_boot=200, seed=42)
    sbs17b_res["within_donor_dense_vs_singleton"] = {
        "n_shared_donors": len(shared_donors),
        "dense_rot_mean": dec_dens["rot_a1"]["pooled_mean"],
        "dense_rot_z": dec_dens["rot_a1"]["pooled_z"],
        "singleton_rot_mean": dec_sing["rot_a1"]["pooled_mean"],
        "singleton_rot_z": dec_sing["rot_a1"]["pooled_z"],
        "compare_pair": cmp_sd_tr,
        "compare_decomp_pair": cmp_sd_dec,
    }
    print(f"  SBS17b within-donor (n_donors={len(shared_donors)}): dense_rotZ={dec_dens['rot_a1']['pooled_z']:+.2f} vs sing_rotZ={dec_sing['rot_a1']['pooled_z']:+.2f} | diff_z={cmp_sd_dec['rot_c_diff']['z_score']:+.2f} (p={cmp_sd_dec['rot_c_diff']['p_two_sided']:.4f})", flush=True)

    # LOO-projected density-tier bootstrap CIs + Spearman trend on SBS17b, GSE296340, SBS5
    tier_summary = {}
    for arm_n, ap_d, ag_d in [("SBS17b", s17_p, s17_g), ("GSE296340_Chem", gse29, None), ("SBS5", s5_p, s5_g)]:
        d1k_a = _compute_raw_1kb_density(ap_d, 500)
        t_list = []
        for tname, lo_d, hi_d in [("d1", 1, 1), ("d2_3", 2, 3), ("d4_10", 4, 10), ("d11plus", 11, 10**9)]:
            tp = {c: ap_d[c][(d1k_a[c] >= lo_d) & (d1k_a[c] <= hi_d)] for c in HG38_DEV_CHROMS}
            if sum(x.size for x in tp.values()) < 500:
                continue
            dt = idx.decompose(tp, mask_radius=6, thin_bp=200, max_events=100_000, k_twins=8, include_macro_blocks=True, seed=42)
            mbs = dt["macro_blocks"]
            # Bootstrap over 10-kb macroblocks (weighted c_rot) for LOO-projected tier CI95
            if len(mbs) >= 5:
                w_mb = np.asarray([m["n_eff"] for m in mbs], dtype=np.float64)
                c_mb = np.asarray([m["c_rot"] for m in mbs], dtype=np.float64)
                bs = []
                for bi in range(200):
                    pk = rng.integers(0, len(mbs), size=len(mbs))
                    bs.append(float(np.sum(w_mb[pk] * c_mb[pk]) / max(np.sum(w_mb[pk]), 1.0)))
                ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
            else:
                ci = [None, None]
            t_list.append({
                "tier": tname,
                "n_events": dt["n_matched_pairs"],
                "rot_mean": dt["rot_a1"]["pooled_mean"],
                "rot_z": dt["rot_a1"]["pooled_z"],
                "ci95_c_rot": ci,
                "incoh_q_comp_adj_mean": dt["rot_cancellation"]["incoh_q_comp_adj_mean"],
            })
        amps = [x["rot_mean"] for x in t_list]
        rho_tr, p_tr = spearmanr(np.arange(len(amps)), amps) if len(amps) >= 3 else (0.0, 1.0)
        tier_summary[arm_n] = {"tiers": t_list, "spearman_rho_rot_across_tiers": float(rho_tr), "p_trend": float(p_tr)}
        print(f"  {arm_n:16s} density tiers: {[round(x['rot_mean'],5) for x in t_list]} | rho={rho_tr:+.3f} (p={p_tr:.3f})", flush=True)
    sbs17b_res["tier_bootstraps_and_trend"] = tier_summary
    out["sbs17b_analysis"] = sbs17b_res
    save_ckpt(out)

    # === 4. XR-seq Pair Comparisons & Chromatin Compartments (Steers 54a-b, 57) ===
    print("\n=== [4] XR-seq Pair Comparisons & Circular-Shift Compartments ===", flush=True)
    dec_csb = idx.decompose(xr_arms["XRseq_CSB_GGNER"][0], strands_by_c=xr_arms["XRseq_CSB_GGNER"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_wt = idx.decompose(xr_arms["XRseq_WT_CPD1h"][0], strands_by_c=xr_arms["XRseq_WT_CPD1h"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_xpc = idx.decompose(xr_arms["XRseq_XPC_TCNER"][0], strands_by_c=xr_arms["XRseq_XPC_TCNER"][1], mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    xr_pairs = {}
    for nm, a_key, b_key, da, db in [
        ("CSB_vs_XPC", "XRseq_CSB_GGNER", "XRseq_XPC_TCNER", dec_csb, dec_xpc),
        ("CSB_vs_WT", "XRseq_CSB_GGNER", "XRseq_WT_CPD1h", dec_csb, dec_wt),
        ("WT_vs_XPC", "XRseq_WT_CPD1h", "XRseq_XPC_TCNER", dec_wt, dec_xpc),
    ]:
        pa_d, sa_d = xr_arms[a_key]
        pb_d, sb_d = xr_arms[b_key]
        xr_pairs[nm] = {
            "compare_pair": idx.compare_pair(pa_d, pb_d, strands_a=sa_d, strands_b=sb_d, template=tmpl, mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, seed=42),
            "compare_decomp_pair": corduroy.compare_decomposition_pair(da, db, n_perm=999, n_boot=200, seed=42),
        }
    dec_chem = idx.decompose(gse29, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_mnase = idx.decompose(gse36, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    comp_circ = _circular_shift_compartments(dec_chem, dec_mnase, seq_lens, gc_by_blk, tss_bins, exon_bins, ctcf_bins, rng, 999)
    out["xrseq_and_compartments"] = {
        "xrseq_decomps": {"CSB": strip_mb(dec_csb), "WT": strip_mb(dec_wt), "XPC": strip_mb(dec_xpc)},
        "xrseq_pairs": xr_pairs,
        "chem_vs_mnase_circular_shift_compartments": comp_circ,
    }
    print(f"  Chem vs MNase compartments: { {k: {'diff': round(v['rho_diff_chem_minus_mnase'],4), 'p_shift': v['p_circ_shift_diff']} for k, v in comp_circ.items()} }", flush=True)
    save_ckpt(out)

    # === 5. Core Arm Summary & Paired Control Comparisons ===
    print("\n=== [5] Core Arm Summary & Paired Controls ===", flush=True)
    core_decomps = {
        "GSE296340_Chem_Dyad": strip_mb(dec_chem),
        "GSE36979_MNase_Dyad": strip_mb(dec_mnase),
        "SBS17b": None,
        "SBS7a": None,
        "SBS5": None,
        "PFV_WT": None,
        "PFV_Naked": None,
        "HIV1_293T": None,
        "MLV_K562": None,
        "UV_CPD_Cell": None,
        "UV_CPD_Naked": None,
        "cfDNA_IH02_Short_5p": None,
        "cfDNA_IH02_Mono_Mid": None,
    }
    dec_cache = {}
    for arm_n, ev_d, st_d, grp_d, mr in [
        ("SBS17b", s17_p, None, s17_g, 6),
        ("SBS7a", s7a_p, None, s7a_g, 6),
        ("SBS5", s5_p, None, s5_g, 6),
        ("PFV_WT", pfv_wt, None, None, 6),
        ("PFV_Naked", pfv_nak, None, None, 6),
        ("HIV1_293T", hiv_293t, None, None, 6),
        ("MLV_K562", mlv_k562, None, None, 6),
        ("UV_CPD_Cell", uv_cell, None, None, 1),
        ("UV_CPD_Naked", uv_nak, None, None, 1),
        ("cfDNA_IH02_Short_5p", cf_short, None, None, 6),
        ("cfDNA_IH02_Mono_Mid", cf_mono, None, None, 1),
    ]:
        need_mb = arm_n in ("PFV_WT", "PFV_Naked", "UV_CPD_Cell", "UV_CPD_Naked")
        dc = idx.decompose(ev_d, strands_by_c=st_d, groups_by_c=grp_d, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=need_mb, seed=42)
        if need_mb:
            dec_cache[arm_n] = dc
        core_decomps[arm_n] = strip_mb(dc)
        rc = dc["rot_cancellation"]
        print(
            f"  [Core] {arm_n:20s} n={dc['n_matched_pairs']:6d} rotZ={dc['rot_a1']['pooled_z']:+6.1f} "
            f"cohP={rc['coh_p']:.4f} 2phiZ={rc['axial_2phi_z']:+5.2f} qAdjZ={rc['incoh_q_comp_adj_z']:+5.2f}(p={rc['incoh_q_comp_adj_p']:.4f})",
            flush=True,
        )

    out["core_arms_and_paired_controls"] = {
        "core_decomps": core_decomps,
        "paired_decomp_comparisons": {
            "PFV_WT_vs_Naked": corduroy.compare_decomposition_pair(dec_cache["PFV_WT"], dec_cache["PFV_Naked"], n_perm=999, n_boot=200, seed=42),
            "UV_CPD_Cell_vs_Naked": corduroy.compare_decomposition_pair(dec_cache["UV_CPD_Cell"], dec_cache["UV_CPD_Naked"], n_perm=999, n_boot=200, seed=42),
            "XRseq_CSB_vs_XPC": xr_pairs["CSB_vs_XPC"]["compare_decomp_pair"],
            "eG4_vs_PQS_all_mr18": corduroy.compare_decomposition_pair(dec_eg4_mr18_for_cmp, dec_pqs_mr18_for_cmp, n_perm=999, n_boot=200, seed=42),
        },
    }
    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[2C COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
