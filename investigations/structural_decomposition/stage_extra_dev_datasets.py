#!/usr/bin/env python3
"""Stage Stage-2B Extra Datasets (XR-seq GSE67941, G4P/eG4 vs PQS GSE133379, PRO-seq GSE89230) Strictly on hg38 DEV.

STRICT SPLIT GUARD:
- Only reads/caches `HG38_DEV_CHROMS` (`chr1,3,5,7,9,11,13,15,17,19,22`).
- Every parser loop checks `if c not in HG38_DEV_SET: continue` as its VERY FIRST statement.
- NEVER accesses VAL_DEV or VAULT_FINAL.
"""
from __future__ import annotations

import gzip
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import FastChainLiftOverSplit, load_hg38_split_and_masks

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)

DATA_DIR = REPO_ROOT / "data"
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
RAW_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_raw")
CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")


def _download(url: str, dst: Path) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 1000:
        return dst
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as out:
        while True:
            buf = r.read(1024 * 1024)
            if not buf:
                break
            out.write(buf)
    tmp.replace(dst)
    print(f"  Downloaded {dst.name} ({dst.stat().st_size / 1e6:.1f} MB)", flush=True)
    return dst


def _lift_and_filter(
    raw_p: dict[str, np.ndarray],
    raw_s: dict[str, np.ndarray] | None,
    lo: FastChainLiftOverSplit,
    hg38_seqs: dict[str, str],
    win501_hg38: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    by_p: dict[str, list[np.ndarray]] = {c: [] for c in HG38_DEV_CHROMS}
    by_s: dict[str, list[np.ndarray]] = {c: [] for c in HG38_DEV_CHROMS}
    for c in HG38_DEV_CHROMS:
        if c not in HG38_DEV_SET:  # VERY FIRST GUARD
            continue
        arr = raw_p.get(c, np.empty(0, dtype=np.int64))
        if arr.size == 0:
            continue
        ok, q_ci, q_pos = lo.lift_batch(c, arr)
        if not np.any(ok):
            continue
        q_ci, q_pos = q_ci[ok], q_pos[ok]
        st_ok = raw_s[c][ok] if raw_s is not None else np.ones(q_pos.size, dtype=np.int8)
        for ti, tc in enumerate(lo.chrom_list):
            if tc not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            m = q_ci == ti
            if np.any(m):
                by_p[tc].append(q_pos[m])
                by_s[tc].append(st_ok[m])
    out_p, out_s = {}, {}
    for c in HG38_DEV_CHROMS:
        if not by_p[c]:
            out_p[c] = np.empty(0, dtype=np.int64)
            out_s[c] = np.empty(0, dtype=np.int8)
            continue
        pa = np.concatenate(by_p[c])
        sa = np.concatenate(by_s[c])
        L_c = len(hg38_seqs[c])
        valid = (pa >= 252) & (pa < L_c - 252)
        pa, sa = pa[valid], sa[valid]
        wmask = win501_hg38[c][pa]
        pa, sa = pa[wmask], sa[wmask]
        ord_i = np.argsort(pa)
        out_p[c] = pa[ord_i]
        out_s[c] = sa[ord_i]
    return out_p, out_s


def stage_xrseq(lo: FastChainLiftOverSplit, hg38_seqs: dict[str, str], win501_hg38: dict[str, np.ndarray]) -> None:
    out_npz = CACHE_DIR / "xrseq_gse67941_dev.npz"
    if out_npz.exists():
        print("[1/3] XR-seq GSE67941 DEV cache already exists.", flush=True)
        return
    print("[1/3] Downloading & staging XR-seq GSE67941 (WT CPD1h, CSB GG-NER, XPC TC-NER) DEV...", flush=True)
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67941/suppl"
    arms = {
        "XRseq_WT_CPD1h": (f"{base}/GSE67941_CPD1h_Merged_PLUS_UNIQUE_NORM_fixedStep_25.bw", f"{base}/GSE67941_CPD1h_Merged_MINUS_UNIQUE_NORM_fixedStep_25.bw"),
        "XRseq_CSB_GGNER": (f"{base}/GSE67941_CSBCPD_Merged_PLUS_UNIQUE_NORM_fixedStep_25.bw", f"{base}/GSE67941_CSBCPD_Merged_MINUS_UNIQUE_NORM_fixedStep_25.bw"),
        "XRseq_XPC_TCNER": (f"{base}/GSE67941_XPCCPD_Merged_PLUS_UNIQUE_NORM_fixedStep_25.bw", f"{base}/GSE67941_XPCCPD_Merged_MINUS_UNIQUE_NORM_fixedStep_25.bw"),
    }
    save_d = {}
    for arm, (up, um) in arms.items():
        fp_p = _download(up, RAW_DIR / Path(up).name)
        fp_m = _download(um, RAW_DIR / Path(um).name)
        raw_p = {c: [] for c in HG38_DEV_CHROMS}
        raw_s = {c: [] for c in HG38_DEV_CHROMS}
        for fp, s_val in [(fp_p, 1), (fp_m, -1)]:
            bw = pyBigWig.open(str(fp))
            ch = bw.chroms()
            # Calibrate threshold on chr1 top 10% (quantile 0.90) of nonzero bins (~180k DEV raw sites)
            vals1 = np.abs(np.nan_to_num(bw.values("chr1", 0, ch["chr1"], numpy=True)))
            nz1 = vals1[vals1 > 0]
            thresh = float(np.quantile(nz1, 0.90)) if nz1.size > 100 else 1.0
            for c in HG38_DEV_CHROMS:
                if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                    continue
                if c not in ch:
                    continue
                v = np.abs(np.nan_to_num(bw.values(c, 0, ch[c], numpy=True)))
                # fixedStep 25 bp bins -> take bin start indices where step changes or sample bin midpoints
                hi_idx = np.flatnonzero(v >= thresh)
                if hi_idx.size > 0:
                    # Keep 25-bp bin midpoints spaced across fixedStep bins (consecutive identical fixedStep values deduplicate cleanly)
                    raw_p[c].append((hi_idx[::25] + 12).astype(np.int64))
                    raw_s[c].append(np.full(hi_idx[::25].size, s_val, dtype=np.int8))
            bw.close()
        in_p = {c: np.concatenate(raw_p[c]) if raw_p[c] else np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}
        in_s = {c: np.concatenate(raw_s[c]) if raw_s[c] else np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}
        out_p, out_s = _lift_and_filter(in_p, in_s, lo, hg38_seqs, win501_hg38)
        tot = sum(x.size for x in out_p.values())
        print(f"  {arm}: {tot:,} valid hg38 DEV bins", flush=True)
        for c in HG38_DEV_CHROMS:
            save_d[f"{arm}__{c}__p"] = out_p[c]
            save_d[f"{arm}__{c}__s"] = out_s[c]
    np.savez_compressed(out_npz, **save_d)


def stage_eg4_pqs(lo: FastChainLiftOverSplit, hg38_seqs: dict[str, str], win501_hg38: dict[str, np.ndarray]) -> None:
    out_npz = CACHE_DIR / "eg4_pqs_gse133379_dev.npz"
    if out_npz.exists():
        print("[2/3] eG4 vs PQS GSE133379 DEV cache already exists.", flush=True)
        return
    print("[2/3] Downloading & staging G4P GSE133379 eG4s vs hg38 DEV Inactive PQS...", flush=True)
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133379/suppl"
    lines = {
        "293T": f"{base}/GSE133379_293T-G4P-hg19-rep1.narrowPeak.gz",
        "A549": f"{base}/GSE133379_A549-G4P-hg19-rep1.narrowPeak.gz",
        "H1975": f"{base}/GSE133379_H1975-G4P-hg19-rep1.narrowPeak.gz",
        "HeLa": f"{base}/GSE133379_HeLa-S3-G4P-hg19-rep1.narrowPeak.gz",
    }
    cell_peaks: dict[str, dict[str, np.ndarray]] = {}
    all_raw_by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    for cl, url in lines.items():
        fp = _download(url, RAW_DIR / Path(url).name)
        rp = {c: [] for c in HG38_DEV_CHROMS}
        with gzip.open(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) < 10:
                    continue
                c = p[0]
                if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                    continue
                rp[c].append(int(p[1]) + int(p[9]))
        in_p = {c: np.unique(np.asarray(rp[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}
        out_p, _ = _lift_and_filter(in_p, None, lo, hg38_seqs, win501_hg38)
        cell_peaks[cl] = out_p
        for c in HG38_DEV_CHROMS:
            all_raw_by_c[c].append(out_p[c])

    # Cluster peaks across the 4 cell lines within 150 bp to define Constitutive (>=3 lines), CellSpecific (1 line), All
    const_d, spec_d, all_d = {}, {}, {}
    for c in HG38_DEV_CHROMS:
        tagged = []
        for cl_i, cl in enumerate(lines.keys()):
            for pos in cell_peaks[cl][c]:
                tagged.append((int(pos), cl_i))
        tagged.sort(key=lambda x: x[0])
        c_pos, s_pos, a_pos = [], [], []
        i = 0
        while i < len(tagged):
            j = i + 1
            cls_seen = {tagged[i][1]}
            vals = [tagged[i][0]]
            while j < len(tagged) and tagged[j][0] - tagged[j - 1][0] <= 150:
                cls_seen.add(tagged[j][1])
                vals.append(tagged[j][0])
                j += 1
            med = int(round(np.median(vals)))
            a_pos.append(med)
            if len(cls_seen) >= 3:
                c_pos.append(med)
            elif len(cls_seen) == 1:
                s_pos.append(med)
            i = j
        const_d[c] = np.asarray(c_pos, dtype=np.int64)
        spec_d[c] = np.asarray(s_pos, dtype=np.int64)
        all_d[c] = np.asarray(a_pos, dtype=np.int64)

    # Scan hg38 DEV FASTA for canonical PQS strictly > 500 bp away from all G4P summits
    pat_g = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")
    pat_c = re.compile(r"C{3,}[ACGT]{1,7}C{3,}[ACGT]{1,7}C{3,}[ACGT]{1,7}C{3,}")
    pqs_p, pqs_s = {}, {}
    for c in HG38_DEV_CHROMS:
        if c not in HG38_DEV_SET:  # VERY FIRST GUARD
            continue
        seq = hg38_seqs[c]
        w501 = win501_hg38[c]
        peaks = all_d[c]
        cand_p, cand_s = [], []
        for pat, st in [(pat_g, 1), (pat_c, -1)]:
            for m in pat.finditer(seq):
                mid = (m.start() + m.end()) // 2
                if 252 <= mid < len(seq) - 252 and w501[mid]:
                    cand_p.append(mid)
                    cand_s.append(st)
        pa = np.asarray(cand_p, dtype=np.int64)
        sa = np.asarray(cand_s, dtype=np.int8)
        if pa.size > 0 and peaks.size > 0:
            ix = np.searchsorted(peaks, pa)
            d1 = np.where(ix < peaks.size, np.abs(peaks[np.minimum(ix, peaks.size - 1)] - pa), 10**9)
            d2 = np.where(ix > 0, np.abs(pa - peaks[np.maximum(ix - 1, 0)]), 10**9)
            keep = np.minimum(d1, d2) > 500
            pa, sa = pa[keep], sa[keep]
        ord_i = np.argsort(pa)
        pqs_p[c] = pa[ord_i]
        pqs_s[c] = sa[ord_i]

    save_d = {}
    for label, d_p, d_s in [
        ("eG4_Constitutive", const_d, None),
        ("eG4_CellSpecific", spec_d, None),
        ("eG4_All", all_d, None),
        ("Inactive_PQS", pqs_p, pqs_s),
    ]:
        tot = sum(x.size for x in d_p.values())
        print(f"  {label}: {tot:,} hg38 DEV loci", flush=True)
        for c in HG38_DEV_CHROMS:
            save_d[f"{label}__{c}__p"] = d_p[c]
            save_d[f"{label}__{c}__s"] = d_s[c] if d_s is not None else np.ones(d_p[c].size, dtype=np.int8)
    np.savez_compressed(out_npz, **save_d)


def _load_gencode_tss_tes_dev() -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray]]:
    txs: dict[str, list[tuple[int, int, int]]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            if p[2] != "transcript":
                continue
            if 'gene_type "protein_coding"' not in p[8] and 'transcript_type "protein_coding"' not in p[8]:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            txs[c].append((s0, e0, st))
    out_s0, out_e0, out_tss, out_st = {}, {}, {}, {}
    for c in HG38_DEV_CHROMS:
        arr = sorted(set(txs[c]))
        if not arr:
            out_s0[c] = out_e0[c] = out_tss[c] = np.empty(0, dtype=np.int64)
            out_st[c] = np.empty(0, dtype=np.int8)
            continue
        out_s0[c] = np.asarray([x[0] for x in arr], dtype=np.int64)
        out_e0[c] = np.asarray([x[1] for x in arr], dtype=np.int64)
        out_st[c] = np.asarray([x[2] for x in arr], dtype=np.int8)
        out_tss[c] = np.where(out_st[c] > 0, out_s0[c], out_e0[c])
    return out_s0, out_e0, out_tss, out_st


def stage_proseq(lo: FastChainLiftOverSplit, hg38_seqs: dict[str, str], win501_hg38: dict[str, np.ndarray]) -> None:
    out_npz = CACHE_DIR / "proseq_gse89230_dev.npz"
    if out_npz.exists():
        print("[3/3] PRO-seq GSE89230 DEV cache already exists.", flush=True)
        return
    print("[3/3] Downloading & staging PRO-seq GSE89230 (K562 NHS & HS30 1-bp active sites) DEV...", flush=True)
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89230/suppl"
    conds = {
        "NHS": (
            f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_NHS_plusStrand.bigWig",
            f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_NHS_minusStrand.bigWig",
        ),
        "HS30": (
            f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_HS30_plusStrand.bigWig",
            f"{base}/GSE89230_Normalized_PRO-seq_K562_combined_replicates_HS30_minusStrand.bigWig",
        ),
    }
    tx_s0, tx_e0, tx_tss, tx_st = _load_gencode_tss_tes_dev()
    save_d = {}
    for cond, (up, um) in conds.items():
        fp_p = _download(up, RAW_DIR / Path(up).name)
        fp_m = _download(um, RAW_DIR / Path(um).name)
        raw_p = {c: [] for c in HG38_DEV_CHROMS}
        raw_s = {c: [] for c in HG38_DEV_CHROMS}
        for fp, s_val in [(fp_p, 1), (fp_m, -1)]:
            bw = pyBigWig.open(str(fp))
            ch = bw.chroms()
            # Keep exact 1-bp (len <= 3) Pol II active positions with |score| >= 2.0 (~top high-confidence sites)
            for c in HG38_DEV_CHROMS:
                if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                    continue
                if c not in ch:
                    continue
                ints = bw.intervals(c)
                if not ints:
                    continue
                ps = [s if (e - s == 1) else ((s + e) // 2) for (s, e, val) in ints if (e - s <= 4) and abs(val) >= 2.0]
                if ps:
                    raw_p[c].append(np.asarray(ps, dtype=np.int64))
                    raw_s[c].append(np.full(len(ps), s_val, dtype=np.int8))
            bw.close()
        in_p = {c: np.concatenate(raw_p[c]) if raw_p[c] else np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}
        in_s = {c: np.concatenate(raw_s[c]) if raw_s[c] else np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}
        all_p, all_s = _lift_and_filter(in_p, in_s, lo, hg38_seqs, win501_hg38)

        # Stratify into Paused (+15..+100 bp sense downstream of protein-coding TSS) vs Elongating (> +1000 bp inside gene)
        paus_p, paus_s, elon_p, elon_s = {}, {}, {}, {}
        for c in HG38_DEV_CHROMS:
            pa, sa = all_p[c], all_s[c]
            ts0, te0, tss, tst = tx_s0[c], tx_e0[c], tx_tss[c], tx_st[c]
            is_p = np.zeros(pa.size, dtype=bool)
            is_e = np.zeros(pa.size, dtype=bool)
            if pa.size > 0 and tss.size > 0:
                for idx_tx in range(tss.size):
                    s0, e0, st_tx, ts = int(ts0[idx_tx]), int(te0[idx_tx]), int(tst[idx_tx]), int(tss[idx_tx])
                    lo_i = int(np.searchsorted(pa, s0 - 100, side="left"))
                    hi_i = int(np.searchsorted(pa, e0 + 100, side="right"))
                    if hi_i <= lo_i:
                        continue
                    sub_p = pa[lo_i:hi_i]
                    sub_s = sa[lo_i:hi_i]
                    rel = (sub_p - ts) if st_tx > 0 else (ts - sub_p)
                    same = sub_s == st_tx
                    is_p[lo_i:hi_i] |= same & (rel >= 15) & (rel <= 100)
                    is_e[lo_i:hi_i] |= same & (rel >= 1000) & (sub_p >= s0 + 500) & (sub_p <= e0 - 500)
            paus_p[c], paus_s[c] = pa[is_p], sa[is_p]
            elon_p[c], elon_s[c] = pa[is_e & (~is_p)], sa[is_e & (~is_p)]

        for sub_name, dp, ds in [
            (f"PROseq_{cond}_All", all_p, all_s),
            (f"PROseq_{cond}_Paused", paus_p, paus_s),
            (f"PROseq_{cond}_Elongating", elon_p, elon_s),
        ]:
            tot = sum(x.size for x in dp.values())
            print(f"  {sub_name}: {tot:,} 1-bp hg38 DEV sites", flush=True)
            for c in HG38_DEV_CHROMS:
                save_d[f"{sub_name}__{c}__p"] = dp[c]
                save_d[f"{sub_name}__{c}__s"] = ds[c]
    np.savez_compressed(out_npz, **save_d)


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    print("[Stage 2B Data] Loading hg38 DEV sequences & masks...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    win501_hg38 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="DEV")
    stage_xrseq(lo, hg38_seqs, win501_hg38)
    stage_eg4_pqs(lo, hg38_seqs, win501_hg38)
    stage_proseq(lo, hg38_seqs, win501_hg38)
    print(f"All 3 extra DEV datasets staged cleanly in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
