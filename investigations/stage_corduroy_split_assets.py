#!/usr/bin/env python3
"""Split-Locked Asset Staging & Verification for Corduroy Endpoints 1-4 + E (Steer 70c).

STRICT SPLIT GUARD:
- Very first statement in `main()` calls `enforce_corduroy_split_lock(args.split, caller_path=Path(__file__))`.
- NEVER accesses `VAL_DEV` unless explicitly unlocked in `splits/CORDUROY_DEV_LOCK.json` at a clean
  descendant commit matching the single-lockfile-diff & tracked-caller checks (`Steer 68`).
- NEVER accesses `VAULT_FINAL`.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import DEV_CHROMS, VAL_DEV_CHROMS, is_vault_final
from data_loaders import (
    FastChainLiftOverSplit,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)
from investigations.corduroy_guard import enforce_corduroy_split_lock
from pilot.cp0_cp1.dsp_core import greedy_thin_sorted

DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
RAW_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_raw")
CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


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


def _split_chrom_tuple(split: str) -> tuple[str, ...]:
    if split == "DEV":
        return tuple(sorted(DEV_CHROMS["human"]))
    if split == "VAL_DEV":
        return tuple(sorted(VAL_DEV_CHROMS["human"]))
    raise PermissionError(f"REFUSED: split={split!r} is not supported in stage_corduroy_split_assets.py")


def stage_mnase_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win147_ok: dict[str, np.ndarray],
) -> Path:
    """Stage human GSE36979 MNase dyads for `split` (matching cp0_g03_dyads_and_acf.py)."""
    tag = "dev" if split == "DEV" else "valdev"
    out_tsv = STAGED_DIR / f"human_gse36979_mnase_{tag}_dyads.tsv.gz"
    if out_tsv.exists() and out_tsv.stat().st_size > 1000:
        print(f"  [MNase {split}] Using existing staged TSV: {out_tsv.name}", flush=True)
        return out_tsv

    from pyliftover import LiftOver

    target_set = set(target_chroms)
    wig36 = RAW_DIR / "GSE36979_mnase_mids_combined_147.wig.gz"
    _download(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36979/suppl/GSE36979_mnase_mids_combined_147.wig.gz",
        wig36,
    )
    lo18 = LiftOver(str(DATA_DIR / "ref" / "hg18ToHg38.over.chain.gz"))

    mn_bins18: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in target_chroms}
    cur_c = None
    cur_pos = 0
    cur_step = 1
    proc = subprocess.Popen(["gzip", "-dc", str(wig36)], stdout=subprocess.PIPE, text=True, encoding="ascii", errors="ignore")
    if proc.stdout is None:
        raise RuntimeError("Failed to open gzip stream for GSE36979")
    for line in proc.stdout:
        c0 = line[0]
        if c0 == "f" and line.startswith("fixedStep"):
            cur_c = None
            cur_pos = 1
            cur_step = 1
            for tok in line.split():
                if tok.startswith("chrom="):
                    c18 = tok.split("=", 1)[1]
                    if is_vault_final("human", c18) or c18 not in target_set:  # VERY FIRST GUARD
                        cur_c = None
                    else:
                        cur_c = c18
                elif tok.startswith("start="):
                    cur_pos = int(tok.split("=", 1)[1])
                elif tok.startswith("step="):
                    cur_step = int(tok.split("=", 1)[1])
            continue
        if c0 in ("t", "b", "#", "v") or cur_c is None:
            continue
        if c0 != "0" or line != "0\n":
            val = float(line)
            if val >= 3.0:
                b = cur_pos // 60
                cur = mn_bins18[cur_c].get(b)
                if cur is None or val > cur[1]:
                    mn_bins18[cur_c][b] = (cur_pos - 1, val)
        cur_pos += cur_step
    proc.stdout.close()
    proc.wait()

    cp0_acf_path = REPO_ROOT / "results" / "archive" / "cp0_legacy" / "cp0_g03_dyads_acf.json"
    d_min = int(json.loads(cp0_acf_path.read_text(encoding="utf-8"))["human_GSE296340"]["spatial_acf"]["D_min_bp"])
    mn_raw38: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in target_chroms}
    for c18, bins in mn_bins18.items():
        if is_vault_final("human", c18) or c18 not in target_set or not bins:
            continue
        vals = list(bins.values())
        pa = np.array([v[0] for v in vals], dtype=np.int64)
        sa = np.array([v[1] for v in vals], dtype=np.float64)
        acc = greedy_thin_sorted(pa, sa, d_min=d_min)
        for p18, sc in zip(pa[acc], sa[acc]):
            lv = lo18.convert_coordinate(c18, int(p18))
            if not lv or len(lv) != 1:
                continue
            c38, p38, _, _ = lv[0]
            if is_vault_final("human", c38) or c38 not in target_set:  # VERY FIRST GUARD
                continue
            l_c = len(hg38_seqs[c38])
            if 73 <= p38 < l_c - 74 and win147_ok[c38][p38]:
                mn_raw38[c38][0].append(int(p38))
                mn_raw38[c38][1].append(float(sc))

    STAGED_DIR.mkdir(parents=True, exist_ok=True)
    tot_mn = 0
    with gzip.open(out_tsv, "wt", encoding="ascii") as fh:
        fh.write("chrom\tpos0\tscore\n")
        for c in target_chroms:
            pl, sl = mn_raw38[c]
            if not pl:
                continue
            pa = np.array(pl, dtype=np.int64)
            sa = np.array(sl, dtype=np.float64)
            acc = greedy_thin_sorted(pa, sa, d_min=d_min)
            tot_mn += int(acc.size)
            for p_v, s_v in zip(pa[acc], sa[acc]):
                fh.write(f"{c}\t{int(p_v)}\t{float(s_v):.4f}\n")
    print(f"  [MNase {split}] Staged {tot_mn:,} thinned hg38 dyads -> {out_tsv}", flush=True)
    return out_tsv


def _load_gencode_tss_tes_split(split: str, target_chroms: tuple[str, ...]) -> tuple[dict, dict, dict, dict]:
    target_set = set(target_chroms)
    txs: dict[str, list[tuple[int, int, int]]] = {c: [] for c in target_chroms}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if is_vault_final("human", c) or c not in target_set:  # VERY FIRST GUARD
                continue
            if p[2] != "transcript":
                continue
            if 'gene_type "protein_coding"' not in p[8] and 'transcript_type "protein_coding"' not in p[8]:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            txs[c].append((s0, e0, st))
    out_s0, out_e0, out_tss, out_st = {}, {}, {}, {}
    for c in target_chroms:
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


def stage_proseq_for_split(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win501_hg38: dict[str, np.ndarray],
) -> Path:
    """Stage PRO-seq GSE89230 for `split` (matching stage_extra_dev_datasets.py)."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out_npz = CACHE_DIR / f"proseq_gse89230_{split.lower()}.npz"
    if out_npz.exists() and out_npz.stat().st_size > 1000:
        print(f"  [PRO-seq {split}] Using existing cache: {out_npz.name}", flush=True)
        return out_npz

    target_set = set(target_chroms)
    lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split=split)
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
    tx_s0, tx_e0, tx_tss, tx_st = _load_gencode_tss_tes_split(split, target_chroms)
    save_d = {}
    for cond, (up, um) in conds.items():
        fp_p = _download(up, RAW_DIR / Path(up).name)
        fp_m = _download(um, RAW_DIR / Path(um).name)
        raw_p = {c: [] for c in target_chroms}
        raw_s = {c: [] for c in target_chroms}
        for fp, s_val in [(fp_p, 1), (fp_m, -1)]:
            bw = pyBigWig.open(str(fp))
            ch = bw.chroms()
            for c in target_chroms:
                if is_vault_final("human", c) or c not in target_set:  # VERY FIRST GUARD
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

        # Lift hg19 -> hg38 strictly within target_set
        by_p: dict[str, list[np.ndarray]] = {c: [] for c in target_chroms}
        by_s: dict[str, list[np.ndarray]] = {c: [] for c in target_chroms}
        for c in target_chroms:
            if not raw_p[c]:
                continue
            arr = np.concatenate(raw_p[c])
            st_a = np.concatenate(raw_s[c])
            ok, q_ci, q_pos = lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos, st_ok = q_ci[ok], q_pos[ok], st_a[ok]
            for ti, tc in enumerate(lo.chrom_list):
                if is_vault_final("human", tc) or tc not in target_set:  # VERY FIRST GUARD
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_p[tc].append(q_pos[m])
                    by_s[tc].append(st_ok[m])

        all_p, all_s = {}, {}
        for c in target_chroms:
            if not by_p[c]:
                all_p[c] = np.empty(0, dtype=np.int64)
                all_s[c] = np.empty(0, dtype=np.int8)
                continue
            pa = np.concatenate(by_p[c])
            sa = np.concatenate(by_s[c])
            l_c = len(hg38_seqs[c])
            valid = (pa >= 252) & (pa < l_c - 252)
            pa, sa = pa[valid], sa[valid]
            wmask = win501_hg38[c][pa]
            pa, sa = pa[wmask], sa[wmask]
            ord_i = np.argsort(pa)
            all_p[c], all_s[c] = pa[ord_i], sa[ord_i]

        paus_p, paus_s, elon_p, elon_s = {}, {}, {}, {}
        for c in target_chroms:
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
            print(f"  [PRO-seq {split}] {sub_name}: {tot:,} 1-bp hg38 sites", flush=True)
            for c in target_chroms:
                save_d[f"{sub_name}__{c}__p"] = dp[c]
                save_d[f"{sub_name}__{c}__s"] = ds[c]

    np.savez_compressed(out_npz, **save_d)
    return out_npz


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage/verify Corduroy split assets for Endpoints 1-4 + E.")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV"])
    args = parser.parse_args()

    # VERY FIRST STATEMENT: hard split & caller provenance guard (Steers 66a, 68a-c, 70c)
    lock_info = enforce_corduroy_split_lock(args.split, caller_path=Path(__file__))
    t0 = time.time()
    target_chroms = _split_chrom_tuple(args.split)
    print(f"[stage_corduroy_split_assets] Authorized split={args.split} ({len(target_chroms)} chroms)", flush=True)
    if "_provenance" in lock_info:
        print(f"  Provenance: {json.dumps(lock_info['_provenance'])}", flush=True)

    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks(args.split)
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in target_chroms}

    # Verify/stage Track 1, Track 2 PFV, Track 4 UV_CPD caches via guarded data_loaders
    t1 = load_track1_somatic(args.split, hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", args.split, hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", args.split, hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", args.split, hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", args.split, hg38_seqs, win147_ok)

    # Check GSE296340 chemical dyads (staged in AUDIT 2 / CP0)
    dy_tag = "dev" if args.split == "DEV" else "valdev"
    chem_tsv = STAGED_DIR / f"human_gse296340_interphase_{dy_tag}_dyads_shiftm1.tsv.gz"
    if not chem_tsv.exists():
        raise FileNotFoundError(f"Missing required GSE296340 staged file for {args.split}: {chem_tsv}")

    mnase_tsv = stage_mnase_for_split(args.split, target_chroms, hg38_seqs, win147_ok)
    proseq_npz = stage_proseq_for_split(args.split, target_chroms, hg38_seqs, win501)

    manifest = {
        "split": args.split,
        "provenance": lock_info.get("_provenance", {"mode": lock_info.get("mode", "DEV_ONLY")}),
        "assets": {
            "gse296340_chem_tsv": {"path": str(chem_tsv), "sha256": _sha256_file(chem_tsv)},
            "gse36979_mnase_tsv": {"path": str(mnase_tsv), "sha256": _sha256_file(mnase_tsv)},
            "proseq_npz": {"path": str(proseq_npz), "sha256": _sha256_file(proseq_npz)},
            "sbs17b_raw": sum(v.size for v in t1["SBS17b"][0].values()),
            "pfv_wt_raw": sum(v.size for v in pfv_wt.values()),
            "pfv_naked_raw": sum(v.size for v in pfv_nak.values()),
            "uv_cell_raw": sum(v.size for v in uv_cell.values()),
            "uv_naked_raw": sum(v.size for v in uv_nak.values()),
        },
        "elapsed_sec": time.time() - t0,
    }
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
