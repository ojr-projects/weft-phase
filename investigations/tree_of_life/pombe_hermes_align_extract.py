"""Exact Pass-38/41 Steer-167/208 alignment & insertion extraction for S. pombe Hermes (Guo 2013).

Processes raw Guo et al. 2013 (SRP007662 / PMC3781984) cellular (`SRR327340`, 50 nt GAII)
and naked-DNA (`SRR836165`, 100 nt HiSeq 2500) reads directly onto ASM294v2 (`GCF_000002945.1`),
bypassing Sanger Feb-2011 build drift and enforcing identical 5' TIR trimming, full post-TIR
3' linker (`GTCCCTTAAGCGGAG...`) trimming BEFORE the matched 40-nt genomic cap (Steer 208),
and shared minimum post-linker insert length (>= 25 nt; also tracking >= 31 nt) before
unique end-to-end bowtie2 alignment.

Zero AST `assert` statements (`python3 -O` safe).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

NUC_CHROMS: tuple[str, ...] = ("NC_003424.3", "NC_003423.3", "NC_003421.2")
CHROM_TO_IDX: dict[str, int] = {c: i for i, c in enumerate(NUC_CHROMS)}
GSM_TO_IDX: dict[str, int] = {"chr1": 0, "chr2": 1, "chr3": 2}

DATA_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/pombe_hermes")
REF_DIR = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/spombe_h4s47c_gse46975")
ASM_FASTA = REF_DIR / "spombe_ASM294v2.genomic.fna.gz"
GSM_ALIGN = REF_DIR / "GSM1142337_Spombe_Exp1_alignment.txt.gz"
BT2_INDEX = DATA_DIR / "bt2_idx" / "asm294v2"
CACHE_NPZ = DATA_DIR / "hermes_asm294v2_sites.npz"
CACHE_META = DATA_DIR / "hermes_asm294v2_meta.json"

VDB_DUMP_BIN = "/home/oliver/micromamba/envs/ribo_align/bin/vdb-dump"
BOWTIE2_BIN = "/home/oliver/micromamba/envs/ribo_align/bin/bowtie2"
BOWTIE2_BUILD_BIN = "/home/oliver/micromamba/envs/ribo_align/bin/bowtie2-build"

LINKER_CORE = "GTCCCTTA"
LINKER_TAIL_PREFIXES = ("GTCCCTT", "GTCCCT", "GTCCC")
TIR_MOTIF = "TTCTCTG"


def sha256_file(path: Path) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required file: {path}")
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_bt2_index() -> None:
    if (DATA_DIR / "bt2_idx" / "asm294v2.1.bt2").is_file():
        return
    (DATA_DIR / "bt2_idx").mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [BOWTIE2_BUILD_BIN, "--quiet", str(ASM_FASTA), str(BT2_INDEX)],
        check=True,
    )


def _trim_3p_linker(seq: str) -> tuple[str, bool]:
    idx = seq.find(LINKER_CORE)
    if idx != -1:
        return seq[:idx], True
    for pref in LINKER_TAIL_PREFIXES:
        if seq.endswith(pref):
            return seq[: -len(pref)], True
    return seq, False


def _extract_and_align_one(
    sra_path: Path,
    tir_end_offset: int,
    label: str,
    threads: int = 8,
    min_insert_len: int = 25,
    max_insert_len: int = 40,
) -> tuple[dict[tuple[int, int, int], list[int]], dict[str, Any]]:
    """Stream SRA reads -> identical Pass 38 trim -> collapse -> unique end-to-end bowtie2."""
    if not sra_path.is_file():
        raise FileNotFoundError(f"Missing SRA archive: {sra_path}")
    t0 = time.perf_counter()
    tmp_dir = DATA_DIR / f"tmp_{label}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    cmd_dump = [
        VDB_DUMP_BIN,
        "-f",
        "tab",
        "-C",
        "READ",
        str(sra_path),
    ]
    proc = subprocess.Popen(cmd_dump, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=1 << 20)
    if proc.stdout is None:
        raise RuntimeError("Failed to open stdout pipe from vdb-dump")

    n_total = 0
    n_tir_ok = 0
    n_linker = 0
    n_linker_within_40nt = 0
    n_short_or_n = 0
    n_kept_reads = 0
    distinct_counts: dict[str, int] = {}
    tir_start = tir_end_offset - len(TIR_MOTIF)
    tir_bytes = TIR_MOTIF.encode("ascii")
    linker_bytes = LINKER_CORE.encode("ascii")
    tail_bytes = tuple(p.encode("ascii") for p in LINKER_TAIL_PREFIXES)

    for s_line in proc.stdout:
        n_total += 1
        seq_b = s_line.rstrip(b"\r\n")
        if len(seq_b) < tir_end_offset or seq_b[tir_start:tir_end_offset] != tir_bytes:
            continue
        n_tir_ok += 1
        # Steer 208 (completes Pass 38 Steer 167): trim 3' linker on full post-TIR read BEFORE 40-nt cap
        g = seq_b[tir_end_offset:]
        l_idx = g.find(linker_bytes)
        if l_idx != -1:
            n_linker += 1
            if l_idx < max_insert_len:
                n_linker_within_40nt += 1
            g = g[:l_idx]
        else:
            for tb in tail_bytes:
                if g.endswith(tb):
                    n_linker += 1
                    g = g[: -len(tb)]
                    if len(g) < max_insert_len:
                        n_linker_within_40nt += 1
                    break
        if len(g) > max_insert_len:
            g = g[:max_insert_len]
        if len(g) < min_insert_len or (b"N" in g):
            n_short_or_n += 1
            continue
        n_kept_reads += 1
        gs = g.decode("ascii")
        prev = distinct_counts.get(gs)
        distinct_counts[gs] = 1 if prev is None else prev + 1

    stderr_txt = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"vdb-dump failed for {sra_path} (rc={rc}): {stderr_txt[:400]}")

    t_dump = time.perf_counter() - t0
    print(
        f"[{label}] parsed {n_total:,} reads in {t_dump:.1f}s | TIR_ok={n_tir_ok:,} "
        f"({100.0*n_tir_ok/max(1,n_total):.1f}%) | linker={n_linker:,} ({100.0*n_linker/max(1,n_tir_ok):.1f}%) "
        f"| kept={n_kept_reads:,} | distinct={len(distinct_counts):,}",
        flush=True,
    )

    # Write distinct trimmed reads to temporary FASTA for bowtie2 unique end-to-end alignment
    fa_path = tmp_dir / f"{label}_distinct.fa"
    seq_list: list[str] = []
    cnt_list: list[int] = []
    with fa_path.open("w", encoding="ascii") as fh:
        for idx, (seq_s, cnt) in enumerate(distinct_counts.items()):
            fh.write(f">{idx}\n{seq_s}\n")
            seq_list.append(seq_s)
            cnt_list.append(cnt)
    del distinct_counts

    # End-to-end alignment with zero indels (--rdg 20,20 --rfg 20,20), <= 1 mismatch (-6), -k 2
    cmd_bt2 = [
        BOWTIE2_BIN,
        "-x",
        str(BT2_INDEX),
        "-f",
        "-U",
        str(fa_path),
        "-p",
        str(threads),
        "--end-to-end",
        "--no-head",
        "--no-unal",
        "-k",
        "2",
        "-N",
        "1",
        "-L",
        "20",
        "--score-min",
        "C,-6,0",
        "--rdg",
        "20,20",
        "--rfg",
        "20,20",
    ]
    t_aln0 = time.perf_counter()
    p_bt2 = subprocess.Popen(cmd_bt2, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
    if p_bt2.stdout is None:
        raise RuntimeError("Failed to open stdout pipe from bowtie2")

    # Collect per-read hits (up to 2 per read because -k 2)
    # Since bowtie2 emits hits for each read consecutively, track current qname.
    sites: dict[tuple[int, int, int], list[int]] = {}
    # value = [total_reads, reads_ge31, reads_nm0]
    n_distinct_mapped_unique = 0
    n_distinct_multi = 0
    n_reads_mapped_unique = 0
    n_reads_nm0 = 0
    n_reads_mt_skipped = 0

    cur_q: int = -1
    cur_hits: list[tuple[str, int, int, int, int, int]] = []  # (rname, flag, pos0, qlen, as_val, nm_val)

    def _flush_hits(q_id: int, hits: list[tuple[str, int, int, int, int, int]]) -> None:
        nonlocal n_distinct_mapped_unique, n_distinct_multi, n_reads_mapped_unique, n_reads_nm0, n_reads_mt_skipped
        if not hits:
            return
        if len(hits) > 1:
            hits.sort(key=lambda x: x[4], reverse=True)
            if hits[0][4] == hits[1][4]:
                n_distinct_multi += 1
                return
        rname, flag, pos0, qlen, _, nm_val = hits[0]
        if nm_val > 1:
            return
        c_idx = CHROM_TO_IDX.get(rname)
        if c_idx is None:
            n_reads_mt_skipped += cnt_list[q_id]
            return
        strand_bit = 1 if (flag & 16) else 0  # 0='+', 1='-'
        # Exact 0-based '+'-ref coordinate of first genomic base 3' of ...TTCTCTG:
        p0 = pos0 if strand_bit == 0 else (pos0 + qlen - 1)
        cnt = cnt_list[q_id]
        n_distinct_mapped_unique += 1
        n_reads_mapped_unique += cnt
        if nm_val == 0:
            n_reads_nm0 += cnt
        key = (c_idx, strand_bit, p0)
        rec = sites.get(key)
        ge31 = cnt if qlen >= 31 else 0
        nm0_c = cnt if nm_val == 0 else 0
        if rec is None:
            sites[key] = [cnt, ge31, nm0_c]
        else:
            rec[0] += cnt
            rec[1] += ge31
            rec[2] += nm0_c

    for line in p_bt2.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 12:
            continue
        q_id = int(parts[0])
        flag = int(parts[1])
        if flag & 4:
            continue
        rname = parts[2]
        pos0 = int(parts[3]) - 1
        cigar = parts[5]
        qlen = len(seq_list[q_id])
        if cigar != f"{qlen}M":
            continue
        as_val = -999
        nm_val = 99
        for tag in parts[11:]:
            if tag.startswith("AS:i:"):
                as_val = int(tag[5:])
            elif tag.startswith("NM:i:"):
                nm_val = int(tag[5:])
        if q_id != cur_q:
            if cur_q >= 0:
                _flush_hits(cur_q, cur_hits)
            cur_q = q_id
            cur_hits = [(rname, flag, pos0, qlen, as_val, nm_val)]
        else:
            cur_hits.append((rname, flag, pos0, qlen, as_val, nm_val))
    if cur_q >= 0:
        _flush_hits(cur_q, cur_hits)

    bt2_err = p_bt2.stderr.read() if p_bt2.stderr else ""
    rc_bt2 = p_bt2.wait()
    if rc_bt2 != 0:
        raise RuntimeError(f"bowtie2 failed for {label} (rc={rc_bt2}): {bt2_err[:400]}")

    fa_path.unlink(missing_ok=True)
    try:
        tmp_dir.rmdir()
    except OSError:
        pass

    t_aln = time.perf_counter() - t_aln0
    print(
        f"[{label}] bowtie2 aligned in {t_aln:.1f}s | unique_sites={len(sites):,} "
        f"| unique_reads={n_reads_mapped_unique:,} (NM=0: {100.0*n_reads_nm0/max(1,n_reads_mapped_unique):.1f}%)",
        flush=True,
    )
    stats = {
        "label": label,
        "sra_path": str(sra_path),
        "sra_bytes": sra_path.stat().st_size,
        "sra_sha256": sha256_file(sra_path),
        "tir_end_offset_nt": tir_end_offset,
        "min_insert_len_nt": min_insert_len,
        "max_insert_len_nt": max_insert_len,
        "trim_order": "trim_3p_linker_before_40nt_cap_steer208",
        "n_raw_reads": n_total,
        "n_tir_matched": n_tir_ok,
        "frac_tir_matched": round(n_tir_ok / max(1, n_total), 5),
        "n_3p_linker_trimmed": n_linker,
        "frac_3p_linker_among_tir": round(n_linker / max(1, n_tir_ok), 5),
        "n_3p_linker_within_40nt": n_linker_within_40nt,
        "frac_3p_linker_within_40nt_among_tir": round(n_linker_within_40nt / max(1, n_tir_ok), 5),
        "n_short_or_N_dropped": n_short_or_n,
        "n_reads_passed_trim": n_kept_reads,
        "n_distinct_trimmed_seqs": len(seq_list),
        "n_distinct_unique_mapped": n_distinct_mapped_unique,
        "n_distinct_multimapped_dropped": n_distinct_multi,
        "n_reads_unique_nuclear": n_reads_mapped_unique,
        "n_reads_nm0_nuclear": n_reads_nm0,
        "n_reads_mt_skipped": n_reads_mt_skipped,
        "n_unique_pos_strand_sites": len(sites),
        "elapsed_dump_sec": round(t_dump, 2),
        "elapsed_align_sec": round(t_aln, 2),
    }
    return sites, stats


def _extract_gse46975_dyads(max_pairs: int = 300_000) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Sample paired-end 125-175 bp GSE46975 fragment midpoints (broad occupancy envelope, non-rotational)."""
    chroms: list[int] = []
    centers: list[int] = []
    frag_lens: list[int] = []
    n_pairs = 0
    with gzip.open(GSM_ALIGN, "rt", encoding="ascii", errors="ignore") as fh:
        while n_pairs < max_pairs:
            l1 = fh.readline()
            if not l1:
                break
            l2 = fh.readline()
            if not l2:
                break
            p1 = l1.split()
            p2 = l2.split()
            if len(p1) < 5 or len(p2) < 5:
                continue
            if p1[0].split("_F")[0] != p2[0].split("_F")[0]:
                continue
            if p1[1] != p2[1] or p1[2] == p2[2]:
                continue
            c_idx = GSM_TO_IDX.get(p1[1])
            if c_idx is None:
                continue
            # Fragment spans [min_start, max_end] in 1-based coords -> 0-based midpoint
            st = min(int(p1[3]), int(p2[3])) - 1
            en = max(int(p1[4]), int(p2[4])) - 1
            flen = en - st + 1
            if 125 <= flen <= 175:
                chroms.append(c_idx)
                centers.append((st + en) // 2)
                frag_lens.append(flen)
                n_pairs += 1
    c_arr = np.asarray(chroms, dtype=np.int8)
    x_arr = np.asarray(centers, dtype=np.int32)
    meta = {
        "source_file": str(GSM_ALIGN),
        "sha256": sha256_file(GSM_ALIGN),
        "profile_type": "broad_125_175bp_fragment_midpoint_envelope_non_rotational",
        "n_dyads_sampled": int(x_arr.size),
        "median_frag_len_bp": float(np.median(frag_lens)) if frag_lens else 0.0,
    }
    return c_arr, x_arr, meta


def _pack_sites(sites: dict[tuple[int, int, int], list[int]]) -> tuple[np.ndarray, ...]:
    keys = sorted(sites.keys())
    n = len(keys)
    ch = np.empty(n, dtype=np.int8)
    st = np.empty(n, dtype=np.int8)
    p0 = np.empty(n, dtype=np.int32)
    cnt = np.empty(n, dtype=np.int32)
    cnt31 = np.empty(n, dtype=np.int32)
    nm0 = np.empty(n, dtype=np.int32)
    for i, k in enumerate(keys):
        ch[i], st[i], p0[i] = k
        v = sites[k]
        cnt[i], cnt31[i], nm0[i] = v[0], v[1], v[2]
    return ch, st, p0, cnt, cnt31, nm0


def build_or_load_cache(force: bool = False, threads: int = 8) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    if (not force) and CACHE_NPZ.is_file() and CACHE_META.is_file():
        meta = json.loads(CACHE_META.read_text(encoding="utf-8"))
        if (
            meta.get("cache_schema") == "steer208_trim_before_cap_v2"
            and meta.get("naked", {}).get("trim_order") == "trim_3p_linker_before_40nt_cap_steer208"
        ):
            data = dict(np.load(CACHE_NPZ))
            return data, meta

    ensure_bt2_index()
    cell_sites, cell_stats = _extract_and_align_one(
        DATA_DIR / "SRR327340.sra", tir_end_offset=10, label="cellular_SRR327340", threads=threads
    )
    naked_sites, naked_stats = _extract_and_align_one(
        DATA_DIR / "SRR836165.sra", tir_end_offset=44, label="naked_SRR836165", threads=threads
    )
    dyad_ch, dyad_pos, dyad_meta = _extract_gse46975_dyads(max_pairs=200_000)

    c_ch, c_st, c_p0, c_cnt, c_cnt31, c_nm0 = _pack_sites(cell_sites)
    n_ch, n_st, n_p0, n_cnt, n_cnt31, n_nm0 = _pack_sites(naked_sites)

    arrays = {
        "cell_chrom": c_ch,
        "cell_strand": c_st,
        "cell_p0": c_p0,
        "cell_reads": c_cnt,
        "cell_reads_ge31": c_cnt31,
        "cell_reads_nm0": c_nm0,
        "naked_chrom": n_ch,
        "naked_strand": n_st,
        "naked_p0": n_p0,
        "naked_reads": n_cnt,
        "naked_reads_ge31": n_cnt31,
        "naked_reads_nm0": n_nm0,
        "dyad_chrom": dyad_ch,
        "dyad_pos": dyad_pos,
    }
    np.savez_compressed(CACHE_NPZ, **arrays)
    meta = {
        "cache_schema": "steer208_trim_before_cap_v2",
        "asm294v2_fasta": str(ASM_FASTA),
        "asm294v2_sha256": sha256_file(ASM_FASTA),
        "cache_npz": str(CACHE_NPZ),
        "cache_npz_sha256": sha256_file(CACHE_NPZ),
        "cellular": cell_stats,
        "naked": naked_stats,
        "gse46975_dyads": dyad_meta,
    }
    CACHE_META.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return arrays, meta


if __name__ == "__main__":
    build_or_load_cache(force=("--force" in sys.argv))
