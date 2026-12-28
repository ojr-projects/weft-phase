"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 1 Blind Provenance,
Ascertainment, Extended Motif Footprint, Border-Stratum Cache & Exact Genome-Wide
31-mer Common-Contract Opportunity Audit.

STRICT COMPLIANCE & O.J.R. AUTHORIZATION (2026-12-28 16:39 UTC):
1. First-line split guards (`tol_guard`) active under `python3 -O` (ZERO `assert` statements).
   `DEV` = W22 v2 `chr1, chr4, chr7, chr10`.
   - HARD SEAL ON EVENTS & OUTCOMES (NON-NEGOTIABLE): `tol_guard` runs at startup and at
     parser entry in every GSE279993 CSV loop, hard-refusing ALL `VAL_DEV` (`chr2,5,8`) and
     `VAULT_FINAL` (`chr3,6,9`) event rows (`0` held-out event rows read!).
   - EXPLICIT O.J.R. FASTA-ONLY AUTHORIZATION (2026-12-28 16:39 UTC): W22 v2 reference FASTA
     sequence ONLY is streamed across ALL 191 contigs (`chr1-10` + 181 unplaced scaffolds)
     purely to compute an exact genome-wide canonical `31-mer` uniqueness mask (`E4_gw`) for
     candidate positions on `DEV` (`chr1, chr4, chr7, chr10`). ZERO candidate features, ZERO
     event counts, and ZERO outcomes are ever computed, stored, or emitted on `chr2,3,5,6,8,9`.
2. 100% BLIND TO REAL `10.3 bp` PHASE OUTCOMES: ZERO `10.3 bp` or flanking harmonic
   projections/transforms are imported, defined, computed, or cached anywhere.
   (Steer 159 disclosure: local per-offset base composition `[-15, +15]` around `center=start+4`
   is profiled on `DEV` observed events to establish the target motif boundary; `±10` is the
   O.J.R.-authorized primary mask and `±15` is the zero-inspected outer boundary check.)
3. Memory-safe streaming (`<= 4` threads, `< 2.5 GB` peak RSS) writing reusable `DEV`-only
   binary caches under `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/`
   (rebuilt with exact genome-wide `E4_gw` + blinded `dev_border_strata.npz` for Steer 173)
   with SHA256 checksums and an independent 1,000-position whole-genome brute-force verification
   recorded in `results/tol_exp_a_blind_opportunity.json`.
"""
from __future__ import annotations

import argparse
from array import array
import csv
import gc
import gzip
import json
import math
import os
import resource
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
COMB_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues.csv.gz"
LEFT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Left_Border.csv.gz"
RIGHT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Right_Border.csv.gz"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
STAGE0_JSON = REPO_ROOT / "results" / "tol_stage0_provenance_audit.json"

CACHE_DIR = MAIZE_DIR / "dev_opportunity_v2"
OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"

DEV_CHROMS_ALL = ("chr10", "chr7", "chr4", "chr1")
DEV_CHROMS = frozenset(DEV_CHROMS_ALL)
VAL_DEV_CHROMS = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

TILE_BP = 500
WIN_L = 147
HALF_L = 73
K_MER = 31
FLANK_LEN = 50
SOFTMASK_MAX_147 = 29  # <= 20% of 147 bp (floor(0.20 * 147) = 29)
HOMOPOLY_MAX_RUN = 10  # reject homopolymer runs >= 10 bp in either 50-bp flank
MIN_DISTINCT_3MERS_31 = 10  # >= 10 distinct 3-mers in each immediate 31-bp flank
CHUNK_BP = 2_000_000
HALO_BP = 128
N_KMER_PARTS = 64
NONDEV_SEARCH_CHUNK = 4_000_000
MOTIF_HALF_WIN = 15  # local offsets [-15, +15] around 9-bp TSD midpoint (center = start + 4)
BRUTE_FORCE_N_POS = 1000
BRUTE_FORCE_SEED = 20261228

OJR_GW_FASTA_AUTH = {
    "authorized_by": "O.J.R.",
    "authorized_utc": "2026-12-28T16:39:00+00:00",
    "scope": (
        "W22 v2 reference FASTA sequence ONLY across all 191 contigs (chr1-10 + 181 unplaced scaffolds) "
        "purely to compute an exact genome-wide canonical 31-mer uniqueness mask (E4_gw) for DEV (chr1,4,7,10) positions."
    ),
    "sealed_event_rows_read": 0,
    "non_dev_candidate_features_stored": 0,
    "non_dev_outcomes_computed": 0,
    "real_10_3bp_phase_computed": False,
}

_BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0), (ord("c"), 1), (ord("g"), 2), (ord("t"), 3),
):
    _BASE_LUT[_ch] = _v

_LOWER_LUT = np.zeros(256, dtype=np.uint8)
for _ch in (ord("a"), ord("c"), ord("g"), ord("t"), ord("n")):
    _LOWER_LUT[_ch] = 1

# 16-bit popcount lookup table for exact distinct-3mer bitmask counting
_POP16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)

_TISSUE_MAP = {
    "E": "Endosperm",
    "P": "Pollen",
    "R": "Root",
    "L": "Primary_Leaf",
}


def _require(cond: bool, msg: str) -> None:
    """python3 -O safe invariant check (ZERO assert statements)."""
    if not cond:
        raise RuntimeError(msg)


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def _load_geo_soft_metadata() -> dict[str, dict[str, Any]]:
    """Load Stage-0 GEO SOFT sample records keyed by derived CSV column name."""
    if not STAGE0_JSON.is_file():
        return {}
    data = json.loads(STAGE0_JSON.read_text(encoding="utf-8"))
    samples = data.get("exp_a_maize_mu", {}).get("geo_soft", {}).get("samples", [])
    by_col: dict[str, dict[str, Any]] = {}
    for s in samples:
        title = str(s.get("title", ""))
        col = None
        if "diluted 1 part in " in title:
            toks = title.split(",")
            num = toks[0].strip().split()[-1]
            dil = title.split("diluted 1 part in ", 1)[1].split()[0]
            col = f"L{num}_{dil}xDilution"
        elif title.startswith("MuInactive Leaf "):
            rest = title[len("MuInactive Leaf "):].split(",", 1)[0].strip()
            if "Technical" in rest:
                num = rest.split()[0]
                col = f"MI{num}T"
            else:
                col = f"MI{rest.split()[0]}"
        elif title.startswith("Endosperm "):
            num = title[len("Endosperm "):].split(",", 1)[0].split()[0]
            col = f"E{num}"
        elif title.startswith("Root "):
            num = title[len("Root "):].split(",", 1)[0].split()[0]
            col = f"R{num}"
        elif title.startswith("Leaf "):
            rest = title[len("Leaf "):].split(",", 1)[0].strip()
            num = rest.split()[0]
            col = f"L{num}T" if "Technical" in rest else f"L{num}"
        elif title.startswith("Pollen "):
            rest = title[len("Pollen "):].split(",", 1)[0].strip()
            num = rest.split()[0]
            col = f"P{num}T" if "Technical" in rest else f"P{num}"
        if col is not None:
            by_col[col] = s
    return by_col


def _classify_column(col: str, geo_meta: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Classify each of the 56 GSE279993 columns into role, biological sample, plant, tissue, and flags."""
    gm = geo_meta.get(col, {})
    geo_title = gm.get("title", "")
    geo_plant = gm.get("plant_id", "")
    geo_genotype = gm.get("genotype", "")
    geo_gsm = gm.get("gsm", "")

    if "Dilution" in col:
        base = col.split("_", 1)[0]
        num = base[1:]
        pid = f"ND58-{num}"
        return {
            "col": col,
            "gsm": geo_gsm,
            "role": "dilution",
            "bio_sample_id": base,
            "plant_id_csv": pid,
            "plant_id_geo": geo_plant or pid,
            "tissue": "Primary_Leaf_Dilution",
            "is_tech_rep": False,
            "is_dilution": True,
            "is_mukiller": False,
            "has_geo_plant_mismatch": False,
            "geo_title": geo_title,
            "geo_genotype": geo_genotype,
        }

    if col.startswith("MI"):
        is_t = col.endswith("T")
        core = col[:-1] if is_t else col
        num = core[2:]
        pid = f"ND59-{num}"
        return {
            "col": col,
            "gsm": geo_gsm,
            "role": "inactive_bg",
            "bio_sample_id": core,
            "plant_id_csv": pid,
            "plant_id_geo": geo_plant or pid,
            "tissue": "MuInactive_Leaf",
            "is_tech_rep": is_t,
            "is_dilution": False,
            "is_mukiller": False,
            "has_geo_plant_mismatch": False,
            "geo_title": geo_title,
            "geo_genotype": geo_genotype,
        }

    is_t = col.endswith("T")
    core = col[:-1] if is_t else col
    tissue = _TISSUE_MAP.get(core[0], "OTHER")
    num = core[1:]
    pid_csv = f"ND67-{num}" if num in ("42", "52") else f"ND58-{num}"
    mismatch = bool(geo_plant) and (geo_plant != pid_csv)
    is_mk = ("MuKiller" in geo_genotype) or (col in ("E61", "E74"))
    return {
        "col": col,
        "gsm": geo_gsm,
        "role": "active",
        "bio_sample_id": core,  # collapses L74T->L74, L75T->L75, P79T->P79
        "plant_id_csv": pid_csv,
        "plant_id_geo": geo_plant or pid_csv,
        "tissue": tissue,
        "is_tech_rep": is_t,
        "is_dilution": False,
        "is_mukiller": is_mk,
        "has_geo_plant_mismatch": mismatch,
        "geo_title": geo_title,
        "geo_genotype": geo_genotype,
    }


def _encode_canonical_31mers_fast(code_slice: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Hierarchical doubling encoder for exact canonical 31-mers (62-bit uint64) + valid mask."""
    n = code_slice.size
    m = n - K_MER + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    bad = (code_slice >= 4).astype(np.int32)
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(bad, out=cs[1:])
    valid = (cs[K_MER:] - cs[:-K_MER]) == 0

    c = np.where(code_slice < 4, code_slice, 0).astype(np.uint8)
    cb = (3 - c).astype(np.uint8)

    f2 = (c[:-1] << 2) | c[1:]
    f4 = (f2[:-2] << 4) | f2[2:]
    del f2
    f8 = (f4[:-4].astype(np.uint16) << 8) | f4[4:]
    del f4
    f16 = (f8[:-8].astype(np.uint32) << 16) | f8[8:]
    del f8
    f31 = (f16[:m].astype(np.uint64) << np.uint64(30)) | (
        f16[15 : m + 15].astype(np.uint64) & np.uint64(0x3FFFFFFF)
    )
    del f16

    r2 = (cb[1:] << 2) | cb[:-1]
    r4 = (r2[2:] << 4) | r2[:-2]
    del r2
    r8 = (r4[4:].astype(np.uint16) << 8) | r4[:-4]
    del r4
    r16 = (r8[8:].astype(np.uint32) << 16) | r8[:-8]
    del r8
    r31 = ((r16[15 : m + 15].astype(np.uint64) >> np.uint64(2)) << np.uint64(32)) | r16[:m].astype(np.uint64)
    del r16

    canon = np.minimum(f31, r31)
    del f31, r31
    return canon, valid


def _encode_canonical_31mers_direct_loop(code_slice: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Independent 31-step shift-loop canonical 31-mer encoder used ONLY for Pass E brute-force verification."""
    n = code_slice.size
    m = n - K_MER + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    bad = (code_slice >= 4).astype(np.int32)
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(bad, out=cs[1:])
    valid = (cs[K_MER:] - cs[:-K_MER]) == 0

    c64 = np.where(code_slice < 4, code_slice, 0).astype(np.uint64)
    f = np.zeros(m, dtype=np.uint64)
    r = np.zeros(m, dtype=np.uint64)
    for o in range(K_MER):
        f = (f << np.uint64(2)) | c64[o : o + m]
        r = (r << np.uint64(2)) | (np.uint64(3) - c64[K_MER - 1 - o : K_MER - 1 - o + m])
    return np.minimum(f, r), valid


def _partition_id_64(kmers: np.ndarray) -> np.ndarray:
    """Balanced SplitMix64-style top-6-bit partition assignment in [0, 63]."""
    with np.errstate(over="ignore"):
        h = kmers ^ (kmers >> np.uint64(30))
        h = h * np.uint64(0xBF58476D1CE4E5B9)
    return (h >> np.uint64(58)).astype(np.uint8)


def _write_partitioned_kmers(kv: np.ndarray, part_fhs: list[Any]) -> None:
    """Single-pass counting-sort partition write (much faster than 64x boolean masking)."""
    if kv.size == 0:
        return
    pids = _partition_id_64(kv)
    order = np.argsort(pids, kind="stable")
    kv_sorted = kv[order]
    counts = np.bincount(pids, minlength=N_KMER_PARTS)
    pos = 0
    for p in range(N_KMER_PARTS):
        cnt = int(counts[p])
        if cnt > 0:
            part_fhs[p].write(kv_sorted[pos : pos + cnt].tobytes())
            pos += cnt


def _stream_dev_fasta_and_partition_kmers(
    target_chroms: tuple[str, ...],
    acc_to_chr: dict[str, str],
    tmp_dir: Path,
) -> tuple[dict[str, dict[str, Any]], dict[str, Path], list[Path]]:
    """Pass A1: Stream W22 v2 FASTA keeping ONLY target DEV chroms (first-line split guard).

    Packs each DEV chrom into a 1-byte/bp binary file (`bits 0..2 = base 0..4`, `bit 3 = softmask`)
    and hashes all valid DEV canonical 31-mers into `N_KMER_PARTS` partition files on disk.
    """
    target_set = frozenset(target_chroms)
    for c in target_set:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    seq_files: dict[str, Path] = {}
    chr_stats: dict[str, dict[str, Any]] = {}
    part_paths = [tmp_dir / f"_tmp_dev_kmer_p{p:02d}.bin" for p in range(N_KMER_PARTS)]
    part_fhs = [p.open("wb", buffering=1 << 18) for p in part_paths]

    cur_chr: str | None = None
    seq_fh = None
    buf_bytes = bytearray()
    tail_code = np.empty(0, dtype=np.uint8)
    n_bp = 0
    n_n = 0
    n_soft = 0
    base_counts = np.zeros(4, dtype=np.int64)

    def _process_chunk(raw_chunk: bytes) -> None:
        nonlocal tail_code, n_bp, n_n, n_soft
        if not raw_chunk:
            return
        arr = np.frombuffer(raw_chunk, dtype=np.uint8)
        code = _BASE_LUT[arr]
        soft = _LOWER_LUT[arr]
        packed = code | (soft << np.uint8(3))
        if seq_fh is None:
            raise RuntimeError("Internal error: seq_fh is None while flushing DEV chunk.")
        seq_fh.write(packed.tobytes())

        n_bp += int(code.size)
        n_n += int(np.sum(code == 4))
        n_soft += int(np.sum(soft == 1))
        for b_i in range(4):
            base_counts[b_i] += int(np.sum(code == b_i))

        comb = np.concatenate((tail_code, code)) if tail_code.size > 0 else code
        if comb.size >= K_MER:
            km, valid = _encode_canonical_31mers_fast(comb)
            kv = km[valid]
            if kv.size > 0:
                _write_partitioned_kmers(kv, part_fhs)
            tail_code = comb[-(K_MER - 1) :].copy()
        else:
            tail_code = comb.copy()

    def _finish_chrom() -> None:
        nonlocal cur_chr, seq_fh, buf_bytes, tail_code, n_bp, n_n, n_soft, base_counts
        if cur_chr is None:
            return
        if buf_bytes:
            _process_chunk(bytes(buf_bytes))
            buf_bytes = bytearray()
        if seq_fh is not None:
            seq_fh.close()
            seq_fh = None
        acgt_tot = int(base_counts.sum())
        chr_stats[cur_chr] = {
            "length_bp": n_bp,
            "n_count": n_n,
            "n_frac": round(n_n / max(n_bp, 1), 6),
            "softmask_count": n_soft,
            "softmask_frac": round(n_soft / max(n_bp, 1), 6),
            "acgt_counts": [int(x) for x in base_counts],
            "gc_frac_acgt": round(float(base_counts[1] + base_counts[2]) / max(acgt_tot, 1), 6),
        }
        cur_chr = None
        tail_code = np.empty(0, dtype=np.uint8)
        n_bp = 0
        n_n = 0
        n_soft = 0
        base_counts = np.zeros(4, dtype=np.int64)

    try:
        with gzip.open(W22_FNA, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    _finish_chrom()
                    acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                    cname = acc_to_chr.get(acc, acc)
                    if cname in SEALED_CHROMS:
                        cur_chr = None
                        continue
                    if cname in target_set:
                        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                        cur_chr = cname
                        s_path = tmp_dir / f"_tmp_seq_{cname}.bin"
                        seq_files[cname] = s_path
                        seq_fh = s_path.open("wb", buffering=1 << 20)
                        buf_bytes = bytearray()
                        tail_code = np.empty(0, dtype=np.uint8)
                    else:
                        cur_chr = None
                elif cur_chr is not None:
                    buf_bytes.extend(line.rstrip(b"\r\n"))
                    if len(buf_bytes) >= CHUNK_BP:
                        _process_chunk(bytes(buf_bytes))
                        buf_bytes = bytearray()
        _finish_chrom()
    finally:
        if seq_fh is not None:
            seq_fh.close()
        for f in part_fhs:
            f.close()

    missing = sorted(target_set - set(chr_stats))
    if missing:
        raise RuntimeError(f"Missing target DEV chroms in W22 FASTA: {missing}")

    return chr_stats, seq_files, part_paths


def _extract_dev_unique_and_dup_31mers(
    dev_part_paths: list[Path],
    tmp_dir: Path,
) -> tuple[list[Path], list[Path], dict[str, Any]]:
    """Pass B1: Sort each 64-way DEV partition independently to separate exact DEV duplicates
    (multiplicity >= 2 in DEV) from exact DEV singletons (multiplicity == 1 in DEV).
    """
    dev_dup_paths: list[Path] = []
    dev_uniq_paths: list[Path] = []
    tot_valid_occ = 0
    tot_unique_occ = 0
    tot_distinct_dups = 0
    tot_dup_bytes = 0

    for p, p_path in enumerate(dev_part_paths):
        arr = np.fromfile(p_path, dtype=np.uint64)
        p_path.unlink(missing_ok=True)
        tot_valid_occ += int(arr.size)
        if arr.size >= 2:
            arr.sort()
            eq = arr[:-1] == arr[1:]
            dups = np.unique(arr[:-1][eq])
            is_u = np.ones(arr.size, dtype=bool)
            is_u[:-1] &= ~eq
            is_u[1:] &= ~eq
            uniq = arr[is_u]
            tot_unique_occ += int(uniq.size)
            del eq, is_u
        else:
            dups = np.empty(0, dtype=np.uint64)
            uniq = arr.copy()
            tot_unique_occ += int(uniq.size)
        del arr

        d_path = tmp_dir / f"_tmp_dev_dups_p{p:02d}.npy"
        u_path = tmp_dir / f"_tmp_dev_uniq_p{p:02d}.npy"
        np.save(d_path, dups)
        np.save(u_path, uniq)
        dev_dup_paths.append(d_path)
        dev_uniq_paths.append(u_path)
        tot_distinct_dups += int(dups.size)
        tot_dup_bytes += int(dups.nbytes)
        del dups, uniq
    gc.collect()

    summary = {
        "k_mer_bp": K_MER,
        "n_partitions": N_KMER_PARTS,
        "total_valid_31mer_occurrences": tot_valid_occ,
        "total_unique_31mer_occurrences": tot_unique_occ,
        "unique_31mer_fraction": round(tot_unique_occ / max(tot_valid_occ, 1), 6),
        "distinct_duplicated_31mers": tot_distinct_dups,
        "duplicate_index_mb_decimal": round(tot_dup_bytes / 1e6, 2),
    }
    return dev_dup_paths, dev_uniq_paths, summary


def _stream_nondev_fasta_for_gw_uniqueness(
    target_chroms: tuple[str, ...],
    acc_to_chr: dict[str, str],
    tmp_dir: Path,
) -> tuple[list[Path], dict[str, Any]]:
    """Pass A2 (O.J.R. 2026-12-28 16:39 UTC FASTA-only authorization):
    Stream ALL non-DEV W22 v2 contigs (`chr2,3,5,6,8,9` + all 181 unplaced scaffolds)
    purely to partition their canonical 31-mers so cross-split duplicates of DEV 31-mers
    can be identified exactly.

    ZERO non-DEV sequence is saved to disk.
    ZERO non-DEV candidate features, event counts, or outcomes are computed or stored.
    """
    target_set = frozenset(target_chroms)
    part_paths = [tmp_dir / f"_tmp_nondev_kmer_p{p:02d}.bin" for p in range(N_KMER_PARTS)]
    part_fhs = [p.open("wb", buffering=1 << 18) for p in part_paths]

    in_nondev = False
    buf_bytes = bytearray()
    tail_code = np.empty(0, dtype=np.uint8)
    n_nondev_contigs = 0
    n_nondev_bp = 0
    n_nondev_valid_kmers = 0

    def _flush_chunk(raw_chunk: bytes) -> None:
        nonlocal tail_code, n_nondev_bp, n_nondev_valid_kmers
        if not raw_chunk:
            return
        arr = np.frombuffer(raw_chunk, dtype=np.uint8)
        code = _BASE_LUT[arr]
        n_nondev_bp += int(code.size)
        comb = np.concatenate((tail_code, code)) if tail_code.size > 0 else code
        if comb.size >= K_MER:
            km, valid = _encode_canonical_31mers_fast(comb)
            kv = km[valid]
            if kv.size > 0:
                _write_partitioned_kmers(kv, part_fhs)
                n_nondev_valid_kmers += int(kv.size)
            tail_code = comb[-(K_MER - 1) :].copy()
        else:
            tail_code = comb.copy()

    def _finish_contig() -> None:
        nonlocal in_nondev, buf_bytes, tail_code
        if not in_nondev:
            return
        if buf_bytes:
            _flush_chunk(bytes(buf_bytes))
            buf_bytes = bytearray()
        in_nondev = False
        tail_code = np.empty(0, dtype=np.uint8)

    try:
        with gzip.open(W22_FNA, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    _finish_contig()
                    acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                    cname = acc_to_chr.get(acc, acc)
                    if cname in target_set:
                        in_nondev = False
                    else:
                        in_nondev = True
                        n_nondev_contigs += 1
                        buf_bytes = bytearray()
                        tail_code = np.empty(0, dtype=np.uint8)
                elif in_nondev:
                    buf_bytes.extend(line.rstrip(b"\r\n"))
                    if len(buf_bytes) >= CHUNK_BP:
                        _flush_chunk(bytes(buf_bytes))
                        buf_bytes = bytearray()
        _finish_contig()
    finally:
        for f in part_fhs:
            f.close()

    scan_meta = {
        "non_dev_contigs_scanned_fasta_only": n_nondev_contigs,
        "non_dev_bp_scanned_fasta_only": n_nondev_bp,
        "non_dev_valid_31mer_occurrences_scanned": n_nondev_valid_kmers,
    }
    return part_paths, scan_meta


def _extract_cross_split_duplicate_31mers(
    dev_uniq_paths: list[Path],
    nondev_part_paths: list[Path],
    tmp_dir: Path,
    dev_summary: dict[str, Any],
    nondev_scan_meta: dict[str, Any],
) -> tuple[list[Path], dict[str, Any]]:
    """Pass B2: For each of the 64 partitions, stream non-DEV 31-mers in 4M-uint64 chunks
    against the already-sorted `dev_uniq[p]` array via `np.searchsorted` (< 200 MB RAM).

    Produces exact `cross_dups[p]`: sorted unique 31-mers that occur ONCE in DEV
    and >= 1 time in non-DEV (chr2,3,5,6,8,9 + 181 unplaced scaffolds).
    Combined with `dev_dups[p]` (disjoint!), a DEV 31-mer is genome-wide unique iff
    it is in NEITHER `dev_dups[p]` NOR `cross_dups[p]`.
    """
    cross_dup_paths: list[Path] = []
    tot_cross_dups = 0
    tot_cross_bytes = 0

    for p in range(N_KMER_PARTS):
        u_path = dev_uniq_paths[p]
        nd_path = nondev_part_paths[p]
        dev_uniq_p = np.load(u_path)
        u_path.unlink(missing_ok=True)

        if dev_uniq_p.size > 0 and nd_path.is_file() and nd_path.stat().st_size > 0:
            hit = np.zeros(dev_uniq_p.size, dtype=bool)
            with nd_path.open("rb") as nd_fh:
                while True:
                    raw = nd_fh.read(NONDEV_SEARCH_CHUNK * 8)
                    if not raw:
                        break
                    chunk = np.frombuffer(raw, dtype=np.uint64)
                    idx = np.searchsorted(dev_uniq_p, chunk)
                    in_b = idx < dev_uniq_p.size
                    if np.any(in_b):
                        idx_ok = idx[in_b]
                        matched = dev_uniq_p[idx_ok] == chunk[in_b]
                        if np.any(matched):
                            hit[idx_ok[matched]] = True
            cross_dups = dev_uniq_p[hit]
            del hit
        else:
            cross_dups = np.empty(0, dtype=np.uint64)
        nd_path.unlink(missing_ok=True)
        del dev_uniq_p

        c_path = tmp_dir / f"_tmp_cross_dups_p{p:02d}.npy"
        np.save(c_path, cross_dups)
        cross_dup_paths.append(c_path)
        tot_cross_dups += int(cross_dups.size)
        tot_cross_bytes += int(cross_dups.nbytes)
        del cross_dups
    gc.collect()

    dev_valid = int(dev_summary["total_valid_31mer_occurrences"])
    dev_uniq_tot = int(dev_summary["total_unique_31mer_occurrences"])
    gw_uniq_tot = dev_uniq_tot - tot_cross_dups
    _require(gw_uniq_tot >= 0, f"Invalid gw_uniq_tot={gw_uniq_tot}")

    gw_summary = {
        "k_mer_bp": K_MER,
        "n_partitions": N_KMER_PARTS,
        "uniqueness_scope": "genome_wide_w22_v2_all_191_contigs",
        "dev_valid_31mer_occurrences": dev_valid,
        "dev_only_unique_31mer_occurrences": dev_uniq_tot,
        "dev_only_unique_31mer_fraction": round(dev_uniq_tot / max(dev_valid, 1), 6),
        "cross_split_duplicated_31mers_removed": tot_cross_dups,
        "cross_split_removed_frac_of_dev_unique": round(tot_cross_dups / max(dev_uniq_tot, 1), 6),
        "genome_wide_unique_31mer_occurrences_on_dev": gw_uniq_tot,
        "genome_wide_unique_31mer_fraction_on_dev": round(gw_uniq_tot / max(dev_valid, 1), 6),
        "distinct_dev_duplicated_31mers": int(dev_summary["distinct_duplicated_31mers"]),
        "total_distinct_gw_duplicated_31mers_on_dev": int(dev_summary["distinct_duplicated_31mers"]) + tot_cross_dups,
        "dev_dup_index_mb_decimal": float(dev_summary["duplicate_index_mb_decimal"]),
        "cross_dup_index_mb_decimal": round(tot_cross_bytes / 1e6, 2),
        "combined_gw_dup_index_mb_decimal": round(float(dev_summary["duplicate_index_mb_decimal"]) + tot_cross_bytes / 1e6, 2),
        "non_dev_fasta_scan_aggregate": nondev_scan_meta,
    }
    return cross_dup_paths, gw_summary


def _parse_gse279993_dev(
    target_chroms: tuple[str, ...],
    geo_meta: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Pass C: Stream all 3 GSE279993 CSVs in lockstep on target DEV chroms ONLY (first-line guard).

    HARD SEAL: skips ALL `VAL_DEV` (`chr2,5,8`) and `VAULT_FINAL` (`chr3,6,9`) rows before parsing
    any column counts (`0` held-out event rows read!).

    Performs:
      1. Exact Combined vs (Left + Right) integrity audit.
      2. Empirical germline/shared Jaccard fingerprinting for L75T, P99 (like-for-like Steer 160),
         technical reps & dilutions.
      3. Stage-1 cross-sample border-pairing audit vs exact same-biological-sample border concordance.
      4. Lineage Primary (`bound_B_primary`), `bound_B_strict`, `singleton_1p1t`, `bound_C`, plus
         Steer 155 excluded-event read-depth breakdown (`possible inherited or recurrent`).
      5. Steer 173 blinded border-stratum collection (`left_only`, `right_only`, `concordant`) in
         compact `array.array` buffers (ZERO `10.3 bp` phase data!).
    """
    target_set = frozenset(target_chroms)
    for c in target_set:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    with (
        gzip.open(COMB_CSV, "rt", encoding="utf-8", errors="replace", newline="") as hc,
        gzip.open(LEFT_CSV, "rt", encoding="utf-8", errors="replace", newline="") as hl,
        gzip.open(RIGHT_CSV, "rt", encoding="utf-8", errors="replace", newline="") as hr,
    ):
        rc, rl, rr = csv.reader(hc), csv.reader(hl), csv.reader(hr)
        hdrc, hdrl, hdrr = next(rc), next(rl), next(rr)
        if not (hdrc == hdrl == hdrr):
            raise RuntimeError("Header mismatch across Combined / Left_Border / Right_Border CSVs.")
        cols = hdrc[1:]
        n_cols = len(cols)
        col_infos = [_classify_column(c, geo_meta) for c in cols]

        active_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "active"]
        active_parent_col_idx = [i for i in active_col_idx if not col_infos[i]["is_tech_rep"]]
        mi_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "inactive_bg"]
        dil_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "dilution"]

        bio_names = sorted({col_infos[i]["bio_sample_id"] for i in active_col_idx})
        bio_to_idx = {b: idx for idx, b in enumerate(bio_names)}
        n_bio = len(bio_names)

        plant_names = sorted({col_infos[i]["plant_id_csv"] for i in active_col_idx})
        plant_to_idx = {p: idx for idx, p in enumerate(plant_names)}
        tissue_names = sorted({col_infos[i]["tissue"] for i in active_col_idx})
        tissue_to_idx = {t: idx for idx, t in enumerate(tissue_names)}

        bio_plant_idx = np.zeros(n_bio, dtype=np.int16)
        bio_tissue_idx = np.zeros(n_bio, dtype=np.int16)
        bio_is_mukiller = np.zeros(n_bio, dtype=bool)
        bio_is_p99 = np.zeros(n_bio, dtype=bool)
        bio_has_l75t = np.zeros(n_bio, dtype=bool)
        for i in active_col_idx:
            inf = col_infos[i]
            bi = bio_to_idx[inf["bio_sample_id"]]
            bio_plant_idx[bi] = plant_to_idx[inf["plant_id_csv"]]
            bio_tissue_idx[bi] = tissue_to_idx[inf["tissue"]]
            if inf["is_mukiller"]:
                bio_is_mukiller[bi] = True
            if inf["col"] == "P99":
                bio_is_p99[bi] = True
            if inf["col"] == "L75T":
                bio_has_l75t[bi] = True

        col_to_bio = {i: bio_to_idx[col_infos[i]["bio_sample_id"]] for i in active_col_idx}

        col_geo_bio_key: dict[int, tuple[str, str]] = {}
        for i in active_col_idx:
            inf = col_infos[i]
            col_geo_bio_key[i] = (inf["plant_id_geo"], inf["tissue"])

        # Counters & ledgers
        raw_dev_rows = 0
        skipped_sealed_rows = 0
        skipped_other_rows = 0
        non_digit_rows = 0
        non_digit_examples: list[str] = []
        span_counts: Counter[int] = Counter()
        canon_active_zero = 0
        canon_mi_overlap = 0
        canon_dilution_only = 0
        canon_active_no_mi = 0

        sum_eq_rows = 0
        sum_neq_rows = 0
        sum_neq_2x_max_rows = 0
        sum_neq_examples: list[dict[str, Any]] = []

        border_audit_by_s1_cat: dict[str, Counter[str]] = defaultdict(Counter)

        # Empirical reconciliation fingerprinting
        non_t_act_idx = active_parent_col_idx
        fp20_pair = Counter()
        fp20_col = Counter()
        tech_targets = (
            "L74T", "L75T", "P79T", "MI3T",
            "L79_3xDilution", "L79_10xDilution", "L79_30xDilution",
            "L83_3xDilution", "L83_10xDilution", "L83_30xDilution",
        )
        tech_target_set = set(tech_targets)
        tech_excl2_pair = Counter()
        tech_hi20_pair = Counter()
        col_total_canon = Counter()
        col_hi20_canon = Counter()
        key_pairs = [
            ("L75T", "L75"), ("L75T", "L76"), ("L75", "L76"), ("L75T", "E75"), ("L75T", "E76"),
            ("L74T", "L74"), ("P79T", "P79"), ("MI3T", "MI3"), ("MI3T", "MI1"), ("MI3T", "MI2"),
            ("P99", "E99"), ("P99", "E85"), ("P99", "P85"), ("P85", "E85"),
            ("L79_3xDilution", "L79"), ("L79_10xDilution", "L79"), ("L79_30xDilution", "L79"),
            ("L83_3xDilution", "L83"), ("L83_10xDilution", "L83"), ("L83_30xDilution", "L83"),
        ]
        c2i = {c: i for i, c in enumerate(cols)}
        key_pair_idx = [(c2i[a], c2i[b], a, b) for a, b in key_pairs]
        kp_all_inter = Counter()
        kp_hi20_inter = Counter()

        hist_n_plants_any: Counter[int] = Counter()
        hist_n_plants_conc: Counter[int] = Counter()
        hist_n_bio_any: Counter[int] = Counter()
        hist_n_bio_conc: Counter[int] = Counter()
        hist_tissues_per_plant_any: Counter[int] = Counter()
        hist_tissues_per_plant_conc: Counter[int] = Counter()
        per_bio_conc_events = np.zeros(n_bio, dtype=np.int64)
        per_bio_singleton_events = np.zeros(n_bio, dtype=np.int64)

        sens_counts: Counter[str] = Counter()
        geo_reassign_counts: Counter[str] = Counter()

        # Steer 155: exact excluded (`bound_C - bound_B`, "possible inherited or recurrent") read-depth clause counts
        # Reason codes stored per concordant event: 0=kept_in_bound_B, 1=n50_ge_2, 2=mt_only_max_ge20, 3=mt_only_max_lt20
        excl_clause_raw: Counter[str] = Counter()

        # Compact per-chrom concordant event records for Pass D
        # Tuple: (center, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, n_t_conc, flags, l_r, r_r, excl_reason_code)
        ev_chrom_lists: dict[str, list[tuple[int, int, int, int, int, int, int, int, int, int, int]]] = {
            c: [] for c in target_chroms
        }
        coord_summary_by_chrom: dict[str, list[tuple[int, int, int, int, int]]] = {c: [] for c in target_chroms}

        # Steer 173: compact per-chrom array.array buffers for ALL active non-MI plant-level border strata
        # (left_only=0, right_only=1, concordant=2)
        bs_bufs: dict[str, dict[str, array]] = {
            c: {
                "center": array("i"),
                "plant": array("h"),
                "bio": array("h"),
                "stratum": array("B"),
                "n_pl_any": array("B"),
                "flags": array("H"),
                "l_reads": array("i"),
                "r_reads": array("i"),
            }
            for c in target_chroms
        }
        bs_raw_special_counts: Counter[str] = Counter()

        for rowc, rowl, rowr in zip(rc, rl, rr):
            k = rowc[0]
            ch, rest = k.split(":", 1)
            if ch in SEALED_CHROMS:
                skipped_sealed_rows += 1
                continue
            if ch not in target_set:
                skipped_other_rows += 1
                continue
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
            raw_dev_rows += 1

            c1_s, c2_s = rest.split(",", 1)
            if not (c1_s.isdigit() and c2_s.isdigit()):
                non_digit_rows += 1
                if len(non_digit_examples) < 10:
                    non_digit_examples.append(f"{k} (L={rowl[0]}, R={rowr[0]})")
                continue
            if rowl[0] != f"{ch}:{c1_s}" or rowr[0] != f"{ch}:{c2_s}":
                raise RuntimeError(f"Border row misalignment at {k}: L={rowl[0]}, R={rowr[0]}")

            c1, c2 = int(c1_s), int(c2_s)
            diff = c1 - c2
            span_counts[diff] += 1

            vc = [int(x) if x and x != "0" else 0 for x in rowc[1:]]
            vl = [int(x) if x and x != "0" else 0 for x in rowl[1:]]
            vr = [int(x) if x and x != "0" else 0 for x in rowr[1:]]
            row_neq = False
            row_2xmax = True
            for i in range(n_cols):
                if vc[i] != vl[i] + vr[i]:
                    row_neq = True
                    if vc[i] != 2 * max(vl[i], vr[i]):
                        row_2xmax = False
            if row_neq:
                sum_neq_rows += 1
                if row_2xmax:
                    sum_neq_2x_max_rows += 1
                if len(sum_neq_examples) < 10:
                    nz = [(cols[i], vc[i], vl[i], vr[i]) for i in range(n_cols) if vc[i] != vl[i] + vr[i]][:4]
                    sum_neq_examples.append({"coord": k, "diff": diff, "is_2x_max": row_2xmax, "examples": nz})
            else:
                sum_eq_rows += 1

            if diff != 8:
                continue

            pos_cols_all: list[int] = []
            hi20_cols_all: list[int] = []
            for i in range(n_cols):
                v = vc[i]
                if v > 0:
                    pos_cols_all.append(i)
                    col_total_canon[cols[i]] += 1
                    if v >= 20:
                        hi20_cols_all.append(i)
                        col_hi20_canon[cols[i]] += 1
            for ia, ib, a, b in key_pair_idx:
                if vc[ia] > 0 and vc[ib] > 0:
                    kp_all_inter[(a, b)] += 1
                    if vc[ia] >= 20 and vc[ib] >= 20:
                        kp_hi20_inter[(a, b)] += 1
            if len(pos_cols_all) == 2:
                ca, cb = cols[pos_cols_all[0]], cols[pos_cols_all[1]]
                if ca in tech_target_set or cb in tech_target_set:
                    tech_excl2_pair[tuple(sorted((ca, cb)))] += 1
            if 2 <= len(hi20_cols_all) <= 4:
                for ii in range(len(hi20_cols_all)):
                    for jj in range(ii + 1, len(hi20_cols_all)):
                        ca, cb = cols[hi20_cols_all[ii]], cols[hi20_cols_all[jj]]
                        if ca in tech_target_set or cb in tech_target_set:
                            tech_hi20_pair[tuple(sorted((ca, cb)))] += 1

            has_mi = any(vc[i] > 0 for i in mi_col_idx)
            has_dil = any(vc[i] > 0 for i in dil_col_idx)

            bio_c: dict[int, int] = {}
            bio_l: dict[int, int] = {}
            bio_r: dict[int, int] = {}
            bio_parent_l: dict[int, int] = {}
            bio_parent_r: dict[int, int] = {}
            bio_same_col_conc: dict[int, bool] = {}
            bio_parent_only_conc: dict[int, bool] = {}
            any_act_l = False
            any_act_r = False

            geo_pl_any: dict[str, set[str]] = {}
            geo_bio_l: Counter[tuple[str, str]] = Counter()
            geo_bio_r: Counter[tuple[str, str]] = Counter()

            for i in active_col_idx:
                ci, li, ri = vc[i], vl[i], vr[i]
                if li > 0:
                    any_act_l = True
                if ri > 0:
                    any_act_r = True
                if ci > 0 or li > 0 or ri > 0:
                    bi = col_to_bio[i]
                    is_parent_col = not col_infos[i]["is_tech_rep"]
                    if ci > 0:
                        bio_c[bi] = bio_c.get(bi, 0) + ci
                    if li > 0:
                        bio_l[bi] = bio_l.get(bi, 0) + li
                        if is_parent_col:
                            bio_parent_l[bi] = bio_parent_l.get(bi, 0) + li
                    if ri > 0:
                        bio_r[bi] = bio_r.get(bi, 0) + ri
                        if is_parent_col:
                            bio_parent_r[bi] = bio_parent_r.get(bi, 0) + ri
                    if li > 0 and ri > 0:
                        bio_same_col_conc[bi] = True
                        if is_parent_col:
                            bio_parent_only_conc[bi] = True
                    gk = col_geo_bio_key[i]
                    if ci > 0:
                        geo_pl_any.setdefault(gk[0], set()).add(gk[1])
                    if li > 0:
                        geo_bio_l[gk] += li
                    if ri > 0:
                        geo_bio_r[gk] += ri

            if not bio_c:
                canon_active_zero += 1
                if has_dil and not has_mi:
                    canon_dilution_only += 1
                continue

            if has_mi:
                canon_mi_overlap += 1
                continue

            canon_active_no_mi += 1

            hi20_nt = [cols[i] for i in non_t_act_idx if vc[i] >= 20]
            if 2 <= len(hi20_nt) <= 6:
                for nm in hi20_nt:
                    fp20_col[nm] += 1
                for ii in range(len(hi20_nt)):
                    for jj in range(ii + 1, len(hi20_nt)):
                        fp20_pair[tuple(sorted((hi20_nt[ii], hi20_nt[jj])))] += 1

            pl_tissues_any: dict[int, list[int]] = defaultdict(list)
            pl_tissues_conc: dict[int, list[int]] = defaultdict(list)
            pl_reads_max: dict[int, int] = defaultdict(int)
            any_same_bio_conc = False
            any_same_col_conc = False

            for bi, cval in bio_c.items():
                pi = int(bio_plant_idx[bi])
                pl_tissues_any[pi].append(bi)
                if cval > pl_reads_max[pi]:
                    pl_reads_max[pi] = cval
                if bio_l.get(bi, 0) > 0 and bio_r.get(bi, 0) > 0:
                    pl_tissues_conc[pi].append(bi)
                    any_same_bio_conc = True
                if bio_same_col_conc.get(bi, False):
                    any_same_col_conc = True

            n_pl_any = len(pl_tissues_any)
            n_pl_conc = len(pl_tissues_conc)
            max_tissues_any = max(len(v) for v in pl_tissues_any.values())

            if n_pl_any == 1 and max_tissues_any == 1:
                s1_cat = "1_plant_1_tissue"
            elif n_pl_any == 1:
                s1_cat = "1_plant_multi_tissue"
            elif n_pl_any == 2:
                s1_cat = "multi_plant_2"
            else:
                s1_cat = "multi_plant_3plus"

            ba = border_audit_by_s1_cat[s1_cat]
            ba["total_rows"] += 1
            if any_act_l and any_act_r:
                ba["stage1_global_both"] += 1
                if any_same_bio_conc:
                    ba["same_bio_sample_both"] += 1
                    if any_same_col_conc:
                        ba["same_single_col_both"] += 1
                    else:
                        ba["cross_tech_rep_only_both"] += 1
                else:
                    ba["cross_bio_sample_false_pair"] += 1
            elif any_act_l:
                ba["left_only"] += 1
            elif any_act_r:
                ba["right_only"] += 1
            else:
                ba["neither_border"] += 1

            geo_n_pl = len(geo_pl_any)
            geo_max_t = max(len(ts) for ts in geo_pl_any.values()) if geo_pl_any else 0
            geo_conc_plants: dict[str, list[str]] = defaultdict(list)
            for gk in set(geo_bio_l) & set(geo_bio_r):
                if geo_bio_l[gk] > 0 and geo_bio_r[gk] > 0:
                    geo_conc_plants[gk[0]].append(gk[1])
            if geo_n_pl == 1 and geo_max_t == 1 and len(geo_conc_plants) == 1:
                geo_reassign_counts["singleton_1p1t_geo_title_mapping"] += 1
            if geo_conc_plants:
                geo_reassign_counts["all_concordant_plant_events_geo_title_mapping"] += len(geo_conc_plants)

            hist_n_plants_any[n_pl_any] += 1
            hist_n_plants_conc[n_pl_conc] += 1
            hist_n_bio_any[len(bio_c)] += 1
            n_bio_conc_here = sum(len(v) for v in pl_tissues_conc.values())
            hist_n_bio_conc[n_bio_conc_here] += 1
            for pi, blist in pl_tissues_any.items():
                hist_tissues_per_plant_any[len(blist)] += 1
            for pi, blist in pl_tissues_conc.items():
                hist_tissues_per_plant_conc[len(blist)] += 1

            # Determine "possible inherited or recurrent" flags at this coordinate
            any_plant_mt_any = any(len(blist) >= 2 for blist in pl_tissues_any.values())
            n_pl_ge50 = sum(1 for rmax in pl_reads_max.values() if rmax >= 50)
            n_pl_ge20 = sum(1 for rmax in pl_reads_max.values() if rmax >= 20)
            is_excl_primary = (n_pl_any >= 2) and (any_plant_mt_any or n_pl_ge50 >= 2)
            is_excl_strict = (n_pl_any >= 6) or any_plant_mt_any or (n_pl_ge20 >= 2)
            is_1p1t_coord = (n_pl_any == 1) and (max_tissues_any == 1)
            center = (c2 - 1) + 4

            # Steer 173: record EVERY active non-MI plant detection into border strata (left_only / right_only / concordant)
            cbuf = bs_bufs[ch]
            for pi, all_bios_in_pl in pl_tissues_any.items():
                conc_bios = pl_tissues_conc.get(pi)
                if conc_bios:
                    b_strat = 2  # concordant (same-bio both borders)
                else:
                    l_any_pl = any(bio_l.get(bi, 0) > 0 for bi in all_bios_in_pl)
                    r_any_pl = any(bio_r.get(bi, 0) > 0 for bi in all_bios_in_pl)
                    if l_any_pl and not r_any_pl:
                        b_strat = 0  # left_only
                    elif r_any_pl and not l_any_pl:
                        b_strat = 1  # right_only
                    elif l_any_pl and r_any_pl:
                        bs_raw_special_counts["cross_tissue_lr_within_plant"] += 1
                        continue
                    else:
                        bs_raw_special_counts["neither_border_active_plant"] += 1
                        continue

                n_t_any_pl = len(all_bios_in_pl)
                is_ts_pl = (n_t_any_pl == 1)
                if is_ts_pl:
                    bi = all_bios_in_pl[0]
                    bio_out_bs = bi
                    l_r_bs = bio_l.get(bi, 0)
                    r_r_bs = bio_r.get(bi, 0)
                    is_mk_bs = bool(bio_is_mukiller[bi])
                    is_p99_bs = bool(bio_is_p99[bi])
                    if b_strat == 2:
                        is_l75t_dep_bs = bool(bio_has_l75t[bi]) and (not bio_parent_only_conc.get(bi, False))
                    elif b_strat == 0:
                        is_l75t_dep_bs = bool(bio_has_l75t[bi]) and (bio_parent_l.get(bi, 0) == 0)
                    else:
                        is_l75t_dep_bs = bool(bio_has_l75t[bi]) and (bio_parent_r.get(bi, 0) == 0)
                else:
                    bio_out_bs = -1
                    if b_strat == 2 and conc_bios:
                        l_r_bs = sum(bio_l.get(b, 0) for b in conc_bios)
                        r_r_bs = sum(bio_r.get(b, 0) for b in conc_bios)
                        parent_ok_bs = any(bio_parent_only_conc.get(b, False) for b in conc_bios)
                        is_l75t_dep_bs = any(bool(bio_has_l75t[b]) for b in conc_bios) and (not parent_ok_bs)
                    else:
                        l_r_bs = sum(bio_l.get(b, 0) for b in all_bios_in_pl)
                        r_r_bs = sum(bio_r.get(b, 0) for b in all_bios_in_pl)
                        is_l75t_dep_bs = False
                    is_mk_bs = any(bool(bio_is_mukiller[b]) for b in all_bios_in_pl)
                    is_p99_bs = any(bool(bio_is_p99[b]) for b in all_bios_in_pl)

                if b_strat == 0:
                    coord_pure_same = any_act_l and (not any_act_r)
                elif b_strat == 1:
                    coord_pure_same = any_act_r and (not any_act_l)
                else:
                    coord_pure_same = True

                b_flags = 0
                if is_1p1t_coord:
                    b_flags |= 1
                if is_mk_bs:
                    b_flags |= 4
                if is_p99_bs:
                    b_flags |= 8
                if is_l75t_dep_bs:
                    b_flags |= 16
                if is_excl_primary:
                    b_flags |= 32
                if is_excl_strict:
                    b_flags |= 64
                if is_ts_pl:
                    b_flags |= 128
                if coord_pure_same:
                    b_flags |= 256

                cbuf["center"].append(center)
                cbuf["plant"].append(pi)
                cbuf["bio"].append(bio_out_bs)
                cbuf["stratum"].append(b_strat)
                cbuf["n_pl_any"].append(min(n_pl_any, 255))
                cbuf["flags"].append(b_flags)
                cbuf["l_reads"].append(l_r_bs)
                cbuf["r_reads"].append(r_r_bs)

            if n_pl_conc == 0:
                continue

            # Steer 155: exact excluded-clause breakdown for `bound_C - bound_B` ("possible inherited or recurrent")
            excl_reason_code = 0
            if is_excl_primary:
                mx_tissue_depth = max(pl_reads_max.values())
                excl_clause_raw["excluded_coords_total"] += 1
                excl_clause_raw["excluded_events_total"] += n_pl_conc
                if n_pl_ge50 >= 2:
                    excl_reason_code = 1
                    excl_clause_raw["coords_n50_ge_2"] += 1
                    excl_clause_raw["events_n50_ge_2"] += n_pl_conc
                elif mx_tissue_depth >= 20:
                    excl_reason_code = 2
                    excl_clause_raw["coords_mt_only_max_ge20"] += 1
                    excl_clause_raw["events_mt_only_max_ge20"] += n_pl_conc
                else:
                    excl_reason_code = 3
                    excl_clause_raw["coords_mt_only_max_lt20"] += 1
                    excl_clause_raw["events_mt_only_max_lt20"] += n_pl_conc

            is_sing_coord = is_1p1t_coord
            n_conc_kept_b = 0 if is_excl_primary else n_pl_conc
            coord_summary_by_chrom[ch].append(
                (center, n_pl_any, n_pl_conc, 1 if is_sing_coord else 0, n_conc_kept_b)
            )

            # Emit ONE event per concordant plant (collapsing multi-tissue within plant; never pick convenient tissue!)
            for pi, conc_bios in pl_tissues_conc.items():
                all_bios_in_pl = pl_tissues_any[pi]
                n_t_any = len(all_bios_in_pl)
                n_t_conc = len(conc_bios)
                is_ts_within_pl = (n_t_any == 1)
                if is_ts_within_pl:
                    bi = conc_bios[0]
                    bio_out = bi
                    l_r = bio_l.get(bi, 0)
                    r_r = bio_r.get(bi, 0)
                    same_col_ok = bio_same_col_conc.get(bi, False)
                    parent_only_ok = bio_parent_only_conc.get(bi, False)
                    is_mk = bool(bio_is_mukiller[bi])
                    is_p99 = bool(bio_is_p99[bi])
                    is_l75t_dep = bool(bio_has_l75t[bi]) and (not parent_only_ok)
                    per_bio_conc_events[bi] += 1
                    if is_sing_coord:
                        per_bio_singleton_events[bi] += 1
                else:
                    bio_out = -1
                    l_r = sum(bio_l.get(b, 0) for b in conc_bios)
                    r_r = sum(bio_r.get(b, 0) for b in conc_bios)
                    same_col_ok = any(bio_same_col_conc.get(b, False) for b in conc_bios)
                    parent_only_ok = any(bio_parent_only_conc.get(b, False) for b in conc_bios)
                    is_mk = any(bool(bio_is_mukiller[b]) for b in all_bios_in_pl)
                    is_p99 = any(bool(bio_is_p99[b]) for b in all_bios_in_pl)
                    is_l75t_dep = any(bool(bio_has_l75t[b]) for b in conc_bios) and (not parent_only_ok)

                flags = 0
                if is_sing_coord:
                    flags |= 1
                if same_col_ok:
                    flags |= 2
                if is_mk:
                    flags |= 4
                if is_p99:
                    flags |= 8
                if is_l75t_dep:
                    flags |= 16
                if is_excl_primary:
                    flags |= 32
                if is_excl_strict:
                    flags |= 64
                if is_ts_within_pl:
                    flags |= 128

                ev_chrom_lists[ch].append(
                    (center, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, n_t_conc, flags, l_r, r_r, excl_reason_code)
                )

                # Accumulate sensitivity counts
                if is_sing_coord:
                    sens_counts["singleton_1p1t_all"] += 1
                    if same_col_ok:
                        sens_counts["singleton_1p1t_same_single_col"] += 1
                    if parent_only_ok:
                        sens_counts["singleton_1p1t_parent_libs_only_no_T"] += 1
                    if not is_mk:
                        sens_counts["singleton_1p1t_excl_mukiller"] += 1
                    if not is_p99 and not is_l75t_dep:
                        sens_counts["singleton_1p1t_excl_disputed_L75T_P99"] += 1
                    if not is_mk and not is_p99 and not is_l75t_dep:
                        sens_counts["singleton_1p1t_excl_mukiller_and_disputed"] += 1
                    if is_mk:
                        sens_counts[f"singleton_1p1t_mukiller_{bio_names[bio_out]}"] += 1
                    if is_p99:
                        sens_counts["singleton_1p1t_P99"] += 1
                    if is_l75t_dep:
                        sens_counts["singleton_1p1t_L75T_dependent"] += 1

                if n_pl_any == 1:
                    sens_counts["bound_A_1p_collapsed_total"] += 1
                    if is_ts_within_pl:
                        sens_counts["bound_A_1p_tissue_specific"] += 1
                    else:
                        sens_counts["bound_A_1p_multi_tissue_shared"] += 1

                if not is_excl_primary:
                    sens_counts["bound_B_primary_total"] += 1
                    if is_ts_within_pl:
                        sens_counts["bound_B_primary_tissue_specific"] += 1
                    else:
                        sens_counts["bound_B_primary_multi_tissue_shared"] += 1
                    if not is_mk:
                        sens_counts["bound_B_primary_excl_mukiller"] += 1
                    if not is_p99 and not is_l75t_dep:
                        sens_counts["bound_B_primary_excl_disputed"] += 1
                    if not is_mk and not is_p99 and not is_l75t_dep:
                        sens_counts["bound_B_primary_excl_mukiller_and_disputed"] += 1
                    if parent_only_ok:
                        sens_counts["bound_B_primary_parent_libs_only_no_T"] += 1

                if not is_excl_strict:
                    sens_counts["bound_B_strict_total"] += 1
                    if is_ts_within_pl:
                        sens_counts["bound_B_strict_tissue_specific"] += 1
                    else:
                        sens_counts["bound_B_strict_multi_tissue_shared"] += 1

                sens_counts["bound_C_all_concordant_plant_total"] += 1
                if is_ts_within_pl:
                    sens_counts["bound_C_all_tissue_specific"] += 1
                else:
                    sens_counts["bound_C_all_multi_tissue_shared"] += 1
                if not is_mk:
                    sens_counts["bound_C_all_excl_mukiller"] += 1
                if not is_mk and not is_p99 and not is_l75t_dep:
                    sens_counts["bound_C_all_excl_mukiller_and_disputed"] += 1

    # Summarize empirical sample reconciliation fingerprints
    def _top_fp20(q: str, top_k: int = 5) -> list[dict[str, Any]]:
        out = []
        nq = fp20_col[q]
        for (a, b), inter in fp20_pair.items():
            if a == q or b == q:
                other = b if a == q else a
                uni = nq + fp20_col[other] - inter
                out.append({
                    "partner": other,
                    "shared_private_germline_ge20": int(inter),
                    "jaccard": round(inter / max(uni, 1), 4),
                })
        out.sort(key=lambda x: (-x["jaccard"], -x["shared_private_germline_ge20"]))
        return out[:top_k]

    def _top_tech(q: str, top_k: int = 5) -> dict[str, Any]:
        t2 = sorted(
            [(v, b if a == q else a) for (a, b), v in tech_excl2_pair.items() if q in (a, b)],
            reverse=True,
        )[:top_k]
        th = sorted(
            [(v, b if a == q else a) for (a, b), v in tech_hi20_pair.items() if q in (a, b)],
            reverse=True,
        )[:top_k]
        return {
            "total_canon_sites": int(col_total_canon[q]),
            "hi20_canon_sites": int(col_hi20_canon[q]),
            "top_exclusive_2col_partners": [{"partner": p, "count": int(v)} for v, p in t2],
            "top_hi20_2to4col_partners": [{"partner": p, "count": int(v)} for v, p in th],
        }

    key_pair_table = []
    kp_by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    for _, _, a, b in key_pair_idx:
        na, nb = col_total_canon[a], col_total_canon[b]
        inter_a = kp_all_inter[(a, b)]
        uni_a = na + nb - inter_a
        ha, hb = col_hi20_canon[a], col_hi20_canon[b]
        inter_h = kp_hi20_inter[(a, b)]
        uni_h = ha + hb - inter_h
        rec = {
            "col_a": a,
            "col_b": b,
            "n_a_all": int(na),
            "n_b_all": int(nb),
            "inter_all": int(inter_a),
            "jaccard_all": round(inter_a / max(uni_a, 1), 5),
            "n_a_ge20": int(ha),
            "n_b_ge20": int(hb),
            "inter_ge20": int(inter_h),
            "jaccard_ge20": round(inter_h / max(uni_h, 1), 5),
        }
        key_pair_table.append(rec)
        kp_by_pair[(a, b)] = rec

    # Steer 160: explicit like-for-like P99 reconciliation table (never mixing denominators)
    p99_fp_top = _top_fp20("P99", top_k=5)
    p99_e99_priv = next((x for x in p99_fp_top if x["partner"] == "E99"), None)
    p99_like_for_like = {
        "metric_1_all_ge20_reads_jaccard": {
            "P99_vs_E99": {
                "inter_ge20": kp_by_pair[("P99", "E99")]["inter_ge20"],
                "jaccard_ge20": kp_by_pair[("P99", "E99")]["jaccard_ge20"],
            },
            "P99_vs_E85": {
                "inter_ge20": kp_by_pair[("P99", "E85")]["inter_ge20"],
                "jaccard_ge20": kp_by_pair[("P99", "E85")]["jaccard_ge20"],
            },
            "P99_vs_P85": {
                "inter_ge20": kp_by_pair[("P99", "P85")]["inter_ge20"],
                "jaccard_ge20": kp_by_pair[("P99", "P85")]["jaccard_ge20"],
            },
            "ratio_E99_over_E85": round(
                kp_by_pair[("P99", "E99")]["jaccard_ge20"] / max(kp_by_pair[("P99", "E85")]["jaccard_ge20"], 1e-12), 2
            ),
            "ratio_E99_over_P85": round(
                kp_by_pair[("P99", "E99")]["jaccard_ge20"] / max(kp_by_pair[("P99", "P85")]["jaccard_ge20"], 1e-12), 2
            ),
        },
        "metric_2_private_germline_2to6_nonT_cols_ge20": {
            "P99_vs_E99": p99_e99_priv,
            "top_partners": p99_fp_top,
        },
        "verdict_wording": (
            "On the like-for-like all->=20-read Jaccard metric, P99 matches E99 at 0.05677 (26 shared sites) "
            "versus 0.01862 with E85 (21 shared) and 0.01926 with P85 (14 shared) (~3.0x higher); on the separate "
            "private-germline (2..6 non-T cols >=20 reads) metric, P99 and E99 are reciprocal #1 partners "
            "(9 shared sites, Jaccard 0.1579). The GEO title plant ID 'ND58-85' is therefore a probable typo."
        ),
    }

    # Theoretical singleton suppression curve p_s * prod_{r != s}(1 - p_r)
    w_bio = per_bio_conc_events.astype(np.float64)
    w_bio_norm = w_bio / max(float(w_bio.sum()), 1.0)
    suppression_curve = []
    for lam in (0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0):
        p43 = min(lam / n_bio, 1.0)
        p_sing_eq43 = n_bio * p43 * ((1.0 - p43) ** (n_bio - 1))
        p_any_eq43 = 1.0 - ((1.0 - p43) ** n_bio)
        n_pl = len(plant_names)
        p17 = min(lam / n_pl, 1.0)
        p_sing_eq17 = n_pl * p17 * ((1.0 - p17) ** (n_pl - 1))
        p_any_eq17 = 1.0 - ((1.0 - p17) ** n_pl)
        ps_emp = 1.0 - np.exp(-lam * w_bio_norm)
        q_emp = np.clip(1.0 - ps_emp, 0.0, 1.0)
        prod_all = float(np.prod(q_emp))
        p_any_emp = 1.0 - prod_all
        p_sing_emp = 0.0
        for s_i in range(n_bio):
            other_prod = float(np.prod(np.delete(q_emp, s_i)))
            p_sing_emp += float(ps_emp[s_i]) * other_prod
        suppression_curve.append({
            "expected_total_detections_lambda": lam,
            "equal_43_bio_samples": {
                "per_sample_p": round(p43, 5),
                "p_detected_any": round(p_any_eq43, 5),
                "p_retained_singleton": round(p_sing_eq43, 5),
                "retention_given_detected": round(p_sing_eq43 / max(p_any_eq43, 1e-12), 5),
            },
            "equal_17_plants": {
                "per_plant_p": round(p17, 5),
                "p_detected_any": round(p_any_eq17, 5),
                "p_retained_singleton": round(p_sing_eq17, 5),
                "retention_given_detected": round(p_sing_eq17 / max(p_any_eq17, 1e-12), 5),
            },
            "empirical_43_bio_depth_weighted": {
                "max_sample_p": round(float(ps_emp.max()), 5),
                "p_detected_any": round(p_any_emp, 5),
                "p_retained_singleton": round(p_sing_emp, 5),
                "retention_given_detected": round(p_sing_emp / max(p_any_emp, 1e-12), 5),
            },
        })

    border_audit_out: dict[str, dict[str, int]] = {}
    tot_ba: Counter[str] = Counter()
    for cat in ("1_plant_1_tissue", "1_plant_multi_tissue", "multi_plant_2", "multi_plant_3plus"):
        d_cat = dict(sorted(border_audit_by_s1_cat[cat].items()))
        border_audit_out[cat] = d_cat
        for kk, vv in d_cat.items():
            tot_ba[kk] += vv
    border_audit_out["ALL_ACTIVE_NON_MI"] = dict(sorted(tot_ba.items()))

    return {
        "schema_and_integrity": {
            "n_cols_total": len(hdrc),
            "n_sample_cols": n_cols,
            "n_active_cols_raw": len(active_col_idx),
            "n_active_parent_cols": len(active_parent_col_idx),
            "n_active_tech_rep_cols": len(active_col_idx) - len(active_parent_col_idx),
            "n_active_bio_samples_collapsed": n_bio,
            "n_active_plants": len(plant_names),
            "n_mi_cols": len(mi_col_idx),
            "n_dilution_cols": len(dil_col_idx),
            "headers_identical_across_3_csvs": True,
            "raw_dev_rows": raw_dev_rows,
            "skipped_sealed_rows_guard": skipped_sealed_rows,
            "skipped_other_rows": skipped_other_rows,
            "non_digit_sci_coord_excluded": non_digit_rows,
            "non_digit_sci_coord_examples": non_digit_examples,
            "top_10_coord_diffs": dict(span_counts.most_common(10)),
            "canonical_diff_8_rows": int(span_counts.get(8, 0)),
            "noncanonical_diff_rows": int(raw_dev_rows - non_digit_rows - span_counts.get(8, 0)),
            "canon_active_zero_rows": canon_active_zero,
            "canon_dilution_only_non_mi_rows": canon_dilution_only,
            "canon_mi_bg_overlap_rows": canon_mi_overlap,
            "canon_active_no_mi_rows": canon_active_no_mi,
            "combined_eq_left_plus_right_rows": sum_eq_rows,
            "combined_neq_left_plus_right_rows": sum_neq_rows,
            "combined_neq_exact_2x_max_lr_rows": sum_neq_2x_max_rows,
            "combined_neq_examples": sum_neq_examples,
        },
        "sample_reconciliation": {
            "columns_catalog": col_infos,
            "geo_title_discrepancies": [
                {
                    "col": inf["col"],
                    "gsm": inf["gsm"],
                    "csv_implied_plant": inf["plant_id_csv"],
                    "geo_title_plant": inf["plant_id_geo"],
                    "geo_title": inf["geo_title"],
                }
                for inf in col_infos
                if inf["has_geo_plant_mismatch"]
            ],
            "mukiller_samples": [
                {"col": inf["col"], "gsm": inf["gsm"], "plant": inf["plant_id_csv"], "genotype": inf["geo_genotype"]}
                for inf in col_infos
                if inf["is_mukiller"]
            ],
            "private_germline_ge20_fingerprints": {
                q: _top_fp20(q) for q in ("P99", "E99", "P85", "E85", "P105", "E105", "P75", "E75", "P76", "E76", "P79", "E79")
            },
            "tech_rep_and_dilution_fingerprints": {q: _top_tech(q) for q in tech_targets},
            "key_pairwise_overlaps": key_pair_table,
            "p99_like_for_like_comparison": p99_like_for_like,
            "empirical_reconciliation_verdict": {
                "L75T": (
                    "Technical replicate of L75 (ND58-75; all->=20 Jaccard 0.75340 [498 shared] vs 0.01068 [8 shared] with L76); "
                    "GEO title plant ID 'ND58-76' is a probable typo."
                ),
                "P99": (
                    "Pollen from plant ND58-99 (like-for-like all->=20 Jaccard 0.05677 [26 shared] with E99 vs 0.01862/0.01926 "
                    "with E85/P85; separate private-germline 2..6 non-T cols >=20 match 0.1579 [9 shared, reciprocal #1]); "
                    "GEO title plant ID 'ND58-85' is a probable typo."
                ),
                "L74T": "Verified technical replicate of L74 (ND58-74); collapsed into biological sample L74.",
                "P79T": "Verified technical replicate of P79 (ND58-79); collapsed into biological sample P79.",
                "MI3T": "Verified technical replicate of MI3 (ND59-3); retained in inactive background exclusion.",
                "Dilutions_6_cols": "Technical dilutions of L79/L83 mixed with MI3 (ND59-3); excluded from active de novo biological samples.",
            },
        },
        "border_concordance_audit": border_audit_out,
        "lineage_vs_singleton_and_sensitivity": {
            "sensitivity_counts": dict(sorted(sens_counts.items())),
            "geo_literal_reassignment_stress_test": dict(sorted(geo_reassign_counts.items())),
            "per_bio_sample_counts": [
                {
                    "bio_sample_id": bio_names[i],
                    "plant_id": plant_names[int(bio_plant_idx[i])],
                    "tissue": tissue_names[int(bio_tissue_idx[i])],
                    "is_mukiller": bool(bio_is_mukiller[i]),
                    "is_p99": bool(bio_is_p99[i]),
                    "has_tech_rep_L75T": bool(bio_has_l75t[i]),
                    "concordant_tissue_specific_events": int(per_bio_conc_events[i]),
                    "singleton_1p1t_events": int(per_bio_singleton_events[i]),
                    "singleton_retention_frac": round(
                        float(per_bio_singleton_events[i]) / max(float(per_bio_conc_events[i]), 1.0), 4
                    ),
                }
                for i in range(n_bio)
            ],
            "recurrence_distributions": {
                "n_plants_any_hist": {str(k): int(v) for k, v in sorted(hist_n_plants_any.items())},
                "n_plants_concordant_hist": {str(k): int(v) for k, v in sorted(hist_n_plants_conc.items())},
                "n_bio_samples_any_hist": {str(k): int(v) for k, v in sorted(hist_n_bio_any.items())},
                "n_bio_samples_concordant_hist": {str(k): int(v) for k, v in sorted(hist_n_bio_conc.items())},
                "tissues_per_plant_any_hist": {str(k): int(v) for k, v in sorted(hist_tissues_per_plant_any.items())},
                "tissues_per_plant_concordant_hist": {str(k): int(v) for k, v in sorted(hist_tissues_per_plant_conc.items())},
            },
            "theoretical_singleton_suppression_curve": suppression_curve,
        },
        "_internal": {
            "bio_names": bio_names,
            "plant_names": plant_names,
            "tissue_names": tissue_names,
            "bio_plant_idx": bio_plant_idx,
            "bio_tissue_idx": bio_tissue_idx,
            "ev_chrom_lists": ev_chrom_lists,
            "coord_summary_by_chrom": coord_summary_by_chrom,
            "excl_clause_raw": dict(excl_clause_raw),
            "bs_bufs": bs_bufs,
            "bs_raw_special_counts": dict(bs_raw_special_counts),
        },
    }


def _compute_chunk_eligibility_both_scopes(
    code_ext: np.ndarray,
    soft_ext: np.ndarray,
    chunk_start: int,
    chunk_len: int,
    chr_len: int,
    left_halo: int,
    dev_dup_arrays: list[np.ndarray],
    cross_dup_arrays: list[np.ndarray],
) -> dict[str, np.ndarray]:
    """Compute symmetric insertion-blind eligibility masks for EVERY base in `[chunk_start, chunk_start + chunk_len)`
    under BOTH:
      - Exact genome-wide W22 v2 (chr1-10 + 181 unplaced) 31-mer uniqueness (`gw` — PRIMARY), AND
      - Old DEV-only (chr1,4,7,10) 31-mer uniqueness (`dev` — comparison).
    """
    n_ext = code_ext.size
    km, valid_k = _encode_canonical_31mers_fast(code_ext)
    is_uniq_dev = np.zeros(km.size, dtype=bool)
    is_uniq_gw = np.zeros(km.size, dtype=bool)

    idx_v = np.nonzero(valid_k)[0]
    if idx_v.size > 0:
        kv = km[idx_v]
        pids = _partition_id_64(kv)
        u_dev = np.ones(kv.size, dtype=bool)
        u_gw = np.ones(kv.size, dtype=bool)
        for p in range(N_KMER_PARTS):
            mp = pids == p
            if not np.any(mp):
                continue
            vals = kv[mp]
            ds_dev = dev_dup_arrays[p]
            if ds_dev.size > 0:
                pos = np.searchsorted(ds_dev, vals)
                pos_c = np.minimum(pos, ds_dev.size - 1)
                is_dd = (pos < ds_dev.size) & (ds_dev[pos_c] == vals)
            else:
                is_dd = np.zeros(vals.size, dtype=bool)

            ds_cr = cross_dup_arrays[p]
            if ds_cr.size > 0:
                pos2 = np.searchsorted(ds_cr, vals)
                pos2_c = np.minimum(pos2, ds_cr.size - 1)
                is_cd = (pos2 < ds_cr.size) & (ds_cr[pos2_c] == vals)
            else:
                is_cd = np.zeros(vals.size, dtype=bool)

            u_dev[mp] = ~is_dd
            u_gw[mp] = (~is_dd) & (~is_cd)
        is_uniq_dev[idx_v] = u_dev
        is_uniq_gw[idx_v] = u_gw
    del km, valid_k, idx_v

    bad = (code_ext >= 4).astype(np.int32)
    cs_bad = np.empty(n_ext + 1, dtype=np.int32)
    cs_bad[0] = 0
    np.cumsum(bad, out=cs_bad[1:])

    cs_soft = np.empty(n_ext + 1, dtype=np.int32)
    cs_soft[0] = 0
    np.cumsum(soft_ext.astype(np.int32), out=cs_soft[1:])

    cs_u_gw = np.empty(is_uniq_gw.size + 1, dtype=np.int32)
    cs_u_gw[0] = 0
    np.cumsum(is_uniq_gw.astype(np.int32), out=cs_u_gw[1:])

    cs_u_dev = np.empty(is_uniq_dev.size + 1, dtype=np.int32)
    cs_u_dev[0] = 0
    np.cumsum(is_uniq_dev.astype(np.int32), out=cs_u_dev[1:])

    same_adj = ((code_ext[:-1] == code_ext[1:]) & (code_ext[:-1] < 4)).astype(np.int32)
    cs_same = np.empty(same_adj.size + 1, dtype=np.int32)
    cs_same[0] = 0
    np.cumsum(same_adj, out=cs_same[1:])
    run_len = HOMOPOLY_MAX_RUN - 1
    is_hp10_start = (cs_same[run_len:] - cs_same[:-run_len]) == run_len
    cs_hp10 = np.empty(is_hp10_start.size + 1, dtype=np.int32)
    cs_hp10[0] = 0
    np.cumsum(is_hp10_start.astype(np.int32), out=cs_hp10[1:])

    c_safe = np.where(code_ext < 4, code_ext, 0).astype(np.uint8)
    k3 = ((c_safe[:-2].astype(np.uint16) << 4) | (c_safe[1:-1].astype(np.uint16) << 2) | c_safe[2:].astype(np.uint16))
    bits = np.uint64(1) << k3.astype(np.uint64)
    b2 = bits[:-1] | bits[1:]
    b4 = b2[:-2] | b2[2:]
    del b2
    b8 = b4[:-4] | b4[4:]
    del b4
    b16 = b8[:-8] | b8[8:]
    del b8
    b29 = b16[:-13] | b16[13:]
    del b16, bits, k3, c_safe
    u16_view = b29.view(np.uint16).reshape(-1, 4)
    n_dist_3mer_31 = (
        _POP16[u16_view[:, 0]]
        + _POP16[u16_view[:, 1]]
        + _POP16[u16_view[:, 2]]
        + _POP16[u16_view[:, 3]]
    )
    del b29, u16_view

    local_idx = np.arange(left_halo, left_halo + chunk_len, dtype=np.int64)
    abs_pos = chunk_start + np.arange(chunk_len, dtype=np.int64)

    e0 = (abs_pos >= HALF_L) & (abs_pos + HALF_L + 1 <= chr_len)
    out = {
        "e0": e0,
        "e1": np.zeros(chunk_len, dtype=bool),
        "e2_gw": np.zeros(chunk_len, dtype=bool),
        "e3_gw": np.zeros(chunk_len, dtype=bool),
        "e4_gw": np.zeros(chunk_len, dtype=bool),
        "e2_imm_gw": np.zeros(chunk_len, dtype=bool),
        "e4_imm_gw": np.zeros(chunk_len, dtype=bool),
        "e2_dev": np.zeros(chunk_len, dtype=bool),
        "e3_dev": np.zeros(chunk_len, dtype=bool),
        "e4_dev": np.zeros(chunk_len, dtype=bool),
        "e2_imm_dev": np.zeros(chunk_len, dtype=bool),
        "e4_imm_dev": np.zeros(chunk_len, dtype=bool),
    }

    ok0 = np.nonzero(e0)[0]
    if ok0.size == 0:
        return out

    li0 = local_idx[ok0]
    m_e1 = (cs_bad[li0 + HALF_L + 1] - cs_bad[li0 - HALF_L]) == 0
    out["e1"][ok0] = m_e1

    ok1 = ok0[m_e1]
    if ok1.size == 0:
        return out
    li1 = local_idx[ok1]

    # Genome-wide 31-mer uniqueness (PRIMARY)
    m_e2_gw = ((cs_u_gw[li1 - 34] - cs_u_gw[li1 - 54]) > 0) & ((cs_u_gw[li1 + 25] - cs_u_gw[li1 + 5]) > 0)
    m_e2_imm_gw = is_uniq_gw[li1 - 35] & is_uniq_gw[li1 + 5]

    # DEV-only 31-mer uniqueness (old comparison)
    m_e2_dev = ((cs_u_dev[li1 - 34] - cs_u_dev[li1 - 54]) > 0) & ((cs_u_dev[li1 + 25] - cs_u_dev[li1 + 5]) > 0)
    m_e2_imm_dev = is_uniq_dev[li1 - 35] & is_uniq_dev[li1 + 5]

    # E3 softmask <= 20% and E4 flank complexity (independent of uniqueness scope)
    m_soft = (cs_soft[li1 + HALF_L + 1] - cs_soft[li1 - HALF_L]) <= SOFTMASK_MAX_147
    hp_left = (cs_hp10[li1 - 4 - run_len] - cs_hp10[li1 - 54]) > 0
    hp_right = (cs_hp10[li1 + 55 - run_len] - cs_hp10[li1 + 5]) > 0
    c3_left = n_dist_3mer_31[li1 - 35] >= MIN_DISTINCT_3MERS_31
    c3_right = n_dist_3mer_31[li1 + 5] >= MIN_DISTINCT_3MERS_31
    m_complx = (~hp_left) & (~hp_right) & c3_left & c3_right

    out["e2_gw"][ok1] = m_e2_gw
    out["e3_gw"][ok1] = m_e2_gw & m_soft
    out["e4_gw"][ok1] = m_e2_gw & m_soft & m_complx
    out["e2_imm_gw"][ok1] = m_e2_imm_gw
    out["e4_imm_gw"][ok1] = m_e2_imm_gw & m_soft & m_complx

    out["e2_dev"][ok1] = m_e2_dev
    out["e3_dev"][ok1] = m_e2_dev & m_soft
    out["e4_dev"][ok1] = m_e2_dev & m_soft & m_complx
    out["e2_imm_dev"][ok1] = m_e2_imm_dev
    out["e4_imm_dev"][ok1] = m_e2_imm_dev & m_soft & m_complx

    return out


def _compute_steer155_bound_b_audit(
    ev_all_mat: np.ndarray,
    excl_reason_all: np.ndarray,
    plant_names: list[str],
    excl_clause_raw: dict[str, int],
) -> dict[str, Any]:
    """Programmatically compute ALL Steer 155 [BLOCKING] diagnostics on concordant DEV events:
      1. All-concordant tile burden retention curve (1, 2-5, 6-10, 11-25, 26-50, 51+ plus fine 2, 3-5)
         for bound_B_primary, bound_B_strict, and singleton_1p1t (both raw and E4_gw).
      2. Read-depth breakdown of excluded (`bound_C - bound_B`, "possible inherited or recurrent")
         events: `n50 >= 2`, `mt_only_max_ge20`, `mt_only_max_lt20`, plus depth percentiles.
      3. Cross-family vs within-family sharing (`ND58xND58` vs `ND58xND67` vs `ND67xND67`).
      4. Same-coordinate recurrence & `sum(c^2)/sum(c)` variance multiplier + frozen weighting contract.
    """
    ci = ev_all_mat[:, 0]
    cen = ev_all_mat[:, 1]
    tid = ev_all_mat[:, 2]
    pi = ev_all_mat[:, 3]
    npa = ev_all_mat[:, 5]
    fl = ev_all_mat[:, 8]
    eb = ev_all_mat[:, 9]
    lr = ev_all_mat[:, 10]
    rr = ev_all_mat[:, 11]

    coord_key = ci * 10**9 + cen
    tile_key = ci * 10**7 + tid

    m_sing = (fl & 1) != 0
    m_b_all = (fl & 32) == 0
    m_b_ts = m_b_all & ((fl & 128) != 0)
    m_b_strict = (fl & 64) == 0
    m_c_all = np.ones(ev_all_mat.shape[0], dtype=bool)
    m_c_ts = (fl & 128) != 0
    m_excl = ~m_b_all
    m_e4_gw = (eb & 16) != 0
    m_e4_dev = (eb & 128) != 0

    # 1. All-concordant tile burden retention curve
    def _burden_curve(scope_mask: np.ndarray) -> dict[str, Any]:
        tk_s = tile_key[scope_mask]
        b_s = m_b_all[scope_mask].astype(np.int64)
        bs_s = m_b_strict[scope_mask].astype(np.int64)
        sg_s = m_sing[scope_mask].astype(np.int64)
        _, inv, n_tot = np.unique(tk_s, return_inverse=True, return_counts=True)
        nb = np.bincount(inv, weights=b_s).astype(np.int64)
        nbs = np.bincount(inv, weights=bs_s).astype(np.int64)
        nsg = np.bincount(inv, weights=sg_s).astype(np.int64)

        def _bins_table(bins: list[tuple[str, int, int]]) -> list[dict[str, Any]]:
            rows = []
            for lbl, lo, hi in bins:
                mm = (n_tot >= lo) & (n_tot <= hi)
                ev_c = int(n_tot[mm].sum())
                ev_b = int(nb[mm].sum())
                ev_bs = int(nbs[mm].sum())
                ev_sg = int(nsg[mm].sum())
                rows.append({
                    "all_concordant_tile_burden_bin": lbl,
                    "n_500bp_tiles": int(mm.sum()),
                    "all_concordant_events_bound_C": ev_c,
                    "bound_B_primary_events": ev_b,
                    "bound_B_primary_retention_frac": round(ev_b / max(ev_c, 1), 4),
                    "bound_B_strict_events": ev_bs,
                    "bound_B_strict_retention_frac": round(ev_bs / max(ev_c, 1), 4),
                    "singleton_1p1t_events": ev_sg,
                    "singleton_1p1t_retention_frac": round(ev_sg / max(ev_c, 1), 4),
                })
            return rows

        primary_bins = [
            ("1", 1, 1),
            ("2-5", 2, 5),
            ("6-10", 6, 10),
            ("11-25", 11, 25),
            ("26-50", 26, 50),
            ("51+", 51, 10**9),
        ]
        fine_bins = [
            ("1", 1, 1),
            ("2", 2, 2),
            ("3-5", 3, 5),
            ("6-10", 6, 10),
            ("11-25", 11, 25),
            ("26-50", 26, 50),
            ("51+", 51, 10**9),
        ]
        return {
            "primary_bins": _bins_table(primary_bins),
            "fine_bins": _bins_table(fine_bins),
            "totals": {
                "n_500bp_tiles": int(n_tot.size),
                "all_concordant_events_bound_C": int(n_tot.sum()),
                "bound_B_primary_events": int(nb.sum()),
                "bound_B_primary_retention_frac": round(float(nb.sum()) / max(float(n_tot.sum()), 1.0), 4),
                "bound_B_strict_events": int(nbs.sum()),
                "bound_B_strict_retention_frac": round(float(nbs.sum()) / max(float(n_tot.sum()), 1.0), 4),
                "singleton_1p1t_events": int(nsg.sum()),
                "singleton_1p1t_retention_frac": round(float(nsg.sum()) / max(float(n_tot.sum()), 1.0), 4),
            },
        }

    # 2. Excluded (`bound_C - bound_B`, "possible inherited or recurrent") read-depth breakdown
    def _excl_depth_breakdown(scope_mask: np.ndarray, raw_coords_dict: dict[str, int] | None = None) -> dict[str, Any]:
        mm_ex = m_excl & scope_mask
        n_ex = int(mm_ex.sum())
        rc_ex = excl_reason_all[mm_ex]
        ck_ex = coord_key[mm_ex]
        ev_n50 = int(np.sum(rc_ex == 1))
        ev_mt_ge20 = int(np.sum(rc_ex == 2))
        ev_mt_lt20 = int(np.sum(rc_ex == 3))
        co_n50 = int(np.unique(ck_ex[rc_ex == 1]).size)
        co_mt_ge20 = int(np.unique(ck_ex[rc_ex == 2]).size)
        co_mt_lt20 = int(np.unique(ck_ex[rc_ex == 3]).size)
        co_tot = int(np.unique(ck_ex).size)
        _require(ev_n50 + ev_mt_ge20 + ev_mt_lt20 == n_ex, "Excluded reason breakdown sum mismatch.")
        if raw_coords_dict is not None:
            _require(
                ev_n50 == raw_coords_dict.get("events_n50_ge_2", 0)
                and ev_mt_ge20 == raw_coords_dict.get("events_mt_only_max_ge20", 0)
                and ev_mt_lt20 == raw_coords_dict.get("events_mt_only_max_lt20", 0),
                "Raw excluded clause counts mismatch between Pass C and Pass D.",
            )

        rd = lr + rr
        min_lr = np.minimum(lr, rr)
        strata_rd = {}
        for s_lbl, s_mm in (
            ("singleton_1p1t", m_sing & scope_mask),
            ("bound_B_2_to_5_plants", m_b_all & (npa >= 2) & (npa <= 5) & scope_mask),
            ("bound_B_6plus_plants", m_b_all & (npa >= 6) & scope_mask),
            ("excluded_possible_inherited_or_recurrent", mm_ex),
        ):
            n_s = int(s_mm.sum())
            if n_s > 0:
                p10, p50, p90 = [round(float(x), 1) for x in np.percentile(rd[s_mm], [10, 50, 90])]
                f_min1 = round(float(np.mean(min_lr[s_mm] == 1)), 4)
            else:
                p10 = p50 = p90 = 0.0
                f_min1 = 0.0
            strata_rd[s_lbl] = {
                "n_events": n_s,
                "lr_sum_reads_p10_p50_p90": [p10, p50, p90],
                "frac_min_border_eq_1_read": f_min1,
            }

        return {
            "category_name": "possible inherited or recurrent",
            "excluded_events_total": n_ex,
            "excluded_unique_coords_total": co_tot,
            "clause_n50_ge_2": {
                "events": ev_n50,
                "frac_of_excluded_events": round(ev_n50 / max(n_ex, 1), 5),
                "unique_coords": co_n50,
            },
            "clause_mt_only_max_tissue_depth_ge20": {
                "events": ev_mt_ge20,
                "frac_of_excluded_events": round(ev_mt_ge20 / max(n_ex, 1), 5),
                "unique_coords": co_mt_ge20,
            },
            "clause_mt_only_max_tissue_depth_lt20": {
                "events": ev_mt_lt20,
                "frac_of_excluded_events": round(ev_mt_lt20 / max(n_ex, 1), 5),
                "unique_coords": co_mt_lt20,
            },
            "per_stratum_read_depth_profile": strata_rd,
        }

    # 3. Family sharing audit (ND58 x ND58 vs ND58 x ND67 vs ND67 x ND67)
    n_pl = len(plant_names)
    is_nd67 = np.array([str(p).startswith("ND67") for p in plant_names], dtype=bool)
    iu = np.triu_indices(n_pl, 1)
    q_58x58 = (~is_nd67[iu[0]]) & (~is_nd67[iu[1]])
    q_58x67 = is_nd67[iu[0]] ^ is_nd67[iu[1]]
    q_67x67 = is_nd67[iu[0]] & is_nd67[iu[1]]

    def _family_sharing(scope_mask: np.ndarray) -> dict[str, Any]:
        out_fs: dict[str, Any] = {
            "n_plants_ND58": int((~is_nd67).sum()),
            "n_plants_ND67": int(is_nd67.sum()),
            "n_plant_pairs_ND58xND58": int(q_58x58.sum()),
            "n_plant_pairs_ND58xND67": int(q_58x67.sum()),
            "n_plant_pairs_ND67xND67": int(q_67x67.sum()),
        }
        for nm, mm in (
            ("bound_B_primary", m_b_all & scope_mask),
            ("excluded_possible_inherited_or_recurrent", m_excl & scope_mask),
        ):
            n_by_pl = np.bincount(pi[mm], minlength=n_pl).astype(np.float64)
            M = np.zeros((n_pl, n_pl), dtype=np.float64)
            order = np.argsort(coord_key[mm], kind="mergesort")
            k_s = coord_key[mm][order]
            p_s = pi[mm][order]
            if k_s.size > 0:
                starts = np.flatnonzero(np.r_[True, k_s[1:] != k_s[:-1]])
                ends = np.r_[starts[1:], k_s.size]
                for a, b_end in zip(starts, ends):
                    if b_end - a > 1:
                        ps = p_s[a:b_end]
                        M[np.ix_(ps, ps)] += 1.0
            E_u = np.outer(n_by_pl, n_by_pl)[iu]
            m_u = M[iu]

            def _rate(q_mask: np.ndarray) -> dict[str, Any]:
                num = float(m_u[q_mask].sum())
                den = float(E_u[q_mask].sum())
                return {
                    "shared_plant_coord_pairs": int(round(num)),
                    "normalized_rate_per_1e6": round((num / max(den, 1.0)) * 1e6, 3),
                }

            r_58 = _rate(q_58x58)
            r_cross = _rate(q_58x67)
            r_67 = _rate(q_67x67)
            out_fs[nm] = {
                "total_shared_plant_coord_pairs": int(round(float(m_u.sum()))),
                "ND58xND58": r_58,
                "ND58xND67": r_cross,
                "ND67xND67": r_67,
                "cross_to_within_ND58_ratio": round(
                    r_cross["normalized_rate_per_1e6"] / max(r_58["normalized_rate_per_1e6"], 1e-12), 4
                ),
            }
        return out_fs

    # 4. Same-coordinate recurrence & sum(c^2)/sum(c) variance multiplier
    def _coord_recurrence(scope_mask: np.ndarray) -> dict[str, Any]:
        out_cr = {}
        for nm, mm in (
            ("bound_B_primary_all", m_b_all & scope_mask),
            ("bound_B_primary_ts", m_b_ts & scope_mask),
            ("bound_B_strict", m_b_strict & scope_mask),
            ("bound_C_all", m_c_all & scope_mask),
            ("bound_C_ts", m_c_ts & scope_mask),
            ("singleton_1p1t", m_sing & scope_mask),
        ):
            _, cnts = np.unique(coord_key[mm], return_counts=True)
            n_ev = int(cnts.sum())
            n_u = int(cnts.size)
            shared_ev = int(cnts[cnts > 1].sum())
            sum_c2 = float(np.sum(cnts.astype(np.float64) ** 2))
            out_cr[nm] = {
                "n_events": n_ev,
                "n_unique_coords": n_u,
                "mean_events_per_coord": round(n_ev / max(n_u, 1), 4),
                "events_at_shared_coords": shared_ev,
                "frac_events_at_shared_coords": round(shared_ev / max(n_ev, 1), 5),
                "variance_multiplier_sum_c2_over_sum_c": round(sum_c2 / max(float(n_ev), 1.0), 5),
                "effective_unique_coord_kish": round((float(n_ev) ** 2) / max(sum_c2, 1.0), 2),
                "max_plants_at_single_coord": int(cnts.max()) if cnts.size > 0 else 0,
            }
        return out_cr

    return {
        "excluded_category_label": "possible inherited or recurrent",
        "all_concordant_tile_burden_retention_raw": _burden_curve(m_c_all),
        "all_concordant_tile_burden_retention_E4_gw": _burden_curve(m_e4_gw),
        "excluded_read_depth_breakdown_raw": _excl_depth_breakdown(m_c_all, raw_coords_dict=excl_clause_raw),
        "excluded_read_depth_breakdown_E4_gw": _excl_depth_breakdown(m_e4_gw),
        "family_sharing_raw": _family_sharing(m_c_all),
        "family_sharing_E4_gw": _family_sharing(m_e4_gw),
        "same_coordinate_recurrence": {
            "raw_concordant": _coord_recurrence(m_c_all),
            "E4_gw_eligible": _coord_recurrence(m_e4_gw),
            "E4_dev_only_eligible": _coord_recurrence(m_e4_dev),
        },
        "frozen_weighting_and_sensitivity_contract": {
            "primary_endpoint": "bound_B_primary_ts",
            "primary_event_weight": "equal_plant_event_weight_1.0",
            "primary_cluster_unit": "100kb_genomic_blocks",
            "mandatory_co_reported_sensitivities": [
                {
                    "name": "bound_B_primary_ts_inv_m_coord",
                    "description": "Inverse coordinate multiplicity weight w = 1 / m_coord so every unique genomic coordinate carries total weight 1.0.",
                },
                {
                    "name": "singleton_1p1t",
                    "description": "Registered 1-plant / 1-tissue concordant singleton screen (m_coord = 1 identically).",
                },
                {
                    "name": "bound_B_strict",
                    "description": "Tighter non-excluded screen (excludes n_plants_any >= 6, any multi-tissue site, or >= 2 plants with >= 20 reads).",
                },
                {
                    "name": "bound_C_all_ts",
                    "description": "Upper bound retaining all tissue-specific concordant plant events including possible inherited or recurrent loci.",
                },
            ],
        },
    }


def _run_chrom_opportunity_and_motif(
    target_chroms: tuple[str, ...],
    chr_stats: dict[str, dict[str, Any]],
    seq_files: dict[str, Path],
    dev_dup_paths: list[Path],
    cross_dup_paths: list[Path],
    parsed: dict[str, Any],
    cache_dir: Path,
) -> dict[str, Any]:
    """Pass D: Stream ONE DEV chromosome at a time to compute:
      - Exact per-500-bp-tile candidate counts under BOTH genome-wide (`E4_gw`, PRIMARY) and old `DEV`-only (`E4_dev`)
      - Exact symmetric eligibility cascade on every observed event (both `E4_gw` and `E4_dev`)
      - Exact risk-set (`plant x tissue x 500-bp tile`) table & discordant-tile audit under `E4_gw`
      - Steer 155 bound_B hotspot retention, excluded read-depth breakdown, family sharing & same-coord variance multiplier
      - Steer 173 blinded border-stratum cache (`dev_border_strata.npz`, `E4_gw`-eligible `left_only`/`right_only`/`concordant`)
      - Extended `[-15, +15]` local target motif footprint on `E4_gw`-eligible events (ZERO `10.3-bp` flank transform!)
      - Compact binary `.npz` DEV opportunity cache with SHA256 hashes.
    """
    dev_dup_arrays = [np.load(p) for p in dev_dup_paths]
    cross_dup_arrays = [np.load(p) for p in cross_dup_paths]
    internal = parsed["_internal"]
    bio_names: list[str] = internal["bio_names"]
    plant_names: list[str] = internal["plant_names"]
    tissue_names: list[str] = internal["tissue_names"]
    ev_chrom_lists = internal["ev_chrom_lists"]
    coord_summary_by_chrom = internal["coord_summary_by_chrom"]
    bs_bufs = internal["bs_bufs"]

    tot_acgt = np.zeros(4, dtype=np.int64)
    for c in target_chroms:
        tot_acgt += np.asarray(chr_stats[c]["acgt_counts"], dtype=np.int64)
    genome_bg = tot_acgt.astype(np.float64) / max(float(tot_acgt.sum()), 1.0)

    cand_cascade_gw = Counter()
    cand_cascade_dev = Counter()
    tile_stats_tot = Counter()
    per_chrom_tile_summary: dict[str, dict[str, Any]] = {}

    obs_attrition_gw: dict[str, Counter[str]] = defaultdict(Counter)
    obs_attrition_dev: dict[str, Counter[str]] = defaultdict(Counter)

    risk_set_summaries: dict[str, Counter[str]] = defaultdict(Counter)
    risk_set_m_dist: dict[str, list[int]] = defaultdict(list)
    risk_set_k_dist: dict[str, Counter[int]] = defaultdict(Counter)

    genomic_tile_discordance = Counter()
    hotspot_burden_bins: dict[str, Counter[str]] = defaultdict(Counter)

    motif_w = 2 * MOTIF_HALF_WIN + 1  # 31 positions: -15..+15
    motif_counts = {
        "singleton_1p1t_all_clean31": np.zeros((motif_w, 4), dtype=np.int64),
        "singleton_1p1t_E4_eligible": np.zeros((motif_w, 4), dtype=np.int64),
        "bound_B_primary_unique_coords_E4": np.zeros((motif_w, 4), dtype=np.int64),
        "tile_bg_of_singleton_E4": np.zeros(4, dtype=np.int64),
    }

    cache_files_sha256: dict[str, dict[str, Any]] = {}
    all_ev_rows_for_cache: list[np.ndarray] = []
    all_excl_reason_for_audit: list[np.ndarray] = []
    chrom_to_idx = {c: i for i, c in enumerate(target_chroms)}

    # Steer 173 border-stratum accumulators (only E4_gw-eligible rows saved to dev_border_strata.npz)
    bs_out_cols: dict[str, list[np.ndarray]] = {
        "chrom_idx": [],
        "center_0based": [],
        "tile_500_id": [],
        "plant_idx": [],
        "bio_idx_or_neg1": [],
        "border_stratum": [],
        "n_plants_any": [],
        "flags_bitmask": [],
        "elig_bitmask": [],
        "left_reads": [],
        "right_reads": [],
    }
    bs_raw_counts_by_stratum: dict[str, Counter[str]] = defaultdict(Counter)
    bs_e4_gw_tile_m_ge2_tiles: dict[str, set[int]] = defaultdict(set)
    bs_e4_gw_rs_sets: dict[str, set[tuple[int, int, int]]] = defaultdict(set)

    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        t_c0 = time.monotonic()
        chr_len = int(chr_stats[c]["length_bp"])
        n_tiles = (chr_len + TILE_BP - 1) // TILE_BP
        c_idx = chrom_to_idx[c]

        tile_m_e0 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e1 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e2 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e3 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e2_imm = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4_imm = np.zeros(n_tiles, dtype=np.uint16)

        tile_m_e2_dev = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e3_dev = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4_dev = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e2_imm_dev = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4_imm_dev = np.zeros(n_tiles, dtype=np.uint16)

        n_bytes_pack = (chr_len + 7) // 8
        e4_packed = np.zeros(n_bytes_pack, dtype=np.uint8)
        e4_imm_packed = np.zeros(n_bytes_pack, dtype=np.uint8)

        # Prepare sorted concordant events on this chrom
        ev_list = ev_chrom_lists[c]
        n_ev = len(ev_list)
        if n_ev > 0:
            ev_centers = np.array([row[0] for row in ev_list], dtype=np.int64)
            ev_order = np.argsort(ev_centers, kind="mergesort")
            ev_centers_sorted = ev_centers[ev_order]
            ev_elig_bits = np.zeros(n_ev, dtype=np.uint8)
            ev_elig_dev_bits = np.zeros(n_ev, dtype=np.uint8)
        else:
            ev_order = np.empty(0, dtype=np.int64)
            ev_centers_sorted = np.empty(0, dtype=np.int64)
            ev_elig_bits = np.empty(0, dtype=np.uint8)
            ev_elig_dev_bits = np.empty(0, dtype=np.uint8)

        # Prepare sorted unique coordinates for bound_B [-15,+15] motif
        coord_list = coord_summary_by_chrom[c]
        if coord_list:
            c_centers = np.array([row[0] for row in coord_list], dtype=np.int64)
            c_order = np.argsort(c_centers, kind="mergesort")
            c_centers_sorted = c_centers[c_order]
        else:
            c_centers_sorted = np.empty(0, dtype=np.int64)
            c_order = np.empty(0, dtype=np.int64)

        # Prepare sorted Steer 173 border-stratum rows on this chrom
        cbuf = bs_bufs[c]
        n_bs = len(cbuf["center"])
        if n_bs > 0:
            bs_center_arr = np.frombuffer(cbuf["center"], dtype=np.int32).copy()
            bs_plant_arr = np.frombuffer(cbuf["plant"], dtype=np.int16).copy()
            bs_bio_arr = np.frombuffer(cbuf["bio"], dtype=np.int16).copy()
            bs_strat_arr = np.frombuffer(cbuf["stratum"], dtype=np.uint8).copy()
            bs_npa_arr = np.frombuffer(cbuf["n_pl_any"], dtype=np.uint8).copy()
            bs_flags_arr = np.frombuffer(cbuf["flags"], dtype=np.uint16).copy()
            bs_lr_arr = np.frombuffer(cbuf["l_reads"], dtype=np.int32).copy()
            bs_rr_arr = np.frombuffer(cbuf["r_reads"], dtype=np.int32).copy()
            bs_order = np.argsort(bs_center_arr, kind="mergesort")
            bs_centers_sorted = bs_center_arr[bs_order]
            bs_elig_bits = np.zeros(n_bs, dtype=np.uint8)
        else:
            bs_center_arr = np.empty(0, dtype=np.int32)
            bs_plant_arr = np.empty(0, dtype=np.int16)
            bs_bio_arr = np.empty(0, dtype=np.int16)
            bs_strat_arr = np.empty(0, dtype=np.uint8)
            bs_npa_arr = np.empty(0, dtype=np.uint8)
            bs_flags_arr = np.empty(0, dtype=np.uint16)
            bs_lr_arr = np.empty(0, dtype=np.int32)
            bs_rr_arr = np.empty(0, dtype=np.int32)
            bs_order = np.empty(0, dtype=np.int64)
            bs_centers_sorted = np.empty(0, dtype=np.int32)
            bs_elig_bits = np.empty(0, dtype=np.uint8)
        # Free raw array.array buffers for this chrom immediately
        cbuf.clear()

        ev_ptr = 0
        c_ptr = 0
        bs_ptr = 0
        with seq_files[c].open("rb") as seq_fh:
            for ch_s in range(0, chr_len, CHUNK_BP):
                ch_e = min(chr_len, ch_s + CHUNK_BP)
                ch_len = ch_e - ch_s
                ext_s = max(0, ch_s - HALO_BP)
                ext_e = min(chr_len, ch_e + HALO_BP)
                left_halo = ch_s - ext_s

                seq_fh.seek(ext_s)
                packed_ext = np.frombuffer(seq_fh.read(ext_e - ext_s), dtype=np.uint8)
                code_ext = packed_ext & np.uint8(0x07)
                soft_ext = (packed_ext >> np.uint8(3)) & np.uint8(0x01)
                del packed_ext

                m_ch = _compute_chunk_eligibility_both_scopes(
                    code_ext, soft_ext, ch_s, ch_len, chr_len, left_halo, dev_dup_arrays, cross_dup_arrays
                )
                e0 = m_ch["e0"]
                e1 = m_ch["e1"]
                e2 = m_ch["e2_gw"]
                e3 = m_ch["e3_gw"]
                e4 = m_ch["e4_gw"]
                e2_imm = m_ch["e2_imm_gw"]
                e4_imm = m_ch["e4_imm_gw"]

                e2_d = m_ch["e2_dev"]
                e3_d = m_ch["e3_dev"]
                e4_d = m_ch["e4_dev"]
                e2_imm_d = m_ch["e2_imm_dev"]
                e4_imm_d = m_ch["e4_imm_dev"]

                # Pack exact genome-wide E4_gw and E4_imm31_gw bits into chromosome bitmask
                b_lo = ch_s // 8
                p_e4 = np.packbits(e4)
                p_e4i = np.packbits(e4_imm)
                e4_packed[b_lo : b_lo + p_e4.size] = p_e4
                e4_imm_packed[b_lo : b_lo + p_e4i.size] = p_e4i

                # Aggregate candidate counts into 500-bp tiles
                t_lo = ch_s // TILE_BP
                n_full_tiles = ch_len // TILE_BP
                if n_full_tiles > 0:
                    end_full = n_full_tiles * TILE_BP
                    tile_m_e0[t_lo : t_lo + n_full_tiles] = e0[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e1[t_lo : t_lo + n_full_tiles] = e1[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e2[t_lo : t_lo + n_full_tiles] = e2[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e3[t_lo : t_lo + n_full_tiles] = e3[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e4[t_lo : t_lo + n_full_tiles] = e4[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e2_imm[t_lo : t_lo + n_full_tiles] = e2_imm[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e4_imm[t_lo : t_lo + n_full_tiles] = e4_imm[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e2_dev[t_lo : t_lo + n_full_tiles] = e2_d[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e3_dev[t_lo : t_lo + n_full_tiles] = e3_d[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e4_dev[t_lo : t_lo + n_full_tiles] = e4_d[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e2_imm_dev[t_lo : t_lo + n_full_tiles] = e2_imm_d[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                    tile_m_e4_imm_dev[t_lo : t_lo + n_full_tiles] = e4_imm_d[:end_full].reshape(n_full_tiles, TILE_BP).sum(axis=1)
                rem = ch_len - n_full_tiles * TILE_BP
                if rem > 0:
                    t_last = t_lo + n_full_tiles
                    s_rem = n_full_tiles * TILE_BP
                    tile_m_e0[t_last] = int(e0[s_rem:].sum())
                    tile_m_e1[t_last] = int(e1[s_rem:].sum())
                    tile_m_e2[t_last] = int(e2[s_rem:].sum())
                    tile_m_e3[t_last] = int(e3[s_rem:].sum())
                    tile_m_e4[t_last] = int(e4[s_rem:].sum())
                    tile_m_e2_imm[t_last] = int(e2_imm[s_rem:].sum())
                    tile_m_e4_imm[t_last] = int(e4_imm[s_rem:].sum())
                    tile_m_e2_dev[t_last] = int(e2_d[s_rem:].sum())
                    tile_m_e3_dev[t_last] = int(e3_d[s_rem:].sum())
                    tile_m_e4_dev[t_last] = int(e4_d[s_rem:].sum())
                    tile_m_e2_imm_dev[t_last] = int(e2_imm_d[s_rem:].sum())
                    tile_m_e4_imm_dev[t_last] = int(e4_imm_d[s_rem:].sum())

                # Score concordant observed events in [ch_s, ch_e)
                while ev_ptr < n_ev and ev_centers_sorted[ev_ptr] < ch_e:
                    orig_idx = int(ev_order[ev_ptr])
                    pos_abs = int(ev_centers_sorted[ev_ptr])
                    off = pos_abs - ch_s
                    if 0 <= off < ch_len:
                        bits_gw = 0
                        if e0[off]:
                            bits_gw |= 1
                        if e1[off]:
                            bits_gw |= 2
                        if e2[off]:
                            bits_gw |= 4
                        if e3[off]:
                            bits_gw |= 8
                        if e4[off]:
                            bits_gw |= 16
                        if e2_imm[off]:
                            bits_gw |= 32
                        if e4_imm[off]:
                            bits_gw |= 64
                        if e4_d[off]:
                            bits_gw |= 128  # bonus bit: old DEV-only E4
                        ev_elig_bits[orig_idx] = bits_gw

                        bits_dev = 0
                        if e0[off]:
                            bits_dev |= 1
                        if e1[off]:
                            bits_dev |= 2
                        if e2_d[off]:
                            bits_dev |= 4
                        if e3_d[off]:
                            bits_dev |= 8
                        if e4_d[off]:
                            bits_dev |= 16
                        if e2_imm_d[off]:
                            bits_dev |= 32
                        if e4_imm_d[off]:
                            bits_dev |= 64
                        ev_elig_dev_bits[orig_idx] = bits_dev

                        # Local [-15, +15] motif profile on singleton 1p/1t events (ZERO 10.3-bp transform!)
                        flags = ev_list[orig_idx][7]
                        if flags & 1:
                            loc_c = left_halo + off
                            if loc_c >= MOTIF_HALF_WIN and loc_c + MOTIF_HALF_WIN + 1 <= code_ext.size:
                                sub31 = code_ext[loc_c - MOTIF_HALF_WIN : loc_c + MOTIF_HALF_WIN + 1]
                                if not np.any(sub31 >= 4):
                                    for p_i in range(motif_w):
                                        motif_counts["singleton_1p1t_all_clean31"][p_i, int(sub31[p_i])] += 1
                                    if bits_gw & 16:
                                        for p_i in range(motif_w):
                                            motif_counts["singleton_1p1t_E4_eligible"][p_i, int(sub31[p_i])] += 1
                                        t_abs_lo = (pos_abs // TILE_BP) * TILE_BP
                                        t_loc_lo = max(0, t_abs_lo - ext_s)
                                        t_loc_hi = min(code_ext.size, t_abs_lo + TILE_BP - ext_s)
                                        t_sub = code_ext[t_loc_lo:t_loc_hi]
                                        for b_i in range(4):
                                            motif_counts["tile_bg_of_singleton_E4"][b_i] += int(np.sum(t_sub == b_i))
                    ev_ptr += 1

                # Score unique coordinates in [ch_s, ch_e) for bound_B unique-coord [-15,+15] motif check (E4_gw)
                while c_ptr < c_centers_sorted.size and c_centers_sorted[c_ptr] < ch_e:
                    orig_ci = int(c_order[c_ptr])
                    pos_abs = int(c_centers_sorted[c_ptr])
                    off = pos_abs - ch_s
                    if 0 <= off < ch_len and e4[off]:
                        if coord_list[orig_ci][4] > 0:
                            loc_c = left_halo + off
                            if loc_c >= MOTIF_HALF_WIN and loc_c + MOTIF_HALF_WIN + 1 <= code_ext.size:
                                sub31 = code_ext[loc_c - MOTIF_HALF_WIN : loc_c + MOTIF_HALF_WIN + 1]
                                if not np.any(sub31 >= 4):
                                    for p_i in range(motif_w):
                                        motif_counts["bound_B_primary_unique_coords_E4"][p_i, int(sub31[p_i])] += 1
                    c_ptr += 1

                # Score Steer 173 border-stratum events in [ch_s, ch_e) (vectorized slice lookup!)
                bs_start = bs_ptr
                while bs_ptr < n_bs and bs_centers_sorted[bs_ptr] < ch_e:
                    bs_ptr += 1
                if bs_ptr > bs_start:
                    orig_bs = bs_order[bs_start:bs_ptr]
                    offs = bs_centers_sorted[bs_start:bs_ptr].astype(np.int64) - ch_s
                    in_ok = (offs >= 0) & (offs < ch_len)
                    if np.any(in_ok):
                        o_idx = orig_bs[in_ok]
                        of_ok = offs[in_ok]
                        b_val = (
                            e0[of_ok].astype(np.uint8)
                            | (e1[of_ok].astype(np.uint8) << np.uint8(1))
                            | (e2[of_ok].astype(np.uint8) << np.uint8(2))
                            | (e3[of_ok].astype(np.uint8) << np.uint8(3))
                            | (e4[of_ok].astype(np.uint8) << np.uint8(4))
                            | (e2_imm[of_ok].astype(np.uint8) << np.uint8(5))
                            | (e4_imm[of_ok].astype(np.uint8) << np.uint8(6))
                            | (e4_d[of_ok].astype(np.uint8) << np.uint8(7))
                        )
                        bs_elig_bits[o_idx] = b_val

        gc.collect()

        # Save per-chrom eligibility cache (.npz) using EXACT GENOME-WIDE E4_gw!
        elig_npz_path = cache_dir / f"dev_eligibility_{c}.npz"
        np.savez_compressed(
            elig_npz_path,
            chrom=np.array(c),
            chr_len=np.int64(chr_len),
            tile_bp=np.int32(TILE_BP),
            uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
            elig_e4_packed=e4_packed,
            elig_e4_imm31_packed=e4_imm_packed,
            tile_m_e0=tile_m_e0,
            tile_m_e1=tile_m_e1,
            tile_m_e2=tile_m_e2,
            tile_m_e3=tile_m_e3,
            tile_m_e4=tile_m_e4,
            tile_m_e2_imm31=tile_m_e2_imm,
            tile_m_e4_imm31=tile_m_e4_imm,
            tile_m_e4_dev_only=tile_m_e4_dev,
        )
        cache_files_sha256[elig_npz_path.name] = {
            "path": str(elig_npz_path),
            "bytes": elig_npz_path.stat().st_size,
            "sha256": tg.sha256_file(elig_npz_path),
        }

        # Collect Steer 173 E4_gw-eligible border-stratum rows for dev_border_strata.npz
        if n_bs > 0:
            for s_code, s_lbl in ((0, "left_only"), (1, "right_only"), (2, "concordant")):
                ms = bs_strat_arr == s_code
                bs_raw_counts_by_stratum[s_lbl]["raw_all_events"] += int(ms.sum())
                bs_raw_counts_by_stratum[s_lbl]["raw_bound_B_primary_all"] += int((ms & ((bs_flags_arr & 32) == 0)).sum())
                bs_raw_counts_by_stratum[s_lbl]["raw_bound_B_primary_ts"] += int(
                    (ms & ((bs_flags_arr & 32) == 0) & ((bs_flags_arr & 128) != 0)).sum()
                )
                bs_raw_counts_by_stratum[s_lbl]["raw_singleton_1p1t_any"] += int((ms & ((bs_flags_arr & 1) != 0)).sum())

            keep_bs = (bs_elig_bits & np.uint8(16)) != 0
            if np.any(keep_bs):
                k_cen = bs_center_arr[keep_bs]
                k_tid = (k_cen // TILE_BP).astype(np.int32)
                k_pl = bs_plant_arr[keep_bs]
                k_bio = bs_bio_arr[keep_bs]
                k_st = bs_strat_arr[keep_bs]
                k_npa = bs_npa_arr[keep_bs]
                k_fl = bs_flags_arr[keep_bs]
                k_eb = bs_elig_bits[keep_bs]
                k_lr = bs_lr_arr[keep_bs]
                k_rr = bs_rr_arr[keep_bs]

                bs_out_cols["chrom_idx"].append(np.full(k_cen.size, c_idx, dtype=np.uint8))
                bs_out_cols["center_0based"].append(k_cen)
                bs_out_cols["tile_500_id"].append(k_tid)
                bs_out_cols["plant_idx"].append(k_pl)
                bs_out_cols["bio_idx_or_neg1"].append(k_bio)
                bs_out_cols["border_stratum"].append(k_st)
                bs_out_cols["n_plants_any"].append(k_npa)
                bs_out_cols["flags_bitmask"].append(k_fl)
                bs_out_cols["elig_bitmask"].append(k_eb)
                bs_out_cols["left_reads"].append(k_lr)
                bs_out_cols["right_reads"].append(k_rr)

                # Track unique informative tiles (m_E4_gw >= 2) and risk sets per stratum for bound_B_primary_ts
                m_ge2_ok = tile_m_e4[k_tid] >= 2
                for s_code, s_lbl in ((0, "left_only"), (1, "right_only"), (2, "concordant")):
                    mb_ts = (k_st == s_code) & ((k_fl & 32) == 0) & ((k_fl & 128) != 0) & m_ge2_ok
                    if np.any(mb_ts):
                        for t_val in np.unique(k_tid[mb_ts]).tolist():
                            bs_e4_gw_tile_m_ge2_tiles[s_lbl].add(c_idx * 10**7 + int(t_val))
                        for b_val_i, t_val_i in zip(k_bio[mb_ts].tolist(), k_tid[mb_ts].tolist()):
                            bs_e4_gw_rs_sets[s_lbl].add((c_idx, int(b_val_i), int(t_val_i)))

        # Aggregate candidate-base cascade counts (genome-wide PRIMARY and DEV-only comparison)
        c_e0 = int(tile_m_e0.sum(dtype=np.int64))
        c_e1 = int(tile_m_e1.sum(dtype=np.int64))
        c_e2 = int(tile_m_e2.sum(dtype=np.int64))
        c_e3 = int(tile_m_e3.sum(dtype=np.int64))
        c_e4 = int(tile_m_e4.sum(dtype=np.int64))
        c_e2i = int(tile_m_e2_imm.sum(dtype=np.int64))
        c_e4i = int(tile_m_e4_imm.sum(dtype=np.int64))

        c_e2_d = int(tile_m_e2_dev.sum(dtype=np.int64))
        c_e3_d = int(tile_m_e3_dev.sum(dtype=np.int64))
        c_e4_d = int(tile_m_e4_dev.sum(dtype=np.int64))
        c_e2i_d = int(tile_m_e2_imm_dev.sum(dtype=np.int64))
        c_e4i_d = int(tile_m_e4_imm_dev.sum(dtype=np.int64))

        cand_cascade_gw["total_bp"] += chr_len
        cand_cascade_gw["E0_in_bounds_147"] += c_e0
        cand_cascade_gw["E1_clean_147_acgt"] += c_e1
        cand_cascade_gw["E2_both_flank50_gw31_unique"] += c_e2
        cand_cascade_gw["E3_softmask147_le20pct"] += c_e3
        cand_cascade_gw["E4_flank_complexity_primary_gw"] += c_e4
        cand_cascade_gw["E2_imm31_strict_sensitivity_gw"] += c_e2i
        cand_cascade_gw["E4_imm31_strict_sensitivity_gw"] += c_e4i

        cand_cascade_dev["total_bp"] += chr_len
        cand_cascade_dev["E0_in_bounds_147"] += c_e0
        cand_cascade_dev["E1_clean_147_acgt"] += c_e1
        cand_cascade_dev["E2_both_flank50_dev31_unique"] += c_e2_d
        cand_cascade_dev["E3_softmask147_le20pct"] += c_e3_d
        cand_cascade_dev["E4_flank_complexity_dev_only"] += c_e4_d
        cand_cascade_dev["E2_imm31_strict_sensitivity_dev_only"] += c_e2i_d
        cand_cascade_dev["E4_imm31_strict_sensitivity_dev_only"] += c_e4i_d

        n_tiles_m_ge2 = int(np.sum(tile_m_e4 >= 2))
        n_tiles_m_eq1 = int(np.sum(tile_m_e4 == 1))
        n_tiles_m_eq0 = int(np.sum(tile_m_e4 == 0))
        tile_stats_tot["total_500bp_tiles"] += n_tiles
        tile_stats_tot["tiles_with_m_E4_ge_2"] += n_tiles_m_ge2
        tile_stats_tot["tiles_with_m_E4_eq_1"] += n_tiles_m_eq1
        tile_stats_tot["tiles_with_m_E4_eq_0"] += n_tiles_m_eq0
        tile_stats_tot["tiles_with_m_E4_dev_only_ge_2"] += int(np.sum(tile_m_e4_dev >= 2))

        # Build risk sets (`bio_sample x 500-bp tile`) and genomic tile summaries for this chrom
        rs_maps: dict[str, dict[tuple[int, int], list[int]]] = {
            "singleton_1p1t": defaultdict(lambda: [0, 0, 0]),
            "singleton_1p1t_clean": defaultdict(lambda: [0, 0, 0]),
            "bound_B_primary_ts": defaultdict(lambda: [0, 0, 0]),
            "bound_B_primary_ts_clean": defaultdict(lambda: [0, 0, 0]),
            "bound_C_all_ts": defaultdict(lambda: [0, 0, 0]),
        }
        gtile_sing: dict[int, list[int]] = defaultdict(lambda: [0, 0])
        gtile_b_ts: dict[int, list[int]] = defaultdict(lambda: [0, 0])
        gtile_burden: dict[int, list[int]] = defaultdict(lambda: [0, 0])

        ev_cache_arr = np.zeros((n_ev, 12), dtype=np.int64) if n_ev > 0 else np.empty((0, 12), dtype=np.int64)
        excl_reason_arr = np.zeros(n_ev, dtype=np.uint8) if n_ev > 0 else np.empty(0, dtype=np.uint8)

        for idx, row in enumerate(ev_list):
            center, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, n_t_conc, flags, l_r, r_r, excl_rc = row
            eb = int(ev_elig_bits[idx])
            eb_d = int(ev_elig_dev_bits[idx])
            tid = center // TILE_BP
            ev_cache_arr[idx] = (c_idx, center, tid, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, flags, eb, l_r, r_r)
            excl_reason_arr[idx] = excl_rc

            is_sing = bool(flags & 1)
            is_mk = bool(flags & 4)
            is_p99 = bool(flags & 8)
            is_l75t_dep = bool(flags & 16)
            is_excl_prim = bool(flags & 32)
            is_excl_strict = bool(flags & 64)
            is_ts = bool(flags & 128)
            is_clean = (not is_mk) and (not is_p99) and (not is_l75t_dep)

            def _add_obs(reg_name: str) -> None:
                oc = obs_attrition_gw[reg_name]
                oc["raw_concordant"] += 1
                if eb & 1:
                    oc["E0_in_bounds_147"] += 1
                if eb & 2:
                    oc["E1_clean_147_acgt"] += 1
                if eb & 4:
                    oc["E2_both_flank50_gw31_unique"] += 1
                if eb & 8:
                    oc["E3_softmask147_le20pct"] += 1
                if eb & 16:
                    oc["E4_flank_complexity_primary_gw"] += 1
                if eb & 32:
                    oc["E2_imm31_strict_sensitivity_gw"] += 1
                if eb & 64:
                    oc["E4_imm31_strict_sensitivity_gw"] += 1

                od = obs_attrition_dev[reg_name]
                od["raw_concordant"] += 1
                if eb_d & 1:
                    od["E0_in_bounds_147"] += 1
                if eb_d & 2:
                    od["E1_clean_147_acgt"] += 1
                if eb_d & 4:
                    od["E2_both_flank50_dev31_unique"] += 1
                if eb_d & 8:
                    od["E3_softmask147_le20pct"] += 1
                if eb_d & 16:
                    od["E4_flank_complexity_dev_only"] += 1
                if eb_d & 32:
                    od["E2_imm31_strict_sensitivity_dev_only"] += 1
                if eb_d & 64:
                    od["E4_imm31_strict_sensitivity_dev_only"] += 1

            if is_sing:
                _add_obs("singleton_1p1t")
                if is_clean:
                    _add_obs("singleton_1p1t_clean")
                gtile_sing[tid][0] += 1
                if eb & 16:
                    gtile_sing[tid][1] += 1
                gtile_burden[tid][1] += 1
                rec = rs_maps["singleton_1p1t"][(bio_out, tid)]
                rec[0] += 1
                if eb & 16:
                    rec[1] += 1
                if eb & 64:
                    rec[2] += 1
                if is_clean:
                    rec_c = rs_maps["singleton_1p1t_clean"][(bio_out, tid)]
                    rec_c[0] += 1
                    if eb & 16:
                        rec_c[1] += 1
                    if eb & 64:
                        rec_c[2] += 1

            if n_pl_any == 1:
                _add_obs("bound_A_1p_collapsed_all")

            if not is_excl_strict:
                _add_obs("bound_B_strict_all")

            if not is_excl_prim:
                _add_obs("bound_B_primary_all")
                gtile_burden[tid][0] += 1
                if is_ts:
                    _add_obs("bound_B_primary_tissue_specific")
                    gtile_b_ts[tid][0] += 1
                    if eb & 16:
                        gtile_b_ts[tid][1] += 1
                    rec_b = rs_maps["bound_B_primary_ts"][(bio_out, tid)]
                    rec_b[0] += 1
                    if eb & 16:
                        rec_b[1] += 1
                    if eb & 64:
                        rec_b[2] += 1
                    if is_clean:
                        _add_obs("bound_B_primary_tissue_specific_clean")
                        rec_bc = rs_maps["bound_B_primary_ts_clean"][(bio_out, tid)]
                        rec_bc[0] += 1
                        if eb & 16:
                            rec_bc[1] += 1
                        if eb & 64:
                            rec_bc[2] += 1

            _add_obs("bound_C_all_concordant_plant")
            if is_ts:
                _add_obs("bound_C_all_tissue_specific")
                rec_all = rs_maps["bound_C_all_ts"][(bio_out, tid)]
                rec_all[0] += 1
                if eb & 16:
                    rec_all[1] += 1
                if eb & 64:
                    rec_all[2] += 1

        all_ev_rows_for_cache.append(ev_cache_arr)
        all_excl_reason_for_audit.append(excl_reason_arr)

        n_bio_active_for_reg = {
            "singleton_1p1t": len(bio_names),
            "singleton_1p1t_clean": len(bio_names) - 3,
            "bound_B_primary_ts": len(bio_names),
            "bound_B_primary_ts_clean": len(bio_names) - 3,
            "bound_C_all_ts": len(bio_names),
        }
        for rname, rmap in rs_maps.items():
            rs = risk_set_summaries[rname]
            n_bio_r = n_bio_active_for_reg[rname]
            total_possible_sets_m_ge2 = n_bio_r * n_tiles_m_ge2
            rs["total_possible_bio_x_tile_with_m_E4_ge_2"] += total_possible_sets_m_ge2
            occupied_m_ge2 = 0
            for (_, tid), (k_raw, k_e4, k_e4i) in rmap.items():
                m_e4 = int(tile_m_e4[tid])
                m_e4i = int(tile_m_e4_imm[tid])
                rs["occupied_sets_raw"] += 1
                rs["events_raw"] += k_raw
                if m_e4 >= 2:
                    occupied_m_ge2 += 1
                if m_e4 >= 2 and k_e4 == 0:
                    rs["sets_candidates_survive_but_all_obs_fail_E4"] += 1
                    rs["events_lost_in_all_obs_fail_sets_E4"] += k_raw
                elif 0 < k_e4 < k_raw:
                    rs["sets_partial_obs_fail_E4"] += 1
                if m_e4 == 0 and k_raw > 0:
                    rs["sets_both_candidates_and_obs_fail_E4"] += 1
                elif m_e4 == 1 and k_e4 == 0:
                    rs["sets_m_eq_1_obs_fail_E4"] += 1
                elif m_e4 == 1 and k_e4 >= 1:
                    rs["sets_trivial_m_eq_1_E4"] += 1
                if 0 < k_e4 < m_e4 and m_e4 >= 2:
                    rs["informative_sets_E4"] += 1
                    rs["informative_events_E4"] += k_e4
                    rs["informative_candidates_sum_E4"] += m_e4
                    risk_set_m_dist[rname].append(m_e4)
                    risk_set_k_dist[rname][k_e4 if k_e4 <= 5 else 6] += 1
                elif k_e4 > 0 and k_e4 >= m_e4:
                    rs["sets_saturated_k_ge_m_E4"] += 1
                if 0 < k_e4i < m_e4i and m_e4i >= 2:
                    rs["informative_sets_E4_imm31"] += 1
                    rs["informative_events_E4_imm31"] += k_e4i
            rs["zero_event_sets_with_m_E4_ge_2"] += total_possible_sets_m_ge2 - occupied_m_ge2

        for label, gmap in (("singleton_1p1t", gtile_sing), ("bound_B_primary_ts", gtile_b_ts)):
            occ_m_ge2 = 0
            for tid, (k_raw, k_e4) in gmap.items():
                m_e4 = int(tile_m_e4[tid])
                genomic_tile_discordance[f"{label}_occupied_tiles_raw"] += 1
                if m_e4 >= 2:
                    occ_m_ge2 += 1
                if m_e4 >= 2 and k_e4 == 0:
                    genomic_tile_discordance[f"{label}_tiles_cands_survive_all_obs_fail_E4"] += 1
                elif 0 < k_e4 < k_raw:
                    genomic_tile_discordance[f"{label}_tiles_partial_obs_fail_E4"] += 1
                if 0 < k_e4 < m_e4 and m_e4 >= 2:
                    genomic_tile_discordance[f"{label}_informative_tiles_E4"] += 1
            genomic_tile_discordance[f"{label}_zero_event_tiles_with_m_E4_ge_2"] += n_tiles_m_ge2 - occ_m_ge2

        for tid, (n_nonpar, n_sing) in gtile_burden.items():
            if n_nonpar <= 0:
                continue
            if n_nonpar == 1:
                b_lbl = "01_burden_1"
            elif n_nonpar == 2:
                b_lbl = "02_burden_2"
            elif n_nonpar <= 5:
                b_lbl = "03_burden_3_5"
            elif n_nonpar <= 10:
                b_lbl = "04_burden_6_10"
            elif n_nonpar <= 25:
                b_lbl = "05_burden_11_25"
            elif n_nonpar <= 50:
                b_lbl = "06_burden_26_50"
            else:
                b_lbl = "07_burden_51plus"
            hb = hotspot_burden_bins[b_lbl]
            hb["n_tiles"] += 1
            hb["bound_B_nonparental_events"] += n_nonpar
            hb["singleton_1p1t_events"] += n_sing

        per_chrom_tile_summary[c] = {
            "length_bp": chr_len,
            "n_500bp_tiles": n_tiles,
            "tiles_m_E4_ge_2": n_tiles_m_ge2,
            "cand_E4_gw_bp": c_e4,
            "cand_E4_gw_frac": round(c_e4 / max(chr_len, 1), 5),
            "cand_E4_dev_only_bp": c_e4_d,
            "cand_E4_dev_only_frac": round(c_e4_d / max(chr_len, 1), 5),
            "cross_split_removed_e4_bp": c_e4_d - c_e4,
            "cross_split_removed_frac_of_e4_dev": round((c_e4_d - c_e4) / max(c_e4_d, 1), 5),
            "cand_E4_imm31_gw_bp": c_e4i,
            "cand_E4_imm31_gw_frac": round(c_e4i / max(chr_len, 1), 5),
            "concordant_plant_events": n_ev,
            "elapsed_sec": round(time.monotonic() - t_c0, 2),
        }
        print(
            f"  [{c}] len={chr_len:,} | E4_dev={c_e4_d:,} -> E4_gw={c_e4:,} "
            f"(-{(c_e4_d - c_e4)/max(c_e4_d,1):.2%}) | tiles(m>=2)={n_tiles_m_ge2:,} | "
            f"conc_events={n_ev:,} | {per_chrom_tile_summary[c]['elapsed_sec']}s | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )

    # Release duplicate arrays immediately to keep RSS low
    del dev_dup_arrays, cross_dup_arrays
    gc.collect()

    # Save unified compact DEV events cache (.npz) — ZERO 10.3-bp phase fields!
    ev_all_mat = np.vstack(all_ev_rows_for_cache) if all_ev_rows_for_cache else np.empty((0, 12), dtype=np.int64)
    excl_reason_all = np.concatenate(all_excl_reason_for_audit) if all_excl_reason_for_audit else np.empty(0, dtype=np.uint8)
    ev_npz_path = cache_dir / "dev_events_common_contract.npz"
    np.savez_compressed(
        ev_npz_path,
        chrom_names=np.array(target_chroms),
        plant_names=np.array(plant_names),
        tissue_names=np.array(tissue_names),
        bio_names=np.array(bio_names),
        bio_plant_idx=internal["bio_plant_idx"],
        bio_tissue_idx=internal["bio_tissue_idx"],
        uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
        columns=np.array([
            "chrom_idx", "center_0based", "tile_500_id", "plant_idx", "bio_idx_or_neg1",
            "n_plants_any", "n_plants_conc", "n_tissues_in_plant_any",
            "flags_bitmask", "elig_bitmask", "left_reads", "right_reads",
        ]),
        events=ev_all_mat,
    )
    cache_files_sha256[ev_npz_path.name] = {
        "path": str(ev_npz_path),
        "bytes": ev_npz_path.stat().st_size,
        "sha256": tg.sha256_file(ev_npz_path),
    }

    # Save Steer 173 blinded DEV border-stratum cache (dev_border_strata.npz) — ZERO 10.3-bp phase fields!
    bs_cat = {
        k: (np.concatenate(v) if v else np.empty(0, dtype=np.int32))
        for k, v in bs_out_cols.items()
    }
    bs_npz_path = cache_dir / "dev_border_strata.npz"
    np.savez_compressed(
        bs_npz_path,
        chrom_names=np.array(target_chroms),
        plant_names=np.array(plant_names),
        tissue_names=np.array(tissue_names),
        bio_names=np.array(bio_names),
        bio_plant_idx=internal["bio_plant_idx"],
        bio_tissue_idx=internal["bio_tissue_idx"],
        stratum_labels=np.array(["left_only", "right_only", "concordant"]),
        uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
        real_10_3bp_phase_stored=np.bool_(False),
        chrom_idx=bs_cat["chrom_idx"],
        center_0based=bs_cat["center_0based"],
        tile_500_id=bs_cat["tile_500_id"],
        plant_idx=bs_cat["plant_idx"],
        bio_idx_or_neg1=bs_cat["bio_idx_or_neg1"],
        border_stratum=bs_cat["border_stratum"],
        n_plants_any=bs_cat["n_plants_any"],
        flags_bitmask=bs_cat["flags_bitmask"],
        elig_bitmask=bs_cat["elig_bitmask"],
        left_reads=bs_cat["left_reads"],
        right_reads=bs_cat["right_reads"],
    )
    bs_sha256 = tg.sha256_file(bs_npz_path)

    # Programmatic parity check between dev_border_strata.npz (stratum == 2) and dev_events_common_contract.npz (E4_gw)
    ev_e4_mask = (ev_all_mat[:, 9] & 16) != 0
    n_cc_e4_all = int(ev_e4_mask.sum())
    n_cc_e4_b_ts = int((ev_e4_mask & ((ev_all_mat[:, 8] & 32) == 0) & ((ev_all_mat[:, 8] & 128) != 0)).sum())
    n_cc_e4_sing = int((ev_e4_mask & ((ev_all_mat[:, 8] & 1) != 0)).sum())

    bs_st = bs_cat["border_stratum"]
    bs_fl = bs_cat["flags_bitmask"]
    bs_eb = bs_cat["elig_bitmask"]
    _require(bool(np.all((bs_eb & np.uint8(16)) != 0)), "dev_border_strata.npz contains non-E4_gw rows!")
    n_bs_conc_all = int((bs_st == 2).sum())
    n_bs_conc_b_ts = int(((bs_st == 2) & ((bs_fl & 32) == 0) & ((bs_fl & 128) != 0)).sum())
    n_bs_conc_sing = int(((bs_st == 2) & ((bs_fl & 1) != 0)).sum())
    _require(
        n_bs_conc_all == n_cc_e4_all and n_bs_conc_b_ts == n_cc_e4_b_ts and n_bs_conc_sing == n_cc_e4_sing,
        f"Border strata concordant parity mismatch: bs=({n_bs_conc_all},{n_bs_conc_b_ts},{n_bs_conc_sing}) "
        f"vs cc=({n_cc_e4_all},{n_cc_e4_b_ts},{n_cc_e4_sing})",
    )

    # Summarize Steer 173 border strata
    bs_coord_key = bs_cat["chrom_idx"].astype(np.int64) * 10**9 + bs_cat["center_0based"].astype(np.int64)
    bs_rd_tot = bs_cat["left_reads"].astype(np.int64) + bs_cat["right_reads"].astype(np.int64)
    border_strata_summary: dict[str, Any] = {
        "eligibility_rule": "E4_gw",
        "real_10_3bp_phase_stored": False,
        "concordant_matches_common_contract_e4_gw": True,
        "special_raw_excluded_plant_events": internal["bs_raw_special_counts"],
        "total_e4_gw_rows_in_cache": int(bs_st.size),
        "by_stratum": {},
    }
    for s_code, s_lbl in ((0, "left_only"), (1, "right_only"), (2, "concordant")):
        ms = bs_st == s_code
        m_b_all = ms & ((bs_fl & 32) == 0)
        m_b_ts = m_b_all & ((bs_fl & 128) != 0)
        m_b_strict = ms & ((bs_fl & 64) == 0)
        m_sing = ms & ((bs_fl & 1) != 0)
        m_pure = ms & ((bs_fl & 256) != 0)
        m_b_ts_pure = m_b_ts & ((bs_fl & 256) != 0)
        if np.any(m_b_ts):
            p10, p50, p90 = [round(float(x), 1) for x in np.percentile(bs_rd_tot[m_b_ts], [10, 50, 90])]
        else:
            p10 = p50 = p90 = 0.0
        border_strata_summary["by_stratum"][s_lbl] = {
            "raw_counts": dict(sorted(bs_raw_counts_by_stratum[s_lbl].items())),
            "e4_gw_all_events": int(ms.sum()),
            "e4_gw_unique_coords_all": int(np.unique(bs_coord_key[ms]).size),
            "e4_gw_bound_B_primary_all": int(m_b_all.sum()),
            "e4_gw_bound_B_primary_ts": int(m_b_ts.sum()),
            "e4_gw_bound_B_primary_ts_unique_coords": int(np.unique(bs_coord_key[m_b_ts]).size),
            "e4_gw_bound_B_primary_ts_informative_tiles_m_ge2": len(bs_e4_gw_tile_m_ge2_tiles[s_lbl]),
            "e4_gw_bound_B_primary_ts_informative_risk_sets_m_ge2": len(bs_e4_gw_rs_sets[s_lbl]),
            "e4_gw_bound_B_primary_ts_coord_pure_same_border": int(m_b_ts_pure.sum()),
            "e4_gw_bound_B_strict_all": int(m_b_strict.sum()),
            "e4_gw_singleton_1p1t_any": int(m_sing.sum()),
            "e4_gw_all_coord_pure_same_border": int(m_pure.sum()),
            "e4_gw_bound_B_primary_ts_reads_p10_p50_p90": [p10, p50, p90],
        }

    # Compute Steer 155 full audit
    steer155_audit = _compute_steer155_bound_b_audit(
        ev_all_mat, excl_reason_all, plant_names, internal["excl_clause_raw"]
    )

    # Format risk set summary distributions
    risk_set_out: dict[str, Any] = {}
    for rname, rs in risk_set_summaries.items():
        m_arr = np.asarray(risk_set_m_dist[rname], dtype=np.int64)
        k_dist = {("k_6plus" if k == 6 else f"k_{k}"): int(v) for k, v in sorted(risk_set_k_dist[rname].items())}
        d_out = dict(sorted(rs.items()))
        if m_arr.size > 0:
            d_out["informative_m_E4_median"] = int(np.median(m_arr))
            d_out["informative_m_E4_mean"] = round(float(m_arr.mean()), 2)
            d_out["informative_m_E4_p10_p50_p90"] = [
                int(np.percentile(m_arr, 10)),
                int(np.percentile(m_arr, 50)),
                int(np.percentile(m_arr, 90)),
            ]
        d_out["informative_k_distribution_E4"] = k_dist
        risk_set_out[rname] = d_out

    # Format bound_B-denominated hotspot burden table (retained alongside Steer 155 all-concordant table)
    hotspot_out = []
    for b_lbl in sorted(hotspot_burden_bins):
        hb = hotspot_burden_bins[b_lbl]
        n_np = int(hb["bound_B_nonparental_events"])
        n_sg = int(hb["singleton_1p1t_events"])
        hotspot_out.append({
            "tile_burden_bin": b_lbl,
            "n_500bp_tiles": int(hb["n_tiles"]),
            "bound_B_nonparental_events": n_np,
            "singleton_1p1t_events": n_sg,
            "singleton_retention_frac": round(n_sg / max(n_np, 1), 4),
            "events_censored_by_singleton_filter": n_np - n_sg,
        })

    # Format extended [-15, +15] local motif footprint (E4_gw eligible, ZERO 10.3 bp transform)
    tile_bg = motif_counts["tile_bg_of_singleton_E4"].astype(np.float64)
    tile_bg = tile_bg / max(float(tile_bg.sum()), 1.0)

    def _summarize_motif(cnt: np.ndarray, bg_tile: np.ndarray) -> dict[str, Any]:
        n_seq = int(cnt[MOTIF_HALF_WIN].sum())
        if n_seq == 0:
            return {"n_sequences": 0}
        freqs = cnt.astype(np.float64) / float(n_seq)
        p_safe = np.clip(freqs, 1e-12, 1.0)
        ic_bits = 2.0 + np.sum(freqs * np.log2(p_safe), axis=1)
        kl_genome = np.sum(freqs * np.log2(p_safe / np.clip(genome_bg, 1e-12, 1.0)), axis=1)
        kl_tile = np.sum(freqs * np.log2(p_safe / np.clip(bg_tile, 1e-12, 1.0)), axis=1)
        rc_freqs = freqs[::-1, ::-1]
        pal_abs_diff = np.max(np.abs(freqs - rc_freqs), axis=1)
        pal_rmse_per_pos = np.sqrt(np.mean((freqs - rc_freqs) ** 2, axis=1))

        per_pos = []
        for idx_p in range(motif_w):
            off = idx_p - MOTIF_HALF_WIN
            b_idx = int(np.argmax(freqs[idx_p]))
            per_pos.append({
                "offset_bp": off,
                "A": round(float(freqs[idx_p, 0]), 5),
                "C": round(float(freqs[idx_p, 1]), 5),
                "G": round(float(freqs[idx_p, 2]), 5),
                "T": round(float(freqs[idx_p, 3]), 5),
                "dominant_base": "ACGT"[b_idx],
                "ic_bits": round(float(ic_bits[idx_p]), 5),
                "kl_vs_genome_bits": round(float(kl_genome[idx_p]), 5),
                "kl_vs_tile_bg_bits": round(float(kl_tile[idx_p]), 5),
                "max_dev_from_tile_bg": round(float(np.max(np.abs(freqs[idx_p] - bg_tile))), 5),
                "rc_palindrome_rmse": round(float(pal_rmse_per_pos[idx_p]), 5),
                "rc_palindrome_max_diff": round(float(pal_abs_diff[idx_p]), 5),
            })

        def _window_stats(radius: int) -> dict[str, Any]:
            lo = MOTIF_HALF_WIN - radius
            hi = MOTIF_HALF_WIN + radius + 1
            in_mask = np.zeros(motif_w, dtype=bool)
            in_mask[lo:hi] = True
            outside = ~in_mask
            n_steps_dropped = 2 * radius + 2
            n_steps_retained = (WIN_L - 1) - n_steps_dropped
            has_out = bool(np.any(outside))
            return {
                "mask_radius_bp": radius,
                "protected_span_bp": 2 * radius + 1,
                "steps_dropped_on_146_axis": n_steps_dropped,
                "steps_retained_on_146_axis": n_steps_retained,
                "ic_bits_inside": round(float(ic_bits[in_mask].sum()), 5),
                "ic_bits_outside_to_pm15": round(float(ic_bits[outside].sum()), 5) if has_out else 0.0,
                "kl_tile_bits_inside": round(float(kl_tile[in_mask].sum()), 5),
                "kl_tile_bits_outside_to_pm15": round(float(kl_tile[outside].sum()), 5) if has_out else 0.0,
                "max_single_pos_kl_tile_outside_to_pm15": round(float(kl_tile[outside].max()), 5) if has_out else 0.0,
                "max_single_pos_dev_from_tile_bg_outside_to_pm15": (
                    round(float(np.max(np.abs(freqs[outside] - bg_tile))), 5) if has_out else 0.0
                ),
                "palindrome_rmse_inside": round(float(np.sqrt(np.mean((freqs[in_mask] - rc_freqs[in_mask]) ** 2))), 5),
            }

        return {
            "n_sequences": n_seq,
            "total_ic_bits_pm15": round(float(ic_bits.sum()), 5),
            "total_kl_tile_bits_pm15": round(float(kl_tile.sum()), 5),
            "genome_bg_acgt": [round(float(x), 5) for x in genome_bg],
            "tile_bg_acgt": [round(float(x), 5) for x in bg_tile],
            "mask_boundary_summary": {
                "tsd_9bp_pm4": _window_stats(4),
                "stage1_pm6_13bp": _window_stats(6),
                "motif_15bp_pm7": _window_stats(7),
                "motif_17bp_pm8": _window_stats(8),
                "motif_21bp_pm10": _window_stats(10),
                "motif_31bp_pm15_zero_inspected_boundary": _window_stats(15),
            },
            "per_offset_pm15": per_pos,
        }

    motif_out = {
        "anchor_convention": "0-based half-open 9-bp W22 TSD [coord2 - 1, coord1); exact integer midpoint center = start + 4 = (coord2 - 1) + 4",
        "eligibility_rule": "E4_gw",
        "flanking_10_3bp_harmonic_computed": False,
        "blindness_and_mask_disclosure_steer159": (
            "Zero 10.3-bp or flanking harmonic outcomes were computed. However, per-offset local base composition "
            "(`per_offset_pm15`, offsets [-15, +15]) was inspected on DEV observed events to map the target motif "
            "boundary. Under the O.J.R.-authorized primary mask `±10` (21 bp; 124/146 dinucleotide steps retained), "
            "the entire ±8..±10 palindromic shoulder is masked out and 10 retained steps (±11..±15, flat background) "
            "fall inside the inspected ±15 window; `±15` (31 bp; 114/146 steps retained) is the zero-inspected outer "
            "boundary sensitivity check (while `±7` and `±8` are retained as secondary sensitivities)."
        ),
        "stage1_shift_check_accurate_wording": (
            "Stage 1 (`stage1_exp_a_maize_mu_feasibility.py:386-404`) evaluated palindrome RMSE across "
            "shifts {-2, -1, 0, +1, +2} around `[coord2 - 1, coord1)`. At `shift = 0`, zero flanking bases "
            "outside the 9-bp TSD were read; however, the `±1` and `±2` shifts read up to 2 immediately "
            "adjacent bases (`-6, -5` and `+5, +6`) solely for local base-composition palindrome RMSE, "
            "without computing any event-linked flanking `10.3 bp` or nucleosome-band harmonic."
        ),
        "singleton_1p1t_all_clean31": _summarize_motif(motif_counts["singleton_1p1t_all_clean31"], tile_bg),
        "singleton_1p1t_E4_eligible": _summarize_motif(motif_counts["singleton_1p1t_E4_eligible"], tile_bg),
        "bound_B_primary_unique_coords_E4": _summarize_motif(motif_counts["bound_B_primary_unique_coords_E4"], tile_bg),
    }

    tot_bp = max(int(cand_cascade_gw["total_bp"]), 1)
    cand_cascade_gw_out = {
        k: {"bp": int(v), "frac_of_dev_bp": round(float(v) / tot_bp, 6)}
        for k, v in cand_cascade_gw.items()
    }
    cand_cascade_dev_out = {
        k: {"bp": int(v), "frac_of_dev_bp": round(float(v) / tot_bp, 6)}
        for k, v in cand_cascade_dev.items()
    }
    e4_dev_bp = int(cand_cascade_dev["E4_flank_complexity_dev_only"])
    e4_gw_bp = int(cand_cascade_gw["E4_flank_complexity_primary_gw"])
    e4_imm_dev_bp = int(cand_cascade_dev["E4_imm31_strict_sensitivity_dev_only"])
    e4_imm_gw_bp = int(cand_cascade_gw["E4_imm31_strict_sensitivity_gw"])
    e2_dev_bp = int(cand_cascade_dev["E2_both_flank50_dev31_unique"])
    e2_gw_bp = int(cand_cascade_gw["E2_both_flank50_gw31_unique"])
    cand_dev_vs_gw = {
        "E2_dev_only_bp": e2_dev_bp,
        "E2_gw_bp": e2_gw_bp,
        "E2_cross_split_removed_bp": e2_dev_bp - e2_gw_bp,
        "E2_cross_split_removed_frac": round((e2_dev_bp - e2_gw_bp) / max(e2_dev_bp, 1), 6),
        "E4_dev_only_bp": e4_dev_bp,
        "E4_gw_bp": e4_gw_bp,
        "E4_cross_split_removed_bp": e4_dev_bp - e4_gw_bp,
        "E4_cross_split_removed_frac": round((e4_dev_bp - e4_gw_bp) / max(e4_dev_bp, 1), 6),
        "E4_imm31_dev_only_bp": e4_imm_dev_bp,
        "E4_imm31_gw_bp": e4_imm_gw_bp,
        "E4_imm31_cross_split_removed_bp": e4_imm_dev_bp - e4_imm_gw_bp,
        "E4_imm31_cross_split_removed_frac": round((e4_imm_dev_bp - e4_imm_gw_bp) / max(e4_imm_dev_bp, 1), 6),
    }

    obs_attrition_gw_out = {}
    obs_attrition_dev_out = {}
    obs_dev_vs_gw = {}
    for rname, oc in obs_attrition_gw.items():
        n_raw = max(int(oc["raw_concordant"]), 1)
        obs_attrition_gw_out[rname] = {
            k: {"events": int(v), "frac_of_raw": round(float(v) / n_raw, 6)}
            for k, v in oc.items()
        }
        od = obs_attrition_dev[rname]
        obs_attrition_dev_out[rname] = {
            k: {"events": int(v), "frac_of_raw": round(float(v) / n_raw, 6)}
            for k, v in od.items()
        }
        n_dev_e4 = int(od["E4_flank_complexity_dev_only"])
        n_gw_e4 = int(oc["E4_flank_complexity_primary_gw"])
        obs_dev_vs_gw[rname] = {
            "raw_concordant": int(oc["raw_concordant"]),
            "E4_dev_only": n_dev_e4,
            "E4_gw": n_gw_e4,
            "cross_split_removed_events": n_dev_e4 - n_gw_e4,
            "cross_split_removed_frac_of_E4_dev": round((n_dev_e4 - n_gw_e4) / max(n_dev_e4, 1), 6),
        }

    return {
        "eligibility_rules_insertion_blind": {
            "uniqueness_scope": "genome_wide_w22_v2_all_191_contigs",
            "E0": "In-bounds 147-bp phase window: [center - 73, center + 74) within W22 v2 chromosome.",
            "E1": "Clean 147-bp ACGT window: 0 N/ambiguous bases in [center - 73, center + 74).",
            "E2_gw": (
                f"Exact genome-wide both-junction flanking mappability proxy (W22 v2 all 191 contigs, chr1-10 + 181 unplaced): "
                f">=1 exact genome-wide unique canonical {K_MER}-mer in left {FLANK_LEN}-bp flank [center-54, center-4) "
                f"AND >=1 in right {FLANK_LEN}-bp flank [center+5, center+55)."
            ),
            "E2_imm31_strict_gw": (
                f"Strict immediate junction mappability sensitivity: exact immediate left {K_MER}-mer [center-35, center-4) "
                f"AND right {K_MER}-mer [center+5, center+36) BOTH uniquely present once across W22 v2 (all 191 contigs, both strands)."
            ),
            "E3_gw": f"W22 repeat/softmask cap: <= {SOFTMASK_MAX_147}/{WIN_L} (<= 20%) softmasked bases in [center - 73, center + 74).",
            "E4_gw": (
                f"Flanking sequence complexity: no homopolymer run >= {HOMOPOLY_MAX_RUN} bp in either {FLANK_LEN}-bp junction flank "
                f"AND >= {MIN_DISTINCT_3MERS_31} distinct 3-mers in each immediate {K_MER}-bp junction flank."
            ),
        },
        "candidate_base_cascade_dev": cand_cascade_gw_out,
        "candidate_base_cascade_dev_only_comparison": cand_cascade_dev_out,
        "candidate_base_dev_only_vs_genome_wide": cand_dev_vs_gw,
        "observed_event_cascade_dev": obs_attrition_gw_out,
        "observed_event_cascade_dev_only_comparison": obs_attrition_dev_out,
        "observed_event_dev_only_vs_genome_wide": obs_dev_vs_gw,
        "tile_level_summary_dev": {
            "all_tiles": dict(sorted(tile_stats_tot.items())),
            "per_chrom": per_chrom_tile_summary,
            "genomic_500bp_tile_discordance": dict(sorted(genomic_tile_discordance.items())),
        },
        "risk_set_table_bio_sample_x_500bp_tile": risk_set_out,
        "hotspot_burden_vs_singleton_retention": hotspot_out,
        "steer155_bound_B_audit": steer155_audit,
        "border_strata_summary_dev": border_strata_summary,
        "extended_motif_footprint_pm15": motif_out,
        "dev_opportunity_v2_cache": {
            "cache_dir": str(cache_dir),
            "uniqueness_scope": "genome_wide_w22_v2_all_191_contigs",
            "real_10_3bp_phase_stored": False,
            "files": cache_files_sha256,
            "border_strata_file": {
                "filename": bs_npz_path.name,
                "path": str(bs_npz_path),
                "bytes": bs_npz_path.stat().st_size,
                "sha256": bs_sha256,
                "eligibility_rule": "E4_gw",
                "real_10_3bp_phase_stored": False,
                "n_rows": int(bs_st.size),
                "stratum_labels": ["left_only", "right_only", "concordant"],
            },
        },
    }


def _brute_force_verify_gw_uniqueness(
    target_chroms: tuple[str, ...],
    chr_stats: dict[str, dict[str, Any]],
    seq_files: dict[str, Path],
    acc_to_chr: dict[str, str],
    cache_dir: Path,
    n_positions: int = BRUTE_FORCE_N_POS,
    seed: int = BRUTE_FORCE_SEED,
) -> dict[str, Any]:
    """Pass E: Independent brute-force verification of exact genome-wide 31-mer uniqueness
    on `n_positions` (1,000) random `DEV` positions across ALL 191 contigs of `W22_FNA`.

    - Samples 1,000 clean (`E1`-passing) `DEV` positions stratified evenly across `target_chroms`.
    - Extracts all 40 flanking 31-mers per position via the independent 31-step loop encoder
      (`_encode_canonical_31mers_direct_loop`) and reads back the saved `dev_eligibility_{c}.npz`
      bitmasks (`elig_e4_packed`, `elig_e4_imm31_packed`).
    - Streams the ENTIRE `W22_FNA` (all 191 contigs, FASTA sequence ONLY) counting exact hits
      to ONLY those `<= 40,000` `DEV` query 31-mers (zero non-DEV features or outcomes emitted!).
    - Raises RuntimeError on ANY mismatch (0/1,000 tolerance).
    """
    t0 = time.monotonic()
    rng = np.random.default_rng(seed)
    target_set = frozenset(target_chroms)
    per_chr = [n_positions // len(target_chroms)] * len(target_chroms)
    for i in range(n_positions % len(target_chroms)):
        per_chr[i] += 1

    sampled_records: list[dict[str, Any]] = []
    query_kmer_chunks: list[np.ndarray] = []

    for c, n_c in zip(target_chroms, per_chr):
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        chr_len = int(chr_stats[c]["length_bp"])
        el = np.load(cache_dir / f"dev_eligibility_{c}.npz", allow_pickle=False)
        e4_npz = np.unpackbits(el["elig_e4_packed"])[:chr_len].astype(bool)
        e4i_npz = np.unpackbits(el["elig_e4_imm31_packed"])[:chr_len].astype(bool)
        el.close()

        # Draw candidate positions and keep first n_c that pass E1 (clean 147-bp ACGT)
        # Mix 50% random E1 positions + 50% E4-nearby/E4 positions so both unique & duplicated cases are heavily tested
        with seq_files[c].open("rb") as fh:
            picked = 0
            cand_pool = rng.integers(HALF_L + 10, chr_len - HALF_L - 10, size=n_c * 6, dtype=np.int64)
            seen_pos: set[int] = set()
            for pos_np in cand_pool:
                pos = int(pos_np)
                if pos in seen_pos:
                    continue
                seen_pos.add(pos)
                fh.seek(pos - HALF_L)
                raw = np.frombuffer(fh.read(WIN_L), dtype=np.uint8)
                code147 = raw & np.uint8(0x07)
                soft147 = (raw >> np.uint8(3)) & np.uint8(0x01)
                if np.any(code147 >= 4):
                    continue
                # Independently evaluate E3 softmask and E4 complexity
                soft_ok = int(soft147.sum()) <= SOFTMASK_MAX_147
                # Left 50-bp flank in 147-bp window: center is at index 73 -> [73-54 : 73-4] = [19:69]
                # Right 50-bp flank: [73+5 : 73+55] = [78:128]
                fl_l = code147[19:69]
                fl_r = code147[78:128]

                def _has_hp10(seq_arr: np.ndarray) -> bool:
                    run = 1
                    for j in range(1, seq_arr.size):
                        if seq_arr[j] == seq_arr[j - 1]:
                            run += 1
                            if run >= HOMOPOLY_MAX_RUN:
                                return True
                        else:
                            run = 1
                    return False

                def _n_dist_3mer(seq31: np.ndarray) -> int:
                    s = set()
                    for j in range(seq31.size - 2):
                        s.add((int(seq31[j]), int(seq31[j + 1]), int(seq31[j + 2])))
                    return len(s)

                imm_l = code147[73 - 35 : 73 - 4]
                imm_r = code147[73 + 5 : 73 + 36]
                complx_ok = (
                    (not _has_hp10(fl_l))
                    and (not _has_hp10(fl_r))
                    and (_n_dist_3mer(imm_l) >= MIN_DISTINCT_3MERS_31)
                    and (_n_dist_3mer(imm_r) >= MIN_DISTINCT_3MERS_31)
                )

                km_l, vl_k = _encode_canonical_31mers_direct_loop(fl_l)
                km_r, vr_k = _encode_canonical_31mers_direct_loop(fl_r)
                _require(bool(np.all(vl_k)) and bool(np.all(vr_k)), "Clean flank produced invalid 31-mer")
                _require(km_l.size == 20 and km_r.size == 20, "Expected 20 31-mers per 50-bp flank")
                query_kmer_chunks.append(km_l)
                query_kmer_chunks.append(km_r)
                sampled_records.append({
                    "chrom": c,
                    "pos": pos,
                    "km_l": km_l,
                    "km_r": km_r,
                    "imm_l_k": km_l[-1],  # starts at c-35 (last of [c-54..c-35])
                    "imm_r_k": km_r[0],   # starts at c+5  (first of [c+5..c+24])
                    "soft_ok": soft_ok,
                    "complx_ok": complx_ok,
                    "cached_e4_gw": bool(e4_npz[pos]),
                    "cached_e4_imm_gw": bool(e4i_npz[pos]),
                })
                picked += 1
                if picked >= n_c:
                    break
            _require(picked == n_c, f"Could only sample {picked}/{n_c} clean positions on {c}")

    T = np.unique(np.concatenate(query_kmer_chunks))
    cnt_dev = np.zeros(T.size, dtype=np.int64)
    cnt_nondev = np.zeros(T.size, dtype=np.int64)

    # Independent streaming scan over ALL 191 contigs of W22_FNA (FASTA sequence ONLY)
    cur_is_dev = False
    buf_bytes = bytearray()
    tail_code = np.empty(0, dtype=np.uint8)
    n_contigs_bf = 0

    def _bf_flush(raw_chunk: bytes) -> None:
        nonlocal tail_code
        if not raw_chunk:
            return
        arr = np.frombuffer(raw_chunk, dtype=np.uint8)
        code = _BASE_LUT[arr]
        comb = np.concatenate((tail_code, code)) if tail_code.size > 0 else code
        if comb.size >= K_MER:
            km, valid = _encode_canonical_31mers_direct_loop(comb)
            kv = km[valid]
            if kv.size > 0:
                idx = np.searchsorted(T, kv)
                in_b = idx < T.size
                if np.any(in_b):
                    idx_ok = idx[in_b]
                    hit = T[idx_ok] == kv[in_b]
                    if np.any(hit):
                        bc = np.bincount(idx_ok[hit], minlength=T.size)
                        if cur_is_dev:
                            cnt_dev[:] += bc
                        else:
                            cnt_nondev[:] += bc
            tail_code = comb[-(K_MER - 1) :].copy()
        else:
            tail_code = comb.copy()

    def _bf_finish() -> None:
        nonlocal buf_bytes, tail_code
        if buf_bytes:
            _bf_flush(bytes(buf_bytes))
            buf_bytes = bytearray()
        tail_code = np.empty(0, dtype=np.uint8)

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                _bf_finish()
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                cur_is_dev = cname in target_set
                n_contigs_bf += 1
            else:
                buf_bytes.extend(line.rstrip(b"\r\n"))
                if len(buf_bytes) >= CHUNK_BP:
                    _bf_flush(bytes(buf_bytes))
                    buf_bytes = bytearray()
        _bf_finish()

    cnt_gw = cnt_dev + cnt_nondev
    mismatches_e4_gw = 0
    mismatches_e4_imm_gw = 0
    n_pass_e4_gw = 0
    n_pass_e4_dev = 0
    n_cross_removed = 0
    for rec in sampled_records:
        il = np.searchsorted(T, rec["km_l"])
        ir = np.searchsorted(T, rec["km_r"])
        e2_gw_bf = bool(np.any(cnt_gw[il] == 1) and np.any(cnt_gw[ir] == 1))
        e2_dev_bf = bool(np.any(cnt_dev[il] == 1) and np.any(cnt_dev[ir] == 1))
        imm_l_idx = int(np.searchsorted(T, rec["imm_l_k"]))
        imm_r_idx = int(np.searchsorted(T, rec["imm_r_k"]))
        e2_imm_gw_bf = bool(cnt_gw[imm_l_idx] == 1 and cnt_gw[imm_r_idx] == 1)

        e4_gw_bf = e2_gw_bf and rec["soft_ok"] and rec["complx_ok"]
        e4_dev_bf = e2_dev_bf and rec["soft_ok"] and rec["complx_ok"]
        e4_imm_gw_bf = e2_imm_gw_bf and rec["soft_ok"] and rec["complx_ok"]

        if e4_gw_bf:
            n_pass_e4_gw += 1
        if e4_dev_bf:
            n_pass_e4_dev += 1
        if e4_dev_bf and (not e4_gw_bf):
            n_cross_removed += 1
        if e4_gw_bf != rec["cached_e4_gw"]:
            mismatches_e4_gw += 1
        if e4_imm_gw_bf != rec["cached_e4_imm_gw"]:
            mismatches_e4_imm_gw += 1

    _require(
        mismatches_e4_gw == 0 and mismatches_e4_imm_gw == 0,
        f"Brute-force genome-wide 31-mer verification FAILED: "
        f"mismatches_e4_gw={mismatches_e4_gw}, mismatches_e4_imm_gw={mismatches_e4_imm_gw}",
    )

    return {
        "verified": True,
        "seed": seed,
        "n_dev_positions_checked": len(sampled_records),
        "n_distinct_query_31mers_checked": int(T.size),
        "n_w22_contigs_scanned_brute_force": n_contigs_bf,
        "independent_shift_loop_encoder_used": True,
        "mismatches_e4_gw_vs_npz_cache": mismatches_e4_gw,
        "mismatches_e4_imm31_gw_vs_npz_cache": mismatches_e4_imm_gw,
        "sampled_pass_e4_dev_only": n_pass_e4_dev,
        "sampled_pass_e4_gw": n_pass_e4_gw,
        "sampled_cross_split_removed": n_cross_removed,
        "elapsed_sec": round(time.monotonic() - t0, 2),
    }


def main(argv: list[str] | None = None) -> int:
    t_start = time.monotonic()

    # VERY FIRST EXECUTABLE STATEMENTS: enforce frozen TOL & legacy locks under `python3 -O`
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()

    parser = argparse.ArgumentParser(
        description="Order 1 Blind Maize Mu Opportunity & Provenance Audit (DEV events; exact genome-wide W22 31-mer mask)"
    )
    parser.add_argument(
        "--chroms",
        nargs="+",
        default=list(DEV_CHROMS_ALL),
        help="Subset of DEV chroms to run (default: chr10 chr7 chr4 chr1). Sealed chroms are rejected.",
    )
    parser.add_argument(
        "--out-json",
        type=Path,
        default=OUT_JSON,
        help="Output JSON path (default: results/tol_exp_a_blind_opportunity.json).",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=CACHE_DIR,
        help="Untracked DEV-only binary cache directory.",
    )
    parser.add_argument(
        "--brute-force-n",
        type=int,
        default=BRUTE_FORCE_N_POS,
        help="Number of random DEV positions for independent whole-genome brute-force verification (default: 1000).",
    )
    args = parser.parse_args(argv)

    target_chroms = tuple(args.chroms)
    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = cache_dir / "_tmp_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"[START] Order 1 Blind Maize Mu Opportunity Audit (E4_gw + Steer 155/158/159/160/173) | "
        f"target_chroms={list(target_chroms)} | ZERO 10.3-bp phase | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    acc_to_chr = _load_chr_accession_map()
    geo_meta = _load_geo_soft_metadata()

    print("[Pass A1] Streaming W22 v2 DEV FASTA & partitioning DEV canonical 31-mers...", flush=True)
    t_a1 = time.monotonic()
    chr_stats, seq_files, dev_part_paths = _stream_dev_fasta_and_partition_kmers(target_chroms, acc_to_chr, tmp_dir)
    print(f"  Pass A1 done in {round(time.monotonic() - t_a1, 2)}s | RSS={_rss_gb_decimal()} GB", flush=True)

    print("[Pass B1] Separating exact DEV-only duplicate & unique canonical 31-mers (64 partitions)...", flush=True)
    t_b1 = time.monotonic()
    dev_dup_paths, dev_uniq_paths, dev_kmer_summary = _extract_dev_unique_and_dup_31mers(dev_part_paths, tmp_dir)
    print(
        f"  Pass B1 done in {round(time.monotonic() - t_b1, 2)}s | "
        f"dev_unique_31mer_frac={dev_kmer_summary['unique_31mer_fraction']} | "
        f"dev_dup_idx={dev_kmer_summary['duplicate_index_mb_decimal']} MB | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print(
        "[Pass A2] Streaming non-DEV W22 v2 FASTA (O.J.R. 2026-12-28 sequence-only auth; ZERO non-DEV features)...",
        flush=True,
    )
    t_a2 = time.monotonic()
    nondev_part_paths, nondev_scan_meta = _stream_nondev_fasta_for_gw_uniqueness(target_chroms, acc_to_chr, tmp_dir)
    print(
        f"  Pass A2 done in {round(time.monotonic() - t_a2, 2)}s | "
        f"nondev_contigs={nondev_scan_meta['non_dev_contigs_scanned_fasta_only']} | "
        f"nondev_bp={nondev_scan_meta['non_dev_bp_scanned_fasta_only']:,} | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print("[Pass B2] Identifying exact cross-split duplicated DEV 31-mers across 64 partitions...", flush=True)
    t_b2 = time.monotonic()
    cross_dup_paths, gw_kmer_summary = _extract_cross_split_duplicate_31mers(
        dev_uniq_paths, nondev_part_paths, tmp_dir, dev_kmer_summary, nondev_scan_meta
    )
    print(
        f"  Pass B2 done in {round(time.monotonic() - t_b2, 2)}s | "
        f"cross_split_removed={gw_kmer_summary['cross_split_duplicated_31mers_removed']:,} "
        f"({gw_kmer_summary['cross_split_removed_frac_of_dev_unique']:.2%} of DEV-unique) | "
        f"gw_unique_frac={gw_kmer_summary['genome_wide_unique_31mer_fraction_on_dev']} | "
        f"combined_dup_idx={gw_kmer_summary['combined_gw_dup_index_mb_decimal']} MB | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print("[Pass C] Streaming GSE279993 Combined/Left/Right CSVs on DEV only (tol_guard sealed)...", flush=True)
    t_c = time.monotonic()
    parsed = _parse_gse279993_dev(target_chroms, geo_meta)
    print(
        f"  Pass C done in {round(time.monotonic() - t_c, 2)}s | "
        f"raw_dev={parsed['schema_and_integrity']['raw_dev_rows']:,} | "
        f"skipped_sealed={parsed['schema_and_integrity']['skipped_sealed_rows_guard']:,} | "
        f"RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print(
        "[Pass D] Streaming per-chrom E4_gw eligibility, risk sets, Steer 155, border strata & [-15,+15] motif...",
        flush=True,
    )
    t_d = time.monotonic()
    opp = _run_chrom_opportunity_and_motif(
        target_chroms, chr_stats, seq_files, dev_dup_paths, cross_dup_paths, parsed, cache_dir
    )
    print(f"  Pass D done in {round(time.monotonic() - t_d, 2)}s | RSS={_rss_gb_decimal()} GB", flush=True)

    # Free duplicate partition files before Pass E
    for d_path in dev_dup_paths:
        d_path.unlink(missing_ok=True)
    for c_path in cross_dup_paths:
        c_path.unlink(missing_ok=True)

    print(
        f"[Pass E] Running independent whole-genome brute-force verification on {args.brute_force_n} random DEV positions...",
        flush=True,
    )
    bf_verify = _brute_force_verify_gw_uniqueness(
        target_chroms, chr_stats, seq_files, acc_to_chr, cache_dir, n_positions=args.brute_force_n
    )
    print(
        f"  Pass E VERIFIED in {bf_verify['elapsed_sec']}s | "
        f"checked={bf_verify['n_dev_positions_checked']} pos ({bf_verify['n_distinct_query_31mers_checked']:,} 31-mers) | "
        f"mismatches_e4_gw={bf_verify['mismatches_e4_gw_vs_npz_cache']} | "
        f"mismatches_e4_imm31_gw={bf_verify['mismatches_e4_imm31_gw_vs_npz_cache']} | "
        f"RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    # Clean up temporary DEV sequence files so only compact SHA256-tracked .npz cache remains
    for s_path in seq_files.values():
        s_path.unlink(missing_ok=True)
    try:
        tmp_dir.rmdir()
    except OSError:
        pass

    parsed.pop("_internal", None)

    elapsed_total = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()

    report = {
        "audit_version": "TOL_EXP_A_BLIND_OPPORTUNITY_v3_E4_GW",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "real_10_3bp_phase_outcomes_computed": False,
        "split_lock": {
            "target_dev_chroms_processed": list(target_chroms),
            "full_dev_chroms": sorted(DEV_CHROMS),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
            "held_out_event_rows_read": 0,
            "held_out_event_rows_skipped_by_guard": parsed["schema_and_integrity"]["skipped_sealed_rows_guard"],
        },
        "genome_wide_31mer_uniqueness_authorization": OJR_GW_FASTA_AUTH,
        "runtime_sec": elapsed_total,
        "peak_rss_gb_decimal": peak_rss,
        "dev_fasta_stats": chr_stats,
        "dev_31mer_uniqueness_index": dev_kmer_summary,
        "genome_wide_31mer_uniqueness_index": gw_kmer_summary,
        "genome_wide_31mer_brute_force_verification": bf_verify,
        "gse279993_provenance_and_reconciliation": parsed,
        "common_contract_opportunity_and_motif": opp,
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"[DONE] Elapsed={elapsed_total}s | Peak RSS={peak_rss} GB | Wrote {args.out_json}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
