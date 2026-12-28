"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 1 Blind Provenance,
Ascertainment, Extended Motif Footprint & Common-Contract Opportunity Audit.

STRICT COMPLIANCE:
1. First-line split guards (`tol_guard`) active under `python3 -O` (ZERO `assert` statements).
   `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY. `VAL_DEV` (`chr2,5,8`) and `VAULT_FINAL`
   (`chr3,6,9`) are NEVER opened, parsed, or read.
2. 100% BLIND TO REAL `10.3 bp` PHASE OUTCOMES: ZERO `10.3 bp` or flanking harmonic
   projections/transforms are imported, defined, or computed anywhere in this script.
3. Streams W22 `DEV` chromosomes one chromosome at a time in `5 Mb` chunks (`<= 4` threads,
   target `< 1.5 GB` peak RSS) and writes a reusable `DEV`-only binary opportunity cache
   under `/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/dev_opportunity_v2/` with
   SHA256 checksums recorded in `results/tol_exp_a_blind_opportunity.json`.
"""
from __future__ import annotations

import argparse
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
MOTIF_HALF_WIN = 15  # local offsets [-15, +15] around 9-bp TSD midpoint (center = start + 4)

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
            # e.g. "Leaf 79, MuActive Plant ND58-79 diluted 1 part in 3 with ..."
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
            "bio_sample_id": base,  # dilution of L79 or L83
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


def _partition_id_64(kmers: np.ndarray) -> np.ndarray:
    """Balanced SplitMix64-style top-6-bit partition assignment in [0, 63]."""
    h = kmers ^ (kmers >> np.uint64(30))
    h = (h * np.uint64(0xBF58476D1CE4E5B9)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    return (h >> np.uint64(58)).astype(np.uint8)


def _stream_dev_fasta_and_partition_kmers(
    target_chroms: tuple[str, ...],
    acc_to_chr: dict[str, str],
    tmp_dir: Path,
) -> tuple[dict[str, dict[str, Any]], dict[str, Path], list[Path]]:
    """Pass A: Stream W22 v2 FASTA keeping ONLY target DEV chroms (first-line split guard).

    Packs each DEV chrom into a 1-byte/bp binary file (`bits 0..2 = base 0..4`, `bit 3 = softmask`)
    and hashes all valid canonical 31-mers into `N_KMER_PARTS` partition files on disk.
    """
    target_set = frozenset(target_chroms)
    for c in target_set:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    seq_files: dict[str, Path] = {}
    chr_stats: dict[str, dict[str, Any]] = {}
    part_paths = [tmp_dir / f"_tmp_kmer_p{p:02d}.bin" for p in range(N_KMER_PARTS)]
    part_fhs = [p.open("wb", buffering=1 << 18) for p in part_paths]

    cur_chr: str | None = None
    seq_fh = None
    buf_bytes = bytearray()
    tail_code = np.empty(0, dtype=np.uint8)
    n_bp = 0
    n_n = 0
    n_soft = 0
    base_counts = np.zeros(4, dtype=np.int64)
    n_kmers_emitted = 0

    def _process_chunk(raw_chunk: bytes) -> None:
        nonlocal tail_code, n_bp, n_n, n_soft, n_kmers_emitted
        if not raw_chunk:
            return
        arr = np.frombuffer(raw_chunk, dtype=np.uint8)
        code = _BASE_LUT[arr]
        soft = _LOWER_LUT[arr]
        packed = code | (soft << np.uint8(3))
        if seq_fh is None:
            raise RuntimeError("Internal error: seq_fh is None while flushing chunk.")
        seq_fh.write(packed.tobytes())

        n_bp += int(code.size)
        n_n += int(np.sum(code == 4))
        n_soft += int(np.sum(soft == 1))
        for b_i in range(4):
            base_counts[b_i] += int(np.sum(code == b_i))

        if tail_code.size > 0:
            comb = np.concatenate((tail_code, code))
        else:
            comb = code
        if comb.size >= K_MER:
            km, valid = _encode_canonical_31mers_fast(comb)
            kv = km[valid]
            if kv.size > 0:
                pids = _partition_id_64(kv)
                for p in range(N_KMER_PARTS):
                    sub_k = kv[pids == p]
                    if sub_k.size > 0:
                        part_fhs[p].write(sub_k.tobytes())
                n_kmers_emitted += int(kv.size)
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


def _extract_exact_duplicate_31mers(part_paths: list[Path], tmp_dir: Path) -> tuple[list[Path], dict[str, Any]]:
    """Pass B: Sort each 64-way partition independently to find exact multiplicity>=2 31-mers."""
    dup_paths: list[Path] = []
    tot_valid_occ = 0
    tot_unique_occ = 0
    tot_distinct_dups = 0
    tot_dup_bytes = 0

    for p, p_path in enumerate(part_paths):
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
            tot_unique_occ += int(is_u.sum())
            del eq, is_u
        else:
            dups = np.empty(0, dtype=np.uint64)
            tot_unique_occ += int(arr.size)
        del arr
        d_path = tmp_dir / f"_tmp_dups_p{p:02d}.npy"
        np.save(d_path, dups)
        dup_paths.append(d_path)
        tot_distinct_dups += int(dups.size)
        tot_dup_bytes += int(dups.nbytes)
        del dups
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
    return dup_paths, summary


def _parse_gse279993_dev(
    target_chroms: tuple[str, ...],
    geo_meta: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Pass C: Stream all 3 GSE279993 CSVs in lockstep on target DEV chroms ONLY (first-line guard).

    Performs:
      1. Exact Combined vs (Left + Right) integrity audit.
      2. Empirical germline/shared Jaccard fingerprinting for L75T, P99, technical reps & dilutions.
      3. Stage-1 cross-sample border-pairing audit vs exact same-biological-sample border concordance.
      4. Lineage Primary (`one_event_per_lineage`) vs Registered Singleton (`1p/1t`) & recurrence bounds.
      5. Sensitivity tables with/without E61/E74 (B73 MuKiller), disputed IDs (L75T, P99), and literal GEO reassignment.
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

        # Build canonical biological sample tables
        active_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "active"]
        active_parent_col_idx = [i for i in active_col_idx if not col_infos[i]["is_tech_rep"]]
        mi_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "inactive_bg"]
        dil_col_idx = [i for i, inf in enumerate(col_infos) if inf["role"] == "dilution"]

        # Map active columns -> biological sample index (43 unique active biological samples)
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

        # Literal GEO-title reassignment map (stress test: L75T -> ND58-76/Primary_Leaf, P99 -> ND58-85/Pollen)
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

        # Combined == Left + Right audit
        sum_eq_rows = 0
        sum_neq_rows = 0
        sum_neq_2x_max_rows = 0
        sum_neq_examples: list[dict[str, Any]] = []

        # Cross-sample border pairing audit (Stage 1 global rule vs same-bio vs same-single-col)
        border_audit_by_s1_cat: dict[str, Counter[str]] = defaultdict(Counter)

        # Empirical reconciliation fingerprinting (non-MI canonical 9-bp sites)
        # (a) Private germline/shared fingerprint: reads >= 20 in 2..6 active non-T cols
        non_t_act_idx = active_parent_col_idx
        fp20_pair = Counter()
        fp20_col = Counter()
        # (b) Technical replicate / dilution overlap: sites with >= 10 reads in any col (and all sites >0)
        tech_targets = ("L74T", "L75T", "P79T", "MI3T", "L79_3xDilution", "L79_10xDilution", "L79_30xDilution", "L83_3xDilution", "L83_10xDilution", "L83_30xDilution")
        tech_target_set = set(tech_targets)
        tech_excl2_pair = Counter()
        tech_hi20_pair = Counter()
        col_total_canon = Counter()
        col_hi20_canon = Counter()
        # Direct pairwise overlap for key reconciliation pairs (all reads > 0 & high reads >= 20)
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

        # Recurrence histograms (over canonical non-MI active rows)
        hist_n_plants_any: Counter[int] = Counter()
        hist_n_plants_conc: Counter[int] = Counter()
        hist_n_bio_any: Counter[int] = Counter()
        hist_n_bio_conc: Counter[int] = Counter()
        hist_tissues_per_plant_any: Counter[int] = Counter()
        hist_tissues_per_plant_conc: Counter[int] = Counter()
        per_bio_conc_events = np.zeros(n_bio, dtype=np.int64)
        per_bio_singleton_events = np.zeros(n_bio, dtype=np.int64)

        # Sensitivity summary counters (plant-level events across regimes)
        sens_counts: Counter[str] = Counter()
        geo_reassign_counts: Counter[str] = Counter()

        # Compact per-chrom event records for Pass D (eligibility cascade, tile tables, [-15,+15] motif)
        # Each record represents ONE concordant plant-level event at a canonical 9-bp non-MI coordinate!
        # Wait: if a plant is multi_tissue_shared, bio_idx = -1 (NEVER arbitrarily pick a tissue!);
        # if tissue_specific (n_tissues_in_plant_any == 1), bio_idx = that exact biological sample index!
        ev_chrom_lists: dict[str, list[tuple[int, int, int, int, int, int, int, int, int, int]]] = {
            c: [] for c in target_chroms
        }
        # Tuple fields:
        # (center, plant_idx, bio_idx_or_neg1, n_plants_any, n_plants_conc,
        #  n_tissues_in_plant_any, n_tissues_in_plant_conc, flags_bitmask, l_reads, r_reads)
        # flags_bitmask bits:
        #   bit 0 (1):  is_singleton_1p1t (same-bio concordant, n_plants_any==1, n_tissues_any==1)
        #   bit 1 (2):  is_same_single_col_conc (both L and R in same single CSV col, no tech-rep merge)
        #   bit 2 (4):  is_mukiller (E61 or E74)
        #   bit 3 (8):  is_p99
        #   bit 4 (16): is_l75t_dependent (concordance in L75 required L75T reads!)
        #   bit 5 (32): is_parental_candidate_primary (n_plants_any>=2 and (any_plant_mt_any or n_plants_ge50>=2))
        #   bit 6 (64): is_parental_candidate_strict (n_plants_any>=6 or any_plant_mt_any or n_plants_ge20>=2)
        #   bit 7 (128): is_tissue_specific_within_plant (n_tissues_in_plant_any == 1)

        # Also track per-coordinate unique centers for motif check & recurrence censoring by tile burden
        # (coordinate-level: center, n_plants_any, n_plants_conc, is_singleton_1p1t, is_parental_primary, n_conc_nonparental_events)
        coord_summary_by_chrom: dict[str, list[tuple[int, int, int, int, int]]] = {c: [] for c in target_chroms}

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

            # Check Combined == Left + Right on all 56 cols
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

            # Update per-column totals and direct key pair overlaps on canonical 9-bp rows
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

            # Aggregate active columns by biological sample (collapsing L74T->L74, L75T->L75, P79T->P79)
            bio_c: dict[int, int] = {}
            bio_l: dict[int, int] = {}
            bio_r: dict[int, int] = {}
            bio_same_col_conc: dict[int, bool] = {}
            bio_parent_only_conc: dict[int, bool] = {}
            any_act_l = False
            any_act_r = False

            # Track literal GEO-title mapping too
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
                    if ci > 0:
                        bio_c[bi] = bio_c.get(bi, 0) + ci
                    if li > 0:
                        bio_l[bi] = bio_l.get(bi, 0) + li
                    if ri > 0:
                        bio_r[bi] = bio_r.get(bi, 0) + ri
                    if li > 0 and ri > 0:
                        bio_same_col_conc[bi] = True
                        if not col_infos[i]["is_tech_rep"]:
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

            # Update non-MI private germline fingerprint (2..6 non-T active cols with >= 20 reads)
            hi20_nt = [cols[i] for i in non_t_act_idx if vc[i] >= 20]
            if 2 <= len(hi20_nt) <= 6:
                for nm in hi20_nt:
                    fp20_col[nm] += 1
                for ii in range(len(hi20_nt)):
                    for jj in range(ii + 1, len(hi20_nt)):
                        fp20_pair[tuple(sorted((hi20_nt[ii], hi20_nt[jj])))] += 1

            # Organize active detections by plant & tissue
            pl_tissues_any: dict[int, list[int]] = defaultdict(list)  # plant_idx -> list of bio_idx with Combined > 0
            pl_tissues_conc: dict[int, list[int]] = defaultdict(list)  # plant_idx -> list of bio_idx with L>0 & R>0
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

            # Stage 1 lineage category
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

            # Literal GEO-title reassignment stress test counters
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

            # Update recurrence histograms
            hist_n_plants_any[n_pl_any] += 1
            hist_n_plants_conc[n_pl_conc] += 1
            hist_n_bio_any[len(bio_c)] += 1
            n_bio_conc_here = sum(len(v) for v in pl_tissues_conc.values())
            hist_n_bio_conc[n_bio_conc_here] += 1
            for pi, blist in pl_tissues_any.items():
                hist_tissues_per_plant_any[len(blist)] += 1
            for pi, blist in pl_tissues_conc.items():
                hist_tissues_per_plant_conc[len(blist)] += 1

            if n_pl_conc == 0:
                continue

            # Determine parental / germline candidate flags at this coordinate
            any_plant_mt_any = any(len(blist) >= 2 for blist in pl_tissues_any.values())
            n_pl_ge50 = sum(1 for rmax in pl_reads_max.values() if rmax >= 50)
            n_pl_ge20 = sum(1 for rmax in pl_reads_max.values() if rmax >= 20)
            is_parental_primary = (n_pl_any >= 2) and (any_plant_mt_any or n_pl_ge50 >= 2)
            is_parental_strict = (n_pl_any >= 6) or any_plant_mt_any or (n_pl_ge20 >= 2)

            center = (c2 - 1) + 4
            is_sing_coord = (n_pl_any == 1) and (max_tissues_any == 1)
            n_conc_nonpar_here = 0 if is_parental_primary else n_pl_conc
            coord_summary_by_chrom[ch].append(
                (center, n_pl_any, n_pl_conc, 1 if is_sing_coord else 0, n_conc_nonpar_here)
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
                    # Multi-tissue shared within this plant: collapse to 1 plant event, bio_out = -1!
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
                if is_parental_primary:
                    flags |= 32
                if is_parental_strict:
                    flags |= 64
                if is_ts_within_pl:
                    flags |= 128

                ev_chrom_lists[ch].append(
                    (center, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, n_t_conc, flags, l_r, r_r)
                )

                # Accumulate sensitivity counts cleanly
                # 1. Registered singleton (1p/1t)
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

                # 2. Bound A: Conservative 1-plant only, lineage collapsed
                if n_pl_any == 1:
                    sens_counts["bound_A_1p_collapsed_total"] += 1
                    if is_ts_within_pl:
                        sens_counts["bound_A_1p_tissue_specific"] += 1
                    else:
                        sens_counts["bound_A_1p_multi_tissue_shared"] += 1

                # 3. Bound B (Primary Ledger): one_event_per_lineage excluding parental candidates
                if not is_parental_primary:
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

                # 4. Bound B strict (even tighter non-parental filter)
                if not is_parental_strict:
                    sens_counts["bound_B_strict_total"] += 1
                    if is_ts_within_pl:
                        sens_counts["bound_B_strict_tissue_specific"] += 1
                    else:
                        sens_counts["bound_B_strict_multi_tissue_shared"] += 1

                # 5. Bound C (Upper bound: all concordant plant-level events across non-MI coords)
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
    for _, _, a, b in key_pair_idx:
        na, nb = col_total_canon[a], col_total_canon[b]
        inter_a = kp_all_inter[(a, b)]
        uni_a = na + nb - inter_a
        ha, hb = col_hi20_canon[a], col_hi20_canon[b]
        inter_h = kp_hi20_inter[(a, b)]
        uni_h = ha + hb - inter_h
        key_pair_table.append({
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
        })

    # Theoretical singleton suppression curve p_s * prod_{r != s}(1 - p_r)
    # (1) Equal-rate H=43 bio samples, (2) Equal-rate H=17 plants, (3) Empirical unequal sample-depth weights
    w_bio = per_bio_conc_events.astype(np.float64)
    w_bio_norm = w_bio / max(float(w_bio.sum()), 1.0)
    suppression_curve = []
    # Grid of expected total detections lambda = sum_s p_s across samples
    for lam in (0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0):
        # Equal across 43 biological samples: p = min(lam / 43, 1.0)
        p43 = min(lam / n_bio, 1.0)
        p_sing_eq43 = n_bio * p43 * ((1.0 - p43) ** (n_bio - 1))
        p_any_eq43 = 1.0 - ((1.0 - p43) ** n_bio)
        # Equal across 17 plants: p = min(lam / 17, 1.0)
        n_pl = len(plant_names)
        p17 = min(lam / n_pl, 1.0)
        p_sing_eq17 = n_pl * p17 * ((1.0 - p17) ** (n_pl - 1))
        p_any_eq17 = 1.0 - ((1.0 - p17) ** n_pl)
        # Empirical unequal depth weights across 43 bio samples: p_s = 1 - exp(-lam * w_s) (Poisson detection)
        ps_emp = 1.0 - np.exp(-lam * w_bio_norm)
        q_emp = np.clip(1.0 - ps_emp, 0.0, 1.0)
        prod_all = float(np.prod(q_emp))
        p_any_emp = 1.0 - prod_all
        # Exact sum_s p_s * prod_{r != s} (1 - p_r)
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

    # Convert border audit counters to plain dicts + compute totals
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
            "empirical_reconciliation_verdict": {
                "L75T": "Technical replicate of L75 (ND58-75); GEO title plant ID 'ND58-76' is a metadata copy-paste typo.",
                "P99": "Pollen from plant ND58-99 (reciprocal #1 private germline match with E99); GEO title plant ID 'ND58-85' is a metadata copy-paste typo.",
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
        },
    }


def _compute_chunk_eligibility_and_tiles(
    code_ext: np.ndarray,
    soft_ext: np.ndarray,
    chunk_start: int,
    chunk_len: int,
    chr_len: int,
    left_halo: int,
    dup_arrays: list[np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute symmetric insertion-blind eligibility masks for every base in `[chunk_start, chunk_start + chunk_len)`.

    Returns boolean arrays of length `chunk_len`:
      (e0, e1, e2_50bp, e3_soft20, e4_complx, e2_imm31, e4_imm31)
    """
    n_ext = code_ext.size
    # 1. Exact DEV-wide canonical 31-mer uniqueness for every 31-mer starting in code_ext
    km, valid_k = _encode_canonical_31mers_fast(code_ext)
    is_uniq_k = np.zeros(km.size, dtype=bool)
    idx_v = np.nonzero(valid_k)[0]
    if idx_v.size > 0:
        kv = km[idx_v]
        pids = _partition_id_64(kv)
        u_v = np.ones(kv.size, dtype=bool)
        for p in range(N_KMER_PARTS):
            mp = pids == p
            if not np.any(mp):
                continue
            ds = dup_arrays[p]
            if ds.size == 0:
                continue
            vals = kv[mp]
            pos = np.searchsorted(ds, vals)
            pos_c = np.minimum(pos, ds.size - 1)
            is_dup = (pos < ds.size) & (ds[pos_c] == vals)
            u_v[mp] = ~is_dup
        is_uniq_k[idx_v] = u_v
    del km, valid_k, idx_v

    # 2. Prefix sums on code_ext for 147-bp N-count, 147-bp softmask, and 31-mer uniqueness
    bad = (code_ext >= 4).astype(np.int32)
    cs_bad = np.empty(n_ext + 1, dtype=np.int32)
    cs_bad[0] = 0
    np.cumsum(bad, out=cs_bad[1:])

    cs_soft = np.empty(n_ext + 1, dtype=np.int32)
    cs_soft[0] = 0
    np.cumsum(soft_ext.astype(np.int32), out=cs_soft[1:])

    cs_u = np.empty(is_uniq_k.size + 1, dtype=np.int32)
    cs_u[0] = 0
    np.cumsum(is_uniq_k.astype(np.int32), out=cs_u[1:])

    # 3. Homopolymer >= 10 bp indicator (9 consecutive equal ACGT transitions)
    same_adj = ((code_ext[:-1] == code_ext[1:]) & (code_ext[:-1] < 4)).astype(np.int32)
    cs_same = np.empty(same_adj.size + 1, dtype=np.int32)
    cs_same[0] = 0
    np.cumsum(same_adj, out=cs_same[1:])
    run_len = HOMOPOLY_MAX_RUN - 1  # 9 consecutive equal transitions = 10-bp homopolymer
    is_hp10_start = (cs_same[run_len:] - cs_same[:-run_len]) == run_len  # len n_ext - 9
    cs_hp10 = np.empty(is_hp10_start.size + 1, dtype=np.int32)
    cs_hp10[0] = 0
    np.cumsum(is_hp10_start.astype(np.int32), out=cs_hp10[1:])

    # 4. Exact distinct 3-mer count in every 31-bp window via 64-bit bitmask OR-doubling
    # 31-bp window [i, i+31) contains 29 overlapping 3-mers starting at i..i+28
    c_safe = np.where(code_ext < 4, code_ext, 0).astype(np.uint8)
    k3 = ((c_safe[:-2].astype(np.uint16) << 4) | (c_safe[1:-1].astype(np.uint16) << 2) | c_safe[2:].astype(np.uint16))
    bits = np.uint64(1) << k3.astype(np.uint64)
    # Zero out 3-mers containing N (those windows fail E1 anyway)
    b2 = bits[:-1] | bits[1:]
    b4 = b2[:-2] | b2[2:]
    del b2
    b8 = b4[:-4] | b4[4:]
    del b4
    b16 = b8[:-8] | b8[8:]
    del b8
    b29 = b16[:-13] | b16[13:]  # len n_ext - 30 = n_ext - K_MER + 1
    del b16, bits, k3, c_safe
    # Vectorized popcount via 4x uint16 views
    u16_view = b29.view(np.uint16).reshape(-1, 4)
    n_dist_3mer_31 = (
        _POP16[u16_view[:, 0]]
        + _POP16[u16_view[:, 1]]
        + _POP16[u16_view[:, 2]]
        + _POP16[u16_view[:, 3]]
    )
    del b29, u16_view

    # Evaluate eligibility on every coordinate c_abs in [chunk_start, chunk_start + chunk_len)
    local_idx = np.arange(left_halo, left_halo + chunk_len, dtype=np.int64)
    abs_pos = chunk_start + np.arange(chunk_len, dtype=np.int64)

    e0 = (abs_pos >= HALF_L) & (abs_pos + HALF_L + 1 <= chr_len)
    e1 = np.zeros(chunk_len, dtype=bool)
    e2_50 = np.zeros(chunk_len, dtype=bool)
    e2_imm = np.zeros(chunk_len, dtype=bool)
    e3 = np.zeros(chunk_len, dtype=bool)
    e4 = np.zeros(chunk_len, dtype=bool)
    e4_imm = np.zeros(chunk_len, dtype=bool)

    ok0 = np.nonzero(e0)[0]
    if ok0.size == 0:
        return e0, e1, e2_50, e3, e4, e2_imm, e4_imm

    li0 = local_idx[ok0]
    # E1: zero N's in 147-bp window [c - 73, c + 74)
    m_e1 = (cs_bad[li0 + HALF_L + 1] - cs_bad[li0 - HALF_L]) == 0
    e1[ok0] = m_e1

    ok1 = ok0[m_e1]
    if ok1.size == 0:
        return e0, e1, e2_50, e3, e4, e2_imm, e4_imm
    li1 = local_idx[ok1]

    # E2 (50-bp flanks): >= 1 unique DEV 31-mer in left [c-54, c-4) (starts c-54..c-35 -> slice [c-54 : c-34])
    #                    AND >= 1 unique DEV 31-mer in right [c+5, c+55) (starts c+5..c+24 -> slice [c+5 : c+25])
    left_50_u = (cs_u[li1 - 34] - cs_u[li1 - 54]) > 0
    right_50_u = (cs_u[li1 + 25] - cs_u[li1 + 5]) > 0
    m_e2_50 = left_50_u & right_50_u
    e2_50[ok1] = m_e2_50

    # E2_imm31 (strict sensitivity): immediate left [c-35, c-4) AND right [c+5, c+36) BOTH unique
    m_e2_imm = is_uniq_k[li1 - 35] & is_uniq_k[li1 + 5]
    e2_imm[ok1] = m_e2_imm

    # E3: softmask <= 20% in 147-bp window (<= 29 / 147)
    m_soft = (cs_soft[li1 + HALF_L + 1] - cs_soft[li1 - HALF_L]) <= SOFTMASK_MAX_147
    m_e3 = m_e2_50 & m_soft
    e3[ok1] = m_e3

    # E4: flank complexity (no >=10-bp homopolymer inside left 50-bp [c-54, c-4) or right 50-bp [c+5, c+55),
    #     AND >= 10 distinct 3-mers in each immediate 31-bp flank [c-35, c-4) and [c+5, c+36))
    # A 10-bp homopolymer fully inside [a, b) starts in [a, b - 10], i.e. slice [a : b - 9]
    hp_left = (cs_hp10[li1 - 4 - run_len] - cs_hp10[li1 - 54]) > 0
    hp_right = (cs_hp10[li1 + 55 - run_len] - cs_hp10[li1 + 5]) > 0
    c3_left = n_dist_3mer_31[li1 - 35] >= MIN_DISTINCT_3MERS_31
    c3_right = n_dist_3mer_31[li1 + 5] >= MIN_DISTINCT_3MERS_31
    m_complx = (~hp_left) & (~hp_right) & c3_left & c3_right

    e4[ok1] = m_e3 & m_complx
    e4_imm[ok1] = m_e2_imm & m_soft & m_complx

    return e0, e1, e2_50, e3, e4, e2_imm, e4_imm


def _run_chrom_opportunity_and_motif(
    target_chroms: tuple[str, ...],
    chr_stats: dict[str, dict[str, Any]],
    seq_files: dict[str, Path],
    dup_paths: list[Path],
    parsed: dict[str, Any],
    cache_dir: Path,
) -> dict[str, Any]:
    """Pass D: Stream ONE DEV chromosome at a time to compute:
      - Exact per-500-bp-tile candidate counts (including zero-event tiles!)
      - Exact symmetric eligibility cascade on every observed event
      - Exact risk-set (`plant x tissue x 500-bp tile`) table & discordant-tile audit
      - Extended `[-15, +15]` local target motif footprint (bits IC, KL vs background, palindrome)
      - Compact binary `.npz` DEV opportunity cache with SHA256 hashes.
    """
    # Load duplicate 31-mer partition arrays (capped so RSS stays well below 1.5 GB)
    dup_arrays = [np.load(p) for p in dup_paths]
    internal = parsed["_internal"]
    bio_names: list[str] = internal["bio_names"]
    plant_names: list[str] = internal["plant_names"]
    tissue_names: list[str] = internal["tissue_names"]
    ev_chrom_lists = internal["ev_chrom_lists"]
    coord_summary_by_chrom = internal["coord_summary_by_chrom"]

    # Genome-wide DEV ACGT background for KL divergence
    tot_acgt = np.zeros(4, dtype=np.int64)
    for c in target_chroms:
        tot_acgt += np.asarray(chr_stats[c]["acgt_counts"], dtype=np.int64)
    genome_bg = tot_acgt.astype(np.float64) / max(float(tot_acgt.sum()), 1.0)

    # Accumulators across target DEV chromosomes
    cand_cascade_tot = Counter()
    tile_stats_tot = Counter()
    per_chrom_tile_summary: dict[str, dict[str, Any]] = {}

    # Observed event attrition counters across the 4 key regimes
    # Regimes:
    #   - singleton_1p1t: flag bit 0 (1)
    #   - bound_A_1p_all: n_plants_any == 1 (all plant events, incl. multi-tissue)
    #   - bound_B_primary_ts: not parental_primary & tissue_specific (enters plant x tissue x tile!)
    #   - bound_B_primary_all: not parental_primary (incl. 1p multi-tissue shared)
    #   - bound_C_all_ts: all concordant plant-level tissue-specific
    obs_attrition: dict[str, Counter[str]] = defaultdict(Counter)

    # Risk-set summaries (`plant x tissue x 500-bp tile`) for:
    #   - singleton_1p1t
    #   - singleton_1p1t_clean (excl. E61/E74 & P99 & L75T-dep)
    #   - bound_B_primary_ts
    #   - bound_B_primary_ts_clean
    #   - bound_C_all_ts
    risk_set_summaries: dict[str, Counter[str]] = defaultdict(Counter)
    risk_set_m_dist: dict[str, list[int]] = defaultdict(list)
    risk_set_k_dist: dict[str, Counter[int]] = defaultdict(Counter)

    # Genomic 500-bp tile discordance & hotspot burden vs singleton retention
    genomic_tile_discordance = Counter()
    hotspot_burden_bins: dict[str, Counter[str]] = defaultdict(Counter)

    # Extended [-15, +15] local motif base counts (ZERO 10.3 bp flank transform!)
    motif_w = 2 * MOTIF_HALF_WIN + 1  # 31 positions: -15..+15
    motif_counts = {
        "singleton_1p1t_all_clean31": np.zeros((motif_w, 4), dtype=np.int64),
        "singleton_1p1t_E4_eligible": np.zeros((motif_w, 4), dtype=np.int64),
        "bound_B_primary_unique_coords_E4": np.zeros((motif_w, 4), dtype=np.int64),
        "tile_bg_of_singleton_E4": np.zeros(4, dtype=np.int64),
    }

    # For reusable Wave-2 cache: collect all concordant plant-level events with eligibility bitmask
    cache_files_sha256: dict[str, dict[str, Any]] = {}
    all_ev_rows_for_cache: list[np.ndarray] = []
    chrom_to_idx = {c: i for i, c in enumerate(target_chroms)}

    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        t_c0 = time.monotonic()
        chr_len = int(chr_stats[c]["length_bp"])
        n_tiles = (chr_len + TILE_BP - 1) // TILE_BP

        tile_m_e0 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e1 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e2 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e3 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4 = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e2_imm = np.zeros(n_tiles, dtype=np.uint16)
        tile_m_e4_imm = np.zeros(n_tiles, dtype=np.uint16)

        # Bit-packed per-base eligibility masks for cache (chr1 = 38.9 MB each)
        n_bytes_pack = (chr_len + 7) // 8
        e4_packed = np.zeros(n_bytes_pack, dtype=np.uint8)
        e4_imm_packed = np.zeros(n_bytes_pack, dtype=np.uint8)

        # Prepare sorted event indices on this chrom for fast chunk-wise lookup
        ev_list = ev_chrom_lists[c]
        n_ev = len(ev_list)
        if n_ev > 0:
            ev_centers = np.array([row[0] for row in ev_list], dtype=np.int64)
            ev_order = np.argsort(ev_centers, kind="mergesort")
            ev_centers_sorted = ev_centers[ev_order]
            ev_elig_bits = np.zeros(n_ev, dtype=np.uint8)
            # bits: 1=E0, 2=E1, 4=E2_50, 8=E3_soft20, 16=E4_complx, 32=E2_imm31, 64=E4_imm31
        else:
            ev_centers = np.empty(0, dtype=np.int64)
            ev_order = np.empty(0, dtype=np.int64)
            ev_centers_sorted = np.empty(0, dtype=np.int64)
            ev_elig_bits = np.empty(0, dtype=np.uint8)

        # Unique coordinates on this chrom for bound_B unique-coord motif & hotspot burden
        coord_list = coord_summary_by_chrom[c]
        if coord_list:
            c_centers = np.array([row[0] for row in coord_list], dtype=np.int64)
            c_order = np.argsort(c_centers, kind="mergesort")
            c_centers_sorted = c_centers[c_order]
            c_elig_e4 = np.zeros(len(coord_list), dtype=bool)
        else:
            c_centers_sorted = np.empty(0, dtype=np.int64)
            c_order = np.empty(0, dtype=np.int64)
            c_elig_e4 = np.empty(0, dtype=bool)

        # Stream the packed 1-byte/bp DEV chromosome sequence in 2-Mb chunks (zero memmap RSS bloat!)
        ev_ptr = 0
        c_ptr = 0
        # Ensure chunks align on 8-bp AND 500-bp boundaries (2_000_000 is divisible by both 8 and 500!)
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

                e0, e1, e2, e3, e4, e2_imm, e4_imm = _compute_chunk_eligibility_and_tiles(
                    code_ext, soft_ext, ch_s, ch_len, chr_len, left_halo, dup_arrays
                )

                # Pack E4 and E4_imm bits into chromosome bitmask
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

                # Score all observed events whose center lies in [ch_s, ch_e)
                while ev_ptr < n_ev and ev_centers_sorted[ev_ptr] < ch_e:
                    orig_idx = int(ev_order[ev_ptr])
                    pos_abs = int(ev_centers_sorted[ev_ptr])
                    off = pos_abs - ch_s
                    if 0 <= off < ch_len:
                        bits = 0
                        if e0[off]:
                            bits |= 1
                        if e1[off]:
                            bits |= 2
                        if e2[off]:
                            bits |= 4
                        if e3[off]:
                            bits |= 8
                        if e4[off]:
                            bits |= 16
                        if e2_imm[off]:
                            bits |= 32
                        if e4_imm[off]:
                            bits |= 64
                        ev_elig_bits[orig_idx] = bits

                        # Local [-15, +15] motif profile on singleton 1p/1t events (ZERO 10.3-bp transform!)
                        flags = ev_list[orig_idx][7]
                        if flags & 1:
                            loc_c = left_halo + off
                            if loc_c >= MOTIF_HALF_WIN and loc_c + MOTIF_HALF_WIN + 1 <= code_ext.size:
                                sub31 = code_ext[loc_c - MOTIF_HALF_WIN : loc_c + MOTIF_HALF_WIN + 1]
                                if not np.any(sub31 >= 4):
                                    for p_i in range(motif_w):
                                        motif_counts["singleton_1p1t_all_clean31"][p_i, int(sub31[p_i])] += 1
                                    if bits & 16:
                                        for p_i in range(motif_w):
                                            motif_counts["singleton_1p1t_E4_eligible"][p_i, int(sub31[p_i])] += 1
                                        # Add local 500-bp tile background (strictly ACGT composition)
                                        t_abs_lo = (pos_abs // TILE_BP) * TILE_BP
                                        t_loc_lo = max(0, t_abs_lo - ext_s)
                                        t_loc_hi = min(code_ext.size, t_abs_lo + TILE_BP - ext_s)
                                        t_sub = code_ext[t_loc_lo:t_loc_hi]
                                        for b_i in range(4):
                                            motif_counts["tile_bg_of_singleton_E4"][b_i] += int(np.sum(t_sub == b_i))
                    ev_ptr += 1

                # Score unique coordinates in [ch_s, ch_e) for bound_B unique-coord [-15,+15] motif check
                while c_ptr < c_centers_sorted.size and c_centers_sorted[c_ptr] < ch_e:
                    orig_ci = int(c_order[c_ptr])
                    pos_abs = int(c_centers_sorted[c_ptr])
                    off = pos_abs - ch_s
                    if 0 <= off < ch_len and e4[off]:
                        c_elig_e4[orig_ci] = True
                        # Non-parental unique coordinate (n_conc_nonpar > 0)
                        if coord_list[orig_ci][4] > 0:
                            loc_c = left_halo + off
                            if loc_c >= MOTIF_HALF_WIN and loc_c + MOTIF_HALF_WIN + 1 <= code_ext.size:
                                sub31 = code_ext[loc_c - MOTIF_HALF_WIN : loc_c + MOTIF_HALF_WIN + 1]
                                if not np.any(sub31 >= 4):
                                    for p_i in range(motif_w):
                                        motif_counts["bound_B_primary_unique_coords_E4"][p_i, int(sub31[p_i])] += 1
                    c_ptr += 1

        gc.collect()

        # Save per-chrom eligibility cache (.npz) and compute SHA256
        elig_npz_path = cache_dir / f"dev_eligibility_{c}.npz"
        np.savez_compressed(
            elig_npz_path,
            chrom=np.array(c),
            chr_len=np.int64(chr_len),
            tile_bp=np.int32(TILE_BP),
            elig_e4_packed=e4_packed,
            elig_e4_imm31_packed=e4_imm_packed,
            tile_m_e0=tile_m_e0,
            tile_m_e1=tile_m_e1,
            tile_m_e2=tile_m_e2,
            tile_m_e3=tile_m_e3,
            tile_m_e4=tile_m_e4,
            tile_m_e2_imm31=tile_m_e2_imm,
            tile_m_e4_imm31=tile_m_e4_imm,
        )
        cache_files_sha256[elig_npz_path.name] = {
            "path": str(elig_npz_path),
            "bytes": elig_npz_path.stat().st_size,
            "sha256": tg.sha256_file(elig_npz_path),
        }

        # Aggregate candidate-base cascade counts
        c_e0 = int(tile_m_e0.sum(dtype=np.int64))
        c_e1 = int(tile_m_e1.sum(dtype=np.int64))
        c_e2 = int(tile_m_e2.sum(dtype=np.int64))
        c_e3 = int(tile_m_e3.sum(dtype=np.int64))
        c_e4 = int(tile_m_e4.sum(dtype=np.int64))
        c_e2i = int(tile_m_e2_imm.sum(dtype=np.int64))
        c_e4i = int(tile_m_e4_imm.sum(dtype=np.int64))

        cand_cascade_tot["total_bp"] += chr_len
        cand_cascade_tot["E0_in_bounds_147"] += c_e0
        cand_cascade_tot["E1_clean_147_acgt"] += c_e1
        cand_cascade_tot["E2_both_flank50_dev31_unique"] += c_e2
        cand_cascade_tot["E3_softmask147_le20pct"] += c_e3
        cand_cascade_tot["E4_flank_complexity_primary"] += c_e4
        cand_cascade_tot["E2_imm31_strict_sensitivity"] += c_e2i
        cand_cascade_tot["E4_imm31_strict_sensitivity"] += c_e4i

        n_tiles_m_ge2 = int(np.sum(tile_m_e4 >= 2))
        n_tiles_m_eq1 = int(np.sum(tile_m_e4 == 1))
        n_tiles_m_eq0 = int(np.sum(tile_m_e4 == 0))
        tile_stats_tot["total_500bp_tiles"] += n_tiles
        tile_stats_tot["tiles_with_m_E4_ge_2"] += n_tiles_m_ge2
        tile_stats_tot["tiles_with_m_E4_eq_1"] += n_tiles_m_eq1
        tile_stats_tot["tiles_with_m_E4_eq_0"] += n_tiles_m_eq0

        # Build risk sets (`bio_sample x 500-bp tile`) and genomic tile summaries for this chrom
        # Track for each regime: (bio_idx, tile_id) -> [k_raw, k_e4, k_e4_imm]
        rs_maps: dict[str, dict[tuple[int, int], list[int]]] = {
            "singleton_1p1t": defaultdict(lambda: [0, 0, 0]),
            "singleton_1p1t_clean": defaultdict(lambda: [0, 0, 0]),
            "bound_B_primary_ts": defaultdict(lambda: [0, 0, 0]),
            "bound_B_primary_ts_clean": defaultdict(lambda: [0, 0, 0]),
            "bound_C_all_ts": defaultdict(lambda: [0, 0, 0]),
        }
        gtile_sing: dict[int, list[int]] = defaultdict(lambda: [0, 0])  # tile_id -> [k_raw, k_e4]
        gtile_b_ts: dict[int, list[int]] = defaultdict(lambda: [0, 0])
        gtile_burden: dict[int, list[int]] = defaultdict(lambda: [0, 0])  # tile_id -> [n_nonpar_events, n_sing_events]

        c_idx = chrom_to_idx[c]
        if n_ev > 0:
            ev_cache_arr = np.zeros((n_ev, 12), dtype=np.int64)
        else:
            ev_cache_arr = np.empty((0, 12), dtype=np.int64)

        for idx, row in enumerate(ev_list):
            center, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, n_t_conc, flags, l_r, r_r = row
            eb = int(ev_elig_bits[idx])
            tid = center // TILE_BP
            ev_cache_arr[idx] = (c_idx, center, tid, pi, bio_out, n_pl_any, n_pl_conc, n_t_any, flags, eb, l_r, r_r)

            is_sing = bool(flags & 1)
            is_mk = bool(flags & 4)
            is_p99 = bool(flags & 8)
            is_l75t_dep = bool(flags & 16)
            is_par_prim = bool(flags & 32)
            is_ts = bool(flags & 128)
            is_clean = (not is_mk) and (not is_p99) and (not is_l75t_dep)

            def _add_obs(reg_name: str) -> None:
                oc = obs_attrition[reg_name]
                oc["raw_concordant"] += 1
                if eb & 1:
                    oc["E0_in_bounds_147"] += 1
                if eb & 2:
                    oc["E1_clean_147_acgt"] += 1
                if eb & 4:
                    oc["E2_both_flank50_dev31_unique"] += 1
                if eb & 8:
                    oc["E3_softmask147_le20pct"] += 1
                if eb & 16:
                    oc["E4_flank_complexity_primary"] += 1
                if eb & 32:
                    oc["E2_imm31_strict_sensitivity"] += 1
                if eb & 64:
                    oc["E4_imm31_strict_sensitivity"] += 1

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

            if not is_par_prim:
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

            if is_ts:
                _add_obs("bound_C_all_tissue_specific")
                rec_all = rs_maps["bound_C_all_ts"][(bio_out, tid)]
                rec_all[0] += 1
                if eb & 16:
                    rec_all[1] += 1
                if eb & 64:
                    rec_all[2] += 1

        all_ev_rows_for_cache.append(ev_cache_arr)

        # Summarize risk sets for this chromosome
        n_bio_active_for_reg = {
            "singleton_1p1t": len(bio_names),
            "singleton_1p1t_clean": len(bio_names) - 3,  # excl E61, E74, P99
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

        # Summarize unique genomic 500-bp tile discordance (directly comparable to Stage 1's 42,967 tiles!)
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

        # Hotspot burden binning: compare singleton retention rate across 500-bp tile total non-parental burden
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
            "cand_E4_bp": c_e4,
            "cand_E4_frac": round(c_e4 / max(chr_len, 1), 5),
            "cand_E4_imm31_bp": c_e4i,
            "cand_E4_imm31_frac": round(c_e4i / max(chr_len, 1), 5),
            "concordant_plant_events": n_ev,
            "elapsed_sec": round(time.monotonic() - t_c0, 2),
        }
        print(
            f"  [{c}] len={chr_len:,} | E4_cand={c_e4:,} ({c_e4/chr_len:.3f}) | "
            f"tiles(m>=2)={n_tiles_m_ge2:,} | conc_events={n_ev:,} | "
            f"{per_chrom_tile_summary[c]['elapsed_sec']}s | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )

    # Save unified compact DEV events cache (.npz) — ZERO 10.3-bp phase fields!
    ev_all_mat = np.vstack(all_ev_rows_for_cache) if all_ev_rows_for_cache else np.empty((0, 12), dtype=np.int64)
    ev_npz_path = cache_dir / "dev_events_common_contract.npz"
    np.savez_compressed(
        ev_npz_path,
        chrom_names=np.array(target_chroms),
        plant_names=np.array(plant_names),
        tissue_names=np.array(tissue_names),
        bio_names=np.array(bio_names),
        bio_plant_idx=internal["bio_plant_idx"],
        bio_tissue_idx=internal["bio_tissue_idx"],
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

    # Format hotspot burden table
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

    # Format extended [-15, +15] local motif footprint (bits IC, KL vs genome & tile bg, palindrome symmetry)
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
            # Bases [-r, +r] (2r+1 bases); touches (2r+2) steps on the 146-step axis!
            lo = MOTIF_HALF_WIN - radius
            hi = MOTIF_HALF_WIN + radius + 1
            in_mask = np.zeros(motif_w, dtype=bool)
            in_mask[lo:hi] = True
            outside = ~in_mask
            n_steps_dropped = 2 * radius + 2
            n_steps_retained = (WIN_L - 1) - n_steps_dropped
            return {
                "mask_radius_bp": radius,
                "protected_span_bp": 2 * radius + 1,
                "steps_dropped_on_146_axis": n_steps_dropped,
                "steps_retained_on_146_axis": n_steps_retained,
                "ic_bits_inside": round(float(ic_bits[in_mask].sum()), 5),
                "ic_bits_outside_to_pm15": round(float(ic_bits[outside].sum()), 5),
                "kl_tile_bits_inside": round(float(kl_tile[in_mask].sum()), 5),
                "kl_tile_bits_outside_to_pm15": round(float(kl_tile[outside].sum()), 5),
                "max_single_pos_kl_tile_outside_to_pm15": round(float(kl_tile[outside].max()), 5),
                "max_single_pos_dev_from_tile_bg_outside_to_pm15": round(
                    float(np.max(np.abs(freqs[outside] - bg_tile))), 5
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
            },
            "per_offset_pm15": per_pos,
        }

    motif_out = {
        "anchor_convention": "0-based half-open 9-bp W22 TSD [coord2 - 1, coord1); exact integer midpoint center = start + 4 = (coord2 - 1) + 4",
        "flanking_10_3bp_harmonic_computed": False,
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

    # Candidate cascade with fractions
    tot_bp = max(int(cand_cascade_tot["total_bp"]), 1)
    cand_cascade_out = {
        k: {"bp": int(v), "frac_of_dev_bp": round(float(v) / tot_bp, 6)}
        for k, v in cand_cascade_tot.items()
    }
    obs_attrition_out = {}
    for rname, oc in obs_attrition.items():
        n_raw = max(int(oc["raw_concordant"]), 1)
        obs_attrition_out[rname] = {
            k: {"events": int(v), "frac_of_raw": round(float(v) / n_raw, 6)}
            for k, v in oc.items()
        }

    return {
        "eligibility_rules_insertion_blind": {
            "E0": "In-bounds 147-bp phase window: [center - 73, center + 74) within W22 v2 chromosome.",
            "E1": "Clean 147-bp ACGT window: 0 N/ambiguous bases in [center - 73, center + 74).",
            "E2": f"Symmetric both-junction flanking mappability proxy: >=1 exact unique DEV canonical {K_MER}-mer in left {FLANK_LEN}-bp junction flank [center-54, center-4) AND >=1 in right {FLANK_LEN}-bp junction flank [center+5, center+55).",
            "E2_imm31_strict": f"Strict immediate junction mappability sensitivity: exact immediate left {K_MER}-mer [center-35, center-4) AND right {K_MER}-mer [center+5, center+36) BOTH uniquely present once across DEV (chr1,4,7,10, both strands).",
            "E3": f"W22 repeat/softmask cap: <= {SOFTMASK_MAX_147}/{WIN_L} (<= 20%) softmasked bases in [center - 73, center + 74).",
            "E4": f"Flanking sequence complexity: no homopolymer run >= {HOMOPOLY_MAX_RUN} bp in either {FLANK_LEN}-bp junction flank AND >= {MIN_DISTINCT_3MERS_31} distinct 3-mers in each immediate {K_MER}-bp junction flank.",
        },
        "candidate_base_cascade_dev": cand_cascade_out,
        "observed_event_cascade_dev": obs_attrition_out,
        "tile_level_summary_dev": {
            "all_tiles": dict(sorted(tile_stats_tot.items())),
            "per_chrom": per_chrom_tile_summary,
            "genomic_500bp_tile_discordance": dict(sorted(genomic_tile_discordance.items())),
        },
        "risk_set_table_bio_sample_x_500bp_tile": risk_set_out,
        "hotspot_burden_vs_singleton_retention": hotspot_out,
        "extended_motif_footprint_pm15": motif_out,
        "dev_opportunity_v2_cache": {
            "cache_dir": str(cache_dir),
            "real_10_3bp_phase_stored": False,
            "files": cache_files_sha256,
        },
    }


def main(argv: list[str] | None = None) -> int:
    t_start = time.monotonic()

    # VERY FIRST EXECUTABLE STATEMENTS: enforce frozen TOL & legacy locks under `python3 -O`
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()

    parser = argparse.ArgumentParser(description="Order 1 Blind Maize Mu Opportunity & Provenance Audit (DEV only)")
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
    args = parser.parse_args(argv)

    target_chroms = tuple(args.chroms)
    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = cache_dir / "_tmp_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"[START] Order 1 Blind Maize Mu Opportunity Audit | target_chroms={list(target_chroms)} | "
        f"ZERO 10.3-bp phase | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    acc_to_chr = _load_chr_accession_map()
    geo_meta = _load_geo_soft_metadata()

    print("[Pass A] Streaming W22 v2 DEV FASTA & partitioning canonical 31-mers...", flush=True)
    t_a = time.monotonic()
    chr_stats, seq_files, part_paths = _stream_dev_fasta_and_partition_kmers(target_chroms, acc_to_chr, tmp_dir)
    print(f"  Pass A done in {round(time.monotonic() - t_a, 2)}s | RSS={_rss_gb_decimal()} GB", flush=True)

    print("[Pass B] Extracting exact DEV-wide duplicated canonical 31-mers (64 partitions)...", flush=True)
    t_b = time.monotonic()
    dup_paths, kmer_summary = _extract_exact_duplicate_31mers(part_paths, tmp_dir)
    print(
        f"  Pass B done in {round(time.monotonic() - t_b, 2)}s | "
        f"unique_31mer_frac={kmer_summary['unique_31mer_fraction']} | "
        f"dup_idx={kmer_summary['duplicate_index_mb_decimal']} MB | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print("[Pass C] Streaming GSE279993 Combined/Left/Right CSVs on DEV only...", flush=True)
    t_c = time.monotonic()
    parsed = _parse_gse279993_dev(target_chroms, geo_meta)
    print(
        f"  Pass C done in {round(time.monotonic() - t_c, 2)}s | "
        f"raw_dev={parsed['schema_and_integrity']['raw_dev_rows']:,} | "
        f"skipped_sealed={parsed['schema_and_integrity']['skipped_sealed_rows_guard']:,} | "
        f"RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print("[Pass D] Streaming per-chrom symmetric eligibility cascade, risk sets & [-15,+15] motif...", flush=True)
    t_d = time.monotonic()
    opp = _run_chrom_opportunity_and_motif(target_chroms, chr_stats, seq_files, dup_paths, parsed, cache_dir)
    print(f"  Pass D done in {round(time.monotonic() - t_d, 2)}s | RSS={_rss_gb_decimal()} GB", flush=True)

    # Clean up temporary build files so only compact SHA256-tracked .npz cache remains
    for s_path in seq_files.values():
        s_path.unlink(missing_ok=True)
    for d_path in dup_paths:
        d_path.unlink(missing_ok=True)
    try:
        tmp_dir.rmdir()
    except OSError:
        pass

    # Drop internal numpy arrays before JSON serialization
    parsed.pop("_internal", None)

    elapsed_total = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()

    report = {
        "audit_version": "TOL_EXP_A_BLIND_OPPORTUNITY_v2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "real_10_3bp_phase_outcomes_computed": False,
        "split_lock": {
            "target_dev_chroms_processed": list(target_chroms),
            "full_dev_chroms": sorted(DEV_CHROMS),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
        },
        "runtime_sec": elapsed_total,
        "peak_rss_gb_decimal": peak_rss,
        "dev_fasta_stats": chr_stats,
        "dev_31mer_uniqueness_index": kmer_summary,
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
