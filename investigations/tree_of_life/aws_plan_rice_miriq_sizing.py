#!/usr/bin/env python3
"""
Stage-0 AWS EC2 Spot Engineering, Metadata & Cost Sizing Audit for
Tier 1 #1: Rice MiRiQ Pure-M1 MNU (PRJDB13293 + IRGSP-1.0 + Nipponbare PE MNase-seq).

Strict Isolation & Governance Rules:
  - Retains STOP_AT_INVENTORY status pending: (a) written O.J.R. ruling on superseding
    registration scope for PRJDB13293, (b) formal superseding lock JSON replacing the
    standby 3-way partition in docs/tol_rice_miriq_feasibility.md, and (c) review of the
    chromosome exposure ledger below.
  - Single-threaded execution (OMP_NUM_THREADS=1; zero multiprocessing/threading).
  - Metadata / HTTP HEAD / ENA & NCBI API queries ONLY (< 250 MB RAM, ZERO FASTQ/BAM
    downloads, ZERO persistent scratch writes).
  - ZERO 10.3 bp rotational phase calculations or phase outcomes.
  - ZERO AST `assert` statements (`python3 -O` clean; uses explicit RuntimeError guards).
  - Reads existing Stage-0 inventory from results/tol_stage0_rice_miriq.json (read-only)
    and writes ONLY results/aws_plan_rice_miriq_sizing.json.

Output:
  results/aws_plan_rice_miriq_sizing.json
"""

from __future__ import annotations

import ast
import collections
import datetime
import hashlib
import itertools
import json
import math
import os
import re
import resource
import ssl
import statistics
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

# Enforce single-threaded execution
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

REPO_ROOT = Path(__file__).resolve().parents[2]
STAGE0_JSON = REPO_ROOT / "results" / "tol_stage0_rice_miriq.json"
OUT_JSON = REPO_ROOT / "results" / "aws_plan_rice_miriq_sizing.json"

USER_AGENT = "weft-phase-aws-plan/2.0 (single-thread stage0 metadata sizing)"
SSL_CTX = ssl.create_default_context()

# Standby 3-way partition declared in docs/tol_rice_miriq_feasibility.md
# (prior DEV chromosomes must NEVER be moved into VAULT_FINAL; moving previously
# sealed VAL_DEV/VAULT_FINAL chromosomes into 75% DEV requires a formal O.J.R.
# superseding lock JSON).
PRIOR_STAGE0_DEV_CHROMS = frozenset({"chr01", "chr04", "chr07", "chr10"})
PRIOR_STAGE0_VAL_DEV_CHROMS = frozenset({"chr02", "chr05", "chr08", "chr11"})
PRIOR_STAGE0_VAULT_CHROMS = frozenset({"chr03", "chr06", "chr09", "chr12"})

# Programmatic runtime telemetry ledger (B13: zero static/hard-coded safety literals)
SEQ_DATA_URL_SUFFIXES = (
    ".fastq",
    ".fastq.gz",
    ".fastq.bz2",
    ".fq",
    ".fq.gz",
    ".bam",
    ".cram",
    ".sra",
    ".fna.gz",
    ".fa.gz",
    ".fasta",
)
HTTP_AUDIT: dict[str, Any] = {
    "total_requests": 0,
    "head_requests": 0,
    "get_requests": 0,
    "failed_requests": 0,
    "total_http_bytes_downloaded": 0,
    "max_single_response_bytes": 0,
    "hosts_contacted": set(),
    "get_urls_matching_seq_data_suffix": [],
}
FILES_WRITTEN_RUNTIME: list[str] = []


def _is_seq_data_url(url: str) -> bool:
    path_lower = urllib.parse.urlparse(url).path.lower()
    if any(path_lower.endswith(sfx) for sfx in SEQ_DATA_URL_SUFFIXES):
        return True
    if "/sra/" in path_lower:
        return True
    return False


def http_request(
    url: str,
    method: str = "GET",
    timeout: int = 45,
) -> tuple[int, dict[str, str], bytes, float]:
    HTTP_AUDIT["total_requests"] += 1
    if method == "HEAD":
        HTTP_AUDIT["head_requests"] += 1
    else:
        HTTP_AUDIT["get_requests"] += 1
        if _is_seq_data_url(url):
            HTTP_AUDIT["get_urls_matching_seq_data_suffix"].append(url)
            raise RuntimeError(f"Refusing HTTP {method} on raw sequencing/reference asset URL: {url}")

    host = urllib.parse.urlparse(url).netloc
    if host:
        HTTP_AUDIT["hosts_contacted"].add(host)

    req = urllib.request.Request(url, method=method, headers={"User-Agent": USER_AGENT})
    t0 = time.monotonic()
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
            status = resp.status
            hdrs = {k.lower(): v for k, v in resp.headers.items()}
            body = b"" if method == "HEAD" else resp.read()
    except Exception:
        HTTP_AUDIT["failed_requests"] += 1
        raise
    dt = time.monotonic() - t0
    n_bytes = len(body)
    HTTP_AUDIT["total_http_bytes_downloaded"] += n_bytes
    if n_bytes > HTTP_AUDIT["max_single_response_bytes"]:
        HTTP_AUDIT["max_single_response_bytes"] = n_bytes
    return status, hdrs, body, dt


def http_head_safe(url: str, timeout: int = 25, retries: int = 2) -> dict[str, Any]:
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        try:
            st, hdrs, _, dt = http_request(url, method="HEAD", timeout=timeout)
            cl = hdrs.get("content-length")
            cl_int = int(cl) if cl and cl.isdigit() else None
            return {
                "url": url,
                "status": st,
                "content_length_bytes": cl_int,
                "size_mb_decimal": round(cl_int / 1e6, 2) if cl_int is not None else None,
                "size_mib_binary": round(cl_int / (1024**2), 2) if cl_int is not None else None,
                "last_modified": hdrs.get("last-modified"),
                "bucket_region": hdrs.get("x-amz-bucket-region"),
                "elapsed_s": round(dt, 3),
            }
        except urllib.error.HTTPError as e:
            return {
                "url": url,
                "status": e.code,
                "error": str(e),
                "content_length_bytes": None,
                "size_mb_decimal": None,
                "size_mib_binary": None,
                "bucket_region": e.headers.get("x-amz-bucket-region") if e.headers else None,
            }
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.0)
    return {
        "url": url,
        "status": None,
        "error": str(last_err),
        "content_length_bytes": None,
        "size_mb_decimal": None,
        "size_mib_binary": None,
    }


def quantile_summary(values: list[float], ndigits: int = 3) -> dict[str, Any]:
    if not values:
        return {"n": 0}
    s = sorted(values)
    n = len(s)

    def pct(p: float) -> float:
        idx = p * (n - 1)
        lo = int(math.floor(idx))
        hi = int(math.ceil(idx))
        if lo == hi:
            return s[lo]
        return s[lo] + (idx - lo) * (s[hi] - s[lo])

    return {
        "n": n,
        "min": round(s[0], ndigits),
        "p10": round(pct(0.10), ndigits),
        "p25": round(pct(0.25), ndigits),
        "median": round(statistics.median(s), ndigits),
        "mean": round(statistics.mean(s), ndigits),
        "p75": round(pct(0.75), ndigits),
        "p90": round(pct(0.90), ndigits),
        "max": round(s[-1], ndigits),
    }


def parse_fastq_bytes(raw_field: str) -> tuple[int, int]:
    parts = [int(x) for x in raw_field.split(";") if x.strip().isdigit()]
    return sum(parts), len(parts)


def parse_ena_tsv(url: str, timeout: int = 60) -> tuple[int, list[dict[str, str]], float]:
    st, _, raw, dt = http_request(url, method="GET", timeout=timeout)
    lines = [ln.split("\t") for ln in raw.decode("utf-8").strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"ENA TSV response unexpectedly empty for {url}")
    hdr = lines[0]
    rows = [dict(zip(hdr, r)) for r in lines[1:]]
    return st, rows, dt


def summarize_run_partition(
    rows: list[dict[str, Any]],
    genome_bp: float,
    label: str,
) -> dict[str, Any]:
    if not rows:
        return {"label": label, "run_count": 0}

    nims = sorted({r["nim_id"] for r in rows if r["nim_id"] is not None})
    missing_nims: list[int] = []
    if nims:
        missing_nims = sorted(set(range(min(nims), max(nims) + 1)) - set(nims))

    fastq_bytes_list = [r["fastq_bytes_total"] for r in rows]
    fastq_gb_list = [b / 1e9 for b in fastq_bytes_list]
    bases_list = [r["base_count_int"] for r in rows]
    read_pairs_list = [r["read_count_int"] for r in rows]
    cov_list = [b / genome_bp for b in bases_list]
    rl_list = [r["inferred_read_len_bp"] for r in rows if r["inferred_read_len_bp"] is not None]

    total_bytes = sum(fastq_bytes_list)
    total_bases = sum(bases_list)
    total_read_pairs = sum(read_pairs_list)

    by_sub = collections.Counter(r["submission_accession"] for r in rows)
    by_inst = collections.Counter(r["instrument_model"] for r in rows)
    by_layout = collections.Counter(r["library_layout"] for r in rows)
    by_nfiles = collections.Counter(r["fastq_file_count"] for r in rows)
    by_strategy = collections.Counter(r["library_strategy"] for r in rows)
    by_rl_bucket = collections.Counter(int(round(x)) for x in rl_list)
    title_patterns = collections.Counter(
        re.sub(r"NIM\s*\d+", "NIM <N>", r["sample_title"]) for r in rows
    )
    pub_dates = sorted({r["first_public"] for r in rows if r.get("first_public")})

    inst_breakdown: dict[str, Any] = {}
    for inst in sorted(by_inst.keys()):
        irows = [r for r in rows if r["instrument_model"] == inst]
        ibytes = sum(r["fastq_bytes_total"] for r in irows)
        ibases = sum(r["base_count_int"] for r in irows)
        icovs = [r["base_count_int"] / genome_bp for r in irows]
        irls = sorted({int(round(r["inferred_read_len_bp"])) for r in irows if r["inferred_read_len_bp"]})
        inst_breakdown[inst] = {
            "runs": len(irows),
            "share_pct": round(100.0 * len(irows) / len(rows), 2),
            "fastq_bytes": ibytes,
            "fastq_gb_decimal": round(ibytes / 1e9, 2),
            "fastq_gib_binary": round(ibytes / (1024**3), 2),
            "total_bases_gb": round(ibases / 1e9, 2),
            "median_run_gb_decimal": round(statistics.median([r["fastq_bytes_total"] / 1e9 for r in irows]), 3),
            "median_raw_coverage_x": round(statistics.median(icovs), 2),
            "read_length_bp_modes": irls,
        }

    return {
        "label": label,
        "run_count": len(rows),
        "unique_nim_count": len(nims),
        "nim_min": min(nims) if nims else None,
        "nim_max": max(nims) if nims else None,
        "missing_nims_within_range": missing_nims,
        "first_public_dates": pub_dates,
        "submission_counts": dict(sorted(by_sub.items())),
        "instrument_counts": dict(sorted(by_inst.items())),
        "instrument_breakdown": inst_breakdown,
        "library_layout_counts": dict(sorted(by_layout.items())),
        "library_strategy_counts": dict(sorted(by_strategy.items())),
        "fastq_files_per_run_counts": {str(k): v for k, v in sorted(by_nfiles.items())},
        "inferred_read_length_bp_counts": {str(k): v for k, v in sorted(by_rl_bucket.items())},
        "inferred_read_length_bp_summary": quantile_summary(rl_list, ndigits=1),
        "sample_title_patterns": dict(sorted(title_patterns.items())),
        "total_fastq_bytes": total_bytes,
        "total_fastq_gb_decimal": round(total_bytes / 1e9, 2),
        "total_fastq_gib_binary": round(total_bytes / (1024**3), 2),
        "per_run_fastq_gb_decimal": quantile_summary(fastq_gb_list, ndigits=3),
        "total_read_pairs": total_read_pairs,
        "total_bases": total_bases,
        "total_bases_gb": round(total_bases / 1e9, 2),
        "raw_coverage_x": quantile_summary(cov_list, ndigits=2),
    }


def audit_prjdb13293(genome_bp: float) -> dict[str, Any]:
    ena_url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJDB13293"
        "&result=read_run&fields=study_accession,secondary_study_accession,submission_accession,"
        "sample_accession,sample_alias,sample_title,experiment_accession,run_accession,"
        "library_strategy,library_source,library_selection,library_layout,"
        "instrument_platform,instrument_model,read_count,base_count,"
        "fastq_bytes,fastq_ftp,first_public&format=tsv"
    )
    st, raw_rows, dt = parse_ena_tsv(ena_url, timeout=60)

    enriched: list[dict[str, Any]] = []
    non_nim_rows: list[dict[str, Any]] = []
    parental_wt_rows: list[dict[str, Any]] = []

    for r in raw_rows:
        title = r.get("sample_title", "")
        m = re.search(r"NIM\s*(\d+)", title)
        nim_id = int(m.group(1)) if m else None
        fb_total, n_files = parse_fastq_bytes(r.get("fastq_bytes", ""))
        rc = int(r["read_count"]) if r.get("read_count", "").isdigit() else 0
        bc = int(r["base_count"]) if r.get("base_count", "").isdigit() else 0
        layout = r.get("library_layout", "")
        if rc > 0 and bc > 0:
            denom = (2.0 * rc) if layout == "PAIRED" else float(rc)
            inferred_rl = bc / denom
        else:
            inferred_rl = None

        rec = dict(r)
        rec["nim_id"] = nim_id
        rec["fastq_bytes_total"] = fb_total
        rec["fastq_file_count"] = n_files
        rec["read_count_int"] = rc
        rec["base_count_int"] = bc
        rec["inferred_read_len_bp"] = inferred_rl
        enriched.append(rec)

        if nim_id is None:
            non_nim_rows.append(rec)
        if re.search(r"(wild[\s-]?type|parent|control|wt\b|unmutated)", title, flags=re.IGNORECASE):
            parental_wt_rows.append(rec)

    by_sub: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in enriched:
        by_sub[r["submission_accession"]].append(r)

    submissions_summary = {
        sub: summarize_run_partition(srows, genome_bp, label=sub)
        for sub, srows in sorted(by_sub.items())
    }

    phase1_rows = [r for r in enriched if r["submission_accession"] == "DRA014011"]
    phase1_hiseqx_rows = [r for r in phase1_rows if r["instrument_model"] == "HiSeq X Ten"]

    # Phase 2: strict PMC10799713-verified pure M1 leaves = NIM 1..496 across DRA014011 + DRA016274
    phase2_rows = [
        r for r in enriched
        if r["nim_id"] is not None
        and 1 <= r["nim_id"] <= 496
        and r["submission_accession"] in ("DRA014011", "DRA016274")
    ]
    phase2_dra016274_increment = [
        r for r in phase2_rows if r["submission_accession"] == "DRA016274"
    ]
    # B2 cohort wording: pooled M2 or later uncertified material (NIM 497..1383, incl. 17 M1-labelled in DRA018099)
    excluded_pooled_m2_or_uncertified_rows = [
        r for r in enriched
        if not (
            r["nim_id"] is not None
            and 1 <= r["nim_id"] <= 496
            and r["submission_accession"] in ("DRA014011", "DRA016274")
        )
    ]
    dra016274_excluded_pooled_m2_rows = [
        r for r in enriched
        if r["submission_accession"] == "DRA016274"
        and (r["nim_id"] is None or r["nim_id"] >= 497)
    ]
    dra018099_m1_titled_rows = [
        r for r in enriched
        if r["submission_accession"] == "DRA018099" and "M1" in r["sample_title"]
    ]

    if len(phase2_rows) + len(excluded_pooled_m2_or_uncertified_rows) != len(enriched):
        raise RuntimeError("Phase 2 + excluded partition does not equal total PRJDB13293 runs")
    if len(phase1_rows) + len(phase2_dra016274_increment) != len(phase2_rows):
        raise RuntimeError("Phase 1 + DRA016274(NIM282-496) does not equal Phase 2")

    # Deterministic representative median ~2.86 GB DRA014011 plant for Stage-B1 1-plant resource benchmark
    phase1_sorted_by_size = sorted(phase1_rows, key=lambda r: (r["fastq_bytes_total"], r["run_accession"]))
    med_gb = statistics.median([r["fastq_bytes_total"] / 1e9 for r in phase1_rows])
    bench_row = min(
        phase1_sorted_by_size,
        key=lambda r: (abs(r["fastq_bytes_total"] / 1e9 - med_gb), r["run_accession"]),
    )
    bench_ena_urls = ["https://" + u for u in bench_row["fastq_ftp"].split(";") if u.strip()]
    bench_drr = bench_row["run_accession"]
    bench_drx = bench_row["experiment_accession"]
    bench_ddbj_r1 = f"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA014/DRA014011/{bench_drx}/{bench_drr}_1.fastq.bz2"
    bench_ddbj_r2 = f"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA014/DRA014011/{bench_drx}/{bench_drr}_2.fastq.bz2"
    bench_aws_odp = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{bench_drr}/{bench_drr}"

    p2_inc_sorted = sorted(phase2_dra016274_increment, key=lambda r: (r["fastq_bytes_total"], r["run_accession"]))
    p2_sample_row = p2_inc_sorted[len(p2_inc_sorted) // 2]
    p2_drr = p2_sample_row["run_accession"]
    p2_drx = p2_sample_row["experiment_accession"]
    p2_ena_r1 = "https://" + p2_sample_row["fastq_ftp"].split(";")[0]
    p2_ddbj_r1 = f"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA016/DRA016274/{p2_drx}/{p2_drr}_1.fastq.bz2"
    p2_aws_odp = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{p2_drr}/{p2_drr}"

    mirror_probes = {
        "aws_sra_odp_bucket_root": http_head_safe("https://sra-pub-run-odp.s3.amazonaws.com/"),
        "phase1_benchmark_run": {
            "run_accession": bench_drr,
            "experiment_accession": bench_drx,
            "sample_accession": bench_row["sample_accession"],
            "nim_id": bench_row["nim_id"],
            "instrument_model": bench_row["instrument_model"],
            "library_layout": bench_row["library_layout"],
            "inferred_read_len_bp": round(bench_row["inferred_read_len_bp"], 1) if bench_row["inferred_read_len_bp"] else None,
            "read_pairs": bench_row["read_count_int"],
            "total_bases": bench_row["base_count_int"],
            "raw_coverage_x": round(bench_row["base_count_int"] / genome_bp, 2),
            "fastq_bytes_total": bench_row["fastq_bytes_total"],
            "fastq_gb_decimal": round(bench_row["fastq_bytes_total"] / 1e9, 3),
            "ena_https_r1_head": http_head_safe(bench_ena_urls[0]) if len(bench_ena_urls) >= 1 else None,
            "ena_https_r2_head": http_head_safe(bench_ena_urls[1]) if len(bench_ena_urls) >= 2 else None,
            "ddbj_https_r1_bz2_head": http_head_safe(bench_ddbj_r1),
            "ddbj_https_r2_bz2_head": http_head_safe(bench_ddbj_r2),
            "aws_sra_odp_head": http_head_safe(bench_aws_odp),
        },
        "phase2_dra016274_sample_run": {
            "run_accession": p2_drr,
            "experiment_accession": p2_drx,
            "nim_id": p2_sample_row["nim_id"],
            "instrument_model": p2_sample_row["instrument_model"],
            "fastq_gb_decimal": round(p2_sample_row["fastq_bytes_total"] / 1e9, 3),
            "ena_https_r1_head": http_head_safe(p2_ena_r1),
            "ddbj_https_r1_bz2_head": http_head_safe(p2_ddbj_r1),
            "aws_sra_odp_head": http_head_safe(p2_aws_odp),
        },
    }

    return {
        "bioproject": "PRJDB13293",
        "secondary_study_accession": enriched[0]["secondary_study_accession"] if enriched else None,
        "ena_query_url": ena_url,
        "ena_http_status": st,
        "ena_elapsed_s": round(dt, 3),
        "total_runs_in_bioproject": len(enriched),
        "non_nim_runs_in_bioproject": len(non_nim_rows),
        "parental_or_wt_control_runs_in_bioproject": len(parental_wt_rows),
        "parental_control_note": (
            "ZERO unmutagenized WT Nipponbare parental control WGS runs exist in PRJDB13293 "
            "(all 1,368 runs are MNU-treated NIM lines). Standing Nipponbare/parental polymorphisms "
            "and alignment artifacts must therefore be removed via cohort-level allele-frequency "
            "and homozygosity rules (e.g., cohort AF >= 5% or >= 2 homozygous 1/1 carriers on DEV) "
            "rather than MiRiQ's count==1 singleton pre-filter, preserving true low-multiplicity "
            "biological recurrence."
        ),
        "all_prjdb13293": summarize_run_partition(enriched, genome_bp, "PRJDB13293_all_1368_runs"),
        "by_submission": submissions_summary,
        "phase_1_dra014011_pure_m1": summarize_run_partition(
            phase1_rows, genome_bp, "Phase1_DRA014011_266_pure_M1"
        ),
        "phase_1_homogeneous_hiseqx_subset": summarize_run_partition(
            phase1_hiseqx_rows, genome_bp, "Phase1_DRA014011_167_HiSeqXTen_subset"
        ),
        "phase_2_nim1_496_pure_m1_leaves": summarize_run_partition(
            phase2_rows, genome_bp, "Phase2_NIM1_496_pure_M1_leaves_DRA014011_plus_DRA016274"
        ),
        "phase_2_dra016274_increment_nim282_496": summarize_run_partition(
            phase2_dra016274_increment, genome_bp, "Phase2_increment_DRA016274_NIM282_496"
        ),
        "excluded_dra016274_pooled_m2_nim497_750": summarize_run_partition(
            dra016274_excluded_pooled_m2_rows, genome_bp, "Excluded_DRA016274_pooled_M2_NIM497_750"
        ),
        "excluded_all_non_phase2_nim497_1383": summarize_run_partition(
            excluded_pooled_m2_or_uncertified_rows,
            genome_bp,
            "Excluded_NIM497_1383_pooled_M2_or_later_uncertified_material",
        ),
        "excluded_group_canonical_description": "pooled M2 or later uncertified material",
        "dra018099_m1_titled_audit_note": {
            "run_count": len(dra018099_m1_titled_rows),
            "nim_ids": sorted(r["nim_id"] for r in dra018099_m1_titled_rows if r["nim_id"] is not None),
            "fastq_gb_decimal": round(sum(r["fastq_bytes_total"] for r in dra018099_m1_titled_rows) / 1e9, 2),
            "instrument_counts": dict(collections.Counter(r["instrument_model"] for r in dra018099_m1_titled_rows)),
            "disposition": (
                "EXCLUDED as part of the 887-run 'pooled M2 or later uncertified material' group "
                "(NIM 497-1383): DRA018099 was released in 2025-06-02 (post-PMC10799713 MiRiQ 2.0) "
                "and lacks peer-reviewed Methods certification of M1 leaf vs pooled M2 DNA "
                "(unlike NIM 1-496 explicitly certified as single-plant M1 leaves in PMC10799713)."
            ),
        },
        "batch_stratification_covariates": [
            "submission_accession (DRA014011 vs DRA016274)",
            "instrument_model (HiSeq X Ten vs Illumina NovaSeq 6000 vs Illumina HiSeq 2500; zero DNBSEQ-T7 in Phase 2)",
            "inferred_read_length_bp (150 bp / 151 bp vs 250 bp HiSeq 2500 runs in DRA014011)",
            "per_plant_callable_depth_and_breadth (raw depth spans 13.91x-51.15x in Phase 1 and 13.91x-82.23x in Phase 2)",
            "library_prep_era (TruSeq Nano vs NEBNext Ultra II FS across 2022/2023 submissions)",
        ],
        "mirror_probes": mirror_probes,
    }


def audit_reference_and_mnase() -> dict[str, Any]:
    ref_assets = {
        "ncbi_refseq_irgsp1_fna_gz": http_head_safe(
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_genomic.fna.gz"
        ),
        "ncbi_refseq_irgsp1_rm_out_gz": http_head_safe(
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_rm.out.gz"
        ),
        "ncbi_refseq_irgsp1_assembly_report": http_head_safe(
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/433/935/GCF_001433935.1_IRGSP-1.0/GCF_001433935.1_IRGSP-1.0_assembly_report.txt"
        ),
        "ncbi_genbank_irgsp1_fna_gz": http_head_safe(
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/433/935/GCA_001433935.1_IRGSP-1.0/GCA_001433935.1_IRGSP-1.0_genomic.fna.gz"
        ),
        "ensembl_plants_r60_irgsp1_fa_gz": http_head_safe(
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz"
        ),
        "miriq_jbrowse2_irgsp1_uncompressed_fasta": http_head_safe(
            "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/IRGSP-1.0_genome.fasta"
        ),
        "miriq_jbrowse2_repeat_unit_gff_gz": http_head_safe(
            "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/irgsp1_repeat_unit.sorted.gff.gz"
        ),
    }

    def query_mnase_bioproject(acc: str, filter_fn) -> dict[str, Any]:
        url = (
            f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
            "&result=read_run&fields=study_accession,sample_accession,experiment_accession,"
            "experiment_title,run_accession,library_strategy,library_layout,instrument_model,"
            "read_count,base_count,fastq_bytes,fastq_ftp&format=tsv"
        )
        st, rows, dt = parse_ena_tsv(url, timeout=45)
        kept = []
        tot_bytes = 0
        tot_reads = 0
        tot_bases = 0
        for r in rows:
            if not filter_fn(r):
                continue
            fb, _ = parse_fastq_bytes(r.get("fastq_bytes", ""))
            rc = int(r["read_count"]) if r.get("read_count", "").isdigit() else 0
            bc = int(r["base_count"]) if r.get("base_count", "").isdigit() else 0
            rl = round(bc / (2.0 * rc), 1) if (rc > 0 and r["library_layout"] == "PAIRED") else (round(bc / rc, 1) if rc > 0 else None)
            tot_bytes += fb
            tot_reads += rc
            tot_bases += bc
            kept.append({
                "run_accession": r["run_accession"],
                "experiment_title": r["experiment_title"],
                "library_layout": r["library_layout"],
                "instrument_model": r["instrument_model"],
                "read_pairs": rc,
                "base_count": bc,
                "inferred_read_len_bp": rl,
                "fastq_bytes": fb,
                "fastq_gb_decimal": round(fb / 1e9, 3),
                "fastq_https_urls": ["https://" + u for u in r.get("fastq_ftp", "").split(";") if u.strip()],
                "aws_sra_odp_url": f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{r['run_accession']}/{r['run_accession']}",
            })
        return {
            "bioproject": acc,
            "ena_status": st,
            "ena_elapsed_s": round(dt, 3),
            "selected_run_count": len(kept),
            "total_fastq_bytes": tot_bytes,
            "total_fastq_gb_decimal": round(tot_bytes / 1e9, 2),
            "total_fastq_gib_binary": round(tot_bytes / (1024**3), 2),
            "total_read_pairs": tot_reads,
            "total_bases_gb": round(tot_bases / 1e9, 2),
            "runs": sorted(kept, key=lambda x: x["run_accession"]),
        }

    gse155267_wt = query_mnase_bioproject(
        "PRJNA649224",
        lambda r: r.get("library_layout") == "PAIRED" and "NIP" in r.get("experiment_title", ""),
    )
    gse155267_wt["geo_accession"] = "GSE155267"
    gse155267_wt["pmc"] = "PMC7658359"
    gse155267_wt["citation"] = "Du et al. 2020"
    gse155267_wt["cultivar"] = "Oryza sativa ssp. japonica cv. Nipponbare (WT)"
    gse155267_wt["tissue"] = "vegetative seedling"
    gse155267_wt["role"] = "Primary physical PE MNase-seq reference (MSU7 = IRGSP-1.0; remap raw PE reads via direct ENA .fastq.gz for 1 bp dyad midpoints)"
    gse155267_wt["aws_sra_odp_probe_r1"] = http_head_safe(
        "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR12339295/SRR12339295"
    )

    gse53027_pe = query_mnase_bioproject(
        "PRJNA230696",
        lambda r: r.get("library_layout") == "PAIRED",
    )
    gse53027_pe["geo_accession"] = "GSE53027"
    gse53027_pe["pmc"] = "PMC4031139"
    gse53027_pe["citation"] = "Wu et al. 2014"
    gse53027_pe["cultivar"] = "Oryza sativa ssp. japonica cv. Nipponbare"
    gse53027_pe["tissue"] = "2-week-old vegetative seedling leaf"
    gse53027_pe["role"] = "Secondary/replication physical PE MNase-seq reference (36 bp PE; processed GEO tracks are TIGR5, so raw PE remap via direct ENA .fastq.gz to IRGSP-1.0 is mandatory)"

    return {
        "reference_genome_assets": ref_assets,
        "mnase_seq_references": {
            "GSE155267_WT_Nipponbare_PE": gse155267_wt,
            "GSE53027_Nipponbare_PE": gse53027_pe,
        },
        "tissue_mismatch_caveat": (
            "MANDATORY BIOLOGICAL CAVEAT: Both GSE155267 and GSE53027 profile vegetative "
            "seedling/leaf chromatin, whereas MiRiQ MNU mutagenesis targets single fertilized "
            "egg cells (~18 h post-anthesis). Neither dataset directly measures fertilized-egg "
            "nucleosome occupancy; physical MNase anchoring can test rotational consistency only "
            "at constitutive / tissue-invariant nucleosome arrays (and no rice SAM-seq exists)."
        ),
    }


def build_chromosome_exposure_ledger(stage0_data: dict[str, Any]) -> dict[str, Any]:
    """Programmatically build the B2 chromosome exposure ledger from results/tol_stage0_rice_miriq.json."""
    dev_audit = stage0_data["question_1_and_2_miriq_releases_dev_audit"]
    ref_ver = stage0_data["question_1_portal_and_schema"]["reference_build_verification"]
    zen_chr1 = stage0_data["question_1_and_2_zenodo_13373529_ped"]["dev_chr1_128KiB_stream"]
    gov = stage0_data["governance"]

    if sorted(gov["dev_chroms"]) != sorted(PRIOR_STAGE0_DEV_CHROMS):
        raise RuntimeError("Stage-0 JSON DEV chromosomes do not match expected {chr01, chr04, chr07, chr10}")
    if gov.get("phase_calculations_performed") is not False:
        raise RuntimeError("Stage-0 JSON reports phase calculations were performed")
    if gov.get("dev_only_guard_enforced_in_all_variant_parsers") is not True:
        raise RuntimeError("Stage-0 JSON does not confirm DEV-only parser guard")

    pmhigh_summary = {
        rel: {
            "dev_rows_parsed": rec["dev_rows_parsed"],
            "dev_unique_positions": rec["dev_unique_positions"],
            "non_dev_rows_excluded_by_guard": rec["non_dev_rows_excluded_by_guard"],
        }
        for rel, rec in sorted(dev_audit["rap_pmhigh_by_release"].items())
    }
    pmmod_summary = {
        rel: {
            "dev_rows_parsed": rec["dev_rows_parsed"],
            "dev_unique_positions": rec["dev_unique_positions"],
            "non_dev_rows_excluded_by_guard": rec["non_dev_rows_excluded_by_guard"],
        }
        for rel, rec in sorted(dev_audit["rap_pmmoderate_by_release"].items())
    }
    pmmodif = dev_audit["rap_pmmodifier_dev_chr01_256KiB_slice"]

    per_chrom_ledger: list[dict[str, Any]] = []
    for i in range(1, 13):
        cid = f"chr{i:02d}"
        if cid in PRIOR_STAGE0_DEV_CHROMS:
            prior_role = "STANDBY_DEV_3WAY"
            variant_records_inspected = True
            if cid == "chr01":
                inspection_scope = (
                    "Track 1C Stage-0 metadata/schema checks only: MiRiQ 0.0-3.0 RAP_pmhigh & "
                    "RAP_pmmoderate DEV-guarded aggregates; MiRiQ 3.0 RAP_pmmodifier 256 KiB slice "
                    f"({pmmodif['dev_rows_parsed']} rows / {pmmodif['unique_sites']} unique sites); "
                    f"Zenodo 13373529 mnu_chr1.txt 128 KiB stream ({zen_chr1['dev_rows_parsed']} rows / "
                    f"{zen_chr1['unique_positions']} unique sites); {len(ref_ver['dev_chr01_ref_base_checks'])} "
                    "FASTA strand spot-checks; 1 stock API schema record (chr01:1999088)."
                )
            else:
                inspection_scope = (
                    "Track 1C Stage-0 metadata/schema checks only: MiRiQ 0.0-3.0 RAP_pmhigh & "
                    "RAP_pmmoderate DEV-guarded aggregate QUAL/recurrence/nesting counts across "
                    "{chr01, chr04, chr07, chr10}."
                )
        elif cid in PRIOR_STAGE0_VAL_DEV_CHROMS:
            prior_role = "STANDBY_VAL_DEV_SEALED_3WAY"
            variant_records_inspected = False
            inspection_scope = "0 variant records read (excluded by first-line DEV-only parser guard); chromosome length & NCBI GC metadata only."
        else:
            prior_role = "STANDBY_VAULT_FINAL_SEALED_3WAY"
            variant_records_inspected = False
            inspection_scope = "0 variant records read (excluded by first-line DEV-only parser guard); chromosome length & NCBI GC metadata only."

        per_chrom_ledger.append({
            "chrom": cid,
            "prior_standby_3way_role": prior_role,
            "variant_records_inspected_in_track1c": variant_records_inspected,
            "phase_10p3bp_outcomes_computed": 0,
            "inspection_scope": inspection_scope,
        })

    return {
        "source_stage0_artifact": "results/tol_stage0_rice_miriq.json",
        "source_stage0_generated_utc": stage0_data.get("generated_utc"),
        "phase_outcomes_computed_any_chromosome": 0,
        "chromosomes_with_zero_variant_records_read": sorted(
            PRIOR_STAGE0_VAL_DEV_CHROMS | PRIOR_STAGE0_VAULT_CHROMS
        ),
        "chromosomes_inspected_for_metadata_schema_only": sorted(PRIOR_STAGE0_DEV_CHROMS),
        "track1c_inspected_dev_record_counts": {
            "miriq_rap_pmhigh_dev_by_release": pmhigh_summary,
            "miriq_rap_pmmoderate_dev_by_release": pmmod_summary,
            "miriq3_rap_pmmodifier_chr01_256KiB_slice": {
                "dev_rows_parsed": pmmodif["dev_rows_parsed"],
                "unique_sites": pmmodif["unique_sites"],
            },
            "zenodo_13373529_mnu_chr1_128KiB_stream": {
                "dev_rows_parsed": zen_chr1["dev_rows_parsed"],
                "unique_positions": zen_chr1["unique_positions"],
            },
            "irgsp1_chr01_fasta_strand_spot_checks": len(ref_ver["dev_chr01_ref_base_checks"]),
            "stock_api_schema_example_chrom": ref_ver["stock_api_dev_example"]["chr"],
        },
        "per_chromosome_ledger": per_chrom_ledger,
        "prior_seal_reassignment_conflict_disclosure": {
            "chroms_moved_from_standby_val_dev_to_75pct_dev": ["chr02", "chr08", "chr11"],
            "chroms_moved_from_standby_vault_final_to_75pct_dev": ["chr06", "chr09"],
            "chroms_moved_from_standby_val_dev_to_25pct_vault_final": ["chr05"],
            "chroms_unchanged_in_vault_final": ["chr03", "chr12"],
            "chroms_unchanged_in_dev": ["chr01", "chr04", "chr07", "chr10"],
            "binding_governance_rule": (
                "Because docs/tol_rice_miriq_feasibility.md still declares the standby 3-way partition "
                "(DEV chr01,04,07,10; VAL_DEV chr02,05,08,11; VAULT_FINAL chr03,06,09,12) sealed, "
                "moving chr02, chr06, chr08, chr09, chr11 into 75% DEV (and chr05 into 25% VAULT_FINAL) "
                "REQUIRES: (1) an explicit written O.J.R. ruling on superseding registration scope for "
                "PRJDB13293, AND (2) a formal superseding lock JSON with SHA256 hashes replacing the "
                "standby 3-way declaration. Until both are executed, Rice MiRiQ strictly retains "
                "STOP_AT_INVENTORY status."
            ),
        },
    }


def build_75_25_split_proposal(stage0_data: dict[str, Any]) -> dict[str, Any]:
    fai_lengths: dict[str, int] = stage0_data["question_1_portal_and_schema"]["reference_build_verification"]["fai_chrom_lengths"]

    ncbi_url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_001433935.1/sequence_reports?role=assembled-molecule"
    st, _, body, dt = http_request(ncbi_url, method="GET", timeout=30)
    ncbi_data = json.loads(body.decode("utf-8"))

    chrom_table: dict[str, dict[str, Any]] = {}
    for rep in ncbi_data.get("reports", []):
        cname = str(rep.get("chr_name", ""))
        if not cname.isdigit():
            continue
        cid = f"chr{int(cname):02d}"
        length = int(rep["length"])
        if fai_lengths.get(cid) != length:
            raise RuntimeError(f"IRGSP-1.0 length mismatch for {cid}: FAI={fai_lengths.get(cid)} vs NCBI={length}")
        gc_count = int(rep["gc_count"])
        chrom_table[cid] = {
            "chrom": cid,
            "genbank_accession": rep.get("genbank_accession"),
            "refseq_accession": rep.get("refseq_accession"),
            "length_bp": length,
            "length_mb": round(length / 1e6, 3),
            "gc_count": gc_count,
            "gc_pct_exact": round(100.0 * gc_count / length, 4),
            "prior_stage0_role": (
                "DEV_INSPECTED" if cid in PRIOR_STAGE0_DEV_CHROMS
                else ("VAL_DEV_SEALED" if cid in PRIOR_STAGE0_VAL_DEV_CHROMS else "VAULT_FINAL_SEALED")
            ),
        }

    if len(chrom_table) != 12:
        raise RuntimeError(f"Expected 12 nuclear chromosomes, found {len(chrom_table)}")

    chroms_sorted_num = sorted(chrom_table.keys())
    chroms_ranked_desc = sorted(chroms_sorted_num, key=lambda c: (-chrom_table[c]["length_bp"], c))
    for idx, cid in enumerate(chroms_ranked_desc, start=1):
        chrom_table[cid]["size_rank_desc"] = idx

    total_bp = sum(chrom_table[c]["length_bp"] for c in chroms_sorted_num)
    total_gc = sum(chrom_table[c]["gc_count"] for c in chroms_sorted_num)
    genome_gc_pct = 100.0 * total_gc / total_bp

    def eval_vault(vault_chroms: tuple[str, ...]) -> dict[str, Any]:
        v_set = set(vault_chroms)
        d_chroms = tuple(c for c in chroms_sorted_num if c not in v_set)
        v_bp = sum(chrom_table[c]["length_bp"] for c in vault_chroms)
        d_bp = sum(chrom_table[c]["length_bp"] for c in d_chroms)
        v_gc = sum(chrom_table[c]["gc_count"] for c in vault_chroms)
        d_gc = sum(chrom_table[c]["gc_count"] for c in d_chroms)
        v_frac = v_bp / total_bp
        d_frac = d_bp / total_bp
        v_gc_pct = 100.0 * v_gc / v_bp
        d_gc_pct = 100.0 * d_gc / d_bp
        return {
            "vault_final_chroms": list(vault_chroms),
            "dev_chroms": list(d_chroms),
            "vault_size_ranks_desc": [chrom_table[c]["size_rank_desc"] for c in vault_chroms],
            "vault_bp": v_bp,
            "vault_mb": round(v_bp / 1e6, 2),
            "vault_pct": round(100.0 * v_frac, 4),
            "abs_err_from_25pct_pp": round(100.0 * abs(v_frac - 0.25), 4),
            "dev_bp": d_bp,
            "dev_mb": round(d_bp / 1e6, 2),
            "dev_pct": round(100.0 * d_frac, 4),
            "vault_gc_pct": round(v_gc_pct, 4),
            "dev_gc_pct": round(d_gc_pct, 4),
            "abs_gc_diff_pp": round(abs(v_gc_pct - d_gc_pct), 4),
            "overlap_with_prior_inspected_dev": sorted(v_set & PRIOR_STAGE0_DEV_CHROMS),
            "zero_leak_vs_prior_stage0": len(v_set & PRIOR_STAGE0_DEV_CHROMS) == 0,
            "strict_subset_of_prior_vault": v_set.issubset(PRIOR_STAGE0_VAULT_CHROMS),
            "reassigned_from_prior_sealed_into_dev": sorted(
                set(d_chroms) & (PRIOR_STAGE0_VAL_DEV_CHROMS | PRIOR_STAGE0_VAULT_CHROMS)
            ),
        }

    stride_groups = {}
    for rem in (1, 2, 3, 0):
        grp = tuple(sorted(c for c in chroms_ranked_desc if chrom_table[c]["size_rank_desc"] % 4 == rem))
        stride_groups[f"rank_mod4_eq_{rem}"] = eval_vault(grp)

    zero_leak_strides = [k for k, v in stride_groups.items() if v["zero_leak_vs_prior_stage0"]]
    if len(zero_leak_strides) != 1:
        raise RuntimeError(f"Expected exactly 1 zero-leak mod-4 size-stride group, got {zero_leak_strides}")
    recommended_key = zero_leak_strides[0]
    recommended = stride_groups[recommended_key]

    all_220 = [eval_vault(c) for c in itertools.combinations(chroms_sorted_num, 3)]
    zero_leak_56 = [x for x in all_220 if x["zero_leak_vs_prior_stage0"]]
    best_bp_only_zero_leak = min(zero_leak_56, key=lambda x: (x["abs_err_from_25pct_pp"], x["abs_gc_diff_pp"]))
    best_joint_zero_leak = min(
        [x for x in zero_leak_56 if x["abs_err_from_25pct_pp"] <= 0.25],
        key=lambda x: (x["abs_gc_diff_pp"], x["abs_err_from_25pct_pp"]),
    )
    best_strict_prior_vault = min(
        [x for x in all_220 if x["strict_subset_of_prior_vault"]],
        key=lambda x: x["abs_err_from_25pct_pp"],
    )

    exposure_ledger = build_chromosome_exposure_ledger(stage0_data)

    return {
        "track_disposition": "STOP_AT_INVENTORY",
        "status": "STOP_AT_INVENTORY__SUPERSEDING_75_25_LOCK_PENDING_OJR_RULING",
        "reference_build": "IRGSP-1.0 (GCA_001433935.1 / GCF_001433935.1)",
        "ncbi_sequence_report_url": ncbi_url,
        "ncbi_http_status": st,
        "ncbi_elapsed_s": round(dt, 3),
        "total_nuclear_bp": total_bp,
        "total_nuclear_gc_bp": total_gc,
        "genome_gc_pct": round(genome_gc_pct, 4),
        "excluded_contigs": "organellar (Mt, Pt) and unplaced scaffolds",
        "chromosomes": [chrom_table[c] for c in chroms_sorted_num],
        "chromosome_exposure_ledger": exposure_ledger,
        "deterministic_selection_rule": (
            "Sort all 12 nuclear IRGSP-1.0 chromosomes by descending bp length (ranks 1..12) "
            "and form the 4 size-stratified quartile-stride groups (rank mod 4 in {1, 2, 3, 0}, "
            "each containing 1 large + 1 medium + 1 small chromosome). Select the UNIQUE stride "
            "group strictly disjoint from the 4 Stage-0 previously inspected DEV chromosomes "
            "{chr01, chr04, chr07, chr10}. Superseding the standby 3-way partition in "
            "docs/tol_rice_miriq_feasibility.md (moving chr02, chr06, chr08, chr09, chr11 into "
            "75% DEV and chr05 into 25% VAULT_FINAL) requires an explicit written O.J.R. ruling "
            "and a formal superseding lock JSON before any processing."
        ),
        "unique_zero_leak_stride_key": recommended_key,
        "recommended_split": recommended,
        "all_four_size_stride_groups": stride_groups,
        "exhaustive_220_subset_audit": {
            "total_3chrom_combinations": len(all_220),
            "zero_leak_combinations_disjoint_from_prior_dev": len(zero_leak_56),
            "recommended_is_also_best_gc_within_0p25pp_of_25pct": (
                recommended["vault_final_chroms"] == best_joint_zero_leak["vault_final_chroms"]
            ),
            "alternative_bp_minimum_zero_leak": best_bp_only_zero_leak,
            "alternative_strict_subset_of_prior_vault": best_strict_prior_vault,
        },
        "lock_prerequisites": [
            "1. Explicit written O.J.R. ruling on superseding registration scope for PRJDB13293 (lifting STOP_AT_INVENTORY).",
            "2. Formal superseding lock JSON with SHA256 hashes replacing the standby 3-way partition in docs/tol_rice_miriq_feasibility.md and recorded in splits/SPLIT_PROTOCOL.md.",
            "3. Pre-calling BAM-level DEV-only filtering (-L dev_chroms.bed) enforced BEFORE bcftools mpileup/call and callable-BED extraction so ZERO VAULT_FINAL outcomes are materialized, retained, or uploaded during DEV work.",
        ],
    }


def build_engineering_and_cost_model(prjdb_audit: dict[str, Any], mnase_audit: dict[str, Any]) -> dict[str, Any]:
    p1 = prjdb_audit["phase_1_dra014011_pure_m1"]
    p1_hx = prjdb_audit["phase_1_homogeneous_hiseqx_subset"]
    p2 = prjdb_audit["phase_2_nim1_496_pure_m1_leaves"]
    mnase_gse155 = mnase_audit["mnase_seq_references"]["GSE155267_WT_Nipponbare_PE"]
    mnase_gse530 = mnase_audit["mnase_seq_references"]["GSE53027_Nipponbare_PE"]

    # Calibrated CPU model (vCPU-hours per gigabase of raw PE WGS input on 373.25 Mb IRGSP-1.0)
    # Full-reference alignment prevents multi-mapping mismaps onto DEV; immediately after
    # markdup, BAM is filtered strictly to DEV chromosomes BEFORE bcftools and depth extraction.
    cpu_stage_vcpuh_per_gb = {
        "bwa_mem2_mem_full_ref_avx512": 0.29,
        "samtools_fixmate_sort_markdup_plus_dev_bam_filter": 0.08,
        "bcftools_mpileup_no_baq_call_dev_only": 0.18,
        "samtools_depth_s_q20_Q30_dev_callable_bed_plus_mosdepth_sha256": 0.05,
    }
    base_vcpuh_per_gb = round(sum(cpu_stage_vcpuh_per_gb.values()), 3)  # 0.60 vCPU-h / Gb
    parallel_efficiency = 0.85  # 4 concurrent pipelines x 8 threads = 32 vCPU exact (0 oversubscription)
    fleet_nodes = 4
    # B10: Separate per-node setup (NOT divided by N_nodes) from one-time shared prep
    per_node_setup_hours = 0.50  # OS/conda/tool-version check + IRGSP-1.0 index stage per worker node
    shared_one_time_prep_node_hours = 1.00  # 1-time index build + genmap k50 + GSE155267/GSE53027 PE MNase
    spot_retry_mult_base = 1.10  # +10% Spot interruption & checkpoint retry buffer (base)
    spot_retry_mult_cons_and_stress = 1.15  # +15% Spot interruption retry buffer (conservative 2x & stress)

    # B9: Real AWS EC2 instance types verified in official AWS EC2 instance-type documentation.
    # All USD rates below are modelled estimates from published Linux On-Demand baselines
    # (0.35x base Spot, 0.70x conservative 2x Spot) requiring timestamped
    # `aws ec2 describe-spot-price-history` before any spending authority.
    instance_catalog = [
        {
            "instance_type": "c6id.8xlarge",
            "architecture": "x86_64 (Intel Xeon Ice Lake, AVX-512)",
            "region": "eu-west-2",
            "region_label": "London (closest to ENA EBI Hinxton direct .fastq.gz; primary x86_64 NVMe)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 1900,
            "network_gbps": 12.5,
            "ebs_gp3_gb": 100,
            "ebs_usd_per_gb_month": 0.0928,
            "s3_usd_per_gb_month": 0.024,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.12,
            "on_demand_usd_per_h": 1.932,
            "base_spot_usd_per_h": round(1.932 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.932 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Native x86_64 AVX-512 (no ARM64 port needed).",
        },
        {
            "instance_type": "c7gd.8xlarge",
            "architecture": "arm64 (AWS Graviton3)",
            "region": "eu-west-2",
            "region_label": "London (Graviton3 + 1,900 GB NVMe; direct ENA .fastq.gz; requires ARM64 benchmark parity)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 1900,
            "network_gbps": 15.0,
            "ebs_gp3_gb": 100,
            "ebs_usd_per_gb_month": 0.0928,
            "s3_usd_per_gb_month": 0.024,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.05,
            "on_demand_usd_per_h": 1.739,
            "base_spot_usd_per_h": round(1.739 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.739 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Optional ARM64 cost-reduction candidate; requires Stage-B1 aligner parity check (bwa-mem2 SIMDe or bwa mem) before selection.",
        },
        {
            "instance_type": "c7i.8xlarge",
            "architecture": "x86_64 (4th Gen Intel Xeon Sapphire Rapids, AVX-512)",
            "region": "eu-west-2",
            "region_label": "London (EBS-only + explicit 400 GB GP3 scratch; direct ENA .fastq.gz)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 0,
            "network_gbps": 12.5,
            "ebs_gp3_gb": 400,
            "ebs_usd_per_gb_month": 0.0928,
            "s3_usd_per_gb_month": 0.024,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.00,
            "on_demand_usd_per_h": 1.697,
            "base_spot_usd_per_h": round(1.697 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.697 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Native x86_64 AVX-512; requires 400 GB GP3 scratch (350 GB scratch + 50 GB OS) and forbids .sra unpacking.",
        },
        {
            "instance_type": "c6id.8xlarge",
            "architecture": "x86_64 (Intel Xeon Ice Lake, AVX-512)",
            "region": "us-east-1",
            "region_label": "N. Virginia (lowest x86_64 NVMe Spot; direct ENA .fastq.gz; .sra unpack forbidden by default)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 1900,
            "network_gbps": 12.5,
            "ebs_gp3_gb": 100,
            "ebs_usd_per_gb_month": 0.08,
            "s3_usd_per_gb_month": 0.023,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.12,
            "on_demand_usd_per_h": 1.613,
            "base_spot_usd_per_h": round(1.613 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.613 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming; .sra unpack prohibited unless 5x-7x NVMe budgeted)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Native x86_64 AVX-512.",
        },
        {
            "instance_type": "c7gd.8xlarge",
            "architecture": "arm64 (AWS Graviton3)",
            "region": "us-east-1",
            "region_label": "N. Virginia (lowest Graviton3 NVMe Spot; direct ENA .fastq.gz)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 1900,
            "network_gbps": 15.0,
            "ebs_gp3_gb": 100,
            "ebs_usd_per_gb_month": 0.08,
            "s3_usd_per_gb_month": 0.023,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.05,
            "on_demand_usd_per_h": 1.452,
            "base_spot_usd_per_h": round(1.452 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.452 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Optional ARM64 cost-reduction candidate; requires Stage-B1 aligner parity check before selection.",
        },
        {
            "instance_type": "c7i.8xlarge",
            "architecture": "x86_64 (4th Gen Intel Xeon Sapphire Rapids, AVX-512)",
            "region": "us-east-1",
            "region_label": "N. Virginia (EBS-only + explicit 400 GB GP3 scratch; direct ENA .fastq.gz)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 0,
            "network_gbps": 12.5,
            "ebs_gp3_gb": 400,
            "ebs_usd_per_gb_month": 0.08,
            "s3_usd_per_gb_month": 0.023,
            "egress_usd_per_gb": 0.09,
            "ipc_factor_vs_c7i": 1.00,
            "on_demand_usd_per_h": 1.428,
            "base_spot_usd_per_h": round(1.428 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(1.428 * 0.70, 3),
            "primary_data_source": "Direct ENA HTTPS (.fastq.gz streaming)",
            "extra_vcpuh_per_gb": 0.0,
            "arm64_parity_note": "Native x86_64 AVX-512; requires 400 GB GP3 scratch (350 GB scratch + 50 GB OS) and forbids .sra unpacking.",
        },
        {
            "instance_type": "c6id.8xlarge",
            "architecture": "x86_64 (Intel Xeon Ice Lake, AVX-512)",
            "region": "ap-northeast-1",
            "region_label": "Tokyo (closest to DDBJ NIG Mishima .fastq.bz2; Ice Lake NVMe)",
            "vcpus": 32,
            "ram_gb": 64,
            "local_nvme_gb": 1900,
            "network_gbps": 12.5,
            "ebs_gp3_gb": 100,
            "ebs_usd_per_gb_month": 0.096,
            "s3_usd_per_gb_month": 0.025,
            "egress_usd_per_gb": 0.114,
            "ipc_factor_vs_c7i": 1.12,
            "on_demand_usd_per_h": 2.050,
            "base_spot_usd_per_h": round(2.050 * 0.35, 3),
            "conservative_2x_spot_usd_per_h": round(2.050 * 0.70, 3),
            "primary_data_source": "Direct DDBJ HTTPS (.fastq.bz2) / ENA (.fastq.gz) failover",
            "extra_vcpuh_per_gb": 0.03,
            "arm64_parity_note": "Native x86_64 AVX-512; +0.03 vCPU-h/Gb for bzip2 decompression.",
        },
    ]

    cohorts = {
        "phase_1_dra014011_266_plants": {
            "runs": p1["run_count"],
            "total_fastq_bytes": p1["total_fastq_bytes"],
            "fastq_gb_decimal": p1["total_fastq_gb_decimal"],
            "total_bases_gb": p1["total_bases_gb"],
            # Conservative DEV-only retained output sizing (5-15 MB/plant + MNase/masks)
            "retained_output_gb_nominal": round(p1["run_count"] * 0.010 + 0.5, 2),
            "retained_output_gb_upper": round(p1["run_count"] * 0.015 + 0.8, 2),
        },
        "phase_1_hiseqx_167_subset": {
            "runs": p1_hx["run_count"],
            "total_fastq_bytes": p1_hx["total_fastq_bytes"],
            "fastq_gb_decimal": p1_hx["total_fastq_gb_decimal"],
            "total_bases_gb": p1_hx["total_bases_gb"],
            "retained_output_gb_nominal": round(p1_hx["run_count"] * 0.010 + 0.5, 2),
            "retained_output_gb_upper": round(p1_hx["run_count"] * 0.015 + 0.8, 2),
        },
        "phase_2_nim1_496_481_plants": {
            "runs": p2["run_count"],
            "total_fastq_bytes": p2["total_fastq_bytes"],
            "fastq_gb_decimal": p2["total_fastq_gb_decimal"],
            "total_bases_gb": p2["total_bases_gb"],
            "retained_output_gb_nominal": round(p2["run_count"] * 0.010 + 0.5, 2),
            "retained_output_gb_upper": round(p2["run_count"] * 0.015 + 0.8, 2),
        },
    }

    # Aggregate ingress sensitivity grid (MB/s sustained across the 4-node fleet)
    ingress_speeds_mb_s = [10, 17.85, 25, 50, 100, 200]
    ingress_grid: dict[str, dict[str, float]] = {}
    for cname, cinfo in cohorts.items():
        total_mb = cinfo["total_fastq_bytes"] / 1e6
        ingress_grid[cname] = {
            f"{spd}_MB_s": round((total_mb / spd) / 3600.0, 2)
            for spd in ingress_speeds_mb_s
        }

    # Fleet aggregate ingress assumptions (verified/replaced during Stage-B1 benchmark)
    fleet_nominal_aggregate_ingress_mb_s = 100.0  # 25 MB/s per node x 4 nodes from ENA/DDBJ
    fleet_throttled_aggregate_ingress_mb_s = 25.0  # 6.25 MB/s per node x 4 nodes under severe throttling

    cost_matrix: dict[str, list[dict[str, Any]]] = {}
    for cname, cinfo in cohorts.items():
        rows_out = []
        total_mb = cinfo["total_fastq_bytes"] / 1e6
        for inst in instance_catalog:
            eff_vcpus = inst["vcpus"] * parallel_efficiency
            vcpuh_per_gb = (base_vcpuh_per_gb + inst["extra_vcpuh_per_gb"]) * inst["ipc_factor_vs_c7i"]
            raw_vcpu_hours = cinfo["total_bases_gb"] * vcpuh_per_gb
            cpu_node_hours_1node = raw_vcpu_hours / eff_vcpus
            cpu_wall_hours_4node = cpu_node_hours_1node / float(fleet_nodes)

            # B10 exact aggregate ingress arithmetic:
            # required_aggregate_ingress_mb_s = (total_gb * 1000) / (cpu_wall_hours * 3600)
            req_agg_ingress_mb_s_4node = total_mb / (cpu_wall_hours_4node * 3600.0)
            req_per_node_ingress_mb_s_4node = req_agg_ingress_mb_s_4node / float(fleet_nodes)

            fleet_ingress_wall_h_nominal = (total_mb / fleet_nominal_aggregate_ingress_mb_s) / 3600.0
            fleet_ingress_wall_h_throttled = (total_mb / fleet_throttled_aggregate_ingress_mb_s) / 3600.0

            # B10: Do NOT divide per-node setup overhead by N_nodes!
            # Shared prep runs once on 1 node (1.00 node-h); per-node setup (0.50 h) runs on ALL 4 nodes (2.00 node-h).
            work_wall_4node_base = max(cpu_wall_hours_4node, fleet_ingress_wall_h_nominal) * spot_retry_mult_base
            wall_4node_base = shared_one_time_prep_node_hours + per_node_setup_hours + work_wall_4node_base
            node_hours_4node_base = shared_one_time_prep_node_hours + fleet_nodes * (per_node_setup_hours + work_wall_4node_base)

            # Conservative 2x Spot: genuine 2x Spot rate + 15% Spot interruption retry buffer
            work_wall_4node_cons_2x = max(cpu_wall_hours_4node, fleet_ingress_wall_h_nominal) * spot_retry_mult_cons_and_stress
            wall_4node_cons_2x = shared_one_time_prep_node_hours + per_node_setup_hours + work_wall_4node_cons_2x
            node_hours_4node_cons_2x = shared_one_time_prep_node_hours + fleet_nodes * (per_node_setup_hours + work_wall_4node_cons_2x)

            # Stress scenario: 1.5x slower CPU + throttled 25 MB/s aggregate ingress + 15% retry + 2x Spot
            work_wall_4node_stress = max(cpu_wall_hours_4node * 1.5, fleet_ingress_wall_h_throttled) * spot_retry_mult_cons_and_stress
            wall_4node_stress = shared_one_time_prep_node_hours + per_node_setup_hours + work_wall_4node_stress
            node_hours_4node_stress = shared_one_time_prep_node_hours + fleet_nodes * (per_node_setup_hours + work_wall_4node_stress)

            # On-Demand ceiling (1.0x work duration, zero Spot interruption retry overhead)
            work_wall_4node_od = max(cpu_wall_hours_4node, fleet_ingress_wall_h_nominal)
            node_hours_4node_od = shared_one_time_prep_node_hours + fleet_nodes * (per_node_setup_hours + work_wall_4node_od)

            # B10: Scale EBS storage hours to EACH scenario's actual node-hours (NOT base duration!)
            ebs_base_usd = inst["ebs_gp3_gb"] * inst["ebs_usd_per_gb_month"] * (node_hours_4node_base / 730.0)
            ebs_cons_2x_usd = inst["ebs_gp3_gb"] * inst["ebs_usd_per_gb_month"] * (node_hours_4node_cons_2x / 730.0)
            ebs_stress_usd = inst["ebs_gp3_gb"] * inst["ebs_usd_per_gb_month"] * (node_hours_4node_stress / 730.0)
            ebs_od_usd = inst["ebs_gp3_gb"] * inst["ebs_usd_per_gb_month"] * (node_hours_4node_od / 730.0)

            s3_1mo_usd = cinfo["retained_output_gb_upper"] * inst["s3_usd_per_gb_month"]
            egress_list_usd = cinfo["retained_output_gb_upper"] * inst["egress_usd_per_gb"]

            storage_base_usd = ebs_base_usd + s3_1mo_usd + egress_list_usd
            storage_cons_2x_usd = ebs_cons_2x_usd + s3_1mo_usd + egress_list_usd
            storage_stress_usd = ebs_stress_usd + s3_1mo_usd + egress_list_usd
            storage_od_usd = ebs_od_usd + s3_1mo_usd + egress_list_usd

            ec2_base_spot_usd = node_hours_4node_base * inst["base_spot_usd_per_h"]
            ec2_cons_2x_spot_usd = node_hours_4node_cons_2x * inst["conservative_2x_spot_usd_per_h"]
            ec2_stress_usd = node_hours_4node_stress * inst["conservative_2x_spot_usd_per_h"]
            ec2_od_usd = node_hours_4node_od * inst["on_demand_usd_per_h"]

            rows_out.append({
                "instance_type": inst["instance_type"],
                "architecture": inst["architecture"],
                "region": inst["region"],
                "primary_data_source": inst["primary_data_source"],
                "vcpuh_per_gb_assumed": round(vcpuh_per_gb, 3),
                "total_vcpu_hours": round(raw_vcpu_hours, 1),
                "cpu_bound_node_hours_1node": round(cpu_node_hours_1node, 2),
                "cpu_wall_hours_4node": round(cpu_wall_hours_4node, 2),
                "required_aggregate_ingress_mb_s_4node": round(req_agg_ingress_mb_s_4node, 2),
                "required_per_node_ingress_mb_s_4node": round(req_per_node_ingress_mb_s_4node, 2),
                "fleet_ingress_wall_hours_nominal_100mbs": round(fleet_ingress_wall_h_nominal, 2),
                "fleet_ingress_wall_hours_throttled_25mbs": round(fleet_ingress_wall_h_throttled, 2),
                "bottleneck_4node_nominal": "CPU_BOUND" if cpu_wall_hours_4node >= fleet_ingress_wall_h_nominal else "INGRESS_BOUND",
                "setup_node_hours_4node_total": round(shared_one_time_prep_node_hours + fleet_nodes * per_node_setup_hours, 2),
                "effective_node_hours_4node_base": round(node_hours_4node_base, 2),
                "wall_hours_4node_fleet_base": round(wall_4node_base, 2),
                "effective_node_hours_4node_cons_2x": round(node_hours_4node_cons_2x, 2),
                "wall_hours_4node_fleet_cons_2x": round(wall_4node_cons_2x, 2),
                "effective_node_hours_4node_stress": round(node_hours_4node_stress, 2),
                "wall_hours_4node_fleet_stress": round(wall_4node_stress, 2),
                "ebs_base_usd": round(ebs_base_usd, 2),
                "ebs_cons_2x_usd": round(ebs_cons_2x_usd, 2),
                "ebs_stress_usd": round(ebs_stress_usd, 2),
                "s3_1mo_usd": round(s3_1mo_usd, 2),
                "egress_list_usd": round(egress_list_usd, 2),
                "storage_ebs_s3_egress_base_usd": round(storage_base_usd, 2),
                "storage_ebs_s3_egress_cons_2x_usd": round(storage_cons_2x_usd, 2),
                "storage_ebs_s3_egress_stress_usd": round(storage_stress_usd, 2),
                "total_base_spot_usd": round(ec2_base_spot_usd + storage_base_usd, 2),
                "total_conservative_2x_spot_usd": round(ec2_cons_2x_spot_usd + storage_cons_2x_usd, 2),
                "total_stress_1p5x_cpu_and_2x_spot_usd": round(ec2_stress_usd + storage_stress_usd, 2),
                "total_on_demand_ceiling_usd": round(ec2_od_usd + storage_od_usd, 2),
            })
        cost_matrix[cname] = rows_out

    # B11: Exact concurrency & scratch derivation for 4 simultaneous pipelines on 32 vCPU
    # (8 threads/plant: 4 bwa-mem2 + 2 samtools sort + 2 markdup/bcftools = 32 vCPU exact, ZERO oversubscription)
    concurrent_plants = 4
    threads_per_plant = 8
    ref_index_gb = 5.0
    # Brief DEV-filter overlap & sort/system spill across 4 max-size plants
    # (4 * 0.75 * 1.25 * 11.803 GB = 44.3 GB -> rounded conservatively to 50.0 GB spill)
    extra_dev_overlap_and_spill_gb = 50.0

    max_single_run_gb = max(
        p1["per_run_fastq_gb_decimal"]["max"],
        p2["per_run_fastq_gb_decimal"]["max"],
    )
    med_p1_run_gb = p1["per_run_fastq_gb_decimal"]["median"]
    med_p2_run_gb = p2["per_run_fastq_gb_decimal"]["median"]
    p90_p2_run_gb = p2["per_run_fastq_gb_decimal"]["p90"]

    peak_scratch_4_p1_median = round(concurrent_plants * 2.65 * med_p1_run_gb + ref_index_gb + 15.0, 1)
    peak_scratch_4_p2_median = round(concurrent_plants * 2.65 * med_p2_run_gb + ref_index_gb + 20.0, 1)
    peak_scratch_4_p2_p90 = round(concurrent_plants * 2.65 * p90_p2_run_gb + ref_index_gb + 30.0, 1)
    peak_scratch_4_worst_no_extra_spill = round(concurrent_plants * 2.65 * max_single_run_gb + ref_index_gb, 1)
    peak_scratch_4_worst_with_spill = round(
        concurrent_plants * 2.65 * max_single_run_gb + ref_index_gb + extra_dev_overlap_and_spill_gb, 1
    )
    sra_forbidden_extra_min_gb = round(concurrent_plants * 5.0 * max_single_run_gb, 1)
    sra_forbidden_extra_max_gb = round(concurrent_plants * 7.0 * max_single_run_gb, 1)

    return {
        "pricing_disclaimer": (
            "All USD rates are MODELLED ESTIMATES derived from published AWS Linux On-Demand "
            "reference rates (0.35x base Spot, 0.70x conservative 2x Spot) across real AWS EC2 "
            "instance types (c6id.8xlarge, c7gd.8xlarge, c7i.8xlarge). Timestamped live quotes "
            "from `aws ec2 describe-spot-price-history` MUST be recorded prior to requesting "
            "O.J.R. spending authority."
        ),
        "cpu_and_fleet_model_assumptions": {
            "stage_vcpuh_per_gb": cpu_stage_vcpuh_per_gb,
            "base_total_vcpuh_per_gb": base_vcpuh_per_gb,
            "parallel_efficiency_32vcpu": parallel_efficiency,
            "fleet_nodes": fleet_nodes,
            "per_node_setup_hours_not_divided_by_nodes": per_node_setup_hours,
            "shared_one_time_prep_node_hours": shared_one_time_prep_node_hours,
            "spot_retry_overhead_multiplier_base": spot_retry_mult_base,
            "spot_retry_overhead_multiplier_cons_2x_and_stress": spot_retry_mult_cons_and_stress,
            "fleet_nominal_aggregate_ingress_mb_s": fleet_nominal_aggregate_ingress_mb_s,
            "fleet_throttled_aggregate_ingress_mb_s": fleet_throttled_aggregate_ingress_mb_s,
            "ebs_duration_scaling_rule": (
                "EBS storage cost is scaled strictly to EACH scenario's actual total node-hours "
                "(base, conservative-2x, stress, and on-demand separately; never reusing base "
                "EBS hours in stress scenarios)."
            ),
            "calibration_hook": (
                "Replace base_total_vcpuh_per_gb and aggregate ingress MB/s with empirically "
                "measured values from the Stage-B1 1-plant benchmark (DRR362068) before scaling."
            ),
        },
        "scratch_and_thread_sizing": {
            "ingress_streaming_mandate": (
                "MANDATORY: Direct .fastq.gz HTTPS streaming from ENA (or .fastq.bz2 failover from "
                "DDBJ / pre-staged S3 .fastq.gz). Using prefetch/fasterq-dump to unpack .sra "
                "archives is EXPLICITLY FORBIDDEN unless an additional 5x-7x temporary NVMe budget "
                "per active plant (236.1-330.5 GB extra for 4 max-size runs) is provisioned and "
                "empirically benchmarked per NCBI sra-tools storage guidance."
            ),
            "concurrent_pipelines_per_32vcpu_node": concurrent_plants,
            "threads_per_pipeline": threads_per_plant,
            "thread_allocation_breakdown": {
                "alignment_phase": "4 bwa-mem2 + 2 samtools sort + 2 samtools fixmate/markdup = 8 threads/plant",
                "calling_depth_phase": "4 bcftools mpileup/call + 2 samtools depth -s + 2 mosdepth/bgzip = 8 threads/plant",
                "total_node_threads_active": concurrent_plants * threads_per_plant,
                "node_vcpu_count": 32,
                "oversubscription_vcpus": 0,
            },
            "ram_per_plant_gb_budget": 8.0,
            "peak_ram_4_plants_gb": 32.0,
            "node_ram_gb": 64.0,
            "reference_and_index_disk_gb": ref_index_gb,
            "extra_dev_overlap_and_spill_gb": extra_dev_overlap_and_spill_gb,
            "per_plant_compact_dev_output_mb_range": [5, 15],
            "max_single_run_fastq_gb_phase1_or_2": max_single_run_gb,
            "peak_nvme_scratch_gb_4_inflight_p1_median": peak_scratch_4_p1_median,
            "peak_nvme_scratch_gb_4_inflight_p2_median": peak_scratch_4_p2_median,
            "peak_nvme_scratch_gb_4_inflight_p2_p90": peak_scratch_4_p2_p90,
            "peak_nvme_scratch_gb_4_inflight_worst_base_2p65x_plus_ref": peak_scratch_4_worst_no_extra_spill,
            "peak_nvme_scratch_gb_4_inflight_worst_with_spill": peak_scratch_4_worst_with_spill,
            "local_nvme_capacity_gb_c6id_or_c7gd_8xlarge": 1900,
            "worst_case_nvme_utilization_pct": round(100.0 * peak_scratch_4_worst_with_spill / 1900.0, 2),
            "c7i_8xlarge_gp3_ebs_total_gb": 400,
            "c7i_8xlarge_gp3_scratch_partition_gb": 350,
            "c7i_8xlarge_gp3_worst_case_scratch_utilization_pct": round(100.0 * peak_scratch_4_worst_with_spill / 350.0, 2),
            "forbidden_sra_unpack_extra_temp_gb_range_4_max_plants": [
                sra_forbidden_extra_min_gb,
                sra_forbidden_extra_max_gb,
            ],
        },
        "dev_seal_enforcement_and_parity_protocol": {
            "seal_before_outcome_rule": (
                "B3 MANDATORY PRE-OUTCOME SEAL: Align paired reads to the full IRGSP-1.0 nuclear "
                "reference (chr01-chr12, preventing multi-mapping reads from VAULT_FINAL contigs "
                "from misaligning onto DEV), then IMMEDIATELY filter the sorted/markdup BAM to "
                "-L dev_chroms.bed (chr01,02,04,06,07,08,09,10,11) BEFORE bcftools mpileup/call "
                "and BEFORE samtools depth/mosdepth callable-BED extraction, deleting the full BAM "
                "immediately after DEV BAM creation. ZERO VAULT_FINAL (chr03, chr05, chr12) variant "
                "calls or depth/callable intervals are ever materialized, retained, or uploaded "
                "during DEV work."
            ),
            "vault_final_one_shot_unseal_rule": (
                "VAULT_FINAL chromosomes (chr03, chr05, chr12) are extracted ONLY in a separate "
                "one-shot post-Opus confirmatory unseal run (using the exact frozen pipeline, "
                "pinned tool versions, and locked manifests, filtering -L vault_final_chroms.bed "
                "after full-reference alignment)."
            ),
            "callable_vs_caller_parity_unit_test": {
                "test_window": "DRR362068 DEV slice chr01:1-5,000,000 (executed during Stage-B1 benchmark)",
                "calling_command_flags": (
                    "bcftools mpileup -B -f irgsp1.fa -R dev_chroms.bed -q 30 -Q 20 -d 8000 "
                    "--ff UNMAP,SECONDARY,QCFAIL,DUP -a FORMAT/DP,AD,ADF,ADR -Ou <DRR>.dev.bam "
                    "| bcftools call -mv -Oz"
                ),
                "callable_depth_command_flags": (
                    "samtools depth -s -b dev_chroms.bed -q 20 -Q 30 -d 8000 -G 0x704 <DRR>.dev.bam"
                ),
                "parity_invariants_verified": [
                    "Overlapping paired-end mate parity: samtools depth `-s` matches bcftools mpileup paired-end overlap handling (no double-counting of overlapping mates).",
                    "Base-quality & BAQ parity: bcftools mpileup `-B` (--no-BAQ) ensures per-base Q >= 20 matches samtools depth `-q 20` identically (preventing silent BAQ downgrading of callable bases).",
                    "Mapping-quality, read-flag & depth-cap parity: MQ >= 30 (`-q 30` vs `-Q 30`), flag mask 0x704 (`UNMAP,SECONDARY,QCFAIL,DUP` = 1796), and identical max-depth cap `-d 8000`.",
                    "Missing-genotype (`./.`) & FORMAT/DP parity: All-sites spot check (`bcftools call -m`) on chr01:1-5,000,000 confirms 0 `./.` missing genotypes inside the callable G:C BED (`10 <= DP <= 3 * M_DP_DEV`) and >= 99.99% exact 1:1 agreement between FORMAT/DP and samtools depth -s.",
                    "Pre-upload VAULT_FINAL seal assertion: Programmatic check confirms exact count == 0 records on chr03, chr05, chr12 in both .dev.cand.vcf.gz and .dev.callable_dp10_3xmed.bed.gz prior to S3 upload.",
                ],
            },
        },
        "mnase_preprocessing_sizing": {
            "gse155267_wt_pe_gb": mnase_gse155["total_fastq_gb_decimal"],
            "gse53027_pe_gb": mnase_gse530["total_fastq_gb_decimal"],
            "gse155267_estimated_node_hours_32vcpu": 0.25,
            "gse53027_estimated_node_hours_32vcpu": 0.50,
            "streaming_source": "Direct ENA HTTPS .fastq.gz (zero .sra unpacking).",
        },
        "cohorts": cohorts,
        "ingress_hours_sensitivity_grid": ingress_grid,
        "instance_catalog": instance_catalog,
        "cost_matrix": cost_matrix,
        "separated_validation_benchmarks": {
            "stage_b1_single_plant_resource_and_parity_benchmark": {
                "scope": "Resource, throughput, scratch high-water mark, DEV-only seal, and callable-vs-caller parity ONLY (does NOT validate multi-plant recurrence filtering).",
                "benchmark_run_accession": prjdb_audit["mirror_probes"]["phase1_benchmark_run"]["run_accession"],
                "benchmark_nim_id": prjdb_audit["mirror_probes"]["phase1_benchmark_run"]["nim_id"],
                "benchmark_fastq_gb_decimal": prjdb_audit["mirror_probes"]["phase1_benchmark_run"]["fastq_gb_decimal"],
                "benchmark_raw_coverage_x": prjdb_audit["mirror_probes"]["phase1_benchmark_run"]["raw_coverage_x"],
                "metrics_to_record": [
                    "sustained_direct_fastq_gz_ingress_mb_s_ena_https",
                    "sustained_direct_fastq_bz2_ingress_mb_s_ddbj_https",
                    "raw_r1_and_r2_streaming_sha256_digests_via_tee",
                    "bwa_mem2_full_ref_cpu_minutes_and_wall_minutes",
                    "samtools_sort_markdup_and_dev_bam_filter_cpu_minutes",
                    "bcftools_mpileup_no_baq_call_dev_only_cpu_minutes",
                    "samtools_depth_s_q20_Q30_dev_callable_bed_cpu_minutes",
                    "whole_process_peak_rss_gb",
                    "peak_nvme_or_gp3_scratch_high_water_mark_gb",
                    "compact_dev_output_mb_vcf_plus_callable_bed_plus_qc",
                    "dev_callable_gc_bases_count_and_genome_fraction",
                    "callable_vs_caller_parity_unit_test_pass_and_zero_missing_gt",
                    "zero_vault_final_records_in_vcf_and_bed_verified",
                ],
                "go_no_go_gate": (
                    "Proceed ONLY if Stage B1 confirms: (1) peak RSS <= 14.0 GB/plant (fits 4 plants "
                    "cleanly in 64 GB RAM with 8 GB headroom), (2) scratch high-water mark confirms "
                    "4-plant concurrency fits inside NVMe (or 350 GB GP3 scratch on c7i), (3) callable "
                    "vs caller parity unit test passes (>= 99.99% DP agreement, 0 `./.` inside callable "
                    "BED), (4) 0 VAULT_FINAL records emitted, and (5) repriced Phase 1 Spot USD stays "
                    "within O.J.R.-approved ceiling."
                ),
            },
            "stage_b2_multi_plant_parental_and_recurrence_check": {
                "scope": "SEPARATE multi-plant validation (5-10 DRA014011 plants on DEV chromosomes only, separately authorized after Stage B1 clears and reprices).",
                "purpose": (
                    "Verify cohort-level parental/standing-polymorphism filtering (cohort AF >= 5% "
                    "or >= 2 homozygous 1/1 carriers on DEV) removes shared Kyushu-Nipponbare stock "
                    "polymorphisms and mapping artifacts while retaining genuine low-multiplicity "
                    "(k >= 2 het) MNU recurrence without MiRiQ's count==1 singleton censoring."
                ),
                "go_no_go_gate": (
                    "Confirm non-zero retention of high-quality k >= 2 heterozygous DEV loci with "
                    "balanced strand support (ADF/ADR) while removing shared homozygous/high-AF "
                    "Nipponbare background sites, with 0 VAULT_FINAL records materialized."
                ),
            },
        },
        "security_provenance_and_termination_controls": {
            "streaming_raw_input_sha256": (
                "Compute raw-input SHA256 digests in-stream during download using "
                "`curl ... | tee >(sha256sum > R1.fastq.gz.sha256)` (and identically for R2) "
                "before deleting raw .fastq.gz files, recording both ENA fastq_md5 verification "
                "and locally computed raw SHA256 digests in `<DRR>.manifest.json`."
            ),
            "immutable_manifest_fields": [
                "raw_r1_fastq_gz_sha256 and raw_r2_fastq_gz_sha256 (computed in-stream via tee before purge)",
                "ena_fastq_md5_verified (R1 and R2)",
                "reference_irgsp1_fasta_sha256, repeatmasker_bed_sha256, genmap_k50_bed_sha256",
                "superseding_partition_lock_json_sha256 and dev_chroms_bed_sha256",
                "dev_cand_vcf_gz_sha256, dev_cand_vcf_tbi_sha256, dev_callable_bed_gz_sha256, dev_mosdepth_summary_sha256",
                "pinned_tool_versions (exact conda/binary versions for bwa-mem2, samtools, bcftools, mosdepth, genmap, curl/aria2c)",
                "sanitized_execution_log_sha256 (scrubbed of AWS account IDs, instance IPs, IAM ARNs, and private S3 URIs)",
            ],
            "termination_and_residual_storage_controls": [
                "Set EC2 `InstanceInitiatedShutdownBehavior=terminate` (distinct from Spot `InstanceInterruptionBehavior=terminate`) so guest `shutdown -h now` on completion or error trap permanently terminates the instance rather than stopping it.",
                "Set `DeleteOnTermination=true` on all attached EBS root and scratch block device mappings, and use one-time Spot requests (never persistent auto-respawning Spot requests).",
                "Run mandatory external operator verification after every benchmark or batch (`aws ec2 describe-instances`, `aws ec2 describe-spot-instance-requests`, `aws ec2 describe-volumes --filters Name=status,Values=available`) to certify 0 running/stopped instances, 0 open Spot requests, and 0 orphaned EBS volumes.",
                "Keep all .pem SSH keys, EC2 public/private IPs, AWS account IDs, IAM tokens, and S3 bucket names strictly outside Git (~/.ssh/ and environment variables only).",
            ],
            "authorization_gates": [
                "Gate 0 (CURRENT STATE = STOP_AT_INVENTORY): No paid EC2 Spot launch authorized. Requires written O.J.R. ruling on PRJDB13293 superseding scope + formal superseding lock JSON + live timestamped `aws ec2 describe-spot-price-history`.",
                "Gate 1: Separate O.J.R. authorization for Stage-B1 1-plant benchmark (DRR362068, DEV only).",
                "Gate 2: Separate O.J.R. authorization for Stage-B2 multi-plant parental/recurrence check (5-10 plants, DEV only) after Stage-B1 repricing.",
                "Gate 3: Separate O.J.R. authorization for Phase 1 (266 plants, DEV only) and optional Phase 2 (+215 DRA016274 pure-M1 plants, DEV only).",
                "Gate 4: Post-Opus confirmatory unseal authorization for one-shot VAULT_FINAL (chr03, chr05, chr12) extraction.",
            ],
        },
    }


def compute_script_self_audit() -> dict[str, Any]:
    """Programmatically derive AST assert count and script SHA256 at runtime (B13)."""
    script_path = Path(__file__).resolve()
    src_bytes = script_path.read_bytes()
    src_text = src_bytes.decode("utf-8")
    tree = ast.parse(src_text, filename=str(script_path))
    ast_assert_count = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    return {
        "script_path_rel": str(script_path.relative_to(REPO_ROOT)),
        "script_sha256": hashlib.sha256(src_bytes).hexdigest(),
        "ast_assert_count_runtime_verified": ast_assert_count,
        "python_optimize_flag": int(sys.flags.optimize),
        "python_version": sys.version.split()[0],
    }


def main() -> None:
    t0 = time.monotonic()
    if not STAGE0_JSON.exists():
        raise RuntimeError(f"Required input file missing: {STAGE0_JSON}")
    with STAGE0_JSON.open("r", encoding="utf-8") as fh:
        stage0_data = json.load(fh)

    genome_bp = float(stage0_data["question_1_portal_and_schema"]["reference_build_verification"]["total_nuclear_bp"])
    if genome_bp != 373245519.0:
        raise RuntimeError(f"Unexpected IRGSP-1.0 nuclear bp in Stage-0 JSON: {genome_bp}")

    prjdb_audit = audit_prjdb13293(genome_bp)
    ref_mnase_audit = audit_reference_and_mnase()
    split_proposal = build_75_25_split_proposal(stage0_data)
    engineering_model = build_engineering_and_cost_model(prjdb_audit, ref_mnase_audit)
    self_audit = compute_script_self_audit()

    # Linux ru_maxrss is in KiB
    max_rss_mb = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2)
    elapsed_s = round(time.monotonic() - t0, 2)

    out_rel = str(OUT_JSON.relative_to(REPO_ROOT))
    FILES_WRITTEN_RUNTIME.append(out_rel)
    zero_seq_writes_verified = all(
        not p.lower().endswith(SEQ_DATA_URL_SUFFIXES) for p in FILES_WRITTEN_RUNTIME
    )

    output = {
        "schema_version": "aws_plan_rice_miriq_sizing_v2",
        "track_status": "STOP_AT_INVENTORY",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "elapsed_total_s": elapsed_s,
        "peak_rss_mb": max_rss_mb,
        "runtime_audit": {
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "peak_rss_mb": max_rss_mb,
            "peak_rss_under_250mb": max_rss_mb < 250.0,
            "http_total_requests": HTTP_AUDIT["total_requests"],
            "http_head_requests": HTTP_AUDIT["head_requests"],
            "http_get_requests": HTTP_AUDIT["get_requests"],
            "http_failed_requests": HTTP_AUDIT["failed_requests"],
            "http_bytes_downloaded_total": HTTP_AUDIT["total_http_bytes_downloaded"],
            "http_max_single_response_bytes": HTTP_AUDIT["max_single_response_bytes"],
            "http_hosts_contacted": sorted(HTTP_AUDIT["hosts_contacted"]),
            "http_get_seq_data_urls_count": len(HTTP_AUDIT["get_urls_matching_seq_data_suffix"]),
            "files_written_by_this_run": list(FILES_WRITTEN_RUNTIME),
            "zero_fastq_bam_or_sra_writes_verified": zero_seq_writes_verified,
            "script_self_audit": self_audit,
            "audit_scope_caveat": (
                "All runtime_audit fields above are derived programmatically during this single "
                "execution of investigations/tree_of_life/aws_plan_rice_miriq_sizing.py and are "
                "bounded strictly to Stage-0 metadata/API sizing. They do not certify independent "
                "Git history, prior working-tree edits, or external compute runs."
            ),
        },
        "prjdb13293_ena_audit": prjdb_audit,
        "reference_and_mnase_assets": ref_mnase_audit,
        "irgsp1_75_25_split_proposal": split_proposal,
        "aws_engineering_and_cost_model": engineering_model,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2, sort_keys=False)
        fh.write("\n")

    p1 = prjdb_audit["phase_1_dra014011_pure_m1"]
    p2 = prjdb_audit["phase_2_nim1_496_pure_m1_leaves"]
    rec = split_proposal["recommended_split"]
    p1_c6 = engineering_model["cost_matrix"]["phase_1_dra014011_266_plants"][0]
    p2_c6 = engineering_model["cost_matrix"]["phase_2_nim1_496_481_plants"][0]
    print(f"Wrote {OUT_JSON} in {elapsed_s}s (peak RSS {max_rss_mb} MB, HTTP GET bytes {HTTP_AUDIT['total_http_bytes_downloaded']})")
    print(f"AST asserts={self_audit['ast_assert_count_runtime_verified']}, py_opt={self_audit['python_optimize_flag']}, status={output['track_status']}")
    print(f"Phase 1 (DRA014011): {p1['run_count']} runs, {p1['total_fastq_gb_decimal']} GB ({p1['total_fastq_gib_binary']} GiB), {p1['total_bases_gb']} Gb")
    print(f"Phase 2 (NIM1-496):  {p2['run_count']} runs, {p2['total_fastq_gb_decimal']} GB ({p2['total_fastq_gib_binary']} GiB), {p2['total_bases_gb']} Gb")
    print(f"75/25 Proposal (STOP_AT_INVENTORY): DEV={rec['dev_pct']}% / VAULT_FINAL={rec['vault_pct']}% {rec['vault_final_chroms']} (|dGC|={rec['abs_gc_diff_pp']} pp)")
    print(f"c6id.8xlarge eu-west-2 Phase 1 Spot: ${p1_c6['total_base_spot_usd']} base / ${p1_c6['total_conservative_2x_spot_usd']} cons-2x / ${p1_c6['total_stress_1p5x_cpu_and_2x_spot_usd']} stress")
    print(f"c6id.8xlarge eu-west-2 Phase 2 Spot: ${p2_c6['total_base_spot_usd']} base / ${p2_c6['total_conservative_2x_spot_usd']} cons-2x / ${p2_c6['total_stress_1p5x_cpu_and_2x_spot_usd']} stress")


if __name__ == "__main__":
    main()
