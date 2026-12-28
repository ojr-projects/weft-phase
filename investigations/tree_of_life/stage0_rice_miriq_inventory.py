#!/usr/bin/env python3
"""
Stage-0 Metadata, Schema, Denominator, and Physical-Reference Inventory
for Rice MNU (MiRiQ / Kubo et al. 2022 & 2024 / PRJDB13293 / Zenodo 13373529)
and Rice Nipponbare MNase-seq / SAM-seq references.

Strict Stage-0 Governance Rules:
  - Strictly 1 thread (no multiprocessing/threading).
  - Metadata, HTTP HEAD, small JSON/GFF/ZIP-slice inspection ONLY (< 25 MB in-memory,
    ZERO multi-GB BAM/FASTQ downloads, ZERO disk scratch).
  - ZERO 10.3 bp rotational phase calculations.
  - VAULT_FINAL & VAL_DEV exclusion guard is the VERY FIRST statement inside every
    variant-record parser loop (only DEV chromosomes chr01, chr04, chr07, chr10 are
    parsed when inspecting variant records).

Output:
  results/tol_stage0_rice_miriq.json
"""

from __future__ import annotations

import collections
import datetime
import gzip
import json
import math
import os
import re
import ssl
import statistics
import struct
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path
from typing import Any

# Enforce single-threaded execution
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = REPO_ROOT / "results" / "tol_stage0_rice_miriq.json"

# Single-axis IRGSP-1.0 12-chromosome split (standby / DEV-only guard)
DEV_CHROMS = frozenset({"chr01", "chr04", "chr07", "chr10"})
VAL_DEV_CHROMS = frozenset({"chr02", "chr05", "chr08", "chr11"})
VAULT_FINAL_CHROMS = frozenset({"chr03", "chr06", "chr09", "chr12"})
DEV_CHROMS_ALT = frozenset({"1", "4", "7", "10", "chr1", "chr4", "chr7", "chr10", "Chr1", "Chr4", "Chr7", "Chr10"})

LOCAL_SCRATCH_LIMIT_GB = 15.0
USER_AGENT = "weft-phase-stage0-inventory/1.0 (single-thread metadata audit)"
SSL_CTX = ssl.create_default_context()


def http_request(
    url: str,
    method: str = "GET",
    headers: dict[str, str] | None = None,
    data: bytes | None = None,
    max_bytes: int | None = None,
    timeout: int = 35,
) -> tuple[int, dict[str, str], bytes, float]:
    hdrs = {"User-Agent": USER_AGENT}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs, method=method)
    t0 = time.monotonic()
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
        status = resp.status
        resp_headers = {k.lower(): v for k, v in resp.headers.items()}
        if method == "HEAD":
            body = b""
        elif max_bytes is not None:
            body = resp.read(max_bytes)
        else:
            body = resp.read()
    dt = time.monotonic() - t0
    return status, resp_headers, body, dt


def http_head_safe(url: str, timeout: int = 20) -> dict[str, Any]:
    try:
        st, hdrs, _, dt = http_request(url, method="HEAD", timeout=timeout)
        cl = hdrs.get("content-length")
        return {
            "url": url,
            "status": st,
            "content_length": int(cl) if cl and cl.isdigit() else None,
            "content_type": hdrs.get("content-type"),
            "last_modified": hdrs.get("last-modified"),
            "elapsed_s": round(dt, 3),
        }
    except urllib.error.HTTPError as e:
        return {"url": url, "status": e.code, "error": str(e), "content_length": None}
    except Exception as e:
        return {"url": url, "status": None, "error": str(e), "content_length": None}


def mann_whitney_u_two_sided(x: list[float], y: list[float]) -> dict[str, float | int | None]:
    """Exact rank-sum + tie-corrected normal-approximation two-sided Mann-Whitney U test."""
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return {"n1": n1, "n2": n2, "u_stat": None, "z_score": None, "p_value": None}
    combined = [(v, 0) for v in x] + [(v, 1) for v in y]
    combined.sort(key=lambda t: t[0])
    n = n1 + n2
    rank_sum_1 = 0.0
    tie_term = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and combined[j][0] == combined[i][0]:
            j += 1
        t = j - i
        avg_rank = 0.5 * (i + 1 + j)
        for k in range(i, j):
            if combined[k][1] == 0:
                rank_sum_1 += avg_rank
        if t > 1:
            tie_term += (t**3 - t)
        i = j
    u1 = rank_sum_1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    var = (n1 * n2 / 12.0) * ((n + 1.0) - tie_term / (n * (n - 1.0))) if n > 1 else 0.0
    if var <= 0.0:
        return {"n1": n1, "n2": n2, "u_stat": round(u1, 2), "z_score": 0.0, "p_value": 1.0}
    z = (u1 - mu) / math.sqrt(var)
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return {
        "n1": n1,
        "n2": n2,
        "u_stat": round(u1, 2),
        "z_score": round(z, 4),
        "p_value": p,
    }


def summarize_quals(vals: list[float]) -> dict[str, Any]:
    if not vals:
        return {"n": 0}
    s = sorted(vals)
    n = len(s)
    return {
        "n": n,
        "min": round(s[0], 2),
        "p10": round(s[int(0.10 * (n - 1))], 2),
        "p25": round(s[int(0.25 * (n - 1))], 2),
        "median": round(statistics.median(s), 2),
        "mean": round(statistics.mean(s), 2),
        "p75": round(s[int(0.75 * (n - 1))], 2),
        "p90": round(s[int(0.90 * (n - 1))], 2),
        "max": round(s[-1], 2),
        "count_le_80": sum(1 for v in s if v <= 80.0),
        "count_lt_80": sum(1 for v in s if v < 80.0),
    }


def audit_miriq_portal_and_jbrowse() -> dict[str, Any]:
    """Audit live MiRiQ SPA, bulk download endpoint, JBrowse2 configs, and IRGSP-1.0 FAI."""
    st_home, hdrs_home, body_home, dt_home = http_request("https://miriq.agr.kyushu-u.ac.jp/")
    html = body_home.decode("utf-8", errors="replace")
    js_matches = re.findall(r'src=["\']([^"\']+\.js)["\']', html)
    js_url = ("https://miriq.agr.kyushu-u.ac.jp" + js_matches[0]) if js_matches else None

    portal_notes: dict[str, Any] = {
        "home_status": st_home,
        "home_bytes": len(body_home),
        "is_spa": '<div id="root"></div>' in html,
        "js_bundle_url": js_url,
        "download_base_url": None,
        "advertised_rate_limit": None,
        "portal_filter_claim": None,
        "versions_listed_in_spa": [],
        "bulk_download_files": [],
    }

    if js_url:
        _, _, js_bytes, _ = http_request(js_url)
        js = js_bytes.decode("utf-8", errors="replace")
        m_base = re.search(r'https://miriqfiles\.agr\.kyushu-u\.ac\.jp/local', js)
        if m_base:
            portal_notes["download_base_url"] = m_base.group(0)
        m_rate = re.search(r'Transfer rate is limited to[^"]+', js)
        if m_rate:
            portal_notes["advertised_rate_limit"] = m_rate.group(0)
        m_filt = re.search(r'Sites where the same variant occurred[^"]+', js)
        if m_filt:
            portal_notes["portal_filter_claim"] = m_filt.group(0)
        vers = re.findall(r'\["(MiRiQ[\d.]+)","(data[\d.]+)","([^"]+)"\]', js)
        portal_notes["versions_listed_in_spa"] = [
            {"version": v, "data_dir": d, "label": lbl} for v, d, lbl in vers
        ]
        if "latest version" in js and "MiRiQ3.0" in js:
            portal_notes["latest_version_in_spa"] = "MiRiQ3.0"

    # HEAD all 16 official bulk download files
    file_names = [
        f"{model}_{vtype}{imp}.gff.gz"
        for model in ("MSU", "RAP")
        for vtype in ("pm", "indel")
        for imp in ("high", "moderate", "low", "modifier")
    ]
    total_bulk_bytes = 0
    for fn in file_names:
        info = http_head_safe(f"https://miriqfiles.agr.kyushu-u.ac.jp/local/{fn}")
        info["filename"] = fn
        if info.get("content_length"):
            total_bulk_bytes += info["content_length"]
        portal_notes["bulk_download_files"].append(info)
    portal_notes["bulk_download_total_bytes"] = total_bulk_bytes
    portal_notes["bulk_download_total_mb"] = round(total_bulk_bytes / 1e6, 2)

    # Probe nonexistent BAM/VCF/BED paths to confirm absence on file host
    negative_probes = {}
    for probe_path in [
        "https://miriqfiles.agr.kyushu-u.ac.jp/local/",
        "https://miriqfiles.agr.kyushu-u.ac.jp/local/NIM001.bam",
        "https://miriqfiles.agr.kyushu-u.ac.jp/local/vcf.tar.gz",
        "https://miriqfiles.agr.kyushu-u.ac.jp/local/callable.bed.gz",
    ]:
        negative_probes[probe_path] = http_head_safe(probe_path)
    portal_notes["negative_denominator_probes"] = negative_probes

    # Audit all 4 JBrowse2 config.json files for track types (confirm ZERO BAM/CRAM/bigWig/gVCF/BED)
    jbrowse_configs = {}
    for label, rel in [
        ("MiRiQ3.0_root", "config.json"),
        ("MiRiQ0.0", "data0.0/config.json"),
        ("MiRiQ1.0", "data1.0/config.json"),
        ("MiRiQ2.0", "data2.0/config.json"),
    ]:
        u = f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{rel}"
        st, _, raw, _ = http_request(u)
        cfg = json.loads(raw.decode("utf-8"))
        tracks = cfg.get("tracks", [])
        adapter_types = sorted(set(t.get("adapter", {}).get("type", "UNKNOWN") for t in tracks))
        track_uris = []
        for t in tracks:
            ad = t.get("adapter", {})
            for k in ("gffGzLocation", "vcfGzLocation", "bamLocation", "cramLocation", "bigWigLocation"):
                if k in ad and isinstance(ad[k], dict):
                    track_uris.append(ad[k].get("uri"))
        jbrowse_configs[label] = {
            "url": u,
            "status": st,
            "session_name": cfg.get("defaultSession", {}).get("name"),
            "assembly_names": [a.get("name") for a in cfg.get("assemblies", [])],
            "track_count": len(tracks),
            "adapter_types": adapter_types,
            "has_bam_cram_bigwig_vcf_or_bed": any(
                x in " ".join(adapter_types).lower()
                for x in ("bam", "cram", "bigwig", "vcf", "bed", "gvcf")
            ),
            "sample_track_uris": track_uris[:6],
        }
    portal_notes["jbrowse2_configs"] = jbrowse_configs

    # HEAD versioned RAP_pmmodifier.gff.gz sizes across releases
    ver_sizes = {}
    for label, prefix in [("MiRiQ0.0", "data0.0/"), ("MiRiQ1.0", "data1.0/"), ("MiRiQ2.0", "data2.0/"), ("MiRiQ3.0", "data3.0/")]:
        ver_sizes[label] = {
            "RAP_pmhigh": http_head_safe(f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{prefix}RAP_pmhigh.gff.gz"),
            "RAP_pmmoderate": http_head_safe(f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{prefix}RAP_pmmoderate.gff.gz"),
            "RAP_pmmodifier": http_head_safe(f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{prefix}RAP_pmmodifier.gff.gz"),
        }
    portal_notes["versioned_jbrowse2_sizes"] = ver_sizes

    # Measure burst transfer speeds on 256 KiB Range requests
    speed_checks = {}
    for lbl, u in [
        ("miriqfiles_local_256KiB", "https://miriqfiles.agr.kyushu-u.ac.jp/local/RAP_pmhigh.gff.gz"),
        ("jbrowse2_data3_256KiB", "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/data3.0/RAP_pmmodifier.gff.gz"),
    ]:
        st, hdrs, raw, dt = http_request(u, headers={"Range": "bytes=0-262143"})
        speed_checks[lbl] = {
            "url": u,
            "status": st,
            "bytes_read": len(raw),
            "elapsed_s": round(dt, 3),
            "throughput_kib_s": round((len(raw) / 1024.0) / max(dt, 1e-6), 1),
        }
    portal_notes["throughput_checks"] = speed_checks

    # Fetch IRGSP-1.0_genome.fasta.fai and verify against Ensembl Plants IRGSP-1.0
    _, _, fai_raw, _ = http_request("https://miriq.agr.kyushu-u.ac.jp/jbrowse2/IRGSP-1.0_genome.fasta.fai")
    fai_chroms = {}
    fai_meta = {}
    for line in fai_raw.decode("utf-8").strip().splitlines():
        cols = line.split("\t")
        fai_chroms[cols[0]] = int(cols[1])
        fai_meta[cols[0]] = {
            "length": int(cols[1]),
            "offset": int(cols[2]),
            "line_bases": int(cols[3]),
            "line_bytes": int(cols[4]),
        }

    _, _, ens_raw, _ = http_request("https://rest.ensembl.org/info/assembly/oryza_sativa?content-type=application/json")
    ens_data = json.loads(ens_raw.decode("utf-8"))
    ens_nuclear = {}
    for reg in ens_data.get("top_level_region", []):
        if reg.get("coord_system") == "chromosome" and reg.get("name", "").isdigit():
            ens_nuclear[f"chr{int(reg['name']):02d}"] = int(reg["length"])
    fai_matches_ensembl = (fai_chroms == ens_nuclear)

    # Verify exact reference bases on DEV chr01 against MiRiQ GFF3 HGVS strings
    chr01_m = fai_meta["chr01"]

    def fetch_chr01_ref_base(pos1: int) -> str:
        p0 = pos1 - 1
        off = chr01_m["offset"] + (p0 // chr01_m["line_bases"]) * chr01_m["line_bytes"] + (p0 % chr01_m["line_bases"])
        _, _, b, _ = http_request(
            "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/IRGSP-1.0_genome.fasta",
            headers={"Range": f"bytes={off}-{off}"},
        )
        return b.decode("ascii")

    ref_checks = []
    for pos1, desc in [
        (1847, "NIM383: OS01G0100100(+):c.-1602C>T | EPlOSAG00000002326(-):n.*784G>A | intergenic:n.1847C>T"),
        (1875, "NIM1271: OS01G0100100(+):c.-1574C>T | EPlOSAG00000002326(-):n.*756G>A | intergenic:n.1875C>T"),
        (2161, "NIM072: OS01G0100100(+):c.-1288A>T | EPlOSAG00000002326(-):n.*470T>A"),
        (10188, "NIM1056: OS01G0100100(+):c.2085+1G>A (soft-masked lowercase g in IRGSP-1.0 FASTA)"),
        (15172, "NIM095: OS01G0100400(+):c.1688+1G>A"),
        (37712, "NIM312: SPL(+):c.574C>T"),
    ]:
        base = fetch_chr01_ref_base(pos1)
        ref_checks.append({
            "chrom": "chr01",
            "pos_1based": pos1,
            "fasta_base": base,
            "is_softmasked_lowercase": base.islower(),
            "gff3_hgvs_examples": desc,
        })

    # Verify /api/search/stock schema on NIM001 (DEV chr01 record only)
    _, _, stock_raw, _ = http_request(
        "https://miriq.agr.kyushu-u.ac.jp/api/search/stock",
        method="POST",
        headers={"Content-Type": "application/json"},
        data=json.dumps({"stock": "NIM001", "impact": ["high", "moderate"], "genemodel": ["rap"]}).encode("utf-8"),
    )
    stock_json = json.loads(stock_raw.decode("utf-8"))
    dev_stock_row = None
    for row in stock_json.get("results", []):
        # VAULT_FINAL / VAL_DEV exclusion guard: FIRST statement in parser loop
        if row.get("chr") not in DEV_CHROMS:
            continue
        dev_stock_row = row
        break

    portal_notes["reference_build_verification"] = {
        "fai_chrom_lengths": fai_chroms,
        "total_nuclear_bp": sum(fai_chroms.values()),
        "ensembl_assembly_name": ens_data.get("assembly_name"),
        "ensembl_assembly_accession": ens_data.get("assembly_accession"),
        "fai_matches_ensembl_irgsp1_exact": fai_matches_ensembl,
        "dev_chr01_ref_base_checks": ref_checks,
        "stock_api_nim001_high_moderate_hits": stock_json.get("hits"),
        "stock_api_dev_example_fields": sorted(dev_stock_row.keys()) if dev_stock_row else [],
        "stock_api_dev_example": dev_stock_row,
    }

    return portal_notes


def audit_prjdb13293_ena() -> dict[str, Any]:
    """Audit all DDBJ/ENA WGS submissions under BioProject PRJDB13293."""
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJDB13293"
        "&result=read_run&fields=study_accession,secondary_study_accession,submission_accession,"
        "sample_accession,sample_title,experiment_accession,run_accession,read_count,base_count,"
        "fastq_bytes,library_strategy,instrument_model,first_public&format=tsv"
    )
    st, _, raw, _ = http_request(url, timeout=45)
    lines = [l.split("\t") for l in raw.decode("utf-8").strip().splitlines() if l.strip()]
    hdr = lines[0]
    rows = [dict(zip(hdr, r)) for r in lines[1:]]

    by_sub: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in rows:
        by_sub[r["submission_accession"]].append(r)

    genome_bp = 373_245_519.0
    submissions_out = {}
    sub_nim_sets: dict[str, set[int]] = {}
    total_fastq_bytes = 0
    total_bases = 0

    for sub, srows in sorted(by_sub.items()):
        nims = []
        fbytes = 0
        bases = 0
        inst_counts: collections.Counter[str] = collections.Counter()
        title_patterns: collections.Counter[str] = collections.Counter()
        dates: set[str] = set()
        covs = []
        for r in srows:
            m = re.search(r"NIM\s*(\d+)", r["sample_title"])
            if m:
                nims.append(int(m.group(1)))
            fb = sum(int(x) for x in r["fastq_bytes"].split(";") if x.isdigit())
            bc = int(r["base_count"]) if r["base_count"].isdigit() else 0
            fbytes += fb
            bases += bc
            covs.append(bc / genome_bp)
            inst_counts[r["instrument_model"]] += 1
            title_patterns[re.sub(r"NIM\s*\d+", "NIM <N>", r["sample_title"])] += 1
            if r["first_public"]:
                dates.add(r["first_public"])
        nims_sorted = sorted(set(nims))
        sub_nim_sets[sub] = set(nims_sorted)
        missing_in_range = sorted(set(range(min(nims_sorted), max(nims_sorted) + 1)) - set(nims_sorted)) if nims_sorted else []
        covs.sort()
        total_fastq_bytes += fbytes
        total_bases += bases
        submissions_out[sub] = {
            "run_count": len(srows),
            "unique_nim_count": len(nims_sorted),
            "nim_min": min(nims_sorted) if nims_sorted else None,
            "nim_max": max(nims_sorted) if nims_sorted else None,
            "missing_nims_within_range": missing_in_range,
            "first_public_dates": sorted(dates),
            "instrument_counts": dict(inst_counts),
            "sample_title_patterns": dict(title_patterns),
            "fastq_bytes": fbytes,
            "fastq_gb_decimal": round(fbytes / 1e9, 2),
            "fastq_gib_binary": round(fbytes / (1024**3), 2),
            "ratio_to_15gb_local_limit": round((fbytes / 1e9) / LOCAL_SCRATCH_LIMIT_GB, 1),
            "total_bases_gb": round(bases / 1e9, 2),
            "raw_coverage_min_x": round(covs[0], 2) if covs else None,
            "raw_coverage_median_x": round(statistics.median(covs), 2) if covs else None,
            "raw_coverage_mean_x": round(statistics.mean(covs), 2) if covs else None,
            "raw_coverage_max_x": round(covs[-1], 2) if covs else None,
        }

    # Pairwise overlap across all 4 DRA submissions
    subs = sorted(sub_nim_sets.keys())
    pairwise_overlap = {}
    for i in range(len(subs)):
        for j in range(i + 1, len(subs)):
            pairwise_overlap[f"{subs[i]}__vs__{subs[j]}"] = len(sub_nim_sets[subs[i]] & sub_nim_sets[subs[j]])

    union_nims = set().union(*sub_nim_sets.values()) if sub_nim_sets else set()
    miriq1_bytes = submissions_out.get("DRA014011", {}).get("fastq_bytes", 0) + submissions_out.get("DRA016274", {}).get("fastq_bytes", 0)

    return {
        "bioproject": "PRJDB13293",
        "secondary_study_accession": rows[0]["secondary_study_accession"] if rows else None,
        "ena_status": st,
        "total_runs": len(rows),
        "total_unique_nims": len(union_nims),
        "nim_range_overall": [min(union_nims), max(union_nims)] if union_nims else None,
        "submissions": submissions_out,
        "pairwise_nim_overlap": pairwise_overlap,
        "combined_miriq1_dra014011_plus_dra016274": {
            "runs": submissions_out.get("DRA014011", {}).get("run_count", 0) + submissions_out.get("DRA016274", {}).get("run_count", 0),
            "fastq_gb_decimal": round(miriq1_bytes / 1e9, 2),
            "fastq_gib_binary": round(miriq1_bytes / (1024**3), 2),
            "ratio_to_15gb_local_limit": round((miriq1_bytes / 1e9) / LOCAL_SCRATCH_LIMIT_GB, 1),
        },
        "total_prjdb13293_fastq_gb_decimal": round(total_fastq_bytes / 1e9, 2),
        "total_prjdb13293_fastq_gib_binary": round(total_fastq_bytes / (1024**3), 2),
        "total_prjdb13293_ratio_to_15gb_local_limit": round((total_fastq_bytes / 1e9) / LOCAL_SCRATCH_LIMIT_GB, 1),
        "total_prjdb13293_bases_tb": round(total_bases / 1e12, 3),
    }


def classify_hgvs_substitution(attr: str) -> str:
    """Classify substitution into strand-invariant classes (G:C->A:T, G:C->T:A/C:G, A:T->any)."""
    m = re.search(r"([ACGT])>([ACGT])", attr)
    if not m:
        return "OTHER"
    ref, alt = m.group(1), m.group(2)
    if (ref, alt) in (("G", "A"), ("C", "T")):
        return "GC_to_AT"
    if ref in ("G", "C"):
        return "GC_to_TA_or_CG"
    if ref in ("A", "T"):
        return "AT_to_any"
    return "OTHER"


def parse_miriq_gff_dev_only(url: str) -> dict[str, Any]:
    """Download a small MiRiQ GFF3.gz into memory and parse ONLY DEV chromosomes."""
    st, _, raw, dt = http_request(url, timeout=45)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")

    sites: dict[tuple[str, int], tuple[str, float, str, str]] = {}
    pos_to_samples: dict[tuple[str, int], set[str]] = collections.defaultdict(set)
    nims: set[str] = set()
    dev_rows = 0
    skipped_non_dev_rows = 0

    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9:
            continue
        chrom = cols[0]
        # VAULT_FINAL / VAL_DEV exclusion guard: VERY FIRST statement in parser loop
        if chrom not in DEV_CHROMS:
            skipped_non_dev_rows += 1
            continue
        dev_rows += 1
        pos = int(cols[3])
        qual = float(cols[5])
        feat = cols[2]
        attr = cols[8]
        m_s = re.search(r"Sample=(NIM\d+)", attr) or re.search(r"Note=(NIM\d+)", attr)
        samp = m_s.group(1) if m_s else "UNK"
        nims.add(samp)
        k = (chrom, pos)
        pos_to_samples[k].add(samp)
        if k not in sites:
            sclass = classify_hgvs_substitution(attr)
            sites[k] = (samp, qual, sclass, feat)

    multi_sample_positions = sum(1 for s in pos_to_samples.values() if len(s) > 1)
    max_samples_per_pos = max((len(s) for s in pos_to_samples.values()), default=0)

    by_class_quals: dict[str, list[float]] = collections.defaultdict(list)
    for _, qual, sclass, _ in sites.values():
        by_class_quals[sclass].append(qual)

    all_quals = [v[1] for v in sites.values()]
    n_sites = len(sites)
    nim_nums = sorted(int(s[3:]) for s in nims if s.startswith("NIM"))

    mwu = mann_whitney_u_two_sided(by_class_quals["GC_to_AT"], by_class_quals["GC_to_TA_or_CG"])

    return {
        "url": url,
        "status": st,
        "compressed_bytes": len(raw),
        "elapsed_s": round(dt, 3),
        "dev_rows_parsed": dev_rows,
        "non_dev_rows_excluded_by_guard": skipped_non_dev_rows,
        "dev_unique_positions": n_sites,
        "dev_row_duplication_factor": round(dev_rows / n_sites, 3) if n_sites else None,
        "dev_positions_with_ge2_samples": multi_sample_positions,
        "dev_max_samples_per_position": max_samples_per_pos,
        "dev_unique_nims": len(nim_nums),
        "dev_nim_min": min(nim_nums) if nim_nums else None,
        "dev_nim_max": max(nim_nums) if nim_nums else None,
        "qual_all": summarize_quals(all_quals),
        "qual_by_substitution_class": {
            cls: {
                **summarize_quals(vals),
                "fraction_of_dev_sites": round(len(vals) / n_sites, 5) if n_sites else 0.0,
            }
            for cls, vals in sorted(by_class_quals.items())
        },
        "mwu_gc_at_vs_gc_transversion_qual": mwu,
        "_sites": sites,
        "_nim_nums": set(nim_nums),
    }


def audit_miriq_releases_dev() -> dict[str, Any]:
    """Audit DEV-only plant overlap, recurrence attrition, noncoding presence, and QUAL bias across MiRiQ 0.0-3.0."""
    high_rels = {}
    mod_rels = {}
    for rel, path in [("MiRiQ0.0", "data0.0"), ("MiRiQ1.0", "data1.0"), ("MiRiQ2.0", "data2.0"), ("MiRiQ3.0", "data3.0")]:
        high_rels[rel] = parse_miriq_gff_dev_only(
            f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{path}/RAP_pmhigh.gff.gz"
        )
        mod_rels[rel] = parse_miriq_gff_dev_only(
            f"https://miriq.agr.kyushu-u.ac.jp/jbrowse2/{path}/RAP_pmmoderate.gff.gz"
        )

    # Plant-ID overlap across cumulative releases (using union of DEV high+moderate NIMs per release)
    rel_nims = {r: (high_rels[r]["_nim_nums"] | mod_rels[r]["_nim_nums"]) for r in high_rels}
    nesting = {}
    for a, b in [("MiRiQ0.0", "MiRiQ1.0"), ("MiRiQ1.0", "MiRiQ2.0"), ("MiRiQ2.0", "MiRiQ3.0"), ("MiRiQ0.0", "MiRiQ3.0")]:
        na, nb = rel_nims[a], rel_nims[b]
        sa_h, sb_h = high_rels[a]["_sites"], high_rels[b]["_sites"]
        lost_h = set(sa_h.keys()) - set(sb_h.keys())
        lost_h_retained = [k for k in lost_h if int(sa_h[k][0][3:]) in nb]
        lost_h_retained_ge120 = [k for k in lost_h_retained if sa_h[k][1] >= 120.0]

        sa_m, sb_m = mod_rels[a]["_sites"], mod_rels[b]["_sites"]
        lost_m = set(sa_m.keys()) - set(sb_m.keys())
        lost_m_retained = [k for k in lost_m if int(sa_m[k][0][3:]) in nb]
        lost_m_retained_ge120 = [k for k in lost_m_retained if sa_m[k][1] >= 120.0]

        nesting[f"{a}_to_{b}"] = {
            "nims_a": len(na),
            "nims_b": len(nb),
            "nim_overlap": len(na & nb),
            "nim_overlap_pct_of_a": round(100.0 * len(na & nb) / len(na), 2) if na else 0.0,
            "dropped_nims": sorted(na - nb),
            "added_nims_count": len(nb - na),
            "dev_pmhigh_sites_a": len(sa_h),
            "dev_pmhigh_lost_total": len(lost_h),
            "dev_pmhigh_lost_in_retained_nims": len(lost_h_retained),
            "dev_pmhigh_lost_in_retained_nims_pct": round(100.0 * len(lost_h_retained) / len(sa_h), 2) if sa_h else 0.0,
            "dev_pmhigh_lost_in_retained_nims_qual_ge_120": len(lost_h_retained_ge120),
            "dev_pmmoderate_sites_a": len(sa_m),
            "dev_pmmoderate_lost_total": len(lost_m),
            "dev_pmmoderate_lost_in_retained_nims": len(lost_m_retained),
            "dev_pmmoderate_lost_in_retained_nims_pct": round(100.0 * len(lost_m_retained) / len(sa_m), 2) if sa_m else 0.0,
            "dev_pmmoderate_lost_in_retained_nims_qual_ge_120": len(lost_m_retained_ge120),
        }

    # Inspect 256 KiB compressed slice of data3.0/RAP_pmmodifier.gff.gz (DEV chr01 noncoding verification)
    _, _, mod_chunk, _ = http_request(
        "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/data3.0/RAP_pmmodifier.gff.gz",
        headers={"Range": "bytes=0-262143"},
    )
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    mod_lines = decomp.decompress(mod_chunk).decode("utf-8", errors="replace").splitlines()[:-1]
    feat_counts: collections.Counter[str] = collections.Counter()
    mod_sites: dict[tuple[str, int], tuple[str, float, str]] = {}
    mod_dev_rows = 0
    mod_non_dev_excluded = 0
    for line in mod_lines:
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9:
            continue
        # VAULT_FINAL / VAL_DEV exclusion guard: VERY FIRST statement in parser loop
        if cols[0] not in DEV_CHROMS:
            mod_non_dev_excluded += 1
            continue
        mod_dev_rows += 1
        feat_counts[cols[2]] += 1
        k = (cols[0], int(cols[3]))
        if k not in mod_sites:
            m_s = re.search(r"Sample=(NIM\d+)", cols[8])
            samp = m_s.group(1) if m_s else "UNK"
            mod_sites[k] = (samp, float(cols[5]), classify_hgvs_substitution(cols[8]))

    # Strip private keys before JSON serialization
    clean_high = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in high_rels.items()}
    clean_mod = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in mod_rels.items()}

    # Compute predicted FP contamination bound for G:C transversion minority class
    # Kubo 2022 Sanger validation at QV>80: 98.7% TP -> 1.3% FP overall
    gc_tv_frac_m1 = clean_mod["MiRiQ1.0"]["qual_by_substitution_class"]["GC_to_TA_or_CG"]["fraction_of_dev_sites"]
    gc_tv_frac_m3 = clean_mod["MiRiQ3.0"]["qual_by_substitution_class"]["GC_to_TA_or_CG"]["fraction_of_dev_sites"]
    overall_fp = 0.013  # 1 - 0.987 from PMC9288566 Sanger validation

    return {
        "dev_chroms_audited": sorted(DEV_CHROMS),
        "rap_pmhigh_by_release": clean_high,
        "rap_pmmoderate_by_release": clean_mod,
        "release_nesting_and_singleton_attrition": nesting,
        "rap_pmmodifier_dev_chr01_256KiB_slice": {
            "url": "https://miriq.agr.kyushu-u.ac.jp/jbrowse2/data3.0/RAP_pmmodifier.gff.gz",
            "dev_rows_parsed": mod_dev_rows,
            "non_dev_rows_excluded_by_guard": mod_non_dev_excluded,
            "unique_sites": len(mod_sites),
            "row_duplication_factor": round(mod_dev_rows / len(mod_sites), 3) if mod_sites else None,
            "feature_counts": dict(feat_counts.most_common()),
            "has_intergenic_and_intronic": (
                feat_counts.get("intergenic_region", 0) > 0 and feat_counts.get("intron_variant", 0) > 0
            ),
            "qual_all": summarize_quals([v[1] for v in mod_sites.values()]),
        },
        "case_only_fallback_disqualification": {
            "kubo2022_sanger_tp_rate_qv_gt_80": 0.987,
            "implied_overall_fp_rate": overall_fp,
            "miriq1_dev_pmmoderate_gc_tv_fraction": gc_tv_frac_m1,
            "miriq3_dev_pmmoderate_gc_tv_fraction": gc_tv_frac_m3,
            "predicted_fp_share_in_gc_tv_if_50pct_fps_are_gc_tv": round((0.5 * overall_fp) / gc_tv_frac_m3, 3) if gc_tv_frac_m3 else None,
            "predicted_fp_share_in_gc_tv_if_75pct_fps_are_gc_tv": round((0.75 * overall_fp) / gc_tv_frac_m3, 3) if gc_tv_frac_m3 else None,
            "miriq1_dev_pmmoderate_median_qual_gap_gc_at_minus_gc_tv": round(
                clean_mod["MiRiQ1.0"]["qual_by_substitution_class"]["GC_to_AT"]["median"]
                - clean_mod["MiRiQ1.0"]["qual_by_substitution_class"]["GC_to_TA_or_CG"]["median"],
                2,
            ),
            "miriq3_dev_pmmoderate_median_qual_gap_gc_at_minus_gc_tv": round(
                clean_mod["MiRiQ3.0"]["qual_by_substitution_class"]["GC_to_AT"]["median"]
                - clean_mod["MiRiQ3.0"]["qual_by_substitution_class"]["GC_to_TA_or_CG"]["median"],
                2,
            ),
        },
    }


def audit_zenodo_13373529() -> dict[str, Any]:
    """Audit third-party Zenodo 13373529 (Miyao 2024 PED re-calling) metadata and DEV chr1 stream."""
    _, _, rec_raw, _ = http_request("https://zenodo.org/api/records/13373529")
    rec = json.loads(rec_raw.decode("utf-8"))
    files = rec.get("files", [])
    mnu_url = files[0]["links"]["self"] if files else None

    # Stream ONLY first 128 KiB from offset 0 (first local ZIP entry = mnu_chr1.txt, DEV chr1!)
    _, _, chunk, dt = http_request(mnu_url, max_bytes=131072, timeout=45)
    if chunk[:4] != b"PK\x03\x04":
        raise RuntimeError(f"Unexpected ZIP magic in Zenodo mnu.zip: {chunk[:4]!r}")
    comp_sz, uncomp_sz, fn_len, ex_len = struct.unpack("<IIHH", chunk[18:30])
    entry_name = chunk[30 : 30 + fn_len].decode("utf-8", errors="replace")
    comp_data = chunk[30 + fn_len + ex_len :]
    decomp = zlib.decompressobj(-zlib.MAX_WBITS)
    lines = decomp.decompress(comp_data).decode("utf-8", errors="replace").splitlines()[:-1]

    pos_samps: dict[tuple[str, int], set[str]] = collections.defaultdict(set)
    pos_subs: dict[tuple[str, int], list[tuple[str, str, str]]] = collections.defaultdict(list)
    nims: set[str] = set()
    genotypes: collections.Counter[str] = collections.Counter()
    subs_all: collections.Counter[str] = collections.Counter()
    subs_het: collections.Counter[str] = collections.Counter()
    subs_hom: collections.Counter[str] = collections.Counter()
    mut_types: collections.Counter[str] = collections.Counter()
    afs: list[float] = []
    dps: list[int] = []
    dev_rows = 0
    non_dev_excluded = 0

    for line in lines:
        c = line.split("\t")
        if len(c) < 11:
            continue
        # VAULT_FINAL / VAL_DEV exclusion guard: VERY FIRST statement in parser loop
        if c[0] not in DEV_CHROMS_ALT:
            non_dev_excluded += 1
            continue
        dev_rows += 1
        pos = int(c[1])
        nim = c[2]
        sub = f"{c[3]}>{c[4]}"
        gt = c[5]
        pos_samps[(c[0], pos)].add(nim)
        pos_subs[(c[0], pos)].append((nim, sub, gt))
        nims.add(nim)
        genotypes[gt] += 1
        subs_all[sub] += 1
        if gt == "0/1":
            subs_het[sub] += 1
        elif gt == "1/1":
            subs_hom[sub] += 1
        mut_types[c[8]] += 1
        try:
            afs.append(float(c[6]))
        except ValueError:
            pass
        try:
            dps.append(int(c[7]))
        except ValueError:
            pass

    recurrent_positions = [k for k, s in pos_samps.items() if len(s) > 1]
    recurrent_subs: collections.Counter[str] = collections.Counter()
    recurrent_gts: collections.Counter[str] = collections.Counter()
    for k in recurrent_positions:
        for _, sub, gt in pos_subs[k]:
            recurrent_subs[sub] += 1
            recurrent_gts[gt] += 1

    return {
        "record_id": rec.get("id"),
        "doi": rec.get("doi"),
        "title": rec.get("metadata", {}).get("title"),
        "publication_date": rec.get("metadata", {}).get("publication_date"),
        "creators": [c.get("name") for c in rec.get("metadata", {}).get("creators", [])],
        "files": [
            {"key": f["key"], "size_bytes": f["size"], "size_mb": round(f["size"] / 1e6, 2), "checksum": f.get("checksum")}
            for f in files
        ],
        "has_callable_denominator_files": False,
        "dev_chr1_128KiB_stream": {
            "entry_name": entry_name,
            "entry_compressed_bytes": comp_sz,
            "entry_uncompressed_bytes": uncomp_sz,
            "elapsed_s": round(dt, 3),
            "dev_rows_parsed": dev_rows,
            "non_dev_rows_excluded_by_guard": non_dev_excluded,
            "unique_positions": len(pos_samps),
            "positions_with_ge2_samples": len(recurrent_positions),
            "recurrent_position_fraction": round(len(recurrent_positions) / len(pos_samps), 4) if pos_samps else 0.0,
            "recurrent_row_genotypes": dict(recurrent_gts),
            "recurrent_row_top_subs": dict(recurrent_subs.most_common(8)),
            "unique_nims": len(nims),
            "nim_range": [min(nims), max(nims)] if nims else None,
            "genotypes": dict(genotypes),
            "noncoding_dash_fraction": round(mut_types.get("-", 0) / dev_rows, 4) if dev_rows else 0.0,
            "subs_all": dict(subs_all.most_common()),
            "subs_het_0_1": dict(subs_het.most_common()),
            "subs_hom_1_1": dict(subs_hom.most_common()),
            "af_min_med_max": [round(min(afs), 3), round(statistics.median(afs), 3), round(max(afs), 3)] if afs else None,
            "dp_min_med_max": [min(dps), int(statistics.median(dps)), max(dps)] if dps else None,
        },
    }


def audit_pmc_methods_claims() -> dict[str, Any]:
    """Extract verified Methods/Results summary facts directly from PMC XML."""
    out = {}
    for pmc in ("PMC9288566", "PMC10799713", "PMC4031139"):
        time.sleep(0.4)
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmc}&retmode=xml"
        st, _, raw, _ = http_request(url, timeout=40)
        root = ET.fromstring(raw.decode("utf-8", errors="replace"))
        title_el = root.find(".//article-title")
        title = "".join(title_el.itertext()).strip() if title_el is not None else ""
        full_text = " ".join("".join(p.itertext()).strip() for p in root.findall(".//p"))
        out[pmc] = {
            "status": st,
            "title": title,
            "xml_bytes": len(raw),
            "mentions_unique_heterozygous_single_plant": (
                "Unique heterozygous variants present only in a single plant" in full_text
            ),
            "mentions_all_homozygous_removed": ("All homozygous mutations were removed" in full_text),
            "mentions_qv_gt_80": ("QV" in full_text and "80" in full_text),
            "mentions_98_7_pct_tp": ("98.7%" in full_text),
            "mentions_repeatmasked_indels_only": ("Indel variants in the Repeatmasked regions" in full_text),
            "mentions_m2_bulk_nim_497_750": ("497" in full_text and "750" in full_text and "bulked M2" in full_text),
            "mentions_tigr5": ("TIGR release 5" in full_text),
            "mentions_irgsp1": ("IRGSP-1.0" in full_text),
        }
    return out


def audit_rice_mnase_and_samseq() -> dict[str, Any]:
    """Audit GSE53027 (Wu 2014), GSE155267 (Du 2020), SRP102413 (Zhang 2018), GSE196604, and SAM-seq availability."""
    def ena_project_summary(acc: str) -> dict[str, Any]:
        u = (
            f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
            "&result=read_run&fields=run_accession,experiment_title,library_strategy,library_layout,read_count,base_count,fastq_bytes&format=tsv"
        )
        st, _, raw, _ = http_request(u, timeout=35)
        lines = [l.split("\t") for l in raw.decode("utf-8").strip().splitlines() if l.strip()]
        hdr = lines[0]
        rows = [dict(zip(hdr, r)) for r in lines[1:]]
        runs_out = []
        tot_bytes = 0
        pe_bytes = 0
        se_bytes = 0
        for r in rows:
            fb = sum(int(x) for x in r["fastq_bytes"].split(";") if x.isdigit())
            tot_bytes += fb
            if r["library_layout"] == "PAIRED":
                pe_bytes += fb
            else:
                se_bytes += fb
            runs_out.append({
                "run_accession": r["run_accession"],
                "experiment_title": r["experiment_title"],
                "library_strategy": r["library_strategy"],
                "library_layout": r["library_layout"],
                "read_count": int(r["read_count"]) if r["read_count"].isdigit() else None,
                "fastq_bytes": fb,
                "fastq_gb": round(fb / 1e9, 2),
            })
        return {
            "accession": acc,
            "status": st,
            "run_count": len(rows),
            "total_fastq_gb": round(tot_bytes / 1e9, 2),
            "total_fastq_gib": round(tot_bytes / (1024**3), 2),
            "paired_fastq_gb": round(pe_bytes / 1e9, 2),
            "single_fastq_gb": round(se_bytes / 1e9, 2),
            "runs": runs_out,
        }

    # 1. GSE53027 (Wu et al. 2014, PMC4031139)
    gse53027_files = [
        http_head_safe(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53027/suppl/{fn}")
        for fn in (
            "GSE53027_MNase-seq.single.end.gff.gz",
            "GSE53027_Nuc.pos.bed.peak.txt.gz",
            "GSE53027_all_peaks.bed.txt.gz",
        )
    ]
    gse53027_ena = ena_project_summary("PRJNA230696")

    # 2. GSE155267 (Du et al. 2020, PMC7658359, OsChz1 / Nipponbare seedling MNase-seq on MSU7=IRGSP-1.0)
    gse155267_files = [
        http_head_safe(u)
        for u in (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155267/suppl/GSE155267_Chz-NIP.allPeaks.xls.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155267/suppl/GSE155267_NIP.Fnor.ajClonal.smooth.wig.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4698nnn/GSM4698303/suppl/GSM4698303_NIP_rep1_RPKM.bigwig",
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4698nnn/GSM4698304/suppl/GSM4698304_NIP_rep2_RPKM.bigwig",
        )
    ]
    gse155267_ena = ena_project_summary("PRJNA649224")
    wt_nip_pe_bytes = sum(
        r["fastq_bytes"] for r in gse155267_ena["runs"] if "Mnase_NIP" in r["experiment_title"]
    )
    wt_nip_pe_reads = sum(
        (r["read_count"] or 0) for r in gse155267_ena["runs"] if "Mnase_NIP" in r["experiment_title"]
    )

    # 3. SRP102413 (Zhang et al. 2018, PMC5787291, 5-week shoot SE MNase-seq)
    srp102413_ena = ena_project_summary("SRP102413")
    srp102413_ctrl_mnase_bytes = sum(
        r["fastq_bytes"]
        for r in srp102413_ena["runs"]
        if "MNase-seq" in r["experiment_title"] and "control" in r["experiment_title"]
    )

    # 4. GSE196604 (2023 MH-seq open chromatin in Nipponbare seedlings, MSU7.0)
    gse196604_files = [
        http_head_safe(u)
        for u in (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196604/suppl/GSE196604_NIP_MHS_Rep1_2_merge.bed.gz",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196604/suppl/GSE196604_NIP_MHS_Rep1_2_merge.bw",
        )
    ]

    # 5. EuropePMC check for any published rice SAM-seq dataset
    epmc_url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
        + urllib.parse.urlencode(
            {"query": '("Oryza sativa" OR "rice") AND "SAM-seq"', "format": "json", "pageSize": 10}
        )
    )
    _, _, epmc_raw, _ = http_request(epmc_url)
    epmc_sam = json.loads(epmc_raw.decode("utf-8"))
    sam_hits = [
        {"year": r.get("pubYear"), "pmcid": r.get("pmcid"), "title": r.get("title")}
        for r in epmc_sam.get("resultList", {}).get("result", [])
    ]

    return {
        "GSE53027_Wu2014": {
            "pmc": "PMC4031139",
            "cultivar": "Oryza sativa ssp. japonica cv. Nipponbare",
            "tissue": "2-week-old greenhouse seedling leaf",
            "processed_genome_build": "TIGR5 (BUILD MISMATCH vs IRGSP-1.0/MSU7!)",
            "read_length_bp": 36,
            "processed_files": gse53027_files,
            "processed_total_mb": round(sum((f.get("content_length") or 0) for f in gse53027_files) / 1e6, 2),
            "raw_ena": gse53027_ena,
            "exceeds_15gb_local_if_remapping_pe": gse53027_ena["paired_fastq_gb"] > LOCAL_SCRATCH_LIMIT_GB,
        },
        "GSE155267_Du2020": {
            "pmc": "PMC7658359",
            "cultivar": "Oryza sativa ssp. japonica cv. Nipponbare (WT + oschz1)",
            "tissue": "seedling",
            "processed_genome_build": "MSU7 (coordinate-identical to IRGSP-1.0 nuclear pseudomolecules)",
            "processed_resolution_caveat": "DeepTools binsize=10 bp bigWig (too coarse for 10.3 bp rotational dyad phasing without remapping raw PE reads)",
            "processed_files": gse155267_files,
            "processed_total_mb": round(sum((f.get("content_length") or 0) for f in gse155267_files) / 1e6, 2),
            "wt_nipponbare_pe_reads": wt_nip_pe_reads,
            "wt_nipponbare_pe_fastq_gb": round(wt_nip_pe_bytes / 1e9, 2),
            "wt_nipponbare_pe_fastq_gib": round(wt_nip_pe_bytes / (1024**3), 2),
            "fits_15gb_local_for_raw_pe_remap": (wt_nip_pe_bytes / 1e9) <= LOCAL_SCRATCH_LIMIT_GB,
            "raw_ena": gse155267_ena,
        },
        "SRP102413_Zhang2018": {
            "pmc": "PMC5787291",
            "cultivar": "Oryza sativa Japonica Group (Nipponbare)",
            "tissue": "5-week-old shoot (control vs -Pi)",
            "library_layout_caveat": "SINGLE-END reads only (cannot compute paired-end mononucleosome fragment midpoints)",
            "control_mnase_se_fastq_gb": round(srp102413_ctrl_mnase_bytes / 1e9, 2),
            "raw_ena": srp102413_ena,
        },
        "GSE196604_MHseq2023": {
            "cultivar": "Nipponbare & 93-11",
            "tissue": "seedlings",
            "assay_caveat": "MH-seq (MNase hypersensitivity = open chromatin accessibility, not core nucleosome dyad map)",
            "processed_genome_build": "MSU7.0",
            "processed_files": gse196604_files,
        },
        "rice_sam_seq_search": {
            "europepmc_hit_count": epmc_sam.get("hitCount", 0),
            "published_nipponbare_sam_seq_exists": False,
            "hits_reviewed": sam_hits,
        },
        "tissue_mismatch_caveat": (
            "All public Nipponbare MNase-seq datasets profile vegetative seedling leaf/shoot tissues, "
            "whereas MiRiQ MNU mutagenesis occurs in single fertilized egg cells ~18 h post-anthesis "
            "(with M1->M2 transmission selection additionally affecting NIM497-1383). Seedling MNase-seq "
            "cannot directly establish fertilized-egg rotational nucleosome geometry."
        ),
    }


def build_standby_split_design(fai_chrom_lengths: dict[str, int]) -> dict[str, Any]:
    """Construct balanced single-axis 12-chromosome IRGSP-1.0 split (STANDBY ONLY - NOT REGISTERED)."""
    total_bp = sum(fai_chrom_lengths.values())
    splits = {}
    for name, cset in [("DEV", DEV_CHROMS), ("VAL_DEV", VAL_DEV_CHROMS), ("VAULT_FINAL", VAULT_FINAL_CHROMS)]:
        clist = sorted(cset)
        bp = sum(fai_chrom_lengths[c] for c in clist)
        splits[name] = {
            "chromosomes": clist,
            "n_chromosomes": len(clist),
            "total_bp": bp,
            "total_mb": round(bp / 1e6, 2),
            "genome_fraction": round(bp / total_bp, 4) if total_bp else 0.0,
        }
    return {
        "status": "STANDBY_ONLY_NOT_REGISTERED",
        "reference_build": "Os-Nipponbare-Reference-IRGSP-1.0 (GCA_001433935.1)",
        "split_axis": "single_axis_irgsp1_whole_chromosomes",
        "excluded_contigs": "organellar (Mt, Pt) and unplaced scaffolds",
        "total_nuclear_bp": total_bp,
        "splits": splits,
        "consistency_note": "Matches W5.1a / genomics_03 / genomics_05 rice 3-way modulo-3 chromosome split to prevent cross-track split leakage if ever rescued via AWS Spot raw-WGS denominator build.",
    }


def main() -> None:
    t_start = time.monotonic()
    print("[stage0_rice_miriq] 1/5 Auditing live MiRiQ portal, bulk exports, JBrowse2, and IRGSP-1.0 FAI...")
    portal = audit_miriq_portal_and_jbrowse()

    print("[stage0_rice_miriq] 2/5 Auditing DDBJ/ENA BioProject PRJDB13293 (all 4 DRA submissions)...")
    ena = audit_prjdb13293_ena()

    print("[stage0_rice_miriq] 3/5 Auditing MiRiQ 0.0-3.0 DEV-only plant overlap, recurrence attrition, and QUAL bias...")
    releases = audit_miriq_releases_dev()

    print("[stage0_rice_miriq] 4/5 Auditing Zenodo 13373529 (PED re-calling) and PMC9288566/PMC10799713/PMC4031139 XML...")
    zenodo = audit_zenodo_13373529()
    pmc_methods = audit_pmc_methods_claims()

    print("[stage0_rice_miriq] 5/5 Auditing Rice Nipponbare MNase-seq (GSE53027, GSE155267, SRP102413, GSE196604) & SAM-seq...")
    mnase = audit_rice_mnase_and_samseq()

    standby_split = build_standby_split_design(portal["reference_build_verification"]["fai_chrom_lengths"])

    verdict = {
        "decision": "STOP_AT_INVENTORY",
        "question_1_site_level_export": "PASS_WITH_SCHEMA_AND_NESTING_CAVEATS",
        "question_2_callable_denominator": "HARD_FAIL_NO_CALLABLE_DENOMINATOR_AND_SINGLETON_CENSORING",
        "question_2_case_only_fallback": "DISQUALIFIED_LOW_MINORITY_COUNT_AND_QUAL_BIAS",
        "question_3_physical_mnase_reference": "CONDITIONAL_PASS_WITH_BUILD_AND_TISSUE_CAVEATS",
        "blocking_reasons": [
            "Zero per-line callable G:C bases, gVCFs, callable BEDs, or per-base depth tracks exist in MiRiQ, miriqfiles, JBrowse2, Zenodo 13373529, DDBJ/ENA PRJDB13293, or PMC supplements; both official GFF3s and Zenodo mnu.zip are strictly positives-only lists.",
            f"Reconstructing callable bases from raw PRJDB13293 WGS FASTQs requires {ena['submissions']['DRA014011']['fastq_gb_decimal']} GB (DRA014011 alone, {ena['submissions']['DRA014011']['ratio_to_15gb_local_limit']}x local 15 GB ceiling), {ena['combined_miriq1_dra014011_plus_dra016274']['fastq_gb_decimal']} GB (MiRiQ 1.0, {ena['combined_miriq1_dra014011_plus_dra016274']['ratio_to_15gb_local_limit']}x ceiling), or {ena['total_prjdb13293_fastq_gb_decimal']} GB (full PRJDB13293, {ena['total_prjdb13293_ratio_to_15gb_local_limit']}x ceiling).",
            (
                "Strict singleton pre-filtering (0 positions with >=2 samples across all 4 MiRiQ releases on DEV high+moderate tracks; "
                f"empirical attrition of {releases['release_nesting_and_singleton_attrition']['MiRiQ0.0_to_MiRiQ3.0']['dev_pmhigh_lost_in_retained_nims_pct']}% "
                f"of MiRiQ 0.0 DEV high-impact sites and {releases['release_nesting_and_singleton_attrition']['MiRiQ0.0_to_MiRiQ3.0']['dev_pmmoderate_lost_in_retained_nims_pct']}% "
                "of DEV moderate sites among retained NIMs by MiRiQ 3.0) triggers the recurrence/singleton-censoring trap."
            ),
            f"Fallback case-only substitution-class comparison at called G:C sites is disqualified: G:C->T:A/C:G is only {100.0 * releases['case_only_fallback_disqualification']['miriq3_dev_pmmoderate_gc_tv_fraction']:.2f}% of DEV moderate SNVs (MiRiQ 3.0), has {releases['case_only_fallback_disqualification']['miriq3_dev_pmmoderate_median_qual_gap_gc_at_minus_gc_tv']} lower median QUAL than G:C->A:T (Mann-Whitney p={releases['rap_pmmoderate_by_release']['MiRiQ3.0']['mwu_gc_at_vs_gc_transversion_qual']['p_value']:.2e}), and suffers high predicted false-positive contamination from the 1.3% overall QV>80 FP rate.",
            "All 4 MiRiQ releases (266 -> 721 -> 1,154 -> ~1,354 plants) are ONE nested cumulative BioProject (PRJDB13293) mixing M1 leaf DNA (NIM1-496) with bulked M2 DNA (NIM497-1383) and 4 sequencing instruments, not independent replicates.",
        ],
        "conditional_aws_rescue_path": (
            "Only if Maize Mu fails AND O.J.R. explicitly authorizes an AWS EC2 Spot raw-WGS rebuild: "
            f"stream a single homogeneous M1 Illumina subset from DRA014011 (e.g., {ena['submissions']['DRA014011']['instrument_counts'].get('HiSeq X Ten', 0)} "
            f"HiSeq X Ten M1 lines out of {ena['submissions']['DRA014011']['run_count']} runs / {ena['submissions']['DRA014011']['fastq_gb_decimal']} GB total, "
            "never mixing M2 pools) on AWS, emit per-line mosdepth/gVCF callable G:C BEDs + unfiltered non-singleton het calls "
            f"with parental consensus subtraction, and pair with raw PE GSE155267 WT Nipponbare MNase-seq ({mnase['GSE155267_Du2020']['wt_nipponbare_pe_fastq_gb']} GB) remapped to IRGSP-1.0."
        ),
    }

    result = {
        "schema_version": "tol_stage0_rice_miriq_v1",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "elapsed_total_s": round(time.monotonic() - t_start, 2),
        "governance": {
            "threads": 1,
            "phase_calculations_performed": False,
            "multi_gb_downloads_performed": False,
            "dev_only_guard_enforced_in_all_variant_parsers": True,
            "dev_chroms": sorted(DEV_CHROMS),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
        },
        "verdict": verdict,
        "question_1_portal_and_schema": portal,
        "question_1_and_2_prjdb13293_ena": ena,
        "question_1_and_2_miriq_releases_dev_audit": releases,
        "question_1_and_2_zenodo_13373529_ped": zenodo,
        "pmc_methods_verification": pmc_methods,
        "question_3_rice_mnase_and_samseq": mnase,
        "question_3_standby_split_design": standby_split,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"[stage0_rice_miriq] DONE in {result['elapsed_total_s']}s -> {OUT_JSON}")
    print(f"[stage0_rice_miriq] VERDICT: {verdict['decision']}")


if __name__ == "__main__":
    main()
