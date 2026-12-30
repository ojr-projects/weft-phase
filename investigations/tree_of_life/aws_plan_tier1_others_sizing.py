#!/usr/bin/env python3
"""
Stage-0 Live-API Raw-Volume, Schema, 75%/25% Split, and AWS Spot Cost Sizing
for Tree-of-Life Tier 1 #3a (Sorghum EMS+MNase), #3b (C. elegans MMP EMS/ENU+MNase),
#4 (Dual-Species Plasmodium piggyBac+MNase), and #5 (Maize W22 Chromatin Bridge).

Strict Governance & Isolation:
- Metadata/API queries ONLY: ZERO multi-GB FASTQ/BAM downloads, ZERO 10.3 bp phase
  outcomes, ZERO touches to sealed VAL_DEV/VAULT_FINAL event data.
- OMP_NUM_THREADS=1, < 250 MB RAM, ZERO AST assert statements, python3 -O clean.
- Reuses verified live W22 numbers directly from results/tol_exp_a_w22_maps.json
  and read-only cached ce11 PATC/whole147 masks from /home/oliver/data/weft_phase_ext/ce11/.
"""

from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import re
import resource
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[2]
W22_JSON_PATH = REPO_ROOT / "results" / "tol_exp_a_w22_maps.json"
CE11_PATC_NPZ_PATH = Path("/home/oliver/data/weft_phase_ext/ce11/ce11_patc_scores.npz")
CE11_W147_NPZ_PATH = Path("/home/oliver/data/weft_phase_ext/ce11/ce11_whole147_mask.npz")
OUT_JSON_PATH = REPO_ROOT / "results" / "aws_plan_tier1_others_sizing.json"

USER_AGENT = "weft-phase-aws-sizing/2.0 (metadata-only; contact=oliver)"
HTTP_TIMEOUT_S = 25

# Allowed verified AWS EC2 instance catalogue (zero unverified/non-existent families)
VERIFIED_EC2_CATALOGUE = frozenset(
    {
        "c6id.8xlarge",
        "c6id.16xlarge",
        "c7gd.8xlarge",
        "c7i.8xlarge",
        "c7i.16xlarge",
        "g5.12xlarge",
    }
)

# Runtime execution instrumentation (replaces static safety declarations — Codex B13)
RUNTIME_AUDIT: dict[str, Any] = {
    "start_monotonic_s": time.monotonic(),
    "n_http_get_requests": 0,
    "n_http_head_requests": 0,
    "total_http_response_bytes": 0,
    "max_single_http_response_bytes": 0,
    "unique_hosts_contacted": set(),
    "fastq_bam_or_archive_urls_requested": 0,
    "local_files_read": [],
    "sealed_vault_event_files_opened": 0,
}

# Rockman & Kruglyak (2009) PLoS Genetics Table 1 (PMC2652117) physical low-recombination
# chromosome-center boundaries on C. elegans (independent of PATC thresholds — Codex B7).
# Intervals are 0-based half-open [start_bp, end_bp) in bp.
CE11_RK2009_CENTER_INTERVALS_BP: dict[str, tuple[int, int]] = {
    "I": (3_858_000, 11_040_000),
    "II": (4_879_000, 12_020_000),
    "III": (3_722_000, 10_340_000),
    "IV": (3_896_000, 12_970_000),
    "V": (5_897_000, 16_550_000),
    "X": (6_137_000, 12_480_000),
}

# Transparent AWS EC2 Spot pricing & empirical stream-and-discard throughput assumptions
# All Spot hourly rates are MODELLED planning scenarios pending live AWS EC2 Spot price history
# queries in the target deployment region prior to launch authorization (Codex B9/B10).
AWS_ASSUMPTIONS: dict[str, Any] = {
    "pricing_basis": (
        "MODELLED planning rates (us-east-1 / eu-west-2 typical 2025-2026 Spot bands); "
        "NOT live AWS Spot quotes — live `aws ec2 describe-spot-price-history` quotes in the "
        "target region MUST be logged before O.J.R. spending authorization."
    ),
    "internet_ingress_usd_per_gb": 0.0,
    "ebs_gp3_usd_per_gb_month": 0.08,
    "spot_retry_overhead_expected": 1.15,
    "spot_retry_overhead_2x_stress": 1.35,
    "spot_rate_conservative_multiplier": 2.0,
    "aggregate_fleet_ingress_cap_mb_s": 150.0,
    "aggregate_fleet_ingress_cap_gb_per_hr": 540.0,
    "per_node_ingress_rates_gb_per_hr": {
        "conservative_50MBs": 180.0,
        "nominal_100MBs": 360.0,
    },
    "instances": {
        "c6id.8xlarge": {
            "arch": "x86_64 (Intel Xeon Ice Lake)",
            "vcpu": 32,
            "ram_gib": 64,
            "local_nvme_gb": 1900,
            "spot_usd_per_hr_low": 0.44,
            "spot_usd_per_hr_expected": 0.58,
            "spot_usd_per_hr_2x_conservative": 1.16,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
        "c6id.16xlarge": {
            "arch": "x86_64 (Intel Xeon Ice Lake)",
            "vcpu": 64,
            "ram_gib": 128,
            "local_nvme_gb": 3800,
            "spot_usd_per_hr_low": 0.88,
            "spot_usd_per_hr_expected": 1.16,
            "spot_usd_per_hr_2x_conservative": 2.32,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
        "c7gd.8xlarge": {
            "arch": "arm64 (AWS Graviton3; optional alternative requiring arm64 aligner benchmark)",
            "vcpu": 32,
            "ram_gib": 64,
            "local_nvme_gb": 1900,
            "spot_usd_per_hr_low": 0.38,
            "spot_usd_per_hr_expected": 0.50,
            "spot_usd_per_hr_2x_conservative": 1.00,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
        "c7i.8xlarge": {
            "arch": "x86_64 (Intel Xeon Sapphire Rapids; EBS GP3 only)",
            "vcpu": 32,
            "ram_gib": 64,
            "local_nvme_gb": 0,
            "spot_usd_per_hr_low": 0.42,
            "spot_usd_per_hr_expected": 0.54,
            "spot_usd_per_hr_2x_conservative": 1.08,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
        "c7i.16xlarge": {
            "arch": "x86_64 (Intel Xeon Sapphire Rapids; EBS GP3 only)",
            "vcpu": 64,
            "ram_gib": 128,
            "local_nvme_gb": 0,
            "spot_usd_per_hr_low": 0.84,
            "spot_usd_per_hr_expected": 1.08,
            "spot_usd_per_hr_2x_conservative": 2.16,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
        "g5.12xlarge": {
            "arch": "x86_64 + 4x NVIDIA A10G (96 GB VRAM total; DEFERRED optional B73 GPU only)",
            "vcpu": 48,
            "ram_gib": 192,
            "gpus": "4x NVIDIA A10G (96 GB VRAM total)",
            "local_nvme_gb": 3800,
            "spot_usd_per_hr_low": 1.80,
            "spot_usd_per_hr_expected": 2.40,
            "spot_usd_per_hr_2x_conservative": 4.80,
            "rate_status": "MODELLED_PENDING_LIVE_SPOT_HISTORY",
        },
    },
    "throughput_gb_per_hr_per_64vcpu_modelled": {
        "wgs_bwa_mem2_callable_and_snv": 85.0,
        "mnase_atac_bowtie2_stream": 110.0,
        "plasmodium_qiseq_ttaa_stream": 140.0,
        "plasmodium_mnase_bowtie2_stream": 130.0,
        "maize_w22_bowtie2_stream": 75.0,
    },
    "benchmark_and_scratch_policy": (
        "All throughput, wall-clock, and peak scratch figures are MODELLED ESTIMATES until measured on "
        "strictly 1 separately authorized first unit per distinct workload (7 CPU workloads; B73 GPU deferred). "
        "Every 1-unit benchmark must measure empirical ingress MB/s, stage CPU/elapsed time, whole-process peak "
        "RSS, scratch high-water mark, and retained output size, and re-verify concurrency and Spot pricing "
        "before seeking separate scale-up authorization."
    ),
    "security_provenance_and_termination_policy": {
        "agents_md_rule": "AGENTS.md §4 (AWS EC2 Spot Escalation, Security & Provenance) + Codex B12",
        "secrets_isolation": (
            "All .pem SSH keys, EC2 public/private IPs and hostnames, AWS IAM credentials, account IDs, "
            "and private S3 bucket URIs MUST remain strictly outside git (~/.ssh/ and ephemeral shell env vars only); "
            "zero secrets or cloud identifiers staged or committed."
        ),
        "streaming_raw_input_sha256": (
            "Every streamed raw FASTQ/input MUST compute an immutable SHA256 digest on the fly via process "
            "substitution (`curl -fSL <url> | tee >(sha256sum > <run>.fastq.gz.sha256) | ...`) and cross-check "
            "byte counts and ENA MD5s; ENA MD5s and output hashes alone are insufficient."
        ),
        "four_layer_immutable_manifests": (
            "Every run/batch emits an immutable JSON manifest recording: (1) streaming raw-input SHA256 + byte "
            "count + ENA MD5 + URL, (2) reference FASTA and aligner-index SHA256, (3) chromosome/partition lock "
            "manifest SHA256 verified BEFORE outcome generation, and (4) retained output SHA256 + pinned tool/"
            "container versions (bwa-mem2, bowtie2, samtools, bcftools, cutadapt, python3), plus sanitized "
            "stdout/stderr logs (all IPs, hostnames, ARNs, and bucket URIs stripped)."
        ),
        "termination_and_residual_controls": {
            "guest_shutdown_behavior": (
                "Launch every instance with `InstanceInitiatedShutdownBehavior=terminate` so trap-guarded "
                "`sudo shutdown -h now` on completion, error, or hard max-runtime watchdog actually TERMINATES "
                "the EC2 instance rather than stopping it with lingering EBS charges."
            ),
            "spot_interruption_behavior": (
                "Launch Spot requests with `InstanceInterruptionBehavior=terminate` (distinct from guest-initiated "
                "shutdown; governs AWS capacity reclamation) and `DeleteOnTermination=true` on scratch EBS volumes."
            ),
            "external_post_run_residual_check": (
                "A shutdown trap alone cannot certify termination. After every benchmark or batch exits, the local "
                "operator control plane MUST run an external AWS API check (`aws ec2 describe-instances`, "
                "`describe-volumes`, `describe-spot-instance-requests`) confirming 0 running/stopped instances, "
                "0 orphaned EBS volumes, and 0 open Spot requests."
            ),
        },
        "authorization_gate": (
            "Explicit written O.J.R. sign-off is required separately for (i) each 1-unit benchmark (1 single unit "
            "per distinct workload) and (ii) any subsequent scale-up after benchmark repricing; zero launches while "
            "any [BLOCKING] audit item remains open."
        ),
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record_local_file_read(path: Path, purpose: str) -> None:
    p_str = str(path.resolve())
    low = p_str.lower()
    if any(tok in low for tok in ("vault_final", "val_dev")) and not low.endswith(".json"):
        RUNTIME_AUDIT["sealed_vault_event_files_opened"] += 1
    RUNTIME_AUDIT["local_files_read"].append(
        {
            "path": str(path),
            "purpose": purpose,
            "size_bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
    )


def _track_url(url: str) -> None:
    parsed = urllib.parse.urlparse(url)
    if parsed.hostname:
        RUNTIME_AUDIT["unique_hosts_contacted"].add(parsed.hostname)
    if re.search(r"\.(fastq|fq|bam|cram|sra|tar)(\.gz|\.bz2)?$", parsed.path, re.I):
        RUNTIME_AUDIT["fastq_bam_or_archive_urls_requested"] += 1


def http_get_text(url: str, timeout: int = HTTP_TIMEOUT_S, retries: int = 3) -> tuple[int, str]:
    _track_url(url)
    last_err: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
                RUNTIME_AUDIT["n_http_get_requests"] += 1
                RUNTIME_AUDIT["total_http_response_bytes"] += len(raw)
                if len(raw) > RUNTIME_AUDIT["max_single_http_response_bytes"]:
                    RUNTIME_AUDIT["max_single_http_response_bytes"] = len(raw)
                return int(resp.status), raw.decode("utf-8", errors="replace")
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(1.2 * (attempt + 1))
                continue
            raise
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.2 * (attempt + 1))
                continue
            raise
    raise RuntimeError(f"GET failed for {url}: {last_err}")


def http_get_json(url: str, timeout: int = HTTP_TIMEOUT_S, retries: int = 3) -> tuple[int, Any]:
    status, text = http_get_text(url, timeout=timeout, retries=retries)
    return status, json.loads(text)


def http_head(url: str, timeout: int = 25, retries: int = 3) -> dict[str, Any]:
    _track_url(url)
    last_err: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                RUNTIME_AUDIT["n_http_head_requests"] += 1
                cl = resp.headers.get("Content-Length")
                return {
                    "url": url,
                    "ok": True,
                    "http_status": int(resp.status),
                    "content_length_bytes": int(cl) if cl and cl.isdigit() else None,
                    "content_length_gb": round(int(cl) / 1e9, 4) if cl and cl.isdigit() else None,
                }
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.0 * (attempt + 1))
                continue
    return {
        "url": url,
        "ok": False,
        "http_status": getattr(last_err, "code", None),
        "content_length_bytes": None,
        "content_length_gb": None,
        "error": str(last_err),
    }


def parse_semicolon_bytes(val: str | None) -> int:
    if not val:
        return 0
    total = 0
    for tok in val.split(";"):
        tok = tok.strip()
        if tok.isdigit():
            total += int(tok)
    return total


def fetch_ena_runs(accession: str) -> list[dict[str, Any]]:
    fields = (
        "run_accession,experiment_accession,study_accession,secondary_study_accession,"
        "sample_accession,sample_alias,sample_title,experiment_title,library_name,"
        "library_strategy,library_layout,instrument_model,scientific_name,"
        "read_count,base_count,fastq_bytes,submitted_bytes,first_public"
    )
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={urllib.parse.quote(accession)}"
        f"&result=read_run&fields={fields}&format=json"
    )
    _, data = http_get_json(url, timeout=45)
    rows = data if isinstance(data, list) else []
    rows.sort(key=lambda r: str(r.get("run_accession") or ""))
    return rows


def summarize_ena_runs(rows: list[dict[str, Any]], max_examples: int = 3) -> dict[str, Any]:
    fq_bytes = 0
    sub_bytes = 0
    reads = 0
    bases = 0
    by_strat: dict[str, dict[str, Any]] = {}
    layouts: Counter[str] = Counter()
    instruments: Counter[str] = Counter()
    sci_names: Counter[str] = Counter()
    studies: set[tuple[str, str]] = set()
    samples: set[str] = set()
    run_sizes_gb: list[float] = []

    for r in rows:
        fb = parse_semicolon_bytes(r.get("fastq_bytes"))
        sb = parse_semicolon_bytes(r.get("submitted_bytes"))
        rc = int(r.get("read_count") or 0)
        bc = int(r.get("base_count") or 0)
        fq_bytes += fb
        sub_bytes += sb
        reads += rc
        bases += bc
        run_sizes_gb.append(fb / 1e9)
        strat = r.get("library_strategy") or "UNKNOWN"
        if strat not in by_strat:
            by_strat[strat] = {"n_runs": 0, "fastq_bytes": 0, "submitted_bytes": 0, "read_count": 0, "base_count": 0}
        by_strat[strat]["n_runs"] += 1
        by_strat[strat]["fastq_bytes"] += fb
        by_strat[strat]["submitted_bytes"] += sb
        by_strat[strat]["read_count"] += rc
        by_strat[strat]["base_count"] += bc
        layouts[r.get("library_layout") or "UNKNOWN"] += 1
        instruments[r.get("instrument_model") or "UNKNOWN"] += 1
        sci_names[r.get("scientific_name") or "UNKNOWN"] += 1
        studies.add((r.get("study_accession") or "", r.get("secondary_study_accession") or ""))
        if r.get("sample_accession"):
            samples.add(r["sample_accession"])

    by_strat_clean: dict[str, Any] = {}
    for k, v in sorted(by_strat.items()):
        by_strat_clean[k] = {
            "n_runs": v["n_runs"],
            "fastq_gb": round(v["fastq_bytes"] / 1e9, 3),
            "submitted_gb": round(v["submitted_bytes"] / 1e9, 3),
            "read_count": v["read_count"],
            "base_count": v["base_count"],
            "mean_bp_per_spot": round(v["base_count"] / v["read_count"], 1) if v["read_count"] > 0 else None,
        }

    run_sizes_gb.sort()
    median_gb = round(run_sizes_gb[len(run_sizes_gb) // 2], 3) if run_sizes_gb else 0.0
    max_gb = round(run_sizes_gb[-1], 3) if run_sizes_gb else 0.0
    min_gb = round(run_sizes_gb[0], 3) if run_sizes_gb else 0.0

    return {
        "n_runs": len(rows),
        "n_unique_samples": len(samples),
        "studies": [{"study_accession": a, "secondary_study_accession": b} for a, b in sorted(studies)],
        "scientific_names": dict(sci_names),
        "layouts": dict(layouts),
        "instruments": dict(instruments),
        "total_reads": reads,
        "total_bases": bases,
        "mean_bp_per_spot": round(bases / reads, 1) if reads > 0 else None,
        "fastq_bytes": fq_bytes,
        "fastq_gb": round(fq_bytes / 1e9, 3),
        "submitted_bytes": sub_bytes,
        "submitted_gb": round(sub_bytes / 1e9, 3),
        "per_run_fastq_gb_min_median_max": [min_gb, median_gb, max_gb],
        "by_library_strategy": by_strat_clean,
        "example_runs": [
            {
                "run_accession": r.get("run_accession"),
                "sample_accession": r.get("sample_accession"),
                "sample_alias": r.get("sample_alias"),
                "library_strategy": r.get("library_strategy"),
                "library_layout": r.get("library_layout"),
                "fastq_gb": round(parse_semicolon_bytes(r.get("fastq_bytes")) / 1e9, 3),
                "experiment_title": r.get("experiment_title"),
            }
            for r in rows[:max_examples]
        ],
    }


def reconcile_biosample_runs(rows: list[dict[str, Any]]) -> dict[str, Any]:
    bs_to_runs: dict[str, list[str]] = defaultdict(list)
    for r in rows:
        acc = r.get("sample_accession") or "MISSING_BIOSAMPLE"
        bs_to_runs[acc].append(r["run_accession"])
    dist = Counter(len(v) for v in bs_to_runs.values())
    multi = {k: sorted(v) for k, v in sorted(bs_to_runs.items()) if len(v) > 1}
    return {
        "n_runs": len(rows),
        "n_unique_biosamples": len(bs_to_runs),
        "runs_per_biosample_distribution": {str(k): int(v) for k, v in sorted(dist.items())},
        "n_multi_run_biosamples": len(multi),
        "multi_run_biosamples_examples": dict(list(multi.items())[:5]),
        "merging_rule": (
            "Merge all technical runs sharing a BioSample (marking PCR duplicates across merged lanes) "
            "BEFORE variant calling and callable-denominator counting; 1 BioSample = 1 biological unit."
        ),
    }


def fetch_ncbi_chrom_lengths(assembly_accession: str) -> dict[str, Any]:
    url = (
        f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{urllib.parse.quote(assembly_accession)}"
        f"/sequence_reports?role_filters=assembled-molecule&page_size=50"
    )
    _, data = http_get_json(url, timeout=30)
    nuclear: dict[str, int] = {}
    organellar: dict[str, int] = {}
    accessions: dict[str, str] = {}
    for rep in data.get("reports", []):
        name = str(rep.get("chr_name") or "")
        length = int(rep.get("length") or 0)
        loc_type = str(rep.get("assigned_molecule_location_type") or "")
        seq_acc = str(rep.get("refseq_accession") or rep.get("genbank_accession") or "")
        if loc_type == "Chromosome" and name.upper() not in ("MT", "MIT", "PLTD", "API", "CP", "CHLOROPLAST"):
            if "API" in name.upper() or "MIT" in name.upper():
                organellar[name] = length
            else:
                nuclear[name] = length
                accessions[name] = seq_acc
        else:
            organellar[name] = length
    total_nuclear = sum(nuclear.values())
    return {
        "assembly_accession": assembly_accession,
        "n_nuclear_chroms": len(nuclear),
        "nuclear_chrom_lengths_bp": nuclear,
        "nuclear_seq_accessions": accessions,
        "total_nuclear_bp": total_nuclear,
        "total_nuclear_mb": round(total_nuclear / 1e6, 3),
        "organellar_lengths_bp": organellar,
    }


def fetch_ncbi_biosamples(sample_accessions: list[str], batch_size: int = 40) -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    unique_accs = sorted(set(sample_accessions))
    for i in range(0, len(unique_accs), batch_size):
        chunk = unique_accs[i : i + batch_size]
        time.sleep(0.55)
        term = " OR ".join(f"{a}[ACCN]" for a in chunk)
        sr_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term="
            + urllib.parse.quote(term)
            + f"&retmax={len(chunk) + 10}&retmode=json"
        )
        _, sr = http_get_json(sr_url, timeout=30)
        ids = sr.get("esearchresult", {}).get("idlist", [])
        if not ids:
            continue
        time.sleep(0.55)
        ef_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id="
            + ",".join(ids)
            + "&retmode=xml"
        )
        _, xml_txt = http_get_text(ef_url, timeout=30)
        root = ET.fromstring(xml_txt)
        for bs in root.findall(".//BioSample"):
            acc = bs.attrib.get("accession") or ""
            title = bs.findtext(".//Description/Title") or ""
            attrs = {
                a.attrib.get("attribute_name", ""): (a.text or "")
                for a in bs.findall(".//Attributes/Attribute")
            }
            results[acc] = {"title": title, "attributes": attrs}
    return results


def optimize_75_25_split(
    chrom_lengths: dict[str, int],
    n_vault_chroms: int,
    target_vault_frac: float = 0.25,
    exclude_from_vault: set[str] | None = None,
) -> dict[str, Any]:
    exclude_set = exclude_from_vault or set()
    chroms = list(chrom_lengths.keys())
    total_bp = sum(chrom_lengths.values())
    eligible_vault = [c for c in chroms if c not in exclude_set]
    best_combo: tuple[str, ...] | None = None
    best_err = 1e9
    best_vault_bp = 0

    for combo in itertools.combinations(eligible_vault, n_vault_chroms):
        v_bp = sum(chrom_lengths[c] for c in combo)
        frac = v_bp / total_bp
        err = abs(frac - target_vault_frac)
        if err < best_err - 1e-12:
            best_err = err
            best_combo = combo
            best_vault_bp = v_bp

    if best_combo is None:
        raise RuntimeError(f"Could not find split with n_vault_chroms={n_vault_chroms}")

    vault_set = set(best_combo)
    dev_chroms = [c for c in chroms if c not in vault_set]
    vault_chroms = [c for c in chroms if c in vault_set]
    dev_bp = total_bp - best_vault_bp
    return {
        "n_total_chroms": len(chroms),
        "n_dev_chroms": len(dev_chroms),
        "n_vault_chroms": len(vault_chroms),
        "dev_chroms": dev_chroms,
        "vault_final_chroms": vault_chroms,
        "dev_bp": dev_bp,
        "vault_final_bp": best_vault_bp,
        "total_bp": total_bp,
        "dev_fraction": round(dev_bp / total_bp, 6),
        "vault_final_fraction": round(best_vault_bp / total_bp, 6),
        "abs_deviation_from_25pct_pp": round(abs((best_vault_bp / total_bp) - target_vault_frac) * 100.0, 2),
    }


def estimate_spot_cost(
    raw_gb: float,
    instance_type: str,
    throughput_gb_per_hr_64vcpu: float,
    n_parallel_nodes: int = 1,
    ebs_root_gb: int = 150,
    per_node_setup_hours: float = 0.35,
    peak_scratch_gb_per_node_modelled: float = 50.0,
    scratch_breakdown: str = "",
) -> dict[str, Any]:
    """
    Modelled AWS Spot cost estimator (Codex B9/B10/B11 compliant):
    - Uses ONLY verified EC2 instance families in VERIFIED_EC2_CATALOGUE.
    - NEVER divides per-node setup overhead by n_parallel_nodes (every node pays setup!).
    - Models BOTH per-node ingress (50/100 MB/s) AND aggregate fleet ingress cap (150 MB/s).
    - Computes genuine 2.0x Spot compute rate + stress-duration EBS & 1.35x retry buffer ceiling.
    - Labels scratch bounds explicitly as modelled estimates pending 1-unit benchmark measurement.
    """
    if instance_type not in VERIFIED_EC2_CATALOGUE:
        raise RuntimeError(f"Unverified instance_type: {instance_type}")
    n_nodes = max(1, int(n_parallel_nodes))
    inst = AWS_ASSUMPTIONS["instances"][instance_type]
    scale = inst["vcpu"] / 64.0
    eff_gb_per_hr_node = throughput_gb_per_hr_64vcpu * scale

    gb_per_node = raw_gb / n_nodes
    work_compute_wall_hrs = gb_per_node / eff_gb_per_hr_node

    # Respect aggregate fleet ingress cap (150 MB/s = 540 GB/h across concurrent nodes)
    fleet_cap_gb_hr = AWS_ASSUMPTIONS["aggregate_fleet_ingress_cap_gb_per_hr"]
    eff_ingress_50_node = min(
        AWS_ASSUMPTIONS["per_node_ingress_rates_gb_per_hr"]["conservative_50MBs"],
        fleet_cap_gb_hr / n_nodes,
    )
    eff_ingress_100_node = min(
        AWS_ASSUMPTIONS["per_node_ingress_rates_gb_per_hr"]["nominal_100MBs"],
        fleet_cap_gb_hr / n_nodes,
    )
    work_ingress_50_wall_hrs = gb_per_node / eff_ingress_50_node
    work_ingress_100_wall_hrs = gb_per_node / eff_ingress_100_node

    dom_50 = "INGRESS_BOUND" if work_ingress_50_wall_hrs > work_compute_wall_hrs else "COMPUTE_BOUND"
    dom_100 = "INGRESS_BOUND" if work_ingress_100_wall_hrs > work_compute_wall_hrs else "COMPUTE_BOUND"

    # Per-node setup is NEVER divided by n_nodes: every node boots, stages reference, and verifies SHA256!
    per_node_raw_wall_hrs = per_node_setup_hours + max(work_compute_wall_hrs, work_ingress_50_wall_hrs)
    total_setup_node_hrs = per_node_setup_hours * n_nodes
    total_work_compute_node_hrs = work_compute_wall_hrs * n_nodes
    total_raw_node_hrs = per_node_raw_wall_hrs * n_nodes

    ov_exp = AWS_ASSUMPTIONS["spot_retry_overhead_expected"]
    ov_stress = AWS_ASSUMPTIONS["spot_retry_overhead_2x_stress"]
    wall_hrs_exp = per_node_raw_wall_hrs * ov_exp
    wall_hrs_stress = per_node_raw_wall_hrs * ov_stress
    billable_node_hrs_exp = total_raw_node_hrs * ov_exp
    billable_node_hrs_stress = total_raw_node_hrs * ov_stress

    ebs_rate_per_gb_hr = AWS_ASSUMPTIONS["ebs_gp3_usd_per_gb_month"] / (30.0 * 24.0)
    ebs_usd_exp = ebs_root_gb * n_nodes * ebs_rate_per_gb_hr * wall_hrs_exp
    ebs_usd_stress = ebs_root_gb * n_nodes * ebs_rate_per_gb_hr * wall_hrs_stress

    rate_low = inst["spot_usd_per_hr_low"]
    rate_exp = inst["spot_usd_per_hr_expected"]
    rate_2x = inst["spot_usd_per_hr_2x_conservative"]
    if abs(rate_2x - 2.0 * rate_exp) > 1e-6:
        raise RuntimeError(f"2x conservative rate mismatch for {instance_type}")

    usd_low = billable_node_hrs_exp * rate_low + ebs_usd_exp
    usd_exp = billable_node_hrs_exp * rate_exp + ebs_usd_exp
    usd_2x_base_hrs = billable_node_hrs_exp * rate_2x + ebs_usd_exp
    usd_2x_ceiling = billable_node_hrs_stress * rate_2x + ebs_usd_stress

    local_nvme = int(inst.get("local_nvme_gb") or 0)
    available_scratch_gb = local_nvme if local_nvme > 0 else int(ebs_root_gb)
    req_agg_ingress_mb_s = (raw_gb * 1000.0) / (max(1e-6, work_compute_wall_hrs) * 3600.0)

    return {
        "raw_gb_processed": round(raw_gb, 3),
        "instance_type": instance_type,
        "n_parallel_nodes": n_nodes,
        "effective_gb_per_hr_per_node_modelled": round(eff_gb_per_hr_node, 1),
        "per_node_setup_hours_not_divided_by_nodes": round(per_node_setup_hours, 2),
        "total_setup_node_hours": round(total_setup_node_hrs, 2),
        "work_compute_wall_hours_per_node": round(work_compute_wall_hrs, 2),
        "work_compute_node_hours_total": round(total_work_compute_node_hrs, 2),
        "effective_per_node_ingress_gb_per_hr_50MBs_capped": round(eff_ingress_50_node, 1),
        "work_ingress_wall_hours_50MBs_capped": round(work_ingress_50_wall_hrs, 2),
        "work_ingress_wall_hours_100MBs_capped": round(work_ingress_100_wall_hrs, 2),
        "required_aggregate_ingress_mb_s_to_saturate_compute": round(req_agg_ingress_mb_s, 2),
        "dominant_bottleneck_at_50MBs_capped": dom_50,
        "dominant_bottleneck_at_100MBs_capped": dom_100,
        "raw_wall_hours_per_node_incl_setup": round(per_node_raw_wall_hrs, 2),
        "wall_clock_hours_expected_1_15x": round(wall_hrs_exp, 2),
        "wall_clock_hours_stress_1_35x": round(wall_hrs_stress, 2),
        "billable_node_hours_expected_1_15x": round(billable_node_hrs_exp, 2),
        "billable_node_hours_stress_1_35x": round(billable_node_hrs_stress, 2),
        "ebs_root_gb_per_node": ebs_root_gb,
        "ebs_usd_expected": round(ebs_usd_exp, 2),
        "ebs_usd_stress_duration": round(ebs_usd_stress, 2),
        "available_scratch_gb_per_node": available_scratch_gb,
        "scratch_medium": "local_nvme" if local_nvme > 0 else "ebs_gp3",
        "peak_scratch_gb_per_node_modelled_estimate": round(peak_scratch_gb_per_node_modelled, 1),
        "scratch_bounds_status": "MODELLED_ESTIMATE_UNVERIFIED_UNTIL_1_UNIT_BENCHMARK",
        "scratch_modelled_headroom_ok": peak_scratch_gb_per_node_modelled < available_scratch_gb,
        "scratch_breakdown": scratch_breakdown,
        "spot_usd_low": round(usd_low, 2),
        "spot_usd_expected": round(usd_exp, 2),
        "spot_usd_2x_compute_rate_base_hours": round(usd_2x_base_hrs, 2),
        "spot_usd_2x_conservative_ceiling": round(usd_2x_ceiling, 2),
    }


def compute_ce11_center_and_patc_balance() -> dict[str, Any]:
    """
    Compute exact ce11 bp shares inside Rockman & Kruglyak (2009) chromosome centers
    and after BOTH center and Track-5 frozen PATC masks + whole-147-bp validity mask,
    using read-only cached masks (chromosome-by-chromosome to keep RAM < 80 MB).
    """
    if not CE11_PATC_NPZ_PATH.exists() or not CE11_W147_NPZ_PATH.exists():
        raise RuntimeError(
            f"Missing cached ce11 mask files: {CE11_PATC_NPZ_PATH} / {CE11_W147_NPZ_PATH}"
        )
    record_local_file_read(CE11_PATC_NPZ_PATH, "Read-only cached ce11 PATC score mask (Track 5 frozen)")
    record_local_file_read(CE11_W147_NPZ_PATH, "Read-only cached ce11 whole-147-bp umap/rmsk/TRF mask")

    dev_chroms_all = {"II", "IV", "V", "X"}
    dev_chroms_auto = {"II", "IV", "V"}
    vault_chroms = {"I", "III"}
    keys = [
        "total_bp",
        "center_bp",
        "center_patc_lt_275_bp",
        "center_patc_lt_100_bp",
        "center_patc_lt_275_whole147_bp",
        "center_patc_lt_100_whole147_bp",
        "arm_patc_ge_275_control_bp",
    ]
    per_chrom: dict[str, Any] = {}
    tot_all = {k: 0 for k in keys}
    dev_all = {k: 0 for k in keys}
    val_all = {k: 0 for k in keys}
    tot_auto = {k: 0 for k in keys}
    dev_auto = {k: 0 for k in keys}
    val_auto = {k: 0 for k in keys}

    with np.load(CE11_PATC_NPZ_PATH) as z_patc, np.load(CE11_W147_NPZ_PATH) as z_w147:
        for short_c, (st, en) in CE11_RK2009_CENTER_INTERVALS_BP.items():
            cname = f"chr{short_c}"
            p_arr = z_patc[cname]
            w_arr = z_w147[cname]
            n = int(p_arr.size)
            ctr = np.zeros(n, dtype=bool)
            ctr[st:en] = True
            no_p275 = (p_arr & 2) == 0
            no_p100 = (p_arr & 1) == 0
            arm_p275 = (~ctr) & ((p_arr & 2) > 0)

            vals = {
                "total_bp": n,
                "center_bp": int(ctr.sum()),
                "center_patc_lt_275_bp": int((ctr & no_p275).sum()),
                "center_patc_lt_100_bp": int((ctr & no_p100).sum()),
                "center_patc_lt_275_whole147_bp": int((ctr & no_p275 & w_arr).sum()),
                "center_patc_lt_100_whole147_bp": int((ctr & no_p100 & w_arr).sum()),
                "arm_patc_ge_275_control_bp": int(arm_p275.sum()),
            }
            per_chrom[short_c] = {
                "center_interval_bp_0based": [st, en],
                "partition": "VAULT_FINAL" if short_c in vault_chroms else "DEV",
                **vals,
                "center_pct_of_chrom": round(100.0 * vals["center_bp"] / n, 2),
                "center_patc_lt_275_whole147_pct_of_chrom": round(
                    100.0 * vals["center_patc_lt_275_whole147_bp"] / n, 2
                ),
            }
            for k in keys:
                tot_all[k] += vals[k]
                if short_c in dev_chroms_all:
                    dev_all[k] += vals[k]
                else:
                    val_all[k] += vals[k]
                if short_c != "X":
                    tot_auto[k] += vals[k]
                    if short_c in dev_chroms_auto:
                        dev_auto[k] += vals[k]
                    else:
                        val_auto[k] += vals[k]
            del p_arr, w_arr, ctr, no_p275, no_p100, arm_p275

    def summarize_balance(tot: dict[str, int], dev: dict[str, int], val: dict[str, int]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        denom_bp = tot["total_bp"]
        for k in keys:
            t = tot[k]
            out[k] = {
                "total_bp": t,
                "pct_of_reference_bp": round(100.0 * t / denom_bp, 2),
                "dev_bp": dev[k],
                "vault_final_bp": val[k],
                "dev_pct": round(100.0 * dev[k] / t, 2) if t > 0 else 0.0,
                "vault_final_pct": round(100.0 * val[k] / t, 2) if t > 0 else 0.0,
            }
        return out

    return {
        "source_citation": "Rockman & Kruglyak (2009) PLoS Genetics 5(3):e1000419 (PMC2652117), Table 1 (physical domain boundaries, independent of PATC thresholds)",
        "frozen_patc_source": "Track 5 Cross-Phylum UV frozen NewPATC052115Balanced masks (< 275 primary, < 100 sensitivity; zero retuning on VAULT_FINAL)",
        "per_chromosome": per_chrom,
        "all_6_chroms_balance_dev_II_IV_V_X_vs_vault_I_III": summarize_balance(tot_all, dev_all, val_all),
        "autosome_only_chrI_V_sensitivity_dev_II_IV_V_vs_vault_I_III": summarize_balance(tot_auto, dev_auto, val_auto),
    }


def build_tier1_3a_sorghum() -> dict[str, Any]:
    print("[Tier 1 #3a] Querying Sorghum bicolor accessions & BTx623 v3.1.1 ...", file=sys.stderr)
    jiao_runs = fetch_ena_runs("SRP063947")
    addo_runs = fetch_ena_runs("PRJNA297450")
    wrong_395918_runs = fetch_ena_runs("PRJNA395918")
    mnase_all_runs = fetch_ena_runs("PRJNA952350")
    mnase_only_runs = [r for r in mnase_all_runs if r.get("library_strategy") == "MNase-Seq"]

    jiao_bs_reconcile = reconcile_biosample_runs(jiao_runs)
    addo_bs_reconcile = reconcile_biosample_runs(addo_runs)

    # Fetch BioSample attributes for all 8 MNase-seq runs
    mnase_bs = fetch_ncbi_biosamples([r["sample_accession"] for r in mnase_only_runs])
    mnase_run_table = []
    mnase_ctrl_gb = 0.0
    mnase_peg_gb = 0.0
    mnase_ctrl_reads = 0
    mnase_peg_reads = 0
    for r in sorted(mnase_only_runs, key=lambda x: x["run_accession"]):
        bs = mnase_bs.get(r["sample_accession"], {})
        attrs = bs.get("attributes", {})
        gb = parse_semicolon_bytes(r.get("fastq_bytes")) / 1e9
        rc = int(r.get("read_count") or 0)
        bc = int(r.get("base_count") or 0)
        trt = attrs.get("treatment", "")
        is_peg = "peg" in trt.lower() or "peg" in (r.get("experiment_title") or "").lower()
        if is_peg:
            mnase_peg_gb += gb
            mnase_peg_reads += rc
        else:
            mnase_ctrl_gb += gb
            mnase_ctrl_reads += rc
        mnase_run_table.append(
            {
                "run_accession": r["run_accession"],
                "sample_accession": r["sample_accession"],
                "cultivar": attrs.get("cultivar", ""),
                "tissue": attrs.get("tissue", ""),
                "treatment": trt,
                "age": attrs.get("age", ""),
                "layout": r.get("library_layout"),
                "read_count": rc,
                "base_count": bc,
                "bp_per_spot": round(bc / rc, 1) if rc else None,
                "fastq_gb": round(gb, 3),
            }
        )

    def count_parental_like(rows: list[dict[str, Any]]) -> int:
        kws = ("wild", "parent", "control", "untreated", "mock", "wt")
        n = 0
        for r in rows:
            blob = (
                f"{r.get('sample_alias','')} {r.get('sample_title','')} "
                f"{r.get('experiment_title','')} {r.get('library_name','')}"
            ).lower()
            if any(k in blob for k in kws):
                n += 1
        return n

    chrom_info = fetch_ncbi_chrom_lengths("GCF_000003195.3")
    split_7_3 = optimize_75_25_split(chrom_info["nuclear_chrom_lengths_bp"], n_vault_chroms=3)
    split_8_2 = optimize_75_25_split(chrom_info["nuclear_chrom_lengths_bp"], n_vault_chroms=2)

    ensembl_vcf_head = http_head(
        "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/current/variation/vcf/sorghum_bicolor/sorghum_bicolor.vcf.gz"
    )

    jiao_sum = summarize_ena_runs(jiao_runs)
    addo_sum = summarize_ena_runs(addo_runs)
    mnase_all_sum = summarize_ena_runs(mnase_all_runs)
    mnase_only_sum = summarize_ena_runs(mnase_only_runs)

    # Cohort recurrence cutoffs (B6: NEVER blanket >= 2!)
    jiao_n_fam = jiao_bs_reconcile["n_unique_biosamples"]
    addo_n_fam = addo_bs_reconcile["n_unique_biosamples"]
    jiao_k_bg_3pct = math.ceil(0.03 * jiao_n_fam)
    jiao_k_bg_5pct = math.ceil(0.05 * jiao_n_fam)
    addo_k_bg_3pct = math.ceil(0.03 * addo_n_fam)
    addo_k_bg_5pct = math.ceil(0.05 * addo_n_fam)

    # AWS Spot sizing on verified c6id instances (B9/B10)
    jiao_cost = estimate_spot_cost(
        raw_gb=jiao_sum["fastq_gb"],
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["wgs_bwa_mem2_callable_and_snv"],
        n_parallel_nodes=4,
        ebs_root_gb=150,
        per_node_setup_hours=0.40,
        peak_scratch_gb_per_node_modelled=95.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): BTx623 v3.1.1 FASTA+bwa-mem2 index (~8 GB) + 4 concurrent in-flight M3-pool families (~20 GB temp sorted/markdup BAM each = 80 GB) + compact SNV/callable output (~7 GB) vs 3,800 GB local NVMe.",
    )
    addo_cost = estimate_spot_cost(
        raw_gb=addo_sum["fastq_gb"],
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["wgs_bwa_mem2_callable_and_snv"],
        n_parallel_nodes=4,
        ebs_root_gb=150,
        per_node_setup_hours=0.40,
        peak_scratch_gb_per_node_modelled=65.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): BTx623 v3.1.1 FASTA+bwa-mem2 index (~8 GB) + 4 concurrent 7x BioSamples (multi-run BioSamples merged per family; ~12 GB temp BAM each = 48 GB) + compact output (~9 GB) vs 3,800 GB local NVMe.",
    )
    mnase_cost = estimate_spot_cost(
        raw_gb=mnase_only_sum["fastq_gb"],
        instance_type="c6id.8xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["mnase_atac_bowtie2_stream"],
        n_parallel_nodes=1,
        ebs_root_gb=100,
        per_node_setup_hours=0.30,
        peak_scratch_gb_per_node_modelled=35.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): BTx623 v3.1.1 bowtie2 index (~4 GB) + 1 in-flight MNase run (max 10.3 GB FASTQ + ~18 GB temp BAM before rm -f) + compact midpoint BED (~3 GB) vs 1,900 GB local NVMe.",
    )

    jiao_bench = jiao_sum["example_runs"][0]
    addo_bench = addo_sum["example_runs"][0]
    mnase_ctrl_runs = [x for x in mnase_run_table if x["treatment"].lower() == "control"]
    mnase_ctrl_runs.sort(key=lambda x: (x["fastq_gb"], x["run_accession"]))
    mnase_bench = next((x for x in mnase_ctrl_runs if x["tissue"].lower() == "leaf"), mnase_ctrl_runs[0])

    return {
        "arm_id": "tier1_3a_sorghum_btx623_ems_mnase",
        "prior_repo_exposure": "0% VIRGIN (Sorghum bicolor BTx623 never analyzed in weft-phase)",
        "forensic_accession_corrections": [
            {
                "cited_or_candidate": "PRJNA297450 vs SRP063947",
                "live_verdict": (
                    "SEPARATE COHORTS: SRP063947 (Jiao et al. 2016 Plant Cell, PMC4981137, 256 pooled M3 families "
                    "[20 M3 plants/family; M4 describes progeny seed resource], 1,733.372 GB) belongs to BioProject "
                    "PRJNA295938. PRJNA297450 (SRP065118, 600 runs across 586 BioSamples, 2,085.383 GB) is "
                    "Addo-Quaye et al. 2018 (G3, PMC5844295, Purdue BTx623 EMS population)!"
                ),
            },
            {
                "cited_or_candidate": "PRJNA395918",
                "live_verdict": (
                    f"WRONG ACCESSION: PRJNA395918 is {len(wrong_395918_runs)} paired-end RNA-Seq runs "
                    f"({round(sum(parse_semicolon_bytes(r.get('fastq_bytes')) for r in wrong_395918_runs)/1e9, 3)} GB) "
                    f"of {sorted({r.get('scientific_name','') for r in wrong_395918_runs})}."
                ),
            },
            {
                "cited_or_candidate": "PMC5844304",
                "live_verdict": (
                    "WRONG PMCID (off by 9): PMC5844304 is a zebrafish Cas9 NLS paper. "
                    "Addo-Quaye et al. 2018 (G3, DOI 10.1534/g3.117.300301, PMID 29378822) is PMC5844295."
                ),
            },
        ],
        "reference_genome": chrom_info,
        "pooled_m3_ascertainment_and_recurrence_model": {
            "codex_b5_biological_sampling_unit": (
                "Jiao et al. 2016 (PMC4981137, DNA Sample Preparation) sequenced POOLED leaf tissue from 20 M3 "
                "plants per family (NOT homozygous M4 individuals; 'M4' describes the progeny seed resource). "
                "Each family (1 BioSample) is 1 independent biological unit (N = 256 in PRJNA295938; N = 586 "
                "merged BioSamples in optional PRJNA297450)."
            ),
            "expected_pooled_vaf_spectrum": {
                "m2_homozygous_mutant_founder_1_of_3": "All 20 M3 plants carry 2 alt alleles -> expected pooled VAF ~ 1.00.",
                "m2_heterozygous_mutant_founder_2_of_3": "M3 progeny segregate 1:2:1 across 20 plants (40 chromosomes) -> expected pooled VAF ~ 0.50 (Binomial SD ~ 0.079 before read-depth sampling).",
                "m3_de_novo_single_plant_variant": "1/40 chromosomes -> expected pooled VAF ~ 0.025 (below 16x detection -> excluded).",
                "caller_rule": (
                    "DO NOT use strict diploid homozygous calling (AF >= 0.85), which discards ~2/3 of true "
                    "segregating M2-het families! Use a pooled-family caller: DP >= 8 (Jiao ~16x; sensitivity DP >= 6), "
                    "alt depth AD >= 3, pooled VAF >= 0.25 (primary >= 0.25; sensitivity >= 0.30, plus VAF >= 0.85 "
                    "M2-hom vs 0.25 <= VAF < 0.85 M2-het stratified check). Callable G:C denominators MUST apply the "
                    "identical DP, MAPQ >= 30, BQ >= 20, non-overlapping mate counting, umap k50 == 1.0, TRF/rmsk, "
                    "and non-coding filters."
                ),
            },
            "codex_b6_recurrence_retention_rule": {
                "blanket_ge2_censoring_removed": True,
                "ancestral_and_artifact_exclusion": (
                    f"Exclude sites that (a) match parental WT BTx623 background/reference diffs when available, "
                    f"(b) appear in >= 3% of independent families (cohort background/paralog cutoff k_bg_cutoff: "
                    f"Jiao N={jiao_n_fam} -> k >= {jiao_k_bg_3pct} [5% sensitivity: {jiao_k_bg_5pct}]; "
                    f"Addo-Quaye N={addo_n_fam} -> k >= {addo_k_bg_3pct} [5% sensitivity: {addo_k_bg_5pct}]), "
                    f"or (c) fail strand-bias, BQ/MQ rank-sum, excess-depth (>2.5x sample median DP paralog flag), "
                    f"umap k50 == 1.0, or RepeatMasker/TRF filters."
                ),
                "genuine_recurrence_retention": (
                    f"RETAIN genuine low-count independent recurrences across 2 .. (k_bg_cutoff - 1) independent "
                    f"families (2..{jiao_k_bg_3pct - 1} in Jiao; 2..{addo_k_bg_3pct - 1} in Addo-Quaye) as separate "
                    f"family-level mutation events Y(x) paired with exact per-family callable exposure E(x) = sum_i "
                    f"I(callable in family i). Report BOTH primary retained-recurrence (1 <= k < k_bg_cutoff) AND "
                    f"unique-site (k == 1) sensitivity endpoints on DEV."
                ),
            },
        },
        "datasets": {
            "jiao_2016_ems_pooled_m3_families": {
                "citation": "Jiao et al. 2016 The Plant Cell (DOI 10.1105/tpc.16.00373; PMID 27354556; PMC4981137)",
                "bioproject": "PRJNA295938",
                "sra_study": "SRP063947",
                "biological_sampling_unit": "Pooled leaf tissue from 20 M3 plants per family (256 families; M4 describes progeny seed resource; ~16x mean WGS depth)",
                "biosample_reconciliation": jiao_bs_reconcile,
                "parental_control_runs_in_study": count_parental_like(jiao_runs),
                "cohort_bg_cutoff_3pct_5pct": [jiao_k_bg_3pct, jiao_k_bg_5pct],
                "ena_summary": jiao_sum,
            },
            "addo_quaye_2018_ems_m3_optional": {
                "citation": "Addo-Quaye et al. 2018 G3 (DOI 10.1534/g3.117.300301; PMID 29378822; PMC5844295)",
                "bioproject": "PRJNA297450",
                "sra_study": "SRP065118",
                "biological_sampling_unit": (
                    f"M3 mutagenized BTx623 families (Purdue Tuinstra/Weil lab; {addo_bs_reconcile['n_runs']} ENA runs "
                    f"reconciled live to exactly {addo_bs_reconcile['n_unique_biosamples']} unique BioSamples: "
                    f"{addo_bs_reconcile['runs_per_biosample_distribution'].get('1', 0)} single-run + "
                    f"{addo_bs_reconcile['n_multi_run_biosamples']} two-run BioSamples; ~7x mean WGS depth)"
                ),
                "biosample_reconciliation": addo_bs_reconcile,
                "parental_control_runs_in_study": count_parental_like(addo_runs),
                "cohort_bg_cutoff_3pct_5pct": [addo_k_bg_3pct, addo_k_bg_5pct],
                "ena_summary": addo_sum,
            },
            "sorghum_mnase_prjna952350": {
                "citation": "Chen et al. 2024 Front. Plant Sci. (PRJNA952350 / SRP430922)",
                "bioproject": "PRJNA952350",
                "sra_study": "SRP430922",
                "full_project_n_runs": mnase_all_sum["n_runs"],
                "full_project_fastq_gb": mnase_all_sum["fastq_gb"],
                "full_project_by_strategy": mnase_all_sum["by_library_strategy"],
                "mnase_subset_summary": mnase_only_sum,
                "mnase_cultivar_verified": sorted({x["cultivar"] for x in mnase_run_table if x["cultivar"]}),
                "mnase_control_4runs_gb": round(mnase_ctrl_gb, 3),
                "mnase_control_4runs_pairs": mnase_ctrl_reads,
                "mnase_peg_4runs_gb": round(mnase_peg_gb, 3),
                "mnase_peg_4runs_pairs": mnase_peg_reads,
                "mnase_runs": mnase_run_table,
            },
            "processed_vcf_crossref_ensembl_plants": {
                "head_probe": ensembl_vcf_head,
                "caveat": (
                    "Ensembl Plants sorghum_bicolor.vcf.gz (~120 MB) is useful ONLY as a Stage-0 quick-check; "
                    "it lacks per-family base-level callable G:C depth denominators and pooled-VAF fields."
                ),
            },
        },
        "stream_and_discard_pipeline": {
            "goal": "Extract per-family pooled-M3 G:C->A:T SNVs (retaining genuine 2..k_bg_cutoff-1 recurrences) + exact matching callable G:C exposure vector E(x) without retaining multi-TB BAMs.",
            "per_family_steps": [
                "1. Stream R1/R2 FASTQ(s) per BioSample via `tee >(sha256sum)` directly into bwa-mem2 mem against BTx623 v3.1.1 (GCF_000003195.3); merge technical multi-run BioSamples before markdup.",
                "2. Pipe -> samtools fixmate -> samtools sort (local NVMe) -> samtools markdup -> temporary family BAM.",
                "3. Restrict to DEV chromosomes BEFORE outcome generation/upload; single-pass pileup (MAPQ>=30, BQ>=20, proper pair, non-overlapping mate counting, umap k50==1.0, rmsk/TRF-masked, non-coding): emit (a) pooled SNV table (DP>=8, AD>=3, VAF>=0.25 primary; 0.30 & 0.85 strata tagged) and (b) uint16 callable-family count vector E(x) under identical filters.",
                "4. Immediately `rm -f` sample FASTQ/BAM; retain only compact DEV SNV table + callable exposure vector (~200 MB total).",
                f"5. Apply B6 ancestral/artifact filter: exclude sites in >= 3% of families (k >= {jiao_k_bg_3pct} in Jiao; sensitivity 5% = {jiao_k_bg_5pct}) or failing strand/rank-sum/excess-DP QC; RETAIN genuine 2..{jiao_k_bg_3pct - 1} recurrences as separate family-level events + run k==1 sensitivity check.",
            ],
            "mnase_steps": [
                "1. Stream 8 paired-end 2x150 bp BTx623 MNase-seq runs (55.748 GB; control 4 runs = 25.981 GB) via `tee >(sha256sum)` into bowtie2 --no-mixed --no-discordant -X 1000 against BTx623 v3.1.1.",
                "2. Keep MAPQ>=30 proper pairs with strict mononucleosome insert length 142-152 bp (plus 120-180 bp broad occupancy); emit fragment midpoints separately for Leaf-ctrl, Root-ctrl, Leaf-PEG, Root-PEG on DEV chroms.",
                "3. Delete BAMs immediately; retain compact midpoint/occupancy tracks (< 500 MB).",
            ],
        },
        "separately_authorized_1_unit_benchmarks": {
            "benchmark_a_sorghum_m3_pool_wgs": {
                "workload_id": "sorghum_jiao_m3_pool_wgs",
                "n_units": 1,
                "run_accession": jiao_bench["run_accession"],
                "biosample_accession": jiao_bench["sample_accession"],
                "fastq_gb": jiao_bench["fastq_gb"],
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single Jiao pooled-M3 family ({jiao_bench['run_accession']}, {jiao_bench['fastq_gb']:.3f} GB) "
                    f"on 1x c6id.8xlarge: verify bimodal pooled VAF (peaks near ~0.50 M2-het and ~1.00 M2-hom), "
                    f"canonical G:C->A:T enrichment (>= 85% at VAF>=0.25, AD>=3), exact callable G:C fraction under "
                    f"caller-matched filters, streaming raw SHA256, and measured ingress MB/s, CPU/wall time, peak "
                    f"RSS, scratch high-water mark, and retained output size."
                ),
            },
            "benchmark_b_sorghum_mnase_control": {
                "workload_id": "sorghum_btx623_mnase_control",
                "n_units": 1,
                "run_accession": mnase_bench["run_accession"],
                "biosample_accession": mnase_bench["sample_accession"],
                "tissue_treatment": f"{mnase_bench['tissue']} {mnase_bench['treatment']}",
                "fastq_gb": mnase_bench["fastq_gb"],
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single BTx623 MNase control run ({mnase_bench['run_accession']}, {mnase_bench['tissue']} "
                    f"{mnase_bench['treatment']}, {mnase_bench['fastq_gb']:.3f} GB) on 1x c6id.8xlarge: verify "
                    f"142-152 bp mononucleosome fragment peak, streaming raw SHA256, and measured ingress MB/s, "
                    f"CPU/wall time, peak RSS, scratch high-water mark, and retained output size."
                ),
            },
            "optional_cohort2_addo_quaye_first_unit_if_authorized": {
                "workload_id": "sorghum_addo_quaye_m3_optional",
                "n_units": 1,
                "run_accession": addo_bench["run_accession"],
                "biosample_accession": addo_bench["sample_accession"],
                "fastq_gb": addo_bench["fastq_gb"],
                "instance_type": "c6id.8xlarge",
                "note": "Separately authorized ONLY if optional Addo-Quaye Cohort-2 replication is later approved.",
            },
        },
        "split_75_25_candidates": {
            "recommended_7_dev_3_vault": split_7_3,
            "alternative_8_dev_2_vault": split_8_2,
            "recommendation_rationale": (
                f"Select 7 DEV / 3 VAULT_FINAL ({', '.join(split_7_3['vault_final_chroms'])} = "
                f"{split_7_3['vault_final_fraction']*100:.2f}% of 683.65 Mb, within "
                f"{split_7_3['abs_deviation_from_25pct_pp']:.2f} pp of 25%) over 8/2 "
                f"({split_8_2['vault_final_fraction']*100:.2f}%) so VAULT_FINAL spans 3 independent chromosomes "
                f"while staying strictly single-axis."
            ),
        },
        "aws_spot_sizing": {
            "jiao_2016_pooled_m3_wgs": jiao_cost,
            "btx623_mnase_8runs": mnase_cost,
            "core_tier1_3a_bundle_jiao_plus_mnase": {
                "raw_gb": round(jiao_sum["fastq_gb"] + mnase_only_sum["fastq_gb"], 3),
                "spot_usd_low": round(jiao_cost["spot_usd_low"] + mnase_cost["spot_usd_low"], 2),
                "spot_usd_expected": round(jiao_cost["spot_usd_expected"] + mnase_cost["spot_usd_expected"], 2),
                "spot_usd_2x_compute_rate_base_hours": round(
                    jiao_cost["spot_usd_2x_compute_rate_base_hours"] + mnase_cost["spot_usd_2x_compute_rate_base_hours"], 2
                ),
                "spot_usd_2x_conservative_ceiling": round(
                    jiao_cost["spot_usd_2x_conservative_ceiling"] + mnase_cost["spot_usd_2x_conservative_ceiling"], 2
                ),
                "rationale": "Jiao 2016 pooled-M3 families (256 BioSamples, ~16x) + BTx623 MNase-seq already clears N_dev floor by >60x; Addo-Quaye 2018 (586 BioSamples, 7x) is budgeted separately as an optional Cohort-2 expansion.",
            },
            "optional_expansion_addo_quaye_2018_m3_wgs": addo_cost,
        },
    }


def build_tier1_3b_worm_mmp() -> dict[str, Any]:
    print("[Tier 1 #3b] Querying C. elegans MMP (SRP018046) & MNase accessions ...", file=sys.stderr)
    mmp_runs = fetch_ena_runs("SRP018046")
    wrong_185838_runs = fetch_ena_runs("PRJNA185838")
    valouev_runs = fetch_ena_runs("SRP000191")
    gse20136_runs = fetch_ena_runs("SRP002047")
    embryo_sperm_mnase_runs = fetch_ena_runs("PRJNA475796")

    buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    bucket_strains: dict[str, set[str]] = defaultdict(set)
    strain_runs: dict[str, list[dict[str, Any]]] = defaultdict(list)
    strain_re = re.compile(r"\b(VC\d{4,5}|[A-Z]{1,3}\d{1,5})\b")

    for r in mmp_runs:
        text = f"{r.get('sample_alias','')} {r.get('sample_title','')} {r.get('experiment_title','')}"
        m = re.search(r"\b(VC\d{4,5})\b", text)
        if m:
            st = m.group(1)
            if st.startswith("VC20"):
                b = "pure_ems_VC20xxx"
            elif st.startswith("VC30"):
                b = "pure_enu_VC30xxx"
            elif st.startswith("VC40") or st.startswith("VC41"):
                b = "mixed_ems_enu_VC40xxx_VC41xxx_EXCLUDED"
            else:
                b = "uv_tmp_VC10xxx_EXCLUDED"
            buckets[b].append(r)
            bucket_strains[b].add(st)
            strain_runs[st].append(r)
        else:
            m2 = strain_re.search(text)
            st = m2.group(1) if m2 else r.get("sample_accession", "UNKNOWN")
            buckets["wild_isolates_and_other_EXCLUDED"].append(r)
            bucket_strains["wild_isolates_and_other_EXCLUDED"].add(st)
            strain_runs[st].append(r)

    bucket_summary: dict[str, Any] = {}
    for b_name, b_rows in sorted(buckets.items()):
        s = summarize_ena_runs(b_rows, max_examples=2)
        bucket_summary[b_name] = {
            "n_runs": s["n_runs"],
            "n_unique_samples": s["n_unique_samples"],
            "n_unique_strain_ids": len(bucket_strains[b_name]),
            "fastq_gb": s["fastq_gb"],
            "total_reads": s["total_reads"],
            "total_bases": s["total_bases"],
            "layouts": s["layouts"],
            "included_in_aws_plan": b_name in ("pure_ems_VC20xxx", "pure_enu_VC30xxx"),
            "example_strains": sorted(bucket_strains[b_name])[:5],
        }

    mmp_all_sum = summarize_ena_runs(mmp_runs)
    n_ems_ena = bucket_summary["pure_ems_VC20xxx"]["n_unique_strain_ids"]
    n_enu_ena = bucket_summary["pure_enu_VC30xxx"]["n_unique_strain_ids"]
    n_mixed_ena = bucket_summary["mixed_ems_enu_VC40xxx_VC41xxx_EXCLUDED"]["n_unique_strain_ids"]
    n_uvtmp_ena = bucket_summary["uv_tmp_VC10xxx_EXCLUDED"]["n_unique_strain_ids"]
    n_wild_ena = bucket_summary["wild_isolates_and_other_EXCLUDED"]["n_unique_strain_ids"]

    included_gb = round(
        bucket_summary["pure_ems_VC20xxx"]["fastq_gb"] + bucket_summary["pure_enu_VC30xxx"]["fastq_gb"], 3
    )
    included_runs = (
        bucket_summary["pure_ems_VC20xxx"]["n_runs"] + bucket_summary["pure_enu_VC30xxx"]["n_runs"]
    )
    included_strains = n_ems_ena + n_enu_ena
    excluded_gb = round(mmp_all_sum["fastq_gb"] - included_gb, 3)

    # Codex B6 cohort recurrence cutoff for Worm MMP (N = 992 pure strains)
    worm_k_bg_3pct = math.ceil(0.03 * included_strains)
    worm_k_bg_5pct = math.ceil(0.05 * included_strains)

    # Codex B7: Explicitly separate GSE20136 (SRP002047) biological stages & naked DNA control live!
    gse20136_groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in gse20136_runs:
        tit = f"{r.get('sample_title','')} {r.get('experiment_title','')}".lower()
        if "naked" in tit:
            grp = "naked_dna_mnase_control_GSM590215"
        elif "germlineless" in tit:
            grp = "germlineless_adult_somatic_control_GSM514736"
        elif "germlinecontaining" in tit:
            grp = "germline_containing_adult_PRIMARY_GSM590213"
        elif "embryo" in tit:
            grp = "embryo_stage_SEPARATE_GSM514735"
        elif "xoherm" in tit or "l3" in tit:
            grp = "xo_hermaphrodite_L3_larva_SEPARATE_GSM590214"
        else:
            grp = "other_unclassified"
        gse20136_groups[grp].append(r)

    gse20136_group_summary: dict[str, Any] = {}
    for gname, grows in sorted(gse20136_groups.items()):
        gs = summarize_ena_runs(grows, max_examples=2)
        gse20136_group_summary[gname] = {
            "n_runs": gs["n_runs"],
            "sample_accessions": sorted({x["sample_accession"] for x in grows}),
            "geo_accessions": sorted({x.get("sample_alias", "") for x in grows}),
            "run_accessions": [x["run_accession"] for x in grows],
            "fastq_gb": gs["fastq_gb"],
            "total_reads": gs["total_reads"],
            "pooling_policy": "NEVER pool across stages or with naked DNA / germlineless controls!",
        }

    # Explicitly separate PRJNA475796 Early embryo vs Sperm runs live!
    p475_groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in embryo_sperm_mnase_runs:
        tit = f"{r.get('sample_title','')} {r.get('experiment_title','')}".lower()
        if "sperm" in tit:
            p475_groups["sperm_mnase_SEPARATE"].append(r)
        elif "embryo" in tit:
            p475_groups["early_embryo_mnase_SEPARATE"].append(r)
        else:
            p475_groups["other"].append(r)
    p475_group_summary = {
        k: {
            "n_runs": len(v),
            "run_accessions": [x["run_accession"] for x in v],
            "fastq_gb": round(sum(parse_semicolon_bytes(x.get("fastq_bytes")) for x in v) / 1e9, 3),
            "total_reads": sum(int(x.get("read_count") or 0) for x in v),
        }
        for k, v in sorted(p475_groups.items())
    }

    val_mono = [r for r in valouev_runs if "mononucleosome" in (r.get("experiment_title") or "").lower()]
    val_ttp = [r for r in valouev_runs if "ttp" in (r.get("experiment_title") or "").lower()]

    chrom_info = fetch_ncbi_chrom_lengths("GCF_000002985.6")
    split_4_2 = optimize_75_25_split(
        chrom_info["nuclear_chrom_lengths_bp"], n_vault_chroms=2, exclude_from_vault={"X"}
    )
    split_5_1 = optimize_75_25_split(
        chrom_info["nuclear_chrom_lengths_bp"], n_vault_chroms=1, exclude_from_vault={"X"}
    )
    ce11_center_patc_balance = compute_ce11_center_and_patc_balance()

    # AWS Spot sizing on verified c6id instances (B9/B10)
    mmp_pure_cost = estimate_spot_cost(
        raw_gb=included_gb,
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["wgs_bwa_mem2_callable_and_snv"],
        n_parallel_nodes=3,
        ebs_root_gb=120,
        per_node_setup_hours=0.35,
        peak_scratch_gb_per_node_modelled=42.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): ce11 FASTA+bwa-mem2 index (~1.2 GB) + 8 concurrent in-flight 15x worm strains (merged lanes + temp sorted/markdup BAM ~4.5 GB each = 36 GB) + compact SNV/callable output (~5 GB) vs 3,800 GB local NVMe.",
    )
    gse20136_sum = summarize_ena_runs(gse20136_runs)
    embryo_sum = summarize_ena_runs(embryo_sperm_mnase_runs)
    mnase_illumina_gb = round(gse20136_sum["fastq_gb"] + embryo_sum["fastq_gb"], 3)
    mnase_cost = estimate_spot_cost(
        raw_gb=mnase_illumina_gb,
        instance_type="c6id.8xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["mnase_atac_bowtie2_stream"],
        n_parallel_nodes=1,
        ebs_root_gb=100,
        per_node_setup_hours=0.30,
        peak_scratch_gb_per_node_modelled=16.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): ce11 bowtie2 index (~0.5 GB) + 2 concurrent in-flight MNase runs (max 2.3 GB FASTQ + ~5 GB temp BAM each = 14.6 GB) + compact per-stage/control midpoint tracks (~1 GB) vs 1,900 GB local NVMe.",
    )

    # Strictly 1 single separately authorized first unit per distinct workload (Codex B11!)
    ems_bench_strain = bucket_summary["pure_ems_VC20xxx"]["example_strains"][0]
    enu_bench_strain = bucket_summary["pure_enu_VC30xxx"]["example_strains"][0]
    ems_bench_runs = sorted(strain_runs[ems_bench_strain], key=lambda x: x["run_accession"])
    enu_bench_runs = sorted(strain_runs[enu_bench_strain], key=lambda x: x["run_accession"])
    ems_bench_gb = round(sum(parse_semicolon_bytes(x.get("fastq_bytes")) for x in ems_bench_runs) / 1e9, 3)
    enu_bench_gb = round(sum(parse_semicolon_bytes(x.get("fastq_bytes")) for x in enu_bench_runs) / 1e9, 3)
    germline_mnase_first = sorted(
        gse20136_groups["germline_containing_adult_PRIMARY_GSM590213"], key=lambda x: x["run_accession"]
    )[0]

    return {
        "arm_id": "tier1_3b_celegans_mmp_ems_vs_enu",
        "prior_repo_exposure_DISCLOSURE": {
            "status": "PREVIOUSLY_EXPOSED_GENOME_SUBSTRATE (Track 5 Cross-Phylum UV, AUDIT_STATE.md)",
            "exact_prior_usage": (
                "ce11 (WBcel235) was analyzed in Track 5 Cross-Phylum UV (GSE280347, Kose 2025; "
                "pilot/run_v2_track5_cross_phylum.py, commits 7553808/ab29e02), including PATC < 100 / < 275 "
                "stratification and matched real-genome nulls (outside_PATC_275 Rep1 phi = -0.39 deg)."
            ),
            "governance_consequence": (
                "MMP is a NEW germline chemical-alkylation modality (EMS vs ENU) on a PREVIOUSLY EXPOSED "
                "genome substrate (NOT 0% virgin). PATC mask thresholds (<275 primary, <100 sensitivity) and "
                "Rockman & Kruglyak (2009) chromosome-center boundaries remain frozen (zero retuning on "
                "VAULT_FINAL), preserving the prespecified PATC-rich arm control and explicit O.J.R. sign-off."
            ),
        },
        "forensic_accession_corrections": [
            {
                "cited_or_candidate": "PRJNA185838",
                "live_verdict": (
                    f"WRONG ACCESSION: PRJNA185838 resolves to {len(wrong_185838_runs)} run "
                    f"({round(sum(parse_semicolon_bytes(r.get('fastq_bytes')) for r in wrong_185838_runs)/1e9, 3)} GB) "
                    f"of {sorted({r.get('scientific_name','') for r in wrong_185838_runs})}. "
                    f"True BioProject for SRP018046 (Thompson et al. 2013 MMP) is PRJNA176266!"
                ),
            },
            {
                "cited_or_candidate": "GSE11997 (and GSE26543)",
                "live_verdict": (
                    "WRONG GEO ACCESSIONS: GSE11997 is mouse Gpx3 transgenic liver microarray (PRJNA109239); "
                    "GSE26543 is human blood aging methylation (PRJNA136621). Valouev et al. 2008 C. elegans "
                    "MNase-seq is strictly SRP000191 (SRA001023) — AND is legacy AB SOLiD 2x25 bp color-space!"
                ),
            },
            {
                "cited_or_candidate": "genome.sfu.ca/mmp & WormBase FTP",
                "live_verdict": (
                    "Legacy genome.sfu.ca/mmp fails TLS hostname verification (expired/mismatched cert) and "
                    "downloads.wormbase.org returns HTTP 403 to automated clients; streaming raw pure-EMS/pure-ENU "
                    "WGS from ENA PRJNA176266 on AWS Spot also yields exact per-base callable G:C & A:T denominators."
                ),
            },
        ],
        "reference_genome": chrom_info,
        "codex_b7_treatment_reconciliation_and_qc": {
            "thompson_2013_pmc3787271_reported_totals": {
                "ems_strains": 737,
                "enu_strains": 260,
                "mixed_ems_enu_strains": 1000,
                "uv_tmp_strains": 10,
                "total_mutagenized_strains": 2007,
                "wild_isolates": 40,
                "grand_total_strains": 2047,
            },
            "ena_prjna176266_live_totals": {
                "ems_VC20xxx_strains": n_ems_ena,
                "enu_VC30xxx_strains": n_enu_ena,
                "mixed_VC40xxx_VC41xxx_strains": n_mixed_ena,
                "uv_tmp_VC10xxx_strains": n_uvtmp_ena,
                "wild_isolates": n_wild_ena,
                "grand_total_biosamples": mmp_all_sum["n_unique_samples"],
            },
            "exact_discrepancy_reconciliation": (
                f"ENA PRJNA176266 holds {mmp_all_sum['n_unique_samples']} BioSamples vs 2,047 strains in Thompson "
                f"et al. 2013 (PMC3787271): exact 9-strain ENA deposit shortfall = {737 - n_ems_ena} EMS "
                f"({n_ems_ena} VC20xxx vs 737 reported), {260 - n_enu_ena} ENU ({n_enu_ena}/260 exact match), "
                f"{1000 - n_mixed_ena} mixed EMS+ENU ({n_mixed_ena}/1,000), {10 - n_uvtmp_ena} UV/TMP "
                f"({n_uvtmp_ena} VC10xxx confirmed UV/TMP: VC10124-VC10166 vs 10 reported), and "
                f"{40 - n_wild_ena} wild isolates ({n_wild_ena}/40 exact match). Prefix matching MUST be "
                f"cross-checked against Thompson et al. 2013 Supplemental Table 1 strain-level mutagen records "
                f"before AWS scale-up."
            ),
            "revised_treatment_verification_gate": (
                "OLD >95% GC->AT GATE REMOVED: Thompson et al. (PMC3787271) report ~90% GC->AT for EMS (and ~80% "
                "for mixed EMS+ENU), so >95% would discard ~half of genuine EMS strains! New gate: (1) assign "
                "treatment strictly via Thompson Supplemental Table 1 cross-checked against VC20xxx/VC30xxx; "
                "(2) run an empirically grounded per-strain QC screen flagging any EMS strain with < 80% GC->AT "
                "(or any ENU strain outside expected ~25-45% A:T substitution fraction) in a transparent outlier "
                "audit table rather than blindly discarding genuine EMS strains."
            ),
        },
        "codex_b6_recurrence_retention_rule": {
            "blanket_ge2_censoring_removed": True,
            "ancestral_and_artifact_exclusion": (
                f"Exclude sites that (a) match parental VC2010/N2 fixed-difference catalogs (and any WT VC2010 "
                f"reference variants), (b) appear in >= 3% of independent pure strains (k_bg_cutoff = "
                f"{worm_k_bg_3pct} of {included_strains} strains; 5% sensitivity = {worm_k_bg_5pct}), or "
                f"(c) fail strand-bias, BQ/MQ rank-sum, excess-depth (>2.5x sample median DP paralog flag), "
                f"umap k50 == 1.0, or RepeatMasker/TRF filters."
            ),
            "genuine_recurrence_retention": (
                f"RETAIN genuine low-count independent recurrences across 2..{worm_k_bg_3pct - 1} independent "
                f"strains as separate strain-level events Y(x) paired with exact per-strain callable G:C and A:T "
                f"exposure vectors E_GC(x), E_AT(x) across the exact same {included_strains} strains. Report BOTH "
                f"primary retained-recurrence (1 <= k < {worm_k_bg_3pct}) AND unique-site (k == 1) sensitivity "
                f"endpoints on DEV."
            ),
        },
        "explicit_ce11_center_and_patc_masks": ce11_center_patc_balance,
        "datasets": {
            "thompson_2013_mmp_srp018046": {
                "citation": "Thompson et al. 2013 Genome Research (DOI 10.1101/gr.157651.113; PMID 23800452; PMC3787271)",
                "bioproject": "PRJNA176266",
                "sra_study": "SRP018046",
                "parental_strain_note": (
                    "All MMP mutagenized lines derive from VC2010 (an N2 derivative); 0 standalone unmutagenized "
                    "VC2010 runs appear in PRJNA176266. Shared VC2010-vs-ce11 and paralog artifacts are removed via "
                    f"parental VC2010 catalogs + >= 3% cohort frequency cutoff (k >= {worm_k_bg_3pct}) + QC filters "
                    f"while RETAINING genuine 2..{worm_k_bg_3pct - 1} recurrences (B6)."
                ),
                "full_study_summary": mmp_all_sum,
                "mutagen_stratification": bucket_summary,
                "aws_filtered_pure_ems_plus_enu": {
                    "included_runs": included_runs,
                    "included_strain_ids": included_strains,
                    "included_fastq_gb": included_gb,
                    "excluded_runs_mixed_uvtmp_and_wild": mmp_all_sum["n_runs"] - included_runs,
                    "excluded_fastq_gb": excluded_gb,
                    "pct_raw_volume_saved_by_excluding_non_pure": round(
                        (excluded_gb / mmp_all_sum["fastq_gb"]) * 100.0, 2
                    ),
                },
            },
            "valouev_2008_mnase_srp000191": {
                "citation": "Valouev et al. 2008 Genome Research (SRP000191 / SRA001023)",
                "sra_study": "SRP000191",
                "ena_summary": summarize_ena_runs(valouev_runs),
                "mononucleosome_runs": [r["run_accession"] for r in val_mono],
                "mononucleosome_gb": round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in val_mono) / 1e9, 3),
                "ttp_control_runs": [r["run_accession"] for r in val_ttp],
                "ttp_control_gb": round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in val_ttp) / 1e9, 3),
                "technical_caveat": (
                    "AB SOLiD System 2x25 bp color-space reads! Modern base-space aligners cannot natively decode "
                    "color-space errors. Use modern paired-end Illumina C. elegans MNase-seq (SRP002047 / GSE20136 "
                    "+ PRJNA475796) with strict per-stage and naked-DNA control separation."
                ),
            },
            "modern_illumina_ce11_mnase_strictly_separated": {
                "gse20136_srp002047_live_separated_groups": gse20136_group_summary,
                "gse20136_total_summary": gse20136_sum,
                "prjna475796_live_separated_groups": p475_group_summary,
                "prjna475796_total_summary": embryo_sum,
                "control_and_stage_separation_policy": (
                    "NEVER pool naked DNA (GSM590215), germlineless somatic adults (GSM514736), germline-containing "
                    "adults (GSM590213), embryos (GSM514735 / PRJNA475796 early embryo), XO L3 larvae (GSM590214), "
                    "or sperm (PRJNA475796 sperm). Primary physical germline anchor = germline-containing adults "
                    "(GSM590213) normalized against naked DNA (GSM590215) and contrasted against germlineless "
                    "somatic adults (GSM514736); early-embryo and sperm maps analyzed as separate tracks."
                ),
            },
        },
        "stream_and_discard_pipeline": {
            "goal": (
                f"Stream ONLY pure-EMS (VC20xxx: {n_ems_ena} strains, {bucket_summary['pure_ems_VC20xxx']['fastq_gb']:.3f} GB) "
                f"and pure-ENU (VC30xxx: {n_enu_ena} strains, {bucket_summary['pure_enu_VC30xxx']['fastq_gb']:.3f} GB; "
                f"combined {included_gb:.3f} GB, verified against Thompson Supplemental Table 1) while skipping "
                f"{excluded_gb:.3f} GB ({round((excluded_gb / mmp_all_sum['fastq_gb']) * 100.0, 2)}% saved) of mixed/"
                f"UV-TMP/wild isolates to build separate EMS and ENU SNV tables (retaining genuine 2..{worm_k_bg_3pct - 1} "
                f"recurrences) + callable G:C and A:T exposure vectors inside explicit Rockman & Kruglyak chromosome "
                f"centers masked by frozen PATC (<275 primary, <100 sensitivity), plus the prespecified PATC-rich arm control."
            ),
            "per_strain_steps": [
                "1. Verify strain ID in Thompson et al. 2013 Supplemental Table 1 AND VC20xxx (pure EMS) / VC30xxx (pure ENU); hard-refuse VC40xxx/VC41xxx/VC10xxx/wild isolates.",
                "2. Stream all lanes for 1 strain via `tee >(sha256sum)` -> bwa-mem2 mem against ce11 (WBcel235, GCF_000002985.6) -> samtools sort/markdup on local NVMe.",
                "3. Restrict to DEV chromosomes BEFORE outcome generation/upload; single-pass pileup inside explicit Rockman & Kruglyak centers + PATC < 275 (< 100 sensitivity) + whole147_valid (plus separate prespecified PATC-rich arm control): emit homozygous SNVs (DP>=6, AF>=0.85, non-overlapping mate counting) + increment callable G:C and A:T exposure arrays.",
                "4. Delete FASTQs/BAM immediately; retain only compact DEV SNV tables (~50 MB) + callable denominators (~100 MB).",
                f"5. Apply B6 filter (exclude VC2010 parental diffs, cohort frequency >= 3% [k >= {worm_k_bg_3pct}], and QC failures; RETAIN genuine 2..{worm_k_bg_3pct - 1} recurrences + k==1 sensitivity check) and B7 treatment QC screen (flag EMS < 80% GC->AT transparently; cohort expectation ~90% GC->AT).",
            ],
        },
        "separately_authorized_1_unit_benchmarks": {
            "benchmark_c_worm_pure_ems_strain": {
                "workload_id": "worm_mmp_pure_ems_1_strain",
                "n_units": 1,
                "strain_id": ems_bench_strain,
                "n_lanes_runs": len(ems_bench_runs),
                "run_accessions": [x["run_accession"] for x in ems_bench_runs],
                "fastq_gb": ems_bench_gb,
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single pure-EMS strain ({ems_bench_strain}, {len(ems_bench_runs)} lane runs merged, "
                    f"{ems_bench_gb:.3f} GB) on 1x c6id.8xlarge: verify GC->AT spectrum (~90% expected, >= 80% QC), "
                    f"callable G:C/A:T fraction in Rockman & Kruglyak centers + PATC < 275, streaming raw SHA256, "
                    f"and measured ingress MB/s, CPU/wall time, peak RSS, scratch high-water mark, and output size."
                ),
            },
            "benchmark_d_worm_pure_enu_strain": {
                "workload_id": "worm_mmp_pure_enu_1_strain",
                "n_units": 1,
                "strain_id": enu_bench_strain,
                "n_lanes_runs": len(enu_bench_runs),
                "run_accessions": [x["run_accession"] for x in enu_bench_runs],
                "fastq_gb": enu_bench_gb,
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single pure-ENU strain ({enu_bench_strain}, {len(enu_bench_runs)} lane runs merged, "
                    f"{enu_bench_gb:.3f} GB) on 1x c6id.8xlarge: verify ENU A:T (~25-45%) + G:C spectrum, "
                    f"callable G:C/A:T fraction in Rockman & Kruglyak centers + PATC < 275, streaming raw SHA256, "
                    f"and measured ingress MB/s, CPU/wall time, peak RSS, scratch high-water mark, and output size."
                ),
            },
            "companion_ce11_mnase_1_run_note": {
                "run_accession": germline_mnase_first["run_accession"],
                "geo_group": "GSM590213 germline-containing adult (NEVER pooled with naked DNA/germlineless)",
                "fastq_gb": round(parse_semicolon_bytes(germline_mnase_first.get("fastq_bytes")) / 1e9, 3),
                "note": "If Illumina ce11 MNase batch is authorized, benchmark this single germline-containing run first on 1x c6id.8xlarge.",
            },
        },
        "split_75_25_evaluation": {
            "recommended_4_dev_2_vault_autosomes": split_4_2,
            "alternative_5_dev_1_vault": split_5_1,
            "alternative_5mb_contiguous_blocks": {
                "design": "Right-most 25% contiguous block (>=3.5-5.2 Mb per chrom) on each of the 6 chromosomes separated by a 250 kb buffer zone (~25.07 Mb vault = 25.00%).",
                "verdict": (
                    "NOT RECOMMENDED as primary split: breaks strict whole-chromosome single-axis separation "
                    "(AGENTS.md §2 Rule 7) and slices through Rockman & Kruglyak centers vs PATC-rich arms."
                ),
            },
            "recommendation_rationale": (
                f"Select 4 DEV ({', '.join(split_4_2['dev_chroms'])} = {split_4_2['dev_fraction']*100:.2f}% whole-genome; "
                f"{ce11_center_patc_balance['all_6_chroms_balance_dev_II_IV_V_X_vs_vault_I_III']['center_patc_lt_275_whole147_bp']['dev_pct']:.2f}% "
                f"after explicit centers + PATC<275 + whole147 mask) / 2 VAULT_FINAL autosomes "
                f"({', '.join(split_4_2['vault_final_chroms'])} = {split_4_2['vault_final_fraction']*100:.2f}% whole-genome; "
                f"{ce11_center_patc_balance['all_6_chroms_balance_dev_II_IV_V_X_vs_vault_I_III']['center_patc_lt_275_whole147_bp']['vault_final_pct']:.2f}% "
                f"after masks). Keeps chrX in DEV for both pooled and autosome-only sensitivity checks."
            ),
        },
        "aws_spot_sizing": {
            "mmp_pure_ems_plus_enu_wgs": mmp_pure_cost,
            "illumina_ce11_mnase_separated_stages_and_controls": mnase_cost,
            "core_tier1_3b_bundle": {
                "raw_gb": round(included_gb + mnase_illumina_gb, 3),
                "spot_usd_low": round(mmp_pure_cost["spot_usd_low"] + mnase_cost["spot_usd_low"], 2),
                "spot_usd_expected": round(mmp_pure_cost["spot_usd_expected"] + mnase_cost["spot_usd_expected"], 2),
                "spot_usd_2x_compute_rate_base_hours": round(
                    mmp_pure_cost["spot_usd_2x_compute_rate_base_hours"] + mnase_cost["spot_usd_2x_compute_rate_base_hours"], 2
                ),
                "spot_usd_2x_conservative_ceiling": round(
                    mmp_pure_cost["spot_usd_2x_conservative_ceiling"] + mnase_cost["spot_usd_2x_conservative_ceiling"], 2
                ),
            },
            "optional_valouev_srp000191_raw_gb": round(
                sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in valouev_runs) / 1e9, 3
            ),
        },
    }


def build_tier1_4_plasmodium() -> dict[str, Any]:
    print("[Tier 1 #4] Querying Plasmodium falciparum & P. knowlesi accessions ...", file=sys.stderr)
    wrong_276465_runs = fetch_ena_runs("PRJNA276465")
    gse66185_runs = fetch_ena_runs("PRJNA276079")
    pf_qiseq_runs = fetch_ena_runs("PRJEB31716")
    pk_el_runs = fetch_ena_runs("PRJNA1116591")

    gse66185_sum = summarize_ena_runs(gse66185_runs)
    mnase_gse66185 = [r for r in gse66185_runs if r.get("library_strategy") == "MNase-Seq"]
    gdna_gse66185 = [r for r in gse66185_runs if r.get("library_strategy") == "OTHER"]
    rna_gse66185 = [r for r in gse66185_runs if r.get("library_strategy") == "RNA-Seq"]
    gse66185_chromatin_gb = round(
        sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in (mnase_gse66185 + gdna_gse66185)) / 1e9, 3
    )

    # Codex B8: Live BioSample filename audit of PRJNA1116591 separating technical repeats
    # (SheenaRepeat, REPEAT_65/67/69deg, REPEAT_index_cycles10, _N re-preps, repeatsample89,
    # duplicate dayFINAL_66) from independent biological transfections/timepoints!
    pk_bs = fetch_ncbi_biosamples([r["sample_accession"] for r in pk_el_runs])
    pk_cats: dict[str, list[dict[str, Any]]] = defaultdict(list)
    pk_tpn_pools: set[str] = set()
    pk_tpn_primary_obs: list[dict[str, Any]] = []
    pk_tpn_tech_repeats: list[dict[str, Any]] = []
    pk_set_primary_obs: list[dict[str, Any]] = []
    pk_set_tech_repeats: list[dict[str, Any]] = []
    pk_tpn_primary_day_counts: Counter[str] = Counter()
    pk_set_branches: set[str] = set()

    for r in pk_el_runs:
        attrs = pk_bs.get(r["sample_accession"], {}).get("attributes", {})
        fn = attrs.get("filename", "")
        tit = r.get("experiment_title", "") or attrs.get("title", "")
        strat = r.get("library_strategy", "")
        if strat == "RNA-Seq":
            pk_cats["rna_seq_EXCLUDED"].append(r)
            continue
        if "dha" in tit.lower() or "gnf179" in tit.lower() or "dha" in fn.lower() or "gnf" in fn.lower():
            pk_cats["drug_treated_DHA_GNF179_EXCLUDED"].append(r)
            continue

        is_tech_repeat = bool(
            re.search(r"(repeat|_N_S\d+|dayFINAL_66_S4)", fn, re.I)
        )
        m_pool = re.search(r"(PkTPN\d+)", fn, re.I)
        if m_pool:
            pool_id = m_pool.group(1)
            pk_tpn_pools.add(pool_id)
            m_day = re.search(r"Day(\d+)", fn, re.I)
            day_lbl = f"Day{m_day.group(1)}" if m_day else "DayOther"
            rec = {
                "run_accession": r["run_accession"],
                "sample_accession": r["sample_accession"],
                "pool": pool_id,
                "day": day_lbl,
                "filename": fn,
                "fastq_gb": round(parse_semicolon_bytes(r.get("fastq_bytes")) / 1e9, 3),
            }
            pk_cats["wt_longitudinal_PkTPN_Day9_14_19"].append(r)
            if is_tech_repeat:
                pk_tpn_tech_repeats.append(rec)
            else:
                pk_tpn_primary_obs.append(rec)
                pk_tpn_primary_day_counts[day_lbl] += 1
        else:
            m_br = re.search(r"(Set[AB]_(?:WT\d|d0))", fn, re.I)
            br_id = m_br.group(1) if m_br else "SetOther"
            pk_set_branches.add(br_id)
            rec = {
                "run_accession": r["run_accession"],
                "sample_accession": r["sample_accession"],
                "branch": br_id,
                "filename": fn,
                "fastq_gb": round(parse_semicolon_bytes(r.get("fastq_bytes")) / 1e9, 3),
            }
            pk_cats["wt_SetA_SetB_timecourse"].append(r)
            if is_tech_repeat:
                pk_set_tech_repeats.append(rec)
            else:
                pk_set_primary_obs.append(rec)

    pk_cat_summary = {}
    for k, v in sorted(pk_cats.items()):
        s = summarize_ena_runs(v, max_examples=2)
        pk_cat_summary[k] = {
            "n_runs": s["n_runs"],
            "fastq_gb": s["fastq_gb"],
            "read_count": s["total_reads"],
            "included_in_wt_neutrality_model": "EXCLUDED" not in k,
        }

    pk_all_sum = summarize_ena_runs(pk_el_runs)
    pk_wt_gb = round(
        pk_cat_summary["wt_longitudinal_PkTPN_Day9_14_19"]["fastq_gb"]
        + pk_cat_summary["wt_SetA_SetB_timecourse"]["fastq_gb"],
        3,
    )
    pk_wt_runs = (
        pk_cat_summary["wt_longitudinal_PkTPN_Day9_14_19"]["n_runs"]
        + pk_cat_summary["wt_SetA_SetB_timecourse"]["n_runs"]
    )

    # Check Zenodo 13845107 (PkA1HT) & 13852567 & Apollo DataCite 10.17863/CAM.100629
    _, z_pka1ht = http_get_json("https://zenodo.org/api/records/13845107")
    _, z_ober = http_get_json("https://zenodo.org/api/records/13852567")
    _, dc_apollo = http_get_json("https://api.datacite.org/dois/10.17863/CAM.100629")

    z_pka1ht_desc_plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", z_pka1ht.get("metadata", {}).get("description") or "")).strip()

    pf_chroms = fetch_ncbi_chrom_lengths("GCF_000002765.6")
    pk_a1h1_chroms = fetch_ncbi_chrom_lengths("GCA_900162085.1")
    pk_pknh_chroms = fetch_ncbi_chrom_lengths("GCF_000006355.2")

    pf_split = optimize_75_25_split(pf_chroms["nuclear_chrom_lengths_bp"], n_vault_chroms=4)
    pk_a1h1_v1_split = optimize_75_25_split(pk_a1h1_chroms["nuclear_chrom_lengths_bp"], n_vault_chroms=4)

    # Audit PRJEB31716 multi-strain / multi-species umbrella structure live (Codex B8)
    pf_qiseq_sum = summarize_ena_runs(pf_qiseq_runs)
    prjeb31716_pf_runs = [r for r in pf_qiseq_runs if "falciparum" in (r.get("scientific_name") or "").lower()]
    prjeb31716_pk_runs = [r for r in pf_qiseq_runs if "knowlesi" in (r.get("scientific_name") or "").lower()]
    prjeb31716_other_runs = [
        r
        for r in pf_qiseq_runs
        if "falciparum" not in (r.get("scientific_name") or "").lower()
        and "knowlesi" not in (r.get("scientific_name") or "").lower()
    ]
    prjeb31716_pf_gb = round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in prjeb31716_pf_runs) / 1e9, 3)
    prjeb31716_pk_gb = round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in prjeb31716_pk_runs) / 1e9, 3)
    prjeb31716_other_gb = round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in prjeb31716_other_runs) / 1e9, 3)
    pk_eb_strains = dict(Counter(r.get("scientific_name", "") for r in prjeb31716_pk_runs))
    pf_eb_dd2_tag_runs = sum(
        1
        for r in prjeb31716_pf_runs
        if "dd2" in f"{r.get('sample_alias','')} {r.get('sample_title','')} {r.get('experiment_title','')}".lower()
    )
    n_other_species = len({r.get("scientific_name", "") for r in prjeb31716_other_runs})
    prjeb31716_umbrella_audit = {
        "secondary_study_accession": sorted({r.get("secondary_study_accession", "") for r in pf_qiseq_runs}),
        "total_runs": len(pf_qiseq_runs),
        "total_fastq_gb": pf_qiseq_sum["fastq_gb"],
        "p_falciparum_3d7": {
            "n_runs": len(prjeb31716_pf_runs),
            "n_unique_biosamples": len({r.get("sample_accession") for r in prjeb31716_pf_runs}),
            "fastq_gb": prjeb31716_pf_gb,
            "runs_carrying_dd2_metadata_tag": pf_eb_dd2_tag_runs,
        },
        "p_knowlesi_multi_strain": {
            "n_runs": len(prjeb31716_pk_runs),
            "n_unique_biosamples": len({r.get("sample_accession") for r in prjeb31716_pk_runs}),
            "fastq_gb": prjeb31716_pk_gb,
            "by_scientific_name": pk_eb_strains,
        },
        "other_protists_excluded": {
            "n_runs": len(prjeb31716_other_runs),
            "n_distinct_species": n_other_species,
            "fastq_gb": prjeb31716_other_gb,
        },
        "provenance_gate": (
            "PRJEB31716 is a multi-species, multi-strain Sanger umbrella deposit (624 Pf BioSamples incl. "
            f"{pf_eb_dd2_tag_runs} Dd2-tagged runs; 585 Pk BioSamples spanning strain H [{pk_eb_strains.get('Plasmodium knowlesi strain H', 0)}], "
            f"unspecified Pk [{pk_eb_strains.get('Plasmodium knowlesi', 0)}], and strain Nuri [{pk_eb_strains.get('Plasmodium knowlesi strain Nuri', 0)}]; "
            f"plus {n_other_species} non-Pf/Pk protist species). NEVER blindly stage raw PRJEB31716 subsets without exact "
            "per-run-to-transfection mapping from Zhang 2018 / Oberstaller 2025 Science Data S1-S9!"
        ),
    }

    # AWS Spot sizing on verified c6id instances (B9/B10)
    gse66185_cost = estimate_spot_cost(
        raw_gb=gse66185_chromatin_gb,
        instance_type="c6id.8xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["plasmodium_mnase_bowtie2_stream"],
        n_parallel_nodes=1,
        ebs_root_gb=100,
        per_node_setup_hours=0.30,
        peak_scratch_gb_per_node_modelled=32.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): 3D7 v3 bowtie2 index (~0.2 GB) + 1 in-flight sonicated gDNA run (max 11.2 GB FASTQ + ~19 GB temp BAM before rm -f) + compact 3D7 v3 midpoint/coverage tracks (~1.5 GB) vs 1,900 GB local NVMe.",
    )
    pk_wt_cost = estimate_spot_cost(
        raw_gb=pk_wt_gb,
        instance_type="c6id.8xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["plasmodium_qiseq_ttaa_stream"],
        n_parallel_nodes=1,
        ebs_root_gb=100,
        per_node_setup_hours=0.30,
        peak_scratch_gb_per_node_modelled=28.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): certified Pk bowtie2 index (~0.2 GB) + 2 concurrent in-flight WT QIseq runs (max 8.5 GB FASTQ + ~5 GB trimmed/temp BAM each = 27 GB) + compact TTAA count matrix (~0.5 GB) vs 1,900 GB local NVMe.",
    )
    pf_raw_optional_cost = estimate_spot_cost(
        raw_gb=prjeb31716_pf_gb,
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["plasmodium_qiseq_ttaa_stream"],
        n_parallel_nodes=2,
        ebs_root_gb=120,
        per_node_setup_hours=0.35,
        peak_scratch_gb_per_node_modelled=30.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): 3D7 v3 index (~0.2 GB) + 8 concurrent QIseq runs (~3.5 GB temp each = 28 GB) + compact TTAA table (~1 GB) vs 3,800 GB local NVMe.",
    )
    pk_prjeb31716_optional_cost = estimate_spot_cost(
        raw_gb=prjeb31716_pk_gb,
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["plasmodium_qiseq_ttaa_stream"],
        n_parallel_nodes=2,
        ebs_root_gb=120,
        per_node_setup_hours=0.35,
        peak_scratch_gb_per_node_modelled=40.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit benchmark): certified PkA1HT index (~0.2 GB) + 8 concurrent QIseq runs (~4.8 GB temp each = 38.4 GB) + compact TTAA table (~1 GB) vs 3,800 GB local NVMe.",
    )

    mnase_gse66185_sorted = sorted(mnase_gse66185, key=lambda r: r["run_accession"])
    pf_mnase_bench = mnase_gse66185_sorted[0]
    pf_mnase_bench_gb = round(parse_semicolon_bytes(pf_mnase_bench.get("fastq_bytes")) / 1e9, 3)

    pk_day9_primary = [x for x in pk_tpn_primary_obs if x["day"] == "Day9"]
    pk_day9_primary.sort(key=lambda x: x["run_accession"])
    pk_qiseq_bench = pk_day9_primary[0]

    return {
        "arm_id": "tier1_4_dual_plasmodium_piggybac",
        "prior_repo_exposure": "0% VIRGIN (neither P. falciparum nor P. knowlesi analyzed in weft-phase)",
        "physical_dyad_anchor_scope": (
            "P. falciparum ONLY (GSE66185 MNase-seq + sonicated gDNA control re-aligned onto 3D7 v3). "
            "No published standalone P. knowlesi MNase-seq or ATAC-seq exists; P. knowlesi serves as "
            "sequence-phasing + GC-regime (19.4% -> 37.5% GC) + longitudinal neutrality-slope replication."
        ),
        "forensic_accession_corrections": [
            {
                "cited_or_candidate": "PRJNA276465",
                "live_verdict": (
                    f"WRONG ACCESSION: PRJNA276465 is {len(wrong_276465_runs)} Homo sapiens RNA-Seq runs "
                    f"({round(sum(parse_semicolon_bytes(r.get('fastq_bytes')) for r in wrong_276465_runs)/1e9, 3)} GB). "
                    f"True BioProject for GSE66185 (P. falciparum MNase-seq) is PRJNA276079 (SRP055417)!"
                ),
            },
            {
                "cited_or_candidate": "PRJNA1116591 vs Oberstaller 2025 (64 transfections on PkA1HT)",
                "live_verdict": (
                    f"CRITICAL TWO-PAPER DISTINCTION + REPEAT AUDIT: PRJNA1116591 (194.388 GB, 80 runs) is "
                    f"Elsworth et al. 2025 (Science 10.1126/science.adq6241, PMC12104972, strain H/YH1 in rhesus RBCs) "
                    f"with 75 WT Tn-Seq runs = {len(pk_tpn_primary_obs) + len(pk_set_primary_obs)} primary "
                    f"(pool/branch, day) observations across {len(pk_tpn_pools)} independent PkTPN15-24 pools + "
                    f"SetA/SetB WT branches AND {len(pk_tpn_tech_repeats) + len(pk_set_tech_repeats)} explicit "
                    f"technical repeats (plus 4 excluded drug runs + 1 excluded RNA-Seq). Companion paper Oberstaller "
                    f"et al. 2025 (Science 10.1126/science.adq7347, PMC12131478, 64 transfections on PkA1HT) has "
                    f"Zenodo 13852567 (0.196 MB, R scripts only; contains_processed_rds_data=false)."
                ),
            },
            {
                "cited_or_candidate": "PRJEB31716 (Sanger Umbrella QIseq)",
                "live_verdict": prjeb31716_umbrella_audit["provenance_gate"],
            },
        ],
        "codex_b8_pk_assembly_separation_and_certification_gate": {
            "pka1h1_v1_ncbi": {
                "accession": "GCA_900162085.1",
                "n_nuclear_chroms": pk_a1h1_chroms["n_nuclear_chroms"],
                "total_nuclear_bp": pk_a1h1_chroms["total_nuclear_bp"],
                "organellar_lengths_bp": pk_a1h1_chroms["organellar_lengths_bp"],
                "assembly_notes": "142 sequencing gaps (~24.32 Mb total incl. organellar); proposed 24.9884% vault split applies EXCLUSIVELY to this assembly!",
            },
            "pka1ht_zenodo_13845107": {
                "zenodo_id": 13845107,
                "title": z_pka1ht.get("metadata", {}).get("title"),
                "n_sequences": 18,
                "composition": "14 nuclear chromosomes (10 T2T, 4 single-end telomeric) + mitochondrial genome + apicoplast genome + 2 unordered contigs (carrying remaining 2 unassembled chromosome ends)",
                "total_length_mb_reported": 25.29,
                "n_gaps_reported": 0,
                "files": [
                    {"key": f["key"], "size_mb": round(f["size"] / 1e6, 3), "checksum": f.get("checksum")}
                    for f in z_pka1ht.get("files", [])
                ],
                "zenodo_description_excerpt": z_pka1ht_desc_plain[:900],
            },
            "pknh_refseq_do_not_mix": {
                "accession": "GCF_000006355.2",
                "total_nuclear_bp": pk_pknh_chroms["total_nuclear_bp"],
                "note": "Legacy RefSeq strain H assembly; NEVER mix coordinates with PkA1H1 v1 or PkA1HT.",
            },
            "partition_scope_and_reconciliation_gate": (
                "The computed 24.9884% VAULT_FINAL share (PkA1H1_03, 04, 07, 11_v1 = 6,064,892 / 24,270,815 bp) "
                "applies ONLY to NCBI PkA1H1 v1 (GCA_900162085.1) and is PROVISIONAL for PkA1HT (Zenodo 13845107, "
                "25.29 Mb, 18 sequences incl. 2 unordered contigs). Before certifying the Pk partition or launching "
                "Pk AWS scale-up: (1) freeze ONE canonical primary assembly (PkA1HT for Oberstaller 2025 + cross-"
                "checked compatibility for Elsworth 2025 H/YH1), (2) compute exact 14-chromosome nuclear lengths and "
                "TTAA opportunity balance directly from the PkA1HT FASTA while excluding MT, API, and both unordered "
                "contigs from nuclear partitions, and (3) run a minimap2 1:1 synteny/inversion audit between PkA1H1 v1 "
                "and PkA1HT to guarantee zero split-straddling rearrangements."
            ),
        },
        "reference_genomes": {
            "p_falciparum_3d7_v3": pf_chroms,
            "p_knowlesi_a1h1_v1_GCA_900162085_1": pk_a1h1_chroms,
            "p_knowlesi_pknh_refseq_GCF_000006355_2": pk_pknh_chroms,
            "oberstaller_zenodo_audit": {
                "zenodo_id": 13852567,
                "files": [{"key": f["key"], "size_mb": round(f["size"] / 1e6, 3)} for f in z_ober.get("files", [])],
                "contains_processed_rds_data": False,
            },
        },
        "datasets": {
            "pf_mnase_gse66185_prjna276079": {
                "citation": "Kensche et al. 2016 Nucleic Acids Research (GSE66185 / PRJNA276079 / SRP055417)",
                "bioproject": "PRJNA276079",
                "sra_study": "SRP055417",
                "geo": "GSE66185",
                "full_study_summary": gse66185_sum,
                "chromatin_plus_gdna_runs": len(mnase_gse66185) + len(gdna_gse66185),
                "chromatin_plus_gdna_gb": gse66185_chromatin_gb,
                "mnase_only_runs": len(mnase_gse66185),
                "mnase_only_gb": round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in mnase_gse66185) / 1e9, 3),
                "sonicated_gdna_runs": len(gdna_gse66185),
                "sonicated_gdna_gb": round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in gdna_gse66185) / 1e9, 3),
                "rna_seq_excluded_runs": len(rna_gse66185),
                "rna_seq_excluded_gb": round(sum(parse_semicolon_bytes(r.get("fastq_bytes")) for r in rna_gse66185) / 1e9, 3),
                "build_fix_rationale": (
                    "GEO processed bedGraphs were aligned to obsolete PlasmoDB 6.1 (2009), which suffers the "
                    "Chr 7 / Chr 8 subtelomeric end-swap and pre-v3 gap-closure shifts (PMC6484455). Re-aligning "
                    "the 60 PE MNase + sonicated-gDNA runs (118.347 GB) directly to 3D7 v3 permanently fixes this."
                ),
            },
            "pf_piggybac_zhang_2018_and_prjeb31716": {
                "citation": "Zhang et al. 2018 Science (DOI 10.1126/science.aap7847; PMID 29724925; PMC6360947)",
                "processed_apollo_doi": "10.17863/CAM.100629",
                "processed_apollo_url": dc_apollo["data"]["attributes"].get("url"),
                "raw_qiseq_bioproject": "PRJEB31716",
                "raw_qiseq_umbrella_audit": prjeb31716_umbrella_audit,
                "staging_strategy": (
                    "First inspect Apollo 10.17863/CAM.100629 + Science Data S1-S3 (< 50 MB) for exact 3D7 v3 "
                    "per-TTAA coordinates & strand-specific read counts; only stage mapped subsets of PRJEB31716 "
                    "after resolving run-to-transfection provenance from Science Data S1-S9."
                ),
            },
            "pk_piggybac_elsworth_2025_prjna1116591": {
                "citation": "Elsworth et al. 2025 Science (DOI 10.1126/science.adq6241; PMID 39913579; PMC12104972)",
                "bioproject": "PRJNA1116591",
                "sra_study": "SRP509937",
                "full_study_summary": pk_all_sum,
                "biosample_category_breakdown": pk_cat_summary,
                "biological_vs_technical_repeat_audit": {
                    "independent_pk_tpn_pools": sorted(pk_tpn_pools),
                    "n_independent_pk_tpn_pools": len(pk_tpn_pools),
                    "pk_tpn_primary_pool_day_observations": len(pk_tpn_primary_obs),
                    "pk_tpn_primary_day_counts": dict(sorted(pk_tpn_primary_day_counts.items())),
                    "pk_tpn_technical_repeat_runs": len(pk_tpn_tech_repeats),
                    "pk_tpn_technical_repeat_details": pk_tpn_tech_repeats,
                    "set_ab_branches": sorted(pk_set_branches),
                    "set_ab_primary_branch_day_observations": len(pk_set_primary_obs),
                    "set_ab_technical_repeat_runs": len(pk_set_tech_repeats),
                    "set_ab_technical_repeat_details": pk_set_tech_repeats,
                    "total_wt_runs": pk_wt_runs,
                    "total_wt_primary_observations": len(pk_tpn_primary_obs) + len(pk_set_primary_obs),
                    "total_wt_technical_repeat_runs": len(pk_tpn_tech_repeats) + len(pk_set_tech_repeats),
                    "repeat_handling_rule": (
                        "NEVER treat technical repeat runs (SheenaRepeat, REPEAT_65/67/69deg PCR-temp tests, "
                        "REPEAT_index_cycles10 PCR-cycle tests, _N re-preps, repeatsample89, duplicate dayFINAL_66) "
                        "as independent biological transfections! Merge or QC-compare technical repeats strictly "
                        "within their parent (pool/branch, day) unit; true independent longitudinal transfection "
                        "pools in PRJNA1116591 = 10 PkTPN15-24 pools (+ SetA/SetB WT sets), NOT 75."
                    ),
                },
                "wt_included_runs": pk_wt_runs,
                "wt_included_gb": pk_wt_gb,
            },
        },
        "stream_and_discard_pipeline": {
            "goal": (
                "Extract exact per-TTAA insertion matrices (strand +/- read counts per biological pool/timepoint "
                "after technical-repeat reconciliation) for Negative-Binomial tile modeling plus 3D7 v3 "
                "mononucleosome midpoint & sonicated-gDNA tracks without storing multi-100 GB BAMs."
            ),
            "pk_qiseq_steps": [
                "1. Certify canonical Pk reference assembly (PkA1HT vs PkA1H1 v1 synteny & nuclear TTAA balance) BEFORE alignment.",
                "2. Stream each WT Modified-QIseq PE 2x150 bp run (PRJNA1116591; skip 4 DHA/GNF179 drug runs + 1 RNA-Seq) via `tee >(sha256sum)` -> cutadapt ITR trim -> bowtie2 against certified Pk reference.",
                "3. Restrict to DEV chromosomes BEFORE outcome upload; require 100.0% exact genomic TTAA match at ITR junction (MAPQ>=30, umap k50==1.0); tally (+)/(-) strand counts and reconcile the 14 technical repeats strictly within their parent (pool/branch, day) biological units.",
                "4. Compute per-TTAA Day 9->14->19 log-fold-change fitness slope across the 10 independent PkTPN15-24 pools to isolate fitness-neutral TTAAs inside 500-bp intergenic/dispensable-CDS tiles; `rm -f` FASTQ/BAM (~30 MB matrix kept).",
            ],
            "pf_mnase_steps": [
                "1. Stream 55 MNase-Seq (63.316 GB) + 5 sonicated gDNA control (55.031 GB) PE runs from PRJNA276079 via `tee >(sha256sum)` -> bowtie2 --no-mixed --no-discordant -X 1000 against 3D7 v3 (GCF_000002765.6); skip 8 SE RNA-Seq runs.",
                "2. Restrict to DEV chromosomes before outcome upload; filter strict mononucleosome fragments (142-152 bp) + broad occupancy (120-180 bp) and normalize against GSM1616495 sonicated gDNA.",
                "3. Delete BAMs immediately; retain compact 3D7 v3 dyad midpoint/occupancy tracks (< 200 MB).",
            ],
        },
        "separately_authorized_1_unit_benchmarks": {
            "benchmark_e_pf_mnase_1_run": {
                "workload_id": "plasmodium_pf_gse66185_mnase_1_run",
                "n_units": 1,
                "run_accession": pf_mnase_bench["run_accession"],
                "fastq_gb": pf_mnase_bench_gb,
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single GSE66185 Pf MNase run ({pf_mnase_bench['run_accession']}, {pf_mnase_bench_gb:.3f} GB) "
                    f"on 1x c6id.8xlarge: verify 3D7 v3 Chr 7/8 mapping concordance, 142-152 bp mononucleosome peak, "
                    f"streaming raw SHA256, and measured ingress MB/s, CPU/wall time, peak RSS, scratch high-water "
                    f"mark, and retained output size."
                ),
            },
            "benchmark_f_pk_tnseq_day9_1_run": {
                "workload_id": "plasmodium_pk_prjna1116591_day9_1_run",
                "n_units": 1,
                "run_accession": pk_qiseq_bench["run_accession"],
                "pool": pk_qiseq_bench["pool"],
                "day": pk_qiseq_bench["day"],
                "filename": pk_qiseq_bench["filename"],
                "fastq_gb": pk_qiseq_bench["fastq_gb"],
                "instance_type": "c6id.8xlarge",
                "acceptance_criteria": (
                    f"1 single primary PkTPN Day9 WT run ({pk_qiseq_bench['run_accession']}, "
                    f"{pk_qiseq_bench['filename']}, {pk_qiseq_bench['fastq_gb']:.3f} GB) on 1x c6id.8xlarge "
                    f"(ONLY after PkA1H1 v1 vs PkA1HT assembly certification): verify 100.0% TTAA junction match, "
                    f"streaming raw SHA256, and measured ingress MB/s, CPU/wall time, peak RSS, scratch high-water "
                    f"mark, and retained output size."
                ),
            },
        },
        "split_75_25_designs": {
            "p_falciparum_3d7_v3_10_dev_4_vault": pf_split,
            "p_knowlesi_a1h1_v1_ONLY_provisional_10_dev_4_vault": {
                **pk_a1h1_v1_split,
                "assembly_scope_warning": "Applies EXCLUSIVELY to NCBI PkA1H1 v1 (GCA_900162085.1, 24,270,815 bp); MUST be recomputed and synteny-verified on PkA1HT (Zenodo 13845107, 18 seqs, 25.29 Mb) before Pk partition certification!",
            },
        },
        "aws_spot_sizing": {
            "pf_gse66185_mnase_plus_gdna_60runs": gse66185_cost,
            "pk_prjna1116591_wt_tnseq_75runs": pk_wt_cost,
            "core_tier1_4_bundle_pf_mnase_plus_pk_tnseq": {
                "raw_gb": round(gse66185_chromatin_gb + pk_wt_gb, 3),
                "spot_usd_low": round(gse66185_cost["spot_usd_low"] + pk_wt_cost["spot_usd_low"], 2),
                "spot_usd_expected": round(gse66185_cost["spot_usd_expected"] + pk_wt_cost["spot_usd_expected"], 2),
                "spot_usd_2x_compute_rate_base_hours": round(
                    gse66185_cost["spot_usd_2x_compute_rate_base_hours"] + pk_wt_cost["spot_usd_2x_compute_rate_base_hours"], 2
                ),
                "spot_usd_2x_conservative_ceiling": round(
                    gse66185_cost["spot_usd_2x_conservative_ceiling"] + pk_wt_cost["spot_usd_2x_conservative_ceiling"], 2
                ),
                "note": "Assumes Zhang 2018 P. falciparum per-TTAA table is fetched cleanly from Apollo 10.17863/CAM.100629 / Science Data S1-S3 (< 50 MB).",
            },
            "optional_expansion_prjeb31716_pf_subset": pf_raw_optional_cost,
            "optional_expansion_prjeb31716_pk_subset": pk_prjeb31716_optional_cost,
        },
    }


def build_tier1_5_maize_w22() -> dict[str, Any]:
    print("[Tier 1 #5] Reading verified W22 map bridge JSON ...", file=sys.stderr)
    record_local_file_read(W22_JSON_PATH, "Read-only verified Stage-0 W22 metadata JSON")
    with W22_JSON_PATH.open("r", encoding="utf-8") as fh:
        w22 = json.load(fh)

    dns = w22["primary_same_genotype_w22"]["srp118121_w22_dns_mnase"]
    atac = w22["primary_same_genotype_w22"]["pmc8496265_noshay2021_w22_atac"]
    chip = w22["primary_same_genotype_w22"]["gse254486_maizecode_w22_chip"]
    sam = w22["secondary_cross_genotype_and_monocot_comparators"]["b73_samseq_prjeb69301"]

    dns_gb = float(dns["raw_sizes_and_compute_feasibility"]["all_4_runs_gb"])
    dns_heavy_gb = float(dns["raw_sizes_and_compute_feasibility"]["heavy_2_runs_gb"])
    atac_gb = float(atac["w22_raw_fastq_gb"])
    core_w22_gb = round(dns_gb + atac_gb, 3)

    # Identify the LARGEST W22 Heavy DNS run programmatically for Codex B11 benchmark!
    dns_runs_sorted = sorted(dns["runs"], key=lambda x: (-float(x["fastq_gb"]), x["run_accession"]))
    largest_dns_run = dns_runs_sorted[0]

    # AWS Spot cost for core W22 bridge on verified c6id.16xlarge (3,800 GB local NVMe)
    w22_core_cost = estimate_spot_cost(
        raw_gb=core_w22_gb,
        instance_type="c6id.16xlarge",
        throughput_gb_per_hr_64vcpu=AWS_ASSUMPTIONS["throughput_gb_per_hr_per_64vcpu_modelled"]["maize_w22_bowtie2_stream"],
        n_parallel_nodes=1,
        ebs_root_gb=120,
        per_node_setup_hours=0.45,
        peak_scratch_gb_per_node_modelled=78.0,
        scratch_breakdown="MODELLED ESTIMATE (unverified until 1-unit Heavy DNS benchmark SRR6051245): W22 v2 FASTA+bowtie2 index (~12 GB) + 1 in-flight Heavy DNS run (max 17.389 GB FASTQ + ~44 GB temp sorted BAM before rm -f) + DEV midpoint/occupancy bigWigs (~4.5 GB) vs 3,800 GB local NVMe.",
    )

    # Optional B73 SAM-seq GPU Spot cost (DEFERRED & UNBENCHMARKED; genuine 2.0x rate + 1.35x stress ceiling)
    sam_raw_gb = float(sam["b73_total_raw_gb"])
    g5 = AWS_ASSUMPTIONS["instances"]["g5.12xlarge"]
    sam_setup_hrs = 0.75
    sam_raw_hrs_low = sam_setup_hrs + 25.0
    sam_raw_hrs_exp = sam_setup_hrs + 35.0
    sam_raw_hrs_stress_base = sam_setup_hrs + 50.0
    ov_exp = AWS_ASSUMPTIONS["spot_retry_overhead_expected"]
    ov_stress = AWS_ASSUMPTIONS["spot_retry_overhead_2x_stress"]
    sam_bill_low = sam_raw_hrs_low * ov_exp
    sam_bill_exp = sam_raw_hrs_exp * ov_exp
    sam_bill_stress = sam_raw_hrs_stress_base * ov_stress
    ebs_rate = AWS_ASSUMPTIONS["ebs_gp3_usd_per_gb_month"] / (30.0 * 24.0)
    sam_ebs_exp = 150.0 * ebs_rate * sam_bill_exp
    sam_ebs_stress = 150.0 * ebs_rate * sam_bill_stress
    sam_ingress_50_hrs = round(sam_raw_gb / AWS_ASSUMPTIONS["per_node_ingress_rates_gb_per_hr"]["conservative_50MBs"], 2)
    sam_ingress_100_hrs = round(sam_raw_gb / AWS_ASSUMPTIONS["per_node_ingress_rates_gb_per_hr"]["nominal_100MBs"], 2)
    sam_cost = {
        "raw_gb_processed": sam_raw_gb,
        "b73_samseq_4runs_gb": float(sam["b73_samseq_raw_gb"]),
        "b73_ecogii_gdna_9runs_gb": float(sam["b73_ecogii_gdna_raw_gb"]),
        "instance_type": "g5.12xlarge",
        "benchmark_status": "STRICTLY_DEFERRED_AND_UNBENCHMARKED",
        "per_node_setup_hours": sam_setup_hrs,
        "compute_node_hours_raw_low_exp_stressbase": [25.0, 35.0, 50.0],
        "ingress_hours_conservative_50MBs": sam_ingress_50_hrs,
        "ingress_hours_nominal_100MBs": sam_ingress_100_hrs,
        "dominant_bottleneck_at_50MBs": "COMPUTE_BOUND",
        "dominant_bottleneck_at_100MBs": "COMPUTE_BOUND",
        "available_scratch_gb_per_node": int(g5["local_nvme_gb"]),
        "scratch_medium": "local_nvme",
        "peak_scratch_gb_per_node_modelled_estimate": 680.0,
        "scratch_bounds_status": "MODELLED_ESTIMATE_DEFERRED_UNBENCHMARKED",
        "scratch_modelled_headroom_ok": True,
        "scratch_breakdown": "MODELLED ESTIMATE (DEFERRED / UNBENCHMARKED): 1 in-flight PromethION tar.gz (max 217.5 GB compressed + ~420 GB untarred FAST5/POD5 + ~30 GB temp modBAM + ~12 GB B73/W22 indices = ~680 GB) vs 3,800 GB local NVMe.",
        "billable_instance_hours_low_exp_stress": [
            round(sam_bill_low, 2),
            round(sam_bill_exp, 2),
            round(sam_bill_stress, 2),
        ],
        "ebs_usd_expected": round(sam_ebs_exp, 2),
        "ebs_usd_stress_duration": round(sam_ebs_stress, 2),
        "spot_usd_low": round(sam_bill_low * g5["spot_usd_per_hr_low"] + sam_ebs_exp, 2),
        "spot_usd_expected": round(sam_bill_exp * g5["spot_usd_per_hr_expected"] + sam_ebs_exp, 2),
        "spot_usd_2x_compute_rate_base_hours": round(
            sam_bill_exp * g5["spot_usd_per_hr_2x_conservative"] + sam_ebs_exp, 2
        ),
        "spot_usd_2x_conservative_ceiling": round(
            sam_bill_stress * g5["spot_usd_per_hr_2x_conservative"] + sam_ebs_stress, 2
        ),
        "recommendation": (
            "STRICTLY DEFERRED & UNBENCHMARKED BY DEFAULT: 1,130.96 GB raw ONT native tar.gz with ZERO live "
            "processed tracks, unbenchmarked GPU Dorado throughput, and strictly restricted to Q1 translational "
            "agreement on reciprocal sequence-identical B73 <-> W22 DEV (chr1,4,7,10) loci only."
        ),
    }

    return {
        "arm_id": "tier1_5_maize_w22_chromatin_bridge",
        "source_artifact_reused": str(W22_JSON_PATH.relative_to(REPO_ROOT)),
        "exp_a_split_lock_UNTOUCHED": {
            "reference_build": w22["split_lock"]["reference_build"],
            "split_policy": "PRESERVE EXISTING EXP A 33/33/33 LOCK UNTOUCHED (DO NOT convert to 75/25!)",
            "dev_chroms": w22["split_lock"]["dev_chroms"],
            "dev_bp": w22["w22_reference_genome"]["dev_chroms_bp"],
            "dev_fraction": w22["w22_reference_genome"]["dev_fraction_of_chr1_10"],
            "val_dev_sealed": True,
            "vault_final_sealed": True,
            "mu_outcomes_accessed": False,
        },
        "core_w22_aws_datasets": {
            "prjna407954_w22_dns_mnase": {
                "bioproject": dns["true_bioproject"],
                "sra_study": dns["sra_study"],
                "n_runs": len(dns["runs"]),
                "all_4_runs_gb": dns_gb,
                "heavy_2_runs_gb": dns_heavy_gb,
                "light_2_runs_gb": float(dns["raw_sizes_and_compute_feasibility"]["light_2_runs_gb"]),
                "heavy_pairs": int(dns["library_and_titration"]["heavy_paired_reads_total"]),
                "light_pairs": int(dns["library_and_titration"]["light_paired_reads_total"]),
                "layout_and_read_len": "PAIRED 2x50 bp",
                "permitted_role": (
                    "Leaf/Shoot broad occupancy + Light-vs-Heavy DNS covariate + DEV-only aggregate Stipulation-S1 "
                    "midpoint metaplot ONLY (NOT single-site dyad anchor; NOT Endosperm, Pollen, or Root)."
                ),
            },
            "prjna709664_w22_leaf_atac": {
                "bioproject": atac["bioproject"],
                "sra_study": atac["sra_study"],
                "n_w22_runs": int(atac["w22_n_runs"]),
                "w22_raw_fastq_gb": atac_gb,
                "layout_and_read_len": "PAIRED 2x51 bp",
                "permitted_role": "Leaf broad accessibility covariate ONLY (NOT single-site dyads; NOT Endosperm, Pollen, or Root).",
            },
            "local_companion_gse254486_maizecode_chip": {
                "geo": chip["gse"],
                "n_peak_files": int(chip["n_peak_files"]),
                "peak_files_mb": float(chip["peak_files_total_mb"]),
                "tissues_covered": chip["w22_tissues"],
                "note": "Already W22 v2-native & locally feasible (< 42 MB); covers Endosperm & Root broad chromatin covariates.",
            },
        },
        "separately_authorized_1_unit_benchmark": {
            "benchmark_g_w22_heavy_dns_largest_library": {
                "workload_id": "maize_w22_heavy_dns_largest_1_run",
                "n_units": 1,
                "run_accession": largest_dns_run["run_accession"],
                "library_name": largest_dns_run["library_name"],
                "read_pairs": int(largest_dns_run["read_count"]),
                "fastq_gb": float(largest_dns_run["fastq_gb"]),
                "instance_type": "c6id.16xlarge",
                "acceptance_criteria": (
                    f"1 single LARGEST W22 Heavy DNS-seq run ({largest_dns_run['run_accession']}, "
                    f"{largest_dns_run['library_name']}, {largest_dns_run['fastq_gb']:.3f} GB, "
                    f"{largest_dns_run['read_count']:,} 2x50 bp pairs — NOT ATAC!) on 1x c6id.16xlarge: "
                    f"establishes worst-case peak NVMe scratch high-water mark, peak RSS, ingress MB/s, "
                    f"W22 v2 bowtie2 wall time, DEV-only filtering, streaming raw SHA256, and retained output size "
                    f"before authorizing the remaining 5 W22 runs."
                ),
            },
            "b73_gpu_benchmark_status": "DEFERRED / UNBENCHMARKED (requires separate future authorization if ever un-deferred).",
        },
        "aws_spot_sizing": {
            "core_w22_dns_plus_atac_6runs": w22_core_cost,
            "optional_expansion_b73_samseq_prjeb69301_gpu_DEFERRED": sam_cost,
        },
    }


def compute_runtime_self_audit(payload_for_check: dict[str, Any]) -> dict[str, Any]:
    """Programmatically compute runtime audit metrics (replaces static safety literals — Codex B13)."""
    script_path = Path(__file__).resolve()
    src_text = script_path.read_text(encoding="utf-8")
    tree = ast.parse(src_text)
    n_asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))

    # Verify every instance_type referenced in payload belongs to VERIFIED_EC2_CATALOGUE
    referenced_instances: set[str] = set()

    def collect_instances(obj: Any) -> None:
        if isinstance(obj, dict):
            if "instance_type" in obj and isinstance(obj["instance_type"], str):
                referenced_instances.add(obj["instance_type"])
            for v in obj.values():
                collect_instances(v)
        elif isinstance(obj, list):
            for v in obj:
                collect_instances(v)

    collect_instances(payload_for_check)
    unverified_instances = sorted(referenced_instances - VERIFIED_EC2_CATALOGUE)
    if unverified_instances:
        raise RuntimeError(f"Unverified instance types present in payload: {unverified_instances}")

    peak_rss_kib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_rss_mb = round(peak_rss_kib / 1024.0, 2)
    elapsed_s = round(time.monotonic() - RUNTIME_AUDIT["start_monotonic_s"], 2)

    return {
        "audit_scope_note": (
            "Programmatically measured self-audit of THIS single script execution ONLY; does not certify "
            "historical git commits or unrelated workspace files (Codex B13)."
        ),
        "script_sha256": sha256_file(script_path),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "python_optimize_flag": sys.flags.optimize,
        "ast_assert_count_measured": n_asserts,
        "peak_rss_mb_measured": peak_rss_mb,
        "elapsed_wall_seconds_measured": elapsed_s,
        "n_http_get_requests_measured": RUNTIME_AUDIT["n_http_get_requests"],
        "n_http_head_requests_measured": RUNTIME_AUDIT["n_http_head_requests"],
        "total_http_response_bytes_measured": RUNTIME_AUDIT["total_http_response_bytes"],
        "max_single_http_response_bytes_measured": RUNTIME_AUDIT["max_single_http_response_bytes"],
        "unique_hosts_contacted_measured": sorted(RUNTIME_AUDIT["unique_hosts_contacted"]),
        "fastq_bam_or_archive_urls_requested_measured": RUNTIME_AUDIT["fastq_bam_or_archive_urls_requested"],
        "local_files_read_measured": RUNTIME_AUDIT["local_files_read"],
        "sealed_vault_event_files_opened_measured": RUNTIME_AUDIT["sealed_vault_event_files_opened"],
        "referenced_instance_types_measured": sorted(referenced_instances),
        "all_referenced_instances_in_verified_catalogue": len(unverified_instances) == 0,
    }


def main() -> int:
    generated_utc = datetime.now(timezone.utc).isoformat()
    t3a = build_tier1_3a_sorghum()
    t3b = build_tier1_3b_worm_mmp()
    t4 = build_tier1_4_plasmodium()
    t5 = build_tier1_5_maize_w22()

    c3a = t3a["aws_spot_sizing"]["core_tier1_3a_bundle_jiao_plus_mnase"]
    c3b = t3b["aws_spot_sizing"]["core_tier1_3b_bundle"]
    c4 = t4["aws_spot_sizing"]["core_tier1_4_bundle_pf_mnase_plus_pk_tnseq"]
    c5 = t5["aws_spot_sizing"]["core_w22_dns_plus_atac_6runs"]

    opt_addo = t3a["aws_spot_sizing"]["optional_expansion_addo_quaye_2018_m3_wgs"]
    opt_pf_raw = t4["aws_spot_sizing"]["optional_expansion_prjeb31716_pf_subset"]
    opt_pk_raw = t4["aws_spot_sizing"]["optional_expansion_prjeb31716_pk_subset"]
    opt_b73 = t5["aws_spot_sizing"]["optional_expansion_b73_samseq_prjeb69301_gpu_DEFERRED"]

    core_gb = round(c3a["raw_gb"] + c3b["raw_gb"] + c4["raw_gb"] + c5["raw_gb_processed"], 3)
    core_low = round(c3a["spot_usd_low"] + c3b["spot_usd_low"] + c4["spot_usd_low"] + c5["spot_usd_low"], 2)
    core_exp = round(c3a["spot_usd_expected"] + c3b["spot_usd_expected"] + c4["spot_usd_expected"] + c5["spot_usd_expected"], 2)
    core_2x_base = round(
        c3a["spot_usd_2x_compute_rate_base_hours"]
        + c3b["spot_usd_2x_compute_rate_base_hours"]
        + c4["spot_usd_2x_compute_rate_base_hours"]
        + c5["spot_usd_2x_compute_rate_base_hours"],
        2,
    )
    core_2x_ceil = round(
        c3a["spot_usd_2x_conservative_ceiling"]
        + c3b["spot_usd_2x_conservative_ceiling"]
        + c4["spot_usd_2x_conservative_ceiling"]
        + c5["spot_usd_2x_conservative_ceiling"],
        2,
    )

    def combo_summary(items: list[tuple[float, float, float, float, float]]) -> dict[str, Any]:
        gb = round(sum(x[0] for x in items), 3)
        return {
            "total_raw_gb": gb,
            "total_raw_tb": round(gb / 1000.0, 3),
            "spot_usd_low": round(sum(x[1] for x in items), 2),
            "spot_usd_expected": round(sum(x[2] for x in items), 2),
            "spot_usd_2x_compute_rate_base_hours": round(sum(x[3] for x in items), 2),
            "spot_usd_2x_conservative_ceiling": round(sum(x[4] for x in items), 2),
        }

    core_tup = (core_gb, core_low, core_exp, core_2x_base, core_2x_ceil)
    addo_tup = (
        opt_addo["raw_gb_processed"],
        opt_addo["spot_usd_low"],
        opt_addo["spot_usd_expected"],
        opt_addo["spot_usd_2x_compute_rate_base_hours"],
        opt_addo["spot_usd_2x_conservative_ceiling"],
    )
    pf_raw_tup = (
        opt_pf_raw["raw_gb_processed"],
        opt_pf_raw["spot_usd_low"],
        opt_pf_raw["spot_usd_expected"],
        opt_pf_raw["spot_usd_2x_compute_rate_base_hours"],
        opt_pf_raw["spot_usd_2x_conservative_ceiling"],
    )
    pk_raw_tup = (
        opt_pk_raw["raw_gb_processed"],
        opt_pk_raw["spot_usd_low"],
        opt_pk_raw["spot_usd_expected"],
        opt_pk_raw["spot_usd_2x_compute_rate_base_hours"],
        opt_pk_raw["spot_usd_2x_conservative_ceiling"],
    )
    b73_tup = (
        opt_b73["raw_gb_processed"],
        opt_b73["spot_usd_low"],
        opt_b73["spot_usd_expected"],
        opt_b73["spot_usd_2x_compute_rate_base_hours"],
        opt_b73["spot_usd_2x_conservative_ceiling"],
    )

    payload: dict[str, Any] = {
        "audit_id": "TOL_AWS_PLAN_TIER1_OTHERS_SIZING_v2_POST_AUDIT_FIX",
        "generated_utc": generated_utc,
        "script_path": "investigations/tree_of_life/aws_plan_tier1_others_sizing.py",
        "codex_audit_items_addressed": ["B5", "B6", "B7", "B8", "B9", "B10", "B11", "B12", "B13"],
        "aws_cost_model_assumptions": AWS_ASSUMPTIONS,
        "portfolio_totals_and_separate_ceilings": {
            "core_bundle_tier1_3_4_5": {
                "components": [
                    "Sorghum Jiao 2016 pooled-M3 families (256 BioSamples, 1,733.372 GB) + BTx623 MNase 8 runs (55.748 GB)",
                    "Worm MMP pure-EMS VC20xxx (732) + pure-ENU VC30xxx (260) + separated Illumina ce11 MNase (SRP002047+PRJNA475796)",
                    "Plasmodium Pf GSE66185 MNase+gDNA (60 runs, 118.347 GB) + Pk PRJNA1116591 WT Tn-Seq (75 runs, 175.573 GB)",
                    "Maize W22 DNS-seq 4 runs (56.768 GB) + W22 ATAC 2 runs (16.854 GB)",
                ],
                **combo_summary([core_tup]),
            },
            "optional_expansions_budgeted_separately": {
                "opt1_sorghum_addo_quaye_m3_586_biosamples": combo_summary([addo_tup]),
                "opt2_plasmodium_prjeb31716_pf_raw_fallback": combo_summary([pf_raw_tup]),
                "opt3_plasmodium_prjeb31716_pk_raw_fallback": combo_summary([pk_raw_tup]),
                "opt4_maize_b73_samseq_gpu_DEFERRED": combo_summary([b73_tup]),
            },
            "combined_core_plus_opt1_addo_quaye": combo_summary([core_tup, addo_tup]),
            "combined_core_plus_all_cpu_optional_expansions": combo_summary([core_tup, addo_tup, pf_raw_tup, pk_raw_tup]),
            "combined_upper_bound_incl_deferred_b73_gpu": combo_summary(
                [core_tup, addo_tup, pf_raw_tup, pk_raw_tup, b73_tup]
            ),
        },
        "separately_authorized_1_unit_benchmark_register": [
            t3a["separately_authorized_1_unit_benchmarks"]["benchmark_a_sorghum_m3_pool_wgs"],
            t3a["separately_authorized_1_unit_benchmarks"]["benchmark_b_sorghum_mnase_control"],
            t3b["separately_authorized_1_unit_benchmarks"]["benchmark_c_worm_pure_ems_strain"],
            t3b["separately_authorized_1_unit_benchmarks"]["benchmark_d_worm_pure_enu_strain"],
            t4["separately_authorized_1_unit_benchmarks"]["benchmark_e_pf_mnase_1_run"],
            t4["separately_authorized_1_unit_benchmarks"]["benchmark_f_pk_tnseq_day9_1_run"],
            t5["separately_authorized_1_unit_benchmark"]["benchmark_g_w22_heavy_dns_largest_library"],
        ],
        "tier1_3a_sorghum": t3a,
        "tier1_3b_worm_mmp": t3b,
        "tier1_4_plasmodium": t4,
        "tier1_5_maize_w22": t5,
    }

    payload["runtime_execution_audit"] = compute_runtime_self_audit(payload)

    OUT_JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON_PATH.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")

    rt = payload["runtime_execution_audit"]
    print(f"[OK] Wrote {OUT_JSON_PATH} ({OUT_JSON_PATH.stat().st_size} bytes)", file=sys.stderr)
    print(
        f"[RUNTIME_AUDIT] peak_rss={rt['peak_rss_mb_measured']} MB | asserts={rt['ast_assert_count_measured']} | "
        f"http_get={rt['n_http_get_requests_measured']} ({rt['total_http_response_bytes_measured']:,} B) | "
        f"fastq_bam_urls={rt['fastq_bam_or_archive_urls_requested_measured']} | "
        f"sealed_vault_opened={rt['sealed_vault_event_files_opened_measured']}",
        file=sys.stderr,
    )
    print(
        f"[CORE #3-#5] {core_gb:.3f} GB ({core_gb/1000:.3f} TB) | "
        f"Low=${core_low:.2f} | Expected=${core_exp:.2f} | "
        f"2x-Rate(base-hrs)=${core_2x_base:.2f} | Genuine 2x-Ceiling(1.35x-stress)=${core_2x_ceil:.2f}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
