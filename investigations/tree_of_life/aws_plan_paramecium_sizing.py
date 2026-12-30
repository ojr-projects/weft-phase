#!/usr/bin/env python3
"""Stage-0 Live Metadata, Replicate/Reuse Audit, Genuine WGD-Ohnolog 75/25 Split,
and AWS EC2 Spot Cost Model for Tier 1 #2: Paramecium tetraurelia Exp B
(ISWI1 / ICOP IES Excision Fidelity).

Strict Stage-0 Guardrails (Codex Audit B4, W2, B9-B13 Compliant):
- Public metadata, reference annotations, and protein-paralogy tables ONLY
  (ENA Portal API, Zenodo API, GitHub API, NCBI GCA_000165425.1 assembly_report &
  feature_table, Ensembl Protists Compara 116 homologies, Swart-lab canonical IES GFF3,
  and Johri/Gout published WGD1 ohnolog cross-validation table; max single file < 30 MB).
- ZERO FASTQ/BAM/CRAM/SRA downloads.
- ZERO 10.3 bp phase calculations or biological retention outcomes read.
- ZERO AST assert statements (python3 -O clean; runtime AST & RSS self-audit).
- Single-threaded (OMP_NUM_THREADS=1), < 250 MB peak RSS.
"""

from __future__ import annotations

import ast
import bisect
import gzip
import hashlib
import io
import json
import os
import resource
import subprocess
import sys
import time
import urllib.error
import urllib.request
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

USER_AGENT = "weft-phase-stage0-aws-plan/2.0"
REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = REPO_ROOT / "results" / "aws_plan_paramecium_sizing.json"

ENA_RUN_FIELDS = ",".join(
    [
        "study_accession",
        "run_accession",
        "experiment_accession",
        "sample_accession",
        "secondary_sample_accession",
        "sample_alias",
        "sample_title",
        "experiment_title",
        "library_name",
        "library_strategy",
        "library_source",
        "library_selection",
        "library_layout",
        "instrument_platform",
        "instrument_model",
        "read_count",
        "base_count",
        "fastq_bytes",
        "fastq_md5",
        "submitted_bytes",
        "submitted_md5",
        "submitted_ftp",
        "first_public",
    ]
)

ENA_STUDY_FIELDS = "study_accession,secondary_study_accession,study_title,center_name,first_public"
NCBI_GCA_REPORT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/165/425/"
    "GCA_000165425.1_ASM16542v1/GCA_000165425.1_ASM16542v1_assembly_report.txt"
)
NCBI_FEATURE_TABLE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/165/425/"
    "GCA_000165425.1_ASM16542v1/GCA_000165425.1_ASM16542v1_feature_table.txt.gz"
)
ENSEMBL_COMPARA_PARALOG_URL = (
    "https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/current/tsv/ensembl-compara/"
    "homologies/paramecium_tetraurelia/Compara.116.protein_default.homologies.tsv.gz"
)
SWART_IES_GFF3_URL = (
    "https://raw.githubusercontent.com/Swart-lab/IES_nuc_density/master/"
    "data/internal_eliminated_sequence_MAC_with_IES.gff3"
)
JOHRI_WGD1_XVAL_URL = (
    "https://raw.githubusercontent.com/paruljohri/WGD_Popgen_Paramecium/master/"
    "duplicates.flipped.zip"
)
ZENODO_4836464_URL = "https://zenodo.org/api/records/4836464"

SEQ_DATA_EXTS = (".fastq", ".fastq.gz", ".fq", ".fq.gz", ".bam", ".cram", ".sam", ".sra")
OUTCOME_FILENAME_TOKENS = ("irs.tab", "miret", "milord", "htseq-count", "read_counts")

NETWORK_FETCH_LEDGER: list[dict[str, Any]] = []


class HashingStream:
    """Streaming file-like wrapper that computes exact SHA256 & byte count without buffering full payloads."""

    def __init__(self, raw_stream: Any) -> None:
        self._raw = raw_stream
        self._hasher = hashlib.sha256()
        self.total_bytes = 0

    def read(self, size: int = -1) -> bytes:
        chunk = self._raw.read(size)
        if chunk:
            self._hasher.update(chunk)
            self.total_bytes += len(chunk)
        return chunk

    def hexdigest(self) -> str:
        return self._hasher.hexdigest()


def _record_fetch(url: str, category: str, n_bytes: int, sha256_hex: str, elapsed_sec: float) -> None:
    lower_u = url.lower()
    if any(lower_u.endswith(ext) for ext in SEQ_DATA_EXTS):
        raise RuntimeError(f"Stage-0 violation: sequencing data URL attempted: {url}")
    if any(tok in lower_u for tok in OUTCOME_FILENAME_TOKENS):
        raise RuntimeError(f"Stage-0 violation: biological outcome URL attempted: {url}")
    NETWORK_FETCH_LEDGER.append(
        {
            "url": url,
            "category": category,
            "bytes_fetched": n_bytes,
            "mb_dec": round(n_bytes / 1e6, 3),
            "sha256": sha256_hex,
            "elapsed_sec": round(elapsed_sec, 3),
        }
    )


def http_get_bytes(url: str, category: str, timeout: int = 45) -> bytes:
    t0 = time.monotonic()
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    elapsed = time.monotonic() - t0
    digest = hashlib.sha256(data).hexdigest()
    _record_fetch(url, category, len(data), digest, elapsed)
    return data


def http_get_text(url: str, category: str, timeout: int = 45) -> str:
    return http_get_bytes(url, category=category, timeout=timeout).decode("utf-8", errors="replace")


def http_get_json(url: str, category: str, timeout: int = 45) -> Any:
    return json.loads(http_get_text(url, category=category, timeout=timeout))


def parse_semicolon_ints(raw: str) -> list[int]:
    if not raw:
        return []
    return [int(x.strip()) for x in raw.split(";") if x.strip().isdigit()]


def parse_semicolon_strs(raw: str) -> list[str]:
    if not raw:
        return []
    return [x.strip() for x in raw.split(";") if x.strip()]


def classify_run(study: str, row: dict[str, Any]) -> dict[str, Any]:
    """Deterministic classification of ENA runs into Exp B buckets, conditions, and read geometry."""
    run = row["run_accession"]
    strat = row.get("library_strategy", "")
    src = row.get("library_source", "")
    sel = row.get("library_selection", "")
    alias = row.get("sample_alias", "")
    title = row.get("sample_title", "")
    inst = row.get("instrument_model", "")
    layout = row.get("library_layout", "")

    fq_bytes_list = parse_semicolon_ints(row.get("fastq_bytes", ""))
    sub_bytes_list = parse_semicolon_ints(row.get("submitted_bytes", ""))
    fq_bytes = sum(fq_bytes_list)
    sub_bytes = sum(sub_bytes_list)
    uses_submitted_fallback = fq_bytes == 0 and sub_bytes > 0
    eff_bytes = sub_bytes if uses_submitted_fallback else fq_bytes

    raw_rc = int(row["read_count"]) if str(row.get("read_count", "")).isdigit() else 0
    raw_bc = int(row["base_count"]) if str(row.get("base_count", "")).isdigit() else 0

    if raw_rc > 0 and raw_bc > 0:
        bp_per_rc = raw_bc / raw_rc
        if study == "PRJEB64685":
            inferred_mate_bp = round(bp_per_rc, 1)
            inferred_read_pairs = raw_rc // 2 if layout == "PAIRED" else raw_rc
            ena_rc_unit = "individual_mate_reads"
        else:
            inferred_mate_bp = round(bp_per_rc / 2.0, 1) if layout == "PAIRED" else round(bp_per_rc, 1)
            inferred_read_pairs = raw_rc
            ena_rc_unit = "read_pairs_spots"
    else:
        inferred_mate_bp = None
        inferred_read_pairs = None
        ena_rc_unit = "missing_in_ena_derived_metadata"

    bucket = "other_unclassified"
    condition = "UNKNOWN"
    replicate_group = "none"
    paper_label = alias or title
    pipeline_role = "exclude"

    if study == "PRJEB21344":
        mapping_21344 = {
            "ERR2010816": ("bucket_1_wgs_core_iswi1", "ISWI1-KD", "ISWI1_vs_ND7_rep1", "ISWI1-KD(b) [ISWI-KD1]", "primary_wgs_miret_milord"),
            "ERR2010819": ("bucket_1_wgs_core_iswi1", "ND7-KD (CTRL)", "ISWI1_vs_ND7_rep1", "ND7-KD1", "primary_wgs_miret_milord"),
            "ERR2010817": ("bucket_1_wgs_core_iswi1", "ISWI1-KD", "ISWI1_vs_ND7_rep2", "ISWI1-KD(a) [ISWI-KD2 == PRJEB12406:ERR1212639]", "primary_wgs_miret_milord"),
            "ERR2010820": ("bucket_1_wgs_core_iswi1", "ND7-KD (CTRL)", "ISWI1_vs_ND7_rep2", "ND7-KD2 [== PRJEB12406:ERR1212640]", "primary_wgs_miret_milord"),
            "ERR2010818": ("bucket_1_wgs_secondary_cofactor", "PTCAF1-KD", "PTCAF1_single", "PTCAF1-KD [== PRJEB12406:ERR1212638]", "optional_cofactor_wgs"),
            "ERR2798681": ("bucket_1_wgs_secondary_cofactor", "WCP1/2-KD (early ICOP1/2 pilot)", "WCP1_2_2018_pilot_unmatched", "WCP1/2 [Tou1n2_L1; no 2018 matched CTRL]", "exclude_from_iswi1_primary"),
            "ERR2798685": ("bucket_2_pgm_codepletion_wgs_input", "ND7/PGM-KD (DNA input)", "ISWI1_PGM_nuc_pair", "PGM_MAC1 [ND7/PGM-KD WGS]", "dnase_input_wgs"),
            "ERR2798686": ("bucket_2_pgm_codepletion_wgs_input", "ISWI1/PGM-KD (DNA input)", "ISWI1_PGM_nuc_pair", "ISWI1/PGM_MAC [ISWI1/PGM-KD WGS]", "dnase_input_wgs"),
            "ERR9746264": ("bucket_2_pgm_codepletion_wgs_input", "ND7/PGM-KD (NOWA1/2 DNA input)", "NOWA1_PGM_nuc_pair", "EV_PGM [ERS12021512]", "optional_nowa_dnase_input_wgs"),
            "ERR9746265": ("bucket_2_pgm_codepletion_wgs_input", "NOWA1/2/PGM-KD (DNA input)", "NOWA1_PGM_nuc_pair", "N1Pgm [ERS12021513]", "optional_nowa_dnase_input_wgs"),
            "ERR2798687": ("bucket_2_pgm_codepletion_dnase_nuc", "ISWI1/PGM-KD (developing-MAC DNase-seq)", "ISWI1_PGM_nuc_pair", "I1Pg18 [ISWI1/PGM Nucleosomal]", "dnase_nucleosome_density"),
            "ERR2798688": ("bucket_2_pgm_codepletion_dnase_nuc", "ND7/PGM-KD (developing-MAC DNase-seq)", "ISWI1_PGM_nuc_pair", "Pg18 [PGM Nucleosomal]", "dnase_nucleosome_density"),
            "ERR9746266": ("bucket_2_pgm_codepletion_dnase_nuc", "NOWA1/2/PGM-KD (developing-MAC DNase-seq)", "NOWA1_PGM_nuc_pair", "Nowa1-Pgm-NP [ERS12021514; submitted_ftp ONLY]", "optional_nowa_dnase_nuc"),
            "ERR9746267": ("bucket_2_pgm_codepletion_dnase_nuc", "ND7/PGM-KD (NOWA1/2 developing-MAC DNase-seq)", "NOWA1_PGM_nuc_pair", "EV-PGM-NP [ERS12021515; submitted_ftp ONLY]", "optional_nowa_dnase_nuc"),
        }
        if run in mapping_21344:
            bucket, condition, replicate_group, paper_label, pipeline_role = mapping_21344[run]
    elif study == "PRJEB64685":
        mapping_64685 = {
            "ERR12053504": ("bucket_1_wgs_core_icop", "ND7-KD (CTRL)", "ICOP_2025_wgs_n1", "ND7-KD [fresh 2025 CTRL]", "primary_wgs_miret_milord"),
            "ERR12053505": ("bucket_1_wgs_core_icop", "ICOP1-KD (ICOPa)", "ICOP_2025_wgs_n1", "ICOP1-KD [WCP1_S30]", "primary_wgs_miret_milord"),
            "ERR12053506": ("bucket_1_wgs_core_icop", "ICOP2-KD (ICOPb)", "ICOP_2025_wgs_n1", "ICOP2-KD [WCP2_S31]", "primary_wgs_miret_milord"),
            "ERR12053507": ("bucket_1_wgs_core_icop", "ICOP1/2-KD (ICOPa/b)", "ICOP_2025_wgs_n1", "ICOP1/2-KD [WCP1_2_S32]", "primary_wgs_miret_milord"),
            "ERR12053508": ("bucket_2_pgm_codepletion_wgs_input", "ND7/PGM-KD (DNA input)", "ICOP_PGM_nuc_pair", "ND7/PGM-KD [PGM_ND7_S29]", "dnase_input_wgs"),
            "ERR12053509": ("bucket_2_pgm_codepletion_wgs_input", "ICOP1/2/PGM-KD (DNA input)", "ICOP_PGM_nuc_pair", "ICOP1/2/PGM-KD [WCP1_2_PGM_S33]", "dnase_input_wgs"),
            "ERR12057047": ("bucket_2_pgm_codepletion_dnase_nuc", "ICOP1/2/PGM-KD (developing-MAC DNase-seq)", "ICOP_PGM_nuc_pair", "ICOP1/2/PGM-KD [511-1 DNase-seq]", "dnase_nucleosome_density"),
            "ERR12057048": ("bucket_2_pgm_codepletion_dnase_nuc", "ND7/PGM-KD (developing-MAC DNase-seq)", "ICOP_PGM_nuc_pair", "ND7/PGM-KD [511-2 DNase-seq]", "dnase_nucleosome_density"),
        }
        if run in mapping_64685:
            bucket, condition, replicate_group, paper_label, pipeline_role = mapping_64685[run]
        elif strat == "OTHER" and sel == "Oligo-dT":
            bucket = "bucket_3_excluded_mrna_qc"
            condition = f"mRNA-seq KD-efficiency ({title})"
            replicate_group = "PRJEB64685_mRNA_QC"
            paper_label = f"{alias}: {title}"
            pipeline_role = "exclude_transcriptomic"
        elif strat == "OTHER":
            bucket = "bucket_3_excluded_srna_qc"
            condition = f"sRNA-seq ({title})"
            replicate_group = "PRJEB64685_sRNA_QC"
            paper_label = title
            pipeline_role = "exclude_transcriptomic"
    elif study == "PRJEB12406":
        bucket = "reference_audit_prjeb12406_2017"
        condition = title or alias
        replicate_group = "Swart_2017_PRJEB12406"
        paper_label = f"{alias} ({title})"
        pipeline_role = "audit_dedup_only"

    sub_fnames = [x.split("/")[-1] for x in parse_semicolon_strs(row.get("submitted_ftp", ""))]

    return {
        "study_accession": study,
        "run_accession": run,
        "sample_accession": row.get("sample_accession", ""),
        "secondary_sample_accession": row.get("secondary_sample_accession", ""),
        "sample_alias": alias,
        "sample_title": title,
        "paper_label": paper_label,
        "bucket": bucket,
        "condition": condition,
        "replicate_group": replicate_group,
        "pipeline_role": pipeline_role,
        "library_strategy": strat,
        "library_source": src,
        "library_selection": sel,
        "library_layout": layout,
        "instrument_model": inst,
        "first_public": row.get("first_public", ""),
        "ena_read_count_raw": raw_rc,
        "ena_read_count_unit": ena_rc_unit,
        "base_count": raw_bc,
        "inferred_read_pairs": inferred_read_pairs,
        "inferred_mate_length_bp": inferred_mate_bp,
        "fastq_bytes": fq_bytes,
        "fastq_gb_dec": round(fq_bytes / 1e9, 3),
        "submitted_bytes": sub_bytes,
        "submitted_gb_dec": round(sub_bytes / 1e9, 3),
        "uses_submitted_fallback": uses_submitted_fallback,
        "effective_download_bytes": eff_bytes,
        "effective_download_gb_dec": round(eff_bytes / 1e9, 3),
        "fastq_md5": parse_semicolon_strs(row.get("fastq_md5", "")),
        "submitted_md5": parse_semicolon_strs(row.get("submitted_md5", "")),
        "submitted_filenames": sub_fnames,
    }


def detect_library_reuse(runs: list[dict[str, Any]]) -> dict[str, Any]:
    """Dynamically detect file-level duplication across BioProjects from BOTH submitted_md5 AND fastq_md5,
    flagging any runs with missing hashes and distinguishing file-level MD5 non-duplication from biological reuse (W2).
    """
    by_sub_md5: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_fq_md5: dict[str, list[dict[str, str]]] = defaultdict(list)

    runs_missing_submitted_md5: list[dict[str, str]] = []
    runs_missing_fastq_md5: list[dict[str, str]] = []
    runs_missing_both_md5: list[dict[str, str]] = []

    for r in runs:
        meta = {
            "study": r["study_accession"],
            "run": r["run_accession"],
            "alias": r["sample_alias"],
            "title": r["sample_title"],
            "first_public": r["first_public"],
        }
        has_sub = len(r["submitted_md5"]) > 0
        has_fq = len(r["fastq_md5"]) > 0
        if not has_sub:
            runs_missing_submitted_md5.append(meta)
        if not has_fq:
            runs_missing_fastq_md5.append(meta)
        if not has_sub and not has_fq:
            runs_missing_both_md5.append(meta)
        for m in r["submitted_md5"]:
            by_sub_md5[m].append(meta)
        for m in r["fastq_md5"]:
            by_fq_md5[m].append(meta)

    def _group_dups(md5_index: dict[str, list[dict[str, str]]], field_label: str) -> list[dict[str, Any]]:
        grouped: dict[tuple[str, ...], dict[str, Any]] = {}
        for md5_val, hits in md5_index.items():
            if len(hits) > 1:
                key = tuple(sorted(h["run"] for h in hits))
                rec = grouped.setdefault(
                    key,
                    {
                        "runs": sorted(hits, key=lambda x: (x["study"], x["run"])),
                        "matching_md5s": [],
                        "match_type": f"exact_{field_label}",
                    },
                )
                if md5_val not in rec["matching_md5s"]:
                    rec["matching_md5s"].append(md5_val)
        return sorted(grouped.values(), key=lambda x: tuple(h["run"] for h in x["runs"]))

    sub_dups = _group_dups(by_sub_md5, "submitted_md5")
    fq_dups = _group_dups(by_fq_md5, "fastq_md5")

    def _count_cross(dups: list[dict[str, Any]], study_a: str, study_b: str) -> list[dict[str, Any]]:
        out = []
        for rec in dups:
            studies = {h["study"] for h in rec["runs"]}
            if study_a in studies and study_b in studies:
                out.append(rec)
        return out

    cross_2022_2025_sub = _count_cross(sub_dups, "PRJEB21344", "PRJEB64685")
    cross_2022_2025_fq = _count_cross(fq_dups, "PRJEB21344", "PRJEB64685")
    cross_2017_2022_sub = _count_cross(sub_dups, "PRJEB12406", "PRJEB21344")
    cross_2017_2022_fq = _count_cross(fq_dups, "PRJEB12406", "PRJEB21344")

    # Dynamically construct verdict from BOTH hash inventories + missing-hash flags (W2 compliance)
    missing_clause = (
        f"Missing-hash inventory: {len(runs_missing_submitted_md5)} run(s) lack submitted_md5; "
        f"{len(runs_missing_fastq_md5)} run(s) lack fastq_md5 "
        f"({', '.join(m['run'] for m in runs_missing_fastq_md5) or 'none'} — "
        f"evaluated via submitted_md5 fallback where present); "
        f"{len(runs_missing_both_md5)} run(s) lack BOTH hashes."
    )
    if len(cross_2022_2025_sub) == 0 and len(cross_2022_2025_fq) == 0:
        file_level_2022_2025 = (
            "File-level hash audit (submitted_md5 AND fastq_md5): 0 overlapping submitted_md5 run-pairs and "
            "0 overlapping fastq_md5 run-pairs detected between PRJEB21344 (Singh 2022) and PRJEB64685 (Singh 2025)."
        )
    else:
        file_level_2022_2025 = (
            f"WARNING — File-level overlap detected between PRJEB21344 and PRJEB64685: "
            f"{len(cross_2022_2025_sub)} submitted_md5 run-pair(s), {len(cross_2022_2025_fq)} fastq_md5 run-pair(s)."
        )

    dup_2017_pairs_str = ", ".join(
        "==".join(f"{h['study']}:{h['run']}" for h in rec["runs"]) for rec in cross_2017_2022_sub
    )
    file_level_2017_2022 = (
        f"PRJEB12406 (Swart 2017) vs PRJEB21344 (Singh 2022): {len(cross_2017_2022_sub)} submitted_md5-identical "
        f"run-pair(s) ({dup_2017_pairs_str or 'none'}) and {len(cross_2017_2022_fq)} fastq_md5-identical run-pair(s). "
        f"NEVER pool PRJEB12406 with PRJEB21344."
    )

    biological_reuse_qualification = (
        "Biological vs file-level distinction (W2): Non-overlapping file MD5 hashes establish only that distinct "
        "FASTQ files were deposited — they CANNOT establish independent biological replication. Singh et al. 2025 "
        "(PMC11789628) explicitly reused Singh et al. 2022 (PMC9670198) ISWI1-KD data as a published positive control "
        "(depositing fresh ND7-KD and ICOP1/2-KD libraries in PRJEB64685 with n=1 per condition, and zero new ISWI1-KD "
        "runs). Primary ISWI1-KD vs ND7-KD remains strictly n=2 biological replicates (PRJEB21344), and ICOP remains "
        "a single-replicate (n=1) related-pathway contrast."
    )

    return {
        "projects_audited": sorted({r["study_accession"] for r in runs}),
        "total_runs_audited": len(runs),
        "hash_coverage": {
            "runs_with_submitted_md5": len(runs) - len(runs_missing_submitted_md5),
            "runs_with_fastq_md5": len(runs) - len(runs_missing_fastq_md5),
            "runs_missing_submitted_md5": runs_missing_submitted_md5,
            "runs_missing_fastq_md5": runs_missing_fastq_md5,
            "runs_missing_both_md5": runs_missing_both_md5,
        },
        "exact_submitted_md5_duplicates": sub_dups,
        "exact_fastq_md5_duplicates": fq_dups,
        "cross_2022_PRJEB21344_vs_2025_PRJEB64685_submitted_md5_overlap_count": len(cross_2022_2025_sub),
        "cross_2022_PRJEB21344_vs_2025_PRJEB64685_fastq_md5_overlap_count": len(cross_2022_2025_fq),
        "cross_2017_PRJEB12406_vs_2022_PRJEB21344_submitted_md5_overlap_count": len(cross_2017_2022_sub),
        "cross_2017_PRJEB12406_vs_2022_PRJEB21344_fastq_md5_overlap_count": len(cross_2017_2022_fq),
        "file_level_hash_verdict": f"{file_level_2022_2025} {file_level_2017_2022} {missing_clause}",
        "biological_reuse_and_replicate_caveat": biological_reuse_qualification,
    }


def _dsu_components(
    all_scaffolds: list[str],
    scaf_bp: dict[str, int],
    ies_per_scaf: Counter[str],
    edges: Any,
) -> list[dict[str, Any]]:
    parent = {s: s for s in all_scaffolds}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for s1, s2 in edges:
        r1, r2 = find(s1), find(s2)
        if r1 != r2:
            if r1 < r2:
                parent[r2] = r1
            else:
                parent[r1] = r2

    groups: dict[str, list[str]] = defaultdict(list)
    for s in all_scaffolds:
        groups[find(s)].append(s)

    comps: list[dict[str, Any]] = []
    for members in groups.values():
        members.sort()
        comps.append(
            {
                "id": f"comp_{members[0]}",
                "anchor_scaffold": members[0],
                "scaffolds": members,
                "n_scaffolds": len(members),
                "bp": sum(scaf_bp[s] for s in members),
                "ies_count": sum(ies_per_scaf[s] for s in members),
            }
        )
    comps.sort(key=lambda c: (-c["bp"], c["anchor_scaffold"]))
    return comps


def _summarize_component_graph(
    regime_name: str,
    comps: list[dict[str, Any]],
    n_edges: int,
    n_gene_pairs: int,
    total_bp: int,
    total_ies: int,
) -> dict[str, Any]:
    giant = comps[0]
    multi = [c for c in comps if c["n_scaffolds"] > 1]
    neff_bp = (sum(c["bp"] for c in comps) ** 2) / sum(c["bp"] ** 2 for c in comps)
    neff_ies = (sum(c["ies_count"] for c in comps) ** 2) / sum(c["ies_count"] ** 2 for c in comps)
    return {
        "regime": regime_name,
        "n_scaffold_edges": n_edges,
        "n_supporting_gene_pairs": n_gene_pairs,
        "n_components_total": len(comps),
        "n_multi_scaffold_components": len(multi),
        "n_singleton_scaffolds": len(comps) - len(multi),
        "giant_component_id": giant["id"],
        "giant_component_scaffolds": giant["n_scaffolds"],
        "giant_component_bp": giant["bp"],
        "giant_component_pct_bp": round(100.0 * giant["bp"] / total_bp, 3),
        "giant_component_ies": giant["ies_count"],
        "giant_component_pct_ies": round(100.0 * giant["ies_count"] / total_ies, 3),
        "partitionable_at_75_25": giant["bp"] < 0.25 * total_bp,
        "kish_neff_components_bp": round(neff_bp, 2),
        "kish_neff_components_ies": round(neff_ies, 2),
        "top5_components": [
            {
                "id": c["id"],
                "n_scaffolds": c["n_scaffolds"],
                "bp": c["bp"],
                "pct_bp": round(100.0 * c["bp"] / total_bp, 3),
                "ies_count": c["ies_count"],
            }
            for c in comps[:5]
        ],
    }


def _find_syntenic_blocks(
    pair_list: list[tuple[int, int, float]],
    gene_scaf: list[str],
    gene_ord: list[int],
    max_gap: int = 15,
    min_anchors: int = 3,
) -> tuple[dict[tuple[str, str], int], list[tuple[int, int]]]:
    """Detect collinear syntenic ohnolog blocks directly from gene order + protein paralogy (Aury 2006 / MCScanX style)."""
    by_sp: dict[tuple[str, str], list[tuple[int, int, int, int]]] = defaultdict(list)
    for g1, g2, _mid in pair_list:
        s1, i1 = gene_scaf[g1], gene_ord[g1]
        s2, i2 = gene_scaf[g2], gene_ord[g2]
        if s1 == s2:
            continue
        if s1 > s2:
            s1, s2, i1, i2, g1, g2 = s2, s1, i2, i1, g2, g1
        by_sp[(s1, s2)].append((i1, i2, g1, g2))

    scaf_edges: dict[tuple[str, str], int] = {}
    syn_gene_pairs: list[tuple[int, int]] = []

    for (s1, s2), pts in by_sp.items():
        if len(pts) < min_anchors:
            continue
        pts.sort()
        n = len(pts)
        parent = list(range(n))

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for a in range(n):
            i1a, i2a = pts[a][0], pts[a][1]
            for b in range(a + 1, n):
                if pts[b][0] - i1a > max_gap:
                    break
                if abs(pts[b][1] - i2a) <= max_gap:
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        parent[ra] = rb

        clusters: dict[int, list[tuple[int, int, int, int]]] = defaultdict(list)
        for a in range(n):
            clusters[find(a)].append(pts[a])

        valid = [
            cl
            for cl in clusters.values()
            if len({p[0] for p in cl}) >= min_anchors and len({p[1] for p in cl}) >= min_anchors
        ]
        if valid:
            scaf_edges[(s1, s2)] = sum(len(cl) for cl in valid)
            for cl in valid:
                for p in cl:
                    syn_gene_pairs.append((p[2], p[3]))
    return scaf_edges, syn_gene_pairs


def _greedy_75_25_assign(comps: list[dict[str, Any]], total_bp: int, target_dev: float = 0.75) -> list[str]:
    dev_bp = 0
    vault_bp = 0
    sides: list[str] = []
    for c in comps:
        bp = c["bp"]
        if (dev_bp + bp) / (target_dev * total_bp) <= (vault_bp + bp) / ((1.0 - target_dev) * total_bp):
            dev_bp += bp
            sides.append("DEV")
        else:
            vault_bp += bp
            sides.append("VAULT_FINAL")
    return sides


def _mincut_refine_75_25(
    comps: list[dict[str, Any]],
    total_bp: int,
    gene_scaf: list[str],
    weighted_pair_sets: list[tuple[list[tuple[int, int]], int]],
    bp_lo_frac: float = 0.7475,
    bp_hi_frac: float = 0.7525,
) -> list[str]:
    """Deterministic reference-only Kernighan-Lin / 1-flip + 2-swap min-cut refinement over atomic WGD1 components."""
    scaf_to_c = {s: ci for ci, c in enumerate(comps) for s in c["scaffolds"]}
    cw: dict[int, Counter[int]] = defaultdict(Counter)
    for gplist, wt in weighted_pair_sets:
        for g1, g2 in gplist:
            c1 = scaf_to_c[gene_scaf[g1]]
            c2 = scaf_to_c[gene_scaf[g2]]
            if c1 != c2:
                cw[c1][c2] += wt
                cw[c2][c1] += wt

    c_side = _greedy_75_25_assign(comps, total_bp, target_dev=0.75)
    dev_bp = sum(c["bp"] for c, s in zip(comps, c_side) if s == "DEV")
    lo_bp = bp_lo_frac * total_bp
    hi_bp = bp_hi_frac * total_bp
    active = [ci for ci, c in enumerate(comps) if c["bp"] >= 20_000]

    improved = True
    while improved:
        improved = False
        best_delta = 0
        best_move: tuple[Any, ...] | None = None

        for ci, c in enumerate(comps):
            nbp = dev_bp - c["bp"] if c_side[ci] == "DEV" else dev_bp + c["bp"]
            if lo_bp <= nbp <= hi_bp:
                same_w = sum(w for cj, w in cw[ci].items() if c_side[cj] == c_side[ci])
                diff_w = sum(w for cj, w in cw[ci].items() if c_side[cj] != c_side[ci])
                delta = same_w - diff_w
                if delta < best_delta:
                    best_delta = delta
                    best_move = ("flip", ci)

        for a in active:
            if c_side[a] != "DEV":
                continue
            for b in active:
                if c_side[b] != "VAULT_FINAL":
                    continue
                nbp = dev_bp - comps[a]["bp"] + comps[b]["bp"]
                if not (lo_bp <= nbp <= hi_bp):
                    continue
                same_a = sum(w for cj, w in cw[a].items() if c_side[cj] == "DEV")
                diff_a = sum(w for cj, w in cw[a].items() if c_side[cj] == "VAULT_FINAL")
                same_b = sum(w for cj, w in cw[b].items() if c_side[cj] == "VAULT_FINAL")
                diff_b = sum(w for cj, w in cw[b].items() if c_side[cj] == "DEV")
                delta = (same_a - diff_a) + (same_b - diff_b) + 2 * cw[a].get(b, 0)
                if delta < best_delta:
                    best_delta = delta
                    best_move = ("swap", a, b)

        if best_move is not None:
            improved = True
            if best_move[0] == "flip":
                ci = best_move[1]
                dev_bp += -comps[ci]["bp"] if c_side[ci] == "DEV" else comps[ci]["bp"]
                c_side[ci] = "VAULT_FINAL" if c_side[ci] == "DEV" else "DEV"
            else:
                _, a, b = best_move
                dev_bp = dev_bp - comps[a]["bp"] + comps[b]["bp"]
                c_side[a], c_side[b] = "VAULT_FINAL", "DEV"
    return c_side


def audit_assembly_and_genuine_wgd_splits() -> dict[str, Any]:
    """Build the GENUINE P. tetraurelia WGD/paralogy connected-component graph across all 697 MAC scaffolds
    (GCA_000165425.1) from live public reference & annotation tables (B4 closure — zero artificial pairs/quartets/octets,
    zero B0 circularity, zero retention outcomes).
    """
    # 1. Live GCA_000165425.1 assembly report (697 MAC scaffolds)
    report_text = http_get_text(NCBI_GCA_REPORT_URL, category="reference_assembly_report", timeout=45)
    scaf_bp: dict[str, int] = {}
    gb_to_scaf: dict[str, str] = {}
    for line in report_text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) >= 9 and cols[8].isdigit():
            sid, gb, bp = cols[0], cols[4], int(cols[8])
            scaf_bp[sid] = bp
            gb_to_scaf[gb] = sid
    if len(scaf_bp) == 0:
        raise RuntimeError("Failed to parse scaffolds from GCA_000165425.1 assembly_report.txt")

    all_scaffolds = sorted(scaf_bp.keys())
    lengths = sorted(scaf_bp.values(), reverse=True)
    total_bp = sum(lengths)
    cum = 0
    n50 = l50 = n90 = l90 = 0
    for idx, length in enumerate(lengths, start=1):
        cum += length
        if n50 == 0 and cum >= 0.5 * total_bp:
            n50, l50 = length, idx
        if n90 == 0 and cum >= 0.9 * total_bp:
            n90, l90 = length, idx
    largest_scaf = max(all_scaffolds, key=lambda s: (scaf_bp[s], s))

    # 2. Live NCBI GCA_000165425.1 feature_table.txt.gz (exact gene coordinates & scaffold order)
    ft_gz = http_get_bytes(NCBI_FEATURE_TABLE_URL, category="reference_gene_annotation", timeout=60)
    scaf_genes_raw: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with gzip.GzipFile(fileobj=io.BytesIO(ft_gz), mode="rb") as gzf:
        for raw_line in gzf:
            line = raw_line.decode("utf-8", errors="replace")
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if cols[0] == "gene" and len(cols) >= 17 and cols[6] in gb_to_scaf and cols[16]:
                scaf_genes_raw[gb_to_scaf[cols[6]]].append((int(cols[7]), int(cols[8]), cols[16]))
    del ft_gz

    gene_to_idx: dict[str, int] = {}
    gene_scaf: list[str] = []
    gene_ord: list[int] = []
    scaf_gene_intervals: dict[str, list[tuple[int, int, int]]] = {}
    scaf_gene_starts: dict[str, list[int]] = {}
    for sid in sorted(scaf_genes_raw.keys()):
        glist = sorted(scaf_genes_raw[sid])
        intervals: list[tuple[int, int, int]] = []
        starts: list[int] = []
        for ord_i, (st, en, locus) in enumerate(glist):
            if locus in gene_to_idx:
                continue
            gidx = len(gene_scaf)
            gene_to_idx[locus] = gidx
            gene_scaf.append(sid)
            gene_ord.append(ord_i)
            intervals.append((st, en, gidx))
            starts.append(st)
        scaf_gene_intervals[sid] = intervals
        scaf_gene_starts[sid] = starts
    del scaf_genes_raw

    # 3. Live canonical strain 51 IES coordinates (Swart-lab internal_eliminated_sequence_MAC_with_IES.gff3)
    ies_text = http_get_text(SWART_IES_GFF3_URL, category="reference_ies_coordinates_gff3", timeout=60)
    ies_per_scaf: Counter[str] = Counter()
    ies_records: list[tuple[str, str, int]] = []  # (ies_id, scaf_id, host_gene_idx_or_-1)
    ies_coords_by_scaf: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    unmatched_ies_scafs: set[str] = set()
    ies_in_gene = 0
    ies_len_ge_300 = 0

    for line in ies_text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) >= 9 and cols[2] == "internal_eliminated_sequence":
            raw_s = cols[0].replace("_with_IES", "")
            sid = raw_s.replace("scaffold51_", "scaffold_")
            if sid not in scaf_bp:
                unmatched_ies_scafs.add(raw_s)
                continue
            s_i, e_i = int(cols[3]), int(cols[4])
            if e_i - s_i + 1 >= 300:
                ies_len_ge_300 += 1
            attrs = dict(kv.split("=", 1) for kv in cols[8].strip().split(";") if "=" in kv)
            ies_id = attrs.get("ID", "")
            parts = ies_id.split(".")
            mac_pos = int(parts[-1]) if parts and parts[-1].isdigit() else 0
            host_idx = -1
            if mac_pos > 0 and sid in scaf_gene_starts:
                pos_i = bisect.bisect_right(scaf_gene_starts[sid], mac_pos) - 1
                if pos_i >= 0:
                    g_st, g_en, g_idx = scaf_gene_intervals[sid][pos_i]
                    if g_st <= mac_pos <= g_en:
                        host_idx = g_idx
                        ies_in_gene += 1
            ies_per_scaf[sid] += 1
            ies_records.append((ies_id, sid, host_idx))
            ies_coords_by_scaf[sid].append((s_i, e_i, ies_id))
    del ies_text

    if unmatched_ies_scafs:
        raise RuntimeError(f"Unmatched IES scaffolds against GCA_000165425.1: {sorted(unmatched_ies_scafs)[:5]}")

    total_ies = len(ies_records)
    iso_long_ies: set[str] = set()
    for sid, coords in ies_coords_by_scaf.items():
        coords.sort()
        for idx, (s_i, e_i, iid) in enumerate(coords):
            if e_i - s_i + 1 < 300:
                continue
            left_ok = idx == 0 or (s_i - coords[idx - 1][1] > 250)
            right_ok = idx == len(coords) - 1 or (coords[idx + 1][0] - e_i > 250)
            if left_ok and right_ok:
                iso_long_ies.add(iid)
    del ies_coords_by_scaf

    # 4. Stream Ensembl Protists Compara 116 within_species_paralog table (memory-lean streaming + exact SHA256)
    t_comp = time.monotonic()
    req = urllib.request.Request(ENSEMBL_COMPARA_PARALOG_URL, headers={"User-Agent": USER_AGENT})
    n_within_total = 0
    n_within_same_scaf = 0
    cross_pairs: list[tuple[int, int, float, float]] = []  # (g1, g2, min_id, mean_id)
    adj_cross: dict[int, list[tuple[float, int]]] = defaultdict(list)
    seen_pairs: set[int] = set()
    n_genes_total = len(gene_scaf)

    with urllib.request.urlopen(req, timeout=90) as resp:
        hstream = HashingStream(resp)
        with gzip.GzipFile(fileobj=hstream, mode="rb") as gzf:
            hdr = gzf.readline().decode("utf-8").rstrip("\n").split("\t")
            im = {h: i for i, h in enumerate(hdr)}
            idx_ht = im["homology_type"]
            idx_hsp = im["homology_species"]
            idx_g1 = im["gene_stable_id"]
            idx_g2 = im["homology_gene_stable_id"]
            idx_id1 = im["identity"]
            idx_id2 = im["homology_identity"]
            for raw_line in gzf:
                cols = raw_line.decode("utf-8").rstrip("\n").split("\t")
                if cols[idx_ht] != "within_species_paralog" or cols[idx_hsp] != "paramecium_tetraurelia":
                    continue
                g1_idx = gene_to_idx.get(cols[idx_g1], -1)
                g2_idx = gene_to_idx.get(cols[idx_g2], -1)
                if g1_idx < 0 or g2_idx < 0 or g1_idx == g2_idx:
                    continue
                if g1_idx > g2_idx:
                    g1_idx, g2_idx = g2_idx, g1_idx
                key_int = g1_idx * n_genes_total + g2_idx
                if key_int in seen_pairs:
                    continue
                seen_pairs.add(key_int)
                n_within_total += 1
                if gene_scaf[g1_idx] == gene_scaf[g2_idx]:
                    n_within_same_scaf += 1
                    continue
                id1 = float(cols[idx_id1])
                id2 = float(cols[idx_id2])
                mn_id = id1 if id1 < id2 else id2
                mean_id = 0.5 * (id1 + id2)
                cross_pairs.append((g1_idx, g2_idx, mn_id, mean_id))
                adj_cross[g1_idx].append((mean_id, g2_idx))
                adj_cross[g2_idx].append((mean_id, g1_idx))
        # Drain any trailing gzip footer bytes if needed
        while hstream.read(1 << 16):
            pass
    _record_fetch(
        ENSEMBL_COMPARA_PARALOG_URL,
        "ensembl_compara_within_species_paralogs",
        hstream.total_bytes,
        hstream.hexdigest(),
        time.monotonic() - t_comp,
    )
    del seen_pairs

    # Top-K cross-scaffold paralog neighborhoods per gene
    top1_map: dict[int, int] = {}
    top3_map: dict[int, set[int]] = {}
    top7_map: dict[int, set[int]] = {}
    for g, nbrs in adj_cross.items():
        nbrs.sort(reverse=True)
        top1_map[g] = nbrs[0][1]
        top3_map[g] = {g2 for _, g2 in nbrs[:3]}
        top7_map[g] = {g2 for _, g2 in nbrs[:7]}
    del adj_cross

    rbh_all_pairs = [(g1, g2, mid) for g1, g2, _mn, mid in cross_pairs if top1_map.get(g1) == g2 and top1_map.get(g2) == g1]
    rbh_ge50_pairs = [p for p in rbh_all_pairs if p[2] >= 50.0]
    top3_ge35_pairs = [
        (g1, g2, mid)
        for g1, g2, _mn, mid in cross_pairs
        if mid >= 35.0 and g2 in top3_map.get(g1, ()) and g1 in top3_map.get(g2, ())
    ]
    top7_ge25_pairs = [
        (g1, g2, mid)
        for g1, g2, _mn, mid in cross_pairs
        if mid >= 25.0 and g2 in top7_map.get(g1, ()) and g1 in top7_map.get(g2, ())
    ]
    hi80_pairs = [(g1, g2) for g1, g2, mn, _mid in cross_pairs if mn >= 80.0]
    del top1_map, top3_map, top7_map

    # 5. Syntenic ohnolog block detection across WGD tiers
    e_wgd1_50, gp_wgd1_50 = _find_syntenic_blocks(rbh_ge50_pairs, gene_scaf, gene_ord, max_gap=15, min_anchors=3)
    e_wgd1_all, gp_wgd1_all = _find_syntenic_blocks(rbh_all_pairs, gene_scaf, gene_ord, max_gap=15, min_anchors=3)
    e_wgd12, gp_wgd12 = _find_syntenic_blocks(top3_ge35_pairs, gene_scaf, gene_ord, max_gap=15, min_anchors=3)
    e_wgd123, gp_wgd123 = _find_syntenic_blocks(top7_ge25_pairs, gene_scaf, gene_ord, max_gap=15, min_anchors=3)
    e_hi80_unsyn = {
        (min(gene_scaf[g1], gene_scaf[g2]), max(gene_scaf[g1], gene_scaf[g2]))
        for g1, g2 in hi80_pairs
    }

    # 6. External cross-validation against published Johri/Gout WGD1 ohnolog table (duplicates.flipped.zip)
    pub_zip_bytes = http_get_bytes(JOHRI_WGD1_XVAL_URL, category="published_wgd1_ohnolog_xval", timeout=30)
    pub_wgd1_edges: set[tuple[str, str]] = set()
    pub_wgd1_gene_pairs = 0
    with zipfile.ZipFile(io.BytesIO(pub_zip_bytes)) as zf:
        for line in zf.read("duplicates.flipped").decode("utf-8", errors="replace").splitlines()[1:]:
            cols = line.split("\t")
            if len(cols) > 3 and "," in cols[3]:
                p1, p2 = cols[3].split(",")[:2]
                if p1.startswith("PTET.51.1.P") and p2.startswith("PTET.51.1.P"):
                    s1 = "scaffold_" + str(int(p1[11:14]))
                    s2 = "scaffold_" + str(int(p2[11:14]))
                    if s1 != s2 and s1 in scaf_bp and s2 in scaf_bp:
                        pub_wgd1_gene_pairs += 1
                        pub_wgd1_edges.add((min(s1, s2), max(s1, s2)))
    del pub_zip_bytes

    matched_pub_in_wgd1_50 = len(pub_wgd1_edges & set(e_wgd1_50.keys()))
    matched_pub_in_wgd1_all = len(pub_wgd1_edges & set(e_wgd1_all.keys()))

    # 7. Real connected-component structure across ALL WGD tiers (exposing real giant component!)
    comps_unmerged = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, [])
    comps_pub_wgd1 = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, pub_wgd1_edges)
    comps_wgd1_50 = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, e_wgd1_50.keys())
    comps_wgd1_all = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, e_wgd1_all.keys())
    comps_wgd12 = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, e_wgd12.keys())
    comps_wgd123 = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, e_wgd123.keys())
    comps_hi80 = _dsu_components(all_scaffolds, scaf_bp, ies_per_scaf, e_hi80_unsyn)

    real_graph_regimes = {
        "unmerged_697_scaffolds_baseline_NOT_WGD_SAFE": _summarize_component_graph(
            "unmerged_697_scaffolds", comps_unmerged, 0, 0, total_bp, total_ies
        ),
        "published_johri_gout_wgd1_subset_xval": _summarize_component_graph(
            "published_johri_gout_wgd1", comps_pub_wgd1, len(pub_wgd1_edges), pub_wgd1_gene_pairs, total_bp, total_ies
        ),
        "wgd1_syntenic_rbh_ge50_min3_LOCKED_PRIMARY": _summarize_component_graph(
            "wgd1_rbh_ge50_syn3", comps_wgd1_50, len(e_wgd1_50), len(gp_wgd1_50), total_bp, total_ies
        ),
        "wgd1_syntenic_rbh_all_min3": _summarize_component_graph(
            "wgd1_rbh_all_syn3", comps_wgd1_all, len(e_wgd1_all), len(gp_wgd1_all), total_bp, total_ies
        ),
        "wgd1_plus_wgd2_syntenic_top3_ge35_min3_GIANT_COMPONENT": _summarize_component_graph(
            "wgd1_wgd2_top3_ge35_syn3", comps_wgd12, len(e_wgd12), len(gp_wgd12), total_bp, total_ies
        ),
        "wgd1_wgd2_wgd3_syntenic_top7_ge25_min3_GIANT_COMPONENT": _summarize_component_graph(
            "wgd1_wgd2_wgd3_top7_ge25_syn3", comps_wgd123, len(e_wgd123), len(gp_wgd123), total_bp, total_ies
        ),
        "all_within_species_paralogs_min_id_ge80_unsyntenic_GIANT_COMPONENT": _summarize_component_graph(
            "all_paralogs_min_id_ge80", comps_hi80, len(e_hi80_unsyn), len(hi80_pairs), total_bp, total_ies
        ),
    }

    # 8. Compare leakage: Naive unmerged vs Locked WGD1-atomic + WGD2/3/hi80 min-cut 75/25 partition
    rbh_all_idx = [(g1, g2) for g1, g2, _ in rbh_all_pairs]

    def _eval_partition(comps: list[dict[str, Any]], c_sides: list[str]) -> tuple[dict[str, Any], dict[str, str], list[str]]:
        smap = {s: c_sides[ci] for ci, c in enumerate(comps) for s in c["scaffolds"]}
        dev_comps = [c for ci, c in enumerate(comps) if c_sides[ci] == "DEV"]
        v_comps = [c for ci, c in enumerate(comps) if c_sides[ci] == "VAULT_FINAL"]

        dev_bp = sum(c["bp"] for c in dev_comps)
        v_bp = sum(c["bp"] for c in v_comps)
        dev_ies = sum(c["ies_count"] for c in dev_comps)
        v_ies = sum(c["ies_count"] for c in v_comps)

        if dev_bp + v_bp != total_bp:
            raise RuntimeError("Partition bp sum mismatch.")
        if dev_ies + v_ies != total_ies:
            raise RuntimeError("Partition IES sum mismatch.")

        def _cross_stats(gpl: list[tuple[int, int]]) -> dict[str, Any]:
            cr = sum(1 for g1, g2 in gpl if smap[gene_scaf[g1]] != smap[gene_scaf[g2]])
            return {
                "cross_partition_pairs": cr,
                "total_pairs": len(gpl),
                "cross_partition_pct": round(100.0 * cr / max(1, len(gpl)), 3),
            }

        cross_genes_wgd123: set[int] = set()
        for g1, g2 in gp_wgd123:
            if smap[gene_scaf[g1]] != smap[gene_scaf[g2]]:
                cross_genes_wgd123.add(g1)
                cross_genes_wgd123.add(g2)
        cross_genes_rbh: set[int] = set()
        for g1, g2 in rbh_all_idx:
            if smap[gene_scaf[g1]] != smap[gene_scaf[g2]]:
                cross_genes_rbh.add(g1)
                cross_genes_rbh.add(g2)
        cross_genes_hi80: set[int] = set()
        for g1, g2 in hi80_pairs:
            if smap[gene_scaf[g1]] != smap[gene_scaf[g2]]:
                cross_genes_hi80.add(g1)
                cross_genes_hi80.add(g2)

        masked_genes_all = cross_genes_wgd123 | cross_genes_rbh | cross_genes_hi80
        v_masked_ids: list[str] = []
        v_masked_by_wgd123 = 0
        v_masked_by_rbh = 0
        v_masked_by_hi80 = 0
        dev_long_iso = 0
        v_long_iso = 0
        v_long_iso_clean = 0

        for iid, sid, host_idx in ies_records:
            side = smap[sid]
            is_long = iid in iso_long_ies
            if side == "DEV":
                if is_long:
                    dev_long_iso += 1
            else:
                is_masked = host_idx >= 0 and host_idx in masked_genes_all
                if is_masked:
                    v_masked_ids.append(iid)
                    if host_idx in cross_genes_wgd123:
                        v_masked_by_wgd123 += 1
                    if host_idx in cross_genes_rbh:
                        v_masked_by_rbh += 1
                    if host_idx in cross_genes_hi80:
                        v_masked_by_hi80 += 1
                if is_long:
                    v_long_iso += 1
                    if not is_masked:
                        v_long_iso_clean += 1

        v_masked_ids.sort()
        dev_neff_bp = (sum(c["bp"] for c in dev_comps) ** 2) / sum(c["bp"] ** 2 for c in dev_comps)
        dev_neff_ies = (sum(c["ies_count"] for c in dev_comps) ** 2) / sum(c["ies_count"] ** 2 for c in dev_comps)
        v_neff_bp = (sum(c["bp"] for c in v_comps) ** 2) / sum(c["bp"] ** 2 for c in v_comps)
        v_neff_ies = (sum(c["ies_count"] for c in v_comps) ** 2) / sum(c["ies_count"] ** 2 for c in v_comps)

        dev_pct_bp = round(100.0 * dev_bp / total_bp, 4)
        v_pct_bp = round(100.0 * v_bp / total_bp, 4)
        summary = {
            "dev": {
                "n_scaffolds": sum(c["n_scaffolds"] for c in dev_comps),
                "n_components": len(dev_comps),
                "n_multi_scaffold_wgd1_blocks": sum(1 for c in dev_comps if c["n_scaffolds"] > 1),
                "kish_neff_components_bp": round(dev_neff_bp, 2),
                "kish_neff_components_ies": round(dev_neff_ies, 2),
                "bp": dev_bp,
                "pct_bp": dev_pct_bp,
                "ies_count": dev_ies,
                "pct_ies": round(100.0 * dev_ies / total_ies, 3),
                "long_isolated_ies_count": dev_long_iso,
            },
            "vault_final": {
                "n_scaffolds": sum(c["n_scaffolds"] for c in v_comps),
                "n_components": len(v_comps),
                "n_multi_scaffold_wgd1_blocks": sum(1 for c in v_comps if c["n_scaffolds"] > 1),
                "kish_neff_components_bp": round(v_neff_bp, 2),
                "kish_neff_components_ies": round(v_neff_ies, 2),
                "bp": v_bp,
                "pct_bp": v_pct_bp,
                "ies_count_raw": v_ies,
                "pct_ies_raw": round(100.0 * v_ies / total_ies, 3),
                "ies_masked_cross_partition_paralogy": len(v_masked_ids),
                "ies_paralogy_clean": v_ies - len(v_masked_ids),
                "pct_vault_ies_paralogy_clean": round(100.0 * (v_ies - len(v_masked_ids)) / max(1, v_ies), 2),
                "mask_overlap_breakdown": {
                    "host_gene_in_cross_split_wgd123_syntenic": v_masked_by_wgd123,
                    "host_gene_in_cross_split_rbh_all": v_masked_by_rbh,
                    "host_gene_in_cross_split_paralog_min_id_ge80": v_masked_by_hi80,
                },
                "long_isolated_ies_raw": v_long_iso,
                "long_isolated_ies_paralogy_clean": v_long_iso_clean,
                "masked_ies_list_sha256": hashlib.sha256(
                    ("\n".join(v_masked_ids)).encode("utf-8")
                ).hexdigest(),
            },
            "pct_bp_sum_check": round(dev_pct_bp + v_pct_bp, 4),
            "cross_partition_paralogy_leakage": {
                "wgd1_syntenic_rbh_ge50_min3": _cross_stats(gp_wgd1_50),
                "wgd1_syntenic_rbh_all_min3": _cross_stats(gp_wgd1_all),
                "rbh_all_cross_scaffold": _cross_stats(rbh_all_idx),
                "wgd1_plus_wgd2_syntenic": _cross_stats(gp_wgd12),
                "wgd1_wgd2_wgd3_syntenic": _cross_stats(gp_wgd123),
                "all_paralogs_min_id_ge80": _cross_stats(hi80_pairs),
            },
        }
        return summary, smap, v_masked_ids

    naive_sides = _greedy_75_25_assign(comps_unmerged, total_bp, target_dev=0.75)
    naive_eval, _, _ = _eval_partition(comps_unmerged, naive_sides)

    wgd1_greedy_sides = _greedy_75_25_assign(comps_wgd1_50, total_bp, target_dev=0.75)
    wgd1_greedy_eval, _, _ = _eval_partition(comps_wgd1_50, wgd1_greedy_sides)

    locked_sides = _mincut_refine_75_25(
        comps_wgd1_50,
        total_bp,
        gene_scaf,
        weighted_pair_sets=[(gp_wgd123, 1), (hi80_pairs, 1), (rbh_all_idx, 2)],
        bp_lo_frac=0.7475,
        bp_hi_frac=0.7525,
    )
    locked_eval, locked_scaf_map, _ = _eval_partition(comps_wgd1_50, locked_sides)

    # Canonical SHA256-hashed scaffold-to-split membership manifest (strictly pre-B0, reference-only)
    canonical_manifest_obj = {
        "assembly_accession": "GCA_000165425.1",
        "split_policy": "SINGLE_AXIS_75_DEV_25_VAULT_FINAL_NO_VAL_DEV",
        "component_layer": "wgd1_syntenic_rbh_ge50_min3_with_wgd23_hi80_mincut_74.75_75.25",
        "scaffold_to_split": {s: locked_scaf_map[s] for s in all_scaffolds},
    }
    canonical_manifest_bytes = json.dumps(canonical_manifest_obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    locked_manifest_sha256 = hashlib.sha256(canonical_manifest_bytes).hexdigest()

    # Component membership table for the 51 multi-scaffold WGD1 homeolog blocks + summary of 478 singletons
    wgd1_block_manifest = [
        {
            "component_id": c["id"],
            "split": locked_sides[ci],
            "n_scaffolds": c["n_scaffolds"],
            "bp": c["bp"],
            "pct_bp": round(100.0 * c["bp"] / total_bp, 3),
            "ies_count": c["ies_count"],
            "scaffolds": c["scaffolds"],
        }
        for ci, c in enumerate(comps_wgd1_50)
        if c["n_scaffolds"] > 1
    ]

    return {
        "assembly_accession": "GCA_000165425.1",
        "assembly_name": "ASM16542v1 (ptetraurelia_mac_51 v1.0, Stock d4-2 / strain 51 MAC)",
        "reference_inputs": {
            "assembly_report_url": NCBI_GCA_REPORT_URL,
            "feature_table_url": NCBI_FEATURE_TABLE_URL,
            "ensembl_compara_paralog_url": ENSEMBL_COMPARA_PARALOG_URL,
            "canonical_ies_gff3_url": SWART_IES_GFF3_URL,
            "published_wgd1_xval_url": JOHRI_WGD1_XVAL_URL,
            "parameciumdb_note": (
                "ParameciumDB (paramecium.i2bc.paris-saclay.fr) timed out during live Stage-0 fetch; "
                "all gene coordinates, within-species paralogies, canonical strain 51 IESs, and WGD1 ohnolog "
                "cross-validation were fetched directly from live NCBI FTP, Ensembl Protists Compara release 116, "
                "Swart-lab GitHub, and Johri/Gout published WGD1 tables with exact SHA256 digests logged."
            ),
        },
        "n_scaffolds": len(all_scaffolds),
        "total_bp": total_bp,
        "total_mb": round(total_bp / 1e6, 3),
        "largest_scaffold_id": largest_scaf,
        "largest_scaffold_bp": lengths[0],
        "smallest_scaffold_bp": lengths[-1],
        "scaffold_n50_bp": n50,
        "scaffold_l50": l50,
        "scaffold_n90_bp": n90,
        "scaffold_l90": l90,
        "n_scaffolds_ge_100kb": sum(1 for x in lengths if x >= 100_000),
        "pct_bp_in_scaffolds_ge_100kb": round(100.0 * sum(x for x in lengths if x >= 100_000) / total_bp, 2),
        "mapped_genes_count": len(gene_scaf),
        "canonical_ies_verified_count": total_ies,
        "canonical_ies_in_mac_genes": ies_in_gene,
        "canonical_ies_in_mac_genes_pct": round(100.0 * ies_in_gene / max(1, total_ies), 2),
        "canonical_ies_len_ge_300": ies_len_ge_300,
        "canonical_ies_long_isolated_ge300_dist250": len(iso_long_ies),
        "ensembl_compara_paralogy_inventory": {
            "unique_within_species_paralog_pairs": n_within_total,
            "same_scaffold_pairs": n_within_same_scaf,
            "cross_scaffold_pairs": len(cross_pairs),
            "cross_scaffold_rbh_all_pairs": len(rbh_all_pairs),
            "cross_scaffold_rbh_ge50_pairs": len(rbh_ge50_pairs),
            "external_wgd1_xval_johri_gout": {
                "published_scaffold_edges": len(pub_wgd1_edges),
                "published_gene_pairs": pub_wgd1_gene_pairs,
                "recall_in_wgd1_rbh_ge50_syn3_edges": matched_pub_in_wgd1_50,
                "recall_in_wgd1_rbh_ge50_syn3_pct": round(
                    100.0 * matched_pub_in_wgd1_50 / max(1, len(pub_wgd1_edges)), 2
                ),
                "recall_in_wgd1_rbh_all_syn3_edges": matched_pub_in_wgd1_all,
                "recall_in_wgd1_rbh_all_syn3_pct": round(
                    100.0 * matched_pub_in_wgd1_all / max(1, len(pub_wgd1_edges)), 2
                ),
            },
        },
        "split_policy": "SINGLE_AXIS_75_DEV_25_VAULT_FINAL_NO_VAL_DEV",
        "split_status": "STAGE0_LOCKED_FROM_GENUINE_WGD_GRAPH_PRE_B0",
        "genuine_wgd_connected_component_analysis": real_graph_regimes,
        "giant_component_policy": {
            "empirical_finding": (
                "Transitive merging of WGD1+WGD2 syntenic paralogons collapses 226/697 scaffolds "
                f"({real_graph_regimes['wgd1_plus_wgd2_syntenic_top3_ge35_min3_GIANT_COMPONENT']['giant_component_pct_bp']}% of MAC bp, "
                f"{real_graph_regimes['wgd1_plus_wgd2_syntenic_top3_ge35_min3_GIANT_COMPONENT']['giant_component_ies']:,} / {total_ies:,} IESs) "
                "into one giant component, and WGD1+WGD2+WGD3 collapses "
                f"{real_graph_regimes['wgd1_wgd2_wgd3_syntenic_top7_ge25_min3_GIANT_COMPONENT']['giant_component_pct_bp']}% of MAC bp "
                f"({real_graph_regimes['wgd1_wgd2_wgd3_syntenic_top7_ge25_min3_GIANT_COMPONENT']['giant_component_ies']:,} IESs). "
                "Unfiltered >=80%-identity paralogs likewise produce a "
                f"{real_graph_regimes['all_within_species_paralogs_min_id_ge80_unsyntenic_GIANT_COMPONENT']['giant_component_pct_bp']}% giant component. "
                "Consequently, transitive WGD1+2+3 connected components CANNOT be partitioned at 75%/25%."
            ),
            "adopted_policy": (
                "1. Lock atomic connected components at WGD1 syntenic ohnolog blocks (RBH >=50% protein identity, "
                f">=3 collinear anchors within <=15-gene gap): {len(comps_wgd1_50)} components "
                f"({real_graph_regimes['wgd1_syntenic_rbh_ge50_min3_LOCKED_PRIMARY']['n_multi_scaffold_components']} "
                "multi-scaffold WGD1 homeolog blocks + "
                f"{real_graph_regimes['wgd1_syntenic_rbh_ge50_min3_LOCKED_PRIMARY']['n_singleton_scaffolds']} singletons), "
                f"largest component = {real_graph_regimes['wgd1_syntenic_rbh_ge50_min3_LOCKED_PRIMARY']['giant_component_pct_bp']}% "
                f"of MAC bp (<25%), {round(100.0 * matched_pub_in_wgd1_50 / max(1, len(pub_wgd1_edges)), 2)}% "
                f"({matched_pub_in_wgd1_50}/{len(pub_wgd1_edges)}) recall of published Johri/Gout WGD1 scaffold edges. "
                "2. Partition those atomic WGD1 components into 75% DEV / 25% VAULT_FINAL using deterministic "
                "reference-only min-cut refinement minimizing cross-partition WGD2+WGD3 syntenic, RBH_all, and >=80%-id "
                f"paralog links within [74.75%, 75.25%] MAC bp. This cuts WGD1+2 leakage from "
                f"{naive_eval['cross_partition_paralogy_leakage']['wgd1_plus_wgd2_syntenic']['cross_partition_pct']}% (naive) to "
                f"{locked_eval['cross_partition_paralogy_leakage']['wgd1_plus_wgd2_syntenic']['cross_partition_pct']}% "
                f"and WGD1+2+3 leakage from "
                f"{naive_eval['cross_partition_paralogy_leakage']['wgd1_wgd2_wgd3_syntenic']['cross_partition_pct']}% to "
                f"{locked_eval['cross_partition_paralogy_leakage']['wgd1_wgd2_wgd3_syntenic']['cross_partition_pct']}%, "
                f"with {locked_eval['cross_partition_paralogy_leakage']['wgd1_syntenic_rbh_ge50_min3']['cross_partition_pct']}% "
                f"({locked_eval['cross_partition_paralogy_leakage']['wgd1_syntenic_rbh_ge50_min3']['cross_partition_pairs']}/"
                f"{locked_eval['cross_partition_paralogy_leakage']['wgd1_syntenic_rbh_ge50_min3']['total_pairs']}) WGD1 syntenic leakage. "
                "3. Pre-register an immutable VAULT_FINAL paralogy-exclusion mask excluding every VAULT_FINAL IES whose "
                "host gene has ANY residual cross-partition WGD1+2+3 syntenic, RBH_all, or >=80%-id paralog in DEV "
                f"({locked_eval['vault_final']['ies_masked_cross_partition_paralogy']:,} masked IESs; leaving "
                f"{locked_eval['vault_final']['ies_paralogy_clean']:,} / {locked_eval['vault_final']['ies_count_raw']:,} "
                f"= {locked_eval['vault_final']['pct_vault_ies_paralogy_clean']}% strictly paralogy-clean VAULT_FINAL IESs)."
            ),
            "b0_circularity_eliminated": (
                "The 75%/25% scaffold-to-split membership manifest is locked strictly from public reference & "
                "paralogy annotations BEFORE any B0 read alignment. Any cross-partition multi-mapping reads "
                "(MAPQ < 10 or XA/NH > 1) observed later during B0-res, plus any pre-excision +-250 bp flank "
                "self-homology / k=50/100 mappability hits computed on MAC+IES, are applied strictly as an additive "
                "post-lock QC/exclusion mask and NEVER alter the locked scaffold-to-split assignment."
            ),
            "effective_unit_caveat": (
                f"DEV holds {locked_eval['dev']['ies_count']:,} canonical IESs across {locked_eval['dev']['n_components']} "
                f"WGD1 connected components ({locked_eval['dev']['n_multi_scaffold_wgd1_blocks']} multi-scaffold homeolog "
                f"blocks; Kish effective independent component count N_eff_IES = {locked_eval['dev']['kish_neff_components_ies']}, "
                f"N_eff_bp = {locked_eval['dev']['kish_neff_components_bp']}); VAULT_FINAL holds "
                f"{locked_eval['vault_final']['ies_paralogy_clean']:,} paralogy-clean IESs across "
                f"{locked_eval['vault_final']['n_components']} WGD1 components "
                f"({locked_eval['vault_final']['n_multi_scaffold_wgd1_blocks']} multi-scaffold blocks; "
                f"N_eff_IES = {locked_eval['vault_final']['kish_neff_components_ies']}). "
                "Block-clustered inference and MDE power must use these real WGD1 homeolog blocks (not 44,928 naive i.i.d. loci)."
            ),
        },
        "partition_comparisons": {
            "naive_unmerged_697_scaffolds_NOT_WGD_SAFE": naive_eval,
            "wgd1_rbh_ge50_syn3_greedy_75_25": wgd1_greedy_eval,
            "LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25": locked_eval,
        },
        "locked_partition_manifest": {
            "manifest_sha256": locked_manifest_sha256,
            "n_scaffolds_total": len(locked_scaf_map),
            "multi_scaffold_wgd1_blocks": wgd1_block_manifest,
            "scaffold_to_split": canonical_manifest_obj["scaffold_to_split"],
        },
    }


def audit_zenodo_and_github() -> dict[str, Any]:
    """Query live Zenodo 4836464 metadata and Swart-lab GitHub repository structure (metadata only)."""
    t0 = time.monotonic()
    z = http_get_json(ZENODO_4836464_URL, category="zenodo_metadata_api", timeout=30)
    z_elapsed = round(time.monotonic() - t0, 3)
    z_files = [
        {
            "key": f.get("key"),
            "bytes": f.get("size"),
            "size_mb": round((f.get("size") or 0) / 1e6, 2),
            "checksum": f.get("checksum"),
            "download_url": f.get("links", {}).get("self"),
        }
        for f in z.get("files", [])
    ]

    gh_summary: dict[str, Any] = {}
    for repo, subpath in [
        ("Swart-lab/ICOP_code", "IES_retention"),
        ("Swart-lab/ICOP_code", "Alternative_excision"),
        ("Swart-lab/ICOP_code", "Nucleosome_density/input_files"),
        ("Swart-lab/IES_nuc_density", "data"),
    ]:
        url = f"https://api.github.com/repos/{repo}/contents/{subpath}"
        try:
            items = http_get_json(url, category="github_directory_listing_api", timeout=20)
            gh_summary[f"{repo}/{subpath}"] = {
                "ok": True,
                "n_items": len(items),
                "files": [{"name": it["name"], "type": it["type"], "bytes": it.get("size", 0)} for it in items],
            }
        except (urllib.error.URLError, TimeoutError) as exc:
            gh_summary[f"{repo}/{subpath}"] = {"ok": False, "error": str(exc)}

    return {
        "zenodo_4836464": {
            "record_id": 4836464,
            "doi": z.get("doi"),
            "title": z.get("metadata", {}).get("title"),
            "publication_date": z.get("metadata", {}).get("publication_date"),
            "fetch_elapsed_sec": z_elapsed,
            "files": z_files,
        },
        "swart_lab_github_metadata": gh_summary,
        "why_raw_ena_processing_is_required": (
            "Swart-lab/ICOP_code/Nucleosome_density/input_files/ICOP_IRS.tab.gz stores ONLY summary IRS ratios "
            "(columns: ies_name, ICOP1, ICOP2, ICOP1_2, ICOP1_2_PGM_MAC, CTRL_ICOP, CTRL_PGM_MAC_ICOP) without "
            "per-IES retained (ies+) vs precisely excised (ies-) molecule counts, without PRJEB21344 ISWI1-KD1/2 "
            "& ND7-KD1/2 per-replicate counts, and without ParTIES MILORD alternative-TA boundary-choice junctions "
            "and callable coverage denominators. Edmond 10.17617/3.ZBOLU8 also returns HTTP 403 to automated clients."
        ),
    }


def compute_aws_cost_model(runs_21344: list[dict[str, Any]], runs_64685: list[dict[str, Any]]) -> dict[str, Any]:
    """Transparent AWS EC2 Spot sizing & cost model (eu-west-2 London) compliant with Codex B9, B10, B11, B12."""
    all_target_runs = {r["run_accession"]: r for r in (runs_21344 + runs_64685)}

    # B11: Separate B0-res (1 single library resource benchmark) from B0-rep (replicate concordance check)
    # and keep developing-MAC PGM co-depletion DNase-seq scopes strictly separate from WGS retention scopes.
    scopes = {
        "B0_res_1lib_resource_benchmark": {
            "authorization_stage": "STAGE_1_FIRST_AUTHORIZED_UNIT",
            "description": (
                "Mandatory single-library resource & schema benchmark: 1 ISWI1-KD WGS run (ERR2010816, 7.818 GB). "
                "Measures ENA ingress MB/s, per-stage CPU & wall time, whole-process peak RAM, scratch high-water mark, "
                "retained output MB, MAC+IES TA parity, and streaming raw-input SHA256 overhead BEFORE any scale-up."
            ),
            "wgs_runs": ["ERR2010816"],
            "dnase_runs": [],
            "setup_per_node_hr": 0.30,
            "n_nodes": 1,
        },
        "B0_rep_2pair_concordance_incremental_3runs": {
            "authorization_stage": "STAGE_2_SEPARATE_AUTH_AFTER_B0_RES",
            "description": (
                "Replicate concordance & overdispersion gate (incremental after reusing ERR2010816 S3 checkpoint from B0-res): "
                "adds ND7-KD1 (ERR2010819) + Rep 2 pair ISWI-KD2/ND7-KD2 (ERR2010817, ERR2010820) = 3 new WGS runs on DEV."
            ),
            "wgs_runs": ["ERR2010819", "ERR2010817", "ERR2010820"],
            "dnase_runs": [],
            "setup_per_node_hr": 0.30,
            "n_nodes": 1,
        },
        "B0_rep_2pair_concordance_standalone_4runs": {
            "authorization_stage": "STAGE_2_SEPARATE_AUTH_AFTER_B0_RES_STANDALONE",
            "description": (
                "Full 2-pair ISWI1-KD vs ND7-KD replicate concordance scope (standalone without reusing B0-res): "
                "Rep 1 (ERR2010816/ERR2010819) + Rep 2 (ERR2010817/ERR2010820) = 4 WGS runs."
            ),
            "wgs_runs": ["ERR2010816", "ERR2010819", "ERR2010817", "ERR2010820"],
            "dnase_runs": [],
            "setup_per_node_hr": 0.35,
            "n_nodes": 1,
        },
        "B1_core_exp_b_wgs": {
            "authorization_stage": "STAGE_3_SCALEUP_AFTER_B0_REP",
            "description": (
                "Primary Exp B WGS retention & MILORD cohort ONLY (zero DNase-seq): "
                "PRJEB21344 ISWI1-KD x2 + ND7-KD x2 (4 runs) + PRJEB64685 ICOP1/ICOP2/ICOP1+2/ND7 (4 runs)."
            ),
            "wgs_runs": [
                "ERR2010816",
                "ERR2010817",
                "ERR2010819",
                "ERR2010820",
                "ERR12053504",
                "ERR12053505",
                "ERR12053506",
                "ERR12053507",
            ],
            "dnase_runs": [],
            "setup_per_node_hr": 0.35,
            "n_nodes": 1,
        },
        "B1_extended_wgs_with_cofactors": {
            "authorization_stage": "OPTIONAL_WGS_COFACTORS",
            "description": (
                "B1_core_exp_b_wgs + PRJEB21344 PTCAF1-KD (ERR2010818) & early unmatched WCP1/2 pilot (ERR2798681, exploratory only)."
            ),
            "wgs_runs": [
                "ERR2010816",
                "ERR2010817",
                "ERR2010819",
                "ERR2010820",
                "ERR12053504",
                "ERR12053505",
                "ERR12053506",
                "ERR12053507",
                "ERR2010818",
                "ERR2798681",
            ],
            "dnase_runs": [],
            "setup_per_node_hr": 0.35,
            "n_nodes": 1,
        },
        "B2_dnase_core_only_pgm_codepletion": {
            "authorization_stage": "OPTIONAL_SEPARATE_DEVELOPING_MAC_DNASE_CONTROL",
            "description": (
                "Strictly separate developing-MAC PGM co-depletion nucleosome-density control arm (NOT WGS retention): "
                "ISWI1/PGM & ICOP1/2/PGM DNA-input WGS (4 runs) + Atlantis dsDNase-seq (4 runs; requires own 1-run DNase micro-benchmark first)."
            ),
            "wgs_runs": ["ERR2798685", "ERR2798686", "ERR12053508", "ERR12053509"],
            "dnase_runs": ["ERR2798687", "ERR2798688", "ERR12057047", "ERR12057048"],
            "setup_per_node_hr": 0.45,
            "n_nodes": 1,
        },
        "B2_core_wgs_plus_core_dnase_nuc_density": {
            "authorization_stage": "OPTIONAL_COMBINED_CORE_WGS_AND_DNASE",
            "description": (
                "Combined B1_core_exp_b_wgs (8 WGS runs) + B2_dnase_core_only (4 PGM DNA-input WGS + 4 developing-MAC DNase-seq runs)."
            ),
            "wgs_runs": [
                "ERR2010816",
                "ERR2010817",
                "ERR2010819",
                "ERR2010820",
                "ERR12053504",
                "ERR12053505",
                "ERR12053506",
                "ERR12053507",
                "ERR2798685",
                "ERR2798686",
                "ERR12053508",
                "ERR12053509",
            ],
            "dnase_runs": ["ERR2798687", "ERR2798688", "ERR12057047", "ERR12057048"],
            "setup_per_node_hr": 0.45,
            "n_nodes": 1,
        },
        "B2_full_all_dna_including_nowa_and_cofactors": {
            "authorization_stage": "OPTIONAL_FULL_ALL_22_DNA_RUNS",
            "description": (
                "All 22 DNA runs across PRJEB21344 (14 runs, incl. submitted_ftp-only ERR9746266/67) + "
                "PRJEB64685 DNA (8 runs); strictly excludes 15 mRNA/sRNA OTHER runs."
            ),
            "wgs_runs": [
                "ERR2010816",
                "ERR2010817",
                "ERR2010818",
                "ERR2010819",
                "ERR2010820",
                "ERR2798681",
                "ERR2798685",
                "ERR2798686",
                "ERR9746264",
                "ERR9746265",
                "ERR12053504",
                "ERR12053505",
                "ERR12053506",
                "ERR12053507",
                "ERR12053508",
                "ERR12053509",
            ],
            "dnase_runs": [
                "ERR2798687",
                "ERR2798688",
                "ERR9746266",
                "ERR9746267",
                "ERR12057047",
                "ERR12057048",
            ],
            "setup_per_node_hr": 0.45,
            "n_nodes": 1,
        },
    }

    ingress_mb_s_conservative = 60.0
    ingress_mb_s_nominal = 100.0
    wgs_pairs_per_sec_16vcpu = 20_000.0
    dnase_pairs_per_sec_16vcpu = 55_000.0
    parallel_32vcpu_speedup = 1.85
    # B10: Explicit Spot interruption retry multiplier (+15% compute+ingress + 1 extra node re-bootstrap in stress ceiling)
    spot_interruption_retry_multiplier = 1.15
    spot_stress_extra_reboots = 1

    # B9: Verified REAL AWS EC2 instances in eu-west-2 (ZERO unavailable instance families!)
    # Rates are explicitly flagged as MODELLED pending live `aws ec2 describe-spot-price-history` quote.
    instances = {
        "c6id.4xlarge": {
            "architecture": "x86_64 (Intel Xeon Ice Lake)",
            "aws_catalog_verified": True,
            "pricing_status": "MODELLED_PENDING_LIVE_SPOT_PRICE_HISTORY",
            "vcpu": 16,
            "ram_gib": 32,
            "nvme_gb": 950,
            "max_concurrent_libraries": 1,
            "peak_scratch_budget_wgs_gb": 43.0,
            "peak_scratch_budget_dnase_gb": 73.0,
            "concurrency_scratch_ceiling_gb": 75.0,
            "region": "eu-west-2",
            "ebs_root_gb_gp3": 30,
            "ebs_usd_per_hr": 0.004,
            "ondemand_usd_per_hr": 0.966,
            "spot_base_usd_per_hr": 0.42,
            "spot_2x_usd_per_hr": 0.84,
            "speedup_vs_16vcpu": 1.0,
            "role": "Primary recommended x86_64 (strictly 1 library in flight; <=75 GB peak scratch << 950 GB NVMe)",
        },
        "c7gd.4xlarge": {
            "architecture": "arm64 (AWS Graviton3)",
            "aws_catalog_verified": True,
            "pricing_status": "MODELLED_PENDING_LIVE_SPOT_PRICE_HISTORY",
            "vcpu": 16,
            "ram_gib": 32,
            "nvme_gb": 950,
            "max_concurrent_libraries": 1,
            "peak_scratch_budget_wgs_gb": 43.0,
            "peak_scratch_budget_dnase_gb": 73.0,
            "concurrency_scratch_ceiling_gb": 75.0,
            "region": "eu-west-2",
            "ebs_root_gb_gp3": 30,
            "ebs_usd_per_hr": 0.004,
            "ondemand_usd_per_hr": 0.869,
            "spot_base_usd_per_hr": 0.38,
            "spot_2x_usd_per_hr": 0.76,
            "speedup_vs_16vcpu": 1.0,
            "role": "Lower-cost ARM64 Graviton3 alternative (1 library in flight; <=75 GB << 950 GB NVMe; verify bowtie2/hisat2/ParTIES ARM64 in B0-res if chosen)",
        },
        "c6id.8xlarge": {
            "architecture": "x86_64 (Intel Xeon Ice Lake)",
            "aws_catalog_verified": True,
            "pricing_status": "MODELLED_PENDING_LIVE_SPOT_PRICE_HISTORY",
            "vcpu": 32,
            "ram_gib": 64,
            "nvme_gb": 1900,
            "max_concurrent_libraries": 2,
            "peak_scratch_budget_wgs_gb": 88.0,
            "peak_scratch_budget_dnase_gb": 150.0,
            "concurrency_scratch_ceiling_gb": 160.0,
            "region": "eu-west-2",
            "ebs_root_gb_gp3": 30,
            "ebs_usd_per_hr": 0.004,
            "ondemand_usd_per_hr": 1.932,
            "spot_base_usd_per_hr": 0.84,
            "spot_2x_usd_per_hr": 1.68,
            "speedup_vs_16vcpu": parallel_32vcpu_speedup,
            "role": "Fast-turnaround x86_64 alternative (2 libraries concurrently @ 16 threads each; <=160 GB peak scratch << 1,900 GB NVMe)",
        },
    }

    # Programmatic scratch-capacity check across every instance (B11 — zero concurrency contradiction!)
    for iname, icfg in instances.items():
        if abs(icfg["spot_2x_usd_per_hr"] - 2.0 * icfg["spot_base_usd_per_hr"]) > 1e-9:
            raise RuntimeError(f"Instance {iname} spot_2x rate is not exact 2x spot_base.")
        max_modeled = max(icfg["peak_scratch_budget_wgs_gb"], icfg["peak_scratch_budget_dnase_gb"])
        if max_modeled > icfg["concurrency_scratch_ceiling_gb"]:
            raise RuntimeError(f"Instance {iname} scratch budget {max_modeled} exceeds ceiling {icfg['concurrency_scratch_ceiling_gb']}.")
        if icfg["concurrency_scratch_ceiling_gb"] >= icfg["nvme_gb"]:
            raise RuntimeError(f"Instance {iname} scratch ceiling exceeds local NVMe capacity.")

    scratch_budget = {
        "max_single_wgs_fastq_gb_dec": 11.013,
        "max_single_core_wgs_fastq_gb_dec": 10.201,
        "single_library_peak_nvme_wgs_gb": 43.0,
        "max_single_dnase_fastq_gb_dec": 38.971,
        "single_library_peak_nvme_dnase_gb": 73.0,
        "single_library_concurrency_1_ceiling_gb": 75.0,
        "two_library_concurrency_2_peak_nvme_dnase_gb": 150.0,
        "two_library_concurrency_2_ceiling_gb": 160.0,
        "nvme_headroom_c6id_4xlarge_c7gd_4xlarge": "75.0 GB ceiling vs 950 GB NVMe (12.7x headroom at 1-library concurrency)",
        "nvme_headroom_c6id_8xlarge": "160.0 GB ceiling vs 1,900 GB NVMe (11.9x headroom at 2-library concurrency)",
        "anti_bloat_rule": (
            "NEVER gunzip FASTQs to disk (feed .fastq.gz natively to bowtie2/hisat2) and NEVER write uncompressed .sam "
            "(pipe hisat2 | awk 125-175bp | samtools view -f2 -b | samtools sort). Stream raw-input SHA256+MD5 during "
            "download via tee >(sha256sum) >(md5sum). Upload compact <50 MB/run MIRET/MILORD/htseq tables + SHA256 "
            "manifests to private S3, then rm -rf FASTQ & BAM before starting the next run."
        ),
    }

    scope_results: dict[str, Any] = {}
    for scope_name, cfg in scopes.items():
        wgs_list = [all_target_runs[acc] for acc in cfg["wgs_runs"]]
        dnase_list = [all_target_runs[acc] for acc in cfg["dnase_runs"]]
        all_list = wgs_list + dnase_list
        n_nodes = cfg["n_nodes"]
        setup_per_node_hr = cfg["setup_per_node_hr"]

        wgs_gb = sum(r["effective_download_bytes"] for r in wgs_list) / 1e9
        dnase_gb = sum(r["effective_download_bytes"] for r in dnase_list) / 1e9
        tot_gb = wgs_gb + dnase_gb

        wgs_pairs = sum(r["inferred_read_pairs"] or 0 for r in wgs_list)
        dnase_pairs = 0
        imputed_runs = []
        for r in dnase_list:
            if r["inferred_read_pairs"] is not None:
                dnase_pairs += r["inferred_read_pairs"]
            else:
                est_pairs = int((r["effective_download_bytes"] / 0.50) / 150.0)
                dnase_pairs += est_pairs
                imputed_runs.append({"run": r["run_accession"], "imputed_read_pairs": est_pairs})

        ingress_hr_cons = (tot_gb * 1000.0) / (ingress_mb_s_conservative * 3600.0)
        ingress_hr_nom = (tot_gb * 1000.0) / (ingress_mb_s_nominal * 3600.0)
        compute_hr_wgs_16 = wgs_pairs / (wgs_pairs_per_sec_16vcpu * 3600.0)
        compute_hr_dnase_16 = dnase_pairs / (dnase_pairs_per_sec_16vcpu * 3600.0)
        compute_hr_tot_16 = compute_hr_wgs_16 + compute_hr_dnase_16

        per_instance: dict[str, Any] = {}
        for inst_name, icfg in instances.items():
            # Effective speedup only applies when there are >= 2 runs in scope for 2-library concurrent instance
            eff_spd = icfg["speedup_vs_16vcpu"] if len(all_list) >= icfg["max_concurrent_libraries"] else 1.0
            comp_hr = compute_hr_tot_16 / eff_spd

            # B10: NEVER divide setup_per_node_hr by n_nodes!
            # Fleet node-hours = n_nodes * setup_per_node_hr + ingress_hr + comp_hr.
            wall_hr_base_cons = setup_per_node_hr + (ingress_hr_cons + comp_hr) / n_nodes
            node_hr_base_cons = n_nodes * setup_per_node_hr + ingress_hr_cons + comp_hr
            wall_hr_nom = setup_per_node_hr + (ingress_hr_nom + comp_hr * 0.80) / n_nodes

            # B10: Genuine stress duration = retry multiplier on ingress+compute + 1 full node re-bootstrap
            node_hr_stress_retry = (
                (n_nodes + spot_stress_extra_reboots) * setup_per_node_hr
                + spot_interruption_retry_multiplier * (ingress_hr_cons + comp_hr)
            )
            wall_hr_stress_retry = node_hr_stress_retry / n_nodes

            # Aggregate ingress required if overlapping fully with compute (for throughput sanity check)
            req_ingress_mb_s = (tot_gb * 1000.0) / max(1e-6, comp_hr * 3600.0)
            bottleneck = "COMPUTE_BOUND" if comp_hr >= ingress_hr_cons else "INGRESS_BOUND"

            ebs_base_usd = node_hr_base_cons * icfg["ebs_usd_per_hr"]
            ebs_stress_usd = node_hr_stress_retry * icfg["ebs_usd_per_hr"]

            spot_base_usd = node_hr_base_cons * icfg["spot_base_usd_per_hr"] + ebs_base_usd
            spot_2x_same_dur_usd = node_hr_base_cons * icfg["spot_2x_usd_per_hr"] + ebs_base_usd
            spot_2x_stress_retry_usd = node_hr_stress_retry * icfg["spot_2x_usd_per_hr"] + ebs_stress_usd
            ondemand_usd = node_hr_base_cons * icfg["ondemand_usd_per_hr"] + ebs_base_usd

            per_instance[inst_name] = {
                "n_nodes": n_nodes,
                "max_concurrent_libraries": min(len(all_list), icfg["max_concurrent_libraries"]),
                "concurrency_scratch_ceiling_gb": (
                    icfg["concurrency_scratch_ceiling_gb"]
                    if len(all_list) >= icfg["max_concurrent_libraries"]
                    else 75.0
                ),
                "setup_per_node_hr": round(setup_per_node_hr, 2),
                "ingress_hr_conservative_60MBs": round(ingress_hr_cons, 2),
                "ingress_hr_nominal_100MBs": round(ingress_hr_nom, 2),
                "required_aggregate_ingress_mb_s_to_keep_cpu_fed": round(req_ingress_mb_s, 2),
                "compute_hr_wgs": round(compute_hr_wgs_16 / eff_spd, 2),
                "compute_hr_dnase": round(compute_hr_dnase_16 / eff_spd, 2),
                "compute_hr_total": round(comp_hr, 2),
                "wall_clock_hr_conservative": round(wall_hr_base_cons, 2),
                "wall_clock_hr_nominal": round(wall_hr_nom, 2),
                "node_hr_conservative": round(node_hr_base_cons, 2),
                "node_hr_stress_with_retry": round(node_hr_stress_retry, 2),
                "wall_clock_hr_stress_with_retry": round(wall_hr_stress_retry, 2),
                "dominant_bottleneck": bottleneck,
                "ebs_base_usd": round(ebs_base_usd, 3),
                "ebs_stress_usd": round(ebs_stress_usd, 3),
                "spot_base_usd": round(spot_base_usd, 2),
                "spot_2x_same_duration_usd": round(spot_2x_same_dur_usd, 2),
                "spot_2x_stress_with_retry_usd": round(spot_2x_stress_retry_usd, 2),
                "ondemand_usd": round(ondemand_usd, 2),
            }

        scope_results[scope_name] = {
            "authorization_stage": cfg["authorization_stage"],
            "description": cfg["description"],
            "n_runs_total": len(all_list),
            "n_wgs_runs": len(wgs_list),
            "n_dnase_runs": len(dnase_list),
            "wgs_gb_dec": round(wgs_gb, 3),
            "dnase_gb_dec": round(dnase_gb, 3),
            "total_gb_dec": round(tot_gb, 3),
            "wgs_read_pairs": wgs_pairs,
            "dnase_read_pairs_incl_imputed": dnase_pairs,
            "imputed_pair_runs": imputed_runs,
            "instances": per_instance,
        }

    return {
        "region": "eu-west-2 (London; <2 ms RTT to EBI/ENA Hinxton UK; $0.00/GB AWS inbound internet ingress)",
        "pricing_qualification": (
            "All USD figures below are MODELLED estimates pending a live timestamped "
            "`aws ec2 describe-spot-price-history --region eu-west-2 --instance-types c6id.4xlarge c7gd.4xlarge c6id.8xlarge` "
            "quote captured immediately prior to requesting O.J.R. spending authorization."
        ),
        "rate_assumptions": {
            "ingress_mb_s_conservative": ingress_mb_s_conservative,
            "ingress_mb_s_nominal": ingress_mb_s_nominal,
            "wgs_pairs_per_sec_16vcpu": wgs_pairs_per_sec_16vcpu,
            "dnase_pairs_per_sec_16vcpu": dnase_pairs_per_sec_16vcpu,
            "parallel_32vcpu_speedup": parallel_32vcpu_speedup,
            "spot_interruption_retry_multiplier": spot_interruption_retry_multiplier,
            "spot_stress_extra_reboots": spot_stress_extra_reboots,
            "setup_overhead_rule": "Per-node setup/index time is strictly per-node (n_nodes * setup_per_node_hr), NEVER divided by n_nodes.",
            "s3_compact_output_gb": 1.0,
            "s3_monthly_usd": 0.03,
        },
        "instances": instances,
        "nvme_scratch_budget": scratch_budget,
        "execution_scopes": scope_results,
        "provenance_and_termination_controls_B12": {
            "raw_input_sha256_streaming": (
                "Every ENA FASTQ download MUST stream through `tee >(sha256sum > run_R1.sha256) >(md5sum > run_R1.md5)` "
                "to verify ENA MD5 AND record an immutable raw-input SHA256 digest before alignment. ENA MD5s and "
                "output hashes alone are explicitly rejected as insufficient."
            ),
            "mandatory_four_manifests": [
                "1. Immutable raw-input FASTQ SHA256 + verified ENA MD5 manifest per run",
                "2. Immutable reference FASTA / GFF3 / bowtie2 & hisat2 index SHA256 manifest",
                "3. Immutable locked WGD1 scaffold-to-split partition manifest SHA256 (identical to Stage-0 lock)",
                "4. Immutable compact output (MIRET, MILORD, htseq-count, samtools stats) SHA256 manifest",
            ],
            "tool_version_pinning_and_log_sanitization": (
                "Emit a per-node environment manifest pinning exact versions of bowtie2, hisat2, samtools, bedtools, "
                "htseq-count, ParTIES commit SHA, perl, python3, and EC2 AMI ID. Sanitize all archived logs via "
                "regex redaction of AWS account IDs, ARNs, private IPs, bucket names, and tokens before S3/repo archival."
            ),
            "termination_and_spot_interruption_controls": {
                "guest_initiated_shutdown": (
                    "Set `InstanceInitiatedShutdownBehavior=terminate` on launch so normal completion or idle-watchdog "
                    "`shutdown -h now` terminates the instance instead of leaving it stopped."
                ),
                "spot_interruption_behavior": (
                    "Set `InstanceInterruptionBehavior=terminate` on one-shot Spot requests (`Type=one-time`, NEVER persistent "
                    "auto-relaunch). Poll IMDSv2 `http://169.254.169.254/latest/meta-data/spot/instance-action` every 5s "
                    "to flush the current checkpoint log cleanly on 2-minute interruption notice; Spot termination itself "
                    "is executed by the EC2 control plane and is distinct from guest-initiated shutdown."
                ),
                "external_termination_and_residual_ebs_verification": (
                    "A guest shutdown trap alone CANNOT certify termination. After every run/batch, execute external "
                    "control-plane checks from the local workstation: (a) `aws ec2 describe-instances` confirms "
                    "`State.Name == terminated`; (b) `aws ec2 describe-spot-instance-requests` confirms `State in "
                    "(cancelled, closed)`; (c) `aws ec2 describe-volumes --filters Name=status,Values=available` "
                    "confirms ZERO orphaned/residual EBS volumes (`DeleteOnTermination=true` on root gp3)."
                ),
            },
            "secret_hygiene": (
                "Keep all SSH .pem keys, instance IPs, AWS credentials (~/.aws/), IAM roles/ARNs, and private S3 "
                "bucket names strictly outside Git."
            ),
        },
    }


def summarize_project(study_meta: dict[str, Any], runs: list[dict[str, Any]]) -> dict[str, Any]:
    by_strat_cnt = Counter(r["library_strategy"] for r in runs)
    by_strat_fq_gb: dict[str, float] = defaultdict(float)
    by_strat_eff_gb: dict[str, float] = defaultdict(float)
    by_bucket_cnt = Counter(r["bucket"] for r in runs)
    by_bucket_eff_gb: dict[str, float] = defaultdict(float)
    for r in runs:
        by_strat_fq_gb[r["library_strategy"]] += r["fastq_bytes"] / 1e9
        by_strat_eff_gb[r["library_strategy"]] += r["effective_download_bytes"] / 1e9
        by_bucket_eff_gb[r["bucket"]] += r["effective_download_bytes"] / 1e9

    return {
        "study_metadata": study_meta,
        "n_runs": len(runs),
        "all_paired_end": all(r["library_layout"] == "PAIRED" for r in runs),
        "counts_by_strategy": dict(sorted(by_strat_cnt.items())),
        "fastq_gb_dec_by_strategy": {k: round(v, 3) for k, v in sorted(by_strat_fq_gb.items())},
        "effective_gb_dec_by_strategy": {k: round(v, 3) for k, v in sorted(by_strat_eff_gb.items())},
        "total_fastq_gb_dec": round(sum(r["fastq_bytes"] for r in runs) / 1e9, 3),
        "total_submitted_only_fallback_gb_dec": round(
            sum(r["submitted_bytes"] for r in runs if r["uses_submitted_fallback"]) / 1e9, 3
        ),
        "total_effective_download_gb_dec": round(sum(r["effective_download_bytes"] for r in runs) / 1e9, 3),
        "counts_by_bucket": dict(sorted(by_bucket_cnt.items())),
        "effective_gb_dec_by_bucket": {k: round(v, 3) for k, v in sorted(by_bucket_eff_gb.items())},
        "runs": sorted(runs, key=lambda x: (x["bucket"], x["run_accession"])),
    }


def compute_runtime_execution_audit(script_path: Path) -> dict[str, Any]:
    """Programmatically compute runtime safety & integrity fields (B13 — ZERO static safety literals!)."""
    src_bytes = script_path.read_bytes()
    src_text = src_bytes.decode("utf-8")
    tree = ast.parse(src_text, filename=str(script_path))
    ast_assert_count = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    if ast_assert_count != 0:
        raise RuntimeError(f"Script contains {ast_assert_count} AST assert statement(s); must be 0.")

    # Linux ru_maxrss is in KiB
    peak_rss_mb = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2)
    total_bytes_fetched = sum(item["bytes_fetched"] for item in NETWORK_FETCH_LEDGER)
    max_single_fetch_bytes = max((item["bytes_fetched"] for item in NETWORK_FETCH_LEDGER), default=0)
    seq_urls_fetched = sum(
        1 for item in NETWORK_FETCH_LEDGER if any(item["url"].lower().endswith(ext) for ext in SEQ_DATA_EXTS)
    )
    outcome_urls_fetched = sum(
        1 for item in NETWORK_FETCH_LEDGER if any(tok in item["url"].lower() for tok in OUTCOME_FILENAME_TOKENS)
    )

    git_head = "unavailable"
    try:
        res = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            git_head = res.stdout.strip()
    except OSError:
        pass

    return {
        "audit_scope_note": (
            "Programmatically measured for THIS execution of this script only; does NOT certify prior untracked "
            "working-tree history outside the committed Git record (B13)."
        ),
        "script_path": str(script_path.relative_to(REPO_ROOT)),
        "script_sha256": hashlib.sha256(src_bytes).hexdigest(),
        "git_head_short_readonly": git_head,
        "python_version": sys.version.split()[0],
        "python_optimize_flag": sys.flags.optimize,
        "ast_assert_count_measured": ast_assert_count,
        "omp_num_threads_env": os.environ.get("OMP_NUM_THREADS", "unset"),
        "peak_rss_mb_measured": peak_rss_mb,
        "peak_rss_under_250mb": peak_rss_mb < 250.0,
        "network_fetches_count": len(NETWORK_FETCH_LEDGER),
        "total_bytes_fetched_measured": total_bytes_fetched,
        "total_mb_fetched_measured": round(total_bytes_fetched / 1e6, 3),
        "max_single_fetch_mb_measured": round(max_single_fetch_bytes / 1e6, 3),
        "sequencing_data_urls_fetched_measured": seq_urls_fetched,
        "biological_outcome_urls_fetched_measured": outcome_urls_fetched,
        "network_fetch_ledger": NETWORK_FETCH_LEDGER,
    }


def main() -> None:
    if os.environ.get("OMP_NUM_THREADS") not in (None, "1"):
        raise RuntimeError("Run with OMP_NUM_THREADS=1 strictly enforced.")

    t_start = time.monotonic()

    # 1. Live ENA Portal queries for PRJEB64685, PRJEB21344, and PRJEB12406 (dedup reference)
    study_metas: dict[str, Any] = {}
    runs_by_project: dict[str, list[dict[str, Any]]] = {}
    for prj in ("PRJEB64685", "PRJEB21344", "PRJEB12406"):
        s_url = (
            f"https://www.ebi.ac.uk/ena/portal/api/filereport?"
            f"accession={prj}&result=study&fields={ENA_STUDY_FIELDS}&format=json"
        )
        s_rows = http_get_json(s_url, category="ena_study_metadata_api", timeout=30)
        study_metas[prj] = s_rows[0] if s_rows else {"study_accession": prj}

        r_url = (
            f"https://www.ebi.ac.uk/ena/portal/api/filereport?"
            f"accession={prj}&result=read_run&fields={ENA_RUN_FIELDS}&format=json"
        )
        raw_runs = http_get_json(r_url, category="ena_run_metadata_api", timeout=30)
        runs_by_project[prj] = [classify_run(prj, row) for row in raw_runs]

    # 2. Dynamic dual-inventory (submitted_md5 + fastq_md5) reuse/duplication audit (W2)
    reuse_audit = detect_library_reuse(
        runs_by_project["PRJEB12406"] + runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"]
    )

    # 3. Biological replicate inventory summary
    replicate_audit = {
        "ISWI1_KD_vs_ND7_KD_WGS_PRJEB21344": {
            "biological_replicates_per_condition": 2,
            "pairs": [
                {
                    "rep": 1,
                    "iswi1_run": "ERR2010816",
                    "ctrl_run": "ERR2010819",
                    "mate_bp": 125.0,
                    "flowcell_note": "Matched 2015 HiSeq 3000 flowcell 150423_SND405_A_L001",
                },
                {
                    "rep": 2,
                    "iswi1_run": "ERR2010817",
                    "ctrl_run": "ERR2010820",
                    "mate_bp": 150.2,
                    "flowcell_note": "HiSeq 3000; exact submitted-MD5 re-deposit of PRJEB12406 ERR1212639 & ERR1212640",
                },
            ],
            "caveat": (
                "PMC9670198 Data Availability text omits ERR2010820 while stating ND7-KD has 2 biological replicates; "
                "ERR2010820 is live in PRJEB21344. Primary ISWI1-KD vs ND7-KD remains strictly n=2 biological replicates."
            ),
        },
        "ICOP_KD_vs_ND7_KD_WGS_PRJEB64685": {
            "biological_replicates_per_condition": 1,
            "conditions": {
                "ND7-KD (fresh 2025 CTRL)": ["ERR12053504"],
                "ICOP1-KD": ["ERR12053505"],
                "ICOP2-KD": ["ERR12053506"],
                "ICOP1/2-KD": ["ERR12053507"],
            },
            "caveat": (
                "n=1 biological replicate per condition. Singh et al. 2025 (PMC11789628) explicitly reused Singh et al. "
                "2022 (PMC9670198) ISWI1-KD WGS data as a positive control; ICOP is a related ISWI1-complex pathway "
                "contrast, NOT an independent replicate of ISWI1-KD."
            ),
        },
        "Developing_MAC_Nucleosome_Density_PGM_Codepletion": {
            "assay_type": (
                "Atlantis dsDNase-seq (125-175 bp size-selected; tagged MNase-Seq in ENA) paired with "
                "PGM-co-depletion WGS DNA-input controls (strictly separate from WGS retention)"
            ),
            "biological_replicates_per_condition": 1,
            "pairs": [
                {
                    "pair": "ISWI1/PGM vs ND7/PGM (PRJEB21344, 2018)",
                    "dnase_runs": ["ERR2798687", "ERR2798688"],
                    "dna_input_runs": ["ERR2798686", "ERR2798685"],
                },
                {
                    "pair": "ICOP1/2/PGM vs ND7/PGM (PRJEB64685, 2023)",
                    "dnase_runs": ["ERR12057047", "ERR12057048"],
                    "dna_input_runs": ["ERR12053509", "ERR12053508"],
                },
                {
                    "pair": "NOWA1/2/PGM vs ND7/PGM (PRJEB21344, 2022)",
                    "dnase_runs": ["ERR9746266", "ERR9746267"],
                    "dna_input_runs": ["ERR9746265", "ERR9746264"],
                    "ena_note": "ERR9746266 & ERR9746267 have 0 fastq_bytes and missing fastq_md5; must fetch submitted_ftp (13.537 GB).",
                },
            ],
            "biological_caveat": (
                "PGM co-depletion arrests IES excision in developing new MACs (anlagen) so IESs remain present for mapping; "
                "this is perturbed developing-MAC chromatin, strictly separate from WGS retention and NOT untreated "
                "germline MIC or vegetative somatic MAC."
            ),
        },
    }

    # 4. Genuine WGD-ohnolog connected-component graph & locked 75/25 split (B4)
    assembly_split = audit_assembly_and_genuine_wgd_splits()

    # 5. Live Zenodo 4836464 & GitHub schema verification
    zenodo_github = audit_zenodo_and_github()

    # 6. Transparent AWS EC2 Spot cost model (B9, B10, B11, B12)
    aws_model = compute_aws_cost_model(runs_by_project["PRJEB21344"], runs_by_project["PRJEB64685"])

    # 7. Astra Exp B statistical & negative-control contract (Ledger §2B)
    statistical_contract = {
        "unit_of_analysis": (
            "One IES = one locus unit, clustered by locked WGD1 syntenic connected component "
            f"(DEV: {assembly_split['partition_comparisons']['LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25']['dev']['n_components']} "
            f"components, {assembly_split['partition_comparisons']['LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25']['dev']['n_multi_scaffold_wgd1_blocks']} "
            f"multi-scaffold blocks, Kish N_eff_IES={assembly_split['partition_comparisons']['LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25']['dev']['kish_neff_components_ies']})"
        ),
        "primary_estimand": "Condition (ISWI1-KD vs matched ND7-KD) x pre-excision inward-oriented 1/10.3 bp^-1 flank score interaction",
        "primary_model": "Overdispersed binomial (beta-binomial / quasi-binomial) on ParTIES MIRET counts (retained ies+, informative ies+ + ies-) with locus and biological-replicate random/clustered effects",
        "flank_score_definition": "Mean of the two inward-oriented (MAC[-] -> IES[+]), masked real projections at exact 1/10.3 bp^-1; fixed phase orientation with zero physical sign claim",
        "mandatory_nuisance_x_condition_terms": [
            "Flexible IES length spline",
            "IES length modulo ~10.3 bp excision periodicity (26-28, 36-38, 46-48 bp peaks vs troughs)",
            "Terminal motif quality (5'-TA-3' & 5'-TAYAGYNR-3' TIR score)",
            "Local GC steps & trivial complexity baseline (distinct 3-mer + dinucleotide + GC%)",
            "Link-additive full-window + composition-cubic baseline before any order-2 interaction claim",
            "Exonic vs intronic/intergenic status & coding reading frame (0/1/2)",
            "IES evolutionary age (Sellis et al. 2021) & baseline WGS DNA coverage",
            "Known epigenetic pathway dependence (EZL1, Dcl2/3/5, PTCAF1)",
        ],
        "opposite_end_and_long_ies_controls": [
            "Mask BOTH terminal motifs wherever either boundary enters a scoring window",
            "Explicit two-boundary length + GC-step composition baseline",
            "Retained-side-only (MAC-flank-only) directional validation",
            (
                "Long isolated IES validation (L_IES >= 300 bp, >250 bp from nearest neighbor IES): "
                f"{assembly_split['canonical_ies_long_isolated_ge300_dist250']} total "
                f"(DEV={assembly_split['partition_comparisons']['LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25']['dev']['long_isolated_ies_count']}, "
                f"VAULT_FINAL paralogy-clean={assembly_split['partition_comparisons']['LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25']['vault_final']['long_isolated_ies_paralogy_clean']})"
            ),
            "Oracle-fail real-sequence control preserving paired TA spacing (unmasked / one-boundary statistic MUST fail on it)",
        ],
        "separate_alt_ta_boundary_choice_followup": {
            "source": "ParTIES MILORD alternative/cryptic TA excision junctions + callable paired-read coverage denominator",
            "model": "Conditional boundary competition among unused candidate TA pairs in the same IES neighborhood given an error, adjusting for admissible length distribution, TAYAGYNR motif, reading frame, and junction observability",
            "non_rescue_rule": "Retention and alternative-TA boundary choice have distinct denominators; a sparse boundary-choice study CANNOT be rescued by a positive retention study (and vice versa).",
        },
        "stipulation_s1_requirement": "Mandatory committed-script Stipulation-S1 phasing plots comparing Exp B flank/retention profiles against matched off-structure / paired-TA controls and separate PGM-co-depletion developing-MAC DNase-seq density profiles before any alignment verdict.",
    }

    # 8. Programmatic runtime execution audit (B13 — computed after all fetches & graph builds)
    runtime_audit = compute_runtime_execution_audit(Path(__file__).resolve())
    if not runtime_audit["peak_rss_under_250mb"]:
        raise RuntimeError(f"Peak RSS {runtime_audit['peak_rss_mb_measured']} MB exceeded 250 MB Stage-0 ceiling.")

    payload = {
        "schema_version": "AWS_PLAN_TIER1_PARAMECIUM_EXPB_v2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_audit_elapsed_sec": round(time.monotonic() - t_start, 3),
        "runtime_execution_audit": runtime_audit,
        "combined_target_totals": {
            "projects_in_exp_b": ["PRJEB21344", "PRJEB64685"],
            "n_runs_total_both_projects": len(runs_by_project["PRJEB21344"]) + len(runs_by_project["PRJEB64685"]),
            "n_runs_dna_only_both_projects": sum(
                1
                for r in (runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"])
                if not r["bucket"].startswith("bucket_3_")
            ),
            "n_runs_excluded_transcriptomic_prjeb64685": sum(
                1 for r in runs_by_project["PRJEB64685"] if r["bucket"].startswith("bucket_3_")
            ),
            "total_ena_fastq_gb_dec_both_projects": round(
                sum(r["fastq_bytes"] for r in (runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"])) / 1e9,
                3,
            ),
            "total_submitted_fallback_gb_dec": round(
                sum(
                    r["submitted_bytes"]
                    for r in (runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"])
                    if r["uses_submitted_fallback"]
                )
                / 1e9,
                3,
            ),
            "total_effective_download_gb_dec_both_projects": round(
                sum(
                    r["effective_download_bytes"]
                    for r in (runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"])
                )
                / 1e9,
                3,
            ),
            "total_effective_dna_only_gb_dec": round(
                sum(
                    r["effective_download_bytes"]
                    for r in (runs_by_project["PRJEB21344"] + runs_by_project["PRJEB64685"])
                    if not r["bucket"].startswith("bucket_3_")
                )
                / 1e9,
                3,
            ),
        },
        "ena_projects": {
            "PRJEB64685": summarize_project(study_metas["PRJEB64685"], runs_by_project["PRJEB64685"]),
            "PRJEB21344": summarize_project(study_metas["PRJEB21344"], runs_by_project["PRJEB21344"]),
            "PRJEB12406_dedup_reference": summarize_project(study_metas["PRJEB12406"], runs_by_project["PRJEB12406"]),
        },
        "library_reuse_and_duplication_audit": reuse_audit,
        "replicate_audit": replicate_audit,
        "zenodo_and_github_references": zenodo_github,
        "assembly_and_wgd_safe_75_25_split": assembly_split,
        "aws_spot_pipeline_and_cost_model": aws_model,
        "astra_exp_b_statistical_contract": statistical_contract,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lk = assembly_split["partition_comparisons"]["LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25"]
    b0r = aws_model["execution_scopes"]["B0_res_1lib_resource_benchmark"]
    b0p = aws_model["execution_scopes"]["B0_rep_2pair_concordance_incremental_3runs"]
    b1 = aws_model["execution_scopes"]["B1_core_exp_b_wgs"]
    b2c = aws_model["execution_scopes"]["B2_core_wgs_plus_core_dnase_nuc_density"]
    print(f"Wrote {OUT_JSON} in {payload['total_audit_elapsed_sec']}s | peak RSS={runtime_audit['peak_rss_mb_measured']} MB | AST asserts={runtime_audit['ast_assert_count_measured']} | -O={runtime_audit['python_optimize_flag']}")
    print(
        f"WGD1 LOCKED manifest {assembly_split['locked_partition_manifest']['manifest_sha256'][:16]}...: "
        f"DEV={lk['dev']['pct_bp']}% bp ({lk['dev']['ies_count']:,} IES, {lk['dev']['n_components']} comps, N_eff_IES={lk['dev']['kish_neff_components_ies']}), "
        f"VAULT={lk['vault_final']['pct_bp']}% bp ({lk['vault_final']['ies_paralogy_clean']:,}/{lk['vault_final']['ies_count_raw']:,} paralogy-clean IES)"
    )
    for lbl, sc in [("B0-res (1 lib)", b0r), ("B0-rep (+3 runs)", b0p), ("B1 core WGS (8)", b1), ("B2 core WGS+DNase (16)", b2c)]:
        c6 = sc["instances"]["c6id.4xlarge"]
        c7 = sc["instances"]["c7gd.4xlarge"]
        print(
            f"  {lbl}: {sc['total_gb_dec']} GB | c6id.4xlarge base=${c6['spot_base_usd']:.2f} 2x=${c6['spot_2x_same_duration_usd']:.2f} 2x+retry=${c6['spot_2x_stress_with_retry_usd']:.2f} | "
            f"c7gd.4xlarge base=${c7['spot_base_usd']:.2f} 2x+retry=${c7['spot_2x_stress_with_retry_usd']:.2f}"
        )


if __name__ == "__main__":
    main()
