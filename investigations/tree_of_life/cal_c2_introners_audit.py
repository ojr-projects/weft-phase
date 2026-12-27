"""Calibration C2: Schema and empty-allele feasibility audit for `all_introners_2024.tar.gz`.

Strictly metadata/structure only — ZERO rotational or translational phase scoring.
Answers Ledger §2 C2: what species, families, exon-intron-exon structures, and validated empty alleles
are actually present inside Gozashti et al. (2025, PMID 40402243) `all_introners_2024.tar.gz`.
"""
from __future__ import annotations

import json
import re
import sys
import tarfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

ARCHIVE_PATH = Path("/home/oliver/data/weft_phase_ext/tol_stage0/introners/all_introners_2024.tar.gz")
OUT_JSON = REPO_ROOT / "results" / "tol_cal_c2_introners_audit.json"


def _peek_fasta_headers(text: str) -> dict[str, Any]:
    headers = []
    lengths = []
    cur_len = 0
    in_seq = False
    for line in text.splitlines():
        if line.startswith(">"):
            if in_seq:
                lengths.append(cur_len)
            headers.append(line[1:].strip())
            cur_len = 0
            in_seq = True
        elif in_seq:
            cur_len += len(line.strip())
    if in_seq:
        lengths.append(cur_len)
    return {
        "n_records": len(headers),
        "sample_headers": headers[:5],
        "min_len": min(lengths) if lengths else 0,
        "median_len": sorted(lengths)[len(lengths) // 2] if lengths else 0,
        "max_len": max(lengths) if lengths else 0,
    }


def _check_splice_and_case(text: str) -> dict[str, Any]:
    """Count lower/upper-case boundary structure (common exon=UPPER / intron=lower encoding)."""
    n_mixed_case = 0
    n_gt_ag = 0
    n_total = 0
    cur_parts: list[str] = []

    def _finish() -> None:
        nonlocal n_mixed_case, n_gt_ag, n_total
        if not cur_parts:
            return
        seq = "".join(cur_parts)
        n_total += 1
        has_up = any(c.isupper() for c in seq)
        has_lo = any(c.islower() for c in seq)
        if has_up and has_lo:
            n_mixed_case += 1
            m = re.search(r"[ACGTN]([acgtn]{2,})[ACGTN]", seq)
            if m and len(m.group(1)) >= 4:
                intr = m.group(1).lower()
                if intr.startswith("gt") and intr.endswith("ag"):
                    n_gt_ag += 1

    for line in text.splitlines():
        if line.startswith(">"):
            _finish()
            cur_parts = []
        else:
            s = line.strip()
            if s:
                cur_parts.append(s)
    _finish()
    return {
        "n_seqs": n_total,
        "n_mixed_case_exon_intron": n_mixed_case,
        "n_gt_ag_lowercase_intron": n_gt_ag,
    }


def main() -> int:
    tg.enforce_tol_locks(track="cal_c2_introners")
    so_sha = tg.check_frozen_corduroy_so()
    if not ARCHIVE_PATH.is_file():
        raise FileNotFoundError(f"Missing C2 archive: {ARCHIVE_PATH} (run stage1_fetch_refs.py first)")

    arch_sha = tg.sha256_file(ARCHIVE_PATH)
    ext_counts: Counter[str] = Counter()
    top_dirs: Counter[str] = Counter()
    species_like: Counter[str] = Counter()
    empty_allele_hits: list[str] = []
    sample_members: list[dict[str, Any]] = []
    n_files = 0
    total_seqs = 0
    total_mixed_case = 0
    total_gt_ag = 0
    n_fasta_files = 0
    seqs_per_file: list[int] = []
    sample_fasta_summaries: list[dict[str, Any]] = []
    sample_tsv_previews: list[dict[str, Any]] = []

    with tarfile.open(ARCHIVE_PATH, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            n_files += 1
            parts = member.name.split("/")
            top_dirs[parts[0] if len(parts) > 1 else "<root>"] += 1
            if len(parts) >= 2:
                species_like[parts[1]] += 1
            low = member.name.lower()
            ext = Path(member.name).suffix.lower() or "<none>"
            ext_counts[ext] += 1
            if any(k in low for k in ("empty", "preinsert", "ortho", "ancestor", "allele", "absent")):
                empty_allele_hits.append(member.name)
            if len(sample_members) < 25:
                sample_members.append({"name": member.name, "bytes": member.size})

            if ext in (".fa", ".fasta", ".fna", ".fas") and member.size <= 5_000_000:
                n_fasta_files += 1
                fh = tf.extractfile(member)
                if fh is not None:
                    txt = fh.read().decode("utf-8", errors="replace")
                    sc = _check_splice_and_case(txt)
                    total_seqs += sc["n_seqs"]
                    total_mixed_case += sc["n_mixed_case_exon_intron"]
                    total_gt_ag += sc["n_gt_ag_lowercase_intron"]
                    seqs_per_file.append(sc["n_seqs"])
                    if len(sample_fasta_summaries) < 6:
                        info = _peek_fasta_headers(txt)
                        info["file"] = member.name
                        info.update(sc)
                        sample_fasta_summaries.append(info)
            elif ext in (".tsv", ".csv", ".txt", ".bed", ".gff", ".gff3") and member.size <= 5_000_000:
                if len(sample_tsv_previews) < 5:
                    fh = tf.extractfile(member)
                    if fh is not None:
                        lines = fh.read().decode("utf-8", errors="replace").splitlines()[:5]
                        sample_tsv_previews.append({"file": member.name, "bytes": member.size, "head_5_lines": lines})

    seqs_per_file.sort()
    report = {
        "audit_version": "TOL_CAL_C2_INTRONERS_SCHEMA_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "archive_path": str(ARCHIVE_PATH),
        "archive_bytes": ARCHIVE_PATH.stat().st_size,
        "archive_sha256": arch_sha,
        "phase_calculations_run": False,
        "n_files_in_archive": n_files,
        "extension_counts": dict(sorted(ext_counts.items())),
        "top_dir_counts": dict(sorted(top_dirs.items())),
        "n_distinct_level2_entries": len(species_like),
        "top_20_level2_entries": dict(species_like.most_common(20)),
        "sample_members": sample_members,
        "fasta_summary": {
            "n_fasta_files_parsed": n_fasta_files,
            "total_sequences": total_seqs,
            "total_mixed_case_exon_intron": total_mixed_case,
            "total_gt_ag_lowercase_intron": total_gt_ag,
            "median_seqs_per_fasta": seqs_per_file[len(seqs_per_file) // 2] if seqs_per_file else 0,
            "max_seqs_per_fasta": seqs_per_file[-1] if seqs_per_file else 0,
            "n_fastas_ge_20_seqs": sum(1 for x in seqs_per_file if x >= 20),
            "sample_fasta_details": sample_fasta_summaries,
        },
        "sample_table_previews": sample_tsv_previews,
        "explicit_empty_allele_files_found": empty_allele_hits[:30],
        "n_explicit_empty_allele_files": len(empty_allele_hits),
        "ledger_c2_readiness_note": (
            "If n_explicit_empty_allele_files == 0, the archive provides occupied exon-intron-exon sequences "
            "and requires virtual splicing (with explicit proto-splice handling) or external orthologous "
            "empty-allele genomes per Ledger §2 C2."
        ),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"Wrote {OUT_JSON}: files={n_files}, fastas={n_fasta_files}, seqs={total_seqs}, "
        f"mixed_case={total_mixed_case}, gt_ag={total_gt_ag}, empty_allele_files={len(empty_allele_hits)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
