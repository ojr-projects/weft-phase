"""Fail-closed DEV-only split lock & pre-calling guard for Paramecium Exp B.

Zero AST `assert` statements so every guard remains active under `python3 -O`.
Enforces locked WGD1 75/25 partition (`526` DEV vs `171` VAULT_FINAL scaffolds).
"""
from __future__ import annotations

import contextlib
import gzip
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path
from typing import Any, Iterator, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_LOCK_PATH = REPO_ROOT / "splits" / "PARAMECIUM_EXPB_LOCK.json"
DEFAULT_SIZING_JSON_PATH = REPO_ROOT / "results" / "aws_plan_paramecium_sizing.json"
EXPECTED_ASSEMBLY_ACCESSION = "GCA_000165425.1"
EXPECTED_SPLIT_POLICY = "SINGLE_AXIS_75_DEV_25_VAULT_FINAL_NO_VAL_DEV"
EXPECTED_COMPONENT_LAYER = "wgd1_syntenic_rbh_ge50_min3_with_wgd23_hi80_mincut_74.75_75.25"
EXPECTED_MANIFEST_SHA256 = "4e21542c14bb40f77d2c356f313ee3ea600fc60a5576f5538c90c6ee9f93d1e0"
EXPECTED_MASKED_IES_LIST_SHA256 = "c5828e3334880484460b8d37cf53ee1cacf1628800d964339a3d20790e658e5b"
EXPECTED_DEV_COUNT, EXPECTED_VAULT_COUNT, EXPECTED_TOTAL_COUNT = 526, 171, 697
_IES_PTET_RE = re.compile(r"^IES[^.\s;]*\.PTET(?:\.51|51)\.1\.(\d+)\.\d+$")
_IES_SCAF_RE = re.compile(r"^IES[^.\s;]*[._]scaffold(?:51)?_(\d+)[._]\d+$")
_GFF_ID_RE = re.compile(r"(?:^|;)ID=([^;\s]+)")
_DEFAULT_IES_ID_HEADERS = frozenset({"id", "ies_id", "ies_name", "ies"})


def sha256_file(path: Path | str) -> str:
    """Compute streaming SHA256 hex digest of a file."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Expected file does not exist: {p}")
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def normalize_scaffold_name(scaffold: str) -> str:
    """Normalize `scaffold51_<N>(_with_IES)?` and `scaffold_<N>(_with_IES)?` -> `scaffold_<N>`."""
    if not isinstance(scaffold, str) or not scaffold.strip():
        raise ValueError(f"Scaffold must be a non-empty str, got {scaffold!r}")
    raw = scaffold.strip().removesuffix("_with_IES")
    return "scaffold_" + raw.removeprefix("scaffold51_") if raw.startswith("scaffold51_") else raw


def extract_scaffold_from_ies_id(value: str) -> str | None:
    """Extract canonical `scaffold_<N>` from a strict Paramecium IES ID or GFF3 `ID=` attr."""
    if not isinstance(value, str) or not value.strip():
        return None
    tok = value.strip()
    m_attr = _GFF_ID_RE.search(tok)
    tok = m_attr.group(1) if m_attr else tok
    for rx in (_IES_PTET_RE, _IES_SCAF_RE):
        m = rx.match(tok)
        if m:
            return f"scaffold_{int(m.group(1))}"
    return None


def compute_canonical_manifest_sha256(
    dev_scaffolds: Sequence[str], vault_final_scaffolds: Sequence[str], *,
    assembly_accession: str = EXPECTED_ASSEMBLY_ACCESSION, split_policy: str = EXPECTED_SPLIT_POLICY,
    component_layer: str = EXPECTED_COMPONENT_LAYER,
) -> str:
    """Recompute canonical SHA256 matching `aws_plan_paramecium_sizing.py`."""
    s2s = {**{s: "DEV" for s in dev_scaffolds}, **{s: "VAULT_FINAL" for s in vault_final_scaffolds}}
    obj = {"assembly_accession": assembly_accession, "split_policy": split_policy, "component_layer": component_layer, "scaffold_to_split": s2s}
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def _validate_scaffold_list(items: Any, label: str) -> list[str]:
    if not isinstance(items, list) or not items:
        raise RuntimeError(f"Lock field {label!r} must be a non-empty list.")
    seen: set[str] = set()
    for x in items:
        if not isinstance(x, str) or not x.strip() or x != x.strip() or x in seen:
            raise RuntimeError(f"Invalid or duplicate scaffold in {label!r}: {x!r}")
        seen.add(x)
    return list(items)


def load_paramecium_lock(lock_path: Path | str = DEFAULT_LOCK_PATH) -> dict[str, Any]:
    """Load and cryptographically validate `splits/PARAMECIUM_EXPB_LOCK.json`."""
    p = Path(lock_path)
    if not p.is_file():
        raise FileNotFoundError(f"Missing Paramecium Exp B lock file: {p}")
    data = json.loads(p.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("mode") != "DEV_ONLY" or data.get("vault_final_sealed") is not True:
        raise RuntimeError(f"Lock must be a DEV_ONLY sealed dict, got {data.get('mode') if isinstance(data, dict) else type(data).__name__!r}")
    for key, exp in (("assembly_accession", EXPECTED_ASSEMBLY_ACCESSION), ("split_policy", EXPECTED_SPLIT_POLICY), ("component_layer", EXPECTED_COMPONENT_LAYER), ("masked_ies_list_sha256", EXPECTED_MASKED_IES_LIST_SHA256)):
        if data.get(key) != exp:
            raise RuntimeError(f"Lock {key} mismatch: expected {exp!r}, got {data.get(key)!r}")
    dev_list, vault_list = _validate_scaffold_list(data.get("dev_scaffolds"), "dev_scaffolds"), _validate_scaffold_list(data.get("vault_final_scaffolds"), "vault_final_scaffolds")
    dev_set, vault_set = frozenset(dev_list), frozenset(vault_list)
    if (dev_set & vault_set) or len(dev_set) != EXPECTED_DEV_COUNT or len(vault_set) != EXPECTED_VAULT_COUNT or len(dev_set | vault_set) != EXPECTED_TOTAL_COUNT:
        raise RuntimeError(f"Lock partition invalid: DEV={len(dev_set)}, VAULT={len(vault_set)}, overlap={len(dev_set & vault_set)}")
    recomputed = compute_canonical_manifest_sha256(dev_list, vault_list)
    if data.get("manifest_sha256") != recomputed or recomputed != EXPECTED_MANIFEST_SHA256:
        raise RuntimeError(f"Lock manifest_sha256 mismatch: recorded={data.get('manifest_sha256')!r}, recomputed={recomputed!r}")
    return {**data, "dev_scaffold_set": dev_set, "vault_final_scaffold_set": vault_set, "lock_path": str(p)}


def _get_lock_sets(lock: Mapping[str, Any]) -> tuple[frozenset[str], frozenset[str]]:
    if not isinstance(lock, Mapping):
        raise RuntimeError(f"lock must be a mapping, got {type(lock).__name__}")
    if lock.get("mode") != "DEV_ONLY" or lock.get("vault_final_sealed") is not True:
        raise PermissionError("LOCK VIOLATION: lock object is not sealed in DEV_ONLY mode.")
    dev_set = lock.get("dev_scaffold_set") if isinstance(lock.get("dev_scaffold_set"), frozenset) else frozenset(lock.get("dev_scaffolds", ()))
    vault_set = lock.get("vault_final_scaffold_set") if isinstance(lock.get("vault_final_scaffold_set"), frozenset) else frozenset(lock.get("vault_final_scaffolds", ()))
    if len(dev_set) != EXPECTED_DEV_COUNT or len(vault_set) != EXPECTED_VAULT_COUNT or (dev_set & vault_set):
        raise RuntimeError("Invalid or incomplete lock scaffold sets.")
    return dev_set, vault_set


def is_dev_scaffold(scaffold: str, lock: Mapping[str, Any]) -> bool:
    """Return True iff `scaffold` normalizes to a locked DEV scaffold (fail-closed False)."""
    dev_set, vault_set = _get_lock_sets(lock)
    canon = normalize_scaffold_name(scaffold)
    return canon not in vault_set and canon in dev_set


def assert_dev_scaffold_only(scaffold: str, lock: Mapping[str, Any]) -> str:
    """Fail-closed guard raising PermissionError for any VAULT_FINAL or unknown scaffold."""
    dev_set, vault_set = _get_lock_sets(lock)
    canon = normalize_scaffold_name(scaffold)
    if canon in vault_set:
        raise PermissionError(f"SEAL BREACH BLOCKED: {scaffold!r} (canonical {canon!r}) is VAULT_FINAL.")
    if canon not in dev_set:
        raise PermissionError(f"UNREGISTERED SCAFFOLD BLOCKED: {scaffold!r} (canonical {canon!r}) not in DEV.")
    return canon


def _open_text_maybe_gz(path: Path) -> Any:
    with path.open("rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, mode="rt", encoding="utf-8") if is_gz else path.open("r", encoding="utf-8")


@contextlib.contextmanager
def _atomic_text_writer(dst: Path) -> Iterator[Any]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".tmp")
    opener = (lambda p: gzip.open(p, mode="wt", encoding="utf-8")) if dst.name.endswith(".gz") else (lambda p: p.open("w", encoding="utf-8"))
    try:
        with opener(tmp) as fh:
            yield fh
        os.replace(tmp, dst)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise


def filter_gff3_to_dev_only(
    src_gff3: Path | str, dst_gff3: Path | str, lock: Mapping[str, Any], *, keep_comments: bool = True,
) -> dict[str, Any]:
    """Line-1 parser guard dropping ALL VAULT_FINAL GFF3 records before MIRET/MILORD."""
    dev_set, vault_set = _get_lock_sets(lock)
    src_p, dst_p = Path(src_gff3), Path(dst_gff3)
    if not src_p.is_file():
        raise FileNotFoundError(f"Source GFF3 does not exist: {src_p}")
    dev_records = vault_dropped = other_dropped = 0
    with _open_text_maybe_gz(src_p) as fin, _atomic_text_writer(dst_p) as fout:
        for raw in fin:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##FASTA"):
                raise ValueError("GFF3 ##FASTA section unsupported; provide coordinate-only GFF3.")
            if line.startswith("#"):
                if line.startswith("##sequence-region") and len(line.split()) >= 2 and normalize_scaffold_name(line.split()[1]) not in dev_set:
                    continue
                if keep_comments:
                    fout.write(line + "\n")
                continue
            cols = line.split("\t")
            if len(cols) < 9 or not cols[0].strip():
                other_dropped += 1
                continue
            canon = normalize_scaffold_name(cols[0])
            if canon in vault_set:
                vault_dropped += 1
                continue
            if canon not in dev_set:
                other_dropped += 1
                continue
            attr_scaf = extract_scaffold_from_ies_id(cols[8])
            if attr_scaf is not None and attr_scaf in vault_set:
                raise PermissionError(f"SEAL BREACH BLOCKED: GFF3 attr on {cols[0]!r} references {attr_scaf!r}.")
            fout.write(line + "\n")
            dev_records += 1
    return {
        "src_gff3": str(src_p), "dst_gff3": str(dst_p), "dev_records": dev_records,
        "vault_dropped": vault_dropped, "other_dropped": other_dropped, "dst_sha256": sha256_file(dst_p),
    }


def write_dev_bed_from_fasta_index(
    fai_path: Path | str, dst_bed: Path | str, lock: Mapping[str, Any], *, require_all_dev_scaffolds: bool = False,
) -> dict[str, Any]:
    """Emit 0-based BED of ONLY locked DEV scaffolds from `.fa.fai` for `samtools view -L`."""
    dev_set, vault_set = _get_lock_sets(lock)
    fai_p, bed_p = Path(fai_path), Path(dst_bed)
    if not fai_p.is_file():
        raise FileNotFoundError(f"FASTA index (.fai) does not exist: {fai_p}")
    rows: list[tuple[str, int]] = []
    seen_dev: set[str] = set()
    vault_skipped = other_skipped = 0
    with fai_p.open("r", encoding="utf-8") as fin:
        for lineno, raw in enumerate(fin, start=1):
            line = raw.strip()
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 2 or not cols[1].isdigit() or int(cols[1]) <= 0:
                raise ValueError(f"Malformed .fai line {lineno}: {line!r}")
            contig, length = cols[0], int(cols[1])
            canon = normalize_scaffold_name(contig)
            if canon in vault_set:
                vault_skipped += 1
            elif canon not in dev_set:
                other_skipped += 1
            else:
                seen_dev.add(canon)
                rows.append((contig, length))
    if require_all_dev_scaffolds and len(seen_dev) != EXPECTED_DEV_COUNT:
        raise RuntimeError(f"Incomplete DEV .fai coverage: {len(seen_dev)}/{EXPECTED_DEV_COUNT}.")
    with _atomic_text_writer(bed_p) as fout:
        for contig, length in rows:
            assert_dev_scaffold_only(contig, lock)
            fout.write(f"{contig}\t0\t{length}\n")
    with bed_p.open("r", encoding="utf-8") as fin:
        for line in fin:
            if line.strip():
                assert_dev_scaffold_only(line.split("\t")[0], lock)
    return {
        "fai_path": str(fai_p), "dst_bed": str(bed_p), "dev_scaffolds_written": len(rows),
        "dev_bp_written": sum(n for _, n in rows), "vault_skipped": vault_skipped,
        "other_skipped": other_skipped, "dst_sha256": sha256_file(bed_p),
    }


def verify_table_dev_only(
    tsv_path: Path | str, scaffold_col: str | int, lock: Mapping[str, Any], *,
    ies_id_col: str | int | None = None, delimiter: str = "\t", has_header: bool | None = None, comment_prefix: str = "#",
) -> dict[str, Any]:
    """Scan plain or `.gz` MIRET/MILORD/depth table; raise PermissionError on any VAULT_FINAL hit."""
    _get_lock_sets(lock)
    p = Path(tsv_path)
    if not p.is_file():
        raise FileNotFoundError(f"Table file does not exist: {p}")
    if isinstance(scaffold_col, bool) or not isinstance(scaffold_col, (str, int)):
        raise ValueError(f"scaffold_col must be str or int, got {scaffold_col!r}")
    use_header = isinstance(scaffold_col, str) if has_header is None else bool(has_header)
    scaf_idx: int | None = scaffold_col if isinstance(scaffold_col, int) else None
    ies_idx: int | None = ies_id_col if isinstance(ies_id_col, int) and not isinstance(ies_id_col, bool) else None
    rows_checked, seen_dev, header_parsed = 0, set(), not use_header
    with _open_text_maybe_gz(p) as fin:
        for lineno, raw in enumerate(fin, start=1):
            line = raw.rstrip("\r\n")
            if not line or (comment_prefix and line.startswith(comment_prefix)):
                continue
            cols = line.split(delimiter)
            if not header_parsed:
                header_parsed, hdr = True, {name.strip(): i for i, name in enumerate(cols)}
                if isinstance(scaffold_col, str):
                    if scaffold_col not in hdr:
                        raise ValueError(f"Column {scaffold_col!r} missing from header of {p}: {cols}")
                    scaf_idx = hdr[scaffold_col]
                if isinstance(ies_id_col, str):
                    if ies_id_col not in hdr:
                        raise ValueError(f"IES column {ies_id_col!r} missing from header of {p}: {cols}")
                    ies_idx = hdr[ies_id_col]
                elif ies_id_col is None:
                    ies_idx = next((i for i, n in enumerate(cols) if n.strip().lower() in _DEFAULT_IES_ID_HEADERS and i != scaf_idx), None)
                continue
            if scaf_idx is None or not (0 <= scaf_idx < len(cols)):
                raise ValueError(f"Row {lineno} in {p} missing scaffold column index {scaf_idx}.")
            raw_val = cols[scaf_idx].strip()
            inferred = extract_scaffold_from_ies_id(raw_val)
            seen_dev.add(assert_dev_scaffold_only(inferred if inferred is not None else raw_val, lock))
            if ies_idx is not None and 0 <= ies_idx < len(cols):
                ies_scaf = extract_scaffold_from_ies_id(cols[ies_idx])
                if ies_scaf is not None:
                    assert_dev_scaffold_only(ies_scaf, lock)
            rows_checked += 1
    if use_header and not header_parsed:
        raise ValueError(f"Table {p} is empty or missing expected header row.")
    return {"tsv_path": str(p), "rows_checked": rows_checked, "unique_dev_scaffolds": len(seen_dev), "vault_rows_found": 0, "verified_dev_only": True}


def verify_zero_vault_in_bam_header_or_reads(
    bam_path: Path | str, lock: Mapping[str, Any], *, samtools_bin: str = "samtools", require_zero_vault_in_header: bool = False,
) -> dict[str, Any]:
    """Verify via `samtools idxstats` that a BAM has 0 alignments on all VAULT_FINAL scaffolds."""
    dev_set, vault_set = _get_lock_sets(lock)
    bam_p = Path(bam_path)
    if not bam_p.is_file():
        raise FileNotFoundError(f"BAM file does not exist: {bam_p}")
    proc = subprocess.run([samtools_bin, "idxstats", str(bam_p)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"samtools idxstats failed (rc={proc.returncode}): {proc.stderr.strip()}")
    dev_contigs = vault_contigs = dev_mapped = dev_unmapped = unplaced = lines_seen = 0
    for raw in proc.stdout.splitlines():
        if not raw.strip():
            continue
        cols = raw.strip().split("\t")
        if len(cols) != 4:
            raise RuntimeError(f"Unexpected samtools idxstats line: {raw!r}")
        contig, mapped, unmapped = cols[0], int(cols[2]), int(cols[3])
        lines_seen += 1
        if contig == "*":
            if mapped != 0:
                raise RuntimeError(f"Unexpected mapped count on '*' row: {mapped}")
            unplaced = unmapped
            continue
        canon = normalize_scaffold_name(contig)
        if canon in vault_set:
            vault_contigs += 1
            if require_zero_vault_in_header:
                raise PermissionError(f"SEAL BREACH BLOCKED: VAULT_FINAL contig {contig!r} in BAM header.")
            if mapped > 0 or unmapped > 0:
                raise PermissionError(f"SEAL BREACH BLOCKED: BAM {bam_p} has {mapped}/{unmapped} reads on VAULT_FINAL {contig!r}.")
        elif canon in dev_set:
            dev_contigs, dev_mapped, dev_unmapped = dev_contigs + 1, dev_mapped + mapped, dev_unmapped + unmapped
        else:
            raise PermissionError(f"UNREGISTERED CONTIG BLOCKED: BAM {bam_p} has unknown contig {contig!r}.")
    if lines_seen == 0:
        raise RuntimeError(f"samtools idxstats returned empty output for {bam_p}")
    return {
        "bam_path": str(bam_p), "dev_contigs_seen": dev_contigs, "vault_contigs_in_header": vault_contigs,
        "dev_mapped_reads": dev_mapped, "dev_unmapped_placed_reads": dev_unmapped, "vault_mapped_reads": 0,
        "vault_unmapped_placed_reads": 0, "unplaced_reads": unplaced,
        "require_zero_vault_in_header": require_zero_vault_in_header, "verified_zero_vault_reads": True,
    }


def generate_paramecium_lock_file(
    sizing_json_path: Path | str = DEFAULT_SIZING_JSON_PATH, lock_out_path: Path | str = DEFAULT_LOCK_PATH,
) -> dict[str, Any]:
    """Deterministically generate and validate `splits/PARAMECIUM_EXPB_LOCK.json` from sizing JSON."""
    src_p, out_p = Path(sizing_json_path), Path(lock_out_path)
    sizing = json.loads(src_p.read_text(encoding="utf-8"))
    asm = sizing["assembly_and_wgd_safe_75_25_split"]
    lk, man = asm["partition_comparisons"]["LOCKED_wgd1_rbh_ge50_syn3_mincut_75_25"], asm["locked_partition_manifest"]
    s2s: dict[str, str] = man["scaffold_to_split"]
    dev_scaffolds, vault_scaffolds = sorted(s for s, v in s2s.items() if v == "DEV"), sorted(s for s, v in s2s.items() if v == "VAULT_FINAL")
    if (set(dev_scaffolds) & set(vault_scaffolds)) or (len(dev_scaffolds) + len(vault_scaffolds) != len(s2s)):
        raise RuntimeError("Invalid DEV/VAULT_FINAL partition in source sizing JSON.")
    recomputed = compute_canonical_manifest_sha256(dev_scaffolds, vault_scaffolds)
    if recomputed != man["manifest_sha256"] or recomputed != EXPECTED_MANIFEST_SHA256:
        raise RuntimeError(f"Canonical manifest_sha256 mismatch: {recomputed}")
    d_lk, v_lk, rt = lk["dev"], lk["vault_final"], sizing["runtime_execution_audit"]
    payload: dict[str, Any] = {
        "lock_schema_version": "PARAMECIUM_EXPB_LOCK_v1", "track": "paramecium_exp_b", "mode": "DEV_ONLY",
        "val_dev_sealed": True, "vault_final_sealed": True, "assembly_accession": asm["assembly_accession"],
        "assembly_name": asm["assembly_name"], "split_policy": EXPECTED_SPLIT_POLICY,
        "component_layer": EXPECTED_COMPONENT_LAYER, "manifest_sha256": recomputed,
        "masked_ies_list_sha256": v_lk["masked_ies_list_sha256"],
        "counts": {
            "n_scaffolds_total": len(dev_scaffolds) + len(vault_scaffolds), "n_dev_scaffolds": len(dev_scaffolds),
            "n_vault_final_scaffolds": len(vault_scaffolds), "overlap_scaffolds": 0, "dev_bp": d_lk["bp"],
            "vault_final_bp": v_lk["bp"], "total_bp": asm["total_bp"], "dev_pct_bp": d_lk["pct_bp"],
            "vault_final_pct_bp": v_lk["pct_bp"], "dev_ies_count": d_lk["ies_count"],
            "vault_final_ies_count_raw": v_lk["ies_count_raw"],
            "vault_final_ies_masked_paralogy": v_lk["ies_masked_cross_partition_paralogy"],
            "vault_final_ies_paralogy_clean": v_lk["ies_paralogy_clean"], "total_ies_count": asm["canonical_ies_verified_count"],
            "dev_wgd1_components": d_lk["n_components"], "vault_final_wgd1_components": v_lk["n_components"],
            "dev_long_isolated_ies": d_lk["long_isolated_ies_count"],
            "vault_final_long_isolated_ies_paralogy_clean": v_lk["long_isolated_ies_paralogy_clean"],
        },
        "provenance": {
            "source_json": "results/aws_plan_paramecium_sizing.json", "source_json_sha256": sha256_file(src_p),
            "source_schema_version": sizing["schema_version"], "source_script": rt["script_path"],
            "source_script_sha256": rt["script_sha256"],
        },
        "dev_scaffolds": dev_scaffolds, "vault_final_scaffolds": vault_scaffolds,
    }
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return load_paramecium_lock(out_p)


if __name__ == "__main__":
    locked = generate_paramecium_lock_file()
    print(f"Generated {locked['lock_path']} | DEV={len(locked['dev_scaffolds'])} | VAULT={len(locked['vault_final_scaffolds'])} | sha={locked['manifest_sha256']}")
