"""Stage-0 Metadata, Lock-Integrity, Local-Cache & Public-API Provenance Probe for Exp T-TSS.

Strictly Stage-0 metadata only:
- Verifies SHA256s of repository split/lock files, frozen Corduroy ``.so``, and read-only
  ``pos_lab`` modules (plus LOC & 0-AST-assert verification).
- Inspects local disk usage (``df`` / ``statvfs``) and directory metadata (``os.stat`` ONLY;
  ZERO ``open()`` calls on held-out ``VAL_DEV``/``VAULT_FINAL`` payload files).
- Queries live public metadata APIs (GEO SOFT quick headers, ENA Portal filereport TSVs,
  Zenodo REST record API) for the 12 Exp T-TSS anchor accessions with polite backoff
  (``<= 2 req/s``) and ZERO biological payload downloads.
- Deterministically writes ``results/t_tss_stage0_provenance_probe.json``.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import ast
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import sys
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUT_PATH = REPO_ROOT / "results" / "t_tss_stage0_provenance_probe.json"
USER_AGENT = "weft-phase-t-tss-stage0-probe/1.0 (metadata-only; polite-backoff)"
REQUEST_DELAY_SEC = 0.55

EXPECTED_PINNED_SHA256S: dict[str, str] = {
    "splits/human_chrom_splits.tsv": "ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338",
    "splits/mouse_chrom_splits.tsv": "f6c3778967478020582f89b8be4047d74d55cdb88af9cf3ec939fd716cab1bad",
    "splits/yeast_chrom_splits.tsv": "cfe12e12f8dea2c97e231829af65a233a0abd662e351ed43f32fd48a6ad7f3ab",
    "rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so": (
        "68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1"
    ),
}

LOCK_FILES_TO_HASH: tuple[str, ...] = (
    "investigations/tree_of_life/TOL_STAGE0_LOCK.json",
    "splits/CORDUROY_DEV_LOCK.json",
    "splits/AUDIT3_LOCK.json",
    "splits/EXP_A_ORDER4_EXECUTION_LOCK.json",
    "splits/human_chrom_splits.tsv",
    "splits/mouse_chrom_splits.tsv",
    "splits/yeast_chrom_splits.tsv",
    "rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so",
)

SEALED_DIR_TOKENS: tuple[str, ...] = (
    "val_dev",
    "valdev",
    "vault_final",
    "vault_cache",
    "vault",
)

ANCHOR_TARGETS: tuple[dict[str, str], ...] = (
    {"accession": "GSE21960", "kind": "geo_gse", "role": "12 budding yeasts MNase (Tsankov 2010)"},
    {"accession": "PRJNA510689", "kind": "ena_project", "role": "10 budding + 2 fission yeasts CAGE (Lu & Lin 2019 / YeasTSS)"},
    {"accession": "GSE46975", "kind": "geo_gse", "role": "S. pombe H4S47C chemical dyads (Moyle-Heyrman 2013)"},
    {"accession": "GSE110976", "kind": "geo_gse", "role": "S. pombe CAGE (Thodberg 2019)"},
    {"accession": "PRJNA1048844", "kind": "ena_project", "role": "Tetrahymena thermophila Cap-seq + MAC MNase"},
    {"accession": "14048241", "kind": "zenodo", "role": "Tetrahymena thermophila associated Zenodo archive (14048241)"},
    {"accession": "GSE233927", "kind": "geo_gse", "role": "Chlamydomonas & Arabidopsis csRNA / 5'-GRO"},
    {"accession": "GSM1666100", "kind": "geo_gsm", "role": "Chlamydomonas reinhardtii MNase-seq"},
    {"accession": "GSE89335", "kind": "geo_gse", "role": "Drosophila melanogaster RAMPAGE"},
    {"accession": "GSE60453", "kind": "geo_gse", "role": "Human K562/GM12878 GRO-cap"},
    {"accession": "GSE82127", "kind": "geo_gse", "role": "Mouse ESC H4S47C chemical + same-cell MNase (Voong 2016)"},
    {"accession": "GSE296340", "kind": "geo_gse", "role": "Human HeLa S3 H4S47C chemical dyads (interphase/metaphase)"},
)

ENA_FIELDS = (
    "run_accession,experiment_accession,sample_accession,study_accession,"
    "secondary_study_accession,scientific_name,tax_id,library_strategy,"
    "library_layout,instrument_model,read_count,base_count,fastq_bytes,"
    "submitted_bytes,experiment_title,sample_title"
)


def sha256_file(path: Path) -> str:
    """Stream-hash a file without loading it wholly into RAM."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing file: {path}")
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_repository_locks(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Verify SHA256 hashes, seal flags, and read-only pos_lab integrity."""
    file_records: dict[str, Any] = {}
    all_pinned_ok = True
    for rel in LOCK_FILES_TO_HASH:
        p = repo_root / rel
        if not p.is_file():
            file_records[rel] = {"exists": False, "sha256": None, "pinned_match": False}
            if rel in EXPECTED_PINNED_SHA256S:
                all_pinned_ok = False
            continue
        digest = sha256_file(p)
        expected = EXPECTED_PINNED_SHA256S.get(rel)
        matched = None if expected is None else (digest == expected)
        if matched is False:
            all_pinned_ok = False
        file_records[rel] = {
            "exists": True,
            "size_bytes": p.stat().st_size,
            "sha256": digest,
            "expected_sha256": expected,
            "pinned_match": matched,
        }

    corduroy_lock = json.loads((repo_root / "splits" / "CORDUROY_DEV_LOCK.json").read_text(encoding="utf-8"))
    tol_lock = json.loads(
        (repo_root / "investigations" / "tree_of_life" / "TOL_STAGE0_LOCK.json").read_text(encoding="utf-8")
    )
    seals_intact = (
        corduroy_lock.get("mode") == "DEV_ONLY"
        and corduroy_lock.get("val_dev_sealed") is True
        and corduroy_lock.get("vault_final_sealed") is True
        and tol_lock.get("mode") == "STAGE0_METADATA_AND_DEV_ONLY"
        and all(
            cfg.get("val_dev_sealed") is True and cfg.get("vault_final_sealed") is True
            for cfg in tol_lock.get("tracks", {}).values()
        )
    )

    pos_lab_dir = repo_root / "investigations" / "tree_of_life" / "pos_lab"
    pos_lab_audit: dict[str, Any] = {}
    for py_path in sorted(pos_lab_dir.glob("*.py")):
        src = py_path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(py_path))
        n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
        pos_lab_audit[py_path.name] = {
            "loc": len(src.splitlines()),
            "ast_assert_count": n_assert,
            "size_bytes": py_path.stat().st_size,
            "sha256": sha256_file(py_path),
        }

    return {
        "files": file_records,
        "all_pinned_sha256s_match": all_pinned_ok,
        "seals_intact": seals_intact,
        "corduroy_lock_summary": {
            "lock_version": corduroy_lock.get("lock_version"),
            "mode": corduroy_lock.get("mode"),
            "val_dev_sealed": corduroy_lock.get("val_dev_sealed"),
            "vault_final_sealed": corduroy_lock.get("vault_final_sealed"),
        },
        "tol_lock_summary": {
            "lock_version": tol_lock.get("lock_version"),
            "mode": tol_lock.get("mode"),
            "tracks": {
                k: {
                    "status": v.get("status"),
                    "val_dev_sealed": v.get("val_dev_sealed"),
                    "vault_final_sealed": v.get("vault_final_sealed"),
                }
                for k, v in sorted(tol_lock.get("tracks", {}).items())
            },
        },
        "pos_lab_readonly_snapshot": pos_lab_audit,
    }


def _stat_tree_metadata(root: Path) -> tuple[int, int]:
    """Sum file count and byte size using os.scandir/lstat ONLY (zero file opens)."""
    total_bytes = 0
    total_files = 0
    stack: list[Path] = [root]
    while stack:
        cur = stack.pop()
        try:
            with os.scandir(cur) as it:
                for entry in it:
                    try:
                        if entry.is_symlink():
                            continue
                        if entry.is_dir(follow_symlinks=False):
                            stack.append(Path(entry.path))
                        elif entry.is_file(follow_symlinks=False):
                            st = entry.stat(follow_symlinks=False)
                            total_bytes += int(st.st_size)
                            total_files += 1
                    except OSError:
                        continue
        except OSError:
            continue
    return total_files, total_bytes


def _inspect_cache_dir(root: Path) -> dict[str, Any]:
    """Inspect top-level directory metadata without reading any file contents."""
    if not root.exists():
        return {"path": str(root), "exists": False, "entries": []}
    entries: list[dict[str, Any]] = []
    grand_bytes = 0
    grand_files = 0
    for child in sorted(root.iterdir(), key=lambda p: p.name):
        low = child.name.lower()
        is_sealed_hint = any(tok in low for tok in SEALED_DIR_TOKENS)
        if child.is_symlink():
            target = os.readlink(child)
            entries.append(
                {
                    "name": child.name,
                    "type": "symlink",
                    "symlink_target": target,
                    "target_exists": child.exists(),
                    "sealed_hint": is_sealed_hint,
                    "access_policy": "METADATA_ONLY_NEVER_READ" if is_sealed_hint else "SYMLINK_METADATA",
                }
            )
        elif child.is_dir():
            n_files, n_bytes = _stat_tree_metadata(child)
            grand_bytes += n_bytes
            grand_files += n_files
            entries.append(
                {
                    "name": child.name,
                    "type": "dir",
                    "n_files": n_files,
                    "size_bytes": n_bytes,
                    "size_gb_dec": round(n_bytes / 1e9, 4),
                    "sealed_hint": is_sealed_hint,
                    "access_policy": "METADATA_ONLY_NEVER_READ" if is_sealed_hint else "METADATA_ONLY",
                }
            )
        elif child.is_file():
            st = child.lstat()
            grand_bytes += int(st.st_size)
            grand_files += 1
            entries.append(
                {
                    "name": child.name,
                    "type": "file",
                    "size_bytes": int(st.st_size),
                    "size_gb_dec": round(int(st.st_size) / 1e9, 4),
                    "sealed_hint": is_sealed_hint,
                    "access_policy": "METADATA_ONLY_NEVER_READ" if is_sealed_hint else "METADATA_ONLY",
                }
            )
    return {
        "path": str(root),
        "exists": True,
        "total_non_symlink_files": grand_files,
        "total_non_symlink_bytes": grand_bytes,
        "total_non_symlink_gb_dec": round(grand_bytes / 1e9, 4),
        "entries": entries,
    }


def inspect_local_disk_and_caches(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Collect root filesystem usage and cache directory metadata (zero payload reads)."""
    du = shutil.disk_usage("/")
    return {
        "root_fs_usage": {
            "mount": "/",
            "total_bytes": int(du.total),
            "used_bytes": int(du.used),
            "free_bytes": int(du.free),
            "total_gib": round(du.total / (1024**3), 2),
            "used_gib": round(du.used / (1024**3), 2),
            "free_gib": round(du.free / (1024**3), 2),
            "used_pct": round(100.0 * du.used / max(du.total, 1), 2),
            "wsl_vhdx_caveat": (
                "WSL2 ext4.vhdx df free space is virtual; per DEV_INSIGHTS.md §5.1, "
                "run `sudo fstrim -v /` after multi-GB deletions and keep active scratch <= 15 GB."
            ),
        },
        "caches": {
            "weft_phase_ext": _inspect_cache_dir(Path("/home/oliver/data/weft_phase_ext")),
            "weft_shared": _inspect_cache_dir(Path("/home/oliver/data/weft_shared")),
            "weft_v1_data": _inspect_cache_dir(Path("/home/oliver/code/WEFT/data")),
            "repo_data": _inspect_cache_dir(repo_root / "data"),
        },
    }


class PoliteHttpClient:
    """Rate-limited metadata-only HTTP client with exponential backoff."""

    def __init__(self, delay_sec: float = REQUEST_DELAY_SEC, timeout_sec: float = 30.0) -> None:
        self.delay_sec = float(delay_sec)
        self.timeout_sec = float(timeout_sec)
        self._last_req = 0.0
        self.requests_made = 0
        self.bytes_downloaded = 0

    def get_text(self, url: str, max_retries: int = 3) -> tuple[int, str]:
        """Fetch a small metadata response as UTF-8 text."""
        wait = self.delay_sec - (time.monotonic() - self._last_req)
        if wait > 0.0:
            time.sleep(wait)
        last_err: Exception | None = None
        for attempt in range(max_retries):
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            self._last_req = time.monotonic()
            try:
                with urllib.request.urlopen(req, timeout=self.timeout_sec) as resp:
                    raw = resp.read()
                    self.requests_made += 1
                    self.bytes_downloaded += len(raw)
                    return int(resp.status), raw.decode("utf-8", errors="replace")
            except urllib.error.HTTPError as exc:
                last_err = exc
                if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < max_retries:
                    time.sleep(1.5 * (2**attempt))
                    continue
                return int(exc.code), f"HTTP_ERROR {exc.code}: {exc.reason}"
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                last_err = exc
                if attempt + 1 < max_retries:
                    time.sleep(1.5 * (2**attempt))
                    continue
                raise RuntimeError(f"Network error fetching {url}: {exc}") from exc
        raise RuntimeError(f"Exhausted retries fetching {url}: {last_err}")


def _parse_geo_soft(text: str, prefix: str) -> dict[str, Any]:
    """Parse GEO SOFT quick header lines for !Series_ or !Sample_ keys."""
    fields: dict[str, list[str]] = {}
    for line in text.splitlines():
        if line.startswith(prefix) and " = " in line:
            k, v = line[len(prefix) :].split(" = ", 1)
            fields.setdefault(k.strip(), []).append(v.strip())
    relations = fields.get("relation", [])
    bioprojects = sorted({m.group(0) for r in relations for m in re.finditer(r"PRJ[EDN][A-Z]\d+", r)})
    sra_accs = sorted({m.group(0) for r in relations for m in re.finditer(r"[SED]R[PX]\d+", r)})
    supp_files = fields.get("supplementary_file", [])
    supp_names = [u.rsplit("/", 1)[-1] for u in supp_files]
    return {
        "title": " | ".join(fields.get("title", [])),
        "status": " | ".join(fields.get("status", [])),
        "submission_date": (fields.get("submission_date") or [None])[0],
        "last_update_date": (fields.get("last_update_date") or [None])[0],
        "pubmed_ids": fields.get("pubmed_id", []),
        "type": fields.get("type", []),
        "organisms": sorted(set(fields.get("sample_organism", []) + fields.get("organism_ch1", []))),
        "sample_ids": fields.get("sample_id", []),
        "n_samples": len(fields.get("sample_id", [])) if prefix == "!Series_" else 1,
        "parent_series": fields.get("series_id", []),
        "linked_bioprojects": bioprojects,
        "linked_sra": sra_accs,
        "n_supplementary_files": len(supp_files),
        "supplementary_filenames": supp_names,
        "supplementary_urls": supp_files,
    }


def _sum_semicolon_bytes(raw: str) -> tuple[int, int]:
    """Sum semicolon-separated ENA byte fields; return (total_bytes, n_parts)."""
    if not raw or not raw.strip():
        return 0, 0
    vals = [int(tok) for tok in raw.split(";") if tok.strip().isdigit()]
    return sum(vals), len(vals)


def query_ena_filereport(client: PoliteHttpClient, accession: str) -> dict[str, Any]:
    """Query ENA Portal filereport TSV for a BioProject/Study/Experiment accession."""
    params = urllib.parse.urlencode({"accession": accession, "result": "read_run", "fields": ENA_FIELDS, "format": "tsv"})
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?{params}"
    status, text = client.get_text(url)
    if status != 200 or not text.strip():
        return {"query_accession": accession, "url": url, "http_status": status, "ok": False, "n_runs": 0}
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    if not rows:
        return {"query_accession": accession, "url": url, "http_status": status, "ok": True, "n_runs": 0}

    layouts: Counter[str] = Counter()
    strategies: Counter[str] = Counter()
    species: Counter[str] = Counter()
    instruments: Counter[str] = Counter()
    fastq_totals: list[int] = []
    sub_totals: list[int] = []
    eff_totals: list[int] = []
    total_reads = 0
    total_bases = 0
    runs_missing_fastq = 0

    for row in rows:
        layouts[row.get("library_layout", "") or "UNKNOWN"] += 1
        strategies[row.get("library_strategy", "") or "UNKNOWN"] += 1
        species[row.get("scientific_name", "") or "UNKNOWN"] += 1
        instruments[row.get("instrument_model", "") or "UNKNOWN"] += 1
        rc = row.get("read_count", "")
        bc = row.get("base_count", "")
        if rc.isdigit():
            total_reads += int(rc)
        if bc.isdigit():
            total_bases += int(bc)
        fb, _ = _sum_semicolon_bytes(row.get("fastq_bytes", ""))
        sb, _ = _sum_semicolon_bytes(row.get("submitted_bytes", ""))
        if fb == 0:
            runs_missing_fastq += 1
        fastq_totals.append(fb)
        sub_totals.append(sb)
        eff_totals.append(fb if fb > 0 else sb)

    sum_fb = sum(fastq_totals)
    sum_sb = sum(sub_totals)
    sum_eff = sum(eff_totals)
    nonzero_eff = [x for x in eff_totals if x > 0]
    return {
        "query_accession": accession,
        "url": url,
        "http_status": status,
        "ok": True,
        "n_runs": len(rows),
        "n_distinct_experiments": len({r.get("experiment_accession", "") for r in rows if r.get("experiment_accession")}),
        "n_distinct_samples": len({r.get("sample_accession", "") for r in rows if r.get("sample_accession")}),
        "layout_counts": dict(sorted(layouts.items())),
        "strategy_counts": dict(sorted(strategies.items())),
        "species_counts": dict(sorted(species.items())),
        "instrument_counts": dict(sorted(instruments.items())),
        "total_reads": total_reads,
        "total_bases": total_bases,
        "total_fastq_bytes": sum_fb,
        "total_fastq_gb_dec": round(sum_fb / 1e9, 4),
        "total_submitted_bytes": sum_sb,
        "total_submitted_gb_dec": round(sum_sb / 1e9, 4),
        "total_effective_bytes": sum_eff,
        "total_effective_gb_dec": round(sum_eff / 1e9, 4),
        "runs_missing_fastq_bytes": runs_missing_fastq,
        "max_single_run_gb_dec": round(max(nonzero_eff) / 1e9, 4) if nonzero_eff else 0.0,
        "median_run_gb_dec": round(statistics.median(nonzero_eff) / 1e9, 4) if nonzero_eff else 0.0,
        "sample_run_accessions": sorted(r.get("run_accession", "") for r in rows)[:10],
    }


def query_geo_accession(client: PoliteHttpClient, accession: str, kind: str) -> dict[str, Any]:
    """Query GEO SOFT quick header and follow linked BioProject/SRA into ENA."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}&targ=self&form=text&view=quick"
    status, text = client.get_text(url)
    if status != 200:
        return {"accession": accession, "kind": kind, "geo_url": url, "http_status": status, "ok": False}
    prefix = "!Series_" if kind == "geo_gse" else "!Sample_"
    parsed = _parse_geo_soft(text, prefix)
    ena_reports: list[dict[str, Any]] = []
    ena_targets = parsed["linked_bioprojects"] if kind == "geo_gse" else (parsed["linked_sra"] or parsed["linked_bioprojects"])
    if not ena_targets and parsed["linked_sra"]:
        ena_targets = parsed["linked_sra"]
    for acc in ena_targets:
        ena_reports.append(query_ena_filereport(client, acc))
    return {
        "accession": accession,
        "kind": kind,
        "geo_url": url,
        "http_status": status,
        "ok": True,
        "geo_soft": parsed,
        "ena_reports": ena_reports,
    }


def query_zenodo_record(client: PoliteHttpClient, record_id: str) -> dict[str, Any]:
    """Query Zenodo REST API metadata & file manifest (zero file downloads)."""
    url = f"https://zenodo.org/api/records/{record_id}"
    status, text = client.get_text(url)
    if status != 200:
        return {"accession": f"Zenodo:{record_id}", "kind": "zenodo", "url": url, "http_status": status, "ok": False}
    payload = json.loads(text)
    meta = payload.get("metadata", {})
    files = payload.get("files", [])
    manifest = [
        {
            "key": f.get("key"),
            "size_bytes": int(f.get("size", 0)),
            "size_mb_dec": round(int(f.get("size", 0)) / 1e6, 4),
            "checksum": f.get("checksum"),
        }
        for f in sorted(files, key=lambda x: str(x.get("key", "")))
    ]
    total_bytes = sum(item["size_bytes"] for item in manifest)
    return {
        "accession": f"Zenodo:{record_id}",
        "kind": "zenodo",
        "url": url,
        "http_status": status,
        "ok": True,
        "doi": payload.get("doi"),
        "title": meta.get("title"),
        "publication_date": meta.get("publication_date"),
        "access_right": meta.get("access_right"),
        "license": (meta.get("license") or {}).get("id") if isinstance(meta.get("license"), dict) else meta.get("license"),
        "n_files": len(manifest),
        "total_bytes": total_bytes,
        "total_gb_dec": round(total_bytes / 1e9, 4),
        "files": manifest,
    }


def probe_anchor_metadata(client: PoliteHttpClient) -> dict[str, Any]:
    """Run live metadata-only API queries across all 12 Exp T-TSS anchor accessions."""
    results: dict[str, Any] = {}
    for target in ANCHOR_TARGETS:
        acc = target["accession"]
        kind = target["kind"]
        key = f"Zenodo:{acc}" if kind == "zenodo" else acc
        try:
            if kind in ("geo_gse", "geo_gsm"):
                rec = query_geo_accession(client, acc, kind)
            elif kind == "ena_project":
                ena = query_ena_filereport(client, acc)
                rec = {"accession": acc, "kind": kind, "ok": ena["ok"], "ena_reports": [ena]}
            elif kind == "zenodo":
                rec = query_zenodo_record(client, acc)
            else:
                raise ValueError(f"Unsupported anchor kind: {kind!r}")
            rec["role"] = target["role"]
            results[key] = rec
        except Exception as exc:  # noqa: BLE001
            results[key] = {"accession": key, "kind": kind, "role": target["role"], "ok": False, "error": str(exc)}
    return results


def _write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def run_probe(out_path: Path = DEFAULT_OUT_PATH) -> dict[str, Any]:
    """Execute full Stage-0 metadata & provenance probe and write deterministic JSON."""
    t0 = time.monotonic()
    this_file = Path(__file__).resolve()
    this_src = this_file.read_text(encoding="utf-8")
    this_asserts = sum(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(this_src)))
    if this_asserts != 0:
        raise RuntimeError(f"Stage-0 probe must contain 0 AST assert statements, found {this_asserts}")

    locks = verify_repository_locks(REPO_ROOT)
    local_env = inspect_local_disk_and_caches(REPO_ROOT)
    client = PoliteHttpClient()
    anchors = probe_anchor_metadata(client)

    n_ok = sum(1 for v in anchors.values() if v.get("ok") is True)
    payload: dict[str, Any] = {
        "schema_version": "T_TSS_STAGE0_PROVENANCE_PROBE_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "governance": {
            "stage": "STAGE0_METADATA_AND_PROVENANCE_ONLY",
            "biological_outcomes_read": False,
            "sealed_vault_payloads_read": False,
            "multi_mb_downloads_performed": False,
            "python_optimize_flag": int(sys.flags.optimize),
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "script_relpath": str(this_file.relative_to(REPO_ROOT)),
            "script_loc": len(this_src.splitlines()),
            "script_ast_assert_count": this_asserts,
            "script_sha256": sha256_file(this_file),
        },
        "repository_locks_and_pos_lab": locks,
        "local_disk_and_caches": local_env,
        "public_anchor_metadata": {
            "n_targets": len(ANCHOR_TARGETS),
            "n_ok": n_ok,
            "http_requests_made": client.requests_made,
            "metadata_bytes_downloaded": client.bytes_downloaded,
            "targets": anchors,
        },
        "elapsed_sec": round(time.monotonic() - t0, 3),
    }
    _write_json_atomic(out_path, payload)
    return payload


def main() -> int:
    out_path = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DEFAULT_OUT_PATH
    payload = run_probe(out_path)
    pub = payload["public_anchor_metadata"]
    locks = payload["repository_locks_and_pos_lab"]
    print(
        f"[t_tss_stage0_probe] wrote {out_path} | "
        f"pinned_sha256_ok={locks['all_pinned_sha256s_match']} | "
        f"seals_intact={locks['seals_intact']} | "
        f"anchors_ok={pub['n_ok']}/{pub['n_targets']} | "
        f"meta_bytes={pub['metadata_bytes_downloaded']} | "
        f"elapsed={payload['elapsed_sec']}s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
