"""Deterministic Stage-0 Master Inventory Compiler for Exp T-TSS.

Reads all 8 Wave-1 raw TSVs in ``docs/pos_lab/stage0_campaign/raw_inventories/``,
applies Wave-2 adversarial reconciliation rules (``inventory_reconcile_rules.py``),
validates every schema, TaxID, evidence-state, objective-role, and §8 disposition
invariant without AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe),
and deterministically writes:
- ``docs/pos_lab/stage0_campaign/SPECIES_INVENTORY.tsv`` (27 columns)
- ``docs/pos_lab/stage0_campaign/EVOLUTIONARY_PAIRS.tsv`` (17 columns)
- ``results/t_tss_stage0_inventory_summary.json``

STRICT STAGE-0 METADATA ONLY: zero biological outcomes computed, zero vault reads.
"""
from __future__ import annotations

import ast
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.inventory_reconcile_rules import (  # noqa: E402
    ALLOWED_DISPOSITIONS,
    ALLOWED_EVIDENCE_STATES,
    ALLOWED_OBJECTIVE_ROLES,
    CANONICAL_TAXID_MAP,
    DROP_PAIR_IDS,
    DROP_SPECIES_RECORD_IDS,
    NEW_PAIR_ROWS,
    NEW_SPECIES_ROWS,
    PAIR_PATCHES,
    PAIRS_COLS,
    SPECIES_OUT_COLS,
    SPECIES_PATCHES,
    SPECIES_RAW_COLS,
    classify_species_defaults,
)

RAW_INV_DIR = REPO_ROOT / "docs" / "pos_lab" / "stage0_campaign" / "raw_inventories"
OUT_SPECIES_TSV = REPO_ROOT / "docs" / "pos_lab" / "stage0_campaign" / "SPECIES_INVENTORY.tsv"
OUT_PAIRS_TSV = REPO_ROOT / "docs" / "pos_lab" / "stage0_campaign" / "EVOLUTIONARY_PAIRS.tsv"
OUT_SUMMARY_JSON = REPO_ROOT / "results" / "t_tss_stage0_inventory_summary.json"
PROBE_JSON_PATH = REPO_ROOT / "results" / "t_tss_stage0_provenance_probe.json"

RAW_SPECIES_FILES: tuple[str, ...] = (
    "agent_a_species.tsv",
    "agent_b_species.tsv",
    "agent_c_species.tsv",
    "agent_d_species.tsv",
)
RAW_PAIRS_FILES: tuple[str, ...] = (
    "agent_a_pairs.tsv",
    "agent_b_pairs.tsv",
    "agent_c_pairs.tsv",
    "agent_d_pairs.tsv",
)


def _sha256_file(path: Path) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required file: {path}")
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _clean_cell(val: str) -> str:
    return re.sub(r"[\t\r\n]+", " ", str(val)).strip()


def _norm_species_name(name: str) -> str:
    base = re.sub(r"\s*\(.*?\)", "", name.strip().lower())
    return re.sub(r"\s+", " ", base).strip()


def _read_raw_tsv(path: Path, expected_cols: tuple[str, ...]) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing raw TSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty raw TSV: {path}")
    header = tuple(rows[0])
    if header != expected_cols:
        raise ValueError(f"Header mismatch in {path.name}: got {len(header)} cols vs expected {len(expected_cols)}")
    out: list[dict[str, str]] = []
    for line_no, raw in enumerate(rows[1:], start=2):
        if len(raw) != len(expected_cols):
            raise ValueError(f"Row width mismatch in {path.name}:{line_no}: {len(raw)} != {len(expected_cols)}")
        out.append({k: _clean_cell(v) for k, v in zip(expected_cols, raw)})
    return out


def _write_tsv_atomic(path: Path, cols: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        for row in rows:
            vals = [_clean_cell(row[c]) for c in cols]
            if len(vals) != len(cols):
                raise ValueError(f"Output row column mismatch for {path.name}")
            writer.writerow(vals)
    tmp.replace(path)


def _write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def _verify_module_hygiene(paths: tuple[Path, ...], max_loc: int = 680) -> dict[str, dict[str, Any]]:
    report: dict[str, dict[str, Any]] = {}
    for p in paths:
        src = p.read_text(encoding="utf-8")
        loc = len(src.splitlines())
        n_assert = sum(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(src, filename=str(p))))
        if loc > max_loc:
            raise RuntimeError(f"Module {p.name} exceeds LOC cap: {loc} > {max_loc}")
        if n_assert != 0:
            raise RuntimeError(f"Module {p.name} contains {n_assert} AST assert statements (must be 0)")
        report[p.name] = {
            "loc": loc,
            "ast_assert_count": n_assert,
            "sha256": _sha256_file(p),
        }
    return report


def compile_species_inventory(raw_dir: Path = RAW_INV_DIR) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Load, deduplicate, normalize, patch, and validate all species records."""
    raw_counts: dict[str, int] = {}
    loaded: list[dict[str, str]] = []
    for fname in RAW_SPECIES_FILES:
        part = _read_raw_tsv(raw_dir / fname, SPECIES_RAW_COLS)
        raw_counts[fname] = len(part)
        loaded.extend(part)

    seen_raw_ids: set[str] = set()
    kept: list[dict[str, str]] = []
    dropped_ids: list[str] = []
    taxid_fixes: list[dict[str, str]] = []
    patched_ids: list[str] = []

    for row in loaded:
        rid = row["record_id"]
        if rid in seen_raw_ids:
            raise ValueError(f"Duplicate raw species record_id: {rid}")
        seen_raw_ids.add(rid)
        if rid in DROP_SPECIES_RECORD_IDS:
            dropped_ids.append(rid)
            continue

        out = dict(row)
        # Apply canonical TaxID normalization first
        old_tid = out["ncbi_taxid"]
        if old_tid in CANONICAL_TAXID_MAP:
            out["ncbi_taxid"] = CANONICAL_TAXID_MAP[old_tid]
            taxid_fixes.append({"record_id": rid, "species": out["species_name"], "old": old_tid, "new": out["ncbi_taxid"]})

        # Populate defaults for the 3 reconciled columns, then apply explicit Wave-2 patches
        out.update(classify_species_defaults(out))
        if rid in SPECIES_PATCHES:
            patch = SPECIES_PATCHES[rid]
            if "ncbi_taxid" in patch and patch["ncbi_taxid"] != out["ncbi_taxid"]:
                taxid_fixes.append(
                    {"record_id": rid, "species": out["species_name"], "old": out["ncbi_taxid"], "new": patch["ncbi_taxid"]}
                )
            out.update(patch)
            patched_ids.append(rid)

        kept.append(out)

    # Verify every configured drop/patch ID actually matched a raw record
    missing_drops = sorted(DROP_SPECIES_RECORD_IDS - seen_raw_ids)
    if missing_drops:
        raise ValueError(f"DROP_SPECIES_RECORD_IDS not found in raw TSVs: {missing_drops}")
    missing_patches = sorted(set(SPECIES_PATCHES.keys()) - seen_raw_ids)
    if missing_patches:
        raise ValueError(f"SPECIES_PATCHES keys not found in raw TSVs: {missing_patches}")

    # Append newly split / discovered Wave-2 species records
    added_ids: list[str] = []
    for new_row in NEW_SPECIES_ROWS:
        rid = new_row["record_id"]
        if rid in seen_raw_ids:
            raise ValueError(f"NEW_SPECIES_ROWS collision with existing record_id: {rid}")
        kept.append({c: _clean_cell(new_row[c]) for c in SPECIES_OUT_COLS})
        added_ids.append(rid)

    # Strict validation on all 27-column reconciled species rows
    seen_out_ids: set[str] = set()
    taxids_by_norm_sp: dict[str, set[str]] = defaultdict(set)
    for row in kept:
        rid = row["record_id"]
        if rid in seen_out_ids:
            raise ValueError(f"Duplicate output species record_id: {rid}")
        seen_out_ids.add(rid)
        for col in SPECIES_OUT_COLS:
            if col not in row or not row[col]:
                raise ValueError(f"Missing or empty column {col!r} in species record {rid}")
        for ev_col in ("evidence_state", "tss_evidence_state", "physical_map_evidence_state"):
            if row[ev_col] not in ALLOWED_EVIDENCE_STATES:
                raise ValueError(f"Invalid {ev_col}={row[ev_col]!r} in species record {rid}")
        if row["target_objective_role"] not in ALLOWED_OBJECTIVE_ROLES:
            raise ValueError(f"Invalid target_objective_role={row['target_objective_role']!r} in {rid}")
        # Guard against Wave-2 purged artefacts leaking back into active physical_map_accession
        phys_low = row["physical_map_accession"].lower()
        if "gse274066" in phys_low:
            raise ValueError(f"Purged GSE274066 still referenced in physical_map_accession of {rid}")
        if rid == "C15_taes_cs_subgenomes" and "chinese spring" in phys_low and "prjna893232" in phys_low and "dropped" not in phys_low:
            raise ValueError(f"Unflagged PRJNA893232 cultivar mismatch in {rid}")
        # Track TaxID consistency per normalized species name (skip multi-species bundled rows)
        if ";" not in row["species_name"]:
            taxids_by_norm_sp[_norm_species_name(row["species_name"])].add(row["ncbi_taxid"])

    taxid_conflicts = {k: sorted(v) for k, v in taxids_by_norm_sp.items() if len(v) > 1}
    if taxid_conflicts:
        raise ValueError(f"Unresolved NCBI TaxID conflicts after normalization: {taxid_conflicts}")

    # Deterministic ordering: by target_objective_role priority, clade_group, species_name, record_id
    role_order = {
        "OBJ4_EVO_PHYSICAL": 0,
        "OBJ2_PHYSICAL_TRANSFER": 1,
        "OBJ1_CALIBRATION_ONLY": 2,
        "OBJ3_MAP_FREE_ATLAS": 3,
        "QUARANTINED_EXCLUDED": 4,
    }
    kept.sort(key=lambda r: (role_order[r["target_objective_role"]], r["clade_group"].lower(), r["species_name"].lower(), r["record_id"]))

    unique_species_all = {_norm_species_name(r["species_name"]) for r in kept}
    unique_species_by_role: dict[str, int] = {}
    for role in sorted(ALLOWED_OBJECTIVE_ROLES):
        unique_species_by_role[role] = len({_norm_species_name(r["species_name"]) for r in kept if r["target_objective_role"] == role})

    stats = {
        "raw_row_counts_by_file": raw_counts,
        "raw_total_rows": sum(raw_counts.values()),
        "dropped_duplicate_count": len(dropped_ids),
        "added_wave2_count": len(added_ids),
        "patched_record_count": len(patched_ids),
        "taxid_normalizations_applied": len(taxid_fixes),
        "taxid_normalization_log": taxid_fixes,
        "reconciled_total_rows": len(kept),
        "reconciled_unique_normalized_species": len(unique_species_all),
        "rows_by_target_objective_role": dict(sorted(Counter(r["target_objective_role"] for r in kept).items())),
        "unique_species_by_target_objective_role": unique_species_by_role,
        "rows_by_evidence_state": dict(sorted(Counter(r["evidence_state"] for r in kept).items())),
        "rows_by_tss_evidence_state": dict(sorted(Counter(r["tss_evidence_state"] for r in kept).items())),
        "rows_by_physical_map_evidence_state": dict(sorted(Counter(r["physical_map_evidence_state"] for r in kept).items())),
    }
    return kept, stats


def compile_evolutionary_pairs(raw_dir: Path = RAW_INV_DIR) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Load, deduplicate, patch, and validate all evolutionary pairs against §8 dispositions."""
    raw_counts: dict[str, int] = {}
    loaded: list[dict[str, str]] = []
    for fname in RAW_PAIRS_FILES:
        part = _read_raw_tsv(raw_dir / fname, PAIRS_COLS)
        raw_counts[fname] = len(part)
        loaded.extend(part)

    seen_raw_ids: set[str] = set()
    kept: list[dict[str, str]] = []
    dropped_ids: list[str] = []
    patched_ids: list[str] = []

    for row in loaded:
        pid = row["pair_id"]
        if pid in seen_raw_ids:
            raise ValueError(f"Duplicate raw pair_id: {pid}")
        seen_raw_ids.add(pid)
        if pid in DROP_PAIR_IDS:
            dropped_ids.append(pid)
            continue
        out = dict(row)
        if pid in PAIR_PATCHES:
            out.update(PAIR_PATCHES[pid])
            patched_ids.append(pid)
        else:
            raise ValueError(f"Unmapped pair_id missing explicit §8 disposition reconciliation: {pid}")
        kept.append(out)

    missing_drops = sorted(DROP_PAIR_IDS - seen_raw_ids)
    if missing_drops:
        raise ValueError(f"DROP_PAIR_IDS not found in raw TSVs: {missing_drops}")
    missing_patches = sorted(set(PAIR_PATCHES.keys()) - seen_raw_ids)
    if missing_patches:
        raise ValueError(f"PAIR_PATCHES keys not found in raw TSVs: {missing_patches}")

    added_ids: list[str] = []
    for new_row in NEW_PAIR_ROWS:
        pid = new_row["pair_id"]
        if pid in seen_raw_ids:
            raise ValueError(f"NEW_PAIR_ROWS collision with existing pair_id: {pid}")
        kept.append({c: _clean_cell(new_row[c]) for c in PAIRS_COLS})
        added_ids.append(pid)

    seen_out_ids: set[str] = set()
    for row in kept:
        pid = row["pair_id"]
        if pid in seen_out_ids:
            raise ValueError(f"Duplicate output pair_id: {pid}")
        seen_out_ids.add(pid)
        for col in PAIRS_COLS:
            if col not in row or not row[col]:
                raise ValueError(f"Missing or empty column {col!r} in pair {pid}")
        if row["evidence_state"] not in ALLOWED_EVIDENCE_STATES:
            raise ValueError(f"Invalid pair evidence_state={row['evidence_state']!r} in {pid}")
        if row["preliminary_disposition"] not in ALLOWED_DISPOSITIONS:
            raise ValueError(
                f"Pair {pid} preliminary_disposition={row['preliminary_disposition']!r} "
                f"is not one of the 6 exact §8 dispositions"
            )

    disp_order = {
        "GO — INVENTORY VERIFIED": 0,
        "GO — CONDITIONAL ON ESTIMATOR CALIBRATION": 1,
        "GO — ADDITIONAL DATA ENGINEERING REQUIRED": 2,
        "HOLD — POWER OR IDENTIFIABILITY UNRESOLVED": 3,
        "CALIBRATION ONLY": 4,
        "STOP — FUNDAMENTAL LIMITATION": 5,
    }
    kept.sort(key=lambda r: (disp_order[r["preliminary_disposition"]], r["clade_system"].lower(), r["pair_id"]))

    stats = {
        "raw_row_counts_by_file": raw_counts,
        "raw_total_rows": sum(raw_counts.values()),
        "dropped_overlap_or_split_count": len(dropped_ids),
        "dropped_pair_ids": sorted(dropped_ids),
        "added_wave2_count": len(added_ids),
        "added_pair_ids": sorted(added_ids),
        "patched_pair_count": len(patched_ids),
        "reconciled_total_rows": len(kept),
        "rows_by_preliminary_disposition": dict(sorted(Counter(r["preliminary_disposition"] for r in kept).items())),
        "rows_by_evidence_state": dict(sorted(Counter(r["evidence_state"] for r in kept).items())),
        "pair_ids_by_disposition": {
            d: [r["pair_id"] for r in kept if r["preliminary_disposition"] == d]
            for d in sorted(ALLOWED_DISPOSITIONS, key=lambda x: disp_order[x])
        },
    }
    return kept, stats


def _verify_refreshed_probe(probe_path: Path = PROBE_JSON_PATH) -> dict[str, Any]:
    """Verify refreshed probe JSON pins live pos_lab/calibrate_physical_dyads.py and all locks."""
    if not probe_path.is_file():
        raise FileNotFoundError(f"Missing probe JSON: {probe_path}")
    probe = json.loads(probe_path.read_text(encoding="utf-8"))
    snap = probe["repository_locks_and_pos_lab"]["pos_lab_readonly_snapshot"]
    pos_mismatches: list[str] = []
    for fname, rec in snap.items():
        live = _sha256_file(REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab" / fname)
        if live != rec["sha256"]:
            pos_mismatches.append(fname)
    lock_mismatches: list[str] = []
    for rel, rec in probe["repository_locks_and_pos_lab"]["files"].items():
        live = _sha256_file(REPO_ROOT / rel)
        if live != rec["sha256"]:
            lock_mismatches.append(rel)
    cal_rec = snap.get("calibrate_physical_dyads.py", {})
    return {
        "probe_json_sha256": _sha256_file(probe_path),
        "probe_generated_utc": probe.get("generated_utc"),
        "all_pinned_sha256s_match": bool(probe["repository_locks_and_pos_lab"]["all_pinned_sha256s_match"]),
        "seals_intact": bool(probe["repository_locks_and_pos_lab"]["seals_intact"]),
        "live_lock_mismatches": lock_mismatches,
        "live_pos_lab_mismatches": pos_mismatches,
        "calibrate_physical_dyads_loc": cal_rec.get("loc"),
        "calibrate_physical_dyads_sha256": cal_rec.get("sha256"),
    }


def main() -> int:
    this_dir = Path(__file__).resolve().parent
    hygiene = _verify_module_hygiene(
        (this_dir / "compile_stage0_inventories.py", this_dir / "inventory_reconcile_rules.py"),
        max_loc=680,
    )
    species_rows, species_stats = compile_species_inventory(RAW_INV_DIR)
    pair_rows, pair_stats = compile_evolutionary_pairs(RAW_INV_DIR)

    _write_tsv_atomic(OUT_SPECIES_TSV, SPECIES_OUT_COLS, species_rows)
    _write_tsv_atomic(OUT_PAIRS_TSV, PAIRS_COLS, pair_rows)

    probe_check = _verify_refreshed_probe(PROBE_JSON_PATH)
    if probe_check["live_lock_mismatches"] or probe_check["live_pos_lab_mismatches"]:
        raise RuntimeError(f"Probe JSON mismatch against live disk: {probe_check}")

    summary: dict[str, Any] = {
        "schema_version": "T_TSS_STAGE0_INVENTORY_SUMMARY_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "governance": {
            "stage": "STAGE0_METADATA_RECONCILIATION_ONLY",
            "biological_outcomes_read": False,
            "sealed_vault_payloads_read": False,
            "python_optimize_flag": int(sys.flags.optimize),
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "compiler_modules": hygiene,
        },
        "outputs": {
            "species_inventory_tsv": {
                "path": str(OUT_SPECIES_TSV.relative_to(REPO_ROOT)),
                "columns": len(SPECIES_OUT_COLS),
                "rows": len(species_rows),
                "sha256": _sha256_file(OUT_SPECIES_TSV),
            },
            "evolutionary_pairs_tsv": {
                "path": str(OUT_PAIRS_TSV.relative_to(REPO_ROOT)),
                "columns": len(PAIRS_COLS),
                "rows": len(pair_rows),
                "sha256": _sha256_file(OUT_PAIRS_TSV),
            },
        },
        "species_summary": species_stats,
        "pairs_summary": pair_stats,
        "refreshed_provenance_probe_check": probe_check,
    }
    _write_json_atomic(OUT_SUMMARY_JSON, summary)
    print(
        f"[compile_stage0_inventories] OK | species={len(species_rows)} ({len(SPECIES_OUT_COLS)} cols, "
        f"unique={species_stats['reconciled_unique_normalized_species']}) | "
        f"pairs={len(pair_rows)} ({len(PAIRS_COLS)} cols) | "
        f"cal_dyads_loc={probe_check['calibrate_physical_dyads_loc']} | "
        f"probe_mismatches=0"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
