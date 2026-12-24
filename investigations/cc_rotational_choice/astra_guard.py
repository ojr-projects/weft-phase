"""Hard-refusal lock, split-manifest, and cache-provenance guard for Astra (`Steers 85 & 87`).

ZERO `assert` statements are used so every guard remains fully active under `python -O`.
Binds all Astra entry points to:
  1. `splits/CORDUROY_DEV_LOCK.json` (`enforce_corduroy_split_lock`),
  2. `splits/human_chrom_splits.tsv` (SHA256-pinned, dynamically verified),
  3. Line-level mixed-stream chromosome rejection (`extract_dev_chrom_from_line`),
  4. Cryptographic `.npz` cache manifests (`astra_dev_cache_manifest.json`) rejecting
     stale/tampered caches, wrong splits, unknown `chrom_i` codes, bad spacing/block IDs,
     and failed upstream Gate G1 status (`require_g1_pass=True`).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.corduroy_guard import enforce_corduroy_split_lock

SPLITS_TSV_PATH = REPO_ROOT / "splits" / "human_chrom_splits.tsv"
PINNED_SPLITS_TSV_SHA256 = "ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338"
EXPECTED_SCHEMA_VERSION = "astra_dev_v2"
EXPECTED_DEV_CHROMS: tuple[str, ...] = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
EXPECTED_DEV_SET: frozenset[str] = frozenset(EXPECTED_DEV_CHROMS)
EXPECTED_VAL_DEV_SET: frozenset[str] = frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"})
EXPECTED_VAULT_SET: frozenset[str] = frozenset({"chr2", "chr8", "chr10", "chr16", "chr20"})


def sha256_file(path: Path | str) -> str:
    """Streaming SHA256 hex digest of a file."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Cannot hash missing file: {p}")
    h = hashlib.sha256()
    with p.open("rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_splits_tsv(
    tsv_path: Path | None = None,
    expected_sha256: str = PINNED_SPLITS_TSV_SHA256,
) -> dict[str, Any]:
    """Verify `splits/human_chrom_splits.tsv` SHA256 and parse exact DEV/VAL_DEV/VAULT_FINAL sets."""
    p = SPLITS_TSV_PATH if tsv_path is None else Path(tsv_path)
    if not p.is_file():
        raise RuntimeError(f"REFUSED (Steer 85): Missing splits TSV: {p}")
    actual_sha = sha256_file(p)
    if actual_sha != expected_sha256:
        raise RuntimeError(
            f"REFUSED (Steer 85): splits TSV SHA256 mismatch for {p}: "
            f"expected {expected_sha256}, got {actual_sha}"
        )
    dev, val_dev, vault = [], [], []
    lines = p.read_text(encoding="utf-8").splitlines()
    for line in lines[1:]:
        if not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < 5:
            raise RuntimeError(f"REFUSED (Steer 85): Malformed row in {p}: {line!r}")
        chrom, sp = cols[2].strip(), cols[4].strip()
        if sp == "DEV":
            dev.append(chrom)
        elif sp == "VAL_DEV":
            val_dev.append(chrom)
        elif sp == "VAULT_FINAL":
            vault.append(chrom)
        else:
            raise RuntimeError(f"REFUSED (Steer 85): Unknown split label {sp!r} for {chrom}")
    if tuple(dev) != EXPECTED_DEV_CHROMS:
        raise RuntimeError(f"REFUSED (Steer 85): DEV chrom mismatch: {dev!r} vs {EXPECTED_DEV_CHROMS!r}")
    if frozenset(val_dev) != EXPECTED_VAL_DEV_SET or frozenset(vault) != EXPECTED_VAULT_SET:
        raise RuntimeError(f"REFUSED (Steer 85): Held-out split sets do not match pinned schema")
    return {
        "path": str(p.resolve()),
        "sha256": actual_sha,
        "dev_chroms": tuple(dev),
        "val_dev_chroms": tuple(val_dev),
        "vault_final_chroms": tuple(vault),
    }


def extract_dev_chrom_from_line(line: str, chrom_col: int) -> str | None:
    """Line-level mixed-stream boundary helper rejecting non-DEV rows before parsing remaining fields.

    Reads ONLY the prefix up to `chrom_col` (`str.split('\\t', chrom_col + 1)`).
    """
    if not line or line[0] == "#":
        return None
    parts = line.split("\t", chrom_col + 1)
    if len(parts) <= chrom_col:
        return None
    raw = parts[chrom_col].strip()
    if not raw:
        return None
    c = raw if raw.startswith("chr") else ("chr" + raw)
    if c in EXPECTED_VAULT_SET or c in EXPECTED_VAL_DEV_SET or c not in EXPECTED_DEV_SET:
        return None
    return c


def enforce_astra_lock(
    expected_split: str = "DEV",
    lock_path: Path | None = None,
    tsv_path: Path | None = None,
    caller_path: Path | str | None = None,
) -> dict[str, Any]:
    """Enforce both `CORDUROY_DEV_LOCK.json` and pinned `human_chrom_splits.tsv`."""
    if expected_split != "DEV":
        raise PermissionError(
            f"REFUSED (Steer 85): Astra DEV pipeline allows only expected_split='DEV', got {expected_split!r}"
        )
    lock = enforce_corduroy_split_lock(expected_split, lock_path=lock_path, caller_path=caller_path)
    if lock.get("mode") != "DEV_ONLY":
        raise PermissionError(f"REFUSED (Steer 85): Lock mode must be 'DEV_ONLY', got {lock.get('mode')!r}")
    if not bool(lock.get("val_dev_sealed", False)) or not bool(lock.get("vault_final_sealed", False)):
        raise PermissionError("REFUSED (Steer 85): Both VAL_DEV and VAULT_FINAL must remain sealed for Astra DEV runs")
    splits_info = verify_splits_tsv(tsv_path=tsv_path)
    lp = (REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json") if lock_path is None else Path(lock_path)
    return {
        "split": expected_split,
        "lock_path": str(lp.resolve()),
        "lock_sha256": sha256_file(lp),
        "lock_mode": lock.get("mode"),
        "val_dev_sealed": bool(lock.get("val_dev_sealed")),
        "vault_final_sealed": bool(lock.get("vault_final_sealed")),
        "splits_tsv_sha256": splits_info["sha256"],
        "dev_chroms": list(splits_info["dev_chroms"]),
    }


def write_astra_cache_manifest(
    manifest_path: Path | str,
    guard_info: dict[str, Any],
    cache_files: dict[str, Path | str],
    script_paths: dict[str, Path | str],
    source_records: list[dict[str, Any]],
    gate_g1_strict_original_pass: bool,
    gate_g1_v2_amended_pass: bool,
    extra_meta: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Write cryptographic manifest pinning all Astra DEV caches, inputs, scripts, and gate flags."""
    caches_meta = {}
    for key, cp in cache_files.items():
        p = Path(cp)
        caches_meta[key] = {
            "path": str(p.resolve()),
            "name": p.name,
            "sha256": sha256_file(p),
            "size_bytes": int(p.stat().st_size),
        }
    scripts_meta = {}
    for key, sp in script_paths.items():
        p = Path(sp)
        scripts_meta[key] = {"path": str(p.resolve()), "sha256": sha256_file(p)}

    manifest: dict[str, Any] = {
        "schema_version": EXPECTED_SCHEMA_VERSION,
        "split": "DEV",
        "chrom_names": list(EXPECTED_DEV_CHROMS),
        "lock_sha256": guard_info["lock_sha256"],
        "splits_tsv_sha256": guard_info["splits_tsv_sha256"],
        "gate_g1_strict_original_pass": bool(gate_g1_strict_original_pass),
        "gate_g1_v2_amended_pass": bool(gate_g1_v2_amended_pass),
        "caches": caches_meta,
        "scripts": scripts_meta,
        "sources": source_records,
    }
    if extra_meta:
        manifest["meta"] = extra_meta
    mp = Path(manifest_path)
    mp.parent.mkdir(parents=True, exist_ok=True)
    mp.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def load_validated_astra_cache(
    cache_path: Path | str,
    manifest_path: Path | str,
    expected_cache_key: str,
    expected_split: str = "DEV",
    require_g1_pass: bool = True,
    allow_amended_g1: bool = False,
    expected_max_motif: int = 1,
    check_spacing: bool = True,
    lock_path: Path | None = None,
    tsv_path: Path | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Validate lock, manifest, SHA256, schema, chrom codes, block IDs, spacing & G1 status before loading."""
    guard_info = enforce_astra_lock(expected_split=expected_split, lock_path=lock_path, tsv_path=tsv_path)
    cp = Path(cache_path)
    mp = Path(manifest_path)
    name_l = cp.name.lower()
    if expected_split == "DEV" and ("val_dev" in name_l or "valdev" in name_l or "vault" in name_l):
        raise PermissionError(f"REFUSED (Steer 85): Held-out filename passed to DEV loader: {cp}")
    if not mp.is_file():
        raise RuntimeError(f"REFUSED (Steer 85): Missing Astra cache manifest: {mp}")
    if not cp.is_file():
        raise RuntimeError(f"REFUSED (Steer 85): Missing Astra cache file: {cp}")

    try:
        manifest = json.loads(mp.read_text(encoding="utf-8"))
    except Exception as exc:
        raise RuntimeError(f"REFUSED (Steer 85): Corrupt manifest JSON {mp}: {exc}") from exc

    if not isinstance(manifest, dict):
        raise RuntimeError(f"REFUSED (Steer 85): Manifest must be a JSON object: {mp}")
    if manifest.get("schema_version") != EXPECTED_SCHEMA_VERSION:
        raise RuntimeError(
            f"REFUSED (Steer 85): Stale/wrong manifest schema_version {manifest.get('schema_version')!r} "
            f"(expected {EXPECTED_SCHEMA_VERSION!r})"
        )
    if manifest.get("split") != expected_split:
        raise RuntimeError(
            f"REFUSED (Steer 85): Manifest split {manifest.get('split')!r} != {expected_split!r}"
        )
    if tuple(manifest.get("chrom_names", ())) != EXPECTED_DEV_CHROMS:
        raise RuntimeError(f"REFUSED (Steer 85): Manifest chrom_names mismatch")
    if manifest.get("lock_sha256") != guard_info["lock_sha256"]:
        raise RuntimeError("REFUSED (Steer 85): Lock SHA256 drifted since cache manifest creation")
    if manifest.get("splits_tsv_sha256") != guard_info["splits_tsv_sha256"]:
        raise RuntimeError("REFUSED (Steer 85): human_chrom_splits.tsv SHA256 drifted since cache manifest creation")

    # Upstream Gate G1 hard-stop (`Steer 87`)
    if require_g1_pass:
        strict_ok = bool(manifest.get("gate_g1_strict_original_pass", False))
        amend_ok = bool(manifest.get("gate_g1_v2_amended_pass", False))
        if not strict_ok and not (allow_amended_g1 and amend_ok):
            raise RuntimeError(
                f"REFUSED (Steer 87): Upstream Gate G1 did not pass "
                f"(strict={strict_ok}, v2_amended={amend_ok}, allow_amended_g1={allow_amended_g1})."
            )

    caches = manifest.get("caches", {})
    if expected_cache_key not in caches:
        raise RuntimeError(f"REFUSED (Steer 85): Cache key {expected_cache_key!r} absent from manifest")
    expected_sha = caches[expected_cache_key].get("sha256")
    actual_sha = sha256_file(cp)
    if actual_sha != expected_sha:
        raise RuntimeError(
            f"REFUSED (Steer 85): Cache SHA256 mismatch for {cp.name}: "
            f"manifest={expected_sha}, disk={actual_sha}"
        )

    # Strict `allow_pickle=False` load!
    with np.load(cp, allow_pickle=False) as npz:
        data = {k: npz[k] for k in npz.files}

    # Validate embedded provenance metadata inside the NPZ itself
    if "meta_split" not in data or str(data["meta_split"].item()) != expected_split:
        raise RuntimeError(f"REFUSED (Steer 85): Embedded meta_split missing or != {expected_split!r} in {cp.name}")
    if "meta_schema_version" not in data or str(data["meta_schema_version"].item()) != EXPECTED_SCHEMA_VERSION:
        raise RuntimeError(f"REFUSED (Steer 85): Embedded meta_schema_version mismatch in {cp.name}")
    if "meta_chrom_names" not in data:
        raise RuntimeError(f"REFUSED (Steer 85): Embedded meta_chrom_names missing in {cp.name}")
    emb_chroms = tuple(str(x) for x in data["meta_chrom_names"].tolist())
    if emb_chroms != EXPECTED_DEV_CHROMS:
        raise RuntimeError(f"REFUSED (Steer 85): Embedded chrom map mismatch in {cp.name}: {emb_chroms!r}")

    required_cols = ("chrom_i", "p0", "strand", "motif", "y", "donor_id", "block_id")
    for col in required_cols:
        if col not in data:
            raise RuntimeError(f"REFUSED (Steer 85): Missing required column {col!r} in {cp.name}")

    ci = data["chrom_i"]
    p0 = data["p0"]
    strand = data["strand"]
    motif = data["motif"]
    y = data["y"]
    donor = data["donor_id"]
    block = data["block_id"]

    if ci.size == 0:
        return data, manifest
    if not np.all((ci >= 0) & (ci < len(EXPECTED_DEV_CHROMS))):
        raise RuntimeError(f"REFUSED (Steer 85): Out-of-range chrom_i code in {cp.name}")
    if not np.all((strand == 0) | (strand == 1)):
        raise RuntimeError(f"REFUSED (Steer 85): Invalid strand code in {cp.name}")
    if not np.all((motif >= 0) & (motif <= expected_max_motif)):
        raise RuntimeError(f"REFUSED (Steer 85): Invalid motif code in {cp.name} (max={expected_max_motif})")
    if not np.all((y >= 0) & (y <= 2)):
        raise RuntimeError(f"REFUSED (Steer 85): Invalid y code in {cp.name}")
    expected_block = ci.astype(np.int64) * 1_000_000 + (p0.astype(np.int64) // 10_000)
    if not np.array_equal(block.astype(np.int64), expected_block):
        raise RuntimeError(f"REFUSED (Steer 85): block_id parity mismatch in {cp.name}")
    if check_spacing:
        ord_i = np.lexsort((p0, ci, donor))
        d_s, c_s, p_s = donor[ord_i], ci[ord_i], p0[ord_i]
        same_dc = (np.diff(d_s) == 0) & (np.diff(c_s) == 0)
        if np.any(same_dc & (np.diff(p_s) < 200)):
            raise RuntimeError(f"REFUSED (Steer 85): Within-donor spacing < 200 bp violated in {cp.name}")

    return data, manifest
