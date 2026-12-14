#!/usr/bin/env python3
"""DEV Staging Parity Verifier (Steer 74a-d): verifies exact row-for-row MNase parity
and exact array-for-array PRO-seq parity in temporary scratch against committed DEV files.

STRICT SPLIT GUARD:
- Calls `enforce_corduroy_split_lock("DEV")` before reading any data.
- Never opens `VAL_DEV` or `VAULT_FINAL` sequences, caches, or staged files.
- Always writes temporary staged outputs to `tempfile.TemporaryDirectory()`, leaving
  `data/staged/` and `stage2b_dev_cache/` untouched.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
import investigations.stage_corduroy_split_assets as stage_mod
from core import DEV_CHROMS
from data_loaders import load_hg38_split_and_masks
from investigations.corduroy_guard import enforce_corduroy_split_lock

DEV_CHROMS_SORTED = tuple(sorted(DEV_CHROMS["human"]))
REF_MNASE_TSV = REPO_ROOT / "data" / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz"
REF_PROSEQ_NPZ = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache/proseq_gse89230_dev.npz")
OUT_JSON = REPO_ROOT / "investigations" / "structural_decomposition" / "results" / "verify_stage_dev_parity.json"


def _read_gzip_tsv_meta(path: Path) -> tuple[list[str], str]:
    h = hashlib.sha256()
    rows: list[str] = []
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            h.update(line.encode("ascii"))
            rows.append(line.rstrip("\n"))
    return rows, h.hexdigest()


def _compare_mnase(ref_path: Path, cand_path: Path) -> dict:
    ref_rows, ref_sha = _read_gzip_tsv_meta(ref_path)
    cand_rows, cand_sha = _read_gzip_tsv_meta(cand_path)
    ref_hdr, ref_body = ref_rows[0], ref_rows[1:]
    cand_hdr, cand_body = cand_rows[0], cand_rows[1:]
    ref_coords = set(r.rsplit("\t", 1)[0] for r in ref_body)
    cand_coords = set(r.rsplit("\t", 1)[0] for r in cand_body)
    only_ref_pos = len(ref_coords - cand_coords)
    only_cand_pos = len(cand_coords - ref_coords)
    exact_row_parity = (ref_hdr == cand_hdr) and (ref_body == cand_body)
    return {
        "ref_rows": len(ref_body),
        "cand_rows": len(cand_body),
        "header_match": ref_hdr == cand_hdr,
        "exact_row_parity": exact_row_parity,
        "exact_decompressed_sha256_match": ref_sha == cand_sha,
        "ref_decompressed_sha256": ref_sha,
        "cand_decompressed_sha256": cand_sha,
        "only_in_ref_positions": only_ref_pos,
        "only_in_cand_positions": only_cand_pos,
    }


def _compare_proseq(ref_path: Path, cand_path: Path) -> dict:
    z_ref = np.load(ref_path)
    z_cand = np.load(cand_path)
    ref_keys = sorted(z_ref.files)
    cand_keys = sorted(z_cand.files)
    same_keys = ref_keys == cand_keys
    n_equal = 0
    mismatches = []
    if same_keys:
        for k in ref_keys:
            if np.array_equal(z_ref[k], z_cand[k]):
                n_equal += 1
            else:
                mismatches.append(k)
    return {
        "n_ref_arrays": len(ref_keys),
        "n_cand_arrays": len(cand_keys),
        "same_keys": same_keys,
        "n_arrays_equal": n_equal,
        "mismatched_keys": mismatches,
        "exact_array_parity": bool(same_keys and n_equal == len(ref_keys)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify DEV staging parity into temporary scratch.")
    parser.add_argument("--tag", required=True, choices=["pre_fix", "post_fix"])
    args = parser.parse_args()

    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print(f"[verify_stage_dev_parity tag={args.tag}] Loading DEV sequences & masks...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in DEV_CHROMS_SORTED}

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        tmp_staged = tmp / "staged"
        tmp_cache = tmp / "cache"
        tmp_staged.mkdir(parents=True, exist_ok=True)
        tmp_cache.mkdir(parents=True, exist_ok=True)

        orig_staged, orig_cache = stage_mod.STAGED_DIR, stage_mod.CACHE_DIR
        try:
            stage_mod.STAGED_DIR = tmp_staged
            stage_mod.CACHE_DIR = tmp_cache
            cand_mnase = stage_mod.stage_mnase_for_split("DEV", DEV_CHROMS_SORTED, hg38_seqs, win147_ok)
            cand_proseq = stage_mod.stage_proseq_for_split("DEV", DEV_CHROMS_SORTED, hg38_seqs, win501)
        finally:
            stage_mod.STAGED_DIR = orig_staged
            stage_mod.CACHE_DIR = orig_cache

        mnase_cmp = _compare_mnase(REF_MNASE_TSV, cand_mnase)
        proseq_cmp = _compare_proseq(REF_PROSEQ_NPZ, cand_proseq)

    overall_pass = bool(mnase_cmp["exact_row_parity"] and proseq_cmp["exact_array_parity"])
    rec = {
        "split": "DEV",
        "elapsed_sec": time.time() - t0,
        "overall_pass": overall_pass,
        "mnase_gse36979": mnase_cmp,
        "proseq_gse89230": proseq_cmp,
    }
    doc = json.loads(OUT_JSON.read_text(encoding="utf-8")) if OUT_JSON.exists() else {"meta": {"split": "DEV"}}
    doc[args.tag] = rec
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(doc, indent=2), encoding="utf-8")

    print(f"  [MNase]  ref={mnase_cmp['ref_rows']:,} vs cand={mnase_cmp['cand_rows']:,} | exact_row_parity={mnase_cmp['exact_row_parity']} | only_ref={mnase_cmp['only_in_ref_positions']:,} only_cand={mnase_cmp['only_in_cand_positions']:,}", flush=True)
    print(f"  [PROseq] {proseq_cmp['n_arrays_equal']}/{proseq_cmp['n_ref_arrays']} arrays equal | exact_array_parity={proseq_cmp['exact_array_parity']}", flush=True)
    print(f"  -> Wrote {OUT_JSON} (overall_pass={overall_pass})", flush=True)
    return 0 if overall_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
