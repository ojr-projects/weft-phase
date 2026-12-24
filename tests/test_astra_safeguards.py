"""Refusal tests for Astra lock, manifest, cache validation, and upstream G1 hard-stop (`Steers 85 & 87`).

Designed to run under `python -O` (zero `assert` statements in production guard paths).
"""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from investigations.cc_rotational_choice import astra_guard as ag


def _write_dummy_cache(path: Path, chrom_i=None, split="DEV", schema=ag.EXPECTED_SCHEMA_VERSION,
                       chrom_names=ag.EXPECTED_DEV_CHROMS, p0=None, block_id=None, motif=None, y=None):
    ci = np.array([0, 10], dtype=np.int32) if chrom_i is None else chrom_i
    pa = np.array([1000, 2000], dtype=np.int64) if p0 is None else p0
    blk = (ci.astype(np.int64) * 1_000_000 + pa // 10_000) if block_id is None else block_id
    np.savez_compressed(
        path,
        chrom_i=ci,
        p0=pa,
        strand=np.array([0, 1], dtype=np.uint8),
        motif=np.array([0, 1], dtype=np.uint8) if motif is None else motif,
        y=np.array([0, 1], dtype=np.uint8) if y is None else y,
        donor_id=np.array([0, 0], dtype=np.int32),
        block_id=blk,
        meta_split=np.array(split),
        meta_schema_version=np.array(schema),
        meta_chrom_names=np.array(list(chrom_names)),
    )


class TestAstraSafeguards(unittest.TestCase):
    def test_line_level_mixed_stream_boundary(self) -> None:
        self.assertEqual(ag.extract_dev_chrom_from_line("1\t100\t200\tgarbage", 0), "chr1")
        self.assertEqual(ag.extract_dev_chrom_from_line("chr22\t100\t200", 0), "chr22")
        self.assertIsNone(ag.extract_dev_chrom_from_line("chr2\t100\t200", 0))
        self.assertIsNone(ag.extract_dev_chrom_from_line("20\t100\t200", 0))
        self.assertIsNone(ag.extract_dev_chrom_from_line("chr18\t100\t200", 0))
        self.assertIsNone(ag.extract_dev_chrom_from_line("#comment\tchr1", 0))
        self.assertIsNone(ag.extract_dev_chrom_from_line("Skin-Melanoma\tS1\t.\tGRCh37\tSNP\tchr4\t1\t2", 5))
        self.assertEqual(ag.extract_dev_chrom_from_line("Skin-Melanoma\tS1\t.\tGRCh37\tSNP\t19\t1\t2", 5), "chr19")

    def test_valid_cache_passes_and_all_tampering_refused_under_O(self) -> None:
        guard_info = ag.enforce_astra_lock("DEV")
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            cp = tdir / "rcca_dev.npz"
            mp = tdir / "manifest.json"
            _write_dummy_cache(cp)
            ag.write_astra_cache_manifest(
                mp, guard_info, {"rcca": cp}, {"self": Path(__file__)},
                [{"role": "test", "path": "x"}],
                gate_g1_strict_original_pass=False,
                gate_g1_v2_amended_pass=True,
            )

            # 1. Held-out split refused
            with self.assertRaises(PermissionError):
                ag.enforce_astra_lock("VAL_DEV")
            with self.assertRaises(PermissionError):
                ag.enforce_astra_lock("VAULT_FINAL")

            # 2. Missing manifest refused
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, tdir / "missing.json", "rcca", require_g1_pass=False)

            # 3. Upstream G1 hard-stop refused when strict=False and allow_amended_g1=False
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True, allow_amended_g1=False)

            # 4. Passes cleanly when allow_amended_g1=True and v2_amended=True
            data, _ = ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True, allow_amended_g1=True)
            self.assertEqual(int(data["p0"].size), 2)

            # 5. Held-out filename refused
            vp = tdir / "rcca_val_dev.npz"
            _write_dummy_cache(vp)
            with self.assertRaises(PermissionError):
                ag.load_validated_astra_cache(vp, mp, "rcca", require_g1_pass=False)

            # 6. Stale / modified .npz hash refused
            _write_dummy_cache(cp, p0=np.array([1000, 3000], dtype=np.int64))
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=False)

            # 7. Unknown chrom_i code refused even with freshly hashed manifest
            _write_dummy_cache(cp, chrom_i=np.array([0, 11], dtype=np.int32))
            ag.write_astra_cache_manifest(
                mp, guard_info, {"rcca": cp}, {}, [], gate_g1_strict_original_pass=True, gate_g1_v2_amended_pass=True
            )
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True)

            # 8. Wrong embedded split refused
            _write_dummy_cache(cp, split="VAL_DEV")
            ag.write_astra_cache_manifest(
                mp, guard_info, {"rcca": cp}, {}, [], gate_g1_strict_original_pass=True, gate_g1_v2_amended_pass=True
            )
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True)

            # 9. Wrong spacing (< 200 bp within donor+chrom) refused
            _write_dummy_cache(cp, chrom_i=np.array([0, 0], dtype=np.int32), p0=np.array([1000, 1150], dtype=np.int64))
            ag.write_astra_cache_manifest(
                mp, guard_info, {"rcca": cp}, {}, [], gate_g1_strict_original_pass=True, gate_g1_v2_amended_pass=True
            )
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True)

            # 10. Wrong lock SHA256 in manifest refused
            _write_dummy_cache(cp)
            bad_m = ag.write_astra_cache_manifest(
                mp, guard_info, {"rcca": cp}, {}, [], gate_g1_strict_original_pass=True, gate_g1_v2_amended_pass=True
            )
            bad_m["lock_sha256"] = "0" * 64
            mp.write_text(json.dumps(bad_m), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                ag.load_validated_astra_cache(cp, mp, "rcca", require_g1_pass=True)

            # 11. Tampered splits TSV refused
            bad_tsv = tdir / "splits.tsv"
            bad_tsv.write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                ag.verify_splits_tsv(tsv_path=bad_tsv)

            # 12. Unsealed lock refused
            bad_lock = tdir / "unsealed_lock.json"
            bad_lock.write_text(json.dumps({
                "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                "mode": "DEV_ONLY",
                "val_dev_sealed": False,
                "vault_final_sealed": True,
            }), encoding="utf-8")
            with self.assertRaises(PermissionError):
                ag.enforce_astra_lock("DEV", lock_path=bad_lock)


if __name__ == "__main__":
    unittest.main()
