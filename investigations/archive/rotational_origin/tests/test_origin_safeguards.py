"""Safeguard refusal tests for `investigations/rotational_origin/origin_guard.py` (must pass under `-O`)."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "rotational_origin"))

import origin_guard as og


class TestOriginSafeguards(unittest.TestCase):
    def test_dev_lock_and_pinned_splits_pass(self) -> None:
        info = og.enforce_origin_dev_lock()
        self.assertEqual(info["mode"], "DEV_ONLY")
        self.assertEqual(len(info["human_splits"]["dev_chroms"]), 11)
        self.assertEqual(len(info["yeast_splits"]["dev_chroms"]), 8)
        self.assertEqual(info["f0_mode"], "exact_1_over_10p3")

    def test_tampered_lock_and_tsv_refused(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            bad_lock = Path(td) / "CORDUROY_DEV_LOCK.json"
            bad_lock.write_text(json.dumps({
                "mode": "VAL_DEV",
                "val_dev_sealed": False,
                "vault_final_sealed": True,
                "authorized_val_dev_commit": None,
                "authorized_vault_final_commit": None,
            }), encoding="utf-8")
            with self.assertRaises((RuntimeError, PermissionError)):
                og.enforce_origin_dev_lock(lock_path=bad_lock)

            bad_tsv = Path(td) / "yeast.tsv"
            bad_tsv.write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                og.enforce_origin_dev_lock(yeast_tsv=bad_tsv)

    def test_reserved_paths_refused(self) -> None:
        for bad in (
            "/data/Conringia_planisiliqua.fa.gz",
            "https://example.org/cplanisiliqua_gbm.tsv",
            "/home/oliver/code/WEFT/data/germline/1000g_30x_chr18.annotated.vcf.gz",
            "/home/oliver/code/WEFT/data/germline/1000g_30x_chr20.annotated.vcf.gz",
            "/data/val_dev/yeast.fa",
            "/data/vault_final/human.fa",
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/108/845/GCA_900108845.1/",
            "/data/SAMEA4523483.fastq.gz",
            "/data/SAMN10862814_leaf.fa.gz",
            "/data/Iljinskaea_planisiliqua.fa.gz",
            "/data/txid311912_reads.fq.gz",
        ):
            with self.assertRaises(RuntimeError):
                og.refuse_reserved_path(bad)
        self.assertIn("Eutrema", og.refuse_reserved_path("/data/Eutrema_salsugineum.fa.gz"))
        self.assertIn("chr22", og.refuse_reserved_path("/data/1000g_30x_chr22.annotated.vcf.gz"))

    def test_line_level_dev_boundaries_human_and_yeast(self) -> None:
        self.assertEqual(og.extract_human_dev_chrom("chr22\t100\tA\tG\n", 0), "chr22")
        self.assertEqual(og.extract_human_dev_chrom("1\t100\tA\tG\n", 0), "chr1")
        for held in ("chr2", "chr4", "chr8", "chr10", "chr16", "chr18", "chr20", "chrX", "chrM"):
            self.assertIsNone(og.extract_human_dev_chrom(f"{held}\t100\tA\tG\n", 0))

        self.assertEqual(og.extract_yeast_dev_chrom("chrI\t50\tC\tT\n", 0), "chrI")
        self.assertEqual(og.extract_yeast_dev_chrom("NC_001133.9\t50\tC\tT\n", 0), "chrI")
        self.assertEqual(og.extract_yeast_dev_chrom("XV\t50\tC\tT\n", 0), "chrXV")
        for held in ("chrII", "chrIV", "chrVI", "chrVIII", "chrX", "chrXII", "chrXIV", "chrXVI", "NC_001134.8", "chrM"):
            self.assertIsNone(og.extract_yeast_dev_chrom(f"{held}\t50\tC\tT\n", 0))

        with self.assertRaises(RuntimeError):
            og.assert_yeast_dev_chrom("chrIV")
        with self.assertRaises(RuntimeError):
            og.assert_human_dev_chrom("chr20")


if __name__ == "__main__":
    unittest.main()
