"""Unit and oracle-fail tests for Paramecium Exp B lock & DEV-only guards.

Strictly 0 AST `assert` statements; fully active under `python3 -O`.
"""
from __future__ import annotations

import ast
import gzip
import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

from investigations.tree_of_life.paramecium_exp_b import (
    DEFAULT_LOCK_PATH,
    DEFAULT_SIZING_JSON_PATH,
    EXPECTED_DEV_COUNT,
    EXPECTED_MANIFEST_SHA256,
    EXPECTED_MASKED_IES_LIST_SHA256,
    EXPECTED_TOTAL_COUNT,
    EXPECTED_VAULT_COUNT,
    assert_dev_scaffold_only,
    compute_canonical_manifest_sha256,
    extract_scaffold_from_ies_id,
    filter_gff3_to_dev_only,
    generate_paramecium_lock_file,
    is_dev_scaffold,
    load_paramecium_lock,
    normalize_scaffold_name,
    sha256_file,
    verify_table_dev_only,
    verify_zero_vault_in_bam_header_or_reads,
    write_dev_bed_from_fasta_index,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
GUARD_MOD_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "paramecium_exp_b" / "exp_b_guard.py"
INIT_MOD_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "paramecium_exp_b" / "__init__.py"
TEST_MOD_PATH = Path(__file__).resolve()


def _write_fake_samtools(script_path: Path, stdout_text: str, exit_code: int = 0) -> Path:
    body = (
        f"#!{sys.executable}\n"
        "import sys\n"
        f"sys.stdout.write({stdout_text!r})\n"
        f"sys.exit({exit_code})\n"
    )
    script_path.write_text(body, encoding="utf-8")
    script_path.chmod(script_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return script_path


class TestParameciumExpBGuard(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lock = load_paramecium_lock(DEFAULT_LOCK_PATH)
        cls.sample_dev = cls.lock["dev_scaffolds"][0]
        cls.sample_dev_2 = cls.lock["dev_scaffolds"][1]
        cls.sample_vault = cls.lock["vault_final_scaffolds"][0]
        cls.sample_vault_2 = cls.lock["vault_final_scaffolds"][1]

    def test_01_lock_matches_sizing_and_deterministic_regeneration(self) -> None:
        lock = self.lock
        self.assertEqual(lock["mode"], "DEV_ONLY")
        self.assertIs(lock["vault_final_sealed"], True)
        self.assertEqual(lock["manifest_sha256"], EXPECTED_MANIFEST_SHA256)
        self.assertEqual(lock["masked_ies_list_sha256"], EXPECTED_MASKED_IES_LIST_SHA256)
        self.assertEqual(len(lock["dev_scaffolds"]), EXPECTED_DEV_COUNT)
        self.assertEqual(len(lock["vault_final_scaffolds"]), EXPECTED_VAULT_COUNT)
        self.assertEqual(lock["dev_scaffolds"], sorted(lock["dev_scaffolds"]))
        self.assertEqual(lock["vault_final_scaffolds"], sorted(lock["vault_final_scaffolds"]))
        dev_set = set(lock["dev_scaffolds"])
        vault_set = set(lock["vault_final_scaffolds"])
        self.assertEqual(len(dev_set & vault_set), 0)
        self.assertEqual(len(dev_set | vault_set), EXPECTED_TOTAL_COUNT)

        counts = lock["counts"]
        self.assertEqual(counts["dev_ies_count"], 33987)
        self.assertEqual(counts["vault_final_ies_count_raw"], 10941)
        self.assertEqual(counts["vault_final_ies_masked_paralogy"], 1371)
        self.assertEqual(counts["dev_bp"], 54249592)
        self.assertEqual(counts["vault_final_bp"], 17844951)
        self.assertEqual(lock["provenance"]["source_json"], "results/aws_plan_paramecium_sizing.json")

        with tempfile.TemporaryDirectory() as tmpdir:
            regen_path = Path(tmpdir) / "PARAMECIUM_EXPB_LOCK.json"
            generate_paramecium_lock_file(DEFAULT_SIZING_JSON_PATH, regen_path)
            self.assertEqual(sha256_file(regen_path), sha256_file(DEFAULT_LOCK_PATH))

    def test_02_tampered_lock_rejected_oracle_fail(self) -> None:
        raw = json.loads(DEFAULT_LOCK_PATH.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)

            # (a) Unsealed mode
            bad_mode = dict(raw, mode="VAULT_OPEN")
            p1 = tmp / "bad_mode.json"
            p1.write_text(json.dumps(bad_mode), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p1)

            # (b) vault_final_sealed = False
            bad_seal = dict(raw, vault_final_sealed=False)
            p2 = tmp / "bad_seal.json"
            p2.write_text(json.dumps(bad_seal), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p2)

            # (c) Swap 1 scaffold between DEV and VAULT_FINAL (counts intact, hash mismatch)
            swapped_dev = list(raw["dev_scaffolds"])
            swapped_vault = list(raw["vault_final_scaffolds"])
            swapped_dev[0], swapped_vault[0] = swapped_vault[0], swapped_dev[0]
            bad_swap = dict(raw, dev_scaffolds=sorted(swapped_dev), vault_final_scaffolds=sorted(swapped_vault))
            p3 = tmp / "bad_swap.json"
            p3.write_text(json.dumps(bad_swap), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p3)

            # (d) Swap AND forge manifest_sha256 -> caught by pinned EXPECTED_MANIFEST_SHA256
            forged_sha = compute_canonical_manifest_sha256(bad_swap["dev_scaffolds"], bad_swap["vault_final_scaffolds"])
            bad_forge = dict(bad_swap, manifest_sha256=forged_sha)
            p4 = tmp / "bad_forge.json"
            p4.write_text(json.dumps(bad_forge), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p4)

            # (e) Overlap between DEV and VAULT_FINAL
            bad_overlap = dict(raw, dev_scaffolds=raw["dev_scaffolds"][:-1] + [raw["vault_final_scaffolds"][0]])
            p5 = tmp / "bad_overlap.json"
            p5.write_text(json.dumps(bad_overlap), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p5)

            # (f) Tampered masked_ies_list_sha256
            bad_mask = dict(raw, masked_ies_list_sha256="0" * 64)
            p6 = tmp / "bad_mask.json"
            p6.write_text(json.dumps(bad_mask), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                load_paramecium_lock(p6)

    def test_03_scaffold_normalization_and_fail_closed_checks(self) -> None:
        dev_num = self.sample_dev.split("_")[1]
        vault_num = self.sample_vault.split("_")[1]

        for variant in (
            f"scaffold_{dev_num}",
            f"scaffold51_{dev_num}",
            f"scaffold_{dev_num}_with_IES",
            f"scaffold51_{dev_num}_with_IES",
        ):
            self.assertEqual(normalize_scaffold_name(variant), self.sample_dev)
            self.assertTrue(is_dev_scaffold(variant, self.lock))
            self.assertEqual(assert_dev_scaffold_only(variant, self.lock), self.sample_dev)

        for variant in (
            f"scaffold_{vault_num}",
            f"scaffold51_{vault_num}",
            f"scaffold_{vault_num}_with_IES",
            f"scaffold51_{vault_num}_with_IES",
        ):
            self.assertFalse(is_dev_scaffold(variant, self.lock))
            with self.assertRaises(PermissionError):
                assert_dev_scaffold_only(variant, self.lock)

        for unknown in ("chr1", "scaffold_99999", f"scaffold51_{dev_num}_extra", "CAAB01000001.1"):
            self.assertFalse(is_dev_scaffold(unknown, self.lock))
            with self.assertRaises(PermissionError):
                assert_dev_scaffold_only(unknown, self.lock)

        unsealed = dict(self.lock, vault_final_sealed=False)
        with self.assertRaises(PermissionError):
            assert_dev_scaffold_only(self.sample_dev, unsealed)

        self.assertEqual(extract_scaffold_from_ies_id(f"IESPGM.PTET51.1.{vault_num}.12345"), self.sample_vault)
        self.assertIsNone(extract_scaffold_from_ies_id(f"evil_scaffold_{dev_num}_spoof"))

    def test_04_filter_gff3_to_dev_only_and_oracle_fail(self) -> None:
        dev_num = self.sample_dev.split("_")[1]
        dev2_num = self.sample_dev_2.split("_")[1]
        vault_num = self.sample_vault.split("_")[1]

        gff_lines = [
            "##gff-version 3",
            f"##sequence-region scaffold51_{dev_num}_with_IES 1 50000",
            f"##sequence-region scaffold51_{vault_num}_with_IES 1 40000",
            f"scaffold51_{dev_num}_with_IES\tParTIES\tinternal_eliminated_sequence\t100\t150\t.\t+\t.\tID=IESPGM.PTET51.1.{dev_num}.100",
            f"scaffold51_{vault_num}_with_IES\tParTIES\tinternal_eliminated_sequence\t200\t260\t.\t+\t.\tID=IESPGM.PTET51.1.{vault_num}.200",
            f"scaffold_{dev2_num}\tParTIES\tinternal_eliminated_sequence\t300\t340\t.\t-\t.\tID=IESPGM.PTET51.1.{dev2_num}.300",
            "unknown_contig_1\tParTIES\tinternal_eliminated_sequence\t10\t40\t.\t+\t.\tID=IES.UNKNOWN.1",
            "malformed_line_few_cols\t1\t2",
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            src = tmp / "all_ies.gff3"
            dst = tmp / "dev_ies.gff3"
            src.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

            res = filter_gff3_to_dev_only(src, dst, self.lock)
            self.assertEqual(res["dev_records"], 2)
            self.assertEqual(res["vault_dropped"], 1)
            self.assertEqual(res["other_dropped"], 2)
            self.assertEqual(res["dst_sha256"], sha256_file(dst))
            out_txt = dst.read_text(encoding="utf-8")
            self.assertIn(f"scaffold51_{dev_num}_with_IES", out_txt)
            self.assertNotIn(f"scaffold51_{vault_num}", out_txt)

            # Gzip input support
            src_gz = tmp / "all_ies.gff3.gz"
            dst2 = tmp / "dev_ies_from_gz.gff3"
            with gzip.open(src_gz, "wt", encoding="utf-8") as fh:
                fh.write("\n".join(gff_lines) + "\n")
            res_gz = filter_gff3_to_dev_only(src_gz, dst2, self.lock)
            self.assertEqual(res_gz["dst_sha256"], res["dst_sha256"])

            # Oracle-fail: DEV scaffold col 0 with spoofed VAULT_FINAL ID in col 8
            spoof_src = tmp / "spoof.gff3"
            spoof_dst = tmp / "spoof_out.gff3"
            spoof_src.write_text(
                f"scaffold51_{dev_num}_with_IES\tParTIES\tinternal_eliminated_sequence\t100\t150\t.\t+\t.\tID=IESPGM.PTET51.1.{vault_num}.999\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                filter_gff3_to_dev_only(spoof_src, spoof_dst, self.lock)
            self.assertFalse(spoof_dst.exists())

    def test_05_write_dev_bed_from_fasta_index(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fai = tmp / "ptet_mac_with_ies.fa.fai"
            bed = tmp / "dev_scaffolds.bed"
            lines = []
            for idx, s in enumerate(self.lock["dev_scaffolds"], start=1):
                n = s.split("_")[1]
                lines.append(f"scaffold51_{n}_with_IES\t{1000 + idx}\t0\t60\t61")
            for idx, s in enumerate(self.lock["vault_final_scaffolds"], start=1):
                n = s.split("_")[1]
                lines.append(f"scaffold51_{n}_with_IES\t{2000 + idx}\t0\t60\t61")
            lines.append("decoy_unplaced\t500\t0\t60\t61")
            fai.write_text("\n".join(lines) + "\n", encoding="utf-8")

            res = write_dev_bed_from_fasta_index(fai, bed, self.lock, require_all_dev_scaffolds=True)
            self.assertEqual(res["dev_scaffolds_written"], EXPECTED_DEV_COUNT)
            self.assertEqual(res["vault_skipped"], EXPECTED_VAULT_COUNT)
            self.assertEqual(res["other_skipped"], 1)
            self.assertEqual(res["dst_sha256"], sha256_file(bed))

            bed_lines = [ln for ln in bed.read_text(encoding="utf-8").splitlines() if ln.strip()]
            self.assertEqual(len(bed_lines), EXPECTED_DEV_COUNT)
            for ln in bed_lines:
                scaf, start, end = ln.split("\t")
                self.assertEqual(start, "0")
                self.assertTrue(int(end) > 0)
                self.assertTrue(is_dev_scaffold(scaf, self.lock))

            # Oracle-fail: incomplete .fai rejected when require_all_dev_scaffolds=True
            short_fai = tmp / "short.fa.fai"
            short_fai.write_text("\n".join(lines[1:]) + "\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                write_dev_bed_from_fasta_index(short_fai, tmp / "short.bed", self.lock, require_all_dev_scaffolds=True)

    def test_06_verify_table_dev_only_plain_gz_and_oracle_fail(self) -> None:
        dev_num = self.sample_dev.split("_")[1]
        vault_num = self.sample_vault.split("_")[1]

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            clean_tsv = tmp / "miret_dev.tsv"
            clean_tsv.write_text(
                "ID\tSEQUENCE_NAME\tIES_PLUS\tIES_MINUS\n"
                f"IESPGM.PTET51.1.{dev_num}.100\tscaffold51_{dev_num}_with_IES\t12\t88\n",
                encoding="utf-8",
            )
            res = verify_table_dev_only(clean_tsv, "SEQUENCE_NAME", self.lock)
            self.assertTrue(res["verified_dev_only"])
            self.assertEqual(res["rows_checked"], 1)
            self.assertEqual(res["vault_rows_found"], 0)

            # Gzip clean table + IES-ID-only scaffold_col
            clean_gz = tmp / "miret_id_only.tsv.gz"
            with gzip.open(clean_gz, "wt", encoding="utf-8") as fh:
                fh.write(f"ID\tSCORE\nIESPGM.PTET51.1.{dev_num}.250\t0.15\n")
            res_id = verify_table_dev_only(clean_gz, "ID", self.lock)
            self.assertEqual(res_id["rows_checked"], 1)

            # Headerless integer-indexed table
            headerless = tmp / "depth_dev.tsv"
            headerless.write_text(f"scaffold51_{dev_num}\t100\t45\n", encoding="utf-8")
            res_int = verify_table_dev_only(headerless, 0, self.lock)
            self.assertEqual(res_int["rows_checked"], 1)

            # Oracle-fail (a): VAULT_FINAL scaffold leaks into plain table
            leaky_tsv = tmp / "leaky.tsv"
            leaky_tsv.write_text(
                "ID\tSEQUENCE_NAME\tIES_PLUS\n"
                f"IESPGM.PTET51.1.{dev_num}.100\tscaffold51_{dev_num}_with_IES\t10\n"
                f"IESPGM.PTET51.1.{vault_num}.200\tscaffold51_{vault_num}_with_IES\t5\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                verify_table_dev_only(leaky_tsv, "SEQUENCE_NAME", self.lock)

            # Oracle-fail (b): VAULT_FINAL scaffold leaks into .gz table
            leaky_gz = tmp / "leaky.tsv.gz"
            with gzip.open(leaky_gz, "wt", encoding="utf-8") as fh:
                fh.write(leaky_tsv.read_text(encoding="utf-8"))
            with self.assertRaises(PermissionError):
                verify_table_dev_only(leaky_gz, "SEQUENCE_NAME", self.lock)

            # Oracle-fail (c): DEV scaffold column but VAULT_FINAL IES ID in ID column
            spoof_ies = tmp / "spoof_ies.tsv"
            spoof_ies.write_text(
                "ID\tSEQUENCE_NAME\tIES_PLUS\n"
                f"IESPGM.PTET51.1.{vault_num}.300\tscaffold51_{dev_num}_with_IES\t7\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                verify_table_dev_only(spoof_ies, "SEQUENCE_NAME", self.lock)

            # Oracle-fail (d): spoofed unknown scaffold name
            spoof_scaf = tmp / "spoof_scaf.tsv"
            spoof_scaf.write_text(f"SEQUENCE_NAME\tVAL\nevil_scaffold_{dev_num}_fake\t1\n", encoding="utf-8")
            with self.assertRaises(PermissionError):
                verify_table_dev_only(spoof_scaf, "SEQUENCE_NAME", self.lock)

    def test_07_verify_zero_vault_in_bam_header_or_reads(self) -> None:
        dev_num = self.sample_dev.split("_")[1]
        vault_num = self.sample_vault.split("_")[1]

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fake_bam = tmp / "dev_filtered.bam"
            fake_bam.write_bytes(b"FAKEBAM")

            # Clean post-`samtools view -L` idxstats: VAULT in @SQ header but 0/0 reads
            clean_idx = (
                f"scaffold51_{dev_num}_with_IES\t50000\t12345\t4\n"
                f"scaffold51_{vault_num}_with_IES\t40000\t0\t0\n"
                "*\t0\t0\t99\n"
            )
            st_ok = _write_fake_samtools(tmp / "samtools_ok", clean_idx, 0)
            res = verify_zero_vault_in_bam_header_or_reads(fake_bam, self.lock, samtools_bin=str(st_ok))
            self.assertTrue(res["verified_zero_vault_reads"])
            self.assertEqual(res["dev_mapped_reads"], 12345)
            self.assertEqual(res["vault_contigs_in_header"], 1)
            self.assertEqual(res["vault_mapped_reads"], 0)
            self.assertEqual(res["vault_unmapped_placed_reads"], 0)

            # Strict header check rejects VAULT contig even with 0 reads
            with self.assertRaises(PermissionError):
                verify_zero_vault_in_bam_header_or_reads(
                    fake_bam, self.lock, samtools_bin=str(st_ok), require_zero_vault_in_header=True
                )

            # Oracle-fail: 1 mapped read on VAULT_FINAL scaffold
            leak_mapped = (
                f"scaffold51_{dev_num}_with_IES\t50000\t100\t0\n"
                f"scaffold51_{vault_num}_with_IES\t40000\t1\t0\n"
            )
            st_leak1 = _write_fake_samtools(tmp / "samtools_leak1", leak_mapped, 0)
            with self.assertRaises(PermissionError):
                verify_zero_vault_in_bam_header_or_reads(fake_bam, self.lock, samtools_bin=str(st_leak1))

            # Oracle-fail: 1 unmapped-placed mate on VAULT_FINAL scaffold
            leak_unmapped = (
                f"scaffold51_{dev_num}_with_IES\t50000\t100\t0\n"
                f"scaffold51_{vault_num}_with_IES\t40000\t0\t1\n"
            )
            st_leak2 = _write_fake_samtools(tmp / "samtools_leak2", leak_unmapped, 0)
            with self.assertRaises(PermissionError):
                verify_zero_vault_in_bam_header_or_reads(fake_bam, self.lock, samtools_bin=str(st_leak2))

            # Oracle-fail: unknown contig in BAM
            unknown_idx = "chr_mystery\t1000\t0\t0\n"
            st_unk = _write_fake_samtools(tmp / "samtools_unk", unknown_idx, 0)
            with self.assertRaises(PermissionError):
                verify_zero_vault_in_bam_header_or_reads(fake_bam, self.lock, samtools_bin=str(st_unk))

            # Oracle-fail: samtools returns non-zero exit code
            st_fail = _write_fake_samtools(tmp / "samtools_fail", "", 1)
            with self.assertRaises(RuntimeError):
                verify_zero_vault_in_bam_header_or_reads(fake_bam, self.lock, samtools_bin=str(st_fail))

    def test_08_zero_ast_asserts_and_loc_ceiling(self) -> None:
        for py_path in (GUARD_MOD_PATH, INIT_MOD_PATH, TEST_MOD_PATH):
            tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
            assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(assert_nodes), 0, f"AST assert found in {py_path}")
        guard_lines = GUARD_MOD_PATH.read_text(encoding="utf-8").splitlines()
        self.assertLessEqual(len(guard_lines), 400, f"exp_b_guard.py exceeded 400 LOC: {len(guard_lines)}")


if __name__ == "__main__":
    unittest.main()
