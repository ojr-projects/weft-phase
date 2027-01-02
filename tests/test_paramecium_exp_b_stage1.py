"""Unit tests for blinded Stage-1 Order-1 Paramecium Exp B B0-rep & MILORD audit.

Zero AST assert statements anywhere in this test module (python3 -O safe).
Tests:
1. AST hygiene (0 asserts in stage1 script and test module, <= 650 LOC, zero 10.3bp scoring tokens).
2. Line-1 VAULT_FINAL guard oracle-fail on injected VAULT_FINAL rows in MIRET, MILORD,
   DEV IES reference GFF3, and flank coverage tables.
3. Between-replicate binomial overdispersion estimator (pure binomial null phi ~ 1.0,
   known overdispersion phi > 1, and exact recovery of global replicate logit shift).
4. Delta-IRS, empirical logit, Pearson/Spearman tie-handling, and Kish N_eff math.
5. MILORD GFF3 parser and canonical/microhomology/alternative-boundary/cryptic classifier.
"""
from __future__ import annotations

import ast
import gzip
import math
import random
import tempfile
import unittest
from pathlib import Path

from investigations.tree_of_life.paramecium_exp_b import exp_b_guard
from investigations.tree_of_life.paramecium_exp_b import stage1_b0rep_concordance as s1

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "paramecium_exp_b" / "stage1_b0rep_concordance.py"
TEST_PATH = Path(__file__).resolve()


class TestStage1HygieneAndBlinding(unittest.TestCase):
    """Verify zero AST asserts, <= 650 LOC, and strict Order-1 blinding."""

    def test_zero_ast_asserts_and_loc_cap(self) -> None:
        for path in (SCRIPT_PATH, TEST_PATH):
            src = path.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(path))
            n_asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
            self.assertEqual(n_asserts, 0, f"Found {n_asserts} AST assert(s) in {path}")
        loc = len(SCRIPT_PATH.read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(loc, 650, f"stage1_b0rep_concordance.py LOC={loc} exceeds 650 cap")

    def test_no_10_3bp_sequence_scoring_imports_or_fasta_reads(self) -> None:
        src = SCRIPT_PATH.read_text(encoding="utf-8").lower()
        for forbidden in ("ptetraurelia_mac_51.fa", "slepian", "s_cross", "phase_score", "10.3bp_score"):
            self.assertNotIn(forbidden, src)


class TestVaultGuardOracleFail(unittest.TestCase):
    """Oracle-fail tests proving every parser aborts on injected VAULT_FINAL rows."""

    def setUp(self) -> None:
        self.lock = exp_b_guard.load_paramecium_lock()
        self.dev_scaf = "scaffold51_1"       # canonical scaffold_1 -> DEV
        self.vault_scaf = "scaffold51_3"     # canonical scaffold_3 -> VAULT_FINAL
        self.assertIn("scaffold_1", self.lock["dev_scaffold_set"])
        self.assertIn("scaffold_3", self.lock["vault_final_scaffold_set"])

    def test_miret_parser_blocks_injected_vault_scaffold_and_vault_ies_id(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p1 = Path(td) / "vault_scaf.MIRET.tab.gz"
            with gzip.open(p1, "wt", encoding="utf-8") as fh:
                fh.write("ID\tSEQ_ID\tSUPPORT_IES\tSUPPORT_MAC\n")
                fh.write("IESPGM.PTET51.1.1.100\tscaffold51_1\t2\t18\n")
                fh.write("IESPGM.PTET51.1.3.200\tscaffold51_3\t5\t15\n")
            with self.assertRaises(PermissionError):
                s1.parse_miret_tab_dev_only(p1, self.lock)

            # Disguised VAULT IES ID placed on a DEV SEQ_ID column must also abort
            p2 = Path(td) / "vault_id_spoof.MIRET.tab.gz"
            with gzip.open(p2, "wt", encoding="utf-8") as fh:
                fh.write("ID\tSEQ_ID\tSUPPORT_IES\tSUPPORT_MAC\n")
                fh.write("IESPGM.PTET51.1.3.200\tscaffold51_1\t5\t15\n")
            with self.assertRaises(PermissionError):
                s1.parse_miret_tab_dev_only(p2, self.lock)

    def test_milord_parser_blocks_injected_vault_row(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "vault.MILORD.gff3.gz"
            with gzip.open(p, "wt", encoding="utf-8") as fh:
                fh.write("##gff-version 3\n")
                fh.write("scaffold51_3_with_IES\tMILORD\tinternal_eliminated_sequence\t100\t127\t.\t.\t.\tID=M.3.100.127;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=3\n")
            with self.assertRaises(PermissionError):
                s1.parse_milord_gff3_dev_only(p, self.lock, {}, {}, {"scaffold_1": "comp_1"})

    def test_dev_ies_ref_and_flank_cov_block_injected_vault_row(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p_ref = Path(td) / "vault_ref.gff3"
            p_ref.write_text(
                "##gff-version 3\n"
                "scaffold51_3_with_IES\tMICA\tinternal_eliminated_sequence\t100\t127\t.\t.\t.\tID=IESPGM.PTET51.1.3.100;sequence=TATTTTT\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                s1.load_dev_ies_reference(p_ref, self.lock)

            p_cov = Path(td) / "vault_cov.tsv.gz"
            with gzip.open(p_cov, "wt", encoding="utf-8") as fh:
                fh.write("ies_id\tscaffold\tleft_flank_depth\tright_flank_depth\tmean_flank_depth\tcallable_ge_10x\n")
                fh.write("IESPGM.PTET51.1.3.100\tscaffold51_3_with_IES\t50.0\t50.0\t50.0\t1\n")
            with self.assertRaises(PermissionError):
                s1.parse_dev_flank_coverage_dev_only(p_cov, self.lock)


class TestOverdispersionAndConcordanceMath(unittest.TestCase):
    """Verify between-replicate binomial overdispersion, logit shift, correlation, and Kish N_eff."""

    def test_pure_binomial_null_gives_phi_near_one(self) -> None:
        rng = random.Random(20270102)
        n_loci = 2500
        k1, n1, k2, n2 = [], [], [], []
        for _ in range(n_loci):
            p = rng.uniform(0.1, 0.7)
            m1, m2 = 60, 80
            a1 = sum(1 for _ in range(m1) if rng.random() < p)
            a2 = sum(1 for _ in range(m2) if rng.random() < p)
            k1.append(a1)
            n1.append(m1)
            k2.append(a2)
            n2.append(m2)
        res = s1.compute_between_replicate_overdispersion(k1, n1, k2, n2, min_depth=10)
        self.assertGreater(res["n_informative_loci"], 2400)
        self.assertAlmostEqual(res["phi_rep_pearson_raw"], 1.0, delta=0.10)
        self.assertAlmostEqual(res["phi_rep_pearson_finitesample"], 1.0, delta=0.10)
        self.assertAlmostEqual(res["global_rep2_minus_rep1_logit_shift"], 0.0, delta=0.05)
        self.assertAlmostEqual(res["phi_rep_after_global_logit_shift"], 1.0, delta=0.10)

    def test_global_logit_shift_recovery_and_excess_overdispersion(self) -> None:
        rng = random.Random(77)
        true_delta = 0.65
        k1, n1, k2, n2 = [], [], [], []
        for _ in range(2000):
            eta1 = rng.uniform(-1.5, 1.0)
            p1 = 1.0 / (1.0 + math.exp(-eta1))
            p2 = 1.0 / (1.0 + math.exp(-(eta1 + true_delta)))
            m1, m2 = 80, 80
            k1.append(sum(1 for _ in range(m1) if rng.random() < p1))
            n1.append(m1)
            k2.append(sum(1 for _ in range(m2) if rng.random() < p2))
            n2.append(m2)
        res = s1.compute_between_replicate_overdispersion(k1, n1, k2, n2, min_depth=10)
        # Raw phi is inflated by the global shift; shift-adjusted phi returns to ~1.0!
        self.assertGreater(res["phi_rep_pearson_raw"], 3.0)
        self.assertAlmostEqual(res["global_rep2_minus_rep1_logit_shift"], true_delta, delta=0.05)
        self.assertAlmostEqual(res["phi_rep_after_global_logit_shift"], 1.0, delta=0.10)

        # Now inject genuine locus-level extra-binomial noise: shift-adjusted phi must stay >> 1
        k1_od, n1_od, k2_od, n2_od = [], [], [], []
        for _ in range(1500):
            eta = rng.uniform(-1.0, 1.0)
            p1 = 1.0 / (1.0 + math.exp(-(eta + rng.gauss(0.0, 0.5))))
            p2 = 1.0 / (1.0 + math.exp(-(eta + rng.gauss(0.0, 0.5))))
            m = 80
            k1_od.append(sum(1 for _ in range(m) if rng.random() < p1))
            n1_od.append(m)
            k2_od.append(sum(1 for _ in range(m) if rng.random() < p2))
            n2_od.append(m)
        res_od = s1.compute_between_replicate_overdispersion(k1_od, n1_od, k2_od, n2_od, min_depth=10)
        self.assertGreater(res_od["phi_rep_after_global_logit_shift"], 3.5)

    def test_delta_irs_concordance_ties_and_kish_neff(self) -> None:
        xs = [0.0, 0.0, 0.2, 0.5, 0.9]
        ys = [0.0, 0.0, 0.3, 0.4, 0.95]
        c = s1.pearson_and_spearman(xs, ys)
        self.assertEqual(c["n"], 5)
        self.assertGreater(c["pearson_r"], 0.98)
        self.assertAlmostEqual(c["spearman_rho"], 1.0, places=6)
        self.assertAlmostEqual(s1.empirical_logit(0, 10), math.log(0.5 / 10.5), places=9)
        self.assertAlmostEqual(s1.kish_neff_from_counts({"a": 10, "b": 10, "c": 10}), 3.0, places=4)
        self.assertAlmostEqual(s1.kish_neff_from_counts({"a": 9, "b": 1}), 100.0 / 82.0, places=4)


class TestMilordClassifierAndParser(unittest.TestCase):
    """Verify MILORD GFF3 coordinate classification against canonical DEV IES intervals."""

    def setUp(self) -> None:
        self.lock = exp_b_guard.load_paramecium_lock()
        # Two canonical DEV IESs on scaffold_1: [100..159] (len 60) and [500..527] (len 28)
        self.scaf_ies = [(100, 159, "IESPGM.PTET51.1.1.100"), (500, 527, "IESPGM.PTET51.1.1.500")]
        self.starts = [100, 500]

    def test_all_milord_event_categories(self) -> None:
        cases = [
            ((100, 159), "canonical_exact", ("IESPGM.PTET51.1.1.100",)),
            ((101, 160), "canonical_microhomology_shift", ("IESPGM.PTET51.1.1.100",)),
            ((102, 161), "canonical_microhomology_shift", ("IESPGM.PTET51.1.1.100",)),
            ((100, 145), "alt_boundary_internal", ("IESPGM.PTET51.1.1.100",)),
            ((100, 185), "alt_boundary_external", ("IESPGM.PTET51.1.1.100",)),
            ((100, 157), "alt_boundary_short_shift_le2bp", ("IESPGM.PTET51.1.1.100",)),
            ((160, 195), "alt_boundary_adjacent_external", ("IESPGM.PTET51.1.1.100",)),
            ((115, 145), "partial_internal", ("IESPGM.PTET51.1.1.100",)),
            ((80, 180), "external_encompassing", ("IESPGM.PTET51.1.1.100",)),
            ((100, 527), "multi_ies_spanning_or_merged", ("IESPGM.PTET51.1.1.500", "IESPGM.PTET51.1.1.100")),
            ((90, 140), "other_overlapping_shifted", ("IESPGM.PTET51.1.1.100",)),
            ((800, 845), "cryptic_mac_deletion", ()),
        ]
        for (ms, me), exp_cat, exp_ids in cases:
            cat, cids = s1.classify_milord_record(ms, me, self.scaf_ies, self.starts)
            self.assertEqual(cat, exp_cat, f"Failed for {(ms, me)}: got {cat}")
            self.assertEqual(cids, exp_ids)

    def test_milord_gff3_parser_threshold_aggregation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "toy.MILORD.gff3.gz"
            with gzip.open(p, "wt", encoding="utf-8") as fh:
                fh.write("##gff-version 3\n")
                # Canonical exact (sv=10)
                fh.write("scaffold51_1_with_IES\tMILORD\tinternal_eliminated_sequence\t100\t159\t.\t.\t.\tID=M1;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=10;support_ref=5\n")
                # Canonical +1bp microhomology shift (sv=4)
                fh.write("scaffold51_1_with_IES\tMILORD\tinternal_eliminated_sequence\t101\t160\t.\t.\t.\tID=M2;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=4;support_ref=5\n")
                # Nontrivial internal alt boundary (sv=3) -> counted at >=1 and >=2, not >=5
                fh.write("scaffold51_1_with_IES\tMILORD\tinternal_eliminated_sequence\t100\t140\t.\t.\t.\tID=M3;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=3;support_ref=5\n")
                # Short 2bp TATA slippage (sv=6) -> in all_alt (>=1,2,5), NOT in nontrivial_alt!
                fh.write("scaffold51_1_with_IES\tMILORD\tinternal_eliminated_sequence\t500\t525\t.\t.\t.\tID=M4;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=6\n")
                # Cryptic MAC deletion (sv=2)
                fh.write("scaffold51_1_with_IES\tMILORD\tinternal_eliminated_sequence\t900\t935\t.\t.\t.\tID=M5;bounded_by_ta=TRUE;deletion_type=INTRA_CHR;support_variant=2\n")
            parsed = s1.parse_milord_gff3_dev_only(
                p, self.lock, {"scaffold_1": self.scaf_ies}, {"scaffold_1": self.starts}, {"scaffold_1": "comp_1"},
            )
            self.assertEqual(parsed["total_records"], 5)
            self.assertEqual(parsed["vault_final_rows_found"], 0)
            self.assertFalse(parsed["schema_audit"]["has_error_type_tag"])
            self.assertEqual(parsed["counts_by_thresh"][1]["canonical_exact"], 1)
            self.assertEqual(parsed["counts_by_thresh"][1]["canonical_microhomology_shift"], 1)
            self.assertEqual(parsed["counts_by_thresh"][2]["alt_boundary_internal"], 1)
            self.assertEqual(parsed["counts_by_thresh"][5].get("alt_boundary_internal", 0), 0)
            self.assertEqual(parsed["alt_all_loci"][2], {"IESPGM.PTET51.1.1.100", "IESPGM.PTET51.1.1.500"})
            self.assertEqual(parsed["alt_nt_loci"][2], {"IESPGM.PTET51.1.1.100"})
            self.assertEqual(parsed["alt_nt_loci"][5], set())
            self.assertEqual(parsed["counts_by_thresh"][2]["cryptic_mac_deletion"], 1)


if __name__ == "__main__":
    unittest.main()
