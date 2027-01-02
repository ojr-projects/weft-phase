"""Unit tests for blinded Stage-1 DEV IES nuisance covariate builder (`stage1_build_dev_covariates.py`).

Zero AST `assert` statements (`python3 -O` safe).
"""
from __future__ import annotations

import ast
import gzip
import tempfile
import unittest
from pathlib import Path

from investigations.tree_of_life.paramecium_exp_b import stage1_build_dev_covariates as cov
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    load_paramecium_lock,
    verify_table_dev_only,
)


class TestParameciumExpBCovariates(unittest.TestCase):
    """Verify TAYAGYNR, coding-frame symmetry, isolation math, composition, and VAULT_FINAL guards."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.lock = load_paramecium_lock()

    def test_zero_ast_asserts_and_loc_ceiling(self) -> None:
        mod_path = Path(cov.__file__).resolve()
        test_path = Path(__file__).resolve()
        for p in (mod_path, test_path):
            src = p.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(p))
            n_asserts = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            self.assertEqual(n_asserts, 0, f"Found {n_asserts} AST assert(s) in {p}")
        mod_loc = len(mod_path.read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(mod_loc, 650, f"stage1_build_dev_covariates.py exceeded 650 LOC: {mod_loc}")

    def test_tayagynr_terminal_motif_scoring_left_and_right(self) -> None:
        # Left perfect 8/8: TATAGTAA (T,A,Y=T,A,G,Y=T,N=A,R=A)
        # Right perfect 8/8 inward: TATAGCGA -> RC = TCGCTATA -> last 6 bp before right TA = "TCGCTA"
        ies_perfect = "TATAGTAA" + "CCCCCCCCCC" + "TCGCTA"
        l_sc, r_sc, m_sc = cov.score_ies_terminal_motifs(ies_perfect)
        self.assertEqual(l_sc, 8)
        self.assertEqual(r_sc, 8)
        self.assertAlmostEqual(m_sc, 8.0, places=9)

        # Verify right end uses `rc(ies_seq[-6:] + "TA")`, NOT `rc(ies_seq[-8:])`:
        # Right inward = T A G(bad Y) G(bad A) C(bad G) A(bad Y) T(N ok) C(bad R) -> 3/8 (only T, A, N match)
        bad_right_rc = cov.reverse_complement("TAGGCATC")  # "GATGCCTA" -> last 6 bp = "GATGCC"
        self.assertTrue(bad_right_rc.endswith("TA"))
        ies_asym = "TATAGTAA" + "CCCCCCCCCC" + bad_right_rc[:-2]
        l2, r2, m2 = cov.score_ies_terminal_motifs(ies_asym)
        self.assertEqual(l2, 8)
        self.assertEqual(r2, 3)
        self.assertAlmostEqual(m2, 5.5, places=9)

        # Non-TA start and short sequence fail closed
        with self.assertRaises(ValueError):
            cov.score_ies_terminal_motifs("CGTAGTAACCCCCCCCCC")
        with self.assertRaises(ValueError):
            cov.score_ies_terminal_motifs("TATAGTA")

    def test_coding_context_and_strand_symmetric_frame_math(self) -> None:
        # Construct a + strand gene and its exact reverse-complement on - strand (1-based length 200)
        # + strand gene: [10, 100], exon1 [10, 40], exon2 [61, 100], intron [41, 60]
        #   5'-UTR [10, 19], CDS1 [20, 40] (len 21, phase 0 -> ends complete codon),
        #   CDS2 [61, 90] (len 30, phase 0), 3'-UTR [91, 100].
        # Also test non-zero phase: CDS_a [120, 140] (+, phase 1 -> first full codon at 121)
        gff_text = "\n".join([
            "##gff-version 3",
            "scaffold51_1\tEuGene\tgene\t10\t100\t.\t+\t.\tID=G1",
            "scaffold51_1\tEuGene\texon\t10\t40\t.\t+\t.\tID=E1;Parent=T1",
            "scaffold51_1\tEuGene\texon\t61\t100\t.\t+\t.\tID=E2;Parent=T1",
            "scaffold51_1\tEuGene\tCDS\t20\t40\t.\t+\t0\tID=C1;Parent=T1",
            "scaffold51_1\tEuGene\tCDS\t61\t90\t.\t+\t0\tID=C2;Parent=T1",
            "scaffold51_1\tEuGene\tgene\t120\t145\t.\t+\t.\tID=G2",
            "scaffold51_1\tEuGene\texon\t120\t145\t.\t+\t.\tID=E3;Parent=T2",
            "scaffold51_1\tEuGene\tCDS\t120\t145\t.\t+\t1\tID=C3;Parent=T2",
            # Minus strand mirror of [20, 40] on a 200-bp contig: [201-40, 201-20] = [161, 181]
            "scaffold51_1\tEuGene\tgene\t161\t190\t.\t-\t.\tID=G3",
            "scaffold51_1\tEuGene\texon\t161\t190\t.\t-\t.\tID=E4;Parent=T3",
            "scaffold51_1\tEuGene\tCDS\t161\t181\t.\t-\t0\tID=C4;Parent=T3",
            # VAULT_FINAL scaffold MUST be skipped at line 1
            "scaffold51_3\tEuGene\tgene\t1\t500\t.\t+\t.\tID=G_VAULT",
            "scaffold51_3\tEuGene\tCDS\t10\t400\t.\t+\t0\tID=C_VAULT;Parent=T_VAULT",
        ]) + "\n"

        with tempfile.TemporaryDirectory() as td:
            gp = Path(td) / "annot.gff3"
            gp.write_text(gff_text, encoding="utf-8")
            idx, stats = cov.parse_dev_gene_annotation_gff3(gp, self.lock)

        self.assertNotIn("scaffold_3", idx)
        self.assertEqual(stats["vault_features_skipped"], 2)
        self.assertIn("scaffold_1", idx)

        # Intergenic, 5'-UTR, CDS frames 0/1/2, intron, 3'-UTR
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 3, idx), (0, 0, 0, 1, -1))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 12, idx), (0, 0, 1, 0, -1))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 20, idx), (1, 0, 0, 0, 0))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 21, idx), (1, 0, 0, 0, 1))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 22, idx), (1, 0, 0, 0, 2))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 50, idx), (0, 1, 0, 0, -1))
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 95, idx), (0, 0, 1, 0, -1))

        # Non-zero phase (+ strand phase=1 at CDS [120, 145]): 120 -> frame 2, 121 -> frame 0, 122 -> frame 1
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 120, idx)[4], 2)
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 121, idx)[4], 0)
        self.assertEqual(cov.classify_ies_coding_context("scaffold_1", 122, idx)[4], 1)

        # Exact reverse-complement strand symmetry for TA at [pos, pos+1]:
        # On 200-bp contig, + strand TA [p, p+1] maps to - strand TA [200-p, 201-p] (so mac_pos_rc = 200 - p).
        for p in range(20, 39):
            fr_plus = cov.classify_ies_coding_context("scaffold_1", p, idx)[4]
            fr_minus = cov.classify_ies_coding_context("scaffold_1", 200 - p, idx)[4]
            self.assertEqual(fr_plus, fr_minus, f"Strand symmetry broken at +pos={p} vs -pos={200 - p}")

    def test_neighbor_distances_and_is_long_isolated_300(self) -> None:
        rows = [
            {"ies_id": "A", "scaffold": "scaffold_1", "mac_pos": 1000, "ies_len": 300},
            {"ies_id": "B", "scaffold": "scaffold_1", "mac_pos": 1250, "ies_len": 350},  # dist 250 -> NOT > 250
            {"ies_id": "C", "scaffold": "scaffold_1", "mac_pos": 1501, "ies_len": 300},  # dist_prev 251, no next -> isolated!
            {"ies_id": "D", "scaffold": "scaffold_2", "mac_pos": 500, "ies_len": 299},   # sole IES but len < 300 -> 0
            {"ies_id": "E", "scaffold": "scaffold_4", "mac_pos": 500, "ies_len": 300},   # sole IES and len >= 300 -> 1
        ]
        cov.compute_neighbor_distances_and_isolation(rows)
        by_id = {r["ies_id"]: r for r in rows}
        self.assertIsNone(by_id["A"]["dist_prev_ies_mac"])
        self.assertEqual(by_id["A"]["dist_next_ies_mac"], 250)
        self.assertEqual(by_id["A"]["min_neighbor_dist_mac"], 250)
        self.assertEqual(by_id["A"]["is_long_isolated_300"], 0)
        self.assertEqual(by_id["B"]["min_neighbor_dist_mac"], 250)
        self.assertEqual(by_id["B"]["is_long_isolated_300"], 0)
        self.assertEqual(by_id["C"]["dist_prev_ies_mac"], 251)
        self.assertIsNone(by_id["C"]["dist_next_ies_mac"])
        self.assertEqual(by_id["C"]["min_neighbor_dist_mac"], 251)
        self.assertEqual(by_id["C"]["is_long_isolated_300"], 1)
        self.assertIsNone(by_id["D"]["min_neighbor_dist_mac"])
        self.assertEqual(by_id["D"]["is_long_isolated_300"], 0)
        self.assertIsNone(by_id["E"]["min_neighbor_dist_mac"])
        self.assertEqual(by_id["E"]["is_long_isolated_300"], 1)

    def test_flank_and_body_composition_no_synthetic_junction_3mers(self) -> None:
        # Left 75 bp = all 'A', TA at pos 76..77, right 75 bp = all 'G'
        # Distinct 3-mers strictly within left ("AAA") and right ("GGG") = 2 (no "AAG"/"AGG" junction artifacts!)
        mac_seq = ("A" * 75) + "TA" + ("G" * 75)
        ies_seq = "TA" + ("C" * 18)  # 20 bp, 18/20 GC = 0.90
        comp = cov.compute_flank_and_body_composition(mac_seq, 76, ies_seq, flank_bp=75)
        self.assertAlmostEqual(comp["mac_flank_gc"], 0.5, places=9)
        self.assertAlmostEqual(comp["mac_flank_at_frac"], 0.5, places=9)
        self.assertEqual(comp["mac_flank_g_count"], 75)
        self.assertAlmostEqual(comp["ies_body_gc"], 0.9, places=9)
        self.assertAlmostEqual(comp["gc_step_inward"], 0.4, places=9)
        self.assertEqual(comp["mac_flank_distinct_3mer"], 2)

        with self.assertRaises(ValueError):
            cov.compute_flank_and_body_composition(mac_seq, 75, ies_seq, flank_bp=75)

    def test_vault_final_rejection_and_blinding_guards(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. VAULT_FINAL row in MAC/MIC GFF3 -> immediate PermissionError
            mac_gff = root / "mac.gff3"
            mic_gff = root / "mic.gff3"
            seq28 = "TATAGTAACCCCCCCCCCAAAATCGCTA"
            mac_gff.write_text(
                f"##gff-version 3\nscaffold51_3\tMICA\tinternal_eliminated_sequence\t100\t100\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.3.100;sequence={seq28}\n",
                encoding="utf-8",
            )
            mic_gff.write_text(
                f"##gff-version 3\nscaffold51_3_with_IES\tMICA\tinternal_eliminated_sequence\t100\t127\t.\t.\t.\t"
                f"ID=IESPGM.PTET51.1.3.100;sequence={seq28}\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                cov.load_dev_ies_coordinates(mac_gff, mic_gff, self.lock)

            # 2. VAULT_FINAL row in dev_flank_coverage.tsv.gz -> immediate PermissionError
            b1 = root / "b1"
            for acc in cov.ALL8_RUNS:
                rd = b1 / acc
                rd.mkdir(parents=True, exist_ok=True)
                with gzip.open(rd / f"{acc}.dev_flank_coverage.tsv.gz", "wt", encoding="utf-8") as fh:
                    fh.write("ies_id\tscaffold\tleft_flank_depth\tright_flank_depth\tmean_flank_depth\tcallable_ge_10x\n")
                    fh.write("IESPGM.PTET51.1.3.100\tscaffold51_3_with_IES\t50.0\t50.0\t50.0\t1\n")
            with self.assertRaises(PermissionError):
                cov.load_dev_flank_coverage(b1, {"IESPGM.PTET51.1.3.100"}, self.lock)

            # 3. Epigenetic table skips VAULT_FINAL rows, preserves NA, excludes ISWI/ICOP
            epi_p = root / "epi.tab.gz"
            with gzip.open(epi_p, "wt", encoding="utf-8") as fh:
                fh.write("ID\tEZL1\tDCL2/3\tDCL5\tDCL2/3/5\tPTCAF1\tNOWA1/2_a\tNOWA1/2_b\tTFIIS4\tPGM\tISWI_a\tICOP1\n")
                fh.write("IESPGM.PTET51.1.3.100\t0.5\t0.1\t0.2\t0.3\t0.4\t0.5\t0.6\t0.7\t0.8\t0.99\t0.99\n")
                fh.write("IESPGM.PTET51.1.1.1964\tNA\t0.12\t0.0\t0.25\t0.3\t0.4\t0.5\t0.6\t0.85\t0.77\t0.88\n")
            epi_map, epi_stats = cov.load_epigenetic_pathways_dev_only(
                epi_p, {"IESPGM.PTET51.1.1.1964"}, self.lock
            )
            self.assertEqual(epi_stats["vault_rows_skipped"], 1)
            self.assertNotIn("IESPGM.PTET51.1.3.100", epi_map)
            self.assertEqual(epi_map["IESPGM.PTET51.1.1.1964"]["epi_irs_ezl1"], "NA")
            self.assertEqual(epi_map["IESPGM.PTET51.1.1.1964"]["epi_irs_dcl23"], "0.120000")
            for k in epi_map["IESPGM.PTET51.1.1.1964"]:
                self.assertNotIn("iswi", k.lower())
                self.assertNotIn("icop", k.lower())

            # 4. verify_table_dev_only rejects VAULT_FINAL row in covariate TSV
            bad_tsv = root / "bad_cov.tsv.gz"
            with gzip.open(bad_tsv, "wt", encoding="utf-8") as fh:
                fh.write("ies_id\tscaffold\nIESPGM.PTET51.1.7.9075\tscaffold_7\n")
            with self.assertRaises(PermissionError):
                verify_table_dev_only(bad_tsv, "scaffold", self.lock, ies_id_col="ies_id")


if __name__ == "__main__":
    unittest.main()
