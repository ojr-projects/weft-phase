"""Unit tests for blinded Order-1 Paramecium Exp B flank geometry projector.

Zero AST `assert` statements (`python3 -O` safe).
"""
from __future__ import annotations

import ast
import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np

from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import load_paramecium_lock
from investigations.tree_of_life.paramecium_exp_b import stage1_flank_projector as fp
from investigations.tree_of_life.pos_lab.masking_gls import (
    PrefixSumMultiHoleGLS,
    base_coordinates,
    encode_sequence,
    holes_to_step_mask,
    mask_to_hole_runs,
    reverse_complement_sequence,
    step_coordinates,
)


def _rand_dna(rng: np.random.Generator, length: int, p_at: float = 0.72) -> str:
    probs = [0.5 * p_at, 0.5 * (1.0 - p_at), 0.5 * (1.0 - p_at), 0.5 * p_at]
    return "".join(rng.choice(["A", "C", "G", "T"], size=length, p=probs).tolist())


class TestParameciumExpBFlankProjector(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lock = load_paramecium_lock()
        cls.dev_scaf = sorted(cls.lock["dev_scaffold_set"])[0]
        cls.vault_scaf = sorted(cls.lock["vault_final_scaffold_set"])[0]
        cls.vault_num = int(cls.vault_scaf.split("_")[1])
        cls.dev_num = int(cls.dev_scaf.split("_")[1])

    def test_zero_ast_asserts_and_loc_ceiling(self) -> None:
        src_path = Path(fp.__file__).resolve()
        test_path = Path(__file__).resolve()
        src_lines = src_path.read_text(encoding="utf-8").splitlines()
        self.assertLessEqual(len(src_lines), 650, f"stage1_flank_projector.py LOC={len(src_lines)} > 650")
        for p in (src_path, test_path):
            tree = ast.parse(p.read_text(encoding="utf-8"))
            asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(asserts), 0, f"Found AST Assert nodes in {p.name}: {len(asserts)}")

    def test_mac_ies_reconstruction_ta_parity_and_corruption_failure(self) -> None:
        rng = np.random.default_rng(101)
        mac_list = list(_rand_dna(rng, 2000))
        # Place 2 TAs at 1-based positions 400 and 1200 (0-based 399 and 1199)
        for p0 in (399, 1199):
            mac_list[p0 : p0 + 2] = ["T", "A"]
        mac_seq = "".join(mac_list)
        ies1 = "TA" + _rand_dna(rng, 26)
        ies2 = "TA" + _rand_dna(rng, 318)  # L=320 >= 300, dist=800 > 250 -> long isolated!

        mac_gff = {
            self.dev_scaf: [
                {"ies_id": f"IESPGM.PTET51.1.{self.dev_num}.400", "scaffold": self.dev_scaf,
                 "start": 400, "end": 400, "sequence": ies1, "junction_seq": mac_seq[399 - 15 : 399 + 17]},
                {"ies_id": f"IESPGM.PTET51.1.{self.dev_num}.1200", "scaffold": self.dev_scaf,
                 "start": 1200, "end": 1200, "sequence": ies2, "junction_seq": mac_seq[1199 - 15 : 1199 + 17]},
            ]
        }
        mic_gff = {
            self.dev_scaf: [
                {"ies_id": f"IESPGM.PTET51.1.{self.dev_num}.400", "scaffold": self.dev_scaf,
                 "start": 400, "end": 400 + len(ies1) - 1, "sequence": ies1, "junction_seq": mac_seq[399 - 15 : 399 + 17]},
                {"ies_id": f"IESPGM.PTET51.1.{self.dev_num}.1200", "scaffold": self.dev_scaf,
                 "start": 1200 + len(ies1), "end": 1200 + len(ies1) + len(ies2) - 1,
                 "sequence": ies2, "junction_seq": mac_seq[1199 - 15 : 1199 + 17]},
            ]
        }
        mic_seqs, recs, summary = fp.reconstruct_dev_mac_with_ies({self.dev_scaf: mac_seq}, mac_gff, mic_gff, self.lock)
        self.assertEqual(summary["n_dev_ies_total"], 2)
        self.assertEqual(summary["left_ta_parity_exact"], 2)
        self.assertEqual(summary["right_ta_parity_exact"], 2)
        self.assertEqual(summary["mac_junction_32bp_exact_match"], 2)
        self.assertEqual(summary["n_long_isolated_300"], 1)
        self.assertFalse(recs[0]["is_long_isolated_300"])
        self.assertTrue(recs[0]["opposite_end_in_window"])
        self.assertTrue(recs[1]["is_long_isolated_300"])
        self.assertFalse(recs[1]["opposite_end_in_window"])
        self.assertEqual(len(mic_seqs[self.dev_scaf]), len(mac_seq) + len(ies1) + len(ies2))

        # Corrupt right TA on MAC -> must fail closed!
        bad_mac = mac_seq[:399] + "CG" + mac_seq[401:]
        with self.assertRaises(RuntimeError):
            fp.reconstruct_dev_mac_with_ies({self.dev_scaf: bad_mac}, mac_gff, mic_gff, self.lock)

    def test_rc_conjugacy_two_boundary_holes_and_flank_isolation(self) -> None:
        rng = np.random.default_rng(202)
        mac_list = list(_rand_dna(rng, 2500))
        # Close neighbors + short IES + long IES
        positions = [300, 340, 700, 1400]
        lengths = [28, 36, 46, 320]
        for p in positions:
            mac_list[p - 1 : p + 1] = ["T", "A"]
        mac_seq = "".join(mac_list)
        ies_seqs = ["TA" + _rand_dna(rng, lv - 2) for lv in lengths]

        mac_rows, mic_rows, cum = [], [], 0
        for p, seq in zip(positions, ies_seqs):
            iid = f"IESPGM.PTET51.1.{self.dev_num}.{p}"
            js = mac_seq[p - 16 : p + 16]
            mac_rows.append({"ies_id": iid, "scaffold": self.dev_scaf, "start": p, "end": p, "sequence": seq, "junction_seq": js})
            mic_rows.append({"ies_id": iid, "scaffold": self.dev_scaf, "start": p + cum, "end": p + cum + len(seq) - 1, "sequence": seq, "junction_seq": js})
            cum += len(seq)
        mic_seqs, recs, _ = fp.reconstruct_dev_mac_with_ies(
            {self.dev_scaf: mac_seq}, {self.dev_scaf: mac_rows}, {self.dev_scaf: mic_rows}, self.lock
        )
        grid = build_competitor_grid()
        gls_full = PrefixSumMultiHoleGLS(step_coordinates(fp.HALF_WIN, is_half=fp.IS_HALF), grid.freqs, taper="dpss", nw=1.0)
        mic_enc = encode_sequence(mic_seqs[self.dev_scaf])
        s0 = [r["mic_s0"] for r in recs]
        e0 = [r["mic_e0"] for r in recs]

        # 1. Exact RC-conjugacy (< 1e-12) on all 4 IESs (including close neighbors & short IESs)
        max_err = fp.verify_rc_conjugacy(mic_enc, s0, e0, gls_full, [0, 1, 2, 3])
        self.assertLess(max_err, 1e-12)

        # 2. Verify two-boundary hole merging on short IES 0 (L=28) with close neighbor IES 1
        holes_l0 = fp.collect_two_boundary_holes_for_end(0, "left", s0, e0)
        self.assertIn(fp.FOCAL_MOTIF_HOLE, holes_l0)
        self.assertIn((28.0 - 9.0, 28.0 + 2.0), holes_l0)
        self.assertGreaterEqual(len(holes_l0), 3)  # focal + opposite + neighbor!
        b148 = base_coordinates(fp.HALF_WIN, is_half=fp.IS_HALF)
        runs = mask_to_hole_runs(holes_to_step_mask(b148, holes_l0))
        self.assertGreaterEqual(len(runs), 2)
        for i in range(len(runs) - 1):
            self.assertLess(runs[i][1], runs[i + 1][0])

        # 3. Verify score_mac_flank_only is 100% invariant to mutating the entire IES interior!
        arr_orig, _ = fp.score_ies_catalog({self.dev_scaf: mac_seq}, mic_seqs, recs, grid.freqs, grid.f0_index)
        mut_mic = list(mic_seqs[self.dev_scaf])
        for r in recs:
            for k in range(r["mic_s0"] + 2, r["mic_e0"]):
                mut_mic[k] = "G" if mut_mic[k] != "G" else "C"
        arr_mut, _ = fp.score_ies_catalog(
            {self.dev_scaf: mac_seq}, {self.dev_scaf: "".join(mut_mic)}, recs, grid.freqs, grid.f0_index
        )
        self.assertEqual(float(np.max(np.abs(arr_orig["score_mac_flank_only"] - arr_mut["score_mac_flank_only"]))), 0.0)
        # Meanwhile primary two-boundary score DOES change on long IES 3 (uses unmasked IES interior)
        self.assertGreater(abs(float(arr_orig["score_primary_two_boundary"][3] - arr_mut["score_primary_two_boundary"][3])), 1e-4)

        # 4. Global RC invariance of score_mac_flank_only across entire scaffold
        rc_mac = reverse_complement_sequence(mac_seq)
        rc_mic = reverse_complement_sequence(mic_seqs[self.dev_scaf])
        n_mac, n_mic = len(mac_seq), len(mic_seqs[self.dev_scaf])
        rc_recs = []
        for r in reversed(recs):
            rc_recs.append({
                **r, "mac_p0": n_mac - r["mac_p0"] - 2, "mac_pos": n_mac - r["mac_p0"] - 1,
                "mic_s0": n_mic - r["mic_e0"] - 2, "mic_e0": n_mic - r["mic_s0"] - 2,
            })
        arr_rc, _ = fp.score_ies_catalog({self.dev_scaf: rc_mac}, {self.dev_scaf: rc_mic}, rc_recs, grid.freqs, grid.f0_index)
        self.assertLess(float(np.max(np.abs(arr_orig["score_mac_flank_only"][::-1] - arr_rc["score_mac_flank_only"]))), 1e-12)
        self.assertLess(float(np.max(np.abs(arr_orig["score_primary_two_boundary"][::-1] - arr_rc["score_primary_two_boundary"]))), 1e-12)

    def test_paired_ta_oracle_fail_control_synthetic_mac(self) -> None:
        rng = np.random.default_rng(303)
        # Build 1.2 Mb of clean synthetic DNA with short L_IES in [26, 52] (high DPSS lobe weight)
        bg = _rand_dna(rng, 1200000, p_at=0.55)
        fake_records = [{"scaffold": self.dev_scaf, "mac_p0": 50, "ies_len": lv} for lv in range(26, 53)]
        res = fp.run_paired_ta_oracle_control(
            {self.dev_scaf: bg}, fake_records, n_windows=2000, seed=77, min_ies_clearance_bp=200
        )
        v = res["verdict"]
        self.assertTrue(v["oracle_broken_fails_loudly"], f"Broken oracle failed to trigger: {res['estimators']}")
        self.assertTrue(v["primary_two_boundary_passes"], f"Two-boundary failed oracle: {res['estimators']}")
        self.assertTrue(v["mac_flank_only_passes"], f"MAC-flank-only failed oracle: {res['estimators']}")
        self.assertTrue(v["overall_oracle_control_passed"])

    def test_vault_final_rejection_and_blinding_guards(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # 1. FASTA loader must skip VAULT_FINAL scaffold without storing it
            fa_p = td_p / "test.fa"
            fa_p.write_text(f">{self.dev_scaf}\nACGTACGT\n>{self.vault_scaf}\nTTTTTTTT\n", encoding="utf-8")
            seqs, fstats = fp.load_dev_mac_fasta(fa_p, self.lock, require_all_dev=False)
            self.assertEqual(list(seqs.keys()), [self.dev_scaf])
            self.assertEqual(fstats["vault_scaffolds_skipped"], 1)

            # 2. GFF3 parser must raise PermissionError on VAULT_FINAL scaffold col OR attr ID
            gff_vault_col = td_p / "vault_col.gff3"
            gff_vault_col.write_text(
                f"{self.vault_scaf}\tMICA\tinternal_eliminated_sequence\t10\t10\t.\t.\t.\tID=IESPGM.PTET51.1.{self.vault_num}.10;sequence=TATATA\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                fp.parse_dev_ies_gff3(gff_vault_col, self.lock)

            gff_vault_attr = td_p / "vault_attr.gff3"
            gff_vault_attr.write_text(
                f"{self.dev_scaf}\tMICA\tinternal_eliminated_sequence\t10\t10\t.\t.\t.\tID=IESPGM.PTET51.1.{self.vault_num}.10;sequence=TATATA\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                fp.parse_dev_ies_gff3(gff_vault_attr, self.lock)

            # 3. Nuisance variance rejects MIRET filename, VAULT row, and forbidden outcome col
            miret_p = td_p / "ERR2010816.MIRET.tab.gz"
            with gzip.open(miret_p, "wt", encoding="utf-8") as fh:
                fh.write("ies_id\tscaffold\ties_len\n")
            with self.assertRaises(PermissionError):
                fp.compute_nuisance_residual_variance(miret_p, [], {}, np.array([], dtype=bool), self.lock)

            # Valid blinded covariates TSV with missing age -> computes R^2 cleanly
            rng = np.random.default_rng(404)
            n = 120
            cov_p = td_p / "dev_ies_covariates.tsv.gz"
            ids = [f"IESPGM.PTET51.1.{self.dev_num}.{100 + 20 * i}" for i in range(n)]
            lens = rng.integers(26, 350, size=n)
            gc = rng.uniform(0.18, 0.38, size=n)
            ages = ["old", "intermediate", "young", "NA"]
            with gzip.open(cov_p, "wt", encoding="utf-8") as fh:
                fh.write(
                    "ies_id\tscaffold\ties_len\tleft_tayagynr_score\tright_tayagynr_score\t"
                    "mac_flank_gc\ties_body_gc\tgc_step_inward\tmac_flank_g_count\tmac_flank_at_frac\t"
                    "mac_flank_distinct_3mer\tin_cds\tin_intron\tintergenic\tcoding_frame\ties_age_sellis\t"
                    "baseline_flank_cov_nd7_mean\n"
                )
                for i in range(n):
                    fh.write(
                        f"{ids[i]}\t{self.dev_scaf}\t{lens[i]}\t{rng.uniform(0.5, 1.0):.3f}\t{rng.uniform(0.5, 1.0):.3f}\t"
                        f"{gc[i]:.4f}\t{gc[i] - 0.05:.4f}\t-0.05\t{int(gc[i]*75)}\t{1.0 - gc[i]:.4f}\t"
                        f"{int(rng.integers(25, 55))}\t1\t0\t0\t{i % 3}\t{ages[i % 4]}\t{rng.uniform(20, 60):.2f}\n"
                    )
            score_y = 0.05 * gc + rng.normal(0.0, 0.06, size=n)
            is_long = lens >= 300
            nuis = fp.compute_nuisance_residual_variance(
                cov_p, ids, {"score_primary_two_boundary": score_y}, is_long, self.lock
            )
            self.assertEqual(nuis["n_complete_case_rows"], 90)
            self.assertIn("ies_age_sellis__is_missing", nuis["design_col_names"])
            s_all = nuis["scores"]["score_primary_two_boundary"]["all_dev_missing_indicator_coded"]
            self.assertGreater(s_all["variance_retained_frac"], 0.4)
            self.assertLess(s_all["resid_sd"], s_all["raw_sd"] * 1.1)

            # Forbidden outcome column name in covariate table -> PermissionError
            bad_cov_p = td_p / "bad_cov.tsv"
            bad_cov_p.write_text(f"ies_id\tscaffold\tdelta_irs\n{ids[0]}\t{self.dev_scaf}\t0.2\n", encoding="utf-8")
            with self.assertRaises(PermissionError):
                fp.compute_nuisance_residual_variance(bad_cov_p, [ids[0]], {"s": np.array([0.1])}, np.array([False]), self.lock)

    def test_spatial_acf_and_component_icc(self) -> None:
        rng = np.random.default_rng(505)
        # 200 pairs at 60 bp spacing with strong positive correlation + 20 components with known ICC
        recs = []
        vals = []
        comps = []
        for c in range(20):
            c_eff = float(rng.normal(0.0, 1.0))
            for k in range(10):
                base_pos = 10000 * c + 600 * k
                shared = float(rng.normal(0.0, 1.0))
                for off in (0, 60):
                    recs.append({"scaffold": f"sc_{c}", "mac_pos": base_pos + off})
                    vals.append(c_eff + 0.8 * shared + float(rng.normal(0.0, 0.2)))
                    comps.append(f"comp_{c}")
        arr = np.asarray(vals, dtype=np.float64)
        acf = fp.compute_spatial_acf(recs, arr)
        self.assertGreater(acf[0]["acf_r"], 0.5)
        icc = fp.compute_component_icc_and_neff(comps, arr)
        self.assertAlmostEqual(icc["kish_neff_components"], 20.0, places=3)
        self.assertGreater(icc["icc_clamped"], 0.3)


if __name__ == "__main__":
    unittest.main()
