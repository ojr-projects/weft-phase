"""Unit and symmetry tests for Corduroy translational positioning (Python PyO3 bindings)."""
from __future__ import annotations

import unittest
import numpy as np
import corduroy


class TestCorduroyTranslational(unittest.TestCase):
    def test_random_null_and_strand_symmetry(self) -> None:
        rng = np.random.default_rng(101)
        length = 1_200_000
        arr = rng.choice(np.array(list("ACGT")), size=length)
        seqs = {"chr1": "".join(arr.tolist())}
        win501 = {"chr1": corduroy.expand_win147_to_win501(np.ones(length, dtype=bool))}
        evs = np.arange(500, length - 500, 1400, dtype=np.int64)
        strands = np.where((np.arange(evs.size) % 2) == 0, 1, -1).astype(np.int8)

        res_null = corduroy.run_translational_scan(
            seqs, {"chr1": evs}, win501, strands_by_c={"chr1": strands}, n_perm=200, n_boot=100, seed=7
        )
        self.assertGreater(res_null["n_matched_pairs"], 600)
        self.assertGreater(res_null["k_eff_mean"], 7.5)
        self.assertAlmostEqual(res_null["q1"]["delta_gc_core_minus_flank"]["estimate"], 0.0, delta=0.015)
        # Pass 17 Steers 51, 52, 55, 58 + Step 1 identifiability keys
        self.assertIn("coh_on_minus_sb_core", res_null["q1"])
        self.assertIn("coh_vs_sb_ratio", res_null["q1"])
        self.assertIn("q2_identifiable", res_null["q2"])
        self.assertIn("q2_identifiable_gc", res_null["q2"])
        self.assertIn("q2_identifiable_incoh", res_null["q2"])
        self.assertIn("q2_identifiable_coh", res_null["q2"])
        self.assertIn("d_hat_gc_ci_width_bp", res_null["q2"])
        self.assertIn("q4_raw_fit_pass", res_null["q4"])
        self.assertIn("q4_verdict", res_null["q4"])
        self.assertNotIn("s_hat_coh_bp", res_null["q4"])
        self.assertNotIn("r2_coh_best", res_null["q4"])

        # Verify exact sign reversal of AA-TT asymmetry when all strands flip (+1 <-> -1)
        s_plus = np.ones(evs.size, dtype=np.int8)
        s_minus = -np.ones(evs.size, dtype=np.int8)
        r_p = corduroy.run_translational_scan(seqs, {"chr1": evs}, win501, strands_by_c={"chr1": s_plus}, n_perm=99, n_boot=50, seed=11)
        r_m = corduroy.run_translational_scan(seqs, {"chr1": evs}, win501, strands_by_c={"chr1": s_minus}, n_perm=99, n_boot=50, seed=11)
        diff = np.abs(np.asarray(r_p["delta_aa_minus_tt"]) + np.asarray(r_m["delta_aa_minus_tt"])[::-1])
        self.assertLess(float(np.max(diff)), 1e-12)

        # Exact parity between standalone run_translational_scan and reusable TranslationalIndex
        idx = corduroy.TranslationalIndex(seqs, win501)
        r_idx = idx.scan(
            {"chr1": evs}, strands_by_c={"chr1": strands}, mask_radius=1, n_perm=99, n_boot=50, seed=19
        )
        r_raw = corduroy.run_translational_scan(
            seqs, {"chr1": evs}, win501, strands_by_c={"chr1": strands}, mask_radius=1, n_perm=99, n_boot=50, seed=19
        )
        self.assertEqual(r_idx, r_raw)

        # Two-group paired comparison API (Steers 51f, 52f, 56) with unequal density (~900 dense vs ~225 sparse) across 12 chroms
        rng_pair = np.random.default_rng(202)
        seqs_pair = {}
        win_pair = {}
        evs_a_pair = {}
        evs_b_pair = {}
        str_a_pair = {}
        str_b_pair = {}
        for k_c in range(12):
            cname = f"chrP{k_c}"
            clen = 120_000
            carr = rng_pair.choice(np.array(list("ACGT")), size=clen)
            seqs_pair[cname] = "".join(carr.tolist())
            win_pair[cname] = corduroy.expand_win147_to_win501(np.ones(clen, dtype=bool))
            ea = np.arange(2500, clen - 2500, 1500, dtype=np.int64)  # ~76 per block => ~608 total
            eb = ea[::4] + 120  # ~19 per block => ~152 total
            evs_a_pair[cname] = ea
            evs_b_pair[cname] = eb
            str_a_pair[cname] = np.where((np.arange(ea.size) % 2) == 0, 1, -1).astype(np.int8)
            str_b_pair[cname] = np.where((np.arange(eb.size) % 2) == 0, 1, -1).astype(np.int8)
        idx_pair = corduroy.TranslationalIndex(seqs_pair, win_pair)
        cmp_res = idx_pair.compare_pair(
            evs_a_pair,
            evs_b_pair,
            strands_a=str_a_pair,
            strands_b=str_b_pair,
            n_perm=199,
            n_boot=100,
            seed=23,
        )
        self.assertGreater(cmp_res["n_matched_a"], 500)
        self.assertGreater(cmp_res["n_matched_b"], 120)
        self.assertLess(abs(cmp_res["delta_gc_cmf_diff"]["z_score"]), 3.5)
        self.assertLess(abs(cmp_res["delta_incoh_cmf_diff"]["z_score"]), 3.5)
        self.assertLess(abs(cmp_res["p_coh_cmf_diff"]["z_score"]), 3.5)

        # Empty / invalid edge guard without panic
        res_empty = corduroy.run_translational_scan(seqs, {"chr1": np.empty(0, dtype=np.int64)}, win501)
        self.assertEqual(res_empty["n_matched_pairs"], 0)
        self.assertIsNotNone(res_empty["warning"])


if __name__ == "__main__":
    unittest.main()
