"""Unit and symmetry tests for Corduroy translational positioning (Python PyO3 bindings)."""
from __future__ import annotations

import unittest
import numpy as np
import corduroy


class TestCorduroyTranslational(unittest.TestCase):
    def test_random_null_and_strand_symmetry(self) -> None:
        rng = np.random.default_rng(101)
        length = 300_000
        arr = rng.choice(np.array(list("ACGT")), size=length)
        seqs = {"chr1": "".join(arr.tolist())}
        win501 = {"chr1": corduroy.expand_win147_to_win501(np.ones(length, dtype=bool))}
        evs = np.arange(500, length - 500, 350, dtype=np.int64)
        strands = np.where((np.arange(evs.size) % 2) == 0, 1, -1).astype(np.int8)

        res_null = corduroy.run_translational_scan(
            seqs, {"chr1": evs}, win501, strands_by_c={"chr1": strands}, n_perm=200, n_boot=100, seed=7
        )
        self.assertGreater(res_null["n_matched_pairs"], 600)
        self.assertGreater(res_null["k_eff_mean"], 7.5)
        self.assertAlmostEqual(res_null["q1"]["delta_gc_core_minus_flank"]["estimate"], 0.0, delta=0.015)

        # Verify exact sign reversal of AA-TT asymmetry when all strands flip (+1 <-> -1)
        s_plus = np.ones(evs.size, dtype=np.int8)
        s_minus = -np.ones(evs.size, dtype=np.int8)
        r_p = corduroy.run_translational_scan(seqs, {"chr1": evs}, win501, strands_by_c={"chr1": s_plus}, n_perm=50, n_boot=50, seed=11)
        r_m = corduroy.run_translational_scan(seqs, {"chr1": evs}, win501, strands_by_c={"chr1": s_minus}, n_perm=50, n_boot=50, seed=11)
        diff = np.abs(np.asarray(r_p["delta_aa_minus_tt"]) + np.asarray(r_m["delta_aa_minus_tt"])[::-1])
        self.assertLess(float(np.max(diff)), 1e-12)

        # Exact parity between standalone run_translational_scan and reusable TranslationalIndex
        idx = corduroy.TranslationalIndex(seqs, win501)
        r_idx = idx.scan(
            {"chr1": evs}, strands_by_c={"chr1": strands}, mask_radius=1, n_perm=100, n_boot=50, seed=19
        )
        r_raw = corduroy.run_translational_scan(
            seqs, {"chr1": evs}, win501, strands_by_c={"chr1": strands}, mask_radius=1, n_perm=100, n_boot=50, seed=19
        )
        self.assertEqual(r_idx, r_raw)

        # Empty / invalid edge guard without panic
        res_empty = corduroy.run_translational_scan(seqs, {"chr1": np.empty(0, dtype=np.int64)}, win501)
        self.assertEqual(res_empty["n_matched_pairs"], 0)
        self.assertIsNotNone(res_empty["warning"])


if __name__ == "__main__":
    unittest.main()
