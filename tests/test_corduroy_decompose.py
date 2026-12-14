"""Python parity & oracle tests for Corduroy structural decomposition."""
from __future__ import annotations

import unittest
import numpy as np
import corduroy


class TestCorduroyDecompose(unittest.TestCase):
    def test_uniform_vs_hotspot_and_parity(self) -> None:
        rng = np.random.default_rng(314)
        length = 600_000
        arr = rng.choice(np.array(list("ACGT")), size=length)
        # Plant uniform 10.5bp signal on all events vs none
        evs = np.arange(1000, length - 1000, 400, dtype=np.int64)
        for c in evs:
            for d in range(-70, 71):
                if abs(d) <= 6:
                    continue
                p_gc = 0.55 + 0.32 * np.cos(2.0 * np.pi * d / 10.5)
                if rng.random() < p_gc:
                    arr[c + d] = "G" if rng.random() < 0.5 else "C"
                else:
                    arr[c + d] = "A" if rng.random() < 0.5 else "T"

        seqs = {"chr1": "".join(arr.tolist())}
        win501 = {"chr1": corduroy.expand_win147_to_win501(np.ones(length, dtype=bool))}
        grps = {"chr1": (np.arange(evs.size, dtype=np.int32) % 12)}

        idx = corduroy.TranslationalIndex(seqs, win501)
        d1 = idx.decompose({"chr1": evs}, groups_by_c={"chr1": grps["chr1"]}, n_perm=99, n_perm_spatial=99, seed=7)
        d2 = corduroy.run_structural_decomposition(
            seqs, {"chr1": evs}, win501, groups_by_c=grps, n_perm=99, n_perm_spatial=99, seed=7
        )
        self.assertEqual(d1, d2)
        self.assertGreater(len(d1["macro_blocks"]), 0)
        d_noblocks = idx.decompose(
            {"chr1": evs}, groups_by_c={"chr1": grps["chr1"]}, n_perm=99, n_perm_spatial=99, include_macro_blocks=False, seed=7
        )
        self.assertEqual(len(d_noblocks["macro_blocks"]), 0)
        self.assertEqual(d_noblocks["rot_a1"], d1["rot_a1"])
        self.assertEqual(d_noblocks["q1_incoh_pooled"], d1["q1_incoh_pooled"])
        self.assertEqual(d_noblocks["rot_cancellation"], d1["rot_cancellation"])
        self.assertEqual(d_noblocks["q1_gc"], d1["q1_gc"])

        self.assertIsNone(d1["warning"])
        self.assertGreater(d1["rot_a1"]["pooled_z"], 10.0)
        # Uniform shift retains almost all signal after trimming top 10%
        self.assertGreater(d1["rot_a1"]["trimmed_10pct_retained"], 0.70)
        self.assertEqual(d1["donor_summary"]["n_donors"], 12)
        self.assertGreaterEqual(d1["donor_summary"]["n_perm_donor"], 999)
        self.assertIn("p_donor_perm_floor", d1["donor_summary"])
        self.assertIn("q1_incoh_pooled", d1)
        self.assertNotIn("q1_incoh", d1)
        self.assertIn("incoh_q_comp_adj_mean", d1["rot_cancellation"])
        self.assertIn("incoh_q_comp_adj_p", d1["rot_cancellation"])
        self.assertIn("coh_mag_se_ratio", d1["rot_cancellation"])
        self.assertEqual(len(d1["density_tiers"]), 4)

        # Position-preserving twin-as-event null check (Steer 53b + exchangeable K+1 check)
        d_null = idx.decompose(
            {"chr1": evs},
            groups_by_c={"chr1": grps["chr1"]},
            n_perm=99,
            n_perm_spatial=99,
            donor_n_perm=999,
            score_twins_as_events=True,
            seed=9,
        )
        self.assertIsNone(d_null["warning"])
        self.assertLess(abs(d_null["rot_a1"]["pooled_z"]), 3.5)
        self.assertLess(abs(d_null["rot_cancellation"]["incoh_q_comp_adj_z"]), 3.5)

        # Paired macroblock comparison across planted signal vs twin-null
        cmp_dec = corduroy.compare_decomposition_pair(d1, d_null, n_perm=99, n_boot=50, seed=13)
        self.assertEqual(cmp_dec["n_blocks_a"], len(d1["macro_blocks"]))
        self.assertEqual(cmp_dec["n_blocks_b"], len(d_null["macro_blocks"]))
        self.assertGreater(cmp_dec["rot_c_diff"]["z_score"], 2.0)
        self.assertGreater(cmp_dec["rot_complex_diff_mag"]["z_score"], 2.0)
        self.assertIn("rot_phase_diff_deg", cmp_dec)

        # Steer 63(a): opposite-phase arms with identical amplitude must trigger rot_complex_diff_mag
        arr_flip = arr.copy()
        for c in evs:
            for d in range(-70, 71):
                if abs(d) <= 6:
                    continue
                p_gc = 0.55 + 0.32 * np.cos(2.0 * np.pi * d / 10.5 + np.pi)
                arr_flip[c + d] = ("G" if rng.random() < 0.5 else "C") if rng.random() < p_gc else ("A" if rng.random() < 0.5 else "T")
        idx_flip = corduroy.TranslationalIndex({"chr1": "".join(arr_flip.tolist())}, win501)
        d_flip = idx_flip.decompose({"chr1": evs}, n_perm=99, n_perm_spatial=99, seed=11)
        cmp_opp = corduroy.compare_decomposition_pair(d1, d_flip, n_perm=99, n_boot=50, seed=17)
        self.assertLess(abs(cmp_opp["rot_c_diff"]["z_score"]), 2.5)
        self.assertGreater(cmp_opp["rot_complex_diff_mag"]["z_score"], 5.0)
        self.assertLessEqual(cmp_opp["rot_complex_diff_mag"]["p_two_sided"], 0.02)
        self.assertGreater(abs(cmp_opp["rot_phase_diff_deg"]), 140.0)


if __name__ == "__main__":
    unittest.main()
