"""Python tests for Stage 2C Unsupervised Subcomponent Clustering."""
from __future__ import annotations

import unittest
import numpy as np
import corduroy


def _ari(a: np.ndarray, b: np.ndarray) -> float:
    from itertools import product
    n = len(a)
    if n < 2:
        return 0.0
    ua, ub = np.unique(a), np.unique(b)
    tab = np.zeros((len(ua), len(ub)), dtype=np.int64)
    for x, y in zip(a, b):
        tab[int(np.searchsorted(ua, x)), int(np.searchsorted(ub, y))] += 1
    c2 = lambda k: 0.5 * k * (k - 1) if np.all(k >= 2) else 0.0
    s_ij = float(np.sum(np.where(tab >= 2, 0.5 * tab * (tab - 1), 0.0)))
    rs = tab.sum(axis=1)
    cs = tab.sum(axis=0)
    sa = float(np.sum(np.where(rs >= 2, 0.5 * rs * (rs - 1), 0.0)))
    sb = float(np.sum(np.where(cs >= 2, 0.5 * cs * (cs - 1), 0.0)))
    tot = 0.5 * n * (n - 1)
    exp = (sa * sb) / tot
    den = 0.5 * (sa + sb) - exp
    return (s_ij - exp) / den if abs(den) > 1e-12 else 0.0


class TestCorduroyCluster(unittest.TestCase):
    def test_fit_heteroscedastic_gmm_null_and_planted(self) -> None:
        rng = np.random.default_rng(123)
        m = 100
        # 1. Unequal-SE K=1 null
        se_null = np.where((np.arange(m) % 2) == 0, 0.08, 2.5)[:, None] * np.ones((1, 3))
        y_null = rng.normal(0.0, se_null)
        res_null = corduroy.fit_heteroscedastic_gmm(y_null, se_null, n_boot=79, seed=7)
        self.assertEqual(res_null["selected_k"], 1)
        self.assertTrue(res_null["best_fit"]["converged"])
        self.assertEqual(res_null["cluster_call"], "UNIMODAL_K1")

        # 2. Planted 2-group heteroscedastic mixture with split halves AND without halves (Steer 65c)
        truth = (np.arange(m) >= (m // 2)).astype(np.int64)
        mu = np.where(truth[:, None] == 0, np.array([[1.4, -0.3, 0.8]]), np.array([[-1.1, 0.9, -0.5]]))
        se_f = np.where((np.arange(m) % 3) == 0, 0.30, 0.14)[:, None] * np.ones((1, 3))
        se_h = se_f * np.sqrt(2.0)
        ya = mu + rng.normal(0.0, se_h)
        yb = mu + rng.normal(0.0, se_h)
        yf = 0.5 * (ya + yb)
        res_mix = corduroy.fit_heteroscedastic_gmm(
            yf, se_f, n_boot=79, half_a_y=ya, half_a_se=se_h, half_b_y=yb, half_b_se=se_h, seed=11
        )
        self.assertEqual(res_mix["selected_k"], 2)
        self.assertEqual(res_mix["cluster_call"], "REPLICATED_SUBGROUPS")
        self.assertGreater(res_mix["split_half_ari"], 0.70)
        self.assertGreater(_ari(truth, np.asarray(res_mix["unit_assignments"])), 0.75)

        res_unrep = corduroy.fit_heteroscedastic_gmm(yf, se_f, n_boot=79, seed=11)
        self.assertEqual(res_unrep["selected_k"], 2)
        self.assertEqual(res_unrep["cluster_call"], "UNREPLICATED_SUBGROUPS")

    def test_cluster_donors_and_domains_end_to_end(self) -> None:
        rng = np.random.default_rng(909)
        chroms = [f"chrC{i}" for i in range(6)]
        clen = 1_000_000  # 60 domains total (10 x 100kb per chrom)
        seqs = {}
        win501 = {}
        evs_null = {}
        grps_null = {}
        for ci, c in enumerate(chroms):
            arr = rng.choice(np.array(list("ACGT")), size=clen)
            seqs[c] = "".join(arr.tolist())
            win501[c] = corduroy.expand_win147_to_win501(np.ones(clen, dtype=bool))
            ev_c = np.arange(3000, clen - 3000, 1200, dtype=np.int64)  # ~828 per chrom -> ~4968 total
            evs_null[c] = ev_c
            grps_null[c] = (np.arange(ev_c.size, dtype=np.int32) % 20)

        idx_null = corduroy.TranslationalIndex(seqs, win501)
        cd_null = idx_null.cluster_donors(evs_null, grps_null, n_boot=79, seed=17)
        cm_null = idx_null.cluster_domains(evs_null, domain_bp=100_000, min_events_per_half=15, n_boot=79, seed=17)
        self.assertEqual(cd_null["selected_k"], 1)
        self.assertEqual(cm_null["selected_k"], 1)

        # Plant opposite-phase (0 vs 180 deg) chromatin signals on half the donors & half the domains
        seq_mix = {}
        evs_mix = {}
        grps_mix = {}
        for ci, c in enumerate(chroms):
            arr = rng.choice(np.array(list("ACGT")), size=clen)
            ev_c = np.arange(3000, clen - 3000, 1400, dtype=np.int64)
            grps = np.where((ev_c // 100_000) % 2 == 0, rng.integers(0, 10, size=ev_c.size), rng.integers(10, 20, size=ev_c.size)).astype(np.int32)
            for p, g in zip(ev_c, grps):
                ph_shift = 0.0 if g < 10 else np.pi
                for d in range(-70, 71):
                    if abs(d) <= 6:
                        continue
                    p_gc = 0.50 + 0.35 * np.cos(2.0 * np.pi * d / 10.5 + ph_shift)
                    arr[p + d] = ("G" if rng.random() < 0.5 else "C") if rng.random() < p_gc else ("A" if rng.random() < 0.5 else "T")
            seq_mix[c] = "".join(arr.tolist())
            evs_mix[c] = ev_c
            grps_mix[c] = grps

        idx_mix = corduroy.TranslationalIndex(seq_mix, win501)
        cd_mix = idx_mix.cluster_donors(evs_mix, grps_mix, n_boot=79, seed=29)
        cm_mix = idx_mix.cluster_domains(evs_mix, domain_bp=100_000, min_events_per_half=15, n_boot=79, seed=29)
        self.assertEqual(cd_mix["selected_k"], 2)
        self.assertEqual(cd_mix["cluster_call"], "REPLICATED_SUBGROUPS")
        self.assertGreater(cd_mix["split_half_ari"], 0.70)
        self.assertEqual(cm_mix["selected_k"], 2)
        self.assertEqual(cm_mix["cluster_call"], "REPLICATED_SUBGROUPS")
        self.assertGreater(cm_mix["split_half_ari"], 0.50)

        # Also test strongly correlated K=1 Gaussian does NOT falsely split
        u0 = rng.normal(0.0, 1.5, size=240)
        u1 = 0.90 * u0 + np.sqrt(1.0 - 0.81) * rng.normal(0.0, 1.5, size=240)
        y_corr = np.column_stack([u0, u1]) + rng.normal(0.0, 0.12, size=(240, 2))
        se_corr = np.full((240, 2), 0.12)
        res_corr = corduroy.fit_heteroscedastic_gmm(y_corr, se_corr, n_boot=79, seed=31)
        self.assertEqual(res_corr["selected_k"], 1)
        self.assertTrue(res_corr["best_fit"]["converged"])
        self.assertNotIn(res_corr["cluster_call"], ("REPLICATED_SUBGROUPS", "UNREPLICATED_SUBGROUPS"))


if __name__ == "__main__":
    unittest.main()
