"""Verification suite for `investigations/tree_of_life/pos_lab/inference_bounds.py`.

Run under optimized single-threaded Python (`0` AST `assert`s, `python3 -O` safe):
    OMP_NUM_THREADS=1 python3 -O -m unittest -v tests/test_pos_lab_inference_bounds.py
"""
from __future__ import annotations

import ast
import math
from pathlib import Path
import unittest

import numpy as np
from scipy.special import expit
from scipy.stats import chi2, f as f_dist, t as t_dist

from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.pos_lab.inference_bounds import (
    StratifiedTwinMatcher,
    angle_in_circular_ci,
    disk_tost_equivalence,
    fieller_phase_ci,
    fit_overdispersed_null_and_scan_91freq,
    tost_equivalence,
    tost_equivalence_1df,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def _make_aniso_cov(scale: float = 1.0, ratio: float = 4.0, rho: float = 0.6) -> np.ndarray:
    s1 = scale * math.sqrt(ratio)
    s2 = scale
    return np.array([[s1 * s1, rho * s1 * s2], [rho * s1 * s2, s2 * s2]], dtype=np.float64)


def _sample_wishart_2x2(rng: np.random.Generator, cov: np.ndarray, df: int, size: int) -> np.ndarray:
    chol = np.linalg.cholesky(cov)
    z = rng.standard_normal((size, df, 2)) @ chol.T
    return np.einsum("nji,njk->nik", z, z) / float(df)


class TestTOSTAndMDE(unittest.TestCase):
    def test_1df_tost_duality_and_mde_power(self) -> None:
        delta = math.log(1.05)
        r_eq = tost_equivalence_1df(0.005, 0.010, delta, df=40, alpha=0.05)
        self.assertTrue(r_eq.equivalent_below_delta)
        self.assertLess(r_eq.p_tost, 0.05)
        self.assertLess(r_eq.r_upper_95, delta)
        self.assertEqual(r_eq.df_param, 1)

        r_no = tost_equivalence_1df(0.035, 0.020, delta, df=40, alpha=0.05)
        self.assertFalse(r_no.equivalent_below_delta)
        self.assertGreaterEqual(r_no.r_upper_95, delta)

        # Unified dispatcher matches 1-df exactly
        r_disp = tost_equivalence(0.005, 0.010, delta, df=40, alpha=0.05)
        self.assertAlmostEqual(r_disp.p_tost, r_eq.p_tost, places=14)
        self.assertAlmostEqual(r_disp.mde_80, r_eq.mde_80, places=14)

        # Asymptotic MDE_80 check against exact normal formula & MC finite-df power
        r_inf = tost_equivalence_1df(0.0, 0.12, 0.5, df=None, alpha=0.05)
        self.assertAlmostEqual(r_inf.mde_80 / 0.12, 2.801585, places=4)

        rng = np.random.default_rng(101)
        df_mc, se_true = 30, 0.05
        mde = tost_equivalence_1df(0.0, se_true, 0.5, df=df_mc, alpha=0.05).mde_80
        draws = rng.normal(mde, se_true, size=8000)
        se_hat = se_true * np.sqrt(rng.chisquare(df_mc, size=8000) / float(df_mc))
        t_crit = float(t_dist.isf(0.025, df_mc))
        emp_power = float(np.mean(np.abs(draws) / se_hat > t_crit))
        self.assertGreater(emp_power, 0.78)
        self.assertLess(emp_power, 0.82)

    def test_disk_tost_closed_form_isotropic_and_singular_cov(self) -> None:
        sigma = 0.04
        cov = np.diag([sigma * sigma, sigma * sigma])
        theta = np.array([0.03, -0.04])
        res = disk_tost_equivalence(theta, cov, delta_eq=0.20, df=50, alpha=0.05)
        expected_u95 = float(np.linalg.norm(theta)) + float(t_dist.ppf(0.95, 50)) * sigma
        self.assertAlmostEqual(res.r_upper_95, expected_u95, places=11)
        self.assertTrue(res.equivalent_below_delta)
        self.assertLess(res.p_tost, 0.05)

        # Complex input & unified dispatcher parity
        res_c = tost_equivalence(complex(0.03, -0.04), cov, 0.20, df=50, alpha=0.05)
        self.assertAlmostEqual(res_c.p_tost, res.p_tost, places=12)
        self.assertAlmostEqual(res_c.r_upper_95, res.r_upper_95, places=12)

        # Rank-1 singular covariance (e.g. reflection-even Im === 0) handled cleanly
        cov_r1 = np.array([[0.01 * 0.01, 0.0], [0.0, 0.0]])
        res_r1 = disk_tost_equivalence(np.array([0.01, 0.0]), cov_r1, delta_eq=0.05, df=30)
        self.assertTrue(math.isfinite(res_r1.p_tost))
        self.assertTrue(res_r1.equivalent_below_delta)
        self.assertAlmostEqual(res_r1.r_upper_95, 0.01 + float(t_dist.ppf(0.95, 30)) * 0.01, places=10)

    def test_disk_tost_boundary_type1_power_and_2df_mde(self) -> None:
        rng = np.random.default_rng(202)
        df_mc = 59
        cov_true = _make_aniso_cov(scale=0.10, ratio=4.0, rho=0.6)
        eigs, vecs = np.linalg.eigh(cov_true)
        u_major, u_minor = vecs[:, 1], vecs[:, 0]
        delta_eq = 0.80

        # 1) Boundary Type-I error on ||theta|| == delta_eq (worst-case major & minor axes)
        n_rep = 2000
        for axis_vec, cap in ((u_major, 0.05 + 3.0 * math.sqrt(0.05 * 0.95 / n_rep)), (u_minor, 0.020)):
            th_true = delta_eq * axis_vec
            th_hats = rng.multivariate_normal(th_true, cov_true, size=n_rep)
            s_hats = _sample_wishart_2x2(rng, cov_true, df_mc, n_rep)
            # Exact IUT dominance check: p_tost >= p_single_direction(axis_vec) on every draw
            p_single = t_dist.sf(
                (delta_eq - th_hats @ axis_vec) / np.sqrt(np.einsum("i,nij,j->n", axis_vec, s_hats, axis_vec)),
                df_mc,
            )
            rej = 0
            for i in range(n_rep):
                res_i = disk_tost_equivalence(th_hats[i], s_hats[i], delta_eq, df=df_mc, alpha=0.05, n_grid=120)
                self.assertGreaterEqual(res_i.p_tost + 1e-11, float(p_single[i]))
                if res_i.equivalent_below_delta:
                    rej += 1
            self.assertLessEqual(rej / n_rep, float(np.mean(p_single < 0.05)) + 1e-12)
            self.assertLessEqual(rej / n_rep, cap)

        # Moderate-SE anisotropic boundary (Table 4B regime: strict Type-I <= 0.05)
        cov_mod = _make_aniso_cov(scale=0.25, ratio=4.0, rho=0.6)
        _, vecs_m = np.linalg.eigh(cov_mod)
        th_mod = rng.multivariate_normal(delta_eq * vecs_m[:, 1], cov_mod, size=1000)
        s_mod = _sample_wishart_2x2(rng, cov_mod, df_mc, 1000)
        rej_mod = sum(
            disk_tost_equivalence(th_mod[i], s_mod[i], delta_eq, df=df_mc, alpha=0.05, n_grid=120).equivalent_below_delta
            for i in range(1000)
        )
        self.assertLessEqual(rej_mod / 1000.0, 0.05)

        # 2) Equivalence power > 90% at theta = 0 when SE << delta_eq
        cov_small = _make_aniso_cov(scale=0.03, ratio=2.0, rho=0.4)
        th_null = rng.multivariate_normal([0.0, 0.0], cov_small, size=500)
        s_null = _sample_wishart_2x2(rng, cov_small, df_mc, 500)
        pwr = sum(
            disk_tost_equivalence(th_null[i], s_null[i], delta_eq=0.25, df=df_mc, alpha=0.05, n_grid=120).equivalent_below_delta
            for i in range(500)
        ) / 500.0
        self.assertGreater(pwr, 0.90)

        # 3) Exact 2-df MDE_80 verification along worst-case eigenvector of cov_true
        mde = disk_tost_equivalence([0.0, 0.0], cov_true, delta_eq=1.0, df=df_mc, alpha=0.05).mde_80
        th_mde = rng.multivariate_normal(mde * u_major, cov_true, size=5000)
        s_mde = _sample_wishart_2x2(rng, cov_true, df_mc, 5000)
        t2_vals = np.einsum("ni,nij,nj->n", th_mde, np.linalg.inv(s_mde), th_mde)
        f_crit = (2.0 * df_mc / (df_mc - 1.0)) * float(f_dist.isf(0.05, 2.0, df_mc - 1.0))
        emp_pwr = float(np.mean(t2_vals > f_crit))
        self.assertGreater(emp_pwr, 0.78)
        self.assertLess(emp_pwr, 0.82)


class TestFiellerCircularPhaseCI(unittest.TestCase):
    def test_origin_inside_ellipse_wraparound_and_critical_values(self) -> None:
        cov = _make_aniso_cov(scale=0.2, ratio=4.0, rho=0.6)
        ci_def = fieller_phase_ci([0.05, -0.02], cov, df=None, alpha=0.05)
        self.assertEqual(ci_def.method, "hotelling")
        self.assertFalse(ci_def.phase_identifiable)
        self.assertEqual((ci_def.ci_low_deg, ci_def.ci_high_deg, ci_def.width_deg), (-180.0, 180.0, 360.0))
        self.assertAlmostEqual(ci_def.crit_sq, float(chi2.isf(0.05, 2)), places=10)
        self.assertAlmostEqual(ci_def.crit_ident_sq, float(chi2.isf(0.05, 2)), places=10)
        for ang in (-179.9, -45.0, 0.0, 90.0, 180.0):
            self.assertTrue(angle_in_circular_ci(ang, ci_def))

        # Explicit fbar keeps fbar tangent crit_sq (~5.1384) but gates identifiability on 2-df chi2_2 (5.9915)
        ci_fb = fieller_phase_ci([math.sqrt(5.5), 0.0], np.eye(2), df=None, alpha=0.05, method="fbar")
        self.assertAlmostEqual(ci_fb.crit_sq, 5.1384, places=3)
        self.assertAlmostEqual(ci_fb.crit_ident_sq, float(chi2.isf(0.05, 2)), places=10)
        self.assertFalse(ci_fb.phase_identifiable)
        self.assertEqual(ci_fb.width_deg, 360.0)

        # Wrap-around across +/- 180 degrees
        ci_wrap = fieller_phase_ci(complex(-5.0, 0.05), np.diag([0.04, 0.04]), df=50, alpha=0.05)
        self.assertTrue(ci_wrap.phase_identifiable)
        self.assertGreater(ci_wrap.ci_low_deg, 170.0)
        self.assertLess(ci_wrap.ci_high_deg, -170.0)
        self.assertLess(ci_wrap.width_deg, 20.0)
        self.assertTrue(angle_in_circular_ci(180.0, ci_wrap))
        self.assertTrue(angle_in_circular_ci(-179.5, ci_wrap))
        self.assertFalse(angle_in_circular_ci(0.0, ci_wrap))

    def test_fieller_mc_coverage_and_null_identifiability(self) -> None:
        # Steer 236: exact null identifiability <= 0.055 (fixing 8% fbar-vs-2df discrepancy) & coverage >= 0.945
        rng_null = np.random.default_rng(7)
        r_null, b_null = 2500, 42
        l_mat = np.linalg.cholesky(np.array([[1.0, 0.5], [0.5, 2.0]], dtype=np.float64))
        for meth in ("hotelling", "fbar"):
            ident, cov_ok = 0, 0
            for _ in range(r_null):
                ang = float(rng_null.uniform(0.0, 2.0 * math.pi))
                x_b = (rng_null.standard_normal((b_null, 2)) @ l_mat.T) * 0.02
                m_b, c_b = x_b.mean(axis=0), np.cov(x_b.T) / float(b_null)
                ci = fieller_phase_ci(m_b, c_b, df=b_null - 1, alpha=0.05, method=meth)
                ident += int(ci.phase_identifiable)
                cov_ok += int(angle_in_circular_ci(math.degrees(ang), ci))
            self.assertLessEqual(ident / r_null, 0.058)
            self.assertGreaterEqual(ident / r_null, 0.035)
            self.assertGreaterEqual(cov_ok / r_null, 0.945)

        rng = np.random.default_rng(303)
        df_mc = 59
        cov_true = _make_aniso_cov(scale=0.10, ratio=4.0, rho=0.6)
        phi_deg = 35.0
        u_dir = np.array([math.cos(math.radians(phi_deg)), math.sin(math.radians(phi_deg))])
        unit_maha = math.sqrt(float(u_dir @ np.linalg.solve(cov_true, u_dir)))
        n_rep = 1200

        for snr, lo_cov, expect_full_min in ((0.01, 0.945, 0.92), (1.50, 0.945, 0.50), (8.00, 0.945, 0.00)):
            th_true = (snr / unit_maha) * u_dir
            th_hats = rng.multivariate_normal(th_true, cov_true, size=n_rep)
            s_hats = _sample_wishart_2x2(rng, cov_true, df_mc, n_rep)
            cov_h = cov_f = full_h = 0
            w_fbar, w_hot = [], []
            for i in range(n_rep):
                ci_h = fieller_phase_ci(th_hats[i], s_hats[i], df=df_mc, alpha=0.05, method="hotelling")
                ci_f = fieller_phase_ci(th_hats[i], s_hats[i], df=df_mc, alpha=0.05, method="fbar")
                cov_h += int(angle_in_circular_ci(phi_deg, ci_h))
                cov_f += int(angle_in_circular_ci(phi_deg, ci_f))
                full_h += int(not ci_h.phase_identifiable)
                if i < 200:
                    w_hot.append(ci_h.width_deg); w_fbar.append(ci_f.width_deg)
            self.assertGreaterEqual(cov_h / n_rep, lo_cov)
            self.assertGreaterEqual(cov_f / n_rep, lo_cov)
            self.assertGreaterEqual(full_h / n_rep, expect_full_min)
            if snr >= 8.0:
                self.assertEqual(full_h, 0)
                self.assertLess(float(np.mean(w_fbar)), float(np.mean(w_hot)))


class TestStratifiedTwinMatcher(unittest.TestCase):
    def test_star_graph_equal_and_unequal_exposure_exchangeability(self) -> None:
        m_leaves = 9
        n_nodes = m_leaves + 1
        edges = [(0, j) for j in range(1, n_nodes)]
        feat = np.zeros(n_nodes, dtype=np.float64)
        feat[0] = 1.0

        # Equal exposure: unweighted fails catastrophically; SymmetricHarmonic & MH are machine-zero
        res_unw = StratifiedTwinMatcher(edge_weight_mode="unweighted").match_graph(n_nodes, edges, feat)
        res_hrm = StratifiedTwinMatcher(edge_weight_mode="symmetric_harmonic").match_graph(n_nodes, edges, feat)
        res_mh = StratifiedTwinMatcher(edge_weight_mode="metropolis_hastings").match_graph(n_nodes, edges, feat)

        self.assertAlmostEqual(float(res_unw.estimate), -(m_leaves - 1.0) / (m_leaves + 1.0), places=12)
        self.assertGreater(abs(float(res_unw.estimate)), 0.7)
        self.assertGreater(res_unw.max_reciprocal_balance_err, 0.5)

        self.assertLess(abs(float(res_hrm.estimate)), 1e-13)
        self.assertLess(res_hrm.max_reciprocal_balance_err, 1e-14)
        self.assertLess(abs(float(res_mh.estimate)), 1e-13)
        self.assertLess(res_mh.max_reciprocal_balance_err, 1e-14)
        self.assertGreater(res_hrm.total_weight, res_mh.total_weight)
        self.assertGreater(res_hrm.kish_neff, res_mh.kish_neff)

        # Unequal exposure pi_0 = 3.5, pi_leaf = 1.0 (core_method_synthesis.md §3 verification)
        pi = np.ones(n_nodes, dtype=np.float64)
        pi[0] = 3.5
        res_hrm_pi = StratifiedTwinMatcher(edge_weight_mode="symmetric_harmonic").match_graph(
            n_nodes, edges, feat, event_weights=pi, exposures=pi
        )
        res_mh_pi = StratifiedTwinMatcher(edge_weight_mode="metropolis_hastings").match_graph(
            n_nodes, edges, feat, event_weights=pi, exposures=pi
        )
        res_bad_pi = StratifiedTwinMatcher(edge_weight_mode="symmetric_harmonic").match_graph(
            n_nodes, edges, feat, event_weights=pi, exposures=None
        )
        self.assertLess(abs(float(res_hrm_pi.estimate)), 1e-13)
        self.assertLess(res_hrm_pi.max_reciprocal_balance_err, 1e-14)
        self.assertLess(abs(float(res_mh_pi.estimate)), 1e-13)
        self.assertLess(res_mh_pi.max_reciprocal_balance_err, 1e-14)
        self.assertGreater(abs(float(res_bad_pi.estimate)), 0.25)

    def test_mask_edge_islands_bias_and_both_strands_oriented_rescue(self) -> None:
        rng = np.random.default_rng(404)
        # 120 valid 600-bp islands separated by 500-bp masked gaps; boundary-decaying feature
        n_isl = 120
        pos_list, feat_list, blk_list = [], [], []
        for idx in range(n_isl):
            base = idx * 1100
            local = np.sort(rng.choice(600, size=20, replace=False))
            d_edge = np.minimum(local, 599 - local)
            pos_list.append(base + local)
            feat_list.append(0.8 * np.exp(-d_edge / 100.0))
            blk_list.append(np.full(local.size, idx, dtype=np.int64))
        pos = np.concatenate(pos_list)
        feat_det = np.concatenate(feat_list)
        blks = np.concatenate(blk_list)
        all_idx = np.arange(pos.size, dtype=np.int64)

        # Exhaustive population expectation on mask-boundary islands
        pop_unw = StratifiedTwinMatcher(d_min=200, d_max=500, k_twins=None, edge_weight_mode="unweighted").match_local_band(pos, feat_det, all_idx)
        pop_hrm = StratifiedTwinMatcher(d_min=200, d_max=500, k_twins=None, edge_weight_mode="symmetric_harmonic").match_local_band(pos, feat_det, all_idx)
        self.assertGreater(abs(float(pop_unw.estimate)), 0.04)
        self.assertLess(abs(float(pop_hrm.estimate)), 1e-12)
        self.assertLess(pop_hrm.max_reciprocal_balance_err, 1e-14)

        # BothStrandsOriented rescues - strand Im(z) where Unoriented cancels
        n_sites = 4000
        pos_s = np.arange(n_sites, dtype=np.int64) * 40
        strands = rng.choice(np.array(["+", "-"]), size=n_sites)
        ev_idx = rng.choice(n_sites, size=240, replace=False)
        is_ev = np.zeros(n_sites, dtype=bool)
        is_ev[ev_idx] = True
        noise = rng.normal(0.0, 0.25, size=n_sites) + 1j * rng.normal(0.0, 0.25, size=n_sites)
        # Planted +90 deg (+2.0j) on oriented strand -> raw genomic '+' projection on '-' strand is -2.0j!
        signal_oriented = np.where(is_ev, 2.0j, 0.0j)
        raw_fwd = np.where(strands == "-", np.conj(signal_oriented), signal_oriented) + noise

        m_unori = StratifiedTwinMatcher(d_min=200, d_max=800, k_twins=8, strand_mode="unoriented", seed=7).match_local_band(
            pos_s, raw_fwd, ev_idx, strands=strands, node_block_ids=pos_s // 10000
        )
        m_ori = StratifiedTwinMatcher(d_min=200, d_max=800, k_twins=8, strand_mode="both_strands_oriented", seed=7).match_local_band(
            pos_s, raw_fwd, ev_idx, strands=strands, node_block_ids=pos_s // 10000
        )
        expected_im = 2.0 * (1.0 - ev_idx.size / n_sites)
        self.assertLess(abs(complex(m_unori.estimate).imag), 0.25)
        self.assertGreater(complex(m_ori.estimate).imag, 1.75)
        self.assertLess(abs(complex(m_ori.estimate).imag - expected_im), 0.12)
        self.assertLess(abs(complex(m_ori.estimate).real), 0.15)
        self.assertEqual(m_ori.n_matched, ev_idx.size)

    def test_coding_frame_3bp_exon_leakage_vs_stratified_matching(self) -> None:
        rng = np.random.default_rng(505)
        # 50 genes, each with 5'UTR [-300, 0) + CDS [0, 900); strong 3.00 bp codon-frame signal in CDS
        pos_l, reg_l, frm_l, feat_l, blk_l, ev_mask_l = [], [], [], [], [], []
        frame_vals = {"noncoding": 0.0, "f0": 1.6, "f1": -0.8, "f2": -0.8}
        for g in range(50):
            base = g * 3000
            utr_p = np.arange(0, 300, 6, dtype=np.int64)
            cds_p = np.arange(300, 1200, 1, dtype=np.int64)
            p_all = np.concatenate((utr_p, cds_p))
            r_all = (["5UTR"] * utr_p.size) + (["CDS"] * cds_p.size)
            f_all = (["noncoding"] * utr_p.size) + [f"f{(int(x) - 300) % 3}" for x in cds_p]
            # Feature = pure 3-bp coding frame periodicity + zero-mean noise (NO true event enrichment!)
            f_sig = np.array([frame_vals[fr] for fr in f_all], dtype=np.float64) + rng.normal(0.0, 0.25, size=p_all.size)
            # Events biased toward CDS frame f0 (e.g. codon-position preference)
            p_ev = np.array([0.08 if fr == "f0" else (0.015 if fr in ("f1", "f2") else 0.02) for fr in f_all])
            ev_m = rng.random(p_all.size) < p_ev
            pos_l.append(base + p_all)
            reg_l.extend(r_all)
            frm_l.extend(f_all)
            feat_l.append(f_sig)
            blk_l.append(np.full(p_all.size, g, dtype=np.int64))
            ev_mask_l.append(ev_m)

        pos = np.concatenate(pos_l)
        feat = np.concatenate(feat_l)
        blks = np.concatenate(blk_l)
        ev_idx = np.flatnonzero(np.concatenate(ev_mask_l))

        unstrat = StratifiedTwinMatcher(
            d_min=60, d_max=240, k_twins=8, stratify_by_frame=False, stratify_by_region=False, seed=11
        ).match_local_band(pos, feat, ev_idx, coding_frame=frm_l, region_class=reg_l, node_block_ids=blks)
        strat = StratifiedTwinMatcher(
            d_min=60, d_max=240, k_twins=8, stratify_by_frame=True, stratify_by_region=True, seed=11
        ).match_local_band(pos, feat, ev_idx, coding_frame=frm_l, region_class=reg_l, node_block_ids=blks)

        z_unstrat = abs(float(unstrat.estimate)) / math.sqrt(float(unstrat.block_cov[0, 0]))
        z_strat = abs(float(strat.estimate)) / math.sqrt(float(strat.block_cov[0, 0]))
        self.assertGreater(abs(float(unstrat.estimate)), 0.70)
        self.assertGreater(z_unstrat, 15.0)
        self.assertLess(abs(float(strat.estimate)), 0.08)
        self.assertLess(z_strat, 2.5)

    def test_explicit_block_labels_permutation_invariance_and_ambiguous_refusal(self) -> None:
        # Steer 229: unsorted all-nodes-are-events must have identical block_cov (< 1e-13)
        rng = np.random.default_rng(7)
        n_nodes = 600
        pos = np.sort(rng.choice(20000, n_nodes, replace=False))
        feat_real = rng.standard_normal(n_nodes)
        feat_cplx = rng.standard_normal(n_nodes) + 1j * rng.standard_normal(n_nodes)
        blk = pos // 2000
        ident, perm = np.arange(n_nodes, dtype=np.int64), rng.permutation(n_nodes)
        matcher = StratifiedTwinMatcher(
            k_twins=None, stratify_by_kmer=False, stratify_by_frame=False, stratify_by_region=False
        )
        for feat in (feat_real, feat_cplx):
            r_id = matcher.match_local_band(pos, feat, ident, node_block_ids=blk)
            r_perm_node = matcher.match_local_band(pos, feat, perm, node_block_ids=blk)
            r_perm_ev = matcher.match_local_band(pos, feat, perm, event_block_ids=blk[perm])
            self.assertLess(abs(r_id.estimate - r_perm_node.estimate), 1e-13)
            self.assertLess(abs(r_id.estimate - r_perm_ev.estimate), 1e-13)
            self.assertEqual(r_id.n_blocks, r_perm_node.n_blocks)
            self.assertEqual(r_id.n_blocks, r_perm_ev.n_blocks)
            self.assertLess(float(np.max(np.abs(r_id.block_cov - r_perm_node.block_cov))), 1e-13)
            self.assertLess(float(np.max(np.abs(r_id.block_cov - r_perm_ev.block_cov))), 1e-13)
        # Ambiguous legacy block_ids, simultaneous node+event args, and shape mismatches MUST raise ValueError
        with self.assertRaises(ValueError):
            matcher.match_local_band(pos, feat_real, perm, block_ids=blk)
        with self.assertRaises(ValueError):
            matcher.match_local_band(pos, feat_real, perm, node_block_ids=blk, event_block_ids=blk[perm])
        with self.assertRaises(ValueError):
            matcher.match_local_band(pos, feat_real, ident[:50], node_block_ids=blk[:50])
        with self.assertRaises(ValueError):
            matcher.match_local_band(pos, feat_real, ident[:50], event_block_ids=blk)


class TestOverdispersed91FreqScoreScan(unittest.TestCase):
    def test_overdispersed_binomial_and_nb_null_calibration_vs_naive(self) -> None:
        rng = np.random.default_rng(606)
        grid = build_competitor_grid()
        nf = int(grid.freqs.size)
        self.assertEqual(nf, 91)
        f0 = int(grid.f0_index)
        self.assertAlmostEqual(float(grid.periods_bp[f0]), 10.3, places=10)

        # Build correlated 91-freq candidate design + nuisance covariates (condition * length + GC)
        n_blk, per_blk = 40, 12
        n = n_blk * per_blk
        blocks = np.repeat(np.arange(n_blk), per_blk)
        cond = rng.integers(0, 2, size=n).astype(np.float64)
        length = rng.normal(0.0, 1.0, size=n)
        gc = rng.normal(0.0, 1.0, size=n)
        x_nuis = np.column_stack((cond, length, gc, cond * length, cond * gc))

        # 1) Beta-Binomial null calibration under heavy overdispersion (rho=0.14, n_trials=40 -> phi ~ 6.5)
        n_trials = np.full(n, 40.0, dtype=np.float64)
        eta_b = -0.3 + 0.5 * cond - 0.35 * length + 0.25 * gc + 0.3 * cond * length
        mu_b = expit(eta_b)
        rho_true = 0.14
        conc = (1.0 - rho_true) / rho_true

        n_mc = 100
        naive_bin_fp, bb_fp, qb_fp, qb_model_fp = 0, 0, 0, 0
        phis_bb, phis_qb = [], []
        for rep in range(n_mc):
            z_cand = rng.normal(0.0, 1.0, size=(n, nf))
            # Inject nuisance correlation into f0 so orthogonalization is genuinely tested
            z_cand[:, f0] = 0.45 * length - 0.35 * gc + rng.normal(0.0, 0.8, size=n)
            p_draw = rng.beta(np.maximum(mu_b * conc, 1e-3), np.maximum((1.0 - mu_b) * conc, 1e-3))
            k_y = rng.binomial(40, p_draw).astype(np.float64)

            res_bb = fit_overdispersed_null_and_scan_91freq(
                k_y, z_cand, family="beta_binomial", n_trials=n_trials, x_nuisance=x_nuis,
                block_ids=blocks, compute_f0_lrt=False, n_boot=60, seed=rep,
            )
            phis_bb.append(res_bb.dispersion_phi)
            if res_bb.p_f0_clustered < 0.05:
                bb_fp += 1
            if rep == 0:
                self.assertLess(res_bb.max_orthogonality_err, 1e-11)
                self.assertEqual(res_bb.p_f0_clustered, res_bb.p_f0_sandwich)
                self.assertIsNone(res_bb.p_f0_lrt_unclustered_diagnostic)
            # Naive unadjusted binomial score (ignoring overdispersion phi -> phi * score_stat_model)
            naive_stat = res_bb.score_stat_model[f0] * res_bb.dispersion_phi
            if float(chi2.sf(naive_stat, 1)) < 0.05:
                naive_bin_fp += 1

            res_qb = fit_overdispersed_null_and_scan_91freq(
                k_y, z_cand, family="quasi_binomial", n_trials=n_trials, x_nuisance=x_nuis,
                block_ids=blocks, compute_f0_lrt=False, n_boot=60, seed=rep,
            )
            phis_qb.append(res_qb.dispersion_phi)
            if res_qb.p_f0_clustered < 0.05:
                qb_fp += 1
            if res_qb.p_f0_model < 0.05:
                qb_model_fp += 1

        self.assertGreater(float(np.mean(phis_bb)), 5.0)
        self.assertGreater(float(np.mean(phis_qb)), 4.5)  # Steer 230: kills phi=1.0 mutant!
        self.assertLessEqual(qb_model_fp / n_mc, 0.12)     # Steer 230: kills phi=1.0 mutant!
        self.assertGreater(naive_bin_fp / n_mc, 0.45)
        self.assertLessEqual(bb_fp / n_mc, 0.11)
        self.assertLessEqual(qb_fp / n_mc, 0.11)

        # 2) Negative-Binomial null calibration under heavy overdispersion (alpha=0.80, mu~9 -> phi ~ 8.2)
        from investigations.tree_of_life.pos_lab.inference_bounds import _fit_nb2_irls
        x_int = np.column_stack((np.ones(n, dtype=np.float64), x_nuis))
        log_exp = rng.normal(0.0, 0.3, size=n)
        mu_nb = np.exp(2.1 + 0.3 * gc - 0.25 * length + log_exp)
        alpha_true = 0.80
        naive_pois_fp, nb_fp = 0, 0
        phis_nb = []
        for rep in range(n_mc):
            z_cand = rng.normal(0.0, 1.0, size=(n, nf))
            z_cand[:, f0] = 0.4 * gc + rng.normal(0.0, 0.9, size=n)
            th = 1.0 / alpha_true
            lam = rng.gamma(shape=th, scale=mu_nb / th)
            y_cnt = rng.poisson(lam).astype(np.float64)
            res_nb = fit_overdispersed_null_and_scan_91freq(
                y_cnt, z_cand, family="negbin", x_nuisance=x_nuis, offset=log_exp,
                block_ids=blocks, compute_f0_lrt=False, n_boot=60, seed=1000 + rep,
            )
            phis_nb.append(res_nb.dispersion_phi)
            if res_nb.p_f0_sandwich < 0.05:
                nb_fp += 1
            # True naive Poisson score test (alpha = 0, ignoring overdispersion)
            _, mu_p, _ = _fit_nb2_irls(x_int, y_cnt, log_exp, 1e-8, fixed_alpha=0.0)
            wp = np.maximum(mu_p, 1e-12)
            sw_p = np.sqrt(wp)
            ux_p, sx_p, _ = np.linalg.svd(x_int * sw_p[:, None], full_matrices=False)
            qx_p = ux_p[:, sx_p > 1e-12 * float(sx_p[0])]
            zf = z_cand[:, f0]
            zp = zf - (1.0 / sw_p) * (qx_p @ (qx_p.T @ (zf * sw_p)))
            u_p = float(np.sum((y_cnt - mu_p) * zp))
            if float(chi2.sf(u_p * u_p / float(np.sum(wp * zp * zp)), 1)) < 0.05:
                naive_pois_fp += 1

        self.assertGreater(float(np.mean(phis_nb)), 5.0)
        self.assertGreater(naive_pois_fp / n_mc, 0.50)
        self.assertLessEqual(nb_fp / n_mc, 0.11)

    def test_planted_10p3bp_recovery_rival_margin_and_2df_complex(self) -> None:
        rng = np.random.default_rng(707)
        grid = build_competitor_grid()
        nf, f0 = int(grid.freqs.size), int(grid.f0_index)
        n_blk, per_blk = 50, 20
        n = n_blk * per_blk
        blocks = np.repeat(np.arange(n_blk), per_blk)
        x_nuis = rng.normal(0.0, 1.0, size=(n, 3))
        z_cand = rng.normal(0.0, 1.0, size=(n, nf))
        # Realistic spectral smoothness around f0 inside target band, orthogonal off-band
        z_cand[:, f0] = 0.3 * x_nuis[:, 0] + rng.normal(0.0, 1.0, size=n)

        # A) Planted Beta-Binomial 10.3 bp signal (beta = 0.38, rho = 0.10)
        n_trials = np.full(n, 40.0)
        mu_bb = expit(-0.2 + 0.4 * x_nuis[:, 0] - 0.3 * x_nuis[:, 1] + 0.38 * z_cand[:, f0])
        conc = 9.0
        k_y = rng.binomial(40, rng.beta(mu_bb * conc, (1.0 - mu_bb) * conc)).astype(np.float64)
        res_bb = fit_overdispersed_null_and_scan_91freq(
            k_y, z_cand, family="beta_binomial", n_trials=n_trials, x_nuisance=x_nuis,
            block_ids=blocks, compute_f0_lrt=True, n_boot=300, seed=19,
        )
        self.assertEqual(res_bb.freqs.size, 91)
        self.assertEqual(res_bb.p_f0_clustered, res_bb.p_f0_sandwich)
        self.assertLess(res_bb.p_f0_clustered, 1e-4)
        self.assertLess(res_bb.p_fwer_on, 0.01)
        self.assertIsNotNone(res_bb.p_f0_lrt_unclustered_diagnostic)
        self.assertLess(float(res_bb.p_f0_lrt_unclustered_diagnostic), 1e-4)
        self.assertGreater(float(res_bb.beta_f0_mle[0]), 0.25)
        self.assertGreater(res_bb.rival_margin_f0, 10.0)
        self.assertTrue(res_bb.simultaneous_beats_offband)
        self.assertGreater(res_bb.r_nb_ratio, 2.5)
        self.assertLess(res_bb.max_orthogonality_err, 1e-11)

        # B) Planted NB2 10.3 bp signal with 2-df complex z_candidates
        z_cplx = rng.normal(0.0, 1.0, size=(n, nf)) + 1j * rng.normal(0.0, 1.0, size=(n, nf))
        log_exp = rng.normal(0.0, 0.25, size=n)
        mu_nb = np.exp(1.8 + 0.3 * x_nuis[:, 0] + 0.30 * np.real(z_cplx[:, f0]) - 0.25 * np.imag(z_cplx[:, f0]) + log_exp)
        lam = rng.gamma(shape=2.0, scale=mu_nb / 2.0)  # alpha_true = 0.5
        y_nb = rng.poisson(lam).astype(np.float64)
        res_nb = fit_overdispersed_null_and_scan_91freq(
            y_nb, z_cplx, family="negbin", x_nuisance=x_nuis, offset=log_exp,
            block_ids=blocks, compute_f0_lrt=True, n_boot=300, seed=29,
        )
        self.assertEqual(res_nb.d_per_freq, 2)
        self.assertEqual(res_nb.p_f0_clustered, res_nb.p_f0_sandwich)
        self.assertLess(res_nb.p_f0_clustered, 1e-4)
        self.assertLess(res_nb.p_fwer_on, 0.01)
        self.assertLess(float(res_nb.p_f0_lrt_unclustered_diagnostic), 1e-4)
        self.assertTrue(res_nb.simultaneous_beats_offband)
        self.assertGreater(float(res_nb.beta_f0_mle[0]), 0.15)
        self.assertLess(float(res_nb.beta_f0_mle[1]), -0.10)

    def test_block_centering_and_quasi_dispersion_mutants(self) -> None:
        # Steer 230: without block centering (e_blk = u_blk), sandwich T2 is bounded by <= B - 1!
        rng = np.random.default_rng(808)
        grid = build_competitor_grid()
        nf, f0 = int(grid.freqs.size), int(grid.f0_index)
        n_blk, per_blk = 20, 30
        n = n_blk * per_blk
        blocks = np.repeat(np.arange(n_blk), per_blk)
        z_cand = rng.normal(0.0, 1.0, size=(n, nf))
        n_trials = np.full(n, 40.0, dtype=np.float64)
        mu = expit(-0.1 + 0.75 * z_cand[:, f0])
        k_y = rng.binomial(40, mu).astype(np.float64)
        res = fit_overdispersed_null_and_scan_91freq(
            k_y, z_cand, family="quasi_binomial", n_trials=n_trials,
            block_ids=blocks, compute_f0_lrt=True, n_boot=80, seed=13,
        )
        # Uncentered sandwich stat cannot exceed (B - 1) = 19.0; centered stat exceeds 100
        self.assertGreater(float(res.score_stat_sandwich[f0]), 50.0)
        self.assertLess(res.p_f0_clustered, 1e-6)
        self.assertEqual(res.p_f0_clustered, res.p_f0_sandwich)
        self.assertIsNotNone(res.lrt_stat_f0_unclustered_diagnostic)
        self.assertIsNotNone(res.p_f0_lrt_unclustered_diagnostic)


class TestStaticHygieneContract(unittest.TestCase):
    def test_zero_ast_asserts_and_loc_budget(self) -> None:
        targets = (
            REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab" / "inference_bounds.py",
            REPO_ROOT / "tests" / "test_pos_lab_inference_bounds.py",
        )
        for path in targets:
            txt = path.read_text(encoding="utf-8")
            n_lines = len(txt.splitlines())
            self.assertLessEqual(n_lines, 680, msg=f"{path.name} has {n_lines} LOC > 680")
            tree = ast.parse(txt, filename=str(path))
            n_asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
            self.assertEqual(n_asserts, 0, msg=f"{path.name} contains {n_asserts} AST assert nodes")


if __name__ == "__main__":
    unittest.main()
