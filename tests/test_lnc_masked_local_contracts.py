"""Deterministic contracts, 6 broken-oracle challenges, & R=25 adversarial probe for WP2.

Tests ``masked_local_projector.py`` and ``masked_local_models.py`` against every contract in
``docs/latent_nucleosome_coordinates/08_REVIEW_AND_MASKED_LOCAL_PHYSICAL_BENCHMARK.md`` §§3–6
and ``AGENTS.md`` Rule 12. Zero bare ``assert`` statements (100% ``python3 -O`` enforced).
"""
from __future__ import annotations

import ast
import math
from pathlib import Path
import time
import unittest

import numpy as np

from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.conditional_fit import log_i0
from investigations.latent_nucleosome.coordinates import CORE_BONDS, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import project_sequence_field
from investigations.latent_nucleosome.masked_local_models import (
    LOCAL_MODEL_KINDS, FittedLocalModel, MaskedLocalBatch,
    _nll_grad_fisher_local, build_buffered_locus_folds, build_masked_local_batch,
    compute_local_moments_and_calibration, compute_schur_choice_information,
    evaluate_cross_species_local_transfer, evaluate_joint_txy_txx_outer_folds,
    evaluate_paired_arm_contrast, fit_local_model, forward_local_log_probs, run_local_buffered_cv,
)
from investigations.latent_nucleosome.masked_local_projector import (
    ALL_GEOMETRY_ARMS, HOLE_RADII_ARMS, PRODUCTION_ARMS, PRODUCTION_MIN_BONDS,
    REMOTE_DISPLACEMENTS_BP, SHORT_TRACT_DIAGNOSTIC_ARMS,
    build_geometry_spec, central_hole_interval, check_design_rank, compute_octamer_overlap,
    direct_dense_wls_masked_reference, evaluate_register_score,
    extract_visible_flex_pos_ws_features, extract_visible_local_baseline_features,
    mask_sequence_to_visible, project_masked_local, project_masked_local_batch,
)
from investigations.tree_of_life.pos_lab.masking_gls import WW_SS_LUT, reverse_complement_encoded

_REPO_ROOT = Path(__file__).resolve().parents[1]


def _rand_dna(rng: np.random.Generator, length: int, p_at: float = 0.52) -> np.ndarray:
    p = np.array([0.5 * p_at, 0.5 * (1.0 - p_at), 0.5 * (1.0 - p_at), 0.5 * p_at], dtype=np.float64)
    return rng.choice(np.arange(4, dtype=np.uint8), size=int(length), p=p)


def _periodic_dna(rng: np.random.Generator, length: int, amp: float = 0.42, phase: float = 0.0, omega: float = OMEGA_10P3) -> np.ndarray:
    pos = np.arange(int(length), dtype=np.float64)
    p_at = np.clip(0.5 + amp * np.cos(omega * pos + phase), 0.05, 0.95)
    u = rng.random(int(length))
    is_at = u < p_at
    pick_hi = rng.random(int(length)) < 0.5
    return np.where(is_at, np.where(pick_hi, 0, 3), np.where(pick_hi, 1, 2)).astype(np.uint8)


def _sim_dyads_from_model(rng: np.random.Generator, seq: np.ndarray, centers: np.ndarray, kernel: AssayKernel, beta: float, half_y: int = 20, mean_depth: float = 12.0, uneven_blocks: bool = False) -> np.ndarray:
    n_seq = int(seq.size)
    dense = np.zeros(n_seq, dtype=np.float64)
    h_psf = int(kernel.halo_bp)
    k_mat, _ = kernel.matrix_for_tile(2 * half_y + 1, h_psf)
    y_offs = np.arange(-half_y, half_y + 1, dtype=np.int64)
    d_offs = np.arange(-(half_y + h_psf), half_y + h_psf + 1, dtype=np.int64)
    proj = project_masked_local_batch(seq, centers, "Full")
    for i, c in enumerate(centers.tolist()):
        r_d = evaluate_register_score(proj.re_z[i], proj.im_z[i], d_offs)
        w = np.exp(beta * r_d - float(np.max(beta * r_d)))
        q = k_mat @ w; q /= float(np.sum(q))
        lam = mean_depth * (10.0 if (uneven_blocks and (i % 5 == 0)) else (0.35 if (uneven_blocks and (i % 3 == 1)) else 1.0))
        n_i = int(rng.poisson(lam))
        if n_i > 0:
            dense[c + y_offs] += rng.multinomial(n_i, q)
    return dense


class TestMaskedLocalContracts(unittest.TestCase):
    """Comprehensive deterministic, oracle, and adversarial tests for WP2."""

    def test_01_static_hygiene_no_asserts_loc_and_no_forbidden_terms(self) -> None:
        forbidden = ("".join(("cr", "ispr")), "".join(("ca", "s9")), "".join(("ca", "s13")))
        for rel in (
            "investigations/latent_nucleosome/masked_local_projector.py",
            "investigations/latent_nucleosome/masked_local_models.py",
            "tests/test_lnc_masked_local_contracts.py",
        ):
            src = (_REPO_ROOT / rel).read_text(encoding="utf-8")
            n_lines = len(src.splitlines())
            self.assertLessEqual(n_lines, 540, f"{rel} has {n_lines} LOC > 540")
            tree = ast.parse(src)
            n_assert = sum(isinstance(n, ast.Assert) for n in ast.walk(tree))
            self.assertEqual(n_assert, 0, f"{rel} contains {n_assert} AST assert nodes")
            low = src.lower()
            for tok in forbidden:
                self.assertNotIn(tok, low, f"Forbidden token {tok!r} in {rel}")

    def test_02_ww_ss_additive_identity_and_hole_geometry_counts(self) -> None:
        # Verify exact WW-SS = (x_i + x_{i+1}) / 2 on all 16 dinucleotides
        x_base = np.array([1.0, -1.0, -1.0, 1.0], dtype=np.float64)
        for a in range(4):
            for b in range(4):
                self.assertAlmostEqual(float(WW_SS_LUT[a * 4 + b]), 0.5 * (x_base[a] + x_base[b]), places=15)

        rng = np.random.default_rng(101)
        seq = _rand_dna(rng, 1000)
        c = 500
        for arm, m in HOLE_RADII_ARMS.items():
            spec = build_geometry_spec(arm, c)
            self.assertEqual(spec.evaluator_tier, "production")
            self.assertEqual(spec.min_required_steps, PRODUCTION_MIN_BONDS)
            self.assertEqual(spec.hidden_steps, 2 * m)
            self.assertEqual(spec.nominal_steps, CORE_BONDS - 2 * m)
            lo, hi = central_hole_interval(c, m)
            self.assertEqual(hi - lo, 0 if m == 0 else (2 * m - 1))
            rec = project_masked_local(seq, c, arm)
            self.assertTrue(rec.is_valid)
            self.assertEqual(rec.hidden_steps, 2 * m)
            self.assertEqual(rec.natural_gap_steps, 0)
            self.assertEqual(rec.n_retained_steps, CORE_BONDS - 2 * m)

        # At H25 (96 nominal steps), 1 natural N in visible flank MUST fail production 96-bond guard
        seq_gap = seq.copy(); seq_gap[c + 40] = 4
        rec_h25_gap = project_masked_local(seq_gap, c, "H25")
        self.assertFalse(rec_h25_gap.is_valid)
        self.assertEqual(rec_h25_gap.hidden_steps, 50)
        self.assertEqual(rec_h25_gap.natural_gap_steps, 2)
        self.assertEqual(rec_h25_gap.n_retained_steps, 94)

        # Production field_projector 96-bond floor untouched
        fld = project_sequence_field(seq_gap, hard_mask=None)
        self.assertTrue(bool(fld.valid_center[c]))
        hm_h25 = np.zeros(seq.size, dtype=bool); hm_h25[c - 24 : c + 25] = True
        fld_h25 = project_sequence_field(seq_gap, hard_mask=hm_h25)
        self.assertFalse(bool(fld_h25.valid_center[c]))

    def test_03_dense_wls_parity_fractional_origins_rc_symmetry_and_overlap(self) -> None:
        rng = np.random.default_rng(202)
        seq = _periodic_dna(rng, 1000, amp=0.40, phase=0.7)
        c = 500
        prot = ((c - 18, c - 8), (c + 5, c + 14))
        for deg in (0, 2):
            for arm in ALL_GEOMETRY_ARMS:
                if arm == "Joint12":
                    rec = project_masked_local(seq, c, arm, detrend_degree=deg)
                    self.assertTrue(rec.is_valid)
                    rl = project_masked_local(seq, c, "L12", detrend_degree=deg)
                    rr = project_masked_local(seq, c, "R12", detrend_degree=deg)
                    self.assertLess(abs(rec.z_left - rl.z), 1e-14)
                    self.assertLess(abs(rec.z_right - rr.z), 1e-14)
                    continue
                spec = build_geometry_spec(arm, c, protected_intervals=prot if arm == "Real_holes" else None, exon_h=1)
                rec = project_masked_local(seq, c, arm, detrend_degree=deg, protected_intervals=prot if arm == "Real_holes" else None, exon_h=1)
                self.assertTrue(rec.is_valid, f"Arm {arm} deg={deg} failed: {rec.fail_reason}")
                self.assertLessEqual(rec.cond_g2, 10.0)
                z_dense = direct_dense_wls_masked_reference(seq, spec, detrend_degree=deg, reference_origin="center")
                self.assertLess(abs(rec.z - z_dense), 1e-12, f"Dense WLS mismatch for {arm} deg={deg}")
                b_res = project_masked_local_batch(seq, [c], arm, detrend_degree=deg, protected_intervals_per_center=[prot] if arm == "Real_holes" else None, exon_h_per_center=[1] if arm == "Exon_replay" else None)
                self.assertLess(abs(complex(b_res.re_z[0], b_res.im_z[0]) - rec.z), 1e-13)

        # Exact half-base displacements & RC mirror symmetry on Remote arms & L12/R12 (incl. flex_pos_ws!)
        rc_seq = reverse_complement_encoded(seq)
        c_rc = seq.size - 1 - c
        d_off_s = np.arange(-20, 21, dtype=np.int64)
        for l_arm, r_arm in (("L12", "R12"), ("Remote_L_60", "Remote_R_60"), ("Remote_L_73", "Remote_R_73"), ("Remote_L_90", "Remote_R_90")):
            spec_l, spec_r = build_geometry_spec(l_arm, c), build_geometry_spec(r_arm, c)
            if l_arm in REMOTE_DISPLACEMENTS_BP:
                self.assertAlmostEqual(0.5 * (spec_l.crop_start + spec_l.crop_end - 1) - c, REMOTE_DISPLACEMENTS_BP[l_arm], places=12)
                self.assertAlmostEqual(0.5 * (spec_r.crop_start + spec_r.crop_end - 1) - c, REMOTE_DISPLACEMENTS_BP[r_arm], places=12)
            zl = project_masked_local(seq, c, l_arm).z
            zr_rc = project_masked_local(rc_seq, c_rc, r_arm).z
            self.assertLess(abs(zr_rc - np.conj(zl)), 1e-13, f"RC mirror failed for {l_arm}/{r_arm}")
            hs_f = 152 if l_arm in REMOTE_DISPLACEMENTS_BP else 73
            fl = extract_visible_flex_pos_ws_features(seq, spec_l, d_off_s, max_half_span=hs_f)
            fr_rc = extract_visible_flex_pos_ws_features(rc_seq, build_geometry_spec(r_arm, c_rc), -d_off_s, max_half_span=hs_f)
            self.assertLess(float(np.max(np.abs(fl - fr_rc))), 1e-14, f"flex_pos_ws RC mirror failed for {l_arm}/{r_arm}")

        # Octamer overlap helper exact check & Exon_replay (h, strand) geometry parity
        ov60 = compute_octamer_overlap(build_geometry_spec("Remote_R_60", c), d_offsets=(-20, 0, 20))
        self.assertEqual(ov60["overlap_bases"].tolist(), [17, 37, 48])
        self.assertEqual(ov60["overlap_steps"].tolist(), [16, 36, 47])
        ov90 = compute_octamer_overlap(build_geometry_spec("Remote_R_90", c), d_offsets=(-20, 0, 20))
        self.assertEqual(ov90["overlap_bases"].tolist(), [0, 7, 27])
        for h_val in (0, 1, 2):
            for st_val in (1, -1):
                sp_ex = build_geometry_spec("Exon_replay", c, exon_h=h_val, exon_strand=st_val)
                self.assertEqual(sp_ex.crop_end - sp_ex.crop_start, 93)
                self.assertEqual(sp_ex.nominal_steps, 92)
                if st_val == 1: self.assertGreaterEqual(sp_ex.crop_start, c + 27)
                else: self.assertLessEqual(sp_ex.crop_end, c - 26)
                rec_ex = project_masked_local(seq, c, "Exon_replay", exon_h=h_val, exon_strand=st_val)
                self.assertLess(abs(rec_ex.z - direct_dense_wls_masked_reference(seq, sp_ex, reference_origin="center")), 1e-12)

    def test_04_hidden_base_replacement_invariance_and_broken_leak_oracle(self) -> None:
        rng = np.random.default_rng(303)
        seq0 = _periodic_dna(rng, 2500, amp=0.35, phase=0.2)
        centers = np.array([300, 900, 1500, 2100], dtype=np.int64)
        kern = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=41)
        counts = _sim_dyads_from_model(rng, seq0, centers, kern, beta=0.6, half_y=20, mean_depth=25.0)

        test_arms = ("H5", "H12", "H25", "L12", "R12", "Joint12", "Remote_L_73", "Remote_R_73", "Exon_replay")
        for arm in test_arms:
            b0 = build_masked_local_batch("chr1", seq0, centers, counts, arm=arm, family="F", half_y=20, kernel=kern, include_flex=True)
            mk = "F_Joint12" if arm == "Joint12" else "F_R"
            fit0 = fit_local_model(b0, kern, mk, ridge_l2=1e-3)
            fwd0 = forward_local_log_probs(fit0, b0, mk, kern)
            flx0 = fit_local_model(b0, kern, "flex_pos_ws", ridge_l2=10.0)
            ffx0 = forward_local_log_probs(flx0, b0, "flex_pos_ws", kern)

            # Build 3 overwritten sequences replacing ALL hidden bases for every center
            for mode in ("A", "G", "comp"):
                seq_alt = seq0.copy()
                for c in centers.tolist():
                    spec = build_geometry_spec(arm, c)
                    vis_global = np.zeros(seq0.size, dtype=bool)
                    vis_global[spec.crop_start : spec.crop_end] = spec.visible_base_mask
                    lo_d, hi_d = max(0, c - 130), min(seq0.size, c + 131)
                    hid_idx = np.arange(lo_d, hi_d)[~vis_global[lo_d:hi_d]]
                    if mode == "A": seq_alt[hid_idx] = 0
                    elif mode == "G": seq_alt[hid_idx] = 2
                    else: seq_alt[hid_idx] = 3 - seq_alt[hid_idx]

                b1 = build_masked_local_batch("chr1", seq_alt, centers, counts, arm=arm, family="F", half_y=20, kernel=kern, include_flex=True)
                self.assertLessEqual(float(np.max(np.abs(b1.z_center - b0.z_center))), 1e-15)
                self.assertLessEqual(float(np.max(np.abs(b1.X_B_ext - b0.X_B_ext))), 1e-15)
                self.assertLessEqual(float(np.max(np.abs(b1.X_flex_ext - b0.X_flex_ext))), 1e-15)
                fit1 = fit_local_model(b1, kern, mk, ridge_l2=1e-3)
                fwd1 = forward_local_log_probs(fit1, b1, mk, kern)
                self.assertLessEqual(float(np.max(np.abs(fit1.feature_mean_B - fit0.feature_mean_B))), 1e-15)
                self.assertLessEqual(float(np.max(np.abs(fit1.theta - fit0.theta))), 1e-15)
                self.assertLessEqual(float(np.max(np.abs(fwd1.probs_y - fwd0.probs_y))), 1e-15)
                flx1 = fit_local_model(b1, kern, "flex_pos_ws", ridge_l2=10.0)
                ffx1 = forward_local_log_probs(flx1, b1, "flex_pos_ws", kern)
                self.assertLessEqual(float(np.max(np.abs(ffx1.probs_y - ffx0.probs_y))), 1e-15)

        # Family M hidden-base invariance on H12
        bm0 = build_masked_local_batch("chr1", seq0, centers, counts, arm="H12", family="M", half_y=20, kernel=kern, include_flex=False)
        seq_m_alt = seq0.copy()
        for c in centers.tolist():
            lo, hi = central_hole_interval(c, 12); seq_m_alt[lo:hi] = 2
        bm1 = build_masked_local_batch("chr1", seq_m_alt, centers, counts, arm="H12", family="M", half_y=20, kernel=kern, include_flex=False)
        self.assertLessEqual(float(np.max(np.abs(bm1.re_z_ext - bm0.re_z_ext))), 1e-15)
        self.assertLessEqual(float(np.max(np.abs(bm1.X_B_ext - bm0.X_B_ext))), 1e-15)

        # Visible high-leverage edit MUST move projection
        seq_vis = seq0.copy()
        seq_vis[centers[0] + 20 : centers[0] + 45] = 0
        self.assertGreater(abs(project_masked_local(seq_vis, int(centers[0]), "H12").z - project_masked_local(seq0, int(centers[0]), "H12").z), 1e-3)

        # Broken feature-leakage comparator (exposing just 1 hidden base at c to GC feature) MUST FAIL!
        c0 = int(centers[0])
        spec12 = build_geometry_spec("H12", c0)
        seq_a, seq_g = seq0.copy(), seq0.copy(); seq_a[c0], seq_g[c0] = 0, 2
        vis_gc_a = extract_visible_local_baseline_features(seq_a, spec12, b0.d_offsets)[1]["gc_vis"]
        vis_gc_g = extract_visible_local_baseline_features(seq_g, spec12, b0.d_offsets)[1]["gc_vis"]
        self.assertEqual(vis_gc_a, vis_gc_g)
        leaky_a = float(np.mean((seq_a[c0 - 73 : c0 + 74] == 1) | (seq_a[c0 - 73 : c0 + 74] == 2)))
        leaky_g = float(np.mean((seq_g[c0 - 73 : c0 + 74] == 1) | (seq_g[c0 - 73 : c0 + 74] == 2)))
        self.assertGreater(abs(leaky_g - leaky_a), 1e-3)

    def test_05_non_erasure_constant_cancellation_gradients_reload_and_nesting(self) -> None:
        rng = np.random.default_rng(404)
        seq = _periodic_dna(rng, 2000, amp=0.38)
        centers = np.array([350, 850, 1350, 1700], dtype=np.int64)
        kern41 = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=41)
        kern21 = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=21)
        counts = _sim_dyads_from_model(rng, seq, centers, kern41, beta=0.7, half_y=20, mean_depth=30.0)
        # Ensure nonzero counts strictly inside H12 hole [c-11, c+12)
        for c in centers.tolist(): counts[c] += 5.0

        # Non-erasure: Full and H12 have IDENTICAL counts_y and exposure_ext on Y_i=[-20,+20], [-10,+10], [-30,+30]
        kern61 = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=61)
        for hy, kn in ((20, kern41), (10, kern21), (30, kern61)):
            bf = build_masked_local_batch("chr1", seq, centers, counts, arm="Full", family="F", half_y=hy, kernel=kn)
            bh = build_masked_local_batch("chr1", seq, centers, counts, arm="H12", family="F", half_y=hy, kernel=kn)
            self.assertTrue(np.array_equal(bf.counts_y, bh.counts_y))
            self.assertTrue(np.array_equal(bf.exposure_ext, bh.exposure_ext))

        # Empty-locus tracking without silent erasure or uniform fabrication
        c_with_empty = np.array([350, 600, 850, 1350, 1700], dtype=np.int64)
        counts_emp = counts.copy(); counts_emp[570:631] = 0.0
        b_emp = build_masked_local_batch("chr1", seq, c_with_empty, counts_emp, arm="H12", family="F", half_y=20, kernel=kern41)
        self.assertEqual(b_emp.n_empty_excluded, 1)
        self.assertAlmostEqual(b_emp.empty_fraction, 0.20, places=12)

        # Constant-term cancellation: adding gamma*|z_c|^2 - log I_0(beta*|z_c|) cancels to < 1e-14
        bh = build_masked_local_batch("chr1", seq, centers, counts, arm="H12", family="F", half_y=20, kernel=kern41)
        fit_f = fit_local_model(bh, kern41, "F_R", ridge_l2=1e-4)
        r0 = forward_local_log_probs(fit_f, bh, "F_R", kern41)
        c_off = 2.3 * (np.abs(bh.z_center) ** 2) - log_i0(0.9 * np.abs(bh.z_center))
        r1 = forward_local_log_probs(fit_f, bh, "F_R", kern41, constant_locus_offset=c_off)
        self.assertLess(float(np.max(np.abs(r0.probs_y - r1.probs_y))), 1e-14)
        self.assertLess(float(np.max(np.abs(r0.log_probs_y - r1.log_probs_y))), 1e-14)
        self.assertLess(float(np.max(np.abs(np.sum(r0.probs_y, axis=1) - 1.0))), 1e-14)

        # Reload parity < 1e-13
        r_rel = forward_local_log_probs(FittedLocalModel.from_json(fit_f.to_json()), bh)
        self.assertLess(float(np.max(np.abs(r0.log_probs_y - r_rel.log_probs_y))), 1e-13)

        # Design rank check: flex_pos_ws spans harmonic on Full, B_local does not
        bf = build_masked_local_batch("chr1", seq, centers, counts, arm="Full", family="F", half_y=20, kernel=kern41)
        r_mat = -bf.re_z_ext
        rk_b = check_design_rank(bf.X_B_ext, bf.exposure_ext, r_mat)
        rk_f = check_design_rank(bf.X_flex_ext, bf.exposure_ext, r_mat)
        self.assertGreater(rk_f["harmonic_r2"], 0.90)
        self.assertLess(rk_b["harmonic_r2"], 0.50)

        # Finite-difference gradient check across B_support, F_R, F_Joint12, F_Joint12_complex, flex_pos_ws, M_B_env, M_R_nested, M_R_pure
        bj = build_masked_local_batch("chr1", seq, centers, counts, arm="Joint12", family="F", half_y=20, kernel=kern41)
        bm = build_masked_local_batch("chr1", seq, centers, counts, arm="H12", family="M", half_y=20, kernel=kern41, include_flex=False)
        for batch_t, mk in ((bh, "B_support"), (bh, "F_R"), (bj, "F_Joint12"), (bj, "F_Joint12_complex"), (bh, "flex_pos_ws"), (bm, "M_B_env"), (bm, "M_R_nested"), (bm, "M_R_pure")):
            fm = fit_local_model(batch_t, kern41, mk, ridge_l2=1.0, n_fisher_steps=1, max_lbfgs_iter=5)
            _, grad, _ = _nll_grad_fisher_local(fm.theta, batch_t, mk, kern41, fm.feature_mean_B, fm.feature_sd_B, fm.feature_mean_flex, fm.feature_sd_flex, None, fm.ridge_l2, False)
            self.assertTrue(bool(np.all(np.isfinite(grad))))
            eps = 1e-6
            for j in (0, fm.theta.size - 1):
                tp, tm = fm.theta.copy(), fm.theta.copy(); tp[j] += eps; tm[j] -= eps
                vp = _nll_grad_fisher_local(tp, batch_t, mk, kern41, fm.feature_mean_B, fm.feature_sd_B, fm.feature_mean_flex, fm.feature_sd_flex, None, fm.ridge_l2, False)[0]
                vm = _nll_grad_fisher_local(tm, batch_t, mk, kern41, fm.feature_mean_B, fm.feature_sd_B, fm.feature_mean_flex, fm.feature_sd_flex, None, fm.ridge_l2, False)[0]
                self.assertLess(abs(grad[j] - (vp - vm) / (2.0 * eps)), 1e-5, f"Grad check failed for {mk} idx {j}")

        # True nesting: M_R_nested with beta=0 equals M_B_env to < 1e-14
        f_env = fit_local_model(bm, kern41, "M_B_env", ridge_l2=1e-3)
        r_env = forward_local_log_probs(f_env, bm, "M_B_env", kern41)
        r_nst = forward_local_log_probs(np.concatenate([f_env.theta, [0.0]]), bm, "M_R_nested", kern41, feature_mean_B=f_env.feature_mean_B, feature_sd_B=f_env.feature_sd_B)
        self.assertLess(float(np.max(np.abs(r_env.log_probs_y - r_nst.log_probs_y))), 1e-14)

        # Clipped-M reports support failures when halo exceeds clipped F domain
        bm_clip = build_masked_local_batch("chr1", seq, centers, counts, arm="H25", family="M", half_y=20, kernel=kern41, include_flex=False, clip_m_to_f_domain=True)
        self.assertGreater(bm_clip.receipt_summary["m_support_failures"], 0)

        # Zero-support refusal
        zero_exp = MaskedLocalBatch(bh.chroms, bh.centers, bh.block_ids, bh.strata, bh.arm, bh.family, bh.half_y, bh.halo_bp, bh.counts_y, np.zeros_like(bh.exposure_ext), bh.X_B_ext, bh.re_z_ext, bh.im_z_ext, bh.z_center, bh.valid_mask)
        with self.assertRaises(ValueError):
            forward_local_log_probs(fit_f, zero_exp, "F_R", kern41)

    def test_06_lever_arm_permutation_schur_txy_txx_and_broken_oracles(self) -> None:
        rng = np.random.default_rng(505)
        # 1. Exact lever-arm identity on shared posterior vs moving-window departure (Oracle #6)
        y_offs = np.arange(-20, 21, dtype=np.float64)
        p_b = np.full(41, 1.0 / 41.0)
        p_m = np.exp(0.6 * np.cos(OMEGA_10P3 * y_offs + 0.4)); p_m /= float(np.sum(p_m))
        dr0 = complex(np.sum((p_m - p_b) * np.exp(-1j * OMEGA_10P3 * y_offs)))
        for delta in (2.0, 5.0, 10.3):
            dr_d = complex(np.sum((p_m - p_b) * np.exp(1j * OMEGA_10P3 * (delta - y_offs))))
            self.assertLess(abs(abs(dr_d) - abs(dr0)), 1e-14)
            self.assertLess(abs(abs(dr_d - dr0) / abs(dr0) - 2.0 * abs(math.sin(0.5 * OMEGA_10P3 * delta))), 1e-14)

        # Moving-window departure: Family M varies |z_d| across d while Family F has constant |z_c|
        seq_m = _rand_dna(rng, 800)
        c_arr = np.array([300, 500], dtype=np.int64)
        kern = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=41)
        dc_m = np.ones(800, dtype=np.float64)
        bf_m = build_masked_local_batch("chr1", seq_m, c_arr, dc_m, arm="H12", family="F", half_y=20, kernel=kern)
        bm_m = build_masked_local_batch("chr1", seq_m, c_arr, dc_m, arm="H12", family="M", half_y=20, kernel=kern, include_flex=False)
        self.assertLess(float(np.max(np.std(np.hypot(bf_m.re_z_ext, bf_m.im_z_ext), axis=1))), 1e-14)
        self.assertGreater(float(np.min(np.std(np.hypot(bm_m.re_z_ext, bm_m.im_z_ext), axis=1))), 1e-3)

        # 2. Candidate order / winner permutation invariance & analytical Schur Fisher check
        x_sets, p_sets = [], []
        for _ in range(40):
            x = np.column_stack([np.array([-1.0, 1.0]), rng.normal(size=2)])
            x_sets.append(x); p_sets.append(np.array([0.5, 0.5]))
        sc0 = compute_schur_choice_information(x_sets, p_sets, target_cols=[0])
        # Permute candidate rows (and flip winner identity) -> identical Schur Fisher info
        perm_x = [x[::-1] for x in x_sets]; perm_p = [p[::-1] for p in p_sets]
        sc1 = compute_schur_choice_information(perm_x, perm_p, target_cols=[0])
        self.assertLess(abs(sc0["weakest_eigenvalue"] - sc1["weakest_eigenvalue"]), 1e-12)
        # Pure orthogonal binary balanced check: 1-df & exact 2-df chi2/ncx2 + k>1 subset covariance
        sc_exact = compute_schur_choice_information([np.array([[-1.0], [1.0]]) for _ in range(40)], [np.array([0.5, 0.5]) for _ in range(40)], target_cols=[0])
        self.assertAlmostEqual(sc_exact["weakest_eigenvalue"], 40.0, places=12)
        self.assertAlmostEqual(sc_exact["ncp_required"], 7.84886, places=3)
        sc_2df = compute_schur_choice_information([np.array([[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]) for _ in range(20)], [np.full(4, 0.25) for _ in range(20)], target_cols=[0, 1], n_selected_sets=[2] * 20)
        self.assertAlmostEqual(sc_2df["ncp_required"], 9.63469, places=3)
        # Uniform M=4, k=2 subset scale factor k*(M-k)/(M-1) = 4/3 vs k=1 (10.0 * 4/3 = 13.3333)
        self.assertAlmostEqual(sc_2df["weakest_eigenvalue"], 40.0 / 3.0, places=10)

        # 3. Oracles #2 (optimising noise), #3 (shared fold / pair leak), #4 (+1 bp export shift), #5 (coding frame break)
        n_blk, l_per_blk = 10, 4
        n_seq = n_blk * 150_000 + 20_000
        seq_null = _rand_dna(rng, n_seq)
        c_null = np.array([b * 150_000 + 1000 + k * 600 for b in range(n_blk) for k in range(l_per_blk)], dtype=np.int64)
        dc_null = _sim_dyads_from_model(rng, seq_null, c_null, kern, beta=0.0, half_y=20, mean_depth=15.0)
        b_null = build_masked_local_batch("chr1", seq_null, c_null, dc_null, arm="H12", family="F", half_y=20, kernel=kern, include_flex=False)
        cv_null = run_local_buffered_cv(b_null, kern, "F_R", "B_local", n_folds=5, buffer_bp=100_000, n_boot=100, seed=7)
        self.assertLess(cv_null.equal_block_gain, 0.01)
        # Broken Oracle #2: per-locus phase optimisation on evaluation dyads creates huge spurious gain!
        y_o = b_null.y_offsets.astype(np.float64)
        p_obs = b_null.counts_y / np.maximum(np.sum(b_null.counts_y, axis=1, keepdims=True), 1e-15)
        obs_ph = np.angle(p_obs @ np.exp(1j * OMEGA_10P3 * y_o))
        broken_gains = []
        for i in range(b_null.n_loci):
            q_br = np.exp(0.4 * np.cos(OMEGA_10P3 * y_o - obs_ph[i])); q_br /= float(np.sum(q_br))
            broken_gains.append(float(np.sum(p_obs[i] * np.log(q_br * 41.0))))
        self.assertGreater(float(np.mean(broken_gains)), 0.03)

        # Broken Oracle #3: paired signal (block-independent phases!) vs distant block reassignment null
        seq_sig = _rand_dna(rng, n_seq)
        for b in range(n_blk):
            b_lo, b_hi = b * 150_000, b * 150_000 + 6_000
            seq_sig[b_lo:b_hi] = _periodic_dna(rng, b_hi - b_lo, amp=0.42, phase=float(rng.uniform(0.0, 2.0 * math.pi)))
        dc_sig = _sim_dyads_from_model(rng, seq_sig, c_null, kern, beta=0.8, half_y=20, mean_depth=20.0)
        b_sig = build_masked_local_batch("chr1", seq_sig, c_null, dc_sig, arm="H12", family="F", half_y=20, kernel=kern, include_flex=False)
        cv_sig = run_local_buffered_cv(b_sig, kern, "F_R", "B_local", n_folds=5, buffer_bp=100_000, n_boot=100, seed=9)
        self.assertGreater(cv_sig.equal_block_gain, 0.02)
        # Distant block reassignment null destroys gain; reinserting true pairs restores it
        dc_dist = np.roll(dc_sig, 150_000)
        b_dist = build_masked_local_batch("chr1", seq_sig, c_null, dc_dist, arm="H12", family="F", half_y=20, kernel=kern, include_flex=False)
        cv_dist = run_local_buffered_cv(b_dist, kern, "F_R", "B_local", n_folds=5, buffer_bp=100_000, n_boot=100, seed=9)
        self.assertLess(cv_dist.equal_block_gain, 0.015)

        # Broken Oracle #4: deliberate +1 bp export shift rotates observed phase by ~omega = 0.61 rad
        dc_sh1 = np.roll(dc_sig, 1)
        b_sh1 = build_masked_local_batch("chr1", seq_sig, c_null, dc_sh1, arm="Full", family="F", half_y=20, kernel=kern, include_flex=False)
        ph0 = float(np.angle(np.mean(b_sig.z_center * ((b_sig.counts_y / b_sig.locus_totals[:, None]) @ np.exp(1j * OMEGA_10P3 * y_o)))))
        ph1 = float(np.angle(np.mean(b_sh1.z_center * ((b_sh1.counts_y / b_sh1.locus_totals[:, None]) @ np.exp(1j * OMEGA_10P3 * y_o)))))
        d_ang = abs(math.atan2(math.sin(ph1 - ph0), math.cos(ph1 - ph0)))
        self.assertGreater(d_ang, 0.35)

        # Broken Oracle #5: breaking coding frame / synonymous preservation on Exon_replay shifts z
        c_ex = 500
        z_ex0 = project_masked_local(seq_sig[:1200], c_ex, "Exon_replay", exon_h=0).z
        seq_brk = seq_sig[:1200].copy(); seq_brk[c_ex + 27 : c_ex + 120] = 2  # destroy AA/codon structure
        self.assertGreater(abs(project_masked_local(seq_brk, c_ex, "Exon_replay", exon_h=0).z - z_ex0), 0.1)

        # Joint T_XY vs T_XX counterexample: L12 predicts physical dyads while R12 is pure noise!
        seq_tx = seq_sig.copy()
        for c in c_null.tolist(): seq_tx[c + 12 : c + 74] = _rand_dna(rng, 62)
        b_l12 = build_masked_local_batch("chr1", seq_tx, c_null, dc_sig, arm="L12", family="F", half_y=20, kernel=kern, include_flex=False)
        z_r12 = project_masked_local_batch(seq_tx, b_l12.centers, "R12").z
        jt = evaluate_joint_txy_txx_outer_folds(b_l12, z_r12, l_cc_bp=84.0, kernel=kern, n_folds=5, buffer_bp=100_000, n_boot=100, seed=11)
        self.assertGreater(jt["T_XY"]["oof_equal_block_gain"], 0.01)
        self.assertLess(abs(jt["T_XX"]["oof_r2_gain"]), 0.15)

        # Positive coherent-wave T_XX check (no double-rotation!): L12->R12 (84 bp) & Remote_L_73->Remote_R_73 (147 bp)
        seq_coh = _rand_dna(rng, n_seq)
        for b in range(n_blk):
            lo_b, hi_b = b * 150_000, b * 150_000 + 6_000
            seq_coh[lo_b:hi_b] = _periodic_dna(rng, hi_b - lo_b, amp=0.48, phase=float(rng.uniform(0.0, 2.0 * math.pi)))
        dc_coh = _sim_dyads_from_model(rng, seq_coh, c_null, kern, beta=0.6, half_y=20, mean_depth=15.0)
        for l_arm, r_arm, l_cc in (("L12", "R12", 84.0), ("Remote_L_73", "Remote_R_73", 147.0)):
            b_l = build_masked_local_batch("chr1", seq_coh, c_null, dc_coh, arm=l_arm, family="F", half_y=20, kernel=kern, include_flex=False)
            z_r = project_masked_local_batch(seq_coh, b_l.centers, r_arm).z
            jt_coh = evaluate_joint_txy_txx_outer_folds(b_l, z_r, l_cc_bp=l_cc, kernel=kern, n_folds=5, buffer_bp=100_000, n_boot=60, seed=19, gc_one_sided=np.full(b_l.n_loci, 0.5), gc_opposite=np.full(b_l.n_loci, 0.5))
            self.assertGreater(jt_coh["T_XX"]["mean_re_cross"], 0.50, f"Coherent T_XX mean_re_cross failed for {l_arm}->{r_arm}")
            self.assertGreater(jt_coh["T_XX"]["oof_r2_gain"], 0.70, f"Coherent T_XX oof_r2_gain failed for {l_arm}->{r_arm}")
            if r_arm == "Remote_R_73":
                z_r_loc = np.array([direct_dense_wls_masked_reference(seq_coh, build_geometry_spec(r_arm, int(c)), reference_origin="local") for c in b_l.centers.tolist()], dtype=np.complex128)
                jt_loc = evaluate_joint_txy_txx_outer_folds(b_l, z_r_loc, l_cc_bp=l_cc, kernel=kern, n_folds=5, buffer_bp=100_000, n_boot=60, seed=19, z_opposite_origin_offset_bp=73.5)
                self.assertLess(abs(jt_loc["T_XX"]["mean_re_cross"] - jt_coh["T_XX"]["mean_re_cross"]), 1e-12)

        # Paired contrast retention suppression when G0 <= 0, frozen full-fit readout, moments & cross-species transfer
        pc_null = evaluate_paired_arm_contrast(cv_null, cv_null, b_null.block_ids, n_boot=100, seed=5)
        self.assertTrue(pc_null["retention_suppressed"])
        self.assertIsNone(pc_null["retention_ratio"])
        b_full_sig = build_masked_local_batch("chr1", seq_sig, c_null, dc_sig, arm="Full", family="F", half_y=20, kernel=kern, include_flex=False)
        flds = build_buffered_locus_folds(b_full_sig, n_folds=5, buffer_bp=100_000, seed=9)
        cv_full_sig = run_local_buffered_cv(b_full_sig, kern, "F_R", "B_local", folds=flds, n_boot=100, seed=9)
        cv_base_full = run_local_buffered_cv(b_full_sig, kern, "B_local", "B_local", folds=flds, n_boot=50, seed=9)
        cv_frz = run_local_buffered_cv(b_sig, kern, "F_R", "B_local", folds=flds, n_boot=100, seed=9, frozen_source_folds=cv_full_sig.fold_fits, frozen_base_folds=cv_base_full.fold_fits)
        self.assertEqual(cv_frz.readout_mode, "frozen_full_fit")
        self.assertGreater(cv_frz.equal_block_gain, 0.01)
        self.assertGreater(cv_sig.moment_summary["calibration_slope"], 0.2)
        self.assertGreater(cv_sig.moment_summary["complex_mse_reduction"], 0.0)
        self.assertGreater(cv_sig.moment_summary["rms_pred_conc"], 0.0)
        self.assertGreater(cv_sig.moment_summary["cw_rms_pred_conc"], 0.0)
        self.assertGreaterEqual(cv_sig.moment_summary["mean_abs_dr2_pred"], 0.0)
        pc_sig = evaluate_paired_arm_contrast(cv_full_sig, cv_sig, b_sig.block_ids, n_boot=100, seed=5)
        self.assertFalse(pc_sig["retention_suppressed"])
        self.assertIsNotNone(pc_sig["retention_ratio"])
        self.assertTrue(math.isfinite(pc_sig["paired_abs_ll_delta"]) and math.isfinite(pc_sig["paired_base_ll_delta"]))
        xfer = evaluate_cross_species_local_transfer(cv_sig.full_fit, b_sig, kern, n_folds=5, buffer_bp=100_000, n_boot=50, seed=13)
        self.assertGreater(xfer["frozen_rotation_target_nuisance"]["equal_block_mean"], 0.01)

    def test_07_adversarial_probe_r25_under_2min(self) -> None:
        t0 = time.perf_counter()
        rng = np.random.default_rng(202707)
        kern_fit = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=41)
        kern_true = AssayKernel.h4s47c_chemical(sigma_bp=1.6, split_half_bp=0.5, tile_bp=41)
        n_rep = 25
        null_gains, null_zs = [], []
        n_blk = 8
        n_seq = n_blk * 140_000 + 8_000
        centers = np.array([b * 140_000 + 500 + k * 250 for b in range(n_blk) for k in range(8)], dtype=np.int64)
        call_mask = np.ones(n_seq, dtype=bool)
        for c in centers[::4].tolist(): call_mask[c + 15 : c + 25] = False  # finite-support edges

        for rep in range(n_rep):
            seq = _rand_dna(rng, n_seq)
            dc = _sim_dyads_from_model(rng, seq, centers, kern_true, beta=0.0, half_y=20, mean_depth=5.0, uneven_blocks=True)
            b_h12 = build_masked_local_batch("chr1", seq, centers, dc, arm="H12", family="F", half_y=20, kernel=kern_fit, callable_base_mask=call_mask, block_bp=140_000, include_flex=False)
            if b_h12.n_loci < 8 or len(np.unique(b_h12.block_ids)) < 4:
                continue
            cv = run_local_buffered_cv(b_h12, kern_fit, "F_R", "B_local", n_folds=4, buffer_bp=100_000, n_boot=40, seed=100 + rep)
            self.assertTrue(math.isfinite(cv.equal_block_gain))
            self.assertLess(cv.roundtrip_reload_max_err, 1e-13)
            self.assertLess(float(np.max(np.abs(np.sum(cv.oof_probs_model, axis=1) - 1.0))), 1e-13)
            null_gains.append(cv.equal_block_gain)
            null_zs.append(cv.equal_block_gain / max(cv.equal_block_se, 1e-12))

        self.assertEqual(len(null_gains), n_rep)
        self.assertLess(abs(float(np.mean(null_gains))), 0.02)
        fp_rate = float(np.mean(np.asarray(null_zs) > 1.96))
        self.assertLessEqual(fp_rate, 0.24, f"Adversarial null FP rate inflated: {fp_rate:.3f}")

        # Positive-signal adversarial stress replicate (sparse + 10x uneven + PSF misspec + edge mask)
        seq_p = _periodic_dna(rng, n_seq, amp=0.45, phase=0.5)
        dc_p = _sim_dyads_from_model(rng, seq_p, centers, kern_true, beta=0.75, half_y=20, mean_depth=12.0, uneven_blocks=True)
        bp_full = build_masked_local_batch("chr1", seq_p, centers, dc_p, arm="Full", family="F", half_y=20, kernel=kern_fit, callable_base_mask=call_mask, block_bp=140_000, include_flex=False)
        bp_h12 = build_masked_local_batch("chr1", seq_p, centers, dc_p, arm="H12", family="F", half_y=20, kernel=kern_fit, callable_base_mask=call_mask, block_bp=140_000, include_flex=False)
        cv_pf = run_local_buffered_cv(bp_full, kern_fit, "F_R", "B_local", n_folds=4, buffer_bp=100_000, n_boot=40, seed=777)
        cv_ph = run_local_buffered_cv(bp_h12, kern_fit, "F_R", "B_local", n_folds=4, buffer_bp=100_000, n_boot=40, seed=777)
        self.assertGreater(cv_pf.equal_block_gain, 0.01)
        self.assertGreater(cv_ph.equal_block_gain, 0.005)
        self.assertLess(time.perf_counter() - t0, 120.0)


if __name__ == "__main__":
    unittest.main()
