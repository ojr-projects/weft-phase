"""Verification suite for `investigations/tree_of_life/choice_lab/projector.py`.

Run under single-threaded optimized Python (`-O` strips bare `assert`):
    OMP_NUM_THREADS=1 python3 -O -m unittest -v tests/test_choice_projector.py
"""
from __future__ import annotations

import json
import math
import sys
import time
import unittest

import numpy as np

from investigations.tree_of_life.choice_lab.projector import (
    CHANNELS,
    CORDUROY_NEAREST_F0,
    F0_TARGET,
    F0_VS_CORDUROY_DELTA,
    MU_MOTIF_SPAN_15BP,
    MU_MOTIF_SPAN_17BP,
    MU_MOTIF_SPAN_21BP,
    WW_SS_LUT,
    BatchProjector,
    axis_coordinates,
    base_coordinates,
    build_channel_signal_and_mask,
    build_competitor_grid,
    build_projection_operator,
    build_protected_base_mask,
    dpss0_taper,
    encode_sequence,
    encode_sequences,
    extract_even_1df,
    extract_oriented_2df,
    extract_window_around_center,
    project_ambiguous_offsets,
    project_batch,
    project_signal,
    project_window,
    reverse_complement_sequence,
    reverse_protected_base_mask,
    step_coordinates,
)


def _random_seq(length: int, seed: int, alphabet: str = "ACGT") -> str:
    rng = np.random.default_rng(seed)
    chars = np.array(list(alphabet))
    return "".join(rng.choice(chars, size=length).tolist())


class TestStepAxisGeometryAndChannels(unittest.TestCase):
    def test_integer_and_half_step_indexing(self) -> None:
        b_int = base_coordinates(is_half=False)
        t_int = step_coordinates(is_half=False)
        self.assertEqual(b_int.size, 147)
        self.assertEqual(t_int.size, 146)
        self.assertEqual(float(b_int[0]), -73.0)
        self.assertEqual(float(b_int[73]), 0.0)
        self.assertEqual(float(b_int[-1]), 73.0)
        self.assertEqual(float(t_int[0]), -72.5)
        self.assertEqual(float(t_int[72]), -0.5)
        self.assertEqual(float(t_int[73]), 0.5)
        self.assertEqual(float(t_int[-1]), 72.5)

        b_half = base_coordinates(is_half=True)
        t_half = step_coordinates(is_half=True)
        self.assertEqual(b_half.size, 148)
        self.assertEqual(t_half.size, 147)
        self.assertEqual(float(b_half[0]), -73.5)
        self.assertEqual(float(b_half[73]), -0.5)
        self.assertEqual(float(b_half[74]), 0.5)
        self.assertEqual(float(b_half[-1]), 73.5)
        self.assertEqual(float(t_half[0]), -73.0)
        self.assertEqual(float(t_half[73]), 0.0)
        self.assertEqual(float(t_half[-1]), 73.0)

        # Match frozen weft_phase.dsp constants
        from weft_phase.dsp import T_BASE_147, T_STEP_146, T_STEP_147_HALF

        self.assertTrue(np.array_equal(b_int, T_BASE_147))
        self.assertTrue(np.array_equal(t_int, T_STEP_146))
        self.assertTrue(np.array_equal(t_half, T_STEP_147_HALF))

    def test_step_touching_mask_counts_and_channel_identities(self) -> None:
        seq147 = _random_seq(147, seed=11)
        enc147 = encode_sequence(seq147)

        # 15-bp [-7, +7] protects 15 bases -> discards 16 touching steps -> 130 valid steps
        for span, expected_valid in (
            (MU_MOTIF_SPAN_15BP, 130),
            (MU_MOTIF_SPAN_17BP, 128),
            (MU_MOTIF_SPAN_21BP, 124),
        ):
            pm = build_protected_base_mask(is_half=False, protected_base_span=span)
            _, vm = build_channel_signal_and_mask(enc147, channel="WW-SS", protected_base_mask=pm)
            self.assertEqual(int(np.sum(vm)), expected_valid)

        # Half-step 16-bp [-7.5, +7.5] protects 16 bases -> discards 17 touching steps -> 130 valid steps
        seq148 = _random_seq(148, seed=12)
        enc148 = encode_sequence(seq148)
        pm_h = build_protected_base_mask(is_half=True, protected_base_span=(-7.5, 7.5))
        self.assertEqual(int(np.sum(pm_h)), 16)
        _, vm_h = build_channel_signal_and_mask(enc148, channel="WW-SS", protected_base_mask=pm_h)
        self.assertEqual(int(np.sum(vm_h)), 130)

        # Exact algebraic identity on unambiguous DNA: WW-SS[s] == (W-S[s] + W-S[s+1]) / 2
        sig_ws, _ = build_channel_signal_and_mask(enc147, channel="W-S")
        sig_ww, _ = build_channel_signal_and_mask(enc147, channel="WW-SS")
        self.assertLess(float(np.max(np.abs(sig_ww - 0.5 * (sig_ws[:-1] + sig_ws[1:])))), 1e-15)

        # Explicit dinucleotide spot checks for WW-SS, TA-AT, YR-RY
        probe = encode_sequence("AATAGGCCTACGAC")
        s_ww, v_ww = build_channel_signal_and_mask(probe, channel="WW-SS")
        s_ta, _ = build_channel_signal_and_mask(probe, channel="TA-AT")
        s_yr, _ = build_channel_signal_and_mask(probe, channel="YR-RY")
        self.assertTrue(np.all(v_ww))
        # Steps: AA, AT, TA, AG, GG, GC, CC, CT, TA, AC, CG, GA, AC
        self.assertEqual(s_ww.tolist(), [1.0, 1.0, 1.0, 0.0, -1.0, -1.0, -1.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0])
        self.assertEqual(s_ta.tolist(), [0.0, -1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0])
        self.assertEqual(s_yr.tolist(), [0.0, -1.0, 1.0, 0.0, 0.0, -1.0, 0.0, 0.0, 1.0, -1.0, 1.0, 0.0, -1.0])

        # Any non-ACGT base invalidates both touching steps
        probe_n = encode_sequence("AANAA")
        s_n, v_n = build_channel_signal_and_mask(probe_n, channel="WW-SS")
        self.assertEqual(v_n.tolist(), [True, False, False, True])
        self.assertEqual(s_n.tolist(), [1.0, 0.0, 0.0, 1.0])


class TestMutationInvarianceAndConjugacy(unittest.TestCase):
    def test_protected_base_mutation_invariance_under_1e15(self) -> None:
        grid = build_competitor_grid()
        rng = np.random.default_rng(101)
        bases = list("ACGTN")

        # Integer center: 15-bp [-7, +7], 17-bp [-8, +8], 21-bp [-10, +10]
        seq_orig = _random_seq(147, seed=21)
        for span in (MU_MOTIF_SPAN_15BP, MU_MOTIF_SPAN_17BP, MU_MOTIF_SPAN_21BP):
            b_coords = base_coordinates(is_half=False)
            prot_idx = np.flatnonzero((b_coords >= span[0]) & (b_coords <= span[1]))
            mutated_chars = list(seq_orig)
            for idx in prot_idx.tolist():
                # Mutate every single protected base (including injecting N)
                other = [c for c in bases if c != mutated_chars[idx]]
                mutated_chars[idx] = other[int(rng.integers(0, len(other)))]
            seq_mut = "".join(mutated_chars)

            for ch in CHANNELS:
                r1 = project_window(seq_orig, grid.freqs, channel=ch, is_half=False, protected_base_span=span)
                r2 = project_window(seq_mut, grid.freqs, channel=ch, is_half=False, protected_base_span=span)
                self.assertTrue(r1.all_valid)
                self.assertTrue(r2.all_valid)
                self.assertEqual(r1.n_valid_steps, r2.n_valid_steps)
                self.assertLess(float(np.max(np.abs(r1.beta_cos - r2.beta_cos))), 1e-15)
                self.assertLess(float(np.max(np.abs(r1.beta_sin - r2.beta_sin))), 1e-15)
                self.assertLess(float(np.max(np.abs(r1.z - r2.z))), 1e-15)

        # Non-vacuity check: mutating base at offset -8 (immediately outside [-7, +7]) DOES change WW-SS
        chars_outside = list(seq_orig)
        idx_m8 = 73 - 8  # offset -8
        chars_outside[idx_m8] = "G" if chars_outside[idx_m8] in ("A", "T") else "A"
        r_base = project_window(seq_orig, F0_TARGET, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP)
        r_out = project_window("".join(chars_outside), F0_TARGET, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP)
        self.assertGreater(float(np.abs(r_base.z[0] - r_out.z[0])), 1e-4)

        # Half-step center: 16-bp [-7.5, +7.5]
        seq_h = _random_seq(148, seed=22)
        b_h = base_coordinates(is_half=True)
        prot_h = np.flatnonzero((b_h >= -7.5) & (b_h <= 7.5))
        mut_h = list(seq_h)
        for idx in prot_h.tolist():
            mut_h[idx] = "N" if idx % 3 == 0 else ("C" if mut_h[idx] != "C" else "T")
        r_h1 = project_window(seq_h, grid.freqs, channel="WW-SS", is_half=True, protected_base_span=(-7.5, 7.5))
        r_h2 = project_window("".join(mut_h), grid.freqs, channel="WW-SS", is_half=True, protected_base_span=(-7.5, 7.5))
        self.assertLess(float(np.max(np.abs(r_h1.z - r_h2.z))), 1e-15)

    def test_strand_reverse_complement_conjugacy(self) -> None:
        grid = build_competitor_grid()
        for is_half, win_len, span in (
            (False, 147, MU_MOTIF_SPAN_15BP),
            (True, 148, (-7.5, 7.5)),
        ):
            seq = _random_seq(win_len, seed=31 + int(is_half))
            rc_seq = reverse_complement_sequence(seq)
            for ch in CHANNELS:
                r_plus = project_window(seq, grid.freqs, channel=ch, is_half=is_half, strand="+", protected_base_span=span)
                r_minus = project_window(seq, grid.freqs, channel=ch, is_half=is_half, strand="-", protected_base_span=span)
                r_rc = project_window(rc_seq, grid.freqs, channel=ch, is_half=is_half, strand="+", protected_base_span=span)

                self.assertTrue(r_plus.all_valid)
                self.assertTrue(r_minus.all_valid)
                # strand="-" on seq == strand="+" on rc_seq identically
                self.assertLess(float(np.max(np.abs(r_minus.z - r_rc.z))), 1e-15)
                # RC conjugacy on RC-even channels: beta_cos invariant, beta_sin sign-flipped, z -> conj(z)
                self.assertLess(float(np.max(np.abs(r_plus.beta_cos - r_minus.beta_cos))), 1e-14)
                self.assertLess(float(np.max(np.abs(r_plus.beta_sin + r_minus.beta_sin))), 1e-14)
                self.assertLess(float(np.max(np.abs(r_plus.z - np.conj(r_minus.z)))), 1e-14)

    def test_reversed_asymmetric_masks_and_edge_cropping(self) -> None:
        grid = build_competitor_grid()
        seq = _random_seq(147, seed=41)
        rc_seq = reverse_complement_sequence(seq)

        # Asymmetric contiguous span (-5, +9) vs reversed (-9, +5)
        r_p = project_window(seq, grid.freqs, channel="WW-SS", protected_base_span=(-5.0, 9.0))
        r_m = project_window(rc_seq, grid.freqs, channel="WW-SS", protected_base_span=(-9.0, 5.0))
        self.assertLess(float(np.max(np.abs(r_p.beta_cos - r_m.beta_cos))), 1e-14)
        self.assertLess(float(np.max(np.abs(r_p.beta_sin + r_m.beta_sin))), 1e-14)
        self.assertLess(float(np.max(np.abs(r_p.z - np.conj(r_m.z)))), 1e-14)

        # Discontinuous asymmetric offset set
        offsets = (-22.0, -5.0, 0.0, 3.0, 14.0)
        pm = build_protected_base_mask(is_half=False, protected_base_offsets=offsets)
        pm_rev = reverse_protected_base_mask(pm)
        r_d1 = project_window(seq, grid.freqs, channel="WW-SS", protected_base_span=None, protected_base_mask=pm)
        r_d2 = project_window(rc_seq, grid.freqs, channel="WW-SS", protected_base_span=None, protected_base_mask=pm_rev)
        self.assertLess(float(np.max(np.abs(r_d1.z - np.conj(r_d2.z)))), 1e-14)

        # Edge cropping near contig start vs mirrored contig end on RC contig
        contig = _random_seq(400, seed=42)
        rc_contig = reverse_complement_sequence(contig)
        center_left = 25  # 48 bases missing on the left flank
        center_right_rc = len(contig) - 1 - center_left  # 48 bases missing on the right flank

        w_left = extract_window_around_center(contig, center_left, is_half=False, strand="+")
        w_right_rc = extract_window_around_center(rc_contig, center_right_rc, is_half=False, strand="+")
        self.assertEqual(int(np.sum(w_left == 4)), 73 - 25)
        self.assertEqual(int(np.sum(w_right_rc == 4)), 73 - 25)

        r_left = project_window(w_left, grid.freqs, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP)
        r_right = project_window(w_right_rc, grid.freqs, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP)
        self.assertTrue(r_left.all_valid)
        self.assertEqual(r_left.n_valid_steps, r_right.n_valid_steps)
        # 25 bases left of center -> valid bases [-25..+73] minus [-7..+7] -> [-25..-8] (18 bases -> 17 steps) + [+8..+73] (66 bases -> 65 steps) = 82 steps
        self.assertEqual(r_left.n_valid_steps, 82)
        self.assertLess(float(np.max(np.abs(r_left.z - np.conj(r_right.z)))), 1e-13)

        # Extreme edge cropping leaving < min_valid_steps marks invalid cleanly (no crash)
        tiny_contig = _random_seq(20, seed=43)
        w_tiny = extract_window_around_center(tiny_contig, 10, is_half=False)
        r_tiny = project_window(w_tiny, grid.freqs, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP)
        self.assertFalse(np.any(r_tiny.valid))
        self.assertTrue(np.all(np.isnan(r_tiny.beta_cos)))
        self.assertTrue(np.all(np.isnan(r_tiny.beta_sin)))


class TestSignalNullsPhaseAndNyquist(unittest.TestCase):
    def test_pure_quadratic_null_under_1e14(self) -> None:
        grid = build_competitor_grid()
        for is_half in (False, True):
            t = step_coordinates(is_half=is_half)
            # Include both symmetric and asymmetric/cropped masks
            vm_sym = np.abs(t) > 7.5
            vm_asym = (t < -5.5) | ((t > 9.5) & (t < 60.0))
            y_quad = 3.25 - 0.047 * t + 0.00083 * (t ** 2)
            for vm in (vm_sym, vm_asym):
                res = project_signal(y_quad, t, grid.freqs, valid_mask=vm, is_half=is_half)
                self.assertTrue(res.all_valid)
                self.assertLess(float(np.max(np.abs(res.beta_cos))), 1e-14)
                self.assertLess(float(np.max(np.abs(res.beta_sin))), 1e-14)
                self.assertLess(float(np.max(np.abs(res.z))), 1e-14)

    def test_pure_sinusoid_and_impulse_phase_recovery(self) -> None:
        freqs_test = np.array([F0_TARGET, 1.0 / 9.5, 1.0 / 11.2, 1.0 / 3.0, 1.0 / 15.0], dtype=np.float64)
        for is_half in (False, True):
            t = step_coordinates(is_half=is_half)
            # Asymmetric cropped support with missing interior gap
            vm = (t > -62.0) & ((t < -7.5) | (t > 9.5)) & (t < 68.0)
            for f in freqs_test.tolist():
                for amp, phi in ((1.0, 0.0), (2.5, math.pi / 3.0), (0.7, -2.1), (1.3, math.pi)):
                    y = amp * np.cos(2.0 * np.pi * f * t - phi) + 1.2 - 0.03 * t + 0.0004 * (t ** 2)
                    res = project_signal(y, t, f, valid_mask=vm, is_half=is_half)
                    self.assertTrue(res.all_valid)
                    exp_cos = amp * math.cos(phi)
                    exp_sin = amp * math.sin(phi)
                    exp_z = complex(exp_cos, -exp_sin)
                    self.assertLess(abs(float(res.beta_cos[0]) - exp_cos), 1e-13)
                    self.assertLess(abs(float(res.beta_sin[0]) - exp_sin), 1e-13)
                    self.assertLess(abs(complex(res.z[0]) - exp_z), 1e-13)

        # Impulse response symmetry & exact phase sign matching exp(-2j*pi*f*t0)
        t = step_coordinates(is_half=False)
        vm = np.abs(t) > 7.5
        op = build_projection_operator(t, F0_TARGET, valid_mask=vm, is_half=False)
        # Positive impulse at t0 = +10.5 vs symmetric -10.5
        idx_pos = int(np.flatnonzero(np.isclose(t, 10.5))[0])
        idx_neg = int(np.flatnonzero(np.isclose(t, -10.5))[0])
        imp_pos = np.zeros_like(t)
        imp_pos[idx_pos] = 1.0
        imp_neg = np.zeros_like(t)
        imp_neg[idx_neg] = 1.0
        rp = project_signal(imp_pos, t, F0_TARGET, valid_mask=vm, is_half=False, operator=op)
        rn = project_signal(imp_neg, t, F0_TARGET, valid_mask=vm, is_half=False, operator=op)
        self.assertLess(abs(complex(rp.z[0]) - complex(op.weights_complex[idx_pos, 0])), 1e-15)
        self.assertLess(abs(float(rp.beta_cos[0]) - float(rn.beta_cos[0])), 1e-15)
        self.assertLess(abs(float(rp.beta_sin[0]) + float(rn.beta_sin[0])), 1e-15)
        # At t0 = +10.5, f = 1/10.3: 2*pi*f*t0 = 2*pi*(10.5/10.3) -> cos > 0, sin > 0 -> Im(z) = -beta_sin < 0
        self.assertGreater(float(rp.beta_cos[0]), 0.0)
        self.assertGreater(float(rp.beta_sin[0]), 0.0)
        self.assertLess(float(rp.z[0].imag), 0.0)

    def test_nyquist_2bp_non_singularity_and_parity(self) -> None:
        # Half-integer steps (is_half=False): cos(pi*t) == 0, sin(pi*t) == (-1)^s * sin(pi*t0) -> odd parity
        t_half_steps = step_coordinates(is_half=False)
        vm_h = np.abs(t_half_steps) > 7.5
        # Verify naive 2-col [cos, sin] design is genuinely rank-deficient at f=0.5
        u = t_half_steps[vm_h] / np.max(np.abs(t_half_steps))
        naive_2col = np.column_stack([np.ones_like(u), u, u ** 2, np.cos(np.pi * t_half_steps[vm_h]), np.sin(np.pi * t_half_steps[vm_h])])
        self.assertEqual(int(np.linalg.matrix_rank(naive_2col)), 4)

        op_h = build_projection_operator(t_half_steps, 0.5, valid_mask=vm_h, is_half=False)
        self.assertTrue(bool(op_h.is_nyquist[0]))
        self.assertTrue(bool(op_h.valid[0]))
        self.assertEqual(int(op_h.rank[0]), 4)
        self.assertEqual(op_h.nyquist_parity[0], "odd")
        self.assertLess(float(op_h.cond[0]), 20.0)

        y_sin_nyq = 1.75 * np.sin(np.pi * t_half_steps) + 0.5 - 0.02 * t_half_steps + 0.001 * (t_half_steps ** 2)
        res_h = project_signal(y_sin_nyq, t_half_steps, 0.5, valid_mask=vm_h, is_half=False, operator=op_h)
        self.assertEqual(float(res_h.beta_cos[0]), 0.0)
        self.assertLess(abs(float(res_h.beta_sin[0]) - 1.75), 1e-14)
        self.assertLess(abs(complex(res_h.z[0]) - (-1.75j)), 1e-14)

        # Integer steps (is_half=True): sin(pi*t) == 0, cos(pi*t) == (-1)^t -> even parity
        t_int_steps = step_coordinates(is_half=True)
        vm_i = np.abs(t_int_steps) > 7.5
        op_i = build_projection_operator(t_int_steps, 0.5, valid_mask=vm_i, is_half=True)
        self.assertTrue(bool(op_i.is_nyquist[0]))
        self.assertTrue(bool(op_i.valid[0]))
        self.assertEqual(int(op_i.rank[0]), 4)
        self.assertEqual(op_i.nyquist_parity[0], "even")
        self.assertLess(float(op_i.cond[0]), 20.0)

        y_cos_nyq = -2.25 * np.cos(np.pi * t_int_steps) + 0.9 + 0.01 * t_int_steps - 0.0005 * (t_int_steps ** 2)
        res_i = project_signal(y_cos_nyq, t_int_steps, 0.5, valid_mask=vm_i, is_half=True, operator=op_i)
        self.assertLess(abs(float(res_i.beta_cos[0]) - (-2.25)), 1e-14)
        self.assertEqual(float(res_i.beta_sin[0]), 0.0)
        self.assertLess(abs(complex(res_i.z[0]) - (-2.25 + 0.0j)), 1e-14)


class TestCorduroyParityAndGrid(unittest.TestCase):
    def test_corduroy_numerical_parity_where_masks_coincide(self) -> None:
        import corduroy
        from weft_phase.dsp import ALL_FREQS, T_STEP_146, T_STEP_147_HALF, load_mouse_templates

        # 1. Exact DPSS-0 parity
        for length in (146, 147, 148):
            diff_w = float(np.max(np.abs(dpss0_taper(length, 1.0) - corduroy.dpss0_rs(length, 1.0))))
            self.assertLess(diff_w, 1e-13)

        # 2. Exact masked-GLS operator parity where step masks coincide:
        #    - is_half=False: protected bases [-4, +4] <=> steps |t| > 5.0 (corduroy M=5)
        #                     protected bases [-7, +7] <=> steps |t| > 7.5 (or 8.0)
        #    - is_half=True:  protected bases [-5.5, +5.5] <=> steps |t| > 6.0 (corduroy M=6)
        #                     protected bases [-7.5, +7.5] <=> steps |t| > 8.0 (corduroy M=8)
        cases = [
            (False, 147, (-4.0, 4.0), 5.0, T_STEP_146),
            (False, 147, (-7.0, 7.0), 8.0, T_STEP_146),
            (True, 148, (-5.5, 5.5), 6.0, T_STEP_147_HALF),
            (True, 148, (-7.5, 7.5), 8.0, T_STEP_147_HALF),
        ]
        for is_half, win_bases, span, m_rad, t_ref in cases:
            for taper in ("dpss", "boxcar"):
                pm = build_protected_base_mask(is_half=is_half, win_bases=win_bases, protected_base_span=span)
                _, vm = build_channel_signal_and_mask(np.zeros(win_bases, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm)
                op = build_projection_operator(t_ref, ALL_FREQS, valid_mask=vm, is_half=is_half, taper=taper, nw=1.0)
                p_rs = corduroy.build_masked_gls_matrix_rs(t_ref, ALL_FREQS, mask_radius=m_rad, taper=taper, nw=1.0)
                diff_p = float(np.max(np.abs(op.weights_complex - p_rs)))
                self.assertLess(diff_p, 1e-13, f"Operator mismatch is_half={is_half} span={span} taper={taper}: {diff_p}")

        # 3. Exact batch projection parity against corduroy.proj_gls_batch_rs on clean ACGT windows
        tmpls = load_mouse_templates()
        w_unit = WW_SS_LUT[:16].astype(np.complex128)
        for is_half, win_bases, span, m_rad, t_ref in (
            (False, 147, (-4.0, 4.0), 5, T_STEP_146),
            (True, 148, (-5.5, 5.5), 6, T_STEP_147_HALF),
        ):
            seqs = [_random_seq(win_bases, seed=500 + i + 100 * int(is_half)) for i in range(32)]
            enc = encode_sequences(seqs)
            p_rs = corduroy.build_masked_gls_matrix_rs(t_ref, ALL_FREQS, mask_radius=float(m_rad), taper="dpss", nw=1.0)
            w_ww_conj = tmpls[m_rad]["w_ww"].conj()
            z_rs_unit, z_rs_scaled = corduroy.proj_gls_batch_rs(enc, p_rs, [w_unit, w_ww_conj])

            res_batch = project_batch(
                enc,
                ALL_FREQS,
                channel="WW-SS",
                is_half=is_half,
                protected_base_span=span,
                taper="dpss",
                nw=1.0,
            )
            self.assertEqual(res_batch.n_fast_path, 32)
            self.assertEqual(res_batch.n_fallback_masks, 0)
            self.assertLess(float(np.max(np.abs(res_batch.z - z_rs_unit))), 1e-13)

            # Scaled mouse template w_ww is a single complex scalar times WW_SS_LUT
            scale = w_ww_conj[0]  # AA entry (+1 in WW-SS)
            self.assertLess(float(np.max(np.abs(res_batch.z * scale - z_rs_scaled))), 1e-11)

        # 4. Verify exact difference between F0_TARGET and corduroy nearest scan bin
        from weft_phase.dsp import F0_IDX

        self.assertLess(abs(float(ALL_FREQS[F0_IDX]) - CORDUROY_NEAREST_F0), 1e-15)
        self.assertGreater(abs(F0_VS_CORDUROY_DELTA), 8e-5)
        self.assertLess(abs(F0_VS_CORDUROY_DELTA - (1.0 / 10.3 - 0.5 * (1.0 / 10.6 + 1.0 / 10.0))), 1e-15)

    def test_competitor_grid_coverage_and_categories(self) -> None:
        grid = build_competitor_grid()
        self.assertTrue(np.all(np.diff(grid.freqs) > 0.0))
        self.assertEqual(float(grid.freqs[grid.f0_index]), F0_TARGET)
        self.assertTrue(bool(grid.target_band_mask[grid.f0_index]))
        self.assertFalse(bool(grid.offband_rival_mask[grid.f0_index]))

        # Required discrete coding and comb harmonics present exactly
        for p in (2.0, 3.0, 6.0, 9.0):
            hits = np.flatnonzero(np.abs(grid.freqs - 1.0 / p) < 1e-12)
            self.assertEqual(hits.size, 1, f"Missing coding harmonic {p} bp")
            self.assertTrue(bool(grid.coding_harmonic_mask[hits[0]]))
            self.assertTrue(bool(grid.offband_rival_mask[hits[0]]))

        for p in (10.0, 15.0, 30.0):
            hits = np.flatnonzero(np.abs(grid.freqs - 1.0 / p) < 1e-12)
            self.assertEqual(hits.size, 1, f"Missing comb harmonic {p} bp")
            self.assertTrue(bool(grid.comb_harmonic_mask[hits[0]]))

        # Previously omitted gaps [9.0, 10.0] and [10.6, 11.5] strictly populated in interior
        in_gap_9_10 = (grid.periods_bp > 9.0 + 1e-6) & (grid.periods_bp < 10.0 - 1e-6)
        in_gap_10p6_11p5 = (grid.periods_bp > 10.6 + 1e-6) & (grid.periods_bp < 11.5 - 1e-6)
        self.assertGreaterEqual(int(np.sum(in_gap_9_10)), 10)
        self.assertGreaterEqual(int(np.sum(in_gap_10p6_11p5)), 10)
        self.assertTrue(np.all(grid.offband_rival_mask[in_gap_9_10]))
        self.assertTrue(np.all(grid.offband_rival_mask[in_gap_10p6_11p5]))

        # Continuous gap-free span across [7.5, 13.5] bp (max adjacent frequency gap < 0.001 bp^-1)
        band_7p5_13p5 = grid.freqs[(grid.freqs >= 1.0 / 13.5 - 1e-12) & (grid.freqs <= 1.0 / 7.5 + 1e-12)]
        self.assertLess(float(np.max(np.diff(band_7p5_13p5))), 0.001)

        # Steer 151: on is_half=False half-integer steps (e.g. 9-bp Maize Mu), 2.0 bp is
        # identically zero in even_1df (beta_cos), leaving 76 live 1-df off-band rivals,
        # while oriented_2df (beta_sin) is non-zero at 2.0 bp.
        nyq_idx = int(np.flatnonzero(np.abs(grid.freqs - 0.5) < 1e-12)[0])
        seqs_mu = [_random_seq(147, seed=650 + i) for i in range(40)]
        bp_mu = BatchProjector(grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP)
        res_mu = bp_mu.project_windows(seqs_mu)
        even_off = res_mu.even_1df()[:, grid.offband_rival_mask]
        live_1df = np.std(even_off, axis=0) > 1e-12
        self.assertEqual(int(np.sum(grid.offband_rival_mask)), 77)
        self.assertEqual(int(np.sum(live_1df)), 76)
        self.assertEqual(float(np.max(np.abs(res_mu.even_1df()[:, nyq_idx]))), 0.0)
        self.assertGreater(float(np.std(res_mu.oriented_2df()[:, nyq_idx, 1])), 1e-3)


class TestAmbiguousOffsetsBatchAndGuards(unittest.TestCase):
    def test_ambiguous_offsets_linearity_and_strand_symmetry(self) -> None:
        contig = _random_seq(500, seed=71)
        rc_contig = reverse_complement_sequence(contig)
        freqs = np.array([F0_TARGET, 1.0 / 8.5, 0.5], dtype=np.float64)
        center = 250

        # Delta offset reproduces exact single-window projection
        w0 = extract_window_around_center(contig, center, is_half=False, strand="+")
        r_single = project_window(w0, freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP)
        r_delta = project_ambiguous_offsets(
            contig, center, [(0.0, 1.0)], freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertLess(float(np.max(np.abs(r_single.z - r_delta.z))), 1e-15)

        # Multi-offset distribution matches exact manual linear expectation using the
        # genomic union of protected bases across all active offsets (Steer 148):
        # offsets [-2..+2] with [-7..+7] -> union genomic [center - 9, center + 9]
        dist = [(-2.0, 0.15), (-1.0, 0.25), (0.0, 0.30), (1.0, 0.20), (2.0, 0.10)]
        r_amb = project_ambiguous_offsets(
            contig, center, dist, freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        union_lo, union_hi = center - 9, center + 9
        manual_z = np.zeros_like(r_amb.z)
        for d, p in dist:
            ck = center + int(d)
            wd = extract_window_around_center(contig, ck, is_half=False, strand="+")
            g_coords = (ck - 73) + np.arange(147, dtype=np.int64)
            u_mask = (g_coords >= union_lo) & (g_coords <= union_hi)
            manual_z += p * project_window(
                wd, freqs, channel="WW-SS", is_half=False, protected_base_span=None, protected_base_mask=u_mask
            ).z
        self.assertLess(float(np.max(np.abs(r_amb.z - manual_z))), 1e-15)

        # Minus strand on contig == plus strand on rc_contig at mirrored center
        rc_center = len(contig) - 1 - center
        r_amb_minus = project_ambiguous_offsets(
            contig, center, dist, freqs, channel="WW-SS", is_half=False, strand="-", protected_base_span=MU_MOTIF_SPAN_15BP
        )
        r_amb_rc = project_ambiguous_offsets(
            rc_contig, rc_center, dist, freqs, channel="WW-SS", is_half=False, strand="+", protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertLess(float(np.max(np.abs(r_amb_minus.z - r_amb_rc.z))), 1e-15)

        # Half-integer offset mixes integer and half-integer centers cleanly with union mask:
        # d=-0.5 (center-1, is_half=True) protects genomic [center-7, center+6],
        # d=+0.5 (center, is_half=True) protects genomic [center-6, center+7]
        # -> union genomic [center-7, center+7]
        r_half_mix = project_ambiguous_offsets(
            contig, center, [(-0.5, 0.5), (0.5, 0.5)], F0_TARGET, channel="WW-SS", is_half=False, protected_base_span=(-7.0, 7.0)
        )
        self.assertTrue(r_half_mix.all_valid)
        wm = extract_window_around_center(contig, center - 1, is_half=True)
        wp = extract_window_around_center(contig, center, is_half=True)
        gm = (center - 1 - 73) + np.arange(148, dtype=np.int64)
        gp = (center - 73) + np.arange(148, dtype=np.int64)
        um_m = (gm >= center - 7) & (gm <= center + 7)
        um_p = (gp >= center - 7) & (gp <= center + 7)
        exp_half = 0.5 * (
            project_window(wm, F0_TARGET, channel="WW-SS", is_half=True, protected_base_span=None, protected_base_mask=um_m).z
            + project_window(wp, F0_TARGET, channel="WW-SS", is_half=True, protected_base_span=None, protected_base_mask=um_p).z
        )
        self.assertLess(float(np.max(np.abs(r_half_mix.z - exp_half))), 1e-15)

        # Half-step center on '-' strand matches '+' strand on rc_contig at len - 2 - center
        rc_center_half = len(contig) - 2 - center
        r_h_minus = project_ambiguous_offsets(
            contig, center, dist, freqs, channel="WW-SS", is_half=True, strand="-", protected_base_span=(-7.5, 7.5)
        )
        r_h_rc = project_ambiguous_offsets(
            rc_contig, rc_center_half, dist, freqs, channel="WW-SS", is_half=True, strand="+", protected_base_span=(-7.5, 7.5)
        )
        self.assertLess(float(np.max(np.abs(r_h_minus.z - r_h_rc.z))), 1e-15)

        # Analytical characteristic-function identity on pure sinusoid shifts:
        # E[z(t + d_k)] = z_0 * sum_k p_k * exp(+2j * pi * f * d_k)
        t = step_coordinates(is_half=False)
        vm = np.abs(t) > 7.5
        op = build_projection_operator(t, F0_TARGET, valid_mask=vm, is_half=False)
        phi0 = 0.65
        amp = 1.4
        z0 = project_signal(amp * np.cos(2.0 * np.pi * F0_TARGET * t - phi0), t, F0_TARGET, valid_mask=vm, operator=op).z[0]
        sym_dist = [(-2.0, 0.2), (-1.0, 0.2), (0.0, 0.2), (1.0, 0.2), (2.0, 0.2)]
        z_avg = sum(
            p * project_signal(amp * np.cos(2.0 * np.pi * F0_TARGET * (t + d) - phi0), t, F0_TARGET, valid_mask=vm, operator=op).z[0]
            for d, p in sym_dist
        )
        cf_factor = sum(p * np.exp(2j * np.pi * F0_TARGET * d) for d, p in sym_dist)
        self.assertLess(abs(z_avg - z0 * cf_factor), 1e-13)

        # Any invalid offset component marks the combined projection invalid cleanly
        r_oob = project_ambiguous_offsets(
            contig[:25], 10, [(0.0, 0.5), (1.0, 0.5)], F0_TARGET, channel="WW-SS", protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertFalse(r_oob.all_valid)
        self.assertTrue(np.all(np.isnan(r_oob.z)))

    def test_ambiguous_offsets_union_protected_base_invariance(self) -> None:
        # Steer 148: mutating EVERY base in the genomic union of protected spans across all
        # active offsets (p_j > 0) must leave the ambiguous-offset projection invariant (< 1e-15).
        grid = build_competitor_grid()
        contig = _random_seq(500, seed=77)
        center = 250
        rng = np.random.default_rng(148)
        alphabet = list("ACGTN")

        # Include a zero-probability offset (+12.0, 0.0) that must NOT expand the union mask
        dist = [(-2.0, 0.15), (-1.0, 0.25), (0.0, 0.30), (1.0, 0.20), (2.0, 0.10), (12.0, 0.0)]
        union_lo, union_hi = center - 9, center + 9  # [-2..+2] + [-7..+7]

        mut_chars = list(contig)
        for pos in range(union_lo, union_hi + 1):
            choices = [c for c in alphabet if c != mut_chars[pos]]
            mut_chars[pos] = choices[int(rng.integers(0, len(choices)))]
        contig_mut = "".join(mut_chars)

        for strand in ("+", "-"):
            for ch in CHANNELS:
                r1 = project_ambiguous_offsets(
                    contig, center, dist, grid.freqs, channel=ch, is_half=False, strand=strand, protected_base_span=MU_MOTIF_SPAN_15BP
                )
                r2 = project_ambiguous_offsets(
                    contig_mut, center, dist, grid.freqs, channel=ch, is_half=False, strand=strand, protected_base_span=MU_MOTIF_SPAN_15BP
                )
                self.assertTrue(r1.all_valid)
                self.assertTrue(r2.all_valid)
                self.assertLess(float(np.max(np.abs(r1.beta_cos - r2.beta_cos))), 1e-15)
                self.assertLess(float(np.max(np.abs(r1.beta_sin - r2.beta_sin))), 1e-15)
                self.assertLess(float(np.max(np.abs(r1.z - r2.z))), 1e-15)

        # Non-vacuity: mutating immediately outside the union span (center - 10) DOES change WW-SS
        out_chars = list(contig)
        out_chars[center - 10] = "G" if out_chars[center - 10] in ("A", "T") else "A"
        r_ref = project_ambiguous_offsets(
            contig, center, dist, F0_TARGET, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        r_out = project_ambiguous_offsets(
            "".join(out_chars), center, dist, F0_TARGET, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertGreater(float(np.abs(r_ref.z[0] - r_out.z[0])), 1e-4)

        # Steer 190: zero-probability offset (+12.0, 0.0) MUST NOT widen the protected union span:
        # 1) projection & valid step count match the positive-probability distribution identically;
        # 2) mutating center + 12 (inside offset +12's span, outside active union [center-9, center+9])
        #    MUST change the WW-SS projection!
        dist_pos_only = [(d, p) for d, p in dist if p > 0.0]
        r_pos_only = project_ambiguous_offsets(
            contig, center, dist_pos_only, grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        r_with_zero = project_ambiguous_offsets(
            contig, center, dist, grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertEqual(r_with_zero.n_valid_steps, r_pos_only.n_valid_steps)
        self.assertLess(float(np.max(np.abs(r_with_zero.z - r_pos_only.z))), 1e-15)

        zero_span_chars = list(contig)
        zero_span_chars[center + 12] = "G" if zero_span_chars[center + 12] in ("A", "T") else "A"
        r_zero_mut = project_ambiguous_offsets(
            "".join(zero_span_chars), center, dist, F0_TARGET, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
        )
        self.assertGreater(float(np.abs(r_ref.z[0] - r_zero_mut.z[0])), 1e-4)

        # Half-step anchor invariance across offsets [-1, 0, +1] with [-7.5, +7.5]:
        # union genomic span is [center - 8, center + 9]
        dist_h = [(-1.0, 0.25), (0.0, 0.50), (1.0, 0.25)]
        mut_h = list(contig)
        for pos in range(center - 8, center + 10):
            mut_h[pos] = "N" if pos % 4 == 0 else ("C" if mut_h[pos] != "C" else "T")
        for strand in ("+", "-"):
            rh1 = project_ambiguous_offsets(
                contig, center, dist_h, grid.freqs, channel="WW-SS", is_half=True, strand=strand, protected_base_span=(-7.5, 7.5)
            )
            rh2 = project_ambiguous_offsets(
                "".join(mut_h), center, dist_h, grid.freqs, channel="WW-SS", is_half=True, strand=strand, protected_base_span=(-7.5, 7.5)
            )
            self.assertLess(float(np.max(np.abs(rh1.z - rh2.z))), 1e-15)

    def test_batch_projector_parity_and_extractors(self) -> None:
        grid = build_competitor_grid()
        contig = _random_seq(800, seed=81)
        # Inject ambiguous N bases at specific genomic locations
        c_list = list(contig)
        c_list[210] = "N"
        c_list[350] = "N"
        c_list[351] = "R"
        contig = "".join(c_list)

        # Mix of edge-cropped (+/-), N-flanked, clean, and +/- strand candidates
        centers = [18, 18, 120, 200, 240, 320, 380, 500, 600, 785]
        strands = ["+", "-", "-", "+", "+", "-", "+", "+", "-", "-"]
        bp = BatchProjector(grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP)
        res_b = bp.project_contig_centers(contig, centers, strands=strands)

        self.assertEqual(res_b.beta_cos.shape, (len(centers), grid.n_freqs))
        self.assertEqual(extract_even_1df(res_b).shape, (len(centers), grid.n_freqs))
        self.assertEqual(extract_oriented_2df(res_b).shape, (len(centers), grid.n_freqs, 2))
        self.assertGreater(res_b.n_fast_path, 0)
        self.assertGreater(res_b.n_fallback_masks, 0)

        for i, (c, s) in enumerate(zip(centers, strands)):
            w = extract_window_around_center(contig, c, is_half=False, strand=s)
            r1 = project_window(w, grid.freqs, channel="WW-SS", is_half=False, strand="+", protected_base_span=MU_MOTIF_SPAN_15BP)
            self.assertTrue(np.array_equal(res_b.valid[i], r1.valid))
            self.assertTrue(np.array_equal(res_b.rank[i], r1.rank))
            self.assertEqual(int(res_b.n_valid_steps[i]), r1.n_valid_steps)
            v = r1.valid
            self.assertLess(float(np.max(np.abs(res_b.beta_cos[i, v] - r1.beta_cos[v]))), 1e-14)
            self.assertLess(float(np.max(np.abs(res_b.beta_sin[i, v] - r1.beta_sin[v]))), 1e-14)
            self.assertLess(float(np.max(np.abs(res_b.z[i, v] - r1.z[v]))), 1e-14)
            self.assertLess(float(np.max(np.abs(extract_even_1df(res_b)[i, v] - extract_even_1df(r1)[v]))), 1e-14)
            self.assertLess(float(np.max(np.abs(extract_oriented_2df(res_b)[i, v] - extract_oriented_2df(r1)[v]))), 1e-14)

    def test_runtime_guards_active_under_python_dash_O(self) -> None:
        # Must raise ValueError (not AssertionError) even under `python3 -O`
        with self.assertRaises(ValueError):
            project_window("ACGT" * 37, F0_TARGET, is_half=False)  # length 148 for is_half=False
        with self.assertRaises(ValueError):
            project_window("A" * 147, F0_TARGET, channel="INVALID")
        with self.assertRaises(ValueError):
            project_window("A" * 147, F0_TARGET, strand="?")
        with self.assertRaises(ValueError):
            project_window("A" * 147, 0.0)
        with self.assertRaises(ValueError):
            project_window("A" * 147, 0.6)
        with self.assertRaises(ValueError):
            project_ambiguous_offsets("A" * 300, 150, [(0.0, 0.4), (1.0, 0.4)])  # sum != 1
        with self.assertRaises(ValueError):
            project_ambiguous_offsets("A" * 300, 150, [(0.25, 1.0)])  # non-half-integer offset
        with self.assertRaises(ValueError):
            build_protected_base_mask(is_half=False, protected_base_span=(5.0, -5.0))
        with self.assertRaises(ValueError):
            build_protected_base_mask(is_half=False, protected_base_offsets=(0.5,))  # not an integer base offset

        # Ill-conditioned ultra-low frequency collinear with [1, t, t^2] must be rejected cleanly
        t = step_coordinates(is_half=False)
        op_ill = build_projection_operator(t, 1e-4, valid_mask=np.abs(t) > 7.5, max_cond=1e6)
        self.assertFalse(bool(op_ill.valid[0]))
        self.assertGreater(float(op_ill.cond[0]), 1e6)


def run_verification_summary() -> dict:
    """Compute exact programmatic verification diagnostics for `docs/tol_choice_projector_spec.md`."""
    import corduroy
    from weft_phase.dsp import ALL_FREQS, T_STEP_146, T_STEP_147_HALF, load_mouse_templates

    grid = build_competitor_grid()
    t_int = step_coordinates(is_half=False)
    t_half = step_coordinates(is_half=True)

    # Conditioning across prespecified masks
    pm15 = build_protected_base_mask(is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP)
    _, vm15 = build_channel_signal_and_mask(np.zeros(147, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm15)
    op_int_15 = build_projection_operator(t_int, grid.freqs, valid_mask=vm15, is_half=False)

    pm17 = build_protected_base_mask(is_half=False, protected_base_span=MU_MOTIF_SPAN_17BP)
    _, vm17 = build_channel_signal_and_mask(np.zeros(147, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm17)
    op_int_17 = build_projection_operator(t_int, grid.freqs, valid_mask=vm17, is_half=False)

    pm21 = build_protected_base_mask(is_half=False, protected_base_span=MU_MOTIF_SPAN_21BP)
    _, vm21 = build_channel_signal_and_mask(np.zeros(147, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm21)
    op_int_21 = build_projection_operator(t_int, grid.freqs, valid_mask=vm21, is_half=False)

    pm_h16 = build_protected_base_mask(is_half=True, protected_base_span=(-7.5, 7.5))
    _, vm_h16 = build_channel_signal_and_mask(np.zeros(148, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm_h16)
    op_half_16 = build_projection_operator(t_half, grid.freqs, valid_mask=vm_h16, is_half=True)

    nyq_idx = int(np.flatnonzero(op_int_15.is_nyquist)[0])
    p30_idx = int(np.flatnonzero(np.abs(grid.freqs - 1.0 / 30.0) < 1e-12)[0])

    # Mutation invariance max delta (all 15 protected bases mutated, 4 channels, all grid freqs)
    seq_orig = _random_seq(147, seed=21)
    rng = np.random.default_rng(101)
    mut_chars = list(seq_orig)
    for idx in range(73 - 7, 73 + 8):
        mut_chars[idx] = [c for c in "ACGTN" if c != mut_chars[idx]][int(rng.integers(0, 4))]
    seq_mut = "".join(mut_chars)
    max_mut_delta = max(
        float(
            np.max(
                np.abs(
                    project_window(seq_orig, grid.freqs, channel=ch, protected_base_span=MU_MOTIF_SPAN_15BP).z
                    - project_window(seq_mut, grid.freqs, channel=ch, protected_base_span=MU_MOTIF_SPAN_15BP).z
                )
            )
        )
        for ch in CHANNELS
    )

    # Strand RC conjugacy max delta across 4 channels and both geometries
    max_rc_delta = 0.0
    for is_half, wlen, span in ((False, 147, MU_MOTIF_SPAN_15BP), (True, 148, (-7.5, 7.5))):
        s = _random_seq(wlen, seed=31 + int(is_half))
        for ch in CHANNELS:
            rp = project_window(s, grid.freqs, channel=ch, is_half=is_half, strand="+", protected_base_span=span)
            rm = project_window(s, grid.freqs, channel=ch, is_half=is_half, strand="-", protected_base_span=span)
            max_rc_delta = max(max_rc_delta, float(np.max(np.abs(rp.z - np.conj(rm.z)))))

    # Quadratic null max residual across grid & both geometries (symmetric + asymmetric masks)
    max_quad_resid = 0.0
    for is_half, tc in ((False, t_int), (True, t_half)):
        yq = 3.25 - 0.047 * tc + 0.00083 * (tc ** 2)
        for vm in (np.abs(tc) > 7.5, (tc < -5.5) | ((tc > 9.5) & (tc < 60.0))):
            rq = project_signal(yq, tc, grid.freqs, valid_mask=vm, is_half=is_half)
            max_quad_resid = max(max_quad_resid, float(np.max(np.abs(rq.z))))

    # Pure sinusoid recovery max error
    max_sin_err = 0.0
    for is_half, tc in ((False, t_int), (True, t_half)):
        vm = (tc > -62.0) & ((tc < -7.5) | (tc > 9.5)) & (tc < 68.0)
        for f in (F0_TARGET, 1.0 / 9.5, 1.0 / 11.2, 1.0 / 3.0, 1.0 / 15.0):
            for amp, phi in ((1.0, 0.0), (2.5, math.pi / 3.0), (0.7, -2.1), (1.3, math.pi)):
                ys = amp * np.cos(2.0 * np.pi * f * tc - phi) + 1.2 - 0.03 * tc + 0.0004 * (tc ** 2)
                rs = project_signal(ys, tc, f, valid_mask=vm, is_half=is_half)
                max_sin_err = max(max_sin_err, abs(complex(rs.z[0]) - complex(amp * math.cos(phi), -amp * math.sin(phi))))

    # Corduroy parity where masks coincide
    dpss_max_diff = max(
        float(np.max(np.abs(dpss0_taper(L, 1.0) - corduroy.dpss0_rs(L, 1.0))))
        for L in (146, 147, 148)
    )
    pm_m5 = build_protected_base_mask(is_half=False, protected_base_span=(-4.0, 4.0))
    _, vm_m5 = build_channel_signal_and_mask(np.zeros(147, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm_m5)
    op_m5 = build_projection_operator(T_STEP_146, ALL_FREQS, valid_mask=vm_m5, is_half=False)
    p_rs_m5 = corduroy.build_masked_gls_matrix_rs(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss", nw=1.0)
    op_diff_m5 = float(np.max(np.abs(op_m5.weights_complex - p_rs_m5)))

    pm_m6h = build_protected_base_mask(is_half=True, protected_base_span=(-5.5, 5.5))
    _, vm_m6h = build_channel_signal_and_mask(np.zeros(148, dtype=np.uint8), channel="WW-SS", protected_base_mask=pm_m6h)
    op_m6h = build_projection_operator(T_STEP_147_HALF, ALL_FREQS, valid_mask=vm_m6h, is_half=True)
    p_rs_m6h = corduroy.build_masked_gls_matrix_rs(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss", nw=1.0)
    op_diff_m6h = float(np.max(np.abs(op_m6h.weights_complex - p_rs_m6h)))

    enc32 = encode_sequences([_random_seq(147, seed=500 + i) for i in range(32)])
    w_unit = WW_SS_LUT[:16].astype(np.complex128)
    tmpls = load_mouse_templates()
    w_ww_conj = tmpls[5]["w_ww"].conj()
    z_rs_unit, z_rs_scaled = corduroy.proj_gls_batch_rs(enc32, p_rs_m5, [w_unit, w_ww_conj])
    z_py_m5 = project_batch(enc32, ALL_FREQS, channel="WW-SS", is_half=False, protected_base_span=(-4.0, 4.0)).z
    batch_unit_diff = float(np.max(np.abs(z_py_m5 - z_rs_unit)))
    batch_scaled_diff = float(np.max(np.abs(z_py_m5 * w_ww_conj[0] - z_rs_scaled)))

    # Single-threaded batch throughput benchmark (5,000 candidate windows across full competitor grid)
    contig_bench = _random_seq(5500, seed=99)
    centers_bench = np.arange(100, 5100, dtype=np.int64)
    bp = BatchProjector(grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP)
    t0 = time.perf_counter()
    res_bench = bp.project_contig_centers(contig_bench, centers_bench)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    return {
        "f0_target_bp_inv": F0_TARGET,
        "corduroy_nearest_f0_bp_inv": CORDUROY_NEAREST_F0,
        "f0_minus_corduroy_bp_inv": F0_VS_CORDUROY_DELTA,
        "corduroy_nearest_period_bp": 1.0 / CORDUROY_NEAREST_F0,
        "competitor_grid": {
            "n_total_freqs": grid.n_freqs,
            "f0_index": grid.f0_index,
            "n_target_band": int(np.sum(grid.target_band_mask)),
            "n_offband_rivals": int(np.sum(grid.offband_rival_mask)),
            "n_sideband_original": int(np.sum(grid.sideband_original_mask)),
            "n_gap_9_10": int(np.sum(grid.gap_9_10_mask)),
            "n_gap_10p6_11p5": int(np.sum(grid.gap_10p6_11p5_mask)),
            "n_coding_harmonics": int(np.sum(grid.coding_harmonic_mask)),
            "n_comb_harmonics": int(np.sum(grid.comb_harmonic_mask)),
        },
        "conditioning": {
            "int_15bp_n_valid_steps": op_int_15.n_valid_steps,
            "int_15bp_cond_f0": float(op_int_15.cond[grid.f0_index]),
            "int_15bp_cond_nyquist_2bp": float(op_int_15.cond[nyq_idx]),
            "int_15bp_rank_nyquist_2bp": int(op_int_15.rank[nyq_idx]),
            "int_15bp_nyquist_parity": op_int_15.nyquist_parity[nyq_idx],
            "int_15bp_cond_30bp": float(op_int_15.cond[p30_idx]),
            "int_15bp_cond_max_grid": float(np.max(op_int_15.cond)),
            "int_17bp_n_valid_steps": op_int_17.n_valid_steps,
            "int_17bp_cond_f0": float(op_int_17.cond[grid.f0_index]),
            "int_21bp_n_valid_steps": op_int_21.n_valid_steps,
            "int_21bp_cond_f0": float(op_int_21.cond[grid.f0_index]),
            "half_16bp_n_valid_steps": op_half_16.n_valid_steps,
            "half_16bp_cond_f0": float(op_half_16.cond[grid.f0_index]),
            "half_16bp_cond_nyquist_2bp": float(op_half_16.cond[nyq_idx]),
            "half_16bp_rank_nyquist_2bp": int(op_half_16.rank[nyq_idx]),
            "half_16bp_nyquist_parity": op_half_16.nyquist_parity[nyq_idx],
            "half_16bp_cond_max_grid": float(np.max(op_half_16.cond)),
        },
        "invariance_and_parity": {
            "max_protected_mutation_delta": max_mut_delta,
            "max_rc_conjugacy_delta": max_rc_delta,
            "max_quadratic_null_residual": max_quad_resid,
            "max_sinusoid_recovery_error": max_sin_err,
            "dpss0_max_diff_vs_corduroy": dpss_max_diff,
            "operator_max_diff_vs_corduroy_int_M5": op_diff_m5,
            "operator_max_diff_vs_corduroy_half_M6": op_diff_m6h,
            "batch_unit_ww_ss_max_diff_vs_corduroy": batch_unit_diff,
            "batch_scaled_mouse_ww_max_diff_vs_corduroy": batch_scaled_diff,
        },
        "benchmark_5000_windows_full_grid": {
            "n_windows": int(centers_bench.size),
            "n_freqs": grid.n_freqs,
            "n_fast_path": res_bench.n_fast_path,
            "n_fallback_masks": res_bench.n_fallback_masks,
            "elapsed_ms_1thread": round(elapsed_ms, 2),
        },
    }


if __name__ == "__main__":
    if "--summary" in sys.argv:
        print(json.dumps(run_verification_summary(), indent=2))
    else:
        unittest.main()
