"""Verification suite for ``pos_lab/masking_gls.py`` and ``pos_lab/incoh_power.py``.

Run under optimized Python (zero bare ``assert`` statements):
    OMP_NUM_THREADS=1 python3 -O -m unittest -v tests/test_pos_lab_dsp.py
"""
from __future__ import annotations

import ast
from collections.abc import Sequence
import json
from pathlib import Path
import unittest

import numpy as np

from investigations.tree_of_life.pos_lab.incoh_power import (
    CODING_SENTINEL_FREQS,
    KM6_SIDEBANDS,
    KM8_SIDEBANDS,
    LEGACY_SIDEBANDS,
    ORACLE_BROKEN_LEGACY_TAG,
    compute_coding_sentinel,
    compute_km_incoh_contrast,
    compute_paired_km_log_ratio,
    compute_transfer_kernel,
    legacy_delta_p_incoh,
    solve_km_sideband_weights,
    solve_km_weights_for_stft,
    stft_km_incoh_profile,
)
from investigations.tree_of_life.pos_lab.masking_gls import (
    F0_TARGET,
    PrefixSumMultiHoleGLS,
    RC_DINUC_PERM,
    base_coordinates,
    dense_wls_reference,
    encode_dinuc_signal,
    encode_sequence,
    holes_to_base_mask,
    holes_to_step_mask,
    mask_to_hole_runs,
    reverse_complement_sequence,
    step_coordinates,
    stft_profile_multi_hole,
    symmetrize_rc_weights,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_mouse_m6_w12() -> np.ndarray:
    tmpl = json.loads((REPO_ROOT / "weft_phase/data/mouse_esc_templates_v1.json").read_text())["templates"]["M6"]
    return symmetrize_rc_weights(np.array(tmpl["w12_real"]) + 1j * np.array(tmpl["w12_imag"]))


def _rand_dna(rng: np.random.Generator, n: int, length: int, probs: Sequence[float] | None = None) -> np.ndarray:
    return rng.choice(np.arange(4, dtype=np.uint8), size=(n, length), p=probs)


def _colored_noise(rng: np.random.Generator, n: int, win_len: int, alpha: float = 1.5) -> np.ndarray:
    nfft = 256
    f = np.fft.rfftfreq(nfft)
    sf = np.zeros_like(f)
    sf[1:] = f[1:] ** (-0.5 * alpha)
    raw = np.fft.irfft(np.fft.rfft(rng.standard_normal((n, nfft)), axis=1) * sf[None, :], n=nfft, axis=1)
    seg = raw[:, 80 : 80 + win_len]
    return seg / float(np.std(seg))


def _poly_t_dna(rng: np.random.Generator, n: int, length: int) -> np.ndarray:
    enc = np.empty((n, length), dtype=np.uint8)
    enc[:, 0] = rng.choice(4, size=n, p=[0.18, 0.08, 0.08, 0.66])
    for j in range(1, length):
        prev_t = enc[:, j - 1] == 3
        u = rng.random(n)
        enc[:, j] = np.where(
            prev_t,
            np.where(u < 0.89, 3, rng.choice(3, size=n)),
            rng.choice(4, size=n, p=[0.18, 0.10, 0.10, 0.62]),
        )
    return enc


def _coding_3bp_dna(rng: np.random.Generator, n: int, length: int) -> np.ndarray:
    probs = (
        np.array([0.40, 0.10, 0.10, 0.40]),
        np.array([0.40, 0.10, 0.10, 0.40]),
        np.array([0.08, 0.42, 0.42, 0.08]),
    )
    enc = np.empty((n, length), dtype=np.uint8)
    for j in range(length):
        enc[:, j] = rng.choice(4, size=n, p=probs[j % 3])
    return enc


class TestHygieneAndParity(unittest.TestCase):
    def test_zero_ast_asserts_and_loc_ceiling(self) -> None:
        lib_targets = (
            REPO_ROOT / "investigations/tree_of_life/pos_lab/masking_gls.py",
            REPO_ROOT / "investigations/tree_of_life/pos_lab/incoh_power.py",
        )
        all_targets = lib_targets + (REPO_ROOT / "tests/test_pos_lab_dsp.py",)
        for path in all_targets:
            txt = path.read_text()
            tree = ast.parse(txt)
            n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            self.assertEqual(n_assert, 0, f"{path.name} contains {n_assert} AST assert statements")
        for path in lib_targets:
            self.assertLessEqual(len(path.read_text().splitlines()), 680, f"{path.name} exceeds 680 LOC")

    def test_prefix_sum_gls_parity_0_1_2_5_holes_and_nyquist(self) -> None:
        rng = np.random.default_rng(101)
        freqs = np.array([F0_TARGET, 1.0 / 7.5, 1.0 / 15.0, 1.0 / 3.0, 0.5])
        hole_configs = {
            0: [],
            1: [(-35.0, 10.0)],
            2: [(-35.0, 10.0), (120.0, 400.0)],
            5: [(-480.0, -420.0), (-210.0, -170.0), (-35.0, 10.0), (120.0, 260.0), (350.0, 440.0)],
        }
        for half_win, is_half, taper in ((250, False, "hann"), (550, False, "dpss"), (550, True, "hann")):
            t = step_coordinates(half_win=half_win, is_half=is_half)
            b = base_coordinates(half_win=half_win, is_half=is_half)
            gls = PrefixSumMultiHoleGLS(t, freqs, taper=taper, nw=1.0)
            sig_real = rng.standard_normal(t.size)
            sig_cplx = rng.standard_normal(t.size) + 1j * rng.standard_normal(t.size)
            for n_holes, holes in hole_configs.items():
                if half_win == 250 and n_holes == 5:
                    holes = [(-220.0, -190.0), (-110.0, -90.0), (-35.0, 10.0), (70.0, 110.0), (150.0, 210.0)]
                vm = holes_to_step_mask(b, holes)
                runs = mask_to_hole_runs(vm)
                for sig in (sig_real, sig_cplx):
                    res = gls.solve_window(sig, runs, min_valid_frac=0.05)
                    self.assertTrue(bool(np.all(res.valid_mask)))
                    z_ref, v_ref = dense_wls_reference(sig, t, gls.w, freqs, vm)
                    self.assertLess(float(np.max(np.abs(res.z - z_ref))), 1e-12)
                    self.assertLess(float(np.max(np.abs(res.v_gain - v_ref))), 1e-12)
                # Also verify materialized projectors match solve_window & V_0
                P, vg, v_ok, _ = gls.build_projectors(runs, min_valid_frac=0.05)
                self.assertTrue(bool(np.all(v_ok)))
                self.assertLess(float(np.max(np.abs(P @ sig_cplx - gls.solve_window(sig_cplx, runs, min_valid_frac=0.05).z))), 1e-12)
                self.assertLess(float(np.max(np.abs(np.sum(P.real ** 2 + P.imag ** 2, axis=1) - vg))), 1e-12)

        # Regression: overlapping step_holes passed directly to PrefixSumMultiHoleGLS must merge idempotently
        t_ov = step_coordinates(half_win=50, is_half=False)
        gls_ov = PrefixSumMultiHoleGLS(t_ov, freqs, taper="hann")
        sig_ov = rng.standard_normal(t_ov.size)
        r_ov = gls_ov.solve_window(sig_ov, [(10, 25), (15, 30), (28, 35)], min_valid_frac=0.05)
        r_mg = gls_ov.solve_window(sig_ov, [(10, 35)], min_valid_frac=0.05)
        self.assertEqual(r_ov.m_keep, r_mg.m_keep)
        self.assertEqual(r_ov.valid_frac, r_mg.valid_frac)
        self.assertEqual(float(np.max(np.abs(r_ov.z - r_mg.z))), 0.0)
        self.assertEqual(float(np.max(np.abs(r_ov.v_gain - r_mg.v_gain))), 0.0)
        P_ov, v_ov, _, _ = gls_ov.build_projectors([(10, 25), (15, 30), (28, 35)], min_valid_frac=0.05)
        P_mg, v_mg, _, _ = gls_ov.build_projectors([(10, 35)], min_valid_frac=0.05)
        self.assertEqual(float(np.max(np.abs(P_ov - P_mg))), 0.0)
        self.assertEqual(float(np.max(np.abs(v_ov - v_mg))), 0.0)

    def test_protected_base_mutation_exact_zero_invariance(self) -> None:
        rng = np.random.default_rng(202)
        w12 = _load_mouse_m6_w12()
        holes = [(-35.0, 10.0), (120.0, 400.0), (-320.0, -295.0)]
        half_win = 550
        b = base_coordinates(half_win=half_win, is_half=False)
        masked_b = holes_to_base_mask(b, holes)
        self.assertGreater(int(np.sum(masked_b)), 300)

        enc1 = _rand_dna(rng, 12, b.size)
        enc1[:, 42] = 4  # inject N base outside explicit holes
        enc2 = enc1.copy()
        # Mutate EVERY base inside EVERY hole (including N flips)
        enc2[:, masked_b] = rng.choice(np.arange(5, dtype=np.uint8), size=(12, int(np.sum(masked_b))))

        for kw in ({"channel": "WW-SS"}, {"w12": w12}):
            s1, vm1 = encode_dinuc_signal(enc1, is_half=False, holes=holes, **kw)
            s2, vm2 = encode_dinuc_signal(enc2, is_half=False, holes=holes, **kw)
            self.assertTrue(np.array_equal(vm1, vm2))
            self.assertEqual(float(np.max(np.abs(s1 - s2))), 0.0)

            offs = np.arange(-500.0, 501.0, 25.0)
            p1 = stft_profile_multi_hole(
                enc1, half_win=half_win, holes=holes, freqs=(F0_TARGET, 0.5),
                offsets=offs, compute_composition=True, **kw
            )
            p2 = stft_profile_multi_hole(
                enc2, half_win=half_win, holes=holes, freqs=(F0_TARGET, 0.5),
                offsets=offs, compute_composition=True, **kw
            )
            self.assertTrue(np.array_equal(p1.valid_mask, p2.valid_mask))
            ok = p1.valid_mask
            self.assertEqual(float(np.max(np.abs(p1.z_mean[ok] - p2.z_mean[ok]))), 0.0)
            self.assertEqual(float(np.max(np.abs(p1.p_coh[ok] - p2.p_coh[ok]))), 0.0)
            self.assertEqual(float(np.max(np.abs(p1.p_incoh_norm[ok] - p2.p_incoh_norm[ok]))), 0.0)
            gc_ok = np.isfinite(p1.gc_profile)
            self.assertEqual(float(np.max(np.abs(p1.gc_profile[gc_ok] - p2.gc_profile[gc_ok]))), 0.0)

    def test_reverse_complement_conjugacy(self) -> None:
        rng = np.random.default_rng(303)
        w12 = _load_mouse_m6_w12()
        self.assertLess(float(np.max(np.abs(w12 - np.conj(w12[RC_DINUC_PERM])))), 1e-14)
        freqs = np.array([F0_TARGET, 1.0 / 7.5, 1.0 / 15.0, 0.5])

        for is_half in (False, True):
            half_win = 120
            b = base_coordinates(half_win=half_win, is_half=is_half)
            t = step_coordinates(half_win=half_win, is_half=is_half)
            holes_fwd = [(-18.0, 7.0), (40.0, 55.0)]
            vm_fwd = holes_to_step_mask(b, holes_fwd)
            vm_rev = vm_fwd[::-1]  # exact reflected step mask under t -> -t
            gls = PrefixSumMultiHoleGLS(t, freqs, taper="hann")
            P_fwd, _, ok_f, _ = gls.build_projectors(mask_to_hole_runs(vm_fwd))
            P_rev, _, ok_r, _ = gls.build_projectors(mask_to_hole_runs(vm_rev))
            self.assertTrue(bool(np.all(ok_f)) and bool(np.all(ok_r)))
            # Exact projector conjugacy: P_rev(-t, f) == conj(P_fwd(t, f))
            self.assertLess(float(np.max(np.abs(P_rev[:, ::-1] - np.conj(P_fwd)))), 1e-13)

            # Sequence-level and STFT-level conjugacy for WW-SS and complex w12
            seq = "".join(rng.choice(list("ACGT"), size=b.size))
            seq_rc = reverse_complement_sequence(seq)
            # Reflected half-open holes on base coordinates (exact base_mask[::-1])
            b_mask_rev = holes_to_base_mask(b, holes_fwd)[::-1]
            # Convert contiguous True runs in b_mask_rev back to half-open coordinate intervals
            rev_runs = mask_to_hole_runs(~b_mask_rev)
            holes_rev = [(float(b[a]) - 0.1, float(b[e - 1]) + 0.1) for a, e in rev_runs]

            for kw in ({"channel": "WW-SS"}, {"w12": w12}):
                s_f, _ = encode_dinuc_signal(seq, is_half=is_half, holes=holes_fwd, **kw)
                s_r, _ = encode_dinuc_signal(seq_rc, is_half=is_half, holes=holes_rev, **kw)
                z_f = gls.solve_window(s_f, mask_to_hole_runs(vm_fwd)).z
                z_r = gls.solve_window(s_r, mask_to_hole_runs(vm_rev)).z
                self.assertLess(float(np.max(np.abs(z_r - np.conj(z_f)))), 1e-12)

                offs = np.arange(-70.0, 71.0, 10.0)
                st_f = stft_profile_multi_hole([seq], half_win=half_win, is_half=is_half, holes=holes_fwd, freqs=freqs, offsets=offs, **kw)
                st_r = stft_profile_multi_hole([seq_rc], half_win=half_win, is_half=is_half, holes=holes_rev, freqs=freqs, offsets=offs, **kw)
                self.assertTrue(np.array_equal(st_r.valid_mask[::-1], st_f.valid_mask))
                ok = st_f.valid_mask
                self.assertLess(float(np.max(np.abs(st_r.z_mean[::-1][ok] - np.conj(st_f.z_mean[ok])))), 1e-12)

    def test_stft_phase_rotation_sign_and_imag_exactness(self) -> None:
        # Steer 230: planted global wave Re(Z_true * exp(+2j*pi*f0*t)) must yield constant Z_true at ALL offsets.
        phi0 = 0.73
        z_true = np.exp(-1j * phi0)
        for is_half in (False, True):
            t = step_coordinates(half_win=250, is_half=is_half)
            sig = np.cos(phi0) * np.cos(2.0 * np.pi * F0_TARGET * t) + np.sin(phi0) * np.sin(2.0 * np.pi * F0_TARGET * t)
            offs = np.array([-113.0, -37.0, 0.0, 23.0, 97.0])
            res = stft_profile_multi_hole(sig[None, :], half_win=250, is_half=is_half, freqs=(F0_TARGET,), offsets=offs)
            self.assertTrue(bool(np.all(res.valid_mask)))
            self.assertLess(float(np.max(np.abs(res.z_mean[:, 0] - z_true))), 1e-12)
            # Exact sign of Im(z) = -sin(phi0) < 0 at every offset (catches both phase_rot and GLS Im sign flips)
            self.assertTrue(bool(np.all(res.z_mean[:, 0].imag < -0.6)))

    def test_symmetrize_rc_weights_enforces_rc_conjugacy(self) -> None:
        # Steer 230: asymmetric weights violate RC conjugacy until projected by symmetrize_rc_weights.
        rng = np.random.default_rng(314)
        w_asym = np.zeros(16, dtype=np.complex128)
        w_asym[0] = 1.0 + 0.7j  # AA only (RC partner TT=15 is 0 -> strictly non-RC-symmetric)
        w_asym[6] = 0.4 - 0.9j  # CG (self-RC, non-zero imag breaks self-RC realness)
        self.assertGreater(float(np.max(np.abs(w_asym - np.conj(w_asym[RC_DINUC_PERM])))), 0.5)
        w_sym = symmetrize_rc_weights(w_asym)
        self.assertLess(float(np.max(np.abs(w_sym - np.conj(w_sym[RC_DINUC_PERM])))), 1e-14)
        self.assertGreater(float(np.linalg.norm(w_sym)), 0.5)
        self.assertLess(float(np.max(np.abs(symmetrize_rc_weights(w_sym) - w_sym))), 1e-14)

        b = base_coordinates(half_win=120, is_half=False)
        t = step_coordinates(half_win=120, is_half=False)
        seq = "".join(rng.choice(list("ACGT"), size=b.size))
        seq_rc = reverse_complement_sequence(seq)
        gls = PrefixSumMultiHoleGLS(t, (F0_TARGET,), taper="hann")
        # Raw asymmetric weights fail sequence-level RC conjugacy
        sf_a, _ = encode_dinuc_signal(seq, w12=w_asym)
        sr_a, _ = encode_dinuc_signal(seq_rc, w12=w_asym)
        self.assertGreater(abs(gls.solve_window(sr_a, []).z[0] - np.conj(gls.solve_window(sf_a, []).z[0])), 1e-3)
        # Symmetrized weights restore exact RC conjugacy
        sf_s, _ = encode_dinuc_signal(seq, w12=w_sym)
        sr_s, _ = encode_dinuc_signal(seq_rc, w12=w_sym)
        self.assertLess(abs(gls.solve_window(sr_s, []).z[0] - np.conj(gls.solve_window(sf_s, []).z[0])), 1e-12)


class TestSTFTGatesAndCoreAttenuation(unittest.TestCase):
    def test_pol_iii_asymmetric_mask_conditioning_gates(self) -> None:
        rng = np.random.default_rng(404)
        enc = _rand_dna(rng, 16, 501)
        offs = np.array([-60.0, -40.0, -20.0, 0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0])
        res = stft_profile_multi_hole(
            enc, half_win=250, holes=[(0.0, 80.0)], freqs=(F0_TARGET,), offsets=offs
        )
        # Inside [0, +80) hole: xg=+20, +40, +60 fail support gate; flanks & edges stay valid
        self.assertTrue(bool(np.all(res.valid_mask[[0, 1, 2, 3, 7, 8, 9]])))
        self.assertFalse(bool(np.any(res.valid_mask[[4, 5, 6]])))
        self.assertEqual(int(res.m_keep[5]), 0)
        self.assertTrue(bool(np.all(np.isnan(res.p_coh[[4, 5, 6]]))))
        self.assertTrue(bool(np.all(np.isfinite(res.p_coh[[0, 1, 2, 3, 7, 8, 9]]))))

    def test_unbiased_core_attenuation_fix_vs_broken_legacy(self) -> None:
        rng = np.random.default_rng(505)
        t = step_coordinates(half_win=250, is_half=False)
        n = 400
        phases = rng.uniform(0.0, 2.0 * np.pi, size=n)
        # Pure constant-amplitude 10.3 bp wave + tiny white noise across entire +-250 bp
        sig = 1.0 * np.cos(2.0 * np.pi * F0_TARGET * t[None, :] + phases[:, None]) + 0.05 * rng.standard_normal((n, t.size))
        offs = np.array([-100.0, -80.0, -15.0, -10.0, 0.0, 10.0, 15.0, 80.0, 100.0])
        out = stft_km_incoh_profile(
            sig, half_win=250, holes=[(-15.0, 16.0)], offsets=offs,
            mode="km8", include_legacy_oracle=True, min_valid_frac=0.25,
        )
        stft = out["stft"]
        incoh = out["incoh"]
        leg = out["legacy_broken"]
        self.assertEqual(leg.oracle_tag, ORACLE_BROKEN_LEGACY_TAG)

        flank_idx = [0, 1, 7, 8]
        core_idx = [2, 3, 4, 5, 6]
        # Legacy clipped-Hann attenuates core center by -40% to -50%
        leg_ratio = float(np.mean(leg.delta_p_incoh[core_idx]) / np.mean(leg.delta_p_incoh[flank_idx]))
        self.assertLess(leg_ratio, 0.65)
        # Unbiased KM linear (V_0(x)/V_0_ref rescaled) and p_incoh_raw stay flat (~1.00)!
        unb_ratio = float(np.mean(incoh.km_linear[core_idx]) / np.mean(incoh.km_linear[flank_idx]))
        raw_ratio = float(np.mean(stft.p_incoh_raw[core_idx, 0]) / np.mean(stft.p_incoh_raw[flank_idx, 0]))
        self.assertGreater(unb_ratio, 0.95)
        self.assertLess(unb_ratio, 1.05)
        self.assertGreater(raw_ratio, 0.95)
        self.assertLess(raw_ratio, 1.05)

    def test_pm550_variable_nrl_and_per_event_holes(self) -> None:
        rng = np.random.default_rng(606)
        enc = _rand_dna(rng, 6, 1101)
        per_ev = [[(-35.0, 10.0), (120.0 + 10.0 * i, 180.0 + 10.0 * i)] for i in range(6)]
        offs = np.arange(-500.0, 501.0, 50.0)
        res = stft_profile_multi_hole(
            enc, half_win=550, per_event_holes=per_ev, freqs=(F0_TARGET,),
            offsets=offs, return_per_event=True, compute_composition=True,
        )
        self.assertEqual(res.offsets.size, 21)
        self.assertEqual(float(res.offsets[0]), -500.0)
        self.assertEqual(float(res.offsets[-1]), 500.0)
        self.assertEqual(res.z_per_event.shape, (6, 21, 1))
        self.assertTrue(bool(np.all(res.valid_mask[[0, 1, 2, -2, -1]])))
        self.assertIsNotNone(res.valid_per_event)
        self.assertIsNotNone(res.gc_per_event)
        self.assertIsNotNone(res.poly_at_per_event)
        self.assertEqual(res.gc_per_event.shape, (6, 21))
        self.assertEqual(res.poly_at_per_event.shape, (6, 21))
        # Per-event holes [120+10i, 180+10i) must mask gc_per_event at offset +150 for event 0
        idx_150 = int(np.flatnonzero(offs == 150.0)[0])
        self.assertTrue(np.isnan(res.gc_per_event[0, idx_150]))

    def test_assembly_gap_n_run_averages_valid_only_and_never_zeroes(self) -> None:
        # Steer 225: 160-bp N run in 1 of 50 windows must exclude ONLY that window at gap offsets,
        # never silently zero cells, and return NaN when 0 valid windows (or <2 for p_coh_debiased).
        rng = np.random.default_rng(625)
        enc_clean = _rand_dna(rng, 50, 501)
        offs = np.array([-120.0, -40.0, 0.0, 40.0, 120.0])
        enc_gapped = enc_clean.copy()
        # Base index 170..330 corresponds to coordinates -80..+79 (160-bp N run covering offsets -40, 0, +40)
        enc_gapped[0, 170:330] = 4

        ref49 = stft_profile_multi_hole(
            enc_clean[1:], half_win=250, freqs=(F0_TARGET, *KM8_SIDEBANDS),
            offsets=offs, return_per_event=True, compute_composition=True,
        )
        got50 = stft_profile_multi_hole(
            enc_gapped, half_win=250, freqs=(F0_TARGET, *KM8_SIDEBANDS),
            offsets=offs, return_per_event=True, compute_composition=True,
        )
        self.assertEqual(got50.valid_per_event.shape, (50, 5))
        self.assertEqual(got50.valid_event_counts.shape, (5,))
        # Offset 0 (idx=2) is deep inside window 0's 160-bp N run: window 0 invalid, 49 windows valid
        self.assertFalse(bool(got50.valid_per_event[0, 2]))
        self.assertTrue(bool(np.all(got50.valid_per_event[1:, 2])))
        self.assertEqual(int(got50.valid_event_counts[2]), 49)
        self.assertTrue(bool(got50.valid_mask[2]))
        self.assertTrue(bool(np.all(np.isnan(got50.z_per_event[0, 2]))))
        self.assertTrue(bool(np.all(np.isnan(got50.p_per_event_norm[0, 2]))))
        self.assertTrue(np.isnan(got50.gc_per_event[0, 2]))
        self.assertTrue(np.isnan(got50.poly_at_per_event[0, 2]))
        # Aggregated profiles at offset 0 match the 49 clean windows identically!
        self.assertLess(float(np.max(np.abs(got50.z_mean[2] - ref49.z_mean[2]))), 1e-12)
        self.assertLess(float(np.max(np.abs(got50.p_coh[2] - ref49.p_coh[2]))), 1e-12)
        self.assertLess(float(np.max(np.abs(got50.p_coh_debiased[2] - ref49.p_coh_debiased[2]))), 1e-12)
        self.assertLess(float(np.max(np.abs(got50.p_incoh_raw[2] - ref49.p_incoh_raw[2]))), 1e-12)
        self.assertLess(float(np.max(np.abs(got50.p_incoh_norm[2] - ref49.p_incoh_norm[2]))), 1e-12)
        self.assertLess(abs(float(got50.gc_profile[2] - ref49.gc_profile[2])), 1e-12)
        self.assertLess(abs(float(got50.poly_at_profile[2] - ref49.poly_at_profile[2])), 1e-12)
        # Flank offsets (-120, +120) have all 50 windows valid
        self.assertEqual(int(got50.valid_event_counts[0]), 50)
        self.assertEqual(int(got50.valid_event_counts[4]), 50)

        # Full KM pipeline with 160-bp N run stays finite with zero silent zeros or invalid p0 flags
        km_out = stft_km_incoh_profile(enc_gapped, half_win=250, offsets=offs, return_per_event=True, compute_composition=True)
        self.assertTrue(bool(np.all(np.isfinite(km_out["incoh"].km_log_ratio))))
        self.assertFalse(bool(np.any(km_out["incoh"].p0_invalid_triggered)))

        # All-gapped offset (0 valid windows) -> strictly NaN everywhere, NEVER 0.0 or -69.08
        enc_all_gap = enc_clean[:8].copy()
        enc_all_gap[:, 170:330] = 4
        km_all = stft_km_incoh_profile(enc_all_gap, half_win=250, offsets=offs, return_per_event=True, compute_composition=True)
        st_all, ic_all = km_all["stft"], km_all["incoh"]
        self.assertEqual(int(st_all.valid_event_counts[2]), 0)
        self.assertFalse(bool(st_all.valid_mask[2]))
        self.assertTrue(bool(np.all(np.isnan(st_all.z_mean[2]))))
        self.assertTrue(bool(np.all(np.isnan(st_all.p_coh[2]))))
        self.assertTrue(bool(np.all(np.isnan(st_all.p_coh_debiased[2]))))
        self.assertTrue(bool(np.all(np.isnan(st_all.p_incoh_norm[2]))))
        self.assertTrue(np.isnan(st_all.gc_profile[2]))
        self.assertTrue(np.isnan(st_all.poly_at_profile[2]))
        self.assertTrue(np.isnan(ic_all.km_log_ratio[2]))
        self.assertTrue(np.isnan(ic_all.km_linear[2]))
        self.assertTrue(bool(ic_all.p0_invalid_triggered[2]))

        # Single valid window (n_valid == 1 < 2) -> p_coh_debiased strictly NaN while p_coh/p_incoh finite
        enc_one_ok = enc_clean[:8].copy()
        enc_one_ok[1:, 170:330] = 4
        st_one = stft_profile_multi_hole(enc_one_ok, half_win=250, freqs=(F0_TARGET,), offsets=offs)
        self.assertEqual(int(st_one.valid_event_counts[2]), 1)
        self.assertTrue(np.isfinite(st_one.p_coh[2, 0]))
        self.assertTrue(np.isfinite(st_one.p_incoh_norm[2, 0]))
        self.assertTrue(np.isnan(st_one.p_coh_debiased[2, 0]))


class TestKMWhittleCalibrationAndGuards(unittest.TestCase):
    def test_transfer_kernel_parseval_and_km6_vs_km8_vs_nonneg(self) -> None:
        tau = np.arange(-39.5, 40.0, 1.0)
        b_loc = np.arange(-40.0, 41.0, 1.0)
        runs = mask_to_hole_runs(holes_to_step_mask(b_loc, [(-6.0, 7.0)]))
        for mode, sb in (("km6", KM6_SIDEBANDS), ("km8", KM8_SIDEBANDS)):
            f_all = np.concatenate(([F0_TARGET], sb))
            gls = PrefixSumMultiHoleGLS(tau, f_all, taper="hann")
            P, _, vok, _ = gls.build_projectors(runs)
            self.assertTrue(bool(np.all(vok)))
            _, K = compute_transfer_kernel(P, tau, n_grid=1024)
            # Parseval identity: mean_f |H_k(f)|^2 == 1.0
            self.assertLess(float(np.max(np.abs(np.mean(K, axis=1) - 1.0))), 1e-13)
            w = solve_km_sideband_weights(P, tau, sb, ridge=1e-8)
            self.assertLess(float(w.kernel_mismatch_km), 1e-5)
            self.assertTrue(bool(np.all(w.alpha_nonneg >= 0.0)))
            self.assertAlmostEqual(float(np.sum(w.alpha_nonneg)), 1.0, places=12)
            # Curvature-cancelling KM strictly reduces kernel mismatch vs nonnegative
            self.assertLess(float(w.kernel_mismatch_km), float(w.kernel_mismatch_nonneg))
            if mode == "km8":
                # Conflict C6 check: KM-8 has low ||alpha||_2^2 (< 2.0)
                self.assertLess(float(w.alpha_km_l2_sq), 2.0)

    def test_null_calibration_stress_legacy_fails_km8_passes_and_recovers_signal(self) -> None:
        rng = np.random.default_rng(707)
        w12 = _load_mouse_m6_w12()
        tau = np.arange(-39.5, 40.0, 1.0)
        b_loc = np.arange(-40.0, 41.0, 1.0)
        f_all = np.concatenate(([F0_TARGET], KM8_SIDEBANDS, LEGACY_SIDEBANDS, CODING_SENTINEL_FREQS))
        gls = PrefixSumMultiHoleGLS(tau, f_all, taper="hann")
        N = 4000

        # 1) mr=6 on 1/f^1.5 colored noise: ORACLE_BROKEN_LEGACY fails (z < -5), KM-8 calibrated (|z| <= 2.5)
        hole6 = [(-6.0, 7.0)]
        runs6 = mask_to_hole_runs(holes_to_step_mask(b_loc, hole6))
        P6, _, _, _ = gls.build_projectors(runs6)
        w6 = solve_km_sideband_weights(P6[:9], tau, KM8_SIDEBANDS, ridge=1e-8)
        col = _colored_noise(rng, N, tau.size, alpha=1.5)
        r6 = gls.solve_batch(col, runs6)
        pn6 = (r6.z.real ** 2 + r6.z.imag ** 2) / r6.v_gain[None, :]
        leg6 = legacy_delta_p_incoh(pn6[:, 0], pn6[:, 9], pn6[:, 10]).delta_p_incoh
        km6 = pn6[:, 0] - pn6[:, 1:9] @ w6.alpha_km
        z_leg6 = float(np.mean(leg6) / (np.std(leg6, ddof=1) / np.sqrt(N)))
        z_km6 = float(np.mean(km6) / (np.std(km6, ddof=1) / np.sqrt(N)))
        self.assertGreater(abs(z_leg6), 5.0)
        self.assertLessEqual(abs(z_km6), 2.5)

        # 2) mr=20 on 1/f^1.5 + SBS17b-like poly-T + 3.00 bp coding: LEGACY blows up (> +5), KM-8 calibrated!
        hole20 = [(-19.5, 20.5)]
        runs20 = mask_to_hole_runs(holes_to_step_mask(b_loc, hole20))
        P20, _, _, _ = gls.build_projectors(runs20, min_valid_frac=0.10)
        w20 = solve_km_sideband_weights(P20[:9], tau, KM8_SIDEBANDS, ridge=1e-8)

        r20_col = gls.solve_batch(col, runs20, min_valid_frac=0.10)
        pn20_c = (r20_col.z.real ** 2 + r20_col.z.imag ** 2) / r20_col.v_gain[None, :]
        leg20_c = legacy_delta_p_incoh(pn20_c[:, 0], pn20_c[:, 9], pn20_c[:, 10]).delta_p_incoh
        km20_c = pn20_c[:, 0] - pn20_c[:, 1:9] @ w20.alpha_km
        self.assertGreater(float(np.mean(leg20_c) / (np.std(leg20_c, ddof=1) / np.sqrt(N))), 5.0)
        self.assertLessEqual(abs(float(np.mean(km20_c) / (np.std(km20_c, ddof=1) / np.sqrt(N)))), 2.5)

        n_pt = 8000
        sig_pt, _ = encode_dinuc_signal(_poly_t_dna(rng, n_pt, 81), w12=w12, holes=hole20)
        r20_pt = gls.solve_batch(sig_pt, runs20, min_valid_frac=0.10)
        pn20_pt = (r20_pt.z.real ** 2 + r20_pt.z.imag ** 2) / r20_pt.v_gain[None, :]
        leg20_pt = legacy_delta_p_incoh(pn20_pt[:, 0], pn20_pt[:, 9], pn20_pt[:, 10]).delta_p_incoh
        km20_pt = pn20_pt[:, 0] - pn20_pt[:, 1:9] @ w20.alpha_km
        self.assertGreater(float(np.mean(leg20_pt) / (np.std(leg20_pt, ddof=1) / np.sqrt(n_pt))), 5.0)
        self.assertLessEqual(abs(float(np.mean(km20_pt) / (np.std(km20_pt, ddof=1) / np.sqrt(n_pt)))), 2.5)

        # 3) 3.00 bp coding DNA: KM-8 stays calibrated AND coding sentinel flags 3.00 bp explicitly!
        sig_cd, _ = encode_dinuc_signal(_coding_3bp_dna(rng, N, 81), channel="WW-SS", holes=hole6)
        r6_cd = gls.solve_batch(sig_cd, runs6)
        pn6_cd = (r6_cd.z.real ** 2 + r6_cd.z.imag ** 2) / r6_cd.v_gain[None, :]
        km6_cd = pn6_cd[:, 0] - pn6_cd[:, 1:9] @ w6.alpha_km
        self.assertLessEqual(abs(float(np.mean(km6_cd) / (np.std(km6_cd, ddof=1) / np.sqrt(N)))), 2.5)
        cs_cd = compute_coding_sentinel(float(np.mean(pn6_cd[:, 0])), np.mean(pn6_cd[:, 11:15], axis=0))
        self.assertGreater(float(cs_cd.coding_3bp_ratio), 3.0)
        self.assertTrue(bool(cs_cd.flagged_coding_or_repeat))

        # 4) Planted 10.3 bp random-phase signal on 1/f^1.5 colored noise: strong recovery (z > 10)!
        phi = rng.uniform(0.0, 2.0 * np.pi, size=N)
        sig_pl = col + 0.55 * np.cos(2.0 * np.pi * F0_TARGET * tau[None, :] + phi[:, None])
        r6_pl = gls.solve_batch(sig_pl, runs6)
        pn6_pl = (r6_pl.z.real ** 2 + r6_pl.z.imag ** 2) / r6_pl.v_gain[None, :]
        km6_pl = pn6_pl[:, 0] - pn6_pl[:, 1:9] @ w6.alpha_km
        z_pl = float(np.mean(km6_pl) / (np.std(km6_pl, ddof=1) / np.sqrt(N)))
        self.assertGreater(z_pl, 10.0)
        # Paired KM log-ratio cleanly recovers excess & coding sentinel stays unflagged
        paired = compute_paired_km_log_ratio(
            float(np.mean(pn6_pl[:, 0])), np.mean(pn6_pl[:, 1:9], axis=0),
            float(np.mean(pn6[:, 0])), np.mean(pn6[:, 1:9], axis=0),
            w6, n_eff=float(N),
        )
        self.assertGreater(float(paired["q_km_log"]), 0.25)
        self.assertFalse(bool(paired["bg_floor_triggered"]))
        cs_pl = compute_coding_sentinel(float(np.mean(pn6_pl[:, 0])), np.mean(pn6_pl[:, 11:15], axis=0))
        self.assertFalse(bool(cs_pl.flagged_coding_or_repeat))

    def test_coding_sentinel_flags_2bp_dinucleotide_repeat(self) -> None:
        # (CA)_n microsatellite repeat oscillates at 2.0 bp Nyquist on YR-RY and w12 (zero singular error!)
        rng = np.random.default_rng(808)
        w12 = _load_mouse_m6_w12()
        base = list(("CA" * 251)[:501])
        # Inject 10% point noise so f0 power is finite and nonzero
        for idx in rng.choice(501, size=50, replace=False):
            base[int(idx)] = "T"
        seq = "".join(base)
        for kw in ({"channel": "YR-RY"}, {"w12": w12}):
            out = stft_km_incoh_profile(
                [seq], half_win=250, offsets=np.array([0.0]),
                include_coding_sentinel=True, **kw,
            )
            cs = out["coding_sentinel"]
            self.assertTrue(bool(np.isfinite(cs.coding_sentinel_ratio[0])))
            self.assertGreater(float(cs.ratios[0, 0]), 5.0)
            self.assertTrue(bool(cs.flagged_coding_or_repeat[0]))

    def test_adversarial_bg_floor_guard_never_nan_or_inf(self) -> None:
        weights = solve_km_weights_for_stft(half_win=250, holes=[(-6.0, 7.0)], offsets=np.array([0.0, 100.0]), mode="km6")
        M = weights.freqs_sb.size
        # Construct adversarial cases: all zeros, negative-weight spike forcing S_bg_km < 0, and extreme values
        neg_idx = int(np.argmin(weights.alpha_km[0]))
        p_sb_neg = np.zeros((2, M), dtype=np.float64)
        p_sb_neg[:, neg_idx] = 100.0
        p_sb_nan = np.ones((2, M), dtype=np.float64)
        p_sb_nan[:, 0] = np.nan
        p_sb_inf = np.ones((2, M), dtype=np.float64)
        p_sb_inf[:, 1] = np.inf
        cases = (
            (np.array([1.0, 1.0]), p_sb_neg),
            (np.array([1.5, 5.0]), -np.ones((2, M))),
            (np.array([1e-12, 1.0]), np.full((2, M), 1e-35)),
            (np.array([1.0, 2.0]), p_sb_nan),
            (np.array([1.0, 2.0]), p_sb_inf),
        )
        for p0, psb in cases:
            ic = compute_km_incoh_contrast(p0, psb, weights, floor_frac=0.05, n_eff=50.0)
            self.assertTrue(bool(np.all(np.isfinite(ic.km_log_ratio))))
            self.assertTrue(bool(np.all(np.isfinite(ic.nonnegative_log_ratio))))
            self.assertTrue(bool(np.all(ic.s_bg_km_safe > 0.0)))
            self.assertTrue(bool(np.all(ic.bg_floor_triggered)))
            self.assertFalse(bool(np.any(ic.p0_invalid_triggered)))
            self.assertTrue(bool(np.all(np.isfinite(ic.jensen_log_bias_est))))

        # Homopolymer AAAA... has ~1e-33 roundoff power -> triggers bg floor guard and stays finite!
        out = stft_km_incoh_profile(["A" * 501], half_win=250, offsets=np.array([0.0, 100.0]), mode="km8")
        ic_h = out["incoh"]
        self.assertTrue(bool(np.all(np.isfinite(ic_h.km_log_ratio))))
        self.assertTrue(bool(np.all(ic_h.bg_floor_triggered)))

    def test_invalid_p0_nan_inf_nonpositive_returns_nan_and_flag(self) -> None:
        # Steer 225: NaN / +-inf / <=0 p0_norm must return NaN + p0_invalid_triggered=True, never -69.08!
        w6 = solve_km_weights_for_stft(half_win=250, holes=[(-6.0, 7.0)], offsets=np.zeros(6), mode="km6")
        M = w6.freqs_sb.size
        p0_mix = np.array([np.nan, np.inf, -np.inf, 0.0, -2.5, 1.8], dtype=np.float64)
        psb = np.ones((6, M), dtype=np.float64)
        ic = compute_km_incoh_contrast(p0_mix, psb, w6, floor_frac=0.05, n_eff=100.0)
        self.assertTrue(bool(np.all(np.isnan(ic.km_log_ratio[:5]))))
        self.assertTrue(bool(np.all(np.isnan(ic.nonnegative_log_ratio[:5]))))
        self.assertTrue(bool(np.all(np.isnan(ic.km_linear[:5]))))
        self.assertTrue(bool(np.all(np.isnan(ic.km_linear_norm[:5]))))
        self.assertTrue(bool(np.all(np.isnan(ic.nonnegative_linear[:5]))))
        self.assertTrue(bool(np.all(ic.p0_invalid_triggered[:5])))
        # Finite positive entry (index 5) remains completely unaffected!
        self.assertTrue(np.isfinite(ic.km_log_ratio[5]))
        self.assertTrue(np.isfinite(ic.km_linear[5]))
        self.assertFalse(bool(ic.p0_invalid_triggered[5]))
        self.assertFalse(bool(ic.bg_floor_triggered[5]))

        # Paired contrast propagates NaN and p0_invalid_triggered when either event or twin p0 is invalid
        p0_valid = np.full(6, 1.2, dtype=np.float64)
        for ev_p0, tw_p0 in ((p0_mix, p0_valid), (p0_valid, p0_mix)):
            pr = compute_paired_km_log_ratio(ev_p0, psb, tw_p0, psb, w6, floor_frac=0.05, n_eff=100.0)
            self.assertTrue(bool(np.all(np.isnan(pr["q_km_log"][:5]))))
            self.assertTrue(bool(np.all(np.isnan(pr["q_nonneg_log"][:5]))))
            self.assertTrue(bool(np.all(np.isnan(pr["delta_km_linear_norm"][:5]))))
            self.assertTrue(bool(np.all(np.isnan(pr["delta_km_linear"][:5]))))
            self.assertTrue(bool(np.all(pr["p0_invalid_triggered"][:5])))
            self.assertTrue(np.isfinite(pr["q_km_log"][5]))
            self.assertFalse(bool(pr["p0_invalid_triggered"][5]))

    def test_linear_vs_nonnegative_and_jensen_log_bias_diagnostic(self) -> None:
        # Compare linear KM vs nonnegative contrast on strong 1/f^1.5 null & verify O(1/N) Jensen bias scaling
        rng = np.random.default_rng(909)
        tau = np.arange(-39.5, 40.0, 1.0)
        b_loc = np.arange(-40.0, 41.0, 1.0)
        runs = mask_to_hole_runs(holes_to_step_mask(b_loc, [(-6.0, 7.0)]))
        f_all = np.concatenate(([F0_TARGET], KM8_SIDEBANDS))
        gls = PrefixSumMultiHoleGLS(tau, f_all, taper="hann")
        P, _, _, _ = gls.build_projectors(runs)
        w8 = solve_km_sideband_weights(P, tau, KM8_SIDEBANDS, ridge=1e-8)

        col = _colored_noise(rng, 4000, tau.size, alpha=1.5)
        r = gls.solve_batch(col, runs)
        pn = (r.z.real ** 2 + r.z.imag ** 2) / r.v_gain[None, :]
        ic_large = compute_km_incoh_contrast(float(np.mean(pn[:, 0])), np.mean(pn[:, 1:], axis=0), w8, n_eff=4000.0)
        ic_small = compute_km_incoh_contrast(float(np.mean(pn[:40, 0])), np.mean(pn[:40, 1:], axis=0), w8, n_eff=40.0)
        # Signed curvature-cancelling KM has strictly smaller colored-noise bias than nonnegative weights
        self.assertLess(abs(float(ic_large.km_linear_norm)), abs(float(ic_large.nonnegative_linear)))
        # Finite-N Jensen log-bias diagnostic scales inversely with N_eff
        self.assertGreater(abs(float(ic_small.jensen_log_bias_est)), 10.0 * abs(float(ic_large.jensen_log_bias_est)))


if __name__ == "__main__":
    unittest.main()
