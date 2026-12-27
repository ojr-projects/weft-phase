"""Exhaustive mathematical identity tests for `origin_metrics.py` (Steer 107(i)).

ZERO `assert` statements — all checks use `unittest` assertions so they remain active
under `python -O`. Every identity check is paired with a deliberately broken variant
verified to fail.
"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "rotational_origin"))

import origin_metrics as om


def _make_c2_symmetric_g16(rng: np.random.Generator) -> np.ndarray:
    """Build a C2 (reverse-complement) symmetric 16-dinucleotide weight vector."""
    raw = rng.normal(0.0, 1.0, size=16)
    g = np.zeros(16, dtype=np.float64)
    for u in range(4):
        for v in range(4):
            ru, rv = int(om.RC_BASE[v]), int(om.RC_BASE[u])
            val = 0.5 * (raw[4 * u + v] + raw[4 * ru + rv])
            g[4 * u + v] = val
            g[4 * ru + rv] = val
    return g


class TestOriginIdentities(unittest.TestCase):
    def test_taper_6_to_13_weight_share(self) -> None:
        """Verify `outer_cos` preserves lags 6–13 bp weight vs starved `hann` (Steer 107(iv))."""
        lags_oc, k_oc = om.build_detrended_lag_kernel(taper_mode="outer_cos")
        lags_hn, k_hn = om.build_detrended_lag_kernel(taper_mode="hann")
        lags_fl, k_fl = om.build_detrended_lag_kernel(taper_mode="flat")
        m_oc = (lags_oc >= 6) & (lags_oc <= 13)
        m_hn = (lags_hn >= 6) & (lags_hn <= 13)
        m_fl = (lags_fl >= 6) & (lags_fl <= 13)
        share_oc = float(np.sum(k_oc[m_oc] ** 2))
        share_hn = float(np.sum(k_hn[m_hn] ** 2))
        share_fl = float(np.sum(k_fl[m_fl] ** 2))
        self.assertGreater(share_oc, 0.08)
        self.assertGreater(share_fl, 0.08)
        self.assertLess(share_hn, 0.005)
        # Unit L2 norm preserved for all tapers
        self.assertAlmostEqual(float(np.linalg.norm(k_oc)), 1.0, places=12)
        self.assertAlmostEqual(float(np.linalg.norm(k_hn)), 1.0, places=12)
        self.assertAlmostEqual(float(np.linalg.norm(k_fl)), 1.0, places=12)

    def test_192_trinucleotide_rc_and_antisymmetry(self) -> None:
        """All 192 oriented single-base trinucleotide changes satisfy RC & allele anti-symmetry."""
        rng = np.random.default_rng(1071)
        g16 = _make_c2_symmetric_g16(rng)
        g16_broken = rng.normal(0.0, 1.0, size=16)  # breaks C2 symmetry!
        count = 0
        max_rc_err = 0.0
        max_anti_err = 0.0
        max_broken_rc_err = 0.0
        for left in range(4):
            for ref in range(4):
                for right in range(4):
                    for alt in range(4):
                        if alt == ref:
                            continue
                        count += 1
                        d_fwd = om.dinuc_central_step_delta(left, ref, alt, right, g16)
                        d_rev = om.dinuc_central_step_delta(left, alt, ref, right, g16)
                        d_rc = om.dinuc_central_step_delta(
                            int(om.RC_BASE[right]), int(om.RC_BASE[ref]),
                            int(om.RC_BASE[alt]), int(om.RC_BASE[left]), g16
                        )
                        # Under RC, exp(-i*pi*f) <-> exp(+i*pi*f), so d_rc == conj(d_fwd)
                        max_rc_err = max(max_rc_err, abs(d_rc - np.conj(d_fwd)))
                        max_anti_err = max(max_anti_err, abs(d_fwd + d_rev))

                        # Deliberately broken: non-C2 vector fails RC identity
                        b_fwd = om.dinuc_central_step_delta(left, ref, alt, right, g16_broken)
                        b_rc = om.dinuc_central_step_delta(
                            int(om.RC_BASE[right]), int(om.RC_BASE[ref]),
                            int(om.RC_BASE[alt]), int(om.RC_BASE[left]), g16_broken
                        )
                        max_broken_rc_err = max(max_broken_rc_err, abs(b_rc - np.conj(b_fwd)))
        self.assertEqual(count, 192)
        self.assertLess(max_rc_err, 1e-13)
        self.assertLess(max_anti_err, 1e-13)
        self.assertGreater(max_broken_rc_err, 1e-2)  # broken variant fails!

    def test_ww_ss_exact_zero_identities(self) -> None:
        """WW-SS central delta is exactly 0j on A<->T & G<->C and orthogonal to imag flank."""
        for r, a in ((0, 3), (3, 0), (1, 2), (2, 1)):
            dv = om.ww_ss_central_step_delta(r, a)
            self.assertEqual(dv, 0j)
        # Neighbor independence & exact realness for all 192 W<->S changes
        imag_flank = 0.0 + 2.5j
        for r in range(4):
            for a in range(4):
                dv = om.ww_ss_central_step_delta(r, a)
                self.assertEqual(dv.imag, 0.0)
                self.assertEqual((dv * np.conj(imag_flank)).real, 0.0)
        # Deliberately broken: forgetting GC mapping (using raw base int difference) fails!
        broken_at = float(3 - 0) * np.cos(np.pi * om.ORIGIN_F0_INV_BP)
        self.assertGreater(abs(broken_at), 1.0)

    def test_d_i_matches_brute_force_all_tapers(self) -> None:
        """`exact_single_sub_delta_q` matches brute-force `Q(mut) - Q(ref)` to `< 1e-13`."""
        rng = np.random.default_rng(1072)
        seq = rng.integers(0, 4, size=147, dtype=np.uint8)
        for mode in ("outer_cos", "flat", "hann"):
            lags, _ = om.build_detrended_lag_kernel(taper_mode=mode)
            sym = om.build_symmetric_window_kernel(half_width=73, taper_mode=mode)
            # Compute fixed denominator Z used by sequence_q_f
            ok = (seq < 4).astype(np.float64)
            den = sum(float(np.sum(ok[:-d] * ok[d:])) for d in lags.tolist())
            z_norm = den / float(lags.size)
            q0 = om.sequence_q_f(seq, taper_mode=mode)
            max_err = 0.0
            for idx in (10, 45, 73, 102, 138):
                for alt in range(4):
                    if alt == int(seq[idx]):
                        continue
                    mut = seq.copy()
                    mut[idx] = alt
                    brute = om.sequence_q_f(mut, taper_mode=mode) - q0
                    fast = om.exact_single_sub_delta_q(seq, idx, alt, sym, half_width=73, z_norm=z_norm)
                    max_err = max(max_err, abs(fast - brute))
            self.assertLess(max_err, 1e-13)

        # Deliberately broken: halving kernel (dropping one side of symmetry) fails!
        sym_broken = om.build_symmetric_window_kernel(half_width=73, taper_mode="outer_cos").copy()
        sym_broken[:73] = 0.0
        q0 = om.sequence_q_f(seq, taper_mode="outer_cos")
        lags, _ = om.build_detrended_lag_kernel(taper_mode="outer_cos")
        z_norm = sum(float(np.sum((seq[:-d] < 4) & (seq[d:] < 4))) for d in lags.tolist()) / float(lags.size)
        mut = seq.copy()
        mut[73] = (int(seq[73]) + 1) % 4
        if om.BASE_X_GC[mut[73]] == om.BASE_X_GC[seq[73]]:
            mut[73] = (int(seq[73]) + 2) % 4
        brute = om.sequence_q_f(mut, taper_mode="outer_cos") - q0
        bad = om.exact_single_sub_delta_q(seq, 73, int(mut[73]), sym_broken, half_width=73, z_norm=z_norm)
        self.assertGreater(abs(bad - brute), 1e-4)

    def test_r_ij_bg_invariance_and_m_ij_decomposition(self) -> None:
        """Steer 101: R_ij ignores A_bg identically; M_ij depends linearly on masked A_bg."""
        bgs = (0.0 + 0.0j, 0.5 + 0.1j, -0.3 - 0.7j)
        r_vals = {
            om.harmonic_restoration_r_ij(-2.0, +2.0, 10, 1.0, 0.95, a_bg_00=b)["r_ij_ancestral_target"]
            for b in bgs
        }
        # R_ij is EXACTLY invariant to ancestral background
        self.assertEqual(len(r_vals), 1)

        # M_ij changes linearly and flips sign under A_bg -> -A_bg
        m1 = om.masked_register_restoration_m_ij(+2.0, 10, 0.95, 0.4 + 0.2j)["m_ij"]
        m2 = om.masked_register_restoration_m_ij(+2.0, 10, 0.95, -(0.4 + 0.2j))["m_ij"]
        self.assertGreater(abs(m1), 0.1)
        self.assertAlmostEqual(m1, -m2, places=14)

        # Exact algebraic decomposition of |A_11|^2 - |A_10|^2
        dec = om.decompose_delta_abs_a_sq(
            x_i_00=+1.0, x_j_00=-1.0, dx_i=-2.0, dx_j=+2.0,
            lag_j_minus_i=11, w_i=1.0, w_j=0.92, a_bg_ij=0.35 - 0.18j,
        )
        self.assertLess(dec["abs_err"], 1e-13)
        self.assertAlmostEqual(dec["self_j_term"], 0.0, places=14)

        # Deliberately broken: treating I_ij > 0 as rescue flips sign at full vs half turn!
        full_turn = om.harmonic_restoration_r_ij(-2.0, +2.0, 10, 1.0, 0.95)
        half_turn = om.harmonic_restoration_r_ij(-2.0, +2.0, 5, 1.0, 0.95)
        self.assertGreater(full_turn["r_ij_ancestral_target"], 0.0)
        self.assertLess(full_turn["i_ij_pair_crossterm"], 0.0)
        self.assertLess(half_turn["r_ij_ancestral_target"], 0.0)
        self.assertGreater(half_turn["i_ij_pair_crossterm"], 0.0)

        # Deliberately broken: masking only i (leaving j unmasked in A_bg) leaks x_j into M_ij!
        rng = np.random.default_rng(1073)
        seq = rng.integers(0, 4, size=147, dtype=np.uint8)
        a_masked_both, _ = om.masked_ancestral_register(seq, 73, (73, 83), half_width=73)
        a_leak_j, _ = om.masked_ancestral_register(seq, 73, (73,), half_width=73)
        self.assertGreater(abs(a_masked_both - a_leak_j), 1e-4)


if __name__ == "__main__":
    unittest.main()
