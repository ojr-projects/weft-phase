"""Unit tests for Wave-3 WP1: additive WW-SS parity (§2.2), like-for-like C1 spectrum
parity (§2.5), analytical C_AA & intact-sequence parity (§2.3), and outcome-blind C2
risk-set invariance (§2.6). Zero bare ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

import ast, itertools, math, sys, unittest
from collections import defaultdict
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.circular_queries import _CODON_BASES, _CODON_TO_AA, _SHIFTS_MCMC_S3, recompute_common_hole_field
from investigations.latent_nucleosome.conditional_fit import TileBatch, fit_conditional_model, forward_tile_log_probs
from investigations.latent_nucleosome.coordinates import CORE_BONDS, CORE_HALF_SPAN_BP, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import PrefixSum3x3TrigGLS, _solve_single_freq_hybrid, project_sequence_field
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_SET
from investigations.latent_nucleosome.oracles_and_nulls import DEFAULT_91_PERIODS_BP
from investigations.latent_nucleosome.run_wave2_arm_a_synonymous import DecompTileBatch, forward_decomp_tile_log_probs
from investigations.latent_nucleosome.wave2_tightening_controls import (
    _ese_ess_frozen_codons, _run_s3_seq_chain, additive_ww_ss_signal, analytical_caa_ww_ss_expectation,
    build_outcome_blind_motif_bin_sets, compute_like_for_like_c1_spectrum, orthogonalize_16state_template,
)
from investigations.tree_of_life.pos_lab.masking_gls import RC_DINUC_PERM, TA_AT_LUT, WW_SS_LUT


def _enc_to_ascii(enc: np.ndarray) -> np.ndarray:
    return np.array([ord("A"), ord("C"), ord("G"), ord("T"), ord("N")], dtype=np.uint8)[np.minimum(enc, 4)]


class TestW2TighteningAndAdditive(unittest.TestCase):
    """Deterministic mathematical contracts for Wave-3 WP1 (§§2.2–2.6)."""

    def test_s22_exact_additive_ww_ss_parity_everywhere(self) -> None:
        # 1) All 16 dinucleotides
        ws = np.array([1.0, -1.0, -1.0, 1.0], dtype=np.float64)
        for d in range(16):
            self.assertLess(abs(float(WW_SS_LUT[d]) - 0.5 * (ws[d // 4] + ws[d % 4])), 1e-13)
        # 2) Multi-hole masked sequence: steps, PrefixSum3x3TrigGLS, project_sequence_field, forward_tile_log_probs
        rng = np.random.default_rng(20270301)
        enc = rng.integers(0, 4, size=1_800, dtype=np.uint8)
        enc[300:304] = 4  # N bases
        hm = np.zeros(enc.size, dtype=bool); hm[620:635] = True; hm[980:990] = True
        seq_asc = _enc_to_ascii(enc)
        bi = (enc >= 4) | hm; bv = ~(bi[:-1] | bi[1:])
        dinuc = np.where(bv, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)
        w_lut, w_add = WW_SS_LUT[dinuc], additive_ww_ss_signal(enc, bv)
        self.assertLess(float(np.max(np.abs(w_lut - w_add))), 1e-13)
        gls = PrefixSum3x3TrigGLS(omega=OMEGA_10P3)
        for c in (200, 610, 645, 975, 1200):
            zl, vgl, okl = gls.solve_window(w_lut[c - 73 : c + 73], bv[c - 73 : c + 73], min_unmasked_bonds=96)
            za, vga, oka = gls.solve_window(w_add[c - 73 : c + 73], bv[c - 73 : c + 73], min_unmasked_bonds=96)
            self.assertEqual(okl, oka)
            if okl:
                self.assertLess(abs(zl - za), 1e-13)
                self.assertLess(abs(vgl - vga), 1e-13)
        csv = np.concatenate(([0], np.cumsum(bv, dtype=np.int32))); nvw = csv[CORE_BONDS:] - csv[:-CORE_BONDS]
        re_a, im_a, vc_a, _ = _solve_single_freq_hybrid(w_add, bv, nvw, OMEGA_10P3, min_unmasked_bonds=96, detrend_degree=0, need_v_gain=False)
        fld = project_sequence_field(seq_asc, hard_mask=hm)
        self.assertTrue(bool(np.array_equal(vc_a, fld.valid_center)))
        self.assertLess(float(np.max(np.abs(re_a[vc_a] - fld.re_z[vc_a]))), 1e-13)
        self.assertLess(float(np.max(np.abs(im_a[vc_a] - fld.im_z[vc_a]))), 1e-13)
        # forward_tile_log_probs parity
        t_bp, h_bp = 128, 16; kern = AssayKernel.gaussian(sigma_bp=0.85, tile_bp=t_bp, halo_bp=h_bp)
        starts = np.array([200, 500, 820, 1150], dtype=np.int64)
        ek = starts[:, None] + np.arange(-h_bp, t_bp + h_bp)[None, :]
        cy = rng.poisson(2.0, size=(starts.size, t_bp)).astype(np.float64) + 0.2
        xb = rng.normal(size=(starts.size, t_bp + 2 * h_bp, 12))
        ex = fld.valid_center[ek].astype(np.float64)
        tb_l = TileBatch(chroms=["chr1"] * starts.size, starts_bp=starts, ends_bp=starts + t_bp, tile_bp=t_bp, halo_bp=h_bp, counts_y=cy, X_B_ext=xb, re_z_ext=fld.re_z[ek], im_z_ext=fld.im_z[ek], exposure_ext=ex, block_ids=[f"chr1:{i}" for i in range(starts.size)])
        tb_a = TileBatch(chroms=["chr1"] * starts.size, starts_bp=starts, ends_bp=starts + t_bp, tile_bp=t_bp, halo_bp=h_bp, counts_y=cy, X_B_ext=xb, re_z_ext=re_a[ek], im_z_ext=im_a[ek], exposure_ext=ex, block_ids=[f"chr1:{i}" for i in range(starts.size)])
        fit = fit_conditional_model(tb_l, kern, "R_pure", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
        pl, pa = forward_tile_log_probs(fit, tb_l, "R_pure", kern), forward_tile_log_probs(fit, tb_a, "R_pure", kern)
        self.assertLess(float(np.max(np.abs(pl.probs_y - pa.probs_y))), 1e-13)
        self.assertLess(float(np.max(np.abs(pl.tile_ll_nats - pa.tile_ll_nats))), 1e-13)

    def test_s22_pairwise_16state_orthogonality_and_rc_symmetry(self) -> None:
        # Non-uniform RC-symmetric training frequencies
        raw_f = np.array([12, 7, 9, 11, 8, 6, 3, 9, 10, 7, 6, 8, 11, 10, 8, 12], dtype=np.float64)
        o_ww = orthogonalize_16state_template(WW_SS_LUT[:16], raw_f, symmetrize_rc_freq=True)
        self.assertLess(o_ww["max_abs_residual"], 1e-13)
        self.assertLess(o_ww["training_orthogonality_max_err"], 1e-13)
        o_ta = orthogonalize_16state_template(TA_AT_LUT[:16], raw_f, symmetrize_rc_freq=True)
        self.assertGreater(o_ta["l2_norm"], 0.5)
        self.assertLess(o_ta["training_orthogonality_max_err"], 1e-13)
        self.assertLess(o_ta["rc_symmetry_max_err"], 1e-13)
        self.assertEqual(o_ta["design_rank"], 7)

    def test_s25_nonzero_sham_vector_requires_sham_subtraction_and_quadrature_parity(self) -> None:
        """Dedicated §2.5 test: demonstrably nonzero sham vector causes unsubtracted scan to FAIL."""
        rng = np.random.default_rng(20270305)
        u_grid = np.arange(15, 136, dtype=np.float64)
        n_ex = 120; e_10 = np.exp(1j * OMEGA_10P3 * u_grid)
        blks = np.asarray([f"chr1:{i // 4}" for i in range(n_ex)], dtype=object)
        # Construct demonstrably nonzero sham vector (|C_sham| ~ 0.22 at 10.3 bp) + smaller distinct net signal
        sham_mod = 1.0 + 0.45 * np.cos(OMEGA_10P3 * u_grid - 0.6)
        net_mod = 0.22 * np.cos(OMEGA_10P3 * u_grid + 1.1)
        w_obs = np.zeros((n_ex, u_grid.size), dtype=np.float64)
        v_obs = np.ones((n_ex, u_grid.size), dtype=np.float64)
        d_sham_mean = np.zeros((n_ex, u_grid.size), dtype=np.float64)
        fixed_c_net = np.zeros(n_ex, dtype=np.complex128)
        for i in range(n_ex):
            v_i = (rng.random(u_grid.size) > 0.08).astype(np.float64)
            v_obs[i] = v_i
            p_ex = np.maximum(0.05, sham_mod + net_mod + rng.normal(0.0, 0.02, size=u_grid.size)) * v_i
            w_obs[i] = p_ex * 100.0
            c_adj_i = complex(np.dot(w_obs[i], e_10) / np.sum(w_obs[i])) - complex(np.dot(v_i, e_10) / np.sum(v_i))
            sh_rows, sh_vecs = [], []
            for _ in range(5):
                sv = (rng.random(u_grid.size) > 0.08).astype(np.float64)
                sw = np.maximum(0.05, sham_mod + rng.normal(0.0, 0.02, size=u_grid.size)) * sv * 100.0
                sh_rows.append((sw / np.sum(sw)) - (sv / np.sum(sv)))
                sh_vecs.append(complex(np.dot(sw, e_10) / np.sum(sw)) - complex(np.dot(sv, e_10) / np.sum(sv)))
            d_sham_mean[i] = np.mean(sh_rows, axis=0)
            fixed_c_net[i] = c_adj_i - complex(np.mean(sh_vecs))
        res = compute_like_for_like_c1_spectrum(w_obs, v_obs, d_sham_mean, blks, u_grid, fixed_c_net_10p3=fixed_c_net, n_boot=40, junction_kind="5ss")
        # 1) Sham vector is demonstrably nonzero (> 0.15)
        self.assertGreater(res["target_10p3_sham"]["resultant_C"], 0.15)
        # 2) Fixed vs scan parity holds to < 1e-12 in BOTH real and imaginary quadratures
        par = res["fixed_vs_scan_quadrature_parity"]
        self.assertTrue(par["parity_pass_1e_12"])
        self.assertLess(par["fixed_vs_explicit_target_re_err"], 1e-12)
        self.assertLess(par["fixed_vs_explicit_target_im_err"], 1e-12)
        self.assertLess(par["grid_10p3_re_err"], 1e-12)
        self.assertLess(par["grid_10p3_im_err"], 1e-12)
        # 3) Missing sham subtraction (support-adjusted scan vs fixed sham-subtracted) MUST fail loudly (> 0.15)
        idx_10 = int(np.argmin(np.abs(DEFAULT_91_PERIODS_BP - 10.30)))
        adj_amp = res["period_scan_91"]["support_adjusted_resultant_by_period"][idx_10]
        net_amp = res["period_scan_91"]["sham_subtracted_resultant_by_period"][idx_10]
        adj_re = res["target_10p3_support_adjusted"]["mean_re"]
        net_re = res["target_10p3_net"]["mean_re"]
        self.assertGreater(math.hypot(adj_re - net_re, res["target_10p3_support_adjusted"]["mean_im"] - res["target_10p3_net"]["mean_im"]), 0.15)
        self.assertNotAlmostEqual(adj_amp, net_amp, places=2)
        # 4) Half-base u_bond = u_base + 0.5 rotation and 5'ss orientation conjugation check
        c_base = complex(res["target_10p3_net"]["mean_re"], res["target_10p3_net"]["mean_im"])
        c_bond = c_base * complex(math.cos(0.5 * OMEGA_10P3), math.sin(0.5 * OMEGA_10P3))
        self.assertLess(abs(math.atan2(c_bond.imag, c_bond.real) - res["target_10p3_net"]["phase_u_bond_inward_rad"]), 1e-12)
        self.assertLess(abs(math.atan2(-c_bond.imag, c_bond.real) - res["target_10p3_net"]["phase_u_bond_tx_rad"]), 1e-12)

    def test_s23_analytical_caa_matches_exhaustive_and_intact_equal_coef_parity(self) -> None:
        # Short coding sequence with multiple degenerate AAs (Leu, Arg, Ala, Gly) -> exact enumeration
        # Codons: CTA(28), CTG(30), CTT(31) [Leu], GCC(37), GCT(39) [Ala], GGA(40), GGT(43) [Gly]
        cod_seq = np.array([28, 37, 40, 30, 39, 43, 31], dtype=np.int16)
        enc = np.concatenate([[1], _CODON_BASES[cod_seq].reshape(-1), [2]]).astype(np.uint8)  # frame_offset=1
        mu_ana = analytical_caa_ww_ss_expectation(enc, frame_offset=1)
        by_aa: dict[int, list[int]] = defaultdict(list)
        for s, cv in enumerate(cod_seq.tolist()): by_aa[int(_CODON_TO_AA[cv])].append(s)
        act = [(sl, sorted(set(itertools.permutations([int(cod_seq[s]) for s in sl])))) for sl in by_aa.values() if len(sl) >= 2]
        acc, n_st, buf = np.zeros(enc.size - 1), 0, enc.copy()
        for combo in itertools.product(*(p for _, p in act)):
            for (sl, _), perm in zip(act, combo):
                for s, cv in zip(sl, perm): buf[1 + 3 * s : 4 + 3 * s] = _CODON_BASES[cv]
            acc += WW_SS_LUT[buf[:-1].astype(np.int16) * 4 + buf[1:].astype(np.int16)]; n_st += 1
        mu_exact = acc / float(n_st)
        self.assertGreater(n_st, 10)
        self.assertLess(float(np.max(np.abs(mu_ana - mu_exact))), 1e-14)
        # Equal-coefficient intact sequence (beta_constraint = beta_syn) == R_prot on z_obs
        rng = np.random.default_rng(20270306)
        n_t, t_bp, h_bp, p_b = 4, 64, 12, 4; l_ext = t_bp + 2 * h_bp
        kern = AssayKernel.gaussian(sigma_bp=0.9, tile_bp=t_bp, halo_bp=h_bp)
        rp, ip = rng.normal(scale=0.15, size=(n_t, l_ext)), rng.normal(scale=0.15, size=(n_t, l_ext))
        rs, is_ = rng.normal(scale=0.12, size=(n_t, l_ext)), rng.normal(scale=0.12, size=(n_t, l_ext))
        cy, xb, ex = rng.poisson(2.0, size=(n_t, t_bp)).astype(np.float64) + 0.1, rng.normal(size=(n_t, l_ext, p_b)), np.ones((n_t, l_ext))
        b_free = DecompTileBatch(chroms=["chr1"] * n_t, starts_bp=np.arange(n_t) * 500, tile_bp=t_bp, halo_bp=h_bp, counts_y=cy, X_B_ext=xb, re_prot_ext=rp, im_prot_ext=ip, re_syn_ext=rs, im_syn_ext=is_, exposure_ext=ex, block_ids=[f"chr1:{i}" for i in range(n_t)])
        b_int = DecompTileBatch(chroms=["chr1"] * n_t, starts_bp=np.arange(n_t) * 500, tile_bp=t_bp, halo_bp=h_bp, counts_y=cy, X_B_ext=xb, re_prot_ext=rp + rs, im_prot_ext=ip + is_, re_syn_ext=np.zeros_like(rs), im_syn_ext=np.zeros_like(is_), exposure_ext=ex, block_ids=[f"chr1:{i}" for i in range(n_t)])
        th_b = rng.normal(scale=0.2, size=p_b); beta_eq = 2.75
        p_eq, ll_eq, _ = forward_decomp_tile_log_probs(np.concatenate([th_b, [beta_eq, beta_eq]]), b_free, "R_prot_syn_1df", kern, np.zeros(p_b), np.ones(p_b))
        p_in, ll_in, _ = forward_decomp_tile_log_probs(np.concatenate([th_b, [beta_eq]]), b_int, "R_prot", kern, np.zeros(p_b), np.ones(p_b))
        self.assertLess(float(np.max(np.abs(p_eq - p_in))), 1e-13)
        self.assertLess(float(np.max(np.abs(ll_eq - ll_in))), 1e-13)
        # Known-ESE/ESS motif-position freeze test
        # Plant GAAGAA (GAA=32, GAA=32) at codons 4,5 inside a 40-codon CDS
        valid_c = np.flatnonzero(_CODON_TO_AA < 20)
        c40 = rng.choice(valid_c, size=40, replace=True)
        c40[4], c40[5], c40[15], c40[25] = 32, 32, 34, 34  # GAA (Glu) & GAG (Glu)
        enc40 = _CODON_BASES[c40].reshape(-1).astype(np.uint8)
        frz = _ese_ess_frozen_codons(enc40, 0)
        self.assertIn(4, frz); self.assertIn(5, frz)
        _, enc_out, _, _, _ = _run_s3_seq_chain(enc40, 0, 120, 10, 3, _SHIFTS_MCMC_S3[0], rng, frozen_codons=frz)
        self.assertTrue(bool(np.array_equal(enc_out[12:18], enc40[12:18])))

    def test_s26_outcome_blind_motif_bin_and_permutation_invariance(self) -> None:
        rng = np.random.default_rng(20270308)
        enc = rng.integers(0, 4, size=361, dtype=np.uint8)
        ws = _enc_to_ascii(enc); wh = np.zeros(ws.size, dtype=bool)
        # Place three canonical AG sites inside fixed bin [170, 195): first exonic base at 173, 180, 191
        for p in (173, 180, 191): ws[p - 2], ws[p - 1] = ord("A"), ord("G")
        # Regardless of which of (173, 180, 191) is passed as the annotated winner, bin enumeration MUST match!
        c1, w1 = build_outcome_blind_motif_bin_sets(ws, wh, 173, 173 - 170, "3ss")
        c2, w2 = build_outcome_blind_motif_bin_sets(ws, wh, 180, 180 - 170, "3ss")
        c3, w3 = build_outcome_blind_motif_bin_sets(ws, wh, 191, 191 - 170, "3ss")
        self.assertEqual(c1, c2); self.assertEqual(c2, c3)
        self.assertEqual(c1[w1], 173); self.assertEqual(c2[w2], 180); self.assertEqual(c3[w3], 191)
        # Permuting candidate order leaves protected union and common-hole projections identical up to permutation
        perm = list(reversed(c1))
        h1 = [(c - 4, c + 5) for c in c1]; h2 = [(c - 4, c + 5) for c in perm]
        f1 = recompute_common_hole_field(ws, h1, candidate_centers=np.asarray(c1), hard_mask=wh, min_unmasked_bonds=96)
        f2 = recompute_common_hole_field(ws, h2, candidate_centers=np.asarray(perm), hard_mask=wh, min_unmasked_bonds=96)
        self.assertTrue(bool(np.array_equal(f1.common_hard_mask, f2.common_hard_mask)))
        self.assertLess(float(np.max(np.abs(f1.re_z - f2.re_z[::-1]))), 1e-14)
        self.assertLess(float(np.max(np.abs(f1.im_z - f2.im_z[::-1]))), 1e-14)

    def test_code_hygiene_zero_asserts_no_forbidden_terms_and_dev_seal(self) -> None:
        self.assertNotIn("chr21", HUMAN_DEV_SET)
        for rel, cap in (
            ("investigations/latent_nucleosome/wave2_tightening_controls.py", 540),
            ("tests/test_lnc_w2_tightening_and_additive.py", 480),
            ("investigations/latent_nucleosome/plot_wave2_stipulation_s1.py", 540),
        ):
            p = REPO_ROOT / rel
            if not p.is_file(): continue
            txt = p.read_text(encoding="utf-8")
            tree = ast.parse(txt)
            self.assertEqual(sum(isinstance(n, ast.Assert) for n in ast.walk(tree)), 0, f"AST assert in {rel}")
            self.assertLessEqual(len(txt.splitlines()), cap, f"LOC exceeded in {rel}")
            low = txt.lower()
            for tok in ("cri" + "spr", "ca" + "s9", "ca" + "s13"):
                self.assertNotIn(tok, low, f"Forbidden term {tok} in {rel}")


if __name__ == "__main__":
    unittest.main()
