"""Unit tests for Wave-2 counterfactual coding field decomposition and Arm W2-A models.

Zero bare ``assert`` statements (strict ``unittest.TestCase`` assertions, ``-O`` safe).
"""
from __future__ import annotations

import math
from pathlib import Path
import sys
import unittest

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.circular_queries import _CODON_BASES, _CODON_TO_AA
from investigations.latent_nucleosome.coordinates import CORE_FOOTPRINT_BP, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import project_sequence_field
from investigations.latent_nucleosome.wave2_staging_and_decomp import (
    decompose_chrom_coding_field,
    sample_synonymous_expectation_interval,
    select_nonoverlapping_intervals,
)


def _random_coding_dna(n_codons: int, rng: np.random.Generator) -> np.ndarray:
    valid_codons = np.flatnonzero(_CODON_TO_AA < 20)
    chosen = rng.choice(valid_codons, size=n_codons, replace=True)
    return _CODON_BASES[chosen].reshape(-1).astype(np.uint8)


def _enc_to_ascii(enc: np.ndarray) -> np.ndarray:
    lut = np.array([ord("A"), ord("C"), ord("G"), ord("T"), ord("N")], dtype=np.uint8)
    return lut[enc]


def _revcomp_enc(enc: np.ndarray) -> np.ndarray:
    return np.where(enc < 4, 3 - enc, 4).astype(np.uint8)[::-1]


def _translate_enc(enc: np.ndarray, frame: int = 0) -> np.ndarray:
    n_cod = (int(enc.size) - frame) // 3
    c = enc[frame : frame + 3 * n_cod].reshape(n_cod, 3)
    return _CODON_TO_AA[c[:, 0].astype(np.int16) * 16 + c[:, 1].astype(np.int16) * 4 + c[:, 2].astype(np.int16)]


class TestWave2SynonymousDecomposition(unittest.TestCase):
    """Exact linear identity, zero intronic leakage, AA invariance, calibration & oracle."""

    def test_exact_linear_decomposition_both_strands_and_ensembles(self) -> None:
        rng = np.random.default_rng(20270201)
        flank0 = rng.integers(0, 4, size=180, dtype=np.uint8)
        exon_plus = _random_coding_dna(70, rng)  # 210 bp (+ strand)
        intron_mid = rng.integers(0, 4, size=170, dtype=np.uint8)
        exon_minus_tx = _random_coding_dna(68, rng)  # 204 bp (- strand 5'->3')
        exon_minus_gen = _revcomp_enc(exon_minus_tx)
        flank1 = rng.integers(0, 4, size=180, dtype=np.uint8)

        seq_enc = np.concatenate([flank0, exon_plus, intron_mid, exon_minus_gen, flank1])
        seq_asc = _enc_to_ascii(seq_enc)
        hm = np.zeros(seq_enc.size, dtype=bool)
        hm[40:55] = True  # Add a hard-mask hole to exercise hybrid GLS path too
        s1, e1 = 180, 180 + exon_plus.size
        s2, e2 = e1 + intron_mid.size, e1 + intron_mid.size + exon_minus_gen.size
        ivs = [(s1, e1, 1, 0), (s2, e2, -1, 0)]

        ref_field = project_sequence_field(seq_asc, hard_mask=hm)
        for ens in ("C_AA", "C_S3"):
            dec = decompose_chrom_coding_field(
                seq_asc, hm, ivs, ensemble=ens, n_draws=40, burn_in_per_shift=16,
                thin_per_shift=3, seed=42, verify_aa=True,
            )
            self.assertLess(dec["max_linear_decomp_err"], 1e-12)
            self.assertTrue(dec["aa_all_preserved"])
            self.assertEqual(dec["n_intervals"], 2)
            self.assertEqual(dec["n_dead_intervals"], 0)
            self.assertGreater(dec["v_cond_coding"], 0.01)
            self.assertLess(dec["v_cond_coding"], 0.99)
            vc = dec["valid_center"]
            self.assertLess(float(np.max(np.abs(dec["re_obs"][vc] - ref_field.re_z[vc]))), 1e-12)
            self.assertLess(float(np.max(np.abs(dec["im_obs"][vc] - ref_field.im_z[vc]))), 1e-12)
            # Both + and - strand exons must produce non-zero Z_syn
            self.assertGreater(float(np.max(np.abs(dec["re_syn"][s1 + 20 : e1 - 20]))), 1e-4)
            self.assertGreater(float(np.max(np.abs(dec["re_syn"][s2 + 20 : e2 - 20]))), 1e-4)

    def test_zero_intronic_leakage_into_z_syn(self) -> None:
        rng = np.random.default_rng(20270202)
        flank_l = rng.integers(0, 4, size=200, dtype=np.uint8)
        exon_tx = _random_coding_dna(64, rng)
        exon_gen = _revcomp_enc(exon_tx)
        flank_r = rng.integers(0, 4, size=200, dtype=np.uint8)
        seq_a = np.concatenate([flank_l, exon_gen, flank_r])
        # Mutate flanking intronic bases heavily (keeping valid ACGT)
        seq_b = seq_a.copy()
        seq_b[:200] = (seq_b[:200] + 1) % 4
        seq_b[200 + exon_gen.size :] = (seq_b[200 + exon_gen.size :] + 2) % 4
        hm = np.zeros(seq_a.size, dtype=bool)
        ivs = [(200, 200 + exon_gen.size, -1, 0)]

        for ens in ("C_AA", "C_S3"):
            dec_a = decompose_chrom_coding_field(
                _enc_to_ascii(seq_a), hm, ivs, ensemble=ens, n_draws=40,
                burn_in_per_shift=16, thin_per_shift=3, seed=99,
            )
            dec_b = decompose_chrom_coding_field(
                _enc_to_ascii(seq_b), hm, ivs, ensemble=ens, n_draws=40,
                burn_in_per_shift=16, thin_per_shift=3, seed=99,
            )
            # Z_syn must be identically 0.0-sensitive to flanking intronic mutations!
            self.assertLess(float(np.max(np.abs(dec_a["re_syn"] - dec_b["re_syn"]))), 1e-13)
            self.assertLess(float(np.max(np.abs(dec_a["im_syn"] - dec_b["im_syn"]))), 1e-13)
            # While z_prot MUST change near the intron-exon flank
            self.assertGreater(float(np.max(np.abs(dec_a["re_prot"] - dec_b["re_prot"]))), 1e-3)

    def test_protein_translation_invariance_and_edge_freeze(self) -> None:
        rng = np.random.default_rng(20270203)
        cds = _random_coding_dna(60, rng)
        for ens in ("C_AA", "C_S3"):
            res = sample_synonymous_expectation_interval(
                _enc_to_ascii(cds), frame_offset=0, ensemble=ens, n_draws=40,
                burn_in_per_shift=16, thin_per_shift=3, rng=123, verify_aa=True,
            )
            self.assertTrue(res["aa_preserved"])
            self.assertFalse(res["is_dead"])
        # Under C_S3, the first 2 codons (bases 0..5 -> bonds 0..4) and last 2 codons must be frozen
        res_s3 = sample_synonymous_expectation_interval(
            _enc_to_ascii(cds), frame_offset=0, ensemble="C_S3", n_draws=40,
            burn_in_per_shift=16, thin_per_shift=3, rng=123, verify_aa=True,
        )
        self.assertLess(float(np.max(np.abs(res_s3["delta_syn"][:5]))), 1e-14)
        self.assertLess(float(np.max(np.abs(res_s3["delta_syn"][-5:]))), 1e-14)

    def test_pseudo_observed_synonymous_draw_calibration(self) -> None:
        rng = np.random.default_rng(20270204)
        for ens in ("C_AA", "C_S3"):
            re_means, im_means = [], []
            for rep in range(60):
                flank = rng.integers(0, 4, size=80, dtype=np.uint8)
                cds = _random_coding_dna(60, rng)
                seq_enc = np.concatenate([flank, cds, flank])
                dec = decompose_chrom_coding_field(
                    _enc_to_ascii(seq_enc), None, [(80, 80 + cds.size, 1, 0)],
                    ensemble=ens, n_draws=40, burn_in_per_shift=20, thin_per_shift=3,
                    seed=1000 + rep, include_null_draw=True,
                )
                mid = 80 + cds.size // 2
                re_means.append(float(dec["re_syn_null"][mid]))
                im_means.append(float(dec["im_syn_null"][mid]))
            se_re = float(np.std(re_means, ddof=1) / math.sqrt(len(re_means)))
            se_im = float(np.std(im_means, ddof=1) / math.sqrt(len(im_means)))
            self.assertLess(abs(float(np.mean(re_means))), 3.5 * max(se_re, 1e-6))
            self.assertLess(abs(float(np.mean(im_means))), 3.5 * max(se_im, 1e-6))

    def test_frame_broken_nucleotide_shuffle_oracle_fails(self) -> None:
        rng = np.random.default_rng(20270205)
        # Construct an exon with pure protein-encoded 10.3 bp periodicity:
        # alternate AT-rich amino acids (Lys/Asn/Ile/Phe) and GC-rich amino acids (Ala/Gly/Pro)
        aa_at = [0, 2, 12, 14, 61, 63]   # AAA, AAT, ATA, ATT, TTC, TTT (WW-rich)
        aa_gc = [36, 37, 38, 39, 20, 21, 22, 23, 40, 41, 42, 43]  # GCN, CCN, GGN (SS-rich)
        cods = []
        for idx in range(70):
            phase = math.cos(OMEGA_10P3 * (3.0 * idx))
            pool = aa_at if phase >= 0.0 else aa_gc
            cods.append(int(rng.choice(pool)))
        cds = _CODON_BASES[np.asarray(cods, dtype=np.int32)].reshape(-1).astype(np.uint8)
        flank = rng.integers(0, 4, size=100, dtype=np.uint8)
        seq_enc = np.concatenate([flank, cds, flank])
        ivs = [(100, 100 + cds.size, 1, 0)]
        dec_aa = decompose_chrom_coding_field(_enc_to_ascii(seq_enc), None, ivs, ensemble="C_AA", n_draws=60, seed=7)
        dec_brk = decompose_chrom_coding_field(_enc_to_ascii(seq_enc), None, ivs, ensemble="C_broken_nuc", n_draws=60, seed=7, verify_aa=True)
        # Frame-broken shuffle destroys protein translation and leaks protein WW-SS into Z_syn!
        self.assertFalse(dec_brk["aa_all_preserved"])
        self.assertLess(dec_aa["v_cond_coding"], 0.25)
        self.assertGreater(dec_brk["v_cond_coding"], 0.80)

    def test_select_nonoverlapping_intervals_strict_disjoint(self) -> None:
        starts = np.array([100, 150, 400, 410, 700], dtype=np.int64)
        ends = np.array([300, 350, 600, 550, 900], dtype=np.int64)
        prios = np.array([0.0, 1.0, 1.0, 0.0, 0.0], dtype=np.float64)
        keep = select_nonoverlapping_intervals(starts, ends, priorities=prios)
        self.assertEqual(keep.tolist(), [1, 2, 4])
        self.assertTrue(bool(np.all(ends[keep[:-1]] <= starts[keep[1:]])))

    def test_arm_a_two_field_jacobian_matches_finite_difference(self) -> None:
        from investigations.latent_nucleosome.run_wave2_arm_a_synonymous import (
            DecompTileBatch,
            _decomp_nll_grad_fisher,
        )
        rng = np.random.default_rng(20270206)
        n_t, t_bp, h_bp, p_b = 6, 64, 10, 4
        l_ext = t_bp + 2 * h_bp
        kern = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=t_bp, halo_bp=h_bp)
        batch = DecompTileBatch(
            chroms=["chr1"] * n_t,
            starts_bp=np.arange(n_t, dtype=np.int64) * 500 + 200,
            tile_bp=t_bp, halo_bp=h_bp,
            counts_y=rng.poisson(1.5, size=(n_t, t_bp)).astype(np.float64) + 0.1,
            X_B_ext=rng.normal(size=(n_t, l_ext, p_b)),
            re_prot_ext=rng.normal(scale=0.15, size=(n_t, l_ext)),
            im_prot_ext=rng.normal(scale=0.15, size=(n_t, l_ext)),
            re_syn_ext=rng.normal(scale=0.12, size=(n_t, l_ext)),
            im_syn_ext=rng.normal(scale=0.12, size=(n_t, l_ext)),
            exposure_ext=np.ones((n_t, l_ext), dtype=np.float64),
            block_ids=[f"chr1:{i}" for i in range(n_t)],
        )
        mean_b, sd_b = np.zeros(p_b), np.ones(p_b)
        eps = 1e-6
        for mk, extra in (("R_prot", 1), ("R_prot_syn_1df", 2), ("R_prot_syn_2df", 3)):
            th = rng.normal(scale=0.4, size=p_b + extra)
            nll0, grad, _ = _decomp_nll_grad_fisher(th, batch, mk, kern, mean_b, sd_b, 1e-3, False)
            num_g = np.zeros_like(th)
            for j in range(th.size):
                tp, tm = th.copy(), th.copy()
                tp[j] += eps
                tm[j] -= eps
                vp, _, _ = _decomp_nll_grad_fisher(tp, batch, mk, kern, mean_b, sd_b, 1e-3, False)
                vm, _, _ = _decomp_nll_grad_fisher(tm, batch, mk, kern, mean_b, sd_b, 1e-3, False)
                num_g[j] = (vp - vm) / (2.0 * eps)
            self.assertTrue(math.isfinite(nll0))
            self.assertLess(float(np.max(np.abs(grad - num_g))), 1e-5)

    def test_arm_a_s_b_fixed_matches_joint_gradient_and_dense_psf(self) -> None:
        from investigations.latent_nucleosome.run_wave2_arm_a_synonymous import (
            DecompTileBatch,
            _compute_s_b_fixed,
            _decomp_nll_grad_fisher,
            forward_decomp_tile_log_probs,
        )
        rng = np.random.default_rng(20270207)
        n_t, t_bp, h_bp, p_b = 5, 64, 16, 4
        l_ext = t_bp + 2 * h_bp
        for kern in (
            AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=t_bp, halo_bp=h_bp),
            AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=t_bp, halo_bp=h_bp),
        ):
            batch = DecompTileBatch(
                chroms=["chr1"] * n_t,
                starts_bp=np.arange(n_t, dtype=np.int64) * 500 + 200,
                tile_bp=t_bp, halo_bp=h_bp,
                counts_y=rng.poisson(2.0, size=(n_t, t_bp)).astype(np.float64) + 0.1,
                X_B_ext=rng.normal(size=(n_t, l_ext, p_b)),
                re_prot_ext=rng.normal(scale=0.15, size=(n_t, l_ext)),
                im_prot_ext=rng.normal(scale=0.15, size=(n_t, l_ext)),
                re_syn_ext=rng.normal(scale=0.12, size=(n_t, l_ext)),
                im_syn_ext=rng.normal(scale=0.12, size=(n_t, l_ext)),
                exposure_ext=np.ones((n_t, l_ext), dtype=np.float64),
                block_ids=[f"chr1:{i}" for i in range(n_t)],
            )
            mean_b, sd_b = rng.normal(scale=0.2, size=p_b), rng.uniform(0.5, 1.5, size=p_b)
            th_full = rng.normal(scale=0.3, size=p_b + 3)
            sbf = _compute_s_b_fixed(batch, th_full[:p_b], mean_b, sd_b)
            pr_full, ll_full, tot_full = forward_decomp_tile_log_probs(th_full, batch, "R_prot_syn_2df", kern, mean_b, sd_b)
            pr_fix, ll_fix, tot_fix = forward_decomp_tile_log_probs(th_full[p_b:], batch, "R_prot_syn_2df", kern, mean_b, sd_b, s_b_fixed=sbf)
            self.assertLess(float(np.max(np.abs(pr_full - pr_fix))), 1e-13)
            self.assertLess(float(np.max(np.abs(ll_full - ll_fix))), 1e-12)
            self.assertLess(abs(tot_full - tot_fix), 1e-12)
            _, g_full, f_full = _decomp_nll_grad_fisher(th_full, batch, "R_prot_syn_2df", kern, mean_b, sd_b, 0.0, True)
            _, g_fix, f_fix = _decomp_nll_grad_fisher(th_full[p_b:], batch, "R_prot_syn_2df", kern, mean_b, sd_b, 0.0, True, s_b_fixed=sbf)
            self.assertLess(float(np.max(np.abs(g_full[p_b:] - g_fix))), 1e-12)
            self.assertLess(float(np.max(np.abs(f_full[p_b:, p_b:] - f_fix))), 1e-11)

    def test_wave2_staging_receipt_and_dev_seal(self) -> None:
        import json
        from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_SET
        from investigations.latent_nucleosome.wave2_staging_and_decomp import CACHE_DIR, RESULTS_DIR
        rcpt_p = RESULTS_DIR / "wave2_staging_receipt.json"
        if not rcpt_p.is_file():
            self.skipTest("wave2_staging_receipt.json not yet generated")
        rcpt = json.loads(rcpt_p.read_text(encoding="utf-8"))
        self.assertEqual(rcpt["lock_receipt"]["mode"], "DEV_ONLY")
        self.assertTrue(rcpt["lock_receipt"]["val_dev_sealed"])
        self.assertTrue(rcpt["lock_receipt"]["vault_final_sealed"])
        self.assertEqual(rcpt["raw_bw_remaining"], [])
        self.assertLessEqual(float(rcpt["cache_total_mb"]), 8192.0)
        self.assertTrue(rcpt["gse296336_expression"]["chr21_excluded_val_dev"])
        self.assertTrue(rcpt["gse296340_mitotic_h4s47c"]["chr21_excluded_val_dev"])
        for rk in ("m_rep1", "m_rep2"):
            rm = rcpt["gse296340_mitotic_h4s47c"]["replicates"][rk]
            self.assertEqual(int(rm["raw_unshifted_symmetry_chr1"]["best_shift_bp"]), -1)
            self.assertEqual(int(rm["post_shiftm1_symmetry_chr1_chr22"]["best_shift_bp"]), 0)
            self.assertGreater(float(rm["post_shiftm1_symmetry_chr1_chr22"]["best_shift_corr"]), 0.95)
        with np.load(CACHE_DIR / "human_dev_gse296336_expr.npz", allow_pickle=False) as z:
            chroms = set(str(c) for c in np.unique(z["gene_chrom"]).tolist())
            self.assertTrue(chroms.issubset(HUMAN_DEV_SET))
            self.assertNotIn("chr21", chroms)


if __name__ == "__main__":
    unittest.main()
