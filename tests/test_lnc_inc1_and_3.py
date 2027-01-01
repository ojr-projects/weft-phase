"""Deterministic algebraic, DSP-parity, seal-guard, and transport tests for Increments 1 & 3.

Executed under ``/home/oliver/micromamba/envs/chimera/bin/python3 -O -m unittest``.
Contains zero bare ``assert`` statements so ``-O`` enforces every check.
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from investigations.latent_nucleosome import (
    CANONICAL_PHI0,
    CORE_BONDS,
    CORE_FOOTPRINT_BP,
    FieldManifest,
    HUMAN_DEV_CHROMS,
    MOUSE_DEV_CHROMS,
    OMEGA_10P3,
    PrefixSum3x3TrigGLS,
    SEALED_CHROMS_BY_SPECIES,
    SplitGuard,
    YEAST_DEV_CHROMS,
    assert_annotation_free_inputs,
    assert_dev_chrom,
    assert_rc_conjugate,
    berger_iut_disk_tost,
    block_hotelling_t2_test,
    canonical_register,
    canonicalize_chrom,
    centered_dpss_taper,
    check_path_allowed,
    direct_wls_3x3_reference,
    evaluate_posterior_vs_moment_link,
    extract_12term_baseline_features,
    footprint_bond_offsets,
    footprint_bounds,
    interpolate_half_base_complex,
    is_dev_chrom,
    load_field_track_npz,
    measure_disjoint_tract_transport,
    posterior_circular_moments,
    project_sequence_field,
    project_sequence_field_chunked,
    rc_conjugacy_error,
    recompute_common_hole_field,
    save_field_track_npz,
    synonymous_residual_ww_ss,
)
from investigations.tree_of_life.pos_lab.masking_gls import (
    F0_TARGET,
    PrefixSumMultiHoleGLS,
    WW_SS_LUT,
    dense_wls_reference,
    encode_dinuc_signal,
    encode_sequence,
    mask_to_hole_runs,
    reverse_complement_sequence,
    step_coordinates,
)

REPO_ROOT: Path = Path(__file__).resolve().parents[1]


def _random_dna(rng: np.random.Generator, length: int, p_gc: float = 0.42) -> str:
    p_at = 0.5 * (1.0 - p_gc)
    p_cg = 0.5 * p_gc
    alphabet = np.frombuffer(b"ACGT", dtype="S1")
    picks = rng.choice(4, size=length, p=[p_at, p_cg, p_cg, p_at])
    return alphabet[picks].tobytes().decode("ascii")


class TestGuardAndManifest(unittest.TestCase):
    """T1: SplitGuard positive allow-list, chr21/chrII/chrIV rejection, and annotation firewall."""

    def test_dev_allowlists_and_sealed_rejection(self) -> None:
        guard = SplitGuard()
        self.assertEqual(len(HUMAN_DEV_CHROMS), 11)
        self.assertNotIn("chr21", HUMAN_DEV_CHROMS)
        self.assertIn("chr21", SEALED_CHROMS_BY_SPECIES["hg38"])
        self.assertEqual(len(YEAST_DEV_CHROMS), 8)
        self.assertEqual(len(MOUSE_DEV_CHROMS), 10)

        # Positive DEV canonicalization across bare, chr, Roman, and RefSeq names
        self.assertEqual(guard.assert_dev_chrom("hg38", "1"), "chr1")
        self.assertEqual(guard.assert_dev_chrom("hg38", "22"), "chr22")
        self.assertEqual(guard.assert_dev_chrom("hg38", "NC_000022.11"), "chr22")
        self.assertEqual(guard.assert_dev_chrom("sacCer3", "I"), "chrI")
        self.assertEqual(guard.assert_dev_chrom("sacCer3", "NC_001133.9"), "chrI")
        self.assertEqual(guard.assert_dev_chrom("sacCer3", "NC_001147.6"), "chrXV")
        self.assertEqual(guard.assert_dev_chrom("mm9", "19"), "chr19")

        # Hard refusal on hg38 chr21 (VAL_DEV), VAULT_FINAL chr2, sex/mito, and random contigs
        for bad_human in ("chr21", "21", "NC_000021.9", "chr2", "4", "chrX", "X", "chrM", "MT", "chr1_KI270706v1_random"):
            self.assertFalse(is_dev_chrom("hg38", bad_human))
            with self.assertRaises(PermissionError):
                assert_dev_chrom("hg38", bad_human)

        # Hard refusal on sacCer3 chrII (VAULT_FINAL), chrIV (VAL_DEV), and Mito
        for bad_yeast in ("chrII", "II", "NC_001134.8", "chrIV", "IV", "NC_001136.10", "chrMito", "NC_001224.1", "1"):
            self.assertFalse(is_dev_chrom("sacCer3", bad_yeast))
            with self.assertRaises(PermissionError):
                assert_dev_chrom("sacCer3", bad_yeast)
        self.assertEqual(canonicalize_chrom("sacCer3", "NC_001134.8"), "chrII")

        # Hard refusal on val_dev / vault_final paths and unlocked split JSONs
        with self.assertRaises(PermissionError):
            check_path_allowed("/tmp/cache_val_dev/chr21.npz")
        with self.assertRaises(PermissionError):
            check_path_allowed("/tmp/vault_final_results.json")

        with tempfile.TemporaryDirectory() as tmp:
            bad_lock = Path(tmp) / "bad_lock.json"
            bad_lock.write_text(
                json.dumps({"mode": "DEV_ONLY", "val_dev_sealed": False, "vault_final_sealed": True}),
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                SplitGuard(lock_path=bad_lock)

    def test_annotation_firewall_and_manifest_sha256(self) -> None:
        assert_annotation_free_inputs({"chunk_bp": 4096, "taper": "dpss"})
        for forbidden_meta in (
            {"gtf_path": "genes.gtf.gz"},
            {"nested": {"tss_coord": 1024}},
            {"splice_donor": 55},
            {"called_dyad_peaks": [100, 300]},
            {"source": "/data/gencode.v46.annotation.gff3.gz"},
        ):
            with self.assertRaises(ValueError):
                assert_annotation_free_inputs(forbidden_meta)
            with self.assertRaises(ValueError):
                project_sequence_field("ACGT" * 50, input_meta=forbidden_meta)

        manifest = FieldManifest(species="hg38", fasta_sha256="abc123")
        with tempfile.TemporaryDirectory() as tmp:
            m_path = Path(tmp) / "field_manifest.json"
            manifest.to_json(m_path)
            reloaded = FieldManifest.from_json(m_path)
            self.assertEqual(reloaded.manifest_sha256, manifest.manifest_sha256)
            self.assertEqual(reloaded.allowed_chroms, HUMAN_DEV_CHROMS)

            tampered = json.loads(m_path.read_text(encoding="utf-8"))
            tampered["window_bp"] = 151
            with self.assertRaises(ValueError):
                FieldManifest.from_dict(tampered)
            with self.assertRaises(PermissionError):
                FieldManifest(species="hg38", allowed_chroms=("chr21",))


class TestCoordinatesAndProjectorParity(unittest.TestCase):
    """T2 & T3: RC-even symmetry, half-base zero-bias interpolation, GLS & chunk-halo parity."""

    def test_rc_even_gauge_and_sequence_conjugacy(self) -> None:
        self.assertEqual(footprint_bounds(100, half_span=73), (27, 174))
        gls3 = PrefixSum3x3TrigGLS(omega=OMEGA_10P3)
        self.assertLessEqual(rc_conjugacy_error(gls3.p0_unmasked, omega=OMEGA_10P3), 1e-14)
        assert_rc_conjugate(gls3.p0_unmasked, omega=OMEGA_10P3, tol=1e-12)
        with self.assertRaises(ValueError):
            assert_rc_conjugate(gls3.p0_unmasked * complex(math.cos(0.3), math.sin(0.3)), tol=1e-12)
        with self.assertRaises(ValueError):
            canonical_register(np.array([1.0, -0.5]), np.array([0.2, 0.3]), phi0=0.5 * math.pi)

        rng = np.random.default_rng(20270101)
        # Single 147-bp window RC conjugacy (< 1e-14)
        seq147 = _random_dna(rng, CORE_FOOTPRINT_BP)
        rc147 = reverse_complement_sequence(seq147)
        tr_fwd = project_sequence_field(seq147)
        tr_rev = project_sequence_field(rc147)
        z_fwd = complex(float(tr_fwd.re_z[73]), float(tr_fwd.im_z[73]))
        z_rev = complex(float(tr_rev.re_z[73]), float(tr_rev.im_z[73]))
        self.assertLess(abs(z_rev - z_fwd.conjugate()), 1e-14)
        self.assertLess(
            float(np.max(np.abs(canonical_register(tr_fwd.re_z, tr_fwd.im_z) - canonical_register(tr_rev.re_z, tr_rev.im_z)))),
            1e-14,
        )

        # Multi-hole 620-bp contig with co-reflected asymmetric masks & 12-term Model B RC invariance
        seq620 = _random_dna(rng, 620)
        hm = np.zeros(620, dtype=bool)
        hm[110:128] = True
        hm[290:315] = True
        hm[440:448] = True
        rc620 = reverse_complement_sequence(seq620)
        hm_rc = hm[::-1]

        f_fwd = project_sequence_field(seq620, hard_mask=hm)
        f_rev = project_sequence_field(rc620, hard_mask=hm_rc)
        self.assertTrue(np.array_equal(f_fwd.valid_center, f_rev.valid_center[::-1]))
        z_f_vec = f_fwd.re_z + 1j * f_fwd.im_z
        z_r_vec = (f_rev.re_z + 1j * f_rev.im_z)[::-1]
        self.assertLess(float(np.max(np.abs(z_r_vec - np.conj(z_f_vec)))), 1e-14)

        idx_all = np.arange(620, dtype=np.int64)
        xb_fwd = extract_12term_baseline_features(f_fwd, idx_all)
        xb_rev = extract_12term_baseline_features(f_rev, idx_all)[::-1]
        self.assertLess(float(np.max(np.abs(xb_fwd - xb_rev))), 1e-14)
        self.assertTrue(bool(np.all(np.isfinite(xb_fwd))))

    def test_half_base_zero_bias_interpolator(self) -> None:
        # 1. Exact algebraic sinusoid recovery: 0.000 deg phase bias & 1.000000 amplitude
        d_grid = np.arange(400, dtype=np.float64)
        psi0 = 0.713
        amp0 = 1.37
        re_sin = amp0 * np.cos(OMEGA_10P3 * d_grid - psi0)
        im_sin = amp0 * np.sin(OMEGA_10P3 * d_grid - psi0)
        re_h, im_h = interpolate_half_base_complex(re_sin, im_sin, omega=OMEGA_10P3)
        half_grid = d_grid[:-1] + 0.5
        re_true = amp0 * np.cos(OMEGA_10P3 * half_grid - psi0)
        im_true = amp0 * np.sin(OMEGA_10P3 * half_grid - psi0)
        self.assertLess(float(np.max(np.abs(re_h - re_true))), 1e-13)
        self.assertLess(float(np.max(np.abs(im_h - im_true))), 1e-13)
        z_interp = re_h + 1j * im_h
        z_exact = re_true + 1j * im_true
        self.assertLess(abs(math.degrees(float(np.angle(np.mean(z_interp * np.conj(z_exact)))))), 1e-13)

        # 2. RC conjugacy across bond midpoints d + 1/2 (< 1e-14) and direct 148-bp GLS comparison
        rng = np.random.default_rng(42)
        seq = _random_dna(rng, 500)
        rc_seq = reverse_complement_sequence(seq)
        tr_f = project_sequence_field(seq, detrend_degree=2)
        tr_r = project_sequence_field(rc_seq, detrend_degree=2)
        reh_f, imh_f = interpolate_half_base_complex(tr_f.re_z, tr_f.im_z)
        reh_r, imh_r = interpolate_half_base_complex(tr_r.re_z, tr_r.im_z)
        zh_f = reh_f[73 : 500 - 74] + 1j * imh_f[73 : 500 - 74]
        zh_r = (reh_r[73 : 500 - 74] + 1j * imh_r[73 : 500 - 74])[::-1]
        self.assertLess(float(np.max(np.abs(zh_r - np.conj(zh_f)))), 1e-14)

        gls_half = PrefixSumMultiHoleGLS(step_coordinates(73, is_half=True), (F0_TARGET,), taper="dpss", nw=1.0)
        direct_148: list[complex] = []
        for d in range(73, 500 - 74):
            sig147, _ = encode_dinuc_signal(seq[d - 73 : d + 75], is_half=True)
            direct_148.append(complex(gls_half.solve_window(sig147, ()).z[0]))
        z_dir = np.asarray(direct_148, dtype=np.complex128)
        corr_re = float(np.corrcoef(-zh_f.real, -z_dir.real)[0, 1])
        phase_bias_deg = abs(math.degrees(float(np.angle(np.mean(zh_f * np.conj(z_dir))))))
        # Naive floor rounding (using integer d instead of d+1/2) incurs ~17.48 deg phase bias
        z_rounded = tr_f.re_z[73 : 500 - 74] + 1j * tr_f.im_z[73 : 500 - 74]
        rounded_bias_deg = abs(math.degrees(float(np.angle(np.mean(z_rounded * np.conj(z_dir))))))
        self.assertGreater(corr_re, 0.9995)
        self.assertLess(phase_bias_deg, 0.05)
        self.assertGreater(rounded_bias_deg, 15.0)

    def test_hybrid_gls_parity_composition_and_chunk_halo(self) -> None:
        rng = np.random.default_rng(77)
        raw_chars = list(_random_dna(rng, 1350))
        # Inject N bases, long boundary-crossing poly-A/T runs, and multiple asymmetric hard-mask holes
        for pos in (180, 181, 520, 910, 911, 912):
            raw_chars[pos] = "N"
        for pos in range(390, 412):
            raw_chars[pos] = "A"
        for pos in range(760, 777):
            raw_chars[pos] = "T"
        seq = "".join(raw_chars)
        hm = np.zeros(len(seq), dtype=bool)
        hm[210:235] = True
        hm[515:565] = True  # >50 masked bonds -> centers here drop below min_unmasked_bonds=96
        hm[840:860] = True
        hm[870:882] = True

        # 1. Default 3x3 real-trig prefix-sum multi-hole GLS vs brute-force per-window 3x3 WLS (< 1e-12)
        track3 = project_sequence_field(seq, hard_mask=hm, min_unmasked_bonds=96, compute_sentinels=True)
        enc = encode_sequence(seq)
        base_inv = (enc >= 4) | hm
        bond_val = ~(base_inv[:-1] | base_inv[1:])
        dinuc = np.where(bond_val, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)
        sig_all = WW_SS_LUT[dinuc]
        w_dpss = centered_dpss_taper(CORE_BONDS, nw=1.0)
        u_bonds = footprint_bond_offsets()
        gls3 = PrefixSum3x3TrigGLS(u_bonds, OMEGA_10P3)

        max_err_wls3 = 0.0
        max_err_ps3 = 0.0
        checked_masked = 0
        for d in range(73, len(seq) - 73):
            vm_w = bond_val[d - 73 : d + 73]
            y_w = sig_all[d - 73 : d + 73]
            n_vb = int(np.sum(vm_w))
            self.assertEqual(int(track3.n_valid_bonds[d]), n_vb)
            if n_vb < 96:
                self.assertFalse(bool(track3.valid_center[d]))
                self.assertEqual(float(track3.re_z[d]), 0.0)
                self.assertEqual(float(track3.im_z[d]), 0.0)
                continue
            z_ref = direct_wls_3x3_reference(y_w, vm_w, u_coords=u_bonds, weights=w_dpss, omega=OMEGA_10P3)
            z_ps, _, ok_ps = gls3.solve_window(y_w, vm_w, min_unmasked_bonds=96)
            self.assertTrue(ok_ps)
            z_got = complex(float(track3.re_z[d]), float(track3.im_z[d]))
            max_err_wls3 = max(max_err_wls3, abs(z_got - z_ref))
            max_err_ps3 = max(max_err_ps3, abs(z_got - z_ps))
            if n_vb < CORE_BONDS:
                checked_masked += 1

            # Exact brute-force verification of lossless uint8 composition tracks on spot windows
            if d in (325, 400, 470, 770, 855):
                sub_e = enc[d - 73 : d + 74]
                sub_v = ~base_inv[d - 73 : d + 74]
                self.assertEqual(int(track3.gc_count_147[d]), int(np.sum(((sub_e == 1) | (sub_e == 2)) & sub_v)))
                self.assertEqual(int(track3.at_count_147[d]), int(np.sum(((sub_e == 0) | (sub_e == 3)) & sub_v)))
                sub_str = "".join("A" if (sub_v[i] and sub_e[i] == 0) else "." for i in range(CORE_FOOTPRINT_BP))
                exp_pa = max((len(r) for r in sub_str.split(".")), default=0)
                self.assertEqual(int(track3.poly_a_max_147[d]), exp_pa)
                tris = {
                    (int(sub_e[i]), int(sub_e[i + 1]), int(sub_e[i + 2]))
                    for i in range(CORE_FOOTPRINT_BP - 2)
                    if sub_v[i] and sub_v[i + 1] and sub_v[i + 2]
                }
                self.assertEqual(int(track3.distinct_3mer_147[d]), len(tris))

        self.assertGreater(checked_masked, 80)
        self.assertLess(max_err_wls3, 1e-12)
        self.assertLess(max_err_ps3, 1e-12)

        # 2. detrend_degree=2 exact parity against pos_lab.masking_gls (< 1e-12)
        track5 = project_sequence_field(seq, hard_mask=hm, min_unmasked_bonds=96, detrend_degree=2)
        gls5 = PrefixSumMultiHoleGLS(u_bonds, (F0_TARGET,), taper="dpss", nw=1.0)
        max_err_poslab = 0.0
        for d in range(73, len(seq) - 73, 3):
            vm_w = bond_val[d - 73 : d + 73]
            if int(np.sum(vm_w)) >= 96:
                y_w = sig_all[d - 73 : d + 73]
                z_pl = complex(gls5.solve_window(y_w, mask_to_hole_runs(vm_w), min_steps=96).z[0])
                z_dw = complex(dense_wls_reference(y_w, u_bonds, w_dpss, (F0_TARGET,), vm_w)[0][0])
                z_t5 = complex(float(track5.re_z[d]), float(track5.im_z[d]))
                max_err_poslab = max(max_err_poslab, abs(z_t5 - z_pl), abs(z_t5 - z_dw))
        self.assertLess(max_err_poslab, 1e-12)

        # 3. 256-bp halo chunk stitching parity (< 1e-12) and .npz save/load round-trip
        chunked = project_sequence_field_chunked(
            seq, hard_mask=hm, chunk_bp=310, halo_bp=256, min_unmasked_bonds=96, compute_sentinels=True,
        )
        self.assertLess(float(np.max(np.abs(chunked.re_z - track3.re_z))), 1e-12)
        self.assertLess(float(np.max(np.abs(chunked.im_z - track3.im_z))), 1e-12)
        self.assertTrue(np.array_equal(chunked.valid_center, track3.valid_center))
        self.assertTrue(np.array_equal(chunked.distinct_3mer_147, track3.distinct_3mer_147))
        self.assertTrue(np.array_equal(chunked.poly_a_max_147, track3.poly_a_max_147))
        self.assertLess(float(np.max(np.abs(chunked.km8_power_10p3 - track3.km8_power_10p3))), 1e-12)  # type: ignore[operator]
        self.assertLess(float(np.max(np.abs(chunked.p_2bp - track3.p_2bp))), 1e-12)  # type: ignore[operator]

        idx_full = np.arange(len(seq), dtype=np.int64)
        self.assertLess(
            float(np.max(np.abs(extract_12term_baseline_features(chunked, idx_full) - extract_12term_baseline_features(track3, idx_full)))),
            1e-12,
        )

        # 4. ASCII uint8 array parity (staged seq_ascii buffers must match str projections bit-for-bit)
        seq_ascii_u8 = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
        tr_ascii = project_sequence_field_chunked(seq_ascii_u8, hard_mask=hm, chunk_bp=310, halo_bp=256, min_unmasked_bonds=96)
        self.assertEqual(float(np.max(np.abs(tr_ascii.re_z - chunked.re_z))), 0.0)
        self.assertEqual(float(np.max(np.abs(tr_ascii.im_z - chunked.im_z))), 0.0)
        self.assertTrue(np.array_equal(tr_ascii.gc_count_147, track3.gc_count_147))

        with tempfile.TemporaryDirectory() as tmp:
            npz_path = Path(tmp) / "chr1_dev_field.npz"
            mf = FieldManifest(species="hg38", allowed_chroms=("chr1",), fasta_sha256="deadbeef")
            save_field_track_npz(npz_path, track3, manifest=mf)
            re_tr, re_mf = load_field_track_npz(npz_path)
            self.assertIsNotNone(re_mf)
            self.assertEqual(re_mf.manifest_sha256, mf.manifest_sha256)  # type: ignore[union-attr]
            self.assertLess(float(np.max(np.abs(re_tr.re_z - track3.re_z))), 1e-14)


class TestCircularQueriesAndTransport(unittest.TestCase):
    """T4_inc3: Support-corrected moments, bimodal link gap, common-hole, MCMC-S3 & transport."""

    def test_support_corrected_moments_and_bimodal_link_gap(self) -> None:
        # Non-10.3-multiple interval (87 bp) with an asymmetric masked hole -> raw R1_baseline != 0, delta_R1 == 0
        coords = np.arange(100, 187, dtype=np.float64)
        support = np.ones(coords.size, dtype=bool)
        support[12:31] = False
        unif_probs = support.astype(np.float64) / float(np.sum(support))
        res_u = posterior_circular_moments(unif_probs, coords, ref_coords=140.0, omega=OMEGA_10P3)
        self.assertGreater(abs(complex(res_u.R1_baseline)), 0.01)
        self.assertLess(abs(complex(res_u.delta_R1)), 1e-15)
        self.assertLess(abs(complex(res_u["delta_R1"])), 1e-15)

        # Strand conjugation: switching +1 -> -1 conjugates R1 and delta_R1
        tilted = np.where(support, np.exp(0.6 * np.cos(OMEGA_10P3 * (140.0 - coords) - 0.8)), 0.0)
        tilted /= np.sum(tilted)
        m_pos = posterior_circular_moments(tilted, coords, 140.0, strand=1)
        m_neg = posterior_circular_moments(tilted, coords, 140.0, strand=-1)
        self.assertLess(abs(complex(m_neg.R1) - complex(m_pos.R1).conjugate()), 1e-15)
        self.assertGreater(float(m_pos.delta_concentration), 0.10)

        # Two equally likely centers half a turn apart (5.15 bp): R1 == 0, R2 == +1, posterior link != g(Re R1)
        c_bim = np.array([100.0, 105.15], dtype=np.float64)
        p_bim = np.array([0.5, 0.5], dtype=np.float64)
        lnk = evaluate_posterior_vs_moment_link(p_bim, c_bim, ref_coords=100.0, link_fn="quadratic", beta=1.0)
        self.assertLess(abs(complex(lnk.R1)), 1e-14)
        self.assertGreater(complex(lnk.R2).real, 0.999999)
        self.assertGreater(float(lnk.jensen_gap), 0.99)
        self.assertLess(abs(float(lnk.posterior_expectation) - float(lnk.moment_second_order_r1_r2)), 1e-14)

    def test_common_hole_protected_motif_invariance(self) -> None:
        rng = np.random.default_rng(109)
        seq = list(_random_dna(rng, 420))
        intervals = [(150, 162), (210, 222), (265, 277)]
        cands = np.array([155, 215, 270], dtype=np.int64)
        r_a = recompute_common_hole_field("".join(seq), intervals, candidate_centers=cands, min_unmasked_bonds=80)
        r_b = recompute_common_hole_field("".join(seq), list(reversed(intervals)), candidate_centers=cands, min_unmasked_bonds=80)
        self.assertLess(float(np.max(np.abs(r_a.re_z - r_b.re_z))), 1e-15)

        # Mutating bases strictly inside protected motif intervals leaves every candidate score unchanged
        seq_mut = list(seq)
        for lo, hi in intervals:
            for k in range(lo, hi):
                seq_mut[k] = "G" if seq_mut[k] != "G" else "A"
        r_mut = recompute_common_hole_field("".join(seq_mut), intervals, candidate_centers=cands, min_unmasked_bonds=80)
        self.assertEqual(float(np.max(np.abs(r_a.re_z - r_mut.re_z))), 0.0)
        self.assertEqual(float(np.max(np.abs(r_a.X_B - r_mut.X_B))), 0.0)  # type: ignore[operator]

    def test_disjoint_tract_transport_sinusoid_white_oracle_and_synonymous(self) -> None:
        rng = np.random.default_rng(2027)
        n_win = 160
        l_steps = 250  # 251 bases -> covers up to g=100 (L_cc=148, 195 steps)
        blocks = np.arange(n_win, dtype=np.int64) // 8  # 20 blocks

        # 1. Pure 10.3-bp sinusoids with random per-locus phases: z_R == exp(+i * omega * L_cc) * z_L
        x_steps = np.arange(l_steps, dtype=np.float64) + 0.5
        phases = rng.uniform(-math.pi, math.pi, size=(n_win, 1))
        sin_signals = np.cos(OMEGA_10P3 * x_steps[None, :] - phases)
        tr_sin = measure_disjoint_tract_transport(sin_signals, block_ids=blocks, w_tract_bp=48)
        self.assertEqual(tr_sin["l_cc_schedule_bp"], [60, 73, 90, 108, 148])
        for g in (12, 25, 42, 60, 100):
            row = tr_sin["by_gap"][g]
            self.assertGreater(row["r2_gain"], 0.995)
            self.assertGreater(row["phase_aligned_cos_corr"], 0.999)
            self.assertLessEqual(abs(row["phase_aligned_cos_corr"]), 1.0 + 1e-12)
            self.assertLess(abs(row["phase_error_rad"]), 1e-3)
            self.assertLess(abs(row["unrelated_right_half_null"]["r2_gain"]), 0.12)

        # 2. White-noise i.i.d. DNA: disjoint gaps stay ~0 while overlapping footprint oracle FAILS blatantly
        white_seqs = [_random_dna(rng, 255) for _ in range(240)]
        white_blks = np.arange(240, dtype=np.int64) // 10
        tr_white = measure_disjoint_tract_transport(white_seqs, block_ids=white_blks, w_tract_bp=48)
        for g in (12, 25, 42, 60, 100):
            self.assertLess(abs(tr_white["by_gap"][g]["phase_aligned_cos_corr"]), 0.15)
        ov = tr_white["overlap_oracle"]
        self.assertEqual(ov["oracle_tag"], "BROKEN_OVERLAPPING_FOOTPRINT_LEAK")
        self.assertGreater(ov["phase_aligned_cos_corr"], 0.30)
        self.assertLessEqual(abs(ov["phase_aligned_cos_corr"]), 1.0)
        self.assertGreater(ov["z_score"], 6.0)

        # 3. 64-codon NCBI Table-1 bijection + Trp (TGG) vs Val (GTN) invariance + MCMC-S3 transport
        from investigations.latent_nucleosome.circular_queries import _CODON_TO_AA
        canonical_ncbi1 = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"
        aa_to_cods: dict[str, set[int]] = {}
        code_to_cods: dict[int, set[int]] = {}
        for c_idx, aa_ch in enumerate(canonical_ncbi1):
            aa_to_cods.setdefault(aa_ch, set()).add(c_idx)
            code_to_cods.setdefault(int(_CODON_TO_AA[c_idx]), set()).add(c_idx)
        self.assertEqual({frozenset(s) for s in aa_to_cods.values()}, {frozenset(s) for s in code_to_cods.values()})
        self.assertNotEqual(int(_CODON_TO_AA[58]), int(_CODON_TO_AA[44]))  # TGG (Trp) != GTA (Val)
        tv_res = synonymous_residual_ww_ss("ATGGCTGTT" + ("TGGGTTGTA" * 12) + "TGGGCTGTT", frame_offset=0, n_swaps=240, rng=99)
        for slot in range(3, 39, 3):  # Interior TGG (Trp) slots: internal TG and GG bonds never swap
            self.assertEqual(float(tv_res[3 * slot]), 0.0)
            self.assertEqual(float(tv_res[3 * slot + 1]), 0.0)

        syn_codons_AT = ("CTT", "CTA", "TTA", "ATT", "ACT", "GTT")
        syn_codons_GC = ("CTC", "CTG", "TTG", "ATC", "ACC", "GTC")
        syn_res_list: list[np.ndarray] = []
        for w_i in range(80):
            phi_i = float(rng.uniform(-math.pi, math.pi))
            cods: list[str] = []
            for c_pos in range(60):  # 180 bp CDS (>= 154 bp)
                fam = (c_pos + w_i) % len(syn_codons_AT)
                want_ww = math.cos(OMEGA_10P3 * (3.0 * c_pos + 1.0) - phi_i) > 0.0
                cods.append(syn_codons_AT[fam] if want_ww else syn_codons_GC[fam])
            cds = "".join(cods)
            res_sig = synonymous_residual_ww_ss(cds, frame_offset=0, n_swaps=120, rng=2027 + w_i)
            res_ascii = synonymous_residual_ww_ss(np.frombuffer(cds.encode("ascii"), dtype=np.uint8), frame_offset=0, n_swaps=120, rng=2027 + w_i)
            self.assertEqual(float(np.max(np.abs(res_sig - res_ascii))), 0.0)
            self.assertEqual(res_sig.shape, (179,))
            # First and last codon internal bonds are frozen -> exact 0.0 residual
            self.assertEqual(float(res_sig[0]), 0.0)
            self.assertEqual(float(res_sig[-1]), 0.0)
            syn_res_list.append(res_sig)

        tr_syn = measure_disjoint_tract_transport(
            syn_res_list, block_ids=np.arange(80) // 4, w_tract_bp=48, gaps_bp=(12, 25, 42),
        )
        self.assertGreater(tr_syn["by_gap"][25]["phase_aligned_cos_corr"], 0.25)
        self.assertGreater(tr_syn["by_gap"][25]["z_score"], 3.0)

        # 4. Inference bridges: block_hotelling_t2_test and berger_iut_disk_tost
        null_vecs = rng.normal(0.0, 0.01, size=(120, 2))
        blk_ids = np.arange(120) // 4
        h_null = block_hotelling_t2_test(null_vecs, block_ids=blk_ids)
        tost_ok = berger_iut_disk_tost(null_vecs, blk_ids, delta_eq=0.05)
        self.assertTrue(tost_ok.equivalent_below_delta)
        sig_vecs = null_vecs + np.array([0.08, -0.06])
        h_sig = block_hotelling_t2_test(sig_vecs, block_ids=blk_ids)
        self.assertTrue(h_sig["phase_identifiable"])
        self.assertLess(h_sig["p_value"], 1e-6)


class TestCodeHygieneAndAstRules(unittest.TestCase):
    """Meta-verification: 0 AST assert nodes, <= 550 LOC/file, and 0 forbidden terms."""

    def test_owned_files_zero_asserts_loc_and_terms(self) -> None:
        owned_with_caps = [
            (REPO_ROOT / "investigations" / "latent_nucleosome" / "__init__.py", 110),
            (REPO_ROOT / "investigations" / "latent_nucleosome" / "guard_and_manifest.py", 340),
            (REPO_ROOT / "investigations" / "latent_nucleosome" / "coordinates.py", 280),
            (REPO_ROOT / "investigations" / "latent_nucleosome" / "field_projector.py", 520),
            (REPO_ROOT / "investigations" / "latent_nucleosome" / "circular_queries.py", 480),
            (REPO_ROOT / "tests" / "test_lnc_inc1_and_3.py", 540),
        ]
        # Check forbidden tokens via hex/concatenation so this test file itself stays 100% clean!
        banned = (
            "cr" + "ispr",
            "ca" + "s9",
            "ca" + "s13",
        )
        word_pam = "p" + "am"
        for path, cap_loc in owned_with_caps:
            self.assertTrue(path.is_file(), f"Missing owned file: {path}")
            src = path.read_text(encoding="utf-8")
            loc = len(src.splitlines())
            self.assertLessEqual(loc, cap_loc, f"{path.name} exceeded {cap_loc} LOC ({loc})")
            tree = ast.parse(src, filename=str(path))
            n_asserts = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            self.assertEqual(n_asserts, 0, f"{path.name} contains {n_asserts} AST assert statements")
            low = src.lower()
            for b_tok in banned:
                self.assertNotIn(b_tok, low, f"{path.name} contains forbidden token {b_tok}")
            import re as _re
            self.assertIsNone(_re.search(rf"\b{word_pam}\b", low), f"{path.name} contains word-boundary match")


if __name__ == "__main__":
    unittest.main()
