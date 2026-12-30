"""Comprehensive unit, numerical-parity, and CLI end-to-end tests for `weft_phase`.

Runs cleanly under either standard-library `python -m unittest discover -s tests -v`
or `pytest -q tests/test_weft_phase_cli.py` with zero external data downloads.
"""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from weft_phase import __version__
from weft_phase.analysis import (
    check_dyad_symmetry,
    run_demo,
    run_dyad_overlay,
    run_mapfree_scan,
)
from weft_phase.dsp import (
    ALL_FREQS,
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0,
    F0_IDX,
    N_ON,
    T_BASE_147,
    T_STEP_146,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compute_shl35_metric,
    dinuc16_gls_batch,
    encode_seqs,
    format_p_bound,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    s1_coeffs,
    wrap_deg,
)
from weft_phase.io import build_valid_window_masks, load_events, load_fasta

REPO_ROOT = Path(__file__).resolve().parents[1]


def _make_synthetic_genome(seed: int = 123, length: int = 360_000, n_spacing: int = 300):
    """Build a small synthetic chromosome with planted 10.3-bp WW-SS nucleosomes."""
    rng = np.random.default_rng(seed)
    bases = rng.integers(0, 4, size=length, dtype=np.uint8)
    dyads = np.arange(500, length - 500, n_spacing, dtype=np.int64)
    offs = np.arange(-73, 74, dtype=np.int64)
    p_at = 0.50 - 0.22 * np.cos(2.0 * np.pi * F0 * offs)
    for d0 in dyads.tolist():
        want_at = rng.random(147) < p_at
        at_p = rng.choice(np.array([0, 3], dtype=np.uint8), size=147)
        gc_p = rng.choice(np.array([1, 2], dtype=np.uint8), size=147)
        bases[d0 - 73 : d0 + 74] = np.where(want_at, at_p, gc_p)
    lut = np.array(["A", "C", "G", "T"])
    seq = "".join(lut[bases].tolist())
    seqs = {"chr1": seq}
    win_ok = build_valid_window_masks(seqs)

    def _sample(phase_deg: float, amp: float, per_dyad: int = 3) -> np.ndarray:
        w = 1.0 + amp * np.cos(2.0 * np.pi * F0 * offs - np.radians(phase_deg))
        w = w / w.sum()
        ev = []
        for d0 in dyads.tolist():
            ev.extend((d0 + rng.choice(offs, size=per_dyad, replace=False, p=w)).tolist())
        return np.asarray(ev, dtype=np.int64)

    ev_out = _sample(0.0, 0.45)
    ev_in = _sample(180.0, 0.45)
    ev_null = rng.integers(150, length - 150, size=2000, dtype=np.int64)
    return seqs, win_ok, {"chr1": dyads}, {"chr1": ev_out}, {"chr1": ev_in}, {"chr1": ev_null}


class TestTemplatesAndDSPParity(unittest.TestCase):
    def test_bundled_mouse_templates_integrity(self):
        tmpls = load_mouse_templates()
        self.assertEqual(sorted(tmpls.keys()), [5, 6, 10, 12, 15])
        for m, t in tmpls.items():
            self.assertEqual(t["w12"].shape, (16,))
            self.assertEqual(t["w_ww"].shape, (16,))
            self.assertTrue(np.all(np.isfinite(t["w12"])))
            self.assertTrue(np.all(np.isfinite(t["w_ww"])))
            self.assertLess(abs(wrap_deg(t["phi_dyad_ww_deg"] - 180.0)), 1.0)
            self.assertGreater(t["fisher_gain_12_vs_ww"], 1.7)

    def test_exact_numerical_parity_with_pilot(self):
        pilot_dir = REPO_ROOT / "pilot"
        if not pilot_dir.exists():
            self.skipTest("pilot/ directory not present")
        pilot_paths = [str(pilot_dir / "cp0_cp1"), str(pilot_dir / "sandbox_v0"), str(pilot_dir)]
        for p in reversed(pilot_paths):
            sys.path.insert(0, p)
        try:
            import dsp_core
            import sandbox_phase_mc as spm
        finally:
            for _ in pilot_paths:
                sys.path.pop(0)

        np.testing.assert_allclose(ALL_FREQS, dsp_core.ALL_FREQS, rtol=0.0, atol=1e-15)
        self.assertEqual(F0_IDX, spm.F0_IDX)
        self.assertAlmostEqual(DPSS0_COS_NORM_146, spm.DPSS0_COS_NORM_146, places=12)
        self.assertAlmostEqual(DPSS0_COS_NORM_147, spm.DPSS0_COS_NORM_147, places=12)

        rng = np.random.default_rng(7)
        x = rng.normal(size=(5, 147))
        z_pkg = s1_coeffs(x, T_BASE_147, ALL_FREQS, detrend=True)
        z_ref = dsp_core.s1_coeffs(x, T_BASE_147, ALL_FREQS, detrend=True)
        np.testing.assert_allclose(z_pkg, z_ref, rtol=1e-12, atol=1e-12)

        for m in (0.0, 5.0, 10.0, 15.0):
            p_pkg = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=m, taper="dpss")
            p_ref = spm.build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=m, taper="dpss")
            np.testing.assert_allclose(p_pkg, p_ref, rtol=1e-12, atol=1e-12)

        seqs = ["".join(rng.choice(["A", "C", "G", "T", "N"], size=147, p=[0.24, 0.24, 0.24, 0.24, 0.04])) for _ in range(12)]
        p5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
        z16_pkg = dinuc16_gls_batch(encode_seqs(seqs), p5)
        z16_ref = spm.dinuc16_gls_batch(dsp_core.encode_seqs(seqs), p5)
        np.testing.assert_allclose(z16_pkg, z16_ref, rtol=1e-12, atol=1e-12)

        r1, d1 = narrowband_metrics(np.abs(z_pkg[0, :N_ON]) ** 2, np.abs(z_pkg[0, N_ON:]) ** 2)
        r2, d2 = dsp_core.narrowband_metrics(np.abs(z_ref[0, :N_ON]) ** 2, np.abs(z_ref[0, N_ON:]) ** 2)
        self.assertAlmostEqual(r1, r2, places=12)
        self.assertAlmostEqual(d1, d2, places=12)

        # SHL +/-3.5 parity with pilot/sandbox_v0/sandbox_v03_retroviral_causal._compute_shl35_metric
        for p in reversed(pilot_paths):
            sys.path.insert(0, p)
        try:
            import sandbox_v03_retroviral_causal as sv3
        finally:
            for _ in pilot_paths:
                sys.path.pop(0)
        rc = 1.0 + 0.2 * rng.normal(size=146)
        rc[(np.abs(T_STEP_146) >= 36.0) & (np.abs(T_STEP_146) <= 37.0)] += 1.5
        s_pkg = compute_shl35_metric(rc, T_STEP_146)
        vm, vl, vr, vexc = sv3._compute_shl35_metric(rc, T_STEP_146)
        self.assertAlmostEqual(s_pkg["peak_mean"], round(vm, 4), places=6)
        self.assertAlmostEqual(s_pkg["excess_over_local_flank"], round(vexc, 4), places=6)

    def test_circular_phase_ci_wraparound_and_format_p_bound(self):
        boots = np.array([175.0, 178.0, 179.5, -179.0, -176.0, -174.0])
        ci, se, width = circular_phase_ci_deg(179.0, boots)
        self.assertGreater(ci[0], 170.0)
        self.assertLess(ci[1], -170.0)
        self.assertGreater(width, 0.0)
        self.assertLess(width, 20.0)
        self.assertGreater(se, 0.0)

        self.assertEqual(format_p_bound(1.0 / 1001.0, 1000), "<= 0.001 (1,000 draws)")
        self.assertEqual(format_p_bound(0.042, 1000), "= 0.0420 (1,000 draws)")

    def test_greedy_thinning_spacing(self):
        pos = np.array([100, 150, 220, 310, 550, 560, 800], dtype=np.int64)
        kept = greedy_thin_positions(pos, min_dist=200, seed=42)
        self.assertTrue(np.all(np.diff(kept) >= 200))
        self.assertGreaterEqual(kept.size, 3)

    def test_proj_gls_batch_exact_parity_and_empty_batch(self):
        rng = np.random.default_rng(2027)
        tmpls = load_mouse_templates()
        seqs_147 = ["".join(rng.choice(["A", "C", "G", "T", "N"], size=147, p=[0.24, 0.24, 0.24, 0.24, 0.04])) for _ in range(16)]
        seqs_148 = ["".join(rng.choice(["A", "C", "G", "T", "N"], size=148, p=[0.24, 0.24, 0.24, 0.24, 0.04])) for _ in range(16)]
        enc_147 = encode_seqs(seqs_147)
        enc_148 = encode_seqs(seqs_148)

        for m in (5, 6, 10, 12, 15):
            w_list = [tmpls[m]["w_ww"].conj(), tmpls[m]["w12"].conj()]
            for enc, t_coord in ((enc_147, T_STEP_146), (enc_148, T_STEP_147_HALF)):
                p_mat = build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=float(m), taper="dpss")
                z16 = dinuc16_gls_batch(enc, p_mat)
                fast = proj_gls_batch(enc, p_mat, w_list)
                self.assertEqual(len(fast), 2)
                for wi, wc in enumerate(w_list):
                    ref = np.tensordot(z16, wc, axes=([1], [0]))
                    self.assertLess(float(np.max(np.abs(fast[wi] - ref))), 1e-13)

                empty_out = proj_gls_batch(np.empty((0, enc.shape[1]), dtype=np.uint8), p_mat, w_list)
                self.assertEqual(len(empty_out), 2)
                self.assertEqual(empty_out[0].shape, (0, ALL_FREQS.size))
                self.assertEqual(empty_out[0].dtype, np.complex128)


class TestIOFormatsAndMasks(unittest.TestCase):
    def test_fasta_and_events_formats_and_masks(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            seq = ("ACGT" * 200) + ("N" * 20) + ("TGCA" * 200)
            fa_gz = d / "test.fa.gz"
            with gzip.open(fa_gz, "wt", encoding="ascii") as fh:
                fh.write(f">chr22\n{seq}\n>chr1\n{'ACGT'*100}\n")

            # Prefix-flexible chrom filter ('22' matches '>chr22')
            seqs = load_fasta(fa_gz, chroms={"22"})
            self.assertEqual(list(seqs.keys()), ["chr22"])

            # BED: start, mid ((st+en-1)//2 for odd/even half-int parity), 5p strand-aware, and '22' -> 'chr22'
            bed = d / "ev.bed"
            bed.write_text(
                "22\t200\t220\t.\t10\t+\n"
                "chr22\t300\t320\t.\t10\t-\n"
                "22\t100\t102\t.\t10\t+\n"
                "22\t100\t103\t.\t10\t+\n"
                "22\t100\t104\t.\t10\t+\n",
                encoding="ascii",
            )
            p_st, _, qc_b = load_events(bed, set(seqs.keys()), center="start")
            p_md, _, _ = load_events(bed, set(seqs.keys()), center="mid")
            p_5p, _, _ = load_events(bed, set(seqs.keys()), center="5p")
            self.assertEqual(qc_b["format"], "bed")
            self.assertEqual(p_st["chr22"].tolist(), [200, 300, 100, 100, 100])
            self.assertEqual(p_md["chr22"].tolist(), [209, 309, 100, 101, 101])
            self.assertEqual(p_5p["chr22"].tolist(), [200, 319, 100, 100, 100])

            # VCF: 1-based -> 0-based and PASS filter
            vcf = d / "snv.vcf.gz"
            with gzip.open(vcf, "wt", encoding="ascii") as fh:
                fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\n")
                fh.write("22\t201\t.\tA\tG\t.\tPASS\n")
                fh.write("22\t251\t.\tC\tT\t.\tLowQual\n")
                fh.write("22\t301\t.\tG\tA\t.\t.\n")
            p_v, _, qc_v = load_events(vcf, set(seqs.keys()))
            self.assertEqual(qc_v["format"], "vcf")
            self.assertEqual(p_v["chr22"].tolist(), [200, 300])

            # TSV with header and group column
            tsv = d / "pts.tsv"
            tsv.write_text("chrom\tpos\tdonor\n22\t200\tD1\n22\t400\tD2\n", encoding="ascii")
            p_t, g_t, qc_t = load_events(tsv, set(seqs.keys()), group_col=2)
            self.assertEqual(p_t["chr22"].tolist(), [200, 400])
            self.assertEqual(g_t["chr22"].tolist(), [0, 1])
            self.assertEqual(qc_t["n_groups"], 2)

            # Whole-147bp mask excludes N-block [800:820] +/- 73 bp and exclude BED
            ex_bed = d / "ex.bed"
            ex_bed.write_text("22\t250\t260\n", encoding="ascii")
            win = build_valid_window_masks(seqs, exclude_beds=[ex_bed])["chr22"]
            self.assertFalse(bool(win[250]))
            self.assertFalse(bool(win[250 - 73]))
            self.assertTrue(bool(win[120]))
            self.assertFalse(bool(win[800 - 70]))
            self.assertTrue(bool(win[1100]))


class TestAnalysisAndCLI(unittest.TestCase):
    def test_check_dyads_recovers_zero_and_minus1_shift(self):
        seqs, _, dyads, _, _, _ = _make_synthetic_genome(seed=99, length=180_000)
        res0 = check_dyad_symmetry(seqs, dyads, seed=1)
        self.assertEqual(res0["recommended_shift_bp"], 0)
        self.assertLess(abs(wrap_deg(res0["recommended_ww_ss_phi_deg"] - 180.0)), 10.0)
        self.assertGreater(res0["recommended_palindrome_corr"], 0.90)

        shifted = {"chr1": dyads["chr1"] + 1}
        res_sh = check_dyad_symmetry(seqs, shifted, seed=1)
        self.assertEqual(res_sh["recommended_shift_bp"], -1)

    def test_scan_and_overlay_with_paired_naked_and_half_int(self):
        seqs, win_ok, dyads, ev_out, ev_in, ev_null = _make_synthetic_genome(seed=101, length=360_000)

        # Map-free A1 paired cellular (OUT) vs naked (null)
        sc = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=5, naked_events_by_c=ev_null, n_perm=200, n_boot=100, seed=42)
        mc = sc["A1"]["rank12"]
        self.assertTrue(mc["passes_joint_A1_gate"])
        self.assertEqual(mc["sign"], "OUT")
        self.assertLess(abs(wrap_deg(mc["phi_pred_deg"] - 0.0)), 25.0)
        self.assertGreater(sc["paired_cell_vs_naked_A1"]["amp_diff_cell_minus_naked"], 0.0)
        self.assertLessEqual(sc["paired_cell_vs_naked_A1"]["p_swap"], 0.05)

        # Physical A2 k=3 paired cellular (IN) vs naked (null)
        ov3 = run_dyad_overlay(seqs, dyads, ev_in, win_ok, k_mer=3, naked_events_by_c=ev_null, n_perm=200, n_boot=100, seed=42)
        self.assertTrue(ov3["A2"]["passes_A2_gate"])
        self.assertEqual(ov3["A2"]["sign"], "IN")
        self.assertLess(abs(wrap_deg(ov3["A2"]["phi_rate_deg"] - 180.0)), 20.0)
        self.assertFalse(ov3["naked_A2"]["passes_A2_gate"])
        self.assertGreater(ov3["paired_cell_vs_naked_A2"]["A_rot_diff_cell_minus_naked"], 0.0)
        self.assertLessEqual(ov3["paired_cell_vs_naked_A2"]["p_swap"], 0.05)

        # Half-integer k=4 overlay & A1 scan
        ov4 = run_dyad_overlay(seqs, dyads, ev_out, win_ok, k_mer=4, is_half=True, n_perm=200, n_boot=100, seed=42)
        self.assertEqual(len(ov4["curve_r_obs"]), 146)
        self.assertTrue(ov4["A2"]["passes_A2_gate"])
        self.assertEqual(ov4["A2"]["sign"], "OUT")

        sc_h = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=6, is_half=True, n_perm=200, n_boot=100, seed=42)
        self.assertTrue(sc_h["A1"]["rank12"]["passes_joint_A1_gate"])
        self.assertEqual(sc_h["A1"]["rank12"]["sign"], "OUT")

    def test_paired_swap_imbalance_calibration_and_group_col_with_naked(self):
        seqs, win_ok, dyads, ev_out, _, ev_null = _make_synthetic_genome(seed=303, length=360_000)
        rng = np.random.default_rng(777)
        # Severe 10:1 sample-size imbalance under pure null noise must remain calibrated (not false-positive!)
        null_small = {"chr1": rng.integers(150, 360_000 - 150, size=220, dtype=np.int64)}
        null_large = {"chr1": rng.integers(150, 360_000 - 150, size=2400, dtype=np.int64)}
        sc_imb = run_mapfree_scan(seqs, null_small, win_ok, mask_radius=5, thin_bp=50, naked_events_by_c=null_large, n_perm=200, n_boot=50, seed=11)
        self.assertGreater(sc_imb["paired_cell_vs_naked_A1"]["p_swap"], 0.05)

        ov_imb = run_dyad_overlay(seqs, dyads, null_small, win_ok, k_mer=3, thin_bp=50, naked_events_by_c=null_large, n_perm=200, n_boot=50, seed=11)
        self.assertGreater(ov_imb["paired_cell_vs_naked_A2"]["p_swap"], 0.05)

        # Using >=20 donor groups on cellular alongside --naked must still align on shared 10-kb genomic macro-blocks
        grps = {"chr1": (np.arange(ev_out["chr1"].size, dtype=np.int32) % 25)}
        sc_gn = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=5, groups_by_c=grps, naked_events_by_c=ev_null, n_perm=200, n_boot=50, seed=12)
        self.assertEqual(sc_gn["A1"]["cluster_unit"], "user_groups")
        self.assertEqual(sc_gn["A1"]["n_clusters"], 25)
        self.assertGreater(sc_gn["paired_cell_vs_naked_A1"]["n_clusters"], 25)
        self.assertLessEqual(sc_gn["paired_cell_vs_naked_A1"]["p_swap"], 0.05)

    def test_demo_and_cli_subcommands_end_to_end(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            # 1. CLI --version & demo
            v = subprocess.run([sys.executable, "-m", "weft_phase.cli", "--version"], capture_output=True, text=True, check=True)
            self.assertIn(__version__, v.stdout)

            demo_json = d / "demo.json"
            demo_png = d / "demo.png"
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "demo", "--out", str(demo_json), "--plot", str(demo_png)],
                capture_output=True, text=True, check=True,
            )
            dj = json.loads(demo_json.read_text(encoding="utf-8"))
            self.assertEqual(dj["check_dyads"]["recommended_shift_bp"], 0)
            self.assertTrue(dj["OUT_0deg"]["A1"]["rank12"]["passes_joint_A1_gate"])
            self.assertEqual(dj["OUT_0deg"]["A1"]["rank12"]["sign"], "OUT")
            self.assertTrue(dj["IN_180deg"]["A1"]["rank12"]["passes_joint_A1_gate"])
            self.assertEqual(dj["IN_180deg"]["A1"]["rank12"]["sign"], "IN")
            self.assertFalse(dj["Null_Control"]["A1"]["rank12"]["passes_joint_A1_gate"])
            self.assertFalse(dj["Null_Control"]["A2"]["passes_A2_gate"])
            self.assertTrue(demo_png.exists() and demo_png.stat().st_size > 10_000)

            # 2. CLI check-dyads, scan, overlay (including --dyad-shift -1)
            seqs, _, dyads, ev_out, _, ev_null = _make_synthetic_genome(seed=202, length=300_000)
            fa = d / "syn.fa"
            fa.write_text(f">chr1\n{seqs['chr1']}\n", encoding="ascii")
            dy_p = d / "dyads_p1.tsv"
            dy_p.write_text("chrom\tpos\n" + "\n".join(f"1\t{int(x) + 1}" for x in dyads["chr1"]) + "\n", encoding="ascii")
            ev_p = d / "ev.bed"
            ev_p.write_text("\n".join(f"chr1\t{int(x)}\t{int(x)+1}" for x in ev_out["chr1"]) + "\n", encoding="ascii")
            nk_p = d / "nak.bed"
            nk_p.write_text("\n".join(f"chr1\t{int(x)}\t{int(x)+1}" for x in ev_null["chr1"]) + "\n", encoding="ascii")

            cd_json = d / "cd.json"
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "check-dyads", "--dyads", str(dy_p), "--fasta", str(fa), "--out", str(cd_json)],
                capture_output=True, text=True, check=True,
            )
            self.assertEqual(json.loads(cd_json.read_text())["recommended_shift_bp"], -1)

            sc_json, sc_png = d / "scan.json", d / "scan.png"
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "scan", "--events", str(ev_p), "--naked", str(nk_p),
                 "--fasta", str(fa), "--n-perm", "200", "--n-boot", "100", "--out", str(sc_json), "--plot", str(sc_png)],
                capture_output=True, text=True, check=True,
            )
            self.assertTrue(json.loads(sc_json.read_text())["A1"]["rank12"]["passes_joint_A1_gate"])
            self.assertTrue(sc_png.exists() and sc_png.stat().st_size > 10_000)

            ov_json, ov_png = d / "ov.json", d / "ov.png"
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "overlay", "--events", str(ev_p), "--naked", str(nk_p),
                 "--dyads", str(dy_p), "--dyad-shift", "-1", "--fasta", str(fa), "--n-perm", "200", "--n-boot", "100",
                 "--out", str(ov_json), "--plot", str(ov_png)],
                capture_output=True, text=True, check=True,
            )
            ovj = json.loads(ov_json.read_text())
            self.assertIsNone(ovj["dyad_qc"]["symmetry_warning"])
            self.assertTrue(ovj["A2"]["passes_A2_gate"])
            self.assertTrue(ov_png.exists() and ov_png.stat().st_size > 10_000)

    def test_ktwins_snr_gain_sparse_fallback_and_cli_flags(self):
        # 1. Planted signal: 1:8 K-twins clears K_eff > 4, beats 1:1 SNR on same events, and keeps null control negative
        seqs, win_ok, _, ev_out, _, ev_null = _make_synthetic_genome(seed=404, length=360_000)
        sc1 = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=5, k_twins=1, n_perm=200, n_boot=100, seed=55)
        sc8 = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=5, k_twins=8, n_perm=200, n_boot=100, seed=55)
        self.assertEqual(sc1["A1"]["k_twins_requested"], 1)
        self.assertEqual(sc8["A1"]["k_twins_requested"], 8)
        self.assertGreater(sc8["A1"]["K_eff_mean"], 4.0)
        self.assertGreater(sc8["A1"]["rank12"]["snr_z_f0"], sc1["A1"]["rank12"]["snr_z_f0"])
        self.assertFalse(sc8["A1"]["band_fallback_triggered"])

        sc_null = run_mapfree_scan(seqs, ev_null, win_ok, mask_radius=5, k_twins=8, n_perm=200, n_boot=100, seed=56)
        self.assertFalse(sc_null["A1"]["rank12"]["passes_joint_A1_gate"])

        # 2. Sparse 3-mer (rare CpG-like 'ACG' every ~300 bp -> <= 2 hits in [200,500] bp -> triggers [200,1500] fallback)
        rng = np.random.default_rng(505)
        length = 240_000
        # Background without 'CG' dinucleotides by choosing from {A, C, T} (so ACG only exists at planted sites)
        no_cg = list(rng.choice(["A", "C", "T"], size=length))
        sparse_pts = np.arange(500, length - 500, 300, dtype=np.int64)
        for p in sparse_pts.tolist():
            no_cg[p - 1 : p + 2] = ["A", "C", "G"]
        seq_sp = "".join(no_cg)
        seqs_sp = {"chr1": seq_sp}
        win_sp = build_valid_window_masks(seqs_sp)
        sc_nofb = run_mapfree_scan(seqs_sp, {"chr1": sparse_pts}, win_sp, mask_radius=5, k_twins=8, band_fallback=False, n_perm=100, n_boot=50, seed=7)
        sc_fb = run_mapfree_scan(seqs_sp, {"chr1": sparse_pts}, win_sp, mask_radius=5, k_twins=8, band_fallback=True, n_perm=100, n_boot=50, seed=7)
        self.assertFalse(sc_nofb["A1"]["band_fallback_triggered"])
        self.assertEqual(sc_nofb["A1"]["control_band_bp"], [200, 500])
        self.assertTrue(sc_fb["A1"]["band_fallback_triggered"])
        self.assertEqual(sc_fb["A1"]["control_band_bp"], [200, 1500])
        self.assertGreater(sc_fb["A1"]["K_eff_mean"], sc_nofb["A1"]["K_eff_mean"])

        # 3. CLI --k-twins 8 --max-events 0 vs --k-twins 1 --no-band-fallback
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            fa = d / "sp.fa"
            ev_p = d / "ev.bed"
            fa.write_text(f">chr1\n{seq_sp}\n", encoding="ascii")
            ev_p.write_text("\n".join(f"chr1\t{int(x)}\t{int(x)+1}" for x in sparse_pts) + "\n", encoding="ascii")
            j_k8 = d / "k8.json"
            j_k1 = d / "k1.json"
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "scan", "--events", str(ev_p), "--fasta", str(fa),
                 "--k-twins", "8", "--max-events", "0", "--n-perm", "100", "--n-boot", "50", "--out", str(j_k8)],
                capture_output=True, text=True, check=True,
            )
            subprocess.run(
                [sys.executable, "-m", "weft_phase.cli", "scan", "--events", str(ev_p), "--fasta", str(fa),
                 "--k-twins", "1", "--no-band-fallback", "--n-perm", "100", "--n-boot", "50", "--out", str(j_k1)],
                capture_output=True, text=True, check=True,
            )
            d8 = json.loads(j_k8.read_text())["A1"]
            d1 = json.loads(j_k1.read_text())["A1"]
            self.assertEqual(d8["k_twins_requested"], 8)
            self.assertTrue(d8["band_fallback_triggered"])
            self.assertEqual(d8["control_band_bp"], [200, 1500])
            self.assertEqual(d1["k_twins_requested"], 1)
            self.assertFalse(d1["band_fallback_triggered"])
            self.assertEqual(d1["control_band_bp"], [200, 500])


if __name__ == "__main__":
    unittest.main()
