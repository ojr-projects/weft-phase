"""Unit & Real-FASTA Smoke Tests for `investigations/tree_of_life/pos_lab/self_calibrate.py`.

Zero AST `assert` statements (`python3 -O` enforced).
Tests exact RC-conjugacy gauge fixing, synthetic diverged-clade complex CCA recovery,
pure Markov/i.i.d. DVNP-like BBP-EB shrinkage, streaming FASTA + BED masking guards,
and a fast `< 3 s` real *S. pombe* FASTA (`chrI` -> `chrII`) disjoint smoke benchmark.
"""
from __future__ import annotations

import ast
import gzip
import json
import math
from pathlib import Path
import sys
import tempfile
import tracemalloc
import unittest

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.pos_lab import self_calibrate as sc

SPOMBE_FASTA = Path(
    "/home/oliver/data/weft_phase_ext/tol_calibration_refs/"
    "spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz"
)
SELF_CAL_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab" / "self_calibrate.py"
THIS_TEST_PATH = Path(__file__).resolve()


def _simulate_boltzmann_clade_exact(
    n_windows: int,
    w_true: np.ndarray,
    *,
    beta: float = 0.25,
    window_len: int = 147,
    f0: float = sc.F0,
    seed: int = 2026,
) -> np.ndarray:
    """Exact transfer-matrix Boltzmann sampler for P(x) ~ exp(beta * sum_t Re[w(x_t,x_{t+1}) e^{i(2pi f0 t - psi)}]).

    Uses exact backward partition DP over the 4 bases so finite-beta row normalization
    introduces zero bias relative to the planted complex potential ``w_true``.
    """
    rng = np.random.default_rng(seed)
    n_steps = window_len - 1
    t_steps = np.arange(n_steps, dtype=np.float64) - 0.5 * (n_steps - 1)
    rot_t = np.exp(2j * np.pi * f0 * t_steps)  # (n_steps,)
    w_mat = np.asarray(w_true, dtype=np.complex128).reshape(4, 4)

    psi = rng.uniform(0.0, 2.0 * np.pi, size=n_windows)
    exp_neg_psi = np.exp(-1j * psi)  # (N,)

    # Process in chunks to keep test memory tiny and runtime < 0.5 s.
    out = np.empty((n_windows, window_len), dtype=np.uint8)
    chunk = 2048
    for start in range(0, n_windows, chunk):
        stop = min(start + chunk, n_windows)
        m = stop - start
        # Step transition factors T[s, n, b0, b1] = exp(beta * Re(w[b0, b1] * rot_t[s] * e^{-i psi_n}))
        phase = exp_neg_psi[start:stop, None] * rot_t[None, :]  # (m, n_steps)
        log_t = beta * np.real(w_mat[None, None, :, :] * phase[:, :, None, None])  # (m, n_steps, 4, 4)
        # Backward DP for log-partition functions log_Z[n, s, b]
        log_z = np.zeros((m, window_len, 4), dtype=np.float64)
        for s in range(n_steps - 1, -1, -1):
            val = log_t[:, s, :, :] + log_z[:, s + 1, None, :]  # (m, 4, 4)
            vmax = np.max(val, axis=2)
            log_z[:, s, :] = vmax + np.log(np.sum(np.exp(val - vmax[:, :, None]), axis=2))

        # Exact forward ancestral sampling from marginal P(b_0) and conditionals P(b_{s+1} | b_s)
        p0_log = log_z[:, 0, :] - np.max(log_z[:, 0, :], axis=1, keepdims=True)
        p0 = np.exp(p0_log)
        p0 /= np.sum(p0, axis=1, keepdims=True)
        u0 = rng.random(m)[:, None]
        out[start:stop, 0] = np.minimum(np.sum(u0 > np.cumsum(p0, axis=1), axis=1), 3).astype(np.uint8)

        row_idx = np.arange(m)
        for s in range(n_steps):
            b0 = out[start:stop, s]
            logits = log_t[row_idx, s, b0, :] + log_z[:, s + 1, :]
            logits -= np.max(logits, axis=1, keepdims=True)
            probs = np.exp(logits)
            probs /= np.sum(probs, axis=1, keepdims=True)
            us = rng.random(m)[:, None]
            out[start:stop, s + 1] = np.minimum(
                np.sum(us > np.cumsum(probs, axis=1), axis=1), 3
            ).astype(np.uint8)
    return out


def _simulate_markov1_windows(
    n_windows: int,
    *,
    window_len: int = 147,
    seed: int = 999,
) -> np.ndarray:
    """Simulate pure stationary 1st-order Markov DNA with strong dinucleotide & CpG bias."""
    rng = np.random.default_rng(seed)
    # RC-symmetric 1st-order transition matrix with depleted CG and strong AA/TT runs
    trans = np.array(
        [
            [0.36, 0.17, 0.21, 0.26],  # from A
            [0.34, 0.24, 0.06, 0.36],  # from C (CpG depleted)
            [0.24, 0.22, 0.24, 0.30],  # from G
            [0.22, 0.19, 0.23, 0.36],  # from T
        ],
        dtype=np.float64,
    )
    trans /= np.sum(trans, axis=1, keepdims=True)
    cdf = np.cumsum(trans, axis=1)
    out = np.empty((n_windows, window_len), dtype=np.uint8)
    out[:, 0] = rng.integers(0, 4, size=n_windows, dtype=np.uint8)
    for s in range(window_len - 1):
        u = rng.random(n_windows)[:, None]
        out[:, s + 1] = np.minimum(np.sum(u > cdf[out[:, s]], axis=1), 3).astype(np.uint8)
    return out


def _build_diverged_clade_weights() -> np.ndarray:
    """Build a non-WW-SS complex RC-conjugate rotational preference vector."""
    w = np.zeros(16, dtype=np.complex128)
    # Dominated by non-WW-SS & quadrature strand-asymmetric channels, with modest WW-SS
    w[5] = -0.25 + 2.30j;  w[10] = -0.25 - 2.30j   # CC / GG quadrature
    w[1] = 1.90 + 1.45j;   w[11] = 1.90 - 1.45j    # AC / GT
    w[8] = -1.75 + 1.55j;  w[13] = -1.75 - 1.55j   # GA / TC
    w[4] = 1.35 - 1.20j;   w[14] = 1.35 + 1.20j    # CA / TG
    w[2] = -0.85 + 1.15j;  w[7] = -0.85 - 1.15j    # AG / CT
    w[0] = 0.55 + 0.40j;   w[15] = 0.55 - 0.40j    # AA / TT mild
    w[9] = -0.45;          w[12] = 0.45            # GC / TA mild
    w_sym, _ = sc.apply_rc_gauge_fix(w)
    return w_sym


def _encode_to_ascii_seq(arr_1d: np.ndarray) -> str:
    alphabet = np.frombuffer(b"ACGTN", dtype=np.uint8)
    return alphabet[np.clip(arr_1d, 0, 4)].tobytes().decode("ascii")


class TestPosLabSelfCalibrate(unittest.TestCase):
    """Comprehensive unit & real-FASTA smoke tests for `pos_lab.self_calibrate`."""

    def test_zero_ast_asserts_and_loc_ceiling(self) -> None:
        for path in (SELF_CAL_PATH, THIS_TEST_PATH):
            src = path.read_text(encoding="utf-8")
            lines = src.splitlines()
            self.assertLessEqual(
                len(lines),
                650,
                msg=f"{path.name} has {len(lines)} lines (ceiling 650)",
            )
            tree = ast.parse(src, filename=str(path))
            n_asserts = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
            self.assertEqual(n_asserts, 0, msg=f"{path.name} contains {n_asserts} AST asserts")
        # Steer 234: obsolete NO_GENOME_PERIODICITY label must not appear in library source
        self.assertNotIn("NO_GENOME_PERIODICITY", SELF_CAL_PATH.read_text(encoding="utf-8"))

    def test_rc_conjugacy_gauge_fix_and_projector_symmetry(self) -> None:
        w_base = _build_diverged_clade_weights()
        self.assertLess(sc.rc_conjugacy_error(w_base), 1e-13)
        self.assertGreater(float(np.real(np.vdot(sc.V_WW_SS, w_base))), 0.0)

        # Arbitrary global phase rotations + sign flips must recover exact w_base
        rng = np.random.default_rng(17)
        for theta in rng.uniform(-math.pi, math.pi, size=24):
            w_rot = w_base * np.exp(1j * float(theta))
            w_fixed, _ = sc.apply_rc_gauge_fix(w_rot)
            self.assertLess(sc.rc_conjugacy_error(w_fixed), 1e-13)
            self.assertGreater(float(np.real(np.vdot(sc.V_WW_SS, w_fixed))), 0.0)
            self.assertLess(float(np.max(np.abs(w_fixed - w_base))), 1e-13)

        # Steer 230 mutant killer: non-RC-conjugate vector MUST be projected onto RC subspace
        w_asym = rng.normal(size=16) + 1j * rng.normal(size=16)
        self.assertGreater(sc.rc_conjugacy_error(w_asym), 0.5)
        w_asym_fixed, _ = sc.apply_rc_gauge_fix(w_asym)
        self.assertLess(sc.rc_conjugacy_error(w_asym_fixed), 1e-13)

        # Verify split-flank projector RC conjugacy for gap=30 and gap=12
        for gap_bp, exp_steps in ((30, 58), (12, 67)):
            proj = sc.build_split_flank_projector(window_len=147, gap_bp=gap_bp)
            self.assertEqual(proj.left_step_idx.size, exp_steps)
            self.assertEqual(proj.right_step_idx.size, exp_steps)
            p_err = float(np.max(np.abs(proj.p_right[::-1, :] - np.conj(proj.p_left))))
            self.assertLess(p_err, 1e-13)

            # Verify sequence-level RC conjugacy: Z_L(x_rc) == R @ conj(Z_R(x))
            enc = rng.integers(0, 4, size=(32, 147), dtype=np.uint8)
            enc_rc = (3 - enc[:, ::-1]).astype(np.uint8)
            zl, zr = sc._project_chunk(enc, proj)
            zl_rc, zr_rc = sc._project_chunk(enc_rc, proj)
            expected_zl_rc = np.einsum("ij,njf->nif", sc.RC_MATRIX, np.conj(zr))
            expected_zr_rc = np.einsum("ij,njf->nif", sc.RC_MATRIX, np.conj(zl))
            self.assertLess(float(np.max(np.abs(zl_rc - expected_zl_rc))), 1e-13)
            self.assertLess(float(np.max(np.abs(zr_rc - expected_zr_rc))), 1e-13)

    def test_synthetic_diverged_clade_recovery_and_beats_ww_ss(self) -> None:
        w_true = _build_diverged_clade_weights()
        train_w = _simulate_boltzmann_clade_exact(14_000, w_true, beta=0.28, seed=301)
        test_w = _simulate_boltzmann_clade_exact(6_000, w_true, beta=0.28, seed=302)

        res = sc.calibrate_template_from_windows(
            train_w,
            eval_windows_enc=test_w,
            gap_bp=30,
            train_chroms=("syn_chr1",),
            eval_chroms=("syn_chr2",),
        )
        self.assertEqual(res.status, "CLADE_CALIBRATED")
        self.assertGreater(res.bbp_excess_ratio, 5.0)
        self.assertGreater(res.effective_eb_weight, 0.95)
        self.assertLess(res.rc_max_err, 1e-13)
        self.assertLess(sc.rc_conjugacy_error(res.w_cca), 1e-13)
        self.assertGreater(res.ww_ss_real_proj, 0.0)

        # Project planted w_true onto observable rank-12 Kirchhoff-free subspace
        evals, evecs = np.linalg.eigh(res.sigma_h)
        u12 = evecs[:, -12:]
        w_obs = u12 @ (u12.conj().T @ w_true)
        w_obs, _ = sc.apply_rc_gauge_fix(w_obs)
        w_obs = sc._unit_variance_scale(w_obs, res.sigma_h)

        # Complex cosine similarity (> 0.98) and phase error (< 2 deg)
        cos_euc_cca = float(
            np.real(np.vdot(res.w_cca, w_obs))
            / (np.linalg.norm(res.w_cca) * np.linalg.norm(w_obs))
        )
        cos_euc_eb = float(
            np.real(np.vdot(res.w_eb, w_obs))
            / (np.linalg.norm(res.w_eb) * np.linalg.norm(w_obs))
        )
        cos_fisher_eb = float(np.real(np.vdot(res.w_eb, res.sigma_h @ w_obs)))
        global_phase_err_deg = float(np.degrees(abs(np.angle(np.vdot(res.w_eb, w_obs)))))

        strong = np.abs(w_obs) > 0.25 * float(np.max(np.abs(w_obs)))
        per_dinuc_phase_err = np.degrees(
            np.abs(np.angle(res.w_eb[strong] * np.conj(w_obs[strong])))
        )
        weighted_phase_err_deg = float(
            np.sum(np.abs(w_obs[strong]) * per_dinuc_phase_err)
            / np.sum(np.abs(w_obs[strong]))
        )

        self.assertGreater(cos_euc_cca, 0.98)
        self.assertGreater(cos_euc_eb, 0.98)
        self.assertGreater(cos_fisher_eb, 0.99)
        self.assertLess(global_phase_err_deg, 0.5)
        self.assertLess(weighted_phase_err_deg, 2.0)

        # Disjoint test evaluation: learned template decisively beats naive WW-SS
        ev = res.eval_report
        self.assertIsNotNone(ev)
        if ev is not None:
            self.assertTrue(ev.eb_beats_ww_ss)
            self.assertTrue(ev.cca_beats_ww_ss)
            self.assertGreater(ev.r_eb, 0.45)
            self.assertGreater(ev.delta_eb_vs_ww_ss, 0.30)
            self.assertGreater(ev.z_delta_eb_vs_ww_ss, 15.0)

    def test_pure_markov_and_iid_dvnp_null_shrinkage(self) -> None:
        rng = np.random.default_rng(777)
        iid_train = rng.integers(0, 4, size=(8_000, 147), dtype=np.uint8)
        iid_test = rng.integers(0, 4, size=(4_000, 147), dtype=np.uint8)
        res_iid = sc.calibrate_template_from_windows(
            iid_train, eval_windows_enc=iid_test, gap_bp=30
        )
        self.assertIn(res_iid.status, ("NO_IMPROVEMENT_OVER_WW_SS", "SHRUNK_TO_WW_SS"))
        self.assertLess(res_iid.effective_eb_weight, 0.20)
        self.assertLess(res_iid.rc_max_err, 1e-13)
        self.assertGreater(res_iid.ww_ss_real_proj, 0.0)
        cos_ww_iid = float(
            np.real(np.vdot(res_iid.w_eb, res_iid.w_ww_ss))
            / (np.linalg.norm(res_iid.w_eb) * np.linalg.norm(res_iid.w_ww_ss))
        )
        self.assertGreater(cos_ww_iid, 0.97)
        if res_iid.eval_report is not None:
            self.assertLess(abs(res_iid.eval_report.r_eb), 0.04)
            self.assertLess(abs(res_iid.eval_report.z_eb), 3.5)

        # 1st-order Markov DNA with strong CpG depletion & AA/TT clustering at gap_bp=12
        mk_train = _simulate_markov1_windows(10_000, seed=801)
        mk_test = _simulate_markov1_windows(4_000, seed=802)
        res_mk = sc.calibrate_template_from_windows(
            mk_train, eval_windows_enc=mk_test, gap_bp=12
        )
        self.assertIn(res_mk.status, ("NO_IMPROVEMENT_OVER_WW_SS", "SHRUNK_TO_WW_SS"))
        self.assertLess(res_mk.effective_eb_weight, 0.25)
        self.assertLess(res_mk.rc_max_err, 1e-13)
        self.assertGreater(res_mk.ww_ss_real_proj, 0.0)
        cos_ww_mk = float(
            np.real(np.vdot(res_mk.w_eb, res_mk.w_ww_ss))
            / (np.linalg.norm(res_mk.w_eb) * np.linalg.norm(res_mk.w_ww_ss))
        )
        self.assertGreater(cos_ww_mk, 0.95)
        if res_mk.eval_report is not None:
            self.assertLess(abs(res_mk.eval_report.r_eb), 0.04)

    def test_streaming_fasta_bed_masking_and_validation_guards(self) -> None:
        w_true = _build_diverged_clade_weights()
        c1_wins = _simulate_boltzmann_clade_exact(1_200, w_true, beta=0.30, seed=401)
        c3_wins = _simulate_boltzmann_clade_exact(600, w_true, beta=0.30, seed=402)
        c2_sealed = _simulate_boltzmann_clade_exact(120, w_true, beta=0.30, seed=403)
        c4_sealed = _simulate_boltzmann_clade_exact(120, w_true, beta=0.30, seed=404)
        # Prepend a 200-window masked block of pure poly-A repeats on chr1 that BED must exclude
        repeat_block = "A" * (200 * 147)
        c1_seq = repeat_block + "".join(_encode_to_ascii_seq(r) for r in c1_wins)
        c3_seq = "".join(_encode_to_ascii_seq(r) for r in c3_wins)
        c2_seq = "".join(_encode_to_ascii_seq(r) for r in c2_sealed)
        c4_seq = "".join(_encode_to_ascii_seq(r) for r in c4_sealed)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            fa_gz = tmp_p / "syn.fa.gz"
            bed_gz = tmp_p / "mask.bed.gz"
            with gzip.open(fa_gz, "wt", encoding="ascii") as fh:
                fh.write(">chr2 sealed_vault\n" + c2_seq + "\n")
                fh.write(">chr1 synthetic_dev\n" + c1_seq + "\n")
                fh.write(">chr4 sealed_val_dev\n" + c4_seq + "\n")
                fh.write(">chr3 synthetic_eval\n" + c3_seq + "\n")
            with gzip.open(bed_gz, "wt", encoding="ascii") as fh:
                fh.write("# exon and repeat mask\n")
                fh.write(f"chr1\t0\t{len(repeat_block)}\n")
                fh.write("chr2\t0\t1000\n")

            res1 = sc.calibrate_template_from_fasta(
                fa_gz,
                dev_chroms=("chr1",),
                eval_chroms=("chr3",),
                assembly="hg38",
                mask_bed=bed_gz,
                max_windows=800,
                seed=55,
            )
            res2 = sc.calibrate_template_from_fasta(
                fa_gz,
                dev_chroms=("chr1",),
                eval_chroms=("chr3",),
                assembly="hg38",
                mask_bed=bed_gz,
                max_windows=800,
                seed=55,
            )
            self.assertEqual(res1.n_windows, 800)
            self.assertEqual(res1.train_chroms, ("chr1",))
            self.assertIsNotNone(res1.eval_report)
            if res1.eval_report is not None:
                self.assertEqual(res1.eval_report.eval_chroms, ("chr3",))
                self.assertEqual(res1.eval_report.n_eval_windows, 600)
                self.assertTrue(res1.eval_report.eb_beats_ww_ss)
            # Exact seed determinism
            self.assertLess(float(np.max(np.abs(res1.w_eb - res2.w_eb))), 1e-15)
            # Clean JSON round-trip
            payload = json.loads(json.dumps(res1.to_dict()))
            self.assertEqual(payload["status"], "CLADE_CALIBRATED")
            self.assertEqual(len(payload["w_eb_real"]), 16)

            # Steer 226 & 230: parser-loop guard MUST skip sealed & non-allowed contigs inside _iter_fasta_contigs
            yielded = [c for c, _ in sc._iter_fasta_contigs(
                fa_gz, frozenset({"chr1"}), sc.SEALED_CHROMS_BY_ASSEMBLY["hg38"]
            )]
            self.assertEqual(yielded, ["chr1"])

            # Steer 226: missing dev_chroms (no silent default), empty/string dev_chroms, missing assembly/forbidden_chroms
            with self.assertRaises(TypeError):
                sc.calibrate_template_from_fasta(fa_gz)  # type: ignore[call-arg]
            for bad_dev in (None, (), "chr1"):
                with self.assertRaises(ValueError):
                    sc.calibrate_template_from_fasta(fa_gz, dev_chroms=bad_dev, assembly="hg38")  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",))
            with self.assertRaises(ValueError):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",), assembly="unregistered_xyz")

            # Steer 226: sealed chroms hard-refused at entry for hg38, hg19, sacCer3, W22_v2, and custom forbidden_chroms
            for asm, bad_c in (
                ("hg38", "chr2"), ("hg38", "CHR2"), ("hg38", "chr4"),
                ("hg19", "chr2"), ("hg19", "chr8"),
                ("sacCer3", "chrII"), ("sacCer3", "chrIV"),
                ("W22_v2", "chr2"), ("W22_v2", "chr3"), ("W22_v2", "chr5"),
                ("W22_v2", "chr6"), ("W22_v2", "chr8"), ("W22_v2", "chr9"),
            ):
                with self.assertRaisesRegex(ValueError, "Sealed/forbidden"):
                    sc.calibrate_template_from_fasta(fa_gz, dev_chroms=(bad_c,), assembly=asm)
            with self.assertRaisesRegex(ValueError, "Sealed/forbidden"):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",), eval_chroms=("chr2",), assembly="hg38")
            with self.assertRaisesRegex(ValueError, "Sealed/forbidden"):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",), forbidden_chroms=("chr1",))

            # Steer 230 mutant killer: overlapping dev/eval with non-empty disjoint eval contig (chr3)
            # MUST still raise disjoint/overlap ValueError (not silently fall through to empty eval_res!)
            with self.assertRaisesRegex(ValueError, "disjoint|overlap"):
                sc.calibrate_template_from_fasta(
                    fa_gz, dev_chroms=("chr1",), eval_chroms=("chr1", "chr3"), assembly="hg38"
                )
            with self.assertRaises(ValueError):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",), assembly="hg38", gap_bp=8)
            with self.assertRaises(ValueError):
                sc.calibrate_template_from_fasta(fa_gz, dev_chroms=("chr1",), assembly="hg38", stride_bp=100)

    def test_real_spombe_fasta_chrI_train_chrII_eval_smoke(self) -> None:
        if not SPOMBE_FASTA.is_file():
            self.skipTest(f"Cached S. pombe FASTA not present: {SPOMBE_FASTA}")

        # Measure real wall time without tracemalloc interpreter slowdown (< 2 s target)
        # S. pombe has no registered DEV/VAL/VAULT split (exposed chrI+II calibration; exclude chrIII)
        spombe_forb = ("NC_003421.2", "chrIII")
        res = sc.calibrate_template_from_fasta(
            SPOMBE_FASTA,
            dev_chroms=("NC_003424.3",),   # S. pombe chrI
            eval_chroms=("NC_003423.3",),  # S. pombe chrII (disjoint)
            forbidden_chroms=spombe_forb,
            max_windows=100_000,
            seed=20261230,
        )
        self.assertLess(res.elapsed_sec, 3.0)

        # Verify bounded streaming peak memory (< 200 MB) on chrI calibration
        tracemalloc.start()
        try:
            res_mem = sc.calibrate_template_from_fasta(
                SPOMBE_FASTA,
                dev_chroms=("NC_003424.3",),
                forbidden_chroms=spombe_forb,
                max_windows=100_000,
                seed=20261230,
            )
            _, peak_bytes = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertLess(peak_bytes, 200 * 1024 * 1024)
        self.assertLess(float(np.max(np.abs(res_mem.w_eb - res.w_eb))), 1e-15)
        self.assertEqual(res.train_chroms, ("NC_003424.3",))
        self.assertGreater(res.n_windows, 30_000)
        self.assertLess(res.rc_max_err, 1e-13)
        self.assertLess(sc.rc_conjugacy_error(res.w_cca), 1e-13)
        self.assertGreater(res.ww_ss_real_proj, 0.0)
        self.assertIn(
            res.status, ("CLADE_CALIBRATED", "SHRUNK_TO_WW_SS", "NO_IMPROVEMENT_OVER_WW_SS")
        )
        self.assertTrue(math.isfinite(res.bbp_excess_ratio))
        self.assertGreaterEqual(res.effective_eb_weight, 0.0)
        self.assertLessEqual(res.effective_eb_weight, 1.0)

        ev = res.eval_report
        self.assertIsNotNone(ev)
        if ev is not None:
            self.assertEqual(ev.eval_chroms, ("NC_003423.3",))
            self.assertGreater(ev.n_eval_windows, 25_000)
            self.assertTrue(math.isfinite(ev.r_eb))
            self.assertTrue(math.isfinite(ev.r_cca))
            self.assertTrue(math.isfinite(ev.r_ww_ss))
            self.assertTrue(math.isfinite(ev.delta_eb_vs_ww_ss))
            # Shrinkage stability check: BBP-EB remains within tolerance of raw CCA on S. pombe
            self.assertGreaterEqual(ev.r_eb, ev.r_cca - 0.01)


if __name__ == "__main__":
    unittest.main()
