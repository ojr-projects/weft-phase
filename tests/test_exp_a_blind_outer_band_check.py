"""Unit & Anti-Leakage Test Suite for `exp_a_blind_outer_band_check.py` (Pass 41 Ruling B / Steer 195).

Strictly synthetic fixtures ONLY — NEVER reads real `dev_opportunity_v2/` or real `DEV` positions.
Enforces `python3 -O` safety (ZERO AST `assert` statements).
"""
from __future__ import annotations

import ast
import contextlib
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
TOL_DIR = REPO_ROOT / "investigations" / "tree_of_life"
if str(TOL_DIR) not in sys.path:
    sys.path.insert(0, str(TOL_DIR))

from investigations.tree_of_life import exp_a_blind_outer_band_check as obc
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
import tol_guard as tg

DEV_CHROMS = ("chr10", "chr7", "chr4", "chr1")


def _build_synthetic_fixture(
    base_dir: Path,
    *,
    n_blocks_per_chr: int = 12,
    tiles_per_block: int = 4,
    events_per_tile: int = 12,
    tail_kind: str = "none",
    tail_amp: float = 0.0,
    inject_sealed_chrom_in_events: str | None = None,
    seed: int = 2026195,
) -> dict[str, Any]:
    """Create a self-contained synthetic 4-chrom W22-style dataset with optional planted outer tail."""
    rng = np.random.default_rng(seed)
    cache_dir = base_dir / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = base_dir / "syn_w22.fna.gz"
    opp_json_path = base_dir / "syn_opp.json"
    margins_json_path = base_dir / "syn_margins.json"

    chr_len = (n_blocks_per_chr * 200 + 10) * 500
    n_tiles_chr = chr_len // 500
    tile_bg = np.array([0.23, 0.27, 0.27, 0.23], dtype=np.float64)

    # Palindromic [-15, +15] motif PWM
    raw = rng.normal(0.0, 0.22, size=(31, 4))
    raw *= np.exp(-np.abs(np.arange(-15, 16)) / 6.0)[:, None]
    raw = 0.5 * (raw + raw[::-1, ::-1])
    per_off = []
    pwm = np.zeros((31, 4), dtype=np.float64)
    for i in range(31):
        pr = tile_bg * np.exp(raw[i])
        pr /= float(np.sum(pr))
        pwm[i] = np.log(pr / tile_bg)
        per_off.append({"offset_bp": i - 15, "A": float(pr[0]), "C": float(pr[1]), "G": float(pr[2]), "T": float(pr[3])})
    pwm = 0.5 * (pwm + pwm[::-1, ::-1])

    opp_json_path.write_text(json.dumps({
        "real_10_3bp_phase_outcomes_computed": False,
        "common_contract_opportunity_and_motif": {
            "extended_motif_footprint_pm15": {
                "bound_B_primary_unique_coords_E4": {
                    "tile_bg_acgt": tile_bg.tolist(),
                    "per_offset_pm15": per_off,
                }
            }
        },
    }, indent=2), encoding="utf-8")

    margins_payload = {
        "schema_version": obc.MARGIN_SCHEMA_VERSION,
        "real_dev_events_read": False,
        "pre_set_margins": {
            "mean_gc_pm16_25": {"margin_abs": 0.012, "band_bp": "±16..±25"},
            "mean_ww_ss_pm16_25": {"margin_abs": 0.022, "band_bp": "±16..±25"},
            "mean_gc_pm26_35": {"margin_abs": 0.012, "band_bp": "±26..±35"},
            "mean_ww_ss_pm26_35": {"margin_abs": 0.022, "band_bp": "±26..±35"},
        },
    }
    margins_json_path.write_text(json.dumps(margins_payload, indent=2), encoding="utf-8")

    active_tiles: list[tuple[int, int]] = []
    for ci in range(4):
        for b in range(n_blocks_per_chr):
            for k in range(tiles_per_block):
                active_tiles.append((ci, b * 200 + 5 + k * 40))

    bases_u = np.frombuffer(b"ACGT", dtype=np.uint8)
    bases_l = np.frombuffer(b"acgt", dtype=np.uint8)
    theta_gen = np.array(
        [0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8,
         0.30, -0.35, 0.0, 0.20, -0.60, 0.25, -0.10, 0.50, -0.20],
        dtype=np.float64,
    )

    ev_rows: list[list[int]] = []
    with gzip.open(fasta_path, "wb") as fz:
        # Sealed decoy contigs in FASTA must be cleanly skipped
        fz.write(b">chr2\n" + b"ACGT" * 200 + b"\n")
        for ci, cname in enumerate(DEV_CHROMS):
            seq_c = rng.integers(0, 4, size=chr_len, dtype=np.uint8)
            soft_m = rng.random(chr_len) < 0.10
            e4_bits = np.zeros(chr_len, dtype=bool)
            imm_bits = np.zeros(chr_len, dtype=bool)

            chr_tids = [tid for c_i, tid in active_tiles if c_i == ci]
            for tid in chr_tids:
                t_lo = tid * 500
                s_lo, s_hi = t_lo - 73, t_lo + 573
                g = float(rng.uniform(0.38, 0.56))
                p4 = [(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0]
                seg_c = rng.choice(4, size=646, p=p4).astype(np.uint8)
                seg_s = rng.random(646) < 0.12
                seq_c[s_lo:s_hi] = seg_c
                soft_m[s_lo:s_hi] = seg_s

                e4_t = rng.random(500) < 0.45
                if int(np.sum(e4_t)) < 30:
                    e4_t[:35] = True
                imm_t = e4_t & (rng.random(500) < 0.80)
                e4_bits[t_lo : t_lo + 500] = e4_t
                imm_bits[t_lo : t_lo + 500] = imm_t

                packed = seg_c | (seg_s.astype(np.uint8) << np.uint8(3))
                idx_c = np.flatnonzero(e4_t)
                X_t = pipe.build_order4_nuisance({"packed_seg": packed, "idx_cand": idx_c, "pwm_pm15": pwm, "imm31": imm_t}, nuisance_dim=20)
                eta = X_t @ theta_gen
                if tail_kind != "none" and tail_amp != 0.0:
                    f4 = obc.compute_pooled_4band_features(packed[None, :], np.zeros(idx_c.size, dtype=np.int64), idx_c)
                    if tail_kind == "gc_pm16_25":
                        eta = eta + float(tail_amp) * f4[:, 0]
                    elif tail_kind == "ww_pm16_25":
                        eta = eta + float(tail_amp) * f4[:, 1]
                    elif tail_kind == "gc_pm26_35":
                        eta = eta + float(tail_amp) * f4[:, 2]
                    elif tail_kind == "ww_pm26_35":
                        eta = eta + float(tail_amp) * f4[:, 3]
                eta -= float(np.max(eta))
                probs = np.exp(eta)
                probs /= float(np.sum(probs))
                picks = rng.choice(idx_c, size=events_per_tile, replace=True, p=probs)
                for off in picks.tolist():
                    ev_rows.append([ci, t_lo + off, tid, 0, 0, 1, 1, 1, 128, 16, 5, 5])

            np.savez_compressed(
                cache_dir / f"dev_eligibility_{cname}.npz",
                chrom=np.array(cname),
                chr_len=np.int64(chr_len),
                elig_e4_packed=np.packbits(e4_bits),
                elig_e4_imm31_packed=np.packbits(imm_bits),
            )
            asc = np.where(soft_m, bases_l[seq_c], bases_u[seq_c]).tobytes()
            fz.write(f">{cname}\n".encode("ascii"))
            for o in range(0, len(asc), 100_000):
                fz.write(asc[o : o + 100_000] + b"\n")
        fz.write(b">chr3\n" + b"TGCA" * 200 + b"\n")

    chrom_names_ev = list(DEV_CHROMS)
    if inject_sealed_chrom_in_events is not None:
        chrom_names_ev[0] = inject_sealed_chrom_in_events
    np.savez_compressed(
        cache_dir / "dev_events_common_contract.npz",
        chrom_names=np.array(chrom_names_ev),
        columns=np.array(list(obc.EXPECTED_EVENT_COLUMNS)),
        events=np.asarray(ev_rows, dtype=np.int64),
    )

    return {
        "cache_dir": cache_dir,
        "fasta_path": fasta_path,
        "opp_json_path": opp_json_path,
        "margins_json_path": margins_json_path,
    }


class TestBlindOuterBandCheck(unittest.TestCase):
    def test_01_zero_ast_asserts_and_loc_budget(self) -> None:
        script_path = REPO_ROOT / "investigations" / "tree_of_life" / "exp_a_blind_outer_band_check.py"
        test_path = Path(__file__).resolve()
        for p in (script_path, test_path):
            src_txt = p.read_text(encoding="utf-8")
            tree = ast.parse(src_txt, filename=str(p))
            asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(asserts, [], f"Found AST assert(s) in {p}: {asserts}")
        loc = len(script_path.read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(loc, 700, f"Script exceeds 700 LOC ceiling: {loc}")

        # Verify top-level imports NEVER import projector / power_waterfall / choice_lab
        tree = ast.parse(script_path.read_text(encoding="utf-8"))
        top_imports: list[str] = []
        for node in tree.body:
            if isinstance(node, ast.Import):
                top_imports.extend(a.name for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                top_imports.append(node.module)
        for mod in top_imports:
            self.assertNotIn("projector", mod)
            self.assertNotIn("power_waterfall", mod)
            self.assertNotIn("choice_lab", mod)

    def test_02_feature_exactness_rc_invariance_and_20col_parity(self) -> None:
        rng = np.random.default_rng(12345)
        code = rng.integers(0, 4, size=(4, pipe.SEG_LEN), dtype=np.uint8)
        soft = (rng.random((4, pipe.SEG_LEN)) < 0.15).astype(np.uint8)
        segs = code | (soft << np.uint8(3))
        e4 = rng.random((4, pipe.TILE_BP)) < 0.20
        e4[:, 0] = True
        imm = rng.random((4, pipe.TILE_BP)) < 0.70
        pwm = rng.normal(0.0, 0.2, size=(31, 4))
        pwm = 0.5 * (pwm + pwm[::-1, ::-1])

        lt, cp = np.nonzero(e4)
        f4 = obc.compute_pooled_4band_features(segs, lt, cp)
        # Brute-force reference for every candidate
        ref = np.zeros_like(f4)
        for idx in range(cp.size):
            t_i, j = int(lt[idx]), int(cp[idx])
            c = pipe.HALF_L + j
            seq = code[t_i]
            gc_b = ((seq == 1) | (seq == 2)).astype(np.float64)
            is_w = (seq == 0) | (seq == 3)
            is_s = (seq == 1) | (seq == 2)
            st = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
            ref[idx, 0] = (np.sum(gc_b[c - 25 : c - 15]) + np.sum(gc_b[c + 16 : c + 26])) / 20.0
            ref[idx, 1] = (np.sum(st[c - 25 : c - 16]) + np.sum(st[c + 16 : c + 25])) / 18.0
            ref[idx, 2] = (np.sum(gc_b[c - 35 : c - 25]) + np.sum(gc_b[c + 26 : c + 36])) / 20.0
            ref[idx, 3] = (np.sum(st[c - 35 : c - 26]) + np.sum(st[c + 26 : c + 35])) / 18.0
        self.assertLess(float(np.max(np.abs(f4 - ref))), 1e-14)

        # Reverse-complement invariance check
        rc_code = (3 - code[:, ::-1]).astype(np.uint8)
        rc_segs = rc_code | (soft[:, ::-1] << np.uint8(3))
        rc_cp = (pipe.TILE_BP - 1) - cp
        f4_rc = obc.compute_pooled_4band_features(rc_segs, lt, rc_cp)
        self.assertLess(float(np.max(np.abs(f4 - f4_rc))), 1e-14)

        # Exact <1e-14 parity of NuisanceOnlyTileSource vs pipe.build_order4_nuisance (20-col)
        src = obc.NuisanceOnlyTileSource(segs, e4, pwm, np.arange(4), tile_imm31_mask=imm)
        ch = next(src.iter_chunks(chunk_tiles=4))
        self.assertIsNone(ch.Z_chunk)
        self.assertIsNone(ch.X_pos_chunk)
        ref_x = np.vstack([
            pipe.build_order4_nuisance({"packed_seg": segs[t], "e4_mask": e4[t], "pwm_pm15": pwm, "imm31": imm[t]}, nuisance_dim=20)
            for t in range(4)
        ])
        self.assertLess(float(np.max(np.abs(ch.X_chunk - ref_x))), 1e-14)

    def test_03_synthetic_zero_tail_keep_20col_and_anti_leakage(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            fx = _build_synthetic_fixture(base, tail_kind="none", tail_amp=0.0, seed=101)
            out_json = base / "out_zero.json"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = obc.main([
                    "--mode", "synthetic-test",
                    "--cache-dir", str(fx["cache_dir"]),
                    "--fasta-path", str(fx["fasta_path"]),
                    "--opp-json", str(fx["opp_json_path"]),
                    "--margins-json", str(fx["margins_json_path"]),
                    "--out-json", str(out_json),
                    "--n-boot", "400",
                    "--seed", "202601",
                ])
            self.assertEqual(rc, 0)
            stdout_txt = buf.getvalue()
            stdout_obj = json.loads(stdout_txt)
            saved_obj = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(stdout_obj["decision"], "KEEP_20COL")
            self.assertEqual(saved_obj["decision"], "KEEP_20COL")
            self.assertFalse(saved_obj["real_dev_events_read"])
            self.assertEqual(set(saved_obj["bands"].keys()), set(obc.BAND_FEATURE_NAMES))
            for bname in obc.BAND_FEATURE_NAMES:
                self.assertTrue(saved_obj["bands"][bname]["within_margin"], f"Expected {bname} within margin")
            # Explicit anti-leakage check on stdout text AND parsed JSON
            obc.validate_anti_leakage_payload(stdout_obj)
            obc.validate_anti_leakage_payload(saved_obj)
            low_stdout = stdout_txt.lower()
            for forb in ("10.3", "harmonic", "spectral", "beta_f0", "z_f0", "or_hat", "pm16_20", "pm21_25", "pm26_30", "pm31_35", "raw_obs", "raw_pred"):
                self.assertNotIn(forb, low_stdout, f"Forbidden token {forb!r} leaked into stdout")

    def test_04_synthetic_planted_pm16_25_tail_triggers_add_cols(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            fx = _build_synthetic_fixture(base, tail_kind="gc_pm16_25", tail_amp=4.5, seed=202)
            out_json = base / "out_16_25.json"
            payload = obc.run_blind_check_from_paths(
                mode="synthetic-test",
                cache_dir=fx["cache_dir"], fasta_path=fx["fasta_path"],
                opp_json_path=fx["opp_json_path"], w22_report_path=None,
                margins_json_path=fx["margins_json_path"], out_json_path=out_json,
                receipt_path=None, n_boot=400, seed=202602,
            )
            self.assertEqual(payload["decision"], "ADD_OUTER_BAND_COLS")
            self.assertFalse(payload["bands"]["mean_gc_pm16_25"]["within_margin"])
            self.assertGreater(payload["bands"]["mean_gc_pm16_25"]["obs_minus_pred"], 0.02)
            self.assertFalse(payload["bands"]["mean_ww_ss_pm16_25"]["within_margin"])

    def test_05_synthetic_planted_pm26_35_tail_triggers_add_cols(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            fx = _build_synthetic_fixture(base, tail_kind="gc_pm26_35", tail_amp=4.5, seed=303)
            out_json = base / "out_26_35.json"
            payload = obc.run_blind_check_from_paths(
                mode="synthetic-test",
                cache_dir=fx["cache_dir"], fasta_path=fx["fasta_path"],
                opp_json_path=fx["opp_json_path"], w22_report_path=None,
                margins_json_path=fx["margins_json_path"], out_json_path=out_json,
                receipt_path=None, n_boot=400, seed=202603,
            )
            self.assertEqual(payload["decision"], "ADD_OUTER_BAND_COLS")
            self.assertFalse(payload["bands"]["mean_gc_pm26_35"]["within_margin"])
            self.assertGreater(payload["bands"]["mean_gc_pm26_35"]["obs_minus_pred"], 0.02)

    def test_06_anti_leakage_validator_rejects_forbidden_keys(self) -> None:
        valid = {
            "schema_version": obc.SCHEMA_VERSION, "mode": "synthetic-test", "generated_utc": "2026-12-29T00:00:00Z",
            "script_path": "x", "script_sha256": "abc", "git_head": "deadbeef", "margins_file_sha256": "def",
            "real_dev_events_read": False, "dev_chroms": list(DEV_CHROMS), "val_dev_sealed": True, "vault_final_sealed": True,
            "phase_blind_nuisance_only": True, "pooled_whole_period_only": True, "symmetric_bands_only": True,
            "nuisance_dim": 20, "n_events": 100, "n_tiles": 10, "n_blocks_100kb": 4, "n_boot": 200, "seed": 1,
            "nuisance_fit_diagnostics": {"converged": True, "n_iter": 2, "grad_max": 1e-11},
            "bands": {
                k: {"obs_minus_pred": 0.0, "ci95_low": -0.001, "ci95_high": 0.001, "se_block_boot": 0.0005, "margin_abs": 0.01, "within_margin": True}
                for k in obc.BAND_FEATURE_NAMES
            },
            "decision": "KEEP_20COL",
        }
        obc.validate_anti_leakage_payload(valid)

        bad_cases = [
            lambda d: d["bands"].__setitem__("mean_gc_pm16_20", d["bands"]["mean_gc_pm16_25"]),
            lambda d: d["bands"].__setitem__("left_gc_pm16_25", d["bands"]["mean_gc_pm16_25"]),
            lambda d: d.__setitem__("per_offset_gc", {"off_16": 0.01}),
            lambda d: d.__setitem__("beta_f0_10_3bp", 0.05),
            lambda d: d.__setitem__("phase_blind_nuisance_only", False),
            lambda d: d["bands"]["mean_gc_pm16_25"].__setitem__("raw_obs", 0.5),
            lambda d: d["nuisance_fit_diagnostics"].__setitem__("theta_hat", [0.0] * 20),
        ]
        for mutate in bad_cases:
            copy_d = json.loads(json.dumps(valid))
            mutate(copy_d)
            with self.assertRaises(obc.AntiLeakageViolationError):
                obc.validate_anti_leakage_payload(copy_d)

    def test_07_refuses_sealed_chroms_repeat_run_commit_gate_and_real_paths(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            # 1) Refuses VAL_DEV chr2 and VAULT_FINAL chr3 in events
            for sealed_chr in ("chr2", "chr3"):
                sub = base / f"sealed_{sealed_chr}"
                fx = _build_synthetic_fixture(sub, n_blocks_per_chr=3, tiles_per_block=2, events_per_tile=4, inject_sealed_chrom_in_events=sealed_chr, seed=404)
                with self.assertRaises(Exception):
                    obc.run_blind_check_from_paths(
                        mode="synthetic-test",
                        cache_dir=fx["cache_dir"], fasta_path=fx["fasta_path"],
                        opp_json_path=fx["opp_json_path"], w22_report_path=None,
                        margins_json_path=fx["margins_json_path"], out_json_path=sub / "out.json",
                        receipt_path=None, n_boot=200,
                    )

            # 2) Refuses repeat run once atomic O_CREAT|O_EXCL receipt exists
            sub2 = base / "receipt_test"
            fx2 = _build_synthetic_fixture(sub2, n_blocks_per_chr=4, tiles_per_block=2, events_per_tile=5, seed=505)
            rec_path = sub2 / "receipt.json"
            obc.run_blind_check_from_paths(
                mode="synthetic-test",
                cache_dir=fx2["cache_dir"], fasta_path=fx2["fasta_path"],
                opp_json_path=fx2["opp_json_path"], w22_report_path=None,
                margins_json_path=fx2["margins_json_path"], out_json_path=sub2 / "out1.json",
                receipt_path=rec_path, n_boot=200,
            )
            self.assertTrue(rec_path.is_file())
            with self.assertRaises(obc.OuterBandRepeatRunError):
                obc.run_blind_check_from_paths(
                    mode="synthetic-test",
                    cache_dir=fx2["cache_dir"], fasta_path=fx2["fasta_path"],
                    opp_json_path=fx2["opp_json_path"], w22_report_path=None,
                    margins_json_path=fx2["margins_json_path"], out_json_path=sub2 / "out2.json",
                    receipt_path=rec_path, n_boot=200,
                )

            # 3) Refuses real-dev-once without valid committed SHA
            with self.assertRaises(obc.OuterBandCommitGateError):
                obc.verify_committed_clean_head("0000000")
            with self.assertRaises(obc.OuterBandCommitGateError):
                obc.verify_committed_clean_head("")

            # 4) Refuses real paths inside synthetic-test mode
            with self.assertRaises(obc.OuterBandInputError):
                obc._enforce_synthetic_path_isolation([obc.CANONICAL_CACHE_DIR])
            with self.assertRaises(obc.OuterBandInputError):
                obc._enforce_synthetic_path_isolation([obc.CANONICAL_REAL_RECEIPT_JSON])

            # 5) Refuses margins JSON with real_dev_events_read == True
            bad_m = base / "bad_margins.json"
            bad_m.write_text(json.dumps({
                "real_dev_events_read": True,
                "pre_set_margins": {k: {"margin_abs": 0.01} for k in obc.BAND_FEATURE_NAMES},
            }), encoding="utf-8")
            with self.assertRaises(obc.OuterBandInputError):
                obc.load_margins_json(bad_m)

    def test_08_not_significant_but_wide_ci_fails_margin_check(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            fx = _build_synthetic_fixture(base, n_blocks_per_chr=4, tiles_per_block=2, events_per_tile=4, tail_kind="none", seed=606)
            # Ultra-tight margin smaller than sampling SE: point estimate near 0, yet CI reaches outside!
            tight_m = base / "tight_margins.json"
            tight_m.write_text(json.dumps({
                "real_dev_events_read": False,
                "pre_set_margins": {k: {"margin_abs": 0.0001} for k in obc.BAND_FEATURE_NAMES},
            }), encoding="utf-8")
            payload = obc.run_blind_check_from_paths(
                mode="synthetic-test",
                cache_dir=fx["cache_dir"], fasta_path=fx["fasta_path"],
                opp_json_path=fx["opp_json_path"], w22_report_path=None,
                margins_json_path=tight_m, out_json_path=base / "out_tight.json",
                receipt_path=None, n_boot=300, seed=202606,
            )
            self.assertEqual(payload["decision"], "ADD_OUTER_BAND_COLS")

    def test_09_planted_ww_ss_tails_and_zero_drop_refusal(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            for tk, band_k, sd in (("ww_pm16_25", "mean_ww_ss_pm16_25", 707), ("ww_pm26_35", "mean_ww_ss_pm26_35", 808)):
                sub = base / tk
                fx = _build_synthetic_fixture(sub, tail_kind=tk, tail_amp=4.0, seed=sd)
                payload = obc.run_blind_check_from_paths(
                    mode="synthetic-test",
                    cache_dir=fx["cache_dir"], fasta_path=fx["fasta_path"],
                    opp_json_path=fx["opp_json_path"], w22_report_path=None,
                    margins_json_path=fx["margins_json_path"], out_json_path=sub / "out.json",
                    receipt_path=None, n_boot=300, seed=202609,
                )
                self.assertEqual(payload["decision"], "ADD_OUTER_BAND_COLS")
                self.assertFalse(payload["bands"][band_k]["within_margin"])
                self.assertGreater(payload["bands"][band_k]["obs_minus_pred"], 0.03)

            # Corrupt one event center to a non-E4 offset -> must refuse with ZERO-DROP VIOLATION
            sub_drop = base / "drop_test"
            fx_d = _build_synthetic_fixture(sub_drop, n_blocks_per_chr=3, tiles_per_block=2, events_per_tile=4, seed=909)
            ev_p = fx_d["cache_dir"] / "dev_events_common_contract.npz"
            with np.load(ev_p, allow_pickle=False) as d:
                ev_arr = d["events"].copy()
                cn_arr = d["chrom_names"].copy()
                col_arr = d["columns"].copy()
            # Find a non-E4 offset in the first event's tile
            ci0, tid0 = int(ev_arr[0, 0]), int(ev_arr[0, 2])
            el_p = fx_d["cache_dir"] / f"dev_eligibility_{DEV_CHROMS[ci0]}.npz"
            with np.load(el_p, allow_pickle=False) as ef:
                bits = np.unpackbits(ef["elig_e4_packed"])[: int(ef["chr_len"].item())].astype(bool)
            non_e4 = np.flatnonzero(~bits[tid0 * 500 : (tid0 + 1) * 500])
            self.assertGreater(non_e4.size, 0)
            ev_arr[0, 1] = tid0 * 500 + int(non_e4[0])
            np.savez_compressed(ev_p, chrom_names=cn_arr, columns=col_arr, events=ev_arr)
            with self.assertRaises(obc.OuterBandInputError):
                obc.run_blind_check_from_paths(
                    mode="synthetic-test",
                    cache_dir=fx_d["cache_dir"], fasta_path=fx_d["fasta_path"],
                    opp_json_path=fx_d["opp_json_path"], w22_report_path=None,
                    margins_json_path=fx_d["margins_json_path"], out_json_path=sub_drop / "out.json",
                    receipt_path=None, n_boot=200,
                )

    def test_10_runtime_subprocess_never_invokes_projector_or_imports_power_waterfall(self) -> None:
        import subprocess
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            fx = _build_synthetic_fixture(base, n_blocks_per_chr=3, tiles_per_block=2, events_per_tile=5, seed=1010)
            out_j = base / "sub_out.json"
            code = (
                "import sys\n"
                "sys.path.insert(0, %r)\n"
                "from investigations.tree_of_life import exp_a_order4_pipeline as pipe\n"
                "from investigations.tree_of_life.choice_lab import projector as cproj\n"
                "def _forbid(*a, **kw):\n"
                "    raise RuntimeError('FORBIDDEN_HARMONIC_CALL')\n"
                "pipe.build_order4_projectors = _forbid\n"
                "cproj.BatchProjector = _forbid\n"
                "from investigations.tree_of_life import exp_a_blind_outer_band_check as m\n"
                "m.main(['--mode','synthetic-test','--cache-dir',%r,'--fasta-path',%r,'--opp-json',%r,'--margins-json',%r,'--out-json',%r,'--n-boot','200'])\n"
                "bad = [k for k in sys.modules if 'power_waterfall' in k]\n"
                "sys.exit(2 if bad else 0)\n"
            ) % (str(REPO_ROOT), str(fx["cache_dir"]), str(fx["fasta_path"]), str(fx["opp_json_path"]), str(fx["margins_json_path"]), str(out_j))
            proc = subprocess.run([sys.executable, "-O", "-c", code], capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, f"Subprocess failed/leaked import: {proc.stderr}")

    def test_11_calibrated_margins_json_integrity(self) -> None:
        mp = obc.CANONICAL_MARGINS_JSON
        if not mp.is_file():
            self.skipTest("Margins JSON not generated yet.")
        margins, _ = obc.load_margins_json(mp)
        self.assertEqual(set(margins.keys()), set(obc.BAND_FEATURE_NAMES))
        raw = json.loads(mp.read_text(encoding="utf-8"))
        self.assertFalse(raw["real_dev_events_read"])
        self.assertTrue(raw["val_dev_sealed"])
        self.assertTrue(raw["vault_final_sealed"])
        live_sha = tg.sha256_file(REPO_ROOT / "investigations" / "tree_of_life" / "exp_a_blind_outer_band_check.py")
        self.assertEqual(raw["script_sha256"], live_sha)
        for dv in raw["threshold_derivations"].values():
            self.assertGreaterEqual(dv["bracket_pass_ge80"]["col5_pass_rate"], 0.80)
            self.assertLess(dv["bracket_fail_lt80"]["col5_pass_rate"], 0.80)


if __name__ == "__main__":
    unittest.main()
