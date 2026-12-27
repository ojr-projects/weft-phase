"""Safeguard and coordinate-contract tests for Tree-of-Life Stage-0 (must pass under `python -O`)."""
from __future__ import annotations

import hashlib
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "investigations" / "tree_of_life"))

import tol_guard as tg


def _valid_record() -> dict:
    return {
        "ref_sha256": hashlib.sha256(b"ref").hexdigest(),
        "sample_id": "ND58-83",
        "chrom": "chr1",
        "start": 100,
        "end": 109,
        "strand": "+",
        "anchor_half_bp": 208,
        "local_seq_sha256": hashlib.sha256(b"local").hexdigest(),
        "paired_end_id": "ev_001",
        "ancestral_event_id": "anc_001",
        "family": "Mu",
        "orig_block_id": "chr1:0-1000000",
    }


class TestTolLocksAndGuards(unittest.TestCase):
    def test_real_locks_pass(self) -> None:
        out = tg.enforce_tol_locks()
        self.assertEqual(out["legacy"]["mode"], "DEV_ONLY")
        self.assertEqual(out["tol"]["mode"], "STAGE0_METADATA_AND_DEV_ONLY")
        for track in ("exp_a_maize_mu", "exp_b_paramecium_ies", "cal_c1_trna", "cal_c2_introners"):
            tg.enforce_tol_locks(track=track)

    def test_tampered_locks_refused(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            leg = tdp / "legacy.json"
            tol = tdp / "tol.json"
            real_leg = json.loads(tg.LEGACY_LOCK_PATH.read_text(encoding="utf-8"))
            real_tol = json.loads(tg.TOL_LOCK_PATH.read_text(encoding="utf-8"))

            bad_leg = dict(real_leg, val_dev_sealed=False)
            leg.write_text(json.dumps(bad_leg), encoding="utf-8")
            tol.write_text(json.dumps(real_tol), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(leg, tol)

            bad_leg2 = dict(real_leg, vault_final_sealed=False)
            leg.write_text(json.dumps(bad_leg2), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(leg, tol)

            bad_leg3 = dict(real_leg, mode="UNLOCKED")
            leg.write_text(json.dumps(bad_leg3), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(leg, tol)

            leg.write_text(json.dumps(real_leg), encoding="utf-8")
            bad_tol = json.loads(json.dumps(real_tol))
            bad_tol["tracks"]["exp_a_maize_mu"]["vault_final_sealed"] = False
            tol.write_text(json.dumps(bad_tol), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(leg, tol, track="exp_a_maize_mu")

            bad_tol2 = json.loads(json.dumps(real_tol))
            bad_tol2["mode"] = "VAULT_OPEN"
            tol.write_text(json.dumps(bad_tol2), encoding="utf-8")
            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(leg, tol)

            with self.assertRaises(RuntimeError):
                tg.enforce_tol_locks(tg.LEGACY_LOCK_PATH, tg.TOL_LOCK_PATH, track="nonexistent_track")

    def test_frozen_corduroy_so_sha256(self) -> None:
        digest = tg.check_frozen_corduroy_so()
        self.assertEqual(digest, tg.EXPECTED_CORDUROY_SO_SHA256)

    def test_split_guard_refuses_sealed_and_unknown(self) -> None:
        dev = {"chr1", "chr3"}
        sealed = {"chr2", "chr10"}
        tg.guard_split_assignment("chr1", dev, sealed)
        with self.assertRaises(RuntimeError):
            tg.guard_split_assignment("chr2", dev, sealed)
        with self.assertRaises(RuntimeError):
            tg.guard_split_assignment("chr9", dev, sealed)
        with self.assertRaises(ValueError):
            tg.guard_split_assignment("", dev, sealed)


class TestVirtualEmptySiteAndCoordinates(unittest.TestCase):
    def _insert_with_tsd(self, host: str, pos: int, d: int, te: str) -> tuple[str, int, int]:
        tsd = host[pos : pos + d]
        chrom = host[: pos + d] + te + tsd + host[pos + d :]
        s = pos + d
        e = s + len(te)
        return chrom, s, e

    def test_odd_tsd_maize_mu_d9_inverse_and_revcomp(self) -> None:
        host = "ACGTACCTGGAATTCCGCTAGCATGCTAGCATGCATGCGTTAAACCCGGAATTCCAGCTG"
        te = "GAGATAATGGCATCGATCGTTAA"
        pos, d = 20, 9
        chrom, s, e = self._insert_with_tsd(host, pos, d, te)

        fwd = tg.reconstruct_virtual_empty_site(chrom, s, e, d)
        self.assertEqual(fwd["pre_seq"], host)
        self.assertEqual(fwd["target_start"], pos)
        self.assertEqual(fwd["target_end"], pos + d)
        self.assertEqual(fwd["anchor_half_bp"], 2 * (pos + 4))
        self.assertFalse(fwd["is_half"])
        self.assertEqual(fwd["left_index"], pos + 4)

        rc_chrom = tg.revcomp(chrom)
        n = len(chrom)
        rc_s = n - e
        rc_e = n - s
        rev = tg.reconstruct_virtual_empty_site(rc_chrom, rc_s, rc_e, d)
        self.assertEqual(rev["pre_seq"], tg.revcomp(host))
        # Exact reverse-complement conjugacy of the half-bp center:
        self.assertEqual(rev["anchor_half_bp"], 2 * (len(host) - 1) - fwd["anchor_half_bp"])

    def test_even_tsd_ta_d2_and_hat_d8_half_integer(self) -> None:
        host = "GGCCTTAAGCATCGATCGATCGATAGCATCGATCG"
        for pos, d, te in ((6, 2, "CAGTGTGAAA"), (12, 8, "TAGGGGGTTTTCCCC")):
            chrom, s, e = self._insert_with_tsd(host, pos, d, te)
            fwd = tg.reconstruct_virtual_empty_site(chrom, s, e, d)
            self.assertEqual(fwd["pre_seq"], host)
            self.assertTrue(fwd["is_half"])
            self.assertEqual(fwd["anchor_half_bp"], 2 * pos + d - 1)
            self.assertEqual(fwd["left_index"], pos + (d // 2) - 1)

            rc_chrom = tg.revcomp(chrom)
            n = len(chrom)
            rev = tg.reconstruct_virtual_empty_site(rc_chrom, n - e, n - s, d)
            self.assertEqual(rev["pre_seq"], tg.revcomp(host))
            self.assertEqual(rev["anchor_half_bp"], 2 * (len(host) - 1) - fwd["anchor_half_bp"])

    def test_one_bp_shift_and_edge_and_mismatch(self) -> None:
        host = "A" * 10 + "CGTTAGCAT" + "G" * 10
        chrom, s, e = self._insert_with_tsd(host, 10, 9, "TTTTTT")
        base = tg.reconstruct_virtual_empty_site(chrom, s, e, 9)
        chrom2, s2, e2 = self._insert_with_tsd(host, 11, 9, "TTTTTT")
        shifted = tg.reconstruct_virtual_empty_site(chrom2, s2, e2, 9)
        self.assertEqual(shifted["anchor_half_bp"] - base["anchor_half_bp"], 2)

        with self.assertRaises(ValueError):
            tg.reconstruct_virtual_empty_site(chrom, 3, 10, 9)
        with self.assertRaises(ValueError):
            tg.reconstruct_virtual_empty_site(chrom, s, len(chrom) - 3, 9)
        bad_chrom = chrom[:e] + "A" + chrom[e + 1 :]
        with self.assertRaises(ValueError):
            tg.reconstruct_virtual_empty_site(bad_chrom, s, e, 9, require_exact_tsd=True)
        soft = tg.reconstruct_virtual_empty_site(bad_chrom, s, e, 9, require_exact_tsd=False)
        self.assertFalse(soft["tsd_match"])


class TestEventRecordAndJitter(unittest.TestCase):
    def test_validate_event_record(self) -> None:
        rec = _valid_record()
        tg.validate_event_record(rec)

        for key in tg.REQUIRED_EVENT_FIELDS:
            bad = dict(rec)
            del bad[key]
            with self.assertRaises(ValueError):
                tg.validate_event_record(bad)

        bad_coords = dict(rec, start=50, end=49)
        with self.assertRaises(ValueError):
            tg.validate_event_record(bad_coords)

        bad_strand = dict(rec, strand="?")
        with self.assertRaises(ValueError):
            tg.validate_event_record(bad_strand)

        bad_hash = dict(rec, ref_sha256="not_a_hash")
        with self.assertRaises(ValueError):
            tg.validate_event_record(bad_hash)

    def test_phase_jitter_retention_identities(self) -> None:
        z = tg.phase_jitter_retention([0.0], [1.0])
        self.assertAlmostEqual(z["amplitude_retention"], 1.0, places=12)
        self.assertAlmostEqual(z["power_retention"], 1.0, places=12)
        self.assertAlmostEqual(z["phase_shift_deg"], 0.0, places=12)

        # Fixed +1 bp shift rotates phase by +360/10.3 deg without attenuation
        s1 = tg.phase_jitter_retention([1.0], [1.0], freq=1.0 / 10.3)
        self.assertAlmostEqual(s1["amplitude_retention"], 1.0, places=12)
        self.assertAlmostEqual(s1["phase_shift_deg"], 360.0 / 10.3, places=9)

        # Symmetric +/-k bp uniform mixture matches the exact Dirichlet kernel:
        # positive (0 deg phase) for k=1..4, sign-inverted sidelobe (pi rad) at k=5 (width 11 > 10.3 bp).
        for k in (1, 2, 3, 4, 5):
            offs = list(range(-k, k + 1))
            n_pts = len(offs)
            res = tg.phase_jitter_retention(offs, [1.0] * n_pts, freq=1.0 / 10.3)
            dirichlet = math.sin(math.pi * n_pts / 10.3) / (n_pts * math.sin(math.pi / 10.3))
            self.assertAlmostEqual(res["amplitude_retention"], abs(dirichlet), places=12)
            expected_phase = 0.0 if dirichlet >= 0.0 else math.pi
            self.assertAlmostEqual(abs(res["phase_shift_rad"]), expected_phase, places=12)
            self.assertAlmostEqual(res["power_retention"], dirichlet ** 2, places=12)

        # Known half-period cancellation
        hp = tg.phase_jitter_retention([0.0, 5.15], [1.0, 1.0], freq=1.0 / 10.3)
        self.assertAlmostEqual(hp["amplitude_retention"], 0.0, places=12)
        self.assertAlmostEqual(hp["power_retention"], 0.0, places=12)

        # Compare Gaussian formula to discrete approximation on wide grid
        sigma = 2.0
        offs = [i * 0.25 for i in range(-40, 41)]
        wts = [math.exp(-0.5 * (x / sigma) ** 2) for x in offs]
        res_g = tg.phase_jitter_retention(offs, wts, freq=1.0 / 10.3)
        expected = math.exp(-2.0 * (math.pi ** 2) * (sigma ** 2) / (10.3 ** 2))
        self.assertAlmostEqual(res_g["amplitude_retention"], expected, places=4)


if __name__ == "__main__":
    unittest.main()
