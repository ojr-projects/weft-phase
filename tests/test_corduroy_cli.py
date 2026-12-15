"""Unit and CLI tests for the pruned three-pillar Corduroy Python API and CLI."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
import numpy as np

import corduroy
from corduroy import cli


class TestCorduroyPublicSurfaceAndCLI(unittest.TestCase):
    def test_public_all_and_experimental_split(self) -> None:
        expected = {
            "__version__",
            "run_mapfree_scan",
            "expand_win147_to_win501",
            "TranslationalIndex",
            "run_translational_scan",
            "compare_translational_pair",
            "run_structural_decomposition",
            "compare_decomposition_pair",
            "run_dyad_overlay",
            "check_dyad_symmetry",
            "experimental",
        }
        self.assertEqual(set(corduroy.__all__), expected)
        self.assertNotIn("fit_heteroscedastic_gmm", corduroy.__all__)
        for name in corduroy.__all__:
            self.assertFalse(name.endswith("_rs"), f"Unexpected low-level symbol in __all__: {name}")
        self.assertTrue(callable(corduroy.experimental.fit_heteroscedastic_gmm))
        self.assertTrue(callable(corduroy.run_dyad_overlay))
        self.assertTrue(callable(corduroy.check_dyad_symmetry))

    def test_cli_demo_scan_translational_and_decompose(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            rng = np.random.default_rng(77)
            length = 1_100_000
            arr = rng.choice(np.array(list("ACGT")), size=length)
            fa_path = root / "synth.fa"
            fa_path.write_text(f">chr1\n{''.join(arr.tolist())}\n", encoding="ascii")

            ev_a = np.arange(500, length - 500, 450, dtype=np.int64)
            ev_b = np.arange(650, length - 500, 900, dtype=np.int64)
            bed_a = root / "a.bed"
            bed_b = root / "b.bed"
            bed_a.write_text(
                "".join(f"chr1\t{int(p)}\t{int(p) + 1}\tS{i % 12}\n" for i, p in enumerate(ev_a)),
                encoding="ascii",
            )
            bed_b.write_text(
                "".join(f"chr1\t{int(p)}\t{int(p) + 1}\n" for p in ev_b),
                encoding="ascii",
            )

            demo_json = root / "demo.json"
            cli.main(["demo", "--out-json", str(demo_json)])
            demo_d = json.loads(demo_json.read_text(encoding="utf-8"))
            self.assertIn("A1", demo_d)
            self.assertIn("Q1", demo_d)

            scan_json = root / "scan.json"
            cli.main(
                [
                    "scan",
                    "--fasta", str(fa_path),
                    "--events", str(bed_a),
                    "--n-perm", "49",
                    "--n-boot", "49",
                    "--out-json", str(scan_json),
                ]
            )
            self.assertIn("A1", json.loads(scan_json.read_text(encoding="utf-8")))

            tr_json = root / "tr.json"
            cli.main(
                [
                    "translational",
                    "--fasta", str(fa_path),
                    "--events", str(bed_a),
                    "--n-perm", "49",
                    "--n-boot", "49",
                    "--out-json", str(tr_json),
                ]
            )
            tr_d = json.loads(tr_json.read_text(encoding="utf-8"))
            self.assertIn("p_coh_core_minus_flank", tr_d["q1"])
            self.assertNotIn("call", tr_d["q1"])
            self.assertNotIn("q2", tr_d)
            self.assertNotIn("q4", tr_d)

            pair_json = root / "tr_pair.json"
            cli.main(
                [
                    "translational",
                    "--fasta", str(fa_path),
                    "--events", str(bed_a),
                    "--compare", str(bed_b),
                    "--n-perm", "49",
                    "--n-boot", "49",
                    "--out-json", str(pair_json),
                ]
            )
            self.assertIn("p_coh_cmf_diff", json.loads(pair_json.read_text(encoding="utf-8")))

            dec_json = root / "dec.json"
            cli.main(
                [
                    "decompose",
                    "--fasta", str(fa_path),
                    "--events", str(bed_a),
                    "--group-col", "3",
                    "--n-perm", "29",
                    "--donor-n-perm", "49",
                    "--out-json", str(dec_json),
                ]
            )
            dec_d = json.loads(dec_json.read_text(encoding="utf-8"))
            self.assertEqual(dec_d["donor_summary"]["n_donors"], 12)
            self.assertIn("macro_blocks", dec_d)


if __name__ == "__main__":
    unittest.main()
