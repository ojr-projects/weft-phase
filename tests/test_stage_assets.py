import gzip
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import investigations.stage_corduroy_split_assets as stage_mod


class _DummyLiftOver:
    def __init__(self, _chain_path: str) -> None:
        pass

    def convert_coordinate(self, chrom: str, pos0: int):
        return [(chrom, int(pos0), "+", 1.0)]


class TestStageAssets(unittest.TestCase):
    def test_stage_mnase_synthetic_wig_end_to_end(self) -> None:
        """Exercise stage_mnase_for_split end-to-end on synthetic fixedStep wig (zero held-out reads)."""
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            raw_dir = tmp / "raw"
            staged_dir = tmp / "staged"
            raw_dir.mkdir(parents=True, exist_ok=True)
            wig_gz = raw_dir / "GSE36979_mnase_mids_combined_147.wig.gz"

            # fixedStep wig mixing VAULT_FINAL (chr2), VAL_DEV (chr4), and DEV (chr1):
            # On chr1: pos0=499 (score 5.0) & pos0=549 (score 9.0) collide < 147 bp;
            # pos0=709 (score 6.0) is 160 bp from 549 (collides under D_min_bp=200 from CP0, not 147);
            # pos0=799 (score 4.0) is 250 bp from 549 (>= 200 bp, retained).
            lines = [
                "fixedStep chrom=chr2 start=500 step=1",
                "9.5",
                "fixedStep chrom=chr4 start=500 step=1",
                "9.5",
                "fixedStep chrom=chr1 start=500 step=1",
                "5.0",
                "fixedStep chrom=chr1 start=550 step=1",
                "9.0",
                "fixedStep chrom=chr1 start=710 step=1",
                "6.0",
                "fixedStep chrom=chr1 start=800 step=1",
                "4.0",
            ]
            with gzip.open(wig_gz, "wt", encoding="ascii") as fh:
                fh.write("\n".join(lines) + "\n")

            hg38_seqs = {"chr1": "A" * 1200}
            win147_ok = {"chr1": np.ones(1200, dtype=bool)}

            with (
                patch.object(stage_mod, "RAW_DIR", raw_dir),
                patch.object(stage_mod, "STAGED_DIR", staged_dir),
                patch.object(stage_mod, "_download", side_effect=lambda _u, dst: dst),
                patch("pyliftover.LiftOver", _DummyLiftOver),
            ):
                out_tsv = stage_mod.stage_mnase_for_split("DEV", ("chr1",), hg38_seqs, win147_ok)

            self.assertEqual(out_tsv, staged_dir / "human_gse36979_mnase_dev_dyads.tsv.gz")
            self.assertTrue(out_tsv.exists())
            with gzip.open(out_tsv, "rt", encoding="ascii") as fh:
                rows = [line.strip() for line in fh if line.strip()]
            self.assertEqual(
                rows,
                [
                    "chrom\tpos0\tscore",
                    "chr1\t549\t9.0000",
                    "chr1\t799\t4.0000",
                ],
            )


if __name__ == "__main__":
    unittest.main()
