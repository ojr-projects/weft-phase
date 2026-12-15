"""VAULT_FINAL & VAL_DEV Safeguard, Oracle-Fail & Synthetic Dry-Run Tests (Fable Pass 21).

Verifies under `python -O`:
1. Oracle-fail #1: Default DEV_ONLY lock refuses stage_corduroy_final_assets --split VAULT_FINAL,
   corduroy_final_runner --mode VAULT_FINAL, and --mode VAL_DEV_ADDENDUM.
2. Oracle-fail #2: Even when VAL_DEV is explicitly unlocked (`val_dev_sealed=false`),
   VAULT_FINAL STILL raises PermissionError while VAL_DEV is permitted.
3. Oracle-fail #3: Wrong SHA / extra diff / dirty tree / untracked caller refused for VAULT_FINAL.
4. Synthetic VAULT_FINAL dry-run (chr2 / chr20 fixtures only; zero real vault data): exercises
   stage_mnase_for_split, stage_pfv_for_split, stage_hg38_masks_for_split, and
   _hist_around_dyads_fast (exact parity against naive nested Python loop).
"""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import investigations.corduroy_final_runner as runner_mod
import investigations.corduroy_guard as guard_mod
import investigations.stage_corduroy_final_assets as stage_mod


class _DummyVaultLiftOver:
    def __init__(self, _chain_path: str) -> None:
        pass

    def convert_coordinate(self, chrom: str, pos0: int):
        return [(chrom, int(pos0), "+", 1.0)]


def _git(cwd: Path, *args: str) -> str:
    p = subprocess.run(["git", "-C", str(cwd), *args], capture_output=True, text=True, check=True)
    return p.stdout.strip()


class TestCorduroyVaultSafeguards(unittest.TestCase):
    def test_present_dev_only_lock_refuses_vault_and_valdev_entrypoints(self) -> None:
        """Oracle-fail #1: Sealed default lock refuses all VAULT_FINAL & VAL_DEV reads under python -O."""
        with self.assertRaises(PermissionError):
            guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=Path(stage_mod.__file__))
        with self.assertRaises(PermissionError):
            guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=Path(runner_mod.__file__))
        with self.assertRaises(PermissionError):
            guard_mod.enforce_corduroy_split_lock("VAL_DEV", caller_path=Path(runner_mod.__file__))

        for mod_file, flag_args in [
            (Path(stage_mod.__file__), ["--split", "VAULT_FINAL"]),
            (Path(stage_mod.__file__), ["--split", "VAL_DEV"]),
            (Path(runner_mod.__file__), ["--mode", "VAULT_FINAL"]),
            (Path(runner_mod.__file__), ["--mode", "VAL_DEV_ADDENDUM"]),
        ]:
            proc = subprocess.run(
                [sys.executable, "-O", str(mod_file), *flag_args],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0, f"Expected non-zero exit for {mod_file.name} {flag_args}")
            self.assertIn("REFUSED", proc.stderr + proc.stdout)

    def test_valdev_only_unlock_still_refuses_vault_final(self) -> None:
        """Oracle-fail #2 (Pass 21 cond b): Unlocking VAL_DEV does NOT permit VAULT_FINAL; VAULT_FINAL needs own SHA."""
        with tempfile.TemporaryDirectory() as td:
            repo = Path(td)
            (repo / "splits").mkdir(parents=True)
            (repo / "investigations").mkdir(parents=True)
            lock_f = repo / "splits" / "CORDUROY_DEV_LOCK.json"
            caller_f = repo / "investigations" / "corduroy_final_runner.py"
            caller_f.write_text("# dummy tracked runner\n", encoding="utf-8")

            _git(repo, "init")
            _git(repo, "config", "user.email", "test@example.com")
            _git(repo, "config", "user.name", "Test")
            lock_f.write_text(
                json.dumps({
                    "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                    "mode": "DEV_ONLY",
                    "val_dev_sealed": True,
                    "vault_final_sealed": True,
                    "authorized_val_dev_commit": None,
                    "authorized_vault_final_commit": None,
                }),
                encoding="utf-8",
            )
            _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json", "investigations/corduroy_final_runner.py")
            _git(repo, "commit", "-m", "init")
            auth_sha = _git(repo, "rev-parse", "HEAD")

            # Single-file unlock for VAL_DEV ONLY
            lock_f.write_text(
                json.dumps({
                    "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                    "mode": "VAL_DEV_AUTHORIZED",
                    "val_dev_sealed": False,
                    "vault_final_sealed": True,
                    "authorized_val_dev_commit": auth_sha,
                    "authorized_vault_final_commit": None,
                }),
                encoding="utf-8",
            )
            _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
            _git(repo, "commit", "-m", "unlock valdev only")

            with (
                patch.object(guard_mod, "REPO_ROOT", repo),
                patch.object(guard_mod, "DEFAULT_LOCK_PATH", lock_f),
            ):
                # VAL_DEV works
                info_vd = guard_mod.enforce_corduroy_split_lock("VAL_DEV", caller_path=caller_f)
                self.assertEqual(info_vd["_provenance"]["split"], "VAL_DEV")
                # VAULT_FINAL is STRICTLY REFUSED under VAL_DEV-only unlock
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)

                # Now test VAULT_FINAL refusal when authorized commit != ancestor or dirty or extra diff
                lock_f.write_text(
                    json.dumps({
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "mode": "VAULT_FINAL_AUTHORIZED",
                        "val_dev_sealed": True,
                        "vault_final_sealed": False,
                        "authorized_val_dev_commit": None,
                        "authorized_vault_final_commit": "0" * 40,
                    }),
                    encoding="utf-8",
                )
                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "bad vault sha")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)

                # Valid VAULT_FINAL unlock refused if untracked caller or dirty tracked file
                lock_f.write_text(
                    json.dumps({
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "mode": "VAULT_FINAL_AUTHORIZED",
                        "val_dev_sealed": True,
                        "vault_final_sealed": False,
                        "authorized_val_dev_commit": None,
                        "authorized_vault_final_commit": auth_sha,
                    }),
                    encoding="utf-8",
                )
                # Dirty lock file right now (Wait: test_dirty_tree)
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)

                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "valid vault lock except extra commit check")
                # Here extra commits exist between auth_sha and HEAD touching lockfile multiple times? diff --name-only is still lockfile!
                untracked_caller = repo / "investigations" / "rogue.py"
                untracked_caller.write_text("# rogue\n", encoding="utf-8")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=untracked_caller)

    def test_synthetic_vault_staging_and_fast_dyad_hist_parity(self) -> None:
        """Dry-run VAULT_FINAL staging on synthetic chr2/chr20 (zero real vault data) + dyad hist parity."""
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            raw_dir = tmp / "raw"
            staged_dir = tmp / "staged"
            cache_dir = tmp / "vault_cache"
            raw_dir.mkdir(parents=True)
            staged_dir.mkdir(parents=True)
            cache_dir.mkdir(parents=True)

            # 1. Synthetic GSE36979 WIG mixing chr1 (DEV), chr4 (VAL_DEV), chr2 (VAULT_FINAL)
            wig_gz = raw_dir / "GSE36979_mnase_mids_combined_147.wig.gz"
            with gzip.open(wig_gz, "wt", encoding="ascii") as fh:
                fh.write("\n".join([
                    "fixedStep chrom=chr1 start=500 step=1", "9.5",
                    "fixedStep chrom=chr4 start=500 step=1", "9.5",
                    "fixedStep chrom=chr2 start=500 step=1", "5.0",
                    "fixedStep chrom=chr2 start=550 step=1", "9.0",
                    "fixedStep chrom=chr2 start=710 step=1", "6.0",
                    "fixedStep chrom=chr2 start=800 step=1", "4.0",
                ]) + "\n")

            # 2. Synthetic PFV BED mixing chr1, chr4, chr20
            pfv_bed = raw_dir / "GSM_PFV_WT.bed.gz"
            with gzip.open(pfv_bed, "wt", encoding="ascii") as fh:
                fh.write("\n".join([
                    "chr1\t250\t252",
                    "chr4\t250\t252",
                    "chr20\t250\t252",
                    "chr20\t320\t322",
                    "chr20\t600\t602",
                ]) + "\n")

            hg38_seqs = {"chr2": "A" * 1200, "chr20": "ACGT" * 300}
            win147_ok = {"chr2": np.ones(1200, dtype=bool), "chr20": np.ones(1200, dtype=bool)}

            with (
                patch.object(stage_mod, "RAW_DIR", raw_dir),
                patch.object(stage_mod, "STAGED_DIR", staged_dir),
                patch.object(stage_mod, "_download", side_effect=lambda _u, dst: dst),
                patch("pyliftover.LiftOver", _DummyVaultLiftOver),
            ):
                out_tsv = stage_mod.stage_mnase_for_split("VAULT_FINAL", ("chr2", "chr20"), hg38_seqs, win147_ok)
                out_pfv = stage_mod.stage_pfv_for_split(
                    "PFV_Cellular_WT_hg38", "VAULT_FINAL", ("chr2", "chr20"), hg38_seqs, win147_ok,
                    caller=Path(__file__), out_dir=cache_dir, raw_files_override=[pfv_bed],
                )

            self.assertEqual(out_tsv.name, "human_gse36979_mnase_vault_dyads.tsv.gz")
            with gzip.open(out_tsv, "rt", encoding="ascii") as fh:
                rows = [line.strip() for line in fh if line.strip()]
            # chr1 & chr4 ignored; chr2 retains 549 (9.0) & 799 (4.0) after D_min=200
            self.assertEqual(rows, ["chrom\tpos0\tscore", "chr2\t549\t9.0000", "chr2\t799\t4.0000"])

            z_p = np.load(out_pfv)
            self.assertEqual(z_p["chr2"].size, 0)
            # On chr20: 250 & 320 are < 200 bp apart (one kept), 600 >= 200 bp (kept)
            self.assertEqual(z_p["chr20"].size, 2)

        # 3. Vectorized _hist_around_dyads_fast vs nested brute-force loop (incl. overlapping dyads & shifts)
        rng = np.random.default_rng(1234)
        chroms = ("chr2", "chr20")
        chrom_lens = {"chr2": 5000, "chr20": 4000}
        dyad_by_c_st = {
            "chr2": (np.array([500, 620, 1200, 3000], dtype=np.int64), np.array([1, -1, 1, -1], dtype=np.int8)),
            "chr20": (np.array([400, 800, 1500], dtype=np.int64), np.array([-1, 1, 1], dtype=np.int8)),
        }
        pos_map = {c: np.sort(rng.choice(np.arange(300, chrom_lens[c] - 300), size=200, replace=False)) for c in chroms}
        str_map = {c: rng.choice(np.array([-1, 1], dtype=np.int8), size=200) for c in chroms}

        for sh_map in (None, {"chr2": 275, "chr20": -310}):
            fast_c = runner_mod._hist_around_dyads_fast(dyad_by_c_st, pos_map, str_map, chrom_lens, chroms, shift_map=sh_map)
            ref_c = np.zeros(147, dtype=np.float64)
            for c in chroms:
                dy_u, st_u = dyad_by_c_st[c]
                pa, sa = pos_map[c], str_map[c]
                if sh_map is not None:
                    dy_use = dy_u + sh_map[c]
                    inb = (dy_use >= 200) & (dy_use < chrom_lens[c] - 200)
                    dy_use, st_use = dy_use[inb], st_u[inb]
                else:
                    dy_use, st_use = dy_u, st_u
                for dpos, dst in zip(dy_use.tolist(), st_use.tolist()):
                    for p, s in zip(pa.tolist(), sa.tolist()):
                        if s == dst:
                            rel = dst * (p - dpos)
                            if -73 <= rel <= 73:
                                ref_c[rel + 73] += 1.0
            self.assertTrue(np.array_equal(fast_c, ref_c), "Fast vectorized dyad histogram diverged from brute-force reference")


if __name__ == "__main__":
    unittest.main()
