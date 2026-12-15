"""VAULT_FINAL & VAL_DEV Safeguard, Oracle-Fail & Synthetic Dry-Run Tests (Pass 22-23, Steer 78d & 79h).

Verifies under `python -O`:
1. Oracle-fail #1: Default DEV_ONLY lock refuses stage_corduroy_final_assets --split VAULT_FINAL,
   corduroy_final_runner --mode VAULT_FINAL, --mode VAL_DEV_ADDENDUM, and --dev-scratch-dir on held-out splits.
2. Paired permitted vs refused cases (Steer 78d):
   - VAL_DEV-only unlock permits VAL_DEV and refuses VAULT_FINAL.
   - Clean single-file VAULT_FINAL unlock (with val_dev_sealed=true) permits VAULT_FINAL and refuses VAL_DEV;
     bad SHA, dirty tracked file, extra diff commit, and untracked caller all refuse VAULT_FINAL.
3. Synthetic VAULT_FINAL dry-run (chr2 / chr20 fixtures only; zero real vault data): exercises
   stage_hg38_masks_for_split, stage_mnase_for_split, stage_pfv_for_split, _hist_around_dyads_fast,
   and _kmer7_codes_for_seq (strand +1/-1 revcomp parity).
   *(Real-data end-to-end execution of UV, SBS17b donor_labels, and PRO-seq main() branches from raw is
   verified on DEV via investigations/structural_decomposition/verify_dev_raw_end_to_end_parity.py.)*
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

COMP = str.maketrans("ACGT", "TGCA")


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
            (Path(stage_mod.__file__), ["--split", "VAULT_FINAL", "--dev-scratch-dir", "/tmp/bad"]),
            (Path(runner_mod.__file__), ["--mode", "VAULT_FINAL"]),
            (Path(runner_mod.__file__), ["--mode", "VAL_DEV_ADDENDUM"]),
            (Path(runner_mod.__file__), ["--mode", "VAULT_FINAL", "--dev-scratch-dir", "/tmp/bad"]),
        ]:
            proc = subprocess.run(
                [sys.executable, "-O", str(mod_file), *flag_args],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0, f"Expected non-zero exit for {mod_file.name} {flag_args}")
            self.assertIn("REFUSED", proc.stderr + proc.stdout)

    def test_valdev_and_vault_unlock_permitted_vs_refused_pairs(self) -> None:
        """Paired permitted/refused unlock checks for VAL_DEV-only and VAULT_FINAL-only states (Steer 78d)."""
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
            base_lock = {
                "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                "mode": "DEV_ONLY",
                "val_dev_sealed": True,
                "vault_final_sealed": True,
                "authorized_val_dev_commit": None,
                "authorized_vault_final_commit": None,
            }
            lock_f.write_text(json.dumps(base_lock), encoding="utf-8")
            _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json", "investigations/corduroy_final_runner.py")
            _git(repo, "commit", "-m", "init")
            auth_sha = _git(repo, "rev-parse", "HEAD")

            # 1. Single-file unlock for VAL_DEV ONLY: permits VAL_DEV, refuses VAULT_FINAL
            vd_lock = {
                **base_lock,
                "mode": "VAL_DEV_AUTHORIZED",
                "val_dev_sealed": False,
                "authorized_val_dev_commit": auth_sha,
            }
            lock_f.write_text(json.dumps(vd_lock), encoding="utf-8")
            _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
            _git(repo, "commit", "-m", "unlock valdev only")

            with (
                patch.object(guard_mod, "REPO_ROOT", repo),
                patch.object(guard_mod, "DEFAULT_LOCK_PATH", lock_f),
            ):
                info_vd = guard_mod.enforce_corduroy_split_lock("VAL_DEV", caller_path=caller_f)
                self.assertEqual(info_vd["_provenance"]["split"], "VAL_DEV")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)

                # Reset to clean re-sealed baseline for VAULT_FINAL single-file unlock test
                lock_f.write_text(json.dumps(base_lock), encoding="utf-8")
                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "reseal")
                vault_auth_sha = _git(repo, "rev-parse", "HEAD")

                # 2. Bad VAULT_FINAL SHA -> REFUSED
                bad_vf_lock = {
                    **base_lock,
                    "mode": "VAULT_FINAL_AUTHORIZED",
                    "vault_final_sealed": False,
                    "authorized_vault_final_commit": "0" * 40,
                }
                lock_f.write_text(json.dumps(bad_vf_lock), encoding="utf-8")
                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "bad vault sha")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)

                # Reset cleanly, then perform a VALID single-file VAULT_FINAL unlock (with val_dev_sealed=True)
                lock_f.write_text(json.dumps(base_lock), encoding="utf-8")
                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "reseal before clean vault auth")
                clean_vault_auth = _git(repo, "rev-parse", "HEAD")
                good_vf_lock = {
                    **base_lock,
                    "mode": "VAULT_FINAL_AUTHORIZED",
                    "val_dev_sealed": True,
                    "vault_final_sealed": False,
                    "authorized_vault_final_commit": clean_vault_auth,
                }
                lock_f.write_text(json.dumps(good_vf_lock), encoding="utf-8")
                _git(repo, "add", "--", "splits/CORDUROY_DEV_LOCK.json")
                _git(repo, "commit", "-m", "clean single-file vault unlock")

                # Permitted VAULT_FINAL unlock & strict VAL_DEV refusal under vault-only unlock
                info_vf = guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)
                self.assertEqual(info_vf["_provenance"]["split"], "VAULT_FINAL")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAL_DEV", caller_path=caller_f)

                # Dirty tracked file refuses VAULT_FINAL, restoring it re-permits VAULT_FINAL
                caller_f.write_text("# dirty edit\n", encoding="utf-8")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)
                caller_f.write_text("# dummy tracked runner\n", encoding="utf-8")
                info_vf2 = guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)
                self.assertEqual(info_vf2["_provenance"]["split"], "VAULT_FINAL")

                # Untracked caller refuses VAULT_FINAL
                untracked_caller = repo / "investigations" / "rogue.py"
                untracked_caller.write_text("# rogue\n", encoding="utf-8")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=untracked_caller)
                untracked_caller.unlink()

                # Extra commit touching non-lock file refuses VAULT_FINAL
                caller_f.write_text("# non-lock commit\n", encoding="utf-8")
                _git(repo, "add", "--", "investigations/corduroy_final_runner.py")
                _git(repo, "commit", "-m", "extra code edit after unlock")
                with self.assertRaises(PermissionError):
                    guard_mod.enforce_corduroy_split_lock("VAULT_FINAL", caller_path=caller_f)
                _ = vault_auth_sha

    def test_synthetic_vault_staging_masks_kmer7_and_dyad_hist_parity(self) -> None:
        """Dry-run VAULT_FINAL staging (masks, MNase, PFV) + kmer7 revcomp + fast dyad hist parity."""
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            data_dir = tmp / "data"
            ref_dir = data_dir / "ref"
            shared_dir = data_dir / "shared"
            raw_dir = tmp / "raw"
            staged_dir = tmp / "staged"
            cache_dir = tmp / "vault_cache"
            for d in (ref_dir, shared_dir, raw_dir, staged_dir, cache_dir):
                d.mkdir(parents=True)

            # Synthetic hg38 masks inputs mixing chr1 (DEV), chr4 (VAL_DEV), chr2/chr20 (VAULT_FINAL)
            with gzip.open(ref_dir / "hg38_k50.umap.bed.gz", "wt", encoding="ascii") as fh:
                fh.write("chr1\t0\t1200\nchr4\t0\t1200\nchr2\t0\t1200\nchr20\t0\t1200\n")
            with gzip.open(shared_dir / "hg38_rmsk.txt.gz", "wt", encoding="ascii") as fh:
                fh.write("0\t0\t0\t0\t0\tchr2\t100\t120\n")
            with gzip.open(ref_dir / "hg38_simpleRepeat.txt.gz", "wt", encoding="ascii") as fh:
                fh.write("0\tchr20\t400\t420\n")

            # Synthetic GSE36979 WIG mixing chr1, chr4, chr2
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

            # Synthetic PFV BED mixing chr1, chr4, chr20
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
            with (
                patch.object(stage_mod, "DATA_DIR", data_dir),
                patch.object(stage_mod, "RAW_DIR", raw_dir),
                patch.object(stage_mod, "STAGED_DIR", staged_dir),
                patch.object(stage_mod, "_download", side_effect=lambda _u, dst: dst),
                patch("pyliftover.LiftOver", _DummyVaultLiftOver),
            ):
                mask_npz = stage_mod.stage_hg38_masks_for_split("VAULT_FINAL", ("chr2", "chr20"), hg38_seqs, caller=Path(__file__), out_dir=cache_dir)
                zm = np.load(mask_npz)
                win147_ok = {c: zm[f"win_{c}"] for c in ("chr2", "chr20")}
                self.assertFalse(bool(zm["base_chr2"][110]))
                self.assertFalse(bool(zm["base_chr20"][410]))
                self.assertTrue(bool(win147_ok["chr2"][550]))

                out_tsv = stage_mod.stage_mnase_for_split("VAULT_FINAL", ("chr2", "chr20"), hg38_seqs, win147_ok)
                out_pfv = stage_mod.stage_pfv_for_split(
                    "PFV_Cellular_WT_hg38", "VAULT_FINAL", ("chr2", "chr20"), hg38_seqs, win147_ok,
                    caller=Path(__file__), out_dir=cache_dir, raw_files_override=[pfv_bed],
                )

            self.assertEqual(out_tsv.name, "human_gse36979_mnase_vault_dyads.tsv.gz")
            with gzip.open(out_tsv, "rt", encoding="ascii") as fh:
                rows = [line.strip() for line in fh if line.strip()]
            self.assertEqual(rows, ["chrom\tpos0\tscore", "chr2\t549\t9.0000", "chr2\t799\t4.0000"])

            z_p = np.load(out_pfv)
            self.assertEqual(z_p["chr2"].size, 0)
            self.assertEqual(z_p["chr20"].size, 2)

            # Steer 78c vault chemical dyad SHA256 verification (synthetic file only)
            syn_chem = staged_dir / "synthetic_vault_dyads.tsv.gz"
            syn_chem.write_bytes(b"synthetic-vault-dyad-bytes")
            syn_sha = stage_mod._sha256_file(syn_chem)
            self.assertEqual(stage_mod.verify_vault_chem_dyads_sha256(syn_chem, expected_sha256=syn_sha), syn_sha)
            with self.assertRaises(RuntimeError):
                stage_mod.verify_vault_chem_dyads_sha256(syn_chem, expected_sha256="0" * 64)

        # Strand-oriented 7-mer code revcomp parity
        rng = np.random.default_rng(1234)
        bases = np.array(list("ACGT"), dtype="U1")
        seq = "".join(bases[rng.integers(0, 4, size=180)].tolist())
        b = runner_mod._DNA_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
        c_p, v_p = runner_mod._kmer7_codes_for_seq(b, 1)
        c_m, v_m = runner_mod._kmer7_codes_for_seq(b, -1)
        b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
        for pos in range(3, len(seq) - 3):
            self.assertTrue(bool(v_p[pos] and v_m[pos]))
            wp = seq[pos - 3 : pos + 4]
            wm = wp[::-1].translate(COMP)
            rp = sum(b2i[ch] * (4 ** (6 - j)) for j, ch in enumerate(wp))
            rm = sum(b2i[ch] * (4 ** (6 - j)) for j, ch in enumerate(wm))
            self.assertEqual(int(c_p[pos]), rp)
            self.assertEqual(int(c_m[pos]), rm)

        # Vectorized _hist_around_dyads_fast vs nested brute-force loop (incl. overlapping dyads & shifts)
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
