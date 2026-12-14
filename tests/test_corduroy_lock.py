import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import split_chroms


class TestCorduroyLock(unittest.TestCase):
    def test_dev_allowed_and_held_out_refused(self) -> None:
        lock = enforce_corduroy_split_lock("DEV")
        self.assertEqual(lock["mode"], "DEV_ONLY")
        self.assertTrue(lock["val_dev_sealed"])
        self.assertTrue(lock["vault_final_sealed"])

        with self.assertRaises(PermissionError):
            enforce_corduroy_split_lock("VAL_DEV")
        with self.assertRaises(PermissionError):
            enforce_corduroy_split_lock("VAULT_FINAL")
        with self.assertRaises(PermissionError):
            split_chroms("VAL_DEV")
        with self.assertRaises(PermissionError):
            split_chroms("VAULT_FINAL")

    def test_missing_or_tampered_lock_refused(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            missing = Path(td) / "NONEXISTENT_LOCK.json"
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("DEV", lock_path=missing)

            bad = Path(td) / "BAD_LOCK.json"
            bad.write_text(json.dumps({"lock_version": "TAMPERED"}), encoding="utf-8")
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("DEV", lock_path=bad)


if __name__ == "__main__":
    unittest.main()
