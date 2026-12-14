"""Hard refusal lock guard for Corduroy split isolation (Steer 50c).

Zero `assert` statements are used so guards remain active under `python -O`.
Refuses any read of `VAL_DEV` or `VAULT_FINAL` (including cached `*_val_dev*` files)
unless `splits/CORDUROY_DEV_LOCK.json` contains explicit authorization.
"""
from __future__ import annotations

import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK_PATH = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"


def enforce_corduroy_split_lock(
    split: str,
    lock_path: Path | None = None,
) -> dict:
    """Enforce split lockfile before loading any sequences, masks, or caches."""
    lp = DEFAULT_LOCK_PATH if lock_path is None else Path(lock_path)
    if not lp.exists():
        raise PermissionError(f"Missing required Corduroy split lockfile: {lp}")
    try:
        lock = json.loads(lp.read_text(encoding="utf-8"))
    except Exception as exc:
        raise PermissionError(f"Unreadable/corrupt Corduroy split lockfile {lp}: {exc}") from exc

    if not isinstance(lock, dict) or lock.get("lock_version") != "CORDUROY_DEV_LOCK_v1_STEER50C":
        raise PermissionError(f"Invalid Corduroy lockfile schema/version in {lp}")

    if split == "DEV":
        return lock

    if split == "VAL_DEV":
        if bool(lock.get("val_dev_sealed", True)) or not lock.get("authorized_val_dev_commit"):
            raise PermissionError(
                "REFUSED (Steer 50c): VAL_DEV is sealed in splits/CORDUROY_DEV_LOCK.json; "
                "cannot load VAL_DEV sequences or *_val_dev* caches without written O.J.R. authorization."
            )
        return lock

    if split == "VAULT_FINAL":
        if bool(lock.get("vault_final_sealed", True)) or not lock.get("authorized_vault_final_commit"):
            raise PermissionError(
                "REFUSED (Steer 50c): VAULT_FINAL is sealed in splits/CORDUROY_DEV_LOCK.json; "
                "cannot load VAULT_FINAL sequences or caches without written O.J.R. authorization."
            )
        return lock

    raise PermissionError(f"REFUSED (Steer 50c): Unrecognized or disallowed split={split!r}")
