"""Hard-refusal lock, split-manifest, and outcome-blindness guard for `rotational_origin`.

ZERO `assert` statements are used so every guard remains active under `python -O`.
Enforces:
  1. `splits/CORDUROY_DEV_LOCK.json` (`DEV_ONLY`, `val_dev_sealed=true`, `vault_final_sealed=true`).
  2. SHA256-pinned `splits/human_chrom_splits.tsv` and `splits/yeast_chrom_splits.tsv`.
  3. Line-level `DEV`-only filtering rejecting `VAL_DEV` and `VAULT_FINAL` chromosomes
     before parsing remaining columns.
  4. Hard path refusal for `1000g_30x_chr18*` (`VAL_DEV`), `1000g_30x_chr20*` (`VAULT_FINAL`),
     and the reserved independent Pillar-2 holdout lineage *Conringia planisiliqua*.
  5. Frozen frequency convention (`ORIGIN_F0_MODE = "exact_1_over_10p3"`).
"""
from __future__ import annotations

import hashlib
import json
import resource
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.corduroy_guard import enforce_corduroy_split_lock

# Frozen frequency convention across Q_f, D_i, A_uv, and masked flanking checks.
ORIGIN_F0_MODE = "exact_1_over_10p3"
ORIGIN_F0_INV_BP = 1.0 / 10.3
CORDUROY_GRID_F0_INV_BP = 0.09716981132075471  # ALL_FREQS[F0_IDX] (period 10.2913 bp)
ORIGIN_F0_GRID_DELTA_INV_BP = abs(ORIGIN_F0_INV_BP - CORDUROY_GRID_F0_INV_BP)

HUMAN_SPLITS_TSV = REPO_ROOT / "splits" / "human_chrom_splits.tsv"
YEAST_SPLITS_TSV = REPO_ROOT / "splits" / "yeast_chrom_splits.tsv"
PINNED_HUMAN_SPLITS_SHA256 = "ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338"
PINNED_YEAST_SPLITS_SHA256 = "cfe12e12f8dea2c97e231829af65a233a0abd662e351ed43f32fd48a6ad7f3ab"

HUMAN_DEV_CHROMS: tuple[str, ...] = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HUMAN_VAL_DEV_SET: frozenset[str] = frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"})
HUMAN_VAULT_SET: frozenset[str] = frozenset({"chr2", "chr8", "chr10", "chr16", "chr20"})

YEAST_DEV_CHROMS: tuple[str, ...] = (
    "chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV",
)
YEAST_VAL_DEV_SET: frozenset[str] = frozenset({"chrIV", "chrVIII", "chrXII", "chrXVI"})
YEAST_VAULT_SET: frozenset[str] = frozenset({"chrII", "chrVI", "chrX", "chrXIV"})

# Canonical sacCer3 RefSeq accessions -> UCSC chr name (verified against splits/yeast_chrom_splits.tsv)
SACCER3_REFSEQ_TO_CHR: dict[str, str] = {
    "NC_001133.9": "chrI",
    "NC_001134.8": "chrII",
    "NC_001135.5": "chrIII",
    "NC_001136.10": "chrIV",
    "NC_001137.3": "chrV",
    "NC_001138.5": "chrVI",
    "NC_001139.9": "chrVII",
    "NC_001140.6": "chrVIII",
    "NC_001141.2": "chrIX",
    "NC_001142.9": "chrX",
    "NC_001143.9": "chrXI",
    "NC_001144.5": "chrXII",
    "NC_001145.3": "chrXIII",
    "NC_001146.8": "chrXIV",
    "NC_001147.6": "chrXV",
    "NC_001148.4": "chrXVI",
}

ROMAN_TO_YEAST_CHR: dict[str, str] = {
    "1": "chrI", "2": "chrII", "3": "chrIII", "4": "chrIV",
    "5": "chrV", "6": "chrVI", "7": "chrVII", "8": "chrVIII",
    "9": "chrIX", "10": "chrX", "11": "chrXI", "12": "chrXII",
    "13": "chrXIII", "14": "chrXIV", "15": "chrXV", "16": "chrXVI",
    "I": "chrI", "II": "chrII", "III": "chrIII", "IV": "chrIV",
    "V": "chrV", "VI": "chrVI", "VII": "chrVII", "VIII": "chrVIII",
    "IX": "chrIX", "X": "chrX", "XI": "chrXI", "XII": "chrXII",
    "XIII": "chrXIII", "XIV": "chrXIV", "XV": "chrXV", "XVI": "chrXVI",
}

RESERVED_HOLDOUT_TOKENS: tuple[str, ...] = (
    "conringia",
    "planisiliqua",
    "cplanisiliqua",
    "iljinskaea",
    "gca_900108845",
    "samea4523483",
    "samea4537240",
    "samea4640842",
    "samea6915125",
    "samea6915126",
    "samn10862814",
    "txid311912",
    "1000g_30x_chr18",
    "1000g_30x_chr20",
    "valdev",
    "val_dev",
    "vault_final",
)


def rss_gb_decimal() -> float:
    """Return peak process RSS in strict decimal gigabytes (bytes / 1e9)."""
    return (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024.0) / 1e9


def sha256_file(path: Path | str) -> str:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Cannot hash missing file: {p}")
    h = hashlib.sha256()
    with p.open("rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _verify_split_tsv(
    tsv_path: Path,
    expected_sha256: str,
    expected_dev: tuple[str, ...],
    expected_val: frozenset[str],
    expected_vault: frozenset[str],
    label: str,
) -> dict[str, Any]:
    if not tsv_path.is_file():
        raise RuntimeError(f"REFUSED (origin_guard): Missing {label} split TSV: {tsv_path}")
    actual_sha = sha256_file(tsv_path)
    if actual_sha != expected_sha256:
        raise RuntimeError(
            f"REFUSED (origin_guard): {label} split TSV SHA256 mismatch: "
            f"expected {expected_sha256}, got {actual_sha}"
        )
    dev, val_d, vault = [], [], []
    for line in tsv_path.read_text(encoding="utf-8").splitlines()[1:]:
        if not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < 5:
            raise RuntimeError(f"REFUSED (origin_guard): Malformed row in {tsv_path}: {line!r}")
        chrom, sp = cols[2].strip(), cols[4].strip()
        if sp == "DEV":
            dev.append(chrom)
        elif sp == "VAL_DEV":
            val_d.append(chrom)
        elif sp == "VAULT_FINAL":
            vault.append(chrom)
        else:
            raise RuntimeError(f"REFUSED (origin_guard): Unknown split {sp!r} for {chrom}")
    if tuple(dev) != expected_dev:
        raise RuntimeError(f"REFUSED (origin_guard): {label} DEV mismatch: {dev!r}")
    if frozenset(val_d) != expected_val or frozenset(vault) != expected_vault:
        raise RuntimeError(f"REFUSED (origin_guard): {label} held-out mismatch")
    return {
        "path": str(tsv_path.resolve()),
        "sha256": actual_sha,
        "dev_chroms": list(dev),
        "val_dev_chroms": list(val_d),
        "vault_final_chroms": list(vault),
    }


def enforce_origin_dev_lock(
    lock_path: Path | None = None,
    human_tsv: Path | None = None,
    yeast_tsv: Path | None = None,
) -> dict[str, Any]:
    """Verify `CORDUROY_DEV_LOCK.json` is strictly `DEV_ONLY` and both split TSVs match pinned SHA256s."""
    lock_info = enforce_corduroy_split_lock("DEV", lock_path=lock_path)
    if (not lock_info.get("val_dev_sealed", False)) or (not lock_info.get("vault_final_sealed", False)):
        raise RuntimeError("REFUSED (origin_guard): Held-out partitions must remain sealed in DEV_ONLY mode.")
    h_info = _verify_split_tsv(
        HUMAN_SPLITS_TSV if human_tsv is None else Path(human_tsv),
        PINNED_HUMAN_SPLITS_SHA256,
        HUMAN_DEV_CHROMS,
        HUMAN_VAL_DEV_SET,
        HUMAN_VAULT_SET,
        "human",
    )
    y_info = _verify_split_tsv(
        YEAST_SPLITS_TSV if yeast_tsv is None else Path(yeast_tsv),
        PINNED_YEAST_SPLITS_SHA256,
        YEAST_DEV_CHROMS,
        YEAST_VAL_DEV_SET,
        YEAST_VAULT_SET,
        "yeast",
    )
    return {
        "mode": "DEV_ONLY",
        "lock": lock_info,
        "human_splits": h_info,
        "yeast_splits": y_info,
        "f0_mode": ORIGIN_F0_MODE,
        "f0_inv_bp": ORIGIN_F0_INV_BP,
        "corduroy_grid_f0_inv_bp": CORDUROY_GRID_F0_INV_BP,
        "f0_grid_delta_inv_bp": ORIGIN_F0_GRID_DELTA_INV_BP,
        "reserved_pillar2_holdout": "Conringia planisiliqua",
    }


def refuse_reserved_path(path_or_url: str | Path) -> str:
    """Hard-refuse any path or URL touching sealed held-out files or *Conringia planisiliqua*."""
    s = str(path_or_url)
    low = s.lower()
    for tok in RESERVED_HOLDOUT_TOKENS:
        if tok in low:
            raise RuntimeError(f"REFUSED (origin_guard): Reserved/held-out token {tok!r} in {s!r}")
    return s


def norm_yeast_chrom(raw: str) -> str | None:
    tok = raw.strip().split()[0]
    if tok in SACCER3_REFSEQ_TO_CHR:
        return SACCER3_REFSEQ_TO_CHR[tok]
    if tok.startswith("chr"):
        body = tok[3:]
        if body in ROMAN_TO_YEAST_CHR:
            return ROMAN_TO_YEAST_CHR[body]
        return None
    if tok in ROMAN_TO_YEAST_CHR:
        return ROMAN_TO_YEAST_CHR[tok]
    return None


def extract_human_dev_chrom(line: str, chrom_col: int = 0) -> str | None:
    """Line-level mixed-stream boundary rejecting non-DEV human rows before parsing further."""
    if not line or line[0] == "#":
        return None
    parts = line.split("\t", chrom_col + 1)
    if len(parts) <= chrom_col:
        return None
    raw = parts[chrom_col].strip()
    if not raw:
        return None
    c = raw if raw.startswith("chr") else ("chr" + raw)
    if c in HUMAN_VAULT_SET or c in HUMAN_VAL_DEV_SET or c not in HUMAN_DEV_CHROMS:
        return None
    return c


def extract_yeast_dev_chrom(line: str, chrom_col: int = 0) -> str | None:
    """Line-level mixed-stream boundary rejecting non-DEV yeast rows before parsing further."""
    if not line or line[0] == "#":
        return None
    parts = line.split("\t", chrom_col + 1)
    if len(parts) <= chrom_col:
        return None
    c = norm_yeast_chrom(parts[chrom_col])
    if c is None or c in YEAST_VAULT_SET or c in YEAST_VAL_DEV_SET or c not in YEAST_DEV_CHROMS:
        return None
    return c


def assert_yeast_dev_chrom(chrom: str) -> str:
    c = norm_yeast_chrom(chrom)
    if c is None or c in YEAST_VAULT_SET or c in YEAST_VAL_DEV_SET or c not in YEAST_DEV_CHROMS:
        raise RuntimeError(f"REFUSED (origin_guard): Yeast chrom {chrom!r} is not in DEV allowlist.")
    return c


def assert_human_dev_chrom(chrom: str) -> str:
    raw = chrom.strip()
    c = raw if raw.startswith("chr") else ("chr" + raw)
    if c in HUMAN_VAULT_SET or c in HUMAN_VAL_DEV_SET or c not in HUMAN_DEV_CHROMS:
        raise RuntimeError(f"REFUSED (origin_guard): Human chrom {chrom!r} is not in DEV allowlist.")
    return c


def write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    tmp.replace(path)
