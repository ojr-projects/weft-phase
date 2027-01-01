"""Hard-refusal path, token, and allow-list split guards for Exp T-TSS Stage 1.

Enforces two-vault separation, quarantined/circular asset refusal, and Pass-45
Steer 239 strict exact allow-list chromosome filtering (never case-folding or
stripping ``chr`` prefixes). Zero AST ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping
import csv
import json
from pathlib import Path
from typing import Any

REPO_ROOT: Path = Path(__file__).resolve().parents[3]
DEFAULT_LOCK_PATH: Path = REPO_ROOT / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json"

FORBIDDEN_PATH_TOKENS: tuple[str, ...] = (
    "conringia", "planisiliqua", "gca_900108845", "txid311912",
    "arm1b_val_dev", "arm1b_vault_final", "corduroy_vault_cache", "v2_vault_cache",
    "val_dev", "valdev", "val-dev", "vault_final", "vault-final", "vault_cache",
    "v2024_tssanno.gff3", "unique_best.site_frq", "ernaliftover",
    "_tsss_and_gene_bodies_txn.txt", "gse274066", "prjna893232",
)

SPECIES_KEY_ALIASES: dict[str, str] = {
    "human": "hg38", "hsap": "hg38", "homo_sapiens": "hg38", "hg38": "hg38",
    "mouse": "mm10", "mmus": "mm10", "mus_musculus": "mm10", "mm10": "mm10",
    "yeast": "scer_R64", "scer": "scer_R64", "scer_r64": "scer_R64",
    "saccharomyces_cerevisiae": "scer_R64",
    "maize": "zmays", "zmays": "zmays", "w22": "zmays", "b73": "zmays", "zea_mays": "zmays",
    "wheat": "taes_cs", "taes": "taes_cs", "taes_cs": "taes_cs", "triticum_aestivum": "taes_cs",
    "saccharomyces_paradoxus": "spar", "spar": "spar", "saccharomyces_mikatae": "smik", "smik": "smik",
    "saccharomyces_kudriavzevii": "skud", "skud": "skud", "saccharomyces_uvarum": "suva", "suva": "suva",
}

_WHEAT_FALLBACK_DEV: tuple[str, ...] = (
    "1A", "1B", "1D", "2A", "2B", "2D", "3A", "3B", "3D", "4A", "4B", "4D", "7A", "7B", "7D",
    "chr1A", "chr1B", "chr1D", "chr2A", "chr2B", "chr2D", "chr3A", "chr3B", "chr3D",
    "chr4A", "chr4B", "chr4D", "chr7A", "chr7B", "chr7D",
)
_WHEAT_FALLBACK_VAULT: tuple[str, ...] = (
    "5A", "5B", "5D", "6A", "6B", "6D", "chr5A", "chr5B", "chr5D", "chr6A", "chr6B", "chr6D",
)
_FRESH_YEAST_DEV: tuple[str, ...] = (
    "chrI", "chrIII", "chrIV", "chrV", "chrVII", "chrVIII",
    "chrIX", "chrXI", "chrXII", "chrXIII", "chrXV", "chrXVI",
)
_FRESH_YEAST_VAULT: tuple[str, ...] = ("chrII", "chrVI", "chrX", "chrXIV")


def check_path_allowed(path: str | Path) -> Path:
    """Reject any path or asset token matching forbidden vaults or banned sources."""
    if not isinstance(path, (str, Path)):
        raise TypeError(f"path must be str or Path, got {type(path)!r}")
    raw_str = str(path)
    p_obj = Path(raw_str)
    candidates = [raw_str]
    try:
        resolved = str(p_obj.resolve(strict=False))
        if resolved != raw_str:
            candidates.append(resolved)
    except OSError:
        pass
    for cand in candidates:
        low = cand.lower()
        for tok in FORBIDDEN_PATH_TOKENS:
            if tok in low:
                raise PermissionError(
                    f"Hard-refusal guard blocked forbidden token {tok!r} in path/asset {raw_str!r}"
                )
    return p_obj


def _as_str_frozenset(items: Any) -> frozenset[str]:
    if items is None:
        return frozenset()
    if isinstance(items, str):
        return frozenset((items,)) if items else frozenset()
    if isinstance(items, Iterable):
        return frozenset(x for x in items if isinstance(x, str) and x)
    raise ValueError(f"Expected string sequence for chromosome allow-list, got {type(items)!r}")


def _extract_interval(entry: Mapping[str, Any]) -> tuple[int | None, int | None]:
    if "start0" in entry and "end0" in entry:
        lo, hi = int(entry["start0"]), int(entry["end0"])
        return (min(lo, hi), max(lo, hi))
    if "start" in entry and "end" in entry:
        lo, hi = int(entry["start"]), int(entry["end"])
        return (min(lo, hi), max(lo, hi))
    if "pos0" in entry:
        pos = int(entry["pos0"])
        pad = abs(int(entry.get("pad_bp", entry.get("half_win", 0))))
        return (pos - pad, pos + pad + 1)
    return (None, None)


def _parse_excluded_loci(raw: Any) -> tuple[dict[str, list[tuple[int, int]]], frozenset[str]]:
    intervals_by_chrom: dict[str, list[tuple[int, int]]] = {}
    excluded_ids: set[str] = set()
    if raw is None:
        return intervals_by_chrom, frozenset()
    if isinstance(raw, Mapping):
        for k, v in raw.items():
            if isinstance(v, Iterable) and not isinstance(v, (str, bytes, Mapping)):
                for item in v:
                    if isinstance(item, (list, tuple)) and len(item) == 2:
                        lo, hi = int(item[0]), int(item[1])
                        intervals_by_chrom.setdefault(str(k), []).append((min(lo, hi), max(lo, hi)))
                    elif isinstance(item, Mapping):
                        lo, hi = _extract_interval(item)
                        if lo is not None and hi is not None:
                            intervals_by_chrom.setdefault(str(item.get("chrom", k)), []).append((lo, hi))
                    elif isinstance(item, str) and item:
                        excluded_ids.add(item)
        return intervals_by_chrom, frozenset(excluded_ids)
    if isinstance(raw, Iterable) and not isinstance(raw, (str, bytes)):
        for entry in raw:
            if isinstance(entry, str) and entry:
                excluded_ids.add(entry)
            elif isinstance(entry, Mapping):
                for id_key in ("locus_id", "orthogroup_id", "gene_id", "id"):
                    val = entry.get(id_key)
                    if isinstance(val, str) and val:
                        excluded_ids.add(val)
                chrom = entry.get("chrom") or entry.get("seq_name") or entry.get("contig")
                lo, hi = _extract_interval(entry)
                if isinstance(chrom, str) and chrom and lo is not None and hi is not None:
                    intervals_by_chrom.setdefault(chrom, []).append((lo, hi))
            elif isinstance(entry, (list, tuple)) and len(entry) == 3:
                lo, hi = int(entry[1]), int(entry[2])
                intervals_by_chrom.setdefault(str(entry[0]), []).append((min(lo, hi), max(lo, hi)))
    return intervals_by_chrom, frozenset(excluded_ids)


def _read_chrom_split_tsv(tsv_path: Path) -> tuple[frozenset[str], frozenset[str], frozenset[str]]:
    dev, val_dev, vault = set(), set(), set()
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = (row.get("chrom") or "").strip()
            split = (row.get("split") or "").strip().upper()
            if not chrom:
                continue
            if split == "DEV":
                dev.add(chrom)
            elif split == "VAL_DEV":
                val_dev.add(chrom)
            elif split == "VAULT_FINAL":
                vault.add(chrom)
    return frozenset(dev), frozenset(val_dev), frozenset(vault)


class SplitGuard:
    """Strictly allow-list chromosome & locus-exclusion guard for Exp T-TSS Stage 1."""

    def __init__(
        self, lock_path: str | Path | None = None, *,
        repo_root: str | Path = REPO_ROOT, load_fallbacks: bool = True,
    ) -> None:
        self._repo_root = Path(repo_root)
        self._records: dict[str, dict[str, Any]] = {}
        self._global_excluded_orthogroups: set[str] = set()
        if load_fallbacks:
            self._load_builtin_fallbacks()
        if lock_path is not None:
            resolved = check_path_allowed(lock_path)
            if not resolved.is_file():
                raise FileNotFoundError(f"Explicit split lock file not found: {resolved}")
            self._ingest_payload(json.loads(resolved.read_text(encoding="utf-8")))
        else:
            resolved = self._repo_root / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json"
            if resolved.is_file():
                check_path_allowed(resolved)
                self._ingest_payload(json.loads(resolved.read_text(encoding="utf-8")))
        self._validate_all_records()

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any], *, include_fallbacks: bool = False) -> "SplitGuard":
        """Construct a ``SplitGuard`` directly from an in-memory lock dictionary (for tests)."""
        inst = cls.__new__(cls)
        inst._repo_root = REPO_ROOT
        inst._records = {}
        inst._global_excluded_orthogroups = set()
        if include_fallbacks:
            inst._load_builtin_fallbacks()
        inst._ingest_payload(payload)
        inst._validate_all_records()
        return inst

    def _register_record(
        self, species_key: str, *, dev_chroms: Iterable[str], val_dev_chroms: Iterable[str] = (),
        vault_final_chroms: Iterable[str] = (), excluded_chroms: Iterable[str] = (),
        excluded_loci: Any = None, excluded_orthogroups: Iterable[str] = (),
        exposure_role: str = "UNKNOWN", source: str = "lock",
    ) -> None:
        dev_s, val_s = _as_str_frozenset(dev_chroms), _as_str_frozenset(val_dev_chroms)
        vault_s, excl_s = _as_str_frozenset(vault_final_chroms), _as_str_frozenset(excluded_chroms)
        overlap = dev_s & (val_s | vault_s | excl_s)
        if overlap:
            raise ValueError(f"Split violation for {species_key!r}: dev overlaps sealed/excluded {sorted(overlap)}")
        intervals, excl_ids = _parse_excluded_loci(excluded_loci)
        canon_key = SPECIES_KEY_ALIASES.get(str(species_key).strip().lower(), str(species_key))
        self._records[canon_key] = {
            "species_key": canon_key, "dev_chroms": dev_s, "val_dev_chroms": val_s,
            "vault_final_chroms": vault_s, "excluded_chroms": excl_s, "excluded_intervals": intervals,
            "excluded_ids": excl_ids | _as_str_frozenset(excluded_orthogroups),
            "exposure_role": str(exposure_role), "source": str(source),
        }

    def _load_builtin_fallbacks(self) -> None:
        sdir = self._repo_root / "splits"
        for sp_key, fname, role in (
            ("hg38", "human_chrom_splits.tsv", "EXPOSED_CALIBRATION_ONLY"),
            ("mm10", "mouse_chrom_splits.tsv", "EXPOSED_CALIBRATION_ONLY"),
            ("scer_R64", "yeast_chrom_splits.tsv", "WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY"),
        ):
            tp = sdir / fname
            if tp.is_file():
                d_s, v_s, vf_s = _read_chrom_split_tsv(tp)
                self._register_record(sp_key, dev_chroms=d_s, val_dev_chroms=v_s, vault_final_chroms=vf_s, exposure_role=role, source=fname)
        tol_lock = self._repo_root / "investigations" / "tree_of_life" / "TOL_STAGE0_LOCK.json"
        if tol_lock.is_file():
            mcfg = json.loads(tol_lock.read_text(encoding="utf-8")).get("tracks", {}).get("exp_a_maize_mu", {})
            if mcfg.get("dev_chroms"):
                self._register_record(
                    "zmays", dev_chroms=mcfg.get("dev_chroms", ()), val_dev_chroms=mcfg.get("val_dev_chroms", ()),
                    vault_final_chroms=mcfg.get("vault_final_chroms", ()), exposure_role="PARTIAL_DEV_LOCKED", source="TOL_STAGE0_LOCK.json",
                )
        self._register_record("taes_cs", dev_chroms=_WHEAT_FALLBACK_DEV, vault_final_chroms=_WHEAT_FALLBACK_VAULT, exposure_role="FRESH_75_25_ELIGIBLE", source="builtin_wheat_fallback")
        for sister in ("spar", "smik", "skud", "suva"):
            self._register_record(sister, dev_chroms=_FRESH_YEAST_DEV, vault_final_chroms=_FRESH_YEAST_VAULT, exposure_role="FRESH_75_25_ELIGIBLE", source="builtin_yeast_75_25_fallback")

    def _ingest_payload(self, payload: Mapping[str, Any]) -> None:
        if not isinstance(payload, Mapping):
            raise ValueError("Split lock payload must be a mapping")
        for gk in ("excluded_straddling_orthogroups", "excluded_orthogroups"):
            if payload.get(gk) is not None:
                self._global_excluded_orthogroups.update(_as_str_frozenset(payload.get(gk)))
        entries: list[tuple[str, Mapping[str, Any]]] = []
        for ck in ("species", "organisms", "locks", "genomes"):
            sub = payload.get(ck)
            if isinstance(sub, Mapping):
                entries.extend((str(k), v) for k, v in sub.items() if isinstance(v, Mapping))
            elif isinstance(sub, list):
                entries.extend((str(it["species_key"]), it) for it in sub if isinstance(it, Mapping) and "species_key" in it)
        if not entries:
            entries = [(str(v.get("species_key", k)), v) for k, v in payload.items() if isinstance(v, Mapping) and ("dev_chroms" in v or "vault_final_chroms" in v)]
        for sp_key, rec in entries:
            merged_loci: list[Any] = []
            for lk in ("excluded_loci", "cal_c1_excluded_loci", "excluded_windows", "vault_excluded_loci"):
                val = rec.get(lk)
                if isinstance(val, list):
                    merged_loci.extend(val)
                elif isinstance(val, Mapping):
                    for ck, ivs in val.items():
                        if isinstance(ivs, list):
                            for iv in ivs:
                                if isinstance(iv, (list, tuple)) and len(iv) == 2:
                                    merged_loci.append((ck, iv[0], iv[1]))
                                elif isinstance(iv, Mapping):
                                    merged_loci.append({"chrom": ck, **iv})
            excl_ogs = set(_as_str_frozenset(rec.get("excluded_straddling_orthogroups"))) | set(_as_str_frozenset(rec.get("excluded_orthogroups")))
            self._register_record(
                sp_key, dev_chroms=rec.get("dev_chroms", ()), val_dev_chroms=rec.get("val_dev_chroms", ()),
                vault_final_chroms=rec.get("vault_final_chroms", ()), excluded_chroms=rec.get("excluded_chroms", ()),
                excluded_loci=merged_loci, excluded_orthogroups=excl_ogs,
                exposure_role=str(rec.get("exposure_role", "LOCKED")), source="T_TSS_STAGE1_SPLIT_LOCK.json",
            )

    def _validate_all_records(self) -> None:
        for sp_key, rec in self._records.items():
            ov = rec["dev_chroms"] & (rec["val_dev_chroms"] | rec["vault_final_chroms"] | rec["excluded_chroms"])
            if ov:
                raise ValueError(f"Record {sp_key!r} has overlapping dev/sealed chroms: {sorted(ov)}")

    def _resolve_species_key(self, species_key: str) -> str | None:
        if species_key in self._records:
            return species_key
        low = str(species_key).strip().lower()
        can = SPECIES_KEY_ALIASES.get(low)
        if can is not None and can in self._records:
            return can
        for existing in self._records:
            if existing.lower() == low:
                return existing
        return None

    def species_keys(self) -> tuple[str, ...]:
        """Return sorted registered canonical species keys."""
        return tuple(sorted(self._records))

    def get_species_record(self, species_key: str) -> dict[str, Any]:
        """Return a shallow copy of the split record for ``species_key``."""
        resolved = self._resolve_species_key(species_key)
        if resolved is None:
            raise KeyError(f"Unknown species_key {species_key!r}; registered={self.species_keys()}")
        return dict(self._records[resolved])

    def is_dev_chrom(self, species_key: str, seq_name: str) -> bool:
        """Strictly exact allow-list check for DEV chromosomes (Pass-45 Steer 239)."""
        if not isinstance(seq_name, str) or not seq_name:
            return False
        resolved = self._resolve_species_key(species_key)
        if resolved is None:
            return False
        rec = self._records[resolved]
        if seq_name in rec["val_dev_chroms"] or seq_name in rec["vault_final_chroms"] or seq_name in rec["excluded_chroms"]:
            return False
        return seq_name in rec["dev_chroms"]

    def require_dev_chrom(self, species_key: str, seq_name: str) -> None:
        """Raise ``PermissionError`` unless ``seq_name`` is explicitly in DEV allow-list."""
        if not self.is_dev_chrom(species_key, seq_name):
            raise PermissionError(f"Blocked non-DEV or sealed chromosome {seq_name!r} for species {species_key!r}")

    def is_excluded_locus(
        self, species_key: str, seq_name: str, pos0: int, *,
        locus_id: str | None = None, orthogroup_id: str | None = None, half_win: int = 0,
    ) -> bool:
        """Return True if a locus falls in an excluded window or straddling orthogroup."""
        if (orthogroup_id is not None and str(orthogroup_id) in self._global_excluded_orthogroups) or (
            locus_id is not None and str(locus_id) in self._global_excluded_orthogroups
        ):
            return True
        resolved = self._resolve_species_key(species_key)
        if resolved is None:
            return True
        rec = self._records[resolved]
        if (orthogroup_id is not None and str(orthogroup_id) in rec["excluded_ids"]) or (
            locus_id is not None and str(locus_id) in rec["excluded_ids"]
        ):
            return True
        intervals = rec["excluded_intervals"].get(str(seq_name), ())
        if not intervals:
            return False
        q_lo, q_hi = int(pos0) - abs(int(half_win)), int(pos0) + abs(int(half_win)) + 1
        return any(q_lo < hi and lo < q_hi for lo, hi in intervals)

    def require_allowed_locus(
        self, species_key: str, seq_name: str, pos0: int, *,
        locus_id: str | None = None, orthogroup_id: str | None = None, half_win: int = 0,
    ) -> None:
        """Enforce both DEV chromosome allow-list and locus-level exclusion checks."""
        self.require_dev_chrom(species_key, seq_name)
        if self.is_excluded_locus(species_key, seq_name, pos0, locus_id=locus_id, orthogroup_id=orthogroup_id, half_win=half_win):
            raise PermissionError(f"Blocked excluded locus ({species_key}, {seq_name}:{pos0}, locus={locus_id!r}, og={orthogroup_id!r})")


__all__ = [
    "DEFAULT_LOCK_PATH", "FORBIDDEN_PATH_TOKENS", "REPO_ROOT",
    "SPECIES_KEY_ALIASES", "SplitGuard", "check_path_allowed",
]
