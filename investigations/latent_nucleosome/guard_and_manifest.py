"""Strict DEV-only split guard, annotation firewall, and SHA256 FieldManifest.

Enforces ``AGENTS.md`` Rule 4 & Rule 6 (positive line-1 ``DEV`` allow-list and
``splits/CORDUROY_DEV_LOCK.json`` verification) plus ``01_METHOD.md`` §2
annotation-blind field projection inputs. Zero bare ``assert`` statements (``-O`` safe).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Any

REPO_ROOT: Path = Path(__file__).resolve().parents[2]
DEFAULT_LOCK_PATH: Path = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"

HUMAN_DEV_CHROMS: tuple[str, ...] = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22")
YEAST_DEV_CHROMS: tuple[str, ...] = ("chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV")
MOUSE_DEV_CHROMS: tuple[str, ...] = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19")

HUMAN_DEV_SET: frozenset[str] = frozenset(HUMAN_DEV_CHROMS)
YEAST_DEV_SET: frozenset[str] = frozenset(YEAST_DEV_CHROMS)
MOUSE_DEV_SET: frozenset[str] = frozenset(MOUSE_DEV_CHROMS)

_YEAST_ROMAN_ALL: tuple[str, ...] = ("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI")
_YEAST_ROMAN_SET: frozenset[str] = frozenset(_YEAST_ROMAN_ALL)
_YEAST_CHR_SET: frozenset[str] = frozenset(f"chr{r}" for r in _YEAST_ROMAN_ALL)
_YEAST_REFSEQ_TO_CHR: dict[str, str] = {f"NC_{1133 + i:06d}": f"chr{r}" for i, r in enumerate(_YEAST_ROMAN_ALL)}
_HUMAN_REFSEQ_TO_CHR: dict[str, str] = {
    **{f"NC_{i:06d}": f"chr{i}" for i in range(1, 23)},
    "NC_000023": "chrX", "NC_000024": "chrY", "NC_012920": "chrM", "NC_001807": "chrM",
}
_MOUSE_REFSEQ_TO_CHR: dict[str, str] = {
    **{f"NC_{66 + i:06d}": f"chr{i}" for i in range(1, 20)},
    "NC_000086": "chrX", "NC_000087": "chrY", "NC_005089": "chrM",
}

_HUMAN_SEALED: frozenset[str] = frozenset(("chr4", "chr6", "chr12", "chr14", "chr18", "chr21", "chr2", "chr8", "chr10", "chr16", "chr20"))
_YEAST_SEALED: frozenset[str] = frozenset(("chrIV", "chrVIII", "chrXII", "chrXVI", "chrII", "chrVI", "chrX", "chrXIV"))
_MOUSE_SEALED: frozenset[str] = frozenset(("chr4", "chr6", "chr12", "chr14", "chr18", "chr2", "chr8", "chr10", "chr16"))

SEALED_CHROMS_BY_SPECIES: dict[str, frozenset[str]] = {
    "hg38": _HUMAN_SEALED, "sacCer3": _YEAST_SEALED, "sacCer2": _YEAST_SEALED, "mm9": _MOUSE_SEALED, "mm10": _MOUSE_SEALED,
}
DEV_CHROMS_BY_SPECIES: dict[str, tuple[str, ...]] = {
    "hg38": HUMAN_DEV_CHROMS, "sacCer3": YEAST_DEV_CHROMS, "sacCer2": YEAST_DEV_CHROMS, "mm9": MOUSE_DEV_CHROMS, "mm10": MOUSE_DEV_CHROMS,
}
_SPECIES_ALIASES: dict[str, str] = {
    "hg38": "hg38", "human": "hg38", "grch38": "hg38", "hsap": "hg38", "homo_sapiens": "hg38",
    "saccer3": "sacCer3", "yeast": "sacCer3", "scer": "sacCer3", "scer_r64": "sacCer3", "saccharomyces_cerevisiae": "sacCer3", "saccer2": "sacCer2",
    "mm9": "mm9", "mouse": "mm9", "mm10": "mm10", "grcm38": "mm10", "mmus": "mm10", "mus_musculus": "mm10",
}
FORBIDDEN_PATH_TOKENS: tuple[str, ...] = ("val_dev", "val-dev", "valdev", "vault_final", "vault-final", "vaultfinal", "vault_cache")
_FORBIDDEN_ANNOTATION_KEY_TOKENS: tuple[str, ...] = (
    "gtf", "gff", "gff3", "bed", "tss", "tes", "tts", "cage", "splice", "donor", "acceptor",
    "exon", "intron", "cds", "utr", "gene_id", "gene_name", "transcript", "dyad", "peak", "landmark", "psi", "counts_y", "read_density",
)
_REFSEQ_VERSION_RE: re.Pattern[str] = re.compile(r"^(NC_\d{6})(?:\.\d+)?$")


def normalize_species(species: str) -> str:
    """Normalize species or genome assembly alias to canonical registry key."""
    if not isinstance(species, str) or not species.strip():
        raise ValueError(f"species must be a non-empty string, got {species!r}")
    key = _SPECIES_ALIASES.get(species.strip().lower())
    if key is None:
        raise ValueError(f"Unsupported species {species!r}; expected {tuple(SEALED_CHROMS_BY_SPECIES)}")
    return key


def canonicalize_chrom(species: str, raw_chrom: str) -> str:
    """Canonicalize registered nuclear contig names without mapping sex/mito/unplaced to DEV."""
    sp = normalize_species(species)
    if not isinstance(raw_chrom, str) or not raw_chrom.strip():
        raise ValueError(f"raw_chrom must be a non-empty string, got {raw_chrom!r}")
    tok = raw_chrom.strip()
    m = _REFSEQ_VERSION_RE.match(tok)
    nc = m.group(1) if m is not None else None
    if sp in ("hg38", "mm9", "mm10"):
        max_auto = 22 if sp == "hg38" else 19
        ref_map = _HUMAN_REFSEQ_TO_CHR if sp == "hg38" else _MOUSE_REFSEQ_TO_CHR
        if nc is not None and nc in ref_map:
            return ref_map[nc]
        if tok.isdigit() and 1 <= int(tok) <= max_auto and tok == str(int(tok)):
            return f"chr{int(tok)}"
        if tok.startswith("chr") and tok[3:].isdigit() and 1 <= int(tok[3:]) <= max_auto and tok == f"chr{int(tok[3:])}":
            return tok
        if tok in ("X", "chrX"): return "chrX"
        if tok in ("Y", "chrY"): return "chrY"
        if tok in ("M", "MT", "chrM", "chrMT"): return "chrM"
        return tok
    if nc is not None:
        if nc in _YEAST_REFSEQ_TO_CHR: return _YEAST_REFSEQ_TO_CHR[nc]
        if nc == "NC_001224": return "chrM"
    if tok in _YEAST_CHR_SET: return tok
    if tok in _YEAST_ROMAN_SET: return f"chr{tok}"
    if tok in ("Mito", "chrMito", "M", "MT", "chrM", "chrMT"): return "chrM"
    return tok


class SplitGuard:
    """Enforces ``CORDUROY_DEV_LOCK.json`` seal and positive ``DEV`` chromosome allow-lists."""

    def __init__(self, lock_path: str | Path | None = None) -> None:
        self.lock_path: Path = DEFAULT_LOCK_PATH if lock_path is None else Path(lock_path)
        self.lock_payload: dict[str, Any] = self._verify_lock_file(self.lock_path)

    @staticmethod
    def _verify_lock_file(path: Path) -> dict[str, Any]:
        if not path.is_file():
            raise PermissionError(f"Split lock file missing: {path}")
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception as exc:
            raise PermissionError(f"Failed to parse split lock {path}: {exc}") from exc
        if not isinstance(data, dict) or data.get("mode") != "DEV_ONLY":
            raise PermissionError(f"Split lock mode must be 'DEV_ONLY', got {data!r}")
        if data.get("val_dev_sealed") is not True or data.get("vault_final_sealed") is not True:
            raise PermissionError("Both VAL_DEV and VAULT_FINAL must remain sealed (True)")
        return data

    @staticmethod
    def canonicalize_chrom(species: str, raw_chrom: str) -> str:
        return canonicalize_chrom(species, raw_chrom)

    def is_dev_chrom(self, species: str, raw_chrom: str) -> bool:
        sp = normalize_species(species)
        canon = canonicalize_chrom(sp, raw_chrom)
        return (canon not in SEALED_CHROMS_BY_SPECIES[sp]) and (canon in DEV_CHROMS_BY_SPECIES[sp])

    def assert_dev_chrom(self, species: str, raw_chrom: str) -> str:
        sp = normalize_species(species)
        canon = canonicalize_chrom(sp, raw_chrom)
        if canon in SEALED_CHROMS_BY_SPECIES[sp]:
            raise PermissionError(f"Blocked SEALED contig {raw_chrom!r} (-> {canon!r}) for {sp}")
        if canon not in DEV_CHROMS_BY_SPECIES[sp]:
            raise PermissionError(f"Blocked non-DEV contig {raw_chrom!r} (-> {canon!r}) for {sp}")
        return canon

    @staticmethod
    def check_path_allowed(path: str | Path) -> Path:
        if not isinstance(path, (str, Path)):
            raise TypeError(f"path must be str or Path, got {type(path)!r}")
        raw_str = str(path)
        p_obj = Path(raw_str)
        cands = [raw_str]
        try:
            res = str(p_obj.resolve(strict=False))
            if res != raw_str: cands.append(res)
        except OSError:
            pass
        for cand in cands:
            low = cand.lower()
            for tok in FORBIDDEN_PATH_TOKENS:
                if tok in low:
                    raise PermissionError(f"SplitGuard blocked held-out path token {tok!r} in {raw_str!r}")
        return p_obj


_DEFAULT_GUARD: SplitGuard | None = None


def _get_default_guard() -> SplitGuard:
    global _DEFAULT_GUARD
    if _DEFAULT_GUARD is None:
        _DEFAULT_GUARD = SplitGuard()
    return _DEFAULT_GUARD


def is_dev_chrom(species: str, raw_chrom: str) -> bool: return _get_default_guard().is_dev_chrom(species, raw_chrom)
def assert_dev_chrom(species: str, raw_chrom: str) -> str: return _get_default_guard().assert_dev_chrom(species, raw_chrom)


def check_path_allowed(path: str | Path) -> Path:
    _get_default_guard()
    return SplitGuard.check_path_allowed(path)


def assert_annotation_free_inputs(meta: Mapping[str, Any] | None) -> None:
    """Firewall rejecting landmark, gene-annotation, splice, or peak keys in Increment 1."""
    if meta is None:
        return
    if not isinstance(meta, Mapping):
        raise ValueError(f"meta must be a Mapping or None, got {type(meta)!r}")

    def _scan(mapping: Mapping[str, Any], prefix: str = "") -> None:
        for raw_key, val in mapping.items():
            key_str = str(raw_key)
            key_low = key_str.lower()
            full_key = f"{prefix}.{key_str}" if prefix else key_str
            parts = [p for p in re.split(r"[^a-z0-9]+", key_low) if p]
            for tok in _FORBIDDEN_ANNOTATION_KEY_TOKENS:
                if tok in key_low or tok in parts:
                    raise ValueError(f"Annotation firewall rejected key {full_key!r} (matched {tok!r})")
            if isinstance(val, (str, Path)):
                if str(val).lower().endswith((".gtf", ".gtf.gz", ".gff", ".gff.gz", ".gff3", ".gff3.gz")):
                    raise ValueError(f"Annotation firewall rejected file {str(val)!r} at {full_key!r}")
            elif isinstance(val, Mapping):
                _scan(val, full_key)

    _scan(meta)


def sha256_file(path: str | Path, chunk_bytes: int = 1 << 20) -> str:
    """Compute streaming SHA256 hex digest of an allowed file."""
    p = check_path_allowed(path)
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for blk in iter(lambda: fh.read(chunk_bytes), b""):
            h.update(blk)
    return h.hexdigest()


@dataclass(frozen=True)
class FieldManifest:
    """SHA256-locked manifest for annotation-blind Increment-1 sequence field projection."""

    species: str
    split_name: str = "DEV"
    allowed_chroms: tuple[str, ...] = ()
    fasta_sha256: str = ""
    mask_sha256: str = "NONE"
    channel: str = "WW-SS"
    omega: float = 2.0 * math.pi / 10.3
    phi0_rad: float = math.pi
    window_bp: int = 147
    taper: str = "dpss"
    taper_nw: float = 1.0
    min_unmasked_bonds: int = 96
    halo_bp: int = 256
    annotations_supplied: bool = False
    metadata: dict[str, Any] = field(default_factory=dict)
    manifest_sha256: str = ""

    def __post_init__(self) -> None:
        sp = normalize_species(self.species)
        object.__setattr__(self, "species", sp)
        if self.split_name != "DEV":
            raise PermissionError(f"FieldManifest split_name must be 'DEV', got {self.split_name!r}")
        if self.annotations_supplied is not False:
            raise ValueError("FieldManifest requires annotations_supplied=False in Increment 1")
        assert_annotation_free_inputs(self.metadata)
        guard = _get_default_guard()
        chroms = tuple(guard.assert_dev_chrom(sp, c) for c in (self.allowed_chroms or DEV_CHROMS_BY_SPECIES[sp]))
        object.__setattr__(self, "allowed_chroms", chroms)
        if not math.isfinite(self.omega) or self.omega <= 0.0 or abs(math.sin(self.phi0_rad)) > 1e-12:
            raise ValueError(f"Invalid omega={self.omega!r} or non-RC-even phi0_rad={self.phi0_rad!r}")
        computed = self._compute_payload_sha256()
        if not self.manifest_sha256:
            object.__setattr__(self, "manifest_sha256", computed)
        elif self.manifest_sha256 != computed:
            raise ValueError(f"FieldManifest SHA256 mismatch: {self.manifest_sha256!r} != {computed!r}")

    def _payload_without_digest(self) -> dict[str, Any]:
        return {
            "species": self.species, "split_name": self.split_name, "allowed_chroms": list(self.allowed_chroms),
            "fasta_sha256": self.fasta_sha256, "mask_sha256": self.mask_sha256, "channel": self.channel,
            "omega": float(self.omega), "phi0_rad": float(self.phi0_rad), "window_bp": int(self.window_bp),
            "taper": self.taper, "taper_nw": float(self.taper_nw), "min_unmasked_bonds": int(self.min_unmasked_bonds),
            "halo_bp": int(self.halo_bp), "annotations_supplied": bool(self.annotations_supplied), "metadata": dict(self.metadata),
        }

    def _compute_payload_sha256(self) -> str:
        return hashlib.sha256(json.dumps(self._payload_without_digest(), sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()

    def verify(self) -> str:
        _get_default_guard()
        assert_annotation_free_inputs(self.metadata)
        expected = self._compute_payload_sha256()
        if self.manifest_sha256 != expected:
            raise ValueError(f"FieldManifest digest tampered: {self.manifest_sha256!r} != {expected!r}")
        return expected

    def to_dict(self) -> dict[str, Any]:
        return {**self._payload_without_digest(), "manifest_sha256": self.manifest_sha256}

    def to_json(self, path: str | Path | None = None) -> str:
        self.verify()
        txt = json.dumps(self.to_dict(), indent=2, sort_keys=True)
        if path is not None:
            p = check_path_allowed(path)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(txt + "\n", encoding="utf-8")
        return txt

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> FieldManifest:
        if not isinstance(data, Mapping) or not str(data.get("manifest_sha256", "")):
            raise ValueError("FieldManifest mapping must include non-empty 'manifest_sha256'")
        return cls(
            species=str(data["species"]), split_name=str(data.get("split_name", "DEV")),
            allowed_chroms=tuple(str(c) for c in data.get("allowed_chroms", ())),
            fasta_sha256=str(data.get("fasta_sha256", "")), mask_sha256=str(data.get("mask_sha256", "NONE")),
            channel=str(data.get("channel", "WW-SS")), omega=float(data.get("omega", 2.0 * math.pi / 10.3)),
            phi0_rad=float(data.get("phi0_rad", math.pi)), window_bp=int(data.get("window_bp", 147)),
            taper=str(data.get("taper", "dpss")), taper_nw=float(data.get("taper_nw", 1.0)),
            min_unmasked_bonds=int(data.get("min_unmasked_bonds", 96)), halo_bp=int(data.get("halo_bp", 256)),
            annotations_supplied=bool(data.get("annotations_supplied", False)),
            metadata=dict(data.get("metadata", {})), manifest_sha256=str(data["manifest_sha256"]),
        )

    @classmethod
    def from_json(cls, text_or_path: str | Path) -> FieldManifest:
        if isinstance(text_or_path, Path) or (isinstance(text_or_path, str) and not text_or_path.lstrip().startswith("{")):
            raw = check_path_allowed(text_or_path).read_text(encoding="utf-8")
        elif isinstance(text_or_path, str):
            raw = text_or_path
        else:
            raise TypeError(f"text_or_path must be str or Path, got {type(text_or_path)!r}")
        payload = json.loads(raw)
        if not isinstance(payload, Mapping):
            raise ValueError("FieldManifest JSON root must be an object")
        return cls.from_dict(payload)
