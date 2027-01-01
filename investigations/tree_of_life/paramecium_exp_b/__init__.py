"""Paramecium tetraurelia Exp B (ISWI1 / ICOP IES excision fidelity) package."""
from __future__ import annotations

import importlib
from typing import Any

__all__ = [
    "DEFAULT_LOCK_PATH",
    "DEFAULT_SIZING_JSON_PATH",
    "EXPECTED_DEV_COUNT",
    "EXPECTED_MANIFEST_SHA256",
    "EXPECTED_MASKED_IES_LIST_SHA256",
    "EXPECTED_TOTAL_COUNT",
    "EXPECTED_VAULT_COUNT",
    "assert_dev_scaffold_only",
    "compute_canonical_manifest_sha256",
    "extract_scaffold_from_ies_id",
    "filter_gff3_to_dev_only",
    "generate_paramecium_lock_file",
    "is_dev_scaffold",
    "load_paramecium_lock",
    "normalize_scaffold_name",
    "sha256_file",
    "verify_table_dev_only",
    "verify_zero_vault_in_bam_header_or_reads",
    "write_dev_bed_from_fasta_index",
]


def __getattr__(name: str) -> Any:
    if name in __all__:
        mod = importlib.import_module("investigations.tree_of_life.paramecium_exp_b.exp_b_guard")
        return getattr(mod, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
