"""WEFT-Phase: Map-Free Nucleosome Rotational Phasing & Dyad Overlay Toolkit.

Quickstart::

    weft-phase demo --plot demo.png
    weft-phase scan --events my_events.bed --fasta hg38.fa.gz --out scan.json --plot scan.png
    weft-phase overlay --events my_events.bed --dyads dyads.tsv.gz --fasta hg38.fa.gz --out overlay.json
    weft-phase check-dyads --dyads dyads.tsv.gz --fasta hg38.fa.gz
"""
from __future__ import annotations

__version__ = "1.1.0"

from weft_phase.analysis import (
    check_dyad_symmetry,
    run_demo,
    run_dyad_overlay,
    run_mapfree_scan,
)
from weft_phase.dsp import (
    ALL_FREQS,
    F0,
    F0_IDX,
    N_ON,
    T_BASE_147,
    T_STEP_146,
    load_mouse_templates,
    proj_gls_batch,
)

__all__ = [
    "__version__",
    "ALL_FREQS",
    "F0",
    "F0_IDX",
    "N_ON",
    "T_BASE_147",
    "T_STEP_146",
    "load_mouse_templates",
    "proj_gls_batch",
    "run_mapfree_scan",
    "run_dyad_overlay",
    "check_dyad_symmetry",
    "run_demo",
]
