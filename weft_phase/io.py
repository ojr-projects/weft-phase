"""Zero-Friction Genomic I/O for WEFT-Phase (FASTA, BED, VCF, TSV, optional masks)."""
from __future__ import annotations

import gzip
from collections import defaultdict
from pathlib import Path
import numpy as np

from weft_phase.dsp import BASE_LUT


def _open_text(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="ascii", errors="ignore")
    return open(path, "rt", encoding="ascii", errors="ignore")


def _expand_chrom_filter(chroms: set[str] | None) -> set[str] | None:
    if chroms is None:
        return None
    out: set[str] = set()
    for c in chroms:
        c = c.strip()
        if not c:
            continue
        out.add(c)
        if c.startswith("chr"):
            out.add(c[3:])
        else:
            out.add("chr" + c)
    return out


def load_fasta(path: str | Path, chroms: set[str] | None = None) -> dict[str, str]:
    """Load a plain or gzipped FASTA into `{chrom: UPPER_SEQ}` (optionally filtered to `chroms`)."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"FASTA file not found: {p}")
    want = _expand_chrom_filter(chroms)
    seqs: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with _open_text(p) as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if cur is not None and (want is None or cur in want):
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].strip().split()[0]
                buf = []
            elif cur is not None and (want is None or cur in want):
                buf.append(line.strip())
    if cur is not None and (want is None or cur in want):
        seqs[cur] = "".join(buf).upper()
    if not seqs:
        raise ValueError(f"No sequences loaded from FASTA: {p} (chrom filter={chroms})")
    return seqs


def _build_chrom_resolver(fasta_chroms: set[str]) -> dict[str, str]:
    """Map raw chromosome names (with or without 'chr' prefix) onto exact FASTA chromosome names."""
    res: dict[str, str] = {}
    for c in fasta_chroms:
        res[c] = c
        if c.startswith("chr"):
            res.setdefault(c[3:], c)
        else:
            res.setdefault("chr" + c, c)
    return res


def _detect_format(path: Path, fmt: str) -> str:
    if fmt != "auto":
        return fmt.lower()
    name = path.name.lower()
    if ".vcf" in name:
        return "vcf"
    if ".bed" in name:
        return "bed"
    return "tsv"


def load_events(
    path: str | Path,
    fasta_chroms: set[str],
    fmt: str = "auto",
    center: str = "start",
    group_col: int | None = None,
    pass_only: bool = True,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray] | None, dict[str, int]]:
    """Load 0-based event coordinates from BED, VCF, or TSV (plain or gzipped).

    Args:
        path: Input BED/VCF/TSV file path.
        fasta_chroms: Set of chromosome names present in the loaded FASTA.
        fmt: 'auto', 'bed', 'vcf', or 'tsv'.
        center: For BED files, 'start' (col 1), 'mid' ((col1+col2-1)//2, matching odd/even
                interval centers with --half-int), or '5p' (strand-aware: start on '+' else end-1).
        group_col: Optional 0-based column index for cluster/donor IDs (used for donor-flip inference).
        pass_only: For VCF files, retain only PASS / '.' records (default True).

    Returns:
        (pos_by_chrom, groups_by_chrom_or_None, qc_counts)
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Event file not found: {p}")
    kind = _detect_format(p, fmt)
    resolver = _build_chrom_resolver(fasta_chroms)

    by_c: dict[str, list[int]] = {c: [] for c in fasta_chroms}
    grp_by_c: dict[str, list[int]] | None = ({c: [] for c in fasta_chroms} if group_col is not None else None)
    grp_map: dict[str, int] = {}
    n_raw = n_kept = 0

    with _open_text(p) as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            # Skip header rows in TSV/BEDs (e.g., chrom\tpos or chrom\tstart\tend)
            if n_raw == 0 and kind in ("tsv", "bed"):
                try:
                    int(parts[1])
                except ValueError:
                    continue
            n_raw += 1
            c = resolver.get(parts[0])
            if c is None:
                continue
            if kind == "vcf":
                if pass_only and len(parts) > 6 and parts[6] not in ("PASS", "."):
                    continue
                try:
                    pos0 = int(parts[1]) - 1  # VCF is 1-based
                except ValueError:
                    continue
            elif kind == "bed":
                try:
                    st = int(parts[1])
                    en = int(parts[2]) if len(parts) > 2 else st + 1
                except ValueError:
                    continue
                if center == "mid":
                    pos0 = ((st + en - 1) // 2) if en > st else st
                elif center == "5p":
                    strand = parts[5].strip() if len(parts) > 5 else "+"
                    pos0 = st if strand != "-" else max(st, en - 1)
                else:
                    pos0 = st
            else:
                try:
                    pos0 = int(parts[1])
                except ValueError:
                    continue

            by_c[c].append(pos0)
            if grp_by_c is not None and group_col is not None:
                g_tok = parts[group_col] if group_col < len(parts) else "default"
                gid = grp_map.get(g_tok)
                if gid is None:
                    gid = len(grp_map)
                    grp_map[g_tok] = gid
                grp_by_c[c].append(gid)
            n_kept += 1

    pos_out = {c: np.asarray(v, dtype=np.int64) for c, v in by_c.items()}
    grp_out = ({c: np.asarray(v, dtype=np.int32) for c, v in grp_by_c.items()} if grp_by_c is not None else None)
    qc = {
        "format": kind,
        "n_raw_records": int(n_raw),
        "n_in_fasta_chroms": int(n_kept),
        "n_groups": int(len(grp_map)) if group_col is not None else 0,
    }
    return pos_out, grp_out, qc


def build_valid_window_masks(
    seqs: dict[str, str],
    include_bed: str | Path | None = None,
    exclude_beds: list[str | Path] | None = None,
    pad: int = 74,
) -> dict[str, np.ndarray]:
    """Build per-chromosome boolean masks where every base in [p-73 : p+74] is A/C/G/T and mask-valid."""
    resolver = _build_chrom_resolver(set(seqs.keys()))
    base_ok: dict[str, np.ndarray] = {}
    for c, s in seqs.items():
        codes = BASE_LUT[np.frombuffer(s.encode("ascii", errors="replace"), dtype=np.uint8)]
        if include_bed is not None:
            m = np.zeros(len(s), dtype=bool)
        else:
            m = codes < 4
        base_ok[c] = m

    if include_bed is not None:
        p_inc = Path(include_bed)
        if not p_inc.exists():
            raise FileNotFoundError(f"Include mask BED not found: {p_inc}")
        with _open_text(p_inc) as fh:
            for line in fh:
                if not line or line[0] == "#" or line.startswith(("track", "browser")):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                c = resolver.get(parts[0])
                if c is None:
                    continue
                base_ok[c][max(0, int(parts[1])) : int(parts[2])] = True
        for c, s in seqs.items():
            codes = BASE_LUT[np.frombuffer(s.encode("ascii", errors="replace"), dtype=np.uint8)]
            base_ok[c] &= codes < 4

    for eb in (exclude_beds or []):
        p_ex = Path(eb)
        if not p_ex.exists():
            raise FileNotFoundError(f"Exclude mask BED not found: {p_ex}")
        with _open_text(p_ex) as fh:
            for line in fh:
                if not line or line[0] == "#" or line.startswith(("track", "browser")):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                c = resolver.get(parts[0])
                if c is None:
                    continue
                base_ok[c][max(0, int(parts[1])) : int(parts[2])] = False

    win_ok: dict[str, np.ndarray] = {}
    for c, bm in base_ok.items():
        L = bm.size
        cs = np.concatenate([[0], np.cumsum(bm, dtype=np.int32)])
        w = np.zeros(L, dtype=bool)
        if L > 2 * pad + 2:
            # Valid if all 147 bases in [p-73 : p+74] are valid
            idx = np.arange(pad, L - pad, dtype=np.int64)
            w[idx] = (cs[idx + 74] - cs[idx - 73]) == 147
        win_ok[c] = w
    return win_ok
