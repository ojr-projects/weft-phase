"""Chromatin-free TSS/CTSS ingestion, clustering, Frame-RepSplit, and Poisson thinning.

Supports stranded 1-bp CTSS/BED/BedGraph/YeasTSS/GSE233927/EPDnew tables, raw SAM/BAM
5'-end streaming (MAPQ, AS-XS, soft-clip/5'-G cap trim, short-insert PE PRO-seq filter),
chromatin-free local-window dominant-TSS & IQR breadth clustering mapped to protein-coding
GFF3/GTF genes, biological-replicate Frame-RepSplit, and molecule-deduplicated 50/50
Poisson thinning for n=1 PE libraries.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import gzip
from pathlib import Path
import re
import shutil
import subprocess
from typing import Any, Iterator, Mapping, Sequence

import numpy as np

from .guard import SplitGuard, check_path_allowed

_COMPLEMENT_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_DEL_RE = re.compile(r"\^[ACGTNacgtn]+")
_MD_LEAD_MISMATCH_RE = re.compile(r"^0([ACGTacgt])")
_MD_TRAIL_MISMATCH_RE = re.compile(r"([ACGTacgt])0$")


@dataclass(frozen=True)
class GeneModel:
    """Annotated protein-coding gene with 0-based half-open CDS intervals."""

    gene_id: str
    chrom: str
    strand: str
    start0: int
    end0: int
    cds_intervals_0: tuple[tuple[int, int], ...]

    @property
    def first_cds_base0(self) -> int:
        return self.cds_intervals_0[0][0] if self.strand == "+" else self.cds_intervals_0[-1][1] - 1


@dataclass(frozen=True)
class TSSCall:
    """Chromatin-free dominant TSS cluster linked to a downstream coding gene."""

    gene_id: str
    chrom: str
    strand: str
    tss_pos0: int
    weighted_mean_pos0: float
    total_tags: float
    dominant_tags: float
    iqr_bp: float
    utr5_len_bp: int
    cds_intervals_rel_bp: tuple[tuple[float, float], ...]
    promoter_seq: str | None = None
    is_primary_gene_tss: bool = True


def reverse_complement(seq: str) -> str:
    """Return exact Watson-Crick reverse complement preserving case."""
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def open_text_file(path: Path) -> Any:
    """Open plain text or gzip-compressed text file."""
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open("r", encoding="utf-8")


def _validate_strand(strand: str) -> str:
    s = strand.strip()
    if s not in ("+", "-"):
        raise ValueError(f"Invalid genomic strand {strand!r}; expected '+' or '-'.")
    return s


def bed_five_prime_0(start0: int, end0: int, strand: str) -> int:
    """0-based 5' TSS coordinate from 0-based half-open BED [start0, end0)."""
    if end0 <= start0:
        raise ValueError(f"Invalid half-open interval [{start0}, {end0}).")
    return start0 if strand == "+" else end0 - 1


def extract_promoter_sequence(contig_seq: str, tss_pos0: int, strand: str, half_win: int = 550) -> str | None:
    """Extract 5'->3' promoter sequence [-half_win, +half_win] around tss_pos0."""
    s = _validate_strand(strand)
    left, right = tss_pos0 - half_win, tss_pos0 + half_win + 1
    if left < 0 or right > len(contig_seq):
        return None
    raw = contig_seq[left:right].upper()
    return raw if s == "+" else reverse_complement(raw)


def cds_intervals_to_relative_half_open(
    cds_intervals_0: Sequence[tuple[int, int]],
    tss_pos0: int,
    strand: str,
) -> tuple[tuple[float, float], ...]:
    """Convert genomic 0-based half-open CDS intervals to 5'->3' TSS-relative half-open."""
    s = _validate_strand(strand)
    out = [
        (float(s0 - tss_pos0), float(e0 - tss_pos0))
        if s == "+"
        else (float(tss_pos0 - e0 + 1), float(tss_pos0 - s0 + 1))
        for s0, e0 in cds_intervals_0
        if e0 > s0
    ]
    out.sort()
    return tuple(out)


def read_fasta_dev(path: str | Path, *, species_key: str, split_guard: SplitGuard) -> dict[str, str]:
    """Load DEV-only chromosome sequences from FASTA/FASTA.gz with first-line guard."""
    safe_path = check_path_allowed(path)
    seqs: dict[str, list[str]] = {}
    cur_chrom: str | None = None
    with open_text_file(safe_path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                chrom = line[1:].split()[0]
                if not split_guard.is_dev_chrom(species_key, chrom):
                    cur_chrom = None
                    continue
                cur_chrom = chrom
                seqs[chrom] = []
            elif cur_chrom is not None:
                seqs[cur_chrom].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def _detect_ctss_format(path: Path, fmt: str) -> str:
    if fmt != "auto":
        return fmt.lower()
    name = path.name.lower()
    if name.endswith((".tss.txt.gz", ".tss.txt")):
        return "gse233927_tss"
    if ".ctss" in name:
        return "yeastss_ctss"
    if ".bedgraph" in name or ".bg" in name:
        return "bedgraph"
    return "bed"


def parse_ctss_file(
    path: str | Path,
    *,
    species_key: str,
    split_guard: SplitGuard,
    fmt: str = "auto",
    strand_override: str | None = None,
    strict_1bp_bedgraph: bool = True,
) -> dict[tuple[str, str], dict[int, float]]:
    """Parse stranded 1-bp CTSS/BED/BedGraph/YeasTSS/GSE233927/EPDnew TSS files."""
    safe_path = check_path_allowed(path)
    resolved_fmt = _detect_ctss_format(safe_path, fmt)
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    header_cols: dict[str, int] | None = None

    with open_text_file(safe_path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith(("track ", "browser ")):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if resolved_fmt == "gse233927_tss" and header_cols is None:
                lower = [p.strip().lower() for p in parts]
                if any(tok in lower for tok in ("chr", "chrom", "peakid")):
                    header_cols = {name: idx for idx, name in enumerate(lower)}
                    continue
                header_cols = {}

            chrom_idx = (
                header_cols.get("chr", header_cols.get("chrom", 1 if "peakid" in header_cols else 0))
                if (resolved_fmt == "gse233927_tss" and header_cols)
                else 0
            )
            if chrom_idx >= len(parts):
                continue
            chrom = parts[chrom_idx]
            if not split_guard.is_dev_chrom(species_key, chrom):
                continue

            if resolved_fmt in ("bed", "epdnew"):
                if len(parts) < 6:
                    continue
                strand = _validate_strand(parts[5])
                score = float(parts[4]) if parts[4] not in (".", "") else 1.0
                pos0 = bed_five_prime_0(int(parts[1]), int(parts[2]), strand)
                if not split_guard.is_excluded_locus(species_key, chrom, pos0):
                    counts[(chrom, strand)][pos0] += score if score > 0.0 else 1.0
            elif resolved_fmt == "bedgraph":
                if len(parts) < 4:
                    continue
                start0, end0, val = int(parts[1]), int(parts[2]), float(parts[3])
                if val == 0.0:
                    continue
                strand = _validate_strand(strand_override) if strand_override else ("+" if val > 0.0 else "-")
                if strict_1bp_bedgraph and (end0 - start0) != 1:
                    raise ValueError(f"Non-1bp bedGraph record [{start0}, {end0}) in {safe_path.name}.")
                for p0 in range(start0, end0):
                    if not split_guard.is_excluded_locus(species_key, chrom, p0):
                        counts[(chrom, strand)][p0] += abs(val)
            elif resolved_fmt in ("yeastss_ctss", "ctss"):
                if len(parts) < 4:
                    continue
                pos0, strand, weight = int(parts[1]) - 1, _validate_strand(parts[2]), float(parts[3])
                if pos0 >= 0 and weight > 0.0 and not split_guard.is_excluded_locus(species_key, chrom, pos0):
                    counts[(chrom, strand)][pos0] += weight
            elif resolved_fmt == "gse233927_tss":
                if header_cols:
                    s_idx = header_cols.get("start", header_cols.get("pos", 2))
                    e_idx = header_cols.get("end", s_idx)
                    st_idx = header_cols.get("strand", 4)
                    sc_idx = header_cols.get("score", header_cols.get("tags", header_cols.get("count", -1)))
                    if max(s_idx, e_idx, st_idx) >= len(parts):
                        continue
                    s_val, e_val = int(parts[s_idx]), int(parts[e_idx])
                    strand = _validate_strand(parts[st_idx])
                    weight = float(parts[sc_idx]) if (0 <= sc_idx < len(parts)) else 1.0
                    pos0 = (
                        bed_five_prime_0(s_val - 1, e_val, strand)
                        if (e_idx != s_idx and e_val > s_val)
                        else s_val - 1
                    )
                else:
                    if len(parts) < 4:
                        continue
                    pos0, strand, weight = int(parts[1]) - 1, _validate_strand(parts[2]), float(parts[3])
                if pos0 >= 0 and weight > 0.0 and not split_guard.is_excluded_locus(species_key, chrom, pos0):
                    counts[(chrom, strand)][pos0] += weight
            else:
                raise ValueError(f"Unsupported CTSS format: {resolved_fmt!r}")

    return {k: dict(v) for k, v in counts.items()}


def find_samtools() -> str | None:
    """Locate samtools binary on PATH or standard mamba/system paths."""
    found = shutil.which("samtools")
    if found:
        return found
    for cand in ("/home/oliver/mamba/envs/analysis/bin/samtools", "/home/oliver/mamba/bin/samtools", "/usr/bin/samtools"):
        if Path(cand).is_file():
            return cand
    return None


def iter_sam_lines(path: Path) -> Iterator[str]:
    """Stream non-header SAM alignment lines from .sam, .sam.gz, or .bam."""
    if path.suffix.lower() == ".bam":
        try:
            import pysam  # type: ignore[import-not-found]
        except ImportError:
            pysam = None
        if pysam is not None:
            with pysam.AlignmentFile(str(path), "rb") as bam:
                for aln in bam.fetch(until_eof=True):
                    yield aln.to_string() + "\n"
            return
        samtools = find_samtools()
        if samtools is None:
            raise RuntimeError("BAM input requires 'samtools' on PATH or 'pysam' installed.")
        proc = subprocess.Popen([samtools, "view", str(path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if proc.stdout is None:
            raise RuntimeError("Failed to open samtools stdout pipe.")
        try:
            yield from proc.stdout
        finally:
            proc.stdout.close()
            if proc.wait() != 0:
                err = proc.stderr.read() if proc.stderr else ""
                raise RuntimeError(f"samtools view failed: {err.strip()}")
    else:
        with open_text_file(path) as fh:
            for line in fh:
                if not line.startswith("@"):
                    yield line


def parse_cigar_stats(cigar: str) -> tuple[int, int, int]:
    """Return (ref_consumed, leading_softclip, trailing_softclip) ignoring outer H clips."""
    ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
    if not ops:
        return 0, 0, 0
    ref_len = sum(n for n, op in ops if op in ("M", "D", "N", "=", "X"))
    trimmed = [op_pair for op_pair in ops if op_pair[1] != "H"]
    if not trimmed:
        return ref_len, 0, 0
    return ref_len, (trimmed[0][0] if trimmed[0][1] == "S" else 0), (trimmed[-1][0] if trimmed[-1][1] == "S" else 0)


def parse_sam_optional_tags(fields: Sequence[str]) -> tuple[int | None, int | None, str | None]:
    """Extract optional SAM tags AS:i, XS:i, and MD:Z."""
    as_score: int | None = None
    xs_score: int | None = None
    md_tag: str | None = None
    for tok in fields:
        if tok.startswith("AS:i:"):
            as_score = int(tok[5:])
        elif tok.startswith("XS:i:"):
            xs_score = int(tok[5:])
        elif tok.startswith("MD:Z:"):
            md_tag = tok[5:]
    return as_score, xs_score, md_tag


def parse_sam_bam_5prime(
    path: str | Path,
    *,
    species_key: str,
    split_guard: SplitGuard,
    min_mapq: int = 30,
    min_as_xs_gap: int = 10,
    trim_unencoded_5p_g: bool = True,
    short_insert_max_bp: int | None = None,
    paired_end: bool = False,
    require_read1: bool = True,
    max_softclip_5p: int = 5,
    return_molecules: bool = False,
) -> dict[tuple[str, str], dict[int, float]] | tuple[dict[tuple[str, str], dict[int, float]], list[tuple[str, str, int, int]]]:
    """Stream SAM/BAM 5' ends enforcing MAPQ, AS-XS, soft-clip/5'-G trim, and short-insert filter."""
    safe_path = check_path_allowed(path)
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    molecules: list[tuple[str, str, int, int]] = []

    for raw_line in iter_sam_lines(safe_path):
        parts = raw_line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        chrom = parts[2]
        if not split_guard.is_dev_chrom(species_key, chrom):
            continue
        flag = int(parts[1])
        if flag & 0x904:
            continue
        tlen_signed = int(parts[8])
        if paired_end:
            if not (flag & 0x2) or (require_read1 and not (flag & 0x40)):
                continue
            if abs(tlen_signed) <= 0 or (short_insert_max_bp is not None and abs(tlen_signed) > short_insert_max_bp):
                continue
        if int(parts[4]) < min_mapq:
            continue
        as_score, xs_score, md_tag = parse_sam_optional_tags(parts[11:])
        if as_score is not None and xs_score is not None and (as_score - xs_score) < min_as_xs_gap:
            continue
        ref_len, lead_s, trail_s = parse_cigar_stats(parts[5])
        if ref_len <= 0:
            continue
        pos0, seq, is_rev = int(parts[3]) - 1, parts[9].upper(), bool(flag & 0x10)
        strand = "-" if is_rev else "+"
        md_clean = _MD_DEL_RE.sub("", md_tag) if md_tag else None
        if not is_rev:
            if lead_s > max_softclip_5p:
                continue
            five_prime = pos0 + (1 if (trim_unencoded_5p_g and lead_s == 0 and seq.startswith("G") and md_clean and _MD_LEAD_MISMATCH_RE.match(md_clean)) else 0)
            three_prime = (pos0 + tlen_signed - 1) if (paired_end and tlen_signed > 0) else (pos0 + ref_len - 1)
        else:
            if trail_s > max_softclip_5p:
                continue
            aln_5p_rev = pos0 + ref_len - 1
            five_prime = aln_5p_rev - (1 if (trim_unencoded_5p_g and trail_s == 0 and seq.endswith("C") and md_clean and _MD_TRAIL_MISMATCH_RE.search(md_clean)) else 0)
            three_prime = (aln_5p_rev + tlen_signed + 1) if (paired_end and tlen_signed < 0) else pos0
        if five_prime < 0 or split_guard.is_excluded_locus(species_key, chrom, five_prime):
            continue
        counts[(chrom, strand)][five_prime] += 1.0
        if return_molecules:
            molecules.append((chrom, strand, five_prime, three_prime))

    out_counts = {k: dict(v) for k, v in counts.items()}
    return (out_counts, molecules) if return_molecules else out_counts


def poisson_thin_molecules_dedup(
    molecules: Sequence[tuple[str, str, int, int]],
    *,
    seed: int = 0,
) -> tuple[dict[tuple[str, str], dict[int, float]], dict[tuple[str, str], dict[int, float]], dict[str, Any]]:
    """Collapse exact (chrom, strand, 5', 3') PCR duplicates BEFORE 50/50 Poisson thinning."""
    unique_mols = sorted(set(molecules))
    draws = np.random.default_rng(seed).integers(0, 2, size=len(unique_mols))
    half1: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    half2: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for (chrom, strand, five_prime, _three_prime), bit in zip(unique_mols, draws):
        (half1 if int(bit) == 0 else half2)[(chrom, strand)][five_prime] += 1.0
    n_raw, n_unique = len(molecules), len(unique_mols)
    meta = {
        "governance_tag": "SINGLE_REP_TSS_POISSON_THINNING_ONLY",
        "scope": "panel_restricted",
        "n_raw_reads": n_raw,
        "n_unique_molecules": n_unique,
        "pcr_duplication_rate": (1.0 - n_unique / n_raw) if n_raw > 0 else 0.0,
        "n_half1": int(np.sum(draws == 0)),
        "n_half2": int(np.sum(draws == 1)),
        "seed": int(seed),
    }
    return {k: dict(v) for k, v in half1.items()}, {k: dict(v) for k, v in half2.items()}, meta


def _parse_gff_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        sep = "=" if "=" in item else (" " if " " in item else "")
        if sep:
            k, v = item.split(sep, 1)
            attrs[k.strip()] = v.strip().strip('"')
    return attrs


def parse_gff_protein_coding_genes(path: str | Path, *, species_key: str, split_guard: SplitGuard) -> list[GeneModel]:
    """Parse protein-coding gene CDS intervals from GFF3/GTF with first-line DEV guard."""
    safe_path = check_path_allowed(path)
    tx_to_gene: dict[str, str] = {}
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
    meta_by_gene: dict[str, tuple[str, str]] = {}

    with open_text_file(safe_path) as fh:
        for raw_line in fh:
            if not raw_line or raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom = parts[0]
            if not split_guard.is_dev_chrom(species_key, chrom):
                continue
            ftype, strand = parts[2], parts[6]
            if strand not in ("+", "-"):
                continue
            attrs = _parse_gff_attrs(parts[8])
            if ftype in ("mRNA", "transcript"):
                tx_id = attrs.get("ID", attrs.get("transcript_id", ""))
                parent = attrs.get("Parent", attrs.get("gene_id", tx_id)).split(",")[0]
                if tx_id and parent:
                    tx_to_gene[tx_id] = parent
            elif ftype == "CDS":
                s0, e0 = int(parts[3]) - 1, int(parts[4])
                if e0 <= s0:
                    continue
                parent_raw = attrs.get("gene_id", attrs.get("Parent", attrs.get("ID", ""))).split(",")[0]
                gene_id = tx_to_gene.get(parent_raw, parent_raw)
                if gene_id:
                    cds_by_gene[gene_id].append((s0, e0))
                    meta_by_gene[gene_id] = (chrom, strand)

    genes: list[GeneModel] = []
    for gene_id, intervals in sorted(cds_by_gene.items()):
        chrom, strand = meta_by_gene[gene_id]
        merged: list[tuple[int, int]] = []
        for s0, e0 in sorted(intervals):
            if merged and s0 <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e0))
            else:
                merged.append((s0, e0))
        genes.append(GeneModel(gene_id, chrom, strand, merged[0][0], merged[-1][1], tuple(merged)))
    return genes


def _weighted_iqr_5p_to_3p(pos_weights: Sequence[tuple[int, float]], strand: str) -> tuple[float, float]:
    coords = np.array([p for p, _ in pos_weights], dtype=np.float64)
    weights = np.array([w for _, w in pos_weights], dtype=np.float64)
    tot = float(np.sum(weights))
    if tot <= 0.0:
        return 0.0, 0.0
    directed = coords if strand == "+" else -coords
    order = np.argsort(directed)
    d_sorted, w_sorted = directed[order], weights[order]
    cdf = np.cumsum(w_sorted) / tot
    q25 = float(d_sorted[min(int(np.searchsorted(cdf, 0.25, side="left")), len(d_sorted) - 1)])
    q75 = float(d_sorted[min(int(np.searchsorted(cdf, 0.75, side="left")), len(d_sorted) - 1)])
    return float(np.sum(coords * weights) / tot), max(0.0, q75 - q25)


def call_chromatin_free_tss_clusters(
    ctss_by_chr_strand: Mapping[tuple[str, str], Mapping[int, float]],
    *,
    genes: Sequence[GeneModel],
    fasta_seqs: Mapping[str, str] | None = None,
    half_win: int = 550,
    cluster_half_w: int = 50,
    min_tags: float = 5.0,
    max_utr5_bp: int = 1000,
    max_downstream_into_cds_bp: int = 50,
) -> list[TSSCall]:
    """Call local-window (+/-50 bp) chromatin-free dominant TSS clusters mapped to genes."""
    genes_by_cs: dict[tuple[str, str], list[GeneModel]] = defaultdict(list)
    for g in genes:
        genes_by_cs[(g.chrom, g.strand)].append(g)

    raw_clusters: list[tuple[str, str, int, float, float, float, float]] = []
    for (chrom, strand), pos_map in sorted(ctss_by_chr_strand.items()):
        remaining = {int(p): float(w) for p, w in pos_map.items() if float(w) > 0.0}
        while remaining:
            t_dom = max(remaining, key=lambda p: (remaining[p], -p if strand == "+" else p))
            dom_w = remaining[t_dom]
            members = [(p, remaining[p]) for p in list(remaining.keys()) if abs(p - t_dom) <= cluster_half_w]
            for p, _ in members:
                del remaining[p]
            tot_w = float(sum(w for _, w in members))
            if tot_w >= min_tags:
                mean_pos0, iqr_bp = _weighted_iqr_5p_to_3p(members, strand)
                raw_clusters.append((chrom, strand, t_dom, mean_pos0, tot_w, dom_w, iqr_bp))

    best_by_gene: dict[str, TSSCall] = {}
    for chrom, strand, t_dom, mean_pos0, tot_w, dom_w, iqr_bp in raw_clusters:
        best_gene: GeneModel | None = None
        best_utr5: int | None = None
        for g in genes_by_cs.get((chrom, strand), ()):
            atg0 = g.first_cds_base0
            utr5 = (atg0 - t_dom) if strand == "+" else (t_dom - atg0)
            if -max_downstream_into_cds_bp <= utr5 <= max_utr5_bp:
                if best_utr5 is None or abs(utr5) < abs(best_utr5):
                    best_utr5, best_gene = utr5, g
        if best_gene is None or best_utr5 is None:
            continue
        prom_seq: str | None = None
        if fasta_seqs is not None and chrom in fasta_seqs:
            prom_seq = extract_promoter_sequence(fasta_seqs[chrom], t_dom, strand, half_win=half_win)
            if prom_seq is None:
                continue
        rel_cds = cds_intervals_to_relative_half_open(best_gene.cds_intervals_0, t_dom, strand)
        call = TSSCall(
            best_gene.gene_id, chrom, strand, t_dom, mean_pos0, tot_w, dom_w, iqr_bp, int(best_utr5), rel_cds, prom_seq, True
        )
        prev = best_by_gene.get(best_gene.gene_id)
        if prev is None or call.total_tags > prev.total_tags:
            best_by_gene[best_gene.gene_id] = call

    return sorted(best_by_gene.values(), key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id))


def evaluate_frame_repsplit(
    rep1_calls: Sequence[TSSCall],
    rep2_ctss_by_chr_strand: Mapping[tuple[str, str], Mapping[int, float]],
    *,
    search_half_w: int = 50,
    min_rep2_tags: float = 3.0,
) -> dict[str, Any]:
    """Biological-replicate Frame-RepSplit: Rep 1 fixes anchor; Rep 2 measures sigma_TSS."""
    shifts: list[float] = []
    confirmed_ids: list[str] = []
    for call in rep1_calls:
        pos_map = rep2_ctss_by_chr_strand.get((call.chrom, call.strand))
        if not pos_map:
            continue
        local = [(int(p), float(w)) for p, w in pos_map.items() if abs(int(p) - call.tss_pos0) <= search_half_w and float(w) > 0.0]
        if float(sum(w for _, w in local)) < min_rep2_tags:
            continue
        t_rep2 = max(local, key=lambda pw: (pw[1], -pw[0] if call.strand == "+" else pw[0]))[0]
        shifts.append(float(t_rep2 - call.tss_pos0) if call.strand == "+" else float(call.tss_pos0 - t_rep2))
        confirmed_ids.append(call.gene_id)

    arr = np.asarray(shifts, dtype=np.float64)
    n_total, n_conf = len(rep1_calls), int(arr.size)
    if n_conf >= 2:
        sigma_sd = float(np.std(arr, ddof=1) / np.sqrt(2.0))
        sigma_mad = float((1.4826 * np.median(np.abs(arr - np.median(arr)))) / np.sqrt(2.0))
        mean_shift, frac_0, frac_3 = float(np.mean(arr)), float(np.mean(arr == 0.0)), float(np.mean(np.abs(arr) <= 3.0))
    else:
        sigma_sd = sigma_mad = mean_shift = float("nan")
        frac_0 = frac_3 = 0.0
    return {
        "n_rep1_calls": n_total,
        "n_rep2_confirmed": n_conf,
        "confirmation_rate": (n_conf / n_total) if n_total > 0 else 0.0,
        "mean_signed_shift_bp": mean_shift,
        "sigma_tss_bp": sigma_sd,
        "sigma_tss_mad_bp": sigma_mad,
        "frac_exact_0bp": frac_0,
        "frac_within_3bp": frac_3,
        "shifts_bp": arr,
        "confirmed_gene_ids": confirmed_ids,
    }
