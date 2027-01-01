"""Physical nucleosome dyad & fragment midpoint extraction for EXP T-TSS Stage 1.

Supports:
- BigWig chemical/cleavage dyad tracks (pyBigWig or injected reader; cut-offset aware).
- Paired-end SAM/BAM & fragment TSV dual-stratum midpoint extraction emitting BOTH
  ``core_142_152`` (Tier 1B, Regime 4A) and ``mono_120_170`` (Tier 2, Regime 4B) with
  exact 0-bp +/- strand symmetry via half-base coordinate ``mid_2x = start0 + end0 - 1``
  plus Micro-C inward vs outward/chimeric diagnostic tallies (S1A-1).
- Single-end (SE) MNase shifted handler (+73 bp or cross-correlation shift) tagged
  ``TIER3_AGGREGATE_ONLY`` and hard-refused for per-promoter Tier 1/2 discovery.
- 4-shard 32-bit bowtie2 streaming Top-2 ``(AS_best, AS_second)`` MapReduce merger
  for 14.55 Gb hexaploid wheat in O(K) RAM.

Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import bisect
from collections import defaultdict
from dataclasses import dataclass
import heapq
from pathlib import Path
from typing import Any, Iterator, Mapping, Sequence

import numpy as np

from .guard import SplitGuard, check_path_allowed
from .starts_adapter import iter_sam_lines, open_text_file, parse_cigar_stats, parse_sam_optional_tags

TIER3_CAP = "TIER3_AGGREGATE_ONLY"
DISCOVERY_PER_PROMOTER_TIERS = frozenset({"TIER_1A", "TIER_1B", "TIER_2"})


@dataclass(frozen=True)
class PromoterAnchor:
    """Stranded 0-based TSS coordinate for physical midpoint histogram accumulation."""

    gene_id: str
    chrom: str
    strand: str
    tss_pos0: int


def validate_assay_for_tier(profile_bundle: Mapping[str, Any], requested_tier: str) -> None:
    """Hard-refuse passing SE-MNase / TIER3_AGGREGATE_ONLY bundles to per-promoter tiers."""
    cap = str(profile_bundle.get("assay_tier_cap", ""))
    req = requested_tier.upper()
    if cap == TIER3_CAP and req in DISCOVERY_PER_PROMOTER_TIERS:
        raise PermissionError(
            f"Hard refusal: assay tagged {cap!r} cannot be passed to per-promoter tier {req!r}."
        )


def _index_anchors_by_chrom(
    anchors: Sequence[PromoterAnchor],
    *,
    species_key: str,
    split_guard: SplitGuard,
) -> tuple[dict[str, list[tuple[int, int, str]]], list[PromoterAnchor]]:
    kept: list[PromoterAnchor] = []
    by_chrom: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for anc in anchors:
        if not split_guard.is_dev_chrom(species_key, anc.chrom):
            continue
        if split_guard.is_excluded_locus(species_key, anc.chrom, anc.tss_pos0):
            continue
        by_chrom[anc.chrom].append((anc.tss_pos0, len(kept), anc.strand))
        kept.append(anc)
    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda t: t[0])
    return by_chrom, kept


def _accumulate_mid2x_into_hist(
    hist: np.ndarray,
    chrom_anchors: Sequence[tuple[int, int, str]],
    chrom_tss_sorted: Sequence[int],
    mid_2x: int,
    weight: float,
    half_win: int,
    half_base_mode: str = "split",
) -> None:
    """Accumulate ``mid_2x = start0 + end0 - 1`` with exact 0-bp +/- strand symmetry."""
    approx_pos = mid_2x // 2
    lo = bisect.bisect_left(chrom_tss_sorted, approx_pos - half_win - 1)
    hi = bisect.bisect_right(chrom_tss_sorted, approx_pos + half_win + 1)
    n_bins = hist.shape[1]
    for pos_idx in range(lo, hi):
        tss_pos0, row_idx, strand = chrom_anchors[pos_idx]
        rel_2x = (mid_2x - 2 * tss_pos0) if strand == "+" else (2 * tss_pos0 - mid_2x)
        if rel_2x % 2 == 0:
            b = (rel_2x // 2) + half_win
            if 0 <= b < n_bins:
                hist[row_idx, b] += weight
        elif half_base_mode == "split":
            b_lo, b_hi = ((rel_2x - 1) // 2) + half_win, ((rel_2x + 1) // 2) + half_win
            if 0 <= b_lo < n_bins:
                hist[row_idx, b_lo] += 0.5 * weight
            if 0 <= b_hi < n_bins:
                hist[row_idx, b_hi] += 0.5 * weight
        elif half_base_mode == "floor":
            b = (rel_2x // 2) + half_win
            if 0 <= b < n_bins:
                hist[row_idx, b] += weight
        else:
            raise ValueError(f"Unsupported half_base_mode {half_base_mode!r}.")


def extract_bigwig_dyad_profiles(
    path: str | Path,
    anchors: Sequence[PromoterAnchor],
    *,
    species_key: str,
    split_guard: SplitGuard,
    half_win: int = 500,
    cut_offset_bp: int = 0,
    bw_reader: Any | None = None,
) -> dict[str, Any]:
    """Extract stranded dyad profiles [-half_win, +half_win] from a bigWig track."""
    safe_path = check_path_allowed(path)
    by_chrom, kept = _index_anchors_by_chrom(anchors, species_key=species_key, split_guard=split_guard)
    offsets = np.arange(-half_win, half_win + 1, dtype=np.int32)
    mat = np.zeros((len(kept), offsets.size), dtype=np.float64)

    close_needed = False
    bw = bw_reader
    if bw is None:
        try:
            import pyBigWig  # type: ignore[import-not-found]
        except ImportError as exc:
            raise ImportError("pyBigWig is required for bigWig files unless bw_reader is provided.") from exc
        bw = pyBigWig.open(str(safe_path))
        close_needed = True

    try:
        chrom_sizes: Mapping[str, int] = bw.chroms()
        for chrom in sorted(chrom_sizes.keys()):
            if not split_guard.is_dev_chrom(species_key, chrom):
                continue
            anc_list = by_chrom.get(chrom)
            if not anc_list:
                continue
            chrom_len = int(chrom_sizes[chrom])
            for tss_pos0, row_idx, strand in anc_list:
                center = tss_pos0 + (cut_offset_bp if strand == "+" else -cut_offset_bp)
                start0, end0 = center - half_win, center + half_win + 1
                q_start, q_end = max(0, start0), min(chrom_len, end0)
                if q_end <= q_start:
                    continue
                vals = np.nan_to_num(np.asarray(bw.values(chrom, q_start, q_end, numpy=True), dtype=np.float64), nan=0.0)
                buf = np.zeros(offsets.size, dtype=np.float64)
                buf[(q_start - start0) : (q_end - start0)] = vals
                mat[row_idx] = buf if strand == "+" else buf[::-1]
    finally:
        if close_needed:
            bw.close()

    return {
        "offsets_bp": offsets,
        "dyad_profiles": mat,
        "anchors": kept,
        "assay_tier_cap": "TIER_1A",
        "cut_offset_bp": int(cut_offset_bp),
    }


def extract_pe_midpoint_histograms(
    path: str | Path,
    anchors: Sequence[PromoterAnchor],
    *,
    species_key: str,
    split_guard: SplitGuard,
    input_fmt: str = "auto",
    half_win: int = 500,
    min_mapq: int = 30,
    min_as_xs_gap: int | None = 10,
    dedup_pcr: bool = True,
    half_base_mode: str = "split",
    core_bounds: tuple[int, int] = (142, 152),
    mono_bounds: tuple[int, int] = (120, 170),
) -> dict[str, Any]:
    """Stream PE SAM/BAM or fragment TSV into dual core_142_152 + mono_120_170 histograms."""
    safe_path = check_path_allowed(path)
    fmt = ("sam" if safe_path.name.lower().endswith((".sam", ".sam.gz", ".bam")) else "tsv") if input_fmt == "auto" else input_fmt.lower()
    by_chrom, kept = _index_anchors_by_chrom(anchors, species_key=species_key, split_guard=split_guard)
    tss_sorted = {c: [t[0] for t in lst] for c, lst in by_chrom.items()}
    offsets = np.arange(-half_win, half_win + 1, dtype=np.int32)
    core_hist = np.zeros((len(kept), offsets.size), dtype=np.float64)
    mono_hist = np.zeros((len(kept), offsets.size), dtype=np.float64)
    seen_frags: set[tuple[str, int, int]] = set()
    stats = {
        "n_dev_records": 0,
        "n_pcr_dups_skipped": 0,
        "n_inward_120_170": 0,
        "n_inward_142_152": 0,
        "n_outward_or_same_strand": 0,
        "n_long_range_chimeric": 0,
    }
    core_lo, core_hi = core_bounds
    mono_lo, mono_hi = mono_bounds

    def _record_fragment(chrom: str, start0: int, end0: int, weight: float) -> None:
        frag_len = end0 - start0
        in_mono = mono_lo <= frag_len <= mono_hi
        in_core = core_lo <= frag_len <= core_hi
        if not (in_mono or in_core):
            return
        if dedup_pcr:
            key = (chrom, start0, end0)
            if key in seen_frags:
                stats["n_pcr_dups_skipped"] += 1
                return
            seen_frags.add(key)
        anc_list = by_chrom.get(chrom)
        mid_2x = start0 + end0 - 1
        if in_mono:
            stats["n_inward_120_170"] += 1
            if anc_list:
                _accumulate_mid2x_into_hist(mono_hist, anc_list, tss_sorted[chrom], mid_2x, weight, half_win, half_base_mode)
        if in_core:
            stats["n_inward_142_152"] += 1
            if anc_list:
                _accumulate_mid2x_into_hist(core_hist, anc_list, tss_sorted[chrom], mid_2x, weight, half_win, half_base_mode)

    if fmt == "tsv":
        with open_text_file(safe_path) as fh:
            for raw_line in fh:
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t") if "\t" in line else line.split()
                if len(parts) < 3:
                    continue
                chrom = parts[0]
                if not split_guard.is_dev_chrom(species_key, chrom):
                    continue
                start0, end0 = int(parts[1]), int(parts[2])
                weight = float(parts[3]) if len(parts) >= 4 else 1.0
                if end0 <= start0 or weight <= 0.0:
                    continue
                stats["n_dev_records"] += 1
                if (end0 - start0) > 1000:
                    stats["n_long_range_chimeric"] += 1
                    continue
                _record_fragment(chrom, start0, end0, weight)
    elif fmt == "sam":
        for raw_line in iter_sam_lines(safe_path):
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            chrom = parts[2]
            if not split_guard.is_dev_chrom(species_key, chrom):
                continue
            flag = int(parts[1])
            if (flag & 0x90C) or not (flag & 0x40) or int(parts[4]) < min_mapq:
                continue
            as_val, xs_val, _ = parse_sam_optional_tags(parts[11:])
            if min_as_xs_gap is not None and as_val is not None and xs_val is not None and (as_val - xs_val) < min_as_xs_gap:
                continue
            stats["n_dev_records"] += 1
            tlen = int(parts[8])
            if parts[6] not in ("=", chrom) or abs(tlen) > 1000:
                stats["n_long_range_chimeric"] += 1
                continue
            is_rev, mate_rev = bool(flag & 0x10), bool(flag & 0x20)
            inward = (is_rev != mate_rev) and ((not is_rev and tlen > 0) or (is_rev and tlen < 0))
            if not inward or not (flag & 0x2):
                stats["n_outward_or_same_strand"] += 1
                continue
            pos0, frag_len = int(parts[3]) - 1, abs(tlen)
            if not is_rev:
                start0, end0 = pos0, pos0 + frag_len
            else:
                ref_len = parse_cigar_stats(parts[5])[0]
                if ref_len <= 0:
                    continue
                end0, start0 = pos0 + ref_len, pos0 + ref_len - frag_len
            if start0 >= 0 and end0 > start0:
                _record_fragment(chrom, start0, end0, 1.0)
    else:
        raise ValueError(f"Unsupported input_fmt {input_fmt!r}; expected 'sam', 'tsv', or 'auto'.")

    tot_cls = stats["n_inward_120_170"] + stats["n_outward_or_same_strand"] + stats["n_long_range_chimeric"]
    stats["inward_120_170_fraction"] = stats["n_inward_120_170"] / tot_cls if tot_cls > 0 else 0.0
    stats["core_to_mono_ratio"] = stats["n_inward_142_152"] / stats["n_inward_120_170"] if stats["n_inward_120_170"] > 0 else 0.0
    return {
        "offsets_bp": offsets,
        "core_142_152": core_hist,
        "mono_120_170": mono_hist,
        "anchors": kept,
        "assay_tier_cap": "TIER_1B",
        "micro_c_diagnostics": stats,
    }


def estimate_se_cross_correlation_shift(
    plus_pos0: Sequence[int],
    minus_pos0: Sequence[int],
    *,
    min_lag: int = 80,
    max_lag: int = 200,
    default_shift_bp: int = 73,
) -> int:
    """Estimate SE MNase half-fragment shift from strand 5'-end cross-correlation."""
    if len(plus_pos0) < 10 or len(minus_pos0) < 10:
        return int(default_shift_bp)
    p_set = defaultdict(int)
    for p in plus_pos0:
        p_set[int(p)] += 1
    m_set = defaultdict(int)
    for m in minus_pos0:
        m_set[int(m)] += 1
    best_lag, best_score = 2 * default_shift_bp, -1
    for lag in range(min_lag, max_lag + 1):
        score = sum(w * m_set.get(p + lag, 0) for p, w in p_set.items())
        if score > best_score:
            best_score, best_lag = score, lag
    return int(round(best_lag / 2.0)) if best_score > 0 else int(default_shift_bp)


def extract_se_shifted_histograms(
    path: str | Path,
    anchors: Sequence[PromoterAnchor],
    *,
    species_key: str,
    split_guard: SplitGuard,
    shift_bp: int | None = 73,
    half_win: int = 500,
    min_mapq: int = 30,
) -> dict[str, Any]:
    """Single-End MNase shifted handler tagged TIER3_AGGREGATE_ONLY (never Tier 1/2!)."""
    safe_path = check_path_allowed(path)
    by_chrom, kept = _index_anchors_by_chrom(anchors, species_key=species_key, split_guard=split_guard)
    tss_sorted = {c: [t[0] for t in lst] for c, lst in by_chrom.items()}
    offsets = np.arange(-half_win, half_win + 1, dtype=np.int32)
    hist = np.zeros((len(kept), offsets.size), dtype=np.float64)

    parsed: list[tuple[str, bool, int]] = []
    plus_by_chr: dict[str, list[int]] = defaultdict(list)
    minus_by_chr: dict[str, list[int]] = defaultdict(list)
    for raw_line in iter_sam_lines(safe_path):
        parts = raw_line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        chrom = parts[2]
        if not split_guard.is_dev_chrom(species_key, chrom):
            continue
        flag = int(parts[1])
        if (flag & 0x904) or int(parts[4]) < min_mapq:
            continue
        ref_len = parse_cigar_stats(parts[5])[0]
        if ref_len <= 0:
            continue
        pos0, is_rev = int(parts[3]) - 1, bool(flag & 0x10)
        five_p = pos0 if not is_rev else (pos0 + ref_len - 1)
        parsed.append((chrom, is_rev, five_p))
        (minus_by_chr if is_rev else plus_by_chr)[chrom].append(five_p)

    if shift_bp is None:
        best_lag, best_score = 146, -1
        for lag in range(80, 201):
            sc = 0
            for ch, p_list in plus_by_chr.items():
                m_list = minus_by_chr.get(ch)
                if not m_list:
                    continue
                m_cnt: dict[int, int] = defaultdict(int)
                for m in m_list:
                    m_cnt[m] += 1
                sc += sum(m_cnt.get(p + lag, 0) for p in p_list)
            if sc > best_score:
                best_score, best_lag = sc, lag
        used_shift = int(round(best_lag / 2.0)) if (best_score > 0 and len(parsed) >= 20) else 73
    else:
        used_shift = int(shift_bp)
    for chrom, is_rev, five_p in parsed:
        dyad_pos0 = (five_p + used_shift) if not is_rev else (five_p - used_shift)
        anc_list = by_chrom.get(chrom)
        if dyad_pos0 >= 0 and anc_list:
            _accumulate_mid2x_into_hist(hist, anc_list, tss_sorted[chrom], 2 * dyad_pos0, 1.0, half_win, "floor")

    return {
        "offsets_bp": offsets,
        "se_shifted": hist,
        "anchors": kept,
        "shift_bp": used_shift,
        "n_reads_used": len(parsed),
        "assay_tier_cap": TIER3_CAP,
    }


def _iter_qname_groups(path: Path) -> Iterator[tuple[str, list[tuple[str, int, int, str, int, int, int | None, int | None, int]]]]:
    cur_qname: str | None = None
    buf: list[tuple[str, int, int, str, int, int, int | None, int | None, int]] = []
    for raw_line in iter_sam_lines(path):
        parts = raw_line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        flag = int(parts[1])
        if flag & 0x904:
            continue
        as_val, xs_val, _ = parse_sam_optional_tags(parts[11:])
        rec = (parts[2], flag, int(parts[3]) - 1, parts[5], int(parts[4]), int(parts[8]), as_val, xs_val, int(parts[7]) - 1)
        qname = parts[0]
        if cur_qname is None:
            cur_qname, buf = qname, [rec]
        elif qname == cur_qname:
            buf.append(rec)
        else:
            if qname < cur_qname:
                raise ValueError(
                    f"Shard {path.name!r} is not lexicographically QNAME-sorted ({qname!r} < {cur_qname!r}); sort by QNAME first."
                )
            yield cur_qname, buf
            cur_qname, buf = qname, [rec]
    if cur_qname is not None:
        yield cur_qname, buf


def _extract_shard_pair_candidates(
    shard_idx: int,
    recs: Sequence[tuple[str, int, int, str, int, int, int | None, int | None, int]],
    *,
    max_frag_len: int,
) -> tuple[list[tuple[int, int, str, int, int, int]], list[int]]:
    cands: list[tuple[int, int, str, int, int, int]] = []
    runners: list[int] = []
    r1_list = [r for r in recs if (r[1] & 0x40)]
    r2_list = [r for r in recs if (r[1] & 0x80)]
    if r1_list and r2_list:
        for r1 in r1_list:
            for r2 in r2_list:
                if r1[0] != r2[0] or bool(r1[1] & 0x10) == bool(r2[1] & 0x10):
                    continue
                if r1[8] >= 0 and r2[8] >= 0 and (r1[8] != r2[2] or r2[8] != r1[2]):
                    continue
                len1, len2 = parse_cigar_stats(r1[3])[0], parse_cigar_stats(r2[3])[0]
                if len1 <= 0 or len2 <= 0:
                    continue
                start0, end0 = min(r1[2], r2[2]), max(r1[2] + len1, r2[2] + len2)
                inward = (not bool(r1[1] & 0x10) and r1[2] <= r2[2]) or (not bool(r2[1] & 0x10) and r2[2] <= r1[2])
                if not inward or not (0 < (end0 - start0) <= max_frag_len):
                    continue
                as1, as2 = (r1[6] or 0), (r2[6] or 0)
                cands.append((as1 + as2, min(r1[4], r2[4]), r1[0], start0, end0, shard_idx))
                if r1[7] is not None and r2[7] is not None:
                    runners.append(r1[7] + r2[7])
                elif r1[7] is not None:
                    runners.append(r1[7] + as2)
                elif r2[7] is not None:
                    runners.append(as1 + r2[7])
    else:
        for chrom, flag, pos0, cigar, mapq, tlen, as_val, xs_val, _pnext0 in recs:
            frag_len = abs(tlen)
            if not (flag & 0x2) or not (flag & 0x40) or not (0 < frag_len <= max_frag_len):
                continue
            ref_len = parse_cigar_stats(cigar)[0]
            if ref_len <= 0:
                continue
            start0 = pos0 if not (flag & 0x10) else (pos0 + ref_len - frag_len)
            cands.append((as_val or 0, mapq, chrom, start0, start0 + frag_len, shard_idx))
            if xs_val is not None:
                runners.append(xs_val)
    return cands, runners


def merge_sharded_sam_top2(
    shard_paths: Sequence[str | Path],
    *,
    species_key: str,
    split_guard: SplitGuard,
    min_as_gap: int = 10,
    min_mapq: int = 0,
    max_frag_len: int = 1000,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Stream K query-name-ordered bowtie2 SAM shards in O(K) RAM keeping global Top-2 AS."""
    iters = [_iter_qname_groups(check_path_allowed(p)) for p in shard_paths]
    heap: list[tuple[str, int, list[tuple[str, int, int, str, int, int, int | None, int | None, int]]]] = []
    for idx, it in enumerate(iters):
        nxt = next(it, None)
        if nxt is not None:
            heapq.heappush(heap, (nxt[0], idx, nxt[1]))

    retained: list[dict[str, Any]] = []
    counters = {
        "n_qnames_seen": 0,
        "n_no_concordant": 0,
        "n_rejected_as_gap": 0,
        "n_rejected_mapq": 0,
        "n_rejected_non_dev": 0,
        "n_retained_dev": 0,
    }

    while heap:
        qname = heap[0][0]
        counters["n_qnames_seen"] += 1
        all_cands: list[tuple[int, int, str, int, int, int]] = []
        all_runners: list[int] = []
        while heap and heap[0][0] == qname:
            _, s_idx, recs = heapq.heappop(heap)
            cands, runners = _extract_shard_pair_candidates(s_idx, recs, max_frag_len=max_frag_len)
            all_cands.extend(cands)
            all_runners.extend(runners)
            nxt = next(iters[s_idx], None)
            if nxt is not None:
                heapq.heappush(heap, (nxt[0], s_idx, nxt[1]))

        if not all_cands:
            counters["n_no_concordant"] += 1
            continue
        all_cands.sort(key=lambda c: c[0], reverse=True)
        best = all_cands[0]
        second_scores = [c[0] for c in all_cands[1:]] + all_runners
        as_second = max(second_scores) if second_scores else None
        if as_second is not None and (best[0] - as_second) < min_as_gap:
            counters["n_rejected_as_gap"] += 1
            continue
        if not split_guard.is_dev_chrom(species_key, best[2]):
            counters["n_rejected_non_dev"] += 1
            continue
        if best[1] < min_mapq:
            counters["n_rejected_mapq"] += 1
            continue
        counters["n_retained_dev"] += 1
        retained.append(
            {
                "qname": qname,
                "chrom": best[2],
                "start0": best[3],
                "end0": best[4],
                "frag_len": best[4] - best[3],
                "as_best": best[0],
                "as_second": as_second,
                "as_gap": (best[0] - as_second) if as_second is not None else None,
                "winning_shard": best[5],
            }
        )

    return retained, counters
