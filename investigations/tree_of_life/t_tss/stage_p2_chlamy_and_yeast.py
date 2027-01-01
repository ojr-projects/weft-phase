"""EXP T-TSS Stage 1 (P2): Chlamydomonas reinhardtii & Saccharomyces Evolutionary Suite.

Blinded Stage-1A physical-map & chromatin-free TSS staging + ceiling evaluation
strictly on DEV chromosomes (zero pos_lab sequence-to-outcome evaluation; VAULT_FINAL
100% sealed via first-line ``SplitGuard`` enforcement).
Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import argparse, gzip, hashlib, json, re, shutil, subprocess, sys, threading, time
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.ceiling_and_gates import evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.map_adapter import (
    PromoterAnchor, TIER3_CAP, _accumulate_mid2x_into_hist, estimate_se_cross_correlation_shift,
)
from investigations.tree_of_life.t_tss.pos_lab_bridge import build_promoter_holes_half_open
from investigations.tree_of_life.t_tss.starts_adapter import (
    TSSCall, evaluate_frame_repsplit,
    parse_cigar_stats, parse_gff_protein_coding_genes, parse_sam_optional_tags, read_fasta_dev,
)
from investigations.tree_of_life.t_tss.yeast_frame_h_aligner import (
    build_all_yeast_frame_h_pairs, call_tss_clusters_fast, evaluate_yeast_ceilings, save_yeast_staged_npzs,
)

STAGE1_ROOT = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
STAGED_DIR = STAGE1_ROOT / "staged" / "chlamy_yeast"
SCRATCH_DIR = STAGE1_ROOT / "scratch_chlamy_yeast"
BT2_DIR = STAGE1_ROOT / "bt2_idx"
OUT_JSON = REPO_ROOT / "results" / "t_tss" / "stage1a_ceiling_chlamy_and_yeast.json"
BOWTIE2_BIN = "/home/oliver/mamba/envs/depth/bin/bowtie2"
BOWTIE2_BUILD = "/home/oliver/mamba/envs/depth/bin/bowtie2-build"
THREADS, HALF_WIN_SEQ, HALF_WIN_HIST = 6, 550, 500
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_DEL_RE = re.compile(r"\^[ACGTNacgtn]+")
_MD_LEAD_RE = re.compile(r"^0([ACGTacgt])")
_MD_TRAIL_RE = re.compile(r"([ACGTacgt])0$")
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
_TL_LINKER = "ATCGTAGGCACCTGAAA"


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _ena_urls(srr: str, paired: bool) -> list[str]:
    digits, pfx = srr[3:], srr[:6]
    sub = "" if len(digits) == 6 else (f"00{digits[-1]}/" if len(digits) == 7 else (f"0{digits[-2:]}/" if len(digits) == 8 else f"{digits[-3:]}/"))
    base = f"ftp.sra.ebi.ac.uk/vol1/fastq/{pfx}/{sub}{srr}"
    return [f"{base}/{srr}_1.fastq.gz", f"{base}/{srr}_2.fastq.gz"] if paired else [f"{base}/{srr}.fastq.gz"]


def _download_ena(rel_url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = ""
    for attempt in range(3):
        for scheme in ("http", "ftp"):
            proc = subprocess.run(
                ["curl", "-fsSL", "--retry", "8", "--retry-delay", "4", "--retry-all-errors",
                 "--connect-timeout", "30", "--speed-time", "60", "--speed-limit", "1000",
                 "-C", "-", "-o", str(dest), f"{scheme}://{rel_url}"],
                capture_output=True, text=True,
            )
            if proc.returncode == 0 and dest.is_file() and dest.stat().st_size > 1000:
                if subprocess.run(["gzip", "-t", str(dest)], capture_output=True).returncode == 0:
                    return dest
                dest.unlink(missing_ok=True)
            last_err = proc.stderr.strip()
        time.sleep(5 * (attempt + 1))
    dest.unlink(missing_ok=True)
    raise RuntimeError(f"Failed downloading {rel_url}: {last_err}")


def _trim_tl_5p(seq: str) -> int:
    if len(seq) < 35:
        return -1
    if seq[:17] == _TL_LINKER:
        return 17
    for off in (0, 1, 2):
        sub = seq[off : off + 17]
        if len(sub) == 17 and sum(1 for a, b in zip(sub, _TL_LINKER) if a != b) <= 2:
            return off + 17
    return -1


def _stream_se_tss_run(
    srr: str, idx_prefix: Path, species_key: str, guard: SplitGuard, *,
    trim_mode: str = "none", min_mapq: int = 30, min_as_xs_gap: int = 10, trim_5p_g: bool = True,
) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, int]]:
    cache_p = SCRATCH_DIR / "cache" / f"tss_{species_key}_{srr}.json.gz"
    if cache_p.is_file():
        with gzip.open(cache_p, "rt", encoding="ascii") as fh:
            obj = json.load(fh)
        _log(f"    [TSS CACHE HIT {species_key} {srr}] {obj['stats']}")
        return {(k.split("|")[0], k.split("|")[1]): {int(p): float(w) for p, w in v.items()} for k, v in obj["counts"].items()}, obj["stats"]
    fq_path, t0 = SCRATCH_DIR / f"{srr}.fastq.gz", time.time()
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    stats = {"n_raw_reads": 0, "n_trimmed_kept": 0, "n_dev_mq_kept": 0, "n_g_trimmed": 0}
    try:
        _download_ena(_ena_urls(srr, False)[0], fq_path)
        t_feed = None
        if trim_mode == "none":
            bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--no-unal", "--no-hd", "-x", str(idx_prefix), "-U", str(fq_path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        else:
            bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--no-unal", "--no-hd", "-x", str(idx_prefix), "-U", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            if bt2.stdin is None:
                raise RuntimeError(f"bowtie2 stdin failed for {srr}")

        def _feeder() -> None:
            gz_p = subprocess.Popen(["gzip", "-dc", str(fq_path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            buf: list[str] = []
            try:
                while gz_p.stdout and (h_b := gz_p.stdout.readline()):
                    s = gz_p.stdout.readline().decode("ascii", "ignore").strip()
                    p = gz_p.stdout.readline().decode("ascii", "ignore")
                    q = gz_p.stdout.readline().decode("ascii", "ignore").strip()
                    stats["n_raw_reads"] += 1
                    if trim_mode == "tl_5p":
                        if (cut := _trim_tl_5p(s)) < 0:
                            continue
                        s, q = s[cut:], q[cut:]
                    elif trim_mode == "truseq_3p" and (ix := s.find("AGATCGGAAG")) >= 0:
                        s, q = s[:ix], q[:ix]
                    if len(s) >= 18:
                        stats["n_trimmed_kept"] += 1
                        buf.append(f"{h_b.decode('ascii', 'ignore')}{s}\n{p}{q}\n")
                        if len(buf) >= 4096:
                            bt2.stdin.write("".join(buf).encode("ascii")); buf.clear()
                if buf:
                    bt2.stdin.write("".join(buf).encode("ascii"))
            finally:
                bt2.stdin.close(); gz_p.stdout and gz_p.stdout.close(); gz_p.wait()

        t_feed = threading.Thread(target=_feeder, daemon=True) if trim_mode != "none" else None
        if t_feed is not None:
            t_feed.start()
        if bt2.stdout is None:
            raise RuntimeError(f"bowtie2 stdout failed for {srr}")
        for raw_b in bt2.stdout:
            ps = raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")
            if len(ps) < 11 or not guard.is_dev_chrom(species_key, ps[2]):
                continue
            chrom, flag = ps[2], int(ps[1])
            if (flag & 0x904) or int(ps[4]) < min_mapq:
                continue
            as_s, xs_s, md = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < min_as_xs_gap:
                continue
            rlen, ls, ts = parse_cigar_stats(ps[5])
            if rlen <= 0:
                continue
            pos0, seq, is_rev, md_c = int(ps[3]) - 1, ps[9].upper(), bool(flag & 0x10), (_MD_DEL_RE.sub("", md) if md else None)
            if (not is_rev and ls > 5) or (is_rev and ts > 5):
                continue
            gt = int(trim_5p_g and ((not is_rev and ls == 0 and seq.startswith("G") and bool(md_c and _MD_LEAD_RE.match(md_c))) or (is_rev and ts == 0 and seq.endswith("C") and bool(md_c and _MD_TRAIL_RE.search(md_c)))))
            fp = (pos0 + gt) if not is_rev else (pos0 + rlen - 1 - gt)
            if fp >= 0 and not guard.is_excluded_locus(species_key, chrom, fp):
                counts[(chrom, "-" if is_rev else "+")][fp] += 1.0
                stats["n_dev_mq_kept"] += 1; stats["n_g_trimmed"] += gt
        if t_feed is not None:
            t_feed.join()
        bt2.stdout.close(); bt2.wait()
    finally:
        fq_path.unlink(missing_ok=True)
    out = {k: dict(v) for k, v in counts.items()}
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(cache_p, "wt", encoding="ascii") as fh:
        json.dump({"stats": stats, "counts": {f"{k[0]}|{k[1]}": v for k, v in out.items()}}, fh)
    _log(f"    [TSS {species_key} {srr}] {stats['n_dev_mq_kept']}/{stats['n_raw_reads']} DEV kept ({time.time()-t0:.1f}s)")
    return out, stats


def _merge_ctss(maps: Sequence[Mapping[tuple[str, str], Mapping[int, float]]]) -> dict[tuple[str, str], dict[int, float]]:
    merged: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for mp in maps:
        for cs, pmap in mp.items():
            dst = merged[cs]
            for pos, w in pmap.items():
                dst[int(pos)] += float(w)
    return {k: dict(v) for k, v in merged.items()}


def _update_variant_pileup(
    chrom: str, pos0: int, cigar: str, seq: str,
    by_c: Mapping[str, tuple[list[int], list[tuple[int, int, str]]]],
    ref_seqs: Sequence[str], ref_cnt: np.ndarray, alt_cnt: np.ndarray, half_win: int,
) -> None:
    if (ent := by_c.get(chrom)) is None:
        return
    ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
    ref_span = sum(n for n, op in ops if op in ("M", "D", "N", "=", "X"))
    if ref_span <= 0:
        return
    tss_sorted, meta = ent
    for idx in range(bisect_left(tss_sorted, pos0 - half_win), bisect_right(tss_sorted, pos0 + ref_span + half_win)):
        tss0, row_i, strand = meta[idx]
        w_lo, w_hi, r_p, q_p, pseq = tss0 - half_win, tss0 + half_win + 1, pos0, 0, ref_seqs[row_i]
        for n, op in ops:
            if op in ("M", "=", "X"):
                ov_lo, ov_hi = max(r_p, w_lo), min(r_p + n, w_hi)
                q_off = q_p + (ov_lo - r_p)
                for k in range(ov_hi - ov_lo):
                    qb = seq[q_off + k]
                    if qb == "N":
                        continue
                    gp = ov_lo + k
                    j = (gp - w_lo) if strand == "+" else ((w_hi - 1) - gp)
                    rb = pseq[j] if strand == "+" else _COMP.get(pseq[j], "N")
                    if rb != "N":
                        arr = ref_cnt if qb == rb else alt_cnt
                        if arr[row_i, j] < 65535:
                            arr[row_i, j] += 1
                r_p += n; q_p += n
            elif op == "D":
                for gp in range(max(r_p, w_lo), min(r_p + n, w_hi)):
                    j = (gp - w_lo) if strand == "+" else ((w_hi - 1) - gp)
                    if alt_cnt[row_i, j] < 65535:
                        alt_cnt[row_i, j] += 1
                r_p += n
            elif op == "I":
                if w_lo <= r_p < w_hi:
                    j = (r_p - w_lo) if strand == "+" else ((w_hi - 1) - r_p)
                    if alt_cnt[row_i, j] < 65535:
                        alt_cnt[row_i, j] += 1
                q_p += n
            elif op == "S":
                q_p += n
            elif op == "N":
                r_p += n


def _index_anchors_local(anchors: Sequence[PromoterAnchor], sp: str, guard: SplitGuard) -> tuple[dict[str, tuple[list[int], list[tuple[int, int, str]]]], int]:
    by_c: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for row_i, anc in enumerate(anchors):
        if guard.is_dev_chrom(sp, anc.chrom):
            by_c[anc.chrom].append((anc.tss_pos0, row_i, anc.strand))
    out = {}
    for ch, lst in by_c.items():
        lst.sort(key=lambda t: t[0])
        out[ch] = ([t[0] for t in lst], lst)
    return out, len(anchors)


def _stream_pe_mnase_runs(
    srrs: Sequence[str], idx_prefix: Path, species_key: str, guard: SplitGuard,
    anchors: Sequence[PromoterAnchor], *, local_mode: bool = True, min_mapq: int = 30,
    split_halves_dedup: bool = True, half_seed: int = 42, pileup_seqs: Sequence[str] | None = None,
) -> dict[str, Any]:
    by_c, n_anc, w_len = *_index_anchors_local(anchors, species_key, guard), 2 * HALF_WIN_HIST + 1
    core_h1, core_h2, mono_h1, mono_h2 = np.zeros((n_anc, w_len)), np.zeros((n_anc, w_len)), np.zeros((n_anc, w_len)), np.zeros((n_anc, w_len))
    ref_cnt = np.zeros((n_anc, 2 * HALF_WIN_SEQ + 1), dtype=np.uint16) if pileup_seqs is not None else None
    alt_cnt = np.zeros((n_anc, 2 * HALF_WIN_SEQ + 1), dtype=np.uint16) if pileup_seqs is not None else None
    seen, stats = set(), {"n_dev_r1": 0, "n_pcr_dup": 0, "n_mono": 0, "n_core": 0}
    for srr in srrs:
        u1, u2 = _ena_urls(srr, True)
        p1, p2 = SCRATCH_DIR / f"{srr}_1.fastq.gz", SCRATCH_DIR / f"{srr}_2.fastq.gz"
        try:
            _download_ena(u1, p1); _download_ena(u2, p2)
            cmd = [BOWTIE2_BIN, "-p", str(THREADS), "--local" if local_mode else "--end-to-end", "-X", "1000", "--no-unal", "--no-hd", "-x", str(idx_prefix), "-1", str(p1), "-2", str(p2)]
            bt2 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            if bt2.stdout is None:
                raise RuntimeError(f"bowtie2 pipe failed for {srr}")
            for raw_b in bt2.stdout:
                ps = raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")
                if len(ps) < 11 or not guard.is_dev_chrom(species_key, ps[2]):
                    continue
                chrom, flag = ps[2], int(ps[1])
                if (flag & 0x90C) or not (flag & 0x2) or int(ps[4]) < min_mapq:
                    continue
                pos0 = int(ps[3]) - 1
                if ref_cnt is not None and alt_cnt is not None and pileup_seqs is not None:
                    _update_variant_pileup(chrom, pos0, ps[5], ps[9].upper(), by_c, pileup_seqs, ref_cnt, alt_cnt, HALF_WIN_SEQ)
                if not (flag & 0x40):
                    continue
                stats["n_dev_r1"] += 1
                tlen, is_rev, m_rev = int(ps[8]), bool(flag & 0x10), bool(flag & 0x20)
                fl = abs(tlen)
                in_m, in_c = (120 <= fl <= 170), (142 <= fl <= 152)
                if is_rev == m_rev or not ((not is_rev and tlen > 0) or (is_rev and tlen < 0)) or not (in_m or in_c):
                    continue
                rlen, ls, ts = parse_cigar_stats(ps[5])
                if rlen <= 0 or (not is_rev and ls > 5) or (is_rev and ts > 5):
                    continue
                s0, e0 = (pos0, pos0 + fl) if not is_rev else (pos0 + rlen - fl, pos0 + rlen)
                if s0 < 0 or e0 <= s0:
                    continue
                if (key := (chrom, s0, e0)) in seen:
                    stats["n_pcr_dup"] += 1; continue
                seen.add(key)
                bit = int(hashlib.blake2b(f"{half_seed}:{chrom}:{s0}:{e0}".encode(), digest_size=1).digest()[0] & 1) if split_halves_dedup else 0
                mid2x, ent = s0 + e0 - 1, by_c.get(chrom)
                if in_m:
                    stats["n_mono"] += 1
                    if ent is not None:
                        _accumulate_mid2x_into_hist(mono_h1 if bit == 0 else mono_h2, ent[1], ent[0], mid2x, 1.0, HALF_WIN_HIST, "split")
                if in_c:
                    stats["n_core"] += 1
                    if ent is not None:
                        _accumulate_mid2x_into_hist(core_h1 if bit == 0 else core_h2, ent[1], ent[0], mid2x, 1.0, HALF_WIN_HIST, "split")
            bt2.stdout.close(); bt2.wait()
        finally:
            p1.unlink(missing_ok=True); p2.unlink(missing_ok=True)
        _log(f"    [PE {species_key} {srr}] mono={stats['n_mono']} core={stats['n_core']} dup={stats['n_pcr_dup']}")
    return {"core_h1": core_h1, "core_h2": core_h2, "mono_h1": mono_h1, "mono_h2": mono_h2,
            "core_sum": core_h1 + core_h2, "mono_sum": mono_h1 + mono_h2, "ref_cnt": ref_cnt, "alt_cnt": alt_cnt, "stats": stats}


def _stream_se_mnase_runs(
    srrs: Sequence[str], idx_prefix: Path, species_key: str, guard: SplitGuard,
    anchors: Sequence[PromoterAnchor], *, shift_bp: int | None = None, min_mapq: int = 30, half_seed: int = 7,
) -> dict[str, Any]:
    by_c, n_anc = _index_anchors_local(anchors, species_key, guard)
    w_len = 2 * HALF_WIN_HIST + 1
    h1, h2 = np.zeros((n_anc, w_len)), np.zeros((n_anc, w_len))
    p_samp, m_samp, tags, first_c, n_reads = [], [], defaultdict(list), next(iter(by_c), ""), 0
    for srr in srrs:
        fq = SCRATCH_DIR / f"{srr}.fastq.gz"
        try:
            _download_ena(_ena_urls(srr, False)[0], fq)
            bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--no-unal", "--no-hd", "-x", str(idx_prefix), "-U", str(fq)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            if bt2.stdout is None:
                raise RuntimeError(f"bowtie2 pipe failed for {srr}")
            for raw_b in bt2.stdout:
                ps = raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")
                if len(ps) < 11 or not guard.is_dev_chrom(species_key, ps[2]):
                    continue
                chrom, flag = ps[2], int(ps[1])
                if (flag & 0x904) or int(ps[4]) < min_mapq or (rlen := parse_cigar_stats(ps[5])[0]) <= 0:
                    continue
                pos0, is_rev = int(ps[3]) - 1, bool(flag & 0x10)
                fp = pos0 if not is_rev else (pos0 + rlen - 1)
                tags[chrom].append((is_rev, fp)); n_reads += 1
                if chrom == first_c:
                    if not is_rev and len(p_samp) < 25000:
                        p_samp.append(fp)
                    elif is_rev and len(m_samp) < 25000:
                        m_samp.append(fp)
            bt2.stdout.close(); bt2.wait()
        finally:
            fq.unlink(missing_ok=True)
        _log(f"    [SE {species_key} {srr}] total_dev_reads={n_reads}")
    used_shift = int(shift_bp) if shift_bp is not None else estimate_se_cross_correlation_shift(p_samp, m_samp, default_shift_bp=73)
    rng = np.random.default_rng(half_seed)
    for chrom, tlist in tags.items():
        if (ent := by_c.get(chrom)) is None:
            continue
        for (is_rev, fp), bit in zip(tlist, rng.integers(0, 2, size=len(tlist))):
            if (dyad := (fp + used_shift) if not is_rev else (fp - used_shift)) >= 0:
                _accumulate_mid2x_into_hist(h1 if int(bit) == 0 else h2, ent[1], ent[0], 2 * dyad, 1.0, HALF_WIN_HIST, "floor")
    return {"se_h1": h1, "se_h2": h2, "se_sum": h1 + h2, "shift_bp": used_shift, "n_reads": n_reads, "assay_tier_cap": TIER3_CAP}


def _stream_f1_competitive_runs(
    srrs: Sequence[str], idx_prefix: Path, guard: SplitGuard,
    anchors_scer: Sequence[PromoterAnchor], anchors_spar: Sequence[PromoterAnchor], *,
    min_as_gap: int = 4, min_mapq: int = 10, shift_bp: int = 73, half_seed: int = 99,
) -> dict[str, Any]:
    by_sc, n_sc = _index_anchors_local(anchors_scer, "scer_R64", guard)
    by_sp, n_sp = _index_anchors_local(anchors_spar, "spar", guard)
    w_len = 2 * HALF_WIN_HIST + 1
    sc_h1, sc_h2, sp_h1, sp_h2 = np.zeros((n_sc, w_len)), np.zeros((n_sc, w_len)), np.zeros((n_sp, w_len)), np.zeros((n_sp, w_len))
    stats, rng = {"n_scer_dev": 0, "n_spar_dev": 0, "n_rejected_gap": 0}, np.random.default_rng(half_seed)
    for srr in srrs:
        fq = SCRATCH_DIR / f"{srr}.fastq.gz"
        try:
            _download_ena(_ena_urls(srr, False)[0], fq)
            bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--no-unal", "--no-hd", "-x", str(idx_prefix), "-U", str(fq)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            if bt2.stdout is None:
                raise RuntimeError(f"bowtie2 pipe failed for {srr}")
            for raw_b in bt2.stdout:
                ps = raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")
                if len(ps) < 11 or "::" not in ps[2]:
                    continue
                allele, chrom = ps[2].split("::", 1)
                sp_key = "scer_R64" if allele == "scer" else ("spar" if allele == "spar" else "")
                if not sp_key or not guard.is_dev_chrom(sp_key, chrom):
                    continue
                flag = int(ps[1])
                if (flag & 0x904) or int(ps[4]) < min_mapq or (rlen := parse_cigar_stats(ps[5])[0]) <= 0:
                    continue
                as_s, xs_s, _ = parse_sam_optional_tags(ps[11:])
                if as_s is not None and xs_s is not None and (as_s - xs_s) < min_as_gap:
                    stats["n_rejected_gap"] += 1; continue
                pos0, is_rev = int(ps[3]) - 1, bool(flag & 0x10)
                if (dyad := (pos0 + shift_bp) if not is_rev else (pos0 + rlen - 1 - shift_bp)) < 0:
                    continue
                bit = int(rng.integers(0, 2))
                if allele == "scer":
                    stats["n_scer_dev"] += 1
                    if (ent := by_sc.get(chrom)) is not None:
                        _accumulate_mid2x_into_hist(sc_h1 if bit == 0 else sc_h2, ent[1], ent[0], 2 * dyad, 1.0, HALF_WIN_HIST, "floor")
                else:
                    stats["n_spar_dev"] += 1
                    if (ent := by_sp.get(chrom)) is not None:
                        _accumulate_mid2x_into_hist(sp_h1 if bit == 0 else sp_h2, ent[1], ent[0], 2 * dyad, 1.0, HALF_WIN_HIST, "floor")
            bt2.stdout.close(); bt2.wait()
        finally:
            fq.unlink(missing_ok=True)
        _log(f"    [F1 {srr}] {stats}")
    return {"scer_h1": sc_h1, "scer_h2": sc_h2, "spar_h1": sp_h1, "spar_h2": sp_h2, "stats": stats}


def _pack_calls(calls: Sequence[TSSCall]) -> dict[str, np.ndarray]:
    holes = [json.dumps([[float(lo), float(hi)] for lo, hi in build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,), cds_intervals_rel_bp=c.cds_intervals_rel_bp)]) for c in calls]
    return {
        "offsets_bp": np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32),
        "gene_id": np.array([c.gene_id for c in calls], dtype=str), "chrom": np.array([c.chrom for c in calls], dtype=str),
        "strand": np.array([c.strand for c in calls], dtype=str), "tss_pos0": np.array([c.tss_pos0 for c in calls], dtype=np.int64),
        "total_tags": np.array([c.total_tags for c in calls], dtype=np.float32), "iqr_bp": np.array([c.iqr_bp for c in calls], dtype=np.float32),
        "utr5_len_bp": np.array([c.utr5_len_bp for c in calls], dtype=np.int32),
        "promoter_seq": np.array([c.promoter_seq or "" for c in calls], dtype=str), "holes_json": np.array(holes, dtype=str),
    }


def _rs_brief(res: Mapping[str, Any]) -> dict[str, Any]:
    return {k: (float(v) if isinstance(v, (float, np.floating)) else int(v)) for k, v in res.items() if k not in ("shifts_bp", "confirmed_gene_ids")}


def _mean_win(hist: np.ndarray, offs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    m = (offs >= 20.0) & (offs <= 160.0)
    sub = hist[:, m]
    tot = np.sum(sub, axis=1)
    return np.where(tot > 0.0, (sub @ offs[m]) / np.maximum(tot, 1.0), np.nan), tot


def _naked_r2(ch_h: np.ndarray, nk_h: np.ndarray, offs: np.ndarray) -> float | None:
    yc, tc = _mean_win(ch_h, offs)
    yn, tn = _mean_win(nk_h, offs)
    ok = (tc >= 10.0) & (tn >= 10.0) & np.isfinite(yc) & np.isfinite(yn)
    r = float(np.corrcoef(yc[ok], yn[ok])[0, 1]) if int(np.sum(ok)) >= 25 else float("nan")
    return float(max(0.0, r * r)) if np.isfinite(r) else None


def run_crei_stage(lock_orgs: Mapping[str, Any], guard: SplitGuard) -> dict[str, Any]:
    """Stage fresh Chlamydomonas reinhardtii (64% GC) DEV promoters + in vivo & in vitro maps."""
    _log("=== STAGE 1: Chlamydomonas reinhardtii (crei DEV) ===")
    rec, idx = lock_orgs["crei"], BT2_DIR / "crei" / "crei"
    fasta = read_fasta_dev(rec["fasta_path"], species_key="crei", split_guard=guard)
    genes = parse_gff_protein_coding_genes(rec["gff_path"], species_key="crei", split_guard=guard)

    cs_reps = [_stream_se_tss_run(s, idx, "crei", guard, trim_mode="truseq_3p")[0] for s in ("SRR24798064", "SRR24798063", "SRR24798062")]
    gro_reps = [_stream_se_tss_run(s, idx, "crei", guard, trim_mode="truseq_3p")[0] for s in ("SRR24798072", "SRR24798065")]
    cs_pool, gro_pool = _merge_ctss(cs_reps), _merge_ctss(gro_reps)
    r1_cs = call_tss_clusters_fast(cs_reps[0], genes=genes, fasta_seqs=fasta, min_tags=5.0)
    rs12, rs13 = evaluate_frame_repsplit(r1_cs, cs_reps[1]), evaluate_frame_repsplit(r1_cs, cs_reps[2])
    rs_gro = evaluate_frame_repsplit(call_tss_clusters_fast(gro_reps[0], genes=genes, fasta_seqs=fasta, min_tags=5.0), gro_reps[1])
    calls = call_tss_clusters_fast(cs_pool, genes=genes, fasta_seqs=fasta, min_tags=10.0)
    rs_cross = evaluate_frame_repsplit(calls, gro_pool)
    _log(f"  [crei TSS] n_dev={len(calls)} csRNA sigma={rs12['sigma_tss_bp']:.2f} cross<=3bp={rs_cross['frac_within_3bp']:.3f}")

    anchors = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls]
    raw_seqs = [c.promoter_seq or "" for c in calls]
    _log("  [crei physical] streaming GSE62690 in vivo + PRJNA1075298 in vitro")
    invivo = _stream_pe_mnase_runs(("SRR1994849", "SRR1994850"), idx, "crei", guard, anchors, local_mode=True, half_seed=101, pileup_seqs=raw_seqs)
    invitro = _stream_pe_mnase_runs(("SRR28069067",), idx, "crei", guard, anchors, local_mode=True, half_seed=202, pileup_seqs=raw_seqs)
    _log(f"    in vivo={invivo['stats']} | in vitro={invitro['stats']}")

    d_vi = invivo["ref_cnt"].astype(np.int32) + invivo["alt_cnt"].astype(np.int32)
    d_vt = invitro["ref_cnt"].astype(np.int32) + invitro["alt_cnt"].astype(np.int32)
    v_vi = (d_vi >= 5) & (invivo["alt_cnt"] >= 0.5 * d_vi)
    v_vt = (d_vt >= 5) & (invitro["alt_cnt"] >= 0.5 * d_vt)
    vmask = v_vi | v_vt
    m_seqs, m_holes = [], []
    for i, c in enumerate(calls):
        chars = list(raw_seqs[i])
        v_ivs = []
        for j in np.where(vmask[i])[0]:
            chars[int(j)] = "N"
            rel = float(int(j) - HALF_WIN_SEQ)
            v_ivs.append((rel, rel + 1.0))
        m_seqs.append("".join(chars))
        holes = build_promoter_holes_half_open(tss_rel_offsets_bp=(0.0,), cds_intervals_rel_bp=tuple(c.cds_intervals_rel_bp) + tuple(v_ivs))
        m_holes.append(json.dumps([[float(lo), float(hi)] for lo, hi in holes]))

    offs = np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32)
    c_vi = evaluate_stage1a_ceiling(offs, invivo["mono_h1"], invivo["mono_h2"], counts_core_half1=invivo["core_h1"], counts_core_half2=invivo["core_h2"], tss_rep_shifts_bp=rs12["shifts_bp"])
    c_vt = evaluate_stage1a_ceiling(offs, invitro["mono_h1"], invitro["mono_h2"], counts_core_half1=invitro["core_h1"], counts_core_half2=invitro["core_h2"], tss_rep_shifts_bp=rs12["shifts_bp"])
    c_vi["scope_flag"] = c_vt["scope_flag"] = "panel_restricted_n1_tech_split_half"

    pack = _pack_calls(calls)
    f32 = lambda a: np.asarray(a, dtype=np.float32)
    pack.update(
        promoter_seq_strain_masked=np.array(m_seqs, dtype=str), holes_strain_masked_json=np.array(m_holes, dtype=str),
        strain_variant_mask=vmask.astype(np.uint8), n_strain_variant_bases=np.sum(vmask, axis=1).astype(np.int32),
        invivo_core_h1=f32(invivo["core_h1"]), invivo_core_h2=f32(invivo["core_h2"]),
        invivo_mono_h1=f32(invivo["mono_h1"]), invivo_mono_h2=f32(invivo["mono_h2"]),
        invitro_core_h1=f32(invitro["core_h1"]), invitro_core_h2=f32(invitro["core_h2"]),
        invitro_mono_h1=f32(invitro["mono_h1"]), invitro_mono_h2=f32(invitro["mono_h2"]),
    )
    np.savez_compressed(STAGED_DIR / "crei_dev.npz", **pack)
    return {
        "n_dev_promoters": len(calls),
        "strain_variant_mask_summary": {"total_masked_bases": int(np.sum(vmask)), "promoters_with_ge1_variant": int(np.sum(np.any(vmask, axis=1))), "in_vivo_variant_bases": int(np.sum(v_vi)), "in_vitro_variant_bases": int(np.sum(v_vt))},
        "tss_repsplit": {"csrna_r1_vs_r2": _rs_brief(rs12), "csrna_r1_vs_r3": _rs_brief(rs13), "gro5_r1_vs_r2": _rs_brief(rs_gro), "cross_csrna_vs_5gro": _rs_brief(rs_cross)},
        "invivo_pe_mnase_stats": invivo["stats"], "invitro_pe_nucseq_stats": invitro["stats"],
        "ceiling_C01_crei_invivo": c_vi, "ceiling_C02_crei_invitro": c_vt,
    }


def _stage_yeast_tss(sp: str, rec: Mapping[str, Any], idx: Path, guard: SplitGuard, *, cage: Sequence[str] = (), tl: Sequence[str] = ()) -> dict[str, Any]:
    fasta = read_fasta_dev(rec["fasta_path"], species_key=sp, split_guard=guard)
    genes = parse_gff_protein_coding_genes(rec["gff_path"], species_key=sp, split_guard=guard)
    qc: dict[str, Any] = {}
    cp = tp = None
    shifts = np.array([], dtype=np.float64)
    if cage:
        _log(f"  [{sp} CAGE] streaming {cage}")
        reps = [_stream_se_tss_run(s, idx, sp, guard, trim_mode="none")[0] for s in cage]
        rs = evaluate_frame_repsplit(call_tss_clusters_fast(reps[0], genes=genes, fasta_seqs=fasta, min_tags=5.0), reps[1])
        qc["cage_repsplit"], shifts, cp = _rs_brief(rs), rs["shifts_bp"], _merge_ctss(reps)
    if tl:
        _log(f"  [{sp} TL-seq] streaming {tl}")
        reps = [_stream_se_tss_run(s, idx, sp, guard, trim_mode="tl_5p")[0] for s in tl]
        rs = evaluate_frame_repsplit(call_tss_clusters_fast(reps[0], genes=genes, fasta_seqs=fasta, min_tags=5.0), reps[1])
        qc["tlseq_repsplit"], tp = _rs_brief(rs), _merge_ctss(reps)
        if shifts.size == 0:
            shifts = rs["shifts_bp"]
    calls = call_tss_clusters_fast(cp if cp is not None else tp, genes=genes, fasta_seqs=fasta, min_tags=10.0)
    if cp is not None and tp is not None:
        qc["cross_cage_vs_tlseq"] = _rs_brief(evaluate_frame_repsplit(calls, tp))
    _log(f"  [{sp} TSS] n_dev={len(calls)} qc_keys={list(qc.keys())}")
    return {
        "fasta": fasta, "genes": genes, "genes_map": {g.gene_id: g for g in genes},
        "calls": calls, "calls_map": {c.gene_id: c for c in calls},
        "anchors": [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls],
        "id_to_row": {c.gene_id: i for i, c in enumerate(calls)}, "tss_qc": qc, "primary_shifts": shifts,
    }


def run_yeast_stage(lock_orgs: Mapping[str, Any], guard: SplitGuard) -> dict[str, Any]:
    """Stage Two-Tier Saccharomyces evolutionary suite + F1 hybrid + Frame-H pairs."""
    _log("=== STAGE 2: Saccharomyces Evolutionary Suite (DEV only) ===")
    offs = np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32)
    sc_idx = SCRATCH_DIR / "tmp_scer" / "tmp_scer"
    if not Path(f"{sc_idx}.1.bt2").is_file():
        sc_idx.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([BOWTIE2_BUILD, "--threads", str(THREADS), "-q", lock_orgs["scer_R64"]["fasta_path"], str(sc_idx)], check=True)

    sp_data = {
        "spar": _stage_yeast_tss("spar", lock_orgs["spar"], BT2_DIR / "spar" / "spar", guard, cage=("SRR8360250", "SRR8360251"), tl=("SRR5681106", "SRR5681108")),
        "smik": _stage_yeast_tss("smik", lock_orgs["smik"], BT2_DIR / "smik" / "smik", guard, cage=("SRR8360244", "SRR8360245")),
        "skud": _stage_yeast_tss("skud", lock_orgs["skud"], BT2_DIR / "skud" / "skud", guard, tl=("SRR5681092", "SRR5681094")),
        "suva": _stage_yeast_tss("suva", lock_orgs["suva"], BT2_DIR / "suva" / "suva", guard, cage=("SRR8360242", "SRR8360243"), tl=("SRR5681114", "SRR5681090")),
        "scer_R64": _stage_yeast_tss("scer_R64", lock_orgs["scer_R64"], sc_idx, guard, tl=("SRR5681110", "SRR5681112")),
    }

    _log("  [scer constitutive] YPS128 GSE71929 PE vs GSE23577 SRR063958 veg SE (DEV only)")
    sc_meio = _stream_pe_mnase_runs(("SRR2154280", "SRR2154281", "SRR2154282"), sc_idx, "scer_R64", guard, sp_data["scer_R64"]["anchors"], local_mode=True, split_halves_dedup=False)
    sc_veg = _stream_se_mnase_runs(("SRR063958",), sc_idx, "scer_R64", guard, sp_data["scer_R64"]["anchors"], shift_bp=73)
    y_m, t_m = _mean_win(sc_meio["mono_sum"], offs)
    y_v, t_v = _mean_win(sc_veg["se_sum"], offs)
    sc_calls = sp_data["scer_R64"]["calls"]
    const_ogs = frozenset(sc_calls[i].gene_id for i in range(len(sc_calls)) if t_m[i] >= 15.0 and t_v[i] >= 15.0 and np.isfinite(y_m[i]) and np.isfinite(y_v[i]) and abs(y_v[i] - y_m[i]) <= 10.0)
    scer_dev_ogs = frozenset(c.gene_id for c in sc_calls)
    _log(f"    scer DEV constitutive: {len(const_ogs)} / {len(sc_calls)} (|y_veg - y_meio| <= 10 bp)")

    _log("  [GSE71929 PE] spar RepA/RepB + smik RepA/RepB")
    sp_a = _stream_pe_mnase_runs(("SRR2154285", "SRR2154286"), BT2_DIR / "spar" / "spar", "spar", guard, sp_data["spar"]["anchors"], local_mode=True, split_halves_dedup=False)
    sp_b = _stream_pe_mnase_runs(("SRR2154287",), BT2_DIR / "spar" / "spar", "spar", guard, sp_data["spar"]["anchors"], local_mode=True, split_halves_dedup=False)
    sm_a = _stream_pe_mnase_runs(("SRR2154288",), BT2_DIR / "smik" / "smik", "smik", guard, sp_data["smik"]["anchors"], local_mode=True, split_halves_dedup=False)
    sm_b = _stream_pe_mnase_runs(("SRR2154289",), BT2_DIR / "smik" / "smik", "smik", guard, sp_data["smik"]["anchors"], local_mode=True, split_halves_dedup=False)

    _log("  [SE-MNase Tier 3] GSE23577 (skud, suva) + GSE22211 (spar, smik, suva)")
    sk_23 = _stream_se_mnase_runs(("SRR063963",), BT2_DIR / "skud" / "skud", "skud", guard, sp_data["skud"]["anchors"])
    su_23 = _stream_se_mnase_runs(("SRR063959", "SRR063960"), BT2_DIR / "suva" / "suva", "suva", guard, sp_data["suva"]["anchors"])
    sp_22 = _stream_se_mnase_runs(("SRR059729",), BT2_DIR / "spar" / "spar", "spar", guard, sp_data["spar"]["anchors"])
    sm_22 = _stream_se_mnase_runs(("SRR059724",), BT2_DIR / "smik" / "smik", "smik", guard, sp_data["smik"]["anchors"])
    su_22 = _stream_se_mnase_runs(("SRR059725",), BT2_DIR / "suva" / "suva", "suva", guard, sp_data["suva"]["anchors"])

    _log("  [GSE18939 F1 hybrid] competitive diploid mapping (AS - XS >= 4)")
    f1_idx = BT2_DIR / "f1_scer_spar" / "f1_scer_spar"
    f1_hyb = _stream_f1_competitive_runs(("SRR036109",), f1_idx, guard, sp_data["scer_R64"]["anchors"], sp_data["spar"]["anchors"])
    f1_par = _stream_f1_competitive_runs(("SRR036098",), f1_idx, guard, sp_data["scer_R64"]["anchors"], sp_data["spar"]["anchors"])
    f1_nak = _stream_f1_competitive_runs(("SRR036107", "SRR036108", "SRR036116", "SRR036117", "SRR036118"), f1_idx, guard, sp_data["scer_R64"]["anchors"], sp_data["spar"]["anchors"])
    nk_sc = _naked_r2(f1_hyb["scer_h1"] + f1_hyb["scer_h2"], f1_nak["scer_h1"] + f1_nak["scer_h2"], offs)
    nk_sp = _naked_r2(f1_hyb["spar_h1"] + f1_hyb["spar_h2"], f1_nak["spar_h1"] + f1_nak["spar_h2"], offs)

    save_yeast_staged_npzs(STAGED_DIR, offs, sp_data, _pack_calls, sp_a, sp_b, sm_a, sm_b, sp_22, sm_22, sk_23, su_23, su_22, f1_hyb, f1_par, f1_nak)

    _log("  [Frame-H] building 5 homologous Saccharomyces pair suites")
    hists_by_sp = {
        "spar": {"pe_core": (sp_data["spar"]["id_to_row"], sp_a["core_sum"] + sp_b["core_sum"]),
                 "pe_mono": (sp_data["spar"]["id_to_row"], sp_a["mono_sum"] + sp_b["mono_sum"]),
                 "se22": (sp_data["spar"]["id_to_row"], sp_22["se_sum"]),
                 "f1_hyb": (sp_data["spar"]["id_to_row"], f1_hyb["spar_h1"] + f1_hyb["spar_h2"]),
                 "f1_par": (sp_data["spar"]["id_to_row"], f1_par["spar_h1"] + f1_par["spar_h2"]),
                 "f1_nak": (sp_data["spar"]["id_to_row"], f1_nak["spar_h1"] + f1_nak["spar_h2"])},
        "smik": {"pe_core": (sp_data["smik"]["id_to_row"], sm_a["core_sum"] + sm_b["core_sum"]),
                 "pe_mono": (sp_data["smik"]["id_to_row"], sm_a["mono_sum"] + sm_b["mono_sum"]),
                 "se22": (sp_data["smik"]["id_to_row"], sm_22["se_sum"])},
        "skud": {"se23": (sp_data["skud"]["id_to_row"], sk_23["se_sum"])},
        "suva": {"se23": (sp_data["suva"]["id_to_row"], su_23["se_sum"]), "se22": (sp_data["suva"]["id_to_row"], su_22["se_sum"])},
        "scer_R64": {"f1_hyb": (sp_data["scer_R64"]["id_to_row"], f1_hyb["scer_h1"] + f1_hyb["scer_h2"]),
                     "f1_par": (sp_data["scer_R64"]["id_to_row"], f1_par["scer_h1"] + f1_par["scer_h2"]),
                     "f1_nak": (sp_data["scer_R64"]["id_to_row"], f1_nak["scer_h1"] + f1_nak["scer_h2"])},
    }
    pair_npz, pair_summaries = build_all_yeast_frame_h_pairs(sp_data, hists_by_sp, guard, const_ogs, scer_dev_ogs)
    np.savez_compressed(STAGED_DIR / "frame_h_yeast_pairs_dev.npz", **pair_npz)
    ceilings = evaluate_yeast_ceilings(offs, sp_data, sp_a, sp_b, sm_a, sm_b, sp_22, sm_22, sk_23, su_23, su_22, f1_hyb, nk_sc, nk_sp)
    return {
        "species_dev_promoter_counts": {sp: len(sp_data[sp]["calls"]) for sp in sp_data},
        "species_tss_qc": {sp: sp_data[sp]["tss_qc"] for sp in sp_data},
        "scer_constitutive_filter_dev": {"n_scer_dev_promoters": len(sc_calls), "n_constitutive_le10bp": len(const_ogs), "n_meio_ge15": int(np.sum(t_m >= 15.0)), "n_veg_ge15": int(np.sum(t_v >= 15.0))},
        "se_shifts_bp": {"skud_gse23577": sk_23["shift_bp"], "suva_gse23577": su_23["shift_bp"], "spar_gse22211": sp_22["shift_bp"], "smik_gse22211": sm_22["shift_bp"], "suva_gse22211": su_22["shift_bp"]},
        "f1_competitive_stats": {"hybrid": f1_hyb["stats"], "parents": f1_par["stats"], "naked_gdna": f1_nak["stats"], "naked_dna_bias_r2_scer": nk_sc, "naked_dna_bias_r2_spar": nk_sp},
        "frame_h_pairs": pair_summaries, "ceilings": ceilings,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS Stage-1A P2 Chlamy & Saccharomyces staging")
    parser.add_argument("--only", choices=("all", "crei", "yeast"), default="all")
    args = parser.parse_args(argv)
    t0 = time.time()
    lock_path = check_path_allowed(REPO_ROOT / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json")
    lock_orgs = json.loads(lock_path.read_text(encoding="utf-8"))["organisms"]
    guard = SplitGuard(lock_path)
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    STAGED_DIR.mkdir(parents=True, exist_ok=True)

    payload: dict[str, Any] = json.loads(OUT_JSON.read_text(encoding="utf-8")) if (OUT_JSON.is_file() and args.only != "all") else {}
    payload.update({"blinded_stage1a_only": True, "vault_final_sealed": True, "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    if args.only in ("all", "crei"):
        payload["crei"] = run_crei_stage(lock_orgs, guard)
    if args.only in ("all", "yeast"):
        payload["yeast"] = run_yeast_stage(lock_orgs, guard)
    payload["elapsed_seconds"] = round(time.time() - t0, 2)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if args.only == "all" and SCRATCH_DIR.is_dir():
        shutil.rmtree(SCRATCH_DIR, ignore_errors=True)
        SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"DONE in {payload['elapsed_seconds']}s -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
