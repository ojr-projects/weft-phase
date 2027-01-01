"""EXP T-TSS Stage 1 (P3 Wave S1A-2): Hexaploid Bread Wheat Chinese Spring Benchmark & Triad Staging.

Two-part blinded Stage-1A protocol on IWGSC CS RefSeq v2.1 (GCF_018294505.1):
1. Outcome-blind 1:1:1 A:B:D DEV triad identification, 14.55 Gb 50-mer/35-mer uniqueness mask,
   21-chrom competitive genespace index, and exact 2,000,000-pair 4-shard 32-bit bowtie2 +
   map_adapter.merge_sharded_sam_top2 benchmark & concordance audit.
2. High-depth 2-replicate Chinese Spring CAGE (GSE198284/PRJNA814385) + DNS-seq
   (GSE153289/PRJNA564769) DEV staging, Frame-H triad alignment with rank-2 Helmert tracks,
   and blinded ceiling_and_gates.evaluate_stage1a_ceiling evaluation.

Strictly DEV-only (Groups 1,2,3,4,7) via first-line SplitGuard("taes_cs") checks.
VAULT_FINAL (Groups 5,6) 100% SEALED. Zero PRJNA893232, zero pos_lab evaluation, zero AST asserts.
"""
from __future__ import annotations

import argparse, bisect, csv, gzip, io, json, os, shutil, subprocess, sys, time, urllib.request, zlib
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.ceiling_and_gates import evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.map_adapter import PromoterAnchor, _accumulate_mid2x_into_hist, merge_sharded_sam_top2
from investigations.tree_of_life.t_tss.starts_adapter import TSSCall, evaluate_frame_repsplit, parse_cigar_stats, parse_sam_optional_tags
from investigations.tree_of_life.t_tss.wheat_triad_aligner import (
    build_wheat_frame_h_triads, call_wheat_tss_clusters, compute_gw_kmer_uniqueness,
    extract_wheat_references_single_pass, identify_dev_1to1to1_triads, load_genespace_sequences_dev,
    load_gw_kmer_counts_by_gene, parse_wheat_gff_all_and_dev,
)

STAGE1_ROOT = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
BT2_DIR = STAGE1_ROOT / "bt2_idx" / "taes_cs"
STAGED_DIR = STAGE1_ROOT / "staged" / "wheat_s1a2"
SCRATCH_DIR = STAGE1_ROOT / "scratch_wheat_s1a2"
OUT_JSON = REPO_ROOT / "results" / "t_tss" / "stage1a_ceiling_wheat_s1a2.json"
BOWTIE2_BIN = "/home/oliver/mamba/envs/depth/bin/bowtie2"
BOWTIE2_BUILD = "/home/oliver/mamba/envs/depth/bin/bowtie2-build"
THREADS, HALF_WIN_HIST, HALF_WIN_SEQ = 8, 500, 550

CAGE_RUNS: dict[str, list[dict[str, Any]]] = {
    "half1_rep1": [
        {"srr": "SRR18286261", "gsm": "GSM5943583", "rep": "rep1_run1", "max_pairs": 20_000_000},
        {"srr": "SRR18286262", "gsm": "GSM5943583", "rep": "rep1_run2", "max_pairs": 5_000_000},
    ],
    "half2_rep34": [
        {"srr": "SRR18286255", "gsm": "GSM5943585", "rep": "rep3_run1", "max_pairs": 8_000_000},
        {"srr": "SRR18286256", "gsm": "GSM5943585", "rep": "rep3_run2", "max_pairs": 12_000_000},
        {"srr": "SRR18286254", "gsm": "GSM5943586", "rep": "rep4_run1", "max_pairs": 15_000_000},
    ],
}
DNS_RUNS: dict[str, dict[str, str]] = {
    "light_rep1": {"srr": "SRR10098334", "digest": "light_10U", "rep": "rep1"},
    "heavy_rep1": {"srr": "SRR10098333", "digest": "heavy_100U", "rep": "rep1"},
    "light_rep2": {"srr": "SRR10098332", "digest": "light_10U", "rep": "rep2"},
    "heavy_rep2": {"srr": "SRR10098331", "digest": "heavy_100U", "rep": "rep2"},
}


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _env() -> dict[str, str]:
    e = os.environ.copy()
    e["PATH"] = f"/home/oliver/mamba/envs/depth/bin:/home/oliver/mamba/envs/analysis/bin:{e.get('PATH', '')}"
    e["OMP_NUM_THREADS"] = "1"
    return e


def _run_timed(cmd: Sequence[str], *, stdout_path: Path | None = None) -> dict[str, Any]:
    """Run subprocess measuring wall-clock seconds and peak RSS (GiB via /usr/bin/time -v)."""
    t0 = time.time()
    full_cmd = (["/usr/bin/time", "-v"] + list(cmd)) if Path("/usr/bin/time").is_file() else list(cmd)
    out_fh = stdout_path.open("wb") if stdout_path is not None else subprocess.PIPE
    try:
        proc = subprocess.run(full_cmd, stdout=out_fh, stderr=subprocess.PIPE, env=_env())
    finally:
        if stdout_path is not None and not isinstance(out_fh, int):
            out_fh.close()
    dt = time.time() - t0
    err_txt = proc.stderr.decode("utf-8", "ignore") if proc.stderr else ""
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd[:6])}\n{err_txt[-600:]}")
    peak_kib = 0
    for ln in err_txt.splitlines():
        if "Maximum resident set size" in ln:
            try:
                peak_kib = int(ln.split(":")[-1].strip())
            except ValueError:
                pass
    return {"wall_sec": round(dt, 2), "peak_rss_gib": round(peak_kib / (1024.0 * 1024.0), 3)}


def _resolve_ena_run(srr: str) -> dict[str, Any]:
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={srr}&result=read_run&fields=run_accession,read_count,fastq_bytes,fastq_ftp&format=tsv"
    last_exc: Exception | None = None
    for attempt in range(5):
        try:
            rows = list(csv.DictReader(io.StringIO(urllib.request.urlopen(url, timeout=45).read().decode("utf-8")), delimiter="\t"))
            if rows and rows[0].get("fastq_ftp"):
                r = rows[0]
                return {"srr": srr, "read_count": int(r["read_count"]), "urls": [f"http://{u}" for u in r["fastq_ftp"].split(";") if u.strip()], "bytes": [int(x) for x in r["fastq_bytes"].split(";") if x.strip()]}
        except Exception as exc:
            last_exc = exc
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"ENA returned no fastq_ftp for {srr}: {last_exc}")


def _download_prefix_retry(url: str, dest: Path, max_bytes: int | None) -> Path:
    """Download full file or exact HTTP byte-range prefix with retry-all-errors."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 1000 and (max_bytes is None or dest.stat().st_size >= int(0.99 * max_bytes)):
        return dest
    last_err = ""
    for attempt in range(6):
        u_try = url.replace("http://", "https://", 1) if (attempt % 2 == 1 and url.startswith("http://")) else url
        cmd = ["curl", "-fsSL", "--retry", "6", "--retry-delay", "3", "--retry-all-errors", "--connect-timeout", "30", "--speed-time", "90", "--speed-limit", "1000"]
        cmd += (["-r", f"0-{max_bytes - 1}"] if max_bytes is not None else ["-C", "-"]) + ["-o", str(dest), u_try]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode == 0 and dest.is_file() and dest.stat().st_size > 1000:
            return dest
        last_err = proc.stderr.strip(); time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Download failed for {url}: {last_err}")


def _iter_gzip_lines_tolerant(path: Path):
    """Stream ASCII lines from full or byte-range-truncated .fastq.gz cleanly."""
    dec, rem = zlib.decompressobj(16 + zlib.MAX_WBITS), b""
    with path.open("rb") as fh:
        while (chunk := fh.read(1 << 20)):
            try:
                data = dec.decompress(chunk)
            except zlib.error:
                break
            if not data:
                continue
            lines = (rem + data).split(b"\n"); rem = lines.pop()
            for ln in lines:
                yield ln.decode("ascii", "ignore")


def _extract_paired_chunk(
    srr: str, target_pairs: int, out_r1: Path, out_r2: Path, *,
    qname_prefix: str | None = None, trim_cage_9nt: bool = False, trim_cycle1_n: bool = False,
) -> dict[str, Any]:
    """Fetch exact prefix of PE FASTQs from ENA, verify pairing & motifs, and emit clean FASTQ."""
    meta = _resolve_ena_run(srr)
    frac = min(1.0, (target_pairs * 1.12) / float(max(1, meta["read_count"])))
    b1 = None if frac >= 0.98 else max(8_000_000, int(meta["bytes"][0] * frac))
    b2 = None if frac >= 0.98 else max(8_000_000, int(meta["bytes"][1] * min(1.0, frac * 1.06)))
    gz1, gz2 = SCRATCH_DIR / f"_tmp_{srr}_1.fq.gz", SCRATCH_DIR / f"_tmp_{srr}_2.fq.gz"
    try:
        _download_prefix_retry(meta["urls"][0], gz1, b1); _download_prefix_retry(meta["urls"][1], gz2, b2)
        it1, it2 = _iter_gzip_lines_tolerant(gz1), _iter_gzip_lines_tolerant(gz2)
        n_raw = n_kept = n_ggg = n_c1_n = 0
        with out_r1.open("w", encoding="ascii") as f1, out_r2.open("w", encoding="ascii") as f2:
            while n_kept < target_pairs:
                try:
                    h1, s1, _, q1 = next(it1), next(it1), next(it1), next(it1)
                    h2, s2, _, q2 = next(it2), next(it2), next(it2), next(it2)
                except StopIteration:
                    break
                if not h1.startswith("@") or not h2.startswith("@"):
                    break
                if h1.split()[0] != h2.split()[0]:
                    raise RuntimeError(f"Mate QNAME mismatch in {srr}: {h1.split()[0]} vs {h2.split()[0]}")
                n_raw += 1
                if trim_cage_9nt:
                    if len(s1) >= 9 and s1[6:9] == "GGG": n_ggg += 1
                    s1, q1 = s1[9:], q1[9:]
                    if (ix := s1.find("AGATCGGAAG")) >= 0: s1, q1 = s1[:ix], q1[:ix]
                    if (ix := s2.find("AGATCGGAAG")) >= 0: s2, q2 = s2[:ix], q2[:ix]
                    if len(s1) < 25 or len(s2) < 25: continue
                    head = s1[:40]
                    if "AAAAAAAAAA" in head or "TTTTTTTTTT" in head or "GGGGGGGGGG" in head or max(head.count(b) for b in "ACGT") > 28:
                        continue
                elif trim_cycle1_n:
                    if s1.startswith("N") or s2.startswith("N"): n_c1_n += 1
                    s1, q1, s2, q2 = s1[1:], q1[1:], s2[1:], q2[1:]
                    if len(s1) < 30 or len(s2) < 30: continue
                n_kept += 1
                hdr1 = f"@{qname_prefix}{n_kept:08d}" if qname_prefix is not None else h1
                hdr2 = hdr1 if qname_prefix is not None else h2
                f1.write(f"{hdr1}\n{s1}\n+\n{q1}\n"); f2.write(f"{hdr2}\n{s2}\n+\n{q2}\n")
    finally:
        gz1.unlink(missing_ok=True); gz2.unlink(missing_ok=True)
    return {"srr": srr, "n_raw": n_raw, "n_kept": n_kept, "frac_6_9_ggg": round(n_ggg / max(1, n_raw), 4) if trim_cage_9nt else None, "frac_cycle1_n": round(n_c1_n / max(1, n_raw), 4) if trim_cycle1_n else None}


def _remap_genespace_coord(rname: str, pos1: int) -> tuple[str, int]:
    ps = rname.split("|")
    return (ps[0], int(ps[1]) + pos1 - 1) if len(ps) == 3 else (rname, pos1 - 1)


def phase_prep_and_index(lock_rec: Mapping[str, Any], guard: SplitGuard, *, build_shards: bool = True) -> dict[str, Any]:
    """Phase 1-2: Parse GFF3, single-pass FASTA split, GW 50/35-mer mask, triads, bt2 builds."""
    cache_p, dev_dna_p, triads_p = SCRATCH_DIR / "cache" / "prep_and_index.json", SCRATCH_DIR / "cache" / "dev_dna_cache.json.gz", SCRATCH_DIR / "cache" / "dev_triads.json.gz"
    gs_fa, prom_q_fa = SCRATCH_DIR / "taes_genespace_21chr.fa", SCRATCH_DIR / "dev_prom_query.fa"
    shard_fas = [SCRATCH_DIR / f"taes_shard{i + 1}.fa" for i in range(4)]
    gs_idx, shard_idxs = BT2_DIR / "taes_genespace_21chr", [BT2_DIR / f"taes_shard{i + 1}" for i in range(4)]

    if cache_p.is_file() and dev_dna_p.is_file() and triads_p.is_file() and Path(f"{gs_idx}.1.bt2").is_file():
        _log("  [prep+idx] Using cached prep_and_index.json")
        return json.loads(cache_p.read_text(encoding="utf-8"))

    BT2_DIR.mkdir(parents=True, exist_ok=True); (SCRATCH_DIR / "cache").mkdir(parents=True, exist_ok=True)
    _log("=== PHASE 1: Parsing GFF3 & single-pass 14.55 Gb FASTA extraction ===")
    merged_all, dev_genes = parse_wheat_gff_all_and_dev(lock_rec["gff_path"], chrom_lengths=lock_rec["chrom_lengths_bp"], guard=guard)
    _log(f"  GFF3 parsed: {len(dev_genes)} DEV protein-coding genes across 15 DEV chroms")

    need_shards = build_shards and not all(Path(f"{p}.rev.2.bt2").is_file() for p in shard_idxs)
    need_kmer = not ((SCRATCH_DIR / "cache" / "gw_uniq_k50.bin").is_file() and (SCRATCH_DIR / "cache" / "gw_uniq_k35.bin").is_file())
    shards_fa_ok = all(p.is_file() and p.stat().st_size > 1_000_000_000 for p in shard_fas)
    need_extract = not (dev_dna_p.is_file() and gs_fa.is_file() and (shards_fa_ok or not (need_shards or need_kmer)))
    if need_extract:
        t0 = time.time()
        ext_stats = extract_wheat_references_single_pass(
            lock_rec["fasta_path"], merged_all, dev_genes, genespace_fa=gs_fa, shard_fastas=shard_fas,
            dev_dna_cache=dev_dna_p, prom_query_fa=prom_q_fa, guard=guard, write_shards=(need_shards or need_kmer),
        )
        _log(f"  Single-pass FASTA done in {time.time() - t0:.1f}s: {ext_stats}")
    else:
        ext_stats = {"reused_cached_extract": True, "shard_bp": [p.stat().st_size if p.is_file() else 0 for p in shard_fas], "n_dev_proteins": len(dev_genes)}
        _log(f"  Reusing cached single-pass FASTA & DEV DNA ({len(dev_genes)} DEV genes)")

    kmer_stats: dict[str, Any] = {}
    if need_kmer:
        _log("  Computing exact 14.55 Gb genome-wide 50-mer & 35-mer uniqueness masks...")
        tk = time.time()
        for k_sz, (bpath, info) in compute_gw_kmer_uniqueness(prom_q_fa, shard_fas, SCRATCH_DIR, kmer_sizes=(50, 35)).items():
            shutil.move(str(bpath), str(SCRATCH_DIR / "cache" / f"gw_uniq_k{k_sz}.bin")); kmer_stats[f"k{k_sz}"] = info
        _log(f"  GW k-mer scan done in {time.time() - tk:.1f}s: {kmer_stats}")
    else:
        kmer_stats = {"k50": {"cached_bytes": (SCRATCH_DIR / "cache" / "gw_uniq_k50.bin").stat().st_size}, "k35": {"cached_bytes": (SCRATCH_DIR / "cache" / "gw_uniq_k35.bin").stat().st_size}}
    prom_q_fa.unlink(missing_ok=True)

    if triads_p.is_file():
        with gzip.open(triads_p, "rt", encoding="ascii") as fh: triads = json.load(fh)
        triad_summary = {"n_collinear_dev_triads": len(triads), "straddling_vault_groups_5_6_rate": 0.0, "reused_cache": True}
        _log(f"  Reusing cached 1:1:1 DEV triads: n={len(triads)}")
    else:
        with gzip.open(dev_dna_p, "rt", encoding="ascii") as fh: dev_aa = json.load(fh)["aa"]
        triads, triad_summary = identify_dev_1to1to1_triads(dev_genes, dev_aa, guard)
        with gzip.open(triads_p, "wt", encoding="ascii") as fh: json.dump(triads, fh)
        _log(f"  1:1:1 DEV triads identified: {triad_summary}")

    _log("=== PHASE 2: Building bowtie2 indexes (8T, --noauto --packed --bmax 120000000 --dcv 1024) ===")
    build_tel: dict[str, Any] = {}
    bt2_flags = ["--threads", str(THREADS), "--noauto", "--packed", "--bmax", "120000000", "--dcv", "1024", "-q"]
    if not Path(f"{gs_idx}.rev.2.bt2").is_file():
        _log(f"  Building {gs_idx.name} from {gs_fa.name}...")
        build_tel["genespace_21chr"] = _run_timed([BOWTIE2_BUILD, *bt2_flags, str(gs_fa), str(gs_idx)])
        _log(f"  Built genespace_21chr: {build_tel['genespace_21chr']}")
    else:
        build_tel["genespace_21chr"] = {"reused_cached_index": True}
    if build_shards:
        for i in range(4):
            s_idx, s_fa = shard_idxs[i], shard_fas[i]
            if not Path(f"{s_idx}.rev.2.bt2").is_file():
                for stale in BT2_DIR.glob(f"{s_idx.name}.*"): stale.unlink(missing_ok=True)
                _log(f"  Building {s_idx.name} ({s_fa.stat().st_size / 1e9:.3f} GB FA)...")
                build_tel[f"shard_{i + 1}"] = _run_timed([BOWTIE2_BUILD, *bt2_flags, str(s_fa), str(s_idx)])
                _log(f"  Built shard_{i + 1}: {build_tel[f'shard_{i + 1}']}")
            s_fa.unlink(missing_ok=True)

    res = {"extract_stats": ext_stats, "gw_kmer_stats": kmer_stats, "triad_summary": triad_summary, "bt2_build_telemetry": build_tel}
    cache_p.write_text(json.dumps(res, indent=2), encoding="utf-8")
    return res


def _eval_concordance_vs_4shard(
    gs_sam: Path, shard_retained: Sequence[Mapping[str, Any]], guard: SplitGuard,
    dev_genes_by_chrom: Mapping[str, tuple[list[int], list[tuple[int, int, str]]]],
    u50_by_gene: Mapping[str, tuple[int, np.ndarray]], *, is_cage: bool,
) -> dict[str, Any]:
    """Compare genespace_21chr (MAPQ>=30, AS-XS>=10) against full 14.55 Gb 4-shard reducer."""
    s4_map = {r["qname"]: (r["chrom"], int(r["start0"]), int(r["end0"])) for r in shard_retained}
    n_gs_dev = n_agree_exact = n_agree_chr = n_discord = n_u50_gs = n_u50_agree = 0
    gene_tot: dict[str, int] = defaultdict(int); gene_leak: dict[str, int] = defaultdict(int)
    with gs_sam.open("r", encoding="ascii", errors="ignore") as fh:
        for ln in fh:
            if not ln or ln.startswith("@") or len(ps := ln.rstrip("\n").split("\t")) < 11: continue
            fl = int(ps[1])
            if (fl & 0x90C) or not (fl & 0x2) or not (fl & 0x40) or int(ps[4]) < 30: continue
            as_s, xs_s, _ = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < 10: continue
            chrom, pos0 = _remap_genespace_coord(ps[2], int(ps[3]))
            if not guard.is_dev_chrom("taes_cs", chrom): continue
            tlen = int(ps[8])
            if tlen == 0 or abs(tlen) > (2500 if is_cage else 1000) or (rlen := parse_cigar_stats(ps[5])[0]) <= 0: continue
            s0 = pos0 if not bool(fl & 0x10) else (pos0 + rlen - abs(tlen)); n_gs_dev += 1
            in_u50, hit_gid = False, None
            if (ent := dev_genes_by_chrom.get(chrom)) is not None:
                idx = bisect.bisect_right(ent[0], s0) - 1
                if idx >= 0 and ent[1][idx][0] <= s0 <= ent[1][idx][1]:
                    hit_gid = ent[1][idx][2]; gene_tot[hit_gid] += 1
                    if (u_ent := u50_by_gene.get(hit_gid)) is not None and 0 <= (rel := s0 - u_ent[0]) < u_ent[1].size and int(u_ent[1][rel]) == 1:
                        in_u50 = True
            s4_rec = s4_map.get(ps[0])
            exact_ok = s4_rec is not None and s4_rec[0] == chrom and abs(s4_rec[1] - s0) <= 2
            if exact_ok: n_agree_exact += 1; n_agree_chr += 1
            elif s4_rec is not None and s4_rec[0] == chrom: n_agree_chr += 1
            else:
                n_discord += 1
                if hit_gid is not None: gene_leak[hit_gid] += 1
            if in_u50: n_u50_gs += 1; n_u50_agree += int(exact_ok)

    leaked = sorted(gid for gid, lk in gene_leak.items() if lk >= 2 and (lk / float(max(1, gene_tot[gid]))) > 0.05)
    return {
        "n_gs_dev_retained": n_gs_dev, "n_4shard_dev_retained": len(shard_retained),
        "concordance_all_dev_exact": round(n_agree_exact / max(1, n_gs_dev), 5),
        "concordance_all_dev_same_chrom": round(n_agree_chr / max(1, n_gs_dev), 5),
        "offgene_discordance_rate": round(n_discord / max(1, n_gs_dev), 5),
        "n_gs_u50_unique_prom": n_u50_gs, "concordance_u50_unique_prom": round(n_u50_agree / max(1, n_u50_gs), 5),
        "n_leaked_genes_excluded": len(leaked), "leaked_genes": leaked,
    }


def phase_bench_4shard(guard: SplitGuard, *, n_pairs_each: int = 1_000_000, remove_shards_after: bool = True) -> dict[str, Any]:
    """Phase 3: Exact 2,000,000-pair 4-shard 32-bit bowtie2 + merge_sharded_sam_top2 benchmark."""
    cache_p = SCRATCH_DIR / "cache" / "bench_4shard.json"
    if cache_p.is_file():
        _log("  [bench_4shard] Using cached bench_4shard.json")
        return json.loads(cache_p.read_text(encoding="utf-8"))

    _log(f"=== PHASE 3: Exact {2 * n_pairs_each:,}-pair 4-shard 14.55 Gb benchmark & concordance ===")
    with gzip.open(SCRATCH_DIR / "cache" / "dev_dna_cache.json.gz", "rt", encoding="ascii") as fh:
        prom_meta = json.load(fh)["prom_meta"]
    u50_by_gene = load_gw_kmer_counts_by_gene(SCRATCH_DIR / "cache" / "gw_uniq_k50.bin", prom_meta)
    by_c_raw: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for m in prom_meta: by_c_raw[str(m[1])].append((int(m[3]), int(m[4]), str(m[0])))
    dev_genes_by_chrom = {ch: ([t[0] for t in lst], lst) for ch, lst in ((c, sorted(v, key=lambda t: t[0])) for c, v in by_c_raw.items())}
    gs_idx, shard_idxs = BT2_DIR / "taes_genespace_21chr", [BT2_DIR / f"taes_shard{i + 1}" for i in range(4)]
    bench_out: dict[str, Any] = {"n_pairs_per_assay": n_pairs_each}; all_leaked: set[str] = set()

    for label, srr, qpfx, is_cage, is_dns, preset, max_x in (
        ("cage_1m_SRR18286261", "SRR18286261", "C", True, False, "--sensitive-local", 2500),
        ("dns_1m_SRR10098334", "SRR10098334", "D", False, True, "--sensitive", 1000),
    ):
        r1, r2 = SCRATCH_DIR / f"bench_{label}_1.fq", SCRATCH_DIR / f"bench_{label}_2.fq"
        fq_stats = _extract_paired_chunk(srr, n_pairs_each, r1, r2, qname_prefix=qpfx, trim_cage_9nt=is_cage, trim_cycle1_n=is_dns)
        n_act = fq_stats["n_kept"]; _log(f"  [{label}] prepared {n_act:,} pairs: {fq_stats}")
        shard_sams = [SCRATCH_DIR / f"bench_{label}_s{i + 1}.sam" for i in range(4)]
        shard_tels, tot_wall, peak_rss = [], 0.0, 0.0
        for i in range(4):
            tel = _run_timed([BOWTIE2_BIN, "-p", str(THREADS), "--reorder", preset, "-X", str(max_x), "--no-unal", "--no-hd", "-x", str(shard_idxs[i]), "-1", str(r1), "-2", str(r2)], stdout_path=shard_sams[i])
            shard_tels.append(tel); tot_wall += tel["wall_sec"]; peak_rss = max(peak_rss, tel["peak_rss_gib"])
            _log(f"    shard {i + 1}/4: {tel['wall_sec']}s, RSS={tel['peak_rss_gib']} GiB")
        t_red = time.time()
        retained, red_cnt = merge_sharded_sam_top2(shard_sams, species_key="taes_cs", split_guard=guard, min_as_gap=10, min_mapq=0, max_frag_len=max_x)
        red_sec = round(time.time() - t_red, 2)
        for sp in shard_sams: sp.unlink(missing_ok=True)
        gs_sam = SCRATCH_DIR / f"bench_{label}_genespace.sam"
        gs_tel = _run_timed([BOWTIE2_BIN, "-p", str(THREADS), preset, "-X", str(max_x), "--no-unal", "--no-hd", "-x", str(gs_idx), "-1", str(r1), "-2", str(r2)], stdout_path=gs_sam)
        conc = _eval_concordance_vs_4shard(gs_sam, retained, guard, dev_genes_by_chrom, u50_by_gene, is_cage=is_cage)
        all_leaked.update(conc["leaked_genes"]); gs_sam.unlink(missing_ok=True); r1.unlink(missing_ok=True); r2.unlink(missing_ok=True)
        pps_8t = n_act / max(1.0, tot_wall); pps_32t = pps_8t * 3.4
        bench_out[label] = {
            "fastq_stats": fq_stats, "four_shard_wall_sec": round(tot_wall, 2), "four_shard_pairs_per_sec_8t": round(pps_8t, 1),
            "four_shard_peak_rss_gib": round(peak_rss, 3), "per_shard_telemetry": shard_tels, "reducer_wall_sec": red_sec,
            "reducer_counters": red_cnt, "genespace_21chr_telemetry": gs_tel, "genespace_pairs_per_sec_8t": round(n_act / max(1.0, gs_tel["wall_sec"]), 1),
            "concordance": {k: v for k, v in conc.items() if k != "leaked_genes"}, "aws_c6id8xl_32t_est_pairs_per_sec": round(pps_32t, 1),
        }
        _log(f"  [{label}] 4-shard={pps_8t:.0f} p/s (RSS {peak_rss:.2f} GiB) | gs={n_act/max(1.0,gs_tel['wall_sec']):.0f} p/s | conc_all={conc['concordance_all_dev_exact']:.4f} conc_u50={conc['concordance_u50_unique_prom']:.4f}")

    hrs_dns = 1_750_000_000.0 / max(1.0, bench_out["dns_1m_SRR10098334"]["aws_c6id8xl_32t_est_pairs_per_sec"]) / 3600.0
    hrs_cage = 270_000_000.0 / max(1.0, bench_out["cage_1m_SRR18286261"]["aws_c6id8xl_32t_est_pairs_per_sec"]) / 3600.0
    bench_out["aws_stage_b_repricing_c6id_8xlarge"] = {"instance": "c6id.8xlarge (32 vCPU, 64 GiB RAM, 1.9 TB NVMe)", "assumed_spot_usd_per_hr": 0.48, "projected_full_1_75B_dns_hours": round(hrs_dns, 2), "projected_full_270M_cage_hours": round(hrs_cage, 2), "projected_total_hours": round(hrs_dns + hrs_cage, 2), "projected_spot_usd": round((hrs_dns + hrs_cage) * 0.48, 2)}
    bench_out["leaked_genes_excluded"] = sorted(all_leaked)
    cache_p.write_text(json.dumps(bench_out, indent=2), encoding="utf-8")
    if remove_shards_after:
        for s_idx in shard_idxs:
            for p in BT2_DIR.glob(f"{s_idx.name}.*.bt2*"): p.unlink(missing_ok=True)
        _log("  [bench_4shard] Removed temporary giant 4-shard .bt2 files after receipt lock.")
    return bench_out


def _stream_cage_run_genespace(srr: str, gs_idx: Path, guard: SplitGuard, *, max_pairs: int = 50_000_000) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, Any]]:
    """Stream PE150 wheat CAGE onto taes_genespace_21chr with 9-nt 6N+GGG trim & MAPQ>=30/AS-XS>=10."""
    cache_p = SCRATCH_DIR / "cache" / f"cage_{srr}.json.gz"
    if cache_p.is_file():
        with gzip.open(cache_p, "rt", encoding="ascii") as fh: obj = json.load(fh)
        _log(f"    [CAGE CACHE {srr}] {obj['stats']}")
        return {(k.split("|")[0], k.split("|")[1]): {int(p): float(w) for p, w in v.items()} for k, v in obj["counts"].items()}, obj["stats"]
    t0 = time.time(); r1, r2 = SCRATCH_DIR / f"cage_{srr}_1.fq", SCRATCH_DIR / f"cage_{srr}_2.fq"
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    stats: dict[str, Any] = {"srr": srr, "n_dev_mq30_as10": 0, "n_g_trimmed": 0}
    try:
        stats.update(_extract_paired_chunk(srr, max_pairs, r1, r2, trim_cage_9nt=True))
        bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--sensitive-local", "-X", "2500", "--no-unal", "--no-hd", "-x", str(gs_idx), "-1", str(r1), "-2", str(r2)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=_env())
        if bt2.stdout is None: raise RuntimeError(f"bowtie2 failed for CAGE {srr}")
        for raw_b in bt2.stdout:
            if len(ps := raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")) < 11: continue
            chrom, pos0 = _remap_genespace_coord(ps[2], int(ps[3]))
            if not guard.is_dev_chrom("taes_cs", chrom): continue
            fl = int(ps[1])
            if (fl & 0x90C) or not (fl & 0x2) or not (fl & 0x40) or int(ps[4]) < 30: continue
            as_s, xs_s, md = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < 10: continue
            rlen, ls, ts = parse_cigar_stats(ps[5])
            seq, is_rev = ps[9].upper(), bool(fl & 0x10)
            if rlen <= 0 or (not is_rev and ls > 2) or (is_rev and ts > 2): continue
            gt = int((not is_rev and ls == 0 and seq.startswith("G") and bool(md and md.startswith("0"))) or (is_rev and ts == 0 and seq.endswith("C") and bool(md and md.endswith("0"))))
            fp = (pos0 + gt) if not is_rev else (pos0 + rlen - 1 - gt)
            if fp >= 0 and not guard.is_excluded_locus("taes_cs", chrom, fp):
                counts[(chrom, "-" if is_rev else "+")][fp] += 1.0; stats["n_dev_mq30_as10"] += 1; stats["n_g_trimmed"] += gt
        bt2.stdout.close(); bt2.wait()
    finally:
        r1.unlink(missing_ok=True); r2.unlink(missing_ok=True)
    stats["wall_sec"] = round(time.time() - t0, 1); out = {k: dict(v) for k, v in counts.items()}
    with gzip.open(cache_p, "wt", encoding="ascii") as fh: json.dump({"stats": stats, "counts": {f"{k[0]}|{k[1]}": v for k, v in out.items()}}, fh)
    _log(f"    [CAGE {srr}] kept={stats['n_dev_mq30_as10']:,}/{stats['n_kept']:,} GGG={stats['frac_6_9_ggg']} ({stats['wall_sec']}s)")
    return out, stats


def _merge_ctss(maps: Sequence[Mapping[tuple[str, str], Mapping[int, float]]]) -> dict[tuple[str, str], dict[int, float]]:
    m: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for mp in maps:
        for cs, pm in mp.items():
            for p, w in pm.items(): m[cs][int(p)] += float(w)
    return {k: dict(v) for k, v in m.items()}


def _stream_dns_run_genespace(
    label: str, srr: str, gs_idx: Path, anchors: Sequence[PromoterAnchor], guard: SplitGuard, *, max_pairs: int = 40_000_000
) -> dict[str, Any]:
    """Stream 2x51bp PE wheat DNS-seq onto taes_genespace_21chr accumulating mono+core+mono200 histograms."""
    cache_p, meta_p = SCRATCH_DIR / "cache" / f"dns_{label}_{srr}.npz", SCRATCH_DIR / "cache" / f"dns_{label}_{srr}.json"
    if cache_p.is_file() and meta_p.is_file():
        arrs, meta = np.load(cache_p), json.loads(meta_p.read_text(encoding="utf-8"))
        _log(f"    [DNS CACHE {label} {srr}] {meta['stats']}")
        return {"stats": meta["stats"], "mono": arrs["mono"], "core": arrs["core"], "mono200": arrs["mono200"]}
    by_c_raw: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for row_i, anc in enumerate(anchors):
        if guard.is_dev_chrom("taes_cs", anc.chrom): by_c_raw[anc.chrom].append((anc.tss_pos0, row_i, anc.strand))
    by_c = {ch: ([t[0] for t in lst], lst) for ch, lst in ((c, sorted(v, key=lambda t: t[0])) for c, v in by_c_raw.items())}
    chrom_to_id = {ch: i for i, ch in enumerate(sorted(by_c))}
    w_len = 2 * HALF_WIN_HIST + 1
    mono_h, core_h, mono200_h = np.zeros((len(anchors), w_len), dtype=np.float64), np.zeros((len(anchors), w_len), dtype=np.float64), np.zeros((len(anchors), w_len), dtype=np.float64)
    seen_prom: set[int] = set()
    stats: dict[str, Any] = {"label": label, "srr": srr, "bt2_preset": "--fast", "n_dev_proper_r1": 0, "n_mono_120_170": 0, "n_mono_120_200": 0, "n_core_142_152": 0, "n_prom_mono_unique": 0, "n_prom_mono200_unique": 0, "n_prom_pcr_dup": 0}
    t0 = time.time(); r1, r2 = SCRATCH_DIR / f"dns_{label}_1.fq", SCRATCH_DIR / f"dns_{label}_2.fq"
    try:
        stats.update(_extract_paired_chunk(srr, max_pairs, r1, r2, trim_cycle1_n=True))
        bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--fast", "-X", "1000", "--no-unal", "--no-hd", "-x", str(gs_idx), "-1", str(r1), "-2", str(r2)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=_env())
        if bt2.stdout is None: raise RuntimeError(f"bowtie2 failed for DNS {srr}")
        for raw_b in bt2.stdout:
            if len(ps := raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")) < 11: continue
            chrom, pos0 = _remap_genespace_coord(ps[2], int(ps[3]))
            if not guard.is_dev_chrom("taes_cs", chrom): continue
            fl = int(ps[1])
            if (fl & 0x90C) or not (fl & 0x2) or not (fl & 0x40) or int(ps[4]) < 30: continue
            as_s, xs_s, _ = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < 10: continue
            tlen, is_rev = int(ps[8]), bool(fl & 0x10)
            if not ((is_rev != bool(fl & 0x20)) and ((not is_rev and tlen > 0) or (is_rev and tlen < 0))) or abs(tlen) > 998: continue
            stats["n_dev_proper_r1"] += 1
            frag_len = abs(tlen) + 2
            if not (120 <= frag_len <= 200) or (rlen := parse_cigar_stats(ps[5])[0]) <= 0: continue
            start0 = (pos0 - 1) if not is_rev else (pos0 + rlen + 1 - frag_len); end0 = start0 + frag_len
            if start0 < 0: continue
            stats["n_mono_120_200"] += 1
            is_mono, is_core = (frag_len <= 170), (142 <= frag_len <= 152)
            if is_mono: stats["n_mono_120_170"] += 1
            if is_core: stats["n_core_142_152"] += 1
            if (ent := by_c.get(chrom)) is None: continue
            coords, meta_lst = ent; mid0 = (start0 + end0 - 1) // 2; idx = bisect.bisect_left(coords, mid0 - HALF_WIN_HIST - 2)
            if idx >= len(coords) or coords[idx] > mid0 + HALF_WIN_HIST + 2: continue
            dkey = (chrom_to_id[chrom] << 48) | (start0 << 10) | frag_len
            if dkey in seen_prom: stats["n_prom_pcr_dup"] += 1; continue
            seen_prom.add(dkey); stats["n_prom_mono200_unique"] += 1
            _accumulate_mid2x_into_hist(mono200_h, meta_lst, coords, start0 + end0 - 1, 1.0, HALF_WIN_HIST, "split")
            if is_mono:
                stats["n_prom_mono_unique"] += 1
                _accumulate_mid2x_into_hist(mono_h, meta_lst, coords, start0 + end0 - 1, 1.0, HALF_WIN_HIST, "split")
            if is_core: _accumulate_mid2x_into_hist(core_h, meta_lst, coords, start0 + end0 - 1, 1.0, HALF_WIN_HIST, "split")
        bt2.stdout.close(); bt2.wait()
    finally:
        r1.unlink(missing_ok=True); r2.unlink(missing_ok=True)
    stats["wall_sec"] = round(time.time() - t0, 1)
    np.savez_compressed(cache_p, mono=mono_h.astype(np.float32), core=core_h.astype(np.float32), mono200=mono200_h.astype(np.float32))
    meta_p.write_text(json.dumps({"stats": stats}, indent=2), encoding="utf-8")
    _log(f"    [DNS {label} {srr}] proper={stats['n_dev_proper_r1']:,} mono170={stats['n_mono_120_170']:,} mono200={stats['n_mono_120_200']:,} prom170={stats['n_prom_mono_unique']:,} prom200={stats['n_prom_mono200_unique']:,} ({stats['wall_sec']}s)")
    return {"stats": stats, "mono": mono_h, "core": core_h, "mono200": mono200_h}


def _digest_stability(offs: np.ndarray, light_h: np.ndarray, heavy_h: np.ndarray) -> dict[str, Any]:
    w = (offs >= 20) & (offs <= 160); ow = offs[w].astype(np.float64)
    ml, mh = np.sum(light_h[:, w], axis=1), np.sum(heavy_h[:, w], axis=1); ok = (ml >= 10.0) & (mh >= 10.0)
    if int(np.sum(ok)) < 20:
        return {"n_valid": int(np.sum(ok)), "r_light_vs_heavy": float("nan"), "median_signed_shift_heavy_minus_light_bp": float("nan"), "sigma_digest_bp": float("nan")}
    yl, yh = (light_h[ok][:, w] / ml[ok, None]) @ ow, (heavy_h[ok][:, w] / mh[ok, None]) @ ow; diff = yh - yl
    return {"n_valid": int(np.sum(ok)), "r_light_vs_heavy": round(float(np.corrcoef(yl, yh)[0, 1]), 4), "mean_signed_shift_heavy_minus_light_bp": round(float(np.mean(diff)), 3), "median_signed_shift_heavy_minus_light_bp": round(float(np.median(diff)), 3), "sigma_digest_bp": round(float(np.std(diff, ddof=1) / np.sqrt(2.0)), 3)}


def _promoter_kmer_uniq_frac(calls: Sequence[TSSCall], k_map: Mapping[str, tuple[int, np.ndarray]], k_sz: int, half_w: int = 200) -> np.ndarray:
    out = np.zeros(len(calls), dtype=np.float32)
    for i, c in enumerate(calls):
        if (ent := k_map.get(c.gene_id)) is not None:
            p_lo, arr = ent; lo, hi = max(0, (c.tss_pos0 - half_w) - p_lo), min(arr.size, (c.tss_pos0 + half_w - k_sz + 1) - p_lo)
            if hi > lo: out[i] = float(np.mean(arr[lo:hi] == 1))
    return out


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS Stage-1A P3 Wave S1A-2 Hexaploid Wheat")
    parser.add_argument("--step", choices=("all", "prep", "bench", "cage", "dns", "finalize"), default="all")
    parser.add_argument("--bench-pairs", type=int, default=1_000_000)
    parser.add_argument("--cage-pairs-per-run", type=int, default=0)
    parser.add_argument("--dns-pairs-per-run", type=int, default=40_000_000)
    parser.add_argument("--keep-scratch", action="store_true")
    args = parser.parse_args(argv)

    t0 = time.time(); lock_p = check_path_allowed(REPO_ROOT / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json")
    lock_rec = json.loads(lock_p.read_text(encoding="utf-8"))["organisms"]["taes_cs"]; guard = SplitGuard(lock_p)
    for d in (SCRATCH_DIR, STAGED_DIR, BT2_DIR): d.mkdir(parents=True, exist_ok=True)

    prep_res = phase_prep_and_index(lock_rec, guard, build_shards=(args.step in ("all", "prep", "bench")))
    if args.step == "prep": _log(f"DONE prep in {time.time() - t0:.1f}s"); return 0

    _, dev_genes = parse_wheat_gff_all_and_dev(lock_rec["gff_path"], chrom_lengths=lock_rec["chrom_lengths_bp"], guard=guard)
    bench_res = phase_bench_4shard(guard, n_pairs_each=args.bench_pairs, remove_shards_after=True)
    if args.step == "bench": _log(f"DONE bench in {time.time() - t0:.1f}s"); return 0

    gs_idx = BT2_DIR / "taes_genespace_21chr"
    _log("=== PHASE 4: High-depth Chinese Spring PE150 CAGE staging & Frame-RepSplit ===")
    cage_stats, h1_maps, h2_maps, rep3_maps, rep4_maps = {}, [], [], [], []
    for half_key, rlist in CAGE_RUNS.items():
        for rinfo in rlist:
            lim = args.cage_pairs_per_run if args.cage_pairs_per_run > 0 else int(rinfo["max_pairs"])
            ct, st = _stream_cage_run_genespace(rinfo["srr"], gs_idx, guard, max_pairs=lim)
            cage_stats[rinfo["srr"]] = {**rinfo, **st}
            (h1_maps if half_key == "half1_rep1" else h2_maps).append(ct)
            if rinfo["gsm"] == "GSM5943585": rep3_maps.append(ct)
            elif rinfo["gsm"] == "GSM5943586": rep4_maps.append(ct)

    ct_h1, ct_h2, ct_r3, ct_r4 = _merge_ctss(h1_maps), _merge_ctss(h2_maps), _merge_ctss(rep3_maps), _merge_ctss(rep4_maps)
    ct_all = _merge_ctss([ct_h1, ct_h2])
    rs_1_vs_34 = evaluate_frame_repsplit(call_wheat_tss_clusters(ct_h1, genes=dev_genes, guard=guard, min_tags=5.0), ct_h2, min_rep2_tags=3.0)
    rs_3_vs_4 = evaluate_frame_repsplit(call_wheat_tss_clusters(ct_r3, genes=dev_genes, guard=guard, min_tags=5.0), ct_r4, min_rep2_tags=3.0)
    _log(f"  [CAGE Frame-RepSplit] Rep1 vs Rep3+4: n={rs_1_vs_34['n_rep2_confirmed']}/{rs_1_vs_34['n_rep1_calls']} sigma_tss={rs_1_vs_34['sigma_tss_bp']:.2f}bp (MAD={rs_1_vs_34['sigma_tss_mad_bp']:.2f}bp, exact0={100*rs_1_vs_34['frac_exact_0bp']:.1f}%)")
    if args.step == "cage": _log(f"DONE cage in {time.time() - t0:.1f}s"); return 0

    gs_index = load_genespace_sequences_dev(SCRATCH_DIR / "taes_genespace_21chr.fa", guard)
    leaked_set = set(bench_res.get("leaked_genes_excluded", []))
    raw_calls = call_wheat_tss_clusters(ct_all, genes=dev_genes, guard=guard, gs_index=gs_index, half_win_seq=HALF_WIN_SEQ, min_tags=5.0)
    calls = [c for c in raw_calls if c.gene_id not in leaked_set]
    anchors = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls]
    _log(f"  Active DEV CAGE promoters: {len(calls)} (excluded {len(raw_calls) - len(calls)} off-gene leakage windows)")

    _log("=== PHASE 5: High-depth 2-replicate Chinese Spring PE DNS-seq staging ===")
    dns_res = {lbl: _stream_dns_run_genespace(lbl, info["srr"], gs_idx, anchors, guard, max_pairs=args.dns_pairs_per_run) for lbl, info in DNS_RUNS.items()}
    if args.step == "dns": _log(f"DONE dns in {time.time() - t0:.1f}s"); return 0

    _log("=== PHASE 6: Frame-H 1:1:1 A:B:D Triads, Ceiling Gates & Packaging ===")
    with gzip.open(SCRATCH_DIR / "cache" / "dev_dna_cache.json.gz", "rt", encoding="ascii") as fh: prom_meta = json.load(fh)["prom_meta"]
    u50_prom = _promoter_kmer_uniq_frac(calls, load_gw_kmer_counts_by_gene(SCRATCH_DIR / "cache" / "gw_uniq_k50.bin", prom_meta), 50, 200)
    u35_prom = _promoter_kmer_uniq_frac(calls, load_gw_kmer_counts_by_gene(SCRATCH_DIR / "cache" / "gw_uniq_k35.bin", prom_meta), 35, 200)
    u50_by_gid = {c.gene_id: float(u50_prom[i]) for i, c in enumerate(calls)}

    offs = np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32); f32 = lambda a: np.asarray(a, dtype=np.float32)
    m_r1, m_r2 = dns_res["light_rep1"]["mono"] + dns_res["heavy_rep1"]["mono"], dns_res["light_rep2"]["mono"] + dns_res["heavy_rep2"]["mono"]
    m200_r1, m200_r2 = dns_res["light_rep1"]["mono200"] + dns_res["heavy_rep1"]["mono200"], dns_res["light_rep2"]["mono200"] + dns_res["heavy_rep2"]["mono200"]
    c_r1, c_r2 = dns_res["light_rep1"]["core"] + dns_res["heavy_rep1"]["core"], dns_res["light_rep2"]["core"] + dns_res["heavy_rep2"]["core"]
    m_light, m_heavy = dns_res["light_rep1"]["mono"] + dns_res["light_rep2"]["mono"], dns_res["heavy_rep1"]["mono"] + dns_res["heavy_rep2"]["mono"]

    prom_npz_p = STAGED_DIR / "taes_cs_dev_promoters.npz"
    np.savez_compressed(
        prom_npz_p, offsets_bp=offs, gene_id=np.array([c.gene_id for c in calls], dtype=str),
        chrom=np.array([c.chrom for c in calls], dtype=str), strand=np.array([c.strand for c in calls], dtype=str),
        tss_pos0=np.array([c.tss_pos0 for c in calls], dtype=np.int64), total_tags=np.array([c.total_tags for c in calls], dtype=np.float32),
        iqr_bp=np.array([c.iqr_bp for c in calls], dtype=np.float32), utr5_len_bp=np.array([c.utr5_len_bp for c in calls], dtype=np.int32),
        promoter_seq=np.array([c.promoter_seq or "" for c in calls], dtype=str),
        cds_intervals_json=np.array([json.dumps([[lo, hi] for lo, hi in c.cds_intervals_rel_bp]) for c in calls], dtype=str),
        u50_unique_frac_200bp=u50_prom, u35_unique_frac_200bp=u35_prom,
        dns_mono_rep1=f32(m_r1), dns_mono_rep2=f32(m_r2), dns_mono200_rep1=f32(m200_r1), dns_mono200_rep2=f32(m200_r2),
        dns_core_rep1=f32(c_r1), dns_core_rep2=f32(c_r2),
        dns_mono_light_rep1=f32(dns_res["light_rep1"]["mono"]), dns_mono_light_rep2=f32(dns_res["light_rep2"]["mono"]),
        dns_mono_heavy_rep1=f32(dns_res["heavy_rep1"]["mono"]), dns_mono_heavy_rep2=f32(dns_res["heavy_rep2"]["mono"]),
    )

    with gzip.open(SCRATCH_DIR / "cache" / "dev_triads.json.gz", "rt", encoding="ascii") as fh: triads = json.load(fh)
    id2r = {c.gene_id: i for i, c in enumerate(calls)}
    triad_ds = build_wheat_frame_h_triads(
        triads, {c.gene_id: c for c in calls}, gs_index,
        {"mono_rep1": (id2r, m_r1), "mono_rep2": (id2r, m_r2), "mono_all": (id2r, m_r1 + m_r2), "mono200_rep1": (id2r, m200_r1), "mono200_rep2": (id2r, m200_r2), "core_all": (id2r, c_r1 + c_r2), "mono_light10u": (id2r, m_light), "mono_heavy100u": (id2r, m_heavy)},
        u50_by_gid, guard, max_workers=THREADS,
    )
    triad_npz_p = STAGED_DIR / "taes_cs_abd_triads_dev.npz"
    np.savez_compressed(triad_npz_p, **{k: v for k, v in triad_ds.items() if isinstance(v, np.ndarray)})
    _log(f"  Frame-H 1:1:1 DEV triads staged: {triad_ds['stats']}")

    tss_sh = rs_1_vs_34["shifts_bp"] if rs_1_vs_34["shifts_bp"].size >= 2 else None
    u50_ok = u50_prom >= 0.80
    triad_gids = set(triad_ds["gene_id_a"].tolist()) | set(triad_ds["gene_id_b"].tolist()) | set(triad_ds["gene_id_d"].tolist())
    triad_mask = np.array([c.gene_id in triad_gids for c in calls], dtype=bool); triad_u50_mask = triad_mask & u50_ok
    ceilings = {
        "all_dev_promoters_rep1_vs_rep2": evaluate_stage1a_ceiling(offs, m_r1, m_r2, counts_core_half1=c_r1, counts_core_half2=c_r2, tss_rep_shifts_bp=tss_sh),
        "all_dev_promoters_mono200_sensitivity": evaluate_stage1a_ceiling(offs, m200_r1, m200_r2, counts_core_half1=c_r1, counts_core_half2=c_r2, tss_rep_shifts_bp=tss_sh),
        "u50_ge080_dev_promoters": evaluate_stage1a_ceiling(offs, m_r1[u50_ok], m_r2[u50_ok], counts_core_half1=c_r1[u50_ok], counts_core_half2=c_r2[u50_ok], tss_rep_shifts_bp=tss_sh),
        "light10u_rep1_vs_rep2": evaluate_stage1a_ceiling(offs, dns_res["light_rep1"]["mono"], dns_res["light_rep2"]["mono"], tss_rep_shifts_bp=tss_sh),
        "heavy100u_rep1_vs_rep2": evaluate_stage1a_ceiling(offs, dns_res["heavy_rep1"]["mono"], dns_res["heavy_rep2"]["mono"], tss_rep_shifts_bp=tss_sh),
        "triad_all_genes_rep1_vs_rep2": evaluate_stage1a_ceiling(offs, m_r1[triad_mask], m_r2[triad_mask], counts_core_half1=c_r1[triad_mask], counts_core_half2=c_r2[triad_mask], tss_rep_shifts_bp=tss_sh) if int(np.sum(triad_mask)) >= 20 else None,
        "triad_u50_ge080_genes": evaluate_stage1a_ceiling(offs, m_r1[triad_u50_mask], m_r2[triad_u50_mask], counts_core_half1=c_r1[triad_u50_mask], counts_core_half2=c_r2[triad_u50_mask], tss_rep_shifts_bp=tss_sh) if int(np.sum(triad_u50_mask)) >= 20 else None,
        "triad_mono200_sensitivity": evaluate_stage1a_ceiling(offs, m200_r1[triad_mask], m200_r2[triad_mask], tss_rep_shifts_bp=tss_sh) if int(np.sum(triad_mask)) >= 20 else None,
        "triad_subgenome_a_frame_h": evaluate_stage1a_ceiling(offs, triad_ds["mono_rep1_a"], triad_ds["mono_rep2_a"], tss_rep_shifts_bp=tss_sh) if triad_ds["mono_rep1_a"].shape[0] >= 20 else None,
    }
    digest_stab = {"all_dev_promoters": _digest_stability(offs, m_light, m_heavy), "triad_genes": _digest_stability(offs, m_light[triad_mask], m_heavy[triad_mask]) if int(np.sum(triad_mask)) >= 20 else None}
    strip_rs = lambda d: {k: v for k, v in d.items() if k not in ("shifts_bp", "confirmed_gene_ids")}
    payload = {
        "blinded_stage1a_only": True, "vault_final_sealed": True, "zero_pos_lab_evaluation": True,
        "species_key": "taes_cs", "assembly": "GCF_018294505.1_IWGSC_CS_RefSeq_v2.1",
        "dev_homoeologous_groups": [1, 2, 3, 4, 7], "vault_final_groups_sealed": [5, 6],
        "prjna893232_aikang58_excluded": True, "scope_flag": "panel_restricted_rank2_helmert",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "prep_and_index": prep_res, "benchmark_4shard_2M": bench_res,
        "cage_staging": {"runs": cage_stats, "n_dev_promoters_active": len(calls), "n_excluded_offgene_leakage": len(raw_calls) - len(calls), "frame_repsplit_rep1_vs_rep34": strip_rs(rs_1_vs_34), "frame_repsplit_rep3_vs_rep4": strip_rs(rs_3_vs_4), "u50_unique_frac_median": round(float(np.median(u50_prom)), 4) if u50_prom.size else 0.0, "u35_unique_frac_median": round(float(np.median(u35_prom)), 4) if u35_prom.size else 0.0, "n_promoters_u50_ge_080": int(np.sum(u50_ok))},
        "dns_staging": {lbl: d["stats"] for lbl, d in dns_res.items()},
        "light10u_vs_heavy100u_stability": digest_stab, "frame_h_triads": triad_ds["stats"],
        "stage1a_ceilings": ceilings,
        "staged_artifacts": {"dev_promoters_npz": str(prom_npz_p), "abd_triads_dev_npz": str(triad_npz_p)},
        "elapsed_seconds": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if not args.keep_scratch and SCRATCH_DIR.is_dir():
        shutil.rmtree(SCRATCH_DIR, ignore_errors=True); SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"DONE in {payload['elapsed_seconds']}s -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
