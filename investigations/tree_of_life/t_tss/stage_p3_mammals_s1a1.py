"""EXP T-TSS Stage 1 (P3 Wave S1A-1): Non-Human Mammalian CD4+ Micro-C & PRO-seq Gate.

Blinded Stage-1A protocol kill/pass benchmark (Mmul_10 + CanFam3.1) and automatic
pre-registered Step-B branching (PAIR_MET_01 mmul<->panu and/or CAGE-anchored
PAIR_MET_03 mmul<->cfam). Strictly DEV-only via first-line ``SplitGuard`` checks
(VAULT_FINAL 100% sealed; zero pos_lab evaluation; zero AST ``assert`` statements).
"""
from __future__ import annotations

import argparse, bisect, csv, gzip, io, json, os, shutil, subprocess, sys, threading, time, urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.ceiling_and_gates import evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.mammal_frame_h_aligner import (
    build_mammal_frame_h_pairs, call_mammal_tss_clusters, evaluate_proseq_5p_vs_cage,
    load_assembly_report, load_epdnew_tss_dev, load_ucsc_chain_dev,
    match_mammal_1to1_orthologs, merge_ctss_maps, pack_mammal_species_npz, parse_refseq_mammal_genes,
)
from investigations.tree_of_life.t_tss.map_adapter import PromoterAnchor, TIER3_CAP, _accumulate_mid2x_into_hist
from investigations.tree_of_life.t_tss.starts_adapter import (
    TSSCall, evaluate_frame_repsplit, parse_cigar_stats, parse_sam_optional_tags, read_fasta_dev,
)

STAGE1_ROOT = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
REFS_DIR, BT2_DIR = STAGE1_ROOT / "refs", STAGE1_ROOT / "bt2_idx"
STAGED_DIR, SCRATCH_DIR = STAGE1_ROOT / "staged" / "mammals_s1a1", STAGE1_ROOT / "scratch_mammals_s1a1"
OUT_JSON = REPO_ROOT / "results" / "t_tss" / "stage1a_ceiling_mammals_s1a1.json"
BOWTIE2_BIN, BOWTIE2_BUILD = "/home/oliver/mamba/envs/depth/bin/bowtie2", "/home/oliver/mamba/envs/depth/bin/bowtie2-build"
THREADS, HALF_WIN_HIST, HALF_WIN_SEQ = 6, 500, 550

SPECIES_REFS: dict[str, dict[str, str]] = {
    "mmul": {
        "report": str(REFS_DIR / "mmul" / "GCF_003339765.1_Mmul_10_assembly_report.txt"),
        "fasta": str(REFS_DIR / "mmul" / "GCF_003339765.1_Mmul_10_genomic.fna.gz"),
        "gff": str(REFS_DIR / "mmul" / "GCF_003339765.1_Mmul_10_genomic.gff.gz"),
        "epd_url": "https://epd.expasy.org/ftp/epdnew/M_mulatta/current/Rm_EPDnew.bed",
        "chain_url": "https://hgdownload.soe.ucsc.edu/goldenPath/rheMac8/liftOver/rheMac8ToRheMac10.over.chain.gz",
    },
    "cfam": {
        "report": str(REFS_DIR / "cfam" / "GCF_000002285.3_CanFam3.1_assembly_report.txt"),
        "fasta": str(REFS_DIR / "cfam" / "GCF_000002285.3_CanFam3.1_genomic.fna.gz"),
        "gff": str(REFS_DIR / "cfam" / "GCF_000002285.3_CanFam3.1_genomic.gff.gz"),
        "epd_url": "https://epd.expasy.org/ftp/epdnew/C_familiaris/current/Cf_EPDnew.bed",
    },
    "panu": {
        "report": str(REFS_DIR / "panu" / "GCF_000264685.3_Panu_3.0_assembly_report.txt"),
        "fasta": str(REFS_DIR / "panu" / "GCF_000264685.3_Panu_3.0_genomic.fna.gz"),
        "gff": str(REFS_DIR / "panu" / "GCF_000264685.3_Panu_3.0_genomic.gff.gz"),
    },
}

RUN_PLAN: dict[str, dict[str, Any]] = {
    "mmul": {
        "microc_donors": [{"donor_id": "mmul_ind6_F", "srr": "SRR39961851", "sample": "SAMN62115820"},
                          {"donor_id": "mmul_ind5_M", "srr": "SRR39961854", "sample": "SAMN62115821"}],
        "proseq_donors": [{"donor_id": "mmul_ind4_F", "srr": "SRR39924550", "sample": "SAMN62074098"},
                          {"donor_id": "mmul_ind5_M", "srr": "SRR39924540", "sample": "SAMN62074097"}],
    },
    "cfam": {
        "microc_donors": [{"donor_id": "cfam_ind5_F", "srr": "SRR39961810", "sample": "SAMN62115845"},
                          {"donor_id": "cfam_ind3_M", "srr": "SRR39961813", "sample": "SAMN62115847"}],
        "proseq_donors": [{"donor_id": "cfam_ind1_M", "srr": "SRR39924564", "sample": "SAMN62074129"},
                          {"donor_id": "cfam_ind8_M", "srr": "SRR39924594", "sample": "SAMN62074124"}],
        "doga_cage_spleen": ["SRR36380852", "SRR36380909"],
    },
    "panu": {
        "microc_donors": [{"donor_id": "panu_ind8_F", "srr": "SRR39961831", "sample": "SAMN62115875"},
                          {"donor_id": "panu_ind7_M", "srr": "SRR39961878", "sample": "SAMN62115878"}],
        "proseq_donors": [{"donor_id": "panu_ind3_F", "srr": "SRR39924615", "sample": "SAMN62074158"},
                          {"donor_id": "panu_ind7_M", "srr": "SRR39924610", "sample": "SAMN62074153"}],
    },
}


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)
def _env() -> dict[str, str]:
    e = os.environ.copy()
    e["PATH"], e["OMP_NUM_THREADS"] = f"/home/oliver/mamba/envs/depth/bin:/home/oliver/mamba/envs/analysis/bin:{e.get('PATH', '')}", "1"
    return e


def _dl_file(url: str, dest: Path, *, check_gzip: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 100:
        if not check_gzip or subprocess.run(["gzip", "-t", str(dest)], capture_output=True).returncode == 0:
            return dest
        dest.unlink(missing_ok=True)
    last_err = ""
    urls_try = [url.replace("https://", "http://", 1), url] if url.startswith("https://ftp.sra.ebi.ac.uk") else [url]
    for attempt in range(8):
        u_cur = urls_try[attempt % len(urls_try)]
        proc = subprocess.run(["curl", "-4", "-fsSL", "--retry", "20", "--retry-delay", "10", "--retry-all-errors", "--connect-timeout", "30", "--speed-time", "120", "--speed-limit", "1000", "-C", "-", "-o", str(dest), u_cur], capture_output=True, text=True)
        if proc.returncode == 0 and dest.is_file() and dest.stat().st_size > 100:
            if not check_gzip or subprocess.run(["gzip", "-t", str(dest)], capture_output=True).returncode == 0:
                return dest
            dest.unlink(missing_ok=True)
        last_err = proc.stderr.strip(); time.sleep(10 * (attempt + 1))
    dest.unlink(missing_ok=True)
    raise RuntimeError(f"Download failed for {url}: {last_err}")


def _resolve_ena_fastq_urls(srr: str) -> list[str]:
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={srr}&result=read_run&fields=run_accession,fastq_ftp&format=tsv"
    rows = list(csv.DictReader(io.StringIO(urllib.request.urlopen(url, timeout=45).read().decode("utf-8")), delimiter="\t"))
    if not rows or not rows[0].get("fastq_ftp"):
        raise RuntimeError(f"ENA filereport returned no fastq_ftp for {srr}")
    return [f"https://{u}" for u in rows[0]["fastq_ftp"].split(";") if u.strip()]


def ensure_bt2_index(sp: str) -> Path:
    """Build low-RAM (<4 GiB) 6-thread bowtie2 index if not already present."""
    idx_dir, idx_prefix = BT2_DIR / sp, BT2_DIR / sp / sp
    if Path(f"{idx_prefix}.1.bt2").is_file() and Path(f"{idx_prefix}.rev.2.bt2").is_file():
        return idx_prefix
    idx_dir.mkdir(parents=True, exist_ok=True)
    fasta_p = check_path_allowed(SPECIES_REFS[sp]["fasta"])
    _log(f"  [bt2-build {sp}] building index (6T, --bmax 300000000 --dcv 1024) from {fasta_p.name}")
    t0 = time.time()
    subprocess.run([BOWTIE2_BUILD, "--threads", str(THREADS), "--bmax", "300000000", "--dcv", "1024", "-q", str(fasta_p), str(idx_prefix)], env=_env(), check=True)
    _log(f"  [bt2-build {sp}] DONE in {time.time() - t0:.1f}s")
    return idx_prefix


def _index_anchors_fast(anchors: Sequence[PromoterAnchor], sp: str, guard: SplitGuard) -> dict[str, tuple[list[int], list[tuple[int, int, str]]]]:
    by_c: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for row_i, anc in enumerate(anchors):
        if guard.is_dev_chrom(sp, anc.chrom):
            by_c[anc.chrom].append((anc.tss_pos0, row_i, anc.strand))
    return {ch: ([t[0] for t in lst], lst) for ch, lst in ((c, sorted(v, key=lambda t: t[0])) for c, v in by_c.items())}


def _near_any_anchor(by_c: Mapping[str, tuple[list[int], Any]], chrom: str, pos0: int, pad: int) -> bool:
    if (ent := by_c.get(chrom)) is None:
        return False
    coords = ent[0]; i = bisect.bisect_left(coords, pos0 - pad)
    return i < len(coords) and coords[i] <= pos0 + pad


def stream_se_doga_cage_run(
    srr: str, sp: str, idx_prefix: Path, guard: SplitGuard, *, min_mapq: int = 30, min_as_xs_gap: int = 10
) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, int]]:
    """Stream DoGA CAGE SE run stripping 5' EcoP15I (CAGCAG) & 3' TCGTATGCCGTCT adapter."""
    cache_p = SCRATCH_DIR / "cache" / f"cage_{sp}_{srr}.json.gz"
    if cache_p.is_file():
        with gzip.open(cache_p, "rt", encoding="ascii") as fh:
            obj = json.load(fh)
        _log(f"    [CAGE CACHE {sp} {srr}] {obj['stats']}")
        return {(k.split("|")[0], k.split("|")[1]): {int(p): float(w) for p, w in v.items()} for k, v in obj["counts"].items()}, obj["stats"]
    fq, t0 = SCRATCH_DIR / f"{srr}.fastq.gz", time.time()
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    stats = {"n_raw": 0, "n_trimmed": 0, "n_dev_mq_kept": 0, "n_g_trimmed": 0}
    try:
        _dl_file(_resolve_ena_fastq_urls(srr)[0], fq, check_gzip=True)
        bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--sensitive", "--no-unal", "--no-hd", "-x", str(idx_prefix), "-U", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=_env())
        if bt2.stdin is None or bt2.stdout is None:
            raise RuntimeError(f"bowtie2 pipe failed for {srr}")
        def _feed() -> None:
            buf: list[str] = []
            try:
                with gzip.open(fq, "rt", encoding="ascii", errors="ignore") as fin:
                    while (h := fin.readline()):
                        s, pl, q = fin.readline().strip(), fin.readline(), fin.readline().strip()
                        stats["n_raw"] += 1
                        if s.startswith("CAGCAG"):
                            s, q = s[6:], q[6:]
                        if (ix := s.find("TCGTATGCCG")) >= 0:
                            s, q = s[:ix], q[:ix]
                        elif (ix := s.find("AGATCGGAAG")) >= 0:
                            s, q = s[:ix], q[:ix]
                        if len(s) >= 18:
                            stats["n_trimmed"] += 1; buf.append(f"{h}{s}\n{pl}{q}\n")
                            if len(buf) >= 4096:
                                bt2.stdin.write("".join(buf).encode("ascii")); buf.clear()
                    if buf:
                        bt2.stdin.write("".join(buf).encode("ascii"))
            finally:
                bt2.stdin.close()
        th = threading.Thread(target=_feed, daemon=True); th.start()
        for raw_b in bt2.stdout:
            if len(ps := raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")) < 11 or not guard.is_dev_chrom(sp, ps[2]):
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
            pos0, seq, is_rev = int(ps[3]) - 1, ps[9].upper(), bool(flag & 0x10)
            if (not is_rev and ls > 5) or (is_rev and ts > 5):
                continue
            gt = int((not is_rev and ls == 0 and seq.startswith("G") and bool(md and md.startswith("0"))) or (is_rev and ts == 0 and seq.endswith("C") and bool(md and md.endswith("0"))))
            fp = (pos0 + gt) if not is_rev else (pos0 + rlen - 1 - gt)
            if fp >= 0 and not guard.is_excluded_locus(sp, chrom, fp):
                counts[(chrom, "-" if is_rev else "+")][fp] += 1.0
                stats["n_dev_mq_kept"] += 1; stats["n_g_trimmed"] += gt
        th.join(); bt2.stdout.close(); bt2.wait()
    finally:
        fq.unlink(missing_ok=True)
    out = {k: dict(v) for k, v in counts.items()}
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(cache_p, "wt", encoding="ascii") as fh:
        json.dump({"stats": stats, "counts": {f"{k[0]}|{k[1]}": v for k, v in out.items()}}, fh)
    _log(f"    [DoGA CAGE {sp} {srr}] kept={stats['n_dev_mq_kept']}/{stats['n_raw']} ({time.time() - t0:.1f}s)")
    return out, stats


def _detect_proseq_5p_umi(fq1: Path, fq2: Path, idx_prefix: Path) -> tuple[int, int]:
    """Auto-detect modal 5'-UMI/barcode soft-clip lengths on R1 & R2 from 40k pairs."""
    from collections import Counter
    proc = subprocess.run(
        [BOWTIE2_BIN, "-p", str(THREADS), "--sensitive-local", "-X", "1000", "-u", "40000",
         "--no-unal", "--no-hd", "-x", str(idx_prefix), "-1", str(fq1), "-2", str(fq2)],
        capture_output=True, text=True, env=_env(),
    )
    c1: Counter[int] = Counter(); c2: Counter[int] = Counter()
    for ln in proc.stdout.splitlines():
        if len(ps := ln.split("\t")) < 11 or ((fl := int(ps[1])) & 0x904) or not (fl & 0x2) or int(ps[4]) < 20:
            continue
        _, ls, ts = parse_cigar_stats(ps[5])
        (c1 if (fl & 0x40) else c2)[ts if (fl & 0x10) else ls] += 1
    def _pick(cnt: Counter[int]) -> int:
        tot = sum(cnt.values())
        return int(v) if (tot >= 20 and (v := cnt.most_common(1)[0][0]) >= 2 and cnt[v] / tot >= 0.35) else 0
    return _pick(c1), _pick(c2)


def stream_pe_proseq_run(
    srr: str, sp: str, idx_prefix: Path, anchors: Sequence[PromoterAnchor], guard: SplitGuard, *,
    min_mapq: int = 30, min_as_xs_gap: int = 10,
) -> dict[str, Any]:
    """Stream PE PRO-seq with auto 5'-UMI & 3'-adapter trimming via interleaved pipe."""
    cache_p, meta_p = SCRATCH_DIR / "cache" / f"proseq_{sp}_{srr}.npz", SCRATCH_DIR / "cache" / f"proseq_{sp}_{srr}.json.gz"
    if cache_p.is_file() and meta_p.is_file():
        with gzip.open(meta_p, "rt", encoding="ascii") as fh:
            meta = json.load(fh)
        arrs = np.load(cache_p)
        _log(f"    [PRO-seq CACHE {sp} {srr}] {meta['stats']}")
        return {"stats": meta["stats"], "ctss": {k: {(cs.split("|")[0], cs.split("|")[1]): {int(p): float(w) for p, w in v.items()} for cs, v in d.items()} for k, d in meta["ctss"].items()}, "pause_r2sense": arrs["pause_r2sense"], "pause_r1sense": arrs["pause_r1sense"]}
    urls = _resolve_ena_fastq_urls(srr)
    fq1, fq2 = SCRATCH_DIR / f"{srr}_1.fastq.gz", SCRATCH_DIR / f"{srr}_2.fastq.gz"
    by_c = _index_anchors_fast(anchors, sp, guard)
    chrom_to_id = {ch: i for i, ch in enumerate(sorted(by_c))}
    pause_r2s, pause_r1s = np.zeros(len(anchors), dtype=np.float64), np.zeros(len(anchors), dtype=np.float64)
    ctss = {k: defaultdict(lambda: defaultdict(float)) for k in ("r2s_le60", "r2s_le80", "r2s_all", "r1s_le60", "r1s_le80", "r1s_all")}
    seen_prom: set[int] = set()
    stats: dict[str, Any] = {"r1_trim5": 0, "r2_trim5": 0, "n_raw_pairs": 0, "n_trimmed_pairs": 0, "n_dev_proper_r1": 0, "n_frag_le60": 0, "n_frag_le80": 0, "n_prom_unique": 0, "n_pcr_dup_prom": 0, "sense_hits_r2s": 0, "sense_hits_r1s": 0}
    t0 = time.time()
    try:
        _dl_file(urls[0], fq1, check_gzip=True); _dl_file(urls[1], fq2, check_gzip=True)
        t5_1, t5_2 = _detect_proseq_5p_umi(fq1, fq2, idx_prefix)
        stats["r1_trim5"], stats["r2_trim5"] = t5_1, t5_2
        _log(f"    [PRO-seq {sp} {srr}] auto 5'-UMI trim: R1={t5_1}bp, R2={t5_2}bp")
        bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), "--sensitive-local", "--score-min", "G,16,4", "-X", "1000", "--no-unal", "--no-hd", "-x", str(idx_prefix), "--interleaved", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=_env())
        if bt2.stdin is None or bt2.stdout is None:
            raise RuntimeError(f"bowtie2 failed for PRO-seq {srr}")

        def _feed_pe() -> None:
            buf: list[str] = []
            try:
                with gzip.open(fq1, "rt", encoding="ascii", errors="ignore") as f1, gzip.open(fq2, "rt", encoding="ascii", errors="ignore") as f2:
                    while (h1 := f1.readline()):
                        s1, p1, q1 = f1.readline().strip(), f1.readline(), f1.readline().strip()
                        h2, s2, p2, q2 = f2.readline(), f2.readline().strip(), f2.readline(), f2.readline().strip()
                        stats["n_raw_pairs"] += 1
                        if t5_1: s1, q1 = s1[t5_1:], q1[t5_1:]
                        if t5_2: s2, q2 = s2[t5_2:], q2[t5_2:]
                        if (ix := s1.find("AGATCGGAAG")) >= 0: s1, q1 = s1[:ix], q1[:ix]
                        if (ix := s2.find("GATCGTCGGA")) >= 0: s2, q2 = s2[:ix], q2[:ix]
                        if len(s1) >= 16 and len(s2) >= 16:
                            stats["n_trimmed_pairs"] += 1
                            buf.append(f"{h1}{s1}\n{p1}{q1}\n{h2}{s2}\n{p2}{q2}\n")
                            if len(buf) >= 2048:
                                bt2.stdin.write("".join(buf).encode("ascii")); buf.clear()
                    if buf:
                        bt2.stdin.write("".join(buf).encode("ascii"))
            finally:
                bt2.stdin.close()

        th = threading.Thread(target=_feed_pe, daemon=True); th.start()
        for raw_b in bt2.stdout:
            if len(ps := raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")) < 11 or not guard.is_dev_chrom(sp, ps[2]):
                continue
            chrom, flag = ps[2], int(ps[1])
            if (flag & 0x90C) or not (flag & 0x2) or not (flag & 0x40) or int(ps[4]) < min_mapq:
                continue
            as_s, xs_s, _ = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < min_as_xs_gap:
                continue
            tlen = int(ps[8]); frag_len = abs(tlen)
            if frag_len < 15 or frag_len > 1000:
                continue
            rlen, ls, ts = parse_cigar_stats(ps[5])
            is_r1_rev, pos0 = bool(flag & 0x10), int(ps[3]) - 1
            if rlen <= 0 or (not is_r1_rev and (tlen <= 0 or ls > 4)) or (is_r1_rev and (tlen >= 0 or ts > 4)):
                continue
            start0, end0 = (pos0, pos0 + frag_len) if not is_r1_rev else (pos0 + rlen - frag_len, pos0 + rlen)
            if start0 < 0 or end0 <= start0:
                continue
            stats["n_dev_proper_r1"] += 1
            if frag_len <= 60: stats["n_frag_le60"] += 1
            if frag_len <= 80: stats["n_frag_le80"] += 1
            if (ent := by_c.get(chrom)) is None:
                continue
            coords, meta_list = ent
            lo, hi = bisect.bisect_left(coords, start0 - 300), bisect.bisect_right(coords, end0 + 300)
            if lo >= hi:
                continue
            dkey = (chrom_to_id[chrom] << 50) | (start0 << 12) | (frag_len << 1) | int(is_r1_rev)
            if dkey in seen_prom:
                stats["n_pcr_dup_prom"] += 1; continue
            seen_prom.add(dkey); stats["n_prom_unique"] += 1
            st_r2s, fp_r2s, tp_r2s = ("+", start0, end0 - 1) if is_r1_rev else ("-", end0 - 1, start0)
            st_r1s, fp_r1s, tp_r1s = ("-", end0 - 1, start0) if is_r1_rev else ("+", start0, end0 - 1)
            for s_k, s_v in (("r2s", (st_r2s, fp_r2s)), ("r1s", (st_r1s, fp_r1s))):
                if not guard.is_excluded_locus(sp, chrom, s_v[1]):
                    ctss[f"{s_k}_all"][(chrom, s_v[0])][s_v[1]] += 1.0
                    if frag_len <= 80: ctss[f"{s_k}_le80"][(chrom, s_v[0])][s_v[1]] += 1.0
                    if frag_len <= 60: ctss[f"{s_k}_le60"][(chrom, s_v[0])][s_v[1]] += 1.0
            for idx in range(lo, hi):
                tss0, row_i, anc_st = meta_list[idx]
                if anc_st == st_r2s and -20 <= ((tp_r2s - tss0) if anc_st == "+" else (tss0 - tp_r2s)) <= 200:
                    pause_r2s[row_i] += 1.0; stats["sense_hits_r2s"] += 1
                if anc_st == st_r1s and -20 <= ((tp_r1s - tss0) if anc_st == "+" else (tss0 - tp_r1s)) <= 200:
                    pause_r1s[row_i] += 1.0; stats["sense_hits_r1s"] += 1
        th.join(); bt2.stdout.close(); bt2.wait()
    finally:
        fq1.unlink(missing_ok=True); fq2.unlink(missing_ok=True)
    ctss_out = {k: {cs: dict(pm) for cs, pm in v.items()} for k, v in ctss.items()}
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_p, pause_r2sense=pause_r2s, pause_r1sense=pause_r1s)
    with gzip.open(meta_p, "wt", encoding="ascii") as fh:
        json.dump({"stats": stats, "ctss": {k: {f"{cs[0]}|{cs[1]}": pm for cs, pm in v.items()} for k, v in ctss_out.items()}}, fh)
    _log(f"    [PRO-seq {sp} {srr}] proper={stats['n_dev_proper_r1']} le60={stats['n_frag_le60']} r2s={stats['sense_hits_r2s']} r1s={stats['sense_hits_r1s']} ({time.time() - t0:.1f}s)")
    return {"stats": stats, "ctss": ctss_out, "pause_r2sense": pause_r2s, "pause_r1sense": pause_r1s}


def _frag_len_summary(fh: np.ndarray) -> dict[str, Any]:
    tot = int(fh.sum())
    bins = {f"{lo}_{hi}": int(fh[lo : hi + 1].sum()) for lo, hi in ((1, 119), (120, 170), (142, 152), (171, 250), (251, 400), (401, 600), (601, 1000))}
    return {"total_inward_le1000": tot, "peak_frag_len_bp": int(np.argmax(fh)) if tot > 0 else 0, "bins": bins, "frac_251_400_dinuc": (bins["251_400"] / tot) if tot > 0 else 0.0}


def stream_microc_run(
    srr: str, sp: str, idx_prefix: Path, anchors: Sequence[PromoterAnchor], guard: SplitGuard, *,
    bt2_preset: str = "--sensitive-local", min_mapq: int = 30, min_as_xs_gap: int = 10,
) -> dict[str, Any]:
    """Stream PE Micro-C extracting mono_120_170, core_142_152, and +/-73bp cut-shifted track."""
    cache_p, meta_p = SCRATCH_DIR / "cache" / f"microc_{sp}_{srr}.npz", SCRATCH_DIR / "cache" / f"microc_{sp}_{srr}.json"
    if cache_p.is_file() and meta_p.is_file():
        arrs, meta = np.load(cache_p), json.loads(meta_p.read_text(encoding="utf-8"))
        st = dict(meta["stats"])
        if "frag_len_summary" not in st:
            st["frag_len_summary"] = _frag_len_summary(arrs["frag_len_hist"])
        _log(f"    [Micro-C CACHE {sp} {srr}] in120_170={100*st['inward_120_170_fraction']:.2f}%")
        return {"stats": st, "mono": arrs["mono"], "core": arrs["core"], "cut73": arrs["cut73"], "frag_len_hist": arrs["frag_len_hist"]}
    urls = _resolve_ena_fastq_urls(srr)
    fq1, fq2 = SCRATCH_DIR / f"{srr}_1.fastq.gz", SCRATCH_DIR / f"{srr}_2.fastq.gz"
    by_c = _index_anchors_fast(anchors, sp, guard)
    chrom_to_id = {ch: i for i, ch in enumerate(sorted(by_c))}
    n_anc, w_len = len(anchors), 2 * HALF_WIN_HIST + 1
    mono_h, core_h, cut73_h = np.zeros((n_anc, w_len), dtype=np.float64), np.zeros((n_anc, w_len), dtype=np.float64), np.zeros((n_anc, w_len), dtype=np.float64)
    frag_hist, seen_prom = np.zeros(1001, dtype=np.int64), set()
    stats: dict[str, Any] = {"srr": srr, "bt2_preset": bt2_preset, "n_dev_ends_mapped": 0, "n_dev_r1_records": 0, "n_inward_120_170": 0, "n_inward_142_152": 0, "n_inward_other_le1000": 0, "n_outward_or_same_strand": 0, "n_long_range_chimeric": 0, "n_mate_unmapped": 0, "n_prom_mono_unique": 0, "n_prom_mono_pcr_dup": 0, "n_prom_cut73_hits": 0}
    t0 = time.time()
    try:
        _dl_file(urls[0], fq1, check_gzip=True); _dl_file(urls[1], fq2, check_gzip=True)
        bt2 = subprocess.Popen([BOWTIE2_BIN, "-p", str(THREADS), bt2_preset, "-X", "1000", "--no-unal", "--no-hd", "-x", str(idx_prefix), "-1", str(fq1), "-2", str(fq2)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=_env())
        if bt2.stdout is None:
            raise RuntimeError(f"bowtie2 failed for Micro-C {srr}")
        for raw_b in bt2.stdout:
            if len(ps := raw_b.decode("ascii", "ignore").rstrip("\n").split("\t")) < 11 or not guard.is_dev_chrom(sp, ps[2]):
                continue
            chrom, flag = ps[2], int(ps[1])
            if (flag & 0x904) or int(ps[4]) < min_mapq:
                continue
            as_s, xs_s, _ = parse_sam_optional_tags(ps[11:])
            if as_s is not None and xs_s is not None and (as_s - xs_s) < min_as_xs_gap:
                continue
            rlen, ls, ts = parse_cigar_stats(ps[5])
            pos0, seq, is_rev = int(ps[3]) - 1, ps[9], bool(flag & 0x10)
            if rlen <= 0 or (not is_rev and ls > 5) or (is_rev and ts > 5):
                continue
            n_adj = int((not is_rev and ls == 1 and seq.startswith("N")) or (is_rev and ts == 1 and seq.endswith("N")))
            stats["n_dev_ends_mapped"] += 1
            ent = by_c.get(chrom)
            if ent is not None:
                cut_5p = (pos0 - n_adj) if not is_rev else (pos0 + rlen - 1 + n_adj)
                dyad73 = (cut_5p + 73) if not is_rev else (cut_5p - 73)
                if dyad73 >= 0 and _near_any_anchor(by_c, chrom, dyad73, HALF_WIN_HIST + 2):
                    _accumulate_mid2x_into_hist(cut73_h, ent[1], ent[0], 2 * dyad73, 1.0, HALF_WIN_HIST, "floor")
                    stats["n_prom_cut73_hits"] += 1
            if not (flag & 0x40):
                continue
            stats["n_dev_r1_records"] += 1
            if flag & 0x8:
                stats["n_mate_unmapped"] += 1; continue
            tlen = int(ps[8])
            if ps[6] not in ("=", chrom) or abs(tlen) > 1000 or tlen == 0:
                stats["n_long_range_chimeric"] += 1; continue
            inward = (is_rev != bool(flag & 0x20)) and ((not is_rev and tlen > 0) or (is_rev and tlen < 0))
            if not inward or not (flag & 0x2):
                stats["n_outward_or_same_strand"] += 1; continue
            frag_len = abs(tlen) + n_adj
            if frag_len <= 1000:
                frag_hist[frag_len] += 1
            if 120 <= frag_len <= 170:
                stats["n_inward_120_170"] += 1
                if 142 <= frag_len <= 152:
                    stats["n_inward_142_152"] += 1
                start0 = (pos0 - n_adj) if not is_rev else (pos0 + rlen + n_adj - frag_len)
                end0 = start0 + frag_len
                if start0 >= 0 and ent is not None and _near_any_anchor(by_c, chrom, (start0 + end0 - 1) // 2, HALF_WIN_HIST + 2):
                    dkey = (chrom_to_id[chrom] << 48) | (start0 << 10) | frag_len
                    if dkey in seen_prom:
                        stats["n_prom_mono_pcr_dup"] += 1; continue
                    seen_prom.add(dkey); stats["n_prom_mono_unique"] += 1
                    _accumulate_mid2x_into_hist(mono_h, ent[1], ent[0], start0 + end0 - 1, 1.0, HALF_WIN_HIST, "split")
                    if 142 <= frag_len <= 152:
                        _accumulate_mid2x_into_hist(core_h, ent[1], ent[0], start0 + end0 - 1, 1.0, HALF_WIN_HIST, "split")
            else:
                stats["n_inward_other_le1000"] += 1
        bt2.stdout.close(); bt2.wait()
    finally:
        fq1.unlink(missing_ok=True); fq2.unlink(missing_ok=True)
    tot_p = stats["n_inward_120_170"] + stats["n_inward_other_le1000"] + stats["n_outward_or_same_strand"] + stats["n_long_range_chimeric"]
    stats["inward_120_170_fraction"] = stats["n_inward_120_170"] / tot_p if tot_p > 0 else 0.0
    stats["inward_142_152_fraction"] = stats["n_inward_142_152"] / tot_p if tot_p > 0 else 0.0
    stats["core_to_mono_ratio"] = stats["n_inward_142_152"] / stats["n_inward_120_170"] if stats["n_inward_120_170"] > 0 else 0.0
    stats["long_range_chimeric_fraction"] = stats["n_long_range_chimeric"] / tot_p if tot_p > 0 else 0.0
    stats["outward_or_same_strand_fraction"] = stats["n_outward_or_same_strand"] / tot_p if tot_p > 0 else 0.0
    stats["frag_len_summary"] = _frag_len_summary(frag_hist)
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_p, mono=mono_h.astype(np.float32), core=core_h.astype(np.float32), cut73=cut73_h.astype(np.float32), frag_len_hist=frag_hist)
    meta_p.write_text(json.dumps({"stats": stats}, indent=2), encoding="utf-8")
    _log(f"    [Micro-C {sp} {srr}] R1={stats['n_dev_r1_records']} in120_170={stats['n_inward_120_170']} ({100*stats['inward_120_170_fraction']:.2f}%) chim={100*stats['long_range_chimeric_fraction']:.1f}% prom_mono={stats['n_prom_mono_unique']} cut73={stats['n_prom_cut73_hits']} ({time.time() - t0:.1f}s)")
    return {"stats": stats, "mono": mono_h, "core": core_h, "cut73": cut73_h, "frag_len_hist": frag_hist}


def run_species_s1a(sp: str, guard: SplitGuard, *, bt2_preset: str = "--sensitive-local", skip_microc: bool = False) -> dict[str, Any]:
    """Run Gate 1 (PRO-seq vs CAGE) + Gate 2 (Micro-C 2-donor ceiling) on DEV chroms."""
    _log(f"=== STEP A ({sp}): staging CAGE/EPDnew, PRO-seq, and 2-donor Micro-C ===")
    cfg, idx = SPECIES_REFS[sp], ensure_bt2_index(sp)
    alias_to_nc, _ = load_assembly_report(cfg["report"])
    genes = parse_refseq_mammal_genes(cfg["gff"], species_key=sp, guard=guard)
    epd_bed = _dl_file(cfg["epd_url"], SCRATCH_DIR / f"{sp}_epdnew.bed")
    chain = load_ucsc_chain_dev(_dl_file(cfg["chain_url"], SCRATCH_DIR / f"{sp}_liftover.chain.gz", check_gzip=True), dst_species=sp, dst_alias_to_nc=alias_to_nc, guard=guard) if "chain_url" in cfg else None
    epd_ctss, epd_stats = load_epdnew_tss_dev(epd_bed, species_key=sp, alias_to_nc=alias_to_nc, guard=guard, chain=chain)
    _log(f"  [{sp}] DEV genes={len(genes)}, EPDnew={epd_stats}")

    tss_repsplit: dict[str, Any] = {}
    tss_shifts = np.array([], dtype=np.float64)
    doga_calls: list[TSSCall] = []
    if sp == "cfam" and "doga_cage_spleen" in RUN_PLAN["cfam"]:
        srrs = RUN_PLAN["cfam"]["doga_cage_spleen"]
        c1, st1 = stream_se_doga_cage_run(srrs[0], sp, idx, guard)
        c2, st2 = stream_se_doga_cage_run(srrs[1], sp, idx, guard)
        r1_calls, _ = call_mammal_tss_clusters(c1, genes=genes, species_key=sp, guard=guard, min_tags=5.0)
        rs = evaluate_frame_repsplit(r1_calls, c2); tss_shifts = rs["shifts_bp"]
        tss_repsplit["doga_spleen_r1_vs_r2"] = {k: v for k, v in rs.items() if k not in ("shifts_bp", "confirmed_gene_ids")}
        tss_repsplit["doga_run_stats"] = {srrs[0]: st1, srrs[1]: st2}
        doga_merged = merge_ctss_maps([c1, c2])
        doga_calls, _ = call_mammal_tss_clusters(doga_merged, genes=genes, species_key=sp, guard=guard, min_tags=10.0)
        epd_tmp, _ = call_mammal_tss_clusters(epd_ctss, genes=genes, species_key=sp, guard=guard, min_tags=1.0)
        rs_x = evaluate_frame_repsplit(epd_tmp, doga_merged)
        tss_repsplit["cf_epdnew_vs_doga_spleen"] = {k: v for k, v in rs_x.items() if k not in ("shifts_bp", "confirmed_gene_ids")}
        _log(f"  [cfam DoGA RepSplit] n_conf={rs['n_rep2_confirmed']} sigma_tss={rs['sigma_tss_bp']:.2f} bp")

    calls, gid_to_sym = call_mammal_tss_clusters(epd_ctss, genes=genes, species_key=sp, guard=guard, min_tags=1.0)
    anchors = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls]
    pro_runs = [stream_pe_proseq_run(d["srr"], sp, idx, anchors, guard) for d in RUN_PLAN[sp]["proseq_donors"]]
    tot_r2s, tot_r1s = sum(r["stats"]["sense_hits_r2s"] for r in pro_runs), sum(r["stats"]["sense_hits_r1s"] for r in pro_runs)
    orient_pfx = "r2s" if tot_r2s >= tot_r1s else "r1s"
    pause_sum = sum(r["pause_r2sense" if orient_pfx == "r2s" else "pause_r1sense"] for r in pro_runs)
    cd4_active = pause_sum >= 5.0

    gate1: dict[str, Any] = {
        "selected_orientation": "R2_sense_R1_antisense" if orient_pfx == "r2s" else "R1_sense_R2_antisense",
        "sense_hits_r2_sense": int(tot_r2s), "sense_hits_r1_sense": int(tot_r1s),
        "proseq_run_stats": {d["srr"]: r["stats"] for d, r in zip(RUN_PLAN[sp]["proseq_donors"], pro_runs)},
        "n_cd4_active_ge5_pause": int(np.sum(cd4_active)),
    }
    for sub in ("le60", "le80", "all"):
        m5p = merge_ctss_maps([r["ctss"][f"{orient_pfx}_{sub}"] for r in pro_runs])
        gate1[f"vs_epdnew_{sub}"] = evaluate_proseq_5p_vs_cage(calls, m5p, search_half_w=50, min_proseq_tags=5.0)
        if doga_calls:
            gate1[f"vs_doga_spleen_{sub}"] = evaluate_proseq_5p_vs_cage(doga_calls, m5p, search_half_w=50, min_proseq_tags=5.0)
    gate1["proseq_5p_pass_le60"] = bool(gate1["vs_epdnew_le60"]["proseq_5p_pass"])
    gate1["proseq_5p_pass_le80"] = bool(gate1["vs_epdnew_le80"]["proseq_5p_pass"])
    gate1["proseq_5p_pass"] = bool(gate1["proseq_5p_pass_le60"] or gate1["proseq_5p_pass_le80"])
    _log(f"  [{sp} Gate 1] orient={orient_pfx} active={int(np.sum(cd4_active))}/{len(anchors)} le60(med={gate1['vs_epdnew_le60']['median_signed_bias_bp']:.2f}, iqr={gate1['vs_epdnew_le60']['iqr_signed_bp']:.2f}, n={gate1['vs_epdnew_le60']['n_shared_promoters']}) le80(med={gate1['vs_epdnew_le80']['median_signed_bias_bp']:.2f}, iqr={gate1['vs_epdnew_le80']['iqr_signed_bp']:.2f}) -> pass={gate1['proseq_5p_pass']}")
    if skip_microc:
        return {"n_dev_genes": len(genes), "n_dev_epd_anchors": len(calls), "epd_stats": epd_stats, "tss_repsplit": tss_repsplit, "gate1_proseq": gate1}

    mc_donors = RUN_PLAN[sp]["microc_donors"]
    d1 = stream_microc_run(mc_donors[0]["srr"], sp, idx, anchors, guard, bt2_preset=bt2_preset)
    d2 = stream_microc_run(mc_donors[1]["srr"], sp, idx, anchors, guard, bt2_preset=bt2_preset)
    offs = np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32)
    sh_arg = tss_shifts if tss_shifts.size >= 2 else None
    ceilings: dict[str, Any] = {
        "microc_mono_all_epd": evaluate_stage1a_ceiling(offs, d1["mono"], d2["mono"], counts_core_half1=d1["core"], counts_core_half2=d2["core"], tss_rep_shifts_bp=sh_arg),
        "microc_cut73_all_epd": evaluate_stage1a_ceiling(offs, d1["cut73"], d2["cut73"], tss_rep_shifts_bp=sh_arg, assay_tier_cap=TIER3_CAP),
    }
    if int(np.sum(cd4_active)) >= 50:
        ceilings["microc_mono_cd4_active"] = evaluate_stage1a_ceiling(offs, d1["mono"][cd4_active], d2["mono"][cd4_active], counts_core_half1=d1["core"][cd4_active], counts_core_half2=d2["core"][cd4_active], tss_rep_shifts_bp=sh_arg)
        ceilings["microc_cut73_cd4_active"] = evaluate_stage1a_ceiling(offs, d1["cut73"][cd4_active], d2["cut73"][cd4_active], tss_rep_shifts_bp=sh_arg, assay_tier_cap=TIER3_CAP)

    fasta_dev = read_fasta_dev(cfg["fasta"], species_key=sp, split_guard=guard)
    seq_by_gid = {c.gene_id: c.promoter_seq for c in call_mammal_tss_clusters(epd_ctss, genes=genes, species_key=sp, guard=guard, fasta_seqs=fasta_dev, half_win=HALF_WIN_SEQ, min_tags=1.0)[0]}
    calls_fin = [TSSCall(c.gene_id, c.chrom, c.strand, c.tss_pos0, c.weighted_mean_pos0, c.total_tags, c.dominant_tags, c.iqr_bp, c.utr5_len_bp, c.cds_intervals_rel_bp, seq_by_gid.get(c.gene_id), True) for c in calls]
    del fasta_dev
    STAGED_DIR.mkdir(parents=True, exist_ok=True)
    npz_path = STAGED_DIR / f"{sp}_cd4_dev.npz"
    np.savez_compressed(npz_path, **pack_mammal_species_npz(calls_fin, gid_to_sym, offs, d1, d2, pause_sum, cd4_active, f"{sp}_epdnew"))
    _log(f"  [{sp}] saved {npz_path.name} ({len(calls_fin)} DEV promoters)")
    return {
        "n_dev_genes": len(genes), "n_dev_epd_anchors": len(calls_fin), "epd_stats": epd_stats, "tss_repsplit": tss_repsplit,
        "gate1_proseq": gate1, "microc_donor_stats": {mc_donors[0]["srr"]: d1["stats"], mc_donors[1]["srr"]: d2["stats"]},
        "ceilings": ceilings, "staged_npz": str(npz_path), "_calls": calls_fin, "_genes": genes, "_cd4_active": cd4_active,
        "_mono_sum": d1["mono"] + d2["mono"], "_core_sum": d1["core"] + d2["core"], "_cut73_sum": d1["cut73"] + d2["cut73"],
    }


def run_step_b_branch(mmul_res: Mapping[str, Any], cfam_res: Mapping[str, Any], guard: SplitGuard, *, bt2_preset: str = "--sensitive-local") -> dict[str, Any]:
    """Automatic pre-registered Step-B branching based on Gate 1 & Gate 2 outcomes."""
    pick = lambda res, pfx: res["ceilings"].get(f"{pfx}_cd4_active", res["ceilings"][f"{pfx}_all_epd"])
    mm_mono, cf_mono = pick(mmul_res, "microc_mono"), pick(cfam_res, "microc_mono")
    mm_c73, cf_c73 = pick(mmul_res, "microc_cut73"), pick(cfam_res, "microc_cut73")
    r_mono_min = min(mm_mono["mono_metrics"]["r_delta_tr"], cf_mono["mono_metrics"]["r_delta_tr"])
    r_c73_min = min(mm_c73["mono_metrics"]["r_delta_tr"], cf_c73["mono_metrics"]["r_delta_tr"])
    mono_tier2 = mm_mono["assigned_tier"] in ("TIER_1A", "TIER_1B", "TIER_2") and cf_mono["assigned_tier"] in ("TIER_1A", "TIER_1B", "TIER_2")
    any_pass = max(r_mono_min, r_c73_min) >= 0.15 and any(x["assigned_tier"] != "TIER_4_STOP_AT_CEILING" for x in (mm_mono, cf_mono, mm_c73, cf_c73))
    proseq_pass = bool(mmul_res["gate1_proseq"]["proseq_5p_pass"] and cfam_res["gate1_proseq"]["proseq_5p_pass"])

    if not any_pass:
        _log("  [STEP B] TIER_4_STOP_AT_CEILING on Micro-C -> stopping Micro-C downloads!")
        return {"branch": "KILL_TIER_4_STOP_AT_CEILING", "proseq_5p_pass_both": proseq_pass, "microc_mono_tier2_both": False, "min_r_delta_tr_mono": float(r_mono_min), "min_r_delta_tr_cut73": float(r_c73_min), "panu_staged": False, "frame_h_pairs": {}}

    branch = "BRANCH_1_PAIR_MET_01_AND_03" if (mono_tier2 and proseq_pass) else "BRANCH_2_CAGE_ANCHORED_PAIR_MET_03_ONLY"
    _log(f"  [STEP B] {branch} (mono_tier2={mono_tier2}, proseq_pass={proseq_pass}, r_mono_min={r_mono_min:.3f}, r_c73_min={r_c73_min:.3f})")
    pair_npz: dict[str, np.ndarray] = {}; pair_summaries: dict[str, Any] = {}
    mm_all, cf_all = mmul_res["_calls"], cfam_res["_calls"]
    mm_act = {c.gene_id: c for c, ok in zip(mm_all, mmul_res["_cd4_active"]) if ok}
    cf_act = {c.gene_id: c for c, ok in zip(cf_all, cfam_res["_cd4_active"]) if ok}
    if len(mm_act) < 200 or len(cf_act) < 200:
        mm_act, cf_act = {c.gene_id: c for c in mm_all}, {c.gene_id: c for c in cf_all}

    mm_fa = read_fasta_dev(SPECIES_REFS["mmul"]["fasta"], species_key="mmul", split_guard=guard)
    cf_fa = read_fasta_dev(SPECIES_REFS["cfam"]["fasta"], species_key="cfam", split_guard=guard)
    ogs_03 = match_mammal_1to1_orthologs(mmul_res["_genes"], cfam_res["_genes"], mm_fa, cf_fa, "mmul", "cfam", guard)
    mm_i2r, cf_i2r = {c.gene_id: i for i, c in enumerate(mm_all)}, {c.gene_id: i for i, c in enumerate(cf_all)}
    ds03 = build_mammal_frame_h_pairs(
        "PAIR_MET_03_MMUL_CFAM_CD4", "mmul", "cfam", ogs_03, mm_act, cf_act, mm_fa, cf_fa,
        {"mono": (mm_i2r, mmul_res["_mono_sum"]), "core": (mm_i2r, mmul_res["_core_sum"]), "cut73": (mm_i2r, mmul_res["_cut73_sum"])},
        {"mono": (cf_i2r, cfam_res["_mono_sum"]), "core": (cf_i2r, cfam_res["_core_sum"]), "cut73": (cf_i2r, cfam_res["_cut73_sum"])},
        guard, max_workers=THREADS,
    )
    del cf_fa
    pair_summaries["PAIR_MET_03_MMUL_CFAM_CD4"] = ds03["stats"]
    for fk, fv in ds03.items():
        if isinstance(fv, np.ndarray):
            pair_npz[f"PAIR_MET_03_MMUL_CFAM_CD4__{fk}"] = fv

    panu_summary: dict[str, Any] | None = None
    if branch == "BRANCH_1_PAIR_MET_01_AND_03":
        del mm_fa
        p_idx, p_genes = ensure_bt2_index("panu"), parse_refseq_mammal_genes(SPECIES_REFS["panu"]["gff"], species_key="panu", guard=guard)
        p_pro = [stream_pe_proseq_run(d["srr"], "panu", p_idx, [PromoterAnchor(g.gene_id, g.chrom, g.strand, g.tx_5p_positions0[0]) for g in p_genes], guard) for d in RUN_PLAN["panu"]["proseq_donors"]]
        p_pfx = "r2s" if sum(r["stats"]["sense_hits_r2s"] for r in p_pro) >= sum(r["stats"]["sense_hits_r1s"] for r in p_pro) else "r1s"
        p_ctss = merge_ctss_maps([r["ctss"][f"{p_pfx}_le80"] for r in p_pro])
        p_calls, p_sym = call_mammal_tss_clusters(p_ctss, genes=p_genes, species_key="panu", guard=guard, min_tags=5.0)
        p_anc, mc_p, offs = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in p_calls], RUN_PLAN["panu"]["microc_donors"], np.arange(-HALF_WIN_HIST, HALF_WIN_HIST + 1, dtype=np.int32)
        pd1, pd2 = stream_microc_run(mc_p[0]["srr"], "panu", p_idx, p_anc, guard, bt2_preset=bt2_preset), stream_microc_run(mc_p[1]["srr"], "panu", p_idx, p_anc, guard, bt2_preset=bt2_preset)
        p_fa = read_fasta_dev(SPECIES_REFS["panu"]["fasta"], species_key="panu", split_guard=guard)
        p_seq_map = {c.gene_id: c.promoter_seq for c in call_mammal_tss_clusters(p_ctss, genes=p_genes, species_key="panu", guard=guard, fasta_seqs=p_fa, half_win=HALF_WIN_SEQ, min_tags=5.0)[0]}
        p_fin = [TSSCall(c.gene_id, c.chrom, c.strand, c.tss_pos0, c.weighted_mean_pos0, c.total_tags, c.dominant_tags, c.iqr_bp, c.utr5_len_bp, c.cds_intervals_rel_bp, p_seq_map.get(c.gene_id), True) for c in p_calls]
        np.savez_compressed(STAGED_DIR / "panu_cd4_dev.npz", **pack_mammal_species_npz(p_fin, p_sym, offs, pd1, pd2, np.array([c.total_tags for c in p_fin], dtype=np.float32), np.ones(len(p_fin), dtype=bool), "panu_proseq_5p_le80"))
        mm_fa = read_fasta_dev(SPECIES_REFS["mmul"]["fasta"], species_key="mmul", split_guard=guard)
        p_i2r = {c.gene_id: i for i, c in enumerate(p_fin)}
        ds01 = build_mammal_frame_h_pairs(
            "PAIR_MET_01_MMUL_PANU_CD4", "mmul", "panu", match_mammal_1to1_orthologs(mmul_res["_genes"], p_genes, mm_fa, p_fa, "mmul", "panu", guard),
            mm_act, {c.gene_id: c for c in p_fin}, mm_fa, p_fa,
            {"mono": (mm_i2r, mmul_res["_mono_sum"]), "core": (mm_i2r, mmul_res["_core_sum"]), "cut73": (mm_i2r, mmul_res["_cut73_sum"])},
            {"mono": (p_i2r, pd1["mono"] + pd2["mono"]), "core": (p_i2r, pd1["core"] + pd2["core"]), "cut73": (p_i2r, pd1["cut73"] + pd2["cut73"])},
            guard, max_workers=THREADS,
        )
        pair_summaries["PAIR_MET_01_MMUL_PANU_CD4"] = ds01["stats"]
        for fk, fv in ds01.items():
            if isinstance(fv, np.ndarray):
                pair_npz[f"PAIR_MET_01_MMUL_PANU_CD4__{fk}"] = fv
        panu_summary = {"n_dev_genes": len(p_genes), "n_dev_proseq_tss": len(p_fin), "microc_donor_stats": {mc_p[0]["srr"]: pd1["stats"], mc_p[1]["srr"]: pd2["stats"]}, "ceilings": {"microc_mono": evaluate_stage1a_ceiling(offs, pd1["mono"], pd2["mono"], counts_core_half1=pd1["core"], counts_core_half2=pd2["core"]), "microc_cut73": evaluate_stage1a_ceiling(offs, pd1["cut73"], pd2["cut73"], assay_tier_cap=TIER3_CAP)}, "staged_npz": str(STAGED_DIR / "panu_cd4_dev.npz")}

    pairs_path = STAGED_DIR / "frame_h_mammal_pairs_dev.npz"
    if pair_npz:
        np.savez_compressed(pairs_path, **pair_npz)
    return {
        "branch": branch, "proseq_5p_pass_both": proseq_pass, "microc_mono_tier2_both": mono_tier2,
        "min_r_delta_tr_mono": float(r_mono_min), "min_r_delta_tr_cut73": float(r_c73_min),
        "panu_staged": panu_summary is not None, "panu_summary": panu_summary,
        "frame_h_pairs": pair_summaries, "frame_h_npz": str(pairs_path) if pair_npz else None,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS Stage-1A P3 Wave S1A-1 Mammalian CD4+ Gate")
    parser.add_argument("--bt2-preset", choices=("--fast-local", "--sensitive-local", "--sensitive", "--very-sensitive"), default="--fast-local")
    parser.add_argument("--only", choices=("all", "cfam_gate1", "cfam", "mmul_gate1", "mmul"), default="all")
    parser.add_argument("--keep-scratch", action="store_true")
    args = parser.parse_args(argv)
    t0 = time.time()
    lock_path = check_path_allowed(REPO_ROOT / "splits" / "T_TSS_STAGE1_SPLIT_LOCK.json")
    guard = SplitGuard(lock_path)
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True); STAGED_DIR.mkdir(parents=True, exist_ok=True)
    if args.only in ("cfam_gate1", "cfam", "mmul_gate1", "mmul"):
        sp = "cfam" if args.only.startswith("cfam") else "mmul"
        res = run_species_s1a(sp, guard, bt2_preset=args.bt2_preset, skip_microc=args.only.endswith("gate1"))
        _log(f"DONE --only {args.only} in {time.time() - t0:.1f}s")
        print(json.dumps({k: v for k, v in res.items() if not k.startswith("_")}, indent=2, sort_keys=True), flush=True)
        return 0
    cfam_res = run_species_s1a("cfam", guard, bt2_preset=args.bt2_preset)
    mmul_res = run_species_s1a("mmul", guard, bt2_preset=args.bt2_preset)
    step_b = run_step_b_branch(mmul_res, cfam_res, guard, bt2_preset=args.bt2_preset)
    payload: dict[str, Any] = {
        "blinded_stage1a_only": True, "vault_final_sealed": True, "zero_pos_lab_evaluation": True,
        "bt2_preset": args.bt2_preset, "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "run_plan": RUN_PLAN, "cfam": {k: v for k, v in cfam_res.items() if not k.startswith("_")},
        "mmul": {k: v for k, v in mmul_res.items() if not k.startswith("_")},
        "step_b_disposition": step_b, "elapsed_seconds": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if not args.keep_scratch and SCRATCH_DIR.is_dir():
        shutil.rmtree(SCRATCH_DIR, ignore_errors=True); SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"DONE in {payload['elapsed_seconds']}s -> {OUT_JSON} (branch={step_b['branch']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
