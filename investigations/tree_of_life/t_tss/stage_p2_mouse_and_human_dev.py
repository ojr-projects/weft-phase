"""EXP T-TSS Stage-1A blinded driver for Human hg38 DEV & Mouse mm10 DEV.

Sequential, memory-bounded (<5.5 GiB RAM, <=8 threads, <20 GB scratch) DEV-only
staging & blinded Stage-1A ceiling evaluation (zero pos_lab, zero AST asserts).
"""
from __future__ import annotations

import argparse, bisect, gzip, json, os, subprocess, sys, threading, time
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterator, Mapping, Sequence
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
from investigations.tree_of_life.t_tss.ceiling_and_gates import evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.map_adapter import PromoterAnchor, _accumulate_mid2x_into_hist, _index_anchors_by_chrom
from investigations.tree_of_life.t_tss.starts_adapter import (
    TSSCall, call_chromatin_free_tss_clusters, evaluate_frame_repsplit,
    parse_cigar_stats, parse_gff_protein_coding_genes, parse_sam_optional_tags,
)

BASE = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
STAGED, SCRATCH = BASE / "staged" / "mouse_human_dev", BASE / "scratch_mouse_human"
BT2_HG38, BT2_MM10 = BASE / "bt2_idx" / "hg38_dev" / "hg38", BASE / "bt2_idx" / "mm10_dev" / "mm10_nmasked"
OUT_JSON = REPO_ROOT / "results" / "t_tss" / "stage1a_ceiling_mouse_and_human_dev.json"
HG38_GTF = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
HG19_CHAIN = REPO_ROOT / "data" / "ref" / "hg19ToHg38.over.chain.gz"
HELA_SHIFTM1 = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
MM10_FA = BASE / "refs" / "mm10" / "GCF_000001635.26_GRCm38.p6_genomic.fna.gz"
MM10_GFF = BASE / "refs" / "mm10" / "GCF_000001635.26_GRCm38.p6_genomic.gff.gz"
MM10_REP = BASE / "refs" / "mm10" / "GCF_000001635.26_GRCm38.p6_assembly_report.txt"
MM9_CHEM_UNIQ = REPO_ROOT / "data" / "tracks" / "GSM2183909_unique.map_95pc.txt.gz"
MGP = "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs"
HALF_WIN, THREADS = 500, 8
TOOL_PATH = "/home/oliver/mamba/envs/depth/bin:/home/oliver/mamba/envs/analysis/bin"


def _env() -> dict[str, str]:
    e = os.environ.copy(); e["PATH"], e["OMP_NUM_THREADS"] = f"{TOOL_PATH}:{e.get('PATH', '')}", "1"; return e

def _dl(url: str, dest: Path, retries: int = 12) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for k in range(1, retries + 1):
        u = url.replace("https://ftp.sra.ebi.ac.uk", "http://ftp.sra.ebi.ac.uk") if (k % 2 == 0) else url
        r = subprocess.run(["curl", "-fSL", "--http1.1", "-C", "-", "--retry", "4", "--retry-delay", "3", "--connect-timeout", "30", "--speed-time", "45", "--speed-limit", "1000", "-o", str(tmp), u], env=_env(), capture_output=True, text=True)
        if r.returncode == 0 and tmp.is_file() and tmp.stat().st_size > 0:
            tmp.replace(dest); return dest
        if r.returncode == 33:
            tmp.unlink(missing_ok=True)
        if k == retries:
            raise RuntimeError(f"Download failed {url}: {r.stderr.strip()[-220:]}")
        time.sleep(min(15, 2 * k))
    return dest

def _bw_bin() -> Path:
    p = SCRATCH / "bigWigToBedGraph"
    if not p.is_file():
        _dl("https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigWigToBedGraph", p); p.chmod(0o755)
    return p


def _load_chain(path: Path, src_sp: str, dst_sp: str, guard: SplitGuard) -> dict[str, tuple[list[int], list[tuple[int, int, str, int, str, int]]]]:
    check_path_allowed(path)
    by_c: dict[str, list[tuple[int, int, str, int, str, int]]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        active, sc, tp, qp, qsz, tc, qc, qst = False, 0, 0, 0, 0, "", "", ""
        for raw in fh:
            if not (ln := raw.strip()) or ln.startswith("#"):
                continue
            if ln.startswith("chain "):
                p = ln.split(); tc, qc = p[2], p[7]
                active = guard.is_dev_chrom(src_sp, tc) and guard.is_dev_chrom(dst_sp, qc)
                if active:
                    sc, tp, qsz, qst, qp = int(p[1]), int(p[5]), int(p[8]), p[9], int(p[10])
            elif active:
                p = ln.split(); sz = int(p[0])
                if sz > 0:
                    by_c[tc].append((tp, tp + sz, qc, qp if qst == "+" else (qsz - qp - sz), qst, sc))
                tp, qp, active = (tp + sz + int(p[1]), qp + sz + int(p[2]), True) if len(p) == 3 else (0, 0, False)
    return {ch: ([b[0] for b in blks], blks) for ch, blks in ((c, sorted(v, key=lambda b: (b[0], -b[5]))) for c, v in by_c.items())}


def _lift(chain: Mapping[str, Any], chrom: str, pos0: int, strand: str = "+") -> tuple[str, int, str] | None:
    if (ent := chain.get(chrom)) is None:
        return None
    starts, blks = ent; hi, best = bisect.bisect_right(starts, pos0), None
    for i in range(max(0, hi - 32), hi):
        ts, te, qc, qs, qst, sc = blks[i]
        if ts <= pos0 < te and (best is None or sc > best[0]):
            off = pos0 - ts
            best = (sc, qc, (qs + off) if qst == "+" else (qs + te - ts - 1 - off), strand if qst == "+" else ("-" if strand == "+" else "+"))
    return None if best is None else (best[1], best[2], best[3])


def _mm10_maps(guard: SplitGuard) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    check_path_allowed(MM10_REP); u2n, e2n, n2u = {}, {}, {}
    with MM10_REP.open("r", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("#") and len(p := ln.rstrip("\n").split("\t")) >= 10 and p[1] == "assembled-molecule" and p[6].startswith("NC_"):
                u2n[p[9]], e2n[p[0]], n2u[p[6]] = p[6], p[6], p[9]
    if not any(guard.is_dev_chrom("mm10", nc) for nc in n2u):
        raise RuntimeError("No mm10 DEV chroms in assembly report")
    return u2n, e2n, n2u

def _save_calls(path: Path, calls: Sequence[TSSCall], meta: Mapping[str, Any]) -> None:
    path.write_text(json.dumps({"meta": dict(meta), "calls": [{"gene_id": c.gene_id, "chrom": c.chrom, "strand": c.strand, "tss_pos0": c.tss_pos0, "total_tags": c.total_tags, "iqr_bp": c.iqr_bp, "utr5_len_bp": c.utr5_len_bp} for c in calls]}, indent=2), encoding="utf-8")

def _load_calls(path: Path) -> tuple[list[PromoterAnchor], dict[str, Any], list[dict[str, Any]]]:
    d = json.loads(path.read_text(encoding="utf-8"))
    return [PromoterAnchor(r["gene_id"], r["chrom"], r["strand"], int(r["tss_pos0"])) for r in d["calls"]], d["meta"], d["calls"]
def _near_gene_ctss(ctss: Mapping[tuple[str, str], Mapping[int, float]], genes: Sequence[Any]) -> dict[tuple[str, str], dict[int, float]]:
    g_atg: dict[tuple[str, str], list[int]] = defaultdict(list)
    for g in genes:
        g_atg[(g.chrom, g.strand)].append(g.first_cds_base0)
    for k in g_atg:
        g_atg[k].sort()
    return {k: {p: w for p, w in pm.items() if bisect.bisect_left(atgs, p - 1150) < bisect.bisect_right(atgs, p + 1150)} for k, pm in ctss.items() if (atgs := g_atg.get(k))}
def _merge_ctss(*maps: Mapping[tuple[str, str], Mapping[int, float]]) -> dict[tuple[str, str], dict[int, float]]:
    out: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for mp in maps:
        for k, pm in mp.items():
            for pos, w in pm.items():
                out[k][pos] += w
    return {k: dict(v) for k, v in out.items()}
def _cigar_bases(p0: int, cig: str, seq: str, qual: str) -> dict[int, tuple[int, int]]:
    out, rp, qp, n = {}, p0, 0, 0
    for ch in cig:
        if ch.isdigit():
            n = n * 10 + int(ch)
        else:
            if ch in ("M", "=", "X"):
                for k in range(n):
                    if qp + k < len(seq):
                        out[rp + k] = (ord(seq[qp + k].upper()), ord(qual[qp + k]) - 33)
                rp, qp = rp + n, qp + n
            elif ch in ("I", "S"):
                qp += n
            elif ch in ("D", "N"):
                rp += n
            n = 0
    return out


def _stream_se(url: str, tag: str, idx: Path, sp: str, guard: SplitGuard, *, trim_ad: str | None = None, lead_g: bool = False) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, int]]:
    fq = _dl(url, SCRATCH / f"{tag}.fastq.gz")
    cts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    dg = {"n_raw": 0, "n_kept": 0, "n_lead_g": 0, "n_dev_mapped": 0}
    pr = subprocess.Popen(["bowtie2", "-p", str(THREADS), "-x", str(idx), "--sensitive", "--np", "1", "--n-ceil", "L,0,0.20", "-U", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=_env(), text=True, bufsize=1 << 20)
    if pr.stdin is None or pr.stdout is None:
        raise RuntimeError("bowtie2 SE pipe error")

    def _feed() -> None:
        try:
            with gzip.open(fq, "rt", encoding="ascii", errors="ignore") as fin:
                while (h := fin.readline()):
                    s, pl, q = fin.readline().rstrip("\n"), fin.readline(), fin.readline().rstrip("\n")
                    dg["n_raw"] += 1
                    if trim_ad and (ix := s.find(trim_ad)) >= 0:
                        s, q = s[:ix], q[:ix]
                    if lead_g:
                        if not s.startswith("G"):
                            continue
                        dg["n_lead_g"] += 1; s, q = s[1:], q[1:]
                    if len(s) >= 18:
                        dg["n_kept"] += 1; pr.stdin.write(f"{h}{s}\n{pl}{q}\n")
        finally:
            pr.stdin.close()

    th = threading.Thread(target=_feed, daemon=True); th.start()
    try:
        for ln in pr.stdout:
            if ln.startswith("@") or len(p := ln.rstrip("\n").split("\t")) < 11 or not guard.is_dev_chrom(sp, p[2]):
                continue
            fl = int(p[1])
            if (fl & 0x904) or int(p[4]) < 30:
                continue
            av, xv, _ = parse_sam_optional_tags(p[11:])
            if av is not None and xv is not None and (av - xv) < 10:
                continue
            rl, ls, ts = parse_cigar_stats(p[5]); rev = bool(fl & 0x10)
            if rl > 0 and ((not rev and ls <= 3) or (rev and ts <= 3)):
                fp = (int(p[3]) - 1) if not rev else (int(p[3]) - 1 + rl - 1)
                if fp >= 0 and not guard.is_excluded_locus(sp, p[2], fp):
                    cts[(p[2], "-" if rev else "+")][fp] += 1.0; dg["n_dev_mapped"] += 1
    finally:
        pr.stdout.close(); th.join(); rc = pr.wait(); fq.unlink(missing_ok=True)
        if rc != 0:
            raise RuntimeError(f"bowtie2 SE failed {tag}: {(pr.stderr.read() if pr.stderr else '')[:200]}")
    return {k: dict(v) for k, v in cts.items()}, dg


def _assign_allele(spos: np.ndarray, s1: np.ndarray, s2: np.ndarray, s0: int, e0: int, mt: tuple[Any, ...], rec: tuple[Any, ...]) -> int:
    i0, i1 = int(np.searchsorted(spos, s0)), int(np.searchsorted(spos, e0))
    if i0 >= i1:
        return 0
    rm = _cigar_bases(mt[2], mt[3], mt[4], mt[5]); rm.update(_cigar_bases(rec[2], rec[3], rec[4], rec[5]))
    c1 = c2 = 0
    for si in range(i0, i1):
        if (bq := rm.get(int(spos[si]))) is not None and bq[1] >= 20:
            c1 += int(bq[0] == int(s1[si])); c2 += int(bq[0] == int(s2[si]))
    return 1 if (c1 > 0 and c2 == 0) else (2 if (c2 > 0 and c1 == 0) else (-1 if (c1 > 0 and c2 > 0) else 0))


def _stream_pe(
    u1: str, u2: str, tag: str, idx: Path, sp: str, guard: SplitGuard,
    by_c: Mapping[str, list[tuple[int, int, str]]], ts_c: Mapping[str, list[int]], c_id: Mapping[str, int],
    h_mono: np.ndarray, h_core: np.ndarray, flens: np.ndarray, *,
    slook: Mapping[str, tuple[np.ndarray, np.ndarray, np.ndarray]] | None = None,
    alleles: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> dict[str, int]:
    f1, f2 = _dl(u1, SCRATCH / f"{tag}_1.fastq.gz"), _dl(u2, SCRATCH / f"{tag}_2.fastq.gz")
    seen, pend = set(), {}
    sd = {"n_dev_pairs": 0, "n_prom_mono": 0, "n_prom_core": 0, "n_a1": 0, "n_a2": 0, "n_conflict": 0, "rlen_sum": 0, "rlen_n": 0}
    pr = subprocess.Popen(["bowtie2", "-p", str(THREADS), "-x", str(idx), "--fast", "-X", "1000", "--no-mixed", "--no-discordant", "--np", "1", "--n-ceil", "L,0,0.20", "-1", str(f1), "-2", str(f2)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=_env(), text=True, bufsize=1 << 20)
    if pr.stdout is None:
        raise RuntimeError("bowtie2 PE pipe error")
    try:
        for ln in pr.stdout:
            if ln.startswith("@") or len(p := ln.rstrip("\n").split("\t")) < 11 or not guard.is_dev_chrom(sp, p[2]):
                continue
            fl = int(p[1])
            if (fl & 0x90C) or not (fl & 0x2) or int(p[4]) < 30:
                continue
            av, xv, _ = parse_sam_optional_tags(p[11:])
            if av is not None and xv is not None and (av - xv) < 10:
                continue
            if slook is None:
                if not (fl & 0x40):
                    continue
                tl, rev, p0 = int(p[8]), bool(fl & 0x10), int(p[3]) - 1; flen = abs(tl)
                if flen <= 0 or flen > 1000 or (not rev and tl <= 0) or (rev and tl >= 0):
                    continue
                s0, e0 = (p0, p0 + flen) if not rev else (p0 + (rl := parse_cigar_stats(p[5])[0]) - flen, p0 + rl)
                if rev and rl <= 0:
                    continue
                mt = rec = None
            else:
                rec = (p[2], fl, int(p[3]) - 1, p[5], p[9], p[10])
                if (mt := pend.pop(p[0], None)) is None:
                    if len(pend) > 50000:
                        pend.clear()
                    pend[p[0]] = rec; continue
                if mt[0] != rec[0] or bool(mt[1] & 0x10) == bool(rec[1] & 0x10):
                    continue
                l1, l2 = parse_cigar_stats(mt[3])[0], parse_cigar_stats(rec[3])[0]
                if l1 <= 0 or l2 <= 0:
                    continue
                s0, e0 = min(mt[2], rec[2]), max(mt[2] + l1, rec[2] + l2); flen = e0 - s0
                if sd["rlen_n"] < 50000:
                    sd["rlen_sum"], sd["rlen_n"] = sd["rlen_sum"] + len(rec[4]), sd["rlen_n"] + 1
            if s0 < 0 or flen <= 0 or flen > 1000:
                continue
            sd["n_dev_pairs"] += 1
            if flen <= 300:
                flens[flen] += 1
            in_m, in_c = (120 <= flen <= 170), (142 <= flen <= 152)
            if not (in_m or in_c) or p[2] not in by_c:
                continue
            m2x = s0 + e0 - 1; ap = m2x // 2
            if bisect.bisect_left(ts_c[p[2]], ap - HALF_WIN - 1) >= bisect.bisect_right(ts_c[p[2]], ap + HALF_WIN + 1):
                continue
            if (key := (c_id[p[2]] << 44) | (s0 << 10) | flen) in seen:
                continue
            seen.add(key)
            if in_m:
                sd["n_prom_mono"] += 1; _accumulate_mid2x_into_hist(h_mono, by_c[p[2]], ts_c[p[2]], m2x, 1.0, HALF_WIN, "split")
            if in_c:
                sd["n_prom_core"] += 1; _accumulate_mid2x_into_hist(h_core, by_c[p[2]], ts_c[p[2]], m2x, 1.0, HALF_WIN, "split")
            if slook and alleles and mt and rec and p[2] in slook:
                code = _assign_allele(*slook[p[2]], s0, e0, mt, rec)
                if code in (1, 2):
                    sd["n_a1" if code == 1 else "n_a2"] += 1
                    hm, hc = (alleles[0], alleles[1]) if code == 1 else (alleles[2], alleles[3])
                    if in_m:
                        _accumulate_mid2x_into_hist(hm, by_c[p[2]], ts_c[p[2]], m2x, 1.0, HALF_WIN, "split")
                    if in_c:
                        _accumulate_mid2x_into_hist(hc, by_c[p[2]], ts_c[p[2]], m2x, 1.0, HALF_WIN, "split")
                elif code == -1:
                    sd["n_conflict"] += 1
    finally:
        pr.stdout.close(); rc = pr.wait(); f1.unlink(missing_ok=True); f2.unlink(missing_ok=True)
        if rc != 0:
            raise RuntimeError(f"bowtie2 PE failed {tag}: {(pr.stderr.read() if pr.stderr else '')[:200]}")
    return sd


def step_hg38_tss(guard: SplitGuard) -> dict[str, Any]:
    t0 = time.time()
    genes = parse_gff_protein_coding_genes(HG38_GTF, species_key="hg38", split_guard=guard)
    r1, d1 = _stream_se("https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR991/006/SRR9916716/SRR9916716.fastq.gz", "SRR9916716_r1", BT2_HG38, "hg38", guard, trim_ad="AGATCGGAAGAGC")
    r2, d2 = _stream_se("https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR991/008/SRR9916718/SRR9916718.fastq.gz", "SRR9916718_r2", BT2_HG38, "hg38", guard, trim_ad="AGATCGGAAGAGC")
    rs_cs = evaluate_frame_repsplit(call_chromatin_free_tss_clusters(_near_gene_ctss(r1, genes), genes=genes, min_tags=5.0), r2, min_rep2_tags=3.0)
    merged = call_chromatin_free_tss_clusters(_near_gene_ctss(_merge_ctss(r1, r2), genes), genes=genes, min_tags=8.0)

    bw, chain = _bw_bin(), _load_chain(HG19_CHAIN, "hg38", "hg38", guard)
    gro: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    dev_ch = sorted(c for c in guard.get_species_record("hg38")["dev_chroms"] if c.startswith("chr"))
    for st, suf in (("+", "plus"), ("-", "minus")):
        bf = _dl(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1480nnn/GSM1480321/suppl/GSM1480321_K562_GROcap_wTAP_{suf}.bigWig", SCRATCH / f"gro_{suf}.bw")
        for ch in dev_ch:
            for ln in subprocess.run([str(bw), f"-chrom={ch}", str(bf), "stdout"], capture_output=True, text=True).stdout.splitlines():
                if len(p := ln.split("\t")) >= 4 and guard.is_dev_chrom("hg38", p[0]) and (val := abs(float(p[3]))) > 0.0:
                    for pos0 in range(int(p[1]), int(p[2])):
                        if (lf := _lift(chain, p[0], pos0, st)) and guard.is_dev_chrom("hg38", lf[0]):
                            gro[(lf[0], lf[2])][lf[1]] += val
        bf.unlink(missing_ok=True)
    rs_gro = evaluate_frame_repsplit(merged, gro, min_rep2_tags=3.0)
    epd_f = _dl("https://epd.expasy.org/ftp/epdnew/H_sapiens/current/Hs_EPDnew.bed", SCRATCH / "Hs_EPDnew.bed")
    epd_ct: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for ln in epd_f.read_text(encoding="utf-8").splitlines():
        if len(p := ln.split()) >= 8 and guard.is_dev_chrom("hg38", p[0]) and p[5] in ("+", "-") and not guard.is_excluded_locus("hg38", p[0], pos0 := (int(p[6]) if p[5] == "+" else (int(p[7]) - 1))):
            epd_ct[(p[0], p[5])][pos0] += 1.0
    rs_epd, epd_calls = evaluate_frame_repsplit(merged, epd_ct, min_rep2_tags=1.0), call_chromatin_free_tss_clusters(epd_ct, genes=genes, min_tags=1.0)
    epd_f.unlink(missing_ok=True)
    meta = {"n_dev_genes": len(genes), "n_k562_csrna_calls": len(merged), "n_epdnew_dev_calls": len(epd_calls), "csrna_r1_diag": d1, "csrna_r2_diag": d2, "repsplit_csrna_r1_vs_r2": {k: v for k, v in rs_cs.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "repsplit_csrna_vs_grocap": {k: v for k, v in rs_gro.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "repsplit_csrna_vs_epdnew": {k: v for k, v in rs_epd.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "tss_rep_shifts_bp": [float(x) for x in rs_cs["shifts_bp"].tolist()], "elapsed_s": round(time.time() - t0, 1)}
    _save_calls(STAGED / "hg38_k562_tss_dev.json", merged, meta); _save_calls(STAGED / "hg38_epdnew_tss_dev.json", epd_calls, {"n_calls": len(epd_calls)})
    print(f"[hg38_tss] {meta['elapsed_s']}s K562={len(merged)} sigma_tss={rs_cs['sigma_tss_bp']:.2f}bp gro={rs_gro['confirmation_rate']:.3f}", flush=True)
    return meta


def _naked_bias(offs: np.ndarray, ch_mat: np.ndarray, nk_mat: np.ndarray) -> dict[str, float]:
    w = (offs >= 20) & (offs <= 160); ca, na = np.sum(ch_mat[:, w], axis=0), np.sum(nk_mat[:, w], axis=0); bs = np.exp(2j * np.pi * offs[w].astype(np.float64) / 10.3)
    ac, an = float(np.abs(np.sum((ca / max(float(np.sum(ca)), 1.0)) * bs))), float(np.abs(np.sum((na / max(float(np.sum(na)), 1.0)) * bs)))
    return {"chrom_10p3_amp": ac, "naked_10p3_amp": an, "naked_dna_bias_fraction": float(min(1.0, an / ac)) if ac > 1e-12 else 1.0, "agg_profile_corr": float(np.corrcoef(ca, na)[0, 1]) if (np.std(ca) > 0 and np.std(na) > 0) else 0.0, "n_naked_window_frags": float(np.sum(na))}


def step_hg38_benz(guard: SplitGuard) -> dict[str, Any]:
    t0 = time.time()
    anc, tmeta, rows = _load_calls(STAGED / "hg38_k562_tss_dev.json")
    by_c, kept = _index_anchors_by_chrom(anc, species_key="hg38", split_guard=guard)
    ts_c, c_id, offs = {c: [t[0] for t in l] for c, l in by_c.items()}, {c: i for i, c in enumerate(sorted(by_c))}, np.arange(-HALF_WIN, HALF_WIN + 1, dtype=np.int32)
    mats = {k: np.zeros((len(kept), offs.size), dtype=np.float64) for k in ("m1", "c1", "m2", "c2", "mn", "cn")}
    fls = {k: np.zeros(301, dtype=np.int64) for k in ("h1", "h2", "nk")}
    runs = (("h1", "m1", "c1", "SRR28879507", "SRR288/007"), ("h2", "m2", "c2", "SRR28879505", "SRR288/005"), ("nk", "mn", "cn", "SRR39391852", "SRR393/052"))
    rstat = {fk: _stream_pe(f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{sub}/{srr}/{srr}_1.fastq.gz", f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{sub}/{srr}/{srr}_2.fastq.gz", srr, BT2_HG38, "hg38", guard, by_c, ts_c, c_id, mats[mk], mats[ck], fls[fk]) for fk, mk, ck, srr, sub in runs}
    bc, bm = _naked_bias(offs, mats["c1"] + mats["c2"], mats["cn"]), _naked_bias(offs, mats["m1"] + mats["m2"], mats["mn"])
    np.savez_compressed(STAGED / "hg38_k562_benzonase_dev.npz", offsets_bp=offs, core_half1=mats["c1"].astype(np.float32), core_half2=mats["c2"].astype(np.float32), mono_half1=mats["m1"].astype(np.float32), mono_half2=mats["m2"].astype(np.float32), naked_core=mats["cn"].astype(np.float32), naked_mono=mats["mn"].astype(np.float32), frag_lens_half1=fls["h1"], frag_lens_half2=fls["h2"], frag_lens_naked=fls["nk"], tss_rep_shifts_bp=np.asarray(tmeta["tss_rep_shifts_bp"], dtype=np.float64), gene_id=np.asarray([r["gene_id"] for r in rows]), chrom=np.asarray([r["chrom"] for r in rows]), strand=np.asarray([r["strand"] for r in rows]), tss_pos0=np.asarray([int(r["tss_pos0"]) for r in rows], dtype=np.int64))
    meta = {"runs": rstat, "naked_bias_core": bc, "naked_bias_mono": bm, "elapsed_s": round(time.time() - t0, 1)}; (STAGED / "hg38_k562_benzonase_dev_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[hg38_benz] {meta['elapsed_s']}s mono1={rstat['h1']['n_prom_mono']:,} mono2={rstat['h2']['n_prom_mono']:,} bias_core={bc['naked_dna_bias_fraction']:.4f}", flush=True); return meta


def step_hg38_hela(guard: SplitGuard) -> dict[str, Any]:
    t0, bw = time.time(), _bw_bin()
    k_anc, k_meta, k_rows = _load_calls(STAGED / "hg38_k562_tss_dev.json")
    e_anc, _, e_rows = _load_calls(STAGED / "hg38_epdnew_tss_dev.json")
    bk, be = _index_anchors_by_chrom(k_anc, species_key="hg38", split_guard=guard)[0], _index_anchors_by_chrom(e_anc, species_key="hg38", split_guard=guard)[0]
    tk, te, offs = {c: [t[0] for t in l] for c, l in bk.items()}, {c: [t[0] for t in l] for c, l in be.items()}, np.arange(-HALF_WIN, HALF_WIN + 1, dtype=np.int32)
    dev_ch = sorted(c for c in guard.get_species_record("hg38")["dev_chroms"] if c.startswith("chr"))
    check_path_allowed(HELA_SHIFTM1)
    with gzip.open(HELA_SHIFTM1, "rt", encoding="utf-8") as fh:
        loc1 = {int(p[1]) for ln in fh if len(p := ln.split("\t")) >= 2 and p[0] == "chr1" and guard.is_dev_chrom("hg38", p[0])}
    rk, re_l, parity = [], [], {}
    for idx, (gsm, fn) in enumerate((("GSM8968767", "GSM8968767_Hela-NS-chem-1_umap.bw"), ("GSM8968768", "GSM8968768_Hela-NS-chem-2_umap.bw")), 1):
        bf = _dl(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/{gsm}/suppl/{fn}", SCRATCH / fn)
        bare = bool(subprocess.run([str(bw), "-chrom=1", "-start=0", "-end=5000000", str(bf), "stdout"], capture_output=True, text=True).stdout.strip())
        hits = {0: 0, -1: 0, 1: 0}
        for ln in subprocess.run([str(bw), f"-chrom={'1' if bare else 'chr1'}", "-start=0", "-end=30000000", str(bf), "stdout"], capture_output=True, text=True).stdout.splitlines()[:30000]:
            if len(p := ln.split("\t")) >= 4 and float(p[3]) > 0:
                for sh in (0, -1, 1):
                    hits[sh] += int((int(p[1]) + sh) in loc1)
        sh_bp = max(hits, key=lambda s: hits[s]) if max(hits.values()) > 0 else -1
        parity[f"rep{idx}"] = {"use_bare": bare, "chr1_hits": {str(k): v for k, v in hits.items()}, "applied_shift_bp": sh_bp}
        hk, he = np.zeros((len(k_anc), offs.size), dtype=np.float64), np.zeros((len(e_anc), offs.size), dtype=np.float64)
        for ch in dev_ch:
            for ln in subprocess.run([str(bw), f"-chrom={ch.replace('chr', '') if bare else ch}", str(bf), "stdout"], capture_output=True, text=True).stdout.splitlines():
                if len(p := ln.split("\t")) >= 4 and guard.is_dev_chrom("hg38", can := (p[0] if p[0].startswith("chr") else f"chr{p[0]}")) and (w := float(p[3])) > 0.0:
                    for pos0 in range(int(p[1]), int(p[2])):
                        if can in bk:
                            _accumulate_mid2x_into_hist(hk, bk[can], tk[can], 2 * (pos0 + sh_bp), w, HALF_WIN, "floor")
                        if can in be:
                            _accumulate_mid2x_into_hist(he, be[can], te[can], 2 * (pos0 + sh_bp), w, HALF_WIN, "floor")
        bf.unlink(missing_ok=True); rk.append(hk); re_l.append(he)
    np.savez_compressed(STAGED / "hg38_hela_chem_dev.npz", offsets_bp=offs, k562_anchor_half1=rk[0].astype(np.float32), k562_anchor_half2=rk[1].astype(np.float32), epd_anchor_half1=re_l[0].astype(np.float32), epd_anchor_half2=re_l[1].astype(np.float32), tss_rep_shifts_bp=np.asarray(k_meta["tss_rep_shifts_bp"], dtype=np.float64), k562_gene_id=np.asarray([r["gene_id"] for r in k_rows]), epd_gene_id=np.asarray([r["gene_id"] for r in e_rows]))
    meta = {"shift_parity": parity, "elapsed_s": round(time.time() - t0, 1)}; (STAGED / "hg38_hela_chem_dev_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[hg38_hela] {meta['elapsed_s']}s parity={parity}", flush=True); return meta


def step_mm10_idx(guard: SplitGuard) -> dict[str, Any]:
    t0, (_, e2n, n2u) = time.time(), _mm10_maps(guard)
    dev_ens = sorted([e for e, nc in e2n.items() if guard.is_dev_chrom("mm10", nc)], key=int)
    snp_npz = STAGED / "mm10_dev_129_vs_cast_snps.npz"
    if not snp_npz.is_file():
        v129 = _dl(f"{MGP}/129S1_SvImJ.mgp.v5.snps.dbSNP142.vcf.gz", SCRATCH / "129.snps.vcf.gz")
        _dl(f"{MGP}/129S1_SvImJ.mgp.v5.snps.dbSNP142.vcf.gz.tbi", SCRATCH / "129.snps.vcf.gz.tbi")
        vcst = _dl(f"{MGP}/CAST_EiJ.mgp.v5.snps.dbSNP142.vcf.gz", SCRATCH / "cast.snps.vcf.gz")
        _dl(f"{MGP}/CAST_EiJ.mgp.v5.snps.dbSNP142.vcf.gz.tbi", SCRATCH / "cast.snps.vcf.gz.tbi")
        arrs, n_tot = {}, 0
        for ech in dev_ens:
            if not guard.is_dev_chrom("mm10", nc := e2n[ech]):
                continue
            maps = []
            for vp in (v129, vcst):
                mp: dict[int, tuple[str, str]] = {}
                pr = subprocess.Popen(["tabix", str(vp), ech], env=_env(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
                if pr.stdout is None:
                    raise RuntimeError("tabix failed")
                for ln in pr.stdout:
                    if len(p := ln.split("\t", 10)) >= 10 and p[6] == "PASS" and len(p[3]) == 1 and len(p[4]) == 1 and p[3] in "ACGT" and p[4] in "ACGT" and p[9].startswith("1/1"):
                        mp[int(p[1]) - 1] = (p[3], p[4])
                pr.stdout.close()
                if pr.wait() != 0:
                    raise RuntimeError(f"tabix failed {vp} chr{ech}")
                maps.append(mp)
            s129, scst = maps; pl, a1, a2 = [], [], []
            for p0 in sorted(set(s129) | set(scst)):
                v1, v2 = s129.get(p0), scst.get(p0)
                if v1 and v2 and v1[1] == v2[1]:
                    continue
                b1, b2 = (v1[1], v2[1]) if (v1 and v2) else ((v1[1], v1[0]) if v1 else (v2[0], v2[1]))
                pl.append(p0); a1.append(ord(b1)); a2.append(ord(b2))
            arrs[f"{nc}_pos0"], arrs[f"{nc}_a129"], arrs[f"{nc}_acast"] = np.asarray(pl, dtype=np.int32), np.asarray(a1, dtype=np.uint8), np.asarray(a2, dtype=np.uint8)
            n_tot += len(pl); print(f"[mm10_idx] {nc} (chr{ech}): {len(pl):,} SNPs", flush=True)
        for fp in (v129, vcst, SCRATCH / "129.snps.vcf.gz.tbi", SCRATCH / "cast.snps.vcf.gz.tbi"):
            fp.unlink(missing_ok=True)
        np.savez_compressed(snp_npz, **arrs)
    else:
        z = np.load(snp_npz); n_tot = sum(int(z[k].size) for k in z.files if k.endswith("_pos0"))
    if not (Path(f"{BT2_MM10}.1.bt2").is_file() and Path(f"{BT2_MM10}.rev.2.bt2").is_file()):
        z, prim, tmp_fa, cur, buf = np.load(snp_npz), set(n2u), SCRATCH / "mm10_primary_nmasked.fa", None, []

        def _flush(nc: str, chunks: list[str], fout: Any) -> None:
            seq = bytearray("".join(chunks).encode("ascii"))
            if guard.is_dev_chrom("mm10", nc) and f"{nc}_pos0" in z.files:
                for p0 in z[f"{nc}_pos0"]:
                    if 0 <= int(p0) < len(seq):
                        seq[int(p0)] = ord("N")
            s = seq.decode("ascii"); fout.write(f">{nc}\n"); fout.writelines(s[i : i + 80] + "\n" for i in range(0, len(s), 80))

        with gzip.open(MM10_FA, "rt", encoding="ascii") as fin, tmp_fa.open("w", encoding="ascii") as fout:
            for ln in fin:
                if ln.startswith(">"):
                    if cur is not None:
                        _flush(cur, buf, fout)
                    cur, buf = (h if (h := ln[1:].split()[0]) in prim else None), []
                elif cur is not None:
                    buf.append(ln.strip())
            if cur is not None:
                _flush(cur, buf, fout)
        BT2_MM10.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["bowtie2-build", "--threads", str(THREADS), "--bmax", "220000000", "--dcv", "1024", str(tmp_fa), str(BT2_MM10)], env=_env(), check=True)
        tmp_fa.unlink(missing_ok=True)
    meta = {"n_dev_129_vs_cast_snps": int(n_tot), "elapsed_s": round(time.time() - t0, 1)}; print(f"[mm10_idx] {meta['elapsed_s']}s total_dev_snps={n_tot:,}", flush=True); return meta


def _lift_mm9(lines: Iterator[str], has_w: bool, chain: Mapping[str, Any], mm9_m: Mapping[str, tuple[list[int], list[int]]], u2n: Mapping[str, str], guard: SplitGuard, by_c: Mapping[str, Any], ts_c: Mapping[str, Any], h1: np.ndarray, h2: np.ndarray | None, rng: np.random.Generator | None) -> int:
    cnt = 0
    for ln in lines:
        if len(p := ln.split()) < (3 if has_w else 2):
            continue
        mc = p[0] if p[0].startswith("chr") else f"chr{p[0]}"
        if not guard.is_dev_chrom("mm9", mc) or mc not in mm9_m:
            continue
        p0, (st_l, en_l) = int(p[1]) - 1, mm9_m[mc]
        if (ix := bisect.bisect_right(st_l, p0) - 1) < 0 or p0 >= en_l[ix]:
            continue
        w = float(p[2]) if has_w else 1.0
        if w > 0.0 and (lf := _lift(chain, mc, p0, "+")) and (nc := u2n.get(lf[0])) and guard.is_dev_chrom("mm10", nc) and nc in by_c:
            cnt += 1
            _accumulate_mid2x_into_hist(h1 if (h2 is None or rng is None or rng.integers(0, 2) == 0) else h2, by_c[nc], ts_c[nc], 2 * lf[1], w, HALF_WIN, "floor")
    return cnt


def step_mm10_tss(guard: SplitGuard) -> dict[str, Any]:
    t0, (u2n, _, n2u) = time.time(), _mm10_maps(guard)
    genes = parse_gff_protein_coding_genes(MM10_GFF, species_key="mm10", split_guard=guard)
    reps, rdg = [], {}
    for srr, sub in (("SRR40703079", "079"), ("SRR40703078", "078"), ("SRR40703077", "077")):
        ct, dg = _stream_se(f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR407/{sub}/{srr}/{srr}_1.fastq.gz", f"{srr}_r1", BT2_MM10, "mm10", guard, lead_g=True)
        reps.append(ct); rdg[srr] = dg
    r1_c = call_chromatin_free_tss_clusters(_near_gene_ctss(reps[0], genes), genes=genes, min_tags=5.0)
    rs12, rs13 = evaluate_frame_repsplit(r1_c, reps[1], min_rep2_tags=3.0), evaluate_frame_repsplit(r1_c, reps[2], min_rep2_tags=3.0)
    merged = call_chromatin_free_tss_clusters(_near_gene_ctss(_merge_ctss(*reps), genes), genes=genes, min_tags=10.0)
    anc = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in merged]
    ch_f = _dl("https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz", SCRATCH / "mm9ToMm10.over.chain.gz")
    chain, inv_c = _load_chain(ch_f, "mm9", "mm10", guard), defaultdict(list)
    for tc, (_, blks) in chain.items():
        for ts, te, qc, qs, qst, sc in blks:
            inv_c[qc].append((qs, qs + (te - ts), tc, ts, qst, sc))
    inv_idx = {qc: ([b[0] for b in bl], bl) for qc, bl in ((k, sorted(v, key=lambda x: (x[0], -x[5]))) for k, v in inv_c.items())}
    mm9_win: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for a in anc:
        if (lf := _lift(inv_idx, n2u[a.chrom], a.tss_pos0, "+")):
            mm9_win[lf[0]].append((max(0, lf[1] - 700), lf[1] + 700))
    mm9_m = {}
    for ch, ivs in mm9_win.items():
        mg: list[tuple[int, int]] = []
        for s0, e0 in sorted(ivs):
            if mg and s0 <= mg[-1][1]:
                mg[-1] = (mg[-1][0], max(mg[-1][1], e0))
            else:
                mg.append((s0, e0))
        mm9_m[ch] = ([x[0] for x in mg], [x[1] for x in mg])
    by_c, offs = _index_anchors_by_chrom(anc, species_key="mm10", split_guard=guard)[0], np.arange(-HALF_WIN, HALF_WIN + 1, dtype=np.int32)
    ts_c, rng = {c: [t[0] for t in l] for c, l in by_c.items()}, np.random.default_rng(82127)
    check_path_allowed(MM9_CHEM_UNIQ)
    ch1, ch2 = np.zeros((len(anc), offs.size), dtype=np.float64), np.zeros((len(anc), offs.size), dtype=np.float64)
    with gzip.open(MM9_CHEM_UNIQ, "rt", encoding="utf-8") as fh:
        n_ch = _lift_mm9(fh, False, chain, mm9_m, u2n, guard, by_c, ts_c, ch1, ch2, rng)
    mn_reps, mn_cnts = [], []
    for url in ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183910/suppl/GSM2183910_MNase-H4_centerScore.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183911/suppl/GSM2183911_MNase-WT_centerScore.txt.gz"):
        hm = np.zeros((len(anc), offs.size), dtype=np.float64)
        cp = subprocess.Popen(["curl", "-fSL", "--retry", "4", url], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=_env())
        zp = subprocess.Popen(["gzip", "-dc"], stdin=cp.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
        if cp.stdout:
            cp.stdout.close()
        if zp.stdout is None:
            raise RuntimeError("gzip stream error")
        mn_cnts.append(_lift_mm9(zp.stdout, True, chain, mm9_m, u2n, guard, by_c, ts_c, hm, None, None))
        zp.stdout.close(); zp.wait(); cp.wait(); mn_reps.append(hm)
    ch_f.unlink(missing_ok=True)
    np.savez_compressed(STAGED / "mm10_e14_calib_dev.npz", offsets_bp=offs, chem_half1=ch1.astype(np.float32), chem_half2=ch2.astype(np.float32), mnase_half1=mn_reps[0].astype(np.float32), mnase_half2=mn_reps[1].astype(np.float32), tss_rep_shifts_bp=np.asarray(rs12["shifts_bp"], dtype=np.float64), gene_id=np.asarray([c.gene_id for c in merged]), chrom=np.asarray([c.chrom for c in merged]), strand=np.asarray([c.strand for c in merged]), tss_pos0=np.asarray([c.tss_pos0 for c in merged], dtype=np.int64))
    meta = {"n_dev_genes": len(genes), "n_e14_netcage_calls": len(merged), "rep_diags": rdg, "repsplit_r1_vs_r2": {k: v for k, v in rs12.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "repsplit_r1_vs_r3": {k: v for k, v in rs13.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "tss_rep_shifts_bp": [float(x) for x in rs12["shifts_bp"].tolist()], "gse82127_chem_prom_dyads": n_ch, "gse82127_mnase_prom_scores": mn_cnts, "gse82127_chem_note": "SINGLE_LIB_THINNED_UNIQUE_MAP", "gse82127_mnase_note": "TWO_INDEP_LIBS_H4_VS_WT", "elapsed_s": round(time.time() - t0, 1)}
    _save_calls(STAGED / "mm10_e14_tss_dev.json", merged, meta); print(f"[mm10_tss] {meta['elapsed_s']}s E14={len(merged)} sigma_tss={rs12['sigma_tss_bp']:.2f}bp chem={n_ch:,} mnase={mn_cnts}", flush=True); return meta


def _o_allelic(snp_rels: Sequence[Sequence[int]], offs: np.ndarray, probs: Mapping[int, float], rlen: int) -> np.ndarray:
    mat, lens = np.zeros((len(snp_rels), offs.size), dtype=np.float32), [(l, p) for l, p in probs.items() if p > 0.0]
    for i, sl in enumerate(snp_rels):
        if sl and lens:
            sa, acc = np.asarray(sl, dtype=np.int32), np.zeros(offs.size, dtype=np.float64)
            for ell, pr in lens:
                hl = ell // 2
                st, en = offs - hl, offs + (ell - hl)
                acc += pr * np.any(((sa[:, None] >= st[None, :]) & (sa[:, None] < (st + rlen)[None, :])) | ((sa[:, None] >= (en - rlen)[None, :]) & (sa[:, None] < en[None, :])), axis=0)
            mat[i] = acc.astype(np.float32)
    return mat


def step_mm10_f1(guard: SplitGuard) -> dict[str, Any]:
    t0, (u2n, e2n, _) = time.time(), _mm10_maps(guard)
    n2e = {nc: e for e, nc in e2n.items()}
    anc_all, tmeta, rows_all = _load_calls(STAGED / "mm10_e14_tss_dev.json")
    sz, bed = np.load(STAGED / "mm10_dev_129_vs_cast_snps.npz"), SCRATCH / "mm10_dev_proms.bed"
    bed.write_text("".join(f"{n2e[a.chrom]}\t{max(0, a.tss_pos0 - 600)}\t{a.tss_pos0 + 601}\n" for a in anc_all if guard.is_dev_chrom("mm10", a.chrom)), encoding="utf-8")
    indels: dict[str, list[int]] = defaultdict(list)
    for nm, url in (("129.ind.vcf.gz", f"{MGP}/129S1_SvImJ.mgp.v5.indels.dbSNP142.normed.vcf.gz"), ("cast.ind.vcf.gz", f"{MGP}/CAST_EiJ.mgp.v5.indels.dbSNP142.normed.vcf.gz")):
        vf = _dl(url, SCRATCH / nm); tf = _dl(f"{url}.tbi", SCRATCH / f"{nm}.tbi")
        pr = subprocess.Popen(["tabix", "-R", str(bed), str(vf)], env=_env(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if pr.stdout:
            for ln in pr.stdout:
                if len(p := ln.split("\t", 10)) >= 10 and p[6] == "PASS" and p[9].startswith("1/1") and (nc := e2n.get(p[0])) and guard.is_dev_chrom("mm10", nc):
                    indels[nc].append(int(p[1]) - 1)
            pr.stdout.close()
        pr.wait(); vf.unlink(missing_ok=True); tf.unlink(missing_ok=True)
    bed.unlink(missing_ok=True)
    for tbi in SCRATCH.glob("*.tbi"):
        tbi.unlink(missing_ok=True)
    for nc in indels:
        indels[nc].sort()
    slook = {nc: (sz[f"{nc}_pos0"], sz[f"{nc}_a129"], sz[f"{nc}_acast"]) for nc in {a.chrom for a in anc_all} if f"{nc}_pos0" in sz.files}
    zcs_anc, zcs_rows, zcs_rels, rej = [], [], [], {"core_snp": 0, "core_indel": 0, "no_body_snp": 0}
    for a, r in zip(anc_all, rows_all):
        if a.chrom not in slook:
            continue
        pa = slook[a.chrom][0]
        rels = [int(p0 - a.tss_pos0) if a.strand == "+" else int(a.tss_pos0 - p0) for p0 in pa[int(np.searchsorted(pa, a.tss_pos0 - HALF_WIN)) : int(np.searchsorted(pa, a.tss_pos0 + HALF_WIN + 1))]]
        if any(-50 <= x <= 15 for x in rels):
            rej["core_snp"] += 1; continue
        ia = indels.get(a.chrom, ())
        if ia and any(-50 <= ((p0 - a.tss_pos0) if a.strand == "+" else (a.tss_pos0 - p0)) <= 15 for p0 in ia[bisect.bisect_left(ia, a.tss_pos0 - 60) : bisect.bisect_right(ia, a.tss_pos0 + 60)]):
            rej["core_indel"] += 1; continue
        if not any(20 <= x <= 160 for x in rels):
            rej["no_body_snp"] += 1; continue
        zcs_anc.append(a); zcs_rows.append(r); zcs_rels.append(sorted(rels))
    by_c = _index_anchors_by_chrom(zcs_anc, species_key="mm10", split_guard=guard)[0]
    ts_c, c_id, pro_p = {c: [t[0] for t in l] for c, l in by_c.items()}, {c: i for i, c in enumerate(sorted(by_c))}, np.zeros(len(zcs_anc), dtype=np.float64)
    for st, suf in (("+", "F"), ("-", "R")):
        bg = _dl(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178230/suppl/GSE178230_mm10_mESC_PROseq_mESC_N4_{suf}.bedGraph.gz", SCRATCH / f"pro_{suf}.bg.gz")
        with gzip.open(bg, "rt", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.startswith(("#", "track")) and len(p := ln.split("\t")) >= 4 and (nc := u2n.get(p[0])) and guard.is_dev_chrom("mm10", nc) and nc in by_c and (v := abs(float(p[3]))) > 0.0:
                    s0, e0 = int(p[1]), int(p[2])
                    for idx in range(bisect.bisect_left(ts_c[nc], s0 - 160), bisect.bisect_right(ts_c[nc], e0 + 160)):
                        t0p, ri, ast = by_c[nc][idx]
                        if ast == st and (ov := min(e0, (t0p + 150) if st == "+" else t0p) - max(s0, t0p if st == "+" else (t0p - 150))) > 0:
                            pro_p[ri] += v * ov
        bg.unlink(missing_ok=True)
    offs = np.arange(-HALF_WIN, HALF_WIN + 1, dtype=np.int32)
    hists = {k: np.zeros((len(zcs_anc), offs.size), dtype=np.float64) for k in ("dip_mono_h1", "dip_mono_h2", "dip_core_h1", "dip_core_h2", "a129_mono_h1", "a129_mono_h2", "a129_core_h1", "a129_core_h2", "cast_mono_h1", "cast_mono_h2", "cast_core_h1", "cast_core_h2")}
    flens, rstats = np.zeros(301, dtype=np.int64), {}
    for ht, srr, sub in (("h1", "SRR8440593", "003"), ("h1", "SRR8440592", "002"), ("h2", "SRR8440594", "004"), ("h2", "SRR8440584", "004")):
        ub = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR844/{sub}/{srr}/{srr}"
        sd = _stream_pe(f"{ub}_1.fastq.gz", f"{ub}_2.fastq.gz", srr, BT2_MM10, "mm10", guard, by_c, ts_c, c_id, hists[f"dip_mono_{ht}"], hists[f"dip_core_{ht}"], flens, slook=slook, alleles=(hists[f"a129_mono_{ht}"], hists[f"a129_core_{ht}"], hists[f"cast_mono_{ht}"], hists[f"cast_core_{ht}"]))
        rstats[srr] = sd; print(f"[mm10_f1] {srr}: mono={sd['n_prom_mono']:,} a129={sd['n_a1']:,} cast={sd['n_a2']:,}", flush=True)
    tot129, totc = sum(v["n_a1"] for v in rstats.values()), sum(v["n_a2"] for v in rstats.values())
    mrlen = int(round(sum(v["rlen_sum"] for v in rstats.values()) / max(1, sum(v["rlen_n"] for v in rstats.values()))))
    mp = {l: float(flens[l]) / max(1, int(np.sum(flens[120:171]))) for l in range(120, 171)}
    cp = {l: float(flens[l]) / max(1, int(np.sum(flens[142:153]))) for l in range(142, 153)}
    oa_m, oa_c = _o_allelic(zcs_rels, offs, mp, mrlen), _o_allelic(zcs_rels, offs, cp, mrlen)
    m129, mcst = np.sum(hists["a129_mono_h1"] + hists["a129_mono_h2"], axis=1), np.sum(hists["cast_mono_h1"] + hists["cast_mono_h2"], axis=1)
    imb = ((m129 + mcst) >= 10) & ((m129 > 3.0 * np.maximum(mcst, 1.0)) | (mcst > 3.0 * np.maximum(m129, 1.0)))
    np.savez_compressed(STAGED / "mm10_f1_129xcast_dev.npz", offsets_bp=offs, o_allelic_mono=oa_m, o_allelic_core=oa_c, proseq_pause_n4=pro_p.astype(np.float32), allelic_imbalance_3x_flag=imb, frag_lens=flens, tss_rep_shifts_bp=np.asarray(tmeta["tss_rep_shifts_bp"], dtype=np.float64), gene_id=np.asarray([r["gene_id"] for r in zcs_rows]), chrom=np.asarray([r["chrom"] for r in zcs_rows]), strand=np.asarray([r["strand"] for r in zcs_rows]), tss_pos0=np.asarray([int(r["tss_pos0"]) for r in zcs_rows], dtype=np.int64), **{k: v.astype(np.float32) for k, v in hists.items()})
    meta = {"n_e14_tss_total": len(anc_all), "n_zero_core_snp_promoters": len(zcs_anc), "filter_rejects": rej, "n_proseq_active": int(np.sum(pro_p > 0)), "n_allelic_imbalance_3x": int(np.sum(imb)), "mean_read_len_bp": mrlen, "total_a129": tot129, "total_cast": totc, "total_conflict": sum(v["n_conflict"] for v in rstats.values()), "a129_share_zero_bias_check": float(tot129 / max(1, tot129 + totc)), "o_allelic_mono_window_mean": float(np.mean(oa_m[:, (offs >= 20) & (offs <= 160)])), "run_stats": rstats, "elapsed_s": round(time.time() - t0, 1)}
    (STAGED / "mm10_f1_129xcast_dev_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8"); print(f"[mm10_f1] {meta['elapsed_s']}s ZCS={len(zcs_anc)} a129_share={meta['a129_share_zero_bias_check']:.4f}", flush=True); return meta


def step_ceiling(guard: SplitGuard) -> dict[str, Any]:
    bz, bz_m = np.load(STAGED / "hg38_k562_benzonase_dev.npz"), json.loads((STAGED / "hg38_k562_benzonase_dev_meta.json").read_text(encoding="utf-8"))
    kt_m = json.loads((STAGED / "hg38_k562_tss_dev.json").read_text(encoding="utf-8"))["meta"]
    hl, hl_m = np.load(STAGED / "hg38_hela_chem_dev.npz"), json.loads((STAGED / "hg38_hela_chem_dev_meta.json").read_text(encoding="utf-8"))
    e14, et_m = np.load(STAGED / "mm10_e14_calib_dev.npz"), json.loads((STAGED / "mm10_e14_tss_dev.json").read_text(encoding="utf-8"))["meta"]
    f1, f1_m = np.load(STAGED / "mm10_f1_129xcast_dev.npz"), json.loads((STAGED / "mm10_f1_129xcast_dev_meta.json").read_text(encoding="utf-8"))
    arms = {
        "hg38_k562_benzonase_dev": evaluate_stage1a_ceiling(bz["offsets_bp"], bz["mono_half1"], bz["mono_half2"], counts_core_half1=bz["core_half1"], counts_core_half2=bz["core_half2"], tss_rep_shifts_bp=bz["tss_rep_shifts_bp"], naked_dna_bias_fraction=float(bz_m["naked_bias_core"]["naked_dna_bias_fraction"]), is_chemical_or_benzonase=True),
        "hg38_hela_chem_k562_anchors_dev": evaluate_stage1a_ceiling(hl["offsets_bp"], hl["k562_anchor_half1"], hl["k562_anchor_half2"], tss_rep_shifts_bp=hl["tss_rep_shifts_bp"], is_chemical_or_benzonase=True),
        "hg38_hela_chem_epdnew_anchors_dev": evaluate_stage1a_ceiling(hl["offsets_bp"], hl["epd_anchor_half1"], hl["epd_anchor_half2"], is_chemical_or_benzonase=True),
        "mm10_e14_chem_dev": evaluate_stage1a_ceiling(e14["offsets_bp"], e14["chem_half1"], e14["chem_half2"], tss_rep_shifts_bp=e14["tss_rep_shifts_bp"], is_chemical_or_benzonase=True),
        "mm10_e14_mnase_dev": evaluate_stage1a_ceiling(e14["offsets_bp"], e14["mnase_half1"], e14["mnase_half2"], tss_rep_shifts_bp=e14["tss_rep_shifts_bp"], is_chemical_or_benzonase=False),
        "mm10_f1_129xcast_diploid_dev": evaluate_stage1a_ceiling(f1["offsets_bp"], f1["dip_mono_h1"], f1["dip_mono_h2"], counts_core_half1=f1["dip_core_h1"], counts_core_half2=f1["dip_core_h2"], tss_rep_shifts_bp=f1["tss_rep_shifts_bp"], is_chemical_or_benzonase=False),
        "mm10_f1_129xcast_allele_129_dev": evaluate_stage1a_ceiling(f1["offsets_bp"], f1["a129_mono_h1"], f1["a129_mono_h2"], counts_core_half1=f1["a129_core_h1"], counts_core_half2=f1["a129_core_h2"], tss_rep_shifts_bp=f1["tss_rep_shifts_bp"], is_chemical_or_benzonase=False),
        "mm10_f1_129xcast_allele_cast_dev": evaluate_stage1a_ceiling(f1["offsets_bp"], f1["cast_mono_h1"], f1["cast_mono_h2"], counts_core_half1=f1["cast_core_h1"], counts_core_half2=f1["cast_core_h2"], tss_rep_shifts_bp=f1["tss_rep_shifts_bp"], is_chemical_or_benzonase=False),
    }
    e14_sh = e14["tss_rep_shifts_bp"]
    arms["mm10_e14_mnase_sharp_tss_dev"] = evaluate_stage1a_ceiling(e14["offsets_bp"], e14["mnase_half1"], e14["mnase_half2"], tss_rep_shifts_bp=e14_sh[np.abs(e14_sh) <= 3.0], is_chemical_or_benzonase=False)
    tr = {"TIER_1A": 1, "TIER_1B": 2, "TIER_2": 3, "TIER_3_AGGREGATE_ONLY": 4, "TIER_4_STOP_AT_CEILING": 5}
    t1, t2 = arms["mm10_f1_129xcast_allele_129_dev"]["assigned_tier"], arms["mm10_f1_129xcast_allele_cast_dev"]["assigned_tier"]
    f1_tier = t1 if tr[t1] >= tr[t2] else t2
    L55, bs55 = np.arange(55, 116, dtype=np.float64), np.exp(2j * np.pi * np.arange(55, 116, dtype=np.float64) / 10.3)
    bz_lad = {k: {"amp_10p3_55_115": float(np.abs(np.sum((bz[k][55:116] - np.polyval(np.polyfit(L55, bz[k][55:116], 2), L55)) * bs55)) / max(1.0, float(bz[k][55:116].sum()))), "frac_50_119": float(bz[k][50:120].sum() / max(1, bz[k].sum())), "frac_120_170": float(bz[k][120:171].sum() / max(1, bz[k].sum()))} for k in ("frag_lens_half1", "frag_lens_half2", "frag_lens_naked")}
    fl = f1["frag_lens"]; wf = (f1["offsets_bp"] >= 20) & (f1["offsets_bp"] <= 160)
    f1_sum = {"frac_lt120": float(fl[:120].sum() / max(1, fl.sum())), "frac_120_170": float(fl[120:171].sum() / max(1, fl.sum())), "frac_142_152": float(fl[142:153].sum() / max(1, fl.sum())), "w20_160_dip_sum": float((f1["dip_mono_h1"][:, wf] + f1["dip_mono_h2"][:, wf]).sum()), "w20_160_a129_sum": float((f1["a129_mono_h1"][:, wf] + f1["a129_mono_h2"][:, wf]).sum()), "w20_160_cast_sum": float((f1["cast_mono_h1"][:, wf] + f1["cast_mono_h2"][:, wf]).sum())}
    rep = {"stage": "EXP_T_TSS_STAGE1A_BLINDED_MOUSE_AND_HUMAN_DEV", "blinded_to_sequence": True, "dev_chroms_hg38": sorted(c for c in guard.get_species_record("hg38")["dev_chroms"] if c.startswith("chr")), "dev_chroms_mm10_nc": sorted(c for c in guard.get_species_record("mm10")["dev_chroms"] if c.startswith("NC_")), "tss_staging": {"hg38_k562": {k: v for k, v in kt_m.items() if k != "tss_rep_shifts_bp"}, "mm10_e14_netcage": {k: v for k, v in et_m.items() if k != "tss_rep_shifts_bp"}}, "assay_diagnostics": {"hg38_k562_benzonase": bz_m, "hg38_k562_benzonase_55_115_ladder": bz_lad, "hg38_hela_chem": hl_m, "mm10_f1_129xcast": f1_m, "mm10_f1_window_summary": f1_sum}, "ceiling_evaluations": arms, "f1_129xcast_deterministic_pair_tier": f1_tier}
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True); OUT_JSON.write_text(json.dumps(rep, indent=2), encoding="utf-8")
    for k, v in arms.items():
        print(f"  {k:36s} -> {v['assigned_tier']} (q50={v['mono_depth_quantiles']['q50']:.1f}, r_half={v['mono_metrics']['r_half_mean']:.3f})", flush=True)
    print(f"[ceiling] wrote {OUT_JSON} | F1_pair_tier={f1_tier}", flush=True)
    return rep


def main() -> None:
    ap = argparse.ArgumentParser(description="EXP T-TSS Stage-1A Mouse & Human DEV staging.")
    ap.add_argument("--step", choices=("hg38_tss", "hg38_benz", "hg38_hela", "mm10_idx", "mm10_tss", "mm10_f1", "ceiling", "all"), default="all")
    args = ap.parse_args(); STAGED.mkdir(parents=True, exist_ok=True); SCRATCH.mkdir(parents=True, exist_ok=True); guard = SplitGuard()
    disp = {"hg38_tss": step_hg38_tss, "hg38_benz": step_hg38_benz, "hg38_hela": step_hg38_hela, "mm10_idx": step_mm10_idx, "mm10_tss": step_mm10_tss, "mm10_f1": step_mm10_f1, "ceiling": step_ceiling}
    for st in (tuple(disp) if args.step == "all" else (args.step,)):
        disp[st](guard)


if __name__ == "__main__":
    main()
